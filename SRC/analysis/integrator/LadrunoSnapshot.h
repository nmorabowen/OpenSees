/* ****************************************************************** **
**    OpenSees - Open System for Earthquake Engineering Simulation    **
**          Pacific Earthquake Engineering Research Center            **
**                                                                    **
**                                                                    **
** (C) Copyright 1999, The Regents of the University of California    **
** All Rights Reserved.                                               **
**                                                                    **
** Commercial use of this program without express permission of the   **
** University of California, Berkeley, is strictly prohibited.  See   **
** file 'COPYRIGHT'  in main directory for information on usage and   **
** redistribution,  and for a DISCLAIMER OF ALL WARRANTIES.           **
**                                                                    **
** Developed by:                                                      **
**   Frank McKenna (fmckenna@ce.berkeley.edu)                         **
**   Gregory L. Fenves (fenves@ce.berkeley.edu)                       **
**   Filip C. Filippou (filippou@ce.berkeley.edu)                     **
**                                                                    **
** ****************************************************************** */

// LADRUNO-HEADER-START
// ==========================================================================
//
//   ▄█          ▄████████ ████████▄     ▄████████ ███    █▄  ███▄▄▄▄    ▄██████▄
//  ███         ███    ███ ███   ▀███   ███    ███ ███    ███ ███▀▀▀██▄ ███    ███
//  ███         ███    ███ ███    ███   ███    ███ ███    ███ ███   ███ ███    ███
//  ███         ███    ███ ███    ███  ▄███▄▄▄▄██▀ ███    ███ ███   ███ ███    ███
//  ███       ▀███████████ ███    ███ ▀▀███▀▀▀▀▀   ███    ███ ███   ███ ███    ███
//  ███         ███    ███ ███    ███ ▀███████████ ███    ███ ███   ███ ███    ███
//  ███▌    ▄   ███    ███ ███   ▄███   ███    ███ ███    ███ ███   ███ ███    ███
//  █████▄▄██   ███    █▀  ████████▀    ███    ███ ████████▀   ▀█   █▀   ▀██████▀
//  ▀                                   ███    ███
//
//  Ladruno — a research fork of OpenSees
//  Created by:  Nicolas Mora Bowen  ·  Patricio Palacios  ·  José Abell  ·  Guppi
//
// Header auto-stamped by Ladruno_scripts/stamp_headers.py (art: banner_ASCII.txt).
// Do not hand-edit between the markers; edit the script/art and re-run instead.
// ==========================================================================
// LADRUNO-HEADER-END

// Developed by: J.A. Abell (Ladruño project)
// Ported onto the Ladruno fork by WP-302 (from jaabell/OpenSees
// fix/ladruno-snapshot-exact, c18a311e0 .. 3636b583c).
//
// Description: `ladrunoSnapshot save|restore|clear ?name? ?-skipUnsupported?`,
// in-memory copies of the committed state of the domain, so that a script can
// return to an earlier equilibrium (e.g. the last converged strength reduction
// factor after a runaway, the state after gravity, or a branch point of a load
// path) without database save/restore. Each name is a separate slot; no name
// is the default slot. A slot holds
//   - the domain time (restore sets the current and committed time to it, and
//     applies the loads at it, so the patterns' load factors are those of the
//     commit the copy was taken at);
//   - nodes: committed displacement, velocity and acceleration;
//   - every object that answers the parameter names ladrunoSaveState /
//     ladrunoRestoreState / ladrunoClearState [name], which elements pass to
//     their material points: ASDPlasticMaterial3D, LadrunoConcrete3D,
//     ASDConcrete3D, LadrunoUniaxialJ2, and LadrunoBrick (its own committed
//     state and its hourglass shadow copies).
//
// Ladruno WP-302: save REFUSES, naming the class and tag, when the domain holds
// an element whose committed state the copy would not carry. An element passes
// when it keeps a snapshot itself and every one of its material points does
// (LadrunoBrick), or when it is a forwarder whose own committed state is its
// nodes and its one material (Truss, CorotTruss) and that material keeps one
// (LadrunoSnapshotProbe in LadrunoStateSlots.h). An object passes only on its
// OWN vouch: a wrapper material that forwards the probe to an opted-in inner
// material is refused (its own state would be left out). `-skipUnsupported` is the
// explicit opt-out: the save goes ahead, the unsupported objects are listed as
// a warning and left out of the copy (the pre-WP-302 behaviour). Not covered
// (no refusal can see them): Rayleigh damping's committed stiffness (betaKc),
// load-pattern and constraint state, recorders. In a parallel run each process
// keeps its own subdomain.
//
// The command returns how many objects took part (an element that passes the
// names to all its material slots counts each slot). restore leaves the domain
// committed at the copy and marks it changed, so the next analyze re-seeds the
// integrator from it. Material parameters (e.g. strength values) are not part
// of the copy. Header-only, shared by the interpreters.

#ifndef LadrunoSnapshot_h
#define LadrunoSnapshot_h

#include <Domain.h>
#include <Node.h>
#include <NodeIter.h>
#include <Element.h>
#include <ElementIter.h>
#include <Parameter.h>
#include <Vector.h>
#include <elementAPI.h>
#include <LadrunoStateSlots.h>
#include <OPS_Globals.h>
#include <map>
#include <string.h>
#include <string>
#include <vector>
#include <stdio.h>
#include <classTags.h>
#include <UniaxialMaterial.h>
#include <truss/Truss.h>          // getMaterial (WP-302)
#include <truss/CorotTruss.h>     // getMaterial (WP-302)

namespace Ladruno {

struct SnapshotNode {
    Vector disp, vel, accel;
};

// Ladruno WP-302: the continuation channels of the source (OPS_ContinuationLambda,
// 3636b583c) are not ported: the fork has no ContinuationLambda.
struct SnapshotSlot {
    std::map<int, SnapshotNode> nodes;
    double time;
    SnapshotSlot() : time(0.0) {}
};

inline std::map<std::string, SnapshotSlot> &snapshotSlots()
{
    static std::map<std::string, SnapshotSlot> slots;
    return slots;
}

// a Parameter that is never registered with the domain, used to reach the
// material points of every element by name
class SnapshotParameter : public Parameter
{
  public:
    SnapshotParameter() : Parameter(0) {}
    int count(void) const { return numObjects; }
};

// pass `name` (and the slot, if not the default one) to every element and
// invoke it; returns the number of objects that accepted it, < 0 on failure
inline int snapshotMaterials(Domain *dom, const char *name, const std::string &slot)
{
    SnapshotParameter p;
    const char *argv[2] = {name, slot.c_str()};
    int argc = slot.empty() ? 1 : 2;
    ElementIter &theEles = dom->getElements();
    Element *ele;
    while ((ele = theEles()) != 0)
        ele->setParameter(argv, argc, p);   // elements without state of their own just decline
    if (p.count() > 0 && p.update(1.0) != 0)
        return -1;
    return p.count();
}

// Ladruno WP-302: the classes whose committed state is their nodes and their one
// material (no internal state of their own), so they pass when the material
// vouches. Read from the source before adding one.
inline bool snapshotForwarder(int classTag)
{
    return classTag == ELE_TAG_Truss || classTag == ELE_TAG_CorotTruss;
}

// Ladruno WP-302: what a save would leave out, one line per object (empty: all
// of the domain's elements keep their state in the copy).
inline std::vector<std::string> snapshotUnsupported(Domain *dom)
{
    std::vector<std::string> out;
    const char *argv[1] = {"ladrunoSnapshotProbe"};
    ElementIter &theEles = dom->getElements();
    Element *ele;
    while ((ele = theEles()) != 0) {
        LadrunoSnapshotProbe p;
        ele->setParameter(argv, 1, p);
        char head[160];
        snprintf(head, sizeof(head), "element %d (%s)", ele->getTag(), ele->getClassType());
        if (snapshotForwarder(ele->getClassTag())) {
            // WP-302b: first, and ignoring p: a Truss forwards the probe to its
            // material, whose own refusals would land on p without its name
            // probe the element's own material directly: it must vouch for itself
            // (a wrapper material would otherwise pass on what it wraps)
            UniaxialMaterial *mat = 0;
            if (ele->getClassTag() == ELE_TAG_Truss)
                mat = static_cast<Truss *>(ele)->getMaterial();
            else if (ele->getClassTag() == ELE_TAG_CorotTruss)
                mat = static_cast<CorotTruss *>(ele)->getMaterial();
            // WP-302b: the helper also passes up what a wrapper refuses below it
            LadrunoSnapshotProbe q;
            if (mat == 0)
                out.push_back(std::string(head) + ": no material");
            else
                LadrunoSnapshotProbe::probe(q, mat, "uniaxialMaterial", "material", argv, 1);
            for (size_t i = 0; i < q.refusals.size(); i++)
                out.push_back(std::string(head) + ": " + q.refusals[i]);
            continue;
        }
        if (!p.refusals.empty()) {
            for (size_t i = 0; i < p.refusals.size(); i++)
                out.push_back(std::string(head) + ": " + p.refusals[i]);
            continue;
        }
        if (p.elementVouched && p.vouchedBy(ele))
            continue;
        out.push_back(std::string(head) + ": the element class has not opted in to ladrunoSnapshot");
    }
    return out;
}

inline int snapshotCommand(Domain *dom)
{
    if (dom == 0)
        return -1;
    if (OPS_GetNumRemainingInputArgs() < 1) {
        opserr << "WARNING ladrunoSnapshot - expects save|restore|clear ?name?\n";
        return -1;
    }
    std::string sub = OPS_GetString();
    std::string name;
    bool skipUnsupported = false;   // Ladruno WP-302: the named opt-out
    bool haveName = false;
    while (OPS_GetNumRemainingInputArgs() > 0) {
        std::string a = OPS_GetString();
        if (a == "-skipUnsupported") {
            skipUnsupported = true;
        } else if (!haveName) {
            name = a;
            haveName = true;
        } else {
            opserr << "WARNING ladrunoSnapshot " << sub.c_str()
                   << " - too many arguments (expects ?name? ?-skipUnsupported?)\n";
            return -1;
        }
    }
    if (skipUnsupported && sub != "save") {
        opserr << "WARNING ladrunoSnapshot " << sub.c_str() << " - -skipUnsupported applies to save only\n";
        return -1;
    }
    std::map<std::string, SnapshotSlot> &slots = snapshotSlots();
    const char *label = name.empty() ? "(default)" : name.c_str();

    if (sub == "clear") {
        slots.erase(name);
        int nm = snapshotMaterials(dom, "ladrunoClearState", name);
        if (nm < 0)
            nm = 0;
        int n = 1;
        OPS_SetIntOutput(&n, &nm, true);
        return 0;
    }

    if (sub == "save") {
        // Ladruno WP-302: refuse, before anything is written, a copy that would
        // leave out committed state
        std::vector<std::string> unsupported = snapshotUnsupported(dom);
        if (!unsupported.empty()) {
            const size_t shown = unsupported.size() < 20 ? unsupported.size() : 20;
            if (!skipUnsupported)
                opserr << "WARNING ladrunoSnapshot save " << label << " - refused: "
                       << (int)unsupported.size() << " object(s) would not keep their state in the copy:\n";
            else
                opserr << "WARNING ladrunoSnapshot save " << label << " -skipUnsupported: "
                       << (int)unsupported.size() << " object(s) left out of the copy (their state is NOT restored):\n";
            for (size_t i = 0; i < shown; i++)
                opserr << "    " << unsupported[i].c_str() << "\n";
            if (shown < unsupported.size())
                opserr << "    ... and " << (int)(unsupported.size() - shown) << " more\n";
            if (!skipUnsupported) {
                opserr << "  (pass -skipUnsupported to save the rest anyway)\n";
                return -1;
            }
        }
        SnapshotSlot &slot = slots[name];
        slot.nodes.clear();
        slot.time = dom->getCurrentTime();
        NodeIter &theNodes = dom->getNodes();
        Node *nd;
        while ((nd = theNodes()) != 0) {
            SnapshotNode &s = slot.nodes[nd->getTag()];
            s.disp = nd->getDisp();
            s.vel = nd->getVel();
            s.accel = nd->getAccel();
        }
        int nm = snapshotMaterials(dom, "ladrunoSaveState", name);
        if (nm < 0) {
            opserr << "WARNING ladrunoSnapshot save " << label << " - an object failed to save its state\n";
            return -1;
        }
        if (nm == 0)
            opserr << "WARNING ladrunoSnapshot save " << label << " - no material point saved its state "
                      "(none of the elements' materials implements it); only the nodes and time are kept\n";
        int n = 1;
        OPS_SetIntOutput(&n, &nm, true);
        return 0;
    }

    if (sub == "restore") {
        std::map<std::string, SnapshotSlot>::iterator found = slots.find(name);
        if (found == slots.end() || found->second.nodes.empty()) {
            opserr << "WARNING ladrunoSnapshot restore " << label
                   << " - no such snapshot (use `ladrunoSnapshot save ?name?`)\n";
            return -1;
        }
        SnapshotSlot &slot = found->second;
        NodeIter &theNodes = dom->getNodes();
        Node *nd;
        int missing = 0;
        while ((nd = theNodes()) != 0) {
            std::map<int, SnapshotNode>::iterator it = slot.nodes.find(nd->getTag());
            if (it == slot.nodes.end() || it->second.disp.Size() != nd->getNumberDOF()) {
                missing++;
                continue;
            }
            nd->setTrialDisp(it->second.disp);
            nd->setTrialVel(it->second.vel);
            nd->setTrialAccel(it->second.accel);
            nd->commitState();
        }
        if (missing > 0) {
            opserr << "WARNING ladrunoSnapshot restore " << label << " - " << missing
                   << " nodes were not in the snapshot; the domain changed since save\n";
            return -1;
        }
        int nm = snapshotMaterials(dom, "ladrunoRestoreState", name);
        if (nm < 0) {
            opserr << "WARNING ladrunoSnapshot restore " << label << " - an object had no saved state\n";
            return -1;
        }
        dom->setCurrentTime(slot.time);
        dom->setCommittedTime(slot.time);
        // apply the loads at the restored time, so the patterns' load factors
        // (getLoadFactor) and the nodal loads are those of the commit the copy was
        // taken at (they are otherwise those of the last step before restore)
        dom->applyLoad(slot.time);
        dom->setCommittedTime(slot.time);
        // Update the elements, so that what they keep from their last update
        // (e.g. a corotational truss's current length and direction) is that
        // of the restored nodes, and restore the materials again: the update
        // integrated them to the restored strain with their current parameters
        // (e.g. the strengths of a trial that failed), and their trial outputs
        // (tangent, damage) must be the saved ones, as after the commit the
        // copy was taken at. The continued run then repeats bit for bit.
        dom->update();
        nm = snapshotMaterials(dom, "ladrunoRestoreState", name);
        if (nm < 0) {
            opserr << "WARNING ladrunoSnapshot restore " << label << " - an object had no saved state\n";
            return -1;
        }
        // re-seed the analysis (integrator state) from the restored domain
        dom->domainChange();
        int n = 1;
        OPS_SetIntOutput(&n, &nm, true);
        return 0;
    }

    opserr << "WARNING ladrunoSnapshot - unknown subcommand '" << sub.c_str()
           << "' (use save|restore|clear ?name?)\n";
    return -1;
}

} // namespace Ladruno

#endif
