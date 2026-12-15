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
//
// Named copies of an object's committed state, for `ladrunoSnapshot`
// (SRC/analysis/integrator/LadrunoSnapshot.h). The command reaches every
// material point through Parameter / setParameter with the names
//   ladrunoSaveState    [slot]   keep a copy of the committed state
//   ladrunoRestoreState [slot]   make the copy the committed (and trial) state
//   ladrunoClearState   [slot]   forget the copy
// where slot is an optional name (no name = the default slot ""). An object
// claims the name in setParameter (remembering the slot) and acts on it in
// updateParameter; ladrunoSnapshot calls the two back to back.
//
// Usage, in a class with a struct Saved holding its committed variables:
//   LadrunoStateSlots<Saved> *snap;          // null until first used
//   setParameter:   int op = LadrunoStateSlots<Saved>::claim(snap, argv, argc);
//                   if (op != 0) return param.addObject(LadrunoStateSlots<Saved>::ID0 + op, this);
//   updateParameter: ID0+1 save -> snap->saveSlot() = {...};
//                    ID0+2 restore -> const Saved *s = snap->find(); (null: no copy)
//                    ID0+3 clear -> snap->clear();
// Copies are not part of getCopy, sendSelf or recvSelf.
//
// Ladruno WP-302 (port onto `ladruno`): the opt-in is checked. Before a save,
// ladrunoSnapshot passes the name `ladrunoSnapshotProbe` to every element on a
// LadrunoSnapshotProbe (a Parameter). claim() returns PROBE for it without
// allocating anything; an object that keeps a snapshot answers with
//   if (op == PROBE) return LadrunoSnapshotProbe::vouch(param, static_cast<NDMaterial *>(this));  // the base pointer the caller holds
// An element that keeps its own state and passes the names to its material
// points answers with vouchElement() and then probes each point on a probe of
// its own, refusing (refuse()) every point that does not vouch for ITSELF
// (vouchedBy). Counting vouchers, not Parameter objects, means a class that
// claims every parameter name (a catch-all setParameter) cannot pass for one
// that keeps a snapshot; checking who vouched means a wrapper that forwards
// the name cannot pass on the vouch of the material it wraps.
// The save is refused, naming each class and tag, unless every element passes.

#ifndef LadrunoStateSlots_h
#define LadrunoStateSlots_h

#include <map>
#include <string>
#include <vector>
#include <string.h>
#include <stdio.h>
#include <Parameter.h>

// Ladruno WP-302: the opt-in check (see above). Never registered with the
// domain and never updated: setParameter is the whole conversation.
class LadrunoSnapshotProbe : public Parameter
{
  public:
    LadrunoSnapshotProbe() : Parameter(0), vouchers(0), elementVouched(false) {}

    // an object that keeps its state in the snapshot answers the probe with
    // itself; a caller that probed object X checks vouchedBy(X), because a
    // wrapper that forwards every name (LogStrain, InitDefGrad, StagedStrain,
    // LadrunoRebarBuckling, vanilla wrappers) would otherwise pass on the
    // vouch of the material it wraps while its own state is left out
    static int vouch(Parameter &param, const void *self)
    {
        LadrunoSnapshotProbe *p = dynamic_cast<LadrunoSnapshotProbe *>(&param);
        if (p != 0) {
            p->vouchers++;
            p->who.push_back(self);
        }
        return 0;
    }
    // an element that keeps its own state and checks its material points
    static int vouchElement(Parameter &param, const void *self)
    {
        LadrunoSnapshotProbe *p = dynamic_cast<LadrunoSnapshotProbe *>(&param);
        if (p != 0) {
            p->vouchers++;
            p->who.push_back(self);
            p->elementVouched = true;
        }
        return 0;
    }
    // did `obj` itself vouch (not only something it forwarded the probe to)?
    bool vouchedBy(const void *obj) const
    {
        for (size_t i = 0; i < who.size(); i++)
            if (who[i] == obj)
                return true;
        return false;
    }
    // something below the element does not keep its state
    static void refuse(Parameter &param, const std::string &what)
    {
        LadrunoSnapshotProbe *p = dynamic_cast<LadrunoSnapshotProbe *>(&param);
        if (p != 0)
            p->refusals.push_back(what);
    }

    // Ladruno WP-302b: probe one object an element (or a wrapper) holds -- a
    // material point, a section, a hinge material, an inner material -- on a
    // probe of its own; refuse it unless it vouches for ITSELF, and pass up what
    // it refused below it (a wrapper's inner, a section's fibers). `mat` must be
    // the base pointer the holder keeps (the one the object vouches with);
    // `kind` is "nDMaterial" / "uniaxialMaterial" / "section", `where` names the
    // slot ("material point 3", "hinge I"). Returns true when it passed.
    template <class M>
    static bool probe(Parameter &param, M *mat, const char *kind, const char *where,
                      const char **argv, int argc)
    {
        if (mat == 0)
            return true;
        LadrunoSnapshotProbe sub;
        mat->setParameter(argv, argc, sub);
        char head[240];
        snprintf(head, sizeof(head), "%s: %s %d (%s)", where, kind, mat->getTag(), mat->getClassType());
        for (size_t i = 0; i < sub.refusals.size(); i++)
            refuse(param, std::string(head) + " > " + sub.refusals[i]);
        if (!sub.vouchedBy(static_cast<const void *>(mat))) {
            refuse(param, std::string(head) + " has not opted in to ladrunoSnapshot");
            return false;
        }
        return sub.refusals.empty();
    }
    // probe n points held in an array (where = "<prefix> <i+1>")
    template <class M>
    static void probeAll(Parameter &param, M **mats, int n, const char *kind, const char *prefix,
                         const char **argv, int argc)
    {
        for (int i = 0; i < n; i++) {
            char where[80];
            snprintf(where, sizeof(where), "%s %d", prefix, i + 1);
            probe(param, mats[i], kind, where, argv, argc);
        }
    }

    int vouchers;
    std::vector<const void *> who;   // the objects that vouched
    bool elementVouched;
    std::vector<std::string> refusals;
};

template <class Saved>
class LadrunoStateSlots
{
  public:
    enum { SAVE = 1, RESTORE = 2, CLEAR = 3, PROBE = 4 };
    // parameter ids used by the hooks: ID0+1 .. ID0+3 (pick ID0 clear of the
    // object's own parameter ids); PROBE is answered in setParameter and never
    // reaches updateParameter
    static const int ID0 = 91000;

    // the operation named by argv[0] (0 if none); remembers the slot
    static int claim(LadrunoStateSlots *&snap, const char **argv, int argc)
    {
        if (argc < 1)
            return 0;
        if (strcmp(argv[0], "ladrunoSnapshotProbe") == 0)
            return PROBE;   // Ladruno WP-302: nothing to allocate
        int op = 0;
        if (strcmp(argv[0], "ladrunoSaveState") == 0) op = SAVE;
        else if (strcmp(argv[0], "ladrunoRestoreState") == 0) op = RESTORE;
        else if (strcmp(argv[0], "ladrunoClearState") == 0) op = CLEAR;
        if (op == 0)
            return 0;
        if (snap == 0)
            snap = new LadrunoStateSlots;
        snap->pending = (argc > 1 && argv[1] != 0) ? argv[1] : "";
        return op;
    }

    Saved &saveSlot(void) { return slots[pending]; }
    const Saved *find(void) const
    {
        typename std::map<std::string, Saved>::const_iterator it = slots.find(pending);
        return (it == slots.end()) ? 0 : &it->second;
    }
    void clear(void) { slots.erase(pending); }
    const std::string &slot(void) const { return pending; }

  private:
    std::map<std::string, Saved> slots;
    std::string pending;
};

#endif
