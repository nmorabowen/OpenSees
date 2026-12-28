/* ****************************************************************** **
**    OpenSees - Open System for Earthquake Engineering Simulation    **
**          Pacific Earthquake Engineering Research Center            **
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

// Ladruno #1648: the mass that a lumped mass scaling has on the nodes (CentralDifferenceSMS, ExplicitBathe -sms).
//
// The integrator is not the only one that writes a node mass. `restore` does it, `mass` does it, and a node that was removed and
// made again has a new one; nobody tells the integrator. To subtract what was added once made negative masses there. So this
// object keeps, for each node, the mass that it found (bare) and the one that it wrote (written), and it changes a node only
// where the mass is the one of the two that it expects, but for rounding. Any other mass is somebody else's: it stays, and it is
// the bare mass of the next set-up. Nothing is subtracted, so the bare mass comes back exactly.
//
// Who reads the mass of a node, changes it and writes it back needs hide() before and show() after (RemoveRecorder has them).
// A script that does it with nodeMass gets the added part into the new bare mass.

#ifndef LadrunoAddedNodeMass_h
#define LadrunoAddedNodeMass_h

#include <Domain.h>
#include <Matrix.h>
#include <Node.h>
#include <Vector.h>

#include <cmath>
#include <map>
#include <vector>

namespace Ladruno {

class AddedNodeMass {
public:
    AddedNodeMass() : theDomain(0) {}

    Domain *getDomain() const { return theDomain; }

    // Set-up: adds the diagonals (node tag -> Vector(ndf)) to the masses that are there. After takeOff().
    void put(Domain *domain, const std::map<int, Vector> &added)
    {
        theDomain = domain;
        nodes.reserve(added.size());
        for (std::map<int, Vector>::const_iterator it = added.begin(); it != added.end(); ++it) {
            Node *node = domain->getNode(it->first);
            if (node == 0) continue;
            nodes.push_back(NodeMass(it->first, node->getMass()));
            Matrix &m = nodes.back().written;
            const Vector &dm = it->second;
            for (int k = 0; k < m.noRows() && k < dm.Size(); ++k)
                m(k, k) += dm(k);
            node->setMass(m);
        }
    }

    // The next set-up, or the end of the integrator or of its analysis: the bare masses come back, and this object forgets them.
    void takeOff()
    {
        for (size_t i = 0; i < nodes.size(); ++i)
            this->change(nodes[i], nodes[i].written, nodes[i].bare);
        nodes.clear();
        theDomain = 0;
    }

    // Around a save, which gets the bare masses, and around a change of them. show() changes only what hide() changed.
    void hide()
    {
        for (size_t i = 0; i < nodes.size(); ++i)
            nodes[i].hidden = this->change(nodes[i], nodes[i].written, nodes[i].bare);
    }
    void show()
    {
        for (size_t i = 0; i < nodes.size(); ++i) {
            if (nodes[i].hidden)
                this->change(nodes[i], nodes[i].bare, nodes[i].written);
            nodes[i].hidden = false;
        }
    }

    // After a restore, which wrote bare masses.
    void putBack()
    {
        for (size_t i = 0; i < nodes.size(); ++i)
            this->change(nodes[i], nodes[i].bare, nodes[i].written);
    }

private:
    AddedNodeMass(const AddedNodeMass &);
    AddedNodeMass &operator=(const AddedNodeMass &);

    struct NodeMass {
        NodeMass(int t, const Matrix &m) : tag(t), bare(m), written(m), hidden(false) {}
        int tag;
        Matrix bare;
        Matrix written;
        bool hidden;
    };

    // The same but for rounding: a build before #1648 added and subtracted, and saved the last digits that this left.
    static bool same(const Matrix &a, const Matrix &b)
    {
        if (a.noRows() != b.noRows() || a.noCols() != b.noCols())
            return false;
        for (int i = 0; i < a.noRows(); ++i)
            for (int j = 0; j < a.noCols(); ++j) {
                const double x = a(i, j), y = b(i, j);
                if (!(std::fabs(x - y) <= 1.0e-12 * std::fmax(std::fabs(x), std::fabs(y))))
                    return false;
            }
        return true;
    }

    // True when the node had `from`; it has `to` then.
    bool change(const NodeMass &n, const Matrix &from, const Matrix &to)
    {
        Node *node = theDomain->getNode(n.tag);
        return node != 0 && same(node->getMass(), from) && node->setMass(to) == 0;
    }

    Domain *theDomain;             // 0: nothing is on the nodes
    std::vector<NodeMass> nodes;
};

} // namespace Ladruno

#endif // LadrunoAddedNodeMass_h
