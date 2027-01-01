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
// object keeps, for each node, the mass that it found (bare), the diagonal that it added, and the sum that it wrote (written).
// - Off: only where the node has `written`, bit for bit. `bare` is copied back, so nothing is rounded. Any other mass is
//   somebody else's: it stays, and it is the bare mass of the next set-up.
// - On again, for a run that goes on: also where the bare mass is another one by now. Only a restore can bring `written` itself
//   (see on()).
//
// Who reads the mass of a node, changes it and writes it back needs hide() before and show() after (RemoveRecorder,
// LadrunoRigidBody). A script that does it with nodeMass gets the added part into the new bare mass.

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
            nodes.push_back(NodeMass(it->first, it->second, node->getMass()));
            node->setMass(nodes.back().written);
        }
    }

    // The next set-up, or the end of the integrator or of its analysis: the bare masses come back, and this object forgets them.
    void takeOff()
    {
        for (size_t i = 0; i < nodes.size(); ++i)
            this->off(nodes[i]);
        nodes.clear();
        theDomain = 0;
    }

    // Around a save, which gets the bare masses, and around a change of them. A node that had another mass than `written`
    // before hide() keeps it: it has no added part, and show() gives it none.
    void hide()
    {
        for (size_t i = 0; i < nodes.size(); ++i)
            nodes[i].hidden = this->off(nodes[i]);
    }
    void show()
    {
        for (size_t i = 0; i < nodes.size(); ++i) {
            if (nodes[i].hidden)
                this->on(nodes[i], false);
            nodes[i].hidden = false;
        }
    }

    // After a restore, which can have written every node mass.
    void putBack()
    {
        for (size_t i = 0; i < nodes.size(); ++i)
            this->on(nodes[i], true);
    }

private:
    AddedNodeMass(const AddedNodeMass &);
    AddedNodeMass &operator=(const AddedNodeMass &);

    struct NodeMass {
        NodeMass(int t, const Vector &a, const Matrix &m) : tag(t), added(a), hidden(false) { this->setBare(m); }
        void setBare(const Matrix &m)
        {
            bare = m;
            written = m;
            for (int k = 0; k < m.noRows() && k < added.Size(); ++k)
                written(k, k) += added(k);
        }
        int tag;
        Vector added;
        Matrix bare;
        Matrix written;
        bool hidden;
    };

    static bool same(const Matrix &a, const Matrix &b, double tol)       // relative, for each entry
    {
        if (a.noRows() != b.noRows() || a.noCols() != b.noCols())
            return false;
        for (int i = 0; i < a.noRows(); ++i)
            for (int j = 0; j < a.noCols(); ++j) {
                const double x = a(i, j), y = b(i, j);
                if (!(std::fabs(x - y) <= tol * std::fmax(std::fabs(x), std::fabs(y))))
                    return false;
            }
        return true;
    }

    // True when the node had `written`.
    bool off(const NodeMass &n)
    {
        Node *node = theDomain->getNode(n.tag);
        return node != 0 && same(node->getMass(), n.written, 0.0) && node->setMass(n.bare) == 0;
    }

    // The node gets `written`. Any mass but `bare` is the new bare one. Only after a restore (`restored`) a mass that is `written`
    // is the old one too, and both are compared but for rounding: a build before #1648 saved the added part, and the last digits
    // that its adding and subtracting left. After hide() the mass is a bare one, also where it has the value of `written`.
    void on(NodeMass &n, bool restored)
    {
        Node *node = theDomain->getNode(n.tag);
        if (node == 0 || node->getMass().noRows() != n.bare.noRows())
            return;
        const Matrix &m = node->getMass();
        if (!same(m, n.bare, restored ? 1.0e-12 : 0.0) && !(restored && same(m, n.written, 1.0e-12)))
            n.setBare(m);
        node->setMass(n.written);
    }

    Domain *theDomain;             // 0: nothing is on the nodes
    std::vector<NodeMass> nodes;
};

} // namespace Ladruno

#endif // LadrunoAddedNodeMass_h
