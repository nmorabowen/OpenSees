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
// The integrator is not the only one that writes a node mass. `restore`, `mass` and `parameter` do it, and a node that was removed
// and made again has a new one; nobody tells the integrator. Subtracting the added part at the next set-up gave negative masses
// there. So this object keeps the mass that it found (bare), the part that it added, and the sum that it wrote (written). It does
// so for each direction of each node: `updateParameter` of `parameter 1 node 3 mass 3` changes one direction, and the others still
// have their added part.
// - Off: only where the direction has `written`, to 1e-20 (see off()). `bare` is copied back, so nothing is rounded. Any other
//   mass is somebody else's: it stays, and it is the bare mass of the next set-up. A mass of somebody else that is the same number
//   cannot be told from `written`.
// - On again, for a run that goes on: also where the bare mass is another one by now (see on()).
//
// Who reads the mass of a node, changes it and writes it back needs hide() before and show() after (RemoveRecorder,
// LadrunoRigidBody). A script that does it with nodeMass gets the added part into the new bare mass of the directions it changes.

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

    // Around a save, which gets the bare masses, and around a change of them. A direction that had another mass than `written`
    // before hide() keeps it: it has no added part, and show() gives it none.
    void hide()
    {
        for (size_t i = 0; i < nodes.size(); ++i)
            this->off(nodes[i]);
    }
    void show()
    {
        for (size_t i = 0; i < nodes.size(); ++i)
            this->on(nodes[i], false);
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
        NodeMass(int t, const Vector &a, const Matrix &m)
            : tag(t), added(m.noRows()), bare(m.noRows()), written(m), hidden(m.noRows(), false)
        {
            for (int k = 0; k < m.noRows(); ++k) {
                added(k) = k < a.Size() ? a(k) : 0.0;
                bare(k) = m(k, k);
                written(k, k) += added(k);
            }
        }
        int tag;
        Vector added;
        Vector bare;
        Matrix written;                // only its diagonal is compared and written again
        std::vector<bool> hidden;      // off() put `bare` there
    };

    static bool same(double x, double y, double tol)       // relative; 0: the same number
    {
        return std::fabs(x - y) <= tol * std::fmax(std::fabs(x), std::fabs(y));
    }

    // Each direction that has `written` gets `bare`. The others, and a node that is gone or has another number of DOFs, are left
    // alone. Compared to 1e-20, because classic Tcl prints nodeMass with 20 decimals: a mass below 6.1e-5 that a script writes back
    // has other last digits. From 6.1e-5 up two neighbouring doubles are further apart, so only the same number will do.
    void off(NodeMass &n)
    {
        Node *node = theDomain->getNode(n.tag);
        if (node == 0 || node->getMass().noRows() != n.bare.Size()) {
            n.hidden.assign(n.hidden.size(), false);
            return;
        }
        Matrix m = node->getMass();
        for (int k = 0; k < m.noRows(); ++k) {
            n.hidden[k] = std::fabs(m(k, k) - n.written(k, k)) <= 1.0e-20;
            if (n.hidden[k])
                m(k, k) = n.bare(k);
        }
        node->setMass(m);
    }

    // Writes `written` into a direction. After off(): only where off() took the added part away. After a restore: everywhere.
    // A mass other than `bare` becomes the new bare one.
    // After a restore a mass equal to `written` has the added part in it already and stays: a build before #1648 saved it so. Both
    // are compared to 1e-12, relative, for the last digits that its adding and subtracting left.
    void on(NodeMass &n, bool restored)
    {
        Node *node = theDomain->getNode(n.tag);
        if (node == 0 || node->getMass().noRows() != n.bare.Size())
            return;
        Matrix m = node->getMass();
        for (int k = 0; k < m.noRows(); ++k) {
            if (!restored && !n.hidden[k])
                continue;
            n.hidden[k] = false;
            const double x = m(k, k);
            const bool old = restored ? same(x, n.bare(k), 1.0e-12) || same(x, n.written(k, k), 1.0e-12) : same(x, n.bare(k), 0.0);
            if (!old) {
                n.bare(k) = x;
                n.written(k, k) = x + n.added(k);
            }
            m(k, k) = n.written(k, k);
        }
        node->setMass(m);
    }

    Domain *theDomain;             // 0: nothing is on the nodes
    std::vector<NodeMass> nodes;
};

} // namespace Ladruno

#endif // LadrunoAddedNodeMass_h
