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

// Ladruno #1652: has an element of this model given a tangent that is
// unsymmetric because the user asked for it (`geomTransf PDelta ... -fullTangent`)?
//
// The transformation cannot see the solver, and most solvers that store half of
// the matrix, or take it for symmetric, do not look at it. So the transformation
// leaves a note here when it adds an unsymmetric term, and LinearSOE::solve,
// EigenSOE::solve and LadrunoSymmetryGuard read it. `wipe` takes it back.
//
// One flag for the process. It is atomic because the tangents of the elements can
// be formed by several threads; they are all formed before the solver reads it.

#ifndef LadrunoUnsymmetricTangent_h
#define LadrunoUnsymmetricTangent_h

#include <atomic>

namespace Ladruno {

inline std::atomic<bool> &unsymmetricTangentFlag(void)
{
    static std::atomic<bool> seen(false);
    return seen;
}

inline bool unsymmetricTangentSeen(void)
{
    return unsymmetricTangentFlag().load(std::memory_order_relaxed);
}

inline void noteUnsymmetricTangent(void)
{
    unsymmetricTangentFlag().store(true, std::memory_order_relaxed);
}

inline void forgetUnsymmetricTangent(void)
{
    unsymmetricTangentFlag().store(false, std::memory_order_relaxed);
}

}  // namespace Ladruno

#endif
