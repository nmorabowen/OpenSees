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

// Shared concrete parameter validation helpers for 2D/3D AEM parsers and I/O.
// Header-only and OpenSees-free (<cmath> only).

#ifndef LadrunoAEMConcreteValidation_h
#define LadrunoAEMConcreteValidation_h

#include <cmath>

namespace LadrunoAEM {

// Round 20 P3 / R25-3: the Sargin / EN 1992-1-1 §3.1.5 ascending compression
// curve uses k = E * eps_c0 / fc and requires k >= 1 (within 1e-9 relative
// tolerance at the exact linear limit E * eps_c0 == fc) so initial modulus E
// can reach peak strength fc at peak strain eps_c0 without a stress jump.
// Applies only to concrete (not elastic) interfaces.
inline bool checkConcreteCompressionModulus(double E, double fc, double eps_c0)
{
    if (!std::isfinite(E) || !std::isfinite(fc) || !std::isfinite(eps_c0)) {
        return false;
    }
    if (!(E > 0.0) || !(fc > 0.0) || !(eps_c0 > 0.0)) {
        return false;
    }
    return E * eps_c0 >= fc * (1.0 - 1.0e-9);
}

}  // namespace LadrunoAEM

#endif  // LadrunoAEMConcreteValidation_h
