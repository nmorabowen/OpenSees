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

#include <algorithm>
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

// Round 20 P4a: maximum snap-back-free spring length across the entire
// tension-shear cracking envelope (mirrors p4a_law.py::longest()).
// Gs is the spring's effective shear modulus AFTER -gridShear or -shearLocking.
// GfII <= 0 defaults to Gf.
inline double p4aLongestSpringLength(
    double E, double Gs, double ft, double tau0, double Gf, double GfII = 0.0)
{
    if (!std::isfinite(E) || !std::isfinite(Gs) || !std::isfinite(ft) ||
        !std::isfinite(tau0) || !std::isfinite(Gf) || !std::isfinite(GfII)) {
        return 0.0;
    }
    if (!(E > 0.0) || !(ft > 0.0) || !(Gf > 0.0) || !(Gs >= 0.0) || !(tau0 >= 0.0)) {
        return 0.0;
    }
    const double G2 = (GfII > 0.0) ? GfII : Gf;
    if (!(G2 > 0.0) || !std::isfinite(G2)) {
        return 0.0;
    }

    double lMax = (2.0 * E * Gf) / (ft * ft);
    if (!(tau0 > 0.0) || !(Gs > 0.0)) {
        return lMax;
    }

    constexpr int kSamples = 2001;
    for (int i = 0; i < kSamples; ++i) {
        const double u = static_cast<double>(i) / static_cast<double>(kSamples - 1);
        const double s = ft * (1.0 - u);
        const double t = tau0 * u;
        const double n = std::hypot(s, t);
        const double denom = ft * n * ((s * s) / E + (t * t) / Gs);
        if (denom > 0.0) {
            const double val = (2.0 * (Gf * s * s + G2 * t * t)) / denom;
            if (!std::isfinite(val)) {
                return 0.0;
            }
            if (val < lMax) {
                lMax = val;
            }
        }
    }
    return lMax;
}

// Round 20 P4a build-time snap-back guard: ensures eta > 0 across the entire
// tension-shear cracking envelope and w = G_fII/ft - c0/(2*Ks) > 0 for any
// residual shear factor in [0, 1].
inline bool checkP4aSnapBackGuard(
    double L,
    double E,
    double Gs,
    double ft,
    double tau0,
    double Gf,
    double GfII = 0.0,
    double* lMaxOut = nullptr)
{
    const double lMax = p4aLongestSpringLength(E, Gs, ft, tau0, Gf, GfII);
    if (lMaxOut != nullptr) {
        *lMaxOut = lMax;
    }
    if (!std::isfinite(L) || !(L > 0.0) || !(lMax > 0.0)) {
        return false;
    }
    if (!(L < lMax)) {
        return false;
    }
    const double G2 = (GfII > 0.0) ? GfII : Gf;
    if (!((Gf / ft - 0.5 * (ft * L / E)) > 0.0)) {
        return false;
    }
    if (tau0 > 0.0 && Gs > 0.0) {
        if (!((G2 / ft - 0.5 * (tau0 * L / Gs)) > 0.0)) {
            return false;
        }
    }
    return true;
}

}  // namespace LadrunoAEM

#endif  // LadrunoAEMConcreteValidation_h
