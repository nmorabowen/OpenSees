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
// Header-only and OpenSees-free (standard C++ headers only).

#ifndef LadrunoAEMConcreteValidation_h
#define LadrunoAEMConcreteValidation_h

#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>
#include <string>

namespace LadrunoAEM {

// Shared validation of the 9 concrete parameters across all 5 routes
// (Mode-A 2D/3D, Mode-F 2D/3D, Contract 1). Rejects NaN, +/-Inf, and
// physically invalid signs/ordering (notably negative or non-finite mu
// and resShear, which can create energy or produce NaN under P4a).
inline bool checkConcreteParams(
    double ft,
    double fc,
    double eps_c0,
    double eps_cu,
    double tau0,
    double mu,
    double res_shear_factor,
    double eps_sep,
    double tension_softening_eps,
    std::string* reasonOut = nullptr)
{
    auto fail = [&](const char* name, double val, const char* req) -> bool {
        if (reasonOut != nullptr) {
            std::ostringstream oss;
            oss << "invalid concrete parameter " << name << "=" << val
                << " (must be " << req << ")";
            *reasonOut = oss.str();
        }
        return false;
    };

    if (!std::isfinite(ft) || !(ft >= 0.0)) return fail("ft", ft, "finite and >= 0");
    if (!std::isfinite(fc) || !(fc > 0.0)) return fail("fc", fc, "finite and > 0");
    if (!std::isfinite(eps_c0) || !(eps_c0 > 0.0)) return fail("epsC0", eps_c0, "finite and > 0");
    if (!std::isfinite(eps_cu) || !(eps_cu >= eps_c0)) return fail("epsCu", eps_cu, "finite and >= epsC0");
    if (!std::isfinite(tau0) || !(tau0 >= 0.0)) return fail("tau0", tau0, "finite and >= 0");
    if (!std::isfinite(mu) || !(mu >= 0.0)) return fail("mu", mu, "finite and >= 0");
    if (!std::isfinite(res_shear_factor) || !(res_shear_factor >= 0.0)) {
        return fail("resShear", res_shear_factor, "finite and >= 0");
    }
    if (!std::isfinite(eps_sep) || !(eps_sep > 0.0)) return fail("epsSep", eps_sep, "finite and > 0");
    if (!std::isfinite(tension_softening_eps) || !(tension_softening_eps >= 0.0)) {
        return fail("tSoftEps", tension_softening_eps, "finite and >= 0");
    }
    return true;
}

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

// Round 20 P4b: principal cracking requires tau0 >= mu * ft so Mohr-Coulomb
// cannot crack a face in pure tension before ft. Allow a 1e-12 relative margin
// so decimal inputs like mu=0.55, ft=3.0e6, tau0=1.65e6 (whose binary product
// rounds up by 1 ULP) are accepted on every route.
inline bool checkPrincipalTau0Floor(double tau0, double mu, double ft)
{
    if (!std::isfinite(tau0) || !std::isfinite(mu) || !std::isfinite(ft)) {
        return false;
    }
    return tau0 >= mu * ft * (1.0 - 1.0e-12);
}

// Round 20 P4a/P4b: maximum snap-back-free spring length across the entire
// tension-shear cracking envelope (mirrors p4b_law.py::longest()).
// Gs is the spring's effective shear modulus AFTER -gridShear or -shearLocking.
// GfII <= 0 defaults to Gf.
// When principal == true (P4b), scans the outer edge of all onsets that some
// sigma_2 allows: t = tau0 - mu*s from s = 0 to s = min(ft, tau0/mu), and then,
// ONLY if mu*ft < tau0, down s = ft from t = tau0 - mu*ft to t = 0.
inline double p4aLongestSpringLength(
    double E,
    double Gs,
    double ft,
    double tau0,
    double Gf,
    double GfII = 0.0,
    bool principal = false,
    double mu = 0.0)
{
    if (!std::isfinite(E) || !std::isfinite(Gs) || !std::isfinite(ft) ||
        !std::isfinite(tau0) || !std::isfinite(Gf) || !std::isfinite(GfII) ||
        !std::isfinite(mu)) {
        return 0.0;
    }
    if (!(E > 0.0) || !(ft > 0.0) || !(Gf > 0.0) || !(Gs >= 0.0) ||
        !(tau0 >= 0.0) || !(mu >= 0.0) || GfII < 0.0) {
        return 0.0;
    }
    const double G2 = (GfII > 0.0) ? GfII : Gf;
    if (!(G2 > 0.0) || !std::isfinite(G2)) {
        return 0.0;
    }

    double lMax = (2.0 * E * Gf) / (ft * ft);
    if (!std::isfinite(lMax) || !(lMax > 0.0)) {
        return 0.0;
    }
    if (!(tau0 > 0.0) || !(Gs > 0.0)) {
        return lMax;
    }

    auto evalPoint = [&](double s, double t, double& curMin) -> bool {
        const double n = std::hypot(s, t);
        if (!(n > 0.0) || !std::isfinite(n)) {
            return true;
        }
        const double denom = ft * n * ((s * s) / E + (t * t) / Gs);
        if (denom > 0.0) {
            const double val = (2.0 * (Gf * s * s + G2 * t * t)) / denom;
            if (!std::isfinite(val)) {
                return false;
            }
            if (val < curMin) {
                curMin = val;
            }
        }
        return true;
    };

    constexpr int kSamples = 2001;
    if (!principal) {
        for (int i = 0; i < kSamples; ++i) {
            const double u = static_cast<double>(i) / static_cast<double>(kSamples - 1);
            const double s = ft * (1.0 - u);
            const double t = tau0 * u;
            if (!evalPoint(s, t, lMax)) {
                return 0.0;
            }
        }
        return lMax;
    }

    // P4b (-principal): compare mu * ft directly with tau0 to select the path.
    const bool muFtLess = (mu * ft < tau0);
    const double e = (mu > 0.0 && !muFtLess) ? (tau0 / mu) : ft;
    if (!std::isfinite(e) || !(e >= 0.0)) {
        return 0.0;
    }
    // Initialize curMin cleanly from segment 1 (lMaxTension applies only if mu*ft <= tau0).
    double curMin = std::numeric_limits<double>::infinity();
    for (int i = 0; i < kSamples; ++i) {
        const double u = static_cast<double>(i) / static_cast<double>(kSamples - 1);
        const double s = e * (1.0 - u);
        const double t = std::max(tau0 - mu * s, 0.0);
        if (!evalPoint(s, t, curMin)) {
            return 0.0;
        }
    }
    if (muFtLess) {
        const double tTop = tau0 - mu * ft;
        for (int i = 0; i < kSamples; ++i) {
            const double u = static_cast<double>(i) / static_cast<double>(kSamples - 1);
            const double s = ft;
            const double t = tTop * u;
            if (!evalPoint(s, t, curMin)) {
                return 0.0;
            }
        }
    }
    return (std::isfinite(curMin) && curMin > 0.0) ? curMin : 0.0;
}

// Round 20 P4a/P4b build-time snap-back guard: ensures eta > 0 across the entire
// tension-shear cracking envelope and w = G_fII/ft - c0/(2*Ks) > 0 for any
// residual shear factor in [0, 1], with a 1e-9 rounding margin against
// guard/kernel discrepancy. Populates a precise, actionable reasonOut when
// supplied (naming invalid parameters instead of L_max=0, and distinguishing
// tension-ruled, -shearLocking short-face, and shear-ruled limits).
inline bool checkP4aSnapBackGuard(
    double L,
    double E,
    double Gs,
    double ft,
    double tau0,
    double Gf,
    double GfII = 0.0,
    double* lMaxOut = nullptr,
    std::string* reasonOut = nullptr,
    bool shearLocking = false,
    double shearCf = 1.0,
    bool principal = false,
    double mu = 0.0)
{
    auto failInvalid = [&](const char* name, double val, const char* req) -> bool {
        if (lMaxOut != nullptr) *lMaxOut = 0.0;
        if (reasonOut != nullptr) {
            std::ostringstream oss;
            oss << "invalid " << name << "=" << val << " (must be " << req << " when -gf is given)";
            *reasonOut = oss.str();
        }
        return false;
    };

    if (!std::isfinite(L) || !(L > 0.0)) return failInvalid("L", L, "finite and > 0");
    if (!std::isfinite(E) || !(E > 0.0)) return failInvalid("E", E, "finite and > 0");
    if (!std::isfinite(Gs) || !(Gs >= 0.0)) return failInvalid("Gs", Gs, "finite and >= 0");
    if (!std::isfinite(ft) || !(ft > 0.0)) return failInvalid("ft", ft, "finite and > 0");
    if (!std::isfinite(tau0) || !(tau0 >= 0.0)) return failInvalid("tau0", tau0, "finite and >= 0");
    if (!std::isfinite(Gf) || !(Gf > 0.0)) return failInvalid("Gf", Gf, "finite and > 0");
    if (!std::isfinite(GfII) || GfII < 0.0) return failInvalid("GfII", GfII, "finite and >= 0");
    if (!std::isfinite(mu) || mu < 0.0) return failInvalid("mu", mu, "finite and >= 0");

    if (principal) {
        if (!(tau0 > 0.0)) {
            if (lMaxOut != nullptr) *lMaxOut = 0.0;
            if (reasonOut != nullptr) {
                *reasonOut = "-principal requires tau0 > 0";
            }
            return false;
        }
        if (!(Gs > 0.0)) {
            if (lMaxOut != nullptr) *lMaxOut = 0.0;
            if (reasonOut != nullptr) {
                *reasonOut = "-principal requires G > 0";
            }
            return false;
        }
        if (!checkPrincipalTau0Floor(tau0, mu, ft)) {
            if (lMaxOut != nullptr) *lMaxOut = 0.0;
            if (reasonOut != nullptr) {
                std::ostringstream oss;
                oss << "-principal requires tau0 >= mu * ft (got tau0=" << tau0
                    << " < mu*ft=" << (mu * ft) << ")";
                *reasonOut = oss.str();
            }
            return false;
        }
    }

    const double lMaxTension = (2.0 * E * Gf) / (ft * ft);
    const double lMax = p4aLongestSpringLength(E, Gs, ft, tau0, Gf, GfII, principal, mu);
    if (lMaxOut != nullptr) {
        *lMaxOut = lMax;
    }
    if (!std::isfinite(lMaxTension) || !(lMaxTension > 0.0) ||
        !std::isfinite(lMax) || !(lMax > 0.0)) {
        if (reasonOut != nullptr) {
            std::ostringstream oss;
            oss << "non-finite or degenerate snap-back length limit (E=" << E
                << ", ft=" << ft << ", Gf=" << Gf << ")";
            *reasonOut = oss.str();
        }
        return false;
    }

    const double G2 = (GfII > 0.0) ? GfII : Gf;
    const bool okLen = (L < lMax * (1.0 - 1.0e-9));
    const bool okTension = ((Gf / ft - 0.5 * (ft * L / E)) > 0.0);
    const bool okShear = !(tau0 > 0.0 && Gs > 0.0) ||
                         ((G2 / ft - 0.5 * (tau0 * L / Gs)) > 0.0);
    if (okLen && okTension && okShear) {
        return true;
    }

    if (reasonOut != nullptr) {
        std::ostringstream oss;
        const bool tensionRuled = (lMax >= lMaxTension * (1.0 - 1.0e-12));
        if (principal) {
            oss << "-principal ";
        }
        if (tensionRuled) {
            oss << "snap-back violation (L=" << L << " exceeds L_max=" << lMax
                << " = 2*E*G_f/ft^2); use smaller blocks or supply a larger -gf";
        } else if (shearLocking && shearCf < 1.0 - 1.0e-12) {
            oss << "snap-back violation (L=" << L << " exceeds L_max=" << lMax
                << "; -shearLocking lowered G_s by factor " << shearCf
                << " because the face is short relative to L); "
                   "use -gridShear instead of -shearLocking in a grid, or supply a larger -gfII";
        } else {
            oss << "snap-back violation (L=" << L << " exceeds L_max=" << lMax
                << "); use smaller blocks, lower tau0, or supply a larger -gfII";
        }
        *reasonOut = oss.str();
    }
    return false;
}

// Mode-A crushed-joint compaction branch validation (-compactEps, -compactRatio).
// Shared by 2D/3D parsers (called after the option loop) and 2D/3D recvSelf.
// Normalizes a start within 1e-12 (relative) of 2.5 * eps_cu to 0.0 (default)
// so writing the default start explicitly keeps bit-identical saves.
inline bool checkCompaction(
    bool isConcrete,
    double eps_cu,
    double& compact_eps,
    double compact_ratio,
    bool hasCompactOption,
    std::string* reasonOut = nullptr)
{
    if (!hasCompactOption && compact_eps == 0.0 && compact_ratio == 1.0) {
        return true;
    }
    auto fail = [&](const std::string& msg) -> bool {
        if (reasonOut != nullptr) {
            *reasonOut = msg;
        }
        return false;
    };
    auto failOss = [&](auto&& writeMsg) -> bool {
        if (reasonOut != nullptr) {
            std::ostringstream oss;
            oss.precision(12);
            writeMsg(oss);
            *reasonOut = oss.str();
        }
        return false;
    };
    if (!isConcrete) {
        return fail("-compactEps and -compactRatio require -concrete");
    }
    if (!std::isfinite(eps_cu) || !(eps_cu > 0.0)) {
        return failOss([&](std::ostringstream& oss) {
            oss << "invalid concrete epsCu=" << eps_cu << " for compaction options";
        });
    }
    if (!std::isfinite(compact_ratio) || !(compact_ratio > 0.0) || !(compact_ratio <= 1.0)) {
        return failOss([&](std::ostringstream& oss) {
            oss << "invalid -compactRatio=" << compact_ratio << " (must be finite and in (0, 1])";
        });
    }
    if (!std::isfinite(compact_eps) || compact_eps < 0.0) {
        return failOss([&](std::ostringstream& oss) {
            oss << "invalid -compactEps=" << compact_eps << " (must be finite and in [2.5*epsCu, 1))";
        });
    }
    if (compact_eps > 0.0) {
        const double eL = 2.5 * eps_cu;
        if (compact_eps < eL * (1.0 - 1.0e-12)) {
            return failOss([&](std::ostringstream& oss) {
                oss << "invalid -compactEps=" << compact_eps
                    << " (must be >= 2.5*epsCu=" << eL << ")";
            });
        }
        if (compact_eps >= 1.0) {
            return failOss([&](std::ostringstream& oss) {
                oss << "invalid -compactEps=" << compact_eps << " (must be < 1)";
            });
        }
        if (std::fabs(compact_eps - eL) <= 1.0e-12 * eL) {
            compact_eps = 0.0;
        }
    }
    return true;
}

}  // namespace LadrunoAEM

#endif  // LadrunoAEMConcreteValidation_h
