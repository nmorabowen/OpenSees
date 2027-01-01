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

// LadrunoAEMKernel2D.h — header-only, OpenSees-free 2D Applied Element Method kernel.
//
// Shared single source of truth for BOTH:
//   - Mode A: LadrunoAEMInterface2D (2-node 6-DOF OpenSees Element, implicit + explicit)
//   - Mode F: LadrunoAEMPattern (LoadPattern-hosted native explicit collapse driver)
//
// No OpenSees types — raw double[] + STL + <cmath> only, so the C++ kernel is
// bit-for-bit oracle-tested against aem_prototypes/aem2d_oracle.py without building OpenSees.
//
// Formulation grounded in:
//   - Meguro & Tagel-Din (2000), JSCE 17(1), 21s-35s
//   - Meguro & Tagel-Din (2002), JNDS 24(1), 25-34
//   - ELS Theoretical Manual V9 (ASI, 2004-2022), §2.5-2.6, §3.1/3.5

#ifndef LadrunoAEMKernel2D_h
#define LadrunoAEMKernel2D_h

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <cstdint>
#include <vector>

#include "LadrunoAEMConcreteValidation.h"

namespace LadrunoAEMKernel2D {

// ---------------------------------------------------------------------------
// 1. Exact 2D polygon mass & rotational inertia about centroid
// ---------------------------------------------------------------------------

struct PolygonMassProps {
    double cx = 0.0;
    double cy = 0.0;
    double area = 0.0;
    double mass = 0.0;
    double iz = 0.0;
};

// verts: flat [x0, y0, x1, y1, ...], nVerts >= 3.
// Ensures positive area regardless of CW/CCW winding; writes CCW local vertices if outLocal != nullptr.
inline PolygonMassProps computePolygonMassProperties(
    const double* verts,
    int nVerts,
    double thickness,
    double rho,
    std::vector<double>* outLocalCCW = nullptr)
{
    PolygonMassProps out;
    if (nVerts < 3 || verts == nullptr) return out;

    double signedArea2 = 0.0;
    for (int i = 0; i < nVerts; ++i) {
        int j = (i + 1) % nVerts;
        signedArea2 += verts[2 * i] * verts[2 * j + 1] - verts[2 * j] * verts[2 * i + 1];
    }
    const bool flip = (signedArea2 < 0.0);
    std::vector<double> v(2 * nVerts);
    for (int i = 0; i < nVerts; ++i) {
        int src = flip ? (nVerts - 1 - i) : i;
        v[2 * i] = verts[2 * src];
        v[2 * i + 1] = verts[2 * src + 1];
    }

    double area = 0.0;
    double cxSum = 0.0;
    double cySum = 0.0;
    for (int i = 0; i < nVerts; ++i) {
        int j = (i + 1) % nVerts;
        double xi = v[2 * i], yi = v[2 * i + 1];
        double xj = v[2 * j], yj = v[2 * j + 1];
        double cr = xi * yj - xj * yi;
        area += cr;
        cxSum += (xi + xj) * cr;
        cySum += (yi + yj) * cr;
    }
    area *= 0.5;
    if (area <= 0.0) return out;

    double cx = cxSum / (6.0 * area);
    double cy = cySum / (6.0 * area);

    double jz = 0.0;
    for (int i = 0; i < nVerts; ++i) {
        int j = (i + 1) % nVerts;
        double lxi = v[2 * i] - cx, lyi = v[2 * i + 1] - cy;
        double lxj = v[2 * j] - cx, lyj = v[2 * j + 1] - cy;
        double lcr = lxi * lyj - lxj * lyi;
        jz += lcr * (lxi * lxi + lxi * lxj + lxj * lxj + lyi * lyi + lyi * lyj + lyj * lyj);
    }
    jz /= 12.0;

    out.cx = cx;
    out.cy = cy;
    out.area = area;
    out.mass = rho * area * thickness;
    out.iz = rho * thickness * jz;

    if (outLocalCCW != nullptr) {
        outLocalCCW->resize(2 * nVerts);
        for (int i = 0; i < nVerts; ++i) {
            (*outLocalCCW)[2 * i] = v[2 * i] - cx;
            (*outLocalCCW)[2 * i + 1] = v[2 * i + 1] - cy;
        }
    }
    return out;
}

// ---------------------------------------------------------------------------
// 2. Material & Spring State Structures
// ---------------------------------------------------------------------------

enum MatrixMatKind {
    MAT_ELASTIC = 0,
    MAT_CONCRETE = 1,
    MAT_GF_ONLY = 2
};

struct MatrixMat2D {
    double E = 25.0e9;
    double G = 10.4e9;
    int kind = MAT_ELASTIC;
    double ft = 2.5e6;
    double fc = 30.0e6;
    double eps_c0 = 0.002;
    double eps_cu = 0.006;
    double tau0 = 3.0e6;
    double mu = 0.7;
    double res_shear_factor = 0.25;
    double eps_sep = 0.10;
    double min_stiff_factor = 1.0e-4;
    double tension_softening_eps = 0.002;
    // Mesh-objective Mode-I fracture energy G_f (J/m^2, Ibrahimbegovic 2009 §8.4).
    // When Gf > 0 on MAT_CONCRETE, activates P4a coupled tension-shear softening
    // (default shear fracture energy G_fII = G_f unless GfII > 0 is given).
    double Gf = 0.0;
    // Optional Mode-II shear fracture energy G_fII (J/m^2, Round 20 P4a).
    // When <= 0, defaults to Gf.
    double GfII = 0.0;
    // Physical opening-jump separation threshold w_sep (m).
    // When w_sep > 0, overrides strain-based eps_sep using sqrt(max(dn,0)^2 + ds^2) >= w_sep.
    double w_sep = 0.0;
    // Round 20 P4b (-principal): principal-tension cracking using neighbour block stress sigma2.
    bool principal = false;
    // Mode-A crushed-joint compaction branch options (-compactEps, -compactRatio).
    // compact_eps == 0.0 uses the default start 2.5 * eps_cu; compact_ratio in (0, 1].
    double compact_eps = 0.0;
    double compact_ratio = 1.0;
};

// Irwin / Bazant snap-back monotonicity check: L < 2 * E * G_f / ft^2.
inline bool checkSnapBackGuard2D(
    double L, double E, double ft, double Gf, double* lMaxOut = nullptr)
{
    if (!(E > 0.0) || !(ft > 0.0) || !(Gf > 0.0) || !(L > 0.0)) {
        if (lMaxOut != nullptr) *lMaxOut = 0.0;
        return false;
    }
    const double lMax = (2.0 * E * Gf) / (ft * ft);
    if (lMaxOut != nullptr) *lMaxOut = lMax;
    return (Gf / ft - 0.5 * (ft * L / E)) > 0.0;
}

struct RebarMat2D {
    double Es = 200.0e9;
    double Gs = 77.0e9;
    double fy = 420.0e6;
    double fu = 550.0e6;
    double hardening = 0.01;
    double eps_u = 0.12;
    double shear_weight = 0.2;
    double softening_factor = 0.1;
};

struct MatrixSpringState {
    bool cracked = false;
    bool cut = false;
    double eps_max_t = 0.0;
    double eps_max_c = 0.0;
    double eps_p_c = 0.0;
    double eps_cut_c = 0.0;  // Mode F: compressive strain at a crushing cut. Mode A: e0, the strain of a strip that hangs outside its partner (ADR 310 D10)
    double gam_p = 0.0;      // committed plastic shear slip strain on cracked face (Round 20 P2)
    double sig_c = 0.0;
    double tau_c = 0.0;
    double z = 0.0;          // P4a largest r reached (0 = whole/uncracked spring)
    double x = 0.0;          // P4a dimensionless softening variable (h = exp(-x), g = h/z)
};

struct RebarSpringState {
    bool cut = false;
    double eps_p = 0.0;
    double alpha_back = 0.0;
    double sig_c = 0.0;
    double tau_c = 0.0;
    double soften_rem = 1.0;
    double eps_cut = 0.0;
    double eps_max_cut = 0.0;
};

struct MatrixSpring2D {
    double r1_0[2] = {0.0, 0.0};
    double r2_0[2] = {0.0, 0.0};
    double area = 0.0;
    double L = 1.0;
    double shear_cf = 1.0;
    double strip_y = 0.0;   // undeformed spring-strip centre along face tangent t0
    double strip_d = 0.0;   // undeformed spring-strip width (b / nSprings)
    MatrixSpringState state;
    MatrixSpringState trial;
};

struct RebarSpring2D {
    double r1_0[2] = {0.0, 0.0};
    double r2_0[2] = {0.0, 0.0};
    double area = 0.0;
    double L = 1.0;
    double axis0[2] = {1.0, 0.0};
    RebarMat2D mat;
    RebarSpringState state;
    RebarSpringState trial;
};

struct Interface2DData {
    int bi = -1;
    int bj = -1;
    double n0[2] = {1.0, 0.0};
    double t0[2] = {0.0, 1.0};
    double L = 1.0;
    double b = 1.0;
    MatrixMat2D mat;
    std::vector<MatrixSpring2D> springs;
    std::vector<RebarSpring2D> rebars;
    bool separated = false;
    bool apart = false;     // Mode A (#1467/#1477): slid off or turned >= 90 deg -> permanently zero until reset
    bool cut_rebar_on_matrix_sep = true;
    // Round 20 P4b (-principal): mean neighbour block stress along the face tangent t0
    // formed at the last commit (Pa, tension positive), plus per-spring frozen onset
    // factor k (allocated only when mat.principal == true so MatrixSpringState keeps
    // its exact 80-byte pre-P4b layout).
    double sigma2 = 0.0;
    std::vector<double> springK;
    std::vector<double> springKTrial;
};

// Build uniform face springs between block i (ci) and block j (cj) along segment [p0, p1].
inline Interface2DData makeInterface2D(
    int bi,
    int bj,
    const double ci[2],
    const double cj[2],
    const double p0[2],
    const double p1[2],
    double thickness,
    int nSprings,
    const MatrixMat2D& mat,
    bool useShearLockingCF = false,
    bool cutRebarOnMatrixSep = true,
    bool useGridShear = false)
{
    Interface2DData iface;
    iface.bi = bi;
    iface.bj = bj;
    iface.mat = mat;
    iface.cut_rebar_on_matrix_sep = cutRebarOnMatrixSep;

    double sx = p1[0] - p0[0];
    double sy = p1[1] - p0[1];
    double bLen = std::hypot(sx, sy);
    iface.b = bLen;

    double t0x = sx / bLen;
    double t0y = sy / bLen;
    double n0x = t0y;
    double n0y = -t0x;

    double dcx = cj[0] - ci[0];
    double dcy = cj[1] - ci[1];
    if (dcx * n0x + dcy * n0y < 0.0) {
        n0x = -n0x;
        n0y = -n0y;
        t0x = -t0x;
        t0y = -t0y;
    }
    iface.n0[0] = n0x;
    iface.n0[1] = n0y;
    iface.t0[0] = t0x;
    iface.t0[1] = t0y;

    double L = dcx * n0x + dcy * n0y;
    if (L < 1.0e-9) L = 1.0e-9;
    iface.L = L;

    double cf = 1.0;
    if (useGridShear) {
        // Round 20 P5: rigid-block grid shear stiffness requires 2G in face shear springs.
        cf = 2.0;
    } else if (useShearLockingCF && mat.E > 0.0 && bLen > 0.0) {
        cf = 1.0 / ((mat.G * L * L) / (mat.E * bLen * bLen) + 0.5);
        if (cf > 1.0) cf = 1.0;
    }

    double d = bLen / static_cast<double>(nSprings);
    double As = d * thickness;
    iface.springs.resize(static_cast<size_t>(nSprings));
    if (mat.principal) {
        iface.springK.assign(static_cast<size_t>(nSprings), 0.0);
        iface.springKTrial.assign(static_cast<size_t>(nSprings), 0.0);
    }
    const double midX = 0.5 * (p0[0] + p1[0]);
    const double midY = 0.5 * (p0[1] + p1[1]);
    for (int s = 0; s < nSprings; ++s) {
        double xi = (static_cast<double>(s) + 0.5) / static_cast<double>(nSprings);
        double px = p0[0] + xi * sx;
        double py = p0[1] + xi * sy;
        MatrixSpring2D& sp = iface.springs[static_cast<size_t>(s)];
        sp.r1_0[0] = px - ci[0];
        sp.r1_0[1] = py - ci[1];
        sp.r2_0[0] = px - cj[0];
        sp.r2_0[1] = py - cj[1];
        sp.area = As;
        sp.L = L;
        sp.shear_cf = cf;
        sp.strip_y = (px - midX) * t0x + (py - midY) * t0y;
        sp.strip_d = d;
    }
    return iface;
}

inline void addRebarSpring2D(
    Interface2DData& iface,
    const double ci[2],
    const double cj[2],
    const double pt[2],
    double area,
    const double axis[2],
    const RebarMat2D& rmat)
{
    double alen = std::hypot(axis[0], axis[1]);
    if (alen <= 0.0) return;
    RebarSpring2D rb;
    rb.r1_0[0] = pt[0] - ci[0];
    rb.r1_0[1] = pt[1] - ci[1];
    rb.r2_0[0] = pt[0] - cj[0];
    rb.r2_0[1] = pt[1] - cj[1];
    rb.area = area;
    rb.L = iface.L;
    rb.axis0[0] = axis[0] / alen;
    rb.axis0[1] = axis[1] / alen;
    rb.mat = rmat;
    iface.rebars.push_back(rb);
}

// ---------------------------------------------------------------------------
// 3. Spring Constitutive Evaluators (stateless trial from committed state)
// ---------------------------------------------------------------------------

struct SpringResponse {
    double sig = 0.0;
    double tau = 0.0;
    double Et = 0.0;         // d(sig)/d(eps)
    double dSig_dGam = 0.0;  // d(sig)/d(gam)
    double dTau_dEps = 0.0;  // d(tau)/d(eps) (e.g., Mohr-Coulomb cross-term)
    double Gt = 0.0;         // d(tau)/d(gam)
};

// Helper: P4b (-principal) 2D closed-crack shear cohesion c(k, sn) at sn <= 0.
inline double p4bCohesion2D(const MatrixMat2D& mat, double k, double sn)
{
    if (!(k > 0.0)) return mat.tau0;
    constexpr double kBet = 0.05;
    double m = std::sqrt(k);
    if (m * (1.0 - kBet) > 1.0) m = 1.0 / (1.0 - kBet);
    if (!(m > 0.0)) return mat.tau0;
    const double ft = mat.ft;
    double y = -sn / ft;
    const double yMax = 1.0 / (m * m) - 1.0 + kBet;
    if (y > yMax) y = yMax;
    if (y < 0.0) y = 0.0;
    const double v = ft * std::sqrt(1.0 + y) / m - mat.mu * ft * y;
    if (v < mat.tau0) {
        return (v > 0.0) ? v : 0.0;
    }
    return mat.tau0;
}

// Helper: accumulate body-frame block stress tensors Si[4], Sj[4] (2x2 row-major)
// from a 2D AEM interface's matrix springs (bars excluded). Reads trial traction
// so separated Mode-A faces that still carry compression are included.
template <bool kUseTrial = true>
inline void addBlockStress2D(
    const Interface2DData& f,
    double thi,
    double thj,
    bool corotational,
    double Si[4],
    double Sj[4])
{
    if (f.springs.empty() || f.apart) return;
    const double d = corotational ? (0.5 * (thj - thi)) : 0.0;
    const double c = std::cos(d);
    const double s = std::sin(d);
    double Fn = 0.0, Ft = 0.0;
    double An[2] = {0.0, 0.0};
    double At[2] = {0.0, 0.0};
    for (size_t idx = 0; idx < f.springs.size(); ++idx) {
        const MatrixSpring2D& sp = f.springs[idx];
        const MatrixSpringState& st = kUseTrial ? sp.trial : sp.state;
        const double fn = st.sig_c * sp.area;
        const double fs = st.tau_c * sp.area;
        Fn += fn;
        Ft += fs;
        An[0] += fn * sp.r1_0[0];
        An[1] += fn * sp.r1_0[1];
        At[0] += fs * sp.r1_0[0];
        At[1] += fs * sp.r1_0[1];
    }
    const double cc[2] = {
        f.springs[0].r2_0[0] - f.springs[0].r1_0[0],
        f.springs[0].r2_0[1] - f.springs[0].r1_0[1]
    };
    const double ni[2] = {c * f.n0[0] - s * f.n0[1], s * f.n0[0] + c * f.n0[1]};
    const double ti[2] = {c * f.t0[0] - s * f.t0[1], s * f.t0[0] + c * f.t0[1]};
    const double nj[2] = {c * f.n0[0] + s * f.n0[1], -s * f.n0[0] + c * f.n0[1]};
    const double tj[2] = {c * f.t0[0] + s * f.t0[1], -s * f.t0[0] + c * f.t0[1]};
    for (int a = 0; a < 2; ++a) {
        for (int b = 0; b < 2; ++b) {
            Si[2 * a + b] += ni[a] * An[b] + ti[a] * At[b];
            Sj[2 * a + b] -= nj[a] * (An[b] + Fn * cc[b]) + tj[a] * (At[b] + Ft * cc[b]);
        }
    }
}

#ifndef LADRUNO_AEM_NOINLINE
#ifdef _MSC_VER
#define LADRUNO_AEM_NOINLINE __declspec(noinline)
#define LADRUNO_AEM_FORCEINLINE __forceinline
#else
#define LADRUNO_AEM_NOINLINE __attribute__((noinline))
#define LADRUNO_AEM_FORCEINLINE __attribute__((always_inline)) inline
#endif
#endif

// Shared strip overlap fraction a in [0, 1] and slope da/d(ds) for a strip
// [y - d/2, y + d/2] inside a face of width B after tangential slip ds.
inline void evalStripShare2D(
    double y, double d, double B, double ds, double& aOut, double& daDdsOut)
{
    if (!(d > 0.0) || !(B > 0.0)) {
        aOut = 1.0;
        daDdsOut = 0.0;
        return;
    }
    const double H = 0.5 * (B - std::fabs(ds));
    const double halfD = 0.5 * d;
    const double top = std::min(y + halfD, H);
    const double low = std::max(y - halfD, -H);
    if (top <= low) {
        aOut = 0.0;
        daDdsOut = 0.0;
        return;
    }
    const int nCut = ((y + halfD > H) ? 1 : 0) + ((y - halfD < -H) ? 1 : 0);
    const double sgn = (ds > 0.0) ? 1.0 : ((ds < 0.0) ? -1.0 : 0.0);
    aOut = (top - low) / d;
    daDdsOut = -static_cast<double>(nCut) * sgn / (2.0 * d);
}

// Shared compression curve of a 2D concrete spring (Round 20 P3), called with
// ec = -eps for whole springs and ec = e - e0 for Mode-A cut springs (#1477).
inline void evalCompressionCurve2D(
    double ec,
    const MatrixMat2D& mat,
    const MatrixSpringState& comm,
    MatrixSpringState& tr,
    double& sigOut,
    double& etOut)
{
    auto compEnv = [&](double eMag, double& sMag, double& etEnv) {
        if (eMag <= mat.eps_c0) {
            const double r = eMag / mat.eps_c0;
            const double k = (mat.fc > 0.0 && mat.eps_c0 > 0.0)
                ? (mat.E * mat.eps_c0 / mat.fc)
                : 2.0;
            if (k > 1.0 + 1.0e-9) {
                const double denom = 1.0 + (k - 2.0) * r;
                sMag = mat.fc * (k * r - r * r) / denom;
                etEnv = (mat.fc / mat.eps_c0)
                    * (k - 2.0 * r - (k - 2.0) * r * r) / (denom * denom);
            } else {
                const double sLin = mat.E * eMag;
                if (sLin < mat.fc) {
                    sMag = sLin;
                    etEnv = (r < 1.0) ? mat.E : 0.0;
                } else {
                    sMag = mat.fc;
                    etEnv = 0.0;
                }
            }
        } else if (eMag < mat.eps_cu) {
            double denom = mat.eps_cu - mat.eps_c0;
            if (denom < 1.0e-9) denom = 1.0e-9;
            const double frac = (eMag - mat.eps_c0) / denom;
            sMag = mat.fc * (1.0 - 0.85 * frac);
            etEnv = -0.85 * mat.fc / denom;
        } else {
            sMag = 0.15 * mat.fc;
            etEnv = 0.0;
        }
    };

    if (ec >= comm.eps_max_c) {
        double sMag = 0.0;
        compEnv(ec, sMag, etOut);
        sigOut = -sMag;
        if (ec > tr.eps_max_c) {
            tr.eps_max_c = ec;
            const double r = ec / mat.eps_c0;
            const double pRatio = r - 0.85 * (1.0 - std::exp(-1.2 * r));
            const double epMaekawa = mat.eps_c0 * ((pRatio > 0.0) ? pRatio : 0.0);
            // Cap plastic strain at the elastic-unloading ceiling ec - sMag/E
            // so unloading at slope <= E always meets the envelope point with
            // zero stress jump (Round 20 P3).
            double epMax = (mat.E > 0.0) ? (ec - sMag / mat.E) : 0.0;
            if (epMax < 0.0) epMax = 0.0;
            const double epNew = (epMaekawa < epMax) ? epMaekawa : epMax;
            if (epNew > tr.eps_p_c) tr.eps_p_c = epNew;
        }
    } else {
        double sPeak = 0.0, dummyEt = 0.0;
        compEnv(comm.eps_max_c, sPeak, dummyEt);
        const double denom = comm.eps_max_c - comm.eps_p_c;
        if (!(sPeak > 0.0) || !(denom > 0.0)) {
            sigOut = 0.0;
            etOut = 0.0;
        } else {
            double kUn = sPeak / denom;
            if (kUn > mat.E) kUn = mat.E;
            // Anchor the unloading line at (comm.eps_max_c, sPeak) for exact
            // C0 continuity on unloading reversal.
            const double sUn = sPeak - kUn * (comm.eps_max_c - ec);
            if (sUn <= 0.0) {
                sigOut = 0.0;
                etOut = 0.0;
            } else {
                sigOut = -sUn;
                etOut = kUn;
            }
        }
    }
}

// Mode-A post-cut contact law for one 2D spring (#1477, #1467; ADR 310 D10).
// Shared by evalMatrixSpringP4a and evalMatrixSpringPrincipal.
inline SpringResponse evalModeACutSpring2D(
    double eps,
    double gam,
    const MatrixMat2D& mat,
    const MatrixSpringState& comm,
    MatrixSpringState& tr,
    double springL,
    double gEff,
    double stripY,
    double stripD,
    double faceB,
    bool justCut)
{
    tr.cracked = true;
    tr.cut = true;

    const double g = (justCut && !(comm.sig_c < 0.0) && comm.z > 0.0)
        ? (std::exp(-comm.x) / comm.z)
        : 1.0;

    const double ds = gam * springL;
    double a = 1.0, daDds = 0.0;
    evalStripShare2D(stripY, stripD, faceB, ds, a, daDds);

    const double e = -eps;
    const double ePos = (e > 0.0) ? e : 0.0;
    const double e0Prev = justCut ? 0.0 : comm.eps_cut_c;
    const double e0 = (a > 0.0) ? std::min(e0Prev, ePos) : ePos;
    tr.eps_cut_c = e0;

    const double eEff = e - e0;
    const double eS = std::max(2.5 * mat.eps_cu, mat.compact_eps);
    const double eM = std::max(eEff, comm.eps_max_c);

    double s0 = 0.0;
    double etPush = 0.0;
    if (a > 0.0 && eEff > 0.0) {
        if (eM > eS) {
            tr.eps_max_c = eM;
            const double k = mat.compact_ratio;
            const double eU = (1.0 - k) * eM + k * eS;                            // exactly eS for k = 1
            const double cR = (mat.E > 0.0) ? (eU - 0.15 * mat.fc / mat.E) : eU;  // keep this order
            if (eEff > cR) {
                s0 = mat.E * (eEff - cR);
                etPush = (eEff >= comm.eps_max_c) ? k * mat.E : mat.E;
            }
        } else {
            double sigComp = 0.0, etComp = 0.0;
            evalCompressionCurve2D(eEff, mat, comm, tr, sigComp, etComp);
            s0 = -sigComp;
            etPush = etComp;
        }
    }

    SpringResponse res;
    res.sig = -a * s0;
    res.Et = a * etPush;
    res.dSig_dGam = -s0 * daDds * springL;

    const double cap = -mat.mu * res.sig;
    double tau = 0.0;
    double dTauDEps = 0.0;
    double Gt = 0.0;
    if (cap > 0.0 && gEff > 0.0) {
        const double tTrial = g * gEff * (gam - comm.gam_p);
        const double b = std::fabs(tTrial);
        // A cut spring sitting on its friction limit (within rounding) sticks so
        // Newmark's start-of-step re-evaluation at the committed pose uses the
        // stick tangent (ADR 310 D10).
        const double slipMargin =
            cap * (1.0 + 1.0e-10)
            + 8.0 * DBL_EPSILON * gEff * (std::fabs(gam) + std::fabs(comm.gam_p));
        if (b > slipMargin) {
            const double u = (tTrial >= 0.0) ? 1.0 : -1.0;
            tau = u * cap;
            dTauDEps = u * (-mat.mu * res.Et);
            Gt = u * (-mat.mu * res.dSig_dGam);
        } else {
            tau = tTrial;
            dTauDEps = 0.0;
            Gt = g * gEff;
        }
    }
    tr.gam_p = (gEff > 0.0) ? (gam - tau / gEff) : gam;

    res.tau = tau;
    res.dTau_dEps = dTauDEps;
    res.Gt = Gt;
    tr.sig_c = res.sig;
    tr.tau_c = res.tau;
    return res;
}

inline SpringResponse evalMatrixSpringP4a(
    double eps,
    double gam,
    const MatrixMat2D& mat,
    const MatrixSpringState& comm,
    MatrixSpringState& tr,
    bool compressionContactAfterCut = false,
    double springL = 1.0,
    double cutCompBarrierRatio = 0.0,
    double shearFactor = 1.0,
    double stripY = 0.0,
    double stripD = 0.0,
    double faceB = 0.0)
{
    tr = comm;
    SpringResponse out;
    const double gEff = mat.G * shearFactor;

    if (mat.kind == MAT_ELASTIC) {
        out.sig = mat.E * eps;
        out.tau = gEff * gam;
        out.Et = mat.E;
        out.Gt = gEff;
        tr.sig_c = out.sig;
        tr.tau_c = out.tau;
        return out;
    }

    auto cutResponseModeF = [&]() -> SpringResponse {
        tr.cracked = true;
        tr.cut = true;
        SpringResponse res;
        if (cutCompBarrierRatio > 0.0 && eps < 0.0) {
            // Mode-F continuous solid-body compression barrier on cut springs while
            // the parent interface is still bonded (before ContactEngine2D takes over).
            // Starts at exact zero stress at the recorded cut onset (-tr.eps_cut_c):
            //   - crushing cut: eps_cut_c = -eps at the cut step (zero jump even on overshoot)
            //   - tension/shear cut: eps_cut_c = 0.0 (resists closure at eps = 0)
            const double eOver = (-eps) - tr.eps_cut_c;
            if (eOver > 0.0) {
                const double eBar = cutCompBarrierRatio * mat.E;
                res.sig = -eBar * eOver;
                res.Et = eBar;
            }
        }
        tr.sig_c = res.sig;
        tr.tau_c = 0.0;
        return res;
    };

    if (comm.cut) {
        if (compressionContactAfterCut) {
            return evalModeACutSpring2D(
                eps, gam, mat, comm, tr, springL, gEff, stripY, stripD, faceB, false);
        }
        return cutResponseModeF();
    }

    const double epsPos = (eps > 0.0) ? eps : 0.0;
    const double sepNorm = std::hypot(epsPos, gam);
    const bool sepReached = (mat.w_sep > 0.0)
        ? (sepNorm * springL >= mat.w_sep)
        : (sepNorm >= mat.eps_sep);
    if (sepReached || (-eps) >= 2.5 * mat.eps_cu) {
        if (compressionContactAfterCut) {
            return evalModeACutSpring2D(
                eps, gam, mat, comm, tr, springL, gEff, stripY, stripD, faceB, true);
        }
        if ((-eps) >= 2.5 * mat.eps_cu) {
            tr.eps_cut_c = -eps;
            if (tr.eps_max_c < -eps) {
                tr.eps_max_c = -eps;
            }
        } else {
            tr.eps_cut_c = 0.0;
        }
        return cutResponseModeF();
    }

    const double eps_cr = mat.ft / mat.E;

    auto evalCompression = [&](double& sigOut, double& etOut) {
        evalCompressionCurve2D(-eps, mat, comm, tr, sigOut, etOut);
    };

    // Round 20 P4a: coupled tension-shear fracture softening law for concrete
    // springs with -gf, tau0 > 0, and Gs > 0 (reference: p4a_law.py).
    // Leaves -concrete without -gf, -gf without -concrete (MAT_GF_ONLY),
    // and tau0 == 0 or Gs == 0 bit-identical.
    if (mat.kind == MAT_CONCRETE && mat.Gf > 0.0 && mat.ft > 0.0 &&
        mat.tau0 > 0.0 && gEff > 0.0) {
        const double L = springL;
        const double invL = (L > 0.0) ? (1.0 / L) : 0.0;
        const double dn = eps * L;
        const double ds = gam * L;
        const double Kn = mat.E * invL;
        const double Ks = gEff * invL;
        const double G2 = (mat.GfII > 0.0) ? mat.GfII : mat.Gf;
        const double c0 = std::max(0.0, 1.0 - mat.res_shear_factor) * mat.tau0;
        const double w = G2 / mat.ft - c0 / (2.0 * Ks);
        const double etaS = (G2 * Ks) / (mat.ft * mat.tau0) - 0.5;

        double sn = 0.0;
        double Dn[2] = {0.0, 0.0};
        bool closed = false;

        if (eps >= 0.0) {
            if (eps > tr.eps_max_t) tr.eps_max_t = eps;
            sn = Kn * dn;
            Dn[0] = Kn;
            closed = false;
        } else {
            double sigComp = 0.0;
            double EtComp = 0.0;
            evalCompression(sigComp, EtComp);
            // Open or closed is decided by the kernel's sigma, not by dn.
            // A crushed spring with sigma == 0 at negative strain is open with a = 0.
            if (sigComp < 0.0) {
                sn = sigComp;
                Dn[0] = EtComp * invL;
                closed = true;
            } else {
                sn = 0.0;
                Dn[0] = 0.0;
                closed = false;
            }
        }

        const bool wasClosed = (comm.sig_c < 0.0);
        double z = comm.z;
        double x = comm.x;
        double s = comm.gam_p * L;
        double Dz[2] = {0.0, 0.0};
        double Dx[2] = {0.0, 0.0};
        double T = Ks * (ds - s);
        double DT[2] = {0.0, Ks};

        auto slide2D = [&](double& zV, double DzV[2], double& xV, double DxV[2],
                           double& TV, double DTV[2], double C, const double DC[2]) {
            const double b = std::fabs(TV);
            const double h = std::exp(-xV);
            const double lim = C + c0 * h;
            if (b > lim && b > 0.0) {
                const double u = (TV >= 0.0) ? 1.0 : -1.0;
                if (!(w > 0.0)) {
                    // Snap-back fallback: drop cohesion cleanly to zero (exp(-1e6) == 0.0).
                    xV = std::max(xV, 1.0e6);
                    DxV[0] = 0.0;
                    DxV[1] = 0.0;
                    DTV[0] = u * DC[0];
                    DTV[1] = u * DC[1];
                    TV = u * C;
                    return;
                }
                const double Db0 = u * DTV[0];
                const double Db1 = u * DTV[1];
                const double invKsW = 1.0 / (Ks * w);
                const double dx = (b - lim) * invKsW;
                const double Ddx0 = (Db0 - DC[0] + c0 * h * DxV[0]) * invKsW;
                const double Ddx1 = (Db1 - DC[1] + c0 * h * DxV[1]) * invKsW;
                xV += dx;
                DxV[0] += Ddx0;
                DxV[1] += Ddx1;
                zV += etaS * dx;
                DzV[0] += etaS * Ddx0;
                DzV[1] += etaS * Ddx1;
                const double hNew = std::exp(-xV);
                const double limNew = C + c0 * hNew;
                const double Dl0 = DC[0] - c0 * hNew * DxV[0];
                const double Dl1 = DC[1] - c0 * hNew * DxV[1];
                DTV[0] = u * Dl0;
                DTV[1] = u * Dl1;
                TV = u * limNew;
            }
        };

        auto pay2D = [&](double& zV, double DzV[2], double& xV, double DxV[2],
                         double TV, const double DTV[2], bool opening) {
            const double h = std::exp(-xV);
            const double b = std::fabs(TV);
            if (b == 0.0 || (opening && h <= 1.0e-6)) {
                return;
            }
            const double g = h / zV;
            if (opening && !(g > 0.0)) {
                return;
            }
            const double Dg0 = -g * (DxV[0] + DzV[0] / zV);
            const double Dg1 = -g * (DxV[1] + DzV[1] / zV);
            const double u = (TV >= 0.0) ? 1.0 : -1.0;
            const double invTauZ = 1.0 / (mat.tau0 * zV);
            double q = b * invTauZ;
            double Dq0 = (u * DTV[0]) * invTauZ - (q / zV) * DzV[0];
            double Dq1 = (u * DTV[1]) * invTauZ - (q / zV) * DzV[1];
            if (q >= 1.0) {
                q = 1.0;
                Dq0 = 0.0;
                Dq1 = 0.0;
            }
            const double zpe = zV + etaS;
            const double v = zV / zpe;
            const double DvFac = etaS / (zpe * zpe);
            const double Dv0 = DvFac * DzV[0];
            const double Dv1 = DvFac * DzV[1];
            double dx = (1.0 - g) * q * q * v;
            double Ddx0 = -Dg0 * q * q * v + (1.0 - g) * 2.0 * q * Dq0 * v + (1.0 - g) * q * q * Dv0;
            double Ddx1 = -Dg1 * q * q * v + (1.0 - g) * 2.0 * q * Dq1 * v + (1.0 - g) * q * q * Dv1;
            if (opening) {
                const double invG = 1.0 / g;
                const double invG2 = invG * invG;
                Ddx0 = Ddx0 * invG - dx * Dg0 * invG2;
                Ddx1 = Ddx1 * invG - dx * Dg1 * invG2;
                dx *= invG;
            }
            zV += etaS * dx;
            DzV[0] += etaS * Ddx0;
            DzV[1] += etaS * Ddx1;
            xV += dx;
            DxV[0] += Ddx0;
            DxV[1] += Ddx1;
        };

        double sig = 0.0;
        double tau = 0.0;
        double K00 = 0.0, K01 = 0.0, K10 = 0.0, K11 = 0.0;

        if (closed) {
            if (z > 0.0 && !wasClosed) {
                const double gOld = std::exp(-x) / z;
                pay2D(z, Dz, x, Dx, T, DT, false);
                T *= gOld;
                DT[0] *= gOld;
                DT[1] *= gOld;
            }
            if (z == 0.0 && std::fabs(T) > mat.tau0 + mat.mu * (-sn)) {
                z = 1.0;
            }
            if (z > 0.0) {
                const double C = mat.res_shear_factor * mat.tau0 + mat.mu * (-sn);
                const double DC[2] = {-mat.mu * Dn[0], -mat.mu * Dn[1]};
                slide2D(z, Dz, x, Dx, T, DT, C, DC);
                s = ds - T / Ks;
            }
            sig = sn;
            tau = T;
            K00 = Dn[0];
            K01 = Dn[1];
            K10 = DT[0];
            K11 = DT[1];
        } else {
            if (wasClosed) {
                if (z == 0.0 && std::fabs(T) > mat.tau0) {
                    z = 1.0;
                }
                if (z > 0.0) {
                    const double Z2[2] = {0.0, 0.0};
                    slide2D(z, Dz, x, Dx, T, DT, mat.res_shear_factor * mat.tau0, Z2);
                    s = ds - T / Ks;
                    pay2D(z, Dz, x, Dx, T, DT, true);
                }
            }
            const double a = sn;
            const double b = std::fabs(T);
            double Db0 = 0.0, Db1 = 0.0;
            if (b > 0.0) {
                const double u = (T >= 0.0) ? 1.0 : -1.0;
                Db0 = u * DT[0];
                Db1 = u * DT[1];
            }
            const double r = a / mat.ft + b / mat.tau0;
            const double Dr0 = Dn[0] / mat.ft + Db0 / mat.tau0;
            const double Dr1 = Dn[1] / mat.ft + Db1 / mat.tau0;
            if (z == 0.0 && r > 1.0) {
                z = 1.0;
            }
            if (z > 0.0 && r > z) {
                const double A = mat.Gf * a * a + G2 * b * b;
                const double N = std::hypot(a, b);
                const double P = (a * a) / Kn + (b * b) / Ks;
                const double e1 = (A * r) / (mat.ft * N * P);
                const double eta = e1 - 0.5;
                if (eta > 0.0) {
                    const double N2 = N * N;
                    const double De0 = e1 * (
                        (2.0 * mat.Gf * a * Dn[0] + 2.0 * G2 * b * Db0) / A
                        + Dr0 / r
                        - (a * Dn[0] + b * Db0) / N2
                        - (2.0 * a * Dn[0] / Kn + 2.0 * b * Db0 / Ks) / P);
                    const double De1 = e1 * (
                        (2.0 * mat.Gf * a * Dn[1] + 2.0 * G2 * b * Db1) / A
                        + Dr1 / r
                        - (a * Dn[1] + b * Db1) / N2
                        - (2.0 * a * Dn[1] / Kn + 2.0 * b * Db1 / Ks) / P);
                    const double invEta = 1.0 / eta;
                    const double rzOverEta2 = (r - z) * invEta * invEta;
                    x += (r - z) * invEta;
                    Dx[0] += (Dr0 - Dz[0]) * invEta - rzOverEta2 * De0;
                    Dx[1] += (Dr1 - Dz[1]) * invEta - rzOverEta2 * De1;
                    z = r;
                    Dz[0] = Dr0;
                    Dz[1] = Dr1;
                } else {
                    // Snap-back fallback: drop cleanly to g = 0 (finite state, zero stress & tangent).
                    x = std::max(x, 1.0e6);
                    Dx[0] = 0.0;
                    Dx[1] = 0.0;
                    z = r;
                    Dz[0] = Dr0;
                    Dz[1] = Dr1;
                }
            }
            const double g = (z > 0.0) ? (std::exp(-x) / z) : 1.0;
            const double Dg0 = (z > 0.0) ? (-g * (Dx[0] + Dz[0] / z)) : 0.0;
            const double Dg1 = (z > 0.0) ? (-g * (Dx[1] + Dz[1] / z)) : 0.0;
            sig = g * a;
            tau = g * T;
            K00 = g * Dn[0] + a * Dg0;
            K01 = g * Dn[1] + a * Dg1;
            K10 = g * DT[0] + T * Dg0;
            K11 = g * DT[1] + T * Dg1;
            // At exact eps == 0.0 (open/closed kink), return the closed-side normal
            // stiffness Kn so free-normal-DOF Newton under simultaneous axial load
            // and shear cracking does not overshoot into compression and bounce.
            if (eps == 0.0) {
                K00 = Kn;
            }
        }

        tr.cracked = (z > 0.0);
        tr.z = z;
        tr.x = x;
        tr.gam_p = s * invL;
        tr.sig_c = sig;
        tr.tau_c = tau;
        out.sig = sig;
        out.tau = tau;
        out.Et = K00 * L;
        out.dSig_dGam = K01 * L;
        out.dTau_dEps = K10 * L;
        out.Gt = K11 * L;
        return out;
    }

    double sig = 0.0;
    double Et = 0.0;

    if (eps >= 0.0) {
        if (eps > tr.eps_max_t) tr.eps_max_t = eps;
        if (!comm.cracked && eps < eps_cr) {
            sig = mat.E * eps;
            Et = mat.E;
        } else {
            tr.cracked = true;
            if (mat.Gf > 0.0 && mat.ft > 0.0) {
                // Pre-P4a Mode-I G_f law preserved bit-for-bit for -gf without -concrete (MAT_GF_ONLY).
                const double dnCr = eps_cr * springL;
                const double wc = mat.Gf / mat.ft - 0.5 * dnCr;
                if (wc > 0.0) {
                    const bool onEnvelope = (!comm.cracked || eps >= comm.eps_max_t) && (eps >= eps_cr);
                    if (onEnvelope) {
                        const double wCur = (eps - eps_cr) * springL;
                        const double envSig = mat.ft * std::exp(-wCur / wc);
                        sig = envSig;
                        Et = -(envSig / wc) * springL;
                    } else {
                        const double epsRef = std::max(comm.eps_max_t, eps_cr);
                        const double wMax = (epsRef > eps_cr)
                            ? ((epsRef - eps_cr) * springL)
                            : 0.0;
                        const double envSig = mat.ft * std::exp(-wMax / wc);
                        if (epsRef <= 1.0e-12) {
                            sig = 0.0;
                            Et = 0.0;
                        } else {
                            const double sec = envSig / epsRef;
                            sig = sec * eps;
                            Et = sec;
                        }
                    }
                } else {
                    sig = 0.0;
                    Et = 0.0;
                }
            } else if (mat.tension_softening_eps > 0.0) {
                const bool onEnvelope = (!comm.cracked || eps >= comm.eps_max_t) && (eps >= eps_cr);
                if (onEnvelope) {
                    const double uOpen = eps - eps_cr;
                    const double envSig = mat.ft * std::exp(-3.0 * uOpen / mat.tension_softening_eps);
                    if (envSig < 1.0e-4 * mat.ft) {
                        sig = 0.0;
                        Et = 0.0;
                    } else {
                        sig = envSig;
                        Et = -(3.0 / mat.tension_softening_eps) * envSig;
                    }
                } else {
                    const double epsRef = std::max(comm.eps_max_t, eps_cr);
                    const double uOpen = (epsRef > eps_cr) ? (epsRef - eps_cr) : 0.0;
                    const double envSig = mat.ft * std::exp(-3.0 * uOpen / mat.tension_softening_eps);
                    if (envSig < 1.0e-4 * mat.ft || epsRef <= 1.0e-12) {
                        sig = 0.0;
                        Et = 0.0;
                    } else {
                        const double sec = envSig / epsRef;
                        sig = sec * eps;
                        Et = sec;
                    }
                }
            } else {
                sig = 0.0;
                Et = 0.0;
            }
        }
    } else {
        evalCompression(sig, Et);
    }

    // Mohr-Coulomb shear-normal envelope with incremental elastic-plastic slip
    // memory on cracked faces (ELS §3.1.14-3.1.15; Round 20 P2; #1429: scale G
    // inside the shear law so friction and cohesive strength stay physical).
    const double tauTrial = gEff * (gam - comm.gam_p);
    if (!tr.cracked) {
        double tauLim = 0.0;
        if (sig <= 0.0) {
            tauLim = mat.tau0 + mat.mu * (-sig);
        } else if (mat.ft > 0.0) {
            double f = 1.0 - sig / mat.ft;
            tauLim = mat.tau0 * ((f > 0.0) ? f : 0.0);
        }
        if (std::fabs(tauTrial) > tauLim) {
            tr.cracked = true;
        }
    }

    double tau = 0.0;
    double Gt = 0.0;
    double dTau_dEps = 0.0;
    if (!tr.cracked) {
        tau = tauTrial;
        Gt = gEff;
        tr.gam_p = comm.gam_p;
    } else if (sig >= 0.0) {
        // Cracked-open: zero shear stress; free slip absorbs tangential motion so
        // subsequent crack closure starts from zero elastic shear rather than snapping.
        tau = 0.0;
        Gt = 0.0;
        tr.gam_p = gam;
    } else {
        const double tauRes = mat.res_shear_factor * mat.tau0 + mat.mu * (-sig);
        if (!(tauRes > 0.0)) {
            tau = 0.0;
            Gt = 0.0;
            tr.gam_p = gam;
        } else if (std::fabs(tauTrial) <= tauRes) {
            // Elastic stick on closed crack
            tau = tauTrial;
            Gt = gEff;
            tr.gam_p = comm.gam_p;
        } else {
            // Coulomb slip return map from committed gam_p (idempotent across iterations)
            const double sgn = (tauTrial >= 0.0) ? 1.0 : -1.0;
            tau = sgn * tauRes;
            Gt = 0.0;
            // Exact coupled Mohr-Coulomb derivative: d(tau)/d(eps) = sgn * (-mu * d(sig)/d(eps))
            dTau_dEps = sgn * (-mat.mu * Et);
            tr.gam_p = (gEff > 0.0)
                ? (comm.gam_p + sgn * ((std::fabs(tauTrial) - tauRes) / gEff))
                : gam;
        }
    }

    tr.sig_c = sig;
    tr.tau_c = tau;
    out.sig = sig;
    out.tau = tau;
    out.Et = Et;
    out.dSig_dGam = 0.0;
    out.dTau_dEps = dTau_dEps;
    out.Gt = Gt;
    return out;
}

LADRUNO_AEM_NOINLINE inline SpringResponse evalMatrixSpringPrincipal(
    double eps,
    double gam,
    const MatrixMat2D& mat,
    const MatrixSpringState& comm,
    MatrixSpringState& tr,
    bool compressionContactAfterCut = false,
    double springL = 1.0,
    double cutCompBarrierRatio = 0.0,
    double shearFactor = 1.0,
    double sigma2 = 0.0,
    double commK = 0.0,
    double* trKOut = nullptr,
    double stripY = 0.0,
    double stripD = 0.0,
    double faceB = 0.0)
{
    if (trKOut != nullptr) {
        *trKOut = commK;
    }
    tr = comm;
    SpringResponse out;
    const double gEff = mat.G * shearFactor;

    if (mat.kind == MAT_ELASTIC) {
        out.sig = mat.E * eps;
        out.tau = gEff * gam;
        out.Et = mat.E;
        out.Gt = gEff;
        tr.sig_c = out.sig;
        tr.tau_c = out.tau;
        return out;
    }

    auto cutResponseModeF = [&]() -> SpringResponse {
        tr.cracked = true;
        tr.cut = true;
        SpringResponse res;
        if (cutCompBarrierRatio > 0.0 && eps < 0.0) {
            const double eOver = (-eps) - tr.eps_cut_c;
            if (eOver > 0.0) {
                const double eBar = cutCompBarrierRatio * mat.E;
                res.sig = -eBar * eOver;
                res.Et = eBar;
            }
        }
        tr.sig_c = res.sig;
        tr.tau_c = 0.0;
        return res;
    };

    if (comm.cut) {
        if (compressionContactAfterCut) {
            return evalModeACutSpring2D(
                eps, gam, mat, comm, tr, springL, gEff, stripY, stripD, faceB, false);
        }
        return cutResponseModeF();
    }

    const double epsPos = (eps > 0.0) ? eps : 0.0;
    const double sepNorm = std::hypot(epsPos, gam);
    const bool sepReached = (mat.w_sep > 0.0)
        ? (sepNorm * springL >= mat.w_sep)
        : (sepNorm >= mat.eps_sep);
    if (sepReached || (-eps) >= 2.5 * mat.eps_cu) {
        if (compressionContactAfterCut) {
            return evalModeACutSpring2D(
                eps, gam, mat, comm, tr, springL, gEff, stripY, stripD, faceB, true);
        }
        if ((-eps) >= 2.5 * mat.eps_cu) {
            tr.eps_cut_c = -eps;
            if (tr.eps_max_c < -eps) {
                tr.eps_max_c = -eps;
            }
        } else {
            tr.eps_cut_c = 0.0;
        }
        return cutResponseModeF();
    }

    const double eps_cr = mat.ft / mat.E;

    auto evalCompression = [&](double& sigOut, double& etOut) {
        evalCompressionCurve2D(-eps, mat, comm, tr, sigOut, etOut);
    };

    // Round 20 P4a / P4b: coupled tension-shear fracture softening law for concrete
    // springs with -gf, tau0 > 0, and Gs > 0 (reference: p4a_law.py / p4b_law.py).
    // Leaves -concrete without -gf, -gf without -concrete (MAT_GF_ONLY),
    // and tau0 == 0 or Gs == 0 bit-identical. Without mat.principal, bit-identical to P4a.
    if (mat.kind == MAT_CONCRETE && mat.Gf > 0.0 && mat.ft > 0.0 &&
        mat.tau0 > 0.0 && gEff > 0.0) {
        const double L = springL;
        const double invL = (L > 0.0) ? (1.0 / L) : 0.0;
        const double dn = eps * L;
        const double ds = gam * L;
        const double Kn = mat.E * invL;
        const double Ks = gEff * invL;
        const double G2 = (mat.GfII > 0.0) ? mat.GfII : mat.Gf;
        const bool usePrincipal = mat.principal;
        const double resEff = usePrincipal ? std::min(mat.res_shear_factor, 1.0) : mat.res_shear_factor;
        const double c0P4a = std::max(0.0, 1.0 - resEff) * mat.tau0;
        const double wP4a = G2 / mat.ft - c0P4a / (2.0 * Ks);
        const double etaSP4a = (G2 * Ks) / (mat.ft * mat.tau0) - 0.5;
        constexpr double kBet = 0.05;

        double sn = 0.0;
        double Dn[2] = {0.0, 0.0};
        bool closed = false;

        if (eps >= 0.0) {
            if (eps > tr.eps_max_t) tr.eps_max_t = eps;
            sn = Kn * dn;
            Dn[0] = Kn;
            closed = false;
        } else {
            double sigComp = 0.0;
            double EtComp = 0.0;
            evalCompression(sigComp, EtComp);
            // Open or closed is decided by the kernel's sigma, not by dn.
            // A crushed spring with sigma == 0 at negative strain is open with a = 0.
            if (sigComp < 0.0) {
                sn = sigComp;
                Dn[0] = EtComp * invL;
                closed = true;
            } else {
                sn = 0.0;
                Dn[0] = 0.0;
                closed = false;
            }
        }

        const bool wasClosed = (comm.sig_c < 0.0);
        double z = comm.z;
        double x = comm.x;
        double kVal = commK;
        double s = comm.gam_p * L;
        double Dz[2] = {0.0, 0.0};
        double Dx[2] = {0.0, 0.0};
        double T = Ks * (ds - s);
        double DT[2] = {0.0, Ks};

        // P4b helper: onset check for a whole spring (z == 0).
        auto onset2D = [&](double& zV, double& kV, double snTest, bool chord) {
            if (zV > 0.0) return;
            if (!usePrincipal) {
                const double b = std::fabs(T);
                const bool crackedNow = chord
                    ? ((snTest / mat.ft + b / mat.tau0) > 1.0)
                    : (b > mat.tau0 - mat.mu * snTest);
                if (crackedNow) zV = 1.0;
                return;
            }
            const double ft = mat.ft;
            const double kInit = 1.0 / std::max(1.0 - sigma2 / ft, 1.0e-4);
            const bool over = (sigma2 > ft) || ((T * kInit * T) / (ft * ft) > 1.0 - snTest / ft);
            const bool slides = (std::fabs(T) > mat.tau0 - mat.mu * snTest);
            const double sg = sigma2 - kBet * ft;
            const bool on = (over || slides || snTest > ft) && (snTest >= sg);
            if (!((over && on) || slides || snTest > ft)) {
                return;
            }
            zV = 1.0;
            if (snTest < 0.0 && !on) {
                kV = 0.0;
                return;
            }
            double so = comm.sig_c;
            const double tc = comm.tau_c;
            if (so < sg && sg <= snTest) {
                so = sg;
            }
            const double y = (kInit * tc) / ft;
            const double e = (tc * y) / ft;
            const double l = std::max(1.0 - so / ft, 1.0e-9);
            kV = (e <= l) ? kInit : (kInit * (l / e));
        };

        // P4b helper: shear strength t, etaS, m for 2D (constants of the crack).
        auto shearProps2D = [&](double kV, double& tOut, double& etaSOut, double& mOut) {
            if (!usePrincipal || !(kV > 0.0)) {
                tOut = mat.tau0;
                etaSOut = etaSP4a;
                mOut = 0.0;
                return;
            }
            double m = std::sqrt(kV);
            if (m * (1.0 - kBet) > 1.0) m = 1.0 / (1.0 - kBet);
            double t = mat.tau0;
            if (m * mat.tau0 > mat.ft) t = mat.ft / m;
            tOut = t;
            etaSOut = (G2 * Ks) / (mat.ft * t) - 0.5;
            mOut = m;
        };

        // P4b helper: cohesion c(k, sn) and Dc at sn <= 0.
        auto cohesion2D = [&](double kV, double snV, const double DnV[2], double m,
                              double& cOut, double DcOut[2]) {
            cOut = mat.tau0;
            DcOut[0] = 0.0;
            DcOut[1] = 0.0;
            if (!usePrincipal || !(kV > 0.0) || !(m > 0.0)) return;
            const double ft = mat.ft;
            double y = -snV / ft;
            double Dy[2] = {-DnV[0] / ft, -DnV[1] / ft};
            const double yMax = 1.0 / (m * m) - 1.0 + kBet;
            if (y > yMax) {
                y = yMax;
                Dy[0] = 0.0;
                Dy[1] = 0.0;
            }
            if (y < 0.0) {
                y = 0.0;
                Dy[0] = 0.0;
                Dy[1] = 0.0;
            }
            const double q = std::sqrt(1.0 + y);
            const double v = ft * q / m - mat.mu * ft * y;
            if (v < mat.tau0) {
                if (v > 0.0) {
                    cOut = v;
                    const double dvDy = ft / (2.0 * q * m) - mat.mu * ft;
                    DcOut[0] = dvDy * Dy[0];
                    DcOut[1] = dvDy * Dy[1];
                } else {
                    cOut = 0.0;
                    DcOut[0] = 0.0;
                    DcOut[1] = 0.0;
                }
            }
        };

        auto slide2D = [&](double kV, double& zV, double DzV[2], double& xV, double DxV[2],
                           double& TV, double DTV[2], double snV, const double DnV[2]) {
            double tS = mat.tau0, etaS = etaSP4a, m = 0.0;
            double c = mat.tau0, Dc[2] = {0.0, 0.0};
            double c0 = c0P4a, Dc0[2] = {0.0, 0.0};
            double C = resEff * mat.tau0 - mat.mu * snV;
            double DC[2] = {-mat.mu * DnV[0], -mat.mu * DnV[1]};
            double w = wP4a;
            if (usePrincipal) {
                shearProps2D(kV, tS, etaS, m);
                cohesion2D(kV, snV, DnV, m, c, Dc);
                C = resEff * c - mat.mu * snV;
                DC[0] = resEff * Dc[0] - mat.mu * DnV[0];
                DC[1] = resEff * Dc[1] - mat.mu * DnV[1];
                const double oneMinusRes = std::max(0.0, 1.0 - resEff);
                c0 = oneMinusRes * c;
                Dc0[0] = oneMinusRes * Dc[0];
                Dc0[1] = oneMinusRes * Dc[1];
                w = G2 / mat.ft - c0 / (2.0 * Ks);
            }
            const double b = std::fabs(TV);
            const double h = std::exp(-xV);
            const double lim = C + c0 * h;
            if (b > lim && b > 0.0) {
                const double u = (TV >= 0.0) ? 1.0 : -1.0;
                if (!(w > 0.0)) {
                    // Snap-back fallback: drop cohesion cleanly to zero (exp(-1e6) == 0.0).
                    xV = std::max(xV, 1.0e6);
                    DxV[0] = 0.0;
                    DxV[1] = 0.0;
                    DTV[0] = u * DC[0];
                    DTV[1] = u * DC[1];
                    TV = u * C;
                    return;
                }
                const double Db0 = u * DTV[0];
                const double Db1 = u * DTV[1];
                const double invKsW = 1.0 / (Ks * w);
                const double dx = (b - lim) * invKsW;
                const double Ddx0 = (Db0 - DC[0] + c0 * h * DxV[0] - h * Dc0[0]) * invKsW
                    + dx * Dc0[0] * (0.5 * invKsW);
                const double Ddx1 = (Db1 - DC[1] + c0 * h * DxV[1] - h * Dc0[1]) * invKsW
                    + dx * Dc0[1] * (0.5 * invKsW);
                xV += dx;
                DxV[0] += Ddx0;
                DxV[1] += Ddx1;
                zV += etaS * dx;
                DzV[0] += etaS * Ddx0;
                DzV[1] += etaS * Ddx1;
                const double hNew = std::exp(-xV);
                const double limNew = C + c0 * hNew;
                const double Dl0 = DC[0] - c0 * hNew * DxV[0] + hNew * Dc0[0];
                const double Dl1 = DC[1] - c0 * hNew * DxV[1] + hNew * Dc0[1];
                DTV[0] = u * Dl0;
                DTV[1] = u * Dl1;
                TV = u * limNew;
            }
        };

        auto pay2D = [&](double kV, double& zV, double DzV[2], double& xV, double DxV[2],
                         double TV, const double DTV[2], bool opening) {
            const double h = std::exp(-xV);
            const double b = std::fabs(TV);
            if (b == 0.0 || (opening && h <= 1.0e-6)) {
                return;
            }
            const double g = h / zV;
            if (opening && !(g > 0.0)) {
                return;
            }
            double tS = mat.tau0, etaS = etaSP4a, m = 0.0;
            if (usePrincipal) {
                shearProps2D(kV, tS, etaS, m);
            }
            const double Dg0 = -g * (DxV[0] + DzV[0] / zV);
            const double Dg1 = -g * (DxV[1] + DzV[1] / zV);
            const double u = (TV >= 0.0) ? 1.0 : -1.0;
            const double invTZ = 1.0 / (tS * zV);
            double q = b * invTZ;
            double Dq0 = (u * DTV[0]) * invTZ - (q / zV) * DzV[0];
            double Dq1 = (u * DTV[1]) * invTZ - (q / zV) * DzV[1];
            if (q >= 1.0) {
                q = 1.0;
                Dq0 = 0.0;
                Dq1 = 0.0;
            }
            const double zpe = zV + etaS;
            const double v = zV / zpe;
            const double DvFac = etaS / (zpe * zpe);
            const double Dv0 = DvFac * DzV[0];
            const double Dv1 = DvFac * DzV[1];
            double dx = (1.0 - g) * q * q * v;
            double Ddx0 = -Dg0 * q * q * v + (1.0 - g) * 2.0 * q * Dq0 * v + (1.0 - g) * q * q * Dv0;
            double Ddx1 = -Dg1 * q * q * v + (1.0 - g) * 2.0 * q * Dq1 * v + (1.0 - g) * q * q * Dv1;
            if (opening) {
                const double invG = 1.0 / g;
                const double invG2 = invG * invG;
                Ddx0 = Ddx0 * invG - dx * Dg0 * invG2;
                Ddx1 = Ddx1 * invG - dx * Dg1 * invG2;
                dx *= invG;
            }
            zV += etaS * dx;
            DzV[0] += etaS * Ddx0;
            DzV[1] += etaS * Ddx1;
            xV += dx;
            DxV[0] += Ddx0;
            DxV[1] += Ddx1;
        };

        double sig = 0.0;
        double tau = 0.0;
        double K00 = 0.0, K01 = 0.0, K10 = 0.0, K11 = 0.0;

        if (closed) {
            if (z > 0.0 && !wasClosed) {
                const double gOld = std::exp(-x) / z;
                pay2D(kVal, z, Dz, x, Dx, T, DT, false);
                T *= gOld;
                DT[0] *= gOld;
                DT[1] *= gOld;
            }
            onset2D(z, kVal, sn, false);
            if (z > 0.0) {
                slide2D(kVal, z, Dz, x, Dx, T, DT, sn, Dn);
                s = ds - T / Ks;
            }
            sig = sn;
            tau = T;
            K00 = Dn[0];
            K01 = Dn[1];
            K10 = DT[0];
            K11 = DT[1];
        } else {
            if (wasClosed) {
                onset2D(z, kVal, 0.0, false);
                if (z > 0.0) {
                    const double Z2[2] = {0.0, 0.0};
                    slide2D(kVal, z, Dz, x, Dx, T, DT, 0.0, Z2);
                    s = ds - T / Ks;
                    pay2D(kVal, z, Dz, x, Dx, T, DT, true);
                }
            }
            onset2D(z, kVal, sn, true);
            const double a = sn;
            const double b = std::fabs(T);
            double Db0 = 0.0, Db1 = 0.0;
            if (b > 0.0) {
                const double u = (T >= 0.0) ? 1.0 : -1.0;
                Db0 = u * DT[0];
                Db1 = u * DT[1];
            }
            if (z > 0.0) {
                double r = a / mat.ft + b / mat.tau0;
                double Dr0 = Dn[0] / mat.ft + Db0 / mat.tau0;
                double Dr1 = Dn[1] / mat.ft + Db1 / mat.tau0;
                if (usePrincipal) {
                    if (kVal > 0.0) {
                        const double ft = mat.ft;
                        const double A = a / (2.0 * ft);
                        const double y = (kVal * T) / (ft * ft);
                        const double q = std::sqrt(A * A + T * y);
                        r = A + q;
                        if (q > 0.0) {
                            Dr0 = Dn[0] / (2.0 * ft) + (A * Dn[0] / (2.0 * ft) + y * DT[0]) / q;
                            Dr1 = Dn[1] / (2.0 * ft) + (A * Dn[1] / (2.0 * ft) + y * DT[1]) / q;
                        } else {
                            Dr0 = 0.0;
                            Dr1 = 0.0;
                        }
                        const double invDen = 1.0 / ((1.0 - kBet) * ft);
                        const double v = (a + b) * invDen;
                        if (v < r) {
                            r = v;
                            Dr0 = (Dn[0] + Db0) * invDen;
                            Dr1 = (Dn[1] + Db1) * invDen;
                        }
                    }
                    const double vMC = (b + mat.mu * a) / mat.tau0;
                    if (vMC > r) {
                        r = vMC;
                        Dr0 = (Db0 + mat.mu * Dn[0]) / mat.tau0;
                        Dr1 = (Db1 + mat.mu * Dn[1]) / mat.tau0;
                    }
                }
                if (r > z) {
                    const double A = mat.Gf * a * a + G2 * b * b;
                    const double N = std::hypot(a, b);
                    const double P = (a * a) / Kn + (b * b) / Ks;
                    const double e1 = (A * r) / (mat.ft * N * P);
                    const double eta = e1 - 0.5;
                    if (eta > 0.0) {
                        const double N2 = N * N;
                        const double De0 = e1 * (
                            (2.0 * mat.Gf * a * Dn[0] + 2.0 * G2 * b * Db0) / A
                            + Dr0 / r
                            - (a * Dn[0] + b * Db0) / N2
                            - (2.0 * a * Dn[0] / Kn + 2.0 * b * Db0 / Ks) / P);
                        const double De1 = e1 * (
                            (2.0 * mat.Gf * a * Dn[1] + 2.0 * G2 * b * Db1) / A
                            + Dr1 / r
                            - (a * Dn[1] + b * Db1) / N2
                            - (2.0 * a * Dn[1] / Kn + 2.0 * b * Db1 / Ks) / P);
                        const double invEta = 1.0 / eta;
                        const double rzOverEta2 = (r - z) * invEta * invEta;
                        x += (r - z) * invEta;
                        Dx[0] += (Dr0 - Dz[0]) * invEta - rzOverEta2 * De0;
                        Dx[1] += (Dr1 - Dz[1]) * invEta - rzOverEta2 * De1;
                        z = r;
                        Dz[0] = Dr0;
                        Dz[1] = Dr1;
                    } else {
                        // Snap-back fallback: drop cleanly to g = 0 (finite state, zero stress & tangent).
                        x = std::max(x, 1.0e6);
                        Dx[0] = 0.0;
                        Dx[1] = 0.0;
                        z = r;
                        Dz[0] = Dr0;
                        Dz[1] = Dr1;
                    }
                }
            }
            const double g = (z > 0.0) ? (std::exp(-x) / z) : 1.0;
            const double Dg0 = (z > 0.0) ? (-g * (Dx[0] + Dz[0] / z)) : 0.0;
            const double Dg1 = (z > 0.0) ? (-g * (Dx[1] + Dz[1] / z)) : 0.0;
            sig = g * a;
            tau = g * T;
            K00 = g * Dn[0] + a * Dg0;
            K01 = g * Dn[1] + a * Dg1;
            K10 = g * DT[0] + T * Dg0;
            K11 = g * DT[1] + T * Dg1;
            // At exact eps == 0.0 (open/closed kink), return the closed-side normal
            // stiffness Kn so free-normal-DOF Newton under simultaneous axial load
            // and shear cracking does not overshoot into compression and bounce.
            if (eps == 0.0) {
                K00 = Kn;
            }
        }

        tr.cracked = (z > 0.0);
        tr.z = z;
        tr.x = x;
        if (trKOut != nullptr) {
            *trKOut = kVal;
        }
        tr.gam_p = s * invL;
        tr.sig_c = sig;
        tr.tau_c = tau;
        out.sig = sig;
        out.tau = tau;
        out.Et = K00 * L;
        out.dSig_dGam = K01 * L;
        out.dTau_dEps = K10 * L;
        out.Gt = K11 * L;
        return out;
    }

    double sig = 0.0;
    double Et = 0.0;

    if (eps >= 0.0) {
        if (eps > tr.eps_max_t) tr.eps_max_t = eps;
        if (!comm.cracked && eps < eps_cr) {
            sig = mat.E * eps;
            Et = mat.E;
        } else {
            tr.cracked = true;
            if (mat.Gf > 0.0 && mat.ft > 0.0) {
                // Pre-P4a Mode-I G_f law preserved bit-for-bit for -gf without -concrete (MAT_GF_ONLY).
                const double dnCr = eps_cr * springL;
                const double wc = mat.Gf / mat.ft - 0.5 * dnCr;
                if (wc > 0.0) {
                    const bool onEnvelope = (!comm.cracked || eps >= comm.eps_max_t) && (eps >= eps_cr);
                    if (onEnvelope) {
                        const double wCur = (eps - eps_cr) * springL;
                        const double envSig = mat.ft * std::exp(-wCur / wc);
                        sig = envSig;
                        Et = -(envSig / wc) * springL;
                    } else {
                        const double epsRef = std::max(comm.eps_max_t, eps_cr);
                        const double wMax = (epsRef > eps_cr)
                            ? ((epsRef - eps_cr) * springL)
                            : 0.0;
                        const double envSig = mat.ft * std::exp(-wMax / wc);
                        if (epsRef <= 1.0e-12) {
                            sig = 0.0;
                            Et = 0.0;
                        } else {
                            const double sec = envSig / epsRef;
                            sig = sec * eps;
                            Et = sec;
                        }
                    }
                } else {
                    sig = 0.0;
                    Et = 0.0;
                }
            } else if (mat.tension_softening_eps > 0.0) {
                const bool onEnvelope = (!comm.cracked || eps >= comm.eps_max_t) && (eps >= eps_cr);
                if (onEnvelope) {
                    const double uOpen = eps - eps_cr;
                    const double envSig = mat.ft * std::exp(-3.0 * uOpen / mat.tension_softening_eps);
                    if (envSig < 1.0e-4 * mat.ft) {
                        sig = 0.0;
                        Et = 0.0;
                    } else {
                        sig = envSig;
                        Et = -(3.0 / mat.tension_softening_eps) * envSig;
                    }
                } else {
                    const double epsRef = std::max(comm.eps_max_t, eps_cr);
                    const double uOpen = (epsRef > eps_cr) ? (epsRef - eps_cr) : 0.0;
                    const double envSig = mat.ft * std::exp(-3.0 * uOpen / mat.tension_softening_eps);
                    if (envSig < 1.0e-4 * mat.ft || epsRef <= 1.0e-12) {
                        sig = 0.0;
                        Et = 0.0;
                    } else {
                        const double sec = envSig / epsRef;
                        sig = sec * eps;
                        Et = sec;
                    }
                }
            } else {
                sig = 0.0;
                Et = 0.0;
            }
        }
    } else {
        evalCompression(sig, Et);
    }

    // Mohr-Coulomb shear-normal envelope with incremental elastic-plastic slip
    // memory on cracked faces (ELS §3.1.14-3.1.15; Round 20 P2; #1429: scale G
    // inside the shear law so friction and cohesive strength stay physical).
    const double tauTrial = gEff * (gam - comm.gam_p);
    if (!tr.cracked) {
        double tauLim = 0.0;
        if (sig <= 0.0) {
            tauLim = mat.tau0 + mat.mu * (-sig);
        } else if (mat.ft > 0.0) {
            double f = 1.0 - sig / mat.ft;
            tauLim = mat.tau0 * ((f > 0.0) ? f : 0.0);
        }
        if (std::fabs(tauTrial) > tauLim) {
            tr.cracked = true;
        }
    }

    double tau = 0.0;
    double Gt = 0.0;
    double dTau_dEps = 0.0;
    if (!tr.cracked) {
        tau = tauTrial;
        Gt = gEff;
        tr.gam_p = comm.gam_p;
    } else if (sig >= 0.0) {
        // Cracked-open: zero shear stress; free slip absorbs tangential motion so
        // subsequent crack closure starts from zero elastic shear rather than snapping.
        tau = 0.0;
        Gt = 0.0;
        tr.gam_p = gam;
    } else {
        const double tauRes = mat.res_shear_factor * mat.tau0 + mat.mu * (-sig);
        if (!(tauRes > 0.0)) {
            tau = 0.0;
            Gt = 0.0;
            tr.gam_p = gam;
        } else if (std::fabs(tauTrial) <= tauRes) {
            // Elastic stick on closed crack
            tau = tauTrial;
            Gt = gEff;
            tr.gam_p = comm.gam_p;
        } else {
            // Coulomb slip return map from committed gam_p (idempotent across iterations)
            const double sgn = (tauTrial >= 0.0) ? 1.0 : -1.0;
            tau = sgn * tauRes;
            Gt = 0.0;
            // Exact coupled Mohr-Coulomb derivative: d(tau)/d(eps) = sgn * (-mu * d(sig)/d(eps))
            dTau_dEps = sgn * (-mat.mu * Et);
            tr.gam_p = (gEff > 0.0)
                ? (comm.gam_p + sgn * ((std::fabs(tauTrial) - tauRes) / gEff))
                : gam;
        }
    }

    tr.sig_c = sig;
    tr.tau_c = tau;
    out.sig = sig;
    out.tau = tau;
    out.Et = Et;
    out.dSig_dGam = 0.0;
    out.dTau_dEps = dTau_dEps;
    out.Gt = Gt;
    return out;
}

LADRUNO_AEM_FORCEINLINE SpringResponse evalMatrixSpring(
    double eps,
    double gam,
    const MatrixMat2D& mat,
    const MatrixSpringState& comm,
    MatrixSpringState& tr,
    bool compressionContactAfterCut = false,
    double springL = 1.0,
    double cutCompBarrierRatio = 0.0,
    double shearFactor = 1.0,
    double sigma2 = 0.0,
    double commK = 0.0,
    double* trKOut = nullptr)
{
    if (!mat.principal) {
        return evalMatrixSpringP4a(
            eps, gam, mat, comm, tr, compressionContactAfterCut,
            springL, cutCompBarrierRatio, shearFactor);
    }
    return evalMatrixSpringPrincipal(
        eps, gam, mat, comm, tr, compressionContactAfterCut,
        springL, cutCompBarrierRatio, shearFactor, sigma2, commK, trKOut);
}

inline SpringResponse evalRebarSpring(
    double eps,
    double gam,
    const RebarMat2D& mat,
    const RebarSpringState& comm,
    RebarSpringState& tr)
{
    tr = comm;
    SpringResponse out;
    if (comm.cut && comm.soften_rem <= 1.0e-9) {
        tr.sig_c = 0.0;
        tr.tau_c = 0.0;
        return out;
    }

    double oneMinusB = 1.0 - mat.hardening;
    if (oneMinusB < 1.0e-9) oneMinusB = 1.0e-9;
    double H = mat.hardening * mat.Es / oneMinusB;

    double sigTrial = mat.Es * (eps - comm.eps_p);
    double xi = sigTrial - comm.alpha_back;
    double fyTest = std::fabs(xi) - mat.fy;

    double sig = sigTrial;
    double Et = mat.Es;
    if (fyTest > 0.0) {
        double dgam = fyTest / (mat.Es + H);
        double sgn = (xi >= 0.0) ? 1.0 : -1.0;
        tr.eps_p = comm.eps_p + sgn * dgam;
        tr.alpha_back = comm.alpha_back + sgn * H * dgam;
        sig = sigTrial - sgn * mat.Es * dgam;
        Et = mat.hardening * mat.Es;
    }

    double tauTrial = mat.Gs * gam;
    double tauCap = 0.6 * mat.fu;
    double tau = tauTrial;
    double Gt = mat.Gs;
    if (std::fabs(tauTrial) > tauCap) {
        tau = std::copysign(tauCap, tauTrial);
        Gt = 0.0;
    }

    double dTau_dEps = 0.0;
    const double eqSig = std::hypot(sig, mat.shear_weight * tau);
    if (comm.cut || eqSig >= mat.fu || std::fabs(eps) >= mat.eps_u) {
        const double epsAbs = std::fabs(eps);
        if (!comm.cut) {
            tr.cut = true;
            // Exact step-size-independent rupture onset strain (eliminates discrete overshoot):
            double epsOnset = epsAbs;
            if (epsAbs >= mat.eps_u) {
                epsOnset = std::min(epsOnset, mat.eps_u);
            }
            if (eqSig >= mat.fu && Et > 0.0) {
                const double wTau = mat.shear_weight * tau;
                const double sigLim2 = mat.fu * mat.fu - wTau * wTau;
                const double sigLim = (sigLim2 > 0.0) ? std::sqrt(sigLim2) : 0.0;
                const double over = std::fabs(sig) - sigLim;
                if (over > 0.0) {
                    const double epsSig = epsAbs - over / Et;
                    if (epsSig >= 0.0 && epsSig < epsOnset) epsOnset = epsSig;
                }
            }
            tr.eps_cut = epsOnset;
            tr.eps_max_cut = epsAbs;
        }
        // Step-size-independent strain ramp over wRamp = softening_factor * eps_u.
        const double wRamp = (mat.softening_factor >= 1.0)
            ? 0.0
            : std::max(mat.softening_factor * mat.eps_u, 1.0e-4);
        const bool activeRamp = (!comm.cut) || (epsAbs > comm.eps_max_cut);
        const double epsEff = (epsAbs > tr.eps_max_cut) ? epsAbs : tr.eps_max_cut;
        tr.eps_max_cut = epsEff;

        double rem = 0.0;
        if (wRamp > 0.0) {
            rem = 1.0 - (epsEff - tr.eps_cut) / wRamp;
            if (rem < 0.0) rem = 0.0;
            if (rem > 1.0) rem = 1.0;
        }
        tr.soften_rem = rem;

        if (rem <= 0.0) {
            sig = 0.0;
            tau = 0.0;
            Et = 0.0;
            Gt = 0.0;
            dTau_dEps = 0.0;
        } else {
            double dRem_dEps = 0.0;
            if (activeRamp && rem < 1.0 && wRamp > 0.0) {
                dRem_dEps = ((eps >= 0.0) ? -1.0 : 1.0) / wRamp;
            }
            dTau_dEps = dRem_dEps * tau;
            Et = rem * Et + dRem_dEps * sig;
            Gt = rem * Gt;
            sig *= rem;
            tau *= rem;
        }
    }

    tr.sig_c = sig;
    tr.tau_c = tau;
    out.sig = sig;
    out.tau = tau;
    out.Et = Et;
    out.dSig_dGam = 0.0;
    out.dTau_dEps = dTau_dEps;
    out.Gt = Gt;
    return out;
}

// ---------------------------------------------------------------------------
// 4. Interface Internal Force & Exact Symmetric Tangent (K_M + optional K_G)
// ---------------------------------------------------------------------------

// q_i = [ux_i, uy_i, th_i], q_j = [ux_j, uy_j, th_j]
// fOut[6]: resisting force on [qi, qj]
// kOut[36]: row-major 6x6 tangent (pass nullptr for forces-only fast path)
// compressionContactAfterCut: when true (Mode A), cut/separated matrix springs use
// the ADR 310 D10 post-cut contact law (continuous compression curve, strip overlap
// share, overhanging strain e0, and Coulomb friction with slip memory; zero once apart).
inline void interfaceResidualAndTangent(
    Interface2DData& iface,
    const double qi[3],
    const double qj[3],
    double fOut[6],
    double* kOut,
    bool includeKg = true,
    bool corotational = true,
    bool compressionContactAfterCut = false,
    double cutCompBarrierRatio = 0.0)
{
    for (int i = 0; i < 6; ++i) fOut[i] = 0.0;
    if (kOut != nullptr) {
        for (int i = 0; i < 36; ++i) kOut[i] = 0.0;
    }
    if (iface.apart) return;
    if (iface.separated && !compressionContactAfterCut) return;

    const double uix = qi[0], uiy = qi[1], thi = qi[2];
    const double ujx = qj[0], ujy = qj[1], thj = qj[2];
    const double dux = ujx - uix;
    const double duy = ujy - uiy;

    double ci = 1.0, si = 0.0, cj = 1.0, sj = 0.0, cb = 1.0, sb = 0.0;
    if (corotational) {
        ci = std::cos(thi); si = std::sin(thi);
        cj = std::cos(thj); sj = std::sin(thj);
        double thBar = 0.5 * (thi + thj);
        cb = std::cos(thBar); sb = std::sin(thBar);
    }

    // Helper lambda to scatter one spring (shared by matrix & rebar springs)
    auto scatterSpring = [&](
        double ncx, double ncy,
        double tcx, double tcy,
        double dun, double dus,
        double r1x, double r1y,
        double r2x, double r2y,
        double fn, double fs,
        double kn, double kns,
        double ksn, double ks,
        bool addKg)
    {
        const double fgx = ncx * fn + tcx * fs;
        const double fgy = ncy * fn + tcy * fs;

        fOut[0] -= fgx;
        fOut[1] -= fgy;
        fOut[3] += fgx;
        fOut[4] += fgy;
        const double mSpin = corotational ? (0.5 * (dus * fn - dun * fs)) : 0.0;
        fOut[2] += -(r1x * fgy - r1y * fgx) + mSpin;
        fOut[5] += (r2x * fgy - r2y * fgx) + mSpin;

        if (kOut == nullptr) return;

        // B_dp columns for [u1x, u1y, th1, u2x, u2y, th2]:
        //   row 0: [-1, 0, +r1y, +1, 0, -r2y]
        //   row 1: [ 0,-1, -r1x,  0,+1, +r2x]
        // Project into [nc, tc] -> Bn[6], Bs[6]
        double Bn[6] = {
            -ncx,
            -ncy,
            ncx * r1y - ncy * r1x,
            ncx,
            ncy,
            -ncx * r2y + ncy * r2x
        };
        double Bs[6] = {
            -tcx,
            -tcy,
            tcx * r1y - tcy * r1x,
            tcx,
            tcy,
            -tcx * r2y + tcy * r2x
        };
        if (corotational) {
            // spin_vec = -0.5 * J * [dun, dus] = [+0.5*dus, -0.5*dun]
            Bn[2] += 0.5 * dus;
            Bn[5] += 0.5 * dus;
            Bs[2] -= 0.5 * dun;
            Bs[5] -= 0.5 * dun;
        }

        // Material tangent K_M = B^T D_loc B (full 2x2 including cross terms kns, ksn)
        for (int r = 0; r < 6; ++r) {
            const double colN = kn * Bn[r] + ksn * Bs[r];
            const double colS = kns * Bn[r] + ks * Bs[r];
            double* row = kOut + 6 * r;
            for (int c = 0; c < 6; ++c) {
                row[c] += colN * Bn[c] + colS * Bs[c];
            }
        }

        if (corotational && addKg) {
            // Exact geometric stiffness K_G = d(B^T f_loc)/dq at fixed f_loc
            kOut[2 * 6 + 2] += r1x * fgx + r1y * fgy;
            kOut[5 * 6 + 5] -= r2x * fgx + r2y * fgy;

            // J * f_glob = [-fgy, +fgx]
            const double jfx = -fgy;
            const double jfy = fgx;
            // g_col = 0.5 * B_dp^T * (J f_glob)
            const double gCol[6] = {
                -0.5 * jfx,
                -0.5 * jfy,
                0.5 * (r1y * jfx - r1x * jfy),
                0.5 * jfx,
                0.5 * jfy,
                0.5 * (-r2y * jfx + r2x * jfy)
            };
            for (int i = 0; i < 6; ++i) {
                kOut[i * 6 + 2] += gCol[i];
                kOut[i * 6 + 5] += gCol[i];
                kOut[2 * 6 + i] += gCol[i];
                kOut[5 * 6 + i] += gCol[i];
            }
            const double cSpin = -0.25 * (dun * fn + dus * fs);
            kOut[2 * 6 + 2] += cSpin;
            kOut[2 * 6 + 5] += cSpin;
            kOut[5 * 6 + 2] += cSpin;
            kOut[5 * 6 + 5] += cSpin;
        }
    };

    // --- Matrix springs ---
    const double ncx = cb * iface.n0[0] - sb * iface.n0[1];
    const double ncy = sb * iface.n0[0] + cb * iface.n0[1];
    const double tcx = cb * iface.t0[0] - sb * iface.t0[1];
    const double tcy = sb * iface.t0[0] + cb * iface.t0[1];

    for (size_t s = 0; s < iface.springs.size(); ++s) {
        MatrixSpring2D& sp = iface.springs[s];
        if (sp.state.cut && !compressionContactAfterCut && !(cutCompBarrierRatio > 0.0)) {
            sp.trial = MatrixSpringState();
            sp.trial.cracked = true;
            sp.trial.cut = true;
            continue;
        }

        double r1x, r1y, r2x, r2y, dpx, dpy;
        if (corotational) {
            r1x = ci * sp.r1_0[0] - si * sp.r1_0[1];
            r1y = si * sp.r1_0[0] + ci * sp.r1_0[1];
            r2x = cj * sp.r2_0[0] - sj * sp.r2_0[1];
            r2y = sj * sp.r2_0[0] + cj * sp.r2_0[1];
            dpx = dux + (r2x - sp.r2_0[0]) - (r1x - sp.r1_0[0]);
            dpy = duy + (r2y - sp.r2_0[1]) - (r1y - sp.r1_0[1]);
        } else {
            r1x = sp.r1_0[0]; r1y = sp.r1_0[1];
            r2x = sp.r2_0[0]; r2y = sp.r2_0[1];
            dpx = dux - r2y * thj + r1y * thi;
            dpy = duy + r2x * thj - r1x * thi;
        }

        const double dun = ncx * dpx + ncy * dpy;
        const double dus = tcx * dpx + tcy * dpy;
        const double invL = 1.0 / sp.L;
        SpringResponse sr;
        if (!iface.mat.principal) {
            sr = evalMatrixSpringP4a(
                dun * invL, dus * invL, iface.mat, sp.state, sp.trial,
                compressionContactAfterCut, sp.L, cutCompBarrierRatio, sp.shear_cf,
                sp.strip_y, sp.strip_d, iface.b);
        } else {
            const double commK = (s < iface.springK.size()) ? iface.springK[s] : 0.0;
            double trK = commK;
            sr = evalMatrixSpringPrincipal(
                dun * invL, dus * invL, iface.mat, sp.state, sp.trial,
                compressionContactAfterCut, sp.L, cutCompBarrierRatio, sp.shear_cf,
                iface.sigma2, commK, &trK, sp.strip_y, sp.strip_d, iface.b);
            if (s < iface.springKTrial.size()) {
                iface.springKTrial[s] = trK;
            }
        }

        if (sp.trial.cut && sr.sig == 0.0 && sr.tau == 0.0 && sr.Et == 0.0 &&
            sr.dSig_dGam == 0.0 && sr.dTau_dEps == 0.0 && sr.Gt == 0.0) {
            continue;
        }

        const double fn = sr.sig * sp.area;
        const double fs = sr.tau * sp.area;
        const double kn = sr.Et * sp.area * invL;
        const double kns = sr.dSig_dGam * sp.area * invL;
        const double ksn = sr.dTau_dEps * sp.area * invL;
        const double ks = sr.Gt * sp.area * invL;

        scatterSpring(ncx, ncy, tcx, tcy, dun, dus,
                      r1x, r1y, r2x, r2y, fn, fs, kn, kns, ksn, ks, includeKg);
    }

    if (iface.separated) return;

    // --- Rebar springs (aligned along bar axis0) ---
    for (size_t r = 0; r < iface.rebars.size(); ++r) {
        RebarSpring2D& rb = iface.rebars[r];
        if (rb.state.cut && rb.state.soften_rem <= 1.0e-9) {
            rb.trial = RebarSpringState();
            rb.trial.cut = true;
            rb.trial.soften_rem = 0.0;
            continue;
        }

        const double dcx = cb * rb.axis0[0] - sb * rb.axis0[1];
        const double dcy = sb * rb.axis0[0] + cb * rb.axis0[1];
        const double tbx = -dcy;
        const double tby = dcx;

        double r1x, r1y, r2x, r2y, dpx, dpy;
        if (corotational) {
            r1x = ci * rb.r1_0[0] - si * rb.r1_0[1];
            r1y = si * rb.r1_0[0] + ci * rb.r1_0[1];
            r2x = cj * rb.r2_0[0] - sj * rb.r2_0[1];
            r2y = sj * rb.r2_0[0] + cj * rb.r2_0[1];
            dpx = dux + (r2x - rb.r2_0[0]) - (r1x - rb.r1_0[0]);
            dpy = duy + (r2y - rb.r2_0[1]) - (r1y - rb.r1_0[1]);
        } else {
            r1x = rb.r1_0[0]; r1y = rb.r1_0[1];
            r2x = rb.r2_0[0]; r2y = rb.r2_0[1];
            dpx = dux - r2y * thj + r1y * thi;
            dpy = duy + r2x * thj - r1x * thi;
        }

        const double dun = dcx * dpx + dcy * dpy;
        const double dus = tbx * dpx + tby * dpy;
        const double invL = 1.0 / rb.L;
        SpringResponse sr = evalRebarSpring(dun * invL, dus * invL, rb.mat, rb.state, rb.trial);

        const double fn = sr.sig * rb.area;
        const double fs = sr.tau * rb.area;
        const double kn = sr.Et * rb.area * invL;
        const double kns = sr.dSig_dGam * rb.area * invL;
        const double ksn = sr.dTau_dEps * rb.area * invL;
        const double ks = sr.Gt * rb.area * invL;

        scatterSpring(dcx, dcy, tbx, tby, dun, dus,
                      r1x, r1y, r2x, r2y, fn, fs, kn, kns, ksn, ks, includeKg);
    }
}

// Commit trial spring states; returns true if the interface JUST transitioned to separated.
inline bool commitInterface(Interface2DData& iface)
{
    if (iface.separated) return false;

    bool allMatCut = true;
    for (size_t s = 0; s < iface.springs.size(); ++s) {
        iface.springs[s].state = iface.springs[s].trial;
        if (!iface.springs[s].state.cut) allMatCut = false;
    }
    if (iface.mat.principal && iface.springK.size() == iface.springKTrial.size()) {
        iface.springK = iface.springKTrial;
    }

    bool allRbCut = true;
    for (size_t r = 0; r < iface.rebars.size(); ++r) {
        iface.rebars[r].state = iface.rebars[r].trial;
        if (!(iface.rebars[r].state.cut && iface.rebars[r].state.soften_rem <= 1.0e-9)) {
            allRbCut = false;
        }
    }

    if (allMatCut && (iface.cut_rebar_on_matrix_sep || allRbCut)) {
        iface.separated = true;
        for (size_t r = 0; r < iface.rebars.size(); ++r) {
            iface.rebars[r].state.cut = true;
            iface.rebars[r].state.soften_rem = 0.0;
        }
        return true;
    }
    return false;
}

// Mode-A commit: keeps committing matrix springs after separation (never rebars
// once separated) and checks the permanent apart rule on every commit (#1467/#1477).
// Returns true if the interface just transitioned to separated or to apart so the
// element re-evaluates its residual/tangent in the same commit.
inline bool commitInterfaceModeA2D(
    Interface2DData& iface,
    const double qi[3],
    const double qj[3],
    bool corotational)
{
    if (iface.apart) return false;

    bool justSeparated = false;
    if (iface.separated) {
        for (size_t s = 0; s < iface.springs.size(); ++s) {
            iface.springs[s].state = iface.springs[s].trial;
        }
        if (iface.mat.principal && iface.springK.size() == iface.springKTrial.size()) {
            iface.springK = iface.springKTrial;
        }
    } else {
        bool allMatCut = true;
        for (size_t s = 0; s < iface.springs.size(); ++s) {
            iface.springs[s].state = iface.springs[s].trial;
            if (!iface.springs[s].state.cut) allMatCut = false;
        }
        if (iface.mat.principal && iface.springK.size() == iface.springKTrial.size()) {
            iface.springK = iface.springKTrial;
        }

        bool allRbCut = true;
        for (size_t r = 0; r < iface.rebars.size(); ++r) {
            iface.rebars[r].state = iface.rebars[r].trial;
            if (!(iface.rebars[r].state.cut && iface.rebars[r].state.soften_rem <= 1.0e-9)) {
                allRbCut = false;
            }
        }

        if (allMatCut && (iface.cut_rebar_on_matrix_sep || allRbCut)) {
            iface.separated = true;
            for (size_t r = 0; r < iface.rebars.size(); ++r) {
                iface.rebars[r].state.cut = true;
                iface.rebars[r].state.soften_rem = 0.0;
                iface.rebars[r].state.sig_c = 0.0;
                iface.rebars[r].state.tau_c = 0.0;
                iface.rebars[r].trial = iface.rebars[r].state;
            }
            justSeparated = true;
        }
    }

    if (iface.separated && !iface.springs.empty()) {
        // Apart rule: relative turn >= 90 deg (cos(th_j - th_i) <= 0, also with -noCorot),
        // OR no spring has overlap share AND |mean(ds)| >= B AND some spring has e > 0.
        bool isApart = (std::cos(qj[2] - qi[2]) <= 0.0);
        if (!isApart) {
            const double uix = qi[0], uiy = qi[1], thi = qi[2];
            const double ujx = qj[0], ujy = qj[1], thj = qj[2];
            const double dux = ujx - uix;
            const double duy = ujy - uiy;
            double ci = 1.0, si = 0.0, cj = 1.0, sj = 0.0, cb = 1.0, sb = 0.0;
            if (corotational) {
                ci = std::cos(thi); si = std::sin(thi);
                cj = std::cos(thj); sj = std::sin(thj);
                const double thBar = 0.5 * (thi + thj);
                cb = std::cos(thBar); sb = std::sin(thBar);
            }
            const double ncx = cb * iface.n0[0] - sb * iface.n0[1];
            const double ncy = sb * iface.n0[0] + cb * iface.n0[1];
            const double tcx = cb * iface.t0[0] - sb * iface.t0[1];
            const double tcy = sb * iface.t0[0] + cb * iface.t0[1];

            double sumDs = 0.0;
            double maxShare = 0.0;
            double maxStrain = -1.0e300;
            for (size_t s = 0; s < iface.springs.size(); ++s) {
                const MatrixSpring2D& sp = iface.springs[s];
                double dpx, dpy;
                if (corotational) {
                    const double r1x = ci * sp.r1_0[0] - si * sp.r1_0[1];
                    const double r1y = si * sp.r1_0[0] + ci * sp.r1_0[1];
                    const double r2x = cj * sp.r2_0[0] - sj * sp.r2_0[1];
                    const double r2y = sj * sp.r2_0[0] + cj * sp.r2_0[1];
                    dpx = dux + (r2x - sp.r2_0[0]) - (r1x - sp.r1_0[0]);
                    dpy = duy + (r2y - sp.r2_0[1]) - (r1y - sp.r1_0[1]);
                } else {
                    dpx = dux - sp.r2_0[1] * thj + sp.r1_0[1] * thi;
                    dpy = duy + sp.r2_0[0] * thj - sp.r1_0[0] * thi;
                }
                const double dun = ncx * dpx + ncy * dpy;
                const double dus = tcx * dpx + tcy * dpy;
                sumDs += dus;
                double a = 1.0, da = 0.0;
                evalStripShare2D(sp.strip_y, sp.strip_d, iface.b, dus, a, da);
                if (a > maxShare) maxShare = a;
                const double e = -dun / sp.L;
                if (e > maxStrain) maxStrain = e;
            }
            const double meanDs = sumDs / static_cast<double>(iface.springs.size());
            if (std::fabs(meanDs) >= iface.b && maxShare == 0.0 && maxStrain > 0.0) {
                isApart = true;
            }
        }
        if (isApart) {
            iface.apart = true;
            for (size_t s = 0; s < iface.springs.size(); ++s) {
                iface.springs[s].state.sig_c = 0.0;
                iface.springs[s].state.tau_c = 0.0;
                iface.springs[s].trial.sig_c = 0.0;
                iface.springs[s].trial.tau_c = 0.0;
            }
            return true;
        }
    }
    return justSeparated;
}

inline void revertInterfaceTrial(Interface2DData& iface)
{
    for (size_t s = 0; s < iface.springs.size(); ++s) {
        iface.springs[s].trial = iface.springs[s].state;
    }
    if (iface.mat.principal && iface.springKTrial.size() == iface.springK.size()) {
        iface.springKTrial = iface.springK;
    }
    for (size_t r = 0; r < iface.rebars.size(); ++r) {
        iface.rebars[r].trial = iface.rebars[r].state;
    }
}

inline void revertInterfaceToStart(Interface2DData& iface)
{
    iface.separated = false;
    iface.apart = false;
    iface.sigma2 = 0.0;
    for (size_t s = 0; s < iface.springs.size(); ++s) {
        iface.springs[s].state = MatrixSpringState();
        iface.springs[s].trial = MatrixSpringState();
    }
    std::fill(iface.springK.begin(), iface.springK.end(), 0.0);
    std::fill(iface.springKTrial.begin(), iface.springKTrial.end(), 0.0);
    for (size_t r = 0; r < iface.rebars.size(); ++r) {
        iface.rebars[r].state = RebarSpringState();
        iface.rebars[r].trial = RebarSpringState();
    }
}

inline double interfaceDamageRatio(const Interface2DData& iface)
{
    if (iface.separated) return 1.0;
    if (iface.springs.empty()) return 0.0;
    int dmg = 0;
    for (size_t s = 0; s < iface.springs.size(); ++s) {
        if (iface.springs[s].state.cracked || iface.springs[s].state.cut) ++dmg;
    }
    return static_cast<double>(dmg) / static_cast<double>(iface.springs.size());
}

// ---------------------------------------------------------------------------
// 5. Contract 2 Minor-4 Diagnostics & Recoverable Elastic Strain Energy
// ---------------------------------------------------------------------------

struct RebarDiag2D {
    double strain = 0.0;
    double stress = 0.0;
    uint8_t stateCode = 0;  // 0=elastic, 1=yielded, 2=ruptured
};

// Maximum non-negative normal opening across all matrix springs (m).
inline double computeInterfaceCrackWidth(
    const Interface2DData& iface,
    const double qi[3],
    const double qj[3],
    bool corotational = true)
{
    if (iface.springs.empty()) return 0.0;
    const double uix = qi[0], uiy = qi[1], thi = qi[2];
    const double ujx = qj[0], ujy = qj[1], thj = qj[2];
    const double dux = ujx - uix;
    const double duy = ujy - uiy;

    double ci = 1.0, si = 0.0, cj = 1.0, sj = 0.0, cb = 1.0, sb = 0.0;
    if (corotational) {
        ci = std::cos(thi); si = std::sin(thi);
        cj = std::cos(thj); sj = std::sin(thj);
        const double thBar = 0.5 * (thi + thj);
        cb = std::cos(thBar); sb = std::sin(thBar);
    }
    const double ncx = cb * iface.n0[0] - sb * iface.n0[1];
    const double ncy = sb * iface.n0[0] + cb * iface.n0[1];

    double wMax = 0.0;
    for (size_t s = 0; s < iface.springs.size(); ++s) {
        const MatrixSpring2D& sp = iface.springs[s];
        double dpx, dpy;
        if (corotational) {
            const double r1x = ci * sp.r1_0[0] - si * sp.r1_0[1];
            const double r1y = si * sp.r1_0[0] + ci * sp.r1_0[1];
            const double r2x = cj * sp.r2_0[0] - sj * sp.r2_0[1];
            const double r2y = sj * sp.r2_0[0] + cj * sp.r2_0[1];
            dpx = dux + (r2x - sp.r2_0[0]) - (r1x - sp.r1_0[0]);
            dpy = duy + (r2y - sp.r2_0[1]) - (r1y - sp.r1_0[1]);
        } else {
            dpx = dux - sp.r2_0[1] * thj + sp.r1_0[1] * thi;
            dpy = duy + sp.r2_0[0] * thj - sp.r1_0[0] * thi;
        }
        const double dun = ncx * dpx + ncy * dpy;
        if (dun > wMax) wMax = dun;
    }
    return wMax;
}

// Section resultant [N, V, M] in the deformed mid-plane frame (nc, tc), directed
// bi -> bj with N > 0 in tension and M about the deformed interface midpoint.
inline void computeInterfaceResultantForce(
    const Interface2DData& iface,
    const double qi[3],
    const double qj[3],
    double fMid[3],
    bool corotational = true)
{
    fMid[0] = 0.0;
    fMid[1] = 0.0;
    fMid[2] = 0.0;
    if (iface.apart || (iface.springs.empty() && iface.rebars.empty())) return;

    const double thi = qi[2];
    const double thj = qj[2];
    double ci = 1.0, si = 0.0, cj = 1.0, sj = 0.0, cb = 1.0, sb = 0.0;
    if (corotational) {
        ci = std::cos(thi); si = std::sin(thi);
        cj = std::cos(thj); sj = std::sin(thj);
        const double thBar = 0.5 * (thi + thj);
        cb = std::cos(thBar); sb = std::sin(thBar);
    }
    const double ncx = cb * iface.n0[0] - sb * iface.n0[1];
    const double ncy = sb * iface.n0[0] + cb * iface.n0[1];
    const double tcx = cb * iface.t0[0] - sb * iface.t0[1];
    const double tcy = sb * iface.t0[0] + cb * iface.t0[1];

    // Cancellation-free deformed midpoint reference from mean of spring arms
    double r1Mean[2] = {0.0, 0.0};
    double r2Mean[2] = {0.0, 0.0};
    if (!iface.springs.empty()) {
        for (size_t s = 0; s < iface.springs.size(); ++s) {
            const MatrixSpring2D& sp = iface.springs[s];
            const double r1x = corotational ? (ci * sp.r1_0[0] - si * sp.r1_0[1]) : sp.r1_0[0];
            const double r1y = corotational ? (si * sp.r1_0[0] + ci * sp.r1_0[1]) : sp.r1_0[1];
            const double r2x = corotational ? (cj * sp.r2_0[0] - sj * sp.r2_0[1]) : sp.r2_0[0];
            const double r2y = corotational ? (sj * sp.r2_0[0] + cj * sp.r2_0[1]) : sp.r2_0[1];
            r1Mean[0] += r1x; r1Mean[1] += r1y;
            r2Mean[0] += r2x; r2Mean[1] += r2y;
        }
        const double invN = 1.0 / static_cast<double>(iface.springs.size());
        r1Mean[0] *= invN; r1Mean[1] *= invN;
        r2Mean[0] *= invN; r2Mean[1] *= invN;
    }

    double sumN = 0.0, sumV = 0.0, sumM = 0.0;
    for (size_t s = 0; s < iface.springs.size(); ++s) {
        const MatrixSpring2D& sp = iface.springs[s];
        const double fn = sp.state.sig_c * sp.area;
        const double fs = sp.state.tau_c * sp.area;
        if (fn == 0.0 && fs == 0.0) continue;

        const double fgx = ncx * fn + tcx * fs;
        const double fgy = ncy * fn + tcy * fs;
        const double r1x = corotational ? (ci * sp.r1_0[0] - si * sp.r1_0[1]) : sp.r1_0[0];
        const double r1y = corotational ? (si * sp.r1_0[0] + ci * sp.r1_0[1]) : sp.r1_0[1];
        const double r2x = corotational ? (cj * sp.r2_0[0] - sj * sp.r2_0[1]) : sp.r2_0[0];
        const double r2y = corotational ? (sj * sp.r2_0[0] + cj * sp.r2_0[1]) : sp.r2_0[1];
        const double armX = 0.5 * ((r1x - r1Mean[0]) + (r2x - r2Mean[0]));
        const double armY = 0.5 * ((r1y - r1Mean[1]) + (r2y - r2Mean[1]));

        sumN += fn;
        sumV += fs;
        sumM += armX * fgy - armY * fgx;
    }

    if (!iface.separated) {
        for (size_t r = 0; r < iface.rebars.size(); ++r) {
            const RebarSpring2D& rb = iface.rebars[r];
            if (rb.state.cut && rb.state.soften_rem <= 1.0e-9) continue;
            const double fn = rb.state.sig_c * rb.area;
            const double fs = rb.state.tau_c * rb.area;
            if (fn == 0.0 && fs == 0.0) continue;

            const double dcx = cb * rb.axis0[0] - sb * rb.axis0[1];
            const double dcy = sb * rb.axis0[0] + cb * rb.axis0[1];
            const double tbx = -dcy;
            const double tby = dcx;
            const double fgx = dcx * fn + tbx * fs;
            const double fgy = dcy * fn + tby * fs;

            const double r1x = corotational ? (ci * rb.r1_0[0] - si * rb.r1_0[1]) : rb.r1_0[0];
            const double r1y = corotational ? (si * rb.r1_0[0] + ci * rb.r1_0[1]) : rb.r1_0[1];
            const double r2x = corotational ? (cj * rb.r2_0[0] - sj * rb.r2_0[1]) : rb.r2_0[0];
            const double r2y = corotational ? (sj * rb.r2_0[0] + cj * rb.r2_0[1]) : rb.r2_0[1];
            const double armX = 0.5 * ((r1x - r1Mean[0]) + (r2x - r2Mean[0]));
            const double armY = 0.5 * ((r1y - r1Mean[1]) + (r2y - r2Mean[1]));

            sumN += ncx * fgx + ncy * fgy;
            sumV += tcx * fgx + tcy * fgy;
            sumM += armX * fgy - armY * fgx;
        }
    }

    fMid[0] = sumN;
    fMid[1] = sumV;
    fMid[2] = sumM;
}

// Categorical interface state code (priority 4 > 3 > 2 > 1 > 0; (code==4) == separated):
//   0 = intact, 1 = cracked, 2 = shear_slip, 3 = crushed, 4 = separated.
inline uint8_t computeInterfaceStateCode(const Interface2DData& iface, bool isModeA = false)
{
    if (iface.separated) return 4;
    if (iface.mat.kind == MAT_ELASTIC) return 0;

    uint8_t code = 0;
    const double epsCr = (iface.mat.E > 0.0) ? (iface.mat.ft / iface.mat.E) : 0.0;
    for (size_t s = 0; s < iface.springs.size(); ++s) {
        const MatrixSpringState& st = iface.springs[s].state;
        if ((!isModeA && st.eps_cut_c > 0.0) ||
            (iface.mat.eps_cu > 0.0 && st.eps_max_c >= iface.mat.eps_cu)) {
            return 3;
        }
        if (st.cracked) {
            const bool isP4a = (iface.mat.kind == MAT_CONCRETE &&
                                iface.mat.Gf > 0.0 && iface.mat.ft > 0.0 &&
                                iface.mat.tau0 > 0.0 &&
                                (iface.mat.G * iface.springs[s].shear_cf) > 0.0);
            bool shearSlip = false;
            if (st.sig_c < 0.0) {
                double tauLim = 0.0;
                if (isModeA && st.cut) {
                    tauLim = iface.mat.mu * (-st.sig_c);
                } else {
                    const bool usePrincipal = (isP4a && iface.mat.principal);
                    const double resEff = usePrincipal
                        ? std::min(iface.mat.res_shear_factor, 1.0)
                        : iface.mat.res_shear_factor;
                    const double kCur = (usePrincipal && s < iface.springK.size())
                        ? iface.springK[s]
                        : 0.0;
                    const double cCoh = usePrincipal
                        ? p4bCohesion2D(iface.mat, kCur, st.sig_c)
                        : iface.mat.tau0;
                    const double c0 = std::max(0.0, 1.0 - resEff) * cCoh;
                    tauLim = resEff * cCoh
                        + (isP4a ? (c0 * std::exp(-st.x)) : 0.0)
                        + iface.mat.mu * (-st.sig_c);
                }
                const double tol = 1.0e-5 * std::max(1.0, tauLim);
                if (tauLim > 0.0 && std::fabs(st.tau_c) >= tauLim - tol) {
                    shearSlip = true;
                }
            }
            if (!iface.mat.principal && !(isModeA && st.cut) &&
                epsCr > 0.0 && st.eps_max_t < epsCr * (1.0 - 1.0e-9)) {
                shearSlip = true;
            }
            if (shearSlip) {
                if (code < 2) code = 2;
            } else {
                if (code < 1) code = 1;
            }
        } else if (st.cut) {
            if (code < 1) code = 1;
        }
    }
    return code;
}

// Per-rebar axial strain, committed axial stress, and categorical state code (0..2).
inline void computeRebarStates(
    const Interface2DData& iface,
    const double qi[3],
    const double qj[3],
    std::vector<RebarDiag2D>& out,
    bool corotational = true)
{
    out.resize(iface.rebars.size());
    if (iface.rebars.empty()) return;

    const double uix = qi[0], uiy = qi[1], thi = qi[2];
    const double ujx = qj[0], ujy = qj[1], thj = qj[2];
    const double dux = ujx - uix;
    const double duy = ujy - uiy;
    double ci = 1.0, si = 0.0, cj = 1.0, sj = 0.0, cb = 1.0, sb = 0.0;
    if (corotational) {
        ci = std::cos(thi); si = std::sin(thi);
        cj = std::cos(thj); sj = std::sin(thj);
        const double thBar = 0.5 * (thi + thj);
        cb = std::cos(thBar); sb = std::sin(thBar);
    }

    for (size_t r = 0; r < iface.rebars.size(); ++r) {
        const RebarSpring2D& rb = iface.rebars[r];
        const double dcx = cb * rb.axis0[0] - sb * rb.axis0[1];
        const double dcy = sb * rb.axis0[0] + cb * rb.axis0[1];
        double dpx, dpy;
        if (corotational) {
            const double r1x = ci * rb.r1_0[0] - si * rb.r1_0[1];
            const double r1y = si * rb.r1_0[0] + ci * rb.r1_0[1];
            const double r2x = cj * rb.r2_0[0] - sj * rb.r2_0[1];
            const double r2y = sj * rb.r2_0[0] + cj * rb.r2_0[1];
            dpx = dux + (r2x - rb.r2_0[0]) - (r1x - rb.r1_0[0]);
            dpy = duy + (r2y - rb.r2_0[1]) - (r1y - rb.r1_0[1]);
        } else {
            dpx = dux - rb.r2_0[1] * thj + rb.r1_0[1] * thi;
            dpy = duy + rb.r2_0[0] * thj - rb.r1_0[0] * thi;
        }
        const double dun = dcx * dpx + dcy * dpy;
        RebarDiag2D d;
        d.strain = (rb.L > 0.0) ? (dun / rb.L) : 0.0;
        d.stress = rb.state.sig_c;
        if (iface.separated || rb.state.cut) {
            d.stateCode = 2;
        } else if (std::fabs(rb.state.eps_p) > 0.0 ||
                   (rb.mat.fy > 0.0 && std::fabs(rb.state.sig_c) >= rb.mat.fy * (1.0 - 1.0e-9))) {
            d.stateCode = 1;
        } else {
            d.stateCode = 0;
        }
        out[r] = d;
    }
}

// Instantaneous recoverable elastic strain energy stored in active (uncut) springs.
inline double interfaceElasticEnergy(const Interface2DData& iface)
{
    if (iface.separated) return 0.0;
    double U = 0.0;
    const double invE = (iface.mat.E > 0.0) ? (1.0 / iface.mat.E) : 0.0;
    const bool hasP4aMat = (iface.mat.kind == MAT_CONCRETE && iface.mat.Gf > 0.0 &&
                            iface.mat.ft > 0.0 && iface.mat.tau0 > 0.0);
    for (size_t s = 0; s < iface.springs.size(); ++s) {
        const MatrixSpring2D& sp = iface.springs[s];
        if (sp.state.cut) continue;
        const double gEff = iface.mat.G * sp.shear_cf;
        const double invGEff = (gEff > 0.0) ? (1.0 / gEff) : 0.0;
        const double vol = sp.area * sp.L;
        if (hasP4aMat && gEff > 0.0 && sp.state.z > 0.0 && sp.state.sig_c >= 0.0) {
            // P4a cracked-open recoverable energy: psi = g*(Kn*dn_+^2 + Ks*e^2)/2
            // = 0.5*L*(sig^2/(g*E) + tau^2/(g*gEff)), 0 when g == 0.
            const double g = std::exp(-sp.state.x) / sp.state.z;
            if (g > 0.0) {
                U += 0.5 * vol * (sp.state.sig_c * (sp.state.sig_c / g) * invE
                                + sp.state.tau_c * (sp.state.tau_c / g) * invGEff);
            }
        } else {
            U += 0.5 * vol * (sp.state.sig_c * sp.state.sig_c * invE
                            + sp.state.tau_c * sp.state.tau_c * invGEff);
        }
    }
    for (size_t r = 0; r < iface.rebars.size(); ++r) {
        const RebarSpring2D& rb = iface.rebars[r];
        if (rb.state.cut && rb.state.soften_rem <= 1.0e-9) continue;
        const double vol = rb.area * rb.L;
        const double invEs = (rb.mat.Es > 0.0) ? (1.0 / rb.mat.Es) : 0.0;
        const double invGs = (rb.mat.Gs > 0.0) ? (1.0 / rb.mat.Gs) : 0.0;
        U += 0.5 * vol * (rb.state.sig_c * rb.state.sig_c * invEs
                        + rb.state.tau_c * rb.state.tau_c * invGs);
    }
    return U;
}

}  // namespace LadrunoAEMKernel2D

#endif  // LadrunoAEMKernel2D_h
