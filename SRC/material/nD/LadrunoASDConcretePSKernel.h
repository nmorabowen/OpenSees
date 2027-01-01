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

// WP-260s: plane-stress kernel of ASDConcrete3D for -implex. No OpenSees dependency.
//
// It is the law of ASDConcrete3DMaterial::compute() (Petracca, Camata; ASDEA) restricted to sigma_zz = sigma_yz =
// sigma_xz = 0, which the generic PlaneStressMaterial wrapper finds by iteration. Three facts make it short:
//
//  1. The condensation has a closed form. In a trial the stress is sigma = W : S with S the trial effective stress and
//     W = I - dt PT - dc PC. The axes of PT and PC are in the plane or normal to it, so W does not couple the plane with
//     the rest, and sigma_zz = 0 is S_zz = 0. S is then the plane-stress elastic predictor, and the condensed secant is
//     W2 C0ps, with W2 the 3x3 block of W and C0ps the plane-stress elastic matrix.
//  2. In a trial dt, dc, PT and R do not depend on the strain. The stress is affine: sigma = s0 + C (eps - eps_n), with
//     (s0, C) fixed for one extrapolation factor f. Secant holds them, together with their f.
//  3. The principal directions are two in the plane and z. Of the 1 + 2n(2n-1) crack planes the law can only reach z and
//     the 2n planes whose normal is in the plane. The extrapolation reads one plane, so of the values one commit
//     earlier only that one is kept.
//
// Voigt order xx, yy, xy: tensor shear in stresses, engineering shear in strains, as in the 3D law.
//
// tests/ladruno_asd_ps_kernel_check.cpp compares it with the 3D law under the wrapper.

#ifndef LadrunoASDConcretePSKernel_h
#define LadrunoASDConcretePSKernel_h

#include <algorithm>
#include <cmath>

namespace LadrunoASDConcretePSKernel {

// One point of a hardening law, and a view of the whole law (after regularization).
struct LawPoint {
  double x, y, q;   // total strain, nominal stress, effective stress
};

struct Law {
  const LawPoint* p = nullptr;
  int n = 0;
  double xtol = 0.0;
  double ytol = 0.0;

  struct Value {
    double x, d, q;   // strain, cracking damage, effective stress
  };

  // ASDConcrete3DMaterial::HardeningLaw::evaluateAt, same expressions.
  Value at(double x) const
  {
    double x1, x2, y1, y2, q1, q2;
    int i = 1;
    while (i < n && !(x <= p[i].x + xtol))
      ++i;
    if (i < n) {
      const LawPoint& a = p[i - 1];
      const LawPoint& b = p[i];
      x1 = a.x; x2 = b.x; y1 = a.y; y2 = b.y; q1 = a.q; q2 = b.q;
    }
    else {
      const LawPoint& a = p[n - 2];
      const LawPoint& b = p[n - 1];
      const double span = x - b.x;
      x1 = b.x;
      x2 = x;
      y1 = b.y;
      double t = (b.y - a.y) / (b.x - a.x);
      y2 = t > 0.0 ? y1 + span * t : y1;
      q1 = b.q;
      t = (b.q - a.q) / (b.x - a.x);
      q2 = t > 0.0 ? q1 + span * t : q1;
    }
    const double w = x2 - x1;
    const double r = w > 0.0 ? (x - x1) / w : 0.0;
    const double y = std::max(ytol, y1 + (y2 - y1) * r);
    const double q = std::max(ytol, q1 + (q2 - q1) * r);
    return Value{ x, 1.0 - y / q, q };
  }
};

// The in-plane crack normals for n90 divisions every 90 degrees. n90 = 0: one isotropic variable, no normals.
struct Normals {
  int n = 0;                    // number of in-plane normals, 2 * n90
  const double* nx = nullptr;
  const double* ny = nullptr;

  static int count(int n90) { return n90 > 0 ? 2 * n90 : 0; }
  static int planes(int n90) { return 1 + count(n90); }   // slot 0 is z (or the only, isotropic one)

  // Same expressions as CrackPlanesStorage::get at ay = 90 degrees.
  static void fill(int n90, double* nx, double* ny)
  {
    const double dangle = 3.14159265358979323846 / 2.0 / static_cast<double>(n90);
    const double say = std::sin(static_cast<double>(n90) * dangle);
    for (int i = 0; i < 2 * n90; ++i) {
      const double ax = static_cast<double>(i) * dangle;
      nx[i] = std::cos(ax) * say;
      ny[i] = std::sin(ax) * say;
    }
  }

  // Slot of the plane closest to (a0, a1); the first one on a tie.
  int closest(double a0, double a1) const
  {
    int loc = 0;
    double best = -1.0;
    for (int i = 0; i < n; ++i) {
      const double d = std::fabs(a0 * nx[i] + a1 * ny[i]);
      if (d > best) {
        best = d;
        loc = i + 1;
      }
    }
    return loc;
  }
};

struct Params {
  double E = 0.0;
  double c11 = 0.0, c12 = 0.0, c33 = 0.0;           // plane-stress elastic matrix
  double lubA = 0.0, lubB = 0.0, lubG = 0.0;        // alpha, beta, gamma of the Lubliner criterion
  double fcft = 10.0;
  double cdf = 0.0;
  double eta = 0.0;
  double sden = 1.0, expz = 0.0;                    // smoothing: 2 sig^2, and the weight at 90 degrees
  double sr0 = 0.0, sreps0 = 1.0;                   // -shearRetention
  Law ht, hc;
  Normals nt, nc;
  double tiny = 0.0;                                // see setTiny

  // A principal stress below 1e-6 of the tensile strength counts as 0 in the split that the next step holds. The law
  // then gives it the Heaviside value 1/2. Round-off would make that 0 or 1, and the stiffness across a uniaxial stress
  // would depend on it: next to nothing or all of E in a cracked point, and one or the other as the axes turn.
  void setTiny()
  {
    tiny = 0.0;
    for (int i = 0; i < ht.n; ++i)
      tiny = std::max(tiny, 1.0e-6 * ht.p[i].y);
  }

  void set(double E_, double v, double Kc, double fcft_, double cdf_, double eta_, double smoothing_rad)
  {
    E = E_;
    c11 = E / (1.0 - v * v);
    c12 = v * c11;
    c33 = 0.5 * E / (1.0 + v);
    fcft = fcft_;
    cdf = cdf_;
    eta = eta_;
    const double fb = 1.16, fc = 1.0;
    lubG = 3.0 * (1.0 - Kc) / (2.0 * Kc - 1.0);
    lubA = (fb - fc) / (2.0 * fb - fc);
    lubB = fc / (1.0 / fcft) * (1.0 - lubA) - (1.0 + lubA);
    const double sig = std::max(1.0e-6, smoothing_rad) / 2.3546;
    sden = 2.0 * sig * sig;
    const double a = std::acos(0.0);
    expz = std::exp(-a * a / sden);
  }
};

// Committed state of a point. The crack-plane strains live outside: planes(n90) values for each law.
struct State {
  double eps[3] = { 0.0, 0.0, 0.0 };
  double seff[3] = { 0.0, 0.0, 0.0 };
  double a0 = 1.0, a1 = 0.0;          // first in-plane axis of the split; the second one is (-a1, a0)
  double ha = 0.5, hb = 0.5;          // Heaviside values of the two principal stresses
  double R = 0.0;
  double xt = 0.0, xtOld = 0.0;       // strain at the current crack plane, now and one commit earlier
  double xc = 0.0, xcOld = 0.0;
  double srn[2] = { 0.0, 0.0 };       // crack normal at the largest tensile strain so far (-shearRetention, crackPattern)
  double crn[2] = { 0.0, 0.0 };       // the same in compression (crushPattern)
  double xtMax = 0.0, xcMax = 0.0;
  double keep = 1.0;                  // 0: no retained shear in the next step (-shearRetention)
};

// The law of the step for one extrapolation factor.
struct Secant {
  double s0[3];
  double C[9];                        // row major
  double dt = 0.0, dc = 0.0;
};

// Result of the implicit evaluation.
struct Implicit {
  double stress[3];
  double seff[3];
  double dt = 0.0, dc = 0.0;
  double a0, a1, ha, hb, R;
  int locT, locC;                     // closest crack planes
  int nextT, nextC;                   // the ones the next step follows: others only for a stress next to zero
  double dtNext, dcNext;              // and the total damage there
  bool keep;                          // false: no retained shear, now and in the next step (-shearRetention)
  double tn[2], cn[2];                // in-plane part of their normals: a principal axis, or 0 for z
  bool growT, growC;
  double xt, xc;                      // new strain at locT, locC
  double xtTrial, xcTrial;
};

// What a point can take from outside, for a regularization that is still to be chosen (#1765). Null: the point's own, which is
// what every caller uses today.
//   drive  the driving strains (tension, compression) that the damage grows with, in place of the point's own two. Those are
//          Implicit::xtTrial and xcTrial of a call without them; an average of neighbours would be made from them.
//   lawT, lawC  the laws by the slot of the crack plane (0 is z), each made for the width of a crack across that plane, in place
//          of the one law P.ht, P.hc.
struct Outside {
  const double* drive = nullptr;
  const Law* lawT = nullptr;
  const Law* lawC = nullptr;
};

struct Damage {
  double tp, cp;                      // plastic damage, for the effective stress
  double t, c;                        // total damage, for the nominal stress
};

inline double heaviside(double x) { return x > 0.0 ? 1.0 : (x < 0.0 ? 0.0 : 0.5); }

inline Damage damage(const Params& P, const Law::Value& pt, double xtPl, const Law::Value& pc, double xcPl, double R,
                     const Law& hc)
{
  Damage D;
  double s = (pt.x - xtPl) * P.E;
  D.tp = s > 0.0 ? 1.0 - pt.q / s : 0.0;
  s = (pc.x - xcPl) * P.E;
  D.cp = s > 0.0 ? 1.0 - pc.q / s : 0.0;
  double pcd = pc.d;
  if (R != 0.0) {   // cross damage; with R = 0 the mix below returns its second argument, up to round-off
    const Law::Value a = hc.at(pt.x * P.fcft);
    const double aPl = a.x - a.q / P.E;
    s = (a.x - aPl) * P.E;
    const double ap = s > 0.0 ? 1.0 - a.q / s : 0.0;
    D.cp = 1.0 - (1.0 - D.cp) * (1.0 - R * ap);
    pcd = 1.0 - (1.0 - pcd) * (1.0 - R * a.d);
  }
  D.t = pt.d + D.tp - pt.d * D.tp;
  D.c = pcd + D.cp - pcd * D.cp;
  return D;
}

inline void elastic(const Params& P, const double e[3], double s[3])
{
  s[0] = P.c11 * e[0] + P.c12 * e[1];
  s[1] = P.c12 * e[0] + P.c11 * e[1];
  s[2] = P.c33 * e[2];
}

inline double shearRetentionBeta(const Params& P, const State& st)
{
  const double enn = st.srn[0] * st.srn[0] * st.eps[0] + st.srn[1] * st.srn[1] * st.eps[1]
                   + st.srn[0] * st.srn[1] * st.eps[2];
  return P.sr0 / (1.0 + std::max(0.0, enn) / P.sreps0);
}

// The law of the step: factor is the extrapolation factor (ratio times -implexAlpha).
// lawT, lawC: with Outside::lawT, lawC, the ones of the planes that the last commit follows (Implicit::nextT, nextC).
inline void explicitSecant(const Params& P, const State& st, double factor, Secant& K, const Law* lawT = nullptr,
                           const Law* lawC = nullptr)
{
  const Law& ht = lawT ? *lawT : P.ht;
  const Law& hc = lawC ? *lawC : P.hc;
  Law::Value p0 = ht.at(st.xt);
  const double xtPl = p0.x - p0.q / P.E;
  p0 = hc.at(st.xc);
  const double xcPl = p0.x - p0.q / P.E;
  const Law::Value pt = ht.at(st.xt + factor * (st.xt - st.xtOld));
  const Law::Value pc = hc.at(st.xc + factor * (st.xc - st.xcOld));
  const Damage D = damage(P, pt, xtPl, pc, xcPl, st.R, hc);
  K.dt = D.t;
  K.dc = D.c;

  // W = I - dt PT - dc (I - PT), PT = I/2 + (ha - 1/2) paa + (hb - 1/2) pbb
  const double dif = D.t - D.c;
  const double d0 = 1.0 - D.c - 0.5 * dif;
  const double ka = dif * (st.ha - 0.5);
  const double kb = dif * (st.hb - 0.5);
  const double aa = st.a0 * st.a0, bb = st.a1 * st.a1, ab = st.a0 * st.a1;
  const double ma[3] = { aa, bb, ab };
  const double mb[3] = { bb, aa, -ab };
  double W[9];
  for (int i = 0; i < 3; ++i) {
    const double ra = ka * ma[i], rb = kb * mb[i];
    W[3 * i + 0] = -(ra * ma[0] + rb * mb[0]);
    W[3 * i + 1] = -(ra * ma[1] + rb * mb[1]);
    W[3 * i + 2] = -2.0 * (ra * ma[2] + rb * mb[2]);
    W[3 * i + i] += d0;
  }

  if (P.sr0 > 0.0 && D.t > 0.0 && st.keep != 0.0) {
    // W += beta Ps (I - W), Ps = 2 mnt (x) wnt: the shear traction on the plane of the crack normal n
    const double beta = shearRetentionBeta(P, st);
    const double n0 = st.srn[0], n1 = st.srn[1];
    const double m[3] = { -2.0 * n0 * n1, 2.0 * n0 * n1, n0 * n0 - n1 * n1 };
    const double w[3] = { -n0 * n1, n0 * n1, n0 * n0 - n1 * n1 };
    double r[3];
    for (int j = 0; j < 3; ++j)
      r[j] = beta * (w[j] - (w[0] * W[j] + w[1] * W[3 + j] + w[2] * W[6 + j]));
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
        W[3 * i + j] += m[i] * r[j];
  }

  for (int i = 0; i < 3; ++i) {
    const double w0 = W[3 * i], w1 = W[3 * i + 1], w2 = W[3 * i + 2];
    K.s0[i] = w0 * st.seff[0] + w1 * st.seff[1] + w2 * st.seff[2];
    K.C[3 * i + 0] = w0 * P.c11 + w1 * P.c12;
    K.C[3 * i + 1] = w0 * P.c12 + w1 * P.c11;
    K.C[3 * i + 2] = w2 * P.c33;
  }
}

// T is double, and a dual number in the tests.
template <class T> inline void trialStress(const State& st, const Secant& K, const T eps[3], T s[3])
{
  const T e0 = eps[0] - st.eps[0], e1 = eps[1] - st.eps[1], e2 = eps[2] - st.eps[2];
  for (int i = 0; i < 3; ++i)
    s[i] = K.s0[i] + K.C[3 * i] * e0 + K.C[3 * i + 1] * e1 + K.C[3 * i + 2] * e2;
}

// lublinerCriterion with fc = 1, ft = 1 / fcft, k1 = 1.
inline double lubliner(const Params& P, double s1, double s2, double s3)
{
  const double I1 = s1 + s2 + s3;
  const double p = I1 / 3.0;
  const double d1 = s1 - p, d2 = s2 - p, d3 = s3 - p;
  const double J2 = 0.5 * (d1 * d1 + d2 * d2 + d3 * d3);
  const double t = s1 > 0.0 ? s1 : 0.0;
  const double c = s1 < 0.0 ? -s1 : 0.0;
  return 1.0 / (1.0 - P.lubA) * (P.lubA * I1 + std::sqrt(3.0 * J2) + P.lubB * t - P.lubG * c);
}

// The implicit law at strain eps. dtime is the time increment, used by the viscosity only.
// pt, pc: the committed crack-plane strains (Normals::planes values each). Nothing is written to the state. out: see Outside.
inline void implicitLaw(const Params& P, const State& st, const double* planesT, const double* planesC,
                        const double eps[3], double dtime, Implicit& o, const Outside* out = nullptr)
{
  const auto ht = [&P, out](int slot) -> const Law& { return out && out->lawT ? out->lawT[slot] : P.ht; };
  const auto hc = [&P, out](int slot) -> const Law& { return out && out->lawC ? out->lawC[slot] : P.hc; };
  const double de[3] = { eps[0] - st.eps[0], eps[1] - st.eps[1], eps[2] - st.eps[2] };
  double S[3];
  elastic(P, de, S);
  for (int i = 0; i < 3; ++i)
    S[i] += st.seff[i];

  // principal stresses: the one rotation of the 3D law's Jacobi loop, with its tolerance and its round-off test
  double da = S[0], db = S[1];
  o.a0 = 1.0;
  o.a1 = 0.0;
  const double g = 100.0 * std::fabs(S[2]);
  if (std::fabs(S[2]) > 1.0e-8 && (std::fabs(da) + g != std::fabs(da) || std::fabs(db) + g != std::fabs(db))) {
    const double h = db - da;
    double t;
    if (std::fabs(h) + g == std::fabs(h))
      t = S[2] / h;
    else {
      const double r = h / S[2];
      t = r > 0.0 ? 2.0 / (r + std::sqrt(4.0 + r * r)) : -2.0 / (-r + std::sqrt(4.0 + r * r));
    }
    const double c = 1.0 / std::sqrt(1.0 + t * t);
    const double s = t * c;
    o.a0 = c;
    o.a1 = -s;
    da -= t * S[2];
    db += t * S[2];
  }

  // Below tiny the sign is round-off, and what the next step holds leaves it out: the split, and the crack planes it
  // follows. All that is committed keeps it: stresses, equivalent strains and the planes they belong to.
  const double za = std::fabs(da) < P.tiny ? 0.0 : da;
  const double zb = std::fabs(db) < P.tiny ? 0.0 : db;

  // sort with the 3D law's three exchanges; axis 2 is z, with a stress of exactly 0
  double si[3] = { da, db, 0.0 };
  int ax[3] = { 0, 1, 2 };
  for (int k = 0; k < 3; ++k) {
    const int i = k == 1 ? 1 : 0;
    if (si[i] < si[i + 1]) {
      std::swap(si[i], si[i + 1]);
      std::swap(ax[i], ax[i + 1]);
    }
  }

  // split
  o.ha = heaviside(za);
  o.hb = heaviside(zb);
  const double aa = o.a0 * o.a0, bb = o.a1 * o.a1, ab = o.a0 * o.a1;
  const double ta = da > 0.0 ? da : 0.0, tb = db > 0.0 ? db : 0.0;
  const double ST[3] = { ta * aa + tb * bb, ta * bb + tb * aa, (ta - tb) * ab };
  const double ca = da - ta, cb = db - tb;
  const double SC[3] = { ca * aa + cb * bb, ca * bb + cb * aa, (ca - cb) * ab };
  o.R = 0.0;
  if (P.cdf != 0.0) {
    const double num = P.cdf * (ta + tb);
    const double den = std::fabs(num) - ca - cb;
    if (num > 0.0 && den > 0.0)
      o.R = num / den;
  }

  // crack planes: tension at the largest principal stress, compression at the smallest
  const double V[3][2] = { { o.a0, o.a1 }, { -o.a1, o.a0 }, { 0.0, 0.0 } };
  o.tn[0] = V[ax[0]][0];
  o.tn[1] = V[ax[0]][1];
  o.cn[0] = V[ax[2]][0];
  o.cn[1] = V[ax[2]][1];
  o.locT = ax[0] == 2 ? 0 : P.nt.closest(o.tn[0], o.tn[1]);
  o.locC = ax[2] == 2 ? 0 : P.nc.closest(o.cn[0], o.cn[1]);

  // The planes that the next step follows. With one stress of 0 in the plane, its axis is the one for the other damage: the
  // compressive one across a tension, the tensile one across a compression. Without stress there is no axis: z for both.
  o.nextT = o.locT;
  o.nextC = o.locC;
  if (za == 0.0 && zb == 0.0)
    o.nextT = o.nextC = 0;
  else if (za == 0.0 || zb == 0.0) {
    const double* free = V[za == 0.0 ? 0 : 1];
    if (za + zb > 0.0)
      o.nextC = P.nc.closest(free[0], free[1]);
    else
      o.nextT = P.nt.closest(free[0], free[1]);
  }

  Law::Value pt = ht(o.locT).at(planesT[o.locT]);
  Law::Value pc = hc(o.locC).at(planesC[o.locC]);
  const double xtPl = pt.x - pt.q / P.E;
  const double xcPl = pc.x - pc.q / P.E;

  double r1 = 0.0, r2 = 1.0;
  if (dtime > 0.0 && P.eta > 0.0) {
    r1 = P.eta / (P.eta + dtime);
    r2 = dtime / (P.eta + dtime);
  }
  o.xtTrial = xtPl;
  if (!(si[0] < ht(o.locT).ytol))
    o.xtTrial += lubliner(P, si[0], si[1], si[2]) * (1.0 / P.fcft) / P.E;
  o.xcTrial = lubliner(P, std::min(si[0], 0.0), std::min(si[1], 0.0), std::min(si[2], 0.0)) / P.E + xcPl;
  if (out && out->drive) {
    o.xtTrial = out->drive[0];
    o.xcTrial = out->drive[1];
  }
  o.growT = o.xtTrial > pt.x;
  if (o.growT)
    pt = ht(o.locT).at(r1 * pt.x + r2 * o.xtTrial);
  o.growC = o.xcTrial > pc.x;
  if (o.growC)
    pc = hc(o.locC).at(r1 * pc.x + r2 * o.xcTrial);
  o.xt = pt.x;
  o.xc = pc.x;

  const Damage D = damage(P, pt, xtPl, pc, xcPl, o.R, hc(o.locC));
  o.dt = D.t;
  o.dc = D.c;
  o.dtNext = D.t;
  o.dcNext = D.c;
  if (o.nextT != o.locT || o.nextC != o.locC) {   // a plane that is followed but not loaded keeps its strain
    double tPl = xtPl, cPl = xcPl;
    if (o.nextT != o.locT) {
      pt = ht(o.nextT).at(planesT[o.nextT]);
      tPl = pt.x - pt.q / P.E;
    }
    if (o.nextC != o.locC) {
      pc = hc(o.nextC).at(planesC[o.nextC]);
      cPl = pc.x - pc.q / P.E;
    }
    const Damage N = damage(P, pt, tPl, pc, cPl, o.R, hc(o.nextC));
    o.dtNext = N.t;
    o.dcNext = N.c;
  }

  // Retained shear needs tensile damage. Across a compression a stress next to zero is no tension: as in the 3D law with a
  // small compression there, the plane normal to z decides. Otherwise the retained shear would add to that stress, the stress
  // would change its sign, and a constant load would switch the term on and off for ever.
  o.keep = true;
  if (P.sr0 > 0.0 && (za == 0.0 || zb == 0.0) && za + zb < 0.0) {
    pt = ht(0).at(planesT[0]);
    o.keep = damage(P, pt, pt.x - pt.q / P.E, pc, xcPl, 0.0, hc(o.locC)).t > 1.0e-12;   // not a round-off
  }
  for (int i = 0; i < 3; ++i) {
    o.seff[i] = (1.0 - D.tp) * ST[i] + (1.0 - D.cp) * SC[i];
    o.stress[i] = (1.0 - D.t) * ST[i] + (1.0 - D.c) * SC[i];
  }
  if (P.sr0 > 0.0 && o.dtNext > 0.0 && o.keep) {
    const double n0 = st.srn[0], n1 = st.srn[1];
    const double l0 = ST[0] + SC[0] - o.stress[0];
    const double l1 = ST[1] + SC[1] - o.stress[1];
    const double l2 = ST[2] + SC[2] - o.stress[2];
    const double tau = shearRetentionBeta(P, st) * (n0 * n1 * (l1 - l0) + (n0 * n0 - n1 * n1) * l2);
    o.stress[0] -= 2.0 * n0 * n1 * tau;
    o.stress[1] += 2.0 * n0 * n1 * tau;
    o.stress[2] += (n0 * n0 - n1 * n1) * tau;
  }
}

// Smoothed update of the crack-plane strains: x at the closest plane, x exp(-angle^2 / sden) at the others.
inline void updatePlanes(const Params& P, const Normals& N, double* planes, int loc, const double a[2], double x)
{
  if (N.n > 0) {
    if (loc != 0)
      planes[0] = std::max(planes[0], x * P.expz);
    for (int i = 0; i < N.n; ++i) {
      if (!(x > planes[i + 1]))   // the weight is at most 1
        continue;
      const double angle = std::acos(std::fabs(a[0] * N.nx[i] + a[1] * N.ny[i]));   // pi / 2 for a = z
      const double v = x * std::exp(-(angle * angle) / P.sden);   // NaN if the cosine rounds above 1: ignored below,
      if (v > planes[i + 1])                                      // as in the 3D law; the closest plane is set after
        planes[i + 1] = v;
    }
  }
  planes[loc] = std::max(planes[loc], x);
}

// Accept an implicit evaluation as the committed state.
inline void commit(const Params& P, State& st, double* planesT, double* planesC, const double eps[3], const Implicit& o)
{
  st.xtOld = planesT[o.nextT];
  st.xcOld = planesC[o.nextC];
  if (o.growT) {
    updatePlanes(P, P.nt, planesT, o.locT, o.tn, o.xt);
    if (o.xtTrial > st.xtMax) {
      st.xtMax = o.xtTrial;
      st.srn[0] = o.tn[0];
      st.srn[1] = o.tn[1];
    }
  }
  if (o.growC) {
    updatePlanes(P, P.nc, planesC, o.locC, o.cn, o.xc);
    if (o.xcTrial > st.xcMax) {
      st.xcMax = o.xcTrial;
      st.crn[0] = o.cn[0];
      st.crn[1] = o.cn[1];
    }
  }
  st.xt = planesT[o.nextT];
  st.xc = planesC[o.nextC];
  for (int i = 0; i < 3; ++i) {
    st.eps[i] = eps[i];
    st.seff[i] = o.seff[i];
  }
  st.a0 = o.a0;
  st.a1 = o.a1;
  st.ha = o.ha;
  st.hb = o.hb;
  st.R = o.R;
  st.keep = o.keep ? 1.0 : 0.0;
}

} // namespace LadrunoASDConcretePSKernel

#endif
