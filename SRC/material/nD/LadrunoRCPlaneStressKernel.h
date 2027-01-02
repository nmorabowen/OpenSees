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

// Ladruno WP-1776 (issue 1776). LadrunoRCConcrete in plane stress without the search for the strain across: the plane form.
// Read by the PlaneStress view of LadrunoRCConcrete (-nativePlaneStress) and made to be the law of a block of layered-section
// points too: no OpenSees, a state of plain numbers, constant data shared by all the points of one material.
//
// Same law as LadrunoRCKernel.h (returnMap3DT) at sigma_33 = tau_23 = tau_13 = 0:
//
//  1. z is a principal direction of the effective stress S, and the add-ons of the membrane plane (beta, tension stiffening,
//     crack shear, cracked nu) neither read eps_33 nor write sigma_33. So sigma_33 = w S_33, w = wt or beta wc, and w > 0
//     always (both are y(x) / (E (x - x_pl)), and y has a floor). sigma_33 = 0 is S_33 = 0, in implicit mode and under -implex.
//     S is the plane-stress elastic predictor S_n + C0ps (eps - eps_n).
//  2. The principal stresses are c + r, c - r and 0. No Jacobi, no 6 x 6 projectors. Kc and -lublinerReduced drop out: both
//     act on the largest clipped principal stress, which is never below zero here.
//  3. Left is one scalar search, in the step where the damage gate opens the tension-stiffening floor: the fraction of the step
//     at which the crack forms. Both functions are convex along the step, so Newton from the end of the step is monotone.
//
// A change of the law goes in LadrunoRCKernel.h and here: tests/test_wp1776_rc_plane_form_cpp.py compares the two.
//
// Voigt xx, yy, xy: engineering shear in strains, tensor shear in stresses.
#ifndef LadrunoRCPlaneStressKernel_h
#define LadrunoRCPlaneStressKernel_h

#include <math.h>
#include <cmath>
#include <type_traits>
#include "LadrunoDual.h"
#include "LadrunoRCKernel.h"      // Params, the two curves and the scalar formulas: one source for both forms

namespace ladruno_rc_ps {

namespace rc = ladruno_rc_kernel;
using ladruno_dual::value;

enum { OK = 0, REFUSED = 1 };     // the host turns REFUSED into LADRUNO_MATERIAL_REFUSED

// ------------------------------------------------------------------------------------------------ shared constant data
struct Data {
  rc::Params P;
  double c11[2], c12[2], g[2];    // plane-stress elastic matrix; [1] with -crackedNu
  double al, kt, bt, kc;          // Lubliner: xt = kt (2 al c + sqrt(c^2 + 3 r^2) + bt S1), xc = kc (2 al c + sqrt(..))
  double xtPeak, gate, sth, vref;
  bool   needE1, sharpSecant;     // sharpSecant: exact rotation of the split in the secant; false = today's mean

  // 0 when this law has the plane form, else the reason. Call after the curves are regularized for the length of the point.
  const char* set(const rc::Params& p)
  {
    P = p;
    if (P.addonPlane == 1) return "-addonPlane spatial: beta and the floor read eps_33, and the floor writes sigma_33";
    if (P.cdf != 0.0 || P.eta != 0.0) return "cdf and eta: no parser sets them";
    if (P.ht.n < 2 || P.hc.n < 2 || !(P.E > 0.0)) return "no curves or no modulus";
    for (int i = 0; i < rc::MAXPTS; ++i)
      if ((i < P.ht.n && !(fabs(P.ht.q[i]) < 1.0e300)) || (i < P.hc.n && !(fabs(P.hc.q[i]) < 1.0e300)))
        return "a curve has an infinite effective stress (flat at its strength, then down to zero with damage 1): give a last damage below 1 in -Td and -Cd";
    for (int k = 0; k < 2; ++k) {
      const double nu = (k == 1 && P.crackedNu >= 0.0) ? P.crackedNu : P.nu;
      c11[k] = P.E / (1.0 - nu * nu); c12[k] = nu * c11[k]; g[k] = 0.5 * P.E / (1.0 + nu);
    }
    const double fb = 1.16;
    al = (fb - 1.0) / (2.0 * fb - 1.0);
    kc = 1.0 / ((1.0 - al) * P.E);
    kt = kc / P.fcft_ratio;
    bt = P.fcft_ratio * (1.0 - al) - (1.0 + al);
    xtPeak = rc::backbonePeakAbscissa(P.ht);
    gate = rc::tensileGate(P);
    sth = (P.crackSpacing > 0.0) ? P.crackSpacing : (P.lch > 0.0 ? P.lch : 1.0);
    vref = 0.18 * P.sqrtFc;
    needE1 = P.betaOn || P.tensStiffMode != 0 || P.interlockOn || (P.crackedNu >= 0.0 && P.crackGate != 1);
    sharpSecant = true;   // never more iterations than the mean in tests/_testbed/rc_native_ps_wall.py: 2731 / 2853, and 308 / 600 under -implex
    return 0;
  }
};

// ------------------------------------------------------------------------------------------------ state: plain numbers
struct Hist {
  double eps[3] = {0, 0, 0}, seff[3] = {0, 0, 0};
  double xt = 0, xc = 0;                  // thresholds
  double plt = 0, plc = 0;                // their plastic parts      } made from the above at the commit,
  double bst = 0, bsc = 0;                // the same less overshoot  } kept because every trial needs them
  double e1 = 0;                          // principal strain, only if Data::needE1
  double xtOld = 0, xcOld = 0, e1Old = 0; // -implex: one commit earlier
  double tsScale = -1, tsEmax = 0;        // -tensStiff with the damage gate
  double nx = 1, ny = 0, wmax = 0;        // normal of crack 1, largest width
  double tau = 0, slip = 0;               // -cyclic: shear on the crack, and its path length (-xcrack)
  double betaSr = 1;                      // output: crack shear carried (see RCHist::betaSr)
  double open1 = 0, open2 = 0, cap1 = 0, cap2 = 0;   // -crackShearLaw vc
  double dt = 0, dc = 0;                  // damages, for output and for the error of -implex
  double nuCr = 0, cracked = 0, cracked2 = 0;        // 0 / 1 (doubles, so that a state can be sent as it is)
  double sig[3] = {0, 0, 0};              // nominal stress
};
// Committed and trial. Under -implex a trial writes t.eps, t.sig, t.dt and t.dc only. ok = 0 after a refused trial: the commit
// then refuses too, until an accepted trial or a revert.
struct State { Hist n, t; double ok = 1; };
static_assert(std::is_trivially_copyable<State>::value && sizeof(State) % sizeof(double) == 0, "a state is plain numbers");
static const double EMAX = 1.0e10;        // a strain above this, or nan, is refused: a diverged trial and not a strain

// The outside driving strain: x[0] tension, x[1] compression, in place of the local equivalent strains. loc is what the point
// itself would use, to be averaged by the element. The derivatives are filled when a tangent is asked for. Under -implex a trial
// does not read it (its thresholds are extrapolated): give it at the commit, which also fills loc. The point of a step at which
// the crack forms takes x as linear in the step, where the local strain is not.
struct Drive { double x[2]; double loc[2]; double dsdx[6]; double dlocde[6]; };   // 3 x 2 and 2 x 3, row major

struct Counter { long maps = 0, searches = 0, passes = 0; int worst = 0; };       // tests only

// ------------------------------------------------------------------------------------------------ the law without add-ons
template <class T> struct Bare {
  T e1, p1[2]; int degen; int nu;
  T c, r, m[2];                           // centre, radius, (cos 2a, sin 2a) of the first axis
  T S1, S2, ST[3], SC[3];
  T xt, xc, loc[2];
  T wt, wc, rt, rcf, beta;                // nominal factors wt, wc (without beta); effective factors rt, rcf
  T s[3];
};

inline double radius(double h, double t) { return sqrt(h * h + t * t); }
template <int N> inline ladruno_dual::Dual<N> radius(const ladruno_dual::Dual<N>& h, const ladruno_dual::Dual<N>& t)
{ return rc::sqrtKink(h * h + t * t); }

template <class T> inline T measT(const Data& D, const T& c, const T& r)
{
  const T S1 = c + r;
  if (!(S1 >= D.gate)) return T(0.0);
  return D.kt * (2.0 * D.al * c + rc::sqrtKink(c * c + 3.0 * r * r) + D.bt * S1);
}
template <class T> inline T measC(const Data& D, const T& c, const T& r)
{
  if (!(c - r < 0.0)) return T(0.0);
  if (c + r < 0.0) return D.kc * (2.0 * D.al * c + rc::sqrtKink(c * c + 3.0 * r * r));
  return (r - c) / D.P.E;
}
inline double plasticPart(const rc::Backbone& b, double x, double E)
{
  if (!(x > 0.0)) return 0.0;
  const double pl = x - rc::evaluateAt(b, x).q / E;
  return pl > 0.0 ? pl : 0.0;
}
// y and q at x, over the trial effective stress E (x - pl) that loads to x. On the floor of the curve (q = YTOL: a virgin point
// loaded by round-off) both are 1; the 3D law gives YTOL / stress there, and its dual needs a correction (quirk WP-263, YTOL).
template <class T> inline void factors(const rc::Backbone& b, const T& x, double pl, double E, T& w, T& r)
{
  const rc::HPointT<T> p = rc::evaluateAt(b, x);
  const T den = E * (x - pl);
  if (!(p.q > rc::YTOL) && !(den > rc::YTOL) && pl == 0.0) { w = r = T(1.0); return; }   // a virgin point only: at the far end of a curve that ends at zero q is YTOL too
  if (den > 0.0) { w = p.y / den; r = p.q / den; } else { w = p.y / p.q; r = T(1.0); }
}

template <class T>
inline void bare(const Data& D, const Hist& n, const T e[3], const T* drive, bool expl, double f, Bare<T>& B)
{
  const rc::Params& P = D.P;
  B.e1 = T(0.0); B.p1[0] = T(1.0); B.p1[1] = T(0.0); B.degen = 0;
  if (D.needE1) B.e1 = rc::eps1FromMembrane(e[0], e[1], e[2], B.p1, &B.degen);
  B.nu = n.nuCr > 0.5;
  if (P.crackedNu >= 0.0 && !B.nu) {
    if (P.crackGate == 1) { if (n.xt > D.xtPeak) B.nu = 1; }
    else if (B.e1 >= P.crackStrain && P.crackStrain > 0.0) B.nu = 1;
  }
  const double c11 = D.c11[B.nu], c12 = D.c12[B.nu], g = D.g[B.nu];
  const T d0 = e[0] - n.eps[0], d1 = e[1] - n.eps[1], d2 = e[2] - n.eps[2];
  const T s0 = n.seff[0] + c11 * d0 + c12 * d1, s1 = n.seff[1] + c12 * d0 + c11 * d1, s2 = n.seff[2] + g * d2;
  const T h = 0.5 * (s0 - s1);
  B.c = 0.5 * (s0 + s1);
  B.r = radius(h, s2);
  B.S1 = B.c + B.r; B.S2 = B.c - B.r;
  if (B.r > 0.0) { B.m[0] = h / B.r; B.m[1] = s2 / B.r; } else { B.m[0] = T(1.0); B.m[1] = T(0.0); }
  if (!(B.S2 < 0.0))      { B.ST[0] = s0; B.ST[1] = s1; B.ST[2] = s2; B.SC[0] = B.SC[1] = B.SC[2] = T(0.0); }
  else if (!(B.S1 > 0.0)) { B.SC[0] = s0; B.SC[1] = s1; B.SC[2] = s2; B.ST[0] = B.ST[1] = B.ST[2] = T(0.0); }
  else {
    const T q = 0.5 * B.S1;
    B.ST[0] = q * (1.0 + B.m[0]); B.ST[1] = q * (1.0 - B.m[0]); B.ST[2] = q * B.m[1];
    B.SC[0] = s0 - B.ST[0]; B.SC[1] = s1 - B.ST[1]; B.SC[2] = s2 - B.ST[2];
  }

  T eb = B.e1;
  if (expl && P.betaOn) { const double x = n.e1 + f * (n.e1 - n.e1Old); eb = T(x > 0.0 ? x : 0.0); }
  B.beta = P.betaOn ? rc::betaCompr(eb, P.betaFloor, P.betaC) : T(1.0);

  B.xt = T(n.xt); B.xc = T(n.xc);
  if (expl) {
    const double a = n.xt + f * (n.xt - n.xtOld), b = n.xc + f * (n.xc - n.xcOld);
    if (a > n.xt) B.xt = T(a);
    if (b > n.xc) B.xc = T(b);
  }
  else {
    B.loc[0] = measT(D, B.c, B.r) + n.bst; B.loc[1] = measC(D, B.c, B.r) + n.bsc;
    const T& xt = drive ? drive[0] : B.loc[0];
    const T& xc = drive ? drive[1] : B.loc[1];
    if (xt > n.xt) B.xt = xt;
    if (xc > n.xc) B.xc = xc;
  }
  factors(P.ht, B.xt, n.plt, P.E, B.wt, B.rt);
  factors(P.hc, B.xc, n.plc, P.E, B.wc, B.rcf);
  const T bw = B.beta * B.wc;
  for (int i = 0; i < 3; ++i) B.s[i] = B.wt * B.ST[i] + bw * B.SC[i];
}

// ------------------------------------------------------------------------------------------------ the one search
// Value and slope in a of a function that is convex along the step: 0 the tensile threshold, 1 the largest effective stress,
// 2 the principal strain. u = u0 + a u1 for centre, half difference and shear.
template <class T> struct Ray {
  T c0, c1, h0, h1, t0, t1;
  void at(int kind, const Data& D, double base, const T& a, T& f, T& df) const
  {
    const T c = c0 + a * c1, h = h0 + a * h1, t = t0 + a * t1, r = radius(h, t), rr = h * h1 + t * t1;
    const T dr = (r > 0.0) ? T(rr / r) : T(0.0);
    if (kind == 0) {
      const T q = rc::sqrtKink(c * c + 3.0 * r * r);
      f = D.kt * (2.0 * D.al * c + q + D.bt * (c + r)) + base;
      df = D.kt * (2.0 * D.al * c1 + (q > 0.0 ? T((c * c1 + 3.0 * rr) / q) : T(0.0)) + D.bt * (c1 + dr));
    }
    else { f = c + r + base; df = c1 + dr; }
  }
};
// last zero in (lo, 1]; f(1) > 0. Convex, so every Newton step from the right stays at or above the zero.
inline double lastZero(const Ray<double>& R, int kind, const Data& D, double base, double lo, Counter* k)
{
  double a = 1.0; int it = 0;
  for (; it < 80; ++it) {
    double f, df; R.at(kind, D, base, a, f, df);
    if (!(f > 0.0) || !(df > 0.0)) break;
    const double an = a - f / df;
    if (!(an > lo)) { a = lo; ++it; break; }
    if (!(an < a)) break;
    const bool end = a - an < 1.0e-15;
    a = an;
    if (end) { ++it; break; }
  }
  if (k) { k->passes += it; if (it > k->worst) k->worst = it; }
  return a;
}
template <class T> inline T tensStiff(const Data& D, const T& e1, T* slope)
{ T s = 0.0; const T v = rc::tensStiff(e1, D.P.tensStiffMode, D.P.ftPeak, D.P.tensStiffC, D.P.tensStiffAlpha, &s); if (slope) *slope = s; return v; }

// Bare stress along the crack normal and the bond stress at the point of the step where the floor opens. False: take the end.
template <class T>
inline bool onset(const Data& D, const Hist& n, const T e[3], const T* drive, const Bare<T>& B, T& qOn, T& bondOn, Counter* k)
{
  const rc::Params& P = D.P;
  const bool xOpens = n.xt <= D.xtPeak, eOpens = n.e1 <= P.crackStrain;
  if (!xOpens && !eOpens) return false;
  const double c11 = D.c11[B.nu], c12 = D.c12[B.nu], g = D.g[B.nu];
  const T d0 = e[0] - n.eps[0], d1 = e[1] - n.eps[1], d2 = e[2] - n.eps[2];
  const T ds0 = c11 * d0 + c12 * d1, ds1 = c12 * d0 + c11 * d1;
  Ray<T> S, E;
  S.c0 = T(0.5 * (n.seff[0] + n.seff[1])); S.h0 = T(0.5 * (n.seff[0] - n.seff[1])); S.t0 = T(n.seff[2]);
  S.c1 = 0.5 * (ds0 + ds1); S.h1 = 0.5 * (ds0 - ds1); S.t1 = g * d2;
  E.c0 = T(0.5 * (n.eps[0] + n.eps[1])); E.h0 = T(0.5 * (n.eps[0] - n.eps[1])); E.t0 = T(0.5 * n.eps[2]);
  E.c1 = 0.5 * (d0 + d1); E.h1 = 0.5 * (d0 - d1); E.t1 = 0.5 * d2;
  auto plain = [](const Ray<T>& A) { Ray<double> v; v.c0 = value(A.c0); v.c1 = value(A.c1); v.h0 = value(A.h0); v.h1 = value(A.h1);
                                     v.t0 = value(A.t0); v.t1 = value(A.t1); return v; };
  const Ray<double> Sv = plain(S), Ev = plain(E);
  const double base[3] = { n.bst - D.xtPeak, -D.gate, -P.crackStrain };
  auto val = [&](int kind, double a) { double f, df; (kind == 2 ? Ev : Sv).at(kind, D, base[kind], a, f, df); return f; };
  if (k) ++k->searches;
  double a = 0.0; int which = -1;
  T aT = T(0.0);
  if (xOpens && n.xt < D.xtPeak) {
    if (!(B.xt > D.xtPeak)) return false;
    if (drive) { aT = (D.xtPeak - n.xt) / (drive[0] - n.xt); a = value(aT); }        // a given strain: taken as linear in the step
    else {
      for (int kind = 1; kind >= 0; --kind)                                          // both conditions, the later one counts
        if (val(kind, a) < 0.0) { a = lastZero(Sv, kind, D, base[kind], a, k); which = kind; }
      if (which == 0 && val(1, a) < 0.0) { a = lastZero(Sv, 1, D, base[1], a, k); which = 1; }
    }
  }
  if (eOpens && val(2, a) < 0.0) {
    if (!(val(2, 1.0) > 0.0)) return false;
    a = lastZero(Ev, 2, D, base[2], a, k); which = 2;
  }
  if (a >= 1.0) return false;
  if (which >= 0) {                                                                  // da/deps: one step in T, value kept
    aT = T(a);
    if constexpr (ladruno_dual::is_dual<T>::value) {
      T fT, dfT; (which == 2 ? E : S).at(which, D, base[which], T(a), fT, dfT);
      if (value(dfT) > 0.0) { T r = fT / value(dfT); ladruno_dual::zero_value(r); aT -= r; }
    }
  }
  const T x[3] = { n.eps[0] + aT * d0, n.eps[1] + aT * d1, n.eps[2] + aT * d2 };
  T xd[2];
  if (drive) for (int i = 0; i < 2; ++i) { const double x0 = i ? n.xc : n.xt; xd[i] = x0 + aT * (drive[i] - x0); }
  Bare<T> A; bare(D, n, x, drive ? xd : (const T*)0, false, 1.0, A);
  if (k) ++k->maps;
  const T &p = A.p1[0], &q = A.p1[1];
  qOn = A.degen ? T(0.5 * (A.s[0] + A.s[1])) : T(p * p * A.s[0] + q * q * A.s[1] + 2.0 * p * q * A.s[2]);
  bondOn = tensStiff<T>(D, A.e1, 0);
  return true;
}

// ------------------------------------------------------------------------------------------------ the whole map
// s: stress. out: the history after the step (0 in an explicit pass, which makes none). C: secant, double only.
template <class T>
inline void map(const Data& D, const Hist& n, const T e[3], const T* drive, bool expl, double f, T s[3], Hist* out, double* C,
                T* loc, double damage[2], Counter* k)
{
  const rc::Params& P = D.P;
  Bare<T> B;
  bare(D, n, e, drive, expl, f, B);
  if (k) ++k->maps;
  for (int i = 0; i < 3; ++i) s[i] = B.s[i];
  if (loc) { loc[0] = B.loc[0]; loc[1] = B.loc[1]; }
  if (damage) { damage[0] = 1.0 - value(B.wt); damage[1] = 1.0 - value(B.wc); }

  if constexpr (!ladruno_dual::is_dual<T>::value) if (C) {
    const int i = B.nu;
    const double bw = B.beta * B.wc, mean = 0.5 * (B.wt + bw);
    const double w1 = B.S1 > 0.0 ? B.wt : B.S1 < 0.0 ? bw : mean, w2 = B.S2 > 0.0 ? B.wt : B.S2 < 0.0 ? bw : mean;
    double w3 = mean;
    if (D.sharpSecant) {                  // rotation of the axes: exact, no division by a small number
      if (B.S1 > 0.0 && B.S2 < 0.0) w3 = (B.wt * B.S1 - bw * B.S2) / (B.S1 - B.S2);
      else if (B.S1 > 0.0) w3 = B.wt;
      else if (B.S2 < 0.0) w3 = bw;
    }
    const double a = 0.5 * (1.0 + B.m[0]), b = 0.5 * (1.0 - B.m[0]), ab = 0.5 * B.m[1];
    const double m1[3] = { a, b, ab }, m2[3] = { b, a, -ab };
    const double c11 = D.c11[i], c12 = D.c12[i], g = D.g[i];
    const double r1[3] = { a * c11 + b * c12, a * c12 + b * c11, 2.0 * ab * g }, r2[3] = { b * c11 + a * c12, b * c12 + a * c11, -2.0 * ab * g };
    for (int p = 0; p < 3; ++p) for (int q = 0; q < 3; ++q) C[3 * p + q] = (w1 - w3) * m1[p] * r1[q] + (w2 - w3) * m2[p] * r2[q];
    C[0] += w3 * c11; C[1] += w3 * c12; C[3] += w3 * c12; C[4] += w3 * c11; C[8] += w3 * g;
    if (P.tangentMode != 1 && P.betaOn && !expl) {
      const double db = rc::dBetaCompr(B.e1, P.betaFloor, P.betaC);
      if (db != 0.0) {
        const double p = B.p1[0], q = B.p1[1];
        const double P1[3] = { B.degen ? 0.5 : p * p, B.degen ? 0.5 : q * q, B.degen ? 0.0 : p * q };
        for (int u = 0; u < 3; ++u) for (int v = 0; v < 3; ++v) C[3 * u + v] += B.wc * db * B.SC[u] * P1[v];
      }
    }
  }

  // ---- tension stiffening (the comments on its physics are in LadrunoRCKernel.h)
  const T q0[3] = { s[0], s[1], s[2] };
  T tsScale = n.tsScale, tsEmax = n.tsEmax;
  if (P.tensStiffMode != 0) {
    const bool gated = (P.crackGate == 1);
    T et = B.e1;
    if (expl) { const double x = n.e1 + f * (n.e1 - n.e1Old); et = T(x > 0.0 ? x : 0.0); }
    if (et >= P.crackStrain && (!gated || B.xt > D.xtPeak)) {
      T px = B.p1[0], py = B.p1[1];
      if (gated && B.degen) {             // equal strains: keep the committed axis
        double pc[2]; int dg = 0; rc::eps1FromMembrane(n.eps[0], n.eps[1], n.eps[2], pc, &dg);
        px = T(dg ? 1.0 : pc[0]); py = T(dg ? 0.0 : pc[1]);
      }
      T in[3] = { px * px, py * py, px * py }, me[3] = { in[0], in[1], 2.0 * in[2] }, de[3] = { in[0], in[1], in[2] };
      if (B.degen && !gated) { in[0] = in[1] = T(1.0); me[0] = me[1] = de[0] = de[1] = T(0.5); in[2] = me[2] = de[2] = T(0.0); }
      const T q = me[0] * s[0] + me[1] * s[1] + me[2] * s[2];
      T slope = 0.0, bond = tensStiff<T>(D, et, &slope);
      bool two = false, pins2 = true; T in2[3]; double slope2 = 0.0;
      T add2 = 0.0;
      if (gated) {
        if (tsScale < 0.0 && bond > 0.0) {
          T qOn = q, bOn = bond;
          if (!expl) onset(D, n, e, drive, B, qOn, bOn, k);
          if (qOn > 0.0 && bOn > 0.0) tsScale = (qOn < bOn) ? T(qOn / bOn) : T(1.0);
        }
        const bool open = !(tsScale < 0.0);
        const T sc = open ? tsScale : T(0.0);
        if (open) {
          if (et < n.tsEmax) {
            slope = T(tensStiff<double>(D, n.tsEmax, 0) / (n.tsEmax - P.crackStrain));
            bond = slope * (et - P.crackStrain);
          }
          else tsEmax = et;
        }
        bond *= sc; slope *= sc;
        T e2 = e[0] + e[1] - B.e1;
        if (expl) e2 = T(n.eps[0] + n.eps[1] - n.e1);
        if (open && e2 > P.crackStrain && tsEmax > P.crackStrain) {
          const T k2 = sc * tensStiff<T>(D, tsEmax, 0) / (tsEmax - P.crackStrain);
          in2[0] = py * py; in2[1] = px * px; in2[2] = -(px * py);
          const T q2 = in2[0] * s[0] + in2[1] * s[1] + 2.0 * in2[2] * s[2];
          pins2 = !(q2 < 0.0);
          add2 = k2 * (e2 - P.crackStrain);
          if (pins2) add2 -= q2;
          if (add2 > 0.0) { two = true; slope2 = value(k2); }
        }
      }
      const bool pins = !(gated && q < 0.0), shut = gated && tsScale < 0.0;
      const T add = pins ? T(bond - q) : bond;
      const bool one = add > 0.0 && !shut;
      if (two) for (int i = 0; i < 3; ++i) s[i] += add2 * in2[i];
      if (one) for (int i = 0; i < 3; ++i) s[i] += add * in[i];
      if constexpr (!ladruno_dual::is_dual<T>::value)
        if (C && P.tangentMode != 1 && !expl && !(gated && n.tsScale < 0.0)) {
          if (one) {
            double row[3] = { 0, 0, 0 };
            if (pins) for (int j = 0; j < 3; ++j) row[j] = me[0] * C[j] + me[1] * C[3 + j] + me[2] * C[6 + j];
            for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) C[3 * i + j] += in[i] * (slope * de[j] - row[j]);
          }
          if (two) {
            double row[3] = { 0, 0, 0 };
            if (pins2) for (int j = 0; j < 3; ++j) row[j] = in2[0] * C[j] + in2[1] * C[3 + j] + 2.0 * in2[2] * C[6 + j];
            for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) C[3 * i + j] += in2[i] * (slope2 * in2[j] - row[j]);
          }
        }
    }
  }

  // ---- shear on the fixed cracks
  bool cracked = n.cracked > 0.5, cracked2 = n.cracked2 > 0.5;
  double betaSr = 1.0;
  T cx = T(n.nx), cy = T(n.ny), wmax = T(n.wmax), tau = T(n.tau);
  double slip = n.slip, o1v = n.open1, o2v = n.open2, k1v = n.cap1, k2v = n.cap2;
  if (P.interlockOn && P.shearRetMode != 3) {
    const bool vc = (P.crackShearLaw == 1);
    bool fresh = false;
    if (!cracked && B.e1 >= P.crackStrain && !B.degen && !(vc && !(B.xt > D.xtPeak))) { cracked = fresh = true; cx = B.p1[0]; cy = B.p1[1]; }
    if (cracked) {
      const T c2 = cx * cx, s2 = cy * cy, cs = cx * cy;
      const T en = e[0] * c2 + e[1] * s2 + e[2] * cs, en2 = e[0] * s2 + e[1] * c2 - e[2] * cs;
      const T me[3] = { -2.0 * cs, 2.0 * cs, c2 - s2 };
      const T smear = cs * (s[1] - s[0]) + (c2 - s2) * s[2];
      const T slipNow = 2.0 * (e[1] - e[0]) * cs + e[2] * (c2 - s2);
      T carry = smear, floor = smear, G = 0.0; bool capped = false; double keep = 0.0;
      if (vc) {
        const double nuE = (P.crackedNu >= 0.0 ? P.crackedNu : P.nu) / P.E;
        const T f1 = rc::macauley(T(-(c2 * q0[0] + s2 * q0[1] + 2.0 * cs * q0[2]))), f2 = rc::macauley(T(-(s2 * q0[0] + c2 * q0[1] - 2.0 * cs * q0[2])));
        const T o1 = en - nuE * f2, o2 = en2 - nuE * f1;
        const T m1 = (o1 > n.open1) ? o1 : T(n.open1), m2 = (o2 > n.open2) ? o2 : T(n.open2);
        T a1 = T(n.cap1), a2 = T(n.cap2);
        if (fresh) {
          const double* z = n.eps;
          a1 = rc::macauley(T(z[0] * c2 + z[1] * s2 + z[2] * cs - nuE * f2 - D.xtPeak)); a2 = rc::macauley(T(z[0] * s2 + z[1] * c2 - z[2] * cs - nuE * f1 - D.xtPeak));
        }
        using ::fabs;
        const T t0 = fabs(smear);
        const T v1 = t0 - rc::crackShearLimit(P, f1, T(rc::macauley(o1) * D.sth)), v2 = t0 - rc::crackShearLimit(P, f2, T(rc::macauley(o2) * D.sth));
        T cut = 0.0;
        if (v1 > 0.0) cut = rc::crackedShare(P.ht, D.xtPeak, T(m1 - a1)) * v1;
        if (v2 > 0.0) { const T x = rc::crackedShare(P.ht, D.xtPeak, T(m2 - a2)) * v2; if (x > cut) cut = x; }
        capped = cut > 0.0;
        if (capped) { carry = (smear > 0.0) ? T(smear - cut) : T(smear + cut); betaSr = keep = value(carry) / value(smear); }
        const T w = rc::macauley(o1) * D.sth; if (w > wmax) wmax = w;
        if (value(m2 - a2) > D.xtPeak) cracked2 = true;
        o1v = value(m1); o2v = value(m2); k1v = value(a1); k2v = value(a2);
        tau = carry;
      }
      else {
        T open = en;
        if (P.xcrackOn && P.interlockCyclic) {
          if (!cracked2 && en2 >= P.crackStrain) cracked2 = true;
          if (cracked2 && en2 > open) open = en2;
        }
        const T w = rc::macauley(open) * D.sth; if (w > wmax) wmax = w;
        const T den = 0.31 + 24.0 * (P.interlockCyclic ? w : wmax) / (P.aggSize + 16.0);
        T lim = (den > 0.0) ? T(D.vref / den) : T(D.vref);
        if (P.xcrackOn && P.degSlipRef > 0.0) { double kn = 1.0 - P.degKappa * (n.slip / P.degSlipRef); if (kn < P.degMin) kn = P.degMin; if (kn > 1.0) kn = 1.0; lim *= kn; }
        if (P.interlockCyclic) {
          const double Gf = D.g[B.nu];
          G = (P.shearRetMode == 1) ? T(P.shearRetFactor * Gf) : (P.shearRetMode == 2) ? T(Gf * (0.31 / den)) : T(Gf);
          const double slipN = 2.0 * (n.eps[1] - n.eps[0]) * n.nx * n.ny + n.eps[2] * (n.nx * n.nx - n.ny * n.ny);   // made from eps: not stored
          if (fresh) tau = (smear > lim) ? lim : (smear < -lim) ? T(-lim) : smear;
          else { slip += fabs(value(slipNow) - slipN); tau = tau + G * (slipNow - slipN); }
          carry = tau; floor = value(G) * slipNow;
        }
        if (carry > lim) { carry = lim; capped = true; }
        if (carry < -lim) { carry = T(-lim); capped = true; }
        if (P.interlockCyclic) { tau = carry; betaSr = (value(lim) > 1.0e-30) ? value(carry) / value(lim) : 0.0; }
        else betaSr = (fabs(value(smear)) > 1.0e-30) ? value(carry) / value(smear) : 1.0;
      }
      if (!vc || capped) { const T d = carry - smear; for (int i = 0; i < 3; ++i) s[i] += d * me[i]; }
      if constexpr (ladruno_dual::is_dual<T>::value) {
        if (capped && P.betaSrMin != 0.0) for (int i = 0; i < 3; ++i) { T x = (P.betaSrMin * value(me[i])) * floor; ladruno_dual::zero_value(x); s[i] += x; }
      }
      else if (C && (capped || (P.interlockCyclic && !vc))) {
        const double mr[3] = { -cs, cs, c2 - s2 }; double row[3];
        for (int j = 0; j < 3; ++j) row[j] = mr[0] * C[j] + mr[1] * C[3 + j] + mr[2] * C[6 + j];
        const bool cyc = P.interlockCyclic && !vc;
        const double fac = cyc ? 1.0 : 1.0 - (vc ? fmax(keep, P.betaSrMin) : P.betaSrMin), gg = cyc ? (capped ? P.betaSrMin : 1.0) * G : 0.0;
        for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) C[3 * i + j] += me[i] * (gg * me[j] - fac * row[j]);
      }
    }
  }

  if (out) {
    Hist& o = *out;
    for (int i = 0; i < 3; ++i) { o.eps[i] = value(e[i]); o.sig[i] = value(s[i]); o.seff[i] = value(B.rt) * value(B.ST[i]) + value(B.rcf) * value(B.SC[i]); }
    o.xt = value(B.xt); o.xc = value(B.xc); o.e1 = value(B.e1);
    o.xtOld = n.xtOld; o.xcOld = n.xcOld; o.e1Old = n.e1Old;
    o.tsScale = value(tsScale); o.tsEmax = value(tsEmax);
    o.nx = value(cx); o.ny = value(cy); o.wmax = value(wmax); o.tau = value(tau); o.slip = slip; o.betaSr = betaSr;
    o.open1 = o1v; o.open2 = o2v; o.cap1 = k1v; o.cap2 = k2v;
    o.dt = 1.0 - value(B.wt); o.dc = 1.0 - value(B.wc);
    o.nuCr = B.nu; o.cracked = cracked ? 1.0 : 0.0; o.cracked2 = cracked2 ? 1.0 : 0.0;
  }
}

// ------------------------------------------------------------------------------------------------ the law of the block
struct Law {
  typedef ladruno_rc_ps::Data Data;
  typedef ladruno_rc_ps::State State;
  static constexpr bool affine = false;   // the split follows the trial stress, also under -implex

  static bool inRange(const double* x, int n) { for (int i = 0; i < n; ++i) if (!(fabs(x[i]) <= EMAX)) return false; return true; }

  // e: total strain. f: extrapolation factor of -implex, one number for the whole section (unused in implicit mode).
  // C: 0 when no tangent is wanted. d: 0 without an outside driving strain. REFUSED: s is the committed stress, C the elastic
  // matrix, and the state keeps its last accepted trial but cannot be committed.
  static int trial(const Data& D, State& p, const double e[3], double f, double s[3], double* C = 0, Drive* d = 0, Counter* k = 0)
  {
    const bool expl = D.P.implex;
    if (!inRange(e, 3) || (d && !expl && !inRange(d->x, 2))) {
      p.ok = 0.0;
      for (int i = 0; i < 3; ++i) s[i] = p.n.sig[i];
      if (C) initial(D, C);
      return REFUSED;
    }
    Hist* out = expl ? 0 : &p.t;
    double dmg[2];
    if (d && !expl) {
      if (C) driven(D, p.n, e, s, out, C, *d, k); else map<double>(D, p.n, e, d->x, false, f, s, out, 0, d->loc, 0, k);
    }
    else if (C && D.P.tangentMode >= 2) exact(D, p.n, e, expl, f, s, out, C, dmg, k);            // 3 -dualTangent, 2 -numericalTangent
    else map<double>(D, p.n, e, 0, expl, f, s, out, C, 0, dmg, k);
    if (expl) { for (int i = 0; i < 3; ++i) { p.t.eps[i] = e[i]; p.t.sig[i] = s[i]; } p.t.dt = dmg[0]; p.t.dc = dmg[1]; }
    p.ok = 1.0;
    return OK;
  }

  // Under -implex the stress of a commit is that of the implicit law at the last trial strain. err: largest change of a damage.
  // s is always written, also when the commit refuses and when no trial came before it: it is the committed stress.
  static int commit(const Data& D, State& p, double s[3], double* err = 0, Drive* d = 0, Counter* k = 0)
  {
    if (err) *err = 0.0;
    if (!(p.ok > 0.5) || (d && D.P.implex && !inRange(d->x, 2))) { for (int i = 0; i < 3; ++i) s[i] = p.n.sig[i]; return REFUSED; }
    if (D.P.implex) {
      Hist h;
      map<double>(D, p.n, p.t.eps, d ? d->x : 0, false, 1.0, s, &h, 0, d ? d->loc : 0, 0, k);
      if (err) *err = fmax(fabs(h.dt - p.t.dt), fabs(h.dc - p.t.dc));
      h.xtOld = p.n.xt; h.xcOld = p.n.xc; h.e1Old = p.n.e1;
      p.t = h;
    }
    close(D, p.t);
    p.n = p.t;
    for (int i = 0; i < 3; ++i) s[i] = p.n.sig[i];
    return OK;
  }
  static void revert(State& p) { p.t = p.n; p.ok = 1.0; }        // the trial strain is the committed one again
  static void initial(const Data& D, double C[9])
  { for (int i = 0; i < 9; ++i) C[i] = 0.0; C[0] = C[4] = D.c11[0]; C[1] = C[3] = D.c12[0]; C[8] = D.g[0]; }

  // what every trial of the next step needs from the committed state
  static void close(const Data& D, Hist& h)
  {
    const double E = D.P.E, c = 0.5 * (h.seff[0] + h.seff[1]), r = radius(0.5 * (h.seff[0] - h.seff[1]), h.seff[2]);
    h.plt = plasticPart(D.P.ht, h.xt, E); h.plc = plasticPart(D.P.hc, h.xc, E);
    h.bst = fmin(h.plt, h.xt - measT(D, c, r)); h.bsc = fmin(h.plc, h.xc - measC(D, c, r));      // WP-246
  }

  static void exact(const Data& D, const Hist& n, const double e[3], bool expl, double f, double s[3], Hist* out, double C[9], double dmg[2], Counter* k)
  {
    typedef ladruno_dual::Dual<3> T;
    T x[3], y[3];
    for (int i = 0; i < 3; ++i) x[i] = T::variable(e[i], i);
    map<T>(D, n, x, 0, expl, f, y, out, 0, 0, dmg, k);
    for (int i = 0; i < 3; ++i) { s[i] = y[i].v; for (int j = 0; j < 3; ++j) C[3 * i + j] = y[i].d[j]; }
  }
  // three strains and the two outside strains
  static void driven(const Data& D, const Hist& n, const double e[3], double s[3], Hist* out, double C[9], Drive& d, Counter* k)
  {
    typedef ladruno_dual::Dual<5> T;
    T x[3], g[2], y[3], l[2];
    for (int i = 0; i < 3; ++i) x[i] = T::variable(e[i], i);
    for (int i = 0; i < 2; ++i) g[i] = T::variable(d.x[i], 3 + i);
    map<T>(D, n, x, g, false, 1.0, y, out, 0, l, 0, k);
    for (int i = 0; i < 3; ++i) { s[i] = y[i].v; for (int j = 0; j < 3; ++j) C[3 * i + j] = y[i].d[j]; for (int j = 0; j < 2; ++j) d.dsdx[2 * i + j] = y[i].d[3 + j]; }
    for (int i = 0; i < 2; ++i) { d.loc[i] = l[i].v; for (int j = 0; j < 3; ++j) d.dlocde[3 * i + j] = l[i].d[j]; }
  }
};

} // namespace ladruno_rc_ps
#endif
