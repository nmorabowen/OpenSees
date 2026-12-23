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

// Authors: Nicolas Mora Bowen, Guppi (Ladruño)
// Created: 11/2026  (WP-264)
//
// LadrunoRebarBucklingKernel — (WP-264) the closed-form Gomes-Appleton buckled-average factor of LadrunoRebarBuckling
// (-model ga), extracted from LadrunoRebarBuckling::gaFactor so it is written ONCE for any scalar:
//
//   * T = double                 the production stress (LadrunoRebarBuckling::gaFactor), which performs exactly the
//                                operations of the former in-class code (bit-identity gate:
//                                tests/ladruno_rebarbuckling_dual_check.cpp);
//   * T = ladruno_dual::Dual<1>  the strain seeded => dfactor/deps for the consistent tangent, exact. It replaces the
//                                central FD (h = 1e-8) the tangent used before WP-264.
//
// Ported from ReinforcingSteel::Buckled_stress_Gomes(ess, fss): the upstream stress function hardcodes its own
// beta = 1, gama = 0.1, Dft = 0.25, so only lsr, the reduction r and the anchor drive it.
//   fs_buck = sqrt(32 / (e_cross - eps)) / (3 pi lsr)
//   beta    = 1 - gama (Dft - |fs_buck - 1|) / Dft   if |fs_buck - 1| <= Dft, else 1
//   factor  = min(fs_buck, 1) beta (1 - r) + r
// Kinks (fs_buck = 1, |fs_buck - 1| = Dft, the 1e-300 denominator floor): a Dual takes the active branch (one-sided),
// where the FD it replaces straddled them.
//
// WP-1423 adds the two closed-form cyclic interpolations (both laws, ADR 14 section 10), also written once for any scalar:
//   straightenRatioT   rho(eps) = sigma/sigma_bare while a buckled bar is pulled straight again;
//   carryWeightT       the weight w(eps) that leaves the ratio reached at a re-compression for the law at the deepest bow.
// Both are quotients of B(x) = 1 - 3x^2 + 2x^3, written (1-x)^2 (1+2x) so that B stays >= 0 and exact near x = 1.
//
// Plain C++17 + <math.h>, no OpenSees dependency.

#ifndef LadrunoRebarBucklingKernel_h
#define LadrunoRebarBucklingKernel_h

#include <math.h>
#include <LadrunoDual.h>

namespace ladruno_rebar_buckling {

template <class T>
inline T gaFactorT(const T& eps, double e_cross, double lsr, double gaReduction)
{
  const double C = 9.42477796076938;               // 3*pi (upstream constant)
  T denom = e_cross - eps;                          // > 0 in the buckled region
  if (denom < 1.0e-300) denom = T(1.0e-300);
  const T fs_buck = sqrt(32.0 / denom) / (C * lsr);
  T betaLoc = T(1.0);
  const double gamaLoc = 0.1, Dft = 0.25;
  const T stress_diff = fabs(fs_buck - 1.0);
  if (stress_diff <= Dft) betaLoc = 1.0 - gamaLoc * (Dft - stress_diff) / Dft;
  const T m = (fs_buck < 1.0) ? fs_buck : T(1.0);
  return m * betaLoc * (1.0 - gaReduction) + gaReduction;
}

// dfactor/deps at eps by one Dual<1> pass (value: the double factor, bit for bit)
inline double gaFactorDeriv(double eps, double e_cross, double lsr, double gaReduction, double* factor = nullptr)
{
  const ladruno_dual::Dual<1> f = gaFactorT(ladruno_dual::Dual<1>::variable(eps, 0), e_cross, lsr, gaReduction);
  if (factor) *factor = f.v;
  return f.d[0];
}

// ---------------------------------------------------------------------------------------------------------------------
// WP-1423: cyclic interpolations. The strain eps is the only seeded argument; the others are committed latches.
// ---------------------------------------------------------------------------------------------------------------------

// B(x) = 1 - 3x^2 + 2x^3: 1 at x <= 0, 0 at x >= 1, zero slope at both ends
template <class T>
inline T bowDecayT(const T& x)
{
  if (x <= 0.0) return T(1.0);
  if (x >= 1.0) return T(0.0);
  const T u = 1.0 - x;
  return u * u * (1.0 + 2.0 * x);
}

// rho(eps) = 1 - (1 - r_rev) B(x(eps)) / B(x(e_rev)),  x(e) = (e - e_start)/(e_cross - e_start):
// r_rev at the reversal strain e_rev, 1 at e_cross. Needs e_start < e_cross and e_rev < e_cross.
template <class T>
inline T straightenRatioT(const T& eps, double e_rev, double r_rev, double e_start, double e_cross)
{
  const double span = e_cross - e_start;
  const double B0 = bowDecayT((e_rev - e_start) / span);
  if (B0 <= 0.0) return T(1.0);                     // reversed at e_cross itself: nothing left to straighten
  const T Bx = bowDecayT((eps - e_start) / span);
  return 1.0 - (1.0 - r_rev) * (Bx / B0);
}

// w(eps) = B(y(eps)) / B(y(e_reentry)),  y(e) = (e_cross - e)/(e_cross - e_bow): 1 at the re-entry, 0 at e_bow
template <class T>
inline T carryWeightT(const T& eps, double e_reentry, double e_bow, double e_cross)
{
  const double span = e_cross - e_bow;
  const double B0 = bowDecayT((e_cross - e_reentry) / span);
  if (B0 <= 0.0) return T(0.0);                     // re-entered at the deepest bow itself: nothing to carry
  const T By = bowDecayT((e_cross - eps) / span);
  return By / B0;
}

// d/deps of the two, by one Dual<1> pass each (value: the double result, bit for bit)
inline double straightenRatioDeriv(double eps, double e_rev, double r_rev, double e_start, double e_cross, double* ratio)
{
  const ladruno_dual::Dual<1> r =
    straightenRatioT(ladruno_dual::Dual<1>::variable(eps, 0), e_rev, r_rev, e_start, e_cross);
  *ratio = r.v;
  return r.d[0];
}
inline double carryWeightDeriv(double eps, double e_reentry, double e_bow, double e_cross, double* weight)
{
  const ladruno_dual::Dual<1> w = carryWeightT(ladruno_dual::Dual<1>::variable(eps, 0), e_reentry, e_bow, e_cross);
  *weight = w.v;
  return w.d[0];
}

} // namespace ladruno_rebar_buckling

#endif
