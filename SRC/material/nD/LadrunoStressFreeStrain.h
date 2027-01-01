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

// WP-1741 (#1741, #1644). The strain across a layer at which the stress across it is zero, for wrappers of a
// 3D law with ONE such strain (PlateFiberMaterial).
//
// The loops before took Newton steps with the tangent of the 3D law until the stress across was below 1e-8, at most 21
// times, and returned success in any case. Two things go wrong with concrete that has lost its tension strength:
//   - It carries nothing, so the stress is below 1e-8 at ANY strain, the earlier the smaller the numbers of the unit are.
//     The loop took its first evaluation, at the strain across of the trial before (#1741).
//   - With shear across the layer and a secant tangent the steps can be a million times too small. 21 of them, or 400, end
//     far from the answer, and a small step proves nothing (#1644). A slab lost its whole reaction that way.
//
// Here:
//   1. At most nNewton evaluations with the steps of before. Closed if the STEP is small on a rising branch, see closed().
//   2. Else the answer is enclosed between a strain with a negative and one with a positive stress across, and the
//      interval is closed with Chandrupatla's method (Adv. Eng. Softw. 28, 1997).
// Nothing farther than `reach` from the start counts: an exact tangent can throw the strain to 1e17, where round-off makes
// the stress across exactly zero. So start from the last commit, not from the last trial, which may have been a wild one.
//
// Header only, no state but the flag of the warning, safe in threads.

#ifndef LadrunoStressFreeStrain_h
#define LadrunoStressFreeStrain_h

#include <math.h>
#include <atomic>
#include <OPS_Globals.h>

namespace LadrunoStressFreeStrain {

enum Result { LAW_FAILED = -1, CLOSED = 0, LEFT_OPEN = 1 };

// Is a layer closed? By its next step `c`, and by the stress across `s` as a part of the elastic tangent: the same in every
// unit. For concrete in N-mm that is a stress below 3e-9, where the loops before asked for 1e-8 in any unit: 1e-5 MPa in
// kN-mm, and less than round-off in N and m. ASDConcrete3D needs it that small. A stress across of 1e-6 of its strength
// counts as tension there, and that moves the next step by a tenth of the strength.
const double tolStep = 1.0e-13;
template <class Elastic>
inline bool closed(double s, double c, double most, Elastic elastic)
{
  return fabs(c) <= tolStep || (fabs(c) <= most && fabs(s) <= tolStep*fabs(elastic()));
}

// The step goes on with a layer that is still open, as before, but not in silence
inline void warnLeftOpen(const char *who, int tag, double stress)
{
  static std::atomic<bool> told(false);
  if (!told.exchange(true))
    opserr << "WARNING " << who << " " << tag << ": no strain across was found at which the stress across is zero; "
           << stress << " is left, and the step goes on with it. Printed once." << endln;
}

// law(z, s)      puts the 3D law at the strain z across and gives the stress s across; < 0: it refused
// tangent()      the tangent across in that state. Only part 1 asks for it
// elastic()      the elastic tangent across
// strain         in: the strain to start from; out: the one to keep. Unchanged if the law refused
// stress         out: the stress across in the state that the 3D law is left in
template <class Law, class Tangent, class Elastic>
int solve(Law law, Tangent tangent, Elastic elastic, double &strain, double &stress)
{
  const double tolInterval = 1.0e-09;   // width of the interval in part 2
  const int nNewton = 7;                // evaluations in part 1
  const int nStress = 20;               // from here on the width of the interval alone decides
  const int nMax = 107;
  const double reach = 1.0;             // how far from the start an answer may be

  const double zStart = strain;
  double z = strain, s = 0.0, d = 0.0, c = 0.0;
  double zOld = z, sOld = 0.0;
  double za = 0.0, sa = 0.0, zb = 0.0, sb = 0.0;   // ends of the interval: sa < 0, sb > 0, za < zb
  bool hasA = false, hasB = false;
  int n = 0;

  // ---- 1. the steps of before
  for (;;) {
    if (law(z, s) < 0)
      return LAW_FAILED;
    n++;
    stress = s;
    if (s == 0.0 || s != s) {            // a NaN goes on to the element, as before
      strain = z;
      return CLOSED;
    }
    d = tangent();
    c = s/d;
    if (!(fabs(c) < 1.0))                // no tangent across, or none that helps
      c = s/elastic();
    if (d > 0.0 && closed(s, c, 1.0e-12, elastic)) {
      strain = z;                        // not z - c: the stress belongs to z, and a restored model asks for it again
      return CLOSED;
    }
    if (s < 0.0) {
      if (!hasA || z > za) { za = z; sa = s; hasA = true; }
    } else {
      if (!hasB || z < zb) { zb = z; sb = s; hasB = true; }
    }
    if (hasA && hasB && za >= zb) {      // the stress falls with the strain between them: only the newest point stays
      if (s < 0.0) { za = z; sa = s; hasB = false; }
      else         { zb = z; sb = s; hasA = false; }
    }
    if (n >= nNewton || !(fabs(z - c - zStart) <= reach))
      break;
    zOld = z;
    sOld = s;
    z -= c;
  }

  // without an answer: back to the last point of part 1, where the loops before would have gone on from
  const double zBack = z;
  auto giveUp = [&]() -> int {
    if (law(zBack, s) < 0)
      return LAW_FAILED;
    stress = s;
    strain = zBack;
    return LEFT_OPEN;
  };

  const double tolStress = tolStep*fabs(elastic());

  // ---- 2a. no interval yet: on towards the answer, each step twice the last one
  const double slope = (z != zOld) ? (s - sOld)/(z - zOld) : 0.0;
  const bool enclosed = hasA && hasB;
  double step = fmax(2.0*fabs(z - zOld), tolInterval);
  if (slope > 0.0)
    step = fmax(step, fabs(s/slope));
  if (d > 0.0)
    step = fmax(step, fabs(c));
  step = fmin(step, 1.0e-02);
  while (!hasA || !hasB) {
    const double next = z - copysign(step, s);
    if (fabs(next - zStart) > reach || n >= nMax)
      return giveUp();
    z = next;
    if (law(z, s) < 0)
      return LAW_FAILED;
    n++;
    if (s != s)
      return giveUp();
    if (s == 0.0) {
      stress = s;
      strain = z;
      return CLOSED;
    }
    if (s < 0.0) { za = z; sa = s; hasA = true; }
    else         { zb = z; sb = s; hasB = true; }
    step *= 2.0;
  }

  // ---- 2b. close the interval. p is its newest end, q the other one, r the point before
  double p = za, sp = sa, q = zb, sq = sb;
  if (z == zb) { p = zb; sp = sb; q = za; sq = sa; }
  bool atEnd = (z == p);                 // the 3D law holds the state of an end; not so if part 1 came back to a worse point
  double x = 0.5;                        // place of the next point, from p (0) to q (1)
  if (enclosed && slope > 0.0) {         // the first one: where the slope of the last two points puts it
    const double guess = (z - s/slope - p)/(q - p);
    if (guess > 0.0 && guess < 1.0)
      x = guess;
  }
  for (;;) {
    const double w = fabs(q - p);
    if (w <= tolInterval && atEnd && (fabs(s) <= tolStress || n > nStress || w <= tolStep))
      break;
    if (n >= nMax) {
      stress = s;
      strain = z;
      return LEFT_OPEN;
    }
    const double least = fmin(0.5*((n > nStress || w > tolInterval) ? tolInterval : tolStep)/w, 0.5);
    x = fmin(fmax(x, least), 1.0 - least);
    const double next = p + x*(q - p);
    if (next == p || next == q) {        // neighbours in double precision
      if (!atEnd) {
        z = p;
        if (law(z, s) < 0)
          return LAW_FAILED;
      }
      break;
    }
    z = next;
    if (law(z, s) < 0)
      return LAW_FAILED;
    n++;
    if (s != s)
      return giveUp();
    if (s == 0.0)
      break;
    double r, sr;
    if ((s < 0.0) == (sp < 0.0)) { r = p; sr = sp; }
    else                         { r = q; sr = sq; q = p; sq = sp; }
    p = z;
    sp = s;
    atEnd = true;
    const double xi = (p - q)/(r - q), phi = (sp - sq)/(sr - sq);
    if (phi*phi < xi && (1.0 - phi)*(1.0 - phi) < 1.0 - xi)      // an inverse parabola through p, q, r is safe
      x = sp/(sq - sp)*sr/(sq - sr) + (r - p)/(q - p)*sp/(sr - sp)*sq/(sr - sq);
    else
      x = 0.5;
  }
  stress = s;
  strain = z;
  return CLOSED;
}

} // namespace LadrunoStressFreeStrain

#endif
