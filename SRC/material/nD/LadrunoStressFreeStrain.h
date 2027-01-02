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

// WP-1741 (#1741, #1644). The strains across a layer at which the stresses across it are zero, for wrappers of a 3D law:
// solve() for one such strain (PlateFiberMaterial, and the normal strain of PlaneStressMaterial), solve3() for three
// (BeamFiberMaterial, and PlaneStressMaterial where its own loop does not close).
//
// The loops before took Newton steps with the tangent of the 3D law until the stress across was below 1e-8, at most 21
// times, and returned success in any case. Two things go wrong with concrete that has lost its tension strength:
//   - It carries nothing, so the stress is below 1e-8 at ANY strain, the earlier the smaller the numbers of the unit are.
//     The loop took its first evaluation, at the strain across of the trial before (#1741).
//   - With shear across the layer and a secant tangent the steps can be a million times too small. 21 of them, or 400, end
//     far from the answer, and a small step proves nothing (#1644). A slab lost its whole reaction that way.
//
// solve():
//   1. At most nNewton evaluations with the steps of before. Closed if the STEP is small on a rising branch, see closed().
//   2. Else the answer is enclosed between a strain with a negative and one with a positive stress across, and the
//      interval is closed with Chandrupatla's method (Adv. Eng. Softw. 28, 1997).
// Nothing farther than `reach` from the start counts: an exact tangent can throw the strain to 1e17, where round-off makes
// the stress across exactly zero. So start from the last commit, not from the last trial, which may have been a wild one.
//
// A law that softens can have several answers: a crack closes across the layer at one strain, and at another, farther one
// the layer is dead. The search takes the first one that its steps lead to. That is nearly always the nearest, but a step
// can jump over two of them (1 in 5000 states of a law that ends at zero stress, in paths made to provoke it).
//
// Known limits:
//   - A stress across of exactly zero at the start, in part 2 or in solve3() ends the search at once, also where the stress
//     falls with the strain. So does such a zero of part 1 if the side of the last commit has no answer.
//   - Part 1 of solve3() does not ask for a tangent that rises. With an exact tangent it can close where the stress falls
//     along one of the strains. To ask for it there was tried: up to 4 times the evaluations, and more fibers left open.
//   - solve() goes to the side to which the stress across pushes the strain, and from a zero where the stress falls to the
//     side of the last commit. A zero on the other side is not looked for.
//   - A law that refuses in the middle of an interval in part 2b of solve(), and not beyond it, refuses the trial. No law
//     here is known to do that.
//
// Header only. No state: a wrapper keeps the stress that was left open, and warns in commitState().

#ifndef LadrunoStressFreeStrain_h
#define LadrunoStressFreeStrain_h

#include <math.h>
#include <atomic>
#include <OPS_Globals.h>
#include <LadrunoThreads.h>

namespace LadrunoStressFreeStrain {

enum Result { LAW_FAILED = -1, CLOSED = 0, LEFT_OPEN = 1 };

const double tolStep = 1.0e-13;     // next step, and stress across as a part of the elastic tangent
const double tolOpen = 1.0e-09;     // the same where the search ends by the width of its interval. More than that is open

// Is a layer closed? By its next step `c`, and by the stress across `s` as a part of the elastic tangent: the same in every
// unit. For concrete in N-mm that is a stress below 3e-9, where the loops before asked for 1e-8 in any unit: 1e-5 MPa in
// kN-mm, and about round-off in N and m. ASDConcrete3D needs it that small. It counts a stress across of 1e-6 of the
// smallest step of stress in its table as tension, and that moves the next step by a tenth of the strength.
template <class Elastic>
inline bool closed(double s, double c, double most, Elastic elastic)
{
  return fabs(c) <= most && fabs(s) <= (fabs(c) <= tolStep ? tolOpen : tolStep)*fabs(elastic());
}

// The tangent that the two limits and the first steps are measured with. SimplifiedJ2 answers getInitialTangent() with zero
// until it has had a trial, and Parallel3DMaterial keeps that zero for good. Then the current one has to do
template <class Material>
inline auto elasticTangent(Material &law, int i) -> decltype(law.getInitialTangent())
{
  const auto &initial = law.getInitialTangent();
  return initial(i,i) != 0.0 ? initial : law.getTangent();
}

// A layer that is still open in a finished step: the analysis goes on with it, as before, but not in silence. From
// commitState(), since a trial that is left open may still be followed by one that is not. Once for each kind of wrapper in
// a model: OPS_clearAllNDMaterial() (`wipe`) calls forgetWarnings()
enum Wrapper { PLATE_FIBER = 0, PLANE_STRESS = 1, BEAM_FIBER = 2 };

inline std::atomic<bool> &told(int wrapper)
{
  static std::atomic<bool> flags[3];
  return flags[wrapper];
}

inline void forgetWarnings()
{
  for (int i = 0; i < 3; i++)
    told(i) = false;
}

inline void warnLeftOpen(Wrapper wrapper, int tag, double stress, double strain)
{
  static const char *const who[3] = {"PlateFiberMaterial", "PlaneStressMaterial", "BeamFiberMaterial"};
  if (told(wrapper).exchange(true))
    return;
  LadrunoOutputGuard guard;              // commitState() can run on a worker thread
  opserr << "WARNING " << who[wrapper] << " " << tag << ": the stress across the layer is not zero in a finished step. " << stress
         << " is left at a strain across of " << strain << ", and no strain was found at which it is zero. Printed once"
         << " for each model."
         << endln;
}

// For the `law` below. A negative code means that there is no stress to use at this strain, whatever its value:
// Parallel3DMaterial turns LADRUNO_MATERIAL_REFUSED into -1 and keeps the old stress. The one exception is the IMPL-EX error of
// ASDConcrete3D above its limit (EC_IMPLEX_Error_Control). That state is there, and the error counts at the strains across
// that close the layer, not on the way there: `missed` is the answer for the last strain that was asked
const int implexError = -10;

inline bool refuses(int code, bool &missed)
{
  missed = code == implexError;
  return code < 0 && !missed;
}

// Nothing farther than this from the start counts as an answer. A trial that strains the layer itself by more in one step
// comes from a global iteration that diverges, and is thrown away. It gets part 1 of solve() only, no search: that one takes
// up to a hundred evaluations, in every layer. What a trial gets must depend on its strain alone. With a rule that looked at
// the trial before as well, the stress jumped where the rule changed its mind, and Newton went round in circles
const double reach = 1.0;

// ---- one strain across

// law(z, s)      puts the 3D law at the strain z across and gives the stress s across; < 0: it refused
// tangent()      the tangent across in that state. Only part 1 asks for it
// elastic()      the elastic tangent across
// strain         in: the strain to start from; out: the one that the 3D law is left at. Unchanged if the law refused
// stress         out: the stress across in the state that the 3D law is left in
// search         false: part 1 only, see `reach`
// home           the strain across of the last commit, where `strain` is another one
template <class Law, class Tangent, class Elastic>
int solve(Law law, Tangent tangent, Elastic elastic, double &strain, double &stress, bool search = true, double home = NAN)
{
  const double tolInterval = 1.0e-09;   // width of the interval in part 2
  const int nNewton = 7;                // evaluations in part 1
  const int nStress = 20;               // from here on the width of the interval alone decides
  const int nMax = 107;
  const double steep = 1.0e+03;         // a law can be that much stiffer than the elastic one. More is a jump

  const double zStart = strain;
  double z = strain, s = 0.0, d = 0.0, c = 0.0;
  if (law(z, s) < 0)
    return LAW_FAILED;
  int n = 1;
  stress = s;
  if (s == 0.0 || s != s)                // a NaN goes on to the element, as before
    return CLOSED;

  // A step to where the law refuses, or has no number for an answer, was too long. It is not taken, and `bad` remembers
  // the place. Only without an answer on this side of it the trial is refused. `at` is where the 3D law was asked last: not
  // at z after a step that was not taken
  bool refused = false;
  double bad = 0.0, at = z;
  auto step_to = [&](double next, double &sNext) -> bool {
    n++;
    at = next;
    if (law(next, sNext) >= 0 && fabs(sNext) < 1.0e+300)
      return true;
    refused = true;
    bad = next;
    return false;
  };

  double zOld = z, sOld = s;
  double zBest = z, sBest = s;                     // where the least stress across was left
  double za = 0.0, sa = 0.0, zb = 0.0, sb = 0.0;   // ends of the interval: sa < 0, sb > 0, za < zb
  bool hasA = false, hasB = false;

  // ---- 1. the steps of before
  for (;;) {
    d = tangent();
    c = s/d;
    if (d > 0.0 && closed(s, c, 1.0e-12, elastic)) {
      strain = z;                        // not z - c: the stress belongs to z, and a restored model asks for it again
      stress = s;
      return CLOSED;
    }
    if (!(fabs(c) < 1.0) || c == 0.0)    // no tangent across, or none that helps
      c = s/elastic();
    if (fabs(s) < fabs(sBest)) { zBest = z; sBest = s; }
    if (s < 0.0) {
      if (!hasA || z > za) { za = z; sa = s; hasA = true; }
    } else {
      if (!hasB || z < zb) { zb = z; sb = s; hasB = true; }
    }
    if (hasA && hasB && za >= zb) {      // the stress falls with the strain between them: only the newest point stays
      if (s < 0.0) { za = z; sa = s; hasB = false; }
      else         { zb = z; sb = s; hasA = false; }
    }
    const double next = z - c;
    if (n >= nNewton || !(fabs(next - zStart) <= reach))
      break;
    if (hasA && hasB && !(next > za && next < zb))       // out of an interval that holds the answer
      break;
    double sNext = 0.0;
    if (!step_to(next, sNext))
      break;
    zOld = z;
    sOld = s;
    z = next;
    s = sNext;
    if (s == 0.0) {
      d = tangent();
      zBest = z;
      sBest = s;
      if (d < 0.0)                       // the stress falls there: no answer yet, see `turned`
        break;
      strain = z;
      stress = s;
      return CLOSED;
    }
  }

  const double E = fabs(elastic());

  // Without an answer: back to the best point. A crack can open without end while the stress across falls towards zero from
  // one side. Then the nearest point with next to nothing left is good, and the wrapper takes it as closed. Else the trial
  // is refused if the law refused on the way
  auto giveUp = [&]() -> int {
    if ((refused && fabs(sBest) > tolOpen*E) || law(zBest, s) < 0)
      return LAW_FAILED;
    strain = zBest;
    stress = s;
    return fabs(s) <= tolStep*E ? CLOSED : LEFT_OPEN;
  };

  if (!search)
    return giveUp();

  // Part 1 can run onto a zero where the stress falls with the strain, or stop less than a strain of 1e-4 from one by the
  // tangent there. There is an answer on each side of it. At the zero only round-off is left, and its sign would pick one of
  // the two by chance. The one on the side of the last commit is taken. To turn only where the stress is round-off was
  // tried: on random laws it ended at the farther zero twice as often as at the nearer one
  if (home != home)
    home = zStart;
  bool turned = false;
  if (d < 0.0 && fabs(s) <= -1.0e-04*d && z != home) {
    const double back = (home < z) ? -1.0 : 1.0;
    const double next = z - s/d + back*fmax(-2.0*fabs(s)/d, tolInterval);
    double sNext = 0.0;
    if (step_to(next, sNext) && back*sNext < 0.0) {
      turned = true;
      zOld = z;
      sOld = s;
      z = next;
      s = sNext;
    }
  }

  // ---- 2a. no interval yet: from the newest point on towards the answer, each step twice the last one
  const double slope = (z != zOld) ? (s - sOld)/(z - zOld) : 0.0;
  const bool enclosed = hasA && hasB && !turned;
  if (!enclosed) {
    const double way = (s < 0.0) ? 1.0 : -1.0;
    if (s < 0.0) { za = z; sa = s; }     // the newest point, also where an older end lies farther on
    else         { zb = z; sb = s; }
    double step = fmax((turned ? 0.25 : 0.0)*fabs(z - home), fmax(2.0*fabs(z - zOld), tolInterval));
    if (slope > 0.0)
      step = fmax(step, fabs(s/slope));
    if (d > 0.0)
      step = fmax(step, fabs(c));
    step = fmin(step, 1.0e-02);
    for (;;) {
      double left = way*(zStart - z) + reach;            // to the end of the reach
      if (refused && way*(bad - z) > 0.0)
        left = fmin(left, 0.5*way*(bad - z));            // half way to where the law refused
      if (!(left > (refused ? 1.0e-07 : 0.0)) || n >= nMax)
        return giveUp();
      step = fmin(step, left);
      double sNext = 0.0;
      if (!step_to(z + way*step, sNext))
        continue;
      z += way*step;
      s = sNext;
      if (s == 0.0) {
        strain = z;
        stress = s;
        return CLOSED;
      }
      if ((s < 0.0) != (way > 0.0))
        break;
      if (fabs(s) < fabs(sBest) && fabs(sBest) > tolOpen*E) { zBest = z; sBest = s; }
      if (s < 0.0) { za = z; sa = s; }
      else         { zb = z; sb = s; }
      step *= 2.0;
    }
    if (s < 0.0) { za = z; sa = s; }
    else         { zb = z; sb = s; }
  }

  // ---- 2b. close the interval. p is its newest end, q the other one, r the point before
  double p = za, sp = sa, q = zb, sq = sb;
  if (z == zb) { p = zb; sp = sb; q = za; sq = sa; }
  bool atEnd = (z == p && z == at);      // the 3D law holds the state of an end; not so if part 1 came back to a worse
                                         // point, or if the last step was not taken
  double x = 0.5;                        // place of the next point, from p (0) to q (1)
  if (enclosed && slope > 0.0) {         // the first one: where the slope of the last two points puts it
    const double guess = (z - s/slope - p)/(q - p);
    if (guess > 0.0 && guess < 1.0)
      x = guess;
  }
  for (;;) {
    const double w = fabs(q - p);
    if (w <= tolInterval && atEnd && (fabs(s) <= tolStep*E || w <= tolStep
                                      || (n > nStress && (fabs(s) <= tolOpen*E || fabs(sp) + fabs(sq) > steep*E*w))))
      break;
    if (n >= nMax)
      break;
    const double least = fmin(0.5*((n > nStress || w > tolInterval) ? tolInterval : tolStep)/w, 0.5);
    x = fmin(fmax(x, least), 1.0 - least);
    const double next = p + x*(q - p);
    if (next == p || next == q)          // neighbours in double precision
      break;
    z = next;
    if (law(z, s) < 0)
      return LAW_FAILED;
    n++;
    if (!(fabs(s) < 1.0e+300))
      return LAW_FAILED;
    if (s == 0.0) {
      strain = z;
      stress = s;
      return CLOSED;
    }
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
  if (!atEnd || (fabs(s) > tolStep*E && fabs(sq) < fabs(sp))) {  // to the end with less stress across
    z = fabs(sq) < fabs(sp) ? q : p;
    if (law(z, s) < 0)
      return LAW_FAILED;
  }
  strain = z;
  stress = s;
  return fabs(s) <= tolOpen*E ? CLOSED : LEFT_OPEN;              // open: the stress jumps over zero
}

// ---- three strains across

inline double norm3(const double v[3]) { return sqrt(v[0]*v[0] + v[1]*v[1] + v[2]*v[2]); }

// x = A^-1 b. false: singular
inline bool linear3(const double A[3][3], const double b[3], double x[3])
{
  double c[3][3], det = 0.0;
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++) {
      const int i1 = (i + 1)%3, i2 = (i + 2)%3, j1 = (j + 1)%3, j2 = (j + 2)%3;
      c[j][i] = A[i1][j1]*A[i2][j2] - A[i1][j2]*A[i2][j1];
    }
  for (int j = 0; j < 3; j++)
    det += A[0][j]*c[j][0];
  for (int i = 0; i < 3; i++)
    x[i] = (c[i][0]*b[0] + c[i][1]*b[1] + c[i][2]*b[2])/det;
  return fabs(x[0]) + fabs(x[1]) + fabs(x[2]) < 1.0e+300;      // false for a NaN as well
}

// Does the stress rise along every strain? The symmetric part is positive definite, and not by round-off alone
inline bool rising3(const double A[3][3], double E)
{
  const double a = A[0][0]/E, b = A[1][1]/E, c = A[2][2]/E, least = 1.0e-09;
  const double d = 0.5*(A[0][1] + A[1][0])/E, e = 0.5*(A[1][2] + A[2][1])/E, f = 0.5*(A[0][2] + A[2][0])/E;
  const double I1 = a + b + c, I2 = (a*b - d*d) + (b*c - e*e) + (a*c - f*f);      // det/I2 is at most the least eigenvalue
  return a > least && a*b - d*d > least*(a + b) && I2 > least*I1
         && a*(b*c - e*e) - d*(d*c - e*f) + f*(d*e - b*f) > least*I2;
}

// law(z, s)      as in solve(), with three strains and three stresses
// tangent(D)     D[i][j] = d s[i]/d z[j] in that state
// elastic(D)     the same for the elastic tangent
// most           the longest step to take. Not too long for a strain in the layer of that size
// strain, stress as in solve(); stress is the norm of the three. `reach` ends a step as well
//
//   1. At most nPlain steps of before.
//   2. Where the stress rose with every strain all the way, they go on, but extrapolated (Aitken): with shear and a secant
//      tangent they close too slowly. Not sooner: an extrapolated step can jump over the nearest answer into a dead layer.
//      Else again from the start, with a tangent that is made to rise by a part of the elastic one: with an exact tangent
//      that falls the steps of 1 can leave for strains of 1e6. A step at which the stress turns round is shortened.
//   Without an answer the best point is kept.
template <class Law, class Tangent, class Elastic>
int solve3(Law law, Tangent tangent, Elastic elastic, double most, double strain[3], double &stress)
{
  const int nPlain = 20, nMax = 200;
  double z[3] = {strain[0], strain[1], strain[2]}, s[3], c[3], D[3][3], De[3][3];
  if (law(z, s) < 0)
    return LAW_FAILED;
  double N = norm3(s);
  stress = N;
  if (N == 0.0 || N != N)                // a NaN goes on to the element, as before
    return CLOSED;
  elastic(De);
  const double E = fabs(De[0][0]);
  auto elastic11 = [&]() -> double { return E; };
  auto keep = [&](int result) -> int {
    for (int i = 0; i < 3; i++)
      strain[i] = z[i];
    stress = N;
    return result;
  };
  bool refused = false;
  auto step_to = [&](const double next[3], double sNext[3]) -> bool {
    const double from[3] = {next[0] - strain[0], next[1] - strain[1], next[2] - strain[2]};
    if (!(norm3(from) <= reach))
      return false;
    if (law(next, sNext) >= 0 && norm3(sNext) < 1.0e+300)
      return true;
    refused = true;
    return false;
  };

  // ---- 1. the steps of before
  double next[3], sNext[3], cOld[3] = {0.0, 0.0, 0.0}, zOld[3] = {0.0, 0.0, 0.0};
  int plain = 0;                         // steps so far with the tangent as it is
  bool rises = true;
  for (; plain < nPlain; plain++) {
    tangent(D);
    if (!linear3(D, s, c))
      break;
    const double C = norm3(c);
    if (closed(N, C, tolOpen, elastic11))
      return keep(CLOSED);
    if (C > most)
      break;
    rises = rises && rising3(D, E);
    for (int i = 0; i < 3; i++)
      next[i] = z[i] - c[i];
    if (!step_to(next, sNext))
      break;
    for (int i = 0; i < 3; i++) { zOld[i] = z[i]; cOld[i] = c[i]; z[i] = next[i]; s[i] = sNext[i]; }
    N = norm3(s);
    if (N == 0.0)
      return keep(CLOSED);
  }

  // ---- 2. on from there, or from the start again
  if (!rises || plain < nPlain) {
    for (int i = 0; i < 3; i++)
      z[i] = strain[i];
    if (law(z, s) < 0)
      return LAW_FAILED;
    N = norm3(s);
    plain = 0;
  }
  double zBest[3] = {z[0], z[1], z[2]}, best = N, grow = 1.0;
  for (int n = 0; n < nMax; n++) {
    tangent(D);
    double shift = 0.0, B[3][3];
    for (;;) {
      for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
          B[i][j] = D[i][j] + shift*De[i][j];
      if ((rising3(B, E) && linear3(B, s, c)) || shift > 1.0e+03)
        break;
      shift = (shift == 0.0) ? 1.0e-03 : 4.0*shift;
    }
    if (shift > 1.0e+03)                 // a tangent that is not a number
      break;
    const double C = norm3(c);
    if (shift == 0.0 && (closed(N, C, tolOpen, elastic11) || (n >= nPlain && C <= tolOpen && N <= tolOpen*E)))
      return keep(CLOSED);
    plain = (shift == 0.0) ? plain + 1 : 0;
    double step[3] = {c[0], c[1], c[2]};
    if (plain > nPlain) {
      double dd = 0.0, dc = 0.0;
      for (int i = 0; i < 3; i++) {
        const double d = c[i] - cOld[i];
        dd += d*d;
        dc += d*c[i];
      }
      if (dd > 0.0)
        for (int i = 0; i < 3; i++)
          step[i] = c[i] + dc/dd*((z[i] - c[i]) - (zOld[i] - cOld[i]));
    }
    if (shift > 0.0)                     // as in 2a of solve(): each step twice the last one until the stress turns round
      for (int i = 0; i < 3; i++)
        step[i] *= grow;
    const double length = norm3(step);
    double part = (length > most) ? most/length : 1.0;
    if (part < 1.0)
      plain = 0;
    const double along = step[0]*s[0] + step[1]*s[1] + step[2]*s[2];
    bool there = false, whole = true, ahead = false;
    for (int k = 0; k < 12; k++) {       // shorter, if the law refuses or the stress along the step turns round
      for (int i = 0; i < 3; i++)
        next[i] = z[i] - part*step[i];
      n += (k > 0);
      there = step_to(next, sNext);
      const double turned = there ? step[0]*sNext[0] + step[1]*sNext[1] + step[2]*sNext[2] : 0.0;
      ahead = turned > 0.0;
      if (there && !(along > 0.0 && turned < -0.5*along))
        break;
      whole = false;
      part *= there ? fmin(fmax(along/(along - turned), 0.1), 0.5) : 0.25;
      plain = 0;
    }
    if (!there)
      break;
    for (int i = 0; i < 3; i++) { zOld[i] = z[i]; cOld[i] = c[i]; z[i] = next[i]; s[i] = sNext[i]; }
    grow = (shift > 0.0 && whole && ahead && norm3(s) < N) ? 2.0*grow : 1.0;
    N = norm3(s);
    if (N == 0.0)
      return keep(CLOSED);
    if (N < best) {
      best = N;
      for (int i = 0; i < 3; i++)
        zBest[i] = z[i];
    }
  }
  if ((refused && best > tolOpen*E) || law(zBest, s) < 0)      // as in giveUp() of solve()
    return LAW_FAILED;
  for (int i = 0; i < 3; i++)
    z[i] = zBest[i];
  N = norm3(s);
  return keep(N <= tolStep*E ? CLOSED : LEFT_OPEN);
}

} // namespace LadrunoStressFreeStrain

#endif
