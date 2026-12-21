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

// Ladruno WP-217: the IMPL-EX extrapolation clock shared by LadrunoCohesiveHinge,
// LadrunoCohesiveHingeBiaxial, ModIMKPeakOriented and Bilin.
//
// IMPL-EX (Oliver et al. 2008; Prazeres et al. 2016 Eq. 17) extrapolates the
// damage driver with the step ratio f = dt_{n+1}/dt_n. The four materials used
// to read dt_{n+1} = ops_Dt on every trial. In a static analysis ops_Dt is the
// load-factor increment (Domain::update), and under DisplacementControl or
// arc-length that increment is part of the solution: it moves with every Newton
// iterate, so the "explicit" step was not explicit (frame-ladruno-validation
// 00a, B3: errors 2.28e-2, 1.53e-2, 1.53e-2, 2.87e-3 Mc for N = 40..320).
//
//   STEP   (default) pseudo-time advances by one per committed step: f = 1.
//          Iterate-independent under every integrator. Exact for uniform
//          steps of the control variable (DisplacementControl with a constant
//          dU, LoadControl with a constant dlambda, Newmark with a constant dt).
//   PSEUDO f = dt_{n+1}/dt_n from ops_Dt, the pre-WP-217 rule, but dt_{n+1}
//          is LATCHED at the first trial of the step, so the step stays
//          explicit. For LoadControl / transient runs with variable steps
//          (cut-backs, VariableTransient). Under DisplacementControl the latch
//          is the predictor's dlambda: explicit, but not a meaningful clock.
//
// f is capped at `cap` (PSEUDO; STEP is 1): per instance, 2 by default (the
// pre-WP-217 guard), which the four users above keep.
//
// Ladruno (WP-291): LadrunoHS -implexClock pseudo constructs its clock with
// NO_CAP and uses the true ratio dt/dt_n (Oliver et al. 2008): a restore after
// a 1/10 or 1/100 cut-back needs f = 10 or 100 (owner decision 2026-12-11; with
// the cap the restore after a 1/10 cut was 3.2 % of q_max off for about ten
// steps). The cap is a property of the user class, not state: it is not on the
// wire, so a user that rebuilds its clock in recvSelf passes its cap again.

#ifndef LadrunoImplexClock_h
#define LadrunoImplexClock_h

#include <string.h>
#include <limits>

extern double ops_Dt;

class LadrunoImplexClock
{
 public:
  enum Mode { STEP = 0, PSEUDO = 1 };

  // Ladruno (WP-291): no cap on f (LadrunoHS).
  static constexpr double NO_CAP = std::numeric_limits<double>::infinity();

  explicit LadrunoImplexClock(double fCap = 2.0) : mode(STEP), latched(false), dtStep(0.0), cap(fCap) {}

  // Parser helper: "step" or "pseudo". Returns false on anything else.
  static bool parse(const char* s, int& m)
  {
    if (s == 0) return false;
    if (strcmp(s, "step") == 0)   { m = STEP;   return true; }
    if (strcmp(s, "pseudo") == 0) { m = PSEUDO; return true; }
    return false;
  }

  // Extrapolation factor for the open step. dtCommit is the dt the material
  // recorded at its last commit (commitDt()). Frozen for the whole step.
  double factor(double dtCommit)
  {
    if (mode == STEP) return 1.0;
    if (!latched) { dtStep = ops_Dt; latched = true; }
    double f = 1.0;
    if (dtStep > 0.0 && dtCommit > 0.0) {
      f = dtStep / dtCommit;
      if (f > cap) f = cap;   // Ladruno (WP-291): per instance; 2.0 by default, the old literal
    }
    return f;
  }

  // True when the PSEUDO rule has no ratio to form (first step, a hold, or a
  // non-positive dt). The hinges use it to keep their first-step f = 0.
  bool noRatio(double dtCommit)
  {
    if (mode == STEP) return false;
    if (!latched) { dtStep = ops_Dt; latched = true; }
    return !(dtStep > 0.0 && dtCommit > 0.0);
  }

  // dt to record at commit, and close the step.
  double commitDt(void)
  {
    double dt = latched ? dtStep : ops_Dt;
    latched = false;
    return dt;
  }

  // A reverted step is retried with a new dt: re-latch on its first trial.
  void reopen(void) { latched = false; }

  // Serialization: packs the mode beside the implex flag in one double slot.
  // An old file (slot 0 or 1) reads back as STEP.
  static double pack(bool implex, int m)     { return (implex ? 1.0 : 0.0) + (m == PSEUDO ? 2.0 : 0.0); }
  static bool   unpackImplex(double v)       { return (((int)v) & 1) != 0; }
  static int    unpackMode(double v)         { return (((int)v) & 2) ? PSEUDO : STEP; }

  int    mode;
  bool   latched;
  double dtStep;
  double cap;      // Ladruno (WP-291): f <= cap; 2 by default, NO_CAP for LadrunoHS
};

// Ladruno (WP-260r): the clock as an OPT-IN of a material that already carries its own
// dtime_n / dtime_n_commit pair and must stay byte-identical without the flag
// (ASDConcrete3D, ASDConcrete1D, ASDSteel1D: -implexClock step|pseudo).
//
//   OFF     no flag: the material keeps its own live ratio and never calls ratio().
//   STEP    f = 1.
//   PSEUDO  f = dt/dt_n: dt is ops_Dt latched at the first trial of the step, dt_n is the
//           material's dtime_n_commit. No cap: these materials never had one, and the restore
//           after a 1/10 cut-back needs f = 10. So wherever ops_Dt is fixed inside a step
//           (LoadControl, transient) and positive, PSEUDO is the OFF rule bit for bit.
//           A trial with ops_Dt == 0 gives f = 0, as the OFF rule, and does not latch:
//           Domain::revertToLastCommit updates with dT = 0 before the retried step (quirk
//           WP-291-implex-clock-latches-the-revert-update). A ratio that is not positive
//           (a falling load factor) or has no dt_n gives f = 1.
//
// `userDt`: the material's dTime / dTimeCommit parameters were set. They replace ops_Dt in
// the material, so PSEUDO forms its ratio from them; STEP does not read them.
class LadrunoImplexClockOption
{
 public:
  enum Mode { OFF = 0, STEP = 1, PSEUDO = 2 };

  LadrunoImplexClockOption() : mode(OFF), last(1.0), clock(LadrunoImplexClock::NO_CAP) {}

  // Parser helper: "step" or "pseudo". Returns false on anything else.
  static bool parse(const char* s, int& m)
  {
    int k = LadrunoImplexClock::STEP;
    if (!LadrunoImplexClock::parse(s, k)) return false;
    m = (k == LadrunoImplexClock::PSEUDO) ? PSEUDO : STEP;
    return true;
  }

  void setMode(int m)
  {
    mode = m;
    last = 1.0;
    clock = LadrunoImplexClock(LadrunoImplexClock::NO_CAP);
    clock.mode = (m == PSEUDO) ? LadrunoImplexClock::PSEUDO : LadrunoImplexClock::STEP;
  }

  bool on(void) const { return mode != OFF; }

  // The extrapolation ratio of the open step, before any -implexAlpha.
  double ratio(double dt, double dtCommit, bool userDt)
  {
    if (mode != PSEUDO)
      last = 1.0;
    else if (!clock.latched && (userDt ? dt : ops_Dt) == 0.0)
      last = (dtCommit > 0.0) ? 0.0 : 1.0;
    else if (userDt)
      last = (dt > 0.0 && dtCommit > 0.0) ? dt / dtCommit : 1.0;
    else
      last = clock.factor(dtCommit);
    return last;
  }

  // Commit, revertToLastCommit, revertToStart: the next trial opens a new step.
  void reopen(void) { clock.reopen(); }

  // Wire: the mode rides in the slot of the implex flag. OFF packs to the old 0 / 1, so a run
  // without the flag sends the same bytes and an old database reads back as OFF. The latch is
  // not sent: it is closed at every commit.
  static int  pack(bool implex, int m) { return (implex ? 1 : 0) + 2 * m; }
  static bool unpackImplex(int v)      { return (v & 1) != 0; }
  static int  unpackMode(int v)
  {
    const int m = v >> 1;
    return (m == STEP || m == PSEUDO) ? m : OFF;
  }

  int    mode;
  double last;     // the ratio of the last IMPL-EX trial (response "implexClock")
 private:
  LadrunoImplexClock clock;
};

#endif
