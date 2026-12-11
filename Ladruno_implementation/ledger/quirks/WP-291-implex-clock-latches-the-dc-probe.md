---
wp: WP-291
title: "Under DisplacementControl an IMPL-EX step clock latched from ops_Dt takes the 1.0 of the integrator's unit-load probe on the first step, so the second step gets the predictor's increment over 1.0"
date: 2026-12-11
status: "open (documented: keep -implexClock step under DisplacementControl or arc-length; no fix in WP-291)"
---
### `-implexClock pseudo` under DisplacementControl: the second step's ratio is the predictor's load-factor increment over 1.0
- **Bites:** a material whose IMPL-EX extrapolation factor is latched from `ops_Dt` at the first
  trial of a step (LadrunoHS / LadrunoHSSmall `-implexClock pseudo`, no cap; by the same code the WP-217
  users with `-implexDt pseudo`, capped at 2, not measured), run under DisplacementControl, and by the same code under the
  other integrators that find their reference load with a unit-load probe (ArcLength, ArcLength1,
  LadrunoArcLength, MinUnbalDispNorm, HSConstraint, EQPath, DistributedDisplacementControl,
  LadrunoIndirectControl; not measured).
- **Why:** `DisplacementControl::domainChanged` finds the reference load by applying the load at
  lambda + 1 and then setting the time back. `Domain::applyLoad` writes `ops_Dt = dT` (here 1.0), and
  setting the time back resets `dT` but not `ops_Dt`, so the first step after the integrator is
  created latches 1.0 (measured; by the code, also the first step after any other domain change). From then
  on each step latches the predictor's load-factor increment, which follows the paraelastic IMPL-EX
  tangent and barely moves. The second step's ratio is that increment over 1.0.
- **How it showed up:** WP-291 review round 1. A declared criterion (f within 1e-2 of 1 at every
  step after the first under DisplacementControl) failed on the build it was declared on. Deck: the
  probe's stdBrick cube in drained TXC, 100 kPa confinement, lambda = q, one DisplacementControl
  integrator, dU = -1e-4, 300 steps. The recorded dt was 1.0 at step 1 and 9.00 to 9.01 at every
  later step, while the converged increment fell from 4.3 to 0.14. So f = 9.0 at step 2, then within
  6e-4 of 1. At step 2, q = -23.6 kPa in pseudo mode against 9.7 in step mode and 9.5 implicit. With
  dU = -2e-4 the recorded dt was still 1.0 at step 1 and f = 18 at step 2, where q = -126 kPa. With the
  integrator re-created every step, every step latches 1.0, f = 1 throughout, and pseudo equals step
  bit for bit. LoadControl and Newmark have no probe and are not affected.
- **What is right:** a DisplacementControl or arc-length step has no step size to form a ratio
  from (the WP-217 clock note: "explicit, but not a meaningful clock"). Use `-implexClock step`
  there; `pseudo` is for LoadControl and transient runs (210 plan, Known Differences "IMPL-EX").
  Gates: `tests/test_wp291_hs_implex_clock.py::test_dc_latch_takes_the_first_trial` (the latch is the
  first trial's, not the converged, increment) and `::test_dc_pseudo_ratio_is_about_one` (the
  failing criterion, a strict xfail).
- **Open:** whether the probing integrators should restore `ops_Dt` after the probe (a base-integrator
  change that every `ops_Dt` reader would see), or LadrunoHS should refuse or warn about `pseudo` under
  them. Not decided in WP-291.
