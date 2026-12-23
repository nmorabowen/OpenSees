---
wp: WP-1349
title: "Bilin reports the hardening slope as its tangent on the step whose moment crosses zero"
pr: "#1351"
date: 2026-12-17
status: "fixed-by WP-1349"
---
### `Bilin` reports the hardening slope as its tangent on the step whose moment crosses zero

- **Bites:** any caller that takes a Newton step with `Bilin::getTangent()`. On the step on
  which an unloading hinge carries its moment through zero, Bilin returns the moment of the
  unloading line (slope `ekunload`, about K0) but reports the hardening slope (as·K0) or
  another envelope slope. It prints nothing. The lane-E law (`Bilin 101`, as = 0.05, no
  deterioration) shows it in four committed steps, 0 → 0.002 → −0.002 → −0.0015, then a trial
  at −0.001: M = +5237.5, the one-sided slopes are K0 both ways, and `getTangent()` = 0.05 K0.
  On a cyclic path to ±0.025 at step 0.00125, the tangent matches neither one-sided slope of
  the moment on 9 to 13 steps per law. For laws 111, 112 and 121 all of them are zero
  crossings on the unloading line, and the fix removes every one; for the lane-E law 101, 3
  are, and the other 10 are the flat rows of "Not changed" (1), which stay.
- **Where:** the deterioration block of `Bilin::setTrialStrain` runs on exactly those steps
  (force sign change with `interup == 0` after a yield sets `flagdeg`). To refresh `fLimPos` /
  `fLimNeg` it calls `envelPosCap2(..., dLimPos, fLimPos, ek, ...)` (and the `Neg` twin), whose
  third output argument is a tangent, so `ek` comes out as the envelope slope at `dLim`. The
  stress `f` is untouched, and `Tangent = ek` then reported the envelope slope. Upstream
  `OpenSees/OpenSees` has the same code.
- **Why it breaks a plain hinge Newton:** the IMK hinge residual g(θ) = a(v − θ) − M(θ) has
  slope −(a + K0) there, but the Newton step divides by a + as·K0. For the S4 hinges
  (K0 ≈ 12 to 15 a) the step is 9 (lane E) to 15 (asym) times too long. Near the root on the
  crossing side the error multiplier 1 − (a + K0)/(a + as·K0) is −8 to −14, so the iteration
  is thrown away from the root rather than drawn to it. This is a second cause of the WP-261
  failure, beside Steel01's S-shaped residual. Before WP-261 the 50-iteration loop then kept
  its last iterate: on `f37e2ff19` the apeSees generator saw |q − M(θh)| up to 1.12 My at steps
  0.0025 and 0.00125, NaN on 168 of 265 rows, and `analyze` = 0 throughout. WP-261's fallback
  judges a step by stress calls and solved them: 7 fallback solves over three of the six
  paths.
- **Fixed (WP-1349, #1351):** `ekStep` keeps the slope of the branch that set `f`, taken before
  the deterioration block (and set to `ekhard*` where that block moves `f` onto the hardening
  line). `Tangent` and the IMPL-EX extrapolation slope `Tangent_imp_` take `ekStep`. `ek` keeps
  the upstream value because it is also state: `ekP == ekunload` decides an `sn`/`sp` update at
  the next reversal, the `interup` reset compares `ek` with the hardening and cap slopes, and
  `|ek| <= 1e-7` sets `LP`/`LN`. So the stress path is bit-identical (implicit), only the
  reported tangent changes (on zero-crossing steps only, always to the unloading slope; one old
  value was negative, −0.008 K0), and with it the Newton iterations. On the six S4 paths the
  WP-261 fallback is entered 2 times instead of 7 (the two left are reversals, WP-261's own
  S-shape). The apeSees IMK portal frame (lane-E Bilin hinges, roof 0 > +2 % > −2 % > +3 % > 0,
  global Newton) failed on the reload from −2 % (`analyze` −3 at lateral step 76) on
  `f37e2ff19` and `e265f90c6`; it now runs all 140 steps with no fallback.
- **Not changed:** two cases are left as upstream has them. (1) The "degradation point moves"
  branch (`resSn < f`: `d = sn`, `f = resSn`, `ek = ekhardPos`, and its `Neg` twin) puts the
  stress at a point that no longer depends on the trial strain; both one-sided slopes are ~0
  while Bilin reports the hardening slope, so Newton converges only linearly there (#1353; in
  the apeSees IMK portal frame, three steps take 18 to 22 iterations, ratio ~0.32). The
  committed stress may keep its sign, so such a row need not look like a crossing from
  outside. At step 0.0025 every zero crossing of the four test laws overshoots onto this
  flat stretch (10 to 14 rows per law, one of them a kink, flat on one side), so the
  misreport fixed above shows only at finer steps. **Decided 2026-12-18 (owner): left as
  upstream has it, #1353 closed as not planned.** Reporting the true slope (0, or Bilin's own
  `1.0e-7`) would restore quadratic convergence on those steps, but a hinge with no stiffness
  can make the global stiffness singular where it is the only load path (a cantilever, a frame
  near a mechanism), so an analysis that converges slowly today could fail outright. The stress
  path is right; the price is iterations, on coarse steps only. Do not "fix" it without
  revisiting that. (2) In the `deltaD >= 0` block, branch
  `cpPos <= dyPos`, the two `min(f1, f2)` cases lack the `ek = ekunload` reset that their
  `deltaD < 0` mirror has, so they misreport the tangent and can call `envHitsZero` on an
  unloading-line zero crossing. Fixing that changes stresses (#1352). Reproduced 2026-12-18 by
  a mirror test (a 49-step history zeroes the positive side of a symmetric law); it is fixed
  apart from this WP, in WP-1352.
- **Gates:** `tests/test_ladrunoIMKBeam2d_bilin_coarse_steps.py`: the tangent is a one-sided
  slope of the moment on every step of a cyclic path for three laws (crossings included, the
  flat rows of (1) exempt); the six S4 paths hold the hinge law with the fallback counts
  pinned, and again with the fallback alone (`test_ladrunoIMK_fallback_only.py`); the portal
  frame runs the full protocol.
- **Learned:** 2026-12-17, porting `LadrunoIMKBeam2d` to apeSees (work package S4). The first
  diagnosis blamed branch (2) from reading the code; it is not what these paths hit.
  Instrument (here: compare the tangent with finite-difference slopes on every step) before
  naming a line.
