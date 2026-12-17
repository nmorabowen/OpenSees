---
wp: WP-1349
title: "Bilin reports the hardening slope as its tangent on the step whose moment crosses zero"
pr: "#1351"
date: 2026-12-17
status: "open (#1349)"
---
### `Bilin` reports the hardening slope as its tangent on the step whose moment crosses zero

- **Bites:** any caller that takes a Newton step with `Bilin::getTangent()`. On the step on
  which an unloading hinge carries its moment through zero, Bilin returns the moment of the
  unloading line (slope `ekunload`, about K0) but reports the reload slope `Ke*alphaPos`
  (as·K0) or the cap slope. It prints nothing. The lane-E law (`Bilin 101`, as = 0.05, no
  deterioration) shows it in four committed steps, 0 → 0.002 → −0.002 → −0.0015, then a trial
  at −0.001: M = +5237.5, the one-sided slopes are K0 both ways, and `getTangent()` = 0.05 K0.
  On the apeSees S4 asym path (chord-rotation step 0.00125), 8 of 265 hinge states are like
  this: tangent 0.002 to 0.006 K0, slope about K0, |M| ≤ 0.15 My. None of them is a reversal
  step.
- **Why it breaks a plain hinge Newton:** the IMK hinge residual g(θ) = a(v − θ) − M(θ) has
  slope −(a + K0) there, but the Newton step divides by a + as·K0. For the S4 hinges
  (K0 ≈ 12 to 15 a) the step is 9 (lane E) to 15 (asym) times too long. Near the root on the
  crossing side the error multiplier 1 − (a + K0)/(a + as·K0) is −8 to −14, so the iteration
  is thrown away from the root rather than drawn to it. This is a second cause of the WP-261
  failure, beside Steel01's S-shaped residual. With Steel01 the tangent at the root is right
  and only a start on a plastic branch overshoots. Here the tangent is wrong at the root
  itself. Before WP-261 the 50-iteration loop then kept its last iterate: on `f37e2ff19`, the
  apeSees generator saw |q − M(θh)| up to 1.12 My at steps 0.0025 and 0.00125, NaN on 168 of
  265 rows, and `analyze` = 0 throughout.
- **Why the WP-261 fallback survives it:** its line search judges each trial point by material
  stress calls (h(t) = G(x + t d)·d), so a wrong tangent only scales the length of the
  direction. All six S4 paths (two laws × three steps) converge to ≤ 1e-14 My on the ladruno
  tip, with 1 to 4 fallback solves per path and none unconverged.
- **Where (candidate, not instrumented):** `Bilin::setTrialStrain` sets `ek` to the branch slope,
  then picks `f = min(f1, f2)` or `max(f1, f2)` between the unloading line
  `f1 = fP + ekunload*deltaD` and the branch line. Most branches then reset `ek = ekunload`
  when `fabs(f-f1) < 1.0e-10`. In the `deltaD >= 0` block, the `cpPos <= dyPos` branch has two
  `min(f1, f2)` without that reset. Confirm which branch each state takes before fixing it.
- **Not fixed (#1349):** the IMK element's condensed tangent `kb` on those steps carries as·K0
  for the hinge, so the global Newton is slower but not wrong. Any other user of a Bilin tangent
  (zeroLength springs, other hinged beams) gets the wrong slope too. A fix changes only the
  tangent, but it moves `basicStiffness` on those steps and the iteration counts of every Bilin
  model, and the apeSees S4 reference data records `kb` from the current tangent, so the owner
  decides.
- **Gates:** `tests/test_ladrunoIMKBeam2d_bilin_coarse_steps.py`. The six S4 paths hold the
  hinge law on every step, none is unconverged, the fallback runs where the plain Newton fails,
  and the 0.000625 extremes equal the apeSees reference. A strict xfail pins the tangent itself;
  it XPASSes, and so fails, once #1349 is fixed.
- **Learned:** 2026-12-17, porting `LadrunoIMKBeam2d` to apeSees (work package S4).
