---
wp: WP-325
title: "NewtonLineSearch accepted steps out of balance under a displacement test, and stopped runs that plain Newton completes"
date: 2026-12-24
status: "fixed-by WP-325"
---
### `NewtonLineSearch` returned 0 for a step far out of balance, or failed where plain `Newton` converges

- **Bites:** any `-type` with `NormDispIncr`, `RelativeNormDispIncr` or `EnergyIncr`: `analyze` returned 0 and the
  forces did not balance. With a force test the step was not accepted wrongly, but the search walked away from the root
  and the run could stop. The fault comes from upstream (the signs are there since 2011).
- **Seen:** 1,500 random chains of two multilinear springs, one step, `NormDispIncr` at 0.1. Bisection under `LoadControl`
  accepted 44 of its 1,415 converged steps out of balance, the worst with a displacement error of 277,000 times the
  tolerance. The other types accepted 3 to 13, and 7 to 18 under `DisplacementControl`. Plain Newton: none.
- **Why, 1:** each search kept a **reference** to the solver's X as its direction. `LoadControl`, `DisplacementControl` and
  most static integrators write the increment of every `update()` into X (`setX`), so the direction became the last partial
  increment and shrank with every trial. X ended near zero, and a displacement test reads X.
- **Why, 2:** `NewtonLineSearch` passed -dU·R at eta 0 and 1, and the searches computed +dU·R in between. Values on
  the same side of the root read as a bracket and a real bracket as none. This one acts under transient integrators too.
- **Why, 3:** a search that ends at eta < 1 moves little and, under `DisplacementControl`, also leaves part of the load factor
  change undone. X holds displacements only. X now ends as the full Newton step at least, so a displacement test
  is met by a full Newton step only, as in plain Newton.
- **Rule:** `theSOE->getX()` is live. Whoever needs the Newton direction after an `Integrator::update()` must copy it first.
- **Changes results:** only where a search starts, that is where |dU·R| after the full step is above `-tol` (0.8) times its value
  before it. Iteration counts change there, and a run that ended early can go on. A step that was accepted out of
  balance now iterates on or fails.
- **What a displacement test still cannot see:** a small full Newton step taken with a tangent stiffer than the path ahead. With
  a coarse tolerance plain Newton accepts such steps, and so do the searches. Use `NormUnbalance` or
  `NormDispAndUnbalance` where balance matters.
- **On an older build:** do not use `NewtonLineSearch` with a displacement-only test. Pinned by
  `tests/test_wp325_linesearch_direction.py`.
