---
wp: WP-260r
title: "An IMPL-EX material whose ratio is not 0 in the update after a failed step reports an extrapolated state, not the committed one"
date: 2026-12-24
---
### Stresses and reactions read after `analyze` fails are not those of the last converged state

- **Bites:** a script that pushes until `analyze` returns an error and then reads `eleResponse`, `reactions` or damage,
  with an `-implex` material. Measured on one `stdBrick`: `LadrunoHS -implex` reads q = 71.6 kPa where the last
  converged value is 173.1. `ASDConcrete3D` without `-implexClock` reads 3.292 instead of 3.566 MPa when the load
  factor was falling, and the right value when it was rising.
- **Why:** `Domain::revertToLastCommit` reverts the elements, sets dT = 0 and ends with `update()`. That evaluates each
  material at its committed strain, and a ratio other than 0 moves the internal variable forward from there. The
  result replaces the values that the material had just restored.
- **Not affected:** committed variables, recorders and the converged result of a retried step.
- **Fix:** use ratio 0 while `ladrunoFailedStepRevert()` is true (`SRC/material/LadrunoMaterialStatus.h`, WP-278). Do not
  test `ops_Dt == 0`: under `DisplacementControl` on a plateau an ordinary iterate can have a load-factor increment of
  exactly 0, and the law would move inside the step. The domain-decomposition analyses do not open that scope.
- **Open:** `LadrunoHS` and the ASD default law (#1490).
- **Gate:** `tests/test_wp260r_asd_implex_clock.py::test_a_failed_step_shows_the_committed_state`.
