---
wp: WP-260r
title: "An IMPL-EX material is also evaluated while no step is open, and a ratio other than 0 there reports a state ahead of the converged one"
date: 2026-12-24
---
### Forces and stresses read between two steps are one IMPL-EX extrapolation ahead

- **Bites:** `eleForce`, element-force and reaction recorders, `reactions` and stresses, with an `-implex` material that
  softens. The curve looks smooth and is wrong by a few percent. Measured, last converged value against the value read:

  | case | converged | read |
  |---|---|---|
  | `ShellMITC4`, `ASDConcrete3D` without a clock flag, `eleForce` after a converged step | 3.566 | 3.292 |
  | the same with a constant ratio of 1, `reactions` and the reaction recorder too | 3.566 | 3.292 |
  | `stdBrick`, `LadrunoRCConcrete -implex`, stress after `analyze` fails | 2.874 MPa | 2.682 |
  | `stdBrick`, `LadrunoHS -implex`, q after `analyze` fails | 173.1 kPa | 71.6 |

- **Why:** the material restores its committed state and is then evaluated again at the committed strain, with a ratio
  other than 0. Three things do that: `Domain::revertToLastCommit`, which ends with `update()`; a restore; and any
  force request to an element **without `update()`**, which evaluates its materials in `getResistingForce`:
  `ShellMITC4`, `ShellMITC9`, `ShellDKGQ`, `ShellNLDKGQ`, `ShellDKGT`, `ShellNLDKGT`, `BbarBrick`, `BrickUP` and others.
- **`ops_Dt` does not tell a step from a pause.** `Domain::commit` leaves it at the value of the finished step while the
  recorders run, `reactions` sets it to 0 (so a ratio built on it is right there by accident), and under
  `DisplacementControl` an iterate on a plateau can have an increment of exactly 0 inside a step.
- **Not affected:** committed variables and the converged result of the next step.
- **Fix:** use ratio 0 while `ladrunoBetweenSteps()` is true (`SRC/material/LadrunoMaterialStatus.h`, kept by `Domain`).
- **Open:** the ASD default law, `LadrunoRCConcrete`, `LadrunoRCFiniteStrain`, `LadrunoHS` (#1490).
- **Test on an element without `update()`.** `ASDShellQ4`, `stdBrick` and `Truss` hide this.
- **Gate:** `tests/test_wp260r_asd_implex_clock.py::test_forces_read_between_steps_are_those_of_the_converged_step`.
