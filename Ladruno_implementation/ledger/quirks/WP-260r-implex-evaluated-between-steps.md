---
wp: WP-260r
title: "An IMPL-EX material is also evaluated at the committed state, and a ratio other than 0 there reports a state ahead of the converged one"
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

- **Why:** the material is evaluated again at the committed strain, with a ratio other than 0. More paths do that than
  one expects:
  - any force request to an element **without `update()`**, which evaluates its materials in `getResistingForce`:
    `ShellMITC4`, `ShellMITC9`, `ShellDKGQ`, `ShellNLDKGQ`, `ShellDKGT`, `ShellNLDKGT`, `BbarBrick`, `BrickUP` and others;
  - `Domain::revertToLastCommit`, which ends with `update()`, and a database restore;
  - `eigen` after `DisplacementControl` or arc-length: `domainChanged` applies lambda and lambda + 1 at the committed
    state and subtracts, so a law that differs between the two also spoils the reference load of the later steps;
  - `responseSpectrumAnalysis -increment`, held-load passes, `KRAlphaExplicit_TP` in every step and
    `CentralDifferenceLadruno` in its first.
- **`ops_Dt` does not say it.** `Domain::commit` leaves it at the value of the finished step while the recorders run.
  `reactions` sets it to 0, so a ratio built on it is right there, but only if the last committed increment was positive.
- **A flag for "a step is open" does not say it either.** The first fix used one, set by `commit` and cleared by
  `analysisStep`; a review found seven paths where it was wrong.
- **What it changes:** where the value is only read, the committed variables and the next step stay right. In
  `KRAlphaExplicit_TP`, the starter and held-load passes it enters the solution itself.
- **Fix:** use ratio 0 while `ladrunoAtCommittedState()` is true (`SRC/material/LadrunoMaterialStatus.h`). It follows the
  `dT == 0` of the Domain; `LadrunoStepScope` overrides it where the load factor is an unknown.
- **Open:** the ASD default law, `LadrunoRCConcrete`, `LadrunoRCFiniteStrain`, `LadrunoHS` (#1490).
- **Test on an element without `update()`.** `ASDShellQ4`, `stdBrick` and `Truss` hide this.
- **Gate:** the "no time passes" block of `tests/test_wp260r_asd_implex_clock.py`.
