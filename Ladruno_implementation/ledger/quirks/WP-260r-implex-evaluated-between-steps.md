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
- **`dT == 0.0` as an exact test does not say it after an `eigen`.** `domainChanged` ends with `lambda += 1; lambda -= 1`,
  which often misses the old value by the last bit (94 % of the values below 0.1). `dT` stays about 1e-17 until the next
  commit. Measured with an exact test: `eleForce` -6.6 %, the eigenvalue itself -6.8 %, a held-load pass +6 % in
  displacement. A test with a reference load of 1 does not see it, because a load factor of about 4 comes back exactly.
- **What it changes:** where the value is only read, the committed variables and the next step stay right. In
  `KRAlphaExplicit_TP`, the starter and held-load passes it enters the solution itself.
- **Fix:** use ratio 0 while `ladrunoAtCommittedState()` is true (`SRC/material/LadrunoMaterialStatus.h`). It follows the
  `dT` of the Domain with a tolerance of round-off size; `LadrunoStepScope` overrides it where the load factor is an
  unknown, and in the material testers, which have no clock.
- **Not covered:** `CentralDifference`, `CentralDifferenceNoDamping` and `CentralDifferenceAlternative` evaluate the new
  strain before the time moves, so the rule takes it for the committed state. Do not use the clock flag with them.
- **Open:** the default law of the ASD and RC materials, and `LadrunoHS` (#1490). The RC default law uses the ratio alpha
  where the time increment is 0, so on elements without `update()` its `reactions` are wrong on a rising load too.
- **Test on an element without `update()`.** `ASDShellQ4`, `stdBrick` and `Truss` hide this.
- **Gate:** the "no time passes" block of `tests/test_wp260r_asd_implex_clock.py`.
