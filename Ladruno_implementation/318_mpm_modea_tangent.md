---
title: "WP-318 — MPM mode A: the complete tangent, a collapse criterion, and a local mass cut-off"
program: "#1075 (MPM); solver side #1156"
status: "brief and gates registered 2026-12-23, before any code"
---

# WP-318 — mode A: tangent, collapse criterion, mass cut-off

**Why.** Three findings of the 2026-12-23 review meet in the V2 slope benchmark.

1. `LadrunoMPMPoint::formTangent` adds only `δ_ik g_a·σ·g_b` to the material part. Under the default hypo kinematics the
   internal force also depends on the rotation and the volume through the stress update, so the terms
   `tr(L)σ − σLᵀ + Ωσ − σΩ` are missing. The matrix-free driver has them (`LadrunoMPMMatrixFree.h`, step 3 of the JVP).
   The error grows with stress. Newton stalls while the soil still carries load.
2. V2 read the collapse load from that stall ("a stop is collapse" by registration), so repairing the solver alone would
   change a recorded result.
3. The mass cut-off is a fraction of the heaviest particle in the whole model (`LadrunoMPMImplicit.cpp`, `mcut`). A
   denser body far away then removes light nodes here and changes the stress.

**Order is part of the design: §1 is committed before §2 is written.**

## 1. Collapse criterion

*Rewritten 2026-12-23, before any code and before any MPM run was read with it. The first form (a tangent compliance at
the crest edge) and the reasons for dropping it are in "Amendment 1".*

Collapse is read from settlement, by one rule for the finite element model and for MPM. It never reads the solver.

**Quantities.** `λ` is the load factor. All other quantities are taken at the end of accepted steps.

- `W(λ)` is the mean settlement: minus the vertical displacement, averaged over the original volume.
  - Finite elements: `W = −Σ_a w_a u_y,a / Σ_a w_a`, with `w_a = ∫ N_a dV` over the undeformed mesh (2×2 Gauss).
  - MPM: `W = −Σ_p V0_p (y_p − y_p,0) / Σ_p V0_p`, with `y_p,0` the position before the first step.
- `c_el = W(0.1)/0.1`, on the same model. The finite element model is elastic there: its largest von Mises stress is
  0.32 of the yield value, and `W/λ` is the same at 0.05, 0.1, 0.2 and 0.3 to 14 digits.
- `κ(λ) = λ c_el / W(λ)` is the secant stiffness ratio. It is 1 while the model is elastic and falls to 0 at collapse.

**Rule.** `λ_c(α)` is the load factor at which `κ` first falls to `1/α`. Between the accepted step before the crossing
(`λ_0, κ_0`) and the one after it (`λ_1, κ_1`): `λ_c = λ_0 + (κ_0 − 1/α)/(κ_0 − κ_1) · (λ_1 − λ_0)`.

- **`α = 3`.** `λ_c(4.5)` is always reported beside it, as a check that the curve is flat there.
- The step that crosses is at most 0.01 long in `λ` (the campaign's step). On curves made from the 8-cell one with a
  slope of 0.1 to 1 per metre added after the knee, the interpolation then errs by at most 0.06 %.
- A run that stops before `κ` reaches `1/α` has **no** collapse load. It is reported as "not reached", with the last `λ`
  and the last `κ`. It is not a hit.

**How `α` was chosen, on the finite element model alone.** `α` is the smallest integer from 2 up for which, at 8, 16 and
32 cells, `λ_c(α)` is within 0.5 % of the plateau **and** `λ_c(1.5 α)` is within 0.1 % of `λ_c(α)`. The plateau is the
largest load on the curve found by prescribing the crest edge settlement (`DisplacementControl` on the gravity pattern).

| cells over H | plateau `N_s` | `α = 2` | `α = 3` | `α = 3`: `N_s` | `λ_c(4.5)/λ_c(3) − 1` |
|---|---|---|---|---|---|
| 8 | 5.5699 | −0.489 % | −0.077 % | **5.5657** | +0.053 % |
| 16 | 5.5280 | −0.343 % | −0.044 % | **5.5256** | +0.032 % |
| 32 | 5.5061 | −0.296 % | −0.035 % | **5.5041** | +0.028 % |

`α = 2` is inside 0.5 % but sits on the bend of the curve: its flatness is 0.26 to 0.41 %. Every integer from 3 to 10 qualifies.
The smallest one is taken because it reads the load at the smallest change of geometry. The finite element model keeps
its original geometry and MPM does not, so a reading at a larger settlement would compare two different slopes.
Source: `tests/mpm_slope_collapse.py` (the rule, the model, `--choose`) and `tests/mpm_slope_collapse_fe.txt` (the curves).
The campaign's element (`LadrunoBrick -formulation bbar`, a one-element slab) gives the same numbers at 8 cells.

**Bands.** The reference is the finite element value of the table at the same number of cells, `N_s = 4 λ_c(3)`.

- Registered in WP-308, unchanged: `N_s` within ±10 % at each rung.
- New, gated: within ±3 % at 8 and 16 cells. The 32-cell rung is reported.

## 2. The tangent

- Add the missing terms for `mpm kinematics hypo` on every basis, in 2D and 3D, with and without F-bar, for one- and
  two-phase points (the solid block of route E).
- The complete tangent is unsymmetric. Today the driver refuses an unsymmetric tangent on symmetric storage, so a plain
  change would stop existing decks. Rule: `mpm tangent auto|full|reduced`, default `auto`.
  - `auto`: `full` on an unsymmetric system, `reduced` (today's matrix) on a symmetric one, with one NOTE per epoch.
  - `full` on symmetric storage: refused, by the existing check.
  - `reduced`: today's matrix, bit for bit.
- The converged answer must not depend on the choice. Only the path to it may.
- `mpm kinematics small` is untouched.
- The restart pack carries the setting; a pack without it reads as `auto`. Coordinate the pack version with #1325, which
  has reserved 8.

## 3. The mass cut-off

- Reference mass at a node: the heaviest particle **whose support holds that node**, instead of the heaviest in the model.
- One density and one particle size: bit-identical to today.
- The truncation of a surface that sits just past a grid line stays (0.14 to 0.24 of the pressure in the outer cell with
  GIMP). Report it, do not fix it here: the corrected-gradient prototype needs its own gates.

## 4. Gates, registered now

| Row | Gate |
|---|---|
| **T1 tangent** | `mpm debug tangentCheck` ≤ 1e-6 relative on: gimp and bspline2, 2D and 3D, F-bar off and on, ElasticIsotropic and LadrunoJ2 (one elastic and one plastic state away from the yield corner), at stress/E of 1e-3 and 1e-2. The FD step is shown to be on its plateau. |
| **T2 independent form** | A numpy derivation in the tests reproduces the added block to 1e-12 from σ, the gradients and V, without reading the C++. |
| **T3 same answer** | `full` and `reduced` converge to the same displacement within 1e-8 relative on three existing decks that converge with both. |
| **T4 bit identity** | `reduced`, and `auto` on symmetric storage, reproduce today's results bit for bit on the existing mode-A suite. |
| **T5 slope** | V2 at 8 cells with the campaign's ladder reaches the displacement criterion of §1 with at most 5 failed attempts (67 today, and it stops first). |
| **T6 vertical cut** | The undrained cut (c_u 10 kPa, plain Newton) passes γH/c_u = 4.47, where the default stalls today, with at most 5 failed attempts. |
| **T7 cut-off** | Two separate bodies of density 1 and 1.35 to 4.4: the light body's stress equals the one-body run to 1e-10 relative on gimp and bspline2. One density: bit-identical. |
| **T8 V2 rerun** | 8 and 16 cells against §1's bands; 32 cells reported. |
| **T9 mutants** | `MATGEO` (drops the added terms) turns T1 and T5 red; `MCUTGLOBAL` (restores the global maximum) turns T7 red. |
| **T10 cost** | Assembly time per step reported against today, with the WP-253 regression check for the mode-A row. |

**Told to the solver program (#1156):** by default the mode-A matrix becomes unsymmetric with the hypo kernel.
The branch `mpm-point-tangent-factor` (`9999a5ed6`, unmerged) rewrites the same routine for speed.
