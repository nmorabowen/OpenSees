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

- Collapse is read from displacement, by the same rule for the finite element reference and for MPM.
- Form: the load factor at which the tangent compliance `dU/dλ` of a named control point first exceeds `m` times its
  value at `λ = 0.5 λ_FE`. `U` is the settlement of the crest edge.
- `m` is chosen **on the finite element model alone**, as the smallest integer in 5..50 for which the rule returns the
  displacement-controlled plateau within 0.5 % at 8, 16 and 32 cells. If no value does that, the rule is changed and the
  change is recorded here before any MPM run.
- A run that stops before the rule fires has **no** collapse load. It is reported as "not reached".
- Bands: `N_s` within ±10 % of the FE at each rung stays as registered in WP-308. New, gated: within ±3 % at 8 and 16
  cells. The 32-cell rung is reported.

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
