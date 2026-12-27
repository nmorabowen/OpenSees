---
title: "WP-318 — MPM mode A: the complete tangent, a collapse criterion, and a local mass cut-off"
program: "#1075 (MPM); solver side #1156"
status: "brief and gates registered 2026-12-23, amended the same day before any code (Amendment 1); measured (Amendment 2); reviewed (Amendment 3); T8's difference explained, two reports and one restore ruled on (Amendment 4); the owner kept the default on 2026-12-25 (2.9)"
---

# WP-318 — mode A: tangent, collapse criterion, mass cut-off

**Why.** Three findings of the 2026-12-23 review meet in the V2 slope benchmark.

1. `LadrunoMPMPoint::tangent` adds only `δ_ik g_a·σ·g_b` to the material part. Under the default hypo kinematics the
   internal force also depends on the rotation and the volume through the stress update, and that dependence is not in the
   matrix. The matrix-free driver has most of it (`LadrunoMPMMatrixFree.h`, step 3 of `tangentMatVec`).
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
*(Amendment 4: at `α = 3` they already are two different slopes. The moving geometry alone raises `N_s` by 2.9 %.)*
Source: `tests/mpm_slope_collapse.py` (the rule, the model, `--choose`) and `tests/mpm_slope_collapse_fe.txt` (the curves).
The campaign's element (`LadrunoBrick -formulation bbar`, a one-element slab) gives the same numbers at 8 cells.

**Bands.** The reference is the finite element value of the table at the same number of cells, `N_s = 4 λ_c(3)`.

- Registered in WP-308, unchanged: `N_s` within ±10 % at each rung.
- New, gated: within ±3 % at 8 and 16 cells. The 32-cell rung is reported.

## 2. The tangent

*Rewritten 2026-12-23, before any code. What changed is in "Amendment 1".*

This section fixes the matrix of one particle under `mpm kinematics hypo`. `mpm kinematics small` is not touched.
`d` is 2 (plane strain) or 3. Tensors are `d×d`. `tr` is the sum of the first `d` diagonal terms, in 2D as in 3D.
`a, b` are support nodes, `i, j, k, l` directions. Repeated `i, j, k, l` are summed unless the text says otherwise.

### 2.1 The internal force (today's `computeTrial`, unchanged)

- `F_rel = I + Σ_a u_a ⊗ ∇S_a`. Near a `fix` face with an odd B-spline image each component `i` has its own gradient
  `∇S_{a,i}` (WP-232i, B8). Everywhere else the `d` gradients of a node are equal.
- `g_{a,i} = ∇S_{a,i} F_rel⁻¹`. This always uses the actual `F_rel`, also with F-bar.
- `F̄ = F_rel` without F-bar and for an F-bar fallback particle. With F-bar `F̄ = (J_c / det F_rel)^{1/d} F_rel`, where
  `F_c = I + Σ_c u_c ⊗ ∇N_c` over the `2^d` corners of the cell, with the gradients at the cell centre, and `J_c = det F_c`.
- `F_1 = F̄ F_n`, `F_m = ½(F_n + F_1)`, `G = (F_1 − F_n) F_m⁻¹`, `e = sym G`.
- `R_m` and `R_1` are the rotations of the polar decompositions `F_m = V_m R_m` and `F_1 = V_1 R_1`.
- The material sees `ε̂ = ε̂_n + R_mᵀ e R_m` and gives `σ̂`. The stress is `σ = R_1 (σ̂_0 + σ̂) R_1ᵀ`, the volume `V = det(F_1) V_0`.
- The force is `f_{ai} = V σ_ij g_{a,i,j}`. With F-bar it also has `V p (ĝ_a[i] − g_{a,i}[i])` (no sum on `i`), where
  `p = tr σ / d` and `ĝ_c = ∇N_c F_c⁻¹` at the cell corners and 0 at the other nodes.

### 2.2 The exact matrix (`full`)

**The stress modulus.** For a change `dF_1 = L̄ F_1`, the stress changes by `dσ = 𝒮 : L̄`:

```
δG   = (I − ½G) L̄ (I + ½G)
Ω_m  : skew, solves  V_m Ω_m + Ω_m V_m = ½( L̄ F_1 R_mᵀ − R_m F_1ᵀ L̄ᵀ )
Ω_1  : skew, solves  V_1 Ω_1 + Ω_1 V_1 = L̄ V_1 − V_1 L̄ᵀ
δε̂   = R_mᵀ ( sym δG + e Ω_m − Ω_m e ) R_m
𝒮:L̄  = R_1 ( D : δε̂ ) R_1ᵀ + Ω_1 σ − σ Ω_1
```

- `D` is the material's own tangent at the trial state (`getTangent`), with engineering shear. It need not be symmetric.
- `V X + X V = W` has the solution `X = W / tr V` in 2D and `axial(X) = (tr V · I − V)⁻¹ axial(W)` in 3D, with
  `axial(W) = (W_32, W_13, W_21)`. A 2D particle may use the 3D form with `F_zz = 1`: the result is the same.
- `𝒮` depends on `F_n`, `F_1`, `D` and `σ` alone. F-bar enters only through `F_1`.

**Without F-bar:**

```
A_ijkl    = 𝒮_ijkl + σ_ij δ_kl − σ_il δ_jk
K_{ai,bk} = V g_{a,i,j} A_ijkl g_{b,k,l}
```

This **replaces** the `δ_ik g_a·σ·g_b` term of today's matrix. It is not added to it.

**With F-bar**, for every particle that is not a fallback one, three terms are added (`i` and `k` are not summed here):

```
D_bk = ĝ_b[k] − g_{b,k}[k]        c_ij = 𝒮_ijmm / d       q_kl = 𝒮_mmkl / d      s = q_mm / d
K_{ai,bk} += V [ (c_ij + σ_ij) g_{a,i,j} ] D_bk
          +  V D_ai [ q_kl g_{b,k,l} + s D_bk + p ĝ_b[k] ]
          +  V p ( g_{a,i}[k] g_{b,k}[i] − ĝ_a[k] ĝ_b[i] )
```

**As a product `K w`** (the matrix-free driver, and an equal way to write the matrix):

```
L = Σ_b w_b ⊗ g_b  (row k uses g_{b,k})      L̂ = Σ_corners w_c ⊗ ĝ_c     t̂ = tr L̂    (L̂ = L without F-bar)
L̄ = L + ((t̂ − tr L)/d) I                     dσ = 𝒮 : L̄                   δp = tr dσ / d
T = dσ + t̂ σ − σ Lᵀ                          with F-bar also   T += p Lᵀ − (δp + p t̂) I
(K w)_{ai} = V T_ij g_{a,i,j}                with F-bar also   += V [ (δp + p t̂) ĝ_a[i] − p L̂_ki ĝ_a[k] ]
```

The ghost springs, the body force and the inertia are added as today. For a two-phase point the matrix above is the
displacement block; the coupling, storage and flow blocks do not change.

**Agreement asked of the C++:** 1e-12 relative (Frobenius norm of one particle's matrix) against
`tests/mpm_modea_tangent_reference.py`. The order of the sums is free.

### 2.3 What was checked

`tests/mpm_modea_tangent_reference.py` differentiates the force of 2.1 by the complex step, which has no truncation error.
Every particle has a deformed `F_n` (3 %). 48 random particles: 2D and 3D, scalar and per-component gradients, elastic
and yielding J2, with and without F-bar. Relative error, smallest to largest, for three sizes of the trial step:

| matrix | F-bar | step 0 | step 1e-6 | step 1e-2 |
|---|---|---|---|---|
| **2.2** | off | 2e-16 .. 4e-16 | 2e-16 .. 5e-16 | 2e-16 .. 5e-16 |
| **2.2** | on | 2e-16 .. 1e-15 | 3e-16 .. 2e-15 | 4e-16 .. 2e-15 |
| no midpoint terms (`G = 0`, `Ω_m = 0`, `R_m = R_1`) | off | 2e-16 .. 4e-16 | 4e-11 .. 6e-8 | 2e-6 .. 3e-3 |
| and `Ω_1 = skew L̄` (today's matrix-free form) | off | 1e-5 .. 5e-4 | 1e-5 .. 5e-4 | 2e-5 .. 4e-3 |
| the first brief: those terms on top of `δ_ik g_a·σ·g_b` | off | 7e-3 .. 6e-2 | 7e-3 .. 6e-2 | 7e-3 .. 2e-1 |
| 2.2 with the F-bar terms of WP-232j | on | 4e-3 .. 3e-2 | 4e-3 .. 3e-2 | 2e-3 .. 8e-2 |
| today's matrix (2.4) | off | 1e-2 .. 6e-2 | 1e-2 .. 6e-2 | 6e-3 .. 3e-1 |

On particles taken from the binary (the blocks of section 5) the same closed form agrees with the complex step to 1e-13,
and today's matrix is off by 6e-4 to 7e-2.

### 2.4 `reduced`: today's matrix, bit for bit

`K_{ai,bk} = V g_{a,i,j} ( 𝒞_ijkl + δ_ik σ_lj ) g_{b,k,l}`, with `𝒞` the material tangent rotated by `R_1`, and the F-bar terms
of WP-232j: `(2/d) σ` in place of `σ` in the first term and
`V D_ai [ q_kl g_{b,k,l} + (2/d) (σ g_{b,k})_k + (s + 2p/d) D_bk ]` in place of the second, with `c`, `q` and `s` formed from
`𝒞` in place of `𝒮`. Those F-bar terms belong to this matrix only. They are not the derivative of the force (2.3): the first is wrong in 3D, the second in 2D and 3D.
The code path of `reduced` is today's code. It is not rewritten.

### 2.5 The command

```
mpm tangent full|reduced          (default: full)
```

- Allowed at any time after `mpm grid`. It takes effect at the next step, and `mpm reset` keeps it.
- It applies to the assembled and to the matrix-free solver. Mode F and route S store it and do not use it.
- Under `mpm kinematics small` it has no effect and gives no message.
- A bad argument stops with `tangent full|reduced`, in the style of `mpm kinematics`.
- `mpm info tangent` returns 1 (`full`) or 0 (`reduced`).

**For the same accepted steps the converged answer must not depend on the setting.** Only the path to it may. If one
setting cuts a step, the two runs take different steps and their answers differ: compare `mpm info dtHistory` (Amendment 3).

### 2.6 Symmetric systems

`full` is unsymmetric. On a system that stores one triangle Newton would solve another matrix. So `admitAnalysis` refuses:

- **When:** the setting is `full`, the kinematics are `hypo`, and the system is one the check already lists (BandSPD,
  ProfileSPD, SProfileSPD, SparseSPD, the distributed SPD systems, Pardiso and Mumps with a symmetric matrix type). The check
  reads the storage only. It also refuses `algorithm Newton -initial`.
- **Order:** the three existing reasons (two-phase, F-bar, soil) are tested first and keep their text. `reduced` does not
  help there.
- **Message:** `` `mpm tangent full` (the default) under `mpm kinematics hypo` makes the particle tangent unsymmetric in general:
  the symmetric-storage system (class tag N[, a symmetric matrix type]) is refused; use an unsymmetric one: UmfPack, SparseGEN,
  FullGeneral or `system Pardiso` (matType 0), or `mpm tangent reduced` (the matrix used before WP-318; the converged
  answer is the same for the same accepted steps, see `mpm info dtHistory`) ``. Mumps left this list and that of the older
  reasons with Amendment 3.
- **Since #1509** (owner, 2026-12-25) the soil reason includes a `DruckerPrager` particle with ρ̄ different from ρ. Such a deck
  is refused under `reduced` and `mpm kinematics small` as well, where this work package had admitted it.

A deck that names no system gets ProfileSPD from the analysis command, so it is refused too.

### 2.7 Damping, the initial matrix

- **`betaK` damping keeps the `reduced` matrix, whatever the setting.** The damping force `betaK K v` is part of the
  residual (`Element::getRayleighDampingForces`, and `getDamp()·v` for a two-phase point). With another `K` there the
  converged answer would change. So every place where the element asks for a matrix **for damping** gets `reduced`:
  `getDamp` (one- and two-phase), `getResistingForceIncInertia`, the `dampingForces` and inertia answers of `getResponse`, and
  `reactions -rayleigh` (Amendment 3). For a two-phase point these reports hold the damping force of the residual alone, not
  the base class's product with the coupled matrix (Amendments 3 and 4).
  The base class calls the virtual `getTangentStiff`, so a flag set for the length of these calls is enough. It must be
  cleared on every way out.
- `getInitialStiff` is unchanged. So are the block-Jacobi preconditioner of the matrix-free solver, in both settings, and
  its finite-difference fallback.

### 2.8 The debug hooks

- `mpm debug tangentCheck` and `mpm debug particleBlocks` follow the setting.
- `tangentCheck` now also checks a two-phase particle: the displacement block, by differences on the displacement
  unknowns, with the pressures held. The trial vector it hands to the node has the node's own number of unknowns.
  The returned count includes these particles.

### 2.9 The default is the owner's to reverse

**Decided (owner, 2026-12-25): the default stays `full`.** The two choices were:

| | `full` (chosen) | `reduced` |
|---|---|---|
| Gain | Newton sees the matrix of the force it solves. | No deck changes its behaviour. |
| Cost | A hypo deck on a symmetric system stops with 2.6's message. In this repository: three tests (section 8). An unsymmetric factorisation costs about twice a symmetric one. More work per particle: the matrix-free prototype took 0.19 s instead of 0.08 s on its 3D check, before any tuning. | The V2 slope and the vertical cut stall below collapse unless the user knows the switch: 242 failed attempts and a stop at λ = 1.383 (first written as 67, see Amendment 2), and a stop at γH/c_u = 4.33. |

Reversing it is one line (the member's initial value), and the three tests of section 8 then need no change.

## 3. The mass cut-off

*Rewritten 2026-12-23, before any code.*

**Rule.** With `S_Ip` the weight of particle `p` at node `I` (the unsigned one, before the renormalisation) and `2^k` the
existing reflection factor (`imageCutoffMass`), node `I` is active when

```
2^k Σ_p S_Ip > c_m          (c_m = `mpm massCutoff`, default 5e-2 in mode A)
```

- It does not contain the density or the particle size. A body never changes the active nodes of another one that it does
  not touch, and the sum is a continuous function of the positions. The rule of the first brief (the heaviest particle in reach) jumps
  when a heavy particle comes into reach with a weight near zero.
- **How equal masses stay bit-identical.** The code accumulates `Σ_p S_Ip · m_max` in today's loop and order and compares
  `2^k` times it with `c_m · m_max`, where `m_max` is the heaviest particle of the model, found before the loop. When all masses
  are equal these are today's numbers. There is no branch.
- `m_max` is then only a scale. It still refuses a model of zero mass as today.
- Two-phase epochs: the same for the displacement unknowns (all particles). For the pressure, a node is active when it is
  active for the displacement, some two-phase particle has a pressure weight there, and `2^k Σ S_Ip > c_p` over the
  two-phase particles alone (`mpm pressureCutoff`). The pressure set is drawn from the displacement set, as today, so it lies
  inside it by construction. `massCutoff ≤ pressureCutoff` stays a requirement.
- The same rule in `prepareStep`, `buildPSup` and the matrix-free step. Mode F and route S keep their own rules and numbers.
- Ghost springs (`emptyNodes ghost`) use the new active set.

**Not repaired here.** The surface that sits just past a grid line is still cut off (0.14 to 0.24 of the pressure in the
outer cell with GIMP). It is reported. The corrected-gradient prototype needs its own gates.

**Existing case that changes.** Of all mode-A cases in the test suite one has unequal particle masses:
`plate_hole_dw050` (`tests/mpm_implicit_cases.txt`). It goes from 7588 to 7597 active nodes. Its 5 % band stays as it is.

## 4. Gates, registered now

*Rewritten in place 2026-12-23, before any code. No band of T1 to T10 is wider. T11 to T16 are new. The decks are in section 5.*

`h` is the cell size. "Error" is relative, in the Frobenius norm of one particle's matrix, worst particle, unless said otherwise.

| Row | Gate |
|---|---|
| **T1 tangent against differences** | `mpm debug tangentCheck s e` ≤ 1e-6 at **both** difference steps `e` = 1e-6 h and 1e-7 h, at a tiny and at a finite trial step, `s` = 1e-6 h and 1e-2 h, always from a deformed `F_n`. Blocks: gimp and bspline2, 2D and 3D, F-bar off and on, stress/E ≥ 1e-3 and ≥ 1e-2, ElasticIsotropic, LadrunoJ2 below yield, and LadrunoJ2 yielding. Yielding J2 is checked at the finite step only: at the tiny one it sits on the yield surface and a difference straddles the corner; T2 covers it. Every particle is checked. Predicted 1e-10 to 1e-8. |
| **T2 against the numpy form** | On the same blocks, both trial steps, all three materials, every particle in 2D and every sixteenth in 3D: `K` of `mpm debug particleBlocks` against section 2.2, and against 2.4 under `reduced`: ≤ 1e-12. Also the displacement block of a two-phase body, gimp and bspline2. The numpy form against its own complex step: ≤ 1e-13. |
| **T3 same answer** (for the same accepted steps) | `full` and `reduced` give the same displacements within 1e-8 of the largest one on `cantilever_qs_r1`, `column_selfweight_qs` and `reseed_bar_normal` (the vibrating bar, 300 steps) of `tests/mpm_implicit_cases.txt`. New: also on six blocks (F-bar with yielding J2, `betaK` damping, a two-phase body, the matrix-free solver), with no step cut in either run. |
| **T4 bit identity** | `reduced` gives the bits of the base build (positions, velocities, stresses, strains, `F`) on 44 decks: the blocks, `betaK`, two-phase and matrix-free runs, the cut-off decks with equal masses, and eight cases of `tests/mpm_implicit_cases.txt` (cantilever, column, bar with a retry, two restarts, a Drucker-Prager footing). Also, the existing mode-A suite passes with the edits of section 8 and no other. Run with `LADRUNO_MPM_BASE_BIN` = folder of the base binary; skipped with that reason without it. The PR records one run. |
| **T5 slope** | V2 at 8 cells with the campaign's ladder reaches `κ = 1/3` (section 1) with at most 5 failed attempts. Every try of the ladder that fails counts, up to the crossing. Today: 242, and it stops first, at λ = 1.383 (first written as 67, see Amendment 2). |
| **T6 vertical cut** | The undrained cut (c_u 10 kPa, plain Newton) passes γH/c_u = 4.47 with at most 5 failed attempts (the run ends at 4.5). Today: 16, and it stops at 4.33. Without F-bar. The F-bar run is reported (today 4.01). |
| **T7 cut-off** | (a) Two separate bodies, density ratio 1.35 and 4.4: the light body's stress equals the one-body run to 1e-10 relative, gimp and bspline2. (b) New: touching bodies, density ratio 4.4 and 0.3. (c) New: touching bodies of one density with 2 and 4 particles per cell side. For (b) and (c) the stress equals the run with equal particle masses to 1e-10 (without gravity the mass enters these decks through the cut-off alone). (d) New: in every run the number of active nodes is the one section 3 gives in numpy. (e) New: the same with the matrix-free solver. (f) Equal masses: bit-identical (T4). |
| **T8 V2 rerun** | 8 and 16 cells against section 1's bands: ±3 % gated, ±10 % registered. 32 cells reported. |
| **T9 mutants** | `MATGEO` (`full` returns the `reduced` matrix) turns T1 and T5 red. `MCUTGLOBAL` (today's mass rule) turns T7 red. New: `MATMID` (no midpoint terms) turns T1 red at the finite step, `MATFBAR` (WP-232j's F-bar terms on `𝒮`) turns the F-bar rows of T1 red, `MCUTLOCAL` (the heaviest particle in reach) turns T7 (b) and (c) red on bspline2. Codes: the next free ones of `LADRUNO_MUTATE_MPM` (13 up, today). |
| **T10 cost** | Assembly time per step, `full` and `reduced`, reported against today, one thread, with the WP-253 regression check for the mode-A row. |
| **T11 kernel** (new) | The kernel function against `tests/mpm_modea_tangent_cases.txt` (16 cases, unsymmetric `D` included), compiled alone with g++: ≤ 1e-12. It returns −1 for an inverted `F_1`. |
| **T12 matrix-free** (new) | The Taylor test of `tangentMatVec` at eps 1e-6: ≤ 1e-5 for its rows T2 to T5 (the prototype gives 9e-8 to 2e-6, today 7e-6 to 8e-3) and a last slope ≥ 1.9 for them. Its row T1 keeps 1e-8. Its nine step gates pass. `full` and `reduced` give the same displacements within 1e-8. |
| **T13 refusal** (new) | Hypo on ProfileSPD without F-bar: refused by default with a message that contains `mpm tangent reduced` and `UmfPack`; runs under `reduced`, and under `kinematics small`. With F-bar the old message comes, under both settings. |
| **T14 damping** (new) | With `betaK`: `C` of `particleBlocks` has the same bits under `full` and `reduced`, one- and two-phase, while `K` differs by more than 1e-4. |
| **T15 restart** (new) | Both settings survive save, `wipe`, restore, and the restored run ends on the bits of the uninterrupted one. A version-7 pack restores as `reduced` with section 6's WARNING in mode A, and as `full` without it in mode F. |
| **T16 two-phase** (new) | A two-phase body under a one-phase one of 0.3 and of 4 times its density: the active displacement nodes and the active pressure nodes are the two sets of section 3, and the second lies inside the first. |

T5 and T6 are goals, not derivations. What supports them: today's matrix-free solver, whose matrix has most of the missing
terms, runs the cut to 5.0 with no failed attempt, and `kinematics small`, whose matrix is exact without F-bar, runs it to 8.0 with none.
If T5 or T6 fails with T1, T2 and T12 green, the matrix is not the cause. Then stop and report; do not tune the ladder.

## 5. The decks

The decks are code: `tests/ladruno_mpm_modea_tangent_harness.py`. Lengths are in metres. In short:

- **Block** (T1 to T4, T13 to T15): 3×3 cells in 2D, 2×2×2 in 3D, `h` = 0.5, 2 particles per cell side, on a fixed base,
  E = 1e4 (1e6 for a two-phase body), ν = 0.3. The top nodes move sideways and down in 16 steps, which leaves `|F_n − I|` between 2e-3 and 9e-2. The trial of the hooks is
  `u_j = s sin(1.7 j + 0.3)`. J2 has no hardening; its yield stress is 1.15e-3 E or 1.15e-2 E (yielding), or 100 times the nominal stress (below yield).
- **Cut-off** (T7): two 3 m × 1 m blocks, one on the other, or two bodies 5 m apart; `h` = 0.5, no gravity, an initial
  stress that relaxes in one step. The side faces sit 0.25 `h` (gimp; 0.157 `h` in (c)) or 0.10 `h` (bspline2) past a
  grid line. Error of today's rule, over the largest stress:

| deck | today's nodes / section 3 | error today |
|---|---|---|
| separate, ×1.35 and ×4.4, gimp | 68 and 65 / 70 | 0.36 and 0.85 |
| separate, ×1.35 and ×4.4, bspline2 | 72 and 68 / 78 | 0.17 and 0.50 |
| touching, ×4.4 and ×0.3, gimp | 38 and 38 / 40 | 0.77 and 0.52 |
| touching, ×4.4 and ×0.3, bspline2 | 43 and 38 / 45 | 0.46 and 0.33 |
| touching, 2 and 4 per side, gimp and bspline2 | 35 / 38 and 45 / 50 | 0.70 and 0.28 |

- **Two-phase cut-off** (T16): two 3 m × 1 m blocks, the lower one two-phase, one step of 1e-3 s.
- **Vertical cut** (T6): H = 4 m, `h` = 0.5, E = 1e4, ν = 0.3, a 2 m thick base. γH/c_u rises by 0.1 per step. Plain Newton,
  `NormUnbalance` 1e-5, 30 iterations. A failed step is halved, an accepted one doubled up to 0.1.
- **Slope** (T5, T8): the deck and the ladder of the V2 campaign: `KrylovNewton` 1e-3 / 40 iterations, `NewtonLineSearch`
  1e-3 / 60, `KrylovNewton` 1e-2 / 80. A step that fails all three is halved, an accepted one doubled. Steps are at most 0.02 in
  `λ` up to 1.2 and 0.01 beyond. `λ_c` comes from section 1.

Fast rows run in Zone-A (under two minutes together). T5, T8 and the 16- and 32-cell finite element runs of section 1 need `LADRUNO_MPM_GATES=1`.

## 6. Restart

- The setting is appended **at the end** of the pack, as one number (1 `full`, 0 `reduced`). The pack version is the
  next free one at merge time: 10, after the seam rows (8, #1325) and the gaps (9, WP-320). Below it is called N.
- A pack older than N, mode A: `reduced`, because that is the matrix the run was saved with. One WARNING:
  `WARNING mpm restart pack -- version V carries no tangent setting (pack version N, WP-318): mode A restores with
  'mpm tangent reduced', the matrix it ran with`. If the restored particle masses are not all equal it adds:
  `; the mass cut-off now compares weights, not masses, so the active grid nodes may differ`.
  Under `kinematics small` the setting has no effect, so only the part about the cut-off is printed, and nothing when the
  masses are equal (Amendment 3). Such a pack restores `full`, the default: it never used the other matrix, and a later
  `mpm reset` and `mpm kinematics hypo` would otherwise run on it without a word (Amendment 4).
  The same holds for a matrix-free run with `-jvp fd`, which builds no matrix: it restores `full`, without the part about
  the tangent (#1503).
- A pack older than N, mode F: `full`, no message.
- The older message of WP-303 ("carries no solver record") stays as it is.
- `mpm debug packVersion` accepts versions up to N, and its usage line lists them.
- The setting is not part of the version-7 solver record and does not appear in `mpm debug matrixFreeConfig`.
- The particle elements do not store it. The host hands it to them at the start of each step, where it hands `betaK`.

## 7. Files and functions

| File | Change |
|---|---|
| `SRC/element/solidTransformation/LadrunoHypoKernel.h` | New `int hypoSpatialModulus(int nd, const double *Fn, const double *F1, const double *Dmat, const double *sig, double *S)`: `𝒮` of 2.2, `S[(i*nd+j)*nd*nd + k*nd+l]`, all arrays by rows, `sig` as `nd×nd`, `Dmat` in the element's order (2D xx, yy, xy; 3D xx, yy, zz, xy, yz, zx). Returns 0, or −1 if `det F_m ≤ 0`, `det F_1 ≤ 0` or a polar iteration fails. The functions that exist stay as they are: LadrunoBrick and LadrunoUP use them. |
| `SRC/element/ladrunoMPMPoint/LadrunoMPMPoint.cpp/.h` | `tangent` (all three assembly paths: `fillB`, `addFbarTangent`, `tangentPerComponent`), `getDamp`, `getResistingForceIncInertia`, `getResponse`, `tangentCheck`; `setTangentFull(bool)`; `addResistingForceToNodalReaction` (Amendment 3). |
| `SRC/domain/pattern/ladrunoMPM/LadrunoMPMMatrixFree.h` | `MFConfig::tangentFull` (default true); the cut-off; `buildLinearization`; steps 3 and 4 of `tangentMatVec`. |
| `.../LadrunoMPMImplicit.cpp` | `admitAnalysis`, `prepareStep` (cut-off, hand the setting to the elements), `infoCounter`, `setPackVersion`, `packState`, `unpackState`. |
| `.../LadrunoMPMTwoPhase.cpp` | `buildPSup` (both sums; `s.mmax` stays the heaviest mass, route S's time step reads it); hand the setting to the elements. |
| `.../LadrunoMPMPattern.cpp/.h` | the member (default `full`); `cfgRun.tangentFull` beside `cfgRun.massCutoff`. |
| `.../OPS_LadrunoMPM.cpp` | `mpm tangent`, the two usage lists, `debug packVersion`. |
| `.../LadrunoMPMCore.h` | the five mutant codes. |
| `tests/mpm_implicit_interface.md` (D1.6 and the cut-off lines), `mpm_antilocking_interface.md` (J10), `mpm_twophase_interface.md` (P4), `mpm_bspline_interface.md`, the guide `232_ladruno_mpm_guide.md`, `298_mpm_matrix_free_implicit.md` | The text of 2.5 to 2.7 and of section 3 replaces what they say today. |

If `𝒮` cannot be formed (−1), the trial itself has already been refused for the same reason, so the element returns what it
returns today for a refused trial.

## 8. Existing tests that change

**Refused by the new default.** Found by logging the system and the mode of every `mpm analyze` in the test suite:

| Test | System | Needs |
|---|---|---|
| `test_ladruno_mpm_soil_admission.py::test_d15_hssmall_implex_symmetric_soe_refused`, last case (LadrunoHS `-implex`) | ProfileSPD | `mpm tangent reduced` in that case |
| `test_wp260f2_fast_scatter.py::test_r7_2_r7_3_r7_5_pardiso_threaded_csr_and_symguard`, parts 2 and 3 | Pardiso `-matrixType 2` | `mpm tangent reduced` in the script when the matrix type is not 0 |
| `test_wp260f3_parallel_scatter.py::test_r18_4_mpm_symguard_and_strict_symmetry` | Pardiso `-matrixType 2` | the same |

Not affected: `test_ladruno_mpm_soil_admission.py` line 205 (soil, refused today and after, same message), the symmetric systems of
the anti-locking and two-phase refusal tests (the same), and every Pardiso line of `test_ladruno_mpm_matrixfree.py`
and of the restart, benchmark and WP-249 decks (matrix type 0, unsymmetric).

**Red for another reason:**

| Test | Why | Needs |
|---|---|---|
| `test_ladruno_mpm_implicit_engine.py::test_particle_tangent_against_finite_differences` | asserts that the error of the matrix is at a plateau, which is now noise | `mpm tangent reduced` for the old rows, and ≤ 1e-6 under `full` |
| `test_ladruno_mpm_antilocking_tangent.py::test_tangent_l2` | compares the F-bar error with the error without F-bar; under `full` both are noise. That ratio hid the F-bar error of 2.4 | `mpm tangent reduced` for the old rows; T1 replaces them |
| `test_ladruno_mpm_modea_mf_restart.py::test_gold_v6_assembled_warns_and_matches_v7` | a version-6 pack restores `reduced`, the current one `full`; it compares bits | `mpm tangent reduced` in the harness's `_assembled` |
| `test_ladruno_mpm_twophase_gates.py::test_t10_single_phase_bit_for_bit` (added by Amendment 2) | compares the bits of 24 single-phase decks with a file recorded before WP-318 | `mpm tangent reduced` in `tests/mpm_twophase_t10_single.py`; the script passes over it on a build without the command |
| `test_ladruno_mpm_modef_restart.py::test_g4_v6_and_v5_restore_alike` (added by Amendment 2) | a version-5 pack restores `reduced`, the current one `full`; it compares bits | `mpm tangent reduced` in `_mode_a`. New row `test_g4_older_pack_restores_reduced_with_a_warning`: what a user gets from an older pack |
| `test_mpm_matrixfree_core_cpp.py`, `_TAYLOR_BOUND` | nothing goes red, but the old bounds are loose | done with the gates: T12's bounds apply once `tangentFull` is in the header |

These edits belong to the C++ change, since on today's binary `mpm tangent` does not exist.

## 9. Outside this work package

- `mpm kinematics small` with F-bar: today's matrix is off by 0.6 to 3 % (`tangentCheck`). It uses the F-bar terms of 2.4.
- `LadrunoBrick -geom hypo` and `LadrunoUP` assemble the same first-order matrix from the same kernel.
- The truncation at a surface just past a grid line (section 3).

## Amendment 1 (2026-12-23, before any code)

The first brief went to an outside review and then to a numerical check. No C++ existed. What changed, and why:

1. **Collapse criterion (section 1).** The first form read the tangent compliance at the crest edge: collapse where
   `dU/dλ` first exceeds a multiple of its value at half the collapse load. That is a difference of two settlements over one step, so it depends on the step
   and on the solver's tolerance, and it follows one node, or one particle, at the place where a slope deforms most irregularly. The
   secant ratio of the mean settlement has neither problem. `α` was chosen on the finite element model alone, and committed first (`ec2fb2de9`).
2. **The tangent is exact, not patched (2.2).** The first brief added `tr(L)σ − σLᵀ + Ωσ − σΩ` to today's matrix. Today's
   matrix already holds `Lσ`, so that counts it twice: the error stays between 7e-3 and 2e-1. The new terms replace `Lσ`. They
   also use the spin of the polar rotation, which differs from `skew L` as soon as `F_n` is not the unit tensor, and the
   derivative of the midpoint increment. Without the last, the error is 2e-6 to 3e-3 at a finite step.
3. **The F-bar terms are part of the work (2.2, 2.4).** WP-232j's formula is not the derivative of its own force. Its gate compared the
   F-bar error with the error of the matrix without F-bar, which was as large, so it could not see it. The matrix-free driver has the same formula.
4. **No `auto` (2.5, 2.6).** A setting that changes with the linear system hides which matrix ran. The default is `full`, and a symmetric
   system is refused with a message that names both ways out. This is the owner's to reverse (2.9). *Decided on 2026-12-25: `full` stays.*
5. **`betaK` damping keeps `reduced` (2.7),** because the damping force is in the residual.
6. **The cut-off compares weights (section 3).** The first rule, the heaviest particle in reach, is not continuous. It also leaves
   nodes out in touching bodies with bspline2: 44 of 45 and 48 of 50. It named one of the three places that need the rule.
7. **Gates.** T1 has two trial steps and two difference steps. T2 is written for the exact form. T7 has touching bodies, particle size, node counts
   and the matrix-free solver. T5 says what counts as a failed attempt. T11 to T16 are new. `auto` left T4.
8. **Restart.** An older pack reads as `reduced` with a warning, not as `auto`.

One statement of the review was not confirmed: that a pressure node could be active where the displacement is not. The
pressure set is drawn from the displacement set.

**Told to the solver program (#1156):** by default the mode-A matrix becomes unsymmetric with the hypo kernel.
The branch `mpm-point-tangent-factor` (`9999a5ed6`, unmerged) rewrites the same routine for speed.

## Amendment 2 (2026-12-23, after the code): what the gates measured

One Windows build (MSVC), engine commit `b3de02cfa`; "before" is the build of `747f83bae`. Every number was run for this
amendment, except where the text says "read": those come from the records of the C++ step. No band was changed.

### Problems first

One registered clause was missed: T4 says that the existing suite passes with the edits of section 8 and no other, and two more
tests needed one (point 5). Every gated number is inside its band. These points weaken a row, or are open:

1. **T8 passes, but not on a flat curve.** MPM is 2.2 to 2.5 % above the finite element value, the band is 3 %, and the
   difference does not fall from 8 to 32 cells. Section 1 asks for `λ_c(4.5)` beside `λ_c(3)`. On the finite element curves it
   is 0.03 to 0.05 % higher; on the MPM curves it is 2.2 to 2.4 % higher. Read there, MPM would be 4.4 to 4.9 % above. So the
   pass rests on `α = 3`, which was fixed on the finite element model alone. The cause is the geometry: MPM moves its
   slope and the finite element model does not (section 1). Amendment 4 has the finite element runs that show it. *(First
   written as likely and not proven, because the height between crest and toe falls by about as much as the differences above.
   That was no evidence: a finite element slope that moves loses 2.0 % of its height at that point and gains 2.9 % in `N_s`, and
   MPM's own error, of the other sign, is hidden in the difference.)*
2. **`reactions -rayleigh` uses the `full` matrix.** 2.7 wants `reduced` for every damping matrix. This command calls the base
   class's damping force through `Element::addResistingForceToNodalReaction`, a path that 2.7 does not name, so the flag is not
   set. On the `betaK` block of T3 it reports damping reactions 2.8 % away from the damping force in the residual; under
   `reduced` the two are equal. The answer is not touched. Open: it needs one override in the element
   (Amendment 3, F1).
3. **The vertical cut with F-bar still stops at 4.10**, after 7 failed attempts (before: 4.01 after 11). Reported, not gated.
   T1 and T2 are green on their F-bar rows, which speaks against the particle matrix. The reason is not known.
4. **T10's regression check has one row over its limit** (read): mode F, 2D bspline2, 8 threads, −10.8 % against a limit of
   10 %. Its reference is a build of 2026-11-24 and the build before was not timed beside it, so the cause is not established.
   The mode-A row is 3.4 times faster than its reference. The records of T10 also scatter by up to 81 % between repeats.
5. **Section 8 missed two tests.** Both compare bits recorded with the older matrix, and the suite found them. They are now in
   its table, and pass with that edit.
6. **The 32-cell finite element row went red once,** without an error of the engine: its driver stops after 100 s, and on a
   busy machine that cut the curve before the crossing. The test now allows 1200 s, and the row passes.
7. **The Drucker-Prager footing with F-bar still cuts steps.** `footing_mildcone_r1_al` ends at the same pressure (129.23 kPa) with 78
   failed attempts, before 89, so the terms added here were not their main cause. T1 and T2 do not cover this material. The two
   coarser rungs pass their gate. The finest, r3, is a strict expected failure (its recorded reason: a limit of the model). It was
   not finished for this amendment, so it is open whether it still fails.

### Every row

| Row | Band | Measured |
|---|---|---|
| T8 | ±3 % at 8 and 16 cells; 32 reported | `N_s` 5.6897 / 5.6658 / 5.6408, that is +2.2 / +2.5 / +2.5 %; `λ_c(3)` 1.4224 / 1.4165 / 1.4102; `λ_c(4.5)` 1.4540 / 1.4488 / 1.4441 |
| T6 | ≥ 4.47, ≤ 5 failed | 4.500 (the end of the run), 0 failed; before: 4.333, 16 failed. F-bar: point 3 above |
| T5 | `κ = 1/3` at 8 cells, ≤ 5 failed | reached, 0 failed; before: 242 failed, stop at λ = 1.3834. Not gated: 3 failed at 16 cells and 10 at 32, up to `κ = 1/4.5` |
| T3 | 1e-8 | 2.2e-9 on the blocks (the `betaK` one), 5.1e-14 with the matrix-free solver, 7.0e-14 on the three decks |
| T1 | 1e-6 | 1.1e-8 at `e` = 1e-6 h and 1.8e-8 at 1e-7 h. `reduced`, for comparison: up to 7.4e-2 |
| T2 | 1e-12; numpy 1e-13 | 1.8e-13 for `full` and for `reduced` |
| T4 | same bits; no edit outside section 8 | 44 of 44 decks (see "Threads" below); **two edits more** (point 5) |
| T7 | 1e-10; node counts | stress 3.6e-12 beside a far body and 0 in touching ones; the node counts of section 3 in all 20 runs |
| T9 | every named row red | all five, see below |
| T10 | reported | read: 3 to 3.5 iterations per step with `full` where the matrix before took 5.5 to 10 |
| T11 | 1e-12 | 5.8e-16 on 16 cases; inverted `F_1` refused |
| T12 | 1e-5, slope 1.9; T1 1e-8 | T2 to T5: 9.0e-8, 1.5e-7, 5.6e-7, 2.0e-6, slopes 2.00; T1 3.5e-10; nine step gates pass |
| T13 | refusals | as written, ProfileSPD and BandSPD |
| T14 | `C` same bits, `K` > 1e-4 | same bits; the smallest difference of `K` is 6.3e-3 |
| T15 | bits; warnings | as written. Also a pack written by the build before: it restores as `reduced`, warns, and ends on that build's bits |
| T16 | the two sets of section 3 | equal; displacement and pressure nodes 40 and 24 (gimp), 45 and 29 (bspline2) |

### The mutants (T9)

Codes 21 to 25, built on the same engine sources. The normal build passes 100 tests of the gate file and skips 6 (the long rows, and T4
without a base build). A floor in `Ladruno_scripts/mutation_gate.py` sits just under the kills over 106, so it also holds for a run
with those six. T2 comes before T1 in the same test and hides it, so T1 was also measured alone.

| Mutant | Red | Floor | T1 alone | T5 at 8 cells |
|---|---|---|---|---|
| `MATGEO` | 55: T1/T2 50, T14 4, T6 (4.333, 16 failed) | 0.52 | red on every row, 8.9e-4 to 7.4e-2 | **red**: 242 failed, stop at λ = 1.3834 |
| `MATMID` | 50: T1/T2 | 0.47 | red at the finite step only, 1.1e-5 to 1.7e-4 | passes, 0 failed |
| `MATFBAR` | 24: the F-bar rows of T1/T2 | 0.22 | red on every F-bar row, 2.8e-4 to 1.0e-2 | passes, 0 failed |
| `MCUTGLOBAL` | 24: T7 20, T16 4 | 0.22 | passes | passes, 0 failed |
| `MCUTLOCAL` | 11: T7 8, T16 3 | 0.10 | passes | passes, 0 failed |

Why the others survive:

- **T3 under `MATGEO`:** `full` and `reduced` are then the same matrix, so it compares that matrix with itself.
- **T6 under `MATMID` and `MATFBAR`:** the missing terms are too small to cost a step there. The F-bar cut stops at 4.10 with the
  `MATFBAR` terms too, so an error of that size in the matrix does not move the stop.
- **T7 and T16 under the three matrix mutants; T1 to T6 and T14 under the two cut-off mutants:** each concerns the other subject. The
  decks of the second group have equal masses, where all the rules give the same nodes.
- **`MCUTLOCAL`, 12 rows of T7 and one of T16:** the bodies apart (no foreign particle in reach), the touching ones with gimp,
  and T16 with gimp and 0.3 times the density. There its rule gives the nodes of section 3.
- **Everything else** does not run the mutated line: the criterion, the oracle, the kernel compiled alone (T11), the refusals (T13),
  the restart (T15).

**What each cut-off mutant does.** The code compares the two cut-offs separately, and the mutants do not treat them alike:

| | Displacement | Pressure |
|---|---|---|
| Section 3 | weights against `c_m` | weights of the two-phase particles against `c_p` |
| `MCUTGLOBAL` | nodal mass against `c_m` times the heaviest particle of the model: the rule before | two-phase nodal mass against `c_p` times the heaviest particle of the model: the rule before |
| `MCUTLOCAL` | nodal mass against `c_m` times the heaviest particle in reach: the rule of the first brief | **not local**: the same line as `MCUTGLOBAL`, inside its own displacement set |

Active nodes that follow (all as the numpy form of each rule gives them):

| Deck | Section 3 | `MCUTGLOBAL` | `MCUTLOCAL` |
|---|---|---|---|
| T7 apart, ratio 4.4, gimp / bspline2 | 70 / 78 | 65 / 68 | 70 / 78 |
| T7 touching, ratio 4.4, gimp / bspline2 | 40 / 45 | 38 / 43 | 40 / 44 |
| T7 touching, ratio 0.3, gimp / bspline2 | 40 / 45 | 38 / 38 | 40 / 44 |
| T7 particle size, gimp / bspline2 | 38 / 50 | 35 / 45 | 37 / 48 |
| T16 displacement, ratio 0.3, gimp / bspline2 | 40 / 45 | 38 / 38 | 40 / 44 |
| T16 displacement, ratio 4, gimp / bspline2 | 40 / 45 | 38 / 43 | 40 / 44 |
| T16 pressure, ratio 0.3, gimp / bspline2 | 24 / 29 | 24 / 29 | 24 / 29 |
| T16 pressure, ratio 4, gimp / bspline2 | 24 / 29 | 21 / 21 | 21 / 21 |

One missing node is enough to spoil the answer: in T7 the stress is then off by 17 to 85 % (`MCUTGLOBAL`) and by 23 to 63 %
(`MCUTLOCAL`, on the rows it turns red). Two limits follow. The pressure cut-off is only tested by the ratio of 4: at 0.3 the old
rule gives the same pressure nodes. And no mutant puts a local rule on the pressure, or breaks one cut-off alone. T16 checks the two
sets separately, and in the gimp row at ratio 4 the pressure set is the only one that `MCUTLOCAL` changes.

### An existing case that moved

`plate_hole_dw050` goes from 7588 to 7597 active nodes, as section 3 predicted, and stays inside its 5 % band: the peak stress is
2.196 (+1.7 % of 2.16), before 2.251 (+4.2 %). The cut-off does this, not the matrix: `reduced` gives 2.196 too, and
`MCUTGLOBAL` gives 7588 nodes and 2.251 under both settings.

### The "67 failed attempts" of sections 2.9 and 4

The count of the gate is 242 on the build before: 56 halvings, a stop at λ = 1.3834, where the step falls under its limit. The
67 came from a review script with a limit on the run time. Its log ends after 103 s, at λ = 1.382, with 67 failed and 8 relaxed
tries. The same ladder without that limit passes through exactly that state (λ = 1.3818, 67 failed, 8 relaxed) and goes on.

### Threads

T4 compares two builds at one thread. Seven of its 44 decks change their bits with the number of MKL threads: the four 3D
bspline2 blocks, `cantilever_qs_r1`, `restart_footing` and `recorder_sync_cantilever`. At a fixed number, runs repeat and the two
builds agree on all 44, also at the default number. The timing decks of T10 are different: they use Pardiso, which with several
threads does not repeat. Two runs of the build before took 25 and 31 iterations in the same step.

## Amendment 3 (2026-12-23): the independent review of the code

The review found no blocking defect and five smaller ones. The rows are in `tests/test_ladruno_mpm_tangent_reports.py`, a file of
its own because the floors of the mutants are shares of the gate file's tests. No band was changed.

| | Finding | Ruling |
|---|---|---|
| F1 | `reactions -rayleigh` uses the `full` matrix, the residual the `reduced` one (2.7) | The element overrides `addResistingForceToNodalReaction` and takes `reduced` for the damping force. The override answers `false` to `ladrunoThreadSafeReaction` (`Element.h`). |
| F2 | "The converged answer does not depend on it" holds only for the same accepted steps | The guide, the refusal and the command's header say so and name `mpm info dtHistory`. 2.5, 2.6 and T3 here too. |
| F3 | Five mode-A messages speak of a node's mass below the cut-off; the rule compares weights (section 3) | They say weight. The texts of mode F and route S stay: there the rule is on masses. |
| F4 | An older pack saved under `kinematics small` warns about `mpm tangent`, which has no effect there | Only the part that applies is printed (section 6). |
| F5 | Both refusals advise Mumps. MPM is refused in the parallel builds, and the sequential build answers `unknown system type Mumps` | Mumps leaves both messages. |

**F1 is not finished by that ruling for a two-phase body.** The base class multiplies the velocities and pressure rates by
the whole matrix `[K, -Q; 0, H]`, so `-rayleigh` also reports `-betaK Q ṗ`, and `betaK H ṗ` at the pressure unknowns. The
residual has `betaK K v` alone (`getDamp`). On the two blocks of the row the report is 71 % (gimp) and 58 % (bspline2) away from
the damping force in the residual, under both settings and also on the build before WP-318, so the defect is older than this work.
With the flag alone both settings report the same wrong force. The element answer `dampingForces` has it too
(Amendment 4, P2). For one phase the older value is right, to 1e-13. The row asks for the force of the residual in both cases, taken by hand from the matrix of
2.4 and checked against `-dynamic` minus static minus inertia.

**F2 in numbers.** A block pushed sideways by 0.8 `h` in 8 steps, `mode implicit`: `reduced` cuts two of them and takes 12, `full`
takes 8, and the stresses differ by 3.7 %. `full` on the 12 steps of `reduced` gives the stresses of `reduced` to 4e-12.

**T1 on Drucker-Prager.** T1 covered elastic and J2 only. New: a non-associated `DruckerPrager` on its cone, 2D and 3D, gimp and
bspline2, F-bar off and on, 10 to 45 particles plastic in the trial state and none at the apex. The error is at most 1.6e-8 (band
1e-6); `reduced` gives 1.7e-2 to 7.1e-2. At the apex the material's exact tangent is zero, and the code returns 1e-3 of the elastic matrix
on purpose (`DruckerPrager.cpp`, ADR-95), so `tangentCheck` shows an error of order 1 there under every setting (measured: `full` 0.4 to
0.6, `reduced` 0.9 to 1.2, `kinematics small` 1.0 to 1.6), and that is no defect of WP-318.

**Before the engine change** 22 of the 35 rows fail on the build of `b3de02cfa`, each for the reason above: F1 12, F2 1, F3 5, F4 2, F5 2.
The 13 that pass are the one-phase F1 rows under `reduced`, the two F4 rows under hypo and the eight of T1.

## Amendment 4 (2026-12-23): why MPM reads 2.5 % above the reference in T8, and four rulings

### T8 compares two different slopes

**This is a diagnosis made after the numbers were known. It is not a gate.** T8, its band, its reference and the rule of section 1 stay
as registered. No number below was used to change them.

The reference keeps its original geometry; MPM moves its slope, and a slope that has settled carries more. Four curves
separate this from the error of MPM, all read by section 1's rule (`N_s = 4 λ_c(3)`; the percentage compares MPM with the
finite element value above it):

| geometry | model | 8 cells | 16 cells | 32 cells |
|---|---|---|---|---|
| original | finite elements: T8's reference | 5.5657 | 5.5256 | 5.5041 |
| original | MPM, `E` × 1000 | 5.5417 (−0.43 %) | 5.5140 (−0.21 %) | 5.4980 (−0.11 %) |
| moving | finite elements with the kinematics of the MPM point | 5.7192 | 5.6821 | 5.6605 |
| moving | MPM: the run of T8 | 5.6897 (−0.52 %) | 5.6658 (−0.29 %) | 5.6408 (−0.35 %) |
| both | what T8 reads: the last row against the first | +2.2 % | +2.5 % | +2.5 % |

- **Original geometry.** With `E` × 1000 the displacements at collapse are 1000 times smaller, so nothing moves, and the collapse
  load does not depend on `E`. MPM is then *below* the finite element value, and the difference halves with each refinement.
- **Moving geometry.** The finite element model has 4-node elements with the force of 2.1 (F-bar, von Mises on the Cauchy stress)
  and the matrix of 2.2, and each step starts from the moved nodes. The same elements with `E` × 1000 give 5.5578 / 5.5216 / 5.5022,
  so **the moving geometry alone raises `N_s` by 2.9 % at 8, 16 and 32 cells**: refinement does not remove it. It falls as `1/E` (2.9, 0.94 and
  0.28 % for `E` times 1, 3 and 10, at 8 cells), as an effect of the displacements must.
- **What is not explained.** On the moving geometry MPM is 0.52 / 0.29 / 0.35 % low, and the last step does not close. At 32 cells
  0.2 to 0.3 % is not attributed. It is as small as what the step length changes: with steps of 0.002 in place of 0.01 the
  first two are 0.58 and 0.46 %.

What follows for T8:

1. **It passes partly because two errors have opposite signs.** Against this reference an MPM without any error would read +2.8 %, so
   the reference alone uses almost all of the 3 % band. MPM's own error, −0.3 to −0.5 %, brings the reading down to +2.2 to +2.5 %. A
   change that makes MPM better moves T8 towards the edge of its band, not away from it.
2. **It is not evidence of convergence.** The difference that does not fall from 8 to 32 cells (Amendment 2) belongs to the reference.
   The convergence is in the rows with the original geometry.
3. **The curve is not flat for the same reason.** From `α = 3` to 4.5 the moving finite element slope rises by 2.6 % and MPM by 2.2 to
   2.4 %; with the original geometry both rise by less than 0.1 %.
4. The owner may register a like-with-like reference: MPM with `E` × 1000 against the stored curves, or the moving finite element
   values. That needs its own band, fixed before the runs it will judge. Nothing is registered here. *Still open on 2026-12-25: the owner did not rule on it.*

**`mpm kinematics small` is not a way to keep the original geometry.** It leaves the rotation and the volume change out of the stress update,
but the particles still move and each step starts from where they are. The slope of T8 under `small` gives 5.7161 at 8 cells
(+2.7 % against the reference), and a particle has moved by 0.49 m at its end. With F-bar even one single step from the unloaded state
depends on `E` (5.686, and 5.514 with `E` × 1000), because the volume ratio of F-bar is not linear in the displacements.

**Two checks of the finite element model.** Its Gauss points have the force and the matrix of `tests/mpm_modea_tangent_reference.py`
to 2e-15, and its assembled matrix is the derivative of its force to 2e-9 (`tests/test_mpm_slope_collapse_moving.py`). An element
of the binary, `LadrunoQuad -formulation bbar -geom finite` with `LogStrain2D`, also moves its geometry; it gives 5.7477 at 8 cells. It
puts von Mises on the Kirchhoff stress, and with that choice the model here gives 5.7461.

**How to repeat it:** `python tests/mpm_slope_collapse_moving.py --cells 8 16 32`. On the build of `3fbd6f716` it gives every value of
the table; the 32-cell curves take about 10 minutes each. With `E` × 1000 the MPM steps are 0.002 long near collapse, because the
curve bends sharply there: steps of 0.01 read 0.2 % less at 8 cells. Of the other numbers, the 16-cell value with the shorter
steps on the moving geometry is read from the record of the first diagnosis; the rest was run again.

### Rulings

| | Subject | Ruling |
|---|---|---|
| P1 | `reactions -rayleigh` of a two-phase body (Amendment 3, F1) | It reports the damping force of the residual, `(alphaM M + betaK K) v`, and nothing at a pressure unknown. |
| P2 | `eleResponse <ele> dampingForces` and `inertialForces` of a two-phase body | `dampingForces` is the same force. On the build of `3fbd6f716` it is off by 29 % (gimp) and 41 % (bspline2) of the largest element damping force. `inertialForces` is `dynamicForces` minus `forces` minus `dampingForces`, so it carries the same error: on the gimp block it is off by 310 times the inertia. At a pressure unknown `dampingForces` is zero, and `inertialForces` stays the rest of `dynamicForces`: the storage and coupling rates, no inertia. |
| P3 | A pack older than version 10, saved under `kinematics small` | It restores `full` (section 6). A hypo pack restores `reduced` with the warning, as before. |
| P4 | `ladrunoThreadSafeReaction` of the particle element | It stays `false`, as `Element.h` asks of an element with its own `addResistingForceToNodalReaction`. The cost: with a large mode-A model a reaction recorder leaves the threaded loop. |

The rows for P2 and P3 are in `tests/test_ladruno_mpm_tangent_reports.py`. **Before the engine change** 13 of its 61 rows fail on the build of
`3fbd6f716`: the 12 two-phase rows of P2 (both answers, both settings, three decks, one of them with `alphaM`) and the `small` row of P3.
The one-phase rows of P2 and the hypo row of P3 pass on it.
