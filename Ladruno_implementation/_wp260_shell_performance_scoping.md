---
title: "Scoping: performance of nonlinear layered RC shells"
project: Ladruno
type: scoping note (no code; nothing under SRC/ was changed)
status: "scoped 2026-12-21; order chosen by the owner: clock first, then the plane-stress kernel"
program_issue: "#1156"
related:
  - "[[260_ladruno_solver_acceleration_adr]]"
  - "[[_wp260_orchestration_plan]] (260i LadrunoImplexAlgo, 260k LadrunoGPStore, 260p matrix-free)"
  - "[[192_ladruno_threaded_element_loops_adr]]"
  - "PR #1334 (WP-308, draft): ASDShellQ4 + LayeredShell, bit-identical speed-up"
updated: 2026-12-21
---

# Performance of nonlinear layered RC shells

> [!summary] The short version
> 1. **The wall deck needs about 10 iterations per step because of the IMPL-EX clock, not because of
>    a wrong tangent.** `ASDConcrete3D -implex` scales its damage extrapolation by
>    `dtime_n / dtime_n_commit`, and `dtime_n` is `ops_Dt`. Under `DisplacementControl` that is the
>    load-factor increment, which changes at every iteration. Holding the ratio at 1 gives
>    **2 iterations at every step** and makes the step 1.8-2.1x faster (measured).
> 2. With that fixed, half of the 1-thread step is the concrete law, and most of that is avoidable:
>    a nested plane-stress Newton that has an exact closed form, and 57 crack planes where plane
>    stress can reach 9.
> 3. The whole sequence is estimated at about **8x at 1 thread and 6x at 8 threads** on the
>    3,360-shell wall.
> 4. SIMD batching, matrix-free, GPU and a cache-layout change alone do not lead. Each has a low ceiling once 1 and 2 are done.

Every number below is marked **[M]** measured, **[E]** estimated from measurements, or **[C]** read
from the code. Timings come from one busy Windows laptop (Ryzen AI 7 PRO 350), where the same run
repeated on the same day moved by 12 % (2,841 and 2,509 ms/step), unless they say **cluster**: one
quiet, exclusive Linux node, median of 3 runs (PR #1407, `results/full_ae0ecd659_linux/`). The cluster
ran the decks as they are, so every cluster number with the ratio held is an estimate.

## 1. What was measured

- Decks: `d6a_shell_asdq4` and `d6b_shell_nldkgq` (`Ladruno_scripts/wp260_profiles/decks.py`), C++ of
  `ae0ecd659`. PR #1334 is **not** in that binary.
- Sizes: S = 400 shells, L = 3,360, XL = 13,440 (112 x 120, added for this note only).
- "Held" means `setParameter -val 1.0 ... dTime` and `dTimeCommit` after the axial preload. No C++ change.
- S runs are 17 steps with MKL on one thread. L and XL profiles skip the first step, then take 8 and 4-5 steps.
- 1-thread profiles use `-deep`; 8-thread profiles are coarse.

## 2. Why an IMPL-EX step takes 10 iterations

**Mechanism [C].** In an IMPL-EX pass the split `PT` and factor `R` are the committed ones and both
damages come from extrapolated strains, so stress is affine in strain and the secant `C = W C0` is
its exact tangent. One thing breaks this: `time_factor = dtime_n / dtime_n_commit`
(`ASDConcrete3DMaterial::compute`). `Domain::applyLoad` sets `ops_Dt = lambda - lambda_committed`, and
`DisplacementControl::update` calls it with a new lambda every iteration. The law then changes
between iterations, and no element tangent contains that term.

**Test [M].** S, 17 steps, 1 thread:

| Variant | Iterations | Wall time |
|---|---:|---:|
| `ASDShellQ4`, deck as is | 147 | 10.8 s |
| `ASDShellQ4`, ratio held | **34** (2 at every step) | **5.1 s** |
| as is, plain Newton | 271, then fails at step 17 | 38.1 s |
| ratio held, plain Newton | 34 | 5.6 s |
| ratio held, plain Newton, residual test (1 N) | **17** (1 at every step) | 4.4 s |
| as is, elastic rebar | 148 | 10.3 s |
| ratio held, elastic rebar | 34 | 5.1 s |
| `ShellNLDKGQ`, deck as is | 148 | 10.7 s |
| `ShellNLDKGQ`, ratio held | 48 (2-3 per step) | 6.8 s |

So the rebar law, `-drillingNL`, the crack planes and the condensation are not the cause. The
hypothesis in the brief (an inconsistent tangent) is rejected: the tangent is exact for a fixed ratio.

**Effect on the answer [M].** Base shear, S:

| Comparison | Largest difference | At the last step |
|---|---:|---:|
| held vs as is, deck step (0.25 mm) | 2.8 % | -2.5 % |
| held vs as is, step / 4 | 1.4 % | -0.1 % |
| as is, deck step, vs held at step / 8 | 15.4 % | +14.4 % |
| held, deck step, vs held at step / 8 | 13.8 % | +11.6 % |

The two variants approach each other as the step shrinks. Step-size error is about five times larger
than the difference between them, and it is not converged at step / 8. The time saved by the clock is
better spent on smaller steps: at step / 4 the held run took 22 s and the deck as is took 64 s.

**Who gains.** Analyses whose lambda moves inside the step: `DisplacementControl` and arc-length.
Transient runs have a fixed step and are not affected **[C]**. The building in PR #1334 already
runs at 2 iterations per step, so it may gain nothing here (open question 1).

**Known pattern.** WP-217 fixed the same defect in four hinge materials with `LadrunoImplexClock`
(`step` = ratio 1, `pseudo` = ratio latched at the first trial), and WP-291 extended it to `LadrunoHS`.
Still on the raw ratio **[C]**: `ASDConcrete3D`, `ASDConcrete1D`, `ASDSteel1D`, `LadrunoRCConcrete`,
`LadrunoRCFiniteStrain`. `LadrunoConcrete3D` also reads `ops_Dt`; it belongs to another session.

**Why the `setParameter` workaround is not enough.** It also freezes the `dtime_n` used by the
viscosity `eta`; a ratio of 1 is wrong after a cut-back; and in PR #1334 any `setParameter` switches
the section cache off for good.

## 3. Where the time goes

L, `ASDShellQ4`, ms per step **[M]**:

| Phase | As is, 1 thread | Held, 1 thread | Share of held |
|---|---:|---:|---:|
| element update | 1,867 | 689 | 27 % |
| element commit | 716 | 703 | 28 % |
| element tangent | 460 | 461 | 18 % |
| element residual | 833 | 330 | 13 % |
| factorization | 236 | 218 | 9 % |
| triangular solves | about 290 | about 96 | 4 % |
| **step** | **4,431** | **2,509** | |

At 8 threads the step goes from 1,353 to 692 ms. Iterations over the 8 steps: 54 to 16.

**Cluster, L, ratio not held [M]** (10 steps, 8.3 update passes per step):

| Phase, `ASDShellQ4` | ms per step, 1 thread | Share | us per element and call | Laptop, us per element and call |
|---|---:|---:|---:|---:|
| element update | 947 | 44 % | 34 | 65-72 |
| element residual | 623 | 29 % | 22 | 32 |
| element tangent | 173 | 8 % | 26 | 67-70 |
| element commit | 150 | 7 % | **45** | **209-218** |
| triangular solves | 162 | 7 % | | |
| factorization | 103 | 5 % | | |
| **step** | **2,168** | | | |

At 8 threads the step is 472 ms (4.6x) and commit is 5.3x faster, so commit is threaded. Holding the
ratio should give about 1,050 ms at 1 thread and 220 ms at 8, 2.1x in both cases, with update 33 %,
residual 22 %, tangent 17 %, **commit 14 %** and the solver 15 % at 1 thread **[E]**.

**Why commit is so slow on Windows.** Commit is about 5 times slower on the laptop, the other phases
1.5 to 3 times. The crack-plane smoothing loop calls `std::pow(x, 2)` three times per plane. Timed
alone on the laptop with the fork's compiler, one pass over 57 planes takes 5.8 us as written, 2.3 us
with `x*x`, and 1.0 us with only the one exponential that PR #1334 keeps **[M]**. The whole commit costs
11 us per concrete point there and 2.2 us on the cluster. So `pow` accounts for a good part of the gap, not
all of it; how many points run the loop per step was not counted. With MSVC `pow(x, 2)` differs from
`x*x` in 0.04 % of the values tried, so the replacement is not strictly byte-identical on Windows.

**Passes per held step [M].** Update 3, residual 3, tangent 2, factorization 2, commit 1.
`DisplacementControl::newStep` forms and factors a tangent, and the algorithm then forms and factors
another. The first one is built with the *previous* step's damage, because the commit does not refresh
`C` **[C]**.

**Evaluations per layer [C].**
- Update: `PlaneStressMaterial::setTrialStrain` runs a Newton loop on the three out-of-plane
  strains. It tests the residual after each 3D evaluation, so a cracked or strained point needs at
  least 2 evaluations per update, each with a full 6x6 `W C0`.
- Tangent and residual do not re-evaluate the law under `ASDShellQ4`. They re-read all 9 layers and
  repeat the layer-to-section sum: up to 4 times per state (PR #1334 caches this).
- `ShellNLDKGQ` has no `update()`. It calls `setTrialSectionDeformation` inside
  `formResidAndTangent`, so every residual **and** every tangent re-evaluates all layers.

**Constitutive work against overhead [M].** The concrete layers were replaced by native elastic plane
stress (S, 1 thread, per element):

| Call | With concrete | Elastic layers | Concrete part |
|---|---:|---:|---:|
| update | 80 us | 14 us | 83 % |
| tangent | 76 us | 71 us | 6 % |
| residual | 33 us | 24 us | 26 % |
| commit | 233 us | 6 us | 97 % |

The tangent is element and section arithmetic, not material. The concrete law costs about 18 us per
point per step at L (551 ms in update and 683 ms in commit, for 67,200 points).

**What commit does [C].** One implicit evaluation per point: a 3x3 eigenproblem, two closest-plane
searches, and a smoothing loop over `n = 57` crack planes (`-crackPlanes 4 4 45`), with one `acos`,
three `exp` and three `pow` each. In plane stress the principal directions are in the plane or normal
to it, which leaves 8 + 1 reachable planes. The IMPL-EX pass also copies and extrapolates all
57 + 57 plane strains and then reads one of each.

**Solver share [M], ratio held.** 7 % at S (1 thread), 13 % at L (1 thread), 17 % at L (8 threads),
21 % at XL (8 threads).

**CPU cache [M].** Microseconds per element and call, ratio held, one pinned core, median of 5 runs. The
9-shell wall needs about 1.5 MB; the machine has 1 MB of L2 per core and 16 MB of shared L3:

| Call | 9 shells | 1,600 shells | Saved in cache |
|---|---:|---:|---:|
| update | 48 | 66 | 27 % |
| residual | 20 | 32 | 39 % |
| tangent | 59 | 73 | 19 % |
| commit | 198 | 218 | 9 % |

Weighted by the shares above, cache misses are about 18 % of the step at 1 thread **[E]**. The small walls
are noisy (update at 9 shells ranged from 36 to 55 us). The cost is flat from 100 shells up. The effect at
8 threads, where the cores share L3 and memory bandwidth, was not measured.

The data is large and scattered: the process grows by 171 KB per shell, of which about 5.8 KB per concrete
point **[M]**. Each point owns six 57-entry crack-plane vectors (2.7 KB), its own copy of both hardening
laws, and a separate heap block for every `Vector` and `Matrix` member **[C]**.

## 4. How fast the concrete law could be

Two scratch checks, neither of them OpenSees code:

- **The condensation is redundant.** Over 20,000 random states, the condensed 3D tangent and
  `W_2D * C0_plane-stress` agree to 2.6e-16 (relative to E). Exception: when an in-plane principal
  stress is also zero (exact uniaxial stress) the eigenvectors are not unique and the 3D split can
  pick a tilted one, so results there can differ.
- **A plane-stress kernel** with the same steps (2x2 split, both laws, 9 planes with smoothing, next
  secant) took 0.31 us per point per step, plus 0.012 us per evaluation inside the step, on
  67,200 points of which 64 % were cracked **[M]**. It leaves out diagnostics, recorder outputs and
  guards. This note plans on **1 us [E]**, against 18 us today. Its state is 0.5 KB per point in one
  contiguous block, about 11 times smaller than today, and the 67,200 points (34 MB) did not fit in
  cache, so the timing already includes misses.

## 5. Ranked ideas

Ceiling = the speed-up if the targeted work cost nothing, with the clock already fixed, on L, from
the laptop profiles.
Gains of items 1 to 4 multiply in the order listed, so a gain can exceed the ceiling in its own row:
after item 3 the passes that item 4 removes are a larger share of the step.

| # | Idea | Targets | Ceiling 1T / 8T | Realistic gain | Effort | Results |
|---|---|---|---|---|---|---|
| 1 | IMPL-EX clock | extra iterations | none for other analyses | **1.8x / 2.0x [M]** at L | small | path changes: opt-in |
| 2 | Land PR #1334 | element loops, 87 % at 1T | 7.7x / not measured | 1.5x at 1T, 1.14x at 24T (its own building) [M] | review | byte-identical |
| 3 | Plane-stress concrete kernel | concrete law, 49 % at 1T, about 41 % at 8T | 2.0x / 1.7x | 1.7x at 1T [E] | medium | equal within tolerance |
| 4 | One pass per step (260i) | 2 updates, 1 residual, 1 tangent, 1 factorization | 1.6x / 1.6x | 1.7x at 1T after 3 [E] | medium to large | equal within tolerance |
| 5 | Thread `ShellNLDKGQ` | its element loops and commit, about 95 % at 8T | about 20x at 8T | 3-4x at 8T, that element only [E] | medium | byte-identical expected |
| 6 | Crack planes: extrapolate one, smooth 9 | part of commit and update | inside 3 | not estimated | small | first half byte-identical; second to be tested |
| 7 | Elastic fast path for uncracked points | concrete law | inside 3 | not estimated | small | byte-identical possible |
| 8 | SIMD batching of layers (260k) | concrete law after 3 | 1.07x (1.13x after 4) | not worth it | large | tolerance |
| 9 | Matrix-free operator (260p, PR #1288) | factorization, solves, tangent | 1.6x at XL, 8T, if Krylov were free | likely a loss | large | tolerance |
| 10 | GPU | as 8 and 9 | same limits | not before 4 | very large | tolerance |
| 11 | Cache layout alone (same law, compact state) | cache misses, about 18 % at 1T | 1.2x / not measured | below 1.2x [E] | medium | byte-identical possible |

**Projection for L [E].** ms per step at 1 thread: 4,431 as is, 2,509 after 1, about 1,660 after 2,
about 980 after 3, about 560 after 4: about 8x. At 8 threads: 1,353 as is, 692 after 1, about 220
after 4: about 6x. The estimate applies PR #1334's per-phase gains from its own building to this
wall, takes 1 us per point for the kernel, and 4.5x for 8 threads on the element loops.

**What the cluster changes [E].** The order stays. The clock gains the same or slightly more (2.1x). Items 2
and 3 gain less on Linux, because commit is cheap there: with 80 % of update taken as concrete (the
laptop split), the concrete law is about 40 % of the held step instead of 49 %, and item 3 gives about
1.5x if applied straight after the clock. The complete sequence gives about 7x at 1 thread there. Item 6
is worth less on Linux.

### Notes per idea

**1. Clock.** *Implemented, opt-in, as `-implexClock step`: the three ASD materials in PR #1413 (WP-260r), the two RC
materials in PR #1493 (WP-260r2). `pseudo` was dropped (#1488).* The RC materials gain only with `-dualTangent` and plain
Newton (12 steps of a 36-shell wall: 114 -> 45 iterations), and need up to 6 iterations per step, not 2.
Without the flag the result stays byte-identical. A model reaches 2 iterations only when *every* IMPL-EX
material in it uses the clock and is linear for a frozen extrapolation. *Risk:* `step` is exact only for
uniform steps of the control variable.
*Cheapest test:* already done, by `setParameter`.

**2. PR #1334.** It speeds up what 3 and 4 leave behind: tangent -51 %, residual -39 %, commit -48 %
and update -21 % per call on its building. It is 94 commits behind `ladruno`, so it needs a refresh.
*Cheapest test:* run `d6a` on its build.

**3. Plane-stress kernel.** `ASDConcrete3D::getCopy("PlaneStress")` returns the generic
`PlaneStressMaterial` wrapper today. An opt-in native plane-stress view would replace the wrapper,
the inner Newton and the 57 planes. Since the law is affine inside an IMPL-EX step, it can store
`(sigma0, C)` once per step and evaluate in nine multiplications. The `NDMaterial` interface does not
change. The implicit law keeps the present path. *Risk:* round-off differences feed crack selection
in a softening wall, so equality must be judged on response curves, with MKL on one thread.
*Cheapest test:* a point-level driver that compares the kernel with the wrapper over random and
cyclic plane-stress histories, including the uniaxial case.

**4. One pass per step.** The law is affine, so after latching the new damage one tangent, one
factorization, one solve pair and one residual check are enough. This is `LadrunoImplexAlgo` (260i),
which needs materials to publish the new step's secant before the first solve. The layered section can
then fold all concrete layers into a constant part plus an 8x8 matrix per step; that is the
form of batching that pays. Rebar that yields still needs more passes: over 17 steps the
3,360-shell wall takes up to 6 iterations with the clock, and 2 at every step with elastic bars
(measured in PR #1413).
*Cheapest test:* the residual test above: 1 iteration per step, 5.1 to 4.4 s at S.

**5. `ShellNLDKGQ`.** `static` appears on 150 lines of its `.cpp` and 11 of its header; each must be
audited. An `update()` that evaluates once and caches would also remove 2-3 evaluations per step at any thread
count. Only worth doing if production models need this element (open question 3).

**8. Batching.** After 3 the concrete is about 7 % of the step. Structure-of-arrays storage would
also need the crack-state branches turned into masks, and would bypass the per-object `NDMaterial`
state that recorders and `sendSelf` use.

**9. Matrix-free.** Shell meshes are surfaces, so their factors stay sparse: at 13,440 shells the
factorization is 12 % of the step. Thin-shell bending plus cracked concrete is badly
conditioned, and `260p` itself excludes quasi-static heterogeneous RC without a real preconditioner.
Dropping one of the two factorizations (idea 4) takes half of that share with no Krylov solver.
*Test that would reopen it:* a 3D-frame-and-wall building where factorization exceeds half the step
after 4.

**11. Cache layout.** Not worth a package of its own: item 3 brings most of it, by cutting the
crack planes from 57 to 9 and keeping the point in one block. The hardening laws should be shared
between points of equal characteristic length instead of copied. If item 3 is rejected, this is the
fallback. *Cheapest test:* repeat the table above at 8 threads on the cluster node.

**Tangent reuse does not pay here [M].** Driving S with an imposed displacement under `LoadControl`
(a uniform step, no clock problem), KrylovNewton with the deck's reuse settings needed 145 iterations
and 8.7 s; plain Newton needed 51 and 5.9 s. A factorization costs 8 ms at S; an extra
iteration costs about 45 ms of element work.

## 6. Other shells on the same wall

Same mesh, section, loading and held ratio; only the element changes **[M]**:

| Element | S, 17 steps, 1 thread | L, 8 threads | Threaded loops |
|---|---:|---:|---|
| `ASDShellQ4` | 5.1 s | **0.71 s/step** | yes |
| `ShellMITC4` | 5.0 s | 2.2 s/step | no |
| `ShellDKGQ` | 6.2 s | 2.4 s/step | no |
| `ShellNLDKGQ` | 6.9 s | 2.7 s/step | no |

Cluster, L, ratio **not** held **[M]**: `ASDShellQ4` 21.7 s at 1 thread and 4.7 s at 8; `ShellNLDKGQ`
18.3 s and 16.6 s. So at 1 thread `ShellNLDKGQ` is 16 % faster there, and at 8 threads `ASDShellQ4` is
3.5 times faster. With the ratio held `ShellNLDKGQ` needs 3 iterations where `ASDShellQ4` needs 2, and
the 1-thread order should reverse, to about 1,050 against 1,200 ms per step **[E]**.

On the laptop at 1 thread `ASDShellQ4` and `ShellMITC4` are level. At 8 threads `ASDShellQ4` is 3-4x faster, because
it is the only shell in `SRC/element/shell` that opts in to the threaded loops **[C]**. The elements
also differ in formulation and in base shear by several per cent, so this compares cost, not accuracy.

## 7. Recommended sequence

No WP ids are claimed here.

1. **Clock** for `ASDConcrete3D`, `ASDConcrete1D`, `ASDSteel1D` first (vanilla files, opt-in), then the
   two RC materials. Gate: byte-identical without the flag; 2 iterations per step on `d6a` with it.
   Then give `d6a` and `d6b` the flag, or their table row ranks the clock and not the shells.
2. **Refresh and land PR #1334**, re-timed on `d6a`.
3. **Plane-stress kernel** for `ASDConcrete3D -implex`. Gate: point-level agreement, then wall and
   building response curves.
4. **One pass per step** (260i), including the folded layer sum in the section.
5. **`ShellNLDKGQ` threading**, only on demand.

Re-profile after 3. The solver should then be about a third of the step, and that is the time to look
at reusing factors across steps.

## 8. Open decisions for the owner

1. How are the production pushovers driven? Item 1 only helps where lambda moves inside the step.
2. ~~Clock default.~~ **Decided by the owner, 2026-12-21: opt-in.** Without the flag, results stay
   byte-identical.
3. Is `ShellNLDKGQ` used in production? If not, drop item 5.
4. Is "equal within tolerance" acceptable for the plane-stress kernel, and on which quantity and
   limit?
5. May the deck step be cut? At the present step the base shear at the last step is 12 % (held) to 14 %
   (as is) above the step / 8 run.
6. D3 (GPU) can stay open; nothing here depends on it.

## 9. Limits of this study

- One wall, monotonic push, one mesh family. Held-ratio runs exist on the laptop only. No cyclic run and no building.
- Round-off alone moves the base shear of this wall by up to 0.5 % (issue #1415), so no comparison of two
  builds can be tighter than that. WP-260s found the source: the shell option `-drillingNL`, not the concrete.
- The gains of items 3 and 4 are projections. PR #1334 was not re-timed here.
- The evaluation counts in section 3 are read from the code, not counted at run time.
- Scripts used (run driver, profile reader, both scratch kernels) are kept outside the repository, in
  the shared notes of the session group.
