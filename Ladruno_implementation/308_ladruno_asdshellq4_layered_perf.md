---
title: "WP-308 — ASDShellQ4 on LayeredShell sections: state determination made faster, bit-identical"
project: Ladruno
type: performance work package (element state determination)
status: "implemented, draft PR #1334 — not merged; production model bit-identical at 00e2ace96 (2026-12-16), not repeated since"
priority: high
owner: nmora
related:
  - "[[192_ladruno_threaded_element_loops_adr]] (WP-192: the threaded element loops and the thread_local scratch this WP replaces in LayeredShellFiberSection)"
  - "[[196_ladruno_commit_phase_cost_adr]] (WP-196: commit-phase profiling, the format of this document)"
  - "[[40_ladruno_performance_adr]] (profiler first)"
  - "WP-216 quirk (ASDShellQ4 call-history round-off), LadrunoMassCache.h (the mass-guard idea)"
tags: [performance, shell, asdshellq4, layeredshell, asdconcrete3d, wp-308]
updated: 2026-12-25
---

# WP-308 — ASDShellQ4 on LayeredShell sections

> [!summary] The short version
> On a production RC-wall building (OZIEL push: 34 599 nodes, 21 230 `ASDShellQ4`
> on 10-layer `LayeredShell` sections of `PlateFromPlaneStress(ASDConcrete3D -implex
> -crackPlanes 4 4 45)` + `PlateRebar(ASDSteel1D)`, Rayleigh `betaKc`, 2 Newton
> iterations per step), the element state determination (with the element commit) was ~80 % of a 1-thread step.
> Two change sets, **every nodal displacement bitwise identical** to the
> unmodified build (same pseudo-times, same iteration counts):
>
> 1. **cache what is asked twice** — the section's stress resultant and tangent for the
>    current trial state (the element asks for them in the residual, the tangent, the
>    `-drillingNL` reference and the `betaKc` refresh); the element's lumped mass
>    (asked at every residual, guarded by the section densities and node coordinates);
>    no heap `Matrix` copy in `PlateFromPlaneStress::getTangent`;
> 2. **skip structural zeros without reordering** — T = W R built directly and applied by
>    6x6 node blocks, B^T D B, the drilling term and Rs^T D Rs skip the exact zeros of
>    B / Bd / Rs; ASDConcrete3D crack planes: no refcount traffic on assignment, 1 of 3
>    `exp` in the smoothing.
>
> Measured on the final code (`eeda4e6ed`, 2026-12-25, §4): **1 thread −27 % per step; 16 threads −7 % per iteration in
> the dynamic ramp and −10 % in the static push**, with every nodal displacement of 24 steps bitwise equal at 1 thread.

## 1. Model and harness

This section, §2 and §3 describe the first round (2026-12-16, PC). The measurement of the final code is §4.

- Model: `oziel/model/oz_model.py` `build(ops, "nl", steel_implex=True)` — read only;
  gravity, then a displacement-controlled push, `system Pardiso`, `NormDispIncr`.
- Harness (out of tree, a copy of the parent session's `prof_push.py`): builds the model,
  runs gravity, then N push steps under `ops.profiler("start", "-perStep", "-deep")`;
  at 1 thread (`MKL_NUM_THREADS=1`, `threads=1`) it also saves an oracle npz of every
  nodal displacement, the pseudo-time and the iteration count of each step.
- Engines: the unmodified `ladruno` head (`eb972efdf`) and this branch, both built with
  `Ladruno_scripts\build.bat` in the same worktree.
- Machine: the 24-core build box (VS 2026 toolchain).

## 2. Profile before (1 thread, deep, per push step)

| phase | s/step | ASDShellQ4 µs/call |
|---|---:|---:|
| commit (elements: Kc refresh + section commits) | 1.80 | — |
| newStep `elem.update` | 0.83 | 30.5 |
| formTangent (`elem.tangent`) | 2.27 | 46.9 |
| formUnbalance (`elem.residual`) | 1.49 | 22.1 |
| linearSolve (Pardiso factor 1.07) | 1.35 | — |
| update (`elem.update`) | 1.52 | 34.8 |
| **step (median)** | **9.18** | |

An rdtsc-instrumented build (instrumentation not committed) split the element time
(whole run): section `setTrialSectionDeformation` 72.7 Gcyc (the layers' plane-stress
Newton, ~19 k cycles per Gauss-point call), section commits 62.1, per-call setup before
the Gauss loop 24.7, `transformToGlobal` 22.0 (7.2 k cycles/call, mostly 24x24 products
with a block-sparse T), section tangent 18.6, the B^T D B kernels 16.2, `-drillingNL`
reference 11.8, section stress 9.5, the `betaKc` refresh 5.5.

Where the waste was:

- **The section was evaluated more than once per trial state.** The element calls
  `getStressResultant()` and `getSectionTangent()` in the residual, again in the tangent,
  `getInitialTangent()` (= the current tangent on this section, see the quirk) for
  `-drillingNL`, and `Element::commitState` asks the tangent once more for `betaKc`.
  Each call re-ran 10 layers (`PlateFromPlaneStress` → `PlaneStressMaterial` view →
  `ASDConcrete3D`), plus a heap `Matrix` copy in `PlateFromPlaneStress::getTangent`.
- **The mass was formed at every residual** (Rayleigh / dynamic path asks `getMass`).
- **Zeros multiplied:** the linear transformation T is block-diagonal by node (plus the
  warping coupling), B is mostly zeros, the 8x8 section rotation Rs has 3x3 + 3x3 + 2x2
  blocks; the stock code ran full dense products.
- **CrackPlanes copies** (2–6 per `compute`/`commit`) did an atomic increment/decrement
  on the one `shared_ptr` control block all material points share.

The 3x3 `dgesv` of the plane-stress Newton was measured in isolation (MKL, 1 thread): 33–41 ns
per call — not worth a hand solver.

## 3. The changes and why they are bit-identical

| # | change | why the bits cannot change |
|---|---|---|
| 1 | `LayeredShellFiberSection` caches `stressResultant` / `tangent` per trial state (per instance; replaces the WP-192 `thread_local` statics) | the cached value is the one the same code computed for the same layer states; every section call that moves a layer invalidates it (trial deformation, commit, revert, revertToStart, updateParameter, recvSelf); `setParameter` switches the cache off for good; and it is on only if every layer promises that its answers are stored (`Material::ladrunoResponseStored`, below) |
| 2 | `PlateFromPlaneStress::get(Initial)Tangent` binds the wrapped tangent by reference | same values, no copy |
| 3 | `ASDShellQ4::getMass` reuses the lumped mass while the 4 section `getRho()` and 12 node coordinates are bitwise unchanged | same inputs → same arithmetic; reset in `setDomain` / `recvSelf`; not used with `-noeas`, whose drilling term reads the Jacobian that the last call on the thread left (#1498), and forming the mass is such a call. **Exception:** in a model that mixes default and `-noeas` shells, the reused mass of a default shell can still change what a `-noeas` shell reads, until #1498 is fixed. It does not concern `-noeas` with `-drillingNL` or `-drillingStab 1.0`, where the drilling term that reads the old Jacobian has weight 0 |
| 4 | B^T D B, drilling Bd^T Bd, Rs^T D Rs skip terms whose B / Bd / Rs factor is exactly 0, same ascending order | each sum starts at +0.0; adding `±0` to it never changes a finite value or its sign, and +0 + (−0) = +0, so skipping the exact-zero products leaves every partial sum unchanged (Inf/NaN inputs aside, which the stock code would propagate anyway) |
| 5 | T = W R built directly; T u, T^T F and T^T K T applied by 6x6 node blocks | the entries outside the node blocks are exact zeros; the products inside each block run in the same ascending order as the dense loop |
| 6 | `CrackPlanes::operator=` assigns the normals pointer only if it differs | same object state |
| 7 | crack-plane smoothing keeps only X1 = exp(−angle²/sden) | `angle = acos(|n·nᵢ|) ∈ [0, π/2]`; `π − angle ≥ π/2 ≥ angle` and `angle + π > angle` survive rounding (monotone), so X2, X3 ≤ X1 and `max(X1, X2, X3)` was X1 (tie at π/2 gives the same value); a NaN angle gives NaN X1 → ignored by the `max` below, as before |

**Which layers may be cached.** Some materials do not answer from what the section's calls left in them.
`updateMaterialStage` calls `setParameter` on the elements in turn until one accepts, and the soils of all the others
(`LadrunoHS`, the multi-yield family) read the new stage when they are next asked; `LinearElasticGGmax` divides by the
live `ops_Dt`. A cache in front of them returns the old stage. The first version of this work had that error: after
`updateMaterialStage` only the shell that took the parameter saw the new stage (found in review, 2026-12-24). So a
material now has to say that its `getStress` / `getTangent` return only what its own last call stored
(`virtual bool ladrunoResponseStored() const`, default **false**), and the section caches only if all its layers do.
Read and marked: `ASDConcrete3D`, `LadrunoRCConcrete`, `ElasticIsotropic` (plate fiber), `ASDSteel1D`, `Steel02`,
`Hysteretic`, uniaxial `Elastic`; the wrappers `PlateFromPlaneStress`, `PlateRebar`, `PlateFiber` and `PlaneStress`
answer for what they wrap. Any other layer runs as before this work, without the cache.
`eleResponse(e, "material", "1", "answersStored")` returns 1 if the section may reuse its answers, 0 if not.
A section that is asked for a parameter loses the cache even if it refuses it, so `updateMaterialStage` also slows
the layered shells that come before the first soil element (results unchanged).

Rejected (not bit-identical or not worth it): a per-element K0 cache for `betaK0`
(changes results on layered sections — quirk), a closed-form IMPL-EX plane-stress
condensation (a follow-up; changes round-off), removing the per-call heap allocations of
the local coordinate system (risky `Matrix` wrapping semantics for a few %).

## 4. Profile after

### Final code, 2026-12-25

`eeda4e6ed` against `a1e40684a`, the `ladruno` commit it was merged with, so the two builds differ by this work only.
One Linux node with nothing else on it (Ryzen 9 5950X, 16 cores, gcc 11, threaded MKL PARDISO), one run at a time, the
builds in alternating order. The model is an earlier mesh of the same building: 36 305 nodes, 21 234 `ASDShellQ4`, 13 520
of them layered `-noeas -drillingNL` walls. Gravity, 6 modes, then 24 push steps: a dynamic ramp (Newmark, `betaKc`; to
1.65 % roof drift) or a static push under load control (to 4.0 %). Only `analyze` is timed; step 1 is left out.

| run | repeats | base, mean s/step | WP-308 | per step | per iteration |
|---|---:|---:|---:|---:|---:|
| ramp, 1 thread | 2 | 9.17 | 6.72 | **−26.8 %** | −26.8 % |
| static push, 1 thread | 1 | 11.40 | 8.27 | **−27.5 %** | −27.5 % |
| ramp, 16 threads | 3 | 1.54 | 1.40 | −8.9 % | **−7.3 %** |
| static push, 16 threads | 3 | 1.97 | 1.77 | −10.3 % | **−10.3 %** |

At 16 threads the iteration count itself varies by one or two between runs of the same build (threaded PARDISO), so read
the last column there. Repeats of one build differ by 1.5 % or less.

Where the time goes, ramp at 1 thread, `-deep`, all 24 steps:

| phase, s/step | base | WP-308 | |
|---|---:|---:|---:|
| `elem.tangent` | 1.94 | 1.00 | −49 % |
| `elem.residual` | 1.84 | 1.26 | −32 % |
| commit (elements) | 1.46 | 0.85 | −42 % |
| `elem.update` | 2.53 | 2.23 | −12 % |
| linearSolve | 1.23 | 1.24 | 0 |
| **step** | **9.16** | **6.73** | **−27 %** |

### First version, 2026-12-16

On the PC, at `00e2ace96`. That version gave wrong results with soil layers (§3), not on this model.

1 thread, deep, per push step (8 steps; `v1` = changes 1–4 without the Rs rotation, with a generic skip-zero transform; `v2`
= all):

| phase | base | v1 | **v2** |
|---|---:|---:|---:|
| commit | 1.80 | 1.31 | **0.93** |
| newStep `elem.update` µs/call | 30.5 | 26.5 | **23.3** |
| formTangent | 2.27 | 1.37 | **1.25** |
| `elem.tangent` µs/call | 46.9 | 25.7 | **22.8** |
| formUnbalance | 1.49 | 1.12 | **0.94** |
| `elem.residual` µs/call | 22.1 | 16.4 | **13.4** |
| linearSolve | 1.35 | 1.35 | 1.35 |
| update | 1.52 | 1.35 | **1.20** |
| `elem.update` µs/call | 34.8 | 30.7 | **27.4** |
| **step, median s** | **9.18** | **7.17** | **6.24** |

24 threads, wall, 12 push steps, alternating runs with nothing else on the machine
(steady steps; the first step carries the eigen/setup cost):

| run (alternated base, v2, base, v2, ...) | base median s/step | v2 median s/step |
|---|---:|---:|
| pair 1 | 1.842 | 1.599 |
| pair 2 | 1.759 | 1.678 |
| pair 3 | 1.831 | 1.601 |
| **pooled steady steps (33 each)** | **1.825** (mean 1.821) | **1.603** (mean 1.628) |

**24 threads: 1.83 → 1.60 s/step (−12 %).** The gain is smaller than at 1 thread
because at 24 threads the element loops are already split 24 ways while the PARDISO
factorization and the serial remainder (ElasticBeam3d, assembly scatter) are not.

Timings taken with no other job on the machine. A first set overlapped another 24-thread
OZIEL run and was discarded. A 1-thread non-deep re-check in the same quiet window gave
base 8.84 → v2 5.95 s/step (−33 %), consistent with the deep runs above.

## 5. Oracle

**Final code on the building model** (`eeda4e6ed`, runs of §4 at 1 thread): all nodal displacements after gravity and after
each of the 24 steps, the pseudo-times and the iteration counts are **bitwise equal** to the build without WP-308, in the
ramp and in the static push. As a control, the build without WP-308 was run twice and equals itself. That needs
`MKL_CBWR=COMPATIBLE` (PARDISO) and `PYTHONHASHSEED=0` (the model script goes through Python sets), or two runs of one build
already differ by 1e-7 mm.

The other production runs of this section and §6 are of 2026-12-16 at `00e2ace96`. What came later (the merge with
`ladruno`, the rule for which layers are cached, no mass reuse with `-noeas`) was also compared with a build without WP-308 on
1,120 small decks (15 shell types and options, 10 layer materials, 13 load sequences; displacements, reactions, forces and
layer stresses at every step). All are bitwise equal except 5, which compare a build with itself no better: `J2Plasticity`
layers after a database restore (#1497).

At 1 thread the comparison is exact: pseudo-time and iteration count of every step
identical, and `np.array_equal` on the (8, 34 599, 6) displacement history of `v1` and
`v2` against the unmodified build: **True** (bitwise). At 24 threads two runs of the SAME
build already differ at ~1e-9 relative (threaded MKL PARDISO, see the LEGACY quirk
"threaded MKL PARDISO is not byte-reproducible"), so the fully threaded runs are timed only; the threaded element loops themselves are proven bitwise in §6.

`tests/test_wp308_asdshellq4_layered_cache.py` (Zone-A) holds the invariants on a small
cracking wall: cache on == cache off (bitwise digests of every nodal displacement and
element force, implicit Newton and IMPL-EX), threaded == serial (§6), and eigenvalues after `setNodeCoord` ==
those of a model built at the new coordinates (mass guard; the densities of the guard the same way). It also holds
cache on == cache off across a refused step, `reset`, a database restore and
`updateMaterialStage`, and for every declared material. On and off run the same zero-skipping kernels, so those are checked against
mechanics instead: on a flat and a warped shell, for the default, `-noeas`, `-local`,
`-drillingStab` and `-drillingNL`, the elastic stiffness is symmetric and gives no
force for the six rigid motions, and the nodal forces balance, with `-corotational` in the deformed position.
Each safeguard of the cache and one term of each kernel were switched off in turn (19 cases): the tests fail for all but
three. Two of those lines repeat a protection given elsewhere (`updateParameter`, the start of `recvSelf`); the third, no
mass reuse with `-noeas`, only shows next to a shell of another size and was checked against the build without WP-308.

## 6. Thread safety (WP-192 loops)

`ASDShellQ4` (without `-damp`), `LayeredShellFiberSection`, `PlateFromPlaneStress`, `PlateRebar`, `PlaneStress`,
`ASDConcrete3D` and `ASDSteel1D` (without `-slip`) are on the WP-192 thread-safe allowlist, so on the
production model all 21 230 shells run in the threaded update / tangent / residual /
commit loops. Every change was checked against that:

| change | state it adds | why it is safe on the threaded loops |
|---|---|---|
| section cache | per-instance `stressResultant`/`tangent` + flags | each element owns copies of its 4 sections (`getCopy`), and a loop hands an element to exactly one thread; the change REMOVES two `thread_local` statics, so a returned reference is no longer overwritten by the next section evaluated on the same thread |
| `PlateFromPlaneStress` by-reference tangent | none | read before any other call on the wrapped material. It is a member of that material, or the per-thread scratch of `PlaneStressMaterial` (WP-192), which only the next call on the same thread overwrites |
| mass cache | per-element `m_lumped_mass[4]`, guard, flag | written only inside the element's own `getMass`, called from the element's own loop body (residual, WP-196 energy sweep); the output matrix is still the WP-192 per-thread `ASDShellQ4Globals` scratch |
| skip-zero kernels, T by node blocks | none (stack / existing `thread_local` scratch) | no new static |
| `CrackPlanes::operator=` | none | compares/copies the `shared_ptr` of the material's OWN members; the shared normals list is read-only after construction. It also removes the atomic refcount traffic every thread put on the one control block per `n90` |
| crack-plane smoothing | none | pure arithmetic |

Not changed, and safe for the same reason as before: `CrackPlanesStorage::get` mutates an
unlocked `std::map`, but only from the `CrackPlanes(int)` constructor and `deserialize`
(model building, `recvSelf`), never from an element loop.

Proof on the production model: the 8-step push with `ladrunoThreads 24` and a serial
solver (`MKL_NUM_THREADS=1`, which removes PARDISO's own nondeterminism) gives pseudo-time,
iteration counts and all (8, 34 599, 6) displacements **bitwise equal** to the 1-thread
unmodified build, for this branch (the threaded loops: 27 404 of 35 444 FEs in parallel —
every shell; the serial remainder are `ElasticBeam3d` (classTag 5), off the allowlist) and, as a
control, for the unmodified build. The Zone-A test repeats it on a cracking wall at
1 / 2 / 4 threads, static and transient; its digests are also identical between this
branch and the unmodified build.

## 7. Contract for the next change

- A material may override `ladrunoResponseStored()` with true only after its getters were read: no global, no
  `ops_Dt`, no state picked up when asked, no tangent formed on demand from something another call changes.
- A new path that changes a layer's state, or a section parameter, must call
  `LayeredShellFiberSection::invalidateCache()` (or go through one of the methods that
  do). `setParameter` already switches the cache off.
- `ASDShellQ4::getMass` must re-form when anything else feeding the mass becomes mutable
  (today: section `getRho()` and node coordinates only). Add it to the guard.
- Out of scope, found here: `LayeredShellFiberSection::getInitialTangent()` is the
  current tangent (quirk WP-308; issue #1331).
