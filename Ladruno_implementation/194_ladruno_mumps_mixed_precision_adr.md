---
title: "WP-194 — mixed-precision MUMPS (single-precision factor, double residual)"
project: Ladruno
type: performance work package (solve lane)
status: "prototype, PR open (draft) — not merged; default off; use gated on job 948"
priority: medium
owner: nmora
related:
  - "[[40_ladruno_performance_adr]] (lever 1: sparse direct solvers)"
  - "[[188_ladruno_factor_reuse_adr]] (factor reuse: the kept factor is the float one here)"
  - "[[260_ladruno_solver_acceleration_adr]] (260g: k = 0 + omega guard + GMRES-IR + FP64 fallback, section 8 here)"
  - "WP-190 (PR #978, MUMPS -stats phase timings: same labels in the single-precision block)"
  - "paper repo: review/engstruct-2026/30_campaigns/timehistory/perf/GPU_MIXED_SCOPE.md (§3 SMUMPS bench, §5b the 948 gate)"
tags: [performance, solver, mumps, mixed-precision, mpi, wp-194]
updated: 2026-12-16
---

# WP-194 — mixed-precision MUMPS

> [!summary] The short version
> ```tcl
> system Mumps ... -precision single ?-refine k?      ;# or the alias -mixed
> ```
> factors the distributed tangent with **SMUMPS** (single precision) instead of DMUMPS.
> Assembly, the residual, the solve's right-hand side and solution vectors, and the Newton
> update stay double; only the LU is float. Off by default (byte-identical when off).
> Prototype built so it is ready if the real-4D gate (job 948) says go; **do not use it on a
> production run before that gate passes** (§6).

## 1. Why

On the 4D-sized proxy (n = 139 968, 3.04e8 factor entries) SMUMPS factored **2.1× faster**
than DMUMPS on gpu01 (2×8: 1.15 vs 2.42 s) with **about 0.6× the memory**. Its first solve
has a relative residual of 2e-2; each double-precision refinement step contracts it by about
1e-3 (2e-2 → 5e-5 → 7e-8 → 2e-11). Paper repo, `perf/GPU_MIXED_SCOPE.md` §3; driver
`perf/gpu_mixed/mumpsx.c`.

Newton already supplies that double-precision correction: every iteration evaluates the
exact residual in double and solves for a correction, so a float factor only turns Newton
into an inexact Newton (linear convergence at roughly cond·ε_single per iteration instead
of quadratic), exactly as BLR and WP-188 reuse do. With a 2.1× cheaper factor and at most
one extra iteration, the 4D projection is 56 h → 39–45 h per record on `computes`
(GPU_MIXED_SCOPE §4).

## 2. What

- `-precision single` (alias `-mixed`; `-precision double` = the default) on `system Mumps`,
  in both parsers: classic Tcl `SRC/tcl/commands.cpp` (OpenSeesSP.exe, OpenSeesMP.exe) and
  `OPS_MumpsSolver` in `SRC/interpreter/OpenSeesCommands.cpp` (openseespy MP).
- `-refine k` (default 0): k classical mixed-precision refinement steps inside each solve —
  r = b − A x in double against the assembled double matrix (distributed: x broadcast,
  local triplet matvec, `MPI_Reduce` to rank 0), correction through the float factor. Default
  0 because Newton refines; k ≥ 1 is for a linear (or modified-Newton) path that wants a
  double-accurate solve from a float factor.
- Coexists with `-ICNTL7`, `-ICNTL14`, `-BLR`/`-ICNTL35`/`-CNTL7` (all passed to the SMUMPS
  instance; BLR then compresses the float factor) and `-stats`.
- `-stats` in single mode prints the same block as double, with the header line unchanged (the
  existing log parsers match it with anchored regexes) and one extra line
  `  precision           = single (SMUMPS factor, double residual), refine k`, the WP-190
  timing lines (`t_analysis`, `t_factor`, `t_solve`) and, on the first solve after each
  factorization, the residual history `  mixed: ||b-Ax||inf/||b||inf  step i = …`. The double
  path's block is untouched.
- WP-188 `-reuseFactor`: works unchanged. Reuse keeps the SOE `factored` flag set, so the
  kept factor is the float one and a reused step runs SMUMPS JOB=3 only.
- `sendSelf`/`recvSelf` carry `precision` and `refine` in their own `ID(2)` after the existing
  controls, so OpenSeesSP subordinates instantiate SMUMPS too (a DMUMPS/SMUMPS pair across
  ranks would deadlock or mis-solve).
- Fail closed: a bad `-precision` value, a missing value, `-refine` without single,
  `-precision single` on the serial MUMPS path, or on a build without SMUMPS **refuse the
  command** (`Mumps ERROR …`, TCL_ERROR / null SOE); nothing silently factors in double.

## 3. How (code)

| File | Change |
|---|---|
| `SRC/system_of_eqn/linearSOE/mumps/LadrunoMumpsMixed.{h,cpp}` (new) | The SMUMPS instance (`SMUMPS_STRUC_C`), float copy of the local triplet values, analysis / factor / solve, RHS scaling by ‖b‖∞ (keeps the float RHS clear of overflow and underflow), `-refine`, the stats block. Whole file under `#ifdef _LADRUNO_SMUMPS`. |
| `MumpsParallelSolver.{h,cpp}` | `precision`, `refineSteps`, `LadrunoMumpsMixed *theMixed`; `setPrecision()`, static `singlePrecisionAvailable()`, `solveMixed()`. `solve()` diverts to `solveMixed()` before `initializeMumps()` when single, so the DMUMPS instance is never created (that is where the memory saving comes from). Teardown and `setCommunicator()` also terminate the SMUMPS instance. |
| `SRC/tcl/commands.cpp`, `SRC/interpreter/OpenSeesCommands.cpp` | The options and refusals. |
| `CMakeLists.txt` | `LADRUNO_MUMPS_SINGLE` = AUTO (default) / ON / OFF. AUTO compiles the option in when `${MUMPS_DIR}/smumps.lib` (`libsmumps.a`) **and** `smumps_c.h` exist; then the library is prepended to `MUMPS_LIBRARIES` and `_LADRUNO_SMUMPS` appended to `MUMPS_FLAG` (both already reach exactly the SP/MP/PyMP targets). ON makes their absence a configure error. `LadrunoMumpsMixed.cpp` is in the three targets' source lists. |

Design choices:
- **No DMUMPS factor at all in single mode.** Keeping a double factor "just in case" would
  cancel the memory saving. The double matrix the SOE already holds is the only double copy
  (the refinement matvec reads it); the float copy of the values is 0.5× nnz·8 bytes per rank.
- **Index shifting.** The double path shifts `rowA`/`colA` to 1-based around every MUMPS
  call and back; the mixed path does the same for JOB 1 and 2, and on every error path too.
- **Overflow guard.** An entry beyond `FLT_MAX` (or NaN) refuses the factorization
  collectively (`MPI_Allreduce`) with a message, rather than factor `inf`.

## 4. Tests

`tests/test_wp194_mumps_mixed.py` (zone_a; OpenSeesMP 2 ranks) on
`tests/wp194_mumps_mixed/mixed_frame.tcl`, which runs the WP-188 frame deck unchanged
(`frame_gm.tcl`: 3-story RC fiber frame, Concrete01/Steel02, KrylovNewton, NormDispIncr 1e-8)
and only wraps `system` (appends `$WP194_MUMPSARGS` to `system Mumps`) and `analyze` (sums
`testIter`).

| Test | Pins |
|---|---|
| default off | no option vs `-precision double`: same iterations, roof history to 1e-12 relative (exact equality is not testable on 2 ranks, see §7) |
| refusals | `-precision quad`, `-refine 2`, `-precision double -refine 1`, `-refine -1` refuse; a build without SMUMPS refuses `-precision single` |
| single vs double (`-precision single`, `-mixed`) | same steps, no failure, roof history within 1e-5·peak, iterations reported |
| `-refine 2 -stats` | header line unchanged, precision line, residual history decreasing |
| `-BLR 1e-5` | converges, BLR header |
| `-reuseFactor 10` | converges, fewer factorizations than steps |

Results (local, Windows, i7-13700KF P-cores, 2 ranks, 1 thread/rank, MUMPS 5.9.0 + METIS
with `BUILD_SINGLE=ON`): see §7.

## 5. Build

- **Windows (local):** the MUMPS 5.9.0 + METIS toolchain `C:\Users\nmb\toolchains\mumps-5.9.0-metis\`
  had only the `d` arithmetic. WP-194 built `s`+`d` into a separate prefix
  `C:\Users\nmb\toolchains\mumps-5.9.0-metis-sd\` with the paper repo's recipe
  (`pins/windows_mumps_metis/build_mumps.bat`) changed in three places only: `-DBUILD_SINGLE=ON`,
  separate build/stage/prefix directories, and `smumps.lib` added to the `mumps5_*` METIS rename
  and its verify (VERIFY_OK: `smumps.lib` references `mumps5_METIS_SETDEFAULTOPTIONS` only, like
  `dmumps.lib`). The shared d-only prefix is untouched.
- **Header trap:** the fork puts `OTHER/MUMPS/include` (MUMPS 5.5.1 headers) on every TU's
  include path ahead of `MUMPS_INCLUDE_DIR`. A 5.9.0 build therefore force-includes the
  5.9.0 `dmumps_c.h` (`/FI`, as the v3+METIS pin does), which also pins the 5.9.0
  `mumps_c_types.h`. Without it, a TU that includes both arithmetics would get the 5.5.1
  `mumps_c_types.h` first (through the in-tree `dmumps_c.h`) and its include guard would
  hide the 5.9.0 one from `smumps_c.h`. Today that is harmless (the two differ only by
  `MUMPS_OFF_T`, which neither `smumps_c.h` nor `dmumps_c.h` uses), but it is luck, so
  WP-194's local build force-includes both 5.9.0 headers.
- **esmeralda:** `perf/gpu_mixed/opt/lib` already holds an SMUMPS built for the bench, with the
  `mumps5_*` METIS rename applied to a private copy. A fork build there needs `libsmumps.a`
  in `MUMPS_DIR` next to `libdmumps.a`; CMake then picks it up (AUTO). Not done in this WP
  (no esmeralda builds, no pins).
- **CI (Zone-A, Linux):** no SMUMPS → AUTO compiles the option out; the tests then check the
  refusal and the default-off identity and skip the single-precision cases.

## 6. When to use it — the 948 gate

The proxy is a mild uniform solid (RINFOG(10) ≈ 3.5e3). The real 4D tangent couples shells
and soil under a cracking, non-associated tangent, with Penalty 1e14 constraints, and its
condition number is unknown. The gate is set in GPU_MIXED_SCOPE §5b, before the results:

- **GO** if SMUMPS (16×1) on the t17 tangent analyses and factors without error **and** its
  FP64 refinement contracts the relative residual by **≥ 1e-2 per step**, reaching ≤ 1e-8
  within 3 steps;
- **NO-GO** if SMUMPS fails, contracts by less than 1e-2 per step, or RINFOG(10) × 6e-8 ≳ 1e-1.

Even on GO, a production switch needs one more measurement this WP cannot make locally:
a short 4D window (a few hundred strong-phase steps) with `-precision single` against the
double run at the same NormDispIncr 1e-4 — iterations per step (budget: at most +1 on 3.5),
wall time per step, `INFOG(21)`, and the EDP drift against double. Until then it stays an
opt-in prototype.

## 7. Results

Local, Windows, i7-13700KF, 2 ranks pinned to P-cores 12/14, 1 thread per rank, MUMPS
5.9.0 + METIS (`s`+`d`), OpenSeesMP built from this branch with `-j 4` on P-cores.

**Tests.** `tests/test_wp194_mumps_mixed.py`: 10 passed, 1 skipped (the no-SMUMPS refusal)
on the SMUMPS build; on a `LADRUNO_MUMPS_SINGLE=OFF` build of the same tree: 6 passed (default
off, the four refusals, `-precision single` refused with `Mumps ERROR: -precision single needs
single-precision MUMPS (libsmumps)…`), 5 skipped.

**Default off.** The stock 2-rank MUMPS path is not byte-reproducible run to run (quirk
`WP-194-mumps-two-rank-runs-are-not-byte-reproducible`), so it is compared as distributions,
10 runs per arm, roof-history md5 (frame deck, 300 steps):

| Model | pre-WP-194 binary | WP-194, no option | WP-194, `-precision double` |
|---|---|---|---|
| elastic | modal md5 9/10, 820 iterations | same modal md5 9/10, 820 | same modal md5 10/10, 820 |
| fiber | modal md5 4/10, 1287 iterations | same modal md5 4/10, 1287 | same modal md5 3/10, 1287 |

The pre-WP-194 binary is the same tree with the four touched sources reverted to
`origin/ladruno` and `LADRUNO_MUMPS_SINGLE=OFF`.

**Single vs double, nonlinear.**

| Model | double: iterations | single: iterations | max \|Δroof\| / peak | notes |
|---|---|---|---|---|
| RC fiber frame, 300 steps, NormDispIncr 1e-8, KrylovNewton (n = 27) | 1287 | 1287 (+0 %) | 8.5e-13 | `-mixed` alias identical |
| same, `-reuseFactor 10` | 1371 | 1371 | 1.8e-12 | 160 float factorizations for 300 steps |
| 3D J2 block (`perf_block.tcl`, 20×20×10 H8, about 14 k equations), 40 steps, NormDispIncr 1e-6 | 155 | 155 (+0 %) | 4.8e-11 | `-refine 1`: 4.2e-16; factor MB/proc INFOG(21) 82 → 48 (0.59×) |
| same, `-reuseFactor 10` | 186 | 186 | 1.1e-6 against full-Newton double, the same as double with reuse | the reuse (WP-188) tolerance-scale shift, not the precision |

`-refine 2 -stats` on the elastic frame: ‖b−Ax‖∞/‖b‖∞ 3e-7 → 7e-14 → 6e-16 per solve.

Reading: on these well-conditioned small models a float factor costs **no** extra Newton
iteration (cond·ε_single ≈ 1e-7·cond ≪ the per-iteration contraction Newton already gets).
That says nothing about the 4D tangent, whose conditioning is exactly what job 948 measures.
Wall time on this shared desktop is noise-dominated (the same double arm ran in 18.6 s and
38.6 s); alternating pairs on the block gave single 31.9/34.0 s vs double 38.6/38.1 s, but
the per-factorization timing that matters is the gpu01 bench (2.1×, GPU_MIXED_SCOPE §3).

**Link note (Windows).** SMUMPS (and MKL ScaLAPACK's single-precision PBLAS) call `SAXPY`/
`SDOT`; MKL defines them in objects that also define the C names `saxpy`/`sdot`, which the
fork already defines (sparseSYM `utility.c`, in-tree METIS 4 `util.c`), so the first link
failed with LNK2005. `LadrunoMumpsMixed.cpp` defines reference `SAXPY`/`SDOT` (BLAS-1 only;
the factorization kernels stay MKL's) so those MKL objects are never pulled. A Linux build
with static MKL may need the same with `saxpy_`/`sdot_`; untested.

## 8. WP-260g — k = 0, one backward-error guard, GMRES-IR, FP64 fallback

> [!summary] The short version
> ```tcl
> system Mumps ... -precision single -refine gmres ?-omegaGuard τ? ?-gmresRestart m? ?-ruiz|-noRuiz? ?-stats?
> ```
> One FP32 (SMUMPS) solve per Newton iteration and no refinement when it is good enough
> (k = 0); a componentwise backward-error check decides "good enough"; restarted GMRES-IR
> when it is not; DMUMPS for the rest of the tangent when GMRES-IR cannot meet it either.
> Opt-in; DMUMPS stays the default, and without `-refine gmres` the WP-194 path (§2–§3) is
> unchanged. ADR-260 lists it as `260g`; it replaces the P1 prototype
> (`opensees-solver` repo, `prototypes/phase0/p1_260g_insitu/`) and answers the acceptance
> points of its round-3 review (§5 of `reports/review_claude_2026-12-16_scoping_round3.md` there).

### 8.1 Options

| Option | Default | Meaning |
|---|---|---|
| `-refine gmres` | — | turns WP-260g on; needs `-precision single` (`-refine k` keeps its WP-194 meaning) |
| `-omegaGuard τ` | 2⁻¹² ≈ 2.44e-4 | the one acceptance bound on ω, every solve (§8.3); τ > 0, finite |
| `-gmresRestart m` (alias `-maxGmres`) | 15 | Krylov dimension per GMRES-IR step; m ≥ 1 (capped at 200) |
| `-ruiz` / `-noRuiz` | `-ruiz` | distributed FP64 Ruiz equilibration (5 sweeps, `MPI_MAX`) of the matrix before the float cast, recomputed at every factorization |

`-omegaGuard`, `-gmresRestart`, `-ruiz`/`-noRuiz` without `-refine gmres` are refused, as are a
non-positive or non-finite τ, m < 1 and a missing value — in the Tcl parser
(`SRC/tcl/commands.cpp`, OpenSeesSP/OpenSeesMP) and in `OPS_MumpsSolver`
(`SRC/interpreter/OpenSeesCommands.cpp`, OpenSeesPyMP), which reads `-refine`'s value as text
so `ops.system('Mumps', ..., '-refine', 'gmres')` and `..., '-refine', 2)` both parse.
`sendSelf`/`recvSelf` carry {gmres, ruiz, restart} in an `ID(3)` and τ in a `Vector(1)`
after the WP-194 `ID(2)`, so OpenSeesSP subordinates make the same collective decisions as P0
(a subordinate with another τ would deadlock in GMRES-IR or mis-solve).

### 8.2 One solve

1. If the tangent is new: Ruiz scaling D_r A D_c (if on), float cast, SMUMPS JOB=2 (JOB=1
   too when the pattern changed). Under WP-188 reuse the kept SMUMPS factor is used as is.
2. x₀ = D_c · LU⁻¹ · D_r b (one SMUMPS JOB=3 on rank 0's float RHS).
3. ω = maxᵢ |b − A x₀|ᵢ / (|A||x₀| + |b|)ᵢ with A the double matrix in the SOE (the
   matrix the factor was made from, or under reuse the matrix being solved), residual in
   double. ω (and η = ‖r‖∞/‖b‖∞, printed only) is broadcast, so every rank branches alike.
4. ω ≤ τ → accept x₀. ω > τ → GMRES-IR (§8.5). Not finite → FP64 (§8.6).

**|A| is the assembled |A|.** With distributed input, a matrix entry that several ranks
contribute to is a sum of partial values; |a₁| + |a₂| ≥ |a₁ + a₂|, so summing |contributions|
(what P1 did) overstates the denominator and understates ω. At analysis, every triplet
(i, j) held by more than one rank is found once (the keys gathered to rank 0); its values are
gathered after every factorization and summed there before the absolute value. Triplets only
one rank holds go into |A||x| locally. `MumpsParallelSOE` holds each (i, j) at most once per
rank, so this is exact.

### 8.3 The guard: τ = √u_single, for fresh and reused solves alike

A k = 0 solve with the float LU of the equilibrated matrix has ω ≈ g · u_single, with
u_single = 2⁻²⁴ the float unit roundoff and g the growth/amplification of the factorization.
τ = u_single^½ = 2⁻¹² accepts while g ≤ u_single^-½ ≈ 4.1e3, i.e. while at least half of
the float significand survives the factorization; past that the float factor has stopped
behaving like a float factor of this matrix and the solve is refined. The bound does not
depend on how the factor was obtained, so the same τ applies to a fresh factor and to a
kept (WP-188) one, and there is **no** loosened guard after GMRES-IR (P1 used
max(τ, 1e-2) there, which accepted a solve GMRES-IR had not improved).

What this means on the production deck: P1 (job 17016, ranks16_port, 86 SMUMPS
factorizations, 6414 solves) measured ω up to 3.35e-4 on fresh and 1.36e-3 on reused
factors, median 2.0e-5, under guards loose enough that GMRES-IR never ran. With τ = 2.44e-4
the tail of those solves **will** trip it. The cluster run (§8.9) measures how often and
what GMRES-IR costs there.

**What the guard does not bound.** ω is a backward error. The forward error of the accepted
x₀ is up to cond(A)·ω, and Newton's NormDispIncr test sees the forward error. On a
well-conditioned model that is harmless; on an ill-conditioned one the k = 0 solve passes τ
and is still far off (test deck, §8.7: ω 1.6e-7, forward error 0.86 on a 1000× stiffness
contrast; 5 % on the homogeneous cantilever), and Newton pays in iterations (40 solves vs 12
for DMUMPS, ModifiedNewton, homogeneous) or does not converge (ModifiedNewton, 25 iterations,
1000× contrast). The guard cannot see this. Nothing here estimates cond(A); `-omegaGuard`
smaller (forcing GMRES-IR) or `-precision double` is the user's remedy.

### 8.4 Dropped: a Newton-divergence trigger

P1 claimed the FP64 fallback also fires when Newton diverges. It did not implement it, and
260g drops the claim rather than build it: the linear solver sees one right-hand side at a
time and cannot tell a diverging Newton from a residual that grows because the load step
did; the algorithm can, but a fallback driven from there means a new contract between
`EquiSolnAlgo` and the SOE. The forward-error effect of §8.3 is the evidence that such a
trigger has value; it is a follow-up, not part of 260g.

### 8.5 GMRES-IR

Up to 3 outer steps (`kIRSteps`). Each runs one GMRES(m) cycle on A d = r, right-preconditioned
by the float LU (with the Ruiz scaling), from d = 0, to the relative tolerance
clamp(0.1 τ/ω, 1e-10, 1e-2); then x += d, and the true double residual and ω are recomputed
(§8.2 step 3). Accept as soon as ω ≤ τ; after the third step, FP64. Krylov vectors are
distributed by contiguous row blocks (Gatherv/Scatterv for the preconditioner on rank 0,
Reduce_scatter for the matvec), orthogonalized by CGS2, with deterministic reductions
(Reduce + Bcast, no Allreduce) so every rank takes the same branch. P1's GMRES ran
unrestarted, serially on rank 0.

### 8.6 FP64 fallback

When a solve ends in FP64 (SMUMPS init/analysis/factor/solve error, a matrix entry beyond
`FLT_MAX`, ω not finite, or GMRES-IR above τ after 3 steps): the SMUMPS instance is
terminated (JOB=−2) and every float buffer freed **before** DMUMPS factors the same SOE
matrix, so the two factors never coexist; DMUMPS solves this right-hand side and every
kept-factor solve of this tangent (JOB=3). The next tangent releases DMUMPS and goes back to
SMUMPS. After **2 consecutive** tangents that fell back (`kFp64StickyAfter`), DMUMPS serves
the rest of the run. Rank 0 prints each fallback (`MUMPS mixed: FP64 fallback #k
(reason=…, omega=…) -- SMUMPS factor released, solving this tangent with DMUMPS`) and, at
teardown, `n_fp64_fallbacks` and `fp64_for_rest_of_run`.

### 8.7 Output (`-stats`)

The SMUMPS block keeps the WP-190/194 labels and adds `precision … refine gmres, ruiz on|off,
omega guard τ, restart m`, `SMUMPS version`, `t_pre_factor_wait s (min/max/r0)` (the barrier
wait for the slowest rank's assembly), `t_ruiz`, `t_factor_pure s (min/max/r0)`; per solve
`mixed: omega k0 = … final = … eta k0 = …` (first after a factorization) and
`mixed: omega guard tripped, solve N: omega k0 = …, after GMRES-IR = … (IR steps s, GMRES
iterations i), accepted|-> FP64`. At teardown (`wipe` or exit): `MUMPS mixed summary
(WP-260g, rank 0)` (factorizations, solves, Ruiz, ω samples, guard trips, IR steps, GMRES
iterations, accepted, max/median ω at k = 0 from a 0.1-decade histogram — bounded memory,
where P1 kept every ω —, max accepted ω, timing sums) and, if DMUMPS ran, `MUMPS DMUMPS
summary (rank 0)`. The DMUMPS block also gets the wait/pure split, so the two arms of an A/B
print the same quantities. P1's blank `n_omega_samples` (`OPS_Stream` has no `long` overload)
is fixed; the per-error MUMPS diagnostics P1 deleted are back.

### 8.8 Tests

`tests/test_wp260g_mumps_mixed.py` (zone_a; 19 cases, 7 s locally) on
`tests/wp260g_mumps_mixed/cantilever.tcl`: elastic plane-stress quad cantilever, 80×6
quads, n = 1120 (OpenSeesMP 2 ranks; OpenSeesSP 2 ranks with `WP260G_SP=1`), stiff/soft bands
1000× apart (`WP260G_ESOFT`), 4 load steps; `algorithm Linear` = one fresh-factor solve per
tangent, `ModifiedNewton` = several kept-factor solves per tangent. Error = ‖u − u_DMUMPS‖ /
‖u_DMUMPS‖ per step against a DMUMPS run of the same deck (the 2-rank DMUMPS run itself
agrees with serial UmfPack to 9e-10).

| Case | Pins | Measured |
|---|---|---|
| guard trip, fresh factor (`-omegaGuard 1e-12`, Linear) | 4/4 solves trip, GMRES runs, each accepted with ω ≤ 1e-12 | ω 1.5e-7 → ≤ 9e-15 (1 IR step, 9 GMRES its); error 5e-8 … 8e-10 (≤ 1e-6 pinned: cond·ω) |
| guard trip, reused factor (ModifiedNewton) | every solve trips, fresh and kept factors (12 solves / 4 factors) | ω ≤ 4.4e-13; error ≤ 1.1e-15 |
| fallback (`-omegaGuard 1e-300`, Linear and ModifiedNewton) | GMRES-IR gives up after 3 steps; fallback #1, #2 with the factor released; sticky; 2 SMUMPS factorizations, 4 DMUMPS; kept-factor DMUMPS solves (ModifiedNewton) | error ≤ 4e-15 |
| default τ, homogeneous, ModifiedNewton | no trip, max ω ≤ τ, converges to DMUMPS | error 4e-14; 40 SMUMPS solves vs 12 DMUMPS |
| characterization, 1000× contrast, Linear | no trip, ω ≤ τ, forward error > 1e-2 (§8.3) | ω 1.6e-7, error 0.86 |
| OpenSeesSP | `-omegaGuard 1e-12 -gmresRestart 7 -noRuiz` reach the subordinate; fallback arm | accepted, error ≤ 1e-6; fallback arm exact |
| OpenSeesPyMP | the OPS parser: options accepted, 5 refusals | 2/2 trips accepted |
| refusals (Tcl) | 11 bad combinations | — |

Also green on this build: `test_wp194_mumps_mixed.py`, `test_wp190_mumps_phase_timings.py`,
`test_wp260a_solver_hygiene.py`, `test_wp188_factor_reuse.py`,
`test_wp173_unknown_system_keeps_soe.py`, `test_ladruno_command_registry.py`.

### 8.9 Build, and what only the cluster can decide

**Build.** Windows: `set LADRUNO_MUMPS_PREFIX=C:\Users\nmb\toolchains\mumps-5.9.0-metis-sd` then
`Ladruno_scripts\build.bat` (the prefix replaces the in-tree 5.5.1 build). CMake now links the
prefix's METIS library itself, force-includes the prefix's `dmumps_c.h` itself (§5, header
trap) and prints `Ladruno WP-260g: SMUMPS library = …/smumps.lib (md5 …)`; this PR's binaries
link `smumps.lib` md5 `e5ef3eb88e1d0c1ac4a5f35776c67115` (MUMPS 5.9.0). Linux:
`Ladruno_scripts/build_linux_mumps_mixed.sh` builds OpenSeesMP against **one** prefix holding
`libdmumps.a`, `libsmumps.a`, `libmumps_common.a`, `libpord.a` (refuses symlinks — P1 linked an
SMUMPS from another build), prints their md5 and checks the configure log names the prefix's
`libsmumps.a`. Written after P1's `build_p1.sh`, **not yet run** on esmeralda.

**Cluster (not run by this PR).** Whether 260g becomes the default is decided by the
whole-record run of the production deck on `ranks16_port` at production dt, both arms
(DMUMPS and `-precision single -refine gmres` at the default τ), run in both orders, with
G = wall(DMUMPS) / wall(260g) ≥ 1.10 as the bar (ADR-260). It must also report, from the
summaries above: guard trips and GMRES iterations (the P1 tail says they will be non-zero),
FP64 fallbacks, Newton iterations per step against DMUMPS (§8.3), and the EDP drift.
