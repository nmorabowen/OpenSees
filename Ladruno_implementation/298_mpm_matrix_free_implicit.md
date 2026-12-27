---
title: WP-298 — Matrix-free Newton-Krylov implicit MPM
project: Ladruno
tags:
  - mpm
  - implicit
  - matrix-free
  - performance
  - wp-298
---

# WP-298 — Matrix-free Newton–Krylov implicit MPM

Standalone work package (`wp/298-mpm-matrix-free-implicit`, provisional ID until the owner opens the WP-298 issue/PR; authored by Gemini, overseen by Claude). Default implicit MPM (`Mode A` via `LadrunoMPMPoint`) is untouched.

In Mode A, every implicit step runs `Domain::domainChange()`, assembles dense particle tangent matrices ($81\times 81$ for 3D `bspline2`, $192\times 192$ for 3D `bspline3`), and factors a 3D sparse matrix. HDF5 profiling (`ops.profiler`) measures `formTangent` at **57%–75%** of 1T Mode-A wall time across the 3D `bspline2` `esmeralda` benchmarks (`12×12×6`–`20×20×10` DP and `8×8×5` `LadrunoHS`, with `domainChanged` 12%–19% and `linearSolve` 4.5%–23%; `formTangent` reaches 81%–87% on smaller/higher-order `bspline3` grids where `linearSolve` is < 3.5%). WP-298 adds an opt-in, single-phase, **matrix-free Newton–Krylov implicit MPM** solver (`Engine::advanceMatrixFree` in `LadrunoMPMMatrixFree.h`) that solves the exact Mode-A weak-form residual to hard engineering tolerance ($\le 10^{-8}$) with zero particle tangent assembly and zero sparse storage, threaded bit-identically via WP-253's `ladrunoThreads` contract. **Algorithmic headline (1T, matched accuracy `du ≤ 1e-6`, homogeneous `esmeralda`):** **`16.9×–18.4×`** faster than Mode A on 3D `DruckerPrager` (`6.9k–32k` particles), **`10.9×`** on 3D `LadrunoHS` (`dt = 0.025 s`), and **`9.8×`** on 3D `LadrunoHS` (`dt = 0.05 s`, both line-searched). At 12T, WP-298 reaches **`60.6×–65.9×`** (DP) and **`33.2×–39.5×`** (HS) **vs current Mode A threading** (§5.2 documents where Mode A's 12T threading stops).

---

## 1. Relation to WP-260 and Fork ADRs

WP-298 is a standalone work package outside the WP-260 solver-acceleration program (#1156), but touches overlapping solver and MPM infrastructure:

1. **Reconciliation with ADR-260 §6 (`260_ladruno_solver_acceleration_adr.md`, PR #1226):**
   - **§6.4 (Unpreconditioned JFNK, rejected):** WP-298 is **preconditioned** ($O(P)$ P2G elastic $d\times d$ nodal block-Jacobi / diagonal scaling eliminates the $10^4\times$–$10^6\times$ B-spline cut-cell stiffness spread) and uses a **$O(P\cdot n_s)$ analytic tangent $J\cdot v$** (since WP-318 the exact derivative of the residual, `mpm tangent full`; before it, and still under `mpm tangent reduced`, consistent to first order: cached spatial $D_c$, spatial hypo geometric stress, rank-1/rank-$d^2$ F-bar tangent), keeping finite-difference JVP only as an automatic stagnation/line-search fallback.
   - **§6.9 (Learned iterative solvers, rejected):** WP-298 uses **zero ML**, enforces a **hard residual tolerance** ($\le 10^{-8}$), requires no scalar potential (supports non-associated `DruckerPrager`, `LadrunoHS`, `LadrunoSANISAND`), and introduces zero external runtime dependencies (pure C++17). Neither §6.4 nor §6.9 applies.
2. **Dependencies on merged WPs:**
   - **WP-253 (#1147, merged):** WP-298 reuses the fork's single threading knob (`ladrunoThreads`, `ladruno_loopThreads`, `ladruno_parallelFor`, `QuietSpan`) and material thread-safety allowlist (`Material::ladrunoThreadSafeUpdate() && ladrunoThreadSafeForm()` → `Engine::matThreaded`), inheriting the WP-253 0-ULP bit-identity guarantee across thread counts.
   - **WP-260f (#1232, merged):** WP-260f threads Mode A's `LadrunoMPMPoint` element update, residual, and tangent loops under `ladrunoThreads`. All multi-threaded baselines in §5 run Mode A with `ladrunoThreads(NT)` + MKL `NT` so the comparison is against the threaded Mode-A baseline.
3. **Shared files with WP-260 packages (merge coordination):**
   - `SRC/domain/pattern/ladrunoMPM/LadrunoMPMCore.h`
   - `SRC/domain/pattern/ladrunoMPM/LadrunoMPMPattern.cpp`
   - `SRC/analysis/integrator/Newmark.h`

---

## 2. Targets, Owned Files & Contracts Touched

| # | Target | Verification Gate |
|---|---|---|
| T1 | Mode-A physics parity (2D & 3D, transient & quasi-static, `Linear` TimeSeries + `pforce`, Newmark $(\gamma,\beta)$, `ghost` springs using `P.V[p]`, `fbar` anti-locking, staged `LadrunoHS` & `LadrunoSANISAND`, `condForce`) | `tests/test_ladruno_mpm_matrixfree.py`: displacement-normalized $du = \|(\mathbf{x}_{\text{MF}}-\mathbf{x}_0)-(\mathbf{x}_A-\mathbf{x}_0)\|/\|\mathbf{x}_A-\mathbf{x}_0\| \le 10^{-8}$ |
| T2 | Material trial-statelessness audit (`setTrialStrain(e1) -> (e2) -> (e1)` without revert) across all 5 MPM-admitted materials in 2D & 3D | `mpm debug trialStateless`: `relStressDiff = 0.00e+00`, `relTanDiff = 0.00e+00` (10/10 cases) |
| T3 | Tangent consistency characterization (`tangentMatVec` vs residual) | `tests/mpm_matrixfree_core_check.cpp --taylor` (`T1`–`T5`): exact for `smallKin` (`3.4e-14`); for finite-step `hypo` (`bspline2` + odd-fold particles) second-order convergence of the remainder since WP-318 (`mpm tangent full`), first-order $O(\|F_{\text{rel}}-I\|)$ before it and under `reduced` |
| T4 | WP-253 bit-identical threading across `ladrunoThreads` (`1, 4, 8, 16, 24`) with serial commit and deterministic lowest-index trial refusal | `test_r28_threaded_bit_identical_and_loop_structure` (`0 ULP` across all 8 particle fields, loop-structure guard `mpm debug threads`) + `test_r28_threaded_trial_refusal_lowest_index` (`1T == 8T`) |
| T5 | Fail-closed refusals and mutation gate | Refuses FE-coupled models, two-phase u-p, plates, tractions, `rayleigh betaK != 0`, non-Newmark integrators (`HHT`/`GeneralizedAlpha`), and `gridvel`/`fix` conflicts; `MUT_ZERO` & `MUT_SCALE` caught red |

### Owned Files
- **New:** `SRC/domain/pattern/ladrunoMPM/LadrunoMPMMatrixFree.h`, `tests/mpm_matrixfree_core_check.cpp`, `tests/test_ladruno_mpm_matrixfree.py`, `Ladruno_implementation/298_mpm_matrix_free_implicit.md`, `Ladruno_implementation/ledger/{implementations,vanilla}/WP-298-mpm-matrix-free-implicit.md`.
- **Modified (fork MPM host):** `SRC/domain/pattern/ladrunoMPM/{LadrunoMPMCore.h,LadrunoMPMPattern.h,LadrunoMPMPattern.cpp,LadrunoMPMImplicit.cpp,OPS_LadrunoMPM.cpp,CMakeLists.txt}`.
- **Modified (vanilla, 1 file):** `SRC/analysis/integrator/Newmark.h` — inline `void ladrunoGetParams(double &g, double &b) const` getter (mirrors `LoadControl::ladrunoGetIncrement` from WP-232f) so matrix-free mode adopts the user's Newmark $(\gamma, \beta)$ without silent fallback.

### User Interface (`mpm` subcommands)
- `mpm mode implicit|quasiStatic -matrixFree`
- `mpm solver direct|matrixFree [-tol r] [-maxIter n] [-krylov m] [-restarts r] [-newmark g b] [-jvp tangent|fd] [-precond block|diag]`
- `mpm tangent full|reduced` (WP-318, default `full`): which tangent `-jvp tangent` multiplies; shared with the assembled solver
- `mpm info matrixFree|mfNewtonIters|mfKrylovIters|mfResEvals|mfMatVecs|mfFdFallbacks|mfNonMonotone|mfWallP2GUs|mfWallResUs|mfWallMatVecUs`
- `mpm debug trialStateless <p> <scale>`
- The two-level preconditioner (WP-1483, WP-1500, §3.1): `mpm solver matrixFree -precond twoLevel [-coarseIncrements 0|1] [-coarseAfter n]`, `mpm info mfCoarseBuilds|mfCoarseFallbacks|mfCoarseDofs|mfWallCoarseUs`, `mpm debug coarseCheck [0|1]`

---

## 3. Architecture & Determinism

`Engine::advanceMatrixFree` executes each step on the frozen step-start active grid without touching `Domain` or `LinearSOE`:

1. **Step-start P2G & deterministic transpose:** Computes supports (`ladruno_mpm::foldedSupport(..., /*wantSc=*/false)` / `particleSupport`), active-node filter (`gridIsAct` / `gridToLoc` read-only flat arrays; since WP-318 it compares weights, $2^k\sum_p S_{Ip} > c_m$, like `prepareStep`), optional empty-node renormalization, compact CSR support arrays (with `pSc`/`pdSc` allocated and populated **only for odd-fold boundary particles** via `pOddOff[p]` — measured at `14.3%–31.1%` of particles on 5-fixed-face 3D `bspline2` grids from `20×20×10` down to `8×8×5`, eliminating **`77.6%–90.2%`** of `pSc`/`pdSc` entries, and `27.1%` / **`78.7%`** saved on `20×20×10 bspline3` — and `pGhostK` allocated only when `ghostOn`), and a once-per-step node-centric transpose `(supNodePtr, supNodeEnt, supNodeP)` (plus `(corNodePtr, corNodeIdx)` for `fbar`) in strictly ascending particle order. When `ladrunoThreads > 1`, support construction, active filtering, CSR fill, `D0` push, and node-centric P2G gather (`mNode`, `ghostNode`, `vHat`, `aHat`, `fExt`, `diagK`, `blockK0`) all run via `Engine::forBlocks` (`ladruno_parallelFor`) with zero data races and exact serial summation order.
2. **Stateless residual `evalResidual`:** Computes particle kinematics, admissibility, `setTrialStrain`, stress push, and pulls back a 9-double spatial flux `P_flux = vol * (sg - pbar*I) * Fi^T` per particle; then runs `gatherNodalForce` over active nodes in ascending particle order. Under `matThreaded`, trial refusals use an atomic minimum particle index (`minFailP`) + ascending block scan → `Engine::lastMatFail` → `adapter->trialFail`, guaranteeing the lowest failing particle index is reported identically at every thread count. Non-allowlisted materials (`ElasticIsotropicPlaneStrain2D`, `LadrunoJ2`) automatically run the split path (serial materials inside `QuietSpan`, threaded transfer and `tangentMatVec`).
3. **Tangent matvec `tangentMatVec`:** Under `mpm tangent full` (WP-318, the default) it caches the exact modulus $\mathcal S$ of each particle (`hypoSpatialModulus`, $d^4$ numbers) once per Newton iteration and applies $T = \mathcal S{:}\bar L + \hat t\,\sigma - \sigma L^T$ with the F-bar terms of `318_mpm_modea_tangent.md` section 2.2, the derivative of `evalResidual`. Under `mpm tangent reduced` it is the operator of WP-298, unchanged: it caches pushed spatial $D_c$ once per Newton iteration (`buildLinearization`) and computes $J\cdot v$ on flat arrays only (zero `NDMaterial` calls!) via $O(P\cdot n_s)$ gather–multiply–scatter (`B^T D_c B` + spatial hypo geometric stress $\operatorname{tr}(L)\sigma - \sigma L^T + \Omega\sigma - \sigma\Omega$ + F-bar tangent + ghost + inertia), sharing `gatherNodalForce` for 0-ULP bit-identity across thread counts. Stagnation (`rCur > 0.35 * rPrev` twice) or line-search failure automatically falls back to FD-JVP for that Newton step.
4. **Clean final trial & serial commit:** After convergence ($\|\mathbf{g}\| \le \text{tol}\cdot\max(r_0, \|\mathbf{f}_{\text{ext}}\|_2, 10^{-12})$), runs one final clean `evalResidual(u_sol, g, saveTrial=true)` so committed material states never reflect a Krylov perturbation, then commits particle materials **serially** (WP-253 / WP-260f rule), followed by Mode-A-identical G2P and `condForce` export.
5. **When the tangent product is left (WP-1478, replaces the stagnation rule of item 3):** slow contraction alone no longer leaves it. After two Newton iterations in a row with `rCur > 0.35 * rPrev`, the next one measures the product along its own solution $du$ of the linear system, $e = \|(J_{\mathrm{fd}} - J_{\mathrm{tan}})\,du\| / \|g\|$, and takes FD-JVP for the rest of the step only if $e > 0.35$. $e$ is the part of the residual that the error of the tangent leaves unsolved, so an error below the ratio that defines "slow" cannot be the reason for the slowness, and the same number serves both. Measured: at most `0.002` on `LadrunoJ2` near collapse, mostly `0.4` to `0.8` on `LadrunoSANISAND` with ModifiedEuler. Each check costs one residual and one matvec, at most once in two iterations. `-jvp tangent`, written in the deck, skips the check: only a failed line search, which would otherwise fail the step, still takes FD-JVP (counted in `mfFdFallbacks`). Do not write it for a material with an approximate tangent: on the SANISAND decks of WP-1478 Newton then took 2 to 15 times more iterations, with more cuts. Without `-jvp` the tangent is the default and the check is on.

### 3.1 The two-level preconditioner (WP-1483, `-precond twoLevel`, off by default)

Node blocks reach one node per iteration, so the iteration count grows with the model's size and with the spread of yielding. `twoLevel` adds a coarse grid (`LadrunoMPMCoarseGrid.h`). One application is a damped node-block sweep, a coarse correction and one more sweep: three tangent products per iteration instead of one.

- **Coarse space.** The multilinear functions of the nodes with even indices (cell size $2h$), one per free component. A parent outside the step's node set (air) is left out and the other weights rescaled; a fixed parent counts as zero. Added to them (`-coarseIncrements 1`, the default) are the displacement increments of the last three accepted steps, taken by grid node and orthonormalised. Any set of columns gives a valid projection $P^T K P$, so odd cell counts, B-spline folds and the ghost layer need no special case (the folded matrix below is not such a projection): with an odd count the last node lies between a coarse node and air.
- **Coarse matrix.** Before folding (below), $P^T K P$ of the Newton iterate it is built at, summed particle by particle with the same linearized stress update the product uses, so the F-bar coupling, the geometric stress and an unsymmetric tangent are all in it. Under `mpm tangent full` that update is WP-318's exact modulus $\mathcal S$, under `reduced` the operator of WP-298, and the closing particles of `mpm opening closed` enter through the material's tangent. `mpm debug coarseCheck 1` compares every entry with $P^T(K(Px))$; `mpm debug coarseCheck` returns the largest relative error. Particles are binned by coarse cell and the bins coloured, so the sum has one order at every thread count. Bins of one colour must be apart on the fine nodes too, because the node blocks are summed there and folding does not move those; the C++ check assembles each colour backwards and compares bits.
- **Folding (WP-1500): the matrix in use is not $P^T K P$.** It is an approximation of it that keeps the $3^{nd}$-point stencil. A coarse function reaches a particle through nodes one fine cell beyond its own support, so a particle near a coarse plane sees three planes in a direction, the outermost with little weight. With GIMP and two particles a direction no particle does on a mesh that has not moved, and many do after the first step; with `bspline2` about half do in each direction from the start, with `bspline3` all. The 27-point stencil then becomes a 125-point one, and with GIMP the matrix has four times the entries and costs six times as much to factor. The outer plane that takes the smaller share of the particle's gradients is therefore extrapolated from the two others, $u_2 = 2u_1 - u_0$, in the rows as in the columns. An outer plane without a node takes no share, so it goes first, and a held node adds nothing to its plane's share.
- **What folding gives up.** Only the preconditioner is approximate: the residual, the tangent product and the convergence test are untouched, so a poor coarse matrix costs iterations, not accuracy. It cost about one iteration per solve where every solve uses it (`-coarseAfter 0`: 6 to 7 at dt 0.02, 12 to 14 at 0.05, 5.6 to 6.2 around a footing), and no solve fell back (measured with the tangent that is now `reduced`). A symmetric tangent stays symmetric. Linear fields keep their energy inside the body, and so do, next to a fixed face, the linear fields that are zero on it. Next to air, where a plane may have no node, only constant fields are exact; in the C++ check linear ones were off by up to 0.3 % of the energy below a sloping surface, and by more than half of it in a cloud of a few cells around a gap. Near nodes held inside the body, such as a footing, the extrapolation does not know that they are held, and nothing is exact in general. A coarse function whose particles were all folded away is taken out, so the correction there is left to the sweeps.
- **Folding can fail, and then the step does without it.** A loose piece of material that hangs on one row of nodes can lose that tie, and the folded matrix is then singular to round-off although $P^T K P$ is not. A folded matrix is refused if its smallest diagonal entry is below $10^{-14}$ of the largest or if it fails the test on a known solution, and dropped if ten of its cycles amplify in the solve it was built in. The step then sets up again without folding, at the price of the denser stencil, and stays so until it ends. In the first version of this change such decks ran on node blocks after ten useless cycles per solve, or did not converge.
- **Checking it.** `mpm debug coarseCheck 1` switches folding off to check the assembly; the C++ check compares the folded matrix with the exact one.
- **Solve.** Eigen's sparse LU with partial pivoting on a nested-dissection order, one thread; the increments are eliminated by a small Schur complement. The factors are tested on a known solution. That test cannot see a row that is round-off as a whole, because the right side is made from the same row; hence the test of the diagonal.
- **Node blocks and damping.** Once a step uses the coarse grid, its node blocks are those of the current tangent, collected in the same particle loop. The damping is $1.5/\rho(D^{-1}K)$, $\rho$ from Arnoldi with 10 vectors, repeated at every build. It has to be close: a sweep multiplies the largest mode's error by $1-\omega\rho$, so an estimate below $0.75\,\rho$ makes it amplify. Power iteration is not enough. In a short dynamic step the mass holds almost all modes near 1, the largest sits on a few light nodes at the free surface, and 2 to 8 power iterations returned as little as $0.42\,\rho$: one linear solve then took 800 iterations without converging where node blocks need about 30. Arnoldi gave at least $0.86\,\rho$ in 181 linearizations of three decks.
- **Reuse (WP-1500).** What one Newton iterate built (matrix, factor, node blocks, damping) serves the next ones of the step, on three conditions.
  - *It has a measure:* the solve it was made for ran on it from its first iteration, and gave its iterations per decade of the residual. A build made in the middle of a solve serves that solve only. With the default `-coarseAfter 80` that is always the first build of a step. The tail of a solve is no measure, because GMRES converges unevenly, and an aged build must not set its own: with friction and a load reversal the first iterate is elastic and the next ones slide, and a first version of this rule kept such a build for a whole step at three times the iterations.
  - *It is still cheap:* what later solves need beyond the measure adds up (a solve that needs fewer earns no credit), and at 8 extra iterations the next iterate builds anew. A build costs 13 to 17 iterations between 65,000 and 522,000 particles, the damping estimate included, so eight is on the cautious side.
  - *Reuse has not just failed:* an aged build is given up in the middle of a solve after 2 amplifying cycles, or 16 iterations over the measure. It has then saved nothing, because the solve goes on with a new build, so the next 4 iterates make their own; after the second such loss in the step 8, then 16.

  The rule counts iterations, never seconds, so a run is repeatable; no build outlives its step, so a restart needs nothing more in the pack, and a change of `mpm tangent` between two steps cannot leave a matrix of the other tangent behind.
- **Safeguard.** A cycle that leaves more of the residual than there was ($\lVert v-KMv\rVert>\lVert v\rVert$) amplifies. After ten of those in one linear solve the matrix is built again, without folding if it was folded; an aged one is renewed after two. The count is per solve: a folded matrix that amplifies fewer than ten times in the solve it was built in stays. If the unfolded one amplifies too, the linear solve goes on with node blocks and is counted in `mfCoarseFallbacks`. On the slopes and footings at most 4 % of the cycles amplify with a sound damping, and 31 to 58 % with one forced too high.
- **When it starts (`-coarseAfter n`, default 80).** A step begins on node blocks. When one linear solve has spent `n` iterations, the step turns to the coarse grid and stays on it for its remaining Newton iterations; the next step begins on node blocks again. At about 80 iterations node blocks had cost what forming and factoring the coarse matrix did before WP-1500, so a step that is easy without it pays nothing, bit for bit. The rule counts iterations and not seconds because the run must be repeatable. `-coarseAfter 0` uses the coarse grid from the first iteration.
- **Fallback.** A coarse matrix that cannot be factored, or fails the test, also without folding, leaves that linear solve on node blocks, counted in `mfCoarseFallbacks`. A finite-difference solve (`mfFdFallbacks`) always uses node blocks. In a step that has turned to the coarse grid it is not the last word: if the finite-difference iteration also leaves more than 0.35 of the residual, the tangent was not what made Newton slow, and the next iteration goes back to it.
- **Refused, not ignored:** `-jvp fd` with it, a material without a tangent, `solver direct`, its options without it. Two-phase models are refused by the matrix-free mode itself.
- **State.** `mpm reset` forgets the increments; a restart pack carries them (`tests/mpm_interface.md` §6.9). A failed or cut step leaves none.

Measured on a 12-core desktop CPU, 12 threads, `-tol 1e-5`, GIMP, F-bar, `mpm tangent full`; total time of all steps. "Before WP-1500" is `ladruno` at 0b7dc9f6b, the other columns the same code with WP-1500 merged into it. The `twoLevel` columns at the default are medians of two runs that agree within 1 %, the others one run each, all on an otherwise quiet machine; with friction the quieter run where there were two (at 14 kPa both met another load of about one core). The slope is a uniform `LadrunoJ2` slope loaded from 0 to a factor of 1.35; the settlement a square footing on Drucker-Prager soil. The shaken slope is dynamic (Newmark): a stronger slope loaded to 1.0 in four steps of 0.5 s, then a 2 Hz horizontal sine of 0.3 times the vertical acceleration.

| Case (particles) | Node blocks | `twoLevel` | Before WP-1500 | `-coarseAfter 0` |
|---|---:|---:|---:|---:|
| Slope (65,280) | 57.8 s | **17.6 s** (3.3×) | 20.9 s | 12.9 s |
| Slope (130,560) | 130.9 s | **39.8 s** (3.3×) | 52.8 s | |
| Slope, 40 m wide (522,240) | 548.6 s | **174.9 s** (3.1×) | 348.1 s | |
| Slope, half the cell size (523,264) | 1866.3 s | **230.1 s** (8.1×) | 380.2 s | |
| Settlement (131,072) | 11.4 s | **11.2 s** | 11.2 s | 10.2 s |
| Shaken slope (65,280), load ramp | 80.6 s | **17.8 s** (4.5×) | 20.4 s | 14.3 s |
| Same, 8 steps of 0.02 s | 15.0 s | **14.6 s** | 14.6 s | 14.8 s |
| Same, 8 steps of 0.05 s | 75.7 s | **54.1 s** (1.4×) | 57.2 s | 45.9 s |
| Shaken slope (130,560), 8 steps of 0.02 s | | **32.8 s** | 32.6 s | |
| Same, 8 steps of 0.05 s | | **101.8 s** | 125.2 s | |
| Shaken slope with friction (65,280), 11 strengths | 2044 s | 1435 s | **1093 s** | |

- **With friction WP-1500 is slower over the whole set, because of one step.** The slope of the last row is non-associated Drucker-Prager soil (30°, no dilation) with cohesions of 10 to 20 kPa, the same load ramp and 8 steps of 0.1 s. At 10 kPa Newton does not converge in one of the hardest steps; after 60 iterations, 19 of them by finite differences, the step is cut in half, and the run takes 672.8 s against 245.0 s. The other ten strengths take 762 s against 848 s. Single strengths go either way, from 35 % faster (13) to 12 % slower (19), because Newton takes another path through the hard steps. The cut is not proper to WP-1500: at 9.8 kPa both codes lose the same step, node blocks lose one at 10 and one at 11, to judge by the times, and at 9.6, 10.2 and 10.4 neither code does. Without a cut the coarse grid needs about as many iterations as before and a quarter fewer builds.
- **The counters do not show a cut step.** `mfNewtonIters`, `mfKrylovIters`, `mfCoarseBuilds` and `mfCoarseFallbacks` add up the accepted attempts only, so the lost one (23,410 Krylov iterations at 10 kPa) shows in the time and in `mpm info retries`. No lost attempt fell back to node blocks.
- **Krylov iterations per Newton iteration** on the slope fall from 93–260 to 21–46 (on the finer slope from 205–760 to 23–48), and do not grow from 65,000 to 522,000 particles of the same size. Newton counts differ by at most one a step from node blocks on the four slopes, and from the code before WP-1500 in the shaken steps too.
- **In dynamic steps** the coarse grid has less to do, because the mass already ties the long modes down. At dt 0.02 no solve reaches 80 iterations, so nothing changes; at 0.05 some do.
- **On a sliding slope** Newton's path is sensitive to small differences, and single steps can take several times the usual with or without the option. Over 57 strengths of an 8,128-particle J2 slope, four load steps each, the runs with folding and reuse need 4 % fewer Newton iterations in all than before WP-1500 (1,723 against 1,794) and half the builds (699 against 1,354), but in the last step, where the slope slides, single runs differ by −12 to +4 (by −12 to +5 with `-coarseAfter 0`). No step was cut and no solve fell back to node blocks, before or after.
- **With much loose material the coarse grid does not help.** A slope of 65,000 particles with loose clumps and blocks at rest on it took 155 s on node blocks; with the coarse grid, five of six steps took about 135 s and the run was not finished after 240 s, before and after WP-1500 alike. (Measured during its review with a development build and the tangent that is now `reduced`; not repeated since.)
- **Where the time goes** (40 m wide slope, 522,240 particles): products 84.4 s, residuals 30.7 s, the coarse part 34.3 s in 15 builds. Before WP-1500 the coarse part was 211.0 s in 30 builds; over the first three load steps 81 % of it was the factorization (measured with the tangent that is now `reduced`).
- **The settlement** never spends 80 iterations in one solve, so it never builds the coarse matrix. From the first iteration on, the coarse grid now makes it faster, 10.2 s against 11.2 s.
- **The default of 80 is from before WP-1500,** when a build cost more. With `-coarseAfter 0` every case of the table that was run is faster, or equal within 2 %, and so are three strengths with friction (12, 16 and 20 kPa: 93, 52 and 41 s against 108, 63 and 51 s). It has not been changed, because the cases do not cover small models or loose material.
- **Mode A**, with the tangent of #1454, takes 55.6 s for the 65,280-particle slope and 160.8 s for the one of 130,560.
- **With `mpm opening closed`** the Newton counts are not within one a step. Over four decks of 60 steps, 31 of the 240 steps differ from node blocks by more than one, 5 of them by 3, mostly towards fewer iterations, and each deck adds up to 8 to 10 % fewer. `-precond diag` against `block` also reaches 3, but only in one step, and leaves the band in 5. The larger scatter therefore comes from the coarse grid (`tests/test_ladruno_mpm_coarse_integration.py`, a strict expected failure).
- **Decks pushed far into yielding** leave the band without that law too: 47 of 832 small J2 and Drucker-Prager steps with the coarse grid, 30 with `-precond diag`.
- **Accuracy.** At a load factor of 1.35 the mean settlements with and without the coarse grid differ by 1.8e-5 to 1.9e-5 at `-tol 1e-5` (2.4e-5 on the finer slope), by 1.3e-6 at 1e-6 and by 1.2e-7 at 1e-7. The run on node blocks is the one that moves: `twoLevel` changes by 5e-8 from 1e-5 to 1e-7.
- **The increments** are a small part of it: without them a 1,016-particle slope takes 9 % more iterations (123 against 113).

---

## 4. Verification Gates (Passed at `c8bee089b`)

- **Static gates:** `python ci/check_quirk_patterns.py` → `0 finding(s)`; `python ci/check_ledger_fragments.py` → `OK (1344 fragments, 0 errors, 0 warns)`.
- **Full 5-target Windows build (`Ladruno_scripts\build.bat`, MSVC 19.44 Release at `c8bee089b`):** `OpenSees.exe` (`SHA256 5044550d...`), `OpenSeesSP.exe` (`7e7ca613...`), `OpenSeesMP.exe` (`2f30eb6e...`), `opensees.pyd` (`4a5496d36e2e7facea0bfa259bd2247dd740f0a7190660c3ef0ee23c70a29105`), and `openseesmp.pyd` (`2aab438e...`) all built and verified cleanly in `dist\`.
- **Linux `g++ 11.4` build (`esmeralda`, `build/Release/OpenSeesPy.so` with threaded MKL PARDISO at `c8bee089b`, `SHA256 2e0dfe1a9f5da2096b9094718abbd32d29db89b32d849fd7aa8c17fe0cf2e7fe`):** Full host wiring (`LadrunoMPMMatrixFree.h`, `LadrunoMPMCore.h`, `LadrunoMPMPattern.cpp`, `LadrunoMPMImplicit.cpp`, `OPS_LadrunoMPM.cpp`, `Newmark.h`) compiles, links, and passes **11/11** WP-298 runtime tests (`tests/test_ladruno_mpm_matrixfree.py` with `LADRUNO_BIN` set and `PYTHONPATH` unset, incl. 3D DP parity) + **ASan+UBSan** (4T, zero errors/UB) on Linux; every 3D WP-298 SHA-256 hash on Linux `g++ 11.4` (`661ae93b5b76`, `9d832e6d5baa`, `b75b709e3c52`, `ba84243287b2`, `dbcd1b75203f`) is **0-ULP bit-identical** to Windows MSVC 19.44, to `ee0ed13d2`, and to pre-B1 `8457e8160`.
- **Matrix-free OpenSeesPy suite (`tests/test_ladruno_mpm_matrixfree.py`):** `11 passed, 0 failed` (on Linux; `10 passed, 1 skipped` or `11 passed` on Windows):
  - 2D parity (`du`): Elastic Transient `2.81e-11`, Elastic QS `5.48e-12`, `Linear` Ramp + `Newmark(0.6)` + Ghost `3.00e-13`, DP Footing+`fbar` `2.92e-11`, Staged `LadrunoHS` `7.45e-11`, Staged `LadrunoSANISAND` `4.83e-11`.
  - Material trial-statelessness audit: 10/10 (`ElasticIsotropic`, `DruckerPrager`, `LadrunoJ2`, `LadrunoHS`, `LadrunoSANISAND` in 2D & 3D) returned `0.00e+00` / `0.00e+00`.
  - Bit-identity & loop-structure guard (`1, 4, 8` threads): `0 ULP` diff across all 8 particle fields (`x, v, V, F, R, epsHat, sigHat, sig`) on 3D `ElasticIsotropic` (`[n,n]`), 3D `DruckerPrager` (`[n,n]`), 2D `DruckerPrager+fbar` (`[n,n]`), 2D `ElasticIsotropic` (`[n,1]`), and 2D `LadrunoJ2` (`[n,1]`).
  - Two-particle trial refusal (`mpm debug failTrial` on particles `250` and `17`): identical error message naming `particle id 17` at 1T and 8T (child subprocess receives `BIN_DIR` explicitly so `LADRUNO_BIN` works without external `PYTHONPATH`).
- **Full MPM + Mode-A + Tcl regression at `c8bee089b` (`dist\bin`, 8 suites):** `164 passed, 9 skipped (Zone-B LADRUNO_MPM_GATES=1), 1 xfailed, 0 failed` (`test_ladruno_mpm_matrixfree.py`, `test_ladruno_mpm_implicit_gates.py`, `test_ladruno_mpm_implicit_engine.py`, `test_ladruno_mpm_antilocking_switch.py`, `test_ladruno_mpm_soil_admission.py`, `test_ladruno_mpm_bspline_basis.py`, `test_ladruno_mpm_wp253_threads.py`, `test_ladruno_mpm_wp258_soil_threads.py` — including all 10 Tcl `OpenSees.exe` tests).
- **Mutation gate (`tests/mpm_matrixfree_core_check.cpp`):** `MUT_ZERO` and `MUT_SCALE` both fail red.
- **Taylor test (`--taylor`, `bspline2` + 4–42 odd-fold boundary particles, $\varepsilon = 10^{-2}\dots 10^{-6}$):**
  - `T1` (`smallKin=1`, Elastic): machine-exact (`relErr = 3.40e-14`).
  - `T2`/`T3` (Large-Rot `hypo`, `25.2°`/`24.7°`, `fbar=0/1`): slope `1.000`, `relErr = 4.63e-3` / `8.06e-3`.
  - `T4`/`T5` (Plastic Non-Assoc DP `hypo`, `1.20°`/`1.36°`, `fbar=0/1`): slope `2.001`/`2.625` down to `1e-4`, flooring at `7.02e-6` / `5.61e-4` (slope ~1).
  - **Since WP-318** (`mpm tangent full`, the header's default; MinGW g++): `T2` to `T5` have slope `2.000` at the last step and `relErr = 8.99e-8` / `1.45e-7` / `5.59e-7` / `2.05e-6` at $\varepsilon = 10^{-6}$; `T1` is `3.5e-10`.

---

## 5. Evidence Tables (Homogeneous-CPU `esmeralda` Medians — Matched Accuracy)

**Headline framing:** The **algorithmic result** is the **1T matched-accuracy speedup**: **`16.9×–18.4×`** on 3D `DruckerPrager` (`6.9k–32k` particles), **`10.9×`** on 3D `LadrunoHS` (`dt = 0.025 s`), and **`9.8×`** on 3D `LadrunoHS` (`dt = 0.05 s`, both line-searched). Multi-threaded ratios (`4T–12T`) are labeled **vs current Mode A threading** because Mode A currently scales by only `1.47×–1.70×` from 1T to 12T (§5.2 breaks down why), whereas WP-298 scales `5.0×–6.2×` on the same 12 cores. **Re-baselining notice:** All speedups in §5 are measured against current Mode A; they **must be re-baselined** if a `LadrunoMPMPoint::getTangentStiff` refactor (or threaded SOE scatter / `domainChanged` refactor) lands.

**Provenance:**
- **Timed 3-run median tables (§5.1, §5.3):** Measured at `ee0ed13d2` (odd-only `pSc`/`pdSc` P2G optimization; Mode-A baseline identical to `8457e8160`) in a non-overlapping 20-second window on host **`esmeralda`** (homogeneous AMD Ryzen 9 5900X, 12 physical cores / 24T, `OMP_PROC_BIND=close OMP_PLACES=cores`; Slurm controller offline so runs executed directly on low-load homogeneous cores with physical-core pinning — every triplet spread across all 16 rows is **0.2%–5.0%** for Mode A and **0.3%–2.4%** for WP-298, well below the 10% hygiene cap).
- **Post-deduplication (`c8bee089b`) verification & Mode-A 12T phase split (§5.2):** Binary `~/wp298_bench/OpenSees/build/Release/OpenSeesPy.so` (Linux `g++ 11.4` Release + threaded Intel MKL PARDISO, **`SHA256 = 2e0dfe1a9f5da2096b9094718abbd32d29db89b32d849fd7aa8c17fe0cf2e7fe`**). Replacing `foldedSupportOddOnly` with `ladruno_mpm::foldedSupport(..., /*wantSc=*/false)` reproduced **exact 0-ULP SHA-256 identity** on all 16 rows (`661ae93b5b76`, `9d832e6d5baa`, `b75b709e3c52`, `ba84243287b2`, `dbcd1b75203f`) and matched `ee0ed13d2` timings within `≤ 1.5%` (`DP 12×12×6`: `0.144`/`0.028 s`; `16×16×8`: `0.425`/`0.080 s`; `20×20×10`: `0.893`/`0.171 s`; `HS dt=0.025`: `0.136`/`0.022 s`).

**Matched-accuracy protocol (R4-2):** For every case, the Mode-A `NormUnbalance` tolerance is set to the **loosest tolerance achieving displacement-normalized error $du \le 10^{-6}$ against a tight Mode-A `1e-6` reference**:
- 3D `DruckerPrager` (`12×12×6`, `16×16×8`, `20×20×10`): `tol = 1e-1` → `du = 1.4e-9–2.9e-8` (vs tight `1e-6` ref).
- 3D `LadrunoHS` (`8×8×5`, `dt=0.025` & `dt=0.05` `NewtonLineSearch`): `tol = 1e-4` → `du = 2.2e-8–5.3e-8` (whereas `1e-2` only reached `du = 6.5e-5` and `1e-3` reached `1.25e-6–1.80e-6`).
- Both Mode A (**WP-260f** threaded `LadrunoMPMPoint` update/residual/tangent + threaded MKL `Pardiso`) and **WP-298** (`ladrunoThreads(NT)`, relative `tol = 1e-8`) run at the same `NT`, and every row reports `NR/step` and `du` vs the tight `1e-6` reference for **both** modes.

### 5.1 3D Transient Scaling — Mode A (WP-260f + Pardiso) vs. WP-298 (`bspline2`, Steady-State s/step)

| 3D Case (Matched `tol`) | Particles / DOFs | `NT` | Mode A med `[r1, r2, r3]` (spr, `NR/st`, `du`) | **WP-298 med `[r1, r2, r3]` (spr, `NR/st`, `du`, P2G/RES/MV)** | **1T Algorithmic / vs current Mode A threading** | WP-298 Hash (`x‖sig`) |
|---|---:|---:|---:|---:|---:|---|
| `DP 12×12×6` (`dt=0.02`, 3 ss, `tol=1e-1`) | 6,912 / 4,056 | **`1`** | `2.695 s/st` `[2.665,2.799,2.695]` (`5.0%`, `3.00`, `2.9e-8`) | **`0.147 s/st`** `[0.148,0.145,0.147]` (`1.9%`, `3.00`, `1.7e-9`, `0.021/0.053/0.064`) | **`18.4×` (1T alg.)** | `661ae93b5b76` |
| | | `4` | `1.903 s/st` `[1.901,1.903,1.914]` (`0.7%`, `3.00`, `2.9e-8`) | **`0.046 s/st`** `[0.046,0.046,0.046]` (`0.4%`, `3.00`, `1.7e-9`, `0.010/0.014/0.017`) | `41.3×` *(vs curr. Mode A)* | `661ae93b5b76` *(0 ULP)* |
| | | `8` | `1.817 s/st` `[1.809,1.817,1.822]` (`0.7%`, `3.00`, `2.9e-8`) | **`0.034 s/st`** `[0.034,0.034,0.034]` (`0.8%`, `3.00`, `1.7e-9`, `0.009/0.008/0.012`) | `53.4×` *(vs curr. Mode A)* | `661ae93b5b76` *(0 ULP)* |
| | | `12` | `1.822 s/st` `[1.810,1.832,1.822]` (`1.2%`, `3.00`, `2.9e-8`) | **`0.028 s/st`** `[0.028,0.028,0.028]` (`0.8%`, `3.00`, `1.7e-9`, `0.008/0.006/0.008`) | `65.9×` *(vs curr. Mode A)* | `661ae93b5b76` *(0 ULP)* |
| `DP 16×16×8` (`dt=0.02`, 2 ss, `tol=1e-1`) | 16,384 / 8,670 | **`1`** | `7.511 s/st` `[7.477,7.539,7.511]` (`0.8%`, `3.50`, `1.4e-9`) | **`0.423 s/st`** `[0.423,0.423,0.420]` (`0.7%`, `3.50`, `2.9e-10`, `0.057/0.155/0.187`) | **`17.8×` (1T alg.)** | `9d832e6d5baa` |
| | | `8` | `5.132 s/st` `[5.132,5.152,5.131]` (`0.4%`, `3.50`, `1.4e-9`) | **`0.095 s/st`** `[0.094,0.096,0.095]` (`1.7%`, `3.50`, `2.9e-10`, `0.024/0.026/0.032`) | `54.0×` *(vs curr. Mode A)* | `9d832e6d5baa` *(0 ULP)* |
| | | `12` | `5.123 s/st` `[5.123,5.118,5.138]` (`0.4%`, `3.50`, `1.4e-9`) | **`0.080 s/st`** `[0.080,0.080,0.079]` (`1.2%`, `3.50`, `2.9e-10`, `0.022/0.021/0.023`) | `64.3×` *(vs curr. Mode A)* | `9d832e6d5baa` *(0 ULP)* |
| `DP 20×20×10` (`dt=0.02`, 2 ss, `tol=1e-1`) | **32,000 / 15,876** | **`1`** | `15.349 s/st` `[15.464,15.349,15.322]` (`0.9%`, `3.50`, `4.9e-9`) | **`0.906 s/st`** `[0.911,0.889,0.906]` (`2.4%`, `3.50`, `5.9e-10`, `0.109/0.317/0.434`) | **`16.9×` (1T alg.)** | `b75b709e3c52` |
| | | `8` | `10.711 s/st` `[10.848,10.688,10.711]` (`1.5%`, `3.50`, `4.9e-9`) | **`0.201 s/st`** `[0.202,0.201,0.199]` (`1.1%`, `3.50`, `5.9e-10`, `0.048/0.053/0.073`) | `53.2×` *(vs curr. Mode A)* | `b75b709e3c52` *(0 ULP)* |
| | | `12` | `10.266 s/st` `[10.257,10.266,10.340]` (`0.8%`, `3.50`, `4.9e-9`) | **`0.170 s/st`** `[0.172,0.170,0.169]` (`1.8%`, `3.50`, `5.9e-10`, `0.043/0.045/0.054`) | `60.6×` *(vs curr. Mode A)* | `b75b709e3c52` *(0 ULP)* |
| `LadrunoHS 8×8×5` (`dt=0.025`, 3 ss, `tol=1e-4`) | 2,560 / 1,701 | **`1`** | `1.473 s/st` `[1.467,1.473,1.473]` (`0.4%`, `5.00`, `5.3e-8`) | **`0.135 s/st`** `[0.135,0.136,0.135]` (`0.8%`, `5.00`, `2.4e-9`, `0.007/0.068/0.056`) | **`10.9×` (1T alg.)** | `ba84243287b2` |
| | | `8` | `0.850 s/st` `[0.850,0.850,0.862]` (`1.4%`, `5.00`, `5.3e-8`) | **`0.028 s/st`** `[0.028,0.028,0.028]` (`0.4%`, `5.00`, `2.4e-9`, `0.003/0.010/0.010`) | `30.7×` *(vs curr. Mode A)* | `ba84243287b2` *(0 ULP)* |
| | | `12` | `0.866 s/st` `[0.866,0.866,0.865]` (`0.2%`, `5.00`, `5.3e-8`) | **`0.022 s/st`** `[0.022,0.022,0.022]` (`0.3%`, `5.00`, `2.4e-9`, `0.003/0.007/0.008`) | `39.5×` *(vs curr. Mode A)* | `ba84243287b2` *(0 ULP)* |

*Note on odd-only `pSc`/`pdSc` optimization (`ee0ed13d2`, deduplicated into `foldedSupport(..., wantSc=false)` in `a1c8cadad`):* Measured odd-fold particle fractions are **`14.26%`** (`20×20×10`), **`17.60%`** (`16×16×8`), **`22.97%`** (`12×12×6`), and **`31.09%`** (`8×8×5`) on 5-fixed-face `bspline2` grids (saving **`77.6%–90.2%`** of `pSc`/`pdSc` entries). Compacting odd-fold storage cut 8T/12T `P2G` by **`1.80×–1.93×`** (`20×20×10` 12T: `0.082 → 0.043 s`) and improved `RES` cache locality (`0.460 → 0.317 s` at 1T), lifting 1T algorithmic DP speedups from `13.8×–16.2×` to **`16.9×–18.4×`** and 12T ratios vs current Mode A threading from `45.8×–47.3×` to **`60.6×–65.9×`** with exact 0-ULP hash identity.

*Note on local `nmb` `16×16×8` 8T check (R4-1c):* An earlier unpinned shared-workstation run showed `16×16×8` Mode A slower at 8T than 1T. A dedicated P-core-pinned (`0xFFFF`) diagnostic on `nmb` (`MKL=1` vs `MKL=8`) confirmed zero MKL oversubscription and clean monotonic Mode-A scaling (`10.672 s/st` at `1T/MKL=1`, `10.295 s/st` at `1T/MKL=8`, `7.408 s/st` at `8T/MKL=1`, `7.398 s/st` at `8T/MKL=8`), matching `esmeralda` (`7.511 → 5.132 s/st`, `1.46×`). The earlier inversion was concurrent shared-workstation interference plus hybrid P/E-core placement.

### 5.2 Mode-A Phase Split at 1T vs 12T (Where Current Mode-A Threading Stops)

Measured on **`esmeralda`** at `c8bee089b` (`SHA256 2e0dfe1a...`, 2 steady steps, fresh subprocesses with `OMP_NUM_THREADS=NT MKL_NUM_THREADS=NT` and `ops.profiler("start")` shallow mode so `ladrunoThreadedFELoop` executes on all 12 threads; serial `soe.addA` scatter floor measured via 1T `ops.profiler("start", "-deep")` on the identical binary because `-deep` disables `ladrunoThreadedFELoop` per `LadrunoThreadedAssembly.cpp:113` while `soe.addA` itself runs in strict serial order at every thread count per lines 220–228):

| 3D Mode-A Case (2 ss) | `NT` | Total (`root`) | `formTangent` total | — serial `soe.addA` floor *(1T `-deep`)* | — parallel `getTangent` + chunk | `domainChanged` *(serial)* | `linearSolve` (`factor` / `sym` / `tri`) | `mpm.a.prepare` *(serial)* | Other (`formUnb` + `upd` + `newSt` + `com`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `DP 12×12×6` | `1T` | `2.896 s/st` | `1.924` (66.4%) | `0.770` (26.6%) | `1.154` | `0.537` (18.5%) | `0.236` (8.2%) | `0.055` | `0.144` |
| | **`12T`** | **`1.826 s/st`** (`1.59×`) | **`1.055`** (57.8%) | **`0.770` (42.2%)** | `0.285` (`~4.0×`) | **`0.544` (29.8%)** | `0.101` (5.5%, `2.33×`) | `0.059` (3.2%) | `0.066` |
| `DP 16×16×8` | `1T` | `8.397 s/st` | `5.305` (63.2%) | `2.324` (27.7%) | `2.981` | `1.352` (16.1%) | `1.242` (14.8%) | `0.135` | `0.363` |
| | **`12T`** | **`5.142 s/st`** (`1.63×`) | **`3.124`** (60.7%) | **`2.324` (45.2%)** | `0.800` (`~3.7×`) | **`1.351` (26.3%)** | `0.371` (7.2%, `3.35×`) | `0.134` (2.6%) | `0.160` |
| `DP 20×20×10` | `1T` | `18.638 s/st` | `10.666` (57.2%) | `4.777` (25.6%) | `5.889` | `2.710` (14.5%) | `4.287` (23.0%) | `0.267` | `0.708` |
| | **`12T`** | **`10.350 s/st`** (`1.80×`) | **`6.232`** (60.2%) | **`4.777` (46.2%)** | `1.455` (`~4.0×`) | **`2.609` (25.2%)** | `0.950` (9.2%, `4.51×`) | `0.257` (2.5%) | `0.296` |
| `HS 8×8×5` | `1T` | `1.553 s/st` | `1.160` (74.7%) | `0.415` (26.7%) | `0.745` | `0.187` (12.0%) | `0.070` (4.5%) | `0.021` | `0.115` |
| | **`12T`** | **`0.876 s/st`** (`1.77×`) | **`0.587`** (67.0%) | **`0.415` (47.4%)** | `0.172` (`~4.3×`) | **`0.186` (21.2%)** | `0.041` (4.7%, `1.70×`) | `0.021` (2.4%) | `0.040` |

**Why Mode A caps at `1.5×–1.8×` on 12 cores:** `LadrunoMPMPoint::getTangentStiff` compute threads cleanly (`~3.7×–4.3×` across 12 cores) and MKL PARDISO `soe.factor` threads cleanly (`3.93 → 0.65 s`, `6.1×` on `20×20×10`). However, two strictly serial floors remain unthreaded in Mode A: (1) **ordered serial SOE scatter (`PARDISOGenLinSOE::addA`)** of every dense $81\times 81$ particle matrix (`42.2%–47.4%` of 12T wall), and (2) **per-step `Domain::domainChanged()`** (`dc.numberDOF` + `dc.setSize` + `dc.s.graph`: `21.2%–29.8%` of 12T wall). Together, those two serial floors are **`68.6%–72.0%` of Mode-A 12T wall time**, whereas WP-298 eliminates both (zero sparse matrix, zero `domainChanged`).

### 5.3 Robustness Comparison (`LadrunoHS` `8×8×5`, `dt = 0.05 s`, 2 Steps — Both Line-Searched, Matched `tol = 1e-4`)
With undamped `algorithm("Newton")`, Mode A 2-cycled (`Norm = 88.66`) on `LadrunoHS`'s yield-cap corner at `dt = 0.05 s` and cut the step (for both `smallKin=0` and `smallKin=1`). Pairing Mode A with `algorithm("NewtonLineSearch", "-tol", 0.8)` at matched `tol = 1e-4` removes the cut completely, giving a clean like-for-like comparison on `esmeralda` (median of 3 runs, 0 cuts in both):

| `NT` | Mode A (`NewtonLineSearch -tol 0.8`, `tol=1e-4`, `NR=6.00/st`, `du=2.2e-8`) | **WP-298 (Armijo backtracking, `NR=5.50/st`, `du=4.7e-9`)** | **1T Algorithmic / vs current Mode A threading** | WP-298 Hash |
|---:|---:|---:|---:|---|
| **`1`** | `3.502 s` `[3.511,3.502,3.500]` (`spr 0.3%`, 0 cuts) | **`0.358 s`** `[0.360,0.358,0.357]` (`spr 0.6%`, 0 cuts) | **`9.8×` (1T alg.)** | `dbcd1b75203f` |
| `8` | `2.012 s` `[2.012,2.018,2.011]` (`spr 0.4%`, 0 cuts) | **`0.076 s`** `[0.076,0.075,0.076]` (`spr 0.5%`, 0 cuts) | `26.6×` *(vs curr. Mode A)* | `dbcd1b75203f` *(0 ULP)* |
| `12` | `1.995 s` `[1.984,1.995,1.995]` (`spr 0.5%`, 0 cuts) | **`0.060 s`** `[0.060,0.060,0.060]` (`spr 0.3%`, 0 cuts) | `33.2×` *(vs curr. Mode A)* | `dbcd1b75203f` *(0 ULP)* |

### 5.4 3D Quasi-Static Footing (Zero Inertia, 1T, 0 Cuts — Shared Workstation, Provisional)
`mode quasiStatic -matrixFree` (1 geostatic + 3 steps `dz = -0.004 m`, `bspline2` DP, local `nmb` 1T):
- `6×6×4` (1,152 p): Pardiso `0.574 s/st` vs WP-298 `0.075 s/st` (**`7.7×`**), `kry/NR = 22.2`, `du = 2.18e-08`.
- `8×8×5` (2,560 p): Pardiso `1.457 s/st` vs WP-298 `0.178 s/st` (**`8.2×`**), `kry/NR = 28.1`, `du = 1.73e-08`.
- `10×10×6` (4,800 p): Pardiso `2.860 s/st` vs WP-298 `0.327 s/st` (**`8.8×`**), `kry/NR = 28.5`, `du = 4.85e-08`.

### 5.5 Residual-Loop Thread Scaling (`0-ULP` Bit-Identical)
- `esmeralda` OpenSeesPy (`ee0ed13d2`, `1 → 4 → 8 → 12` physical cores, Table 5.1): `RES` scales **`7.0×`–`9.7×`** (`DP 12×12×6`: `0.053 → 0.006 s`, `DP 20×20×10`: `0.317 → 0.045 s`, `LadrunoHS 8×8×5`: `0.068 → 0.007 s`); `MV` scales **`7.0×`–`8.1×`**; `P2G`/`RES`/`MV` are balanced at 12T (`25% / 26% / 32%` on `20×20×10`).
- Standalone 24-thread `esmeralda` (`g++ -O3 -fopenmp -ffp-contract=off`, `20×20×10` = 32,000 p, toy DP): `bspline2` `RES` `3.396s → 0.933s (4T) → 0.483s (8T) → 0.381s (24T, 8.9×)`; `bspline3` `RES` `4.307s → 1.162s (4T) → 0.679s (8T) → 0.467s (24T, 9.2×)`.

---

## 6. Known Limits

1. **Single-phase, uncoupled MPM only:** Coupled FE–MPM (`domainHasFreeDOF`), two-phase u-p, plates, tractions, `rayleigh betaK != 0`, and non-Newmark transient integrators (`HHT`/`GeneralizedAlpha`) are explicitly refused and remain on Mode A / Route S.
2. **Material threading allowlist (WP-253 / WP-260f §9):** `ElasticIsotropicPlaneStrain2D` (2D elastic) and `LadrunoJ2` do not answer `ladrunoThreadSafeForm()`, so their `evalResidual` material calls stay serial while transfer and `tangentMatVec` thread (`mpm debug threads == [NT, 1]`).
3. **Slender / very large quasi-static 3D grids:** Nodal block-Jacobi / diagonal preconditioning handles compact 3D quasi-static soil blocks well (`kry/NR ≈ 22–29` up to 5k particles), but Krylov counts grow as $O(N_x)$ on slender bending or `20×20×10+` quasi-static grids without a coarse solver. `-precond twoLevel` (§3.1) is that solver.
4. **Coarse factor (WP-1483, WP-1500):** the coarse matrix is factored on one thread. With the folded matrix that is about 1 s at 522,000 particles (25,000 coarse unknowns), and with reuse 7 % of the run on the 40 m wide slope, so threads were left out. The cost still grows faster than the model; one much larger would want them, or a third level.

---

## 7. Pre-Upstream Checklist (R4-4 & R5)

- [x] **Homogeneous `esmeralda` headline table (R4-1d / R4-2 / R5-1):** Completed on AMD Ryzen 9 5900X (`OMP_PROC_BIND=close OMP_PLACES=cores`), leading with 1T algorithmic matched-accuracy speedups (`16.9×–18.4×` DP, `9.8×–10.9×` HS), 12T column labeled "vs current Mode A threading", Mode-A 1T vs 12T phase split added (§5.2), re-baselining notice stated, and 0-ULP identity re-proved at `c8bee089b` (`SHA256 2e0dfe1a...`).
- [x] **Local 5-target Windows build (`Ladruno_scripts\build.bat`, serialized per WP-260 plan §0):** All 5 targets (`OpenSees.exe`, `OpenSeesSP.exe`, `OpenSeesMP.exe`, `opensees.pyd`, `openseesmp.pyd`) built cleanly at `c8bee089b` (SHA-256 recorded).
- [x] **Linux `g++` build of OpenSees with WP-298 host wiring + `Newmark.h`:** `build/Release/OpenSeesPy.so` (`SHA256 2e0dfe1a...`) built cleanly with `g++ 11.4` + threaded MKL PARDISO on `esmeralda`, passing **11/11** WP-298 runtime tests (`LADRUNO_BIN` only, no `PYTHONPATH`) + ASan+UBSan (4T) + `MUT_ZERO`/`MUT_SCALE` with 0-ULP cross-OS SHA-256 identity.
- [x] **Mode-A + WP-253 + WP-258 + Tcl regression suites at `c8bee089b` (`dist\bin`):** `164 passed, 9 skipped (LADRUNO_MPM_GATES=1), 1 xfailed, 0 failed` across all 8 MPM suites (including all 10 Tcl tests).
- [x] **Static & naming gates:** `check_quirk_patterns.py` (`0` findings), `check_ledger_fragments.py` (`0` errors, `0` warns), fork-facing naming check passes with zero legacy/research-label hits in WP-298 fork files.
- [x] **Out-of-scope Mode-A tangent finding separated:** Removed from WP-298 Known Limits and left as a paused standalone proposal for the owner (*factor `LadrunoMPMPoint::getTangentStiff`'s $O(n_s^2)$ `B^T D B` assembly*); zero Mode-A files modified in WP-298.
- [ ] **Owner action (not agent-run):** Open WP-298 issue/PR from `wp/298-mpm-matrix-free-implicit` against `ladruno` (reserving WP-298) and confirm Zone-A CI green.
