---
title: WP-260g mixed-precision MUMPS — cluster handoff (cold-resume map)
project: Ladruno
status: in-progress
owner: nmora
updated: 2026-12-16
tags:
  - handoff
  - solver
  - mumps
  - mixed-precision
  - wp-260g
---

# WP-260g — cluster handoff

Read this first on resume. The design, the guard derivation and the local numbers are in
[[194_ladruno_mumps_mixed_precision_adr]] §8; the program gate is
[[260_ladruno_solver_acceleration_adr]] §0.5. The work is draft PR #1345, branch
`wp/260g-mixed-precision-mumps` (commits `92d00a474`, `009450bfa`). Nothing is merged, and
DMUMPS stays the default.

## Where it stands

The code is done and tested on Windows, and the open question is now the production deck.
`system Mumps -precision single -refine gmres` does one FP32 solve per Newton iteration, checks
it with one componentwise backward-error guard (τ = 2⁻¹² for fresh and reused factors alike),
refines with restarted, distributed GMRES-IR when the guard trips, and falls back to DMUMPS
when GMRES-IR cannot meet τ. The OpenSeesSP deadlock that P1 shipped is fixed, both parsers
fail closed, and 19 new tests pass in `tests/test_wp260g_mumps_mixed.py`, next to the
WP-194, WP-190, WP-260a, WP-188 and WP-173 suites.

Two facts change what the cluster run has to measure, so read them before planning it:

- **The guard does not bound the forward error.** ω is a backward error. A k = 0 FP32 solve
  passes τ even when it is far from the FP64 answer, because the forward error can reach
  cond(A)·ω. On the test cantilever the even-stiffness case is 5 % off DMUMPS and needs 40
  ModifiedNewton solves where DMUMPS needs 12. At a 1000× stiffness contrast it is 86 % off and
  does not converge, and no guard trips in either case
  (`test_guard_bounds_backward_error_not_forward_error`, ADR-194 §8.3). Wall time per solve
  can therefore improve while Newton iterations per step get worse, so the A/B must count both.
- **P1's speedup does not measure this configuration.** P1's ω tail (fresh max 3.35e-4,
  reused max 1.36e-3) sits above τ = 2.4e-4, so the guard will trip and GMRES-IR will run on
  the production deck. P1 saw zero GMRES triggers because its guard was looser. Its
  G = 1.137× (900 steps, 700 of them at 2–8× production dt) is the prior, not the answer.

The Newton-divergence fallback trigger listed in the scoping amendment was dropped rather
than built (ADR-194 §8.4). The SOE sees one right-hand side at a time and cannot tell a
diverging Newton from a growing load step. That departure needs the owner's sign-off before
merge.

## What the next session does, in order

1. **Get an s+d MUMPS 5.9.0 prefix on esmeralda.** `build_linux_mumps_mixed.sh` refuses a
   prefix that does not hold `libdmumps.a`, `libsmumps.a`, `libmumps_common.a` and
   `libpord.a` itself, and refuses symlinks. P1's `build_p1.sh` symlinked `libsmumps.a` from
   `.../gpu_mixed/opt/lib/` into a layout over
   `/mnt/leviathanchest/nmorabowen/toolchains/mumps-5.9.0-metis`, so check whether that prefix
   has its own `libsmumps.a` first. If it does not, rebuild MUMPS there with both arithmetics.
2. **Run the Linux build script** on the PR branch:
   `LADRUNO_SRC=… LADRUNO_BUILD=… LADRUNO_MUMPS_PREFIX=… LADRUNO_STACK=/mnt/covadongaflash/software/stack/debian13 bash Ladruno_scripts/build_linux_mumps_mixed.sh`.
   It has never run. Check that `configure.log` carries the `Ladruno WP-260g:` lines naming
   the prefix's `libsmumps.a`, and record the md5. P1's binary came from an unscripted
   incremental link after a logged BUILD_FAIL, so this step is what makes the result
   traceable.
3. **Run the whole-record A/B** of the production deck on `ranks16_port`: 16×1 bound cores,
   production dt, all 28,040 steps. Use two arms, DMUMPS and
   `-precision single -refine gmres -stats` at the default τ, and run them in both orders.
   P1's `run_p1_ranks16.sbatch` (opensees-solver vault, try `work/gemini/scoping-r3-p1`,
   `prototypes/phase0/p1_260g_insitu/`) is the template. Change its dt schedule to
   production and its grep to the new `-stats` fields.
4. **Report against the gate.** G = wall(DMUMPS) / wall(260g) ≥ 1.10 (ADR-260 §0.5), and from
   the `-stats` summaries:
   - guard trips, GMRES iterations and FP64 fallbacks;
   - **Newton iterations per step, 260g against DMUMPS**, by segment;
   - the ω histogram;
   - EDP drift against the DMUMPS arm.
5. **Decide.** If G clears 1.10 and Newton iterations per step stay level, write the result
   into ADR-194 §7/§8.9, take the PR out of draft and let Zone-A run. If iterations rise or
   fallbacks are frequent, the forward-error gap is real on this deck. The follow-up is then
   the algorithm-level trigger of §8.4 or a forward-error estimate, not a looser τ.

## Traps found on the way (ledger fragments in the PR)

- Under OpenSeesMP, `numberer Plain` converges silently to a wrong answer, because each rank
  numbers its own DOFs (relative error 0.999 on the test deck, no warning). Use
  `ParallelPlain`, `ParallelRCM` or `LadrunoParallelPlain`, and check any new parallel deck
  once against a serial solve.
- Under OpenSeesSP, `getNP` still reports every rank, so a deck that splits elements by
  `getPID` builds only part of the model on rank 0. Build the whole model there and let
  OpenSeesSP partition it.
- The Windows build needs `set LADRUNO_MUMPS_PREFIX=C:\Users\nmb\toolchains\mumps-5.9.0-metis-sd`
  before `Ladruno_scripts\build.bat`. This PR's binaries link `smumps.lib` md5
  `e5ef3eb88e1d0c1ac4a5f35776c67115`.

## Not on this branch

The scoping record behind 260g (Tracks B–E, the round-1 to round-3b reviews, P1's raw logs
and `p1_insitu_results.json`) lives in the opensees-solver apeWorkbench vault
(`C:\Users\nmb\Documents\gitAPE\opensees-solver`). Gemini's master report and P1 are on try
`work/gemini/scoping-r3-p1`, and Claude's reviews and sign-off are on
`work/claude/scoping-review-r3`. Both are waiting for Put in the vault.
