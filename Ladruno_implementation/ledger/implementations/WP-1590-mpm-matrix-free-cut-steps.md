---
wp: WP-1590
title: "WP-1590: a cut step of the matrix-free MPM solver says so, and its work is counted"
pr: "#1626"
date: 2026-12-28
status: "draft"
section: "table"
---
| **WP-1590 — a cut step of the matrix-free MPM solver says so, and its work is counted** (program #1075, issue #1590, follow-up to WP-298 #1294). `mpm analyze` with the matrix-free solver halved a failed step in silence, and the `mpm info mf*` counters held the accepted attempts only, so a run could look cheap by its counts while one lost attempt took most of its time. **Message:** every cut prints one line in the wording of the assembled solver (time, new dt, cut k of n), with the reason, the refusing particle if there is one, and the lost Newton iterations, Krylov iterations and seconds. **Counters:** `mfNewtonIters`, `mfKrylovIters`, `mfResEvals`, `mfMatVecs`, `mfFdFallbacks`, `mfNonMonotone`, `mfCoarseBuilds`, `mfCoarseFallbacks` and the `mfWall*` times now mean work done: every attempt is added once by one function, also the last one when the cuts run out and the one that aborts the run. **Runs with a cut step show higher counts than before**; the others are unchanged. `g2p`, `acceptedSteps`, `gridNodes`, `dtHistory` and `mfCoarseDofs` still describe accepted steps. No new counter, no change of the restart pack, and the solution is bit for bit the same. | MPM engine (solver) | — | `SRC/domain/pattern/ladrunoMPM/{LadrunoMPMPattern.h,LadrunoMPMPattern.cpp,LadrunoMPMMatrixFree.h,OPS_LadrunoMPM.cpp}`, `tests/{test_ladruno_mpm_matrixfree_cuts.py,mpm_implicit_interface.md}` | draft | [#1626](https://github.com/nmorabowen/OpenSees/pull/1626) |
