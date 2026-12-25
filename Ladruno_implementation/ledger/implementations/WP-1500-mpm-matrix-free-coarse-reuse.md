---
wp: WP-1500
title: "WP-1500: a cheaper coarse grid for large matrix-free MPM models"
pr: "#1502"
date: 2026-12-25
status: "draft"
section: "table"
---
| **WP-1500 — a cheaper coarse grid for large matrix-free MPM models** (program #1075, issue #1500, follow-up to WP-1483 #1484; design `Ladruno_implementation/298_mpm_matrix_free_implicit.md` §3.1). At 522,000 particles the coarse part of `-precond twoLevel` was 55 to 65 % of the run, about four fifths of it the factorization. The matrix was four times denser than it needs to be: once the particles have moved, many see three coarse planes in a direction, and the 27-point stencil becomes a 125-point one. **Folding:** the outermost plane is extrapolated from the two others, which keeps the 27-point stencil and is exact for linear fields. **Reuse:** what one Newton iterate built (matrix, factor, node blocks, damping) serves the next ones of the step until it has cost 8 extra iterations; the rule counts iterations, so runs are repeatable, and no build outlives its step, so the restart pack is unchanged. No new option; without `twoLevel` bit for bit as before. `mpm debug coarseCheck 1` checks the unfolded assembly. Measurements follow with the final build. | MPM engine (solver) | — | `SRC/domain/pattern/ladrunoMPM/{LadrunoMPMCoarseGrid.h,LadrunoMPMMatrixFree.h}`, `tests/{test_ladruno_mpm_coarse_grid.py,test_mpm_matrixfree_core_cpp.py,mpm_matrixfree_core_check.cpp,mpm_interface.md}` | draft | [#1502](https://github.com/nmorabowen/OpenSees/pull/1502) |
