---
wp: WP-1625
title: "WP-1625: the coarse grid of the matrix-free MPM solver keeps its build over a GMRES restart"
pr: "#1679"
date: 2026-12-31
status: "shipped"
section: "table"
---
| **WP-1625 — the coarse grid keeps its build over a GMRES restart; `-coarseAfter` stays at 80** (program #1075, issue #1625, follow-up to WP-1500 #1502; design `Ladruno_implementation/298_mpm_matrix_free_implicit.md` §3.1). **Fix:** with `-precond twoLevel` a build is given up after amplifying cycles, and the first direction after a GMRES restart counted as one although a sound build amplifies most of those (279 of 488 with friction, none of 14,719 later ones). It no longer counts. On a small slope at `-krylov 6` 15 builds become 11, and at `-krylov 3` 48 fallbacks to node blocks become none. Runs whose solves stay within `-krylov`, and all runs without `twoLevel`, are bit for bit as before. **Default:** 0, 10, 20, 40 and 80 were timed by a rule written before the runs, no case more than 5 % slower. 0 takes 9 to 41 % less time in static models of 65,000 particles and more, but 18 to 24 % more in shaking steps of four wave crossings of a cell and up to 47 % more in small settlements; the middle values, a start by counts and a split by mode (0 in `quasiStatic`) fail too. So the default stays, and the guide says when to give 0. The option may be changed between two `mpm analyze` calls, for example 0 for the weight of a large model and 80 for the shaking. The restart pack is unchanged. | MPM engine (solver) | — | `SRC/domain/pattern/ladrunoMPM/LadrunoMPMMatrixFree.h`, `tests/test_ladruno_mpm_coarse_grid.py` | shipped | [#1679](https://github.com/nmorabowen/OpenSees/pull/1679) |
