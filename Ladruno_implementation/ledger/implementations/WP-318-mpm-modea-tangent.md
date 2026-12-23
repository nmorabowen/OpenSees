---
wp: WP-318
title: "WP-318: MPM mode A -- the exact tangent, a collapse criterion, a mass cut-off that compares weights"
pr: "#1454"
date: 2026-12-23
status: "draft"
section: "table"
---
| **WP-318 — MPM mode A: the exact tangent, a collapse criterion, a mass cut-off that compares weights** (program #1075; brief `Ladruno_implementation/318_mpm_modea_tangent.md`, Amendment 1). **State: specification, oracle and gates; the C++ follows.** **Criterion:** collapse is the load factor where the secant ratio `λ c_el / W` (W the volume mean settlement) falls to 1/3, chosen on the finite element model alone: N_s 5.5657 / 5.5256 / 5.5041 at 8 / 16 / 32 cells, 0.04 to 0.08 % under the plateau. **Tangent:** `mpm tangent full\|reduced`, default `full` = the exact linearisation of the hypo update (polar spin, midpoint terms, F-bar terms), in place of today's `L σ` term; `reduced` = today's matrix bit for bit. Closed form against the complex step: 2e-15; today's matrix is off by 6e-4 to 7e-2 on strained blocks. The F-bar terms of WP-232j are not the derivative of their own force (2e-3 to 8e-2); its gate compared them with an error as large. `full` on symmetric storage is refused; `betaK` damping keeps `reduced`, because it is in the residual. **Cut-off:** a node is active when `2^k Σ_p S_Ip > c_m`: no density, no particle size; equal masses keep their bits. | MPM engine (mode A) | — | `Ladruno_implementation/318_mpm_modea_tangent.md`, `tests/mpm_slope_collapse.py` (+ `_fe.txt`), `tests/mpm_modea_tangent_reference.py` (+ `_cases.txt`), `tests/mpm_modea_tangent_kernel_check.cpp`, `tests/ladruno_mpm_modea_tangent_harness.py`, `tests/test_ladruno_mpm_modea_tangent.py`, `tests/test_mpm_matrixfree_core_cpp.py` | draft | [#1454](https://github.com/nmorabowen/OpenSees/pull/1454) |
