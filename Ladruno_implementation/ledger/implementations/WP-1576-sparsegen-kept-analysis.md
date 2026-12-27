---
wp: WP-1576
pr: "#1582"
title: "system SparseGEN follows the model under a kept analysis"
date: 2026-12-27
status: "shipped"
section: "table"
---
| **`system SparseGEN` under a kept analysis (WP-1576)**: after any change of the domain the second set-up factorized the new matrix with the elimination tree of the old one: a wrong answer with return code 0, a step that did not converge, a crash or a run that never came back. `eigen` after an `analyze` gave wrong eigenvalues on a model that never changed. MPM mode A met this by itself, because the active grid changes as the body moves. Repaired with the upstream commit `32e35012a`, taken over as it is (vanilla row in `vanilla/WP-1576-superlu-fact-before-preorder.md`). It also repairs `-symm`, which ended the process at the second factorization of every deck tried. The test runs quad meshes that grow, shrink, keep their size with another graph, and change nine times in a row, and `eigen` between steps, static and transient, with every `-permSpec` and with `-symm`, and two MPM decks (`implicit`, `quasiStatic`) with a moving body, each against UmfPack in a process of its own. On the old build all 25 cases fail; on the repaired one the largest difference to UmfPack is 1.2e-14, relative. Quirk "`system SparseGEN` gives a wrong answer after the model changed under a kept analysis". | bug fix (upstream) | — | `SRC/system_of_eqn/linearSOE/sparseGEN/SuperLU.{h,cpp}`, `tests/test_sparsegen_kept_analysis.py` | draft | #1582 |
