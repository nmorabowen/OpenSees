---
wp: WP-1576
pr: "#1582"
title: "SuperLU.cpp/.h: upstream 32e35012a, Fact is set before sp_preorder() in setSize()"
date: 2026-12-27
files: ["`SRC/system_of_eqn/linearSOE/sparseGEN/SuperLU.cpp`", "`SRC/system_of_eqn/linearSOE/sparseGEN/SuperLU.h`"]
---
| `SRC/system_of_eqn/linearSOE/sparseGEN/SuperLU.cpp` | Upstream commit `32e35012a` (OpenSees/OpenSees #1809), cherry-picked with its author. `setSize()` sets `options.Fact = DOFACT` before `sp_preorder()`, which makes the elimination tree only then; before, every set-up after a factorization used the old tree, or memory that was never set if the system had grown. What the previous set-up made is freed: `AC`, `A`, `B` and `stat` leaked, 8 to 10 kB per set-up with 840 equations; `L` and `U` leaked with `-symm` only, and still do for each factorization that refuses a singular matrix before the first good one (upstream has it so; memory only). The `GlobalLU_t` that `dgstrf()` reads with `-symm` is a zeroed member instead of a local that nobody set. **No `// Ladruno` mark on purpose:** both files are upstream's to the byte, so the next upstream sync merges them without a conflict; take upstream's side. Issue #1576; test `tests/test_sparsegen_kept_analysis.py`. | #1582 |
| `SRC/system_of_eqn/linearSOE/sparseGEN/SuperLU.h` | Same upstream commit: `freeFactorsAndMatrices()`, `statInitialized` and the member `Glu`. | #1582 |
