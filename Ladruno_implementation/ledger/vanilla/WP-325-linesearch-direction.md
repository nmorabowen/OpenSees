---
wp: WP-325
title: "NewtonLineSearch searches along the Newton step, with one sign, and never hands less than that step to the convergence test"
date: 2026-12-23
files: ["`SRC/analysis/algorithm/equiSolnAlgo/NewtonLineSearch.cpp`", "`SRC/analysis/algorithm/equiSolnAlgo/LineSearch.h`", "`SRC/analysis/algorithm/equiSolnAlgo/BisectionLineSearch.cpp`", "`SRC/analysis/algorithm/equiSolnAlgo/BisectionLineSearch.h`", "`SRC/analysis/algorithm/equiSolnAlgo/RegulaFalsiLineSearch.cpp`", "`SRC/analysis/algorithm/equiSolnAlgo/RegulaFalsiLineSearch.h`", "`SRC/analysis/algorithm/equiSolnAlgo/InitialInterpolatedLineSearch.cpp`", "`SRC/analysis/algorithm/equiSolnAlgo/InitialInterpolatedLineSearch.h`", "`SRC/analysis/algorithm/equiSolnAlgo/SecantLineSearch.cpp`", "`SRC/analysis/algorithm/equiSolnAlgo/SecantLineSearch.h`"]
---
| `SRC/analysis/algorithm/equiSolnAlgo/NewtonLineSearch.cpp` | `// Ladruno (WP-325)`: the direction `dx0` is a copy of the solver's X, taken before `update()` writes X, and it is passed to the search. `s0` and `s` are `+dx0^R`, the sign the searches use; upstream passed `-dx0^R`, so an equal sign read as a bracket. Upstream has both faults. | WP-325 |
| `SRC/analysis/algorithm/equiSolnAlgo/LineSearch.h` | `// Ladruno (WP-325)`: `search()` takes the direction `const Vector &dU`. States what `s0`, `s1` and X mean on entry and on return. | WP-325 |
| `SRC/analysis/algorithm/equiSolnAlgo/BisectionLineSearch.cpp` | `// Ladruno (WP-325)`: searches along the caller's `dU`, not along a reference to X. X ends as the full step the integrator applied, or eta times it if eta > 1, on every way out: also when the expansion is accepted (upstream left the last increment) and when no bracket is found (upstream set X before the reset, which overwrote it). Upstream meant to leave eta times the step also for eta < 1; that let a displacement test pass on a shortened step, with the load factor behind under DisplacementControl. The expansion stops at `maxEta`; upstream went from 4 to 16 with `maxEta` 10. | WP-325 |
| `SRC/analysis/algorithm/equiSolnAlgo/BisectionLineSearch.h` | `// Ladruno (WP-325)`: signature of `search()`. | WP-325 |
| `SRC/analysis/algorithm/equiSolnAlgo/RegulaFalsiLineSearch.cpp` | `// Ladruno (WP-325)`: as BisectionLineSearch. | WP-325 |
| `SRC/analysis/algorithm/equiSolnAlgo/RegulaFalsiLineSearch.h` | `// Ladruno (WP-325)`: signature of `search()`. | WP-325 |
| `SRC/analysis/algorithm/equiSolnAlgo/InitialInterpolatedLineSearch.cpp` | `// Ladruno (WP-325)`: searches along the caller's `dU`; X ends as in BisectionLineSearch. | WP-325 |
| `SRC/analysis/algorithm/equiSolnAlgo/InitialInterpolatedLineSearch.h` | `// Ladruno (WP-325)`: signature of `search()`. | WP-325 |
| `SRC/analysis/algorithm/equiSolnAlgo/SecantLineSearch.cpp` | `// Ladruno (WP-325)`: as InitialInterpolatedLineSearch. | WP-325 |
| `SRC/analysis/algorithm/equiSolnAlgo/SecantLineSearch.h` | `// Ladruno (WP-325)`: signature of `search()`. | WP-325 |
