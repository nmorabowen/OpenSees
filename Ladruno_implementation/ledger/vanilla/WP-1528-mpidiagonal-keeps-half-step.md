---
wp: WP-1528
title: "WP-1528 follow-up: CentralDifferenceLadruno keeps half-step velocity with MPIDiagonal -- vanilla rows"
date: 2027-01-01
table: "main"
files: ["`SRC/system_of_eqn/linearSOE/LinearSOE.h`", "`SRC/system_of_eqn/linearSOE/diagonal/MPIDiagonalSOE.h`", "`SRC/system_of_eqn/linearSOE/diagonal/MPIDiagonalSOE.cpp`", "`SRC/system_of_eqn/linearSOE/diagonal/MPIDiagonalSolver.cpp`"]
---
| `SRC/system_of_eqn/linearSOE/LinearSOE.h` | Add virtual `bool ladrunoAllAgree(bool mine)` (non-const, default returns `mine`) for rank agreement directly before the first solve after a common `setSize()`. Marked `// Ladruno (WP-1528)`. | WP-1528 follow-up |
| `SRC/system_of_eqn/linearSOE/diagonal/MPIDiagonalSOE.h` | Declare `bool ladrunoAllAgree(bool mine) override` and private `bool sizeIsNew`. Marked `// Ladruno (WP-1528)`. | WP-1528 follow-up |
| `SRC/system_of_eqn/linearSOE/diagonal/MPIDiagonalSOE.cpp` | Initialize `sizeIsNew(false)`, set `sizeIsNew = true` at the end of `setSize()`, and implement `ladrunoAllAgree(mine)` returning `false` without MPI calls when `!sizeIsNew`, otherwise clearing `sizeIsNew` and returning `globalReduceSum(mine ? 0.0 : 1.0) == 0.0`. Marked `// Ladruno (WP-1528)`. | WP-1528 follow-up |
| `SRC/system_of_eqn/linearSOE/diagonal/MPIDiagonalSolver.cpp` | Call `if (theSOE->sizeIsNew) theSOE->ladrunoAllAgree(false);` at entry to `if (notSet)` in `solve()` so ranks running another integrator still answer the collective check with `false`. Marked `// Ladruno (WP-1528)`. | WP-1528 follow-up |
