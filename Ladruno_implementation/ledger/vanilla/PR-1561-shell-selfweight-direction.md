---
wp: PR-1561
title: "-selfWeight pushes ShellMITC4 and ShellDKGT along the factors, with the element's weight"
date: 2026-12-26
pr: "#1561"
files: ["`SRC/element/shell/ShellMITC4.cpp`", "`SRC/element/shell/ShellDKGT.cpp`"]
table: "main"
---
| `SRC/element/shell/ShellMITC4.cpp` | `// Ladruno #1559` `-selfWeight` entered the residual with the sign of an inertia force, so the load was reversed. Gated by `tests/test_wp1559_shell_selfweight.py`. | [#1561](https://github.com/nmorabowen/OpenSees/pull/1561) |
| `SRC/element/shell/ShellDKGT.cpp` | `// Ladruno #1559` the same sign, and twice the weight (`wg*xsj` for `0.5*wg*xsj`); `appliedB` is zeroed in the constructors. | [#1561](https://github.com/nmorabowen/OpenSees/pull/1561) |
