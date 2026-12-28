---
wp: WP-1620
title: "ASDShellQ4, ShellMITC4 and ShellMITC4Thermal hold a constant transverse shear on any convex quad (#1620)"
date: 2026-12-27
files: ["`SRC/element/shell/ASDShellQ4.cpp`", "`SRC/element/shell/ShellMITC4.cpp`", "`SRC/element/shell/ShellMITC4Thermal.cpp`"]
table: "main"
---
| `SRC/element/shell/ASDShellQ4.cpp` | `// Ladruno #1620` `computeBMatrix` turns the MITC4 shears to the local axes with the inverse Jacobian of the integration point. `MITC4Params` did it with the angles of the natural axes at the centre, by `atan`: wrong on quads that are not parallelograms, and with the opposite sign when side 4-3 points against side 1-2. Gated by `tests/test_wp1620_mitc4_shear.py`. Upstreamable. | issue [#1620](https://github.com/nmorabowen/OpenSees/issues/1620) |
| `SRC/element/shell/ShellMITC4.cpp` | `// Ladruno #1620` the same in `getInitialStiff` and `formResidAndTangent`, from the columns of the Jacobian of the point. Upstreamable. | issue [#1620](https://github.com/nmorabowen/OpenSees/issues/1620) |
| `SRC/element/shell/ShellMITC4Thermal.cpp` | `// Ladruno #1620` the same two places. Upstreamable. | issue [#1620](https://github.com/nmorabowen/OpenSees/issues/1620) |
