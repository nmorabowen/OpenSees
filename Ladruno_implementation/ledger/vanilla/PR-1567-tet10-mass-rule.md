---
wp: PR-1567
title: "TenNodeTetrahedron: full-rank mass matrix (14-point rule)"
date: 2026-12-26
pr: "#1567"
files: ["`SRC/element/tetrahedron/TenNodeTetrahedron.cpp`", "`SRC/element/tetrahedron/TenNodeTetrahedron.h`"]
table: "main"
---
| `SRC/element/tetrahedron/TenNodeTetrahedron.cpp` | `// Ladruno (#1566)` the inertia terms use a 14-point rule of degree 5; the 4 stiffness points gave a mass of rank 4 of 10 per direction. Gated by `tests/test_tet10_mass_rule.py`. | [#1567](https://github.com/nmorabowen/OpenSees/pull/1567) |
| `SRC/element/tetrahedron/TenNodeTetrahedron.h` | `// Ladruno (#1566)` declares the number of mass points and `jacobianDet`. | [#1567](https://github.com/nmorabowen/OpenSees/pull/1567) |
