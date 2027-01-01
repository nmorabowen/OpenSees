---
wp: WP-298
title: "WP-298: Matrix-free Newton-Krylov implicit MPM -- vanilla rows"
pr: "#1294"
date: 2026-12-12
status: "shipped"
table: "main"
files: ["`SRC/analysis/integrator/Newmark.h`"]
---
| `SRC/analysis/integrator/Newmark.h` | Added inline `ladrunoGetParams(double &g, double &b) const` getter (matching `LoadControl::ladrunoGetIncrement` from WP-232f) so matrix-free Newton–Krylov implicit MPM adopts the user's Newmark $(\gamma, \beta)$ without silent fallback. | WP-298 [#1294](https://github.com/nmorabowen/OpenSees/pull/1294) |
