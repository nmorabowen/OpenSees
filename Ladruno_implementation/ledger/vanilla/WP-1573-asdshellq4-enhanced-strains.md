---
wp: WP-1573
title: "ASDShellQ4: the element solves its enhanced strains in every update (#1573)"
date: 2026-12-27
pr: "#1613"
files: ["`SRC/element/shell/ASDShellQ4.cpp`", "`SRC/element/shell/ASDShellQ4.h`"]
---
| `SRC/element/shell/ASDShellQ4.cpp` | `// Ladruno WP-1573`. **#1573:** `update()` ends with `AGQIsolve()`, which brings the residual of the four enhanced DOFs to 1e-9 of its terms at the given displacements: Newton steps on the sections alone, secant corrections, the eigenvalues of the 4 x 4 stiffness made positive in softening, shorter steps where the work changes sign. **Moves every nonlinear result of the default element**; `-noeas` and elastic sections are bit-identical, `-corotational` moves by its tolerance (6e-6) and gets past steps where it stopped. The update asks the sections for forces and tangents, so `ladrunoThreadSafeUpdate()` also needs their `ladrunoThreadSafeForm()`. The condensation matrices of a call serve the next one while nodes and section tangents are the same bits (the forces and the stiffness of one iteration): bit-identical, and it pays for the solver. Upstreamable, with a comparison of its own. | [#1613](https://github.com/nmorabowen/OpenSees/pull/1613) |
| `SRC/element/shell/ASDShellQ4.h` | `// Ladruno WP-1573`: the four methods of the solver; `EASData` keeps the nodes and tangents its condensation matrices were made of (2.1 kB per shell). Upstreamable. | [#1613](https://github.com/nmorabowen/OpenSees/pull/1613) |
