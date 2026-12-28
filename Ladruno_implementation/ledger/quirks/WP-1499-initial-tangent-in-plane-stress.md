---
wp: WP-1499
title: "The plane-stress types of an nDMaterial must condense their initial tangent too: compare K0 with K on a new model"
date: 2026-12-27
pr: "#1570"
---
### An uncondensed `getInitialTangent()` in plane stress is silent until something asks for it

- **Bites:** `betaK0`, `Newton -initial` and, since #1331, shells with `LayeredShell`. `J2PlaneStress`,
  `J2PlateFiber` and `LadrunoJ2` returned `lambda + 2 mu` where the tangent is `E/(1 - nu^2)`
  (#1580): 5 % of damping asked gave 5.58 % on a cantilever of quads.
- **Fix:** test it on a new model: the initial stiffness must be equal to the tangent stiffness
  (`test_initial_tangent_in_plane_stress`, two `GimmeMCK` matrices).
- **Do not add the condensation from reading the getter alone.** `LadrunoHS` has the same
  uncondensed-looking getter, but condenses in `buildInitialTangent6x6()`. A second
  condensation divides zero by zero, and the matrix is nan. A first version of this fix did.
- **A getter must not write into the buffer of another one.** `FSAM::getInitialTangent()`
  overwrote the current tangent: same answer, up to 17 iterations per step instead of 3.
  Learned 2026-12-27.
