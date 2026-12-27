---
wp: PR-1565
title: "An element's mass can be right in one method and wrong in another"
date: 2026-12-26
---
### An element's mass can be right in one method and wrong in another

- **Bites:** `getMass`, `getResistingForceIncInertia` and `addInertiaLoadToUnbalance` are written separately in most
  elements. `MVLEM_3D` had the right mass and counted its own force twice in a transient (#1563).
- **Check:** all three must agree. `printA` with `GimmeMCK 1 0 0` gives M, `reactions -dynamic` after `setNodeAccel`
  gives the inertia force, and `UniformExcitation` with every node fixed gives the ground load.
- **Lint:** `ground-load` finds an element with mass and no ground load. It does not find a wrong one.
