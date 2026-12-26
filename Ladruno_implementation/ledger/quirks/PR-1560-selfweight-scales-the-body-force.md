---
wp: PR-1560
title: "-selfWeight on a solid scales its own body force, not its density"
date: 2026-12-26
---
### `-selfWeight` on a solid scales its own body force, not its density

- **Bites:** bricks, quads, triangles, tetrahedra and u-p elements apply factor\*b. Without `b` they apply nothing and
  `analyze` returns 0, whatever the density of the material.
- **Fix:** give the element `b = -rho*g` (u-p elements and `20NodeBrick`: `b = -g`) and use factor 1. A factor of -9.81 on
  top of that pushes up, 9.81 times too hard.
- **Different:** `LadrunoMembrane` and `IGAKLShell` multiply the factors by their own mass per area.
