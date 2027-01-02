---
wp: WP-232n
title: "A database restore of a vanilla stdBrick loses its mass type: the tangent mass of a transient run is then indeterminate"
pr: "#1325"
date: 2026-12-23
status: "fixed-by WP-1464"
---
### A restored vanilla `stdBrick` with mass takes extra Newton iterations in a transient run
- **Bites:** `database` + `save` / `restore` on `stdBrick` elements with density, then a transient
  analysis. The restored run needs more iterations and is not bit-identical to the uninterrupted one.
  Static runs, and transient runs with zero density, are bit-identical.
- **Measured** (3 x 3 x 3 linear elastic bricks, Newmark, restart at step 5): consistent mass, 1
  iteration in the uninterrupted run and 4 after the restore; `-lumped`, 4 and 3; density 0, 1 and 1
  with the same displacements.
- **Why (read in `SRC/element/brick/Brick.cpp`):** `massType` (consistent or `-lumped`) is not in the
  data `sendSelf` writes, and the default constructor the object broker calls does not initialise it,
  so each restored element takes whatever the memory held. The residual always uses the consistent
  mass, so the converged answer holds to the test's tolerance and only the tangent is wrong.
- **What is right:** no bit-identity gate on a transient `stdBrick` deck. The fix (send `massType`,
  initialise it) is a vanilla change and is left to the owner.

#### Follow-up (WP-1464, WP-1753)
- The mass type is saved and restored since #1717, and the residual uses the lumped mass with `-lumped` since #1753: one iteration per step in this deck, with either mass.
