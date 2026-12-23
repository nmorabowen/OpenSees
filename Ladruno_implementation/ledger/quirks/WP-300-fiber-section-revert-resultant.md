---
wp: WP-300
title: "A fiber section read straight after revertToLastCommit()/revertToStart() is not the committed state"
pr: "#1293"
date: 2026-12-12
status: "FiberSection2d and FiberSection2dThermal fixed by WP-300 (#1291); the 3d family is open (#1292)"
---
### FiberSection2d getStressResultant() after revertToLastCommit() is the last fibre's force only
- **Bites:** code that reads a fiber section's `getStressResultant()` (in the 3d family also
  `getSectionTangent()`) after `revertToLastCommit()` or `revertToStart()` with no
  `setTrialSectionDeformation()` in between: a new element's revert path, a response read on a
  reverted section, a section-level driver. Silent: no warning, a plausible magnitude.
- **Why:** the upstream reverts are hand copies of `setTrialSectionDeformation`'s fibre loop,
  and the copies drifted. FiberSection2d and FiberSection2dThermal assigned the resultant in
  the loop (`sData[0] = fs0`), keeping the last fibre only (fixed by WP-300). Still open, and
  measured (#1292): FiberSection3d drops the torque and doubles `ks(2,2)` (`kData[10]` is never
  zeroed before `+=`), FiberSectionAsym3d drops the torque, FiberSectionWarping3d rebuilds only
  the diagonal of `ks`, and FiberSectionGJ computes the torque from the trial `e(3)`.
  FiberSection2d, 3d and GJ keep no committed `e`, so `getSectionDeformation()` after a revert
  is the trial deformation.
- **Why nobody saw it:** `Domain::revertToLastCommit()` ends in `this->update()`, and
  ForceBeamColumn2d/3d and LadrunoForceBeamColumn2d/3d call `setTrialSectionDeformation()`
  right after the section revert, so every caller in the tree re-sums before reading. No Tcl or
  Python script can reach the window: test a section's revert at the section level, as the g++
  harness `tests/fibersection2d_revert_check.cpp` does.
- **Do:** after reverting a section, call `setTrialSectionDeformation()` with the committed
  deformation before reading `s` or `ks`, as the force beams do. A new or changed section's
  revert must rebuild `s` and `ks` exactly as its `setTrialSectionDeformation` does. The safe
  shape is one helper that assembles from the materials' current state and is called by both
  reverts, like `LadrunoNDFiberSection3d::assembleFromMaterials()`.
- Learned 2026-12-12, in the apeSees benchmark lane-A source audit (`forceBeamColumn2d` +
  `FiberSection2d` + `Concrete02`/`Steel02`, fork commit `a437a1399`).
- **Also (2026-12-22):** the harness first stubbed LAPACK under the Windows names only, so it
  passed on MinGW and failed to link on Zone-A (Ubuntu, run 51011155814, `undefined reference to
  dgesv_`). A g++ gate that links `Matrix.cpp` needs both spellings: quirk WP-272, second
  occurrence.
