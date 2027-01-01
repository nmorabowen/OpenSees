---
wp: WP-1672
title: "With ladrunoThreads a loaded force-based member could take the load of another member"
date: 2026-12-31
pr: "#1686"
status: "fixed"
---
### With `ladrunoThreads` above 1 a loaded `forceBeamColumn` takes the load of another member (#1672)

- **Symptom.** Members with different element loads: wrong support reactions and displacements,
  other numbers in every run, often with `analyze` 0, sometimes a step that does not converge.
  One thread is right.
- **Cause.** `ElementalLoad::getData` returned a reference to a `static Vector data` of the load
  class. Most elements copy the values in `addLoad`, which runs on one thread. The force-based beams
  keep the pointer to the load and ask again at every section in `update()` and in
  `getResistingForce()`, on the worker threads. The WP-192 and WP-200 audits listed the statics of the
  element, the transformation, the rule and the sections, not those of the loads.
- **Who was hit.** `ForceBeamColumn3d` in the update, residual and reaction loops: errors of any size.
  `ForceBeamColumn2d` and `LadrunoForceBeamColumn2d/3d` in the update loop only, because loaded members
  are held back from the other loops. There the iteration inside the element reads the load again and
  mostly repairs the error, so most runs differ from one thread in the last digits only. With ASDSteel1D
  fibers in 2-D the error stayed in 21 of 400 runs of `forceBeamColumn` (up to 28 %) and in 1 of 400 of
  `LadrunoForceBeamColumn` (2 %), all with `analyze` 0.
- **Not hit.** Brick, LadrunoBrick, LadrunoCPML, LadrunoQuad, LadrunoDispBeamColumn and LadrunoIMKBeam
  copy in `addLoad`. `dispBeamColumn` has not opted in and runs on one thread.
- **Fix.** The vector is `thread_local` in all 16 load classes, as WP-192 did for the elements: nothing
  per load, the same numbers on one thread. The warning "load type unknown" takes `LadrunoOutputGuard`.
- **How to find the next one.** `LADRUNO_THREADS_LOOPS=1|2|4|8` names the loop. Compare with one thread
  bit for bit: a check against statics alone passes most runs, because Newton and the element iterate the
  error away. The lint rule `load-class-static` refuses a plain static in a load class.
