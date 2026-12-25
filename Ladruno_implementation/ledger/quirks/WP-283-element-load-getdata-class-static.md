---
wp: WP-283
title: "Two loaded forceBeamColumns on two threads share the element-load class's static getData() buffer"
date: 2026-12-09
status: "fixed"
---
### A threaded run with `eleLoad -beamUniform` (or LadrunoMembrane slab loads) on forceBeamColumn frames is not bit-identical to 1 thread
- **Symptom:** with element loads on two or more `forceBeamColumn` elements, `ladrunoThreads N` gives results that differ from 1 thread, in the last bits or worse. Threading only the update loop (`LADRUNO_THREADS_LOOPS=1`) reproduces it, and `MKL_NUM_THREADS=1` does not remove it, so it is not the WP-260f `dgesv` quirk. One loaded frame alone does not show it.
- **Why:** every class in `SRC/domain/load` (`Beam3dPartialUniformLoad`, `Beam3dUniformLoad`, the 2d twins, `Beam*PointLoad`, `SelfWeight`, `SurfaceLoader`, ...) filled a CLASS-wide `static Vector data` in `getData()` and returned a reference to it. `ForceBeamColumn3d/2d` keep the `ElementalLoad*` they are given and call `getData()` in `update()` (`computeSectionForces`, `computeReactions`). WP-192 opted the frame in by auditing the element and its sections, not the loads it reads. So two frames on two threads write and read one buffer, and a frame can use another frame's load intensities.
- **Workaround/status:** **fixed** in WP-283: `data` is `static thread_local` in all 15 classes (bit-identical serially, since the caller reads the reference on the same thread). The `thread-class-static` rule of `ci/check_quirk_patterns.py` now scans every `SRC/domain/load/*.h`. Test: `tests/test_wp283_membrane_threads.py` (membrane-loaded frames, 1/2/4 threads).
