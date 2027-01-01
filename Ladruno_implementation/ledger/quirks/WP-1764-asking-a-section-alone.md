---
wp: WP-1764
title: "What a section or a law reads from outside when it is asked without a model"
date: 2027-01-01
---
### A section or a law asked alone, without a model, still reads from outside (#1764)

Anyone who drives a section from a probe, a C++ test or a new command needs all four:

- **The active element.** `ops_TheActiveElement` still points to the last element after `wipe` freed it, and a law that
  asks for its size then reads freed memory. Set it to 0 and put it back. It is per thread: on worker threads too.
- **The time step.** IMPL-EX laws extrapolate with `ops_Dt`. Without an analysis it is what the last one left.
- **The step scope.** Put `LadrunoStepScope(LADRUNO_STEP_OPEN)` around a strain and a commit. Its depth is per thread as well.
- **The mark of a worker thread.** Threads made by hand share the work array of `Matrix::Solve`, and the numbers differ from
  run to run. `ladruno_parallelFor` sets the mark.

`SectionTest` does all of this. Use it, not a harness of your own.

#### Found with it on the sections of today, not repaired

The sizes are in `tests/test_section_contract.py`. What has no issue yet:

- **After `revertToLastCommit` or `recvSelf` no section answers for the strain it went back to** before a new strain comes.
  `update()` of a shell always sends one, so a model does not see it. A probe does.
- **nan goes in, nan comes out, and the code says success,** in every section and nearly every law.
- **`getCopy` of `J2Plasticity` and `Steel02` is virgin,** as that of `LadrunoJ2` and `LadrunoRCConcrete` (#1723).
- **The copy of an ASD law keeps its `dbTag`.** Saved beside the first one, it overwrites it.
- **`LayeredMembraneSection` and `RCLayeredMembraneSection` made by the broker** delete an array in `recvSelf` that the empty
  constructor never set. `restore` into an empty domain can crash there; `SectionTest` refuses it. `LayeredMembraneSection` has no
  `setParameter` either.
- **A commit of `RCLayeredMembraneSection` ends the process** if its concrete has no response `getParameters`.

#### Writing a question that can fail

- **A section that only agrees with itself is not right.** One that is 36 % too soft in bending passed all questions but
  `size`. Compare one path with a reference that shares no code.
- **Forgive by exact name, never by pattern,** and demand that a cured fault leaves the list.
- **Move the paths by 1e-12 before the list goes to CI.** One answer, ASDConcrete3D `-tangent` after a far trial, depends on
  the last bit: 3 % of the cracking force or nothing. It has its own mark in the list.
