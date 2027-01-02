---
wp: WP-1764
title: "What a section or a law reads from outside when it is asked without a model"
date: 2027-01-01
pr: "#1780"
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
  `update()` of a shell always sends one, so a model does not see it. A probe does. `LayeredShell` does since WP-1797.
- **nan goes in, nan comes out, and the code says success,** in every section and nearly every law. `LayeredShell`
  refuses it since WP-1797.
- **`getCopy` of a used `PlateFiber` or `DoublePlateFiber` section gives every point the state of the first point**
  (`*theFibers[0]`): 6 times the cracking force with a concrete, 22 times with `-implex`.
- **`getCopy` of a used `LayeredShell` or `LayeredMembraneSection` makes each layer anew,** with `getCopy("PlateFiber")` or
  `("PlaneStress2D")`. A law whose typed copy is a new object loses its state there, as `J2Plasticity`, although
  `J2PlateFiber::getCopy()` does copy it. `getCopy` of `Steel02` is virgin itself, as that of `LadrunoJ2` and
  `LadrunoRCConcrete` (#1723).
- **The copy of an ASD law keeps its `dbTag`.** Saved beside the first one, it overwrites it.
- **ASDConcrete3D `-tangent` in `PlateFromPlaneStress` can answer with up to 5e5 times the cracking force** when the same strain
  is asked again after a far trial: in 17 of 1200 runs of six paths, and the last bit of the strain decides in which. The test
  does not ask it.
- **`LayeredMembraneSection` and `RCLayeredMembraneSection` made by the broker** delete an array in `recvSelf` that the empty
  constructor never set. `restore` into an empty domain can crash there, also when the section is inside an `Aggregator`
  (reproduced, SIGSEGV). `SectionTest` has a broker that refuses them: whoever repairs them takes that out too.
- **`LayeredMembraneSection::setTrialSectionDeformation` returns 0 whatever its layers say,** and the section has no `setParameter`.
- **`LadrunoShellModifier` has no `setResponse`:** a recorder cannot ask it for the stress of a layer.
- **A commit of `RCLayeredMembraneSection` ends the process** if its concrete has no response `getParameters` (reproduced with
  `ElasticIsotropic`).
- **`OPS_GetStringFromAll` in Python leaves a word of 128 letters or more without its end,** and `OPS_GetIntInput` cuts
  2^32 + 1 to 1 without a word.

#### Writing a question that can fail

- **A section that only agrees with itself is not right.** One that is 36 % too soft in bending passed all questions but
  `size`. Compare one path with a reference that shares no code.
- **No number of a test law may be a default of that law.** With fc/ft = 10, the default of ASDConcrete3D, the restore that loses
  the ratio (#1414) looked right.
- **No symmetry that hides a swap.** With isotropic layers gxz and gyz could be exchanged, and where all concrete layers refuse, a
  section that hears only the first one passes. Use a law with a modulus for each direction, layers that are all different, and one
  refusing layer at each place in turn.
- **Compare the tangent wherever the force is compared,** and walk the path once without reading it: an explicit run does not.
- **Forgive by exact name, never by pattern,** and demand that a cured fault leaves the list.
- **Move the paths by 1e-16 to 1e-12, some hundred times, before the list goes to CI.** Ten runs did not show the answer that
  the last bit decides. Do not ask what hangs on it.
