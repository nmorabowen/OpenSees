---
wp: WP-1505
title: "What a restore does not bring back: the known limits after WP-1505"
date: 2026-12-27
status: "open"
---
### After `restore` something is not as it was at the `save`, without a message: the known limits

- **When the restore keeps the live objects.** Only when `database` was not given again, the components are the ones of the save,
  **and** the change stamp of the Domain is the saved one. A `domainChange()` in between, or a command that makes one
  (`ladrunoActivate`, any new or removed component), leads to a rebuild, also when the components are the same.
  That is on purpose: the lists do not see everything that such a command changes. Recorders and Parameters go then, with a
  WARNING. A new Parameter is no such change: it stays, and the model too.
- **After a rebuild every further restore is a rebuild too**, until there is a `save` in this process. In a new process
  `restore 1`, steps, `restore 1` makes the model anew twice.

| What | After a restore | What to do |
|---|---|---|
| `eleForce` of a frame element with element loads | in place the fixed-end forces are those of the run left behind, after a rebuild they are 0, until the next step | one step, then read |
| `forceBeamColumn` with an `eleLoad`, after `wipe` or in a new process | the first step can need more iterations: 29 for 1 in one frame with `constraints Penalty`. A test with a small limit refuses the step. The answer is the same | a larger limit in `test` for that step |
| `loadConst` with a `UniformExcitation` | not in a database: the ground stands still when it should move, or moves when it should stand still (#1616) | give `loadConst` again after a restore; for a save made before `loadConst` use a new process |
| recorders that stay alive over a `save` or a restore in place (`mpco`, `-T nsteps`, `-dT`) | lose rows (#1617); `-dT` after `loadConst -time 0` too | save numbers above the number of steps so far; after a restore new recorders with new file names; the same for `mpm output`, where the old name empties the file |
| a Parameter that you kept over a restore in place | the model has the value of the save, `getParamValue` shows the last one given | `updateParameter` again |
| the same on an object that is made anew in place: the materials of `LadrunoUP`, `Parallel3D`, `Series3D` and others that delete them in `recvSelf`, the loads of a pattern that got another load | the Parameter points to a deleted object: a wrong answer (0.00133 for 0.00183 in one deck) or the end of the process | `remove parameter`, then give it again |
| a Parameter on the damping of an element, or on a section, when the restored model has another class there; and on a damping after `region -damp`, without any restore | points to a deleted object (#1749) | the same |
| stresses and forces of `ASDConcrete3D -implex` layers, in place | those of an extrapolated step until the next one: 50 % off in one deck. The steps after it are exact | one step, then read |
| `algorithm Linear -factorOnce` in a static analysis that is kept over a restore in place | solves with the stiffness of the state left behind, without a message: 0.0044 for 0.0006 (#1748) | `wipeAnalysis` and a new analysis |
| the response `strains` of `ShellMITC4`, and its `stresses` with `LadrunoShellModifier` or bars of a `Parallel` material | 0 after a `wipe`, in place those of the run left behind, until the next step. The forces are right, and the steps after it | one step, then read |
| `LadrunoUP` in place | every `analyze` returns -2 (#1628) | `wipe`, then `restore` |
| `quadUP`, `SSPquadUP` after `wipe` or in a new process | wrong answers without a message (#1629): 4.24e-5 for 3.94e-5 | a restore in place |
| `20NodeBrick`, `TenNodeTetrahedron` after `wipe` or in a new process | the first ends the process, the second is refused (#1629) | a restore in place |
| `BezierTri6`, `BezierTet10` with `J2Plasticity` | the next step does not converge, in place too (#1629) | none |
| sensitivities (DDM) of a transient run | wrong after steps in between and after `wipe`: 36.0 and 18.9 for 27.8. The displacements are right, and so are the sensitivities of a static run | none |
| `LadrunoSANISAND`, with `-implex` the stress too | the first step can take another path (#1631). With `-implex` the stress is off by 2e-5 from the second step on in one MPM deck. Without it `alpha_in` was up to 1 % off after that step in another one, and the stress was the same to 1e-9 | `-reversalTol 0 -reversalRel 0` in both runs: the same to 1e-9 in the second deck, exact in the first |
| a multistep integrator (`CentralDifference`, `ExplicitDifference`, `Houbolt`, `BackwardEuler`, `TRBDF2`, `TRBDF3`), `CentralDifferenceNoDamping`, `ExplicitDifferenceStatic`, and with Rayleigh damping `CentralDifferenceLadruno`, `CentralDifferenceSMS`, `CentralDifferenceSMSConsistent` | starts again when a step was made since the save, or `setNodeDisp`, `setNodeVel` or `setNodeAccel -commit`; in OpenSeesMP some do it after every restore | see the quirk of WP-1509 |
| a database with a `save 0` whose file `<database>.IDs.1.0` is damaged | every number is refused; the message names the file | delete that file |
| `printA` after a change of the model, before the next step | can end the process (#1618). After a `restore` it refuses and nothing ends | one step, then `printA` |
| an element that `ladrunoActivate off` switched off | is on again (#1514) | switch it off again |
| `ASDShellQ4`, `ASDShellT3` | right since WP-1571 (#1743). Builds before it: in place the process ends (#1581), `-corotational` and `-pDelta` give wrong stresses (#1572, #1571), `-damp` ends the process | a newer build. A database with `-pDelta` written before stays wrong |
| any element with `-damp` (`Uniform`, `SecStif`) | the memory of the damping is lost (#1742): forces 16 to 42 % too large in the first step in one deck | save when the model is at rest |
| `-damp` with `damping URD` or `URDbeta` | the `save` ends the process, or the restore is refused after a `wipe` (#1744) | `Uniform` or `SecStif` |
| `HystereticSM` with `-damage` or `-degEnv` | the peak of the damage and the envelope before the damage are not in the record: 27.2 for 17.3 in one deck, in place too | save before the first damage, or no restore; without these options it is right |
| a truss that was added to a node that had moved, in a new model | its length comes from the first coordinates: the relative error is about the displacement over the length | a restore in place, when the model did not change after the `save`. With a `domainChange` in between (`mass` needs one) the restore makes the truss anew: force -1.2525 for -1.2389 in one deck |
| `rayleigh` with `betaKcomm` | see the quirk of WP-1505 on it | `betaKinit` |
| mass-proportional `rayleigh` (`alphaM`) on node masses | gone after `wipe` or in a new process (#1606): 0.0138038 for 0.0115267 in one deck. A restore in place keeps it | give `rayleigh` again after the `restore` |
