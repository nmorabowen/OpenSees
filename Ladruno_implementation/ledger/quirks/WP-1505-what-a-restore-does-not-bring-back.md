---
wp: WP-1505
title: "What a restore does not bring back: the known limits after WP-1505"
date: 2026-12-27
status: "open"
---
### After `restore` something is not as it was at the `save`, without a message: the known limits

- **When the restore keeps the live objects.** Only when `database` was not given again, the components are the ones of the save,
  **and** the change stamp of the Domain is the saved one. A `domainChange()` in between, or a command that makes one
  (`ladrunoActivate`, a new Parameter, any new or removed component), leads to a rebuild, also when the components are the same.
  That is on purpose: the lists do not see everything that such a command changes. Recorders and Parameters go then, with a
  WARNING.

| What | After a restore | What to do |
|---|---|---|
| `eleForce` of a frame element with element loads | in place the fixed-end forces are those of the run left behind, after a rebuild they are 0, until the next step | one step, then read |
| `loadConst` with a `UniformExcitation` | not in a database: the ground stands still when it should move, or moves when it should stand still (#1616) | give `loadConst` again after a restore; for a save made before `loadConst` use a new process |
| recorders that stay alive over a `save` or a restore in place (`mpco`, `-T nsteps`, `-dT`) | lose rows (#1617) | save numbers above the number of steps so far; after a restore new recorders with new file names |
| `printA` after a change of the model, before the next step | can end the process (#1618). After a `restore` it refuses and nothing ends | one step, then `printA` |
| an element that `ladrunoActivate off` switched off | is on again (#1514) | switch it off again |
| `ASDShellQ4`, `ASDShellT3` in place | the process ends (#1581) | `wipe`, then `restore` |
| the same with `-corotational` | wrong stresses (#1572) | no restore |
| `HystereticSM` with `-damage` or `-degEnv` | the peak of the damage and the envelope before the damage are not in the record: 27.2 for 17.3 in one deck, in place too | save before the first damage, or no restore; without these options it is right |
| a truss that was added to a node that had moved, in a new model | its length comes from the first coordinates: the relative error is about the displacement over the length | a restore in place is right |
| `rayleigh` with `betaKcomm` | see the quirk of WP-1505 on it | `betaKinit` |
