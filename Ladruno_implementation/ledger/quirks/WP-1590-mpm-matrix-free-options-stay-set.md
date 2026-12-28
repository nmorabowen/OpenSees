---
wp: WP-1590
title: "mpm solver matrixFree keeps the options of the earlier call"
pr: "#1626"
date: 2026-12-28
status: "open (by design)"
---
### `mpm solver matrixFree` without options does not go back to the defaults

- **Bites:** scripts that compare settings in one process, or that give the command twice.
- **Why:** the command starts from the current values and changes only the options that are named. `mpm reset` keeps them.
- **Two options cannot be taken back.** `-jvp`: the default, the tangent with its check, has no name of its own, so after
  `fd` or `tangent` it cannot be asked for again. `-jvp tangent` switches off the check that leaves a wrong tangent
  (WP-1478), which `LadrunoSANISAND` needs. `-newmark` replaces the γ and β of your integrator for good.
- **A third trap:** with `-krylov` × `-restarts` not larger than `-coarseAfter`, `-precond twoLevel` is accepted and never
  builds the coarse grid (#1496).
- **Workaround/status:** name every option you compare; to compare with the default of `-jvp`, `wipe` and build the model
  again. `mpm debug matrixFreeConfig`
  returns most values in use, but not `-coarseAfter` and `-coarseIncrements`: name those two every time. Its 15th value
  (index 14 in Python) is 1 for the checked tangent, 2 after `-jvp tangent`, 0 for `fd`.
