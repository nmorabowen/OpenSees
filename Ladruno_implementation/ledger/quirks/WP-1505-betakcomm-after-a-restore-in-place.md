---
wp: WP-1505
title: "rayleigh with betaKcomm: a restore in place keeps the committed stiffness of the run left behind"
date: 2026-12-27
status: "open"
---
### `rayleigh` with `betaKcomm`: the first steps after a `restore` have the wrong damping

- **Bites:** a restore without `wipe` in a model with `betaKcomm` (the fourth number of `rayleigh`) that has yielded. The element
  keeps `Kc`, the stiffness of its last commit, and a database does not hold it. One truss of `Steel01`, 20 steps after the
  restore: 2.3 % off in displacement (23 % before WP-1505, which repaired the integrator's part). Nothing is printed. After
  `wipe` and `restore` all Rayleigh factors of an element that does not save them are gone; give `rayleigh` again.
- **Not repaired on purpose:** `Element::commitState()` refreshes `Kc`, and calling it at the end of the restore repairs the
  truss. But some 40 elements have a `commitState()` that never calls it (the MVLEM family, `Joint2D`, `KikuchiBearing`), so
  in their runs `Kc` stays what the `rayleigh` command made it. For an MVLEM wall the refresh turned a right answer
  (-1.91308) into a wrong one (+1.0432).
- **On your side:** use `betaKinit`, or no restore in place.
- **Pinned by** `test_damping_with_the_committed_stiffness` (strict xfail). The repair is to store `Kc`, or to make every
  `commitState()` call the one of `Element`; both change more than a restore.
