---
wp: WP-1669
title: "A wide level site of friction soil stops being uniform, and its settlement then depends on round-off"
date: 2027-01-01
status: "open (physics of the soil law)"
---
### The settlement of a level site changes with the length of the model or with the last digit of the first positions

- **Bites:** wide models of a level site (tied sides, also rollers) whose soil has friction and yields strongly: soil that
  compacts, long or strong shaking on a fixed base, F-bar with friction soil, a slope. Soil without friction stayed uniform.
- **How it looks:** particles of one row, equal until then, drift apart by a factor of 10 to 100 per second. A shift of
  1e-9 m in some first positions gives another settlement. Soil that compacts, 0.2 g for 15 s: one cell 114.1 mm in every
  run, 4 cells 133 to 141 mm; with F-bar 130.0 mm against 100 to 112 mm. A smaller step or `mpm flip 0.95` did not stop it.
- **Why:** the uniform state seems to be unstable for a flow that is not associated with the yield surface. That is inferred,
  not proven, and was seen with one simple soil law, in a program outside the fork.
- **Not the tie:** it neither causes nor cures it. A column of one cell cannot do it, because nothing in it depends on x.
- **For a user:** the settlement of the free field is that of the column (`mpm tie`, one cell). The guide, "Tied sides", has
  the recipe that compares the rows of a wide model with it.
- **For a test:** ask 1, 4 and 8 cells for equal results only in decks that stay uniform, on a regular lattice and with
  `mpm cut 2 0`: one length that cuts a step where another does not differs by 1 %.
