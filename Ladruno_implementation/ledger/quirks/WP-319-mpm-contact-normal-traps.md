---
wp: WP-319
title: "MPM contact normals: a deck on the grid line hides a wrong one, and a unit gradient can be noise"
date: 2026-12-23
---
### MPM contact normals: a deck on the grid line hides a wrong one, and a unit gradient can be noise

**A sliding deck whose surface lies on a grid line cannot test the normal.** With K4″ (the larger mass gradient) the C4 incline passed at 1.0012 while the same block with the slab top half a cell higher, or with twice the density, slid 0.7 % of the closed form (#1330). Any contact deck needs the surface off the grid line, a density ratio other than 1, and a check of the normal's angle at the corrected nodes, not only of the slide: on the flat slab, normals 45° off at the leading edge left the slide within 0.4 %, and the same rule failed on a 30° slope (0.968) and on a 3D tilted slab (0.504).

**Do not scale a mass gradient to length one before asking how large it is.** The gradient of a body that covers the node's whole support is zero up to round-off. Scaled to length one it has a random direction and the same weight as the other body's real gradient: on two blocks 2 h into each other the difference of the two unit gradients is 35° to 63° off, the difference of the gradients over the nodal masses 0.07°.

**`contactWork` is not an energy loss.** It uses the trial relative velocity, so a block at rest reports a value that halves with the time step. Use the dissipated energy (tallies 16 and 17 of `mpm debug contact`, WP-319).
