---
wp: WP-319
title: "MPM contact normals: a deck on the grid line hides a wrong one, and a unit vector can be noise"
pr: "#1455"
date: 2026-12-23
---
### MPM contact normals: a deck on the grid line hides a wrong one, and a unit vector can be noise

**A sliding deck whose surface lies on a grid line cannot test the normal.** With K4″ (the larger mass gradient) the C4 incline passed at 1.0012 while the same block with the slab top half a cell higher, or with twice the density, slid 0.7 % of the closed form (#1330). Any contact deck needs the surface off the grid line, a density ratio other than 1, and a check of the normal's angle at the corrected nodes, not only of the slide: on the flat slab, normals 45° off at the leading edge left the slide within 0.4 %, and the same rule failed on a 30° slope (0.968) and on a 3D tilted slab (0.504).

**Do not scale a mass gradient to length one before asking how large it is.** The gradient of a body that covers the node's whole support is zero up to round-off. Scaled to length one it has a random direction and the same weight as the other body's real gradient: on two blocks 2 h into each other the difference of the two unit gradients is 35° to 63° off, the difference of the gradients over the nodal masses 0.07°.

**Do not make a unit vector from what a projection leaves without asking how much is left.** Where a contact surface is parallel to a face held by `fix`, the true normal is the held direction and its free part is zero. The rule kept any free part above 1e-6 of the closest-point line and scaled it to length one. What is left there comes from the ends of a hull or the edge of the node's window, so the bodies were locked along the free direction even without friction: half a sheet on its symmetry plane fell at 0.013 to 0.097 of the free fall. No limit on the angle helps, because the noise reaches 0.44 of the length and a real slope of 10 degrees gives 0.17. Ask instead whether the bodies are apart along the held directions; if they are, the node needs no normal (Amendment 4). Two held directions must be asked together, or the axis of a quarter pile stays locked.

**Do not take a contact tolerance from the largest particle in the node's window.** Amendment 4 compared the distance of the two bodies with the largest half-extents of all particles at the node. A coarse particle well behind the face then decided for the fine ones in front of it, the test said "not apart", and the bodies were locked again: half sheets with finer particles at the contact face fell at −0.01 to 0.13 of the free fall, and every deck with particles of one size passed. Compare each particle with its own half-extent (Amendment 5), and give any contact rule that uses a particle size a deck with two sizes.

**A node of a fixed face carries no contact friction.** The normal force goes through the `fix`, so a block on a slab of half a cell over a roller base slides 1.6 times too far with μ 0.3 (#1475). The run says so once; one cell of body between the contact and the fixed face is enough for gimp and linear, 1.5 for bspline2, 2 for bspline3.

**A warning that is said once is spent by the first harmless case.** The friction warning counted every held-flat node, so a wall beside its backfill on a fully fixed base used it up in the first step, where nothing can slide, and a real loss later in the run was silent. Count only what loses something. Measure the mass of a body at the node in that body's own particles, not in the model's reference mass, or a light body on a heavy one is silenced (Amendment 5).

**A growing `nFallbackCum` does not mean that bodies overlap.** It counts node-steps without a hull normal, and a pair node in a concave corner adds one in every step with no overlap at all.

**`contactWork` is not an energy loss.** It uses the trial relative velocity, so a block at rest reports a value that halves with the time step. Use the net work of the contact (tallies 16 and 17 of `mpm debug contact`, WP-319); it can be slightly negative during an impact, and the time integration's own error is not in it.

**A quarter model of a pile hides a contact lock.** The same pile without friction falls at 1.002 to 1.003 of the free fall as a quarter model and sticks as a full model, at 0.013 to 0.025, in all four bases (N17 f). On the axis of the quarter model `fix` holds two components, so the node is held-flat and nothing is corrected there. In the full model nothing is held on the axis, the collar's hull contains the pile, and the gradient fallback gives the pile's own axis as the normal, which stops the fall. Run a symmetric contact model once as a full model before you trust the symmetric part (`unfold` in `tests/mpm_contact_normal_decks.py`; #1480; section 14 of `319_mpm_contact_normal.md`).

**A body that `fix` is meant to hold falls along when the grid border is too far from it, and the deck then passes for nothing.** In 96 of 160 pile runs the collar was not held: it fell with the pile, wholly in gimp and linear, by 95 % in bspline2 and 33 % in bspline3, so the fall said nothing about the contact. `fix` acts only on the grid's faces, and the border was 1.2 cells outside the collar, beyond the reach of most bases. End the grid less than one cell outside the held body, and check in every run that this body did not move (`collar_stays` in `tests/mpm_contact_normal_decks.py`).
