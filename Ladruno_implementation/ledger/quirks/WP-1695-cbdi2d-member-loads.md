---
wp: WP-1695
title: "forceBeamColumnCBDI in 2-D left the member load out of its sections"
date: 2027-01-01
---
### `forceBeamColumnCBDI` and `forceBeamColumnCSBDI`: member loads

- **Bites (2-D, fixed by #1695):** a member load was there as end reactions only. A cantilever with a uniform load
  deflected 4/3 of `w L^4 / 8 E I`, and an axial load along one member did not stretch it. Reactions of a cantilever were
  right, so a check of equilibrium passed. More members hide it: the error of the tip is `1/(3 n^2)`.
- **Results change** for every 2-D model with these elements and a member load: displacements, section forces, yielding,
  and the reactions of indeterminate frames. Without member loads they are the same bit for bit.
- **A script can stop now** where it ran with wrong numbers: a section with little hardening (1 to 5 %) can fail at first
  yield, `analyze` -3. Nodal loads and the 3-D element fail at the same step. Smaller steps help.
- **Partial and trapezoidal `-beamUniform` in 2-D** were dropped without a message. They are applied now, by `eleLoad` and
  by `LadrunoMembrane`.

#### The shear of a section is `-dM/dx` in these elements

- It is `+dM/dx` in `forceBeamColumn`. The sign matters as soon as shear and load meet: the load's shear has to be
  turned before it is added to `-(q1 + q2)/L`.
- In 3-D it was not turned before #1698, see `WP-1698-cbdi-remaining-faults.md`.

#### Still wrong in 2-D

- **`algorithm Linear`:** the first step still gives 4/3, because the unbalance is formed before the element has seen the
  load. `forceBeamColumn` does the same. Use Newton.
- **Axial load along the member:** the second-order moment inside one member is `q0 w(x)`, with the axial force `q0` at end
  J. What the load adds to the axial force on the way to end I is left out, in 3-D too. A simply supported member under a
  uniform load, whose axial load adds up to half its Euler load at end I, has 1.00 times the first-order midspan moment
  instead of 1.35. With 16 members and `PDelta` it is 1.32; with `Linear` dividing the member does not help.
- **DDM for the coordinate of a node of an inclined member with a load:** `getGlobalResistingForceShapeSensitivity` leaves
  out the reactions of the load. `forceBeamColumn` has the same error.

The other faults of this list were repaired by #1698, see `WP-1698-cbdi-remaining-faults.md`.
