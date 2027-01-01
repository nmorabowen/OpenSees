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
- **Partial and trapezoidal `-beamUniform` in 2-D** were dropped without a message. They are applied now, by `eleLoad` and
  by `LadrunoMembrane`.

#### The shear of a section is `-dM/dx` in these elements

- It is `+dM/dx` in `forceBeamColumn`. The sign matters as soon as shear and load meet: the load's shear has to be
  turned before it is added to `-(q1 + q2)/L`.
- **In 3-D it is not turned.** A cantilever with a uniform load has shears of 0, 15, 30 from the clamp to the tip instead of
  30, 15, 0. `Vz` has the same error (read in the code, not run). Not repaired.

#### Still wrong in 2-D

- **Axial load along the member:** the second-order moment inside one member is `q0 w(x)`, with the axial force `q0` at end
  J. What the load adds to the axial force on the way to end I is left out, in 3-D too. A simply supported member whose
  axial load adds up to half its Euler load at end I has a midspan moment of 1.12 instead of 1.50. Divide the member: with
  16 the moment is 1.48.
- **CSBDI with a shear section and an axial force:** `getHgp` divides integers, `1/(j+1)`, so the shear part of `w'` is off
  and the stiffness is not symmetric. In proportion to `N/GA`, with and without a member load.
- **Order of the section:** `update()` takes the entry after `Mz` for `Vy`. Any other order has a wrong Jacobian.
- **DDM of CSBDI with a shear section:** `computedqdh` divides the shear term of the axial force by `L` once too often.
  The axial displacement gets a wrong gradient, the others are right. Element loads warn for it.
- **DDM for the coordinate of a node of an inclined member with a load:** `getGlobalResistingForceShapeSensitivity` leaves
  out the reactions of the load. `forceBeamColumn` has the same error.
- **After `remove loadPattern`** the sections keep the forces of the load until a node moves: `update()` returns early.
  `forceBeamColumn` does the same.
- **Classic Tcl** reads `-iter` and does not pass it to these elements.
