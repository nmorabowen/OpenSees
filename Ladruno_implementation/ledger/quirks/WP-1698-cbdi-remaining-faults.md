---
wp: WP-1698
title: "forceBeamColumnCBDI and CSBDI: section shear, order of the section, 3-D DDM, save and restore"
date: 2027-01-01
---
### `forceBeamColumnCBDI` and `forceBeamColumnCSBDI`: what else was wrong

- **`pow(xi, j) - 1/(j+1)` in C++ is `pow(xi, j)`** for `j > 0`. `getHgp` had it, so with an axial force and a shear section
  `V` was not `-dM/dx` in CSBDI: off by 1 % at 0.3 and 3.5 % at 0.6 of the Euler load.
- **Look up the position of a section force, never count from a neighbour.** The Jacobian took the entry after `Mz` for
  `Vy` and the one before `Vy` for `Mz`. `P Mz Vy` worked, `P Vy Mz` converged to another sixth digit, and with `Mz` last or
  `Vy` first the index left the block. Any order works now.
- **All sections of a member need the same forces in the same order**, with P and Mz, in 3-D also My and T. Anything
  else is refused with a message; it ran before, and read one section by the codes of another.
- **3-D copied from 2-D:** look for the old plane. `My` was computed with the deflection in y, `Vz` with its slope, and
  the DDM had no My, Vz and T at all (`d(tip)/dE` of a cantilever had the wrong sign and half the size). In CBDI the z plane had
  the shear terms of CSBDI.
- **Shear of a member load in 3-D:** `V = -dM/dx` in these elements, for the load too. A point load had it right in
  z and wrong in y.

#### Where results change

- 2-D: CSBDI with a shear section and an axial force. Otherwise the same bit for bit.
- 3-D, a shear section: section shear under a member load; with an axial force everything a little.
- 3-D without shear, with an axial force and bending in two planes: the section `My`, by up to `N (wy - wz)`. In elastic
  frames the rest agrees to 1e-12. Where the section yields, the member had not been in equilibrium: `My` off by 1 %, and
  with a member load the tip by 1.6 % from its own curvatures. The tip moved by 0.4 %.

#### `update()` must not return early after a load has gone

- "No displacement increment and no element loads" does not mean "nothing to do": the state may still be that of a load
  that `remove loadPattern` took away. `ladrunoSolveAgain` remembers it, as in `forceBeamColumn` (#1697).

#### A database does not say what an older build did not write

- The broker had no entry for the two classes, so a restore into an empty domain failed; an entry alone would have made
  every CSBDI a CBDI. The element now saves which one it is, with a marker that says the flag is there. Without the marker
  a member with shear in its sections is refused; without shear the two are the same and it is read.
- `restore` in the model that is still there takes the flag of the element, so older databases work there.

#### Limits of the DDM in 3-D

- **Coupled bending:** where fibres yield in two planes, `Mz` and `My` of a section act on each other. The stiffness of the
  element leaves that out of the second-order terms, and the sensitivity is solved with that stiffness. Measured: the
  gradient of the axial displacement off by 10 to 20 %, the others exact, or within 1 % with an axial force. The element
  measures the difference and warns once.
- **Node coordinates:** no 3-D transformation has the derivative of the length. The element warns.
- **Uniform and point loads in 3-D have no parameters,** only the partial load (`wya`, `aOverL`, ...).

#### Found, not repaired

- **Classic Tcl in 3-D:** `element forceBeamColumnCBDI` and `forceBeamColumnCSBDI` make a `forceBeamColumn`, without a
  message. Python makes the right element.
- **`localForce` in 3-D** puts its values at the places of the 2-D vector.
- **`update()` does not say when it did not converge** within `-iter`.
- **Load reversal after yielding in two planes in 3-D:** the analysis stops at the first step back, with Newton, KrylovNewton and
  ModifiedNewton. `forceBeamColumn` goes on with the first two. The same before #1698.
- **A new `integrator` command drops `sensitivityAlgorithm`** without a message: `sensNodeDisp` keeps the old numbers.
