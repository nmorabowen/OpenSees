---
wp: WP-1698
title: "forceBeamColumnCBDI and CSBDI: section shear, order of the section, 3-D DDM, save and restore"
date: 2027-01-01
---
### `forceBeamColumnCBDI` and `forceBeamColumnCSBDI`: what else was wrong

- **`pow(xi, j) - 1/(j+1)` in C++ is `pow(xi, j)`** for `j > 0`. `getHgp` had it, so with an axial force and a shear
  section `V` was not `-dM/dx` in CSBDI: off by 1 % at 0.3 and 3.5 % at 0.6 of the Euler load.
- **Look up the position of a section force, never count from a neighbour.** The Jacobian took the entry after `Mz`
  for `Vy` and the one before `Vy` for `Mz`. `P Mz Vy` worked, `P Vy Mz` converged to another sixth digit, and with
  `Mz` last or `Vy` first the index left the block. Any order works now.
- **All sections of a member need the same forces in the same order**, with P and Mz, in 3-D also My and T. Anything
  else is refused with a message; it ran before, and read one section by the codes of another.
- **3-D copied from 2-D:** look for the old plane. `My` was computed with the deflection in y, `Vz` with its slope,
  and the DDM had no My, Vz and T at all (`d(tip)/dE` of a cantilever had the wrong sign and half the size). In CBDI
  the z plane had the shear terms of CSBDI.
- **Shear of a member load in 3-D:** `V = -dM/dx` in these elements, for the load too. A point load had it right in z
  and wrong in y.

#### Where results change

- 2-D: CSBDI with a shear section, and an axial force or a member load. Without an axial force only the axial
  displacement changes, by the shortening of the bent axis. Otherwise the same bit for bit.
- 3-D, a shear section: section shear under a member load; with an axial force everything a little.
- 3-D without shear, with an axial force and bending, in one plane too: the section `My`, by up to `N (wy - wz)`. In
  elastic frames the rest agrees to 1e-12. Where the section yields, the member had not been in equilibrium: bent in
  two planes `My` was off by 1 %, and with a member load the tip by 1.6 % from its own curvatures. The tip moved by
  0.4 %. Bent in one plane, frames moved by up to 0.5 %, and agree better with the 2-D element now.

#### `update()` must not return early after a load has gone

- "No displacement increment and no element loads" does not mean "nothing to do": the state may still be that of a
  load that `remove loadPattern` took away. `ladrunoSolveAgain` remembers it, as in `forceBeamColumn` (#1697).

#### A database does not say what an older build did not write

- The broker had no entry for the two classes, so a restore into an empty domain failed; an entry alone would have
  made every CSBDI a CBDI. The element now saves which one it is, with a marker that says the flag is there. Without
  the marker a member with shear in its sections is refused; without shear the two are the same and it is read.
- Building the model before `restore` does not help: the domain is made again from the database. Run the model again
  with this build and save it.
- **In 3-D an older build did not save that a member was under a load.** `update()` comes before the pattern applies
  its loads, and would solve the sections without them. So with such a record the element keeps the saved deformations
  of its sections until the next step. After a committed step that is right without a load too.
- **The same first solve builds the stiffness.** A record saved before any committed step (also after a failed first
  step, or for a member that was just added) holds none. Skipping the solve there left the element without stiffness:
  "matrix singular", or with `algorithm Linear` a wrong answer without a message. So it is skipped only if the record
  has a stiffness.

#### Limits of the DDM in 3-D

- **Coupled bending:** `Mz` and `My` of a section act on each other where fibres yield in two planes, or where the
  section is unsymmetric, also an elastic one. The stiffness of the element leaves that out of the second-order terms,
  and the sensitivity is solved with that stiffness. The gradient of the axial displacement was off by 10 to 20 % with
  yielding fibres and by up to 72 % with an elastic L-shaped section. The others are exact without an axial force;
  with one they were off by up to 1 % and 8 %. Displacements and forces are right. The element measures the difference
  and warns once.
- **Node coordinates:** no 3-D transformation has the derivative of the length. The element warns.
- **Uniform and point loads in 3-D have no parameters,** only the partial load (`wya`, `aOverL`, ...).

#### Found, not repaired

- **Classic Tcl in 3-D:** `element forceBeamColumnCBDI` and `forceBeamColumnCSBDI` make a `forceBeamColumn`, without a
  message. Python makes the right element.
- **`localForce` in 3-D** puts its values at the places of the 2-D vector.
- **`update()` does not say when it did not converge** within `-iter`.
- **Load reversal after yielding in two planes in 3-D:** with 5 % hardening the analysis stops at the first step back,
  with Newton, KrylovNewton and ModifiedNewton; with 30 % the first two go through. At 5 % `forceBeamColumn` goes on
  with KrylovNewton, but mostly not with Newton. The same before #1698.
- **A new `integrator` command drops `sensitivityAlgorithm`** without a message: `sensNodeDisp` keeps the old numbers.
