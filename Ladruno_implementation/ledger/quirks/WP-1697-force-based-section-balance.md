---
wp: WP-1697
title: "forceBeamColumn commits section forces that are not those of the member"
date: 2027-01-01
---
### `forceBeamColumn` reports a converged step although its sections do not carry the member forces

- **Bites:** a member that has yielded and then a coarse step back, with a load at its node or on the member.
  The step converges and the reactions are right; the displacements and the section forces are wrong. A
  cantilever that unloads by 10 % gave a tip displacement of -5.36 instead of -17.15, and a section moment of
  26.2 where statics gives 12.15. Small steps are right. A member clamped at both ends, with a large load in one
  step, is the same fault without any displacement. A second case: `remove loadPattern` leaves the forces
  of the load in a member whose nodes do not move.
- **Why:** `update` accepted on `|dW| < tol`, `dW = dv . kv . dv`. `dv` holds the linearised rest `fs (Ss - Ssr)`
  of the sections, so a pass with the initial flexibility (`l = 1, 2`) can give `dv = 0` while `Ss` and `Ssr`
  differ. The second case is the early return for `dv = 0`: it looked at the loads of now, not at those of the
  last state.
- **Fix:** the sum over the sections and their components of `|(Ss - Ssr) fs (Ss - Ssr)|` has to vanish as well. Its
  terms cannot cancel, and it is compared with the energy of the section forces, so the units do not matter.
  Subdivision now cuts the change of the element load too. If the element finds no state, `analyze` fails.
- **Use:** a coarse step that now fails was wrong before in most cases. Cut the step and go on: the model is at
  the last committed state. `KrylovNewton` can need a cut where a false state helped it by chance.
- **Not fixed:** `forceBeamColumnThermal` in 2-D and 3-D gives the same wrong numbers as `forceBeamColumn` did.
  `LadrunoForceBeamColumn` compares the deformation of the whole element, so an axial uniform load after the axial
  force has yielded can leave wrong section forces.
- **Rule:** an element that iterates on its own state tests the residual of each section, not a sum in which they
  can cancel.
