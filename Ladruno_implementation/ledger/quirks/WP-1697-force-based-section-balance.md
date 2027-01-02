---
wp: WP-1697
title: "forceBeamColumn commits section forces that are not those of the member"
pr: "#1724"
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
- **Fix:** the sum over the sections and their components of `|(Ss - Ssr) fs (Ss - Ssr)|` has to vanish as well,
  against `tol` or 1e-8 of the energy of the section forces. The deformation that the sections lack has to be
  below 1e-3 of that of the element, because a member without stiffness gives `dW = 0` for any `dv`. A `tol`
  above 1e-6 raises that limit to `sqrt(tol)`: `-iter 1 1` asks for an element that does not iterate.
  Subdivision now cuts the change of the element load too. If the element finds no state, `analyze` fails.
- **Units:** `tol` is an absolute energy and still a way in. With forces in MN, section forces can be off by
  7e-4 of the strength; in kN and N it was at most 2e-4.
- **Use:** a coarse step that now fails was wrong before in most cases. Cut the step and go on: the model is at
  the last committed state. `KrylovNewton` can need a cut where a false state helped it by chance, and heavily
  loaded concrete columns that soften can stop earlier than before.
- **Cutting does not help after `remove loadPattern` on a yielded member:** the load is gone at once, so each
  later step meets the whole jump. Bring the load down in steps before you remove the pattern, or use
  `ModifiedNewton -initial`.
- **Not fixed:** `LadrunoForceBeamColumn` compares the deformation of the whole element, so an axial uniform load after the axial
  force has yielded can leave wrong section forces. It also has the fault of
  "`getSectionFlexibility()` of a section on its plateau" (WP-1697).
- **Rule:** an element that iterates on its own state tests the residual of each section, not a sum in which they
  can cancel.

#### Follow-up (WP-1754)

`forceBeamColumnThermal` gave the same wrong numbers in 2-D and 3-D, and now has the same tests. See
"`forceBeamColumnThermal`: the section forces do not follow the temperature, or the unloading" (WP-1754).
