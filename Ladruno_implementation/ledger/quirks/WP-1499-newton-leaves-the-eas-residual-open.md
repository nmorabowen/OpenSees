---
wp: WP-1499
title: "Default ASDShellQ4 with nonlinear layers: the converged answer depends on the algorithm, Newton never closes the equilibrium of the enhanced strains"
date: 2026-12-27
pr: "#1570"
---
### Two algorithms converge to different answers with the default `ASDShellQ4`

- **Bites:** a wall of default `ASDShellQ4` (enhanced strains) on cracking concrete:
  `Newton` and `KrylovNewton` differ by 0.5 % in the load factor (static push) and by 0.2 to
  6 % in the largest displacement (Newmark), at any tolerance. `-noeas` agrees to 1e-6.
- **Why:** `calculateAll()` clears `m_eas->Q_residual` on every call and fills it only when
  forces are asked for. `Newton` asks for the tangent right before it updates, so the
  internal DOFs are corrected with a residual of zero. With `-corotational` the tangent call
  forms the forces too, and the two algorithms agree.
- **After a refused step or a restore** (`DisplacementControl`, `Newton`) the path is that of an
  uninterrupted run to 1e-9 with `-noeas` or `-corotational`, but not by default: the section
  comes back with its elastic tangent, and the open residual makes the answer depend on it.
  The size depends on the mesh and the layers: 1e-4 of the load factor on a regular cracking
  wall; on a distorted 2 x 2 wall 0.1 to 1 % of the stresses with concrete and **2 to 9 %**
  with J2 layers, displacements up to 1 %.
- **It may also not converge** there: J2 layers, distorted mesh, the same step size again. A
  quarter of the step converged in every case. Unloading one step and loading again can fail in the
  same way, with no refused step, so it is not the revert.
- **Fix/status:** open, issue #1573. It changes every nonlinear result with the default
  element, so it is the owner's decision. Workaround: `-noeas`. An algorithm that forms no
  tangent before an update (`ModifiedNewton`, `KrylovNewton`) helps only without `betaK0`: with
  it every residual asks for the initial stiffness, which clears `Q_residual` as well, and
  `betaK0 = 1e-15` moves the answer by 1 to 5 %. Learned 2026-12-27.
