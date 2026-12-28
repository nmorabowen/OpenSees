---
wp: WP-1499
title: "Default ASDShellQ4 with nonlinear layers, builds before WP-1573: Newton never closes the equilibrium of the enhanced strains, and a softening shell dissipates twice its fracture energy"
date: 2026-12-27
pr: "#1570, fixed in #1613"
---
### Results of the default `ASDShellQ4` with nonlinear layers are not comparable across WP-1573

- **Bites:** a build before WP-1573, enhanced strains on (the default), layers that crack, soften or
  yield, `Newton` or `NewtonLineSearch`. Two algorithms converged to different answers at any
  tolerance: 0.5 % in the load factor of a static push, 0.2 to 6 % in the largest displacement
  (Newmark), 2.8 % in the end shear of a cyclic wall. A refused step, a restore or `betaK0 = 1e-15`
  moved the path as well.
- **Worst past the peak:** a softening bar dissipated 1081 where its law was given 540.
  `getCharacteristicLength()` halves the length because the shell localizes in one row of Gauss
  points; with the enhanced strains standing still it did not, and both rows softened.
- **Why:** `calculateAll()` clears `m_eas->Q_residual` on every call and fills it only when forces
  are asked for. `Newton` asks for the tangent right before it updates, so the internal DOFs were
  corrected with a residual of zero. The global test saw nothing: the condensed force contains the
  open part.
- **Fix/status:** fixed in WP-1573, issue #1573: the element solves them in every update. `-noeas`
  and elastic sections did not move. To compare with an old run of the default element, use
  `-noeas` in both, or `KrylovNewton` without `betaK0` in the old one (it did correct them, but
  not to the end past the peak: 746 to 864 for the bar).
- **Left:** where a law jumps there may be no enhanced strain that balances the shell.
  `ASDConcrete3D -crackPlanes`, implicit, does (#1623): `Newton` can then alternate between two
  states and refuse a step. Another step size or `KrylovNewton` gets past it.
  Learned 2026-12-27.
