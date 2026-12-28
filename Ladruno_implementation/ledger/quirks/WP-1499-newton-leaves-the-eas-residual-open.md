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
- **Elastic shells too, in one step.** With prescribed displacements (`sp`) and `Newton` the first
  step left the enhanced strains out: a wall pushed in one step had stresses 11 % (4 x 4) to 27 %
  (12 x 12) off, with displacements and reactions right. From the second step on they were right.
  A parameter that changed the Poisson ratio did the same. Under loads nothing was wrong.
- **Fix/status:** WP-1573, issue #1573: the element solves them in every update. For implicit layers with
  their default tangent a softening shell now has the energy of its law (527 to 565 for the 540 of the
  bar). With `-implex` layers it is closer than before, but still 24 to 70 % too much with 500 to 4000
  steps: use `-noeas` for a wall that softens under `-implex`. The exact tangents are not cured. `-noeas`
  did not move, nor did elastic sections under loads. To compare with an old run of the default element, use
  `-noeas` in both, or `KrylovNewton` without `betaK0` in the old one (it did correct them, but
  not to the end past the peak: 746 to 864 for the bar).
- **Left:** where a law jumps there may be no enhanced strain that balances the shell.
  `ASDConcrete3D -crackPlanes`, implicit, does (#1623): `Newton` can then alternate between two
  states and refuse a step that it passed before, on a residual it did not see. Smaller steps do
  not always help; `KrylovNewton` got past it in every run. The solver stops before the jump and
  does not look behind it: in 14 to 40 % of such exits a balanced state did exist at the same
  displacements, with forces 2 % away in the median and 11 % at most.
- **`Newton` alternates at the yield point of the steel.** With the enhanced strains in balance, a
  fully cracked shell carries the force of its reinforcement alone at all four points. When
  `Hysteretic` steel yields there, its stiffness changes by a factor of 3000, and `Newton` can go
  back and forth between yielding and unloading with a period of two iterations. On a 12 x 12
  distorted `-implex` wall one step is refused down to 1/64 of its size, and round-off decides
  whether it passes: with node coordinates moved by 1e-14 to 1e-12, 5 of 10 runs stopped at 26 of
  30 mm. Before the fix all 10 finished, one of them with 14 cuts. With elastic steel there is no
  cut. `KrylovNewton`, from the start or only for a refused step, finished all 8 runs.
- **Implicit distorted walls need many iterations, or a second algorithm.** Four meshes (6 x 6 and 8 x 8,
  distorted by 0.15 and 0.3 of a cell, implicit `ASDConcrete3D`) were pushed to 15 mm with plain
  `Newton`. With at most 100 iterations three of them stopped at 2.5 to 4 mm. With 1000 they passed
  14.5 mm, all four with `ASDSteel1D` bars and the two 6 x 6 ones with `Hysteretic` bars; the 8 x 8 ones
  with `Hysteretic` bars stayed at 13.5 mm. With `KrylovNewton` and `NewtonLineSearch` for a refused
  step and a tolerance of 1e-5 all eight walls finished, in 2.5 to 8 times the time of an older build.
  Older builds got further with 100 iterations on the three meshes, with enhanced strains out of
  balance by up to their full terms.
- **A solve inside the shell can end at its limit of 25 iterations.** With the default secant tangent of
  `ASDConcrete3D` the stiffness from the sections was up to 600 times the true one in a corner shell.
  Nearly all of these are trial states: in the eight walls above 11 of 24,584 accepted states were open
  by more than 1e-6 of the terms, one of them by more than 1e-3 (1.1e-3).
- **The exact tangents still give a softening shell too much energy.** With `LadrunoRCConcrete
  -dualTangent` or `ASDConcrete3D -tangent`, implicit, it can stay in its uniform state, which balances
  but is not stable: 700 to 1082 with 8 cells, where 540 is given and older builds gave 1071 to 1082.
  Some step counts stop early. The default tangent gives 527 to 565, and `-noeas` 534 to 541 with either.
- **`-implex` layers too, with any tangent.** The bar dissipates 921, 815, 737 and 669 with 500, 1000,
  2000 and 4000 steps, where `-noeas` gives 574, 546, 543 and 542. Older builds stayed near 1085 at any
  number of steps. Not proven: a step with `-implex` is linear, so it has one solution, and the crack can
  move into one row of Gauss points only from step to step. On a 12 x 12 distorted `-implex` wall the
  peak is 1 % above that of `-noeas`.
- **A lower load past the peak.** The crack localizes in one row of Gauss points, as the
  characteristic length assumes. On a 6 x 6 wall with `LadrunoConcrete3D` the load at 0.2 mm is
  160 kN with steps of 0.0125 mm or less, where `-noeas` has 189. Before the fix the step size
  decided which of the two came out. The load drops a second time between 0.37 and 0.4 mm, and
  there `Newton` does not converge with a step of 0.05 mm. With step cuts the wall finishes.
- **A large step past cracking can have more than one balanced state.** On a cyclic wall one step
  of 1 mm ends 6e-3 apart with `Newton` and `KrylovNewton`, both balanced, at any tolerance; with
  quarter steps they agree to 4e-8. `-noeas` does not show it there.

Learned 2026-12-27 and 2026-12-28.
