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
  Under loads nothing was wrong, unless a parameter changed the material in between: with the Poisson
  ratio from 0.05 to 0.45 a membrane force of one shell was off by 23 % of the largest.
- **Fix/status:** WP-1573, issue #1573: the element solves them in every update. For implicit layers with
  their default tangent a softening shell now has close to the energy of its law: 527 to 565 for the 540 of
  the bar with 8 cells, but not on every mesh (below, #1728). With `-implex` layers and `Newton` it is
  closer than before, but still 24 to 70 % too much with 500 to 4000 steps: use `-noeas` for a wall that softens under `-implex`. The exact tangents are not
  cured. `-noeas` did not move, nor did elastic sections under loads. To compare with an old run of the
  default element, use `-noeas` in both, or `KrylovNewton` without `betaK0` in the old one (it did correct
  them, but not to the end past the peak: 808 to 873 for the bar, implicit).
- **Any algorithm can stop at first cracking, `KrylovNewton` most.** Bar of 12 cells, regular mesh, both concrete laws,
  101 to 400 steps: `KrylovNewton` stops in 92 of 600 pushes between steps 2 and 6, 12 on older builds, 8 with
  `-noeas`, and `Newton` passes all 92. With the nodes moved by 5 % of a cell it is the other way round: 12 of 30,
  28 on older builds, 7 with `-noeas`. Give a refused step the other algorithm.
- **Left: a shell whose four points all soften takes twice its energy** (#1728), because of the halved length. In the
  bar on a regular mesh with 3, 5, 7 or 9 rows the middle row stays uniform, in balance but not stable: 1.31, 1.12,
  1.08 and 1.06 times the energy, 0.98 to 1.00 with 1, 2, 4 or 6 rows. With the nodes moved by up to 5 % of a cell it is
  1.07 to 1.22 and with 20 % 1.46 to 2.55, with `-noeas` 0.99 to 1.11 and 1.23 to 2.28, on older builds with `Newton`
  always about 2 or more. So a bar that is right on one mesh proves nothing for the next: try odd numbers of rows too.
- **Left:** where a law jumps there may be no enhanced strain that balances the shell.
  `ASDConcrete3D -crackPlanes`, implicit, does (#1623): `Newton` can then alternate between two
  states and refuse a step that it passed before, on a residual it did not see. Smaller steps do
  not always help; `KrylovNewton` got past it in every run of the implicit walls. The solver stops before
  the jump and does not look behind it: in 14 to 40 % of such exits a balanced state did exist at the same
  displacements, with forces 2 % away in the median and 11 % at most.
- **`-implex` with `DisplacementControl` needs `-implexClock step`** (WP-260r). By default the law extrapolates its
  damage with the ratio of two time steps, and the time is the load factor here. At a load peak its last increment
  is almost zero: in the refused step of a cyclic wall the ratio was 800 in the median and up to 4600, another one
  in each iteration, and `Newton` moved the wall by 4 to 10 mm for a step of 0.25. Of 28 runs 12 finished, 18 on
  older builds and 17 with `-noeas`; with `-implexClock step` all 84 did, without one cut.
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
  `Newton`. With at most 100 iterations three of them stopped at 2.5 to 4 mm, the fourth got to 12 to
  13 mm. With 1000 they passed 14.5 mm, all four with `ASDSteel1D` bars and the two 6 x 6 ones with
  `Hysteretic` bars; the 8 x 8 ones with `Hysteretic` bars stayed at 13.5 mm. With `KrylovNewton` and
  `NewtonLineSearch` for a refused step and a tolerance of 1e-5 seven of the eight walls finished in every
  run, one 8 x 8 wall in 8 of 10 within 200 s, in 2.5 to 8.4 times the time of an older build. At 1e-6
  three of the 8 x 8 walls did not finish in 200 s, and one run stopped at 8.25 mm. An older build passed
  all eight with 1000 iterations in 9 to 42 s, with enhanced strains out of balance by 0.5 to 0.7 of their
  terms. **`-noeas` with the two extra algorithms finished all eight in 8 to 25 s at 1e-5,** with the shear
  within 2 %. It needs them too: with plain `Newton` at 1e-6 it finished two.
- **On older builds such a wall can finish in a false state.** With the two extra algorithms and `Hysteretic`
  bars 5 of 7 finished runs of one 6 x 6 wall ended at 1163 to 1307 kN, where the right load is 2193 (1e-5). At
  1e-6 it was 13 of 27 on four walls, down to 397 kN for 2148. Since WP-1573 no finished run is false.
- **A solve inside the shell can end at its limit of 25 iterations.** With the default secant tangent of
  `ASDConcrete3D` the stiffness from the sections was up to 600 times the true one in a corner shell.
  Nearly all of these are trial states: in the eight walls above 11 of 24,584 accepted states were open
  by more than 1e-6 of the terms, one of them by more than 1e-3 (1.1e-3; up to 3e-3 in other runs).
- **Enhanced strains that run away are held.** Where the bars are broken (`MinMax`) and the concrete is down
  to its residual strength, or where every bar of a shell of bars only yields, a shell has a constant force and
  next to no stiffness. No enhanced strain may balance it then, and the solver's strain grows by a constant
  factor in every iteration, up to 1e4 after 25 of them. The global test sees no change of force and would accept
  it: older builds did, with strains up to 1e24 in 7 to 8 of 10 shells of bars, and up to 1000 times those of
  the nodes in a wall with broken bars. Now the shell goes back to its enhanced strains of the last commit, and
  the iteration goes on from there. Until an update balances the shell, its nodal forces are those of its
  sections. If a step is accepted in that state, the shell is out of balance, and a warning at the next step
  names it and the time, once for each model. In ten runs of a 12 x 12 wall that broke 28 to 35 of its bar
  points, this was one shell in one step, and in 56 runs of a 6 x 6 wall one more.
- **Shells of bars only: put concrete into the section, or use `-noeas`.** Without hardening they can still stay
  out of balance once every bar yields: about 1 in 15 random shapes by more than 1e-2, where nearly all did
  on older builds. A hardening of 1e-4 cures that, but not the next one.
- **Shells of bars that can break (`MinMax`) can lose all their load in one large step, and nothing says so.** The
  iteration throws the free nodes past the limit, every bar breaks, and without forces everything is in
  balance. A cantilever of one shell, 39 random shapes, pushed by 8 mm in steps of 2 mm with `Newton`: 17 shapes
  with a hardening of 1e-4 and 8 with 1e-2, on older builds 5 and 10. Far fewer are stopped (2 and 6, before 23 and
  15), so more finish with their load: 20 and 25, before 11 and 14, with `-noeas` 34 and 35. `KrylovNewton`
  loses 22 and 10, before 28 and 4. In steps of 0.5 mm one shape each is lost. With a soft layer of 3e4 kN/m2 in the
  section none is, where older builds lost 14 and 4. A stricter `AGQIhold()` was tried: it still lost 16 and 5, and
  not one shell more finished with its load. In all of them the nodes alone were past the limit.
- **After the peak `-noeas` keeps more stress in a single panel.** PV27 and PV19 of Vecchio and Collins on one
  shell, one node moved by 1e-4 of the side: 3.73 and 3.57 MPa at a shear strain of 0.012, the default shell 0.65
  and 1.85, the peaks are the same. That is with the law written for half the length of the shell. Written for all of it,
  as it must be with `-noeas`, `-noeas` gives 0.90 and 3.01. Which one is right is not known.
- **`-noeas` needs the length across the crack.** The shell reports its shortest side as its length. Shells twice as long
  across the crack as along it take 1.98 times the energy of the law with `-autoRegularization`, with the short side across
  the crack 0.98, as square ones (#1728).
- **A few strains far above those of the nodes are real.** In one run in ten of that wall some shells had enhanced
  strains of 20 to 31 times the nodes' and were balanced to 1e-7; they came back to 7 times in the next
  steps. Older builds have such strains in 3 of the 10 runs, up to 1030 times and out of balance. `-noeas`
  spreads the same crack over the two rows of Gauss points.
- **With `-implex`, read the base shear from the load factor, not from the reactions, while bars break.** At the
  commit the law replaces its extrapolated stress by the corrected one, and the reactions are formed from that. In
  ten runs of that wall they differed from the load by 545 kN in the median and 3785 at most, with older builds by
  1370 and 20,400, with `-noeas` by 1521 and 1530, where the load was 1000 to 1500. The default shell adds a second
  cause: the condensation multiplies the residual that the commit opens with a matrix that can be nearly singular.
  A cyclic 6 x 6 wall with `-crackPlanes` had a single false peak like that in 4 of 14 runs, up to 5769 kN with a
  load of 1140. The wall itself was in balance and stayed on its path. Older builds and `-noeas` had none there.
- **Reading the forces of a shell after a step can change an explicit run of shells of bars.** The next update
  then starts from an extrapolation with the matrices of that call, without it from the last enhanced strains.
  Where all bars yield, the matrix is nearly singular, and a residual that stays open becomes a false force on
  the nodes. Of 200 free shells 29 got more than 1.3 times the velocity of `-noeas` on older builds when the forces
  were read, and 3 when not. Now it is 3, 7 times at most, and none. `-noeas` does not have it.
- **The exact tangents still give a softening shell too much energy.** With `LadrunoRCConcrete
  -dualTangent` or `ASDConcrete3D -tangent`, implicit, it can stay in its uniform state, which balances
  but is not stable: 700 to 1082 with 8 cells, where 540 is given and older builds gave 1071 to 1082.
  Single values move by up to 140 with the last digits. Some step counts stop early; `Newton` does at 150,
  300 and 350 steps on older builds and with `-noeas` as well, and now also at 425 or 450. The default tangent gives 527 to 565 there, and
  `-noeas` 534 to 541 with either.
- **`-implex` layers too, with any tangent.** With `Newton` the bar dissipates 921, 815, 737 and 669 with
  500, 1000, 2000 and 4000 steps, where `-noeas` gives 574, 546, 543 and 542. Older builds stayed near 1085
  at any number of steps. `KrylovNewton` gives 900 and 801 with 500 and 1000 steps, on older builds too.
  `LadrunoRCConcrete` and `ASDConcrete3D` agree within 0.5 %. Not proven: a step with `ASDConcrete3D -implex`
  is linear, so it has one solution, and the crack can move into one row of Gauss points only from step to
  step. On a 12 x 12 distorted `-implex` wall the
  peak is 1 % above that of `-noeas`.
- **A lower load past the peak.** The crack localizes in one row of Gauss points, as the
  characteristic length assumes. On a 6 x 6 wall with `LadrunoConcrete3D` the load at 0.2 mm is
  160 to 162 kN with steps of 0.0125 mm or less and 166 to 190 with steps of 0.025 and 0.05, where `-noeas`
  has 189. Before the fix it was 160 or 189, by the step size. The load drops a second time between 0.37 and 0.4 mm, and
  there `Newton` does not converge with a step of 0.05 mm. With step cuts the wall finishes.
- **A large step past cracking can have more than one balanced state.** On a cyclic wall one step
  of 1 mm ends 6e-3 apart with `Newton` and `KrylovNewton`, both balanced, at any tolerance; with
  quarter steps they agree to 4e-8. `-noeas` does not show it there.

Learned 2026-12-27 and 2026-12-28, the meshes and the stops 2027-01-01.

#### Follow-up (WP-1677)

In these walls the solve takes half the trials, and the eight implicit distorted ones above 38 %
less time. All eight still finish, none in a false state, with 4 of 24,672 accepted states open by
more than 1e-6, the worst by 9.8e-4 (WP-1573: 10 of 24,428, 6.8e-4). What a shell in this state does
is as described here. In 12 x 12 `-implex` walls a shell can be left open by more for one step: of ten
walls that differ by 1e-12 or less in their nodes eight pass the same step with the same shell open,
by 3.6e-3 (WP-1573: 3 shells, up to 6.4e-6). In 398 such walls
with different meshes it is not more than chance: above 1e-3 in 6 meshes only with WP-1573, in 9 only
with WP-1677, in 2 with both; above 1e-6 in 38, 15 and 14. The shell closes in the next step, and the
base shear at that step is as near to that of 200 iterations as in the steps before (at most 7 kN of
1,920 with either solver).
