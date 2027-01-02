---
wp: WP-1754
title: "forceBeamColumnThermal accepts sections that do not carry the member forces, also from heat alone"
date: 2027-01-01
---
### `forceBeamColumnThermal`: the section forces do not follow the temperature, or the unloading

- **Bites:** two ways into the same fault, both with `analyze` = 0. (1) At constant temperature, all of
  "`forceBeamColumn` reports a converged step although its sections do not carry the member forces" (WP-1697).
  (2) Heat alone, even if everything is elastic. A clamped 2-D bar reported sections without force while its
  ends pushed with `EA alpha dT`; with a law that yields, the strength was then not seen and the end force was
  several times too large. A free 3-D bar heated in steps kept a force in its sections.
- **Why:** the first pass puts the thermal elongation into the sections as a guess. In a clamped bar that guess is
  free of stress, the correction to it takes the whole guess back, and `dv = 0`, so `dW = 0`: accepted, with the
  correction never given to the sections.
- **The unbalance of a heated section is still `Ss - Ssr`.** `Ssr` comes from the strain less the thermal strain,
  so the temperature is in it already. Do not add the stress of `getTemperatureStress()`: that is the fixed-end
  guess of the element. The measures are those of WP-1697 too. Comparing with the elastic strain of the section
  forces instead of with the section deformation was tried on 360 fires and was no better.
- **Fix:** the tests of WP-1697 (energy of the section unbalance, fit, subdivision with the loads, early return
  after `remove loadPattern`) in both elements. Without heat the results are those of `forceBeamColumn` bit for
  bit. The second pass starts from the sections at the new temperature.
- **The guess, 2-D and 3-D:** the 2-D element uses it in the first update after the new temperature, and there it
  works: a free elastic bar needs one pass and one global iteration. The 3-D element had it too, in every update,
  where it threw away what the iteration had found. It is out in 3-D. Limited to the first update it came too early
  with the `Transformation` handler, which updates the elements before they get the temperature, and added the
  elongation of the step before.
- **The first residual of a heated step, 3-D:** the 2-D element puts the thermal force of the new temperature into its
  basic forces (`computeReactions`); the 3-D element did not. So the first residual was zero, and with `NormDispIncr` or
  `EnergyIncr` the step was accepted after one iteration in which nothing had moved: a free bar had no elongation at 25
  degrees and 0.667 of it at 75. Now `getResistingForce` adds the force against the change of the free deformation,
  thermal and elastic (a softer steel bends more under the same moment). A free bar needs one iteration, and steps of
  100 degrees pass with `Newton`. The sections are not evaluated for it: that was tried, and stopped
  every clamped or propped member with concrete at the first cooling step (see below). Only the start of the
  iteration changes, not what is accepted.
- **Not fixed, 2-D with `NormDispIncr` or `EnergyIncr`:** the 2-D element knows the elongation, not the softening.
  Where the elongation moves nothing that is tested, a step can keep the deflection of the step before, with `analyze`
  = 0: 0.90 of the right one at 200 degrees (`EnergyIncr`, steps of 200), 0.93 at 770, and 0.13 after one step to 700
  degrees. 8 of 159 random 2-D fires had such a step, and none with `NormUnbalance`. In 3-D 1 of 264 had one (before:
  96 of 247): a held member that yields by the heat, which an elastic force does not foresee. So use `NormUnbalance`
  in a fire, in 2-D and 3-D. The same repair as in 3-D cures it, but then yielded and concrete members in 2-D stop
  earlier in the cooling, so it was left out.
- **Use:** a coarse fire step that now fails was wrong before in most cases. Cut that step, or use `KrylovNewton`. A free
  steel bar heated by 100 degrees in a step is exact with this element; with `dispBeamColumnThermal` it still fails.
- **Cooling of concrete was never right, and now fails more often:** the fibre sections pass 0 as the maximum
  temperature, `Concrete02Thermal` divides by it once the temperature falls, and its strength is not a number. A
  section tried twice at one temperature shows it. Of 240 members with concrete 150 stop at the first cooling step;
  130 did so before, and the others went on with that strength. In 3-D the new first residual stops 8 of 14 such
  members in the cooling that still went through.
- **Concrete that cracks** can stop a few steps earlier than before.
- **A step that fails can take long,** in the worst case found five minutes for one 3-D element. No single update
  hangs. Each global iteration throws the element far off (rotations of several radians), and the element still finds
  a state there, in 20 to 50 parts of 120 passes, about 1.2 ms a pass. The limit of 100 parts is that of
  `forceBeamColumn`. Of about 25000 steps that succeed three needed more than 25 parts, so a lower limit would lose a
  few good steps. Limit the iterations of the test instead, and cut the step: about 10 with `Newton` (no good step
  of 15000 took more than 9), about 20 with `KrylovNewton` (up to 19), 40 with `ModifiedNewton` (up to 36, in
  steel frames).
- **Cooling a yielded member with `Newton`** can stop, in 2-D and 3-D, with steps of 25 to 100 degrees or more; steps of
  10 passed. Some of these 3-D steps passed before the thermal force was in the first residual. `KrylovNewton` passes
  most of them.
- **Not fixed:** `remove loadPattern` of a fire leaves the last temperature in the sections; bring the
  temperature back to zero first. The 2-D element drops a partial uniform load (#1791). `dispBeamColumnThermal` in 3-D
  adds the thermal force twice to its end forces (#1790).
- **Rule:** a guess that is corrected by a residual is not a state until the sections have seen the correction.
