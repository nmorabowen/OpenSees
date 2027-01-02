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
  elongation of the step before. Moved to the right update it saved nothing either: 200 random fires took 5858 global
  iterations without it, 5863 and 5864 with it. The 3-D element puts no thermal force into its basic forces, so it
  needs a second global iteration in any case.
- **Use:** a coarse fire step that now fails was wrong before in most cases. Cut that step, or use `KrylovNewton`. A free
  steel bar heated by 100 degrees in a step fails with `Newton`, and with `dispBeamColumnThermal` too; before, it
  was accepted with four times its elongation.
- **Cooling of concrete was never right, and now fails more often:** the fibre sections pass 0 as the maximum
  temperature, `Concrete02Thermal` divides by it once the temperature falls, and its strength is not a number. A
  section tried twice at one temperature shows it. Of 240 members with concrete 150 stop at the first cooling step;
  130 did so before, and the others went on with that strength.
- **Concrete that cracks** can stop a few steps earlier than before.
- **A step that fails can take long,** in the worst case found five minutes for one 3-D element. No single update
  hangs. Each global iteration throws the element far off (rotations of several radians), and the element still finds
  a state there, in 20 to 50 parts of 120 passes, about 1.2 ms a pass. The limit of 100 parts is that of
  `forceBeamColumn`. Of about 25000 steps that succeed three needed more than 25 parts, so a lower limit would lose a
  few good steps. Give the test about 10 iterations (none of 10500 good steps took more than 9) and cut the step.
- **Not fixed:** `remove loadPattern` of a fire leaves the last temperature in the sections; bring the
  temperature back to zero first. The 2-D element drops a partial uniform load. `dispBeamColumnThermal` in 3-D
  adds the thermal force twice to its end forces.
- **Rule:** a guess that is corrected by a residual is not a state until the sections have seen the correction.
