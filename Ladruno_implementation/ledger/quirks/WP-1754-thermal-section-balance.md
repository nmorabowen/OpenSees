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
  bit. The second pass starts from the sections at the new temperature. In 3-D the guess is used in the first
  update under new loads only; it was used in every update and threw away what the iteration had found.
- **Use:** a coarse fire step that now fails was wrong before in most cases. Cut it, or use `KrylovNewton`. A free
  steel bar heated by 100 degrees in a step fails with `Newton`, and with `dispBeamColumnThermal` too; before, it
  was accepted with four times its elongation.
- **Cooling of concrete was never right, and now fails more often:** the fibre sections pass 0 as the maximum
  temperature, `Concrete02Thermal` divides by it once the temperature falls, and its strength is not a number. A
  section tried twice at one temperature shows it. Of 240 members with concrete 150 stop at the first cooling step;
  130 did so before, and the others went on with that strength.
- **Concrete that cracks** can stop a few steps earlier than before.
- **Not fixed:** `remove loadPattern` of a fire leaves the last temperature in the sections; bring the
  temperature back to zero first. The 2-D element drops a partial uniform load. `dispBeamColumnThermal` in 3-D
  adds the thermal force twice to its end forces.
- **Rule:** a guess that is corrected by a residual is not a state until the sections have seen the correction.
