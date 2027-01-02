---
wp: WP-1790
title: "dispBeamColumnThermal in 3-D counted the thermal force twice after every new load"
date: 2027-01-02
pr: "#1804"
---
### `dispBeamColumnThermal` in 3-D: twice the reaction in a fire, and a wrong shape when pushed

- **Bites:** a clamped bar reported `2 EA alpha T` in its reactions and no thermal moment under a gradient, while its
  sections were right. Five more results were wrong, all with `analyze` = 0. (1) With `DisplacementControl`,
  `ArcLength` or `MinUnbalDispNorm` and a heated member the converged displacements and section forces were wrong.
  (2) So was every static step with the `Linear` algorithm, and every dynamic analysis with one residual per step,
  explicit included; there only an element with `-mass` was right, because it asks for its forces twice. (3) With
  yielding steel heated in large steps `Newton` and `KrylovNewton` failed more often. (4) With `Corotational` and
  rotations about several axes the displacements were
  off by up to 1e-3 of their size in any cut of the step, because it adds up the rotations of the iterations.
  (5) With `Concrete02Thermal` or `ConcreteECThermal` a `LoadControl` step with `KrylovNewton` could converge to a
  wrong state: a node moved by -0.68 mm instead of 0.45 mm.
- **Why:** a new load sets `counterTemperature` = 1. The next `getResistingForce` then updated the sections, whose
  forces hold the thermal part from that moment, and added the fixed-end thermal force of the last section on top: axial
  twice, moments cancelled. Only that one call was wrong. An ordinary `LoadControl` step asks again, so it converged
  to the right state, but for (4) and for softening concrete (5), where the wrong first residual could lead
  `KrylovNewton` to another state in equilibrium. `reactions` applies the loads again, and a path-following integrator does so in every iteration.
- **Hidden where:** `eleForce` after `analyze` was right, and `reactions` itself used up the wrong call. With
  `ElasticThermal -SteelSoft` or `-ConcreteSoft` everything was right, because that material reports a tangent of 0 there.
- **Why the 2-D element is right:** it does not update its sections in `getResistingForce`, and its section gives the
  fixed-end force of the change of temperature, which is zero when the same load is applied again.
- **Fix:** nothing is added. The sections are updated only where the temperatures are new. An update is not free of
  effect: `Steel01Thermal`, updated from its committed state at the same strain and temperature, can change its stress,
  by up to 3 % of `EA alpha T` (100 degrees) in a reaction with an iterative algorithm and 19 % with `Linear`.
- **Not fixed:** in 2-D the first residual has the change of temperature twice with the `Transformation` handler, which
  updates each element at a constrained node after the load. `Linear` then gives twice the elongation in the first
  step, and `Newton` needs one iteration more.
- **Not fixed:** `Linear` forms its tangent before the residual. With `Plain`, or between free nodes, the 3-D element then
  gives the stiffness of the temperature before, so a material that softens needs `Newton`.
- **Not fixed:** `load -nodalThermal` is never given to its node (`setNodalThermalActionPtr` has no caller). So
  `eleLoad -beamThermal -source -node` ends the program, and `-ThermalWrapper` refuses. With the pointer set in a
  trial build both loads had the same fault and are right now. Behind that the 3-D element writes the nodal
  temperatures through a pointer without a vector, and reads the 18 values of a beam as 25.
- **Large heating steps still stop:** steel that yields within a step of 60 degrees can make `Newton` jump between two
  states, and round-off decides whether `KrylovNewton` gets out. Nudged in the last digits, 6 of 300 runs stop (156
  before). In steps of 30 degrees none does.
- **Rule:** compare the reactions with the integral of the section forces, not with `eleForce`, and run a case in which
  the loads are applied more than once per step.
