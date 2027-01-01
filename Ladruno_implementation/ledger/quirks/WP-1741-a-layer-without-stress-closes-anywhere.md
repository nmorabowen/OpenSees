---
wp: WP-1741
title: "A layer that carries nothing closes at any strain across: absolute stress tolerances in wrappers of a 3D law"
date: 2027-01-01
pr: "#1747"
---
### A bent slab loses its whole reaction in one converged step, or a wall gives other forces in kN-mm than in N-mm

- **Bites (until WP-1741):** concrete laws whose tension strength ends at or near zero under
  `PlateFiber`, `PlaneStress` and `BeamFiber`, and with them `LayeredShell`. A cantilever strip
  of 200 mm with `ASDConcrete3D` straight in the section fell from 27.7 kN at 0.9 mm to 4e-5 kN
  at 1.0 mm (`ShellMITC4`, N-mm), and the step converged. The right value is 26 to 33 kN from 0.6
  to 1.5 mm. With `ASDShellQ4 -noeas` it fell at 0.8 mm. In kN-mm it happened to hold.
- **Why, 1 (#1741).** The loop for the strain across ended when the stress across was below an
  **absolute 1e-8**. Concrete that has lost its strength is below that at **any** strain across,
  and sooner in kN-mm, where 1e-8 is 1e-5 MPa. The loop took its first evaluation, at the strain
  of the trial before. In N and m 1e-8 is about round-off, so some trials used all their passes
  for nothing.
- **Why, 2 (#1644).** With shear across the layer and a secant tangent the steps can be a million
  times too small. 21 passes, or 400, end anywhere, and a small step proves nothing. The loop
  then returned success.
- **Rule for such loops:** end by the size of the **step**, and by the stress only as a part of
  the elastic tangent. Where Newton does not close, enclose the answer and bisect. Start from the
  **last commit**: a start from the last trial makes the result depend on the trials before, and
  after one wild trial it is far off. That start needs a search without a small limit of passes;
  with 21 passes it is worse than the other one. It also takes an evaluation or two more per
  trial, 20 to 60 % of the time of a bent slab. `PlateFiber` saves them by starting along the
  tangent of the last commit.
- **Keep the strain that the stress was computed at,** not that strain plus the last correction.
  A restored model asks each layer once more, and with the correction added the stresses of a
  cracked wall came back off by 3e-10 (`test_wp1499_asdshell_state.py` allows 1e-12).
- **An exact tangent can throw the strain to 1e17,** where round-off makes the stress across
  exactly zero. Nothing farther than a strain of 1 from the last commit may count as closed.
  `BeamFiber` with `ASDConcrete3D -tangent` and shear lost the fiber that way in 1 of 12 paths:
  strains across of 1e3, no stress, return value 0. A tangent that falls needs help (a part of the
  elastic one is added until the stress rises with every strain), and a step that turns the stress
  round has to be shortened.
- **There can be several answers.** A law that softens can have a crack that closes across the layer
  at one strain, and a dead layer at another. The search takes the first one its steps lead to. Of
  1880 paths made to provoke it, 7 parted from an own search that takes the nearest one. With the
  old loop it was 386. A layer that suddenly carries nothing can therefore still be a true answer.
- **A refused trial is not a refused step.** A law that refuses far strains (`LadrunoConcrete3D`,
  `StagedStrain -maxStrain`) refuses a step of the search that is too long, although the answer is
  near. Shorten the step, and never start the next trial from the strain that was refused.
- **Nor is every negative code a refusal.** `ASDConcrete3D -implexControl` returns -10 where the
  IMPL-EX error is above its limit, but the state is there. On the way to the answer that error
  means nothing. The wrappers took it at the first strain they tried, and a shell compressed to
  -0.003 stopped at step 5 of 16. Now it counts where the layer is closed.
  `LadrunoStressFreeStrain::refuses()` tells the two apart.
- **`ASDConcrete3D` has a switch at zero.** A principal stress above 1e-6 of the smallest stress step
  in its table counts as tension, below it does not. In biaxial compression a stress across of
  1e-6 MPa instead of 1e-8 MPa in one step moved the next one by 0.37 MPa. So a wrapper has to
  close the layer well below that.
- **What changes for a model:** slabs with such a law now crack step by step, which takes more
  iterations, and a step may be refused where it used to converge to nothing. Bent slabs of other
  concrete take up to 30 % more CPU time for the same result. With `-tangent` they take as long as
  before or half of it.
- **A slab without residual strength can still fall to zero in one converged step.** The layers are
  right then: the dead slab is a second balance. The strip above falls with steps of 0.2 mm that
  are imposed with `sp`, and holds with 0.1 mm. Use smaller steps, `DisplacementControl`, or a law
  that keeps a few percent of its strength.
- **Force-based columns with an `NDFiber` section need a residual strength.** With a tension law
  that ends at zero the element is now refused after the peak (0.3 % drift in the test column).
  Before, it finished with a force that depended on the step: 106, 196 or 226 kN at 0.25 % drift
  with 20, 80 or 320 steps. The true force is about 240 kN. With `-tangent` and a residual strength
  the same column now finishes in 0.2 s, where it did not in 25 s.
- **Trials above a strain of 0.05 in one step get no search** in `PlateFiber`. They come from
  iterations that overshoot and are thrown away, and a search in every layer made them the larger
  part of the run time.
- **A layer that stays open** is kept at its best point, and the wrapper warns once, when such a
  layer is committed. Trials do not warn: most of them are followed by one that closes.
- **Still open:** `BeamFiberMaterial2d`, `BeamFiberMaterial2dPS` and `PlateFiberMaterialThermal`
  have the old loop.
