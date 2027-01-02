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
  trial. `PlateFiber` saves most of them by starting along the tangent of the last commit.
- **Keep the strain that the stress was computed at,** not that strain plus the last correction.
  A restored model asks each layer once more, and with the correction added the stresses of a
  cracked wall came back off by 3e-10 (`test_wp1499_asdshell_state.py` allows 1e-12).
- **An exact tangent can throw the strain to 1e17,** where round-off makes the stress across
  exactly zero. Nothing farther than a strain of 1 from the start of the search may count as closed.
  `BeamFiber` with `ASDConcrete3D -tangent` and shear lost the fiber that way in 1 of 12 paths:
  strains across of 1e3, no stress, return value 0. A tangent that falls needs help (a part of the
  elastic one is added until the stress rises with every strain), and a step that turns the stress
  round has to be shortened.
- **There can be several answers.** A law that softens can have a crack that closes across the layer
  at one strain, and a dead layer at another. The search takes the first one its steps lead to. Of
  1880 paths of `ASDConcrete3D` in N-mm made to provoke it, 4 parted from an own search that
  takes the nearest one. With the old loop it was 386. A layer that suddenly carries nothing can
  therefore still be a true answer.
- **A crack can open without end.** With some tables no strain across makes the stress zero: it falls
  towards zero as the crack opens. The right stress is that of the open crack. A search that gives
  up there and goes back to an early point is off by 1 MPa.
- **A refused trial is not a refused step.** A law that refuses far strains (`LadrunoConcrete3D`,
  `StagedStrain -maxStrain`) refuses a step of the search that is too long, although the answer is
  near. Shorten the step, and never start the next trial from the strain that was refused.
- **A negative code means there is no stress to use, with one exception.** `Parallel3D` answers -1
  where one of its laws refuses, and adds up the old stress of that law. A search that took this for
  a stress ended at one that no strain across has. The exception is `ASDConcrete3D -implexControl`:
  -10 says that the IMPL-EX error is above its limit, and the state is there. On the way to the
  answer that error means nothing. The wrappers took it at the first strain they tried, and a shell
  compressed to -0.003 stopped at step 5 of 16. Now it counts where the layer is closed.
  `LadrunoStressFreeStrain::refuses()` tells the two apart. Around `Parallel3D` the -10 arrives as
  -1, so there it still ends a trial early.
- **`ASDConcrete3D` has a switch at zero.** A principal stress above 1e-6 of the smallest stress step
  in its table counts as tension, below it does not. In biaxial compression a stress across of
  1e-6 MPa instead of 1e-8 MPa in one step moved the next one by 0.37 MPa. So a wrapper has to
  close the layer well below that.
- **What changes for a model:** slabs with such a law now crack step by step, which takes more
  iterations, and a step may be refused where it used to converge to nothing. Pushed with `sp`,
  slabs with `-tangent` or `PlasticDamageConcrete3d` take 20 to 120 % more iterations as well. The
  CPU time stays the same or falls with `-tangent`, and is 0.6 to 1.5 times the old one with
  `PlasticDamageConcrete3d`. Bent slabs with a secant tangent take up to 30 % more CPU time in
  N-mm and 20 to 60 % in kN-mm for the same result: in kN-mm the old loop stopped early.
- **Dead fibers cost more.** A fiber of `BeamFiber` that has lost its tension strength takes about 5
  times the CPU time per trial of the old loop, with `-tangent` up to 12 times, because the old one
  stopped without an answer. A cantilever of `dispBeamColumn` elements took 14 to 31 % longer.
- **A slab without residual strength can still fall to zero in one converged step.** The layers are
  right then: the dead slab is a second balance. The strip above falls with steps of 0.2 mm that
  are imposed with `sp`, and holds with 0.1 mm. With `-tangent` smaller steps do not help: of 14 step
  sizes from 0.03 to 0.17 mm it lost its load within 1 mm at 8, and at 10 before. The other runs
  still carried load but had not reached 1 mm after 14 s, or were refused. Use a law that keeps a
  few percent of its strength (all step sizes then follow one curve), or `DisplacementControl`.
- **Force-based columns with an `NDFiber` section need a residual strength.** With a tension law that
  ends at zero the force after the peak depends on the step, before and now. The test column at
  0.25 % drift, with the step of 20, 40, 80, 120, 160, 200 and 320 steps to 0.5 %: 106, 226, 196,
  226, 226, 227 and 226 kN before, 240, 221, 238, 230, 158, 158 and 226 kN now, for 2 to 51 s of CPU
  time where it was below 1 s. On to 0.5 % it is refused at 0.33 %, or neither finishes nor stops in
  58 s. A second column is refused at 0.20 to 0.24 % with all seven steps, before with one of them.
  With 10 % residual strength both give 267 kN at once. With `-tangent` as well the column now
  finishes in 0.2 s, where it did not in 45 s.
- **`-implexControl` does nothing under `ShellMITC4` and `ShellDKGQ`.** Both drop the code of the
  section. Use `ASDShellQ4` where the control has to refuse a step.
- **A law can have no initial tangent.** `Simplified3DJ2` answers zero before its first trial, and
  `Parallel3D` keeps that zero for good. A limit measured with it is never met. Take the current
  tangent then (`LadrunoStressFreeStrain::elasticTangent()`).
- **The search must not depend on the trial before.** One version left it out above a strain of 0.05 in
  one step, where most trials are overshoots that are thrown away, and ran it once the iteration
  hardly moved. The stress of a layer jumped by 2 MPa where the search came in, so the next
  correction was large again and the search went off: Newton went round in circles on a shell that
  the old loop solves. To search in `commitState()` is no way out. The forces that were in balance
  change after the test, and `Domain::commit()` drops the code of a law that refuses there.
- **Trials above a strain of 1 in one step get no search** in `PlateFiber`, only the first seven
  steps. That is a fixed limit, far above what these shells are made for. Without it, models that
  diverge with an exact tangent took 2 to 3 times as long, for states that are thrown away.
- **Round-off must not pick the answer.** With an exact tangent the steps can run onto a strain at which
  the stress across is zero but falls. There is an answer on each side of it, 3 MPa and 298 MPa in one
  step of `LadrunoConcrete3D`, and what is left at that point is 1e-16. Its sign sent the three equal
  layers of one shell to different answers. The search now goes back to the side of the last commit.
  If there is no answer on that side, the zero where the stress falls is taken.
  Where the law itself jumps between two states (#1234) no search can help.
- **The law has to stand at the answer.** A search asks the law at strains that it does not take. If the
  last one was such a strain, the law keeps that state, and the stress and the commit are those of another
  strain than the one the wrapper stores. Nothing tells. One version of this search did it in 1.8 % of the
  steps of a law that ends at zero with `-tangent`, mostly by less than 1e-4 MPa, once by 0.4 MPa. Remember
  where the law was asked last, and ask again if that is not the answer.
- **A layer that stays open** is kept at its best point, and the wrapper warns once in each model,
  when such a layer is committed. Trials do not warn: most of them are followed by one that closes.
- **A wall can need shear strain across** (`InitStrain` with a shear strain across, for example). A
  search for the normal strain alone is then no answer, however small the rest of the loop was.
- **Still open:** fibers of `BeamFiber` whose law ends at zero, with `-tangent` and shear. The
  search can still run out of evaluations: 26 of 3682 steps made to provoke it were off by more
  than 1 % of the strength, the worst by 2.5 times the strength. The wrapper warns at the commit.
- **Still open:** `BeamFiberMaterial2d`, `BeamFiberMaterial2dPS` and `PlateFiberMaterialThermal`
  have the old loop.
