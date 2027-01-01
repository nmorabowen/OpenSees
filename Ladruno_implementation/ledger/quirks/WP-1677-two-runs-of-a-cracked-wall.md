---
wp: WP-1677
title: "Default ASDShellQ4 in walls that crack: what it costs, and how far two runs of the same wall differ"
date: 2027-01-01
pr: "#1699"
---
### Two runs of the same cracked wall with the default `ASDShellQ4` differ by a few kN

- **Bites:** comparing curves of two builds, or of two models that should be the same. An explicit 12 x 12 wall with
  implicit `ASDConcrete3D` layers, its nodes moved by 1e-13: with the solver of WP-1573 up to 3.2 kN between two runs
  before the first broken bar (0.8 in the median of 45 pairs), with that of WP-1677 up to 2.6 (0.9, 55 pairs), and one
  against the other up to 3.0 (0.85, 110 pairs). Static walls do it too: one `-implex` wall ended at 1867, 1908 or 1913
  kN with WP-1573. Move the nodes of the first build and look at its own scatter before you blame the second.
- **Why:** some solves inside the shell end at their limit of 25 iterations (quirk of WP-1499), and round-off decides
  where. With 200 iterations the wall of WP-1573 repeats itself within 0.4 kN, but on a curve 2.8 to 6.5 kN away from
  that with 25 (WP-1677: 3.2 to 6.2, so it is not nearer to them).
- **What it costs,** seconds for that explicit wall, alone on one core (Ryzen 9 5950X):

  | layers | `0997e3845`, before WP-1573 | WP-1573 | WP-1677 | `-noeas` |
  |---|---|---|---|---|
  | implicit | 12.3 | 70.6 | 35.1 | 9.8 |
  | `-implex` | 18.2 | 27.5 | 24.2 | 16.1 |

  Eight implicit distorted walls with `KrylovNewton` for a refused step take 38 % less in sum than with WP-1573, single
  walls 5 to 63 %. Static walls with `-implex` layers cost about the same as before (80 meshes: 2 % less in
  sum). For a
  wall that cracks `-noeas` stays the cheap choice.
- **Which layers gain most:** those on `PlaneStressMaterial` (under `PlateFromPlaneStress`) whose law gives a secant
  tangent, as `ASDConcrete3D` does by default, `-crackPlanes` too: half the time in the explicit wall. 3D laws straight in
  a `LayeredShell` (`PlateFiberMaterial`) and `LadrunoRCConcrete` gain only by fewer trials, 20 % and 26 %. Laws that give
  their exact tangent (`LadrunoJ2`, `-tangent`, `-dualTangent`) need as many trials as before, and so does
  `-nativePlaneStress`.
- **Tried and left out: corrected tangents from the first trial on.** Faster still (2.1 trials per update), and the wall
  repeats itself within 0.01 kN. But the corrections then choose the state where a shell softens: with
  `LadrunoRCConcrete` the wall was 227 kN off, and a softening bar with the exact tangent stopped. Near balance they
  finish what the loop has chosen, in nearly all solves.
- **With some laws the solver chooses the answer, and moved nodes do not show it.** `LadrunoRCConcrete` looks for its
  strain across the layer from that of the last trial and can find another root, so its stress depends on the trials. Of
  150 random single shells under cyclic displacements 60 differ from WP-1573 by more than 1e-4 of the membrane force and
  10 by more than 1e-2, at most 19 %; with the nodes moved by 1e-13 it is 1 and 0. Neither solver is the right one
  there: 11 and 10 states are open. `PlasticDamageConcrete3d` under `PlateFromPlaneStress`: 16 and 10 shells, moved
  nodes 9 and 6. Of the 144 shells that both finish it leaves 58 open somewhere, WP-1573 51; WP-1573 stops in the other
  6.
- **Balanced is not always stable, with either solver.** Neither proves that the state it ends in is stable; the
  positive definite stiffness that the learned steps ask for is that of the trials they have seen. Accepted states with
  a clearly negative stiffness (differences of the residual, checked along the softest direction), WP-1573 and WP-1677:
  softening bar with the default tangent 184 and 32 (30 pushes each, 376,000 states), eight implicit walls 17 and 12
  (24,800), 48 more meshes 22 and 21 (110,000), the explicit wall with seven meshes 135 and 135 (300,300, every fifth
  step). Only the bar gains. In 2,088 and 2,079 more of the explicit wall and 0 and 11 of the bar the probe did not meet
  the state of the run, so those are unknown, not stable. Bars with an exact tangent stay in such states with both:
  22,813 and 22,810 with `-dualTangent`, 2,342 and 2,278 with `-tangent` (1,319 and 2,239 unknown), 30 pushes each.
- **A trial that was thrown away can spoil the ones after it, in two ways.** `PlaneStressMaterial` looks for the strains
  across the layer from those of the last trial, whatever became of that trial.
  - *It went far off.* A step of the shell's solve, or its line search, can take a layer to strains of 1e9. There the loop
    ends open, or closes on a strain across of 1e9 with no stress at all, and no later trial leaves that state: the step
    is refused. It was seen on perfectly regular meshes only, where a push repeats to the bit: a first version of this
    solve stopped 27 of 600 pushes of a softening bar that way.
  - *The layer has nothing left to push with.* The loops stop at a stress below 1e-8, an absolute number. Where the
    concrete has lost all its tension strength any strain across passes that, so the layer keeps the one of another trial,
    and its in-plane stress belongs to that strain. A version that went back to the start of the step but let the first
    evaluation count left 41,689 of 406,080 finished layer states wrong by more than 1 % of the tension strength, in the
    forces and not only in the strain, by up to 4.6 times that strength (14 MPa), without a message. WP-1573 has 146,
    at most 0.2 times: the trap is in the original loops (#1741), and in N and mm it shows more than in N and m.

  So an element with a solver of its own has to number its steps (`LadrunoInnerSolve::nextStep`, `LadrunoThreads.h`): a
  second trial with the same number means that the one before was thrown away. `PlaneStressMaterial` then starts from where
  the step did, and its first evaluation never counts. A signal "the last trial was thrown away" is not enough, because
  nDMaterial `MinMax` and `StagedStrain -maxStrain` can keep a trial from the layer, which then goes back to an older one.
  `LadrunoRCConcrete`, `LadrunoConcrete3D` and `LadrunoJ2` have the same start in a plane stress loop of their own and do
  not listen to the number.
- **Do not give `PlateFiberMaterial` the same starts.** It was tried and is left as it was. With shear across the
  layer and a secant tangent its loop goes towards its answer, but slowly: 22 to 188 passes where 21 are allowed, and
  then it ends open without a message (#1644, #1741). It gets there only because each call goes on where the last one
  ended. Every start that goes back throws that away:
  - back to the last commit after an open loop: wrong layer forces in finished steps, 578 of 7,520 layer states of ten
    bent shells with a stress across above 1e-3 of the tension strength (WP-1573: none), and slabs that no longer
    converge. The shells looked better balanced than before, because the wrong forces balance;
  - from the last tangent, and back to the start of the step after a trial that was thrown away: 5,885 of 16,000 states
    of 400 bent slabs open by more than 1e-2, with five iterations a step (WP-1573: 3,260).

  To check a layer with shear across, look at the stress across in the law itself or set the layer alone again and again
  until nothing moves (`test_layers_with_shear_across`). A path in the plane of the shell does not show any of this.
- **An absolute limit hides in the units.** A trial of the solver skipped the last correction of the strain across once
  the stress was below the tolerance, 1e-8. In kN and mm that is 3e-6 of the tension strength. With the secant tangent the
  next trial starts from a state that is right to round-off anyway; with the exact one of `-tangent` the error went from
  trial to trial: of 1500 small shells with one iteration a step 151 had a layer off by more than 1e-3 of the strength
  (WP-1573: 15); in N and mm and in kN and m it was 8 and 10 (WP-1573: 12 and 14). The limit is 1e-12 now, and with that
  alone it is 10 in kN and mm. An end test on the correction itself has to be as tight: 1e-6 of the largest strain cures
  nothing, 1e-10 does.
- **No start is always the good one: a loop that runs out needs the other.** With `-tangent` a loop can also run away from
  the start of the step. It ends after its 21 passes at a strain across of up to -1.6e5, says nothing, and a line search
  that stops at a jump keeps that trial: 6 of 64,000 small shells held a layer stress of up to 1e9 MPa in one finished
  step, and it was gone in the next. Now a loop that runs out in the solver starts once more from where the trial before
  ended, as it always does outside. Of the 64,000 one is left, 62 MPa where the law gives 30, from an update outside of the
  solver (#1741; WP-1573: none). Small shells with a layer off by more than 1e-3 of the strength are 6, 7 and 8 of 1500 in N and mm,
  kN and mm, kN and m (WP-1573: 12, 15 and 14). Allowing 40 passes instead did less, and so did a bound on the predicted
  start, which was not the cause. With the secant tangent of `ASDConcrete3D` the second start never acts in N and mm, kN and
  mm, kN and m (0 in 190 million calls). With `LadrunoConcrete3D` it acts in 1 of 80 calls and closes few of them, so that law gets slower instead of
  faster: 50 single shells on cyclic paths took 87 s (WP-1573: 74, without the second start 67), 588 large single steps
  947 s (661 and 704; most of it in few of them).
- **In N and m the loop across the layer often cannot close, and the second start doubles that cost.** The tolerance is
  1e-8 Pa there, below the round-off of the stress (1e-8 to 3e-7 Pa). Results are the same, only the time moves. Walls of
  `LadrunoJ2` layers in N and m take 1.1 to 1.7 times as long as with WP-1573, in kN and m 1.0 to 1.1 and in N and mm the
  same. `ASDConcrete3D -tangent` takes 0.8 to 1.2 times as long. With its secant tangent it is still faster (0.6 to 0.8).
  Use kN and m or N and mm, or wait for #1741.
- **A whole wall can run away with `-tangent` and still finish its steps,** with both solvers. 901 walls of 3 x 3 shells,
  `ASDConcrete3D -tangent`, N and m, cyclic, 15 steps: a load above 3000 kN in an accepted step (about 1000 is usual) in 3 walls
  only with WP-1573 and in 6 only with WP-1677, which is no more than chance (p = 0.51); none of 217 in N and mm. Five of the nine
  finish all steps, with loads of 1e22 kN and more. The one sign is the warning that a step was accepted with a shell out of balance
  inside. It comes once, so look for it in the output. The strain across a layer jumps to 1e17 there, where round-off makes the stress across exactly 0 and the loop takes that for the answer (#1741).
- **Finished steps.** Replayed with more evaluations, layers of `ASDConcrete3D` in single shells and slabs that were off
  by more than 1 % of the tension strength, N-mm and kN-mm, one iteration a step: on `PlaneStressMaterial` 146 of 406,080
  with WP-1573 and none now. On `PlateFiberMaterial` it is not decided: 1,476 and 2,425 of 2,901,600, and with five
  iterations a step 199 and 757 of 1,964,160, which lie in 8 and 11 of 300 shells.
- **Softening bars: closer to the law, not right on every mesh.** Bars of 2 to 12 cells, 101 to 400 steps, both laws and
  both algorithms: 99 of 8400 pushes ended early with WP-1573, 8 with WP-1677. 92 of the 99 were bars of 12 cells with
  `KrylovNewton` (4 now); in the other sets it is 7 and 4. On 192 pushes of distorted and regular bars it is 20 and 22,
  with `-noeas` 18. With an odd number of rows from three up the middle row stays uniform and takes twice its energy
  (#1728), with both solvers. `LadrunoRCConcrete` with `Newton` ends there more often than before: 714 in the median for
  653 with 6 cells (540 given), 613 for 549 with 7 cells (463 given). The tolerance of the inner solve, 1e-9, decides
  that, with both solvers and both laws: at 1e-7 all rows stay uniform (1078 with 6 cells), at 1e-12 none does (537, and
  460 with 7 cells, as with `-noeas`).
- **Those bars are right only because something disturbs them.** `_run_bar` holds its bar with `Penalty`, and the round-off
  of that makes the shells leave the uniform state. With `constraints Transformation` and an exactly regular mesh every row
  keeps it, with WP-1573 and WP-1677 and at any tolerance: 1055 to 1081 for 540 (#1728). With nodes moved by 1e-8 of a cell it is
  900 to 1075, by 1e-5 621 to 718, by 1e-3 512 to 541. So a coupon or a single panel under uniform strain needs nodes moved by 1e-3 of a cell,
  or `-noeas`.
- **`-implexControl` refuses less.** A trial used to start with the out-of-plane strains of the trial before, a strain
  that is not that of the layer, and the law could refuse it in a step that was good (19 of 3383).
- **Times from two machines do not compare.** A thread-local lookup costs 17 % of the run where glibc is 2.35, and 3 %
  on the compute nodes.

Learned 2027-01-01.
