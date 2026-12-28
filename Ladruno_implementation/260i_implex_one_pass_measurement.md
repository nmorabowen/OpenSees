---
title: "WP-260i: one pass per step under IMPL-EX, the measurement"
project: Ladruno
type: measurement note (no code; nothing under SRC/ is changed)
status: "draft; recommendation written, to be confirmed on 0997e3845"
program_issue: "#1156"
updated: 2026-12-27
related:
  - "[[_wp260_shell_performance_scoping]] (section 5 item 4, section 7 step 4)"
  - "[[260s_asd_plane_stress_kernel]]"
  - "[[260r_asd_implex_clock]]"
---

# One pass per step under IMPL-EX: is it worth building?

Under `-implex` the stress of a concrete point is affine in the strain within a step, so one tangent, one factorization, one
solve and one residual check could be enough. Before any code is written, this note answers three questions, in order:

1. Is new code needed at all, or does another convergence test already give it?
2. What makes the wall building iterate?
3. What would one pass save, as a share of the step and of the whole run?

## Recommendation to the owner

**Stop: do not write a one-pass algorithm. Go: change two settings of the building.** The settings give 1.26x per step on the production push, with the same displacements to 7e-9. A new algorithm would add nothing there,
because one pass per step under load already exists (`algorithm Linear`), and its error, 3e-3, comes from the hinges, which no algorithm of this kind can follow.

| Case | Settings alone, ms per step | Gain per step | Gain of the whole run | What new code would add |
|---|---:|---:|---:|---|
| **Building, production push** (ramp, `-drillingNL`, 96 steps of 1/400), 16 threads | 918 to 730 | **1.26x [M]** | **1.17x [M]** | nothing: the push is not under displacement control |
| Building, the same ramp with steps of 1/100, 16 threads | 1,072 to 766 | 1.40x [M] | 1.15x [M] | nothing |
| the same, 1 thread | 4,255 to 3,058 | 1.39x [M] | 1.22x [M] | nothing |
| Building, static push, 1 thread (linear drilling, build with #1498) | 4,734 to 3,095 | 1.53x [M] | 1.30x [M] | nothing under load. If it were pushed under displacement control: 1.31x to 1.51x per step [E] |
| L wall, displacement control, 1 / 16 threads | 496 to 448 / 125 to 103 | 1.11x / 1.22x [M] | not measured | 1.45x / 1.36x per step, when one iteration is enough [E] |

- **The two settings:** `test NormUnbalance 1e3` in place of `EnergyIncr 1e-9`, and for a static push `Newmark` without mass in place of `LoadControl`. "Whole run" includes the model, the gravity and the modes, but not the recorder.
- **What is left for new code is small and separate:** `DisplacementControl` forms and factorizes one tangent per step for nothing under `-implex` (section 3). That is a change of an existing integrator, not a one-pass
  algorithm. By the estimate it passes the rule below, so it deserves its own small package **only if** `-implex` models are to be pushed under displacement control.
- **Before the settings go into the model,** they have to be confirmed on the present `ladruno`: these runs use a build from before #1570, which changes `-drillingNL`. One job is prepared.

**Rule of the program:** go on only if the share is at least 10 % and the projected gain of the whole run is at least 1.10x.
The owner decides go or stop at the end.

Every figure is marked **[M]** measured, **[E]** estimated from measurements, or **[C]** read from the code.

**Build.** Every run of this note uses `685818f8d` (`ladruno` with #1538), so that all numbers compare. #1570, merged later as `0997e3845`, is not
in it: see the limits of section 2 for what that does to the building with linear drilling. It changes default shells after a refused step and with `betaK0`, and `-drillingNL`, so rows with `-drillingNL` can come out differently on
the present `ladruno`. No run of this note has a refused step or `betaK0`.

## 1. Convergence tests at equal error

**A residual test removes the extra iteration, and no new code is needed for that.** On the L wall `Newton` then takes 27 % less time per
step at 1 and at 16 threads. Against the deck as it is, with its cheaper `KrylovNewton` iterations, the gain is 1.11x and 1.22x, with a smaller error.

Walls of the profiling deck `d6a`, 400 (S) and 3,360 (L) shells, 17 steps of 0.25 mm under `DisplacementControl`, with
`-implexClock step` and `-nativePlaneStress`, build `685818f8d`, 1 thread, MKL in its reproducible mode. The error is the largest
displacement difference from a run of the same model converged to 1e-4 N, over the largest movement in that step, at the worst
step. A preload changed by 1e-10 moves these walls by 7e-11 with linear drilling, so anything above that is a real difference.

L wall, `-noeas`, linear drilling, the deck's `Hysteretic` bars **[M]**:

| Algorithm | Test | Tolerance | Iterations, 17 steps | Most in a step | Error |
|---|---|---:|---:|---:|---:|
| `KrylovNewton`, as in the deck | `NormDispIncr` | 1e-5 mm | 52 | 8 | 5.0e-5 |
| `Newton` | `NormDispIncr` | 1e-2 mm | 34 | 3 | 1.8e-4 |
| | | 1e-3 mm | 39 | 4 | 4e-15 |
| `Newton` | `NormUnbalance` | 1e4 N | 17 | 1 | 1.8e-3 |
| | | 1e3 N | 21 | 2 | 4.5e-4 |
| | | **1e2 N** | **24** | 3 | 0 |
| `Newton` | `RelativeNormUnbalance` | 1e-3 | 23 | 2 | 1.8e-4 |
| | | 1e-4 | 25 | 3 | 5e-15 |
| | | 1e-6 | stops at step 2 | | |
| `Newton` | `EnergyIncr` | 1e1 N mm | 21 | 2 | 4.5e-4 |
| | | 1e-1 N mm | 24 | 3 | 0 |
| `Linear` | none | | 17 | 1 | 1.8e-3 |
| `KrylovNewton`, as in the deck | `NormUnbalance` | 1e2 N | 31 | 5 | 1.5e-5 |

An error of 0 means the same iterates as the reference, so the same digits.

- **Why.** The displacement test looks at the last correction, so it needs one more solve to see that nothing is left. The residual
  is already at round-off (1e-7 to 1e-5 N) after the solve that found the answer. On the S wall that is 1 iteration at every step
  against 2, with the same answer to 1e-14.
- **What is left on the L wall is the bars.** With elastic bars, or with `ASDSteel1D -implex -implexClock step`, it takes 1 iteration at all
  17 steps. With the same steel and no `-implex` it takes 40 at 1 N, up to 7 in a step.
- **`Linear` is one pass without a check.** It is exact where everything is linear within the step, and is off by 1.8e-3 on the L wall, where some
  bars yield. Nothing reports that.
- **A relative residual test can fail for a good reason.** It divides by the residual that the predictor of `DisplacementControl` leaves. Before
  cracking that is already round-off and cannot fall by 1e-6 again, so the run stops at step 2. Use an absolute tolerance.
- **`KrylovNewton` with factor reuse** takes more iterations than `Newton` with either test, but cheaper ones: with the displacement test it is the
  faster of the two (see the times below). With a residual test it takes 31 iterations; that was not timed.

**Default shells and `-drillingNL`** **[M]**, `Newton`, iterations with `NormDispIncr` 1e-3 mm and `NormUnbalance` 1e2 N:

| Shells | S | L | Model against itself, preload x (1 + 1e-10) |
|---|---|---|---|
| `-noeas`, linear drilling | 32 -> 17 | 39 -> 24 | 7e-11 |
| default (enhanced strains), linear drilling | 35 -> 20 | 36 -> 22 | 7e-11 |
| `-noeas -drillingNL` | 32 -> 17 | 38 -> 23 | 1.0e-3 (S), 1.4e-3 (L) |
| default, `-drillingNL` | 37 -> 22 | 36 -> 22 | 1.4e-3 (S), 8.8e-4 (L) |

With default shells "converged" does not mean "equal": on S, `Newton` and `KrylovNewton` both pass a tight residual test and are 3.6e-3
apart, against less than 1e-14 with `-noeas`. That is #1573, not the test, and `Newton` is the one that is off (section 4). The reference of the default
shells above is itself a `Newton` run, so their rows compare iterations only, and say nothing about the error against the true solution.

### `LoadControl` needs one iteration more than it should

Same wall, linear drilling, 17 load steps up to 1,020 kN, `NormUnbalance` 1 N **[M]**:

| Integrator | S, `-noeas` | L, `-noeas` | S, default | L, default |
|---|---:|---:|---:|---:|
| `LoadControl` | 26 | 27 | 25 | 27 |
| `Newmark`, no mass and no damping: the same static problem | 17 | 17 | 17 | 17 |

`LoadControl::newStep` applies the load and does not update the elements. The material builds its new secant in the first
`setTrialStrain` after a commit, so the first solve of the step still uses the tangent of the step before **[C]**. Once the wall cracks, that costs a
second iteration in every step. `Newmark::newStep` updates the elements first, and `DisplacementControl` does so with its predictor.
With `Linear` under `LoadControl` the old tangent is all there is, and the error is 5.6e-2 on L.

### What each choice runs per step

Read from the code **[C]**, `n` iterations of `Newton`:

| | tangents and factorizations | solves | element updates | residuals |
|---|---|---|---|---|
| `DisplacementControl` | 1 + n | 1 + 2n | 1 + n | 1 + n |
| `LoadControl` | n | n | n | 1 + n |
| `Newmark` | n | n | 1 + n | 1 + n |
| `DisplacementControl` + `Linear` | 2 | 3 | 2 | 1 |
| one pass, displacement control | 1 | 2 | 1 | 1, and 1 to check |
| one pass, load control or transient | 1 | 1 | 1 | 1, and 1 to check |

So after a residual test (n = 1), new code can still remove one tangent, one factorization, one solve and one update under
`DisplacementControl`, one update under `Newmark`, and the second iteration under `LoadControl`. Section 3 puts times on these.

### A limit of any one-solve step: `modalDamping`

One solve is exact only if the tangent holds everything the force depends on. Modal damping often is not in it. The damping force is then taken at the
predicted velocity, which has the wrong sign, and **the motion grows instead of decaying while every step returns 0** (#1534: 5 % asked,
-5.0 % obtained with `Linear` and +5.0 % with `Newton`).

- **`Newmark`:** wrong with every solver that has no `addColA` **[C]**. `Pardiso`, used by all the models of this note, is one of them; only the band, profile and full solvers have
  it. The warning printed there says that results are unaffected, which is true only for an algorithm that iterates.
- **`HHT`, `GeneralizedAlpha`, `TRBDF2`:** wrong with every solver.
- **Rayleigh damping** is in the tangent and is not affected.

So `Linear`, and any one-pass algorithm that does not check the residual, must not be used with `modalDamping` there. `Newton` with a residual test
is right: it takes the further iteration that the missing term needs. The models of this note have no modal damping; the ramp of the building has Rayleigh damping.

### Times

One exclusive node (16 cores), one run at a time, median of 3 runs in alternating order, steps 2 to 17, profiler off **[M]**. The spread of the 3 runs is
at most 2.3 %, except `RelativeNormUnbalance` at 16 threads: 17 %, because its iteration count changes between runs. ms per step:

| Wall and bars | Control | Algorithm, test | Iterations per step | 1 thread | 16 threads |
|---|---|---|---:|---:|---:|
| L, `Hysteretic` | displacement | `KrylovNewton`, `NormDispIncr` 1e-5 (the deck) | 3.1 to 3.2 | 496 | 125 |
| | | `Newton`, `NormDispIncr` 1e-3 | 2.4 | 614 | 141 |
| | | `Newton`, `RelativeNormUnbalance` 1e-4 | 1.5 to 1.9 | 458 | 108 |
| | | `Newton`, `EnergyIncr` 1e-1 | 1.4 | 446 | 102 |
| | | **`Newton`, `NormUnbalance` 1e2** | 1.4 | **448** | **103** |
| | | `Linear` (error 1.8e-3) | 1 | 350 | 80 |
| L, `ASDSteel1D -implex` | displacement | `Newton`, `NormUnbalance` 1e2 | 1 | 436 | 98 |
| | | `Linear` | 1 | 413 | 92 |
| | load | `LoadControl`, `Newton`, `NormUnbalance` 1e2 | 1.6 | 377 | 87 |
| | | **`Newmark` without mass, `Newton`, `NormUnbalance` 1e2** | 1 | **298** | **70** |
| | | `Newmark` without mass, `Linear` | 1 | 272 | 64 |
| | | `LoadControl`, `Linear`: the least work a step can have (wrong result) | 1 | 232 | 56 |
| S, `Hysteretic` | displacement | the deck | 1.9 | 31.0 | 10.2 |
| | | `Newton`, `NormDispIncr` 1e-3 | 1.9 | 39.7 | 12.8 |
| | | `Newton`, `NormUnbalance` 1e2 | 1 | 27.5 | 8.8 |
| S, default shells | displacement | the deck | 2.3 | 44.7 | 11.8 |
| | | `Newton`, `NormDispIncr` 1e-3 | 2.1 | 54.6 | 14.4 |
| | | `Newton`, `NormUnbalance` 1e2 | 1.2 | 39.0 | 10.3 |

- **The same static load push is 1.26x faster at 1 thread and 1.23x at 16 when `Newmark` without mass drives it** instead of `LoadControl`. Both exist today.
- **Work that is left for new code.** `LoadControl` with `Linear` runs one residual, one tangent, one factorization, one solve and one update. Its result is wrong,
  but its time is the floor of any one-pass algorithm. Under displacement control the best run of today is well above it; section 3 takes that up.

## 2. What makes the wall building iterate

**The concrete is not the cause.** With `-implex` in the concrete, in the bars and in the hinges, one solve per step gives the converged answer in all 24 steps.
As modelled, three things add solves: the energy test, `LoadControl`, and the `Hysteretic` hinges when they change branch.

**Setting for the model as it is:** `test NormUnbalance 1e3`, and for a static push `Newmark` without mass in place of `LoadControl`. It gives the converged displacements with 40 solves instead of 61 in
the ramp and 45 instead of 82 in the static push. The times follow in section 3.

**Every roof value and every error with linear drilling below comes from a build with #1498** (see the limits), and is marked for repetition. Production uses `-noeas -drillingNL`, which that fault does not reach.

Model: 21,234 shells, 7,008 `LadrunoIMKBeam`, 24 steps to a roof displacement of about 1 m, 1 thread, reproducible MKL **[M]**. "Ramp" is a transient push, "static" is
`LoadControl`, "static by `Newmark`" is the same static push driven by `Newmark` without mass. One step is 1/100 of the load, 4 times the step of the production run (400).
Errors are the largest over the steps of the largest difference of **all nodes**, divided by the largest movement in that step, against `NormUnbalance` 100. Two such references with a preload
changed by 1e-10 differ by 3e-9 (ramp) and 3e-10 (static). The residual norm mixes N and N mm (as in section 1), and the energy is in N mm.

### Causes, one change at a time

Iterations in 24 steps with `NormUnbalance` 100:

| Change to the model | Ramp | Static | Static by `Newmark` |
|---|---:|---:|---:|
| none (bars `-implex`, hinges `Hysteretic`, linear drilling) | 40 | **60** | 45 |
| `-drillingNL` in the core, as in production | 38 | 68 | |
| **hinges `-implex`** | **24** | 48 | **24** |
| hinges elastic | 24 | | |
| hinges `-implex` and `-drillingNL` | 24 | | |
| bars elastic | 39 | | |
| **bars implicit** (`ASDSteel1D` without `-implex`) | **219** (up to 33 per step) | | |
| `-noeas` also outside the core | 40 | | |
| enhanced strains in the core | 41 | | |

- **The hinges add 16 solves in the ramp, all from step 13 on** (about 200 mm). When some of them change branch, the residual after one solve jumps from below 10 to above 1e7.
- **`LoadControl` adds one solve to 15 of the 24 steps**, to all of the first 11, for the reason given in section 1: the first solve uses the tangent of the old law. Once hinges change branch, their extra solves partly cover it. With `-implex` hinges it is 2 against 1 in every step. The push by `Newmark`
  gives the same displacements to 7e-9.
- **Implicit bars would multiply the solves by five.** The model already uses `-implex` bars.
- **Enhanced strains add one solve in the ramp. `-drillingNL` takes 2 fewer in the ramp and 8 more in the static push**, but it is compared here with the faulty linear drilling: see the limits below.

### Tests and tolerances at equal error

| Test, tolerance | Ramp: iterations | Error | Static: iterations | Error |
|---|---:|---:|---:|---:|
| `EnergyIncr` 1e-9 (the model) | 61 | 4e-9 | 82 | 1.3e-10 |
| `EnergyIncr` 1e-3 | 49 | 4e-9 | 60 | 0 |
| `EnergyIncr` 1 | 40 | 0 | 59 | **8.1e-7** |
| `NormUnbalance` 100 | 40 | reference | 60 | reference |
| `NormUnbalance` 1e4 | 40 | 0 | 60 | 0 |
| `algorithm Linear` | 24 | 3.0e-3 | 24 | 8.0e-2 (by `Newmark`: 1.1e-2) |

- **The model's test always asks for one more solve.** One good solve leaves 4e-5 to 3e-1 N mm, which is round-off for this model but far above 1e-9.
- **`NormUnbalance` has a wide gap to work in.** In all runs with `-implex` bars, the accepted residuals are 17 or less, and the smallest rejected one is 1e5. Every tolerance between them gives the same run, bit for bit.
  1e3 is in the middle. With implicit bars there is no such gap.
- **`EnergyIncr` 1 is good too, but nearer to its edge:** in one static step it accepts a solve early, hence the 8.1e-7.
- **The value belongs to this model**, its units and its step. Another model needs its own look at the norms.

### What one solve per step costs in accuracy

`algorithm Linear` against the converged run, all nodes:

| Push | Worst of 24 steps | Last step |
|---|---:|---:|
| ramp | 3.0e-3 | 3.0e-3 |
| static by `Newmark` | 1.1e-2 | 1.7e-3 |
| static, `LoadControl` | 8.0e-2 | 1.9e-2 |
| ramp, hinges `-implex` | **2.7e-9** | 3e-10 |
| static by `Newmark`, hinges `-implex` | **4.8e-9** | 3e-10 |

- **The first two rows show the size of the error a one-pass algorithm would have** in the model as it is: it cannot follow a hinge that changes branch inside the step.
- **`-implex` hinges are not free.** They change the roof displacement at the last step by 16 % in the ramp (809 against 960 mm) and by 24 % in the static push (all four values from the build with #1498, linear drilling, not repeated yet). The error of the extrapolation falls with the
  step, and production uses a step 4 times smaller. How much is left there was not measured.

**Limits of this section.**

- **Do not quote the roof displacements of the runs with linear drilling.** The build of these runs still has #1498: with `-noeas` a shell forms part of its drilling term with the Jacobian of the shell that ran
  before it on the same thread **[C]**. At 1 thread that neighbour is always the same, so the runs converge and compare with each other, but they answer a slightly wrong building: 1.625 mm of
  roof displacement in the first step of the ramp, against 1.739 with `0997e3845`, which has #1570 **[M]**. With several threads the building does not even pass its gravity with linear
  drilling: it failed in every run at 4 and at 16 threads. With `0997e3845` the same case converges at 4 threads **[M]**. The main runs have to be repeated with that build.
- **`-drillingNL`, the option of production, is not reached by #1498 [M]:** the ramp at 1 and at 16 threads agrees to 6e-9 in all 24 steps, and T1 is 1.983 s, as in the fixed build (1.984 s); with linear drilling the old
  build gives 1.926 s. #1570 has changed `-drillingNL` for other reasons, so its values can still move.
- How much `-drillingNL` changes the answer cannot be read from these runs: 1,288 mm against 960 at the last step of the ramp compares it with the faulty linear drilling. In the first step the fixed linear drilling is
  within 0.5 % of it (1.739 against 1.746 mm).
- Enhanced strains in the core give 1,297 mm. #1498 does not reach a core with them, but #1573 does.
- In the static push, the residual after the first solve of step 1 is 3e9 with linear drilling and 8e5 with `-drillingNL`. I do not know why. Both need the second solve.

## 3. What one pass would save

The comparison is with the best that exists today: `Newton` with `NormUnbalance`, and `Newmark` without mass in place of `LoadControl`.

**The building.** One exclusive node (16 cores), one run at a time, steps from the second on, profiler off **[M]**. At 16 threads: median of 3 runs (production push: 2), spread 1.4 % or less. At 1 thread: one run.

| Push | Threads | Setting | Solves | ms per step | Whole run, s |
|---|---:|---|---:|---:|---:|
| production: ramp, `-drillingNL`, 96 steps of 1/400 | 16 | as it is | 198 to 200 | 918 | 122 |
| | | `NormUnbalance` 1e3 | 144 | **730** | **105** |
| ramp, `-drillingNL`, 24 steps of 1/100 | 16 | as it is | 59 to 60 | 1,072 | 57 |
| | | `NormUnbalance` 1e3 | 38 | 766 | 50 |
| | 1 | as it is | 60 | 4,255 | 164 |
| | | `NormUnbalance` 1e3 | 38 | 3,058 | 135 |
| ramp, linear drilling (build with #1498) | 1 | as it is | 59 | 4,249 | 166 |
| | | `NormUnbalance` 1e3 | 40 | 3,209 | 140 |
| | | `Linear` (error 3.0e-3) | 24 | 2,046 | 113 |
| static, linear drilling (build with #1498) | 1 | as it is | 82 | 4,734 | 177 |
| | | `Newmark` without mass, `NormUnbalance` 1e3 | 45 | 3,095 | 136 |
| | | `LoadControl`, `Linear`: the least work a step can have (wrong result) | 24 | 1,475 | 100 |

- **On the production push the new test changes no displacement by more than 7e-9**, against 5e-9 between two runs of the model as it is, in all 96 steps. Half of these steps still need a second solve, because hinges change branch.
  The gap for the tolerance is there too: no accepted residual above 13, no rejected one below 8e5.
- With linear drilling the building could not be timed at 16 threads: the build with #1498 does not pass its gravity there.

**Under load, or in a transient, new code would save almost nothing.** `algorithm Linear` driven by `Newmark` already is one pass per step: law, tangent, residual, one solve,
update. On the L wall with `-implex` bars it takes 272 ms per step against 298 at 1 thread, and 64 against 70 at 16: **1.10x and 1.09x [M]**. The difference is the residual that
checks the step. New code could not do better without leaving out work that the step needs.

**Under displacement control there is something to save.** `DisplacementControl::newStep` forms and factorizes a tangent for its predictor before any element has the law of the new step
**[C]**. That tangent is the old one, so `Newton` has to form and factorize again. If the step evaluated the law first, one tangent and one factorization would do. Share of
the step that this removes, from the profiles of the walls when `Newton` takes one iteration per step **[E]**:

| Wall (L with `-implex` bars) | ms per step | One tangent, one factorization, one solve | Gain | Also one update | Gain |
|---|---:|---:|---:|---:|---:|
| L, 1 thread | 445.9 | 31 % | 1.45x | 39 % | 1.65x |
| L, 16 threads | 102.0 | 26 % | 1.36x | 36 % | 1.56x |
| S, 1 thread | 28.4 | 34 % | 1.52x | 39 % | 1.65x |
| S, 16 threads | 9.4 | 35 % | 1.53x | 39 % | 1.64x |

The first gain assumes that evaluating the law costs a whole update. The second one assumes that it costs nothing, so it is the upper limit. At 16 threads the profile does not
separate the tangent of `newStep` from its update; there I used the time of the tangent of the iteration.

**The same estimate for the building,** from the profile of its static push at 1 thread: a step with one solve takes 1.90 s, and the superfluous tangent, factorization and solve 0.96 s. If the building were pushed under
displacement control, removing them would give 1.51x when one iteration is enough, and 1.31x with the 1.9 iterations per step that its hinges ask for **[E]**. It is not pushed that way today.

## 4. What one pass would need from the element (#1573)

**The enhanced strains do not need a second pass. They need the residual of the same state to survive until the update.** S wall, default shells, linear
drilling, 17 static load steps with `Newmark` without mass, difference from `ModifiedNewton` with `NormDispIncr` 1e-9 mm **[M]**:

| Algorithm, test | Order of the calls before an update | Iterations per step | Default shells | `-noeas` |
|---|---|---:|---:|---:|
| `Linear` | tangent, then residual | 1 | **1.4e-13** | 2.6e-13 |
| `KrylovNewton`, `NormDispIncr` 1e-9 | residual last, from the second iteration on | 2 to 10 | 1.4e-11 | |
| `Newton`, `NormUnbalance` 1e-2 N | residual, then tangent | 1 | **3.6e-3** | 2.6e-13 |
| `Newton`, `NormDispIncr` 1e-9 | residual, then tangent | 2 | **3.6e-3** | |

`Newton` does not improve with more iterations: every tangent call clears `Q_residual`, and the update that follows moves the enhanced strains without it.
The global residual cannot show it, because the element condenses the open internal residual into its forces **[C]**. With `Linear` the
residual call comes last and leaves both `Q_residual` and the condensation matrices of the same state, and one solve closes everything.

**What a one-pass step has to find in the element at its update:**

1. **The law of the new step, before the forces and the tangent.** At a commit the stress changes from the extrapolated to the implicit one, and the next step
   extrapolates again. So the internal residual at the start of a step is not zero, and the one left by the last force call of the old step
   belongs to another law. It must be formed again, at the committed strains, with the new law.
2. **`Q_residual`, `KQQ_inv` and `KQU` of that same state, together.** Of the two fixes discussed in #1573, forming `Q_residual` in the tangent call gives this in
   any order of the calls. Keeping the one of the last force call gives it only if that call was made at the same trial state and with the same law.
3. **No other call in between that clears it.** With `betaK0` the residual asks for the initial stiffness and `Q_residual` is lost, also after #1570 **[C]**, not measured
   here.
4. **A check that sees the internal residual**, if the algorithm checks at all. The global one does not.

**Which stress for the next step.** After a commit the concrete returns the implicit stress and still the old tangent, until its next trial strain **[C]**. If the step starts with an update
(`Newmark`), the tangent call already sees the new extrapolated stress, and `Q_residual` must come from that. If it does not (`LoadControl`), the global residual uses the
implicit stress, and `Q_residual` has to use the same one. Forming it in the tangent call is right in both cases. Because the law is affine within a step, one solve then closes the
internal equations, and the element does not need to iterate on them itself.

Elastic default shells, such as those outside the core of the building, are not affected: their law does not change between steps, so the internal residual
stays zero **[C]**.

**Displacement control closes in one solve too.** S wall, linear drilling, `DisplacementControl` with `Linear` against `ModifiedNewton` with `NormDispIncr` 1e-9, worst of 17 steps **[M]**:

| Bars | Default shells | `-noeas` |
|---|---:|---:|
| `Hysteretic` | **4.8e-3**, from step 11 on | 1.1e-14 |
| `ASDSteel1D -implex` | 6.2e-15 | 9.0e-15 |
| elastic | 6.1e-15 | 1.2e-14 |

So the error in the first row comes from bars that change branch inside a step, not from the enhanced strains.

No code should rely on the order of the calls in `Linear`: it works today by accident of that order, and #1573 will change it.
