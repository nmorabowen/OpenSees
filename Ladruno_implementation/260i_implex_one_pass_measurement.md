---
title: "WP-260i: one pass per step under IMPL-EX, the measurement"
project: Ladruno
type: measurement note (no code; nothing under SRC/ is changed)
status: "complete; the owner decided to stop on 2026-12-27"
program_issue: "#1156"
updated: 2026-12-28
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

## Decision and recommendation

**The owner decided on 2026-12-27: stop. No one-pass algorithm is written.**

**Why stop.** One pass per step under load already exists: `algorithm Linear`. New code could only save one more element update there, at most 1.15x to 1.17x per step and about 1.08x for the whole run of the building **[E]** (section 3), which is below the rule of the program. What is left besides is one superfluous
tangent and factorization per step in `DisplacementControl`, and the building is not pushed that way.

**One solve per step without a check is not safe with this building.** The error of `Linear` is 4.0e-3 in the ramp and 6.6e-2 in the static push, with steps of 1/100 of the load and linear drilling **[M]**. It comes from hinges that change branch inside a step, which no algorithm of this kind can follow. With steps of 1/400 it was not measured.

**What makes the building faster is a looser convergence test: 1.27x to 1.29x per step and 1.18x to 1.21x for the whole run.** This is measured with the unchanged script of the wall building, model of 2026-12-15, in X and in Y and with both kinds of Rayleigh damping:

| Ramp to 2 % drift, steps of 1/400, 16 threads, `0997e3845` **[M]** | Steps | Solves | ms per step | Gain per step | Whole run, s | Gain of the whole run | Largest difference |
|---|---:|---:|---:|---:|---:|---:|---:|
| X, `betaKc`: `EnergyIncr` 1e-9, the test of the model | 100 | 216 to 218 | 1,243 | | 166 | | 4.9e-8 |
| `NormUnbalance` 1e3 | 100 | 152 | 979 | **1.27x** | 140 | **1.18x** | 2.4e-7 |
| `EnergyIncr` 1 | 100 | 152 | 977 | 1.27x | 140 | 1.19x | 7.5e-8 |
| X, `betaK0`: `EnergyIncr` 1e-9 (one run) | 106 | 232 | 1,343 | | 184 | | |
| `NormUnbalance` 1e3 | 106 | 163 | 1,056 | **1.27x** | 155 | **1.19x** | 1.1e-7 |
| Y, `betaKc`: `EnergyIncr` 1e-9 | 105 | 237 to 238 | 1,278 | | 176 | | 3.2e-8 |
| `NormUnbalance` 1e3 | 105 | 166 | 1,002 | **1.28x** | 148 | **1.19x** | 5.7e-7 |
| `EnergyIncr` 1 | 105 | 166 | 1,001 | 1.28x | 148 | 1.19x | 5.9e-7 |
| Y, `betaK0`: `EnergyIncr` 1e-9 | 112 | 253 to 258 | 1,387 | | 198 | | 1.9e-8 |
| `NormUnbalance` 1e3 | 112 | 178 | 1,078 | **1.29x** | 163 | **1.21x** | 3.6e-8 |

ms per step is the mean over the steps from the second on, then the median of two runs, spread 1.7 % or less. The largest difference is that of any displacement of any node, over the largest movement in that step, against the first run with the test of the model. The values of 5.7e-7 and 5.9e-7 come from one of two equal runs each, in the
last step; the other run gives 5.0e-8. "Whole run" includes the model, the gravity and the modes, but not the recorder.

### Which test: `NormUnbalance` 1e3 or `EnergyIncr` 1

**They cost the same. I recommend `NormUnbalance` 1e3, because `EnergyIncr` 1 has no room in Y.** There a solve that had to be rejected left 1.01, against the limit of 1 **[M]**:

| | `EnergyIncr` 1 | `NormUnbalance` 1e3 |
|---|---:|---:|
| Model of 2026-12-15, steps of 1/400: largest accepted, smallest rejected | 1.4e-2 and **1.01** | 151 and 4.3e5 |
| Variant with `-nativePlaneStress` and `betaKc`, +X, steps of 1/400 | 9.9e-3 and 4.5 | 13 and 8.5e5 |
| The same variant, steps of 1/100 | **0.5 and 1.4** | 24 and 4.1e4 |
| largest error there | **3.6e-5** (static) | 0 |

- **Where these values hold:** the wall building, model of 2026-12-15, in N and mm (the norm mixes N and N mm, the energy is in N mm), `-implex` bars, pushes in +X and +Y, steps of 1/100 to 1/400.
- **Read the tolerance again with `testNorms` for any other model.** This is needed for a newer model of the building with fiber columns: their bars are not IMPL-EX, so a step can need more solves, and the gap can be smaller or closed.

### The damping changes the answer more than the test

The base shear at the same roof drift depends on where the Rayleigh coefficient goes. Base shear over weight, and largest storey drift, at 2 % roof drift **[M]**:

| | Static | `betaKc` | `betaK0` | `betaK0`, run of 2026-12-15 on an older build |
|---|---:|---:|---:|---:|
| X, V/W | 0.1238 | 0.1248 | 0.1449 | 0.1363 |
| Y, V/W | 0.1242 | 0.1247 | 0.1483 | 0.1375 |
| X, storey drift | 2.76 % | 2.76 % | 2.83 % | 2.76 % |
| Y, storey drift | 2.61 % | 2.62 % | 2.66 % | 2.62 % |

- **`betaKc` stays within 1 % of the static push, and `betaK0` is 17 % above it in X and 19 % in Y.** V is the sum of the base reactions without damping forces, as the script writes it. The damping forces in these reactions are 15 to 22 kN at the last step, against 8,000 to 9,500 kN. What the damping does higher up in the building was not measured.
- **The older build gives less with `betaK0`,** because it formed `betaK0` from the current stiffness (#1331, fixed by #1570). In the runs of WP-1499 that fix alone moves the roof after 96 steps in X from 1,255 to 1,155 mm.
- **The static push is a load-controlled one** with the load pattern and the load steps of the ramp (1/400). The static driver of the model, `DisplacementControl`, does not converge in its first step, because the materials are without `-implexClock step` ([[260r_asd_implex_clock]]). With that option it takes 2 iterations per step (6 steps in Y).
  With steps of 1/200 the static push in X gives 0.1256, so the size of the step matters as much as the difference to `betaKc`.

### What else follows

**`Newmark` without mass in place of `LoadControl` is withdrawn as a setting for the building.** With the same test it gives the static push in 44 solves instead of 62, up to 2.9 % drift. In the last step, from 2.9 % to 4.0 % drift, `Newton`
does not converge with it, and with `LoadControl` it does (section 2).

**On the walls** the looser test gives 1.11x at 1 thread and 1.22x at 16 under displacement control, and new code 1.45x and 1.36x per step where one iteration is enough **[E]** (sections 1 and 3).

**What is left, only if it is needed one day:** `DisplacementControl` forms and factorizes one tangent per step for nothing under `-implex` (section 3). That is a change of an existing integrator, not a one-pass algorithm. It is worth its own small
package if `-implex` models are to be pushed under displacement control.

**Rule of the program:** go on only if the share is at least 10 % and the projected gain of the whole run is at least 1.10x.

Every figure is marked **[M]** measured, **[E]** estimated from measurements, or **[C]** read from the code.

**Models and builds.** The tables above are for the script of the wall building, model of 2026-12-15, with one change only where a row says so: the test, or the damping. Sections 2 and 3 use a variant of it: `betaKc`, `-nativePlaneStress` in the concrete, a push in +X, and 96 steps where the steps are 1/400 (1.78 % drift). A step of the variant
is about a quarter shorter, 924 ms against 1,243, and the gains are the same: 1.27x and 1.17x.

The walls (sections 1 and 4) ran on `685818f8d` (`ladruno` with #1538). The building ran on `0997e3845`, which has #1570. The few values that were not repeated there carry a dagger (†) and come from
`685818f8d`. That build has #1498, which gives the building with linear drilling a wrong answer (section 2). The walls are not reached by it, because their meshes are uniform **[C]**. In the wall rows with `-drillingNL`, the scatter of 1e-3 of a model against itself was #1415; #1570 fixes it, and it is 3e-11 today
([[260s_asd_plane_stress_kernel]], "On a wall"). No run of this note has a refused step except the static push by `Newmark`, the static driver named above, and the walls with `RelativeNormUnbalance` 1e-6.

## 1. Convergence tests at equal error

**A residual test removes the extra iteration, and no new code is needed for that.** On the L wall `Newton` then takes 27 % less time per
step at 1 and at 16 threads. Against the deck as it was, with its cheaper `KrylovNewton` iterations, the gain is 1.11x and 1.22x, with a smaller error.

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

One exclusive node (16 cores), one run at a time, profiler off **[M]**: mean over the steps 2 to 17 of a run, then the median of 3 runs in alternating order. The spread of the 3 runs is
at most 2.3 %, except `RelativeNormUnbalance` at 16 threads: 17 %, because its iteration count changes between runs. ms per step:

| Wall and bars | Control | Algorithm, test | Iterations per step | 1 thread | 16 threads |
|---|---|---|---:|---:|---:|
| L, `Hysteretic` | displacement | `KrylovNewton`, `NormDispIncr` 1e-5 (the deck) | 3.1 to 3.2 | 496 | 125 |
| | | `Newton`, `NormDispIncr` 1e-3 | 2.4 | 613 | 141 |
| | | `Newton`, `RelativeNormUnbalance` 1e-4 | 1.4 to 1.9 | 458 | 108 |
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

**The concrete is not the cause.** With `-implex` in the concrete, in the bars and in the hinges, one solve per step gives the converged answer in all steps, also in the 96 steps of 1/400.
As modelled, three things add solves: the energy test, `LoadControl`, and the `Hysteretic` hinges when they change branch.

Model: 21,234 shells, 7,008 `LadrunoIMKBeam`, build `0997e3845`, 1 thread, reproducible MKL **[M]**; † marks build `685818f8d`. "Ramp" is a transient push with Rayleigh damping on `betaKc`, "static" is `LoadControl`, "static by `Newmark`" is the same static push driven by `Newmark` without mass.
24 steps, each 1/100 of the load, 4 times the step of the model of 2026-12-15 (1/400). The concrete has `-nativePlaneStress`. They end at 1.28 m of roof displacement in the ramp and 3.11 m in the static push.
Errors are the largest over the steps of the largest difference of **all nodes**, divided by the largest movement in that step, against `NormUnbalance` 100. Two such ramps with a push load
changed by 1e-10 differ by 5e-7. Two static pushes differ by 1e-9 (the wrapper runs of the table in [[260s_asd_plane_stress_kernel]], with `EnergyIncr` 1e-9). The residual norm mixes N and N mm (as in section 1), and the energy is in N mm.

### Causes, one change at a time

Iterations in 24 steps with `NormUnbalance` 100:

| Change to the model | Ramp | Static | Static by `Newmark` |
|---|---:|---:|---:|
| none (bars `-implex`, hinges `Hysteretic`, linear drilling) | 42 | **66** | 44 in 23 steps, then no convergence |
| `-drillingNL` in the core, as in the model of 2026-12-15 | 38 | 66 | |
| **hinges `-implex`** | **24** | 48 | **24** † |
| hinges `-implex` and `-drillingNL` | 24 | | |
| *Not repeated, to be compared with this row:* none † | 40 | 60 | 45 |
| hinges elastic † | 24 | | |
| bars elastic † | 39 | | |
| **bars implicit** (`ASDSteel1D` without `-implex`) † | **219** (up to 33 per step) | | |
| `-noeas` also outside the core † | 40 | | |
| enhanced strains in the core † | 41 | | |

- **The hinges add 18 solves in the ramp, all from step 12 on** (230 mm; 220 mm with steps of 1/400). When some of them change branch, the residual after one solve jumps from below 15 to 8e5 or more.
- **`LoadControl` adds one solve to 18 of the first 23 steps**, to all of the first 13, for the reason given in section 1: the first solve uses the tangent of the old law. Once more hinges change branch, their extra solves partly cover it. With `-implex` hinges it is 2 against 1 in every step.
- **Implicit bars would multiply the solves by five.** The model already uses `-implex` bars.
- **`-drillingNL` changes little:** 4 solves fewer in the ramp, none in the static push, and 0.4 % and 0.9 % more roof displacement at the last step.

### Tests and tolerances at equal error

| Test, tolerance | Ramp: iterations | Error | Static: iterations | Error |
|---|---:|---:|---:|---:|
| `EnergyIncr` 1e-9 (the model) | 60 | 5.0e-7 | 88 | 1.4e-10 |
| `EnergyIncr` 1 | 41 | 2.7e-7 | 65 | **3.6e-5** |
| `NormUnbalance` 100 | 42 | reference | 66 | reference |
| `NormUnbalance` 1e3 | 42 | 0 | 66 | 0 |
| `algorithm Linear` | 24 | 4.0e-3 | 24 | 3.5e-1 (by `Newmark`: 6.6e-2) |

An error of 0 means the same iterates, so the same digits. In the ramp, 5e-7 is what the model differs from itself.

- **The model's test always asks for one more solve.** One good solve leaves 1e-4 to 1e-1 N mm in the ramp, which is round-off for this model but far above 1e-9.
- **`NormUnbalance` has a wide gap to work in.** In all runs with `-implex` bars, the accepted residuals are 24 or less, and the smallest rejected one is 4.1e4. Every tolerance between them gives the same run.
  With implicit bars there is no such gap †.
- **`EnergyIncr` 1 is near its edge** with these steps: in one static step it accepts a solve with 0.5 N mm that needed another one, hence the 3.6e-5.
- **The value belongs to this model**, its units and its step. Another model needs its own look at the norms.

### The static push by `Newmark` stops where `LoadControl` goes on

In steps 1 to 23 the two give the same displacements to 8e-9, and to 3e-11 in step 23. In step 24 the building moves 0.88 m for one more step of load (from 0.23 to 0.24 of the reference load, 4 % more). There `Newton` with `Newmark` stays between 7e8 and 6e10 for 50 iterations, in all
four runs, at 1 and at 16 threads. With `LoadControl` it converges in 4. The equations are the same; only the first solve differs, because `LoadControl` makes it with the tangent of the old law **[C]**. So this is a matter of where `Newton` starts, in a building with almost no
stiffness left, and one step does not show which of the two is more robust in general. In the build with #1498 the same push ended at 1.20 m and did not reach this point, which is why it was not seen before.

### What one solve per step costs in accuracy

`algorithm Linear` against the converged run, all nodes, steps of 1/100, linear drilling:

| Push | Worst of 24 steps | Last step |
|---|---:|---:|
| ramp | 4.0e-3 | 3.8e-3 |
| static by `Newmark` (against `LoadControl` with `Newton`) | 6.6e-2 | 6.6e-2 |
| static, `LoadControl` | 3.5e-1 | 3.5e-1 |
| ramp, hinges `-implex` † | **2.7e-9** | 3e-10 |
| static by `Newmark`, hinges `-implex` † | **4.8e-9** | 3e-10 |

- **The first two rows show the size of the error a one-pass algorithm would have** with the hinges as modelled and these steps: it cannot follow a hinge that changes branch inside the step. Nothing reports it.
- **`-implex` hinges are not a way around it.** They hold one solve per step, but they are too stiff at every step size tried. Roof displacement at the last step:

| Push | Step | Hinges as modelled, mm | Hinges `-implex`, mm | |
|---|---|---:|---:|---:|
| **ramp, `-drillingNL`** | 1/400 | 1,389 | 1,227 | **-12 %** |
| the same ramp to the same load | 1/100 | 1,288 | 1,007 | -22 % |
| ramp, linear drilling | 1/100 | 1,283 | 1,003 | -22 % |
| static, linear drilling | 1/100 | 3,110 | 1,265 | -59 % |

  A step 4 times smaller only halves the error of the hinges.
- **The step matters more than the test.** With the test of the model the same ramp ends 7 % lower with 4 times larger steps (1,288 against 1,389 mm). The tests above change the ramp by 5e-7 or less. I have not separated what part of the 7 % comes from `-implex`.

### What #1498 did to these runs

In `685818f8d` a shell with `-noeas` and linear drilling formed part of its drilling term with the Jacobian of the shell that ran before it on the same thread **[C]**. At 1 thread that neighbour is always the same, so
the runs converged and repeated themselves, but for a wrong building. With several threads it did not even pass its gravity. On `0997e3845` it does, at 16 threads **[M]**:

| Roof displacement at the last step, linear drilling, mm | `685818f8d` | `0997e3845` |
|---|---:|---:|
| ramp | 960 | 1,283 |
| static | 1,203 | 3,110 |
| ramp, hinges `-implex` | 809 | 1,003 |
| static, hinges `-implex` | 910 | 1,265 |
| first period, s | 1.926 | 1.984 |

`-drillingNL`, which the model of 2026-12-15 uses, was not reached, and with the damping of these runs (`betaKc`) it shows how much the other fixes of #1570 move this building: hardly at all. With `betaK0` they do move it, by #1331 (see the first section). Old over new roof displacement with `-drillingNL` and `betaKc` **[M]**:

| Push | Range over the steps | Last step |
|---|---:|---:|
| static, 24 steps | 0.9991 to 1.0002 | 0.9996 |
| ramp, 24 steps | 0.9998 to 1.0013 | 0.9998 |
| ramp, 96 steps of 1/400 | 0.9998 to 1.0075 (steps 3 and 4, below 2 mm) | 0.9998 |
| *for comparison, linear drilling:* static | 0.93 falling to 0.39 | 0.39 |
| ramp | 0.93 falling to 0.75 | 0.75 |

So the difference with linear drilling, and its growth along the push, is that of #1498. All nodes, not only the roof, agree to 8e-4 of the largest movement from step 13 on.

**In the first steps single nodes of the floors differ by up to 1.1 mm, vertically.** It starts in gravity: node 8897, on a floor beam at level 35.64 m, goes down 31.84 mm in the old build and 31.15 in the new one, the largest difference of all nodes. Three elements meet there, all `LadrunoIMKBeam` (33321, 36815,
36816), and no shell. The 523 nodes that differ by more than 0.1 mm have no shell either; the nodes of the core differ by 0.06 mm at most **[M]**.

- **It comes from the end of a beam on a core wall.** Beam 33321 runs in the plane of the wall and ends on it at node 10320. That end goes down by the same 4.861 mm in both builds, but turns 4.85 mrad in the old one and 4.60 in the new one, about the normal of the wall. The wall holds that rotation only through its drilling
  stiffness. Over the 3.5 m to node 8897 the 0.25 mrad are 0.9 mm, the size of the difference **[M]**.
- **Likely cause: #1415.** `-drillingNL` reduces the drilling stiffness by a damage, and #1570 changed that damage in two ways **[C]**. It no longer reads it from round-off (#1415), which makes the wall stiffer, and it compares with the true initial stiffness (#1331), which makes it softer. The new build is the stiffer one here, so the first should be the larger part.
  The two were not separated by a run.
- **It is not the hinges or the threads:** the difference is the same with `Hysteretic` and with `-implex` hinges, and at 1 and at 16 threads **[M]**.

**Not measured here:** enhanced strains in the core give 1,297 mm in the ramp †; #1573 is still open for them. **Later:** WP-1573 (#1613) lets each shell balance its enhanced strains in every update; it also found that an elastic default shell pushed by `sp` has wrong stresses in its first step, which this note calls not affected.

## 3. What one pass would save

The comparison is with what exists today: `Newton` with `NormUnbalance`, and `algorithm Linear`. For a static push it is `LoadControl`, or `Newmark` without mass as far as that converges.

**The building.** One exclusive node (16 cores), one run at a time, profiler off, build `0997e3845` **[M]**: mean over the steps of a run from the second on, then the median of 2 runs in reversed order, spread 1.1 % or less. The ramps have `betaKc` and `-nativePlaneStress`; the script of the model itself is in the first section. The rows with † are from `685818f8d`
(16 threads: median of 3 runs, 1 thread: one run).

| Push | Threads | Setting | Solves | ms per step | Whole run, s |
|---|---:|---|---:|---:|---:|
| **ramp, `-drillingNL`, 96 steps of 1/400** | 16 | test of the model | 198 to 200 | 924 | 123 |
| | | `NormUnbalance` 1e3 | 144 | **729** | **105** |
| | | `EnergyIncr` 1 | 144 | 727 | 104 |
| | | `NormUnbalance` 1e3, hinges `-implex` (12 % less roof displacement), one run | 96 | 559 | 89 |
| ramp, linear drilling, 24 steps of 1/100 | 16 | test of the model | 60 to 61 | 1,076 | 58 |
| | | `NormUnbalance` 1e3 | 42 | 819 | 51 |
| | | `Linear` (error 4.0e-3) | 24 | 495 | 44 |
| ramp, `-drillingNL`, 24 steps of 1/100 † | 16 | test of the model | 59 to 60 | 1,072 | 57 |
| | | `NormUnbalance` 1e3 | 38 | 765 | 49 |
| | 1 | test of the model | 60 | 4,255 | 164 |
| | | `NormUnbalance` 1e3 | 38 | 3,058 | 134 |
| static, linear drilling, steps 2 to 23 of 1/100 | 16 | test of the model, `LoadControl` | 83 | 1,286 | |
| | | `Newmark` without mass, `NormUnbalance` 1e3; stops at step 24. With the same test `LoadControl` takes 62 solves (not timed) | 44 | 843 | |
| | | `Newmark` without mass, `Linear` (error 6.6e-2) | 23 | 468 | |

- **In the 96 steps of 1/400 neither test changes any displacement by more than 8e-9**, against 5e-9 between two runs with the test of the model. Half of these steps still need a second solve, because hinges change branch:
  a step takes 557 ms with one solve and 898 with two. So the gain is in the mean over the steps; the median step hardly changes (899 and 893 to 896 ms).
- `0997e3845` gives the times of the older build on this push: 924 and 729 ms against 917 and 730.

**Under load, or in a transient, new code could save one element update at most, and that is not enough.** `algorithm Linear` driven by `Newmark` already is one pass per step: law, tangent, residual, one solve, update.

- **Leaving out the check** is what `Linear` does today. On the L wall with `-implex` bars it takes 272 ms per step against 298 at 1 thread, and 64 against 70 at 16: 1.10x and 1.09x **[M]**. In the steps of the building where `Newton` needs one solve it takes 494 ms against 553 in the ramp and 467 against 522 in the static push
  by `Newmark`, 16 threads: 1.12x **[M]**.
- **The update at the start of the step** is there only to give the materials the law of the new step. That law follows from the committed state, so new code could refresh it for less than a full update. If it cost nothing, the L wall would go from 272 to 232 ms at 1 thread and from 64 to 56 at 16, which are the times of `LoadControl` with
  `Linear`: 1.17x and 1.15x. In the ramp of the building this update takes 66 of about 495 ms: 1.15x per step, and about 1.08x for the whole run of 96 steps **[E]**. The rule asks for 1.10x.

**If every step of the ramp with 1/400 took one solve,** it would take about 500 ms per step without a check, 1.46x and 1.27x for the whole run against `NormUnbalance` 1e3 **[E]**. `algorithm Linear` gives that today without new code. Its error with these steps is not measured; with steps of 1/100 it is 4.0e-3 (section 2). With `-implex` hinges
and the check it is 559 ms, 1.30x and 1.18x **[M]**, and 12 % less roof displacement.

**Under displacement control there is something to save.** `DisplacementControl::newStep` forms and factorizes a tangent for its predictor before any element has the law of the new step
**[C]**. That tangent is the old one, so `Newton` has to form and factorize again. If the step evaluated the law first, one tangent and one factorization would do. Share of
the step that this removes, from the profiles of the walls when `Newton` takes one iteration per step **[E]**:

| Wall (L with `-implex` bars) | ms per step | One tangent, one factorization, one solve | Gain | Also one update | Gain |
|---|---:|---:|---:|---:|---:|
| L, 1 thread | 445.9 | 31 % | 1.45x | 39 % | 1.65x |
| L, 16 threads | 102.0 | 26 % | 1.36x | 36 % | 1.56x |
| S, 1 thread | 28.5 | 34 % | 1.52x | 39 % | 1.65x |
| S, 16 threads | 9.4 | 35 % | 1.53x | 39 % | 1.64x |

The first gain assumes that evaluating the law costs a whole update. The second one assumes that it costs nothing, so it is the upper limit. At 16 threads the profile does not
separate the tangent of `newStep` from its update; there I used the time of the tangent of the iteration.

**The same estimate for the building,** from the profile of its static push by `Newmark` at 16 threads: a step with one solve takes 522 ms, and the superfluous tangent, factorization and solve 233 ms. If the building were pushed under
displacement control, removing them would give 1.45x when one iteration is enough, and 1.28x with the 1.9 iterations per step that its hinges ask for **[E]**. It is not pushed that way today.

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
