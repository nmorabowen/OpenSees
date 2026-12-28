---
title: "WP-260i: one pass per step under IMPL-EX, the measurement"
project: Ladruno
type: measurement note (no code; nothing under SRC/ is changed)
status: "draft, measuring"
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

**Rule of the program:** go on only if the share is at least 10 % and the projected gain of the whole run is at least 1.10x.
The owner decides go or stop at the end.

Every figure is marked **[M]** measured, **[E]** estimated from measurements, or **[C]** read from the code.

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
apart, against less than 1e-14 with `-noeas`. That is #1573, not the test.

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

Not measured yet.

## 3. What one pass would save

Not measured yet.

## 4. What one pass would need from the element (#1573)

Not written yet.
