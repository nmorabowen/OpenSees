---
title: "WP-260r: -implexClock for ASDConcrete3D, ASDConcrete1D and ASDSteel1D"
project: Ladruno
type: usage and decision note
status: "draft (PR #1413)"
program_issue: "#1156"
updated: 2026-12-24
---

# `-implexClock step` for the ASD materials

```tcl
nDMaterial       ASDConcrete3D $tag $E $v ... -implex -implexClock step
uniaxialMaterial ASDConcrete1D $tag $E    ... -implex -implexClock step
uniaxialMaterial ASDSteel1D    $tag $E $sy $su $eu -implex -implexClock step
```

Without the flag nothing changes: the old expression runs, and results and database files are the same bytes.

## Why

Under `-implex` these materials predict their internal variable `x` (total equivalent strain in the
concretes, plastic multiplier in the steel) from the last two committed values:

    x = x_n + f (x_n - x_{n-1}),    f = dtime_n / dtime_n_commit,    dtime_n = ops_Dt.

If the last committed increment is not positive (the load factor fell), the default uses `f = 1` and ignores
`-implexAlpha`.

The point of IMPL-EX is that `f` is known before the step starts, so the stress law is fixed inside the step.
That holds for `LoadControl` and for a transient analysis with one evaluation time per step. Under
`DisplacementControl` and arc-length, `ops_Dt` is the increment of the load factor, which is an unknown: it
changes at every iteration, and the law with it. No element tangent contains that term, so Newton keeps chasing it.

`step` sets `f = 1`: every step repeats the last committed increment of `x`, whatever `ops_Dt` does.

**Where no time passes, `step` uses `f = 0`.** Materials are evaluated at the committed state too: by the update after a
failed step or a restore, by `eigen`, by a load that is held, by `responseSpectrumAnalysis -increment`, and by every
force request to an element without `update()` (`ShellMITC4`, `ShellDKGQ`, `ShellNLDKGQ`, `BbarBrick` and others),
recorders included. With 0 the material returns its committed state. The rule is the time increment of the Domain:
`dT = 0`, up to round-off. Inside a step of `DisplacementControl` or arc-length the ratio is always 1, because the load factor is an
unknown there and an increment of 0 would be a coincidence.

The committed state is the **implicit** stress of the step, in all three materials. The stress that was in equilibrium is
the extrapolated one, and the two differ by the IMPL-EX error of the step. On a cracked unit shell they are equal on
uniform steps, and 17 % apart after a step three times larger than the last. The concretes report the implicit stress as soon as the step is
committed. `ASDSteel1D` reports the extrapolated one until something evaluates it again, such as a force request on an
element without `update()` or a failed step.

The default law has no such rule. On elements without `update()` its `eleForce` and element-force recorder are one
extrapolation ahead after every step, and so is `reactions` where the load factor falls (#1490).

## When to use it

| Analysis | Use |
|---|---|
| `DisplacementControl` or arc-length, uniform steps | `step` |
| `DisplacementControl` or arc-length with cut-backs | `step`, but it is off for one step after each change of size, and not with `-implexControl` |
| `LoadControl` or transient, one constant step size | either; they are the same law while the load factor rises. Exceptions: the explicit integrators named below |
| `LoadControl` or transient, steps of changing size, cut-backs, or a new stage with another step size | no flag |
| `ExplicitBathe`, `CentralDifference`, `CentralDifferenceNoDamping`, `CentralDifferenceAlternative` | no flag (see below) |
| a push with held-load passes in between (`ladrunoBeginAugment`, contact augmentation) | `step`, with small steps (see below) |

- `f = 1` is exact for uniform steps of the controlled quantity. After a cut to 1/10 the first small step
  extrapolates ten times too far, and the first restored step ten times too little. Each error lasts one step.
- **A new stage is a change of step size.** The first step after gravity repeats the last gravity increment,
  whatever its own size is. This matters when gravity goes in one large step. Measured on an `ASDConcrete1D` bar with
  the d6a law and a small transient step after gravity: 3 to 11 % false compressive damage in that step at 0.30 to
  0.40 fc, none up to 0.25 fc, and none with gravity in ten steps. Where gravity cracks the section, smaller steps
  reduce the error and do not remove it. Under `DisplacementControl` the default has no better answer there: it
  scales that increment by a load-factor increment of the new pattern.
- **Do not combine `step` with `-implexControl` and automatic cut-backs.** The prediction keeps the size of the last
  committed increment, so below that size a smaller step makes the checked error grow, not shrink. Measured on
  `ASDConcrete1D` past the peak with `-implexControl 0.01 0.01`: a retry at 1/2 passes with the default and is refused
  with `step`, and so is every halving down to 1/64. At 1/128 the time limit switches the check off.
- **Explicit integrators.** `ExplicitBathe` evaluates the materials twice per step. The three stock central-difference
  integrators evaluate the new strain while the Domain is still at the old time, so `step` takes it for the committed
  state and does not extrapolate. Measured against the implicit law at a time step of 0.01: displacement error 5.2 %
  with `step` and 0.3 % without on `ShellMITC4`, 9 % and 2 % on an `ASDSteel1D` truss. `CentralDifferenceLadruno` and the
  other transient integrators tested agree with the default law.
- **Held-load passes.** A held pass is a step of size 0. It extrapolates nothing with `step`. Without the flag only the
  first one after a rising load does that. With either law the push step after it extrapolates nothing, so its IMPL-EX
  error is larger (`implexError` 0.039 against 0.021 on a bar), and the structure moves a little at the held load. With
  one pass after every `DisplacementControl` step, the free node of a softening bar was 10 displacement increments away
  from the implicit solution with `step`, and 16 without the flag.
- Where a `LoadControl` load factor turns from rising to falling, the default uses `f = -1` for one step, which moves
  `x` backwards. `step` keeps 1.
- A model reaches two iterations per step only if **every** IMPL-EX material in it has a fixed ratio.
  `LadrunoRCConcrete` and `LadrunoRCFiniteStrain` have the same option (WP-260r2, guide §7.1), but need up to 6 iterations
  with it. `LadrunoConcrete3D` still reads `ops_Dt` live.
- `-implexAlpha` multiplies `f`. `ASDSteel1D` has no alpha.
- `-implexClock` without `-implex` is an error, and so is any value other than `step`.
- The `dTime` / `dTimeCommit` parameters replace `ops_Dt` in the material, as today. `step` does not read them;
  viscosity and `-implexControl` do.

## Why there is no `pseudo`

`LadrunoHS` also offers `-implexClock pseudo`: `f = dt / dt_n` with `dt` read once, at the first trial of the step. A
first version of this package had it too. It was removed, for two reasons:

- **It adds nothing here.** Its use would be `LoadControl` and transient runs with steps of changing size, and there
  the default ratio of these materials is already right while the load factor rises.
- **It took a wrong ratio in five situations**, because the shared clock latches the first trial after a commit,
  which is not always the first trial of the step. For example a `forceBeamColumn` step refused and retried at 1/10
  ran with 1 instead of 0.1. The measured cases and the fix are in #1488.

## What it does not fix

The flag changes the extrapolation ratio only. `dtime_n` keeps its present meaning elsewhere:

- **Viscosity (`-eta`)** acts in the implicit evaluation at commit, with `eta / (eta + dtime_n)`. Under
  `DisplacementControl` that time is still the load-factor increment, so the regularization depends on the
  slope of the load curve and switches off where the load factor falls. Set `dTime` if the viscosity matters.
- **`-implexControl`** still compares `dtime_n` with `dtime_0` to decide whether a step may be cut further.
- The IMPL-EX error itself: `step` still lags the implicit solution by one step, so a coarse step still
  overshoots the base shear (see Measured).

## Measured

The d6a wall (layered `ASDShellQ4`, `ASDConcrete3D` cover and core with `Hysteretic` bars, `KrylovNewton`,
`DisplacementControl`, 17 steps of 0.25 mm). Every wall time is the range of two runs on a laptop that was also
running other analyses, so read it as a ratio, not as a benchmark. "Before" is the unmodified build; the new
build without the flag repeats its iterations and shears.

| 400 shells, 1 thread | iterations (17 steps) | wall time | base shear at steps 5 / 10 / 17 (kN) |
|---|---|---|---|
| before | 147 (up to 25 in one step) | 7.9–10.1 s | 933.8 / 1136.8 / 1517.8 |
| no flag | 147 (up to 25) | 8.4–9.7 s | 933.8 / 1136.8 / 1517.8 |
| `step` | 34 (2 in every step) | 3.8–4.0 s | 918.1 / 1160.9 / 1479.9 |

| 3,360 shells, 8 threads | iterations (17 steps) | wall time | base shear at steps 5 / 10 / 17 (kN) |
|---|---|---|---|
| before | 164 (up to 30) | 41.1–42.9 s | 969.7 / 1228.4 / 1641.3 |
| `step` | 50 (up to 6) | 21.9–22.0 s | 963.8 / 1236.1 / 1612.9 |

At 3,360 shells `step` takes 4 to 6 iterations in some steps from step 10 on. The clock is not the cause: with
elastic bars in place of the `Hysteretic` ones the same wall takes 2 iterations at all 17 steps, and turning the
factor reuse off changes nothing. The bars are nonlinear and have no IMPL-EX.

**Which base shear is right?** `step` moves the coarse 400-shell curve by up to 2.8 %.
Smaller steps show that the step size matters more than the clock (base shear at the last displacement):

| Step size | default (kN) | `step` (kN) | largest gap between the two curves | largest iteration count, default / `step` |
|---|---|---|---|---|
| 0.25 mm | 1517.8 | 1479.9 | 2.8 % | 25 / 2 |
| 0.0625 mm | 1350.8 | 1348.9 | 1.4 % | 48 / 2 |
| 0.015625 mm | stopped converging at step 156 of 272 | 1308.0 | 3.3 % up to there | 78 / 2 |

At 0.25 mm both laws are 13–16 % above the finest run that finished. The gap between them does not shrink steadily:
the crack pattern of this wall is sensitive to round-off (issue #1415), so do not read a few tenths of a per cent.
