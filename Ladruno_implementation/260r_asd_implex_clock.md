---
title: "WP-260r: -implexClock for ASDConcrete3D, ASDConcrete1D and ASDSteel1D"
project: Ladruno
type: usage and decision note
status: "draft (PR #1413)"
program_issue: "#1156"
updated: 2026-12-21
---

# `-implexClock step|pseudo` for the ASD materials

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

The point of IMPL-EX is that `f` is known before the step starts, so the stress law is fixed inside the step.
That holds for `LoadControl` and transient analyses. Under `DisplacementControl` and arc-length, `ops_Dt` is
the increment of the load factor, which is an unknown: it changes at every iteration, and the law with it.
No element tangent contains that term, so Newton keeps chasing it.

## Which mode

| Analysis | Use |
|---|---|
| `DisplacementControl` or arc-length, uniform steps | `step` |
| `LoadControl` or transient with a constant step | nothing to gain; `step` and `pseudo` agree with the default |
| `LoadControl` or transient with variable steps or cut-backs | `pseudo`, or no flag: they are the same law |

- **`step`:** `f = 1`. Exact for uniform steps of the controlled quantity. After a cut to 1/10 the first small
  step extrapolates ten times too far, and the first restored step ten times too little. Each error lasts one
  step.
- **`pseudo`:** `f = dt / dt_n`, with `dt` read once, at the first trial of the step. Under
  `DisplacementControl` it latches the predictor's load-factor increment. That is explicit, but it has no
  meaning near a peak, so prefer `step` there.
- A model reaches two iterations per step only if **every** IMPL-EX material in it has a fixed ratio.
  `LadrunoRCConcrete` and `LadrunoRCFiniteStrain` still read `ops_Dt` live.
- `-implexAlpha` multiplies `f` in both modes. `ASDSteel1D` has no alpha.
- `-implexClock` without `-implex` is an error.

## Decisions

1. **No cap on `f`** (`LadrunoImplexClock::NO_CAP`, as in `LadrunoHS`). The rule these materials have today is
   uncapped, and the restore after a cut to 1/10 needs `f = 10`; the shared default cap of 2 would make the
   restore wrong. With no cap, `pseudo` is the default law bit for bit wherever `ops_Dt` is fixed inside a step.
   The cost: under `DisplacementControl` near a peak, `pseudo` can form a very large ratio, as the default can.
2. **`dt_n` is the material's own `dtime_n_commit`**, not a second latched value. This needs no new state and no
   change of the wire. It also limits the unit-load probe of `DisplacementControl` (quirk
   `WP-291-implex-clock-latches-the-dc-probe`) to the step that latched it: the step after divides by the
   committed increment, not by the probe's 1.0.
3. **A trial with `ops_Dt == 0` does not latch** and uses `f = 0`, as the default does.
   `Domain::revertToLastCommit` runs such a trial before a retried step.
4. **A ratio that is not positive gives `f = 1`** in `pseudo`. The default multiplies by a negative ratio when
   the load factor falls after rising, which moves `x` backwards.
5. **With the `dTime` / `dTimeCommit` parameters:** they replace `ops_Dt` in the material, as today. `pseudo`
   forms its ratio from them. `step` does not read them. Both leave the parameters in charge of viscosity and
   `-implexControl`.

## What it does not fix

The clock changes the extrapolation ratio only. `dtime_n` keeps its present meaning elsewhere:

- **Viscosity (`-eta`)** acts in the implicit evaluation at commit, with `eta / (eta + dtime_n)`. Under
  `DisplacementControl` that time is still the load-factor increment, so the regularization depends on the
  slope of the load curve and switches off where the load factor falls. Set `dTime` if the viscosity matters.
- **`-implexControl`** still compares `dtime_n` with `dtime_0` to decide whether a step may be cut further.
- The IMPL-EX error itself: `step` still lags the implicit solution by one step. Base shear moves by a few per
  cent at coarse steps, and the difference to the default vanishes as the step shrinks.

## Output

`eleResponse(..., "implexClock")` or the recorder returns `[mode, ratio]`: mode 0 off, 1 `step`, 2 `pseudo`, and
the ratio of the last IMPL-EX trial before alpha (1 while the flag is off; the off rule does not record it).

## Measured

MEASURED_TABLE
