---
title: "LadrunoRebarBuckling — Rebar-Buckling Wrapper UniaxialMaterial"
project: Ladruno
type: reference / user guide
status: shipped (DM + GA monotonic + cyclic re-straightening)
classTag: 33001
material: uniaxialMaterial LadrunoRebarBuckling
related:
  - "[[14_ladruno_rebar_buckling_adr]]"
  - "[[LadrunoUniaxialJ2_guide]]"
tags:
  - material
  - uniaxial
  - buckling
  - steel
  - rebar
---

# LadrunoRebarBuckling — Rebar-Buckling Wrapper UniaxialMaterial

`uniaxialMaterial LadrunoRebarBuckling` (classTag **33001**) is a
**stress-modifying wrapper** around *any* tension–compression
`UniaxialMaterial`. In compression past a slenderness-dependent onset it applies
a reinforcing-bar **buckling-average** degradation — the section-average
compressive stress of a bar buckling between ties drops well below the bare-bar
stress — while leaving the wrapped material byte-untouched. It is the clean,
opt-in, geometric overlay companion to the bare steel material (designed for
[[LadrunoUniaxialJ2_guide|LadrunoUniaxialJ2]], composes over `Steel02`/`Steel4`).

See the ADR [[14_ladruno_rebar_buckling_adr]] for the design record and the full
test matrix.

## Contents

1. Intended use — and what it is *not*
2. The wrapper idea
3. Theory — Dhakal–Maekawa (`-model dm`)
4. Theory — Gomes–Appleton (`-model ga`)
5. Cyclic re-straightening
6. Consistent tangent
7. Command syntax and examples
8. Recording and parameters
9. Composition and stacking
10. Verification & validation
11. Limitations and boundaries
12. References

---

## 1. Intended use — and what it is *not*

**Use it for** the average compressive stress–strain degradation of a single
reinforcing-bar fiber buckling between restraints (ties), with cyclic
re-straightening — i.e. rebar / RC fiber sections where bar buckling matters.

**It is NOT:**
- **Steel-profile local (plate) buckling** — a 2-D plate phenomenon with
  post-buckling reserve and boundary-condition dependence; use element-level IMK
  ([[project_ladruno_imk_beam|LadrunoIMKBeam]] / `Bilin`) or a shell/continuum
  route, not this fiber wrapper.
- **Global member buckling** (`KL/r`) — that is geometry, the corotational
  element's job (e.g. `LadrunoBrick -geom corot` or corotational beam transforms
  with an imperfection). **Do not double-count** member buckling with this fiber.

## 2. The wrapper idea

Dhakal–Maekawa computes the buckled *average* stress as a modification of the
bare-bar curve at the same strain — the bar's material still follows its own
σ–ε; the section average drops because the bar bows. So the natural decomposition
is **core = the bar material (a pure oracle), wrapper = the geometric buckling
average on top**:

```
σ_buckled = f(σ_bare, ε, λ)            λ = s/d   (tie spacing / bar diameter)
```

Benefits: the wrapped material stays bit-for-bit unchanged (its own verification
is preserved); the layer is **stackable and opt-in** (`Fatigue ∘ RebarBuckling ∘
J2`); it is **reusable** over any bare-bar material; and `-lsr 0` is an exact
identity gate (zero overhead, pure pass-through).

The formulae are ported from `ReinforcingSteel::Buckled_stress_Dhakal` /
`_Gomes`, but applied in **engineering strain on a generic wrapped bar** (where
`ReinforcingSteel` works in log strain on its own monolithic backbone), so the
match to `ReinforcingSteel` is a tight-tolerance formula port, **not** bit-for-bit.

## 3. Theory — Dhakal–Maekawa (`-model dm`, default)

`λ = s/d`; `ε_y = f_y/E`; `e = ε − e_cross`, where `e_cross = ε_max − σ_max/E` is
the tensile-unload anchor (the max tensile strain excursion). Define
`k = √(f_y/E · 2000)`.

**Onset (deep-branch) strain:**
```
ε* = −max(7, 55 − 2.3·k·λ)·ε_y          (more slender ⇒ shallower, earlier onset)
```

**Buckled average** (`f*L = σ_bare(ε*)`, the bare stress at the onset strain,
read by a committed-clone probe of the wrapped bar):
```
f* = f*L · α · (1.1 − 0.016·k·λ),   floored if f* > −0.2 f_y ⇒ f* = −0.2 f_y
```
- **Pre-onset / pass-through:** `e ≥ −ε_y` ⇒ `σ = σ_bare` (no change until the
  bar yields in compression).
- **Intermediate branch** `−ε_y > e ≥ ε*`:
  `σ = σ_bare·[1 − (1 − f*/f*L)·(e+ε_y)/(ε*+ε_y)]` — a multiplicative reduction
  `r ∈ [resid, 1]` that ramps from `r=1` at `e=−ε_y` down toward `f*/f*L` at `ε*`.
- **Deep branch** `e < ε*`: ramps toward the `−0.2 f_y` residual floor.

> ⚠️ The buckling reduction **begins at the yield strain `−ε_y`** (the
> intermediate branch), *not* at `ε*`. `ε*` only marks where the deep branch
> starts. So "no buckling effect" means the extreme strain is shallower than
> `ε_y`, not shallower than `ε*`.

`α` is the single DM residual-shape factor (`-alpha`, = `ReinforcingSteel`'s
`beta`, default 1.0).

## 4. Theory — Gomes–Appleton (`-model ga`)

Alternative rebar law (ported from `Buckled_stress_Gomes`). Gate: pass-through
unless `ε < e_cross` (buckles for *any* compression past the anchor, unlike DM's
`e < −ε_y`). With `fs_buck = √(32/(e_cross − ε)) / (3π·λ)`,
`factor = min(1, fs_buck)·β·(1 − r) + r`:
```
σ = f_sup·g − (factor + g)·(f_sup·g − σ_bare)/(1 + g)
```
where `f_sup = σ_max` (anchor stress), `g = fsu_fraction` (`-fsufrac`), `r =
reduction` (`-reduction`). `r = 1 ⇒ no buckling`; `r = 0 ⇒ full GA`. GA needs
**no `-fy`**. (Faithful quirk: upstream shadows its `beta`/`gama` with hardcoded
locals, so the GABuck `beta` argument is dead — reproduced.)

## 5. Cyclic re-straightening

A buckled bar is a bowed bar. When it is pulled back it has to straighten first, and until it has, the bow
limits its tension as it limited its compression. So the average stress climbs to the bare curve **from
below**, and is bare again when the average strain is back where the bar was last straight. The wrapper
carries one number through the cycle, the ratio to the bare bar:

```
σ = r · σ_bare ,        r ∈ [0, 1]   on every branch
```

**In tension the wrapper never returns more than the bare bar.** (Until WP-1423 it did: up to 1.75 times
the bare stress at s/d 10. See ADR 14 §10; rerun anything made with an older build, `-lsr > 0`, and a
buckled bar that went back into tension.)

- **BUCKLING** is exactly the monotonic law above, so a monotonic history has the same bits as before.
- **RESTRAIGHTEN**, on a reload: `r` is held at its value at the reversal, `r_rev`, and then climbs to 1 over
  the span `L_rs` that **ends** at the crossing strain `e_cross = ε_max − σ_max/E`:
  `1 − r = (1 − r_rev)·B(x)`, `x = (ε − e_start)/(e_cross − e_start)`, `e_start = max(e_rev, e_cross − L_rs)`,
  `B(x) = 1 − 3x² + 2x³` (rescaled so that `r = r_rev` at the reversal).
- **Re-compression** before the bar is straight blends from the ratio reached back to the law, which holds
  again at the deepest bow. There is no stress jump at any of these changes.

**The span `L_rs`** is set by `-restraighten`:
- `-restraighten c <value>` (default, `c=1.0`): `L_rs = max(c·|e_rev − e_cross|, ε_y)`. With `c = 1` the
  bar recovers over the whole way back; with `c = 0.5` it stays weak over the first half.
- `-restraighten lambda`: `L_rs = f(λ)·ε_y`, `f(λ) = 0.5 + 0.10·max(0, λ−5)`,
  clamped to `[0.5, 6]·ε_y`: the bar stays weak until just before the crossing.

> Practical note: against a refined model of the bar (20 corotational fiber elements), `-model dm` is
> closest with `c 0.5` or `lambda`, and the default `c 1` recovers a little early. For `-model ga`, `c 1` is
> closest up to s/d 10 and `c 0.5` at 15. The numbers are in ADR 14 §10.4 and
> `adr14_refined_bar/refined_bar.py` reproduces them. Neither form is fitted to tests.

> One exception to "same bits as before": `-model ga` at s/d of about 12 or more, after a large tensile
> strain, used to exceed the bare bar in tension even before the first reversal. It is now held to it.

## 6. Consistent tangent

The tangent is **analytic** (improving on `ReinforcingSteel`, which
finite-differences it):
- **DM monotonic:** `dσ/dε = r·k_bare + σ_bare·(∂r/∂ε)` (closed-form `∂r/∂ε` per
  branch; the deep-branch floor gives a flat residual ⇒ near-zero tangent).
- **GA monotonic:** `ρ·k_bare + (∂σ/∂factor)·factor'`, with `factor'` from one dual-number pass
  (`LadrunoRebarBucklingKernel.h`).
- **RESTRAIGHTEN and the carry:** the product rule on `σ = r·σ_bare`, with `dr/dε` from the same dual pass.
  There is a kink in the tangent at a reversal, as in any hysteretic steel.

## 7. Command syntax and examples

```tcl
uniaxialMaterial LadrunoRebarBuckling $tag $matTag -lsr $s_over_d \
    <-model dm|ga> <-alpha $a> <-reduction $r> <-fsufrac $g> \
    <-fy $fy> <-E $E> <-restraighten c $c | -restraighten lambda>
```
- `$matTag` — the wrapped bare-bar `uniaxialMaterial` (already defined).
- `-lsr` — slenderness `s/d` (the primary input); **`-lsr 0` ⇒ exact pass-through.**
- **DM requires `-fy`** (a generic wrapped material exposes no yield-stress
  getter); GA does not. `-E` should equal the wrapped bar's elastic modulus (it
  sets `ε_y` and the deep-branch slope); if omitted it is taken from the bar's
  initial tangent.

```tcl
# RC bar fiber: J2 steel -> rebar buckling -> (optional) fatigue
uniaxialMaterial LadrunoUniaxialJ2    10  $E -iso voce $fy $Qinf $b -kin 3 ...
uniaxialMaterial LadrunoRebarBuckling 11  10  -lsr 8.0 -model dm -fy $fy -E $E \
                                              -restraighten lambda
uniaxialMaterial Fatigue              12  11  -min -0.05 -max 0.05
# the fiber section consumes tag 12 (or 11 without fatigue)

# Gomes-Appleton, full knock-down:
uniaxialMaterial LadrunoRebarBuckling 21  20  -lsr 10.0 -model ga -reduction 0.0 -E $E
```

```python
# OpenSeesPy — wrapped bar fiber in a section
ops.uniaxialMaterial("Steel02", 1, fy, E, 0.01, 18.0, 0.925, 0.15)
ops.uniaxialMaterial("LadrunoRebarBuckling", 2, 1,
                     "-lsr", 8.0, "-fy", fy, "-E", E, "-restraighten", "lambda")
ops.fiber(y, z, A_bar, 2)        # inside a fiber section
```

## 8. Recording and parameters

**Recordable responses** (`-G`/`eleResponse … material … <resp>`):
`stress`, `strain`, `tangent`, `stressStrain`, and `reduction` (alias
`buckling`) — the ratio `r = σ/σ_bare`, always in `[0, 1]`. Unrecognised responses are
forwarded to the wrapped bar, so core quantities (`plasticStrain`, `backStress`,
…) remain reachable through the wrapper.

**Settable parameters** (`setParameter`): `lsr`, `alpha`, `restraightenC`;
anything else is forwarded to the wrapped bar.

## 9. Composition and stacking

Because it is a wrapper, it composes: `Fatigue ∘ RebarBuckling ∘ {J2|Steel02}`.
The buckling reduction propagates through an outer `Fatigue` layer, and Fatigue's
`-min`/`-max` rupture triggers on the *buckled* response (verified, test B6).
Serialization (`sendSelf`/`recvSelf`) carries the wrapper state **and** the
nested wrapped material via the broker (test B7 / B4h). The state changed meaning in WP-1423, so a
database saved by an older build is refused with a message.

## 10. Verification & validation

- **Tension bound** (`tests/test_ladrunoRebarBuckling_tension_bound.py`): never above the bare bar in
  tension, on symmetric cycles and random histories, for both laws and both span options; continuity and
  finite-difference tangent on every branch; the values before the first reversal; an RC section whose peak
  moment may not exceed the one with bare bars.
- **Refined bar** (`Ladruno_implementation/adr14_refined_bar/refined_bar.py`): the wrapper against
  20 corotational fiber elements with an L/1000 bow. Informational, not a gate.
- **Material battery** (`tests/test_ladrunoRebarBuckling_material.py`):
  identity gate (B0), pre-onset pass-through (B1), DM/GA formula-port oracles
  (B2/B2b/GA2), slenderness & reduction trends (B3/GA3), consistent-tangent FD
  (B5/GA5/B4e), composition (B6), serialization round-trip (B7/B4h), and the
  cyclic battery (B4a reduce-to-v1, B4b rejoin, B4c held ratio, B4d window
  bracket, B4f C0 re-entry, B4-GA law-agnostic, B4g structural Newton, B4i `L_rs`
  floor).
- **Fiber-section integration** (`tests/test_ladrunoRebarBuckling_section.py`, 3):
  B4j `zeroLengthSection` moment–curvature (buckled peaks shed capacity vs the
  identity gate, smaller loop area); B4k `forceBeamColumn` RC cantilever cyclic;
  B4l multi-element `dispBeamColumn` RC column (hinge localizes at the base).

## 11. Limitations and boundaries

- **Softening ⇒ localization.** The post-onset negative tangent localizes; for
  fiber-section elements this is usually acceptable (it is the section average),
  but the same regularization caveat as other softening materials applies; use
  adaptive step-cutting (and IMPL-EX where available) for robustness.
- **Not calibrated on tests.** The span and the smoothstep are checked against a refined bar model, not
  fitted to the DM 2002 cyclic companion or to bar tests; `-restraighten` exposes both span forms for that.
- **`-E` must match the wrapped bar's modulus** and **DM requires `-fy`.**
- **Not** plate buckling, **not** global member buckling (see §1).

## 12. References

- Dhakal, R.P. & Maekawa, K. (2002). *Reinforcing bar stress–strain relations
  including buckling.* J. Struct. Eng. 128(9), 1139–1147 (+ the cyclic companion).
- Gomes, A. & Appleton, J. (1997). *Nonlinear cyclic stress–strain relationship
  of reinforcing bars including buckling.* Eng. Struct. 19(10).
- Bosco, M., Floridia, A., Panarelli, D. & Rossi, P.P. (2025). *Engineering Structures* 323, 119293 —
  the refined bar model and the reload behaviour behind §5.
- OpenSees `ReinforcingSteel` (`Buckled_stress_Dhakal` / `_Gomes`) — the ported
  formulae.
- ADR: [[14_ladruno_rebar_buckling_adr]].
