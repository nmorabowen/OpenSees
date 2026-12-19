---
title: "ADR-297 — LadrunoConcrete3D: shear across an open crack, and the tension-dead point (V2)"
project: Ladruno
status: proposed (design only; no code in WP-297); Q1-Q4 decided 2026-12-12
date: 2026-12-11
wp: WP-297
related: ["ADR-31", "ADR-288", "#1231", "#1282 (WP-293, ASDConcrete3D -shearRetention)", "V2 pins (tests/test_ladrunoConcrete3D_assessment_pins.py)", "#877 dead points"]
tags:
  - adr
  - concrete
  - cracking
  - robustness
---

# ADR-297 — LadrunoConcrete3D: shear across an open crack, and the tension-dead point (V2)

> Renumbered from WP-294 / ADR-294 on 2026-12-12: the HS session's #1281 also used WP-294. The PR stays #1284 and its
> branch keeps the name wp/294-…, because renaming a head branch closes the PR.

## 1. Context

Two defects come from the same place: the scalar tension damage ω_t applied to the tensile spectral part of the effective
stress. They are separate mechanisms with separate fixes, but they share the code path, the state and the gates, so they
are designed together.

The nominal stress is (`damagedUpdate`, `LadrunoConcrete3DKernel.h:2210-2221` on ladruno ae9090726)

```
sigma = sum_a [ (1 - w_t) <sbar_a>+ + (1 - w_c) <sbar_a>- ] v_a (x) v_a        (sbar_a, v_a: eigenpairs of sigma_eff)
```

so sigma is coaxial with the effective stress, and every tensile principal loses the same fraction w_t.

### 1.1 M1 — no shear across an open crack (J.A. Abell, #1231, 2026-12-11)

On jaabell's RW2 wall (ASDConcrete3D, the same rotating spectral split), one wide horizontal crack at the base carried
essentially no shear. The compression boundary took 80–100 % of the storey shear, and the web's vertical strain followed
from the sliding (ε_zz ≈ 0.7 γ). His `-shearRetention β0 ε0` for ASDConcrete3D (ported as WP-293, #1282) restores
β = β0/(1 + ⟨ε_nn⟩/ε0) of the shear lost to damage on the committed crack plane. At β0 = 0.1, ε0 = 5e-3 the storey-1
shear deformation at ~160 kN fell from 9.3 to 6.0 mm (test 4.4) and the base-rotation ratio rose from 0.83 to 0.98.

**LadrunoConcrete3D has the same gap.** Because sigma is coaxial with sigma_eff, the crack plane is a principal plane and
carries no shear by construction; shear crosses the crack only as a rotated compressive principal (a strut). Material-point
probe (one LadrunoBrick, every strain prescribed, E = 30 GPa, ν = 0.2, f_t = 3 MPa, lch = 50, ε_cr = 1e-4; open a crack
along x to n·ε_cr, hold it, add γ_xy up to 2e-3; posted on #1231):

| Crack opening | ω_t | G_sec/G at γ = 5e-5 | G_sec/G at γ = 2e-3 |
|---|---|---|---|
| 0 (uncracked) | 0 | 1.00 | 0.44 (shear itself cracks it) |
| 10 ε_cr, ε_yy = ε_zz = 0 | 0.92–0.96 | 0.08 | 0.43 |
| 50 and 200 ε_cr, ε_yy = ε_zz = 0 | 1.000 | **0** | **0** (the whole stress is zero) |
| 200 ε_cr, ε_yy = ε_zz = −0.2 ε_xx | 1.000 | 0.05 | 0.06 (only through a −23 MPa strut) |

With no compression across the crack, the shear stiffness is exactly zero, not small. A band of such points across a wall
base leaves the global stiffness singular in shear. The same probe shows a second, related effect: the scalar ω_t also
removes tension in directions that never cracked (at 50 ε_cr, y and z carry 30 MPa of effective stress from the Poisson
restraint and 0 nominal). That one is out of scope here (§5).

### 1.2 M2 — V2: Newton cycles at a tension-dead point (measured for this ADR)

The V2 pin (`test_v2_reversal_through_the_dead_threshold_completes`, stdBrick and LadrunoBrick, strict xfail since WP-284)
is a uniaxial-stress cube, SI units, lch 0.1: tension to ε_zz = 1e-3, then compression to −3e-3, Δε = 5e-6, Newton. It has
no shear, so M1 is not its cause. What happens (wp289 build = ladruno's Concrete3D):

- Under compression the free sides dilate (ε_xx = ε_yy = +1.3e-3 ≈ 13 ε_cr at step 928), so ω_t keeps growing from the
  lateral tension. It passes omegaDead = 0.998 at the last converged step (0.99847).
- The next step does not converge: Newton alternates between two states, |Δu| = 2.4999e-6 and ‖R‖ = 2.50 / 135.9, for all
  50 iterations. NewtonLineSearch, KrylovNewton and ModifiedNewton -initial fail at the same place or earlier.
- The material tangent at that state matches a central finite difference to four digits, so the tangent is not the cause.
- **The cause is the response.** Scanning the lateral strain at the failing predictor (ε_zz fixed):

| Δε_lat | σ_xx dead treatment (kPa) | ω_t | σ_xx `-noDead` (kPa) | ω_t |
|---|---|---|---|---|
| −5e-6 | −54.2 | 0.998466 | −65.4 | 0.998517 |
| 0 | −5.0 | 0.998466 | −16.1 | 0.998648 |
| +5e-6 | **+0.25** | 0.998774 | −5.2 | 0.999071 |
| +1e-5 | **+0.45** | 0.998944 | 0.009 | 0.999494 |
| +2e-5 | **+0.63** (peak) | 0.999277 | 0.000 | 0.999999 |
| +3e-5 | **+0.48** | 0.999627 | 0.000 | 0.999999 |
| +4e-5 | **+0.04** | 0.999974 | 0.000 | 0.999999 |

  At a dead point (`effectiveReturn`, `:3372-3388`) the tensile part of the trial effective stress is carried
  ELASTICALLY (no flow), so σ̄_xx grows at about E. But `damagedUpdate` still solves ω_t from the drive E·ε̃_t, which grows
  with it. The residual tension (1 − ω_t)·σ̄ therefore rises and falls: a free face needs σ_xx = 0, which now has two roots
  with a falling branch between them, and Newton cycles. With `-noDead`, plastic flow caps σ̄, ω_t reaches its cap, and the
  residual falls monotonically to zero — which is why `-noDead` completes.
- The crushed branch (`returnMap`, `:3502-3523`) already avoids exactly this: a crushed point puts both damages at the
  floor OMEGA_MAX instead of solving them from an elastic drive. The tension-dead branch does not.

**Prototype P1 (scratch, not committed), measured and rejected as is.** At a tension-dead point (committed
ω_t ≥ omegaDead), set ω_t = OMEGA_MAX in `damagedUpdate` and `damagedTangent` and skip the dω_t row (4 lines):

- **V2 is fixed:** plain Newton completes the path on both bricks (to ε_zz = −3e-3, ω_t = 0.999999); both strict pins
  XPASS. NewtonLineSearch still fails on this deck, at step 927 without P1 and 926 with it (separate, §5).
- **But two oracle gates fail** (Concrete3D/LogStrain suite with `--runslow`, 23 files: 158 passed, 2 xfailed, 4 failed =
  the two V2 XPASSes plus these two):
  - `test_explicit_backbone_matches_oracle`: legacy exponential law, lch = 1, ε = 0.03. The law still carries
    **1.22 MPa** there (ε_f = G_f/(f_t lch) = 0.033), yet ω_t ≈ 0.9986 > omegaDead, because (1 − ω)·E·ε = 1.22 with
    E·ε = 900 MPa. P1 calls the point fully open and reports 0.0009 MPa.
  - the kernel self-check `cfib_cracked_tension` (confined-fiber view): nominal-stress error 0.11, the same cause.

**What this shows.** "ω_t ≥ 0.998" is a residual-strength criterion only while σ̄ ≈ f_t. Once the effective stress has
grown far above f_t, ω_t passes 0.998 while the softening law still delivers a real fraction of f_t. The crushed-point rule
cannot be copied to the tension channel as is; the floor needs a criterion in stress terms (D1, Q3).

## 2. Decision (proposed)

### D1 — The tension-dead response must be monotone and follow the law (fixes V2); criterion to be chosen (Q3)

Requirement: at a tension-dead point the nominal tension must (a) follow the softening law wherever the law still carries
stress, and (b) be monotone in the strain once it does not, so a free face has one root. P1 meets (b) and breaks (a).
Candidates, to be prototyped in WP-A and measured against the same gates (V2 pins, the two oracle gates above, G_f/G_c,
FD tangents, replays):

- **D1a — floor on exhaustion, in stress terms.** Put ω_t at OMEGA_MAX only when the law's own residual stress is
  exhausted, σ_law(drive) ≤ (1 − omegaDead)·f_t, not when ω_t ≥ omegaDead. Keeps (a) by construction. Unmeasured:
  whether it reaches V2. The reported residual there is 0.25–0.63 kPa (≈ 1e-4 f_t), but the test is on σ_law(drive), which
  WP-A must evaluate at the V2 state before relying on it.
- **D1b — a bounded tension flow at dead points.** Instead of carrying the tensile part fully elastically (the source of
  the runaway drive), keep the tension return but stop κ_p growth from tension (the original reason for the cut, #877).
  Closer to `-noDead`, which completes V2 and keeps the law, but it reopens the return map at dead points, which the
  dead treatment was introduced to avoid.
- **D1c — drive frozen at the switch, nominal = min(law, secant).** Rejected in advance for crushed points (the residual
  grows with the elastic σ̄; the G_c gate went 62 % off, `returnMap` comment); listed only for completeness.

Any of them changes the default response at dead points, so it is not opt-in: the gates (§3) must show the energies and the
replay records outside dead points unchanged.

### D2 — Crack-plane shear retention, opt-in: `-shearRetention β0 w0`

On the plane of the committed crack normal n, restore a fraction β of the shear the damage removed:

```
sigma  <-  sigma + β Ps(n) (sigma_eff − sigma),        β = β0 / (1 + w / w0),   w = lch · <n · ε_n · n>
```

- `Ps(n)` maps a symmetric stress to its shear traction on plane n as a symmetric tensor
  (t = n ⊗ τ + τ ⊗ n, τ = s·n − (n·s·n) n): the same projector as WP-293.
- **n** is the principal direction of the largest tensile effective principal at the step where the tension history ε̃_t,max
  last increased ("largest opening so far"), committed with the state. Within a step n and β are frozen (committed values).
- **w** is a crack-width measure from the committed strain ε_n, so β is regularized by lch like the softening law (Q1).
- β0 = 0 (default) skips the block: the current law, bit for bit, including the replay fixtures.
- It applies wherever ω_t > 0, dead points included (that is where it matters).

### D3 — Tangent: exact, from the pieces the kernel already has

With n and β frozen, σ_sr = (I − βPs)·σ + βPs·σ̄, so

```
Tier-1:  D_sr = (I − β Ps) D + β Ps C_eff          (D: damagedTangent; C_eff = dσ̄/dε, its input)
Tier-2:  D_sr = (I − β Ps) D_dam(w~) C0 + β Ps C0  (the IMPL-EX secant)
```

Both are exact for the frozen-n step (no secant approximation, unlike WP-293's ASD secant). They stay non-symmetric
like the existing tangent. The FD tangent gates (§3 G3) cover them.

### D4 — State, serialization, replay

- `State` gains `crackN[3]` (committed normal; zero until the first crack). β0 and w0 are `Params`.
- `LadrunoConcrete3D` sendSelf/recvSelf, `getCopy` (default copy) and the views carry them.
- The replay record N line gains `crackN`, the fixture format version is bumped, and both fixtures are re-recorded. With
  β0 = 0 every existing record must reproduce bit for bit apart from the kernel hash and the format version.

### D5 — Views and hosts

The block acts on the 3D stress inside the kernel, so the PlaneStrain, PlaneStress (σ_22 condensation), PlateFiber and
BeamFiber views get it without view-specific code. The confined-fiber (BeamFiber) path keeps β0 = 0 unless measured (it has
no shear crack of this kind). Threading: no new statics (`static thread_local` if a work array is needed).

## 3. Gates (done when)

- **G1 (D1, V2).** The two V2 pins pass with Newton on stdBrick and LadrunoBrick; the strict xfail markers are removed.
  The full Concrete3D/LogStrain suite with `--runslow` passes, including the G_f and G_c calibration gates (tension and
  compression energy within their current tolerances), every FD tangent check, `test_explicit_backbone_matches_oracle`
  and the kernel self-check's `cfib_cracked_tension` (the two P1 broke). Replay fixtures: every record whose
  committed ω_t < omegaDead is bit-identical; records at dead points may move and are listed.
- **G2 (D2, β0 = 0).** Bit-identical everywhere, replay fixtures included (only hash and format lines change).
- **G3 (D2–D3, material point).** On the §1.1 probe: with β0 > 0 the shear across a fully open crack is
  β·G·γ to round-off on the first step, decays with w as β0/(1 + w/w0), and is zero at β0 = 0. Objective under a rigid
  rotation (1e-8 relative, as WP-293). FD tangent (central, current tolerances) at: just cracked, dead, reversal through
  the crack, IMPL-EX secant.
- **G4 (threads).** The WP-259 concrete thread gate gains a `-shearRetention` case: bit-identical at 1/2/4/8 threads.
- **G5 (structures).** Study repo, family 03: V&C PV19 and PV20 (pure shear, rotating principal directions) with and
  without retention, against the test and MCFT. K&R and L&W unchanged at β0 = 0. An RW2-class wall: jaabell's RW2 deck if
  he shares it, otherwise a simple cantilever shear wall; report storey shear split (web vs boundary) and the base rotation.
- **G6.** Static gates, ledger, libmmt and glibc replays as for WP-289.

## 4. Owner questions (all decided 2026-12-12)

- **Q1 — β law: crack width or strain?** WP-293's ASD law uses total strain, β0/(1 + ⟨ε_nn⟩/ε0), which depends on the
  element size once the crack localizes. Recommended: the width form β0/(1 + w/w0), w = lch·⟨ε_nn⟩, with w0 in length
  units (aggregate-interlock data are in crack width, e.g. Walraven). Keep the ASD form as an alternative only if decks need
  to match ASD numerically.
  **Decided (owner, 2026-12-12): crack width**, β0/(1 + w/w0), w = lch·⟨ε_nn⟩, w0 in length units. No strain form.
- **Q2 — Default β0.** Recommended 0 (opt-in, the current law bit for bit) until G5 is measured; revisit a non-zero default
  then.
  **Decided (owner, 2026-12-12): off, opt-in.** β0 = 0 by default; revisit after G5.
- **Q3 — Which D1 to prototype first, and is a default change acceptable?** Recommended: D1a first (smallest, keeps the
  law by construction), D1b only if D1a does not reach V2. Accept a default change at dead points (V2 is a convergence
  defect of the default law); gating it behind a flag would leave V2 in the default.
  **Decided (owner, 2026-12-12): prototype both D1a and D1b**, run the same gates on each (V2 pins, the two oracle
  checks of §1.2, G_f/G_c, FD tangents, replay movement), and choose from the numbers. A default change at dead points is
  accepted for whichever is chosen.
- **Q4 — Order.** Recommended: D1 first as its own small WP (a few lines in kernel and oracle, plus the gates), then D2–D4. They touch the
  same functions, so they are not developed in parallel with each other or with the eigensolver swap (WP-295) beyond
  rebasing.
  **Decided (owner, 2026-12-12): V2 first** as its own small WP, then crack-plane shear (D2–D5).

## 4b. Outcome of Q3 (WP-299, 2026-12-12 to 12-18): D1a′ chosen, with zero dead tension and two return fixes

D1a and D1b were prototyped as decided and run through the gates. D1a as written did not reach V2. The measurement
explained why and led to D1a′. D1a′ then exposed three older defects, all fixed in WP-299: a Newton limit cycle on unloading
dead points, a convergence test below machine precision at large κ_p, and a leak at the ω_t cap.

**Why D1a alone misses V2.** Along the V2 path ω_t is driven by compression: plastic strain feeds the tension
history, and E·ε̃_t = 7.24 MPa = 2.4 f_t. At the last converged step (927), ω_t = 0.99847 while the law still carries
(1 − ω_t)·E·ε̃_t = 11 kPa (0.37 % of f_t). The cut on the plastic flow had switched on at ω_t ≥ 0.998 (step 925),
two steps before the failure, with the law far from exhausted. The elastic tension under the cut and the law's 11 kPa
gave the lateral stress two roots, and Newton cycled between them.

**D1a′: one test for "tension-dead".** A point is tension-dead (`tensionExhausted`) when ω_t ≥ omegaDead AND either
the committed law residual (1 − ω_t)·σ_t,max ≤ (1 − omegaDead)·f_t (at the root of (1 − ω)D = σ_law that residual is
σ_law itself, so the test is exact and cheap) or ω_t sits at the cap OMEGA_MAX (see the cap clause below). Until then
the ordinary return runs, as under `-noDead`, which completes V2. Once it holds:
- the cut on the plastic flow switches on;
- the point carries **no nominal tension**;
- its tension-side tangent is the OMEGA_TAN_FLOOR alone, with dω_t not linearized;
- ω_t keeps following the law (no floor: a floor at OMEGA_MAX left 1e-6·σ̄ of tension that grows with strain);
- IMPL-EX does the same: the explicit stress has zero tension and the secant uses the floor.

**Zero dead tension fixes an older stall (G6).** Before it, a dead point carried (1 − ω_t)·σ̄⁺ ≈ 1e-6·σ̄ of tension
against a 1e-6·E tangent. The all-tensile side of the residual was nonzero but flat, the root sat within about 1e-9 of
the kink, and Newton jumped across it (a 6-iteration limit cycle on the G6 plane-stress quad cycle). Base reproduces the
stall with nothing but `-deadThreshold 0.9993 / 0.9995 / 0.9999`; it is not caused by the new test, which only made dead
points die later and the stall more common (G6 lch sweep: base 14/16, D1a′ without the fix 9/16, with it **16/16**).

**D1b, built properly and rejected.** The first D1b prototype (`hardening = false` at dead points) returned to the
ultimate surface: backbone 0.006 vs 1.224. The second one froze κ_p on the CURRENT surface in the window between ω_t ≥
omegaDead and exhaustion (a zero scale on the R4 increment, so the regular, vertex and nested returns and the consistent
tangent all froze together). It completed V2 and stopped the κ_p growth, but **tension damage stalled**: CDPM2 advances
ω_t only while the equivalent strain of σ̄ grows, and a perfectly plastic return on a frozen surface holds σ̄ fixed.
Uniaxial tension stopped at ω_t = 0.99813 carrying 0.121 MPa (4 % f_t) out to 10× the strain; the SolidShell softening
band ended at 0.498 of a 1.497 peak (the gate is < 25 %). Base kept σ̄ growing through its elastic cut, D1a′ through
hardening; any window treatment must let σ̄ grow.

**The return at large κ_p: a round-off floor.** Under D1a′ the SolidShell softening band (`test_softening_band_sms_completes`)
failed at step 1330: κ_p grows until exhaustion (2.7e4 there; q_h2 = 1 + H_p(κ_p − 1) ≈ 275) and the hardening return's
absolute 1e-11 tests on R3 (the yield function, terms of size q_h2² ≈ 7.5e4) and R4 (terms of size 1 + κ_p) asked for
better than machine precision. Eight captured failing calls: four were trials sitting ON the surface (f_tr = 2.9e-11 =
2 ULP of q_h2²) read as plastic; four were plastic Newtons stalled at that noise. The fix is a floor, max(tol, 16 ε × scale),
on R3 (scale q_h2²) and R4 (scale 1 + κ_p), and on the two absolute gates further down the chain (the honesty gate on
f_after, F_TOL_HONEST, and the nested fallback's R3 acceptance, NESTED_RES_TOL). It takes over only above κ_p ≈ 5e3 (R3)
and 2.8e3 (R4): the oracle fixture regenerates byte-identical and every replay record at ordinary κ_p replays unchanged.
The same floor resolves the C4 knife-edge recorded in WP-295 (`deterministic` Tier-1 refused scattered step sizes in
0.30–1.00): Tier-1 now integrates the whole scan, to a fully open crack (σ_xx 0.021 MPa, ω_t 0.999999 at 0.8).

**The cap clause.** With the large-κ_p returns converging, the formerly failing replay records returned κ_p 1.5e6–2.3e7
and σ̄ up to 4.9e5 MPa with ω_t at the cap 1 − 1e-6, so (1 − ω_t)·σ̄ left up to 0.49 MPa (23 % f_t) of nominal tension.
The residual test can never fire there: at the cap (1 − ω_t)·σ_t,max = 1e-6·σ_t,max, which exceeds (1 − omegaDead)·f_t
whenever σ̄ > ~2e3 f_t. A capped ω_t means the law wants more damage than the cap represents, so it now counts as
exhausted.

| Gate | P1 (ω_t floor at 0.998) | D1a | D1b (κ_p frozen, current surface) | **D1a′ (final)** |
|---|---|---|---|---|
| V2, Newton (both bricks) | completes | fails at 928 | completes | **completes** |
| V2, NewtonLineSearch (both bricks) | fails 926 | fails 927 | completes | **completes** |
| G6 plane-stress lch sweep (8 lch × Tier-1/`-implex`) | — | — | — | **16/16** (base 14/16) |
| `test_explicit_backbone_matches_oracle` (law at lch = 1) | 0.0009 vs 1.224 | pass | pass | **pass** |
| SolidShell softening band (SMS) | — | — | runs, band does not soften (0.498 / 1.497) | **pass** |
| kernel self-check (incl. D6c: dead steps carry no tension, tangent = FD + floor) | nominal off 0.11 | pass | — | **ALL PASS** |
| oracle fixture | — | — | — | **byte-identical** |
| libmmt replay records | — | — | — | 16 of 28 move, all at ω_t = OMEGA_MAX; the 7 recorded failures now converge |

The `dead` material response ([tension-dead, crushed] by the kernel's own tests) lets tests stop on the material's
definition instead of re-deriving it; `p3_eta_gate`'s PV4 probe moved to a live point (its old point is now dead).

## 5. Out of scope

- **Directional (per-crack) tension damage.** The scalar ω_t removes tension in directions that never cracked (§1.1). A
  fixed or multi-crack tension law is a larger change to the damage model and its energy calibration.
- **Compression softening by lateral cracking.** PV27 does not crush (7.93 MPa = the steel plateau, test 6.35): the
  compressive strut is not weakened by the transverse tension (MCFT / Vecchio β). Related, not addressed here.
- **NewtonLineSearch on the V2 deck**: fixed by WP-299 (it failed at 927 under base and every earlier variant).
- **The deterministic piece count at large κ_p** (follow-up): n = ceil(f_tr / subIncrC) reads f in q_h2²-sized units, so at
  κ_p ~ 3e4 every plastic step splits into the cap of 64 pieces. It converges, but costs (the SMS band runs 18 s vs 7 s on
  base). A scale-aware count changes the map for every hardened point, so it is its own change.
- **`-implex` with `-deadThreshold 0.9993`** fails G6 at lch 70 (step 21) on a LIVE point (ω_t 0.999299) at IMPL-EX
  saturation; base fails the same deck one step later. Separate issue.
- T-05 / #1234 (extreme single-step tension trials) and #1191 / #1058 (tangent accuracy) stay with their own issues.

## 6. Implementation sketch

1. WP-A (D1): prototype D1a and D1b, compare them on the gates, keep one, in `damagedUpdate`/`damagedTangent` and the oracle
   (`tests/_testbed/concrete3d_ref.py`), which mirrors the kernel and must change with it. Gates: the V2 pins flip, the two
   oracle gates of §1.2 hold, G_f/G_c and FD tangents hold; re-record replays if dead-point records move.
2. WP-B (D2–D4): `Params::shearRet{Beta0,W0}`; `State::crackN`, set where ε̃_t,max increases (the eigenvector of the
   largest tensile principal of σ̄); the block after the nominal recomposition in `damagedUpdate` and in `implexExplicit`;
   the tangent terms in `damagedTangent` and `implexSecantTangent`; the parser option; serialization; replay format; tests
   G2–G4; study-repo runs for G5.
