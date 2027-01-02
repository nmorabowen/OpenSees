---
title: "LadrunoConcrete3D — user guide (API + modeling guidance)"
project: Ladruno
type: user guide
status: SHIPPED — `nDMaterial LadrunoConcrete3D` (classTag 33017) is callable from Tcl/Python on `ladruno` (kernel g++-verified through P3b analytic damaged tangent; wrapper verified on Zone-A CI). ALL dimensional views ship (3D + PlaneStrain/AxiSymmetric/PlateFiber/PlaneStress, #299); cyclic temper + robustness tiers deferred. For the full theory/architecture/usage/quirks reference see LadrunoConcrete3D_guide.
related:
  - "[[LadrunoConcrete3D_guide]]"          # the COMPLETE four-part reference
  - "[[LadrunoConcrete3D_dev_handoff]]"   # the implementer's brief
  - "[[31_ladruno_concrete3d_adr]]"
  - "[[19_ladruno_rc_shell_adr]]"          # LadrunoRCConcrete (shell/MCFT sibling)
updated: 2027-01-01
---

# LadrunoConcrete3D — user guide (short)

> [!info] This is the short API spec. The **complete reference** (theory · architecture · usage ·
> quirks) is **[[LadrunoConcrete3D_guide]]**.

> [!warning] Not released for design (2027-01-01)
> "Shipped" below means that the code is there and tested as code. Against structural tests the material is good where cracking
> governs, and **too strong where concrete crushes or is confined**: by 9 to 25 % in most cases (columns: small slices only), and by up to
> 72 % in one-element panels that crush beside open cracks. That is the unsafe side. Read §1.1 first.

> [!success] Build status (2026-06-19) — SHIPPED
> `nDMaterial LadrunoConcrete3D` (classTag 33017) is **callable from Tcl and Python** on `ladruno`. The
> C++ kernel is g++ byte-verified against the numpy oracle through the analytic damaged tangent (P3b),
> and the wrapper is verified end-to-end on Zone-A CI (full build + an openseespy stdBrick battery).
> **ALL dimensional views ship** — 3D + the Phase-2 reduced PlaneStrain / AxiSymmetric / PlateFiber /
> PlaneStress (one `dim`-mode class, reached via the element's `getCopy(type)`; finite-strain via
> `nDMaterial LogStrain`). The robustness tiers **`-implex`** (Tier-2 IMPL-EX) and **`-eta`** (Duvaut–
> Lions viscoplastic, **Tier-1 only** — `β=dt/(η+dt)` off `ops_Dt`, `η=0` or `dt≤0` ⇒ inviscid) both
> ship; the **cyclic** path ships too — the full CDPM2 `β_c`, monotone (no-heal) damage, and the
> `-ctTemper` compression→tension temper. **Tier-3 (explicit dynamics)** marches straight through
> softening with no global tangent (§6b). The **confined-fiber view** (`getCopy("BeamFiber")`, consumed
> by `NDFiberSection3d`, `-hoop`/`-hoopFy`) ships too (#381) — `-eta`/`-implex` are INERT there (Tier-1
> implicit only in that view). Still deferred: the `-eta`+`-implex` combination.

## 1. What it is, and when to use it

`LadrunoConcrete3D` is a **CDPM2-grade** (Grassl et al. 2013) 3D **solid** concrete model:
effective-stress **Menétrey–Willam plasticity** (smooth 3-invariant surface with Lode dependence and
a compression cap) + **dual scalar damage** (tension/compression). It is the model to reach for when
**confinement, triaxiality, and loading-path generality** matter.

**Choose it over the alternatives when:**

| Need | Use |
|---|---|
| Solid continuum with varying triaxiality. Confined columns, joints and deep beams are what it was written for. Small slices of columns come out too strong so far (§1.1); joints and deep beams have not been compared with tests | **`LadrunoConcrete3D`** (this) |
| In-plane RC walls / shells, MCFT membrane shear | `LadrunoRCConcrete` (33015) — the shell sibling, with its own limits ([[LadrunoRCConcrete_guide]] §17.1) |
| Robust general 3D concrete, calibrated-band confinement (`p/fc ≲ 0.2`), already good | `ASDConcrete3D` (upstream) |

vs **ASDConcrete3D**: ASD captures confinement *emergently* (calibrated band, ≈Mander ±5% to
`p/fc=0.2`) but is single-meridian, capless, with no dilation knob. `LadrunoConcrete3D` makes
confinement **constitutive** — the **ductility measure** is the mechanism generalization of Mander's
pressure→ductility law, so it extrapolates across triaxiality and high confinement.

### 1.1 Where it stands against tests (2027-01-01)

**Not released for design.** It is usable for monotonic loading of members governed by cracking, with every run checked for
force balance.

| Case | Governed by | Model / test |
|---|---|---|
| Notched beam, Kormeling & Reinhardt | cracking | 1.39 kN, test 1.24 to 1.56 |
| Beam 5 of Leonhardt & Walther, first peak | diagonal cracking | 1.06; 1.14 with `-implex` |
| Panels PV19 and PV20 | cracking and steel | 0.93 and 1.03 |
| Beam C3 (Vecchio & Shim), at the deflection of the test's peak | bending with crushing | **1.10**, still rising |
| Beam B1 (Vecchio & Shim), at the deflection of the test's peak | shear with crushing | **1.15**, still rising |
| Panel PV27 | crushing of the concrete | **1.25**, the concrete never crushes |
| Panels PV25 and PV23 (compressed as well as sheared) | crushing beside open cracks | **1.61 and 1.72**, one element |
| Columns 2A1-1, 4B3-19 and 4D6-24 (Sheikh & Uzumeri) | confinement | **1.09 to 1.12**, small slices of the columns |

Engines `4b82b4f8b` (notched beam, PV19, PV20, PV27), `fc7702e4f` (beams) and `3116cf9d8` (PV23, PV25, columns); the law is the same in
all three. Coarse meshes. In the beams the balance was checked at every step, so the excess does not come from the solver; part of
it may come from the model of the beams. The full columns have not been run yet with the inputs used in the slices.

**Known errors**

- **A strut beside an open crack crushes too late or not at all.** While the crack stays open or keeps opening, the strut peaked at
  1.3 to 6 times `fc` in one-element checks, and in the worst of them it had not crushed at a strain of 8e-3. The elastic stress
  across the open crack delays or prevents the compressive damage. If the crack is released, the strut crushes at `fc`.
- **Cracking does not weaken a compression strut** with the default `-tcTemper proj`. With `none`, the literal CDPM2, it
  weakens it far too much: PV20 loses nearly all its load.
- **Slices of confined columns are too strong.** With the stiffness taken from a code formula, the excess is there before the cover
  spalls. Its cause is not known.
- **A lower `ft` makes confined concrete stronger,** because the friction of the surface follows `fc/ft`. Against the triaxial tests of
  Imran & Pantazopoulou (`fc` 47.4 MPa) at pressures of 2 to 9 MPa, the strength is 3 to 4 % high with `ft` = 0.10 `fc` and 9 to 15 %
  high with `ft` = 0.074 `fc`. So a cautious `ft` is not on the safe side here.
- **Cracks close too early on reversal:** after opening to a strain of 1.5e-4, 3e-4 and 1e-3, the stress at zero strain is
  already 1.3, 5.2 and 22.8 MPa of compression.
- **An open crack carries no shear** once it is wide (50 times the cracking strain), unless it is compressed.
- **Plain compression is refused at some step sizes** (#1234); the run then stops.

**Do not use it for**

- walls, panels or beams whose web or compression zone crushes, unless the result is only an upper estimate;
- the strength of confined columns;
- cyclic loading, although that path runs (§5);
- `-implex` under `DisplacementControl`; impose the displacement with a load pattern instead;
- `-eta` to add strength at high rates.

**If you use it:** test on force (`NormUnbalance` or `NormDispAndUnbalance`); cut a refused step by 0.6 and allow 100
iterations; compare `-implex` with an implicit run at first cracking, where it was up to 8 % off.

## 2. Command

```tcl
nDMaterial LadrunoConcrete3D $tag $E $nu $fc $ft $Gf $Gc  \
    <-e $e | -kupfer $fccRatio>                           \
    <-Df $Df>  <-As $As>  <-rho $rho>                     \
    <-hardening $qh0 $Hp>                                 \
    <-ductility $Ah $Bh $Ch $Dh>                          \
    <-lch $lch>  <-autoRegularization>  <-implex | -implexControl $tol $tmin>  <-eta $eta>
```
`E ν fc ft Gf Gc` are **positional and required**; `fc`, `ft` are **positive magnitudes** (the model
uses **compression-negative** internally). `-autoRegularization` pulls the crack-band length from the
parent element (mesh-objective); otherwise `-lch` sets it (default 1.0). `-implex` engages the Tier-2
IMPL-EX algorithm (SPD-secant robustness); `-eta` engages Duvaut–Lions viscoplastic relaxation,
**Tier-1 only** — both read the analysis time increment (`ops_Dt`), so they need a transient or
uniform-pseudo-time analysis, and `-eta` is a no-op (`η=0`/`dt≤0` ⇒ inviscid) under `-implex` or in the
confined-fiber (`BeamFiber`) view. The parser warns in the first case; the second prints one warning per material
tag when a fiber section asks for the view (WP-315), and the same warning covers `-implex` / `-implexControl`,
which that view also ignores.

## 3. Parameters & defaults

| Param | Meaning | Default |
|---|---|---|
| `E, nu` | Young's modulus, Poisson's ratio (positional) | required (`E>0`, `0≤ν<0.5`) |
| `fc, ft` | uniaxial compressive / tensile strength, **positive** (positional) | required (`0<ft<fc`) |
| `Gf, Gc` | tensile / compressive fracture energy, crack-band (positional) | required (`>0`) |
| `-e` | deviatoric eccentricity, **∈ (0.5, 1] (hard convexity bound)** | derived from `-kupfer` |
| `-kupfer` | equibiaxial/uniaxial strength ratio `fcc/fc` (sets `e`) | 1.16 (Kupfer → `e≈0.52`) |
| `-Df` | dilatancy (non-associated flow); `<1` realistic, `=1` max | 0.85 |
| `-As` | softening ductility (`x_s` in compression); `≥1` | 2.0 |
| `-rho` | mass density | 0 |
| `-hardening qh0 Hp` | initial yield fraction `qh0`; hardening modulus `Hp` | 0.3, 0.01 |
| `-ductility Ah Bh Ch Dh` | confinement-ductility (Eq.33) — **calibrate from peak strains** | 0.08, 0.003, 2.0, 1e-6 |
| `-lch` / `-autoRegularization` | crack-band length: fixed / from the element | 1.0 / off |
| `-implex` | Tier-2 IMPL-EX robustness (degraded-elastic SPD secant; reads `ops_Dt`) | off (Tier-1) |
| `-eta` | Duvaut–Lions viscoplastic relaxation time `η`, **Tier-1 only** (`β=dt/(η+dt)`; reads `ops_Dt`; inert — with a warning — under `-implex` and in the `BeamFiber` view). It relaxes the **effective** stress only: damage follows that stress without delay, so `-eta` does not add tensile energy (WP-315) | 0 (inviscid) |
| `-implexControl tol tmin` | IMPL-EX (implies `-implex`) that refuses a trial whose damage error exceeds `tol` while `abs(dt) >= tmin*abs(dt0)`, for a rising and a falling load factor (WP-315). With `tmin` > 0, step cuts end the refusals when `dt` shrinks with the step (a transient, or `LoadControl` with an imposed displacement, `sp`) and one step has already been committed. In the first step `tmin` has no effect, because `dt0` is taken again from every trial until a step commits: a cut helps there only by bringing the error itself under `tol`, so start with a small step. Under `DisplacementControl` or arc-length past the peak `dt` is d(lambda), which does not shrink with the step, so neither a cut nor `tmin` is guaranteed to end them, and a deck that used to finish with the tolerance exceeded can now stop there: impose the displacement with `LoadControl`, or use plain `-implex` (quirk ADR-93, "`-implexControl` under `DisplacementControl` walls") | off |
| `-subIncr deterministic\|adaptive\|refuse` | return-map sub-incrementation: always `n=ceil(f_tr/0.3)` pieces + a failure ladder, the failure-driven halving path (**default changed** to `deterministic`; `adaptive` reproduces the earlier stresses at the material point; since the F2 port (apeGmsh #2621) its tangent, and the deterministic mode's adaptive rescue's, is the chain-rule tangent over the pieces actually integrated, so analyses that iterate on it — global Newton, plane-stress / fibre condensation — can take different paths and refusals), or `refuse` = the direct return only, a failure cuts the global step (opt-in; unusable on 3D crack-band models with embedded rebar) | `deterministic` |
| `-deadThreshold` / `-noDead` | committed damage `[0.99, 1)` at which a point is treated as dead (tensile part of the effective stress carried elastically, crushed point frozen); `-noDead` disables | 0.998 |

**Calibration notes:**
- `e` is a *validation* target, not a fit knob — leave it derived from `-kupfer` (1.16) unless you have
  measured biaxial data; it lands at the canonical `e≈0.52`.
- `-ductility` parameters set the **absolute peak strain and its growth with confinement**; the
  literature defaults give the right *trend* but recalibrate `Ah/Bh/Ch/Dh` to your concrete's measured
  peak strains. Keep `Hp` small (large `Hp` can make the hardening non-monotone).
- `-Gf`/`-Gc` (P2) are crack-band-regularized → results are **mesh-objective in dissipated energy**, up to a size limit.
  In tension the limit is `lch = E Gf/ft²` (333 mm for `E` 30000, `ft` 3, `Gf` 0.1). A larger element dissipates more
  than `Gf`: 1.25x at 500 mm, 1.8x at 1000 mm, 6.9x at 4000 mm. In compression the limit is the lower end of the
  calibrated `Gc/lch` table. The material prints one warning per tag, with `lch`, the limit and the over-dissipation;
  the response is not changed (WP-315). It reports the first element found above the limit, not the worst: compare the
  largest element with the printed limit.
- **The limit and these ratios assume `lch` = element size.** An element of size `h` dissipates `h/lch` times what the
  law gives at `lch`. Without `-lch` or `-autoRegularization`, `lch` is 1.0 in the model's length unit: 1 m in Pa-m, where a
  0.1 m brick of the concrete above dissipates 0.18 `Gf`, and a finer mesh makes it less. A wrong fixed `-lch` below the limit is not detected.
  In a zero-length section `-autoRegularization` finds no size and `lch` stays the `-lch` value.
- **Units:** any consistent set works. The plane-stress condensation tolerance scales with `ft` (WP-315; before, a
  Pa-m model could refuse a cracked point that the same model in MPa-mm accepted).

## 4. Solver requirement — READ THIS

The consistent tangent is **non-symmetric** (non-associated flow + the spectral return). You **must
use an unsymmetric solver**:
```tcl
system UmfPack           ;# or FullGeneral
```
A symmetric solver (`ProfileSPD`, `BandSPD`, `Mumps` symmetric) will **silently mis-solve** — there is
no runtime *enforcement*, but the parser **prints a warning at material creation**. This holds even at
`Df=1` (associated). (The future IMPL-EX tier is SPD ⇒ a symmetric solver will be fine there.)

## 5. What you get — shipped vs deferred

- **Shipped (v1):** the full **monotonic** response — pre-peak plasticity, the triaxial **strength
  envelope** (Kupfer biaxial, confined `fcc(σ₃)`), **confinement-dependent ductility**, **the peak +
  tension/compression softening + automatic unilateral recovery**, crack-band-regularized — with the
  **analytic damaged tangent** (Tier-1 implicit). Effective-stress plasticity is monotonic; the peak and
  softening are the **damage** part. **All dimensional views** — 3D + PlaneStrain / AxiSymmetric /
  PlateFiber / PlaneStress (the element picks one via `getCopy(type)`) + the **finite-strain view via
  `nDMaterial LogStrain`** (validated — `element LadrunoBrick … <logTag> -geom finite`; isotropic ⇒
  `σ(QF)=Qσ(F)Qᵀ` EXACT under arbitrary rotation, no co-rotating-internal-variable caveat). (PlaneStress/
  PlateFiber enforce σ_zz=0 by a nested ε_zz Newton + static condensation; unconfined plane-STRESS
  post-peak softening is snap-backy → robust pre-peak / confined.)
  Compression uses the **full CDPM2 `β_c` (Eq.50)** — a state-dependent factor (`≈ f_t/(f_c√(1+2D_f²))`
  in uniaxial compression) on the plastic part of the compressive-damage driver — so the post-peak
  **compression response is markedly more DUCTILE** than a `β_c=1` model (calibrate `G_c` to your
  measured compression softening accordingly).
- **Robustness tiers (P3, shipped):** **`-implex`** (Tier-2 IMPL-EX — explicit extrapolated stress +
  degraded-elastic SPD secant; for transient / uniform LoadControl, NOT softening + DisplacementControl)
  and **`-eta`** (Duvaut–Lions viscoplastic relaxation `σ̄=(1−β)σ̄_tr+β σ̄_inv`, `β=dt/(η+dt)`; `η=0` or
  `dt≤0` ⇒ inviscid, byte-identical to Tier-1 — NOT the elastic `β→0` limit). Both read `ops_Dt`.
  **`-eta` is Tier-1 only** — inert (with a parser warning) under `-implex` (the IMPL-EX implicit solve
  stays inviscid; the composition is deferred) and inert (with a warning, once per tag) in the confined-fiber
  (`BeamFiber`) view, which always runs Tier-1 implicit regardless of `-implex`/`-eta`. `-eta` has no
  `Parameter` hook. The Tier-3 explicit demo runs the same kernel with no global tangent.
- **Cyclic (shipped as code, not usable for results yet, §1.1):** the full CDPM2 `β_c` (Eq.50), **monotone no-heal damage** (`ω` driven by the
  running-max history so an elastic unload follows the degraded secant `(1−ω)σ̄` and does NOT heal), and
  **`-ctTemper {none|alphat|proj}`** — the compression→tension damage-coupling temper (`none` = literal
  CDPM2; `alphat`/`proj` restore tensile strength after a compression excursion).
- **Tier-3 explicit dynamics (shipped — see §6b):** the same kernel runs with no global tangent, so an
  explicit integrator (`CentralDifferenceLadruno` / `ExplicitBathe`) marches through softening with no
  unsymmetric solver and no step-cutting.
- **Confined-fiber view (shipped, #381):** the P5a "Mander by mechanism" hoop-spring condensation has a
  C++ view (`getCopy("BeamFiber")`, order-3 `{00,01,02}`), consumed by stock `NDFiberSection3d`, with
  `-hoop $K <-hoopFy $fy>`. Runs Tier-1 implicit only — `-implex`/`-eta` are inert there (see above).
- **Deferred:** the `-eta` + `-implex` combined mode.

**Refusals (read this before trusting a run).** A local return that cannot integrate a step is REFUSED, under every tier
including `-implex` and explicit integrators (it used to fall back silently to the elastic trial and commit it). Elements that
forward the return code cut the step; a host that discards it (vanilla `stdBrick`) is stopped at commit and the model must be
restarted from the last checkpoint. The deterministic sub-incrementation is discontinuous at its piece-count boundaries (0.4-2 % of the
effective stress; the dense ladder switching in tension near first cracking that review 3 of #877 found is fixed, ADR-31 section 17), and a dead (fully cracked or crushed) point carries its tensile effective stress elastically instead of flowing
(see `LadrunoConcrete3D_guide.md` §17b).

## 6. Worked example skeleton

```python
import openseespy.opensees as ops
ops.model("basic", "-ndm", 3, "-ndf", 3)
# ... 8 nodes of a brick + restraints ...
ops.nDMaterial("LadrunoConcrete3D", 1, 30000.0, 0.2, 30.0, 3.0, 0.1, 5.0,  # E nu fc ft Gf Gc
               "-Df", 0.85, "-autoRegularization")
ops.element("stdBrick", 1, 1,2,3,4,5,6,7,8, 1)   # or LadrunoBrick / SSPbrick
ops.system("FullGeneral")          # REQUIRED — unsymmetric tangent (or UmfPack)
ops.constraints("Transformation"); ops.numberer("RCM")
ops.test("NormDispIncr", 1.0e-8, 100); ops.algorithm("Newton")
ops.integrator("DisplacementControl", 2, 1, d)   # drive a face; step-CUT past the softening peak
ops.analysis("Static")
```
Notes: **unconfined softening is snap-backy** on a single implicit element — drive with **adaptive
step-cutting** (halve the increment on a failed `analyze`), use a confined cell, or an arc-length /
indirect-control integrator. Compression hardens through its pre-peak range so plain fixed-step
DisplacementControl reaches `−fc` fine; tension reaches its limit point at once (onset `ε0=ft/E`).

## 6b. Tier-3 — explicit dynamics (softening with no global tangent)

An **explicit** integrator never forms or factorizes a global tangent, so the non-symmetric/indefinite
damaged tangent is irrelevant and there is **no limit point to track** — a displacement-driven boundary
makes the response kinematically controlled. The material kernel already runs with `doTangent=false`; you
just need element **mass** (`-rho`) and an explicit time-stepper. Pair with `CentralDifferenceLadruno`
(leap-frog) or `ExplicitBathe` (Noh–Bathe composite).

```python
import openseespy.opensees as ops
ops.model("basic", "-ndm", 3, "-ndf", 3)
# ... 8 nodes of a unit brick + 1/8-symmetry restraints; driven face = nodes 2,3,6,7 ...
ops.nDMaterial("LadrunoConcrete3D", 1, 30000.0, 0.2, 30.0, 3.0, 0.1, 5.0, "-rho", 2.4)  # -rho => mass
ops.element("stdBrick", 1, 1,2,3,4,5,6,7,8, 1)

# prescribe the driven-face axial displacement u_x(t) = rate * t (support motion)
rate = 0.03 / (2000 * 0.003)               # reach eps=0.03 over nsteps*dt
ops.timeSeries("Linear", 1)                # factor(t) = t
ops.pattern("Plain", 1, 1)
for n in (2, 3, 6, 7):
    ops.sp(n, 1, rate)
ops.rayleigh(20.0, 0.0, 0.0, 0.0)          # light MASS-proportional damping (stays tangent-free)

ops.constraints("Transformation"); ops.numberer("Plain")
ops.system("Diagonal")                     # NO global tangent is ever formed/factorized
ops.test("NormDispIncr", 1.0e-12, 1); ops.algorithm("Linear")
ops.integrator("CentralDifferenceLadruno") # or  ops.integrator("ExplicitBathe", 0.54)
ops.analysis("Transient")
for _ in range(2000):
    ops.analyze(1, 0.003)                  # dt ~ 0.35 x the CFL limit le/c_d (c_d=sqrt((K+4G/3)/rho))
```
The gauss stress rises elastically, peaks at `~ft`, then softens (`ω_t→~1`) along the same backbone the
Tier-1 implicit run produces — but reached by forward time-marching, with **no unsymmetric solver and no
step-cutting**. Keep loading slow (here ~hundreds of wave transits over the run) so the response tracks
the quasi-static backbone; a small mass-proportional `rayleigh` settles the lateral (Poisson) ringing.
Validated in `tests/test_ladrunoConcrete3D_element.py` (the "Tier-3 EXPLICIT-DYNAMICS" section) under both
fork steppers, including the contrast that a fixed-step implicit Newton **stalls** at the limit point
where the explicit run completes.

## 7. Recorders

Per-Gauss-point via the element's `material` response — `stress`, `strain`, `tangent`,
`effectiveStress` (the undamaged `σ̄`, record alongside `stress` to see the damage knock-down),
`damage` (`[ω_t, ω_c]`), `kappaP`, `plasticStrain`:
```python
ops.eleResponse(eleTag, "material", gp, "damage")     # -> [omega_t, omega_c]
```

---

**Provenance:** constitutive law pinned to Grassl et al. 2013 (CDPM2, arXiv:1307.6998), verified by a
numpy oracle (`tests/_testbed/concrete3d_ref.py`) and two adversarial review rounds. See
[[LadrunoConcrete3D_dev_handoff]] for the implementation brief and [[31_ladruno_concrete3d_adr]] for
the decision record.
