---
title: "LadrunoQuad & LadrunoCST — 2D Plane Continuum Elements"
project: Ladruno
type: reference / user guide
status: v1 shipped (ADR 25 Phase 1 std/bbar + Phase 2 ssp + crack-band lch + Tier-A damage; 2D linear kinematics); LadrunoQuad -type AxiSymmetric (std|bbar, WP-294 G21, draft PR #1281). LadrunoQuad 33007, LadrunoCST 33008
element: "element LadrunoQuad / element LadrunoCST"
classTag: 33007 (LadrunoQuad), 33008 (LadrunoCST)
related:
  - "[[25_ladruno_plane_elements_adr]]"
  - "[[26_ladruno_plane_frontier_adr]]"
  - "[[ladruno_continuum_elements_guide]]"
  - "[[09_ladruno_brick]]"
  - "[[solid_transformation_wrapper]]"
  - "[[LEDGER_implementations]]"
tags:
  - guide
  - element
  - plane-stress
  - plane-strain
  - axisymmetric
  - quad
  - cst
  - triangle
  - bbar
  - ssp
  - crack-band
  - 2d-continuum
updated: 2026-12-11
---

# LadrunoQuad & LadrunoCST — 2D plane continuum elements

`element LadrunoQuad` (classTag **33007**) is a unified **4-node bilinear** plane
(plane-stress / plane-strain) continuum element — the 2D sibling of
[[09_ladruno_brick|LadrunoBrick]], where the **formulation is a parameter, not a
class**: one element name spans standard displacement, B-bar, and stabilized
single-point. `element LadrunoCST` (classTag **33008**) is its **thin 3-node
constant-strain-triangle** sibling: `std` only (a 1-point triangle is
rank-sufficient — there is nothing to stabilize), shipped as the baseline /
triangular-mesh fallback / future E-FEM carrier. Since WP-294 (gap G21 of the
LadrunoHS gap assessment) `LadrunoQuad` also has an **axisymmetric** mode,
`-type AxiSymmetric` (x = r, y = z, hoop strain u_r/r, `std` and `bbar`), §4.1.

Both shipped **small-strain, geometrically linear** in v1 (ADR 25 Phase 1/2) and
are careful ports of the upstream plane elements that reduce to them bit-for-bit
(table below). Since ADR 70 both also carry an **updated-Lagrangian `-geom
finite`** axis (std|bbar on the quad, std on the CST; PlaneStrain only, over a
`FiniteStrainND2DMaterial` such as `LogStrain2D`) — see
[[70_ladruno_plane_finite_triangles_adr]]. NOTE the CST-finite caveat: element-
level F-bar is a no-op on the constant-strain T3, so it locks volumetrically
near incompressibility (honest baseline). `LadrunoLST` (T6, ADR 70 P3) adds
the quadratic triangle — but std-only: element-level F-bar/B-bar was REFUTED
on the T6 at P3 (rank-deficient, 2 conformal zero-energy modes); the
triangle volumetric cure is ADR 70 P4. Near-incompressible plane problems
should use the quad `bbar` lanes.

| Ladruno | `-formulation` | reduces to (upstream) | to |
|---|---|---|---|
| `LadrunoQuad` | `std` | `FourNodeQuad` (cmd `quad`) | ~1e-9 |
| `LadrunoQuad` | `bbar` | `ConstantPressureVolumeQuad` | (mean-dilatation) |
| `LadrunoQuad` | `ssp` | `SSPquad` (UWelements) | ~1e-6 |
| `LadrunoCST` | (std) | `Tri31` | ~1e-9 |

This is the single user/developer reference: **theory** (kinematics, the three
formulations, the crack-band length), **capabilities** (the option grammar),
**modeling guidance** (which formulation, plane-stress vs strain, mass, softening,
initial strain), **implementation**, **validation**, and **use cases**. The design
record is [[25_ladruno_plane_elements_adr|ADR 25]] (basic port) with the
research/contribution frontier in [[26_ladruno_plane_frontier_adr|ADR 26]]. For
choosing *between* continuum elements see [[ladruno_continuum_elements_guide]].

> [!important] CST is honestly low-value — reach for it deliberately
> A plain constant-strain triangle **volumetric-locks** (it cannot represent the
> isochoric modes a near-incompressible material needs) and **mesh-biases
> localization**. Use `LadrunoCST` for triangular-mesh regions you can't avoid, as
> a coarse baseline, or as the E-FEM carrier — not as a workhorse. For real 2D
> work prefer `LadrunoQuad` (quads) or `BezierTri6` (quadratic triangle). See
> [[26_ladruno_plane_frontier_adr]] §CST.

---

## 1. Theory

### 1.1 Kinematics — the shared small-strain core

Both elements work in a `ndm = 2, ndf = 2` model (the parser **refuses** anything
else). DOFs are the in-plane translations `(u_x, u_y)` at each node — 8 for the
quad, 6 for the CST. The strain is the engineering Voigt triple
`ε = [ε_xx, ε_yy, γ_xy]ᵀ = B u`, the stress `σ = [σ_xx, σ_yy, τ_xy]ᵀ` comes from the
assigned `nDMaterial`, and the element assembles

```
residual   P = ∫ Bᵀ σ dV − f_body − f_pressure − Q       (getResistingForce)
tangent    K = ∫ Bᵀ D B dV                                (getTangentStiff,  D = material tangent)
```

over the integration rule. **Quad** uses the standard `2×2` Gauss rule (4 points)
for `std`/`bbar` and a **single centroid** evaluation for `ssp`. **CST** uses one
centroid point (the strain is constant over the element — the defining CST
property). `dV = detJ · w · t`, with `t` the out-of-plane **thickness** (`-thick`,
default 1.0).

### 1.2 The three quad formulations

**`std` — standard displacement (default).** Full `2×2` Gauss, bilinear shape
functions, `B` straight from the shape-function gradients. Reduces to upstream
`FourNodeQuad`. The honest default; **volumetric-locks** as `ν → 0.5` in plane
strain and bends stiffly on coarse meshes.

**`bbar` — mean-dilatation B-bar (plane strain only).** The dilatational part of
`B` is replaced by its element average, curing volumetric locking while preserving
constant-strain completeness (the patch test still passes). The 2D dilatation
factor is **½** (not the brick's ⅓): for node `a`,

```
c_x = ½(b̄_x − b_x),   c_y = ½(b̄_y − b_y)        (b̄ = element-mean gradient)
B(ε_xx) row:  [ b_x + c_x ,  c_y ]
B(ε_yy) row:  [ c_x ,  b_y + c_y ]
B(γ_xy) row:  [ b_y ,  b_x ]                       (shear unchanged)
```

`bbar` is **refused with `-type PlaneStress`** at the parser — volumetric locking is
a plane-strain / incompressible phenomenon, so B-bar there is meaningless.

**`ssp` — stabilized single-point.** A verbatim port of `UWelements/SSPquad::GetStab`:
the material is evaluated **once** at the centroid (`K = 4 J₀ t · Mᵀ C M`), and a
statically-condensed **hourglass stabilization** `K_stab` — built from the
**initial** material tangent, so it is geometry-fixed and computed once in
`setDomain` — suppresses the spurious mode. `ssp` does not lock, in shear or in
volume, and is the cheapest quad for nonlinear / explicit work (one material point
instead of four). It is not exact on coarse meshes: too flexible in bending with one or
two elements through the depth, and too strong at an undrained collapse load, largely
because `K_stab` stays elastic and takes more load as the ground deforms (numbers in §3).
It is not the 2D twin of `LadrunoBrick -formulation ssp`: the brick condenses its bending
modes and is exact in pure bending with one element, while this one assumes a
volume-preserving hourglass strain, so one element bends with the modulus G instead of
E/(1 − ν²). That is how upstream `SSPquad` is formulated, not a porting error (it gives the
same numbers).

**`eas` — enhanced assumed strain.** Simo–Rifai Q1/E4, the 2D analogue of the brick's
EAS (ADR 25 Phase 3, #542). Available for `PlaneStrain` and `PlaneStress` with small
strain; refused under `AxiSymmetric` and `-geom finite`. It is the accurate choice for
coarse bending (§3). Not verified here as a soil element: use `bbar` there.

### 1.3 CST — the constant-strain triangle

`LadrunoCST` has linear (area-coordinate) shape functions, so `B` is **constant**
over the element and the single centroid point is exact. There is **no formulation
axis** — `bbar`/`ssp`/`eas` would have nothing to average or stabilize on a
rank-sufficient 1-point triangle. It reduces to upstream `Tri31`.

### 1.4 Crack-band characteristic length

Both override `getCharacteristicLength()` so a regularized softening material
(ASDConcrete crack-band, Lemaitre, …) gets a **geometry-true** length, not the
base class's edge-distance default:

```
LadrunoQuad:  lch = √A          (A = ∫ detJ dξ — the true element area)
LadrunoCST:   lch = √(2A)       (matches the BezierTri6 triangle convention)
```

Exposed as the `charLength` response (§7) and consumed automatically by crack-band
materials for mesh-objective dissipation.

### 1.5 Tier-A damage-scaled stabilization (ssp + softening)

Because the `ssp` `K_stab` is built from the **elastic** initial tangent, a fully
cracked element would keep spurious elastic hourglass control. Tier-A degrades it:

```
K_stab,eff = s · K_stab,elastic,   s = max(floor, 1 − ω),   floor = 1e-4 (C1; was 0.01)
ω = max( ω_centroid(trial),  ω_shadow(committed) )
ω_shadow = max over the 4 Gauss points of [ reported damage,  secant loss 1 − σ·ε/(ε·C0·ε) ]
```

`ω_centroid` is the cached `"damage"` response of the centroid material. **`ω_shadow`**
(Ladruno C1, 2026-09-26) comes from 4 *shadow* copies of the material, driven at commit
with the full bilinear strain at the 2×2 Gauss points (they never enter the residual;
monotone, serialized max). The secant term is only taken where the point reports
damage > 1 % (ASDConcrete3D's `damage` is `1 − y/q`, which leaves out its plastic part).
Materials with no damage channel get no shadows and `s = 1`, so elastic/J2 are
**unchanged** and keep the one-evaluation ssp cost. Fires only for `ssp`.

> [!warning] Why centroid damage was not enough (C1 diagnosis, K&R notched beam)
> Pre-C1 (`s = max(0.01, 1 − ω_centroid)`), the `ssp` tail of the Kormeling–Reinhardt
> beam plateaued at 0.32 kN (LadrunoConcrete3D) / 0.36 kN (ASDConcrete3D) at 0.8 mm on the
> coarse mesh; `std` gives ~0.1 kN. The `hourglass` response (`[s, ω, d·f_stab, d·f_phys]`;
> `Σ d·f / u_load` is exactly the load at equilibrium) split the 0.32 kN tail into
> 0.20 kN **stabilization** + 0.12 kN physical. 95 % of the stabilization work (floor 1e-4 run) sat in the
> **three undamaged top-row elements under the load point** (s = 1, ω = 0): the last
> ligament bends in the element's hourglass mode, the centroid sits on the neutral axis
> and never cracks, and the elastic hourglass spring acts as an uncrackable hinge. The
> fully cracked band itself contributed < 0.01 kN. Lowering the floor alone (0.01 → 1e-4)
> only moved the coarse tail to 0.27 kN. Sampling ω at the Gauss points (where std sees
> the crack) removes the hinge.

Escapes (all per element): `-hgDamage centroid` (pre-C1 sampling), `-hourglassFloor $f`
(`f ∈ [0, 1]`; `1` = stock `SSPquad`, no degradation), `-hgLegacy` (= `-hgDamage centroid
-hourglassFloor 0.01`, the pre-C1 element bit-for-bit).

**K&R gate (validation repo `02_plane_strain/kormeling_reinhardt_3pb`, `ssp`, dλ = 0.5 µm,
this build; LadrunoConcrete3D with `--implex`):**

| material / mesh | peak [kN] | P at 0.8 mm [kN] (pre-C1) | energy to 1 mm [J] (to 0.8 mm) |
|---|---|---|---|
| LadrunoConcrete3D coarse | 1.368 | **0.072** (0.322) | 0.371 (0.361) |
| LadrunoConcrete3D medium | 1.449 | **0.091** (0.283, old build) | 0.435 (0.421) |
| LadrunoConcrete3D fine | 1.390 | 0.076 | 0.397 (0.385) |
| ASDConcrete3D coarse | 1.523 (1.616) | **0.077** (0.355) | 0.399 (0.387) |
| ASDConcrete3D medium | 1.590 (1.712) | **0.104** (0.330) | n/a: stalls at 0.82 mm (0.455) |
| ASDConcrete3D fine | 1.523 (1.552) | 0.085 | 0.430 (0.416) |
| LadrunoConcrete3D coarse `std` (reference) | 1.378 | 0.116 | 0.430 |

Peak spread over the three meshes: 5.8 % (LadrunoConcrete3D), 4.3 % (ASD; 9.8 % pre-C1). Energy: coarse / medium within -7 / +10 % of the fine mesh for both materials, but the max-min spread is 16 % (CDPM2: 10 %); medium is the high one. ASD medium does not converge past 0.82 mm (ASD's secant tangent; the pre-C1 run diverged at 0.89 mm, README finding 5); it needs `--max-iter 100` to pass 0.63 mm.

This mirrors [[09_ladruno_brick|LadrunoBrick]]'s Tier-A, **which still uses the centroid
probe and the 0.01 floor** — the same hinge is expected in brick crack bands (not measured).

---

## 2. Capabilities — the option grammar

```
element LadrunoQuad $tag $n1 $n2 $n3 $n4 $matTag
        [-formulation {std | bbar | ssp | eas}]      # default std
        [-type {PlaneStrain | PlaneStress | AxiSymmetric}]   # default PlaneStrain
        [-thick $t] [-rho $r] [-body $bx $by] [-pressure $p]
        [-hourglassFloor $f] [-hgDamage {gauss | centroid}] [-hgLegacy]   # ssp Tier-A (§1.5)

element LadrunoCST  $tag $n1 $n2 $n3 $matTag
        [-type {PlaneStrain | PlaneStress}]
        [-thick $t] [-rho $r] [-body $bx $by] [-pressure $p]
```

| Token | Meaning | Default |
|---|---|---|
| `$n1..n4` / `$n1..n3` | corner nodes, **CCW**, each `ndf = 2` | — |
| `$matTag` | an `nDMaterial` that supports the requested view (`getCopy("PlaneStrain"/"PlaneStress"/"AxiSymmetric")`; AxiSymmetric needs a 4-component view) | — |
| `-formulation` | quad only: `std`/`bbar`/`ssp`/`eas` | `std` |
| `-type` | `PlaneStrain`, `PlaneStress` or (quad only) `AxiSymmetric` (alias `AxiSymmetric2D`; §4.1) | `PlaneStrain` |
| `-thick $t` | out-of-plane thickness; under `AxiSymmetric` the subtended angle θ in **radians** (1 = per radian, 2π = the full ring) | `1.0` |
| `-rho $r` | mass density override (else the material's `getRho()`) | `0.0` |
| `-body $bx $by` | constant body-force per unit volume | `0, 0` |
| `-pressure $p` | uniform edge pressure (consistent nodal load) | `0.0` |
| `-hourglassFloor $f` | ssp: floor of the Tier-A multiplier `s` (`1` = stock SSPquad) | `1e-4` |
| `-hgDamage` | ssp: where ω is sampled — `gauss` (centroid + 4 shadow GPs) or `centroid` (pre-C1) | `gauss` |
| `-hgLegacy` | ssp: the pre-C1 Tier-A (`centroid`, floor 0.01) | off |

The model **must** be `ndm 2, ndf 2`; nodes must carry exactly 2 DOFs or
`setDomain` refuses. `bbar` + `PlaneStress` is refused. Under
`-type AxiSymmetric`, `ssp`, `eas`, `-geom finite` and `-bulkViscosity` are refused,
each with its reason (§4.1). A material that refuses its copy refuses the element:
the command fails and the interpreter lives on (before WP-294 the constructor
called `exit(-1)`). Unknown
options are **warn-and-ignore** (permissive OpenSees style) — watch for a typo'd
flag silently building a default element. Build nodes CCW so `detJ > 0` (see §6).

---

## 3. Choosing the formulation (quad)

| Situation | Use | Why |
|---|---|---|
| Compressible material, fine mesh, no collapse load | **`std`** | the honest baseline; reduces to FourNodeQuad; locks as `ν → 0.5` and is stiff in coarse bending |
| Near-incompressible plane strain (`ν → 0.5`, J2 plasticity, undrained soil) | **`bbar`** | `std` locks; `ssp` does not, but overestimates collapse loads on coarse meshes |
| Coarse bending-dominated mesh | **`eas`** | exact in pure bending with one element through the depth; `ssp` needs four (4 % too flexible with four, 19 % with two, ν = 0.3) |
| Explicit run or expensive material, when no strength or collapse load is read from it | **`ssp`** | **one** material eval/element instead of four; for a strength use `bbar` |
| Softening / crack-band concrete | **`ssp`** (+ a crack-band material) | single-point + Tier-A damage-scaled `lch` handshake |
| You need a triangle | `LadrunoCST` or `BezierTri6` | CST locks/biases — prefer `BezierTri6` if you can |

`bbar` and `ssp` both relieve volumetric locking, and `ssp` is cheaper. For a **collapse
load or any strength result use `bbar`** and refine the mesh. Measured (WP-317):

- **Undrained strip footing** (smooth, rigid, half width 1 m, domain 5 x 4 m; `LadrunoHS`
  soft clay through `FluidSolidPorous`; su 35.8 kPa from one sealed element of the same
  material; exact factor 5.14), load over su at 2 / 4 / 8 elements per half width. At a
  settlement of 1 m: `bbar` 5.86 / 5.50 / 5.32 and flat, that is 14 / 7 / 3.5 % too high;
  `ssp` 9.10 / 7.36 / 6.46 and still rising. At 0.3 m, before su is fully mobilised: `bbar`
  5.49 / 5.14 / 4.96, `ssp` 6.85 / 5.96 / 5.47. `std` carries 64 / 31 / 15 % more than
  `bbar` at 0.1 m and stopped before 0.3 m. Both `bbar` and `ssp` err on the unsafe side;
  only `bbar` reaches a collapse load.
- **Elastic cantilever under pure bending** (length 8, depth 1, plane strain, ν = 0.3,
  square elements), tip deflection over the exact value at 1 / 2 / 4 elements through the
  depth: `eas` 1.00 / 1.00 / 1.00, `bbar` 1.43 / 1.08 / 1.02, `ssp` 2.86 / 1.19 / 1.04,
  `std` 0.64 / 0.87 / 0.97. For `ssp` the ratio is 1/(1 − (1 + ν)/(2n²)) with n elements,
  whatever their length: 2.0 at ν = 0 and 3.9 at ν = 0.49 with one element. A wall or slab
  one `ssp` element thick is two to four times too flexible, and nothing says so. `bbar`
  depends on the element shape: with one element, 2.29 when it is half as long as high and
  0.57 when it is twice as long. `eas` is 1.00 at every shape tested (rectangles).
  `LadrunoBrick -formulation ssp` and `SSPbrick` are also exact in this test.

---

## 4. Plane stress, plane strain, axisymmetric

`-type` selects the material view via `material->getCopy(type)`, so the **material**
enforces the constraint (`σ_zz = 0` for plane stress; `ε_zz = 0` for plane strain) —
the element is view-agnostic. Make sure the assigned `nDMaterial` actually offers
the requested view (`ElasticIsotropic`, J2, ASDConcrete plane views, …); a material
that returns 0 for `getCopy("PlaneStrain")` refuses the element (the command fails;
WP-294).

- **Plane strain** — long prismatic bodies (dams, tunnels, retaining walls, a slice
  of a long structure). The locking regime; reach for `bbar`.
- **Plane stress** — thin in-plane-loaded plates / shear walls / membranes. No
  volumetric locking, so `bbar` is disallowed; use `std`, `eas` or `ssp`.
- **Axisymmetric** — bodies of revolution under axisymmetric loads: triaxial
  cells, circular footings and piles, shafts, tanks (§4.1).

### 4.1 Axisymmetric (`-type AxiSymmetric`, quad only; WP-294 G21)

Kinematics: x = r (radius), y = z (axis), axis at r = 0. At each of the 2x2
Gauss points $r_g = \sum N_a r_a$, $dV = \theta\, r_g \det J\, w$ with θ = `-thick`
(radians; default 1, so forces and masses are **per radian**), and

$$\boldsymbol\varepsilon = [\varepsilon_{rr}, \varepsilon_{zz}, \varepsilon_{\theta\theta}, \gamma_{rz}]
 = [\partial_r u_r,\ \partial_z u_z,\ u_r/r,\ \partial_z u_r + \partial_r u_z]$$

in the order of the material's `AxiSymmetric` view `[11, 22, 33, 12]` (11 = r,
22 = z, 33 = θ, engineering shear). `bbar` is the mean dilatation over the
**three** normal strains: $b_a = [\partial_r N_a + N_a/r,\ \partial_z N_a]$, its
r-weighted element mean $\bar b_a$, and rows rr, zz, θθ get $(\bar b_a - b_a)/3$
(not the planar 1/2). Sources: the standard axisymmetric displacement element
(Zienkiewicz, Taylor & Zhu, *The Finite Element Method: its Basis and Fundamentals*,
axisymmetric analysis); B-bar after Hughes (1980).

- **Materials:** any `nDMaterial` with a 4-component `AxiSymmetric` view:
  `ElasticIsotropic`, `J2Plasticity` (J2AxiSymm), `LadrunoJ2`, `LadrunoHS` /
  `LadrunoHSSmall`, `LadrunoConcrete3D`, `InitStrain`, `StagedStrain`. A material
  with no such view refuses the element (`PM4Sand`, 2D plane-strain only; a
  `LadrunoHS -vertical 3`, whose 2D copies WP-282 refuses: use `-vertical 2`, the
  axis is y).
- **Lanes:** `std` and `bbar` (use `bbar` near incompressibility: at ν = 0.4999 the
  Lamé cylinder error is 0.50 with `std`, 2.7e-4 with `bbar`). `ssp` and `eas`
  (planar hourglass / enhanced modes), `-geom finite` (no hoop stretch in the 2x2 F)
  and `-bulkViscosity` (no v_r/r term) are refused at parse.
- **Loads are per θ.** A nodal load is the ring load integrated over θ: a traction
  t on a radial segment $r_1 \to r_2$ gives $t(r_2-r_1)(2r_1+r_2)/6$ and
  $t(r_2-r_1)(r_1+2r_2)/6$; on a vertical side at radius R, $t R\,\Delta z/2$ per end.
  `-body` and `eleLoad -selfWeight` are integrated with the r-weighted dV.
  `-pressure p` is the r-weighted edge integral, **times θ**:
  $F_i \mathrel{+}= p\theta(\Delta z, -\Delta r)(2r_i + r_j)/6$, $F_j \mathrel{+}= p\theta(\Delta z, -\Delta r)(r_i + 2r_j)/6$
  per CCW edge. (The planar `-pressure` carries no thickness factor, #1400; the upstream
  FourNodeQuad convention; the axisymmetric one does, like every other
  axisymmetric force.)
- **Axis:** fix u_r = 0 on nodes at r = 0 (nothing does it for you). Nodes must have
  r ≥ 0: a node at r < 0 prints a warning when the element is created and every
  analysis step fails. So do a Gauss point at r ≤ 0 (every node on the axis) and,
  under `bbar`, a non-positive r-weighted volume (clockwise nodes: the mean dilatation
  is undefined; its stiffness is zero and never cached as the initial one). The warning
  comes from `setDomain` only: the update may run on worker threads and prints nothing.
  `std` on clockwise nodes runs with a negative stiffness, as the planar element does.
- **Dynamics:** lumped mass with the r-weighted dV (total ρθ∫r dA). A
  `UniformExcitation` along the axis (dof 2) runs; along r (dof 1) it is the Fourier
  n = 1 mode, not axisymmetric, and is refused: a warning, and the step fails (the
  pattern ignores the element's return code, so the refusal is carried to
  `update()`; quirk `WP-294-uniform-excitation-ignores-the-element-refusal`).
- **Staging and initial stress:** `updateMaterialStage` and `setParameter` reach every
  Gauss point (forwarded as for the planar types); under `AxiSymmetric` `K0y` writes
  σ_rr and σ_θθ (both tested).
- **Responses:** `stress` / `strain` give 16 values, [rr, zz, θθ, rz] per Gauss point
  (XML tags `sigma11 sigma22 sigma33 sigma12`, `eps11 eps22 eps33 eps12`);
  `stressPlaneStrain` is refused (there is no out-of-plane stress; the hoop stress is
  component 3 of `stress`).
- **Threads, database:** the element update stays re-entrant (WP-107), and
  `planeType` 3 rides the existing slot of the 18-double wire, so a database
  restore keeps the mode; `recvSelf` refuses a plane type outside 1..3.
- Not available: the axisymmetric 3-node triangle (`LadrunoCST` refuses the type, #1398), and a
  fallback through the material's 3D view for materials without a 4-component view (#1399).

**`LadrunoLST -type AxiSymmetric`** (#1398) is the same interface on the 6-node triangle, `std`
and small strain only: same strains, materials, θ, loads, refusals and responses (12 values:
4 per Gauss point). Prefer it for collapse loads. What differs from the quad:

- **Three Gauss points for the stiffness and the stresses, six for the weight and the mass.**
  At failure each stress point adds one condition on the volume strain, and a mesh has about
  4 unknowns per triangle. In plane strain the volume strain is linear, so any rule gives 3
  conditions; the hoop term u_r/r is not a polynomial, so here six points give 6 and the mesh
  is too stiff. A round footing on clay then carries 26, 12 and 10 % more than with three, on
  4, 8 and 16 cells (6, 3 and 1 % at 20° of friction and dilation; numpy programs of the #1398
  review). The weight and the mass need the higher degree and carry no stress.
- **Fix u_r = 0 on every node of the axis, midside nodes included.** No Gauss point lies on
  the axis, so a free midside node gives no error, only a slightly wrong stress at the axis (up
  to 0.8 % on coarse elastic meshes, fading with refinement; 11 % for a corner). The element
  checks it: when a node at r = 0 moves by more than 1e-6 of the element's largest displacement,
  the step fails and a message names the node. A penalty constraint passes.
- **Geostatic stress is not exact in the elements on the axis**, because the two rules differ:
  σ_zz is off by 0.75 % of γH there with 8 cells over the height and 0.4 % with 16, and by less
  than 0.03 % elsewhere.
- Clockwise nodes, or a midside node far off its edge, are refused like a node at r < 0.
- Lumped (HRZ) mass, positive at every node; `-pressure` is exact on curved edges, times θ.

---

## 5. Cross-cutting modeling

### 5.1 Mass & explicit dynamics
`getMass()` builds a **lumped diagonal** mass (shape-function-weighted), **not** the
consistent mass upstream `FourNodeQuad` uses. Total mass is conserved and the
diagonal form is `DiagonalSOE`-safe for explicit central-difference. Density comes
from `-rho` or the material's `getRho()`; zero density ⇒ zero mass matrix.
**Consequence:** "reduces to FourNodeQuad" holds for **statics** (stiffness /
stress / force) — the dynamic mass differs by design. For `ssp` the lumped mass
uses the SSP `J₀ + J₁ξ + J₂η` weights. Under `AxiSymmetric` the lumped mass uses
the r-weighted dV: the total is ρθ∫r dA (§4.1).

### 5.2 Near-incompressibility
Use `bbar` (plane strain); `ssp` does not lock either, with the limits of §3. `std` plane-strain displacements stiffen
sharply as `ν → 0.5`; the validation suite pins `bbar` strictly more flexible than
`std` at `ν = 0.4999`.

### 5.3 Softening / concrete
Use `ssp` with a crack-band material. The `lch = √A` handshake (§1.4) makes
dissipation mesh-objective; Tier-A (§1.5) keeps hourglass control as the element
cracks. CST softening is **not recommended** (mesh-biased localization).

### 5.4 Initial strain / prestrain — at the *material* level
**Neither element has an element-level initial-strain option** (no `-initStrain`;
they feed the full `B u` straight to `setTrialStrain`). Apply prestrain / eigenstrain
by **wrapping the `nDMaterial`**:

- **`InitStrainNDMaterial`** — a constant initial strain `ε₀` subtracted inside the
  material. Now **dimension-general** (`PlaneStrain` / `AxiSymmetric` views were
  added in the fork, [[LEDGER_implementations]] / PR #222), so it composes with
  these plane elements in 2D, not just 3D.
- **`StagedStrain`** (classTag 33014, [[project_initdefgrad_staged]]) — stress-free
  staged activation (`ε_rel = ε − ε₀`, auto-captured at activation), and it composes
  with `InitStrain` for a prestrained-and-staged member.

```python
ops.nDMaterial('ElasticIsotropic', 1, E, nu)
ops.nDMaterial('InitStrain', 2, 1, eps0_xx, eps0_yy, eps0_xy)   # wrap with ε₀ (2D-general)
ops.element('LadrunoQuad', 1, 1,2,3,4, 2, '-type', 'PlaneStrain')
```

### 5.5 Recording
Per-element `force`, per-Gauss-point `stresses`/`strains`, `charLength`, and the
per-point `material`/`integrPoint` response (§7).

---

## 6. Gotchas & limits

- **Node ordering must be CCW** (`detJ > 0`). `shapeFunction()` does **not** guard
  `detJ ≤ 0` (matching upstream `Tri31`/`FourNodeQuad`): a clockwise or degenerate
  element silently produces a wrong (possibly indefinite) stiffness. `getCharacteristicLength`
  *does* guard a non-positive area and falls back. If a model won't converge on a
  triangular/quad patch, check winding first.
- **`bbar` is plane-strain or axisymmetric only**; `eas` is for `PlaneStrain` and `PlaneStress` with
  small strain only (the rest is refused at parse).
- **`FluidSolidPorous` works under `-type PlaneStrain` only**: it has no plane-stress or
  axisymmetric copy, so there is no axisymmetric undrained route with effective stresses
  ([[210_ladruno_hs_plan]], "Undrained and consolidation routes").
- **CST has no formulation axis** — passing `-formulation` to `LadrunoCST` is a
  warn-and-ignored unknown option (the parser has no such flag).
- **Mass is lumped, not consistent** (§5.1) — a dynamic cross-check against
  `FourNodeQuad` will differ.
- **`-geom finite` is PlaneStrain-only** (the volume weight omits the
  plane-stress thickness stretch) and needs a `FiniteStrainND2DMaterial`;
  `-geom corot` is still deferred (§8).
- **Material must support the requested plane view** or the element is refused
  (the command fails; before WP-294 a refused copy called `exit(-1)` and killed the
  interpreter).
- **AxiSymmetric** (§4.1): fix u_r on the axis yourself; nodes at r ≥ 0; nodal loads
  are per θ (r-weighted); `-pressure` scales with θ while the planar one does not;
  `ssp`/`eas`/`-geom finite`/`-bulkViscosity` are refused; a radial
  `UniformExcitation` fails the step. `displaySelf` mode 3 draws σ_θθ (the material's
  third component), not τ_xy.
- **`LadrunoQuad`/`CST`/`LST` propagate ANY nonzero `setTrialStrain` code** — `update()`
  sums them (`ret += theMaterial[i]->setTrialStrain(eps)`) and the EAS path tests
  `!= 0` — so a material refusal cuts the step here, whereas `LadrunoBrick` acts only
  on the sentinel `LADRUNO_MATERIAL_REFUSED` (ADR-33/34, so ASDConcrete3D's negative
  "best-state" codes do not fail a step) and `SSPquad` discards the code entirely.
  Half the plane elements in the tree discard it — the full audited table (52 elements) is **Element refusal roster** in `LEDGER_quirks.md`.
  At **commit** time no element propagates anything: `Domain::commit()` drops every
  `commitState()` return, so under `-implex` `LadrunoSANISAND` declares the refusal
  out of band and `Domain::commit()` aborts the commit (WP-99).

---

## 7. Diagnostics & responses

`eleResponse $tag <name>` / `recorder Element -ele $tag -<name>`:

| Response | Aliases | Size (Quad / CST) | Meaning |
|---|---|---|---|
| `force` | `forces` | 8 / 6 | element resisting force vector |
| `stresses` | `stress` | 12 / 3 | per-GP stress `[σxx,σyy,τxy]` (Quad: 4 GP; `ssp` mirrors the centroid to all 4) |
| `strains` | `strain` | 12 / 3 | per-GP strain (same layout) |
| `stress` / `strain` under `-type AxiSymmetric` | | 16 | per-GP `[rr, zz, θθ, rz]` (4 GP), with XML component tags; `stressPlaneStrain` is refused (§4.1) |
| `charLength` | `characteristicLength` | 1 | crack-band length (`√A` quad, `√(2A)` CST) |
| `material $i …` | `integrPoint $i …` | — | forward to integration-point `i`'s material response (`ssp` always uses point 1) |

`setParameter "pressure" $p` (live edge-pressure update) and per-point
`material $i <param>` are supported for parametric studies.

---

## 8. Deferred / not-yet-built

| Feature | Status |
|---|---|
| `-geom finite` (finite strain) | **SHIPPED** (ADR 70 P1 quad std\|bbar w/ 2D F-bar power **½**; P2 CST std) via the shared `LadrunoFiniteStrain2DKernel` |
| `-geom corot` (large rotation / small strain) | deferred — 2D EICR seam (`SolidTransformation2DCorot`, ADR 25 P4) |
| `-formulation eas` (Simo–Rifai Q1/E4) | **SHIPPED** (ADR 25 P3, #542): `PlaneStrain` / `PlaneStress`, small strain |
| `LogStrain2D` finite-strain material adaptor (`33016`) | **SHIPPED** (#536) — the `setTrialF` seam `-geom finite` drives |
| Gradient-damage / phase-field localization (T1/T2) | research frontier — [[26_ladruno_plane_frontier_adr]] |
| Element-level `-initStrain` | not planned — use `InitStrainNDMaterial` / `StagedStrain` (§5.4) |
| Axisymmetric triangles (`-type AxiSymmetric`) | `LadrunoLST` shipped (#1398, §4.1); `LadrunoCST` follow-up, same issue |
| Axisymmetric `ssp` / `eas` / `-geom finite` / `-bulkViscosity` | refused at parse; each needs its own hoop-term derivation |
| Axisymmetric through the material's 3D view (materials without a 4-component view, e.g. PM4Sand) | follow-up, #1399; today refused |

---

## 9. Implementation map

| Concern | Where |
|---|---|
| Elements | `SRC/element/ladrunoPlane/LadrunoQuad.{cpp,h}`, `LadrunoCST.{cpp,h}` |
| Parsers | `OPS_LadrunoQuad.cpp`, `OPS_LadrunoCST.cpp` (flag-based; reject `bbar`+PlaneStress, `eas`/`ssp`+AxiSymmetric, non-2D models) |
| Shape fns / `B` | `shapeFunction()` (bilinear quad / linear CST), `formB()` (quad std/bbar), `computeShapeBar()` (quad B-bar mean gradients) |
| SSP | `computeSSP()` (port of `SSPquad::GetStab`: `J₀/J₁/J₂`, centroid `Mmem`, condensed `Kstab` from the **initial** tangent) — built once in `setDomain` |
| Crack-band | `getCharacteristicLength()` (`√A` / `√(2A)`); `damageScale()` reads the cached `"damage"` probe (ssp) |
| Residual / tangent | `getResistingForce` (`∫Bᵀσ` − body − pressure − Q), `getTangentStiff` (`∫BᵀDB`), `getInitialStiff` (cached `*Ki`) |
| Mass / loads | `getMass` (lumped), `addLoad` (`SelfWeight`), `setPressureLoadAtNodes` (consistent edge pressure) |
| AxiSymmetric (WP-294 G21) | `planeType == 3`; `gaussRadius`, `computeShapeBarAxi`, `formBaxi`, `updateAxi`, `formAxiK`, `formAxiP`, `formAxiMass`, `setPressureLoadAtNodesAxi` (one section at the end of `LadrunoQuad.cpp`); refusals in `OPS_LadrunoQuad.cpp`; `constructedOK()` replaces the constructor's `exit(-1)` |
| Serialization | `sendSelf`/`recvSelf` carry tag/thickness/body/pressure/rho/formulation/planeType + Rayleigh + material tags; SSP state & `B` recomputed in `setDomain` on receive (the cached damage probe is dropped in `recvSelf` so it can't dangle) |
| Plumbing | `classTags.h` (33007 / 33008), `FEM_ObjectBrokerAllClasses.cpp`, `OpenSeesElementCommands.cpp`, CMake — see [[LEDGER_vanilla_files]] |

---

## 10. Validation

Zone-A battery `tests/test_ladrunoPlane_element.py`:

- **Headline reductions:** `std` ↔ `FourNodeQuad` (plane strain + plane stress,
  ~1e-9 disp/stress/force); `LadrunoCST` ↔ `Tri31`; default formulation == `std`.
- **`ssp` ↔ `SSPquad`** to ~1e-6 across `ν ∈ {0, 0.3, 0.45, 0.499}` plane strain +
  plane stress (the stabilization is the validated quantity — patch/rank can't
  prove it, the cross-check can).
- **Rank / zero-energy:** quad (`std`, `bbar`, `ssp`) and CST each have exactly 3
  rigid-body modes — no spurious mechanisms.
- **Volumetric-locking relief:** at `ν = 0.4999`, `bbar` is strictly more flexible
  than `std`.
- **Constant-stress patch** (`std` + `bbar`): every Gauss point reports the
  closed-form uniaxial stress (B-bar preserves completeness).
- **Crack-band `lch`:** `√(a·b)` for a stretched quad, `√(p·q)` for a right-triangle
  CST (≠ min edge).
- **Guards:** `bbar`+PlaneStress refused, `ssp` and `eas` build.

Axisymmetric (`tests/test_wp294_g21_axisym_quad.py`, oracle `tests/_testbed/axiq4_ref.py`,
an independent numpy element; numbers on the WP-294 build):

- **Affine patch** (distorted 3x3 with the axis, u_r = c₁r, u_z = c₄z + d): nodal error
  1.7e-16 / 6.1e-16 (std / bbar), Gauss-point stress = D[c₁, c₄, c₁, 0] to 1.8e-15,
  hoop strain = c₁ to 3e-18; the force-driven twin gives the uniform stress.
- **Measures:** total mass ρθ∫r dA, body force, the closed-form `-pressure` vector,
  `-thick 2π` = 2π × per radian; an axial `UniformExcitation` on a fixed element:
  Σ R_z = ρθ∫r dA a_g to 1e-12 (θ = 1 and 2π).
- **Degenerate geometry:** a clockwise `bbar` element warns at creation, fails every
  update without printing, and its zero initial stiffness is not cached (after
  `setNodeCoord` to a counter-clockwise order it equals a fresh element's).
- **Lamé cylinder** (a = 1, b = 2, n = 16 / 32): u_r(a) error std 6.46e-4 → 1.62e-4,
  bbar 2.46e-4 → 6.16e-5 (order 2.0); ν = 0.4999 bbar 2.71e-4, std 0.504 (locks).
- **Circular footing** (Boussinesq, exact data on the far boundary, n = 16/32/64):
  w(a) error std 1.17e-2 / 3.54e-3 / 1.04e-3, bbar 8.85e-3 / 2.63e-3 / 7.64e-4
  (order 1.8); w(0) 5.4e-4 / 7.5e-4 at n = 64. Equal to the oracle to 1e-14.
- **LadrunoHS drained TXC** (Dense Hostun, soft Bangkok clay, HSsmall; 400 steps):
  one axisymmetric cell and a distorted 2x3 cell against the `stdBrick` path of the
  validation suite: |Δq| ≤ 6.7e-10 q_max, |Δε_v| ≤ 4.5e-12, |Δγᵖ| ≤ 7.2e-12.
- **Consistent tangent** (LadrunoHS, plastic, distorted element): ‖K − K_FD‖/‖K_FD‖
  4.2e-8 / 4.6e-8; staging and `K0y` (σ_rr = σ_θθ = K0 σ_zz), database save/restore
  mid-plastic, 1/2/4 threads bit-identical, responses and XML tags, the radial
  excitation refusal, Tcl parity.

---

## 11. Use cases & recipes

```python
# ── plane-strain, near-incompressible, implicit (dam slice / undrained clay) ──
ops.model('basic', '-ndm', 2, '-ndf', 2)
# ... CCW nodes ...
ops.nDMaterial('ElasticIsotropic', 1, E, 0.49)
ops.element('LadrunoQuad', 1, 1,2,3,4, 1, '-type', 'PlaneStrain', '-formulation', 'bbar')

# ── thin shear wall, plane stress ──
ops.element('LadrunoQuad', 2, 5,6,7,8, 1, '-type', 'PlaneStress', '-thick', 0.2)

# ── nonlinear / softening concrete panel: ssp + crack-band material ──
ops.nDMaterial('ASDConcrete3D', 10, ...)            # a plane view that supports "damage"
ops.element('LadrunoQuad', 3, 9,10,11,12, 10, '-type', 'PlaneStress', '-formulation', 'ssp')
#   → single material eval, √A crack-band lch, Tier-A damage-scaled hourglass

# ── triangular-mesh region (use sparingly) ──
ops.element('LadrunoCST', 4, 13,14,15, 1, '-type', 'PlaneStrain', '-thick', 0.5)

# ── prestrain via the material wrapper (no element flag) ──
ops.nDMaterial('InitStrain', 20, 1, 1.0e-3, 1.0e-3, 0.0)
ops.element('LadrunoQuad', 5, 16,17,18,19, 20, '-type', 'PlaneStrain')

# ── self-weight / body force ──
ops.element('LadrunoQuad', 6, 20,21,22,23, 1, '-body', 0.0, -9.81*rho)

# ── axisymmetric drained triaxial cell (x = r, y = z; one element, r in [0, R]) ──
ops.nDMaterial('LadrunoHS', 30, 37000, 29600, 90000, 0.5, 0.0, 41.0, 14.0, '-sig0', s3)
ops.element('LadrunoQuad', 7, 1,2,3,4, 30, '-type', 'AxiSymmetric', '-formulation', 'bbar')
ops.fix(1, 1, 1); ops.fix(2, 0, 1); ops.fix(4, 1, 0)        # axis u_r = 0, base u_z = 0
ops.load(2, -s3*R*H/2, 0.0); ops.load(3, -s3*R*H/2, 0.0)    # cell pressure on r = R, per radian
# then a displacement (sp) on the top nodes, as for a brick

# ── circular footing of radius a: per-radian consistent nodal loads on the surface ──
# each surface segment r1 -> r2 under q:  F1 = q(r2-r1)(2r1+r2)/6,  F2 = q(r2-r1)(r1+2r2)/6
# fix u_r on the axis nodes; -thick 6.283185307179586 gives full-ring forces instead
```

### apeGmsh
For a 2D mesh, emit `LadrunoQuad` per quad face (`-formulation bbar` for soil and any
near-incompressible plane strain, `ssp` for softening concrete, `eas` for coarse elastic
bending), `LadrunoCST` only where
the mesh is genuinely triangular, passing `-type`, `-thick`, and the resolved
`nDMaterial` tag. For an axisymmetric model pass `-type AxiSymmetric` and give the
loads per radian (r-weighted), §4.1.

---

## 12. References & related
- **[[25_ladruno_plane_elements_adr|ADR 25]]** — the basic-element port (formulations,
  the 2D B-bar/SSP derivations, the geometry-seam plan).
- **[[26_ladruno_plane_frontier_adr|ADR 26]]** — the research frontier (gradient-damage,
  phase-field, VEM, SBFEM, S-FEM) and the honest CST assessment.
- **[[09_ladruno_brick|LadrunoBrick]]** — the 3D sibling these mirror (same
  `-formulation` philosophy, SSP, Tier-A, crack-band `lch`).
- **[[ladruno_continuum_elements_guide]]** — choosing *between* continuum elements
  (Quad / CST / BezierTri6 / BezierTet10 / Brick).
- **[[solid_transformation_wrapper]]** — the corot/finite geometry seam the plane
  elements will consume (ADR 25 P4/P5).
- **Upstream:** `FourNodeQuad` · `ConstantPressureVolumeQuad` · `SSPquad` · `Tri31`.
</content>
