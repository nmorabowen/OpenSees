# WP-232n — verification plan for the FE–MPM seam (232n-V, Round 1)

Status: **proposed** by 232n-V, 2026-12-16, on `wp/232n-mpm-fe-seam` @ `76236b922`. Nothing here has
run. The gate table N0–N13 and its bands are the brief's (`.claude/skills/ladruno-mpm/references/wp-briefs.md`,
"## 232n"), quoted, never widened; this plan only fixes the parameters the brief leaves open, and
says why for each. 232n-V never reads the seam's C++; the oracle (N0) is written in Round 2 from
`tests/mpm_seam_interface.md` alone, and the FE decks use only stock or fork elements through
their documented commands.

Conventions used below:
- Units: kN, m, s, kPa, t/m³; plane strain thickness 1.
- `ppc n` is particles per cell **per axis** (`tests/mpm_interface.md` §5, "`ppc = n` particles per cell per axis"),
  so ppc 2 is 4 particles per cell in 2D and 8 in 3D.
- "Box" is the nmb box, `system Pardiso`; "esmeralda" is `sbatch --exclude=node1,node2,node12,node13`
  with `system UmfPack` (`LADRUNO_MPM_BENCH_SOLVER_A`). Every row names `numberer RCM`.
- Quasi-static rows use `mpm mode quasiStatic` with the user's `LoadControl` (the driver sets Δλ = Δt);
  FE loads are user `Plain` patterns on FE nodes, read on the driver's Δλ = Δt (N-K5).
- Every seam run reads `mpm debug seam` after every step, so N6's first clause is checked on every
  run below, not only on N6's own decks.

## 1. Per-gate parameters

### N2 — patch, 2D plane strain

The brief fixes: "lower half MPM (`linear`, then `bspline2` interior), upper half FE quads, tied at the
interface, uniform pressure p on top, rollers on the sides, quasi-static: σ_yy in every particle and
every FE Gauss point within rel 1e-6 of p. Run twice: FE nodes on grid nodes, and FE nodes offset by
h/3 (non-matching)."

- **Geometry.** Soil x ∈ [0, 4], y ∈ [−2, 0]; FE block x ∈ [0, 4], y ∈ [0, 2]. h = 0.5 (8 × 4 cells
  of soil). The grid is origin (0, −2), cells 8 × 6: two empty cell rows above the interface. I read
  "bspline2 interior" as "the seam lies in the B-spline grid's interior, not on a grid face", so no
  image ghost sits at the seam. The same grid serves `linear`.
- **Materials.** Soil `elastic` E_s = 1.0e5, ν_s = 0.3, ρ = 2.0 (masses feed the cutoff only; no
  gravity). FE `quad … 1.0 PlaneStrain` on `ElasticIsotropic` E_f = 3.0e5, ν_f = 0.2. The two sides
  differ on purpose: same stress, different strains, so a wrong tie shows.
- **Load.** p = 1.0e-3 kPa as consistent nodal forces on the FE top row, `timeSeries Constant`.
  Why so small: with ε ≈ p/M ≈ 1e-8, the particles move u/h ≈ 4e-8, so MPM's own large-deformation
  patch error, which is O(u/h) once the step-start weights move (risk R3), stays below the band.
- **Rollers.** `mpm fix xmin x`, `mpm fix xmax x`, `mpm fix ymin xy`; the FE side nodes `fix … 1 0`.
- **Meshes, the two runs per basis.**
  - *Matching:* FE quads h × h, every interface FE node on a grid node.
  - *Offset:* FE quads h/6 wide × h/2 tall. The interface FE nodes then sit at offsets 0, h/6,
    h/3, h/2, 2h/3 and 5h/6 from the grid nodes, so the offset-h/3 nodes are present. The mesh is
    **nested** on purpose: it contains every grid node (the kinks of the linear hat) and every cell
    centre (the knots of the node-centred quadratic B-spline). Only then does the one-pass
    node-to-grid tie pass a patch test; risk R2 gives the reason and the reported non-nested run.
- **Tie.** `mpm seam iface -nodes <interface FE nodes> -enforce al` (default `-k auto -alpha 1e3`).
  Penalty alone cannot reach 1e-6 (risk R1). The other FE nodes are named in a `-free` row if
  N-K4 counts them as inside the particles (spec question S8).
- **Staging.** 1 load step + 3 hold steps, dt = 1. Each Uzawa update shrinks the gap by about
  E/K ≈ 1e-3, so the error falls from ~5e-4 to below 1e-12 by the last hold step.
- **Analysis.** `constraints Plain`, `test NormUnbalance 1e-14 25` (absolute, ~1e-10 p·h), Newton.
  Particles 128. Runs: 2 bases × 2 meshes = 4, under 10 s each, box.
- **Reference.** The closed form: σ_yy = −p in every particle and FE Gauss point.
- **Measured.** σ_yy from `mpm particleData sig` (every particle) and from `eleResponse <quad>
  stresses` (4 Gauss points × every FE quad), at the last step; the gate is
  max |σ_yy + p| / p ≤ 1e-6. Reported: the same after the load step alone, and σ_xx against
  ν/(1−ν)·σ_yy on each side.
- **Reported, not gated:** the non-nested offset run (FE spacing 2h/3, `linear`) and the matching
  run under default penalty (`-enforce penalty`), the two expected misses of R1 and R2.

### N3 — bar dynamics

The brief fixes: "1D bar, half FE, half MPM, Newmark average acceleration, small Δt: first frequency
within 1 % of the closed form (232f's band). A pulse crossing the seam: reflected energy ≤ 5 % of
incident at h = L/64, and decreasing from L/16 to L/64."

- **Geometry, both legs.** L = 16, MPM on x ∈ [0, 8], FE on x ∈ [8, 16]. The strip is 2 cells high
  (y ∈ [0, 2h]) because a B-spline grid needs at least 2 cells per axis (232i amendment); the
  same height is used for every basis. Grid x ∈ [0, 16 + 2h], so every FE node is inside it
  (spec question S9). E = 100, ν = 0, ρ = 1 on both halves, so c = 10 and the composite bar is
  uniform: the closed form holds exactly.
- **FE half.** `quad … PlaneStrain` with ρ = 1 (FourNodeQuad lumps its mass, matching MPM's lumped
  mass), element size h; every FE node `fix … 0 1` (rollers); the far end x = 16 free. The MPM
  side: `mpm fix xmin x`, `mpm fix ymin y`, `mpm fix ymax y`.
- **Tie.** The two FE nodes at x = 8 in one row, default `-k auto -alpha 1e3 -enforce penalty`;
  the other FE nodes in a `-free` row if N-K4 needs it.
- **Integrator.** `integrator Newmark 0.5 0.25`, `test NormDispIncr 1e-14 30`, Newton.
- **Frequency leg (gate: 1 %).** `gimp`, ppc 2, h = L/32 = 0.5 (64 particles). The first-mode initial
  velocity v = v₀ sin(πx/2L) on particles (`mpm particleVelocity`) and on FE nodes (`setNodeVel …
  -commit`; spec question S10). v₀ = 0.1 h ω₁, so no particle leaves its cell. Δt = T/1000 = 0.0064
  with T = 4L/c = 6.4; 2500 steps (≈ 2.5 periods). Measured: the period from linearly interpolated
  zero crossings of the FE tip node's u_x, averaged over two full periods. Reference:
  T = 4L/c = 6.4, plus a numpy lumped-mass Newmark bar of the same discretisation for the
  discrete gap (as 232f's `bar_discrete`). Runtime under a minute, box.
- **Pulse leg (gate: ≤ 5 % at L/64, decreasing).** Rungs h = L/16, L/32, L/64 (1, 0.5, 0.25). The basis
  is **`bspline2`** for the gate, and `linear` / `gimp` are reported. Why: under `linear` and `gimp`
  at small amplitude, the MPM half is exactly the lumped linear FE bar, so the coupled system is
  a uniform bar with a penalty spring at the seam. Its reflection is ~(ωZ/2K)² ≈ 1e-8, and the
  "decreasing" trend would then be round-off (risk R4).
  - *Initial state:* a right-going Hann pulse of width w = L/4 on x ∈ [3L/16, 7L/16] = [3, 7]:
    u₀ = A·½(1 − cos 2π(x − 3)/w), ε₀ = u₀′, peak strain 1e-4. The particle initial stress is
    σ₀ = E ε₀ (per-particle initial stress, the cases grammar's `particle … s`), and
    v₀ = −c ε₀. The FE half starts at rest.
  - *Δt* = 0.1 h/c, so the step count is 3.125 L/h (200 steps at L/64).
  - *Measured at t_m = 5L/(16c) = 0.5,* when the pulse's tail has just crossed the seam. Reflected
    energy is the left-going characteristic energy in the window x ∈ [L/4, L/2], the only
    region a seam reflection can occupy by t_m: E_ref = Σ_p m_p (v_p + c ε_p)²/4, with
    ε_p = σ_xx,p/E. The initial discrete pulse's own spurious left-going part has reflected off
    x = 0 into [0, L/8] by then, outside the window, and the incident pulse's dispersive tail is
    right-going, so the split excludes it. The incident energy is
    E_inc = Σ_p m_p (v_p − c ε_p)²/4 at t = 0.
  - The gate: E_ref/E_inc ≤ 0.05 at L/64, and the three ratios strictly decrease.
    Reported: the transmitted energy in the FE half and the balance E_ref + E_trans against
    E_inc. Runtime seconds, box.

### N4 — rigid footing, plane strain

The brief fixes: "FE quad footing (E_f = 1e3 E_s), width B, rough tie, on an elastic MPM layer 4B deep
and 10B wide, uniform load: settlement within 5 % of a fine pure-FE model of the same geometry (soil
and footing in FE, h/4) at the finest of B/h = 4, 8, 16; the error does not increase across them.
Reported: the 3D circular footing against Boussinesq's rigid punch, s = P(1 − ν²)/(2aE), as context."

- **Geometry.** B = 2; a half model with the symmetry plane at x = 0 (10B wide = 20 m becomes
  x ∈ [0, 10]); layer y ∈ [−8, 0] (4B). The footing is FE quads on x ∈ [0, 1], y ∈ [0, 0.5], with
  the mesh equal to the grid's h, so the base nodes lie on grid nodes at s = 0. The grid is origin
  (0, −8), cells (10/h) × (8/h + 2): two empty rows above the surface.
- **Materials.** Soil E_s = 1.0e5, ν_s = 0.3, ρ = 2.0 (masses only). Footing E_f = 1.0e8 (= 1e3 E_s),
  ν_f = 0.2, weightless.
- **Basis.** `gimp`, ppc 2: the basis of every footing case (232f / 232j L4 / WP-244), so N4 is the
  elastic precursor of N8 on the same basis.
- **BCs.** `mpm fix xmin x`, `xmax x`, `ymin xy`; FE nodes at x = 0 `fix … 1 0`.
- **Tie.** `mpm seam footing -nodes <base nodes>`, defaults (penalty, `-k auto -alpha 1e3`). The
  default path is tested here, because the 5 % band is far above the penalty error, about
  E/K ≈ 1e-3. The other footing nodes go in a `-free` row if needed.
- **Load.** q = 100 kPa uniform on the footing top (consistent nodal forces). `timeSeries Path`
  0 → 1 over t ∈ [0, 5], then constant. 5 load steps + 5 hold steps, dt = 1. Settlement
  s ≈ q B (1 − ν²)/E_s ≈ 2 mm, so the strain is ~1e-3 and the finite-strain MPM against the
  small-strain FE differ by ~0.1 %.
- **Rungs.** B/h = 4, 8, 16 → h = 0.5, 0.25, 0.125; particles 1 280, 5 120, 20 480.
- **Analysis.** `constraints Plain`, `test NormUnbalance 1e-8 25`, Newton.
- **Measured.** The settlement is −u_y of the FE footing node at (0, 0), at the end of the load
  (step 5). The gate is |s − s_FE|/s_FE ≤ 0.05 at B/h = 16, and the error is non-increasing
  over 4 → 8 → 16. Reported: the change over the 5 hold steps, which should be ≈ 0 (it isolates
  risk R8, a penalty tie force that is not carried between steps).
- **Reference (FE deck, §5).** Soil and footing both quads, the same half domain, BCs and load.
  The footing shares its base nodes with the soil, which is the bonded (rough) limit. The mesh
  is h_FE = B/64 (h/4 of the finest rung), linear static, one step. I also run h_FE = B/16, B/32
  and B/128 before any MPM number, to show the reference has converged: the B/64-to-B/128 change
  must be well below 5 %, or the row is reported as ill-posed.
- **Runtime.** MPM r3 about 2–4 min; FE B/64 (82k quads) under a minute. Box.
- **Variants** used by other rows, with the same geometry:
  - **N4-G** (N6): ρ_s = 2.0, ρ_f = 2.4, g = 9.81, no q. Particle gravity through the case's
    `gravity` with `series linear 5`; FE weight as lumped nodal loads in a `Plain` pattern on a
    `Path` series equal to the host series. 5 ramp + 5 hold steps,
    `test NormUnbalance 1e-9·W 30`.
  - **N4-T** (N10 restart, N12 rows): `Newmark 0.5 0.25`, Δt = 0.005, q ramped over 0.1 s then
    held, 60 steps; the database is saved at step 30.
- **3D context (reported).** A quarter model, a = 1 (B = 2a), layer 8 deep, 10 × 10 in plan,
  `gimp`, h = a/2 (51 200 particles). The footing is a disc of `stdBrick`, 0.5 thick, E_f = 1e3
  E_s, meshed by a concentric square-to-disc map. It is non-matching on purpose, so it is the
  first 3D test of generic seam weights. P = q π a²/4 on the quarter. Reported:
  s / [P(1 − ν²)/(2aE_s)], which should sit below 1, because the layer is finite (4B deep, rigid
  base). Esmeralda, about 15–30 min.

### N5a — embedded wall, plane strain

The brief fixes: "An elastic beam (per unit width) embedded along a vertical line in elastic MPM soil,
horizontal load H at a free head: head displacement within 5 % and maximum moment within 10 % of the
pure-FE reference (the same beam tied by `LadrunoEmbeddedNode` into an FE quad soil, fine mesh), at the
finest of three resolutions."

- **Geometry.** Wall on x = 0, head at the surface y = 0, toe at y = −8 (L_w = 8). The soil box is
  x ∈ [−16, 16], y ∈ [−16, 0] (2 L_w each side and below), full model. The grid has origin
  (−16, −16) and 2 empty rows above. The wall lies on a grid **node line**, the same at every rung
  and in the FE reference.
- **Wall.** `ElasticTimoshenkoBeam` 2D (ndf 3), E_w = 3.0e7, ν_w = 0.2 (G = 1.25e7), t = 0.5 per unit
  width: A = 0.5, I = t³/12 = 1.0417e-2, A_v = 5A/6. The rectangle's shear coefficient is 5/6, where
  N-K10's 0.9 is for the circular pile. Beam nodes at every grid row (spacing h).
- **Soil.** E_s = 5.0e4, ν_s = 0.3, weightless (ρ = 2.0 for masses). `mpm fix xmin x`, `xmax x`,
  `ymin xy`.
- **Basis.** `linear`, ppc 2. With the wall on a node line, each wall node then carries one weight
  of 1, which is the reference's tie. `bspline2` would smear the line over three columns, a
  model-form gap of order h/L inside a 5 % band.
- **Tie.** `mpm seam wall -nodes <wall nodes> -k <K>` with K = 1e3·E_s·h. The **same numeric K**
  is used in the FE reference, so the two sides differ by nothing in the penalty.
- **Load.** H = 100 kN/m in +x at the head, `timeSeries Linear`, 1 step, dt = 1.
  `test NormUnbalance 1e-8 25`.
- **Rungs.** h = L_w/8, L_w/16, L_w/32 = 1, 0.5, 0.25; particles 2 048, 8 192, 32 768. Runtime
  under 3 min in all, box.
- **Measured.** Head u_x (`nodeDisp`). The maximum moment is max |M| over the beam element ends
  (`eleResponse … localForce`, the moment components). Both are at the finest rung; the other
  rungs are reported.
- **Reference (FE deck, §5).** The same wall and box. The soil is `quad … PlaneStrain` at
  h_FE = L_w/128 = 0.0625 (131 072 quads), the beam meshed at h_FE, and each beam node tied by
  `element LadrunoEmbeddedNode <t> <beamNode> -host <quad> -shape <4 weights> -k <K>`.
  K = 1e3·E_s·h_FE, so its penalty error matches the MPM run's relative error. Before any MPM
  number, the same deck runs at h_FE = 1, 0.5, 0.25, 0.125 and 0.0625. If FE at 0.25 is not
  within 5 % / 10 % of FE at 0.0625, the gate cannot be reached by a sound discretisation at
  that rung, and I report it as ill-posed (risk R6), the 232j L3 admission rule's logic.
- Reported alongside: the numpy quadrature-gap diagnostic of risk R5 at all three rungs.

### N5b′ / N5c′ — laterally loaded pile, 3D, beam nodes, matched resolution

The brief fixes: "A 3D elastic `ElasticTimoshenkoBeam` pile (6-DOF nodes; translations tied, rotations
free, the head's twist restrained) on a vertical line in elastic MPM soil, `linear` basis, free head,
lateral head load. The reference at each rung is pure FE at the **same h**: the same pile tied by
`LadrunoEmbeddedNode` into `stdBrick` soil whose mesh is the MPM grid (aligned), so both sides use the
same trilinear tie weights. At **each** of three rungs (h = D, D/2, D/3, pile on a cell-centre line),
head displacement within 10 % and maximum moment within 15 %." N5c′: "the head rotations fixed: head
displacement within 10 % and head moment within 15 % at each rung."

- **Pile and soil: PB-R2's materials, a smaller box.** D = 1.0, L_p = 5 (R2's P5); E_p = 3.0e7,
  ν_p = 0.2 (G = 1.25e7). A = π/4, I_y = I_z = π/64, J = π/32, A_vy = A_vz = 0.9 A (N-K10). Soil
  E_s = 5.0e4, ν_s = 0.3, weightless (ρ = 2.0). H = 100 kN in +x at the head (z = 0).
  - *Why these values.* D = 1 puts the three rungs at h = 1, ½, ⅓, the mesh sizes of the Habitat
    FE pile study (`Plan/phase8/models/n5_pile_fe/`, whose runtimes then carry over). PB-R2's
    materials keep the two campaigns comparable.
  - *Why the box is smaller than PB-R2's.* The SPEC box (20 × 20 × 15) at h = ⅓ is ~1.3 × 10⁶
    particles. N5b′ compares at matched resolution, so it needs no SPEC box.
- **Box.** Half-width W = n_x h/2 with n_x = 2·round(5/h) + 1 (odd, so x = y = 0 is a cell-centre line):
  W = 5.5, 5.25, 5.1667. Depth Z = 10 = 2 L_p. Grid origin (−W, −W, −Z), cells (n_x, n_x, Z/h + 1):
  one empty layer above z = 0, so the head is not on a grid face (spec question S9).
  Particles (ppc 2): 9 680, 70 560, 230 640.
- **Pile nodes.** At every grid z-plane from 0 to −L_p, so the tie weights are ¼ on the four nodes of
  that plane, identical to the FE deck's `-shape 0.25 ×4`.
  `geomTransf Linear 1 1 0 0`. Free head (N5b′): `fix <head> 0 0 0 0 0 1`. Fixed head (N5c′):
  `fix <head> 0 0 0 1 1 1`.
- **BCs.** `mpm fix xmin x`, `xmax x`, `ymin y`, `ymax y`, `zmin xyz`. The FE deck fixes the same
  node sets.
- **Tie.** `mpm seam pile -nodes <pile nodes> -k <K>`, K = 1e3·E_s·h, the same numeric K as the FE
  deck's `LadrunoEmbeddedNode -k`.
- **Analysis.** Quasi-static, 1 step, dt = 1, `timeSeries Linear`, `test NormUnbalance 1e-8 25`,
  Newton, `constraints Plain`.
- **Measured.** Head u_x (`nodeDisp <head> 1`). Maximum moment: max over pile elements and both ends
  of max(|M_y|, |M_z|) from `localForce` (the study's extraction). Head moment (N5c′): element 0,
  end i. Each is compared to the FE deck at the same rung.
- **Reference (FE deck, §5).** The Habitat `pile_fe.tcl`, re-written as a test deck (it is not edited):
  `ElasticTimoshenkoBeam` in place of `elasticBeamColumn`, D = 1, this box, the soil `stdBrick`
  on exactly the MPM grid's node lattice restricted to z ≤ 0, and the ties of the line variant
  (`ring 0`).
- **Runtime.**
  - FE: r1 and r2 on the box in seconds; r3 (28 830 bricks) under 2 min.
  - MPM r1: about 1 min, box.
  - MPM r2: about 10 min, which is borderline, so esmeralda.
  - MPM r3: 230 k particle elements, ~95 k DOF, an estimated 3–6 GB and 15–40 min with UmfPack,
    esmeralda.
  - N5c′ doubles the MPM runs.
- Reported alongside: the numpy quadrature-gap diagnostic (R5) at r1 and r2, and N12's rebuild
  share on N5b′ r2.

### N6 — equilibrium

The brief fixes: "Every step, Σ tie force on the FE side + Σ on the grid side = 0 to rel 1e-10. N4 under
gravity, quasi-static end state: the support reactions balance the FE and particle weight to rel 1e-6."

- **First clause.** It is checked on every step of every seam run above (N2–N5c′, N7, N8, N13) from
  `mpm debug seam`, as |Σ_FE + Σ_grid| / |Σ_FE| ≤ 1e-10 per row. Where |Σ_FE| is at round-off
  relative to the individual tie forces (N7, where every force is ≈ 0), the step is listed as
  degenerate with both sums printed (risk R10); the band is not changed.
- **Second clause.** On N4-G (§N4) at r1, r2 and r3. W = Σ_p m_p g (from `mpm particleData m`) +
  Σ FE nodal weight loads. The reactions are Σ R_y over the grid nodes of the `ymin` face (spec
  question S11) plus every FE SP reaction (`reactions`, `nodeReaction`). The gate is
  |Σ R_y − W|/W ≤ 1e-6 at the last hold step. This clause does not read the seam's own debug
  output, so SEAMONESIDE (§3) cannot hide from it.

### N7 — cell crossing

The brief fixes: "A combined elastic FE + MPM model translated rigidly by prescribed motion through
several cells: every stress stays below 1e-8 E, and every gap below 1e-10 h, while FE nodes change
cells."

- **2D deck.** The N2 geometry, matching mesh, at h = 0.5, in a grid of 18 × 16 cells with
  origin (−1.5, −3.5): room for the 3.25 h × 1.7 h travel plus `bspline3`'s 2h support. The whole model is driven by one `mpm gridvel move box <grid lo> <grid hi>
  v 0.065 0.034 start 0`, which covers every real and ghost node, both components, at
  Δ = (0.13 h, 0.068 h) per step, quasi-static, dt = 1. 25 steps carry it 3.25 h in x and 1.7 h in y;
  the step is chosen so that no FE node starts a step exactly on a grid line. The FE
  nodes have no SP, so they follow through the ties alone. `constraints Transformation`, because a
  gridvel is a non-homogeneous host SP (232f amendment). Bases: `linear`, `gimp`, `bspline2` and
  `bspline3`, every shipped basis (the stencil changes most here).
- **3D deck.** A soil block 3h × 3h × 2h (h = 0.5) with a vertical `ElasticTimoshenkoBeam` (6-DOF
  nodes) inside it on a cell-centre line, tied at every node, the top node `fix … 0 0 0 0 0 1`
  (the twist mode, N-K10). The same gridvel drive in 3D, Δ = (0.13, 0.068, 0.041) h per step,
  `linear` and `bspline2`. This is the only gate that re-points a 6-DOF seam node.
- **Materials.** Soil E = 1.0e5, ν = 0.3; FE E = 3.0e5, ν = 0.2; beam as N5b′ scaled to D = 0.2.
- **Measured, per step.**
  - Stress: max |σ| over particles and FE Gauss points (`stresses`; the beam's `localForce`
    divided by its section).
  - Gap, two ways: the seam's own max|g| from `mpm debug seam`, and an **independent** gap,
    max over FE nodes of |u_FE(t) − d(t)| with d(t) the prescribed translation. The second
    cannot be fooled by the seam's own report.
  - The gate: stress < 1e-8 E_s and both gaps < 1e-10 h at every step; the harness also checks
    that every FE seam node changed its support at least twice.
- **Runtime.** Seconds each, box.

### N8 — large deformation

The brief fixes: "The WP-244 rough footing deck (DruckerPrager, `track y`), the `gridvel` footing replaced
by a stiff FE footing driven by `DisplacementControl` on an FE node: footing load within 10 % of the
`gridvel` run at s/B = 0.05, 0.1 and 0.2, at r2. Reported: r3."

- **The deck.** "The WP-244 rough footing deck" is `footing_mildcone_r2_al` in
  `tests/mpm_antilocking_cases.txt`, with WP-244's −h/2 lead already in it (`gridvel footing box
  -0.25 -0.125 1.0 1.0e9 v 0.0 -0.002 start 10.0 track y`). Everything else is kept from that
  deck: `gimp`, ppc 2, h = 0.25, the half model of 12 × 6, the DP material line, the surcharge
  `pforce`, the stage-1 `series linear 10`, `antiLocking fbar` and the K6 ladder.
- **The footing.** FE quads on x ∈ [0, 1] (B/2), y ∈ [0, 0.5], with the mesh equal to h, so the base
  nodes lie on grid nodes at s = 0. E_f = 1e3 × E_soil = 4.5e7 (E_soil = 9KG/(3K + G) = 4.5e4),
  ν_f = 0.2, weightless. FE nodes at x = 0 `fix … 1 0` (symmetry).
- **Tie.** `mpm seam footing -nodes <base nodes>`, defaults; the other footing nodes in a `-free` row.
  The footing is present and tied from t = 0, riding the uniform surcharge stage. The variant
  with the row born at t = 10 (N-K9's path) is reported.
- **Staging.**
  - Stage 1: t ∈ [0, 10], `LoadControl`, 10 steps.
  - Stage 2: `integrator DisplacementControl <top node at x = 0> 2 -0.002`, 200 steps
    (s = 0.4 m), on the same ladder.
  - The reference pattern is a uniform 1 kPa on the footing top, on a `Path` series that is 0
    until t = 10 and then linear, so q = λ − 10 if the Domain time follows the DisplacementControl
    λ (spec question S7). The same q is read independently as −Σ_FE tie force (y) / (B/2).
- **Reference.** The gridvel run of the same deck, re-run on the **same build and BLAS
  configuration** as the seam run, extended to t = 210 (s = 0.4 m). That record is tied to its
  build (`Ladruno_implementation/244_mpm_footing_track.md`: the stop "depends on the MKL the
  module links"). Its q is `mpm condForce footing` / (B/2).
- **Measured.** q at s = 0.1, 0.2, 0.4 m (s/B = 0.05, 0.1, 0.2), linearly interpolated in s on both
  runs. The gate is |q_seam − q_gridvel|/q_gridvel ≤ 0.10 at each.
- **Runtime.** The 232j/WP-244 L4 r2 extension took 849 s for 136 steps on the box
  (`tests/data/mpm/wp244/f3_l4_r2_ext_lead0.5.json`, `wall_s`). Seam run plus reference re-run at
  200 steps is ~40 min, so esmeralda with UmfPack, both legs. r3 is reported, also on
  esmeralda, at 1–3 h.
- See risk R7 before reading any N8 number.

### N13 — born after a stage

The brief fixes: "Gravity K0 stage on elastic MPM soil with a 3D pile present and untied (marked `-free`),
then the seam row added: the tie forces at its first step are below 1e-10 of the soil weight, and the
K0 stress state is unchanged to rel 1e-10. The same model with the row present from the start is
reported (the R3F squeeze), not gated."

- **Geometry.** N5b′ r1 (h = D = 1, `linear`, ppc 2, box W = 5.5, Z = 10). The pile runs the **full depth**
  (z = 0 to −10), and its bottom node is fixed in all 6 DOF on the base, so the untied pile is
  supported (an unsupported untied pile is singular).
- **Stage 1.** Soil ρ = 2.0, g = 9.81 (`gravity`, `series linear 5`). The pile is loaded at the head
  by P = −500 kN axial (a `Plain` pattern on the same ramp), so it **has displaced** (≈ PL/EA ≈ 2e-4 m)
  when the row is born. A pile held at zero displacement would leave SEAMBORNREF invisible (§3).
  All pile nodes are in `mpm seam pile0 -nodes … -free`.
- **Ramp and hold.** 5 ramp steps, then hold steps until the max particle-stress change over one
  hold step is ≤ 1e-12 relative (at most 30). Mode A re-projects every step, and a hold step's
  step-start residual is O(Δu/h), so the holds converge geometrically, not in one.
  `test NormUnbalance 1e-12·W 40`.
- **Birth.** `mpm seam pile -nodes <pile nodes> -k <1e3·E_s·h>` (the `-free` row removed, or the
  nodes moved, per the spec, S1), then **one** step with no load change.
- **Measured.**
  - (a) the tie forces at that step, max over ties of |t| from `mpm debug seam` and the per-tie
    query (S5), against 1e-10 × W_soil, with W_soil = Σ_p m_p g;
  - (b) max_p ‖σ_p,after − σ_p,before‖ / max_p ‖σ_p,before‖ ≤ 1e-10.
- **Control.** The same one step with no row added, to show the hold has converged; if the control
  itself moves σ by more than 1e-10, the gate is ill-posed (risk R9), reported as such.
- **Reported.** The row present from t = 0, which shows the R3F squeeze as the extra pile-axis
  shear and moment after stage 1.
- **Runtime.** 9.7 k particles, ~40 steps, ~5 min, box.

## 2. N0 — the oracle plan (`tests/mpm_seam_reference.py`)

The brief fixes: "(i) the tie's force and tangent for one FE node in a 3×3 support under `linear`, `gimp`
(as a point) and `bspline2`, with one support node dropped and the weights renormalised; (i-b) the same
tie on a 2D beam node (ndf 3) and a 3D beam node (ndf 6): the matrix is square over all node DOFs, and
the rotational rows and columns are exactly zero; (ii) three Newton steps of a 1D bar, half FE
(trusses), half MPM, tied at one node. The C++ matches each to rel 1e-12."

**Module layout.** numpy only; it reads nothing under `SRC/`.
- `basis1d(kind, r, h, lp=0)` and `weights(kind, x, origin, h, ndm)` for `linear`, `gimp`, `bspline2`
  and `bspline3`, written from the published formulas (`tests/mpm_interface.md` §4,
  `tests/mpm_bspline_interface.md` §1). They are self-checked against the frozen `shape1d` /
  `shape` values in `tests/mpm_cases.txt` and `tests/mpm_bspline_cases.txt`. An FE node takes
  l_p = 0 (N-K2).
- `p2g_mass(particles, kind)`, `kept(m_a, cutoff=5e-2, face_factor)` and `renormalise(S, kept)`
  (S′ = S/ΣS over kept, the 232f rule), with the B-spline face rule (m_a × 2^k on `fix` faces,
  232i) if the spec says it applies to seam supports.
- `SeamTie(ndm, ndf_fe, S, K, enforce, lam)`. It holds the B operator [I | −S₁I … −S_MI] on the
  translations, `force(du_fe, du_grid)`, `tangent()`, and `layout()`, the full-ndf ID with zero
  rows and columns for the rotations.
- `particle_element_modeA(...)`: the mode-A particle force and tangent of
  `tests/mpm_implicit_interface.md` D1.5–D1.7. It reuses `tests/hypo_incremental_reference.py`
  (the 232b oracle's Hughes–Winget increment), not C++.
- `truss(...)`: `Truss` and `CorotTruss`, standard formulas.
- `bar_newton(...)`: the coupled driver for (ii); `cases()`, which fills the expects in
  `tests/mpm_seam_cases.txt`.
- `tests/test_mpm_seam_reference.py` holds the oracle's self-tests:
  - partition of unity;
  - a central-difference check of the tangent;
  - zero rotational rows;
  - the stencil sizes, nr = ndf + ndm·M up to 6 + 3·64 = 198 (`bspline3`, 3D).

**Cases and their inputs.**
- **(i)** 2D, h = 1, the FE node at (1.37, 1.61). A hand-placed explicit particle set (the cases
  grammar's `particle` lines) gives masses such that the support node (2, 2) falls below
  5e-2·max m_p while its raw weight at the FE node is ≥ 0.1, so the renormalisation changes the
  answer (SEAMRAWS needs this, §3).
  - Bases `linear`, `gimp` (as a point, so the expected weights equal `linear`'s, which checks
    N-K2) and `bspline2` (3 × 3).
  - Inputs: K = 1.0e6 numeric, `penalty`, then `al` with a given λ. Trial increments Δu_FE and
    Δu_a are written in the case, from a fixed seed.
  - Expected: the force vector and the tangent over the element's full ID, in the spec's node
    order.
- **(i-b)** The case (i) layout with a 2D beam node (ndf 3), `bspline2`. Then a 3D beam node
  (ndf 6) at (1.37, 1.61, 1.22) under `linear` (2 × 2 × 2) and `bspline3` (4 × 4 × 4, nr = 198:
  the stencil NeDo asked about). Expected: the same as (i), and exactly 0.0 in every rotational
  row and column.
- **(ii)** A 2D strip, 2 cells high (h = 1), ν = 0, rollers.
  - MPM on x ∈ [0, 4] (`linear`, ppc 2, E = 1.0e3), fixed at x = 0. FE `CorotTruss` from x = 4 to
    x = 8 at mid-height y = 1 (4 elements, A = 2, E = 1.0e3), its nodes `fix … 0 1`. The truss's
    first node is tied at (4, 1), weights ½ on (4, 0) and (4, 2).
  - Compressive end load P on the truss tip, 3 quasi-static steps to a total strain of −5 %: the
    tied node moves ~0.067 h per step into the last MPM cell, so its weights change each step.
  - The geometric terms make Newton take several iterations.
  - **My reading of "three Newton steps":** three load steps, each converged
    (`NormDispIncr 1e-14`), the state compared after each step at rel 1e-12: particle x, σ, F,
    FE displacements and tie forces. This exercises g0's re-capture, the step-start weights and
    the AL λ carry, and it does not depend on the tangent.
  - The per-iterate comparison (`test FixedNumIter 1, 2, 3` on step 1) is reported. It matches at
    1e-12 only if the oracle reproduces D1.6's non-consistent tangent exactly (risk R11).

**What I need from `tests/mpm_seam_interface.md`.**
- **S1** — the `mpm seam` grammar: how `-free` is written and counted; whether a row can be removed
  or a node moved from a `-free` row to a tied row (N13); whether `-free` on a node that is not
  inside the particles is an error.
- **S2** — the tie element's class tag, its tags or how to address one, the node order and the
  ID order (all DOFs per node).
- **S3** — the weights:
  - the position used (committed x_FE + u_FE,n);
  - the cell convention for a point on a cell face or node;
  - which support nodes are in the stencil (zero-weight ones included or not), and nr;
  - whether the B-spline `fix`-face images and the 2^k face factor apply to seam supports.
- **S4** — the exact force and tangent:
  - g = Δu_FE − Σ S_a Δu_a on the first ndm DOFs;
  - **whether the penalty force carries the previous step's tie force** (t = t_n + K g) or is
    reset to K g (risk R8);
  - under AL, the λ update (at commit or per iteration) and the reset rule — what counts as "the
    support changes", and whether λ is transferred to the new weights instead;
  - the sign convention.
- **S5** — the `-k auto` definition: α times the max of which diagonal (the support nodes'
  assembled particle stiffness, element-local?), and when it is evaluated (each step, or at
  birth). Also a per-tie query: weights, kept nodes, g, t, and K.
- **S6** — a debug hook that evaluates one tie's force and tangent at a prescribed trial state
  (for (i) and (i-b)), and the `mpm debug seam` output (fields, order, precision).
- **S7** — DisplacementControl on an FE node: what Domain time the host series and the user's
  `Plain` patterns see, and how cutting interacts with it (N8).
- **S8** — N-K4's "a cell with particle mass above the cutoff": by particle centres, or by the
  cell's nodal masses?
- **S9** — the status of an FE node outside the grid, and of a seam node on the grid's outer face.
- **S10** — whether FE initial velocities (`setNodeVel … -commit`) and FE nodal mass are honoured
  in transient mode A (N3), and the Rayleigh rule on FE elements.
- **S11** — how to read the reactions of grid nodes on `mpm fix` faces (N6), for example via
  `reactions` + `nodeReaction` on `mpm info gridNodeTags`, or a new `mpm` query.
- **S12** — the step order: when weights and g0 are captured relative to P2G and the FE commit,
  and what a cut (retried) step re-captures.
- **S13** — the restart-pack contents for seam rows (N10 uses my N4-T and N8 decks).

## 3. N11 — the mutant plan

The brief fixes the four mutants and their targets. Each mutant is built by the orchestrator in the
MPM family of `Ladruno_mutation.h`; `Ladruno_scripts/mutation_gate.py` runs the seam tests under
each. The registered red row is listed first. The other seam rows run too and their
collateral reds are reported, not gated.

| Mutant | Registered red | Why it must turn red, in this plan's decks |
|---|---|---|
| `SEAMNOG0` (the gap is not re-captured at step start) | N7 | At every step after the first, g carries the FE node's accumulated displacement u_FE,n (the grid restarts at zero), so the ties pull the FE block back toward its start. The independent gap max\|u_FE − d(t)\| then grows ~Δ per step, ≫ 1e-10 h, whatever the seam reports about itself. Collateral: N2, N4 hold steps, N13. |
| `SEAMONESIDE` (the grid-side tie force dropped) | N6 | The first clause is red if `mpm debug seam` sums the assembled grid-side rows (S6). The second clause is red **independently of the debug output**: the footing weight in N4-G never reaches the soil, so Σ R_y misses W by W_FE/W ≈ 0.7 % ≫ 1e-6. |
| `SEAMRAWS` (no renormalisation over the kept nodes) | N0 | In case (i) the dropped node's raw weight at the FE node is ≥ 0.1, so Σ S_kept ≤ 0.9: the force and tangent differ from the oracle by ≥ 10 %. Collateral: N7 under `gimp` and `bspline2`, where free-surface supports drop nodes. |
| `SEAMBORNREF` (a row born mid-analysis measures its first gap from the undeformed position) | N13 | The pile has displaced ≈ 2e-4 m at birth (head load P), so the first tie force is ≈ K·u_FE ≈ 5e7 × 2e-4 = 1e4 kN, against the band 1e-10 × W_soil ≈ 2e-6 kN. |

The MPM family's ZERO and SCALE scores are rerun with the seam tests in the suite. They must stay
at or above their recorded values.

## 4. Risks (each a report; no gate is changed)

- **R1 — N2 under penalty cannot reach 1e-6 (high).**
  - The end interface nodes carry half the tie force of the interior ones, so a penalty gap of
    t/K is non-uniform. That gives a stress error of about E/(2K) ≈ 5e-4 at the default α = 1e3.
  - I chose `-enforce al` with 3 hold steps. This works only if λ is carried across steps (S4).
  - If it is not, the fallback is a numeric `-k` with E/K ≤ 1e-9, which costs ~9 digits of
    condition number (PARDISO `-refine 2`).
- **R2 — N2's offset run is ill-posed for a non-nested mesh (high).**
  - A tie of FE nodes to the grid's interpolation is a one-pass node-to-surface coupling, and it
    fails the constant-stress patch test unless the FE nodes' trapezoid weights integrate every
    support function exactly (Taylor & Papadopoulos 1991).
  - Example: under `linear` with FE spacing 2h/3, alternate grid nodes receive 8/9 and 10/9 of
    the consistent force, a ~10 % error, not 1e-6.
  - It passes only for a mesh nested on the grid's kinks: grid nodes for `linear`, plus cell
    centres for `bspline2`. I chose spacing h/6 (it contains the h/3 offsets) and report the
    non-nested run.
  - The orchestrator should rule whether my nested reading is the registered "offset by h/3".
- **R3 — N2 and N13 depend on tiny strain (medium).** Once the step-start weights move with the
  material, MPM's own uniform-stress patch is exact only to O(u/h). So N2 needs p/E ≈ 1e-8, and
  N13 needs converged holds.
- **R4 — N3's "decreasing" criterion is round-off under `linear` / `gimp` (medium).** That is why the
  pulse gate is on `bspline2`. Even there, the kept set at the bar's end depends on a node whose
  mass is near the cutoff (B-spline tail mass ≈ 0.06 m_p against 0.05 m_p). It is self-similar
  across the rungs, so the trend should hold, but it is sensitive.
- **R5 — quadrature gap in N5b′ / N5c′ (high), also N5a at coarse rungs (low).**
  - At its first step from the undeformed state, the MPM with `linear`, ppc 2 is exactly an FE
    hex with an 8-point quarter-point rule (V = h³/8, particles at the ¼ and ¾ points).
  - That rule integrates ξ² as 1/4 where Gauss gives the exact 1/3, so a cell's bending-type
    modes are up to 25 % softer than `stdBrick`'s.
  - At h = D, with the steep near-pile field, this alone may eat most of the 10 % band.
  - In Round 2, before any seam number, a numpy diagnostic (`tests/mpm_seam_quadrature_gap.py`)
    solves the r1 / r2 models with both rules and reports the predicted gap.
- **R6 — N5a's fine reference (medium).** A tied line ending in the soil has an end singularity, so
  the FE head displacement may converge slowly. The FE ladder (h_FE = 1 … 0.0625) is run first,
  and the gate is reported ill-posed if FE itself at h = 0.25 misses FE at 0.0625 by more than
  the band.
- **R7 — N8 at s/B = 0.2 is unreachable on the reference side (high).**
  - The registered reference, the gridvel run, has never reached s = 0.4 m at r2. WP-244's F3
    extension stopped at s ≈ 0.25 m on both builds: t = 136 on Windows
    (`tests/data/mpm/wp244/f3_l4_r2_ext_lead0.5.json`, `stopped`: 136) and t = 134 on esmeralda
    (`esm_l4_r2_ext_lead0.5.json`). The cause is non-associated DP Newton stagnation (#1107).
  - The gridvel footing prescribes whole node rows (a deep, sticky footing, the column at x = B/2
    included). The FE footing is tied at its base only. After the first row joins
    (s = h/2 = 0.125 m, s/B = 0.0625), the two differ in model form, so s/B = 0.1 may also sit
    near the band.
  - The record depends on BLAS, so both legs must run on one build.
- **R8 — a penalty tie force that is not carried between steps (medium).** If g0's re-capture
  zeroes the penalty force at each step start, every step re-opens a gap F/K: the FE side creeps
  by ~n·F/K over n steps. Under AL, a λ reset at each support change gives a force jump at every
  cell crossing (N8). At α = 1e3 this is ~1e-4 per step in N4 and negligible in N8, but it is
  unbounded in long holds. N4's hold steps are designed to show it.
- **R9 — N13's control (low).** The gate needs the stage-1 holds to reach ≤ 1e-10 stress
  stationarity. The control step measures whether they do.
- **R10 — N6's relative measure is ill-defined where Σ_FE ≈ 0 (low).** This is N7, where every
  force is ≈ 0. Such steps are listed as degenerate, with both sums printed; the band is
  unchanged.
- **R11 — N0 (ii)'s per-iterate reading (medium).** Matching Newton iterates at 1e-12 requires the
  oracle to reproduce D1.6's deliberately non-consistent tangent, including the plane-strain
  push, bit for bit. I gate on converged per-step states and report the iterates. The
  orchestrator should rule.

## 5. FE reference decks and files (Round 2)

| File | What |
|---|---|
| `tests/mpm_seam_reference.py` | N0 oracle (§2) and the closed forms: N2 p, N3 T = 4L/c with the numpy discrete bar, N4's Boussinesq s = P(1 − ν²)/(2aE) |
| `tests/test_mpm_seam_reference.py` | the oracle's self-tests (numpy only) |
| `tests/mpm_seam_cases.txt` | every case above in the `mpm_implicit_cases.txt` grammar plus seam keys, expects filled from the oracle and the FE records |
| `tests/mpm_seam_fe_reference.py` | the pure-FE decks, opensees module: `n4_footing_fe(h_fe)` (quads, shared base nodes, the B/16…B/128 ladder); `n5a_wall_fe(h_fe)` (quads + 2D `ElasticTimoshenkoBeam`, `LadrunoEmbeddedNode -host -shape -k`, the 1…0.0625 ladder); `n5b_pile_fe(h, head)` (`stdBrick` on the MPM lattice + 3D `ElasticTimoshenkoBeam`, `-shape` ¼ × 4, the same numeric K) |
| `tests/mpm_seam_quadrature_gap.py` | the R5 diagnostic: numpy FE with quarter-point vs Gauss hex / quad rules on the N5a and N5b′ r1 / r2 models (reported) |
| `tests/data/mpm/seam/fe_*.json` | the FE records, each carrying `ladrunoBuild()` |

The Habitat study `gitAPE\ladruno_mpm\Plan\phase8\models\n5_pile_fe\` is read, not edited. Its line
results (u_head growing ~1.0e-3 m per unit of −ln h, free head) motivate the matched-resolution form
of N5b′, which the brief already registers.

## 6. Runtime summary

| Row | Largest run | Where |
|---|---|---|
| N0 | numpy; C++ unit cases in seconds | box |
| N2, N3, N7 | ≤ 300 particles; ≤ 2 500 steps | box, < 2 min each |
| N4 (+ N4-G, N4-T) | 20 480 particles, 10–60 steps | box, 2–4 min each |
| N4 3D context | 51 200 particles | esmeralda |
| N5a | 32 768 particles, 1 step; FE 131 k quads | box |
| N5b′ / N5c′ r1 | 9 680 particles | box |
| N5b′ / N5c′ r2, r3 | 70 560 / 230 640 particles | esmeralda |
| N8 r2 (seam + gridvel re-run), r3 | 4 608 / 18 432 particles, 210 steps on the DP ladder | esmeralda |
| N13 | 9 680 particles, ~40 steps | box |
