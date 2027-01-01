---
title: Ladruno → apeGmsh feature reference
project: Ladruno
status: reference
owner: nmora
tags:
  - apegmsh
  - integration
  - reference
---

# Ladruno → apeGmsh feature reference

apeGmsh ([github.com/nmorabowen/apeGmsh](https://github.com/nmorabowen/apeGmsh))
is the driver/helper for this OpenSees fork: it meshes geometry, emits
Tcl/openseespy, drives the run, and reads results back. This file is the
**apeGmsh-facing record** of the fork-only features — *what exists, the command to
emit, and what to read back* — so apeGmsh work (or an agent on the apeGmsh side)
has one place to look.

It's a plain reference doc, kept current by hand. The companion is
[[LEDGER_implementations]] (which is **authoritative** for each feature's class tag
and shipping PRs); this file adds the apeGmsh-facing *how*. When a fork feature
ships or its command grammar changes, update the row here in the same PR — same
habit as the ledgers, no tooling.

> **Vanilla openseespy is never required.** The fork is opt-in *enhancement*.
> apeGmsh must keep working on stock `openseespy` for everything vanilla OpenSees
> provides; the fork-only features below are simply unavailable there. apeGmsh
> should gate a fork-only feature **at the point of use** (a clear "requires the
> Ladruno fork build" error when you reach for it), never force the fork or fail
> at import.

> **Class tags moved.** Ladruno now allocates fork tags in a **private ≥33000
> band** (BezierTri6, ExplicitBathe, EnergyBalance = 33000 in their respective
> `ELE_/INTEGRATOR_/RECORDER_` namespaces; LNVD 33002; MPCO 33001; CDL 33003). The
> old sub-300 values (272/61/63/26/27/64) are **dead** — don't hardcode them in
> `_response_catalog`. Read the live values from `SRC/classTags.h` /
> [[LEDGER_implementations]], which stay authoritative.

## Feature → apeGmsh reference table

| Feature | OpenSees command (canonical emission) | apeGmsh touch-points | Status |
|---|---|---|---|
| **BezierTri6** | `element BezierTri6 tag n1 n2 n3 n4 n5 n6 thick type matTag [-bbar] [-cMass] [-pressure p] [-rho r] [-bodyForce b1 b2]` | `_response_catalog` `ELE_TAG_BezierTri6` (read from classTags.h, **33000** band); `_ELEM_REGISTRY` `_ElemSpec(gmsh_etype=9, node_reorder=identity` (verified `1.78e-15`)`, slots=(nodes,thick,type,matTag), no transf, has_gauss)`; typed element class `_emit`. `-bbar` valid PlaneStrain/3D only (warns + ignored for PlaneStress). | shipped (direct-drive today; typed primitive deferred — [[bezier_apegmsh_integration]]) |
| **ExplicitBathe** | `integrator ExplicitBathe p [-cfl] [-cflAbort] [-tangent] [-recompute N] [-lump diagonal\|rowsum] [-verbose] [-divergence f]` | integrator emit; `p` **first positional**, `∈(0,1)`, default `0.54`. Exposes `criticalTimeStep()` query. | shipped |
| **ExplicitBatheLNVD** | `integrator ExplicitBatheLNVD p [alpha] [...same opts as ExplicitBathe...]` | as ExplicitBathe; `alpha ∈(0,1)` default `0.8` (FLAC damping). | shipped |
| **CentralDifferenceLadruno** | `integrator CentralDifferenceLadruno [...]` (options mirror the explicit Bathe integrators; correct first-step starter, built-in `dt_cr`, βK guard) | integrator emit. **Coupled mode dropped** → for that case use `NewmarkExplicit 0.5`. | shipped (per-TU verified; full link pending the Ladruno blocker) |
| **EnergyBalance recorder** | `recorder EnergyBalance -file f [-time] [-region tag ...] [-csv\|-xml\|-binary\|-tcp addr port] [-precision N] [-scientific] [-closeOnWrite]` | recorder emit; per-region columns `KE IE DW ULW RES ERR`. **Text sidecar**, *not* MPCO — route to a text reader. The same energy math now also lands inside `.ladruno` (see MPCO row, ADR D8), so prefer that when MPCO is already on. | shipped |
| **Ladruno** | `recorder ladruno file -N <nodal...> -E <element...> [-G energy <regionTag...>] -T dt -R region` | `_response_catalog` `IntRule` enum **must match** `ladruno::detail::ElementIntegrationRuleType`; `Results.from_ladruno` reader keyed on `.ladruno` `FORMAT_VERSION`; partition discovery regex `^(?P<stem>.+?)\.part-(?P<idx>\d+)\.ladruno$`; consumes `basisInfo`/`QUADRATURE` self-declaration (new conforming elements need *no* recorder edit). See the schema notes below. | shipped (schema actively evolving — pin to `FORMAT_VERSION`) |
| **Analysis monitor** (live) | `recorder Monitor -node <n…> -dof <d…> -resp disp\|vel\|accel\|reaction -sink file.h5 [-every K] [-hz H] [-region tag]` → SWMR-HDF5 stream tailable *while the run is live*; stop via `remove recorder $tag` | **apeGmsh must implement a consumer** — a typed `ops.recorder.Monitor(…)` emitter + a live tailing reader (open `swmr=True`, `ds.id.refresh()`) feeding the viewer's live plots. File is self-describing (`COLUMNS` var-strings, `STEP`/`TIME`/`FRAMES`), `FORMAT="ladruno-monitor"` `FORMAT_VERSION=1`. Also a valid at-rest file (read post-run like any results h5). class tag `RECORDER_TAGS_LadrunoMonitorRecorder`=33002. | **shipped (v1, sequential, nodal scalars)** — see [[08_analysis_monitor]] | 
| **Embedded reinforcement** (`LadrunoEmbeddedRebar` + `LadrunoBondSlip`) | `element LadrunoEmbeddedRebar tag rebarNode {nHost h… \| -host eleTag} {-shape N… \| -xi ξ…} -dir dx dy [dz] (-perfect kAxial \| -bond matTag [-bondScale πd·Ltrib]) [-kt {k\|auto} -ktAlpha a] [-corot -xiB ξ…] [-enforce penalty\|al] [-bipenalty {-dtcr dt \| -wcap β}]`; axial law `uniaxialMaterial LadrunoBondSlip tag τmax s1 s2 s3 τf α [-Gf Gf] [-s0 s0]` | **apeGmsh owns the inverse map** (global bar point → host ξ) and should ship a `g.reinforce(host=<set>, bars=<set>, bond=…, enforce=…, explicit=…)` generator: lay out `corotTruss`/beam rebar along bar paths, locate the host + inverse-map each rebar node to ξ, emit `-host -xi` primitives (host owns the weights via `getInterpolationWeights`). **`-xi` is 3D-only** (LadrunoBrick/BezierTet10 override it); 2D hosts need apeGmsh-computed `-shape`. ELE **33005** / MAT **33002** (read live). | **shipped both sides** — apeGmsh `g.reinforce` generator (R0–R3a: #541/#542/#552/#553; `-shape` path, perfect/bond/AL/bipenalty; ties round-trip native `model.h5`). R3c `-corot -shapeB` + partitioned-MPI emit deferred. Full grammar/theory in [[LadrunoEmbeddedRebar_guide]] |
| **Absorbing boundaries** (`ASDAbsorbingBoundary2D/3D` + `LysmerTriangle`) | `element ASDAbsorbingBoundary2D tag n1..n4 G v rho thick btype [-fx tsx] [-fy tsy]`; `element ASDAbsorbingBoundary3D tag n1..n8 G v rho btype [-fx tsx] [-fy tsy] [-fz tsz]`; `element LysmerTriangle tag i j k rho Vp Vs [len] [stage]` (only on a build with PR #1678, `0f8624518`: before, it absorbed nothing) | **apeGmsh owns the generator** — a `g.absorbing_boundary(faces=…, soil=…, rayleigh=…, base_input=…)` that extrudes a **conforming one-element-thick ghost layer** outward from the domain faces (inner face = existing soil nodes, outer face = new ghost nodes), emits **one** element per ghost brick with `btype` ORed from face membership (corners/edges combined → single element), sets `G,v,rho` (+`thick` 2D) from the adjacent soil, assigns **Rayleigh on the absorbing elements** (required — free-field column damping), and emits the staging hook `setParameter -val 1 -ele <tags> stage` between gravity and transient. Base input is a **velocity** TimeSeries, the incident motion = outcrop ÷ 2, on every **bottom** element and no other. Axis-aligned faces only. Upstream tags **185/219/220**. **No new results reader** (only scalar `eleResponse stage\|G\|v\|rho\|E`); read physics from adjacent soil nodes — just tag absorbers to exclude from contour plots. | **shipped both sides** — apeGmsh `ops.element.absorbing_boundary` + ghost-skin generators (`g.parts.add_plane_wave_box` / `add_absorbing_shell`, incl. layered) + `s.activate_absorbing()` staging hook (ADR 0054, AB-1..AB-5). Full theory/arch/contract in [[lysmer_asd_absorbing_boundaries_guide]] |
| **Ladruno plane elements** (`LadrunoQuad` + `LadrunoCST`) | `element LadrunoQuad tag n1 n2 n3 n4 matTag [-formulation std\|bbar\|ssp\|eas] [-type PlaneStrain\|PlaneStress] [-thick t] [-rho r] [-body b1 b2] [-pressure p]`; `element LadrunoCST tag n1 n2 n3 matTag [-type …] [-thick t] [-rho r] [-body b1 b2] [-pressure p]` | Typed primitives `ops.element.LadrunoQuad` / `ops.element.LadrunoCST` (apeGmsh #605 / #606); both in `_FORK_ONLY_ELEMENTS` (live emitter fails loud on stock builds). ELE **33007** / **33008** (read live from `classTags.h`). | **shipped both sides** |
| **Biot u-p porous element** (`LadrunoUP`) | `element LadrunoUP tag n1..nk matTag <-thick t> -Kf Kf -poro n -rhoF rhof (-perm k1 k2 <k3> \| -permH k1 k2 <k3> -gammaW gw) <-alpha a> <-Ks Ks> <-body ...> <-fluidBody ...> <-formulation std\|bbar> <-pOrder equal\|linear> <-lumped> <-stab auto <a0>\|off\|a> <-dynSeepage on\|off> <-geom linear\|corot\|hypo>` — `(ndm,k)` selects (2,3) T3 · (2,4) Q4 · (2,6) Bézier T6-TH · (3,8) H8 · (3,10) Bézier Tet10-TH; unknown flags FATAL. **`-geom` lanes are narrower than the token list**: `corot` is 3D-only (ADR-78 — a planar node cloud has no polar rotation), `hypo` v1 is the **3D H8 equal-order `std` lane only** (ADR-79 P2), and `finite` is *reserved* (no finite-strain u-p material path, ADR-78 §1.1). Each out-of-lane request is **REJECTED at parse time (fatal), not degraded** — the parser rejects "so the user learns why", so an emitter **can trust a successful parse**: acceptance means the requested lane is the active one, and no client-side `-geom` pre-gate is required. (`upSanitizeGeomMethod` in `LadrunoUP.cpp` *does* downgrade to `linear` with a warning, but it guards direct-ctor construction and `recvSelf` — a streamed `corot`+`ndm==2` would run 3D-indexed loops over 2D buffers — and is **not** on the interpreter path. Do not cite it as emitter-facing behaviour.) | Typed primitive `ops.element.LadrunoUP` (apeGmsh ADR 0074, #793): shape from the fanned-out mesh cell, Gmsh connectivity verbatim, `-pOrder linear` auto-appended on tri6/tet10 (user never types it), pass-through kwargs (None ⇒ not emitted; parser defaults authoritative). **Per-slot ndf inference** (`_ElemSpec.ndf_floor_per_slot`): TH vertices ndf=ndm+1 / mid-edges ndm resolved+validated strictly, `-ndf` tokens emitted/elided vs the envelope — the two-step `model(ndf=…)` dance is gone. Equal-order builder gate rides `_BUILDER_NDF_GATED` (ndm-aware, need=ndm+1). **Build gates**: straight-side pre-check (fork's 1e-6·edge tolerance, `BridgeError` with element/node/offset + hint instead of the setDomain deactivate-and-singularize) and the **general-solver gate** — missing/symmetric `system` refuses to build (allow-list UmfPack/SparseGeneral/FullGeneral/BandGeneral/Mumps; checked per stage; no escape hatch), plus stab-on-TH and non-provider-cell (tet4/prism) refusals with pg context. In `_FORK_ONLY_ELEMENTS`; `ops.capabilities().has_ladruno_up`. Fix/sp/mass/load masks validate against the RESOLVED per-node ndf (a 3-slot p-mask on a 2-dof TH mid-edge node fails loud — target p at vertex-only sets). ELE **33017** (read live). Guide = [[LadrunoUP_guide]]. | **shipped both sides** — fork PRs #551/#557/#559/#563/#566 (v1); apeGmsh #793 (ADR 0074). **Fork-side `-geom` legs shipped AFTER this row was written**: `corot` (ADR-78, #677/#678) and `hypo` (ADR-79 P2, #680) — **apeGmsh-side `-geom` gating for those two lanes is NOT yet shipped** and is the open follow-up. Deferred apeGmsh legs: init-recipe staged verbs, `results.pressure(...)` accessor, P5 shapes (Q9/H20) track the fork. |
| **Kinematic coupling / RBE2** (`LadrunoKinematicCoupling`) | `element LadrunoKinematicCoupling tag refNode N s1..sN [-dof c1..cK] [-k {Kt\|auto}] [-kAlpha a] [-host eleTag] [-kr Kr] [-enforce {penalty\|al}] [-bipenalty {-dtcr dt \| -wcap beta}] [-absolute]` | `g.constraints.kinematic_coupling(master, slave, dofs=…, k=…, k_alpha=…, host=<FEM eid>, kr=…, enforce=…, bipenalty_dtcr=…, bipenalty_wcap=…, absolute=…)` — replaced the `equalDOF` expansion (apeGmsh #609); knobs ride a `CouplingControl` (#630), host auto-scalers translate the FEM eid → emitted ops tag at emit time (#635); partitioned emit = **single canonical rank** (every slave present; ref ghost-declared; split set fails loud) (#639); knobs round-trip `model.h5` (neutral schema 2.13.0). ELE **33012**. Fork-only gated via `_FORK_ONLY_ELEMENTS`. | **shipped both sides** |
| **Distributing coupling / RBE3** (`LadrunoDistributingCoupling`) | `element LadrunoDistributingCoupling tag refNode N i1..iN [-w w1..wN] [-k {Kt\|auto}] [-kAlpha a] [-host eleTag] [-kr Kr] [-enforce {penalty\|al}] [-bipenalty {-dtcr dt \| -wcap beta}] [-absolute]` | `g.constraints.distributing_coupling(master, slave, weighting="uniform"\|"area", …same knobs…)` — replaced the `NotImplementedError` stub (apeGmsh #610); `weighting="area"` computes per-independent **tributary areas** over the slave surface and emits `-w` in the sorted independent order (#637 — matches the `g.loads` surface-tributary lumping, so a force at R distributes like a uniform traction); R is massless ⇒ explicit runs need `bipenalty_dtcr`/`bipenalty_wcap`. ELE **33011**. Fork-only gated via `_FORK_ONLY_ELEMENTS`. | **shipped both sides** |
| **Contact** (`contactSurface` + `contact` + `contactPlane` + `LadrunoContact` handler; ADR-41 / ADR-57) | `contactSurface tag (-slave \| -master nps \| -slave-segments nps) nodeTag…`; `contact tag masterTag slaveTag [kn kt mu \| auto] [-mortar -epsN auto\|v -mu -epsT -cohesion -tauMax -augTol -maxAug -ngp -tie] [-soft [S]] [-visc μ] [-consistanttan] [-geomtan] [-cell f] [-edgeedge … -edge*] [-outward ox oy oz]`; `contactPlane tag slaveSurfTag nx ny nz px py pz kn [-visc μ] [-soft [S]]`; `constraints LadrunoContact` | `g.constraints.contact(master, slave, formulation="nts"\|"mortar", kn/kt/mu \| eps_n/eps_t/cohesion/tau_max/aug_tol/max_aug/ngp, tie, soft, visc, consistent_tan, geom_tan, cell, edge_edge/edge_kn/edge_band/edge_mu/edge_kt/edge_cohesion/edge_tau_max/edge_consistent_tan/edge_soft/edge_alm/edge_aug_tol, outward)` — NTS node-to-segment penalty or mortar segment-to-segment ALM; **face-to-face friction fully exposed** (Coulomb `mu`, Tresca `tau_max`, `cohesion`, `eps_t`, `consistanttan`, `geomtan`); the **mortar-only edge-edge fallback** (`edge_*`, ADR-57 E2–E7) is exposed (edge_edge requires `formulation="mortar"`; the edge_* params require `edge_edge=True`). `g.constraints.mortar(...)` = deprecated alias → `contact(formulation="mortar", tie=True)`. `g.constraints.contact_plane(slave, normal=, point=, kn=, visc=, soft=)` = rigid analytical plane (frictionless; `kn` REQUIRED numeric, no `auto`). apeGmsh **auto-emits the `LadrunoContact` handler** when contacts/contact_planes are present; **serial-only** (partitioned/MPI emit fails loud). Round-trips `model.h5` via neutral `/contacts` (schema 2.25.0; edge-edge columns added 2.24.0→2.25.0) + `/contact_planes` (2.24.0); the `-cell` broad-phase knob + edge-edge fallback ride the contact row. Fork-only, gated at point-of-use. | **shipped both sides** — apeGmsh #722/#741/#744/#745/#746/#748 (contact + soft/visc/consistanttan/geomtan extensions + mortar alias + H5) / #760 (`-cell` broad-phase knob) / #761 (`contact_plane`) / #766 (**edge-edge lane** `-edgeedge` + `-edge*`, ADR-57 E2–E7 — the last substantial contact piece). The whole contact subsystem is now exposed apeGmsh-side. |
| **Plane-strain σ_zz response** (`stressesPlaneStrain`) | `eleResponse tag stressesPlaneStrain` / `recorder Element ... stressesPlaneStrain` → `[σxx, σyy, σxy, σzz]` per GP (4th slot `ResponseType sigma33` from the new `NDMaterial::getStressZZ()`); on `quad` (FourNodeQuad), `Tri31`, `LadrunoQuad`, `LadrunoCST`, `BezierTri6`. Legacy 3-comp `"stresses"` untouched. | apeGmsh post-processing should prefer this token for plane-strain models — exact von Mises / triaxiality / principal stresses without the elastic ν(σxx+σyy) guess (which is WRONG once plastic). **Contract: finite σ_zz = authoritative; NaN = material doesn't expose it → fall back to the elastic estimate (plane-stress materials report NaN, never 0). MSVC text recorders print NaN as `-nan(ind)` — treat any non-finite token as NaN.** Materials covered: ElasticIsotropic, J2Plasticity, `PlaneStrain`-wrapper (any 3D material), DruckerPrager, LadrunoJ2, LadrunoConcrete3D. **`.ladruno` recorder: works with ZERO recorder edits** — the `-E` verb is generic (`recorder ladruno f -E stressesPlaneStrain`), verified end-to-end on all 5 elements: bucket `RESULTS/ON_ELEMENTS/stressesPlaneStrain/<tag>-<Class>[...]` with `NUM_COLUMNS = 4·nGP` and `COLUMN_MAP` `COMP_NAMES = "sigma11,sigma22,sigma12,sigma33"` per GP — `Results.from_ladruno` just needs the result name in its catalog. | **shipped OpenSees-side** ([#525](https://github.com/nmorabowen/OpenSees/pull/525)) — apeGmsh consumer pending |
| **LadrunoHS / LadrunoHSSmall material response names** (WP-310 G18, G17) | `recorder ladruno\|mpco f -E material.<key>`, `recorder Element -xml ... material <gp> <key>` for the 26 LadrunoHS keys (`stress`, `strain`, `state`, `gamma_p`, `p_p`, `e`, `regime`, `capParams`, `G_sec`, `G_tan`, `smallStrainModulus`, `tangentMode`, `implexError`, `K0nc`, `updateRefusals`, `strengthReduction`, `substepStats`, `implexClock`, `tangent`; WP-310 G17: `plasticStrainTensor`, `smallStrainHistory`, `smallStrainState`, `mobilisation`, `capState`, `currentStiffness`, `cohesion`) | Every column is named (`COMP_NAMES` / MPCO `META/COMPONENTS`), no more `C1..Cn`: stress/strain as ElasticIsotropic on PlaneStrain/PlaneStress/3D (`sigma11..`, `eta11..` / `eps11..`), named on AxiSymmetric (`sigma11 sigma22 sigma33 sigma12`, `eps11..eps12`) and PlateFiber (`sigma11 sigma22 sigma12 sigma23 sigma13`); custom channels `<key>_<slot>` (`state_p state_q state_thetaQ state_gamma_p state_p_p state_e state_regime`, `srf_state srf_F srf_phi srf_c srf_psi srf_sigma_t srf_K0nc`, ...); G17's keys: `epsP11..epsP13` (plastic strain tensor, OpenSees sign, 6 on every view), `H11..H13` (the HSsmall history tensor), `gammaHist gammaHistMax virgin`, `qOverQf tauRel phiMob psiMob`, `pEq pp OCRiso`, `Eur Gur G0 Gsec Gtan`, `c` (the full table is `210_ladruno_hs_plan.md`, "Responses and recorder component names"). MPCO path `0.1.4.` and Ladruno `LEVELS` 4 (the Material level). A LadrunoHS bucket now merges with other NDMaterials of the same element class (equal headers). `tangent` cannot be recorded by either HDF5 recorder (crash on any matrix-valued material response, any material). The custom-channel names have no apeGmsh vocabulary entries yet. | draft (WP-310) |
| **LadrunoPorousOverlay family** (persistent-fluid staggered u-p) | `pattern LadrunoPorousOverlay tag -region e1... -Kf Kf -rhoF rf -perm k1 k2 [k3] -poro n -moduli E nu -drained n1... [-layer {eles} -perm ... [-poro n] [-moduli E nu]]... [-alpha a] [-Ks Ks] [-thick t] [-stab off|auto a0|manual v] [-fsL classic|oedometric|scale|zero] [-staticMode hold|steady] [-onRemoval keep|drain kF] [-subcycle auto|N] [-pInit steady|hydrostatic gw [zw]|list ...] [-record f [everyN]] [-fluidUpdate implicit|explicit]`; driver `LadrunoStaggeredAnalyze n dt [-tol t] [-maxIter k] [-pScale s] [-verbose]` / `-stats`; p-field recording `recorder ladruno f -overlay [tags]` + `recorder Monitor -overlay tag [-nodes {...}] -sink f.h5` | **apeGmsh should ship a typed `ops.pattern.LadrunoPorousOverlay(pg=..., drained=<selection>, ...)` primitive + a `LadrunoStaggeredAnalyze` verb** (follow-up ADR on the apeGmsh side — join the ADR 0074 porous-media emission family; the overlay is the ELEMENT-FREE sibling of LadrunoUP: plain `ndf=ndm` solids, region = element PG, drained = node selection). Results side is nearly free: `-overlay` channels land as ordinary `RESULTS/ON_NODES/overlayPressure_<tag>` nodal scalars + `MODEL/OVERLAYS/OVERLAY_<tag>/{REGION_NODES,DRAINED_NODES}` topology rows (FORMAT_VERSION=1, additive). PATTERN **33022** (read live). | **shipped P0–P4+P3b** (fork PRs #575/#576/#580/#581/#582/#585); **apeGmsh emitter TO IMPLEMENT (follow-up ADR)** — normative detail in [[LadrunoPorousOverlay_guide]] |
| **LadrunoCMS partitioned emitter** (ADR-1000 P3a) | driver side: `eigen -ladrunoCMS -domainMode physical -hierarchy logical -level1 <p> -level2 <m> -modesL2 <k2> -modesL1 <k1> <numModes>` with `p*m == nranks` (`-verifyAssembly` is a **parser error** in `physical` mode, not ignored) | **apeGmsh owns the emitter** — a physically partitioned deck (one fragment per MPI rank, owned elements only, nodes on every incident rank, additive mass/loads emitted ONCE on a single primary owner, same global equation id for a shared node on all incident ranks) plus an auditable `cms_partition_manifest.json` (FEMData hash/identity, global counts, `num_partitions`, per-rank element/node counts + sorted hashes, additive owners, shared-node owner sets, `coarse_of_fine` grouping, fragment hashes). Preflight must **refuse** (not warn) on non-exact element coverage, inconsistent owner sets, ownerless/duplicated additive quantities, or any v1-unsupported construction (embedded reinforcement ties, auto structural rebar, `g.embed`, fork contact, zero-length/node-pair explicit elements). Starting point is the existing `g.mesh.partitioning.partition` / `build_element_partition_owner` / `build_node_partition_owners` / `ops.tcl(..., per_rank=True)` path. | **ON HOLD 2026-07-26 — do not schedule. Was production-bound; now likely to be CLOSED — the owner has accepted the speed cost (~7x slower, 5x the memory of sequential ARPACK at Building-1A scale) in exchange for the only modal path where no rank holds the whole problem. apeGmsh side: per-rank emission ALREADY EXISTS (verified at apeGmsh `334cc70e` — owner maps + additive mass/load already emitted once on the primary owner); MISSING is the manifest, `coarse_of_fine`, the CMS preflight refusals, and a second 4-way Building-1A partition** — CMS measured 7.9x slower than the standard solver at n=3200 and 523x at n=12800 (it SCALES WORSE), and the memory-capacity rationale is undercut twice over: `eigen` over `MumpsParallelSOE` already distributes the factor without CMS, and Craig-Bampton's dense constraint-mode block grows faster than the sparse fill it avoids. Only remaining ask: a second 4-way Building-1A partition (data, not code). Full context + stand-down notice in [[LadrunoCMS_apegmsh_emitter_guide]] §0 |
| **Ladruno brick element(s)** | TBD — higher-order hex, sibling to BezierTri6 on the solid side; will self-declare via the element contract | not yet — heads-up for the apeGmsh element registry. | draft (no plan file yet) |
| **Load-distributing membrane & partial trapezoidal frame loads** (`LadrunoMembrane` + `Beam2d/3dPartialUniformLoad`; ADR-98 / WP-200 / WP-204 / WP-208) | `element LadrunoMembrane tag -nodes n1..nk [-frames f1..fm] [-supportNodes s1..sp] [-diaphragmNodes d1..dr] [-hole h1..hq]... [-method tributary\|oneway\|fea_poisson\|fea_plate] [-spanAxis ax ay az] [-orthoRatio r] [-segments S] [-meshSize h] [-thick t] [-mat matTag] [-E E] [-nu nu] [-stiff E nu t] [-f11 v] [-f22 v] [-f12 v] [-rho r] [-lumped] [-pressure p] [-b1 b1 -b2 b2 -b3 b3]`; plus 8-arg 3D (`eleLoad -ele f -type -beamUniform Wya Wza Wxa aL bL Wyb Wzb Wxb`) and 6-arg 2D (`Wya Wxa aL bL Wyb Wxb`) partial trapezoidal loads across 2D/3D frame elements | **Emitter + postprocessor diagram & FEM layout reconstruction**: emit `LadrunoMembrane` for ETABS Membrane/Deck panels without meshing interior domain nodes; gate WP-204/208 diaphragm options (`-diaphragmNodes`, `-f11/-f22/-f12`, straight-edge patch compatibility) on `ladrunoSchema` capability `membraneDiaphragmOptions`; gate 3-D partial/trapezoidal `eleLoad -beamUniform` on `beam3dPartialLoad` (Elastic/ModElastic/Timoshenko/Disp/LadrunoDisp/LadrunoIMK) and `forceBeamPartialLoad` (ForceBeamColumn3d/CBDI/Thermal/LadrunoForceBeamColumn3d). Query `ops.eleResponse(memTag, "subSegmentLoads")`, `"membraneForces"`, `"meanMembraneForce"`, `"diaphragmForces"`, `"frameTags"`, `"supportNodeTags"`, `"meshVertices"`, `"meshVertexFlags"`, `"meshTriangles"`, `"meshSubSegments"`, `"meshNodalField"`, `"meshTriangleLoadFlow"`, and `"yieldLines"`. ELE **33022** (read live). | **shipped OpenSees-side** (WP-098, WP-200, WP-204 #1013, WP-208 #1016) — full guide in [[98_ladruno_membrane_apegmsh_emitter_guide]] |
| **CFS-PML continuum & coupled Biot u-p wave absorber** (`LadrunoCPML`; WP-199) | `element LadrunoCPML tag n1..nk [-shape T6\|BT6\|TET10\|BTET10] {-mat matTag \| -E E -nu nu -rho rho} [-thick t] {-box xMin xMax yMin yMax [zMin zMax] Lx Ly [Lz] \| -plane -x0 x0 y0 [z0] -n nx ny [nz] -L Lpml} [-m m] [-R0 R0] [-kappaMax k] [-alphaMax a] [-mass consistent\|lumped] [-stage 0\|1] [-body bx by [bz]] [-up -Kf Kf -poro n -rhoF rf {-perm kx.. \| -permH khx.. -gammaW gw} [-alphaB a] [-Ks Ks] [-pOrder equal\|linear] [-formulation std\|bbar] [-stab auto [a0]\|off\|manual a] [-fluidBody fbx..]]` | **Typed primitive `ops.element.LadrunoCPML` + multi-element PML shell generator (`add_cpml_shell` / `add_plane_wave_box(..., absorber="cpml", n_pml_layers=5)`)**: spans all 9 continuum topologies (`T3, Q4, T6, BT6, TET4, H8, TET10, BTET10, H20`), Gmsh connectivity verbatim (`node_reorder=identity`), auxiliary-DOF-free (`ndf=ndm` in single-phase; `ndf=ndm+1` or Taylor–Hood vertex-linear $p$ in `-up` mode). One shared `-box` definition handles faces, 2D corners, 3D edges, and 3D corners automatically at each GP (no 17-`btype` PG split needed); outer PML boundary (`CPML_Outer`) must be fixed (`u=0`, plus `p=0` in `-up` mode). In `-up` mode, enforce the **general unsymmetric solver gate** (same as `LadrunoUP`) and pass **accelerations** to `-body`/`-fluidBody` (vs. force/volume in single-phase mode). Stage flip via `setParameter -val 1 -ele <tags> stage`. ELE **33023** (read live). | **shipped OpenSees-side** (WP-199, PRs #995/#996) — apeGmsh emitter & multi-layer PML shell generator ready to implement; full guide in [[199_ladruno_cpml_apegmsh_emitter_guide]] and [[199_ladruno_cpml_guide]] |
| **OpenSeesPyMP** | `import openseesmp` (per-rank MPI Python module) | affects which engine `Results.run()` drives (`openseespy` vs `openseesmp`). | shipped |

## `ladrunoSchema` v1 capabilities

`ladrunoSchema` (WP-185, `SRC/interpreter/LadrunoSchema.h`) returns one deterministic,
compact, key-sorted JSON document (`schema_version == 1`) with keys `build`,
`capabilities`, `commands`, `engine`, `options`, `schema_version`. Consumers
(apeGmsh `BackendInfo`) should gate behavioural fixes on membership in
`capabilities` instead of keeping hardcoded commit-SHA tables (a bare
`ladrunoBuild` sha cannot be ordered against a commit). A capability's name and
meaning are frozen once published; absence means "older build, refuse".

| Capability | Promises | Build-flavor note / source provenance |
|---|---|---|
| `asdShellPDelta` | `ASDShellQ4`/`ASDShellT3` `-pDelta` initial-stress geometric stiffness + EICR corotational tangent fix (WP-205 #1011, `ccbf92b33`) and frozen preload membrane forces after `loadConst` (WP-209). | Every build flavor (`mkl`, `threaded`, `free`). |
| `beam3dPartialLoad` | 3-D `eleLoad -beamUniform` partial-span / trapezoidal loads (`LOAD_TAG_Beam3dPartialUniformLoad`, 8 args `wy wz wx aL bL wyb wzb wxb`) on the six non-force 3-D beams (`ElasticBeam3d`, `ModElasticBeam3d`, `ElasticTimoshenkoBeam3d`, `DispBeamColumn3d` [WP-098 #993], `LadrunoDispBeamColumn3d`, `LadrunoIMKBeam` [WP-200, `34df942c7`]) **and** everything `forceBeamPartialLoad` promises — sufficient for one `eleLoad` targeting both kinds. | Python/DL creates `Beam3dPartialUniformLoad` for any 4..8-arg call (including full-span `[0, 1]` trapezoids). Classic Tcl does the same from #1518 on; a build without that fix applies a full-span trapezoid as a uniform load of its start values, and this capability does not tell the two apart. On any other 3-D element that knows only the uniform load, `eleLoad` refuses the load with an error (`SRC/element/LadrunoElementLoadSupport.cpp`); older builds drop it with a warning and `analyze` returns 0. |
| `feastModalProperties` | When `eigen -feast` runs, `modalProperties` after it is right and does not end the process: the reconcile trims every node's eigenvector matrix alongside the domain eigenvalue list via `FeastEigenSOE::trimDomainModes` (WP-203 #1010, `c83ee812e`, plus `-traceStop`). | Does **not** promise that FEAST is compiled in: listed on every build flavor, and a build without MKL (`free`, `threaded`) still refuses `eigen -feast` itself. |
| `forceBeamPartialLoad` | 3-D `eleLoad -beamUniform` partial-span / trapezoidal loads on `forceBeamColumn` (`ForceBeamColumn3d`: upstream `f4c791df6`, hardened with fixed `SECTION_RESPONSE_VZ` triangular sign + degenerate-span guard in WP-098 #993; plus `ForceBeamColumnCBDI3d`, `ForceBeamColumn3dThermal`, `LadrunoForceBeamColumn3d`). | Same note on classic-Tcl full-span trapezoids as `beam3dPartialLoad`. |
| `mdStageFlagPreserved` | No `ManzariDafalias` / `LadrunoSANISAND` constructor (full or classTag) resets the class-wide static stage flag `mElastFlag` (`43b235bbb`, PR #1005, apeGmsh #2444 / #2517). | All build flavors; guarded by behaviour + source constructor scan (`tests/test_md_stage_flag_capability.py`). |
| `membraneDiaphragmOptions` | `LadrunoMembrane` `-diaphragmNodes`, `-f11`, `-f22`, `-f12`, exact all-node LST Guyan condensation and membrane-force outputs (WP-204 #1013), plus straight-edge compatibility along loop and frame connection lines so the constant-strain patch test is exact (WP-208 #1016, `b6d3e3d2`). | All build flavors. |
| `recorderLadrunoNodeRegion` | `recorder ladruno ... -R <eleRegion> -RN <nodeRegion>` adds `-RN`'s nodes to `MODEL/NODES` and `-N` rows while `-R` alone restricts elements; `-RN` without `-R` is refused (WP-234 #1104). | All build flavors. |

## Ladruno — reader notes

The `.ladruno` schema is **actively evolving**; treat [[ladruno_schema_v1]]
and the Ladruno-recorder row in [[LEDGER_implementations]] as authoritative, and
**pin the reader to `FORMAT_VERSION`**. Current high points apeGmsh can rely on / watch:

- **File identity:** key the reader on `GENERATOR="Ladruno"` + `FORMAT_VERSION=1`.
  The recorder rename changed `GENERATOR` from `"MPCO_Ladruno"` to `"Ladruno"` — a
  reader matching the old string will reject current files.
- **Time-series is chunked** `[T × nIds × nComp]` (ADR D3) — one growing
  chunked+deflate dataset per result with `STEP[T]`/`TIME[T]` axes, *replacing* the
  old per-step `DATA/STEP_<k>`. The reader must handle chunked **and** legacy.
- **`MODEL/LOCAL_AXES` is now written** (per-class `{ID, FRAME[E×4 quaternion]}`
  from the element `"localAxes"` response) — Elastic/Force/Disp **and**
  Mixed/GradientInelastic beam-columns (2D+3D) are wired. No silent identity
  fallback. (This was the old #1 gap; now landing.)
- **Standard-rule `QUADRATURE` by derivation** + `GLOBAL_GP_COORDS` belt-and-
  suspenders, explicit `NDIR`; per-stage `KIND` (`-kind transient|static|eigen`);
  whole-model + per-region energy (`RESULTS/ON_DOMAIN/energyBalance`,
  `ON_REGIONS`, `MODEL/SETS/SET_<tag>`).
- **Still single-stage-safe only where noted** — confirm multi-stage status in the
  recorder's schema/contract docs before relying on more than the first `MODEL_STAGE`.

### 📣 2026-06 recorder hardening — what apeGmsh can rely on now

A round of `LadrunoRecorder` fixes landed on `ladruno` (PRs **#200** + **#201**,
both merged, CI-green). The apeGmsh-facing effects — **no command-grammar changes**,
all additive/robustness:

- **Shell per-layer stresses now record.** For a layered shell (`LayeredShell` /
  `MembranePlateFiberSection`), `-E material.fiber.<resp>` (e.g.
  `material.fiber.stress`) now emits a real per-layer `ON_ELEMENTS` bucket —
  it previously produced **no bucket at all**. Output is byte-identical to
  `section.fiber.<resp>` (the recorder swaps `section`→`material` for shells
  internally; both verbs are equivalent for shells now). Reminder: the `-E` verb is
  a **single dot-joined token**, never space-separated args.
  - **Caveat (pre-existing, unchanged):** the shell-layer `COLUMN_MAP` encodes each
    `(gauss-point, layer)` pair as a distinct running `GAUSS_ID`, with
    `FIBER_ID = -1`, `SECTION_TAG = -1`, and component names that may read
    `UnknownStress`. The **data is complete and correct** (`nGP × nLayer × nComp`
    columns); only the per-column *layer label* is implicit. Decode layers as
    `gp = GAUSS_ID // nLayer`, `layer = GAUSS_ID % nLayer`, or read `nLayer` from
    `MODEL/SECTION_ASSIGNMENTS`. (A richer per-column locator is deferred — it would
    perturb the frozen-MPCO parity oracle for marginal gain.)
- **Partition schema is uniform again under OpenSeesMP.** With `-envelope` and/or
  `-precision f32`, worker ranks now write the **same** schema/precision as rank 0
  (the recorder serializes `envelope_mode` + the f32 flag across `sendSelf`/
  `recvSelf`). Before this, `.part-0` could be ENVELOPES/f32 while `.part-N` were
  time-series/f64 — breaking the stitch-on-read. The stitcher can again assume one
  family + precision across the whole `.part-*` set.
- **`STORED_PRECISION` is honest in envelope mode.** An `-envelope` file now reports
  `f64` (envelope `MIN/MAX/ABSMAX` are always f64); `-precision f32` narrows only
  the **time-series** `DATA` datasets. The reader can trust the attribute per file
  to choose its diff tolerance.
- **The recorder never aborts the analysis.** An element whose `setResponse` emits
  an output-tag nesting the recorder doesn't recognize (or two same-classTag
  elements with differing node counts) used to `exit(-1)` the whole run; it now
  warns and **drops just that bucket**. Directly relevant to apeGmsh-driven runs
  with Bézier / custom elements — an unmappable result degrades gracefully instead
  of killing the job. A malformed bare `-E section` / `-E material` (keyword, no
  sub-verb) is likewise a no-op now, not a segfault.

## Implementation notes & recommended apeGmsh approach (per feature)

For each feature: **what's relevant on the OpenSees/implementation side**, and
**what we think is a good idea** for apeGmsh to do with it. Grounded in apeGmsh's
current seams — the `apeSees` bridge + typed namespaces, `_element_capabilities.py`
(`_ELEM_REGISTRY`/`_ElemSpec`), `_response_catalog.py`, `Results.from_native`/
`from_mpco`, `results.elements.line_stations`, `results.plot.line_force`, the
neutral `_vocabulary`, and per-zone schema versioning (ADR 0023). These are
recommendations; apeGmsh owns its own roadmap.

### BezierTri6 (element)

**OpenSees side.** 6-node quadratic triangle on Gmsh `tri6` (etype 9). The Gmsh
node order is **byte-identical** to the element's control-point order — emit
connectivity verbatim, `node_reorder=identity` (verified `1.78e-15`). It
self-declares geometry to the Ladruno recorder via the `basisInfo`/`integrationPoints`/
`integrationWeights` probes (`FAMILY=bernstein`, `PARAM_DOMAIN=bary`,
`rational=0`), so the recorder needs zero edits. Straight-sided only (v1); `-bbar`
valid PlaneStrain/3D only (warns + ignored for PlaneStress).

**Recommended apeGmsh approach.**
- Add a `_ElemSpec` in `_element_capabilities.py`: `gmsh_etype=9`,
  `node_reorder=identity`, `slots=(nodes, thick, type, matTag)`,
  `mat_family=nDMaterial`, `has_gauss=True`, `needs_transf=False`; plus a typed
  `ops.element.BezierTri6(pg=, thick=, type=, material=, bbar=…)`.
- In `_response_catalog.py`, register the element tag (read **live** from
  `classTags.h` — ≥33000 band, don't hardcode the dead 272) and its barycentric
  Gauss natural coords so result reads map correctly.
- **Direct-drive works today** (mesh in apeGmsh py3.11 → run in the fork build
  py3.12); the typed primitive is the ergonomic upgrade. Keep direct-drive
  documented as the fallback ([[bezier_apegmsh_integration]]).

### ExplicitBathe / ExplicitBatheLNVD (integrators)

**OpenSees side.** `integrator ExplicitBathe p` / `ExplicitBatheLNVD p [alpha]`,
`p` first positional `∈(0,1)` default `0.54`, LNVD `alpha∈(0,1)` default `0.8`.
Explicit, conditionally stable. Exposes `criticalTimeStep()` → per-model `dt_cr`
(valid after first `analyze`/`domainChanged`); damping shrinks `dt_cr`; needs a
lumped mass (`-lump rowsum|diagonal`) for true explicit behavior.

**Recommended apeGmsh approach.**
- apeGmsh's bridge is model-building-centric; analysis config is thin
  (`ops.analyze`, `/opensees/analysis` zone). Add an **integrator/analysis
  declaration surface** so the deck emits e.g. `integrator ExplicitBathe 0.54
  -lump rowsum`.
- **Wire `criticalTimeStep()` into an auto-dt helper** — query `dt_cr` after build,
  run at `dt = safety·dt_cr`. This is the single biggest explicit-run ergonomic
  win; users shouldn't hand-guess `dt`.
- Ensure apeGmsh emits a lumped mass for explicit runs (element `-cMass` off /
  integrator `-lump`), consistently.

### CentralDifferenceLadruno (integrator)

**OpenSees side.** `integrator CentralDifferenceLadruno [...]` — leap-frog CD done
right: correct first-step starter (`v_{n-1/2}=v0−½·dt·a0`), built-in `dt_cr`, clean
full-step velocity, βK guard. **Coupled mode was dropped** → for that case use
`NewmarkExplicit 0.5`. Shipped (PR #22), per-TU verified (full link pending the
Ladruno recorder blocker).

**Recommended apeGmsh approach.**
- Same integrator/analysis surface + `criticalTimeStep()` auto-dt as the Bathe
  integrators. In apeGmsh's explicit helpers, offer CentralDifferenceLadruno for
  pure central-difference and ExplicitBathe for sub-stepped dissipation; **do not
  expose the dropped coupled mode** — route that to `NewmarkExplicit 0.5`.

### EnergyBalance recorder

**OpenSees side.** `recorder EnergyBalance -file f [-region tag…]` → **text
sidecar**, per-region columns `KE IE DW ULW RES ERR`. The energy math is lifted
into the shared `EnergyBalanceKernel.h`, which now **also** feeds the Ladruno
recorder's energy result type: `RESULTS/ON_DOMAIN/energyBalance` + per-region
`ON_REGIONS` (via the `-G energy <regionTag…>` verb), so the same energy lands
**inside** `.ladruno`.

**Recommended apeGmsh approach.**
- **Prefer the `.ladruno`-embedded energy channel** over the text sidecar when the
  Ladruno recorder is already on — one lineage-tracked file, viewer-readable. Add a
  `Results` energy accessor (e.g. `r.energy(region=…)` reading `ON_DOMAIN/energyBalance`
  + `ON_REGIONS`).
- For the standalone recorder, a small **text → DataFrame** reader (cols
  `KE/IE/DW/ULW/RES/ERR`) is enough; route it via a `text` file-format
  discriminator, not the HDF5 reader.
- Surface **`ERR` (energy-balance error %)** as a solution-quality indicator in
  history plots / the viewer — a cheap, high-value diagnostic for explicit runs.

### Ladruno recorder (`.ladruno`)

**OpenSees side.** `recorder ladruno file -N <nodal…> -E <element…> [-G energy
<regions…>] -T dt -R region [-RN nodeRegion]` (`-RN`, WP-234: the node channel adds a
second region's nodes, so `nodes_pg` + `elements_pg` emit `region -ele` + `region
-node`; capability `recorderLadrunoNodeRegion`). **Self-describing** — elements declare basis/
quadrature, so new conforming elements record with zero recorder edits. Current
schema: chunked `[T×nIds×nComp]` time-series (replaces per-step `DATA/STEP_<k>`);
**`MODEL/LOCAL_AXES` now written** (per-class quaternion `FRAME` from the element
`localAxes` response — ElasticBeam3d wired, more beams to follow); per-stage `KIND`
(transient/static/eigen); standard-rule `QUADRATURE` by derivation +
`GLOBAL_GP_COORDS` + explicit `NDIR`; energy `ON_DOMAIN`/`ON_REGIONS` +
`MODEL/SETS`. `IntRule` enum must match `ladruno::detail::ElementIntegrationRuleType`.
Partitions: `stem.part-N.ladruno` (0-based). Option order on the recorder line does
not matter — `-G energy <regions…>` may be followed by other flags in both
openseespy and the classic Tcl exe (a Tcl-only cursor bug used to force `-G energy`
to line end; fixed, guarded by the `TCL FLAG ORDER` regression gate).

**apeGmsh side — SHIPPED** (the earlier "recommended, not built" wording was stale;
corrected 2026-09-07, TIMs no-ask finding 3): apeGmsh ships the typed
`ops.recorder.Ladruno(…)` and the `Results.from_ladruno(path, *, model=…)` reader
(`apeGmsh/results/Results.py:491`, sibling of `from_mpco`); the TIMs vault reads fields
through it. What follows is the contract that reader implements:
- `Results.from_ladruno` is keyed on `GENERATOR="Ladruno"` + `FORMAT_VERSION=1` with
  a two-version window (mirror ADR 0023) — note the `GENERATOR` string is
  `"Ladruno"`, not the old `"MPCO_Ladruno"`. Reuse the partition-merge logic (regex
  `^(?P<stem>.+?)\.part-(?P<idx>\d+)\.ladruno$`); handle chunked **and** legacy
  time-series.
- **Validate the part set (WP-165).** All `.part-N` files of one set must agree on
  `NUM_PARTITIONS` (= the glob count) and, when `RUN_ID_SCOPE != "process"`, on `RUN_ID`;
  a mismatch means stale files from an earlier run are mixed in. A stage marked
  `EMPTY_PARTITION = 1` is a valid empty contribution (zero-length `NODES`), not an error.
- **Stitching must honour `PARTITION_REDUCTION` (WP-126, schema §7.1).** A node on a
  partition interface appears in several `.part-N` files. For `NONE` results
  (kinematics), keep any one copy. For `SUM` results (`reaction*`, `unbalanced*`),
  **sum** the copies: each part holds only its own elements' share. For `UNSUPPORTED`
  (`energyBalance`), do not present a merged value. Files without the attribute
  (pre-WP-126, MPCO) fall back to the result name.
  - *Found broken 2026-09-25:* `_merge_node_slabs` (`apeGmsh/results/readers/_mpco_multi.py`)
    kept the first partition's value for every component. At a support shared by two
    partitions it reported (0, 10) where the serial run gives (20, 30), so base shear
    from stitched reactions was under-reported. The fix is an apeGmsh PR.
  - The recorder refuses `-envelope` of a `SUM`/`UNSUPPORTED` result in a partitioned run
    (warning), so a partitioned envelope is always `NONE` and first-copy stitching is
    correct for it.
- **The big one — beam orientation is now solvable from `.ladruno` directly.** The
  apegmsh-helper skill's §7.2 (*"MPCO carries no beam vecxz… don't read MPCO
  LOCAL_AXES"*) is **out of date for the Ladruno recorder**: it writes `MODEL/LOCAL_AXES`
  as a per-class quaternion `FRAME` for wired beams. So apeGmsh's `line_force` /
  section diagrams can orient straight from `.ladruno` (for wired classes) instead
  of forcing the native `/opensees/transforms` path or the deferred injection seam.
  **Recommend:** teach the `.ladruno` reader to populate
  `results.elements.line_stations` orientation from the quaternion `FRAME`; fall
  back to native `vecxz` only when `LOCAL_AXES` is absent (unwired classes). Update
  the skill note once the reader lands.
- Map the Ladruno recorder's component names onto apeGmsh's neutral `_vocabulary`
  (`axial_force`, `shear_y/z`, `torsion`, `bending_moment_y/z` + conjugate strains)
  so `line_force(…)` works without per-feature shims.
- Read the `IntRule` enum values **from the fork** (the contract point with
  `ladruno::detail::ElementIntegrationRuleType`) — don't hardcode. Pin the reader to
  `FORMAT_VERSION` and treat the schema as actively evolving.

### Analysis monitor (live `recorder Monitor`)  — **SHIPPED on apeGmsh side (#550)**

**OpenSees side.** A live streaming recorder (`08_analysis_monitor.md`). You pick
nodes/dofs/response, call `analyze(N)` once, and it streams selected nodal scalars
(disp/vel/accel/reaction) to a **SWMR-HDF5** file a separate process can tail *while
the analysis is still running* (Shape B — the engine pushes from `record()` at each
commit). Two rate gates bound the cost so it never perturbs the solve: `-every K`
(step decimation) + `-hz H` (wall-clock throttle). The append is fire-and-forget —
a slow/absent reader can never stall `analyze()`. Self-describing layout: root attrs
`FORMAT="ladruno-monitor"`/`FORMAT_VERSION=1`/`GENERATOR="Ladruno"`; `COLUMNS`
(variable-length strings, e.g. `node5.disp.dof1`); chunked/unlimited `STEP[T]`,
`TIME[T]`, `FRAMES[T×nCols]`. **One file, two lifetimes** — the live sink is also a
valid at-rest results file. v1 = nodal scalar time-histories, sequential; element/
region channels, a profiler-telemetry tee, and the parallel path are follow-ups.

> **`STEP` is a global monotonic id, not a 0-based per-analysis step.** OpenSees'
> `getCommitTag()` does not reset on `wipe()` — treat `STEP` as a monotonically
> increasing id, key plots off `TIME`/array index, and never assume `STEP[0]==0`.

**Recommended apeGmsh approach (this is the deliverable — the monitor is shipped,
apeGmsh's consumer is not).**
- **Emitter:** a typed `ops.recorder.Monitor(nodes=…, dof=…, resp=…, sink=…,
  every=…, hz=…)` (sibling of `ops.recorder.MPCO`/`.Ladruno`) that emits the
  `recorder Monitor …` line; gate at point-of-use with a "requires the Ladruno fork
  build" error on stock openseespy.
- **Live reader / viewer:** this is the actual UX — a tailing consumer that opens the
  sink `h5py.File(path, 'r', swmr=True)`, calls `ds.id.refresh()` on a timer (set
  `HDF5_USE_FILE_LOCKING=FALSE`), and pushes new `FRAMES` rows into the live plot for
  the picked channels. The eventual OpenSees-side path is a FastAPI `/live` SSE
  sidecar (Ladruno P1) → apeGmsh can either consume that SSE or tail the file
  directly; tailing the file directly is the simplest first cut.
- **At-rest reuse:** because the sink is a normal results h5, a post-run
  `Results.from_monitor(path)` (or fold into the existing reader) gives the same
  channels as a plain time-history — free, no live machinery.
- **Selection ↔ picker:** the `COLUMNS` labels are authoritative and self-describing;
  drive the viewer's channel picker straight off them (no per-feature shim).

### Embedded reinforcement (`LadrunoEmbeddedRebar` + `LadrunoBondSlip`) — **`g.reinforce` generator SHIPPED on apeGmsh side**

**OpenSees side.** A penalty **coupling** element (ELE **33005**) that ties one
discrete rebar node to a solid host element's nodes via shape-function weights, so
a rebar mesh embeds in a **non-matching** concrete mesh. **Translations-only** tie
(the bar's own axial stiffness lives on a separate `corotTruss`/beam). Axial law:
perfect bond (`-perfect kAxial`) or a `LadrunoBondSlip` τ–s law (MAT **33002**,
CEB-FIP/MC2010 backbone; `-bond matTag -bondScale πd·Ltrib`). Host-agnostic:
`-host eleTag -xi ξ η ζ` lets the host own the weights via `getInterpolationWeights`
(**3D hosts only today** — LadrunoBrick trilinear, BezierTet10 Bernstein), while
`-shape N…` accepts apeGmsh-supplied weights for any host. Plus `-kt auto`
(host-stiffness-scaled transverse penalty), `-corot` (objective under large host
rotation), `-enforce penalty|al` (augmented Lagrangian → near-exact bond at
moderate stiffness), and `-bipenalty -dtcr|-wcap` (explicit critical-time-step
control). **Full grammar, theory, responses, and use cases: [[LadrunoEmbeddedRebar_guide]].**

**Recommended apeGmsh approach (both element and `g.reinforce` generator now shipped — kept as the design reference).**
- **Ship a `g.reinforce(host=<set>, bars=<set>, bond=…, enforce=…, explicit=…)`
  generator.** This is naturally apeGmsh-side: the irreducible step is **point
  location / inverse map** (global bar point → host natural coord ξ), which apeGmsh
  owns (it has the geometry + mesh). It should:
  1. lay out longitudinal/transverse rebar as `corotTruss` (default) or beam
     elements along the bar paths, carrying the steel material
     ([[LadrunoUniaxialJ2_guide]] / [[LadrunoRebarBuckling_guide]]);
  2. for each rebar node, find the containing host element and **inverse-map to ξ**
     with a *guarded* Newton (relative tolerance, det/condition guard, explicit
     out-of-bounds policy — ADR 20 D3);
  3. emit `element LadrunoEmbeddedRebar … -host <hostEle> -xi ξ η ζ -dir … (-perfect …
     | -bond <LadrunoBondSlip> -bondScale <πd_b·Ltrib>)` — prefer **`-xi`** (host owns
     the weights, single source of truth) over emitting `-shape`;
  4. for the `-bond` path, emit the `LadrunoBondSlip` material and compute
     `bondScale = πd_b · L_trib` from the bar geometry.
- **Explicit runs:** add `-bipenalty -dtcr <dt>` (or `-wcap β`) so the stiff penalty
  tie doesn't collapse the explicit step, then wire `ops.criticalTimeStep()` (now
  accounts for the ties via the §10.6.1 seam) into the same auto-dt helper as the
  explicit integrators above.
- **2D hosts:** no element implements `getInterpolationWeights` in 2D yet, so for a
  2D quad/tri host apeGmsh must compute the **`-shape`** weights itself (bilinear /
  area coords); 3D hosts (LadrunoBrick/BezierTet10) take `-xi`.
- **General node-on-continuum ties (mesh stitch, point/part embed, frame-into-solid):
  use the fork `LadrunoEmbeddedNode` (ELE 33006), NOT the bar-in-solid rebar element.**
  `LadrunoEmbeddedRebar` is the *anisotropic bar-in-solid* tool (axial bond + transverse
  penalty); the **isotropic** node tie is `LadrunoEmbeddedNode` — see its own section below.
  (`ASDEmbeddedNodeElement` stays a valid **2D-native fallback** where no fork solid host is
  in play, but it is implicit-only and tri/tet-only.)

### General node-to-host embedment (`LadrunoEmbeddedNode`) — **`g.embed` generator SHIPPED on apeGmsh side**

**OpenSees side.** A penalty **coupling** element (ELE **33006**) — the **isotropic** sibling
of `LadrunoEmbeddedRebar` over the same kernel — that ties one constrained node to a host
element's nodes via shape-function weights, so an arbitrary node embeds in a **non-matching**
host mesh (mesh stitch, point/part embed, beam/shell-into-solid, SSI). **v1 SUPPORTED CORE =
the U translational tie + `g0` stress-free birth (no jolt on staged addition) + penalty/AL/
bipenalty enforcement + `-kt auto` conditioning** — host-agnostic (hex/tet/quad), implicit +
explicit. **UR/UP/D9/`-corot` are EXPERIMENTAL (not validated) — keep them off in the
generator.** This is the **drop-in fork upgrade** of the `ASDEmbeddedNodeElement` ties apeGmsh
already emits for non-matching meshes. **Full grammar, theory, responses, use cases (incl. the
generator contract): [[LadrunoEmbeddedNode_guide]].**

**Recommended apeGmsh approach (both element and `g.embed` generator now shipped — kept as the design reference).** Ship a
`g.embed(nodes=<set>, host=<set>, k="auto", enforce="penalty", explicit=None, staged=True)`
generator. apeGmsh owns the irreducible **point location / inverse map** (global point → host
ξ). It should:
1. for each constrained node, find the containing host element and **inverse-map to ξ** (the
   same guarded Newton as `g.reinforce`, ADR 20 D3);
2. emit `element LadrunoEmbeddedNode <tag> <cNode> -host <hostEle> -xi ξ η ζ -k auto -kAlpha 1e3
   [-enforce penalty|al] [-bipenalty -wcap β|-dtcr dt]` — prefer **`-xi`** (host owns the
   weights) on **3D** hosts; for **2D** hosts (no `getInterpolationWeights` override) compute
   the bilinear/area weights and emit **`-shape N…`**;
3. default to **U-only** (rotations free — Abaqus `*EMBEDDED REGION`-consistent) and **`g0` on**
   (stress-free birth on a staged add). Keep `-rot`/`-pressure`/`-matN`/`-corot` **off**
   (experimental, opt-in only with a "not validated" note);
4. **frame→solid moment connections:** emit a **string of ties along the embedded stub**
   (≥2 nodes spanning a lever arm) so the moment transfers as a force couple — do **not** use
   the single-point `-rot` spin tie (see [[LadrunoEmbeddedNode_guide]] §10.5).
- **Explicit runs:** add `-bipenalty -wcap β` (host-aware) so the stiff penalty tie doesn't
  collapse the step; `ops.criticalTimeStep()` accounts for the ties (host-reduced `μ`) via the
  same `getExplicitCriticalTimeStep` seam as the rebar.

### Absorbing boundaries (`ASDAbsorbingBoundary2D/3D` + `LysmerTriangle`) — **`g.absorbing_boundary` generator SHIPPED on apeGmsh side**

**OpenSees side.** Three **upstream** elements (tags 185/219/220). The two ASD
elements are a FLAC/PLAXIS-style **free-field boundary + compliant base**, *not* bare
dashpots: each element straddles the truncation interface carrying a soil-side (SS)
node column shared with the mesh and a free-field (FF) "ghost" column outside it.
In the absorbing stage it superposes a 1-D **free-field column** (K/M/Rayleigh-C on
the FF nodes), a **FF→soil traction** `σ·n` injecting the free-field motion, **Lysmer
dashpots on the relative velocity `V_ff−V_ss`** (so only the scattered field is
absorbed), and on bottom faces a **compliant base** `2ρV·v_incident`. It runs a
**one-way stage machine** (`Stage_StaticConstraint=0` penalty roller/tie for gravity
→ `setParameter stage=1` → `Stage_Absorbing`), saving the gravity reactions so the
static stress survives the switch. `LysmerTriangle` is the bare dashpot, for
implicit and explicit runs; emit it only for a build with PR #1678, `0f8624518` (before, it absorbed nothing). Its
input `eleLoad -ele $tag -type -lysmerVelocityLoader $dir` takes `2·v_incident`, the outcrop velocity, where the
ASD elements take `v_incident`. After gravity its stage goes from 1 to 3, not to 0. Its nodes need exactly 3 DOF:
on u-p soil emit extra nodes and `equalDOF $soilNode $newNode 1 2 3`. **Full theory/architecture/impl with
`file:line` citations: [[lysmer_asd_absorbing_boundaries_guide]].**

**Recommended apeGmsh approach (both elements and `g.absorbing_boundary` generator now shipped — kept as the design reference).**
- **Ship `g.absorbing_boundary(faces=…, soil=…, thickness=…, rayleigh=(aM,bK),
  base_input={…})`.** The irreducible step is geometric and apeGmsh-native:
  **extrude a conforming one-element-thick ghost layer** outward from the chosen
  domain faces — inner face reuses the existing soil boundary nodes, outer face is
  new ghost nodes (connected only to the absorbing elements), ghost width matched to
  the adjacent soil element size (it sets the free-field column stiffness `∝ lx/ly`).
- **One element per ghost brick**, node order free (the element self-sorts by
  coordinate), `btype` ORed from which **domain** faces the brick abuts — **edges and
  corners get the combined string and a single element** (`"BL"`, `"LF"`, `"BLF"`…);
  the C++ does the tributary weighting, so never overlap two.
- **Axis-aligned faces only** (3D `computeNmatrix` asserts vertical normals are ±X/±Y).
  Set `G,v,rho` from the adjacent soil (`G=E/(2(1+v))`); 2D also needs `thickness`.
- **Assign Rayleigh damping to the absorbing elements** (emit `region … -ele <absorb>
  -rayleigh aM 0 bK 0`) — **required, not optional**: `addCff` reads the element's own
  `alphaM/betaK`; without it the free-field column is undamped and resonates.
- **Input of the ASD elements is a *velocity* TimeSeries**: the incident motion = outcrop ÷ 2, not a within record. It goes
  on `-fx/-fy/-fz` of **every bottom** element, edges and corners included, and of no other; sides
  free-field automatically. Alternative: a DRM ring
  just inside the layer (full 3-D field) — then no `-fx/-fy/-fz`. Not both.
- **Layered / nonlinear soil — resolve props PER GHOST CELL.** The element is
  **linear-elastic** (no constitutive model; the free-field column never yields), so:
  give each cell the **small-strain `G₀`** of its local layer (`V_s=√(G₀/ρ)`), **not**
  a global or secant value; for pressure-dependent soil (`PDMY`/`PM4Sand`) `G₀` is
  **depth-graded** → `soil=` should accept a scalar, a per-layer table, **or a
  callable `f(x,y,z)→(G0,v,rho)`** and resolve per cell. Keep nonlinearity in the
  **interior** (place the boundary far enough out that boundary soil stays low-strain
  — warn if a nonlinear/structure region is within ~1–2 wavelengths). The
  gravity-before-`stage`-switch ordering is **mandatory** for pressure-dependent soil
  (builds `K₀` confining stress under the stage-0 roller/tie). Tune the absorber
  Rayleigh to the **small-strain** damping. Full rationale: §9.6 of the guide.
- **Staging hook:** add an analysis-side `g.opensees.stage_absorbing()` that emits
  `setParameter -val 1 -ele <absorb_tags> stage` **between** the gravity `Static`
  solve (`loadConst`) and the `Transient` block. One-way; any other transition aborts.
- **Results:** no new reader needed — these expose only scalar `eleResponse
  stage|G|v|rho|E`. **Tag the absorbing elements** so they're excluded from
  stress/contour plots (meaningless there); read boundary reactions/energy from the
  adjacent soil nodes. A `stage` probe is a cheap "did the switch fire?" diagnostic.
- **Solver hint to surface:** the ASD tangent is **non-symmetric** (one-way FF→soil)
  and **penalty**-based; default the deck to `system UmfPack`/`FullGeneral` (not
  `BandSPD`) when an absorbing layer is present, and avoid extra `fix`/`equalDOF` on
  boundary DOFs.

### LadrunoPorousOverlay family (ADR-73, PATTERN 33022) — **apeGmsh emitter TO IMPLEMENT (follow-up ADR)**

A pore-pressure field with its own life-cycle: a `LoadPattern` that owns a
separately-solved p-field over a snapshot of EXISTING solid elements
(`quad`/`SSPquad`/`stdBrick`/Ladruno solids at `ndf = ndm`, zero element
changes) and pushes `+Q*p` back on the skeleton each step. Shipped complete on
`ladruno` (P0-P4 + P3b). What apeGmsh needs to know:

- **Division of labor vs `LadrunoUP`** (apeGmsh ADR 0074's subject): the
  monolithic element is THE tool for implicit statics/consolidation on an
  intact mesh; the overlay owns element removal below the water table (fluid
  survives `remove element`), the explicit lanes, and companion-field use on
  meshes you don't want to re-mesh with u-p elements. An apeGmsh emitter ADR
  should treat 0074 + this as one porous-media family decision.
- **Emitter shape (recommended)**: `ops.pattern.LadrunoPorousOverlay(pg="Soil",
  drained=<node selection>, Kf=..., rhoF=..., perm=(...), poro=...,
  moduli=(E, nu), layers=[...], ...)` — region from an element PG, drained
  set from the `.select()` chain, `-layer` blocks from per-PG material zones.
  Plus a `ops.analyze`-family verb for `LadrunoStaggeredAnalyze` and Monitor/
  recorder `-overlay` pass-throughs. Gate at point of use (fork-only,
  `ops.capabilities()`).
- **THE modeling rules to enforce/document in the emitter** (each is a
  measured trap, [[LadrunoPorousOverlay_guide]] SS4/SS7/SS11):
  1. **ONE overlay per hydraulically connected water body** — layered deposits
     = ONE overlay + `-layer` blocks, never one overlay per layer (no flow
     between overlays; two overlays on one element = snapshot fatal).
  2. **Body-force convention**: plain `quad` `b1 b2` is FORCE/VOLUME — the
     saturated column needs `b = rho_mix * accel` (vs `LadrunoUP -body` =
     ACCELERATION). Emitting the wrong convention makes `+Q*p` cancel the
     under-scaled weight to ~zero settlement.
  3. `-moduli E nu` is REQUIRED (v1); stage flips re-set via
     `parameter $p loadPattern $tag E|nu|layerE i|layerNu i`
     (`updateMaterialStage` cannot reach a LoadPattern).
- **Two explicit lanes** (both CD-family only — `CentralDifferenceLadruno`):
  `-fsL zero` (implicit fluid solve at commit) and `-fluidUpdate explicit`
  (fully matrix-free lumped forward fluid step — no factorization anywhere).
  Under the explicit-fluid lane: `-fsL` is inert; the undrained CFL binds the
  SYNC interval `N*dt` for `-subcycle` (auto resolves N=1 — an emitter must
  not "helpfully" set N>1 there); `criticalTimeStep()` is overlay-aware
  (undrained pencil, dual-CFL folded) — size dt <= 0.5x its report; lumped
  `CentralDifferenceSMS` is the supported mass-scaling combination
  (consistent Olovsson under-delivers on the coupling mode and warns).
- **Results**: `-overlay` channels are ordinary nodal scalars
  (`overlayPressure_<tag>`, components `p`) + write-once `MODEL/OVERLAYS`
  topology; the Monitor overlay columns are `overlay<tag>.p.node<n>` in the
  standard SWMR stream. The generic `.ladruno`/Monitor readers should need
  zero or near-zero changes — verify against a sample file, don't assume.

### `LadrunoCPML` (`ELE_TAG_LadrunoCPML = 33023`, WP-199)

- **What it is on the OpenSees side**: A single unified 2D/3D **Complex-Frequency-Shifted
  Perfectly Matched Layer (CFS-PML / C-PML)** continuum and coupled Biot $u\text{–}p$
  wave-absorbing element (`ELE_TAG_LadrunoCPML = 33023`, PRs #995/#996) across all 9
  continuum topologies (`T3, Q4, T6, BT6, TET4, H8, TET10, BTET10, H20`). Uses
  auxiliary-DOF-free recursive convolution at Gauss points (`ndf = ndm` in single-phase
  mode; `ndf = ndm + 1` or Taylor–Hood vertex-linear $p$ in `-up` mode), avoiding the
  40-DOF `PML3D` / `equalDOF` tie-constraint machinery entirely.
- **Recommended `apeGmsh` approach**:
  1. **Typed element primitive `ops.element.LadrunoCPML`**: fan out over any of the 9
     cell types (`tri3, quad4, tri6, tet4, hex8, tet10, hex20`) with identity node
     ordering; emit `-shape BT6` / `-shape BTET10` when paired with `BezierTri6`,
     `BezierTet10`, or `LadrunoUP` Taylor–Hood elements so the $\xi = 0$ interface uses
     identical Bernstein–Bézier shape functions.
  2. **Multi-element PML shell generator (`add_cpml_shell` / `add_plane_wave_box(..., absorber="cpml", n_pml_layers=5)`)**:
     extrude $N_{\text{pml}} = 4\text{–}10$ elements across thickness $L_{\text{pml}}$.
     Unlike `ASDAbsorbingBoundary`, `LadrunoCPML -box` computes local penetration depth
     $\xi_m(\mathbf{x}_g)$ at every Gauss point automatically, so **all faces, edges,
     and corners share ONE physical group per soil layer** (no 17-`btype` split!).
     For half-space problems with a free ground surface at $y_{\max}$ (2D) or $z_{\max}$
     (3D), set the `-box` upper bound `yMax` / `zMax` above the free surface so
     $\xi_{\text{vertical}} = 0$ at the ground surface. Tag the outer termination boundary
     as `"CPML_Outer"` and fix all DOFs (`u = 0` in single-phase; `u = 0, p = 0` in `-up`).
  3. **Coupled Biot `-up` mode gates**:
     - Enforce the **general unsymmetric solver gate** (`UmfPack`, `SparseGEN`,
       `FullGeneral`, `BandGeneral`, `Mumps` with `SYM=0`, `Pardiso` `-matrixType 11`)
       when `up=True`, identical to `LadrunoUP`.
     - **Body-force unit convention**: in single-phase mode (`up=False`), `-body` is
       **force per unit volume** $[F/L^3]$ (matching `LadrunoBrick`); in `-up` mode
       (`up=True`), `-body` and `-fluidBody` are **accelerations** $[L/T^2]$ (matching
       `LadrunoUP`).
  4. **Staged activation**: emit `-stage 0` for static gravity / steady-seepage analysis,
     then flip via `setParameter -val 1 -ele <tags> stage` before transient analysis
     (reuses the `s.activate_absorbing()` pattern).

## Related docs (the normative detail)

This is a quick reference; the deep specs live next door:

- [[ladruno_element_contract]] — the element-side `setResponse` grammar +
  normative ordering conventions.
- [[ladruno_schema_v1]] — the on-disk `.ladruno` HDF5 layout.
- [[bezier_apegmsh_integration]] — BezierTri6 direct-drive round-trip + the
  two-environment (py3.11 apeGmsh / py3.12 fork build) split.
- [[LadrunoEmbeddedRebar_guide]] — embedded-reinforcement coupling element: full
  grammar, theory (tie, anisotropic traction, penalty/AL, co-rot, bipenalty), and
  the `g.reinforce` use cases.
- [[LadrunoEmbeddedNode_guide]] — general node-to-host embedment (ELE 33006): the
  isotropic U tie + `g0` stress-free birth + penalty/AL/bipenalty, the responses, and
  the `g.embed` generator contract (incl. frame→solid moment ties).
- [[20_ladruno_embedded_reinforcement_adr]] — embedded reinforcement ADR (D1–D6 +
  the §10 Mode-P roadmap; the guarded inverse-map contract is D3).
- [[lysmer_asd_absorbing_boundaries_guide]] — Lysmer/ASD free-field absorbing
  boundaries: full theory, OpenSees architecture/implementation, and the §9
  `g.absorbing_boundary` ghost-layer generator contract.
- [[199_ladruno_cpml_guide]] and [[199_ladruno_cpml_apegmsh_emitter_guide]] —
  `LadrunoCPML` (ELE 33023) unified 2D/3D CFS-PML continuum & coupled Biot `-up`
  wave absorber: theory, command grammar, multi-layer PML shell generator, and
  `-up` pairing rules.
- [[98_ladruno_membrane_apegmsh_emitter_guide]] — `LadrunoMembrane` (ELE 33022) &
  partial trapezoidal frame loads emitter and diagram-reconstruction contract.
- [[LadrunoPorousOverlay_guide]] — the persistent-fluid staggered overlay
  (PATTERN 33022): full command reference, init recipes, driver, explicit
  lanes, recorder channels, quirks table.
- [[LEDGER_implementations]] — authoritative class tags + shipping PRs.

## Maintenance log

- 2026-12-25 — **`ladrunoSchema` v1 capabilities**: added `asdShellPDelta`,
  `beam3dPartialLoad`, `feastModalProperties`, `forceBeamPartialLoad`, and
  `membraneDiaphragmOptions` to `kCapabilities` (`SRC/interpreter/LadrunoSchema.h`),
  pinned them in `tests/test_wp185_ladruno_schema.py`, added end-to-end Python +
  classic-Tcl capability-promise tests (`tests/test_fork_fix_capabilities.py`,
  `tests/tcl/fork_fix_capabilities.tcl`), and documented the full v1 capability
  table above so apeGmsh can replace commit-SHA tables with capability probes.
- 2026-12-11 — **LadrunoHS / LadrunoHSSmall response names** (WP-310 G18, draft): every material response
  writes `ResponseType` labels, so `.ladruno` `COMP_NAMES` and MPCO `META/COMPONENTS` stop reading `C1..Cn`;
  stress/strain headers equal ElasticIsotropic's, so mixed meshes share one bucket. Values unchanged (pinned).
- 2026-12-11 — **LadrunoHS / LadrunoHSSmall state responses** (WP-310 G17, draft): 7 new keys, ids 20-26
  (plasticStrainTensor, smallStrainHistory, smallStrainState, mobilisation, capState,
  currentStiffness, cohesion), named through G18's helper; the response row lists them with their labels.
- 2026-10-17 — Added **`LadrunoCPML`** (`ELE_TAG_LadrunoCPML = 33023`, WP-199,
  fork PRs #995/#996): unified 2D/3D CFS-PML continuum & coupled Biot $u\text{–}p$
  (`-up`) wave-absorbing element across all 9 continuum topologies (`T3, Q4, T6, BT6,
  TET4, H8, TET10, BTET10, H20`), `-box` and oblique `-plane` modes, auxiliary-DOF-free
  recursive convolution, static gravity/seepage staging (`-stage 0 -> 1`), and 3–20×
  hoisted-kernel performance speedup. Full `apeGmsh` emitter and multi-layer PML shell
  generator spec in [[199_ladruno_cpml_apegmsh_emitter_guide]].
- 2026-09-29 — **Contact (fork side only, WP-155 / [[155_pile_contact_r05]]):** the
  `contact … -mortar` grammar gains `-augment commit|request|never`, `-maxGap d`,
  `-gapOffset g0` and `-adjust [tol]` (the pile ladder R1 findings N-1/N-2/G-9).
  All absent ⇒ byte-identical. **apeGmsh exposure is TO IMPLEMENT** (proposed:
  `g.constraints.contact(augment=, max_gap=, gap_offset=, adjust=)` + the `/contacts`
  columns); until then decks can append the tokens. `-gapOffset`/`-adjust` are
  refused with `tie=True`; `-maxGap`/`-gapOffset`/`-adjust` are 3D-mortar only.
- 2026-08-05 — **CORRECTION to the `LadrunoUP` `-geom` note added earlier the
  same day (#574).** That note claimed an out-of-lane `-geom` "silently degrades
  to `linear` with a warning, it does not fail", and concluded that an emitter
  must gate `-geom` itself. **Both halves were wrong**, and the conclusion was
  backwards. Verified against source: `OPS_LadrunoUP.cpp` rejects every
  out-of-lane request as a FATAL parse error (2D `corot`, 2D `hypo`, `hypo` with
  `bbar`/TH/non-H8, `finite`, unknown token) — its own comment reads "reject
  rather than degrade so the user learns why". The degrade-to-`linear` lives in
  `upSanitizeGeomMethod` (`LadrunoUP.cpp`), which backs **direct-ctor
  construction and `recvSelf`** so a streamed `corot`+`ndm==2` cannot run
  3D-indexed loops over 2D-sized buffers; it is not reachable from the
  interpreter. Net effect for apeGmsh: **no client-side `-geom` pre-gate is
  needed** — a successful parse is proof the requested lane is active. The
  source-side usage comment was stale in the same way and is fixed in the same
  PR.

- 2026-07-20 — Added the **LadrunoPorousOverlay family** (ADR-73, PATTERN
  33022; fork PRs #575/#576/#580/#581/#582/#585 — P0-P4 + P3b all merged):
  pattern + `LadrunoStaggeredAnalyze` driver + `-overlay` recorder/Monitor
  channels + two explicit lanes (`-fsL zero`, `-fluidUpdate explicit`
  matrix-free). apeGmsh **typed emitter TO IMPLEMENT via a follow-up ADR**
  (recommended: fold into the apeGmsh ADR 0074 porous-media emission family
  next to LadrunoUP). Carried the three emitter-facing traps (one overlay per
  water body; quad `b1 b2` = FORCE/VOLUME = rho_mix*accel; parameter-route
  moduli after stage flips) and the explicit-fluid lane rules (sync-interval
  CFL under `-subcycle`, lumped-SMS-only mass scaling).

- 2026-07-13 — Added the **Biot u-p porous element** (`LadrunoUP`, ELE 33017)
  row: the apeGmsh consumer shipped (apeGmsh ADR 0074 / #793) — typed
  `ops.element.LadrunoUP` with shape-from-mesh fan-out, per-slot ndf
  inference for the Taylor–Hood shapes, and the two build gates the fork
  cannot enforce itself (straight-side pre-check; general-solver
  requirement — the ProfileSPD default silently drops a coupling block).
  *(Row merged 2026-08-05, 22 days after it was written; the `-geom` token
  was refreshed at merge time to cover the ADR-78 `corot` and ADR-79 P2
  `hypo` legs that shipped in the interim.)*

- 2026-06-29 — Added the **Contact** row (`contactSurface`/`contact`/`contactPlane`
  + `LadrunoContact` handler, ADR-41 / ADR-57). The whole contact subsystem was
  absent from this table; apeGmsh now consumes it via `g.constraints.contact`
  (NTS + mortar, face-to-face friction fully exposed, `-soft`/`-visc`/
  `-consistanttan`/`-geomtan` extensions, the `-cell` broad-phase knob),
  `g.constraints.mortar` (deprecated tie alias), and `g.constraints.contact_plane`
  (rigid analytical plane) — auto-emitting the `LadrunoContact` handler,
  serial-only (partitioned emit fails loud), neutral-`model.h5` round-trip via
  `/contacts` + `/contact_planes`. apeGmsh #722/#741/#744/#745/#746/#748/#760/#761.

- 2026-06-29 — **Edge-edge lane exposed** (apeGmsh #766). The mortar-only
  perpendicular edge-edge fallback (`-edgeedge` + the `-edge*` knobs, ADR-57
  E2–E7) now rides `g.constraints.contact(edge_edge=, edge_kn=, edge_band=,
  edge_mu=, edge_kt=, edge_cohesion=, edge_tau_max=, edge_consistent_tan=,
  edge_soft=, edge_alm=, edge_aug_tol=)`. `ContactDef` mirrors the fork's two
  fail-loud gates (`edge_edge` requires `formulation="mortar"`; the `edge_*`
  params require `edge_edge=True`); H5 round-trips via additive edge columns on
  `contact_payload_dtype` (neutral schema 2.24.0 → 2.25.0, presence-probed).
  **The whole contact subsystem is now exposed apeGmsh-side** — no substantial
  contact gap vs the fork remains.

- 2026-06-29 — **Status reconcile** — flipped the stale `TO IMPLEMENT` markers
  for the apeGmsh generators that have since shipped: **`g.reinforce`** (embedded
  reinforcement, #541/#542/#552/#553), **`g.embed`** (node-to-host embedment,
  #741/#748), **`g.absorbing_boundary`** (ghost-layer skin + `s.activate_absorbing()`,
  ADR 0054), and the **analysis monitor** consumer (#550). All four now read
  *shipped on the apeGmsh side* in both the feature table and the per-feature
  sections; the prior "TO IMPLEMENT / generator not" recommendation prose is kept
  as the design reference. Deferred apeGmsh legs noted in-row (g.reinforce R3c
  `-corot -shapeB` + partitioned-MPI emit).

- 2026-06-07 — Added **Absorbing boundaries** (`ASDAbsorbingBoundary2D/3D` +
  `LysmerTriangle`, upstream tags 219/220/185). Elements are shipped upstream; the
  apeGmsh **`g.absorbing_boundary` ghost-layer generator** + the `stage_absorbing()`
  staging hook are **TO IMPLEMENT**. Full deep dive (free-field boundary + compliant
  base, stage machine, 3D static condensation, ghost-layer contract) in the new
  [[lysmer_asd_absorbing_boundaries_guide]].

- 2026-05-30 — Created as a lean apeGmsh-facing reference. (An earlier draft
  proposed a machine-readable manifest + CI gate + a compiled `ladrunoCapabilities()`
  runtime probe + a cross-repo sync bot; dropped as over-engineered for a
  solo-owned pair of repos — the plain doc is the deliverable. Revisit a
  structured/automated contract only if a second maintainer joins, apeGmsh ships to
  external users, or apeGmsh consumes a machine-readable feature list in code.)
- 2026-05-31 — Rebased onto current `ladruno` and refreshed: class tags moved to
  the **private ≥33000 band** (old sub-300 values dead), CentralDifferenceLadruno
  shipped (PR #22), Ladruno gained chunked time-series, `MODEL/LOCAL_AXES`,
  per-stage `KIND`, and energy ON_DOMAIN/ON_REGIONS. Dropped the hardcoded numeric
  tag column in favor of pointing at the ledger — exactly the field that went stale.
- 2026-05-31 — Added the per-feature **Implementation notes & recommended apeGmsh
  approach** section (EnergyBalance, ExplicitBathe/LNVD, CentralDifferenceLadruno,
  BezierTri6, Ladruno recorder) — what's relevant on the OpenSees side + what we
  recommend apeGmsh do, grounded in the apegmsh-helper skill's seams. Added the
  `GENERATOR="Ladruno"` reader note. (These rode in after PR #27 merged + the
  recorder rename swept the doc; re-landed here against the renamed base.)
- 2026-05-31 — Added the **Analysis monitor** (live `recorder Monitor`, SWMR-HDF5,
  tag 33002) — shipped v1 on the OpenSees side, but its apeGmsh consumer (typed
  emitter + live tailing reader/viewer + at-rest `from_monitor`) is **not yet
  implemented and must be**. See [[08_analysis_monitor]].
- 2026-06-04 — Added **Embedded reinforcement** (`LadrunoEmbeddedRebar` ELE 33005 +
  `LadrunoBondSlip` MAT 33002): the element + bond-slip + full §10 roadmap (`-host`/
  `-xi`, `-kt auto`, `-corot`, `-enforce penalty|al`, `-bipenalty` + the `-cfl`
  seam) are **shipped**; the apeGmsh **`g.reinforce` generator** (inverse map → emit
  `-host -xi` primitives, `LadrunoBondSlip` + `bondScale`, `-bipenalty` for explicit)
  is **TO IMPLEMENT**. Full grammar/theory/use in the new [[LadrunoEmbeddedRebar_guide]].
  Recorded the routing rule: node-on-continuum ties (frame on a 2D boundary) go to
  upstream `ASDEmbeddedNodeElement`, not this bar-in-solid element.
