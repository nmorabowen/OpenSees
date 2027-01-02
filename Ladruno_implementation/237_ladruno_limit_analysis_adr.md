---
title: "ADR 237 — Certified finite-element limit analysis in the Ladruno fork (WP-237)"
project: Ladruno
type: ADR
status: "Accepted by the owner (2026-12-23), proposed 2026-11-18 — part 1 of the engine is merged (2027-01-01) and does not solve"
priority: high
owner: fork maintainer
wp: "WP-237 (claimed by program issue #1118)"
related:
  - "Program issue #1118: claims WP-237 onward"
  - "[[_wp237_orchestration_plan]]: work packages, roles, gates"
  - "[[87_ladruno_depth_with_width_adr]]: warrant package, merge rules"
  - "[[232_ladruno_mpm_general_driver_adr]]: the engine-with-its-own-file precedent"
  - "Fork ADR 236 (draft PR #1117): material history transfer; not a dependency of Level A"
  - "apeGmsh ADR 0136 (apeGmsh#3052, accepted and merged 2026-12-14): adaptive mesh convergence; needed from P4"
tags: [adr, limit-analysis, conic-optimization, bounds, certificate, apegmsh, wp-237]
updated: 2027-01-02
---

# ADR 237 — Certified finite-element limit analysis

> **Status.** Accepted by the owner on 2026-12-23. Part 1 of the engine is merged (#1696): it exports programs and does not solve. Each decision carries one of two marks: **[owner]** was
> decided by the owner separately, on 2026-11-18 or 2026-11-19 unless another date is given; **[proposed]** was a working default or a recommendation of this document.
> With the acceptance, the [proposed] items are the design to build to. They keep their mark, so a reader can still see which
> ones the owner decided one by one. In §19.2 the working defaults are still confirmed before the step each one names, and the
> questions listed as **Open** stay open. Orchestrator rulings recorded in the contract's §18.2 are not owner decisions, except
> R12, R15 and R16, which the owner accepted (OD4 and OD8).
>
> **Number.** Program issue #1118 claims WP-237 onward, including the lettered packages.
>
> **Checked against.** Fork claims: `cfe478254` (`origin/ladruno` on 2026-11-18), cited as `path::symbol`.
> Fork ADR 236: PR #1117 head `f7f89a4c6`. apeGmsh ADR 0136: PR apeGmsh#3052 head `668b99a44`. apeGmsh
> ADRs 0121 and 0134: `main` at `60d0517bc`. Only apeGmsh ADR text was read, not its source. The
> P0 contract is `tests/limit_interface.md` on `wp/237a-limit-contract` at `03f59c1a4` (2026-11-19), the version the
> orchestrator froze, with amendments 1 to 6 recorded after it. It is not on this branch and is
> cited as "the contract" with its section numbers.
>
> **Discipline.** Under ADR-87 an unmeasured claim is a claim. §19.3 lists what could not be verified.

---

## 0. Decision summary

| Question | Answer | Mark |
|---|---|---|
| What is built | 3D finite-element Lower and Upper bounds for perfectly plastic, associated solids, with an independent certificate | [owner] 3D; [proposed] the rest |
| Where | In the fork, as a one-shot engine behind one `limitAnalysis` command row, present in every build | [owner] fork; [proposed] the shape |
| Input | A separate versioned problem file `<stem>.la.h5`, not the Domain | [owner] O3, 2027-01-01 |
| Output | The engine's own `.ladruno` writer, not `recorder ladruno` | [proposed] |
| Materials | A `LimitMaterial` registry, separate from `NDMaterial`. Von Mises and Drucker-Prager first; Tresca and Mohr-Coulomb in P5 | [owner] O4, 2027-01-01 |
| Lower | Discontinuous linear stress on straight tetrahedra (§8) | [proposed] |
| Upper | `upper.p2d-jump-bernstein.v0` is the P0 Upper formulation; continuous P2 is a **control** (§9) | [owner] the gate and the whole-facet rule; orchestrator ruling for the formulation |
| True-3D gate | Non-structured meshes, at least three sizes, fixed and roller walls, conformal footprint, rank and residual, then certified quality (§10.1) | [owner] the gate; [proposed] its detail |
| Gap limits | Strip 0.05 and Prandtl 0.10 on the contract's gate meshes; closed; a miss is a real P0 failure (§18.2). Which Upper binds each strip is in the contract (OD3, OD7). 3D von Mises 0.30 and 3D Drucker-Prager 0.50 are **P4 exit targets**, not P0 gates, since OD5 (§19.2) | [owner] 2026-11-19, and OD7 on 2026-12-23; OD3, OD5 and OD7 after results |
| Certified | An exact affine projection, then admissible inequality repair, then every check again (§11) | [owner] admissible-only repair; [proposed] the procedure |
| Domain | Each bound carries its own `domain_claim`; box-labelled bounds first (§12) | [owner] per bound; [proposed] O5 |
| Solvers | No component that needs a licence request. No conic solver linked by default. MKL PARDISO is allowed for the solve (§14) | [owner] the rule, and MKL on 2026-12-15; [proposed] the mechanism |
| FEniCSx | An external test reference, outside the fork, in a separate private repository (§15) | [owner]; [proposed] its licence and reading rules |
| Remeshing | Level A through apeGmsh ADR 0136, with requests R1 to R6 (§17.1) | [owner] central; [proposed] the requests |
| Restart remeshing | Not a dependency of Level A; coordinated under ADR 236 (§17.3) | [proposed] |

---

## 1. Problem and scope

### 1.1 Problem

An elastoplastic analysis gives a load path, but says little about how far its peak is from the true
collapse load of the idealised problem. Limit analysis answers that question directly. For a perfectly
plastic solid with associated flow, a statically admissible stress field gives a lower bound on the
collapse multiplier, and a kinematically admissible velocity field gives an upper bound
[DPG52]. A bracket from both sides is an error statement that does not rely on a reference solution.

The fork has no such capability. A search of `SRC/`, `tests/`, `ci/` and `Ladruno_scripts/` at
`cfe478254` finds no occurrence of `limitAnalysis` or `LadrunoLimit`. Files with `limit` in their
names are unrelated (`SRC/material/uniaxial/limitState/`, the `*HSIncrLimit` integrators, and
`Ladruno_implementation/81_quadratic_hex_limit_load_measurement.md`).

### 1.2 Goal

A general oracle for fork users: certified 3D bounds, a query workflow for combined loading of a rigid
footing, an apeGmsh front and back end, and adaptive meshing that makes the bounds tight enough to use.

### 1.3 Non-goals for version 1

- Non-associated flow, softening, hardening, state-dependent strength, and history. The bound theorems
  do not hold for non-associated materials in general [DD93]. A result here is a statement about the
  associated idealisation, never about a calibrated soil model.
- Replacing elastoplastic analysis. The engine is a check on such models.
- Large deformation, seepage coupling, or dynamics.
- Reading mesh, loads, supports or footing from the Domain.
- Curved elements. The rigour arguments in §8 and §9 need straight tetrahedra.
- OpenSeesSP and OpenSeesMP. Version 1 refuses them, as `mpm` does.
- Commercial solvers or commercial reference codes, as dependencies or as gates.

---

## 2. Formulation in brief

Let `K(x)` be the convex set of admissible stresses, with support function
`d(x, D) = sup { s : D, s in K(x) }`, where `D` is a strain rate. Stress is tension positive. Loads are `t0 + lambda t1` on
surfaces and `b0` in the body. `lambda` is the multiplier.

- **Lower.** If `sigma` satisfies equilibrium with `lambda`, traction continuity, traction boundary
  conditions and `sigma(x) in K(x)` everywhere, then `lambda <= lambda*`.
- **Upper.** If `v` satisfies the velocity boundary conditions, has `W1(v) > 0`, and has finite
  dissipation, then `lambda* <= (Diss(v) - W0(v)) / W1(v)`, where `Diss` is total dissipation and `W0`, `W1`
  are the work rates of the fixed and scaled loads.

Both problems are convex. With the cones of §7 they are conic programs
[Mak06, Mak07, Kra07, BH21]. Earlier nonlinear-programming and review treatments are [LS02a, LS02b, Slo13].

The two criteria of the first phase, with `s` and `e` the deviators of stress and strain rate, `norm` the
Frobenius norm and `I1 = tr(sigma)`:

| Criterion | Yield | Admissible strain rate | Dissipation |
|---|---|---|---|
| Von Mises, `k` = shear strength | `norm(s) / sqrt(2) <= k` | `tr(D) = 0` | `sqrt(2) k norm(e)` |
| Drucker-Prager | `norm(s) / sqrt(2) + alpha I1 <= k`, `alpha > 0` | `tr(D) >= 3 sqrt(2) alpha norm(e)` | `k tr(D) / (3 alpha)` |

Outside the admissible cone the dissipation is `+infinity`. §10.4 depends on this. Both rows follow from
the definition of `d`.

---

## 3. The fork: what exists, with its limits

Every row was read at `cfe478254`.

| Asset | Use here | Its limit |
|---|---|---|
| `SRC/interpreter/LadrunoCommandTable.h::LADRUNO_COMMAND`, row `"mpm"` | one row registers the command in all engines | see W6. No workflow runs `ci/check_ladruno_commands.py` directly; the Zone-A test `tests/test_ladruno_command_registry.py` calls it and is the CI enforcement |
| `SRC/domain/pattern/ladrunoMPM/LadrunoMPMCore.h` | precedent for a pure kernel: its header says "NO OpenSees dependency", and it is unit-tested with `g++` alone | it depends on the fork's hypo-kernel header; the limit kernel would not need that |
| `SRC/domain/pattern/ladrunoMPM/LadrunoMPMIO.h::readParticleSet`, `::ParticleWriter` | precedent for a contract-checked sidecar with rule codes, and for an engine-owned `.ladruno` writer | both need `_HDF5` and refuse without it |
| `tests/mpm_interface.md`, `tests/mpm_cases.txt`, `tests/mpm_reference.py`, `tests/mpm_contracts.py` | precedent for a frozen interface, cases, an oracle and an executable contract | the C++ author must not read the oracle |
| `SRC/utility/LadrunoThreads.h::ladruno_parallelBuild`, used in `SRC/domain/pattern/ladrunoMPM/OPS_LadrunoMPM.cpp` | refusal in OpenSeesSP and OpenSeesMP | — |
| `SRC/api/packages.cpp::getLibraryFunction` | existing run-time loader for a library and symbol, on Windows and POSIX | it appends the platform suffix and was written for element and material packages; it is a precedent, not yet an adapter loader |
| `CMakeLists.txt`, `option(LADRUNO_CMS ...)` | precedent for an opt-in library; its comment requires that OFF leaves stock and serial targets unchanged at source-list level | it is OFF by default. An option cannot remove a command row (W6) |
| `Ladruno_implementation/ladruno_schema_v1.md` §2a, §3, §7.5, §9 | `.ladruno` layout, element self-description, the additive `ON_PARTICLES` precedent, version rules | §7.3 still labels `ON_DOMAIN` as deferred, although `SRC/recorder/LadrunoRecorder.cpp` creates the group; the text needs reconciling before this engine relies on it |
| `Ladruno_scripts/ladruno_recorder_tests/ladruno_format.py::validate` | executable schema | see W1 |
| `SRC/system_of_eqn/linearSOE/mumps/` | an open sparse solver in some fork builds, for a possible tailored method | parallel targets only, when `MUMPS_DIR` is defined; see §14.4 |

| # | Wall | Consequence |
|---|---|---|
| W1 | `ladruno_format.py::validate` rejects any stage `KIND` other than `transient`, `static` or `eigen`. apeGmsh ADR 0134 records that its TypeScript reader throws a whole-file layout error on an unknown `KIND` | a `lower` or `upper` stage kind would break both. §6 keeps `KIND = "static"` |
| W2 | The engine has no Domain host, so `Domain::clearAll` will not reach it. All three wipe paths (`SRC/tcl/commands.cpp::wipeModel`, `SRC/interpreter/OpenSeesCommands.cpp::OpenSeesCommands::wipe`, `SRC/interpreter/PythonAnalysisBuilder.cpp::ops_wipeModel`) call `OPS_clearAllNDMaterial` | `mpm` is reached through its `LoadPattern` host; this engine needs an explicit hook (§4.3) |
| W3 | `ci/check_manifest.py::main` is driven by new class tags. A feature with no class tag is not forced to have a manifest row | ADR-87 D1 would pass silently here unless the row is added deliberately (§16.3) |
| W4 | Zone-A installs `pytest pyyaml numpy sympy scipy h5py conan` (`.github/workflows/ladruno.yml`) and no conic solver | operator and checker tests can run in Zone-A; solver-dependent tests use a separate required lane (§16.2) |
| W5 | The repository's `COPYRIGHT` is the University of California text, limiting use and distribution by purpose | any bundling of third-party code needs a licence review; see O10. This is an engineer's reading, not legal advice |
| W6 | `LadrunoCommandTable.h` has no conditional rows. Each row is expanded in every build, and `tests/test_ladruno_command_registry.py` requires the shipped engines to register exactly what the columns say | `limitAnalysis` cannot appear only in some builds. It stays one row and refuses at run time when it cannot work (§4.3) |

---

## 4. Architecture

### 4.1 Layers

```text
apeGmsh or any writer
  geometry, labels, straight tet10 mesh, adaptive driver
      |  <stem>.la.h5
      v
Fork: limitAnalysis
  LadrunoLimitKernel.h      operators; plain arrays; no OpenSees types
  LadrunoLimitAssembler     builds a solver-neutral ConicProgram
  ConicSolver adapter       run-time, versioned C ABI; no conic solver linked by default
  writer                    .ladruno stages for Lower and Upper; program export
      |  <stem>.ladruno
      v
Independent Python checker
  rebuilds operators from the problem file, recomputes the result, issues the certificate
      |
      v
apeGmsh Results and viewer; adaptive indicators; comparisons with OpenSees models
```

**D1 [proposed].** The engine follows the shape of the MPM engine: a pure kernel, an assembler, its own
sidecar and writer, one command row. It does not extend `Element`, `NDMaterial` or an integrator. Limit
analysis has no load path, no tangent and no commit.

**D2 [proposed].** The engine does not certify itself. Only the independent checker issues a certificate
(§11).

### 4.2 Data model

```text
LimitProblem     mesh; regions (element -> material, constant unit weight);
                 labelled boundary facets; footings; dead loads
Discretisation   once per mesh: Lower and Upper operators
Query            many per mesh: support(d) | ray(F0, F1)
ConicProgram     sparse A, b, c; cones {zero, nonnegative, soc(n), psd(n)}; map back to fields
Solution         fields, multipliers, status, timings, inputs for the certificate
```

### 4.3 Command surface [proposed]

One `LADRUNO_COMMAND("limitAnalysis", ...)` row, with subcommands in the style of `mpm`: `problem -file`,
`material`, `solver`, `query`, `solve`, `output`, `export`, `info`, `reset`.

- **The row is in every build.** The table has no conditional rows, so the entry points named by the row are always compiled and linked.
- **Unavailable means a run-time refusal.** The engine's implementation may sit behind a CMake option. If it is compiled out, or HDF5 or a
  required adapter is missing, `limitAnalysis` refuses with a message naming what is missing, as `mpm particles` does without `_HDF5`. It also
  refuses in OpenSeesSP and OpenSeesMP.
- **What an engine-off build changes:** the row and its refusing entry point. Existing commands do not change.
- `export` writes the exact conic program wherever the engine is compiled, so independent solvers can run identical data.
- `wipe` must clear any process-wide state. The proposed route is a local-extern reset called from
  `SRC/material/nD/NDMaterial.cpp::OPS_clearAllNDMaterial`, the hook used by WP-104 and already reached
  by all three wipe paths. That is one upstream edit with a `vanilla/` ledger row. If the engine holds
  no process-wide state, no edit is needed; 237f decides.
- Classic Tcl is either wired or recorded as absent through the row's classic column (O9).

---

## 5. Problem file [owner, O3]

`<stem>.la.h5` is a versioned contract owned by the fork. 237a freezes it field by field, with rule
codes, as `Ladruno_implementation/232a_mpm_contracts.md` did for MPM.

It must carry: format identity and version; units; physical node coordinates; tet10 connectivity with a
stated node order; element regions; material records; labelled boundary facets with a facet kind;
footing reference points, footprints and interface laws; dead loads; and a content hash.

Why not the Domain, as the first route:

- A Lower bound needs tractions that are exact pointwise on each facet. Consistent nodal loads do not
  carry that information.
- An Upper bound needs supports and rigid footing motion imposed exactly. Penalty coupling elements do
  not do that.
- A strength record is not an `NDMaterial` state.

The fork builds its facet table from connectivity and checks straightness itself. Physical coordinates
cross the file boundary because parametric conventions differ between codes.

A later `-fromDomain` adapter may help Tcl users. Its output is an estimate unless it satisfies every
condition of §8, §9 and §11.

### 5.1 P0 record files

P0 does not use `.la.h5`. The contract's version-0 records are UTF-8 JSON with NPZ arrays (contract §15). A case on
mesh `m` has the stem `<case>.m<m>`, and its records are:

```text
<case>.m<m>.problem.json                                         and .npz
<case>.m<m>.<query>.<formulation-id>.result.json                 and .npz
<case>.m<m>.<query>.<formulation-id>.program.json                and .npz
<case>.m<m>.<query>.<formulation-id>.certificate.json
<case>.m<m>.<query>.<formulation-id>.feasibility.json
<case>.m<m>.<query>.<lower-formulation-id>__<upper-formulation-id>.bracket.json
```

- A bracket carries `lower_formulation` and `upper_formulation`. They must equal the formulations of its two certificates.
- Certificates and feasibility records are written by the checker only. Each names its checker as `{name, version}`.
- **Reserved checker names:** `schema-fixture`, for hand-made fixtures, and `procedure-demo`, for the contract's
  demonstration, whose producer and checker share an author. No gate accepts a record with either name.

`.la.h5` is the engine's file from P1 onward. Its layout, and the layout of the program that `export` writes, are in
[[237f_limit_files]]. Both stand for these records and keep their hash.

---

## 6. Output [proposed]

The engine writes `<stem>.ladruno` itself, one file per problem. **The layout is [[237f_limit_results]]**, written before the C++ writer, with
`tests/limit_result_file.py` as its executable form and [[ladruno_schema_v1]] §7.6 as the pointer in the schema.

| Data | Location |
|---|---|
| Which result it is: bound, query, formulation | attributes of the stage |
| Mesh | `MODEL/NODES`, `MODEL/ELEMENTS` |
| Lower stress at tet vertices | `RESULTS/ON_ELEMENTS/material.stress`, vertices as points |
| Velocity of the continuous P2 control | `RESULTS/ON_NODES/VELOCITY` |
| Velocity of the jump Upper, ten nodes per element | `RESULTS/ON_ELEMENTS/elementVelocity`, 30 columns |
| Upper strain rate and dissipation, optional | `RESULTS/ON_ELEMENTS` |
| Value, resultants, interior fields, apex face, status, main-solve time, settings, hashes | `MODEL/LIMIT_ANALYSIS` |

**D3 [proposed].** Lower and Upper are separate `MODEL_STAGE` groups with `KIND = "static"` (W1), one per query and formulation, and the attribute
`LIMIT_BOUND` names the side. The additions are optional groups and attributes, so the schema's §9 rules apply: `FORMAT_VERSION` stays 1, and the minor
version is 6 (§17.4).

The first version of this section differed in these points. Tests on files settled them (2027-01-01):

- **The velocity** was `ON_NODES/velocity`. apeGmsh reads only upper-case names there, and the default Upper has ten vectors per element, which no
  nodal table can hold.
- **The multiplier and resultants** were in `ON_DOMAIN/limitAnalysis`. They would be a second copy of numbers of the record, no reader shows that group,
  and a solve without a value has none. `ON_DOMAIN` stays empty.
- **The raw solver solution, the cone list and the program's hash** are not stored. Every array of the contract's result record is, so the record comes back
  with its hash, and the program can be exported again. The contract gives a program no hash of its own.
- **The recovered velocity of a Lower** is not stored, because the contract's record has no place for it.
- **The Lower multipliers** are not written by the engine: the contract defines no sign, scale or unit for them. The file has a place for them.
- **Provenance** is the producer, solver and settings of the record. `INFO/PROVENANCE` belongs to the consumer.

The three items that were open: the element group has a class name and tag of its own (decided on 2027-01-02); today's
readers pass over `MODEL/LIMIT_ANALYSIS` in silence; and `ON_DOMAIN` is not used, so its deferred text in the schema is not relied on.

Certificate results are written on the consumer side, not by the engine. The value in the file is an estimate. Only a certificate of the classification
`certified_bound` gives a bound, and the number is then the certificate's `value_certified`, not the one in the file.

---

## 7. Limit-material registry [proposed]

**D4.** A separate `LimitMaterial` registry. No new virtuals on `NDMaterial`, and no mix-in. A strength
criterion supplies a cone representation and a support function. It has no strain, state or tangent.

| Criterion | 3D cone | Phase |
|---|---|---|
| Von Mises | second-order | P0 |
| Drucker-Prager | second-order | P0 |
| Tresca | semidefinite | P5 |
| Mohr-Coulomb | semidefinite, two 3x3 blocks in the support form [MM08, Kra08] | P5 |

In 3D, Drucker-Prager is not Mohr-Coulomb. A result names its criterion, and a matched parameter set is
valid only for the state it was matched to.

A `-fromND` route may come later as an explicit table that refuses unknown classes. It never infers a
strength from a state-dependent model.

---

## 8. Rigorous Lower bound [proposed]

Field: stress linear in each straight tetrahedron, discontinuous between elements (24 unknowns per
element) [BH21 §4.2; Sloan88 and Mak06 for the lineage]. The contract names it
`lower.p1d-vertex.v0`.

| Condition | Imposed as | Why it is exact |
|---|---|---|
| Equilibrium | `div sigma + b = 0` once per element, `b` constant per element | linear stress has constant divergence |
| Interior facet | `sigma n` continuous at the facet's three vertices | traction is linear on a flat facet |
| Traction facet | `sigma n = t0 + lambda t1` at three vertices | exact only if `t0`, `t1` are linear on the facet; the contract requires that |
| Free facet | `sigma n = 0` at three vertices | same |
| Symmetry or roller | zero tangential traction at three vertices | same |
| Fixed facet | no traction condition | a support may supply any traction |
| Yield | `sigma in K_e` at four vertices | `K_e` is convex and the element is the convex hull of its vertices |
| Footing resultant | closed-form integral of the linear interface traction | force and moment integrands are polynomial on a flat facet |
| Interface law | conditions on interface traction at three vertices | the law is a convex set and the traction is linear |

**Constant-strength conditions, for both bounds.** `k`, `alpha` and the body force are constant in each
element, and each element belongs to one region. No element straddles a material boundary. Spatially
varying strength is represented by piecewise-constant element values, and the bound is then a bound for
that piecewise-constant problem. A facet between two regions is covered in §9.2.

---

## 9. Rigorous Upper bound

### 9.1 Conditions every Upper formulation must meet [proposed]

The velocity is P2 on straight tetrahedra [BH21 §4.1; YSK94 and Mak07 for the lineage].

| Condition | Imposed as | Why it is exact or safe |
|---|---|---|
| Straightness | checked; curved tetrahedra refused or explicitly straightened | a curved map makes strain rate non-linear |
| Flow rule | strain rate in the flow cone at four vertices | strain rate is linear; the cone is convex |
| Dissipation | `(V / 4) sum_i d(D_i)` | safe: see below |
| Velocity supports | eliminated or imposed exactly, no penalty | a penalty leaves an inadmissible field |
| Bonded rigid footing | all footprint nodes follow `v0 + omega x (x - x_ref)` | a rigid field is linear, so P2 represents it exactly on a flat facet |
| Work rates | exact integrals | see below |

**Dissipation is over-estimated, never under-estimated.** On a tetrahedron, `D(x) = sum_i L_i(x) D_i`,
with barycentric `L_i`. `d` is convex and positively homogeneous, so `d(D(x)) <= sum_i L_i(x) d(D_i)`.
Integrating with `int L_i dV = V / 4` gives the rule above.

**Work rates must not use the vertex rule.** `int N dV` for P2 is `-V/20` at a vertex and `V/5` at an edge
midpoint. Traction work of linear `t` against quadratic `v` is cubic on the facet and is integrated exactly.

### 9.2 Formulations in P0

Formulation ids follow the contract (its §8). A new formulation gets a new id, so existing cases keep their
meaning.

| Id | Field | Role in P0 |
|---|---|---|
| `upper.p2c-vertex.v0` | continuous P2 | **control**. It is run and reported, and it is not expected to pass the true-3D gate for `phi = 0` |
| `upper.p2d-jump-bernstein.v0` | P2 per element, with charged facet jumps | **the P0 Upper formulation**, admitted by the contract at `03f59c1a4` (orchestrator ruling R2, contract §12). It must still pass every gate |
| another element | must be proven by the same gates | admissible alternative, for example a split-element or higher-order space [Zha11]. Nothing is adopted here |

**Ownership.** 237a freezes the jump-based formulation, or a proven alternative if it fails. 237b assembles it, 237c
certifies it, and 237d measures it through the true-3D gate. It is not deferred to P5 or 237i.

**Jump formulation [proposed]**, after the discontinuous-velocity line of work [SK95, Kra05]. On a facet between elements `e-` and `e+`, `n` is the outward normal of
`e-` and `j = v+ - v-`.

- The jump acts like a thin layer with strain rate `sym(j (x) n)`, so the jump dissipation is
  `d(sym(j (x) n))`.
- Von Mises gives zero normal jump and dissipation `k norm(j_t)`. The normal jump is a quadratic that
  vanishes when its six nodal values vanish, so that condition is an exact linear equality.
- Drucker-Prager gives a convex jump cone. It is imposed on the Bernstein coefficients of §10.2.
- On a facet between regions, either side's strength is valid, because any admissible stress field satisfies
  yield on both sides. The contract uses `e-`.
- Facets on fixed walls and on bonded footprints keep exact nodal motion unless 237a admits a boundary jump
  with a stated proof.

A count gives about `14T` free unknowns for von Mises (`30T` unknowns, `4T` isochoric constraints, six
normal-jump constraints on each of about `2T` facets). Freedom is not accuracy, and the jump cones add
solver cost. Neither is established here.

P1 constant-strain tetrahedra are not a baseline. They are the classic locking case for isochoric flow
[NPR74].

---

## 10. Accepted amendments

The owner accepted A1 to A4 on 2026-11-18. The acceptance covers the four rules below. The detailed
formulation, thresholds and case values are the contract's, frozen on 2026-11-19 and changed only by amendment.

### 10.1 A1: a true-3D Upper feasibility gate [owner]

For von Mises and Tresca the flow rule forces `tr(D) = 0`. On a P2 tetrahedron `tr(D)` is linear, so that is
four equality constraints per element. By Euler's relation `E ~ N + T` on a large mesh, so unknowns minus
constraints is about `3(N + E) - 4T ~ 6N - T`. Tetrahedral meshes commonly have `T` near `6N` (recalled), which
leaves almost no margin before boundary conditions.

**Scoping probe, 2026-11-18.** Linear algebra only, with no optimiser and no bound computed. It uses no OpenSees
build. numpy 2.3.5, scipy 1.16.3, gmsh 4.15.0. Appendix A gives the method. No output file was kept, and the
table is the record.

| Problem and mesh | Tets | Free DOF | Constraints | Rank | Nullity | Relative residual of the footing motion |
|---|---:|---:|---:|---:|---:|---:|
| Thin slab, gmsh unstructured, `h = 0.14` | 612 | 2509 | 2448 | 2326 | 183 | 9.3e-15 |
| Thin slab, gmsh unstructured, `h = 0.10` | 909 | 3760 | 3636 | 3478 | 282 | 1.2e-8 |
| Thin slab, structured, `n = 8` | 384 | 1645 | 1536 | 1258 | 387 | 6.6e-15 |
| Thin slab, structured, `n = 16` | 1536 | 6881 | 6144 | 5078 | 1803 | 1.5e-14 |
| 3D square footing, structured, `n = 4` | 384 | 1101 | 1536 | 1024 | 77 | 1.1e-1 |
| 3D square footing, structured, `n = 6` | 1296 | 4209 | 5184 | 3657 | 552 | 1.2e-14 |
| 3D square footing, gmsh unstructured, `h = 0.28` | 384 | 975 | 1536 | 975 | 0 | 1.5e-1 |
| 3D square footing, gmsh unstructured, `h = 0.20` | 734 | 2070 | 2936 | 2070 | 0 | 3.8e-2 |
| 3D square footing, gmsh unstructured, `h = 0.16` | 1563 | 4716 | 6252 | 4715 | 1 | 1.3e-2 |

The probe is small, uses fixed walls only, and selects its footprint by node position. It motivates the gate and
does not replace it. **The thin slab passes, so a thin-slab pass says nothing about true 3D.** A structured mesh can
also hide the problem.

**Tracked records.** `Ladruno_files/testbed/limit_analysis/` on `wp/237a-limit-contract` holds the tracked
linear-algebra probe `p2_isochory_probe.py` and its output file. They supersede the untracked table above as the record.
That probe is not a bound. As it reports, the control locks with fixed walls but stays mobile with roller walls, so
roller cases do not discriminate locking. This ADR copies none of its numbers.

**Gate definition.** The owner accepted the gate (A1). Its detail is the contract's §11, recorded there as orchestrator
rulings R3 and R11.

| Item | Requirement |
|---|---|
| Cases | eight: `phi = 0, 10, 20, 30` degrees, each with all walls **fixed** and with all walls **roller**. `phi = 0` is von Mises; the others are Drucker-Prager matched in plane strain |
| Boxes | **one box per angle**, sized so that the plane-strain Prandtl extent of the footing (§12.2), used as a length scale, fits inside. This is conservative sizing for the 3D mechanism, not a claim about it. The contract's §11 lists the boxes and meshes |
| Footing | a bonded unit-square footing, **conformal** on the ground |
| Meshes | four independent non-structured sizes per angle, plus two refined meshes forming nested pairs |
| Kinematic test | the **checker**, not the producer, recomputes the flow and jump residual at a **witness** result, and writes the feasibility record with the witness's hash. Rank and nullity are **reported only** and never decide a verdict. `formulation_infeasible` is possible only when every `alpha = 0`. For `alpha > 0` the residual is the witness's own, and **no infeasibility verdict** is issued |
| Quality test | the kinematic test feasible, a **certified Upper and a certified bracket on meshes 0 to 4**; certified bounds monotone along the nested pair `(0, 4)`. The gap on every mesh, mesh 5 included, is recorded as the trend and gates nothing. Since OD5 (contract amendment 3, 2026-11-19, decided after results) mesh 5 and the pair `(3, 5)` gate nothing in P0; they are evidence for P4 and K1. `MAX_GAP_3D_VM` (0.30) and `MAX_GAP_3D_DP` (0.50) keep their values as P4 exit targets for adaptive true-3D. Before OD5 this row asked for the kinematic test on every listed mesh, a certified Upper at every gate size and a certified bracket on mesh 5 within those limits |

Feasibility alone does not pass. A tolerance may not be relaxed to turn `formulation_infeasible` into a pass, and
`AlmostSolved` is not success. Only records from a real checker count.

**Verdicts, per angle and wall type.** By owner decision OD2 of 2026-11-19, with the scope of contract §11.3:

- after the box correction, at `phi = 30` degrees **only two failures withhold the 3D Drucker-Prager claim at 30 degrees**: the
  gate `gap_le MAX_GAP_3D_DP`, and a missing certificate, meaning an item that fails because no gate-admissible certificate exists
  on its mesh. The case is recorded with the claim withheld, by angle and wall type, and does not trigger K2. Since OD5 no P0 gate
  is `gap_le MAX_GAP_3D_DP`, so only the missing-certificate branch can act in P0;
- at **any** angle, a failed monotonicity check between two certified values, a failed or missing kinematic record, or an invalid
  record keeps P0 open, and a contradiction (certified Lower above certified Upper beyond the floors) stops the program;
- a miss at `phi = 0, 10` or `20` degrees is a P0 failure that keeps P0 open. If no Upper formulation passes them, K2 applies;
- a failure of an exact-formulation case, or of the thin-slab strip, still stops P0.

### 10.2 A2: a jump must be proven over the whole facet [owner]

A P2 jump on a flat facet is quadratic, and so is the difference between P2 soil velocity and a rigid footing. Even all
six nodal values are not enough: with vertex values `1` and midside values `0`, a P2 function on a triangle is `-1/3` at
the centroid.

The proposed proof uses the six Bernstein coefficients:

- `c_a = j_a` at the vertices, and `c_ab = 2 j_ab - (j_a + j_b) / 2` for the edge midpoints.
- The jump is a convex combination of the `c`, because the quadratic Bernstein polynomials are non-negative and sum to
  one. If every `c` lies in the convex jump cone, the whole jump does.
- Each polynomial integrates to `A / 6`, so `(A / 6) sum_c d_j(c)` over-estimates the jump dissipation.

The condition is sufficient, not necessary. Another whole-facet proof is acceptable.

### 10.3 A3: `domain_claim` belongs to each bound [owner]

See §12. A bracket claims only the domain both of its bounds support.

### 10.4 A4: certificate repair must be admissible [owner]

See §11.2. Outside the flow cone `d` is infinite, so a finite dissipation charge cannot pay for a violated cone. The Upper
repair uses the signed conditions and a relative-interior field described there. A Lower
interior field must itself satisfy equilibrium and the fixed loads. If no admissible construction exists, the result stays
an estimate.

---

## 11. Certificate and terminology

### 11.1 What "certified" means [proposed; the Lower's speed cap owner-accepted; contract §17.5]

A value is a **certified Lower** or **certified Upper** for one problem hash, formulation id, query and `domain_claim`
when the independent checker, from the problem and result files only, has shown for the final field `x_c`, evaluated in
double precision:

1. the identity, geometry and straightness checks pass;
2. every affine row holds with residual at most `omega (sum_j abs(a_ij) d_j + abs(g_i))`, with `omega <= tau_eq`, and every
   literal-zero row holds exactly (§11.3);
3. every inequality holds on the final field: Lower stresses clear yield by a margin that covers the distance to an exactly
   admissible field; Upper signed conditions are at most the rounding margin. No flow or jump condition is merely charged for;
4. the value is the theorem's value for `x_c`, recomputed by the checker, with exact work and resultant integrals. An Upper's
   dissipation never credits a dilation that the field lacks;
5. the reported floor is `max(FLOOR_MIN_REL, rho_defect) abs(value)`. `rho_defect` is a **proved** bound on everything that the
   final field leaves open in the theorem (contract §19.6.2, §19.6.3), not a first-order estimate. At most `TOL_FLOOR_MAX` is accepted;
6. the `domain_claim` passes §12.

**Two caps belong to the claim** (contract §7, §13, amendment 6). An Upper holds up to its floor against stresses whose mean part is at
most 1000 times the reference stress that its certificate states. A Lower holds up to its floor against mechanisms whose fastest point
moves at most 1000 times faster than the mean speed at which the reference load works. Beyond a cap the floor grows in proportion.
A bracket needs neither assumption: it stretches each floor to the stress and speed of the other bound. The Lower's cap is ruling R15
of the contract, accepted by the owner on 2026-12-24 (OD8, §19.2).

This is a double-precision certificate with a reported floor. It is not interval arithmetic and not a machine proof. It
says nothing about whether the idealisation represents a real material.

### 11.2 Procedure [proposed; repair rule owner-accepted; contract §17.3, §17.4]

1. **Identity.** Check hashes, query, formulation, labels, volumes and straightness. Recompute the value or resultant from
   the candidate and compare it with the stored one; a mismatch is `value_mismatch`. A solver status is an input, never a verdict.
2. **Exact affine projection, first.** Apply literal zeros (§11.3), then the minimum-norm correction of the scaled unknowns,
   with iterative refinement. The move must stay below `TOL_PROJECTION_MOVE`, or the certificate would speak about a
   different field.
   - Lower rows: equilibrium, facet continuity, free, traction and symmetry boundaries, and unrestrained footing resultants.
   - Upper rows: fixed and roller nodes, rigid footprint, restrained components, `V = d` for `support`, isochory at every
     `alpha = 0` vertex, and zero normal jump on every Bernstein coefficient where the jump cone requires it.
   - **The Upper work normalisation is not a projection row** (orchestrator ruling R9). The value is `(Diss - W0) / W1`, which
     needs no exact normalisation, and a normalisation row would only move the field.
   - An inconsistent system keeps its residual and fails the recheck. That is the expected outcome for a locked control.
3. **Inequality repair, second**, only by an admissible construction that stays in the affine set.
   - **Lower.** Blend with a strictly admissible stress field that satisfies the same equalities at its own multiplier. Zero
     stress qualifies only when every fixed load is zero and every `k > 0`. Otherwise the field is supplied, projected and
     checked like the candidate.
   - **Upper, signed conditions.** At each `alpha > 0` vertex, `c~ = 3 sqrt(2) alpha norm(e) - theta`; at each Bernstein
     coefficient with a jump cone, `c~ = tau norm(c_t) - n . c_B`. Both are convex and positively homogeneous, and admissible
     means `c~ <= 0`. Let `m` be the rounding margin and `P` the conditions with `c~ > m`.
   - If `P` is empty, nothing is repaired. That is always so for von Mises: after projection no inequality remains.
   - Otherwise blend with a supplied field from the **relative interior**: it satisfies the same rows, has `c~ <= m` at every
     condition and is strictly negative, by `TOL_INTERIOR_MIN` of its scale, at every condition of `P`. Then
     `mu = max over P of c~ / (c~ - c~_int)`, and `mu` may not exceed `TOL_REPAIR_MAX`.
   - Conditions that the rows force to zero, such as a vertex of an element with two fixed facets, sit at zero to rounding, are
     never in `P`, and need no clearance.
   - No supplied interior field leaves an estimate (`no_interior_field` or `no_admissible_correction`). A dissipation charge is
     never a repair.
4. **Recheck the final field from scratch:** literal zeros, `omega`, `kappa_eq`, every row, and every inequality with the
   rounding margin. Any failure leaves an estimate.
5. **Value and floor.** Upper: `(Diss - W0) / W1` for ray forms, with `W1` meaningfully positive, or `Diss - W0` for `support`.
   A certified value may differ from the candidate's only by what the projection and the repair explain; otherwise it is an estimate.
6. **Pair check.** For a pair, test `Lower <= Upper`, with the floors reported and stretched as §11.1 says. A pair whose order rests
   only on a floor above `TOL_FLOOR_MAX` is `not_comparable`.

### 11.3 Residual and conditioning rules [proposed; contract §17.1, §17.2]

- **Scales.** Each unknown `j` has a scale `d_j >= abs(x_j)`: `S_ref` for Lower stresses, the value for `lambda`, and the largest
  velocity (with `ell` for rotations) for Upper unknowns.
- **Literal zeros.** A homogeneous row with one non-zero entry fixes its unknown to zero. The unknown is set to the literal `0.0`,
  removed from other rows, and the step repeats. Those rows then hold exactly. Fixed nodes are the common case.
- **Row-normwise backward error.** `omega = max_i abs(r_i) / (sum_j abs(a_ij) d_j + abs(g_i))`, with `r = A x - g`. Each row then
  holds up to `omega` times its own natural size. A componentwise form with `abs(x_j)` in place of `d_j` is not used, because a
  homogeneous row with rounding-small entries could never pass.
- **Threshold, without a conditioning factor.** `tau_eq = TOL_EQ_ROUNDING_FACTOR u`, with `u = 2^-53`. Evaluating a short row in
  double precision is accurate to a few dozen `u` of its natural size whatever the conditioning.
- **Conditioning.** `kappa_eq` is the ratio of largest to smallest non-zero singular value of the scaled, row-normalised reduced
  system, proved from a dense decomposition or from inertia counts of a sparse factorisation. Acceptance needs `kappa_eq <= TOL_KAPPA_CAP`.
  Above the cap the result is an estimate (`equality_ill_conditioned`), and the cap is not raised. Conditioning never enters the threshold.
- **What the residual is worth** (contract amendment 6). For a Lower, `load_defect` bounds the power that unbalanced loads can gain, without
  `kappa_eq`, and `move_bound = 2 kappa_eq max(norm(eta), omega)` bounds the distance to an exact field. Both must be at most
  `TOL_FLOOR_MAX`. Because `kappa_eq` grows with the mesh, both have a second evaluation in double-double arithmetic, tried when the first
  fails. For an Upper, `rho_defect` is computed from the final field alone and does not use `kappa_eq`.
- **Ranges.** Reference magnitudes, lengths and element sizes outside stated ranges are refused, so that no square under- or overflows.
- **Iterative conditioning estimate.** Where a dense decomposition does not fit, shift-invert Lanczos on `A_hat A_hat^T` finds the
  smallest non-zero eigenvalue. That matrix is singular when rows are dependent, so the shift must be **positive** and below the
  eigenvalue sought. The eigenvalues at rounding level are the dependent rows; they are skipped, and their count must equal
  `n_rows - rank`.
- **Literal zeros in the recheck.** Every literal-zero unknown must be exactly `0.0` in the final field, or the result is an estimate
  with `literal_zero_violated`.
- **Upper interior field.** Its scale `D_scale_int` must be positive. A field with no strain rate cannot clear any condition, and is
  `interior_field_invalid`.
- The contract's values are `TOL_EQ_ROUNDING_FACTOR = 64`, `TOL_KAPPA_CAP = 1e8` and `TOL_FLOOR_MAX = 1e-6`. They are
  provisional until 237c and 237d calibrate them on exact cases, change only by amendment with evidence, and never to rescue a run.
  237c reports `kappa_eq` on every gate mesh before any gate is read.

### 11.4 Terms

| Term | Meaning |
|---|---|
| **Certified bound** | met §11.1 |
| **Estimate** | everything else, including a solver's claimed optimum and an uncertified `AlmostSolved`; its reason is stated |
| **Inadmissible** | an estimate that cannot satisfy a gate |
| **Bracket** | a certified Lower and a certified Upper for the same stated problem |
| **Gap** | `(Upper - Lower) / ((Upper + Lower) / 2)` |

Write `[Lower, Upper]` only for a certified bracket. Otherwise write `estimate: L=..., U=...`. "Rigorous" means rigorous for
the stated idealisation, up to the reported floating-point floor. Every result reports its `domain_claim`, criterion,
associated-flow status and interface law.

A gate cannot pass on an estimate. A certified Lower above a certified Upper for one problem stops the program (K3).

### 11.5 Negative fixtures

Each must be rejected, with its reason code.

| Applies to | Fixture |
|---|---|
| Both | wrong load normalisation; swapped Lower and Upper labels; curved tetrahedron; mismatched problem hash; unsupported `domain_claim`; equality residual just above the threshold |
| Lower | one perturbed stress component; stress scaled by 1.01; facet traction jump; wrong gravity in equilibrium |
| Upper | `tr(D) != 0` at one vertex of an isochoric field |
| Upper | Drucker-Prager flow-cone violation at one vertex |
| Upper | footprint node off the rigid motion |
| Upper | non-zero support velocity |
| Upper | non-zero wall velocity under a zero-extension claim |
| Upper | non-zero normal jump at one facet node under isochoric flow |
| Upper | jump admissible at all six facet nodes but not across the facet, using the §10.2 example |
| Upper | wrong gravity work |
| Upper | wrong dissipation quadrature |
| Upper | non-positive reference work rate |
| Upper | a finite dissipation charge offered in place of restoring a violated cone |

Each row is discharged by a named fixture in the contract's `tests/data/limit/negative_fixtures.json`, with exactly one expected
reason code, and the contract test maps every row to its fixtures. The jump row uses a strictly dilating field whose nodal jumps are all
admissible.

A test reads the run record and compares it with the requested case, so a plausible number from the wrong case fails.

---

## 12. Domain claims

**[owner]** Each certified bound carries its own `domain_claim`. A bracket claims only the domain both bounds support.
**[proposed]** The values and rules below; O5 for the order of work.

| Value | Meaning |
|---|---|
| `box_stated` | a bound for the stated box and its exact wall conditions |
| `unverified` | extension to a wider domain is not established; for that wider domain the value is an estimate |
| `halfspace_by_zero_extension` | the admissible field extends by zero, under the conditions below |
| `halfspace_by_extension_elements` | a Lower field has a verified admissible extension; reserved until such data exists |

- **Upper by zero extension:** every truncation face is fixed and no load acts outside the mesh.
- **Lower by zero extension:** every truncation face is traction-free, all body forces are zero and no load acts outside
  the mesh.
- Roller walls can permit tangential motion, so they do not support the Upper claim.
- A fixed wall supports no Lower extension.
- With self-weight, a traction-free truncated Lower field does not extend by zero.

**Coverage, required for any half-space claim** (contract §14). A half-space problem declares its `ground` plane, its
`truncation_sets` and its `symmetry_sets`. Every exterior facet must lie on the ground plane, in a truncation set or in a
declared symmetry set, and no traction or footing facet may lie off the ground plane. Otherwise the claim is `unverified`. Without
this rule a problem with loaded or free side faces could claim a half-space bound because its base alone was listed.

**In version 0 no bracket can claim the half-space.** The Upper zero extension needs every truncation set fixed, and the Lower one
needs every truncation set free, so one problem cannot give both. Every version-0 bracket is `box_stated`. The rule is kept for
extension elements.

### 12.1 Fixed-wall box lemma

Let box `B` lie inside half-space or half-plane `H`, with the same footing, strength and loads, and no load outside `B`.
Let `lambda_B` and `lambda_H` be their collapse multipliers.

1. **Every fixed-wall mechanism of `B` extends by zero to `H`** with the same dissipation and work. So
   `lambda_H <= lambda_B`, and a certified Upper for the fixed-wall box is also an Upper for `H`.
2. **If `B` contains the support of a kinematically admissible mechanism of `H` with value `lambda_ref`**, that mechanism is
   admissible in `B`. So `lambda_B <= lambda_ref`.
3. **If `lambda_ref = lambda_H` is exact**, then `lambda_B = lambda_H`. The box bracket must contain the reference value.

The contract states the lemma with two premises: (a) a statically admissible field for the half-plane at `lambda_H`, used by the
Upper assertion; (b) a mechanism with support in the box, used by the Lower assertion. For Tresca, premise (a) is classical. For the
`phi = 20` degree strips it is proved in the contract (§16.4, amendment 5 of 2026-12-23), from the field of [Shi53] for a weightless soil with
cohesion, extended there to the surcharge case.

Result 3 is a comparison for that box. It does not change the Lower bound's claim, which stays `box_stated`.

### 12.2 Extent conditions for the strip comparison

For footing half-width `b`, with `beta = pi/4 + phi/2`, `r0 = b / cos(beta)` and `r1 = r0 exp((pi/2) tan(phi))`, the Prandtl
mechanism reaches `x = b + 2 r1 cos(pi/4 - phi/2)` from the centre and depth at most `r1`. For `phi = 0` these are `3b` and
`sqrt(2) b`.

The `(2 + pi) cu` comparison requires:

- fixed walls and base;
- a box that strictly contains that extent, with the margin frozen in the case;
- rollers on both slab faces, so that the slab reproduces plane strain;
- a weightless problem, with the load definition recorded.

With roller walls, result 2 survives and result 1 does not, so only the Lower inequality is available.

Version 1 produces box-labelled bounds, then an extent study. Extension elements come later.

---

## 13. Query design [proposed]

Let `F` be the six-component footing resultant about a declared reference point. Let `K_F` be the set of resultants the soil
can carry with dead loads fixed. `K_F` is convex, since it is the linear image of a convex set.

**Rotation scaling.** With a declared length `ell > 0`, reported coordinates are `F_hat = (Fxyz, Mxyz / ell)` and
`q_hat = (u, ell w)`, where `u` is footing velocity and `w` angular velocity. Then `F_hat . q_hat = F . u + M . w`, so power is
preserved. A support direction is reported in these coordinates, and changing `ell` changes what "direction" means but not the
set `K_F`. The `direction` that a problem file stores is `(u, w)` itself, without `ell` (contract §7).

| Query | Lower | Upper |
|---|---|---|
| `support(d_hat)` | maximise `d_hat . F_hat`; gives a point inside `K_F` | prescribe `q_hat = d_hat`; `Diss - W0` gives the half-space `d_hat . F_hat <= Diss - W0` containing `K_F` |
| `ray(F0, F1)` | maximise `lambda` with `F = F0 + lambda F1` | `q` free with `F1 . q = 1`; `lambda <= Diss - W0 - F0 . q` |
| fixed components | a ray, with the fixed components in `F0` | same |

Report `conv(lower points) subset K_F subset intersection(upper half-spaces)`. Every Upper solution also yields a half-space
with its own `q`.

Assembled operators are reused across queries on one mesh. A direction-specific adaptive mesh is allowed, because any valid
mesh gives a valid bound. Bounds combine only for exactly the same stated problem: geometry, material, interface, reference
point, `ell` and `domain_claim`.

**Interface laws.** Take `n` out of the soil, `t = sigma n` on the soil, `t_n = t . n` (tension positive), `t_t` the tangential
part, and `j = v_footing - v_soil`, with normal part `j_n` (opening positive) and tangential part `j_t`.

| Law | Traction set | Upper condition | Interface dissipation |
|---|---|---|---|
| `bonded` | no interface limit | `j = 0` | none |
| `no_tension` | `t_n <= 0`; **no interface limit on shear**, so shear is limited only by soil yield | `j_t = 0`, `j_n >= 0`: opening without slip | zero |
| `no_tension_smooth` | `t_n <= 0`, `t_t = 0` | `j_n >= 0`, `j_t` free | zero |
| `coulomb` (`mu > 0`, adhesion `c_i >= 0`) | `norm(t_t) + mu t_n <= c_i` | `j_n >= mu norm(j_t)` | `c_i j_n / mu` |

The Lower side imposes the traction set at three facet vertices. The Upper side uses the whole-facet proof of §10.2. The
contract admits only `bonded` in version 0.

The Coulomb law is associated, so sliding dilates. For real non-dilatant friction, an associated interface result is not a bound
on the physical problem.

---

## 14. Open-solver policy

### 14.1 Rule

**[owner]** No licence requests. Nothing that needs a licence goes into the fork. FEniCSx may be used outside the fork, with open
solvers.

**[proposed] reading of that rule for this feature:**

- No MOSEK code, adapter, licence check or test requirement enters the fork, nor any equivalent commercial solver. No required
  gate needs one.
- The fork's existing host toolchain, including Intel oneAPI and MKL where its build already uses them, is treated as outside the
  rule. The ruling below covers MKL PARDISO in the solve only; this wider reading was accepted with the ADR and not ruled on separately.
  New limit-analysis code in the fork does not depend on MKL.

**[owner] MKL ruling, 2026-12-15.** MKL PARDISO is allowed as the linear solver inside an open conic solver. MKL is free to use but
proprietary, and the owner ruled that it is not a "licensed solver" in the sense of the rule that excludes MOSEK.

**[proposed] What follows from the ruling:**

- Clarabel with MKL PARDISO counts as an open solver path, so its certified results are evidence for the P4 gap targets and for K1 (§18).
  This widens what K1 and §14.4 call open; the disclosure is in §19.2.
  The checker certifies the result, not the solver, so the ruling changes no certificate rule.
- No required test or gate needs MKL in order to run. The `limit-open-solver` lane stays on Clarabel with its built-in solvers, and the
  default build still links no conic solver (§14.2).
- A record must state which linear solver produced it, because the same case may not solve, or not in the budget, on another one. The
  contract does not require this yet. The PARDISO records made so far name `faer` in their settings and `mkl` only as an override, so the
  harness has to be corrected in 237d.
- Panua PARDISO needs a licence and stays excluded.

### 14.2 Mechanism [proposed]

- **D5.** The default build links no conic solver and needs no Rust.
- **D6.** A run-time adapter with a small versioned C ABI connects a solver. `getLibraryFunction` is the precedent for loading it.
- **D7.** `limitAnalysis export` always works where the engine is compiled, so a run can be solved outside the process and checked.
- How users obtain an adapter is O15: from a small repository of its own (§19.2).

### 14.3 Candidates

Licences come from the GitHub licence API on 2026-11-18 unless stated. Re-check before adding or shipping anything. This table was
built from licence metadata and project documentation; no GPL or LGPL source was opened.

| Tool | Licence | Role |
|---|---|---|
| Clarabel.rs, Clarabel.cpp [GC24] | Apache-2.0 | primary interior-point candidate, with second-order and semidefinite cones |
| faer | MIT | Clarabel's optional supernodal direct solver |
| MKL PARDISO | Intel Simplified Software License (October 2022; read from the oneMKL 2026.1 install on 2026-12-23): free, proprietary, binary only | Clarabel's optional direct solver; allowed by the owner's ruling of 2026-12-15 (§14.1); never required |
| OpenBLAS | BSD-3-Clause | BLAS/LAPACK option for Clarabel's semidefinite support (`sdp-openblas`) |
| QOCO [CA25] | BSD-3-Clause | candidate independent second-order-cone solver; not yet tried here |
| SCS [OCPB16] | MIT | first-order cross-check and large-problem experiment; not a certificate by itself |
| HiGHS | MIT | linear-program tasks only |
| CSDP | EPL-2.0 | possible small semidefinite cross-check in the harness |
| ECOS | GPL-3.0 | optional out-of-process comparison on exported programs; never linked, never required, source not read |
| MUMPS | CeCILL-C (`OTHER/MUMPS/include/dmumps_c.h`) | sparse linear solver for a possible tailored method; see §14.4 for availability |

**[proposed]** Two Clarabel build features are out of policy for adapters. `pardiso-panua` needs a separate licence, as the README of the
`pardiso-wrapper` crate says. `sdp-mkl` uses MKL as BLAS and LAPACK; the ruling of 2026-12-15 names MKL PARDISO only, so this use would
need its own owner decision before P5, and `sdp-openblas` covers the role.
The Python wheel in the development environment, version 0.11.1, solved a trivial problem with `qdldl` and `faer` and reported `mkl`
and `panua` as not available, so the MKL PARDISO runs use a wheel built from source.

No claim is made here about which solver reaches certification at scale. That is 237d's question.

### 14.4 A tailored solver

Consider a tailored interior-point method on MUMPS only when all three hold:

1. after P0's workstation test, open general solvers cannot produce a certified result on the reference 3D footing within one cluster
   node's time and memory;
2. at least 80% of solve time is in the KKT factorisation and solve;
3. a standalone test on the same reduced system is at least three times faster.

**MUMPS is not available in every build.** In `CMakeLists.txt` it is configured inside the `MPI_FOUND` branch and only when `MUMPS_DIR`
is defined; otherwise the flag is `_NOMUMPS`. `MUMPS_LIBRARIES` is linked into `OpenSeesSP`, `OpenSeesMP` and `OpenSeesPyMP`, not into
the serial `OpenSees` and `OpenSeesPy` targets. Version 1 of this engine refuses the parallel targets. A tailored method would therefore
need its own link decision, outside the default build.

---

## 15. FEniCSx stays outside the fork

**[owner]** FEniCSx may serve as an independent test reference with open solvers, outside the fork. The lane lives in a separate private
repository.

**[proposed] working rules for the lane:**

- 237e assembles the same frozen cases independently and solves them with open solvers. Agreement is judged on the same exported problem
  class and exact cases.
- Licences are checked before use. DOLFINx and UFL report LGPL-3.0 and Basix reports MIT. FFCx reports no SPDX match, so its licence file
  must be read first.
- The lane's author may read FEniCS code. Fork workers do not read it for this feature, and no code passes from that lane into the fork.
- No fork gate requires the lane. A disagreement is resolved or recorded before I1 if the lane has started.

---

## 16. Verification and warrant [proposed]

The harness follows `Ladruno_implementation/testbed/00_canonical_testbed.md` and ADR-87.

| Level | Purpose |
|---|---|
| L0 | operators: constant and linear stress, rigid motion, footing resultants, cone membership, exact work integrals |
| L0b | from P1: Python and C++ programs match entry by entry |
| L1 | checker: good fixture passes, §11.5 fixtures fail |
| L2 | identical exported programs through independent open solver paths |
| L2e | external FEniCSx assembly, when active, outside the fork |
| L3 | exact reductions, the gravity cases of §16.1 and property gates |
| L4 | true 3D: the §10.1 gate, property gates, later Tresca references |
| L5 | associated OpenSees models compared with certified brackets |
| L6 | adaptive: gap reduction, re-resolved declarations, budget and size-field fidelity |

Property gates, where a case supports them: certified Lower not above certified Upper; nested uniform refinement does not lower the Lower or
raise the Upper; rigid rotation of the problem leaves both unchanged; doubling cohesion on a weightless problem doubles both; a valid half model
matches the full model. Reference gates are one-sided, plus a frozen maximum gap, so a bound cannot pass from the wrong side.

Reference cases enter from a checked source, with date, units, load definition and tolerance. The first reference is the plane-strain strip with
`(2 + pi) cu` [Pra21], as a thin slab with matched von Mises strength, under §12.2.

### 16.1 Gravity

**Level-ground von Mises footing cases do not detect gravity errors.** Take a level free surface at `z = 0`, a footing on it, gravity along `z`,
and zero normal velocity on the other boundaries. Then gravity work is `gamma int v_z dV = gamma int grad(z) . v dV`. Integrating by parts, with
`div v = 0` and zero normal jumps, leaves only boundary terms, and each is zero because `z = 0` or `v . n = 0` there. On the Lower side, a hydrostatic
stress balances gravity with zero deviator. Zeroing gravity therefore leaves both bounds unchanged, and a mutant survives such a case.

P0 therefore requires cases where gravity changes the answer. The contract (§16.5) carries them:

| Case | Statement | Role |
|---|---|---|
| `gravity_work_rigid_motion` | rigid-motion work equals `b . (u V + w x S)` | L0 check of volume weights; the quadratic negative fixture catches wrong quadrature |
| `vm_dead_gravity_shear_layer` | dead body force along the layer, top shear load: `lambda* = k - gamma H` exactly, the Lower field being linear and the Upper band joining a rigid layer as `h -> 0` | **the designated zero-gravity mutant killer**, for both bounds |
| `dp_weighted_apex_column` | weighted Drucker-Prager column with a hydrostatic field up to the apex: `lambda* = k / (3 alpha) - gamma H` exactly, under the stated condition on `alpha` | exact gravity case for a frictional criterion |
| `vm_weighted_column_sandwich` | `sqrt(3) k - gamma H <= lambda* <= sqrt(3) k - gamma H / 2`, **not** an exact value | all four sides asserted: `L >= sqrt(3) k - gamma H`, `U <= sqrt(3) k - gamma H / 2`, `L <= sqrt(3) k - gamma H / 2`, `U >= sqrt(3) k - gamma H`; the third kills a Lower zero-gravity mutant |
| `tresca_strip_weighted_insensitive` | records that weight changes neither bound on level ground | documents the blind spot above; gates no gravity defect |

The von Mises column's static value is not its collapse load: self-equilibrated lateral stress can confine the base. The contract's
`vm_body_force_shear_block`, with a body-force multiplier, remains an exact Lower case. 237a freezes the final set.

Self-weight references for frictional soils enter only after their primary sources are checked.

### 16.2 Where tests run

**O1 [proposed].** The frozen contract, Python reference and checker live in `tests/`. Solver studies live in `Ladruno_files/testbed/limit_analysis/`.

| Lane | Runs | Solver |
|---|---|---|
| Zone-A or `static-gates` | contract, operators, checker and negative fixtures; no OpenSees build is needed for the P0 Python tests | none |
| **`limit-open-solver` (to be a required check, O17)** | L2 and the reduced L3 set on exported programs | a pinned open solver, Clarabel first, launched as a **child process** that reads the exported program and writes a solution file |
| Testbed studies | 237d's size and scale runs | open solvers; long runs launched by the orchestrator |

In `limit-open-solver` a missing or failing solver **fails the job**. It is never a skip, and `pytest.importorskip` is not used. The job is pure Python, like the
MPM contract step in `static-gates`. It reports on every pull request: a `changes` job skips it when no file of the lane changes, and a skipped job counts as
passed. Making it a required check is a branch-protection change for the owner, who decided it on 2026-12-25 (O17).

### 16.3 Warrant for the C++ family

At 237f: non-self-referential oracles; a `LIMIT` mutation family through `CMakeLists.txt::LADRUNO_MUTATE_FAMILY`, `Ladruno_scripts/mutation_gate.py::FAMILIES` and
`SRC/Ladruno_mutation.h`; a guide; both shipped interpreters or a recorded absence; ledger fragments; a banner line; and a manifest row added deliberately, with
`tag_symbol: null` if there is no class tag (W3). Mutants should fail when facet continuity is dropped, gravity is zeroed, the resultant map changes sign, or a cone
map is weakened.

---

## 17. Dependencies

### 17.1 apeGmsh ADR 0136, Level A [proposed]

Limit analysis is stateless, so each new mesh reruns the whole analysis. That is Level A of ADR 0136. **ADR 0136 currently says 2D first**: its review log records "2D
first" as confirmed, and its named S3 benchmarks are 2D. This program requires 3D, so the draft needs the requests below. They go through that ADR's process and T; this ADR
decides none of them.

| Request | Draft text at `668b99a44` | Needed | Earlier label |
|---|---|---|---|
| **R1, estimator decoupling** | D1's driver "estimates"; S1 and the Kirsch and L-shape gates of S3 rest on ZZ. INV-6 refuses "a quadratic element in version 1" | the driver takes an estimator callable that may return a plain element array, so tet10 limit fields never need ZZ | decoupling, A1 |
| **R2, non-`Results` run product** | D1: `run(fem, k)` "returns a `Results`" | `run` may return an opaque study product, here the certified bounds and fields, which the driver passes to the estimator and stop rule | new |
| **R3, stop predicate** | the loop targets an error level | a study-specific stop: certified gap, budget, stagnation, iteration limit | A2 |
| **R4, 3D size-field gate** | S2 gates name a prescribed size, the model-data refusal and a tensor path | a scalar 3D list-data gate with budget and fidelity | A4 |
| **R5, straight tet10 output** | no statement about straight second-order elements | `build` can produce straight tet10 meshes, or refuse, with straightness verified after each rebuild | new |
| **R6, later options** | D2: "It refines only"; `SizeField` is built from the old mesh | coarsening opt-in and a portable size field, when measurements call for them | A3, A5 |

**Adaptive gate I3:** 237g, C2, C3 and R1 to R5. R6 joins only if measurements show it is needed.

Kept out of ADR 0136: bound, certificate, pair and solver concepts; a fork dependency in S1 to S3; two meshes per variant row; in-session remeshing; footing-specific rules;
3D anisotropy in the first slice.

Adaptive loop (237h): build a fresh session, write the problem file, run both bounds, certify, compute element values from certified fields, test the stop, build the next
size field. Labels, supports, loads and footprints are verified after each rebuild. A failed certification is logged and not counted. The best certified Lower and lowest
certified Upper are kept only across meshes of exactly the same stated problem. Every indicator is unverified until tested for this formulation; published adaptive schemes
[Lya05, Cir08, Mun08] are starting points only.

### 17.2 apeGmsh bridge [proposed]

A separate apeGmsh ADR, ratified by its maintainer, covers the bridge. It is ADR 0147 (apeGmsh#3576), still proposed. ADR 0134 is the precedent for emission only, for the run
script after the feature is in a release named by `FORK_PIN`, and for a member Warranted only when its own `live-fork` test passes (ADR 0121 D2 and D3). Three things differ, by the
owner's decision of 2027-01-02 (§19.2): there is no OpenSees deck, no new census family, and the file writer may land before that release. All apeGmsh work goes through its T coordinator.

### 17.3 Fork ADR 236 [proposed]

**Level A does not depend on ADR 236.** The engine uses no material history, no `getHistory` or `setHistory`, and no commit primitive. No limit-analysis phase waits for it.

The restart lane is coordinated separately: ADR 236 S1 to S5 and ADR 0136 S4 to S6. ADR 232's FE-to-MPM handoff waits on the same primitive, so ADR 236 S1 must be scheduled with
the MPM program, without duplicate work. The open questions in ADR 236 §6 stay with that ADR.

### 17.4 Shared resources [proposed]

These are touched by more than one program, so changes to them merge one at a time, with affected tests rerun on the merged result.

| Resource | State at `cfe478254` | Who needs it | Rule |
|---|---|---|---|
| `.ladruno` `FORMAT_MINOR_VERSION` and `ladruno_format.py::validate` | `LadrunoRecorder::initialize` writes minor 1; the MPM `createFile` writes minor 2 (5 since WP-309); `validate` is the executable schema | 237f writer, which has 6 ([[237f_limit_results]], assigned on 2027-01-02); ADR 236 S4 (D7), which plans a minor bump and a `validate()` arm | the next minor number is assigned when the PR is ready to merge, and recorded on #1118. Each change updates the schema text, `validate()` and fixtures together |
| `SRC/material/nD/NDMaterial.cpp::OPS_clearAllNDMaterial` | carries the fork's process-wide resets | 237f, if the engine keeps process-wide state; ADR 236 INV-5 | one reset call per feature, order-independent, with a `vanilla/` ledger row |
| `SRC/interpreter/LadrunoCommandTable.h` | 36 rows, no conditional rows | `limitAnalysis`; ADR 236 D2 (`ladrunoGetHistory`, `ladrunoSetHistory`, `ladrunoCommitState`, plus a flag on the existing `ladrunoSetNodeTrial`) | one row per command, with both columns matching what every build registers (§4.3) |
| apeGmsh `FORK_PIN` | names one fork release; ADR 0134 requires its keys to move together | L4; D6 (ADR 0136 S4); other fork-backed bridge work | T sequences every move. One move may carry several features, and each member still needs its own `live-fork` pass |

---

## 18. Phases and kill criteria [proposed]

### 18.1 Phases

| Phase | WP | Delivers | Exit |
|---|---|---|---|
| P0 | 237a to 237e | contract, Python reference, checker, solver study, external reference | §18.2 |
| P1 | 237f | C++ kernel, assembler, command, export, writer, adapter | L0b identity for every P0-admitted formulation; checker certifies engine output; mutation lane fails on operator faults; a build without the engine differs only by the command's refusing entry point, and existing commands are unchanged; shipped interpreters handled or absence recorded |
| P2 | L1 to L5 of apeGmsh ADR 0147 | bridge and reader | same problem hash as the contract's builder; stock refusal in the run script; problem file and script written together or not at all; `Results.limit` fixtures; `live-fork` proof on the pin |
| P3 | 237g | V-H-M and 3D queries | strip V-H and V-M certified brackets; sliding correct for the stated interface; query reuse measured; one six-component 3D demonstration labelled by criterion and domain |
| P4 | 237h | adaptive 3D | I3; certified gap falls at fixed budget on references, and the true-3D cases reach `MAX_GAP_3D_VM` 0.30 and `MAX_GAP_3D_DP` 0.50 at a fixed budget (OD5); K1 is judged here (§18.3); every counted iteration passes the checker and re-resolution; best bounds tracked correctly; 3D size-field fidelity proven |
| P5 | 237i | semidefinite criteria and richer interfaces | cone maps agree with principal-stress evaluation; rough circular Tresca bracketed against its checked reference [ES60]; Mohr-Coulomb reduces correctly to plane-strain references; open-solver cost measured |
| P6 | 237j | performance and advanced meshing | each item shows measured gain over P4 |

### 18.2 P0 exit

P0 is complete only when all of these are demonstrated:

1. The orchestrator has frozen 237a, including the admitted Upper formulation or proven alternative.
2. L0, L1, L2 and L3 pass. Python-to-C++ identity is not part of P0.
3. The certified fixed-wall thin-slab bracket contains `(2 + pi) cu`, under §12.1 and §12.2.
4. Each reference bracket meets its **closed maximum gap** on its gate mesh. By owner decision of 2026-11-19 the limits are
   `MAX_GAP_STRIP` 0.05, `MAX_GAP_PRANDTL` 0.10, `MAX_GAP_3D_VM` 0.30 and `MAX_GAP_3D_DP` 0.50, with the gate meshes as listed in
   the contract. **A miss is a real P0 failure.** They are closed from the 237a review-fix commit `09a0afebe`: no limit moves and no
   gate mesh changes.

   **That closure did not hold for the 3D limits.** Later on 2026-11-19, after mesh-4 and mesh-5 results had been seen, the owner
   decided OD5 (contract amendment 3; this ADR's §19.2): the true-3D gate no longer uses mesh 5, and `MAX_GAP_3D_VM` and `MAX_GAP_3D_DP` keep
   their values as P4 exit targets, not P0 gates. The strip and Prandtl limits and gate meshes did not move.

   **Chronology.** This ADR asked for each limit before the first solve of its case. That did not happen. The first contract
   (`7909baa4e`, 2026-11-18) had no limits; uncommitted estimates were then run; the limits and gate meshes first appeared in
   `32c5a1842` (2026-11-18), the same commit that recorded those estimates; `09a0afebe` (2026-11-19) replaced the 3D
   Drucker-Prager gate meshes with per-angle boxes, on which no solve had been run, and the owner accepted the limits as disclosed.
   OD5 then moved the 3D limits and the 3D gate meshes after results (contract §19.3). OD6 shifted two nodes of one `phi = 10` gate
   mesh by 9.3e-7, and OD7 made continuous P2 a control on the Prandtl cohesion strip, both after results (contract §19.4). The
   contract's §18.3 is the record.
5. The true-3D gate of §10.1 passes at both the kinematic and the certified-quality steps, with the 30-degree Drucker-Prager rule
   of the owner's decision of 2026-11-19.
6. The gravity cases of §16.1 pass, and the gravity mutants fail.
7. Every §11.5 fixture is rejected.
8. Property gates pass for each P0 case where they apply.
9. The solver study states which open path certifies at what size and records the K1 evidence. K1 itself is judged at P4 (OD5).
10. Exported programs replay through a second solver path, and the `limit-open-solver` lane is green.
11. If 237e has started, any mismatch with FEniCSx is resolved or recorded before I1.

### 18.3 Kill criteria

| Kill | Trigger | Action |
|---|---|---|
| K1 | no open path (§14.1 says what counts) certifies 3D Lower and Upper at about 20,000 tetrahedra, within one hour and one workstation's memory, for **each of `phi = 0, 10, 20, 30` degrees** (`phi = 0` is von Mises; the others are plane-strain-matched Drucker-Prager). The size, time and angles are provisional until frozen. **Judged at P4, not at P0 exit**, since OD5 (2026-11-19); P0 records the evidence (§18.2 item 9). Action restated by the owner on 2026-11-19 | at P4 exit, if no open solver path certifies 3D Lower and Upper bounds at that size within that budget, stop and choose between reformulating, a tailored open solver, or a smaller scope. A reduced scope that drops `phi = 0` is an owner decision |
| K2 | the thin-slab strip fails after operator tests pass, or no Upper formulation passes the true-3D gate at `phi = 0, 10, 20`. A 30-degree Drucker-Prager miss after the box correction withholds that claim instead (§10.1) | stop and rethink the formulation |
| K3 | certified Lower above certified Upper for one problem | stop the program |
| K4 | solver integration disturbs the default build | keep or repair the run-time adapter before going on |
| K5 | after adaptivity, the certified gap cannot separate the result it must judge. Read since 2026-12-25 as a certified gap above 0.20 (§19.2) | label the 3D result limited evidence and ask the owner |

A failed gap gate keeps P0 open but is not a kill rule by itself. Thresholds are not tuned to reach a reference, and neither is an element, tolerance or mesh rule.

---

## 19. Risks, decisions, sources

### 19.1 Risks

| Risk | Consequence | Mitigation |
|---|---|---|
| No Upper formulation passes the true-3D gate | no usable Upper for low-friction criteria on general meshes | control plus candidates in P0, K2 |
| Jump cones are expensive | the program grows and solvers reach their limits sooner | 237d measures; selective jumps; §14.4 |
| Interior-point accuracy | solutions may not repair into certificates | scaling, formulation work, checker as the only judge, K1 |
| No strictly admissible repair field | valid-looking results stay estimates | a stated construction per case; the result stays an estimate otherwise |
| 3D program size | memory and time limit the mesh, so gaps stay wide | 237d; adaptivity; §14.4 |
| Wide fixed-mesh gaps | a bracket is true but not useful | frozen maximum gaps; P4; K5 |
| A gravity error passes level-ground cases | wrong self-weight results look validated | §16.1 |
| Reference and engine share an error | agreement proves nothing | separate authors, frozen contract, independent checker, external lane |
| Misread as a soil-model result | an associated bound is applied to a non-associated problem | required labels (§11.4), non-goals |
| Domain misstatement | a box result is cited as a half-space result | per-bound claims (§12) |
| Shared-resource collision | format, wipe, command or pin changes conflict | §17.4 |
| Reader breakage | `.ladruno` additions break existing readers | D3, fixtures before relying on readers |
| Licence drift | a dependency changes terms | re-check before adding or shipping (§14.3) |
| ADR 0136 stays 2D-first | the adaptive phase slips | R1 to R5; P0 to P3 do not depend on it |

### 19.2 Decisions

**Closed by the owner, 2026-11-18.** Former O16: amendments A1 to A4 accepted. Former O11: the FEniCSx lane lives in a separate private repository.

**OD1 and OD2, closed by the owner, 2026-11-19.** These are the contract's decision labels (its §18.1). The `OD` prefix keeps them apart
from this ADR's working defaults O1 and O2 below.

- **OD1.** The gap limits and gate meshes are kept as disclosed and closed (§18.2 item 4). A miss is a real P0 failure.
- **OD2.** After the box correction, a 30-degree 3D Drucker-Prager miss of the kinds listed in §10.1 withholds that claim, recorded by
  angle and wall type. Exact-formulation failures still stop P0.

**OD5, decided by the owner on 2026-11-19, after results** (contract amendment 3, its §19.3; OD3 and OD4 are in the contract's
§18.1). The true-3D P0 gate is a certified Upper and a certified bracket on meshes 0 to 4, with monotonicity along `(0, 4)`.
Mesh 5 gates nothing in P0 and stays as evidence for P4 and K1. `MAX_GAP_3D_VM` 0.30 and `MAX_GAP_3D_DP` 0.50 keep their values
as P4 exit targets for adaptive true-3D. K1 is judged at P4. Strip and Prandtl limits, OD2 for missing certificates, and the
refusal rules are unchanged.

*Disclosure.* This was decided **after** results were seen, and it reverses the closure that OD1 stated for the 3D limits. The
evidence, on `upper3d_{fixed,roller}_phi00` with `clarabel-faer` (Clarabel 0.11.1) and the WP-237d driver `solver_study.py` at
`17ee1b4fc`: on mesh 4 (1,944 tets) the certified jump Upper is 9.24394 (fixed) and 9.23579 (roller), the certified Lower 3.34843
and 3.34841 (presets of `00697e62e`), so the certified gap is about 0.94; on mesh 5 (22,720 tets) the jump Upper took 10,808 s and
31.7 GB (fixed) and 9,475 s and 30.9 GB (roller), the checker refused both for capacity (about 370,000 rows, above its 250,000-row
limit), and no Lower was solved. Mesh 4 refines mesh 0 and is coarser than mesh 3 (2,840 tets); mesh 5 refines mesh 3. The
owner's reason: mesh-5 gaps cannot be certified in P0 because of checker capacity and solve cost, and the 3D gap targets belong
with adaptive meshing (P4), where they mean something at a fixed budget.

**OD6 and OD7, decided by the owner on 2026-12-15 and 2026-12-23, after results** (contract amendment 4, its §19.4).

- **OD6.** Two nodes of the fixture `upper3d_phi10_d` move by 9.3e-7 onto their neighbours' line, so that the checker can prove the rank of the
  refined mesh. This changes the hashes of meshes 3 and 5 of both `phi = 10` cases; earlier records on them stop counting.
- **OD7.** Continuous P2 is a non-binding control on `dp_prandtl_cohesion_thin_slab`, as OD3 decided for the Tresca strips. The surcharge
  case still binds it, and `MAX_GAP_PRANDTL` stays 0.10.

*Disclosure.* Both came **after** results. OD6 was approved after the checker had refused the fixed-wall `phi = 10` mesh-5 Lower, and after
certified values on the old meshes 3 and 5 had been seen. It supersedes OD1's closed gate meshes for that one file. For OD7 the gate mesh
had been certified by the 237c checker of that day: gap 0.080 for the jump pair and 0.117 for the continuous-P2 pair, against 0.10. On those
values the decision turns a gate that failed into one that the jump pair passes. The reason is that continuous P2 is the control
formulation, and more computing on the closed gate mesh does not change 0.117. The values are evidence for the decision, not a P0 pass: P0
still needs every gate row certified by one reviewed checker version. They are in the contract's §19.4.

**OD8, decided by the owner on 2026-12-24, after results** (contract amendment 6, its §18.1, §18.2 and §19.6). The owner accepts rulings R15 and
R16 of the contract as written. Neither moves a gap limit, gate line or gate mesh.

- **R15** gives the certified Lower claim its speed cap (§11.1). The earlier claim had none, but its proof used a premise that the rounded
  coordinates of refined meshes do not meet.
- **R16** tightens records and `support` queries after the review of checker 0.3.0. It moves no limit. One part, the weight of a footing
  rotation in the rounding rule, does not tighten; it makes that rule independent of the unit of length.

*Disclosure.* Both rulings were written, and accepted, **after** all stored results were known. The cap of 1000 was set after the speed ratios of
the stored Uppers had been seen; they lie between 2 and 20. R16's limit on the change of value was set at 100 after the largest stored quotient,
28, had been seen. The checker that implements both rulings, version 0.3.1, had already certified again every result that an earlier version had
certified when the owner decided. Checker versions 0.1.0, 0.2.0 and 0.3.0 are withdrawn, because reviews found certificates that were false on constructed
documents or at extreme scales. No false certificate was found for a stored gate result. Values that this ADR quotes as certified by
237c were written by withdrawn versions and count as evidence for the decision they accompany, not for a gate.

**MKL PARDISO allowed for the solve (2026-12-15), and this ADR accepted (2026-12-23), both by the owner.** The ruling and what follows from it
are in §14.1.

*Disclosure.* Both came **after** results. The MKL question was put with a measured comparison on the mesh-5 Lower of `upper3d_fixed_phi10`
(PARDISO 439 s and 2.7 GB, `faer` 3,212 s and 17 GB, neither certified), the day after #1118 recorded that no mesh-5 Lower existed. The
acceptance moves no limit, gate line or kill threshold. The [proposed] reading in §14.1 does widen what counts as an open path in K1 and in
§14.4, because Clarabel with MKL PARDISO now counts.

**K5 as a number, and the first target, decided by the owner on 2026-12-25, after results.**

- **K5.** A bracket catches an error of a finite-element analysis only above about half its gap. An angle meets K5 when both bounds are certified on
  one mesh with a gap of at most 0.20, which catches errors of about 10 %. Until then its 3D result is labelled limited evidence. The P4 gap limits
  `MAX_GAP_3D_VM` and `MAX_GAP_3D_DP` do not move.
- **Target.** A bonded square footing of 2 m on associated soil with weight, a 10 kPa surcharge and `phi = 20` degrees. The weightless
  `phi = 20` footing of the contract is the first step. The fork's `Ladruno_files/testbed/hypo_bearing` footing, which was named before, cannot be
  bracketed as it stands: its flow is not associated, so the Lower would not hold, and its footing is smooth, which the contract does not cover.

*Disclosure.* The best certified gaps on one mesh were known, by checker 0.3.1, fixed and roller walls: 0.147 and 0.202 at `phi = 0`, 0.143 and 0.166
at 10, 0.238 and 0.245 at 20, 0.402 and 0.402 at 30 degrees. So the bar passes `phi = 10` and one wall type at `phi = 0`. The 0.143 needed 25,169
tetrahedra; the same case has 0.201 at 12,896. In the first comparison, on the roller case at `phi = 10`, the bracket rejected finite-element
meshes that were 27 % and 3 % above the Upper and passed one still about 5 % too high. These runs are not in this repository.

**Three more decisions of the owner, 2026-12-25.**

- **237f stays on hold** until the target above has a certified gap of at most 0.20. The time goes into the conic solve, the clearance solves and the
  Python checker, and the engine speeds up none of them. First come a Lower solve that is reliable near 20,000 tetrahedra, `phi = 20` under the bar,
  a compiled version of the checker's slow part, and a route for `phi = 0`.
- **A bracket may take its two bounds from two meshes**, in principle. Each bound holds for the body and not for its mesh. It needs a contract amendment
  with a hash of the problem without its mesh, a new checker version and its review. Until then a bracket has one mesh, for K5 too. This was decided
  after results: the best pairs known give 0.201 (roller) and 0.231 (fixed) at `phi = 20`.
- **O17: `limit-open-solver` becomes a required check** once the five WP-237 pull requests are merged and the job reports on every pull request. A
  path filter used to leave it out of most of them, and a required check that never reports would block them. The workflow no longer has that filter
  (§16.2). The branch-protection setting comes last.

**The checker is not compiled, and 237f resumes, decided by the owner on 2026-12-28, after results.** This replaces "a compiled version of the
checker's slow part" in the order above.

- **Checker 0.3.2** is the next step. It gets a better elimination order, the smallest cut of each piece instead of a whole layer of it, and it no longer
  proves the conditioning a second time for the interior field, which is judged by its own residual and move. No rule, tolerance or document
  format changes, so certificates of 0.3.1 stay valid.
- **237f follows it.** Both conditions are met: the target footing has a certified gap of 0.170 (roller) and 0.177 (fixed), and `phi = 0` has a route, one
  eighth of the footing by symmetry, with 0.061 and 0.060.
- **Checker 0.4.0 waits until a problem needs it.** It would keep the footing's six unknowns apart, which large `phi = 0` Uppers without symmetry need, and it
  asks for a contract amendment. Brackets from two meshes wait with it.

*Disclosure.* The decision rests on measurements with a patched copy of 0.3.1, which certify nothing: the check of the target's Lower at 38,584 tetrahedra went
from 27 to 4 minutes and from 32 to 10 GB, with the same value to 2e-8. The certified gaps above were known. These runs are not in this repository.

**The engine, decided by the owner on 2027-01-01.** P1 starts with these five.

- **Two pull requests, the first without a solver.** Part 1 is the problem file, the kernel, the assembler, the command and `export`. It is done when the
  exported program is the Python reference's program, entry by entry. Part 2 is the solver adapter, the solve steps and the `.ladruno` writer, after a
  contract annex that writes the solve steps down.
- **O3: the engine reads its own problem file**, not the Domain.
- **O4: von Mises and Drucker-Prager first**; Tresca and Mohr-Coulomb stay in P5.
- **O9: `limitAnalysis` also works in classic Tcl** (`OpenSees.exe`). It refuses in OpenSeesSP and OpenSeesMP.
- **O8: yes, a model of another family reviews part 1** before its merge (ADR-87 D4). The reviewer is Gemini.

**Part 2 and the bridge, decided by the owner on 2027-01-02.**

- **Part 2 comes in two pull requests.** 2a solves one program, with the adapter and the `.ladruno` writer. 2b adds the solves that friction needs. A new
  author writes both, one who has read neither the reference nor the prototypes (#1118).
- **O15: the solver adapter has a small repository of its own**, private at first. Clarabel's built-in linear solver is always in it, and it uses MKL
  PARDISO when the computer has it. MKL is neither shipped nor required (§14.1). Proposed, not decided: built files for Windows and Linux.
- **O6: no new apeGmsh family.** A limit problem uses no tag, node or material of a deck, so the bridge is a class outside the registry of commands
  (apeGmsh ADR 0147, D2).
- **The fork ships the checker with its releases, and the user runs it.** apeGmsh reads certificates and never writes one.
- **The problem file gets an optional group `PROVENANCE`**, text attributes outside the hash that say where the problem came from: the program that wrote
  it, and the `c`, `phi` and mesh behind its numbers. It must be in before the first fork release with the engine: a released reader refuses
  unknown names, so later it would cost a new format version. It is in the layout since 2027-01-02 ([[237f_limit_files]] §2.9). Attributes that the
  page does not list are accepted in this group only, so a later one needs no new format version (proposed in #1805, to be confirmed by the owner).
- **The bridge's file writer may land before that release.** Only the run script refuses an OpenSees without `limitAnalysis` (§17.2).
- **The results file:** a class of its own for the mesh, and a solve without a value never removes an earlier value ([[237f_limit_results]] §11).

**Working defaults, proposed, not decided one by one.** They are the design to build to since the acceptance, and each is still confirmed
before the step it names. The acceptance does not start P1: the owner decided on 2026-12-23 that the C++ engine (237f) waits for P0 exit and
a provisional K1 table for the four angles, on 2026-12-25 that it waits for the first target, and on 2026-12-28 that it follows checker 0.3.2 (above).

| ID | Default | Confirm before |
|---|---|---|
| O1 | P0 contract, reference and checker in `tests/`; solver studies in `Ladruno_files/testbed/limit_analysis/` | first push; in use since 2026-11-19 |
| O2 | Fork ADR 237; apeGmsh limit ADR through T; amending ADR 0136 | the dependent step |
| O3 | Separate problem file for the engine | P1; confirmed by the owner on 2027-01-01 (above) |
| O4 | Von Mises and Drucker-Prager first; Tresca and Mohr-Coulomb in P5 | P1; confirmed by the owner on 2027-01-01 (above) |
| O5 | Box-labelled bounds first, extent study, extension elements later | any half-space claim |

**Open.**

| ID | Question | Recommendation | Needed by |
|---|---|---|---|
| O6 | New apeGmsh families or a token under `analysis` | decided on 2027-01-02: neither, a class outside the registry (above) | L1 |
| O7 | Amend apeGmsh#3052 before acceptance, or follow up | overtaken: #3052 was merged as accepted on 2026-12-14, so any further request is a follow-up | C0 |
| O8 | Is an ADR-87 D4 out-of-family verdict required | decided yes on 2027-01-01, for part 1 of 237f (above) | 237f merge |
| O9 | Classic Tcl wired or recorded absent | decided on 2027-01-01: wired (above) | 237f |
| O10 | A separate licence for the OpenSees-free kernel | keep the option open; seek advice first | external release |
| O12 | Do fork merges stay with the owner, or are they delegated | owner unless the program issue says otherwise | first ready-flip |
| O13 | ADR 236 §6 questions | decide in D0; coordinate S1 with MPM | D1 |
| O14 | ADR 0136 questions: Level A first, driver location, Bezier gate | ADR 0136 was accepted on 2026-12-04 and merged on 2026-12-14; confirm that it settles all three | C0 |
| O15 | How run-time solver adapters are distributed | decided on 2027-01-02: a small repository of its own (above) | 237f part 2 |
| O17 | Make `limit-open-solver` a required check | decided yes on 2026-12-25 (above); the workflow is ready, the branch-protection setting is the last step | I1 |
| O18 | Confirm the FEniCS reading rules of §15. (MKL PARDISO for the solve was ruled on by the owner on 2026-12-15; the toolchain reading came with the acceptance, §14.1) | as written | 237e |

### 19.3 Unverified or partly verified

- **Literature.** Bibliographic data below were checked against Crossref or arXiv on 2026-11-18. Of the papers, only [BH21] was read for content, in its arXiv version. Attributions to the
  others are from memory and are marked `(m)` in the list.
- `T` near `6N` for production tetrahedral meshes (§10.1): recalled.
- Applicability of [Zha11]: title and metadata only.
- The jump formulation's accuracy and cost: since 2026-12-24 it is certified on every P0 gate mesh by checker 0.3.1, which its review admitted
  (WP-237d, PR #1348, `solver_study_results/summary.md`). On mesh 5, which gates nothing, only the two `phi = 10` cases certify.
- Premise (b) of the strip lemma, the mechanism inside the box, at `phi = 20` degrees: recalled, not proved (§12.1).
- Solver reach at scale and `AlmostSolved` behaviour: only the runs quoted in §19.2 are given. This repository holds no reproducible record
  at scale.
- The rough circular reference value is not stated here. It is entered in P5 after checking [ES60].
- Square-footing references [Sal04, Lya07] are candidates only; values and conditions are unchecked.
- A self-weight strip reference (Martin's `N_gamma`, IACMAG 2005) was not found in Crossref and is unverified.
- Licences of FFCx and Mmg (GitHub reports no SPDX match) and gmsh, CVXOPT and Hypatia: not verified here.
- Reader behaviour for the `.ladruno` of the engine: tested on files of the Python writer (2027-01-01, [[237f_limit_results]] §9), not on one of the C++
  writer, and not in the viewer's window.

### 19.4 References

| Key | Reference |
|---|---|
| DPG52 | Drucker, Prager, Greenberg (1952). Extended limit design theorems for continuous media. *Q. Appl. Math.* 9(4), 381-389. doi:10.1090/qam/45573 (m) |
| Pra21 | Prandtl (1921). Über die Eindringungsfestigkeit (Härte) plastischer Baustoffe und die Festigkeit von Schneiden. *ZAMM* 1. doi:10.1002/zamm.19210010102 (m) |
| ES60 | Eason, Shield (1960). The plastic indentation of a semi-infinite solid by a perfectly rough circular punch. *ZAMP* 11(1), 33-43. doi:10.1007/BF01591800 (m) |
| NPR74 | Nagtegaal, Parks, Rice (1974). On numerically accurate finite element solutions in the fully plastic range. *CMAME* 4(2), 153-177. doi:10.1016/0045-7825(74)90032-2 (m) |
| Sloan88 | Sloan (1988). Lower bound limit analysis using finite elements and linear programming. *IJNAMG* 12(1), 61-77. doi:10.1002/nag.1610120105 (m) |
| DD93 | Drescher, Detournay (1993). Limit load in translational failure mechanisms for associative and non-associative materials. *Géotechnique* 43(3), 443-456. doi:10.1680/geot.1993.43.3.443 (m) |
| YSK94 | Yu, Sloan, Kleeman (1994). A quadratic element for upper bound limit analysis. *Eng. Comput.* 11(3), 195-212. doi:10.1108/02644409410799281 (m) |
| SK95 | Sloan, Kleeman (1995). Upper bound limit analysis using discontinuous velocity fields. *CMAME* 127(1-4), 293-314. doi:10.1016/0045-7825(95)00868-1 (m) |
| LS02a | Lyamin, Sloan (2002). Lower bound limit analysis using non-linear programming. *IJNME* 55(5), 573-611. doi:10.1002/nme.511 (m) |
| LS02b | Lyamin, Sloan (2002). Upper bound limit analysis using linear finite elements and non-linear programming. *IJNAMG* 26(2), 181-216. doi:10.1002/nag.198 (m) |
| Kra05 | Krabbenhøft, Lyamin, Hjiaj, Sloan (2005). A new discontinuous upper bound limit analysis formulation. *IJNME* 63(7), 1069-1088. doi:10.1002/nme.1314 (m) |
| Lya05 | Lyamin, Sloan, Krabbenhøft, Hjiaj (2005). Lower bound limit analysis with adaptive remeshing. *IJNME* 63(14), 1961-1974. doi:10.1002/nme.1352 (m) |
| Mak06 | Makrodimopoulos, Martin (2006). Lower bound limit analysis of cohesive-frictional materials using second-order cone programming. *IJNME* 66(4), 604-634. doi:10.1002/nme.1567 (m) |
| Mak07 | Makrodimopoulos, Martin (2007). Upper bound limit analysis using simplex strain elements and second-order cone programming. *IJNAMG* 31(6), 835-865. doi:10.1002/nag.567 (m) |
| Kra07 | Krabbenhøft, Lyamin, Sloan (2007). Formulation and solution of some plasticity problems as conic programs. *IJSS* 44(5), 1533-1549. doi:10.1016/j.ijsolstr.2006.06.036 (m) |
| Kra08 | Krabbenhøft, Lyamin, Sloan (2008). Three-dimensional Mohr-Coulomb limit analysis using semidefinite programming. *Commun. Numer. Methods Eng.* 24(11), 1107-1119. doi:10.1002/cnm.1018 (m) |
| MM08 | Martin, Makrodimopoulos (2008). Finite-element limit analysis of Mohr-Coulomb materials in 3D using semidefinite programming. *J. Eng. Mech.* 134(4), 339-347. doi:10.1061/(ASCE)0733-9399(2008)134:4(339) (m) |
| Cir08 | Ciria, Peraire, Bonet (2008). Mesh adaptive computation of upper and lower bounds in limit analysis. *IJNME* 75(8), 899-944. doi:10.1002/nme.2275 (m) |
| Mun08 | Muñoz, Bonet, Huerta, Peraire (2008). Upper and lower bounds in limit analysis: adaptive meshing strategies and discontinuous loading. *IJNME* 77(4), 471-501. doi:10.1002/nme.2421 (m) |
| Sal04 | Salgado, Lyamin, Sloan, Yu (2004). Two- and three-dimensional bearing capacity of foundations in clay. *Géotechnique* 54(5), 297-306. doi:10.1680/geot.2004.54.5.297 (m) |
| Lya07 | Lyamin, Salgado, Sloan, Prezzi (2007). Two- and three-dimensional bearing capacity of footings in sand. *Géotechnique* 57(8), 647-662. doi:10.1680/geot.2007.57.8.647 (m) |
| Zha11 | Zhang (2011). Quadratic divergence-free finite elements on Powell-Sabin tetrahedral grids. *Calcolo* 48(3), 211-244. doi:10.1007/s10092-010-0035-4 (m) |
| Slo13 | Sloan (2013). Geotechnical stability analysis. *Géotechnique* 63(7), 531-571. doi:10.1680/geot.12.RL.001 (m) |
| OCPB16 | O'Donoghue, Chu, Parikh, Boyd (2016). Conic optimization via operator splitting and homogeneous self-dual embedding. *JOTA* 169(3), 1042-1068. doi:10.1007/s10957-016-0892-3 (m) |
| BH21 | Bleyer, Hassen (2021). Automated formulation and resolution of limit analysis problems. *Comput. Struct.* 243, 106341. doi:10.1016/j.compstruc.2020.106341; arXiv:2005.04779 |
| GC24 | Goulart, Chen (2024). Clarabel: an interior-point solver for conic programs with quadratic objectives. arXiv:2405.12762 (m) |
| CA25 | Chari, Açıkmeşe (2025). QOCO: a quadratic objective conic optimizer with custom solver generation. arXiv:2503.12658 (m) |
| Shi53 | Shield (1953). The bearing capacity of a footing on a soil (plane-strain). Brown University Technical Report 93, DTIC AD0016275 |

---

## Appendix A. Method of the §10.1 scoping probe

This records the method of the table in §10.1. It is not a reference implementation and it is not the gate. The gate's tracked driver belongs in
`Ladruno_files/testbed/limit_analysis/`.

1. **Unknowns.** Three velocity components at every vertex and edge midpoint of straight tetrahedra.
2. **Constraint rows.** For each tetrahedron and each of its four vertices, one row for `tr(D) = 0`, from the gradients of the P2 shape functions at that vertex.
3. **Unit-cube footing.** Base and four sides fully fixed. Footprint: nodes on `z = 1` with `0.25 <= x, y <= 0.75`, prescribed to `v = (0, 0, -1)`. The rest of the top is free. This footprint is
   selected by node position and is not conformal, which is one reason the probe does not satisfy the gate.
4. **Slab.** `0 <= x, z <= 1`, thickness `h` in `y` (`1/n` for the structured mesh). `v_y = 0` on both `y` faces; `x = 0`, `x = 1` and `z = 0` fully fixed; footprint nodes on `z = 1` with
   `0.375 <= x <= 0.625` prescribed to `v = (0, 0, -1)`.
5. **Meshes.** Structured: each cube cell split into six tetrahedra around its main diagonal. Unstructured: gmsh 4.15.0 default 3D meshing of an OpenCASCADE box, with minimum and maximum size both `h`.
6. **Measures.** With `A` the free-column matrix and `b` the prescribed-motion right-hand side: rank from singular values above `1e-10` of the largest; nullity = free DOF minus rank; residual =
   `norm(A x - b) / norm(b)`, with `x` the least-squares solution at `rcond = 1e-10`.

---

## Review log

- **2026-11-18, drafting.** Written from the owner's decisions and the working design, then checked against the fork at `cfe478254`. The check produced walls W1 to W6 and amendments A1 to A4.
- **2026-11-18, review fix round.** Program issue #1118 recorded; the owner's acceptance of A1 to A4 and the FEniCSx location recorded. Continuous P2 became a control, and P0 now owns a jump-based
  formulation or a proven alternative. The certificate, true-3D gate, gravity cases, P0 exit, build rule, required solver lane, shared-resource table and ADR 0136 requests R1 to R6 were rewritten.
- **2026-11-19, alignment with the 237a contract at `09a0afebe`.** Row-normwise residual with literal zeros and no conditioning factor
  in the threshold; no work normalisation in the Upper projection; signed Upper repair with a relative-interior field; per-angle
  Drucker-Prager boxes, a certified Upper at every gate size and witness-based kinematic verdicts; the owner's decisions of
  2026-11-19 on gap limits and on 30-degree Drucker-Prager misses; the threshold chronology; the half-space coverage rule; the
  record file names and reserved checker names.
- **2026-11-19, frozen contract `03f59c1a4`.** Decision labels OD1 and OD2; the narrowed 30-degree withholding scope;
  `literal_zero_violated`, the positive shift-invert shift and `D_scale_int > 0`. The header and §9.2 now name `03f59c1a4`.
- **2026-11-19, contract amendment 3 (OD5, after results).** The true-3D P0 gate uses meshes 0 to 4 (§10.1); the 3D gap limits
  are P4 exit targets (decision table, §18.1 P4 row, §18.2 item 4); K1 is judged at P4 (§18.2 item 9, §18.3); OD5 and its
  disclosure in §19.2.
- **2026-12-23, accepted by the owner.** Status and the meaning of the [proposed] mark; the MKL ruling of 2026-12-15 with its after-results
  disclosure (§14.1, §14.3, K1, O18, §19.2); OD6 and OD7 of contract amendment 4 with theirs (§18.2 item 4, §19.2); 237f waits for P0 exit
  and a provisional K1 table (§19.2); O7, O8 and O14 brought up to date; §19.3 no longer says that no certified jump record exists.
- **2026-12-23, contract amendment 5.** Premise (a) of the strip lemma at `phi = 20` degrees is proved in the contract (§12.1, §19.3); [Shi53] added. Text only.
- **2026-12-24, contract amendment 6.** The floor is a proved bound, the claims state their two caps, and the Lower clears yield by the distance to
  an exact field (§11.1 to §11.3); R15 and R16 wait for the owner, and checker versions up to 0.3.0 are withdrawn (§19.2). No limit, gate line
  or kill threshold moves.
- **2026-12-24, OD8.** The owner accepted R15 and R16 as written, after results (§11.1, §19.2). Text only.
- **2026-12-25, K5 and the first target.** K5 is read as a gap above 0.20, and the target is an associated footing at `phi = 20` degrees; both after results (§18.3, §19.2).
  237f waits for that target, two-mesh brackets are approved in principle, and O17 is decided (§19.2).
- **2026-12-28, checker 0.3.2 instead of a compiled checker**, then 237f; 0.4.0 waits until a problem needs it (§19.2).

- **2027-01-01, the engine starts.** Two pull requests, the first without a solver; O3, O4, O8 and O9 decided (§19.2). The layout of `.la.h5` is fixed (§5.1).
- **2027-01-01, contract amendment 7.** The engine's author reported where the contract was open or loose. The text is settled, the reference forms
  the arm of a mid-edge footing node from its vertices, and no value, limit or record changes.
- **2027-01-01, the results file.** §6 corrected to the layout of [[237f_limit_results]], which is fixed before the writer is built.
- **2027-01-02, part 2 and the bridge.** O6 and O15 decided, part 2 in two pull requests, an optional group `PROVENANCE` in `.la.h5`, and the checker ships
  with the fork (§19.2).

## Implementation log

- **Part 1 of the engine (237f): merged on 2027-01-01** (#1696, `3a069389c`). It reads the problem file and exports the program. Nothing solves yet.
