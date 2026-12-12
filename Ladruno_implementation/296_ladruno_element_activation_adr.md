---
title: "ADR-296 — Element activation that keeps the sparsity (ladrunoActivate), voxel-hex formulation choice, staged eigen"
project: Ladruno
status: accepted design, implemented in WP-296 (see Implementation log)
priority: high
owner: nmora
date: 2026-12-11
wp: WP-296
related: ["apeBambu docs/PRINT_PHYSICS_PROGRAM.md §3.C (C1, C2, C3)", "ADR-75 (Pardiso symbolic once per pattern)", "WP-168 (LadrunoCommandTable)", "StagedStrain / InitDefGrad"]
tags:
  - adr
  - analysis
  - staged-construction
  - element
---

# ADR-296 — Element activation that keeps the sparsity

Phase 0 of workstream C of the print-physics program (apeBambu
`docs/PRINT_PHYSICS_PROGRAM.md` §3.C). Three items:

- **C1** element activation that keeps equation numbering and sparsity, so
  `system Pardiso` reuses its symbolic factorisation across print stages
  (also: staged construction in structural work);
- **C2** which hex formulation to use for voxel models of PLA (stdBrick locks
  in bending);
- **C3** a staged eigen recipe (first modes of the partial print per stage).

## 1. What

**C1.** One fork command, `ladrunoActivate`, wired in all three interpreters
(openseespy / openseesmp, DL Tcl, classic `OpenSees.exe`) through
`SRC/interpreter/LadrunoCommandTable.h`:

```
ladrunoActivate on|off <eleTag> ...           switch elements; returns the number changed
ladrunoActivate on|off -range <first> <last>   inclusive tag range (missing tags are skipped)
ladrunoActivate status <eleTag>                1 active, 0 inactive, -1 no such element
ladrunoActivate inactive                       number of inactive elements in the domain
ladrunoActivate orphans                        number of orphan nodes currently stamped
ladrunoActivate stamp on|off                   orphan-DOF stamp (default on); see D3
```

An inactive element contributes **nothing** to the tangent (K, Ki, C, M, Kg),
the resisting force, inertia, damping or body force. It keeps its
`FE_Element`, its DOF_Groups and its place in the graph, so the equation
numbering and the sparsity pattern never change: no `domainChanged`, no
`setSize`, no new PARDISO phase 11.

**C2.** A voxel cantilever study (§5) picks the formulation for voxel models,
and the 1/9 Bride model is rerun with it.

**C3.** `Ladruno_files/testbed/print_staged_eigen/staged_eigen.py` (Zone B, a
script, no C++): first modes of the partial print at each stage on one Pardiso
factorisation pattern.

**Not in scope** (follow-ups, §7): strain-free birth for accumulated
(incremental) staged construction; skipping `update`/`commit` of inactive
elements; masking inactive elements in recorders; parallel (OpenSeesMP)
partitioned domains; heat conduction with the same activation (C5).

## 2. Why

A voxel print model is built once (all layers) and then analysed at each
stage with the elements above the current layer switched off. Rebuilding the
model per stage costs the model build and, with PARDISO, a fresh METIS ordering
and symbolic factorisation every stage (the symbolic phase is a large share of
a 0.3–0.7 M DOF solve). With activation the pattern is fixed, and the stage
costs one numeric factorisation. The same need exists in staged construction
of buildings and excavations.

## 3. What already exists (surveyed at `ae9090726`)

Upstream (José Abell) has most of the mechanism, unreachable:

- `Element::activate()/deactivate()/isActive()` and the flag
  `is_this_element_active` (`SRC/element/Element.{h,cpp}`); virtual
  `onActivate()/onDeactivate()` whose default prints a one-time "not
  implemented" notice.
- `FE_Element` already gates every assembly entry on `myEle->isActive()`:
  `addKtToTang`, `addCtoTang`, `addMtoTang`, `addKiToTang`, `addKgToTang`,
  `addKpToTang`, `addRtoResidual`, all the `addK*/M*ForceTo*` inertia and
  damping paths, and `updateElement`. The fork's threaded assembly (WP-192)
  goes through `FE_Element::getTangent/getResidual`, so it inherits the gate.
- `Domain::activateElements/deactivateElements(const ID&)`.
- Classic-Tcl procs `elementActivate` / `elementDeactivate` in
  `SRC/tcl/commands.cpp` — **declared and defined but never registered** with
  `Tcl_CreateCommand`, so no interpreter can reach any of it. openseespy has
  no binding at all.

What is missing: a command, the singular system from orphan nodes (D3), and a
measured statement that the factorisation is reused.

## 4. Decisions

**D1 — Reuse the upstream flag; no new flag.** `ladrunoActivate` calls
`Element::activate()/deactivate()`. No new member on `Element`, no change to
the `FE_Element` gates.

**D2 — No domain change.** The command never calls `Domain::domainChange()`.
Numbering, graph, `LinearSOE::setSize` and PARDISO's symbolic phase are
untouched. What *does* still trigger a domain change between stages is the
user's: `fix`/`sp`/`equalDOF`, `eleLoad` (Domain::addElementalLoad calls
`domainChange()`), a load pattern carrying SPs, `wipeAnalysis`, new nodes or
elements. A plain pattern of nodal loads, `remove loadPattern` without SPs,
`reset` and `loadConst` do not (verified in `Domain.cpp`). Recorded as a quirk.

**D3 — Orphan DOFs get a diagonal-only stamp.** A node whose every attached
element is inactive has an all-zero row: the system is singular (PARDISO
SPD fails or perturbs pivots silently). Options:

| Option | Keeps sparsity | Exact vs fresh model | Verdict |
|---|---|---|---|
| fix them (`fix`/SP) | no: SP change = domainChange + renumber | yes | rejected (defeats C1) |
| soft inactive element (ε·K_e, ANSYS EKILL style) | yes | no: O(ε) coupling into active DOFs | rejected for the 1e-10 gate |
| **diagonal stamp k_ii on orphan DOFs only** | yes (diagonal is always in the graph) | **yes**: no off-diagonal term, orphan DOFs decouple exactly | **chosen** |

The stamp value is the inactive element's own initial-stiffness diagonal at
that DOF (`getInitialStiff()(i,i)`, cached once when `ladrunoActivate` runs),
so it has the model's scale and pivots like a real row. Exactly one inactive
element stamps each orphan node: the first one met in domain element order.
The stamp goes into `addKtToTang` and `addKiToTang` of the owning inactive
`FE_Element` (so static, transient and eigen K see it) and nowhere else: no
mass, no resisting force. Consequences, all deliberate:

- an orphan DOF's equation reads `k u = P`; with no load on it, `u` stays where
  it was (0 for a never-born node);
- eigen: orphan DOFs have stiffness and no mass, i.e. infinite frequency — not
  returned by shift-invert Arpack. A user nodal `mass` on an orphan node would
  create a spurious mode ω² = k/m; recorded as a quirk;
- `ladrunoActivate stamp off` restores upstream behaviour (no stamp), for users
  who constrain orphans themselves.

Orphan bookkeeping is recomputed on every `ladrunoActivate on|off` call:
O(elements × nodes-per-element), negligible next to a factorisation.

**D4 — State semantics: per-stage total analyses are exact; births are not
strain-free.** `Domain::update/commit` still visit inactive elements (upstream
behaviour, unchanged). For linear elastic material this only costs time. A
newborn element in an *accumulated* staged run sees whatever displacement its
nodes already have (the layer below sagged), i.e. it is born strained. The
print program's mechanics (wobble per stage under the nozzle load, per-stage
modes) are per-stage total analyses: `reset` then analyse the stage. That is
what the C1 gate tests. Strain-free birth for accumulated nonlinear staging
is a follow-up (§7).

**D5 — Element hooks.** `LadrunoBrick` overrides `onActivate/onDeactivate` as
no-ops (it holds no state that activation must refresh), so the upstream
notice does not print for it. Vanilla elements (`stdBrick` …) are not touched:
they print the upstream one-time notice, which is harmless.

**D6 — Recorders are not masked.** An inactive element still answers
`eleResponse` from the current node displacements. Post-processing masks with
`ladrunoActivate status` (apeGmsh's stage slider, B4, will carry the mask).

## 5. C2 — formulation for voxel hexes (study)

*(results in §5.1 / §5.2, filled from the study run)*

Setup: box cantilever L × B × H, fixed at x = 0, tip shear P at x = L spread
over the tip face; regular hexes, `n` elements through the depth (1–4) and an
aspect ratio of 1 (voxels). PLA E = 3500 MPa, ν = 0.35. Reference: Timoshenko
δ = PL³/(3EI) + PL/(κGA), κ = 10(1+ν)/(12+11ν) (rectangle).

## 6. Gates

| Gate | What | Where |
|---|---|---|
| G1 | staged run (one model, `ladrunoActivate` per stage, `reset` + analyse) equals the same stage built as a fresh model: max abs nodal displacement difference ≤ 1e-10 × max |u|, stdBrick and LadrunoBrick-eas, static | `tests/test_wp296_element_activation.py` |
| G2 | the symbolic factorisation is reused: profiler `soe.symbolic` calls = 1 over N stages on the staged model, N over N fresh models | same |
| G3 | without the stamp an orphan node makes the system fail or perturb; with it the stage solves and orphan DOFs stay at 0 | same |
| G4 | staged eigen: first modes per stage equal fresh-model modes to 1e-8 relative | same |
| G5 | classic `OpenSees.exe` answers the same deck (parity) | `tests/tcl/` deck driven from the pytest |
| G6 | inactive elements contribute no mass / body force: gravity on a half-active column equals gravity on the fresh half column | same as G1 |

## 7. Risks / open questions

> [!question]
> Strain-free birth for accumulated staged runs: subtract the nodal
> displacement at activation inside the element (needs per-element storage)
> or route through `StagedStrain` (auto-capturing small-strain wrapper)?
> Owner's call before structural staged-construction use.

> [!question]
> Skip `update()`/`commit()` of inactive elements in `Domain`? Saves time on
> early print stages (most elements inactive) and stops inactive nonlinear
> materials from accumulating history, but changes vanilla `Domain` loops.

- OpenSeesMP partitioned domains: the command acts on the local domain only;
  not supported in this WP (no parallel test).
- A user who calls `fix` between stages forces a renumber; the reuse is lost
  but results stay right.

## Implementation log

*(filled as the WP proceeds)*
