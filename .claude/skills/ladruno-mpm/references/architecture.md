# The MPM driver — the frozen design, for implementers

Condensed from the ADR (§4–§7). The ADR is the authority; anchors are on `origin/ladruno` @
`aa6229bf9` — line numbers drift, so re-open them before relying on one.

## Settled (do not re-litigate)

Particles own all history and the grid owns none; the grid is reset every step. Solve over active
nodes only. Implicit MPM is Newton on grid increments with particles frozen at step-start
positions and G2P at convergence; quasi-static is the implicit loop minus inertia. Linear hats are
not production grade (cell crossing): GIMP at least. Contact between bodies is a multi-velocity
field with Coulomb friction.

## Command surface (names provisional until the 232c PR and its guide fix them)

One `LADRUNO_COMMAND` row for `mpm` in `SRC/interpreter/LadrunoCommandTable.h`; it registers the
command in classic Tcl, DL Tcl and Python (`ci/check_ladruno_commands.py` fails anything registered
elsewhere), but only two run in shipped binaries: classic Tcl (`OpenSees.exe`) and Python
(`opensees.pyd`) — `TclInterpreter.cpp` is commented out (`SRC/tcl/CMakeLists.txt:94`). Refuse `mpm`
in OpenSeesSP / OpenSeesMP in v1.
Sub-commands: `mpm grid`, `mpm body`, `mpm particles -file {path}`, grid conditions (`mpm fix`,
planes, the frictional wall), `mpm damping local <α>`, `mpm criticalTimeStep`,
`mpm analyze <nSteps> <dt>`, `mpm reset`, `mpm output` (cadence, fields). Classic Tcl keeps its
analysis in different state from the `cmds` singleton, so mode A's `mpm analyze` needs two bridges,
as `LadrunoStaggeredAnalyze` has (phase 1). Mode F has no analysis and needs none.

## Mode F — the explicit engine (slice 1)

**Host:** a `LoadPattern` subclass (provisional `LadrunoMPMPattern`; a class tag from the PATTERN
registry's fork band — `PATTERN_TAG_LadrunoPorousOverlay` is 33022), after ADR-73's
`LadrunoPorousOverlay`. Not an element: an element with no DOFs makes `FE_Element` call `exit(-1)`
at the first analysis set-up (W15). The host gives, with no Domain edit: deletion by `wipe`
(`Domain::clearAll`, `Domain.cpp:1114`) and `remove loadPattern`; the `parameter … loadPattern <tag>`
target (Python: `OpenSeesParameterCommands.cpp:156-176`; classic Tcl: `TclParameterCommands.cpp:235`,
where the `pattern` keyword means only `pattern <tag> lambda`); its own `TimeSeries`. It does not get a
`revertToStart` (only a re-`applyLoad`, `Domain.cpp:2503`), hence `mpm reset`. Outside
`mpm analyze` its `applyLoad` does nothing.

**Each step, in order** — everything a particle carries is trial until step 7:

1. Refuse Δt above the critical-Δt estimate (cell size over the largest particle wave speed plus
   particle speed, from each admitted material's current tangent) times a safety factor.
2. `Domain::applyLoad(t + Δt)`: sets the domain time and `ops_Dt` (`Domain.cpp:2170`) and calls the
   host's `applyLoad`, which reads its time-series factor. Domain loads, `fix` and `sp` never
   reach the engine grid; grid conditions are the engine's own.
3. Grid reset; P2G of mass, momentum, external and internal force over active nodes; drop nodes
   below the mass cutoff.
4. Grid momentum update; grid conditions.
5. MUSL: particle velocity from the grid (PIC / FLIP blend); a second projection of momentum; grid
   velocities; ΔF and rotation through the new kernel entry, with shape functions at the
   step-start positions; `ops_TheActiveElement = 0` on every worker thread; the constitutive
   update. Threads only for allowlisted materials; identical results at any thread count.
6. Commit particle materials. If `ladrunoPendingCommitRefusals() > 0`
   (`LadrunoMaterialStatus.h:162-165`), abort the run before any particle moves: a refusal seen
   after sibling points committed cannot be undone (W17). No v1 material declares one.
7. G2P kinematics: position, velocity, F and volume take their trial values.
8. `Domain::commit()`: FE nodes and elements (none free in v1), committed time, commit tag, then
   recorders — which therefore see positions and stresses from the same step.
9. Replicate the profiler rows: `OPS_PROFILE_SCOPE("step")` and `OPS_PROFILE_STEP`
   (`DirectIntegrationAnalysis.cpp:194`, `:273`).

At the end of `mpm analyze`, call `Domain::flushRecorders()`. **v1 refuses:** free FE DOFs, any
non-admitted material, and `mpm` in OpenSeesSP / MP. Save and restore work since WP-232f (assembled
mode A, only after its first step), WP-301 (mode F) and WP-303 (matrix-free).

## Mode A — particle-as-element (phase 1, not slice 1)

Particle element `LadrunoMPMPoint` (provisional): one integration point, one `NDMaterial` copy;
its nodes are the support of the cell it occupies. Every step: re-point connectivity in place
(the element refetches its `Node*`), raise `Domain::domainChange()` **unconditionally**
(`analyzeStep` re-seeds only when the stamp moved, `DirectIntegrationAnalysis.cpp:207-217`), and
let the analysis rebuild. Transient: `analyzeStep(dt)` (never `analyze`, which sub-steps).
Quasi-static: `StaticAnalysis::analyze(1, false)`, then flush recorders yourself.

- Integrators, checked by `getClassTag()`: Newmark, HHT and Generalized-α only. `LadrunoHHT`
  (33013) and `LadrunoGeneralizedAlpha` (33014) stay refused until a test admits them;
  `VariableTransient` is refused (detect it with `dynamic_cast`).
- G2P in `commitState()`, which runs only on an accepted step and must not fail (`Domain::commit`
  drops its return code). A step that fails before commit is cut and retried with no G2P to undo; a
  material refusal at commit aborts the analysis (W17).
- Raise `Domain::domainChange()` from C++, never through the user `domainChange` command, which
  opens a `recorder ladruno` stage each time (W4).
- The element answers `ladrunoThreadSafeUpdate` and `ladrunoThreadSafeForm` with its material's answer (WP-260f, one-phase
  only). Its commit stays serial (`ladrunoThreadSafeCommit` is false).
- Output only through the particle group: `LadrunoRecorder` does not follow in-place re-pointing
  (its topology fingerprint is unchanged).

## Mode A, matrix-free (WP-298, 1478, 1483, 1500, 1590)

The same step solved by Newton-GMRES on the grid. No grid nodes, no elements, no analysis objects. Design and measurements:
`Ladruno_implementation/298_mpm_matrix_free_implicit.md` §3 and §3.1.

- **Two step loops.** The assembled one is `analyzeImplicit` (`LadrunoMPMImplicit.cpp`), this one `analyzeMatrixFree`
  (`LadrunoMPMPattern.cpp`). A change to stepping, cuts, output or counters goes into both, or the PR says why not. After
  the prefix (`mpm analyze`, here `mpm analyze (matrixFree)`) both print the same words from `-- the step failed before
  commit` to `(cut k of n)`, because other programs read them; a test holds them.
- **The numerics** are `Engine::advanceMatrixFree` (`LadrunoMPMMatrixFree.h`), the coarse grid
  `LadrunoMPMCoarseGrid.h` and `LadrunoMPMCoarseSolver.cpp`.
- **A new force term** enters the residual, the tangent product and the coarse matrix. `mpm debug coarseCheck 1` compares
  the last two. Add a deck with the new term to those tests: a term that is missing in the coarse matrix changes no
  answer and only costs iterations.
- **Rules count iterations, never seconds,** and results are bit-identical at every thread count.
- **One phase only:** no two-phase body, plate, traction, seam, contact, wall or local damping; only Newmark.
- **Tests:** `tests/test_ladruno_mpm_matrixfree.py`, `test_ladruno_mpm_matrixfree_cuts.py`,
  `test_ladruno_mpm_coarse_grid.py`, `test_ladruno_mpm_coarse_integration.py`, `test_ladruno_mpm_modea_mf_restart.py`,
  `test_ladruno_mpm_debug_hooks_matrixfree.py`, `test_mpm_matrixfree_core_cpp.py`. To make a step fail use
  `mpm debug failTrial <id>`; `failAttempt` is not read here.

## Tied sides (`mpm tie`, WP-1669)

The two sides of an axis are one: the model is a period of an endless body. `Grid::tied` holds a bit per axis. Five functions
of `LadrunoMPMCore.h` carry it into every driver: `Grid::wrap`, `extId`, `cellOf`, `admissibleAxis`, `axisSupport`. Rules for
code that touches the grid:

- **Node numbers only through `Grid::extId`, cells only through `cellOf`.** The weight, the gradient and any distance use the
  number before the remainder, so they never see the period.
- **Particles are never moved back.** `P.x` goes on beyond the side. Do not compare it with a face, with another particle or
  with a node from `extIJK` unless the axis is not tied (`isTied`); take the nearest copy, or refuse the pair of settings.
- **A box of nodes** on a tied axis is a stretch of a ring: `tiedBoxNodes`, `inRing`. Five places read `gridvel` boxes.
- **One cell:** two corners of a cell are one node (`Grid::oneCell`). Add over all corners; an array with one corner per node
  loses half of the F-bar force.
- **A new load, solver or basis** needs a row in `settingsAdmission` and a deck with a tie, or a refusal. Two-phase bodies,
  loads on faces, contact, `mpm seam` and `-precond twoLevel` are refused today.
- **The output** brings `POSITION` into the box and writes `SIDE_CROSSINGS`; the restart pack holds the mask since version 13.
- **Tests:** mass and momentum do not find a wrong tie, and the settlement of a level site may miss a mild one. Use the
  spread of stress in a row on a level site of 4 cells, and a block that lies across the side or slides through it (quirk
  WP-1669). Mutants TIEDROP, TIEPERIOD, TIECORNER, TIEONE.

## Particle state and the kernel entry

State: x, V, m, v, a (implicit), F, R, the accumulated strain feed, σ, GIMP half-lengths, one owned
`NDMaterial` copy, a stable particle id, body id, material tag, flags.

The new hypo-kernel entry goes in `SRC/element/solidTransformation/LadrunoHypoKernel.h` beside
`hypoIncrement` (which needs nodal displacements a reset grid does not have). Its expected shape
is (Fₙ, F₁) → (strain increment in the unrotated frame, R₁, J₁), reusing `polar3`, the
Hughes–Winget midpoint and `pushStress6`. 232b freezes the exact signature; the plane-strain
embedding is new.

## Materials (v1)

| Material | Status | Notes |
|---|---|---|
| `ElasticIsotropic` | admitted | on the WP-107 allowlist (3D, PlaneStrain2D) |
| `LadrunoJ2` | admitted | serial; refuse `-autoRegularization` at particles — its only length read (`LadrunoJ2.cpp:352-356`) |
| `DruckerPrager` (UW, built after `31322a47a`) | admitted | on the thread allowlist (`DruckerPrager3D.h:79-80`); stage switch `materialState` (`DruckerPrager.cpp:1045`); `updateMaterialStage` returns −1 (`:1063-1064`) |
| `J2Plasticity` | refused | process statics (`J2Plasticity.h:137-139`) |
| concrete and steel length consumers | refused | they read the element-length global |
| `LadrunoSANISAND`, `LadrunoHS`, `LadrunoHSSmall` | admitted since WP-232k | on the thread allowlist since WP-258 (SANISAND with IntScheme 1, 2, 129); limits in the guide |
| NorSand, PDMY, PM4Sand | refused at `mpm body` | the admitted class tags are in `LadrunoMPMPattern.cpp` ("is not admitted at MPM particles") |

Stage path in mode F: `parameter <t> loadPattern <mpmTag> …` then `updateParameter`; the host forwards
to its particles' materials. `updateMaterialStage` never reaches mode F — say so in the guide.

## The two contracts

**Contract 1 — the particle set (apeGmsh → fork), HDF5.** Attributes: format version, provenance,
units, `ndm`, plane-strain thickness, grid (origin, cell size, extents). Datasets of length N:
particle id (int64, never reused), position (float64), volume (positive), mass or density (one,
declared), GIMP half-lengths, initial velocity, initial stress (Voigt order and sign stated), body
id, material tag (resolved by apeGmsh's emitter from a label — charter P4), flags. Chunked and
compressed. Read by `mpm particles -file {…}`, with the path brace-quoted in Tcl.

**Contract 2 — particle results (fork → apeGmsh): a new group inside `.ladruno`.** Written by
`LadrunoRecorder` or a writer sharing its file. An **additive** change: `FORMAT_MINOR_VERSION`
goes from 1 to 2 and `FORMAT_VERSION` stays 1 (`LadrunoRecorder.cpp:989-994`) — apeGmsh refuses any
other major version. Update the fork's format tooling with it
(`Ladruno_scripts/ladruno_recorder_tests/ladruno_format.py`, `make_synthetic.py`), and add a
format-document PR. Per output: time, step, particle ids,
positions (float64), velocities, stress, named state variables; grid metadata once per stage.
Never every step — output every N steps or every Δt_out, with field selection. apeGmsh reads it
in `src/apeGmsh/results/readers/_ladruno.py` and `apeGmshViewer/src/reader/`.

## Walls — one line each

| # | Wall | Anchor |
|---|---|---|
| W1 | transient integrators read the Nodes only in `domainChanged()` | `Newmark.cpp:206-208`, `:398-414` |
| W2 | one ConstraintHandler per model; the contact handler is Plain-only | `LadrunoContactHandler.h:22-29` |
| W3 | a DOF_Group for every Domain node | `PlainHandler.cpp:123-132` |
| W4 | stock recorders cache pointers; `LadrunoRecorder` opens a stage only on a topology-fingerprint change, a user `domainChange` command or a static↔transient flip | `LadrunoRecorder.cpp:664-694` |
| W5 | removal cleans nothing | `Domain.cpp:1198-1241` |
| W6 | `PartitionedDomain`: repartition stub, dead subdomain loop | `PartitionedDomain.cpp:1147-1156` |
| W8 | the hypo kernel entry is reference-configuration and 3D-only | `LadrunoHypoKernel.h:166-176`; `OPS_LadrunoUP.cpp:511-514` |
| W9 | `ops_TheActiveElement` is written by the Element constructor, `addElement` and the update loops | `Element.cpp:131`; `Domain.cpp:493` |
| W10 | `analyze()` sub-steps when `numSubLevels != 0` | `DirectIntegrationAnalysis.cpp:176-177` |
| W11 | recorders run last in `Domain::commit`; element `commitState` return codes are dropped | `Domain.cpp:2294-2423` |
| W12 | stage and parameter routing walk Domain elements only | `MaterialStageParameter.cpp:60-81` |
| W13 | the GP layout of `.ladruno` is mesh-bound | `LadrunoRecorder.cpp` |
| W14 | `ManzariDafalias` threads with IntScheme 1 only; `LadrunoSANISAND` with 1, 2 and 129, `LadrunoHS` always (WP-258) | `ManzariDafalias.cpp:1236` |
| W15 | an element with no DOFs → `exit(-1)` at analysis set-up | `FE_Element.cpp:126-129`; `PlainHandler.cpp:291-327` |
| W16 | `StaticAnalysis` has only `analyze(numSteps, flush)` | `StaticAnalysis.h:66` |
| W17 | a material's commit refusal cannot be undone; `Domain::commit` aborts the analysis | `Domain.cpp:2343-2355` |
