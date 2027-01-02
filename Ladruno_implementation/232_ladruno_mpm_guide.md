---
title: "WP-232 — the explicit MPM engine (mode F): user guide"
project: Ladruno
tags: [mpm, wp-232, guide]
---

# The explicit MPM engine (`mpm`) — user guide

Slice 1 of WP-232 ([[232_ladruno_mpm_general_driver_adr]]): a native explicit Material Point
Method engine, hosted as a `LoadPattern` (`LadrunoMPMPattern`, class tag 33027) and driven by
the `mpm` command in classic Tcl (`OpenSees.exe`) and Python (`opensees.pyd`). The numerics are
frozen by `tests/mpm_interface.md` (WP-232b); this guide says how to drive them.

Implicit and quasi-static runs are under "Mode A". For a large one-phase 3D model (settlement, slope stability,
shaking) go to "Large 3D models with the matrix-free solver"; for the settlement of a level site under shaking, to "Tied sides".

## A minimal run

```tcl
model basic -ndm 2 -ndf 2                      ;# ndm 2 = plane strain (thickness 1), or 3
nDMaterial ElasticIsotropic 1 1.0e7 0.3
mpm grid 1 -origin 0 0 -h 0.1 -cells 50 10     ;# the host is load pattern 1
mpm body 1 box 0.5 0.0 1.5 0.4 -ppc 2 -mat 1 -rho 1000
mpm wall ymin 0.3                              ;# stationary Coulomb wall on the grid face
mpm gravity 5.0 -8.66
timeSeries Path 2 -time {0 0.2 1e9} -values {0 1 1}
mpm timeSeries 2                               ;# body force = factor(t) * gravity
set dtc [mpm criticalTimeStep]
mpm analyze 5000 2.0e-4
puts [mpm particleData x]
```

Python is the same with `ops.mpm('grid', 1, '-origin', 0.0, 0.0, ...)`.

## Commands

| Command | What it does |
|---|---|
| `mpm grid <tag> -origin <x0..> -h <h> -cells <n..> [-basis gimp\|linear\|bspline2\|bspline3]` | creates the host (load pattern `<tag>`); one per Domain in v1. `gimp` (uGIMP) is the production basis; `linear` is the cell-crossing contrast; `bspline2` / `bspline3` are the quadratic / cubic B-splines (WP-232i, below; ≥ 2 cells per axis) |
| `mpm body <id> box <lo..> <hi..> -ppc <n> -mat <tag> -rho <ρ>` | lattice seeding (interface §5): `n` particles per cell per axis at `x0 + (a+½)h/n`, `V0 = (h/n)^ndm`, `lp = h/(2n)`; also `disc cx cy R` (2D) and `ball cx cy cz R` (3D). Ids run 0, 1, 2, … in seeding order. Returns the count |
| `mpm shift <body> <dx..>` | translate a seeded body, before the first step |
| `mpm particle <id> <body> <mat> <ρ> <V0> -x .. -lp .. [-v ..] [-s ..]` | one explicit particle (`-s`: initial stress, Voigt, tensor shear) |
| `mpm velocity <body> uniform <v..>` / `sine <comp> <axis> <v0> <β> <x_ref>` | initial velocity of a body; `<comp>` and `<axis>` are each one letter, `x`, `y` or `z` |
| `mpm stress <body> uniform <s..>` / `geostatic <y_top> <ρ> <g> <K0>` | initial stress of a body (2D geostatic: σyy = −ρg(y_top − y), σxx = K0 σyy) |
| `mpm fix <face> <comps>` | zero the listed grid-velocity components on a face (`xmin … zmax`; `comps` ⊂ `xyz`, one string: `xy`, not `x y`). A roller is the face's normal component |
| `mpm wall <face> <μ>` | stationary rigid wall with Coulomb friction μ (no penetration, friction once per step) |
| `mpm tie <axes>` / `mpm tie off` | the two sides of an axis are one, so the model is one period of an endless layer: `mpm tie x`, in 3D `mpm tie xy`; before the first step (#1669). See "Tied sides" below |
| `mpm info tie` | ndm numbers, 1 = the two sides of this axis are tied |
| `mpm gravity <g..>` | body force per unit mass, signed |
| `mpm timeSeries <tsTag>` | the factor applied to gravity (default 1) |
| `mpm baseAcceleration <x\|y\|z> <tsTag> [-factor f] [-start t0]` / `mpm baseAcceleration off` | the record of an earthquake along one axis: the base accelerates at a(t) = f · s(t − t0), 0 before t0, and every particle takes the body force −m a(t) (#1639). See "Shaking" below |
| `mpm info baseAcceleration` | the acceleration of the base per axis, then its velocity per axis, both at the present time |
| `mpm damping local <α>` | local non-viscous (FLAC) damping, α ∈ [0, 1) — for quasi-static runs |
| `mpm flip <α_F>` | FLIP fraction: 1 pure FLIP (default), 0 pure PIC |
| `mpm massCutoff <c_m>` / `mpm safety <s>` | node active iff `m_i > c_m · max m_p` (default 1e-10); Δt refused iff `Δt > s · Δt_c` (default 0.5). On `gimp`, `bspline2` and `bspline3` the default is less than half the largest stable step. On `linear` the margin is smaller: the largest stable step is 1.08 × the default with equal particles, and 0.71 × the default in the worst arrangement found with particle volumes of 9 to 1, so there the default is unstable. Use `s` ≤ 0.3 on `linear` with unequal particles |
| `mpm criticalTimeStep` | `Δt_c = h / max_p (c_p + |v_p|)`, `c_p = sqrt(M_p/ρ_p)` from the material's INITIAL (elastic) tangent (interface A6): a softened current tangent would overestimate it |
| `mpm analyze <n> <Δt>` | n explicit steps; recorders run at each `Domain::commit`, then flush |
| `mpm reset` | particles and materials back to the state before the first ACCEPTED step; counts an epoch (`mpm info epoch`); clears an abort |
| `mpm particles -file <path>` | load a Contract-1 particle set (232a), all or nothing; the path is opened as given (apeGmsh's emitters anchor it to the deck's folder) |
| `mpm units <L> <F> <T> [-system <id>]` | the units the `.ladruno` group carries when no particle set declared them (default `unspecified`, which `mpm output` warns about once per stage, WP-309); e.g. `mpm units m kN s -system kN_m_s`. Give it before the first step: an output stage that is already open keeps the units it was written with, and the command warns |
| `mpm output <path> [-every N \| -dt Δt] [-fields F..] [-compress k] [-flush s]` / `mpm output -close` | the `.ladruno` particle group (Contract 2); every step unless `-every` or `-dt` says otherwise (one of them: both together are refused); fields `POSITION` (always) `VELOCITY STRESS STRAIN VOLUME GIMP_HALF_LENGTH DEFORMATION_GRADIENT`, default `POSITION VELOCITY STRESS VOLUME`; with `mpm tie` the file has `SIDE_CROSSINGS` too, which is refused in the list; no `STATE_*` token is admitted in v1. WP-309: every output also writes the stage's global series in `RESULTS/ON_DOMAIN` (`kineticEnergy`, `momentum`, `maxSpeed`; `gridvelForce` in mode A; the contact tallies in mode F), `FORMAT_MINOR_VERSION` 5 (232a §2.5a) |
| `mpm info numParticles\|epoch\|time\|summary` | `summary` = [mass, momentum.., max \|v\|, kinetic energy] |
| `mpm particleData <field>` | flat list in storage order: `id body mat m V0 V x v lp F R sig sigHat epsHat sig0` |
| `mpm debug shape <x..> -lp <lp..>` / `shape1d <h> <lp> <r>` / `activeNodes` | unit-level hooks (interface Q4) |

## Settings by mode (WP-1435)

**Every argument is read or refused.** A sub-command refuses an argument it did not use, and says
what it read: `mpm fix ymin x y` is refused with the form that fixes both, `mpm fix ymin xy`. A
refused command changes nothing.

A file name (`particles -file`, `output`, the `debug` hooks that write a file) and a unit (`units`)
must be a text: a number there is refused, in Tcl as in Python. Only a whole number counts, so
`7a.ladruno` is a file name; for a file named `7`, give `./7`. The name of a `gridvel` or of a
`traction` is a label, and may be a number. In Python, a path object needs `str(path)`.

An empty text is refused everywhere, and the message names the slot. It is usually a variable that was
never set: `mpm fix ymin ""` used to fix nothing and answer success. To leave an option out, leave out
its keyword too (`units m kN s`, not `units m kN s -system ""`). A word is read whole: an axis is
exactly `x`, `y` or `z`.

**No setting is ignored in silence.** A step runs in one of seven drivers. `mpm mode` picks
explicit, implicit or quasiStatic; `-matrixFree` picks the matrix-free solver. In explicit mode a
`contact` row picks the multi-field step, and a two-phase body, a plate, `pfix` or a traction picks
route S. `mpm analyze` checks every setting against the driver before anything moves. For one that the
driver does not honour, it does one of two things, and both messages name the drivers that do:

- **refuses**, when ignoring it would change the problem you asked for: loads, motions, boundary
  conditions, damping in a dynamic run, initial state;
- **warns** once per epoch and goes on, when it is a numerical control that only other drivers read.
  The problem solved is the same without it, so a deck can set its controls once and then change stage
  or driver: `rayleigh`, `flip` or `safety` may stand while a quasi-static stage runs.

A value equal to the default is not a setting.

| Setting | explicit | explicit with contact | route S | implicit | quasiStatic | matrix-free implicit | matrix-free quasiStatic |
|---|---|---|---|---|---|---|---|
| `grid`, `body`, `particle`, `shift` | honours | honours | honours | honours | honours | honours | honours |
| `gravity`, `timeSeries`, `particleBodyForce` | honours | honours | honours | honours | honours | honours | honours |
| `baseAcceleration` ¹³ | honours | honours | honours | honours | refuses | honours | refuses |
| `stage`, `kinematics`, `massCutoff`, `opening closed` ⁹ | honours | honours | honours | honours | honours | honours | honours |
| `stress` ⁴ | honours | honours | refuses | honours | honours | honours | honours |
| `fix` | honours | honours | honours | honours | honours | honours | honours |
| `tie` ¹⁵ | honours | refuses | refuses | honours | honours | honours | honours |
| `gridvel` ¹ | honours | honours | honours | honours | honours | honours | honours |
| `gridvel`, no grid node in the box ⁵ | refuses | refuses | refuses | refuses | refuses | refuses | refuses |
| `gridvel`, no mass on its nodes | warns | warns | warns | warns | warns | warns | warns |
| `condForce` | refuses | refuses | refuses | honours | honours | honours | honours |
| `seam` ¹⁰ | refuses | refuses | refuses | honours | honours | refuses | refuses |
| `velocity`, `particleVelocity`, `particle -v` | honours | honours | honours | honours | refuses | honours | refuses |
| `particleAcceleration` | refuses | refuses | refuses | honours | refuses | honours | refuses |
| `flip` ≠ 1 | honours | honours | honours | honours | warns | honours | warns |
| `safety` ≠ 0.5 | honours | honours | honours | warns | warns | warns | warns |
| `damping local` | honours | honours | honours | refuses | refuses | refuses | refuses |
| `rayleigh` alphaM ⁶ | refuses | refuses | refuses | honours | warns | honours | warns |
| `rayleigh` betaK ⁶ | refuses | refuses | refuses | honours | warns | refuses | warns |
| `wall` | honours | honours | refuses | refuses | refuses | refuses | refuses |
| `contact` ² | honours | honours | refuses | refuses | refuses | refuses | refuses |
| `antiLocking fbar` | honours | honours | refuses | honours ³ | honours ³ | honours | honours |
| `pforce` | refuses | refuses | refuses | honours | honours | honours | honours |
| `emptyNodes` ≠ renormalize, `cut` ≠ 2 4 | warns | warns | warns | honours | honours | honours | honours |
| `tagBase` | warns | warns | warns | honours | honours | warns | warns |
| `tangent reduced` ¹¹ | warns | warns | warns | honours | honours | honours | honours |
| `solver matrixFree` | warns | warns | warns | → matrix-free | → matrix-free | honours | honours |
| `solver matrixFree -newmark` ≠ 0.5 0.25 | warns | warns | warns | → matrix-free | warns ⁷ | honours | warns |
| `solver matrixFree -precond twoLevel` ¹² | warns | warns | warns | → matrix-free | → matrix-free | honours | honours |
| `solver matrixFree -coarseAfter`, `solver matrixFree -coarseIncrements` without that preconditioner ⁸ | refuses | refuses | refuses | refuses | refuses | refuses | refuses |
| `solver matrixFree -openmp 1` ⁸ | refuses | refuses | refuses | refuses | refuses | refuses | refuses |
| `solver direct` with any option ⁸ | refuses | refuses | refuses | refuses | refuses | refuses | refuses |
| `traction` ¹, `plate` ¹ | → route S | refuses | honours | honours | honours | refuses | refuses |
| `twoPhase` | → route S | refuses | honours | honours | refuses | refuses | refuses |
| `pfix` ¹, `porePressure`, `particlePressure`, `pressureBlend` ≠ 1, `pressureCutoff` ≠ 0.05, on a two-phase body | → route S | refuses | honours | honours | refuses | refuses | refuses |
| `pfix`, `porePressure`, `particlePressure` with no two-phase body | refuses | refuses | refuses | refuses | refuses | refuses | refuses |
| `pressureBlend` ≠ 1, `pressureCutoff` ≠ 0.05 with no two-phase body | warns | warns | warns | warns | warns | warns | warns |
| `pattern UniformExcitation`, `MultipleSupport` | refuses | refuses | refuses | refuses | refuses | refuses | refuses |
| `pattern H5DRM` ¹⁴ | refuses | refuses | refuses | refuses | refuses | refuses | refuses |

¹ These also depend on where the material is: next list.
² It has limits that no message reports: see "Multi-body contact in mode F". The run warns once per
epoch only where a `fix` face takes the friction away.
³ On single-phase bodies with no plate. Before #1614 an `mpm traction` switched the F-bar off without a message, also
one of 0 Pa: run such a deck again, its answer changes by a lot. A database that such a run wrote says so at the first
step after `restore`, but not always: a run that had used the F-bar before the traction came (earlier steps, also before
an `mpm reset`) cannot be recognised. Since #1614 a step with a traction on such bodies, with or without the F-bar,
refuses a load, a support, a constraint or an element of yours on a grid node, and its 3D GIMP results can change in the
last digits.
⁴ On single-phase bodies: a two-phase particle takes no initial stress, in route S or implicit.
⁵ With `start`, `track`, `translate` or `profile` the box is accepted, and warned about once.
⁶ Damping changes a dynamic run, so a dynamic driver that lacks it refuses. A static step has no rates
for it to act on.
⁷ The command itself makes the run matrix-free quasiStatic, where it warns.
⁸ Refused at the command, in every mode: no driver reads `-openmp` (threads come from `ladrunoThreads`),
the options belong to `solver matrixFree`, and those of the coarse grid to `-precond twoLevel`.
⁹ On `DruckerPrager` particles. Elastic and `LadrunoJ2` particles have no opening to remember; HS and
SANISAND particles refuse it, in every mode.
¹⁰ A free FE DOF is refused where the seam is. In mode A a tie row has more conditions: see the seam's
section.
¹¹ Under `kinematics small`, which has one matrix, it warns in every driver; so does the matrix-free
solver with `-jvp fd`, which builds none.
¹² Its coarse matrix is made of the tangent, so the command refuses it together with `-jvp fd`. The rows
above that a matrix-free run refuses (a seam, two-phase bodies) stay refused.
¹³ It acts on the particles only, so a model with a seam or a free FE DOF is refused; so is a two-phase body on a
B-spline basis, whose image pressure at an impervious face cannot follow the record.
¹⁴ It loads the nodes of finite elements. With a tie row of `mpm seam` in the assembled implicit driver these nodes are
solved with the particles, so there it is honoured: the elements around the material carry the motion to it. A `-free` row
ties nothing and does not count. Particles that fill a hole in the ground followed the free field to 1.2 %, with one tied
node per grid cell. A database cannot take the pattern: remove it before `save`, not after a save that failed, which has
already destroyed an older one of the same number, and give it again after the save or the restore. Use `LadrunoBrick` for
ground that will be restarted if the build that writes the database, or the one that reads it, is older than the repair of #1464: `stdBrick` can come back with another mass matrix. `pattern DRMLoadPattern` (classic
Tcl) is refused, with a seam too: nobody has tried it there.
¹⁵ On single-phase bodies. Refused with a plate, a traction or `pfix` on any face, with `mpm seam` and with
`-precond twoLevel`; the B-spline bases refuse it at the command. "Tied sides" has the list.

**Checks on where the material is.** They warn once per epoch, except where the list says refused:

- `mpm gridvel`: the command refuses a box that holds no grid node, unless it has `start`, `track`,
  `translate` or `profile`. At the first step a box is present, it warns when it holds no node, or
  none that carries mass.
- `mpm traction`, `mpm plate`: the load acts on the nodes of the **grid's face**. End the grid at the
  loaded surface, and give a traction box the extent of the material. The coordinates of the box
  along the face's normal are not used.
  - A warning says which part of a traction box has no particle in the cells next to the face. The
    nodes at the edge of the material take part of that load, so an overhang of the box overloads
    the edge.
  - A warning says how far the material surface is from the face, once it is more than 0.25 h. The
    surface moves away as the soil settles, and the stress in the top row is then wrong (#1110).
  - The step is **refused** when less than 99 % of the load reaches nodes that carry mass. A smaller
    loss only warns. A box that overhangs the material by 2 h on one side loses 1.5 h of its load, so
    it is refused unless it is about 150 h long.
- `mpm pfix`: the pressure is held on the grid's face. It warns when the surface of the two-phase body
  is more than 0.25 h away.
- `mpm velocity`, `stress`, `shift`, `pforce` and `porePressure` refuse a body with no particle, and
  `pforce` a box that holds none of the body's particles. `mpm twoPhase` may come before `mpm body`,
  so `mpm analyze` checks it.
- `mpm body` warns when the shape is clipped at the grid's edge, with the seeded and the requested area
  (2D) or volume (3D). It also warns when new particles lie closer than half a lattice step to older
  ones: the mass there is counted twice.

## One step

1. refuse if a particle centre is outside the real grid (interface A2; the error names the lowest such id) or `Δt > s·Δt_c`;
2. `Domain::applyLoad(t+Δt)`: the domain time advances and the host reads its series factor;
3. P2G of mass, momentum and forces over the particles' support nodes; nodes below the cutoff drop;
4. damping, grid momentum update, grid conditions (walls, then fixes);
5. MUSL: particle velocity (PIC/FLIP blend) and position from the grid — a step whose TRIAL
   positions would carry a centre out of the real grid is refused with nothing changed (interface
   A7), so an accepted step never leaves a particle outside — then a second projection,
   ΔF and the incremental hypo-kernel entry (Hughes–Winget, unrotated frame), the material
   update — with no active element (`ops_TheActiveElement = 0`);
6. commit the particle materials (a declared refusal aborts the run);
7. particles take their trial state; 8. `Domain::commit()` (recorders); 9. profiler rows.

The engine grid carries one ghost node layer beyond every face (interface A5), so a particle's
GIMP support is never cut: the partition of unity holds right up to the face, and a body slides
along a face without drag. A face's `fix` or `wall` acts on its face nodes and its ghost layer
alike; a face with no condition just has free ghost nodes. Node ids count the ghost layer
(interface §2): `id = (i+1) + (nx+3)·((j+1) + (ny+3)·(k+1))`, with the ghost layer at index −1.

## Materials

| Material | v1 |
|---|---|
| `ElasticIsotropic` | admitted; reproduces the interface's hypoelastic law, with initial stress as an offset |
| `LadrunoJ2` | admitted; `-autoRegularization` refused (it reads an element length; there is none at particles) |
| `DruckerPrager` (UW) | admitted; stage switch `materialState` through `parameter` (below); `mpm opening closed` keeps its opening at the cut-off as a gap (WP-320, below) |
| `LadrunoSANISAND`, `LadrunoHS` | admitted (WP-232k): see "Soil particles" below |
| anything else | refused at `mpm body` / `mpm particle`, naming the class tag |

**Initial stress** (`mpm stress`, `-s`) is accepted on `ElasticIsotropic` only. On LadrunoJ2 or
DruckerPrager it is refused: an additive offset would bypass the yield check, and v1 has no
yield-consistent seeding (interface Q2, 232c's design).

**Stages.** `updateMaterialStage` walks Domain elements only, so it reaches the particles only in the
assembled mode A, where they are elements (ADR W12). `mpm stage` works in every mode ("Soil particles"
below). The host is also a parameter target — the spelling is `loadPattern` in both engines:

```tcl
parameter 1 loadPattern 1 materialState
updateParameter 1 0           ;# DruckerPrager elastic
```

## What `reset` does

`reset` (the Domain's `revertToStart`) reaches a load pattern only as a re-`applyLoad`, so the
particles **stay where they are**. `mpm reset` puts them back. For a clean restart use both.
With FE nodes in the model (WP-232n) run `mpm reset` first, then `reset`: `mpm reset` does not touch
the FE nodes and elements. With a seam row and a displaced FE node it warns, because the next step
would tie that node, free of force, wherever it was left.
`wipe` and `remove loadPattern <tag>` delete the host and its particles.

- **The snapshot** `mpm reset` restores is the state before the first ACCEPTED step: every
  `mpm analyze` retakes it until a step is accepted, so bodies added after a refused or zero-step
  analyze are part of it. Before any accepted step, `mpm reset` keeps the particles as they are
  (they ARE the initial state, bodies and initial conditions included) and only reverts the
  materials and clears an abort.
- **What it restores:** kinematics (x, v, F, R, V, strain feed, stress) and each material's
  committed state (`revertToStart`). **Not** stage flags or moduli set through
  `parameter … loadPattern` — DruckerPrager's `materialState` and its moduli survive a reset
  (`DruckerPrager.cpp`, `revertToStart` leaves them). Re-issue `updateParameter` after a reset when
  the run must start from the original stage.
- **Ties** (`mpm tie`) stay, as `mpm fix` does, and may change until the next step.
- **Parameters** that reach particle materials are detached when the host is deleted (`wipe`,
  `remove loadPattern`) or when a reset drops particles: a later `updateParameter` does nothing
  instead of touching freed memory.
- **Abort (ADR W17):** a material refusal at commit aborts the run with the particles unmoved;
  every later `mpm analyze` is refused until `mpm reset`.
- **Initial conditions** (`mpm body`, `mpm particle`, `mpm particles`, `mpm stress`,
  `mpm velocity`, `mpm shift`) are refused after the first step, until `mpm reset`.

## Refused in v1

- a Domain with a free FE DOF, except in mode A on the assembled solver, which has the FE–MPM seam
  (WP-232n, below): fix every node or remove the FE model;
- database `save` before the first `mpm analyze` step in mode A on the assembled solver (mode F
  and the matrix-free solver save before it too: WP-301, WP-303);
- `mpm` in OpenSeesSP / OpenSeesMP;
- adding particles after the first step (until `mpm reset`).

## Output

Stock recorders cannot see particles. `mpm output` writes a `.ladruno` file of its own (232a
Contract 2): `FORMAT_VERSION` 1, `FORMAT_MINOR_VERSION` 5 (only a file that carries particles is
5; `recorder ladruno` numbers its own files). Each stage is particle-only — the recorder's empty
stage (`EMPTY_PARTITION = 1`, no nodes, no elements) plus `MODEL/PARTICLES`, `RESULTS/ON_PARTICLES`
and the global series in `RESULTS/ON_DOMAIN` — with `KIND = "transient"` and `MODE = "explicit"` in
mode F.

- The file is created when the first stage opens: `mpm output` followed by `-close` with no step
  leaves no file.
- In the explicit mode a stage opens when the first step of an epoch has passed its refusals, and its output 0 is the
  state before that step; so bodies and initial conditions set after a refused or zero-step analyze
  reach the file. The implicit and static drivers open it before they check that step (#1712): after a refusal call
  `mpm reset` before you change the model. `mpm reset` starts a new epoch, hence a new stage (`PARTICLE_EPOCH` + 1). The
  particle set is fixed once a stage is open; a mismatch is refused, never written short.
- **Flush:** by default the file is flushed after EVERY output (`-flush 0`): particle outputs are
  already throttled by `-every` / `-dt`, and an HDF5 file is crash-consistent only at a flush —
  between flushes a kill can corrupt it (unreadable headers, or deflated chunks that fail their
  filter), not merely truncate it. `-flush s` relaxes it to a wall-clock cadence, at that risk. The
  data are laid out so a flushed output is never rewritten (one chunk per output for `ID` and every
  `DATA`, uncompressed `STEP` / `TIME` / `OFFSETS`), and every output is written behind a barrier: a
  flush after its rows and before its `OFFSETS` entry, so an entry the crash rule counts always has
  its rows on disk. The file is also written in **SWMR mode** (latest HDF5 format) from the end of
  each stage's layout to close: without it, a kill inside the flush where a dataset's chunk index
  (a v1 B-tree) splits leaves a parent node pointing past the stored end of the file, because
  HDF5 writes the parent before the superblock, and the committed outputs the split moved become
  unreadable ("addr overflow"; 1 kill in 137 behind the barrier alone, the same with
  metadata-cache eviction disabled). A new stage closes and reopens the file to lay itself out.
  A killed run leaves the SWMR flags set: read it by the contract's reader rule (a plain
  read-only open, else `h5py.File(path, "r", swmr=True)`; never `h5clear`), then apply the crash
  rule (232a §2.5). Readers need HDF5 ≥ 1.10. The stage layout itself (at the start, and at each
  `mpm reset`) is written without SWMR: a kill inside it leaves a file that neither open accepts,
  and the reader rule's step 3 recovers a copy (`recover_particle_file`); every earlier stage
  survives. The `-dt` cadence re-arms when the Domain time goes back
  (`reset`, `setTime`).
- Outputs are written after `Domain::commit` (positions and stresses of the same step), every `N`
  steps or every `Δt` of time, and the last step of every `mpm analyze` is always written.
- With `mpm tie`, `POSITION` is brought back into the grid and `SIDE_CROSSINGS` says how many periods were taken off:
  position + crossings × period is the true place (232a §2.6).
- Ids are int64 (≤ 2⁵³ − 1), sorted within an output, stable within an epoch. A second particle
  set whose ids meet the epoch's is refused.
- When a particle set was loaded, its `SET_ID`, units, thickness and body names are copied; lattice
  bodies are named `body<id>`.
- v1 writes FE output and particles to separate files: a mixed FE + particle stage is later work.
- Moving 232a's Contract 2 (§2) into `ladruno_schema_v1.md` (the contract's §2.9) is deferred to the
  232a follow-up.
- Classic Tcl returns `mpm criticalTimeStep`, `mpm particleData` and `mpm info time|summary` as
  full-precision doubles (the elementAPI's `%35.20f` does not round-trip).

## Mode A — implicit dynamic and quasi-static (WP-232f)

Phase 1 of the ADR (§5.3; frozen interface `tests/mpm_implicit_interface.md`). `mpm mode
implicit` or `mpm mode quasiStatic` makes every particle a `LadrunoMPMPoint` element (class tag
33026) and its active grid support Domain nodes, and **your own analysis** solves each step.
Explicit stays the default (`mpm mode explicit`); the mode is fixed at the first step of an epoch
(`mpm reset` to change it).

```tcl
model basic -ndm 2 -ndf 2
nDMaterial ElasticIsotropic 1 6.0e7 0.0
mpm grid 232 -origin 0.0 -4.0 -h 0.25 -cells 44 22
mpm mode quasiStatic
mpm body 1 box 0.0 0.0 10.0 1.0 -ppc 2 -mat 1 -rho 1000.0
mpm fix xmin xy
mpm gravity 0.0 -10.0
timeSeries Path 9 -time {0 1 1e9} -values {0 1 1}
mpm timeSeries 9
constraints Plain; numberer RCM; system UmfPack
test NormDispIncr 1e-10 30; algorithm Newton
integrator LoadControl 0.05; analysis Static
mpm analyze 20 0.05
```

For `implicit`, build `integrator Newmark 0.5 0.25` (or `HHT`, `GeneralizedAlpha`) and
`analysis Transient` instead. Python is the same through `ops.mpm(...)`.

**One step.** Supports at the committed positions; the active nodes (`2^k Σ_p S_ap > c_m`) become
Domain nodes — a node that stays active keeps its tag, one that leaves is removed, one that enters
gets a NEW tag (a retired tag is never reused); P2G writes displacement 0 and the projected
velocity and acceleration and commits them; every particle element is re-pointed in place; the
grid conditions become this pattern's `SP_Constraint`s; the C++ `Domain::domainChange()` is raised
every step (the integrator re-reads the nodes only then); then `analyzeStep(dt)` (transient) or
`StaticAnalysis::analyze(1, false)` (quasi-static). G2P runs once, in the last particle element's
`commitState()`: positions move by Σ S u, F / stress take the converged trial state, velocity and
acceleration take FLIP increments (`mpm flip`, default 1); quasi-static leaves v and a alone.

- **Quasi-static dt is a pseudo time.** `mpm analyze <n> <dt>` steps your `LoadControl` with
  Δλ = dt (and its clamp to [dt, dt]) and puts your Δλ, min and max back afterwards; it says so once
  per call when that changes your value. The host's time series is evaluated at that pseudo time.
- **Retry.** A step that fails before any commit (Newton divergence, an inverted particle, a trial
  centre leaving the grid) is cut by `mpm cut <factor> <maxCuts>` (default 2, 4) and retried. Every
  cut prints one line: the time, the new dt, and which cut of how many. The two solvers differ in how
  long a cut lasts. In the assembled one there is no regrowth: the cut dt holds to the end of that
  `mpm analyze`, which still ends at t₀ + n·dt, and `<maxCuts>` is for the whole call. In the
  matrix-free one the cut dt holds to the end of the step that failed; the next step begins with the full
  dt, and `<maxCuts>` is for each step. The line of the matrix-free solver also says why the attempt
  failed and what it cost (#1590).
  The answer depends on the step size, so look at `mpm info retries` before you compare two runs.
  `mpm cut 2 0` turns a failed step into an error; `retries` then stays 0 in the matrix-free solver.
  `mpm info dtHistory` lists the accepted steps: those of the last `mpm analyze` in the assembled solver,
  those of all calls in the matrix-free one, where `mpm reset` does not clear it either (#1635). A failure after a commit began aborts the run
  (`mpm reset`); a material refusal at commit leaves the particles unmoved (ADR W17).
- **Tangent.** `mpm tangent full` (the default, WP-318) assembles the derivative of the particle
  force, F-bar terms included, so Newton converges quadratically where the material does.
  `mpm tangent reduced` is the matrix before WP-318, consistent to first order only, and near collapse
  Newton can stop converging with it: the slope of WP-318's gate T5 (8 cells) reaches its collapse
  criterion with no failed attempt under `full`, and stops short of it after 242 under `reduced`.
  **For the same accepted steps the converged answer does not depend on it, only the path to it.** If one
  setting cuts a step, the two runs take different steps and their answers differ: compare
  `mpm info dtHistory`. A block pushed sideways took 12 steps under `reduced` and 8 under `full`, with
  stresses 3.7 % apart; `full` on those 12 steps gives the stresses of `reduced`. The setting can change
  at any time, takes effect at the next step, and `mpm reset` keeps it. It serves the assembled and the
  matrix-free solver, and has no effect under `mpm kinematics small` or in mode F.
  - **`mpm kinematics small` does not keep the original geometry.** It leaves the rotation and the volume
    change out of the stress update, but the particles still move and each step starts from where they
    are. A collapse load of the unmoved shape needs displacements that stay small: a much larger `E`,
    where the collapse load does not depend on it. In WP-318's slope the moving geometry alone raises
    that load by 2.9 %.
  - `full` is unsymmetric for every material. `mpm analyze` therefore refuses a symmetric-storage system
    with it: `BandSPD`, `ProfileSPD` (also what a deck that names no system gets), `SProfileSPD`,
    `SparseSPD`, the distributed SPD systems, and PARDISO with a symmetric matrix type. Use UmfPack,
    SparseGEN, FullGeneral or `system Pardiso` (matType 0), or `mpm tangent reduced`.
  - **A non-associated DruckerPrager needs an unsymmetric system under every setting (#1509).** With `rhoBar`
    different from `rho` its own tangent is unsymmetric, so `reduced` and `mpm kinematics small` do not help:
    `mpm analyze` refuses the symmetric-storage systems above for the assembled solver and names the material and
    both numbers. It reads them at every call, so a value set by a `parameter` counts, and so does a restored one.
    An elastic stage (`mpm stage` 0) is refused too. `rhoBar` equal to `rho` (up to rounding, 1e-12 relative) is
    admitted, 0 and 0 included. One asymmetry is admitted with it: when `delta2` is above 0, a point on the cone and on
    the tension cut-off at once has an unsymmetric tangent for equal values too. It grows with `delta2` T0 / (9K),
    T0 = sqrt(2/3) sigmaY / `rho`: about 1 % of the elastic modulus at 0.03 and 10 % at 0.3. An unsymmetric system
    avoids it.
    `mpm solver matrixFree` stores no matrix and is not concerned.
  - `betaK` damping always uses the `reduced` matrix, because the damping force is part of the residual.
    `reactions -rayleigh` and `eleResponse <ele> dampingForces` report that force, also for a two-phase
    body (nothing at the pressures). `inertialForces` is `dynamicForces` minus `forces` minus
    `dampingForces`: at a pressure it holds the storage and coupling rates, not an inertia.
- **Empty support.** `mpm emptyNodes renormalize` (the default, ADR §5.3 amendment 232f): a
  support node is active when `2^k Σ_p S_ap > c_m` (WP-318), S the shape-function weights and 2^k the
  B-spline face-layer factor; the others are dropped and the kept shape functions are renormalised
  to a partition of unity, so a dropped node is absent rather than held. The rule compares weights,
  not masses: a dense body no longer removes the surface nodes of a light one, and the particle size
  does not enter. With equal particle masses it is the older rule, `m_a > c_m max m_p`, bit for bit. Mode A's default
  cutoff is **5e-2** (mode F's stays 1e-10); `mpm massCutoff` sets both. With a small cutoff,
  nodes held by one particle's GIMP tail make quasi-static Newton diverge. For M0b:
  `mpm emptyNodes exclude` (dropped nodes held at zero increment — it anchors free surfaces) and
  `mpm emptyNodes ghost <γ>` (kept, tied to their step-start position by a spring γ M₀ V / h²).
- **Tags.** Grid nodes and particle elements take tags above every tag in use at the first
  mode-A step (`mpm tagBase <node> <ele>` to choose). Create your FE components first.

**The matrix-free solver (WP-298).** `mpm mode implicit -matrixFree` or `mpm mode quasiStatic
-matrixFree` solves the same step by Newton–Krylov (GMRES) on the grid momentum. It makes no Domain
nodes or elements and needs no analysis objects. If you build a `Transient` analysis, it must use
Newmark: its γ and β are adopted. The same function admits both mode-A solvers. This one is
single-phase: no two-phase body, plate or traction. `mpm solver direct` goes back to the assembled one.

| Option of `mpm solver matrixFree` | Default | Meaning |
|---|---|---|
| `-tol <t>` | 1e-9 | Newton stops when the residual is below `t` times the larger of the step's first residual and the norm of the external forces |
| `-maxIter <n>` | 25 | Newton iterations; a step that needs more is cut |
| `-krylov <m>`, `-restarts <r>` | 40, 4 | GMRES iterations between restarts, and number of cycles. A linear solve that uses up m × r iterations is no error: Newton goes on with a rougher direction. Every iteration of a cycle keeps two vectors of the size of the grid unknowns |
| `-newmark <γ> <β>` | your Newmark's, else 0.5 0.25 | implicit only |
| `-jvp tangent\|fd` | the tangent, checked | the derivative of the force, or finite differences. Without the option the solver checks the tangent after two slow Newton iterations and, if it is wrong, uses finite differences for the rest of the step (with `twoLevel` it returns to the tangent when they are just as slow). Writing `-jvp tangent` switches that check off: do not write it for a material with an approximate tangent (`LadrunoSANISAND`; 298 §3, item 5) |
| `-precond block\|diag\|twoLevel` | `block` | nodal block or scalar Jacobi, or nodal blocks around a coarse grid (below) |
| `-coarseAfter <n>` | 80 | with `twoLevel`: the iterations that one linear solve may spend on nodal blocks before the step turns to the coarse grid; 0 = from the start, which is faster on large models that yield and slower on easy steps (below). It can be set again between two `mpm analyze` calls. It must be less than `-krylov` × `-restarts`, or the coarse grid is never built and no message says so (#1496) |
| `-coarseIncrements 0\|1` | 1 | with `twoLevel`: the displacements of the last three accepted steps join the coarse grid |

An option that is not named keeps the value of the earlier call, also over `mpm reset`, and the options may change
between two `mpm analyze` calls. `-jvp` (either value) and `-newmark` can only be undone with `wipe` and a new model:
after `-jvp fd`, `-jvp tangent` gives the unchecked tangent and not the default.

Its threads come from `ladrunoThreads`, as in mode F; `-openmp 1` never had an effect and is refused.
`mpm info matrixFree` answers 1 when it is set; mode explicit does not read it, and warns.

**`-precond twoLevel` (WP-1483)** changes how the linear systems are solved, not the answer. It pays where
their iterations grow: large models, and slopes or footings that yield over a wide zone. With
`-coarseAfter` above 0, a step that is easy with nodal blocks never builds the coarse grid and stays the same bit for bit. The coarse matrix is that of
the current `mpm tangent`, F-bar and the closing gaps of `mpm opening closed` included. `mpm info
mfCoarseBuilds|mfCoarseFallbacks|mfCoarseDofs` count the matrices, the linear solves that went back to nodal
blocks, and the size of the last one. Measurements: `298_mpm_matrix_free_implicit.md` §3.1.

**What the solver did.** `mpm info <counter>`: all count from the start or the last `mpm reset`, and since #1590 they
include the attempts that failed, so a run with cut steps shows what it really cost.

| Counter | Counts |
|---|---|
| `retries` | failed attempts that were cut; the assembled solver also counts the last one when the cuts run out |
| `mfNewtonIters`, `mfKrylovIters` | Newton iterations; GMRES iterations |
| `mfResEvals` | residuals, each one a material call on every particle |
| `mfMatVecs` | tangent products: about one per Krylov iteration on nodal blocks, three with the coarse grid, and ten more per build |
| `mfFdFallbacks` | times the solver left the tangent for finite differences (0 with `-jvp fd`) |
| `mfNonMonotone` | Newton iterations accepted although the line search found no smaller residual |
| `mfCoarseBuilds`, `mfCoarseFallbacks` | coarse matrices; linear solves that went back to nodal blocks |
| `mfWallP2GUs`, `mfWallResUs`, `mfWallMatVecUs`, `mfWallCoarseUs` | wall time in microseconds, returned as a floating-point number since #1590 (in Tcl use `format %.0f`, not `%d`): transfer to the grid, residuals, products, coarse grid. The products that set the damping of the coarse grid are in the last two, so do not add them |

`gridNodes` (active nodes) and `mfCoarseDofs` (size of the coarse matrix, 0 if none was built) belong to the last accepted
step. `domainChanges` and `connectivityChanges` stay 0 in this solver.

### Large 3D models with the matrix-free solver

Use this solver for one-phase soil when the assembled matrix gets too slow or too big: settlement, slope stability,
shaking. Consolidation and pore pressure need the assembled `mode implicit` or the explicit engine. Start from

```tcl
ladrunoThreads 12                        ;# the default is 1
mpm mode quasiStatic -matrixFree         ;# implicit for shaking
mpm solver matrixFree -tol 1e-5 -maxIter 60 -krylov 200 -precond twoLevel -coarseAfter 0
#   shaking: keep this line for the weight, and before the record give
# mpm solver matrixFree -coarseAfter 80
```

- **Coarse grid.** At its default `-coarseAfter 80`, `-precond twoLevel` made uniform `LadrunoJ2` slopes of 65,000 to
  520,000 particles 3 to 8 times faster than nodal blocks, a shaken `DruckerPrager` slope 1.4 times (11 strengths) and
  shaking steps 1.0 to 1.4 times, and changed little for a `DruckerPrager` settlement. The option was timed with
  `LadrunoJ2` and `DruckerPrager` only. Finite-difference solves always run on nodal blocks, so expect less from it with
  `LadrunoSANISAND`, whose tangent is approximate; time that model and `LadrunoHS` yourself.
- **When `-coarseAfter 0` pays** (#1625, tables in 298 §3.1). It took 9 to 41 % less time in every static model of 65,000
  particles and more, and up to half less on small slopes. It is not for every model:
  - *Small settlements:* leave the default. 0 took 11 % longer at 16,000 particles and 47 % longer at 2,000.
  - *Shaking:* compare the step with the time a P-wave needs to cross one cell, `h/cp` with `cp = sqrt((K + 4G/3)/rho)`.
    With steps of 4 `h/cp`, 0 took 18 to 24 % longer; at 8 it made no difference; at 12 to 20 it ranged from 15 % less to
    6 % more. Use 80 below about 8.
  - *Weight before shaking,* in `mode implicit` with large damped steps: 0 took 9 to 19 % less for 65,000
    particles, but 13 % more for a slope of 2,800. Set 80 again before the record.
  - *If in doubt,* run one step with the default and read `mfCoarseBuilds` and `mfKrylovIters` / `mfNewtonIters`. If it
    built no coarse matrix and needed fewer than about 20 iterations per Newton iteration, keep 80; from about 30 on, try 0.
- **Tied sides** refuse `-precond twoLevel`: take `-precond block`, and for the weight under a stiff structure `-krylov 150`.
- **Threads.** `DruckerPrager`, `LadrunoHS` and `LadrunoSANISAND` (IntScheme 1, 2 and 129) run their material calls on all
  threads, `LadrunoJ2` on one. One particle of a serial material makes the material calls of the whole model serial.
- **Memory.** GMRES keeps two vectors per iteration: 300,000 unknowns with `-krylov 200` need about 1 GB.
- **Tolerance.** `-tol 1e-5` is looser than the default 1e-9. Repeat one run with 1e-6 and compare the result you need.
- **Cuts.** Leave `mpm cut` at its default, so that one hard step does not stop a long run; every cut prints a line. The
  answer depends on the step size, so to compare two runs give both `mpm cut 2 0`: a failed step is then an error, and
  `retries` stays 0.
- **`DruckerPrager` stages.** Go from `mpm stage <tag> 0` straight to 2. Stage 1 raises K and G once, by the root of
  1 + p/p_atm of each particle, and stage 2 keeps the raised values (#1453).

**Settlement.** `mpm traction`, `mpm plate` and two-phase bodies are refused. Press a rigid footing with `mpm gridvel`:

```tcl
# soil surface at z = 5, h = 0.5: the box begins half a cell below the base and follows the footing
mpm gridvel foot box 0.0 0.0 4.75 1.0 1.0 6.0 v 0.0 0.0 -0.01 start $t0 track z
mpm analyze 10 0.1
puts "settlement 0.01 m, force [mpm condForce foot]"
```

`$t0` is the time at which the footing starts to move, after the gravity ramp. For a footing on top, `mpm condForce` reads
high by the weight of the soil that those nodes carry, about ρgh/2 per unit of loaded area: subtract that. The reading
before `start` is 0 and is no baseline. The dt of a quasi-static run is a pseudo time.

To press with a given load instead, use `mpm particleBodyForce`:

```tcl
# before the gravity ramp, which lowers the surface: the upper row of particles (z = 5, h = 0.5) on [0, 1] x [0, 1]
set x [mpm particleData x]; set m [mpm particleData m]; set top {}
for {set p 0} {$p < [llength $m]} {incr p} {
  lassign [lrange $x [expr {3*$p}] [expr {3*$p+2}]] px py pz
  if {$px < 1.0 && $py < 1.0 && $pz > 4.75} {lappend top $p}
}
# after the ramp: 50 kPa in 5 increments
for {set k 1} {$k <= 5} {incr k} {
  set b [lrepeat [llength $x] 0.0]
  foreach p $top {lset b [expr {3*$p+2}] [expr {-50.0*$k/5/[llength $top]/[lindex $m $p]}]}
  mpm particleBodyForce {*}$b
  mpm analyze 1 0.1
}
```

It is a force per unit mass, one flat list of 3 values per particle in the order of `mpm particleData`: the wanted force
divided by the mass of the particle, 0 where there is no load. The factor of `mpm timeSeries` does not scale it. Each call
replaces the whole list, a cut step keeps it constant, and `mpm reset` clears it. `mpm pforce` does not serve here: it is
refused after the first step, and given before it the load grows together with gravity.

**Slope stability.** Raise gravity with `mpm timeSeries` in small steps near collapse; a cut step then halves the load
increment too. A step that does not converge is no proof of collapse: use a criterion on the displacements, such as the
secant ratio of `318_mpm_modea_tangent.md`, section 1. Near collapse the time of single steps varies by factors, so
compare solver options on many strengths, not on one.

**Shaking.** Ground-motion patterns are refused; `mpm baseAcceleration` takes the record. The mode cannot change after the
first step, so ramp gravity in `mode implicit` too, slowly and with damping, and shake when the model is at rest.
`mpm reset` would discard the gravity state.

```tcl
# a level site has `mpm tie x` (3D: `mpm tie xy`) right after `mpm grid`
timeSeries Path 2 -dt 0.005 -filePath record.txt -factor 9.81    ;# the record in g
mpm timeSeries 1                         ;# the ramp of gravity
mpm rayleigh 5.0 0.0                     ;# only to settle
mpm analyze 200 0.05                     ;# gravity, and settle
loadConst -time 0.0                      ;# holds gravity, not the record
mpm rayleigh [expr {4*3.14159*$xi*$f1}] 0.0      ;# the damping of the soil: the ratio xi at its first frequency f1
# mpm solver matrixFree -coarseAfter 80  ;# here, if the weight was given with -coarseAfter 0 (above)
mpm baseAcceleration x 2                 ;# one line per axis
mpm output shake.ladruno -every 20       ;# after the row, so that the motion of the base is in it
mpm analyze 8000 0.005
```

- **What is solved.** The model moves with its base, so each particle takes the body force −m a(t). A positive value means
  that the base accelerates along the positive axis. Displacements, velocities and accelerations are relative to the base.
  `mpm info baseAcceleration` gives its acceleration and then its velocity: add them to `mpm particleData a` and
  `mpm particleData v` for absolute values. The velocity is the integral of the record by the trapezoidal rule over the
  accepted steps, from 0 at the start of the run or after `mpm reset`.
- **Begin and end the record at zero.** If its acceleration jumps by Δa because a row is given, replaced or switched off away
  from zero, the particles of the implicit modes and the base do not take the same half step of the jump, and absolute
  velocities are off by Δa·dt/2 from then on. The motion relative to the base is right.
- **The clock.** The record is read at the time where the step balances its forces: the end of the step, the end of each part
  of a step that is cut, the alpha time of `HHT`. If the row is given at t > 0 the series is read from that time on, and
  `mpm analyze` says so. `-start t0` moves its beginning. Use `-start` or a start time in the series itself, not both.
- **What does not touch it.** The factor of `mpm timeSeries` does not scale the record, and `loadConst` does not freeze it. This
  differs from `pattern UniformExcitation`, which `loadConst` stops. `mpm baseAcceleration off` ends the shaking; the base keeps
  its velocity.
- **Which record.** On a base that is fixed in the shaken direction, or is a wall that holds it, the record is the motion of
  that base (WITHIN), not of an outcrop, and `mpm analyze` prints that. There is no absorbing boundary (#1326): waves reflect
  from every face of the grid that is not tied.
- **Sides.** For a level site tie every horizontal axis that is shaken, from the start: `mpm tie x`, in 3D `mpm tie xy`. Then
  the site settles straight down, and gravity gives the lateral stress by itself. One cell is enough for the site alone; the
  section "Tied sides" has a column to copy and says what a wider model needs. A side that holds the shaken direction, fixed
  or a wall, moves with the base. That is right for a rigid box. If the soil goes on beyond it, the motion near it is wrong,
  and for motion near the frequency of the site also at the centre of a model 10 heights long.
- **The lateral pressure** has to be given by hand only where `mpm tie` is refused (two-phase bodies, a load on a face, and the
  other cases in "What is refused") or the two sides differ. Hold only the vertical component at the sides and load the outer column of particles with K₀ρg(H − z) times the area of each.
  `mpm pforce` does it in the implicit modes, before the first step, so that it grows with gravity; the explicit ones refuse
  it. Without that pressure the soil slides out, and sand fails while gravity grows: a sand layer of 60 × 10 m (φ = 33°,
  c = 1 kPa) stopped in the gravity ramp. With it the layer finished gravity and 3 s of 0.3 g, but the first 5 m beside a side
  still moved outward by up to 9 cm, against 0.2 cm in the middle. Read results away from the sides, or hold the shaken
  direction and keep them far away.
- **A load on a face** (`mpm traction`) is a force without mass, so the record does not shake what stands on the soil. Model
  a building or a fill whose inertia matters as a body. The load also keeps its place in the grid, which moves with the base:
  after a block had slid 0.19 m below it, the load was still above the same point of the floor. The run ended with an error
  before the block had slid one cell, because less than 99 % of the load was over material.
- **The pore fluid** of a two-phase body is driven by the record too. Its seepage law leaves out the acceleration a of the soil
  relative to the base. Where soil slides or falls, the seepage velocity is therefore off by k̄ρ_F a: in a block 1 m long that
  falls at 1.5 m/s² the pressures were wrong by up to 570 Pa at k̄ = 10⁻⁶ m⁴/(N·s), and by 2 Pa at 10⁻⁹.
- **Damping** comes from `mpm rayleigh <alphaM> 0` or from γ > 0.5 (`-newmark 0.6 0.3025`); `mpm flip` below 1 also
  damps, but per step and not per second. `alphaM`, and `mpm damping local` in the explicit mode, act on the velocity
  relative to the base. The matrix-free solver has Newmark only.
- **Output.** Shake with one long `mpm analyze` and `mpm output ... -every N`: every call writes its last step, so a loop of
  one-step calls writes them all. A step is 13 doubles a particle with the default fields in 3D (52 MB for 500,000
  particles, before compression).
- **The motion of the base in the file.** `mpm output` writes `baseAcceleration` and `baseVelocity` beside the energies
  (`RESULTS/ON_DOMAIN`), if at the first step of the stage there is a row or the base still moves from an earlier one. A
  row that comes later is left out with a warning. After a gravity phase give the record and then a new `mpm output`: a file
  for the shaking alone.
- **Save and restore.** The database holds the record and the velocity of the base, so a run goes on in the middle of the
  shaking. `save` refuses a series that no restore can make, for the record and for `mpm timeSeries`: that is
  `SimulatedRandomProcess`, `DiscretizedRandomProcess`, and in classic Tcl the PEER motions. Give a `Path` instead. After
  `loadConst` a `Constant` does the same in `mpm timeSeries`.

**After the run** read the counters above:

| Counter | What it tells |
|---|---|
| `retries` | the attempts that were cut: take smaller steps or raise `-maxIter` |
| `mfKrylovIters` / `mfNewtonIters` | on `LadrunoJ2` slopes 5 to 13 a step with `-coarseAfter 0`, 21 to 48 with the default 80. Far above that, look first at `retries` and `mfFdFallbacks`: a finite-difference solve runs on nodal blocks and can take `-krylov` × `-restarts` iterations. If both are 0, compare with `-precond block`; much loose material is one reason |
| `mfFdFallbacks` | the tangent of the material is not exact, or a line search failed: expect many more material calls |
| `mfCoarseFallbacks` | solves whose coarse matrix was unusable, for example with pieces that nothing holds. Loose material as such does not raise it |

| Command | What it does |
|---|---|
| `mpm mode explicit\|implicit\|quasiStatic [-matrixFree]` | the engine mode |
| `mpm solver direct` / `mpm solver matrixFree [options]` | the mode-A solver: above |
| `mpm particleAcceleration <ndm·N values>` | the initial acceleration of every particle, before the first step (Newmark's start; mode implicit only) |
| `mpm gridvel <name> box <lo..> <hi..> v <value\|free ..> [start <t0>] [track x\|y\|z]` | prescribed grid velocity on every grid node in the closed box: Δu = v·dt per step; absent before `start`; `track` moves the box's lower bound with v. A moving `track` (or `translate`) component, neither `free` nor 0, needs `start <t0>` or `profile <t0> <Tr> <t1>` (an explicit start is finite, > −1e299): without them the box would move by v × 1e300, so `mpm gridvel` refuses it (WP-306, #1128), and `mpm analyze` refuses one restored from an older pack. For a rigid footing pushed into soil, start the lower bound half a cell below the footing base (`lo = −h/2`): a bound at the base loses the soil before each node row joins (WP-244, #1112). A non-zero value needs `constraints Transformation`, `Auto`, `Penalty` or `Lagrange` (Plain assumes homogeneous: refused). For particles alone `Auto` gives the same bits as `Transformation`; with finite elements beside them read first the three cases in the quirk `WP-1725-transformation-loses-memory-above-64-dofs`. In builds before WP-1725 take `Auto`: with `Transformation` a 3D run on `gimp`, `bspline2` or `bspline3` loses memory while it runs (#1725) |
| `mpm condForce <name>` | the grid internal force Σ V σ·∇S over the gridvel's nodes at the last accepted step (resisting-force sign). Mode A only. It is **not** the full reaction: the weight and the inertia of the material those nodes carry are missing. With gravity it is off by about ρgh/2 per unit width: a held floor under a column of weight 20000 reads 18750 at h = 1/4 and 19375 at h = 1/8, and a footing pressed into heavy soil reads high by the same amount |
| `mpm pforce <body> box <lo..> <hi..> <f..>` | a constant force per particle (centre in the box when the command is given), given before the first step and scaled by the time series, like gravity; returns the number of particles loaded, and refuses a box that holds none |
| `mpm rayleigh <alphaM> <betaK>` | Rayleigh damping on the particle elements (applied at once to live ones; `0 0` clears it) |
| `mpm tangent full\|reduced` | the particle matrix under the hypo kinematics (default `full`), above; `mpm info tangent` → 1 / 0 |
| `mpm emptyNodes`, `mpm cut`, `mpm tagBase` | above |
| `mpm info g2p\|acceptedSteps\|retries\|domainChanges\|connectivityChanges\|gridNodes\|mode` | counters (`g2p` counts G2P passes, one per accepted step; `retries` the failed attempts that were cut, and in the assembled solver also the last one when the cuts run out) |
| `mpm info mfNewtonIters\|mfKrylovIters\|mfResEvals\|mfMatVecs\|mfFdFallbacks\|mfNonMonotone\|mfCoarseBuilds\|mfCoarseFallbacks`, `mpm info mfWallP2GUs\|mfWallResUs\|mfWallMatVecUs\|mfWallCoarseUs` | the work of the matrix-free solver, failed attempts included: the table "What the solver did" above |
| `mpm info dtHistory\|gridNodeTags` | lists |
| `mpm debug failAttempt <k> [<m>] [afterTrial]` / `mpm debug reseed default\|always\|skip` / `mpm debug tangentCheck <scale> <eps>` | test hooks: fail the first m attempts of step k (`afterTrial`: after the material update, so the retry starts from a reverted trial state); the element tangent K against central differences K_FD, as [largest, mean ‖K − K_FD‖ / max(‖K‖, ‖K_FD‖), index of the largest, its ‖K‖, count, elements entering an opening or open (WP-320: left out of the first four), the largest ‖K_FD‖ / ‖K_e‖ over those, the smallest ‖K‖ / ‖K_e‖ over the others]; K is the one of the current `mpm tangent`, and a two-phase particle is checked on its displacement block (WP-318); recreate every node each step, or skip `domainChange()` on a step with no support change (wrong on purpose: W1). `tangentCheck`, `affineCheck`, `particleBlocks` and `assemble` need particle elements: under `mpm solver matrixFree` they make them for the call and leave the host as they found it (#1510). `failAttempt` and `reseed` act in the assembled solver only: the matrix-free one ignores them without a message; make its step fail with `mpm debug failTrial <id>` |

**Refused in mode A (loudly).** Both solvers refuse every setting that the table "Settings by mode"
marks `refuses`. The matrix-free solver also refuses any transient integrator but Newmark, and a free FE
DOF. The assembled one refuses: a symmetric-storage system under `mpm tangent full` with the hypo
kinematics, and under every setting with a DruckerPrager particle whose `rhoBar` is not its `rho` (both above); any transient integrator but Newmark, HHT, GeneralizedAlpha
(`LadrunoHHT`, `LadrunoGeneralizedAlpha` included, until a test admits them);
`VariableTransient`; any static integrator but `LoadControl` and, on an FE node,
`DisplacementControl` (WP-232n: never on a grid node, never with a moving gridvel) — every
arc-length; a prescribed velocity under the Plain handler; `betaK0` / `betaKc` Rayleigh on particles
(they name the stiffness of an earlier support); free FE DOFs with a two-phase body, a plate or a
traction (the traction only because no test holds the two together yet); element loads on particles.
Free FE DOFs on the single-phase path are admitted since WP-232n and checked at each step (the FE–MPM
seam section below).

**Recorders.** No stock recorder and no `recorder ladruno` may watch grid nodes or particle
elements: their tags start above yours and churn every step (ADR W4, amendment 232f), and
`recorder ladruno` would open a model stage per step. Particle output is `mpm output` (MODE
`implicit` / `quasi-static`, KIND `transient` / `static`).

**`reset` in mode A.** A plain `reset` does NOT reach the particles (it warns once): their state is
the host's, and reverting only their materials would drop plastic history under deformed
positions. Use `mpm reset` (particles, materials and the grid together). A plain `analyze` cannot
run the particle elements either: they move only inside `mpm analyze`.

**Restart.** `database File <name>`, `save <n>` between `mpm analyze` calls (after the first
mode-A step), then `restore <n>` — in the same process after `wipe` and `model basic …`, or in a
new one — rebuild your analysis and continue. Without `wipe`, `mpm analyze` and plain `analyze` can go on
with the analysis you have: they give the same bits as a new one (#1512, #1540; before, a kept analysis gave
wrong answers or ended the process), and you can change one part of it, `integrator` alone too. After
`mpm reset`, `integrator` alone and `printA` can still end the process before the next step, and `printA` after a change of
the model by hand too (#1618): build the whole analysis again there. A restore
without `wipe` right after the save, with no step in between, gives the run without a restore bit for bit
(#1539; before, the old grid conditions stayed beside the new ones, and the answer was wrong without a message
where a `gridvel` moved or ended). The particle state, the elements and their
materials, the grid nodes and the counters come back; re-issue `mpm output` with a new file name, because the old name
empties the file.

*Between a restore and the next step* every command works, `parameter`, `mpm rayleigh`, `criticalTimeStep`
and `save` included (#1578, #1465; before, some ended the process and `save` was refused). A few answers are
not there yet, because no database holds them: `eleForce` and `reactions` on particle elements give 0 without a
message after `wipe`, and `eigen` gives no usable value; `mpm debug seam` returns zeros and `nodeReaction` of a
tied node is 0 (a call of `reactions` then gives the node's other forces, without the tie's).

Some things are said, in every mode and with every solver, until a step is complete. A step that is refused or fails does
not count.

- **No material saves its tangent.** Every tangent that `mpm particleResponse` answers (`tangent`, `consistentTangent`, …)
  reads as elastic or 0, with a WARNING. An elastic material has its tangent at once. `mpm criticalTimeStep drainedPencil`
  and `undrainedPencil` do not need it: they use the elastic stiffness at the restored stress, so they answer at once. The
  first step has that limit of now. The run can still use an older one that is up to 5 % longer, and more where particles move
  inside their cells (section 7c of the interface). So a step that the run took can be refused after the restore: ask for the
  limit again.
- **DruckerPrager and LadrunoJ2 do not save their stress either.** `mpm particleResponse stress` reads 0 with a WARNING,
  and in plane strain `mpm particleData sigZZ` is NaN. `mpm particleData sig` has the stress.
- **LadrunoHS with `-implex` saves its corrected stress**, and the run answers the extrapolated one. After steps in stage 1
  every `mpm particleResponse` has a WARNING (one two-phase deck: `stress` 2.689 for -2.329), and in plane strain `sigZZ` is
  NaN. `mpm particleData sig` has the stress of the run. LadrunoHS without `-implex` has its stress at once.
- **LadrunoSANISAND** has its stress at once. With `-implex`, `implexError` and `implexDetail` (also written `ImplexError`,
  `ImplexDetail`) read 0, with a WARNING.

The next step puts all of these answers right, except `dualTangent` of LadrunoSANISAND, a diagnostic answer: in mode F, with
scheme 2, 300 of 5760 values were not those of the run six steps after the restore, without a message.

Nothing is said about these:

- **`mpm info dtHistory` and the counters of LadrunoSANISAND** (`ladrunoSubsteps`, `implexGuards`, `avgImplexError`) start
  again, after `wipe`, and also when a restore without it makes the model anew (the list is below).
- **The first step of LadrunoSANISAND** can take another path than the run (#1631), with `-implex` the stress too: 2e-5 off from
  the second step on in one deck. Without it, `alpha_in` was up to 1 % off after the first step (scheme 2, matrix-free) and the
  stress was the same to 1e-9. With `-reversalTol 0 -reversalRel 0` in both runs there was no such difference.
- **A save that was made before the first step:** the tangent then answers at once, and not always as in the run.

In both modes, a database older than pack
version 11 whose DruckerPrager has `H` not 0 and `theta` below 1 carries a back stress of the wrong sign
(#1457): one WARNING says so, at the restore or, for the assembled solver, where the state is first used
(`mpm analyze`, `mpm debug assemble`, a new save), and where the material has yielded the run must be done
again from the start.

**The files of a database (WP-1505).** `<name>.save.<n>` says whether save n was finished. `restore` refuses a
number that was not (a full disk, a killed process, a refused save) and any file with its end missing, and names
the file. Keep that file with the others when you copy a save. A save over an old number destroys the old state
before the new one is whole, so **alternate two numbers** in a long run: `save 1`, `save 2`, `save 1`, … Older
databases restore as before; when a number was saved again after a refused save in an older build, a WARNING says
that its state can be wrong. A build before WP-1505 cannot read a new database. If every number of a database that has a
`save 0` is refused and the message names `<name>.IDs.1.0`, delete that file: the other files have what is needed.

**Parameters and recorders are not in a database.** After a restore in a new process, or after `wipe`, there are none:
give them again. `updateParameter` on a tag that is not there says so (in Python it is an error). You need not remove a
Parameter before a save any more (#1252): an older build could not open a save that was made with two of them, and in a
chain of restarts every save from the second process on was lost. Those old saves open now.

Without `wipe`, a restore that keeps the model keeps the Parameters, also one that you gave after the save. One that makes the
model anew deletes them, with a WARNING that names them:

- with the host alone in the Domain, in mode F and with the matrix-free solver;
- in the assembled mode A, when a step was made since the save;
- when the last restore made the model anew and there was no `save` in this process since then.

What a kept Parameter keeps is its tag and what it acts on. The model has the value of the save again, but `getParamValue` still
shows the last one that you gave. In a plain finite element model some objects are made anew although the model is kept:
the materials of `LadrunoUP`, `Parallel3D` and `Series3D`, and the loads of a pattern that got another load since the save. A
Parameter on one of these acts on a deleted object, without a message: `remove parameter <tag>` and give it again.

A recorder that stays alive over a `save`, or over a restore that keeps the model, can lose rows: `recorder mpco`, and
those with `-T nsteps` or `-dT` (#1617). Take save numbers above the number of steps so far, and after a restore give new
recorders with new file names. A text recorder with `-dT` also writes nothing after `loadConst -time 0` until the time has
passed its last row: give a new one there too.

**Restart in mode F (WP-301).** The same commands, between `mpm analyze` calls, before the first
step too; there is no analysis to rebuild. The particles, their materials (the host sends them
itself), the `mpm contact` rows and every `mpm debug contact` tally, the anti-locking record, the
grid conditions, the stage records and the time series come back, and the run continues bit for
bit, at any `ladrunoThreads` count (set it again in a new process). Not restored, in either mode:
the particle writer (re-issue `mpm output`, with a new file name), Parameters (above: re-issue `parameter … loadPattern <tag>
…`), and the last step's contact dumps and route-S grid pressure. A restore without `wipe` is
admitted and replaces the live host's state (reuse the datastore the save opened; with only the
host in the Domain, OpenSees rebuilds the host instead, with the same result). A record that
fails to restore leaves no partial materials: `mpm analyze` and `criticalTimeStep` refuse, and
a restore that failed after it began to overwrite the host also refuses `mpm reset`, until a
restore succeeds. When a restore without `wipe` reaches the live host (same datastore, and nothing changed the
Domain since the save: neither its components nor its change stamp, which `domainChange` raises too) the Parameters stay usable (a stage Parameter points at the host; material Parameters are registered again with the restored materials; one no restored
material answers is named in a WARNING: `remove parameter <t>` and issue it again). Otherwise
(a mode-A step since the save, a host-only Domain) OpenSees rebuilds the whole Domain: the run
equals `wipe` + restore, and recorders and Parameters must be re-issued as after `wipe`; that
rebuild prints one `WARNING Domain::recvSelf` naming the Parameter tags and the recorder count it
deletes (WP-306, #1301). The warning is worded for any OpenSees deck; in an MPM deck, read a
Parameter in it as possibly a soil stage switch (`parameter <t> loadPattern <host> stage …`):
until you issue it again, the next `updateParameter` on that tag errors and the stage stays
where the save left it. `mpm reset` after a restore goes back to the state at
the first `mpm analyze`; the Domain clock is yours (`setTime 0` to rerun the same epoch). Spec:
`tests/mpm_interface.md` §6.9.

**Verification (mode A).** `tests/test_ladruno_mpm_implicit_engine.py` (Zone-A, Python and classic
Tcl): the implicit self-weight column, the Newmark bar (the re-seed leg), the failed-step retry,
the no-cell-crossing re-seed (normal = forced re-creation, skipped differs), recorder synchrony,
restart both ways in both engines, every refusal, engine parity, and the data rows (cantilever QS
tip at two cutoffs, exclude against ghost, Newton iterations per step).
`tests/test_ladruno_mpm_implicit_gates.py` holds the fine-resolution gates (cantilever and footing
r2 / r3, the plate with a hole) — `LADRUNO_MPM_GATES=1`, too long for Zone-A. Both read
`tests/mpm_implicit_cases.txt` (232f-V); a `TBD` expected value is skipped loudly. The suite
joins the MPM mutation family.

## Tied sides: a level site that goes on for ever (`mpm tie`, #1669)

`mpm tie x` makes `xmin` and `xmax` one side: what leaves the model on the right is its own left neighbour, so the model is
one period of an endless layer. Under shaking a level site then settles straight down. It cannot spread, and no side holds
its motion.

| Command | What it does |
|---|---|
| `mpm tie <axes>` | ties the two sides of each axis named. `<axes>` is one string over `x`, `y` and in 3D `z`, as in `mpm fix`: `mpm tie x`, `mpm tie xy`. Calls add up |
| `mpm tie off` | removes every tie |
| `mpm info tie` | ndm numbers, 1 = tied |

- **When.** After `mpm grid` and before the first step. Later it needs `mpm reset`, which keeps the ties as it keeps
  `mpm fix`. Tie before the weight, because a `mpm fix` at the sides cannot be taken back after it.
- **Where it works.** Single-phase soil in 2D and 3D, `gimp` and `linear`, with and without F-bar, in the explicit driver and
  the four implicit and static ones, on any number of threads. What is refused is in a table below.
- **Length.** A tied axis has 1 cell, or 4 and more. In 3D an axis that is not tied may be one cell thick too, with its
  normal fixed.
- **The rule.** On a tied axis with n cells only the nodes 0 to n − 1 exist, and node number i stands for node i modulo n. The
  weights use the number before the remainder. A particle is never moved back: one that leaves on the right keeps x > `xmax`.
  So `mpm particleData x` minus its first value is the displacement, and F, stress, velocity and acceleration do not change
  when it crosses.
- **Lateral stress.** Tied from the start, gravity gives the K₀ of the soil by itself. Nothing is pushed by hand.
- **Endless slope.** Incline `mpm gravity` and keep the surface level. A surface that rises from one side to the other is a
  saw, not a slope.

Where this section gives no other source, its numbers come from a program outside the fork: 2D, friction soil 20 m deep, h 2 m,
2 Hz on a fixed base. Unless the text says otherwise the soil is `DruckerPrager` with q = 0.9 p, without cohesion and without
contraction. In models without a tie that program gives the stresses of the fork to 4e-10.

### One cell for a level site

**Use one cell for a level site**, 1 × 1 in 3D. It is the exact column of the endless layer, it has one answer, because
nothing in it depends on x, and it runs in seconds. A longer model is for what stands on the site.

```python
import numpy as np
import opensees as ops

H, h, g = 20.0, 2.0, 9.81                              # depth of the soil, cell size (m); gravity (m/s2)
rho, K, G = 2000.0, 2.133333333e8, 8.0e7               # kg/m3, Pa: Vs = 200 m/s
dt, steps = 0.02, 300
t = dt*np.arange(steps + 2)
record = 0.15*g*np.sin(4*np.pi*t)*np.clip(np.minimum(t, 5.0 - t)/0.5, 0.0, 1.0)      # 0.15 g, 2 Hz, 5 s

def particles(name, columns):
    return np.array(ops.mpm('particleData', name)).reshape(-1, columns)

def site(cells):
    """A level site `cells` cells long: first positions, settlement by the shaking, stress (xx, yy, xy)."""
    ops.wipe()
    ops.model('basic', '-ndm', 2, '-ndf', 2)
    ops.nDMaterial('DruckerPrager', 1, K, G, 2.0e3, 0.2449489743, *[0.0]*7, rho)
    ops.mpm('grid', 1, '-origin', 0.0, 0.0, '-h', h, '-cells', cells, 11)    # as long as the soil; air on top
    ops.mpm('tie', 'x')
    ops.mpm('fix', 'ymin', 'xy')
    ops.mpm('body', 1, 'box', 0.0, 0.0, cells*h, H, '-ppc', 2, '-mat', 1, '-rho', rho)
    ops.mpm('mode', 'implicit', '-matrixFree')
    ops.mpm('cut', 2, 0)                               # two runs compare only when no step is cut
    first = particles('x', 2)
    # the weight, in large steps with much damping
    ops.timeSeries('Path', 1, '-time', 0.0, 300.0, 1.0e9, '-values', 0.0, 1.0, 1.0)
    ops.mpm('gravity', 0.0, -g)
    ops.mpm('timeSeries', 1)
    ops.mpm('solver', 'matrixFree', '-maxIter', 60, '-newmark', 1.0, 0.5625)
    ops.mpm('flip', 0.0)
    ops.mpm('analyze', 50, 10.0)
    before = particles('x', 2)
    # the shaking
    ops.loadConst('-time', 0.0)
    ops.timeSeries('Path', 2, '-dt', dt, '-values', *record.tolist())
    ops.mpm('solver', 'matrixFree', '-newmark', 0.5, 0.25)
    ops.mpm('flip', 1.0)
    ops.mpm('baseAcceleration', 'x', 2)
    ops.mpm('analyze', steps, dt)
    return first, before[:, 1] - particles('x', 2)[:, 1], particles('sig', 3)

x1, down1, stress1 = site(1)
print('settlement of the level ground %.3f mm' % (1e3*down1[x1[:, 1] == x1[:, 1].max()].mean()))
```

The fork prints 5.504 mm, and the program outside gives the same. In 3D the grid is `-cells 1 1 11`, the
tie `xy`, the base `mpm fix zmin xyz`, and the record one line per axis.

- **Choose the cell size and the time step with the column.** For soil that compacts they change the settlement by 10 to 20 %:
  10.5, 11.4 and 12.7 mm at h = 2, 1 and 0.5 m (dt = 0.02, 0.01 and 0.005 s), and 13.0, 12.1 and 13.8 mm with F-bar. This is
  the soil above, with 2 kPa of cohesion, plus a contraction of 0.1 (`rhoBar` −0.0272), at 0.15 g for 10 s.
- **Tie every horizontal axis that is shaken.** In 3D the other one may be tied too, or have its normal fixed
  (`mpm fix ymin y`, `mpm fix ymax y`) and be one cell thick. Shake x and y in one run: for soil that yields, two runs added
  are wrong (4.5 mm instead of 5.6 mm on an absorbing base).

### A wide model: compare it with the column

**A wide model has the free field of the column only while its rows stay uniform.** Where soil that compacts yields strongly,
round-off grows into bands, and the settlement then depends on round-off and on the length of the model. At 0.2 g for 15 s, in
soil without cohesion and with a contraction of 0.1, the column gave 114.1 mm in every run, 4 cells 133 to 141 mm; with F-bar
130.0 mm against 100 to 112 mm. The tie does not cause this and cannot cure it. So run the
column beside every wide model and compare the rows of particles far from the structure:

```python
x, down, stress = site(20)                             # the wide model, here without a structure
far = np.abs(x[:, 0] - x[:, 0].mean()) > 10.0          # the soil that the structure does not disturb
for y in np.unique(x[:, 1]):
    row, ref = far & (x[:, 1] == y), x1[:, 1] == y
    print('y %4.1f: settlement %.3f mm, column %.3f mm; spread of the stress in the row %.0e' % (
        y, 1e3*down[row].mean(), 1e3*down1[ref].mean(), np.ptp(stress[row], axis=0).max()/np.abs(stress1).max()))
```

- **How to read it.** While the site is uniform the settlements are equal and the spread is tiny, below 1e-9 here. From about
  1e-2 on the soil has localised. Without a structure nothing else can make the rows differ, so run the wide site once without it.
  Look after the weight and after the shaking.
- **Which number to quote.** The settlement of the free field is that of the column. Use the wide model for what the structure
  changes, and give a range for it when the free field does not agree with the column.

### What the first step checks

Both sides are one, so they need the same height and the same layers, and the soil must fill the grid from side to side. Nothing
else would show a mistake: the model runs and looks right. The checks run at the first step of an epoch, column by column in
3D. Give `mpm gravity` before that step: without it only the period and the particles outside the grid are checked, and the
rest is not made up for until `mpm reset`. H is the thickness of the soil at the thicker side.

| Check | Answer |
|---|---|
| always | one line: `mpm tie x: xmin and xmax are one side; period 80 (40 cells)` |
| a particle starts outside the grid on a tied axis | refused; the message names the place inside |
| a gap across the side of more than 0.25 h, in a row of cells below the lower of the two grounds | warning. Half a cell left empty at both sides gave −67 to +21 mm instead of 6.2 mm. With a whole cell the weight stage stopped |
| the ground at the two sides differs by up to 0.1 % of H | nothing |
| by more, up to 5 % of H or one cell, whichever is less | warning |
| by more than that | refused. A structure or a trench at the side counts as ground: move the whole model along x by some cells, so that level ground is at both sides. The place of the side inside the period changes nothing |
| a row of cells below both grounds in which more than 10 % of the mass is another material tag | warning. A layer that jumped by one cell made the settlement wrong by half or more, also in the middle of the model |
| the same materials, and the mass in such a row differs by more than 10 % | warning: a hole, another density, or particles of a file that are unequal or do not fit the cells. One soil from `mpm body` never gives it |
| 3D: nothing ties or holds the other horizontal axis | warning: level ground flows out there. A dam that ends in its own slopes needs neither |
| 3D: another side holds the component of a tied axis too (`mpm fix ymin xy`) | warning: the soil cannot move with the wave. The surface moved at 0.003 instead of 0.43 m/s |
| gravity is largest along a tied axis | warning: nothing stops the soil |
| implicit and static drivers, every step: a particle moved more than one cell along a tied axis | one warning with the step: nothing stops the soil there, or the step is too large. A slope that could not stand slid 9.8 m in one accepted step |

After a refusal the explicit driver goes on as soon as the soil is right. The implicit and static ones have written output 0 by
then if there is an output file: call `mpm reset`, then repair the soil (#1712).

The limits of the height are strict because small steps do harm. Here the ground rose evenly over a period of 40 m and came
back in one step at the side (0.2 g for 5 s, level site 6.18 mm):

| Step at the side, % of H | 0.1 | 0.5 | 2.5 | 5 | 10 |
|---|---|---|---|---|---|
| largest settlement | +3 % | +14 % | +56 % | +127 % | +439 % |
| in the middle | 0 % | +0.5 % | +12 % | +33 % | +74 % |

They come from one soil and one frequency; with 2 kPa of cohesion the step of 5 % gave +87 %. Layers and random soil must be
equal at both sides too; the check compares
material tags, not stiffnesses.

### What is refused

| With `mpm tie` | Until when |
|---|---|
| two-phase bodies, `mpm plate`, `mpm traction`, `mpm pfix`, on any face | the next part of #1669 |
| `mpm contact` | a later part of #1669 |
| `mpm emptyNodes ghost`, on one cell only | stays: the springs would be weaker than in a longer model. `renormalize` (the default) and `exclude` work |
| `mpm solver matrixFree -precond twoLevel` | not planned. Use `-precond block`: a level site took 15 Krylov iterations a weight step with 30,720 and with 491,520 particles (fork, rollers in place of the tie). For the weight under a stiff structure add `-krylov 150` |
| `mpm seam`, and with it `pattern H5DRM` | stays: the seam does not look for particles across a tied side |
| `mpm gridvel … affine` whose velocity changes along a tied axis | stays: the two sides are one and have one velocity |
| `bspline2`, `bspline3`; a tied axis of 2 or 3 cells | stays |
| `mpm fix`, `wall`, `pfix`, `plate` or `traction` on a tied side, in both orders | stays: a tied side is no face |
| `mpm debug affineCheck` | stays |

A box of `mpm gridvel` may touch or cross a tied side: `xmin` and `xmax` are the same nodes, and each node counts once.

### With a building or an embankment

Keep the structure and its slopes at least one cell away from a tied side; where it stands inside the period changes nothing.

The structure repeats too, and its copies answer. On the fixed base of `mpm baseAcceleration` no wave leaves the model, so the
copies must be far away. No message says so. Error of the motion at the top of the structure (2D, elastic, one pulse at the
frequency of the site). The last two columns are for later, because the absorbing base of #1326 is not built yet:

| Period, in depths of the soil | embankment, fixed base, 5 % damping | building, fixed base, 5 % | embankment, absorbing base, no damping | building, absorbing base, none |
|---|---|---|---|---|
| 4 | 0.59 | 0.21 | 0.25 | 0.29 |
| 8 | 0.28 | 0.12 | 0.10 | 0.12 |
| 12 | 0.16 | 0.09 | 0.05 | 0.07 |
| 16 | 0.09 | 0.06 | 0.03 | 0.04 |
| 24 | 0.03 | 0.03 | | |

Today take 16 depths for an embankment and 12 for a building to stay within 10 %; with an absorbing base about 8 will do. Repeat
the run with a longer period, because the error does not fall steadily. For large 3D models of this kind wait for #1326.

### Output, restart, solver

- **Output.** In the file `POSITION` lies inside the grid, so a particle that crosses jumps by one period. The field
  `SIDE_CROSSINGS`, which the file then has without being asked, says how often it crossed. Add it times the period, axis by
  axis, before you take a displacement (`232a_mpm_contracts.md` §2.6).
- **Restart.** The database keeps the ties (pack version 13), and `restore` gives the model those of the save. So a save without
  ties unties a tied model, and the run goes on with free sides and looks right. A WARNING says so only when the restore keeps
  the live model. After `wipe` or `mpm reset`, and in every model without finite element nodes, it builds the model anew and
  is silent (#1713): check `mpm info tie`.
- **The assembled solver** joins nodes at both ends of the model, which doubles the band: take `system Pardiso` or `UmfPack`,
  not a band or profile solver. A drawing of the Domain shows long elements from side to side; no result reads them.
- **Sand models:** level sites of `LadrunoSANISAND` and `LadrunoHS` gave the same numbers with 1, 4, 5 and 6 cells, to 1e-9, in
  a check by hand. No test of the repository has one.

**Verification.** `tests/test_ladruno_mpm_tie.py`; `tests/test_ladruno_mpm_tie_messages.py` for the checks and the refusals;
`tests/test_ladruno_mpm_tie_io.py` for a block that crosses the side, the output and the restart. Where the soil stays
uniform, 1 and 4 cells agree to 2.5e-8 and 8 cells to 6e-8 (limit 1e-6; the tests run 8 cells for one deck), and with the
program outside the fork to 1.5e-7 (limit 1e-5). The
settlement by shaking of a closed column is 6.073 mm against (1 − K₀)ρgH²/(3K) = 6.131 mm, and that of elastic soil under an
initial stress 109.433 mm against 109.445 mm. A block that slides through the side five times has the stresses of the same
block on a long grid: every bit in the explicit mode, to 5e-9 in the matrix-free one (limit 1e-6). Mass and momentum are no
test of a tie: wrong versions keep them.

## B-spline bases, images, the particle body force (WP-232i)

Frozen interface: `tests/mpm_bspline_interface.md` (B1–B12); ADR 232 §8 P3.

**The bases.** `-basis bspline2` (quadratic, support `|r| < 3h/2`, 3 nodes per axis) and
`-basis bspline3` (cubic, `|r| < 2h`, 4 nodes per axis): node-centred uniform B-splines on the same
vertex lattice as GIMP, with the same single ghost layer and node ids. `S(0) = 3/4`,
`S(±h/2) = 1/2`, `S(±h) = 1/8` (quadratic); `S(0) = 2/3`, `S(±h) = 1/6` (cubic); C¹ (cubic C²).
Admissibility is the centre rule (`lp` is ignored, as for `linear`). A B-spline grid needs at least
two cells on every axis (`mpm grid` refuses fewer). In mode A every particle element has the full
3ᵈ (quadratic) or 4ᵈ (cubic) support, so a 3D quadratic run sits at the top of mode A's memory per
particle-element (27 nodes).

**The boundary treatment (K4): images on `fix` faces.** A B-spline's support reaches the ghost
layer from inside the grid, so zeroing the ghosts (what `fix` does on GIMP and linear grids) would
leave a first-order boundary layer. On a B-spline grid every ghost behind a face with `fix` is the
**image** of its mirror node: for a component the face fixes, its velocity is the mirror's negated
(odd); for a free component, the mirror's (even). This is the method of images — the body plus its
reflection across a symmetry plane — so a roller face (fix the normal component) is reproduced
exactly, and a clamped face (fix all) to second order. A face that fixes only tangential
components is an **antisymmetry** plane: the image is odd in the tangential components and even in
the normal one. The face-layer node lies on that plane: its fixed components carry no momentum or
force, and the active-node cutoff tests its mass times 2^k (k = the number of `fix` faces through
it), the mass the body plus its reflections would give. With both, a half model with a roller on
its symmetry plane equals the full symmetric model to round-off (G8 in mode F, G8-A in mode A at
the default cutoff, G8-F-cut at `massCutoff 0.05`). In mode A the ghosts behind a `fix` face are never
Domain nodes: their shape functions are folded into their mirrors per component (no MP constraint,
so any constraint handler works). GIMP and linear grids are unchanged. **`wall`** faces keep the
slice-1 treatment (face and ghost layers alike) and are first order on a B-spline grid; a face with
both `fix` and `wall` is refused there, and so is a `gridvel` box reaching the ghost layer behind a
`fix` face. A prescribed B-spline node velocity (`gridvel`) is a control-point value, not the
material velocity at that node.

| Command | What it does |
|---|---|
| `mpm particleBodyForce <ndm·N values> \| -clear` | a body force per unit **mass** for every particle, one flat list in `mpm particleData` order, **not** scaled by the load factor; set it between any two `mpm analyze` calls (each step, for a manufactured solution); held until replaced; cleared by `mpm reset`; carried by a mode-A database restart; a stale length (particles added since) is refused at `mpm analyze`. Mode F adds it to gravity in P2G; mode A to the particle element's external force. A step that mode A cuts and retries keeps it constant over its sub-steps |
| `mpm particleVelocity <ndm·N values>` | the initial velocity of every particle, before the first step (kept by the `mpm reset` snapshot) |
| `mpm info basis` | 0 gimp, 1 linear, 2 bspline2, 3 bspline3 |
| `mpm debug shape <x..> [-lp ..] -folded` | per own node: id, then per component `S′`, `∇S′` (the images' fold) |
| `mpm debug shape1d <h> <lp> <r> -basis bspline2\|bspline3` | the 1D factor (default `gimp`) |

**Restart format.** The host's restart pack is version 13. Versions 1 to 12 still restore in mode A: a
pack holds what its build knew, so version 1 comes back with no particle body force. A run with `-precond
twoLevel` adds one record at the very end, under any version from 7 on. Mode F needs
version 6 or later (WP-301).

**Tcl.** Both list commands read through the shared argument cursor, so classic Tcl accepts them
(`mpm particleBodyForce {*}$b`), but computing a body force per particle per step is a Python idiom;
the manufactured-solution harness is Python only.

**Contracts.** The `.ladruno` particle group writes `GRID/BASIS = "bspline2" | "bspline3"` (232a §2
as amended; no minor bump — a reader older than the amendment refuses the value by name). Contract 1
is unchanged: `mpm particles -file` into a B-spline grid is refused (the set's basis differs from
the deck's).

**Verification (WP-232i).** `tests/mpm_bspline_cases.txt` holds every row with its pre-registered
gate. `tests/test_mpm_engine_core_cpp.py::test_cpp_mpm_bspline_core` (g++, `tests/mpm_bspline_core_check.cpp`):
G1, G1-K4, G8 and the body force on the core. `tests/test_mpm_mms_reference.py`: the manufactured
solution's derivation (`tests/mpm_mms.py`) by centred differences, never against MPM.
`tests/test_ladruno_mpm_bspline_basis.py`: G1, G1-K4, G7, G8 through the binaries, classic Tcl too.
`tests/test_ladruno_mpm_bspline_mms.py`: the MMS rows on 1/h = 8, 16, 32 (Zone-A; in the MPM
mutation suite). The full ladders are the warrant run, `tests/mpm_bspline_warrant.py`, results in
`tests/data/mpm/bspline/` (checked by `tests/test_mpm_bspline_warrant_results.py`); method and
tables in [[232i_mpm_bspline_mms]].

## Anti-locking: the cell-centre F-bar (WP-232j)

Frozen interface: `tests/mpm_antilocking_interface.md` (J1–J13); ADR 232 §9 phase 4.

**What it does.** With `mpm antiLocking fbar`, every particle's deformation-gradient increment
of the step is rescaled so its volume change is the one of its background cell:
`ΔF̄ = (det ΔF_c / det ΔF)^{1/d} ΔF`, where `ΔF_c` is the increment of the bilinear (2D) /
trilinear (3D) field of the cell's corner nodes at the cell centre and `d = ndm` (plane strain:
the in-plane 2×2 block, `F_zz = 1`). That is de Souza Neto et al. (1996)'s F-bar, on the step
increment as in implicit MPM (Coombs et al. 2018), with the background cell as the averaging
domain: every particle of a cell gets the same volumetric increment, one constraint per cell, and
nearly incompressible flow (J2 plasticity, non-dilatant Drucker–Prager, ν → 0.5) stops locking at
2×2 particles per cell. Only the increment is modified; the carried `F`, its volume `V = det F V₀`
and the stress follow from it. The internal force is the one work-conjugate to that kinematics,
`f_a = V [σ g_a + p̄ (ĝ_a − g_a)]` with `p̄` the in-plane (2D) or full (3D) mean stress and `ĝ`
the cell centre's corner gradients — a B-bar force (Hughes 1980) beside the F-bar kinematics — so
the internal power is `V σ : ℓ̄` and the scheme keeps the energy balance (gate row L9). Without it
(the 232j round-2 build) a soft free body under FLIP gained energy without bound. One rule for `gimp`, `linear`, `bspline2` and `bspline3`, in mode F
(after the grid update, before the material call) and in mode A (inside the particle element).

**Where it does nothing.** A homogeneous (affine) field is unchanged (to 1e-12). A particle keeps its
own increment (the fallback) only when a corner of its cell is not an active node: a corner below
the cutoff (mode F's 1e-10 of the largest particle mass, mode A's 5e-2 on the sum of the weights) or an inactive `ghost`
node. The corners of a particle's cell always carry that particle's own mass, so this almost never
happens: it did not happen once in the 232j warrant records (the free surface's cells keep the
averaging). `mpm particleData antiLocking` (0 off / 1 averaged / 2 fallback, last accepted step) and
`mpm info antiLockingCounts` (averaged, fallback particle-steps this epoch) report it.

**Mode A.** The corners of a particle's cell always lie in its own support, so the particle
elements keep their node sets, sizes and memory (about 0.4 kB more per element, on or off). A surface
load (`mpm traction`) adds nodal forces and leaves the F-bar on. The tangent gains the anti-locking
terms: their exact derivative under `mpm tangent full`, WP-232j's first-order ones under `reduced`. Both are **unsymmetric in general** (`reduced` is symmetric for
small-strain elasticity), so `mpm tangent reduced` does not lift the refusal below: use an unsymmetric system (UmfPack,
SparseGEN, FullGeneral, `system Pardiso` with matType 0).
`mpm analyze` refuses every symmetric-storage system with `fbar`: `BandSPD`, `ProfileSPD`,
`SProfileSPD`, `SparseSPD`, the distributed SPD systems, and PARDISO with a symmetric
matrix type. The restart pack carries the setting since version 3; a version-2
database (232i) restores with anti-locking off. **`mpm tangent`** is in the pack since version 10
(WP-318). An older database restores mode A with `mpm tangent reduced`, the matrix it ran with, and
says so with a WARNING; when its particle masses differ the WARNING adds that the active grid nodes
may differ, because the cut-off now compares weights. A database saved under `mpm kinematics small`, or by
a matrix-free run with `-jvp fd` (which builds no matrix), never used the setting: it restores the default,
`full`, and only that second part is said. Mode F restores the default, with no message.

| Command | What it does |
|---|---|
| `mpm antiLocking off \| fbar` | default `off` (every answer bit for bit as before); fixed for an epoch like `mpm mode` (change it after `mpm reset`) |
| `mpm info antiLocking` | 0 off, 1 fbar |
| `mpm info antiLockingCounts` | [averaged, fallback] particle-steps over the accepted steps of this epoch |
| `mpm particleData antiLocking` | per particle, the last accepted step's path: 0, 1 averaged, 2 fallback |
| `mpm debug affineCheck <A: ndm²> <b: ndm>` | L1 hook: the affine field A x + b on every support node; returns [max rel change, max \|Δε̂\|, averaged, fallback, refused]. Refused with `mpm tie`, whose two sides cannot have two velocities |
| `mpm debug tangentCheck <scale> <eps> -antiLocking off` | the 232f tangent check with the F-bar suppressed on the same elements (L2) |
| `mpm debug packVersion 1\|2\|3\|4\|5\|6\|7\|8\|9\|10\|11\|12\|13` | the restart layout of the next database save only (test hook). 13 is the current one. A host that needs more than was asked writes the current layout with a WARNING: mode F or a contact row needs 6 (WP-301), the matrix-free solver 7 (WP-303), `mpm opening closed` 9 (WP-320); with a seam row a version below 8 is refused (WP-232n), with a row of `mpm baseAcceleration` one below 12 (#1639), with a tied side one below 13 (#1669) |
| `mpm debug failDump <path> [<k>] \| off` | on every mode-A attempt that fails before commit, append the k particles with the largest residual at their support nodes: time, attempt, id, x, residual, trial stress, tangent norm / initial, apex flag (< 1e-2), path, det ΔF_c / det ΔF |

**When to use it.** Plasticity with isochoric or nearly isochoric flow (J2, Tresca, Drucker–Prager
with small dilatancy), and elasticity near ν = 0.5, at 2×2 (3×3×3) particles per cell. It is off by
default; flipping the default is the owner's call. It changes nothing for a homogeneous
deformation, so a compressible elastic body converges at the same order (gate row L5).

**Footing runs (K6).** The footing cases run the same solution ladder as the FE references, per
accepted step: KrylovNewton (NormUnbalance 1e-6, 40), NewtonLineSearch (1e-6, 60), KrylovNewton
(1e-5, 80, "relaxed"), then halve the step (floor 5e-4 of pseudo-time). The harness drives it
(`tests/ladruno_mpm_antilocking_harness.py::run_ladder`): `mpm cut 2 0`, so a failed try reverts to
the last accepted step and the next try (`algorithm`, `test`, `mpm analyze 1 h`) starts clean.

**Verification (WP-232j).** `tests/mpm_antilocking_cases.txt` holds every row with its
pre-registered gate. `tests/test_ladruno_mpm_antilocking_kinematics.py`: L1 on the header (g++,
`tests/mpm_antilocking_core_check.cpp`) and through the binaries, both modes, every basis, 2D and 3D;
L8 (the setting's round trip, classic Tcl = Python, refusals, the restart pack).
`tests/test_ladruno_mpm_antilocking_tangent.py`: L2. `tests/test_ladruno_mpm_antilocking_switch.py`:
L7's switch oracle (in the MPM mutation suite). The long rows (L3, L4, L5) are the warrant run,
`tests/mpm_antilocking_warrant.py`, results in `tests/data/mpm/antilocking/` (checked by
`tests/test_ladruno_mpm_antilocking_results.py`); L4 also replaces 232f's footing xfail in
`tests/test_ladruno_mpm_implicit_gates.py`. Method and tables: [[232j_mpm_antilocking]].

## Soil that opens and closes again: `mpm opening closed` (WP-320)

Law, derivation and gates: [[320_mpm_opening_memory]].

**The problem.** When particles of a cohesionless soil move apart, `DruckerPrager` returns to its
tension cut-off and adds the opening to its plastic strain. On the way back it builds pressure from
the opened volume and not from the closed one. A body that is thrown up and lands, or a slope whose
surface loosens and is buried again, gains volume, and the pressures after contact are too high.

**What `closed` does.** The particle keeps the opening as a gap g, a volume strain that is not plastic
strain. In stage 2, while g > 0, the particle carries no shear and its mean stress stays at the cut-off,
T₀/3 = σ_y √(2/3) / (3ρ). When the particle is compressed the gap closes first, and only then does the
pressure rise. In a step that crosses the contact the soil is loaded by the part of the step after the
contact, in volume and in shear. The shear stress a point held before it opened is lost.

**Stages.** The elastic stages (0 and 1) have no cut-off and do not close a gap: an open particle would build
its full pressure there with the gap still open, and lose it in one step when the stage goes back to 2. So
under `closed` a `DruckerPrager` tag stays in stage 2 while one of its particles is open:
- `mpm stage <tag> 0|1` is refused then, and changes nothing;
- a `materialState` parameter reaches the material directly, so the next `mpm analyze` is refused, in both
  modes. The message names the material and the number of open particles. Put the stage back
  (`mpm stage <tag> 2`) or `mpm reset`. The reset closes the gaps and leaves the stage where it is.

With `off`, or when no particle of the tag is open, every stage change is accepted as before. A few
particles of a free surface can stay open for good after a landing (16 of 128 in the gates' thrown block,
brought to rest with `mpm damping local 0.7`, with gaps up to 7e-4). One is enough for the refusal, so do the
elastic stages before the soil opens.

| Command | What it does |
|---|---|
| `mpm opening off \| closed` | default `off` (every answer bit for bit as before); fixed at the first step of an epoch, like `mpm antiLocking`; `mpm reset` keeps the switch and puts every gap to 0. Before or after `mpm body` and `mpm stage`: the same answer |
| `mpm info opening` | 0 off, 1 closed |
| `mpm info volume` | [Σ V, Σ V e^−g, particles with a gap, largest gap]. The second is the **solid volume**: it leaves out the gaps and keeps elastic strain and plastic dilation. Under `mpm kinematics small` it is Σ V |
| `mpm particleData opening` | the committed gap of every particle, 0 where there is none |
| `mpm particleResponse opening` | [g, kind, fraction] of every `DruckerPrager` particle at its last update: 0 elastic, 1 cone, 2 entry, 3 open, 4 closing elastic, 5 closing on the cone; the fraction is the part of the step before the apex (2) or after the contact (4, 5), 0 open, 1 closed. [0, −1, 0] with `off` |

**Which materials.** `ElasticIsotropic` and `LadrunoJ2` have no cut-off and are unchanged.
`DruckerPrager` is admitted when its cut-off sits at the apex of the cone: H = 0, δ₂ = 0,
K_inf = K_o (or δ₁ = 0) and ρ̄ ≥ 0. Any other set is refused by name with the parameter that is in the
way, when the switch is turned, when a particle is added and at every `mpm analyze` (a `parameter`
can change a material). `LadrunoHS` and `LadrunoSANISAND` are refused: they need a law of their own.

**Mode A.** The closing tangent is not symmetric, so `mpm analyze` refuses every symmetric-storage
system when a `DruckerPrager` particle is present (the list of `mpm antiLocking fbar`). The tangent of
an open particle is the material's floor, 1e-3 of the elastic one, and not a derivative: the stress of
an open point is constant.

**The time step.** An open particle has a large volume and no stiffness, and it is closed again before
it carries load. Under `closed` the critical step uses the volume without the gap (not less than V₀, unless the particle
is compressed below it), so it does not fall while a body flies apart. `drainedPencil` and `undrainedPencil`
do the same (the water part of `undrainedPencil` keeps the whole volume), and they
take the elastic tangent of every particle, open or not: neither the floor of an open point nor the closing tangent is a
stiffness to read a time step from. So route S keeps the limit of the closed soil while a body is open, also under `off`.

**Restart.** The pack carries the switch and the gaps (version 9). An older pack restores with `off`.

**What it does not do.**
- The **total** volume Σ V still grows where particles are apart at the end of the run (loose grains at
  a toe). Read the solid volume to see whether the soil gained any.
- In a **saturated** column (`mpm twoPhase`) the water holds the volume of a cell and not the volume of
  each particle. Some particles open and their neighbours are squeezed by the same amount, so part of the
  false effective pressure of an undrained body stays.
- It does not carry an opening across a change of stage. From an elastic stage to 2: a point that is in
  tension beyond the cut-off at that moment opens from there, and the tension it already had becomes plastic
  volume. From 2 to an elastic stage: refused while a particle is open (Stages, above).
- Cohesion is not lost on separation, and the pore water never cavitates.

## Soil particles — LadrunoSANISAND and LadrunoHS (WP-232k)

Interface `tests/mpm_soil_interface.md` (D1–D23); results [[232k_mpm_soil_models]].

| Material | Admitted | Options |
|---|---|---|
| `LadrunoSANISAND` | 3D and PlaneStrain. Mode A on every basis (quasi-static runs only measured); **mode F on `bspline2` / `bspline3` only** (K0, below) | IntScheme 1, 2, 129 (others refused); `-implex`; floors `-Pmin`, `-Presidual`, `-pRe` at their defaults unless you choose (ADR-93: the owner's) |
| `LadrunoHS` / `LadrunoHSSmall` | 3D and PlaneStrain, both modes, every basis | `-smallStrain`, `-sigmat`, `-implex`; **`-sig0` / `-sig03` refused** |

- **Threads.** Both models are on the thread allowlist since WP-258 (SANISAND with IntScheme 1, 2 and
  129), so mode F, the matrix-free solver and, since WP-260f, the particle elements of the assembled
  mode A thread their material calls (one-phase bodies).
- **No initial stress.** Soil particles take no `mpm stress` offset (interface Q2). The geostatic
  state comes from staging: stage 0 (elastic) under the gravity ramp, then the flip. In route S a LadrunoSANISAND that starts in
  stage 1 from zero stress can give wrong settlements without a message. With IntScheme 1, the default, a smaller step makes that
  rarer and does not cure it (#1732).
- **The stage switch is `mpm stage <matTag> <s>`**, both modes. It walks every particle material
  of the tag through the material's own `materialState`, so each particle gets the full switch
  (SANISAND's `Elastic2Plastic` reset included). `s` passes through unchanged: SANISAND 0/1, HS
  0/1, DruckerPrager 0/1/2 (UW DruckerPrager's 1 is still elastic; 2 is elastoplastic). A tag with
  no stage is refused, and so is stage 0 or 1 for a DruckerPrager tag with an open particle under
  `mpm opening closed` (above). `parameter <p> loadPattern <mpm> materialState|updateMaterialStage <tag>` +
  `updateParameter <p> <s>` and, in mode A, `updateMaterialStage -material <tag> -stage <s>` route
  into the same walk for SANISAND and HS (the last one in the assembled mode A only: the matrix-free
  solver has no particle elements). DruckerPrager particles answer only `mpm stage` and the parameter
  name `materialState`; the name and the command `updateMaterialStage` do not reach them.
- **SANISAND's stage is class-wide** (one static for every SANISAND tag in the process, FE and MPM).
  If it moves by a route that missed the particles (an FE element answering `updateMaterialStage`
  first, another tag's flip), `mpm analyze` is refused until `mpm stage` walks them. HS keeps its
  stage per tag and flips every instance lazily with the full transition.
- **Mode F needs a B-spline basis for SANISAND.** On `gimp` / `linear` the explicit cell-crossing
  noise excites the two-rows-per-cell stress pattern of ppc 2, and SANISAND locks it in (alpha
  moved in 70 of 160 particles; plasticity is not separated from a p-dependent elastic instability):
  the K0 meter gave A = 7.95 against DruckerPrager (bspline2: 0.66). `mpm analyze` refuses it,
  naming K0. Mode A is admitted on every basis (A 0.99 gimp, 1.06 bspline2), on quasi-static runs
  only. The admitted K0 passes engaged no SANISAND plasticity (alpha never moved); the plastic
  meter is K0p.
- **Add all bodies before `mpm stage`.** A SANISAND or HS particle added after its tag was staged to
  a non-zero stage would miss the walk, and is refused. `mpm stage` takes 0 or 1 for SANISAND and HS
  (DruckerPrager 0/1/2). Restart packs older than 4 are refused with soil particles.
- **Symmetric systems** (ProfileSPD, BandSPD, SparseSYM, PARDISO symmetric) are refused in
  mode A with a DruckerPrager particle whose `rhoBar` is not its `rho`, and with a SANISAND or HS particle unless `-implex` (its material tangent is the frozen isotropic
  elastic one). With `-implex` they also need `mpm tangent reduced` or `mpm kinematics small`: the
  default `full` is unsymmetric for every material (WP-318).
- **Refusals.** A trial refusal fails the step (mode F) or cuts it (mode A), naming particle,
  material and tag. A commit refusal (SANISAND `-implex` companion at its `-maxSubsteps` cap)
  aborts the run with the particles unmoved (W17) until `mpm reset`. HS has no commit refusal at
  particles.
- **Queries:** `mpm particleData sigZZ`, `mpm particleResponse [-size] <response>` (e.g. `state`:
  SANISAND alpha at 6–11, e at 24), `mpm info materials`. A particle whose material does not know the
  response adds nothing to the list. When no particle answers, the list is empty and a warning names
  the request; `-size` gives −1 for each such particle and does not warn.
- **Particle stress under `-implex` is the trial stress.** `particleData sig` / `sigHat` keep the
  extrapolated stress the step was equilibrated with, not the material's committed (corrected)
  stress. In the S1 one-point legs the gap is 0.035–0.233 relative from the first plastic step.
  Read the committed stress of SANISAND with `mpm particleResponse stress` (quirk
  `WP-232k-implex-particle-stress-is-trial`). LadrunoHS answers the extrapolated stress there too.
- **Restart** (mode A, and mode F since WP-301): the restored host re-asserts SANISAND's stage flag
  (pack v4).
- **Cost** (M0b upper bounds): a SANISAND plastic call 0.6–1.2 ms; serial.
- **Grid motion for drivers:** `mpm gridvel <name> box <lo> <hi> affine <L> [ref <x>]`, changed
  per step with `mpm gridvel <name> setAffine <L>`; `mpm gridvel … profile <t0> <Tr> <t1>
  translate <axis>` (a trapezoidal velocity, both bounds moving). Mode F now applies `gridvel`
  and refuses `mpm pforce` (#1109: both were silently ignored before); `mpm condForce` is mode
  A's and is refused in mode F. On a B-spline grid a moving box is checked each step: the step at
  which it reaches the ghost layer behind a `fix` face is refused (B10).
- **Local damping is not Galilean invariant** (`mpm damping local` acts on the absolute grid
  velocity): turn it off for a rigid translation and back on to settle.

## Two-phase particles — saturated Biot u-p (WP-232l)

Interface `tests/mpm_twophase_interface.md` (P1–P13, §7a, §7b, §7c); results [[232l_mpm_two_phase]].

```tcl
mpm twoPhase <body> -Kf <Kf> -poro <n> -rhoF <rhoF> -perm <k1> <k2> [<k3>] \
    [-alpha <a>] [-Ks <Ks>] [-stab off | auto <a0> | <alpha>] [-fluidBody <bx> <by> [<bz>]]
```

- **The flags are LadrunoUP's.** `-perm` is k̄ = k_hydraulic/γ_w per axis. The body's `-rho` is the
  saturated mixture density. The default stabilization is `auto 0.25`, with α_st = α₀h²/(K_d + 4G_d/3)
  and h the grid spacing. `-dynSeepage on` is refused.
- **Signs.** p is compression-positive excess pore pressure. A particle's `sig` is σ′. The fluid drive
  is λ·(`-fluidBody`, by default `mpm gravity`) − a(t), with the a(t) of `mpm baseAcceleration`.
- **Route by mode.**
  - **Route E, mode A (`mpm mode implicit`):** a monolithic u-p step. Every grid node carries
    ndf = ndm + 1 in a two-phase epoch. **Newmark only**: HHT and GeneralizedAlpha are refused, as
    are `quasiStatic` (no S or Qᵀ terms, so it cannot consolidate) and symmetric-storage systems.
  - **Route S, mode F (`mpm mode explicit`):** an explicit skeleton with an implicit pressure solve
    (Jacobi-PCG) and a velocity correction. Every particle takes its strain from the
    corrected grid velocity v₁ (USL, §7c). Particles carry p only.
- **Dry and saturated soil in one explicit run** (a slope or an embankment with a water table: one body above it, one below).
  - **Run such models again if they were made before 2027-01-01 (#1733).** The dry particles had another velocity rule than the saturated
    ones, and that fed energy in at every step size: velocities that grow without a message, or a surface that heaves. 3 m of dry soil on 3 m of saturated
    soil went from 0.31 to 11.6 m/s in 4 s; now it goes from 0.25 to 0.19 m/s and settles by 4.0 mm, as by hand. Dry on wet was the worst. Some
    columns with the saturated body on top grew too, and some models with the two bodies side by side. Strong damping hid it: with `mpm damping local 0.05` the velocity fell, more slowly than it should.
  - Not touched: runs in which every body is two-phase or none is, and mode A (`mpm mode implicit`).
  - The two bodies meet in the grid that they share, without slip: `mpm contact` is refused here.
  - The step limit is the same for all bodies (below). The dry body gets a damping of its own in such a run, and short waves get much of it. With `gimp` at 0.5 of the
    pencil, in % of critical: about 0.5 with 16 cells per wavelength, 1 with 12, 3 to 5 with 8, 10 with 5. `bspline2` has 1.5 to 2 times as much.
    Give the shortest wave that matters in the dry soil at least 16 cells (in the first mode of a layer on a fixed base that is 4 cells in its height), or take a smaller step.
    With `gimp` a tenth of the step leaves 0.1 to 0.3 of the damping. With `bspline2` it can help less: in a layer 2 cells high it falls only from 8.5 to 6.4 % of critical.
- **Conditions.**
  - `mpm pfix <face> <p0>`: a drained face. On B-spline faces only p0 = 0 is accepted.
  - `mpm plate <face> <F>`: a rigid, frictionless plate, one normal unknown. F is the total force,
    positive into the body, × λ.
  - `mpm traction <name> <face> <lo..> <hi..> <t..>`: consistent nodal forces, GIMP / linear only.
  - A face without `pfix` is impervious.
- **Cutoffs.** `mpm pressureCutoff <c>` (default 5e-2) sets p-activity: a node's p is active only if
  some two-phase particle has S^p > 0 there and the two-phase particles' weights pass the cutoff:
  2^k Σ S > c in mode A (WP-318), their nodal mass above c·m_max in route S.
  `mpm massCutoff` is the u side's cutoff.
  - Mode A refuses `massCutoff` > `pressureCutoff` with a two-phase body.
  - In a route-S step of a two-phase model, a u node below max(massCutoff, pressureCutoff)·m_max is
    dropped, and each particle's u weights are renormalised over its remaining nodes (mode A's
    `renormalize`), so a free block translates exactly (T13).
- **Route S's time step.** The step must satisfy dt ≤ s·Δt_d, where Δt_d is the drained pencil
  (`mpm criticalTimeStep drainedPencil`) and s is `mpm safety`. Keep s at 0.67 or below when the soil can get stiffer in the
  run: the limit is made anew only after a rise of 10 % or after 100 steps, and with s = 0.7 small elastic blocks then grew,
  with return code 0 (#1733). The default of 0.5 is far below that.
  - s defaults to 0.5. Values in (0.5, 0.7] run with a warning once per epoch, and s > 0.7 is
    refused (T7's measured USL limit: gimp 0.7×, bspline2 0.8×).
  - **Δt_d comes from the elastic stiffness of now** (since 2027-01-01, WP-1615): the one that each particle has at its
    present stress, with its stage and its numbers, as if its strain turned in the next step. For soil that yields it is
    smaller than the one from the current tangent that stood here before. `drainedPencil` gives the same number, also right
    after `updateParameter`, `mpm stage` and a restore: no step is needed before you ask. The run makes it anew when a
    particle changes its cell, after 100 steps, a stage walk, a restore and a reset, when a stiffness rose so much that
    the step may be too long, and before it refuses a step.
  - **While a load rises, the limit falls with it.** LadrunoHS and LadrunoSANISAND get stiffer with their stress, and a step
    that is close to the limit is refused after a few more: `… the last step had the limit 0.001955, made 2 steps ago, and since
    then the soil got up to 1.69 times stiffer, by a load, an update or a stage`. Take 0.4 of `mpm criticalTimeStep drainedPencil`,
    and ask again every few steps and after a refusal (nothing has changed then, so you can try again with a smaller step). A
    record at the base (`mpm baseAcceleration`) acts on the limit in the same way.
    LadrunoHS that gets 200 kPa in 0.1 s: with 0.4 a run of 123 steps had to ask again 6 times, with 0.49 a run of 111 steps
    35 times.
  - **What it costs.** Soil that yields gets shorter steps than before 2027-01-01, by about the square root of its elastic
    stiffness over the one of its path. So the factor grows with E_ur/E_oed and G_0/G_ur, and it stays at rest while the soil stays
    on its loading path. Examples from our columns, not maxima: elastic soil and LadrunoSANISAND 1.0; LadrunoJ2 and DruckerPrager
    1.0 to 1.1; LadrunoHS with E_ur/E_50 3 1.2 to 1.3, with E_ur/E_oed 30 1.6; LadrunoHS with small strain 1.6 to 3.1 while a
    load comes; with G_0/G_ur 10 and E_ur/E_oed 6 2.5 in the mean and 4.2 at rest. A run to the same end needed 1.0 to 1.2 times the
    steps, and 1.8 and 2.5 times with small strain (interface §7c). The comparison of the stiffness takes 0 to 1.4 % of a
    step and a new limit the time of 3 to 5 steps (512 to 640 particles).
  - **What the limit does not promise.**
    - **The basis `linear` can pass it (#1731).** Particles that move inside their cells change the limit before it is made anew. On
      `gimp` and `bspline2` the largest accepted step in our random models was 0.62 and 0.70 of the drained pencil of its moment.
      On `linear` it was 1.17, and 1.41 and 1.44 in two saturated elastic blocks that only fly through the grid. The second one had
      its velocity 103 % off after 284 steps, with return code 0. Take `gimp` or `bspline2`. With `linear` take `mpm safety 0.2` or
      less: that block was then right (1.1 % off, as with a tenth of the step).
    - **Soil that yields: run, not proven.** For elastic soil whose particles stay in place no motion grows up to 0.7071 of the drained
      pencil of now, also with dry and saturated bodies in one model (§7c). Before #1733 such a model could grow at every step that we
      tried: see "Dry and saturated soil in one explicit run" above.
  - `mpm criticalTimeStep undrainedPencil` reports the undrained limit. Route S is not bound by it,
    but at the default cap it runs below it anyway: on the gated soil (T2's), Δt_d / Δt_u = 1.414,
    so s 0.5 admits 0.707 × the undrained pencil.
  - `mpm debug routeSLimit off` lifts the limit and its cap (debug only; T7's scan uses it).
- **Queries and state.**
  - `mpm particleData p | pd | pdd`.
  - `mpm particlePressure <p..> [<pd..> <pdd..>]` and `mpm porePressure <body> uniform <p>` set the
    initial field; setting p by command re-arms A′.
  - `mpm info twoPhase <body>` returns [route, constants, α_st, pressureCutoff, max |π_⊥|].
  - `mpm info gridPressure` returns [id, p, p̂] for route S's last step.
  - `mpm kinematics small | hypo` (default `hypo`; the particles move under both, see "Tangent" under
    mode A); `mpm pressureBlend <α_p>` (default 1).
  - Output: the `PORE_PRESSURE` particle field (additive; ask for it with `-fields`, it is not a
    default field). Restart: mode A since pack 5, mode F since pack 6 (WP-301).
- **Serial.** No new threaded code. Mode A prints the existing serial warning, and the route-S
  pressure assembly and PCG are serial.
- **Refused.**
  - `mpm antiLocking fbar` with a two-phase body.
  - A non-zero `mpm stress` offset on a two-phase particle (stage under gravity instead).
  - Porous materials at particles (PDMY, PIMY, FluidSolidPorous).
  - Walls in route S; restart packs < 5 with a two-phase body.
  - A singular pressure projection, for example one particle per cell on B-spline.
- **Known limits.**
  - **A7:** route S refuses fix 2's term. An impervious B-spline face under a normal fluid drive,
    such as gravity over a fixed base, needs mode A, gimp / linear, or a drained face.
  - **T7 is a recorded miss:** with the USL skeleton, route S is stable only to 0.7× (gimp) / 0.8×
    (bspline2) the drained pencil, hence the cap above. For elastic soil whose particles stay in place 0.7071× is a proven bound (§7c, #1733).
  - **No drainage switch:** a face is drained or impervious for the whole epoch.
  - Porosity is constant (no J-update).
- **The particle-pressure motion residual.** Particles carry p with FLIP increments on a consistent
  L2 projection (P5a). When supports move, the part of the particle field outside the new supports'
  range stays on the particles and is never damped. The grid field and the field at the particles
  are accurate; the particle's own p can differ by a small residual (6e-6 γ_wH on the 0.044 m
  settlement patch column). Read the field at the particles when that matters.

## Threads in mode F (WP-253)

`ladrunoThreads <n>` (Python `ops.ladrunoThreads(n)`, or `LADRUNO_THREADS`) now applies to mode F's
explicit step. It is the same knob as the element loops (WP-107 / WP-192); the default is 1, and at 1
thread the step runs the serial code unchanged.

- **What threads.** The transfer loops always thread: the support search, P2G, the grid update, G2P,
  the second projection and the particle kinematics (dF, the polar kernel, the stress push), plus the
  admissibility check. The material calls (`setTrialStrain`, `commitState`) and the critical-Δt
  scan (`getInitialTangent`) thread only when every particle material is on the allowlist for
  both `ladrunoThreadSafeUpdate()` and `ladrunoThreadSafeForm()`. Among the materials MPM admits,
  those are the 3D `ElasticIsotropic`, DruckerPrager, HS and SANISAND (IntScheme 1, 2 and 129), in 3D
  and plane strain (the last three since WP-258). The 2D plane-strain
  elastic material is not Form-safe (class-wide `sigma` / `D` statics), and LadrunoJ2 is not on the
  list. With one particle of those two, the material calls run serially in particle order (the exact serial
  call sequence) between a parallel kinematics pass and a parallel stress push. On that path the
  OpenMP workers sleep through the serial material and commit loops (Intel / LLVM libiomp:
  `kmp_set_blocktime` 0 for that span, restored after; nothing changes with other runtimes).
  `mpm debug threads` returns the last step's [transfer-loop, material-loop] thread counts.
  (`mpm debug restoreProbe` is WP-301's restart test hook: [`recvSelf` calls on this host
  object, own materials the last one released].)
- **Same answer at every thread count, bit for bit.** P2G and the second projection are computed
  per node as a gather over the node's contributions in ascending (particle, entry) order, which
  is the serial loop's summation order. The slaved ghosts fold in the serial order. Reductions are
  max or lowest-id. Every particle array after any number of steps equals the 1-thread run exactly
  (`tests/test_ladruno_mpm_wp253_threads.py`).
- **Failures.** They are the serial ones: the lowest failing particle is named with the serial
  message (A7, kinematic or material refusal), the materials touched are reverted, and a commit
  refusal still aborts the run (W17).
- **Not threaded.** Route S (two-phase `advanceUP`) is unchanged by WP-253. The assembled mode A threads,
  since WP-260f, the update and the tangent of every particle element whose material is on the allowlist, if no
  body is two-phase; the other elements run serially in their place, and the commit is serial. The matrix-free solver uses the
  same knob as mode F. The nodal reactions of the assembled mode A's particle
  elements are summed on one thread at every thread count (WP-318), so a reaction recorder on a large
  model does not use the threaded loop. A threaded request that runs serial (route S, or an MPI
  binary without `-hybrid`) is announced once.
- **Test hooks.** `mpm debug failTrial <id ..> | off` and `mpm debug failCommit <id ..> | off`
  fail those particles' material trial, or make their commit declare a refusal, at every step on
  either material path. `mpm debug quietSpan` returns 1 when the worker-sleep span can act.
- **Profiler.** The coarse profile splits `mpm.advance` into `mpm.f.support`, `mpm.f.transpose`
  (threaded runs only: the node-to-entry transpose the gather needs, part of P2G's cost),
  `mpm.f.p2g`, `mpm.f.grid`, `mpm.f.g2p`, `mpm.f.project2`, `mpm.f.update` and `mpm.f.commit`.
  The step itself has `mpm.f.admissible` and `mpm.f.dtcrit`. The phase walls are wall time on the
  calling thread. With `-deep` and threaded material calls, the `mpm.f.material` elem_by_type rows
  sum each call's time on its own thread, so they show summed thread time, not wall time.

## Multi-body contact in mode F (WP-232m)

`mpm contact <bodyA> <bodyB> -mu <μ>` makes two bodies touch with Coulomb friction μ instead of
passing through each other. `mpm contact -clear` removes every row. Rows are configuration: give
or clear them at any time, and the next step uses the rows present when it starts. A repeated
pair replaces its μ, and `mpm reset` keeps the rows. The full spec is
`tests/mpm_contact_interface.md`.

```tcl
mpm body 1 box 0.0 0.0 1.0 1.0 -ppc 2 -mat 1 -rho 2000
mpm body 2 box 1.25 0.0 2.25 1.0 -ppc 2 -mat 1 -rho 2000
mpm contact 1 2 -mu 0.3
```

- **What it does.** Every body named in a row gets its own velocity field on the grid (a
  multi-velocity grid, Bardenhagen, Brackbill & Sulsky 2000). Every other body shares the
  common field, which is today's single field. Where two joined fields meet at a node, the
  normal is the line between the closest points of the two bodies' particles around the node,
  without the components a `fix` holds there. It does not depend on where the surface sits in the
  cell or on the density ratio. If they approach **and** their particle extents
  along the normal meet (the gap test, K5′: the farthest particle edge of one body reaches the
  nearest of the other, at the step start), their normal relative velocity is removed and
  friction acts once per step. Without the gap test a pair engaged up to 1.5–3 h before the
  surfaces met. Momentum is conserved, swapping the bodies' labels
  gives the same bits, and grid conditions (fix, wall, gridvel) still win at that node. Local
  damping acts on each field's net force after contact. A no-penetration pass also runs in the
  second projection.
- **Limits.**
  - *Piles, and any body in a hole or a corner (#1480).* **A pile that fills its hole can stick without
    any friction**, round or square, in a full or in a quarter model: full piles of 1 cell radius fell at
    0.02 to 1.00 of the free fall. A block that slides along a wall and a floor at once makes 0.005 to
    0.35 of its way, and a pile does not reach the bottom of a blind hole. No clearance is known to be
    safe: with 0.3 cell full round piles fell at 0.00 to 1.00, with 1 cell at 0.10 to 1.00. Thin piles,
    fine particles and bspline3 need the most. A quarter model can hide it: a pile that fell freely there
    gave 0.02 as a full model. **Let the pile fall with μ 0 first, in the model, basis and particle size
    you will use, and do not read a side resistance from a pile that sticks there.** No tally shows it.
  - *Running into a concave corner.* The normal treats each body as convex within the node's support. A
    groove narrower than about two cells is filled, and so is the corner between a floor and a wall: a
    block that slides into it at 1 m/s runs up a slope that is not there, by up to 0.11 m at its edge.
    Refining the grid does not cure it.
  - *Friction next to a fixed face (#1475).* Keep a body of at least 1 cell (gimp, linear), 1.5 cells
    (bspline2) or 2 cells (bspline3) between the contact surface and a parallel face held by `fix`. In a
    thinner one the `fix` takes the normal force and its friction is missing: on a slab of half a cell
    over a roller face, μ 0.3, a third to a half of the friction acts, and a block slides 1.6 times **too
    far**. Without friction no thickness is needed. On a face with every component fixed the thin body
    does not slide at all. The run says once per epoch that friction is lost (`WARNING mpm contact --
    friction is not carried …`). Bodies that only pass such a face, 0.2 to 0.9 cell away (by basis), set
    it off too, and a real loss after that is silent until `mpm reset`.
  - *Particle shape.* At a contact face use square or cubic particles, or longer across it than along it.
    Longer along it by more than 1.4 to 1, they brake a body that slides past the edge of its neighbour,
    without friction: at 2 to 1 it fell at 0.06 of the free fall (#1487).
  - *Particle size.* Particles may get finer towards the contact, layer behind layer. Keep the sizes that
    meet there within 3 to 1, or a ledge of one fine column is taken for a flat face where a component is
    held: in a slot one cell wide a sheet fell through it, without a message (#1486). Where two
    components are held, do not mix sizes along the face by more than 2 to 1. Fine particles make a free
    edge count more: a sheet lost 7 % of its fall where the edge leaned 0.024 cell into its way.
  - *Overlaps.* An overlap of more than about two cells is no longer pushed apart. The contact is then
    too soft or the step too long. `nFallbackCum` does not tell you: it also grows, step by step, at a
    pair node in a concave corner where nothing overlaps. Look at the particles.
  - *Compression.* Particle half-lengths do not follow the deformation, so a strongly compressed
    surface closes its gap a little early.
  - *Rolling.* A rolling body is too slow on a coarse grid: by 38 to 48 % at 4 cells per radius, 7 to
    23 % at 8 and at most 4 % at 16. Use at least 16 cells per radius for 5 %.
- **Off is today's code.** With no row the step is the existing serial or threaded step, bit for
  bit. With rows, `ladrunoThreads` gives the same bits at every thread count, as WP-253 does.
- **Refused at a step** (the step changes nothing; the line names the node and the step index):
  - a node carrying the mass of three or more fields (K6);
  - a node where two fields meet with no row between them (K6a: a contact body against the
    common field, or two contact bodies with no row). Add the row.
- **Refused at `mpm analyze`:**
  - mode A (`implicit`, `quasiStatic`), which has no contact; its FE–MPM seam (WP-232n) is bonded only;
  - route S (a two-phase body, a plate, pfix or a traction);
  - a row whose body has no particle.

  A mode-F restart keeps the rows and the tallies (pack v6, WP-301; the last six since v11, WP-319: an
  older pack restores those as zeros and says once that its run had another contact normal); the dumps
  of the last step are not kept.
- **Reading it.** `mpm debug contact` returns 22 numbers: the rows, the last attempt (accepted,
  pair nodes, approaching, sticking, zero-normal and refused nodes, then the normal and tangential
  impulse and the energy removed), and the epoch's accepted steps and cumulative impulses and
  energy, then the second-projection corrections and the nodes the gap test held open (approaching,
  gap > 0), then the net work the contact took out of the two bodies by friction and impact (last
  attempt and cumulative, `Ed`, `EdCum`), the nodes whose normal came from a fallback (by gradients,
  by centroids), the cumulative count of all node-steps without a hull normal (`nFallbackCum`), and
  the nodes on a face held by `fix` that need no contact normal (`nHeldFlat`). Use `EdCum`, not
  `WCum`, for an energy balance: `WCum` is computed from the trial velocity and grows with the time
  step even for a block at rest. `Ed` can be slightly negative during an impact, and the error of the
  time integration itself is not in it. Why `WCum` grows: it is taken from the trial velocities, after
  the internal forces acted, so two bodies at rest, pressed together, add about dt² f² / (2 m_r) per
  node and step. In one arrested block it read 774.6 J where gravity had done at most 19.0 J of work.
  The impulses are sums of the nodal magnitudes over every pair, not resultants. `rows` lists
  [A B μ]. `record on` keeps the last attempt's per-node dumps for
    `nodes` (the pair nodes) and `grid` (every active field node). Classic Tcl returns them at full
  precision.
- **Mutation gate (C10).** Family MPM has six contact mutants: NOAPPROACH (no approach test),
  NORMALFLIP (the normal flipped), NOFRICTION (no friction), OLDNORMAL (the older normal and gap),
  NOFALLBACK (no normal for overlapping hulls) and HELDNOISE (the older rule at the nodes of a fixed
  face).

## The FE–MPM seam in mode A (WP-232n)

`mpm seam <name> -nodes <tag..>` ties FE nodes to the soil in mode A: each node becomes one
`LadrunoMPMSeamTie` element (33029) between the FE node and the grid nodes around it, re-pointed
every step as the particle elements are. The full spec is `tests/mpm_seam_interface.md`.

```tcl
mpm seam pile -nodes 101 102 103 104        ;# -k auto -alpha 1e3 -enforce penalty
mpm seam head -nodes 105 -k 1.0e8           ;# a stiffness of your own
mpm seam column -nodes 201 202 -free        ;# opted out: above the soil, never inside it
mpm seam pile -remove
```

- **What it ties.** The first ndm DOFs of the FE node (`-dofs` picks a subset); beam rotations
  stay free, and moment reaches the soil as force couples along a pile. The weights are the
  grid's basis at the node's step-start position (the hat under `linear` and `gimp`, the
  B-spline otherwise, folded at a `fix` face), with the mode-A cutoff (on weights) and the 232f
  renormalisation, so a node near the soil surface ties only to grid nodes that carry mass.
- **One tied node per cell at least,** where a face of elements holds the soil. With nodes two cells apart the soil hangs
  on points: a block of 4 cells swayed at half its frequency.
- **What it carries.** The grid is reset every step, so the tie keeps the accumulated slip s
  (and, under `-enforce al`, the multiplier λ, updated once per step) as the particle keeps its
  stress. Neither is reset when the node changes cells. `-k auto` reads α times the largest
  assembled grid-node stiffness diagonal around the node once, at the row's first step, then
  keeps it. `mpm reset` keeps the rows and re-births them at the next step.
- **`-enforce al` is for `quasiStatic` only.** `mpm analyze` refuses it in `mpm mode implicit`: the
  once-per-step update λ += K s acts as an integral spring. Under average acceleration it makes an
  undamped mass grow at every step size (with a damping c it is stable only if c·Δt > 2m), and a
  dissipative Newmark removes that only at large steps. Use `penalty`, the default. A model that
  goes from a static stage to a transient one needs penalty from the start, because `-remove`
  drops the force the row carries.
- **Tie nodes that touch the body.** The renormalisation gives a tie its full strength however few
  of its grid nodes carry mass, so a node above the ground would be glued to it. Each step checks
  the *raw weight sum*, the part of the node's weight that falls on grid nodes with mass, and the
  node's distance to the nearest particle (its box, x_p ± l_p). Below 0.5 and more than 0.25 h away
  the step is refused. Below 0.5, or below 0.95 and more than 0.05 h away, one warning per seam
  and epoch names the node. A node on the body's surface passes at any grid offset with 2 or more
  particles per cell and axis. Under `bspline2` the support is wider: a node up to 0.55 h above a
  flat surface still has a raw sum of 1.00, and nothing warns.
- **Free FE nodes.** Mode A admits free FE DOFs. At every step, before any grid node changes, it
  refuses a free FE node inside the particles that is in no row, a seam node outside the grid or
  with no massive grid node around it, and anything you added to a grid node (an element, a
  `fix`, an MP or a nodal load). The step changes nothing; `mpm debug seam` counts the refusal.
  Fully fixed FE nodes are never refused.
- **Refused at `mpm analyze`:** a seam row in mode F or with the matrix-free solver; a tie row
  with a two-phase body, a plate, a traction (no test holds the two together yet) or
  `mpm emptyNodes exclude|ghost`. The tie itself is
  symmetric, but `mpm tangent full` (the default) is not, so a seam deck needs an unsymmetric system
  as any other hypo deck does.
  `DisplacementControl` on an FE node runs exactly `nSteps` steps of your increment and never
  cuts a failed step: re-issue it with a smaller increment.
- **Known limit.** s and λ are global vectors, not co-rotated with the soil's spin: under a large
  rigid rotation of a loaded seam the carried force keeps its direction (ruling 5).
- **Reading it.** `mpm debug seam` returns 19 numbers about the last accepted step (rows, ties,
  free-row nodes inside the soil, the epoch's refusals, the FE-side and grid-side forces, slip
  and multiplier norms, the tie energy, support changes), then one more per tie row, in creation
  order: the row's smallest raw weight sum. The two forces are summed from the rows the ties
  assembled at the converged state. `reactions` after a step reads the same rows, so a tied and
  fixed FE node reports the force the soil put on it. `mpm debug seam ties` lists every tie;
  `mpm debug seamCheck <scale>` is the N0 hook. A restart keeps the rows (in the pack since version 8).

## Verification

- `tests/test_mpm_engine_core_cpp.py` — the pure core (`LadrunoMPMCore.h`) and the kernel entry,
  standalone with g++, against every case of `tests/mpm_cases.txt` and
  `tests/hypo_incremental_cases.txt` (232b's independent numpy oracle).
- `tests/test_ladruno_mpm_contracts_io.py` — Contract 1 in (232a's fixture; every malformed
  variant refused with its rule code), Contract 2 out (every file passes `ladruno_format.validate`
  and `tests/mpm_contracts.py`), the round trip, output synchrony, id stability, epochs, Tcl.
- `tests/test_ladruno_mpm_engine.py` — every case through `OpenSees.exe` **and** `opensees.pyd`,
  and the two engines against each other. The MPM mutation family's suite.
- `tests/test_ladruno_mpm_lifecycle.py` — refusals, lifecycle (the reset snapshot, parameters
  after `remove loadPattern`, initial conditions after the first step, a kernel refusal changing
  nothing), the stage path, the critical Δt from the initial tangent, and a two-leg check: every
  plastic particle's stress (LadrunoJ2, DruckerPrager) against perfect J2 plasticity driven through
  that particle's own strain path. Thread-count determinism of mode F is
  `tests/test_ladruno_mpm_wp253_threads.py` (WP-253).
- `tests/test_ladruno_mpm_contact_engine.py` — WP-232m's command and analyze refusals, the off
  path, momentum and swap symmetry through the binaries; the oracle cases are
  `tests/mpm_contact_cases.txt` against `tests/mpm_contact_reference.py` (232m-V).
- The ADR W17 paths (a kernel refusal fails the step; a commit refusal aborts with particles unmoved;
  a stale refusal count does not abort) are tested on the core with a mock material
  (`mpm_engine_check.cpp`). Of the admitted materials only SANISAND with `-implex` declares a commit
  refusal ("Soil particles").
- **Mutation gate (ADR-87 D2), family `MPM`:** `ZERO` drops the P2G internal force, `SCALE`
  multiplies the G2P position increment by 1.5. The suite is `tests/test_ladruno_mpm_engine.py`.
  Run conditions: the mutant `opensees.pyd` on `PYTHONPATH`, the default tests directory (not
  `--module-dir`, which runs pytest where the test files are not), and `LADRUNO_TCL_EXE` pointing
  at a nonexistent path in BOTH the baseline and the mutant run — a mutant build has no
  `OpenSees.exe`, so the Tcl half would otherwise run the normal binary and score as survivors.
  Measured on the Python half: ZERO 18/38 = 0.474 (floor 0.45), SCALE 22/38 = 0.579 (floor 0.55).
  The survivors are the unit hooks, the case orderings, the stress-free closed forms under ZERO,
  and the cases that never test a position increment under SCALE.
- Known: the 20%-compression self-weight column misses its frozen 0.03 (0.072, as in the oracle;
  uGIMP cell crossing) — a strict xfail per interface A4.
- Known, open: piles and bodies in a corner stick in contact (#1480) and a thin body on a `fix` face
  loses its friction (#1475), both above; a DruckerPrager column collapse gains volume, because
  plastic volume made in tension is never recovered (#1339); a B-spline body at rest on a `fix` face
  keeps a residual kinetic energy that `gimp` and `linear` do not show (#1340).
