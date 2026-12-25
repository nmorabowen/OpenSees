---
title: "WP-1435 — MPM: every setting is honoured or refused"
program: "#1075 (MPM)"
status: "brief and gates registered 2026-12-23, before any code; the owner kept the four refusals beyond section 2 on 2026-12-25 (Amendment 2)"
---

# WP-1435 — every `mpm` setting is honoured or refused

**Why.** The deep review of 2026-12-23 found commands that return success and do nothing, or do something other than
what was written. Each one gives a wrong answer without a message. WP-306 set the standard this WP applies to the rest
of the command surface: *each command either does what it says or refuses with a clear message.*

**No numerics change.** Every existing MPM gate stays bit-identical and no band moves. Two neighbours are out of scope:
the mode-A mass cut-off (WP-318) and the contact normal (WP-319).

## 1. Rules

- **Refuse** when the engine knows, from the command and the mode alone, that the setting has no effect.
- **Warn once per epoch** when it depends on where the material is, because material can move. The warning names the
  command, the face or box, and the number that shows the problem.
- A refusal changes nothing, returns an error in Python and classic Tcl, and names the setting and the modes that honour it.
- Guardrails that need knowledge of how the model was built stay out (owner, 2026-12-16: they belong in apeGmsh).

## 2. Items

| # | Today | Rule |
|---|---|---|
| R1 | Leftover arguments are dropped: `fix ymin x y` fixes x only; `gravity 0 0 -g` in 2D gives no gravity; `stress` takes a fourth value as shear | Every `mpm` sub-command refuses what it did not consume, and says what it read. For `fix`, the message shows the joined form (`fix ymin xy`). |
| R2 | The matrix-free driver skips `admitAnalysis`: `wall`, `damping local`, UniformExcitation and MultipleSupport patterns have no effect | One admission function for both mode-A drivers, with the driver as an argument. No second list of conditions. |
| R3 | Mode F ignores `rayleigh` (alphaM, betaK), ground-motion patterns, `emptyNodes`, `cut`, `solver matrixFree` | Refuse at `mpm analyze`, before anything moves. Values equal to the default are not a setting. |
| R4 | A `gridvel` box that catches no grid node does nothing | A box with no `start`, `track`, `translate` or `profile` that holds no grid node: refuse. A box that holds nodes but no node with mass: warn once. |
| R5 | `velocity`, `stress`, `shift`, `porePressure`, `pforce` and `twoPhase` accept a body with no particles | Refuse. `twoPhase` may be given before `mpm body`; it is then checked at `mpm analyze`. |
| R6 | `mpm body` clips a shape at the grid edge, or seeds twice on the same place, without a message | Warn, with the seeded and requested area (volume in 3D), or with the number of new particles closer than half a lattice step to an older one. The return value is unchanged. |
| R7 | `traction` and `plate` load grid-face nodes | Warn once when part of the loaded box has no particle in the cells next to the face, with that share of the load. Warn once when the material surface is more than 0.25 h from the face. **Refuse the step** when less than 99 % of the requested load reaches active nodes. |
| R8 | `pfix` drains only at the grid face | Warn once when the surface of the two-phase body under the face is more than 0.25 h away. |
| R9 | `mpm contact` gives wrong slides in ordinary cases (#1330) | One warning per epoch naming #1330 and the only configuration verified today. WP-319 removes it. |
| R10 | The guide contradicts the code or omits limits | Correct each place. Add the settings-by-mode table of §3, matrix-free, thread support for soils, the grid-face limits, `condForce` and `contactWork` as they are computed, and the smaller step margin of the `linear` basis. |

## 3. The table is the product

`tests/mpm_admission_matrix.txt` lists every setting against every driver: explicit, explicit with contact, route S,
assembled implicit, assembled quasi-static, matrix-free implicit, matrix-free quasi-static. Each cell says `honours`,
`refuses` or `warns`. The guide renders the same table. A cell that says `honours` has a test that shows an effect.

## 4. Gates, registered now

| Row | Gate |
|---|---|
| **A1 matrix** | One parametrised test runs every cell. `honours`: the answer differs from the same deck without the setting by more than 1e-6 relative. `refuses`: `mpm analyze` or the command fails, the message names the setting, and particle state is unchanged bit for bit. |
| **A2 completeness** | A test reads the sub-command list from the source and fails when one is missing from the matrix. |
| **A3 arguments** | Every sub-command called with one extra trailing token is refused, in Python; the cases of R1 also in classic Tcl. |
| **A4 loads** | R7: an exact box is silent; an overhang of h/4 and one of 2 h warn with the share; a gap of 0.5 h warns; a gap of 1.5 h refuses, in both modes. R8: flush silent, 0.5 h warns. |
| **A5 fails before** | A1, A3 and A4 fail on `747f83bae`; the failing cells are listed in the PR. |
| **A6 mutants** | `ADMSKIP` (the shared admission returns "ok") and `ARGDROP` (the leftover check returns "none") each turn A1 or A3 red. |
| **A7 no regression** | `tests/test_ladruno_mpm*.py` as on `ladruno`. A repository deck that a new refusal stops is reported with its reason, not edited silently. |

## 5. Work split

The matrix and the tests are written from this brief and the guide, without reading the new C++. The C++ is written by
another agent.

## Fails before

Gate A5. `tests/test_ladruno_mpm_admission.py` with today's behaviour: build `1cd5d1276`, whose MPM and DruckerPrager code
equals `747f83bae`; Windows, Python 3.12, classic Tcl included. **263 tests fail, 290 pass, 0 skipped.** Every cell that says
`honours` passes. Every failure below is a missing refusal or a missing warning, except where a line says otherwise.

**A1, `refuses` (102 cells).** The setting is accepted and does nothing. Two cells stop for another reason and
do not name the setting: `wall` in mfQuasiStatic (the block slides free of the floor) and `solver:direct` in mfQuasiStatic
(it asks for a static analysis). `pfix` in explicit switches a dry model to route S; the answer moves by 2e-9.

| Setting | Drivers |
|---|---|
| `velocity` | quasiStatic, mfQuasiStatic |
| `particleVelocity` | quasiStatic, mfQuasiStatic |
| `particleAcceleration` | explicit, contact, routeS, quasiStatic, mfQuasiStatic |
| `UniformExcitation` | explicit, contact, routeS, mfImplicit, mfQuasiStatic |
| `MultipleSupport` | explicit, contact, routeS, mfImplicit, mfQuasiStatic |
| `wall` | mfImplicit, mfQuasiStatic |
| `gridvel:empty` | all seven |
| `damping` | mfImplicit, mfQuasiStatic |
| `rayleigh:alphaM` | explicit, contact, routeS, quasiStatic, mfQuasiStatic |
| `rayleigh:betaK` | explicit, contact, routeS, quasiStatic |
| `flip` | quasiStatic, mfQuasiStatic |
| `safety` | implicit, quasiStatic, mfImplicit, mfQuasiStatic |
| `emptyNodes` | explicit, contact, routeS |
| `cut` | explicit, contact, routeS |
| `tagBase` | explicit, contact, routeS, mfImplicit, mfQuasiStatic |
| `solver` | explicit, contact, routeS |
| `solver:newmark` | explicit, contact, routeS, quasiStatic, mfQuasiStatic |
| `solver:openmp` | all seven |
| `solver:direct` | all seven |
| `pfix` | explicit, quasiStatic, mfImplicit, mfQuasiStatic |
| `porePressure` | explicit, contact, quasiStatic, mfImplicit, mfQuasiStatic |
| `particlePressure` | explicit, contact, quasiStatic, mfImplicit, mfQuasiStatic |
| `pressureBlend` | explicit, contact, quasiStatic, mfImplicit, mfQuasiStatic |
| `pressureCutoff` | explicit, contact, quasiStatic, mfImplicit, mfQuasiStatic |

**A1, `warns` (9 cells).** No warning: `contact` in explicit, contact; `gridvel:massless` in all seven.

**A1, a setting given between two steps (6).** Accepted:
`rayleigh:alphaM-explicit`, `cut-contact`, `emptyNodes-routeS`, `UniformExcitation-explicit`, `wall-mfImplicit`, `damping-mfQuasiStatic`.

**A3 (98 of the 140 cases).** One extra token, a number and a word, is accepted after:
`particles-file`, `shift`, `velocity-uniform`, `velocity-sine-x-x`, `stress-uniform`, `stress-geostatic`, `stage`,
`gravity`, `timeSeries`, `pforce-box`, `traction-q-ymax`, `plate-ymax`, `fix-ymin-xy`, `wall-ymax`,
`gridvel-g-box-affine-ref`, `gridvel-a-setAffine`, `condForce-a`, `damping-local`, `rayleigh`, `flip`, `massCutoff`,
`safety`, `antiLocking-fbar`, `kinematics-small`, `emptyNodes-exclude`, `emptyNodes-ghost`, `cut`, `tagBase`,
`mode-implicit-matrixFree`, `pfix-ymax`, `porePressure-uniform`, `pressureBlend`, `pressureCutoff`, `units-m-N-s`,
`units-m-kN-s-system-kN_m_s`, `output-close`, `analyze-contact`, `analyze-implicit`, `analyze-mfImplicit`, `reset`,
`info-numParticles`, `info-summary`, `info-twoPhase`, `criticalTimeStep-drainedPencil`, `particleData-x`,
`debug-activeNodes`, `debug-threads`, `debug-contact-rows`, `debug-reseed-default`.

**A3, the slips of R1.** `test_a3_fix_shows_the_joined_form`, `test_a3_the_slips_of_the_review` (4) and
`test_a3_classic_tcl`: all six Tcl slips return without an error.

**A4 (20).**

- `test_a4_an_overhang_warns_with_its_share`: `body-h/4-explicit`, `body-h/4-quasiStatic`, `grid-h/4-explicit`,
  `grid-h/4-quasiStatic`, `body-2h-explicit`, `body-2h-quasiStatic`, `grid-2h-explicit`, `grid-2h-quasiStatic`
- `test_a4_an_overhang_that_loses_the_load_is_refused`: `explicit`, `quasiStatic`
- `test_a4_a_gap_of_half_a_cell_warns`: `traction-explicit`, `traction-quasiStatic`, `plate-explicit`,
  `plate-quasiStatic`
- `test_a4_a_gap_with_no_active_node_is_refused`: `traction-explicit`, `traction-quasiStatic`, `plate-explicit`,
  `plate-quasiStatic`
  (`plate-quasiStatic` fails today after four cuts, without naming the plate)
- `test_a4_a_drained_face_away_from_the_surface`: `half-a-cell-routeS`, `half-a-cell-implicit`

**R5 (14).**

- `test_r5_a_body_with_no_particle_is_refused`: `velocity-uniform`, `velocity-sine`, `stress-uniform`,
  `stress-geostatic`, `shift-0.1`, `porePressure-uniform`, `pforce-box`
- `test_r5_two_phase_on_a_body_with_no_particle_is_refused_at_analyze`: `explicit`, `contact`, `routeS`, `implicit`,
  `quasiStatic`, `mfImplicit`, `mfQuasiStatic`

**R6 (7).**

- `test_r6_a_clipped_body_warns`: `side`, `floor`, `outside`, `disc`
- `test_r6_a_clipped_body_warns_in_3d`
- `test_r6_seeding_twice_on_the_same_place_warns`: `all`, `part`

**Found in the cross-check (1).** `test_a_number_is_a_gridvel_name_too`: in Python every number read as the same name.

## Amendment 1 (2026-12-23, after the first code, before any run of it)

The first code refused every setting that its driver does not read. That stops decks that set their numerical controls
once and then change stage or driver, although the problem they solve is the same. The orchestrator therefore ruled as
follows. The rows registered above keep their text; where they differ, this section holds.

**The principle (P).** *Refuse* a setting that the driver cannot honour when ignoring it changes the physics that was asked
for: loads, motions, boundary conditions, damping in a dynamic run, initial state. *Warn* once per epoch, and go on, when it
is a numerical control that only another driver reads. This replaces the first rule of §1 and narrows R2 and R3.

| # | Ruling |
|---|---|
| P1 | These cells go from `refuses` to `warns`: `flip`, `safety`, `emptyNodes`, `cut`, `tagBase`; `solver matrixFree` in the explicit family; `solver matrixFree -newmark`; `pressureBlend` and `pressureCutoff` without a two-phase body; `rayleigh` (alphaM and betaK) in quasiStatic and mfQuasiStatic only, because a static step has no rates. |
| P2 | These stay `refuses`: `velocity`, `particleVelocity`, `particleAcceleration`; `rayleigh` in the explicit family, and betaK in mfImplicit; `damping`, `wall`, `contact`, `pforce`, `traction`, `plate`, ground-motion patterns, `condForce`, `pfix`, `porePressure`, `particlePressure`; `stress` and `antiLocking` in route S; a `gridvel` box with no grid node. |
| P3 | A command that contradicts itself still fails at the command. A control that a warning covers is accepted there, and `mpm analyze` warns. `solver matrixFree -openmp` and `solver direct` with options stay refused, at the command and in every driver: no driver reads them, so a warning could name none. |
| P4 | The warning names the setting, says that this driver does not read it, and lists the drivers that do. All the controls that apply are named, each once per epoch. |
| P5 | The 99 % rule of R7 stands. **A4 is read so:** an overhang that loses more than 1 % of the load is refused; below that it warns with its share. An overhang of 2 h over empty cells loses 1.5 h of the load, so it warns only on a body of about 150 h or more. For 2 h the gate uses 240 cells for the warning and 4 cells for the refusal. |
| P6 | R4: a static `gridvel` box with `start` that holds no grid node is accepted and keeps its warning. The cost per step of the face checks (R7, R8) is accepted. |
| P7 | Mutants: `ADMSKIP` is 17 and `ARGDROP` is 18. The seam (#1325) uses 13 to 16, WP-320 19 and 20, WP-318 21 to 25. |
| P8 | The package is WP-1435. It was WP-317, a number that another pull request already used. |

**What a `warns` cell checks (gate A1).** The command is accepted without a message. The run ends bit for bit where the run
without the setting does. `mpm analyze` prints one WARNING that names the setting and lists the drivers that read it. A second
`mpm analyze` of the same epoch prints none, and a new epoch prints one again. `contact` (R9) and a `gridvel` with no mass on
its nodes (R4) warn for another reason, so they have no such list, and `contact` still acts.

**Gate A2 also covers the guide.** `test_a2_the_guide_shows_the_matrix` compares the guide's table with the matrix cell by
cell. It finds 43 differences in the guide of `f4d08beb7`, which predates these rulings.

**What changes in gate A5.** The new count is on `747f83bae` itself: Windows, Python 3.12, classic Tcl included.

| | registered | with the rulings |
|---|---|---|
| Tests that fail / pass | 263 / 290 | **296 / 283** |
| `honours` cells, fail / all | 0 / 169 | 0 / 169 |
| `refuses` cells, fail / all | 102 / 137 | 64 / 98 |
| `warns` cells, fail / all | 9 / 9 | 48 / 48 |

39 cells changed from `refuses` to `warns`. On `747f83bae`, 38 of them run and end bit for bit where the run without the
setting does; what is missing is the warning. The other is betaK in mfQuasiStatic, which that build refuses and the ruling
lets run. It is the one cell that passed before and fails now.

The rest of the difference is 26 new tests, of which 25 fail (the guide's passes, because it does not depend on the build),
and 7 that now ask for the warning of P6 (`start` in the seven drivers). The new ones are
`test_a1_a_control_given_between_steps_warns_then` (4), `test_a1_every_ignored_control_is_named` (7),
`test_a1_a_control_set_once_outlives_a_change_of_driver` (4) and `test_a1_a_pressure_setting_with_no_two_phase_body` (10). In
`test_a1_a_setting_given_between_steps_is_refused`, `rayleigh:betaK-contact` and `MultipleSupport-routeS` take the place of
`cut-contact` and `emptyNodes-routeS`, which warn now. A3, A4, R5 and R6 fail as listed above.

**Corrections after the first run of the mutants.** Five tests were added: `test_a1_a_dry_pfix_names_the_run_the_user_has` (3) and
`test_a3_two_phase_names_a_stray_number` (2). The A3 cases now also refuse the text `Invalid String Input!`, which is what Python
gave for a number that a command read as text. On `747f83bae` the file then counts **314 fail / 270 pass**: the 296, the five, and
13 A3 cases that were refused there with that text.

**A number where a text belongs (2026-12-23).** For a number, `units`, `output`, `debug failDump`, `debug particleBlocks` and
`debug assemble` kept that same text as the unit or the file name and reported success. For `None` or a path object the names of
`gridvel` and `traction` did it too. Rule R1 now covers this. One reader gives every sub-command the text as it was typed. A file
name or a unit that reads as a number is refused in Python and in classic Tcl alike, and the message names the slot; `7a.ladruno`
stays a name. The names of `gridvel`, `traction` and `condForce` are labels, so a number stays valid there in both. An argument
that is neither a text nor a number is refused before any sub-command reads it. 28 tests were added: one per slot (16), names that start with a
digit (9), a sweep that replaces every text of every form (1), classic Tcl (1) and one that finds a second reader in the source
(1). The file has **612 tests. On `747f83bae`, 332 fail and 280 pass**: the 314, the 16 slots, the sweep and classic Tcl.

**Gate A6, measured on the 612 tests** (mutants built from `71dc9daf2`): `ADMSKIP` 167/612 = 0.273, `ARGDROP` 141/612 = 0.230.

## Amendment 2 (2026-12-23): empty texts, words read by a letter, two test files

**Three more slips that answered success.** `velocity 1 sine xy xfoo ..` read the first letter of each word. `fix ymin ""`,
`units m N s -system ""` stored nothing, `gridvel` and `traction` took an empty name, `debug contact ""` answered as without it.
`particleResponse nonsense` returned an empty list without a message. The rulings:

- **An empty or blank text is refused in every slot**, in Python and classic Tcl, and the message names the slot. The one reader
  (`readText`) does it, together with the rule for a number in the place of a file name or a unit. No slot has a documented
  meaning for an empty text.
- **A word is read whole.** An axis is exactly `x`, `y` or `z`, and the refusal quotes what was given (`readAxis`).
- **`particleResponse` warns** once per call when no particle answers, names the request and the materials, and still returns the
  empty list, because callers may rely on it. `-size` stays silent: it answers -1 for each such particle.

**Every sub-command was then read for the same two kinds of slip.** Four more kinds of value reached nothing, and are fixed:

| Command | Before | Now |
|---|---|---|
| `pforce <body> box ..` with no particle in the box | success, 0 | refused: the box is read once, at the command |
| `output .. -every N -dt D` | the last one won | refused: they exclude each other |
| `wall`, `damping local`, `flip`, `massCutoff` with a NaN | accepted (`wall ymin nan` was no wall) | refused |
| `units` after the output stage has opened | accepted, not in the file | warns: they go to the next stage |

**Decided (owner, 2026-12-25): four refusals beyond the list of §2 stay.** They are a `pforce` box without a particle; `output`
with both `-every` and `-dt`; a NaN in `wall`, `damping local`, `flip` or `massCutoff`; and an empty name for `gridvel` or
`traction`.

**Seen and left as they are:** an option given twice (the last one wins, as in the rest of OpenSees); `gridvel` with every component
`free` (it is a probe for `condForce`); `track` or `translate` on a free or zero component (documented in the guide, and
`test_ladruno_mpm_hardening.py` holds it); `twoPhase -Ks` <= 0 (documented: incompressible grains); `stage` values beyond 0, 1, 2 of
DruckerPrager (passed on as given, by an earlier ruling); the `debug` hooks in a driver that does not read them; `analyze 0 <dt>`.

**Two test files.** Gate A3 moved to `tests/test_ladruno_mpm_arguments.py`, and what both files use to
`tests/ladruno_mpm_admission_harness.py`. The 612 tests are the same list before and after the move (434 + 178). With this round's:

| File | Tests | fail on `747f83bae` | pass |
|---|---|---|---|
| `test_ladruno_mpm_admission.py` (A1, A2, A4, R4 to R6) | 434 | 194 | 240 |
| `test_ladruno_mpm_arguments.py` (A3) | 243 | 201 | 42 |

**Gate A6 is scored per file.** `ADMSKIP` cannot fail a test of the argument reader, so each new one lowered its score, and its floor
had been lowered from 0.28 to 0.27 to follow. A floor is not lowered to pass. `mutation_gate.py` now scores `ADMSKIP` on the
admission file and `ARGDROP` on the arguments file (`paths_by_mode`). Measured 2026-12-23, sound build
and mutants from `8bc349c49`:

| Mutant | Scored on | Killed | Score | Floor | `must_kill` |
|---|---|---|---|---|---|
| `ADMSKIP` | admission, 434 tests | 167 | 0.385 | 0.37 | 14 patterns, all dead |
| `ARGDROP` | arguments, 243 tests | 135 | 0.556 | 0.54 | 11 patterns, all dead |

The 7 `solver:direct` cells of A1 survive `ADMSKIP`, because the leftover check refuses them, and `ARGDROP` no longer runs their
file. No mutant kills them any more. The extra-token cases of the arguments file still hold that check.

## Settings that came with the merge (2026-12-24)

Three packages add settings that this brief did not know: the FE-MPM seam (#1325), `mpm opening` (WP-320, #1456) and `mpm tangent`
(WP-318, #1454). Rule P decides them. A fourth, WP-319 (#1455), ends R9. A fifth, WP-1483 (#1484), adds a
preconditioner of the matrix-free solver.

| Setting | explicit, contact, route S | assembled implicit, quasiStatic | matrix-free, both | Why |
|---|---|---|---|---|
| `seam` | refuses | honours | refuses | A tie is a boundary condition. The words are those of #1325; the table adds the run and the drivers that honour it. |
| `tangent reduced` | warns | honours | honours | It chooses Newton's matrix. The converged answer does not depend on it. |
| `opening closed` | honours | honours | honours | HS and SANISAND particles refuse it, in every driver. |
| `solver matrixFree -precond twoLevel` | warns | honours, by the matrix-free solver | honours | It changes how the linear systems are solved, not the answer. |
| `-coarseAfter`, `-coarseIncrements` without it | refuses | refuses | refuses | They belong to a preconditioner that was not asked for, in no driver. |

- **`tangent reduced` also warns where no matrix is left to choose:** under `kinematics small` in every driver, and matrix-free
  with `-jvp fd`. The brief of WP-318 stores the setting there and says nothing. A pack below version 10 restores a hypo run of
  mode A as `reduced`, so a matrix-free `-jvp fd` run gets this warning after such a restore.
- **A free FE DOF is refused in the matrix-free drivers** by a check of its own. The one check for both kinds of mode A became
  narrower with #1325, because the assembled step moves free FE nodes.
- **R4 and R7 use the active-node rule of the driver.** Mode A compares weights with the cut-off (WP-318), the explicit drivers
  masses. With masses in mode A, R7 would refuse a traction on a light body beside a much denser one, although it acts.
- **Arguments.** `mpm seam`, `mpm tangent`, `mpm opening`, `mpm debug seam` and `mpm debug seamCheck` read their texts with
  `readText` and refuse what is left over.

- **R9 is over.** WP-319 replaces the contact normal behind #1330, so the warning about every contact row is gone, and the two
  `contact` cells of the explicit drivers say `honours`. What contact still cannot do is in the guide (piles and corners, #1480;
  friction beside a `fix` face, #1475). The run itself warns only about the second, once per epoch, where it happens.

The matrix has 50 rows: 188 cells `honours`, 110 `refuses`, 52 `warns`. The files have 469 and 270 tests. The mutants of gate A6
were measured again with all of them in: `ADMSKIP` kills 178 of 469 (0.380) and `ARGDROP` 155 of 267 (0.581, without the three Tcl tests); the floors stay.
`ADMSKIP` has little room left over its floor of 0.37: the seven cells of `-coarseAfter` alone are refused at the command, where it cannot reach.
`tests/test_ladruno_mpm_integration.py` holds what concerns more than one package, `tests/test_ladruno_mpm_coarse_integration.py`
the preconditioner beside the others.
