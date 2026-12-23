---
title: "WP-1435 — MPM: every setting is honoured or refused"
program: "#1075 (MPM)"
status: "brief and gates registered 2026-12-23, before any code"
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
