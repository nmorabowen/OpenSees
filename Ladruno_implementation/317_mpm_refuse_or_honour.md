---
title: "WP-317 — MPM: every setting is honoured or refused"
program: "#1075 (MPM)"
status: "brief and gates registered 2026-12-23, before any code"
---

# WP-317 — every `mpm` setting is honoured or refused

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
