---
wp: WP-260r
title: "WP-260r — -implexClock step|pseudo for ASDConcrete3D, ASDConcrete1D and ASDSteel1D (opt-in)"
date: 2026-12-21
status: "shipped"
pr: "#1413"
section: "table"
banner: "ASDConcrete3D/1D, ASDSteel1D — -implexClock step|pseudo, fixed IMPL-EX ratio (WP-260r)"
---
| **WP-260r — a fixed IMPL-EX ratio for the ASD materials, opt-in** — `-implexClock step` (ratio 1) or `pseudo` (`ops_Dt` latched at the first trial, over the material's own `dtime_n_commit`), through the new `LadrunoImplexClockOption` in `LadrunoImplexClock.h`. Under `DisplacementControl` the default ratio follows the load factor and changes at every iterate. d6a wall, 17 steps: 147 -> 34 iterations and about half the wall time at 400 shells, 164 -> 50 and about half at 3,360 shells on 8 threads; base shear moves by up to 2.8 % at 0.25 mm steps, less than the step-size error. Without the flag results are bit-identical. No cap on the ratio. The mode travels in the old implex slot of `sendSelf`, sizes unchanged. New response `implexClock` = [mode, ratio]. Viscosity and `-implexControl` keep reading `ops_Dt`. | IMPL-EX option of three upstream materials | none (no new class) | `SRC/material/uniaxial/LadrunoImplexClock.h`, `SRC/material/nD/ASDConcrete3DMaterial.{h,cpp}`, `SRC/material/uniaxial/ASDConcrete1DMaterial.{h,cpp}`, `SRC/material/uniaxial/ASDSteel1DMaterial.{h,cpp}`, `tests/test_wp260r_asd_implex_clock.py`, `tests/_testbed/asd_implex_decks.py`, `Ladruno_implementation/260r_asd_implex_clock.md` | shipped (opt-in) | [#1413](https://github.com/nmorabowen/OpenSees/pull/1413) |
