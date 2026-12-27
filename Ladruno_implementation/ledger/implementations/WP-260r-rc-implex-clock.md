---
wp: WP-260r
title: "WP-260r2 — -implexClock step for LadrunoRCConcrete and LadrunoRCFiniteStrain (opt-in)"
date: 2026-12-24
status: "shipped"
pr: "#1493"
section: "table"
banner: "LadrunoRCConcrete/FiniteStrain — -implexClock step, fixed IMPL-EX ratio (WP-260r2)"
---
| **WP-260r2 — a fixed IMPL-EX ratio for the RC materials, opt-in** — the option of WP-260r in `LadrunoRCConcrete` (all views) and `LadrunoRCFiniteStrain`: `-implexClock step` sets the extrapolation factor to `-implexAlpha`, and to 0 where no time passes (`ladrunoAtCommittedState()`), instead of the ratio of time increments, which under `DisplacementControl` is an unknown. The frozen law stays nonlinear (stress split, crack shear), so it pays with `-dualTangent` and plain Newton: 36-shell wall, 12 steps, 114 -> 45 iterations with beta, tension stiffening and cyclic interlock; without the add-ons the no-flag run stops at step 7 and `step` finishes in 39. With the default tangent it saves 2 to 21 % where both runs finish. Iterations only, no timing. Without the flag results are bit-identical. The flag travels in the old implex slot of `sendSelf` (value 3), sizes and `RC_SCHEMA_VERSION` unchanged: a build without this change that restores such a database takes the default ratio, without a message. | option of two fork materials | none (no new class) | `SRC/material/nD/LadrunoRCConcrete.cpp`, `SRC/material/nD/LadrunoRCFiniteStrain.cpp`, `SRC/material/nD/LadrunoRCKernel.h`, `SRC/material/LadrunoOptSpec.h`, `tests/test_wp260r2_rc_implex_clock.py`, `tests/_testbed/rc_implex_decks.py`, `Ladruno_implementation/LadrunoRCConcrete_guide.md` §7.1 | shipped (opt-in) | [#1493](https://github.com/nmorabowen/OpenSees/pull/1493) |
