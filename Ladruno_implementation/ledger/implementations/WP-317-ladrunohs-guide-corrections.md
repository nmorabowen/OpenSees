---
wp: WP-317
title: "LadrunoHS guides corrected after the 2026-12-23 review"
pr: "#1434"
date: 2026-12-23
status: "draft"
section: "table"
---
| **LadrunoHS guide corrections (WP-317)**: the full review of 2026-12-23 ran the documented recipes literally; twelve statements were wrong or missing, and several gave a wrong answer with rc 0. Corrected with measured numbers: strength reduction (a transient march at each `Msf` replaces the static loop, whose factor fell with the mesh; checked on 8 slopes, a footing and vertical cuts), undrained element choice (B-bar; `ssp` overestimates collapse, `std` locks), `LadrunoUP` undrained is transient with `-stab auto`, `loadConst` before the stage flip, the excavation ramp (no double body force; remove the ramp and the lift's gravity pattern), the scope of `-substep`, `-implex` gives no failure signal, the HSsmall rows against PLAXIS 2026.1 (`-contractancy liDafalias` is 0.6 of the PLAXIS angle or less), and `eas` is built, not reserved. Docs and tests only, no source change. Quirks `WP-317-load-pattern-on-a-removed-node-segfaults`, `WP-317-displacement-test-accepts-a-parameter-update-step`, follow-ups in `WP-282-hs-strength-reduction-msf` and `WP-210-mean-stress-tension-cutoff-above-the-apex-jumps-q`. | documentation | — | `Ladruno_implementation/210_ladruno_hs_plan.md`, `Ladruno_implementation/LadrunoPlaneElements_guide.md`, `Ladruno_implementation/LadrunoStaged_guide.md`, `Ladruno_implementation/LadrunoUP_guide.md`, `tests/test_wp317_hs_documented_recipes.py` | draft | [#1434](https://github.com/nmorabowen/OpenSees/pull/1434) |
