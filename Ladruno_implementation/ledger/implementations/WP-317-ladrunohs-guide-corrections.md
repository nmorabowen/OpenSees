---
wp: WP-317
title: "LadrunoHS guides corrected after the 2026-12-23 review"
pr: "#1434"
date: 2026-12-23
status: "draft"
section: "table"
---
| **LadrunoHS guide corrections (WP-317)**: the full review of 2026-12-23 ran the documented recipes literally; twelve statements were wrong or missing, and several gave a wrong answer with rc 0. Corrected with measured numbers: the `Msf` loop (force test, step halving, elements that pass on a refusal), undrained element choice (B-bar; `ssp` overestimates collapse, `std` locks), `LadrunoUP` undrained is transient with `-stab auto`, `loadConst` before the stage flip, the excavation ramp (no double body force; remove the ramp and the lift's gravity pattern), the scope of `-substep`, `-implex` gives no failure signal, the HSsmall rows against PLAXIS 2026.1, and `eas` is built, not reserved. Docs and tests only, no source change. Quirks `WP-317-load-pattern-on-a-removed-node-segfaults`, `WP-317-displacement-test-accepts-a-parameter-update-step`, follow-up in `WP-282-hs-strength-reduction-msf`. | documentation | — | `Ladruno_implementation/210_ladruno_hs_plan.md`, `Ladruno_implementation/LadrunoPlaneElements_guide.md`, `Ladruno_implementation/LadrunoStaged_guide.md`, `Ladruno_implementation/LadrunoUP_guide.md`, `tests/test_wp317_hs_documented_recipes.py` | draft | [#1434](https://github.com/nmorabowen/OpenSees/pull/1434) |
