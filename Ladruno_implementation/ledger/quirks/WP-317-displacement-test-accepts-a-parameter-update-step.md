---
wp: WP-317
title: "A displacement test accepts the step after a parameter update without equilibrium (LadrunoHS Msf)"
pr: "#1434"
date: 2026-12-23
status: "open (documented; behaviour pinned by a test)"
---
### `NormDispIncr` accepts the step after a parameter update without equilibrium
- **Bites:** a phi-c reduction with `Msf` under `test NormDispIncr` (or `EnergyIncr`). `analyze` returns 0, nothing has moved, and the stress is out of balance with the load. A single jump to a factor far past failure can return 0.
- **Why:** the update changes the strength and not the load. The first residual of the step is still the old equilibrium, so the first correction is about 0 and the displacement test passes before the reduced stress has entered a residual. `NormUnbalance` is formed after the update and sees it.
- **`constraints Transformation` can hide it:** its handler re-evaluates the elements it touches inside `applyLoad`, so the first residual is already the new one there. A clean run under Transformation does not clear a recipe.
- **Do this:** `test NormUnbalance` with a tolerance in force units. Where a displacement test is needed (u-p elements with penalty or mixed units), run `analyze 1` twice at each factor and read the second return code.
- **Measured (WP-317):** slope of Griffiths & Lane (1999), example 1, `constraints Plain`, `NormDispIncr 1e-6`: every second increment accepted in one iteration with no movement, up to 10 of 4400 kN/m out of balance; one jump to F = 2 returns 0, the second `analyze` returns -3. Pinned on one brick by `tests/test_wp317_hs_documented_recipes.py`.
