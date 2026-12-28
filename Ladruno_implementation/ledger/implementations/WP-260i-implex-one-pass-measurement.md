---
wp: WP-260i
title: "WP-260i — one pass per step under IMPL-EX: the measurement before any code"
date: 2026-12-28
status: "measured; stopped by the owner"
pr: "#1610"
section: "table"
---
| **WP-260i — one pass per step under IMPL-EX, measurement only** — stopped by the owner on 2026-12-27; no code under `SRC/`. One pass per step under load already exists (`algorithm Linear`), and its error (4e-3 to 6.6e-2 on the wall building) comes from hinges that change branch inside a step. A looser convergence test gives 1.27x per step and 1.17x for the whole run on the production push, with the same displacements to 8e-9. Note: `260i_implex_one_pass_measurement.md` | measurement | — | `Ladruno_implementation/260i_implex_one_pass_measurement.md` | measured; stopped by the owner | #1610 |
