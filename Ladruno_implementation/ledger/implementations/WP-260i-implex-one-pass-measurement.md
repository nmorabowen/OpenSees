---
wp: WP-260i
title: "WP-260i — one pass per step under IMPL-EX: the measurement before any code"
date: 2026-12-28
status: "measured; stopped by the owner"
pr: "#1610"
section: "table"
---
| **WP-260i — one pass per step under IMPL-EX, measurement only** — stopped by the owner on 2026-12-27; no code under `SRC/`. One pass per step under load already exists (`algorithm Linear`), and new code could save at most one element update there: about 1.08x for a whole run (estimate), below the rule of 1.10x. A looser convergence test gives 1.27x per step and 1.17x for the whole run on a ramp of the wall building (`betaKc`, `-nativePlaneStress`, 96 steps of 1/400, 16 threads), with the same displacements to 8e-9. That is not the push of production (`betaK0`), where the test is not measured yet. Note: `260i_implex_one_pass_measurement.md` | measurement | — | `Ladruno_implementation/260i_implex_one_pass_measurement.md` | measured; stopped by the owner | #1610 |
