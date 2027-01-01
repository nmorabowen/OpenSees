---
wp: WP-237f
title: "The solve steps of the limit-analysis engine: from the exported program to the result"
pr: "#1772"
date: 2027-01-01
status: "draft"
section: "table"
---
| **WP-237f — the solve steps, for part 2 of the engine.** A page in words and equations that says how to go from the conic program of `limitAnalysis` to a result of the contract, for the Lower, the control Upper and the jump Upper, so that the engine's author need not read the Python reference (independence rule, #1118). Each step says when it applies, whether it is required, and what it prevents. Two reviewers who had not seen the reference programmed one bound each from an earlier version of the text, and the checker judged their fields. Both target pieces (4,463 and 4,823 tetrahedra, 20 degrees) certify at the first attempt with Clarabel's built-in solver and checker 0.3.3: 88.0377 to 105.1473 and 88.6627 to 105.1774. Not yet run above that size with the built-in solver; the fallback steps are known from small meshes only. No code. Page: [[237f_solve_steps]]. | docs | — | `Ladruno_implementation/237f_solve_steps.md` | draft | WP-237f [#1772](https://github.com/nmorabowen/OpenSees/pull/1772) |
