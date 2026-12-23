---
wp: WP-317
title: "Reload points of the IMK hinge laws"
pr: "#PRNUM"
date: 2026-12-23
status: "draft"
section: "table"
---
| **Reload points of the IMK hinge laws (WP-317)**: `Bilin`, `ModIMKPeakOriented` and `Hysteretic` keep a valid reload point after any reversal, so no moment passes the strength through a stale, missing or retreated one (10,944 for a strength of 660 before). Changes the stress path only where the reload point was wrong or missing; no new state, so commit, revert and parallel transfer are untouched. The same repair is in ladrunoFEA. Quirk: "`Bilin`, `ModIMKPeakOriented` and `Hysteretic` can return a moment many times the strength". | bug fix | — (existing tags) | `SRC/material/uniaxial/{Bilin.cpp,Bilin.h,ModIMKPeakOriented.cpp,HystereticMaterial.cpp}` (vanilla), `tests/test_wp317_imk_reload_point.py` | draft | #PRNUM |
