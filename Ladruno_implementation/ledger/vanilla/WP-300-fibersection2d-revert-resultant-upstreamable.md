---
wp: WP-300
title: "WP-300 -- upstreamable-table row(s): FiberSection2d and FiberSection2dThermal reverts sum the fibres"
date: 2026-12-12
files: ["`SRC/material/section/FiberSection2d.cpp`", "`SRC/material/section/FiberSection2dThermal.cpp`"]
table: "upstreamable"
pr: "#1293"
---
| `SRC/material/section/FiberSection2d.cpp` | `// Ladruno WP-300` (#1291): **after `revertToLastCommit()` or `revertToStart()` the stress resultant held the last fibre's force only.** Both reverts rebuild `s` and `ks` from the reverted fibres, but the loop assigned `sData[0] = fs0; sData[1] = fs0 * -y;` where `setTrialSectionDeformation` sums (`+=`); `ks` was already summed. Both now sum, so `getStressResultant()` read straight after a revert is the committed (or start) resultant. Latent in the tree: `Domain::revertToLastCommit()` ends in `update()`, and `ForceBeamColumn2d/3d` and `LadrunoForceBeamColumn2d/3d` call `setTrialSectionDeformation()` right after the section revert, so every caller re-summed before reading; no result changes on any path through them. Upstreamable. Gate: `tests/test_wp300_fibersection2d_revert_cpp.py` (g++ on the real class, a hand-summed oracle, one mutant per revert that restores `=`). | [#1293](https://github.com/nmorabowen/OpenSees/pull/1293) |
| `SRC/material/section/FiberSection2dThermal.cpp` | `// Ladruno WP-300` (#1291): the same `=` → `+=` in both reverts (its fibre loop is a copy of FiberSection2d's). Same gate. The 3d sections' different revert defects are #1292, not fixed here. | [#1293](https://github.com/nmorabowen/OpenSees/pull/1293) |
