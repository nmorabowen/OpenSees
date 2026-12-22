---
wp: WP-1349
title: "Bilin zero-crossing tangent -- upstreamable-table row"
pr: "#1351"
date: 2026-12-17
files: ["`SRC/material/uniaxial/Bilin.cpp`"]
table: "upstreamable"
---
| `SRC/material/uniaxial/Bilin.cpp` | Upstream `getTangent()` is wrong on every step whose force crosses zero after a yield: the deterioration block reuses `ek` as the tangent output of `envelPosCap2`/`envelNegCap2` at `dLim`, so the reported tangent is that envelope slope (as·Ke on the lane-E law) while the stress follows the unloading line (about Ke). A hinge Newton in series with an elastic beam then steps 9 to 15 times too far. Fix: keep the branch slope in `ekStep` and report it; `ek` and the stress path are unchanged (the upstream file has no IMPL-EX, so only the `Tangent` line applies). | #1351 |
