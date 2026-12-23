---
wp: WP-1349
title: "Bilin reports the branch slope on the zero-crossing step"
pr: "#1351"
date: 2026-12-17
files: ["`SRC/material/uniaxial/Bilin.cpp`"]
---
| `SRC/material/uniaxial/Bilin.cpp` | `// Ladruno WP-1349` (#1349): `getTangent()` returns `ekStep`, the slope of the branch that set the stress. On a step whose force crosses zero after a yield, the deterioration block passes `ek` to `envelPosCap2`/`envelNegCap2` as their tangent output at `dLim`, so upstream reported that envelope slope (the hardening slope, say) while the stress followed the unloading line (slope `ekunload`, about Ke). `ek` keeps the upstream value for `ekP`, `interup` and `LP`/`LN`, so the stress path is bit-identical. The IMPL-EX extrapolation slope `Tangent_imp_` (fork, WP-200) takes `ekStep` too. | #1351 |
