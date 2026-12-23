---
wp: WP-1352
title: "Bilin resets ek to ekunload on the elastic line in the positive cap-behind-yield branch"
pr: "#1364"
date: 2026-12-18
files: ["`SRC/material/uniaxial/Bilin.cpp`"]
---
| `SRC/material/uniaxial/Bilin.cpp` | `// Ladruno WP-1352` (#1352): in `setTrialStrain`, `deltaD >= 0` block, branch `cpPos <= dyPos`, the two `min(f1, f2)` cases after `interPoint(xDevPos2, ...)` now reset `ek = ekunload` when the stress takes the elastic line (`fabs(f-f1) < 1.0e-10`), copied from the mirror (`deltaD < 0`, `cpNeg >= dyNeg`) and from the `cpPos > dyPos` branch. Upstream kept the envelope slope there, so `getTangent()` reported `Ke*alphaPos` or `capSlope*Ke` (1e-4·Ke in the residual state) on the elastic line, and in the `d > xDevPos` case `envHitsZero` ran and could zero the member for good on a reload through zero force. Changes the stress path, positive side only: the mirror side already behaved this way. Upstream `OpenSees/OpenSees` has the same code. | #1364 |
