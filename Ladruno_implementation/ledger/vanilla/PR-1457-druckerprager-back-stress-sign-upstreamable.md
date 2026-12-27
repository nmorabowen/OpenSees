---
wp: PR-1457
title: "DruckerPrager: the kinematic back stress moved the wrong way"
date: 2026-12-23
pr: "#1457"
files: ["`SRC/material/nD/UWmaterials/DruckerPrager.cpp`"]
table: "upstreamable"
---
| `SRC/material/nD/UWmaterials/DruckerPrager.cpp` | `// Ladruno:` in `plastic_integrator` — **the kinematic hardening had the wrong sign.** The residual uses `‖η‖ = ‖η_tr‖ − (2G + ⅔H')γ`, H' = (1 − θ)H, which needs `β_{n+1} = β_n + ⅔H'γ n`; the update had a minus (upstream's since the 2011 import), so the returned point was off the yield surface by 4/3 H'γ. In monotone shear θ = 0 softened, θ = 0.5 was perfectly plastic and 0.5 < θ < 1 hardened too little. One sign, one line: the residual, its Jacobian, the consistent tangent, the tension corner, commit and `sendSelf`/`recvSelf` already agree with the plus. **Results change only for H ≠ 0 with θ < 1**; at θ = 1 or H = 0, H' is zero and β stays +0, so every number is bit-identical. No deck in the repository has H ≠ 0 with θ < 1. The copy in `SRC/material/nD/DruckerPragerThermal.cpp` has the same minus and is not changed here. Upstreamable. Gate: `tests/test_drucker_prager_kinematic.py` (exact line with a reversal, and ‖s − β‖ = radius; its θ = 0 and 0.5 cases fail on 1cd5d1276). | #1457 |
