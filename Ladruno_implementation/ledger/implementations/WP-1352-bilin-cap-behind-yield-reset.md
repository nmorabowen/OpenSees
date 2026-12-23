---
wp: WP-1352
title: "Bilin's positive cap-behind-yield branch resets ek on the elastic line"
pr: "#1364"
date: 2026-12-18
status: "draft"
section: "table"
---
| **Bilin cap-behind-yield `ek` reset (WP-1352)**: in `Bilin::setTrialStrain`'s `deltaD >= 0` block, branch `cpPos <= dyPos`, the two `min(f1, f2)` cases now reset `ek = ekunload` when the stress takes the elastic line, as the mirror and the `cpPos > dyPos` branch already did (vanilla row in `vanilla/WP-1352-bilin-cap-behind-yield-reset.md`). Before, the positive side reported the envelope slope on the elastic line (1e-4·Ke in the residual state) and, in the `d > xDevPos` case, `envHitsZero` could zero the member for good on a coarse reload through zero force. Changes the stress path, positive side only. The apeSees S4 hinge laws (101, 111, 112) never enter the branch on the WP-1349 coarse-step paths, so their stresses are bit-identical. Gates: the 49-step #1352 reproducer (step 48 was 0, now +0.0455, the mirror's), an equal-λ law's elastic reload in its residual state (reported 1e-4·Ke, now Ke), and a mirror sweep over 12 symmetric `LamdaK = 0` laws × 2 nFactors × 32 coarse histories. Quirk: "`Bilin` kills a member on a coarse reload through zero force". Left open: #1362 (`LamdaK` mirror drift), #1363 (mirror divergences at ε = 0.0 and from flat states, pre-existing). | bug fix | — (existing `Bilin` tag) | `SRC/material/uniaxial/Bilin.cpp` (vanilla), `tests/test_bilin_cap_behind_yield_reset.py` | draft | #1364 |
