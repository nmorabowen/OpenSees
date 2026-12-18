---
wp: WP-1352
title: "Bilin's positive cap-behind-yield branch reports the envelope slope on the elastic line, and can zero the member"
pr: "#1364"
date: 2026-12-18
status: "fixed-by WP-1352"
---
### `Bilin` kills a member on a coarse reload through zero force, and reports 1e-4·Ke on an elastic reload in the residual state (positive side only)

- **Bites:** any `Bilin` law whose positive capping point sits behind its yield
  displacement (`cpPos <= dyPos`), on a step whose strain increases. That happens
  two ways: cap deterioration outruns strength deterioration (`LamdaC < LamdaS`,
  or `LamdaS = 0`), or the strength reaches its residual, where Bilin sets
  `fCapRefPos = fyPos` and `alphaPos = 1e-4` and so puts `cpPos` below `dyPos`
  for any calibration, `LamdaS = LamdaC = LamdaK` included. A symmetric law
  driven by `h` and by `-h` then diverges, so the defect is direction-dependent:
  - **False death:** with cap deterioration only (`LamdaS = 0`, `LamdaC = 0.15`,
    θy = 0.005), 0 > 0.02 > −0.02 > 0.01 > 0.004 > 0.012 in steps of 0.002 kills
    the positive side at step 48: the elastic reload from −0.3545 should give
    +0.0455, and Bilin sets the moment to zero for good, while the mirror ends at
    0.823 My. The #1352 survey (96 symmetric laws) found 130 such events in coarse
    random walks and 1 in 4,608 smooth histories, all with `LamdaC < LamdaS`.
  - **Wrong tangent:** in every calibration style, the positive side follows the
    elastic line while `getTangent()` reports the hardening slope α·Ke, the
    negative cap slope, or, in the residual state, 1e-4·Ke (10⁴ times too soft).
- **Where:** `Bilin::setTrialStrain`, `deltaD >= 0` block, branch `cpPos <= dyPos`,
  the two `min(f1, f2)` cases after `interPoint(xDevPos2, ...)`. When `f == f1` the
  branch kept `ek` at the envelope slope. The mirror (`deltaD < 0`,
  `cpNeg >= dyNeg`) and the other positive branch (`cpPos > dyPos`) both reset
  `if (fabs(f-f1)<1.0e-10) ek=ekunload;`. In the `d > xDevPos` case the stale slope
  then made `ek != ekunload`, so `envHitsZero` ran and, when the elastic reload
  crossed zero force, set `f = 0`, `iNoFpos = 1`, `flagControlResponse = 1`. The
  stale slope also fed the `interup` reset at the end of `setTrialStrain`, which
  cleared `interup` one step early; that produced no stress difference the survey
  could see. Upstream `OpenSees/OpenSees` has the same code.
- **Upstream has moved on:** fmk deprecated `Bilin` in 653974a9c (2024-01-23), with
  the message "DO NOT USE THE "Bilin" MATERIAL, IT HAS BEEN REPLACED. Use "IMKBilin"
  or "HystereticSM" INSTEAD." `IMKBilin`, run through the same laws (its own
  parameters, the same Λ·Fy energy normalization) and the same histories, shows no
  mirror divergence at all, while its strength deteriorates through the cap to the
  residual and to zero (#1352 comment, 2026-12-18). Prefer `IMKBilin` for new models;
  the fork keeps `Bilin` because the apeSees S4 hinges and `LadrunoIMKBeam` use it.
- **Workaround/status:** **fixed** by WP-1352: the two resets, copied from the mirror,
  each marked `// Ladruno WP-1352`. This changes the stress path on the positive side
  only. Gate: `tests/test_bilin_cap_behind_yield_reset.py` (the kill, the residual-state
  tangent, and a mirror sweep over 12 symmetric laws × 2 nFactors × 32 coarse
  histories). The sweep keeps `LamdaK = 0`, because `LamdaK != 0` drifts from its
  mirror for another reason (#1362), and does not compare tangents on a step whose
  moment changes sign, where the deterioration block overwrites the tangent (#1349,
  fixed by #1351).
  Two other mirror asymmetries survive the fix, identical before and after it, and are
  filed as #1363: a step landing exactly on ε = 0.0, and a step leaving a flat (1e-7)
  state. On the #1352 survey's coarse grid with `LamdaK = 0` the fix takes the divergent
  runs from 159 to those 16.
