---
wp: WP-299
title: "LadrunoForceBeamColumn element tol is an absolute energy: the default 1e-12 stalls in N-mm"
pr: "#1290"
date: 2026-12-12
---
### LadrunoForceBeamColumn "failed to get compatible element forces & deformations" in N-mm models on the yield plateau, dW ~ 1 with tol 1e-12

- **Bites:** an RC pushover in N, mm, tonne (apeGmsh, `LadrunoForceBeamColumn` + `HingeRadau` fibre sections, ASDConcrete1D/ASDSteel1D) stalls on the yield plateau with every failure inside these elements. The same model in kN-m runs. Raising the tolerance by hand (`-iter 50 1e-3`) gets past it, at a value that would be absurd in kN-m.
- **Why:** the nested state determination (shared with upstream `ForceBeamColumn`) accepts on `|dW| < tol`, `dW = dv·kv·dv`, an ENERGY. 1e-12 kN·m is 1e-6 N·mm: the same physics is a million times stricter in N-mm, below the round-off of `q·v` (~1e-16 × 1e5…1e9 N·mm). No unit-free default exists for an absolute energy.
- **Fix/status (WP-299):** `-relTol $relTol <$absFloor>` tests `|dW| <= relTol · W_ref`, `W_ref = Σ|q_k|(|v_k| + |v_s,k|)`; `dW/W_ref ≈ (dv/v)²`, so `-relTol 1e-12` asks for `dv/v ≈ 1e-6` in any units. Opt-in; the default stays the legacy absolute test, bit-identical. Do not normalize by `dW0`: a section whose tangent vanishes or turns negative makes `dW0` 1e28-1e46 and the ratio would accept garbage (the WP-200 compatibility check would then be the only guard). Failures now print the likely cause (section softening at IP k, flat section, stall), thinned per element; read it with `eleResponse <tag> convDiag`. Regression: `tests/test_ladruno_force_beam_column_reltol.py`.
