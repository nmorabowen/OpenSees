---
wp: WP-223
title: "PDelta geomTransf is not linear about a preloaded state: the increment carries dP x dDelta"
date: 2026-11-02
pr: "#1060"
status: "fixed-by WP-1621 in responseSpectrumPerMode"
---
### `geomTransf PDelta` is not exactly linear about its committed state: an imposed increment carries a dP·dΔ term

- **Bites:** anything that assumes an elastic P-Δ frame responds linearly to a
  trial displacement imposed about a preloaded committed state (scaling one
  RSA evaluation to another amplitude, `responseSpectrumPerMode -linear`,
  finite-difference tangents). The response to u and to 2u differ by more than
  round-off, and the gap grows with the amplitude.
- **Why:** `PDeltaCrdTransf{2d,3d}::getGlobalResistingForce` forms the P-Δ
  shear from the CURRENT basic axial force `pb(0)` (committed P plus the
  trial increment) times the trial chord drift. The increment over the
  committed state is P₀·dΔ + dP·Δ₀ + dP·dΔ: linear in the first two, second
  order in the last. The tangent has P₀·dΔ only (corrected by #1621: it also
  drops dP·Δ₀, so over a committed lean `eigen` uses an incomplete tangent).
  `ASDShellQ4 -pDelta` is different: after `loadConst` it freezes the membrane
  forces (WP-209) and is exactly linear.
- **Fix/status:** right for a static step, which has one sign and one size.
  Wrong for a mode's force (#1621, below). Learned 2026-11-02 (WP-223).

#### Follow-up (WP-1621): in a mode's force the dP·dΔ part is an error

- **Bites:** a mode has no sign and no amplitude, and CQC takes signed forces, so
  no combination can hold a part that keeps its sign when the mode turns. On a
  symmetric portal (600 kN per column, 1.2 % drift) the two columns read 592.43
  and 584.77 kN for a mode that gives 588.60 to each. With the transformation only
  the shears are touched; `ElasticTimoshenkoBeam -geomNonlinear` has the same term
  of its own (593.16) and it reaches the moments too.
- **Fix:** take the odd part, (F(c + u) − F(c − u)) / 2. It removes every even
  term exactly and keeps P₀·dΔ + dP·Δ₀. `responseSpectrumPerMode` returns it by
  default (ADR 214 D11); `-oneSided` is the old quantity.
- **Still there:** the forces read or recorded after
  `responseSpectrumAnalysis -mode k -increment`. Same portal, same 592.43 and
  584.77 (0.65 %); 3.7 % of the largest column force on a 4-storey frame at
  4.6 % storey drift. Run each mode with `-scale 1` and `-scale -1` and take half
  the difference.
- **Not removed:** cubic terms. Corotational columns keep 0.7 % at 1.2 % drift.
  A call with `-scale 1e-3`, times 1e3, has none to speak of. Learned 2026-12-27.
- **A trap of the odd part:** a member with another stiffness each way from the
  committed state (held past yield, a no-tension spring at zero force) gives the
  mean of the two, (k_t + k_e)/2, at every amplitude. A test that only scales the
  odd part passes it. The even part tells them apart: at half the amplitude the
  P-Δ term falls to 1/4, a kink to 1/2. `-linear` checks both; the default does
  not warn. Learned 2026-12-28.
