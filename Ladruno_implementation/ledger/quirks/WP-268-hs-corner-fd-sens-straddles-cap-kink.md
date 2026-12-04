---
wp: WP-268
title: "LadrunoHS corner-regime central-difference sens straddles the cap-hardening kink just past the failure -> failure+cap switch (C_alg 7-29 % off)"
pr: "#1190"
date: 2026-11-29
status: "open"
---
### LadrunoHS: a wrong consistent tangent right after a Gauss point enters the failure+cap corner

- **Bites:** `LadrunoHS` / `LadrunoHSSmall` with the default corner sens (`-cornerSens fd`).
  - Regimes 4/5 (shear+cap, failure+cap) build sens = d(p, q)/d(p_tr, q_tr, x, Ge) by a central
    difference of `eval_regime4_residuals` (`finalize_r4_sens`, h_p = 1e-8 |p|, so the volumetric
    cap strain moves by about 1e-11).
  - The residual contains `max(0, deps_v^pc)` in the cap hardening. Just past the
    failure -> failure+cap switch, deps_v^pc is smaller than the FD step, so the difference
    averages the two one-sided derivatives.
- **Measured** (`BAND` lines, `tests/ladruno_hs_dual_check.cpp`, along a strain ray past the
  switch). The reference is a second-order ONE-SIDED FD of the stress, taken along four
  directions that stay in failure+cap:

  | dt/t past the switch | deps_v^pc | shipped FD sens | `-cornerSens dual` |
  |---|---|---|---|
  | 1e-12 … 1e-11 | -1.9e-15 … -1.2e-15 (round-off) | 0.29 | <= 1.1e-7 |
  | 1e-10 … 1e-7 | 2.5e-15 … 2.8e-12 | 0.27-0.29 | <= 4.7e-8 |
  | 1e-6 | 2.8e-11 | 0.067 | 4.6e-8 |
  | >= 1e-5 | >= 2.8e-10 | <= 1e-8 | <= 5e-9 |

  Away from the kink the FD sens is good to 2e-9 to 3e-8.
- **Fix available (WP-268, behind an option per rule 7):** `-cornerSens dual` builds the corner
  sens by one `Dual<6>` pass on the converged residual (`regime4_sens_dual`). That pass takes the
  ACTIVE cap branch (`eval_regime4_residuals(..., cap_active = true)`): the corner regimes are
  the cap-active branch, and `finalize_r4_sens` accepts a converged deps_v^pc >= -1e-10.
  - It matches a `Dual<8>` chain to <= 9e-15 in every regime.
  - It leaves the stress bit-identical.
  - It is faster: return map at the shear+cap state 5.2 -> 4.5 us; the sens alone
    0.98 -> 0.40 us (g++ -O2).
  - Flipping the default is the owner's call, after a BVP run.
- **Correction (WP-268 review m1):** the first draft compared the FD sens against the dual
  option and blamed the FD everywhere ("0.06-1.0"), and claimed the dual option was right in the
  whole band. Both were wrong at a round-off NEGATIVE deps_v^pc. There `max(0, .)` sent the dual
  pass down the inactive branch: 0.99-1.00 off a one-sided FD. Fixed by forcing the active branch.
  An FD-vs-dual comparison is no reference at a kink; use a one-sided FD from the side the
  regime lives on.
- **Generalises to:** every FD tangent across a `max(0, .)` / `fmax` inside the residual, and
  every dual one too. An FD that is excellent on average can be wrong on a thin band next to a
  kink. A dual takes whichever branch the VALUE picks, so at round-off it can pick the wrong one.
