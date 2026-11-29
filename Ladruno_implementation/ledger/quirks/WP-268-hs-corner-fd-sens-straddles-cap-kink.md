---
wp: WP-268
title: "LadrunoHS corner-regime central-difference sens straddles the cap-hardening kink just past the failure -> failure+cap switch (C_alg 23-100 % off)"
pr: "#1190"
date: 2026-11-29
status: "open"
---
### LadrunoHS: a wrong consistent tangent right after a Gauss point enters the failure+cap corner

- **Bites:** `LadrunoHS` / `LadrunoHSSmall` with the default corner sens (`-cornerSens fd`).
  Regimes 4/5 (shear+cap, failure+cap) build sens = d(p, q)/d(p_tr, q_tr, x, Ge) by a central
  difference of `eval_regime4_residuals` (`finalize_r4_sens`, h_p = 1e-8 |p|, so the volumetric
  cap strain moves by about 1e-11). The residual contains `max(0, deps_v^pc)` in the cap
  hardening. Just past the failure -> failure+cap switch, deps_v^pc is smaller than the FD
  step, so the difference averages the two one-sided derivatives.
- **Measured** (`BAND` lines, `tests/ladruno_hs_dual_check.cpp`, along a strain ray past the
  switch; shipped C_alg vs `-cornerSens dual`):

  | dt/t past the switch | deps_v^pc | C_alg error |
  |---|---|---|
  | 1e-10 | 2.5e-15 | 0.28 |
  | 1e-8 | 2.9e-13 | 0.27 |
  | 1e-7 | 2.8e-12 | 0.23 |
  | 1e-6 | 2.8e-11 | 0.064 |
  | 1e-5 | 2.8e-10 | 1.5e-8 |
  | >= 1e-4 | >= 2.8e-9 | <= 1.7e-8 |

  Away from the kink the FD sens is good to 2e-9 to 3e-8.
- **Fix available (WP-268, behind an option per rule 7):** `-cornerSens dual` builds the corner
  sens by one `Dual<6>` pass on the converged residual (`regime4_sens_dual`). It matches a
  `Dual<8>` chain to <= 9e-15 in every regime, band included, leaves the stress bit-identical,
  and is faster (return map at the shear+cap state 5.2 -> 4.5 us; the sens alone 0.98 -> 0.40
  us; g++ -O2). Flipping the default is the owner's call, after a BVP run.
- **Generalises to:** every FD tangent across a `max(0, .)` / `fmax` inside the residual. An
  FD that is excellent on average can still be wrong on a thin band next to a kink, and the
  band is where Gauss points sit right after they switch regime.
