---
wp: WP-260r
title: "implexError and the committed stress of the ASD materials cannot show a wrong IMPL-EX ratio on a uniform prescribed ramp"
date: 2026-12-21
---
### A strain-driven point test of an IMPL-EX ratio passes with any clock

- **Bites:** a one-element test of `-implex` on `ASDConcrete3D` / `ASDConcrete1D` with prescribed displacement and
  equal steps. `implexError` reads about 0 through cracking, and the stress equals the implicit one, whatever the
  extrapolation ratio rule does. The test looks like a proof and checks nothing.
- **Why:** the commit re-runs the implicit evaluation, so the reported stress is the implicit stress. And the
  equivalent strain of the concretes contains the elastic part, so it grows linearly on a uniform ramp and the
  linear extrapolation is exact.
- **Fix:** put a step-size change in the path (cut to 1/10, then restore) and read `implexError` there, or
  leave a free DOF in series so that equilibrium sees the extrapolated stress.
  Measured with a cut: `step` 0.0206, `pseudo` 4e-16.
- **Gate:** `tests/test_wp260r_asd_implex_clock.py` (`sp_series`, `dc_series`, `CUT`).
