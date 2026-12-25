---
wp: WP-260r
title: "On a uniform prescribed ramp a point test cannot tell one IMPL-EX clock from another: every rule gives ratio 1"
date: 2026-12-21
---
### A strain-driven point test of an IMPL-EX clock passes with any clock

- **Bites:** a one-element test of `-implex` on `ASDConcrete3D` / `ASDConcrete1D` with prescribed displacement and
  equal steps. `implexError` reads about 0 through cracking, and the stress equals the implicit one, whatever rule
  forms the extrapolation ratio. The test looks like a proof of the rule and does not check it.
- **Why:** with equal steps the live `ops_Dt` ratio, a latched one and a fixed one are all 1. And 1 is exact there:
  the equivalent strain of the concretes contains the elastic part, so it grows linearly on a uniform ramp. The
  commit also re-runs the implicit evaluation, so the reported stress is the implicit stress. A ratio other than 1
  does show in `implexError` (0.054 for 0.25).
- **Fix:** change the step size in the path (cut to 1/10, then restore) and read `implexError` there. To see the
  extrapolated stress in equilibrium, leave a free DOF in series and either change the step size or use
  `DisplacementControl`. Measured at the cut: 0.0206 with ratio 1, 3e-16 with the ratio of the step sizes.
- **Gate:** `tests/test_wp260r_asd_implex_clock.py` (`CUT`, `sp_series`, `dc_series`).
