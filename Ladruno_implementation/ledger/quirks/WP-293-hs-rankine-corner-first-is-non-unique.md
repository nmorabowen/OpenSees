---
wp: WP-293
title: "A principal-stress (Rankine) tension corner tried before the cone/cap return finds spurious corner solutions on shear and compression paths: the non-associated multi-surface return is not unique, and corner first jumps the stress by 26-45 kPa within one 2e-6 strain increment"
date: 2026-12-11
status: "avoided in WP-293 G05 (cone first, the Rankine corner only when the kept return violates the plane)"
pr: "#1280"
---
### Rankine corner first is not unique: try the cone/cap return first
- **Bites:** a return map that adds a Rankine plane $\sigma_3 \ge -\sigma_t$ to a non-associated cone + cap and
  tries the corner first whenever the trial's minor stress is below the plane (the order the mean-stress block of
  `return_map_3d_comp` uses for its own corner). On shear and compression paths a cone or shear+cap return can be
  admissible (its $\sigma_3$ above the plane) while a Rankine x failure x cap point ALSO closes with every
  multiplier $\ge 0$. Corner first picks the corner: the stress and $p_p$ jump between neighbouring increments
  and the Newton iteration of a BVP chatters between the two branches.
- **How it showed up:** WP-293 G05, prototype v1 (wave-c G05 scratch, `proto_sweeps.py`, `dbg_jump.py`). On
  c' 20, sigma_t 0, 1500-increment rays of 2e-6: max stress step 26.3 kPa (K0 start, shear), 33.4 (K0, compression),
  39.0 (isotropic, shear), 44.7 (isotropic, compression), 46.6 (MN, isotropic, compression), against a median
  0.009-0.017 kPa; at one jump $p_p$ went 31 -> 50 kPa with the cone return admissible. A variant that skipped the
  cone when $p_{tr} < -\sigma_t$ refused 95 trials, every one with an admissible dilatant cone return (psi 10, 15).
- **What is right:** cone first. Run the shipped cone/cap return; keep it if its minor stress
  $p - k_3 q \ge -\sigma_t - 10^{-12}\max(1, |\sigma_t|, q)$; otherwise solve the Rankine corner from the
  committed state (modes in a fixed order: apex, T0, TS, TF, TC, TSC, TFC; the first with every multiplier
  $\ge -10^{-10}$ and the other surfaces held wins), and refuse if none closes. With this order every prototype
  and kernel ray is continuous (the largest step 0.16 kPa; kernel_check exit 30: 40 rays, the worst step 0.133 of
  the elastic bound) and the 42,000-return sweep refuses nothing.
- **Generalises to:** any non-associated multi-surface return map. Uniqueness of the closest-point return holds
  only for an associated flow; with a non-associated one, more than one active set can close. Fix a selection
  order that reproduces the single-surface result wherever it is admissible (here, the shipped cone/cap), and add
  the new surface only where that result violates it. Test continuity along rays, not only admissibility.
