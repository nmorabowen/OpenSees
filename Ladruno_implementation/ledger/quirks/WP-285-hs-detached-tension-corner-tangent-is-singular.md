---
wp: WP-285
title: "A tension-corner return that pins both p and q has a consistent tangent that annihilates the meridional plane: an oedometer strain is in its null space and Newton cannot move (c' = 1 bare InitialStateAnalysis hold, rc -3); floor the tangent at such a point"
date: 2026-12-10
status: "fixed (WP-285 G07 floor, owner decision 2026-12-10: + 1e-3 C_e at a fully detached tension return, tangent only)"
---
### A tension-corner return that pins both p and q has a singular consistent tangent along every axisymmetric strain
- **Bites:** LadrunoHS with c > 0 and the default sigma_t = 0, so the cutoff p_cut = 0 lies above
  the cone apex and `solve_tension_corner` handles every trial with p_tr <= p_cut. In its modes 2
  (q on the failure line at p_cut) and 3 (q on the non-hardening cap at p_cut) the return pins q
  as well as p, both independent of the trial: the consistent tangent annihilates the meridional
  plane (the volumetric direction and the radial deviator). Along an axisymmetric deviator, an
  oedometer for instance, every strain is in that null space: WP-282's bare InitialStateAnalysis
  hold with c' = 1 (stdBrick oedometer, HS 30000/30000/90000 m 0.5 phi 35 psi 5, gravity 100 kPa
  with InitialStateAnalysis on, then off, then a hold step) unloads the point to zero strain, lands
  in mode 2 with C_yy = 3.2e-11 kPa (MC; 4.0e-14 MN) against C_e,yy = 6.6e4, and the hold fails,
  analyze rc -3 (NormDispIncr 1e-10 not met in 50 iterations). c' = 5 passes (its return is not
  detached); c' = 0 passed only because the floored-apex collapse (sigma_t >= c cot phi) already
  shipped 1e-3 C_e.
- **How it showed up:** the blocked first attempt at WP-285 G07, which routes the floored apex
  through `solve_tension_corner` too: the c' = 0 hold then failed the same way (C_yy 4.1e-13),
  and the same deck with c' = 1 failed already on the shipped build.
- **What is right:** the converged stress is right; only Newton has no direction to move in. The
  owner's decision (2026-12-10): "keep a 1e-3*C_e tangent floor at a fully detached tension point,
  in both apex cases. Only the tangent changes". `return_map_3d_comp` adds 1e-3 C_e (the predictor
  tangent) to the consistent tangent at a tension return in mode 2 or 3, after both reconstruction
  branches and below WP-260c2's tangent-off return; where the consistent tangent vanishes that is
  the apex floor bit for bit. Modes 0 (q = q_tr) and 1 (the shear root) keep a deviatoric stiffness
  and get nothing, except at the stress-free c' = 0 apex point: there q_cap = 0 makes mode 0 a single
  point (q_tr = 0, sigma = p_cut I; every q_tr > 0 tension trial is mode 3), its 2 G I_dev with zero
  bulk replaced the old apex's 1e-3 C_e, and whether it gets the floor is open for the owner (WP-285
  ledger, G07). Gates: `tests/test_wp285_hs_tension_floor.py` (the c' = 1 hold re-settles;
  c' = 5 guard), kernel_check exit 34 (state bit for bit with and without the floor, C_alg the
  floor form exactly, untouched elsewhere, nothing done when doTangent is false), the dual oracle's
  four detached rows against the dual chain + floor, and the bit-identity lane's 184 skipped
  detached tangents. Condensed views move: the sigma_33 condensation reads Dtan_[2][2], so the two
  implicit PlaneStress paths of the condensed pin that cross the cutoff moved by 1.5e-11 / 3.0e-11
  of their scale (re-pinned), and the PlateFiber implicit legs at 1.5e-3 / 4e-3, which refused at
  steps 19 / 20 without the floor, now complete all 40 steps (#1202's ill-conditioned legs).
  Since WP-285 G07 the floored apex (p_cut = p_min - a) goes through `solve_tension_corner` too,
  and its detached returns carry the same floor: the c' = 0 hold lands in mode 2 with a consistent
  C_yy of 2.1e-12 kPa and ships 63.94 = 1e-3 C_e,yy, the value the old collapse shipped, so it
  still re-settles (`test_bare_isa_off_keeps_the_state_and_resettles`; kernel_check 34 `oedo_c0`).
- **Generalises to:** any multi-surface return whose corner fixes every invariant the strain can
  change (an apex, a corner between a cutoff and a perfectly plastic surface): its exact tangent
  is singular, and a strain path inside the null space (oedometer, isotropic compression) stalls
  Newton however small the step. Keep a small, documented tangent-only floor there and gate it
  with a deck whose strain lies in the null space, not only with an FD of the tangent.
