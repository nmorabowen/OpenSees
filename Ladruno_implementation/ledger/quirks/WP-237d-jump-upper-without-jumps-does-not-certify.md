---
wp: WP-237d
title: "A Drucker-Prager jump Upper whose optimum has no jumps may end as an estimate (flow_violation_too_large) at every solver tolerance"
date: 2026-12-23
---
### `flow_violation_too_large` on a uniform Drucker-Prager jump Upper, whatever the solver tolerance

- **Bites:** `upper.p2d-jump-bernstein.v0` on a frictional problem whose optimal velocity field is continuous, such as
  the contract's uniform cases. `dp_uniaxial_compression` mesh 0 (6 tets) gives 2.6500577 (the exact value is
  2.6500577) and an estimate instead of a certificate, with Clarabel at 1e-8, 1e-9 and 1e-10. QOCO certifies the
  same program at one setting and not at another. `dp_uniaxial_tension` mesh 0 certifies, but the same problem with
  twice the cohesion, or unfolded into the full model, does not.
- **Why:** the exact jumps are 0 and the solver returns about 1e-10. The checker divides the largest jump-cone violation
  by `D_scale_jump`, the largest jump of the field (interface 17.4 step 3), so it compares noise (7.4e-10) with noise
  (5.8e-10) against `TOL_FLOW_ACCEPT = 1e-6`. A tighter solver makes both smaller and the ratio stays. Von Mises has
  no inequality on a jump and is not affected. Problems with real jumps are not affected either.
- **The reason code does not say which.** The checker gives `flow_violation_too_large` for `rho_jump_cone` and for
  `rho_flow`, the flow rule in the elements. Read the two in the certificate's `checks`: noise has `rho_flow` within
  `TOL_FLOW_ACCEPT` and only `rho_jump_cone` outside. The lane's first exception did not look and also excused a field
  with a real volume violation of 9e-5.
- **Do instead:** use the continuous control Upper there; it certifies the same optimum. The `limit-open-solver` lane
  does that in the property gates. In the replay it lets such an item stay uncertified on one of the two solver paths, when
  the certificate and the field show the noise (`tests/limit_lane_replay.py::excused`); the other path has to certify it. Don't tighten the solver, and don't read a certificate of such an
  item as a sign of accuracy. A remedy in the contract (a floor of `D_scale_jump` tied to the velocity scale) or in the
  producer (an exactly continuous field when the jumps are rounding) needs a contract amendment or a 237b change; neither is
  made here.
