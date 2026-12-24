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
- **Fixed by contract amendment 6 (2026-12-24), checker 0.3.1.** `D_scale_jump` is at least the field's reference velocity, so rounding
  is compared with the velocity, and the violation that is left is charged to the value (interface 17.4 step 3, 19.6.2). Noise of 1e-9
  and 1e-7 of the peak velocity now certifies, up to 1.7e-5 above the exact value and never below it; from 1e-6 the field is refused.
  The `limit-open-solver` lane has no exception for such items any more, and its property gates use the jump Upper on them.
- **With checkers up to 0.2.0** the way out was the continuous control Upper, which certifies the same optimum. Don't tighten the solver.
