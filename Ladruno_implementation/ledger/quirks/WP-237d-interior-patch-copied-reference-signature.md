---
wp: WP-237d
title: "The study's interior-solve patch copied the reference's _clarabel_solve signature; 237b A2b's quadratic argument made every frictional-Upper interior solve raise TypeError"
date: 2026-12-16
---
### Interior-solve patch broke on the reference's new `quadratic` argument

- **Bites:** any study run (`solver_study.worker`) with solver overrides on a frictional Upper, once the
  reference carries 237b A2b. `patch_interior_solves` replaced `limit_reference._clarabel_solve` with a copy
  whose signature stopped at `extra`; A2b's proximal apex-clearance program calls it with a seventh argument,
  `quadratic`. The interior field then fails (`TypeError: patched() takes from 5 to 6 positional arguments but 7
  were given`), the worker records `interior: failed`, and the checker sees the raw solution's flow violation
  and returns an estimate, not a certificate. Seen on `upper3d_roller_phi10` mesh 5, jump Upper, with PARDISO
  (esmeralda, 2026-12-16): value 10.1182, `flow_violation_too_large`, rho_jump_cone 2.8e-5.
- **Cause:** the patch re-implemented the reference's solve instead of calling it, so it froze the signature
  of the day.
- **Fix:** the patch now keeps the reference's own `_clarabel_solve` and calls it with the merged options
  (study overrides, then the reference's per-call extras), passing `quadratic` only when given, so it works
  with a reference with or without that argument. Patching twice does not wrap the wrapper. Two tests in
  `test_solver_study.py`, run against both the 237d and the 237b reference.
