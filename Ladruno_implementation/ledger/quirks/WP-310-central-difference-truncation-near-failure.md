---
wp: WP-310
title: "A central-difference tangent check at h = 1e-7 misses a 1e-7 bar by truncation, not by a tangent defect, at HS shear states close to the failure line (OCR 15, 0.72-0.85 of q_f): the error scales as h^2 and a Richardson difference passes by three orders"
date: 2026-12-11
status: "worked around in WP-310 G11 (kernel_check exit 36: Richardson on the two near-failure legs, same bar); the default-rule ramp and meridian FD gaps: #1382"
pr: "#1280"
---
### Central-difference truncation near the HS failure line looks like a tangent error
- **Bites:** `check_fd_tangent` (central difference, h = 1e-7, bar 1e-7 relative) on a regime-1 shear return
  close to the failure line: the hyperbolic hardening $q(\gamma^p)$ has a large curvature there, so the
  $O(h^2)$ truncation of the central difference is 1.1e-6, above the bar, while the hand tangent is exact.
  It reads as a defect of whatever was just changed.
- **How it showed up:** WP-310 G11 kernel_check exit 36 failed at `g11_psi_shear_ramp_mc` (rel_err 1.124e-6)
  on a phi 38 state with OCR 15 at f = 0.72 of q_f. The SHIPPED rule at the same states misses the same way
  (psi +3: 1.120e-6, +20: 1.144e-6); the error is 1.1e-4 / 1.1e-6 / 1.1e-8 at h = 1e-6 / 1e-7 / 1e-8 (h^2),
  and Richardson $(4D(h/2) - D(h))/3$ gives 9.3e-11 and 2.1e-10. The dual_check gate at the same states
  (hand tangent against the Dual chain) is at 1e-14.
- **What is right:** before reading an FD miss as a tangent defect, run the same state on the default path and
  vary h: an error that scales as h^2 and is there on the default is truncation. Judge such legs by a
  Richardson difference at the SAME bar, print the plain value, and keep the exact gate (dual_check) as the
  reference. Do not widen the bar and do not move the state after seeing the result (here an amendment made after
  the miss: owner question R1-3 of PR #1280, approved, owner 2026-12-20, "Approve all"). Reproduced by kernel_check exit 36: its `G11FD` lines print
  the Richardson value (`fd_rich`) of each leg.
- **Generalises to:** every FD tangent check of a hyperbolic or exponential hardening law near its asymptote
  (HS, HSsmall, bounding-surface sand models): pick h from the curvature, or use Richardson / complex-step.
