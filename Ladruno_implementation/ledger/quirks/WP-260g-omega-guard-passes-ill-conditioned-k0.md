---
wp: WP-260g
title: "-refine gmres: the omega guard passes a k = 0 solve whose forward error is O(1)"
date: 2026-12-16
pr: "#1345"
---
### `system Mumps -precision single -refine gmres` accepts every solve (no guard trip) yet Newton needs many more iterations, or does not converge

- **Bites:** ill-conditioned tangents (slender bending-dominated members, large stiffness contrasts, penalty constraints). ω is a componentwise **backward** error: a k = 0 FP32 solve has ω ≈ 1e-7 almost regardless of the matrix, which passes τ = 2⁻¹² ≈ 2.4e-4, while the **forward** error is up to cond(A)·ω. On the WP-260g test cantilever (80×6 plane-stress quads, n = 1120): homogeneous, forward error 5e-2 and ModifiedNewton needs 40 solves where DMUMPS needs 12; with a 1000× stiffness contrast, forward error 0.86 and ModifiedNewton fails to converge in 25 iterations (NormDispIncr 1e-12). Nothing in the solver estimates cond(A).
- **Workaround:** a smaller `-omegaGuard` (e.g. 1e-12) forces GMRES-IR on every solve (converged to DMUMPS within cond·1e-12 on the same deck), or stay on `-precision double`. Count Newton iterations, not only time per solve, when judging the mixed path.
- Learned 2026-12-16 (WP-260g, `tests/test_wp260g_mumps_mixed.py::test_guard_bounds_backward_error_not_forward_error`).
