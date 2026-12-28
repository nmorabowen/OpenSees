---
wp: WP-1652
title: "geomTransf PDelta: at a lean the default tangent misses EA/L times the lean, and the whole one is unsymmetric"
date: 2026-12-28
---
### `geomTransf PDelta`: one linear step from a leaning state is wrong, a mode is out of balance on its joints, Newton is linear and not quadratic

- **Why:** the shear is `N D/L` (D the relative transverse displacement). The tangent has `(N/L) dD` and leaves out
  `(D/L) dN`. The largest missing entry is `EA/L * D/L`, in the row of the shear and the column of the axial
  displacement; its transpose is 0. Upstream has it so. Leaving it out keeps the matrix symmetric.
- **Bites:** the forces are right, so what an iteration converges to is right. Wrong is what uses the matrix alone.
  Measured on a portal at 0.3 % drift: the sway from a small vertical load in one linear step, 35 % off; the first
  mode, 0.17 % of the storey force out of balance. The frequency is not hurt: 1.5e-6 at 2 % drift.
- **Way out:** `geomTransf PDelta $tag ... -fullTangent`, with a general solver.
- **Do not give the option to a symmetric solver, and `ProfileSPD` is what a script without `system` gets.** Half of
  the term is lost and the other half counts twice. A 10-storey elastic frame that took 3 iterations a step with the
  default tangent did not converge. The solvers warn (WP-1652).
- **`eigen` without an option is worse with it than without:** ARPACK is for symmetric matrices. At 2 % drift the
  eigenvalue was off by 1e-3 with `UmfPack` and 4e-2 with `ProfileSPD`, against 1.5e-6 for the default tangent. Use
  `eigen -fullGenLapack`.
- **Rayleigh damping with `betaK` or `betaKcomm` takes the tangent**, so the option changes the damping forces and
  with them the history (1.3e-6 of the largest swing at 0.3 % drift). `betaKinit` does not: the initial stiffness has
  no geometric part, with or without the option.
- **`elasticForceBeamColumn`** forms its initial stiffness through the tangent path with zero forces, so there the
  option reaches the initial stiffness too. Its 3-D form has no `N/L` term in the tangent at all, an older fault.
- **`Print` and save/restore carry the option.** An option of a transformation has to go through `getCopy2d/3d` too:
  the element keeps a copy.
