---
wp: WP-237c
title: "Two fixture nodes 9e-7 off a common line: the refined mesh's dependent rows land between the rank threshold and 1e-6 sigma_max"
date: 2026-12-14
---
### Near-aligned fixture nodes put dependent rows in the checker's grey band (upper3d_phi10_d + 1)

- **Bites:** the checker's rank proof (interface 17.1) on the Lower of `upper3d_fixed_phi10` mesh 5
  (`upper3d_phi10_d` refined once). Of 5,332 near-zero eigenvalues of `A_hat A_hat^T`, 5,330 row blocks prove
  exactly dependent (sigma about 1e-17 sigma_max), but two sit at 1.7e-7 and 1.9e-7 sigma_max, between
  `TOL_RANK` and `sqrt(SHIFT_REL)`. That band is neither proved dependent nor counted as independent, so the
  checker refuses. It labels the refusal `capacity` because the null-basis fallback (9.95e8 entries) does not
  fit, but no basis could prove these rows dependent.
- **Cause:** fixture nodes 94/126 (and their mirrors 92/123) lie on the top surface under the footing at
  y = ±0.4212695 and ±0.4212704. That is a 9.3e-7 offset over a 0.09 edge, so each parent tet's face is tilted
  by about 1e-5, and the four children of that parent give a nearly, not exactly, dependent row group. Gmsh
  produced the offset. Refining from the exact line would have made the rows exactly dependent, like the
  other 5,330.
- **Fix:** move node 94 to node 126's y and node 92 to node 123's y in the committed fixture. That clears the
  grey band (5,332/5,332 proved). Do NOT snap the refined mesh itself: refinement creates thousands of harmless
  near-equal midpoints, and snapping them breaks exact alignment (one block of 154,699 rows). A near-pair
  count is therefore no hygiene check.
- **Still open:** after the fix the mesh-5 Lower stops at `kappa_bound`. Its unproved k = seen + 1 ARPACK
  estimate takes a 33 GiB Lanczos basis, the job ran past 3 h, and peak RSS was 41.3 GB, above the 24 GB
  guard (`Plan/checker-rank-mesh5.md` in the limit/meshAdapt workbench).

#### Follow-up (WP-237c kappa fix)

- The refusal now reads `conditioning`: when block singular values in the grey band account for every row the
  blocks did not prove, no basis of any size proves those rows, so the checker no longer blames the basis room.
  Its detail names the count and the largest grey value.
- The 33 GiB estimate is gone, since the estimate now takes one eigenvalue. The next stop, an LDL^T residual bound
  (3.47e-7) above the smallest eigenvalue (2.02e-7), came from the bound and not the factor: one global gamma, set
  by the 88,690-term hub rows, was applied to every row. With a per-row gamma and a Collatz-Wielandt bound, mesh 5
  certifies at kappa_eq = 135,921 (816 s, 9.57 GB). See `WP-237c-kappa-stage-capacity.md`.
