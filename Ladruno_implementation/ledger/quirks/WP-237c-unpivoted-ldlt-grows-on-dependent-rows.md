---
wp: WP-237c
title: "Counting inertia of A A^T - sI with dependent rows: the unpivoted factor grows and caps the provable kappa near 1e3"
date: 2026-12-04
---
### Inertia of `A A^T - s I` with dependent rows: unpivoted LDL^T grows by sigma_max^2/s, the kappa proof stalls near 1e3

- **Bites:** the 237c checker's eigenvalue route (interface 17.1) on a reduced system with n_dep dependent rows.
  `A A^T - s I` then has n_dep eigenvalues at about `-s`; an unpivoted (inertia-preserving) LDL^T of it grows
  its factors by about `sigma_max^2 / s`, so the backward-error bound `gamma_m |L||D||L^T|` exceeds every
  usable shift and the proof refuses with a basis residual far above the rank threshold (14k-tet Lower:
  81 near-zero eigenvalues, bound 0.228 against a 3.8e-9 threshold).
- **Fix:** prove the null space on `A A^T + s I` (positive definite: no growth), delete the rows a pivoted
  QR of the null basis picks, and count `A_K A_K^T - s I` with none below; interlacing gives
  `sigma_r(A) >= sigma_min(A_K)`. Try the direct count first: deflation is sound but looser
  (vm_plate_shear p2c: kappa 201 against 30 dense).
- **Two more traps on the way:** SuperLU (`scipy.sparse.linalg.splu`) with `diag_pivot_thresh=0` and
  `SymmetricMode` took over 30 min on the first factorisation where a multifrontal LDL^T with BLAS fronts
  takes about 3 min; and `scipy.sparse.csgraph.shortest_path` with the default `method="auto"` picks
  Floyd-Warshall (O(n^3)) on a dense-enough subgraph, so a BFS for nested dissection hangs: pass
  `method="D", unweighted=True`.
