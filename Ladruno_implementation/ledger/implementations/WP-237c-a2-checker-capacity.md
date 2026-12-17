---
wp: WP-237c
title: "A2: limit-certificate checker capacity at the K1 size (nested-dissection multifrontal LDL^T, row deflation)"
pr: "#1123"
date: 2026-12-04
status: "draft"
section: "table"
---
| **WP-237c A2 — checker capacity at the K1 size** — the 17.1 conditioning proof of `tests/limit_certificate.py` no longer factorises with SuperLU (`splu`, >30 min on its first factorisation of a 14k-tet Lower): a George level-set nested dissection (dense hub rows as a root node, whole small components packed into leaves) orders the normal matrix and a multifrontal unpivoted LDL^T with dense BLAS fronts counts its inertia (Sylvester; a congruence) with a componentwise backward-error bound `gamma_m |L||D||L^T|`. Its memory is computed symbolically before any numeric work and refused on capacity above `FACTOR_BYTES_MAX` (24 GB; a capacity option). Dependent rows: the null space is proved on the positive definite `A_hat A_hat^T + s I`, the rows a pivoted QR of the basis picks are the dependent ones, and a marked-row basis proves `Z^T A_hat = Z_R^T A_R` exactly when the full basis is too large. `sigma_min_lower` is counted on `A_hat A_hat^T - s I` first; when that factor grows (n_dep eigenvalues near -s grow it by about sigma_max^2/s), the proved rows are deleted and `A_K A_K^T - s I` is counted instead, sound by interlacing (`sigma_r(A_hat) >= sigma_min(A_K)`), never tighter. No tolerance changed; every negative fixture still fails. | test tooling (checker) | — | `tests/limit_certificate.py`, `tests/test_limit_certificate.py` | draft | #1123 |
