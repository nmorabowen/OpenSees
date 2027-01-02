---
wp: WP-1788
title: "bbarBrickWithSensitivity: one mass in the residual, the matrix and the density sensitivity"
date: 2027-01-01
files: ["`SRC/element/brick/BbarBrickWithSensitivity.{cpp,h}`", "`SRC/material/nD/ElasticIsotropicMaterial.{cpp,h}`"]
table: "upstreamable"
---
| `SRC/element/brick/BbarBrickWithSensitivity.{cpp,h}` | `// Ladruno #1788` With `-lumped` the residual kept the consistent mass: the fault of #1753 in a third class, with the same repair. `getMassSensitivity` returned 0, so the sensitivity to a density was 0 without a message; it is now the derivative of the mass that `getMass` returns, and `addInertiaLoadSensitivityToUnbalance` covers a ground motion. Results with `-lumped` change by design; without it every displacement is the same to the bit. Gates: `tests/test_wp1753_brick_lumped_residual.py`, `tests/test_wp1788_brick_density_sensitivity.py`. | |
| `SRC/material/nD/ElasticIsotropicMaterial.{cpp,h}` | `// Ladruno #1788` `getRhoSensitivity` for its parameter `rho`; the base class answers 0. | |
