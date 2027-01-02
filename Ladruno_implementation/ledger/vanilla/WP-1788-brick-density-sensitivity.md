---
wp: WP-1788
title: "bbarBrickWithSensitivity: one mass in the residual, the matrix and the density sensitivity"
date: 2027-01-01
pr: "#1815"
files: ["`SRC/element/brick/BbarBrickWithSensitivity.{cpp,h}`", "`SRC/material/nD/ElasticIsotropicMaterial.{cpp,h}`", "`SRC/element/Element.cpp`", "`SRC/element/truss/Truss.{cpp,h}`", "`SRC/element/truss/Truss2.{cpp,h}`", "`SRC/element/truss/TrussSection.{cpp,h}`", "`SRC/element/zeroLength/ZeroLength.{cpp,h}`", "`SRC/domain/pattern/UniformExcitation.{cpp,h}`"]
table: "upstreamable"
---
| `SRC/element/brick/BbarBrickWithSensitivity.{cpp,h}` | `// Ladruno #1788` With `-lumped` the residual kept the consistent mass: the fault of #1753 in a third class, with the same repair. `getMassSensitivity` returned 0, so the sensitivity to a density was 0 without a message; it is now the derivative of the mass that `getMass` returns, and `addInertiaLoadSensitivityToUnbalance` covers a ground motion. Results with `-lumped` change by design; without it every displacement is the same to the bit. Gates: `tests/test_wp1753_brick_lumped_residual.py`, `tests/test_wp1788_brick_density_sensitivity.py`. | [#1815](https://github.com/nmorabowen/OpenSees/pull/1815) |
| `SRC/material/nD/ElasticIsotropicMaterial.{cpp,h}` | `// Ladruno #1788` `getRhoSensitivity` for its parameter `rho`; the base class answers 0. | [#1815](https://github.com/nmorabowen/OpenSees/pull/1815) |
| `SRC/element/Element.cpp` | `// Ladruno #1788` `getDampSensitivity` adds its terms in a matrix of its own. The stiffness sensitivities of the base class zero and return the matrix it was adding in, so `alphaM dM/dh` was lost as soon as Rayleigh damping had a stiffness term too. Sensitivities change by design; nothing else calls it. Gate: `tests/test_wp1788_brick_density_sensitivity.py`. | [#1815](https://github.com/nmorabowen/OpenSees/pull/1815) |
| `SRC/element/truss/Truss.{cpp,h}` | `// Ladruno #1788` `getDampSensitivity` is zero without `-doRayleigh`, as `getDamp` is. It held `alphaM dM/dh`, which the fault in `Element.cpp` hid when there was a stiffness term. | [#1815](https://github.com/nmorabowen/OpenSees/pull/1815) |
| `SRC/element/truss/Truss2.{cpp,h}` | `// Ladruno #1788` The same. | [#1815](https://github.com/nmorabowen/OpenSees/pull/1815) |
| `SRC/element/truss/TrussSection.{cpp,h}` | `// Ladruno #1788` The same. | [#1815](https://github.com/nmorabowen/OpenSees/pull/1815) |
| `SRC/element/zeroLength/ZeroLength.{cpp,h}` | `// Ladruno #1788` The same, for the derivative of its stiffness. | [#1815](https://github.com/nmorabowen/OpenSees/pull/1815) |
| `SRC/domain/pattern/UniformExcitation.{cpp,h}` | `// Ladruno #1788` `applyLoadSensitivity` takes the influence vectors of `applyLoad`. It had 1.0 in the direction: without `-fact`, and without the translations that a rotation of the ground gives. `applyLoad` is the same to the bit. | [#1815](https://github.com/nmorabowen/OpenSees/pull/1815) |
