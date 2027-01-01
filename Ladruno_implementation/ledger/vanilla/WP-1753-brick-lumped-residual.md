---
wp: WP-1753
title: "stdBrick and bbarBrick -lumped: the residual takes the lumped mass too"
date: 2027-01-01
files: ["`SRC/element/brick/Brick.cpp`", "`SRC/element/brick/BbarBrick.cpp`"]
table: "upstreamable"
---
| `SRC/element/brick/Brick.cpp` | `// Ladruno #1753` With `-lumped`, `getMass` gave the lumped mass and the residual kept the consistent one. Newton crawled or failed in a linear model, and a run that converged had the results of the consistent mass. `Newmark` with `algorithm Linear`, `CentralDifference` and `KRAlphaExplicit` ran without a message and were wrong by more than half. `formInertiaTerms` now adds the lumped mass times the nodal acceleration. Implicit results with `-lumped` change by design; without `-lumped` every number is the same to the bit. Gate: `tests/test_wp1753_brick_lumped_residual.py`. | [#1779](https://github.com/nmorabowen/OpenSees/pull/1779) |
| `SRC/element/brick/BbarBrick.cpp` | `// Ladruno #1753` The same fault and the same repair. | [#1779](https://github.com/nmorabowen/OpenSees/pull/1779) |
