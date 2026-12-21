---
wp: WP-1419
title: "Bilin: no NaN from a negative energy ratio, a residual ratio of 1, or zero hardening"
pr: "#1421"
date: 2026-12-21
files: ["`SRC/material/uniaxial/Bilin.cpp`"]
---
| `SRC/material/uniaxial/Bilin.cpp` | `// Ladruno WP-1419` (#1419), all in `setTrialStrain`: the four `pow(E_i/(E_t - sum E_j), C)` go through a file-static `bilinEnergyBeta`, which returns 0 where `pow` of a negative ratio is NaN; the residual tests also take a residual ratio of 1 (`KPos*My_pos==My_pos` and its mirror), which divided by zero below; `RSE` under a zero hardening slope at zero force is 0.5*(fP+resSn)*(sn-dP) and its mirror, not 0/0; a non-finite force, tangent or history returns -1. Upstream `OpenSees/OpenSees` has the same code and returns 0 with the NaN. Finite steps from a finite history keep their bits. | #1421 |
