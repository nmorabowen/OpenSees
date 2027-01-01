---
wp: WP-1741
title: "LadrunoStressFreeStrain.h: the strains across a layer at which the stresses across are zero"
date: 2027-01-01
pr: "#1747"
status: "draft; no banner line (a fix in existing wrappers, not a feature)"
---
| **WP-1741: `LadrunoStressFreeStrain.h`**, the strains across a layer at which the stresses across it are zero, for wrappers of a 3D law. `solve()` is for one such strain: seven steps with the tangent of the law; where they do not close, the answer is enclosed and the interval closed with Chandrupatla's method. `solve3()` is for three: twenty steps, then again from the start with a tangent that is made to rise, steps that are limited, double while the stress keeps its sign and shorten where it turns round, and Aitken's extrapolation. Closed by the step and by the stress as a part of the elastic tangent, so the accuracy is the same in every unit. Used by `PlateFiberMaterial`, `BeamFiberMaterial` and, as the way out, by `PlaneStressMaterial`. | helper, header only | none | `SRC/material/nD/LadrunoStressFreeStrain.h`, `tests/test_wp1741_layer_closure.py`, `tests/test_wp1741_search_cpp.py`, `tests/wp1741_search_check.cpp` | draft | [#1747](https://github.com/nmorabowen/OpenSees/pull/1747) |
