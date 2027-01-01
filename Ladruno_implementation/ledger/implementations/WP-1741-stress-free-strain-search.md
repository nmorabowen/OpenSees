---
wp: WP-1741
title: "LadrunoStressFreeStrain.h: the strain across a layer at which the stress across is zero"
date: 2027-01-01
pr: "#PRNUM"
status: "draft; no banner line (a fix in existing wrappers, not a feature)"
---
| **WP-1741: `LadrunoStressFreeStrain.h`**, the strain across a layer at which the stress across it is zero, for a wrapper of a 3D law with one such strain. Seven steps with the tangent of the law; where they do not close, the answer is enclosed and the interval closed with Chandrupatla's method. Closed by the step (1e-13, or 1e-12 with a stress below 1e-13 of the elastic tangent), so the accuracy is the same in every unit. Used by `PlateFiberMaterial` and, as the way out, by `PlaneStressMaterial`. | helper, header only | none | `SRC/material/nD/LadrunoStressFreeStrain.h`, `tests/test_wp1741_layer_closure.py` | draft | [#PRNUM](https://github.com/nmorabowen/OpenSees/pull/PRNUM) |
