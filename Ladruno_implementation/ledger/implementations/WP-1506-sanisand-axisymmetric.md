---
wp: WP-1506
title: "LadrunoSANISAND: axisymmetric view"
pr: "#1536"
date: 2026-12-25
status: "draft"
class_tags: ["ND_TAG_LadrunoSANISANDAxiSymmetric=33032"]
banner: "LadrunoSANISAND — axisymmetric view [rr, zz, tt, rz] for round footings (#1506)"
---
| **WP-1506 — `LadrunoSANISANDAxiSymmetric`** — the 4-component axisymmetric view of `LadrunoSANISAND`, `[rr, zz, tt, rz]` with engineering shear, returned by `getCopy("AxiSymmetric")` and `"AxiSymmetric2D"`; `LadrunoQuad -type AxiSymmetric` uses it with no new input. Before, `getCopy` returned 0 and the element was refused. It runs the 3D model with the z-theta and r-theta shears at zero: stress, state, tangent and return code are the 3D view's, bit for bit (IntScheme 1, 2, 129; TanType 0, 1, 2; `-implex`; substep cap; copies and the wire). Every option of the material line reaches the points; a test compares the option lists of the three `getCopy` branches. `ladrunoSANISANDReplay` takes `-type AxiSymmetric`. Not in the MPM soil list. | nD material (view) | `ND_TAG_LadrunoSANISANDAxiSymmetric` **33032** | `SRC/material/nD/LadrunoSANISANDAxiSymmetric.{h,cpp}`, `SRC/material/nD/LadrunoSANISAND.{h,cpp}`; tests `tests/test_wp1506_sanisand_axisymmetric.py`, `tests/ladruno_sanisand_axisymmetric_check.cpp` | draft | [#1536](https://github.com/nmorabowen/OpenSees/pull/1536) |
