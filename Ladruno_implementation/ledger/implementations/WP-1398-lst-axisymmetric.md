---
wp: WP-1398
title: "LadrunoLST: axisymmetric 6-node triangle"
pr: "#1537"
date: 2026-12-25
status: "draft"
class_tags: []
banner: "LadrunoLST — -type AxiSymmetric, 6-node triangle for round footings (#1398)"
---
| **WP-1398 — `LadrunoLST -type AxiSymmetric`** (alias `AxiSymmetric2D`) — x = r, y = z, hoop strain u_r / r, `-thick` = the subtended angle in radians (default 1); `std`, small strain; the interface of `LadrunoQuad -type AxiSymmetric` (WP-294 G21). Three Gauss points for the stiffness and the stresses (six over-constrain the element at collapse), six (degree 4) for the body force and the HRZ mass; r-weighted `-pressure`, exact on curved edges. A node on the axis that moves in r, midside nodes included, fails the step with a message naming it; so do a node at r < 0 and a non-positive Jacobian. `-geom finite` and `-bulkViscosity` are refused at parse, radial `UniformExcitation` at the step. For every plane type, a material that refuses its copy now refuses the element instead of ending the process with `exit(-1)`. | Element (new `-type`) | `ELE_TAG_LadrunoLST` 33016 (unchanged) | `SRC/element/ladrunoPlane/LadrunoLST.{h,cpp}`, `OPS_LadrunoLST.cpp`; tests `tests/test_wp1398_axisym_lst.py`, oracle `tests/_testbed/axit6_ref.py` | draft | [#1537](https://github.com/nmorabowen/OpenSees/pull/1537) |
