---
wp: WP-1601
title: "WP-1601: Clamp polygon-clipping alpha to [0, 1] in 3D Mode-F AEM contact"
pr: ""
date: 2026-12-27
status: "draft"
section: "table"
---
| **WP-1601 — 3D Mode-F AEM contact polygon-clipping clamp** (see #1601): clamp `alpha = std::clamp(dPrev / denom, 0.0, 1.0)` in `clipPoly3DAgainstPlane` (`SRC/domain/aem/LadrunoAEMContact3DKernel.h`) so edges nearly coplanar with a reference side plane (both endpoints within `~1e-12` of `d = 0` on the negative side) cannot extrapolate contact points far outside the block and eject it. Leaves 2D untouched and preserves every digit whenever `alpha` is already in `[0, 1]`. | contact / kernel (no new class) | — | `SRC/domain/aem/LadrunoAEMContact3DKernel.h`, `tests/test_ladrunoAEM_3d_mode_f.py` | draft | — |
