---
wp: WP-1349
title: "LadrunoIMKBeam2d Bilin coarse-step gate"
pr: "#1351"
date: 2026-12-17
status: "draft"
section: "table"
---
| **IMK beam Bilin coarse-step gate (WP-1349)**: the apeSees S4 drive (one 2-D `LadrunoIMKBeam`, a Bilin hinge at each end, every DOF prescribed by `sp`, chord rotation cycled to ±0.025) at steps 0.0025, 0.00125 and 0.000625, for the lane-E law and an asymmetric pair. A build from before WP-261 (`f37e2ff19`) kept non-solutions there silently (up to 1.12 My off the hinge law, NaN rows, `analyze` = 0); the ladruno tip solves every row through the WP-261 fallback. Test only, no source change: the hinge law on every step, no unconverged solve, the fallback used where the plain Newton fails, the 0.000625 extremes equal to the apeSees reference, and a strict xfail on Bilin's tangent where the moment crosses zero (#1349). Quirk: "`Bilin` reports the hardening slope as its tangent on the step whose moment crosses zero". | test | — (existing IMK tags) | `tests/test_ladrunoIMKBeam2d_bilin_coarse_steps.py` | draft | #1351 |
