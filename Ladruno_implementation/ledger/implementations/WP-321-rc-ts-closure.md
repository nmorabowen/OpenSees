---
wp: WP-321
title: "WP-321: LadrunoRCConcrete tension stiffening closes with the crack"
pr: "#1461"
date: 2026-12-23
status: "shipped"
section: "table"
---
| **WP-321 — tension stiffening through crack closure** (stacked on WP-316). The `-tensStiff` floor was a function of the live principal strain only. On unloading it held a closing crack in tension until e1 fell below eps_cr, then let go of the contact pressure in one step: 32 MPa at a point opened to 0.3 %, 5-10 MPa in reinforced panels, at any step size, so implicit cyclic runs stopped at the first reversal. With `-crackGate damage` on the membrane plane (the `-tensStiff` default) the material now stores the largest e1 at which the floor acted (`tsEmax`). Below it the floor follows the line from s sigma_ts(tsEmax) to zero at eps_cr, and it is added to the bare stress when that is compressive instead of replacing it: average stress = contact pressure + bond tension. The second in-plane principal direction gets its own floor on the same line once its strain passes eps_cr; with one direction only, the shear stepped by 0.6 MPa where a panel with equal bars reverses. Bit-identical while e1 never turns back, the bare stress along p1 is not compressive and e2 stays below eps_cr. `-crackGate strain` and the spatial plane (BeamFiber) keep the old floor. Limits: one scalar for all directions; no dissipation from tension stiffening itself. Wire: RC schema v11, RCF schema v4. | nDMaterial fix | 33015 | `SRC/material/nD/LadrunoRCKernel.h`, `LadrunoRCConcrete.{h,cpp}`, `LadrunoRCFiniteStrain.cpp`; `tests/test_ladrunoRCConcrete_wp321_ts_closure.py`, `tests/_testbed/rc_ts_closure_gpp.cpp` | shipped | #1461 |
