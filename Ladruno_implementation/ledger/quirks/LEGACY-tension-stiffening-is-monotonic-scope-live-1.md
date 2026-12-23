---
wp: LEGACY
title: "Tension stiffening is monotonic-scope (live-ε1 floor re-inflates on unload); TS+interlock mixes live-p1 with frozen-crack"
legacy_seq: 84
status: "fixed-by WP-321 (damage gate, membrane plane)"
---
### Tension stiffening is monotonic-scope (live-ε1 floor re-inflates on unload); TS+interlock mixes live-p1 with frozen-crack
- **Bites:** `-tensStiff` floors the stress to `σ_ts(ε1)` using the LIVE membrane principal strain `ε1` (no `ε1max` memory). Because `σ_ts` *decreases* with `ε1`, on UNLOADING the floor **re-inflates** (tracks `σ_ts(live ε1)` back UP) — a load→unload analysis shows the floored stress rising as strain drops. This is correct on a monotone loading branch but is NOT a hysteretic cyclic-tension model. Separately, TS uses the LIVE principal axis `p1` while the fixed-crack `-interlock` uses the FROZEN crack normal; once principal axes rotate, the TS normal-stress injection leaks a small shear `Δ·sin θ_rel cos θ_rel` onto the frozen crack plane that the interlock then bounds.
- **Fix / scope:** use `-tensStiff` for MONOTONIC / pushover analyses; combined TS+interlock is validated for PROPORTIONAL (non-rotating) loading only. The cyclic upgrade (deferred) is an `ε1max`-envelope floor + secant unload + flooring along the frozen crack plane when cracked. Documented in the kernel comment + [[LadrunoRCConcrete_guide]] §4.7. Learned 2026-06-18, [[19_ladruno_rc_shell_adr|LadrunoRCConcrete]] Phase 3a.

#### Follow-up (WP-321)

The worse half of this quirk was at closure, not on unloading: the floor also pinned a crack in contact to tension until ε1 fell below ε_cr, and then released the contact pressure in one step (32 MPa at a point opened to 0.3 %, 5-10 MPa in panels, at any step size). Implicit runs with bars stopped at the first reversal, and it was read as a solver problem.
With the damage gate on the membrane plane the floor now follows a line from its value at the largest ε1 to zero at ε_cr, and is added to the bare stress when that is compressive. Both in-plane principal directions carry it, so it no longer turns by 90° where their strains cross. `-crackGate strain` and the spatial plane keep the old floor. Gate: `tests/_testbed/rc_ts_closure_gpp.cpp`, whose control still shows the old jump.
