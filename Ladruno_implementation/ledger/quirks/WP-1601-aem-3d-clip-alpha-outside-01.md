---
wp: WP-1601
title: "3D Mode-F AEM polygon clipping: inclusion tolerance d >= -1e-12 with unclamped d = 0 intersection"
pr: ""
date: 2026-12-27
---
### 3D Mode-F AEM `clipPoly3DAgainstPlane`: inclusion tolerance `d >= -1e-12` paired with an unclamped `d = 0` intersection extrapolates contact points far outside aligned blocks (#1601)

In `SRC/domain/aem/LadrunoAEMContact3DKernel.h`, `clipPoly3DAgainstPlane` treats a vertex as inside the reference side plane when `d >= -1.0e-12`, but computes the edge-plane intersection against `d = 0` via `alpha = dPrev / (dPrev - dCur)`. When two equal unbonded blocks have coplanar side faces (within rounding, `~1e-12` to `1e-10 m`), an incident edge can have one endpoint slightly inside (`-0.99e-12`) and the other slightly outside (`-1.01e-12`), both negative with a tiny difference. Without clamping, `alpha` leaves `[0, 1]` by orders of magnitude, placing a false contact point far outside the block with a large false penetration depth and ejecting the block in one step (large negative `aem info contactWork`).

**Fix:** clamp `alpha` to `[0.0, 1.0]` (`std::clamp(dPrev / denom, 0.0, 1.0)`). Whenever `alpha` is already in `[0, 1]`, the result is bit-identical; when both endpoints straddle the `-1e-12` threshold on the negative side, the clipped point stays on the edge at the inside endpoint. 2D (`LadrunoAEMContact2DKernel.h`) requires strictly opposite signs and is unaffected.
