---
wp: WP-269
title: "Callers use SolidTransformation::globalizeStiff(k, 0) as a pure frame rotation"
date: 2026-11-29
status: "open"
---
### A consistent corot tangent must keep `globalizeStiff(k, zeroF)` a pure rotation R̄ k R̄ᵀ

- **Bites:** anyone who changes `SolidTransformationCorot::globalizeStiff`. Several callers
  pass a ZERO core force and rely on getting the bare rotation R̄ k R̄ᵀ back:
  - `LadrunoBrick::getInitialStiff` (after resetting the frame to the reference, R = I);
  - the LadrunoBrick EAS fallbacks (`formEAStrue`, singular Kaa) and the initial-tangent
    branches (`useInitialTangent ? zeroF : resid`);
  - `LadrunoUP::getDamp` and the Rayleigh paths: "globalizeStiff with a zero core force is
    the pure rotation R̄CR̄ᵀ" — C is a damping matrix, not a tangent of the residual.
- **Why it matters:** the full consistent tangent d f/d u is NOT zero-force-only geometric.
  Its material-frame coupling R k (∂Rᵀ/∂u) x⁰ and the transpose partner carry k even at
  f_d = 0 whenever u_d ≠ 0. Fed a damping matrix, they would add spurious terms.
- **What WP-269 does:** `-corotTangent consistent` engages only on a valid frame with a
  non-zero core force. Every zero-force call keeps the v2.0 rotation, as does a degraded
  frame (R = I, Γ = 0 after a failed polar, the matched pair the force uses).
- **Grep:** `globalizeStiff(.*zero` in `SRC/element/`.
