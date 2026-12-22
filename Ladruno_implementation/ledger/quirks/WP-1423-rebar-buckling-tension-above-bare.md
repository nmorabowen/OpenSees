---
wp: WP-1423
title: "LadrunoRebarBuckling returned more tension than the bare bar after buckling"
pr: "@@PR@@"
date: 2026-12-21
status: "fixed-by WP-1423"
---
### `LadrunoRebarBuckling` returned more tension than the bare bar after buckling (FB-9)

- **Bites:** any result from a build before WP-1423 with `-lsr > 0`, past the first time a buckled bar goes
  back into tension. For a bare peak of 469 MPa it returned 746 (dm, s/d 10) and 819 (ga, s/d 10), and an RC
  section with buckling bars got **stronger**: up to 15 % in peak moment. Unconservative, and silent.
- **Where:** `restraightenBranch` held the additive raise `g = σ − σ_bare` of the compression side until the
  anchor crossing, where the bare bar has already yielded in tension, and added it on top.
- **Second fault:** the re-compression carry returned `kBare − dg/dε`; the tangent is `kBare + dg/dε`.
- **How it survived:** the frame validation reported it (FB-9), and it was recorded as "retained by design"
  because ADR 14 §9 and tests B4d/B4i asserted the raise. Those tests encoded the formula, not the
  behaviour. For a wrapper that can only weaken a bar, assert the bound against the bare material, in both
  signs, on random histories.
- **Fixed (WP-1423):** one ratio, `σ = r·σ_bare`, `r ∈ [0,1]` on every branch (ADR 14 §10).
