---
wp: WP-308
title: "LayeredShellFiberSection::getInitialTangent() returns the CURRENT tangent: betaK0 and -drillingNL on layered shells follow the damaged state"
date: 2026-12-16
pr: "#1334"
---
### `LayeredShellFiberSection::getInitialTangent()` returns the CURRENT section tangent

- **Bites:** anything that treats the "initial" stiffness of an ASDShellQ4 /
  ASDShellT3 on a `LayeredShell` section as constant. `LayeredShellFiberSection.h`
  has `getInitialTangent() { return this->getSectionTangent(); }`, so
  `OPT_LHS_IS_INITIAL` (Rayleigh `betaK0`, `Newton -initial`) assembles the
  current tangent of the cracked layers, and `-drillingNL`, which scales the
  drilling stiffness by the section's "initial" tangent at every call, follows
  the damage too. A per-element K0 cache (the obvious speed-up for `betaK0`
  damping) is therefore NOT bit-identical on layered shells: it freezes a
  matrix that the stock code re-forms from the current state.
- **Why:** upstream choice in the section (the layers' `getInitialTangent()`
  are never asked); `ElasticMembranePlateSection` does return a constant.
- **Fix/status:** not changed by WP-308 (it would change results); tracked in
  issue #1331. When profiling `betaK0` on layered shells, expect the K0
  term to cost a full section tangent per Gauss point, every residual.
  Learned 2026-12-16 (WP-308).
