---
wp: PR-1564
title: "UniformExcitation can skip an element's own mass without a word"
date: 2026-12-26
---
### `UniformExcitation` can skip an element's own mass without a word

- **Bites:** `EarthquakePattern` drops the return code of `addInertiaLoadToUnbalance`. A missing, empty or wrong method
  shows only as a wrong answer, and `analyze` returns 0.
- **Probe:** free every node in the excited direction and fix the rest: each relative acceleration must be -a_g. If the
  element mass is singular (`TenNodeTetrahedron`), compare with nodal loads -M*a_g instead.
- **Lint:** `ground-index` finds only a node index used as the direction and a vector that is never filled.
