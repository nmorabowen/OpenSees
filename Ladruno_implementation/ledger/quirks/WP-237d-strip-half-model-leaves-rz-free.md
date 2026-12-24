---
wp: WP-237d
title: "The strip cases restrain ux and ry but not rz on the symmetry plane, so their Lower is slightly below the full model's"
date: 2026-12-24
---
### A half model whose footing lies on the symmetry plane must restrain all three odd components

- **Bites:** `tresca_strip_vm_thin_slab`, `tresca_strip_weighted_insensitive` and the two Prandtl strips are half models with
  `restrained strip ux ry`. On mesh 0 the two Tresca Lowers are 4.684449, and the full model unfolded from them gives 4.684784. The
  Upper is the same in both.
- **Why:** a reflection reverses the footing's force along the normal and the moments about the two other axes. The plane
  supplies those three reactions, so a half model must not balance any of them. The case leaves `rz` free, and its Lower has to satisfy
  one moment balance that the full model gets by symmetry. The footing's nodes on the plane already stop `rz` in the Upper.
- **It is on the safe side.** The case's Lower is a valid bound, 7e-5 lower than it needs to be. With `rz` restrained the half model gives
  4.6847845, equal to the full model within 4e-8. The frozen cases stay as they are, because a change would give them new hashes and every
  strip result would have to be certified again.
- **Do instead:** in a new half model restrain the normal force and both odd moments (`ux ry rz` for a plane `x = const`). The
  property gate compares the full model with that half model (`tests/limit_lane_property_gates.py::held`).
