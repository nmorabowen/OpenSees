---
wp: PR-1457
title: "nDMaterial DruckerPrager with H > 0 and theta < 1 softens, or is perfectly plastic at theta = 0.5"
date: 2026-12-23
pr: "#1457"
---
### `nDMaterial DruckerPrager` with H > 0 and theta < 1 softens, or is perfectly plastic at theta = 0.5

- **Bites:** `theta` splits H into an isotropic part θH and a kinematic part (1 − θ)H. On engines
  before this fix (and in upstream) the kinematic part pushes the back stress the wrong way, so in
  monotone loading the material hardens with (2θ − 1)H instead of H. Simple shear (K 5e4, G 2e4,
  σ_y 30, H 8e3) at γ = 0.006: the exact stress is 29.40 for every θ; the material gave 3.65 at
  θ = 0 and 18.12 (a flat curve) at θ = 0.5. No warning, and Newton converges. On a random cyclic
  path at θ = 0 the back stress grew without bound.
- **Why it stayed hidden:** nothing in the tree used H ≠ 0 with θ < 1. Perfect plasticity (H = 0)
  and θ = 1 have no back stress and were always right.
- **How to see it:** the second entry of the `state` response is ‖s − β‖. On a plastic step it must
  equal √(2/3)(σ_y + θHα₁) − ρI₁ (plus the Kinf term if used). It did not.
- **Fixed** in `SRC/material/nD/UWmaterials/DruckerPrager.cpp` (`+` in the `mBeta_n1` update), gate
  `tests/test_drucker_prager_kinematic.py`. A database saved by an older engine with H ≠ 0 and θ < 1
  still carries the wrong back stress. The MPM host warns when it restores one (pack version below 11,
  #1503); a finite-element run gets no warning. Run it again from the start.
- **Not fixed:** `SRC/material/nD/DruckerPragerThermal.cpp` (classic Tcl only) is a copy of the same
  return map with the same minus. It also keeps the dead tension-cutoff arm of the ADR-95 quirk.
- **On an older engine:** use θ = 1, or another material (`LadrunoJ2`) if the Bauschinger effect
  matters.
