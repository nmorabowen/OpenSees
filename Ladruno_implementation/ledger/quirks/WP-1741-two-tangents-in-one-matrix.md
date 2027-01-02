---
wp: WP-1741
title: "getTangent() and getInitialTangent() of a law can be the same Matrix: read one before asking for the other"
date: 2027-01-01
pr: "#1747"
---
### A reference to `getTangent()` holds the elastic tangent after a call of `getInitialTangent()`

- **Bites:** C++ code that keeps `const Matrix &D = theMaterial->getTangent();` and then calls
  `theMaterial->getInitialTangent()`, for example to ask whether the tangent is still a good part of
  the elastic one. Many laws fill one static `Matrix` for both, so `D` is the elastic tangent from
  there on. Nothing crashes and nothing warns.
- **Which laws (by reading):** `J2ThreeDimensional`, `LadrunoJ2`, `LadrunoRCConcrete`,
  `LadrunoConcrete3D`, `MultiaxialCyclicPlasticity3D`, `CycLiqCP3D`, the multi-yield soils,
  `MaterialCMM`, the elastic 3D laws, and the wrappers that pass the call on (`InitStrain`,
  `InitStress`, `StagedStrain`, `MinMax`). `ASDConcrete3D` and `Parallel3D` have two matrices, so a
  test with `ASDConcrete3D` alone cannot find it.
- **What it did:** `PlateFiber` kept the start of its next trials from the wrong tangent. With
  `LadrunoConcrete3D` and shear across, 12 of 40 layer paths closed at a far zero, and 6 of 20
  single shells had a base force off by more than 20 % of the peak. It was found in the second
  review of WP-1741, before the merge.
- **Rule:** take the number you need from the first call, then make the second one. The same holds
  for two calls of `getStress()` on two copies of one class.
- **Test for it:** the same law inside `nDMaterial Parallel3D $tag $law -weights 1.0` has its own two
  matrices. Both have to give the same answer
  (`test_a_law_that_gives_both_tangents_in_one_matrix`).
