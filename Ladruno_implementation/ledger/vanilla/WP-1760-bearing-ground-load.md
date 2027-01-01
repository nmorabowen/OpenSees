---
wp: WP-1760
title: "Bearings and the crossed truss get the ground load of their own mass"
date: 2027-01-01
pr: "#1766"
files: ["`SRC/element/HUelements/MultipleShearSpring.{h,cpp}`", "`SRC/element/HUelements/MultipleNormalSpring.{h,cpp}`", "`SRC/element/HUelements/KikuchiBearing.{h,cpp}`", "`SRC/element/frictionBearing/FPBearingPTV.{h,cpp}`", "`SRC/element/HUelements/YamamotoBiaxialHDR.{h,cpp}`", "`SRC/element/truss/N4BiaxialTruss.cpp`"]
table: "upstreamable"
---
| `SRC/element/HUelements/MultipleShearSpring.{h,cpp}` | `// Ladruno #1760` **Each element got the ground load of all elements of its class, with return code 0.** `theLoad`, where `addInertiaLoadToUnbalance()` puts `-M R a` under `UniformExcitation`, was a static member. `zeroLoad` runs for all elements first, then every element adds its load and subtracts the sum: three equal bearings moved three times as far. Now a member of each element, as in the other bearings. One element alone with `-mass` was right. Test: `tests/test_wp1760_bearing_ground_load.py`. **Upstreamable.** | [#1766](https://github.com/nmorabowen/OpenSees/pull/1766) |
| `SRC/element/HUelements/MultipleNormalSpring.{h,cpp}` | The same fault and repair. **Upstreamable.** | [#1766](https://github.com/nmorabowen/OpenSees/pull/1766) |
| `SRC/element/HUelements/KikuchiBearing.{h,cpp}` | The same fault and repair. **Upstreamable.** | [#1766](https://github.com/nmorabowen/OpenSees/pull/1766) |
| `SRC/element/frictionBearing/FPBearingPTV.{h,cpp}` | The same fault and repair. **Upstreamable.** | [#1766](https://github.com/nmorabowen/OpenSees/pull/1766) |
| `SRC/element/HUelements/YamamotoBiaxialHDR.{h,cpp}` | The same fault and repair. Also: `getMass`, `addInertiaLoadToUnbalance` and `getResistingForceIncInertia` put the half of the mass that belongs to the second node on entries 3 to 5, the rotations of the first node, instead of 6 to 8. So the second node had no mass from `-mass`, in one element too. **Upstreamable.** | [#1766](https://github.com/nmorabowen/OpenSees/pull/1766) |
| `SRC/element/truss/N4BiaxialTruss.cpp` | `// Ladruno #1761`: `addInertiaLoadToUnbalance` used `0.25*rho*L` for each node, `getMass` and `getResistingForceIncInertia` use `0.5*rho*L`; the element got half of its ground load. Now 0.5 in the three. **Upstreamable.** | [#1766](https://github.com/nmorabowen/OpenSees/pull/1766) |
