---
wp: WP-260s
title: "WP-260s — native plane-stress view of ASDConcrete3D -implex (-nativePlaneStress, opt-in)"
date: 2026-12-25
status: "draft"
pr: "#1538"
section: "table"
class_tags: ["ND_TAG_LadrunoASDConcretePS=33033"]
banner: "ASDConcrete3D — -implex -nativePlaneStress, plane stress without iterations (WP-260s)"
---
| **WP-260s — native plane stress for `ASDConcrete3D -implex`, opt-in** — `-nativePlaneStress` makes `getCopy("PlaneStress")` return `LadrunoASDConcretePS` in place of the generic `PlaneStressMaterial` wrapper. Under `-implex` the law is affine inside a step and the axes of the split are in the plane or normal to it, so the out-of-plane condensation has a closed form; and only 1 + 2 n of the crack planes can be reached. Same law: it matches the 3D law iterated to round-off within 1e-12 ft and 1e-12 E, except where the 3D law follows the sign of a round-off: a principal stress of zero (here the Heaviside value 1/2, so the stiffness does not depend on the axes), two equal ones, and the switch of `-shearRetention` (#1543). Laws and parameters are shared between points, 632 bytes per point. Stand-alone, 67,200 points, 62 % cracked: 11.5 -> 0.9 µs per point and step. A layered-shell wall (`d6a`, `d6b`) takes 52-58 % less time per step at 1 thread and 38-41 % less at 8, same iterations; a building of 21,234 shells 37-38 % less at 1 thread and 22-25 % less at 16, with displacements within 2.6e-6 of the wrapper (which is within 3.6e-6 of itself). `-avg` outputs and inclined planes in `crackInfo` are refused. Note: `260s_asd_plane_stress_kernel.md` | nD material (view of `ASDConcrete3D`) | `ND_TAG_LadrunoASDConcretePS` 33033 | `SRC/material/nD/LadrunoASDConcretePS.{h,cpp}`, `SRC/material/nD/LadrunoASDConcretePSKernel.h` | draft | #1538 |
