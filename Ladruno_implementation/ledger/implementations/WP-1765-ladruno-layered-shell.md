---
wp: WP-1765
title: "Section LadrunoLayeredShell: a strict layered shell with its concrete in one block (prototype)"
date: 2027-01-01
status: "draft"
section: "table"
class_tags: ["SEC_TAG_LadrunoLayeredShell=33002"]
banner: "section LadrunoLayeredShell — strict layered shell, concrete in one block (#1765)"
---
| **Section `LadrunoLayeredShell`** (#1765, prototype) — the line of `LayeredShell` with another name, for layers that have no stress across by construction: concrete (`PlateFromPlaneStress` over `ASDConcrete3D -implex -nativePlaneStress`), bars (`PlateRebar` over any uniaxial material), elastic (`PlateFromPlaneStress` over `ElasticIsotropic`). Anything else is refused with the layer and what to use; `LayeredShell` stays for it. The states of all concrete points are one block that `LadrunoASDConcretePSKernel.h` runs over, and, the law being affine in a step, its sums A, B, D are taken once per step. The bars are called directly. The initial tangent is that of virgin layers; answers after a revert or a restore stand before a new strain; a strain that is not a number is refused. `-implexClock` and `-implexControl` work, and the concrete layers share one clock. The kernel can take the driving strain of the damage and a law for the width of a crack by direction from outside (`Outside`), not used yet. 32 faults were planted in the section one at a time: 24 are seen by the tests with a model (one of them by a crash), 7 only by the ones that need `SectionTest` (#1764), and one by none (bars not reverted: every bar law at hand starts a trial from its committed state). | section | `SEC_TAG_LadrunoLayeredShell` 33002 | `SRC/material/section/LadrunoLayeredShell.{h,cpp}`, `SRC/material/section/LadrunoLayerKernel.h`, `SRC/material/nD/LadrunoPlateLayer.h`, `tests/test_ladruno_layered_shell.py`, `tests/ladruno_layered_shell_check.cpp` | draft | #1765 |
