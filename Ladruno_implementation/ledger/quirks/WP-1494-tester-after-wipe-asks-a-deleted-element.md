---
wp: WP-1494
title: "testUniaxialMaterial or NDTest crashes after wipe: the material asks a deleted element for its size"
date: 2027-01-01
pr: "#PRNUM"
---
### The tester of a material crashes the process after `wipe`, and works in a fresh one

- **Bites (until WP-1494):** run any analysis, `wipe` or `remove element`, define `ASDSteel1D`, `ASDConcrete1D` or
  `ASDConcrete3D`, then `setStrain` or `NDTest('SetStrain', ...)`. The process ends with an access violation. So a
  script or a test file that tries several materials in one process fails, and each of its parts works alone.
- **Why.** These materials read the size of their element through `ops_TheActiveElement` on their first trial. It is set by
  the loop over the elements and by the constructor of `Element`, and nothing reset it when the element was deleted.
- **Now** `~Element()` clears it, and a tester after `wipe` gives what it gives in a fresh process: no element, so
  the size that was given to the material, or its default. With elements in the model a tester still takes the size of the
  element that was updated last. To test a softening law on its own, do it before the elements are there.
