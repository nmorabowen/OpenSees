---
wp: WP-315
title: "A tolerance floor max(|sigma|, 1) is in the user's stress unit: a Pa-m model refuses what MPa accepts"
date: 2026-12-23
status: "fixed-by WP-315"
---
### A material refuses in Pa-m a step that the same model in MPa-mm accepts: `tol = 1e-9 * max(|sigma|, 1)`
- **Bites:** `LadrunoConcrete3D` PlaneStress under equal biaxial tension stopped at strain 1.24e-3 with
  "sigma_22 condensation did not converge" in Pa-m. MPa-mm, kPa-m, GPa-mm and psi-in ran to the end.
- **Why:** the floor `1` is 1 MPa in one model and 1 Pa in the other. It matters only where |sigma| is almost zero, here
  a tension-dead point (|sigma| ~ 1e-6 ft): in Pa the tolerance fell to ~3e-15 ft, below the round-off of sigma_22. The
  tangent d22 jumps from 1e-6 E to E across sigma_22 = 0, so the loop hopped across the kink until it ran out of passes.
  Big-number units are the ones that lose the floor, so a test in kPa or psi does not see it.
- **Rule:** floor a stress tolerance with a stress of the material (`ft`, `fc`), never with a number. Test one deck in
  N-mm and in N-m, on a path that ends with the stress near zero.
- **Still there, harmless (measured):** `(fc + 1)` in the kernel's lateral balance (`driveConfinedFiber`) and spectral
  gap, `(f + 1)` in `solveOmegaBracketed`. They only loosen for units far above MPa: 1.6e-7 MPa in GPa-mm.
