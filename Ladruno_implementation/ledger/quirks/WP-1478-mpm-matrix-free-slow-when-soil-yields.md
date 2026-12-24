---
wp: WP-1478
title: "Matrix-free MPM is several times slower per iteration once the soil yields"
pr: "#PRNUM"
date: 2026-12-23
status: "fixed-by WP-1478"
---
### `mpm -matrixFree` gets several times slower per Krylov iteration when the soil yields, with the same Newton counts

- **Bites:** matrix-free implicit and quasi-static MPM (WP-298) before WP-1478, on any material. `LadrunoJ2`
  slopes hit it on every yielding step, because its stress update also runs on one thread there.
- **How it looks:** `mpm info mfFdFallbacks` grows by one per step, and `mfResEvals` grows with
  `mfKrylovIters` instead of `mfNewtonIters`. The answer is right. `-jvp tangent` does not help.
- **Where:** the stagnation guard in `advanceMatrixFree` read two slow Newton contractions as proof of an
  inexact tangent. Plastic flow that spreads contracts just as slowly with an exact one.
- **The guard is needed, so do not remove it:** with it switched off, `LadrunoSANISAND` (ModifiedEuler)
  took 57 to 321, 59 to 902 and 91 to 1366 Newton iterations on three small decks, and up to 17 cuts
  where it had 1 to 3. Slowness is not evidence; the error of the product along the Newton direction is.
- **Workaround/status:** **fixed** by WP-1478. On an older build there is no option that avoids it.
  Gate: `tests/test_ladruno_mpm_matrixfree.py -k wp1478`.
