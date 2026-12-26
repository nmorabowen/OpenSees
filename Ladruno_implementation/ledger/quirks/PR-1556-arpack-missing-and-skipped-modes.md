---
wp: PR-1556
title: "ARPACK can return fewer modes than requested, and can skip a repeated one"
date: 2026-12-25
---
### ARPACK can return fewer modes than requested, and can skip a repeated one

- **Bites:** `info` 1 or 3 with `iparam(5) < nev` is not success. `dseupd` fills only the converged slots, and the rest is
  leftover memory. `eigen` returned it until #1555.
- **Why:** with `tol = 0` and `ncv = 2*nev`, a repeated eigenvalue can stall at 2-4 machine epsilons for ever.
- **Fix:** solve again in a larger space, where the stall is rare. Do not loosen `tol`: that skips copies much more often.
- **No space size is safe from skipping a mode**, and the rate does not fall steadily with size: 12 identical columns, 30
  modes, `-fullGenLapack` as reference: 1.3 % wrong with 61 vectors, 8.1 % with 76, 3.5 % with 90. `info = 0` does not
  prove that every copy of a repeated mode was found.
- **So** `eigen` searches the space beside the modes found, after the first solve and after a retry (#1557). That is a
  search, not a proof; `-noSkipCheck` turns it off, and `-findLargest` does not have it.
