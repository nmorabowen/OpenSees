---
wp: PR-1556
title: "ARPACK can return fewer modes than requested, and can skip a repeated one"
date: 2026-12-25
---
### ARPACK can return fewer modes than requested, and can skip a repeated one

- **Bites:** `info` 1 or 3 with `iparam(5) < nev` is not success. `dseupd` fills only the converged slots, and the rest is
  leftover memory. `eigen` returned it until #1555.
- **Why:** with `tol = 0` and `ncv = 2*nev`, a repeated eigenvalue can stall at 2-4 machine epsilons for ever.
- **Fix:** solve again in a larger space. Do not loosen `tol` and do not retry at the same `ncv`: both can skip a copy.
- **Still open:** `info = 0` does not prove that every copy of a repeated mode was found. Compare with `-fullGenLapack` on
  small models, and check that the X and Y modes of a symmetric building come in pairs.
