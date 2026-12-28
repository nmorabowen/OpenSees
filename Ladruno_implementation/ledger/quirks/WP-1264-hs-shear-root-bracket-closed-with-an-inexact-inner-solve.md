---
wp: WP-1264
title: "A nested root search whose inner solve is not converged closes its bracket beside the root and gives up (LadrunoHS shear return)"
date: 2026-12-23
status: "fixed (WP-1264)"
---
### A nested root search whose inner solve is not converged closes its bracket beside the root
- **Bites:** the shear return of LadrunoHS solves for q, and inside it for p(q). On the kink of sin psi_m the inner solve
  falls back to bisection, and 35 iterations did not close it. The outer search then ended at |R1| of 1e-10 to 1e-12,
  above its 1e-13 test, and reported "no root". The step went to the failure return: 6 to 240 % off in sigma_1 on eight
  tested steps, rc 0. Rare: about 5 in 100,000 random large steps.
- **The trap in the fix:** to go on halving the CLOSED bracket with a better inner solve is not enough. That bracket was
  built with inexact p, so it need not hold the root: q stayed off by up to 1.6e-8 relative on one of the eight steps.
  Start again from the whole interval, where the sign change is known.
- **Do this:** converge the inner solve to well below the outer tolerance. Accept a looser residual only on a bracket
  that is closed. Count "no root" returns apart from "bracket held but not converged": the second is a solver failure,
  and the caller must not read it as "this regime is not active".
- **Left:** where the old search does pass its 1e-13 test, p can still carry the inner error (up to 1.5e-8 relative,
  4.4e-6 kPa, in 120 such states). Not touched, so that no other bit changes.
- Gates: `tests/ladruno_hs_kernel_check.cpp` (exit 64, leg h), `test_mirror_finishes_the_shear_root`.
