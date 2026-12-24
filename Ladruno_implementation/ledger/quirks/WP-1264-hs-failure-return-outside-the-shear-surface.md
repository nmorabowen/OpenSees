---
wp: WP-1264
title: "An active-set search that tests the failure return against the cap but not against the shear surface stops dense dilatant soil below failure (LadrunoHS)"
date: 2026-12-23
status: "fixed (WP-1264); #1264 stays open until its T5 strip legs are re-run"
---
### A failure return that is not tested against the shear surface stops dense dilatant soil below failure
- **Bites:** LadrunoHS / LadrunoHSSmall before WP-1264, cap on, psi > 0, mostly phi of 40 and more. Load control: a
  drained triaxial brick (100 kPa, 300 fixed steps to 5 %) stops at 0.75 to 0.82 of the strength. Strain control: rc 0
  and q up to 9 % (42/12/1) and 11 % (45/15/2) too high on the same path; 13 to 16 % on four single steps.
- **Misread as:** a Newton or step-control wall. A smaller step is no cure: 42/12/1 completes in 100 steps, stops in 300
  and stops later in 1000. `-substep` does not cure it either. The stress itself is wrong and jumps between
  neighbouring strains (19 kPa in sigma_1 at one switch), so there may be no equilibrium to find.
- **Why:** the search tried shear, then failure, then the corners. The failure return was accepted if it fitted the cap.
  Without a cap the missing test costs nothing: on the failure line the shear flow ends at sin psi, so exactly one of
  the two returns exists. With the cap and psi > 0 the failure point has the lower p. The shear root can then violate
  the cap while the failure point fits it, outside the shear surface. The right return is the shear + cap corner.
- **What is right:** test a return against EVERY surface that is not active in it. WP-1264 asks
  Phi_s(p2, q2) <= gamma_p + dgamma_2 + 1e-9. The slack is a strain: gamma_p is 0 in a virgin state, so a relative slack
  means nothing. At the switch the two returns coincide, so the stress is continuous.
- **Left on purpose:** near the floored apex the floor on p lowers sin psi_m below sin psi on the failure line. The two
  returns no longer meet and some steps have no admissible return. The old failure return stays there as a last resort
  (owner decision, 2026-12-23).
- **Generalises to:** any multisurface return map that tries the active sets in order. A test on the final regime or an
  FD tangent does not see it: the wrong return has a consistent tangent of its own. Check the yield functions of the
  returned state, or scan sigma(eps) along a strain direction and look for jumps at each change of regime.
- Gates: `tests/ladruno_hs_kernel_check.cpp` (exit 64), `tests/test_wp1264_hs_dense_cap_return.py`.
