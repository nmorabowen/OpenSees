---
wp: WP-1264
title: "An active-set search that tests the failure return against the cap but not against the shear surface stops dense dilatant soil below failure (LadrunoHS)"
date: 2026-12-23
status: "fixed (WP-1264); the T5 strip of #1264 reaches its limit load; two rare cases are left"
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
- **Left on purpose:** with c = 0 (none seen above 0.5 kPa) none of the active sets that the kernel tries closes in some
  steps. At the tension cut the floor p_min makes sin psi_m of the shear rule smaller than sin psi, so the shear branch
  ends at the cut, and the mean corner, which flows with sin psi on the failure line, refuses that point. An admissible
  return exists: shear surface and failure line active together, just above the cut. The kernel does not have it. The old
  failure return stays there as a last resort (owner decision, 2026-12-23).
- **Not only near the apex:** the first text of this entry said so. The step only has to END at the cut. From 50 kPa
  isotropic (42/21/0, nu 0.45) a step of 2e-4 returns p = 7.7 kPa; in 1000 parts with the stiffness held it ends at
  0.1 kPa. Random steps of up to 1e-3 from 20 to 800 kPa: 1 in 1000 ends like this, half of them more than 10 kPa off. A
  count that skips trials below the cut, as the design of WP-1264 did, does not see it. The failure + cap corner has no shear test either and gives the
  same kind of point: about 5 in a million steps of up to 1e-3, 4 in 10,000 of up to 2e-2, there hundreds of kPa off.
- **Name the reference path:** an error "against small steps" depends on whether the small steps update the elastic
  stiffness. The two paths can end 10 kPa and more apart, and a return that is exact for the one is not for the other.
- **Order matters:** the last resort must come after every other block that can still return from the committed state. In
  front of the hand-over to the mean cut (WP-1368) it won over a valid return there, and with `-contractancy liDafalias`
  the stress jumped by 170 kPa between two neighbouring strains. It must also respect that block's limit on p.
- **Generalises to:** any multisurface return map that tries the active sets in order. A test on the final regime or an
  FD tangent does not see it: the wrong return has a consistent tangent of its own. Check the yield functions of the
  returned state, or scan sigma(eps) along a strain direction and look for jumps at each change of regime.
- Gates: `tests/ladruno_hs_kernel_check.cpp` (exit 64), `tests/test_wp1264_hs_dense_cap_return.py` (the order: the two
  `keeps_the_failure_return_for_last` tests).
