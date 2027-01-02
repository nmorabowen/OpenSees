---
wp: WP-1754
title: "Steel01Thermal kept the stress of the last temperature where the strain had not changed"
date: 2027-01-01
---
### `Steel01Thermal`: a loaded member does not soften when it is heated, or a fire step fails however small it is

- **Bites:** a 2-D `forceBeamColumnThermal` cantilever with a constant tip load kept its deflection up to 400 degrees,
  with `analyze` = 0. The closed form P L^3 / (3 E(T) I) is 1.43 times larger there, and `dispBeamColumnThermal` gives
  that. In a yielded cantilever one step of the cooling (200 to 150 degrees) failed with `Newton`, in any cut of it,
  once the element refused sections that do not balance.
- **Why:** `setTrialStrain` skipped the calculation where the strain differed from the committed one by less than
  `DBL_EPSILON` but not by exactly zero, and returned the committed stress, which belongs to the old temperature. So
  the law had a jump of about 10 % at the committed strain. Either an iteration stopped on the wrong side of it, with
  section forces that balance and a wrong curvature, or Newton jumped over it for ever. In a force-based element
  under constant load the strains come back to the committed ones up to round-off, so this is the usual case there.
- **Fix:** the stress is computed for every strain change.
- **Seen from outside:** the section forces balance, so no test of equilibrium finds it. Compare a displacement.
- **Not fixed:** `SteelECThermal` has the same kind of test and the same wrong deflection (2-D cantilever, ratio 1.000
  at 400 degrees). `StainlessECThermal` has the same line; not run. `Steel02Thermal` is right.
- **Not fixed:** `Steel01Thermal` is incremental once the modulus is back at its cold value. A cantilever heated to 400
  and cooled to 100 degrees keeps 1.111 times its first deflection, in the displacement-based element too.
- **Rule:** "the strain has not changed" is no reason to keep a stress that also depends on the temperature.
