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
- **Fix:** the law keeps the temperature of its committed stress. At another temperature a strain change below
  `DBL_EPSILON` computes the stress again at the committed strain, and is no reversal of the load.
- **Not that way:** computing it with every strain change, however small, was tried first. A round-off of 1e-20 then
  turned `Tloading`, and with isotropic hardening (a1 to a4) the next step raised the yield stress: a bar with one
  step that held its load came to 2.65 times the yield strain instead of 3. Keep the threshold, as `Steel01` has it.
  Increments below it do not get lost: they are measured from the last strain that counted, so they add up.
- **Measured:** without heat the law gives the bits of the old one (and the numbers of `Steel01`). 2480 states of
  `dispBeamColumnThermal`, cold and in fires, are the same bits as before. They differ where a fibre keeps its strain
  while the temperature changes, such as a bar whose end is led: 9 % of the yield stress was missing there.
- **Seen from outside:** the section forces balance, so no test of equilibrium finds it. Compare a displacement.
- **Not fixed:** `SteelECThermal` has the same kind of test and the same wrong deflection (2-D cantilever, ratio 1.000
  at 400 degrees). `StainlessECThermal` has the same line; not run. `Steel02Thermal` is right.
- **Not fixed:** `Steel01Thermal` is incremental once the modulus is back at its cold value. A cantilever heated to 400
  and cooled to 100 degrees keeps a part of the softening that depends on the last step: 1.111 times its first
  deflection with steps of 100 degrees, 1.053 with 50, 1.026 with 25, 1.010 with 10. The factor is E(20) / E(100 +
  step). The displacement-based element does the same.
- **Not fixed, `Steel01` too:** with isotropic hardening, even one or two steps that hold the load can still be taken
  for reversals, once the noise of the strain is above `DBL_EPSILON` (8 % of the yield stress in one fibre, 1.8 % of
  the plastic moment in the member).
- **`reset` kept the heat (fixed):** `revertToStart` left `E0` and `Cmodulus` at the last temperature, so the plastic
  strain of the next fire was computed with the wrong modulus: 0.80 of the right deflection at 300 degrees, with
  `analyze` = 0, also in `dispBeamColumnThermal`. `FiberSection2dThermal`, `FiberSection3dThermal` and
  `FiberSectionGJThermal` kept the thermal strain or the temperature of their fibres too, and a force-based member then
  did not converge in the first step. Law and sections are now cold again, as the constructor leaves them.
- **Rule:** "the strain has not changed" is no reason to keep a stress that also depends on the temperature, and a new
  temperature is no reason to take a round-off for a change of the strain.
