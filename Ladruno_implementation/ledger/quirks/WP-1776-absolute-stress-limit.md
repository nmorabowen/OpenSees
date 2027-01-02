---
wp: WP-1776
title: "LadrunoRCConcrete in Pa cracked in plain compression: a stress limit that is a bare number"
date: 2027-01-01
---
### LadrunoRCConcrete gives another answer in Pa than in MPa

- **Bites:** the same concrete, without any option that is tied to MPa, cracks under plain compression when the model is in
  pascals. Measured on random laws: up to 34.8 ft apart from the same run in MPa (#1775).
- **Why:** the law takes a principal stress below `STRESS_TOL = 1e-9` as zero. That is a number in the units of the model. In MPa
  it is far above round-off. In Pa the round-off of a stress is about 1e-9 itself, so the zero lateral stress of a
  compressed point counts as tension, and the Lubliner measure then adds the large compression to it.
- **Fix (WP-1776):** `tensileGate` = 1e-9 max(1, 0.1 ft). It is the same number for ft up to 10 in the units of the model, so nothing moves for
  normal concretes in MPa, ksi and GPa. Above that (psi, kPa, Pa, and ft above 10 MPa) it is 1e-10 ft. In Pa the runs now agree
  with MPa within 1.6e-12 ft.
- **Still there:** `YTOL = 1e-12`, the floor of the curves, is a bare number too. In kPa and under `-implex`, 31 of 4000 random laws in equal
  biaxial compression got a false damage in the extrapolated trial, up to 1.5 ft; none of 4000 in MPa or Pa. The points of
  `-nativePlaneStress` do not have it. `LadrunoConcrete3D` has a fault of the same kind (#1774).
- **Rule:** a tolerance on a stress is a fraction of a strength. Test a material in MPa and in Pa, not only in one of them.
