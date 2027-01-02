---
wp: WP-1776
title: "LadrunoRCConcrete cracks in plain compression: a tensile limit below round-off in Pa, and below the rest of the search in every unit"
pr: "#1783"
date: 2027-01-01
---
### LadrunoRCConcrete cracks a compressed point falsely: in Pa always, in MPa through the search for the strain across

- **Bites:** the same concrete, without any option that is tied to MPa, cracks under plain compression when the model is in
  pascals. Measured on random laws: up to 34.8 ft apart from the same run in MPa (#1775).
- **Why:** the law takes a principal stress below `STRESS_TOL = 1e-9` as zero. That is a number in the units of the model. In MPa
  it is far above round-off. In Pa the round-off of a stress is about 1e-9 itself, so the zero lateral stress of a
  compressed point counts as tension, and the Lubliner measure then adds the large compression to it.
- **Fix (WP-1776):** `tensileGate` = 1e-9 max(1, 0.1 ft). It is the same number for ft up to 10 in the units of the model, so nothing moves for
  normal concretes in MPa, ksi and GPa. Above that (psi, kPa, Pa, and ft above 10 MPa) it is 1e-10 ft. In Pa the runs now agree
  with MPa within 1.6e-12 ft.
- **Still there, in MPa too (not repaired: it moves today's MPa results, so it is the owner's decision).** The search for the strain across
  (`condenseSigma33`) accepts a stress across of 1e-10 max(1, |sigma|). The limit, 1e-9 max(1, 0.1 ft), is smaller as soon as the compression
  is above about 10 MPa, and the rest is divided by 1 - damage. So a `PlaneStress` or `PlateFiber` point that is only compressed can get a tensile
  threshold and tensile damage. Random laws in pure compression: none when the search starts where a single point leaves it, but 393 of
  400 in MPa, 338 of them past the peak of the curve, when it starts 6e-14 of strain away from the root, as after the iterations of an element. Loads moved by 1.6 %
  (wall, test on 1 N, `-implex`) and 2.9 % (panel in cyclic shear, `-implex`). With the limit at 1e-6 in a test build the same runs agree with the
  plane form within 1.3e-7 and 3.0e-8. `-nativePlaneStress` does not have the fault. The cure for the other views is a limit above
  the accepted rest over 1 - damage, or a search that is tighter.
- **Under `-implex` it is hidden.** A false threshold below ft changes neither the stress nor the damage of its step. It only changes the
  extrapolation of the next ones. Sign: `implexError` jumps at a point that has not cracked. A test that compares stresses on equal strains, or only
  commits, cannot see it; a slab bent both ways, run with two tolerances, can (`test_a_slab_gives_one_answer_for_every_tolerance_and_tangent`).
- **Still there:** `YTOL = 1e-12`, the floor of the curves, is a bare number too. In kPa and under `-implex`, 31 of 4000 random laws in equal
  biaxial compression got a false damage in the extrapolated trial, up to 1.5 ft; none of 4000 in MPa or Pa. The points of
  `-nativePlaneStress` do not have it. `LadrunoConcrete3D` has a fault of the same kind (#1774).
- **Rule:** a tolerance on a stress is a fraction of a strength, and a limit that decides "this is zero" is larger than what the solver before it
  leaves. Test a material in MPa and in Pa, not only in one of them.
