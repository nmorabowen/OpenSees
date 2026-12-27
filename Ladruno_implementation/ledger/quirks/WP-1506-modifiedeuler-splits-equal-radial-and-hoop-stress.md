---
wp: WP-1506
title: "SANISAND IntScheme 1 makes the radial and hoop stresses differ on a path where the strains are equal"
date: 2026-12-25
status: "open"
---
### SANISAND `IntScheme 1` makes the radial and hoop stresses differ on a path where the strains are equal

- **Bites:** `LadrunoSANISAND` with `IntScheme 1` (ModifiedEuler) on a triaxial path, two equal normal strains and no
  shear. The two stresses must stay equal; they do not. No message. Same bits in the 3D and the axisymmetric views.
- **Seen (WP-1506):** the path of `tests/ladruno_sanisand_axisymmetric_check.cpp` with rr = tt and no shear: the
  difference is 1e-13 kPa at the end of the elastic stage, 1.2e-5 after one plastic step, 0.03 after 6, and 31 kPa
  (on an axial stress of 780) 20 steps after a reversal. Monotonic loading stays near 0.04 kPa.
- **`IntScheme 129` (SAS-ME) keeps it at the size of its own tolerance:** below 3e-13 kPa on that path; on a
  triaxial cell under loads (100 kPa, q to 60 kPa) round-off grows for some ten steps and stops at 0.01 kPa with
  TolR 1e-4, and at 1e-4 kPa with TolR 1e-6. `IntScheme 2` (Backward Euler): 1e-14 kPa throughout.
- **In 3D with free lateral nodes** the same cell loses its symmetry: from q = 14 kPa the two lateral displacements
  of a cube differ by 0.15 % and Newton slows down, then stalls (TanType 2, NormDispIncr 1e-9). Compare an
  axisymmetric cell with the applied stresses or with a strain-driven brick, not with a brick under the same loads.
- **Why:** not looked into. Round-off grows by about 1e8 in the first plastic step of ModifiedEuler.
- **Use:** `IntScheme 129` for cyclic work near an axis of symmetry.
