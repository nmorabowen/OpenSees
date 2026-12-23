---
wp: WP-310
title: "A cohesionless LadrunoHS (c = 0) in a PlaneStress view has no admissible stress but the apex: the condensed sigma_zz = 0 is a zero principal stress, and the Mohr-Coulomb cone with c = 0 allows no deviator on it, so the first step fails"
date: 2026-12-11
status: "open (rule for decks and tests; no defect: the material does what the cone allows; issue #1373 asks for a message)"
pr: "#1280"
---
### A PlaneStress view of a cohesionless LadrunoHS fails its first step, with or without -sig0
- **Bites:** `quad ... PlaneStress` (or any element that asks `getCopy("PlaneStress")`) on a LadrunoHS /
  LadrunoHSSmall with c = 0. The view condenses sigma_zz = 0. With c = 0 the Mohr-Coulomb cone has its apex
  at p = 0 and, through a zero principal stress, allows no in-plane compression: the condensed state is
  outside the cone and `analyze` returns -3 at step 0 ("Domain::update - domain failed in update"). Neither
  an isotropic 3D `-sig0` nor `-sigmat` helps (the tension cutoff acts on p; the cone apex stays at 0).
  Measured on WP-310 G10's build, one quad, eps_xx = -5e-5 k, eps_yy = 1.25e-5 k: LadrunoHS and
  LadrunoHSSmall with c 0 fail at step 0 in PlaneStress from a stress-free start, from `-sig0 100` and with
  `-sigmat 20 -sig0 50`, and pass in PlaneStrain; with c 25 both views pass, stress-free or from `-sig0 50`.
- **How it showed up:** WP-310 G10's `getCopy(type)` test, built first on the probe's set A (c 0, phi 35):
  PlaneStrain passed, PlaneStress failed at step 0 under `-smallStrainMeasure plaxis` AND under the
  default, from `-sig0 100` and from a stress-free start. The existing PlaneStress test of
  `tests/test_ladruno_hs_material.py` uses c 25, `-sigmat 20`, `-sig0 50`, `-OCR 1.2` and runs.
- **What is right:** a PlaneStress view of LadrunoHS needs cohesion (c > 0); for sand use PlaneStrain. A
  test of a view-independent property (a copy carrying an option) takes a cohesive set for the PlaneStress leg (G10 uses the material test's: c 25,
  `-sigmat 20`, `-sig0 50`, `-OCR 1.2`), never the cohesionless one.
- **Open:** whether the refusal should print a hint naming c = 0 in the PlaneStress view (it prints only
  the Domain failure today).
