---
wp: WP-323
title: "LadrunoHSSmall small cycles after a surcharge ran at Gur: a strain history measured by its norm forgets its direction"
pr: "#1476"
date: 2026-12-23
status: "fixed-by WP-323; the first push after a surcharge stays soft (published rule)"
---
### LadrunoHSSmall small cycles after a surcharge run at Gur: a strain history measured by its norm forgets its direction

- **Bites:** `LadrunoHSSmall` (and `-smallStrain`) in any stage that shears in another direction than the static
  stage before it: an earthquake or load cycles after a surcharge, a cut after a fill. rc 0, no message.
- **Seen:** shear loops of 1e-5 on a K0 point after 0 / 10 / 20 / 50 kPa: G/G0 = 0.963 / 0.617 / 0.412 / 0.333
  (G0 = 3 Gur). A strip footing with load cycles after 50 kPa stopped in its first load leg: G_sec also jumped with
  the direction of the increment (497 of 500 random states), and Newton went into a 2-cycle.
- **Why:** the overlay took gamma = sqrt(2 H:H), the size of the whole history tensor. The published measure projects
  H on the strain increment (Benz 2007, Eq. 6.7; PLAXIS Material Models 2026.1, Eq. 7-4, p. 85). On a proportional
  path both are equal, and every earlier test of the overlay was proportional or started from H = 0.
- **Fix (WP-323):** the history is read in the principal axes of the increment. G is then continuous in the
  direction, except for the small step below.
- **What stays:**
  - The first push after a large static stage is still soft: 0.359 G0 at 1e-5 after 50 kPa, 0.333 after 100 kPa. The
    published rule has no limit on the history. `resetSmallStrain` at the new stage starts again at G0 and is then
    stiffer than PLAXIS without its reset option.
  - The slope of G with the direction is about |H| / gamma07. After a large static strain plain Newton can stop at the
    first step of the next stage, also with halved steps. Use `NewtonLineSearch` with step halving, or the reset.
  - Plain Newton can also stop at the first unloading step of a load cycle, with or without a surcharge: the first
    iterate uses the soft loading tangent and overshoots. In the footing deck this happened in 5 of 9 surcharges
    without a retry (plain LadrunoHS: none), with a line search in 1, with step halving in none. A run that passes
    with plain Newton can fail after a change of 1e-6 in a stiffness, so gate such a deck with the line search.
  - G_sec keeps a step of 0.002 to 0.016 G0 where a principal value of the increment passes zero: the reset takes
    H_aa out of the volumetric blend term at once. The strain measure then steps by up to 1.4e-4 |deps_v| |H_aa| / |de|,
    so the step grows with the history.
  - `smallStrainState`, `currentStiffness` and the G responses show the norm of H, for want of an increment. After a
    surcharge they can show Gur while the next cycle sees 0.96 G0.
- **Tried and rejected:** the projection in the stiffness only, with the rejoin test still on the norm. Constant loops
  pass, growing loops fail (0.333 to 0.894 G0 for 0.954): the rejoin fires at once and puts the static strain back.
- **Rule:** test a small-strain overlay on a path that turns: a static strain in one direction, then loops in another.
  Proportional tests cannot see the measure. Then check that G is continuous in the direction of the increment.
- **Gates:** `tests/test_wp323_hssmall_surcharge.py` (engine), `tests/test_wp323_hssmall_axis_history_cpp.py` (loops,
  Benz's listing, energy, continuity, tangent).
- **Generalises to:** any law with a scalar measure of a tensor memory (back-strain, back-stress, fabric): a norm is
  right only while loading keeps its direction.
