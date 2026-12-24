---
wp: WP-323
title: "LadrunoHSSmall small cycles after a surcharge ran at Gur: a strain history measured by its norm forgets its direction"
pr: "#1476"
date: 2026-12-23
status: "fixed-by WP-323 for load cycles at a constant static stress; shaking after a surcharge still needs resetSmallStrain, strong shaking depends on the time step, known limits under What stays"
---
### LadrunoHSSmall small cycles after a surcharge run at Gur: a strain history measured by its norm forgets its direction

- **Bites:** `LadrunoHSSmall` (and `-smallStrain`) in any stage that shears in another direction than the static
  stage before it: an earthquake or load cycles after a surcharge, a cut after a fill. rc 0, no message.
- **Seen:** shear loops of 1e-5 on a K0 point after 0 / 10 / 20 / 50 kPa: G/G0 = 0.963 / 0.617 / 0.412 / 0.333
  (G0 = 3 Gur). A strip footing with load cycles after 50 kPa stopped in its first load leg: G_sec also jumped with
  the direction of the increment (497 of 500 random states), and Newton went into a 2-cycle.
- **Why:** the overlay took gamma = sqrt(2 H:H), the size of the whole history tensor. The published measure projects
  H on the strain increment (Benz 2007, Eq. 6.7; PLAXIS Material Models 2026.1, Eq. 7-4, p. 85). On a proportional
  path both are equal. The earlier tests that turned the direction compared the kernel only with itself.
- **Fix (WP-323):** the history is read in the principal axes of the increment. G is then continuous in the
  direction, except (a) for a step where a principal value of the increment passes zero and (b) for a jump where two
  principal values are equal (both below).
- **What stays:**
  - The first push after a large static stage is still soft: 0.359 G0 at 1e-5 after 50 kPa, 0.333 after 100 kPa. The
    published rule has no limit on the history. `resetSmallStrain` at the new stage starts again at G0 and is then
    stiffer than PLAXIS without its reset option.
  - **Shaking after a surcharge needs `resetSmallStrain` first.** In a shaken column the static strain comes back into
    the history through the vertical vibration, more often with a smaller step. At a fine step the column answers almost
    like plain LadrunoHS, in every period: 12 m column after 100 kPa, 0.02 g at 1.5 Hz, dt = 0.005/64 s, half the range
    of the drift in periods 1 / 2 / 3: LadrunoHS 1.55 / 1.29 / 1.26 mm, LadrunoHSSmall 1.50 / 1.22 / 1.16 mm, with the
    reset 0.39 / 0.35 / 0.32 mm. The cause is that a reversal clears the whole row and column of H, which is
    LadrunoHS's own. With Benz's off-diagonal terms kept the range is 0.70 / 0.36 / 0.32 mm, but the column drifts to
    one side by an amount that changes with the step, so that form is not used. The rejoin plays no part: without it
    the numbers are the same. 10 m column after 100 kPa, 0.1 g at 2 Hz: the peak drift is 2.61 mm at dt 0.005 and 3.38 mm at
    dt/16, and later periods stay soft at dt/16; with `resetSmallStrain` 1.23 mm at both. Without vertical inertia the
    later periods do not depend on the step. Refine the step of a run without the reset.
  - **Strong shaking depends on the time step, also without a surcharge and with the reset.** The 12 m column without a
    surcharge at 0.12 g: half the range of the drift in period 3 is 6.64 / 6.97 / 8.07 / 8.54 / 8.72 mm at dt 0.005 s
    divided by 1 / 4 / 16 / 64 / 256 (before WP-323: lost, 6.97, 7.07, 7.14, 7.37). The peak moves by 4 %. At 0.02 g
    nothing moves. Numerical damping and mass in x only do not cure it. With the vertical motion held after the
    static stages all steps agree within 0.1 %; that is a constant-volume column, so level ground only.
  - `-implex` clears the static strain at another moment than the implicit form: the dropped correction of the last
    static step stretches the soil by about 1e-10 in the first dynamic steps, and that is a reversal. In the column
    test the peak misses the implicit one by 19 and 27 % after 100 and 200 kPa at dt 0.005, by 1 and 47 % at dt/2,
    by 10 and 5 % at dt/16. With the reset it stays within 4 %. A known limit, printed by the test and not gated.
  - The slope of G with the direction is about |H| / gamma07. After a large static strain plain Newton can stop at the
    first step of the next stage, also with halved steps. Use `NewtonLineSearch` with step halving, or the reset.
  - Plain Newton can also stop at the first unloading step of a load cycle, with or without a surcharge: the first
    iterate uses the soft loading tangent and overshoots. In the footing deck this happened in 5 of 9 surcharges
    without a retry (plain LadrunoHS: none), with a line search in 1, with step halving in none. The reset is no remedy
    for this stop: with it plain Newton still stops in 3 of 9, at 10 kPa only because of it. A run that passes
    with plain Newton can fail after a change of 1e-6 in a stiffness, so gate such a deck with the line search.
  - The line search with 25 iterations and 6 halvings is enough on the 2D decks, not on every 3D deck: a block of 72
    `LadrunoBrick` with a released face and load cycles is lost after 10, 20, 30 and 40 kPa (before WP-323 after every
    surcharge from 0 to 120 kPa). Halving cannot cure it, because G depends on the direction of the increment only.
    60 iterations still lose 20 and 30 kPa, `KrylovNewton` 20 kPa; with the reset at the new stage none is lost.
  - (a) G_sec keeps a step where a principal value of the increment passes zero: the reset takes the row and column of
    H out of the volumetric blend term at once. The strain measure steps by at most
    1.42e-4 |deps_v| sqrt(H_aa^2 + 2 sum_b H_ab^2) / |de|, and random states reach this bound. The step grows with the
    history and with the volume change: after an oedometric strain of 5e-3 the largest step on 300 circles of
    increments was 0.002 / 0.007 / 0.04 / 0.17 G0 at |deps_v| / |de| = 3 / 10 / 30 / 100, after 1e-3 0.0003 / 0.001 /
    0.009 / 0.03. The jump test does not cover it: its 3D increments keep the volume.
  - (b) With two equal principal values the increment has no unique axes, and a history in their plane is read in axes
    that the mesh or round-off chooses. In 3D this is a uniform vertical surcharge or fill after a horizontal strain or
    shear: after a lateral strain of 3e-4 G is 0.735 to 0.998 G0, chosen by a perturbation of 1e-10. One brick turned
    by 0 to 45 degrees about the vertical gives 4.73 to 6.19 kPa for the same strain (before WP-323 3.93 to 6.19).
    Benz's listing has it too. Plane strain is not affected. Send the reset before such a stage.
  - `smallStrainState`, `currentStiffness` and the G responses show the norm of H, for want of an increment. After a
    surcharge they can show Gur while the next cycle sees 0.96 G0.
- **Tried and rejected:** the projection in the stiffness only, with the rejoin test still on the norm. Constant loops
  pass, growing loops fail (0.333 to 0.894 G0 for 0.954): the rejoin fires at once and puts the static strain back.
- **Rule:** test a small-strain overlay on a shaken column at three time steps as well, against plain HS and a run with
  the reset; loops at a constant static stress cannot see this. And test it on a path that turns: a static strain in one direction, then loops in another.
  Proportional tests cannot see the measure. Then check that G is continuous in the direction of the increment.
- **Gates:** `tests/test_wp323_hssmall_surcharge.py` (engine), `tests/test_wp323_hssmall_axis_history_cpp.py` (loops,
  Benz's listing, energy, continuity, mesh axes and equal principal values, tangent).
- **Generalises to:** any law with a scalar measure of a tensor memory (back-strain, back-stress, fabric): a norm is
  right only while loading keeps its direction.
