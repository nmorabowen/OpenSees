---
title: "WP-319 — MPM contact: the separating-direction normal"
program: "#1075 (MPM); fixes #1330, informs #1224"
status: "brief and gates registered 2026-12-23; Amendment 1 the same day, before any code; C5b (reported only) the same day, before any engine number under the new rule; Amendment 2 the same day: the engine's numbers; Amendment 3 the same day: Amendment 4 of the interface and gate N17, before any code; Amendment 4 the same day: the engine's numbers for N17; Amendment 5 on 2026-12-24: Amendment 5 of the interface and N17's graded rows, before any code; the same day: the engine's numbers for them (section 13); the same day, after an independent review and a design study: the limits of piles, corners, ledges and long particles corrected (section 14), no change of the rule; the owner's decision on C5 of 2026-12-25 in section 5"
---

# WP-319 — the contact normal

**Why.** K4″ takes the normal from the body with the larger mass gradient. At the leading corner of a sliding block
that gradient points along the slide, the node reads as an approaching wall, and the block stops. It does not need an
inclined surface. Slide over closed form on a flat slab, μ 0.3, 0.5 s: 1.002 with the slab top on a grid line, 0.007
with it half a cell higher, 0.009 with the block twice as dense. The same happens in 3D. C4 passed because it has the
one working configuration.

Tried and rejected, at 1 s on the V5 staircase (30°, μ 0): `G_A − G_B` 0.015, logistic regression 0.890, the better of
the two gradients 0.794. The direction that best separates the two bodies gave 0.907 there, and 0.97 to 1.00 on slopes
whose particles follow the surface.

**What to read.** The normative text is **Amendments 3 to 5 of `tests/mpm_contact_interface.md`** (A3.1 to A3.11, A4.1 to
A4.7, A5.1 to A5.6). This brief holds the reasons, the measurements, the gates and the list of files. Where the two
differ, the interface wins. Sections 10 to 13 are the newest part of the rule: a held component that is the contact normal,
gate N17, what the engine gives for it, and the same with particles of different size (section 12, on the engine in section
13). Section 14 says what the rule does not do: the limits as they were measured last. Read it before you model a pile.

## 1. The rule in short (rewritten by Amendment 1)

- At a pair node take the particles of each body that have weight there. The normal is the line between the closest
  points of the two convex hulls of their **centres**, in 2D and 3D (A3.2, A3.3).
- For equal round particles this is also the direction of the largest gap. For particles of different size or shape it
  is not, and nothing here claims that it is.
- Components held by `fix` are dropped from the **result**, which is then made a unit vector (A3.5). If the bodies are
  apart as seen along the held components, the node gets no normal at all (A4.2, A5.2, sections 10 and 12).
- When the hulls touch or overlap, the normal comes from the difference of the two gradients, each divided by its
  mass; failing that, from the two centroids; failing that, there is no normal and no correction (A3.4). Every use is
  counted.
- The gap uses the half-extent of an ellipse (ellipsoid) with the particle's half-lengths, measured along the closest-
  point line **before** the held components are dropped (A3.6).
- The result is the same, bit for bit, for any order of the entries and any thread count. Swapping the two body labels
  gives exactly `−n`.

## 2. Contact work

`contactWork` is computed from the trial relative velocity, so it grows with the time step: a block at rest reports
103, 47 and 23 J at dt, dt/2 and dt/4. It keeps its index, its definition and its value. The dissipated energy
`Ed = −Σ Δp·v̄` is new, with `v̄` the mean of the relative velocity at the start of the step and after the correction
(A3.7). It is appended to the tallies (16, 17) and to the global series.

## 3. Gates

Registered 2026-12-23. Amendment 1 rewrote the table in place: no band that existed is wider. "New" marks a row or a
part of a row that Amendment 1 added. Slide is measured over the closed form of a rigid block.

| Row | Gate |
|---|---|
| **N1 flat matrix** | Tilted gravity 30°, 0.5 s: slab offset {0, 0.25, 0.5, 0.75} h × density ratio {0.5, 1, 2} × μ {0, 0.3} × {gimp, bspline2}. Every case within 3 %. |
| **N2 slopes** | Particles that follow the surface, 1 s: 5°, 20°, 25°, 30°, 45°, μ {0, 0.3} where it slides. Within 3 %. h and h/2 at 30° (h/2 on gimp). |
| **N3 stick** | μ 0.7 at 30°, 1 s: slide ≤ 0.01 m. **And** the same deck with μ 0.3 slides, so the gate can fail. |
| **N4 curved** | A disc sliding without friction on a flat slab off the grid line, R/h = 4, and a disc rolling at μ 0.5 down 20° (closed form 2/3 g sinθ). Within 5 %. *New:* the rolling disc is gated at R/h = 16; the row named no resolution. At R/h 4 and 8 it misses, see section 5. |
| **N5 3D** | Block on slab, 0.4 s: aligned, raised h/2, twice as dense. *New:* a slab tilted about two axes (normal (1, 1, 2)), and bspline2 beside gimp for all four. Within 3 %. |
| **N6 corner** | Two blocks meeting corner to corner, and a block sliding off an edge: finite answers, momentum conserved to 1e-12 of Σ\|m v\|, no refusal. |
| **N7 registered rows** | C1 to C11 on their registered bands with the new rule. C0's vectors are regenerated by the oracle, because the rule changes; the C++ matches them to C0's 1e-12. *New C0 decks:* closest points on two crossing edges and inside a face (3D), unequal and anisotropic half-lengths, a deep overlap, and one that reaches the centroid fallback. |
| **N8 staircase** | The V5 deck as registered: reported. The remaining error is the deck's roughness, and the V5 follow-up deck uses surface-following particles. |
| **N9 work** | `EdCum` for a block at rest ≤ 1 % of the KE scale m g h; for the μ 0.3 slide within 3 % of the friction work. *Made precise:* the friction work is `∫ μ N ds` with N following the gravity ramp, over the measured slide of 1 s. |
| **N10 mutants** | `OLDNORMAL` (K4″ with A1.1's extents) turns N1, N2 and N5 red; the existing `NORMALFLIP` still turns its gates red. *New:* `NOFALLBACK` (every node that needs the fallback gets no normal) turns N12 red. |
| **N11 cost** | Time per step of the contact core against today's on the WP-253 contact deck; reported, and explained above 10 %. |
| **N12 deep overlap** *(new)* | Two blocks whose faces start 1 h inside each other, closing at 1 m/s: at 0.25 s they part with a relative speed in (0, 1] m/s and their faces overlap by at most 0.1 h; `nFallbackCum > 0`, momentum to 1e-12. 2D gimp and bspline2, 3D gimp. |
| **N13 particle shape** *(new)* | N1's deck with particles 0.05 × 0.1, 0.1 × 0.05, 0.025 × 0.05 on 0.1 × 0.05, and a block at 3 particles per cell on a slab at 2: within 3 %. *Section 14:* no block passes an edge in these decks. Particles longer along the face than across it brake one that does. |
| **N14 normal quality** *(new)* | Over the corrected nodes of N1, N2 and N5: largest angle to the true normal ≤ 10°, largest turn between two consecutive steps at a node ≤ 5°. |
| **N15 fixed face** *(new)* | Two blocks with sides leaning 30° on a roller floor: the first corrected step is the one in which the sides meet, to two steps; every corrected normal at the floor is horizontal. *Amendment 3:* the test reads the records with flags 1 to 4, because a flag-5 record has no normal. |
| **N16 frictionless disc** *(new)* | Thrown at 1 m/s along a level slab for 0.8 s: horizontal speed, total energy and `EdCum` within 2 % of their start values (for `EdCum`, of the starting kinetic energy). |
| **N17 held normal** *(new, Amendment 3)* | Bodies whose contact surface is parallel to a fixed face: half sheets, thin slabs on rollers, a quarter pile, ledges and inclined faces. Table and bands in section 10. Its piles are quarter models; the full model sticks (section 14). *Amendment 5:* the same with graded particles, rows i to l, in section 12. |
| **C5b** *(reported, not a gate)* | A second reading of the C5 runs, defined below. It has no band and no verdict. |

N12, N14, N15 and N16 got their bands **after** the numbers of the test author's own model existed, and before any from
the engine. They guard against regressions; they are not predictions.

**C5b, a second reading of C5.** C5 itself stays as registered: K-C5s, 2 % on P, 10 % on a and p0, and the convergence
clause. The model had predicted two misses, P at a/16 and the convergence clause; both occurred, and section 5 reports
them as misses. C5b was registered on 2026-12-23
**after the test author's model numbers and before any engine number under the new rule**, so that the owner can compare
the two readings.

- The same run goes on until K-C5s has held at every block end over at least 0.2 s of simulated time, from the first to
  the last of those block ends: 4 block ends at a/8 (0.24 s), 6 at a/16 (0.20 s). P, a and p0 are read at the last one.
- The cap is 4 times the deck's steps (3.0 s). Without such a window by then, C5b says so and gives no reading. C5's own
  cap stays at 3 times the steps.
- For the convergence clause C5b gives the errors at a/8 and a/16, without a verdict.
- An engine error after C5's reading, or the wall limit `LADRUNO_C5B_WALL` (default 21600 s), ends C5b with that reason and
  does not change C5's result. The bonded control has no C5b.
- No value is predicted. In the model's a/16 run the later stretch in which K-C5s held is 0.12 s long, shorter than the
  window.

Tests: `tests/test_ladruno_mpm_contact_normal.py` (decks in `tests/mpm_contact_normal_decks.py`),
`tests/test_ladruno_mpm_contact_c0.py`. One short deck per row runs in Zone A; the full matrices need
`LADRUNO_MPM_GATES=1`. The Zone A half takes 44 s on the engine with the new rule (Windows workstation, 51 s of CPU time);
its docstring says which decks move first if it passes two minutes. On a binary without the rule the engine rows skip
with the reason, and only while
`SRC/Ladruno_mutation.h` does not yet define `LADRUNO_MUT_OLDNORMAL`. Once it does, a binary with 16 tallies fails.

## 4. Amendment 1 (2026-12-23, before any code)

An outside review and the orchestrator's rulings asked for a complete algorithm, a round extent, a fallback without a
penetration-depth search, one treatment of fixed faces, an energy sum and more gates. The oracle was extended first,
and a separate C++ model of the contact step (scratch, not in the repository, not to be used for the engine) ran the
long decks. The two agree on all 12 C0 decks to 1e-12. What changed, and the number that decided it:

1. **Closest points only.** The first version offered the direction of the largest gap for unequal particles. That
   needs a search and is not needed: N13 passes with the line between centres.
2. **The entries are the node's own.** The first version added the mirror images of ghost entries. On B-spline grids a
   particle and its image straddle the fixed face, and the hulls then reach across it: beside a roller floor, blocks
   with leaning sides started contact at 0.022 s (bspline2) and 0.0002 s (bspline3) instead of 0.0423 s. Without the
   images both start at 0.0426 s, the step after the sides meet.
3. **The gap test had to change.** At the node one cell ahead of the leading edge the closest points lie 44.4° off the
   slab's normal. The box extent of A1.1 is 41 % longer in that direction, so it closes the gap by 0.0007 while the
   particles are 0.0200 apart (h = 0.1). On the flat slab the wrong normals (up to 44.8°) hardly brake the block
   (0.997 to 1.003), so this does not fail N1. It does fail elsewhere: 0.968 on the 30° slope with μ 0.3, and 0.504 on
   the 3D tilted slab.
4. **An ellipsoid, not a sphere of equal volume.** The ruling proposed `r = (Π lp)^(1/d)`. For equal half-lengths the two are
   the same. For particles twice as tall as wide the sphere lets the block sink 0.03 m and slides 1.125 (gimp) and
   1.106 (bspline2) times the closed form, a miss; the ellipsoid gives 1.003 on both.
5. **No weight threshold on the entries.** Thresholds made the angles larger and left thousands of empty hulls.
6. **The fallback divides by mass, not by length.** The ruling proposed the difference of the gradients scaled to length one.
   When a body covers the whole support of the node, its gradient is round-off; scaled to length one it is a random
   direction. Mean error of the direction on two overlapping blocks:

   | Overlap | length-one gradients | gradients over mass |
   |---|---|---|
   | 1 h, gimp | 5.5° to 7.7° | 0.02° to 0.03° |
   | 2 h, gimp | 35° to 63° | 0.07° |
   | 2 h, bspline2 | 40.5° | 6.4° |
   | density ratio 4 | 16.8° | 0.12° |

   With the threshold `h|g| > 1e-2` the nodes that carry no information become flag 0 (3 h: error 78° → 0.08°).
7. **Fixed faces: project the result.** Mirroring the entries, projecting the points and projecting the result give the
   same answer on C5 and for a block beside a side wall. They differ for sides that lean 30° on a roller floor: with
   mirrored entries or projected points contact starts at 0.0214 s, half the true time, because both shorten the
   distance. Projecting the result does too if the gap is measured along the projected direction. Measured along the
   unprojected line it starts at 0.0426 s. At 60° the first two also report 843 (gimp) and 2039 (bspline2) overlaps
   that do not exist; projecting the result reports none. If the projected vector points against the gradient
   difference, the node takes the fallback.
8. **The energy sum.** On the model the sum is 314.2 J where the energy balance of the run loses 314.3 J.
9. **Withdrawn:** the predicted miss of a few tenths of a percent below 0.97 at 30° and 45° with μ 0.3. It came from
   the angle-search patch of the review with the box extent. With A3 those rows are 0.998 and 0.999.

## 5. Amendment 2 (2026-12-23): what the rule gives, on the engine

Engine commit `28606e7d3`, Windows, MSVC. Every number is the engine's unless it says otherwise; the number of the test
author's model stands beside it, in brackets, where the two differ by more than 1 %. No band of section 3 changed.

**The misses.** The two of C5 are new: **on the same machine the older rule passes both clauses**.

| Row | Band | Engine | In the tests |
|---|---|---|---|
| C5, P at a/16 | 2 % | **0.964** at the first settled block end (0.87 s); older rule 0.989 at 1.43 s | strict xfail |
| C5, convergence clause | both errors smaller at a/16 than at a/8 | **not met**: a 0.018, p0 0.009 at a/16; 0.0045, 0.0050 at a/8 (model 0.020, 0.011; at most 0.006, 0.005). Older rule: 0.010, 0.010 against 0.026, 0.044 | strict xfail |
| N8, V5 staircase | reported; V5's own band is 3 % | 30° μ 0.3: **0.798**, at h/2 **0.783**; 20° μ 0.3: **0.418**; 30° μ 0: **0.927** | not a test |
| N4, rolling disc, R/h = 4 | 5 %, gated at R/h = 16 only | **0.594 to 0.617** (gimp), **0.521 to 0.588** (bspline2), R 0.4 m | strict xfail for the slab top half a cell off a grid line |
| N4, rolling disc, R/h = 8 | the same | **0.767 to 0.893** (gimp), **0.865 to 0.934** (bspline2) (model 0.77, 0.87 for R 0.4 m) | strict xfail for R 0.8 m, half a cell off |
| N9, slide of 0.5 s | 3 %, gated at 1 s only | dt/2: **0.964**. The other three pass: 0.971, 0.990 (bspline2), 1.001 (slab top on a grid line) (model 0.947 to 0.971) | strict xfail for dt/2 |

The staircase no longer stops the block (older rule: 0.017 m and 0.0008 m for μ 0.3 at 30° and 20°, 0.043 m for μ 0 at
30°, as recorded for V5). Refining does not bring it to the closed form, because the steps shrink with the grid. The
same deck with gravity tilted instead of the surface gives 1.002, and μ 0.7 holds the block to 0.003 m. With N2, whose
particles follow the surface, this points to the roughness of the deck and not to the rule. V5 stays open until its
follow-up deck has run.

**The rows that pass.**

| Row | Engine |
|---|---|
| N1, all 48 | 1.0010 to 1.0033; no fallback |
| N2, 18 cases and h/2 | 0.9973 to 1.0001; h/2 at 30°: 0.9986 (μ 0), 0.9975 (μ 0.3); no fallback |
| N3 | μ 0.7: 0.0011 m (flat), 0.0025 m (slope). μ 0.3 slides 0.197 m |
| N4 sliding | 1.006 (gimp), 1.001 (bspline2) |
| N4 rolling, R/h = 16 | 0.989 / 0.994 (gimp / bspline2, R 0.8 m, the gate). Six more cases at R/h = 16, not in the tests: 0.962 to 1.001 |
| N5 | aligned, raised, dense 1.002; tilted 1.0015 |
| N6 | momentum 1.5e-15 of Σ\|m v\|; no refusal |
| N7: C0 | 92 of 92, to 1e-12 |
| N7: C2, C6 | momentum 1.7e-15 and 2.8e-15 (model 2.5e-15 for C6); C2's swap of the bodies is bit-identical |
| N7: C3 | restitution 0.800, 0.891, 0.901 at R/4, R/8, R/16 |
| N7: C4 | slide 0.9783 m over 0.9768; stick 0.00036 m |
| N7: C5 at a/8; a and p0 at a/16 | see below |
| N7: C1, C7, C8, C9 | pass; C1 is at the end of this section |
| N9 | at rest 0.0080 J (dt), 0.0044 J (dt/2) against a limit of 4 J (model 0.013, 0.007); slide of 1 s 0.989, 0.982 (dt/2), 0.983 (slab top on a grid line) |
| N12 | the blocks part at +0.67 (2D gimp), +0.61 (2D bspline2), +0.68 m/s (3D) (model 0.61 to 0.67) |
| N13 | 1.0009 to 1.0033 |
| N14 | N1: 5.7° and 0.8°; N2: 5.1° and 1.6°, at h/2 7.0°; N5: 2.8° and 0.2° (largest error, largest turn) (model 5.8°, 0.9°; 5.1°, 1.7°; 3.1° for the error in N5) |
| N15 | 0.0426 s against 0.0423 s, both bases |
| N16 | speed +0.5 % / +0.3 %, energy +1.0 % / +0.02 %, `EdCum` 0.2 %, gimp / bspline2 |

**C5 (Hertz)**, P/P_target, a/a_H, p0/p0_H. The older rule is the branch base's binary on the same machine.

| Deck, rule | C5's reading | C5b's reading (reported) |
|---|---|---|
| a/8, new | 1.014, 1.004, 0.995 at 0.99 s | 1.010, 1.005, 0.995 at 1.23 s |
| a/8, older | 1.004, 1.026, 0.956 at 0.99 s | 1.003, 1.026, 0.956 at 1.23 s |
| a/16, new | **0.964**, 0.982, 1.009 at 0.87 s | 0.993, 1.007, 0.998 at 1.87 s |
| a/16, older | 0.989, 1.010, 0.990 at 1.43 s | 0.990, 1.009, 0.991 at 1.63 s |
| a/16, bonded control | 2.300, 1.412, 1.581 at 0.87 s | none |

- **P at a/16.** The cylinder sinks in stages, and K-C5s holds during each pause. P/P_target reads 0.964 at 0.87 s, 0.985
  between 1.31 and 1.39 s and 0.993 from 1.67 s on. The only forces on the cylinder are its weight, the contact and the
  local damping, so while it rests short of its weight the damping carries the rest. C5 reads the first pause.
  With the older rule the cylinder sinks in stages too, but it is never slow enough at a block end before 1.43 s, so C5
  reads it later. At equal times the rules are close: 0.964 (new) and 0.952 (older) at 0.87 s, 0.985 and 0.989 at
  1.43 s, 0.991 and 0.990 at 1.63 s.
- **The convergence clause.** At a/8 both errors are already 0.5 %, and the a/16 reading is taken at the first pause. With
  C5b's reading the errors are 0.0055 and 0.0052 at a/8, 0.0073 and 0.0015 at a/16: p0 converges, a does not.
  The older rule meets the clause because its a/8 errors are about 6 and 9 times larger.
- C5b is a second reading, registered after the model had predicted both misses. It does not turn a miss into a pass.
  Whether K-C5s should hold for 0.2 s, and what the convergence clause should ask of a deck that is already within
  0.5 %, is the owner's decision.
- **Decided (owner, 2026-12-25):** the miss of P at a/16 (0.964, band 2 %) is accepted as recorded. From the next round on,
  K-C5s must hold for 0.2 s before a reading is taken. The readings and the verdict above do not change. The convergence
  clause is missed too. The owner did not rule on it, so what it should ask stays open.
- **A record that did not reproduce.** #1220 reports the older rule at a/8 as settled at step 9375 with P 0.992 (another
  machine and compiler). The base binary on Windows gives P 1.028 at that step, with the cylinder still at 0.006 m/s, and
  settles at step 12375. The cause was not looked for. The a/16 record of #1220 (0.989, 1.010, 0.990) does reproduce.
  Compare the two rules on one machine only.

**N10, the mutants** (`Ladruno_scripts/mutation_gate.py`; built from the same commit).

| Mutant | Killed | Floor | Who survives |
|---|---|---|---|
| OLDNORMAL | 19 of 32 (0.594) | 0.59 | 6 oracle tests, 2 thread checks, N9 at rest (2) and N6 (3): these decks do not depend on the direction of the normal |
| NOFALLBACK | 5 of 32 (0.156) | 0.15 | 6 oracle tests, the tally test, 2 thread checks and 18 decks that never reach the fallback |
| NORMALFLIP | 48 of 92 (0.522) | 0.52 | the 44 tests of C0 that run without the engine |
| NOFRICTION | 44 of 92 (0.478) | 0.47 | the same 44, and the 4 of the μ 0 deck |
| NOAPPROACH | 32 of 92 (0.348) | 0.34 | the same 44, and 16 of the decks without a separating node |

- NORMALFLIP, NOFRICTION and NOAPPROACH were scored again because C0 has grown from 56 tests to 92.
- N1, N2 and N5 turn red under OLDNORMAL in the default half, and `must_kill` names those cases. Over the full
  matrices the older rule still passes 10 of N1's 48 cases and N5's aligned gimp deck. Eight of those ten have a block of
  half the slab's density. **N1 as a whole detects the older rule; a single case of it need not.**
- Under NOFALLBACK the overlapping blocks do not simply pass through, as the model said (−1.0 m/s). On the
  2D deck with no offset nothing acts for 0.1 s; by 0.15 s some nodes find a normal, and the blocks fly apart. The four
  decks leave at +1.02 to +1.80 m/s, outside N12's band. The model's run was not repeated to find the difference.

**N11, cost**, measured by the C++ author on the WP-253 contact deck and only read here. The phase that holds the contact
takes 37 % longer in 2D (10.5 → 14.4 µs per step) and about 110 % longer in 3D: the closest-point search replaces a
normalised difference of two sums. The whole step takes 0.89 to 1.01 of the older rule's time (medians of 7 runs, 2D and
3D, gimp and bspline2, 1 and 4 threads). The 2D step is faster because the polar decomposition needs fewer iterations
in the new run, not because the contact is cheaper. One of the eight, 3D bspline2 on 1 thread, is unusable (2.80, on a busy
machine). `Ladruno_scripts/mpm_bench/regress.py` (C11) wants an idle machine and was not run.

**Tests corrected after the engine ran**, none of them a band:

- `test_ladruno_mpm_modef_restart.py` asked `mpm debug contact` for 16 values; A3.9 makes them 21.
- N13's short cases had the slab top on a grid line, where the older rule passes too. They now have it half a cell off;
  the old position is in the long half.
- C5's a/16 test is split into one test per clause, so that a miss in P no longer hides a, p0 and the convergence clause.
- The two misses of N4 and the one of N9 are tests now, not only text. A pack of version 6 or 7 restores the five new
  tallies as zeros without a message, and that is a test too.

The model's closest-point search (not the engine's) was checked on 52 749 pairs of point sets, 2D and 3D: swap and order
exact, at most 15 iterations, the limit of 64 never reached; against a brute-force search on 1500 of them, 7e-14.

**C1.** The other MPM test files, 45 of them, pass on this engine: 1112 tests, 79 skipped, none failed. 36 of
the files were run on the older engine too, with the same counts but for `test_ladruno_mpm_output_globals.py` (one test more
now) and `test_ladruno_mpm_contracts_io.py` (9 failures there, from a wrong path in that run). T10's 24 cases without
contact are bit for bit the same as its baseline. The contact files and the mode-F restart file pass too (196 tests).

## 6. Known limits

A3.10, A4.6 and **A5.5** list them; A5.5 is the newest and corrects the other two. From A5.5: bodies that slide along a
concave corner, square and round piles in their holes (both #1480), a thin ledge of fine particles at a held node, and
particles longer along the contact face than across it. From the others: bodies that run into a corner, friction through a
support, the node's window of particles, constant half-lengths, overlaps beyond two cells, and hulls within 1e-12 h of
touching. One more belongs to the grid and not to the rule: **a rolling body
is too slow on a coarse grid**, because the contact force acts on nodes up to a cell away from the contact point. A
smaller time step or another stiffness does not remove it. The loss is 38 % to 48 % at 4 cells per radius, 7 % to 23 % at 8
and at most 4 % at 16 (section 5). It is not proportional to h/R, as this brief said before Amendment 2: it falls
faster, and at 8 cells per radius the disc of radius 0.4 m loses about twice as much as the one of 0.8 m.

## 7. Files and functions for the C++ author

Line numbers are those of the branch base. Do not read `tests/mpm_contact_reference.py`.

| File | Change |
|---|---|
| `SRC/domain/pattern/ladrunoMPM/LadrunoMPMContact.h` | the normal (531–575) → A3.2 to A3.5; the extent and gap (506–530, 603–628) → A3.6; `d ≤ 1e-12 h` in the correction and in the second projection (791–813); A3.7 after the correction (630–650); the tallies (662–680) |
| `…/LadrunoMPMCore.h` | `ContactTally` (1024): `Ed`, `nFbGradient`, `nFbCentroid`; `EdCum` and `nFallbackCum` beside `ctWCum`; `contactResetTallies` (1036); `contactQuery` (1046): 21 values; `MUT_C_OLDNORMAL = 26`, `MUT_C_NOFALLBACK = 27` (82) |
| `…/LadrunoMPMPattern.cpp` | two `static_assert`s (65–85); the series (2223–2232) and their rows (2313–2319) |
| `…/LadrunoMPMImplicit.cpp` | `MPM_PACK_VERSION` (1627) and its comment, `packState`, `unpackState`: append the five values last. The pack is **version 11**: 8 has the seam rows (#1325), 9 the gaps (WP-320), 10 the tangent setting (WP-318) |
| `…/OPS_LadrunoMPM.cpp` | the comments that say "16 contact tallies" (68, 431) |
| `SRC/Ladruno_mutation.h` | `LADRUNO_MUT_OLDNORMAL 26`, `LADRUNO_MUT_NOFALLBACK 27`; 13 to 25 are allocated to #1325, WP-1435, WP-320 and WP-318. The gate file looks for the first name |
| `SRC/interpreter/OpenSeesOutputCommands.cpp`, `SRC/tcl/commands.cpp` | the `modeName` tables of `ladrunoMutation` (1987–1989; 12036–12038). They are indexed by the code and end at 12, so 26 and 27 would print `?` and `mutation_gate.py --expect` would refuse the build. Every code from 13 to 25 needs an entry too (a string such as `"?"`, not a null pointer) |
| `CMakeLists.txt` | the mode list, `STRINGS`, the `elseif` chain and the error text (246–290) |
| `Ladruno_scripts/mutation_gate.py` | both modes in `paths_by_mode`, `must_kill` (OLDNORMAL: `test_ladruno_mpm_contact_normal::test_n1_`, `::test_n2_`, `::test_n5_`; NOFALLBACK: `::test_n12_`) and `min_score`, measured on the mutant builds |
| `Ladruno_implementation/232_ladruno_mpm_guide.md` | the paragraphs of section 8 |

The oracle half of the gate file (`test_oracle_*`) and C0's self-checks do not depend on the binary and survive every
mutant; leave them out of the scores or set `min_score` with them counted.

`OLDNORMAL` restores the whole older rule: §4.6 with A2.1, A1.1's entries and box extent, and `d ≤ 0`. The new tallies
stay in place, with 18 and 19 at zero. Under `NOFALLBACK` a node that reaches A3.4 goes straight to (iii).

## 8. Guide text to paste

*Superseded: sections 12 and 14 changed the item "Limits" and the text on the friction warning. Take both from the guide
itself. The rest was pasted as it stands here.*

*Corrected by Amendment 3.* The text pasted from the first version says three things that are wrong: that `nFallbackCum`
tells when bodies overlap, that only narrow grooves are filled, and that a rolling body loses speed "in proportion to
h/R". The number of values and the meaning of `EdCum` change too. The blocks below replace those paragraphs of the guide.

In "Multi-body contact in mode F", replace "the normal comes from the larger mass gradient, without the components … not
the half model's edge)" by:

> the normal is the line between the closest points of the two bodies' particles around the node, without the components
> a `fix` holds there. It does not depend on where the surface sits in the cell or on the density ratio.

"Reading it" says 22 numbers. After the second-projection corrections and the nodes the gap test held open:

> then the net work the contact took out of the two bodies by friction and impact (last attempt and cumulative, `Ed`,
> `EdCum`), the nodes whose normal came from a fallback (by gradients, by centroids), the cumulative count of all
> node-steps without a hull normal (`nFallbackCum`), and the nodes on a face held by `fix` that need no contact normal
> (`nHeldFlat`). Use `EdCum`, not `WCum`, for an energy balance: `WCum` is computed from the trial velocity and grows with
> the time step even for a block at rest. `Ed` can be slightly negative during an impact, and the error of the time
> integration itself is not in it.

The "Limits" item, whole:

> - **Limits.**
>   - *Friction next to a fixed face.* Where the contact surface is parallel to a face held by `fix` and a body between them
>     is thin, the `fix` takes the normal force at the nodes of the face, and the friction that belongs to it is missing. On a
>     roller face the bodies then slide **too far**: 1.6 times the closed form for a slab of half a cell, μ 0.3. The run
>     says so once (`WARNING mpm contact -- friction is not carried …`). Keep a body of at least 1 cell (gimp, linear),
>     1.5 cells (bspline2) or 2 cells (bspline3) between the contact surface and the fixed face. Without friction no
>     thickness is needed. On a face with every component fixed the thin body does not slide at all, whatever the contact does.
>   - *Concave corners.* The normal sees only the particles within the node's support and treats each body as convex there.
>     A groove narrower than about two cells is filled, and so is the corner between a floor and a wall: a block that slides
>     into it at 1 m/s runs up a slope that is not there, by up to 0.11 m at its edge. Refining the grid does not cure it, and no
>     tally shows it.
>   - *Overlaps.* An overlap of more than about two cells is no longer pushed apart. The contact is then too soft or the
>     step too long. `nFallbackCum` does not tell you: it also grows, step by step, at a pair node in a concave
>     corner where nothing overlaps. Look at the particles.
>   - *Compression.* Particle half-lengths do not follow the deformation, so a strongly compressed surface closes its gap a
>     little early.
>   - *Rolling.* A rolling body is too slow on a coarse grid: by 38 to 48 % at 4 cells per radius, 7 to 23 % at 8 and at most
>     4 % at 16. Use at least 16 cells per radius for 5 %.

In "Refused at `mpm analyze`", the sentence on the restart: "(pack v6, WP-301; the last six since v11, WP-319: an older pack
restores those as zeros and says once that its run had another contact normal)".

In "Mutation gate (C10)", the contact mutants are six: OLDNORMAL (the older normal and gap), NOFALLBACK (no normal for
overlapping hulls) and HELDNOISE (the older rule at the nodes of a fixed face) beside the three of WP-232m.

## 9. Work split

The amendment, the oracle, the case vectors and the gate decks come first and never read the C++ of the change. The C++
is written from Amendment 3, this brief and the cases by another agent, which never reads the oracle. The experimental
patch of the review (Habitat, `Plan/review/evidence/lead/contact_normal_experiment.diff`) is evidence, not a starting
point: it searches angles, and only in 2D.

## 10. Amendment 3 (2026-12-23): a held component that is the contact normal, and gate N17

**The fault.** Where the contact surface is parallel to a face held by `fix`, A3.5 kept the free part of the closest-point
line, however small, and made it a unit normal. That part is noise, so it locked the bodies: half a sheet of 0.5 cell on
its symmetry plane falls at 0.078 of the free fall (gimp), one of 1 cell at 0.013 (bspline2), and a block on a slab of
0.5 cell over a roller base slides at 0.0125 to 0.0149 of the closed form without friction. An outside review found it.

*Amended by section 12: the half-extents are each particle's own, and the friction warning counts fewer nodes.*

**The rule** is Amendment 4 of `tests/mpm_contact_interface.md`. A node with held components gets no normal when the two
bodies are apart as seen along those components: more than half a spacing between their centres, measured with the
half-extents of A3.6 (flag 5). It is registered here before the engine has it.

**What it does not do.** At such a node the normal force passes through the `fix`, so its friction is missing and the bodies
slide too far: 1.59 to 1.67 times the closed form on a slab of 0.5 cell over a roller base with μ 0.3, where the older
rule locked them at 0.02 to 0.03. That is on the unsafe side. It is accepted as a stated limit (#1475), and the engine says it once
per epoch (A4.5). A clause that carries this friction exists; it is not in the interface, because on a half-cell slab it
rings and it brakes a sheet that carries no load.

**Rulings** on the proposal, 2026-12-23: the limit 0.5, the held axes tested together, and flag 5 without A3.4 are accepted.
So are the 22nd tally `nHeldFlat` (pack version 11 is not merged, so it grows by one value), the text corrections of A4.5,
the restart warning and the limits of A4.6. HELDNOISE is a new mutant (code 28).

**Corrected while writing it down.** (1) The proposal called a quarter pile that falls too slowly with bspline2 "pressed by
0.05 h". No two particles touch there. The hole of the collar is concave, its hull cuts across it, and the gap of A3.6
reads −0.05 h at a radius of 0.5 cell and −0.17 h at 1 cell. (2) The loss is not at the free nodes only: 57 % (1 cell) and
72 % (0.5 cell) of the braking impulse is at the nodes of the two symmetry planes above the collar's rim. (3) After A7,
`nApproach2` is 0 and not the attempt's value, because the step stops before the second projection (engine 28606e7d3).

### N17: a held component that is the contact normal

**Registered before any engine run with A4.2.** The bands are those of N1, N12, N14 and N15 and were not changed after the
study. Common data: `h` 0.1, 2 particles per cell and direction, rho 1000, E 1e7, nu 0.3, damping 0, FLIP 1, g 10.

| | Deck | Sizes | Asserted | Band from |
|---|---|---|---|---|
| a | **Half sheet on its symmetry plane.** `fix xmin x`, `fix xmax xy`, μ 0. Sheet 1.2 high, lower end at the top (y 1.5) of a block 0.5 high that reaches from the sheet's face to x = 1; `dt` 2e-4, 0.3 s | half-thickness 0.5, 1, 1.5, 2 cells × 4 bases | fall / (g T²/2) = 1 ± 0.03; **no corrected pair node on x = 0 in any step**; at least one flag-5 node at 0.5 cell | N1; the second is exact |
| b | a's deck **pressed**, block 0.025 h into the sheet, 0.2 s | gimp 0.5 cell, bspline2 1 cell | no corrected pair node on x = 0 in any step. The fall is printed, no band | exact |
| c | **Thin slab on a roller base.** N1's block and slope (30°, ramp 0.2 s, 0.5 s), slab over `fix ymin y`; `dt` 2e-4 | μ 0: 0.5, 1, 1.5 cells × 4 bases. μ 0.3: 1 cell gimp and linear, 1.5 bspline2, 2 bspline3 | slide = closed form ± 3 %; corrected normals within 10°, turn 5° or less | N1, N14 |
| c′ | c with μ 0.3 on 0.5 cell, and on 1 cell for the B-splines | 4 + 2 | nothing: printed as the measured limit of A4.6 | – |
| d | **Face inclined to a fixed face.** Channel 0.4 high, `fix ymin y`, `fix ymax y`; body 1 at 1 m/s, rows parallel to the face, faces meet at t1 = 0.02 s; `dt` 2e-4, 0.08 s | 15°, 20°, 30°, 45° × 4 bases; 10° gimp, bspline2, bspline3; −20° (the deck of 20° mirrored about mid-height) gimp and bspline2 | the first corrected step is t1's to two steps, **also counting the held nodes alone**; the held nodes' normals are (±1, 0) exactly | N15 |
| d′ | d at 5° | 4 bases | first corrected step as in d, over all nodes. The depth is printed | N15 |
| e | **Ledge.** a's deck, the block reaching one spacing under the sheet, the sheet's lower end one spacing above it; free fall meets it at 0.1 s; 0.2 s | 0.5 and 1 cell × 4 bases | first correction on x = 0 at 0.1 s to two steps; at 0.2 s the bodies do not approach | N15, N12 |
| f | **3D.** a's sheet along z between two rollers (0.2 wide, `dt` 4e-4, 0.2 s); a quarter of a round pile (radius 0.5 cell, reduced by 0.049 h) in a collar on two symmetry planes | sheet 0.5 and 1 cell × 4 bases; pile × 4 bases | fall ± 3 %; no corrected node on the sheet's plane x = 0; none on the pile's axis | N1; exact |
| g | **Swap and threads.** a (0.5 cell gimp, 1 cell bspline2) and f's pile with the body tags exchanged, and with 1, 2, 4 threads | 3 | exchanged: the same positions, bit for bit; threads: bit-identical | C0, §8 |
| h | **Oracle.** A4.2 on random points: swap, shuffle; and one held-flat node checked by hand (A4.7) | – | bit for bit | A3's own test |

A miss is reported as a miss.

**What had already been run, and what nobody has.** The author of the rule ran most of these decks on a scratch model
before the bands were written down. On those, N17 tests the implementation and not the idea.

| | Run with the new rule on the author's model | Never run with it |
|---|---|---|
| a | all 16 (0.999 to 1.001) | – |
| b | both (0.902, 0.955) | – |
| c, μ 0 | 0.5 and 1 cell in four bases, 1.5 cells in bspline3 (1.001) | 1.5 cells in gimp, linear, bspline2 |
| c, μ 0.3 | 1 cell in gimp and linear (1.011) | 1.5 cells in bspline2, 2 cells in bspline3. The engine with the older rule gives 1.022 and 1.020 at 0.4 s; no held node sees both bodies there |
| c, turn of the normal | – | every case: only the angle was recorded (at most 2.7°) |
| c′ | all 6 | – |
| d | 20° and 45° in four bases; 15° and 30° in gimp; 10° in gimp, bspline2, bspline3 | 15° and 30° in linear, bspline2, bspline3 (30° in bspline2 on a channel of 0.2 only); −20° |
| d′ | all 4 | – |
| e | all 8 (first contact at step 500 to 502 of 500) | – |
| f | all 12 (1.002 to 1.003) | – |
| g | – | all |
| h | 20 000 random sets for swap and shuffle | the node of A4.7 |

The proposal marked only −20° and g as unseen.

**Mutants.** HELDNOISE (code 28) restores A3.5 as committed at the held nodes: no A4.2, flag 5 never given, a node with every
component held goes to A3.4 again. It is built and scored on the engine. The others stay on the oracle.

| Mutant | Level | Killed by |
|---|---|---|
| HELDNOISE | engine and oracle | a: 0.078 (gimp 0.5 cell), 0.013 (bspline2 1 cell) |
| limit \|y′\|/\|y*\| ≤ 0.2 in place of A4.2 | oracle | b: 0.165, held nodes corrected; a alone does **not** kill it |
| held-flat node sent to A3.4 | oracle | a: 0.038 (the value of a gradient-only rule; the oracle's own number is 0.022) |
| two held axes tested one at a time | oracle | f, pile: 0.005 to 0.011 |
| `q > 0` in place of `q > 0.5·(R_A + R_B)` | oracle | d at 10°: every held node dropped |

**Tiers.** Always on: a gimp 0.5 and bspline2 1, b gimp, c gimp 0.5 (μ 0), d gimp 15°, e gimp 0.5, f pile gimp, h. The rest
needs `LADRUNO_MPM_GATES=1`.

**Also asserted, without a band:** the friction warning of A4.5 (once; not with μ 0; again after `mpm reset`), the restart
warning, and the tallies after each kind of refused step.

### What the tests give before the engine has the rule (2026-12-23)

**On the oracle** the rule passes what it can run (gimp and linear). Eleven of N17's decks pass with the engine's
assertions: a 1.0007 (gimp 0.5 cell) and 0.9986 (linear 1); b no corrected node, fall 0.902; c 1.0010 (gimp 0.5, μ 0) and
1.0108 (linear 1, μ 0.3), normals within 1.8° and turns of 0.45°; d at 10°, 15° and −20° at step 101 of 100, held nodes too; e
at step 500; f 1.0024 (pile) and 1.0020 (sheet). Its flags, normals, gaps and positions agree with the author's model to
4e-14 on sixteen decks (gimp and linear, 60 to 700 steps, no flag different).

**The mutants on the oracle** all fail their deck: HELDNOISE a at 0.0778; the held-flat node sent to A3.4 a at 0.022 (the
0.038 of the table is another rule's number, the older gradient normal); the 0.2 limit b, corrected on the plane from step
422; the axes one at a time f's pile at 0.0046; `q > 0` d at 10°, no held node corrected at all. Each also fails at one
node, and those five checks always run.

**The engine without the rule** (28606e7d3) fails every engine row at once, because it returns 21 values. To see
the physical verdict, the same tests were run with the expected count set to 21 in a scratch runner (nothing of that is in the
repository). 30 of the 88 cases of rows a to g are red, all for the expected reason: at the nodes of the fixed face, normals
along the free direction where the true one is the held direction.

| Row | Red | Numbers |
|---|---|---|
| a | 8 of 16 | 0.5 cell: 0.073 to 0.097. 1 cell: 0.013 (bspline2), 0.071 (bspline3), gimp falls at 0.9985 but 1062 node-steps are corrected on x = 0. 1.5 cells: 0.915 (bspline3) |
| b | 2 of 2 | corrected from step 422 and 425 |
| c | 9 of 16 | μ 0, 0.5 cell: 0.0125 to 0.0149. 1 cell: 0.117 and 0.050 (B-splines); gimp slides at 1.001 with normals 90° off. 1.5 cells: 0.859 (bspline3). μ 0.3: gimp 1 cell, 1.011 with normals 90° off |
| c′ | not judged | 0.024 to 0.034 on 0.5 cell, 0.069 and 0.048 on 1 cell |
| d, d′, e | none of 33 | step 101 of 100; ledge at 500 to 502 of 500 |
| f | 11 of 12 | sheet 0.165 to 0.262, gimp 1 cell at 1.002 with 777 corrected node-steps, only linear 1 cell green; pile 0.005 to 0.011 |
| g | none of 3 | the older rule is symmetric and thread-safe too |

So d, d′, e and g do not test that the rule is there. They test that it takes nothing away. The five decks of c that nobody
had run with the new rule (1.5 cells in gimp, linear and bspline2 with μ 0; 1.5 in bspline2 and 2 in bspline3 with μ 0.3)
never have a pair node on the face, in any of their 2500 steps. The rule cannot change them, and the engine gives 1.0009
to 1.0010 and 1.0098, 1.0087 there today, with turns of 0.45° at most.

C0's new case is red in its four engine tests; that engine agrees with the oracle's HELDNOISE on it to 1e-12, so the
mutant is what the engine does today. The other 48 engine tests of C0 pass once the count is set aside.

**The logic of the engine's tests** cannot be seen green yet. It was checked on a scratch stand-in for the engine: the
oracle's step, with the messages, refusals and restart of A4.5 written from its text. The 33 default tests without the
bspline2 one pass there. With HELDNOISE 15 of them fail; row a in bspline2, which the oracle cannot run, makes 16.

### Instructions for the C++ author

Written from Amendment 4, this section and the cases, without the oracle.

| File | Change |
|---|---|
| `…/LadrunoMPMContact.h` | A4.2 before the closest-point search, A4.3 after it; flag 5 in the pair record; no correction in the second projection either |
| `…/LadrunoMPMCore.h` | the tally `nHeldFlat`; reset; `contactQuery` returns 22 values; `MUT_C_HELDNOISE = 28` |
| `…/LadrunoMPMImplicit.cpp` | the value appended to pack 11 after index 20; the restart warning of A4.5 |
| `…/LadrunoMPMPattern.cpp` | the friction warning, counted in the loop per thread and printed after it, on accepted steps only; the two DESCRIPTION strings below; the size of the query array (2324) and its `static_assert` |
| `…/OPS_LadrunoMPM.cpp` | the comment that says 21 tallies (431) and the array behind the command |
| `SRC/Ladruno_mutation.h`, `CMakeLists.txt`, the two `modeName` tables | `LADRUNO_MUT_HELDNOISE 28` |
| `Ladruno_scripts/mutation_gate.py` | HELDNOISE in `paths_by_mode` with `test_ladruno_mpm_contact_held.py` alone; `must_kill` below; `min_score` measured on the built mutant |
| `232_ladruno_mpm_guide.md`, `232a_mpm_contracts.md` | the texts of section 8, corrected there; under the series table of 232a: "Value 21 of `mpm debug contact` (`nHeldFlat`) is in no series" |
| ledger fragments of WP-319 | tally 21, mutant 28, and the trap: a unit vector made from what is left of a normal after a projection is noise when little is left |

- **HELDNOISE (28)** restores A3.5 as committed at the held nodes: no A4.2, `|y′| ≤ 1e-6·|y*|` goes to A3.4, a node with every
  component held goes there too and ends as flag 0. Value 21 stays in place, at 0. The warnings stay in the code.
- **OLDNORMAL (26)** never gives flag 5; value 21 is 0. **NOFALLBACK (27)** leaves flag 5 as it is.
- **`must_kill` for HELDNOISE:** `test_ladruno_mpm_contact_held::test_n17a_`, `::test_n17b_`,
  `::test_n17c_thin_slab_on_a_roller_base[gimp-1-0.0]`, `::test_n17f_quarter_pile[gimp]`. In the default tier 16 of the
  file's 34 tests should turn red. On today's engine, count set aside, 20 do: these 16 and the four that ask for the
  restart warning, which the mutant keeps. Eight of the survivors are the oracle's. The floor is what the built mutant
  scores, not this estimate.
- **The DESCRIPTION strings.** `contactDissipation`: "mpm debug contact [16, 17]: net work the contact takes out of the two
  bodies by friction and impact, of the step and cumulative". `contactFallback`: "mpm debug contact [18, 19, 20]: pair nodes
  whose normal came from the gradients, from the centroids; cumulative node-steps without a hull normal (not a count of
  overlaps)".

### Gates to run again after the C++ change

| Gate | Why |
|---|---|
| C0, all 99 tests | the rule, the record with flag 5, 22 values |
| N17, both tiers | the rule, its messages, the refused step, the pack |
| `test_ladruno_mpm_contact_normal.py`, both tiers (N1 to N16) | the older-pack test wants the new warning; N15 has held pair nodes; the others must keep their numbers |
| C5 at a/8 and a/16, C5b | the half model has held nodes under the cylinder (x = 0). The author's model gives the same bits at a/8; a/16 was not run. The two registered misses must stay the same two |
| C1 to C4, C7 to C9 (`test_ladruno_mpm_contact_gates.py`, `…_c4.py`, `…_engine.py`) | the count of the values, refusals, `fix` faces beside a contact |
| `test_ladruno_mpm_modef_restart.py`, the `modea_mf` restart tests, `…_wp249_hardening.py` | pack 11 grows by one value |
| `test_ladruno_mpm_output_globals.py`, `test_ladruno_mpm_contracts_io.py` | the series and their DESCRIPTION |
| `test_ladruno_mpm_wp253_threads.py`, N17 g | a count and a message in the threaded step |
| the mutants | HELDNOISE is new. NORMALFLIP, NOFRICTION and NOAPPROACH: C0 has 99 tests, and the new case should add 4 kills to each (52, 48 and 36 of 99 against floors of 0.52, 0.47 and 0.34). OLDNORMAL and NOFALLBACK: the older-pack test changed. The RST mutants, if `packState` or `unpackState` changes for them |
| `ladrunoMutation` in Python and Tcl | the name of code 28 |
| N11, the cost of the contact phase | A4.2 runs at held pair nodes only; two held components need a second search |

### Proposal, not in force: a quieter friction warning

*Superseded by section 12: the second quantity is in force, measured against each body's own particle (A5.4).*

The warning also comes where nothing is lost. **It comes for a slab of exactly the advised thickness with gimp**: on 1 cell
(μ 0.3) the slide is 1.011, but 720 of the first 750 steps have a flag-5 node, from step 31 on, because the block sinks by a
hair and touches the node's support. Two quantities that the step already has would keep it quiet, without new physics:

- count only nodes with `q − (R_A + R_B) ≤ 1e-2·h`: the bodies touch along the held direction. On the loaded slabs this
  difference is −0.0008 to 0.0000 `h`, in all four bases. A clearance of 0.1 `h` gives 0.077 `h` or more and is
  silenced; 0.02 `h` is silenced in gimp (0.0157 `h`) but not always in bspline2;
- count only nodes where both fields have more than `1e-3·m_ref`. On gimp's 1-cell slab the smaller mass is at most 5e-7 of a
  particle's mass, while it is 0.5 where the slide is 1.6 (0.5 cell), 0.06 where it is 1.15 (bspline2, 1 cell) and 0.005
  where it is 1.03 (bspline3, 1.5 cells).

Neither asks for the load, so a sheet that touches its neighbour without any force would still be reported. The numbers
are the author's model's; section 11 has the engine's, and there the second quantity is enough. Until it is ruled on, A4.5
holds as written: every flag-5 node of a row with μ > 0 counts.

## 11. Amendment 4 of this brief (2026-12-23): N17 on the engine, and the gates run again

Engine commit `0b5479e84` (Amendment 4 of the interface), Windows, MSVC; the tests of `77aa3cc3b`. "The engine before" is
`28606e7d3`, the one of section 5. No band changed. What was not run is at the end.

**The misses.** No row of N17 misses its band. The misses of section 5 are all still there, with the same numbers:

| Row | Band | Engine | In the tests |
|---|---|---|---|
| C5, P at a/16 | 2 % | **0.964** at the first settled block end, 0.87 s; 0.993 at C5b's, 1.87 s | strict xfail |
| C5, convergence clause | both errors smaller at a/16 than at a/8 | **not met**: a 0.018, p0 0.009 at a/16; 0.0045 and 0.0050 at a/8 | strict xfail |
| N4, rolling disc, R/h 4 and 8 | 5 %, gated at R/h = 16 only | 0.594 and 0.521 (R/h 4), 0.879 and 0.924 (R/h 8), gimp and bspline2 | 4 strict xfails |
| N9, slide of 0.5 s at dt/2 | 3 %, gated at 1 s only | 0.964 | strict xfail |
| N8, V5 staircase | reported | not run again | not a test |

Two results of N17 are far from the truth and break no band, because they have none:

- **c′, friction that the support takes (#1475).** The block slides too far: on 0.5 cell 1.665 (gimp), 1.674 (linear), 1.587
  (bspline2) and 1.626 (bspline3) times the closed form; on 1 cell 1.146 (bspline2) and 1.181 (bspline3).
- **b, the pressed sheet** falls at 0.902 (gimp, 0.5 cell) and 0.955 (bspline2, 1 cell) of the free fall. The nodes of the plane
  are not corrected in any step, as asked; the rest is lost at the free nodes beside them (A4.6).

**The friction warning also comes where no friction is lost:** on gimp's slab of 1 cell, which is the thickness the warning itself
advises. The slide there is that of linear on 1 cell, which has no flag-5 node at all. Eleven slabs with μ 0.3 over a roller base:

| Slab, μ 0.3 | Slide | Steps with a flag-5 node | Largest smaller mass there |
|---|---|---|---|
| 0.5 cell, four bases | 1.587 to 1.674 | all 2500 | 0.50 to 0.78 of a particle's mass |
| 1 cell: bspline3, bspline2 | 1.181, 1.146 | all 2500 | 0.15, 0.063 |
| 1.5 cells: bspline3 | 1.028 | all 2500 | 0.0053 |
| **1 cell: gimp** | **1.011** | 2033, from step 31 on | 6e-6 |
| 1 cell linear, 1.5 bspline2, 2 bspline3 | 1.011, 1.010, 1.009 | none | – |

So the second clause of section 10's proposal is enough by itself: a node counts only if both fields have more than
`1e-3·m_ref`. It silences the gimp slab and keeps the warning on the seven slabs where friction is missing. *Superseded by
section 12: the clause is in force since A5.4, measured against each body's own particle instead of `m_ref`.*

**N17, row by row.** 131 of 131 tests of the file pass, both tiers.

| Row | Band | Engine |
|---|---|---|
| a, 16 cases | 1 ± 0.03; no corrected node on x = 0; a flag-5 node at 0.5 cell | 0.9986 to 1.0009; none in any step; 4065 to 7062 node-steps with flag 5 at 0.5 cell |
| b, 2 cases | no corrected node on x = 0 | none in any step |
| c, μ 0, 12 cases | 1 ± 0.03; normals within 10°, turn 5° or less | 1.0009 to 1.0010; 2.5°; 0.45° |
| c, μ 0.3, 4 cases | the same | 1.0114 (gimp, 1 cell), 1.0108 (linear, 1), 1.0098 (bspline2, 1.5), 1.0087 (bspline3, 2); 1.8°; 0.20° |
| d, 21 cases | first corrected step 100 ± 2, held nodes alone too; their normals (±1, 0) exactly | 101 in all, both ways; exact |
| d′, 4 cases | first corrected step 100 ± 2 | 101 in all. The faces end 0.000 to 0.024 of a spacing inside each other |
| e, 8 cases | first correction on x = 0 at step 500 ± 2; no approach at 0.2 s | 500 (gimp, linear), 501 and 502 (bspline3), 502 (bspline2); they part at 0.46 to 0.67 m/s |
| f, 8 sheets and 4 piles | 1 ± 0.03; no corrected node on the plane or the axis | sheets 1.0017 to 1.0020, piles 1.0019 to 1.0030; none in any step |
| g, 3 cases | exchanged bodies and 2, 4 threads: bit for bit | bit for bit |
| h | bit for bit; the node of A4.7 | passes; so do the 11 oracle decks, and the 5 oracle mutants fail theirs |

The decks that nobody had run with the rule are among them: d at 15° and 30° in linear, bspline2 and bspline3, d at −20° in
bspline2, all of g, and the turn of the normal in c.

**The other gates.**

| Gate | Result | Against the engine before |
|---|---|---|
| N1 to N16, both tiers | 122 passed, 2 skipped (h/2 is registered for gimp only), 5 xfailed (the rows above) | all 117 printed result lines are the same text |
| C0 | 99 of 99, to 1e-12 | the new case c0_heldflat_2d_gimp is in |
| C2, C3, C4, C6 to C9 | 18 of 18: momentum 1.7e-15 (C2) and 2.8e-15 (C6); restitution 0.800, 0.891, 0.901; slide 0.9783 m over 0.9768, stick 0.00036 m | the printed lines are the same but for the 22nd value |
| C5 at a/8 (reported) | 1.0141, 1.0045, 0.9950 at 0.99 s; C5b 1.0102, 1.0055, 0.9948 at 1.23 s | the same digits |
| C5 at a/16 | **0.9641**, 0.9822, 1.0090 at 0.87 s; C5b 0.9932, 1.0073, 0.9985 at 1.87 s | every printed digit is the same, both readings |
| C1, the other MPM test files in the default tier | 47 files, 1198 tests: 1119 passed, 62 skipped, 17 expected failures of other WPs | 45 of these files were run then too: the same counts |

**C5 has no held-flat node.** At a/8 value 21 was read after every one of the 15 375 steps and is 0 in all of them. The deck does
have pair nodes on its symmetry plane, two per step, and each of them has a normal: both bodies have a column of particles a
quarter of a cell from the plane, so their extents along x overlap and A4.2 does not hold. a/16 has the same two columns, but it is
another deck, so it was run too, with value 21 read after every step: 0 in all 46 750. The rule does not act on C5. Both runs used
the test file's own runner from a script, one step per `mpm analyze`, not pytest.

**N10, the mutants**, built from `805fb9ea9` (HELDNOISE) and `77aa3cc3b` (the others), which have the engine sources of
`0b5479e84`; default tier, baselines of 34, 99 and 32 passing tests.

| Mutant | Killed | Before | Floor | Who survives |
|---|---|---|---|---|
| HELDNOISE (new) | 16 of 34 (0.471) | – | 0.47 | 8 oracle tests, the 6 of the restart warning, d at 15°, the ledge, the thick slab, and A7's refused step: none depends on the rule |
| NORMALFLIP | 52 of 99 (0.525) | 48 of 92 | 0.52 | the 47 tests of C0 that run without the engine |
| NOFRICTION | 48 of 99 (0.485) | 44 of 92 | 0.48, was 0.47 | the same 47, and the 4 of the μ 0 deck |
| NOAPPROACH | 36 of 99 (0.364) | 32 of 92 | 0.36, was 0.34 | the same 47, and 16 of the decks without a separating node |
| OLDNORMAL | 19 of 32 (0.594) | the same 19 | 0.59 | as in section 5 |
| NOFALLBACK | 5 of 32 (0.156) | the same 5 | 0.15 | as in section 5 |

- `must_kill` for HELDNOISE names N17 a (both default cases), b, c on 0.5 cell and the quarter pile. In the long tier the mutant turns
  30 of the 88 decks of rows a to g red: a 8 of 16, b 2 of 2, c 9 of 16, f 11 of 12, and none of d, d′, e and g. These are the
  same cases as in section 10's table for the engine before. The floor holds for the default tier only: over both tiers the file
  scores 41 of 131 (0.313), because most of the long decks have no node that the rule touches.
- Eleven of its 16 kills in the default tier come from the count of the flag-5 nodes and from the friction warning. The physics is
  in the other five, and those are the ones that `must_kill` names.

**One test corrected.** N17's friction-warning test wanted the time `dt` in the message of the first step after `mpm reset`. The
reset leaves the Domain clock alone, as the guide says, so that step ends at `42·dt`. The engine was right.

**Not run in this step:** N8, the six extra rolling cases at R/h = 16 of section 5, C11 and N11 (the cost; the machine was
busy), the bonded control of C5, the RST mutants, and the name of code 28 in Tcl, since a mutant build has no `OpenSees.exe`.

## 12. Amendment 5 (2026-12-24): particles of different size at a held node, and N17's graded rows

**The fault.** An independent review of Amendment 4 found no regression, and one hole: A4.2 measures the distance of the two
bodies with the largest half-extents of all particles at the node. With finer particles at the contact face a coarse one
behind it decides, the test fails, and the bodies lock again as before Amendment 4. Such grading is ordinary: one
refines where the contact is.

**The rulings**, now Amendment 5 of `tests/mpm_contact_interface.md`:

- each particle is compared with its own half-extent (A5.2). With equal particles nothing changes;
- the friction warning does not count nodes with every component held, nor nodes where one of the bodies has next to no
  mass, measured in that body's own particles (A5.4);
- the limits of the concave corner are stated as measured (A5.5, #1480);
- no new mutant code. The older A4.2 (`largest`) is a mutant of the oracle and must fail the decks below.

### The rows

**Registered before the engine has A5.2.** The bands are those of N17's rows a, b, c and f for the same kind of deck. The
data are theirs too (section 10), but the time of a's deck is 0.2 s. A list such as `.5 .25 | .25 .25` gives the widths, in
cells, of the particle columns (rows, rings): of body 1 from the fixed plane outwards, then of body 2 from the contact face;
the rest of body 2 is 0.5. Particles are square.

| | Deck | Sizes | Asserted | Band from |
|---|---|---|---|---|
| i | **Graded half sheet**, a's deck, μ 0. (i1) `.25 .25 \| .125×4`: the block graded, finer at the face. (i2) `.5 .25 \| .25 .25`: both, finer at the face. (i3) `.5 .125×4 \| .125×4`: both, by 4, the sheet's lower end starting 1 cell below the block's top. (i4) `.5 .125×4 \| .5`: the sheet alone. (i5) `.125×4 .5 \| .5 .125×4`: both, **coarser** at the face | each × 4 bases | fall 1 ± 0.03; no corrected pair node on x = 0 in any step; at least one flag-5 node in i1 | a |
| i′ | i3 and `.5 .25 .25 \| .25 .25`, the sheet starting **at** the block's top | gimp | no corrected pair node on x = 0. **The fall is a recorded miss of the 3 %**, see below | a |
| j | **Graded quarter pile**, f's deck. (j1) `.235 .125×4 \| .125×4 .5 .5`, radius 0.735 in a hole of 1 cell, so that the collar's hull just touches the pile's, as in f. (j2) `.5 \| .125×4 .5 .5 .5`, full radius 0.5 cell | each × 4 bases | no corrected node on the axis; fall ± 3 % in j1, and in j2 with gimp. The other falls of j2 are printed: the collar's hull reaches 0.095 `h` into the pile there (A4.6) | f; b |
| j′ | round piles of equal, fine particles in full holes: 4 per cell and direction (radius 0.5 and 1 cell, bspline2; 1 cell, bspline3) and 8 (0.5 cell, gimp). *Added on the same day, after the runs below:* full holes with the collar's rim off the grid line, 2 per cell (gimp 1/4, linear 1/2, bspline2 0 and 1/2 cell), and j2 in gimp with the rim at 1/4 | 9 | nothing: printed as the measured limits of A5.5 | – |
| k | **Graded slab on a roller base**, c's deck, slab `… \| ` block. μ 0.3 on the advised thickness: `.5 .25 .25 \| .25 .25` (1 cell: gimp, linear), `.5 .5 .25 .25 \| .25 .25` (1.5: bspline2), `.5 .5 .5 .25 .25 \| .25 .25` (2: bspline3). μ 0 on half a cell: `.25 .25 \| .125×4` | 4 + gimp, bspline2 | slide = closed form ± 3 %; corrected normals within 10°, turn 5° or less | c |
| l | **The friction warning** (A5.4) | – | silent: a wall beside its backfill on `fix ymin xy`, 4 bases; the gimp slab of 1 cell. Said, with the right count: a real loss that comes later in the wall's model; the seven slabs of section 11 that lose friction; a block 1000 times lighter than its slab | exact |

(In k the list is slab | block, both from the roller base upwards.)

*j1 was corrected before any run of it:* it was registered as `.5 .125×4` with every ring moved inwards by 0.265 `h`, which puts
the innermost particle on the other side of the axis. The innermost ring is now as wide as what is left of the radius. The
outer rings, the hole and the band are as registered.

**i′, where the missing fall goes.** The review's deck i3 with the sheet starting at the block's top keeps 0.9339 of the free fall
under the new rule, on the oracle, with no corrected node on the plane. All of the loss is at the free nodes x = 1 cell of
the block's upper edge, 95 % of it between steps 267 and 323, when the sheet's lower end passes that edge. The block hangs on its
far side. Under its own weight its upper edge leans 0.024 `h` towards the sheet by then (0.027 `h` at step 310; measured on
the same deck with the sheet out of reach). So the sheet does not slide past a flush face, it catches a small ledge. The
rows of centres are 0.125 `h` apart, the ledge is a fifth of that, and the closest-point direction leans by
up to 36° (76 % of the braking impulse comes from normals between 15° and 35° off). With rows 0.5 `h` apart the same ledge gives 18°, and
the fall is right. The missing fall is therefore the ledge, seen through the corner directions of A3.10 ("Constant `lp`"),
and not the rule at the held nodes. i3 itself starts with the faces side by side over a full cell, so no edge passes
another one. `.5 .25 .25 | .25 .25` keeps 0.9688 for the same reason
(95 % of its loss between steps 338 and 387).

**Which decks have a number already.** "Today" is the engine with A4.2 (`0b5479e84`).

| | Review's or earlier number today | With A5.2, before these rows were written | Never run with it |
|---|---|---|---|
| i1 | 0.0862 (gimp), 0.1301 (bspline2) | 0.9999 (gimp; the review's oracle, and the scratch model) | linear, bspline2, bspline3 |
| i2 | 0.9979 (gimp), 0.0908 (bspline2) | – | all |
| i3, i4, i5 | –. A sheet of `.5` against `.125×4` gave 1.0007 and 1.0006 | – | all |
| i′ | 0.9232 and 0.9688 (gimp); −0.0112 and 0.9839 (bspline2) | 0.9339 (`.125`); 0.9688 has no corrected node on the plane today either | – |
| j1 | – | only the verdict at the axis, on paper | all |
| j2 | 0.0042 (gimp, this author) | 1.0025 (gimp, scratch model) | linear, bspline2, bspline3 |
| j′ | 0.098, 0.015, 0.083, 0.005 (this author) | the same rule for equal particles | – |
| k | – | – | all |
| l | the wall takes the warning at step 1; the gimp slab gets it at step 31 | – | – |

*(This table is the state at registration. The next part has what was run afterwards.)*

**Tiers.** Always on: i1 gimp, i2 bspline2 (the test with one held component), j2 gimp (with two), l, the new C0 cases and one
node per mutant. The rest needs `LADRUNO_MPM_GATES=1`.

**The mutant `largest`** (oracle only) is A4.2 as first written. It must fail i1 and j2 in gimp, and the nodes built for it.

### What the rows give before the engine has A5.2

**Problems first.**

- **j1 in bspline2 misses its band under the new rule: 0.576** (scratch model). It is a recorded miss, strict, with the axis clause
  still asserted: no node of the axis is corrected in any step. The missing fall is at the nodes one grid level above the
  collar's rim (97 % of the braking impulse, a bit more than half of it on the two symmetry planes). With the rim half a
  cell higher the same deck gives 1.002. Making the pile 0.015 or 0.035 `h` thinner does not help (0.613, 0.647).
- **The round pile is a worse limit than A4.6 says, and not only in bspline2.** The place of the hole's rim in the grid decides. A
  pile of 0.5 cell with 2 particles per cell that fills its hole keeps 0.020 of the free fall in gimp with the rim 1/4 cell
  above a grid line, and −0.098 in linear at 1/2; A4.6's 1.002 for those bases was measured with the rim on a grid line.
  This is the engine as it is, with equal particles; the table is in A5.5. The rule before Amendment 3 is worse at every
  place (0.002 to 0.005), so nothing got lost. The deck of row f, 0.049 `h` thinner than its hole, keeps 0.991 to 1.006 at
  all eight places in all four bases, and row a's sheets of 0.5 and 1 cell 0.998 to 1.001. *Section 14: all these piles
  are quarter models. The full model of row f's pile sticks in all four bases.*
- **So j1 and j2 in gimp are inside the band because their rim is on a grid line.** With the rim at 1/4 cell the model gives
  −0.003 and −0.001 under the new rule, again without a corrected node on the axis. The two rows judge the rule at the axis. They do not
  show that a graded pile is safe.
- **Many fine particles lock the axis itself**, also when they are all of one size (j′: 0.015, 0.083, 0.005). A5.2 cannot see
  this: the hulls overlap in the plane of the held components.

**Under the new rule**, gimp and linear on the oracle, the B-splines on the scratch model that reproduced the engine's numbers for the
old rule. No node of a plane or an axis is corrected in any of them.

| | gimp | linear | bspline2 | bspline3 | Engine today (A4.2) |
|---|---|---|---|---|---|
| i1 | 0.9999 | 0.9999 | 0.9988 | 0.9980 | 0.086, 0.9999, 0.130, 0.107 |
| i2 | 0.9979 | 0.9976 | 0.9943 | 0.9911 | 0.9979, 0.9976, 0.091, 0.079 |
| i3 | 1.0005 | 1.0006 | 1.0002 | 1.0002 | 0.9994 with 1318 corrected node-steps on x = 0, 1.0006, −0.065, −0.032 |
| i4 | 0.9848 | 0.9857 | 0.9892 | 0.9877 | the same four |
| i5 | 0.9988 | 0.9986 | 1.0002 | 1.0002 | the same four |
| j1 | 1.0023 | 1.0020 | **0.5761** | 1.0021 | 0.156, 1.0020, 0.028, 0.043 |
| j2 | 1.0025 | 1.0025 | 0.1649 (no band) | 1.0020 (no band) | 0.004, 1.0025, 0.006, 0.010 |
| k, μ 0.3 | 1.0114 | 1.0111 | 1.0097 | 1.0087 | the same four; normals within 2.4°, turns 0.36° |
| k, μ 0, half a cell | 1.0010 | – | 1.0010 | – | 0.012 and 0.014 |

i′: 0.9339 and 0.9688.

**Nothing that existed changes.** The oracle evaluated both versions of the test at every held node of the thirteen older C0 cases
and of the eleven N17 decks it can run (67 552 held nodes, 45 961 of them held-flat). No verdict differs. The nearest one is
0.020 `h` away from the limit. The stored numbers of the older C0 cases are the same bytes.

**The mutant `largest`** on the oracle: i1 0.0862 (296 corrected node-steps on the plane), i3 0.9994 (1318), j1 0.1559 (1025),
j2 0.0042 (1681). It fails all four, and both nodes built for it. In i3 only the clause about the plane sees it. These are the engine's
numbers of today to every printed digit.

**C0** has two new cases, 115 tests in all. `c0_heldgraded_2d_gimp`: one held component, fine and coarse particles, three
held-flat nodes in each of three steps, of which the older test misses 1, 3 and 2. `c0_heldcorner_3d_gimp`: two held components, a
face at 35°; the older test misses 1, 3 and 3 of three nodes, and so does one axis at a time. No particle starts or comes
to the edge of a node's support, so noise of 1e-14 in the input changes no flag. The engine of today agrees with the oracle's
`largest` on both to 1e-12, so A5.2 is all that is missing there.

**The hosted Linux failure** was the test and not the engine: `test_oracle_reproduces_the_case_file` asked numpy for the same last
bits on another machine. It now compares by C0's own rule (counts and flags exactly, the rest to 1e-12 of the field group).
Without AVX2 and FMA3 all but one of the cases differ from the file, by at most 5e-14 of a group. No other test of this
branch compares the oracle with stored bits; the other exact comparisons are within one process.

**Red on the engine of today** (`0b5479e84`), all for the missing A5.2 or A5.4 and for nothing else:

- C0: the 4 engine tests of each new case (8 of 115);
- N17, always on: i1 gimp, i2 bspline2, j2 gimp; the silent wall and backfill (4 bases); the loss that comes later; the gimp slab of
  1 cell; the count on bspline2 1 cell and bspline3 1.5 cells (13 where 11 count); the limit at 0.9e-3 of a particle; the
  corner of two rollers: 13 of 61. In the long tier also i1 and i2 in bspline3, i1 in bspline2, i3 in gimp and the
  B-splines, i′ `.125`, j1 in gimp and the B-splines, j2 in the B-splines, k with μ 0 (2).

### Instructions for the C++ author

Written from Amendment 5 and this section, without the oracle.

| File | Change |
|---|---|
| `…/LadrunoMPMContact.h`, `contactHeldFlat` | A5.2 in the order of A5.3. `y^h`, `e` and the case of `OVERLAP` stay |
| the same, the contact loop | the count of A5.4: at a flag-5 node of a row with μ > 0, at least one free component, both masses above `1e-3 · max m_p` of the particles of that field at the node. Formed per node in the threaded loop, summed after it in ascending node order. The flag-5 nodes that come from `|y′| ≤ 1e-6·|y*|` count by the same rule |
| `…/LadrunoMPMCore.h` | the comment of `nHeldFriction` (A5.4 instead of "those of a row with mu > 0"). The comment of `Ed` says "the energy the correction dissipated"; it should say: `Amendment 3 (A3.7): the net work the contact takes out of the two bodies` |
| `…/LadrunoMPMPattern.cpp` | nothing but comments: the line of the warning stays, `<n>` is the new count |
| `232a_mpm_contracts.md`, under the series table (near line 647) | "Value 21 of `mpm debug contact` (`nHeldFlat`) is in no series." |
| `232_ladruno_mpm_guide.md` | the sentences below |
| `Ladruno_scripts/mutation_gate.py` | the floors, below |
| ledger fragments of WP-319 | the trap: a limit taken from the largest particle in the window makes a coarse particle behind the face decide for the fine ones in front |

No new mutant code. HELDNOISE (28) has no held-flat test, so A5.2 does not reach it: value 21 and the count stay 0, and it never
prints the friction warning. OLDNORMAL (26) the same. NOFALLBACK (27) keeps flag 5 as it is.

**Floors.** They only go up; measure them on the mutants of the new engine.

- HELDNOISE, default tier: 38 of 61 (0.623), measured on the mutant that is already built. Floor 0.62 instead of 0.47. `must_kill` gets
  `::test_n17i_graded_half_sheet[i1-gimp]`, `::test_n17i_graded_half_sheet[i2-bspline2]` and
  `::test_n17j_graded_quarter_pile[j2-gimp]`.
- C0 has 115 tests instead of 99. Put into copies of the oracle, NORMALFLIP, NOFRICTION and NOAPPROACH each change all four outputs of both
  new cases. Expected: 60 (0.522), 56 (0.487) and 44 (0.383) of 115, against floors of 0.52, 0.48 and 0.36.

**The guide** (`232_ladruno_mpm_guide.md`, the list "Limits"). The sentences registered here were pasted and are corrected in
the guide; take them from there. Four statements in them were wrong, and section 14 has the measurements:

- "Leave 0.3 cell between the pile and its hole … at least 95 % of the free fall in every basis and at every place": no
  clearance is known to be safe;
- "falls freely or not at all": 0.72, 0.57 and 0.52 occur in the same table;
- "nearly stopped" for square piles at 0.03 to 0.92: held back, in some cases nearly stopped;
- "only about 25 to 40 % of the friction acts": a third to a half.

**What to run again:** C0; N17 in both tiers; `test_ladruno_mpm_contact_normal.py` (N1 to N16, the held nodes of N15); the restart, output
and thread tests of section 10's list; the contact mutants. C5 has no held-flat node under A4.2; read value 21 once more, because A5.2 can only
add some.

## 13. Amendment 5 on the engine (2026-12-24), and the gates run again

Engine commit `25b871b48` (Amendment 5 of the interface), Windows, MSVC, all targets; the tests of `bec17ecc0`, which changes only
texts. "Before" is the engine of section 11, `0b5479e84`. No band and no test changed. What was not run is at the end.

**The misses.** Section 12's three recorded misses are still misses on the engine, and so are the older ones, with the same numbers:

| Row | Band | Engine | In the tests |
|---|---|---|---|
| N17 j1, graded round pile, bspline2 | 3 % | **0.5761**; the axis clause holds | strict xfail |
| N17 i′, sheet that starts at the block's upper edge, gimp | 3 % | **0.9339** (`.125`), **0.9688** (`.25`); no corrected node on the plane | 2 strict xfails |
| C5, P at a/16 | 2 % | **0.964** at the first settled block end, 0.87 s; 0.993 at C5b's, 1.87 s | strict xfail |
| C5, convergence clause | both errors smaller at a/16 than at a/8 | **not met**: a 0.018, p0 0.009 at a/16; 0.0045 and 0.0050 at a/8 | strict xfail |
| N4, rolling disc, R/h 4 and 8 | 5 %, gated at R/h = 16 only | 0.594 and 0.521 (R/h 4), 0.879 and 0.924 (R/h 8), gimp and bspline2 | 4 strict xfails |
| N9, slide of 0.5 s at dt/2 | 3 %, gated at 1 s only | 0.964 | strict xfail |
| N8, V5 staircase | reported | not run again | not a test |

Results without a band that are far from the truth. In all of them a body hangs although nothing holds it:

- **Round piles in full holes (A5.5)**, quarter models; section 14 has the full ones. With the rim of the hole off the grid line 0.0203 (gimp, 1/4), −0.0984 (linear, 1/2) and
  −0.0014 (j2 in gimp, 1/4), with no corrected node on the axis. With fine particles of one size 0.0977 and 0.0148 (bspline2, 0.5
  and 1 cell), 0.0829 (bspline3) and 0.0046 (gimp, 8 per cell); in the last three the axis itself is corrected. j2 in bspline2 gives
  0.1649. So j1 and j2 pass in gimp because their rim is on a grid line, as section 12 says.
- **c′ and b** of section 11 are what they were: friction that the support takes (#1475), and the pressed sheet at 0.902 and 0.955.

**N17's graded rows give the table of section 12 to its last printed digit**, all 36 falls and slides of i, i′, j1, j2 and k. No node
of a plane or an axis is corrected in any deck of i, i′, j1 and j2, and in k the normals stay within 2.4° and their turns within 1.2°.
The printed lines of the older rows a to g are the same text as before. The file has 213 tests: 210 pass and 3 are the misses above. 61 of
them run in the default tier.

**The other gates.**

| Gate | Result | Against the engine before |
|---|---|---|
| C0 | 115 of 115, to 1e-12 | the two graded cases are in; the engine before fails their 8 engine tests (section 12) |
| N1 to N16, both tiers | 122 passed, 2 skipped (h/2 is registered for gimp only), 5 xfailed (the rows above) | all 117 printed result lines are the same text |
| C2, C3, C4, C6 to C9 | 18 of 18: momentum 1.7e-15 (C2) and 2.8e-15 (C6); restitution 0.800, 0.891, 0.901; slide 0.9783 m over 0.9768, stick 0.00036 m | every printed line is the same text |
| C1 (`…_contact_engine.py`) | 11 of 11 | the same |
| C5 at a/8 (reported) | 1.0141, 1.0045, 0.9950 at 0.99 s; C5b 1.0102, 1.0055, 0.9948 at 1.23 s; value 21 is 0 in all 15 375 steps | every printed digit is the same |
| C5 at a/16 | **0.9641**, 0.9822, 1.0090 at 0.87 s; C5b 0.9932, 1.0073, 0.9985 at 1.87 s; value 21 is 0 in all 46 750 steps | every digit is the same, both readings |
| Restart in mode F, and matrix-free in mode A | 75 of 75 and 26 of 26, Python and Tcl | the same counts |
| Output series, contracts, threads | 58, 39 and 29, all pass | the same counts |
| The four rows above but C5, and all other MPM test files, default tier | 47 files, 1198 tests: 1119 passed, 62 skipped, 17 expected failures of other WPs | the same counts, file by file |

**C5 has no held-flat node under A5.2 either.** The new test can only add some, so value 21 was read after every step of both decks. The
pair nodes on the fixed planes were looked at too: 30 788 records at a/8 and 93 565 at a/16, all of them corrected (flag 3) or gap-open (flag
4), none with flag 5. Both runs used the test file's own runner from a script, not pytest.

**N10, the mutants**, all built from `bec17ecc0`.

| Mutant | Killed | Before | Floor | Who survives |
|---|---|---|---|---|
| HELDNOISE | 38 of 61 (0.623) | 16 of 34 | 0.62, was 0.47 | 13 oracle tests, the 6 of the restart warning, d at 15°, the ledge, the thick slab, the particle that leaves the grid |
| NORMALFLIP | 60 of 115 (0.522) | 52 of 99 | 0.52 | the 55 tests of C0 that run without the engine |
| NOFRICTION | 56 of 115 (0.487) | 48 of 99 | 0.48 | the same 55, and the 4 of the μ 0 deck |
| NOAPPROACH | 44 of 115 (0.383) | 36 of 99 | 0.38, was 0.36 | the same 55, and the same 16 of the decks without a separating node |
| OLDNORMAL | 19 of 32 (0.594) | the same 19 | 0.59 | as in section 5 |
| NOFALLBACK | 5 of 32 (0.156) | the same 5 | 0.15 | as in section 5 |
| RSTFRESH | 35 of 58 (0.603) | 12 named kills | 0.46, was 0.17 | the elastic (G2 too), two-phase and mode-A restarts, the refusals, `mpm reset` after a restart |
| RSTNOTALLY | 18 of 58 (0.310) | 12 named kills | 0.23, was 0.17 | the decks without contact, the refusals, `mpm reset` after a restart |
| RSTNOROWS | 22 of 58 (0.379) | 12 named kills | 0.29, was 0.17 | the decks without contact, the refusals |

- HELDNOISE: 8 of the 38 kills are motions, 30 are the count of the flag-5 nodes and the friction warning. `must_kill` names the eight:
  the five of before and i1 gimp, i2 bspline2, j2 gimp. In the long tier it turns 17 of the 20 decks of i, all 7 of j that pass, and 3 of 6
  of k red; over both tiers the file scores 87 of 210 (0.414), so the floor holds for the default tier only.
- The restart mutants were owed since `unpackState` reads six more tallies. All twelve tests of `test_g1_python` die in each of them, as
  `must_kill` asks. These are the first scores of the whole file (#1300 had prevented them); it has 75 tests now, 70 when the floor was set. 58 of
  them count, because a mutant build has no `OpenSees.exe`. The new floors leave room for a run with the unmutated `OpenSees.exe` beside
  the mutant and for a machine with fewer than 8 threads.

**The hosted Linux failure (C0 against its stored file).** 115 of 115 pass in each of these, with the engine half running:

| numpy | Kernels | Cases not bit-equal to the file | Largest difference, relative to its field group | The older, bit-exact test |
|---|---|---|---|---|
| 2.5.1 | this machine's | 0 of 15 | 0 | passes |
| 2.5.1 | Nehalem, without AVX2 and FMA3 | 15 | 4.7e-14 | fails 14 |
| 2.3.5 | this machine's | 3 | 1.0e-15 | fails 3 |
| 2.3.5 | Nehalem, without AVX2 and FMA3 | 15 | 4.7e-14 | fails 14 |

The tallies, which are compared with their own value and not with a group, differ by at most 9.4e-16. So 1e-12 leaves a factor of 20.
What moves the bits is OpenBLAS's kernel: numpy 2.3.5 without AVX2 and FMA3 but with the Haswell kernel gives the 3 cases, the Nehalem
kernel alone all 15. numpy 2.5.1 no longer knows the names AVX2 and FMA3 in `NPY_DISABLE_CPU_FEATURES`; there the group is called `X86_V3`. The other
test files that this branch adds or edits were run with numpy 2.3.5 and the older kernels too, and nothing fails: N1 to N17 and the output
series in the default tier, the 47 oracle tests of N1 to N17 in both tiers, C1, the settling rule of C5, and G1, G4 and G5 of the mode-F
restart in Python. Hosted Linux itself has not run this commit.

**Not run in this step:** N8, the six extra rolling cases at R/h = 16 of section 5, C11 and N11 (the cost; the machine was busy), the bonded
control of C5, the long tier of the files that are not about contact, the other MPM mutants (ZERO, SCALE, IDENT, RSTNOMF, GVSTARTLESS,
RSTSILENT), hosted Linux, and the name of code 28 in Tcl.

## 14. What the rule does not do (2026-12-24): piles, corners, ledges and long particles

An independent review of Amendment 5 and a design study for #1480 found no error in the rule as written, but false and
missing statements about its limits. The advice for round piles was the worst of them. The rule and the engine do not
change (`25b871b48`). The limits themselves are in A5.5; here is what was wrong, how it was measured, and what was tried.
All numbers are the engine's unless marked "model", and falls are over the free fall.

**The advice for round piles was false.** Section 12, A5.5 and the guide said that 0.3 cell of clearance frees every round
pile of 0.5 to 2 cells radius, from 160 runs. Three things were wrong with it:

1. *All of them were quarter models.* The full model of the same pile can stick where the quarter falls. N17 f's pile
   gives 1.002 to 1.003 as a quarter and 0.013 to 0.025 with its mirror images in place of the symmetry planes, in all
   four bases. In the quarter the nodes on the axis have two held components and are held-flat. In the full model nothing
   is held there, the collar's hull contains the pile, and the gradients of A3.4 give the axis itself as the normal: in
   gimp the axis has 750 node-steps with that normal, 626 of them corrected.
2. *Their particles were coarse:* 2 per cell and direction, and 4 only up to a radius of 1 cell. The review ran 4 per cell
   at 2 cells (0.792 in bspline2, 0.066 in bspline3) and 8 at 1 cell (0.640 in bspline2).
3. *In 96 of the 160 runs nothing held the collar.* The deck's grid ended 1.2 cells outside it, beyond the reach of most
   bases, and the collar fell with the pile: wholly in gimp and linear, by 95 % in bspline2 and 33 % in bspline3 (radius
   0.5 cell, 2 per cell). These are the decks with a radius of 0.5 cell and the one of 1 cell with 4 particles per cell.
   The scan of the rim at 1 cell without clearance had the same fault in gimp and linear. With the collar held, 1 cell and
   4 per cell give 0.603 in gimp and −0.091 in linear, where those runs had 1.002.

`graded_pile` now ends the grid less than a cell outside the collar, and `collar_stays` refuses a run whose collar moved.
No deck of N17 changed: all 89 are the same data as before, and their collars move by less than 0.02 cell.

**What the needed clearance depends on.** Finer particles need more. The radius works in both directions: in full models
the thin pile is the worst, in quarter models with the B-splines the wide one. The width of the collar matters little:
from 1 to 3 cells the fall goes from 0.90 to 0.88 (bspline2, 1 cell, 4 per cell), from 0.82 to 0.78 (bspline2, 2 cells)
and stays at 0.06 to 0.07 (bspline3, 2 cells). The large effect that the review saw was the loose collar again (0.558 with
1.5 cells; 0.061 once it is held).

**Which full pile is which.** The study's full pile "of 1 cell" has a **hole** of 1 cell and a pile of 0.7 cell: 0.081 in
gimp and 0.042 in bspline2 with 0.3 `h`, repeated here. If the pile itself has a radius of 1 cell, gimp falls freely with
that clearance and bspline2 at 0.87. The table in A5.5 names the radius of the pile. Its collar is 2 cells wide, but 1.5
for the pile of 0.5 cell with 0.6 `h`, so that the grid holds it.

**The older engine** (before Amendment 3) is not better on the whole. N17 f's pile sticks in it as a quarter and as a full
model (0.002 to 0.015), and full piles of 1 and 2 cells give 0.002 to 0.87. In bspline3 it is less bad in some of them:
0.365 against 0.069 at 2 cells without clearance. Both are stuck.

**Square corners.** The study's decks were run again on the engine: 14 blocks along a wall and a floor, 15 piles in a
blind hole, 100 square piles. Where the same deck was compared they agree with its model to 0.003. The study also found
that A3.4 is only half of the cause; the other half is A3.3 (A5.5). No candidate rule was good enough: the best one frees
piles, blocks and blind holes, but slows a block on a staircase slope from 0.635 to 0.215 of the closed form at 20 degrees
(gimp, model). So #1480 stays open.

**A thin ledge at a held node** (#1486). A5.2 takes the bodies for flat while one reaches under the other by less
than a quarter of the two particle widths together. A tighter rule was tried on the model: *no particle centre of one body
may lie inside the other body's extent*. **Do not put it in as it is.**

| Deck (model) | A5.2 | Tighter rule |
|---|---|---|
| sheet of 0.5-cell particles on a ledge of one column, slot 1 cell wide, size ratio 1 and 2, gimp and linear | 0.018 to 0.061 | the same |
| the same, ratio 4 and 8 | **1.0008**, falls through | 0.004 to 0.017, stops |
| graded sheets i1 to i5 and i′, slabs k, pile j1 (not in every basis) | section 12 | the same to every printed digit |
| graded pile j2, gimp | 1.0025 | **0.0042**, locked on the axis |
| graded pile j2, bspline2 | 0.165 | 0.006 |
| random touching rows, size ratio 4: flat pairs missed | 32 of 1499 | 184 of 1499 |
| the same, ratio 8 | 66 of 1487 | 272 of 1487 |
| the same, ratio 2, pressed together by 0.02 `h` | 5 of 1512 | 109 of 1512 |

(The value of a stopped sheet is where it is on its rebound at 0.25 s.) The reason for the lock: with two held components
the direction `e` joins particle centres and leans when sizes alternate along the face, and the tighter rule has no room
for that lean. A rule for one held component alone was not tried. One that adds the tighter test only between particles
that face each other misses no more of the random rows than A5.2 as long as they just touch (32 and 66), but it was not
run on any deck.

**Long particles** (#1487). A3.6's half-extent closes the gap for leaning directions once a particle is longer
along the face than √2 times its width (A5.5). N13 has such particles (2 to 1) and passes, because its block slides on a
slab without passing an edge.

**The friction share.** On the slab of half a cell with μ 0.3 the friction that acts is 0.33 to 0.46 of the full one
between 0.3 and 0.5 s, over the four bases. "25 to 40 %" had no measurement behind it. With larger μ the share rises in
time, up to 0.93 for μ 0.5, while the block slows down or rings (A4.6).

**Tests.** `tests/test_ladruno_mpm_contact_limits.py` holds these limits as strict xfails, the first two beside the same
deck where the rule works, so a repair shows up as a failure of the test. It scores no mutant.

| Test | Tier | Passes | Strict xfail |
|---|---|---|---|
| ledge of one column between two rollers, gimp and linear | default | size ratio 1 and 2: the faces overlap by 0.009 and 0.036 `h` at most (limit 0.1, N12's) | ratio 4: falls through |
| half sheet past its neighbour's edge, gimp and bspline2 | default | square particles: 1.0004, 1.0001 (0.98 to 1.02) | twice as long: 0.056, 0.091 |
| round piles without friction | long | – | quarter, 2 cells, 4 per cell, 0.3 `h`, bspline3: 0.066; full, N17 f's pile, gimp: 0.017 |

**Not run:** bspline3 in the blind hole and in two of the four blocks along a wall and a floor; rim places other than 0
and 1/2 in the full models (with 4 particles per cell only 0); any friction in a pile. Full piles of 2 cells with 4
particles per cell ran in one other deck only, with 0.3 `h`: 1.00 in gimp and linear, 0.22 in bspline2, 0.06 in bspline3.
