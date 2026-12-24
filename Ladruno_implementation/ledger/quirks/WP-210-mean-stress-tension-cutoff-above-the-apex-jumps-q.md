---
wp: WP-210
title: "A mean-stress tension cutoff ABOVE the cone apex that collapses the stress to p_cut*I makes sigma(eps) jump at p_tr = p_cut"
date: 2026-11-09
status: "fixed-by WP-1368 (the last jump, with the hardening cap active)"
---
### Footing BVPs stall with "material refused" on a mesh that converged when coarser

- **Bites:** a (p, q) cone model with cohesion has its apex at p = -c cot(phi). A tension
  cutoff p >= p_cut = -sigma_t with the default sigma_t = 0 sits ABOVE that apex. LadrunoHS
  sent every trial with p_tr <= p_cut to sigma = p_cut*I (q = 0), which is only the exact
  return when p_cut IS the apex. Just above p_tr = p_cut the ordinary shear return keeps
  q ~ M_c a_apex (about 20 kPa for c = 10, phi = 25); just below, q = 0. Surface Gauss points
  beside a footing edge sit near p = 0, so Newton chatters across the jump. Finer meshes put
  points closer to the edge singularity and stall earlier.
- **Misread as:** "return-map refusal in the shear+cap corner". The refusals were the
  |deps| > 5 runaway-increment guard tripping on Newton iterates that had ALREADY diverged;
  the oracle solves every refused state. Read a refusal dump (st_n, eps_trial) before
  blaming the solver it names.
- **Why the gates missed it:** the tension FD row tested a trial deep in tension, where the
  collapsed map is constant, and the round-3 "apex exactness" assert pinned the wrong
  behaviour. Nothing scanned a strain path ACROSS p_tr = p_cut.
- **Fix (WP-210 round 4):** `solve_tension_corner` holds p = p_cut and keeps q continuous
  (q_tr if admissible, else the shear root at p_cut, the failure line or the non-hardening
  cap), with exact sensitivities; it steps aside when dilatancy alone lifts p above p_cut.
  The apex collapse stays only for sigma_t >= c cot(phi). Gates: kernel check cases
  `tension_corner` (FD tangent, rc 18) and `tension_continuity` (no jump along a path
  through p_cut, rc 19); oracle T2-C row and continuity scan. Mutation (old collapse) fails
  rc 18 with FD error 157.
- **Generalises to:** any multi-surface return whose surfaces intersect away from the
  model's natural corner. Test continuity of sigma(eps) along a strain path that crosses
  every surface boundary, not only FD tangents inside each regime.

#### Follow-up (WP-268)

The hand-coded `solve_tension_corner` sens is exact. The dual oracle
(`tests/ladruno_hs_dual_check.cpp`) covers all four modes: q = q_tr (mode 0), the shear root
at p_cut (1), the failure line (2) and the non-hardening cap (3). It also covers states 1e-7
either side of the shear -> tension switch. Against the dual IFT, sens and C_alg agree to
<= 4.5e-16. The apex case (sigma_t >= c cot phi) ships exactly 1e-3 C_e. That is a Newton-rate
floor in the tangent only, where the exact tangent is 0. It is kept, per WP-263's lesson
that an exact tangent can break a solve.

#### Follow-up (WP-285)

The "apex collapse stays only for sigma_t >= c cot(phi)" of round 4 was the same bug one level
down. The cutoff is p_cut = max(p_min - a, -sigma_t), so the collapse applied whenever p_cut is the
FLOORED apex p_min - a: sigma_t >= a - p_min, and by default every deck with c cot phi <= p_min
(every c = 0 deck, and the T5 deck c 0.02 / phi 27.47). The floored apex is not a point: the cone
admits q <= M_c p_min / Theta there, and with psi > 0 the dilatancy lifts p back above p_cut
(lambda_t < 0). The collapse never tested lambda_t, so sigma(eps) jumped by O(q_tr) at p_tr = p_cut
(12.19 kPa at p0 0.5, q_tr 20) and the associated T5 Prandtl strip walled at s/B ~ 0.001. WP-285 G07
deletes the collapse: every p_tr <= p_cut trial goes through `solve_tension_corner`, with the
consistent tangent, plus the owner's 1e-3 C_e floor at the fully detached returns (modes 2 and 3,
and mode 0 where the cap has collapsed to the apex, q_lim = 0, the stress-free c' = 0 point)
in both apex cases (the 1e-3 C_e that this section kept is now that floor: the exact tangent at the
floored apex is not 0 but the corner's, which in modes 2 and 3 annihilates the meridional plane).
The round-4 gates did not see it: the continuity scan ran above the apex only, and kernel_check's
apex block (exit 7) pinned sigma = p_cut I. Quirks `WP-285-hs-floored-apex-tension-skips-lambda-t`
and `WP-285-hs-detached-tension-corner-tangent-is-singular`.
The cap-on associated T5 wall (#1264) is a different mechanism (regime chattering, no jump); on
WP-285 pin 14c6fa0cc it still walls, later (s/B 0.0028825, 45.25 kPa; comment on #1264).

#### Follow-up (WP-317)

One jump is left, with the hardening cap active. The cut is tested on the trial only. A trial just
above it goes to the shear + cap corner (regime 4), whose plastic compaction can bring p below the
cut; a trial just below it returns p = p_cut with q on the un-hardened cap. So sigma(eps) jumps at
p_tr = p_cut: one LadrunoBrick from 2 kPa, c 10, phi 20, E50 30000: 0.55 kPa across a strain
difference of 1e-15 (regime 4, p -0.146 kPa, to regime 6, p 0). With `-sigmat 1000` (cut at the cone
apex) or `-tension rankine` there is no jump.
- **Bites:** any static solve with c > 0 and a free surface. In a strength reduction of a slope the
  points beside the crest flip between the two regimes with period 3, 0.1 to 0.4 kN stay out of
  balance, and Newton gives up long before the slope fails (F 1.125 instead of 1.35 at 40 x 20).
  A smaller step, `-cornerSens dual`, a line search or a modified Newton do not help.
- **Do this:** find the factor with the transient march of the 210 plan, "Strength reduction". In a
  static analysis use `-tension rankine`, or `-sigmat` above c cot(phi) if tension is acceptable.
- Same cause as #1368 (the cut is not enforced after the cap regimes); the kernel is unchanged here.

#### Follow-up (WP-1264)

The WP-285 follow-up above says of #1264 "regime chattering, no jump". There is a jump, but not at the tension cut: a
failure return was accepted outside the shear surface (quirk `WP-1264-hs-failure-return-outside-the-shear-surface`).
WP-1264 fixes that and does not touch the tension corner. The jump of the WP-317 follow-up is another one
(#1368, next follow-up). With WP-1264 alone the T5 cap-on leg of #1264 (B/16) reaches its limit load, 159.2 kPa.

#### Follow-up (WP-1368)

The last jump is gone. In the corner the cap hardens now, with the same law as in the cap regimes (modes 3 cap,
4 shear and cap, 5 failure line and cap), and a cone return that ends below the cut, or finds no solution, is handed to
the same corner. The point of the WP-317 follow-up: 0.55 kPa before, 1.4e-11 kPa after (kernel_check exit 68).
- **What it cost before:** a stress-free cohesive point (c 20, phi 25) carried 1.5 kPa in simple shear instead of
  17.5 kPa, because its cap never moved. The slope of the WP-317 follow-up stopped at F 1.125 in a static loop; it
  reaches 1.3625 (40 x 20).
- **What changes for a user:** the default cut is on the mean stress, so a shallow cohesive soil can carry tension in
  one direction, and more of it than before: 15.3 kPa instead of 6.4 kPa for c 20, phi 25 under 2 kPa of vertical stress,
  pulled 1 % sideways. `-tension rankine` is the option for no tension. There is no switch for the old result.
- **Why the gates missed it:** the continuity scan of round 4 had a cap that never bound. Scan the crossing with every
  hardening surface active, not only with the one that was at fault.
- **One limit is kept on purpose:** with c = 0 a step that starts below p_min (a stress-free point) keeps the frozen cap,
  also inside `-substep`. A hardening cap accepted a load of 0.05 kPa there with a heave of 1.3e-4 and gave no message. A
  jump of the size of p_min is left where the failure line at the cut has its minor stress under the floor (c = 0 with
  psi > 0, c below about 0.5 kPa).
