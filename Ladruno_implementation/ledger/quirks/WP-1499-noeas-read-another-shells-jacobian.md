---
wp: WP-1499
title: "ASDShellQ4 -noeas with -drillingStab below 1: before #1570 the result depends on the other shells of the model"
date: 2026-12-27
pr: "#1570"
status: "fixed-by WP-1499"
---
### `ASDShellQ4 -noeas` gives another result when an unconnected shell is added, or on another number of threads

- **Bites:** builds without #1570 (merged as `0997e3845`), shells with `-noeas` and
  `-drillingStab` below 1; the default is 0.01. Not `-noeas -drillingNL`: that option sets the
  stabilization to 1. Not the default shells with enhanced strains.
- **Why:** `calculateAll()` built the drilling matrix at the centre, `Bd0`, before it had
  computed any Jacobian. `jac` is shared by all shells of a thread, so it still held the last
  Gauss point of the shell before. `Bd0` has the weight `sqrt(1 - drillingStab)`, zero at 1. With
  enhanced strains the derivatives are overwritten afterwards.
- **Size:** one elastic 1 x 1 m shell plus an unloaded one 100 m away: +0.017 % of the
  displacement if the other is 4 m wide, -0.67 % if it is 0.1 m wide, the same bits if both are
  equal. So it takes shells of different size or shape: a uniform grid hides it, up to round-off.
- **Threads:** the shell before depends on the scheduling, so the runs do not repeat. Wall of 36
  equal shells, 4 threads against 1: 0 of 6 runs gave the same bits (about 1e-13 apart); with
  `-drillingStab 1.0`, 6 of 6.
- **Seen in practice:** WP-260i, 2026-12-27, a wall building with `-noeas` and linear drilling on
  build `685818f8d` (without the fix), first gravity step: `Newton` fails in 6 of 6 runs on 16
  threads and in 1 of 1 on 4 threads (`NormDispIncr` stays at 0.9 after 30 iterations); it
  converges on 1 thread, and on 16 with `-drillingNL`. **Reported, not confirmed** as this bug:
  a build with the fix and one other change converges on 4 threads, a clean one has not been run.
- **Fix/status:** fixed by #1498 in #1570: the centre computes its own Jacobian. On an older build
  use `-drillingNL` or `-drillingStab 1.0`; both change the drilling stiffness, so compare only
  runs with the same option. Test: `tests/test_wp1499_asdshell_state.py`. Learned 2026-12-27.
