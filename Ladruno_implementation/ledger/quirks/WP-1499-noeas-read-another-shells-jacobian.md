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
- **In a real model** (wall building, `-noeas` with linear drilling, WP-260i and WP-1573, 2026-12-27):
  - **One thread: wrong with no warning.** First period 1.926 s instead of 1.984 s, roof
    displacement of the first ramp step 6.4 % too small.
  - **It grows once the wall yields.** The same pushes on `685818f8d` and on `0997e3845`, step by step:
    displacements 6 to 9 % too small up to about 0.2 m, then 25 % at 1.3 m on the ramp, and 28, 46
    and 61 % at 0.8, 1.8 and 3.1 m in the static push. The growth is that of this bug, not of the
    other changes between the two builds: with `-drillingNL`, which it does not reach, both give the
    same roof displacement to 0.1 % from 70 mm on, static and ramp.
  - **Several threads: gravity does not converge.** `Newton` failed in 6 of 6 runs on 16 threads and
    in every run on 4 (`NormDispIncr` stays at 0.9 after 30 iterations).
  - **`-drillingNL` is not affected,** on the same old build: over 24 ramp steps the roof
    displacement on 1 and 16 threads agrees to 6e-9, and the period is the same.
  - **Isolated:** two builds that differ only by the commit of this fix (`0b7dc9f6b`,
    `bf1665f80`). With it, 1 and 4 threads converge to the same bits, those of `0997e3845`.
    16 threads were not run with the fix.
- **Fix/status:** fixed by #1498 in #1570: the centre computes its own Jacobian. On an older build
  use `-drillingNL` or `-drillingStab 1.0`; both change the drilling stiffness, so compare only
  runs with the same option. Test: `tests/test_wp1499_asdshell_state.py`. Learned 2026-12-27.
