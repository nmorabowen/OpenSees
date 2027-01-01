---
wp: WP-1677
title: "Default ASDShellQ4 in walls that crack: what it costs, and how far two runs of the same wall differ"
date: 2027-01-01
pr: "#1699"
---
### Two runs of the same cracked wall with the default `ASDShellQ4` differ by a few kN

- **Bites:** comparing curves of two builds, or of two models that should be the same. An explicit 12 x 12 wall with
  implicit `ASDConcrete3D` layers, its nodes moved by 1e-13: up to 3.2 kN between two runs before the first broken bar,
  0.8 in the median of 45 pairs. It is not a bug of the second build. Move the nodes of the first one and look at its
  own scatter before you blame the change.
- **Why:** some solves inside the shell end at their limit of 25 iterations (quirk of WP-1499), and round-off decides
  where. With 200 iterations the same wall repeats itself within 0.4 kN, but on a curve 2.8 to 6.5 kN away from that
  with 25.
- **What it costs,** seconds for that explicit wall, alone on one core (Ryzen 9 5950X):

  | layers | `0997e3845`, before WP-1573 | WP-1573 | WP-1677 | `-noeas` |
  |---|---|---|---|---|
  | implicit | 12.2 | 71.1 | 34.3 | 9.6 |
  | `-implex` | 18.1 | 27.1 | 22.7 | 16.0 |

  Eight implicit distorted walls with `KrylovNewton` for a refused step take 43 % less than with WP-1573.
  For a wall that cracks `-noeas` stays the cheap choice.
- **Which layers gain most:** those on `PlaneStressMaterial` (any 3D law under `PlateFromPlaneStress`, `-crackPlanes`
  too). Laws with plane stress code of their own (`ASDConcrete3D -nativePlaneStress`, `LadrunoRCConcrete`, `LadrunoJ2`)
  and 3D laws put straight into a `LayeredShell` (`PlateFiber`) gain only by the smaller number of trials: 23 % and 16 %
  less time in the explicit wall up to its first broken bar.
- **Tried and left out: corrected tangents from the first trial on.** Faster still (2.1 trials per update), and the wall
  repeats itself within 0.01 kN. But the corrections then choose the state where a shell softens: with
  `LadrunoRCConcrete` the wall was 227 kN off, and a softening bar stopped. Near balance, and with a positive
  definite stiffness, they only finish what the loop has chosen.
- **`-implexControl` refuses less.** A trial used to start with the out-of-plane strains of the trial before, a strain
  that is not that of the layer, and the law could refuse it in a step that was good (19 of 3383).
- **Times from two machines do not compare.** A thread-local lookup costs 17 % of the run where glibc is 2.35, and 3 %
  on the compute nodes.

Learned 2027-01-01.
