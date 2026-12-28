---
title: "WP-260s: -nativePlaneStress for ASDConcrete3D -implex"
project: Ladruno
type: usage and decision note
status: "draft (PR #1538)"
program_issue: "#1156"
updated: 2026-12-27
related:
  - "[[_wp260_shell_performance_scoping]] (section 7, step 3)"
  - "[[260r_asd_implex_clock]]"
  - "[[308_ladruno_asdshellq4_layered_perf]] (section 7, the stored-response contract)"
---

# `-nativePlaneStress` for `ASDConcrete3D -implex`

```tcl
nDMaterial ASDConcrete3D $tag $E $v ... -implex -nativePlaneStress
nDMaterial PlateFromPlaneStress $plate $tag $Gout      ;# or a `quad` with PlaneStress, or any user of a plane-stress copy
```

`ASDConcrete3D` has no plane-stress version of its own. A layer of a shell or a plane-stress element gets the generic
`PlaneStressMaterial` wrapper, which iterates on the 3D law until the three out-of-plane stresses vanish. With the flag it
gets `LadrunoASDConcretePS`: the same law, without the iterations. Without the flag nothing changes.

Use it wherever the material is `-implex` and in plane stress. It needs `-implex`; without it the model stops with an error,
because the implicit law has no closed form.

## Why it is the same law

Under `-implex` the damage, the split of the stress and the crack planes are fixed before the step starts. Then:

1. **The out-of-plane condition has a closed form.** In a trial `sigma = W : S`, with `S` the effective stress and
   `W = I - dt PT - dc PC`. The axes of `PT` and `PC` lie in the plane or normal to it, so `W` does not couple the plane with
   the rest, and `sigma_zz = 0` is `S_zz = 0`. `S` is the plane-stress elastic predictor.
2. **The stress is affine in the strain:** `sigma = s0 + C (eps - eps_n)`. `s0` and `C` depend on the committed state and on
   the extrapolation factor only, so they are computed once per step and kept. A change of the factor, `E`, `v` or the time
   increments drops them.
3. **Few crack planes can be reached.** The principal directions are two in the plane and the normal. With
   `-crackPlanes 4 4 45` that is 9 planes per law instead of 57.

At a commit the law is evaluated once, implicitly, as in the 3D law. The hardening laws, the parameters and the crack normals
are shared by all points with equal options and equal characteristic length; a point takes 640 bytes.

## What a user can see

| | Generic wrapper | `-nativePlaneStress` |
|---|---|---|
| `material $i crackInfo` / `crushInfo` of a plane inclined to the shell | reported | refused: the plane is not stored |
| `-avg` outputs, with crack planes | average over all planes | refused, same reason |
| `crackPattern` / `crushPattern` | three directions | the first one and its width are equal; the 2nd and 3rd may differ, because the 3D law can report an inclined plane that holds smoothed values only |
| `-implexControl` | also asks at the unconverged iterates of its own loop | asks at the solution only, so it refuses a step a little less often |
| `getStrain` after `revertToLastCommit` | the discarded strain | the committed strain |
| damage, crack widths and patterns between a trial and its commit | extrapolated | the committed ones |
| the same after a step, if an element force was asked for first (`eleForce`, or a force recorder defined before the damage recorder); shells such as `ShellMITC4` and `ShellNLDKGQ`, default clock | extrapolated to the next step | the committed ones. With `-implexClock step` both laws give these |
| stiffness across a uniaxial stress | nearly 0 or nearly all of it, by the sign of a round-off | the mean of the two, see "A principal stress of zero" |

All other outputs, parameters and options have the same names and meaning, `sendSelf` / `recvSelf` and databases included.
The layered-shell cache of WP-308 stays on with it (`eleResponse $ele material $gp answersStored` is 1, as with the wrapper).

**Which copies get it.** Those asked for as `PlaneStress`, `PlaneStress2D`, `BeamFiber2dPS` or `TimoshenkoFiber2dPS`: a
plane-stress element, `PlateFromPlaneStress`, `MinMax`. A 3D element, `PlateFiber`, `BeamFiber` and a wrapper that holds the 3D law,
such as `InitStrain`, use the law as without the flag, and the material says so once. A 3D material that has already been
strained (by `NDTest`) refuses the copy.

**For a comparison in one build**, `nDMaterial PlaneStress $tag2 $tag` always builds the wrapper, also over a material with the
flag.

## Accuracy

**At a point.** `tests/ladruno_asd_ps_kernel_check.cpp` links the real `ASDConcrete3DMaterial.cpp` under the real
`PlaneStressMaterial.cpp` and runs about 100,000 commits: random, cyclic, uniaxial then shear, random options, both clocks.
No evaluation is outside 1e-6 ft in stress and 1e-6 E in tangent. Against the 3D law iterated to round-off the largest
differences are 4.4e-13, and the check fails above 1e-10. The gap to the wrapper reaches 6e-8 ft, and that is the wrapper's own
tolerance of 1e-8. One group is left out of the limits and reported apart: with `-shearRetention`, points in which the 3D law
switches the retained shear on or off by the sign of a round-off (#1543), up to 3e-2 ft.

**Two equal principal stresses** leave the direction of the split open. There the native law differs from the wrapper by as much
as the wrapper differs from itself when all strains change by 1e-13.

## A principal stress of zero

This is the one place where the native law departs from the wrapper on purpose ([owner decision][owner], 2026-12-27:
whichever is better in theory). The split that a step holds gives each principal direction the tensile damage, the compressive damage, or for a stress of
exactly zero the mean of both: the law has the Heaviside value 1/2 there. In a computation the zero is a round-off, so the wrapper
takes one of the two at random. In a point cracked by uniaxial tension the stiffness across the load is then 0.0001 E or 1.04 E, and
it changes from one to the other as the axes turn by 10 degrees. A material law may not depend on the axes.

The native law counts a principal stress below 1e-6 of the tensile strength as zero in what the next step holds, and so gets the
1/2 back at every angle:

- *Split:* 1/2 for that direction.
- *Crack planes the step follows:* the axis with stress takes its own damage, and the axis without stress takes the other one. So a
  crushing across a tension counts as a crack across a compression does. A point without any stress has no axis, and both damages
  follow the plane normal to z, which gives the elastic stiffness.
- *Error of the step:* judged on those same planes. At rest, with the same strain again, the step then adds no stress and has no
  more error than the wrapper.
- *Retained shear* (`-shearRetention`): a stress next to zero is no tension, so across a compression the plane normal to z decides
  whether shear is retained, as in the 3D law with a small compression there. With a small tension there the wrapper retains it; the
  retained shear then makes that stress a compression, which switches it off again, and a constant load swings between two states
  for ever. In the native law the point comes to rest with a stress of either sign below the limit.

Everything else that is committed keeps the true value: the stresses, because very small steps add up, and the equivalent strains with
the planes they belong to. A round-off put on another plane would count there as a crack strain that has just begun, and the next
step would extrapolate it.

The next step is also closer to the solution. One coarse step from such a state, against the same strain path in 2,000 substeps,
72 directions each, error in ft (worst / rms):

| State | sign + | sign - | zero (1/2) |
|---|---|---|---|
| cracked in uniaxial tension | 1.88 / 0.73 | 1.79 / 0.69 | 0.99 / 0.52 |
| crushed in uniaxial compression | 2.03 / 1.00 | 1.04 / 0.81 | 1.44 / 0.86 |
| cracked, then crushed along the crack | 1.06 / 0.85 | 1.06 / 0.83 | 1.06 / 0.82 |

The committed stress is the same with all three, except with `-shearRetention`: there the 3D law lets the sign decide whether
the retained shear acts (#1543), and the native law takes the side of a small compression.

## On a wall

The native law gives the base shear of the wrapper to nine digits, with either drilling. The 400-shell wall of the profiling deck
`d6a`, 17 steps of 0.25 mm, largest relative difference of the base shear over the steps:

| Drilling | wrapper against itself, preload x (1 + 1e-10) | x (1 + 1e-6) | native against wrapper |
|---|---|---|---|
| `-drillingNL` | 3e-11 | 3e-7 | 4e-10 |
| linear | 3e-11 | 3e-7 | 4e-12 |

Before WP-1499 the option `-drillingNL` hid the comparison: it formed a damage from the ratio of two round-off errors (#1415), so
the wrapper was 3e-3 from itself and 2e-3 from the native law. To compare two runs of an older build digit by digit, leave it out.

## On a building

A wall building with 21,234 shells and 36,305 nodes: gravity, then 24 push steps, static or as a slow transient ramp, `dc874e361`,
1 thread (the later `de416349a` changes `-shearRetention` only, which this model does not use). Largest difference of any displacement of any node at the worst step, over the largest movement in that step. The
limits are the owner's: 1e-6 with linear drilling, and with `-drillingNL` twice what the wrapper shows against itself.

| Drilling | Push | wrapper against itself, load x (1 + 1e-10) | native against wrapper | Limit | |
|---|---|---|---|---|---|
| linear | static | 2.9e-10 | 8.0e-9 | 1e-6 | met |
| linear | ramp | 3.6e-6 | 2.6e-6 | 1e-6 | **missed** in 5 steps of 24 |
| `-drillingNL` | static | 7.1e-10 | 2.0e-7 | 1.4e-9 | **missed** in 8 steps of 24 |
| `-drillingNL` | ramp | 4.8e-9 | 1.00e-8 | 9.6e-9 | **missed** at step 1 |

**The two rows with linear drilling come from a build with #1498 and have to be repeated** (found in WP-260i, 2026-12-27). In that build a `-noeas` shell forms part of its drilling term with the Jacobian of the shell that
ran before it. Both laws ran the same faulty building on one thread, so they are compared fairly, but not on the right building: its first period is 1.926 s instead of 1.984 s.
The rows with `-drillingNL` and the times below are not reached by #1498. #1570 fixes it on `ladruno` (`0997e3845`), and changes `-drillingNL` for other reasons.

The owner [accepted the three misses][owner] on 2026-12-27. The largest difference is 0.002 mm in a
movement of about 1 m. Their causes:

- *Linear, ramp:* the wrapper. From step 18 on, three wrapper runs with loads that differ by 1e-8 or less are 2.6e-6 to 3.6e-6
  apart. The native law is 1.3e-6 to 3.6e-6 from them, and repeats itself within 2.3e-10.
- *`-drillingNL`, static:* the rule for a principal stress of zero. Without it the difference is 8.3e-10. It comes in at step 21 and
  fades after it.
- *`-drillingNL`, ramp:* not the rule, the value is the same without it. The tolerance of the wrapper's inner loop, 1e-8, has this
  size.

With 16 threads two wrapper runs of the ramp were 5.7e-7 apart in one job and 1.8e-8 in another. Two native runs were within 1.8e-9.

## Speed

**At a point** the law is about 13 times cheaper. Stand-alone, one thread, MSVC with the fork's Release flags, 67,200 points,
62 % cracked, 3 trials and a commit per step: 11.5 µs per point and step with the wrapper, 0.90 µs with the flag.

**On the wall** a step takes about half the time at 1 thread, because the law was about half of it. What is left is the shells,
the bars and the solver. Profiling decks `d6a` and `d6b` with `-implexClock step`, same build with and without the flag; "before
WP-308" is `ac70b1d29`. Best of 2 or 3 runs in alternating order on a desktop that was running other jobs, so read the ratios.
Iterations are equal in all three columns.

| Wall | threads | before WP-308 | wrapper | native | native against wrapper |
|---|---|---|---|---|---|
| `d6a`, 400 `ASDShellQ4` | 1 | 0.144 s/step | 0.107 | 0.045 | -58 % |
| | 8 | 0.050 | 0.038 | 0.023 | -41 % |
| `d6a`, 3,360 `ASDShellQ4` | 1 | 1.43 | 0.99 | 0.46 | -53 % |
| | 8 | 0.37 | 0.31 | 0.19 | -38 % |
| `d6b`, 400 `ShellNLDKGQ` | 1 | 0.216 | 0.195 | 0.094 | -52 % |

To repeat it: `WP260_D6_CONCRETE="-nativePlaneStress"` adds the flag to the two decks of `Ladruno_scripts/wp260_profiles/`.

**On the building** the gain is smaller than on the wall, because the solver takes a larger part of the step. One build, one
exclusive node, steps 2 to 24, with `-drillingNL`; 16 threads: mean of two pairs in alternating order, 1 thread: one pair.

| Push | threads | wrapper | native | native against wrapper | memory |
|---|---|---|---|---|---|
| ramp | 1 | 6.66 s/step | 4.26 | -36 % | 3.8 -> 2.2 GB |
| | 16 | 1.43 | 1.10 | -23 % | 3.9 -> 2.3 GB |
| static | 1 | 8.19 | 4.97 | -39 % | 3.6 -> 2.1 GB |
| | 16 | 1.81 | 1.33 | -26 % | 3.8 -> 2.2 GB |

## Files

| File | |
|---|---|
| `SRC/material/nD/LadrunoASDConcretePSKernel.h` | the law of one point, without OpenSees |
| `SRC/material/nD/LadrunoASDConcretePS.{h,cpp}` | the material |
| `SRC/material/nD/ASDConcrete3DMaterial.{h,cpp}` | the option, and `getCopy("PlaneStress")` |
| `tests/ladruno_asd_ps_kernel_check.cpp`, `tests/test_wp260s_asd_ps_kernel_cpp.py` | point check with g++, mutants of the kernel, timing with `--time` |
| `tests/test_wp260s_asd_native_plane_stress.py` | in OpenSees: panel, wall, threads, database, parameters, parser, Tcl |

[owner]: https://github.com/nmorabowen/OpenSees/pull/1538#issuecomment-8124854425
