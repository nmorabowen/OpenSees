---
title: "WP-260s: -nativePlaneStress for ASDConcrete3D -implex"
project: Ladruno
type: usage and decision note
status: "draft (PR #1538)"
program_issue: "#1156"
updated: 2026-12-25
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
are shared by all points with equal options and equal characteristic length; a point takes 632 bytes.

## What a user can see

| | Generic wrapper | `-nativePlaneStress` |
|---|---|---|
| `material $i crackInfo` / `crushInfo` of a plane inclined to the shell | reported | refused: the plane is not stored |
| `-avg` outputs, with crack planes | average over all planes | refused, same reason |
| `crackPattern` / `crushPattern` | three directions | the first one and its width are equal; the 2nd and 3rd may differ, because the 3D law can report an inclined plane that holds smoothed values only |
| `-implexControl` | also asks at the unconverged iterates of its own loop | asks at the solution only, so it refuses a step a little less often |
| `getStrain` after `revertToLastCommit` | the discarded strain | the committed strain |
| `PlateFiber`, `BeamFiber` and other views of the same material | | the generic ones, with one warning |

All other outputs, parameters and options have the same names and meaning, `sendSelf` / `recvSelf` and databases included.
The layered-shell cache of WP-308 stays on with it (`eleResponse $ele material $gp answersStored` is 1, as with the wrapper).

**For a comparison in one build**, `nDMaterial PlaneStress $tag2 $tag` always builds the wrapper, also over a material with the
flag.

## Accuracy

**At a point.** `tests/ladruno_asd_ps_kernel_check.cpp` links the real `ASDConcrete3DMaterial.cpp` under the real
`PlaneStressMaterial.cpp` and runs about 100,000 commits: random, cyclic, uniaxial then shear, random options, both clocks.
Below a damage of 0.99 no evaluation is outside 1e-6 ft in stress and 1e-6 E in tangent. Against the 3D law iterated to
round-off the largest differences are 2.4e-13 ft and 3.3e-13 E. The gap to the wrapper reaches 6e-8 ft, and that is the
wrapper's own tolerance of 1e-8.

**Some states have no unique answer.** A principal stress that is zero up to round-off, or two that are equal, make the tangent
jump. There the native law differs from the wrapper by as much as the wrapper differs from itself when all strains change by
1e-13. These states are run on purpose and reported apart. The native law keeps the sign of the round-off, as the 3D law does.
A rule that sets such a stress to exactly zero was tried and removed: it did not change a digit of the wall below.

**On a wall** the shell option `-drillingNL` hides the comparison. It forms a damage from the ratio of two round-off errors
(#1415), so the wrapper does not repeat itself either. The 400-shell wall of the profiling deck `d6a`, 17 steps of 0.25 mm,
largest relative difference of the base shear over the steps:

| Drilling | wrapper against itself, preload x (1 + 1e-10) and x (1 + 1e-6) | native against wrapper |
|---|---|---|
| `-drillingNL` | 3e-3 | 2e-3 |
| linear | 3e-7 | 4e-12 |

To compare two runs digit by digit, leave `-drillingNL` out.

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

## Files

| File | |
|---|---|
| `SRC/material/nD/LadrunoASDConcretePSKernel.h` | the law of one point, without OpenSees |
| `SRC/material/nD/LadrunoASDConcretePS.{h,cpp}` | the material |
| `SRC/material/nD/ASDConcrete3DMaterial.{h,cpp}` | the option, and `getCopy("PlaneStress")` |
| `tests/ladruno_asd_ps_kernel_check.cpp`, `tests/test_wp260s_asd_ps_kernel_cpp.py` | point check with g++, eight mutants, timing with `--time` |
| `tests/test_wp260s_asd_native_plane_stress.py` | in OpenSees: panel, wall, threads, database, parameters, parser, Tcl |
