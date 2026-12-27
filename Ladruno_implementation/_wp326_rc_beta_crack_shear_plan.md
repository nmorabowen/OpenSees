# WP-326: `LadrunoRCConcrete`, softening by cracking (`-beta`) and shear along cracks in walls

Status 2026-12-27: plan. No code yet.

## Problem

In walls modelled with `LadrunoRCConcrete` layers, `-beta` reduces the compressive strength of cracked concrete with the tensile strain of one Gauss point: `beta = 1 / (0.8 + C e1)`. Once one row of elements starts to crush and slide, `e1` grows there without a limit and `beta` follows it down to its default floor of 0.1. The row loses load faster than the rest of the wall unloads. The model wall then loses its strength too early, and with a drop that an imposed displacement cannot follow.

- Without `-beta` the drop is gone in T6, S51, B7 and PW4 (published wall tests).
- Without `-beta` other walls are far too strong: MCN100C reaches 1.68 of the test on 75 mm elements. So the reduction cannot simply go.
- `-crackShearLaw vc` brings MCN100C down to 0.90 to 0.98 of the test, but makes T6 and N5 too weak (0.75 to 0.93).

## What is already ruled out

| Idea | Result |
|---|---|
| Floor of 0.4 (`-betaFloor`) | delays the loss in SW9 and SW10, does not stop it |
| Floor of 0.68 | holds these walls, makes panels PV12, PV19, PV20 and PV27 13 to 25 % too strong |
| `C = 55` | SW02 still loses its load |
| `e1` scaled by element height over 600 mm | SW9 on 150 mm elements still loses its load |

## Ideas to test

1. **`beta` stops falling when the strut crushes.** The formula was fitted to the largest stress of a strut in uniformly cracked panels. Past that point the crushing curve, scaled to the element size, already describes the loss, so a `beta` that keeps falling counts it twice and without regard to the mesh.
2. **Average strain.** The formula was fitted to strains averaged over several cracks and reads the strain of one element here.
3. **Crack width of the opening that the element holds,** in `-crackShearLaw vc`, where the width is now strain times a fixed crack spacing, also in elements much smaller than that spacing.

## Rules

- A new option, off by default; with the option off every result stays bit-identical.
- Exact tangent under `-dualTangent`, tested against finite differences.
- Panels and push-off tests must stay as good as before. They are the data the formulas come from.
- Walls that were already used only find faults. A release needs tests the material has never seen, and the owner's decision.
