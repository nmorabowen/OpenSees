# WP-326: `LadrunoRCConcrete`, softening by cracking (`-beta`) and shear along cracks in walls

Status 2026-12-28: `-betaPastPeak hold` is built and tested, experimental and off by default. It does not pass the rules that were written for it, so it is not recommended. The second option, `-crackOpening net`, was wrong and is removed.

## Problem

In walls modelled with `LadrunoRCConcrete` layers, `-beta` reduces the compressive strength of cracked concrete with the tensile strain of one Gauss point: `beta = 1 / (0.8 + C e1)`. Once one row of elements crushes and slides, `e1` grows there without a limit and `beta` follows it down to its default floor of 0.1. The model wall then loses its strength too early, and with a drop that an imposed displacement cannot follow.

- Without `-beta` the drop is gone in four published wall tests (T6, S51, B7, PW4), but others become far too strong: MCN100C reaches 1.68 of the test on 75 mm elements. So the reduction cannot simply go.
- `-crackShearLaw vc` brings MCN100C down to 0.88 to 0.98 of the test, but makes T6 and N5 too weak (0.75 to 0.93).

## Ruled out before

| Idea | Result |
|---|---|
| Floor of 0.4 (`-betaFloor`) | delays the loss in SW9 and SW10, does not stop it |
| Floor of 0.68, with tension stiffening | holds these walls, makes panels PV12, PV19, PV20 and PV27 13 to 25 % too strong |
| `C = 0.18/ec0` instead of `0.34/ec0`, with `-crackShearLaw vc` | SW02 still loses its load on 150 mm elements, the run on 75 mm stops |
| `e1` scaled by element height over 600 mm | SW9 on 150 mm elements still loses its load |

## What was built

`-betaPastPeak hold`: once the compressive threshold of a point has passed the peak of its crushing curve, `beta` does not fall below its value there. It is a floor, not a freeze: a larger live `beta` still counts.

- The held value is found inside the step, at the point where the threshold passes the peak.
- Nothing is held if the formula still gave 1 there (`e1` below `0.2/C`). The first version held 1 as well, and concrete crushed with hardly any crack then stayed stronger than undamaged concrete: panel PV27, pressed first and sheared after, rose from 5.86 to 7.92 MPa.
- Refused without `-beta`, without a crushing curve that falls after its peak, and by `LadrunoRCFiniteStrain`.
- Off by default, bit-identical when off; exact with `-dualTangent`; wire schema v13; response `betaHold`.

**It is a modelling choice.** Vecchio & Collins (1993) fitted the formula to load stages up to the largest load and left out what comes after. The data do not say what `beta` does past the peak.

**Known fault: it is a switch, and the held value is permanent.** With `C = 0.34/ec0` a point that passes its peak at `e1 = 0.587 ec0` holds nothing, at `0.590 ec0` it holds a value near 1 for the rest of the run. Pressed again after cracking, the first gives 0.44 of fc and the second 1.00, at any step size. So just above the limit, crushed concrete is still stronger than undamaged concrete cracked by the same amount. The limit moved the fault of the first version, it did not remove it. In addition, the stress of the step that passes the peak jumps, by about 5 % of fc if `e1` grows by 5e-4 in that step, and by nothing in the limit of small steps.

## Built and removed: `-crackOpening net`

It took the compressive strain beyond the peak off the opening that `-crackShearLaw vc` reads, for both cracks. Only slip times cos(2 theta) lies across a crack turned by theta from the largest strain, so cracks that were still open counted as closed. It also made panel SE9, pressed first, 8.3 % stronger. With the correct part taken off, T6 loses its load again.

So shear along cracks is **not** repaired by this work. With `-crackShearLaw vc` and `hold` many walls stop early or are too weak.

## Rules

- A new option, off by default; with the option off every result stays bit-identical.
- Exact tangent under `-dualTangent`, tested against finite differences.
- Panels and push-off tests must stay as good as before. They are the data the formulas come from.
- Walls that were already used only find faults. A release needs tests the material has never seen, and the owner's decision.

## Results in walls

Twelve published walls, elements of 150 and 75 mm, plane-stress `LadrunoQuad` with trusses for the bars. Options `-beta -betaC 0.34/ec0 -lublinerReduced -crackedNu 0 -crackGate damage -dualTangent`, with and without `hold`; no crack-shear law. *Load kept* is the load at the displacement of the test's largest load, over the largest load of the model. All of these walls had been used before.

- **The rule asked for 0.7 of the load kept in 3/4 of the cases** (wall and mesh) that lose it or stop without the option and have an answer with it. `hold` reaches 10 of 16, and 9 of 15 and 9 of 16 with the largest step times 0.7 and 1.2. Another 2, 3 and 1 cases stop with the option too. So it is not enough.
- **Cured on both meshes at every step size (0.5, 0.7, 1.0, 1.2):** T6, N5 and SW02 keep 0.96 or more. Without it (steps 0.7, 1.0 and 1.2) one or both directions fell to between 0.07 and 0.60, or the run stopped with its load already falling. SW9 keeps 0.92 or more in seven runs of eight; the eighth stops at 0.37 of the test. Their largest loads are 0.93 to 1.14 of the test.
- **Not cured:** S51 (0.60 to 0.72), B7 (0.63 on 150 mm, stops on 75 mm), MCN100C and MCN50C.
- **SW10, SW04 and M5** did not need it, nor did PW4 on 150 mm. On 75 mm PW4 without the option never gets that far in the - direction.
- **Panels:** the largest stress changes by 0.0 % in panels sheared one way and in panels pressed first, and by 2.8 % at most under reversed shear (PV27).

A run that reaches the displacement of the test's largest load says the same at every step size, within about 1 % in the largest load and mostly 0.02 in the load kept (MCN100C: up to 0.17). Whether a run gets there depends on the step size: 38 of 168 stop before their answer, and 14 of 48 combinations stop at some step sizes only. PW4 was first counted as cured because of such a stop.

## What is open

- **S51 and B7 cannot judge `-beta` yet.** Both walls had hoops at their ends and the models leave them out. With hooped concrete, S51 on 150 mm elements keeps between 0.63 and all of its load, depending on the curve assumed for that concrete after its peak and on the axial load (823 kN read off a figure, 698 kN as the mean of the test).
- **MCN100C and MCN50C** reach up to 1.43 and 1.49 times the strength of the test. That needs a sound law for shear along cracks.
- **A crushed point keeps its value for later struts in other directions too.** If the value is released on unloading, T6, N5 and SW9 lose their load again. No test shows which is right.
