---
wp: WP-1776
title: "ASD/RC concrete curves: damage 1 with a stress left gives an infinite effective stress; a plateau at ft is a tie"
date: 2027-01-01
---
### A concrete curve that ends with damage 1, or with a plateau exactly at ft, gives NaN or an answer that depends on units

- **Damage 1 and a stress that is not zero.** The effective stress of a curve point is y / (1 - d), so it is infinite there and the
  law returns a stress that is not a number. `LadrunoRCConcrete` takes such a curve without a word; `-nativePlaneStress` refuses it
  with the reason. Give the last point a damage below 1, or a stress of zero.
- **A plateau at ft.** If the curve is flat at its largest stress, which end of the plateau is "the peak" is decided by
  round-off. The peak sets the onset of cracking of the damage gate and the part that `-autoRegularization` stretches, so the same law in
  other units can differ by a visible amount. Let the plateau fall slightly. Not repaired (WP-1776).
- **A curve that falls to zero** has a last branch where the stress is round-off divided by round-off. The compact form that was proposed for
  the plane-stress kernel was wrong there; the repaired one stays within 3.3e-7 ft of zero past the end, for 441 pairs of E and ft.
