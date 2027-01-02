---
wp: WP-1776
title: "RC concrete curves: a plateau at ft that falls to zero with damage 1 can give an infinite effective stress; the plateau is a tie"
pr: "#1783"
date: 2027-01-01
---
### A concrete curve with a plateau exactly at ft gives NaN past its end, or an answer that depends on units

- **A plateau at ft, and a last point with zero stress and damage 1.** The effective stress of a curve point is y / (1 - d). `buildBackbone` keeps
  it finite: it replaces a stress of zero by 1e-6 of the smallest step between two stresses, and lowers the damage so that the plastic
  strain does not go back. But the elastic branch ends at E (ft / E), which can differ from ft by one bit. Then the smallest step is that bit, the
  correction is lost in round-off, the damage stays 1 and the last effective stress is infinite. Measured: 2978 of 40000 random curves with a plateau
  at ft, 2924 of 40000 with damage 1 at the last two points; none without a plateau, with a plateau at 0.999 ft, with a last damage of 0.999, or with a stress
  left at damage 1 (that damage is lowered). Past its end the law returns a stress that is not a number. `LadrunoRCConcrete` takes such a curve without a word;
  `-nativePlaneStress` refuses it with the reason. Give the last point a damage of 0.999, or let the plateau fall slightly.
- **A plateau at ft.** If the curve is flat at its largest stress, which end of the plateau is "the peak" is decided by
  round-off. The peak sets the onset of cracking of the damage gate and the part that `-autoRegularization` stretches, so the same law in
  other units can differ by a visible amount. Let the plateau fall slightly. Not repaired (WP-1776).
- **A curve that falls to zero** has a last branch where the stress is round-off divided by round-off. The compact form that was proposed for
  the plane-stress kernel was wrong there; the repaired one stays within 3.3e-7 ft of zero past the end, for 441 pairs of E and ft.
