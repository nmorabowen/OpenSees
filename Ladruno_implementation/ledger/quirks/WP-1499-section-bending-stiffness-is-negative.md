---
wp: WP-1499
title: "The plate sections write their bending stiffness with a minus sign: stress increment times strain increment is negative in bending"
date: 2026-12-27
pr: "#1570"
---
### A test on `dstress * dstrain > 0` of a shell section silently skips bending

- **Bites:** any criterion on the generalized stresses of a shell section that uses the sign
  of a component's work. The first guard of #1415 did, and `-drillingNL` then ignored a
  section that had lost 99 % of its bending stiffness. Every test was a wall loaded in its
  plane, so none saw it.
- **Why:** `LayeredShellFiberSection` and `ElasticMembranePlateSection` use a curvature of the
  opposite sign to the moment: `tangent(3,3)` to `tangent(5,5)` are negative.
- **Fix:** change the sign of components 3 to 5 before comparing. Test a shell criterion in
  bending as well, and with both signs of the curvature. Learned 2026-12-27.
