---
wp: WP-237f
title: "A midpoint minus a reference point loses digits far from the origin: take the mean of the two arms"
date: 2027-01-01
---
### A midpoint minus a reference point loses digits far from the origin: take the mean of the two arms

- **Bites:** the lever arm of a mid-edge node was `0.5*(x1 + x2) - x_ref`. The sum is rounded at the size of the coordinates, not of
  the arm, so in map coordinates (1e5 body sizes from the origin) the footing rows of the limit-analysis Upper were wrong by 2.9e-11 of the
  row, where two programs must agree within 9e-13. Near the origin nothing shows, and on a mesh with dyadic coordinates nothing shows at any
  distance.
- **Workaround:** subtract first, then average: `0.5*((x1 - x_ref) + (x2 - x_ref))`. Test it on a **turned** body far from the origin, as
  `tests/test_limit_engine.py::test_a_body_far_from_the_origin_keeps_its_lever_arms` does.
- Learned 2027-01-01 (WP-237f), from an independent derivation of the same rows.
