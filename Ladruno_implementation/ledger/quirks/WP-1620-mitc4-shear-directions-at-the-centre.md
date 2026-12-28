---
wp: WP-1620
title: "MITC4 shells turned the transverse shear with the axes of the element centre: distorted meshes did not converge"
date: 2026-12-27
pr: "#1633"
---
### Transverse shear of `ASDShellQ4` and `ShellMITC4` on distorted quads was wrong before #1620

- **Bites:** results of older builds, and probably of official OpenSees (not checked), on meshes with quads that are
  not parallelograms. No warning. Under a constant shear the vector `Q` of a trapezoid (sides 2 and 1, height 1.5) was
  up to 19 % off and its size up to 11 %, depending on the direction of the shear. A simply
  supported plate on a mesh of trapezoids levelled off 0.25 % from the series for h/a = 0.2, 0.07 % for 0.1 and
  0.001 % for 0.01: thin plates hardly move.
- **Why:** MITC4 interpolates the shears along the natural axes and then turns them to the local axes. The turn
  used the angles of the natural axes **at the centre**; they change from point to point unless the quad is a
  parallelogram. The angles came from `atan(Ay/Ax)`. `ASDShellQ4` takes its local x from side 1-2, so `Ax < 0` when
  the xi axis at the centre is more than 90 degrees from that side: side 4-3 points against side 1-2 and is the
  longer of the two along it. One shear then changed sign; on the quad `turned-over` of the test the size of `Q` was
  up to 4.8 times the exact one. That is one quad, not a bound.
- **Fix/status:** fixed. `gamma = J^-T gamma_natural` with the Jacobian of the point. Parallelograms keep their
  results to round-off (1e-16 relative); every other quad moves, stiffness included.
- **A check that was lost:** the last bits of `ASDShellQ4` rectangles moved too, so on Windows the cases `tower_pdelta`
  and `tower_subset` of `test_wp223_rsa_per_mode_linear.py` no longer match the modal input stored in
  `wp223_rsa_flagoff_golden.json` and are skipped. They compare nothing until the file is recorded again. On the PC
  where this was done both failed before the change, in the last digits.
- **Test it so:** the usual patch tests do not see this fault. Constant curvature has zero shear at the tying points,
  and rigid motions too. Impose `w` linear with constant rotations, or refine a mesh whose elements keep their
  shape. Compare the components of `Q`, not only its size.
