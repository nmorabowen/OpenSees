---
wp: WP-1620
title: "MITC4 shells turned the transverse shear with the axes of the element centre: distorted meshes did not converge"
date: 2026-12-27
---
### Transverse shear of `ASDShellQ4` and `ShellMITC4` on distorted quads was wrong before #1620

- **Bites:** results of older builds, and probably of official OpenSees (not checked), on meshes with quads that are
  not parallelograms. No warning. Under a constant shear the vector `Q` of a trapezoid (sides 2 and 1, height 1.5) was
  up to 19 % off, mostly in direction: its size was at most 3.6 % off. A simply
  supported plate on a mesh of trapezoids levelled off 0.25 % from the series for h/a = 0.2, 0.07 % for 0.1 and
  0.001 % for 0.01: thin plates hardly move.
- **Why:** MITC4 interpolates the shears along the natural axes and then turns them to the local axes. The turn
  used the angles of the natural axes **at the centre**; they change from point to point unless the quad is a
  parallelogram. The angles came from `atan(Ay/Ax)`: in `ASDShellQ4`, whose local x is side 1-2, a convex quad with
  side 4-3 pointing the other way has `Ax < 0`, one shear changed sign and `Q` was up to 3.8 times too large.
- **Fix/status:** fixed. `gamma = J^-T gamma_natural` with the Jacobian of the point. Parallelograms keep their
  results to round-off (1e-16 relative); every other quad moves, stiffness included.
- **Test it so:** the usual patch tests do not see this fault. Constant curvature has zero shear at the tying points,
  and rigid motions too. Impose `w` linear with constant rotations, or refine a mesh whose elements keep their
  shape. Compare the components of `Q`, not only its size.
