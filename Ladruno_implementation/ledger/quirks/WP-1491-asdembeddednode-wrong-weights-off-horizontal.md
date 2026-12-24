---
wp: WP-1491
title: "ASDEmbeddedNodeElement ties a node to the wrong corners on a triangle that is not horizontal"
pr: "#1491"
date: 2026-12-24
status: "fixed-by WP-1491 in the fork; open upstream"
---
### ASDEmbeddedNodeElement ties a node to the wrong corners on a triangle that is not horizontal

- **Bites:** `element ASDEmbeddedNodeElement` with three retained nodes in 3D, with or without `-p`, on a vertical or
  inclined face. rc 0, no message. Stock openseespy 3.8.0 and every fork build before WP-1491.
- **Seen:** two unit boxes tied on a vertical face moved 35 % too little in shear; the same joint turned to horizontal
  was right. The weights also changed with the order of the corners.
- **Why:** the element zeroed the third column of the inverse Jacobian, so its local coordinates used x and y only.
- **Fix (WP-1491):** the line is gone. Models with such ties need a new run.
- **On a build without the fix:** give a fourth retained node that is off the plane (the tetrahedron branch is right),
  or use `-rot` with 6-DOF nodes, `LadrunoEmbeddedNode`, or `equationConstraint`.
- **Lesson:** a coupling test needs a plane that is not a coordinate plane, and a node that is not at the first corner.
