---
wp: WP-1690
pr: "#1739"
title: "constraints Transformation: right matrices where the constrained nodes of an element have different numbers of DOFs"
date: 2027-01-01
status: "shipped"
section: "table"
---
| **`constraints Transformation` with different numbers of DOFs in one element (#1690)**. The handler forms `T(i)' K(i,j) T(j)` for each pair of constrained nodes of MP constraints. `Matrix::addMatrixTripleProduct` was right only for a square `K(i,j)`, so the tangent, mass and damping of an element were wrong and random when its constrained nodes have 3 and 6 DOFs (a `LadrunoRigidBody`, or `LadrunoEmbeddedNode`, `ASDEmbeddedNodeElement`, `LadrunoKinematicCoupling`, `LadrunoDistributingCoupling`, `zeroLength` between solid nodes and beam or shell nodes), 3 and 2 (`9_4_QuadUP`, `LadrunoUP` with the pressure at the corners) or 4 and 3 (`20_8_BrickUP`). Repaired with the loop of upstream 78df25b4f on the work area per thread of WP-192. Blocks with the same number of DOFs give the same bits as before. Table of wrong and right numbers: see the quirk | Matrix | none | `SRC/matrix/Matrix.cpp`, `SRC/matrix/Vector.cpp`, `DEVELOPER/core/Matrix.cpp`, `tests/test_transformation_rectangular_blocks.py`, `tests/transformation/test_quadup_shear_column.tcl` | shipped | #1739 |
