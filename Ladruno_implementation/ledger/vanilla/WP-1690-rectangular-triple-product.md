---
wp: WP-1690
pr: "#1739"
title: "Matrix.cpp, Vector.cpp: products with a matrix that is not square (upstream 78df25b4f)"
date: 2027-01-01
table: "main"
files: ["`SRC/matrix/Matrix.cpp`", "`SRC/matrix/Vector.cpp`", "`DEVELOPER/core/Matrix.cpp`"]
---
| `SRC/matrix/Matrix.cpp` | #1690: upstream commit `78df25b4f`, cherry-picked with its author. `addMatrixTripleProduct` with four factors (A'BC) counts the columns of B to `B.numCols`; before, to its number of rows. Its debug check has the right sizes. **One conflict, resolved by hand:** upstream writes B*C into `matrixWork`, which all threads share, the fork into the work area of the thread (`ladrunoW`, WP-192). The loop is the one of upstream, the work area the one of the fork. Keep it so at the next upstream merge: with `matrixWork` 38 to 60 of 60 analyses with `ladrunoThreads 4` were wrong. Square B: same bits. Marked `// Ladruno #1690`. Test: `tests/test_transformation_rectangular_blocks.py`. | #1739 |
| `SRC/matrix/Vector.cpp` | #1690: same upstream commit. `Vector / Matrix` with a matrix that is not square solves the normal equations `M'M x = M'b`; before, it solved `M'M x = b` with the wrong sizes. Right sizes in two debug checks. No class in the build divides by a matrix that is not square, so no answer changes. Marked `// Ladruno #1690`. | #1739 |
| `DEVELOPER/core/Matrix.cpp` | #1690: the same loop and debug check in the copy that external libraries compile (it has no WP-192, and it is in no target of the build; upstream has not changed it). `DEVELOPER/core/Vector.cpp` still has the old `Vector / Matrix`. Marked `// Ladruno #1690`. | #1739 |
