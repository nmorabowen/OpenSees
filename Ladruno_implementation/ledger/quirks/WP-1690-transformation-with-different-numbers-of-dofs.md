---
wp: WP-1690
pr: "TBD"
title: "constraints Transformation: wrong and random matrices where the constrained nodes of an element have different numbers of DOFs"
date: 2027-01-01
status: "fixed-by WP-1690"
---
### Another answer in each run, or no convergence, with `constraints Transformation` and nodes with 3 and 6 DOFs

- **Bites:** every build of the fork before WP-1690, and upstream before its commit `78df25b4f`. One element has two or more
  constrained nodes of MP constraints (`equalDOF`, `rigidLink`, `rigidDiaphragm`, `LadrunoRigidBody`), and these nodes do not have
  the same number of DOFs. A retained node (the first one of `equalDOF`) does not count. Return code 0, unless Newton gives up:

| Model (constrained nodes) | Before | After |
|---|---|---|
| `LadrunoRigidBody` over a 3- and a 6-DOF node, static, displacement | 0.00238 in 62 of 82 processes, -0.0051 to 0.0466 or nan in the others | 0.00189167 |
| the same body, 20 steps of `CentralDifferenceLadruno` | 6.266e-5 in 36 of 42 processes, 3.8e-5 to 1.9e-4 in the others | 6.104e-5, as with 6 DOFs at both nodes |
| the same body, 20 steps of `Newmark`, `algorithm Linear` | 1.02e-4 in 36 of 42 processes, 8.3e-5 to 2.6e-4 in the others | 5.618e-5, as with 6 DOFs at both nodes |
| `9_4_QuadUP` (3 and 2 DOFs), 3 steps of `Newmark`, `algorithm Linear` | 2.802e-4 | 1.860e-4 |
| the same, `algorithm Newton` | 11 iterations, or no convergence in 20 (1 of 42 processes) | 2 iterations |
| `20_8_BrickUP` (4 and 3 DOFs), one step, `algorithm Linear` | 8.2e-4 in 26 of 42 processes, 5.6e-4 to 2.0e-2 and nan in the others | 2.800e-4 |
| `LadrunoUP` T6 with `-pOrder linear` (3 and 2 DOFs), the same | 1.0197e-3 | 0.9940e-3 |
| its DDM sensitivity to `biotAlpha`, Newton converged | -1.2726e-4 | -1.2863e-4 |
| `LadrunoDistributingCoupling` between 3- and 6-DOF nodes, `algorithm Linear` | 0.00491 in 6 of 12 processes, nan in 3 | 0.00629 |
| the same, `algorithm Newton`, also with the other tie elements | no convergence in 20 iterations | 2 iterations |
| `LadrunoEmbeddedNode` in the same model, first eigenvalue | -3.8e5 in 18 of 30 processes, an error in 8, -1.6e9 to -1.4e14 in 4 | 471.0 |

  The numbers in the last column are right (by hand or with `constraints Lagrange`), but for the two transient rows of the body. There they
  are only what the same body gives with 6 DOFs at both nodes. Two `rigidLink beam` from the centre of mass, with the same masses, give
  5.305e-5 and 5.071e-5 (Transformation, Lagrange and by hand). The body is 15 and 11 % off in x and 41 and 30 % in y, because it keeps its
  rotation outside the equations (ADR 58, explicit only). Loads at its nodes do not turn it at all: a free body under a couple of two nodal
  loads, 100 steps of `CentralDifferenceLadruno`, does not move them, return code 0. WP-1690 does not change that.

- **Why:** the handler forms `T(i)' K(i,j) T(j)`. `Matrix::addMatrixTripleProduct` counted the columns of `K(i,j)` to its number of
  rows. With fewer rows than columns it left columns out and took the rest of `T(j)` from the wrong place. With more rows it also
  read behind the two matrices in the memory, so the answer depends on what the process did before.
- **What was wrong:** tangent, mass and damping of the element. The residual was right, so Newton gives the right answer where
  the unbalance goes to zero. With `test NormDispIncr` it can stop too early, because a large wrong stiffness makes the increments small: the
  body in `Newmark` returned 0 with a wrong displacement in 3 of 72 processes (`NormUnbalance`: in none of 24, 3 did not converge).
  `algorithm Linear`, explicit integrators, `eigen`, `AlphaOS` and the DDM sensitivities have no such repair.
- **Not affected:** an element with one constrained node, or whose constrained nodes all have the same number of DOFs (same bits before and
  after); nodes with only `fix` or `sp`; the handlers Plain, Penalty, Lagrange and Auto.
- **Workaround in an older build:** the same number of DOFs at all constrained nodes of the element (then fix the DOFs that are left
  over). Or `constraints Lagrange`, `Penalty` or `Auto` (the last two as exact as their penalty), with these limits:
  - Not for a `LadrunoRigidBody` in an implicit run. In the `Newmark` row they give 6.21e-5 (`Auto` 6.28e-5) for 5.618e-5 with return code 0,
    and Newton does not converge. With `CentralDifferenceLadruno` and `ExplicitBathe` they agree with 6 DOFs at both nodes.
  - Not with `system Diagonal`: the explicit runs of the body stop with Lagrange, and with Penalty and Auto it does not move, return code 0.
  - Not for DDM sensitivities: with an MP constraint the three handlers end there with an access violation, before and after WP-1690
    (#1200). Take the difference of two runs.
- **For code:** in a product the inner loop goes to the number of columns of the left factor. A test with square matrices does not see
  it: `tests/test_transformation_rectangular_blocks.py` fills the free memory with nan before the model is made.
- **Not this fault:** the random crash of a pile with a large rigid coupling under Transformation (#913) is the one of WP-216, an
  element with more than 64 nodes.
