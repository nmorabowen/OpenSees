---
wp: WP-1690
pr: "#1739"
title: "constraints Transformation: wrong and random matrices where the constrained nodes of an element have different numbers of DOFs"
date: 2027-01-01
status: "fixed-by WP-1690"
---
### Another answer in each run, or no convergence, with `constraints Transformation` and nodes with 3 and 6 DOFs

- **Bites:** every build of the fork before WP-1690, and upstream before its commit `78df25b4f`. One element has two or more
  constrained nodes of MP constraints (`equalDOF`, `rigidLink`, `rigidDiaphragm`, `LadrunoRigidBody`), and these nodes do not have
  the same number of DOFs. A retained node (the first one of `equalDOF`) does not count. Return code 0, unless Newton gives up.
  The shares are those of the processes that were run; other runs give other values:

| Model (constrained nodes) | Before | After |
|---|---|---|
| `LadrunoRigidBody` over a 3- and a 6-DOF node, one static step | 0.00238 in 62 of 82 processes, -0.0051 to 0.0466 or nan in the others | 0.00189167 |
| the same body, 20 steps of `CentralDifferenceLadruno` | 6.266e-5 in 36 of 42 processes, 3.8e-5 to 1.9e-4 in the others | 6.104e-5, as with 6 DOFs at both nodes |
| `9_4_QuadUP` (3 and 2 DOFs), 3 steps of `Newmark`, `algorithm Linear` | 2.802e-4 | 1.860e-4 |
| the same, `algorithm Newton` | 11 iterations, or no convergence in 20 (1 of 42 processes) | 2 iterations |
| `20_8_BrickUP` (4 and 3 DOFs), one step, `algorithm Linear` | 8.2e-4 in 26 of 42 processes, 5.6e-4 to 2.0e-2 and nan in the others | 2.800e-4 |
| `LadrunoUP` T6 with `-pOrder linear` (3 and 2 DOFs), the same | 1.0197e-3 | 0.9940e-3 |
| its DDM sensitivity to `biotAlpha`, Newton converged | -1.2726e-4 | -1.2863e-4 |
| `LadrunoDistributingCoupling` between 3- and 6-DOF nodes, `algorithm Linear` | 0.00491 in 6 of 12 processes, nan in 3 | 0.00629 |
| the same, `algorithm Newton`, also with the other tie elements | no convergence in 20 iterations | 2 iterations |
| `LadrunoEmbeddedNode` in the same model, first eigenvalue | -3.8e5 in 18 of 30 processes, an error in 8, -1.6e9 to -1.4e14 in 4 | 471.0 |

  The last column agrees with a solution by hand or with `constraints Lagrange`, but for the second row: the rotation of a
  `LadrunoRigidBody` has faults of its own, and WP-1690 does not change them (#1726, #1730).

- **What to do:** use a build with WP-1690. In an older build:
  - **Porous elements** (`9_4_QuadUP`, `20_8_BrickUP`, `LadrunoUP` with the pressure at the corners) and **ties between solid nodes
    (3 DOFs) and beam or shell nodes (6 DOFs)** (`LadrunoEmbeddedNode`, `ASDEmbeddedNodeElement`, `LadrunoKinematicCoupling`,
    `LadrunoDistributingCoupling`, `zeroLength`): `constraints Lagrange` with a general solver (`UmfPack`, `FullGeneral`). In 8 of 8
    processes it gave the number of the repaired build or the one by hand for each of these elements. `Penalty` and `Auto` are only as
    exact as their penalty; for `Auto` on Linux see also #1729. **With a support that moves** (an `sp` or `imposedMotion` other than
    zero) Lagrange and Penalty are wrong with return code 0 in two cases (#1737): in an explicit run the support does not follow (take
    `Auto` there), and `imposedMotion` with `algorithm Linear` and a consistent mass is off (take `algorithm Newton`).
  - **`LadrunoRigidBody`** over nodes with 3 and 6 DOFs: no workaround with this element, in no kind of run (#1726, #1730).
  - **`system Diagonal`**: no workaround.
  - **Sensitivities (DDM)**: take the difference of two runs. With an MP constraint, Lagrange, Penalty and Auto end with an access
    violation in the sensitivity pass (#1200).
- **Never give the nodes of a solid element 6 DOFs** to make the numbers equal: wrong numbers or nan, return code 0.
- **Still wrong with WP-1690, Transformation, return code 0:**
  - a chain of ties: the retained node of one tie is the constrained node of another (#1738);
  - sensitivities (DDM) under `Newmark` for a `rigidLink beam` or a `rigidDiaphragm` whose constrained node has the higher tag (0.7 % off
    in one model, 5 to 17,000 times the right value in three small frames), and at a DOF of a constrained node that is fixed, in static
    runs too (#1735);
  - sensitivities under `Newmark` with a nodal mass at a constrained node, if that mass is the parameter or if there is
    mass-proportional Rayleigh damping (#1736);
  - sensitivities under `LadrunoHHT` and `LadrunoGeneralizedAlpha` (#1196).
- **Why:** the handler forms `T(i)' K(i,j) T(j)`. `Matrix::addMatrixTripleProduct` counted the columns of `K(i,j)` to its number of
  rows. With fewer rows than columns it left columns out and took the rest of `T(j)` from the wrong place. With more rows it also
  read behind the two matrices in the memory, so the answer depends on what the process did before.
- **What was wrong:** tangent, mass and damping of the element. The residual was right, so Newton gives the right answer where
  the unbalance goes to zero. With a test on the increment or the energy (`NormDispIncr`, `RelativeNormDispIncr`, `EnergyIncr`) it can
  stop too early, because a large wrong stiffness makes the increments small: with `NormDispIncr` the body in `Newmark` returned 0 with
  a wrong displacement in 3 of 72 processes. With `NormUnbalance` no process gave a wrong number, but some did not converge.
  `algorithm Linear`, explicit integrators, `eigen`, `AlphaOS` and the DDM sensitivities have no such repair.
- **Not affected:** an element with one constrained node, or whose constrained nodes all have the same number of DOFs (same bits before and
  after); nodes with only `fix` or `sp`; the other constraint handlers.
- **For code:** in a product the inner loop goes to the number of columns of the left factor. A test with square matrices does not see
  it: `tests/test_transformation_rectangular_blocks.py` fills the free memory with nan before the model is made.
- **Not this fault:** the random crash of a pile with a large rigid coupling under Transformation (#913) is the one of WP-216, an
  element with more than 64 nodes.
