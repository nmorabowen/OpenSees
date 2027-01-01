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
  the same number of DOFs. A retained node (the first one of `equalDOF`) does not count. Return code 0, unless Newton gives up.
  The shares are those of the processes that were run; other runs give other values:

| Model (constrained nodes) | Before | After |
|---|---|---|
| `LadrunoRigidBody` over a 3- and a 6-DOF node, one static step, displacement | 0.00238 in 62 of 82 processes, -0.0051 to 0.0466 or nan in the others | 0.00189167 |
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
  are only what the same body gives with 6 DOFs at both nodes. The body keeps its rotation outside the equations (ADR 58, explicit only),
  and WP-1690 does not change what follows from that:
  - Two `rigidLink beam` from the centre of mass, with the same masses, give 5.305e-5 and 5.071e-5 (Transformation, Lagrange and by hand).
    After these 20 steps the body is 15 and 11 % off in x and 41 and 30 % in y.
  - With elastic elements at its nodes its rotation grows. After 100 steps of `CentralDifferenceLadruno` ux is 1.03e-2 and with the links
    1.06e-3, after 200 steps -0.43 and 7.7e-4, return code 0.
  - In a static run the tied nodes do not turn. A body over four brick nodes and a beam foot, one step: the top of the beam is right
    (4.19e-3), but uz of two brick nodes is 2.23e-4 for 1.82e-3 and -1.37e-3. In ten steps the top of the beam is at 1.60. Return code 0.
  - A load or a moment on its nodes does not turn it (#1726): a free body under a couple of two nodal loads, 100 steps of
    `CentralDifferenceLadruno`, does not move them, return code 0.

- **Workaround in an older build.** Each line was run on 6453360f3 in 8 processes, and all 8 gave the number of the repaired build or the
  one by hand.

| The element | What to do | What was run |
|---|---|---|
| `9_4_QuadUP`, `20_8_BrickUP`, `LadrunoUP` with the pressure at the corners | `constraints Plain`, if every MP constraint of the model is an `equalDOF` and every `fix` and `sp` is zero. Else `constraints Lagrange`, `Penalty` or `Auto` | 3 steps of `Newmark`, Linear and Newton: 1.860e-4, 9.179e-4 and 3.146e-4 (Auto up to 0.09 % off); with Plain also the DDM row |
| `LadrunoEmbeddedNode`, `ASDEmbeddedNodeElement`, `LadrunoKinematicCoupling`, `LadrunoDistributingCoupling` between solid and beam nodes | Swap the two nodes of the `rigidLink` or `equalDOF` that holds the beam node, so that the beam node is the retained one. The constrained nodes of the element then all have 3 DOFs, and `constraints Transformation` is right. Where the nodes cannot be swapped: `Lagrange`, `Penalty` or `Auto` | static, `Newmark`, `AlphaOS`, `eigen` and 20 explicit steps with each of the four; 5000 explicit steps with `LadrunoKinematicCoupling` |
| `LadrunoRigidBody` over solid and beam nodes | **There is none with this element.** Put `LadrunoKinematicCoupling` in its place: from a new 6-DOF node at the centre of mass to the same nodes, with the mass and the rotational inertia of the body on the new node. For small rotations only. No MP constraint is left, so any handler will do | Static 4.195e-3, by hand the same, also in ten steps; 1000 steps of `Newmark` 4.583e-3, by hand 4.586e-3 |

  **No workaround:** a `LadrunoRigidBody` itself, with any handler and in any kind of run (the repair takes away the random part, not the
  faults above), and an explicit run with `system Diagonal` where neither Plain nor the swap is possible.

  Limits of these ways:
  - `Lagrange`, `Penalty` and `Auto` do not repair a **`LadrunoRigidBody`**. In the `Newmark` row they give 6.21e-5 (`Auto` 6.28e-5) for
    5.618e-5 with return code 0, and Newton returns -3. In explicit runs they follow the repaired build for the 20 steps of the table. After
    100 steps ux is -5.2e-2 (`Auto` -1.05e-1) for 1.03e-2.
  - Not with **`system Diagonal`**: an explicit run stops with Lagrange, and with Penalty and Auto the tied nodes do not move, return code 0.
    Plain and the swap work with it.
  - Not for **DDM sensitivities**: with an MP constraint Lagrange, Penalty and Auto end there with an access violation, before and after
    WP-1690 (#1200). Plain is right. The swap is right in a static run, and under `Newmark` when the constrained node of the link has the
    lower tag. With the higher tag Transformation is wrong there for a rigid link with an arm: 0.7 % off in one of these models, 5 to 45
    times the right value in a small frame, return code 0, also in the repaired build. With `LadrunoHHT` and `LadrunoGeneralizedAlpha`
    Transformation is wrong too (#1196). Else take the difference of two runs.
  - `Plain` leaves out every MP constraint that is not an `equalDOF` and takes an imposed displacement as zero, with only a warning: 0.0063
    for 0.0059 with a `rigidLink beam`, return code 0.
  - `Lagrange` needs a solver for a general matrix (`BandGeneral`, `UmfPack`, `FullGeneral`). `ProfileSPD` and `BandSPD` return -3,
    `SparseSYM` gives nan with return code 0.
  - `Penalty` and `Auto` are as exact as their penalty. With a penalty of 1e10 and `test NormUnbalance 1e-9` Newton returned -3 in each of
    these models, with 1e-5 it converged.
  - The coupling in the place of the body needs a large `-k`: 1e8 in the numbers above, with 1e6 it was up to 3.1 % off after 1000 steps.
    In an explicit run `-k` limits the step: with 1e6, steps of 5e-5 were right within 3 %, steps of 5e-4 unstable with return code 0.
- **Not a workaround: the same number of DOFs at all nodes.** It helps only where every element at these nodes takes it, for example a node with
  only a truss. Solid elements do not take it: with 6 DOFs at their nodes `stdBrick` and `LadrunoBrick` gave 0.0065 for 0.0057, or nan,
  return code 0 and no message. The three porous elements refuse it and the program ends.

- **Why:** the handler forms `T(i)' K(i,j) T(j)`. `Matrix::addMatrixTripleProduct` counted the columns of `K(i,j)` to its number of
  rows. With fewer rows than columns it left columns out and took the rest of `T(j)` from the wrong place. With more rows it also
  read behind the two matrices in the memory, so the answer depends on what the process did before.
- **What was wrong:** tangent, mass and damping of the element. The residual was right, so Newton gives the right answer where
  the unbalance goes to zero. With a test on the increment or the energy (`NormDispIncr`, `RelativeNormDispIncr`, `EnergyIncr`) it can
  stop too early, because a large wrong stiffness makes the increments small. With `NormDispIncr` the body in `Newmark` returned 0 with a
  wrong displacement in 3 of 72 processes, with the free memory filled with 1e12 in 8 of 12, and with the two other tests in 8 of 12 as well.
  With `NormUnbalance` no process gave a wrong number, but some did not converge.
  `algorithm Linear`, explicit integrators, `eigen`, `AlphaOS` and the DDM sensitivities have no such repair.
- **Not affected:** an element with one constrained node, or whose constrained nodes all have the same number of DOFs (same bits before and
  after); nodes with only `fix` or `sp`; the handlers Plain, Penalty, Lagrange and Auto.
- **For code:** in a product the inner loop goes to the number of columns of the left factor. A test with square matrices does not see
  it: `tests/test_transformation_rectangular_blocks.py` fills the free memory with nan before the model is made.
- **Not this fault:** the random crash of a pile with a large rigid coupling under Transformation (#913) is the one of WP-216, an
  element with more than 64 nodes.
