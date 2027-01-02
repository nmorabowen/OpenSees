---
wp: LEGACY
title: "A -lumped element must use the lumped mass in the inertia RESIDUAL too — upstream Brick lumps only the tangent"
legacy_seq: 527
status: "fixed-by WP-1753"
---
### A `-lumped` element must use the lumped mass in the inertia RESIDUAL too — upstream `Brick` lumps only the tangent
- **Bites:** upstream `Brick` (and LadrunoBrick until WP-139) builds the inertia residual from the CONSISTENT mass `ρ Σ N_j N_k dV` for every `massType`, while `-lumped` changes only the tangent branch (`getMass`: Newton tangent, αM Rayleigh, ground load) to the row-sum diagonal. Implicit dynamics then integrates a hybrid that no textbook describes, and Newton's Jacobian is not the derivative of the residual: an ELASTIC `-lumped` Newmark step converges only linearly (no 1e-10 in 40 iterations). Vanilla `CentralDifference` reads the residual at a nonzero trial acceleration and integrated the same hybrid. It hid because every total-based check (rigid-body translation, Σ forces, the ground-motion probe) sees only row sums — equal for lumped and consistent mass — and `CentralDifferenceLadruno`'s Azero residual skips the inertia pass entirely.
- **Rule:** one mass model per element: whatever `getMass()` returns, the residual's `M·a` must use the same matrix (LadrunoBrick20 F-1; LadrunoBrick WP-139). Test it node by node with a NON-uniform acceleration field, and with Newton iteration counts.
- **Workaround/status:** ✅ FIXED in LadrunoBrick (WP-139, owner option A). Upstream `Brick` still carries it (vanilla, left alone). *2026-09-27.*

#### Follow-up (WP-1753)
- `stdBrick` and `bbarBrick` are repaired too (#1753). Gate: `tests/test_wp1753_brick_lumped_residual.py`.
- **Worse than slow:** a scheme that solves once per step has no iteration to show the fault. On an elastic bar with ten bricks per wavelength, `Newmark` with `algorithm Linear` was wrong by 77 % and `CentralDifference` by 109 % (L2 norm of the velocity), and every `analyze` returned 0; `KRAlphaExplicit` was wrong in the same way. The ratio of the two masses acts as a strong damping that does not vanish with the time step.
- **What an old `-lumped` result is:** an implicit run that converged has the results of the consistent mass. Runs of `CentralDifferenceLadruno`, `CentralDifferenceAlternative`, `CentralDifferenceNoDamping`, `ExplicitDifference`, `ExplicitBathe`, `NewmarkExplicit`, `HHTExplicit` and `AlphaOS` were lumped all along (bit-identical before and after). The `reactions -dynamic` of six of them were not: these held the consistent inertia, so free nodes showed a reaction. Those of `CentralDifferenceAlternative` and `CentralDifferenceNoDamping` did not change.
- `brickUP`, `bbarBrickUP`, `SSPbrickUP`, `LadrunoBrick`, `LadrunoBrick20`, `LadrunoSolidShell`, `LadrunoUP` and the tetrahedra were measured and use one mass. *2027-01-01.*

#### Follow-up (WP-1788)
- `bbarBrickWithSensitivity` is repaired too (#1788), in the same way. Gate: the same file, which now runs the three bricks. The class is in Python as well, not only in classic Tcl.
- **A third place for the mass:** `getMassSensitivity` has to be the derivative of the mass that `getMass` returns. In this class it was 0 with either mass, so a density parameter had a `sensNodeDisp` of 0 without a message (see `WP-262-uniaxial-ddm-stubs-silent-zero.md`). It now comes from `formInertiaTerms`, the routine that makes the mass.
