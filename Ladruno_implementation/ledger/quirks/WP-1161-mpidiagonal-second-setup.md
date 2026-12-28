---
wp: WP-1161
title: "MPIDiagonalSOE / MPIDiagonalSolver second setSize() crashes or zeroes A"
pr: ""
date: 2026-12-28
---
### `system MPIDiagonal`: second `setSize()` (any mid-run `domainChanged()` or resized `wipeAnalysis`) crashed or left `A` zeroed (#950, #1161)

Upstream `MPIDiagonalSOE` / `MPIDiagonalSolver` only worked for a single `setSize()` per process:
1. `MPIDiagonalSOE::setSize()` reallocated `A` (zeroed) and neighbour buffers without resetting `isAfactored = false`, without freeing earlier setup arrays, and without freeing/clearing the three neighbour maps (`myActualNeighborsSharedDOFs`, `myActualNeighborsSharedBs`, `myActualNeighborsBsToSend`). Because `isAfactored` stayed `true`, subsequent `addA()` calls returned immediately, leaving `A = 0` and stale/uninitialized neighbour pointers (`0xc0000005`).
2. `MPIDiagonalSolver::setSize()` was a no-op and never reset `notSet = true`, so `solve()` skipped rebuilding neighbour maps and inverting `A`.
3. `MPIDiagonalSolver::solve()` cached `size` and `numShared` in function-local `static int`s, so any resized system (even after `wipeAnalysis` with a new SOE/solver) used the first setup's sizes; `theRequests`, `theStatuses`, and `tmpnumShared` also leaked on return paths.

**Fixed (WP-1161):** `MPIDiagonalSOE::setSize()` resets `isAfactored = false`, frees all prior setup arrays, and frees/clears the three neighbour maps (also freed in `~MPIDiagonalSOE()`); `MPIDiagonalSolver::setSize()` sets `notSet = true`; `MPIDiagonalSolver::solve()` reads live `theSOE->size` and `theSOE->numShared` (non-static) and frees its scratch arrays on every return path.

**Still open (noted, not changed here):**
- Algorithms with `-factorOnce` must override `domainChanged()` to re-form `A` after `setSize()` zeroes it (`Linear -factorOnce` already does; `ModifiedNewton -factorOnce` and `ExpressNewton -factorOnce` do not on base `ladruno`).
- Re-issuing `system MPIDiagonal` mid-run on an existing analysis still hits `exit(-1)` because `MPIDiagonalSOE` does not override `LinearSOE::setLinks(AnalysisModel&)`.
