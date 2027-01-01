---
wp: WP-1161
title: "MPIDiagonalSOE / MPIDiagonalSolver second setSize() crashes or zeroes A"
pr: "#1638"
date: 2026-12-28
---
### `system MPIDiagonal`: second `setSize()` (any mid-run `domainChanged()` or resized `wipeAnalysis`) crashed or left `A` zeroed (#950, #1161)

Upstream `MPIDiagonalSOE` / `MPIDiagonalSolver` only worked for a single `setSize()` per process:
1. `MPIDiagonalSOE::setSize()` reallocated `A` (zeroed) and neighbour buffers without resetting `isAfactored = false`, without freeing earlier setup arrays, and without freeing/clearing the three neighbour maps (`myActualNeighborsSharedDOFs`, `myActualNeighborsSharedBs`, `myActualNeighborsBsToSend`). Because `isAfactored` stayed `true`, subsequent `addA()` calls returned immediately, leaving `A = 0` and stale/uninitialized neighbour pointers (`0xc0000005`).
2. `MPIDiagonalSolver::setSize()` was a no-op and never reset `notSet = true`, so `solve()` skipped rebuilding neighbour maps and inverting `A`.
3. `MPIDiagonalSolver::solve()` cached `size` and `numShared` in function-local `static int`s, so any resized system (even after `wipeAnalysis` with a new SOE/solver) used the first setup's sizes; `theRequests`, `theStatuses`, and `tmpnumShared` also leaked on return paths.
4. `MPIDiagonalSOE` did not override `LinearSOE::setLinks(AnalysisModel&)`, so re-issuing `system MPIDiagonal` in a running analysis left `theModel == 0` and aborted with `exit(-1)` in `setSize()`.

**Fixed (WP-1161):** `MPIDiagonalSOE::setLinks(AnalysisModel&)` forwards to `setAnalysisModel()`; `MPIDiagonalSOE::setSize()` resets `isAfactored = false`, frees all prior setup arrays, and frees/clears the three neighbour maps (also freed in `~MPIDiagonalSOE()`); `MPIDiagonalSolver::setSize()` sets `notSet = true`; `MPIDiagonalSolver::solve()` reads live `theSOE->size` and `theSOE->numShared` (non-static) and frees its scratch arrays on every return path.

**Still open (noted, not changed here):**
- Any other algorithm with `-factorOnce` must override `domainChanged()` to re-form `A` after `setSize()` zeroes it (`Linear -factorOnce` already did; `ModifiedNewton -factorOnce` and `ExpressNewton -factorOnce` are armed again on every model change since WP-1528, #1589).
- A rank without a free equation stops the run at once with `"ZERO size"` (`Mumps` runs there); this is upstream behaviour and unchanged.
