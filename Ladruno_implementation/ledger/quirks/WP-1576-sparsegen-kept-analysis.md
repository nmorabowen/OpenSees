---
wp: WP-1576
pr: "#1582"
title: "system SparseGEN gives a wrong answer after the model changed under a kept analysis"
date: 2026-12-27
status: "fixed-by WP-1576"
---
### `system SparseGEN` gives a wrong answer after the model changed under a kept analysis

- **Bites:** `system SparseGEN` (also `SparseGeneral`, `SuperLU`), Python and Tcl, on a build without upstream's
  `32e35012a`: any `analyze` after the domain changed, if the analysis was not made anew. A node, an element or an `sp`
  that comes or goes is enough, and so is `domainChange` with nothing changed. In MPM mode A the active grid changes as
  the body moves, so a plain run is enough.
- **Also on a model that never changes:** `eigen` after an `analyze` sets the system up again. On a fixed mesh (Python) the
  first eigenvalue was 60.1 instead of 3.21, without a message, and the steps after it were wrong too. `eigen` before the
  first `analyze` was right.
- **Seen:** with `algorithm Linear`, return code 0, no message and displacements 40 to 50 % off; with `Newton` a step
  that does not converge (-3); a mesh that grew ended the process (0xC0000005); the MPM decks failed, crashed or
  never came back, not always the same way. Some decks are right by luck (a small time step, another `-permSpec`), so one
  good run proves nothing.
- **Why:** `SuperLU::setSize()` called `sp_preorder()` while `options.Fact` still said SamePattern, and `sp_preorder()`
  makes the elimination tree only for DOFACT.
- **`-symm` was worse:** it ended the process at the second factorization of every deck tried, without a change. `dgstrf()`
  read the sizes of the kept factors from a `GlobalLU_t` that nobody had set. (Classic Tcl reads no `-symm`: its loop
  over the options starts at the end of the list.)
- **On a build without the fix:** `UmfPack`, or `wipeAnalysis` and a new analysis after every change of the model.
- **Lesson:** a solver object that outlives one matrix needs a test with a second matrix: larger, smaller, and the same
  size with another graph. Reading that the pattern is rebuilt is not enough; WP-197 said so of SparseGEN, and the
  fault was one layer below, in the solver.
- **The other SuperLU users** do not have this order mistake (read, not run). `DistributedSuperLU` (`system SparseGEN` in
  OpenSeesSP) puts all its options back in `setSize()`. `ThreadedSuperLU` is not built; it sets `refact = NO` in
  `setSize()` and makes the tree in `pdgstrf_init()`, at the factorization.
- **OpenSeesSP, another fault, open:** on Windows with two processes `system SparseGEN` ends with 0xC0000005 at the first
  solve of a 4 x 4 mesh, with this repair and without it. `system Mumps` solves the same deck.
