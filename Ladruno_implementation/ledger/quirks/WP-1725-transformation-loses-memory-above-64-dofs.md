---
wp: WP-1725
pr: "TBD"
title: "constraints Transformation loses memory at every change of the domain, for elements above 64 DOFs"
date: 2027-01-01
status: "fixed-by WP-1725"
---
### The memory of the process grows at every step with `constraints Transformation`, and `wipe` does not give it back

- **Bites:** every build of the fork before WP-1725, and the original OpenSees (master `ca9f0e7da`). An element with more than
  64 DOFs that touches a constrained node loses `8 n^2 + 8 n + 56` bytes each time the analysis is set up again after a change of the
  domain: 37,592 for a `20_8_BrickUP` (68 DOFs), 53,192 for 81 DOFs, 296,504 for 192. The results are right, and the time per step does not grow.
- **Who meets it:** the implicit MPM on the assembled solver changes the domain at every step, and in 3D a particle has up to 81 DOFs
  with `gimp` and `bspline2` and up to 192 with `bspline3`. Bytes lost for each step with 512 particles on a fixed base: 352,000 with `gimp`, 6.7 million with `bspline2`,
  57.6 million with `bspline3`. In 2D, with `linear`, with `-matrixFree` and in explicit runs: none. A finite element model meets it only
  with `domainChange`, `remove` or stages during the run; `stdBrick` (24 DOFs) and `20NodeBrick` (60) never do.
- **Why:** `TransformationFE::setID()` runs twice for each set-up. Up to 64 DOFs all elements share one matrix for each size. Above
  64 each call made a new matrix and vector, and the destructor frees only the last pair.
- **Workaround in an older build:** `constraints Auto`. It makes no such matrix, and where the constraints are single-point ones (`fix`,
  `sp`, `mpm fix`, `mpm gridvel`) the answer has the same bits. With `equalDOF` or another MP constraint it uses a penalty: other bits.
  `constraints Plain` does it too where every constraint is a fixed one (`fix`, `mpm fix`).
- **For code:** `setID()` of an `FE_Element` can run more than once in its life. What it makes, it must keep or free.
- **For a test of a leak:** run the model in a child process. Memory that an earlier test freed can take up the growth. On Windows read
  the private bytes and on Linux the anonymous pages with the swap: the resident memory falls when the system needs the pages.
