---
wp: WP-1725
pr: "#1740"
title: "constraints Transformation loses memory at every change of the domain, for elements above 64 DOFs"
date: 2027-01-01
status: "fixed-by WP-1725"
---
### The memory of the process grows at every step with `constraints Transformation`, and `wipe` does not give it back

- **Bites:** every build of the fork before WP-1725, and the original OpenSees (master `ca9f0e7da`). An element with more than
  64 DOFs that touches a constrained node loses `8 n^2 + 8 n + 56` bytes each time the analysis is set up again after a change of the
  domain: 37,592 for a `20_8_BrickUP` (68 DOFs), 53,192 for 81 DOFs, 296,504 for 192. The results are right, and the time per step does not grow.
- **Who meets it:** the implicit MPM on the assembled solver changes the domain at every step. In 3D a particle of one phase has up to
  81 DOFs with `gimp` and `bspline2` and up to 192 with `bspline3`; one of two phases has up to 108 with `gimp`. Bytes lost for each step
  with 512 particles of one phase on a fixed base: 338,000 with `gimp`, 6.7 million with `bspline2`, 57.6 million with `bspline3`.
  In 2D, with `linear`, with `-matrixFree` and in explicit runs: none. A finite element model meets it only with `domainChange`, `remove`
  or stages during the run; `stdBrick` (24 DOFs) and `20NodeBrick` (60) never do.
- **Why:** `TransformationFE::setID()` runs twice for each set-up. Up to 64 DOFs all elements share one matrix for each size. Above
  64 each call made a new matrix and vector, and the destructor frees only the last pair.
- **What to do:** use a build with WP-1725. In an older build: `constraints Auto`. It makes no such matrix, and for particles alone it
  gives the same bits as `Transformation`. It takes 12 to 29 % more time for each step (six 3D models, 512 particles). For particles alone
  with fixed walls only (`mpm fix`), `constraints Plain` is faster than both and gives the same bits.
- **`Auto` with finite elements**, beside particles or alone: three cases are known where it does not give the same bits.
  - An `equalDOF` or another MP constraint: `Auto` uses a penalty (positions 2.5e-8 off, velocities 6.9e-5, relative).
  - A force beam with a load along it and a constrained node: round-off (up to 1.2e-10, relative).
  - On Linux, an `sp` of a load pattern on a DOF that also has a `fix`: the `sp` is lost, no message, return code 0 (#1729). Take the `fix` away.
- **For code:** `setID()` of an `FE_Element` can run more than once in its life. What it makes, it must keep or free.
- **For a test of a leak:** run the model in a child process. Memory that an earlier test freed can take up the growth. On Windows read
  the private bytes and on Linux the anonymous pages with the swap: the resident memory falls when the system needs the pages.
