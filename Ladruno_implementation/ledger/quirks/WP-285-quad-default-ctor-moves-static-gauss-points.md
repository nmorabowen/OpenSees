---
wp: WP-285
title: "A database restore of a vanilla quad overwrites its class-static Gauss points with a 15-digit literal: every quad in the process computes strain with different round-off afterwards, so a restored run is not bit-identical to the continuous one"
date: 2026-12-10
status: "open, #1268 (vanilla; worked around in the WP-285 G08 gate)"
---
### A database restore of a vanilla `quad` moves its class-static Gauss points by an ulp, so the restored run is not bit-identical
- **Bites:** a bit-identity (`==`) gate of `database` + `save` / `restore` on a model with
  vanilla `FourNodeQuad` (`quad`) elements. `FourNodeQuad::pts[4][2]` is a CLASS-STATIC array
  (`FourNodeQuad.h`). The full constructor writes `0.5773502691896258` (17 significant digits,
  `SRC/element/fourNodeQuad/FourNodeQuad.cpp` lines 298-305); the default constructor, which the
  object broker calls on `restore`, writes `0.577350269189626` (15 digits, lines 375-382). After
  a restore every quad in the process, the restored ones included, evaluates its shape functions
  at Gauss points one ulp away: nodal displacements and coordinates are identical, but the
  element strain differs by about 4 ulp (gamma_xy) and the stress by 3.6e-15 to 2.8e-14 kPa on
  a 1x1 HSsmall point from the first steps after the restore. The last constructor called wins,
  so building a new quad with the full constructor puts the 17-digit values back.
- **How it showed up:** WP-285 G08 wanted a restore gate with `==` on a strain-controlled 1x1
  `quad` (the stress depends only on the strain path there). It failed on the build before the
  fix at the ulp level, with the material wire correct. Tracing node disp -> element strain
  located it in the element, not in `LadrunoHS::recvSelf`.
- **What is right:** for a bit-identity restore gate of a MATERIAL use an element whose
  quadrature is a `const static` (vanilla `stdBrick` keeps `sg`/`wg` constant: restore-exact), or
  compare with a tolerance justified by the ulp shift; never conclude "the wire lost a field"
  from an ulp mismatch on a `quad` deck. `tests/test_wp285_g08_hssmall_strain_origin.py::
  test_g08_strain_origin_survives_database_roundtrip` uses a `stdBrick` unit cube for this reason.
- **Not changed (#1268):** the vanilla element (a one-line fix, writing the same literal in both
  constructors, would move every quad result after a restore by an ulp; it is a follow-up for
  the owner, with a `// Ladruno` comment and a ledger/vanilla row if taken).
- **Generalises to:** any element or material with class-static data that more than one
  constructor writes (quadrature tables, lookup tables): the default constructor the broker uses
  must write the same bits as the full one, or restore and `getCopy` paths differ from the
  continuous run.

#### Follow-up (WP-232n, 2026-12-23): the FE–MPM seam's restart gate N10
- **Hit again:** N10 (a transient footing deck, saved at step 30 of 60) differs from step 31 on, by
  round-off. The cause is this quirk, not the seam: a 3 x 3 `quad` mesh with no MPM in the model
  differs the same way, and with the 17-digit points put back after the restore N10 is
  bit-identical in all 60 steps (UmfPack, Pardiso on 1 and on 3 threads).
- **Putting the points back is not enough in a static run.** The restore calls `update()` on every
  element (`Domain::addElement`), so the strain is already computed with the moved points, and
  `LoadControl` starts the next step without an update: the first residual still differs.
- **Restore-exact elements, measured** (static and transient, no MPM): `SSPquad`, `bbarQuad`,
  `LadrunoQuad`. `stdBrick` is exact in static runs only: see
  `WP-232n-stdbrick-restore-loses-mass-type.md`.
- **Same two literals, read, not run:** `FourNodeQuad3d`, `FourNodeQuadWithSensitivity`,
  `FourNodeQuadUP`, `BBarFourNodeQuadUP`.
