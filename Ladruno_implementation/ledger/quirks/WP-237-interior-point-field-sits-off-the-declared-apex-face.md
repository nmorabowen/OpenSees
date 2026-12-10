---
wp: WP-237
title: "An interior-point Upper field sits off its declared apex face; the clearance program crawls"
pr: "#1122"
date: 2026-12-05
---
### Limit analysis: a solved jump-Upper field fails `projection_move_too_large` once `Z` is declared, and the apex-face clearance solve crawls

- **Bites:** the jump Upper (`upper.p2d-jump-bernstein.v0`) on frictional 3D cases past about 3k tets
  (track E, #1118). Clarabel reports `Solved` and the result carries a declared apex face `apex_zero`,
  but the checker leaves it an estimate with `projection_move_too_large`: 1.1e-6, 2.5e-6 and 2.7e-6 of
  `v_ref` on fixed phi20 (3,421 and 7,946 tets) and roller phi20 (7,987 tets), against
  `TOL_PROJECTION_MOVE = 1e-6`. The row shows `interior_field.source = none`, which reads like a missing
  interior field; it is not one.
- **Why:** an interior-point solution keeps every cone strictly inside, so the `Z` conditions sit near,
  not at, the apex (8.5e-7 of their kind's scale on the 3,421-tet mesh). The plain step-2 rows move that
  field by only 2.5e-11; the `Z` rows of 19.2.1 item 4 move it by 1.14e-6. The move grows with the mesh.
  Separately, the capped clearance program that finds `Z` has a huge optimal face (the velocity box is not
  active) and Clarabel crawls on it (step lengths 0.1 to 0.4): fixed phi30 at 3,495 tets stopped on
  `InsufficientProgress` after 91 iterations and then ran its retries, 4,495 s against a 413 s main solve.
  It also ran on the default single-threaded QDLDL while the study's main solve used faer.
- **Do instead (WP-237b A2b):** `result_document` projects the stored Upper field and its interior
  field onto the augmented rows before hashing (`polish_upper_field`; the value is recomputed from it).
  The clearance solves use faer. `find_apex_zero` solves the clearance program plain first, capped at
  `CLEARANCE_PLAIN_MAX_ITER = 50` iterations (the phi20 meshes converge in 18 to 35); only when Clarabel
  does not report `Solved` does it switch to a proximal term `CLEARANCE_REGULARIZATION = 1e-3` (about 30
  iterations, not 91 stalled). That term can hold a raisable condition back at `s = 0`, even at its
  apex, so after a regularised solve the retry pass retries **every** condition below its cap. Don't
  regularise when the plain solve converges: on fixed phi20 iter5 (7,946 tets) the regularised step took
  4,486 s against 1,972 s plain, and timed the run out. Don't read `interior_field.source = none` as
  the cause: read `certificate.reasons`.
