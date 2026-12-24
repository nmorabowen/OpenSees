---
wp: WP-237d
title: "QOCO 0.3.2 stops with QOCO_NUMERICAL_ERROR on exported limit programs unless its static KKT regularisation is raised"
date: 2026-12-23
---
### `QOCO_NUMERICAL_ERROR` after 6 iterations on a small limit program

- **Bites:** QOCO with its default regularisation on exported programs with dependent equality rows. Seen on the control
  Upper of the seven von Mises exact, gravity and sandwich cases on mesh 1, and on both bounds of a rotated von Mises block.
  No tolerance between 1e-7 and 1e-9 helps, and neither does the Ruiz scaling.
- **Why:** the reference writes redundant equality rows (`vm_uniaxial_tension` mesh 1, control Upper: 1228 rows, rank 1204), so
  the KKT matrix is singular without a regularisation. QOCO's defaults are 1e-8 for the equality block and 1e-13 for the
  other two. Raising all three, or the dynamic one alone, removes the error; which block matters was not isolated.
- **Do instead:** set `kkt_static_reg_P`, `kkt_static_reg_A` and `kkt_static_reg_G` to 1e-7 with `max_ir_iters = 20`, as
  `tests/limit_open_solver.py` does. Every program of the lane then ends as solved or almost solved at 1e-8. Clarabel solves the same programs with its
  defaults, but ends some as `AlmostSolved`; `static_regularization_constant = 1e-7` avoids most of those.
