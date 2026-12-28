---
wp: WP-260i
title: "LoadControl takes one Newton iteration too many per step under -implex"
date: 2026-12-28
pr: "#1610"
---
### `LoadControl` takes one `Newton` iteration too many per step when the material is `-implex`

**Symptom.** A static push with `-implex` materials needs 2 iterations in every step, although the law is affine within a step and one solve should be enough.

**Cause.** `LoadControl::newStep` applies the load and does not update the elements. An `-implex` material builds its new secant in the first `setTrialStrain` after a commit, so the first solve of the step uses the tangent of the step
before. `Newmark::newStep` updates the elements first, and `DisplacementControl` does so with its predictor.

**What to do.** The same static push can be driven by `Newmark 0.5 0.25` without mass and without damping: 298 against 377 ms per step on a 3,360-shell wall, and 44 solves against 62 in 23 steps of a wall building, same displacements to 8e-9.
Keep `LoadControl` ready: in one step where that building had almost no stiffness left, `Newton` did not converge with `Newmark`, and did with `LoadControl`. With `algorithm Linear` never use `LoadControl` here: the error was 5.6e-2 on the wall and 3.5e-1 on the building.
