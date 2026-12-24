---
wp: WP-315
title: "-implexControl never refuses while the load factor falls: dt >= tmin dt0 with a signed ops_Dt"
date: 2026-12-23
status: "fixed-by WP-315 (LadrunoConcrete3D); ASDConcrete3D open"
---
### `-implexControl` does nothing when d(lambda) < 0 (a negative load step, or DisplacementControl past the peak)
- **Bites:** the same tension deck with tolerance 1e-3 is refused at step 20 with d(lambda) = +1 and never with -1.
- **Why:** in a static analysis `ops_Dt` is d(lambda). The error rule applies only while `dt >= tmin * dt0`, meant as "the
  step can still be cut", and with dt < 0 that is false for every tmin after a rising first step, and for
  every tmin < 1 when all steps fall. Compare magnitudes.
- **The fix does not make DisplacementControl or arc-length work past the peak.** There dt is d(lambda), which does not shrink
  with the step, so neither a cut nor `tmin` is guaranteed to end the refusals. Of 24 softening bars, 6 that used to finish
  with the tolerance exceeded now stop, and 1 that used to stop finishes. Impose the displacement (`sp`) with `LoadControl`, where
  cuts end them once `tmin` > 0 and a first step has committed (with `tmin` = 0 they may not). Until that commit `dt0` is reset
  to the current `dt` at every trial, so in the first step a cut helps only by making the error itself smaller. See "`-implexControl` under `DisplacementControl` walls on trial strains" (ADR 93).
- **Same family, not changed:** the extrapolation ratio is `r = dt / dt_n` only when both are positive, else 0. With
  d(lambda) < 0 from the start dt_n is never set, so r = 0 on every step: the plastic strain and the damage are frozen at
  their last committed values instead of extrapolated. After a sign change dt_n keeps the last POSITIVE step, and the
  first rising step extrapolates with that stale value. See also "IMPL-EX in a STATIC analysis".
- **Open:** `ASDConcrete3DMaterial.cpp` has the same signed test (`dtime_n >= implex_time_redution_limit * dtime_0`).
