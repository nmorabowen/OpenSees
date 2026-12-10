---
wp: WP-237
title: "The Upper interior field must raise the conditions find_apex_zero left stuck off the apex"
pr: "#1122"
date: 2026-12-05
---
### Limit analysis: dropping the stuck-off-apex conditions from the interior program gives `interior_field_invalid`

- **Bites:** the producer's interior field for the frictional jump Upper (`upper_interior_field`,
  `tests/limit_reference.py`) on meshes where `find_apex_zero` reports `stuck_off_apex > 0` (fixed phi30
  v0 iter4, 3,495 tets: three conditions). Those three make the interior rounds slow (each round is a
  full clearance solve and they are raised last), so giving them zero weight looks like a free speed-up.
- **Why it fails:** a condition stuck off the apex is not in the declared face `Z` (Z cannot express a
  ray of a cone), so the checker's repair (17.4 step 4) needs it strictly inside its cone like any other
  condition outside `Z`. With zero weight it stays on the boundary and the checker refuses the field:
  `certificate.reasons = ["interior_field_invalid"]`, `repair_mu = 0`, no certified value (esmeralda
  job 12581, 2026-12-05). It did not even save time: the interior phase still took 2,461 s.
- **Do instead:** weight every condition outside `Z`, the stuck-off-apex ones included; the interior
  rounds raise them. Speed the interior up elsewhere (reuse of the apex clearance field when it clears by
  `INTERIOR_REUSE_MIN`, or a cheaper face solve), never by leaving a condition out.
