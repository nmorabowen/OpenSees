---
wp: PR-1567
title: "Nodal loads of TenNodeTetrahedron are not nodal loads of BezierTet10"
date: 2026-12-26
---
### Nodal loads of `TenNodeTetrahedron` are not nodal loads of `BezierTet10`

- **Bites:** both take the same ten nodes, but the midside nodes of `BezierTet10` are control points. The same `load`
  commands describe a different traction. On a free block under a pulse, the corner acceleration was 2.77 instead of 1.05.
- **Fix:** for a midside load F of the standard element, put F/2 on the midside node and F/4 on each of its two corners.
  The two elements then agree to 1e-7 with `-cMass`.
