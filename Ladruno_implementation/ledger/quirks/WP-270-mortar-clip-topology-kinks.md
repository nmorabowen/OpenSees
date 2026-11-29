---
wp: WP-270
title: "Mortar clip topology: a vertex crossing an edge is C1, a matched (edge-on-edge) state is a kink, and a non-affine pair's residual jumps"
pr: "#1188"
date: 2026-11-29
status: "open"
---
### Mortar clip topology: a vertex crossing an edge is C1, a matched (edge-on-edge) state is a kink, and a non-affine pair's residual JUMPS

- **Bites:** anyone who differentiates `LadrunoMortarKernel::integratePair` (the WP-270 dual
  linearization, an FD tangent like the WP-158 oracle patch, an FD oracle) or reads Newton
  stalls on a sliding mortar interface. The Sutherland-Hodgman clip changes topology when a
  slave corner crosses a master edge line (or a master corner a slave edge line), when two
  clip vertices coincide (`dedupe`), or when a fan sub-triangle degenerates.
- **What happens (measured, `tests/ladruno_mortar_dual_check.cpp` KINK/KJUMP legs):**
  - a single vertex crossing an edge line is **C1**: the clipped tip has area O(δ²), so the
    one-sided slopes agree (8e-12) and the dual matches both;
  - a **matched** state (slave and master edges coincide, i.e. a conforming mesh) is a genuine
    kink: the one-sided slopes differ by 0.86 % of ‖K‖. The dual returns the branch the value
    selects (`sE >= 0` counts an on-edge vertex as inside; `dedupe` keeps the later vertex), which
    per direction is within 2.6e-5 of one side, not exactly either;
  - for a **non-affine** pair (any non-parallelogram quad: the inverse isomap is not affine, so
    the degree-2 rule is not exact on the fan) the RESIDUAL itself jumps across a vertex event,
    7.5e-5 relative and constant as δ → 0, because the fan centroid is the MEAN of the clip
    vertices and a vertex appears or disappears. An affine (tri-tri) pair is continuous.
- **Consequence:** no tangent, consistent or not, gives quadratic Newton through such an event;
  a residual jump of ~1e-4·‖R‖ sets a floor for `NormUnbalance` tolerances while a pair sits on it.
- **Workaround/status:** oracle states stay ≥ 4 FD steps from every event (`kinkDistance`) and
  the events are reported separately. A centroid that does not jump (the polygon's area centroid,
  which is continuous, or a fixed per-pair reference point) would remove the residual jump but
  changes the shipped quadrature: a separate decision, not done in WP-270 (open).
