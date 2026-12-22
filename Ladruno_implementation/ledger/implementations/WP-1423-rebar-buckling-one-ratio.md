---
wp: WP-1423
title: "LadrunoRebarBuckling carries one ratio, never above the bare bar in tension"
pr: "@@PR@@"
date: 2026-12-21
status: "in review"
section: "history"
---
- **WP-1423 — `LadrunoRebarBuckling` tension bound.** Every branch returns `r·σ_bare`, `r ∈ [0,1]`. The
  straightening window now ends at the anchor crossing instead of starting there, and the re-compression
  carry blends to the law by the same rule. Same command, same options. State schema 3 (older saved states
  are refused). Rule, evidence and alternatives: [[14_ladruno_rebar_buckling_adr]] §10. Gate:
  `tests/test_ladrunoRebarBuckling_tension_bound.py`; refined bar: `adr14_refined_bar/refined_bar.py`.
