---
wp: WP-291
title: "WP-291 — LadrunoHS IMPL-EX step ratio: the shared LadrunoImplexClock (-implexClock step|pseudo)"
date: 2026-12-11
status: "draft"
section: "table"
---
| **WP-291 — LadrunoHS IMPL-EX step ratio** — Closes gap G16 of the LadrunoHS gap assessment (validation repo `validation/gap-assessment/GAPS.md`), step-ratio part: under `-implex` the previous step's plastic stress correction is reused with no step ratio, so a cut-back or a changed step injects a wrong correction (2-4 % of q_max for 1-3 steps in the GAPS probe). Planned: the shared WP-217 `LadrunoImplexClock` as `-implexClock step|pseudo` (default step, bit-identical), and the stale 'SPD' comment in `integrate3D`. The commit-deferred companion (the cost part of G16, ADR-288 pattern) is a later WP, after WP-289. In progress. | material option (no new class) | — | (filled when the change lands) | draft | — |
