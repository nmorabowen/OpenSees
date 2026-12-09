---
wp: WP-281
title: "WP-281 — updateMaterialStage and parameter updates reach LadrunoHS on bbarQuad, nineNodeMixedQuad, 20NodeBrick and LadrunoSolidShell"
date: 2026-12-09
status: "draft"
section: "table"
---
| **WP-281 — stage and parameter forwarding for elements without setParameter** — Closes gap G01 of the LadrunoHS gap assessment (validation repo `validation/gap-assessment/GAPS.md`): on a mesh where every element on the material tag is a `bbarQuad`, `nineNodeMixedQuad`, `20NodeBrick` or `LadrunoSolidShell`, `updateMaterialStage` never reaches LadrunoHS and the soil stays in elastic stage 0 with only a console warning (Esmeralda probe job 13796). In progress. | element forwarding (no new class) | — | (filled when the change lands) | draft | — |
