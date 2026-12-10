---
wp: WP-285
title: "WP-285 — LadrunoHS numerics: HSsmall strain reversal under Newton, substepping with error control, cap tangent at a virgin isotropic state, corner-sensitivity default, BVP collapse"
date: 2026-12-10
status: "draft"
section: "table"
---
| **WP-285 — LadrunoHS numerics** — Closes gaps G08, G14, G15 and G07 of the LadrunoHS gap assessment (validation repo `validation/gap-assessment/GAPS.md`): LadrunoHSSmall Newton fails at a strain reversal in the shear+cap corner (cyclic push and implicit dynamics), the elastic moduli are frozen at the committed stress with no substepping or error control, the cap-only tangent is 10-26 % too stiff at a virgin isotropic state (#1201) and the default `-cornerSens fd` is off in a narrow band, and the associated T5 strip walls at s/B of about 0.001. G16 (IMPL-EX step ratio) waits for PR #1233. In progress. | material fixes (no new class) | — | (filled when the change lands) | draft | — |
