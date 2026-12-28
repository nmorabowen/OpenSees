---
wp: WP-260i
title: "Under -implex a tight energy or displacement test only buys one more solve"
date: 2026-12-28
pr: "#1610"
---
### Under `-implex` a tight `EnergyIncr` or `NormDispIncr` test only buys one more solve per step

**Symptom.** Every step takes at least 2 iterations, and the second one changes nothing.

**Cause.** The law is affine within a step, so the first solve already leaves round-off. `EnergyIncr` and `NormDispIncr` look at the last correction, so they need a second solve to see that nothing is left. `NormUnbalance` sees it after the first.

**What to do.** Use `NormUnbalance` with an absolute tolerance in the gap between round-off and the smallest residual of a step that needs more work (`testNorms` shows both). On a wall building of 21,234 shells (N and N mm) that gap was 23 to 4.1e4, and a tolerance
of 1e3 gave 1.27x per step with the same displacements to 8e-9. `EnergyIncr` 1 gave the same there, but with larger steps its gap was 0.5 to 1.4, and it accepted one step too early. The gap belongs to the model, its units and its step. It
closes when the bars are not `-implex`. A relative residual test can stop the run before cracking, because the residual it divides by is already round-off.
