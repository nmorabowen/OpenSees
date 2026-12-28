---
wp: WP-260i
title: "Under -implex a tight energy test or a displacement test only buys one more solve"
date: 2026-12-28
pr: "#1610"
---
### Under `-implex` a `NormDispIncr` test, or an `EnergyIncr` test below round-off, only buys one more solve per step

**Symptom.** Every step takes at least 2 iterations, and the second one changes nothing.

**Cause.** The law is affine within a step, so the first solve already leaves round-off. The tests see that in different ways:

- `NormDispIncr` looks at the last correction. It always needs one more solve to see that nothing is left.
- `EnergyIncr` multiplies the last correction by the new residual. It can see it after the first solve, but only with a tolerance above the round-off of the model. On a wall building one good solve left 1e-4 to 1e-1 N mm, so 1e-9 always asked for a second one.
- `NormUnbalance` looks at the new residual, and sees it after the first solve too.

**What to do.** Use `NormUnbalance` with an absolute tolerance in the gap between round-off and the smallest residual of a step that needs more work (`testNorms` shows both). On a wall building of 21,234 shells (model of 2026-12-15, N and mm, `-implex` bars), pushed as a ramp in X and in Y with `betaKc` or `betaK0`, that gap was 151 to 4.3e5, and 24 to 4.1e4
with larger steps and `-nativePlaneStress`. A tolerance of 1e3 gave 1.27x to 1.29x per step with the same displacements to 6e-7. `EnergyIncr` 1 gave the same, but it has no room: it had to reject 1.01 in Y, and with larger steps it accepted one step too early. The gap belongs to the model, its units, its damping and its step: read it again when one of them changes. It can close when the
bars are not `-implex`, for example in fiber columns. A relative residual test can stop the run before cracking, because the residual it divides by is already round-off.
