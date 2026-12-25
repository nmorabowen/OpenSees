---
wp: WP-232n
title: "An augmented-Lagrangian tie that updates its multiplier once per step is unstable in a transient run"
pr: "#1325"
date: 2026-12-23
---
### An augmented-Lagrangian tie that updates λ once per step (λ += K g at the commit) is unstable in a transient run

- **Bites:** a mass held by a tie or coupling with `-enforce al` whose multiplier advances only in `commitState`, under Newmark. The motion across the tie grows from round-off with no warning, and every step converges. A quasi-static run with the same tie is sound, which hides it.
- **Why:** λ += K g once per step is an integral spring, K Σ g, with no damping of its own. For one mass m with damping c under average acceleration the recursion is stable only if c Δt > 2 m. Undamped, the spectral radius is 1.108 per step at ω Δt = 0.1, 1.395 at 1 and 1.067 at 10 (ω² = K/m); the penalty alone gives 1. A dissipative Newmark (β = 0.3025, γ = 0.6) still grows at ω Δt = 0.1 and 1. Reducing the step does not help.
- **Workaround / status (2026-12-23, WP-232n):** the FE–MPM seam refuses `-enforce al` in `mpm mode implicit`; use `penalty`. The same once-per-commit line is in `LadrunoEmbeddedNode::commitState`, `LadrunoDistributingCoupling::commitState`, `LadrunoEmbeddedRebar` and `LadrunoKinematicCoupling` under `-alUpdate commit` (its default `-alUpdate iter` advances λ inside the step). Found by reading; those elements were not run or changed here.
- **Related:** once λ has moved at the commit, a `getResistingForce` that recomputes K g + λ counts the step's K g twice, so `reactions` after the step is wrong at a tied, fixed node. The seam tie keeps the P of the converged state instead. `LadrunoEmbeddedNode` and `LadrunoDistributingCoupling` recompute it under AL (read, not run).
