---
wp: WP-215
title: "A relative residual ||Kx-b||/||b|| refuses good solves under Penalty; use the backward error"
date: 2026-10-26
pr: "#1027"
---
### Under Penalty a backward-stable K solve shows ‖Kx − b‖ / ‖b‖ ≈ 1e-4

- **Bites:** any acceptance check of a linear solve written as
  ‖Kx − b‖ / ‖b‖ < tol. WP-213's `LadrunoRitzKernel` used tol = 1e-4: on the
  tied-floor Penalty model (α = 1e14, kip-in) `eigen -fullGenLapack 1` then
  `residualModes -dir 1` was refused with "did not solve K x = f (relative
  residual 0.00016)" on UmfPack; with 2-3 modes, or after a re-run of ARPACK,
  it passed (#1025).
- **Why:** a backward-stable solve leaves a residual of order ε‖K‖‖x‖. Under
  Penalty ‖K‖ ≈ α while ‖b‖ ≈ k‖x‖, so the ratio is ≈ ε·α/k ≈ 1e-4: round-off,
  not a failed solve. Which right-hand side the check sees (it depends on the
  mode count) decides the outcome.
- **Fix/status:** measure the normwise backward error
  ‖Kx − b‖ / (‖ |K||x| ‖ + ‖b‖), with |K||x| from the same element sweep as
  Kx (`LadrunoRitzKernel::applyK` `absKX`). It is never above the old ratio,
  sits at ~ε for a good solve and at O(0.1) for `system Diagonal`, which is
  still refused. Same family as the Rayleigh-quotient floor
  (WP-213 penalty-eigenvalue-roundoff). Learned 2026-10-26 (WP-215, #1025).
- **But the backward error alone is diluted by the same Penalty rows**
  (review of #1027): K_s doubled scores 6e-14 with a 50 % forward error, a
  float32 solve 4.7e-12 with 100 %. The kernel also checks the energy balance
  |xᵀKx − xᵀb| / |xᵀb| < max(1e-4, 10 ε |x|ᵀ|K||x| / xᵀKx), which is not
  diluted (0.5, 1.8, 1.0 for the bad cases on the k = 500 test fixture).
  That separation holds for that fixture only: the round-off floor scales as
  α/k, so with soft springs (k = 5, α = 1e14) the tolerance reaches ≈ 3.9
  and a K_s-doubled solve passes. Any solve check under Penalty needs a
  measure that the α rows cannot swamp, and even this one goes blind once
  α/k approaches 1/ε.
