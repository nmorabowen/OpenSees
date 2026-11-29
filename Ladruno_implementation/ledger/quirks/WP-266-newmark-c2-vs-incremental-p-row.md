---
wp: WP-266
title: "LadrunoUP corot/hypo: Newmark scales the p-row rate block by gamma/(beta dt), the incremental residual by 1/dt"
pr: "#1177"
date: 2026-11-28
status: "open"
---
### LadrunoUP `-geom corot|hypo` under Newmark with γ ≠ β: hypo's Newton goes linear at 1 − β/γ, corot's fails

- **Bites:** anyone who runs a transient `LadrunoUP -geom hypo` or `-geom corot` deck under
  `integrator Newmark` with γ ≠ β. The hypo battery's `Newmark 0.6 0.3025` is one such case.
  - **hypo:** Newton on the p-rows converges linearly at about 1 − β/γ per iteration, whatever
    the element tangent. A better element Jacobian (wave-2 P4) does not change that.
  - **corot:** Newton fails at large strain. The mismatch forces ~20 iterations per step, and
    that exposes a separate, PRE-EXISTING unstable Newton mode (issue #1186).
  - **`-geom linear`:** not affected. It keeps the velocity-form p-row, which matches c2.
- **Why:** under corot / hypo, `getResistingForceIncInertia` replaces the whole p-row rate term
  by the INCREMENTAL form `[α Σ N_p tr(Δε) dv + (S + αH̃)(p − p_n)] / Δt` (corot:
  `[Qᵀ Δu_d + (S + αH̃)Δp]/Δt`). ADR 78 §3.3 adopted it to cure the chord defect and the
  mixed-scheme pump. Its derivative carries 1/Δt.
  - The integrator still builds the tangent as `K + c2·C`, with `getDamp`'s p-rows
    `[Q_curᵀ, S + αH̃]` and Newmark's c2 = γ/(βΔt).
  - At γ = 0.6, β = 0.3025 that is 1.98/Δt: the tangent's p-row rate block is twice the
    residual's derivative.
  - The code comment calls this "a uniform γ/β factor ... absorbed as an inexact-tangent term".
- **The arithmetic:** the WP-266 oracle table row "Newmark c2"
  (`tests/ladruno_up_hypo_dual_check.cpp`) is arithmetic, not a measurement. It gives
  ‖(c2 − 1/Δt)[Q_curᵀ, S + αH̃]‖/‖[J_pu J_pp]‖ = 0.94–1.00. That is larger than every
  dropped Jacobian block: 3× the fast-draining state's, 50–5000× the others.
- **The measurement** is the deck `tests/_testbed/up_hypo_consolidation_newton.py`. Its defaults
  are q/E = 0.2 and 40 steps of dt = 0.2. Corot and linear run without `-kozenyCarman`.
  Total Newton iterations, swept by the WP-266 out-of-family review (2026-11-28):

  | Newmark (γ, β) | c2·Δt | hypo | corot | linear |
  |---|---|---|---|---|
  | (0.6, 0.3025), the battery | 1.98 | 1045 | fails at step 2 | 40 |
  | (0.5, 0.5) | 1.00 | 385 | 40 | 40 |
  | (0.6, 0.6) | 1.00 | 368 | 40 | 40 |
  | (0.5, 0.25) | 2.00 | 1051 | fails at step 2 | 40 |
  | (0.75, 0.5) | 1.50 | 695 | fails at step 4 | 40 |

  - **hypo:** the per-iteration residual ratio is 0.49 under the battery and 0.22 under
    (0.5, 0.5). The 0.22 is what the dropped Jacobian blocks cost.
  - **corot under the battery:** step 1 converges in 20 iterations. In step 2 the residual
    reaches 7.3e-8, then grows ×1.52 per iteration to about 1e3, and the step fails after 96
    iterations. The pre-WP-266 engine gives the same norms, so WP-266 did not cause it.
  - **corot control:** Newmark(0.6, 0.6) forced to tol 1e-30 also grows ×1.66 per iteration once
    it reaches round-off. So an unstable Newton mode, seeded by round-off, exists with matched
    c2 too. It only matters when the c2 mismatch makes Newton iterate long enough to excite it.
    At q/E = 0.05 and 0.1, corot converges under the battery. Mechanism unknown: issue #1186.
- **Workaround:** for quasi-static consolidation on corot / hypo, use γ = β, i.e.
  `integrator Newmark 0.6 0.6`.
  - With γ = β, c2 = 1/Δt matches the incremental p-row, and γ = 0.6 keeps the battery's
    numerical damping.
  - Settlement / base p on the deck: (0.6, 0.6) −0.383943 / 943.86; battery −0.383942 / 943.82;
    (0.5, 0.5) −0.383880 / 940.47, 0.36 % off.
- **Open (the owner's call; not implemented in WP-266, a production change):** the integrator
  owns c2, and the Element API never exposes it, so the element cannot rescale `getDamp` by
  (1/Δt)/c2. The natural fix:
  - The incremental terms are functions of the trial displacement, so put (1/Δt)·[Q_curᵀ, S + αH̃]
    (corot: [Qᵀ, S + αH̃] on Δu_d) in `getTangentStiff`.
  - Zero `getDamp`'s p-rows while the incremental path is active.
  - This is exact for Newmark (c1 = 1), and for any integrator whose c1 = dU_trial/dU. The HHT
    variants are unchecked.
  - It needs a transient-context guard. `getTangentStiff` also serves static and eigen analyses,
    and `Domain::dT` is non-zero in statics (`Domain.cpp:2099`), so `dt > 0` alone does not mean
    "transient".
  - Tracked in issue #1180.

#### Follow-up (WP-269)

- **The #1186 mechanism, from a model:** the corot "unstable Newton mode" is the v2.0 tangent's
  dropped rotational lever Γᵀ W Γ (W = the element's total-stress virial), which scales with the
  pore pressure, not the strain. Quirk `WP-269-corot-v2-drops-rotational-lever`.
  - The leg-G model in `tests/ladruno_corot_dual_check.cpp` (the deck's column, undrained state)
    gives ρ(I − A_T⁻¹ A_J) = 1.97 at q/E = 0.2 under Newmark(0.6, 0.6) and 1.78 under the
    battery; 0.17 / 0.44 at q/E = 0.05 / 0.1. The issue saw ×1.66 / ×1.52, convergence at 0.05, 0.1.
  - With `-corotTangent consistent` the model gives 1e-15 (matched) and 0.485 = 1 − β/γ (battery):
    the c2 mismatch of this quirk is then all that is left.
  - Binary (MSVC d63dab7b1, Newmark(0.6, 0.6), step 2 forced to tol 1e-30): the default grows
    ×1.506 per iteration (1e-11 → 6e2 over ~75 iterations); `-corotTangent consistent` does not
    grow (×1.006 over 100 iterations, 3.5e-12 … 1.5e-11). Probe:
    `tests/_testbed/corot_consistent_newton.py --probe1186 --probe-iters 100`.
  - The model (1.97), the binary (1.506) and the issue (1.66) disagree by ~30 %; unexplained.
  - Under the battery integrator the flag lets the column run all 40 steps (default fails at
    step 2), at 18–20 iterations per step: this quirk's c2 contraction 1 − β/γ is all that is left.
