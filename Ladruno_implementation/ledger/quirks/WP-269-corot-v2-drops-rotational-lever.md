---
wp: WP-269
title: "SolidTransformationCorot v2.0 tangent drops the rotational lever Gamma^T W Gamma, a total-stress term, not O(strain)"
date: 2026-11-29
status: "open"
---
### `-geom corot` Newton expands (residual grows ×1.5–2 per iteration) when the element carries a large stress at small strain: the v2.0 tangent drops Γᵀ W Γ

- **Bites:** any `-geom corot` element (LadrunoBrick, BezierTet10, LadrunoUP) whose total
  stress is large relative to its stiffness while the strain is small. The clearest case
  is an undrained u-p element: the pore pressure carries p ≈ q, the skeleton strain is
  ~1e-4. Issue #1186 (LadrunoUP corot consolidation, q/E = 0.2) is this.
- **Why:** the corot force is f_b = R f_d,b − (1/n) Σ R f_d,a − Γ_{:,b}ᵀ m with
  m = Σ x_a⁰ × R f_d,a. Its lever-arm derivative −Γᵀ ∂m/∂u (f_d fixed) has TWO parts:
  - Γᵀ spin(R f_d,b) — this is G1ᵀ, and v2.0 assembles it (G1 + G1ᵀ);
  - Γᵀ W Γ with W = Σ_a spin(x_a⁰) spin(R f_d,a) — the element's total-stress virial.
  The pre-WP-269 comments said "the G2 lever-arm term equals G1ᵀ at equilibrium" and
  dropped the second part. It is not small: it is O(σ·V) on the rotational modes, like
  G1 itself, whatever the strain. The other deferred pieces (polar Hessian, material-
  frame coupling and its transpose partner) ARE O(strain).
- **Measured** (`tests/ladruno_corot_dual_check.cpp`, leg D, ‖part‖/‖K‖ max-norm): the
  remainder of the v2.0 gap after the polar Hessian and the material-frame pair are
  removed equals Γᵀ W Γ to 3e-16, and it is the largest single piece on most states
  (H8 rotated 3 %: 1.3e-2 of a 1.4e-2 gap; plastic 15 %: 6.2e-2 of 6.3e-2).
- **#1186:** the leg-G model of the deck (8 u-p H8, undrained state, x/y fixed) gives the
  Newton error-map spectral radius ρ(I − A_T⁻¹ A_J):
  - v2.0 at q/E = 0.05 / 0.1 / 0.2 / 0.25, Newmark(0.6, 0.6): 0.17 / 0.44 / 1.97 / 6.5
    (the issue: converges at 0.05 and 0.1, residual grows ×1.66 at 0.2);
  - v2.0 + Γᵀ W Γ alone: ≤ 0.001; the full consistent tangent: 1e-15;
  - the consistent u-p coupling G(Q) alone changes nothing (R ≈ I in an oedometer).
  The deck run (`tests/_testbed/corot_consistent_newton.py --probe1186`) is the
  binary measurement; until it is run, the model is the evidence.
- **Fix:** `-corotTangent consistent` (WP-269) on the element. A cheaper analytic fix
  (v2.0 + Γᵀ W Γ, ~no extra cost) is not shipped: it would change the default path.
- **Grep:** `G1 + G1ᵀ` / `G2` in `SRC/element/solidTransformation/SolidTransformationCorot.*`.
