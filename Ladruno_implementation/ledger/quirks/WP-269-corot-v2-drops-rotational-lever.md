---
wp: WP-269
title: "SolidTransformationCorot v2.0 tangent drops the rotational lever Gamma^T W Gamma, a total-stress term, not O(strain)"
date: 2026-11-29
status: "fixed-by WP-276"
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
- **#1186, the model:** the leg-G model of the deck (8 u-p H8, undrained state, x/y fixed)
  gives the Newton error-map spectral radius ρ(I − A_T⁻¹ A_J):
  - v2.0 at q/E = 0.05 / 0.1 / 0.2 / 0.25, Newmark(0.6, 0.6): 0.17 / 0.44 / 1.97 / 6.5;
  - v2.0 + Γᵀ W Γ alone: ≤ 0.001; the full consistent tangent: 1e-15;
  - the consistent u-p coupling G(Q) alone changes nothing (R ≈ I in an oedometer).
- **#1186, the binary** (MSVC build d63dab7b1, 2026-11-29; the review's probe and
  `tests/_testbed/corot_consistent_newton.py --probe1186 --probe-iters 100`, Newmark(0.6, 0.6),
  q/E = 0.2, step 2 forced to tol 1e-30):
  - default: the residual GROWS ×1.506 per iteration in the steady phase, from 1e-11 to 6e2
    over about 75 iterations, then saturates (×1.46 endpoint to endpoint, iteration 6 → 92);
  - `-corotTangent consistent`: no growth, ×1.006 over 100 iterations, the residual stays in
    3.5e-12 … 1.5e-11 (an earlier ×1.088 over 30 iterations was window noise).
  - The model's ρ = 1.97, the binary's 1.506 and the issue's 1.66 (on a different build and
    run) disagree by about 30 %. The gap is unexplained: the model uses one undrained
    linearization state, x/y-fixed nodes, and stabilization off.
- **Fix:** `-corotTangent consistent` (WP-269) on the element. A cheaper analytic fix
  (v2.0 + Γᵀ W Γ, ~no extra cost) is not shipped: it would change the default path.
  Under the battery Newmark(0.6, 0.3025) the flag removes the expanding mode (the column
  runs its 40 steps) but Newton stays linear at 1 − β/γ ≈ 0.49: that is the separate c2
  mismatch (#1180, quirk WP-266-newmark-c2-vs-incremental-p-row).
- **Grep:** `G1 + G1ᵀ` / `G2` in `SRC/element/solidTransformation/SolidTransformationCorot.*`.

#### Follow-up (WP-276)

- **Fixed in the default.** `-geom corot` now ships v2 = v2.0 + Γᵀ W Γ (closed form,
  `SRC/element/solidTransformation/LadrunoCorotLever.h`, step (2b) of
  `SolidTransformationCorot::globalizeStiff`). The #1186 model gives ρ ≤ 8.2e-4 at
  Newmark(0.6, 0.6) for every q/E (legacy: 1.97 at q/E 0.2), and 0.485 under the battery
  Newmark(0.6, 0.3025): the #1180 c2 mismatch remains, WP-275's.
- **The old tangent:** `-corotTangent legacy` (METHOD_COROT_LEGACY = 5), bit for bit, to
  reproduce a run made before WP-276. A database saved before WP-276 carries id 1 and so
  restores with the NEW default; rebuild it with `-corotTangent legacy` to replay it.
- **What v2 still defers:** the polar Hessian and the material-frame coupling with its
  transpose partner, both O(strain). v2 equals the Dual oracle minus exactly those two to
  4e-16 (leg H). It is not uniformly closer entry-wise: on the Tet10 rotated 3 % state the
  max-norm gap reads 1.5e-2 (v2) vs 1.3e-2 (legacy), the lever cancelling part of the
  material-frame pair at the worst entry. `-corotTangent consistent` remains the exact one.
- **Grep:** `corotRotationalLever` / `METHOD_COROT_LEGACY` in `SRC/element/solidTransformation/`.
