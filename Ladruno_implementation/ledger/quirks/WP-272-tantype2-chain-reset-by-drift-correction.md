---
wp: WP-272
title: "TanType 2 under IntScheme 1 is about TWICE the continuum tangent after any drift correction, and O(1) off the derivative of the map ModifiedEuler executes"
date: 2026-11-29
status: "open"
---
### `TanType 2` under `IntScheme 1` (the fork default pair) is ~2x the continuum tangent and O(1) off the map's derivative: `Stress_Correction` overwrites the running substep chain
- **Bites:** every `LadrunoSANISAND` / `ManzariDafalias` deck on `IntScheme 1`
  with `TanType 2` (the LadrunoSANISAND parser default since ADR-86b) hands the
  element a tangent that is neither the continuum tangent nor the algorithmic one.
  Newton converges linearly at best on a free-DOF problem, and nothing warns.
- **Why (verified on `abdcf1026`, `ManzariDafalias.cpp`):** `ModifiedEuler` builds
  `aCep_Consistent` as a substep chain, `aCep_Consistent = aCep_thisStep *
  (aD * aCep_Consistent + T * mIImix)` (`:2193`). But the accepted substep first
  calls `Stress_Correction`, which ENDS with `aCep_Consistent = aCep;` (`:3397`,
  the continuum tangent at the corrected state) whenever the substep left the
  yield surface by more than `TolF` -- i.e. on almost every plastic substep. The
  chain line then multiplies THAT: `thisStep * (aD * Cep + T I) ~ (1 + T) Cep`.
  A one-substep plastic increment hands out exactly `2 Cep` (shear entries
  6.745e4 vs `TanType 1`'s 3.373e4 at p = 107 kPa, `tests/ladruno_sanisand_kernel_check.cpp`
  `LSK_DUMP=fork_triax LSK_ID=4`).
- **And the continuum tangent is not the answer either.** The derivative of the
  map ModifiedEuler executes (WP-272's `Dual<6>`, = a direction-safe FD of the
  map to 1e-7) differs from both by O(1): the yield surface is tiny (radius
  `sqrt(2/3) m p`, 0.8 kPa at m = 0.01, p = 100), so a strain perturbation of
  `h` rotates the flow direction n by `~G h / (m p)` and the forward-evaluated
  plastic correction moves by `~ dGamma 2G G/(m p)` -- comparable to G once the
  increment exceeds `m p / G` (~3e-5). At an elastic->plastic transition the
  intersection factor adds `(Ce - Cep):d_eps * da/d_eps`, also O(G). Measured
  (`test_ladruno_sanisand_kernel_cpp.py::test_report_per_state_class`, ||T2 -
  D_fd|| / ||D_fd||, median): plastic 1.9, transition 1.3, reversal 1.0, multi-
  substep 2.6, low p 3.2 (max 196). The exact tangent can have NEGATIVE diagonal
  entries (dsigma_22/deps_22 = -2.3e4, dsigma_23/dgamma_23 = -5.4e4 on a triaxial
  state): unsymmetric AND indefinite.
- **Scope (measured on the 00b73f76b binary, `tests/test_ladruno_sanisand_dual_tangent.py`):**
  the doubling needs a PLASTIC substep that `Stress_Correction` pulls back to the
  surface. Where every substep takes `ModifiedEuler`'s `dGamma < 0` elastic branch
  and no correction succeeds (the e_conf = 3e-6 cube after its p_min clamp:
  stress far outside the surface, `meCalls` 2 / `accepted` 2 per update), the
  chain is `Ce (aD 0 + T I) = Ce`, exactly the map's derivative (7e-11) -- that
  state made the first binary break-the-gate leg fail. On plastic states the
  binary agrees with the g++ battery: mono 2.25, two steps after a reversal 2.23.
- **Seen in a global Newton:** `tests/_testbed/sanisand_newton_count.py cube_mono`
  (one stdBrick, drained triaxial to 2 % under LoadControl, full Newton, UmfPack,
  NormUnbalance 1e-2 kN) on the pre-WP engine f0b9a1df: TanType 2 needs 40.4
  iterations per step (4 steps rescued by line search), TanType 1 15.6.
- **Workaround/status (WP-272):** `-dualTangent on` (IntScheme 1, TanType 2)
  hands out the algorithmic tangent of the executed chain (with a conditioning
  cap: above 20 ||Ce|| it falls back to TanType 2). The cap fires on a step that
  STARTS with alpha_in == alpha: (alpha - alpha_in):n is 0 at the first substep
  (h = the 1e10 sentinel) and a hair above the 1e-10 threshold at the next one,
  where d h / d eps ~ b0 / dot^2 gives 5e4 x and up to 1e15 x. That is the first
  plastic step after the stage flip (-flipAlphaIn init sets alpha_in := alpha) and
  the step of each loading reversal (integrate()'s alpha_in := alpha_n); on
  `_rev_incs` (test_ladruno_sanisand_dual_tangent.py) exactly steps 1 and 21,
  measured on df63173fe. dualTangentStats counts integrate() CALLS, two per such
  step there, a number that follows the Newton path. Opt-in, the default is
  byte-identical (owner decision pending on the P5 Newton-count numbers). The
  vanilla chain is NOT fixed: `TanType 2` without the flag is unchanged.
