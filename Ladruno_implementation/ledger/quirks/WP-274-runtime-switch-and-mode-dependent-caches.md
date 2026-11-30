---
wp: WP-274
title: "A runtime tangent switch must not reset (or leave stale) the state that depends on the mode: SANISAND dual flags, LadrunoUP QrotBlk_, RC/HS Dtan"
pr: "#1207"
date: 2026-11-30
status: "open"
---
### A tangent switch with no step between breaks bit-identity, or the first tangent after a switch mixes modes

- **Bites:** anyone adding a runtime mode switch to a material or element that caches anything
  computed under the mode.
- **What each object caches, and the rule WP-274 follows:**
  - **LadrunoSANISAND:** `setLadrunoDualTangent()` (parser, clone, recvSelf) RESETS
    `mLadrunoDualValid/Capped`. Reusing it for the runtime switch would make on → off → on with no
    update between hand out TanType 2 instead of the dual tangent of the same state: not a no-op.
    The runtime switch sets only `mLadrunoDualTangent`. The flags are rewritten by every
    `integrate()` (false whenever the flag was off), so they always describe the current trial
    state; switching on after an off update hands out the robust tangent until the next update.
  - **LadrunoUP:** `QrotBlk_` is G(Q) under `-corotTangent consistent` and R̄Q under v2.0, built in
    `setDomain`/`update()` (and the WP-269 × WP-271 block of `updateParameter`). The switch
    rebuilds it at the current frame with the same arithmetic (`ladrunoRefreshCorotCoupling`), so a
    toggle returns it bit for bit and a tangent formed before the next update is consistent. The
    residual does not read it.
  - **LadrunoBrick / BezierTet10:** nothing cached; `globalizeStiff` reads the flag at call time.
  - **LadrunoRCConcrete / LadrunoHS:** `Dtan` is formed at each material update, so a switch takes
    effect at the NEXT update; until then `getTangent` returns the previous mode's tangent of the
    CURRENT state (consistent with it, not stale). It matters only to a tangent formed before any
    update, e.g. DisplacementControl's predictor. HS `d22Slope_` is rewritten by every
    `integrate3D()` before the σ₃₃ condensation reads it. RC under `-implex` with tangentMode 3:
    the commit pass leaves the explicit pass's tangent (WP-263 m1), so a switch right after a
    commit moves the next predictor only.
  - **LadrunoRCConcrete, condensed views (review of #1207, m4):** not state, but a path: the σ₃₃
    condensation iterates on the d22 of `itMode = (tangentMode == 3) ? 0 : tangentMode`
    (`LadrunoRCKernel.h`). Built in mode 0 a switch keeps the stress path bit-identical; built
    `-secant`/`-numericalTangent`, mode 3 iterates on mode 0's d22, not its own, so in PlaneStress
    and PlateFiber the switch moves the stress path at the condensation tolerance. Not changed
    (a kernel edit, and the default path is mode 0).
- **Gate:** `tests/test_wp274_runtime_tangent_switch.py::test_toggle_is_a_bit_identical_no_op`;
  the failed-step rollback (fail → switch → retry == switch → run, bit for bit) is
  `tests/test_wp274_tangent_fallback.py::test_failed_step_rollback_leaks_no_trial_state`.
