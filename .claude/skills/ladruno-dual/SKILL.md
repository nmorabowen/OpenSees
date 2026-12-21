---
name: ladruno-dual
description: >
  Run and implement the Ladruno dual-number program (forward-mode automatic differentiation,
  WP-262 onward): LadrunoDual.h, kernels templated on the scalar, dual tangent oracles, dual
  production tangents replacing finite differences / secants / stubs, and DDM sensitivities by
  parameter-seeded duals. Use when the user runs "/ladruno-dual <wp>" (262, 263, 264, 265, 266,
  267, …) or asks to start, continue, orchestrate, review or unblock a dual-number work package;
  and before templating any fork kernel on a scalar type, writing a dual tangent oracle, replacing
  a numerical tangent with a dual one, or implementing getStressSensitivity / commitSensitivity
  with duals. Holds the work-package map, the roster, the protocol, the worker rules and the
  dispatch briefs.
---

# `/ladruno-dual <wp>` — run one dual-number work package

**Authority:** the plan `Ladruno_implementation/_wp262_dual_orchestration_plan.md` and the
program issue ("Program: dual numbers (WP-262…)", label `program`). This skill is the operating
layer. When they disagree, the plan wins; fix the skill in the same PR.

**Two modes.**
- **Orchestrator:** the session that runs `/ladruno-dual <wp>`. It plans, claims, dispatches,
  launches builds, verifies and records. It does not edit a worker's files while that worker runs.
- **Worker:** an agent dispatched with a brief from [references/wp-briefs.md](references/wp-briefs.md).
  It implements one WP in its own worktree under the worker rules below.

## The map (plan §1)

```
WAVE 0  WP-262  LadrunoDual.h + J2/Lemaitre kernels + UniaxialJ2 DDM + this skill   (PR #1172)
WAVE 1  WP-263 D-RC      RC returnMap3D Dual<6> tangent + Newton-iteration measurement  -> decision D2
        WP-264 D-C3D     Concrete3D FD driver gradients -> dual; RebarBuckling dfactor -> Dual<1>
        WP-265 D-IMPLEX  tangent gates that bite: IMPL-EX identity + non-zero mutation IDENT floor
        WP-266 D-UP1     LadrunoUP hypo GP residual templated; Dual<32> element-Jacobian oracle
        WP-267 D-SENS2   DDM for LadrunoCohesiveHinge + LadrunoBondSlip (WP-262 recipe)
WAVE 2  WP-269 D-COROT   corot consistent tangent by Dual<3n>, opt-in -corotTangent consistent (PR #1193)
        D-HS, D-SAN (after D2), D-MORTAR, D-UPDDM, apeGmsh G1     (numbers claimed later)
WAVE 3  decided at the wave-2 close
        WP-273 D-PERF    per-call cost of the dual tangents (corot, mortar -geomtan, SANISAND/RC
                         -dualTangent, LadrunoDual.h); defaults and tangents unchanged (PR #1206)
        WP-279 D-LAZY    SANISAND lazy dual: computed only when the tangent is read (adaptive
                         eager/lazy), same bits as the eager pass (PR #1223)
        WP-286 D-SAS     SANISAND IntScheme 129 (SAS-ME) dual tangent, opt-in -dualTangent on:
                         templated SAS-ME transcription (LadrunoSANISANDSasMEKernel.h), lazy
                         replay of the recorded update, bit-checked against production
        WP-274 D-SWITCH  runtime tangent switch: exact first, robust fallback (setParameter tokens)
        WP-278/280       SANISAND -dualTangent ON by default, lazy strategy by default
        WP-311 D-FREEZE  SANISAND -dualFreezeStep: substep size held fixed (diagnostic, default off)
        WP-313 D-LANES   LadrunoDual SSE2 lanes + fused accumulate, bit-identical (PR #1367)
NEXT    NorSand oracle as a fork test: a NEW WP cut from ladruno after #896 merges (owner,
        2026-12-21); prototype in research note 10. HySand: plan only.
```

- Branches are cut from `origin/ladruno`, which carries `LadrunoDual.h`. Each PR is opened with
  `--base ladruno`, never against another WP's branch.
- **File ownership in wave 1:** 263 owns `LadrunoRCKernel.h`, `LadrunoRCConcrete.*`,
  `LadrunoRCFiniteStrain.*`. 264 owns `LadrunoConcrete3DKernel.h`, `LadrunoConcrete3D.*`,
  `LadrunoRebarBuckling.*`. 265 owns `Ladruno_scripts/mutation_gate.py`, `SRC/Ladruno_mutation.h`
  and new `tests/test_*tangent_gate*`. 266 owns `SRC/element/ladrunoUP/*`. 267 owns
  `LadrunoCohesiveHinge.*` (uniaxial) and `LadrunoBondSlip.*`.
  **`LadrunoDual.h` belongs to nobody in wave 1:** a worker that needs a new primitive reports it
  and the orchestrator adds it in a separate small commit.
- `LadrunoOptSpec.h` is shared. A worker that adds an option there touches only its own lines and
  says so in its report.

## Roster (plan §4) — set `model` and `effort` on every Agent call

| Role | `model` · `effort` | WPs |
|---|---|---|
| Orchestrator | this session (Opus) or Fable · high; max at D2 / D3 | all |
| Kernel templating + oracle authors | opus · high | 263, 264, 265, 266 |
| Recipe ports | opus · medium | 267 |
| Harnesses | sonnet · medium | M0, M1 |
| Critic at ready-flip | the other family: fable · high for Opus authors | every WP |
| Read-only sweeps | `Explore`, "very thorough" | any |

## Orchestrator loop

1. **Boot (≤ 8 tool calls):**
   - `ListAgents`, and `gh issue list --label in-flight`, for duplicates;
   - the program issue with its comments;
   - the WP's draft PR and its last `### Handoff`;
   - `git fetch origin`.
2. **Claim:**
   - post the WP number on the program issue;
   - branch `wp/<n>-<slug>` from the base named in the brief;
   - open a draft PR, `--base ladruno`, on day one.
3. **Dispatch:**
   - copy the brief, then fill in the PR number and the last handoff's **Next**;
   - `subagent_type: general-purpose`, the roster's model and effort, `isolation: "worktree"`;
   - independent workers go in one message; never poll them.
4. **Verify — never accept a worker's word:**
   - re-run the worker's g++ checks and the static gates yourself;
   - **you launch every MSVC build**, in the worker's worktree:
     `cmd /c "call Ladruno_scripts\setup_env.bat && Ladruno_scripts\build.bat" > <log>` in the background;
   - run binary tests with `py -3.12 -S Ladruno_scripts/ci_run_pytest.py -- <test files>`, from `tests/`;
   - check `ladrunoBuild` = the worker's head;
   - every reported number names the build hash, the deck, the output path and the date.
5. **Review:** one out-of-family critic at ready-flip, briefed with the diff and the plan row; then `/code-review high` for C++.
6. **Land:**
   - Zone-A on demand with `gh workflow run ladruno.yml --ref <branch>`;
   - read CI with `ccd_pr` and Auto-fix;
   - **merges are the owner's** (plan §8 item 5, 2026-11-28).
7. **Record:**
   - a handoff on the PR;
   - the board row on #937 and the program issue refreshed;
   - measurements go into the research bench (`gitAPE/dual-numbers-opensees/research/`).

## Worker rules (verbatim in every brief; plan §6)

1. **Template, don't fork.** Write the kernel once as `template <class T>`, plus a `P` for the
   constants when parameters are seeded. Keep the `double` entry point with its old name and
   signature, and keep every caller unchanged.
2. **Bit-identity is the first gate.** Before any derivative work, prove the `double` path
   unchanged, in one of two ways:
   - diff the existing C++ checks' `%.17g` output against the pre-WP headers
     (`git show origin/ladruno:<path>` copies on a first `-I`);
   - or compare bit for bit against a verbatim transcription of the old code inside your check
     (the WP-262 `tests/ladruno_uniaxialj2_dual_check.cpp` pattern).

   Byte-exact replay lanes, Concrete3D's above all, must stay byte-exact.
3. **Branches and tolerances read `value(x)`.** There is no implicit `Dual → double`; never add one.
   Mixed `double`/`Dual` operators exist in `LadrunoDual.h`.
4. **A local Newton gets the IFT step:** after convergence, one Newton step with its value
   zeroed: `T c = R/dR; ladruno_dual::zero_value(c); x -= c;` inside
   `if constexpr (ladruno_dual::is_dual<T>::value)`. A vector local solve uses the converged
   Jacobian. Quirk: `WP-262-dual-derivative-lags-local-newton.md`.
   **Iterate on the values, not in Dual** (WP-273): run the loop with the `double`
   instantiation (same operations, same bits) and take only that step in Dual, with the
   EXACT Jacobian; its lanes do not depend on the lanes the iterate carried, so iterating them
   is pure cost (mortar: half the pass). Exception: a map defined by its iterate (SANISAND's
   intersection factor) keeps its lanes through the iterations. Quirk:
   `WP-273-iterating-a-local-newton-in-dual-is-dead-work.md`.
   **An oracle of a hand tangent is the exception:** there, push the duals THROUGH the local
   Newton iterations. The IFT step would rebuild the hand Jacobian and make the check circular.
   Use the IFT only at a root found by a non-differentiable search (a bracket scan): at the
   root, `dx -= r_dual / r_x` (NorSand pi_i, research note 10).
5. **Every oracle has a break-the-gate leg:** a mutant it must flag, such as a symmetrized
   tangent, dropped history sensitivities or a dropped term.
6. **Kinks keep their dedicated handling:** apex, the hydrostatic axis, repeated eigenvalues,
   `sqrt(0)`, `acos(±1)`. Never push a dual through an eigen-solver at a degenerate state. Prefer
   invariant forms or the closed-form isotropic-function derivative
   (`LogStrainKernel.h::isoFunction` handles degeneracy).
7. **Production replaces only an FD, a secant or a stub.** An analytic tangent that passes the
   oracle stays. A new production tangent ships behind an option first, and the WP reports its
   numbers.
8. **Zero vanilla files**, unless your brief says otherwise.
9. **Do not run `build.bat`.** The orchestrator builds. Compile your header-only checks with g++
   (`-O2 -std=c++17`, `*cxx_runtime_flags()` in the pytest wrapper; **no `-march=native`**).
   Write the binary-level tests; the orchestrator runs them.
10. **Ledger:**
    - `Ladruno_implementation/ledger/implementations/WP-<n>-<slug>.md`, plus a quirk fragment
      for every trap;
    - never edit `LEDGER_*.md`;
    - run `python ci/check_ledger_fragments.py`, `python ci/check_quirk_patterns.py`,
      `python ci/check_duplicate_defs.py` and `python Ladruno_scripts/stamp_headers.py --check`
      (a new fork file goes into its `GLOBS`).
11. **Commit on your WP branch only**, staged by path, with the trailer lines the session gives
    you. Push, and keep the draft PR body current. Finish with a `### Handoff` comment on the PR
    (template: `Ladruno_internal/ISSUES.md` §3).
12. Read code from `origin/ladruno` (or your base) when in doubt. Quote the code you make claims
    about, with `file:line`.

## Lessons since wave 3 (read before proposing a new dual WP)

Evidence: research notes 07, 09 and 10 in `gitAPE/dual-numbers-opensees/research/`; handoffs
on #1174.

1. **The dual pays where no consistent tangent exists**: explicit substepping, secant branches,
   a chain of substeps (SANISAND: 3–12x fewer Newton iterations on the small decks; SFIM 13 %
   faster to 200 kN). **Where a closed-form tangent exists, the dual is its oracle**, not a
   replacement (NorSand: the hand tangent agrees with the dual on every branch exercised).
2. **Exact does not mean better-converging (downside D1).** Two RC cases (note 06). The exact
   d22 as the slope of the σ₃₃ = 0 condensation Newton diverged on 1 of 64,000 random
   plane-stress states, so the loop steps on the secant and takes only the reported tangent from
   the dual. A capped interlock crack has an exact shear stiffness of 0, which ASDShellQ4's EAS
   inverts, so the dual derivative keeps the secant's 0.01·G floor. Every production dual tangent
   ships with WP-274's fallback.
   **Do not generalize "iterate on the secant":** with transverse shear (PlateFiber) that secant
   converges only linearly and runs out of its 25 iterations, in both tangent modes
   (issue #1410). A local solve needs a safeguard (a bracket), and its gate must cover every
   strain component the view carries: the 64,000 states had no transverse shear.
3. **The exact tangent exposes the integrator's noise floor.** SANISAND at TolE 1e-4 stalls
   under a global tolerance tighter than ~1e-5. Rule: guide 86 §6.1 and
   `LEGACY-newton-cannot-reach-a-tight-normdispincr-on.md` (`-honorTolR 1` with
   TolR ≤ 10x the global tolerance; otherwise keep TolE 1e-4).
4. **Do not differentiate around the substep controller.** Freezing the substep size (WP-311)
   removes the 3‖Ce‖ caps, which are the controller's derivative, but converges worse: the
   stalls come from jumps where the substep partition changes. Kept as a diagnostic only.
5. **The per-iteration cost is structural.** On the footing the SANISAND dual costs ~4.2x
   TanType 1 per iteration (7 doubles per scalar; the replay is data-movement bound). SSE2 lanes
   and fused accumulate (WP-313) trim 8–11 % bit-identically; nothing at that level will close the
   gap. Savings come from fewer dual passes (lazy, WP-279/280) or a mixed mode, not faster ones.
   Profile before optimizing (note 09 §9.11–9.13).
6. **Eigen solvers and the Lode angle in an oracle.** A dual through Jacobi on an exactly
   diagonal matrix never reaches the eigenvectors: seed only the normal components (`Dual<3>`)
   on diagonal paths, all six on non-coaxial ones. `acos(sin 3θ)` at sin 3θ = ±1 amplifies the
   dual's round-off by ~1e7: an oracle residual of ~1e-8 on triaxial paths is the oracle's, not
   the kernel's (note 10). Tighten the local tolerances to tell convergence residuals (they fall)
   from tangent errors (they do not).
7. **Bit-identity for lane-level changes:** build ship and reference (`LADRUNO_DUAL_NO_SIMD`,
   `LADRUNO_DUAL_NO_FUSED`, `LADRUNO_SANISAND_NO_FORCEINLINE`) and compare a per-case hash of the
   tangent bits, with a reassociating mutant that must differ; g++ with `-ffp-contract=off`
   (`tests/test_wp313_sanisand_dual_lanes_cpp.py`).
8. **A kernel without hand edits:** a scalar-generic copy can be generated by text transform
   (namespace, `std::` math to wrappers, constants kept `double`) and included under
   `#define double Real`. Prototype only; production kernels stay `template <class T>`.
