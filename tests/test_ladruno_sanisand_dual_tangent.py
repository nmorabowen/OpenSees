"""WP-272 (D-SAN, #1174): LadrunoSANISAND -dualTangent, binary-level gates.

The C++ gates (test_ladruno_sanisand_kernel_cpp.py) prove the extracted kernel
and its glue bit-identical to vanilla ManzariDafalias and the Dual<6> tangent
equal to a finite difference of the executed map. These run the ENGINE:

  * DEFAULT unchanged: the WP-127/129/130 byte-identity baselines
    (test_ladruno_sanisand_replay_counters.py, test_ladruno_sanisand_sasme.py,
    test_ladruno_sanisand_cppm_newton.py) already pin LadrunoSANISAND IntScheme 1
    to the pre-WP binary; nothing here re-pins them;
  * STATE identical with the flag: -dualTangent on runs the update in Dual<6>,
    whose value path must leave every committed stress / strain / state slot and
    the substep census bit-identical to the default run (3D cube and plane-strain
    quad, cyclic, with a reversal);
  * the TANGENT the element gets (eleResponse 'tangent' = getTangent) is the
    `dualTangent` response, and equals a one-sided, direction-safe finite
    difference of the engine's own map (ladrunoSANISANDReplay from the committed
    state; per column the sign whose replay keeps alpha_in, the path and the
    substep outcome record) -- while the TanType-2 chain (`consistentTangent`)
    is O(1) off it (break-the-gate, and the measured defect: quirk
    WP-272-tantype2-chain-reset-by-drift-correction);
  * IntScheme 2: the implicit-function tangent at the CPPM root equals the FD of the
    replayed return at a tight local TolR (1e-12);
  * the parser refuses -dualTangent where it cannot act.
"""
import math
import os
import sys

import pytest

from _testbed import ops
import test_ladruno_sanisand as sani
import wp127_sanisand_byteid as b127

pytestmark = [pytest.mark.zone_a]

_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(_HERE), "Ladruno_scripts"))

OPTS = (1, 2, 1, 1e-7, 1e-7)          # IntScheme 1, TanType 2
DUAL = ("-dualTangent", "on")


def _snap():
    g = lambda name: [float(x).hex() for x in ops.eleResponse(1, "material", 1, name)]
    return g("stress") + g("strain") + g("state") + g("substepStats")


def _rows3d(incs, extra):
    b127._build_3d("LadrunoSANISAND", b127._PARAMS, OPTS + tuple(extra), 10, 3.0e-6, incs)
    rows = []
    ops.updateMaterialStage("-material", 1, "-stage", 0)
    for _ in range(10):
        rows.append([ops.analyze(1)] + _snap())
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    for _ in range(len(incs)):
        rows.append([ops.analyze(1)] + _snap())
    return rows


def _rows_ps(incs, extra):
    b127._build_ps(b127._CAMPAIGN, (1, 2, 1, 1.0e-7, 1.0e-7, "-Presidual", 0.0, "-Pmin", 0.0101)
                   + tuple(extra), 10, 3.0e-6, incs)
    rows = []
    ops.updateMaterialStage("-material", 1, "-stage", 0)
    for _ in range(10):
        rows.append([ops.analyze(1)] + _snap())
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    for _ in range(len(incs)):
        rows.append([ops.analyze(1)] + _snap())
    return rows


def _cyc(e=2.0e-3):
    return ([(-e / 10, e / 10)] * 10 + [(e / 10, -e / 10)] * 20 + [(-e / 10, e / 10)] * 20)


@pytest.mark.parametrize("which", ["3d_mono", "3d_cyc", "ps_cyc"])
def test_dual_pass_leaves_the_state_bit_identical(which):
    if which == "3d_mono":
        f, incs = _rows3d, b127._iso_dev(40, 5.0e-3, 0.5)
    elif which == "3d_cyc":
        f, incs = _rows3d, _cyc()
    else:
        f, incs = _rows_ps, _cyc()
    a = f(incs, ())
    b = f(incs, DUAL)
    assert len(a) == len(b)
    for k, (ra, rb) in enumerate(zip(a, b)):
        assert ra == rb, f"{which}: step {k} differs with -dualTangent on"


def _stats():
    return list(ops.eleResponse(1, "material", 1, "dualTangentStats"))


def _mat(rows):
    return [[rows[6 * i + j] for j in range(6)] for i in range(6)]


def _rel(A, B):
    num = math.sqrt(sum((A[i][j] - B[i][j]) ** 2 for i in range(6) for j in range(6)))
    den = math.sqrt(sum(B[i][j] ** 2 for i in range(6) for j in range(6)))
    return num / den


def _fd_case(incs, n_before, opts=OPTS, e_conf=3.0e-6):
    """Run the 3D cube to step n_before + 1 with -dualTangent on; return the
    element tangent, the dualTangent and consistentTangent responses after that
    step, and a direction-safe one-sided second-order FD of the step's map by
    ladrunoSANISANDReplay from the committed state at n_before."""
    import sanisand_replay as sr

    b127._build_3d("LadrunoSANISAND", b127._PARAMS, tuple(opts) + DUAL, 10, e_conf, incs)
    ops.updateMaterialStage("-material", 1, "-stage", 0)
    for _ in range(10):
        assert ops.analyze(1) == 0
    ops.updateMaterialStage("-material", 1, "-stage", 1)

    def grab():
        g = lambda name: list(ops.eleResponse(1, "material", 1, name))
        return dict(sig=g("stress"), eps=g("strain"), alpha=g("alpha"), ain=g("alpha_in"),
                    z=g("fabric"), e=g("state")[24], tan=g("tangent"), dual=g("dualTangent"),
                    cons=g("consistentTangent"), st=g("dualTangentStats"))
    for _ in range(n_before - 1):
        assert ops.analyze(1) == 0
    prev = grab()
    assert ops.analyze(1) == 0
    k = grab()
    assert ops.analyze(1) == 0
    k1 = grab()
    de = [a - b for a, b in zip(k1["eps"], k["eps"])]
    dn = math.sqrt(sum((a - b) ** 2 for a, b in zip(k["eps"][:3], prev["eps"][:3]))
                   + 0.5 * sum((a - b) ** 2 for a, b in zip(k["eps"][3:], prev["eps"][3:])))
    run = lambda d: sr.replay(ops, 1, k["sig"], k["alpha"], k["ain"], k["z"], k["e"], d,
                              "tensionPositive", prev_incr_norm=dn)
    base = run(de)
    rep = max(abs(a - b) for a, b in zip(base["sigma"], k1["sig"])) / max(map(abs, k1["sig"]))
    codes0 = [r["outcome"] for r in base["trace"]]
    D = [[0.0] * 6 for _ in range(6)]
    ncols = 0
    for j in range(6):
        for sgn in (1.0, -1.0):
            h = 2.0e-9 * sgn
            outs = []
            for m in (1, 2):
                dp = list(de); dp[j] += m * h
                r = run(dp)
                if (r["alpha_in"] != base["alpha_in"] or r["path"] != base["path"]
                        or [x["outcome"] for x in r["trace"]] != codes0):
                    break
                outs.append(r["sigma"])
            if len(outs) == 2:
                for i in range(6):
                    D[i][j] = (-3.0 * base["sigma"][i] + 4.0 * outs[0][i] - outs[1][i]) / (2.0 * h)
                ncols += 1
                break
    return dict(tan=_mat(k1["tan"]), dual=_mat(k1["dual"]), cons=_mat(k1["cons"]), fd=D,
                ncols=ncols, rep=rep, stats=k1["st"])


def _rev_incs(e=5.0e-3):
    """The mono deck's loading leg for 20 steps, then the axial strain reversed (30
    steps). The first reversed step (21) resets alpha_in := alpha; steps 22 on are
    plastic in the opposite direction. ladrunoSANISANDReplay reproduces every step
    of it to ~1e-14 (a deck confined at e_conf = 2e-4 does NOT replay: 5e-3 .. 8e-2)."""
    return b127._iso_dev(40, e, 0.5)[:20] + [(0.5 * e / 40, -e / 40)] * 30


# Measured on the 00b73f76b binary (2026-11-29), ||D - D_fd|| / ||D_fd||:
#   mono (k1 = step 6)                 dual 1.5e-6   TanType 2 2.25
#   reversal_plastic (k1 = step 24)    dual 1.4e-7   TanType 2 2.23
#   degenerate (_cyc(), k1 = step 15)  both 7.3e-11
# The `degenerate` state is the one the first version of this test called
# "reversal": the e_conf = 3e-6 cube (p0 ~ 0.3 kPa) sits at the p_min clamp on its
# extension leg (stress = p_min I, tangent 0) and then follows a leg on which every
# ModifiedEuler substep takes the dGamma < 0 elastic branch and no drift correction
# succeeds, so BOTH tangents reduce to Ce and agree with the map. The TanType-2
# defect (quirk WP-272-tantype2-chain-reset-by-drift-correction) needs a plastic
# substep that Stress_Correction pulls back to the surface; there it is O(1).
@pytest.mark.parametrize("case", ["mono", "reversal_plastic", "degenerate"])
def test_element_tangent_is_the_derivative_of_the_executed_map(case):
    if case == "mono":
        r = _fd_case(b127._iso_dev(40, 5.0e-3, 0.5), 5)
    elif case == "reversal_plastic":
        r = _fd_case(_rev_incs(), 23)
    else:
        r = _fd_case(_cyc(), 14)
    assert r["rep"] < 1e-12, f"the replay does not reproduce the step ({r['rep']:.2e})"
    assert r["ncols"] == 6, f"only {r['ncols']} direction-safe FD columns"
    on, upd, nonfin, other, off, valid = r["stats"]
    assert on == 1.0 and upd > 0 and other == 0 and valid == 1.0, r["stats"]
    # getTangent under TanType 2 IS the dual tangent
    assert r["tan"] == r["dual"]
    e_dual = _rel(r["dual"], r["fd"])
    e_cons = _rel(r["cons"], r["fd"])
    print(f"\n{case}: ||D_dual - D_fd|| / ||D_fd|| = {e_dual:.3e}; TanType-2 chain: {e_cons:.3e}")
    assert e_dual < 1e-5
    if case == "degenerate":
        assert e_cons < 1e-5, "agree where both should: both tangents are Ce on this leg"
    else:
        assert e_cons > 0.1, "break-the-gate: the TanType-2 chain should be O(1) off the map's derivative"


def test_ill_conditioned_dual_tangent_falls_back():
    """The conditioning floor. The cap fires where a step STARTS with alpha_in ==
    alpha: (alpha - alpha_in):n is exactly 0 at the first substep (h = its 1e10
    sentinel, a constant), and only a hair above GetStateDependent's 1e-10 threshold
    at the next one, where d h / d eps ~ b0 / dot^2 makes the exact derivative 5e4
    x the TanType-2 tangent and more (measured on 00b73f76b). On _rev_incs that is
    exactly two steps, measured on df63173fe: step 1, the first plastic step after
    the stage flip (-flipAlphaIn init sets alpha_in := alpha), and step 21, the
    reversal (integrate()'s test resets alpha_in := alpha_n). No other step of the
    deck fires it. Above 20 ||Ce|| the material hands out the TanType-2 tangent and
    counts it in dualTangentStats slot [2].
    dualTangentStats counts integrate() CALLS, not steps. A zero-free-DOF step
    makes two of them on this build, and the count depends on the Newton path, so
    the test asserts only that the cap fired on these steps and on no other, and
    that the fallback tangent is the one in use."""
    b127._build_3d("LadrunoSANISAND", b127._PARAMS, OPTS + DUAL, 10, 3.0e-6, _rev_incs())
    ops.updateMaterialStage("-material", 1, "-stage", 0)
    for _ in range(10):
        assert ops.analyze(1) == 0
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    g = lambda name: list(ops.eleResponse(1, "material", 1, name))
    fired = []
    for step in range(1, 25):
        before = g("dualTangentStats")[2]
        assert ops.analyze(1) == 0
        on, upd, capped, other, off, valid = g("dualTangentStats")
        if capped > before:
            fired.append(step)
            # the fallback is the tangent in use
            assert valid == 0.0
            assert g("tangent") == g("consistentTangent")
        else:
            assert valid == 1.0 and g("tangent") == g("dualTangent")
    assert fired == [1, 21], f"the cap fired on steps {fired}"


def test_cppm_ift_tangent_is_the_derivative_of_the_return():
    """IntScheme 2 with -dualTangent: the implicit-function tangent at the CPPM root.
    With a tight local TolR (1e-12) the executed return IS its root, so the element
    tangent must equal the FD of the replayed return; the CPPM's own +CSigma
    (consistentTangent) is one iterate stale and misses the void-ratio term."""
    r = _fd_case(b127._iso_dev(40, 5.0e-3, 0.5), 5, opts=(2, 2, 1, 1e-7, 1e-12))
    assert r["rep"] < 1e-12, f"the replay does not reproduce the step ({r['rep']:.2e})"
    assert r["ncols"] == 6
    on, upd, nonfin, other, off, valid = r["stats"]
    assert on == 1.0 and upd > 0 and nonfin == 0 and valid == 1.0, r["stats"]
    assert r["tan"] == r["dual"]
    e_dual = _rel(r["dual"], r["fd"])
    e_cons = _rel(r["cons"], r["fd"])
    print(f"\ncppm: ||D_ift - D_fd|| / ||D_fd|| = {e_dual:.3e}; CPPM +CSigma: {e_cons:.3e}")
    assert e_dual < 1e-5
    assert e_cons > e_dual


@pytest.mark.parametrize("opts", [
    (129, 2, 1, 1e-7, 1e-7, "-dualTangent"),            # SAS-ME
    (1, 1, 1, 1e-7, 1e-7, "-dualTangent", "on"),        # TanType 1 never reads it
    (1, 0, 1, 1e-7, 1e-7, "-dualTangent"),              # TanType 0
    (1, 2, 1, 1e-7, 1e-7, "-implex", "-dualTangent"),   # -implex: tangent is Ce(p_n)
])
def test_parser_refuses_dual_tangent_where_it_cannot_act(opts):
    with pytest.raises(Exception):
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 3)
        ops.nDMaterial("LadrunoSANISAND", 1, *sani._PARAMS, *opts)


@pytest.mark.parametrize("opts", [
    (1, 2, 1, 1e-7, 1e-7, "-dualTangent"),
    (1, 2, 1, 1e-7, 1e-7, "-dualTangent", "on", "-maxSubsteps", 500),
    (1, 2, 1, 1e-7, 1e-7, "-dualTangent", "off"),
    (1, 2, 1, 1e-7, 1e-7, "-dualTangent", "-Pmin", 0.05),
    (2, 2, 1, 1e-7, 1e-10, "-dualTangent", "on"),        # IntScheme 2: the IFT tangent
])
def test_parser_accepts(opts):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    ops.nDMaterial("LadrunoSANISAND", 1, *sani._PARAMS, *opts)
