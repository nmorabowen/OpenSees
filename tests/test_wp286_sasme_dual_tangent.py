"""WP-286: LadrunoSANISAND -dualTangent on IntScheme 129 (SAS-ME), binary-level gates.

The g++ oracle (test_wp286_sasme_dual_cpp.py) proves the templated SAS-ME transcription's
Dual<6> tangent equal to a finite difference of the transcription. These run the ENGINE:

  * the parser: `-dualTangent on` accepted on IntScheme 129 with TanType 2, refused with any
    other TanType; WITHOUT the flag the tangent stays off on 129 (opt-in, WP-286), so every
    SAS-ME deck that does not name it is unchanged;
  * `-dualTangent off` / default unchanged: the state, the census AND the tangent of a SAS-ME
    run are bit-identical between `off` and no flag, and `on` leaves the state, strain,
    substep census and sasStats bit-identical too (the double update is the same code);
  * the replay that computes the dual reproduces the production update bit for bit on every
    update (dualTangentStats replayMismatch == 0), so the D is the derivative of what ran;
  * the TANGENT the element gets (eleResponse 'tangent') is the `dualTangent` response and
    equals a Richardson central finite difference of the engine's own update
    (ladrunoSANISANDReplay from the committed state; only columns whose +/-h replays keep
    the substep record, the path and alpha_in) to < 1e-6: a triaxial state (TolR 1e-6), a
    rotated state with shear (TolR 1e-4), and states that re-seat alpha_in and hit the H
    floor -- while the continuum tangent SAS-ME hands out today (`consistentTangent`) is
    O(1e-2 .. 1) off (break-the-gate).

The adopted SAS setting throughout: -sasHFloor 1 -sasReseatHyst 1 -sasSoftCap 0.5,
-Presidual 0 -Pmin 0.0101 -flipAlphaIn init -honorTolR 0 -maxSubsteps 2000, TolF 1e-7.
"""
import math
import os
import sys

import pytest

from _testbed import ops

_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(_HERE), "Ladruno_scripts"))
import sanisand_replay as sr  # noqa: E402

pytestmark = [pytest.mark.zone_a]

P = list(sr.CAMPAIGN_PARAMS)
ADOPTED = ("-Presidual", 0.0, "-Pmin", 0.0101, "-maxSubsteps", 2000, "-flipAlphaIn", "init",
           "-honorTolR", 0, "-sasHFloor", 1.0, "-sasReseatHyst", 1.0, "-sasSoftCap", 0.5)
ON = ("-dualTangent", "on")
OFF = ("-dualTangent", "off")


def sas(tolr=1.0e-4, tantype=2, extra=()):
    return (129, tantype, 1, 1.0e-7, tolr) + ADOPTED + tuple(extra)


# ------------------------------------------------------------ the driver --
# One stdBrick, every node prescribed: u = eps . x, a HOMOGENEOUS strain (any of the
# six components), so the Gauss points see exactly the path. Element convention:
# tension positive, engineering shear, order xx yy zz xy yz xz.
_X = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]


def _u(eps, x):
    exx, eyy, ezz, gxy, gyz, gxz = eps
    return (exx * x[0] + 0.5 * gxy * x[1] + 0.5 * gxz * x[2],
            0.5 * gxy * x[0] + eyy * x[1] + 0.5 * gyz * x[2],
            0.5 * gxz * x[0] + 0.5 * gyz * x[1] + ezz * x[2])


def build(opts, path):
    """path: list of total strains (6), step 0 = 0. Series k drives node dof k."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for i, x in enumerate(_X):
        ops.node(i + 1, *map(float, x))
    ops.nDMaterial("LadrunoSANISAND", 1, *P, *opts)
    ops.element("stdBrick", 1, *range(1, 9), 1)
    tag = 0
    for i, x in enumerate(_X):
        us = [_u(e, x) for e in path]
        for d in range(3):
            tag += 1
            vals = [u[d] for u in us] + [us[-1][d]]
            ops.timeSeries("Path", tag, "-dt", 1.0, "-values", *vals)
            ops.pattern("Plain", tag, tag)
            ops.sp(i + 1, d + 1, 1.0)
    ops.constraints("Transformation")    # exact: the strain path never depends on the tangent
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", 1.0e-14, 20, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")


def g(name):
    return list(ops.eleResponse(1, "material", 1, name))


def snap():
    return dict(sig=g("stress"), eps=g("strain"), alpha=g("alpha"), ain=g("alpha_in"),
                z=g("fabric"), e=g("state")[24], tan=g("tangent"), dual=g("dualTangent"),
                cons=g("consistentTangent"), st=g("dualTangentStats"), sas=g("sasStats"))


def paths(kind):
    """(confinement steps at stage 0, plastic steps): total strains."""
    ev = -1.8e-4                                  # ~100 kPa isotropic, stage 0
    conf = [[ev * k / 10] * 3 + [0.0] * 3 for k in range(11)]
    e = list(conf[-1])
    out = []
    for k in range(40):
        if kind == "triax":                       # axial shortening, lateral expansion
            d = [-2.0e-4, 0.6e-4, 0.6e-4, 0, 0, 0]
        elif kind == "rotated":                   # normal + shear, turning principal axes
            t = 0.12 * k
            d = [-1.0e-4, 0.3e-4 - 0.4e-4 * math.sin(t), 0.2e-4,
                 2.0e-4 * math.cos(t), 1.0e-4 * math.sin(t), -0.5e-4 * math.cos(2 * t)]
        else:                                     # cyclic shear: re-seats, H floor
            sg = 1.0 if (k // 8) % 2 == 0 else -1.0
            d = [-0.2e-4, -0.1e-4, 0.1e-4, sg * 3.0e-4, sg * 0.5e-4, 0.0]
        e = [a + b for a, b in zip(e, d)]
        out.append(list(e))
    return conf, out


def run(kind, opts, n_plastic=None, every=None):
    conf, pl = paths(kind)
    pl = pl[:n_plastic] if n_plastic else pl
    build(opts, conf + pl)
    ops.updateMaterialStage("-material", 1, "-stage", 0)
    for _ in range(len(conf) - 1):
        assert ops.analyze(1) == 0
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    rows = []
    for _ in range(len(pl)):
        rc = ops.analyze(1)
        rows.append((rc, every() if every else None))
    return rows


def _hex(v):
    return [float(x).hex() for x in v]


def _state_row():
    return (_hex(g("stress")) + _hex(g("strain")) + _hex(g("state")) + _hex(g("substepStats"))
            + _hex(g("sasStats")))


# ------------------------------------------------------------------ parser --
def _mode(opts):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    ops.nDMaterial("LadrunoSANISAND", 1, *P, *opts)
    for i, x in enumerate(_X):
        ops.node(i + 1, *map(float, x))
    ops.element("stdBrick", 1, *range(1, 9), 1)
    return list(ops.eleResponse(1, "material", 1, "tangentMode"))


def test_parser_opt_in_on_sasme():
    assert _mode(sas())[1] == 0.0, "SAS-ME without the flag must stay off (opt-in)"
    assert _mode(sas(extra=OFF))[1] == 0.0
    assert _mode(sas(extra=ON))[1] == 1.0
    ops.wipe()
    with pytest.raises(Exception):
        ops.nDMaterial("LadrunoSANISAND", 1, *P, *sas(tantype=1, extra=ON))
    ops.wipe()


# -------------------------------------------------------- bit identity --
@pytest.mark.parametrize("kind", ["triax", "rotated", "cyclic"])
def test_off_default_on_leave_the_state_bit_identical(kind):
    full = lambda: _state_row() + _hex(g("tangent"))
    a = run(kind, sas(), every=full)
    b = run(kind, sas(extra=OFF), every=full)
    assert a == b, f"{kind}: `-dualTangent off` differs from no flag"
    c = run(kind, sas(extra=ON), every=_state_row)
    a_state = [(rc, r[:len(c[0][1])]) for rc, r in a]
    assert a_state == c, f"{kind}: -dualTangent on moved the state"
    st = g("dualTangentStats")
    assert len(st) == 20
    assert st[0] == 1.0 and st[1] > 0 and st[14] == 0.0, f"replayMismatch: {st}"
    assert st[18] > 0, f"no dual tangent was handed out: {st}"


# ------------------------------------------------------------ the FD --
def _rel(A, B):
    num = math.sqrt(sum((a - b) ** 2 for a, b in zip(A, B)))
    return num / math.sqrt(sum(b * b for b in B))


def fd_case(kind, tolr, step):
    """The element tangent after plastic step `step` vs a Richardson central FD of the
    engine's update from the committed state before it (tension-positive, engineering
    shear: the element convention, in which the tangent response is given too)."""
    conf, pl = paths(kind)
    build(sas(tolr, extra=ON), conf + pl[:step + 1])
    ops.updateMaterialStage("-material", 1, "-stage", 0)
    for _ in range(len(conf) - 1):
        assert ops.analyze(1) == 0
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    for _ in range(step):
        assert ops.analyze(1) == 0
    k = snap()
    assert ops.analyze(1) == 0
    k1 = snap()
    de = [a - b for a, b in zip(k1["eps"], k["eps"])]
    run_ = lambda d: sr.replay(ops, 1, k["sig"], k["alpha"], k["ain"], k["z"], k["e"], d,
                               "tensionPositive")
    base = run_(de)
    rep = max(abs(a - b) for a, b in zip(base["sigma"], k1["sig"])) / max(map(abs, k1["sig"]))
    key = lambda r: ([x["outcome"] for x in r["trace"]], r["path"], r["alpha_in"])
    k0 = key(base)
    scale = max(map(abs, de))
    D = [0.0] * 36
    used = []
    for j in range(6):
        col = None
        for hr in (1e-6, 1e-7):
            cs = []
            for h in (hr * scale, hr * scale / 3.0):
                dp, dm = list(de), list(de)
                dp[j] += h
                dm[j] -= h
                rp, rm = run_(dp), run_(dm)
                if key(rp) != k0 or key(rm) != k0:
                    break
                cs.append([(a - b) / (2.0 * h) for a, b in zip(rp["sigma"], rm["sigma"])])
            if len(cs) == 2:
                col = [(9.0 * b - a) / 8.0 for a, b in zip(cs[0], cs[1])]
                used.append(hr)
                break
        if col is None:
            return None
        for i in range(6):
            D[6 * i + j] = col[i]
    reseat = k1["ain"] != k["ain"]
    return dict(k=k, k1=k1, fd=D, rep=rep, used=used, reseat=reseat)


@pytest.mark.parametrize("kind,tolr,step", [
    ("triax", 1.0e-6, 3),       # a drained-triaxial-type state, the map stable at 1e-6
    ("rotated", 1.0e-4, 6),     # rotated principal axes with shear, the deck tolerance
    ("rotated", 1.0e-4, 15),
    ("cyclic", 1.0e-4, 8),      # the first reversed step: alpha_in re-seats, H floor
    ("cyclic", 1.0e-4, 16),
])
def test_element_tangent_is_the_derivative_of_the_executed_update(kind, tolr, step):
    r = fd_case(kind, tolr, step)
    assert r is not None, "no decision-safe FD step"
    assert r["rep"] < 1e-12, f"the replay does not reproduce the step ({r['rep']:.2e})"
    k1 = r["k1"]
    st = k1["st"]
    assert st[6] == 1.0 and st[14] == 0.0, f"not a valid dual / replay mismatch: {st}"
    assert k1["tan"] == k1["dual"], "getTangent under TanType 2 is not the dual tangent"
    e_dual = _rel(k1["dual"], r["fd"])
    e_cont = _rel(k1["cons"], r["fd"])
    assert e_dual < 1e-6, f"{kind}/{step}: dual vs FD {e_dual:.2e} (continuum {e_cont:.2e})"
    assert e_cont > 1e-3, f"{kind}/{step}: the gate cannot fail here (continuum {e_cont:.2e})"
    if kind == "cyclic" and step in (8, 16):
        assert r["reseat"], "the reversal step did not re-seat alpha_in"
        sasst = k1["sas"]
        assert sasst[33] > 0, "no H-floor hit counted (sasStats hFloored)"
