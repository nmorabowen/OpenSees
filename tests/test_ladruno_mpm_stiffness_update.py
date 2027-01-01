"""#1615: the step limits of the explicit MPM drivers after `updateParameter` of a stiffness.

Route S caches its limit (the drained pencil), and its materials answer the tangent of their last step. Until #1615 a
stiffness raised in the run left the limit where it was, and the run went on far above the new one with return code 0.
Now the host is in every Parameter of its particles, ahead of the materials. A particle whose stiffness changed takes its
elastic tangent with the new numbers until the next step is complete. LadrunoHS is compared by the numbers of its law,
because its elastic tangent does not show all of them; every other material by its elastic tangent.

"The right limit" below is the pencil after one step (LadrunoHS: two) of 1e-9 s with the new stiffness and the limit
switched off.

* every material, stiffness up: the old step is refused, nothing changes, the reason is named (route S and route F);
  stiffness down: the limit goes up at once;
* the limit over the right one: 1 for an elastic point, less for a yielding one, never more. The rows of J2 and
  LadrunoHS would read 1.00 if an update were never forgotten; the same in assembled and matrix-free mode A;
* LadrunoHS, each number of its law alone, in shallow soil and above p_ref;
* what must not move the limit: a strength of J2, Msf of LadrunoHS, the value that is there already (also right before
  and right after a stage change);
* several materials, bodies and Parameters, a name that nobody answers; save and restore on both sides of an update;
* LadrunoSANISAND: IntScheme 1 (the default), 2 and 129, in MPM and in a finite element;
* a pencil that ends below zero is computed again from the elastic tangents (LadrunoHS with small strain, lowered).

The file takes about a minute.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

pytestmark = pytest.mark.zone_a

K0, G0 = 5555.6, 4166.7                       # E 1e4, nu 0.2
HS = (35.0e3, 35.0e3, 105.0e3, 0.5, 10.0)     # E50, Eoed, Eur, m, c
SAN = (264.32, 0.3129, 0.6944, 1.3309, 0.71, 0.027, 0.83, 0.45, 101.0, 0.005, 1.3, 0.968, 3.5, 0.05, 5.75, 12.5, 1100.0, 2.0)
SCHEMES = {"scheme 1": (1, 0), "scheme 2": (2, 2), "scheme 129": (129, 0)}      # IntScheme, TanType
KINDS = ["elastic", "DP elastic", "DP plastic", "DP pressure", "J2 elastic", "J2 plastic", "HS stage 0", "HS stage 0 phi 20",
         "HS stage 1", "HS small stage 1"] + ["SANISAND %s stage %d" % (s, i) for s in SCHEMES for i in (0, 1)]
kinds = pytest.mark.parametrize("kind", KINDS)
SAN1 = [k for k in KINDS if k.startswith("SANI") and k.endswith("1")]


@pytest.fixture(scope="module")
def ops():
    from _testbed import ops as o
    if not hasattr(o, "mpm"):
        pytest.skip("this opensees build has no `mpm` command")
    yield o
    o.wipe()


# --------------------------------------------------------------------------- #
#  The decks                                                                    #
# --------------------------------------------------------------------------- #
def material(ops, kind, f=1.0, tag=1):
    """-> its stiffness parameters with their values, and the stage of `mpm stage` (None: no walk). Stiffnesses times f."""
    M = ops.nDMaterial
    if kind == "elastic":
        M("ElasticIsotropic", tag, 1e4 * f, .2, 2.)
        return {"E": 1e4}, None
    if kind.startswith("DP"):
        sy, patm = (0.5 if "plastic" in kind else 1e3), (5. if "pressure" in kind else 101.)
        M("DruckerPrager", tag, K0 * f, G0 * f, sy, .3, .1, 0., 0., 0., 0., 0., 1., 2., patm)
        return {"bulkModulus": K0, "shearModulus": G0}, (1 if "pressure" in kind else 2)
    if kind.startswith("J2"):
        M("LadrunoJ2", tag, K0 * f, G0 * f, "-iso", "voce", 0.5 if "plastic" in kind else 1e3, 0., 0., 0.)
        return {"K": K0, "G": G0}, None
    if kind.startswith("HS"):
        phi = 20. if "phi 20" in kind else 38.
        small = ["-smallStrain", 3e5 * f, 1e-4] if "small" in kind else []
        M("LadrunoHS", tag, *[v * f for v in HS[:3]], *HS[3:], phi, 8. if phi > 30 else 0., "-nu", .2, "-pref", 100., "-Rf", .9,
          "-OCR", 1.5, "-stage", 0, *small)
        return ({"Eur": HS[2], "E50": HS[0], "Eoed": HS[1], **({"G0": 3e5} if small else {})}, 1 if "stage 1" in kind else None)
    M("LadrunoSANISAND", tag, SAN[0] * f, *SAN[1:], *SCHEMES[re.search(r"scheme \d+", kind)[0]], 1, 1e-7, 1e-7,
      "-Presidual", 0.0, "-Pmin", 1.01e-2)
    return {"refShearModulus": SAN[0]}, (1 if "stage 1" in kind else None)


def column(ops, kind, f=1.0, two=True, q=0.0, ny=8, g=9.81, make=material):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    names, stage = make(ops, kind, f)
    basis = "bspline2" if kind.startswith("SANI") else "gimp"
    ops.mpm("grid", 1, "-origin", 0., 0., "-h", .25, "-cells", 4, ny, "-basis", basis)
    ops.mpm("mode", "explicit")
    ops.mpm("body", 1, "box", 0., 0., 1., .25 * ny, "-ppc", 2, "-mat", 1, "-rho", 2.)
    if two:
        saturated(ops, 1, basis)
        ops.mpm("pfix", "ymax", 0.)
    if q:
        ops.mpm("traction", "q", "ymax", 0., .25 * ny, 1., .25 * ny, 0., -q)
    walls(ops)
    ops.mpm("gravity", 0., -g)
    return names, stage


def saturated(ops, body, basis="gimp", perm=1e-3):
    ops.mpm("twoPhase", body, "-Kf", 2.2e6, "-poro", .4, "-rhoF", 1., "-perm", perm, perm,
            *(["-fluidBody", 0., 0.] if basis != "gimp" else []))


def walls(ops):
    for face, held in (("xmin", "x"), ("xmax", "x"), ("ymin", "xy")):
        ops.mpm("fix", face, held)


def hc(ops):
    return ops.mpm("criticalTimeStep")


def pencil(ops):
    return ops.mpm("criticalTimeStep", "drainedPencil")


def step(ops, n, dt):
    try:
        return ops.mpm("analyze", n, dt) == 0
    except Exception:
        return False


def state(ops):
    return tuple(tuple(ops.mpm("particleData", k)) for k in ("x", "v", "sig")) + (ops.getTime(),)


def vmax(ops):
    return max(map(abs, ops.mpm("particleData", "v")))


def run(ops, kind, f=1.0, n=60, **k):
    names, stage = column(ops, kind, f, **k)
    if stage is not None:
        assert kind.startswith("DP") or step(ops, n, .2 * hc(ops))
        ops.mpm("stage", 1, stage)
    for _ in range(n):
        assert step(ops, 1, .2 * hc(ops))
    return names


def update(ops, kind, names, f, base=100):
    """All stiffnesses times f. LadrunoHS refuses Eur < 2 E50, so E50 is the first one on the way down."""
    for i, (name, v) in sorted(enumerate(names.items()), reverse=f < 1):
        if base + i not in (ops.getParamTags() or []):
            ops.parameter(base + i, "loadPattern", 1, name, *([1] if kind.startswith(("SANI", "HS")) else []))
        ops.updateParameter(base + i, v * f)


def right(ops, ask=pencil, n=1):
    ops.mpm("debug", "routeSLimit", "off")
    assert step(ops, n, 1e-9)
    r = ask(ops)
    ops.mpm("debug", "routeSLimit", "on")
    return r


LIMIT = re.compile(r"exceeds s \* dt_\w+ = \S+ \* (\S+) =")


def refused(ops, capfd, dt):
    """The step is refused and changes nothing. -> the limit that the message names, (updated, all) particles or None"""
    s = state(ops)
    capfd.readouterr()
    assert not step(ops, 1, dt)
    err = capfd.readouterr().err
    assert state(ops) == s, "a refused step changed the state"
    m = LIMIT.search(err)
    assert m, err[-600:]
    n = re.search(r"a Parameter changed the stiffness of (\d+) of (\d+) particles", err)
    return float(m[1]), (n and (int(n[1]), int(n[2])))


def factor(kind, up=True):                    # 16 is minutes on a build without the repair, for a SANISAND that yields
    f = 4. if kind in SAN1 else 16.
    return f if up else 1 / f


# --------------------------------------------------------------------------- #
#  The deck of the issue                                                        #
# --------------------------------------------------------------------------- #
def test_the_deck_of_the_issue(ops, capfd):
    """E to 9 E in the run: the step is refused as it is for a body born with 9 E, and at the same limit. It ran for 90
    steps, up to a velocity of 84."""
    limits = []
    for born, then in ((1e4, None), (9e4, None), (1e4, 9e4)):
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 2)
        ops.nDMaterial("ElasticIsotropic", 1, born, .2, 2.)
        ops.mpm("grid", 1, "-origin", 0., 0., "-h", 1., "-cells", 2, 2, "-basis", "gimp")
        ops.mpm("mode", "explicit")
        ops.mpm("body", 1, "box", 0., 0., 2., 2., "-ppc", 2, "-mat", 1, "-rho", 2.)
        ops.mpm("twoPhase", 1, "-Kf", 4444., "-poro", .4, "-rhoF", 1., "-perm", .01, .01)
        ops.mpm("fix", "ymin", "y")
        ops.mpm("pfix", "ymax", 0.)
        ops.mpm("gravity", 0., -10.)
        assert step(ops, 2, 5e-4)
        if then:
            ops.parameter(1, "loadPattern", 1, "E")
            ops.updateParameter(1, then)
        if born == 1e4 and not then:
            assert all(step(ops, 1, 4e-3) for _ in range(90)) and vmax(ops) < .05
        else:
            limits.append(refused(ops, capfd, 4e-3))
    assert limits[0][1] is None and limits[1][1] == (16, 16)
    assert limits[1][0] == pytest.approx(limits[0][0], rel=1e-3) and .5 * limits[0][0] == pytest.approx(2.218e-3, rel=1e-3)


# --------------------------------------------------------------------------- #
#  Every material                                                               #
# --------------------------------------------------------------------------- #
@kinds
def test_a_stiffer_material_refuses_the_old_step(ops, capfd, kind):
    names = run(ops, kind)
    old = pencil(ops)
    update(ops, kind, names, factor(kind))
    lim, n = refused(ops, capfd, .45 * old)
    N = len(ops.mpm("particleData", "x")) // 2
    assert n == (N, N), "the message does not say that a Parameter did it"
    assert lim == pytest.approx(pencil(ops), rel=1e-4) and lim < .56 * old
    v = vmax(ops)
    for _ in range(150):
        assert step(ops, 1, .49 * lim)
    assert vmax(ops) < 3 * max(v, .02), "the run grows below the new limit"


@kinds
def test_route_F_knows_it_at_once(ops, capfd, kind):
    """h/c is computed in every step, from getInitialTangent(). Only LadrunoSANISAND kept its old one for a step."""
    names = run(ops, kind, two=False)
    old = hc(ops)
    update(ops, kind, names, factor(kind))
    lim, n = refused(ops, capfd, .45 * old)
    assert n and n[0] == n[1]
    assert step(ops, 1, 1e-9)
    assert lim == pytest.approx(hc(ops), rel=.02) and lim < .56 * old


@kinds
def test_a_softer_material_gets_the_longer_step(ops, kind):
    names = run(ops, kind)
    old = pencil(ops)
    update(ops, kind, names, 1 / 16.)
    new = pencil(ops)
    assert new > 1.2 * old
    for _ in range(60):
        assert step(ops, 1, .45 * new)


# the limit over the right one. Not in the table: 1. The bounds are about 10 % around what was measured
RATIO = {("DP plastic", 16): (.95, .99), ("J2 plastic", 16): (.85, .95), ("HS stage 1", 1 / 16): (.45, .8),
         ("HS small stage 1", 16): (.65, .8), ("HS small stage 1", 1 / 16): (.35, .65)}


@pytest.mark.parametrize("f", [16, 1 / 16], ids=["up", "down"])
@kinds
def test_the_limit_after_an_update_over_the_right_one(ops, kind, f):
    """Never more than 1, or the step is too long. Less than 1 where the point yields, and for one step only: with a
    note that is never forgotten the rows of J2 and HS in the table would give 1.00: both limits were the elastic one."""
    names = run(ops, kind)
    update(ops, kind, names, f)
    first = pencil(ops)
    lo, hi = RATIO.get((kind, f), (.997, 1.0005))
    assert lo < first / right(ops) < hi
    names = run(ops, kind)
    update(ops, kind, names, f)
    assert step(ops, 1, .2 * pencil(ops))
    second = pencil(ops)
    assert step(ops, 1, .49 * second), "the second step does not run at the limit of the second step"


def test_a_yielding_soil_needs_a_smaller_first_step(ops, capfd):
    """What the guide says: LadrunoHS with small strain can refuse the step after an update, also after a lower
    stiffness. A smaller first step, and the run goes on with the old one."""
    names = run(ops, "HS small stage 1")
    update(ops, "HS small stage 1", names, 1 / 4.)
    first = pencil(ops)
    refused(ops, capfd, .49 * first / .8)
    assert step(ops, 1, .4 * first)
    assert pencil(ops) > first / .8
    for _ in range(50):
        assert step(ops, 1, .49 * first / .8)


# --------------------------------------------------------------------------- #
#  LadrunoHS: one number of its law alone                                       #
# --------------------------------------------------------------------------- #
def soil(ops, m=.8, small=False, q=0., more=()):
    """c = 1 kPa, under its own weight (20 kPa at the base, p_ref = 100) or with a load q that comes in 0.1 s."""
    def hs(ops, *_):
        ops.nDMaterial("LadrunoHS", 1, *HS[:3], m, 1., 38., 8., "-nu", .2, "-pref", 100., "-Rf", .9, "-OCR", 1.0, "-stage", 0,
                       *(["-smallStrain", 3e5, 1e-4] if small else []), *more)
        return {}, 1
    column(ops, "HS", q=q, make=hs)
    ops.timeSeries("Path", 5, "-time", 0., .1, 1e3, "-values", 0., 1., 1., "-useLast")
    ops.mpm("timeSeries", 5)
    assert step(ops, 5, 1e-4)
    ops.mpm("stage", 1, 1)
    for _ in range(60):
        assert step(ops, 1, .35 * pencil(ops)) or step(ops, 1, .1 * pencil(ops))


def alone(ops, name, value):
    ops.parameter(7, "loadPattern", 1, name, 1)
    ops.updateParameter(7, value)


LOADED = dict(small=True, q=200.)
ALONE = {"c": (50., {}), "m": (.5, dict(m=.9)), "phi": (20., dict(more=("-K0nc", .5))), "E50": (35e2, dict(q=200.)),
         "Eoed": (105e3, {}), "Rf": (.98, {}), "K0nc": (.7, {}), "pMinRatio": (.1, {}),
         "nu": (.4, dict(small=True)), "G0": (6e5, dict(small=True)),
         "Eur": (315e3, LOADED), "gamma07": (1e-2, LOADED), "resetSmallStrain": (1., LOADED)}


@pytest.mark.parametrize("name", list(ALONE))
def test_one_number_of_HS_alone(ops, capfd, name):
    """The elastic tangent shows only nu, G0 and (without small strain) Eur in shallow soil. With c from 1 to 50 kPa the run
    went on at 3.9 times the right limit, up to a velocity of 22. E50 to a tenth: the stress relaxes in the next step, and
    the soil gets stiffer by it; the limit takes the stiffness at p_ref then. (K0nc follows phi if it is not given.)"""
    value, deck = ALONE[name]
    soil(ops, **deck)
    old = refused(ops, capfd, 1.)[0]
    alone(ops, name, value)
    lim, n = refused(ops, capfd, 1.)
    r = right(ops, n=2)
    assert old > 1.05 * r, "this row shows nothing"
    assert .2 * r < lim < 1.01 * r
    assert n == (128, 128)
    if name not in ("c", "m", "Eur"):
        return
    soil(ops, **deck)
    alone(ops, name, value)
    v = vmax(ops)
    for _ in range(99):
        assert step(ops, 1, .49 * lim)
    assert vmax(ops) < 1.3 * v


@pytest.mark.parametrize("name", ["psi", "sigmat", "OCR", "pop"])
def test_what_is_no_stiffness_of_HS(ops, capfd, name):
    soil(ops)
    old = refused(ops, capfd, 1.)
    alone(ops, name, {"psi": 20., "sigmat": .5, "OCR": 4., "pop": 50.}[name])
    assert refused(ops, capfd, 1.) == old


@pytest.mark.parametrize("small", [False, True], ids=["", "small"])
def test_a_strength_reduction_costs_no_new_limit(ops, capfd, small):
    """Msf changes c and phi, but during a reduction the numbers compared are those of Msf 1."""
    soil(ops, small=small)
    old, asked = refused(ops, capfd, 1.), pencil(ops)
    for i in range(1, 6):
        alone(ops, "Msf", 1. + .01 * i) if i == 1 else ops.updateParameter(7, 1. + .01 * i)
        assert pencil(ops) == asked
        assert refused(ops, capfd, 1.) == old
        assert step(ops, 1, .2 * old[0])
        asked = pencil(ops)
    assert old[0] < 1.05 * right(ops, n=2)


@pytest.mark.parametrize("way", ["reset", "restored in place", "restored anew", "new process"])
def test_c_alone_then_a_reset_or_a_restore(ops, capfd, tmp_path, way):
    """No step between. The note is gone, and the limit comes from the initial tangent, which is the one at p_ref: 0.62 and
    0.68 of the right limit here, less with a small c."""
    soil(ops)
    if way == "restored in place":                # an FE node keeps the host; the first restore makes the model anew also then
        ops.node(9001, 50., 50.)
        ops.fix(9001, 1, 1)
        ops.database("File", str(tmp_path / "db"))
        ops.save(1)
        ops.restore(1)
    alone(ops, "c", 50.)
    if way == "reset":
        ops.mpm("reset")
    else:
        ops.database("File", str(tmp_path / "db"))
        ops.save(2)
        if way == "new process":
            ops.wipe()
            from _testbed.subprocess_run import run_python_script
            rc, text = run_python_script(
                "import sys; sys.path.insert(0, %r)\nfrom _testbed import ops\nimport %s as t\nops.model('basic', '-ndm', 2, '-ndf', 2)\n"
                "ops.database('File', %r)\nops.restore(2)\nassert not t.step(ops, 1, 1.)\n"
                "print('right', t.right(ops, n=2))" % (str(Path(__file__).parent), Path(__file__).stem, str(tmp_path / "db")))
            assert rc == 0, text[-2000:]
            assert .5 < float(LIMIT.search(text)[1]) / float(re.search(r"right (\S+)", text)[1]) < 1.01
            return
        ops.restore(2)
        assert (7 in (ops.getParamTags() or [])) == (way == "restored in place")
    lim, n = refused(ops, capfd, 1.)
    assert n is None and .5 < lim / right(ops, n=2) < 1.01
    assert step(ops, 20, .4 * lim)


# --------------------------------------------------------------------------- #
#  Mode A: no limit, but the same question to `mpm criticalTimeStep`             #
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("kind,f", [("J2 plastic", 16.), ("HS stage 1", 1 / 16.)], ids=["J2-up", "HS-down"])
@pytest.mark.parametrize("mf", [False, True], ids=["assembled", "matrixFree"])
def test_mode_A_forgets_the_update_after_a_step(ops, mf, kind, f):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    names, stage = material(ops, kind)
    ops.mpm("grid", 1, "-origin", 0., 0., "-h", .25, "-cells", 4, 5, "-basis", "bspline2")
    ops.mpm("body", 1, "box", 0., 0., 1., 1., "-ppc", 2, "-mat", 1, "-rho", 2.)
    walls(ops)
    ops.mpm("gravity", 1., -9.81)
    if mf:
        ops.mpm("mode", "implicit", "-matrixFree")
        ops.mpm("solver", "matrixFree", "-tol", 1e-10, "-newmark", .6, .3025)
    else:
        ops.mpm("mode", "implicit")
        ops.system("UmfPack")
        ops.numberer("RCM")
        ops.constraints("Transformation")
        ops.test("NormUnbalance", 1e-8, 40)
        ops.algorithm("Newton")
        ops.integrator("Newmark", .6, .3025)
        ops.analysis("Transient", "-noWarnings")
    assert step(ops, 10, 5e-3)
    if stage is not None:
        ops.mpm("stage", 1, stage)
    assert step(ops, 20, 5e-3)
    old = pencil(ops)
    update(ops, kind, names, f)
    first = pencil(ops)
    assert .5 < first * f ** .5 / old < 1.05
    assert step(ops, 1, 1e-9)
    assert .3 < first / pencil(ops) < .95


# --------------------------------------------------------------------------- #
#  What must not move the limit, and what must not change the answer            #
# --------------------------------------------------------------------------- #
def test_two_updates_in_one_step_and_back(ops):
    names = run(ops, "J2 plastic")
    d = [pencil(ops)]
    for fs in ((16.,), (1.,), (4., 16.)):
        for f in fs:
            update(ops, "J2", names, f)
        d.append(pencil(ops))
    assert d[2] == d[0] and d[3] == d[1] < d[0] / 2.5


def test_a_strength_of_J2_does_not_move_it(ops):
    run(ops, "J2 plastic")
    old = pencil(ops)
    ops.parameter(7, "loadPattern", 1, "sigmaY")
    ops.updateParameter(7, .45)
    assert pencil(ops) == old


@pytest.mark.parametrize("kind", ["DP plastic", "HS stage 0", "HS stage 1", "HS small stage 1"] + SAN1)
def test_an_update_and_then_a_stage(ops, capfd, kind):
    """No step between. With the value that is there already the limit is the one of `mpm stage` alone, and the message does
    not blame the Parameter; LadrunoHS reads other numbers in stage 1. With a new value it does, and the limit holds."""
    lim = {}
    for f in (None, 1., 4.):
        names, stage = column(ops, kind)
        assert step(ops, 30, .2 * hc(ops))
        if f:
            update(ops, kind, names, f)
        ops.mpm("stage", 1, 1 if stage is None else stage)
        lim[f] = refused(ops, capfd, 1.)
    assert lim[1.] == lim[None] and lim[None][1] is None
    assert lim[4.][1] == (128, 128) and lim[4.][0] < 1.01 * right(ops)


@pytest.mark.parametrize("two", [True, False], ids=["routeS", "routeF"])
@pytest.mark.parametrize("before", [0, 1, 60])
@pytest.mark.parametrize("kind", SAN1)
def test_the_same_value_again_changes_nothing(ops, kind, before, two):
    """Right after `mpm stage 1 1` the elastic tangent is still the one of stage 0. An update to the value that is there
    must not renew it: the limit went up ten times in an earlier form of the repair, and the run stopped."""
    after = []
    for again in (False, True):
        names, stage = column(ops, kind, two=two)
        assert before == 0 or step(ops, before, .2 * hc(ops))
        ops.mpm("stage", 1, stage)
        limits = hc(ops), pencil(ops)
        if again:
            update(ops, kind, names, 1.)
            assert (hc(ops), pencil(ops)) == limits
        for _ in range(10):                   # scheme 129 gives up in step 15, with and without the update: no stress yet
            assert step(ops, 1, .4 * limits[1] if two else .3 * hc(ops))
        after.append(state(ops))
    assert after[0] == after[1]


@pytest.mark.parametrize("kind", ["elastic", "J2 plastic", "HS stage 1"] + SAN1)
def test_only_the_refusal_is_new_not_the_answer(ops, kind):
    end = []
    for limit in ("on", "off"):
        names = run(ops, kind)
        update(ops, kind, names, 4.)
        d = .4 * pencil(ops)
        ops.mpm("debug", "routeSLimit", limit)
        assert all(step(ops, 1, d) for _ in range(40))
        end.append(state(ops))
    assert end[0] == end[1]


def test_an_update_before_the_first_step_is_a_body_born_with_it(ops):
    column(ops, "elastic")
    update(ops, "elastic", {"E": 1e4}, 9.)
    assert step(ops, 30, 3e-4)
    a = state(ops)
    column(ops, "elastic", 9.)
    assert step(ops, 30, 3e-4) and state(ops) == a


def test_permeability_and_fluid_stiffness_cannot_change_in_a_run(ops):
    run(ops, "elastic")
    old = pencil(ops)
    for name in ("perm", "Kf", "permeability"):
        try:
            ops.parameter(20, "loadPattern", 1, name)
            ops.updateParameter(20, 1e-5)
        except Exception:
            pass
        ops.remove("parameter", 20)
    with pytest.raises(Exception):
        saturated(ops, 1, perm=1e-5)
    assert pencil(ops) == old and step(ops, 1, .49 * old)


# --------------------------------------------------------------------------- #
#  Several bodies, materials and Parameters                                     #
# --------------------------------------------------------------------------- #
def layers(ops):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    for tag in (1, 2):
        ops.nDMaterial("ElasticIsotropic", tag, 1e4, .2, 2.)
    ops.nDMaterial("LadrunoJ2", 3, K0, G0, "-iso", "voce", 1e3, 0., 0., 0.)
    ops.mpm("grid", 1, "-origin", 0., 0., "-h", .25, "-cells", 4, 9, "-basis", "gimp")
    ops.mpm("mode", "explicit")
    for b in (1, 2, 3):
        ops.mpm("body", b, "box", 0., .75 * (b - 1), 1., .75 * b, "-ppc", 2, "-mat", b, "-rho", 2.)
        saturated(ops, b)
    ops.mpm("pfix", "ymax", 0.)
    walls(ops)
    ops.mpm("gravity", 0., -9.81)
    assert step(ops, 20, 5e-4)


def test_one_parameter_over_two_of_three_bodies(ops, capfd):
    layers(ops)
    old = pencil(ops)
    ops.parameter(1, "loadPattern", 1, "E")
    ops.updateParameter(1, 16e4)
    lim, n = refused(ops, capfd, .45 * old)
    assert n == (96, 144) and lim < .3 * old and step(ops, 1, .49 * lim)


def test_a_parameter_over_two_materials_a_removed_one_and_a_removed_host(ops, capfd):
    layers(ops)
    old = pencil(ops)
    ops.parameter(1, "loadPattern", 1, "E")
    ops.addToParameter(1, "loadPattern", 1, "K")
    ops.addToParameter(1, "loadPattern", 1, "G")
    assert ops.getParamValue(1) == 1e4, "the host answers a value of its own"
    ops.updateParameter(1, 16e4)
    lim, n = refused(ops, capfd, .45 * old)
    assert n == (144, 144) and lim < .2 * old and step(ops, 1, .49 * lim)
    ops.remove("parameter", 1)
    ops.parameter(1, "loadPattern", 1, "E")
    ops.updateParameter(1, 64e4)
    assert refused(ops, capfd, .49 * lim)[1] == (96, 144) and ops.getParamValue(1) == 64e4
    ops.remove("loadPattern", 1)
    ops.updateParameter(1, 1e4)               # no host any more: nothing to reach, and no crash
    ops.wipe()


def test_a_name_that_no_material_answers(ops, capfd):
    """It is reported as before."""
    run(ops, "elastic", n=5)
    old = pencil(ops)
    capfd.readouterr()
    try:
        ops.parameter(5, "loadPattern", 1, "noSuchName")
    except Exception:
        pass
    assert "no particle material answers parameter 'noSuchName'" in capfd.readouterr().err
    if 5 in (ops.getParamTags() or []):
        ops.updateParameter(5, 3.)
    assert pencil(ops) == old
    ops.remove("loadPattern", 1)
    if 5 in (ops.getParamTags() or []):
        ops.updateParameter(5, 4.)
    ops.wipe()


def test_such_a_name_leaves_no_pointer_to_a_removed_host():
    """In a child process, which would crash: the host is removed, its memory is used again, and the Parameter is updated."""
    from _testbed.subprocess_run import run_python_script
    rc, text = run_python_script(
        "import sys; sys.path.insert(0, %r)\nfrom _testbed import ops\nimport %s as t\nt.run(ops, 'J2 plastic', n=5)\n"
        "try: ops.parameter(5, 'loadPattern', 1, 'noSuchName')\nexcept Exception: pass\nassert 5 in ops.getParamTags()\n"
        "ops.remove('loadPattern', 1)\njunk = [bytearray(5000) for _ in range(20000)]\n"
        "for k in range(5): ops.updateParameter(5, 4.)\nops.wipe()\nprint('end of the deck')"
        % (str(Path(__file__).parent), Path(__file__).stem))
    assert rc == 0 and "end of the deck" in text, (rc, text[-2000:])


@pytest.mark.parametrize("first", ["element", "pattern"])
def test_an_element_stays_in_a_parameter_whose_other_name_nobody_answers(ops, first):
    """The Parameter of a finite element is also given to the pattern, with a name that no particle knows. It must still
    reach the element when the pattern is gone."""
    run(ops, "elastic", n=3)
    ops.nDMaterial("ElasticIsotropic", 2, 1e4, .2, 2.)
    for i, (x, y) in enumerate(((50., 0.), (51., 0.), (51., 1.), (50., 1.)), 1):
        ops.node(9000 + i, x, y)
        ops.fix(9000 + i, 1, 1)
    ops.element("quad", 9000, 9001, 9002, 9003, 9004, 1., "PlaneStrain", 2)
    where = {"element": ("element", 9000, "E"), "pattern": ("loadPattern", 1, "noSuchName")}
    for command, w in zip((ops.parameter, ops.addToParameter), sorted(where, key=lambda k: k != first)):
        try:
            command(5, *where[w])
        except Exception:
            assert w == "pattern"
    ops.remove("loadPattern", 1)
    k = ops.eleResponse(9000, "material", "1", "tangent")[0]
    ops.updateParameter(5, 2e4)
    assert ops.eleResponse(9000, "material", "1", "tangent")[0] == pytest.approx(2 * k)


def test_two_bodies_in_contact(ops, capfd):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    names, _ = material(ops, "J2 plastic")
    ops.mpm("grid", 1, "-origin", 0., 0., "-h", .25, "-cells", 4, 6, "-basis", "gimp")
    ops.mpm("mode", "explicit")
    ops.mpm("body", 1, "box", 0., 0., 1., .5, "-ppc", 2, "-mat", 1, "-rho", 2.)
    ops.mpm("body", 2, "box", .25, .5, .75, 1., "-ppc", 2, "-mat", 1, "-rho", 2.)
    ops.mpm("contact", 1, 2, "-mu", .3)
    ops.mpm("fix", "ymin", "xy")
    ops.mpm("gravity", 1., -9.81)
    assert step(ops, 20, 2e-4)
    old = hc(ops)
    update(ops, "J2", names, 16.)
    lim, n = refused(ops, capfd, .45 * old)
    assert n == (48, 48) and lim < .26 * old and step(ops, 5, .45 * lim)


# --------------------------------------------------------------------------- #
#  Reset, save and restore                                                      #
# --------------------------------------------------------------------------- #
def test_a_reset_keeps_the_new_stiffness(ops, capfd):
    names = run(ops, "DP plastic")
    update(ops, "DP", names, 16.)
    d = pencil(ops)
    ops.mpm("reset")
    lim, n = refused(ops, capfd, .49 * 4 * d)
    assert n is None and lim == pytest.approx(d, rel=.1) and step(ops, 1, .49 * lim)


@pytest.mark.parametrize("kind", ["elastic", "DP plastic", "J2 plastic", "HS stage 0 phi 20", "HS stage 1", "HS small stage 1"] + SAN1)
def test_save_and_restore_on_both_sides_of_an_update(ops, capfd, tmp_path, kind):
    """1 is saved before the update, 2 after it. The step d is good for 1 and too long for 2. (The first limit after a
    restore comes from the initial tangent, which LadrunoHS takes at p_ref: 0.6 of the new one here.) These restores make
    the model anew, without its Parameters."""
    names, f = run(ops, kind), factor(kind)
    ops.database("File", str(tmp_path / "db"))
    ops.save(1)
    update(ops, kind, names, f)
    new = pencil(ops)
    ops.save(2)
    ops.restore(1)
    d = .45 * refused(ops, capfd, 1.)[0]
    ops.restore(2)
    lim, n = refused(ops, capfd, d)
    assert n is None
    ops.restore(1)
    assert step(ops, 1, d)
    update(ops, kind, names, f)
    assert refused(ops, capfd, d)[1]
    ops.wipe()
    column(ops, kind)
    ops.database("File", str(tmp_path / "db"))
    ops.restore(2)
    assert refused(ops, capfd, d) == (lim, None) and step(ops, 1, .33 * lim)
    if kind != "HS stage 0 phi 20":           # its first limit after any restore is 1.48 x the right one, as for a new body
        assert (.5 if "HS" in kind else .97) * new < lim < 1.03 * new


@pytest.mark.parametrize("kind", ["elastic", "J2 plastic", "HS stage 1", "SANISAND scheme 1 stage 1"])
def test_a_restore_in_place_forgets_the_update_and_keeps_the_parameter(ops, capfd, tmp_path, kind):
    """With an FE node in the model the live host receives, and the Parameters stay. (The first restore from a database
    makes the model anew also then.)"""
    names, stage = column(ops, kind)
    ops.node(9001, 50., 50.)
    ops.fix(9001, 1, 1)
    assert step(ops, 40, .2 * hc(ops))
    if stage is not None:
        ops.mpm("stage", 1, stage)
        assert all(step(ops, 1, .2 * hc(ops)) for _ in range(40))
    ops.database("File", str(tmp_path / "db"))
    ops.save(1)
    ops.restore(1)
    update(ops, kind, names, 1.)
    ops.save(2)
    a = refused(ops, capfd, 1.)[0]
    update(ops, kind, names, 4.)
    assert refused(ops, capfd, 1.)[1]
    ops.restore(2)
    assert sorted(ops.getParamTags()) == [100 + i for i in range(len(names))], "not a restore in place"
    assert refused(ops, capfd, 1.) == (a, None)
    update(ops, kind, names, 1. + 1e-9)               # the limit of an update: LadrunoHS has another one after a restore
    a = refused(ops, capfd, 1.)[0]
    update(ops, kind, names, 4.)
    b, n = refused(ops, capfd, 1.)
    assert n and b == pytest.approx(a / 2, rel=.02), "the Parameter does not reach the restored materials"
    ops.save(3)
    ops.restore(3)
    c, n = refused(ops, capfd, 1.)
    assert n is None, "the update of the run left behind is still remembered"
    assert step(ops, 1, .45 * c)


@pytest.mark.parametrize("f", [1 / 16, 1 / 4, .98, 16])
@pytest.mark.parametrize("kind", [k for k in KINDS if k.startswith("SANI")])
def test_SANISAND_goes_on_after_a_restore_with_the_limit_it_had(ops, capfd, tmp_path, kind, f):
    """Its record has the tangent of the last step (old numbers) and the elastic one (new numbers). A lowered stiffness
    was lost in an earlier form of the repair, and the step that ran before the save was refused after the restore."""
    names = run(ops, kind)
    update(ops, kind, names, f)
    a = refused(ops, capfd, 1.)[0]
    ops.database("File", str(tmp_path / "db"))
    ops.save(1)
    ops.restore(1)
    b, n = refused(ops, capfd, 1.)
    assert n is None and .95 * a < b < 1.0005 * a
    assert step(ops, 1, .45 * a) and b < 1.01 * right(ops)


@pytest.mark.parametrize("g,least", [(1, .96), (20, .99)])
def test_SANISAND_without_an_update_goes_on_near_the_limit_it_had(ops, capfd, tmp_path, g, least):
    """Under a load that rises quickly the restored tangent (at the stress of the last commit) and the elastic one of the
    record (what the last step used) are not the same. The second one is the nearer: 0.972 and 1.000 of the running limit,
    where the first one gives 0.931 and 0.961."""
    _, stage = column(ops, "SANISAND scheme 2 stage 1", ny=10, g=g * 9.81)
    ops.timeSeries("Path", 5, "-time", 0., .02, 1e3, "-values", 0., 1., 1., "-useLast")
    ops.mpm("timeSeries", 5)
    assert step(ops, 5, .2 * hc(ops))
    ops.mpm("stage", 1, stage)
    assert step(ops, 20, 3e-4)
    a = pencil(ops)
    ops.database("File", str(tmp_path / "db"))
    ops.save(1)
    ops.restore(1)
    assert least * a < refused(ops, capfd, 1.)[0] < 1.0005 * a


# --------------------------------------------------------------------------- #
#  LadrunoSANISAND: which numbers its first step uses                           #
# --------------------------------------------------------------------------- #
CHANGES = {"G0 x 4": dict(refShearModulus=4 * SAN[0]), "nu": dict(poissonRatio=.45), "void ratio": dict(voidRatio=.5),
           "all": dict(voidRatio=.5, poissonRatio=.45, refShearModulus=SAN[0] / 9)}


@pytest.mark.parametrize("change", CHANGES)
@pytest.mark.parametrize("two", [True, False], ids=["routeS", "routeF"])
@pytest.mark.parametrize("kind", SAN1)
def test_SANISAND_the_second_step_has_the_new_limit_too(ops, kind, two, change):
    """IntScheme 1 starts from the moduli that the last commit left. With those old ones the first step after an update
    answered an old tangent, and route S kept the limit of it for up to 100 steps: 3 times too long after G0 x 9."""
    run(ops, kind, two=two)
    ask = pencil if two else hc
    for i, (name, v) in enumerate(CHANGES[change].items()):
        ops.parameter(20 + i, "loadPattern", 1, name, 1)
        ops.updateParameter(20 + i, v)
    first = ask(ops)
    assert step(ops, 1, .3 * first)
    second = ask(ops)
    r = right(ops, ask)
    assert first == pytest.approx(r, rel=.05) and second == pytest.approx(r, rel=.05)


@pytest.mark.parametrize("scheme", SCHEMES)
def test_SANISAND_in_a_finite_element_takes_the_new_stiffness_in_the_first_step(ops, scheme):
    """One quad in a K0 state, then a small relief of the top load, with G0 as it was and with 4 G0. The heave is a
    quarter. With IntScheme 1 the first step had the old stiffness until #1615."""
    heave = []
    for f in (1., 4.):
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 2)
        for i, (x, y) in enumerate(((0., 0.), (1., 0.), (1., 1.), (0., 1.)), 1):
            ops.node(i, x, y)
            ops.fix(i, 1, int(i < 3))
        ops.equalDOF(3, 4, 2)
        material(ops, "SANISAND %s stage 1" % scheme)
        ops.element("quad", 1, 1, 2, 3, 4, 1., "PlaneStrain", 1)
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(3, 0., -100.)
        ops.constraints("Transformation")
        ops.numberer("RCM")
        ops.system("FullGeneral")
        ops.test("NormUnbalance", 1e-7, 100)
        ops.algorithm("KrylovNewton")
        ops.integrator("LoadControl", .02)
        ops.analysis("Static", "-noWarnings")
        ops.updateMaterialStage("-material", 1, "-stage", 0)
        assert ops.analyze(50) == 0
        ops.updateMaterialStage("-material", 1, "-stage", 1)
        assert ops.analyze(5) == 0
        if f != 1.:
            ops.parameter(1, "element", 1, "refShearModulus", 1)
            ops.updateParameter(1, f * SAN[0])
        u = ops.nodeDisp(3, 2)
        ops.integrator("LoadControl", -1e-3)
        assert ops.analyze(1) == 0
        heave.append(ops.nodeDisp(3, 2) - u)
    assert heave[0] > 0 and heave[1] / heave[0] == pytest.approx(.25, rel=.02)


# --------------------------------------------------------------------------- #
#  A pencil that ends below zero                                                #
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("f", [1 / 9, 1 / 16], ids=["ninth", "sixteenth"])
def test_softening_does_not_give_a_limit_of_infinity(ops, capfd, f):
    """LadrunoHS with small strain under a strip load, stiffness lowered. After the first step some particle tangents have
    large negative directions, the power iteration ends below zero, and that was read as "no limit": 15 steps of 0.014
    were taken, up to a velocity of 16."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    names = {"Eur": 105e3, "E50": 35e3, "Eoed": 35e3, "G0": 3e5}
    ops.nDMaterial("LadrunoHS", 1, 35e3, 35e3, 105e3, .5, 10., 38., 0., "-nu", .2, "-pref", 100., "-Rf", .9, "-OCR", 1.2, "-stage", 0,
                   "-smallStrain", 3e5, 1e-4)
    ops.nDMaterial("ElasticIsotropic", 9, 2e4, .3, 2.)
    ops.mpm("grid", 1, "-origin", 0., 0., "-h", 1., "-cells", 6, 6, "-basis", "gimp")
    ops.mpm("mode", "explicit")
    ops.mpm("body", 2, "box", 0., 0., 6., 1., "-ppc", 2, "-mat", 9, "-rho", 2.)
    ops.mpm("body", 1, "box", 0., 1., 6., 6., "-ppc", 2, "-mat", 1, "-rho", 2.)
    for b in (1, 2):
        saturated(ops, b, perm=1e-2)
    ops.mpm("pfix", "ymax", 0.)
    ops.mpm("traction", "s", "ymax", 0., 6., 3., 6., 0., -80.)
    walls(ops)
    ops.mpm("gravity", 0., -9.81)
    ops.timeSeries("Path", 5, "-time", 0., .5, 1e3, "-values", 0., 1., 1., "-useLast")
    ops.mpm("timeSeries", 5)
    for until in (.25, .5):
        while ops.getTime() < until:
            assert step(ops, 5, min(.35 * pencil(ops), .02)) or step(ops, 1, .15 * pencil(ops))
        if until == .25:
            ops.mpm("stage", 1, 1)
    update(ops, "HS", names, f)
    d = .3 * pencil(ops)
    assert all(step(ops, 1, d) for _ in range(10))
    v = vmax(ops)
    for dt in (.014, .028):
        assert refused(ops, capfd, dt)[0] < .01
    assert vmax(ops) == v < .3
