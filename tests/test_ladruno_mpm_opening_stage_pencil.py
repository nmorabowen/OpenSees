"""WP-320, Amendment 3 (Ladruno_implementation/320_mpm_opening_memory.md): the two rules that came out of
the independent review of `mpm opening closed`.

1. (O15) A DruckerPrager tag stays in stage 2 while one of its particles has a committed gap. `mpm stage
   <tag> 0|1` is refused and changes nothing. A stage that a parameter set is refused by the next `mpm
   analyze`, which names the material, the number of open particles and the way out. With `off`, or with
   no open particle, nothing changes.
2. (O16) The drained and undrained pencil use the initial tangent of a particle whose last update was an
   entry, open or closing step. (Since #1615 every particle has its elastic stiffness there.)

Written from these sentences and not from the C++. The file is apart from the gates because the
mutation gate scores test_ladruno_mpm_opening_gates.py against measured floors.
"""
from __future__ import annotations

import os
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ladruno_mpm_opening_harness as H  # noqa: E402
import mpm_opening_reference as R  # noqa: E402

pytestmark = pytest.mark.zone_a
P0 = 19.0
SOFT = (H.BK, H.BG, H.BSY, H.BRHO, 0.0)                         # the bounce's soil: K 1e4, G 4600, sigma_y 0.2
DILATIVE = SOFT[:4] + (0.5 * H.BRHO,)
DECKS = [("point", "F"), ("point", "A"), ("block", "F"), ("block", "A"), ("block", "MF")]
IDS = ["-".join(d) for d in DECKS]


@pytest.fixture(scope="module")
def ops():
    from _testbed import ops as o
    if not hasattr(o, "mpm"):
        pytest.skip("this opensees build has no `mpm` command")
    if not H.has_opening(o):
        if H.source_has_opening():
            pytest.fail("this source tree implements `mpm opening` (WP-320) but the opensees module at "
                        f"{getattr(o, '__file__', '?')} does not know it: rebuild it")
        pytest.skip("`mpm opening` (WP-320) is not implemented yet")
    yield o
    o.wipe()


class Drive:
    """The homogeneous block of the one-point cases, taken from one total strain to the next."""

    def __init__(self, ops, mode, law, mat=SOFT, nd=2, build=True):
        self.ops, self.nd, self.dt, self.e = ops, nd, 1.0 if mode == "A" else 1.0e-4, np.zeros(6)
        if build:
            H.block(ops, mat, nd, mode, law)

    def to(self, *strains):
        for e in strains:
            e = R.vol(e, self.nd == 2) if np.isscalar(e) else e
            dF = H.dF_of(e - self.e, self.nd)
            self.e = e
            self.ops.mpm("gridvel", "all", "setAffine",
                         *[float(x) for x in ((dF - np.eye(self.nd)) / self.dt).ravel()])
            self.ops.mpm("analyze", 1, self.dt)

    def p(self):
        s = H.arr(self.ops, "particleData", "sigHat").reshape(-1, 3)
        return -(s[:, 0] + s[:, 1] + H.arr(self.ops, "particleData", "sigZZ")) / 3.0


def opened(ops, deck, mode, law="closed"):
    """A deck with open particles. Returns dt and the rest of the run: the point goes back to 19 kPa, the
    thrown block flies on from 0.125 s to 0.3 s."""
    if deck == "point":
        d = Drive(ops, mode, law)
        d.to(0.02)
        return d.dt, lambda: d.to(0.012, 0.005, 0.0, -P0 / SOFT[0])
    dt = H.bounce_build(ops, mode, law)
    n = int(round(0.125 / dt))
    ops.mpm("analyze", n, dt)
    return dt, lambda: ops.mpm("analyze", int(round(0.3 / dt)) - n, dt)


def nopen(ops):
    return int((H.arr(ops, "particleData", "opening") > 0.0).sum())


def everything(ops, tangent=True):
    """The state, bit for bit: fields, gaps, kinds, tangents, both critical steps and the time."""
    o = {f: H.arr(ops, "particleData", f).tobytes()
         for f in ("x", "v", "V", "F", "sig", "sigHat", "sigZZ", "epsHat", "opening")}
    if tangent:
        o["response"] = H.arr(ops, "particleResponse", "opening").tobytes()
        o["tangent"] = H.arr(ops, "particleResponse", "ladrunoTangent").tobytes()
        o["pencil"] = H.arr(ops, "criticalTimeStep", "drainedPencil").tobytes()
    o["step"], o["time"] = H.arr(ops, "criticalTimeStep").tobytes(), ops.getTime()
    return o


def changed(a, b):
    return [k for k in a if a[k] != b[k]]


def refusal(ops, capfd, *args):
    capfd.readouterr()
    with pytest.raises(Exception):
        ops.mpm(*args)
    return capfd.readouterr().err


def names(err, tag, n):
    """The message names the material, the number of open particles and `mpm reset`."""
    return f"DruckerPrager {tag}" in err and re.search(rf"\b{n} open particles\b", err) and "mpm reset" in err


def set_by(ops, route, stage):
    """The routes that do not go through `mpm stage`: the parameter of the pattern, and in mode A the
    parameter of the particle elements. (`updateMaterialStage` has no effect on a DruckerPrager.)"""
    if route == "elements":
        ops.setParameter("-val", float(stage), "-ele", *ops.getEleTags(), "materialState")
        return
    if 71 not in (ops.getParamTags() or []):
        ops.parameter(71, "loadPattern", H.HOST, "materialState", 1)
    ops.updateParameter(71, stage)


# --------------------------------------------------------------------------- #
#  Rule 1: an open particle stays in stage 2                                    #
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("deck,mode", DECKS, ids=IDS)
def test_stage_command_is_refused_and_changes_nothing(ops, capfd, deck, mode):
    _, finish = opened(ops, deck, mode)
    finish()
    ref = everything(ops)                                       # the run that never asked
    _, finish = opened(ops, deck, mode)
    before, n = everything(ops), nopen(ops)
    assert n >= 16
    for stage in (0, 1):
        err = refusal(ops, capfd, "stage", 1, stage)
        assert names(err, 1, n), err
        assert changed(before, everything(ops)) == []
    assert ops.mpm("stage", 1, 2) is not None                   # stage 2 is where it is: accepted
    finish()
    assert changed(ref, everything(ops)) == []
    if deck == "point":
        assert nopen(ops) == 0
        assert np.allclose(Drive(ops, mode, "closed", build=False).p(), P0, rtol=0.01)


ROUTES = [(d, m, "pattern") for d, m in DECKS] + [("point", "A", "elements"), ("block", "A", "elements")]


@pytest.mark.parametrize("deck,mode,route", ROUTES, ids=["-".join(r) for r in ROUTES])
def test_stage_set_by_a_parameter_is_refused_at_analyze(ops, capfd, deck, mode, route):
    _, finish = opened(ops, deck, mode)
    finish()
    ref = everything(ops)
    dt, finish = opened(ops, deck, mode)
    before, n = everything(ops), nopen(ops)
    for stage in (0, 1):
        set_by(ops, route, stage)
        err = refusal(ops, capfd, "analyze", 1, dt)
        assert names(err, 1, n) and "mpm stage 1 2" in err, err
        # the parameter is set, so the pencil answers for that stage: in stage 1 the stiffness follows the stress (#1615)
        assert [k for k in changed(before, everything(ops)) if (k, stage) != ("pencil", 1)] == []
    ops.mpm("stage", 1, 2)                                      # the way out: the run goes on as if nothing was asked
    finish()
    assert changed(ref, everything(ops)) == []


@pytest.mark.parametrize("mode", ["F", "A", "MF"])
def test_the_refusal_survives_a_restart(ops, capfd, tmp_path, mode):
    """Saved with a gap and stage 0 (by parameter): the restored model refuses too, and `mpm stage 1 2`
    brings back the uninterrupted run."""
    dt, finish = opened(ops, "block", mode)
    n = nopen(ops)
    set_by(ops, "pattern", 0)
    ops.database("File", str(tmp_path / "db"))
    ops.save(1)
    ops.mpm("stage", 1, 2)
    finish()
    ref = everything(ops)
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.database("File", str(tmp_path / "db"))
    ops.restore(1)
    if mode == "A":
        H.analysis(ops, ("Newmark", 0.6, 0.3025), tol=1e-10, it=40)
    err = refusal(ops, capfd, "analyze", 1, dt)
    assert names(err, 1, n), err
    assert names(refusal(ops, capfd, "stage", 1, 1), 1, n)
    ops.mpm("stage", 1, 2)
    finish()
    assert changed(ref, everything(ops)) == []


@pytest.mark.parametrize("mode", ["F", "A"])
def test_reset_is_the_other_way_out(ops, capfd, mode):
    """`mpm reset` closes the gaps and leaves the stage: after it the elastic stage carries tension."""
    d = Drive(ops, mode, "closed")
    d.to(0.02)
    set_by(ops, "pattern", 0)
    assert names(refusal(ops, capfd, "analyze", 1, d.dt), 1, 16)
    ops.mpm("reset")
    assert nopen(ops) == 0
    d.e = np.zeros(6)
    d.to(1.0e-3)
    assert np.allclose(d.p(), -1.0e-3 * SOFT[0], rtol=1e-9) and nopen(ops) == 0


@pytest.mark.parametrize("mode", ["F", "A"])
@pytest.mark.parametrize("route", ["stage", "pattern"])
def test_no_open_particle_no_refusal(ops, mode, route):
    """After every gap has closed a stage change is accepted again and leaves the stress alone. (Stage 1 is
    left to the next test: it makes K and G follow the pressure.)"""
    d, a = Drive(ops, mode, "closed"), -P0 / SOFT[0]
    d.to(0.02, 0.0, a)
    assert nopen(ops) == 0
    for stage in (0, 2):
        if route == "stage":
            ops.mpm("stage", 1, stage)
        else:
            set_by(ops, route, stage)
        d.to(a)
        assert np.allclose(d.p(), P0, rtol=0.01)
        d.to(1.5 * a)
        assert np.allclose(d.p(), 1.5 * P0, rtol=0.01)
    d.to(0.02)                                                  # and the cut-off is back
    assert nopen(ops) == 16 and (d.p() <= 0.0).all()


@pytest.mark.parametrize("mode", ["F", "A"])
def test_stages_of_a_point_that_never_opened_are_those_of_off(ops, mode):
    got = []
    for law in ("off", "closed"):
        d = Drive(ops, mode, law)
        for stage, v in ((0, -5.0e-4), (1, 2.0e-3), (0, -1.0e-3), (2, -1.9e-3), (0, -2.5e-3), (2, -1.2e-3)):
            ops.mpm("stage", 1, stage)
            d.to(v, R.vol(0.9 * v, True) + np.array([0, 0, 0, 1.0e-4, 0, 0]))
        got.append(everything(ops, tangent=False))
    assert changed(*got) == []


@pytest.mark.parametrize("deck,mode", DECKS, ids=IDS)
def test_with_off_every_stage_is_accepted(ops, deck, mode):
    dt, finish = opened(ops, deck, mode, "off")
    for stage in (0, 1, 2):
        ops.mpm("stage", 1, stage)
        ops.mpm("analyze", 1, dt)
    for stage in (0, 1, 2):
        set_by(ops, "pattern", stage)
        ops.mpm("analyze", 1, dt)
    finish()


@pytest.mark.parametrize("mode", ["F", "A"])
def test_only_the_tag_that_is_open_is_held(ops, capfd, mode):
    """Two bodies in one block: tag 1 is open, tag 2 is far too strong to open. Tag 2 may change its stage."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    H.material(ops, 1, SOFT)
    H.material(ops, 2, SOFT[:2] + (1.0e5,) + SOFT[3:])
    ops.mpm("grid", H.HOST, "-origin", -1.0, -1.0, "-h", 0.5, "-cells", 6, 6, "-basis", "gimp")
    ops.mpm("mode", "quasiStatic" if mode == "A" else "explicit")
    ops.mpm("opening", "closed")
    for k in (1, 2):
        ops.mpm("body", k, "box", 0.5 * (k - 1), 0.0, 0.5 * k, 1.0, "-ppc", 2, "-mat", k, "-rho", 2.0)
    ops.mpm("massCutoff", 0.0)
    ops.mpm("gridvel", "all", "box", -1.6, -1.6, 2.6, 2.6, "affine", 0.0, 0.0, 0.0, 0.0, "ref", 0.5, 0.5)
    if mode == "A":
        H.analysis(ops, ("LoadControl", 1.0), it=10)
    ops.mpm("stage", 1, 2)
    ops.mpm("stage", 2, 2)
    d = Drive(ops, mode, "closed", build=False)
    d.to(0.02)
    assert nopen(ops) == 8
    assert names(refusal(ops, capfd, "stage", 1, 0), 1, 8)
    ops.mpm("stage", 2, 0)
    d.to(0.012)                                                 # accepted: tag 2 has no gap
    ops.parameter(71, "loadPattern", H.HOST, "materialState", 1)
    ops.updateParameter(71, 0)
    assert names(refusal(ops, capfd, "analyze", 1, d.dt), 1, 8)


@pytest.mark.parametrize("mode", ["F", "A"])
def test_classic_tcl_refuses_both_routes(ops, tmp_path, mode):
    exe = os.environ.get("LADRUNO_TCL_EXE") or str(H.REPO / "dist" / "bin" / "OpenSees.exe")
    if not Path(exe).exists():
        pytest.skip("classic OpenSees exe not found (build it, or set LADRUNO_TCL_EXE)")
    log = []

    class Rec:                                                  # the Python deck, written as Tcl
        def __getattr__(self, name):
            def f(*a):
                log.append(" ".join([name] + [repr(x) if isinstance(x, float) else str(x) for x in a]))
            return f
    d = Drive(Rec(), mode, "closed")
    d.to(0.02)
    log.append('proc say {k} {puts "$k [mpm particleData opening] | [mpm particleData sigHat] | [getTime]"}')
    log += ["say OPEN", 'puts "STAGE0 [catch {mpm stage 1 0}]"', 'puts "STAGE1 [catch {mpm stage 1 1}]"', "say HELD",
            f"parameter 71 loadPattern {H.HOST} materialState 1", "updateParameter 71 0",
            f'puts "ANALYZE [catch {{mpm analyze 1 {d.dt!r}}}]"', "say REFUSED", "mpm stage 1 2"]
    d.to(0.005, 0.0, -P0 / SOFT[0])
    log.append("say END")
    (tmp_path / "d.tcl").write_text("\n".join(log) + "\n", encoding="utf-8")
    r = subprocess.run([exe, "d.tcl"], cwd=tmp_path, stdin=subprocess.DEVNULL, capture_output=True, text=True,
                       timeout=120, env=dict(os.environ, LADRUNO_OPENSEES_QUIET="1"), errors="replace")
    out = r.stdout + r.stderr
    got = {q.split()[0]: q.split(None, 1)[1] for q in out.splitlines()
           if q.startswith(("OPEN ", "STAGE", "HELD ", "ANALYZE ", "REFUSED ", "END "))}
    assert set(got) == {"OPEN", "STAGE0", "STAGE1", "HELD", "ANALYZE", "REFUSED", "END"}, out[-1500:]
    assert [got[k].strip() for k in ("STAGE0", "STAGE1", "ANALYZE")] == ["1", "1", "1"], got
    assert got["OPEN"] == got["HELD"] == got["REFUSED"]
    told = [q for q in out.splitlines() if names(q, 1, 16)]
    assert len(told) == 3 and "mpm stage 1 2" in told[-1], out[-1500:]
    ref = Drive(ops, mode, "closed")                            # the same path in Python, without the refused commands
    ref.to(0.02, 0.005, 0.0, -P0 / SOFT[0])
    gaps, sig = [np.array([float(x) for x in q.split()]) for q in got["END"].split("|")[:2]]
    assert (gaps == 0.0).all() and gaps.size == 16
    assert np.allclose(sig, H.arr(ops, "particleData", "sigHat"), rtol=1e-5, atol=1e-6 * P0)
    assert np.allclose(ref.p(), P0, rtol=0.01)


# --------------------------------------------------------------------------- #
#  Rule 2: the pencil reads the initial tangent of an entry, open or closing step #
# --------------------------------------------------------------------------- #
# (shear of the closing step, gap, volume strain taken back in the closing step, kind of the closing step)
CLOSINGS = [(0.0, 1.0e-5, 1.5e-5, 4), (1.0e-5, 1.0e-3, 1.2e-3, 4), (1.0e-3, 1.0e-3, 1.2e-3, 4),
            (1.0e-3, 1.0e-3, 4.0e-3, 4), (1.0e-3, 1.0e-5, 1.5e-5, 5), (3.0e-3, 1.0e-5, 1.5e-5, 5),
            (3.0e-3, 1.0e-3, 1.2e-3, 5)]


def pencils(ops):
    return np.array([H.lst(ops.mpm("criticalTimeStep", w))[0] for w in ("drainedPencil", "undrainedPencil")])


def kinds(ops):
    return {int(k) for k in H.arr(ops, "particleResponse", "opening")[1::3]}


def pencil_run(ops, mode, nd, mat, water, row):
    """open, open further, close, then either one hold step or one small step of compression, which is elastic.
    The compression is small enough to leave every particle in the cells it had: a node that a particle
    leaves or reaches changes the pencil by itself."""
    shear, gap, back, _ = row
    ps, apex = nd == 2, R.Mat(*DILATIVE).T0 / (3.0 * DILATIVE[0])
    s = np.array([0.0, 0, 0, shear, 0, 0])
    a, b = R.vol(apex + 0.5 * gap, ps), R.vol(apex + gap, ps)
    c = R.vol(apex + gap - back, ps) + s
    out = []
    for last in (c, c + R.vol(-1.0e-5, ps)):
        d = Drive(ops, mode, "closed", mat, nd)
        if water:
            ops.mpm("twoPhase", 1, "-Kf", 2.0e3, "-poro", 0.4, "-rhoF", 1.0, "-perm", 1.0e-7, 1.0e-7,
                    "-stab", "auto", 0.25)
        r = []
        for e in (a, b, c, last):
            d.to(e)
            v = H.arr(ops, "info", "volume")
            r.append((pencils(ops), kinds(ops), v[0], v[3]))
        out.append(r)
    return out


@pytest.mark.parametrize("nd,mode,water", [(2, "F", False), (2, "A", False), (3, "F", False), (3, "A", False),
                                           (2, "F", True)], ids=["2D-F", "2D-A", "3D-F", "3D-A", "2D-S-water"])
def test_pencil_does_not_read_the_closing_tangent(ops, record_property, nd, mode, water):
    """rho_bar = rho / 2. The reference is the same strain path on a soil that never yields: same places,
    same volumes, and the elastic tangent at every step. So after a closing step the pencil must equal the
    reference, and one elastic step later it must be the same within 1 %.

    The hold step is a fair reference only when it is elastic (kind 0), which it is after kind 4. After a
    closing step on the cone (kind 5) round-off decides whether the hold is on the cone, and the cone's
    own tangent is softer. That ratio is reported and not gated."""
    strong, held = DILATIVE[:2] + (1.0e6,) + DILATIVE[3:], []
    for row in CLOSINGS:
        (o1, o2, c, hold), (*_, later) = pencil_run(ops, mode, nd, DILATIVE, water, row)
        ref = pencil_run(ops, mode, nd, strong, water, row)[0]
        assert all(q[1] == {0} for q in ref)
        assert (o1[1], o2[1], c[1], later[1]) == ({R.ENTRY}, {R.OPEN}, {row[3]}, {R.ELASTIC}), row
        for q, e in ((o1, ref[0]), (o2, ref[1])):               # entry and open: V_c of the brief's section 5
            V, V0 = q[2], 1.0
            Vc = min(V, max(V * np.exp(-q[3]), V0))
            if not water:                                       # the water part keeps V
                assert np.allclose(q[0], e[0] * np.sqrt(V / Vc), rtol=1e-6), (row, q[0] / e[0])
        assert np.allclose(c[0], ref[2][0], rtol=1e-6), (row, c[0] / ref[2][0])
        assert np.allclose(c[0], later[0], rtol=0.01), (row, c[0] / later[0])
        if row[3] == R.CLOSING_ELASTIC:
            assert hold[1] == {R.ELASTIC} and np.allclose(c[0], hold[0], rtol=0.01), (row, c[0] / hold[0])
        else:
            held.append((sorted(hold[1]), float((c[0] / hold[0])[0])))
    print(f"closing on the cone, pencil over the pencil of the hold step (kinds of the hold): {held}")
    record_property("closing_on_the_cone_over_hold", str(held))
