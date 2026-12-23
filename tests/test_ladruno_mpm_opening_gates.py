"""WP-320: the fast gates of `mpm opening closed` (Ladruno_implementation/320_mpm_opening_memory.md,
section 9; the rows keep the brief's names). The long rows are in test_ladruno_mpm_opening_long.py.

On a binary without WP-320 every test here skips and says so. Once this source tree carries the
command, a binary that does not know it FAILS: it is older than the tree.
"""
from __future__ import annotations

import json
import os
import struct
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
MATS, CASES = R.read_cases()
CLOSED_KINDS = (R.ELASTIC, R.CONE)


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


# --------------------------------------------------------------------------- #
#  O1, O2, O3, O7 at one point                                                  #
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("mode", ["F", "A"])
def test_one_point_cases(ops, mode):
    """O1, O2, O7: every step of every case -- stress, gap, kind, fraction -- and the consistent
    tangent of every closing step, at every particle of the block."""
    bad = []
    for name, c in CASES.items():
        nd6 = list(range(6)) if c["form"] == "3D" else R.PS
        Kref = R.Mat(*MATS[c["mat"]]).Ce.max()
        got = H.onepoint(ops, MATS[c["mat"]], c["form"], [s["eps"] for s in c["steps"]], mode, "closed")
        for i, (a, s) in enumerate(zip(got, c["steps"])):
            scale = max(P0, np.abs(s["sig"]).max())
            e = {"sig": np.abs(a["sig"] - s["sig"]).max() / scale / 1e-8,
                 "gap": np.abs(a["g"] - s["g"]).max() / 1e-12,
                 "response gap": np.abs(a["open"][:, 0] - s["g"]).max() / 1e-12,
                 "kind": 2.0 * float((a["open"][:, 1] != s["kind"]).any()),
                 "fraction": np.abs(a["open"][:, 2] - s["frac"]).max() / 1e-6}
            if s["C"] is not None:
                e["tangent"] = np.abs(a["C"] - s["C"][np.ix_(nd6, nd6)]).max() / Kref / 1e-6
            if s["kind"] in (R.ENTRY, R.OPEN):        # the declared floor, 1e-3 Ce, and nothing else
                e["floor"] = np.abs(a["C"] - 1e-3 * R.Mat(*MATS[c["mat"]]).Ce[np.ix_(nd6, nd6)]).max() / Kref / 1e-9
            bad += [(name, i, k, v) for k, v in e.items() if not v <= 1.0]
    assert not bad, bad[:10]


def test_o1_pressure_comes_back(ops):
    """O1 without the oracle: within 1 % of p0 at every opening, partial closes included."""
    for name, c in CASES.items():
        if not name.startswith(("cycle", "partial")) or c["mat"] == "COH" and c["form"] == "PS":
            continue                    # a cohesive dilative cone keeps real volume on the PS path
        s = H.onepoint(ops, MATS[c["mat"]], c["form"], [q["eps"] for q in c["steps"]], "F", "closed")[-1]["sig"]
        assert np.allclose(-s[:, :3].sum(axis=1) / 3.0, P0, rtol=0.01), name


def test_reported_tension_from_an_elastic_stage_stays(ops, record_property):
    """A limit of the law, reported and not gated (the brief, Amendment 2). An elastic stage may stretch a
    point past the cut-off. When the stage goes to 2 the volume strain it already has beyond the apex
    becomes plastic, because only the strain of the entry step itself can open the gap. So the point
    comes back to the volume of 19 kPa with more pressure. The control, stretched to less than the
    cut-off in the elastic stage, comes back to 19 kPa."""
    m = R.MATS["SAND0"][:2] + (0.2, R.RHO30, 0.0)              # K 1e4; the apex is at a volume strain of 2.4e-5
    p = {}
    for pre in (1.0e-5, 1.0e-3):
        H.block(ops, m, 3, "F", "closed", stage=0)
        e0 = np.zeros(6)
        for i, v in enumerate((pre, pre + 1.0e-3, -P0 / m[0])):
            if i == 1:
                ops.mpm("stage", 1, 2)
            dF = H.dF_of(R.vol(v) - e0, 3)
            e0 = R.vol(v)
            ops.mpm("gridvel", "all", "setAffine", *[float(x) for x in ((dF - np.eye(3)) / 1.0e-4).ravel()])
            ops.mpm("analyze", 1, 1.0e-4)
            if i == 1:
                assert (H.arr(ops, "particleResponse", "opening").reshape(-1, 3)[:, 1] == R.ENTRY).all()
        p[pre] = float(-H.arr(ops, "particleData", "sigHat").reshape(-1, 6)[:, :3].sum(axis=1).mean() / 3.0)
    print(f"stretched by 1e-3 in stage 0, then opened in stage 2: back at {p[1.0e-3]:.3f} kPa instead of {P0:.0f};"
          f" stretched by 1e-5: {p[1.0e-5]:.3f} kPa")
    record_property("pressure_after_an_elastic_stretch_kPa", p[1.0e-3])
    assert p[1.0e-5] == pytest.approx(P0, rel=0.01)            # the control only


def constant_pressure_path(m, n=25):
    """Shear at p = p0 of a dilative point: the volume strain that keeps p is found step by step."""
    pt, v, path = R.Point(m), -P0 / m.K, []
    for i in range(n):
        shear = np.array([0, 0, 0, 40.0 * P0 / m.G * i / n, 0, 0])
        for _ in range(60):
            v += (pt.trial(R.vol(v) + shear).p - P0) / (m.K * (1.0 + 9.0 * m.K * m.rho * m.rho_bar / (2 * m.G)))
        path.append(R.vol(v) + shear)
        pt.step(path[-1])
    assert abs(pt.last.p / P0 - 1) < 1e-6 and pt.epsp_n[:3].sum() > 1e-3
    return path


@pytest.mark.parametrize("mode", ["F", "A"])
def test_o3_legitimate_dilation(ops, mode):
    m = R.MATS["V1D"]
    path = constant_pressure_path(R.Mat(*m))
    a, b = (H.onepoint(ops, m, "3D", path, mode, law) for law in ("closed", "off"))
    for x, y in zip(a, b):
        assert np.isin(x["open"][:, 1], CLOSED_KINDS).all() and (x["g"] == 0.0).all()
        assert np.abs(x["sig"] - y["sig"]).max() <= 1e-10 * P0 and np.abs(x["V"] - y["V"]).max() <= 1e-10


def test_o7_element_tangent(ops):
    """O7 on the particle elements, `kinematics small` (with finite kinematics today's element leaves
    out a term of the order p / K, whatever this law does). Half open, half closing."""
    m = (R.K_V1, R.G_V1, 0.0, R.RHO30, 0.5 * R.RHO30)
    H.block(ops, m, 2, "A", "closed")
    ops.mpm("kinematics", "small")
    e0 = np.zeros(6)
    for e in (R.vol(-P0 / m[0], True), R.vol(1.0e-3, True)):
        dF = H.dF_of(e - e0, 2)
        e0 = e
        ops.mpm("gridvel", "all", "setAffine", *[float(v) for v in (dF - np.eye(2)).ravel()])
        ops.mpm("analyze", 1, 1.0)
    # from an open state an element can only stay open or close: without this the mutant GAPFORGET passes
    assert (H.arr(ops, "particleData", "opening") >= 5.0e-4).all()
    r = H.lst(ops.mpm("debug", "tangentCheck", 1.0e-3, 1.0e-8))
    assert len(r) == 8, r
    worst, mean, idx, normK, count, n_open, open_fd, min_k = r
    assert count == 16 and 2 <= n_open <= 14, r
    assert worst <= 1e-6, r                       # the closing elements
    assert open_fd <= 1e-12, r                    # the open ones: no stiffness by finite difference
    assert min_k >= 1e-2, r                       # a zero matrix cannot pass


# --------------------------------------------------------------------------- #
#  O4, O6                                                                       #
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("mode", ["F", "A"])
def test_o4_geostatic_column(ops, mode):
    off = H.geostatic(ops, mode, "off")
    closed = H.geostatic(ops, mode, "closed")
    o = H.arr(ops, "particleResponse", "opening").reshape(-1, 3)
    assert np.isin(o[:, 1], CLOSED_KINDS).all() and (o[:, 0] == 0.0).all()
    assert closed["sig"].min() < -30.0 and H.max_rel_diff(closed, off) <= 1e-12


@pytest.mark.parametrize("route", ["S", "E"])
def test_o6a_effective_pressure_is_the_squeezed_volume(ops, route):
    """Every particle, every step from t = 0.1 s: p' = K max(0, -ln(V / V0)). Today p' = K (max theta - theta),
    which misses this by more than the mean p' itself."""
    out = H.undrained(ops, route, "closed", T=0.2)
    assert out[-1][0] == pytest.approx(0.2, abs=2e-3)
    assert max(o[3] for o in out if o[0] >= 0.1) <= 0.05


@pytest.mark.parametrize("route", ["S", "E"])
def test_o6b_confined_column_takes_the_undrained_pressure(ops, route):
    """Sudden gravity on a laterally held saturated column: p = gamma z, p' = 0."""
    out = H.undrained(ops, route, "closed", T=0.1, confined=True)
    ref = 2.0 * 9.81 * 0.75
    assert out[-1][2] == pytest.approx(ref, rel=0.02) and abs(out[-1][1]) <= 0.01 * ref


# --------------------------------------------------------------------------- #
#  O11: a boundary value problem that opens and closes again                    #
# --------------------------------------------------------------------------- #
ROUTES = [("F", {}), ("F", {"rho_bar": 0.5}), ("F", {"antilocking": True}), ("F", {"split": True}),
          ("A", {}), ("A", {"antilocking": True}), ("MF", {}), ("MF", {"rho_bar": 0.5})]


@pytest.mark.parametrize("route,kw", ROUTES, ids=[r + "".join("_" + k for k in kw) for r, kw in ROUTES])
def test_o11_bounce(ops, route, kw):
    fly, end = H.bounce(ops, route, "closed", **kw)
    assert fly["nopen"] >= 16 and fly["V"] >= 1.015 and fly["gmax"] >= 0.03          # it did open
    assert fly["solid"] == pytest.approx(1.0, abs=1e-3)
    assert end["solid"] == pytest.approx(1.0, abs=2e-3)
    if route == "F":
        assert end["V"] == pytest.approx(1.0, abs=5e-3) and abs(end["dy"]) <= 5e-3
    else:
        assert 0.995 <= end["V"] <= 1.02 and abs(end["dy"]) <= 0.01
    v = H.lst(ops.mpm("info", "volume"))
    V, V0 = H.arr(ops, "particleData", "V"), H.arr(ops, "particleData", "V0")
    assert len(v) == 4 and v[0] == pytest.approx(V.sum(), rel=1e-14)
    assert v[1] / V0.sum() == pytest.approx(end["solid"], rel=1e-12)
    assert v[2] == end["nopen"] and v[3] == end["gmax"]


# --------------------------------------------------------------------------- #
#  O8: restart, threads                                                         #
# --------------------------------------------------------------------------- #
FIELDS = ("x", "v", "V", "F", "R", "sig", "sigHat", "epsHat", "opening")


def bits(ops):
    o = {f: H.arr(ops, "particleData", f).tobytes() for f in FIELDS}
    o["response"] = H.arr(ops, "particleResponse", "opening")[0::3].tobytes()       # the gaps
    o["volume"] = H.arr(ops, "info", "volume").tobytes()
    return o


@pytest.mark.parametrize("route", ["F", "A", "MF"])
def test_o8_restart_with_open_gaps(ops, route, tmp_path):
    dt = H.bounce_build(ops, route, "closed", rho_bar=0.5)
    k, n = int(round(0.125 / dt)), int(round(0.3 / dt))
    ops.mpm("analyze", k, dt)
    assert H.bounce_state(ops, "closed")["nopen"] >= 32
    ops.database("File", str(tmp_path / "db"))
    saved = bits(ops)
    ops.save(1)
    ops.mpm("analyze", n - k, dt)
    ref = bits(ops)
    assert ref != saved
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.database("File", str(tmp_path / "db"))
    ops.restore(1)
    assert int(ops.mpm("info", "opening")) == 1 and bits(ops) == saved
    if route == "A":
        H.analysis(ops, ("Newmark", 0.6, 0.3025), tol=1e-10, it=40)
    ops.mpm("analyze", n - k, dt)
    got = bits(ops)
    assert [f for f in ref if got[f] != ref[f]] == []


def test_o8_old_pack_reads_as_off(ops, tmp_path):
    """A version-7 pack restores with the switch off and no gap, and goes on as an `off` run."""
    dt = H.bounce_build(ops, "F", "off")
    ops.mpm("analyze", 200, dt)
    ops.database("File", str(tmp_path / "db"))
    ops.mpm("debug", "packVersion", 7)
    ops.save(1)
    ops.mpm("analyze", 200, dt)
    ref = {f: v for f, v in bits(ops).items() if f != "response"}
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.database("File", str(tmp_path / "db"))
    ops.restore(1)
    assert int(ops.mpm("info", "opening")) == 0
    assert (H.arr(ops, "particleData", "opening") == 0.0).all()
    ops.mpm("analyze", 200, dt)
    assert {f: v for f, v in bits(ops).items() if f != "response"} == ref


def test_o8_an_old_layout_is_not_written_under_closed(ops, tmp_path, capfd):
    dt = H.bounce_build(ops, "F", "closed")
    ops.mpm("analyze", 200, dt)
    saved = bits(ops)
    ops.database("File", str(tmp_path / "db"))
    ops.mpm("debug", "packVersion", 7)
    capfd.readouterr()
    ops.save(1)
    assert "`mpm opening closed` needs version" in capfd.readouterr().err
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.database("File", str(tmp_path / "db"))
    ops.restore(1)
    assert int(ops.mpm("info", "opening")) == 1 and bits(ops) == saved


@pytest.mark.parametrize("law", ["off", "closed"])
def test_o8_pack_version_8_is_refused(ops, tmp_path, capfd, law):
    """8 is reserved by the MPM-FE seam (#1325) and has no layout here: it cannot be asked for, and a pack
    that carries it is refused. The control is the same pack with its own number, 9: it restores. If #1325
    merges first the numbers move, and so must this test."""
    dt = H.bounce_build(ops, "F", law)
    ops.mpm("analyze", 200, dt)
    refused(ops, capfd, "refused: this number is reserved for the MPM-FE seam (#1325)", "debug", "packVersion", 8)
    ops.database("File", str(tmp_path / "db"))
    ops.save(1)
    saved = bits(ops)
    # the File database writes a tag before each vector; the pack is the one that starts with (version, ndm)
    pack = [f for f in tmp_path.glob("db.VECs.*") if struct.unpack("<3d", f.read_bytes()[:24].ljust(24, b"\0"))[1:] == (9, 2)]
    assert len(pack) == 1, pack
    for number in (8.0, 9.0):
        b = pack[0].read_bytes()
        pack[0].write_bytes(b[:8] + struct.pack("<d", number) + b[16:])
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 2)
        ops.database("File", str(tmp_path / "db"))
        capfd.readouterr()
        if number == 8.0:
            with pytest.raises(Exception):
                ops.restore(1)
            assert "version 8 belongs to the MPM-FE seam (#1325)" in capfd.readouterr().err
        else:
            ops.restore(1)
            assert int(ops.mpm("info", "opening")) == (law == "closed") and bits(ops) == saved


@pytest.mark.parametrize("kw", [{}, {"split": True}], ids=["plain", "contact"])
def test_o8_threads(ops, kw):
    """60 steps of the lift-off: the base row is open from the first step."""
    hw = int(ops.ladrunoThreads(1024))
    ops.ladrunoThreads(1)
    if hw < 2:
        pytest.skip("this machine has one hardware thread")
    got = []
    try:
        for n in [1] + [n for n in (2, 4) if n <= hw]:
            dt = H.bounce_build(ops, "F", "closed", **kw)
            ops.ladrunoThreads(n)
            ops.mpm("analyze", 60, dt)
            assert H.bounce_state(ops, "closed")["nopen"] > 0
            got.append(bits(ops))
    finally:
        ops.ladrunoThreads(1)
    assert all(g == got[0] for g in got[1:])


# --------------------------------------------------------------------------- #
#  O13: the critical step of an open particle                                   #
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("law", ["off", "closed"])
def test_o13_critical_step_of_an_open_block(ops, law):
    """Opened to twice its volume and held at rest: `off` loses 1 / sqrt(2) of the step, `closed`
    keeps the step of the closed soil."""
    path = R.ramp(np.zeros(6), R.vol(np.log(2.0), True), 40)
    H.block(ops, R.MATS["V1"], 2, "F", law)
    ops.mpm("flip", 0.0)
    d0 = H.lst(ops.mpm("criticalTimeStep"))[0]
    dt, e0 = 1.0e-4, np.zeros(6)
    for e in path + [path[-1]] * 3:
        dF = H.dF_of(e - e0, 2)
        e0 = e
        ops.mpm("gridvel", "all", "setAffine", *[float(v) for v in ((dF - np.eye(2)) / dt).ravel()])
        ops.mpm("analyze", 1, dt)
    J = (H.arr(ops, "particleData", "V") / H.arr(ops, "particleData", "V0")).max()
    assert J == pytest.approx(2.0, rel=1e-3)
    r = H.lst(ops.mpm("criticalTimeStep"))[0] / d0
    assert r == pytest.approx(1.0 if law == "closed" else J ** -0.5, rel=1e-5)


# --------------------------------------------------------------------------- #
#  O14: the command                                                             #
# --------------------------------------------------------------------------- #
def refused(ops, capfd, text, *args):
    capfd.readouterr()
    with pytest.raises(Exception):
        ops.mpm(*args)
    err = capfd.readouterr().err
    assert text in err, err


def small(ops, material_args, closed_first):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.nDMaterial(*material_args)
    ops.mpm("grid", H.HOST, "-origin", 0.0, 0.0, "-h", 0.5, "-cells", 4, 4, "-basis", "bspline2")
    ops.mpm("mode", "explicit")
    if closed_first:
        ops.mpm("opening", "closed")
    return ("body", 1, "box", 0.5, 0.5, 1.5, 1.5, "-ppc", 2, "-mat", 1, "-rho", 2.0)


def dp(K=1.0e4, G=4.6e3, sy=1.0, rho=0.2, rb=0.0, Kinf=0.0, Ko=0.0, d1=0.0, d2=0.0, Hh=0.0, theta=0.0):
    return ("DruckerPrager", 1, K, G, sy, rho, rb, Kinf, Ko, d1, d2, Hh, theta, 2.0)


@pytest.mark.parametrize("closed_first", [True, False], ids=["switch first", "body first"])
@pytest.mark.parametrize("args,word", [
    (dp(Hh=100.0), "H = "), (dp(d2=1.0), "delta2 = "), (dp(Kinf=2.0, d1=1.0), "Kinf"),
    (dp(rb=-0.1), "rhoBar = ")], ids=["H", "delta2", "Kinf", "rhoBar"])
def test_o14_unsupported_parameters_are_refused(ops, capfd, args, word, closed_first):
    body = small(ops, args, closed_first)
    if not closed_first:
        ops.mpm(*body)
    bad = body if closed_first else ("opening", "closed")
    capfd.readouterr()
    with pytest.raises(Exception):
        ops.mpm(*bad)
    err = capfd.readouterr().err
    assert "DruckerPrager 1" in err and word in err and "mpm opening closed" in err, err
    assert int(ops.mpm("info", "opening")) == (1 if closed_first else 0)
    assert int(ops.mpm("info", "numParticles")) == (0 if closed_first else 16)


@pytest.mark.parametrize("name", ["LadrunoSANISAND", "LadrunoHS"])
def test_o14_hs_and_sanisand_are_refused_by_name(ops, capfd, name):
    from ladruno_mpm_soil_s_harness import deck_args
    decks = json.loads((H.REPO / "tests" / "data" / "mpm" / "soil" / "s1_onepoint.json").read_text())["decks"]
    cmd = decks["sanisand" if name == "LadrunoSANISAND" else "hs"]["cmd"]
    body = small(ops, deck_args(cmd), True)
    refused(ops, capfd, name, *body)
    body = small(ops, deck_args(cmd), False)
    ops.mpm(*body)
    refused(ops, capfd, name, "opening", "closed")
    assert int(ops.mpm("info", "opening")) == 0


def test_o14_materials_without_a_cut_off_are_unchanged(ops):
    fly = {}
    for law in ("off", "closed"):
        dt = H.bounce_build(ops, "F", law, mat="elastic")
        ops.mpm("analyze", 300, dt)
        fly[law] = H.state(ops)
    assert all((fly["off"][f] == fly["closed"][f]).all() for f in fly["off"])


def test_o14_the_switch(ops, capfd):
    ops.mpm(*small(ops, dp(), False))
    assert int(ops.mpm("info", "opening")) == 0
    refused(ops, capfd, "opening off | closed", "opening")
    refused(ops, capfd, "opening off | closed", "opening", "open")
    ops.mpm("opening", "closed")
    ops.mpm("opening", "closed")
    assert int(ops.mpm("info", "opening")) == 1
    ops.mpm("opening", "off")
    ops.mpm("stage", 1, 2)
    ops.mpm("analyze", 1, 1.0e-4)
    ops.mpm("opening", "off")                                  # no change, no refusal
    refused(ops, capfd, "fixed at the first step of an epoch", "opening", "closed")
    ops.mpm("reset")
    ops.mpm("opening", "closed")
    assert (H.arr(ops, "particleData", "opening") == 0.0).all()


def test_o14_order_does_not_matter(ops):
    k, form, path = R.case_paths()["shear_V1D_PS"]
    a, b = (H.onepoint(ops, R.MATS[k], form, path, "F", "closed", after=x) for x in (False, True))
    assert all((x["sig"] == y["sig"]).all() and (x["open"] == y["open"]).all() for x, y in zip(a, b))


def test_o14_reset_closes_the_gaps(ops):
    dt = H.bounce_build(ops, "F", "closed")
    ops.mpm("analyze", 300, dt)
    a = H.state(ops)
    assert (H.arr(ops, "particleData", "opening") > 0.0).any()
    ops.mpm("reset")
    assert (H.arr(ops, "particleData", "opening") == 0.0).all() and int(ops.mpm("info", "opening")) == 1
    ops.setTime(0.0)
    ops.mpm("stage", 1, 2)
    ops.mpm("analyze", 300, dt)
    b = H.state(ops)
    assert all((a[f] == b[f]).all() for f in a)


def test_o14_a_symmetric_solver_is_refused(ops, capfd):
    dt = H.bounce_build(ops, "A", "closed")
    ops.wipeAnalysis()
    H.analysis(ops, ("Newmark", 0.6, 0.3025), system="ProfileSPD")
    refused(ops, capfd, "`mpm opening closed`", "analyze", 1, dt)


def test_o14_classic_tcl(ops, tmp_path):
    exe = os.environ.get("LADRUNO_TCL_EXE") or str(H.REPO / "dist" / "bin" / "OpenSees.exe")
    if not Path(exe).exists():
        pytest.skip("classic OpenSees exe not found (build it, or set LADRUNO_TCL_EXE)")
    k, form, path = R.case_paths()["big_V1D_PS"]
    ref = H.onepoint(ops, R.MATS[k], form, path, "F", "closed")[-1]
    log = []

    class Rec:                                                   # the same deck, written as Tcl
        def __getattr__(self, name):
            def f(*a):
                log.append(" ".join([name] + [repr(x) if isinstance(x, float) else str(x) for x in a]))
            return f
    H.block(Rec(), R.MATS[k], 2, "F", "closed")
    e0 = np.zeros(6)
    for e in path:
        dF = H.dF_of(e - e0, 2)
        e0 = e
        log.append("mpm gridvel all setAffine " + " ".join(repr(float(v)) for v in ((dF - np.eye(2)) / 1e-4).ravel()))
        log.append("mpm analyze 1 1.0e-4")
    log.append('puts "RES [mpm info opening] [mpm particleData opening] | [mpm particleData sigHat]"')
    (tmp_path / "d.tcl").write_text("\n".join(log) + "\n", encoding="utf-8")
    r = subprocess.run([exe, "d.tcl"], cwd=tmp_path, stdin=subprocess.DEVNULL, capture_output=True, text=True,
                       timeout=120, env=dict(os.environ, LADRUNO_OPENSEES_QUIET="1"), errors="replace")
    line = [q for q in (r.stdout + r.stderr).splitlines() if q.startswith("RES ")]
    assert line, r.stderr[-1500:]
    g, s = line[0][4:].split("|")
    g = [float(x) for x in g.split()]
    assert g[0] == 1 and np.allclose(g[1:], ref["g"], rtol=0, atol=1e-12)
    s = np.array([float(x) for x in s.split()]).reshape(-1, 3)
    assert np.allclose(s, ref["sig"][:, [0, 1, 3]], rtol=1e-5, atol=1e-6 * P0)
