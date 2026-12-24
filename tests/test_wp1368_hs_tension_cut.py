"""WP-1368 (issue 1368): no stress jump at the mean tension cut of LadrunoHS / LadrunoHSSmall.

The default cut (`-tension mean`) holds p >= p_cut = max(p_min - a, -sigma_t), a = c cot(phi). Until WP-1368 the cap was
frozen as soon as the trial mean stress reached the cut, while a return just above the cut let the cap harden. The
stress jumped there (0.55 kPa in the R1 sweep below), the shear strength of a point on the cut was the one of the old
cap (1.48 kPa instead of 17.55 kPa in R2), and slopes with cohesion stopped early on fine meshes.

What changed in the kernel: the cap hardens in solve_tension_corner too (modes 3 cap, 4 shear and cap, 5 failure line
and cap), and a cone return that ends below the cut, or fails, is handed to the same corner. The floor of 1e-3 C_e stays
on detached points only. Not changed: `-tension rankine` with its plane active, phi = 0, the options, the wire format.
There is no switch for the old result. A point that starts below p_min (c = 0, almost stress-free) keeps the frozen cap,
so a first load of 0.05 kPa still does not converge, with and without `-substep`.

The marks were written before the first run. The engine tests R1, R2, the active side, probe D (in
test_wp293_g05_hs_rankine_tension.py), the slope 40 x 20 (both materials), the block and IMPL-EX fail with the kernel before
WP-1368; the 24 x 12 slope, the `-substep` guard and the Rankine line pass before and after, on purpose.
"""
import math
import os
import shutil
import subprocess
import sys

import numpy as np
import pytest
from _testbed import ops

sys.path.insert(0, os.path.dirname(__file__))
import ladruno_hs_reference as ref  # noqa: E402
from _cxx import cxx_runtime_flags  # noqa: E402

pytestmark = [pytest.mark.zone_a]

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CUBE = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
CODE = {"elastic": 0, "shear": 1, "failure": 2, "cap": 3, "shear_cap": 4, "failure_cap": 5, "tension": 6, "refused": -1}


# ------------------------------------------------------------------------------------------------ mirror == kernel
def _rows(text):
    """The records of hs_tension_corner_dump.cpp: parameters, committed state, strain, and what the kernel returned."""
    for line in text.splitlines():
        if not line.startswith("R "):
            continue
        w = line.split()
        pos = 1

        def take(n):
            nonlocal pos
            v = np.array([float.fromhex(x) for x in w[pos:pos + n]])
            pos += n
            return v

        def flag():
            nonlocal pos
            pos += 1
            return int(w[pos - 1])

        cls = flag()
        v = take(8)
        mn, small = flag(), flag()
        g0, g07 = take(2)
        contractancy = ("off", "psi", "ld")[flag()]
        p = ref.HSParams(*map(float, v[:7]), sigma_t=float(v[7]), lode_shape="mn" if mn else "mc",
                         use_small_strain=bool(small), G0_ref=float(g0), gamma_07=float(g07), contractancy=contractancy)
        st = ref.HSState(sig=take(6), eps=take(6))
        st.gamma_p, st.p_p, st.void_ratio = map(float, take(3))
        st.e_dev, st.H_hist = take(9).reshape(3, 3), take(9).reshape(3, 3)
        st.is_virgin = bool(flag())
        st.gamma_hist_max = float(take(1)[0])
        st.e_dev_ref, st.eps_p = take(9).reshape(3, 3), take(6)
        eps, reg = take(6), flag()
        out = {"reg": reg, "sig": take(6)}
        out["gamma_p"], out["p_p"] = take(2)
        out["eps_p"], out["C"], out["Ce"] = take(6), take(36).reshape(6, 6), take(36).reshape(6, 6)
        assert pos == len(w), line[:80]
        yield cls, p, st, eps, out


def _mirror_ce(p, st, eps):
    s = ref._stiffness_scale_and_derivs(p, 0.0, 0.0)[0]
    if float(st.sig @ st.sig) > 1.0e-24:
        p_n, q_n, x_n, _, _, _ = ref.invariants_and_lode_grad(p, st.sig)
        s = ref._stiffness_scale_and_derivs(p, p_n, q_n, ref.lode_factors_and_derivs(p, x_n)[2])[0]
    return ref._hssmall_predictor(p, st, eps, s)[5]


@pytest.fixture(scope="module")
def dump(tmp_path_factory):
    gpp = shutil.which("g++")
    if gpp is None:
        pytest.skip("g++ not available")
    exe = str(tmp_path_factory.mktemp("wp1368") / "hs_tension_corner_dump.exe")
    subprocess.run([gpp, "-std=c++17", "-O2", "-ffp-contract=off", "-I", os.path.join(REPO, "SRC", "material", "nD"),
                    os.path.join(REPO, "tests", "_testbed", "hs_tension_corner_dump.cpp"), "-o", exe,
                    *cxx_runtime_flags()], stdin=subprocess.DEVNULL, check=True)

    def run(contractancy):
        out = subprocess.run([exe, "1368", str(contractancy)], stdin=subprocess.DEVNULL, capture_output=True, text=True,
                             timeout=600, check=True).stdout
        assert "MISSING 0" in out, out[-400:]
        return list(_rows(out))
    return run


@pytest.mark.parametrize("contractancy,count", [(0, 2100), (1, 420)])
def test_mirror_equals_kernel_on_random_states(dump, contractancy, count):
    """Random states (HS and HSsmall, MC and MN, c 0 to 50, -sigmat, m, psi), at least 100 per corner mode with the
    trial below the cut and, for modes 3 to 5, above it: same regime, stress to 1e-10. On the mean cut also p_p, gamma_p and
    the tangent. The tangent is compared where both predictor tangents agree: the mirror's HSsmall one is approximate
    right after a reversal."""
    rows = dump(contractancy)
    assert len(rows) == count
    at_cut = tangents = 0
    for k, (cls, p, st, eps, out) in enumerate(rows):
        o, C, reg = ref.return_map_3d(p, st, eps)
        assert CODE[reg] == out["reg"], (k, cls, reg, out["reg"])
        if out["reg"] < 0:
            continue
        size = max(1.0, float(np.linalg.norm(out["sig"])))
        assert np.linalg.norm(o.sig - out["sig"]) <= 1.0e-10 * size, (k, cls, o.sig, out["sig"])
        if cls >= 20:                                  # 20 starts below p_min, 21 the other regimes
            continue
        at_cut += 1
        assert abs(o.p_p - out["p_p"]) <= 1.0e-10 * abs(out["p_p"]), (k, cls)
        assert abs(o.gamma_p - out["gamma_p"]) <= 1.0e-10 * max(out["gamma_p"], 1.0e-2), (k, cls)
        if np.max(np.abs(_mirror_ce(p, st, eps) - out["Ce"])) <= 1.0e-9 * np.max(np.abs(out["Ce"])):
            tangents += 1
            assert np.max(np.abs(C - out["C"])) <= 1.0e-8 * np.max(np.abs(out["C"])), (k, cls)
    assert at_cut >= count // 2 and tangents >= at_cut // 2, (at_cut, tangents)


def test_the_comparison_sees_a_frozen_cap(dump, monkeypatch):
    """Must-miss: the mirror with the cap held at the cut, as before WP-1368, is off on the mode 3 to 5 records."""
    monkeypatch.setattr(ref, "_starts_below_floor", lambda *a: True)
    seen = off = 0
    for cls, p, st, eps, out in dump(0):
        if cls not in (3, 4, 5, 13, 14, 15):
            continue
        seen += 1
        o, _, reg = ref.return_map_3d(p, st, eps)
        off += CODE[reg] != out["reg"] or np.max(np.abs(o.sig - out["sig"])) > 1.0e-6
    assert seen >= 600 and off >= 0.95 * seen, (off, seen)


# ------------------------------------------------------------------------------------------------ engine, one point
def _cube(mat, fix=lambda x, y, z: (1, 1, 1)):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for i, xyz in enumerate(CUBE, 1):
        ops.node(i, *map(float, xyz))
        ops.fix(i, *fix(*xyz))
    ops.nDMaterial(*mat)
    ops.element("stdBrick", 1, *range(1, 9), 1)


def _static(test=("NormDispIncr", 1.0e-12, 10, 0), step=1.0, constraints="Plain"):
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints(constraints)
    ops.test(*test)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", step)
    ops.analysis("Static", "-noWarnings")


def _impose(exx=0.0, eyy=0.0, gxy=0.0):
    """Homogeneous strain (tension positive) on the fixed cube, one step."""
    for i, (x, y, _z) in enumerate(CUBE, 1):
        ops.setNodeDisp(i, 1, exx * x + gxy * y, "-commit")
        ops.setNodeDisp(i, 2, eyy * y, "-commit")
    return ops.analyze(1)


def _gp(what):
    return [float(v) for v in ops.eleResponse(1, "material", 1, what)]


SMALL = (112500.0, 2.0e-4)
MATS = {"mc": ("LadrunoHS", (), ()), "mn": ("LadrunoHS", (), ("-lodeShape", "mn")),
        "hssmall": ("LadrunoHSSmall", SMALL, ())}


@pytest.mark.parametrize("name", list(MATS))
def test_no_jump_when_the_trial_crosses_the_cut(name):
    """R1: c 10, phi 20, an isotropic start at 2 kPa, one step with a shear strain of 1e-3 and a volumetric extension
    swept from 0 to 5e-4. The return goes from the shear and cap regime into the tension regime. The largest stress
    change is bisected down to a strain interval of about 1e-16: below 1e-6 kPa (before: 0.5506 kPa mc, 1.51 kPa mn)."""
    cls, small, extra = MATS[name]
    mat = (cls, 1, 30000.0, 30000.0, 90000.0, 0.5, 10.0, 20.0, 0.0, *small, "-sig0", 2.0, *extra)

    def at(ev):
        _cube(mat)
        _static()
        assert _impose(0.5 * (ev + 1.0e-3), 0.5 * (ev - 1.0e-3)) == 0, ev
        return np.array(_gp("stress")), _gp("regime")[0]

    grid = [5.0e-4 * i / 100 for i in range(101)]
    pts = [at(ev) for ev in grid]
    assert pts[0][1] == 4.0 and pts[-1][1] == 6.0, (pts[0], pts[-1])
    jumps = [np.linalg.norm(b[0] - a[0]) for a, b in zip(pts, pts[1:])]
    k = int(np.argmax(jumps))
    # the crossing itself, and the largest change if that is somewhere else
    cross = next(i for i in range(100) if pts[i][1] != 6.0 and pts[i + 1][1] == 6.0)
    for i in {k, cross}:
        lo, hi, a, b = grid[i], grid[i + 1], pts[i], pts[i + 1]
        for _ in range(34):
            mid = 0.5 * (lo + hi)
            m = at(mid)
            if np.linalg.norm(m[0] - a[0]) > np.linalg.norm(b[0] - m[0]):
                hi, b = mid, m
            else:
                lo, a = mid, m
        assert np.linalg.norm(b[0] - a[0]) < 1.0e-6, (name, lo, hi, a, b)
    ops.wipe()


@pytest.mark.parametrize("c,tau", [(20.0, 17.548), (5.0, 4.532), (50.0, 40.614)])
def test_simple_shear_from_a_stress_free_start(c, tau):
    """R2: phi 25, psi 0, isochoric simple shear to 3 % in 100 steps from zero stress. The point stays on the cut and
    the cap hardens there. Before: 1.480 / 0.741 / 2.339 kPa. The end stress is also the mirror's."""
    _cube(("LadrunoHS", 1, 20000.0, 20000.0, 60000.0, 0.5, c, 25.0, 0.0))
    _static()
    p = ref.HSParams(20000.0, 20000.0, 60000.0, 0.5, c, 25.0, 0.0)
    st = ref.initialize_state_with_history(p, np.zeros(6))
    for k in range(1, 101):
        g = 0.03 * k / 100
        assert _impose(gxy=g) == 0, k
        st, _, _ = ref.return_map_3d(p, st, np.array([0.0, 0.0, 0.0, -g, 0.0, 0.0]))
    s, reg = _gp("stress"), _gp("regime")[0]
    ops.wipe()
    assert reg == 6.0
    assert abs(s[3] / tau - 1.0) <= 1.0e-3, s
    np.testing.assert_allclose(s, -st.sig, rtol=1.0e-9, atol=1.0e-9)


def _active_side(sv, extra=()):
    """A plane-strain point at K0 with the vertical stress sv held by a load, pulled 1 % sideways in 200 steps (c 20,
    phi 25). Returns the largest principal stress at the end (tension positive)."""
    k0 = (1.0 - math.sin(math.radians(25.0))) * sv
    _cube(("LadrunoHS", 1, 20000.0, 20000.0, 60000.0, 0.5, 20.0, 25.0, 0.0, "-sig03", k0, sv, k0, *extra),
          fix=lambda x, y, z: (int(x == 0), int(y == 0), 1))
    ops.timeSeries("Constant", 1)
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 1, 1)
    for i, (_x, y, _z) in enumerate(CUBE, 1):
        if y == 1:
            ops.load(i, 0.0, -0.25 * sv, 0.0)
    ops.pattern("Plain", 2, 2)
    for i, (x, _y, _z) in enumerate(CUBE, 1):
        if x == 1:
            ops.sp(i, 1, 0.01)
    _static(("NormUnbalance", 1.0e-9, 50, 0), 1.0 / 200, "Transformation")
    assert ops.analyze(200) == 0
    assert abs(ops.nodeDisp(2, 1) - 0.01) <= 1.0e-12
    s = _gp("stress")
    ops.wipe()
    assert abs(s[1] + sv) <= 1.0e-6, s
    return float(np.linalg.eigvalsh([[s[0], s[3], s[5]], [s[3], s[1], s[4]], [s[5], s[4], s[2]]])[-1])


@pytest.mark.parametrize("sv,tension", [(2.0, 15.34), (5.0, 16.17), (10.0, 17.98)])
def test_tension_on_the_active_side(sv, tension):
    """The default cut acts on the mean stress, so a cohesive point near the surface can carry tension, and since
    WP-1368 it carries more (before: 6.40 / 10.54 / 15.06 kPa)."""
    assert abs(_active_side(sv) / tension - 1.0) <= 5.0e-3


@pytest.mark.parametrize("sv", [2.0, 10.0])
def test_rankine_allows_no_tension_on_the_active_side(sv):
    """`-tension rankine` is the option for no tension: the same path ends without any (before and after WP-1368).
    5 kPa is left out: where the vertical and the out-of-plane stress become equal, Newton alternates between two modes
    of the Rankine corner, 7e-7 kPa apart, and does not meet the tolerance of 1e-9. That too is older than WP-1368."""
    assert _active_side(sv, ("-tension", "rankine")) <= 1.0e-2


def test_implex_error_on_the_cut():
    """R2 to 1 % in 100 steps with -implex: after the second step the reported stress stays within 0.05 kPa of the
    implicit one (before 0.35 kPa: the extrapolation crossed the jump)."""
    paths = []
    for extra in ((), ("-implex",)):
        _cube(("LadrunoHS", 1, 20000.0, 20000.0, 60000.0, 0.5, 20.0, 25.0, 0.0, *extra))
        _static()
        path = []
        for k in range(1, 101):
            assert _impose(gxy=0.01 * k / 100) == 0, k
            path.append(_gp("stress"))
        paths.append(np.array(path))
    ops.wipe()
    err = np.linalg.norm(paths[1] - paths[0], axis=1)
    assert 0.0 < np.max(err[2:]) < 0.05, np.max(err[2:])


# ------------------------------------------------------------------------------------------------ the kept limit, c = 0
def _oedometer(load, nstep, extra=()):
    """One stress-free cube, c 0, phi 35, psi 5, loaded vertically in equal steps. Returns the steps done and s_yy."""
    _cube(("LadrunoHS", 1, 30000.0, 30000.0, 90000.0, 0.5, 0.0, 35.0, 5.0, *extra),
          fix=lambda x, y, z: (1, int(y == 0), 1))
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for i, (_x, y, _z) in enumerate(CUBE, 1):
        if y == 1:
            ops.load(i, 0.0, -0.25 * load, 0.0)
    _static(("NormDispIncr", 1.0e-10, 50, 0), 1.0 / nstep)
    done = 0
    while done < nstep and ops.analyze(1) == 0:
        done += 1
    s = _gp("stress")
    ops.wipe()
    return done, s


def test_substep_does_not_accept_a_load_below_p_min():
    """c = 0 (guard, passes before WP-1368 too). Below p_min the point keeps the frozen cap also inside `-substep`: a
    first load of 0.05 kPa, half of p_min, does not converge, and a 400-step ramp to 20 kPa stops or gives the answer
    without substeps. A first load of 0.15 kPa converges."""
    sub = ("-substep", 1.0e-3)
    assert _oedometer(0.05, 1)[0] == 0
    assert _oedometer(0.05, 1, sub)[0] == 0
    n0, s0 = _oedometer(20.0, 400)
    n1, s1 = _oedometer(20.0, 400, sub)
    if n1 == 400:
        assert n0 == 400
        np.testing.assert_allclose(s1, s0, rtol=1.0e-3, atol=1.0e-3)
    assert _oedometer(0.15, 1)[0] == 1


# ------------------------------------------------------------------------------------------------ slope and block
def _mesh(nx, ny, xy, rollers, mat, form, gam):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    for j in range(ny + 1):
        for i in range(nx + 1):
            n = j * (nx + 1) + i + 1
            ops.node(n, *xy(i, j))
            if j == 0:
                ops.fix(n, 1, 1)
            elif rollers and i == 0:
                ops.fix(n, 1, 0)
    ops.nDMaterial(*mat)
    e = 0
    for j in range(ny):
        for i in range(nx):
            a = j * (nx + 1) + i + 1
            e += 1
            ops.element("LadrunoQuad", e, a, a + 1, a + nx + 2, a + nx + 1, 1, "-type", "PlaneStrain",
                        "-formulation", form, "-body", 0.0, -gam)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.eleLoad("-range", 1, e, "-type", "-selfWeight", 0.0, 1.0)
    ops.constraints("Plain")
    ops.numberer("RCM")
    ops.system("BandGeneral")
    ops.algorithm("Newton")
    return e


def _last_factor(nx, extra=(), mat="LadrunoHS", overlay=(), algorithm="Newton"):
    """Slope 2:1, H 10 m, phi 20, c 10, gamma 20, B-bar quads: gravity in stage 0, the flip, a nil step, then static
    strength reduction from 1.0 in steps of 0.1, halved on a failed step down to 0.005."""
    h, ny = 10.0, nx // 2

    def xy(i, j):
        y = h * j / ny
        return (12.0 + 2.0 * (h - y)) * i / nx, y

    e = _mesh(nx, ny, xy, True, (mat, 1, 30000.0, 30000.0, 90000.0, 0.5, 10.0, 20.0, 0.0, *overlay, "-stage", 0, *extra),
              "bbar", 20.0)
    ops.test("NormUnbalance", 1.0e-3, 40, 0)
    ops.algorithm(algorithm)
    ops.integrator("LoadControl", 0.1)
    ops.analysis("Static", "-noWarnings")
    assert ops.analyze(10) == 0
    ops.loadConst("-time", 0.0)
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    ops.integrator("LoadControl", 0.0)
    ops.analysis("Static", "-noWarnings")
    assert ops.analyze(1) == 0
    f, df = 1.0, 0.1
    while df >= 0.005 and f < 2.0:
        ops.setParameter("-val", f + df, "-eleRange", 1, e, "Msf")
        if ops.analyze(1) == 0:
            f += df
        else:
            df *= 0.5
    ops.wipe()
    return f


def test_slope_factor_on_the_coarse_mesh():
    """24 x 12: 1.375 before and after WP-1368."""
    assert abs(_last_factor(24) - 1.375) <= 0.0125


def test_slope_factor_does_not_drop_on_the_fine_mesh():
    """40 x 20: before WP-1368 the static loop stopped at 1.03 (1.125 without the nil step) because points on the cut
    jumped between two states."""
    assert 1.30 <= _last_factor(40) <= 1.40


def test_slope_factor_with_small_strain_stiffness():
    """The same slope 40 x 20 with LadrunoHSSmall (G0 112.5 MPa, gamma_07 1e-4) and the marks of LadrunoHS. The line search
    is needed: plain Newton stops at 1.09 with WP-323, which is the solver and not the slope. Before WP-1368 the line
    search stopped at 1.125."""
    f = _last_factor(40, mat="LadrunoHSSmall", overlay=(112500.0, 1.0e-4), algorithm="NewtonLineSearch")
    assert 1.30 <= f <= 1.40


def test_block_stands_under_its_own_weight():
    """A free block, 4 m x 2 m, c 20, phi 25, gamma 18, 16 x 8 standard quads, loaded from a stress-free start in steps
    of 0.05 g, halved on a failed step: it reaches 1.0 g (before: it stops at 0.73 g)."""
    _mesh(16, 8, lambda i, j: (0.25 * i, 0.25 * j), False,
          ("LadrunoHS", 1, 20000.0, 20000.0, 60000.0, 0.5, 20.0, 25.0, 0.0), "std", 18.0)
    ops.test("NormUnbalance", 1.0e-6, 25, 0)
    g, dg = 0.0, 0.05
    while g < 1.0 - 1.0e-9 and dg >= 0.05 / 64 - 1.0e-12:
        step = min(dg, 1.0 - g)
        ops.integrator("LoadControl", step)
        ops.analysis("Static", "-noWarnings")
        if ops.analyze(1) == 0:
            g += step
            dg = min(0.05, 2.0 * dg)
        else:
            dg *= 0.5
    ops.wipe()
    assert g >= 1.0 - 1.0e-9, g
