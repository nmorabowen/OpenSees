# ------------------------------------------------------------------------------
# Ladruno OpenSees fork — file added by the Ladruno project
# Author:    Nicolas Mora Bowen — APE Ingenieria (ladruno.com)
# Provenance: Original fork-authored source; not present in upstream OpenSees.
# License:   See root LICENSE.md (upstream academic/non-commercial terms apply
#            to upstream-derived portions; fork additions are (c) the author).
# ------------------------------------------------------------------------------
"""WP-1264 (#1264): LadrunoHS, a failure return is accepted only inside the shear surface.

The return map tries the active sets in order. When the shear return violated the cap, the kernel took the
failure return if that one fitted the cap, and never asked whether it lies inside the shear surface. In dense
dilatant soil it does not: the right return is then the shear+cap corner. The wrong one is too strong (13 to
16 % in q on the four frozen steps below), is not continuous with its neighbours, and Newton found no
solution: a drained triaxial test at 300 fixed steps stopped at 75 to 82 % of the strength.

Host tests (g++ and the Python mirror, no engine):
  1. four frozen steps of the mirror against a separate model in 40-digit arithmetic, and eight steps where the
     root search of the shear return stalled and gave up on a root it had already bracketed;
  2. the kernel's own check block (ladruno_hs_kernel_check.cpp, exit 64) and, line by line, kernel = mirror;
  3. the mirror driven by 300 strain steps along a 1000-step drained path: q within 1 %;
  8. the mirror on single steps where no cone regime closes next to the mean tension cut: no jump of the stress.
Engine tests:
  4. drained triaxial, one brick, 300 fixed steps to 5 %: all steps, q at the strength;
  5. the engine's material driven as in 3;
  6. plane strain, one quad, 3 % in 300 steps: all steps;
  7. rough strip footing on cohesionless soil, 12 x 8 elements, 0.2 B/2 in 80 steps: all steps;
  9. the steps of 8 on the engine.

4 to 7 fail on the engine before WP-1264. 8 and 9 guard the order in the return map: the failure return that is kept
when nothing else closes must come after the hand-over to the mean cut (WP-1368). With the two in the other order
and the contraction rule of WP-324 the stress jumped by 170 kPa. The marks were fixed before the first run.
Units kN, m, kPa.
"""
import math
import os
import shutil
import subprocess

import numpy as np
import pytest

import ladruno_hs_reference as hs
from _cxx import cxx_runtime_flags

pytestmark = [pytest.mark.zone_a, pytest.mark.t1]

_HERE = os.path.dirname(os.path.abspath(__file__))
_SRC_ND = os.path.join(_HERE, os.pardir, "SRC", "material", "nD")

# phi, psi, c, E50, nu, Lode shape, sigma, strain step, then p, q, dgamma_p, p_p of the separate model
# (Eoed = E50, Eur = 3 E50, m 0.5; the states B, D, G, H of ladruno_hs_kernel_check.cpp)
_FROZEN = {
    "B": (40.0, 16.0, 5.0, 30000.0, 0.20, "mc", (380.0, 100.0, 100.0), (4.0e-4, -2.6e-4, -2.6e-4),
          194.1353876242, 282.6882911749, 8.801068814151e-4, 202.8477481163),
    "D": (30.0, 30.0, 1.0, 30000.0, 0.45, "mc", (230.0, 100.0, 100.0), (2.0e-4, -1.4e-4, -1.4e-4),
          144.3219227431, 132.4466740629, 4.198407803741e-4, 161.2929515876),
    "G": (45.0, 30.0, 2.0, 60000.0, 0.20, "mc", (230.0, 230.0, 60.0), (1.0e-4, 1.0e-4, -2.6e-4),
          174.3330685741, 172.0888326745, 2.551606111513e-4, 177.6606070512),
    "H": (40.0, 30.0, 2.0, 30000.0, 0.35, "mn", (230.0, 230.0, 70.0), (2.0e-4, 2.0e-4, -4.88e-4),
          178.9856168527, 163.0115594535, 4.778768949150e-4, 181.8925625985),
}
# The same columns, with the OCR after sigma: steps where the root search of the shear return stalled above its 1e-13
# test on the kink of sin psi_m (g64_stalled of the harness). Which of them stall depends on the round-off.
_STALLED = [
    (45.0, 45.0, 2.0, 30000.0, 0.3, "mc", (390.0, 110.0, 110.0), 1.5, (-6.0e-5, -1.67e-3, -1.67e-3),
     138.02713332313, 213.11801412162, 4.23225957315e-3),
    (42.0, 42.0, 1.0, 45000.0, 0.45, "mn", (300.0, 300.0, 160.0), 1.5, (1.77e-3, 1.77e-3, -5.85e-3),
     222.25032828849, 200.53382246349, 5.48837809438e-3),
    (35.0, 26.0, 2.0, 45000.0, 0.45, "mn", (820.0, 390.0, 390.0), 2.0, (2.47e-3, -2.24e-3, -2.24e-3),
     435.04949063014, 472.79958798657, 6.59912289115e-3),
    (45.0, 45.0, 5.0, 30000.0, 0.45, "mc", (120.0, 30.0, 30.0), 3.0, (1.0e-4, -9.7e-4, -9.7e-4),
     39.322487675803, 68.497304922083, 2.80025725777e-3),
    (35.0, 35.0, 1.0, 20000.0, 0.45, "mc", (420.0, 210.0, 210.0), 1.5, (1.9e-3, -2.21e-3, -2.21e-3),
     153.38012013606, 163.32506819676, 7.2155197586e-3),
    (40.0, 30.0, 5.0, 20000.0, 0.45, "mn", (250.0, 70.0, 70.0), 3.0, (4.61e-3, -3.47e-3, -3.47e-3),
     212.99728885291, 293.20516932593, 7.40512404736e-3),
    (42.0, 42.0, 10.0, 30000.0, 0.45, "mc", (320.0, 180.0, 180.0), 2.0, (3.53e-3, -2.95e-3, -2.95e-3),
     150.78396942301, 203.05254651728, 8.33295372236e-3),
    (30.0, 23.0, 5.0, 45000.0, 0.45, "mn", (530.0, 530.0, 350.0), 2.0, (1.46e-3, 1.46e-3, -3.79e-3),
     176.50593190216, 127.05956400908, 3.87898996554e-3),
]
_REGIME = {"elastic": 0, "shear": 1, "failure": 2, "cap": 3, "shear_cap": 4, "failure_cap": 5, "tension": 6}


def _params(phi, psi, c, E50, nu=0.2, lode="mc", small=False):
    kw = dict(use_small_strain=True, G0_ref=9.0 * E50 / (2.0 * (1.0 + nu)), gamma_07=1.0e-4) if small else {}
    return hs.HSParams(E50, E50, 3.0 * E50, 0.5, c, phi, psi, nu_ur=nu, lode_shape=lode, **kw)


def _outside(p, st):
    """Phi_s(p, q) - gamma_p of a state: above 0 it lies outside the shear surface."""
    pm, q, x = hs.invariants_and_lode_grad(p, st.sig)[:3]
    _, _, k3, _, th_sig, _ = hs.lode_factors_and_derivs(p, x)
    return hs._phi_shear(p, pm, q, k3, th_sig)[0] - st.gamma_p


# ---------------------------------------------------------------------------------------------
#  1. The mirror on the four frozen steps
# ---------------------------------------------------------------------------------------------
@pytest.mark.parametrize("small", [False, True], ids=["hs", "hssmall"])
@pytest.mark.parametrize("name", sorted(_FROZEN))
def test_mirror_frozen_states(name, small):
    phi, psi, c, E50, nu, lode, sig, de, p_ref, q_ref, dg_ref, pp_ref = _FROZEN[name]
    p = _params(phi, psi, c, E50, nu, lode, small)
    st = hs.initialize_state_from_stress(p, np.array([*sig, 0.0, 0.0, 0.0]), ocr=1.0)
    out, _, regime = hs.return_map_3d(p, st, np.array([*de, 0.0, 0.0, 0.0]))
    assert regime == "shear_cap"
    assert _outside(p, out) <= 1.1e-9
    if not small:
        pm, q = hs.invariants_and_lode_grad(p, out.sig)[:2]
        assert pm == pytest.approx(p_ref, rel=1.0e-8)
        assert q == pytest.approx(q_ref, rel=1.0e-8)
        assert out.p_p == pytest.approx(pp_ref, rel=1.0e-8)
        assert out.gamma_p - st.gamma_p == pytest.approx(dg_ref, rel=1.0e-6)


@pytest.mark.parametrize("row", _STALLED, ids=[f"{r[0]:.0f}/{r[1]:.0f}/{r[2]:.0f}" for r in _STALLED])
def test_mirror_finishes_the_shear_root(row):
    """The bracket holds the root: the solver must return it, not give up and leave the step to a wrong surface."""
    phi, psi, c, E50, nu, lode, sig, ocr, de, p_ref, q_ref, dg_ref = row
    p = _params(phi, psi, c, E50, nu, lode)
    st = hs.initialize_state_from_stress(p, np.array([*sig, 0.0, 0.0, 0.0]), ocr=ocr)
    out, _, regime = hs.return_map_3d(p, st, np.array([*de, 0.0, 0.0, 0.0]))
    assert regime == "shear"
    pm, q = hs.invariants_and_lode_grad(p, out.sig)[:2]
    assert pm == pytest.approx(p_ref, rel=1.0e-8)
    assert q == pytest.approx(q_ref, rel=1.0e-8)
    assert out.gamma_p - st.gamma_p == pytest.approx(dg_ref, rel=1.0e-6)


# ---------------------------------------------------------------------------------------------
#  2. The kernel's own checks, and kernel = mirror
# ---------------------------------------------------------------------------------------------
@pytest.fixture(scope="module")
def kernel_check(tmp_path_factory):
    gxx = shutil.which("g++") or shutil.which("clang++")
    if gxx is None:
        pytest.skip("no C++ compiler available")
    exe = str(tmp_path_factory.mktemp("wp1264") / "kernel_check.exe")
    cmd = [gxx, "-O2", "-std=c++17", "-ffp-contract=off",   # the bit checks of the harness do not hold with FMA
           os.path.join(_HERE, "ladruno_hs_kernel_check.cpp"), "-I", _SRC_ND, "-o", exe, *cxx_runtime_flags()]
    cc = subprocess.run(cmd, stdin=subprocess.DEVNULL, capture_output=True, text=True)
    assert cc.returncode == 0, cc.stderr
    return subprocess.run([exe], stdin=subprocess.DEVNULL, capture_output=True, text=True)


def test_kernel_check_and_mirror_agree(kernel_check):
    lines = [ln.split()[1:] for ln in kernel_check.stderr.splitlines() if ln.startswith("WP1264 ")]
    assert kernel_check.returncode == 0 and ["OK"] in lines, kernel_check.stderr[-2000:]
    n = {"froz": 0, "rej": 0}
    for ln in lines:
        if ln[0] == "froz":
            phi, psi, c, E50, nu, lode = _FROZEN[ln[1]][:6]
            p, v = _params(phi, psi, c, E50, nu, lode, small=ln[2] == "1"), ln[3:]
        elif ln[0] == "rej":
            E50, c, phi, psi, nu = (float(x) for x in ln[2:7])
            p, v = _params(phi, psi, c, E50, nu, "mc" if ln[1] == "0" else "mn"), ln[7:]
        else:
            continue
        n[ln[0]] += 1
        v = np.array([float(x) for x in v])
        assert v.size == 15 + 6 + 1 + 8 + 36
        st = hs.HSState(sig=v[0:6], eps=v[6:12], gamma_p=v[12], p_p=v[13], void_ratio=v[14])
        out, C, regime = hs.return_map_3d(p, st, v[15:21])
        assert _REGIME[regime] == int(v[21]) != _REGIME["failure"], ln[:7]
        got, want = np.array([*out.sig, out.gamma_p, out.p_p]), v[22:30]
        assert np.abs(got[:6] - want[:6]).max() <= 1.0e-10 * np.abs(want[:6]).max(), ln[:7]
        assert np.abs(got[6:] / want[6:] - 1.0).max() <= 1.0e-10, ln[:7]
        Cw = v[30:].reshape(6, 6)
        assert np.abs(C - Cw).max() <= 1.0e-6 * np.abs(Cw).max(), ln[:7]
    assert n["froz"] == 8 and n["rej"] >= 40, n


# ---------------------------------------------------------------------------------------------
#  3, 5. A drained triaxial path, driven by its strains
# ---------------------------------------------------------------------------------------------
_S3 = 100.0
_PATHS = {"42/12/1": (42.0, 12.0, 1.0, 45000.0), "45/15/2": (45.0, 15.0, 2.0, 60000.0)}


def _strength(phi, c, s3=_S3):
    s = math.sin(math.radians(phi))
    return 2.0 * s / (1.0 - s) * (s3 + c / math.tan(math.radians(phi)))


@pytest.fixture(scope="module")
def drained_paths():
    """name -> (axial strain, lateral strain, q) of 1000 drained steps to 5 %, with the mirror."""
    out = {}
    for name, (phi, psi, c, E50) in _PATHS.items():
        p = _params(phi, psi, c, E50)
        st = hs.initialize_state_from_stress(p, np.array([_S3, _S3, _S3, 0.0, 0.0, 0.0]), ocr=1.0)
        rows, lat, dlat = [(0.0, 0.0, 0.0)], 0.0, 0.0
        for k in range(1, 1001):
            ax, lat = 0.05 * k / 1000, lat + dlat
            for _ in range(30):
                new, C, regime = hs.return_map_3d(p, st, np.array([ax, lat, lat, 0.0, 0.0, 0.0]))
                assert regime != "refused", (name, k)
                r = new.sig[1] - _S3
                if abs(r) < 1.0e-8:
                    break
                lat -= r / (C[1, 1] + C[1, 2])
            else:
                pytest.fail(f"{name}: the reference path stops at step {k}")
            dlat = lat - rows[-1][1]
            st = new
            rows.append((ax, lat, new.sig[0] - new.sig[1]))
        out[name] = np.array(rows).T
        assert out[name][2, -1] == pytest.approx(_strength(phi, c), rel=1.0e-6)
    return out


def _worst_q_error(path, returned_q):
    ax, lat, q = path
    worst = 0.0
    for k in range(1, 301):
        a = 0.05 * k / 300
        got = returned_q(a, float(np.interp(a, ax, lat)))
        ref = float(np.interp(a, ax, q))
        worst = max(worst, abs(got - ref) / ref)
    return worst


@pytest.mark.parametrize("name", sorted(_PATHS))
def test_mirror_strain_driven(drained_paths, name):
    phi, psi, c, E50 = _PATHS[name]
    p = _params(phi, psi, c, E50)
    st = [hs.initialize_state_from_stress(p, np.array([_S3, _S3, _S3, 0.0, 0.0, 0.0]), ocr=1.0)]

    def q_of(ax, lat):
        st[0] = hs.return_map_3d(p, st[0], np.array([ax, lat, lat, 0.0, 0.0, 0.0]))[0]
        return st[0].sig[0] - st[0].sig[1]

    assert _worst_q_error(drained_paths[name], q_of) < 0.01


# ---------------------------------------------------------------------------------------------
#  8. The kept failure return comes last
# ---------------------------------------------------------------------------------------------
# E50, Eoed, Eur, m, c, phi, psi, start stress, strain step; -contractancy liDafalias
_ORDER = {
    "35/6.6/2.15": ((40600.0, 33500.0, 161700.0, 0.99, 2.15, 35.0, 6.6), (172.0, 177.0, 172.0),
                    (-3.224e-4, -3.3973e-3, 2.6659e-3)),
    "36.5/6/3.2": ((28000.0, 22800.0, 124000.0, 0.96, 3.2, 36.5, 6.0), (157.0, 178.0, 157.0),
                   (4.6504e-3, 1.7770e-3, -7.8926e-3)),
}


def _largest_change(stress_of):
    """Single steps from the same start with 0.98 to 1.02 times the strain: the largest change between neighbours."""
    s = np.array([stress_of(f) for f in np.linspace(0.98, 1.02, 41)])
    return np.abs(np.diff(s, axis=0)).max()


@pytest.mark.parametrize("name", sorted(_ORDER))
def test_mirror_keeps_the_failure_return_for_last(name):
    v, sig, de = _ORDER[name]
    p = hs.HSParams(*v, contractancy="ld")

    def stress_of(f):
        st = hs.initialize_state_from_stress(p, np.array([*sig, 0.0, 0.0, 0.0]), ocr=1.0)
        out, _, regime = hs.return_map_3d(p, st, f * np.array([*de, 0.0, 0.0, 0.0]))
        assert regime != "refused"
        return out.sig

    assert _largest_change(stress_of) < 1.0


# ---------------------------------------------------------------------------------------------
#  4 to 7, 9. Engine
# ---------------------------------------------------------------------------------------------
_CUBE = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]


@pytest.fixture
def ops():
    from _testbed import ops as engine      # here, so that the host tests need no engine
    engine.wipe()
    yield engine
    engine.wipe()


def _hs_args(phi, psi, c, E50):
    return ["LadrunoHS", 1, E50, E50, 3.0 * E50, 0.5, c, phi, psi]


def _static(ops, tol=1.0e-7, system="FullGeneral", handler="Transformation"):
    ops.constraints(handler)
    ops.numberer("RCM")
    ops.system(system)
    ops.test("NormUnbalance", tol, 40, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.0)
    ops.analysis("Static", "-noWarnings")


@pytest.mark.parametrize("phi, psi, c, E50", [(42.0, 12.0, 1.0, 45000.0), (40.0, 10.0, 1.0, 40000.0),
                                              (45.0, 15.0, 2.0, 60000.0)], ids=["42/12/1", "40/10/1", "45/15/2"])
def test_drained_triaxial_reaches_the_strength(ops, phi, psi, c, E50):
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for i, x in enumerate(_CUBE, 1):
        ops.node(i, *map(float, x))
        ops.fix(i, int(x[0] == 0), int(x[1] == 0), int(x[2] == 0))
    ops.nDMaterial(*_hs_args(phi, psi, c, E50), "-sig0", _S3)
    ops.element("LadrunoBrick", 1, *range(1, 9), 1, "-formulation", "std")
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    for i, x in enumerate(_CUBE, 1):
        ops.load(i, -_S3 / 4.0 * x[0], -_S3 / 4.0 * x[1], 0.0)
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    for i in (5, 6, 7, 8):
        ops.sp(i, 3, -1.0)
    _static(ops)
    ops.integrator("LoadControl", 0.05 / 300)
    done = 0
    while done < 300 and ops.analyze(1) == 0:
        done += 1
    s = ops.eleResponse(1, "material", 1, "stress")
    q = s[0] - s[2]
    print(f"steps {done}, q / q_f {q / _strength(phi, c):.4f}")
    assert done == 300
    assert q >= 0.999 * _strength(phi, c)


@pytest.mark.parametrize("name", sorted(_PATHS))
def test_engine_strain_driven(ops, drained_paths, name):
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for i, x in enumerate(_CUBE, 1):
        ops.node(i, *map(float, x))
        ops.fix(i, 1, 1, 1)
    ops.nDMaterial(*_hs_args(*_PATHS[name]), "-sig0", _S3)
    ops.element("stdBrick", 1, *range(1, 9), 1)
    _static(ops, handler="Plain")

    def q_of(ax, lat):
        for i, x in enumerate(_CUBE, 1):
            for dof, v in enumerate((lat, lat, ax)):
                ops.setNodeDisp(i, dof + 1, -v * x[dof], "-commit")
        assert ops.analyze(1) == 0
        s = ops.eleResponse(1, "material", 1, "stress")
        return s[0] - s[2]

    worst = _worst_q_error(drained_paths[name], q_of)
    print(f"worst q error {worst:.4f}")
    assert worst < 0.01


@pytest.mark.parametrize("phi, psi, c, E50", [(40.0, 16.0, 5.0, 30000.0), (42.0, 12.0, 5.0, 45000.0)],
                         ids=["40/16/5", "42/12/5"])
def test_plane_strain_quad_completes(ops, phi, psi, c, E50):
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    for i, x in enumerate(((0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)), 1):
        ops.node(i, *x)
        ops.fix(i, int(x[0] == 0.0), int(x[1] == 0.0))
    ops.nDMaterial(*_hs_args(phi, psi, c, E50), "-sig0", _S3)
    ops.element("quad", 1, 1, 2, 3, 4, 1.0, "PlaneStrain", 1)
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    for i in (2, 3):
        ops.load(i, -_S3 / 2.0, 0.0)
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    for i in (3, 4):
        ops.sp(i, 2, -1.0)
    _static(ops)
    ops.integrator("LoadControl", 0.03 / 300)
    done = 0
    while done < 300 and ops.analyze(1) == 0:
        done += 1
    print(f"steps {done}")
    assert done == 300


def test_strip_footing_on_dense_sand_completes(ops):
    """phi 40, psi 20, c 0; half model 6 x 4 m, rough footing of half width 1 m, gamma 18, surcharge 5, K0 start."""
    nx, ny, h, gam, qs = 12, 8, 0.5, 18.0, 5.0
    phi, psi, c, E50 = 40.0, 20.0, 0.0, 40000.0
    k0 = 1.0 - math.sin(math.radians(phi))

    def nd(i, j):
        return i * (ny + 1) + j + 1

    ops.model("basic", "-ndm", 2, "-ndf", 2)
    for i in range(nx + 1):
        for j in range(ny + 1):
            ops.node(nd(i, j), i * h, j * h)
            footing = j == ny and i <= 2
            ops.fix(nd(i, j), int(i in (0, nx) or j == 0 or footing), int(j == 0))
    for j in range(ny):                   # one material per row: its initial stress is that of the row's centre
        sv = qs + gam * (ny * h - (j + 0.5) * h)
        ops.nDMaterial("LadrunoHS", j + 1, E50, E50, 3.0 * E50, 0.5, c, phi, psi, "-sig03", k0 * sv, sv, k0 * sv)
        for i in range(nx):
            ops.element("LadrunoQuad", i * ny + j + 1, nd(i, j), nd(i + 1, j), nd(i + 1, j + 1), nd(i, j + 1), j + 1,
                        "-type", "PlaneStrain", "-formulation", "std")
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    for i in range(nx + 1):
        w = h * (0.5 if i in (0, nx) else 1.0)
        for j in range(ny + 1):
            ops.load(nd(i, j), 0.0, -w * (gam * h * (0.5 if j in (0, ny) else 1.0) + (qs if j == ny else 0.0)))
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    for i in range(3):
        ops.sp(nd(i, ny), 2, -1.0)
    _static(ops, tol=1.0e-5, system="BandGeneral")
    assert ops.analyze(1) == 0
    assert max(abs(ops.nodeDisp(nd(i, j), 2)) for i in range(nx + 1) for j in range(ny + 1)) < 1.0e-9   # equilibrium
    ops.integrator("LoadControl", 0.2 / 80)
    done = 0
    while done < 80 and ops.analyze(1) == 0:
        done += 1
    print(f"steps {done}, settlement {done * 0.2 / 80:.4f} m")
    assert done == 80


@pytest.mark.parametrize("name", sorted(_ORDER))
def test_engine_keeps_the_failure_return_for_last(ops, name):
    v, sig, de = _ORDER[name]

    def stress_of(f):
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 3)
        for i, x in enumerate(_CUBE, 1):
            ops.node(i, *map(float, x))
            ops.fix(i, 1, 1, 1)
        ops.nDMaterial("LadrunoHS", 1, *v, "-contractancy", "liDafalias", "-sig03", *sig)
        ops.element("stdBrick", 1, *range(1, 9), 1)
        _static(ops, handler="Plain")
        for i, x in enumerate(_CUBE, 1):
            for dof in range(3):
                ops.setNodeDisp(i, dof + 1, -f * de[dof] * x[dof], "-commit")
        assert ops.analyze(1) == 0
        return ops.eleResponse(1, "material", 1, "stress")

    worst = _largest_change(stress_of)
    print(f"largest change {worst:.4f} kPa")
    assert worst < 1.0
