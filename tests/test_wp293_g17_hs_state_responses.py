"""WP-293 (G17): LadrunoHS / LadrunoHSSmall state responses -- the plastic strain tensor and the derived state
measures.

GAPS.md G17 (verifier correction): the plastic strain tensor was not stored at all; the HSsmall history (H,
gamma_hist_max, the virgin flag) was stored but not recordable; `plasticStrain` returned the scalar gamma_p.
Confirmed on b3119501c (wave-c/G17/probe_g17.py): the 16 candidate keys returned [], and `plasticStrain` was a
1-wide value bit-equal to gamma_p and state[3].

G17 adds ids 20-26, named through G18's hsNamedResponse (the table in 210_ladruno_hs_plan.md):
  20 plasticStrainTensor (plasticStrains, epsP)               6  epsP11 epsP22 epsP33 epsP12 epsP23 epsP13
  21 smallStrainHistory  (Hhist)                              6  H11 H22 H33 H12 H23 H13 (TENSOR shear)
  22 smallStrainState    (gammaHist)                          3  gammaHist gammaHistMax virgin
  23 mobilisation        (mobilization, relativeShearStress)  4  qOverQf tauRel phiMob psiMob (degrees)
  24 capState            (p_eq, ocrIso)                       3  pEq pp OCRiso
  25 currentStiffness    (moduli)                             5  Eur Gur G0 Gsec Gtan
  26 cohesion            (currentCohesion)                    1  c
OpenSees sign (tension positive) for the strains, as `strain`; pressures compression positive, as `state`.
The tensor is HSState::eps_p: d eps^p = C_e(K_e, G_e)^-1 : (sig_tr - sig_new) with the step's own moduli, booked in
return_map_3d_comp's reconstruction (every plastic regime), zero at every (re)initialisation. The wire grows
84 -> 90, so an 84-double database fails closed. `plasticStrain` and its aliases keep the scalar gamma_p.

Criteria: wave-c/G17/declarations_after.md, written before the first run of these tests (the G17 spec, section 8,
as corrected by the wave-C critic). Tolerances: closed forms and identities at round-off (1e-12 absolute strain,
1e-10 relative), 3e-4 only where the kernel's k1 Lode smoothing is the documented cause (k1 differs from the
exact s_1 / q by <= 2.52e-4 relative off the meridians), 1e-9 for "= 1 at failure / on the cap". Every test fails
on the build before G17 (the keys return []) unless it says "guard".
"""
import json
import math
import os
import shutil
import subprocess
import tempfile

import numpy as np
import pytest

from _testbed import ops
from _testbed.subprocess_run import run_python_script

import ladruno_hs_reference as hs

pytestmark = [pytest.mark.zone_a]

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, os.pardir))
_DIST_BIN = os.environ.get("LADRUNO_DIST_BIN") or os.path.join(REPO, "dist", "bin")
_EXE = os.environ.get("LADRUNO_TCL_EXE") or os.path.join(_DIST_BIN, "OpenSees.exe" if os.name == "nt" else "OpenSees")
_V84 = os.path.join(HERE, "data", "wp293_hs_v84_db")

_CUBE = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
_SQ = [(0, 0), (1, 0), (1, 1), (0, 1)]
E50, EOED, EUR, NU = 35000.0, 35000.0, 105000.0, 0.2
SMALL = (140000.0, 1.5e-4)   # G0_ref, gamma_07: Gur 43750, virgin cutoff (sqrt(G0/Gur) - 1) gamma_07 / 0.385 = 3.07e-4

# canonical key -> (width, aliases)
KEYS = {
    "plasticStrainTensor": (6, ["plasticStrains", "epsP"]),
    "smallStrainHistory": (6, ["Hhist"]),
    "smallStrainState": (3, ["gammaHist"]),
    "mobilisation": (4, ["mobilization", "relativeShearStress"]),
    "capState": (3, ["p_eq", "ocrIso"]),
    "currentStiffness": (5, ["moduli"]),
    "cohesion": (1, ["currentCohesion"]),
}
SCALAR_GAMMA_P = ("plasticStrain", "plasticShearStrain", "gamma_p", "gammap")
NOT_ANSWERED = ("OCR", "peq", "Eur", "c")     # by design (spec section 4): OCR is a setParameter name


# ------------------------------------------------------------------------------------------------ decks
def _mat(m=0.5, ocr=None, c=0.0, phi=42.0, psi=12.0, small=False, sig0=100.0, lode="mc", extra=()):
    if small:
        a = ["LadrunoHSSmall", 1, E50, EOED, EUR, m, c, phi, psi, *SMALL]
    else:
        a = ["LadrunoHS", 1, E50, EOED, EUR, m, c, phi, psi]
    if sig0 is not None:
        a += ["-sig0", sig0]
    if ocr is not None:
        a += ["-OCR", ocr]
    return a + ["-lodeShape", lode] + list(extra)


def _triax(mat, lateral=100.0):
    """Drained triaxial: unit-cube stdBrick, faces tied by equalDOF, lateral loads held (pattern 1), the axial
    displacement of node 5 (z) driven by DisplacementControl (the before probe's deck)."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for n, xyz in enumerate(_CUBE, 1):
        ops.node(n, *map(float, xyz))
    ops.fix(1, 1, 1, 1)
    ops.fix(2, 0, 1, 1)
    ops.fix(3, 0, 0, 1)
    ops.fix(4, 1, 0, 1)
    ops.fix(5, 1, 1, 0)
    ops.fix(6, 0, 1, 0)
    ops.fix(8, 1, 0, 0)
    for n in (3, 6, 7):
        ops.equalDOF(2, n, 1)
    for n in (3, 7, 8):
        ops.equalDOF(4, n, 2)
    for n in (6, 7, 8):
        ops.equalDOF(5, n, 3)
    ops.nDMaterial(*mat)
    ops.element("stdBrick", 1, *range(1, 9), 1)
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, -lateral, 0.0, 0.0)
    ops.load(4, 0.0, -lateral, 0.0)
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    ops.load(5, 0.0, 0.0, -1.0)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-10, 60, 0)
    ops.algorithm("Newton")


def _dc(du):
    ops.integrator("DisplacementControl", 5, 3, du)
    ops.analysis("Static")
    ok = ops.analyze(1)
    if ok != 0:
        ops.algorithm("KrylovNewton")
        ok = ops.analyze(1)
        ops.algorithm("Newton")
    return ok


def _fixed(kind, mat):
    """Strain-driven single element, every node fixed (setNodeDisp -commit drives it): kind brick (stdBrick),
    quadPE / quadPS (quad PlaneStrain / PlaneStress) or ssp (SSPquad PlaneStrain)."""
    ops.wipe()
    if kind == "brick":
        ops.model("basic", "-ndm", 3, "-ndf", 3)
        for n, xyz in enumerate(_CUBE, 1):
            ops.node(n, *map(float, xyz))
            ops.fix(n, 1, 1, 1)
        ops.nDMaterial(*mat)
        ops.element("stdBrick", 1, *range(1, 9), 1)
    else:
        ops.model("basic", "-ndm", 2, "-ndf", 2)
        for n, xy in enumerate(_SQ, 1):
            ops.node(n, *map(float, xy))
            ops.fix(n, 1, 1)
        ops.nDMaterial(*mat)
        if kind == "ssp":
            ops.element("SSPquad", 1, 1, 2, 3, 4, 1, "PlaneStrain", 1.0)
        else:
            ops.element("quad", 1, 1, 2, 3, 4, 1.0, "PlaneStrain" if kind == "quadPE" else "PlaneStress", 1)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-12, 20, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")


def _impose(kind, e):
    """e: OpenSees-sign engineering strains, brick 11 22 33 12 23 13, 2D 11 22 12 (u = E x, E symmetric)."""
    if kind == "brick":
        exx, eyy, ezz, gxy, gyz, gxz = e
        for n, (x, y, z) in enumerate(_CUBE, 1):
            ops.setNodeDisp(n, 1, exx * x + 0.5 * gxy * y + 0.5 * gxz * z, "-commit")
            ops.setNodeDisp(n, 2, 0.5 * gxy * x + eyy * y + 0.5 * gyz * z, "-commit")
            ops.setNodeDisp(n, 3, 0.5 * gxz * x + 0.5 * gyz * y + ezz * z, "-commit")
    else:
        exx, eyy, gxy = e
        for n, (x, y) in enumerate(_SQ, 1):
            ops.setNodeDisp(n, 1, exx * x + 0.5 * gxy * y, "-commit")
            ops.setNodeDisp(n, 2, 0.5 * gxy * x + eyy * y, "-commit")
    return ops.analyze(1)


def _g(key, gp=1, ele=1, kind="brick"):
    v = ops.eleResponse(ele, key) if kind == "ssp" else ops.eleResponse(ele, "material", gp, key)
    return [float(x) for x in v]


def _hex(v):
    return [float(x).hex() for x in v]


# ------------------------------------------------------------------------------------------------ algebra
def _elastic_strain(dsig, E, nu=NU):
    """C_e^-1 dsig, engineering shear, order 11 22 33 12 23 13 (either sign convention)."""
    G = E / (2.0 * (1.0 + nu))
    tr = dsig[0] + dsig[1] + dsig[2]
    return np.array([((1.0 + nu) * dsig[i] - nu * tr) / E for i in range(3)] + [dsig[i] / G for i in range(3, 6)])


def _tensor(v6, shear_half):
    f = 0.5 if shear_half else 1.0
    return np.array([[v6[0], f * v6[3], f * v6[5]], [f * v6[3], v6[1], f * v6[4]], [f * v6[5], f * v6[4], v6[2]]])


def _dgamma_principal(deps_p_open):
    """e1 - e2 - e3 of a plastic strain increment (OpenSees sign, engineering shear): compression positive,
    principal values by eigvalsh, sorted descending (PLAXIS / Schanz et al. 1999 Eq. 12)."""
    v = np.sort(np.linalg.eigvalsh(_tensor(-np.asarray(deps_p_open), True)))[::-1]
    return float(v[0] - v[1] - v[2])


def _sig6_2d(stress3, state):
    """PlaneStrain / SSPquad: the 3D stress (OpenSees sign) from the 3 components and the mean pressure p
    (state[0], compression positive): sig33 = -3 p - sig11 - sig22."""
    s11, s22, s12 = stress3
    return np.array([s11, s22, -3.0 * state[0] - s11 - s22, s12, 0.0, 0.0])


def _rel1(a, b):
    return abs(a - b) / max(abs(b), 1.0)


def _mobilisation_recomputed(p, stress, state):
    """The independent recomputation of `mobilisation` (declarations T6): q/q_f = state[2] / (M_c max(p_min, p + a));
    tau_rel from numpy principal stresses; phi_m = asin(min(1, tau_rel sin phi)); psi_m from the mirror's Rowe rule
    at the stress's (p, q, x) and the void ratio state[5]."""
    sig_c = -np.asarray(stress, dtype=float)
    qoq = state[2] / (p.M_c * max(p.p_min, state[0] + p.a_apex))
    ev = np.sort(np.linalg.eigvalsh(_tensor(sig_c, False)))
    s1, s3 = float(ev[2]), float(ev[0])
    tau = (s1 - s3) / (p.sin_phi * max(s1 + s3 + 2.0 * p.a_apex, 2.0 * p.p_min))
    phim = math.degrees(math.asin(min(1.0, tau * p.sin_phi)))
    pm, q, x, _, _, _ = hs.invariants_and_lode_grad(p, sig_c)
    _, _, k3, _, ths, _ = hs.lode_factors_and_derivs(p, x)
    sp, _, _ = hs._rowe_dilatancy(p, pm, q, state[5], k3, ths)
    return [qoq, tau, phim, math.degrees(math.asin(sp))]


# ================================================================================================ T1 census
_CENSUS = {
    "brick_hs": ("brick", _mat(0.5, ocr=2.0)),
    "brick_hss": ("brick", _mat(0.5, ocr=2.0, small=True)),
    "quadPE": ("quadPE", _mat(0.5, ocr=2.0)),
    "quadPS": ("quadPS", _mat(0.5, c=50.0, phi=30.0, psi=0.0, sig0=None)),
    "ssp": ("ssp", _mat(0.5, ocr=2.0, small=True)),
}


def _census_path(kind, k):
    return (0.0, 0.0, -5.0e-4 * k, 2.5e-4 * k, 0.0, 0.0) if kind == "brick" else (0.0, -5.0e-4 * k, 2.5e-4 * k)


@pytest.mark.parametrize("case", sorted(_CENSUS))
def test_census_widths_and_aliases(case):
    """T1: on every view (stdBrick 3D, quad PlaneStrain, quad PlaneStress condensed, SSPquad PlaneStrain with the
    bare token) the widths are exactly 6, 6, 3, 4, 3, 5, 1 (plasticStrainTensor and smallStrainHistory are 6 on the
    2D views too: eps^p_33 is not zero in plane strain), and every alias returns its canonical key's bits.
    Guards (pass before G17 too): plasticStrain / plasticShearStrain / gamma_p / gammap stay 1 wide and bit-equal
    to state[3]; OCR, peq, Eur and c are not answered."""
    kind, mat = _CENSUS[case]
    _fixed(kind, mat)
    for k in range(1, 4):
        assert _impose(kind, _census_path(kind, k)) == 0
    for key in SCALAR_GAMMA_P:
        v = _g(key, kind=kind)
        assert len(v) == 1 and _hex(v) == _hex(_g("state", kind=kind)[3:4]), (case, key, v)
    for key in NOT_ANSWERED:
        assert _g(key, kind=kind) == [], (case, key)
    for key, (width, aliases) in KEYS.items():
        v = _g(key, kind=kind)
        assert len(v) == width, (case, key, v)
        for a in aliases:
            assert _hex(_g(a, kind=kind)) == _hex(v), (case, key, a)


# ================================================================================================ T2 closed form
def _txc_rows(mat, n_load, du=-5.0e-4, n_un=0, du_un=2.0e-4, lateral=100.0):
    _triax(mat, lateral)
    keys = ("stress", "strain", "state", "plasticStrainTensor", "gamma_p", "regime", "mobilisation",
            "substepStats")
    rows = [{k: _g(k) for k in keys}]
    for du, n in ((du, n_load), (du_un, n_un)):
        for _ in range(n):
            assert _dc(du) == 0, (len(rows), du)
            rows.append({k: _g(k) for k in keys})
    return rows


def _closed_form_worst(rows, sig0, E, comps=range(6)):
    worst = 0.0
    for r in rows:
        ep = np.asarray(r["epsP"])
        assert ep.size == 6, ep
        ref = np.asarray(r["eps6"]) - _elastic_strain(np.asarray(r["sig6"]) - sig0, E)
        worst = max(worst, max(abs(ep[i] - ref[i]) for i in comps))
    return worst


def _brick_rows(rows):
    return [{"epsP": r["plasticStrainTensor"], "eps6": r["strain"], "sig6": r["stress"]} for r in rows]


@pytest.mark.parametrize("leg", ["txc_ocr5", "txc_ocr1", "oedometer", "planestrain"])
def test_closed_form_with_constant_moduli(leg):
    """T2: m = 0 (plain HS, constant moduli): eps^p == eps - C_e^-1 (sig - sig_0) exactly in exact arithmetic,
    <= 1e-12 absolute strain over every step and component (strains reach 8e-2). Legs: drained TXC OCR 5 (160 x
    5e-4 and 5 unloading steps; regimes 1, 2), drained TXC OCR 1 (60 steps; regime 4), the strain-driven NC
    oedometer to eps_zz = -2 % (regimes 3 / 4) and quad PlaneStrain (eps_yy -5e-4, eps_xx +2e-4 per step, 40 steps;
    sig33 from the mean pressure), whose |eps^p_33| > 1e-4 at the end is why the width is 6 on every view."""
    sig0 = np.array([-100.0, -100.0, -100.0, 0.0, 0.0, 0.0])
    if leg in ("txc_ocr5", "txc_ocr1"):
        n, n_un = (160, 5) if leg == "txc_ocr5" else (60, 0)
        rows = _txc_rows(_mat(0.0, ocr=5.0 if leg == "txc_ocr5" else 1.0), n, n_un=n_un)
        regimes = {r["regime"][0] for r in rows[1:]}
        assert ({1.0, 2.0} <= regimes) if leg == "txc_ocr5" else (4.0 in regimes), regimes
        data = _brick_rows(rows)
    elif leg == "oedometer":
        _fixed("brick", _mat(0.0, ocr=1.0))
        data, regimes = [], set()
        for k in range(1, 41):
            assert _impose("brick", (0.0, 0.0, -5.0e-4 * k, 0.0, 0.0, 0.0)) == 0
            regimes.add(_g("regime")[0])
            data.append({"epsP": _g("plasticStrainTensor"), "eps6": _g("strain"), "sig6": _g("stress")})
        assert regimes & {3.0, 4.0}, regimes
    else:
        _fixed("quadPE", _mat(0.0, ocr=1.0))
        data = []
        for k in range(1, 41):
            assert _impose("quadPE", (2.0e-4 * k, -5.0e-4 * k, 0.0)) == 0
            e3 = _g("strain")
            data.append({"epsP": _g("plasticStrainTensor"), "eps6": [e3[0], e3[1], 0.0, e3[2], 0.0, 0.0],
                         "sig6": _sig6_2d(_g("stress"), _g("state"))})
        assert abs(data[-1]["epsP"][2]) > 1.0e-4, data[-1]["epsP"]
    worst = _closed_form_worst(data, sig0, EUR)
    assert worst <= 1.0e-12, (leg, worst)
    assert max(abs(v) for v in data[-1]["epsP"]) > 1.0e-3, (leg, data[-1]["epsP"])


# ================================================================================================ T3 identity
def _identity_rows(rows, regimes=(1.0, 2.0)):
    out = []
    for a, b in zip(rows[:-1], rows[1:]):
        dg = b["gamma_p"][0] - a["gamma_p"][0]
        if b["regime"][0] not in regimes or not dg > 0.0:
            continue
        dep = np.asarray(b["plasticStrainTensor"]) - np.asarray(a["plasticStrainTensor"])
        out.append((dg, _dgamma_principal(dep)))
    return out


@pytest.mark.parametrize("leg", ["txc", "txe", "x0", "txc_substep"])
def test_gamma_p_is_the_principal_measure_of_the_tensor(leg):
    """T3: m = 0.5 (stress-dependent moduli, the incremental definition). Per plastic step (regime 1 or 2,
    d gamma_p > 0): |d gamma_p - (d e1 - d e2 - d e3)| <= 1e-10 max(|d gamma_p|, 1e-12) on the drained TXC (OCR 5),
    the drained TXE (axial extension, lateral 100 held) and the TXC with -substep 1e-6 -stiffStress p (some step
    with substepStats[0] > 1); <= 3e-4 |d gamma_p| on the strain-driven b = 0.5 (x = 0) constant-volume path, where
    the kernel's k1 smoothing (<= 2.52e-4, 8.6e-5 at x = 0) is the documented cause; x is reported."""
    if leg in ("txc", "txe", "txc_substep"):
        extra = ["-substep", 1.0e-6, "-stiffStress", "p"] if leg == "txc_substep" else []
        n = 60 if leg == "txe" else 160
        rows = _txc_rows(_mat(0.5, ocr=5.0, extra=extra), n, du=(5.0e-4 if leg == "txe" else -5.0e-4))
        if leg == "txc_substep":
            assert max(r["substepStats"][0] for r in rows) > 1, "no step was substepped"
        tol, x_seen = 1.0e-10, None
    else:
        p = hs.HSParams(E50, EOED, EUR, 0.5, 0.0, 42.0, 12.0, OCR=2.0, lode_shape="mc")
        _fixed("brick", _mat(0.5, ocr=2.0))
        rows = [{k: _g(k) for k in ("plasticStrainTensor", "gamma_p", "regime")}]
        x_seen = []
        for k in range(1, 61):
            assert _impose("brick", (5.0e-4 * k, 0.0, -5.0e-4 * k, 0.0, 0.0, 0.0)) == 0
            rows.append({k2: _g(k2) for k2 in ("plasticStrainTensor", "gamma_p", "regime")})
            x_seen.append(hs.invariants_and_lode_grad(p, -np.asarray(_g("stress")))[2])
        tol = 3.0e-4
    pairs = _identity_rows(rows)
    assert len(pairs) >= 10, (leg, len(pairs))
    worst = max(abs(dg - dp) / max(abs(dg), 1.0e-12) for dg, dp in pairs)
    assert worst <= tol, (leg, worst, x_seen and (min(x_seen), max(x_seen)))
    if x_seen is not None:
        assert max(abs(x) for x in x_seen) <= 1.0e-6, (min(x_seen), max(x_seen))


# ================================================================================================ T4 elastic steps
def test_elastic_steps_leave_the_tensor_bitwise():
    """T4: after yielding (drained TXC, OCR 5, 40 steps), 10 unload / reload steps inside the surface (regime 0
    asserted on each): eps^p float.hex identical to the last plastic step's. HSsmall from a K0 state with OCR 2
    (-sig03 60 60 100; gamma_p from the pre-state, so the shear surface is away), a gamma_xz cycle of amplitude
    1e-5 (regime 0 throughout): eps^p exactly 0."""
    _triax(_mat(0.5, ocr=5.0))
    for _ in range(40):
        assert _dc(-5.0e-4) == 0
    assert _g("regime")[0] in (1.0, 2.0)
    ep0 = _g("plasticStrainTensor")
    assert len(ep0) == 6 and max(abs(v) for v in ep0) > 1.0e-3, ep0
    for du in [2.0e-4] * 6 + [-2.0e-4] * 4:
        assert _dc(du) == 0
        assert _g("regime") == [0.0]
        assert _hex(_g("plasticStrainTensor")) == _hex(ep0)

    _fixed("brick", _mat(0.5, ocr=2.0, small=True, sig0=None, extra=["-sig03", 60.0, 60.0, 100.0]))
    cyc = [2.5e-6 * k for k in range(1, 5)] + [1.0e-5 - 2.5e-6 * k for k in range(1, 9)] + \
          [-1.0e-5 + 2.5e-6 * k for k in range(1, 5)]
    for g in cyc:
        assert _impose("brick", (0.0, 0.0, 0.0, 0.0, 0.0, g)) == 0
        assert _g("regime") == [0.0], g
        ep = _g("plasticStrainTensor")
        assert len(ep) == 6 and all(v == 0.0 for v in ep), (g, ep)


# ================================================================================================ T5 IMPL-EX
def test_implex_books_the_implicit_tensor():
    """T5: a 30-step strain-driven path into plasticity, -implex against no option, the same imposed strains: eps^p
    float.hex equal at every step (the committed state of -implex is the implicit return's; the accumulate call sits
    before the doTangent return), while `stress` (the extrapolated one under -implex) differs by more than 1e-6
    relative on at least one step (the test discriminates)."""
    deps = -np.array([5.0e-4, -1.5e-4, -1.0e-4, 6.0e-4, -2.0e-4, 1.5e-4])

    def run(extra):
        _fixed("brick", _mat(0.5, ocr=1.5, extra=extra))
        out = []
        for k in range(1, 31):
            assert _impose("brick", tuple(k * deps)) == 0
            out.append((_g("plasticStrainTensor"), _g("stress"), _g("regime")[0]))
        return out

    a, b = run([]), run(["-implex"])
    gap = 0.0
    for (ea, sa, ra), (eb, sb, _) in zip(a, b):
        assert len(ea) == 6 and _hex(ea) == _hex(eb), (ea, eb)
        gap = max(gap, float(np.max(np.abs(np.asarray(sa) - sb)) / max(np.max(np.abs(sa)), 1.0)))
    assert gap > 1.0e-6, gap
    assert {r for _, _, r in a} - {0.0}, "the path never yielded"
    assert max(abs(v) for v in a[-1][0]) > 1.0e-3


# ================================================================================================ T6 mobilisation
def _assert_mob_rows(p, rows, leg):
    for r in rows[1:]:
        mob = r["mobilisation"]
        assert len(mob) == 4, mob
        want = _mobilisation_recomputed(p, r["stress"], r["state"])
        for i in range(4):
            assert _rel1(mob[i], want[i]) <= 1.0e-10, (leg, i, mob, want)


@pytest.mark.parametrize("cphipsi", [(0.0, 42.0, 12.0), (10.0, 35.0, 5.0)])
def test_mobilisation_at_txc_failure(cphipsi):
    """T6: drained TXC to failure, -lodeShape mc: on the regime-2 steps |q/q_f - 1| <= 1e-9, |tau_rel - 1| <= 1e-9,
    |phi_m - phi| <= 1e-7 deg, |psi_m - psi| <= 1e-7 deg (Rowe gives psi_m = psi at phi_m = phi); every step equals
    the independent recomputation to 1e-10."""
    c, phi, psi = cphipsi
    p = hs.HSParams(E50, EOED, EUR, 0.5, c, phi, psi, OCR=5.0, lode_shape="mc")
    rows = _txc_rows(_mat(0.5, ocr=5.0, c=c, phi=phi, psi=psi), 200)
    _assert_mob_rows(p, rows, "txc")
    fail = [r["mobilisation"] for r in rows[1:] if r["regime"][0] == 2.0]
    assert len(fail) >= 10, len(fail)
    for q, t, pm, ps in fail:
        assert abs(q - 1.0) <= 1.0e-9 and abs(t - 1.0) <= 1.0e-9, (q, t)
        assert abs(pm - phi) <= 1.0e-7 and abs(ps - psi) <= 1.0e-7, (pm, ps)


def test_mobilisation_at_txe_failure_and_mn_between_the_meridians():
    """T6: drained TXE (mc): q/q_f and tau_rel within 1e-9 of 1 on the regime-2 steps; -lodeShape mn, strain-driven
    b = 0.5 (x = 0) constant-volume path with psi = 0 to failure: q/q_f within 1e-9 of 1 on the regime-2 steps and
    tau_rel >= 1 - 1e-9 (MN lies outside MC between the meridians; the value is reported); every step of both legs
    equals the independent recomputation to 1e-10."""
    p = hs.HSParams(E50, EOED, EUR, 0.5, 0.0, 42.0, 12.0, OCR=5.0, lode_shape="mc")
    rows = _txc_rows(_mat(0.5, ocr=5.0), 160, du=5.0e-4)     # failure from step 109 on (deck check, before build)
    _assert_mob_rows(p, rows, "txe")
    fail = [r["mobilisation"] for r in rows[1:] if r["regime"][0] == 2.0]
    assert len(fail) >= 5, len(fail)
    for q, t, _, _ in fail:
        assert abs(q - 1.0) <= 1.0e-9 and abs(t - 1.0) <= 1.0e-9, (q, t)

    pn = hs.HSParams(E50, EOED, EUR, 0.5, 0.0, 42.0, 0.0, OCR=2.0, lode_shape="mn")
    _fixed("brick", _mat(0.5, ocr=2.0, psi=0.0, lode="mn"))
    rows, fail = [None], []
    for k in range(1, 201):
        assert _impose("brick", (5.0e-4 * k, 0.0, -5.0e-4 * k, 0.0, 0.0, 0.0)) == 0
        r = {key: _g(key) for key in ("stress", "state", "regime", "mobilisation")}
        rows.append(r)
        if r["regime"][0] == 2.0:
            fail.append(r["mobilisation"])
            if len(fail) >= 10:
                break
    _assert_mob_rows(pn, rows, "mn_x0")
    assert len(fail) >= 10, len(fail)
    for q, t, _, _ in fail:
        assert abs(q - 1.0) <= 1.0e-9 and t >= 1.0 - 1.0e-9, (q, t)
    print("G17 T6 mn x = 0 failure: tauRel =", fail[-1][1])


# ================================================================================================ T7 capState
def test_cap_state():
    """T7: -sig0 100 -OCR 2 gives [p_eq, p_p, OCR_iso] = [100, 200, 2] (1e-12); NC isotropic compression (m = 0.5,
    c = 0 and c = 10): on the regime-3 steps |OCR_iso - 1| <= 1e-9, and every step equals the recomputation
    p_eq = sqrt(max(p_min, p + a)^2 + (q / alpha)^2) - a, OCR_iso = p_p / max(p_eq, p_min) to 1e-12 relative."""
    _fixed("brick", _mat(0.5, ocr=2.0))
    cs = _g("capState")
    assert len(cs) == 3 and abs(cs[0] - 100.0) <= 1.0e-12 and abs(cs[1] - 200.0) <= 1.0e-12, cs
    assert abs(cs[2] - 2.0) <= 1.0e-12 * 2.0, cs
    for c in (0.0, 10.0):
        _fixed("brick", _mat(0.5, ocr=1.0, c=c))
        sphi, cphi = math.sin(math.radians(42.0)), math.cos(math.radians(42.0))
        a, p_min = c * cphi / sphi, 1.0e-3 * 100.0
        n3 = 0
        for k in range(1, 21):
            assert _impose("brick", (-1.0e-4 * k, -1.0e-4 * k, -1.0e-4 * k, 0.0, 0.0, 0.0)) == 0
            cs, st, alpha = _g("capState"), _g("state"), _g("capParams")[0]
            p_eq = math.sqrt(max(p_min, st[0] + a) ** 2 + (st[1] / alpha) ** 2) - a
            want = [p_eq, st[4], st[4] / max(p_eq, p_min)]
            assert cs[1] == st[4], (cs, st)
            for i in range(3):
                assert abs(cs[i] - want[i]) <= 1.0e-12 * max(abs(want[i]), 1.0), (c, k, cs, want)
            if _g("regime")[0] == 3.0:
                n3 += 1
                assert abs(cs[2] - 1.0) <= 1.0e-9, (c, k, cs)
        assert n3 >= 10, (c, n3)


# ================================================================================================ T8 currentStiffness
def test_current_stiffness():
    """T8: plain HS m = 0 == [Eur_ref, Gur_ref x 4] exactly; drained TXC at sigma_3 = 150 (m = 0.5, -stiffStress
    sigma3, c = 0): Eur = Eur_ref (sigma_3 / p_ref)^m within 1e-12 relative, sigma_3 the minor principal stress of
    `stress`; HSsmall simple shear from the virgin state (gamma_xy <= 2.5e-4, below the 3.07e-4 cutoff): Gsec =
    G0 / (1 + 0.385 g / g07), Gtan = G0 / (1 + 0.385 g / g07)^2 within 1e-12 relative, G0 the response's own and
    g = gamma_xy of `strain`."""
    gur = EUR / (2.0 * (1.0 + NU))
    _triax(_mat(0.0, ocr=5.0))
    assert _dc(-5.0e-4) == 0
    assert _g("currentStiffness") == [EUR, gur, gur, gur, gur]

    _triax(_mat(0.5, ocr=5.0, sig0=150.0, extra=["-stiffStress", "sigma3"]), lateral=150.0)
    for _ in range(20):
        assert _dc(-5.0e-4) == 0
        cs = _g("currentStiffness")
        sig3 = float(np.min(np.linalg.eigvalsh(_tensor(-np.asarray(_g("stress")), False))))
        want = EUR * (sig3 / 100.0) ** 0.5
        assert abs(cs[0] - want) <= 1.0e-12 * want, (cs, want, sig3)
        assert cs[2] == cs[1] and cs[3] == cs[1] and cs[4] == cs[1], cs

    _fixed("brick", _mat(0.5, small=True))
    ch = 0.385 / SMALL[1]
    for k in range(1, 6):
        assert _impose("brick", (0.0, 0.0, 0.0, 5.0e-5 * k, 0.0, 0.0)) == 0
        cs, g = _g("currentStiffness"), _g("strain")[3]
        g0 = cs[2]
        sec, tan = g0 / (1.0 + ch * g), g0 / (1.0 + ch * g) ** 2
        assert abs(cs[3] - sec) <= 1.0e-12 * sec and abs(cs[4] - tan) <= 1.0e-12 * tan, (k, cs, sec, tan)
        assert cs[1] < cs[4] < cs[3] < cs[2], cs


# ================================================================================================ T9 history
def _dev_open(eps6):
    ev = (eps6[0] + eps6[1] + eps6[2]) / 3.0
    return np.array([eps6[0] - ev, eps6[1] - ev, eps6[2] - ev, 0.5 * eps6[3], 0.5 * eps6[4], 0.5 * eps6[5]])


def _gam_hist(H):
    return math.sqrt(2.0 * (H[0] ** 2 + H[1] ** 2 + H[2] ** 2 + 2.0 * (H[3] ** 2 + H[4] ** 2 + H[5] ** 2)))


def test_small_strain_history():
    """T9: HSsmall, all-fixed cube, simple shear 5 x 1e-4: H (tensor components, OpenSees sign) == dev(eps) within
    1e-15, gammaHist == sqrt(2 H:H) == gammaHistMax, virgin 1; one reversal step and three more: virgin 0 and H ==
    dev(eps - eps_reversal) within 1e-15. Plain HS: H = 0, [0, 0, 1]. After resetSmallStrain, and at a stage 0 -> 1
    flip before any stage-1 step (after stage-0 shear): H = 0, [0, 0, 1], and eps^p = 0 at the flip."""
    _fixed("brick", _mat(0.5, small=True))
    for k in range(1, 6):
        assert _impose("brick", (0.0, 0.0, 0.0, 1.0e-4 * k, 0.0, 0.0)) == 0
        H, S = _g("smallStrainHistory"), _g("smallStrainState")
        assert len(H) == 6 and len(S) == 3, (H, S)
        assert float(np.max(np.abs(np.asarray(H) - _dev_open(_g("strain"))))) <= 1.0e-15, (k, H)
        assert abs(S[0] - _gam_hist(H)) <= 1.0e-15 and abs(S[0] - S[1]) <= 1.0e-15 and S[2] == 1.0, (k, S)
    eps_t = np.asarray(_g("strain"))
    for k in range(1, 5):
        assert _impose("brick", (0.0, 0.0, 0.0, 5.0e-4 - 1.0e-4 * k, 0.0, 0.0)) == 0
        H, S = _g("smallStrainHistory"), _g("smallStrainState")
        assert S[2] == 0.0, (k, S)
        assert float(np.max(np.abs(np.asarray(H) - _dev_open(np.asarray(_g("strain")) - eps_t)))) <= 1.0e-15, (k, H)
        assert abs(S[0] - _gam_hist(H)) <= 1.0e-15, (k, S)
    ops.parameter(30, "element", 1, "material", 1, "resetSmallStrain")
    ops.updateParameter(30, 1.0)
    assert _g("smallStrainHistory") == [0.0] * 6 and _g("smallStrainState") == [0.0, 0.0, 1.0]

    _fixed("brick", _mat(0.5))
    for k in range(1, 4):
        assert _impose("brick", (0.0, 0.0, 0.0, 2.0e-4 * k, 0.0, 0.0)) == 0
    assert _g("smallStrainHistory") == [0.0] * 6 and _g("smallStrainState") == [0.0, 0.0, 1.0]

    _fixed("brick", _mat(0.5, small=True, extra=["-stage", 0]))
    for k in range(1, 4):
        assert _impose("brick", (0.0, 0.0, -1.0e-4 * k, 2.0e-4 * k, 0.0, 0.0)) == 0
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    assert _g("smallStrainHistory") == [0.0] * 6 and _g("smallStrainState") == [0.0, 0.0, 1.0]
    assert _g("plasticStrainTensor") == [0.0] * 6


# ================================================================================================ T10 wire
_KEY_LIST = list(KEYS)
_GENERAL = -np.array([5.0e-4, -1.5e-4, -1.0e-4, 6.0e-4, -2.0e-4, 1.5e-4])


def _snap():
    return [_hex(_g(k)) for k in _KEY_LIST]


_H_WIRE_DRIFT = ("pre-existing, traced (wave-c/G17/declarations_after.md addendum B): the live HSsmall H is asymmetric "
                 "at round-off (H_new[i][j] and H_new[j][i] are summed in different orders) and the wire sends its upper "
                 "triangle, symmetrised in recvSelf, so a restored HSsmall run drifts at round-off (stress 5.7e-14 from "
                 "step 8; the same on the build before G17). Strict: an XPASS fails once the wire carries the full H.")


@pytest.mark.parametrize("small", [pytest.param(True, id="hssmall", marks=pytest.mark.xfail(strict=True,
                                                                                         reason=_H_WIRE_DRIFT)),
                                   pytest.param(False, id="hs")])
def test_restore_continues_bit_for_bit(small):
    """T10 (b): mn, OCR 1.2, a 12-step general 3D strain path, saved after step 6, wiped, restored into a skeleton,
    steps 7-12: the seven keys and `stress` float.hex equal to the uninterrupted run at every step (strain-driven, so
    the rebuilt tangent does not enter); the tensor is not zero at step 6 (the test discriminates). The HSsmall leg (the
    declared one) misses by round-off for a pre-existing reason (_H_WIRE_DRIFT); the plain-HS leg (declared after that
    miss, before its own run) has no small-strain history on the path."""
    mat = _mat(0.5, ocr=1.2, small=small, lode="mn")
    path = [tuple(k * _GENERAL) for k in range(1, 13)]

    def snap():
        return _snap() + [_hex(_g("stress"))]

    _fixed("brick", mat)
    full = []
    for e in path:
        assert _impose("brick", e) == 0
        full.append(snap())
    assert [len(v) for v in full[-1][:-1]] == [KEYS[k][0] for k in _KEY_LIST]
    assert max(abs(float.fromhex(v)) for v in full[5][0]) > 1.0e-4, full[5][0]
    with tempfile.TemporaryDirectory(prefix="ladruno_g17_", ignore_cleanup_errors=True) as td:
        db = os.path.join(td, "g17")
        _fixed("brick", mat)
        for e in path[:6]:
            assert _impose("brick", e) == 0
        try:
            ops.database("File", db)
        except Exception as exc:  # noqa: BLE001 - build without FE_Datastore
            pytest.skip(f"database() unsupported in this build: {exc}")
        ops.save(1)
        ops.wipe()
        _fixed("brick", mat)                       # the skeleton, never loaded
        ops.database("File", db)
        ops.restore(1)
        rest = []
        for e in path[6:]:
            assert _impose("brick", e) == 0
            rest.append(snap())
        ops.wipe()                                 # release the FE_Datastore file handles
    for k, (a, b) in enumerate(zip(full[6:], rest), 7):
        assert a == b, (k, a, b)


def _v84_deck():
    """The model of tests/data/wp293_hs_v84_db (its README): written by b3119501c, 84 doubles."""
    _triax(["LadrunoHS", 1, 35000.0, 35000.0, 105000.0, 0.5, 0.0, 42.0, 12.0, "-sig0", 100.0, "-OCR", 5.0])
    ops.integrator("DisplacementControl", 5, 3, -5.0e-4)
    ops.analysis("Static")


def test_v84_database_fails_closed(tmp_path, capfd):
    """T10 (c): the 84-double database written before G17 (tests/data/wp293_hs_v84_db) is refused by the 90-double
    wire: FileDatastore keys vectors by size, LadrunoHS::recvSelf reports it and `restore` raises. Before G17 that
    build restored it bit for bit. Copied first: a refused restore leaves an empty vector file behind."""
    for f in os.listdir(_V84):
        if f.startswith("db."):
            shutil.copy(os.path.join(_V84, f), str(tmp_path / f))
    _v84_deck()
    try:
        ops.database("File", str(tmp_path / "db"))
    except Exception as exc:  # noqa: BLE001 - build without FE_Datastore
        pytest.skip(f"database() unsupported in this build: {exc}")
    capfd.readouterr()
    with pytest.raises(Exception):
        ops.restore(1)
    ops.wipe()
    assert "LadrunoHS::recvSelf - failed to recv vector" in capfd.readouterr().err


# ================================================================================================ T11 views, threads
@pytest.mark.parametrize("view", ["quadPS", "ssp"])
def test_closed_form_on_the_2d_views(view):
    """T11: m = 0 closed form <= 1e-12 absolute through getCopy(type): quad PlaneStress (c = 50 from the stress-free
    state; components 11, 22, 12 with sig33 = 0, the condensed eps33 is not reported) and SSPquad PlaneStrain (the
    bare token; all 6 components, sig33 from the mean pressure)."""
    if view == "quadPS":
        E = 90000.0
        _fixed("quadPS", ["LadrunoHS", 1, 30000.0, 30000.0, E, 0.0, 50.0, 30.0, 0.0, "-lodeShape", "mc"])
        sig0, comps = np.zeros(6), (0, 1, 3)
        path = [(5.0e-5 * k, -2.5e-4 * k, 0.0) for k in range(1, 41)]
    else:
        E = EUR
        _fixed("ssp", _mat(0.0, ocr=1.0))
        sig0, comps = np.array([-100.0, -100.0, -100.0, 0.0, 0.0, 0.0]), range(6)
        path = [(2.0e-4 * k, -5.0e-4 * k, 1.0e-4 * k) for k in range(1, 41)]
    data, regimes = [], set()
    for e in path:
        assert _impose(view, e) == 0, e
        s3, e3 = _g("stress", kind=view), _g("strain", kind=view)
        sig6 = np.array([s3[0], s3[1], 0.0, s3[2], 0.0, 0.0]) if view == "quadPS" else \
            _sig6_2d(s3, _g("state", kind=view))
        data.append({"epsP": _g("plasticStrainTensor", kind=view), "eps6": [e3[0], e3[1], 0.0, e3[2], 0.0, 0.0],
                     "sig6": sig6})
        regimes.add(_g("regime", kind=view)[0])
    assert regimes - {0.0}, regimes
    worst = _closed_form_worst(data, sig0, E, comps)
    assert worst <= 1.0e-12, (view, worst, regimes)
    assert max(abs(v) for v in data[-1]["epsP"]) > 1.0e-3, data[-1]["epsP"]


_THREAD_CHILD = r'''
import json, random, sys
sys.path.insert(0, sys.argv[1])
sys.path.insert(0, sys.argv[2])
from _testbed import ops
cfg = json.loads(sys.argv[3])
mat, nthreads, keys = cfg["mat"], cfg["threads"], cfg["keys"]
GAMMA, Q_SUR, NG = 18.0, 20.0, 8
W, H, B, DS = 6.0, 3.0, 1.0, 2.0e-4
NX, NY, NZ, D = 8, 3, 4, 1.0
ops.wipe()
ops.model("basic", "-ndm", 3, "-ndf", 3)
dx, dy, dz = W / NX, D / NY, H / NZ
nid = lambda i, j, k: 1 + i + (NX + 1) * (j + (NY + 1) * k)
for k in range(NZ + 1):
    for j in range(NY + 1):
        for i in range(NX + 1):
            ops.node(nid(i, j, k), -0.5 * W + i * dx, j * dy, -H + k * dz)
ops.nDMaterial(mat[0], 1, *mat[1:])
cells = [(i, j, k) for k in range(NZ) for j in range(NY) for i in range(NX)]
order = list(range(len(cells)))
random.Random(258).shuffle(order)
for tag0, c in enumerate(order):
    i, j, k = cells[c]
    ops.element("stdBrick", tag0 + 1, nid(i, j, k), nid(i + 1, j, k), nid(i + 1, j + 1, k), nid(i, j + 1, k),
                nid(i, j, k + 1), nid(i + 1, j, k + 1), nid(i + 1, j + 1, k + 1), nid(i, j + 1, k + 1), 1)
for k in range(NZ + 1):
    for j in range(NY + 1):
        for i in range(NX + 1):
            n = nid(i, j, k)
            if k == 0:
                ops.fix(n, 1, 1, 1)
            else:
                ops.fix(n, 1 if i in (0, NX) else 0, 1 if j in (0, NY) else 0, 0)
ops.timeSeries("Linear", 1)
ops.pattern("Plain", 1, 1)
fz = GAMMA * dx * dy * dz / 8.0
for (i, j, k) in cells:
    for a in (i, i + 1):
        for b in (j, j + 1):
            for c in (k, k + 1):
                ops.load(nid(a, b, c), 0.0, 0.0, -fz)
for j in range(NY + 1):
    wy = dy if 0 < j < NY else 0.5 * dy
    for i in range(NX + 1):
        wx = dx if 0 < i < NX else 0.5 * dx
        ops.load(nid(i, j, NZ), 0.0, 0.0, -Q_SUR * wx * wy)
foot = [nid(i, j, NZ) for j in range(NY + 1) for i in range(NX + 1) if abs(-0.5 * W + i * dx) <= 0.5 * B + 1e-9]
master = nid(NX // 2, 0, NZ)
ops.ladrunoThreads(nthreads)
ops.constraints("Transformation")
ops.numberer("RCM")
ops.system("BandGeneral")
ops.test("NormDispIncr", 1.0e-8, 60, 0)
ops.algorithm("Newton")
ops.integrator("LoadControl", 1.0 / NG)
ops.analysis("Static")
ops.updateMaterialStage("-material", 1, "-stage", 0)
rcs = [ops.analyze(1) for _ in range(NG)]
ops.loadConst("-time", 0.0)
ops.updateMaterialStage("-material", 1, "-stage", 1)
ops.timeSeries("Linear", 2)
ops.pattern("Plain", 2, 2)
for n in foot:
    if n != master:
        ops.equalDOF(master, n, 3)
ops.load(master, 0.0, 0.0, -1.0)
ops.test("FixedNumIter", 12, 0)
ops.integrator("DisplacementControl", master, 3, -DS)
push = [ops.analyze(1) for _ in range(6)]
resp = {k: [[float(x).hex() for x in ops.eleResponse(e, "material", 1, k)] for e in range(1, len(cells) + 1)]
        for k in keys}
ops.ladrunoThreads(1)
print("RESULT " + json.dumps({"build": ops.ladrunoBuild(), "gravity": rcs, "push": push, "resp": resp}))
'''


def _openmp_threads():
    """Hardware threads of the OpenMP build (0: unknown), -1 if the binary has no OpenMP (test_wp258's probe)."""
    code, out = run_python_script("import sys; sys.path.insert(0, %r)\nimport opensees as ops\n"
                                  "print('LADRUNO_PROBE_HW', ops.ladrunoThreads(1 << 20))\n" % _DIST_BIN)
    if "built WITHOUT LADRUNO_OPENMP" in out:
        return -1
    for line in out.splitlines():
        if code == 0 and line.startswith("LADRUNO_PROBE_HW"):
            try:
                return int(line.split()[1])
            except (IndexError, ValueError):
                return 0
    return 0


def test_threads_equal_serial():
    """T11: 4 threads == 1 thread, float.hex, for the seven keys at Gauss point 1 of every element of the WP-258 3D
    footing (LadrunoHS, the "hs" row: stage-0 gravity, the flip, 6 FixedNumIter pushes); the element update loop
    announced itself THREADED on 4 threads; widths as the census, and the push yielded (some eps^p != 0)."""
    hw = _openmp_threads()
    if hw < 0:
        pytest.skip("binary built with LADRUNO_OPENMP=OFF")
    if 0 < hw < 4:
        pytest.skip("fewer than 4 hardware threads")
    hs_args = ["LadrunoHS", 35000.0, 35000.0, 105000.0, 0.5, 10.0, 38.0, 8.0, "-nu", 0.2, "-pref", 100.0,
               "-Rf", 0.9, "-OCR", 1.5, "-stage", 0]
    runs = {}
    for n in (1, 4):
        cfg = {"mat": hs_args, "threads": n, "keys": _KEY_LIST}
        code, out = run_python_script(_THREAD_CHILD, argv=[_DIST_BIN, HERE, json.dumps(cfg)], timeout=600)
        assert code == 0, out[-3000:]
        res = [ln for ln in out.splitlines() if ln.startswith("RESULT ")]
        assert res, out[-3000:]
        runs[n] = (json.loads(res[-1][len("RESULT "):]), out)
    a, b = runs[1][0], runs[4][0]
    assert a["build"] == b["build"] and all(r == 0 for r in a["gravity"]), a["gravity"]
    assert "element update loop THREADED on 4 threads" in runs[4][1], runs[4][1][-3000:]
    for k in _KEY_LIST:
        assert all(len(v) == KEYS[k][0] for v in a["resp"][k]), k
        assert a["resp"][k] == b["resp"][k], k
    assert max(abs(float.fromhex(x)) for v in a["resp"]["plasticStrainTensor"] for x in v) > 0.0


# ================================================================================================ cohesion, Tcl
def test_cohesion_is_the_value_in_use():
    """cohesion (id 26, G13-Q5 (a)) = the c the point uses: the input, a runtime `c` update, then Msf F = 2 (c / F):
    float.hex equal to the value set, at every Gauss point."""
    _fixed("brick", _mat(0.5, ocr=2.0, c=10.0))
    assert _impose("brick", (0.0, 0.0, -2.0e-4, 1.0e-4, 0.0, 0.0)) == 0
    for want, upd in ((10.0, None), (12.0, (1, "c", 12.0)), (6.0, (2, "Msf", 2.0))):
        if upd is not None:
            ops.parameter(upd[0], "element", 1, upd[1])
            ops.updateParameter(upd[0], upd[2])
        for gp in range(1, 9):
            assert _hex(_g("cohesion", gp=gp)) == [want.hex()], (want, gp, _g("cohesion", gp=gp))


_TCL = r'''
model basic -ndm 2 -ndf 2
nDMaterial LadrunoHS 1 35000.0 35000.0 105000.0 0.5 0.0 42.0 12.0 -sig0 100.0 -OCR 2.0
node 1 0.0 0.0
node 2 1.0 0.0
node 3 1.0 1.0
node 4 0.0 1.0
fix 1 1 1
fix 2 1 1
fix 3 1 1
fix 4 1 1
element quad 1 1 2 3 4 1.0 PlaneStrain 1
system FullGeneral
numberer Plain
constraints Plain
test NormDispIncr 1e-12 20 0
algorithm Newton
integrator LoadControl 1.0
analysis Static
for {set k 1} {$k <= 10} {incr k} {
  setNodeDisp 3 1 [expr 2.0e-4*$k] -commit
  setNodeDisp 2 1 [expr 2.0e-4*$k] -commit
  setNodeDisp 3 2 [expr -5.0e-4*$k] -commit
  setNodeDisp 4 2 [expr -5.0e-4*$k] -commit
  analyze 1
}
puts "EPSP [eleResponse 1 material 1 plasticStrainTensor]"
puts "MOB [eleResponse 1 material 1 mobilisation]"
wipe
'''


@pytest.mark.skipif(not os.path.exists(_EXE), reason="classic OpenSees exe not built")
def test_tcl_reads_the_tensor(tmp_path):
    """Tcl (OPS_LadrunoHS, one parser): eleResponse plasticStrainTensor returns 6 numbers, mobilisation 4."""
    path = str(tmp_path / "g17.tcl")
    with open(path, "w") as f:
        f.write(_TCL)
    p = subprocess.run([_EXE, path], capture_output=True, text=True, timeout=600, cwd=str(tmp_path), check=False,
                       env=dict(os.environ, LADRUNO_OPENSEES_QUIET="1"), stdin=subprocess.DEVNULL,
                       encoding="utf-8", errors="replace")
    out = p.stdout + p.stderr
    assert p.returncode == 0, out[-3000:]
    rows = {ln.split()[0]: ln.split()[1:] for ln in out.splitlines() if ln.startswith(("EPSP", "MOB"))}
    assert len(rows.get("EPSP", [])) == 6 and len(rows.get("MOB", [])) == 4, out[-3000:]
    assert max(abs(float(v)) for v in rows["EPSP"]) > 1.0e-4, rows
