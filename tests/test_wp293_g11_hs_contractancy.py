"""WP-293 G11 -- contractant shear dilatancy as an option: `-contractancy off|psi|liDafalias`.

Gap G11 of the LadrunoHS gap assessment (validation repo `validation/gap-assessment/GAPS.md`): neither LadrunoHS nor
LadrunoHSSmall contracts under shear. mobilised_sin_psi returned 0 wherever Rowe is <= 0 and finalize refused psi < 0.
Measured on b3119501c (scratch wave-c/G11, criteria declared before the runs): psi -5 refused on both classes, the
option unknown, `updateParameter psi -5` refused; along a drained TXC the observed rate s_obs = -d eps_v^p / d gamma^p
is 0 to 8e-14 below phi_cv (sets B1 phi 30 psi 0, B2 phi 32 psi 2).

What changed (owner questions decided by the spec's recommendations: both modes, liDafalias on both classes, M = M_cv,
refusal at kappa = 0.25 plus fail-closed guards, the cap recalibrated with the contractant rule, the onset ramp, psi < 0
refused with liDafalias):
  * `psi`: PLAXIS HS Eq. 6.12's psi <= 0 branch. psi in [-89, phi] accepted; for psi < 0, sin psi_m = 0 below 3/4 sin
    phi, the existing C0 ramp over 0.05 sin phi, then sin psi (regimes 2 and 5 use the constant sin psi as before). For
    psi >= 0 it is the default rule.
  * `liDafalias`: PLAXIS HSsmall Eq. 7.18 (simplified Li & Dafalias) below phi_cv, written in s = sin phi_m (the kernel's
    apex-shifted value): v = min(0, max(Rowe_raw, LD)), LD = 0.1 (eta - M_cv (eta r / M_cv)^(1/15)), eta = max(6 s /
    (3 - s), eta_K0), r = Rf (1 - sin phi) / sin phi * s / (1 - s); linear onset ramp below s_r = 0.05 sin phi. Above
    phi_cv the default rule. Needs psi >= 0.
  * HSParams::contractancy_admissible (NOT in finalize, which runs per Gauss-point copy): a 21 x 100 (Lode x, s) grid of
    the shear+cap corner quantity D4 = 1 + c_gam k_cap sin psi_m and, for psi < 0, the failure-line D2; D_min < 0.25
    is refused at parse, runtime update, Msf and recvSelf. Fail-closed runtime guards at kappa / 2 in the regime-2 and
    corner solvers. recvSelf honours finalize's verdict (before, it was ignored).
  * Wire: slot 30 bits 10-11 (0 off, 1 psi, 2 liDafalias; 3 refused), kSlot30KnownBits 0x3FF -> 0xFFF; 84 doubles.

Bars (scratch wave-c/G11/declarations_after.md, fixed before the first after run): the definition gate 1e-9 abs; the
oracle parity test_ladruno_hs_material.py's bars (rtol 1e-11 / atol 1e-10); every identity (wire, default, Msf 1) hex.
"""
import math
import os
import shutil
import struct
import subprocess
import sys
import tempfile

import numpy as np
import pytest
from _testbed import ops

sys.path.insert(0, os.path.dirname(__file__))
import ladruno_hs_reference as ref  # noqa: E402

pytestmark = [pytest.mark.zone_a]

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, os.pardir))
_DIST_BIN = os.environ.get("LADRUNO_DIST_BIN") or os.path.join(REPO, "dist", "bin")
_EXE = os.environ.get("LADRUNO_TCL_EXE") or os.path.join(_DIST_BIN, "OpenSees.exe" if os.name == "nt" else "OpenSees")
_HAVE_EXE = os.path.exists(_EXE)

CUBE = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
KAPPA = 0.25                 # HSParams::kContractKappa
RAMP = 0.05                  # HSParams::kPsiRampFrac


# ------------------------------------------------------------------------------------------------ the closed form
def rule(mode, s, phi, psi, K0, Rf):
    """sin psi_m at s = sin phi_m: an independent transcription of the G11 spec (sec. 2.2), not the oracle."""
    sphi, spsi = math.sin(math.radians(phi)), math.sin(math.radians(psi))
    scv = max(0.0, (sphi - spsi) / (1.0 - sphi * spsi))
    st, d = 0.75 * sphi, RAMP * sphi

    def off(s):
        if spsi <= 0.0 or s < st:
            return 0.0
        rowe = (s - scv) / (1.0 - s * scv)
        if rowe <= 0.0:
            return 0.0
        return rowe * (s - st) / d if s < st + d else rowe

    if mode == "psi" and spsi < 0.0:
        if s < st:
            return 0.0
        return spsi * (s - st) / d if s < st + d else spsi
    if mode == "liDafalias" and s < scv:
        M = 6.0 * scv / (3.0 - scv)
        eta_k0 = 3.0 * (1.0 - K0) / (1.0 + 2.0 * K0)
        kr = Rf * (1.0 - sphi) / sphi

        def v(s):
            eta = max(6.0 * s / (3.0 - s), eta_k0)
            r = kr * s / (1.0 - s)
            ld = 0.1 * (eta - M * (eta * r / M) ** (1.0 / 15.0))
            return min(0.0, max((s - scv) / (1.0 - s * scv), ld))

        sr = RAMP * sphi
        return v(sr) * s / sr if s < sr else v(s)
    return off(s)


# ------------------------------------------------------------------------------------------------ drivers
def _accepts(mat):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    try:
        ops.nDMaterial(*mat)
    except Exception:  # noqa: BLE001 - OpenSeesError: the parser refused
        ops.wipe()
        return False
    ops.wipe()
    return True


def _cube(mat):
    """One stdBrick unit cube, every DOF prescribed (setNodeDisp -commit): a pure material driver."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for i, xyz in enumerate(CUBE, 1):
        ops.node(i, *map(float, xyz))
        ops.fix(i, 1, 1, 1)
    ops.nDMaterial(*mat)
    ops.element("stdBrick", 1, *range(1, 9), mat[1])
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-10, 20, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")


def _impose(eps_comp):
    """Impose a kernel-convention (compression positive, engineering shear) strain on the cube."""
    exx, eyy, ezz, gxy, gyz, gxz = [-float(v) for v in eps_comp]
    for i, (x, y, z) in enumerate(CUBE, 1):
        ops.setNodeDisp(i, 1, exx * x + 0.5 * gxy * y + 0.5 * gxz * z, "-commit")
        ops.setNodeDisp(i, 2, 0.5 * gxy * x + eyy * y + 0.5 * gyz * z, "-commit")
        ops.setNodeDisp(i, 3, 0.5 * gxz * x + 0.5 * gyz * y + ezz * z, "-commit")
    return ops.analyze(1)


def _r(name, ele=1, gp=1):
    return [float(v) for v in ops.eleResponse(ele, "material", gp, name)]


def _hex(v):
    return [float(x).hex() for x in v]


_KEYS = ("stress", "strain", "tangent", "gamma_p", "regime")


def _snap():
    return {k: _r(k) for k in _KEYS}


def _drained(mat, n, eps_end, extension=False):
    """Drained triaxial on one stdBrick (test_ladruno_hs_material.py's CIDC rig): lateral 100 kPa held by constant
    loads, axial displacement control (compression, or extension at constant lateral stress). Returns per step the
    material's stress, strain (OpenSees signs) and gamma_p at Gauss point 1.

    With -lodeShape mn this rig loses its global tangent at the step that crosses the failure line (the axial Schur
    complement is exactly 0 there: a singular FullGeneral factorization at steps 287-319 of 500; the build before G11
    fails at the same steps with the default rule: pre-existing, wave-c/G11 declarations_after.md amendment 2). On
    Ubuntu (gcc) the mc rig meets the same singular Schur complement at the failure line too: Zone-A run 48932048125,
    test_psi_mode_rate_in_the_binary[mc], step 403, s_end = 0.4999999999999284 (sin 30 = 0.5; analyze -2, singular
    FullGenLinLapackSolver); on Windows the mc path completes. Owner decision Z2 (2026-12-12): a path ends at the first
    failed analyze, under mc or mn, only if the last committed point is within 1e-3 of the failure line in s; any
    other failure fails."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for i, xyz in enumerate(CUBE, 1):
        ops.node(i, *map(float, xyz))
    ops.fix(1, 1, 1, 1)
    ops.fix(2, 0, 1, 1)
    ops.fix(3, 0, 0, 1)
    ops.fix(4, 1, 0, 1)
    ops.fix(5, 1, 1, 0)
    ops.fix(6, 0, 1, 0)
    ops.fix(8, 1, 0, 0)
    for nd in (3, 6, 7):
        ops.equalDOF(2, nd, 1)
    for nd in (3, 7, 8):
        ops.equalDOF(4, nd, 2)
    for nd in (6, 7, 8):
        ops.equalDOF(5, nd, 3)
    ops.nDMaterial(*mat)
    ops.element("stdBrick", 1, *range(1, 9), mat[1])
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, -100.0, 0.0, 0.0)
    ops.load(4, 0.0, -100.0, 0.0)
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    ops.load(5, 0.0, 0.0, -1.0)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-10, 40, 0)
    ops.algorithm("Newton")
    ops.integrator("DisplacementControl", 5, 3, (1.0 if extension else -1.0) * eps_end / n)
    ops.analysis("Static")
    rows = [(np.array(_r("stress")), np.array(_r("strain")), _r("gamma_p")[0])]
    sphi = math.sin(math.radians(float(mat[7])))
    for k in range(n):
        if ops.analyze(1) != 0:
            c = -rows[-1][0][:3]
            s_end = (max(c) - min(c)) / (max(c) + min(c))
            assert s_end >= sphi - 1.0e-3, (mat, k, s_end)
            break
        rows.append((np.array(_r("stress")), np.array(_r("strain")), _r("gamma_p")[0]))
    ops.wipe()
    return rows


def _observed_rates(rows, Eur, nu, m, pref=100.0):
    """Per plastic step (dgamma_p > 1e-10): (s_phim at the step end, s_obs = -(deps_v - dp / Ke_n) / dgamma_p), with
    Ke_n = Kurref (sigma3_n / pref)^m at the committed stress (c = 0, axisymmetric: sigma3 = the smallest diagonal
    compression). Compression positive."""
    kur = Eur / (3.0 * (1.0 - 2.0 * nu))
    out = []
    for (s0, e0, g0), (s1, e1, g1) in zip(rows, rows[1:]):
        dg = g1 - g0
        if not dg > 1.0e-10:
            continue
        c0, c1 = -s0[:3], -s1[:3]
        ke = kur * (min(c0) / pref) ** m
        dp = c1.mean() - c0.mean()
        dev = -(e1[:3].sum() - e0[:3].sum())
        s_end = (max(c1) - min(c1)) / (max(c1) + min(c1))
        out.append((s_end, -(dev - dp / ke) / dg))
    return out


# ------------------------------------------------------------------------------------------------ material decks
def _hs(phi, psi, mode=None, tag=1, cmd="LadrunoHS", extra=(), E=(20000.0, 20000.0, 60000.0), m=0.5, c=0.0,
        nu=0.2, Rf=0.9):
    a = [cmd, tag, E[0], E[1], E[2], m, c, phi, psi]
    if cmd == "LadrunoHSSmall":
        a += [3.0 * E[2] / (2.0 * (1.0 + nu)), 1.0e-4]
    a += ["-nu", nu, "-pref", 100.0, "-Rf", Rf]
    if mode is not None:
        a += ["-contractancy", mode]
    return a + list(extra)


TILL = dict(E=(15460.0 * 1.1 / 2.0, 6150.0, 25750.0), m=0.7, c=6.0, nu=0.29, Rf=0.9)   # alpha_cap 0.5156


def _till(psi, mode="psi", tag=1, extra=()):
    return _hs(28.0, psi, mode, tag=tag, extra=["-K0nc", 0.8, *extra], **TILL)


# ------------------------------------------------------------------------------------------------ T1 parser
_PARSE_CASES = [
    # (name, material args, accepted)
    ("psi_mode_hs", _hs(30.0, -2.0, "psi"), True),
    ("psi_mode_hssmall", _hs(30.0, -2.0, "psi", cmd="LadrunoHSSmall"), True),
    ("ld_psi0", _hs(30.0, 0.0, "liDafalias"), True),
    ("ld_psi5", _hs(30.0, 5.0, "liDafalias"), True),
    ("ld_hssmall", _hs(30.0, 5.0, "liDafalias", cmd="LadrunoHSSmall"), True),
    ("ld_alias_dash", _hs(30.0, 5.0, "li-dafalias"), True),
    ("ld_alias_LD", _hs(30.0, 5.0, "LD"), True),
    ("off", _hs(30.0, 5.0, "off"), True),
    ("none", _hs(30.0, 5.0, "none"), True),
    ("psi_mode_psi_positive", _hs(30.0, 5.0, "psi"), True),
    ("negative_psi_no_option", _hs(30.0, -2.0), False),
    ("negative_psi_off", _hs(30.0, -2.0, "off"), False),
    ("ld_negative_psi", _hs(30.0, -2.0, "liDafalias"), False),
    ("missing_value", _hs(30.0, 5.0) + ["-contractancy"], False),
    ("unknown_value", _hs(30.0, 5.0, "rowe"), False),
]


@pytest.mark.parametrize("name,mat,accepted", _PARSE_CASES, ids=[c[0] for c in _PARSE_CASES])
def test_contractancy_parser(name, mat, accepted, capfd):
    """T1: the accepted spellings on both classes; psi < 0 needs `-contractancy psi`; liDafalias needs psi >= 0; a
    missing or unknown value is refused. Every refusal line names -contractancy."""
    capfd.readouterr()
    assert _accepts(mat) is accepted, name
    err = capfd.readouterr().err
    if not accepted:
        assert "-contractancy" in err, (name, err)


# ------------------------------------------------------------------------------------------------ T2 definition gate
def _gate(rates, mode, phi, psi, K0, label):
    worst = 0.0
    for s_end, s_obs in rates:
        want = rule(mode, s_end, phi, psi, K0, 0.9)
        worst = max(worst, abs(s_obs - want))
    assert worst <= 1.0e-9, (label, worst)
    return worst


@pytest.mark.parametrize("lode", ["mc", "mn"])
@pytest.mark.parametrize("phi,psi", [(30.0, 0.0), (32.0, 2.0)], ids=["B1", "B2"])
def test_liDafalias_rate_in_the_binary(phi, psi, lode):
    """T2 (liDafalias): drained TXC from -sig0 100 -OCR 5 (sigma3 = pref, the cap elastic), 500 steps to 10 %. The
    observed plastic rate equals the closed form at the step-end s_phim to 1e-9 abs, and it is contractant below phi_cv
    (min s_obs < -1e-3; the build before measured >= -8e-14 there)."""
    mat = _hs(phi, psi, "liDafalias", extra=["-sig0", 100.0, "-OCR", 5.0, "-lodeShape", lode])
    rates = _observed_rates(_drained(mat, 500, 0.10), 60000.0, 0.2, 0.5)
    sphi, spsi = math.sin(math.radians(phi)), math.sin(math.radians(psi))
    scv = (sphi - spsi) / (1.0 - sphi * spsi)
    assert len(rates) > 250   # mn ends where the rig crosses the failure line (_drained)
    _gate(rates, "liDafalias", phi, psi, 1.0 - sphi, (phi, psi, lode))
    below = [o for s, o in rates if s < scv]
    assert below and min(below) < -1.0e-3, (phi, psi, lode, min(below) if below else None)


def test_liDafalias_rate_triaxial_extension():
    """T2 (TXE leg): drained extension at constant lateral stress 100 (sigma3 = the axial stress, so the stiffness scale
    moves every step), B1 under liDafalias: the same closed form to 1e-9, contractant below phi_cv."""
    mat = _hs(30.0, 0.0, "liDafalias", extra=["-sig0", 100.0, "-OCR", 5.0])
    rates = _observed_rates(_drained(mat, 400, 0.04, extension=True), 60000.0, 0.2, 0.5)
    assert len(rates) > 100
    _gate(rates, "liDafalias", 30.0, 0.0, 0.5, "TXE")
    assert min(o for s, o in rates if s < 0.5) < -1.0e-3


@pytest.mark.parametrize("lode", ["mc", "mn"])
def test_psi_mode_rate_in_the_binary(lode):
    """T2 (psi mode, phi 30, psi -3): s_obs = sin(-3 deg) to 1e-9 above the ramp (s_t + delta), 0 to 1e-9 below the
    threshold s_t, the closed form in between; regime 2 (failure) included."""
    mat = _hs(30.0, -3.0, "psi", extra=["-sig0", 100.0, "-OCR", 5.0, "-lodeShape", lode])
    rates = _observed_rates(_drained(mat, 500, 0.10), 60000.0, 0.2, 0.5)
    _gate(rates, "psi", 30.0, -3.0, 0.5, lode)
    spsi = math.sin(math.radians(-3.0))
    above = [o for s, o in rates if s > 0.8 * 0.5]
    below = [o for s, o in rates if s < 0.75 * 0.5]
    assert above and below
    assert max(abs(o - spsi) for o in above) <= 1.0e-9
    assert max(abs(o) for o in below) <= 1.0e-9


# ------------------------------------------------------------------------------------------------ T7 oracle parity
_T7_DEPS = np.array([2.5e-4, -7.5e-5, -5.0e-5, 3.0e-4, -1.0e-4, 7.5e-5])
_T7_REG = {"elastic": 0, "shear": 1, "failure": 2, "cap": 3, "shear_cap": 4, "failure_cap": 5, "tension": 6}


def _t7_args(mode, psi, lode, small, tag=1):
    a = ["LadrunoHS", tag, 35000.0, 35000.0, 105000.0, 0.5, 5.0, 38.0, psi, "-nu", 0.2, "-pref", 100.0, "-Rf", 0.9,
         "-OCR", 1.2, "-e0", 0.65, "-emax", 0.85, "-lodeShape", lode]
    if small:
        a += ["-smallStrain", 140000.0, 2.0e-4]
    a += ["-sig03", 100.0, 80.0, 120.0]
    if mode is not None:
        a += ["-contractancy", mode]
    return a


def _t7_oracle(mode, psi, lode, small):
    kw = dict(use_small_strain=True, G0_ref=140000.0, gamma_07=2.0e-4) if small else {}
    return ref.HSParams(35000.0, 35000.0, 105000.0, 0.5, 5.0, 38.0, psi, nu_ur=0.2, p_ref=100.0, Rf=0.9, OCR=1.2,
                        e0=0.65, emax=0.85, lode_shape=lode, contractancy=mode, **kw)


@pytest.mark.parametrize("small", [False, True], ids=["HS", "HSsmall"])
@pytest.mark.parametrize("lode", ["mc", "mn"])
@pytest.mark.parametrize("mode,psi", [("psi", -3.0), ("ld", 8.0)], ids=["psi", "liDafalias"])
def test_binary_matches_the_oracle(mode, psi, lode, small):
    """T7: a general 3D strain path (16 steps of compression + three shears) from -sig03 100 80 120 -OCR 1.2: the binary
    equals the oracle mirror (same contractancy) at test_ladruno_hs_material.py's bars, every step, and the oracle path
    is contractant somewhere (sin psi_m < -1e-3 at a step end), so the parity is not vacuous."""
    p = _t7_oracle(mode, psi, lode, small)
    st = ref.initialize_state_with_history(p, np.array([100.0, 80.0, 120.0, 0.0, 0.0, 0.0]), path="k0nc")
    _cube(_t7_args("liDafalias" if mode == "ld" else mode, psi, lode, small))
    eps = np.zeros(6)
    most = 0.0
    regimes = set()
    for k in range(16):
        eps = eps + _T7_DEPS
        st, _, reg = ref.return_map_3d(p, st, eps)
        regimes.add(reg)
        assert _impose(eps) == 0, k
        np.testing.assert_allclose(_r("stress"), -st.sig, rtol=1e-11, atol=1e-10, err_msg=f"step {k}")
        state = _r("state")
        assert abs(state[3] - st.gamma_p) < 1e-12, k
        assert abs(state[4] - st.p_p) < 1e-10, k
        assert int(round(state[6])) == _T7_REG[reg], (k, reg)
        pm, q, x, _, _, _ = ref.invariants_and_lode_grad(p, st.sig)
        _, _, k3, _, ths, _ = ref.lode_factors_and_derivs(p, x)
        sp, _, _ = ref._rowe_dilatancy(p, pm, q, st.void_ratio, k3, ths)
        most = min(most, sp)
    ops.wipe()
    assert most < -1.0e-3, (mode, lode, small, most, regimes)


# ------------------------------------------------------------------------------------------------ T8 admissibility
def test_corner_admissibility_at_parse(capfd):
    """T8: the till-like set (alpha_cap 0.5156): psi -4 accepted (D_min 0.43), psi -6 refused (D_min 0.154 < 0.25) with
    a message naming psi, -alphaCap and nu; the oracle mirror gives the same verdicts and the printed D_min."""
    assert _accepts(_till(-4.0))
    capfd.readouterr()
    assert not _accepts(_till(-6.0))
    err = capfd.readouterr().err
    assert "-contractancy" in err and "-alphaCap" in err and "psi" in err and "nu" in err, err
    po = ref.HSParams(*TILL["E"], 0.7, 6.0, 28.0, 0.0, 0.29, 100.0, 0.9, 0.8)
    alpha = po.alpha_cap
    assert abs(alpha - 0.5155846410261717) < 1e-12
    with pytest.raises(ValueError):
        ref.HSParams(*TILL["E"], 0.7, 6.0, 28.0, -6.0, 0.29, 100.0, 0.9, 0.8, contractancy="psi")
    ok = ref.HSParams(*TILL["E"], 0.7, 6.0, 28.0, -4.0, 0.29, 100.0, 0.9, 0.8, contractancy="psi")
    assert 0.40 < ok.D_min < 0.45, ok.D_min
    d_printed = float(err.split("D_min = ", 1)[1].split()[0].rstrip(","))
    _, d_oracle = ref.contractancy_admissible(_till_oracle_unchecked(-6.0))
    assert abs(d_printed - d_oracle) <= 5e-4 * max(1.0, abs(d_oracle)), (d_printed, d_oracle)


def _till_oracle_unchecked(psi):
    """The till set under contractancy psi without the oracle's own refusal (to read D_min of a refused set)."""
    p = ref.HSParams(*TILL["E"], 0.7, 6.0, 28.0, 0.0, 0.29, 100.0, 0.9, 0.8)
    p.contractancy = "psi"
    p.psi_deg = psi
    p.psi = math.radians(psi)
    p.sin_psi = math.sin(p.psi)
    p.sin_phicv = max(0.0, (p.sin_phi - p.sin_psi) / (1.0 - p.sin_phi * p.sin_psi))
    return p


def test_corner_admissibility_regime2_high_nu(capfd):
    """T8 (regime 2): loose sand phi 30 under -contractancy psi. At nu 0.45 the failure-line denominator g Ge Theta +
    M_c Ke sin psi nearly vanishes: psi -6 is refused (D2 = 0.219, D4 = 0.93), psi -5 accepted (D2 0.345); at nu 0.2
    psi -6 is accepted (D2 0.89)."""
    capfd.readouterr()
    assert not _accepts(_hs(30.0, -6.0, "psi", nu=0.45))
    err = capfd.readouterr().err
    assert "-contractancy" in err and "D_min" in err, err
    assert _accepts(_hs(30.0, -5.0, "psi", nu=0.45))
    assert _accepts(_hs(30.0, -6.0, "psi", nu=0.2))


def test_corner_admissibility_runtime_psi_update(capfd):
    """T8 (runtime): `updateParameter psi -6` on a till point at psi -2 (-contractancy psi) is refused on every point
    (updateRefusals [1, 7]) and psi stays -2 (srf slot 4); psi -3 is accepted. Without the option, psi -1 on a psi 5
    point is refused by finalize, with a hint naming -contractancy."""
    _cube(_till(-2.0, extra=["-sig0", 100.0]))
    ops.parameter(1, "element", 1, "psi")
    capfd.readouterr()
    ops.updateParameter(1, -6.0)
    err = capfd.readouterr().err
    assert "-contractancy" in err, err
    for gp in range(1, 9):
        assert _r("updateRefusals", gp=gp) == [1.0, 7.0], gp
        assert _r("srf", gp=gp)[4] == -2.0
    ops.updateParameter(1, -3.0)
    assert _r("srf")[4] == -3.0 and _r("updateRefusals") == [1.0, 7.0]
    ops.wipe()
    _cube(_hs(30.0, 5.0, extra=["-sig0", 100.0]))
    ops.parameter(1, "element", 1, "psi")
    capfd.readouterr()
    ops.updateParameter(1, -1.0)
    err = capfd.readouterr().err
    assert _r("updateRefusals") == [1.0, 7.0] and _r("srf")[4] == 5.0
    assert "-contractancy psi" in err, err
    ops.wipe()


# ------------------------------------------------------------------------------------------------ T9 wire
def _path(n=12):
    return [_T7_DEPS * (k + 1) for k in range(n)]


def _run(mat, path):
    _cube(mat)
    rows = []
    for k, e in enumerate(path):
        assert _impose(e) == 0, (mat, k)
        rows.append(_snap())
    ops.wipe()
    return rows


def _db_records(td, base, head):
    for fn in sorted(os.listdir(td)):
        if not fn.startswith(base + ".VECs."):
            continue
        nd = int(fn.split(".")[2])
        if nd < 31:
            continue
        path = os.path.join(td, fn)
        with open(path, "rb") as fh:
            raw = fh.read()
        rec = 4 + 8 * nd
        for k in range((len(raw) - 4) // rec):
            off = 4 + k * rec + 4
            if struct.unpack_from("<4d", raw, off) == head:
                yield path, off


def _patch(td, base, head, slot, fn):
    n = 0
    for path, off in list(_db_records(td, base, head)):
        with open(path, "r+b") as fh:
            fh.seek(off + slot * 8)
            v = struct.unpack("<d", fh.read(8))[0]
            fh.seek(off + slot * 8)
            fh.write(struct.pack("<d", fn(v)))
        n += 1
    return n


def _save_restore(mat, skeleton, path, n_save, td, patch=None):
    """Run `mat` for path[:n_save], save, optionally patch (slot, fn) in every LadrunoHS record, restore into
    `skeleton`, run the rest."""
    db = os.path.join(td, "g11")
    _cube(mat)
    for e in path[:n_save]:
        assert _impose(e) == 0
    try:
        ops.database("File", db)
    except Exception as exc:  # noqa: BLE001 - build without FE_Datastore
        ops.wipe()
        pytest.skip(f"database() unsupported in this build: {exc}")
    ops.save(1)
    ops.wipe()
    if patch is not None:
        head = (1.0, float(mat[2]), float(mat[3]), float(mat[4]))
        assert _patch(td, "g11", head, *patch) == 8, sorted(os.listdir(td))
    _cube(skeleton)
    ops.database("File", db)
    ops.restore(1)
    rows = []
    for e in path[n_save:]:
        assert _impose(e) == 0
        rows.append(_snap())
    ops.wipe()
    return rows


@pytest.mark.parametrize("mode,psi", [("psi", -3.0), ("liDafalias", 8.0)])
def test_contractancy_rides_the_wire(mode, psi):
    """T9: a database saved mid-plastic (step 6 of the T7 path) and restored into a skeleton built WITHOUT the option
    (psi 5, off) continues bit for bit as the uninterrupted run: the mode came from slot 30 bits 10-11. Control: the
    off run differs after the restore point."""
    path = _path()
    mat = _t7_args(mode, psi, "mn", False)
    skel = _t7_args(None, 5.0, "mn", False)
    full = _run(mat, path)
    off = _run(skel, path)
    with tempfile.TemporaryDirectory(prefix="ladruno_g11_db_", ignore_cleanup_errors=True) as td:
        back = _save_restore(mat, skel, path, 6, td)
    assert len(back) == len(full) - 6
    for k, (a, b) in enumerate(zip(full[6:], back)):
        for key in _KEYS:
            assert _hex(a[key]) == _hex(b[key]), (mode, k, key)
    gap = max(max(abs(u - v) for u, v in zip(a["stress"], b["stress"])) for a, b in zip(full[6:], off[6:]))
    assert gap > 1.0e-3, gap


@pytest.mark.parametrize("case", ["mode3", "ld_negative_psi", "psi_inadmissible"])
def test_wire_fails_closed(case, capfd):
    """T9 (fail closed): slot-30 bits 10-11 = 3 is refused; a liDafalias database patched to psi < 0 (slot 7) is refused
    (recvSelf honours finalize: before G11 its verdict was ignored); a psi-mode till database (psi -2) patched to psi
    -10 is refused (recvSelf runs the admissibility check). Control: the unpatched databases restore."""
    path = [_T7_DEPS * 0.2 * (k + 1) for k in range(6)]
    if case == "psi_inadmissible":
        mat, patch = _till(-2.0, extra=["-sig0", 100.0]), (7, lambda v: -10.0)
    elif case == "ld_negative_psi":
        mat, patch = _hs(30.0, 5.0, "liDafalias", extra=["-sig0", 100.0]), (7, lambda v: -2.0)
    else:
        mat, patch = _hs(30.0, 5.0, "liDafalias", extra=["-sig0", 100.0]), (30, lambda v: v + 1024.0)
    skel = _hs(30.0, 5.0, extra=["-sig0", 100.0]) if case != "psi_inadmissible" else _till(5.0, mode=None,
                                                                                            extra=["-sig0", 100.0])
    with tempfile.TemporaryDirectory(prefix="ladruno_g11_fc_", ignore_cleanup_errors=True) as td:
        assert len(_save_restore(mat, skel, path, 3, td)) == 3
    with tempfile.TemporaryDirectory(prefix="ladruno_g11_fc_", ignore_cleanup_errors=True) as td:
        capfd.readouterr()
        with pytest.raises(Exception):
            _save_restore(mat, skel, path, 3, td, patch=patch)
        ops.wipe()
    assert "LadrunoHS::recvSelf - corrupt" in capfd.readouterr().err


def test_default_wire_and_print_unchanged():
    """The default writes no slot-30 bit 10-11 (a default database is the pre-G11 one: the existing round-trip tests),
    `-contractancy off` is bit for bit the run without the option, and Print names the mode only when it is on."""
    path = _path(8)
    _ = [_hex(r["stress"]) for r in _run(_t7_args("off", 8.0, "mc", False), path)]
    assert _ == [_hex(r["stress"]) for r in _run(_t7_args(None, 8.0, "mc", False), path)]
    with tempfile.TemporaryDirectory(prefix="ladruno_g11_pm_") as td:
        out = {}
        for mode in (None, "off", "psi", "liDafalias"):
            _cube(_t7_args(mode, 8.0, "mc", False))
            f = os.path.join(td, f"pm_{mode}.txt")
            ops.printModel("-file", f)
            ops.wipe()
            with open(f, encoding="utf-8", errors="replace") as fh:
                out[mode] = fh.read()
    assert "contractancy" not in out[None] and out[None] == out["off"]
    assert "contractancy=psi" in out["psi"] and "contractancy=liDafalias" in out["liDafalias"]


# ------------------------------------------------------------------------------------------------ T10 Msf
def test_strength_reduction_keeps_a_negative_psi():
    """T10: under -contractancy psi (phi 32, psi -2), Msf 1.3 reduces phi (tan phi / 1.3) and keeps psi = min(psi_ref,
    phi) = -2 (srf slot 4); Msf 1 gives back phi, c and psi exactly (hex)."""
    _cube(_hs(32.0, -2.0, "psi", c=4.0, extra=["-sig0", 100.0]))
    assert _impose(_T7_DEPS * 0.2) == 0
    ops.parameter(1, "element", 1, "Msf")
    ops.updateParameter(1, 1.3)
    srf = _r("srf")
    want_phi = math.degrees(math.atan(math.tan(math.radians(32.0)) / 1.3))
    assert srf[0] == 1.0 and abs(srf[2] - want_phi) < 1e-12 and srf[4] == -2.0, srf
    assert _impose(_T7_DEPS * 0.4) == 0
    ops.updateParameter(1, 1.0)
    srf = _r("srf")
    assert [float(v).hex() for v in (srf[2], srf[3], srf[4])] == [float(v).hex() for v in (32.0, 4.0, -2.0)], srf
    ops.wipe()


# ------------------------------------------------------------------------------------------------ T11 Tcl / Python
@pytest.mark.skipif(not _HAVE_EXE, reason="OpenSees.exe not in the dist")
def test_tcl_python_parity():
    """T11: the T7 deck (liDafalias, mn, HS) in OpenSees.exe and OpenSeesPy (one parser, parseLadrunoHSCommon): the final
    stress agrees to 1e-12 relative."""
    mat = _t7_args("liDafalias", 8.0, "mn", False)
    path = _path(10)
    py_sig = _run(mat, path)[-1]["stress"]
    lines = ["model basic -ndm 3 -ndf 3"]
    for i, (x, y, z) in enumerate(CUBE, 1):
        lines.append(f"node {i} {x}.0 {y}.0 {z}.0; fix {i} 1 1 1")
    lines.append("nDMaterial " + " ".join(str(a) for a in mat))
    lines.append("element stdBrick 1 1 2 3 4 5 6 7 8 1")
    lines += ["system FullGeneral", "numberer Plain", "constraints Plain", "test NormDispIncr 1.0e-10 20 0",
              "algorithm Newton", "integrator LoadControl 1.0", "analysis Static"]
    for e in path:
        exx, eyy, ezz, gxy, gyz, gxz = [-float(v) for v in e]
        for i, (x, y, z) in enumerate(CUBE, 1):
            ux = exx * x + 0.5 * gxy * y + 0.5 * gxz * z
            uy = 0.5 * gxy * x + eyy * y + 0.5 * gyz * z
            uz = 0.5 * gxz * x + 0.5 * gyz * y + ezz * z
            lines.append(f"setNodeDisp {i} 1 {ux!r} -commit; setNodeDisp {i} 2 {uy!r} -commit; "
                         f"setNodeDisp {i} 3 {uz!r} -commit")
        lines.append("if {[analyze 1] != 0} {puts FAILED}")
    lines.append('puts "SIG [eleResponse 1 material 1 stress]"')
    with tempfile.TemporaryDirectory(prefix="ladruno_g11_tcl_") as td:
        f = os.path.join(td, "g11.tcl")
        with open(f, "w") as fh:
            fh.write("\n".join(lines) + "\n")
        r = subprocess.run([_EXE, f], stdin=subprocess.DEVNULL, capture_output=True, text=True, encoding="utf-8",
                           errors="replace", timeout=120)
    out = r.stdout + r.stderr
    assert r.returncode == 0 and "FAILED" not in out, out[-3000:]
    tcl = [float(v) for v in out.split("SIG ", 1)[1].split("\n", 1)[0].split()]
    np.testing.assert_allclose(tcl, py_sig, rtol=1e-12, atol=1e-12)
