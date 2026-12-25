"""WP-310 G13 -- phi = 0 (the Undrained B / su branch) and cohesion increasing with depth (the setParameter c recipe).

Gap G13 of the LadrunoHS gap assessment (validation repo `validation/gap-assessment/GAPS.md`): the material refused
phi = 0 at parse (finalize: phi <= 0) and had no c_inc / y_ref. Measured on the before build b3119501c (scratch
wave-c/G13, criteria declared before the runs): phi 0 with c 30 raised for LadrunoHS and LadrunoHSSmall; the small-phi
workaround keeps the normally consolidated cap as a vertical hardening cap (E50 -4.35 % at phi 0.01, 1e-3 and 1e-4 deg,
quirk WP-310-hs-small-phi-keeps-a-vertical-cap); a per-element c through setParameter (id 5) is bit-identical to a
parse-time c on the deck measured (phi 25, an isotropic -sig0 100 at stage 1; at phi > 0 the stage-0 route is the
rule, T14b / T14c).

What changed (owner kept G13, "Keep it"; every other question by the critic's recommendation):
  * phi = 0 with c > 0 and psi = 0 selects the phi0 branch (no option: the input is the gate). PLAXIS's c cos(phi)
    stiffness form gives s = 1 (constant moduli); q_f = qf0 / Theta(x), qf0 = 2c (mc: Tresca with the gamma_mc smoothing,
    mn: von Mises); q_a = qf0 / Rf; psi_m = 0; no cap (p_p = 0, alpha = beta = 0); the mean tension cut p >= -sigma_t.
    p and q decouple: p = max(p_tr, -sigma_t) and a scalar return of q at the trial Lode angle.
  * Refused at phi 0 (parse, named "WP-310 G13"): c <= 0, psi != 0, -alphaCap / -betaCap, -OCR > 1 / -pop > 0,
    -tension rankine, -contractancy other than off. NaN phi is refused (it was accepted). 0 < phi < 0.01 deg with c > 0
    warns (results unchanged).
  * Runtime: a phi update crossing 0 (either way) is refused; OCR > 1 and pop > 0 are refused at phi 0; c -> 0 at phi 0
    is refused by finalize. All counted in updateRefusals.
  * Wire: slot 30 bit 13 = phi0 marker (kSlot30KnownBits 0x1FFF -> 0x3FFF); recvSelf refuses a database whose bit 13
    differs from (phi == 0). 90 doubles (unchanged).
  * c_inc: no material option. The recipe is setParameter c per element at its centroid (route A), at stage 0
    before the flip (T14b); at phi 0 also at stage 1 before the first step from an isotropic or stress-free start
    (T14, T14c).

Bars (scratch wave-c/G13/declarations_after.md, fixed before the first after-run). Deck SU: E50ref 6000, Eoedref 6000,
Eurref 18000, m 1, c 30, phi 0, psi 0, nu 0.2, Rf 0.9, pref 100; Ei = 2 E50 / (2 - Rf) = 10909.09, Gur = 7500,
qf0 = 60, q_a = 66.667. The drained TXC stops at 5 % axial strain (q = 0.99 qf0): a single element under mixed control
is singular on a perfectly plastic plateau (follow-up draft G13-F4); q_max = 2c is asserted on the strain-driven paths.
"""
import math
import os
import struct
import sys
import tempfile

import numpy as np
import pytest
from _testbed import ops

sys.path.insert(0, os.path.dirname(__file__))
import ladruno_hs_reference as ref  # noqa: E402

pytestmark = [pytest.mark.zone_a]

CUBE = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
QUAD = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]
E50, EOED, EUR, M_EXP, C_SU, NU, RF = 6000.0, 6000.0, 18000.0, 1.0, 30.0, 0.2, 0.9
EI = 2.0 * E50 / (2.0 - RF)
G_UR = EUR / (2.0 * (1.0 + NU))
QF0 = 2.0 * C_SU
QA = QF0 / RF
TH_MAX = math.asin(1.0 - 1.0e-7) / 3.0
QF_X0 = {"mc": QF0 * math.cos(TH_MAX), "mn": QF0}      # q_f at Lode x = 0 (Theta(0) = 1 / cos(th_max) mc, 1 mn)
RTOL, ATOL = 1.0e-11, 1.0e-10                           # the mirror bars of test_ladruno_hs_material.py
REG_ELASTIC, REG_SHEAR, REG_FAILURE, REG_TENSION, REG_REFUSED = 0, 1, 2, 6, -1
ISO_DECLARED = {0.001: 10.28077, 0.005: 31.10615, 0.01: 42.09268, 0.02: 51.39778, 0.05: 59.49048}


def _mat(c=C_SU, phi=0.0, psi=0.0, extra=(), cls="LadrunoHS", tag=1, sig0=200.0):
    a = [cls, tag, E50, EOED, EUR, M_EXP, c, phi, psi]
    if cls == "LadrunoHSSmall":
        a += [30000.0, 1.0e-4]
    a += ["-nu", NU, "-Rf", RF, "-pref", 100.0]
    if sig0 is not None:
        a += ["-sig0", sig0]
    return a + list(extra)


def _params(lode="mc", sigma_t=0.0, small=False, c=C_SU):
    return ref.HSParams(E50, EOED, EUR, M_EXP, c, 0.0, 0.0, nu_ur=NU, p_ref=100.0, Rf=RF, sigma_t=sigma_t,
                        lode_shape=lode, ocr_path="auto_iso", use_small_strain=small,
                        G0_ref=30000.0 if small else 0.0, gamma_07=1.0e-4)


def _analysis():
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-12, 10, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")


def _cube(mat, n_el=1):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for i, xyz in enumerate(CUBE, 1):
        ops.node(i, *map(float, xyz))
        ops.fix(i, 1, 1, 1)
    ops.nDMaterial(*mat)
    ops.element("stdBrick", 1, *range(1, 9), mat[1])
    _analysis()


def _impose(eps6, nodes=None):
    """A homogeneous strain (OpenSees sign, engineering shear: exx eyy ezz gxy gyz gxz) on fully fixed nodes."""
    exx, eyy, ezz, gxy, gyz, gxz = eps6
    for i, (x, y, z) in (nodes or list(enumerate(CUBE, 1))):
        ops.setNodeDisp(i, 1, exx * x + 0.5 * gxy * y + 0.5 * gxz * z, "-commit")
        ops.setNodeDisp(i, 2, 0.5 * gxy * x + eyy * y + 0.5 * gyz * z, "-commit")
        ops.setNodeDisp(i, 3, 0.5 * gxz * x + 0.5 * gyz * y + ezz * z, "-commit")
    return ops.analyze(1)


def _resp(w, e=1):
    return [float(v) for v in ops.eleResponse(e, "material", 1, w)]


def _snap(e=1):
    return {"stress": _resp("stress", e), "tangent": _resp("tangent", e), "gamma_p": _resp("gamma_p", e),
            "pp": _resp("pp", e), "regime": _resp("regime", e)}


def _tensor(v):
    return np.array([[v[0], v[3], v[5]], [v[3], v[1], v[4]], [v[5], v[4], v[2]]])


def _pq(v):
    """(p', q) of an OpenSees stress (tension +): p' compression positive."""
    ev = np.linalg.eigvalsh(_tensor(v))
    q = math.sqrt(0.5 * ((ev[0] - ev[1]) ** 2 + (ev[1] - ev[2]) ** 2 + (ev[2] - ev[0]) ** 2))
    return -(v[0] + v[1] + v[2]) / 3.0, q


def _iso_eps1(q):
    """Isochoric TXC at phi = 0: eps1 = eps_q = q / (3 G) + q / (Ei (1 - q / q_a)) - q / Eur (s = 1, psi_m = 0)."""
    return q / (3.0 * G_UR) + q / (EI * (1.0 - q / QA)) - q / EUR


def _iso_q(eps1):
    """The inverse of _iso_eps1 on [0, qf0] (bisection to the last bit); qf0 beyond the failure strain."""
    if eps1 >= _iso_eps1(QF0):
        return QF0
    lo, hi = 0.0, QF0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if _iso_eps1(mid) < eps1:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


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


# ------------------------------------------------------------------------------------------------ 1 parse
def test_parse_phi0_and_refusals(capfd):
    """T1: phi 0 / c 30 is created for LadrunoHS and LadrunoHSSmall (before: refused). Refused at phi 0, each with its
    WP-310 G13 line: c 0, psi 2, -alphaCap, -betaCap, -OCR 2, -pop 50, -tension rankine, -contractancy psi /
    liDafalias. NaN and negative phi are refused. 0 < phi < 0.01 deg with c > 0 warns and is created."""
    assert _accepts(_mat())
    assert _accepts(_mat(cls="LadrunoHSSmall"))
    assert _accepts(_mat(extra=("-OCR", 1.0, "-pop", 0.0, "-sigmat", 5.0, "-lodeShape", "mn", "-K0nc", 0.6)))
    refused = [_mat(c=0.0), _mat(psi=2.0), _mat(extra=("-alphaCap", 1.0)), _mat(extra=("-betaCap", 1.0e-4)),
               _mat(extra=("-OCR", 2.0)), _mat(extra=("-pop", 50.0)), _mat(extra=("-tension", "rankine")),
               _mat(psi=-3.0, extra=("-contractancy", "psi")), _mat(extra=("-contractancy", "liDafalias"))]
    for m in refused:
        capfd.readouterr()
        assert not _accepts(m), m
        assert "WP-310 G13" in capfd.readouterr().err, m
    assert not _accepts(_mat(phi=float("nan")))
    assert not _accepts(_mat(phi=-1.0))
    capfd.readouterr()
    assert _accepts(_mat(phi=0.005))
    err = capfd.readouterr().err
    assert "WP-310 G13" in err and "phi 0" in err, err
    capfd.readouterr()
    assert _accepts(_mat(phi=0.01))                 # the warning band is open at 0.01
    assert "WP-310 G13" not in capfd.readouterr().err


# ------------------------------------------------------------------------------------------------ 2 drained TXC
def _txc_cube(mat, s3):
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
    for n in (3, 6, 7):
        ops.equalDOF(2, n, 1)
    for n in (3, 7, 8):
        ops.equalDOF(4, n, 2)
    for n in (6, 7, 8):
        ops.equalDOF(5, n, 3)
    ops.nDMaterial(*mat)
    ops.element("stdBrick", 1, *range(1, 9), mat[1])
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, -s3, 0.0, 0.0)
    ops.load(4, 0.0, -s3, 0.0)
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    ops.load(5, 0.0, 0.0, -1.0)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-12, 50, 0)
    ops.algorithm("Newton")


def _run_drained(lode, n=100, eps_end=0.05):
    _txc_cube(_mat(extra=("-lodeShape", lode)), 200.0)
    ops.integrator("DisplacementControl", 5, 3, -eps_end / n)
    ops.analysis("Static")
    rows = []
    for _ in range(n):
        rc = ops.analyze(1)
        s, e = _resp("stress"), _resp("strain")
        rows.append((rc, s[0] - s[2], -e[2]))
    ops.wipe()
    return rows


def test_drained_txc_hyperbola():
    """T2: drained TXC (sigma_3 = 200 held, axial displacement control, NormDispIncr 1e-12) to 5 % in 100 steps:
    q(eps1) = Ei eps1 / (1 + Ei eps1 / q_a) within 1e-6 relative at every step (s = 1, psi_m = 0, no cap: the PLAXIS
    hyperbola exactly; 1e-6 is the spec's bar for a global Newton solve); E50_sec at eps1 = 5e-3 (q = qf0 / 2) = 6000
    within 1e-6; mc == mn within 1e-9 qf0 (Theta(TXC) = 1 for both; the rest is the global solve)."""
    out = {lode: _run_drained(lode) for lode in ("mc", "mn")}
    for lode, rows in out.items():
        assert all(rc == 0 for rc, _, _ in rows), lode
        for _, q, e1 in rows:
            q_cf = EI * e1 / (1.0 + EI * e1 / QA)
            assert abs(q - q_cf) <= 1.0e-6 * q_cf, (lode, e1, q, q_cf)
        assert len(rows) == 100 and rows[-1][1] > 0.98 * QF0, rows[-1]
        k = min(range(len(rows)), key=lambda i: abs(rows[i][2] - 5.0e-3))
        assert abs(rows[k][2] - 5.0e-3) <= 1.0e-12
        assert abs(rows[k][1] / rows[k][2] / E50 - 1.0) <= 1.0e-6, rows[k]
    for a, b in zip(out["mc"], out["mn"]):
        assert abs(a[1] - b[1]) <= 1.0e-9 * QF0, (a, b)


# ------------------------------------------------------------------------------------------------ 3 isochoric TXC
@pytest.mark.parametrize("lode", ["mc", "mn"])
def test_isochoric_txc_closed_form(lode):
    """T3: isochoric TXC (prescribed strain +e/2, +e/2, -e) to 10 % in 100 steps: p' = 200 within 1e-10 relative;
    q against eps1 = q / (3 G) + q / (Ei (1 - q / q_a)) - q / Eur within 1e-9 relative (the local return residual
    1e-14, no global Newton); the declared values at 0.1 / 0.5 / 1 / 2 / 5 % within 5e-6 kPa (closed_forms.out, 5
    decimals); q = qf0 = 2c within 1e-12 relative beyond the failure strain 5.433 % (regime 2)."""
    _cube(_mat(extra=("-lodeShape", lode)))
    for k in range(1, 101):
        e = 1.0e-3 * k
        assert _impose((0.5 * e, 0.5 * e, -e, 0.0, 0.0, 0.0)) == 0, k
        s = _resp("stress")
        p, q = _pq(s)
        assert abs(p - 200.0) <= 1.0e-10 * 200.0, (k, p)
        q_cf = _iso_q(e)
        if e >= _iso_eps1(QF0):
            assert abs(q - QF0) <= 1.0e-12 * QF0, (k, q)
            assert _resp("regime")[0] == REG_FAILURE
        else:
            assert abs(q - q_cf) <= 1.0e-9 * q_cf, (k, q, q_cf)
        for ek, qd in ISO_DECLARED.items():
            if abs(e - ek) < 1.0e-12:
                assert abs(q - qd) <= 5.0e-6, (ek, q, qd)
    # G17 helpers, phi0 arms (critic: q / q_f = Theta_sig q / qf0, tau_rel = (s_1 - s_3) / (2c), phi_m = psi_m = 0;
    # capState [0, 0, 0]; cohesion = c)
    mob, cap, coh = _resp("mobilisation"), _resp("capState"), _resp("cohesion")
    assert abs(mob[0] - 1.0) <= 1.0e-12 and abs(mob[1] - 1.0) <= 1.0e-12 and mob[2:] == [0.0, 0.0], mob
    assert cap == [0.0, 0.0, 0.0] and coh == [C_SU], (cap, coh)
    assert _resp("pp") == [0.0] and _resp("capParams") == [0.0, 0.0]
    ops.wipe()


# ------------------------------------------------------------------------------------------------ 4 simple shear
@pytest.mark.parametrize("lode", ["mc", "mn"])
def test_simple_shear_tresca_von_mises(lode):
    """T4: simple shear (prescribed gamma_xy, normal strains 0) to 30 % in 300 steps (Lode x = 0 exactly): tau_max =
    q_f(0) / sqrt3 within 1e-9 (mc: 2c cos(th_max) / sqrt3, Tresca c within 1e-4 -- the gamma_mc smoothing gives
    +8.6e-5; mn: von Mises 2c / sqrt3); p' = 200 within 1e-10."""
    _cube(_mat(extra=("-lodeShape", lode)))
    tau = []
    for k in range(1, 301):
        assert _impose((0.0, 0.0, 0.0, 1.0e-3 * k, 0.0, 0.0)) == 0, k
        s = _resp("stress")
        tau.append(abs(s[3]))
        assert abs(_pq(s)[0] - 200.0) <= 1.0e-10 * 200.0, k
    assert _resp("regime")[0] == REG_FAILURE
    want = QF_X0[lode] / math.sqrt(3.0)
    assert abs(max(tau) - want) <= 1.0e-9 * want, (max(tau), want)
    if lode == "mc":
        assert abs(max(tau) / C_SU - 1.0) <= 1.0e-4, max(tau)
    ops.wipe()


# ------------------------------------------------------------------------------------------------ 5 tension
@pytest.mark.parametrize("sigma_t", [0.0, 5.0])
def test_tension_mean_cut(sigma_t):
    """T5: isotropic extension from -sig0 10 (10 steps of 1e-3 per normal): p = -sigma_t within 1e-12 absolute, q = 0;
    then shear at the cut to failure: regime 6, q = qf0 / Theta(0) (detached: the tangent is the consistent one +
    1e-3 C_e); stress, gamma_p and tangent against the oracle at every step (rtol 1e-11, atol 1e-10).
    Owner decisions 2026-12-12 ("Approve all five"): Q1(a), the isotropic virgin steps 1-10 compare the one-sided
    tangent 1/(1 + A) on both sides (before, the kernel's q_tr ~ 1e-15 against the oracle's 0 gave 0.5517 vs 1);
    Q2(a), each shear step also extends every normal by 1e-5 (cumulative), so p_tr = p_cut - Kur 3e-5 = p_cut - 0.3
    kPa (held volumetric strain left p_tr = p_cut to 1e-13 and round-off flipped the regime between 6 and 1 / 2); p and
    q decouple at phi = 0, so the q path and the end state are unchanged."""
    extra = ("-sigmat", sigma_t) if sigma_t else ()
    _cube(_mat(sig0=10.0, extra=extra))
    p = _params(sigma_t=sigma_t)
    st = ref.initialize_state_from_stress(p, np.array([10.0, 10.0, 10.0, 0.0, 0.0, 0.0]))
    path = [(1.0e-3 * k, 1.0e-3 * k, 1.0e-3 * k, 0.0, 0.0, 0.0) for k in range(1, 11)]
    path += [(1.0e-2 + 1.0e-5 * k,) * 3 + (2.0e-3 * k, 0.0, 0.0) for k in range(1, 61)]
    regs = []
    for k, eps in enumerate(path, 1):
        assert _impose(eps) == 0, k
        r = _snap()
        st, C, reg = ref.return_map_3d(p, st, -np.array(eps))
        regs.append(r["regime"][0])
        np.testing.assert_allclose(r["stress"], -st.sig, rtol=RTOL, atol=ATOL)
        np.testing.assert_allclose(r["gamma_p"][0], st.gamma_p, rtol=RTOL, atol=ATOL)
        np.testing.assert_allclose(np.array(r["tangent"]).reshape(6, 6), C, rtol=RTOL, atol=ATOL * 1.0e4)
        if k == 10:
            pm, q = _pq(r["stress"])
            assert abs(pm + sigma_t) <= 1.0e-12 and q <= 1.0e-12, (pm, q)
            assert r["regime"][0] == REG_TENSION
    assert all(g == REG_TENSION for g in regs[10:]), regs
    pm, q = _pq(_resp("stress"))
    assert abs(pm + sigma_t) <= 1.0e-12 and abs(q - QF_X0["mc"]) <= 1.0e-12 * QF0, (pm, q)
    # detached: the shipped tangent minus the no-floor oracle tangent is 1e-3 C_e (Q2(a): with the same 1e-5
    # extension per normal, kernel sign)
    st_n = st
    ops.wipe()
    d_floor = np.array([-1.0e-5, -1.0e-5, -1.0e-5, -1.0e-3, 0.0, 0.0])
    _, C_nf, _ = ref.return_map_3d(p, st_n, st_n.eps + d_floor, tension_floor=False)
    _, C_f, reg = ref.return_map_3d(p, st_n, st_n.eps + d_floor)
    assert reg == "tension"
    Kur, Gur = p.Kur_ref, p.Gur_ref
    Ce = np.zeros((6, 6))
    Ce[:3, :3] = Kur - 2.0 * Gur / 3.0
    for i in range(3):
        Ce[i, i] += 2.0 * Gur
        Ce[i + 3, i + 3] = Gur
    np.testing.assert_allclose(C_f - C_nf, 1.0e-3 * Ce, rtol=1.0e-12, atol=1.0e-9)


# ------------------------------------------------------------------------------------------------ 6 HSsmall
def test_hssmall_moduli_are_stress_independent():
    """T6: LadrunoHSSmall at phi 0: currentStiffness [Eur, Gur, G0, G_sec, G_tan] at -sig0 50 and 400 are identical
    and equal [18000, 7500, 30000, 30000, 30000] (s = 1; G_sec = G_tan = G0 at a virgin zero history)."""
    vals = []
    for sig0 in (50.0, 400.0):
        _cube(_mat(cls="LadrunoHSSmall", sig0=sig0))
        vals.append(_resp("currentStiffness"))
        ops.wipe()
    assert vals[0] == vals[1], vals
    np.testing.assert_allclose(vals[0], [EUR, G_UR, 30000.0, 30000.0, 30000.0], rtol=1.0e-15)


# ------------------------------------------------------------------------------------------------ 7 oracle
def _paths():
    txc = [(0.5e-3 * k, 0.5e-3 * k, -1.0e-3 * k, 0.0, 0.0, 0.0) for k in range(1, 61)]
    txe = [(-0.5e-3 * k, -0.5e-3 * k, 1.0e-3 * k, 0.0, 0.0, 0.0) for k in range(1, 61)]
    ps = [(1.0e-3 * k, 0.0, -1.0e-3 * k, 0.0, 0.0, 0.0) for k in range(1, 61)]
    mix = [(2.0e-4 * k, -1.0e-4 * k, -3.0e-4 * k, 4.0e-4 * k, -2.0e-4 * k, 1.0e-4 * k) for k in range(1, 61)]
    # tension then shear at the cut. Owner decisions 2026-12-12: Q2(a), each shear step also extends every normal by
    # 1e-5 (cumulative; p_tr = p_cut - 0.3 kPa, far above the 1e-13 round-off that flipped the regime at p_tr = p_cut);
    # Q3(a), 120 shear steps (was 60) so the path reaches failure at the cut (from about step 108).
    ten = [(1.0e-3 * k, 1.0e-3 * k, 1.0e-3 * k, 0.0, 0.0, 0.0) for k in range(1, 31)]
    ten += [(3.0e-2 + 1.0e-5 * k,) * 3 + (0.0, 0.0, 1.0e-3 * k) for k in range(1, 121)]
    masing = [(0.5e-4 * k, 0.5e-4 * k, -1.0e-4 * k, 0.0, 0.0, 0.0) for k in range(1, 21)]
    masing += [(0.5e-4 * k, 0.5e-4 * k, -1.0e-4 * k, 0.0, 0.0, 0.0) for k in range(19, -11, -1)]
    masing += [(0.5e-4 * k, 0.5e-4 * k, -1.0e-4 * k, 0.0, 0.0, 0.0) for k in range(-9, 31)]
    return {"txc": (txc, False, 200.0), "txe": (txe, False, 200.0), "ps": (ps, False, 200.0),
            "mix": (mix, False, 200.0), "tension": (ten, False, 20.0), "masing": (masing, True, 200.0)}


@pytest.mark.parametrize("lode", ["mc", "mn"])
@pytest.mark.parametrize("key", ["txc", "txe", "ps", "mix", "tension", "masing"])
def test_oracle_parity(key, lode):
    """T7: the binary against ladruno_hs_reference.py on phi0 strain paths (TXC, TXE, plane strain, a mixed 3D path,
    tension then shear at the cut, HSsmall with a Masing reversal; mc and mn): stress, gamma_p and tangent at every
    step within rtol 1e-11 / atol 1e-10 (tangent atol x 1e4, its scale); every regime of the branch is reached over
    the set (asserted in test_regimes_reached)."""
    path, small, sig0 = _paths()[key]
    cls = "LadrunoHSSmall" if small else "LadrunoHS"
    _cube(_mat(cls=cls, sig0=sig0, extra=("-lodeShape", lode)))
    p = _params(lode=lode, small=small)
    st = ref.initialize_state_from_stress(p, np.array([sig0, sig0, sig0, 0.0, 0.0, 0.0]))
    for k, eps in enumerate(path, 1):
        assert _impose(eps) == 0, k
        r = _snap()
        st, C, reg = ref.return_map_3d(p, st, -np.array(eps))
        assert reg != "refused", k
        np.testing.assert_allclose(r["stress"], -st.sig, rtol=RTOL, atol=ATOL, err_msg=f"{key} {lode} step {k}")
        np.testing.assert_allclose(r["gamma_p"][0], st.gamma_p, rtol=RTOL, atol=ATOL)
        np.testing.assert_allclose(np.array(r["tangent"]).reshape(6, 6), C, rtol=RTOL, atol=ATOL * 1.0e4,
                                   err_msg=f"{key} {lode} step {k}")
        assert r["pp"] == [0.0]
    ops.wipe()


def test_regimes_reached():
    """T7 (coverage): over the oracle paths the branch reaches elastic, shear, failure and tension (q elastic, shear
    and failure at the cut) in the oracle; the kernel's regimes are the oracle's (test_oracle_parity)."""
    seen = set()
    modes = set()
    for key, (path, small, sig0) in _paths().items():
        p = _params(small=small)
        st = ref.initialize_state_from_stress(p, np.array([sig0, sig0, sig0, 0.0, 0.0, 0.0]))
        for eps in path:
            st_n = st
            st, _, reg = ref.return_map_3d(p, st, -np.array(eps))
            seen.add(reg)
            if reg == "tension":
                _, q, _, Th, _, _ = ref.invariants_and_lode_grad(p, st.sig)
                modes.add("fail" if abs(Th * q - p.qf0) <= 1.0e-9 * p.qf0 else
                          ("shear" if st.gamma_p > st_n.gamma_p else "elastic"))
    assert {"elastic", "shear", "failure", "tension"} <= seen, seen
    assert modes == {"elastic", "shear", "fail"}, modes


# ------------------------------------------------------------------------------------------------ 8 stage and G04
@pytest.mark.parametrize("lode", ["mc", "mn"])
def test_stage_flip_projects_onto_tresca(lode):
    """T8: a stage-0 stress written beyond the failure surface (normals -100, tau_xy 50: q = 86.6 at x = 0) is
    projected at the 0 -> 1 flip radially at constant p onto q_f(0) = qf0 / Theta(0) (regime 2 reported); gamma_p is
    seeded at Phi_s(q_f) (the flip's q_cap = qf0 / Theta, 1e-12); p_p = 0; a nil step keeps the stress bit for bit."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for i, xyz in enumerate(CUBE, 1):
        ops.node(i, *map(float, xyz))
        ops.fix(i, 1, 1, 1)
    ops.nDMaterial(*_mat(sig0=None, extra=("-stage", 0, "-lodeShape", lode)))
    ops.element("stdBrick", 1, *range(1, 9), 1)
    _analysis()
    for tok, v in (("initStress11", -100.0), ("initStress22", -100.0), ("initStress33", -100.0),
                   ("initStress12", 50.0)):
        ops.setParameter("-val", v, "-ele", 1, tok)
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    s = _resp("stress")
    assert _resp("regime")[0] == REG_FAILURE
    pm, q = _pq(s)
    assert abs(pm - 100.0) <= 1.0e-12 * 100.0 and abs(q - QF_X0[lode]) <= 1.0e-12 * QF0, (pm, q)
    p = _params(lode=lode)
    _, _, k3, _, Ths, _ = ref.lode_factors_and_derivs(p, 0.0)
    g_want = ref._phi_shear(p, 100.0, QF_X0[lode], k3, Ths)[0]
    assert abs(_resp("gamma_p")[0] - g_want) <= 1.0e-12 * g_want, (_resp("gamma_p"), g_want)
    assert _resp("pp") == [0.0]
    before = [v.hex() for v in s]
    assert ops.analyze(1) == 0
    assert [v.hex() for v in _resp("stress")] == before
    ops.wipe()


# ------------------------------------------------------------------------------------------------ 9 strength reduction
def test_strength_reduction_msf():
    """T9: isochoric TXC to 4 % (q = 58.5 > 0.95 qf0, gamma_p = 0.075 above Phi_s of the reduced surface at its
    failure line, 0.0689: at 1.6 % (the first draft, gamma_p 0.028) the reduced return lands on the reduced hyperbola,
    not on the failure line), then Msf 1.5: the next zero-increment step returns q to 2c / 1.5 = 40 (regime 2, 1e-12
    relative); strengthReduction reads phi 0 and c 20 exactly; cohesion 20."""
    _cube(_mat())
    e = 0.0
    for k in range(1, 41):
        e = 1.0e-3 * k
        assert _impose((0.5 * e, 0.5 * e, -e, 0.0, 0.0, 0.0)) == 0
    q0 = _pq(_resp("stress"))[1]
    assert q0 > 0.95 * QF0, q0
    ops.setParameter("-val", 1.5, "-ele", 1, "Msf")
    assert _impose((0.5 * e, 0.5 * e, -e, 0.0, 0.0, 0.0)) == 0
    q1 = _pq(_resp("stress"))[1]
    assert abs(q1 - 40.0) <= 1.0e-12 * 40.0 and _resp("regime")[0] == REG_FAILURE, q1
    srf = _resp("strengthReduction")
    assert srf[2] == 0.0 and srf[3] == 20.0, srf
    assert _resp("cohesion") == [20.0]
    ops.wipe()


# ------------------------------------------------------------------------------------------------ 10 runtime refusals
def _refusals():
    return [int(v) for v in _resp("updateRefusals")]


def test_runtime_refusals(capfd):
    """T10: phi 25 -> 0 and 0 -> 10 (a formulation switch), c 30 -> 0 at phi 0, OCR 2 and pop 50 at phi 0 are refused
    and counted (updateRefusals [count, last id]); phi 0 -> 0, OCR 1 and pop 0 at phi 0 are accepted."""
    _cube(_mat(phi=25.0))
    ops.setParameter("-val", 0.0, "-ele", 1, "phi")
    assert _refusals() == [1, 6]
    assert _resp("strengthReduction")[2] == 25.0
    _cube(_mat())
    capfd.readouterr()
    for k, (tok, v, pid) in enumerate((("phi", 10.0, 6), ("c", 0.0, 5), ("OCR", 2.0, 10), ("pop", 50.0, 11)), 1):
        ops.setParameter("-val", v, "-ele", 1, tok)
        assert _refusals() == [k, pid], (tok, _refusals())
    assert "WP-310 G13" in capfd.readouterr().err
    for tok, v in (("phi", 0.0), ("OCR", 1.0), ("pop", 0.0)):
        ops.setParameter("-val", v, "-ele", 1, tok)
    assert _refusals()[0] == 4
    srf = _resp("strengthReduction")
    assert srf[2] == 0.0 and srf[3] == C_SU, srf
    ops.wipe()


PHI0_HINTS = {   # phi 25 material -> the parser's phi 0 reason a runtime phi 0 must print (HSParams::finalize refuses)
    "c0": ({"c": 0.0}, "needs c > 0 (the undrained strength su = c is the only strength at phi 0)"),
    "psi": ({"psi": 5.0}, "needs psi = 0 (no dilatancy without friction)"),
    "alphaCap": ({"extra": ("-alphaCap", 1.0)}, "has no cap: -alphaCap / -betaCap are refused"),
    "OCR": ({"extra": ("-OCR", 2.0)}, "has no cap: -OCR > 1 / -pop > 0 are refused"),
    "pop": ({"extra": ("-pop", 50.0)}, "has no cap: -OCR > 1 / -pop > 0 are refused"),
    "rankine": ({"extra": ("-tension", "rankine")}, "takes the mean tension cut only (p >= -sigma_t)"),
    "contractancy": ({"extra": ("-contractancy", "psi")}, "has psi_m = 0: -contractancy psi / liDafalias"),
}


@pytest.mark.parametrize("cause", sorted(PHI0_HINTS))
def test_runtime_phi0_refusal_names_the_cause(cause, capfd):
    """T10b (review round 1 of G13): a runtime phi 0 on a phi 25 material that the phi = 0 branch cannot take is
    refused (updateRefusals [1, 6]) and the hint names the cause in the parser's words, "phi 0 <reason> (WP-310 G13)";
    before, every cause printed "phi 0 needs c > 0 and psi = 0" (wrong for -OCR, -pop, -alphaCap, -tension rankine
    and -contractancy). Bars: wave-c/part5/r1fix/declarations.md, F5."""
    kw, why = PHI0_HINTS[cause]
    _cube(_mat(phi=25.0, **kw))
    capfd.readouterr()
    ops.setParameter("-val", 0.0, "-ele", 1, "phi")
    err = capfd.readouterr().err
    assert _refusals() == [1, 6], (cause, _refusals())
    assert _resp("strengthReduction")[2] == 25.0
    assert f"phi 0 {why}" in err and "(WP-310 G13)" in err, (cause, err)
    assert "phi 0 needs c > 0 and psi = 0" not in err, (cause, err)
    ops.wipe()


# ------------------------------------------------------------------------------------------------ 11 wire
def _db_records(td, base):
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
            if struct.unpack_from("<4d", raw, off) == (1.0, E50, EOED, EUR):
                yield path, off


def _slot30(td, base):
    out = []
    for path, off in _db_records(td, base):
        with open(path, "rb") as fh:
            fh.seek(off + 30 * 8)
            out.append(struct.unpack("<d", fh.read(8))[0])
    return out


def _patch30(td, base, add):
    n = 0
    for path, off in list(_db_records(td, base)):
        with open(path, "r+b") as fh:
            fh.seek(off + 30 * 8)
            v = struct.unpack("<d", fh.read(8))[0]
            fh.seek(off + 30 * 8)
            fh.write(struct.pack("<d", v + add))
        n += 1
    return n


ISO_PATH = [(0.5e-3 * k, 0.5e-3 * k, -1.0e-3 * k, 0.0, 0.0, 0.0) for k in range(1, 81)]


def _save_restore(mat, skeleton, n_save, td, patch=None):
    db = os.path.join(td, "g13")
    _cube(mat)
    for eps in ISO_PATH[:n_save]:
        assert _impose(eps) == 0
    try:
        ops.database("File", db)
    except Exception as exc:  # noqa: BLE001 - build without FE_Datastore
        ops.wipe()
        pytest.skip(f"database() unsupported in this build: {exc}")
    ops.save(1)
    ops.wipe()
    slot = _slot30(td, "g13")
    if patch is not None:
        assert _patch30(td, "g13", patch) == 8
    _cube(skeleton)
    ops.database("File", db)
    ops.restore(1)
    rows = []
    for eps in ISO_PATH[n_save:]:
        assert _impose(eps) == 0
        rows.append(_snap())
    ops.wipe()
    return slot, rows


def _hexrows(rows, w):
    return [[v.hex() for v in r[w]] for r in rows]


def test_wire_roundtrip_and_bit13(capfd):
    """T11: a phi0 run saved at step 60 (in failure) and restored into a phi 25 skeleton continues hex for hex as the
    uninterrupted run (stress, tangent, gamma_p): phi, c and the branch come from the wire, slot 30 bit 13 set on the 8
    records (clear on a phi 25 database). Control: the skeleton's own run differs by > 1 %. Tamper: clearing bit 13 on a
    phi0 database, or setting it on a phi 25 one, is refused ("corrupt")."""
    _cube(_mat())
    full = []
    for eps in ISO_PATH:
        assert _impose(eps) == 0
        full.append(_snap())
    ops.wipe()
    skel = _mat(phi=25.0, c=10.0)
    _cube(skel)
    ctrl = []
    for eps in ISO_PATH:
        assert _impose(eps) == 0
        ctrl.append(_snap())
    ops.wipe()
    with tempfile.TemporaryDirectory(prefix="ladruno_g13_", ignore_cleanup_errors=True) as td:
        slot, back = _save_restore(_mat(), skel, 60, td)
    assert len(slot) == 8 and all((int(v) >> 13) & 1 == 1 for v in slot), slot
    for w in ("stress", "tangent", "gamma_p"):
        assert _hexrows(full[60:], w) == _hexrows(back, w), w
    assert abs(_pq(ctrl[-1]["stress"])[1] / _pq(full[-1]["stress"])[1] - 1.0) > 1.0e-2
    with tempfile.TemporaryDirectory(prefix="ladruno_g13_", ignore_cleanup_errors=True) as td:
        slot25, _ = _save_restore(skel, skel, 5, td)
    assert len(slot25) == 8 and all((int(v) >> 13) & 1 == 0 for v in slot25), slot25
    for mat, add in ((_mat(), -8192.0), (skel, 8192.0)):
        with tempfile.TemporaryDirectory(prefix="ladruno_g13_", ignore_cleanup_errors=True) as td:
            capfd.readouterr()
            with pytest.raises(Exception):
                _save_restore(mat, mat, 5, td, patch=add)
            ops.wipe()
        assert "LadrunoHS::recvSelf - corrupt" in capfd.readouterr().err


# ------------------------------------------------------------------------------------------------ 12 options
def test_substep_equals_default():
    """T12a: -substep 1e-4 at phi 0 (s = 1: pass 2 = pass 1, K = 1) on the isochoric TXC and a simple-shear path:
    stress hex for hex the default's, tangent equal as values."""
    path = ISO_PATH[:70] + [(0.035, 0.035, -0.07, 1.0e-3 * k, 0.0, 0.0) for k in range(1, 31)]
    rows = {}
    for key, extra in (("default", ()), ("substep", ("-substep", 1.0e-4))):
        _cube(_mat(extra=extra))
        rows[key] = []
        for eps in path:
            assert _impose(eps) == 0
            rows[key].append(_snap())
        ops.wipe()
    assert _hexrows(rows["default"], "stress") == _hexrows(rows["substep"], "stress")
    for a, b in zip(rows["default"], rows["substep"]):
        assert a["tangent"] == b["tangent"]


def test_implex_tracks_implicit():
    """T12b: -implex at a constant step (isochoric TXC, 300 steps to 10 %) tracks the implicit run within 1 % of q at
    eps1 = 2, 5 and 10 % (first order in the step), rc 0 throughout."""
    q = {}
    for key, extra in (("impl", ()), ("implex", ("-implex",))):
        _cube(_mat(extra=extra))
        q[key] = {}
        for k in range(1, 301):
            e = 0.1 * k / 300
            assert _impose((0.5 * e, 0.5 * e, -e, 0.0, 0.0, 0.0)) == 0, (key, k)
            if k in (60, 150, 300):
                q[key][k] = _pq(_resp("stress"))[1]
        ops.wipe()
    for k in (60, 150, 300):
        assert abs(q["implex"][k] / q["impl"][k] - 1.0) <= 1.0e-2, (k, q["implex"][k], q["impl"][k])


# ------------------------------------------------------------------------------------------------ 13 views
def _quad_model(mat, ele, *args):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    for i, (x, y) in enumerate(QUAD, 1):
        ops.node(i, x, y)
        ops.fix(i, 1, 1)
    ops.nDMaterial(*mat)
    ops.element(ele, 1, 1, 2, 3, 4, *args)
    _analysis()


def _quad_impose(exx, eyy):
    for i, (x, y) in enumerate(QUAD, 1):
        ops.setNodeDisp(i, 1, exx * x, "-commit")
        ops.setNodeDisp(i, 2, eyy * y, "-commit")
    return ops.analyze(1)


@pytest.mark.parametrize("lode", ["mc", "mn"])
def test_plane_strain_biaxial(lode):
    """T13a: quad PlaneStrain, an isochoric biaxial path (eps_xx = +e, eps_yy = -e) to 20 % in 200 steps from the
    isotropic 200 state (Lode x = 0: s_zz = 0): rc 0, regime 2 at the end, sigma_1 - sigma_3 = (2 / sqrt3) q_f(0)
    within 1e-6 (mc: (2 / sqrt3) qf0 cos(th_max), mn: (2 / sqrt3) qf0)."""
    _quad_model(_mat(extra=("-lodeShape", lode)), "quad", 1.0, "PlaneStrain", 1)
    for k in range(1, 201):
        e = 1.0e-3 * k
        assert _quad_impose(e, -e) == 0, k
    sxx, syy, sxy = _resp("stress")
    assert abs(sxy) <= 1.0e-9 and _resp("regime")[0] == REG_FAILURE
    want = 2.0 / math.sqrt(3.0) * QF_X0[lode]
    assert abs(abs(sxx - syy) - want) <= 1.0e-6 * want, (sxx - syy, want)
    ops.wipe()


def test_plane_stress_and_axisymmetric_reach_failure():
    """T13b: quad PlaneStress (stress-free start, the condensed sigma_33 = 0 view) under in-plane compression and
    bbarQuad (the AxiSymmetric2D view, 4 components, -sig0 200) under (eps_11, eps_22) = (+e/2, -e) with eps_33 = 0
    reach failure with rc 0 at every step; the bbarQuad end state is on the failure surface, Theta(x) q = qf0 within
    1e-12 (Theta and q of the 4-component stress by ladruno_hs_reference.invariants_and_lode_grad; the path is not an
    isochoric TXC, eps_33 = 0, so q itself is qf0 / Theta(x))."""
    _quad_model(_mat(sig0=None), "quad", 1.0, "PlaneStress", 1)
    for k in range(1, 201):
        assert _quad_impose(0.25e-3 * k, -1.0e-3 * k) == 0, k
    assert _resp("regime")[0] == REG_FAILURE
    ops.wipe()
    _quad_model(_mat(), "bbarQuad", 1.0, 1)
    for k in range(1, 101):
        e = 1.0e-3 * k
        assert _quad_impose(0.5 * e, -e) == 0, k
    s = _resp("stress")
    assert len(s) == 4 and _resp("regime")[0] == REG_FAILURE
    _, q, _, th, _, _ = ref.invariants_and_lode_grad(_params(), -np.array([s[0], s[1], s[2], s[3], 0.0, 0.0]))
    assert abs(th * q - QF0) <= 1.0e-12 * QF0, (th, q, s)
    ops.wipe()


def test_platefiber_reaches_failure():
    """T13c: ShellMITC4 + LayeredShell (the PlateFiber view), stress-free start, in-plane compression on fully
    prescribed nodes: rc 0 at every step and regime 2 at the end (the condensed sigma_33 = 0 Newton)."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.nDMaterial(*_mat(sig0=None))
    ops.section("LayeredShell", 1, 3, 1, 0.1, 1, 0.1, 1, 0.1)
    for i, (x, y) in enumerate(QUAD, 1):
        ops.node(i, x, y, 0.0)
        ops.fix(i, 1, 1, 1, 1, 1, 1)
    ops.element("ShellMITC4", 1, 1, 2, 3, 4, 1)
    _analysis()
    for k in range(1, 201):
        for i, (x, y) in enumerate(QUAD, 1):
            ops.setNodeDisp(i, 1, 0.25e-3 * k * x, "-commit")
            ops.setNodeDisp(i, 2, -1.0e-3 * k * y, "-commit")
        assert ops.analyze(1) == 0, k
    reg = [float(v) for v in ops.eleResponse(1, "material", 1, "fiber", 1, "regime")]
    assert reg[0] == REG_FAILURE, reg
    ops.wipe()


# ------------------------------------------------------------------------------------------------ 14 c_inc recipe
def test_cinc_recipe_column():
    """T14: a column of 10 stdBricks (y 0 .. -10), phi 0, c_ref 10, c_inc 2, y_ref 0 through the recipe (setParameter
    c per element at its centroid, before the first step); a uniform simple shear (gamma_xz) to 30 %: each element's
    tau_max = 2 c(y_c) cos(th_max) / sqrt3 within 1e-9 (mc; Tresca c(y_c) within 1e-4), and strengthReduction v(3) and
    cohesion read c(y_c) = c_ref + c_inc (y_ref - y_c) exactly."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    coords = {}
    for j in range(11):
        for i, (x, z) in enumerate([(0.0, 0.0), (0.0, 1.0), (1.0, 1.0), (1.0, 0.0)], 1):   # det J > 0
            tag = 4 * j + i
            coords[tag] = (x, -float(j), z)
            ops.node(tag, *coords[tag])
            ops.fix(tag, 1, 1, 1)
    ops.nDMaterial(*_mat(c=10.0))
    for e in range(1, 11):
        b, t = 4 * e, 4 * (e - 1)            # bottom (y = -e) and top (y = -(e - 1)) layers
        ops.element("stdBrick", e, b + 1, b + 2, b + 3, b + 4, t + 1, t + 2, t + 3, t + 4, 1)
    _analysis()
    c_ref, c_inc, y_ref = 10.0, 2.0, 0.0
    want_c = {}
    for e in range(1, 11):
        nn = ops.eleNodes(e)
        y = sum(ops.nodeCoord(n, 2) for n in nn) / len(nn)
        want_c[e] = c_ref + c_inc * max(0.0, y_ref - y)
        ops.setParameter("-val", want_c[e], "-ele", e, "c")
    tau = {e: 0.0 for e in want_c}
    nodes = [(n, coords[n]) for n in sorted(coords)]
    for k in range(1, 301):
        assert _impose((0.0, 0.0, 0.0, 0.0, 0.0, 1.0e-3 * k), nodes) == 0, k
        for e in tau:
            tau[e] = max(tau[e], abs(_resp("stress", e)[5]))
    for e, c in want_c.items():
        want = 2.0 * c * math.cos(TH_MAX) / math.sqrt(3.0)
        assert abs(tau[e] - want) <= 1.0e-9 * want, (e, tau[e], want)
        assert abs(tau[e] / c - 1.0) <= 1.0e-4
        assert _resp("strengthReduction", e)[3] == c and _resp("cohesion", e) == [c], e
    ops.wipe()


def _recipe_route(phi, start, c_parse, c_set, stage):
    """A stdBrick parsed with the start options `start` (stage 0: with -stage 0); setParameter c (when c_set) before
    the first step (stage 0: then the 0 -> 1 flip); then 20 simple-shear steps (gamma_xz 5e-4 each). Returns the hex
    bits before the first step (after the flip at stage 0) and after the steps."""
    _cube(_mat(c=c_parse, phi=phi, sig0=None, extra=(*start, "-stage", 0) if stage == 0 else start))
    if c_set is not None:
        ops.setParameter("-val", c_set, "-ele", 1, "c")
    if stage == 0:
        ops.updateMaterialStage("-material", 1, "-stage", 1)
    out = {k: [v.hex() for v in _resp(k)] for k in ("gamma_p", "pp", "stress")}
    out["rc"] = [_impose((0.0, 0.0, 0.0, 0.0, 0.0, 5.0e-4 * k)) for k in range(1, 21)]
    out["stress_end"] = [v.hex() for v in _resp("stress")]
    out["gamma_p_end"] = [v.hex() for v in _resp("gamma_p")]
    out["regime_end"] = _resp("regime")
    out["cohesion"] = _resp("cohesion")
    ops.wipe()
    return out


@pytest.mark.parametrize("phi, start", [(0.0, ("-sig03", 100.0, 80.0, 80.0)), (25.0, ("-sig03", 100.0, 50.0, 50.0)),
                                        (25.0, ("-pop", 50.0)),
                                        (25.0, ("-sig0", 100.0, "-OCR", 2.0, "-ocrPath", "k0nc"))])
def test_cinc_recipe_stage0_route(phi, start):
    """T14b (review rounds 1 and 2 of G13): the recipe at stage 0, before updateMaterialStage 1 (the flip seeds
    gamma_p, and p_p at phi > 0, from the c in use); parse c 10 + setParameter c 40 at stage 0 is then bit for bit a
    parse-time c 40 on the same route: gamma_p, pp and the stress after the flip, and the stress and gamma_p after 20
    simple-shear steps (every step rc 0). The starts are the ones whose seed depends on c: an anisotropic -sig03, a
    stress-free -pop (its pre-state is on the K0nc line) and -OCR on -ocrPath k0nc. At stage 1 such a point keeps the
    gamma_p and p_p its constructor seeded from the parse-time c (the 210 plan, "Cohesion increasing with depth").
    Bars: wave-c/part5/r1fix/declarations.md, F4; the last two rows wave-c/part5/r2fix/declarations.md."""
    a = _recipe_route(phi, start, 40.0, None, stage=0)
    b = _recipe_route(phi, start, 10.0, 40.0, stage=0)
    assert a["rc"] == [0] * 20 and b["rc"] == [0] * 20, (a["rc"], b["rc"])
    assert a == b, (phi, a, b)
    assert b["cohesion"] == [40.0]
    assert float.fromhex(a["gamma_p"][0]) > 0.0   # an anisotropic pre-state: the seeded gamma_p depends on c


@pytest.mark.parametrize("start", [("-sig0", 100.0), ("-sig03", 100.0, 100.0, 100.0), ()],
                         ids=["sig0", "sig03_iso", "stress_free"])
def test_cinc_recipe_stage1_at_phi0(start):
    """T14c (review round 2 of G13): at phi = 0 a material that starts at stage 1 may take c before its first step from
    an isotropic -sig0 / -sig03 or a stress-free start: p_p = 0 (no cap) and gamma_p = 0 at q = 0 do not depend on c
    (-OCR / -pop are refused at phi 0), so parse c 10 + setParameter c 40 is bit for bit a parse-time c 40: gamma_p,
    pp and the stress before the first step, and the stress and gamma_p after 20 simple-shear steps (every step rc 0,
    the last one plastic). At phi > 0 the stage-0 route is the rule (T14b). Bars: wave-c/part5/r2fix/declarations.md."""
    a = _recipe_route(0.0, start, 40.0, None, stage=1)
    b = _recipe_route(0.0, start, 10.0, 40.0, stage=1)
    assert a["rc"] == [0] * 20 and b["rc"] == [0] * 20, (a["rc"], b["rc"])
    assert a == b, (start, a, b)
    assert b["cohesion"] == [40.0]
    assert float.fromhex(a["gamma_p"][0]) == 0.0 and float.fromhex(a["pp"][0]) == 0.0, a
    assert a["regime_end"][0] in (REG_SHEAR, REG_FAILURE), a["regime_end"]


# ------------------------------------------------------------------------------------------------ 15 Undrained B
def test_undrained_b_fluid_solid_porous():
    """T15: stdBrick + FluidSolidPorous(LadrunoHS phi 0, combined bulk 2.2e6), sigma_3 = 200 held, axial displacement
    control to 5 % (CIU; the pore pressure on through updateMaterialStage of the FSP tag): p' within 0.1 % of 200 and q
    within 0.1 % of the closed form q(eps_q) (eps_q = 2 / 3 (eps_a - eps_r) of the soil strain; s = 1 and p decoupled,
    so the isochoric relation holds for any TXC strain path). p' and q from the FSP material 'stress' response (the
    soil's committed effective stress), never a forwarded HS response."""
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
    for n in (3, 6, 7):
        ops.equalDOF(2, n, 1)
    for n in (3, 7, 8):
        ops.equalDOF(4, n, 2)
    for n in (6, 7, 8):
        ops.equalDOF(5, n, 3)
    ops.nDMaterial(*_mat(tag=2))
    ops.nDMaterial("FluidSolidPorous", 1, 3, 2, 2.2e6)
    ops.element("stdBrick", 1, *range(1, 9), 1)
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, -200.0, 0.0, 0.0)
    ops.load(4, 0.0, -200.0, 0.0)
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    ops.load(5, 0.0, 0.0, -1.0)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-9, 50, 0)
    ops.algorithm("Newton")
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    ops.integrator("DisplacementControl", 5, 3, -0.05 / 100)
    ops.analysis("Static")
    for k in range(1, 101):
        assert ops.analyze(1) == 0, k
    s = [float(v) for v in ops.eleResponse(1, "material", 1, "stress")]
    e = [float(v) for v in ops.eleResponse(1, "material", 1, "strain")]
    pm, q = _pq(s)
    eq = 2.0 / 3.0 * (-e[2] + 0.5 * (e[0] + e[1]))
    q_cf = _iso_q(eq)
    assert abs(pm / 200.0 - 1.0) <= 1.0e-3, pm
    assert abs(q / q_cf - 1.0) <= 1.0e-3, (q, q_cf, eq)
    assert -e[2] > 0.049
    ops.wipe()
