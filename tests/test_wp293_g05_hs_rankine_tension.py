"""WP-310 G05 -- a principal-stress (Rankine) tension cutoff as an option: `-tension mean|rankine`.

Gap G05 of the LadrunoHS gap assessment (validation repo `validation/gap-assessment/GAPS.md`): the shipped tension cut
acts on the MEAN stress, p >= max(p_min - a, -sigma_t), so with c' > 0 a tensile principal stress survives. Measured on
the before build b3119501c (scratch wave-c/G05, criteria declared before the runs): probe A (uniaxial extension, TXE)
reaches sigma_max = +13.73 kPa at p = 0, probe B (plane-strain shear, Lode x = 0) +8.26 kPa without ever entering the
tension regime; c = 0 decks are not affected (sigma_max <= 2 p_min).

What changed (owner questions decided by the spec's recommendations: Q1 (c) Lode-frozen radial flow now, a
`-tension principal` reserved; Q2 (a) the hardening cap acts in the corner; Q3 (a) the plane is exact at the kernel's
smoothed sigma_3 = p - k3(x) q; Q4 (a) the mean-mode cap hole is a follow-up (closed by WP-1368); Q5 (a) active only while
-sigma_t > p_min - a):
  * `-tension rankine`: sigma_3 >= -sigma_t enforced after the cone regimes (cone first: the corner-first order is
    non-unique and jumps, quirk WP-310-hs-rankine-corner-first-is-non-unique); solve_rankine_corner returns from the
    committed state in the first mode that closes: apex, T0, TS, TF, TC, TSC, TFC; regime 6 (TENSION).
  * The same plane at the -substep projection and at the stage-1 projection (projectInitialStress).
  * `-tension mean` (default): bit for bit the shipped cut (tension_p_cut's default arm is the old expression).
    WP-1368 (issue 1368) later let the cap harden at that cut: probe D moves, probes A and B do not.
  * Wire: slot 30 bit 12, kSlot30KnownBits 0xFFF -> 0x1FFF; 90 doubles (unchanged). A pre-G05 binary refuses a
    Rankine database (its mask; test_wp293_g10_hssmall_conventions.py::test_slot30_unknown_bit_is_refused[12] passes on
    the before build).

Bars (scratch wave-c/G05/declarations_after.md, fixed before the first after run). ALLOW = 8.5e-5 q is the supremum
over x of k3_exact - k3_kernel (8.494e-5 over 40,001 x): a property of the formula, applied to the EXACT eigenvalue
only. The kernel's own sigma_3 is held at 1e-9 scale (critic item 3). The before-probe declaration "present <= 1e-6 kPa"
on the exact eigenvalue is missed by design at x != +-1 under Q3 (a): the prototype's 2.584e-3 kPa on probe B equals
(k3_exact - k3_kernel)(x = 0) q exactly. That is a reported miss, not a widened tolerance.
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
ALLOW = 8.5e-5          # x q: sup_x (k3_exact - k3_kernel), the Lode smoothing of the kernel's sigma_3
TIGHT = 1.0e-9          # x scale
RTOL, ATOL = 1.0e-11, 1.0e-10   # the mirror bars of test_ladruno_hs_material.py
REG_TENSION, REG_REFUSED = 6, -1
# before-build values (b3119501c probe A / B maxima; c03f40669 for T-STAGE, scratch wave-c/G05/pins_before.py)
MEAN_A_MAX = "0x1.b76ced7444602p+3"     # +13.732 kPa
MEAN_B_MAX = "0x1.086266651c7d7p+3"     # +8.262 kPa
MEAN_STAGE_STRESS = ["-0x1.4000000000000p+3", "-0x1.4000000000000p+3", "-0x1.4000000000000p+3",
                     "0x1.6528ab2d0ea7ap+4", "-0x0.0p+0", "-0x0.0p+0"]
D_M = 7.943282347242822e-4


def _mat(c=20.0, psi=0.0, sig0=20.0, extra=(), cls="LadrunoHS"):
    return [cls, 1, 30000.0, 30000.0, 90000.0, 0.5, c, 30.0, psi, "-nu", 0.2, "-pref", 100.0, "-Rf", 0.9,
            "-sig03", sig0, sig0, sig0, *extra]


def _params(c=20.0, psi=0.0, sigma_t=0.0, lode="mc", mode="rankine"):
    return ref.HSParams(30000.0, 30000.0, 90000.0, 0.5, c, 30.0, psi, nu_ur=0.2, p_ref=100.0, Rf=0.9,
                        sigma_t=sigma_t, lode_shape=lode, ocr_path="auto_iso", tension_mode=mode)


def _analysis():
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-12, 10, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")


def _cube(mat):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for i, xyz in enumerate(CUBE, 1):
        ops.node(i, *map(float, xyz))
        ops.fix(i, 1, 1, 1)
    ops.nDMaterial(*mat)
    ops.element("stdBrick", 1, *range(1, 9), 1)
    _analysis()


def _impose(exx, eyy):
    for i, (x, y, _z) in enumerate(CUBE, 1):
        ops.setNodeDisp(i, 1, exx * x, "-commit")
        ops.setNodeDisp(i, 2, eyy * y, "-commit")
        ops.setNodeDisp(i, 3, 0.0, "-commit")
    return ops.analyze(1)


def _snap():
    g = lambda w: [float(v) for v in ops.eleResponse(1, "material", 1, w)]  # noqa: E731
    return {"stress": g("stress"), "tangent": g("tangent"), "gamma_p": g("gamma_p"), "p_p": g("p_p"),
            "regime": g("regime")}


PATHS = {"A": (lambda t: (t, 0.0), 200, 4.0e-3), "B": (lambda t: (t, -t), 400, 1.0e-2)}


def _run(mat, key, n=None):
    path, nsteps, tmax = PATHS[key] if key in PATHS else (PATHS["A"][0], 200, 4.0e-3)
    _cube(mat)
    rows = []
    for k in range(1, (n or nsteps) + 1):
        rc = _impose(*path(tmax * k / nsteps))
        r = _snap()
        r["rc"] = rc
        rows.append(r)
    ops.wipe()
    return rows


def _tensor(v):
    return np.array([[v[0], v[3], v[5]], [v[3], v[1], v[4]], [v[5], v[4], v[2]]])


def _smax(v):
    return float(np.linalg.eigvalsh(_tensor(v))[-1])


def _scale(v):
    return max(1.0, max(abs(a) for a in v))


def _s3_kernel(p, v):
    """The kernel's minor stress p - k3(x) q (compression +) of an OpenSees stress, through the mirror's formulas on
    the principal values (no Voigt-order convention involved)."""
    ev = -np.linalg.eigvalsh(_tensor(v))
    return ref.rankine_sigma3(p, np.array([ev[0], ev[1], ev[2], 0.0, 0.0, 0.0]))


def _q(v):
    ev = np.linalg.eigvalsh(_tensor(v))
    return math.sqrt(0.5 * ((ev[0] - ev[1]) ** 2 + (ev[1] - ev[2]) ** 2 + (ev[2] - ev[0]) ** 2))


def _check_bound(rows, p, sigma_t=0.0, exact_txe=False):
    for k, r in enumerate(rows, 1):
        s = r["stress"]
        assert r["rc"] == 0, (k, r["rc"])
        assert r["regime"][0] != REG_REFUSED, k
        bar = sigma_t + (0.0 if exact_txe else ALLOW * _q(s)) + TIGHT * _scale(s)
        assert _smax(s) <= bar, (k, _smax(s), bar, s)
        assert _s3_kernel(p, s) >= -sigma_t - TIGHT * _scale(s), (k, _s3_kernel(p, s), s)


def _mirror_run(p, key):
    path, nsteps, tmax = PATHS[key]
    st = ref.initialize_state_from_stress(p, np.array([20.0, 20.0, 20.0, 0.0, 0.0, 0.0]))
    for k in range(1, nsteps + 1):
        exx, eyy = path(tmax * k / nsteps)
        st, _, reg = ref.return_map_3d(p, st, np.array([-exx, -eyy, 0.0, 0.0, 0.0, 0.0]))
        assert reg != "refused", k
    return -st.sig, st.p_p


def _hex(rows, w):
    return [[v.hex() for v in r[w]] for r in rows]


# ------------------------------------------------------------------------------------------------ T-A / T-B / T-ST5
@pytest.mark.parametrize("case", ["A", "A_st5"])
def test_probe_a_txe_cut(case):
    """T-A (and T-ST5 on A): uniaxial extension from an isotropic 20 kPa state, c 20. At TXE (x = -1) k3 is exact, so
    the exact sigma_max is held at sigma_t with no allowance; the cut binds at the end (|sigma_max - sigma_t| at 1e-9)."""
    st = 5.0 if case.endswith("st5") else 0.0
    extra = ("-tension", "rankine") + (("-sigmat", st) if st else ())
    rows = _run(_mat(extra=extra), "A")
    p = _params(sigma_t=st)
    _check_bound(rows, p, sigma_t=st, exact_txe=True)
    assert sum(r["regime"][0] == REG_TENSION for r in rows) >= 1
    last = rows[-1]["stress"]
    assert abs(_smax(last) - st) <= TIGHT * _scale(last), (_smax(last), st)
    sig_m, _ = _mirror_run(p, "A")
    np.testing.assert_allclose(last, sig_m, rtol=RTOL, atol=ATOL)


@pytest.mark.parametrize("case", ["mc", "mn", "psi10", "st5"])
def test_probe_b_intermediate_lode(case):
    """T-B, T-B-mn, T-B-psi, T-ST5 on B: plane-strain shear (Lode x = 0), the case the mean cut never sees (before:
    +8.26 kPa in the shear+cap regime). The kernel's sigma_3 is held at 1e-9; the exact eigenvalue within ALLOW q. The
    corner with the hardening cap (TSC) carries the path: p_p strictly increases over the tension steps."""
    lode = "mn" if case == "mn" else "mc"
    psi = 10.0 if case == "psi10" else 0.0
    st = 5.0 if case == "st5" else 0.0
    extra = ["-tension", "rankine", "-lodeShape", lode] + (["-sigmat", st] if st else [])
    rows = _run(_mat(psi=psi, extra=extra), "B")
    p = _params(psi=psi, sigma_t=st, lode=lode)
    _check_bound(rows, p, sigma_t=st)
    ten = [k for k, r in enumerate(rows) if r["regime"][0] == REG_TENSION]
    assert ten, "no tension step"
    for a, b in zip(ten, ten[1:]):
        if b == a + 1:
            assert rows[b]["p_p"][0] > rows[a]["p_p"][0], (a, b, rows[a]["p_p"], rows[b]["p_p"])
    sig_m, pp_m = _mirror_run(p, "B")
    np.testing.assert_allclose(rows[-1]["stress"], sig_m, rtol=RTOL, atol=ATOL)
    np.testing.assert_allclose(rows[-1]["p_p"][0], pp_m, rtol=RTOL, atol=ATOL)


# ------------------------------------------------------------------------------------------------ T-D
def test_probe_d_cap_case():
    """T-D: a near-stress-free start (-sig03 0.5) and one pure-shear step. Until WP-1368 the mean mode landed in the
    shear+cap regime at p = -0.16 kPa, below its own cut, with sigma_max = +7.01 kPa (the mean-mode cap hole, follow-up
    G05-F1). Since WP-1368 (issue 1368) that return is handed to the mean cut with the hardening cap: regime 6, p = 0,
    sigma_max = +6.8555 kPa, equal to the mirror. Rankine returns in the tension regime inside the plane."""
    rows = {}
    for mode in ("mean", "rankine"):
        _cube(_mat(sig0=0.5, extra=("-tension", mode)))
        rc = _impose(D_M / math.sqrt(2.0), -D_M / math.sqrt(2.0))
        rows[mode] = dict(_snap(), rc=rc)
        ops.wipe()
    m = rows["mean"]
    assert m["rc"] == 0 and m["regime"][0] == REG_TENSION, m["regime"]
    assert abs(sum(m["stress"][:3])) / 3.0 <= 1.0e-9, m["stress"]
    assert abs(_smax(m["stress"]) - 6.8555) <= 1.0e-4, _smax(m["stress"])
    pm = _params(mode="mean")
    st0 = ref.initialize_state_from_stress(pm, np.array([0.5, 0.5, 0.5, 0.0, 0.0, 0.0]))
    d = D_M / math.sqrt(2.0)
    st1, _, _ = ref.return_map_3d(pm, st0, np.array([-d, d, 0.0, 0.0, 0.0, 0.0]))
    np.testing.assert_allclose(m["stress"], -st1.sig, rtol=RTOL, atol=ATOL)
    r = rows["rankine"]
    assert r["rc"] == 0 and r["regime"][0] == REG_TENSION, r["regime"]
    s = r["stress"]
    assert _smax(s) <= ALLOW * _q(s) + TIGHT * _scale(s), _smax(s)
    assert _s3_kernel(_params(), s) >= -TIGHT * _scale(s)


# ------------------------------------------------------------------------------------------------ T-ID1 / T-ID2
@pytest.mark.parametrize("key,c", [("A", 20.0), ("B", 20.0), ("A", 0.0)])
def test_default_is_mean_bit_for_bit(key, c):
    """T-ID1: no -tension and -tension mean are the same material, hex for hex (stress, tangent, gamma_p, p_p,
    regime) on every platform, and on Windows the before-build maxima of probes A and B do not move."""
    a = _run(_mat(c=c), key)
    b = _run(_mat(c=c, extra=("-tension", "mean")), key)
    for w in ("stress", "tangent", "gamma_p", "p_p", "regime"):
        assert _hex(a, w) == _hex(b, w), w
    # MEAN_A_MAX / MEAN_B_MAX were recorded on Windows (MSVC build). Zone-A run 48932048125 (Ubuntu, gcc) kept the
    # default == mean identity above hex for hex but ended probe B at 8.262011716349614 = 0x1.086266651c7e5p+3, a
    # few ulps from the Windows pin (probe A matched): a cross-platform round-off difference, not a default change.
    # Owner decision Z1 (2026-12-12): the pinned maxima are compared on Windows only.
    # ci-coverage: partial -- the default == mean hex identity runs everywhere; the MSVC maxima pin is Windows-only
    # (local-only until a Windows CI job exists, WP-143).
    if c > 0.0 and sys.platform == "win32":
        mx = max(_smax(r["stress"]) for r in a)
        assert mx.hex() == (MEAN_A_MAX if key == "A" else MEAN_B_MAX), mx


@pytest.mark.parametrize("key,c,st", [("A", 0.0, 0.0), ("A", 20.0, 40.0), ("B", 20.0, 40.0)])
def test_inactive_rankine_is_mean_bit_for_bit(key, c, st):
    """T-ID2: the plane is active only while -sigma_t > p_min - a (Q5 a). With c 0, or c 20 and sigma_t 40 >= a - p_min
    = 34.54, `-tension rankine` is the mean mode hex for hex."""
    sig = ("-sigmat", st) if st else ()
    a = _run(_mat(c=c, extra=sig), key)
    b = _run(_mat(c=c, extra=sig + ("-tension", "rankine")), key)
    for w in ("stress", "tangent", "gamma_p", "p_p", "regime"):
        assert _hex(a, w) == _hex(b, w), w


# ------------------------------------------------------------------------------------------------ T-WIRE
def _db_slot30(td, base):
    out = []
    for fn in sorted(os.listdir(td)):
        if not fn.startswith(base + ".VECs."):
            continue
        nd = int(fn.split(".")[2])
        if nd < 31:
            continue
        with open(os.path.join(td, fn), "rb") as fh:
            raw = fh.read()
        rec = 4 + 8 * nd
        for k in range((len(raw) - 4) // rec):
            off = 4 + k * rec + 4
            if struct.unpack_from("<4d", raw, off) == (1.0, 30000.0, 30000.0, 90000.0):
                out.append(struct.unpack_from("<d", raw, off + 30 * 8)[0])
    return out


def _save_restore(mat, skeleton, n_save, n_total, td):
    path, nsteps, tmax = PATHS["B"]
    db = os.path.join(td, "g05")
    _cube(mat)
    for k in range(1, n_save + 1):
        assert _impose(*path(tmax * k / nsteps)) == 0
    try:
        ops.database("File", db)
    except Exception as exc:  # noqa: BLE001 - build without FE_Datastore
        ops.wipe()
        pytest.skip(f"database() unsupported in this build: {exc}")
    ops.save(1)
    ops.wipe()
    slot30 = _db_slot30(td, "g05")
    _cube(skeleton)
    ops.database("File", db)
    ops.restore(1)
    rows = []
    for k in range(n_save + 1, n_total + 1):
        assert _impose(*path(tmax * k / nsteps)) == 0
        rows.append(_snap())
    ops.wipe()
    return slot30, rows


def test_wire_roundtrip_into_a_mean_skeleton():
    """T-WIRE: a Rankine run saved after step 120 of probe B (in the TSC corner) and restored into a `-tension mean`
    skeleton continues hex for hex as the uninterrupted Rankine run: the mode came from slot 30 bit 12 (a mean database
    has it clear). Control: the mean run differs on those steps."""
    rk = _mat(extra=("-tension", "rankine"))
    full = _run(rk, "B", n=200)
    mean = _run(_mat(), "B", n=200)
    with tempfile.TemporaryDirectory(prefix="ladruno_g05_", ignore_cleanup_errors=True) as td:
        slot_rk, back = _save_restore(rk, _mat(extra=("-tension", "mean")), 120, 200, td)
    with tempfile.TemporaryDirectory(prefix="ladruno_g05_", ignore_cleanup_errors=True) as td:
        slot_mn, _ = _save_restore(_mat(), _mat(), 120, 121, td)
    assert len(slot_rk) == 8 and all((int(v) >> 12) & 1 == 1 for v in slot_rk), slot_rk
    assert len(slot_mn) == 8 and all((int(v) >> 12) & 1 == 0 for v in slot_mn), slot_mn
    for w in ("stress", "tangent"):
        assert _hex(full[120:], w) == _hex(back, w), w
    assert _hex(mean[120:], "stress") != _hex(back, "stress")


# ------------------------------------------------------------------------------------------------ T-GUARD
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


def test_option_guards(capfd):
    """T-GUARD: a missing or unknown value is refused with its WARNING line; mean and rankine are accepted in either
    order and with the other options (-implex, -substep, -lodeShape mn, -sigmat, LadrunoHSSmall, -contractancy)."""
    capfd.readouterr()
    assert not _accepts(_mat(extra=("-tension",)))
    assert "-tension wants mean or rankine" in capfd.readouterr().err
    assert not _accepts(_mat(extra=("-tension", "principal")))
    assert "unknown -tension 'principal'" in capfd.readouterr().err
    assert _accepts(_mat(extra=("-tension", "mean")))
    assert _accepts(_mat(extra=("-tension", "rankine")))
    base = [v for v in _mat()]
    assert _accepts(base[:9] + ["-tension", "rankine"] + base[9:])          # either order
    assert _accepts(_mat(extra=("-tension", "rankine", "-implex")))
    assert _accepts(_mat(extra=("-substep", 1.0e-4, "-tension", "rankine")))
    assert _accepts(_mat(extra=("-tension", "rankine", "-lodeShape", "mn", "-sigmat", 3.0)))
    hss = ["LadrunoHSSmall", 1, 30000.0, 30000.0, 90000.0, 0.5, 20.0, 30.0, 0.0, 112500.0, 2.0e-4,
           "-sig03", 20.0, 20.0, 20.0, "-tension", "rankine"]
    assert _accepts(hss)
    assert _accepts(_mat(psi=-3.0, extra=("-contractancy", "psi", "-tension", "rankine")))
    assert _accepts(_mat(extra=("-contractancy", "liDafalias", "-tension", "rankine")))


# ------------------------------------------------------------------------------------------------ T-STAGE
def _stage_cube(mode):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for i, xyz in enumerate(CUBE, 1):
        ops.node(i, *map(float, xyz))
        ops.fix(i, 1, 1, 1)
    ops.nDMaterial("LadrunoHS", 1, 30000.0, 30000.0, 90000.0, 0.5, 20.0, 30.0, 0.0, "-nu", 0.2, "-pref", 100.0,
                   "-Rf", 0.9, "-stage", 0, "-tension", mode)
    ops.element("stdBrick", 1, *range(1, 9), 1)
    for tok, v in (("initStress11", -10.0), ("initStress22", -10.0), ("initStress33", -10.0), ("initStress12", 30.0)):
        ops.setParameter("-val", v, "-ele", 1, tok)
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    s = [float(v) for v in ops.eleResponse(1, "material", 1, "stress")]
    reg = float(ops.eleResponse(1, "material", 1, "regime")[0])
    ops.wipe()
    return s, reg


def test_stage1_projection_reaches_the_plane():
    """T-STAGE: a written stage-0 stress with sigma_3 = -20 (normals -10, shear 30) is projected at the 0 -> 1 flip:
    the mean mode cuts it to the failure surface only (sigma_max +12.3 kPa, pinned), Rankine into the plane too."""
    s_mean, _ = _stage_cube("mean")
    assert [v.hex() for v in s_mean] == MEAN_STAGE_STRESS
    s, reg = _stage_cube("rankine")
    assert reg == REG_TENSION, reg
    assert _smax(s) <= ALLOW * _q(s) + TIGHT * _scale(s), (_smax(s), s)
    assert _s3_kernel(_params(), s) >= -TIGHT * _scale(s), s


# ------------------------------------------------------------------------------------------------ T-SUB
def test_substep_driver_keeps_the_plane():
    """T-SUB: `-substep 1e-4` on probe B: the T-B bounds hold and no substep is refused."""
    path, nsteps, tmax = PATHS["B"]
    _cube(_mat(extra=("-tension", "rankine", "-substep", 1.0e-4)))
    rows, refused = [], 0.0
    for k in range(1, nsteps + 1):
        rc = _impose(*path(tmax * k / nsteps))
        r = _snap()
        r["rc"] = rc
        refused += float(ops.eleResponse(1, "material", 1, "substepStats")[2])
        rows.append(r)
    ops.wipe()
    _check_bound(rows, _params())
    assert sum(r["regime"][0] == REG_TENSION for r in rows) >= 1
    assert refused == 0.0, refused


# ------------------------------------------------------------------------------------------------ T-PS
def test_plane_stress_quad_converges():
    """T-PS: a PlaneStress quad (the condensed sigma_33 = 0 Newton) on the probe-A analog converges at every step and
    keeps the in-plane principal stresses within the bound (no bit pin: #1202)."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    for i, (x, y) in enumerate(QUAD, 1):
        ops.node(i, x, y)
        ops.fix(i, 1, 1)
    ops.nDMaterial(*_mat(extra=("-tension", "rankine")))
    ops.element("quad", 1, 1, 2, 3, 4, 1.0, "PlaneStress", 1)
    _analysis()
    for k in range(1, 201):
        t = 4.0e-3 * k / 200
        for i, (x, _y) in enumerate(QUAD, 1):
            ops.setNodeDisp(i, 1, t * x, "-commit")
            ops.setNodeDisp(i, 2, 0.0, "-commit")
        assert ops.analyze(1) == 0, k
        sxx, syy, sxy = (float(v) for v in ops.eleResponse(1, "material", 1, "stress"))
        s = [sxx, syy, 0.0, sxy, 0.0, 0.0]
        assert _smax(s) <= ALLOW * _q(s) + TIGHT * _scale(s), (k, s)
    ops.wipe()


# ------------------------------------------------------------------------------------------------ T-R9
def test_runtime_sigmat_switches_the_plane():
    """T-R9: setParameter sigmat across a - p_min (34.54 here) switches the plane off (40) and on (0) between steps;
    the step after each switch is admissible for the branch in force, never refused."""
    path = PATHS["A"][0]
    p_apex = _params().p_min - _params().a_apex
    _cube(_mat(extra=("-tension", "rankine")))
    k = 0
    for phase, st, n in (("on", None, 30), ("off", 40.0, 5), ("on", 0.0, 5)):
        if st is not None:
            ops.setParameter("-val", st, "-ele", 1, "sigmat")
        for _ in range(n):
            k += 1
            rc = _impose(*path(4.0e-3 * k / 200))
            r = _snap()
            s = r["stress"]
            assert rc == 0 and r["regime"][0] != REG_REFUSED, (k, rc, r["regime"])
            if phase == "off":
                assert -(s[0] + s[1] + s[2]) / 3.0 >= p_apex - TIGHT * _scale(s), (k, s)
            else:
                assert _smax(s) <= ALLOW * _q(s) + TIGHT * _scale(s), (k, s)
                assert _s3_kernel(_params(), s) >= -TIGHT * _scale(s), (k, s)
    ops.wipe()


# ------------------------------------------------------------------------------------------------ mirror
def test_mirror_mode_order_on_the_probe_paths():
    """The mirror (the design prototype v3 ported) on the probe paths: A ends in T0 after one TS step (cone first),
    B is carried by TSC; the mean and inactive cases never call the corner."""
    for key, want in (("A", {-1, 1, 2}), ("B", {-1, 5})):
        p = _params()
        path, nsteps, tmax = PATHS[key]
        st = ref.initialize_state_from_stress(p, np.array([20.0, 20.0, 20.0, 0.0, 0.0, 0.0]))
        modes = []
        for k in range(1, nsteps + 1):
            exx, eyy = path(tmax * k / nsteps)
            st, _, _ = ref.return_map_3d(p, st, np.array([-exx, -eyy, 0.0, 0.0, 0.0, 0.0]), rankine_mode=modes)
        assert set(modes) == want, (key, sorted(set(modes)))
    for p in (_params(mode="mean"), _params(c=0.0), _params(sigma_t=40.0)):
        modes = []
        st = ref.initialize_state_from_stress(p, np.array([20.0, 20.0, 20.0, 0.0, 0.0, 0.0]))
        ref.return_map_3d(p, st, np.array([-4.0e-3, 0.0, 0.0, 0.0, 0.0, 0.0]), rankine_mode=modes)
        assert modes == []
    assert ref.tension_p_cut(_params(mode="mean")) == max(_params().p_min - _params().a_apex, -0.0)
