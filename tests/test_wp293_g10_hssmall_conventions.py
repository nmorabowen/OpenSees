"""WP-310 G10 -- LadrunoHSSmall primary-loading conventions against PLAXIS HSsmall.

Gap G10 of the LadrunoHS gap assessment (validation repo `validation/gap-assessment/GAPS.md`) has four items.
Measured on b3119501c (scratch wave-c/G10, criteria declared before the runs):
  (1) the shear-hardening law keeps 2 q / Eurref under -smallStrain (PLAXIS: "Eur is replaced by Et", per the
      validation inventory): drained TXC from -sig0 100 -OCR 4 (cap off), set A (G0 = 3 Gur, gamma07 1e-4):
      E50_HSsmall / E50_HS = 1.0083, initial secant ratio at eps_a = 1e-5 1.638;
  (2) gamma07 on virgin loading, 2 gamma07 after a reversal (Masing doubling): one step 0 -> +gamma07, one step
      back to -gamma07: G / G0 = 1 / 1.385 exactly (no doubling would give 1 / 1.77);
  (3) gamma = sqrt(2 e:e), no way to take a PLAXIS gamma07 (gamma_s = 3/2 eps_q = sqrt(3/2 e:e), eps_a - eps_lat
      in TXC): G / G0 = 0.692252 at PLAXIS gamma_s = gamma07;
  (4) no upper bound on G0ref / Gurref (PLAXIS: at most 20 in Material Models 2026.1, p. 91; 10 in the 2015 edition):
      ratio 15 parsed silently.

What changed (owner questions decided by the spec's recommendations, Q1 (a), Q2 (a), Q3 (a)):
  * (3) `-smallStrainMeasure norm|plaxis` (parse time; slot 30 bit 9 of the wire). `plaxis` reads gamma07 (and a
    runtime `gamma07` update) in PLAXIS's measure: every kernel read goes through HSParams::gamma07_k() =
    gamma07 * kTwoOverSqrt3 (1.1547005383792515, the double nearest 2/sqrt3); `norm` (default) returns gamma07
    itself, so the default is bit for bit the build before. The kernel's history measure is 2 / sqrt3 times the
    published one on every strain path since WP-323 (both read the history in the axes of the strain increment;
    before, only on proportional paths). Needs -smallStrain (or LadrunoHSSmall).
  * (4) a warning at G0ref / Gurref > 10 (inclusive bound), results unchanged, at parse and after a runtime update
    (once per tag and verdict, the WP-282 G22 path); the G22 inert line is byte-identical.
  * (1) and (2): Known Differences rows only, pinned here by characterisation tests (they pass before and after).
  * recvSelf decodes slot 30 by a known-bit mask (kSlot30KnownBits), not by a bound: any bit outside the mask is
    refused (fail closed in any landing order of the later WP-310 bits).

Tolerances, fixed before the first run (scratch wave-c/G10/declarations_after.md): single-step closed forms 1e-12
relative (round-off only; the before probe measured 2e-16); every identity (rescale, copies, database, runtime
update, default) is exact (hex); the oracle parity uses test_ladruno_hs_material.py's bars (rtol 1e-11 / atol 1e-10
on stress); characterisation: E50 ratio 1.0083 within 1e-4, secant ratio 1.638 within 1e-3, Masing 1 / 1.385
within 1e-12.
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

K = 1.1547005383792515          # HSParams::kTwoOverSqrt3, the double nearest 2/sqrt(3) (2/math.sqrt(3) is 1 ulp off)

# Set A of the G10 probe: E50ref Eoedref Eurref m c phi psi
BASE = [30000.0, 30000.0, 90000.0, 0.5, 0.0, 35.0, 5.0]
TAIL = ["-nu", 0.2, "-pref", 100.0, "-Rf", 0.9]
GUR = 90000.0 / (2.0 * (1.0 + 0.2))   # finalize's Gur_ref, same operations: 37500
G0 = 3.0 * GUR                       # 112500
G07 = 1.0e-4
STAGED = ["-sig0", 100.0, "-OCR", 4.0, "-ocrPath", "k0nc", "-stage", 0]   # flipped to 1 after the element
ISO_OC = ["-sig0", 100.0, "-OCR", 4.0]

CUBE = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
SQ = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]

MEASURE_REFUSAL = "-smallStrainMeasure plaxis needs -smallStrain"
RATIO_WARNING = "G0ref / Gurref"
G22_LINE = ("WARNING LadrunoHS (tag 1): G0ref = 30000 <= Gurref = Eurref / (2 (1 + nu_ur)) = 37500: the "
            "small-strain overlay is inert and the material runs as plain HS (WP-282)")   # captured on 05418fc54


def _hss(measure=None, g07=G07, g0=G0, extra=(), tag=1):
    a = ["LadrunoHSSmall", tag, *BASE, g0, g07, *TAIL]
    if measure is not None:
        a += ["-smallStrainMeasure", measure]
    return a + list(extra)


def _hex(v):
    return [float(x).hex() for x in v]


# ------------------------------------------------------------------------------------------------ the cube driver
def _cube(mat, flip=False):
    """One stdBrick unit cube, every DOF prescribed (setNodeDisp -commit): a pure material driver."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for i, xyz in enumerate(CUBE, 1):
        ops.node(i, *map(float, xyz))
        ops.fix(i, 1, 1, 1)
    ops.nDMaterial(*mat)
    ops.element("stdBrick", 1, *range(1, 9), mat[1])
    if flip:
        ops.updateMaterialStage("-material", mat[1], "-stage", 1)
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


_KEYS = ("stress", "strain", "tangent", "G_sec", "gamma_p", "regime")


def _snap():
    return {k: _r(k) for k in _KEYS}


def _txc(e):
    return [-0.5 * e, -0.5 * e, e, 0.0, 0.0, 0.0]


def _mixed_path():
    """Total kernel strain per step (200 steps): isochoric TXC to 1.6e-3 (80 steps; shear yielding from step 48),
    unload to 1.2e-3 (20), reload to 2.2e-3 (50, past the maximum: the Masing split and rejoin), then simple-shear
    cycles gamma_xz 0 -> +2e-4 (10) -> -2e-4 (20) -> +2e-4 (20) at the held axial strain."""
    path, e, g = [], 0.0, 0.0
    for n, de in ((80, 2.0e-5), (20, -2.0e-5), (50, 2.0e-5)):
        for _ in range(n):
            e += de
            path.append(_txc(e))
    for n, dg in ((10, 2.0e-5), (20, -2.0e-5), (20, 2.0e-5)):
        for _ in range(n):
            g += dg
            v = _txc(e)
            v[5] = g
            path.append(v)
    return path


def _run_path(mat, path, flip=True, update=None):
    """Drive the cube along `path`; `update` = (step index, value): a runtime gamma07 on all 8 points before it."""
    _cube(mat, flip=flip)
    rows = []
    for k, eps in enumerate(path):
        if update is not None and k == update[0]:
            ops.setParameter("-val", update[1], "-ele", 1, "gamma07")
        assert _impose(eps) == 0, (mat, k)
        rows.append(_snap())
    ops.wipe()
    return rows


def _assert_rows_identical(a, b, what):
    assert len(a) == len(b)
    for k, (x, y) in enumerate(zip(a, b)):
        for key in _KEYS:
            assert _hex(x[key]) == _hex(y[key]), (what, k, key, x[key], y[key])


def _max_stress_gap(a, b):
    return max(max(abs(u - v) for u, v in zip(x["stress"], y["stress"])) for x, y in zip(a, b))


# ------------------------------------------------------------------------------------------------ 1. closed forms
def test_measure_plaxis_simple_shear_closed_form():
    """P2 after the change: from the staged -OCR 4 -ocrPath k0nc start (isotropic 100 = pref, so s_n = 1; the flip
    seeds gamma_p from the K0nc pre-state, the step stays elastic), ONE step of simple shear to PLAXIS gamma_s =
    gamma07, i.e. gamma_xz = (2/sqrt3) gamma07: tau / (G0ref gamma_xz) = 1 / 1.385 within 1e-12 under plaxis. The
    default at the same strain keeps the kernel measure, 1 / (1 + 0.385 (2/sqrt3)) (the before value)."""
    g = K * G07
    for measure, want in (("plaxis", 1.0 / 1.385), (None, 1.0 / (1.0 + 0.385 * K))):
        _cube(_hss(measure, extra=STAGED), flip=True)
        assert _impose([0.0, 0.0, 0.0, 0.0, 0.0, g]) == 0
        assert _r("regime")[0] == 0.0
        ratio = -_r("stress")[5] / (G0 * g)          # kernel sign: the cube driver negates the strain
        assert abs(ratio / want - 1.0) <= 1.0e-12, (measure, ratio, want)
    ops.wipe()


def test_measure_plaxis_triaxial_point():
    """Isochoric TXC (eps = (-e/2, -e/2, e), every DOF prescribed) from the staged start, one step to e = gamma07 / 1.5,
    i.e. PLAXIS gamma_s = eps_a - eps_lat = gamma07 (kernel gamma = sqrt(3) e): the G_sec response (H = the step's
    deviatoric strain, s at the committed stress) / (G0ref s) = 1 / 1.385 within 1e-12 under plaxis. At TXC the
    kernel's Lode smoothing is endpoint-exact (k3 = 1/3), so its sigma3 is the lateral stress. The factor 2/sqrt3 is
    right off simple shear too. Default: 1 / (1 + 0.385 (2/sqrt3)) at the same strain."""
    e = G07 / 1.5
    for measure, want in (("plaxis", 1.0 / 1.385), (None, 1.0 / (1.0 + 0.385 * K))):
        _cube(_hss(measure, extra=STAGED), flip=True)
        assert _impose(_txc(e)) == 0
        assert _r("regime")[0] == 0.0
        sig = _r("stress")
        assert sig[0] == sig[1] and sig[2] < sig[0] < 0.0, sig          # axial z the major compression
        s = math.sqrt(-sig[0] / 100.0)                                   # ((sigma3 + a) / pref)^m, a = 0, m = 0.5
        ratio = _r("G_sec")[0] / (G0 * s)
        assert abs(ratio / want - 1.0) <= 1.0e-12, (measure, ratio, want)
    ops.wipe()


# ------------------------------------------------------------------------------------------------ 2. rescale identity
def test_measure_plaxis_equals_scaled_gamma07():
    """`plaxis` with gamma07 = g is `norm` with gamma07 = g * kTwoOverSqrt3, bit for bit (stress, strain, tangent,
    G_sec, gamma_p, regime at every step), on the mixed path: virgin TXC, a reversal, a reload past the maximum (the
    Masing split and rejoin; the oracle below confirms the path crosses it), then simple-shear cycles. Control: the
    unscaled norm run differs (the option is not a no-op)."""
    path = _mixed_path()
    pl = _run_path(_hss("plaxis", extra=STAGED), path)
    sc = _run_path(_hss(None, g07=G07 * K, extra=STAGED), path)
    _assert_rows_identical(pl, sc, "plaxis vs scaled norm")
    un = _run_path(_hss(None, extra=STAGED), path)
    assert _max_stress_gap(pl, un) > 1.0e-2, _max_stress_gap(pl, un)
    regimes = {int(r["regime"][0]) for r in pl}
    assert {0, 1} <= regimes, regimes


def _oracle_params(measure):
    return ref.HSParams(*BASE, nu_ur=0.2, p_ref=100.0, Rf=0.9, OCR=4.0, use_small_strain=True, G0_ref=G0,
                        gamma_07=G07, ocr_path="k0nc", ss_measure=measure)


def test_measure_plaxis_oracle_parity():
    """The mirror moves with the kernel: tests/ladruno_hs_reference.py with ss_measure="plaxis" (HSParams.gamma07_k)
    follows the binary along the mixed path from the staged start (stage_transition_state), at
    test_ladruno_hs_material.py's bars (stress rtol 1e-11 / atol 1e-10, gamma_p 1e-12, p_p 1e-10), fed the strain
    the material received. The oracle's virgin flag goes True -> False (the reversal) -> True (the rejoin past the
    maximum), so the path does run the Masing split."""
    p = _oracle_params("plaxis")
    st = ref.stage_transition_state(p, np.array([100.0, 100.0, 100.0, 0.0, 0.0, 0.0]))
    _cube(_hss("plaxis", extra=STAGED), flip=True)
    virgin = [st.is_virgin]
    for k, eps in enumerate(_mixed_path()):
        assert _impose(eps) == 0
        eps_mat = -np.array(_r("strain"))
        st, _, _ = ref.return_map_3d(p, st, eps_mat)
        virgin.append(st.is_virgin)
        np.testing.assert_allclose(_r("stress"), -st.sig, rtol=1e-11, atol=1e-10, err_msg=f"step {k}")
        assert abs(_r("gamma_p")[0] - st.gamma_p) < 1e-12, k
        assert abs(_r("p_p")[0] - st.p_p) < 1e-10, k
    ops.wipe()
    flips = [(a, b) for a, b in zip(virgin, virgin[1:]) if a != b]
    assert (True, False) in flips and (False, True) in flips, flips


def test_measure_norm_is_the_default():
    """`-smallStrainMeasure norm` is the default: bit for bit the run without the option on the mixed path, and the
    material's Print gains a measure line only under plaxis (a default printModel is unchanged)."""
    path = _mixed_path()
    _assert_rows_identical(_run_path(_hss("norm", extra=STAGED), path), _run_path(_hss(None, extra=STAGED), path),
                           "norm vs no option")
    with tempfile.TemporaryDirectory(prefix="ladruno_g10_") as td:
        out = {}
        for measure in (None, "norm", "plaxis"):
            _cube(_hss(measure, extra=STAGED), flip=True)
            f = os.path.join(td, f"pm_{measure}.txt")
            ops.printModel("-file", f)
            ops.wipe()
            with open(f, encoding="utf-8", errors="replace") as fh:
                out[measure] = fh.read()
    assert "measure" not in out[None] and "measure" not in out["norm"]
    assert "measure=plaxis" in out["plaxis"], out["plaxis"]


# ------------------------------------------------------------------------------------------------ 3. runtime gamma07
def test_measure_setparameter_gamma07():
    """A runtime `gamma07` (id 9) is read in the material's measure: plaxis built with 2e-4 and set to 1e-4 at step 30
    (all 8 points, `setParameter -val`) equals norm built with 2e-4 K and set to 1e-4 K, bit for bit; control: norm
    set to 1e-4 differs."""
    path = _mixed_path()
    pl = _run_path(_hss("plaxis", g07=2.0e-4, extra=STAGED), path, update=(30, 1.0e-4))
    sc = _run_path(_hss(None, g07=2.0e-4 * K, extra=STAGED), path, update=(30, 1.0e-4 * K))
    _assert_rows_identical(pl, sc, "runtime gamma07")
    un = _run_path(_hss(None, g07=2.0e-4, extra=STAGED), path, update=(30, 1.0e-4))
    assert _max_stress_gap(pl, un) > 1.0e-2


# ------------------------------------------------------------------------------------------------ 4. guards
_GUARD_CASES = [
    # (name, material args after "nDMaterial", accepted)
    ("hs_plaxis", ["LadrunoHS", 1, *BASE, *TAIL, "-smallStrainMeasure", "plaxis"], False),
    ("hs_norm", ["LadrunoHS", 1, *BASE, *TAIL, "-smallStrainMeasure", "norm"], True),
    ("hss_plaxis", _hss("plaxis"), True),
    ("hss_norm", _hss("norm"), True),
    ("hss_unknown", _hss("foo"), False),
    ("hss_missing", _hss(None) + ["-smallStrainMeasure"], False),
    ("plaxis_before_smallStrain", ["LadrunoHS", 1, *BASE, *TAIL, "-smallStrainMeasure", "plaxis",
                                   "-smallStrain", G0, G07], True),
    ("plaxis_after_smallStrain", ["LadrunoHS", 1, *BASE, *TAIL, "-smallStrain", G0, G07,
                                  "-smallStrainMeasure", "plaxis"], True),
    ("plaxis_hssmall_alias", ["LadrunoHS", 1, *BASE, *TAIL, "-hssmall", G0, G07, "-smallStrainMeasure", "plaxis"],
     True),
    ("plaxis_implex", _hss("plaxis", extra=["-implex"]), True),
]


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


@pytest.mark.parametrize("name,mat,accepted", _GUARD_CASES, ids=[c[0] for c in _GUARD_CASES])
def test_measure_guards(name, mat, accepted, capfd):
    """plaxis needs -smallStrain (or -hssmall, or LadrunoHSSmall), in either option order; norm is accepted on plain
    HS (the default); an unknown or missing value is refused."""
    capfd.readouterr()
    assert _accepts(mat) is accepted, name
    if name == "hs_plaxis":
        assert MEASURE_REFUSAL in capfd.readouterr().err


def _tcl(script):
    with tempfile.TemporaryDirectory(prefix="ladruno_g10_tcl_") as td:
        f = os.path.join(td, "g10.tcl")
        with open(f, "w") as fh:
            fh.write(script)
        r = subprocess.run([_EXE, f], stdin=subprocess.DEVNULL, capture_output=True, text=True,
                           encoding="utf-8", errors="replace", timeout=120)
    return r.returncode, r.stdout + r.stderr


@pytest.mark.skipif(not _HAVE_EXE, reason="OpenSees.exe not in the dist")
def test_measure_guards_and_ratio_warning_tcl():
    """The Tcl interpreter gives the same verdicts as OpenSeesPy (one parser, parseLadrunoHSCommon), and prints the
    G0ref / Gurref warning at ratio 15 (not at 10)."""
    lines = ["model basic -ndm 3 -ndf 3"]
    for k, (name, mat, _) in enumerate(_GUARD_CASES, 1):
        args = " ".join(str(a) for a in [mat[0], 100 + k] + mat[2:])
        lines.append(f'if {{[catch {{nDMaterial {args}}}]}} {{puts "V {name} REFUSED"}} else {{puts "V {name} ACCEPTED"}}')
    lines.append('puts "R15 BEGIN"')
    lines.append("nDMaterial " + " ".join(str(a) for a in _hss(None, g0=15.0 * GUR, tag=301)))
    lines.append('puts "R15 END"')
    lines.append('puts "R10 BEGIN"')
    lines.append("nDMaterial " + " ".join(str(a) for a in _hss(None, g0=10.0 * GUR, tag=302)))
    lines.append('puts "R10 END"')
    rc, out = _tcl("\n".join(lines) + "\n")
    assert rc == 0, out[-3000:]
    for name, _, accepted in _GUARD_CASES:
        assert f"V {name} {'ACCEPTED' if accepted else 'REFUSED'}" in out, (name, out[-3000:])
    r15 = out.split("R15 BEGIN", 1)[1].split("R15 END", 1)[0]
    r10 = out.split("R10 BEGIN", 1)[1].split("R10 END", 1)[0]
    assert RATIO_WARNING in r15 and "> 10" in r15, out[-3000:]
    assert "WARNING" not in r10, r10


# ------------------------------------------------------------------------------------------------ 5. copies and wire
def _quad_path(mat, view, path):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    for i, xy in enumerate(SQ, 1):
        ops.node(i, *xy)
        ops.fix(i, 1, 1)
    ops.nDMaterial(*mat)
    ops.element("quad", 1, 1, 2, 3, 4, 1.0, view, 1)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-10, 20, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    rows = []
    for k, (ex, ey, gxy) in enumerate(path):
        for i, (x, y) in enumerate(SQ, 1):
            ops.setNodeDisp(i, 1, ex * x + 0.5 * gxy * y, "-commit")
            ops.setNodeDisp(i, 2, 0.5 * gxy * x + ey * y, "-commit")
        assert ops.analyze(1) == 0, (view, k)
        rows.append({w: _r(w) for w in ("stress", "strain", "tangent", "G_sec")})
    ops.wipe()
    return rows


@pytest.mark.parametrize("view", ["PlaneStrain", "PlaneStress"])
def test_measure_reaches_getcopy_type(view):
    """getCopy(type) (quad PlaneStrain, and PlaneStress, the condensed-from-3D view) carries the measure: plaxis equals
    the scaled-gamma07 norm bit for bit on an in-plane compression (eps_xx = -lam, eps_yy = lam / 4, to lam = 1e-3)
    followed by shear cycles gamma_xy 0 -> +2e-4 -> -2e-4 -> +2e-4, and differs from the unscaled one. The material is
    test_ladruno_hs_material.py's PlaneStress one (c 25, -sigmat 20, -sig0 50, -OCR 1.2) on set A's moduli: with
    c = 0 the condensed sigma_zz = 0 leaves no admissible deviator and the default fails its first step too."""
    path, lam, g = [], 0.0, 0.0
    for _ in range(20):
        lam += 5.0e-5
        path.append((-lam, 0.25 * lam, 0.0))
    for n, dg in ((10, 2.0e-5), (20, -2.0e-5), (20, 2.0e-5)):
        for _ in range(n):
            g += dg
            path.append((-lam, 0.25 * lam, g))

    def mat(measure=None, g07=G07):
        a = ["LadrunoHSSmall", 1, 30000.0, 30000.0, 90000.0, 0.5, 25.0, 35.0, 5.0, G0, g07, *TAIL,
             "-sigmat", 20.0, "-sig0", 50.0, "-OCR", 1.2]
        return a + (["-smallStrainMeasure", measure] if measure else [])

    pl = _quad_path(mat("plaxis"), view, path)
    sc = _quad_path(mat(None, G07 * K), view, path)
    un = _quad_path(mat(), view, path)
    for k, (a, b) in enumerate(zip(pl, sc)):
        for w in a:
            assert _hex(a[w]) == _hex(b[w]), (view, k, w)
    gap = max(max(abs(u - v) for u, v in zip(a["stress"], b["stress"])) for a, b in zip(pl, un))
    assert gap > 1.0e-3, gap


def _db_records(td, base):
    """Yield (path, offset, nd) of every LadrunoHS record (slots 0-3 = tag 1, E50 30000, Eoed 30000, Eur 90000) of
    the FileDatastore vector files: <base>.VECs.<n>.<commitTag>, a 4-byte header, then [int32 dbTag][n doubles]."""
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
            if struct.unpack_from("<4d", raw, off) == (1.0, 30000.0, 30000.0, 90000.0):
                yield path, off, nd


def _patch_slot30(td, base, add):
    n = 0
    for path, off, _ in list(_db_records(td, base)):
        with open(path, "r+b") as fh:
            fh.seek(off + 30 * 8)
            v = struct.unpack("<d", fh.read(8))[0]
            fh.seek(off + 30 * 8)
            fh.write(struct.pack("<d", v + add))
        n += 1
    return n


def _save_restore(mat, skeleton, path, n_save, td, patch=None):
    """Run `mat` for path[:n_save], save, (optionally patch slot 30), restore into `skeleton`, run the rest."""
    db = os.path.join(td, "g10")
    _cube(mat, flip=True)
    for eps in path[:n_save]:
        assert _impose(eps) == 0
    try:
        ops.database("File", db)
    except Exception as exc:  # noqa: BLE001 - build without FE_Datastore
        ops.wipe()
        pytest.skip(f"database() unsupported in this build: {exc}")
    ops.save(1)
    ops.wipe()
    if patch is not None:
        assert _patch_slot30(td, "g10", patch) == 8, sorted(os.listdir(td))
    _cube(skeleton, flip=False)
    ops.database("File", db)
    ops.restore(1)
    rows = []
    for eps in path[n_save:]:
        assert _impose(eps) == 0
        rows.append(_snap())
    ops.wipe()
    return rows


def test_measure_rides_the_wire():
    """A database saved under plaxis (step 100 of the mixed path, after the reversal) and restored into a skeleton built
    WITHOUT the option (norm, gamma07 1e-4) continues bit for bit as the uninterrupted plaxis run: the measure came
    from slot 30 bit 9. Control: the uninterrupted norm run differs after the restore point."""
    path = _mixed_path()
    full = _run_path(_hss("plaxis", extra=STAGED), path)
    un = _run_path(_hss(None, extra=STAGED), path)
    with tempfile.TemporaryDirectory(prefix="ladruno_g10_db_", ignore_cleanup_errors=True) as td:
        back = _save_restore(_hss("plaxis", extra=STAGED), _hss(None, extra=STAGED), path, 100, td)
    _assert_rows_identical(full[100:], back, "restored plaxis")
    assert _max_stress_gap(full[100:], un[100:]) > 1.0e-2


@pytest.mark.parametrize("bit", [14, 15])
def test_slot30_unknown_bit_is_refused(bit, capfd):
    """recvSelf decodes slot 30 by a known-bit mask (kSlot30KnownBits): a database with a bit outside it (bit 14, the
    next WP-310 allocation, and bit 15) is refused, not read as the default. Control: the untouched database restores.
    A pin (the bound `<= 511` refused both before): the mask must not widen past bit 13 (WP-310 G11 took bits 10-11,
    the -contractancy mode, tests/test_wp293_g11_hs_contractancy.py refuses mode 3; WP-310 G05 bit 12, -tension
    rankine; WP-310 G13 bit 13, the phi = 0 marker, cross-checked against phi_deg == 0 by
    tests/test_wp293_g13_phi0.py). Before G05 this test ran on bits [12, 13], before G13 on [13, 14]: a pre-G13 binary
    refuses a phi = 0 database."""
    path = _mixed_path()[:10]
    with tempfile.TemporaryDirectory(prefix="ladruno_g10_bit_", ignore_cleanup_errors=True) as td:
        ok = _save_restore(_hss(None, extra=STAGED), _hss(None, extra=STAGED), path, 5, td)
    assert len(ok) == 5
    with tempfile.TemporaryDirectory(prefix="ladruno_g10_bit_", ignore_cleanup_errors=True) as td:
        capfd.readouterr()
        with pytest.raises(Exception):
            _save_restore(_hss(None, extra=STAGED), _hss(None, extra=STAGED), path, 5, td, patch=float(1 << bit))
        ops.wipe()
    assert "LadrunoHS::recvSelf - corrupt" in capfd.readouterr().err


def test_slot30_plaxis_bit_without_small_strain_is_refused(capfd):
    """Bit 9 (plaxis) on a material without -smallStrain cannot be written by the parser: such a database is refused
    (a pin: the bound refused bit 9 before; after G10 the mask admits bit 9 only with -smallStrain)."""
    path = [_txc(1.0e-5 * k) for k in range(1, 6)]
    hs = ["LadrunoHS", 1, *BASE, *TAIL, *STAGED]
    with tempfile.TemporaryDirectory(prefix="ladruno_g10_bit9_", ignore_cleanup_errors=True) as td:
        assert len(_save_restore(hs, hs, path, 3, td)) == 2
    with tempfile.TemporaryDirectory(prefix="ladruno_g10_bit9_", ignore_cleanup_errors=True) as td:
        capfd.readouterr()
        with pytest.raises(Exception):
            _save_restore(hs, hs, path, 3, td, patch=512.0)
        ops.wipe()
    assert "LadrunoHS::recvSelf - corrupt" in capfd.readouterr().err


# ------------------------------------------------------------------------------------------------ 6. G0 / Gur > 10
def _parse_err(mat, capfd):
    capfd.readouterr()
    assert _accepts(mat), mat
    return capfd.readouterr().err


def test_g0_gur_ratio_warning_at_parse(capfd):
    """G0ref / Gurref above 10 warns and names the PLAXIS bound, 20 (Q3 (a): a warning, results unchanged)
    and the material is created; exactly 10 is silent (inclusive bound); the WP-282 G22 inert line (ratio 0.8) is
    byte-identical to the build before; ratio 3 prints nothing."""
    err15 = _parse_err(_hss(None, g0=15.0 * GUR), capfd)
    assert err15.count(RATIO_WARNING) == 1 and "> 10" in err15 and "WP-310 G10" in err15, err15
    assert "PLAXIS HSsmall allows at most 20 (10 in its 2015 manual)" in err15, err15      # WP-323: said 10 before
    assert "WARNING" not in _parse_err(_hss(None, g0=10.0 * GUR), capfd)
    assert "WARNING" not in _parse_err(_hss(None), capfd)
    err08 = _parse_err(_hss(None, g0=0.8 * GUR), capfd)
    assert G22_LINE in err08.splitlines(), err08
    assert RATIO_WARNING not in err08
    err_hs = _parse_err(["LadrunoHS", 1, *BASE, *TAIL, "-smallStrain", 15.0 * GUR, G07], capfd)
    assert RATIO_WARNING in err_hs


def test_g0_gur_ratio_warning_at_runtime(capfd):
    """A runtime G0 above 10 Gur warns once per tag and verdict on the 8 points of a stdBrick (the G22 path), back to
    3 Gur is silent; during a strength reduction (Msf, where only the small-strain guards are reported) a G0 update
    above 10 warns too. Results are unchanged by the warning: a step after it equals a material parsed with that G0."""
    _cube(_hss(None, extra=["-sig0", 100.0]))
    assert RATIO_WARNING not in capfd.readouterr().err
    ops.setParameter("-val", 15.0 * GUR, "-ele", 1, "G0")
    err = capfd.readouterr().err
    assert err.count(RATIO_WARNING) == 1 and "after a runtime parameter update" in err, err
    ops.setParameter("-val", 16.0 * GUR, "-ele", 1, "G0")            # same verdict: silent
    assert RATIO_WARNING not in capfd.readouterr().err
    ops.setParameter("-val", 3.0 * GUR, "-ele", 1, "G0")             # verdict clears: silent
    assert "WARNING" not in capfd.readouterr().err

    _cube(_hss(None, extra=["-sig0", 100.0]))
    capfd.readouterr()
    ops.parameter(2, "element", 1, "Msf")
    ops.updateParameter(2, 1.5)
    assert _r("strengthReduction")[0] == 1.0
    ops.setParameter("-val", 12.0 * GUR, "-ele", 1, "G0")
    err = capfd.readouterr().err
    assert err.count(RATIO_WARNING) == 1, err

    # the warning changes no number: a runtime 15 Gur equals a parse-time 15 Gur on the next step
    eps = [2.0e-5, -1.0e-5, -1.0e-5, 1.0e-5, 0.0, 3.0e-5]
    _cube(_hss(None, extra=["-sig0", 100.0]))
    ops.setParameter("-val", 15.0 * GUR, "-ele", 1, "G0")
    assert _impose(eps) == 0
    a = _snap()
    _cube(_hss(None, g0=15.0 * GUR, extra=["-sig0", 100.0]))
    assert _impose(eps) == 0
    b = _snap()
    ops.wipe()
    for key in _KEYS:
        assert _hex(a[key]) == _hex(b[key]), key


# ------------------------------------------------------------------------------------------------ 7. characterisation
def _drained_txc(small, eps_target, n_steps, stop):
    """The G10 probe's P1' (drained TXC, sigma3 = 100 = pref as nodal forces, -sig0 100 -OCR 4 so the cap stays off,
    axial sp under LoadControl), stopped once `stop(eps_a, q)` holds (the steps run are the probe's, bit for bit)."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for i, (x, y, z) in enumerate(CUBE, 1):
        ops.node(i, float(x), float(y), float(z))
        ops.fix(i, int(x == 0), int(y == 0), int(z == 0))
    mat = ["LadrunoHS", 1, *BASE, *TAIL, "-lodeShape", "mc"]
    if small:
        mat += ["-smallStrain", G0, G07]
    ops.nDMaterial(*mat, "-sig0", 100.0, "-OCR", 4.0)
    ops.element("stdBrick", 1, *range(1, 9), 1)
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    for i, (x, y, z) in enumerate(CUBE, 1):
        ops.load(i, -0.25 * 100.0 * (x == 1), -0.25 * 100.0 * (y == 1), 0.0)
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    for i, (x, y, z) in enumerate(CUBE, 1):
        if z == 1:
            ops.sp(i, 3, -eps_target)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Transformation")
    ops.test("NormDispIncr", 1.0e-10, 50, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0 / n_steps)
    ops.analysis("Static")
    ea, q, reg = [0.0], [0.0], [0]
    for _ in range(n_steps):
        assert ops.analyze(1) == 0
        sg = -np.array(_r("stress"))
        ea.append(-_r("strain")[2])
        q.append(sg[2] - 0.5 * (sg[0] + sg[1]))
        reg.append(int(_r("regime")[0]))
        if stop(ea[-1], q[-1]):
            break
    ops.wipe()
    return np.array(ea), np.array(q), reg


def test_g10_documented_primary_loading():
    """Characterisation of item 1 (Eur kept in the shear-hardening law under -smallStrain, Known Differences "HSsmall
    shear hardening"; passes before and after): set A, drained TXC at sigma3 = pref from -OCR 4. P1'a (0.10 in 2000
    steps): E50_HSsmall / E50_HS = 1.0083 within 1e-4 (measured 1.00832), with HS at E50ref within 1e-4 (the cap stays
    off: regimes 0 / 1 only to q50). P1'b (0.01 in 2000 steps): secant q / eps_a at 1e-5, HSsmall / HS = 1.638 within
    1e-3 (measured 1.63805)."""
    sp = math.sin(math.radians(35.0))
    q50 = 0.5 * 2.0 * sp / (1.0 - sp) * 100.0

    def e50(small):
        ea, q, reg = _drained_txc(small, 0.10, 2000, lambda e, qq: qq >= q50)
        k = int(np.argmax(q >= q50))
        assert k > 0 and set(reg[: k + 1]) <= {0, 1}, reg[: k + 1]
        return q50 / float(np.interp(q50, [q[k - 1], q[k]], [ea[k - 1], ea[k]]))

    def secant(small):
        ea, q, _ = _drained_txc(small, 0.01, 2000, lambda e, qq: e >= 2.0e-5)
        return float(np.interp(1.0e-5, ea, q)) / 1.0e-5

    e_hs, e_ss = e50(False), e50(True)
    assert abs(e_hs / 30000.0 - 1.0) <= 1.0e-4, e_hs
    assert abs(e_ss / e_hs - 1.0083) <= 1.0e-4, e_ss / e_hs
    assert abs(secant(True) / secant(False) - 1.638) <= 1.0e-3


def test_g10_documented_masing_doubling():
    """Characterisation of item 2 (Known Differences "HSsmall Masing doubling"; passes before and after): from the
    staged start, one step 0 -> +gamma07 (virgin), one step to -gamma07 (a full reversal, Delta = 2 gamma07): the
    secant of the second step over G0ref s_n = 1 / 1.385 within 1e-12 (Masing: the threshold doubles to 2 gamma07;
    no doubling would give 1 / 1.77). s_n is the kernel's: sigma3 = p - k3(x) q with the endpoint-exact Mohr-Coulomb
    smoothing at pure shear (x = 0), k3 = 1 / (2 cos th_max), th_max = asin(1 - 1e-7) / 3, not 1/sqrt3."""
    _cube(_hss(None, extra=STAGED), flip=True)
    assert _impose([0.0, 0.0, 0.0, 0.0, 0.0, G07]) == 0
    tau1 = -_r("stress")[5]                          # kernel sign: the cube driver negates the strain
    assert _impose([0.0, 0.0, 0.0, 0.0, 0.0, -G07]) == 0
    tau2 = -_r("stress")[5]
    assert _r("regime")[0] == 0.0
    ops.wipe()
    k3 = 0.5 / math.cos(math.asin(1.0 - 1.0e-7) / 3.0)
    s_n = math.sqrt((100.0 - k3 * math.sqrt(3.0) * abs(tau1)) / 100.0)
    ratio = (tau1 - tau2) / (2.0 * G07 * G0 * s_n)
    assert abs(ratio * 1.385 - 1.0) <= 1.0e-12, ratio
