# ------------------------------------------------------------------------------
# Ladruno OpenSees fork — file added by the Ladruno project
# Author:    Nicolas Mora Bowen — APE Ingenieria (ladruno.com)
# Provenance: Original fork-authored source; not present in upstream OpenSees.
# License:   See root LICENSE.md (upstream academic/non-commercial terms apply
#            to upstream-derived portions; fork additions are (c) the author).
# ------------------------------------------------------------------------------
"""#1506: the axisymmetric view of LadrunoSANISAND, [rr, zz, tt, rz] with engineering shear.

The view runs the 3D model with the z-theta and r-theta shears at zero, so the reference is the
3D view on the same strain path:

  * C++ (g++, the real classes, tests/ladruno_sanisand_axisymmetric_check.cpp): return code,
    stress, tangent, initial tangent and state equal to the 3D view's, bit for bit, for
    IntScheme 1, 2 and 129, TanType 0, 1 and 2, -implex, -Presidual/-pRe and a substep cap,
    through cut steps, a reversal, getCopy() and the wire; the exact tangent against
    differences of the stress. Sabotaged copies of the class must fail it.
  * The engine: `ladrunoSANISANDReplay -type AxiSymmetric` against 3D; a LadrunoQuad whose four
    points carry different radial and hoop strains against one brick per point; a triaxial cell
    with free degrees of freedom against the brick; a refused update fails the step; database
    round trip; the deck through OpenSees.exe.
  * The source: the three branches of getCopy(type) hand over the same option list, so an option
    added to the 3D and plane-strain branches only is an error here and not a silent default.
"""
import concurrent.futures
import os
import re
import subprocess
import sys
import tempfile

import numpy as np
import pytest

import test_wp278_sanisand_dual_window_cpp as cpp
from _testbed import ops

_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(_HERE), "Ladruno_scripts"))
import sanisand_replay as sr  # noqa: E402

pytestmark = [pytest.mark.zone_a]

_ND = os.path.join(os.path.dirname(_HERE), "SRC", "material", "nD")
_AXI = os.path.join(_ND, "LadrunoSANISANDAxiSymmetric.cpp")
_CHECK = os.path.join(_HERE, "ladruno_sanisand_axisymmetric_check.cpp")
LANES = {"me_default", "me_exact", "me_cep", "me_ce", "me_floors", "cppm", "sasme", "implex",
         "me_capped", "fd_me_exact", "fd_sasme", "axis_sasme"}


def _read(path):
    with open(path, encoding="utf-8", newline="") as fh:
        return fh.read().replace("\r\n", "\n")


# =============================================================================================
#  1. the class against the 3D one, bit for bit
# =============================================================================================
MUTANTS = {   # name -> (old, new, the check that must fail)
    "strain_sign": ("mEpsilon(i) = -1.0 * strain_from_element(i);", "mEpsilon(i) = strain_from_element(i);",
                    "the stress is the 3D one's, bit for bit"),
    "hoop_strain_dropped": ("mEpsilon(i) = -1.0 * strain_from_element(i);",
                            "mEpsilon(i) = (i == 2) ? 0.0 : -1.0 * strain_from_element(i);",
                            "the stress is the 3D one's, bit for bit"),
    "tangent_transposed": ("mTangent(i,j) = (*C)(i,j);", "mTangent(i,j) = (*C)(j,i);",
                           "the exact tangent is the derivative of the stress"),
    "owed_tangent_not_computed": ("\t\t\tthis->ladrunoDualEnsure();\n", "\t\t\t;\n",
                                  "the tangent is the 3D one's 4x4 block, bit for bit"),
    "refusal_swallowed": ("return this->ladrunoTrialUpdate();", "this->ladrunoTrialUpdate(); return 0;",
                          "the return code is the 3D one's"),
    "base_tag_in_the_null_constructor": (": LadrunoSANISAND(ND_TAG_LadrunoSANISANDAxiSymmetric)",
                                         ": LadrunoSANISAND(ND_TAG_LadrunoSANISAND)",
                                         "the restored object keeps its own class tag"),
    "initial_tangent_order": ("mTangent_init(i,j) = mCe(i,j);", "mTangent_init(i,j) = mCe(i == 2 ? 3 : i, j);",
                              "the initial tangent is the 3D one's 4x4 block, bit for bit"),
}


@pytest.fixture(scope="module")
def build(tmp_path_factory):
    b = cpp._Build(tmp_path_factory.mktemp("wp1506_axi"))
    files = [f for f in cpp._FILES if not f.endswith("AxiSymmetric.cpp")]
    jobs = [(os.path.join(cpp._SRC, f), os.path.basename(f)[:-4]) for f in files]
    jobs += [(cpp._MAT, "LadrunoSANISAND"), (_CHECK, "check"), (_AXI, "axi")]
    for name, (old, new, _) in MUTANTS.items():
        s = _read(_AXI)
        assert s.count(old) == 1, f"mutant {name}: its anchor is gone: {old!r}"
        path = os.path.join(b.td, f"mut_{name}.cpp")
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(s.replace(old, new))
        jobs.append((path, f"mut_{name}"))
    with concurrent.futures.ThreadPoolExecutor(os.cpu_count() or 2) as ex:
        objs = list(ex.map(lambda j: b.obj(*j), jobs))
    n = len(files) + 2
    b.common, b.real = objs[:n], objs[n]
    b.mutants = dict(zip(MUTANTS, objs[n + 1:]))
    return b


def test_the_view_is_the_3d_model(build):
    rc, ok, bad, out = build.run(build.common + [build.real], "real")
    assert rc == 0 and not bad, "\n".join(bad) or out[-3000:]
    assert {ln.split("/")[0] for ln in ok} == LANES
    assert len(ok) >= 9 * 14, len(ok)


@pytest.mark.parametrize("name", sorted(MUTANTS))
def test_break_the_gate(build, name):
    rc, _, bad, out = build.run(build.common + [build.mutants[name]], f"mut_{name}")
    assert rc != 0 and any(MUTANTS[name][2] in ln for ln in bad), f"mutant {name} SURVIVED:\n{out[-2000:]}"


# =============================================================================================
#  2. getCopy(type): one option list in three branches
# =============================================================================================
def _transfer_lists(text):
    """{class: [statement, ...]} of LadrunoSANISAND::getCopy(const char *), comments removed."""
    body = text[text.index("LadrunoSANISAND::getCopy(const char *type)"):]
    body = body[:body.index("LadrunoSANISAND::getCopy failed to get copy")]
    body = re.sub(r"//[^\n]*", "", body)
    out = {}
    for m in re.finditer(r"clone = new (LadrunoSANISAND\w+)\((.*?)return clone;", body, re.S):
        out[m.group(1)] = [re.sub(r"\s+", " ", s).strip() for s in m.group(2).split(";") if s.strip()]
    return out


def test_every_view_gets_the_same_options():
    lists = _transfer_lists(_read(cpp._MAT))
    assert sorted(lists) == ["LadrunoSANISAND3D", "LadrunoSANISANDAxiSymmetric", "LadrunoSANISANDPlaneStrain"]
    ref = lists["LadrunoSANISAND3D"]
    assert len(ref) >= 25, ref
    for name, got in lists.items():
        assert got == ref, (name, [s for s in ref if s not in got], [s for s in got if s not in ref])


def test_the_option_list_check_sees_a_missing_line():
    text = _read(cpp._MAT)
    line = "        clone->mReversalTol = mReversalTol;"
    k = text.rindex(line)
    lists = _transfer_lists(text[:k] + text[k + len(line):])
    assert lists["LadrunoSANISANDAxiSymmetric"] != lists["LadrunoSANISAND3D"]


# =============================================================================================
#  3. the engine: one material point
# =============================================================================================
@pytest.fixture
def campaign():
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    sr.define_campaign_material(ops, 1)
    yield 1
    ops.wipe()


def test_replay_equals_the_3d_one(campaign):
    """Stored states of a strip, each under one increment with hoop strain and shear."""
    rows = sr.read_ring_csv(sr.RING_CSVS[1])
    rows = rows[::max(len(rows) // 12, 1)][:12]
    assert len(rows) >= 5
    moved = 0
    for k, r in enumerate(rows):
        s = 1.0e-5 * (1.0 if k % 2 else -1.0)
        de = [s, -2.0 * s, 0.7 * s, 1.5 * s, 0.0, 0.0]
        a = sr.replay_row(ops, campaign, r, de, mat_type="AxiSymmetric")
        b = sr.replay_row(ops, campaign, r, de, mat_type="3D")
        assert repr(a) == repr(b), k                 # every digit; elastic_ratio may be nan
        moved += a["stats"]["substeps"] > 0
    assert moved > 0


def test_replay_refuses_torsion(campaign):
    r = sr.read_ring_csv(sr.RING_CSVS[1])[0]
    for i in (4, 5):
        de = [0.0] * 6
        de[i] = 1.0e-5
        with pytest.raises(Exception):
            sr.replay_row(ops, campaign, r, de, mat_type="AxiSymmetric")


# =============================================================================================
#  4. the engine: elements
# =============================================================================================
_SASME = (129, 2, 1, 1.0e-7, 1.0e-4, "-Presidual", 0.0, "-Pmin", 0.0101, "-maxSubsteps", 2000)
_QUAD = [(1.0, 0.0), (2.0, 0.1), (2.2, 1.0), (0.9, 1.1)]     # r varies: rr != tt
_NEL, _NPL = 5, 25        # a Path series is 0 at its last point: the lists carry one point more


def _static(tol=1.0e-10, test="NormDispIncr"):
    ops.constraints("Transformation")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test(test, tol, 30, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")


def _field(k, r, z):
    """(u_r, u_z) at step k: compression, then shearing with a radial shift that splits rr and tt."""
    e = min(k, _NEL)
    p = max(k - _NEL, 0)
    return (-2.0e-4 * e * r + 0.8e-4 * p * r - 0.5e-4 * p,
            -2.6e-4 * e * z - 1.6e-4 * p * z + 0.9e-4 * p * r)


def _open_quad(opts=_SASME, form="std"):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    for n, (r, z) in enumerate(_QUAD, 1):
        ops.node(n, r, z)
    ops.nDMaterial("LadrunoSANISAND", 1, *sr.CAMPAIGN_PARAMS, *opts)
    ops.element("LadrunoQuad", 1, 1, 2, 3, 4, 1, "-type", "AxiSymmetric", "-formulation", form)
    for n, (r, z) in enumerate(_QUAD, 1):
        for d in (0, 1):
            tag = 10 * n + d
            ops.timeSeries("Path", tag, "-dt", 1.0, "-values",
                           *[_field(k, r, z)[d] for k in range(_NEL + _NPL + 2)])
            ops.pattern("Plain", tag, tag)
            ops.sp(n, d + 1, 1.0)
    _static()


def _quad_steps(first, last):
    out = []
    for k in range(first, last + 1):
        ops.updateMaterialStage("-material", 1, "-stage", 0 if k <= _NEL else 1)
        assert ops.analyze(1) == 0, k
        out.append([(list(ops.eleResponse(1, "material", g, "strain")),
                     list(ops.eleResponse(1, "material", g, "stress"))) for g in range(1, 5)])
    return out


def _brick_path(strains):
    """Stress history [11, 22, 33, 12] of a unit brick under the strains [rr, zz, tt, g_rz]."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    ops.nDMaterial("LadrunoSANISAND", 1, *sr.CAMPAIGN_PARAMS, *_SASME)
    xyz = [(x, y, z) for z in (0.0, 1.0) for x, y in ((0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0))]
    for n, p in enumerate(xyz, 1):
        ops.node(n, *p)
    ops.element("LadrunoBrick", 1, *range(1, 9), 1)
    for n, (x, y, z) in enumerate(xyz, 1):
        for d in range(3):
            v = [0.0] + [(e[0] * x + 0.5 * e[3] * y, e[1] * y + 0.5 * e[3] * x, e[2] * z)[d]
                         for e in [*strains, strains[-1]]]
            tag = 10 * n + d
            ops.timeSeries("Path", tag, "-dt", 1.0, "-values", *v)
            ops.pattern("Plain", tag, tag)
            ops.sp(n, d + 1, 1.0)
    _static()
    out = []
    for k in range(1, len(strains) + 1):
        ops.updateMaterialStage("-material", 1, "-stage", 0 if k <= _NEL else 1)
        assert ops.analyze(1) == 0, k
        s = ops.eleResponse(1, "material", 1, "stress")
        assert max(abs(s[4]), abs(s[5])) <= 2.0e-2           # 2 TolR x 100 kPa, as below
        out.append(list(s[:4]))
    return np.array(out)


def test_quad_points_equal_bricks_under_the_same_strain():
    """Four points with four different hoop strains; 1e-6 relative (the strains agree to round-off
    and the integrator's substep sizes then follow that round-off)."""
    _open_quad()
    hist = _quad_steps(1, _NEL + _NPL)
    split = 0.0
    for g in range(4):
        eps = [h[g][0] for h in hist]
        sig = np.array([h[g][1] for h in hist])
        assert sig.shape[1] == 4
        split = max(split, abs(eps[-1][0] - eps[-1][2]))
        assert abs(sig[-1][0] - sig[-1][2]) > 1.0           # the radial and hoop stresses differ
        ref = _brick_path(eps)
        assert np.max(np.abs(sig - ref)) <= 1.0e-6 * np.max(np.abs(ref)), (g, np.max(np.abs(sig - ref)))
    assert split > 1.0e-4, split
    ops.wipe()


def _triaxial(opts=_SASME, dq=2.0, n=30):
    """Drained triaxial compression by loads on one axisymmetric quad, r in [0, 1]: 100 kPa all
    round, then dq per step. ([strain, stress] of the 4 points per step, the step that failed)."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.nDMaterial("LadrunoSANISAND", 1, *sr.CAMPAIGN_PARAMS, *opts)
    for k, (r, z) in enumerate([(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)], 1):
        ops.node(k, r, z)
        ops.fix(k, int(r == 0.0), int(z == 0.0))
    ops.element("LadrunoQuad", 1, 1, 2, 3, 4, 1, "-type", "AxiSymmetric", "-formulation", "std")
    side = [(2, (-0.5, 0.0)), (3, (-0.5, 0.0))]                  # p r dz / 2, per radian
    top = [(4, (0.0, -1.0 / 6.0)), (3, (0.0, -1.0 / 3.0))]       # int N r dr
    ops.timeSeries("Path", 1, "-dt", 1.0, "-values", *[100.0 * min(k / _NEL, 1.0) for k in range(_NEL + n + 2)])
    ops.timeSeries("Path", 2, "-dt", 1.0, "-values", *[dq * max(k - _NEL, 0) for k in range(_NEL + n + 2)])
    for tag, loads in ((1, side + top), (2, top)):
        ops.pattern("Plain", tag, tag)
        for k, f in loads:
            ops.load(k, *f)
    _static()
    out = []
    for k in range(1, _NEL + n + 1):
        ops.updateMaterialStage("-material", 1, "-stage", 0 if k <= _NEL else 1)
        if ops.analyze(1) != 0:
            return out, k
        out.append([[list(ops.eleResponse(1, "material", g, w)) for w in ("strain", "stress")] for g in range(1, 5)])
    return out, None


def test_triaxial_cell_under_loads():
    """Free nodes: at every point and step the stress is the applied one, and a brick driven by the
    cell's strains returns it. The tolerance is the integrator's: under SAS-ME the radial and hoop
    stresses separate from round-off up to 0.01 kPa at TolR 1e-4 (1e-4 kPa at TolR 1e-6, none
    with IntScheme 2), and only their mean is held by equilibrium. (A brick under the same loads is no reference: from q = 14 kPa its
    two lateral displacements drift apart by 0.15 % and Newton stalls.)"""
    n = 30
    hist, failed = _triaxial(n=n)
    assert failed is None, failed
    tol = 2.0 * 1.0e-4 * 100.0                                   # 2 TolR x 100 kPa
    for k, h in enumerate(hist[_NEL:], 1):
        want = [-100.0, -100.0 - 2.0 * k, -100.0, 0.0]
        for g in range(4):
            assert np.max(np.abs(np.array(h[g][1]) - want)) <= tol, (k, g, h[g][1], want)
    eps = [h[0][0] for h in hist]
    assert abs(eps[-1][1]) > 1.0e-3                              # far beyond the elastic part
    ref = _brick_path(eps)
    assert np.max(np.abs(ref[-1] - [-100.0, -100.0 - 2.0 * n, -100.0, 0.0])) <= tol, ref[-1]


def test_a_refused_update_fails_the_step():
    """The same loads with the default cap and with 2 substeps: the second is refused by the
    material, and analyze() must say so."""
    capped = tuple(2 if x == 2000 else x for x in _SASME)
    _, ok = _triaxial(dq=5.0, n=5)
    _, failed = _triaxial(capped, dq=5.0, n=5)
    assert ok is None and failed is not None and failed > _NEL, (ok, failed)


def test_database_round_trip_continues_the_run():
    cut = _NEL + 10
    _open_quad()
    full = _quad_steps(1, _NEL + _NPL)
    with tempfile.TemporaryDirectory(prefix="ladruno_wp1506_", ignore_cleanup_errors=True) as td:
        db = os.path.join(td, "axi")
        _open_quad()
        _quad_steps(1, cut)
        try:
            ops.database("File", db)
        except Exception as exc:  # noqa: BLE001 - build without FE_Datastore
            ops.wipe()
            pytest.skip(f"database() unsupported in this build: {exc}")
        ops.save(1)
        _open_quad()
        ops.database("File", db)
        ops.restore(1)
        back = _quad_steps(cut + 1, _NEL + _NPL)
        ops.wipe()
    a = np.array([[s for _, s in h] for h in full[cut:]])
    b = np.array([[s for _, s in h] for h in back])
    assert a.shape == b.shape and np.max(np.abs(a - b)) <= 1e-9 * np.max(np.abs(a)), np.max(np.abs(a - b))


def _tcl_exe():
    exe = os.environ.get("LADRUNO_TCL_EXE")
    if exe:
        return exe if os.path.exists(exe) else None
    here = os.path.dirname(os.path.abspath(getattr(ops, "__file__", "") or "."))
    cand = os.path.join(here, "OpenSees.exe" if os.name == "nt" else "OpenSees")
    return cand if os.path.exists(cand) else None


def test_tcl_parity():
    exe = _tcl_exe()
    if exe is None:
        pytest.skip("no OpenSees.exe next to the loaded opensees module (set LADRUNO_TCL_EXE)")
    _open_quad()
    want = np.array([s for _, s in _quad_steps(1, _NEL + _NPL)[-1]])
    ops.wipe()
    lines = ["model basic -ndm 2 -ndf 2"]
    lines += ["node %d %.17g %.17g" % (n, r, z) for n, (r, z) in enumerate(_QUAD, 1)]
    lines.append("nDMaterial LadrunoSANISAND 1 " + " ".join(str(x) for x in (*sr.CAMPAIGN_PARAMS, *_SASME)))
    lines.append("element LadrunoQuad 1 1 2 3 4 1 -type AxiSymmetric -formulation std")
    for n, (r, z) in enumerate(_QUAD, 1):
        for d in (0, 1):
            tag = 10 * n + d
            v = " ".join("%.17g" % _field(k, r, z)[d] for k in range(_NEL + _NPL + 2))
            lines.append("timeSeries Path %d -dt 1.0 -values {%s}" % (tag, v))
            lines.append("pattern Plain %d %d { sp %d %d 1.0 }" % (tag, tag, n, d + 1))
    lines += ["constraints Transformation", "numberer Plain", "system FullGeneral",
              "test NormDispIncr 1.0e-10 30 0", "algorithm Newton", "integrator LoadControl 1.0", "analysis Static",
              "updateMaterialStage -material 1 -stage 0", "puts \"RC [analyze %d]\"" % _NEL,
              "updateMaterialStage -material 1 -stage 1", "puts \"RC [analyze %d]\"" % _NPL]
    lines += ['puts "S %d [eleResponse 1 material %d stress]"' % (g, g) for g in range(1, 5)]
    with tempfile.TemporaryDirectory(prefix="ladruno_wp1506_", ignore_cleanup_errors=True) as td:
        deck = os.path.join(td, "axi.tcl")
        with open(deck, "w", encoding="utf-8") as f:
            f.write("\n".join(lines) + "\n")
        p = subprocess.run([exe, deck], stdin=subprocess.DEVNULL, capture_output=True, text=True, check=False,
                           encoding="utf-8", errors="replace", timeout=120, cwd=td)
    out = p.stdout + "\n" + p.stderr
    assert out.count("RC 0") == 2, out[-3000:]
    got = np.array([[float(x) for x in ln.split()[2:]] for ln in out.splitlines() if ln.startswith("S ")])
    assert got.shape == (4, 4)
    assert np.max(np.abs(got - want)) <= 1e-5 * np.max(np.abs(want)), np.max(np.abs(got - want))
