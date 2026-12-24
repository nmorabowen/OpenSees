"""WP-310 G18 -- LadrunoHS / LadrunoHSSmall material responses name their recorder columns.

Before WP-310 `LadrunoHS::setResponse` built all 19 responses as bare `new MaterialResponse(...)`: no
`NdMaterialOutput` block and no `ResponseType` tags. MPCO and the Ladruno recorder then labelled every column
`C1..Cn` (their size-inconsistency fallback) and the XML element recorder wrote a bare `<GaussPoint/>`, so a reader
could not tell sigma11 from sigma12, or p from q in `state` (validation repo `validation/gap-assessment/GAPS.md`,
G18). After: every response goes through one file-static helper (`hsNamedResponse`) that writes the
`NdMaterialOutput` block with one `ResponseType` per column, in `getResponse`'s fill order, with the strings
`NDMaterial::setResponse` uses where it names anything (so stress and strain headers are byte-equal to
ElasticIsotropic's on PlaneStrain, PlaneStress and ThreeDimensional) and named labels on the AxiSymmetric (4) and
PlateFiber (5) views, which NDMaterial leaves `UnknownStress`. Numbers do not change: `getResponse`, the ids, the
probe widths, the kernel and the wire are untouched (owner decision G18-Q1 (a): the names are unconditional, as
WP-86d on LadrunoSANISAND).

Declared before the runs (scratch wave-c/G18/declarations.md): a label is unnamed when it matches `^C\\d+$` or
`^Unknown`. Before (b3119501c, measured): every LadrunoHS response unnamed (count = width) in MPCO and the Ladruno
recorder, no `ResponseType` in the XML; ElasticIsotropic named. After: unnamed count 0 everywhere, stress / strain
equal to ElasticIsotropic, and the DATA bit for bit the before build's (the win32 pins below, taken on b3119501c with
the same decks, and on every platform DATA == eleResponse step by step).

Labels are discrete, so every check here is exact equality: there is no tolerance in this file.

`tangent` is tested through the XML recorder only: MPCO and the Ladruno recorder segfault on ANY matrix-valued
material response (ElasticIsotropic too, follow-up draft G18-F1), which would kill the pytest process.
"""
import functools
import glob
import hashlib
import os
import re
import subprocess
import sys
import tempfile

import pytest
from _testbed import ops
from _testbed.subprocess_run import run_python_script

pytestmark = [pytest.mark.zone_a]

os.environ.setdefault("HDF5_USE_FILE_LOCKING", "FALSE")

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, os.pardir))
_DIST_BIN = os.environ.get("LADRUNO_DIST_BIN") or os.path.join(REPO, "dist", "bin")
_EXE = os.environ.get("LADRUNO_TCL_EXE") or os.path.join(_DIST_BIN, "OpenSees.exe" if os.name == "nt" else "OpenSees")
_HAVE_EXE = os.path.exists(_EXE)
_SRC = os.path.join(REPO, "SRC", "material", "nD", "LadrunoHS.cpp")

# ------------------------------------------------------------------------------------------------ the label contract
# Component index of each view, in LadrunoHS's vmap_ order (setupDim: internal 0:11 1:22 2:33 3:12 4:23 5:31; the 31
# shear is named 13, as NDMaterial names it).
_VIEW = {
    "PlaneStrain": ["11", "22", "12"],
    "PlaneStress": ["11", "22", "12"],
    "ThreeDimensional": ["11", "22", "33", "12", "23", "13"],
    "AxiSymmetric": ["11", "22", "33", "12"],
    "PlateFiber": ["11", "22", "12", "23", "13"],
}
_CASE_VIEW = {"quadPE": "PlaneStrain", "quadPS": "PlaneStress", "brick": "ThreeDimensional",
              "bbarQuad": "AxiSymmetric"}


def _stress_labels(view):
    return ["sigma" + c for c in _VIEW[view]]


def _strain_labels(view):
    # NDMaterial parity: eta on PlaneStrain / PlaneStress (ElasticIsotropic writes eta11, eta22, eta12), eps elsewhere.
    pre = "eta" if view in ("PlaneStrain", "PlaneStress") else "eps"
    return [pre + c for c in _VIEW[view]]


def _tangent_labels(view):
    comps = _VIEW[view]
    return ["tangent_%s_%s" % (a, b) for a in comps for b in comps]      # row-major, as Information flattens a Matrix


# The custom channels: width = len(labels), in getResponse's fill order (WP-310 G18, table in 210_ladruno_hs_plan.md).
_CUSTOM = {
    "state": ["state_p", "state_q", "state_thetaQ", "state_gamma_p", "state_p_p", "state_e", "state_regime"],
    "gamma_p": ["gamma_p"],
    "p_p": ["p_p"],
    "e": ["e"],
    "regime": ["regime"],
    "capParams": ["capParams_alpha", "capParams_beta"],
    "G_sec": ["G_sec"],
    "G_tan": ["G_tan"],
    "smallStrainModulus": ["smallStrainModulus_G_sec", "smallStrainModulus_G_tan"],
    "tangentMode": ["exactTangent"],
    "implexError": ["implexError"],
    "K0nc": ["K0nc"],
    "updateRefusals": ["updateRefusals_count", "updateRefusals_lastId"],
    "strengthReduction": ["srf_state", "srf_F", "srf_phi", "srf_c", "srf_psi", "srf_sigma_t", "srf_K0nc"],
    "substepStats": ["substepStats_accepted", "substepStats_rejected", "substepStats_refusedAtMin",
                     "substepStats_projected", "substepStats_tangentFallback"],
    "implexClock": ["implexClock_mode", "implexClock_f", "implexClock_dt"],
    # WP-310 (G17), ids 20-26 (tests/test_wp293_g17_hs_state_responses.py checks the values). H11..H13 are TENSOR
    # components (H12 = e_12), epsP11..epsP13 engineering shear like `strain`; always 6 wide, whatever the view.
    "plasticStrainTensor": ["epsP11", "epsP22", "epsP33", "epsP12", "epsP23", "epsP13"],
    "smallStrainHistory": ["H11", "H22", "H33", "H12", "H23", "H13"],
    "smallStrainState": ["gammaHist", "gammaHistMax", "virgin"],
    "mobilisation": ["qOverQf", "tauRel", "phiMob", "psiMob"],
    "capState": ["pEq", "pp", "OCRiso"],
    "currentStiffness": ["Eur", "Gur", "G0", "Gsec", "Gtan"],
    "cohesion": ["c"],
}
_VECTOR_KEYS = ["stress", "strain"] + list(_CUSTOM)          # the 25 vector responses
_ALL_KEYS = _VECTOR_KEYS + ["tangent"]                      # ids 1-26

# Every alias of a response (setResponse's strcmp list); an alias emits the canonical labels (PR-676 invariant).
_ALIASES = {
    "stress": ["stresses"], "strain": ["strains"], "tangent": ["Tangent"], "state": ["internal"],
    "gamma_p": ["plasticShearStrain", "plasticStrain", "gammap"], "p_p": ["preconsolidationPressure", "pp"],
    "e": ["voidRatio", "void_ratio"], "regime": ["activeSurface"], "capParams": ["alphaCap"], "G_sec": ["Gsec"],
    "G_tan": ["Gtan"], "strengthReduction": ["srf"],
    # WP-310 (G17)
    "plasticStrainTensor": ["plasticStrains", "epsP"], "smallStrainHistory": ["Hhist"], "smallStrainState": ["gammaHist"],
    "mobilisation": ["mobilization", "relativeShearStress"], "capState": ["p_eq", "ocrIso"], "currentStiffness": ["moduli"],
    "cohesion": ["currentCohesion"],
}


def _expected(key, view):
    if key == "stress":
        return _stress_labels(view)
    if key == "strain":
        return _strain_labels(view)
    if key == "tangent":
        return _tangent_labels(view)
    return list(_CUSTOM[key])


_UNNAMED = re.compile(r"^(?:C\d+|Unknown.*)$")
_SEPARATORS = re.compile(r"[.,;\s]")


def _check_rules(labels):
    """The reader rules: unique within a response, never the recorders' C<n> fallback nor NDMaterial's Unknown*,
    and no `.`, `,`, `;` or whitespace (MPCO's META string and apeGmsh split on them)."""
    assert len(labels) == len(set(labels)), labels
    assert not [s for s in labels if _UNNAMED.match(s)], labels
    assert not [s for s in labels if _SEPARATORS.search(s)], labels


def test_label_table_obeys_the_rules():
    """The contract itself, on every view: unique, named, no separators."""
    for view in _VIEW:
        for key in _ALL_KEYS:
            _check_rules(_expected(key, view))


# ------------------------------------------------------------------------------------------------ decks
# The probe decks of wave-c/G18 (probe_g18.py, probe_g18_ps.py, probe_g18_platefiber.py, probe_g18_mixed.py): the
# win32 DATA pins below were taken on b3119501c with exactly these decks and recorders (XML, then Ladruno, then MPCO).
_HS = ["LadrunoHS", 1, 30000.0, 30000.0, 90000.0, 0.5, 1.0, 30.0, 0.0, "-stage", 1, "-sig0", 100.0,
       "-smallStrain", 112500.0, 2.0e-4]
_HS_PS = ["LadrunoHS", 1, 30000.0, 30000.0, 90000.0, 0.5, 50.0, 30.0, 0.0, "-stage", 1]   # c = 50, unconfined


def _material(case, mat):
    if mat == "el":
        ops.nDMaterial("ElasticIsotropic", 1, 30000.0, 0.3)
    elif mat == "hss":
        ops.nDMaterial("LadrunoHSSmall", 1, 30000.0, 30000.0, 90000.0, 0.5, 1.0, 30.0, 0.0, 112500.0, 2.0e-4,
                       "-stage", 1, "-sig0", 100.0)
    elif case == "quadPS":
        ops.nDMaterial(*_HS_PS)
    else:
        ops.nDMaterial(*_HS)


def _deck(case, mat):
    """case: quadPE | quadPS | bbarQuad | brick; mat: el | hs | hss. One element, tag 1."""
    ops.wipe()
    ops.model("basic", "-ndm", 3 if case == "brick" else 2, "-ndf", 3 if case == "brick" else 2)
    _material(case, mat)
    if case == "brick":
        xyz = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
        for i, c in enumerate(xyz, 1):
            ops.node(i, *map(float, c))
        for i in (1, 2, 3, 4):
            ops.fix(i, 1, 1, 1)
        for i in (5, 6, 7, 8):
            ops.fix(i, 1, 1, 0)
        ops.element("stdBrick", 1, 1, 2, 3, 4, 5, 6, 7, 8, 1)
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        for i in (5, 6, 7, 8):
            ops.load(i, 0.0, 0.0, -25.0)
        ops.timeSeries("Linear", 2)
        ops.pattern("Plain", 2, 2)
        for i in (5, 6, 7, 8):
            ops.load(i, 0.0, 0.0, -10.0)
        return
    for i, (x, y) in enumerate([(0, 0), (1, 0), (1, 1), (0, 1)], 1):
        ops.node(i, float(x), float(y))
    ops.fix(1, 1, 1)
    ops.fix(2, 1, 1)
    ops.fix(3, 1, 0)
    ops.fix(4, 1, 0)
    if case == "quadPE":
        ops.element("quad", 1, 1, 2, 3, 4, 1.0, "PlaneStrain", 1)
    elif case == "quadPS":
        ops.element("quad", 1, 1, 2, 3, 4, 1.0, "PlaneStress", 1)
    elif case == "bbarQuad":
        ops.element("bbarQuad", 1, 1, 2, 3, 4, 1.0, 1)
    if case != "quadPS":                       # PlaneStress: no -sig0, so no balancing pattern
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(3, 0.0, -50.0)
        ops.load(4, 0.0, -50.0)
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    ops.load(3, 0.0, -20.0)
    ops.load(4, 0.0, -20.0)


def _analysis():
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1e-10, 50, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.25)
    ops.analysis("Static")


_RT = re.compile(r"<ResponseType>([^<]*)</ResponseType>")


def _xml_labels(path):
    """Every ResponseType of the XML header in document order, the recorder's own `time` column dropped."""
    files = glob.glob(path) or glob.glob(path + "*")
    assert files, path
    with open(files[0], "r") as f:
        text = f.read()
    return [m for m in _RT.findall(text) if m != "time"], text


def _mpco_buckets(path, resp):
    """[{name, prefixes, blocks, ids, steps}] of MODEL_STAGE[1]/RESULTS/ON_ELEMENTS/material.<resp>."""
    import h5py
    import numpy as np
    out = []
    with h5py.File(path, "r") as f:
        grp = f[f"MODEL_STAGE[1]/RESULTS/ON_ELEMENTS/material.{resp}"]
        for name, b in grp.items():
            raw = np.asarray(b["META"]["COMPONENTS"][...]).flatten()[0]
            text = raw.decode() if isinstance(raw, bytes) else str(raw)
            segs = [s for s in text.split(";") if s]
            keys = sorted(b["DATA"].keys(), key=lambda s: int(s.split("_")[-1]))
            out.append({"name": name, "text": text,
                        "prefixes": [s.rpartition(".")[0] + "." for s in segs],
                        "blocks": [s.rpartition(".")[2].split(",") for s in segs],
                        "ids": [int(v) for v in np.asarray(b["ID"][...]).flatten()],
                        "steps": [np.ascontiguousarray(b["DATA"][k][...], dtype=np.float64) for k in keys]})
    return out


def _ladruno_buckets(path, resp):
    """[{name, rows, levels, ids, data}] of the Ladruno recorder's material.<resp> buckets."""
    import h5py
    import numpy as np
    out = []
    with h5py.File(path, "r") as f:
        grp = f[f"MODEL_STAGE[1]/RESULTS/ON_ELEMENTS/material.{resp}"]
        for name, b in grp.items():
            v = b["COLUMN_MAP"].attrs["COMP_NAMES"]
            comp = v[0].decode() if isinstance(v, np.ndarray) else (v.decode() if isinstance(v, bytes) else str(v))
            out.append({"name": name, "rows": [r.split(",") for r in comp.splitlines()],
                        "levels": [int(x) for x in np.asarray(b["COLUMN_MAP"]["LEVELS"][...]).flatten()],
                        "ids": [int(x) for x in np.asarray(b["ID"][...]).flatten()],
                        "data": np.ascontiguousarray(b["DATA"][...], dtype=np.float64)})
    return out


_SCRATCH = tempfile.mkdtemp(prefix="wp293_g18_")


@functools.lru_cache(maxsize=None)
def _have_hdf5():
    try:
        import h5py  # noqa: F401
    except ImportError:
        return False
    return True


@functools.lru_cache(maxsize=None)
def _run(case, mat, resp, hdf5=True):
    """Record `resp` with the XML recorder (Gauss point 1) and, unless `tangent` or `hdf5` is False, with the Ladruno
    recorder and MPCO (every Gauss point); 4 steps of LoadControl 0.25. Returns the parsed outputs (cached)."""
    stem = os.path.join(_SCRATCH, f"{case}_{mat}_{resp}")
    hdf5 = hdf5 and resp != "tangent" and _have_hdf5()       # G18-F1: the HDF5 recorders crash on a matrix response
    _deck(case, mat)
    ops.recorder("Element", "-xml", stem + ".xml", "-ele", 1, "material", 1, resp)
    if hdf5:
        ops.recorder("ladruno", stem + ".ladruno", "-E", f"material.{resp}")
        ops.recorder("mpco", stem + ".mpco", "-E", f"material.{resp}")
    _analysis()
    rc = ops.analyze(4)
    width = len(ops.eleResponse(1, "material", 1, resp))
    ops.wipe()
    xml, _ = _xml_labels(stem + ".xml")
    res = {"rc": rc, "width": width, "xml": xml, "ladruno": None, "mpco": None}
    if hdf5:
        res["ladruno"] = _ladruno_buckets(stem + ".ladruno", resp)
        if os.path.exists(stem + ".mpco"):
            res["mpco"] = _mpco_buckets(stem + ".mpco", resp)
    return res


def _need_hdf5(res, mpco=True):
    if res["ladruno"] is None:
        pytest.skip("h5py not available")
    if mpco and res["mpco"] is None:
        pytest.skip("this build has no MPCO recorder")


# ------------------------------------------------------------------------------------------------ T1 parity
@pytest.mark.parametrize("resp", ["stress", "strain"])
@pytest.mark.parametrize("case", ["quadPE", "quadPS", "brick"])
def test_stress_strain_labels_equal_elastic_isotropic(case, resp):
    """T1: on the views NDMaterial names, LadrunoHS writes ElasticIsotropic's header: the MPCO META/COMPONENTS string
    (path `0.1.4.` included), the Ladruno recorder's COMP_NAMES and LEVELS, and the XML ResponseType list.
    Before (b3119501c): `0.1.C1,C2,C3;...` against `0.1.4.sigma11,...`, LEVELS 1 against 4, XML none."""
    hs, el = _run(case, "hs", resp), _run(case, "el", resp)
    assert hs["rc"] == 0 and el["rc"] == 0, (hs["rc"], el["rc"])
    want = _expected(resp, _CASE_VIEW[case])
    assert el["xml"] == want, ("control", el["xml"])                   # the probe's control validity
    assert hs["xml"] == want, hs["xml"]
    _need_hdf5(hs)
    lh, le = hs["ladruno"], el["ladruno"]
    assert len(lh) == 1 and len(le) == 1, ([b["name"] for b in lh], [b["name"] for b in le])
    assert lh[0]["rows"] == le[0]["rows"] and all(r == want for r in lh[0]["rows"]), lh[0]["rows"]
    assert lh[0]["levels"] == le[0]["levels"], (lh[0]["levels"], le[0]["levels"])
    mh, me = hs["mpco"], el["mpco"]
    assert len(mh) == 1 and len(me) == 1
    assert mh[0]["text"] == me[0]["text"], (mh[0]["text"], me[0]["text"])


# ------------------------------------------------------------------------------------------------ T2 other views
@pytest.mark.parametrize("resp", ["stress", "strain"])
def test_axisymmetric_labels(resp):
    """T2a: bbarQuad (the AxiSymmetric2D copy, 4 components): sigma11 sigma22 sigma33 sigma12 / eps11 eps22 eps33 eps12
    in the XML, MPCO and the Ladruno recorder. NDMaterial names nothing here (ElasticIsotropic: UnknownStress x4,
    follow-up draft G18-F3); before WP-310 LadrunoHS wrote C1..C4 and no XML labels."""
    res = _run("bbarQuad", "hs", resp)
    assert res["rc"] == 0
    want = _expected(resp, "AxiSymmetric")
    assert res["width"] == 4 and res["xml"] == want, res["xml"]
    _need_hdf5(res)
    assert all(r == want for r in res["ladruno"][0]["rows"]), res["ladruno"][0]["rows"]
    assert all(b == want for b in res["mpco"][0]["blocks"]), res["mpco"][0]["text"]


def _shell_xml(tmp_path, resp):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.nDMaterial("LadrunoHS", 1, 30000.0, 30000.0, 90000.0, 0.5, 50.0, 30.0, 0.0, "-stage", 1)
    ops.section("LayeredShell", 1, 3, 1, 0.1, 1, 0.1, 1, 0.1)
    for i, (x, y) in enumerate([(0, 0), (1, 0), (1, 1), (0, 1)], 1):
        ops.node(i, float(x), float(y), 0.0)
    for i in (1, 2):
        ops.fix(i, 1, 1, 1, 1, 1, 1)
    ops.element("ShellMITC4", 1, 1, 2, 3, 4, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(3, 0.0, -1.0, 0.0, 0.0, 0.0, 0.0)
    ops.load(4, 0.0, -1.0, 0.0, 0.0, 0.0, 0.0)
    xml = str(tmp_path / f"shell_{resp}.xml")
    ops.recorder("Element", "-xml", xml, "-ele", 1, "material", 1, "fiber", 1, resp)
    _analysis()
    rc = ops.analyze(4)
    width = len(ops.eleResponse(1, "material", 1, "fiber", 1, resp))
    ops.wipe()
    return rc, width, _xml_labels(xml)[0]


@pytest.mark.parametrize("resp", ["stress", "strain"])
def test_platefiber_labels(resp, tmp_path):
    """T2b: ShellMITC4 + LayeredShell (the PlateFiber copy, 5 components), XML: sigma11 sigma22 sigma12 sigma23
    sigma13 / eps11 eps22 eps12 eps23 eps13. Before: no ResponseType (ElasticIsotropic: UnknownStress x5)."""
    rc, width, labels = _shell_xml(tmp_path, resp)
    assert rc == 0
    want = _expected(resp, "PlateFiber")
    assert width == 5 and labels == want, labels


# ------------------------------------------------------------------------------------------------ T3 every response
@pytest.mark.parametrize("key", _ALL_KEYS)
def test_every_response_is_named(key):
    """T3: each of the 26 responses (19 of G18, 7 of G17) on the quad PlaneStrain view: the XML labels are the
    contract's, as many as eleResponse returns, and (the 25 vector responses) the Ladruno recorder's COMP_NAMES and MPCO's META/COMPONENTS
    carry the same list at every Gauss point, under the Material level (LEVELS 4, path `0.1.4.`, as ElasticIsotropic).
    Before: XML [], HDF5 C1..Cn (unnamed count = width for every key)."""
    res = _run("quadPE", "hs", key)
    assert res["rc"] == 0
    want = _expected(key, "PlaneStrain")
    _check_rules(want)
    assert res["xml"] == want, res["xml"]
    assert len(want) == res["width"], (len(want), res["width"])
    if key == "tangent":
        return                                                      # XML only (G18-F1)
    _need_hdf5(res)
    lad = res["ladruno"]
    assert len(lad) == 1 and lad[0]["ids"] == [1]
    assert lad[0]["rows"] == [want] * 4, lad[0]["rows"]
    assert lad[0]["levels"] == [4] * 4, lad[0]["levels"]
    mp = res["mpco"]
    assert len(mp) == 1 and mp[0]["ids"] == [1]
    assert mp[0]["blocks"] == [want] * 4 and mp[0]["prefixes"] == ["0.1.4."] * 4, mp[0]["text"]


@pytest.mark.parametrize("key", ["stress", "strain", "state", "strengthReduction"])
def test_brick_names_the_same_channels(key):
    """T3 on the ThreeDimensional view (stdBrick, 8 Gauss points): XML and both HDF5 recorders."""
    res = _run("brick", "hs", key)
    assert res["rc"] == 0
    want = _expected(key, "ThreeDimensional")
    assert res["xml"] == want and len(want) == res["width"], res["xml"]
    _need_hdf5(res)
    assert res["ladruno"][0]["rows"] == [want] * 8
    assert res["mpco"][0]["blocks"] == [want] * 8


def test_hssmall_alias_names_the_same():
    """LadrunoHSSmall is the same class (getClassType LadrunoHS): the same labels."""
    for key in ("stress", "smallStrainModulus", "state"):
        res = _run("quadPE", "hss", key, hdf5=False)
        assert res["rc"] == 0 and res["xml"] == _expected(key, "PlaneStrain"), (key, res["xml"])


# ------------------------------------------------------------------------------------------------ T4 aliases
@pytest.mark.parametrize("canon,alias", [(c, a) for c, al in _ALIASES.items() for a in al])
def test_aliases_emit_the_same_labels(canon, alias):
    """T4: an alias of a response emits the canonical labels, so a reader never depends on the spelling of the request.
    Before: [] for every alias, as for its canonical key (the alias invariant held vacuously)."""
    res = _run("quadPE", "hs", alias, hdf5=False)
    assert res["rc"] == 0
    assert res["xml"] == _expected(canon, "PlaneStrain"), (alias, res["xml"])


# ------------------------------------------------------------------------------------------------ T5 values unchanged
# sha256 of the recorded DATA (float64, the Ladruno recorder's DATA dataset; MPCO's STEP_* datasets concatenated in
# step order: the same bytes) on the build BEFORE WP-310 (b3119501c, win32 / MSVC), the decks above. WP-323 pinned 21 of
# these rows and 3 of _FILE_PIN again: the "hs" decks have -smallStrain, and the new strain measure gives the same numbers
# on these oedometer paths, but not the same bits. Stress, strain and state moved by at most 5.5e-13 relative, the tangent
# by 3e-8 (the central differences of -cornerSens fd in regime 4; 2e-12 with -cornerSens dual). The plane stress rows are
# plain HS and did not move.
_DATA_PIN = {
    ("bbarQuad", "state"): "2831cd51a50e58396abd214b9ccb8b1137a8945407ca609890e61e4287227d3d",
    ("bbarQuad", "strain"): "a0a6fe9b3bf87fb090501fb43b1d884ea6fbd9d797dd814e5e98f715db3d8d0f",
    ("bbarQuad", "stress"): "5ad24b27693f45b5a67530f624e0f32ad8d21d05d11e6945e282f5b634134ccc",
    ("brick", "G_sec"): "5ac8f3c7905825e4ec862e829012cf36597b441b04e1ca752c76348227ae88df",
    ("brick", "G_tan"): "19ea6f4e884adf60c854a4d240b4f4921d238dd9b8000fd1b044a4d1ac2efcbd",
    ("brick", "K0nc"): "df26ee0bfd77ebe2817ba0008a6e3b86da71f4ce5428dcfcda1eb40b3883089f",
    ("brick", "capParams"): "87d2ba8fc9a1ccfb8f0583500eaa73deea640fdebdb97bda2edd7e8264be74c2",
    ("brick", "e"): "4ff9f356d20905e7ec92f9e0feb7fac9abab589494e7552f1de4571dbc12544f",
    ("brick", "gamma_p"): "0751cc865dfefc6c3229b604c4b101d66b59694779cecaaf60cd99a1eaed56a5",
    ("brick", "implexClock"): "3bc0c6bb75e6bb56aa358429c42784dbb4404fe2dbbe07ac44d31f1d469e5803",
    ("brick", "implexError"): "5341e6b2646979a70e57653007a1f310169421ec9bdd9f1a5648f75ade005af1",
    ("brick", "p_p"): "0f5760fb360ba1540a00c727a11d6c07622470688a417506501406c6432f8073",
    ("brick", "regime"): "22c7acada5b964f82d7aa6a765cdb40e5a78052b3fd123bb894955d7ece8333a",
    ("brick", "smallStrainModulus"): "62005ba1e08778875b5e2daba7e9f71194c4c71940cec2cac45202ac1f83e8bf",
    ("brick", "state"): "482af9382917a61b6055b8d044f4753cb16f764004df3bfa3c4b563b2ab0aa13",
    ("brick", "strain"): "ff087917654e0f8f5927393f1c02075a8bdda599e9bf8c8ed301beac897819f6",
    ("brick", "strengthReduction"): "c4768761c4259c90ca2b2a2c2fd1278340e5a6321795a17dae411a360a2edbb7",
    ("brick", "stress"): "7f276184c92f60ef40da6f528a84576af1208a9ae7dfa5c3ceccceb207693db5",
    ("brick", "substepStats"): "bfe492baf731a0dbf6e1e050f5bc3fe8c1b049383194dcdf82f023bfa409f462",
    ("brick", "tangentMode"): "5341e6b2646979a70e57653007a1f310169421ec9bdd9f1a5648f75ade005af1",
    ("brick", "updateRefusals"): "076a27c79e5ace2a3d47f9dd2e83e4ff6ea8872b3c2218f66c92b89b55f36560",
    ("quadPE", "G_sec"): "29ccb568945338e4f1c4d1f1443895a3a766d4428cc68ef2d95a79060e5a614a",
    ("quadPE", "G_tan"): "4a1c4fbafb1eae4afafdb6561105c0762cec2fefc6b6d35a5b17cca0ff0943c1",
    ("quadPE", "K0nc"): "2ff9a3c38d93d04b65266c8f3c8e6ff34842baf33ceb7cd22246792f19a576f3",
    ("quadPE", "capParams"): "c8e7aeee19023b0ce60444d56e276f2b312b90ef796e61b832c2f74b4ece5a13",
    ("quadPE", "e"): "95337213c766f9322539fe0113f91413fd684819c2f68f51314069c9e9b564df",
    ("quadPE", "gamma_p"): "9b3449f138ccc94457d35115644ae8b0ccee3faa6c9419850e2bfe55f108f5bb",
    ("quadPE", "implexClock"): "660764a33b7afa23fbdfaf77c6599d1891899a4ce4d53dc59f22743f4b7aba6a",
    ("quadPE", "implexError"): "38723a2e5e8a17aa7950dc008209944e898f69a7bd10a23c839d341e935fd5ca",
    ("quadPE", "p_p"): "f0f992b8cde4209e82ad0407ec70159c3b40cf3760ec6385cd116fb1894b56a2",
    ("quadPE", "regime"): "9e698bd34f9891858a4b5a855b16594296dd1f1a6f9d03262192fe96578a8fb5",
    ("quadPE", "smallStrainModulus"): "a21ea915449ddc7a53a2378337ba633fe4cfe4a10d3e14cd11490407d5100e0d",
    ("quadPE", "state"): "2bff43f54d34034319c585439e2fa8eb34c3e8ff200f44a1de4757dfe5f409a5",
    ("quadPE", "strain"): "1626391cc1eec765a21b5f821f1743a1a17416fc0ab76a7a53d699c3acbc05e9",
    ("quadPE", "strengthReduction"): "a9b007c5b5fac044d47edf5449aee9cdf04daac8bbc6997bb5d9a0a9d70d16e2",
    ("quadPE", "stress"): "06dee64d72ed628d16f84ccb0df9cc82611a332f62485eba1403065d35e8993b",
    ("quadPE", "substepStats"): "9e132485d5107211de325a45e7917cbe3e4b5b9cde3e4ee91d7d2102317759ee",
    ("quadPE", "tangentMode"): "38723a2e5e8a17aa7950dc008209944e898f69a7bd10a23c839d341e935fd5ca",
    ("quadPE", "updateRefusals"): "5341e6b2646979a70e57653007a1f310169421ec9bdd9f1a5648f75ade005af1",
    ("quadPS", "state"): "8fceb345212df133a762914f6eba036da1cfb31ba2be3091daf0606c81a47e76",
    ("quadPS", "strain"): "576a9b4bff28648452c8ad80f351c206ee19ba152ac222a929732bf7535a98bf",
    ("quadPS", "stress"): "601608cfbaac4a7d0c11c99bb20753e5fe20b3aeb5447589a1274974a24d6b91",
}


def _sha(arrays):
    h = hashlib.sha256()
    for a in arrays:
        h.update(a.tobytes())
    return h.hexdigest()


@pytest.mark.parametrize("case,key", sorted(_DATA_PIN))
def test_recorded_values_unchanged(case, key):
    """T5a: the names are metadata: the recorded numbers are the pinned build's, bit for bit, in both HDF5 recorders
    (win32 pins; elsewhere the two recorders agree with each other)."""
    res = _run(case, "hs", key)
    assert res["rc"] == 0
    _need_hdf5(res)
    lad, mp = res["ladruno"], res["mpco"]
    assert len(lad) == 1 and len(mp) == 1
    s_lad, s_mp = _sha([lad[0]["data"]]), _sha(mp[0]["steps"])
    assert s_lad == s_mp, (case, key)
    # ci-coverage: partial -- the sha256 pin is the win32 / MSVC build's bits; every platform runs the recorder identity and T5b (WP-310 G18)
    if sys.platform == "win32":
        assert s_lad == _DATA_PIN[(case, key)], (case, key, s_lad)


@pytest.mark.parametrize("case,key", [("quadPE", "stress"), ("quadPE", "state"), ("quadPE", "smallStrainModulus"),
                                      ("quadPE", "strengthReduction"), ("brick", "stress"), ("bbarQuad", "strain")])
def test_recorded_values_equal_eleresponse(case, key, tmp_path):
    """T5b (every platform): the HDF5 DATA of every Gauss point equals `eleResponse` at every step, exactly."""
    if not _have_hdf5():
        pytest.skip("h5py not available")
    import numpy as np
    ngp = 8 if case == "brick" else 4
    _deck(case, "hs")
    lad_f, mp_f = str(tmp_path / "v.ladruno"), str(tmp_path / "v.mpco")
    ops.recorder("ladruno", lad_f, "-E", f"material.{key}")
    ops.recorder("mpco", mp_f, "-E", f"material.{key}")
    _analysis()
    want = []
    for _ in range(4):
        assert ops.analyze(1) == 0
        row = []
        for gp in range(1, ngp + 1):
            row += [float(v) for v in ops.eleResponse(1, "material", gp, key)]
        want.append(row)
    ops.wipe()
    want = np.array(want, dtype=np.float64)
    lad = _ladruno_buckets(lad_f, key)
    assert len(lad) == 1 and np.array_equal(lad[0]["data"].reshape(4, -1), want), (case, key)
    if os.path.exists(mp_f):
        mp = _mpco_buckets(mp_f, key)
        assert len(mp) == 1 and np.array_equal(np.vstack([s.reshape(1, -1) for s in mp[0]["steps"]]), want)


# `recorder Element -file` bytes on b3119501c (wave-c/G18/out/file_recorder_pins_before.json): the text recorders
# ignore tag/attr, so they are byte-identical.
_FILE_PIN = {
    "stress": "7f8fd1301bf7dab24ed3cd66879d430b46cf5aad62ce08ab2aede16178541a5f",
    "strain": "d4ec555ea6ee370e11bfb3e5d8eef3b847d7047b22f86339ea4d2844c860f59f",
    "tangent": "f03bdc0ddcc538b9a5d40d7ff95ca8cb9f02111a732a79ee0956eeb6e6d0ba10",
    "state": "b3e41bdeb7fd5a7f855c0c88776f69a89923dcfba891b8e0cde97ac937ffbabd",
    "regime": "46f429b29d8584516493fa4595b3cdeb34f99b454b721700e8fc1e6f2d8dc7df",
    "G_sec": "6325a9d48a80c4ca7bd33defd67866353cfc614dc72fa405c4ab8565459602a6",
    "strengthReduction": "7e820e2ef42ec991a27a126295a4583989b83ede9f19086512d5b805e93d532a",
    "implexClock": "170d9bbb7ea109d7c2e3b560faeec77d516052936dcedcd833e055f8a59c1b4c",
}


@pytest.mark.skipif(sys.platform != "win32", reason="the -file pins are the win32 / MSVC build's text")
@pytest.mark.parametrize("key", sorted(_FILE_PIN))
def test_file_recorder_bytes_unchanged(key, tmp_path):
    """T5c: `recorder Element -file` writes the pinned build's bytes (DataFileStream ignores tag / attr)."""
    _deck("quadPE", "hs")
    fn = str(tmp_path / f"filepin_{key}.out")
    ops.recorder("Element", "-file", fn, "-ele", 1, "material", 1, key)
    _analysis()
    assert ops.analyze(4) == 0
    ops.wipe()
    with open(fn, "rb") as f:
        data = f.read()
    # ci-coverage: partial -- win32 / MSVC text; the numbers themselves are pinned through T5a / T5b (WP-310 G18)
    assert hashlib.sha256(data).hexdigest() == _FILE_PIN[key], key


# ------------------------------------------------------------------------------------------------ T6 mixed mesh
def test_mixed_mesh_shares_one_bucket(tmp_path):
    """T6: an ElasticIsotropic quad and a LadrunoHS quad now write the same header, so both HDF5 recorders put them in
    ONE bucket (ids [1, 2]); before WP-310 they were two buckets ([201:0:0] ids [1], [201:0:1] ids [2]). This is a
    file-layout effect of the fix (G18-Q1). The rows of each element are the before build's (win32 pins)."""
    if not _have_hdf5():
        pytest.skip("h5py not available")
    import numpy as np
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.nDMaterial("ElasticIsotropic", 1, 30000.0, 0.3)
    ops.nDMaterial("LadrunoHS", 2, 30000.0, 30000.0, 90000.0, 0.5, 1.0, 30.0, 0.0, "-stage", 1, "-sig0", 100.0)
    for i, (x, y) in enumerate([(0, 0), (1, 0), (2, 0), (0, 1), (1, 1), (2, 1)], 1):
        ops.node(i, float(x), float(y))
    for i in (1, 2, 3):
        ops.fix(i, 1, 1)
    for i in (4, 5, 6):
        ops.fix(i, 1, 0)
    ops.element("quad", 1, 1, 2, 5, 4, 1.0, "PlaneStrain", 1)
    ops.element("quad", 2, 2, 3, 6, 5, 1.0, "PlaneStrain", 2)
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    for i in (4, 5, 6):
        ops.load(i, 0.0, -10.0)
    mp_f, lad_f = str(tmp_path / "mixed.mpco"), str(tmp_path / "mixed.ladruno")
    ops.recorder("mpco", mp_f, "-E", "material.stress")
    ops.recorder("ladruno", lad_f, "-E", "material.stress")
    _analysis()
    assert ops.analyze(4) == 0
    ops.wipe()
    pins = {1: "ce414f10c5a0968b8beda2701aa365ee1f9011dfd2cffb88a054cf49492e8250",
            2: "35a26654a2471596bb176d9e11e601d4229ac71538934c2f007bc63e54de8c04"}
    lad = _ladruno_buckets(lad_f, "stress")
    assert len(lad) == 1 and sorted(lad[0]["ids"]) == [1, 2], [(b["name"], b["ids"]) for b in lad]
    assert lad[0]["rows"] == [_stress_labels("PlaneStrain")] * len(lad[0]["rows"])
    for k, ele in enumerate(lad[0]["ids"]):
        rows = np.ascontiguousarray(lad[0]["data"][:, k:k + 1, :])
        # ci-coverage: partial -- win32 / MSVC bits (WP-310 G18)
        if sys.platform == "win32":
            assert _sha([rows]) == pins[ele], ("ladruno", ele)
    if os.path.exists(mp_f):
        mp = _mpco_buckets(mp_f, "stress")
        assert len(mp) == 1 and sorted(mp[0]["ids"]) == [1, 2], [(b["name"], b["ids"]) for b in mp]
        for k, ele in enumerate(mp[0]["ids"]):
            rows = [np.ascontiguousarray(s[k:k + 1, :]) for s in mp[0]["steps"]]
            if sys.platform == "win32":
                assert _sha(rows) == pins[ele], ("mpco", ele)


# ------------------------------------------------------------------------------------------------ T7 source lint
_RESPONSE_NEW = re.compile(r"\bnew\s+\w*Response\s*\(")


def _strip_comments(text):
    text = re.sub(r"/\*.*?\*/", "", text, flags=re.S)
    return re.sub(r"//[^\n]*", "", text)


@pytest.mark.skipif(not os.path.exists(_SRC), reason="LadrunoHS.cpp not in this checkout")
def test_every_response_goes_through_the_naming_helper():
    """T7 -- a SOURCE LINT, not a behaviour test: LadrunoHS.cpp constructs a Response object at exactly one place
    (`new MaterialResponse(` inside `hsNamedResponse`), so a response added later (G17's ids 20-26) cannot be added
    unnamed by accident. It reads the source text only: it cannot see a response built through another helper, a
    macro or a function in another file, so the review still checks that. Before WP-310: 19 occurrences."""
    with open(_SRC, "r", encoding="utf-8", errors="replace") as f:
        code = _strip_comments(f.read())
    hits = _RESPONSE_NEW.findall(code)
    assert len(hits) == 1 and "MaterialResponse" in hits[0], hits
    assert "hsNamedResponse" in code


# ------------------------------------------------------------------------------------------------ T8 tangent
@pytest.mark.parametrize("case", ["quadPE", "brick"])
def test_tangent_labels_xml_only(case):
    """T8: `tangent` (9 / 36 columns) is named tangent_ij_kl, row-major over the view's components, in the XML header.
    Only the XML recorder is exercised: both HDF5 recorders segfault on a matrix-valued material response for any
    material (ElasticIsotropic too; follow-up draft G18-F1). Before: no ResponseType."""
    res = _run(case, "hs", "tangent")
    assert res["rc"] == 0
    want = _tangent_labels(_CASE_VIEW[case])
    assert len(want) == res["width"] == {"quadPE": 9, "brick": 36}[case]
    assert res["xml"] == want, res["xml"]


# ------------------------------------------------------------------------------------------------ T9 empty requests
def test_unknown_key_falls_through_once(tmp_path):
    """T9a: an unknown key still reaches NDMaterial::setResponse untouched (no response, and exactly one
    NdMaterialOutput block in the XML header: NDMaterial's, so LadrunoHS opened none before falling through)."""
    _deck("quadPE", "hs")
    assert list(ops.eleResponse(1, "material", 1, "noSuchKey")) == []
    xml = str(tmp_path / "unknown.xml")
    ops.recorder("Element", "-xml", xml, "-ele", 1, "material", 1, "noSuchKey")
    _analysis()
    assert ops.analyze(1) == 0
    ops.wipe()
    labels, text = _xml_labels(xml)
    assert labels == [] and text.count("<NdMaterialOutput") == 1, text[:2000]


_ARGC0_CHILD = r'''
import sys
sys.path.insert(0, sys.argv[1]); sys.path.insert(0, sys.argv[2])
from _testbed import ops
ops.wipe(); ops.model("basic", "-ndm", 2, "-ndf", 2)
ops.nDMaterial("LadrunoHS", 1, 30000.0, 30000.0, 90000.0, 0.5, 1.0, 30.0, 0.0, "-stage", 1)
for i, (x, y) in enumerate([(0, 0), (1, 0), (1, 1), (0, 1)], 1):
    ops.node(i, float(x), float(y))
ops.element("quad", 1, 1, 2, 3, 4, 1.0, "PlaneStrain", 1)
print("ARGC0", list(ops.eleResponse(1, "material", 1)), flush=True)
print("DONE", flush=True)
'''


def test_empty_request_returns_no_response():
    """T9b (owner question G18-Q2, include): `eleResponse(e, 'material', gp)` with no key returns empty for LadrunoHS.
    Before WP-310 it went to NDMaterial::setResponse, which reads argv[0] with argc 0: a segfault (exit 139 / 0xC0000005),
    hence a child process. ElasticIsotropic still crashes there (NDMaterial.cpp, follow-up draft G18-F2)."""
    code, out = run_python_script(_ARGC0_CHILD, argv=[_DIST_BIN, HERE])
    assert code == 0, (code, out[-3000:])
    assert "ARGC0 []" in out and "DONE" in out, out[-3000:]


# ------------------------------------------------------------------------------------------------ T10 Tcl
_TCL = r'''
wipe
model basic -ndm 2 -ndf 2
nDMaterial LadrunoHS 1 30000.0 30000.0 90000.0 0.5 1.0 30.0 0.0 -stage 1 -sig0 100.0 -smallStrain 112500.0 2.0e-4
node 1 0.0 0.0
node 2 1.0 0.0
node 3 1.0 1.0
node 4 0.0 1.0
fix 1 1 1
fix 2 1 1
fix 3 1 0
fix 4 1 0
element quad 1 1 2 3 4 1.0 PlaneStrain 1
timeSeries Constant 1
pattern Plain 1 1 { load 3 0.0 -50.0; load 4 0.0 -50.0 }
timeSeries Linear 2
pattern Plain 2 2 { load 3 0.0 -20.0; load 4 0.0 -20.0 }
recorder Element -xml tcl_stress.xml -ele 1 material 1 stress
recorder Element -xml tcl_state.xml -ele 1 material 1 state
recorder Element -xml tcl_tangent.xml -ele 1 material 1 tangent
system FullGeneral
numberer Plain
constraints Plain
test NormDispIncr 1e-10 50 0
algorithm Newton
integrator LoadControl 0.25
analysis Static
puts "RC [analyze 4]"
wipe
'''


@pytest.mark.skipif(not _HAVE_EXE, reason="classic OpenSees exe not built")
def test_tcl_xml_recorder_names_the_columns(tmp_path):
    """T10: the Tcl interpreter (one parser, OPS_LadrunoHS) writes the same labels as Python."""
    path = str(tmp_path / "g18.tcl")
    with open(path, "w") as f:
        f.write(_TCL)
    p = subprocess.run([_EXE, path], capture_output=True, text=True, timeout=600, cwd=str(tmp_path), check=False,
                       env=dict(os.environ, LADRUNO_OPENSEES_QUIET="1"), stdin=subprocess.DEVNULL,
                       encoding="utf-8", errors="replace")
    out = p.stdout + p.stderr
    assert p.returncode == 0 and "RC 0" in out, out[-3000:]
    for key in ("stress", "state", "tangent"):
        labels, _ = _xml_labels(str(tmp_path / f"tcl_{key}.xml"))
        assert labels == _expected(key, "PlaneStrain"), (key, labels)
