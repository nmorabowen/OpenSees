"""WP-302: ladrunoSnapshot save refuses loudly what it cannot copy.

The source (jaabell/OpenSees fix/ladruno-snapshot-exact) saved every model and
silently left out the elements and materials that do not keep a snapshot, so a
restore could hand back a model whose nodes and opted-in points were at the copy
while the rest kept their latest state. On the fork, save refuses: the error
names each element (class and tag) and, below an opted-in element, each
material point (class and tag) that has not opted in. `-skipUnsupported` is the
explicit opt-out, which saves the rest with a warning.

A wrapper that forwards every name to an opted-in material is refused too:
the inner material vouches only for itself.

Also here: ASDPlasticMaterial3D, whose fork version claims every unknown
parameter name, keeps its snapshot (bitwise continuation) and passes the probe
on its own vouch, not through that catch-all.

Each case runs in a child interpreter (the snapshot slots are process-wide).
"""
import json
import subprocess
import sys

import pytest

pytest.importorskip("opensees")

HEAD = r'''
import json, sys
import opensees as ops
ops.wipe()
ops.model("basic", "-ndm", 3, "-ndf", 3)
H = 1.0
tag = 0
for k in range(2):
    for j in range(2):
        for i in range(2):
            tag += 1
            ops.node(tag, i * H, j * H, k * H)
for n in (1, 2, 3, 4):
    ops.fix(n, 1, 1, 1)
def brick(etype, etag, mat, *extra):
    ops.element(etype, etag, 1, 2, 4, 3, 5, 6, 8, 7, mat, *extra)

def save(*args):
    try:
        return ["ok", ops.ladrunoSnapshot("save", *args)]
    except Exception as e:
        return ["error", str(e)]
'''


def run(body):
    proc = subprocess.run([sys.executable, "-c", HEAD + body], capture_output=True,
                          text=True, timeout=300)
    assert proc.returncode == 0, proc.stdout[-2000:] + proc.stderr[-3000:]
    line = [l for l in proc.stdout.splitlines() if l.startswith("RESULT")][-1]
    return json.loads(line[len("RESULT"):]), proc.stderr


def test_refuses_an_element_class_that_has_not_opted_in():
    r, err = run(r'''
ops.nDMaterial("ElasticIsotropic", 7, 30000.0, 0.2)
brick("stdBrick", 42, 7)
print("RESULT" + json.dumps({"save": save()}))
''')
    assert r["save"][0] == "error", r
    assert "refused" in err
    assert "element 42 (stdBrick)" in err and "has not opted in" in err


def test_refuses_a_material_point_below_an_opted_in_element():
    r, err = run(r'''
ops.nDMaterial("ElasticIsotropic", 7, 30000.0, 0.2)
brick("LadrunoBrick", 5, 7)
print("RESULT" + json.dumps({"save": save()}))
''')
    assert r["save"][0] == "error", r
    assert "element 5 (LadrunoBrick)" in err
    assert "nDMaterial 7 (ElasticIsotropic)" in err


def test_refuses_a_forwarder_whose_material_has_not_opted_in():
    r, err = run(r'''
ops.uniaxialMaterial("Elastic", 3, 200000.0)
ops.element("CorotTruss", 9, 1, 5, 1.0, 3)
print("RESULT" + json.dumps({"save": save()}))
''')
    assert r["save"][0] == "error", r
    assert "element 9 (CorotTruss)" in err and "uniaxialMaterial 3 (" in err


def test_refuses_a_wrapper_that_forwards_to_an_opted_in_material():
    # InitStrainMaterial passes every unknown name to the LadrunoUniaxialJ2 it
    # wraps; the J2 vouches, but for itself, not for the wrapper, whose own
    # state the copy would leave out
    r, err = run(r'''
ops.uniaxialMaterial("LadrunoUniaxialJ2", 2, 200000.0, "-iso", "voce", 25.0, 15.0, 15.0, 500.0)
ops.uniaxialMaterial("InitStrainMaterial", 4, 2, 0.0)
ops.element("CorotTruss", 9, 1, 5, 1.0, 4)
print("RESULT" + json.dumps({"save": save()}))
''')
    assert r["save"][0] == "error", r
    assert "element 9 (CorotTruss)" in err and "uniaxialMaterial 4" in err


def test_skip_unsupported_saves_the_rest_with_a_warning_and_restore_works():
    r, err = run(r'''
ops.nDMaterial("ElasticIsotropic", 7, 30000.0, 0.2)
ops.uniaxialMaterial("LadrunoUniaxialJ2", 2, 200000.0, "-iso", "voce", 25.0, 15.0, 15.0, 500.0)
brick("stdBrick", 42, 7)
ops.element("CorotTruss", 9, 1, 5, 1.0, 2)
res = {"refused": save(), "skipped": save("-skipUnsupported"), "named": save("s1", "-skipUnsupported")}
res["restore"] = ops.ladrunoSnapshot("restore", "s1")
try:
    ops.ladrunoSnapshot("restore", "-skipUnsupported")
    res["flagOnRestore"] = "accepted"
except Exception:
    res["flagOnRestore"] = "rejected"
print("RESULT" + json.dumps(res))
''')
    assert r["refused"][0] == "error"
    # the opted-in bar's material is the one object that took part
    assert r["skipped"] == ["ok", 1] and r["named"] == ["ok", 1], r
    assert r["restore"] == 1
    assert r["flagOnRestore"] == "rejected"
    assert "-skipUnsupported: 1 object(s) left out of the copy" in err
    assert "element 42 (stdBrick)" in err


ASDP = r'''
ops.nDMaterial(
    "ASDPlasticMaterial3D", 1,
    "VonMises_YF", "VonMises_PF", "LinearIsotropic3D_EL",
    "BackStress(TensorLinearHardeningFunction):YieldStress(ScalarLinearHardeningFunction):",
    "Begin_Model_Parameters",
    "YoungsModulus", 30000.0, "PoissonsRatio", 0.25,
    "ScalarLinearHardeningParameter", 300.0,
    "TensorLinearHardeningParameter", 600.0,
    "MassDensity", 0.0,
    "End_Model_Parameters",
    "Begin_Internal_Variables",
    "YieldStress", 20.0,
    "BackStress", 0., 0., 0., 0., 0., 0.,
    "End_Internal_Variables",
)
brick("LadrunoBrick", 1, 1)
path = [0.0]
cur = 0.0
for p in [0.002, -0.002, 0.004, -0.004]:
    path += [cur + (p - cur) * i / 5 for i in range(1, 6)]
    cur = p
ops.timeSeries("Path", 1, "-dt", 1.0, "-values", *path)
ops.pattern("Plain", 1, 1)
for n in (5, 6, 7, 8):
    ops.sp(n, 1, 1.0)
ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("UmfPack")
ops.test("NormDispIncr", 1e-10, 50, 0); ops.algorithm("Newton")
ops.integrator("LoadControl", 1.0); ops.analysis("Static")

def probe():
    ops.reactions()
    out = [sum(ops.nodeReaction(n, 1) for n in (1, 2, 3, 4))]
    out += list(ops.eleResponse(1, "material", 1, "stress"))
    return [v.hex() for v in out]

res = {}
for i in range(7):
    assert ops.analyze(1) == 0
res["save"] = save()
A = []
for i in range(10):
    assert ops.analyze(1) == 0
    A.append(probe())
res["restore"] = ops.ladrunoSnapshot("restore")
B = []
for i in range(10):
    assert ops.analyze(1) == 0
    B.append(probe())
res["A"], res["B"] = A, B
res["maxStress"] = max(abs(float.fromhex(r[1])) for r in A)
print("RESULT" + json.dumps(res))
'''


def test_asdplastic_opts_in_and_restore_repeats_the_run_bitwise():
    r, err = run(ASDP)
    assert r["save"][0] == "ok", (r["save"], err[-2000:])
    assert r["save"][1] >= 1 and r["restore"] == r["save"][1]
    assert r["A"] == r["B"]
    assert r["maxStress"] > 0.0
