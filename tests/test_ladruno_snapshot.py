"""ladrunoSnapshot with Ladruño concrete and steel: restore repeats the run bit for bit.

Model (N, mm): a 100 x 100 x 300 column of three LadrunoBrick -formulation ssp
elements in LadrunoConcrete3D (CDPM2, -autoRegularization, with and without
-implex) or ASDConcrete3D -implex, with a
LadrunoUniaxialJ2 bar (CorotTruss) on each vertical edge. Base fixed; the top
nodes carry an axial load and a cyclic lateral displacement path that cracks
the concrete and yields the bars (their yield stress is set low for that).

After n1 steps the state is saved, the run continues m steps (A), the state is
restored and the same m steps are run again (B). B must equal A exactly: the
material points (concrete IMPL-EX history and damage, bar back-stresses), the
bricks' hourglass shadow copies and their committed damage, the nodes and the
domain time are all in the snapshot. Also checked: the number of objects that
take part, named slots, the time restore without setTime, clear.

Runs in a child interpreter (the snapshot slots are process-wide).

Ported from jaabell/OpenSees fix/ladruno-snapshot-exact (77625e62f, e1386636d,
3636b583c; J.A. Abell) by WP-302. Two changes, both because the fork lacks a
feature of that lineage: the continuation case drives the lateral load with a
Linear series under DisplacementControl (the fork has no ContinuationTimeSeries
/ OPS_ContinuationLambda), and ASDConcrete3D runs without -implexReport, which
the fork does not have; the -implexReport reaction-balance case is not ported
(it tests that option, not the snapshot). Added by WP-302: the
ASDPlasticMaterial3D case.

WP-302b (every Ladruno class opts in) adds one bitwise save -> run -> restore ->
rerun case per family below (2D continuum, 3D continuum, membranes, beams,
embedded/couplings, nD materials A and B, uniaxial), each with its own child
script, plus refusal cases for what a family still refuses.
"""
import json
import subprocess
import sys

import pytest

pytest.importorskip("opensees")

SCRIPT = r'''
import json, sys
import opensees as ops

mode = sys.argv[1]
implex = mode == "implex"
n1, m = 18, 18          # the path below has 36 steps

ops.wipe()
ops.model("basic", "-ndm", 3, "-ndf", 3)
B, H = 100.0, 100.0
tag = 0
for k in range(4):
    for j in range(2):
        for i in range(2):
            tag += 1
            ops.node(tag, i * B, j * B, k * H)
def nid(i, j, k): return 1 + i + 2 * j + 4 * k
for i in range(2):
    for j in range(2):
        ops.fix(nid(i, j, 0), 1, 1, 1)
if mode == "asd":
    ops.nDMaterial("ASDConcrete3D", 1, 31030.0, 0.2, "-fc", 42.8, "-ft", 2.03, "-implex")
else:
    args = ["LadrunoConcrete3D", 1, 31030.0, 0.2, 42.8, 2.03, 0.1, 20.0, "-autoRegularization"]
    if implex:
        args.append("-implex")
    ops.nDMaterial(*args)
# low yield stress so that the bars yield at these small drifts
ops.uniaxialMaterial("LadrunoUniaxialJ2", 2, 200000.0, "-iso", "voce", 25.0, 15.0, 15.0, 500.0,
                     "-kin", 1, 3000.0, 20.0)
for k in range(3):
    ops.element("LadrunoBrick", 1 + k,
                nid(0, 0, k), nid(1, 0, k), nid(1, 1, k), nid(0, 1, k),
                nid(0, 0, k + 1), nid(1, 0, k + 1), nid(1, 1, k + 1), nid(0, 1, k + 1),
                1, "-formulation", "ssp")
etag = 10
for i in range(2):
    for j in range(2):
        for k in range(3):
            etag += 1
            ops.element("CorotTruss", etag, nid(i, j, k), nid(i, j, k + 1), 200.0, 2)
top = [nid(i, j, 3) for i in range(2) for j in range(2)]

ops.timeSeries("Linear", 1)
ops.pattern("Plain", 1, 1)
for n in top:
    ops.load(n, 0.0, 0.0, -20000.0)
ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("UmfPack")
ops.test("NormDispIncr", 1e-6, 50, 0); ops.algorithm("Newton")
ops.integrator("LoadControl", 0.25); ops.analysis("Static")
assert ops.analyze(4) == 0
ops.loadConst("-time", 0.0)
ops.wipeAnalysis()

path = [0.0]
cur = 0.0
for p in [0.15, -0.15, 0.35, -0.35, 0.6, -0.6]:
    n = 6
    path += [cur + (p - cur) * i / n for i in range(1, n + 1)]
    cur = p
ops.timeSeries("Path", 100, "-dt", 1.0, "-values", *path)
ops.pattern("Plain", 100, 100)
for n in top:
    ops.sp(n, 1, 1.0)
ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("UmfPack")
ops.test("NormDispIncr", 1e-5, 50, 0); ops.algorithm("KrylovNewton")
ops.integrator("LoadControl", 1.0); ops.analysis("Static")

def step():
    if ops.analyze(1) != 0:
        ops.algorithm("ModifiedNewton", "-initial")
        ok = ops.analyze(1)
        ops.algorithm("KrylovNewton")
        assert ok == 0, "step failed at time %g" % ops.getTime()

def probe():
    ops.reactions()
    out = [sum(ops.nodeReaction(nid(i, j, 0), 1) for i in range(2) for j in range(2)),
           sum(ops.nodeReaction(nid(i, j, 0), 3) for i in range(2) for j in range(2))]
    for n in ops.getNodeTags():
        out += list(ops.nodeDisp(n))
    for e in range(11, 23):
        out.append(ops.eleResponse(e, "axialForce")[0])
    return [v.hex() for v in out]

res = {}
for i in range(n1):
    step()
res["t1"] = ops.getTime()
res["save"] = ops.ladrunoSnapshot("save")
res["saveNamed"] = ops.ladrunoSnapshot("save", "branch")
A = []
for i in range(m):
    step()
    A.append(probe())
res["tA"] = ops.getTime()
endA = probe()
res["saveEnd"] = ops.ladrunoSnapshot("save", "end")
res["restore"] = ops.ladrunoSnapshot("restore")
res["tRestored"] = ops.getTime()
B = []
for i in range(m):
    step()
    B.append(probe())
res["restoreNamed"] = ops.ladrunoSnapshot("restore", "branch")
res["tNamed"] = ops.getTime()
C = []
for i in range(m):
    step()
    C.append(probe())
ops.ladrunoSnapshot("restore", "end")
res["endEqual"] = probe() == endA
res["tEnd"] = ops.getTime()
res["clear"] = ops.ladrunoSnapshot("clear", "branch")
res["A"], res["B"], res["C"] = A, B, C
# A must actually be nonlinear: the bars yield
res["maxBarStress"] = max(abs(float.fromhex(v)) / 200.0 for r in A for v in r[-12:])
print("RESULT" + json.dumps(res))
'''


def run(mode):
    proc = subprocess.run([sys.executable, "-c", SCRIPT, mode], capture_output=True,
                          text=True, timeout=600)
    assert proc.returncode == 0, proc.stdout[-2000:] + proc.stderr[-3000:]
    line = [l for l in proc.stdout.splitlines() if l.startswith("RESULT")][-1]
    return json.loads(line[len("RESULT"):]), proc.stderr


# per brick: 8 material slots (ssp passes the names to all of them) + 8 hourglass
# shadow copies + the element's own record; per bar: its material
EXPECTED_COUNT = 3 * 17 + 12


@pytest.mark.parametrize("mode", ["implicit", "implex", "asd"])
def test_restore_repeats_the_run_bitwise(mode):
    r, err = run(mode)
    assert r["maxBarStress"] > 25.0, "the bars should yield (test not nonlinear enough)"
    for key in ("save", "saveNamed", "saveEnd", "restore", "restoreNamed"):
        assert r[key] == EXPECTED_COUNT, (key, r[key])
    assert r["A"] == r["B"], "restore of the default slot"
    assert r["A"] == r["C"], "restore of a named slot"
    # restore puts the domain time back (no setTime in the script)
    assert r["tRestored"] == r["t1"] and r["tNamed"] == r["t1"]
    assert r["endEqual"] and r["tEnd"] == r["tA"]
    assert r["clear"] == EXPECTED_COUNT
    assert "no objects were able" not in err


# ---------------------------------------------------------------------------
# Mixed control as the NE storey driver: the lateral force follows a Linear series
# driven by DisplacementControl (WP-302: the source drove a ContinuationTimeSeries
# with DisplacementControl -dt, which the fork does not have; here the load factor
# is the domain time), B-bar bricks with ASDConcrete3D -implex -shearRetention.
# The snapshot must carry the load factor and the shear-retention crack normal;
# the integrator is re-issued every step, as the driver does.
CONT_SCRIPT = SCRIPT.split("ops.timeSeries(\"Linear\", 1)")[0].replace(
    '"-fc", 42.8, "-ft", 2.03, "-implex")',
    '"-fc", 42.8, "-ft", 2.03, "-implex", "-shearRetention", 0.1, 0.005)').replace(
    '1, "-formulation", "ssp")', '1, "-formulation", "bbar")') + r"""
ops.timeSeries("Linear", 1)
ops.pattern("Plain", 1, 1)
for n in top:
    ops.load(n, 0.0, 0.0, -20000.0)
ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("UmfPack")
ops.test("NormDispIncr", 1e-6, 50, 0); ops.algorithm("Newton")
ops.integrator("LoadControl", 0.25); ops.analysis("Static")
assert ops.analyze(4) == 0
ops.loadConst("-time", 0.0)
ops.wipeAnalysis()
ops.timeSeries("Linear", 500)
ops.pattern("Plain", 500, 500)
for n in top:
    ops.load(n, 0.25, 0.0, 0.0)
ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("UmfPack")
ops.test("NormDispIncr", 1e-5, 50, 0); ops.algorithm("KrylovNewton"); ops.analysis("Static")
ctrl = top[0]
du = []
cur = 0.0
for p in [0.15, -0.15, 0.3]:
    du += [(p - cur) / 8] * 8
    cur = p

def step(i):
    ops.integrator("DisplacementControl", ctrl, 1, du[i])
    if ops.analyze(1) != 0:
        ops.algorithm("ModifiedNewton", "-initial")
        ok = ops.analyze(1)
        ops.algorithm("KrylovNewton")
        assert ok == 0, "step failed at time %g" % ops.getTime()

def probe():
    ops.reactions()
    out = [ops.getLoadFactor(500), sum(ops.nodeReaction(nid(i, j, 0), 1) for i in range(2) for j in range(2))]
    for n in ops.getNodeTags():
        out += list(ops.nodeDisp(n))
    return [v.hex() for v in out]

n1, m = 12, 12
res = {}
for i in range(n1):
    step(i)
res["save"] = ops.ladrunoSnapshot("save", "cont")
lam1 = ops.getLoadFactor(500)
A = []
for i in range(n1, n1 + m):
    step(i)
    A.append(probe())
res["restore"] = ops.ladrunoSnapshot("restore", "cont")
res["lamRestored"] = ops.getLoadFactor(500) == lam1
B = []
for i in range(n1, n1 + m):
    step(i)
    B.append(probe())
res["A"], res["B"] = A, B
res["maxV"] = max(abs(float.fromhex(r[1])) for r in A)
print("RESULT" + json.dumps(res))
"""


def test_restore_continuation_load_factor_and_shear_retention_bitwise():
    proc = subprocess.run([sys.executable, "-c", CONT_SCRIPT, "asd"], capture_output=True, text=True, timeout=600)
    assert proc.returncode == 0, proc.stdout[-2000:] + proc.stderr[-3000:]
    r = json.loads([l for l in proc.stdout.splitlines() if l.startswith("RESULT")][-1][len("RESULT"):])
    # WP-302: 5 kN, not the source's 10 kN: without -implexReport explicit (absent in the
    # fork) the peak lateral force of this path is 9.2 kN; the check only guards that the
    # column carries a real lateral force
    assert r["maxV"] > 5.0e3, "the column should carry a lateral force"
    assert r["save"] > 0 and r["restore"] == r["save"]
    assert r["lamRestored"], "the continuation load factor is restored"
    assert r["A"] == r["B"]


# ---------------------------------------------------------------------------
# WP-302b, 2D solid family: LadrunoQuad (-formulation eas: the committed EAS
# alphaCommit; -formulation ssp: the hourglass shadow copies and their committed
# omega) beside two LadrunoCST triangles (an element with no state of its own:
# it vouches, probes and passes the names to its material point), all in
# LadrunoJ2 plane strain with kinematic hardening (and Lemaitre damage under
# ssp, so the shadows' damage channel is live). A two-quad column is pushed
# back and forth at the top until it yields; save at n1, run m (A), restore,
# run m again (B): B must equal A bit for bit.
SNAP2D_SCRIPT = r'''
import json, sys
import opensees as ops

form = sys.argv[1]
n1, m = 18, 18          # the path below has 36 steps

ops.wipe()
ops.model("basic", "-ndm", 2, "-ndf", 2)
# quad column x in [0,1], y in [0,2]; CST pair at x in [1,2], y in [0,1]
crd = {1: (0, 0), 2: (1, 0), 3: (1, 1), 4: (0, 1), 5: (1, 2), 6: (0, 2), 7: (2, 0), 8: (2, 1)}
for n, (x, y) in crd.items():
    ops.node(n, float(x), float(y))
for n in (1, 2, 7):
    ops.fix(n, 1, 1)
args = ["LadrunoJ2", 1, 166666.7, 76923.1, "-iso", "voce", 250.0, 100.0, 20.0, 500.0,
        "-kin", 1, 20000.0, 200.0]
if form == "ssp":
    args += ["-damage", "lemaitre", 0.5, 1.0, 0.0, 0.5]
ops.nDMaterial(*args)
ops.element("LadrunoQuad", 1, 1, 2, 3, 4, 1, "-formulation", form, "-type", "PlaneStrain")
ops.element("LadrunoQuad", 2, 4, 3, 5, 6, 1, "-formulation", form, "-type", "PlaneStrain")
ops.element("LadrunoCST", 3, 2, 7, 8, 1, "-type", "PlaneStrain")
ops.element("LadrunoCST", 4, 2, 8, 3, 1, "-type", "PlaneStrain")

path = [0.0]
cur = 0.0
# increments of at most 0.002 at the top: at the 0.0033 of a coarser path the
# first plastic step diverges (eas: the enhanced-strain Newton fails)
for p in [0.006, -0.006, 0.012, -0.012]:
    n = 6 if abs(p) < 0.01 else 12
    path += [cur + (p - cur) * i / n for i in range(1, n + 1)]
    cur = p
ops.timeSeries("Path", 1, "-dt", 1.0, "-values", *path)
ops.pattern("Plain", 1, 1)
for n in (5, 6):
    ops.sp(n, 1, 1.0)
ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("UmfPack")
ops.test("NormDispIncr", 1e-8, 50, 0); ops.algorithm("Newton")
ops.integrator("LoadControl", 1.0); ops.analysis("Static")

def step():
    if ops.analyze(1) != 0:
        ops.algorithm("ModifiedNewton", "-initial")
        ok = ops.analyze(1)
        ops.algorithm("Newton")
        assert ok == 0, "step failed at time %g" % ops.getTime()

def probe():
    ops.reactions()
    out = [sum(ops.nodeReaction(n, 1) for n in (1, 2, 7)),
           sum(ops.nodeReaction(n, 2) for n in (1, 2, 7))]
    for n in ops.getNodeTags():
        out += list(ops.nodeDisp(n))
    for e in (1, 2):
        out += list(ops.eleResponse(e, "stress"))
        if form == "ssp":
            out += list(ops.eleResponse(e, "hourglass"))
    for e in (3, 4):
        out += list(ops.eleResponse(e, "stress"))
    return [float(v).hex() for v in out]

res = {}
for i in range(n1):
    step()
res["save"] = ops.ladrunoSnapshot("save")
A = []
for i in range(m):
    step()
    A.append(probe())
res["restore"] = ops.ladrunoSnapshot("restore")
B = []
for i in range(m):
    step()
    B.append(probe())
res["A"], res["B"] = A, B
# under ssp the quads' one live point (the centroid) stays elastic on this path;
# the CSTs yield and the shadow Gauss points damage (hourglass omega > 0)
res["ebarP"] = max(ops.eleResponse(e, "material", "1", "ebarP")[0] for e in (1, 2, 3, 4))
res["hgOmega"] = max(ops.eleResponse(e, "hourglass")[1] for e in (1, 2)) if form == "ssp" else 0.0
res["clear"] = ops.ladrunoSnapshot("clear")
print("RESULT" + json.dumps(res))
'''


def run_snap2d(form):
    proc = subprocess.run([sys.executable, "-c", SNAP2D_SCRIPT, form], capture_output=True,
                          text=True, timeout=300)
    assert proc.returncode == 0, proc.stdout[-2000:] + proc.stderr[-3000:]
    line = [l for l in proc.stdout.splitlines() if l.startswith("RESULT")][-1]
    return json.loads(line[len("RESULT"):]), proc.stderr


# per quad: 4 material points + the element's own record (+ 4 hourglass shadow
# copies under ssp, built because LadrunoJ2 has a "damage" channel); per CST: its
# one material point (the element adds no record of its own)
SNAP2D_COUNT = {"eas": 2 * 5 + 2, "ssp": 2 * 9 + 2}


@pytest.mark.parametrize("form", ["eas", "ssp"])
def test_snapshot_2d_ladrunoquad_cst_restore_bitwise(form):
    r, err = run_snap2d(form)
    assert r["ebarP"] > 0.0, "the model should yield (test not nonlinear enough)"
    if form == "ssp":
        assert r["hgOmega"] > 0.0, "the hourglass shadows should damage"
    for key in ("save", "restore", "clear"):
        assert r[key] == SNAP2D_COUNT[form], (key, r[key])
    assert r["A"] == r["B"], "restore of the default slot"
    assert "refused" not in err


SNAP2D_REFUSE = r'''
import opensees as ops
ops.wipe()
ops.model("basic", "-ndm", 2, "-ndf", 2)
for n, (x, y) in {1: (0, 0), 2: (1, 0), 3: (1, 1), 4: (0, 1)}.items():
    ops.node(n, float(x), float(y))
ops.fix(1, 1, 1); ops.fix(2, 1, 1)
ops.nDMaterial("ElasticIsotropic", 1, 200000.0, 0.3)
ops.element("LadrunoQuad", 1, 1, 2, 3, 4, 1, "-formulation", "eas", "-type", "PlaneStrain")
try:
    ops.ladrunoSnapshot("save")
    print("SAVED")
except Exception:
    print("REFUSED")
'''


def test_snapshot_2d_ladrunoquad_refuses_vanilla_material():
    proc = subprocess.run([sys.executable, "-c", SNAP2D_REFUSE], capture_output=True,
                          text=True, timeout=120)
    assert "REFUSED" in proc.stdout, proc.stdout + proc.stderr
    assert "LadrunoQuad" in proc.stderr and "has not opted in" in proc.stderr, proc.stderr


# ---------------------------------------------------------------------------
# WP-302b, 3D solid family: LadrunoSolidShell (EAS alphaCommit of its own) in
# LadrunoConcrete3D -implex. A 400 x 100 x 60 cantilever strip of four
# solid-shell elements (thickness along z), clamped at x = 0; the tip nodes
# follow a cyclic transverse displacement path that cracks the concrete at the root. Restore
# must repeat the run bit for bit: the material points and the element's EAS
# parameter are in the snapshot. Also checked: a LadrunoBrick20 and a
# BezierTet10 pass the probe (save counts their material points, as neither
# keeps state of its own), and a LadrunoBrick20 with -damp is refused.
SOLID3D_SCRIPT = r'''
import json, sys
import opensees as ops

n1, m = 12, 12          # the path below has 24 steps

ops.wipe()
ops.model("basic", "-ndm", 3, "-ndf", 3)
L, W, T, NE = 400.0, 100.0, 60.0, 4
def nid(i, j, k): return 1 + i + (NE + 1) * (j + 2 * k)
for k in range(2):
    for j in range(2):
        for i in range(NE + 1):
            ops.node(nid(i, j, k), i * L / NE, j * W, k * T)
for j in range(2):
    for k in range(2):
        ops.fix(nid(0, j, k), 1, 1, 1)
# -implex: the cracking strip converges every step (the implicit return stalls
# after the root cracks under displacement control)
ops.nDMaterial("LadrunoConcrete3D", 1, 31030.0, 0.2, 42.8, 2.03, 0.1, 20.0, "-autoRegularization", "-implex")
for i in range(NE):
    ops.element("LadrunoSolidShell", 1 + i,
                nid(i, 0, 0), nid(i + 1, 0, 0), nid(i + 1, 1, 0), nid(i, 1, 0),
                nid(i, 0, 1), nid(i + 1, 0, 1), nid(i + 1, 1, 1), nid(i, 1, 1), 1)
tip = [nid(NE, j, k) for j in range(2) for k in range(2)]

path = [0.0]
cur = 0.0
for p in [0.25, -0.25, 0.6, -0.6]:
    n = 6
    path += [cur + (p - cur) * i / n for i in range(1, n + 1)]
    cur = p
ops.timeSeries("Path", 100, "-dt", 1.0, "-values", *path)
ops.pattern("Plain", 100, 100)
for n in tip:
    ops.sp(n, 3, 1.0)
ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("UmfPack")
ops.test("NormDispIncr", 1e-6, 30, 0); ops.algorithm("KrylovNewton")
ops.integrator("LoadControl", 1.0); ops.analysis("Static")

def step():
    if ops.analyze(1) != 0:
        ops.algorithm("ModifiedNewton", "-initial")
        ok = ops.analyze(1)
        ops.algorithm("KrylovNewton")
        assert ok == 0, "step failed at time %g" % ops.getTime()

def probe():
    ops.reactions()
    out = [sum(ops.nodeReaction(n, 3) for n in tip)]
    for n in ops.getNodeTags():
        out += list(ops.nodeDisp(n))
    for e in range(1, NE + 1):
        out += list(ops.eleResponse(e, "alpha"))
    return [v.hex() for v in out]

res = {}
secant = []
for i in range(n1):
    step()
    ops.reactions()
    d = ops.nodeDisp(tip[0], 3)
    if abs(d) > 1e-12:
        secant.append(abs(sum(ops.nodeReaction(n, 3) for n in tip) / d))
res["t1"] = ops.getTime()
res["save"] = ops.ladrunoSnapshot("save")
A = []
for i in range(m):
    step()
    A.append(probe())
    # no second reactions() here: every resisting-force pass of the solid shell
    # takes an enhanced-strain Newton step from the trial alpha, so A and B must
    # query the elements exactly alike (probe() already formed the reactions)
    d = ops.nodeDisp(tip[0], 3)
    if abs(d) > 1e-12:
        secant.append(abs(sum(ops.nodeReaction(n, 3) for n in tip) / d))
res["restore"] = ops.ladrunoSnapshot("restore")
res["tRestored"] = ops.getTime()
B = []
for i in range(m):
    step()
    B.append(probe())
res["clear"] = ops.ladrunoSnapshot("clear")
res["A"], res["B"] = A, B
# A must actually be nonlinear: cracking at the root softens the strip
res["softening"] = min(secant) / secant[0]
res["alphaMax"] = max(abs(float.fromhex(v)) for r in A for v in r[-NE:])

# the other two classes of the family: the probe passes, save counts the points
ops.wipe()
ops.model("basic", "-ndm", 3, "-ndf", 3)
ops.nDMaterial("LadrunoConcrete3D", 1, 31030.0, 0.2, 42.8, 2.03, 0.1, 20.0, "-autoRegularization")
# 20-node brick: 8 corners + 12 mid-edge nodes of the unit cube (x100)
corners = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
edges = [(0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6), (6, 7), (7, 4), (0, 4), (1, 5), (2, 6), (3, 7)]
pts = [tuple(100.0 * c for c in p) for p in corners]
pts += [tuple(0.5 * (pts[a][q] + pts[b][q]) for q in range(3)) for a, b in edges]
for t, p in enumerate(pts):
    ops.node(1 + t, *p)
ops.element("LadrunoBrick20", 1, *range(1, 21), 1)
# 10-node tet on four of the cube corners (+ its six mid-edge nodes)
tv = [100, 101, 102, 103]
tvp = [(0.0, 0.0, 300.0), (100.0, 0.0, 300.0), (0.0, 100.0, 300.0), (0.0, 0.0, 400.0)]
for t, p in zip(tv, tvp):
    ops.node(t, *p)
tedges = [(0, 1), (1, 2), (0, 2), (0, 3), (2, 3), (1, 3)]   # BezierTet10 nodes 5..10
for q, (a, b) in enumerate(tedges):
    ops.node(104 + q, *[0.5 * (tvp[a][c] + tvp[b][c]) for c in range(3)])
ops.element("BezierTet10", 2, *range(100, 110), 1)
res["saveOthers"] = ops.ladrunoSnapshot("save")
res["clearOthers"] = ops.ladrunoSnapshot("clear")
print("RESULT" + json.dumps(res))
'''

# LadrunoBrick20 with -damp: the Damping objects keep state the copy lacks
SOLID3D_DAMP_SCRIPT = r'''
import opensees as ops
ops.wipe()
ops.model("basic", "-ndm", 3, "-ndf", 3)
# an opted-in material, so the damping refusal is the only one
ops.nDMaterial("LadrunoConcrete3D", 1, 31030.0, 0.2, 42.8, 2.03, 0.1, 20.0, "-autoRegularization")
corners = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
edges = [(0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6), (6, 7), (7, 4), (0, 4), (1, 5), (2, 6), (3, 7)]
pts = [tuple(100.0 * c for c in p) for p in corners]
pts += [tuple(0.5 * (pts[a][q] + pts[b][q]) for q in range(3)) for a, b in edges]
for t, p in enumerate(pts):
    ops.node(1 + t, *p)
ops.damping("Uniform", 1, 0.05, 1.0, 100.0)
ops.element("LadrunoBrick20", 1, *range(1, 21), 1, "-damp", 1)
try:
    r = ops.ladrunoSnapshot("save")
    print("RESULT saved" if r is not None and r >= 0 else "RESULT refused")
except Exception:
    print("RESULT refused")
'''


def _run_solid3d(script):
    proc = subprocess.run([sys.executable, "-c", script], capture_output=True,
                          text=True, timeout=600)
    assert proc.returncode == 0, proc.stdout[-2000:] + proc.stderr[-3000:]
    line = [l for l in proc.stdout.splitlines() if l.startswith("RESULT")][-1]
    return line[len("RESULT"):], proc.stderr


def test_snapshot_3d_solid_shell_concrete_bitwise():
    out, err = _run_solid3d(SOLID3D_SCRIPT)
    r = json.loads(out)
    assert r["softening"] < 0.9, "the strip should crack (test not nonlinear enough): %g" % r["softening"]
    assert r["alphaMax"] > 0.0, "the EAS parameter should be live"
    # 4 elements x (8 material points + the element's own alphaCommit)
    for key in ("save", "restore", "clear"):
        assert r[key] == 4 * 9, (key, r[key])
    assert r["A"] == r["B"], "restore must repeat the run bit for bit"
    assert r["tRestored"] == r["t1"]
    # LadrunoBrick20 (27 points) + BezierTet10 (4 points): no state of their own
    assert r["saveOthers"] == 27 + 4 and r["clearOthers"] == 27 + 4
    assert "not opted in" not in err


def test_snapshot_3d_brick20_damping_refused():
    out, err = _run_solid3d(SOLID3D_DAMP_SCRIPT)
    assert out.strip() == "refused", out
    assert "damping 1" in err and "LadrunoBrick20" in err, err[-2000:]
    assert "refused: 1 object(s)" in err, err[-2000:]


# ---------------------------------------------------------------------------
# WP-302b, shells family: LadrunoMembrane with a plane-stress LadrunoConcrete3D
# (the element takes getCopy("PlaneStress"), which LadrunoConcrete3D serves
# natively). The membrane keeps no committed state of its own: it vouches, probes
# its one material and passes save/restore/clear to it (count 1). A 1000 x 1000 mm
# panel, edge x = 0 fixed, is pushed in x (compression past the peak) under
# DisplacementControl; restore must repeat the continuation bit for bit.
# The integrator is re-issued before every step (as the NE storey driver does):
# restore marks the domain changed, and DisplacementControl::domainChanged takes
# its reference load as R(lambda+1) - R(lambda) (WP-220), which at lambda != 0
# differs from the one taken at lambda = 0 in the last bits. A run that never
# re-issues the integrator keeps the lambda = 0 phat, so its first step after a
# restore (or any domainChange) differs by an ulp: integrator state, not
# material state (LoadControl, or a domainChange without restore, shows it).
MEMBRANE_SNAP_SCRIPT = r'''
import json, sys
import opensees as ops

n1, m = 10, 10
ops.wipe()
ops.model("basic", "-ndm", 3, "-ndf", 6)
L = 1000.0
ops.node(1, 0.0, 0.0, 0.0)
ops.node(2, L, 0.0, 0.0)
ops.node(3, L, L, 0.0)
ops.node(4, 0.0, L, 0.0)
ops.fix(1, 1, 1, 1, 1, 1, 1)
ops.fix(4, 1, 1, 1, 1, 1, 1)
ops.fix(2, 0, 0, 1, 1, 1, 1)
ops.fix(3, 0, 0, 1, 1, 1, 1)
ops.nDMaterial("LadrunoConcrete3D", 1, 31030.0, 0.2, 42.8, 2.03, 0.1, 20.0)
ops.element("LadrunoMembrane", 100, "-nodes", 1, 2, 3, 4, "-supportNodes", 1, 4,
            "-thick", 200.0, "-mat", 1)

ops.timeSeries("Linear", 1)
ops.pattern("Plain", 1, 1)
ops.load(2, -1000.0, 0.0, 0.0, 0.0, 0.0, 0.0)
ops.load(3, -1000.0, 0.0, 0.0, 0.0, 0.0, 0.0)
ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("UmfPack")
ops.test("NormDispIncr", 1e-9, 50, 0); ops.algorithm("Newton")
ops.integrator("DisplacementControl", 2, 1, -0.12)
ops.analysis("Static")

def step():
    ops.integrator("DisplacementControl", 2, 1, -0.12)   # re-issued: see the note above
    assert ops.analyze(1) == 0, "step failed at time %g" % ops.getTime()

def probe():
    ops.reactions()
    out = [ops.getTime(), ops.nodeReaction(1, 1) + ops.nodeReaction(4, 1)]
    for n in ops.getNodeTags():
        out += list(ops.nodeDisp(n))
    out += list(ops.eleResponse(100, "material", "1", "stress"))
    out += list(ops.eleResponse(100, "material", "1", "strain"))
    return [float(v).hex() for v in out]

res = {}
first = None
for i in range(n1):
    step()
    if first is None:
        first = (ops.getTime(), probe())
res["save"] = ops.ladrunoSnapshot("save")
A = []
for i in range(m):
    step()
    A.append(probe())
res["restore"] = ops.ladrunoSnapshot("restore")
B = []
for i in range(m):
    step()
    B.append(probe())
res["A"], res["B"] = A, B
# secant stiffness (load factor per unit shortening) at the first step and at the end of A
k0 = float.fromhex(first[1][0]) / 0.12
kA = float.fromhex(A[-1][0]) / (0.12 * (n1 + m))
res["k0"], res["kA"] = k0, kA
print("RESULT" + json.dumps(res))
'''


def test_snapshot_shells_membrane_restore_bitwise():
    proc = subprocess.run([sys.executable, "-c", MEMBRANE_SNAP_SCRIPT], capture_output=True,
                          text=True, timeout=300)
    assert proc.returncode == 0, proc.stdout[-2000:] + proc.stderr[-3000:]
    r = json.loads([l for l in proc.stdout.splitlines() if l.startswith("RESULT")][-1][len("RESULT"):])
    # the membrane keeps no state of its own: only its material takes part
    assert r["save"] == 1 and r["restore"] == 1, (r["save"], r["restore"])
    # nonlinear: the secant stiffness at the end of A is well below the initial one
    assert r["kA"] < 0.8 * r["k0"], (r["k0"], r["kA"])
    assert r["A"] == r["B"]


# ---------------------------------------------------------------------------
# WP-302b beams family: LadrunoIMKBeam2d (concentrated-plasticity column) with
# LadrunoUniaxialJ2 moment-rotation hinges at both ends and a Linear transform.
# A two-element cantilever under a constant axial load is pushed through a
# cyclic lateral displacement path that yields the base hinge back and forth.
# The element keeps its own hinge rotations, the IMPL-EX increment history and
# the cached basic force / tangent; the hinge materials keep theirs.
# A second case checks that a Corotational transform (committed state the copy
# lacks) refuses the save, naming the transform.
BEAMS_IMK_SCRIPT = r'''
import json, sys
import opensees as ops

transf = sys.argv[1]
ops.wipe()
ops.model("basic", "-ndm", 2, "-ndf", 3)
H = 3.0                                   # kN, m
ops.node(1, 0.0, 0.0); ops.node(2, 0.0, 0.5 * H); ops.node(3, 0.0, H)
ops.fix(1, 1, 1, 1)
ops.geomTransf(transf, 1)
# hinge: k = 1e6 kN m/rad, My = 100 kN m, Voce + one kinematic term
ops.uniaxialMaterial("LadrunoUniaxialJ2", 1, 1.0e6, "-iso", "voce", 100.0, 20.0, 50.0, 1.0e3,
                     "-kin", 1, 2.0e4, 50.0)
A, E, Iz = 0.01, 2.0e8, 1.0e-4
ops.element("LadrunoIMKBeam2d", 1, 1, 2, A, E, Iz, 1, "-hinge", "both", "-matZ", 1)
ops.element("LadrunoIMKBeam2d", 2, 2, 3, A, E, Iz, 1, "-hinge", "both", "-matZ", 1)

ops.timeSeries("Linear", 1)
ops.pattern("Plain", 1, 1)
ops.load(3, 0.0, -200.0, 0.0)
ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("BandGen")
ops.test("NormDispIncr", 1e-10, 50, 0); ops.algorithm("Newton")
ops.integrator("LoadControl", 0.25); ops.analysis("Static")
assert ops.analyze(4) == 0
ops.loadConst("-time", 0.0)
ops.wipeAnalysis()

path = [0.0]
cur = 0.0
for p in [0.03, -0.03, 0.06, -0.06, 0.1, -0.1]:
    n = 6
    path += [cur + (p - cur) * i / n for i in range(1, n + 1)]
    cur = p
# Driven by DisplacementControl on the top node, not an sp under LoadControl:
# with hinges, the sp + Transformation path does not converge at the first step.
dus = [path[i + 1] - path[i] for i in range(len(path) - 1)]
ops.timeSeries("Linear", 100)
ops.pattern("Plain", 100, 100)
ops.load(3, 1.0, 0.0, 0.0)
ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("BandGen")
ops.test("NormDispIncr", 1e-10, 50, 0); ops.algorithm("Newton")
ops.integrator("DisplacementControl", 3, 1, dus[0]); ops.analysis("Static")

def step(i):
    ops.integrator("DisplacementControl", 3, 1, dus[i])
    if ops.analyze(1) != 0:
        # the first step after the 0.1 peak needs sub-steps; deterministic, so
        # A and B take the same fallback
        ops.integrator("DisplacementControl", 3, 1, dus[i] / 8)
        assert ops.analyze(8) == 0, "step %d failed" % i

def probe():
    ops.reactions()
    out = [ops.nodeReaction(1, 1), ops.nodeReaction(1, 3)]
    for n in ops.getNodeTags():
        out += list(ops.nodeDisp(n))
    for e in (1, 2):
        out += list(ops.eleResponse(e, "basicForce"))
        out += list(ops.eleResponse(e, "basicStiffness"))
    return [v.hex() for v in out]

n1, m = 18, 18
res = {}
for i in range(n1):
    step(i)
res["t1"] = ops.getTime()
try:
    res["save"] = ops.ladrunoSnapshot("save")
except Exception as exc:     # the refusal (Corotational) raises
    res["save"] = None
    res["refused"] = str(exc)
if not isinstance(res["save"], int) or res["save"] <= 0:
    res["save"] = None
    print("RESULT" + json.dumps(res))
    sys.exit(0)
A = []
for i in range(n1, n1 + m):
    step(i)
    A.append(probe())
res["restore"] = ops.ladrunoSnapshot("restore")
res["tRestored"] = ops.getTime()
B = []
for i in range(n1, n1 + m):
    step(i)
    B.append(probe())
res["A"], res["B"] = A, B
# the base moment must pass the hinge yield moment (100 kN m): nonlinear
res["maxBaseM"] = max(abs(float.fromhex(r[1])) for r in A)
# ... and the basic tangent must change along the path (hinges yield and unload)
res["nTangents"] = len(set(tuple(r[-9:]) for r in A))
print("RESULT" + json.dumps(res))
'''


def _run_beams_imk(transf):
    proc = subprocess.run([sys.executable, "-c", BEAMS_IMK_SCRIPT, transf], capture_output=True,
                          text=True, timeout=300)
    assert proc.returncode == 0, proc.stdout[-2000:] + proc.stderr[-3000:]
    line = [l for l in proc.stdout.splitlines() if l.startswith("RESULT")][-1]
    return json.loads(line[len("RESULT"):]), proc.stderr


def test_snapshot_beams_imkbeam2d_restore_repeats_the_run_bitwise():
    r, err = _run_beams_imk("Linear")
    assert r["maxBaseM"] > 100.0, "the base hinge should yield (test not nonlinear enough)"
    assert r["nTangents"] > 2, "the basic tangent should change along the path"
    # per element: its own record + the two hinge materials (LadrunoUniaxialJ2)
    assert r["save"] == 2 * 3, r["save"]
    assert r["restore"] == r["save"]
    assert r["tRestored"] == r["t1"]
    assert r["A"] == r["B"]


def test_snapshot_beams_imkbeam2d_corotational_transform_is_refused():
    r, err = _run_beams_imk("Corotational")
    assert r["save"] is None, "a Corotational transform must refuse the save"
    assert "crdTransf" in err and "CorotCrdTransf2d" in err, err[-2000:]


# WP-302b beams family, distributed plasticity in 3D: one LadrunoDispBeamColumn3d /
# LadrunoForceBeamColumn3d cantilever (Linear transform, 4 Lobatto points) with a
# LadrunoNDFiber section: 4 x 4 LadrunoConcrete3D strips (they carry the shear) and
# four LadrunoUniaxialFiber bars wrapping LadrunoUniaxialJ2. Constant axial load,
# cyclic lateral tip displacement (DisplacementControl) that cracks the concrete and
# yields the bars. The section, every fibre, the bar wrappers and the element's own
# condensation / flexibility state are in the copy.
BEAMS_FIBER_SCRIPT = r'''
import json, sys
import opensees as ops

ele = sys.argv[1]
ops.wipe()
ops.model("basic", "-ndm", 3, "-ndf", 6)
L, B = 1500.0, 300.0     # N, mm
ops.node(1, 0.0, 0.0, 0.0); ops.node(2, L, 0.0, 0.0)
ops.fix(1, 1, 1, 1, 1, 1, 1)
ops.geomTransf("Linear", 1, 0.0, 0.0, 1.0)
ops.nDMaterial("LadrunoConcrete3D", 1, 31030.0, 0.2, 42.8, 2.03, 0.1, 20.0)
ops.uniaxialMaterial("LadrunoUniaxialJ2", 2, 200000.0, "-iso", "voce", 420.0, 50.0, 10.0, 500.0,
                     "-kin", 1, 3000.0, 20.0)
ops.nDMaterial("LadrunoUniaxialFiber", 3, 2)
ops.section("LadrunoNDFiber", 1, "-shearProfile", "uniform")
n = 4
d = B / n
for i in range(n):
    for j in range(n):
        ops.fiber(-B / 2 + d * (i + 0.5), -B / 2 + d * (j + 0.5), d * d, 1)
for y in (-110.0, 110.0):
    for z in (-110.0, 110.0):
        ops.fiber(y, z, 500.0, 3)
ops.beamIntegration("Lobatto", 1, 1, 4)
ops.element(ele, 1, 1, 2, 1, 1)

ops.timeSeries("Linear", 1)
ops.pattern("Plain", 1, 1)
ops.load(2, -0.1 * 42.8 * B * B, 0.0, 0.0, 0.0, 0.0, 0.0)
ops.constraints("Plain"); ops.numberer("RCM"); ops.system("UmfPack")
ops.test("NormDispIncr", 1e-8, 50, 0); ops.algorithm("Newton")
ops.integrator("LoadControl", 0.25); ops.analysis("Static")
assert ops.analyze(4) == 0
ops.loadConst("-time", 0.0)
ops.wipeAnalysis()

path = [0.0]
cur = 0.0
for p in [3.0, -3.0, 8.0, -8.0, 15.0, -15.0]:
    k = 6
    path += [cur + (p - cur) * i / k for i in range(1, k + 1)]
    cur = p
dus = [path[i + 1] - path[i] for i in range(len(path) - 1)]
ops.timeSeries("Linear", 100)
ops.pattern("Plain", 100, 100)
ops.load(2, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0)
ops.constraints("Plain"); ops.numberer("RCM"); ops.system("UmfPack")
ops.test("NormDispIncr", 1e-8, 50, 0); ops.algorithm("Newton")
ops.integrator("DisplacementControl", 2, 2, dus[0]); ops.analysis("Static")

def step(i):
    ops.integrator("DisplacementControl", 2, 2, dus[i])
    if ops.analyze(1) != 0:
        # deterministic fallback: A and B take it alike
        ops.integrator("DisplacementControl", 2, 2, dus[i] / 8)
        assert ops.analyze(8) == 0, "step %d failed" % i

def probe():
    ops.reactions()
    out = [ops.nodeReaction(1, 2), ops.nodeReaction(1, 6)]
    out += list(ops.nodeDisp(2))
    out += list(ops.eleResponse(1, "basicForce"))
    out += list(ops.eleResponse(1, "section", 1, "force"))
    return [v.hex() for v in out]

n1, m = 18, 18
res = {}
for i in range(n1):
    step(i)
    if i == 5:          # the first +3 mm peak
        ops.reactions()
        res["k3"] = abs(ops.nodeReaction(1, 2)) / 3.0
res["t1"] = ops.getTime()
res["save"] = ops.ladrunoSnapshot("save")
A = []
for i in range(n1, n1 + m):
    step(i)
    A.append(probe())
res["restore"] = ops.ladrunoSnapshot("restore")
res["tRestored"] = ops.getTime()
B_ = []
for i in range(n1, n1 + m):
    step(i)
    B_.append(probe())
res["A"], res["B"] = A, B_
# secant stiffness at the +15 mm peak (step 29, A[11])
res["k15"] = abs(float.fromhex(A[29 - n1][0])) / 15.0
print("RESULT" + json.dumps(res))
'''


@pytest.mark.parametrize("ele", ["LadrunoDispBeamColumn", "LadrunoForceBeamColumn"])
def test_snapshot_beams_fiber3d_restore_repeats_the_run_bitwise(ele):
    proc = subprocess.run([sys.executable, "-c", BEAMS_FIBER_SCRIPT, ele], capture_output=True,
                          text=True, timeout=300)
    assert proc.returncode == 0, proc.stdout[-2000:] + proc.stderr[-3000:]
    r = json.loads([l for l in proc.stdout.splitlines() if l.startswith("RESULT")][-1][len("RESULT"):])
    # cracking and yielding: the secant stiffness at 15 mm well below that at 3 mm
    assert r["k15"] < 0.7 * r["k3"], (r["k15"], r["k3"])
    # the element + 4 sections x (section + 16 concrete fibres + 4 x (bar wrapper + J2))
    assert r["save"] == 1 + 4 * (1 + 16 + 4 * 2), r["save"]
    assert r["restore"] == r["save"]
    assert r["tRestored"] == r["t1"]
    assert r["A"] == r["B"]


# ---------------------------------------------------------------------------
# WP-302b, embedded family: a LadrunoEmbeddedRebar pull-out. One 100 mm
# LadrunoBrick (-formulation ssp, LadrunoConcrete3D) fixed on its x = 100 face; a
# 12 mm bar on its axis (y = z = 50) with three embedded nodes at x = 0, 50, 100,
# each tied to the brick by a LadrunoEmbeddedRebar (-host -xi, LadrunoBondSlip
# bond, -enforce al so the element's own AL multiplier is in the copy too), and a
# free end 50 mm outside the block. CorotTruss bars in LadrunoUniaxialJ2 (
# yield 300 MPa: they stay elastic; with a yielding bar the reversal under a
# capped bond is near-singular). The free end follows a cyclic pull-out path:
# the bond rides the plateau, softens and unloads/reloads on its friction slider.
# Save after n1 steps (mid-reversal), run m (A), restore, run m again (B): B == A
# bit for bit (displacements, bar forces, bond slip and stress, AL multiplier).
# ---------------------------------------------------------------------------
EMBEDDED_SNAP_SCRIPT = r'''
import json, sys
import opensees as ops

n1, m = 12, 13          # the path below has 28 steps; save mid-reversal

ops.wipe()
ops.model("basic", "-ndm", 3, "-ndf", 3)
L = 100.0
corners = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0),
           (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
for i, (a, b, c) in enumerate(corners):
    ops.node(1 + i, a * L, b * L, c * L)
for i, (a, b, c) in enumerate(corners):
    if a == 1:
        ops.fix(1 + i, 1, 1, 1)
ops.nDMaterial("LadrunoConcrete3D", 1, 31030.0, 0.2, 42.8, 2.03, 0.1, 20.0, "-autoRegularization")
ops.element("LadrunoBrick", 1, 1, 2, 3, 4, 5, 6, 7, 8, 1, "-formulation", "ssp")

# bar nodes: 100 free end (x = -50), 101..103 embedded at x = 0, 50, 100
ops.node(100, -50.0, 50.0, 50.0)
ops.fix(100, 0, 1, 1)
for k, x in enumerate([0.0, 50.0, 100.0]):
    ops.node(101 + k, x, 50.0, 50.0)
ops.uniaxialMaterial("LadrunoUniaxialJ2", 2, 200000.0, "-iso", "voce", 300.0, 15.0, 15.0, 500.0,
                     "-kin", 1, 3000.0, 20.0)
Abar = 113.0
ops.element("CorotTruss", 10, 100, 101, Abar, 2)
ops.element("CorotTruss", 11, 101, 102, Abar, 2)
ops.element("CorotTruss", 12, 102, 103, Abar, 2)
# MC2010-like bond law (N, mm): tau_max s1 s2 s3 tau_f alpha
ops.uniaxialMaterial("LadrunoBondSlip", 3, 5.0, 0.6, 1.0, 3.0, 2.0, 0.4)
perim = 3.141592653589793 * 12.0
for k, (xi, ltrib) in enumerate([(-1.0, 25.0), (0.0, 50.0), (1.0, 25.0)]):
    ops.element("LadrunoEmbeddedRebar", 21 + k, 101 + k, "-host", 1, "-xi", xi, 0.0, 0.0,
                "-dir", 1.0, 0.0, 0.0, "-bond", 3, "-bondScale", perim * ltrib,
                "-kt", 1.0e5, "-enforce", "al")

path = [0.0]
cur = 0.0
for p in [-0.8, -0.3, -1.3, -0.7]:
    n = 7
    path += [cur + (p - cur) * i / n for i in range(1, n + 1)]
    cur = p
ops.timeSeries("Path", 1, "-dt", 1.0, "-values", *path)
ops.pattern("Plain", 1, 1)
ops.sp(100, 1, 1.0)
ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("UmfPack")
ops.test("NormDispIncr", 1e-8, 50, 0); ops.algorithm("Newton")
ops.integrator("LoadControl", 1.0); ops.analysis("Static")

def step():
    if ops.analyze(1) != 0:
        ops.algorithm("ModifiedNewton", "-initial")
        ok = ops.analyze(1)
        ops.algorithm("Newton")
        assert ok == 0, "step failed at time %g" % ops.getTime()

def probe():
    out = []
    for n in ops.getNodeTags():
        out += list(ops.nodeDisp(n))
    for e in (10, 11, 12):
        out.append(ops.eleResponse(e, "axialForce")[0])
    for e in (21, 22, 23):
        out.append(ops.eleResponse(e, "slip")[0])
        out.append(ops.eleResponse(e, "bondStress")[0])
        out += list(ops.eleResponse(e, "lambda"))
    return [v.hex() for v in out]

res = {}
for i in range(n1):
    step()
res["t1"] = ops.getTime()
res["save"] = ops.ladrunoSnapshot("save")
A = []
for i in range(m):
    step()
    A.append(probe())
res["restore"] = ops.ladrunoSnapshot("restore")
res["tRestored"] = ops.getTime()
B = []
for i in range(m):
    step()
    B.append(probe())
res["A"], res["B"] = A, B
# nonlinear: the loaded-end bond rides the plateau, softens past s2 = 1.0, unloads
# on the slider; record the slip and bond stress at the loaded end (element 21)
res["slip21"] = [float.fromhex(r[-15]) for r in A]
res["tau21"] = [float.fromhex(r[-14]) for r in A]
res["clear"] = ops.ladrunoSnapshot("clear")
print("RESULT" + json.dumps(res))
'''


def _run_embedded_snap():
    proc = subprocess.run([sys.executable, "-c", EMBEDDED_SNAP_SCRIPT], capture_output=True,
                          text=True, timeout=300)
    assert proc.returncode == 0, proc.stdout[-2000:] + proc.stderr[-3000:]
    line = [l for l in proc.stdout.splitlines() if l.startswith("RESULT")][-1]
    return json.loads(line[len("RESULT"):])


# brick ssp: 8 material slots + 8 hourglass shadows + its own record = 17;
# three bars: 3; three rebar couplings under -enforce al: element + bond law = 6
EMBEDDED_SNAP_COUNT = 17 + 3 + 6


def test_snapshot_embedded_rebar_bondslip_bitwise():
    r = _run_embedded_snap()
    k = max(range(len(r["slip21"])), key=lambda i: abs(r["slip21"][i]))
    assert abs(r["slip21"][k]) > 1.0, "the bond should pass the plateau (s2 = 1.0)"
    assert 2.0 < abs(r["tau21"][k]) < 4.99, "the bond should soften past the plateau"
    assert max(r["tau21"]) > 0.0 > min(r["tau21"]), "the bond stress should reverse"
    for key in ("save", "restore", "clear"):
        assert r[key] == EMBEDDED_SNAP_COUNT, (key, r[key])
    assert r["tRestored"] == r["t1"]
    assert r["A"] == r["B"], "restore must repeat the embedded-rebar run bit for bit"


# ---------------------------------------------------------------------------
# WP-302b, family ndA: LadrunoJ2 (small strain, in LadrunoBrick std) and the
# LogStrain wrapper around LadrunoJ2 (LadrunoBrick -geom finite). Two stacked
# unit bricks, base fixed, the top face sliding in x through a cyclic path
# (shear strain up to 2 %), so the J2 points yield in both directions (kinematic
# back-stresses, isotropic hardening). Saved after n1 steps, m steps run (A),
# restored, the same m steps run again (B): B must equal A bit for bit. A
# LogStrain wrapper around a material that has not opted in (ElasticIsotropic)
# must make the save refuse, naming the inner.
NDA_SCRIPT = r'''
import json, sys
import opensees as ops

mode = sys.argv[1]
ops.wipe()
ops.model("basic", "-ndm", 3, "-ndf", 3)
tag = 0
for k in range(3):
    for j in range(2):
        for i in range(2):
            tag += 1
            ops.node(tag, float(i), float(j), float(k))
def nid(i, j, k): return 1 + i + 2 * j + 4 * k
for i in range(2):
    for j in range(2):
        ops.fix(nid(i, j, 0), 1, 1, 1)
K, G = 166666.7, 76923.1
if mode == "elastic":
    ops.nDMaterial("ElasticIsotropic", 1, 200000.0, 0.3)
else:
    ops.nDMaterial("LadrunoJ2", 1, K, G, "-iso", "voce", 250.0, 100.0, 10.0, 1000.0,
                   "-kin", 2, 20000.0, 200.0, 5000.0, 50.0)
extra = []
mat = 1
if mode in ("logstrain", "elastic"):
    ops.nDMaterial("LogStrain", 2, 1)
    mat = 2
    extra = ["-geom", "finite"]
for k in range(2):
    ops.element("LadrunoBrick", 1 + k,
                nid(0, 0, k), nid(1, 0, k), nid(1, 1, k), nid(0, 1, k),
                nid(0, 0, k + 1), nid(1, 0, k + 1), nid(1, 1, k + 1), nid(0, 1, k + 1),
                mat, *extra)
top = [nid(i, j, 2) for i in range(2) for j in range(2)]
for n in top:               # the top face slides in x only (a clamped shear block)
    ops.fix(n, 0, 1, 1)

amp = 0.02                 # top slip: shear strain up to 2 %
path = [0.0]
cur = 0.0
for p in [amp, -amp, 1.5 * amp, -1.5 * amp, 2 * amp]:
    n = 6
    path += [cur + (p - cur) * i / n for i in range(1, n + 1)]
    cur = p
ops.timeSeries("Path", 100, "-dt", 1.0, "-values", *path)
ops.pattern("Plain", 100, 100)
for n in top:
    ops.sp(n, 1, 1.0)
ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("UmfPack")
ops.test("NormDispIncr", 1e-9, 50, 0); ops.algorithm("KrylovNewton")
ops.integrator("LoadControl", 1.0); ops.analysis("Static")

def step():
    if ops.analyze(1) != 0:
        ops.algorithm("ModifiedNewton", "-initial")
        ok = ops.analyze(1)
        ops.algorithm("KrylovNewton")
        assert ok == 0, "step failed at time %g" % ops.getTime()

def probe():
    ops.reactions()
    out = [sum(ops.nodeReaction(nid(i, j, 0), 1) for i in range(2) for j in range(2))]
    for n in ops.getNodeTags():
        out += list(ops.nodeDisp(n))
    for e in (1, 2):
        out += list(ops.eleResponse(e, "stresses"))
    return [v.hex() for v in out]

res = {}
if mode == "elastic":
    for i in range(3):
        step()
    try:
        res["save"] = ops.ladrunoSnapshot("save")
    except Exception as exc:   # a refused save is an error
        res["save"] = "refused"
    print("RESULT" + json.dumps(res))
    sys.exit(0)

n1, m = 12, 14          # the path has 30 steps
for i in range(n1):
    step()
res["save"] = ops.ladrunoSnapshot("save")
A = []
for i in range(m):
    step()
    A.append(probe())
res["restore"] = ops.ladrunoSnapshot("restore")
B = []
for i in range(m):
    step()
    B.append(probe())
res["A"], res["B"] = A, B
# A must be nonlinear: the J2 points yield
res["ebarP"] = max(ops.eleResponse(e, "material", g, "equivalentPlasticStrain")[0]
                   for e in (1, 2) for g in range(1, 9))
res["clear"] = ops.ladrunoSnapshot("clear")
print("RESULT" + json.dumps(res))
'''


def _run_nda(mode):
    proc = subprocess.run([sys.executable, "-c", NDA_SCRIPT, mode], capture_output=True,
                          text=True, timeout=300)
    assert proc.returncode == 0, proc.stdout[-2000:] + proc.stderr[-3000:]
    line = [l for l in proc.stdout.splitlines() if l.startswith("RESULT")][-1]
    return json.loads(line[len("RESULT"):]), proc.stderr


@pytest.mark.parametrize("mode,count", [
    ("j2", 2 * (8 + 1)),              # per brick: 8 LadrunoJ2 points + the element's own record
    ("logstrain", 2 * (8 * 2 + 1)),   # per point: the LogStrain wrapper and its LadrunoJ2 inner
])
def test_snapshot_nda_ladrunoj2_restore_bitwise(mode, count):
    r, err = _run_nda(mode)
    assert r["ebarP"] > 1.0e-3, "the J2 points should yield (test not nonlinear enough)"
    assert r["save"] == count, (r["save"], err[-2000:])
    assert r["restore"] == count and r["clear"] == count
    assert r["A"] == r["B"], "restore must repeat the run bit for bit"


def test_snapshot_nda_logstrain_refuses_an_inner_that_has_not_opted_in():
    r, err = _run_nda("elastic")
    # a refused save raises in the interpreter (or returns no count)
    assert not (isinstance(r["save"], int) and r["save"] > 0), r
    assert "LogStrainNDMaterial" in err and "ElasticIsotropic" in err, err[-3000:]
    assert "has not opted in" in err, err[-3000:]


# ---------------------------------------------------------------------------
# WP-302b, nD family B: LadrunoRCConcrete (implicit and -implex), LadrunoHS and
# LadrunoSANISAND, each at the material points of LadrunoBrick (-formulation
# std: 8 points + the element's own record per brick, no hourglass shadows).
#
#   rc / rc_implex / hs: the WP-274 2x2x2 LadrunoBrick patch. Every boundary
#     node follows an affine displacement path by sp, the distorted centre node
#     is FREE, so every step solves on the material tangent. RC cracks
#     (tension) and softens; HS (-sig03 start, OCR 2) yields in shear and cap.
#   sanisand: the WP-274 cube (one LadrunoBrick), confined at stage 0
#     (updateMaterialStage 0, the process-wide stage flag), flipped to stage 1,
#     then compressed axially by sp: the plastic SANISAND path, default
#     (dual) tangent.
#
# Save after n1 steps, run m (A), restore, run the same m (B): B == A bit for
# bit (displacements, and the stress at material point 1 of every brick).
NDB_SNAP_SCRIPT = r'''
import json, sys
import numpy as np
import opensees as ops

mode = sys.argv[1]
res = {}

def hexs(xs):
    return [float(x).hex() for x in xs]

if mode in ("rc", "rc_implex", "hs"):
    if mode == "hs":
        mat = ("LadrunoHS", 1, 37000.0, 29600.0, 90000.0, 0.5, 5.0, 38.0, 10.0,
               "-K0nc", 0.38, "-OCR", 2.0, "-sig03", 120.0, 60.0, 60.0, "-ocrPath", "radial")
        G = np.array([[-0.0045, 0.0025, -0.0010], [0.0010, -0.0010, 0.0015], [-0.0005, 0.0010, -0.0015]])
        N, tol, n1 = 12, 1.0e-8, 5
    else:
        E = 30000.0
        mat = ("LadrunoRCConcrete", 1, E, 0.2,
               "-Ce", 0.0, 0.0007, 0.0020, 0.0100, "-Cs", 0.0, 24.0, 30.0, 5.0,
               "-Cd", 0.0, 0.0, 0.25, 1.0 - 5.0 / 45.0,
               "-Te", 0.0, 0.0001, 0.0010, "-Ts", 0.0, 3.0, 0.5, "-Td", 0.0, 0.0, 1.0 - 0.5 / 5.0,
               "-Kc", 2.0 / 3.0) + (("-implex",) if mode == "rc_implex" else ())
        G = np.array([[-1.0e-4, 0.0, 1.0e-4], [0.0, -1.0e-4, 0.0], [1.0e-4, 0.0, 6.0e-4]])
        N, tol, n1 = 16, 1.0e-7, 6
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    nid, t = {}, 1
    for k in range(3):
        for j in range(3):
            for i in range(3):
                x, y, z = 0.5 * i, 0.5 * j, 0.5 * k
                if (i, j, k) == (1, 1, 1):
                    x, y, z = 0.53, 0.47, 0.51
                ops.node(t, x, y, z)
                nid[(i, j, k)] = t
                t += 1
    ops.nDMaterial(*mat)
    e = 1
    for k in range(2):
        for j in range(2):
            for i in range(2):
                c = [nid[(i, j, k)], nid[(i + 1, j, k)], nid[(i + 1, j + 1, k)], nid[(i, j + 1, k)],
                     nid[(i, j, k + 1)], nid[(i + 1, j, k + 1)], nid[(i + 1, j + 1, k + 1)],
                     nid[(i, j + 1, k + 1)]]
                ops.element("LadrunoBrick", e, *c, 1)
                e += 1
    nele = 8
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for (i, j, k), n in nid.items():
        if (i, j, k) == (1, 1, 1):
            continue
        u = G @ np.array([0.5 * i, 0.5 * j, 0.5 * k])
        for d in range(3):
            ops.sp(n, d + 1, float(u[d]))
    ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("UmfPack")
    ops.test("NormUnbalance", tol, 200, 0); ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0 / N); ops.analysis("Static")
    m = N - n1
else:   # sanisand
    cube = {1: (0, 0, 0), 2: (1, 0, 0), 3: (1, 1, 0), 4: (0, 1, 0),
            5: (0, 0, 1), 6: (1, 0, 1), 7: (1, 1, 1), 8: (0, 1, 1)}
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for n, (x, y, z) in cube.items():
        ops.node(n, float(x), float(y), float(z))
        ops.fix(n, 1 if x == 0 else 0, 1 if y == 0 else 0, 1 if z == 0 else 0)
    ops.nDMaterial("LadrunoSANISAND", 1, 264.32, 0.3129, 0.6944, 1.33090, 0.71, 0.027, 0.83, 0.45,
                   101.0, 0.005, 1.3, 0.968, 3.5, 0.05, 5.75, 12.5, 1100.0, 1.7, 1, 2, 1, 1e-7, 1e-7)
    ops.element("LadrunoBrick", 1, 1, 2, 3, 4, 5, 6, 7, 8, 1)
    nele = 1
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for n, (x, y, z) in cube.items():
        ops.load(n, -25.0 if x == 1 else 0.0, -25.0 if y == 1 else 0.0, -25.0 if z == 1 else 0.0)
    ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("UmfPack")
    ops.test("NormUnbalance", 1.0e-2, 100, 0); ops.algorithm("Newton")
    ops.analysis("Static")
    ops.integrator("LoadControl", 0.1)
    ops.updateMaterialStage("-material", 1, "-stage", 0)
    for _ in range(10):
        assert ops.analyze(1) == 0, "confinement failed"
    ops.loadConst("-time", 0.0)
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    assert ops.analyze(1) == 0
    ops.loadConst("-time", 0.0)
    uz0 = ops.nodeDisp(5, 3)
    ops.timeSeries("Path", 2, "-time", 0.0, 1.0e3, "-values", uz0, uz0 - 1.0e3)
    ops.pattern("Plain", 2, 2)
    for n in (5, 6, 7, 8):
        ops.sp(n, 3, 1.0)
    ops.integrator("LoadControl", 1.0e-4)
    n1, m = 8, 12

def step():
    assert ops.analyze(1) == 0, "step failed at time %g" % ops.getTime()

def probe():
    out = []
    for n in ops.getNodeTags():
        out += list(ops.nodeDisp(n))
    for e in range(1, nele + 1):
        out += list(ops.eleResponse(e, "material", 1, "stress"))
    return hexs(out)

S0 = []
for i in range(n1):
    step()
    if i < 2:
        S0.append(probe())   # the first two steps of the path: the reference increment
res["save"] = ops.ladrunoSnapshot("save")
A = []
for i in range(m):
    step()
    A.append(probe())
res["restore"] = ops.ladrunoSnapshot("restore")
B = []
for i in range(m):
    step()
    B.append(probe())
res["A"], res["B"], res["nele"] = A, B, nele
# nonlinearity: along a path linear in the boundary displacement, a linear
# material gives equal stress increments; compare the path's first increment
# (before the save) with the last of A. (WP-302b round 2: the RC patch cracks at
# step 3 and A runs on the linear softening branch, whose increments are equal to
# each other, so A's first increment is no reference.)
s0 = [np.array([float.fromhex(v) for v in r[-6 * nele:]]) for r in S0]
s = [np.array([float.fromhex(v) for v in r[-6 * nele:]]) for r in A]
d0, d1 = np.linalg.norm(s0[1] - s0[0]), np.linalg.norm(s[-1] - s[-2])
res["incrRatio"] = d1 / d0 if d0 > 0.0 else 0.0
if mode in ("rc", "rc_implex"):
    res["damage"] = max(max(ops.eleResponse(e, "material", 1, "damage")) for e in range(1, nele + 1))
print("RESULT" + json.dumps(res))
'''


def _ndb_run(mode):
    proc = subprocess.run([sys.executable, "-c", NDB_SNAP_SCRIPT, mode], capture_output=True,
                          text=True, timeout=600)
    assert proc.returncode == 0, proc.stdout[-2000:] + proc.stderr[-3000:]
    line = [l for l in proc.stdout.splitlines() if l.startswith("RESULT")][-1]
    return json.loads(line[len("RESULT"):]), proc.stderr


@pytest.mark.parametrize("mode", ["rc", "rc_implex", "hs", "sanisand"])
def test_snapshot_ndb_restore_repeats_the_run_bitwise(mode):
    r, err = _ndb_run(mode)
    # LadrunoBrick std: 8 material points + the element's own record per brick
    assert r["save"] == 9 * r["nele"], r["save"]
    assert r["restore"] == r["save"]
    assert r["A"] == r["B"], "restore must repeat the run bit for bit"
    # nonlinear: the stress increment of the last step differs from the first's by > 5 %
    assert abs(r["incrRatio"] - 1.0) > 0.05, ("response looks linear", r["incrRatio"])
    if mode in ("rc", "rc_implex"):
        assert r["damage"] > 0.01, ("the concrete should crack", r["damage"])
    assert "has not opted in" not in err and "no objects were able" not in err


# ---------------------------------------------------------------------------
# WP-302b, uniaxial family: LadrunoRebarBuckling (wrapping LadrunoUniaxialJ2),
# LadrunoCohesiveHinge (-implex) and LadrunoMCFTSteel, each on its own CorotTruss
# between the same two nodes (a plain LadrunoUniaxialJ2 bar beside them is the
# unbuckled reference). Cyclic DisplacementControl path, compression deep enough
# to buckle the wrapped bar and re-straighten it in tension. Save after n1 steps,
# run m (A), restore, run the same m (B): B == A bit for bit.
UNIAXIAL_SNAP_SCRIPT = r'''
import json
import opensees as ops

ops.wipe()
ops.model("basic", "-ndm", 2, "-ndf", 2)
L = 1000.0
ops.node(1, 0.0, 0.0)
ops.node(2, L, 0.0)
ops.fix(1, 1, 1)
ops.fix(2, 0, 1)
# low yield stress (as in the brick test) so that the bars yield and buckle early
ops.uniaxialMaterial("LadrunoUniaxialJ2", 2, 200000.0, "-iso", "voce", 25.0, 15.0, 15.0, 500.0,
                     "-kin", 1, 3000.0, 20.0)
ops.uniaxialMaterial("LadrunoRebarBuckling", 3, 2, "-lsr", 10.0, "-fy", 25.0, "-E", 200000.0)
ops.uniaxialMaterial("LadrunoCohesiveHinge", 4, 50.0, 1.0, "-implex")   # Mc, Gf: softens over ~0.02
ops.uniaxialMaterial("LadrunoMCFTSteel", 5, 400.0, 600.0)
ops.element("CorotTruss", 1, 1, 2, 100.0, 3)   # buckling bar
ops.element("CorotTruss", 2, 1, 2, 100.0, 2)   # the same bar, unbuckled reference
ops.element("CorotTruss", 3, 1, 2, 0.01, 4)    # cohesive hinge
ops.element("CorotTruss", 4, 1, 2, 1.0, 5)     # MCFT steel

ops.timeSeries("Linear", 1)
ops.pattern("Plain", 1, 1)
ops.load(2, 1.0, 0.0)
ops.constraints("Plain"); ops.numberer("Plain"); ops.system("BandGen")
ops.test("NormDispIncr", 1e-9, 50, 0); ops.algorithm("Newton")

# end strains of the cycles (x L): tension, deep compression, tension, ...
targets = [0.004, -0.02, 0.01, -0.03, 0.015, -0.025]
du = []
cur = 0.0
for t in targets:
    n = 6
    du += [(t - cur) * L / n] * n
    cur = t

def step(i):
    ops.integrator("DisplacementControl", 2, 1, du[i])
    ops.analysis("Static")
    assert ops.analyze(1) == 0, "step %d failed" % i

def probe():
    out = [ops.getLoadFactor(1)] + list(ops.nodeDisp(2))
    for e in (1, 2, 3, 4):
        out.append(ops.eleResponse(e, "axialForce")[0])
    return [v.hex() for v in out]

n1 = 10          # inside the first compression excursion (buckled)
m = len(du) - n1
res = {}
for i in range(n1):
    step(i)
res["save"] = ops.ladrunoSnapshot("save")
A = []
for i in range(n1, n1 + m):
    step(i)
    A.append(probe())
res["restore"] = ops.ladrunoSnapshot("restore")
B = []
for i in range(n1, n1 + m):
    step(i)
    B.append(probe())
res["A"], res["B"] = A, B
# nonlinear: the buckled bar carries less compression than the bare bar at the
# deepest compression, the hinge has softened, the MCFT steel has yielded
f = [[float.fromhex(v) for v in r] for r in A]
k = min(range(len(f)), key=lambda j: f[j][1])     # most compressive step of A
res["buckled"], res["bare"] = f[k][3], f[k][4]
res["hinge"] = abs(f[k][5])                        # Mc A = 0.5 at the peak
res["mcftMax"] = max(abs(r[6]) for r in f)
print("RESULT" + json.dumps(res))
'''


def test_snapshot_uniaxial_rebar_buckling_hinge_mcft_bitwise():
    proc = subprocess.run([sys.executable, "-c", UNIAXIAL_SNAP_SCRIPT], capture_output=True,
                          text=True, timeout=300)
    assert proc.returncode == 0, proc.stdout[-2000:] + proc.stderr[-3000:]
    r = json.loads([l for l in proc.stdout.splitlines() if l.startswith("RESULT")][-1][len("RESULT"):])
    # wrapper + its J2 bar, the reference J2, the hinge, the MCFT steel
    assert r["save"] == 5 and r["restore"] == 5, r
    assert r["A"] == r["B"]
    assert r["bare"] < 0.0 and r["buckled"] > r["bare"] * 0.99, "the wrapped bar should buckle"
    assert 0.0 < r["hinge"] < 0.4, "the hinge should have softened past its peak 0.5"
    assert r["mcftMax"] > 400.0, "the MCFT steel should yield"


def test_snapshot_uniaxial_rebar_buckling_refuses_a_vanilla_bar():
    # the wrapper vouches for itself and probes the bar it wraps: a Steel02 bar
    # has not opted in, so the save is refused, naming Steel02
    body = r'''
import json
import opensees as ops
ops.wipe()
ops.model("basic", "-ndm", 2, "-ndf", 2)
ops.node(1, 0.0, 0.0); ops.node(2, 1000.0, 0.0)
ops.fix(1, 1, 1); ops.fix(2, 0, 1)
ops.uniaxialMaterial("Steel02", 3, 400.0, 200000.0, 0.01, 18.0, 0.925, 0.15)
ops.uniaxialMaterial("LadrunoRebarBuckling", 4, 3, "-lsr", 8.0, "-fy", 400.0)
ops.element("CorotTruss", 9, 1, 2, 100.0, 4)
try:
    r = ["ok", ops.ladrunoSnapshot("save")]
except Exception as e:
    r = ["error", str(e)]
print("RESULT" + json.dumps(r))
'''
    proc = subprocess.run([sys.executable, "-c", body], capture_output=True, text=True, timeout=120)
    assert proc.returncode == 0, proc.stdout[-2000:] + proc.stderr[-3000:]
    r = json.loads([l for l in proc.stdout.splitlines() if l.startswith("RESULT")][-1][len("RESULT"):])
    err = proc.stderr
    assert r[0] == "error", r
    assert "element 9 (CorotTruss)" in err, err
    assert "uniaxialMaterial 3 (Steel02) has not opted in" in err, err
    # the chain names the wrapper: "... uniaxialMaterial 4 (LadrunoRebarBuckling) > wrapped bar: ..."
    assert "uniaxialMaterial 4 (LadrunoRebarBuckling) >" in err, err
