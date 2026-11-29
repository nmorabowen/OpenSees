"""WP-270 (D-MORTAR) -- the consistent mortar tangent on the binary: `contact ... -mortar -geomtan`.

The kernel oracle (tests/test_ladruno_mortar_dual_cpp.py) proves pairNormalTangent == FD of the
pair's normal residual in g++. This battery proves the CLASS PLUMBING the kernel tests cannot:
the parser, LadrunoContactDomain (setMortarGeomTangent, the v6 definitions record), the handler
arming the adapter, and LadrunoContactFE::addMortarTang assembling it with the residual's own
pressures and branch slopes.

Rig: one inclined, partially overlapping slave quad on a master quad, every node on soft (x, y, z)
springs to the ground, the slave pushed down; FullGeneral (non-symmetric). Gates:
  (fd)    with -geomtan, printA == a central FD of printB at a converged ALM state (lambda != 0
          after the commit-time Uzawa) and at a pure-penalty state, to FD_TOL; the shipped default
          tangent misses the same FD by >= GRAM_MISS (it IS the penalty Gram);
  (res)   the option changes the TANGENT only: printB is bit-identical with and without it at the
          same state, and both variants converge to the same equilibrium (identical curves);
  (db)    save -> wipe -> restore keeps -geomtan (the v6 mortar record): the restored analysis equals
          a fresh -geomtan twin bit for bit, printA included, and is far from the default Gram;
  (db v5) a committed v5 stream written by the pre-WP binary restores as a default contact;
  (ref)   -tie -geomtan is refused by name; a 2D mortar pair with -geomtan is a named handle-time
          FATAL. Both carry "WP-270" (a pre-WP binary refuses `-mortar -geomtan` with the OLD
          "separately deferred" message, so matching the name is what discriminates).
Probe traps (LEDGER quirk WP-158): setNodeDisp needs -commit; printA -ret is column-major; the
springs' printB force is stale under setNodeDisp, so their exact KG*I is added to the FD.
"""
import os
import shutil
import tempfile

import numpy as np
import pytest

from _testbed import ops

pytestmark = [pytest.mark.zone_a]

EPS = 1.0e4      # mortar epsN
KG = 50.0        # node-to-ground springs (each direction)
FZ = 40.0        # total push on the slave
H = 1.0e-6       # FD step
FD_TOL = 1e-6    # printA (-geomtan) vs FD of printB
GRAM_MISS = 1e-3  # the default tangent's distance from the same FD

MASTER = [(0.0, 0.0, 0.0), (1.1, -0.05, 0.0), (0.95, 1.02, 0.0), (-0.07, 0.9, 0.0)]
SLAVE = [(0.22, 0.15, -0.004 + 0.03 * 0.22), (1.18, 0.08, -0.004 + 0.03 * 1.18),
         (1.05, 0.93, -0.004 + 0.03 * 1.05), (0.31, 0.88, -0.004 + 0.03 * 0.31)]
NODES = [1, 2, 3, 4, 5, 6, 7, 8]


def _pair(flags=(), augment=None, save_to=None):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for t, xyz in enumerate(MASTER + SLAVE, start=1):
        ops.node(t, *xyz)
        ops.node(100 + t, *xyz)
        ops.fix(100 + t, 1, 1, 1)
    ops.uniaxialMaterial("Elastic", 1, KG)
    for t in NODES:
        ops.element("zeroLength", 200 + t, 100 + t, t, "-mat", 1, 1, 1, "-dir", 1, 2, 3)
    ops.contactSurface(1, "-master", 4, 1, 2, 3, 4)
    ops.contactSurface(2, "-slave-segments", 4, 5, 6, 7, 8)
    opts = ["-mortar", "-epsN", EPS, "-outward", 0.0, 0.0, 1.0]
    if augment is not None:
        opts += ["-augment", augment]
    ops.contact(1, 1, 2, *opts, *flags)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for t in (5, 6, 7, 8):
        ops.load(t, 0.0, 0.0, -FZ / 4.0)
    if save_to is not None:
        ops.database("File", save_to)
        ops.save(1)
        ops.wipe()
        ops.database("File", save_to)
        ops.restore(1)
    _solver()


def _solver():
    ops.constraints("LadrunoContact")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", 1.0e-13, 60, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.5)
    ops.analysis("Static")


def _steps(n):
    its = []
    for _ in range(n):
        assert ops.analyze(1) == 0
        its.append(ops.testIter())
    return its


def _A():
    neq = ops.systemSize()
    return np.array(ops.printA("-ret")).reshape(neq, neq).T   # column-major (quirk WP-158)


def _B():
    return np.array(ops.printB("-ret"))


def _state():
    return {n: list(ops.nodeDisp(n)) for n in NODES}


def _set(state):
    for n in NODES:
        for d in range(3):
            ops.setNodeDisp(n, d + 1, state[n][d], "-commit")


def _fd(state):
    neq = ops.systemSize()
    _set(state)
    K = np.zeros((neq, neq))
    for n in NODES:
        eqs = ops.nodeDOFs(n)
        for d in range(3):
            e, u = eqs[d], state[n][d]
            ops.setNodeDisp(n, d + 1, u + H, "-commit")
            Rp = _B()
            ops.setNodeDisp(n, d + 1, u - H, "-commit")
            Rm = _B()
            ops.setNodeDisp(n, d + 1, u, "-commit")
            K[:, e] = -(Rp - Rm) / (2.0 * H)
            K[e, e] += KG                     # the springs' exact part (stale in printB)
    return K


def _rel(a, b):
    return float(np.abs(a - b).max() / np.abs(b).max())


# --------------------------------------------------------------------------------------- (fd)
@pytest.mark.parametrize("augment", [None, "never"])
def test_wp270_geomtan_tangent_is_the_fd_of_the_residual(augment):
    """At a converged state (ALM: lambda = p after the first commit; or pure penalty), -geomtan's
    printA equals the FD of printB; the default tangent (the penalty Gram) misses it."""
    _pair(("-geomtan",), augment)
    _steps(2)
    s = _state()
    _set(s)
    A = _A()
    Kfd = _fd(s)
    _set(s)
    err = _rel(A, Kfd)
    assert err <= FD_TOL, f"-geomtan printA vs FD(printB): {err:.3e}"
    assert np.abs(A - A.T).max() / np.abs(A).max() > 1e-4, "the consistent tangent is not symmetric"
    _pair((), augment)
    _steps(2)
    _set(s)
    G = _A()
    miss = _rel(G, _fd(s))
    assert miss >= GRAM_MISS and miss >= 100 * err, f"the default tangent is too close: {miss:.3e}"


# -------------------------------------------------------------------------------------- (res)
IMPOSED = {n: [0.004 * (n % 3) - 0.003, 0.002 * (n % 2) - 0.001, (-0.035 if n >= 5 else 0.0005)]
           for n in NODES}      # every slave corner penetrating, the master nudged too


def _imposed_residual(flags):
    """printB / printA at ONE imposed state with NO solve in between: initialize (sets up the
    contact FEs; the slave is above the master at u = 0, so nothing is active), then setNodeDisp.
    Both variants then share an identical history, the springs' stale printB force included."""
    _pair(flags, "never")
    ops.initialize()
    _set(IMPOSED)
    return _B(), _A()


def test_wp270_geomtan_changes_the_tangent_only():
    """At one imposed state (no solve) printB is bit-identical with and without -geomtan while printA
    is not. Comparing printB at two CONVERGED states instead fails at 2e-13: setNodeDisp does not
    update() the springs, so their printB force is from each variant's own last Newton iterate
    (B_g - B_d == -KG (s_g - s_d) to 8e-16, measured on 9ffc945a5)."""
    B_d, A_d = _imposed_residual(())
    B_g, A_g = _imposed_residual(("-geomtan",))
    assert np.abs(B_d).max() > 1.0, "the imposed state must load the contact"
    assert np.array_equal(B_d, B_g), "the residual changed with -geomtan"
    assert _rel(A_g, A_d) >= GRAM_MISS, "-geomtan did not change the tangent"


def test_wp270_same_converged_state_within_tolerance():
    """Identical curves first: both tangents converge to the same equilibrium (to the Newton
    tolerance, not to the bit — different paths), then the consistent one takes no more iterations."""
    _pair((), "never")
    its_d = _steps(2)
    s_d = _state()
    _pair(("-geomtan",), "never")
    its_g = _steps(2)
    s_g = _state()
    for n in NODES:
        for d in range(3):
            assert abs(s_d[n][d] - s_g[n][d]) <= 1e-9 * max(1e-3, abs(s_d[n][d])), (n, d)
    assert sum(its_g) <= sum(its_d), (its_g, its_d)


# --------------------------------------------------------------------------------------- (db)
def test_wp270_database_roundtrip_keeps_geomtan():
    d = tempfile.mkdtemp(prefix="wp270_db_")
    try:
        _pair(("-geomtan",), "never")
        its_ref = _steps(2)
        ref, A_ref = _state(), _A()
        _pair(("-geomtan",), "never", save_to=os.path.join(d, "db"))
        its_got = _steps(2)
        got, A_got = _state(), _A()
        assert got == ref and its_got == its_ref
        assert np.array_equal(A_got, A_ref), "the restored contact lost -geomtan"
        _pair((), "never")
        _steps(2)
        _set(got)
        assert _rel(_A(), A_ref) >= GRAM_MISS
        files = [f for f in os.listdir(d) if f.startswith("db.VECs.67.")]
        assert files, sorted(os.listdir(d))          # the v6 definitions record (v5 is 66)
    finally:
        shutil.rmtree(d, ignore_errors=True)


# ------------------------------------------------------------------------------------ (db v5)
V5_DB = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "wp270_v5_db")


def _v5_model():
    """The model inside the committed v5 fixture: this rig, pure penalty, no -geomtan (the pre-WP
    binary refuses -mortar -geomtan)."""
    _pair((), "never")


def write_v5_fixture(dirpath):
    """Regenerate data/wp270_v5_db on a PRE-WP-270 binary (a v5 writer), never on this one (v6).
    From tests/:  python -c "import test_wp270_mortar_geomtan as t; t.write_v5_fixture('data/wp270_v5_db')" """
    _pair((), "never", save_to=None)
    ops.database("File", os.path.join(dirpath, "db"))
    ops.save(1)
    ops.wipe()


def test_wp270_restores_a_v5_stream(tmp_path):
    files = sorted(f for f in os.listdir(V5_DB) if f.startswith("db."))
    assert any(f.startswith("db.VECs.66.") for f in files), files   # the v5 defs record
    for f in files:
        shutil.copy(os.path.join(V5_DB, f), str(tmp_path / f))
    _v5_model()
    its_ref = _steps(2)
    ref, A_ref = _state(), _A()
    ops.wipe()
    ops.database("File", str(tmp_path / "db"))
    ops.restore(1)
    _solver()
    its_got = _steps(2)
    assert _state() == ref and its_got == its_ref
    assert np.array_equal(_A(), A_ref), "a v5 record must restore as the default (Gram) tangent"


# -------------------------------------------------------------------------------------- (ref)
def test_wp270_tie_geomtan_refused_by_name(capfd):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for t, xyz in enumerate(MASTER + SLAVE, start=1):
        ops.node(t, *xyz)
    ops.contactSurface(1, "-master", 4, 1, 2, 3, 4)
    ops.contactSurface(2, "-slave-segments", 4, 5, 6, 7, 8)
    capfd.readouterr()
    with pytest.raises(Exception):
        ops.contact(1, 1, 2, "-mortar", "-epsN", EPS, "-tie", "-geomtan")
    err = capfd.readouterr()
    text = err.out + err.err
    assert "-geomtan does not apply to -tie" in text and "WP-270" in text, text


def test_wp270_2d_pair_refused_at_handle(capfd):
    def block(extra):
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 2)
        ops.node(101, 0.0, 0.0)
        ops.node(102, 1.0, 0.0)
        ops.fix(101, 1, 1)
        ops.fix(102, 1, 1)
        ops.node(1, 0.0, -1e-4)
        ops.node(2, 1.0, -1e-4)
        ops.fix(1, 1, 0)
        ops.fix(2, 1, 0)
        ops.contactSurface(10, "-master", 2, 101, 102)
        ops.contactSurface(20, "-slave-segments", 2, 1, 2)
        ops.contact(1, 10, 20, "-mortar", "-epsN", 1e6, "-outward", 0.0, 1.0, "-augment", "never",
                    *extra)
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(1, 0.0, -1.0)
        ops.load(2, 0.0, -1.0)
        ops.constraints("LadrunoContact")
        ops.numberer("Plain")
        ops.system("FullGeneral")
        ops.test("NormUnbalance", 1.0e-7, 40, 0)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0)
        ops.analysis("Static")
        try:
            return ops.analyze(1)
        except Exception:
            return -1
    assert block(()) == 0
    capfd.readouterr()
    assert block(("-geomtan",)) < 0
    err = capfd.readouterr()
    text = err.out + err.err
    assert "-geomtan on -mortar is a 3D-mortar option (WP-270); this pair is 2D" in text, text
