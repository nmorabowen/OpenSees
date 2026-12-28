"""Ladruno WP-326. -betaPastPeak hold: -beta stops falling once cracked concrete has passed the peak of its crushing curve.
-crackOpening net: the vc crack-shear limit reads the opening without the crushing part of the strain.

The kernel gate is tests/_testbed/rc_beta_past_peak_gpp.cpp (oracles on random walks, tangent, step size, no jump).
Here: what the command accepts and refuses, a reinforced panel with the options on and off, and the saved state."""
import os
import shutil
import subprocess
import tempfile

import pytest

from _cxx import cxx_runtime_flags
from _testbed import ops
from _testbed.roundtrip import database_roundtrip

FC, EC0, E, FT = 30.0, 0.002, 30000.0, 1.8
CE, CS = [0.0] + [EC0 * k / 10 for k in range(1, 11)] + [0.01], [0.0] + [FC * (k / 5 - k * k / 100) for k in range(1, 11)] + [6.0]
TE, TS, TD = [0.0, FT / E, 6.0e-4, 5.0e-3], [0.0, FT, 0.3, 0.01], [0.0, 0.0, 0.97, 0.9995]
CD = [0.0 if c - s / E < 1e-9 else max(0.0, 1.0 - s / (E * (c - 0.7 * (c - s / E)))) for c, s in zip(CE, CS)]
BASE = ["-beta", "-betaC", 0.34 / EC0, "-lublinerReduced", "-crackedNu", 0.0, "-crackGate", "damage", "-dualTangent"]
HOLD = ["-betaPastPeak", "hold"]
VC = ["-crackShearLaw", "vc", "-crackSpacing", 150.0, "-agg", 19.0]
pytestmark = pytest.mark.zone_a


def _mat(tag, *flags, cls="LadrunoRCConcrete"):
    ops.nDMaterial(cls, tag, E, 0.2, "-Ce", *CE, "-Cs", *CS, "-Cd", *CD, "-Te", *TE, "-Ts", *TS, "-Td", *TD, *flags)


def _panel(flags, rho=(0.03, 0.03), fy=420.0):
    """One Tri31 in uniform shear (gamma imposed as half on each leg, both normal strains free); enough steel to crush the struts."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    for n, x, y in ((1, 0, 0), (2, 1, 0), (3, 0, 1)):
        ops.node(n, x, y)
    ops.fix(1, 1, 1)
    _mat(1, *flags)
    ops.element("Tri31", 1, 1, 2, 3, 1.0, "PlaneStress", 1)
    ops.uniaxialMaterial("Steel02", 2, fy, 2.0e5, 0.01, 20.0, 0.925, 0.15)
    for k, r in enumerate(rho):
        ops.element("Truss", 2 + k, 1, 2 + k, 0.5 * r, 2)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.sp(2, 2, 0.5)
    ops.sp(3, 1, 0.5)
    ops.constraints("Transformation")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormUnbalance", 1.0e-8, 50, 0)
    ops.algorithm("Newton")


def _shear(path, dg):
    """[(gamma, shear stress, beta)] and whether every step converged"""
    out, g = [], 0.0
    for q in path:
        n = max(1, round(abs(q - g) / dg))
        ops.integrator("LoadControl", (q - g) / n)
        ops.analysis("Static")
        for k in range(n):
            if ops.analyze(1) != 0:
                return out, False
            out.append((g + (q - g) * (k + 1) / n, ops.eleResponse(1, "material", 1, "stress")[2], ops.eleResponse(1, "material", 1, "beta")[0]))
        g = q
    return out, True


@pytest.mark.t1
@pytest.mark.parametrize("flags,word", [
    (HOLD, "-beta"),
    (BASE + ["-betaPastPeak", "bogus"], "follow"),
    (BASE + ["-betaPastPeak"], "-betaPastPeak"),
    (BASE + ["-crackOpening", "net"], "-crackShearLaw vc"),
    (BASE + VC + ["-crackOpening", "bogus"], "total"),
], ids=["hold without -beta", "unknown word", "no word", "net without vc", "unknown opening"])
def test_refused(flags, word, capfd):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    with pytest.raises(Exception):
        _mat(1, *flags)
    assert word in capfd.readouterr().err


@pytest.mark.t1
@pytest.mark.parametrize("flags", [HOLD, ["-crackOpening", "net"]], ids=["hold", "net"])
def test_the_finite_strain_class_refuses_the_options(flags, capfd):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    with pytest.raises(Exception):
        _mat(1, *BASE, *flags, cls="LadrunoRCFiniteStrain")
    assert "LadrunoRCConcrete only" in capfd.readouterr().err


@pytest.mark.t1
def test_panel_same_until_the_struts_pass_their_peak_then_beta_is_held():
    def run(flags):
        _panel(flags)
        out, ok = _shear((2.0e-2,), 4.0e-5)
        assert ok, out[-1]
        return out
    ref, follow, hold = run(BASE), run(BASE + ["-betaPastPeak", "follow"]), run(BASE + HOLD)
    assert follow == ref
    split = next(i for i, (p, q) in enumerate(zip(ref, hold)) if p != q)
    assert 0 < split < len(ref) - 50, split
    held = [b for _, _, b in hold[split:]]
    assert max(held) - min(held) < 1.0e-12 and ref[-1][2] < 0.9 * held[0], (held[0], ref[-1][2])
    assert abs(max(t for _, t, _ in hold) / max(t for _, t, _ in ref) - 1.0) < 0.01


@pytest.mark.t1
def test_concrete_crushed_before_it_cracked_is_not_held():
    """Pressed along y past the peak, let go, then sheared. A held beta of 1 would leave this panel stronger than an undamaged one."""
    def run(flags):
        _panel(flags)
        ops.timeSeries("Path", 7, "-time", 0.0, 1.0, 2.0, 1.0e9, "-values", 0.0, -0.004, 0.0, 0.0)
        ops.remove("loadPattern", 1)
        ops.pattern("Plain", 7, 7)
        ops.sp(3, 2, 1.0)
        ops.sp(2, 2, 0.0)
        ops.sp(3, 1, 0.0)
        ops.integrator("LoadControl", 0.005)
        ops.analysis("Static")
        assert ops.analyze(200) == 0
        for _ in range(200):                       # let go until the pressing force is gone
            ops.reactions()
            if ops.nodeReaction(3, 2) >= 0.0:
                break
            assert ops.analyze(1) == 0
        ops.remove("loadPattern", 7)
        ops.wipeAnalysis()
        ops.loadConst("-time", 0.0)
        ops.timeSeries("Linear", 2)
        ops.pattern("Plain", 2, 2)
        ops.sp(2, 2, 0.5)
        ops.sp(3, 1, 0.5)
        ops.constraints("Transformation")
        ops.numberer("Plain")
        ops.system("FullGeneral")
        ops.test("NormUnbalance", 1.0e-8, 50, 0)
        ops.algorithm("Newton")
        out, ok = _shear((2.0e-2,), 4.0e-5)
        assert ok, out[-1]
        return out
    assert run(BASE + HOLD) == run(BASE)


@pytest.mark.t1
def test_saved_state_carries_the_options_and_the_held_value():
    """The model that receives the state has never been loaded, and was built WITHOUT the options."""
    calls = []

    def build():
        calls.append(1)
        _panel(BASE + (VC + HOLD + ["-crackOpening", "net"] if len(calls) == 1 else []), rho=(0.03, 0.02))
        if len(calls) == 1:
            out, ok = _shear((1.6e-2, 1.5e-2), 4.0e-5)
            assert ok, out[-1]

    def probe():
        return [*ops.eleResponse(1, "material", 1, "stress"), *ops.eleResponse(1, "material", 1, "beta")]

    database_roundtrip(build, probe_nodes=[2, 3], ndf=2, dbname="rc_beta_past_peak", probe_fn=probe)


def test_beta_past_peak_gpp_gate():
    here = os.path.dirname(os.path.abspath(__file__))
    gpp = shutil.which("g++") or shutil.which("c++") or shutil.which("clang++")
    if gpp is None:
        pytest.skip("no C++ compiler available")
    with tempfile.TemporaryDirectory() as td:
        exe = os.path.join(td, "rc_beta_past_peak.exe")
        cc = subprocess.run([gpp, "-O2", "-std=c++17", "-I", os.path.join(here, "..", "SRC", "material", "nD"),
                             os.path.join(here, "_testbed", "rc_beta_past_peak_gpp.cpp"), "-o", exe, *cxx_runtime_flags()],
                            stdin=subprocess.DEVNULL, capture_output=True, text=True, check=False)
        assert cc.returncode == 0, f"g++ failed to compile the kernel gate:\n{cc.stderr}"
        rr = subprocess.run([exe], stdin=subprocess.DEVNULL, capture_output=True, text=True, check=False)
    assert rr.returncode == 0 and "GATE PASS" in rr.stdout, f"gate FAILED:\n{rr.stdout}\n{rr.stderr}"
