"""Ladruno WP-322: -crackShearLaw vc, a cap on the shear of two frozen crack planes (Vecchio & Collins 1986, Eq. 28).

The kernel gate is tests/_testbed/rc_crack_shear_vc_gpp.cpp (independent oracle, never adds stress, tangent, rotation, jumps).
Here: what the command accepts and refuses, the material in reinforced panels, the saved state, and the other views."""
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
VC = ["-crackShearLaw", "vc", "-crackSpacing", 150.0, "-agg", 19.0]
pytestmark = pytest.mark.zone_a


def _mat(tag, *flags, k=1.0, ts=TS, cls="LadrunoRCConcrete"):
    ops.nDMaterial(cls, tag, k * E, 0.2, "-Ce", *CE, "-Cs", *[k * v for v in CS], "-Cd", *CD, "-Te", *TE, "-Ts", *[k * v for v in ts], "-Td", *TD, *flags)


def _panel(flags, rho=(0.020, 0.005), fy=420.0):
    """One Tri31 in uniform shear (gamma imposed as half on each leg, both normal strains free), bars as trusses."""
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
    out, g = [], 0.0
    for q in path:
        n = max(1, round(abs(q - g) / dg))
        ops.integrator("LoadControl", (q - g) / n)
        ops.analysis("Static")
        for k in range(n):
            if ops.analyze(1) != 0:
                return out, False
            out.append((g + (q - g) * (k + 1) / n, ops.eleResponse(1, "material", 1, "stress")[2]))
        g = q
    return out, True


@pytest.mark.t1
@pytest.mark.parametrize("flags,word", [
    (["-crackShearLaw", "vc", "-agg", 19.0], "-crackSpacing"),
    (["-crackShearLaw", "vc", "-lch", 150.0], "-crackSpacing"),
    (["-crackShearLaw", "vc", "-crackSpacing", 0.15], "mm"),
    (["-crackShearLaw", "vc", "-crackSpacing", 150.0, "-agg", 0.75], "-agg"),
    (["-crackShearLaw", "vc", "-crackSpacing", 150.0], "-agg"),
    (VC + ["-crackGate", "strain"], "-crackGate"),
    (VC + ["-cyclic"], "-cyclic"),
    (VC + ["-xcrack"], "-xcrack"),
    (VC + ["-degKappa", 0.0], "-degKappa"),
    (VC + ["-shearRetention", "mcft"], "-shearRetention"),
    (VC + ["-implex"], "-implex"),
    (VC + ["-addonPlane", "spatial"], "spatial"),
    (["-crackShearLaw", "bogus"], "legacy"),
], ids=lambda v: v if isinstance(v, str) else None)
def test_refused_combinations(flags, word, capfd):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    with pytest.raises(Exception):
        _mat(1, *flags)
    assert word in capfd.readouterr().err


@pytest.mark.t1
def test_wrong_stress_unit_and_a_tension_curve_without_softening_are_refused(capfd):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    for k in (1.0e6, 1.0 / 6.895):          # Pa, ksi
        with pytest.raises(Exception):
            _mat(1, *VC, k=k)
        assert "MPa" in capfd.readouterr().err
    with pytest.raises(Exception):
        _mat(2, *VC, ts=[0.0, FT, FT, FT])
    assert "soften" in capfd.readouterr().err


@pytest.mark.t1
def test_what_the_option_changes_besides_the_shear_is_reported(capfd):
    """The implied damage gate moves -crackedNu too, and a late -crackStrain keeps the law off."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    _mat(1, "-crackedNu", 0.0, *VC)
    assert "-crackGate damage" in capfd.readouterr().err
    _mat(2, "-crackedNu", 0.0, "-crackGate", "damage", *VC)
    assert "vc" not in capfd.readouterr().err
    _mat(3, "-crackGate", "damage", "-crackStrain", 3.0 * FT / E, *VC)
    assert "times ft/E" in capfd.readouterr().err


@pytest.mark.t1
def test_the_finite_strain_class_refuses_the_option():
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    with pytest.raises(Exception):
        _mat(1, *VC, cls="LadrunoRCFiniteStrain")


@pytest.mark.t1
def test_equal_steel_leaves_the_response_alone_and_unequal_steel_is_weaker():
    """Equal bars keep the principal axes on the cracks, so no shear crosses them. Unequal bars turn the axes away: the law acts."""
    def peak(flags, rho):
        _panel(flags, rho)
        out, ok = _shear((8.0e-3,), 4.0e-5)
        assert ok, out[-1]
        return out
    a, b = peak(BASE, (0.01, 0.01)), peak(BASE + VC, (0.01, 0.01))
    assert max(abs(p[1] - q[1]) for p, q in zip(a, b)) < 1.0e-6
    off, on = (max(t for _, t in peak(f, (0.020, 0.005))) for f in (BASE, BASE + VC))
    assert 0.6 * off < on < 0.97 * off, (off, on)


def test_reversed_shear_with_tension_stiffening_converges_at_every_step():
    _panel(BASE + VC + ["-tensStiff", "vc"])
    out, ok = _shear((3.0e-3, -3.0e-3, 5.0e-3, -5.0e-3, 0.0), 1.0e-5)
    assert ok, f"stopped at gamma = {out[-1][0]:.2e}"


@pytest.mark.t1
def test_saved_state_carries_the_law_and_the_crack_openings():
    """The model that receives the state has never been loaded, and was built WITHOUT the law."""
    calls = []

    def build():
        calls.append(1)
        _panel(BASE + (VC if len(calls) == 1 else []))
        if len(calls) == 1:
            out, ok = _shear((4.0e-3, 3.0e-3), 2.0e-5)
            assert ok, out[-1]

    def probe():
        return [*ops.eleResponse(1, "material", 1, "stress"), *ops.eleResponse(1, "material", 1, "crackState"), *ops.eleResponse(1, "material", 1, "shearRetention")]

    database_roundtrip(build, probe_nodes=[2, 3], ndf=2, dbname="rc_crack_shear", probe_fn=probe)


def test_crack_shear_gpp_gate():
    here = os.path.dirname(os.path.abspath(__file__))
    gpp = shutil.which("g++") or shutil.which("c++") or shutil.which("clang++")
    if gpp is None:
        pytest.skip("no C++ compiler available")
    with tempfile.TemporaryDirectory() as td:
        exe = os.path.join(td, "rc_crack_shear.exe")
        cc = subprocess.run([gpp, "-O2", "-std=c++17", "-I", os.path.join(here, "..", "SRC", "material", "nD"),
                             os.path.join(here, "_testbed", "rc_crack_shear_vc_gpp.cpp"), "-o", exe, *cxx_runtime_flags()],
                            stdin=subprocess.DEVNULL, capture_output=True, text=True, check=False)
        assert cc.returncode == 0, f"g++ failed to compile the kernel gate:\n{cc.stderr}"
        rr = subprocess.run([exe], stdin=subprocess.DEVNULL, capture_output=True, text=True, check=False)
    assert rr.returncode == 0 and "GPP CRACK SHEAR GATE: PASS" in rr.stdout, f"crack-shear gate FAILED:\n{rr.stdout}\n{rr.stderr}"
