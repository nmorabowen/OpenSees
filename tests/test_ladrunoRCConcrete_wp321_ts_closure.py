"""Ladruno WP-321: the tension-stiffening floor closes with the crack (damage gate, membrane plane).

Before, the floor held a closing crack in tension until eps1 fell below eps_cr and then released the contact
pressure in one step, at any step size. The kernel gate is tests/_testbed/rc_ts_closure_gpp.cpp; here the
material runs in a reinforced panel under reversed shear, and its saved state goes through a database."""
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
FLAGS = ["-beta", "-betaC", 0.34 / EC0, "-lublinerReduced", "-crackedNu", 0.0, "-tensStiff", "vc", "-dualTangent"]
pytestmark = [pytest.mark.zone_a, pytest.mark.t1]


def _panel(extra=(), rho=(0.015, 0.006), fy=420.0):
    """One Tri31 in uniform shear (gamma imposed as half on each leg, both normal strains free), bars as trusses."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    for n, x, y in ((1, 0, 0), (2, 1, 0), (3, 0, 1)):
        ops.node(n, x, y)
    ops.fix(1, 1, 1)
    ops.nDMaterial("LadrunoRCConcrete", 1, E, 0.2, "-Ce", *CE, "-Cs", *CS, "-Cd", *CD, "-Te", *TE, "-Ts", *TS, "-Td", *TD, *FLAGS, *extra)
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
    """gamma through the path in steps of dg, never cut. [(gamma, sx, sy, sxy)], every step converged?"""
    out, g = [(0.0, 0.0, 0.0, 0.0)], 0.0
    for q in path:
        n = max(1, round(abs(q - g) / dg))
        ops.integrator("LoadControl", (q - g) / n)
        ops.analysis("Static")
        for k in range(n):
            if ops.analyze(1) != 0:
                return out, False
            out.append((g + (q - g) * (k + 1) / n, *ops.eleResponse(1, "material", 1, "stress")))
        g = q
    return out, True


def _largest_step(out):
    return max(max(abs(a - b) for a, b in zip(p[1:], q[1:])) for p, q in zip(out, out[1:]))


PATH = (3.0e-3, -3.0e-3, 5.0e-3, -5.0e-3, 0.0)


@pytest.mark.parametrize("rho", [(0.015, 0.006), (0.01, 0.01)])
def test_reversed_shear_with_tension_stiffening_converges_at_every_step(rho):
    """Two cycles in fixed steps with plain Newton, and the stress steps shrink with the strain steps. With equal
    bars the principal strains meet at every reversal and the principal direction turns by 90 degrees there."""
    big = []
    for dg in (4.0e-5, 1.0e-5):
        _panel(rho=rho)
        out, ok = _shear(PATH, dg)
        assert ok, f"stopped at gamma = {out[-1][0]:.2e} with steps of {dg}"
        big.append(_largest_step(out))
    assert big[1] < 0.5 * big[0], big


def test_the_strain_gate_still_shows_the_old_closure():
    """Control: the old floor (still selectable) stops or jumps at closure in the same panel."""
    _panel(["-crackGate", "strain"])
    out, ok = _shear(PATH, 1.0e-5)
    assert not ok or _largest_step(out) > 2.0, _largest_step(out)


def test_saved_state_carries_the_start_of_the_closing_branch():
    """Saved half-way through closing. The model that receives the state has never been loaded, so a value
    missing from the saved state cannot hide behind a history the receiver already had."""
    calls = []

    def build():
        _panel()
        calls.append(1)
        if len(calls) == 1:
            out, ok = _shear((3.0e-3, 1.5e-3), 2.0e-5)
            assert ok, out[-1]

    database_roundtrip(build, probe_nodes=[2, 3], ndf=2, dbname="rc_ts_closure",
                       probe_fn=lambda: list(ops.eleResponse(1, "material", 1, "stress")))


def test_closure_gpp_gate():
    here = os.path.dirname(os.path.abspath(__file__))
    gpp = shutil.which("g++") or shutil.which("c++") or shutil.which("clang++")
    if gpp is None:
        pytest.skip("no C++ compiler available")
    with tempfile.TemporaryDirectory() as td:
        exe = os.path.join(td, "rc_ts_closure.exe")
        cc = subprocess.run([gpp, "-O2", "-std=c++17", "-I", os.path.join(here, "..", "SRC", "material", "nD"),
                             os.path.join(here, "_testbed", "rc_ts_closure_gpp.cpp"), "-o", exe, *cxx_runtime_flags()],
                            stdin=subprocess.DEVNULL, capture_output=True, text=True, check=False)
        assert cc.returncode == 0, f"g++ failed to compile the kernel gate:\n{cc.stderr}"
        rr = subprocess.run([exe], stdin=subprocess.DEVNULL, capture_output=True, text=True, check=False)
    assert rr.returncode == 0 and "GPP TS CLOSURE GATE: PASS" in rr.stdout, f"closure gate FAILED:\n{rr.stdout}\n{rr.stderr}"
