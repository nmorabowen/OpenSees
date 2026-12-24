"""LadrunoRCConcrete PlateFiber: sigma_33 = 0 under transverse shear -- WP-316, issue #1410.

The condensation loop steps on the secant slope, which leaves out the rotation of the principal axes.
With transverse shear it converges only linearly, ran out of its 25 iterations and refused trials that
have a root. A bracketing fallback now takes the trials the loop gives up on. The g++ gate
(tests/_testbed/rc_condense_gpp.cpp) checks that every trial the loop converges is unchanged bit for
bit; the shell deck, after the one in the issue, shows the refusal in the built engine.
"""
import math
import os
import shutil
import subprocess
import tempfile

import pytest
from _cxx import cxx_runtime_flags  # WP-199: static GCC runtime on Windows
from _testbed import ops

pytestmark = [pytest.mark.zone_a, pytest.mark.t1]

_HERE = os.path.dirname(os.path.abspath(__file__))
_SRC_ND = os.path.normpath(os.path.join(_HERE, "..", "SRC", "material", "nD"))
_GATE = os.path.join(_HERE, "_testbed", "rc_condense_gpp.cpp")


def test_condense_gpp_gate():
    gpp = shutil.which("g++") or shutil.which("c++") or shutil.which("clang++")
    if gpp is None:
        pytest.skip("no C++ compiler available")
    with tempfile.TemporaryDirectory() as td:
        exe = os.path.join(td, "rc_cond.exe")
        cc = subprocess.run([gpp, "-O2", "-std=c++17", "-I", _SRC_ND, _GATE, "-o", exe, *cxx_runtime_flags()],
                            stdin=subprocess.DEVNULL, capture_output=True, text=True, check=False)
        assert cc.returncode == 0, f"g++ failed to compile the kernel gate:\n{cc.stderr}"
        rr = subprocess.run([exe], stdin=subprocess.DEVNULL, capture_output=True, text=True, check=False)
    assert rr.returncode == 0, f"condensation gate FAILED:\n{rr.stdout}\n{rr.stderr}"
    for head in ("GPP CONDENSE GATE: PASS", "C1/C2 sweep done", "C3 dual tangent vs FD", "C4 spatial trials",
                 "C5 flat tail", "C6 overflow", "C7 cyclic paths in Pa"):
        assert head in rr.stdout, rr.stdout


def _shell(tangent, eas):
    """One shell cracked to exx = 1e-3 in 20 steps, then gamma_xz to 2e-3 in 20 steps. The loop alone
    refused step 32."""
    quad = {1: (0.0, 0.0), 2: (1.0, 0.0), 3: (1.0, 1.0), 4: (0.0, 1.0)}
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.nDMaterial("LadrunoRCConcrete", 1, 30000.0, 0.2,
                   "-Ce", 0.0, 0.0007, 0.0020, 0.0100, "-Cs", 0.0, 24.0, 30.0, 5.0,
                   "-Cd", 0.0, 0.0, 0.25, 1.0 - 5.0 / 45.0,
                   "-Te", 0.0, 0.0001, 0.0010, "-Ts", 0.0, 3.0, 0.5, "-Td", 0.0, 0.0, 0.9, *tangent)
    ops.section("LayeredShell", 1, 4, *[1, 0.025] * 4)
    ops.timeSeries("Path", 1, "-time", 0.0, 1.0, 2.0, "-values", 0.0, 1.0, 1.0)
    ops.timeSeries("Path", 2, "-time", 0.0, 1.0, 2.0, "-values", 0.0, 0.0, 1.0)
    for n, (x, y) in quad.items():
        ops.node(n, x, y, 0.0)
        ops.fix(n, 0, int(y == 0.0), 0, 1, 1, 1)
    for pattern, dof, slope in ((1, 1, 1.0e-3), (2, 3, 2.0e-3)):   # u_x = exx x, then u_z = gamma_xz x
        ops.pattern("Plain", pattern, pattern)
        for n, (x, _) in quad.items():
            ops.sp(n, dof, slope * x)
    ops.element("ASDShellQ4", 1, 1, 2, 3, 4, 1, *eas)
    ops.constraints("Transformation")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", 1.0e-10, 60, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0 / 20)
    ops.analysis("Static")
    for k in range(40):
        assert ops.analyze(1) == 0, f"step {k + 1} of 40 refused"
    ops.reactions()
    return [ops.nodeReaction(n, d) for n in quad for d in (1, 2, 3)] + list(ops.eleResponse(1, "stresses"))


@pytest.mark.parametrize("eas", [[], ["-noeas"]], ids=["eas", "noeas"])
def test_cracked_shell_takes_transverse_shear(eas):
    """Every step converges, and the tangent does not change the answer: the default and -dualTangent
    give the same finite reactions and stress resultants, with a shear force that is not zero."""
    a, b = _shell([], eas), _shell(["-dualTangent"], eas)
    scale = max(abs(x) for x in a)
    assert all(math.isfinite(x) for x in a + b)
    assert max(abs(x - y) for x, y in zip(a, b)) < 1.0e-6 * scale, (a, b)
    assert abs(a[2] + a[11]) > 1.0e-3 * scale                # nodes 1 and 4, vertical


def _mat(residual, h):
    ops.nDMaterial("LadrunoRCConcrete", 1, 30000.0, 0.2,
                   "-Ce", 0.0, 0.0007, 0.0020, 0.0100, "-Cs", 0.0, 24.0, 30.0, 5.0,
                   "-Cd", 0.0, 0.0, 0.25, 1.0 - 5.0 / 45.0,
                   "-Te", 0.0, 0.0001, 0.0010, "-Ts", 0.0, 3.0, residual,
                   "-Td", 0.0, 0.0, 1.0 - residual / 5.0, "-beta")
    ops.section("LayeredShell", 1, 4, *[1, h] * 4)


QUAD = {1: (0.0, 0.0), 2: (1.0, 0.0), 3: (1.0, 1.0), 4: (0.0, 1.0)}


def _homogeneous(strain, residual, nsteps):
    """One shell of thickness 1 taken to (exx, eyy, gxy, gyz, gxz) in nsteps: (n11, n22, n12)."""
    exx, eyy, gxy, gyz, gxz = strain
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    _mat(residual, 0.25)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for n, (x, y) in QUAD.items():
        ops.node(n, x, y, 0.0)
        ops.fix(n, 0, 0, 0, 1, 1, 1)
        for dof, u in ((1, exx * x + 0.5 * gxy * y), (2, eyy * y + 0.5 * gxy * x), (3, gxz * x + gyz * y)):
            ops.sp(n, dof, u)
    ops.element("ASDShellQ4", 1, 1, 2, 3, 4, 1)
    ops.constraints("Transformation")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", 1.0e-10, 30, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0 / nsteps)
    ops.analysis("Static")
    assert ops.analyze(nsteps) == 0
    return list(ops.eleResponse(1, "stresses"))[:3]


@pytest.mark.parametrize("strain, residual", [
    ((1.507e-4, -6.25e-4, 9.471e-4, 7.05e-4, 6.655e-4), 0.3),
    ((-8.574e-4, 1.86e-4, 9.203e-4, -5.242e-4, -6.629e-4), 0.05)], ids=["case1", "case2"])
def test_the_bracket_takes_the_near_root(strain, residual):
    """Two steps against 400. sigma_33 = 0 has three roots in the second step; a bracket that starts from
    the committed eps33 passed the near one and lost 2 MPa (case 1) and 9 MPa (case 2) of compression."""
    coarse, fine = _homogeneous(strain, residual, 2), _homogeneous(strain, residual, 400)
    assert max(abs(a - b) for a, b in zip(coarse, fine)) < 0.5, (coarse, fine)


@pytest.mark.parametrize("residual", [0.3, 0.05])
def test_strip_passes_the_shear_drop(residual):
    """A ShellMITC4 strip: axial compression, then transverse shear through the drop of the shear force.
    It ran before #1410 was touched, because the element ignores the refusals of the predictor; with the
    bracket started from the committed eps33 the global Newton stalled at 40 % of the shear."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    _mat(residual, 0.025)
    ops.timeSeries("Path", 1, "-time", 0.0, 1.0, 2.0, "-values", 0.0, 1.0, 1.0)
    ops.timeSeries("Path", 2, "-time", 0.0, 1.0, 2.0, "-values", 0.0, 0.0, 1.0)
    for n, (x, y) in QUAD.items():
        ops.node(n, x, y, 0.0)
        ops.fix(n, int(x == 0), int(y == 0), int(x == 0), 1, 1, 1)
    ops.element("ShellMITC4", 1, 1, 2, 3, 4, 1)
    for pattern, dof, u in ((1, 1, -1.0e-3), (2, 3, 2.0e-3)):
        ops.pattern("Plain", pattern, pattern)
        for n in (2, 3):
            ops.sp(n, dof, u)
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("FullGeneral")
    ops.test("NormUnbalance", 1.0e-8, 40, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0 / 40)
    ops.analysis("Static")
    assert ops.analyze(40) == 0
    ops.integrator("LoadControl", 1.0 / 80)
    peak = 0.0
    for k in range(80):
        assert ops.analyze(1) == 0, f"stopped at gamma = {2.5e-5 * (k + 1):.3e}"
        ops.reactions()
        shear = abs(ops.nodeReaction(2, 3) + ops.nodeReaction(3, 3)) / 0.1
        peak = max(peak, shear)
    assert peak > 6.5 and shear < 0.3 * peak                     # MPa; the drop is behind
