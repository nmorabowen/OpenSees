"""WP-314 (#1410): a cracked LadrunoRCConcrete shell under transverse shear, through the binary.

One ASDShellQ4 + LayeredShell (PlateFiber view), stretched to exx = 1e-3 (cracked) and then sheared
through the thickness to gxz = 1e-3, everything prescribed. Before WP-314 the sigma_33 condensation
refused step 35 of 40 in both tangent modes (|s33| = 1.309e-10 against a tolerance of 1e-10, after 25
secant steps) and the analysis stopped. The kernel sweep is tests/test_wp314_rc_condense_cpp.py.
"""
import pytest

from _testbed import ops

pytestmark = [pytest.mark.zone_a]

E, NU, KC = 30000.0, 0.2, 2.0 / 3.0
BACKBONE = ["-Ce", 0.0, 0.0007, 0.0020, 0.0100, "-Cs", 0.0, 24.0, 30.0, 5.0, "-Cd", 0.0, 0.0, 0.25, 1.0 - 5.0 / 45.0,
            "-Te", 0.0, 0.0001, 0.0010, 0.0040, "-Ts", 0.0, 3.0, 0.5, 0.0, "-Td", 0.0, 0.0, 1.0 - 0.5 / 5.0, 0.999,
            "-Kc", KC]
QUAD = {1: (0.0, 0.0), 2: (1.0, 0.0), 3: (1.0, 1.0), 4: (0.0, 1.0)}


def _run(dual, eas, n=20, exx=1.0e-3, gxz=1.0e-3):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    for t, (x, y) in QUAD.items():
        ops.node(t, x, y, 0.0)
    ops.nDMaterial("LadrunoRCConcrete", 1, E, NU, *BACKBONE, *(["-dualTangent"] if dual else []))
    ops.section("LayeredShell", 1, 4, 1, 0.025, 1, 0.025, 1, 0.025, 1, 0.025)
    ops.element("ASDShellQ4", 1, 1, 2, 3, 4, 1, *([] if eas else ["-noeas"]))
    # -useLast: 40 steps of 0.05 end a hair past t = 2, where a Path series returns 0 and unloads the shell
    ops.timeSeries("Path", 1, "-time", 0.0, 1.0, 2.0, "-values", 0.0, 1.0, 1.0, "-useLast")
    ops.timeSeries("Path", 2, "-time", 0.0, 1.0, 2.0, "-values", 0.0, 0.0, 1.0, "-useLast")
    ops.pattern("Plain", 1, 1)
    for t, (x, _) in QUAD.items():
        ops.sp(t, 1, exx * x)
        for k in (2, 4, 5, 6):
            ops.sp(t, k, 0.0)
    ops.pattern("Plain", 2, 2)
    for t, (x, _) in QUAD.items():
        ops.sp(t, 3, gxz * x)
    ops.constraints("Penalty", 1.0e12, 1.0e12)
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", 1.0e-9, 50, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0 / n)
    ops.analysis("Static")
    path = []
    for s in range(1, 2 * n + 1):
        rc = ops.analyze(1)
        assert rc == 0, f"step {s} of {2 * n} failed (rc {rc})"
        f = ops.eleForce(1)
        path.append((f[6] + f[12], f[8] + f[14]))      # nodes 2, 3: the axial and transverse resultants
    ops.wipe()
    return path


@pytest.mark.parametrize("eas", [True, False], ids=["eas", "noeas"])
def test_cracked_shell_takes_transverse_shear(eas):
    ref = _run(False, eas)
    dual = _run(True, eas)
    v = [abs(b) for _, b in ref[20:]]
    assert v[-1] > 1.0e-3, "no transverse shear was carried"
    jump = max(abs(b - a) for a, b in zip(v, v[1:]))
    assert jump <= 0.25 * max(v), f"the resultant jumps between steps: {v}"
    scale = max(abs(x) for p in ref for x in p)
    for s, (a, b) in enumerate(zip(ref, dual), 1):
        assert max(abs(a[0] - b[0]), abs(a[1] - b[1])) <= 1.0e-6 * scale, f"step {s}: {a} vs {b}"
