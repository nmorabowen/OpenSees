"""ExplicitBathe: Python registration and bit-identity of the default path.

The reference values below were produced by the unmodified ExplicitBathe of
the base branch through the classic Tcl interpreter (OpenSees.exe), on the
same model: a two-DOF zeroLength chain (k = 100, masses 1.0 and 0.5), a
linear-in-time load of 1.0 on the free end, an initial velocity of 0.5 on the
free end, rayleigh 0.1 0 0 0, system Diagonal, algorithm Linear,
`integrator ExplicitBathe 0.54`, dt = 0.01, values printed with %.17g after
steps 1, 10, 100 and 500.

Checks that the integrator is available from Python and that the default
path reproduces those values exactly (float equality), with and without the
critical time step estimate enabled
(row-sum and HRZ lumping).
"""

import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops


# step: (u2, u3, v2, v3, a2, a3)
REFERENCE = {
    1: (6.2099999999999998e-06, 0.0049866784000000006,
        0.0024925175979999999, 0.49476372570423705,
        0.49722874, -1.0256708640000001),
    10: (0.006775963362791417, 0.035797711026313156,
         0.17543809399042704, 0.11800198502015731,
         2.2070112383049945, -5.616137199837028),
    100: (0.033296496397423492, 0.043778782558142097,
          -0.11517615164846932, 0.28192607179937773,
          -2.2698495582995615, -0.12473120051519704),
    500: (0.066129876884802485, 0.10274938998310312,
          0.15340941713605091, 0.12126149998048337,
          -2.9663979572977408, 2.6639815916116447),
}


def _run(integrator_args):
    ops.wipe()
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    ops.node(1, 0.0)
    ops.node(2, 0.0)
    ops.node(3, 0.0)
    ops.fix(1, 1)
    ops.mass(2, 1.0)
    ops.mass(3, 0.5)
    ops.uniaxialMaterial("Elastic", 1, 100.0)
    ops.element("zeroLength", 1, 1, 2, "-mat", 1, "-dir", 1)
    ops.element("zeroLength", 2, 2, 3, "-mat", 1, "-dir", 1)
    ops.setNodeVel(3, 1, 0.5, "-commit")
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(3, 1.0)
    ops.rayleigh(0.1, 0.0, 0.0, 0.0)
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("Diagonal")
    ops.test("NormDispIncr", 1.0e-12, 10)
    ops.algorithm("Linear")
    ops.integrator(*integrator_args)
    ops.analysis("Transient")
    out = {}
    for i in range(1, 501):
        assert ops.analyze(1, 0.01) == 0, "step %d failed" % i
        if i in REFERENCE:
            out[i] = (ops.nodeDisp(2, 1), ops.nodeDisp(3, 1),
                      ops.nodeVel(2, 1), ops.nodeVel(3, 1),
                      ops.nodeAccel(2, 1), ops.nodeAccel(3, 1))
    return out


@pytest.mark.parametrize("integrator_args", [
    ("ExplicitBathe", 0.54),
    ("ExplicitBathe", 0.54, 1),
    ("ExplicitBathe", 0.54, 1, "-lump", "hrz"),
], ids=["default", "critical-time-step", "critical-time-step-hrz"])
def test_default_path_matches_reference(integrator_args):
    out = _run(integrator_args)
    for step, ref in REFERENCE.items():
        assert out[step] == ref, "step %d: %r != %r" % (step, out[step], ref)
