"""UniformExcitation on the element's own mass, seven shells and quads (#1562).

ShellDKGQ, ShellDKGT, ShellNLDKGT, ShellNLDKGTThermal, enhancedQuad, bbarQuad and
nineNodeMixedQuad filled R*a_g with the NODE index where the direction belongs, and
the two NL triangles multiplied the mass by a vector they never filled. analyze()
returned 0 and the answer was wrong, or zero.

Gates:
  t1  rigid translation -- every node free in the excited direction, everything else
      fixed: the relative acceleration of every node is exactly -a_g.
  t2  history -- on a fixed-base mesh, UniformExcitation equals the same mesh driven
      by the nodal loads -M*1*a_g(t), with M the element's own matrix.
  t3  history against an element that was already right (ShellNLDKGQ, ASDShellT3,
      quad), under a slow ground motion, where the two mass models agree.
"""
import math

import pytest

from _testbed import ops

pytestmark = [pytest.mark.zone_a]

E, NU, RHO = 2.5e7, 0.2, 2.4
SHELLS = ["ShellDKGQ", "ShellDKGT", "ShellNLDKGT", "ShellNLDKGTThermal"]
QUADS = ["enhancedQuad", "bbarQuad", "nineNodeMixedQuad"]
CASES = [(e, d) for e in SHELLS for d in (1, 2, 3)] + [(e, d) for e in QUADS for d in (1, 2)]
TRIANGLES = ("ShellDKGT", "ShellNLDKGT", "ShellNLDKGTThermal", "ASDShellT3")


def _mesh(ele, n=2, size=4.0):
    """A cantilever of n x n cells, base at j = 0. Returns (tags, base tags, ndf).

    Shells lie in a plane sloped against all three axes, so every direction of ground
    motion has an in-plane and an out-of-plane part. Quads are distorted a little."""
    ops.wipe()
    shell = ele.startswith(("Shell", "ASDShell"))
    ndm, ndf = (3, 6) if shell else (2, 2)
    ops.model("basic", "-ndm", ndm, "-ndf", ndf)
    m = 2 * n if ele == "nineNodeMixedQuad" else n
    tag = lambda i, j: 1 + i + j * (m + 1)
    c, s = math.cos(0.5), math.sin(0.5)          # turn about z
    cb, sb = math.cos(0.9), math.sin(0.9)        # tilt about x
    for j in range(m + 1):
        for i in range(m + 1):
            x, y = size * i / m, size * j / m
            if shell:
                ops.node(tag(i, j), c * x - s * cb * y, s * x + c * cb * y, sb * y)
            else:
                skew = 0.06 * size / n if (0 < i < m and 0 < j < m and ele != "nineNodeMixedQuad") else 0.0
                ops.node(tag(i, j), x + skew, y + 0.5 * skew)
    if shell:
        ops.section("ElasticMembranePlateSection", 1, E, NU, 0.2, RHO)
    else:
        ops.nDMaterial("ElasticIsotropic", 1, E, NU, RHO)
    k = 0
    for j in range(n):
        for i in range(n):
            q = [tag(i, j), tag(i + 1, j), tag(i + 1, j + 1), tag(i, j + 1)]
            if ele == "nineNodeMixedQuad":
                a, b = 2 * i, 2 * j
                cells = [[tag(a, b), tag(a + 2, b), tag(a + 2, b + 2), tag(a, b + 2), tag(a + 1, b),
                          tag(a + 2, b + 1), tag(a + 1, b + 2), tag(a, b + 1), tag(a + 1, b + 1), 1]]
            elif ele in TRIANGLES:
                cells = [[q[0], q[1], q[2], 1], [q[0], q[2], q[3], 1]]
            elif shell:
                cells = [q + [1]]
            elif ele == "bbarQuad":
                cells = [q + [1.0, 1]]
            else:                                  # enhancedQuad, quad
                cells = [q + [1.0, "PlaneStrain", 1]]
            for args in cells:
                k += 1
                ops.element(ele, k, *args)
    return [tag(i, j) for j in range(m + 1) for i in range(m + 1)], [tag(i, 0) for i in range(m + 1)], ndf


def _analysis(dt):
    ops.constraints("Plain")
    ops.numberer("RCM")
    ops.system("FullGeneral")
    ops.integrator("Newmark", 0.5, 0.25)
    # Newton, not Linear: the NL shells drift when a step is not iterated, under any load.
    ops.test("NormDispIncr", 1.0e-14, 20)
    ops.algorithm("Newton")
    ops.analysis("Transient", "-noWarnings")


def _history(tags, ndf, dt, nstep):
    out = []
    for _ in range(nstep):
        assert ops.analyze(1, dt) == 0
        out.append([ops.nodeDisp(t, k + 1) for t in tags for k in range(ndf)])
    return out


def _wave(dt, nstep, period):
    """Ground acceleration samples of a sine that starts from zero."""
    return [math.sin(2.0 * math.pi * i * dt / period) for i in range(nstep + 2)]


def _ground(direction, dt, values):
    ops.timeSeries("Path", 1, "-dt", dt, "-values", *values)
    ops.pattern("UniformExcitation", 1, direction, "-accel", 1)


@pytest.mark.parametrize("ele,direction", CASES)
def test_rigid_translation_gets_minus_ground(ele, direction):
    tags, _, ndf = _mesh(ele)
    for t in tags:
        ops.fix(t, *[0 if k == direction - 1 else 1 for k in range(ndf)])
    ops.timeSeries("Constant", 1)
    ops.pattern("UniformExcitation", 1, direction, "-accel", 1)
    _analysis(1.0e-3)
    assert ops.analyze(1, 1.0e-3) == 0
    acc = [ops.nodeAccel(t, direction) for t in tags]
    assert acc == pytest.approx([-1.0] * len(tags), abs=1.0e-6)


def _element_mass(ele):
    """{(node, dof): {(node, dof): m}} of the unrestrained mesh, assembled by the elements."""
    tags, _, ndf = _mesh(ele)
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.integrator("GimmeMCK", 1.0, 0.0, 0.0)
    ops.algorithm("Linear")
    ops.analysis("Transient", "-noWarnings")
    ops.analyze(1, 0.0)
    a = ops.printA("-ret")
    eq = {(t, k): ops.nodeDOFs(t)[k] for t in tags for k in range(ndf)}
    neq = len(eq)
    assert len(a) == neq * neq
    return {key: {other: a[i * neq + j] for other, j in eq.items()} for key, i in eq.items()}


@pytest.mark.parametrize("ele,direction", CASES)
def test_history_equals_nodal_loads_from_the_element_mass(ele, direction):
    dt, nstep = 2.0e-3, 25
    values = _wave(dt, nstep, 0.04)
    mass = _element_mass(ele)

    tags, base, ndf = _mesh(ele)
    for t in base:
        ops.fix(t, *[1] * ndf)
    _ground(direction, dt, values)
    _analysis(dt)
    ue = _history(tags, ndf, dt, nstep)

    tags, base, ndf = _mesh(ele)
    for t in base:
        ops.fix(t, *[1] * ndf)
    ops.timeSeries("Path", 1, "-dt", dt, "-values", *values)
    ops.pattern("Plain", 1, 1)
    for t in tags:
        if t not in base:
            ops.load(t, *[-sum(m for (_, d), m in mass[(t, k)].items() if d == direction - 1)
                          for k in range(ndf)])
    _analysis(dt)
    ref = _history(tags, ndf, dt, nstep)

    peak = max(abs(v) for row in ref for v in row)
    assert peak > 0.0
    for got, want in zip(ue, ref):
        # 1e-6, not round-off: the NL triangles take their mass from the deformed geometry.
        assert got == pytest.approx(want, rel=0.0, abs=1.0e-6 * peak)


REFERENCE = {"ShellDKGQ": ("ShellNLDKGQ", 0.02), "ShellDKGT": ("ASDShellT3", 0.15),
             "ShellNLDKGT": ("ASDShellT3", 0.15), "ShellNLDKGTThermal": ("ASDShellT3", 0.15),
             "enhancedQuad": ("quad", 0.15), "bbarQuad": ("quad", 0.15),
             "nineNodeMixedQuad": ("quad", 0.15)}


def _tip_history(ele, direction, n):
    dt, nstep = 0.05, 20                       # one period of 1 s: far below the first mode
    tags, base, ndf = _mesh(ele, n=n)
    for t in base:
        ops.fix(t, *[1] * ndf)
    _ground(direction, dt, _wave(dt, nstep, 1.0))
    _analysis(dt)
    ndm = 3 if ndf == 6 else 2
    top = tags[-1 - (2 * n if ele == "nineNodeMixedQuad" else n) // 2]     # middle of the free edge
    out = []
    for _ in range(nstep):
        assert ops.analyze(1, dt) == 0
        out.append([ops.nodeDisp(top, k + 1) for k in range(ndm)])
    return out


@pytest.mark.parametrize("ele,direction", CASES)
def test_history_close_to_a_reference_element(ele, direction):
    ref_ele, tol = REFERENCE[ele]
    n = 2 if ele == "nineNodeMixedQuad" else 4
    got = _tip_history(ele, direction, n)
    ref = _tip_history(ref_ele, direction, 4)
    peak = max(abs(v) for row in ref for v in row)
    assert peak > 0.0
    err = max(abs(a - b) for g, r in zip(got, ref) for a, b in zip(g, r))
    assert err <= tol * peak, (err / peak)
