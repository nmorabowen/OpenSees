"""ShellNLDKGTThermal without a thermal load is ShellNLDKGT, every time (#1562).

The element held two thermal stresses per Gauss point for only three of its four
points (`residThermal[6]`), so from the second residual call on, point 4 subtracted
whatever lay past the end of the element object: results changed from run to run, or
the analysis returned garbage. The run is repeated in child processes with glibc's
heap filled with different bytes, which turns the stray read into a certain failure.

This says nothing about thermal loading itself.
"""
import os
import subprocess
import sys

import pytest

pytestmark = [pytest.mark.zone_a]

_CHILD = r"""
import sys
sys.path.insert(0, sys.argv[1])
from _testbed import ops

def run(ele):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    n = 2
    tag = lambda i, j: 1 + i + j * (n + 1)
    for j in range(n + 1):
        for i in range(n + 1):
            ops.node(tag(i, j), i / n, j / n, 0.0)
    for i in range(n + 1):
        ops.fix(tag(i, 0), 1, 1, 1, 1, 1, 1)
    ops.section("ElasticMembranePlateSection", 1, 2.5e7, 0.2, 0.1, 0.0)
    k = 0
    for j in range(n):
        for i in range(n):
            q = [tag(i, j), tag(i + 1, j), tag(i + 1, j + 1), tag(i, j + 1)]
            for tri in (q[:3], [q[0], q[2], q[3]]):
                k += 1
                ops.element(ele, k, *tri, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(tag(n, n), 1.0, 0.5, 2.0, 0.0, 0.0, 0.0)
    ops.constraints("Plain"); ops.numberer("Plain"); ops.system("FullGeneral")
    ops.test("NormDispIncr", 1.0e-12, 20); ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.5); ops.analysis("Static", "-noWarnings")
    assert ops.analyze(2) == 0
    return [ops.nodeDisp(tag(i, n), k) for i in range(n + 1) for k in range(1, 7)]

# the reference first: its freed memory is what the next element can land in
for ele in ("ShellNLDKGT", "ShellNLDKGTThermal", "ShellNLDKGTThermal"):
    print("RESULT", *[repr(v) for v in run(ele)])
"""


@pytest.mark.parametrize("fill", [0, 85, 165, 255])
def test_same_as_shellnldkgt_whatever_the_heap_holds(fill):
    here = os.path.dirname(os.path.abspath(__file__))
    env = dict(os.environ, MALLOC_PERTURB_=str(fill))
    p = subprocess.run([sys.executable, "-c", _CHILD, here], env=env, capture_output=True, text=True)
    assert p.returncode == 0, p.stderr[-2000:]
    ref, first, again = [[float(v) for v in line.split()[1:]]
                         for line in p.stdout.splitlines() if line.startswith("RESULT")]
    assert max(map(abs, ref)) > 0.0
    assert first == pytest.approx(ref, rel=1.0e-10, abs=1.0e-16)
    assert again == pytest.approx(ref, rel=1.0e-10, abs=1.0e-16)
