"""#1612: a script that ends without `wipe` must not crash in a destructor that prints.

The module's Py_AtExit cleanup wipes the model after Python has shut down. `KrylovNewton -reuseFactor` prints its final
statistics from its destructor, and PythonStream sent them through PySys_FormatStderr: PyGILState_Check(), its only
guard, answers 1 once Python is finalized. The results were complete, but the exit code was that of a segmentation
fault and the last line was missing.

What fails without the fix: the case without wipe, on Linux with Python 3.11 (Zone-A). On Windows with Python 3.12 the
same print survived, so there the test only checks the exit code and the line.
"""
import os
import subprocess
import sys

import pytest

from _engine import NOT_BUILT, engine_dir

pytestmark = [pytest.mark.zone_a]

_DIST = engine_dir()

CHILD = """
import os, sys
d, reuse, wipe = sys.argv[1], sys.argv[2] == "reuse", sys.argv[3] == "wipe"
getattr(os, "add_dll_directory", str)(d)
sys.path.insert(0, d)
import opensees as ops
ops.model("basic", "-ndm", 1, "-ndf", 1)
ops.node(1, 0.0); ops.node(2, 1.0); ops.fix(1, 1)
ops.uniaxialMaterial("Steel01", 1, 1.0, 100.0, 0.1)
ops.element("truss", 1, 1, 2, 1.0, 1)
ops.timeSeries("Linear", 1); ops.pattern("Plain", 1, 1); ops.load(2, 1.0)
ops.constraints("Plain"); ops.numberer("Plain"); ops.system("BandGeneral"); ops.test("NormDispIncr", 1e-8, 30)
ops.algorithm("KrylovNewton", "-maxDim", 3, *(["-reuseFactor", 3, "-reuseIter", 8] if reuse else []))
ops.integrator("LoadControl", 0.3); ops.analysis("Static")
print("ANALYZE", ops.analyze(5), flush=True)
if wipe:
    ops.wipe()
"""


@pytest.mark.skipif(_DIST is None, reason=NOT_BUILT)
@pytest.mark.parametrize("end", ["no wipe", "wipe"])
@pytest.mark.parametrize("alg", ["reuse", "plain"])
def test_the_process_ends_cleanly_and_prints_its_last_line(alg, end):
    p = subprocess.run([sys.executable, "-S", "-c", CHILD, _DIST, alg, end], stdin=subprocess.DEVNULL,
                       capture_output=True, text=True, timeout=120, env=dict(os.environ, LADRUNO_OPENSEES_QUIET="1"))
    assert "ANALYZE 0" in p.stdout, p.stdout + p.stderr
    assert p.returncode == 0, (p.returncode, p.stderr)
    assert p.stderr.count("KrylovNewton factor reuse (WP-188) final: steps 5") == (1 if alg == "reuse" else 0), p.stderr
