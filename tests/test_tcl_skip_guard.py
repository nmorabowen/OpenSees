"""The guard of conftest.py (#1653): with the classic Tcl program present, a test that skips for lack of it fails.

The real conftest.py runs in a small tree of its own: OpenSees/tests beside OpenSees/build/Release, as in the Zone-A job.
"""
import os
import re
import shutil
import subprocess
from pathlib import Path

import pytest

from _testbed.subprocess_run import pinned_child

pytestmark = [pytest.mark.zone_a]

HERE = Path(__file__).resolve().parent
SAMPLE = '''
import os
import pytest

@pytest.mark.skipif(True, reason="dist/bin/OpenSees.exe not built")
def test_mark(): pass

def test_call(): pytest.skip("classic OpenSees exe not found")

def test_parallel(): pytest.skip("OpenSeesMP / mpiexec not found")

def test_engine(): pytest.skip("opensees.pyd not built")

def test_path(): pytest.skip("engine at %s has no `system Pardiso`" % os.path.join(os.path.dirname(os.getcwd()), "dist", "bin"))

def test_feature(): pytest.skip("`system Pardiso` is not compiled into this build (OpenSees reports so)")

def test_known_fault(): pytest.xfail("OpenSees is wrong here")

def test_runs(): pass
'''


@pytest.mark.parametrize("where, bad", [("build", 2), ("variable", 2), ("nowhere", 0), ("none", 0)])
def test_a_skip_for_lack_of_a_program_that_is_there_fails(tmp_path, where, bad):
    root = tmp_path / "OpenSees"
    tests = root / "tests"
    tests.mkdir(parents=True)
    for f in ("conftest.py", "_tcl_exe.py", "_engine.py"):
        shutil.copy(HERE / f, tests)
    (tests / "test_sample.py").write_text(SAMPLE)
    program = root / "build" / "Release" / ("OpenSees.exe" if os.name == "nt" else "OpenSees")
    if where in ("build", "variable"):
        program.parent.mkdir(parents=True)
        program.write_text("")
    argv, env = pinned_child(["-m", "pytest", "-q", "-p", "no:cacheprovider", "test_sample.py"])
    for v in ("LADRUNO_TCL_EXE", "LADRUNO_DIST_BIN", "LADRUNO_BIN", "PYTEST_ADDOPTS"):
        env.pop(v, None)
    if where == "variable":
        env["LADRUNO_TCL_EXE"] = str(program.rename(tmp_path / "elsewhere"))
    elif where == "nowhere":                      # how a run turns the classic Tcl tests off
        env["LADRUNO_TCL_EXE"] = str(tmp_path / "nowhere")
    p = subprocess.run(argv, cwd=str(tests), env=env, stdin=subprocess.DEVNULL, capture_output=True, text=True,
                       encoding="utf-8", errors="replace", timeout=120)
    n = {k: int(v) for v, k in re.findall(r"(\d+) (passed|failed|errors?|skipped|xfailed)", p.stdout.splitlines()[-1])}
    assert n.pop("failed", 0) + n.pop("error", 0) == bad, p.stdout + p.stderr
    assert n == {"passed": 1, "xfailed": 1, "skipped": 6 - bad}, p.stdout + p.stderr
    assert ("skips for lack of the classic Tcl program" in p.stdout) == bool(bad), p.stdout
