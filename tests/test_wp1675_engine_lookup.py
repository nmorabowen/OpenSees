"""#1675: the lookup of the Python engine (_engine.engine_dir), its binding, and the guard of conftest.py.

The guard: with the engine present, a test or a whole file that skips for lack of it fails. Lookup and guard run the
real _engine.py and conftest.py in a small tree of their own, OpenSees/tests beside dist/bin or build/Release, with an
empty file for the module. The binding runs on Python stand-ins that count how often they are imported: a second import
of the real C extension is the crash at shutdown that _engine.py describes.
"""
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from _engine import bind_worktree_engine, engine_dir
from _testbed import ops
from _testbed.subprocess_run import pinned_child

pytestmark = [pytest.mark.zone_a]

HERE = Path(__file__).resolve().parent
MODULE = "opensees.pyd" if os.name == "nt" else "opensees.so"
SAMPLE = '''
import pytest

@pytest.mark.skipif(True, reason="opensees.pyd not built")
def test_mark(): pass

def test_call(): pytest.skip("worktree engine not built: somewhere/dist/bin")

def test_import(): pytest.skip("opensees module not importable: No module named 'openseespy'")

def test_cannot(): pytest.skip("cannot import opensees")

def test_stock_package(): pytest.skip("stock openseespy not installed in this environment")

def test_parallel(): pytest.skip("needs dist/openseesmp (mpiexec + openseesmp.pyd) and dist/bin/opensees.pyd, not found")

def test_answer_of_the_engine(): pytest.skip("engine at dist/bin has no `system Pardiso`")

def test_other_tool(): pytest.skip("no C++ compiler available")

def test_known_fault(): pytest.xfail("the engine is not built for this")

def test_runs(): pass
'''
WHOLE = 'import pytest\npytest.skip("worktree dist/bin/opensees.pyd not built", allow_module_level=True)\n'
WHOLE_OTHER = 'import pytest\npytest.importorskip("no_such_module_1675")\n'


def _checkout(tmp_path):
    tests = tmp_path / "OpenSees" / "tests"
    tests.mkdir(parents=True)
    for f in ("conftest.py", "_engine.py", "_tcl_exe.py"):
        shutil.copy(HERE / f, tests)
    return tests


def _place(folder):
    folder.mkdir(parents=True, exist_ok=True)
    (folder / MODULE).write_text("")
    return folder


def _child(args, cwd, **extra):
    argv, env = pinned_child(args)
    for v in ("LADRUNO_DIST_BIN", "LADRUNO_BIN", "LADRUNO_TCL_EXE", "PYTEST_ADDOPTS"):
        env.pop(v, None)
    return subprocess.run(argv, cwd=str(cwd), env=dict(env, **extra), stdin=subprocess.DEVNULL, capture_output=True,
                          text=True, encoding="utf-8", errors="replace", timeout=120)


def _pytest(tests, *files, **extra):
    p = _child(["-m", "pytest", "-q", "-p", "no:cacheprovider", *files], tests, **extra)
    last = [ln for ln in p.stdout.splitlines() if re.search(r"\d+ (passed|failed|error|skipped)", ln)][-1]
    return p, {k.rstrip("s"): int(v) for v, k in re.findall(r"(\d+) (passed|failed|errors?|skipped|xfailed)", last)}


@pytest.mark.parametrize("where", ["dist/bin", "tests", "build/Release", "variable", "nowhere", "none"])
def test_a_skip_for_lack_of_the_engine_that_is_there_fails(tmp_path, where):
    tests = _checkout(tmp_path)
    (tests / "test_sample.py").write_text(SAMPLE)
    (tests / "test_whole.py").write_text(WHOLE)
    (tests / "test_whole_other.py").write_text(WHOLE_OTHER)
    there, extra = where not in ("nowhere", "none"), {}
    if where in ("dist/bin", "tests", "build/Release"):
        _place(tests.parent / where)
    elif where == "variable":
        extra["LADRUNO_DIST_BIN"] = str(_place(tmp_path / "elsewhere"))
    elif where == "nowhere":                      # the variable wins: this is how a run turns these tests off
        _place(tests.parent / "build" / "Release")
        extra["LADRUNO_DIST_BIN"] = str(tmp_path / "nowhere")
    p, n = _pytest(tests, "test_sample.py", **extra)
    assert n == ({"failed": 3, "error": 1, "passed": 1, "xfailed": 1, "skipped": 4} if there else
                 {"passed": 1, "xfailed": 1, "skipped": 8}), p.stdout + p.stderr
    for test in ("test_mark", "test_call", "test_import", "test_cannot"):
        assert (f"::{test} skips for lack of the Python engine" in p.stdout) == there, p.stdout
    p, n = _pytest(tests, "test_whole.py", "test_whole_other.py", **extra)
    assert n == ({"error": 1, "skipped": 1} if there else {"skipped": 2}), p.stdout + p.stderr
    assert ("test_whole.py skips for lack of the Python engine" in p.stdout) == there, p.stdout


def test_order_of_the_lookup(tmp_path):
    tests = _checkout(tmp_path)
    root = tests.parent

    def found(**extra):
        p = _child(["-c", "import sys; sys.path.insert(0, %r); import _engine; print(_engine.engine_dir())" % str(tests)],
                   tmp_path, **extra)
        assert p.returncode == 0, p.stderr
        return p.stdout.strip()

    assert found() == "None"
    for place in ("build/Release", "tests", "dist/bin"):        # each one goes before those already there
        _place(root / place)
        assert os.path.samefile(found(), root / place), place
    assert os.path.samefile(found(LADRUNO_BIN=str(_place(tmp_path / "a"))), tmp_path / "a")
    assert os.path.samefile(found(LADRUNO_BIN=str(tmp_path / "a"), LADRUNO_DIST_BIN=str(_place(tmp_path / "b"))), tmp_path / "b")
    assert found(LADRUNO_DIST_BIN=str(tmp_path)) == "None"


BIND = '''
import sys
import builtins
builtins.imported = []
tests, first, then = sys.argv[1:]
sys.path.insert(0, tests)
from _engine import bind_worktree_engine
sys.path.insert(0, first)
import opensees
ops = bind_worktree_engine(then)
print(len(builtins.imported), ops is opensees, ops.BUILD, sys.modules["opensees"] is ops)
'''


@pytest.mark.parametrize("case, expected", [("same folder", "1 True one True"), ("copy", "1 True one True"),
                                            ("other build", "2 False two True")])
def test_binding_imports_a_copy_of_the_loaded_engine_never_again(tmp_path, case, expected):
    """`first` is what another test file has imported, `then` what engine_dir() gives."""
    body = "import builtins\nbuiltins.imported.append(__file__)\nBUILD = %r\n"
    for d, build in (("first", "one"), ("copy", "one"), ("other", "two")):
        (tmp_path / d).mkdir()
        (tmp_path / d / "opensees.py").write_text(body % build)
    then = {"same folder": "first", "copy": "copy", "other build": "other"}[case]
    p = _child(["-c", BIND, str(HERE), str(tmp_path / "first"), str(tmp_path / then)], tmp_path)
    assert p.returncode == 0, p.stderr
    assert p.stdout.strip() == expected


def test_the_engine_of_this_run_is_the_one_found():
    """The tests that bind and the tests that `import opensees` must run one and the same module, also in Zone-A."""
    dist = engine_dir()
    if dist is None:
        chosen = os.environ.get("LADRUNO_DIST_BIN") or os.environ.get("LADRUNO_BIN")
        assert chosen or HERE.parent not in Path(ops.__file__).resolve().parents, f"engine_dir() does not see {ops.__file__}"
        pytest.skip("this run has an engine from outside the checkout")
    assert bind_worktree_engine(dist) is ops
    assert sys.modules["opensees"] is ops
