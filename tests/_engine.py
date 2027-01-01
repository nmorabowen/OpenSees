"""Where this checkout's Python engine (`opensees`) is, and how a test binds it.

`engine_dir()` finds it (#1675); a test that looks for dist/bin/opensees.pyd itself is skipped on Linux for ever, and
conftest.py makes such a skip a failure:

    from _engine import NOT_BUILT, bind_worktree_engine, engine_dir
    _DIST = engine_dir()
    if _DIST is None:
        pytest.skip(NOT_BUILT, allow_module_level=True)
    ops = bind_worktree_engine(_DIST)

`bind_worktree_engine()` implements the boot-.pth stale-pyd eviction WITHOUT the same-DLL re-import
that crashes the interpreter at shutdown (LEDGER_quirks entry
"sys.modules.pop(\"opensees\") + re-import ... crashes Python AT SHUTDOWN"):
re-importing the SAME opensees.pyd re-runs PyInit_opensees (moduledef.m_size
> 0), which re-registers Py_AtExit(cleanupFunc); the doubled cleanup then
wipes a dangling PythonModule* at Py_FinalizeEx (0xC0000005/0xC0000409,
heap-state dependent — small batteries pass by allocation luck). So: reuse
the cached module when it is already this worktree's pyd, or a copy of it
(the Zone-A job has build/Release/opensees.so and tests/opensees.so); only
evict-and-reimport a genuinely foreign one (a DIFFERENT DLL — one atexit
each, harmless).

Deliberately a TOP-LEVEL module (not part of the _testbed package):
importing _testbed runs its __init__, which imports opensees eagerly —
that would defeat the path setup this helper performs first, and would
break the overlay batteries' pytest-free standalone (`python -S`) mode.
This module imports nothing beyond the standard library.
"""
import filecmp
import os
import sys

NOT_BUILT = "worktree engine not built"
_TESTS = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_TESTS)


def engine_dir():
    """The folder that holds this checkout's `opensees` module, or None. Never an installed one.

    The variable LADRUNO_DIST_BIN (or LADRUNO_BIN) comes first, and naming a folder without the module means "no engine".
    Without it: dist/bin (build.bat, build.sh), then tests/ (the copy of the Zone-A job, which a plain `import opensees`
    under pytest takes too), then build/Release.
    """
    name = "opensees.pyd" if os.name == "nt" else "opensees.so"
    given = os.environ.get("LADRUNO_DIST_BIN") or os.environ.get("LADRUNO_BIN")
    places = [given] if given else [os.path.join(_ROOT, "dist", "bin"), _TESTS, os.path.join(_ROOT, "build", "Release")]
    for d in places:
        if os.path.isfile(os.path.join(d, name)):
            return os.path.abspath(d)
    return None


def _is_build_of(module, dist):
    """True if the loaded module is the file in `dist`, or a byte-for-byte copy of it in another folder."""
    path = getattr(module, "__file__", None) or ""
    if os.path.normcase(os.path.dirname(path)) == os.path.normcase(dist):
        return True
    here = os.path.join(dist, os.path.basename(path))
    return os.path.isfile(path) and os.path.isfile(here) and filecmp.cmp(path, here, shallow=False)


def bind_worktree_engine(dist):
    """Bind and return THIS worktree's `opensees` module.

    `dist` is the directory that holds the module (`engine_dir()`). The
    caller is responsible for skipping (or exiting) when the engine is not
    built — by the time this runs, the pyd must exist.
    """
    dist = str(dist)
    os.environ["PATH"] = dist + os.pathsep + os.environ.get("PATH", "")
    try:
        os.add_dll_directory(dist)
    except (FileNotFoundError, OSError, AttributeError):
        pass
    if dist not in sys.path:
        sys.path.insert(0, dist)

    cached = sys.modules.get("opensees")
    if cached is not None and _is_build_of(cached, dist):
        return cached  # already this worktree's pyd — NEVER re-import it

    for m in ("opensees", "openseespy", "openseespy.opensees"):
        sys.modules.pop(m, None)
    import opensees as ops

    assert os.path.normcase(os.path.dirname(ops.__file__)) == os.path.normcase(dist), (
        f"wrong opensees.pyd imported: {ops.__file__} (want {dist})"
    )
    return ops
