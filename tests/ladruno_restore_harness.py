"""Shared by the save/restore tests of #1505, #1540, #1541, #1577 and #1578.

A deck is a function `deck_<name>(ops, tmp, **args)` of the calling test module. It runs in a child process with a
time limit, because most of these faults ended the process, and returns what the test compares. `mark()` prints a
line that starts with `@@`, so that a test can look for a message between two marks and a crash names its place.
"""
from __future__ import annotations

import importlib
import json
import os
import re
import subprocess
from pathlib import Path

import pytest

TESTS = Path(__file__).resolve().parent
REPO = TESTS.parent


# --------------------------------------------------------------------------- #
#  The parent                                                                 #
# --------------------------------------------------------------------------- #

def child(module, deck, tmp, timeout=120, **args):
    """Run `deck` of the test module `module`: (what it returned, everything it and the engine printed)."""
    from _testbed.subprocess_run import run_python_script
    script = ("import sys; sys.path.insert(0, %r); import ladruno_restore_harness as H; H._main(sys.argv[1:])"
              % str(TESTS))
    rc, out = run_python_script(script, cwd=str(tmp), timeout=timeout, merge_stderr=True,
                                argv=(module, deck, json.dumps(args), str(tmp)))
    marks = [s for s in out.splitlines() if s.startswith("@@")]
    said = "\n".join(list(dict.fromkeys(out.splitlines()))[-40:])
    assert rc == 0, "deck %s %s: the process ended with %s after the mark %s\n%s" % (deck, args, rc, marks[-1:], said)
    line, = [s for s in out.splitlines() if s.startswith("JSON ")]
    return json.loads(line[5:]), out


def between(text, name):
    """What was printed after `mark(name)` and before the next mark."""
    parts = re.split(r"^@@ (.*)$", text, flags=re.M)
    hits = [parts[i + 1] for i in range(1, len(parts), 2) if parts[i].strip() == name]
    assert len(hits) == 1, "%d marks %r in\n%s" % (len(hits), name, text[-3000:])
    return hits[0]


def lines(text, *words):
    """The lines that have every word."""
    return [s for s in text.splitlines() if all(w in s for w in words)]


def tcl_exe():
    """The classic Tcl executable: LADRUNO_TCL_EXE, else the one of this tree (dist/ on Windows, build/ in CI)."""
    exe = os.environ.get("LADRUNO_TCL_EXE")
    if exe:
        return exe if Path(exe).exists() else None
    for cand in (REPO / "dist" / "bin" / "OpenSees.exe", REPO / "dist" / "bin" / "OpenSees",
                 REPO / "build" / "Release" / "OpenSees"):
        if cand.exists():
            return str(cand)
    return None


needs_tcl = pytest.mark.skipif(tcl_exe() is None, reason="no classic OpenSees executable: set LADRUNO_TCL_EXE")


def tcl(text, tmp, timeout=120):
    """Run a deck in the classic Tcl executable: (exit code, output). The deck has to end with `puts DECK-END`."""
    env = dict(os.environ, LADRUNO_OPENSEES_QUIET="1")
    lib = REPO / "dist" / "lib" / "tcl8.6"
    if "TCL_LIBRARY" not in env and lib.exists():
        env["TCL_LIBRARY"] = str(lib)
    deck = Path(tmp) / "deck.tcl"
    deck.write_text(text, encoding="utf-8")
    p = subprocess.run([tcl_exe(), str(deck)], cwd=str(tmp), env=env, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, encoding="utf-8", errors="replace", timeout=timeout)
    assert "DECK-END" in p.stdout, "the Tcl deck stopped early (exit code %s)\n%s" % (p.returncode, p.stdout[-3000:])
    return p.stdout


def tcl_values(out, name):
    """The numbers of the one line `name a b c`."""
    line, = [s for s in out.splitlines() if s.startswith(name + " ")]
    return [float(x) for x in line.split()[1:]]


def off(a, b):
    """The largest difference of two lists of numbers, relative to the largest of the second."""
    assert len(a) == len(b) and b, (a, b)
    return max(abs(x - y) for x, y in zip(a, b)) / (max(map(abs, b)) or 1.0)


# --------------------------------------------------------------------------- #
#  The child                                                                  #
# --------------------------------------------------------------------------- #

def mark(name):
    print("@@ %s" % name, flush=True)


def ok(command, *args):
    """Does the command run? A refusal of `save` or `restore` is an exception in Python."""
    try:
        command(*args)
        return True
    except Exception:
        return False


def fresh(ops, db, ndm=2, ndf=2):
    """An empty Domain and a new `database` object on the same files: what a new process has."""
    ops.wipe()
    ops.model("basic", "-ndm", ndm, "-ndf", ndf)
    ops.database("File", str(db))


def _main(argv):
    module, deck, args, tmp = argv
    from _testbed import ops
    out = getattr(importlib.import_module(module), "deck_" + deck)(ops, Path(tmp), **json.loads(args))
    print("JSON " + json.dumps(out), flush=True)
    ops.wipe()
