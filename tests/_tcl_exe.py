"""Where the classic Tcl program (`OpenSees`) is (#1653).

The variable LADRUNO_TCL_EXE comes first, and naming a file that is not there means "no program" (that is how a run
turns the classic Tcl tests off). Without it: `dist/` (build.bat, build.sh), then `build/Release` (the Zone-A job).
A test that looks in `dist/bin` alone is skipped in CI for ever, and conftest.py makes such a skip a failure.

Top-level module on purpose (like `_cxx.py`): it imports no engine, so conftest.py can use it.
"""
import os
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]


def tcl_exe():
    """The path of the classic Tcl program as a string, or None."""
    exe = os.environ.get("LADRUNO_TCL_EXE")
    if exe:
        return exe if Path(exe).is_file() else None
    name = "OpenSees.exe" if os.name == "nt" else "OpenSees"
    for cand in (REPO / "dist" / "bin" / name, REPO / "build" / "Release" / name):
        if cand.is_file():
            return str(cand)
    return None
