"""Classic Tcl keeps the end values of a full-span 3-D trapezoidal beam load.

`eleLoad ... -beamUniform wy wz wx 0 1 wyb wzb wxb` in classic Tcl used to make a
Beam3dUniformLoad of the start values (Python was right). The deck
tests/tcl/beam3d_full_span_trapezoid.tcl compares cantilever reactions with
statics on elasticBeamColumn, dispBeamColumn and forceBeamColumn, and checks
that a uniform full-span load is still a Beam3dUniformLoad.
"""
import os
import subprocess
from pathlib import Path

import pytest

pytestmark = [pytest.mark.zone_a]

REPO = Path(__file__).resolve().parents[1]
DECK = REPO / "tests" / "tcl" / "beam3d_full_span_trapezoid.tcl"
MARKER = "BEAM3D_FULL_SPAN_TRAPEZOID"


def _find_exe():
    exe = os.environ.get("LADRUNO_TCL_EXE")
    if exe:
        return exe if Path(exe).exists() else None
    name = "OpenSees.exe" if os.name == "nt" else "OpenSees"
    for cand in (REPO / "dist" / "bin" / name,           # build.bat output
                 REPO / "build" / "Release" / name):     # Zone-A CI build tree
        if cand.exists():
            return str(cand)
    return None


TCL_EXE = _find_exe()


@pytest.mark.skipif(TCL_EXE is None,
                    reason="classic OpenSees exe not found (build it, or set LADRUNO_TCL_EXE)")
def test_full_span_trapezoid_reactions():
    env = dict(os.environ, LADRUNO_OPENSEES_QUIET="1")
    proc = subprocess.run([TCL_EXE, str(DECK)], capture_output=True, text=True,
                          timeout=300, env=env, cwd=str(REPO), stdin=subprocess.DEVNULL)
    out = proc.stdout + proc.stderr
    assert f"{MARKER}: PASS" in out, out[-6000:]
