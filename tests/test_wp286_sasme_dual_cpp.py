"""WP-286: the SAS-ME (IntScheme 129) dual tangent, g++ oracle.

tests/ladruno_sanisand_sasme_dual_check.cpp drives the templated SAS-ME transcription
(SRC/material/nD/LadrunoSANISANDSasMEKernel.h) along five strain paths (triaxial-like,
rotating with shear, a load reversal, cyclic shear, low p) at TolR 1e-4 and 1e-6 with the
adopted SAS setting, and on every plastic state below the material's conditioning cap
requires the Dual<6> tangent to equal a Richardson-extrapolated central finite difference
of the double update to < 1e-6 (only steps whose +/-h replays keep the base decision
record count), the value lanes to be the double bits, states with alpha_in re-seats and
H-floor hits to be among them, and the frozen-controller mutant to be caught (> 1e-5).

The engine ties the transcription to the PRODUCTION update (LadrunoSANISANDSasME.cpp) at
every replay: dualTangentStats replayMismatch must stay 0
(test_wp286_sasme_dual_tangent.py).
"""
import os
import re
import shutil
import subprocess

import pytest

from _cxx import cxx_runtime_flags

pytestmark = [pytest.mark.zone_a]

_HERE = os.path.dirname(os.path.abspath(__file__))
_ND = os.path.join(os.path.dirname(_HERE), "SRC", "material", "nD")
_CHECK = os.path.join(_HERE, "ladruno_sanisand_sasme_dual_check.cpp")
_KERNEL = os.path.join(_ND, "LadrunoSANISANDSasMEKernel.h")


def _gxx():
    for c in ("g++", "c++", "clang++"):
        if shutil.which(c):
            return shutil.which(c)
    pytest.skip("no C++ compiler")


def _build_and_run(tmp_path, src=_CHECK, inc=_ND):
    exe = str(tmp_path / "sasme_dual_check.exe")
    cmd = [_gxx(), "-O2", "-std=c++17", "-I", inc, src, "-o", exe] + cxx_runtime_flags()
    subprocess.run(cmd, check=True, capture_output=True, text=True)
    r = subprocess.run([exe], capture_output=True, text=True, timeout=900)
    return r.returncode, r.stdout


def _summary(out):
    line = [l for l in out.splitlines() if l.startswith("SUMMARY")][-1]
    return {k: float(v) for k, v in re.findall(r"(\w+)=([-+0-9.e]+)", line)}


def test_dual_matches_fd_of_the_sasme_update(tmp_path):
    rc, out = _build_and_run(tmp_path)
    s = _summary(out)
    assert rc == 0 and s["pass"] == 1, out[-3000:]
    assert s["checked"] >= 100 and s["worst"] < 1e-6 and s["bitfail"] == 0, s
    assert s["reseat"] > 0 and s["hfloor"] > 0 and s["reseat_live"] > 0, s


# BREAK THE GATE: a sabotaged kernel copy must fail the oracle.
# No re-seat-lanes mutant: on every path here alpha_in re-seats at the first substep
# (Tt = 0), copying the COMMITTED alpha, whose derivative is zero; dropping the lanes of
# that copy is an equivalent mutant (tried: START, stage-1 and substep-end re-seats, with
# and without the H floor -- all bit-identical). The re-seat states are still checked
# against FD above (reseat, and reseat_live with the H floor off, where h reads alpha_in).
_MUTANTS = {
    # the drift correction's step taken in value only
    "drift_lanes_dropped": ("                const T lam = f / den;",
                            "                const T lam = T(value(f / den));"),
    # the H floor's b0 derivative dropped
    "hfloor_lanes_dropped": ("            ev(EV_HFLOOR);\n            return b0 / eps;",
                             "            ev(EV_HFLOOR);\n            return T(value(b0) / eps);"),
}


@pytest.mark.parametrize("name", sorted(_MUTANTS))
def test_mutant_is_caught(tmp_path, name):
    old, new = _MUTANTS[name]
    with open(_KERNEL, encoding="utf-8") as fh:
        text = fh.read()
    assert text.count(old) == 1, f"{name}: anchor not found once in the kernel"
    d = tmp_path / "inc"
    d.mkdir()
    for f in os.listdir(_ND):
        if f.endswith(".h"):
            shutil.copy(os.path.join(_ND, f), d / f)
    (d / "LadrunoSANISANDSasMEKernel.h").write_text(text.replace(old, new), encoding="utf-8")
    rc, out = _build_and_run(tmp_path, inc=str(d))
    s = _summary(out)
    assert rc != 0 and s["worst"] > 1e-6, f"{name} survived: {s}"
