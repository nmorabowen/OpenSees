"""WP-1741 -- the searches of SRC/material/nD/LadrunoStressFreeStrain.h without OpenSees.

`wp1741_search_check.cpp` runs them on laws whose zeros are known: single cases, 200000 random polygons for the search
with one strain across, and 80000 laws that soften for the one with three. It fails where a layer counts as closed with
stress across, at a strain that is not the one of its state, or between two strains where the stress falls. Parts without
a case here: the steps that grow in the search with three (test_wp1741_layer_closure.py has one), the least ratio of I2 to I1
in rising3(), and `steep` and the first step of a turn in solve(), which save evaluations.
Skipped without a C++ compiler.
"""
import os
import shutil
import subprocess

import pytest
from _cxx import cxx_runtime_flags  # WP-199: static GCC runtime on Windows

_HERE = os.path.dirname(os.path.abspath(__file__))
_SRC = os.path.normpath(os.path.join(_HERE, "..", "SRC"))


@pytest.mark.zone_a
def test_the_search_on_laws_with_known_zeros(tmp_path):
    gpp = shutil.which("g++") or shutil.which("c++") or shutil.which("clang++")
    if gpp is None:
        pytest.skip("no C++ compiler available")
    exe = str(tmp_path / "wp1741_search_check.exe")
    include = [x for part in (("material", "nD"), (), ("handler",), ("actor", "actor"), ("utility",))
               for x in ("-I", os.path.join(_SRC, *part))]
    cc = subprocess.run([gpp, "-O2", "-std=c++17", *include, os.path.join(_HERE, "wp1741_search_check.cpp"), "-o", exe,
                         *cxx_runtime_flags()],
                        stdin=subprocess.DEVNULL, capture_output=True, text=True, encoding="utf-8", errors="replace")
    assert cc.returncode == 0, f"g++ failed:\n{cc.stderr}"
    rr = subprocess.run([exe], stdin=subprocess.DEVNULL, capture_output=True, text=True, encoding="utf-8", errors="replace")
    print(rr.stdout)
    assert rr.returncode == 0 and "RESULT: PASS" in rr.stdout, f"{rr.stdout}\n{rr.stderr}"
