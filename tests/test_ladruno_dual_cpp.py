"""WP-277 (LadrunoDual hygiene): the dual-number primitive itself, checked WITHOUT
building OpenSees.

Compiles tests/ladruno_dual_check.cpp (header-only: SRC/utility/LadrunoDual.h) with g++
-O2 -std=c++17 -ffp-contract=off and asserts every gate it prints:

  P  every operator that existed before WP-277 equals a verbatim copy of the pre-WP-277
     header bit for bit, value and every lane (N = 1..30, nested, specials);
  R  the new primitives equal verbatim copies of the ad-hoc helpers they replace
     (BondSlip powT, RC sqrtKink, Concrete3D clampValueKeepDerivative, the HS check's
     test-local asin/acos);
  C  scalar compound assignment drops the v*0 lane term: x op= s equals the binary form
     for + - *, the value equals the pre-WP-277 x op= s, and a lane differs only as a
     signed zero or where the value, the scalar or the result's value is non-finite;
  V  every new function's value equals <math.h> bit for bit;
  D  every new function's lanes match a central difference;
  H  Dual<2, Dual<2>> Hessians match FD of the dual gradient; the nested/inner mixed
     operators equal their promoted forms;
  K  pow(0, 0), nested x^1 at 0, fabs(-0.0), NaN in fmax/fmin, sqrt_kink, set_value,
     self-aliasing (x op= x, x op= x.v, x op= x.d[k]).

Each leg has a break-the-gate mutant that its own comparison must catch.
"""
import os
import re
import shutil
import subprocess
import tempfile

import pytest

from _cxx import cxx_runtime_flags  # WP-199: static GCC runtime on Windows

pytestmark = [pytest.mark.zone_a, pytest.mark.t1]

_HERE = os.path.dirname(os.path.abspath(__file__))
_SRC = os.path.normpath(os.path.join(_HERE, "..", "SRC"))


@pytest.fixture(scope="module")
def out():
    gpp = shutil.which("g++") or shutil.which("c++") or shutil.which("clang++")
    if gpp is None:
        if os.environ.get("GITHUB_ACTIONS") == "true":
            pytest.fail("no C++ compiler on the CI runner: the WP-277 LadrunoDual gates cannot run")
        pytest.skip("no C++ compiler available")
    src = os.path.join(_HERE, "ladruno_dual_check.cpp")
    with tempfile.TemporaryDirectory() as td:
        exe = os.path.join(td, "ldc.exe")
        # -ffp-contract=off is LOAD-BEARING: legs P, R, C and V compare bits.
        cmd = [gpp, "-O2", "-std=c++17", "-ffp-contract=off", "-Wall", "-I", os.path.join(_SRC, "utility")]
        cc = subprocess.run(cmd + [src, "-o", exe, *cxx_runtime_flags()], stdin=subprocess.DEVNULL,
                            capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=900)
        assert cc.returncode == 0, f"g++ failed:\n{cc.stderr}"
        rr = subprocess.run([exe], stdin=subprocess.DEVNULL, capture_output=True, text=True,
                            encoding="utf-8", errors="replace", timeout=600)
    return rr.returncode, rr.stdout + rr.stderr


def _line(text, prefix):
    for ln in text.splitlines():
        if ln.startswith(prefix):
            return ln
    return None


def test_all_gates_pass(out):
    rc, text = out
    fails = [ln for ln in text.splitlines() if ln.startswith("FAIL")]
    assert rc == 0 and "RESULT: PASS" in text and not fails, "\n".join(fails) + "\n\n" + text
    m = re.search(r"\[checks\] (\d+) gates", text)
    assert m and int(m.group(1)) >= 24, text


def test_break_the_gate_legs_bite(out):
    _, text = out
    for leg in ("P", "R", "C", "V", "D", "H"):
        assert _line(text, "ok  : %s break-the-gate" % leg), "the %s mutant was not caught:\n%s" % (leg, text)


def test_pre_existing_operators_bit_identical(out):
    _, text = out
    ln = _line(text, "ok  : P pre-existing LadrunoDual operators")
    m = ln and re.search(r"\((\d+) results, (\d+) differ", ln)
    assert m and int(m.group(1)) >= 500000 and int(m.group(2)) == 0, text


def test_consolidated_helpers_bit_identical(out):
    _, text = out
    ln = _line(text, "ok  : R pow(Dual, Dual) = BondSlip powT")
    m = ln and re.search(r"\((\d+) results, (\d+) powT, (\d+) differ", ln)
    assert m and int(m.group(2)) > 3000 and int(m.group(3)) == 0, text


def test_compound_assignment_decision(out):
    _, text = out
    ln = _line(text, "ok  : C a lane differs from the pre-WP-277")
    m = ln and re.search(r"signed zero \((\d+)\) or with a non-finite operand \((\d+)\); otherwise (\d+)", ln)
    # the differences exist (the decision is visible) and are only of the documented kinds
    assert m and int(m.group(1)) > 0 and int(m.group(2)) > 0 and int(m.group(3)) == 0, text
    assert _line(text, "ok  : C x += s, x -= s, x *= s equal"), text
    assert _line(text, "ok  : C the value of x op= s equals"), text
    assert _line(text, "ok  : C nested"), text


def test_values_derivatives_hessians(out):
    _, text = out
    for prefix in ("ok  : V tan asin acos", "ok  : D every new function", "ok  : H Dual<2, Dual<2>> Hessian",
                   "ok  : H nested X op s"):
        assert _line(text, prefix), text


def test_kinks_and_specials(out):
    _, text = out
    for prefix in ("ok  : K pow(0, 0)", "ok  : K nested: pow(X, 0)", "ok  : K pow at x = 0, y > 0",
                   "ok  : K fabs(-0.0)", "ok  : K fmax/fmin", "ok  : K sqrt_kink", "ok  : K set_value",
                   "ok  : K self-aliasing"):
        assert _line(text, prefix), text
