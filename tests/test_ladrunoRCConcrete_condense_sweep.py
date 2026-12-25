"""LadrunoRCConcrete PlateFiber: random sweep of sigma_33 = 0 under transverse shear -- WP-316, #1410.

Random option sets and strain paths, 20 cells of (family, transverse shear, step size), against the kernel
header (tests/_testbed/rc_condense_sweep.cpp; g++). Written for WP-314 (PR #1411) and moved here when the
WP-316 fix was kept. It complements the targeted cases of test_ladrunoRCConcrete_condense.py.

  * a trial the secant loop converges is untouched bit for bit, and a refused one hands back the committed eps_33;
  * no refusal on the default options; with -addonPlane spatial every refusal is a jump of sigma_33 (an
    independent bisection finds no root);
  * -dualTangent takes the same eps_33, stress and history, and its condensed tangent equals a central FD;
  * the root is the one the loop would reach in 5000 iterations, except at a handful of points with three roots.

Three mutants must fail: no bracket at all, a bracket that starts from the committed eps_33, and one that
grows too fast. The last two pass over the near root.
"""
import os
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor

import pytest
from _cxx import cxx_runtime_flags  # WP-199: static GCC runtime on Windows

pytestmark = [pytest.mark.zone_a, pytest.mark.t1]

_HERE = os.path.dirname(os.path.abspath(__file__))
_SRC_ND = os.path.normpath(os.path.join(_HERE, "..", "SRC", "material", "nD"))
_SRC = os.path.join(_HERE, "_testbed", "rc_condense_sweep.cpp")
NCFG = 400
ROOT_CELLS = (3, 4, 8, 9)        # default options, transverse shear 0.3 and 1.0: 12,000 bracketed trials

MUTANTS = {
    "no_bracket": ("    if (!converged)\n        converged = condenseSigma33Bracket(",
                   "    if (false)\n        converged = condenseSigma33Bracket("),
    "from_committed": ("double a = std::isfinite(eps6[2]) ? eps6[2] : in.strain[2]", "double a = in.strain[2]"),
    "greedy_bracket": ("fa * fb > 0.0; ++k, h *= 2.0)", "fa * fb > 0.0; ++k, h *= 64.0)"),
}


def _sweep(tmp, name, which=range(20)):
    gpp = shutil.which("g++") or shutil.which("c++") or shutil.which("clang++")
    if gpp is None:
        pytest.skip("no C++ compiler available")
    inc = ["-I", _SRC_ND]
    if name in MUTANTS:
        with open(os.path.join(_SRC_ND, "LadrunoRCKernel.h"), encoding="utf-8") as fh:
            text = fh.read()
        assert text.count(MUTANTS[name][0]) == 1, f"mutant {name}: anchor gone"
        (tmp / "LadrunoRCKernel.h").write_text(text.replace(*MUTANTS[name]), encoding="utf-8")
        inc = ["-I", str(tmp), *inc]
    exe = str(tmp / "sweep.exe")
    cc = subprocess.run([gpp, "-O2", "-std=c++17", "-ffp-contract=off", *inc, _SRC, "-o", exe, *cxx_runtime_flags()],
                        stdin=subprocess.DEVNULL, capture_output=True, text=True, check=False)
    assert cc.returncode == 0, f"g++ failed:\n{cc.stderr}"

    def one(cell):
        rr = subprocess.run([exe, str(NCFG), "1", str(cell)], stdin=subprocess.DEVNULL, capture_output=True,
                            text=True, check=False, timeout=600)
        p = rr.stdout.split()
        assert rr.returncode == 0 and p[:1] == ["CELL"], f"cell {cell} failed:\n{rr.stdout}\n{rr.stderr}"
        return {k: float(v) for k, v in zip(p[1::2], p[2::2])}

    with ThreadPoolExecutor(4) as pool:                              # the cells are independent processes
        return list(pool.map(one, which))


@pytest.fixture(scope="module")
def cells(tmp_path_factory):
    return _sweep(tmp_path_factory.mktemp("ship"), "ship")


def _sum(cc, key):
    return sum(c[key] for c in cc)


def _far_roots(cc):
    """Bracketed roots that are not the loop's own, and how many are tolerated (1 in 2000)."""
    return _sum(cc, "other"), 5.0e-4 * (_sum(cc, "loopFail") - _sum(cc, "fail"))


def test_the_sweep_reaches_the_problem(cells):
    """Without transverse shear the secant step is exact and the loop alone never fails on the default
    options; with it the loop gives up on many trials."""
    default = [c for c in cells if c["fam"] == 0]
    assert _sum([c for c in default if c["ts"] == 0.0], "loopFail") == 0
    assert _sum([c for c in default if c["ts"] >= 0.3], "loopFail") >= 5000
    assert _sum(cells, "trials") >= 100000


def test_what_the_loop_converges_is_bit_identical(cells):
    for c in cells:
        assert c["moved"] == 0, c
        assert c["mode"] == 0, f"mode 3 left mode 0's path: {c}"


def test_solvable_trials_are_not_refused(cells):
    for c in cells:
        assert c["resid"] == 0, c
        assert c["notJump"] == 0, f"a refused trial has a root next to the committed eps_33: {c}"
        if c["fam"] == 0:
            assert c["fail"] == 0, f"default options: a trial was refused: {c}"
    assert _sum([c for c in cells if c["fam"] == 1], "fail") >= 20, "the spatial jumps were not reached"


def test_condensed_tangent_at_bracketed_roots(cells):
    n, ok = _sum(cells, "fd"), _sum(cells, "fdOk")
    assert n >= 1000 and ok >= 0.99 * n, (ok, n)
    assert max(c["fdWorst"] for c in cells) <= 1.0e-3


def test_root_and_cost(cells):
    other, allowed = _far_roots(cells)
    assert other <= allowed, (other, allowed)
    assert max(c["evMean"] for c in cells) <= 30 and max(c["evMax"] for c in cells) <= 160
    assert max(c["span"] for c in cells) <= 0.05


def test_mutant_without_the_bracket_refuses(tmp_path):
    assert _sum(_sweep(tmp_path, "no_bracket", ROOT_CELLS), "fail") > 100


@pytest.mark.parametrize("name", ["from_committed", "greedy_bracket"])
def test_mutant_takes_the_far_root(tmp_path, name):
    other, allowed = _far_roots(_sweep(tmp_path, name, ROOT_CELLS))
    assert other > allowed, (other, allowed)
