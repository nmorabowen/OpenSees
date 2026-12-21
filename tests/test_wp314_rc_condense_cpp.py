"""WP-314 (#1410): the sigma_33 = 0 condensation of LadrunoRCConcrete under transverse shear (g++).

Compiles tests/_testbed/rc_condense_gpp.cpp against SRC/material/nD/LadrunoRCKernel.h: random option
sets and strain paths on the PlateFiber view (5 retained strains), by transverse-shear level and step
size. The secant loop converges only linearly there and gives up on solvable trials; the bracketed
rescue behind it must take them.

Asserts, over all cells:
  * a trial the loop converges is untouched BIT FOR BIT (eps_33, stress, tangent, history, count), and a
    refused trial leaves what the loop left;
  * no refusal at all on the default options; with -addonPlane spatial every refusal is a jump of
    sigma_33 (an independent bisection finds no root);
  * mode 3 (-dualTangent) takes the same eps_33 / stress / history as mode 0;
  * the condensed dual tangent at a rescued root equals a central FD of the condensed map;
  * the root is the one the loop would reach with 5000 iterations, except a handful of points where
    sigma_33(eps_33) has three roots;
  * break-the-gate: with the rescue disabled the sweep refuses trials, and with a bracket that grows too
    fast it lands on the far root.
"""
import os
import shutil
import subprocess
import tempfile

import pytest

from _cxx import cxx_runtime_flags  # WP-199: static GCC runtime on Windows

pytestmark = [pytest.mark.zone_a, pytest.mark.t1]

_HERE = os.path.dirname(os.path.abspath(__file__))
_SRC_ND = os.path.normpath(os.path.join(_HERE, "..", "SRC", "material", "nD"))
_SRC = os.path.join(_HERE, "_testbed", "rc_condense_gpp.cpp")
NCFG = 400

MUTANTS = {
    "no_rescue": ("    if (!converged)\n        converged = condenseSigma33Rescue(",
                  "    if (false)\n        converged = condenseSigma33Rescue("),
    "greedy_bracket": ("grow *= 1.25;", "grow *= 8.0;"),
}


def _run(name, ncfg, mutate=None):
    gpp = shutil.which("g++") or shutil.which("c++") or shutil.which("clang++")
    if gpp is None:
        pytest.skip("no C++ compiler available")
    with tempfile.TemporaryDirectory() as td:
        inc = ["-I", _SRC_ND]
        if mutate:
            with open(os.path.join(_SRC_ND, "LadrunoRCKernel.h"), encoding="utf-8") as fh:
                text = fh.read()
            assert text.count(mutate[0]) == 1, f"mutant {name}: anchor gone"
            with open(os.path.join(td, "LadrunoRCKernel.h"), "w", encoding="utf-8") as fh:
                fh.write(text.replace(*mutate))
            inc = ["-I", td] + inc
        exe = os.path.join(td, name + ".exe")
        cc = subprocess.run([gpp, "-O2", "-std=c++17", "-ffp-contract=off", *inc, _SRC, "-o", exe, *cxx_runtime_flags()],
                            stdin=subprocess.DEVNULL, capture_output=True, text=True)
        assert cc.returncode == 0, f"g++ failed:\n{cc.stderr}"
        rr = subprocess.run([exe, str(ncfg), "1"], stdin=subprocess.DEVNULL, capture_output=True, text=True)
        assert rr.returncode == 0, f"run failed:\n{rr.stderr}"
    cells = []
    for line in rr.stdout.splitlines():
        p = line.split()
        if p and p[0] == "CELL":
            cells.append({k: float(v) for k, v in zip(p[1::2], p[2::2])})
    assert len(cells) == 20, rr.stdout
    return cells


@pytest.fixture(scope="module")
def cells():
    return _run("ship", NCFG)


def _sum(cc, key):
    return sum(c[key] for c in cc)


def test_the_sweep_reaches_the_problem(cells):
    """Without transverse shear the secant step is exact and the loop never fails on the default options;
    with it the loop gives up on many trials."""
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
        if c["fam"] == 0:
            assert c["fail"] == 0, f"default options: a trial was refused: {c}"
        assert c["notJump"] == 0, f"a refused trial has a root next to the committed eps_33: {c}"
    assert _sum([c for c in cells if c["fam"] == 1], "fail") >= 20, "the spatial jump states were not reached"


def test_condensed_tangent_at_rescued_roots(cells):
    n, ok = _sum(cells, "fd"), _sum(cells, "fdOk")
    assert n >= 1000 and ok >= 0.99 * n, (ok, n)
    assert max(c["fdWorst"] for c in cells) <= 1e-3


def test_root_and_cost(cells):
    resc = _sum(cells, "loopFail") - _sum(cells, "fail")
    assert _sum(cells, "other") <= 5e-4 * resc, (_sum(cells, "other"), resc)
    assert max(c["evMean"] for c in cells) <= 30 and max(c["evMax"] for c in cells) <= 100
    assert max(c["span"] for c in cells) <= 0.05       # half of RC_RESCUE_SPAN


def test_mutant_without_rescue_refuses():
    cc = _run("no_rescue", 100, MUTANTS["no_rescue"])
    assert _sum([c for c in cc if c["fam"] == 0], "fail") > 100


def test_mutant_greedy_bracket_takes_the_far_root(cells):
    cc = _run("greedy_bracket", NCFG, MUTANTS["greedy_bracket"])
    resc = _sum(cc, "loopFail") - _sum(cc, "fail")
    assert _sum(cc, "other") > 5e-4 * resc, (_sum(cc, "other"), resc)
