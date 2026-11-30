"""WP-274 gate 4: the exact-first / robust-fallback recipe (Ladruno_scripts/tangent_fallback.{py,tcl}).

  * no failure: the recipe is the plain exact run, bit for bit (its switches are no-ops);
  * the reverse demo (robust fails, exact passes): the WP-269 LadrunoUP bending column at
    maxit 5 -- v2.0 needs 5-9 iterations per step, consistent <= 4 -- the pure robust run
    fails, a robust-first recipe completes by falling back to exact, on the exact curve;
  * exact fails, robust passes: searched on the M1 SANISAND cyclic cube at strict tolerances
    (research 07's candidate). Skipped, with the reason, when no setting on this build makes the
    exact run fail where the robust one passes;
  * every retry failing raises TangentFallbackError, and the targets end on exact;
  * the Tcl twin, on OpenSees.exe (skipped without it): the proc, the classic-Tcl setParameter
    refusal, and contactTangent registered.

tests/_testbed/tangent_fallback_demo.py prints the fallbacks, iterations and wall time of each
variant (the design's report); run it on the WP-274 build.
"""
import os
import subprocess
import sys
from pathlib import Path

import pytest

from _testbed import ops
import test_wp274_runtime_tangent_switch as t

pytestmark = [pytest.mark.zone_a]

_HERE = Path(__file__).resolve().parent
_ROOT = _HERE.parent
sys.path.insert(0, str(_ROOT / "Ladruno_scripts"))
sys.path.insert(0, str(_HERE / "_testbed"))
from tangent_fallback import TangentFallbackError, analyze_with_tangent_fallback  # noqa: E402
import tangent_fallback_demo as demo  # noqa: E402

UP_TARGETS = [("ele", list(range(1, 7)), "corotTangent")]


def test_recipe_without_failure_is_the_exact_run():
    ref = t._run("brick_corot", True)
    t._brick_build(True)
    got = []
    for _ in range(8):
        assert analyze_with_tangent_fallback(1, None, [("all", "corotTangent")], ops=ops) == 0
        got.append(t._col_snap())
    assert got == ref


def _tip(n_steps, build):
    build()
    for _ in range(n_steps):
        if ops.analyze(1, 0.05) != 0:
            return None
    return ops.nodeDisp(t._COL["tip"], 1)


def test_reverse_demo_robust_first_falls_back_to_exact():
    assert _tip(6, lambda: t._up_build(False, maxit=5)) is None, \
        "VACUOUS: the robust (v2.0) column passes at maxit 5"
    ref = _tip(6, lambda: t._up_build(True, maxit=5))
    assert ref is not None, "the exact column must pass at maxit 5"
    t._up_build(False, maxit=5)
    log = []
    n = analyze_with_tangent_fallback(6, 0.05, UP_TARGETS, robust=1, exact=0, ops=ops, log=log)
    assert n >= 1 and len(log) == n, (n, log)
    assert list(ops.eleResponse(1, "tangentMode")) == [0.0], "robust-first must end on its 'exact' (0)"
    tip = ops.nodeDisp(t._COL["tip"], 1)
    assert abs(tip - ref) <= 1.0e-6 * abs(ref), (tip, ref)
    # the recommended direction never falls back on this deck
    t._up_build(False, maxit=5)
    assert analyze_with_tangent_fallback(6, 0.05, UP_TARGETS, ops=ops) == 0


def test_every_retry_failing_raises_and_ends_on_exact():
    t._up_build(False, maxit=1)
    with pytest.raises(TangentFallbackError) as ei:
        analyze_with_tangent_fallback(6, 0.05, UP_TARGETS, maxRetry=2, ops=ops)
    assert ei.value.fallbacks == 2 and ei.value.step == 0
    assert list(ops.eleResponse(1, "tangentMode")) == [1.0]


def test_cutback_retries_in_substeps():
    """maxRetry 2 with cutback 2: the second retry runs 4 sub-steps of dt/4."""
    t._up_build(False, maxit=1)
    with pytest.raises(TangentFallbackError):
        analyze_with_tangent_fallback(1, 0.05, UP_TARGETS, maxRetry=2, cutback=2, ops=ops)
    with pytest.raises(ValueError):
        analyze_with_tangent_fallback(1, None, UP_TARGETS, cutback=2, ops=ops)   # static: needs set_increment


@pytest.mark.parametrize("tol_rel,tolr", [(1.0e-6, 1.0e-8), (1.0e-7, 1.0e-10)])
def test_exact_fails_robust_passes_demo(tol_rel, tolr):
    deck = dict(build=lambda ex: demo._sanisand_strict(ex, tol_rel, tolr), blocks=demo.SAN_CYC,
                dt=None, targets=[("ele", [1], "dualTangent")])
    ex = demo.run_variant(deck, "exact")
    rb = demo.run_variant(deck, "robust")
    print(f"\nsanisand_cyc tol {tol_rel:g} TolR {tolr:g}: exact {ex}, robust {rb}")
    if ex["stopped"] is None:
        pytest.skip("the exact run completes every step at this setting (no exact failure)")
    if rb["steps"] <= ex["steps"]:
        pytest.skip(f"the robust run fails no later than the exact one (step {rb['steps']} vs "
                    f"{ex['steps']}): not an exact-fails / robust-passes setting")
    rec = demo.run_variant(deck, "exact-first")
    print(f"recipe exact-first: {rec}")
    assert rec["fallbacks"] >= 1
    assert rec["steps"] > ex["steps"], "the recipe did not get past the exact run's failure"


# ------------------------------------------------------------------ the Tcl twin
def _find_exe():
    exe = os.environ.get("LADRUNO_TCL_EXE")
    if exe:
        return exe if Path(exe).exists() else None
    name = "OpenSees.exe" if os.name == "nt" else "OpenSees"
    for cand in (_ROOT / "dist" / "bin" / name, _ROOT / "build" / "Release" / name):
        if cand.exists():
            return str(cand)
    return None


TCL_EXE = _find_exe()

_TCL_DECK = r"""
source {helper}
model basic -ndm 3 -ndf 3
set t 1
for {{set k 0}} {{$k <= 6}} {{incr k}} {{
  foreach xy {{{{0 0}} {{1 0}} {{1 1}} {{0 1}}}} {{
    node $t [lindex $xy 0] [lindex $xy 1] $k
    incr t
  }}
}}
nDMaterial ElasticIsotropic 1 200.0 0.3
for {{set k 0}} {{$k < 6}} {{incr k}} {{
  set b [expr {{4*$k + 1}}]
  element LadrunoBrick [expr {{$k+1}}] $b [expr {{$b+1}}] [expr {{$b+2}}] [expr {{$b+3}}] \
      [expr {{$b+4}}] [expr {{$b+5}}] [expr {{$b+6}}] [expr {{$b+7}}] 1 -geom corot
}}
foreach n {{1 2 3 4}} {{ fix $n 1 1 1 }}
timeSeries Linear 1
pattern Plain 1 1 {{ foreach n {{25 26 27 28}} {{ load $n 0.25 0.0 0.0 }} }}
constraints Transformation
numberer RCM
system UmfPack
test NormUnbalance 1.0e-8 50 0
algorithm Newton
integrator DisplacementControl 25 1 0.375
analysis Static
puts "RES-refused [catch {{setParameter -val 2 -ele 1 corotTangent}}]"
puts "RES-mode [eleResponse 1 tangentMode]"
puts "RES-fallbacks [analyze_with_tangent_fallback 8 {{}} {{{{all corotTangent}}}}]"
puts "RES-after [eleResponse 1 tangentMode]"
puts "RES-contactTangent [llength [info commands contactTangent]]"
puts "RES-tip [nodeDisp 25 1]"
"""


@pytest.mark.skipif(TCL_EXE is None, reason="classic OpenSees exe not found (build it, or set LADRUNO_TCL_EXE)")
def test_tcl_helper_on_classic_tcl(tmp_path):
    deck = tmp_path / "wp274.tcl"
    helper = (_ROOT / "Ladruno_scripts" / "tangent_fallback.tcl").as_posix()
    deck.write_text(_TCL_DECK.format(helper=helper), encoding="utf-8")
    p = subprocess.run([TCL_EXE, str(deck)], capture_output=True, text=True, timeout=300,
                       stdin=subprocess.DEVNULL, encoding="utf-8", errors="replace")
    out = p.stdout + p.stderr
    res = {ln.split()[0]: ln.split()[1:] for ln in out.splitlines() if ln.startswith("RES-")}
    assert res.get("RES-refused") == ["1"], out[-3000:]          # classic setParameter surfaces it
    assert float(res["RES-mode"][0]) == 0.0
    assert res["RES-fallbacks"] == ["0"], out[-3000:]
    assert float(res["RES-after"][0]) == 1.0
    assert res["RES-contactTangent"] == ["1"]
    assert abs(float(res["RES-tip"][0]) - 3.0) < 1e-9
