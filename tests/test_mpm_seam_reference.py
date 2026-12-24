"""WP-232n: the checks of the seam's oracle, decks and gate evaluators that need no OpenSees.

An evaluator that cannot fail is worth nothing, so each is shown a record it must pass and one,
broken in the way its mutant or its review finding describes, that it must fail.
"""
from __future__ import annotations

import copy
import sys
from pathlib import Path

import pytest

pytest.importorskip("numpy")
sys.path.insert(0, str(Path(__file__).resolve().parent))
import mpm_seam_decks as D  # noqa: E402
import mpm_seam_mutants as M  # noqa: E402
import mpm_seam_reference as R  # noqa: E402

pytestmark = pytest.mark.zone_a


def test_oracle_selftest():
    """§8's worked examples, the N0 cases, the coupled strip, and each broken carry rule."""
    assert R.selftest(verbose=True) == 0


def _tie(fe, t, ids=(1,), ndm=2, s=(0.0,) * 3):
    rows = [v for i in ids for v in (1000.0 + i, float(i), *[1.0 / len(ids)] * ndm)]
    return [float(fe), 900.0 + fe, 2.0, float(len(ids)), 1.0e3, *s, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, *t, *rows]


def _tally(fe, grid):
    return [1.0, 1.0, 2.0, 0.0, 0.0, 0.0, *fe, *grid] + [0.0] * 7


def test_n6_clause1_sees_a_one_sided_tie():
    f = [3.0, -5.0, 0.0]
    st = {"seam": _tally(f, [-3.0, 5.0, 0.0]), "ties": _tie(1, f)}
    rec = {"steps": [st], "meta": {"ndm": 2}}
    assert D.n6_clause1(rec)["gate"] is True
    assert D.n6_clause1({**rec, "steps": [{**st, "seam": _tally(f, [0.0] * 3)}]})["gate"] is False
    # a folded face takes a share of its own component only
    fold = {**rec, "steps": [{**st, "seam": _tally(f, [-2.0, 5.0, 0.0])}]}
    assert D.n6_clause1(fold)["gate"] is False
    assert D.n6_clause1({**fold, "meta": {"ndm": 2, "folded": {"nodes": 1, "comps": [0]}}})["gate"] is True


def test_n6_clause1_lists_a_step_whose_sum_is_round_off():
    big = _tie(1, [1.0e6, 0.0, 0.0]) + _tie(2, [-1.0e6, 0.0, 0.0])
    rec = {"steps": [{"seam": _tally([1e-10, 0.0, 0.0], [2e-10, 0.0, 0.0]), "ties": big}], "meta": {"ndm": 2}}
    e = D.n6_clause1(rec)
    assert e["gate"] is None and len(e["degenerate"]) == 1
    rec["steps"][0]["seam"] = _tally([1.0, 0.0, 0.0], [0.0, 0.0, 0.0])       # a real sum is never excused
    assert D.n6_clause1(rec)["gate"] is False


def test_n6_clause2_needs_the_footing_weight():
    rec = {"meta": {"g": 10.0, "W_fe": 7.0},
           "end": {"m": [50.0, 50.0], "R_ymin": [0.0, 1007.0, 9.0], "R_fe": [0.0, 0.0]}}
    assert D.n6_clause2(rec)["gate"] is True
    rec["end"]["R_ymin"][1] = 1000.0
    assert D.n6_clause2(rec)["gate"] is False


def _n4(h, s_end, drift=0.0):
    u = [s_end * k / 5 for k in range(1, 6)] + [s_end + drift] * 5
    return {"steps": [{"u00": [-v]} for v in u], "meta": {"h": h}}


def test_n4_band_and_trend():
    fe = {0.03125: {"end": {"u00": [-1.0]}}, 0.015625: {"end": {"u00": [-1.001]}}}
    ok = D.n4_eval({0.5: _n4(0.5, 0.94), 0.25: _n4(0.25, 0.97), 0.125: _n4(0.125, 0.98)}, fe)
    assert ok["gate"] is True and abs(ok["ref_B64_to_B128"] - 1e-3) < 1e-12
    assert D.n4_eval({0.5: _n4(0.5, 0.94), 0.25: _n4(0.25, 0.99), 0.125: _n4(0.125, 0.98)}, fe)["gate"] is False
    assert D.n4_eval({0.5: _n4(0.5, 0.8), 0.25: _n4(0.25, 0.9), 0.125: _n4(0.125, 0.94)}, fe)["gate"] is False
    assert D.n4_eval({0.5: _n4(0.5, 0.94)}, fe)["gate"] is None
    assert D.n4_eval({0.5: _n4(0.5, 1.0, 0.01)}, fe)["hold_drift"][0.5] == pytest.approx(0.01)


def _n7():
    v, steps = [0.065, 0.034], []
    for k in range(1, D.N7["steps"] + 1):
        ids = (k // 9 + 1,)
        steps.append({"seam": _tally([0.0] * 3, [0.0] * 3), "ties": _tie(1, [0.0] * 3, ids), "sig": [1e-9] * 3,
                      "u": [k * v[0], k * v[1]], "q1": [0.0] * 3})
    return {"steps": steps, "meta": {"ndm": 2, "h": 0.5, "v": v, "E": 1.0e5, "quads": [1], "beams": []}}


def test_n7_every_condition_can_fail():
    good = _n7()
    assert D.n7_eval(good)["gate"] is True
    for path, val in ((("u", 0), 1e-9), (("sig", 0), 2e-3), (("q1", 1), 2e-3), (("seam", 12), 1e-10),
                      (("seam", 14), 1e-10)):
        bad = copy.deepcopy(good)
        bad["steps"][7][path[0]][path[1]] += val
        assert D.n7_eval(bad)["gate"] is False, path
    still = copy.deepcopy(good)
    for st in still["steps"]:
        st["ties"] = _tie(1, [0.0] * 3, (1,))
    assert D.n7_eval(still)["gate"] is False                 # no crossing: the deck tested nothing
    assert D.n7_eval({**good, "steps": good["steps"][:20]})["gate"] is False


def _n8(scale=1.0, n=77):
    steps = [{"time": [float(k)], "u": [-1e-4 * k], "seam": _tally([0.0] * 3, [0.0] * 3)} for k in range(1, 11)]
    for j in range(1, n + 1):
        s = 0.002 * j
        q = scale * 100.0 * s ** 0.5
        steps.append({"time": [10.0 + q], "u": [-1e-3 - s], "seam": _tally([0.0, -q, 0.0], [0.0, q, 0.0])})
    return {"steps": steps, "meta": {"half_B": 1.0}}


def test_n8_points_are_the_registered_ones():
    assert D.N8["points"] == (0.05, 0.10, 0.15)
    ref = {"curve": D.n8_curve(_n8())}
    e = D.n8_eval(_n8(1.09), ref)
    assert e["gate"] is True and [p["s"] for p in e["points"]] == [0.05, 0.10, 0.15]
    assert e["q_tie_vs_lambda"] < 1e-12
    assert D.n8_eval(_n8(1.11), ref)["gate"] is False
    assert D.n8_eval(_n8(1.0, 60), ref)["gate"] is False                       # stopped before 0.15 m
    short = D.n8_eval(_n8(), {"curve": ref["curve"][:60]})                     # the reference stopped
    assert short["points"][2]["verdict"] == "no reference" and short["gate"] is None


def test_n13_is_judged_tie_by_tie():
    sig = [1.0, 2.0, 3.0]
    rec = {"snapshot_before": {"sig": sig}, "steps": [{"sig": sig}], "meta": {"ndm": 2, "W_soil": 100.0},
           "end": {"ties": _tie(1, [1e-9, 0.0, 0.0])}}
    assert D.n13_eval(rec, rec)["gate"] is True
    # opposite forces: their sum is zero, each is far above the band
    two = {**rec, "end": {"ties": _tie(1, [5.0, 0.0, 0.0]) + _tie(2, [-5.0, 0.0, 0.0])}}
    assert D.n13_eval(two, rec)["gate"] is False
    moved = {**rec, "steps": [{"sig": [1.0, 2.0, 3.0 + 1e-9]}]}
    assert D.n13_eval(moved, rec)["gate"] is False
    e = D.n13_eval(moved, moved)                             # the control moves too: ill-posed
    assert e["gate"] is None and e["ill_posed"]


def test_n3_pulse_needs_a_decreasing_ratio():
    def rec(h, r):
        E, c = 100.0, 10.0
        one = {"x": [5.0, 1.0], "m": [1.0]}
        start = {**one, "v": [-1.0, 0.0], "sig": [E / c, 0.0, 0.0]}           # all right-going
        return {"start": start, "end": {**one, "v": [r ** 0.5, 0.0], "sig": [E / c * r ** 0.5, 0.0, 0.0]},
                "meta": {"c": c, "E": E}}
    assert D.n3_pulse_eval({h: rec(h, r) for h, r in ((1.0, 0.2), (0.5, 0.1), (0.25, 0.04))})["gate"] is True
    assert D.n3_pulse_eval({h: rec(h, r) for h, r in ((1.0, 0.03), (0.5, 0.04), (0.25, 0.04))})["gate"] is False
    assert D.n3_pulse_eval({h: rec(h, r) for h, r in ((1.0, 0.2), (0.5, 0.1), (0.25, 0.06))})["gate"] is False


def test_a_stopped_run_is_a_miss_with_its_reason(tmp_path):
    """Whatever it recorded: its last state belongs to another time. The reference side too."""
    stop = {**_n7(), "name": "a run", "end": {}, "stopped": "the solver gave up"}
    fe = {0.03125: {"end": {"u00": [-1.0]}}}
    for f, recs in ((D.n2_eval, [stop]), (D.n3_period, [stop]), (D.n3_pulse_eval, [{1.0: stop}]),
                    (D.n4_eval, [{0.5: stop}, fe]), (D.n4_eval, [{0.5: _n4(0.5, 1.0)}, {0.03125: stop}]),
                    (D.n5_eval, [{}, stop, 0.05, 0.10]), (D.n6_clause2, [stop]), (D.n7_eval, [stop]),
                    (D.n13_eval, [{}, stop]), (D.n13_squeeze, [stop]), (D.same_after, [_n7(), stop])):
        for steps in (stop["steps"], []):
            stop["steps"] = steps
            e = f(*recs)
            assert e == {"stopped": f"a run after {len(steps)} step(s): the solver gave up", "gate": False}, f
        stop["steps"] = _n7()["steps"]
    # N8 has points: one the run did not reach is a miss, and the reason is on the row
    ref = {"curve": D.n8_curve(_n8())}
    for n, gate in ((77, True), (74, False)):
        e = D.n8_eval({**_n8(1.0, n), "stopped": "the ladder"}, ref)
        assert e["gate"] is gate and e["stopped"] == "the ladder"
    e = D.n8_eval({"steps": _n8()["steps"][:4], "meta": {"half_B": 1.0}, "stopped": "the ladder"}, ref)
    assert e["gate"] is False and D.n8_eval(_n8(), {"curve": []})["gate"] is None
    # N6's identity holds step by step, so it is judged on what ran, and on nothing it says nothing
    assert D.n6_clause1({"steps": [], "meta": {"ndm": 2}, "stopped": "x"})["gate"] is None


def test_the_reason_is_the_engine_s_own(capsys):
    def step():
        print("after: 25 iterations  current Norm: 4e-11 (max: 1e-14, ...)", file=sys.stderr)
        print("ERROR mpm analyze -- the step at t = 0 failed after 4 cut(s)", file=sys.stderr)
        raise ValueError("See stderr output")
    with pytest.raises(RuntimeError) as exc:
        D._heard(step)
    assert str(exc.value) == ("after: 25 iterations  current Norm: 4e-11 (max: 1e-14, ...); "
                              "ERROR mpm analyze -- the step at t = 0 failed after 4 cut(s)")
    assert "4 cut(s)" in capsys.readouterr().err              # and the log still has it all


def test_records_of_another_build_or_deck_are_not_reused(tmp_path):
    class Ops:
        head = "abc"
        ladrunoBuild = staticmethod(lambda: Ops.head)
        ladrunoMutation = staticmethod(lambda: "none")
    runs = D.Runs(str(tmp_path), Ops)
    ran = []

    def get(digest, **more):
        return runs.cached("r", lambda: ran.append(1) or {"build": D.build_id(Ops), **more}, digest)
    get("d1"), get("d1")
    assert len(ran) == 1
    get("d2")                                                  # the deck was amended
    assert len(ran) == 2
    old = tmp_path / "r.json"                                  # a record from before the digest
    old.write_text('{"build": "abc none"}')
    assert "deck" not in get("d2") and len(ran) == 2
    old.write_text('{"build": "abc none", "stopped": "x"}')
    get("d2")
    assert len(ran) == 3
    Ops.head, runs = "def", D.Runs(str(tmp_path), Ops)
    get("d2")
    assert len(ran) == 4


def test_n0_admits_the_round_off_floor_only_with_k_auto():
    exp = R.bar_newton(nsteps=2)[1]                            # -k auto, max|u| 0.23, g 1.8e-5
    eps_u = 2.220446049250313e-16 * max(abs(v) for u in exp["fe_disp"] for v in u)
    for size, auto, good in ((3.0, True, True), (3.0, False, False), (5.0, True, False)):
        got = copy.deepcopy(exp)
        got["g_conv"][0] += size * eps_u
        assert (R.state_check(got, exp, exp["K"], auto=auto) == []) is good, (size, auto)


def test_n10_ignores_labels_only():
    a = {"steps": [{"ties": _tie(1, [1.0, 0.0, 0.0]), "u": [0.1]}] * 2, "end": {}, "meta": {"ndm": 2}}
    b = copy.deepcopy(a)
    b["restart_at"] = 1
    b["steps"][1]["ties"][1] += 5.0                          # another element tag
    assert D.same_after(a, b)["gate"] is True
    b["steps"][1]["u"] = [0.1 + 1e-16 * 2]
    assert D.same_after(a, b)["gate"] is False


@pytest.mark.parametrize("name", sorted(D.REGISTRY))
def test_every_deck_builds(name):
    fn, params = D.REGISTRY[name]
    d = fn(**{k: v[0] for k, v in params.items()})
    assert d["model"] and d["stages"] and d["gate"] == D.REGISTRY_GATES[name]
    if name not in ("n8_seam", "carry_3d"):
        assert "mpm analyze" in D.tcl_deck(d) or name.endswith("_fe") or name == "n3_fe_freq"


def test_the_mutant_table_names_real_tests():
    src = (Path(__file__).resolve().parent / "test_ladruno_mpm_seam.py").read_text(encoding="utf-8")
    assert sorted(M.MUTANTS) == ["SEAMBORNREF", "SEAMNOG0", "SEAMONESIDE", "SEAMRAWS"]
    for slug, row in M.MUTANTS.items():
        for node in row["red"] + row["green"]:
            assert f"def {node.split('[')[0]}(" in src, (slug, node)
