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
