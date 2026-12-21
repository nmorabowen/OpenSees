"""Pure-Python unit tests for WP-260w0 `summarize.py` sanity & brief §6 gates.

Run:  py -3.12 -m pytest Ladruno_scripts/wp260_profiles/test_summarize_gates.py -v
"""
from __future__ import annotations

import copy
import json
import subprocess
import sys
from pathlib import Path

from typing import List, Optional

HERE = Path(__file__).resolve().parent
SUMMARIZE = HERE / "summarize.py"
SMOKE_SNAP = HERE / "results" / "smoke_7e91aaf1c"
QUIET_SNAP = HERE / "results" / "smoke_quiet2x3x3_7e91aaf1c"


def _run_summarize(snap_dir: Path, out_md: Path, extra_args: Optional[List[str]] = None) -> str:
    cmd = [sys.executable, str(SUMMARIZE), "--from-json", str(snap_dir), "--out-results", str(out_md)]
    if extra_args:
        cmd.extend(extra_args)
    cp = subprocess.run(cmd, capture_output=True, text=True, check=True)
    assert cp.returncode == 0
    return out_md.read_text(encoding="utf-8")


def _make_mutated_snap(tmp_path: Path, src: Path, mutate_fn) -> Path:
    dst = tmp_path / "snap"
    dst.mkdir(parents=True, exist_ok=True)
    m = json.loads((src / "manifest.json").read_text(encoding="utf-8"))
    t = json.loads((src / "trees.json").read_text(encoding="utf-8"))
    mutate_fn(m, t)
    (dst / "manifest.json").write_text(json.dumps(m), encoding="utf-8")
    (dst / "trees.json").write_text(json.dumps(t), encoding="utf-8")
    return dst


def _make_clean_snap(tmp_path: Path, src: Path, mutate_fn=None) -> Path:
    def wrap(m, t):
        for r in m["records"]:
            r["cpu_load_before_pct"] = 2.0
            r["cpu_load_after_pct"] = 2.0
            r["cpu_load_during_ext_pct"] = 1.0
        if mutate_fn is not None:
            mutate_fn(m, t)

    return _make_mutated_snap(tmp_path, src, wrap)


def test_committed_noisy_snapshots_refused_at_default_max_load(tmp_path):
    txt_smoke = _run_summarize(SMOKE_SNAP, tmp_path / "smoke_def.md")
    assert "Host CPU load gate (`--max-load`):" in txt_smoke and "`<= 10.0%`" in txt_smoke
    assert "`max_load`" in txt_smoke
    assert "cpu_load_before=" in txt_smoke and ">10.0%" in txt_smoke
    assert "| NO |" in txt_smoke and "| YES |" not in txt_smoke

    txt_q = _run_summarize(QUIET_SNAP, tmp_path / "quiet_def.md")
    assert "`<= 10.0%`" in txt_q
    assert "cpu_load_before=" in txt_q and ">10.0%" in txt_q
    assert "| `d1b_brick_concrete3d[smoke]` |" in txt_q and "| NO |" in txt_q
    assert "| `d3a_explicit_cdl_cpml[smoke]` |" in txt_q and "| YES |" not in txt_q


def test_reproduces_committed_smoke_and_quiet_snapshots_accounting(tmp_path):
    txt_smoke = _run_summarize(SMOKE_SNAP, tmp_path / "smoke.md", ["--max-load", "100"])
    assert "| `d1b_brick_concrete3d[smoke]` |" in txt_smoke
    assert "`d2_cpml_wave[smoke]`: " in txt_smoke and "one-off `Linear -factorOnce`" in txt_smoke
    assert "upd_constr" in txt_smoke
    assert "| `d4_mpm_modeA[smoke]` |" in txt_smoke and "| NO |" in txt_smoke

    txt_q = _run_summarize(QUIET_SNAP, tmp_path / "quiet.md", ["--max-load", "100"])
    assert "| `d1b_brick_concrete3d[smoke]` |" in txt_q and "| YES |" in txt_q
    assert "| `d3a_explicit_cdl_cpml[smoke]` |" in txt_q and "| YES |" in txt_q
    assert "NOT RANKABLE" not in txt_q


def test_clean_record_passes_and_high_load_before_refused(tmp_path):
    clean = _make_clean_snap(tmp_path / "clean", QUIET_SNAP)
    txt_ok = _run_summarize(clean, tmp_path / "ok.md")
    assert "| `d1b_brick_concrete3d[smoke]` |" in txt_ok and "| YES |" in txt_ok
    assert "| `d3a_explicit_cdl_cpml[smoke]` |" in txt_ok and "| NO |" not in txt_ok
    assert "NOT RANKABLE" not in txt_ok

    def mut_hi(m, _t):
        for r in m["records"]:
            if r["deck"] == "d1b_brick_concrete3d" and r["mode"] == "1t_coarse":
                r["cpu_load_before_pct"] = 12.5
                break

    bad = _make_clean_snap(tmp_path / "bad_before", QUIET_SNAP, mut_hi)
    txt_bad = _run_summarize(bad, tmp_path / "bad_before.md")
    assert "cpu_load_before=12.5%>10.0%" in txt_bad
    assert "| `d1b_brick_concrete3d[smoke]` |" in txt_bad and "12.5%" in txt_bad


def test_refuses_high_load_after(tmp_path):
    def mut(m, _t):
        for r in m["records"]:
            if r["deck"] == "d3a_explicit_cdl_cpml" and r["mode"] == "nt_coarse":
                r["cpu_load_after_pct"] = 14.2
                break

    snap = _make_clean_snap(tmp_path, QUIET_SNAP, mut)
    txt = _run_summarize(snap, tmp_path / "out.md")
    assert "cpu_load_after=14.2%>10.0%" in txt
    assert "| `d3a_explicit_cdl_cpml[smoke]` |" in txt and "14.2%" in txt


def test_refuses_high_load_during_ext(tmp_path):
    def mut(m, _t):
        for r in m["records"]:
            if r["deck"] == "d1b_brick_concrete3d" and r["mode"] == "1t_deep":
                r["cpu_load_during_ext_pct"] = 11.4
                break

    snap = _make_clean_snap(tmp_path, QUIET_SNAP, mut)
    txt = _run_summarize(snap, tmp_path / "out.md")
    assert "cpu_load_during_ext=11.4%>10.0%" in txt


def test_custom_max_load_flag(tmp_path):
    def mut(m, _t):
        for r in m["records"]:
            if r["deck"] == "d1b_brick_concrete3d" and r["mode"] == "1t_coarse":
                r["cpu_load_before_pct"] = 6.5
                break

    snap = _make_clean_snap(tmp_path, QUIET_SNAP, mut)
    txt_pass = _run_summarize(snap, tmp_path / "pass.md")
    assert "NOT RANKABLE" not in txt_pass

    txt_fail = _run_summarize(snap, tmp_path / "fail.md", ["--max-load", "5.0"])
    assert "`<= 5.0%`" in txt_fail
    assert "cpu_load_before=6.5%>5.0%" in txt_fail


def test_refuses_deep_overhead_below_095(tmp_path):
    def mut(m, _t):
        for r in m["records"]:
            if r["deck"] == "d1b_brick_concrete3d" and r["mode"] == "1t_coarse":
                r["steady_wall_s"] = 10.0  # makes deep_ovh < 0.1

    snap = _make_clean_snap(tmp_path, QUIET_SNAP, mut)
    txt = _run_summarize(snap, tmp_path / "out.md")
    assert "deep_ovh=" in txt and "<0.95" in txt
    assert "`d1b_brick_concrete3d[smoke]`: deep_ovh=" in txt


def test_refuses_scope_call_count_mismatch(tmp_path):
    def mut(m, t):
        for r in m["records"]:
            if r["deck"] == "d1b_brick_concrete3d" and r["mode"] == "nt_coarse":
                step = t[r["run_id"]]["tree"]["children"]["step"]
                step["children"]["solveCurrentStep"]["children"]["update"]["calls"] += 1
                break

    snap = _make_clean_snap(tmp_path, QUIET_SNAP, mut)
    txt = _run_summarize(snap, tmp_path / "out.md")
    assert "call-count mismatch" in txt


def test_refuses_residual_above_05_percent(tmp_path):
    def mut(m, t):
        for r in m["records"]:
            if r["deck"] == "d3a_explicit_cdl_cpml" and r["mode"] == "1t_deep":
                step = t[r["run_id"]]["tree"]["children"]["step"]
                step["wall_ns"] = int(step["wall_ns"] * 1.03)  # injects +3% residual

    snap = _make_clean_snap(tmp_path, QUIET_SNAP, mut)
    txt = _run_summarize(snap, tmp_path / "out.md")
    assert "|residual|=" in txt and ">0.5%" in txt


def test_refuses_unresolved_remainder_above_5_percent(tmp_path):
    def mut(m, t):
        for r in m["records"]:
            if r["deck"] == "d3a_explicit_cdl_cpml":
                r["constraints"] = "Plain"  # makes ~23% enforceSPs time unresolved!

    snap = _make_clean_snap(tmp_path, QUIET_SNAP, mut)
    txt = _run_summarize(snap, tmp_path / "out.md")
    assert "unresolved newStep_other=" in txt and ">5%" in txt


def test_coverage_gaps_does_not_subtract_non_elem_phases(tmp_path):
    """Regression guard: _compute_coverage_gaps must NOT subtract non-element phases
    (soe.trisolve, soe.factor, commit.elements) from elem_kernel when computing
    uncovered element shares."""
    txt_smoke = _run_summarize(SMOKE_SNAP, tmp_path / "smoke.md", ["--max-load", "100"])
    # On d3c_explicit_sms_cons[smoke], elem_kernel=80.4% (LadrunoBrick) and 260b targets
    # soe.trisolve (10.4%), NOT elem_kernel -> uncovered elem_kernel must be 80.4%, not 69.9%.
    assert "`d3c_explicit_sms_cons[smoke]` uncovered `elem_kernel` ≈ 80.4%" in txt_smoke
    # On d3a[smoke], if LadrunoBrick (33002) is 15% while commit.elements is ~19%,
    # commit.elements (targeted by 260b) must NOT mask uncovered LadrunoBrick!
    def mut_d3a(m, t):
        for r in m["records"]:
            if r["deck"] == "d3a_explicit_cdl_cpml" and r["mode"] == "1t_deep":
                step = t[r["run_id"]]["tree"]["children"]["step"]
                eu = step["children"]["solveCurrentStep"]["children"]["update"]["children"]["elem.update"]
                for row in eu["elem_by_type"]:
                    if row[0] == 33002:
                        row[2] = int(step["wall_ns"] * 0.15)
                        eu["wall_ns"] += row[2]
                        step["children"]["solveCurrentStep"]["children"]["update"]["wall_ns"] += row[2]
                        step["children"]["solveCurrentStep"]["wall_ns"] += row[2]
                        step["wall_ns"] += row[2]

    snap = _make_clean_snap(tmp_path, QUIET_SNAP, mut_d3a)
    txt = _run_summarize(snap, tmp_path / "d3a_gap.md")
    assert "`d3a_explicit_cdl_cpml[smoke]` uncovered `elem_kernel`" in txt
    assert "dominant `LadrunoBrick`" in txt


def _row_for(txt: str, deck_label: str) -> str:
    prefix = f"| `{deck_label}` |"
    for ln in txt.splitlines():
        if ln.startswith(prefix):
            return ln
    raise AssertionError(f"Row for {deck_label} not found")


def test_refuses_single_missing_load_before(tmp_path):
    def mut(m, _t):
        for r in m["records"]:
            if r["deck"] == "d1b_brick_concrete3d":
                r["cpu_load_before_pct"] = None
                break

    snap = _make_clean_snap(tmp_path, QUIET_SNAP, mut)
    txt = _run_summarize(snap, tmp_path / "out.md")
    assert "cpu_load_before=missing on 1/9 records" in txt
    assert _row_for(txt, "d1b_brick_concrete3d[smoke]").endswith("| NO |")
    assert _row_for(txt, "d3a_explicit_cdl_cpml[smoke]").endswith("| YES |")


def test_refuses_single_missing_load_after(tmp_path):
    def mut(m, _t):
        for r in m["records"]:
            if r["deck"] == "d1b_brick_concrete3d":
                r["cpu_load_after_pct"] = None
                break

    snap = _make_clean_snap(tmp_path, QUIET_SNAP, mut)
    txt = _run_summarize(snap, tmp_path / "out.md")
    assert "cpu_load_after=missing on 1/9 records" in txt
    assert _row_for(txt, "d1b_brick_concrete3d[smoke]").endswith("| NO |")
    assert _row_for(txt, "d3a_explicit_cdl_cpml[smoke]").endswith("| YES |")


def test_refuses_mixed_missing_load_during_ext(tmp_path):
    def mut(m, _t):
        d1b = [r for r in m["records"] if r["deck"] == "d1b_brick_concrete3d"]
        assert len(d1b) == 9
        for r in d1b[:8]:
            r["cpu_load_during_ext_pct"] = None

    snap = _make_clean_snap(tmp_path, QUIET_SNAP, mut)
    txt = _run_summarize(snap, tmp_path / "out.md")
    assert "cpu_load_during_ext=missing on 8/9 records" in txt
    assert _row_for(txt, "d1b_brick_concrete3d[smoke]").endswith("| NO |")
    assert _row_for(txt, "d3a_explicit_cdl_cpml[smoke]").endswith("| YES |")


def _make_sized_snap(
    tmp_path: Path, pairs: List[tuple], *, smoke_flag: bool = False, mutate_fn=None
) -> Path:
    """Build a synthetic clean-load, rankable snapshot from `SMOKE_SNAP` for `(deck, size)` pairs."""
    dst = tmp_path / "sized_snap"
    dst.mkdir(parents=True, exist_ok=True)
    src_m = json.loads((SMOKE_SNAP / "manifest.json").read_text(encoding="utf-8"))
    src_t = json.loads((SMOKE_SNAP / "trees.json").read_text(encoding="utf-8"))

    by_deck = {}
    for r in src_m["records"]:
        if r.get("ok"):
            by_deck.setdefault(r["deck"], []).append(r)

    new_records = []
    new_trees = {}
    for deck, sz in pairs:
        # The smoke snapshot predates the D6 shell decks (WP-260w2): clone d1b's records for them.
        base_recs = by_deck[deck if deck in by_deck else "d1b_brick_concrete3d"]
        # Ensure 1t_deep >= 1t_coarse so deep_ovh >= 1.0 on synthetic clones
        c_walls = [r.get("steady_wall_s", r["wall_s"]) for r in base_recs if r["mode"] == "1t_coarse"]
        min_deep = max(c_walls) * 1.02 if c_walls else 1.0
        for r in base_recs:
            rc = copy.deepcopy(r)
            old_id = rc["run_id"]
            new_id = f"{deck}_{sz}_{rc['mode']}_r{rc['rep']}"
            if deck not in by_deck:
                rc["deck"], rc["family"] = deck, f"synthetic-{deck}"
            rc["size"] = sz
            rc["run_id"] = new_id
            rc["cpu_load_before_pct"] = 2.0
            rc["cpu_load_after_pct"] = 2.0
            rc["cpu_load_during_ext_pct"] = 1.0
            if rc["mode"] == "1t_deep" and rc.get("steady_wall_s", rc["wall_s"]) < min_deep:
                rc["steady_wall_s"] = min_deep
                rc["wall_s"] = min_deep
            tr_copy = copy.deepcopy(src_t[old_id])
            # d4_mpm_modeA[smoke] had +0.67% residual over 4 steps; trim synthetic step wall so it is rankable
            if deck == "d4_mpm_modeA" and rc["mode"] == "1t_deep":
                ms = tr_copy["tree"]["children"]["mpm.a.step"]
                ms["wall_ns"] = sum(ch["wall_ns"] for ch in ms["children"].values())
            new_records.append(rc)
            new_trees[new_id] = tr_copy

    out_m = copy.deepcopy(src_m)
    out_m["smoke"] = smoke_flag
    out_m["records"] = new_records
    if mutate_fn is not None:
        mutate_fn(out_m, new_trees)
    (dst / "manifest.json").write_text(json.dumps(out_m), encoding="utf-8")
    (dst / "trees.json").write_text(json.dumps(new_trees), encoding="utf-8")
    return dst


def test_partial_d9_d2_d3_only_suppresses_pick_keeps_sec4_pass(tmp_path):
    """F1 (a): partial input (D1b + D2 + D3; no D1a/D4/D5) where a package passes §4 gets the
    Partial (D9) banner, prints no pick lines in §5, and keeps `PASS` on its §4 row. (260b merged
    in #1160, so 260c2 on D1b is the passing package.)"""
    d2_d3_pairs = [
        ("d1b_brick_concrete3d", "S"),
        ("d1b_brick_concrete3d", "L"),
        ("d2_cpml_wave", "S"),
        ("d2_cpml_wave", "L"),
        ("d3a_explicit_cdl_cpml", "S"),
        ("d3a_explicit_cdl_cpml", "L"),
        ("d3b_explicit_bathe_cpml", "S"),
        ("d3b_explicit_bathe_cpml", "L"),
        ("d3c_explicit_sms_cons", "S"),
    ]
    snap = _make_sized_snap(tmp_path / "d9", d2_d3_pairs)
    txt = _run_summarize(snap, tmp_path / "d9.md")
    assert txt.splitlines()[0] == "# WP-260 Wave 0 (`260-w0`) — PARTIAL (D9)"

    expected_present = (
        "`d1b_brick_concrete3d[S]`, `d1b_brick_concrete3d[L]`, "
        "`d2_cpml_wave[S]`, `d2_cpml_wave[L]`, `d3a_explicit_cdl_cpml[S]`, "
        "`d3a_explicit_cdl_cpml[L]`, `d3b_explicit_bathe_cpml[S]`, "
        "`d3b_explicit_bathe_cpml[L]`, `d3c_explicit_sms_cons[S]`"
    )
    expected_missing = (
        "`d1a_brick_sanisand[S]`, `d1a_brick_sanisand[L]`, `d4_mpm_modeA[S]`, `d5_mcft_2cld12[S]`"
    )
    expected_banner = (
        f"> **Partial (D9): nothing can be picked from this table.** "
        f"Present: {expected_present}. Missing: {expected_missing}."
    )
    assert expected_banner in txt
    assert _row_for(txt, "260c2").endswith("| PASS |")
    assert _row_for(txt, "260b").endswith("| merged |")

    sec5 = txt.split("## 5. Proposed Pick\n", 1)[1].strip()
    assert sec5 == f"- No pick: partial table (D9). Missing: {expected_missing}."
    assert "Immediate unblocked picks" not in txt
    assert "All passing eligible packages" not in txt


def test_complete_d1_input_prints_proposed_pick(tmp_path):
    """F1 (b): Complete 13-pair D1 input with a passing package prints its §5 pick normally."""
    sys.path.insert(0, str(HERE))
    import summarize as smod

    snap = _make_sized_snap(tmp_path / "full", list(smod.EXPECTED_D1_DECK_SIZES))
    txt = _run_summarize(snap, tmp_path / "full.md")
    assert txt.splitlines()[0] == "# WP-260 Wave 0 (`260-w0`) — FULL BASELINE"

    assert "Partial (D9)" not in txt
    assert "No pick: partial table (D9)" not in txt
    assert _row_for(txt, "260c2").endswith("| PASS |")
    assert _row_for(txt, "260b").endswith("| merged |")
    assert "**Immediate unblocked picks (eligible now):**" in txt
    assert "**All passing eligible packages (with blockers):**" in txt
    assert "- **`260c2`**" in txt
    assert "- **`260b`**" not in txt  # merged in #1160: never offered as a pick


def test_smoke_only_input_is_partial(tmp_path):
    """F1 (c): Smoke-only input never counts `smoke` records as present and is marked partial."""
    sys.path.insert(0, str(HERE))
    import summarize as smod

    clean_smoke = _make_clean_snap(tmp_path / "clean_smoke", SMOKE_SNAP)
    txt = _run_summarize(clean_smoke, tmp_path / "clean_smoke.md")
    assert txt.splitlines()[0] == "# WP-260 Wave 0 (`260-w0`) — SMOKE"

    all_missing = ", ".join(f"`{d}[{s}]`" for d, s in smod.EXPECTED_D1_DECK_SIZES)
    assert (
        f"> **Partial (D9): nothing can be picked from this table.** "
        f"Present: none. Missing: {all_missing}."
    ) in txt
    assert _row_for(txt, "260c2").endswith("| PASS |")
    sec5 = txt.split("## 5. Proposed Pick\n", 1)[1].strip()
    assert sec5 == f"- No pick: partial table (D9). Missing: {all_missing}."
    assert "Immediate unblocked picks" not in txt
    assert "All passing eligible packages" not in txt


def test_all_13_pairs_with_one_not_rankable_is_partial(tmp_path):
    """F3 (d): All 13 pairs ran, one (`d1a_brick_sanisand[L]`) trips `during_ext=15.0%>10.0%`:
    banner appears, `d1a_brick_sanisand[L]` is under `Not rankable` (and NOT under `Present`
    or `Missing`), and §5 prints only the `No pick` line with zero pick lines."""
    sys.path.insert(0, str(HERE))
    import summarize as smod

    def mut_d1a_l(m, _t):
        for r in m["records"]:
            if r["deck"] == "d1a_brick_sanisand" and r["size"] == "L":
                r["cpu_load_during_ext_pct"] = 15.0

    snap = _make_sized_snap(tmp_path / "f3_d", list(smod.EXPECTED_D1_DECK_SIZES), mutate_fn=mut_d1a_l)
    txt = _run_summarize(snap, tmp_path / "f3_d.md")
    assert txt.splitlines()[0] == "# WP-260 Wave 0 (`260-w0`) — PARTIAL (D9)"

    expected_present = ", ".join(
        f"`{d}[{s}]`"
        for d, s in smod.EXPECTED_D1_DECK_SIZES
        if (d, s) != ("d1a_brick_sanisand", "L")
    )
    expected_nr = "`d1a_brick_sanisand[L]` (cpu_load_during_ext=15.0%>10.0%)"
    expected_banner = (
        f"> **Partial (D9): nothing can be picked from this table.** "
        f"Present: {expected_present}. Missing: none. Not rankable: {expected_nr}."
    )
    assert expected_banner in txt

    banner_line = [ln for ln in txt.splitlines() if ln.startswith("> **Partial (D9):")][0]
    after_present = banner_line.split("Present: ", 1)[1]
    present_seg, rest_seg = after_present.split(". Missing: ", 1)
    missing_seg, nr_seg = rest_seg.split(". Not rankable: ", 1)
    assert "`d1a_brick_sanisand[L]`" not in present_seg
    assert "`d1a_brick_sanisand[L]`" not in missing_seg
    assert missing_seg == "none"
    assert nr_seg == f"{expected_nr}."

    assert _row_for(txt, "260c2").endswith("| PASS |")
    sec5 = txt.split("## 5. Proposed Pick\n", 1)[1].strip()
    assert sec5 == f"- No pick: partial table (D9). Missing: none. Not rankable: {expected_nr}."
    assert "Immediate unblocked picks" not in txt
    assert "All passing eligible packages" not in txt


def test_platform_line_only_when_manifest_names_it(tmp_path):
    """D8 revised (2026-12-06): a table timed on Linux names its platform in RESULTS.md."""
    txt_old = _run_summarize(_make_clean_snap(tmp_path / "old", QUIET_SNAP), tmp_path / "old.md")
    assert "**Platform:**" not in txt_old

    def mut(m, _t):
        m["platform"] = {"system": "Linux", "machine": "x86_64", "python": "3.10.12", "logical_cpus": 32}

    txt_new = _run_summarize(_make_clean_snap(tmp_path / "new", QUIET_SNAP, mut), tmp_path / "new.md")
    assert "- **Platform:** `Linux x86_64`, `32` logical CPUs, Python `3.10.12`" in txt_new


def test_cpu_seconds_to_ticks_uses_user_hz():
    sys.path.insert(0, str(HERE))
    import run_profiles

    assert run_profiles._cpu_seconds_to_ticks(1.234, 100) == 123
    assert run_profiles._cpu_seconds_to_ticks(0.0, 100) == 0


def test_children_cpu_ticks_counts_a_reaped_child():
    """Off Windows the during-run gate needs the child's CPU; without it every record has
    `cpu_load_during_ext_pct = None` and the D8 during-run gate silently does not apply."""
    import pytest

    if sys.platform == "win32":
        pytest.skip("Windows reads the child's CPU through its process handle")
    sys.path.insert(0, str(HERE))
    import run_profiles

    k0 = run_profiles._children_cpu_ticks()
    assert k0 is not None
    subprocess.run([sys.executable, "-c", "x = 0\nfor i in range(30_000_000): x += i"], check=True)
    k1 = run_profiles._children_cpu_ticks()
    assert k1 is not None and k1 > k0


FULL_LINUX_SNAP = HERE / "results" / "full_111375db7_linux"


def test_full_linux_baseline_snapshot_headline(tmp_path):
    """The committed 260-w0 table (D8 revised: one exclusive Linux node, binary 111375db7).

    Every record carries all three load probes, all 13 pairs are rankable, and with
    #1147/#1153/#1154 merged (2026-12-04) 260c2 is an immediate pick. 260b merged in #1160 and is
    part of the binary, so it is never offered; the table states its limits and the D2 check.
    """
    m = json.loads((FULL_LINUX_SNAP / "manifest.json").read_text(encoding="utf-8"))
    recs = m["records"]
    assert len(recs) == 117 and all(r["ok"] for r in recs)
    assert {r["build_id"] for r in recs} == {"111375db763f7c65329df774c07a4b9ca8da54d1"}
    for k in ("cpu_load_before_pct", "cpu_load_after_pct", "cpu_load_during_ext_pct"):
        vals = [r[k] for r in recs]
        assert None not in vals and max(vals) <= 10.0, k

    txt = _run_summarize(FULL_LINUX_SNAP, tmp_path / "full.md")
    assert txt.splitlines()[0] == "# WP-260 Wave 0 (`260-w0`) — FULL BASELINE"
    assert "- **Platform:** `Linux x86_64`, `32` logical CPUs, Python `3.10.22`" in txt
    sec1 = txt.split("## 1.", 1)[1].split("## 2.", 1)[0]
    rows = [ln for ln in sec1.splitlines() if ln.startswith("| `d")]
    assert len(rows) == 13 and all(ln.endswith("| YES |") for ln in rows)
    immediate = txt.split("**Immediate unblocked picks (eligible now):**", 1)[1].split("**All passing", 1)[0]
    assert "**`260c2`**" in immediate and "`260b`" not in immediate
    assert _row_for(txt, "260b").endswith("| merged |")
    assert "`max|u|=7.191648e-04`, `max|du|=8.673617e-19`" in txt
    limits = txt.split("- **Limits of this table:**", 1)[1].split("## 1.", 1)[0]
    assert "not on the ADR-192 thread-safe allowlist" in limits
    assert "`d1a_brick_sanisand[L]` (0.90x)" in limits
    assert "Already in this binary, so not ranked: `260b`" in limits
    assert "not visible here" in limits


# --------------------------------------------------------------------------- #
#  WP-260w1: measured gains, packages in the baseline, the element-loop cap   #
# --------------------------------------------------------------------------- #
def test_w1_options_off_leave_the_snapshot_byte_identical(tmp_path):
    """The three WP-260w1 options default off, so the #1158 record still regenerates exactly."""
    txt = _run_summarize(FULL_LINUX_SNAP, tmp_path / "d.md", ["--max-load", "10.0"])
    assert txt == (HERE / "RESULTS.md").read_text(encoding="utf-8")


def test_w1_measured_gain_replaces_the_projection(tmp_path):
    """260c2 passed the table on a projected 1.16x at d1b[L]; it measured 1.08x (#1233). Given the
    measurement, the gate uses it: 260c2 drops below 1.10x and the table proposes no pick."""
    meas = tmp_path / "meas.json"
    meas.write_text(json.dumps([
        {"pkg": "260c2", "deck": "d1b_brick_concrete3d", "size": "L", "G": 1.08, "source": "#1233"},
        {"pkg": "260c2", "deck": "d1b_brick_concrete3d", "size": "S", "G": 1.10, "source": "#1233"},
    ]), encoding="utf-8")
    base = _run_summarize(FULL_LINUX_SNAP, tmp_path / "b.md", ["--max-load", "10.0"])
    txt = _run_summarize(FULL_LINUX_SNAP, tmp_path / "m.md", ["--max-load", "10.0", "--measured", str(meas)])
    assert "**`260c2`**" in base  # the projection picks it
    row = next(ln for ln in txt.splitlines() if ln.startswith("| `260c2` "))
    assert "measured 1.08x (#1233)" in row and row.rstrip().endswith("| BELOW |")
    assert "No eligible package cleared both" in txt
    assert "Measured whole-run gains replace projections" in txt


def test_w1_in_baseline_marks_merged_and_uncovers_d1b(tmp_path):
    txt = _run_summarize(FULL_LINUX_SNAP, tmp_path / "i.md",
                         ["--max-load", "10.0", "--in-baseline", "260c2,260f"])
    assert "Already in this binary, so not ranked: `260b`, `260c2`, `260f`." in txt
    for pkg in ("260c2", "260f"):
        row = next(ln for ln in txt.splitlines() if ln.startswith(f"| `{pkg}` "))
        assert "Merged (in baseline)" in row and row.rstrip().endswith("| merged |")
    # with 260c2 merged, D1b's brick share is no longer covered by an eligible package
    assert "`d1b_brick_concrete3d[L]` uncovered `elem_kernel`" in txt


def test_w1_loop_chunk_caps_threading_by_element_count(tmp_path):
    """d5 has 4 elements; handed out in chunks of 4 they are one chunk, so one thread (the 1.00x
    measured on #1232). The table must not attribute d5's element share to threading."""
    sys.path.insert(0, str(HERE))
    from summarize import max_loop_threads
    assert max_loop_threads(4, 8, 4) == 1
    assert max_loop_threads(5, 8, 4) == 2
    assert max_loop_threads(10_000, 8, 4) == 8
    assert max_loop_threads(4, 8, 0) == 8   # chunk 0 = off
    txt = _run_summarize(FULL_LINUX_SNAP, tmp_path / "c.md", ["--max-load", "10.0", "--loop-chunk", "4"])
    assert "`d5_mcft_2cld12[S]` (4 elements: at most 1 thread)" in txt
    assert "threading cannot help it: 4 elements in chunks of 4 make one chunk" in txt
    assert "`d1a_brick_sanisand[L]` (" not in txt.split("chunks of 4, so")[1].split("\n")[0]


REBASE_SNAP = HERE / "results" / "full_325bac210_linux"
REBASE_ARGS = ["--max-load", "10.0", "--in-baseline", "260c2,260f", "--loop-chunk", "4"]


def test_w1_rebaseline_reproduces_its_committed_table(tmp_path):
    """The WP-260w1 re-baseline (job 17488, binary 325bac210) regenerates RESULTS_325bac210.md
    byte for byte from its committed snapshot."""
    txt = _run_summarize(REBASE_SNAP, tmp_path / "r.md", REBASE_ARGS)
    assert txt == (HERE / "RESULTS_325bac210.md").read_text(encoding="utf-8")


def test_w1_fast_scatter_build_is_assembly_not_remainder(tmp_path):
    """260f's `fastScatter.build` (inside formTangent) counts in `soe.addA`, not in `tan_other`:
    otherwise d4 MPM's per-step map build reads as a 6.9 % unexplained remainder, d4 is refused,
    and D9 blocks the whole table."""
    txt = _run_summarize(REBASE_SNAP, tmp_path / "r.md", REBASE_ARGS)
    assert "FULL BASELINE" in txt and "PARTIAL" not in txt.split("\n")[0]
    row = [ln for ln in txt.splitlines() if ln.startswith("| `d4_mpm_modeA[S]`")][0]
    assert row.rstrip().endswith("| YES |"), row
    assert "`soe.addA` includes `fastScatter.build`" in txt
    assert "tan_other=" not in txt


def test_w2_in_baseline_names_without_a_row_are_listed(tmp_path):
    """WP-260w2: packages merged outside the table's rows (260f2, 260q) are named in the
    "Already in this binary" line, and `fastScatter.build` is credited to 260f2 when 260f2 is
    named. Without the extra names the line is unchanged (the w1 test above pins that)."""
    args = ["--max-load", "10.0", "--in-baseline", "260a,260c2,260f,260f2,260q", "--loop-chunk", "4"]
    txt = _run_summarize(REBASE_SNAP, tmp_path / "r.md", args)
    line = [ln for ln in txt.splitlines() if "Already in this binary" in ln][0]
    for pkg in ("260a", "260b", "260c2", "260f", "260f2", "260q"):
        assert f"`{pkg}`" in line, (pkg, line)
    assert "260f2's (Contract #4 `LadrunoFastScatter`) per-step scatter-map build" in txt
    assert "260f's per-step scatter-map build" not in txt


def test_w2_shell_decks_rank_but_are_not_required(tmp_path):
    """WP-260w2: the D6 shell decks add rows and a limits line, do not change the D9 completeness
    rule (13 D1 pairs), and a complete D1 table without them says nothing about them."""
    sys.path.insert(0, str(HERE))
    import summarize as smod

    d1 = list(smod.EXPECTED_D1_DECK_SIZES)
    base = _run_summarize(_make_sized_snap(tmp_path / "d1", d1), tmp_path / "d1.md")
    assert base.splitlines()[0].endswith("FULL BASELINE")
    assert "d6a_shell" not in base and "Outside the 13 D1 pairs" not in base

    some = d1 + [p for p in smod.EXTRA_DECK_SIZES if p != ("d6b_shell_nldkgq", "L")]
    txt = _run_summarize(_make_sized_snap(tmp_path / "d6", some), tmp_path / "d6.md")
    assert txt.splitlines()[0].endswith("FULL BASELINE")
    line = [ln for ln in txt.splitlines() if "Outside the 13 D1 pairs" in ln][0]
    assert "`d6a_shell_asdq4[L]`" in line and "`d6b_shell_nldkgq[S]`" in line
    assert "Shell decks that did not run: `d6b_shell_nldkgq[L]`." in txt


def test_w2_shell_decks_differ_in_the_element_only():
    """`d6a` and `d6b` must stay one wall: same mesh and step counts at every size."""
    sys.path.insert(0, str(HERE))
    import decks

    assert decks.SIZE_SPECS["d6a_shell_asdq4"] == decks.SIZE_SPECS["d6b_shell_nldkgq"]
    assert {"d6a_shell_asdq4", "d6b_shell_nldkgq"} <= set(decks.DECKS)


def test_w2_rebaseline_reproduces_its_committed_table(tmp_path):
    """The WP-260w2 re-baseline (job 19300, binary ae0ecd659, with the D6 shell decks) regenerates
    RESULTS_ae0ecd659.md byte for byte from its committed snapshot; all 17 pairs are rankable."""
    args = ["--max-load", "10.0", "--in-baseline", "260a,260b,260c2,260f,260f2,260q", "--loop-chunk", "4"]
    txt = _run_summarize(HERE / "results" / "full_ae0ecd659_linux", tmp_path / "r.md", args)
    assert txt == (HERE / "RESULTS_ae0ecd659.md").read_text(encoding="utf-8")
    rows = [ln for ln in txt.splitlines() if ln.startswith("| `d") and ln.rstrip().endswith("| YES |")]
    assert len(rows) == 17
