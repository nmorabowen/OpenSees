"""Summarize WP-260 Wave 0 (`260-w0`) profiles & compute Plan §0.5 + brief §4 ranking.

Supports both raw HDF5 directories (`--dir`) and committed JSON snapshots (`--from-json`)
without needing `.h5` files or `opensees.pyd`. Always writes `RESULTS.md` (never overwrites `README.md`).

Accounting & sanity rules (`wp-briefs.md` §2, §3, §6):
  - `elem.tangent` = `elem_by_type` + `soe.addA` + wrapper (`tan_other`, incl. `dof.tangent`).
  - `fastScatter.build` (260f's scatter-map build, inside `formTangent`) is assembly: it is counted
    in the `soe.addA` column and taken out of `tan_other` (WP-260w1).
  - `mpm.a.prepare` and `soe.cgs` get their own columns.
  - `upd_constrained` accounts for `TransformationConstraintHandler::enforceSPs()` unbucketed
    element updates inside `newStep` and `update` on `constraints Transformation` decks.
  - `residual = step_wall - accounted`; NEVER clamped at 0; fails hard if sum > 100.5%.
  - Sanity + brief §6 rankability gate: a deck is marked NOT RANKABLE and excluded from
    ranking/picks if:
      * `deep_ovh` (`1t_deep / 1t_coarse`) < 0.95;
      * scope call counts (`formUnbalance`, `linearSolve`, `formTangent`, `update`) differ
        across modes or repetitions;
      * `|residual| > 0.5%`;
      * any unresolved remainder (`upd_other`, `newStep_other`, `unbal_other`, `dc_other`,
        `tan_other`, `ls_other`, `commit_other`) > 5.0%; or
      * host CPU load (`cpu_load_before_pct` or `cpu_load_after_pct` missing on any record,
        `cpu_load_during_ext_pct` present on only a subset of records, or any present probe
        exceeding `--max-load`, default 10.0%).
"""
from __future__ import annotations

import argparse
import json
import statistics
import tempfile
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

DEFAULT_PROF_DIR = Path(tempfile.gettempdir()) / "wp260w0_prof"
HERE = Path(__file__).resolve().parent
OUT_RESULTS = HERE / "RESULTS.md"

TAG_NAMES = {
    56: "stdBrick",
    157: "ShellNLDKGQ",
    203: "ASDShellQ4",
    33002: "LadrunoBrick",
    33023: "LadrunoCPML",
    33025: "LadrunoForceBeamColumn3d",
    33026: "LadrunoMPMPoint",
}

CALL_CHECK_SCOPES = ("formUnbalance", "linearSolve", "formTangent", "update")

# Expected complete D1 baseline (`wp-briefs.md` §1 table): 13 `(deck, size)` pairs.
# `smoke` records never count as present.
EXPECTED_D1_DECK_SIZES: Tuple[Tuple[str, str], ...] = (
    ("d1a_brick_sanisand", "S"),
    ("d1a_brick_sanisand", "L"),
    ("d1b_brick_concrete3d", "S"),
    ("d1b_brick_concrete3d", "L"),
    ("d2_cpml_wave", "S"),
    ("d2_cpml_wave", "L"),
    ("d3a_explicit_cdl_cpml", "S"),
    ("d3a_explicit_cdl_cpml", "L"),
    ("d3b_explicit_bathe_cpml", "S"),
    ("d3b_explicit_bathe_cpml", "L"),
    ("d3c_explicit_sms_cons", "S"),
    ("d4_mpm_modeA", "S"),
    ("d5_mcft_2cld12", "S"),
)

# Decks outside D1 (WP-260w2). They are ranked like any deck when they ran, but the D9 completeness
# rule above does not require them, so the tables timed before they existed stay complete.
EXTRA_DECK_SIZES: Tuple[Tuple[str, str], ...] = (
    ("d6a_shell_asdq4", "S"),
    ("d6a_shell_asdq4", "L"),
    ("d6b_shell_nldkgq", "S"),
    ("d6b_shell_nldkgq", "L"),
)
# Shell classes and the threaded element loops (ADR-192): which one opted in.
SHELL_THREADING = {203: "already threaded since WP-192", 157: "not opted in to the threaded element loops"}


# --------------------------------------------------------------------------- #
#  Exact Brief §4 Package Table (Plan hypothesis, rule-2 s, source, p(deck))  #
# --------------------------------------------------------------------------- #
def _p_260a(sh: Dict[str, float], tags: Dict[int, float], meta: Dict[str, Any]) -> Optional[float]:
    # G-OPT PARDISO iparm levers target soe.factor on Pardiso decks; MUMPS items don't run on Pardiso D1 decks
    return 0.0 if meta["family"].startswith("D3-") else sh["soe.factor"]


def _p_260b(sh: Dict[str, float], tags: Dict[int, float], meta: Dict[str, Any]) -> Optional[float]:
    fam = meta["family"]
    if fam in ("D3-CentralDifferenceLadruno", "D3-ExplicitBathe"):
        p = tags.get(33023, 0.0) + sh["commit.elements"]
        if fam == "D3-ExplicitBathe":
            p += sh["formTangent_all"]
        return p
    if fam == "D3c-SMS-Consistent":
        return sh["soe.trisolve"]
    return 0.0


def _p_260c1(sh: Dict[str, float], tags: Dict[int, float], meta: Dict[str, Any]) -> Optional[float]:
    return 0.0  # No finite-strain LogStrain deck in D1 small-strain suite


def _p_260c2(sh: Dict[str, float], tags: Dict[int, float], meta: Dict[str, Any]) -> Optional[float]:
    if meta["family"] == "D1b-Brick-Concrete3D":
        # Conservative ranking: LadrunoBrick (33002) elem_by_type share only (excludes upd_constrained)
        return tags.get(33002, 0.0)
    return 0.0


# Element types whose threading is in 260f's scope (plan §1: de-static & opt-in `LadrunoBrick*`, Mode-A
# implicit MPM, Model C fiber/MCFT sections) and that the ADR-192 allowlist refuses on this binary, so
# their element loops run serial in `nt_coarse`.
TAGS_260F_THREADING = (33002, 33026, 33025)

# WP-260w1 options (all off by default, so the #1158 snapshot regenerates byte-identically):
#   in_baseline: packages merged into the timed binary beyond the built-in `merged` statuses;
#   measured:    {(pkg, deck, size): (G, source)} whole-run gains measured before/after, quoted in
#                place of a projection and used for the gate when present;
#   loop_chunk:  the element-loop chunk (LadrunoThreads `ladruno_parallelFor`, 4 for assembly);
#                at most ceil(nElem / chunk) threads can share an element loop.
CFG: Dict[str, Any] = {"in_baseline": set(), "measured": {}, "loop_chunk": 0, "threads": 8}


def max_loop_threads(nelm: int, threads: int, chunk: int) -> int:
    """Threads an element loop of `nelm` elements can use when it is handed out in chunks of
    `chunk` (dynamic schedule): min(threads, ceil(nelm / chunk)), at least 1."""
    if chunk < 1 or nelm < 1:
        return max(1, threads)
    return max(1, min(threads, -(-nelm // chunk)))


def _specs() -> List[Tuple]:
    """PACKAGE_SPECS with --in-baseline packages marked merged (status, blocker, no projection)."""
    out = []
    for spec in PACKAGE_SPECS:
        pkg = spec[0]
        if pkg in CFG["in_baseline"] and spec[2] != "merged":
            spec = (pkg, spec[1], "merged", "Merged (in baseline)", spec[4], None,
                    "merged into the timed binary (--in-baseline): its shares are what is left after it",
                    spec[7], spec[8])
        out.append(spec)
    return out


def _p_260f_narrow(sh: Dict[str, float], tags: Dict[int, float], meta: Dict[str, Any]) -> Optional[float]:
    # #1147/#1153/#1154 (merged 2026-12-04) made the materials thread-safe; opting these ELEMENTS in to
    # the threaded loop, plus persistent assembly / soe.addA scatter, is 260f's.
    return sh["soe.addA"] + sum(tags.get(t, 0.0) for t in TAGS_260F_THREADING)


def _p_260h_narrow(sh: Dict[str, float], tags: Dict[int, float], meta: Dict[str, Any]) -> Optional[float]:
    if meta["family"] == "D1a-Brick-SANISAND":
        return sh["sanisand_sub_ns"]
    if meta["family"] == "D1b-Brick-Concrete3D":
        return tags.get(33002, 0.0)
    return 0.0


PACKAGE_SPECS = [
    # (pkg, tier, rank_status, blocker, plan_hyp, s_rule2, source, p_desc, p_fn)
    ("260a", "G-BYTE+G-OPT", "eligible", "Unblocked",
     "1.3-2x PARDISO factor", 1.15, "plan §1 rule-2: 1+(1.3-1)/2 (MUMPS 3-20x N/A on Pardiso)",
     "soe.factor (Pardiso)", _p_260a),
    ("260b", "G-BYTE/G-EQUIV", "merged", "Merged (#1160, in baseline)",
     "1.4-2.2x explicit", None,
     "#1160 merged 2026-11-26 (`f56ba9c55`, an ancestor of the binary): these shares are post-260b; "
     "plan §0.5 rule 5 asks for its measured whole-run gain, not a projection",
     "CPML + cmt_el (+Bathe tan / SMS tri)", _p_260b),
    ("260c1", "G-BYTE/G-EQUIV", "eligible", "Unblocked",
     "3-6x finite-strain GP", 2.00, "plan §1 rule-2: 1+(3.0-1)/2",
     "LogStrain GP (none in D1)", _p_260c1),
    ("260c2", "G-BYTE/G-EQUIV", "eligible", "Unblocked",  # #1153/#1154 merged 2026-12-04
     "1.5-4x Concrete3D/HS", 1.25, "plan §1 rule-2: 1+(1.5-1)/2",
     "LadrunoBrick Concrete3D (D1b, 33002 only)", _p_260c2),
    ("260d", "G-EQUIV/G-OPT", "not phase-rankable", "Unblocked",
     "2-5x adaptive runs", None, "changes step count -> whole-run bench required",
     "not phase-rankable", None),
    ("260e", "G-BYTE", "not phase-rankable", "D4 + build bench",
     "to be measured", None, "global allocator/OMP -> whole-run bench required",
     "not phase-rankable", None),
    ("260f", "G-BYTE/G-EQUIV", "unranked", "Unblocked",  # #1147/#1153 merged 2026-12-04
     "no number in plan", None,
     "unranked (no number in plan); p = soe.addA + the element share of 33002/33026/33025, serial in this table",
     "soe.addA + allowlist-refused element share", _p_260f_narrow),
    ("260g", "G-OPT", "unranked", "Unblocked",
     "no number in plan", None, "unranked (mixed-precision PARDISO requires bench)",
     "soe.factor + soe.trisolve", lambda sh, tags, m: sh["soe.factor"] + sh["soe.trisolve"]),
    ("260h", "G-EQUIV/G-OPT", "unranked", "Unblocked",  # #1153/#1154 merged 2026-12-04
     "no number in plan", None, "unranked (SAS-RK / analytic Concrete3D micro-bench needed)",
     "sasME.substeps / Concrete3D", _p_260h_narrow),
    ("260i", "G-OPT", "unranked", "Post-Wave 1",
     "no number in plan", None, "unranked (global IMPL-EX / H5DRM v2)",
     "-", None),
    ("260j", "G-OPT", "unranked", "Post-Wave 1",
     "no number in plan", None, "unranked (contact BVH)",
     "-", None),
    ("260k", "G-OPT", "not eligible (Wave 3)", "Rule 6", "Wave 3", None, "not eligible for Wave 1 pick", "-", None),
    ("260l", "G-OPT", "not eligible (Wave 3)", "Rule 6", "Wave 3", None, "not eligible for Wave 1 pick", "-", None),
    ("260m", "G-OPT", "not eligible (Wave 3)", "Rule 6", "Wave 3", None, "not eligible for Wave 1 pick", "-", None),
    ("260n", "G-OPT", "not eligible (Wave 3)", "Rule 6", "Wave 3", None, "not eligible for Wave 1 pick", "-", None),
    ("260o", "G-OPT", "not eligible (Wave 3)", "Rule 6", "Wave 3", None, "not eligible for Wave 1 pick", "-", None),
]


# --------------------------------------------------------------------------- #
#  Tree helpers (compatible with HDF5 loader AND trees.json)                  #
# --------------------------------------------------------------------------- #
def _load_h5_tree(h5_path: Path, run_id: str) -> Dict[str, Any]:
    import h5py

    def rd(g) -> Dict[str, Any]:
        node = {
            "wall_ns": int(g.attrs.get("wall_ns", 0)),
            "calls": int(g.attrs.get("calls", 0)),
            "elem_by_type": [
                [int(r["classTag"]), int(r["count"]), int(r["wall_ns"])] for r in g["elem_by_type"][:]
            ] if "elem_by_type" in g else [],
            "children": {},
        }
        for k in g.keys():
            if k != "elem_by_type" and isinstance(g[k], h5py.Group):
                node["children"][k] = rd(g[k])
        return node

    with h5py.File(h5_path, "r") as f:
        return rd(f["runs"][run_id]["rollup"]["root"])


def _find_all(node: Dict[str, Any], name: str) -> List[Dict[str, Any]]:
    out = []
    for k, ch in node["children"].items():
        if k == name:
            out.append(ch)
        out.extend(_find_all(ch, name))
    return out


def _sum_name(node: Dict[str, Any], name: str) -> int:
    tot = 0
    for k, ch in node["children"].items():
        if k == name:
            tot += ch["wall_ns"]
        else:
            tot += _sum_name(ch, name)
    return tot


def _scope_calls(tree: Dict[str, Any]) -> Dict[str, int]:
    return {
        name: sum(int(n.get("calls", 0)) for n in _find_all(tree, name))
        for name in CALL_CHECK_SCOPES
    }


def _sum_elem_by_type(node: Dict[str, Any]) -> Tuple[int, Dict[int, int]]:
    tot = 0
    by_tag: Dict[int, int] = {}
    for tag, _cnt, wns in node.get("elem_by_type", []):
        tot += wns
        by_tag[int(tag)] = by_tag.get(int(tag), 0) + int(wns)
    return tot, by_tag


def _gather_elem_kernels(node: Dict[str, Any], by_tag: Dict[int, int]) -> int:
    tot = 0
    for scope_name in ("elem.tangent", "elem.residual", "elem.update"):
        for sn in _find_all(node, scope_name):
            k, bt = _sum_elem_by_type(sn)
            tot += k
            for t, w in bt.items():
                by_tag[t] = by_tag.get(t, 0) + w
    return tot


def analyze_tree(tree: Dict[str, Any], *, constraints: str = "Transformation") -> Dict[str, Any]:
    # MPM runs wrap "mpm.a.prepare" + "step" inside "mpm.a.step"
    top_nodes = _find_all(tree, "mpm.a.step")
    if not top_nodes:
        top_nodes = _find_all(tree, "step")
    step_wall = sum(n["wall_ns"] for n in top_nodes) or sum(ch["wall_ns"] for ch in tree["children"].values())
    root_scope = {"wall_ns": step_wall, "calls": 1,
                  "children": {f"s{i}": n for i, n in enumerate(top_nodes)},
                  "elem_by_type": []}

    soe_sym = _sum_name(root_scope, "soe.symbolic")
    soe_fac = _sum_name(root_scope, "soe.factor")
    soe_tri = _sum_name(root_scope, "soe.trisolve")
    soe_cgs = _sum_name(root_scope, "soe.cgs")
    # 260f's fast-scatter map build is assembly cost (inside formTangent): count it with soe.addA.
    fs_build = _sum_name(root_scope, "fastScatter.build")
    soe_adda = _sum_name(root_scope, "soe.addA") + fs_build

    mpm_prep = _sum_name(root_scope, "mpm.a.prepare")

    tag_ns: Dict[int, int] = {}
    elem_kern = _gather_elem_kernels(root_scope, tag_ns)

    def sub_soe(n: Dict[str, Any]) -> int:
        return (_sum_name(n, "soe.symbolic") + _sum_name(n, "soe.factor")
                + _sum_name(n, "soe.trisolve") + _sum_name(n, "soe.cgs") + _sum_name(n, "soe.addA")
                + _sum_name(n, "fastScatter.build"))

    dc_setsize = _sum_name(root_scope, "dc.setSize")
    dc_named_sub = (
        _sum_name(root_scope, "dc.numberDOF")
        + _sum_name(root_scope, "dc.handle")
        + _sum_name(root_scope, "dc.clearAll")
        + _sum_name(root_scope, "dc.algorithm")
        + sum(
            n["wall_ns"] - _gather_elem_kernels(n, {}) - sub_soe(n)
            for n in _find_all(root_scope, "dc.integrator")
        )
    )
    dc_other = sum(
        n["wall_ns"] - _gather_elem_kernels(n, {}) - sub_soe(n)
        for n in _find_all(root_scope, "domainChanged")
    ) - dc_setsize - dc_named_sub

    dof_tan = sum(n["wall_ns"] - sub_soe(n) for n in _find_all(root_scope, "dof.tangent"))
    tan_other = sum(
        n["wall_ns"] - _gather_elem_kernels(n, {}) - sub_soe(n)
        for n in _find_all(root_scope, "formTangent")
    ) - dof_tan
    ls_other = sum(
        n["wall_ns"] - sub_soe(n)
        for n in _find_all(root_scope, "linearSolve")
    )
    conv_test = _sum_name(root_scope, "convTest")

    newstep_rem = sum(n["wall_ns"] - _gather_elem_kernels(n, {}) - sub_soe(n)
                      for n in _find_all(root_scope, "newStep"))
    unbal_other = sum(n["wall_ns"] - _gather_elem_kernels(n, {})
                      for n in _find_all(root_scope, "formUnbalance"))
    upd_rem = sum(n["wall_ns"] - _gather_elem_kernels(n, {}) - sub_soe(n)
                  for n in _find_all(root_scope, "update"))

    # Finding 3: TransformationConstraintHandler::enforceSPs() updates constrained
    # elements inside newStep and update (outside elem.update). Give it its own
    # named column (`upd_constrained`) on Transformation decks so resolved enforceSPs
    # time does not count as an unexplained remainder, while non-Transformation decks
    # still surface any unbucketed newStep/update time as unexplained.
    if constraints == "Transformation":
        upd_constrained = newstep_rem + upd_rem
        newstep_other = 0
        upd_other = 0
    else:
        upd_constrained = 0
        newstep_other = newstep_rem
        upd_other = upd_rem

    commit_elem = _sum_name(root_scope, "commit.elements")
    commit_rec = _sum_name(root_scope, "commit.record")
    commit_other = sum(
        n["wall_ns"] - _sum_name(n, "commit.elements") - _sum_name(n, "commit.record")
        for n in _find_all(root_scope, "commit")
    )

    # Never clamp! Compute exact residual = step_wall - sum(disjoint accounted parts)
    disjoint_ns = {
        "soe.symbolic": soe_sym,
        "soe.factor": soe_fac,
        "soe.trisolve": soe_tri,
        "soe.cgs": soe_cgs,
        "soe.addA": soe_adda,
        "elem_kernel": elem_kern,
        "mpm.a.prepare": mpm_prep,
        "upd_constrained": upd_constrained,
        "dc.setSize": dc_setsize,
        "dc.named": dc_named_sub,
        "dof.tangent": dof_tan,
        "ls_other": ls_other,
        "convTest": conv_test,
        "tan_other": tan_other,
        "newStep_other": newstep_other,
        "unbal_other": unbal_other,
        "upd_other": upd_other,
        "dc_other": dc_other,
        "commit.elements": commit_elem,
        "commit.record": commit_rec,
        "commit_other": commit_other,
    }
    accounted_ns = sum(disjoint_ns.values())
    residual_ns = step_wall - accounted_ns
    overcount_ratio = (accounted_ns / step_wall) if step_wall > 0 else 0.0
    if overcount_ratio > 1.005:
        raise RuntimeError(
            f"Scope accounting overcount detected: accounted/step_wall = {100 * overcount_ratio:.2f}% (> 100.5%); "
            f"residual_ns={residual_ns}, parts={disjoint_ns}"
        )

    shares = {k: (v / step_wall if step_wall > 0 else 0.0) for k, v in disjoint_ns.items()}
    shares["residual"] = residual_ns / step_wall if step_wall > 0 else 0.0
    shares["formTangent_all"] = _sum_name(root_scope, "formTangent") / step_wall if step_wall > 0 else 0.0
    shares["fs_build"] = fs_build / step_wall if step_wall > 0 else 0.0
    shares["sanisand_sub_ns"] = _sum_name(root_scope, "sanisand.sasME.substeps") / step_wall if step_wall > 0 else 0.0
    tag_shares = {t: (w / step_wall if step_wall > 0 else 0.0) for t, w in tag_ns.items()}
    return {
        "shares": shares,
        "tag_shares": tag_shares,
        "step_wall_ns": step_wall,
        "overcount_ratio": overcount_ratio,
        "calls": _scope_calls(tree),
    }


def _med_spread(vals: List[float]) -> Tuple[float, float, float]:
    s = sorted(vals)
    return statistics.median(s), s[0], s[-1]


def _dump_tree_str(node: Dict[str, Any], name: str = "root", pad: str = "") -> List[str]:
    w = node["wall_ns"] / 1e9
    eb = ", ".join(f"{t}:n={c}:{wns / 1e9:.4f}s" for t, c, wns in node.get("elem_by_type", []))
    eb_s = f" [{eb}]" if eb else ""
    lines = []
    if w >= 0.001 or not pad:
        lines.append(f"{pad}{name}: {w:.4f}s (c={node['calls']}){eb_s}")
    for k, ch in node["children"].items():
        lines.extend(_dump_tree_str(ch, k, pad + "  "))
    return lines


def _eligible_elem_kernel_covered(tags: Dict[int, float], fam: str) -> float:
    """Return ONLY the `elem_kernel` share targeted by eligible Wave-1 packages on `fam`.

    Must NOT subtract non-element phases (e.g. `soe.factor` from 260a, `soe.trisolve`
    or `commit.elements` / `formTangent_all` from 260b) from `sh['elem_kernel']`.
    """
    covered = 0.0
    if fam in ("D3-CentralDifferenceLadruno", "D3-ExplicitBathe"):
        covered += tags.get(33023, 0.0)  # 260b: LadrunoCPML
    if fam == "D1b-Brick-Concrete3D" and "260c2" not in CFG["in_baseline"]:
        covered += tags.get(33002, 0.0)  # 260c2: LadrunoBrick (Concrete3D)
    return covered


def _compute_coverage_gaps(rows: List[Dict[str, Any]]) -> List[str]:
    """Finding 4: derive coverage gaps (>= 10% phase not targeted by any eligible package)
    directly from `rows` rather than hard-coded strings."""
    gaps: List[str] = []
    for r in rows:
        sh = r["shares"]
        tags = r["tag_shares"]
        fam = r["family"]
        lbl = r["label"]
        # 1. upd_constrained >= 10% (TransformationConstraintHandler::enforceSPs)
        if sh["upd_constrained"] >= 0.10:
            gaps.append(
                f"`{lbl}` `upd_constrained` = {100 * sh['upd_constrained']:.1f}% "
                f"(`TransformationConstraintHandler::enforceSPs` — no WP-260 package targets it; "
                f"depends on `constraints Transformation`)"
            )
        # 2. mpm.a.prepare >= 10% (MPM program #1075)
        if sh["mpm.a.prepare"] >= 0.10:
            gaps.append(
                f"`{lbl}` `mpm.a.prepare` = {100 * sh['mpm.a.prepare']:.1f}% "
                f"(MPM host work — owned by program `#1075`, outside WP-260)"
            )
        # 3. commit.record >= 10% (recorders)
        if sh["commit.record"] >= 0.10:
            gaps.append(
                f"`{lbl}` `commit.record` = {100 * sh['commit.record']:.1f}% "
                f"(recorders — outside WP-260)"
            )
        # 4. Dominant elem_kernel tag >= 10% not covered by any eligible package on this deck
        covered_elem = _eligible_elem_kernel_covered(tags, fam)
        uncovered_elem = max(0.0, sh["elem_kernel"] - covered_elem)
        if uncovered_elem >= 0.10:
            covered_tags = set()
            if fam in ("D3-CentralDifferenceLadruno", "D3-ExplicitBathe"):
                covered_tags.add(33023)
            if fam == "D1b-Brick-Concrete3D" and "260c2" not in CFG["in_baseline"]:
                covered_tags.add(33002)
            uncov_tags = {t: v for t, v in tags.items() if t not in covered_tags}
            dom_tag = (
                max(uncov_tags.items(), key=lambda kv: kv[1])[0]
                if uncov_tags else (max(tags.items(), key=lambda kv: kv[1])[0] if tags else None)
            )
            tname = TAG_NAMES.get(dom_tag, f"tag{dom_tag}") if dom_tag is not None else "elem_kernel"
            owner = (
                "; its threading is `260f`'s (unranked)" if dom_tag in TAGS_260F_THREADING else ""
            )
            if dom_tag in SHELL_THREADING:
                owner = f"; {SHELL_THREADING[dom_tag]}"
            if CFG["loop_chunk"] > 0:
                k = max_loop_threads(r["nelm"], CFG["threads"], CFG["loop_chunk"])
                if k <= 1:
                    owner = (f"; threading cannot help it: {r['nelm']} elements in chunks of "
                             f"{CFG['loop_chunk']} make one chunk")
                elif dom_tag in TAGS_260F_THREADING and "260f" in CFG["in_baseline"]:
                    owner = f"; already threaded by `260f` (at most {k} threads)"
            gaps.append(
                f"`{lbl}` uncovered `elem_kernel` ≈ {100 * uncovered_elem:.1f}% "
                f"(dominant `{tname}`; no eligible Wave-1 package covers it{owner})"
            )
        # 5. soe.symbolic / soe.trisolve / soe.cgs >= 10% when no eligible package covers them
        for sk in ("soe.symbolic", "soe.trisolve", "soe.cgs"):
            if sh[sk] >= 0.10:
                if sk == "soe.trisolve" and fam == "D3c-SMS-Consistent":
                    continue  # covered by 260b
                gaps.append(
                    f"`{lbl}` `{sk}` = {100 * sh[sk]:.1f}% (no eligible Wave-1 package targets `{sk}`)"
                )
    return gaps


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", type=Path, default=None, help="temp directory containing .h5 + manifest.json")
    ap.add_argument("--from-json", type=Path, default=None, help="committed results/<sha9> dir (manifest.json + trees.json)")
    ap.add_argument("--export-json", type=Path, default=None, help="write manifest.json, trees.json, dump_trees.txt here")
    ap.add_argument("--out-results", type=Path, default=OUT_RESULTS)
    ap.add_argument("--out-comment", type=Path, default=None)
    ap.add_argument("--max-load", type=float, default=10.0,
                    help="max host CPU load %% allowed for a deck to be rankable (default: 10.0)")
    ap.add_argument("--dump-trees", action="store_true")
    ap.add_argument("--in-baseline", default="",
                    help="comma-separated packages merged into the timed binary (WP-260w1)")
    ap.add_argument("--measured", type=Path, default=None,
                    help="JSON list of {pkg, deck, size, G, source}: measured whole-run gains (WP-260w1)")
    ap.add_argument("--loop-chunk", type=int, default=0,
                    help="element-loop chunk; caps threading by ceil(nElem/chunk) (WP-260w1; 0 = off)")
    args = ap.parse_args()
    CFG["in_baseline"] = {x.strip() for x in args.in_baseline.split(",") if x.strip()}
    CFG["loop_chunk"] = max(0, args.loop_chunk)
    if args.measured is not None:
        for m in json.loads(args.measured.read_text(encoding="utf-8")):
            CFG["measured"][(m["pkg"], m["deck"], m["size"])] = (float(m["G"]), str(m["source"]))

    if args.from_json:
        src_dir = args.from_json.resolve()
        manifest = json.loads((src_dir / "manifest.json").read_text(encoding="utf-8"))
        trees = json.loads((src_dir / "trees.json").read_text(encoding="utf-8"))
        get_tree = lambda r: trees[r["run_id"]]["tree"]
    else:
        src_dir = (args.dir or DEFAULT_PROF_DIR).resolve()
        manifest = json.loads((src_dir / "manifest.json").read_text(encoding="utf-8"))
        trees_file = src_dir / "trees.json"
        cached_trees = json.loads(trees_file.read_text(encoding="utf-8")) if trees_file.exists() else {}

        def get_tree(r):
            rid = r["run_id"]
            if rid in cached_trees:
                return cached_trees[rid]["tree"]
            t = _load_h5_tree(Path(r["h5"]), rid)
            cached_trees[rid] = {"tree": t, "series_wall_ms": r.get("series_wall_ms", [])}
            return t

    if args.dump_trees:
        seen = set()
        for rec in manifest["records"]:
            if not rec.get("ok") or rec["mode"] != "1t_deep":
                continue
            key = (rec["deck"], rec.get("size", "S"))
            if key in seen:
                continue
            seen.add(key)
            print(f"=== {rec['deck']}[{rec.get('size', 'S')}] ({rec['wall_s']:.3f}s) ===")
            for ln in _dump_tree_str(get_tree(rec)):
                print(ln)
        return 0

    # Assert SHA consistency between OpenSees.exe and every opensees.pyd record
    CFG["threads"] = int(manifest.get("production_threads", 8) or 8)
    exe_build = manifest.get("exe_build", "")
    ok_recs = [r for r in manifest["records"] if r.get("ok")]
    if not ok_recs:
        raise RuntimeError("No successful records in manifest.json")
    for r in ok_recs:
        if r.get("build_id") != exe_build:
            raise RuntimeError(f"Mixed build SHA! exe={exe_build} vs record {r['run_id']}={r.get('build_id')}")

    if args.export_json:
        exp = args.export_json.resolve()
        exp.mkdir(parents=True, exist_ok=True)
        for r in ok_recs:
            get_tree(r)
        (exp / "manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
        if not args.from_json:
            (exp / "trees.json").write_text(json.dumps(cached_trees, indent=1), encoding="utf-8")
        dt_lines = []
        seen = set()
        for r in ok_recs:
            if r["mode"] == "1t_deep" and (r["deck"], r.get("size", "S")) not in seen:
                seen.add((r["deck"], r.get("size", "S")))
                dt_lines.append(f"=== {r['deck']}[{r.get('size', 'S')}] ===")
                dt_lines.extend(_dump_tree_str(get_tree(r)))
        (exp / "dump_trees.txt").write_text("\n".join(dt_lines) + "\n", encoding="utf-8")

    # Group by (deck, size, mode)
    by_dsm: Dict[Tuple[str, str, str], List[Dict[str, Any]]] = {}
    for r in ok_recs:
        by_dsm.setdefault((r["deck"], r.get("size", "S"), r["mode"]), []).append(r)

    combos = sorted({(k[0], k[1]) for k in by_dsm})
    share_keys = [
        "soe.symbolic", "soe.factor", "soe.trisolve", "soe.cgs", "soe.addA",
        "elem_kernel", "mpm.a.prepare", "upd_constrained",
        "dc.setSize", "dc.named", "dof.tangent", "ls_other", "convTest",
        "tan_other", "newStep_other", "unbal_other", "upd_other", "dc_other",
        "commit.elements", "commit.record", "commit_other",
        "residual", "formTangent_all", "sanisand_sub_ns", "fs_build",
    ]
    unexplained_keys = ("upd_other", "newStep_other", "unbal_other", "dc_other", "tan_other", "ls_other", "commit_other")
    rows: List[Dict[str, Any]] = []
    unexplained_flags = []
    not_rankable_notes = []

    for d, sz in combos:
        r1d = by_dsm.get((d, sz, "1t_deep"), [])
        r1c = by_dsm.get((d, sz, "1t_coarse"), [])
        rnc = by_dsm.get((d, sz, "nt_coarse"), [])
        if not r1d or not r1c or not rnc:
            continue

        # Legacy manifest compatibility: infer constraint handler if missing
        c_handler = r1d[0].get("constraints")
        if not c_handler:
            c_handler = "Plain" if r1d[0]["family"] in ("D4-MPM-ModeA", "D5-MCFT-2CLD12") else "Transformation"

        parsed1 = [analyze_tree(get_tree(r), constraints=c_handler) for r in r1d]
        med_sh = {k: statistics.median([p["shares"][k] for p in parsed1]) for k in share_keys}
        all_tags = {t for p in parsed1 for t in p["tag_shares"]}
        med_tags = {t: statistics.median([p["tag_shares"].get(t, 0.0) for p in parsed1]) for t in all_tags}
        tag_desc = ", ".join(
            f"{TAG_NAMES.get(t, f'tag{t}')}({t})={100.0 * sh:.1f}%"
            for t, sh in sorted(med_tags.items(), key=lambda kv: -kv[1])
            if sh >= 0.005
        ) or "-"

        w1d = _med_spread([r.get("steady_wall_s", r["wall_s"]) for r in r1d])
        w1c = _med_spread([r.get("steady_wall_s", r["wall_s"]) for r in r1c])
        wnc = _med_spread([r.get("steady_wall_s", r["wall_s"]) for r in rnc])
        deep_ovh = w1d[0] / w1c[0] if w1c[0] > 0 else 0.0
        scale = w1c[0] / wnc[0] if wnc[0] > 0 else 0.0

        # Finding 1 + Finding 3 rankability gates
        reasons: List[str] = []
        if deep_ovh < 0.95:
            reasons.append(f"deep_ovh={deep_ovh:.2f}x<0.95")

        # Compare scope call counts across ALL records of all three modes
        mode_calls = {
            "1t_deep": [_scope_calls(get_tree(r)) for r in r1d],
            "1t_coarse": [_scope_calls(get_tree(r)) for r in r1c],
            "nt_coarse": [_scope_calls(get_tree(r)) for r in rnc],
        }
        ref_calls = mode_calls["1t_deep"][0]
        call_diffs = []
        for mname, clist in mode_calls.items():
            for ci, cdict in enumerate(clist):
                for sc in CALL_CHECK_SCOPES:
                    if cdict[sc] != ref_calls[sc]:
                        call_diffs.append(f"{mname}[r{ci}].{sc}={cdict[sc]}!={ref_calls[sc]}")
        if call_diffs:
            reasons.append("call-count mismatch: " + "; ".join(call_diffs[:3]))

        if abs(med_sh["residual"]) > 0.005:
            reasons.append(f"|residual|={100 * med_sh['residual']:+.2f}%>0.5%")

        for fn in unexplained_keys:
            if med_sh[fn] > 0.05:
                unexplained_flags.append(f"`{d}[{sz}]` `{fn}` = {100 * med_sh[fn]:.1f}%")
                reasons.append(f"unresolved {fn}={100 * med_sh[fn]:.1f}%>5%")

        all_recs = r1d + r1c + rnc
        n_recs = len(all_recs)
        before_loads = [r["cpu_load_before_pct"] for r in all_recs if r.get("cpu_load_before_pct") is not None]
        after_loads = [r["cpu_load_after_pct"] for r in all_recs if r.get("cpu_load_after_pct") is not None]
        during_loads = [r["cpu_load_during_ext_pct"] for r in all_recs if r.get("cpu_load_during_ext_pct") is not None]
        miss_before = n_recs - len(before_loads)
        miss_after = n_recs - len(after_loads)
        miss_during = n_recs - len(during_loads)
        max_before = max(before_loads) if before_loads else None
        max_after = max(after_loads) if after_loads else None
        max_during = max(during_loads) if during_loads else None
        present_maxes = [v for v in (max_before, max_after, max_during) if v is not None]
        max_load = max(present_maxes) if present_maxes else None

        if miss_before > 0:
            reasons.append(f"cpu_load_before=missing on {miss_before}/{n_recs} records")
        if max_before is not None and max_before > args.max_load:
            reasons.append(f"cpu_load_before={max_before:.1f}%>{args.max_load:.1f}%")

        if miss_after > 0:
            reasons.append(f"cpu_load_after=missing on {miss_after}/{n_recs} records")
        if max_after is not None and max_after > args.max_load:
            reasons.append(f"cpu_load_after={max_after:.1f}%>{args.max_load:.1f}%")

        if during_loads and miss_during > 0:
            reasons.append(f"cpu_load_during_ext=missing on {miss_during}/{n_recs} records")
        if during_loads and max_during is not None and max_during > args.max_load:
            reasons.append(f"cpu_load_during_ext={max_during:.1f}%>{args.max_load:.1f}%")

        rankable = len(reasons) == 0
        if not rankable:
            not_rankable_notes.append(f"`{d}[{sz}]`: " + ", ".join(reasons))

        step1_vals = [r["step1_wall_s"] for r in r1d if r.get("step1_wall_s") is not None]
        s1_med = statistics.median(step1_vals) if step1_vals else None
        s1_sym_vals = [r["step1_soe_symbolic_s"] for r in r1d if r.get("step1_soe_symbolic_s") is not None]
        s1_fac_vals = [r["step1_soe_factor_s"] for r in r1d if r.get("step1_soe_factor_s") is not None]

        rows.append({
            "deck": d, "size": sz, "label": f"{d}[{sz}]", "family": r1d[0]["family"],
            "constraints": c_handler,
            "nsteps": r1d[0]["nsteps"], "nelm": r1d[0]["nelm"], "ndof": r1d[0].get("ndof_est", 0),
            "shares": med_sh, "tag_shares": med_tags, "tag_desc": tag_desc,
            "w1d": w1d, "w1c": w1c, "wnc": wnc,
            "deep_ovh": deep_ovh, "scale": scale,
            "max_load_before": max_before, "max_load_after": max_after,
            "max_load_during": max_during, "max_load": max_load,
            "threaded": rnc[0].get("threaded", "unknown"),
            "rankable": rankable, "not_rankable_reasons": reasons,
            "calls": ref_calls,
            "step1_wall_s": s1_med,
            "step1_soe_symbolic_s": statistics.median(s1_sym_vals) if s1_sym_vals else None,
            "step1_soe_factor_s": statistics.median(s1_fac_vals) if s1_fac_vals else None,
        })

    # Per-deck p/s/G matrix (Rule 2); ONLY rankable decks participate in ranking/picks
    rankable_rows = [r for r in rows if r["rankable"]]
    has_L = {r["deck"] for r in rankable_rows if r["size"] == "L"}
    matrix_rows = []
    for pkg, tier, rstatus, blocker, hyp, s_r2, src, p_desc, pfn in _specs():
        deck_cells = {}
        best_G = 1.0
        best_p = 0.0
        best_lbl = "-"
        for r in rows:
            if not r["rankable"]:
                deck_cells[r["label"]] = "N/R"
                continue
            if pfn is None or rstatus in ("not phase-rankable", "not eligible (Wave 3)"):
                deck_cells[r["label"]] = "-"
                continue
            p = max(0.0, min(1.0, float(pfn(r["shares"], r["tag_shares"], {"family": r["family"]}))))
            meas = CFG["measured"].get((pkg, r["deck"], r["size"]))
            if meas is not None and rstatus != "merged":
                g, msrc = meas
                deck_cells[r["label"]] = f"{100 * p:.1f}% / measured {g:.2f}x ({msrc})"
                is_rank_size = (r["size"] == "L") or (r["deck"] not in has_L)
                if is_rank_size and g > best_G:
                    best_G, best_p, best_lbl = g, p, r["label"]
                continue
            if rstatus == "merged":
                deck_cells[r["label"]] = f"{100 * p:.1f}% / in baseline" if p > 0.0 else "0.0%"
                if meas is not None:
                    deck_cells[r["label"]] += f"; measured {meas[0]:.2f}x ({meas[1]})"
            elif s_r2 is not None and p > 0.0:
                g = 1.0 / ((1.0 - p) + (p / s_r2))
                deck_cells[r["label"]] = f"{100 * p:.1f}% / {g:.2f}x"
                is_rank_size = (r["size"] == "L") or (r["deck"] not in has_L)
                if is_rank_size and g > best_G:
                    best_G, best_p, best_lbl = g, p, r["label"]
            elif p > 0.0:
                deck_cells[r["label"]] = f"{100 * p:.1f}% / unranked"
            else:
                deck_cells[r["label"]] = "0.0%"
        passes = (rstatus == "eligible") and (best_p >= 0.10) and (best_G >= 1.10)
        matrix_rows.append({
            "pkg": pkg, "tier": tier, "status": rstatus, "blocker": blocker,
            "hyp": hyp, "s": s_r2, "source": src, "p_desc": p_desc,
            "best_p": best_p, "best_G": best_G, "best_lbl": best_lbl,
            "passes": passes, "cells": deck_cells,
        })

    # Format 5-part deliverable (`wp-briefs.md` §5)
    def _fmt_load_stats(vals: List[float]) -> str:
        return (
            f"min={min(vals):.1f}%, med={statistics.median(vals):.1f}%, max={max(vals):.1f}%"
            if vals else "not recorded"
        )

    before_all = [r["cpu_load_before_pct"] for r in ok_recs if r.get("cpu_load_before_pct") is not None]
    after_all = [r["cpu_load_after_pct"] for r in ok_recs if r.get("cpu_load_after_pct") is not None]
    during_all = [r["cpu_load_during_ext_pct"] for r in ok_recs if r.get("cpu_load_during_ext_pct") is not None]
    probe_parts = [f"before: `{_fmt_load_stats(before_all)}`", f"after: `{_fmt_load_stats(after_all)}`"]
    if during_all:
        probe_parts.append(f"during_ext: `{_fmt_load_stats(during_all)}`")

    ran_d1_by_pair = {(r["deck"], r["size"]): r for r in rows if r["size"] != "smoke"}
    present_d1_set = {
        (r["deck"], r["size"]) for r in rows if r["size"] != "smoke" and r["rankable"]
    }
    present_d1_pairs = [p for p in EXPECTED_D1_DECK_SIZES if p in present_d1_set]
    not_rankable_d1_items = [
        f"`{d}[{s}]` ({', '.join(ran_d1_by_pair[(d, s)]['not_rankable_reasons'])})"
        for d, s in EXPECTED_D1_DECK_SIZES
        if (d, s) in ran_d1_by_pair and (d, s) not in present_d1_set
    ]
    missing_d1_pairs = [
        p for p in EXPECTED_D1_DECK_SIZES
        if p not in present_d1_set and p not in ran_d1_by_pair
    ]
    is_partial = bool(missing_d1_pairs or not_rankable_d1_items)
    present_d1_str = ", ".join(f"`{d}[{s}]`" for d, s in present_d1_pairs) if present_d1_pairs else "none"
    missing_d1_str = ", ".join(f"`{d}[{s}]`" for d, s in missing_d1_pairs) if missing_d1_pairs else "none"
    not_rankable_suffix = (
        f" Not rankable: {', '.join(not_rankable_d1_items)}."
        if not_rankable_d1_items
        else ""
    )
    if manifest.get("smoke"):
        mode_tag = "SMOKE"
    elif is_partial:
        mode_tag = "PARTIAL (D9)"
    else:
        mode_tag = "FULL BASELINE"

    md: List[str] = []
    md.append(f"# WP-260 Wave 0 (`260-w0`) — {mode_tag}")
    md.append("")
    if is_partial:
        md.append(
            f"> **Partial (D9): nothing can be picked from this table.** "
            f"Present: {present_d1_str}. Missing: {missing_d1_str}.{not_rankable_suffix}"
        )
        md.append("")
    md.append(f"- **Build commit (`ladrunoBuild` of the standalone binary == every Python-module record):** `{exe_build}`")
    plat = manifest.get("platform")
    if plat:
        md.append(
            f"- **Platform:** `{plat.get('system')} {plat.get('machine')}`, "
            f"`{plat.get('logical_cpus')}` logical CPUs, Python `{plat.get('python')}`"
        )
    md.append(f"- **Environment (`OMP_*`/`KMP_*`/`MKL_*`/`LADRUNO_*`):** `{json.dumps(manifest.get('parent_env', {}))}`")
    md.append(f"- **Affinity arg:** `{manifest.get('affinity_arg', 'none')}` | **Production threads:** `{manifest.get('production_threads', 8)}`")
    md.append(f"- **Host CPU load gate (`--max-load`):** `<= {args.max_load:.1f}%` (fail-closed on `cpu_load_before_pct`, `cpu_load_after_pct`, and `cpu_load_during_ext_pct` when present)")
    md.append(f"- **Per-run CPU load probes:** {' | '.join(probe_parts)}")
    md.append("- **Step-1 exclusion (Finding 2):** step 1 runs BEFORE `profiler reset/start`, so step-1 symbolic/first-touch/D2 one-off factor costs are excluded from BOTH wall times AND rollup phase shares (and reported separately below).")
    md.append(f"- **Accounting & rankability gates (Findings 1 & 3, brief §6):** `residual = step_wall - accounted` is NEVER clamped (`sum > 100.5%` fails hard). Any deck with `deep_ovh < 0.95`, mode call-count mismatch, `|residual| > 0.5%`, unresolved remainder `> 5.0%`, or host CPU load `> {args.max_load:.1f}%` (or missing) is marked `NO` (not rankable) and excluded from ranking.")
    d2v = manifest.get("d2_verify")
    if d2v is None and args.from_json is not None and (args.from_json / "d2_verify.json").exists():
        d2v = json.loads((args.from_json / "d2_verify.json").read_text(encoding="utf-8"))
    if d2v:
        md.append(
            f"- **D2 `Linear -factorOnce` vs `Newton` ({d2v.get('size', 'smoke')} deck):** "
            f"`max|u|={d2v['max_u']:.6e}`, `max|du|={d2v['max_du']:.6e}` (source: {d2v.get('source', 'manifest')})"
        )
    limits = []
    serial = [r for r in rows if str(r["threaded"]).startswith("no (refused")]
    if serial:
        slow = [r for r in serial if round(r["scale"], 2) < 1.0]
        limits.append(
            "`nt_coarse` ran the element loop serially on "
            + ", ".join(f"`{r['label']}`" for r in serial)
            + ": their element types are not on the ADR-192 thread-safe allowlist, so `1tc/ntc` there measures "
            "MKL/solver threading only (opting the elements in is `260f`'s scope)"
            + (
                "; it is below 1.00x on " + ", ".join(f"`{r['label']}` ({r['scale']:.2f}x)" for r in slow)
                if slow else ""
            )
            + "."
        )
    extra = [r for r in rows if (r["deck"], r["size"]) in EXTRA_DECK_SIZES]
    if extra:
        limits.append(
            "Outside the 13 D1 pairs, ranked but not required for completeness: "
            + ", ".join(f"`{r['label']}`" for r in extra)
            + ". `d6a`/`d6b` are one layered RC-shell wall (IMPL-EX `ASDConcrete3D` + `PlateRebar`), "
            "monotonic push past cracking, with `ASDShellQ4` and `ShellNLDKGQ`."
        )
        lost = [f"`{d}[{sz}]`" for d, sz in EXTRA_DECK_SIZES
                if (d, sz) not in {(r["deck"], r["size"]) for r in extra}]
        if lost:
            limits.append("Shell decks that did not run: " + ", ".join(lost) + ".")
    merged = [s[0] for s in _specs() if s[2] == "merged"]
    # WP-260w2: --in-baseline names with no PACKAGE_SPECS row (260f2, 260q, ...) are merged too;
    # list them, in the order given. Only names outside the table add text, so the older tables
    # (whose --in-baseline named table rows only) regenerate byte-identically.
    spec_pkgs = {sp[0] for sp in PACKAGE_SPECS}
    merged += sorted(p for p in CFG["in_baseline"] if p not in spec_pkgs)
    if merged:
        limits.append(
            "Already in this binary, so not ranked: " + ", ".join(f"`{m}`" for m in merged)
            + ". The shares are what is left after them."
        )
    fsb = [r for r in rows if r["shares"].get("fs_build", 0.0) > 0.0005]
    if fsb:
        limits.append(
            "`soe.addA` includes `fastScatter.build`, "
            + ("260f2's (Contract #4 `LadrunoFastScatter`)" if "260f2" in CFG["in_baseline"] else "260f's")
            + " per-step scatter-map build: "
            + ", ".join(f"`{r['label']}` {100 * r['shares']['fs_build']:.1f}%" for r in fsb) + "."
        )
    if CFG["loop_chunk"] > 0:
        capped = [(r, max_loop_threads(r["nelm"], CFG["threads"], CFG["loop_chunk"])) for r in rows]
        capped = [(r, k) for r, k in capped if k < CFG["threads"]]
        if capped:
            limits.append(
                f"Element loops are handed out in chunks of {CFG['loop_chunk']}, so a deck with few "
                "elements cannot use every thread: "
                + ", ".join(f"`{r['label']}` ({r['nelm']} elements: at most {k} thread{'s' if k > 1 else ''})"
                            for r, k in capped)
                + ": threading its element loop cannot speed it up past that."
            )
    if CFG["measured"]:
        limits.append(
            "Measured whole-run gains replace projections where they exist "
            "(`measured G (source)` in section 4); a projection is an estimate from profiled shares."
        )
    if plat and str(plat.get("system", "")).lower() != "windows":
        limits.append(
            f"Timed on {plat.get('system')}, not Windows: costs that exist only in the Windows toolchain "
            "(`260e`: the `vcomp` dual OpenMP pool, CRT heap contention, `/GL /LTCG`) are not visible here."
        )
    if limits:
        md.append("- **Limits of this table:**")
        for lim in limits:
            md.append(f"  - {lim}")
    md.append("")

    # Part 1: Phase-share table
    md.append("## 1. Phase-Share Table (`1t_deep`) & 3-Mode Wall Times")
    md.append("")
    md.append("| Deck[Size] | DOF~ | Steps | `soe.sym` | `soe.fac` | `soe.tri` | `soe.cgs` | `soe.addA` | `elem_kern` | `mpm.a.prep` | `upd_constr` | `dc.setSz` | `dc.named` | `unbal_o` | `cmt_el` | `cmt_rec` | `residual` | `1t_deep` | `1t_coarse` | `nt_coarse` | `deep_ovh` | `1tc/ntc` | `threaded?` | `max_load` | `rankable?` |")
    md.append("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|---|")
    for r in rows:
        sh = r["shares"]
        rk = "YES" if r["rankable"] else "NO"
        ml = f"{r['max_load']:.1f}%" if r["max_load"] is not None else "missing"
        md.append(
            f"| `{r['label']}` | {r['ndof']} | {r['nsteps']} "
            f"| {100 * sh['soe.symbolic']:.1f}% | {100 * sh['soe.factor']:.1f}% | {100 * sh['soe.trisolve']:.1f}% "
            f"| {100 * sh['soe.cgs']:.1f}% | {100 * sh['soe.addA']:.1f}% | {100 * sh['elem_kernel']:.1f}% "
            f"| {100 * sh['mpm.a.prepare']:.1f}% | {100 * sh['upd_constrained']:.1f}% | {100 * sh['dc.setSize']:.1f}% "
            f"| {100 * sh['dc.named']:.1f}% | {100 * sh['unbal_other']:.1f}% | {100 * sh['commit.elements']:.1f}% "
            f"| {100 * sh['commit.record']:.1f}% | {100 * sh['residual']:+.2f}% "
            f"| {r['w1d'][0]:.3f}s [{r['w1d'][1]:.3f}..{r['w1d'][2]:.3f}] "
            f"| {r['w1c'][0]:.3f}s [{r['w1c'][1]:.3f}..{r['w1c'][2]:.3f}] "
            f"| {r['wnc'][0]:.3f}s [{r['wnc'][1]:.3f}..{r['wnc'][2]:.3f}] "
            f"| {r['deep_ovh']:.2f}x | {r['scale']:.2f}x | {r['threaded']} | {ml} | {rk} |"
        )
    md.append("")
    md.append("**`elem_by_type` breakdown:** " + " ; ".join(f"`{r['label']}`: {r['tag_desc']}" for r in rows))
    md.append("")
    load_items = []
    for r in rows:
        b_s = f"{r['max_load_before']:.1f}%" if r["max_load_before"] is not None else "missing"
        a_s = f"{r['max_load_after']:.1f}%" if r["max_load_after"] is not None else "missing"
        d_s = f", during_ext={r['max_load_during']:.1f}%" if r["max_load_during"] is not None else ""
        load_items.append(f"`{r['label']}`: before={b_s}, after={a_s}{d_s}")
    md.append(f"**Per-deck max host CPU load (threshold <= {args.max_load:.1f}%):** " + " ; ".join(load_items))
    md.append("")

    # Step-1 one-off summary (Finding 2: report D2's one-off factor time separately)
    s1_items = []
    for r in rows:
        if r["step1_wall_s"] is not None:
            extra = ""
            if r["step1_soe_symbolic_s"] is not None or r["step1_soe_factor_s"] is not None:
                extra = (
                    f" (`soe.symbolic`={r['step1_soe_symbolic_s']:.4f}s, "
                    f"`soe.factor`={r['step1_soe_factor_s']:.4f}s — one-off `Linear -factorOnce`)"
                )
            s1_items.append(f"`{r['label']}`: {r['step1_wall_s']:.4f}s{extra}")
    if s1_items:
        md.append("**Step-1 one-off costs (excluded from steady-state shares & wall times):** " + " ; ".join(s1_items))
        md.append("")

    if not_rankable_notes:
        md.append("> **NOT RANKABLE decks (excluded from §4 ranking & §5 picks):** " + " | ".join(not_rankable_notes))
        md.append("")
    if unexplained_flags:
        md.append("> **Unexplained remainders > 5 % (see `dump_trees.txt`):** " + ", ".join(unexplained_flags))
        md.append("")

    # Part 2: Size trend (S vs L)
    md.append("## 2. Size Trend (`p` at S vs L)")
    md.append("")
    by_deck = {}
    for r in rows:
        by_deck.setdefault(r["deck"], {})[r["size"]] = r
    trend_rows = [d for d, smap in sorted(by_deck.items()) if "S" in smap and "L" in smap]
    if trend_rows:
        md.append("| Deck | `p_solver` S (`sym+fac+tri+cgs`) | `p_solver` L | `p_elem` S (`elem_kern`) | `p_elem` L |")
        md.append("|---|---:|---:|---:|---:|")
        for d in trend_rows:
            s_r, l_r = by_deck[d]["S"], by_deck[d]["L"]
            ps_s = sum(s_r["shares"][k] for k in ("soe.symbolic", "soe.factor", "soe.trisolve", "soe.cgs"))
            ps_l = sum(l_r["shares"][k] for k in ("soe.symbolic", "soe.factor", "soe.trisolve", "soe.cgs"))
            md.append(f"| `{d}` | {100 * ps_s:.1f}% | {100 * ps_l:.1f}% | {100 * s_r['shares']['elem_kernel']:.1f}% | {100 * l_r['shares']['elem_kernel']:.1f}% |")
    else:
        md.append("_Only one size present in this run (smoke/partial run); full S vs L table prints once S and L both run._")
    md.append("")

    # Part 3: Phase -> package map + data-driven coverage gaps (Finding 4)
    md.append("## 3. Phase -> Package Map & Coverage Gaps")
    md.append("")
    md.append("- **`soe.{symbolic,factor,trisolve,cgs}`** -> `260a` (`soe.factor` on Pardiso via opt-in `iparm`; `soe.addA`/`dc.setSize` on MUMPS only), `260g` (mixed-precision IR, unranked), `260m` (AMG, Wave 3).")
    md.append("- **`soe.addA`** -> `260a` (MUMPS only), `260f` (persistent assembly/fast scatter, unranked).")
    md.append("- **`elem_by_type`** -> `260c1` (`LogStrain` finite-strain, N/A in small-strain D1), `260c2` (`LadrunoConcrete3D` on D1b; `#1154` merged), `260h` (analytic return maps, unranked; `#1153/#1154` merged), `260k` (Wave 3).")
    md.append("- **Explicit `LadrunoCPML` + `commit.elements` + `ExplicitBathe formTangent` + SMS `soe.trisolve`** -> `260b` (merged in #1160 and part of this binary: these shares are what is LEFT after 260b).")
    d1b_rows = [r for r in rows if r["family"] == "D1b-Brick-Concrete3D"]
    d1b_uc_desc = (
        ", ".join(f"`{r['label']}`={100 * r['shares']['upd_constrained']:.1f}%" for r in d1b_rows)
        if d1b_rows else "~29 %"
    )
    md.append(f"- **`upd_constrained` (`TransformationConstraintHandler::enforceSPs`)** -> unbucketed double element update on constrained elements inside `newStep`/`update`. **Handler dependence (Finding 9):** on D1b this share ({d1b_uc_desc}) comes from `constraints Transformation` (fixed base + `equalDOF` top cap); a production D1b using a different constraint handler would not see it.")
    md.append("- **What `260c2`'s `p` is (Finding 5):** `_p_260c2` is the whole `LadrunoBrick` (`33002`) `elem_by_type` share on D1b, across its tangent, residual and update calls. The Concrete3D material fraction inside it is not instrumented, so `p` is neither a lower nor an upper bound on the material share: it counts the tangent/residual calls a stress-only skip may not change, and it leaves out `upd_constrained` (`enforceSPs` re-runs `LadrunoBrick::update()` on constrained elements), which the skip may also change.")
    md.append("- **`mpm.a.prepare`** -> MPM host work (program `#1075`, tracked cleanly in its own column).")
    md.append("- **`commit.record`** -> recorders (outside WP-260; flagged automatically below if >= 10 %).")
    gaps = _compute_coverage_gaps(rankable_rows)
    if gaps:
        md.append("- **Coverage gaps >= 10 % (computed from rankable rows):**")
        for g in gaps:
            md.append(f"  - {g}")
    else:
        md.append("- **Coverage gaps >= 10 % (computed from rankable rows):** none.")
    md.append("")

    # Part 4: Full per-deck p / s / G matrix (brief §4)
    md.append("## 4. Plan §0.5 + Brief §4 Per-Deck Ranking (`p >= 10 %`, `G >= 1.10x`, rule-2 `s`)")
    md.append("")
    deck_hdr = " | ".join(f"`{r['label']}`" for r in rows)
    deck_sep = " | ".join("---:" for _ in rows)
    md.append(f"| Pkg | Tier | Status / Blocker | Plan Hypothesis | Rule-2 `s` | Source | {deck_hdr} | Peak L `p / G` | Gate |")
    md.append(f"|---|---|---|---|---:|---|{deck_sep}|---:|:---:|")
    for mr in matrix_rows:
        s_str = f"{mr['s']:.2f}x" if mr["s"] is not None else "—"
        cells = " | ".join(mr["cells"].get(r["label"], "-") for r in rows)
        if mr["status"] in ("not phase-rankable", "unranked", "not eligible (Wave 3)", "merged"):
            gate = mr["status"]
            peak = "—"
        else:
            gate = "PASS" if mr["passes"] else "BELOW"
            peak = f"{100 * mr['best_p']:.1f}% / **{mr['best_G']:.2f}x** (`{mr['best_lbl']}`)" if mr["best_lbl"] != "-" else "—"
        md.append(
            f"| `{mr['pkg']}` | {mr['tier']} | {mr['blocker']} | {mr['hyp']} | {s_str} | {mr['source']} "
            f"| {cells} | {peak} | {gate} |"
        )
    md.append("")

    # Part 5: Proposed pick (ties: G-BYTE > G-EQUIV > G-OPT, then G descending)
    tier_rank = {"G-BYTE": 0, "G-BYTE+G-OPT": 1, "G-BYTE/G-EQUIV": 2, "G-EQUIV/G-OPT": 3, "G-OPT": 4}
    md.append("## 5. Proposed Pick")
    md.append("")
    if is_partial:
        md.append(f"- No pick: partial table (D9). Missing: {missing_d1_str}.{not_rankable_suffix}")
    else:
        passing = sorted(
            [m for m in matrix_rows if m["passes"]],
            key=lambda m: (-round(m["best_G"], 4), tier_rank.get(m["tier"], 9)),
        )
        if passing:
            unblocked = [m for m in passing if m["blocker"] == "Unblocked"]
            if unblocked:
                md.append("**Immediate unblocked picks (eligible now):**")
                for m in unblocked[:3]:
                    md.append(f"- **`{m['pkg']}`** ({m['tier']}, blocker: {m['blocker']}): peak on `{m['best_lbl']}`, `p = {100 * m['best_p']:.1f}%`, rule-2 `s = {m['s']:.2f}x` -> **`G = {m['best_G']:.2f}x`**.")
            md.append("")
            md.append("**All passing eligible packages (with blockers):**")
            for m in passing[:3]:
                md.append(f"- **`{m['pkg']}`** ({m['tier']}, blocker: {m['blocker']}): peak on `{m['best_lbl']}`, `p = {100 * m['best_p']:.1f}%`, rule-2 `s = {m['s']:.2f}x` -> **`G = {m['best_G']:.2f}x`**.")
        else:
            md.append("- No eligible package cleared both `p >= 10%` and `G >= 1.10x` on rankable decks in this run.")

    text = "\n".join(md) + "\n"
    args.out_results.write_text(text, encoding="utf-8")
    print(f"Wrote {args.out_results}")
    if args.out_comment:
        args.out_comment.parent.mkdir(parents=True, exist_ok=True)
        args.out_comment.write_text(text, encoding="utf-8")
        print(f"Wrote {args.out_comment}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
