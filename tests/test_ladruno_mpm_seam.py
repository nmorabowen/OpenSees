"""WP-232n: the FE-MPM seam of mode A, tied coupling (tests/mpm_seam_interface.md, §13 included).

Bands are those of tests/mpm_seam_verification_plan.md; the oracle is tests/mpm_seam_reference.py.

- N0: `mpm debug seamCheck <scale>` against §8's closed forms and against the oracle (2D, 3D,
  3- and 6-DOF beam nodes, a dropped node, -k auto); the coupled strip step by step against the
  oracle, with a tied node that crosses a cell twice; the carried s and lambda, in 2D from the
  oracle's own state and in 3D by the rules of §2.4-§2.8.
- N1: the off path, bit for bit: the T10 child against its baseline.
- N2, N6, N7, N10, N13: the smallest rung or a small copy of each gate deck. The gates themselves
  run through tests/mpm_seam_decks.py (or test_ladruno_mpm_seam_gates.py). The decks take their
  solver from `seam_system()`: Pardiso where the build has it, else UmfPack; LADRUNO_SEAM_SYSTEM decides.
- N9: each refusal with its message (§1.3, §4.2, §4.3, §5.3, §13).

Skipped only when the build says it does not know `mpm seam`; LADRUNO_REQUIRE_SEAM=1 turns that
into a failure.
"""
from __future__ import annotations

import json
import math
import os
import sys
from pathlib import Path

import pytest

pytestmark = pytest.mark.zone_a

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import mpm_seam_decks as D  # noqa: E402
import mpm_seam_reference as R  # noqa: E402

TAG = 232
FE = 100
_KNOWN: dict = {}


def _ops():
    must = os.environ.get("LADRUNO_REQUIRE_SEAM") == "1"
    try:
        from _testbed import ops
    except Exception as exc:  # pragma: no cover - environment
        if must:
            raise
        pytest.skip(f"opensees module not importable: {exc}")
    if "seam" not in _KNOWN:
        _KNOWN["seam"] = hasattr(ops, "mpm") and D.seam_known(ops)
    if not _KNOWN["seam"]:
        assert not must, "LADRUNO_REQUIRE_SEAM=1, and this opensees build has no `mpm seam`"
        pytest.skip("this opensees build has no `mpm seam` command")
    return ops


def _as_list(v):
    return [float(x) for x in v] if isinstance(v, (list, tuple)) else [float(v)]


def _deck(ops, basis="linear", cells=(3, 3), boxes=((0.0, 0.0, 3.0, 3.0),), fe=(1.25, 1.5),
          fe_ndf=2, mode="implicit", fix_fe=False):
    """§8's harness: 2D, origin (0, 0), h = 1, one particle per cell centre of each box (equal
    mass), FE node 100 at `fe`; ElasticIsotropic E = 1000, nu = 0.25 (§8 F)."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.nDMaterial("ElasticIsotropic", 1, 1000.0, 0.25, 1.0)
    ops.mpm("grid", TAG, "-origin", 0.0, 0.0, "-h", 1.0, "-cells", cells[0], cells[1], "-basis", basis)
    ops.mpm("mode", mode)
    for i, b in enumerate(boxes):
        ops.mpm("body", i + 1, "box", b[0], b[1], b[2], b[3], "-ppc", 1, "-mat", 1, "-rho", 1.0)
    if fe is not None:
        if fe_ndf != 2:
            ops.model("basic", "-ndm", 2, "-ndf", fe_ndf)
        ops.node(FE, fe[0], fe[1])
        if fix_fe:
            ops.fix(FE, *([1] * fe_ndf))


def _analysis(ops, static=False):
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.algorithm("Linear")
    if static:
        ops.integrator("LoadControl", 0.01)
        ops.analysis("Static")
    else:
        ops.integrator("Newmark", 0.5, 0.25)
        ops.analysis("Transient")


def _parse_check(out, nd=2):
    """§6.3: per tie feTag, ndf_c, M, latticeId x M, N (M x ndm), g0, K, s, lambda, P, Kmat."""
    ties, i = [], 0
    while i < len(out):
        fe, ndfc, M = int(out[i]), int(out[i + 1]), int(out[i + 2])
        i += 3
        nr = ndfc + nd * M
        t = {"fe": fe, "ndf": ndfc, "M": M}
        t["ids"] = [int(x) for x in out[i:i + M]]; i += M
        t["N"] = out[i:i + nd * M]; i += nd * M
        t["g0"] = out[i:i + nd]; i += nd
        t["K"] = out[i]; i += 1
        t["s"] = out[i:i + nd]; i += nd
        t["lam"] = out[i:i + nd]; i += nd
        t["P"] = out[i:i + nr]; i += nr
        t["Kmat"] = [out[i + r * nr:i + (r + 1) * nr] for r in range(nr)]; i += nr * nr
        ties.append(t)
    return ties


def _delta(scale, nr):
    return [scale * math.sin(1.7 * j + 0.3) for j in range(nr)]


def _rel(a, b):
    den = max(max((abs(x) for x in b), default=0.0), 1e-300)
    return max((abs(x - y) for x, y in zip(a, b)), default=0.0) / den


# ---------------------------------------------------------------------------- N0
N0_DECKS = {
    # name: (basis, cells, boxes, fe, fe_ndf)
    "A_linear": ("linear", (3, 3), ((0.0, 0.0, 3.0, 3.0),), (1.25, 1.5), 2),
    "A_gimp": ("gimp", (3, 3), ((0.0, 0.0, 3.0, 3.0),), (1.25, 1.5), 2),
    "B_linear_dropped": ("linear", (3, 3), ((0.0, 0.0, 2.0, 1.0), (0.0, 1.0, 1.0, 2.0)), (1.25, 1.5), 2),
    "C_beam": ("linear", (3, 3), ((0.0, 0.0, 3.0, 3.0),), (1.25, 1.5), 3),
    "G_bspline2": ("bspline2", (4, 4), ((0.0, 0.0, 4.0, 4.0),), (2.25, 2.0), 2),
}
SCALE = 1.0e-3


def _seam_check(ops, name):
    basis, cells, boxes, fe, ndf = N0_DECKS[name]
    _deck(ops, basis=basis, cells=cells, boxes=boxes, fe=fe, fe_ndf=ndf)
    assert int(ops.mpm("seam", "s", "-nodes", FE, "-k", 1000.0)) == 1
    ties = _parse_check(_as_list(ops.mpm("debug", "seamCheck", SCALE)))
    assert len(ties) == 1
    return ties[0]


@pytest.mark.parametrize("name", ["A_linear", "A_gimp", "C_beam"])
def test_n0_closed_form_example_a(name):
    """§8 A and C: the 2 x 2 support (ids 14, 15, 20, 21; S = .375, .125, .375, .125), K = 1000,
    g0 = s = lambda = 0, K_elem = 1000 c c^T per component, P = K_elem delta (the tie is linear),
    and the beam node's rotation row and column exactly 0.0."""
    ops = _ops()
    t = _seam_check(ops, name)
    ndf = t["ndf"]
    assert t["fe"] == FE and t["M"] == 4 and t["ids"] == [14, 15, 20, 21]
    S = [0.375, 0.125, 0.375, 0.125]
    assert _rel(t["N"], [s for s in S for _ in range(2)]) <= 1e-15
    assert t["K"] == 1000.0 and t["g0"] == [0.0, 0.0] and t["s"] == [0.0, 0.0] and t["lam"] == [0.0, 0.0]
    nr = ndf + 2 * 4
    c = [1.0] + [-s for s in S]
    dof = lambda p, d: d if p == 0 else ndf + 2 * (p - 1) + d   # noqa: E731
    want = [[0.0] * nr for _ in range(nr)]
    for d in range(2):
        for p in range(5):
            for q in range(5):
                want[dof(p, d)][dof(q, d)] = 1000.0 * c[p] * c[q]
    for r in range(nr):
        assert _rel(t["Kmat"][r], want[r]) <= 1e-14 or max(abs(x) for x in want[r]) == 0.0, r
        if max(abs(x) for x in want[r]) == 0.0:
            assert all(x == 0.0 for x in t["Kmat"][r]), f"row {r} must be exactly zero"
    dl = _delta(SCALE, nr)
    P = [sum(want[r][k] * dl[k] for k in range(nr)) for r in range(nr)]
    assert _rel(t["P"], P) <= 1e-12
    for j in range(2, ndf):                     # C: the rotation's P entry is exactly 0.0
        assert t["P"][j] == 0.0


def test_n0_example_b_dropped_node():
    """§8 B: node 21 dropped (no particle in its cells); N = (3/7, 1/7, 3/7)."""
    ops = _ops()
    t = _seam_check(ops, "B_linear_dropped")
    assert t["M"] == 3 and t["ids"] == [14, 15, 20]
    assert _rel(t["N"], [3 / 7, 3 / 7, 1 / 7, 1 / 7, 3 / 7, 3 / 7]) <= 1e-15


@pytest.mark.parametrize("name", sorted(N0_DECKS))
def test_n0_against_the_oracle(name):
    """N0 (i): the engine's weights, P and Kmat against the oracle at rel 1e-12. The harness hands
    the oracle the deck and the engine's record; it returns its own N, P and Kmat."""
    ops = _ops()
    basis, cells, boxes, fe, ndf = N0_DECKS[name]
    t = _seam_check(ops, name)
    case = {"name": name, "basis": basis, "ndm": 2, "origin": [0.0, 0.0], "h": 1.0,
            "cells": list(cells), "boxes": [list(b) for b in boxes], "x_fe": list(fe), "ndf": ndf,
            "K": 1000.0, "tied": [0, 1], "scale": SCALE, "engine": t}
    ref = R.seam_check(case)
    assert t["ids"] == ref["ids"]
    for key in ("N", "P"):
        assert _rel(t[key], ref[key]) <= 1e-12, key
    assert _rel([x for row in t["Kmat"] for x in row], [x for row in ref["Kmat"] for x in row]) <= 1e-12


@pytest.mark.parametrize("name", sorted(R._N0_SPECS))
def test_n0_oracle_cases(name):
    """N0 (i) and (i-b): every case of the oracle's own list, from explicit particles. 2D and 3D,
    each basis with and without a dropped node, -k auto, -dofs 2, and 3- and 6-DOF beam nodes up
    to nr = 198: support, N, K, P and Kmat at rel 1e-12, every rotational and untied row and
    column exactly 0.0."""
    ops = _ops()
    c = R.n0_case(name)
    nd, e = c["ndm"], c["expect"]
    ops.wipe()
    ops.model("basic", "-ndm", nd, "-ndf", nd)
    m = c["material"]
    ops.nDMaterial("ElasticIsotropic", 1, m["E"], m["nu"], m["rho"])
    ops.mpm("grid", TAG, "-origin", *c["origin"], "-h", c["h"], "-cells", *c["cells"], "-basis", c["basis"])
    ops.mpm("mode", "quasiStatic")
    for i, cell in enumerate(c["particle_cells"]):
        ops.mpm("particle", i + 1, 1, 1, m["rho"], 1.0, "-x", *[v + 0.5 for v in cell], "-lp", *[0.5] * nd,
                "-v", *[0.0] * nd, "-s", *[0.0] * (6 if nd == 3 else 3))
    if c["ndf_c"] != nd:
        ops.model("basic", "-ndm", nd, "-ndf", c["ndf_c"])
    ops.node(FE, *c["x_fe"])
    ops.mpm("seam", "s", "-nodes", FE, *([] if c["dofs"] is None else ["-dofs", *c["dofs"]]), "-k", c["k"])
    t, = R.parse_seamcheck(_as_list(ops.mpm("debug", "seamCheck", c["scale"])), nd)
    assert (t["feTag"], t["ndf_c"], t["M"], t["latticeIds"]) == (FE, c["ndf_c"], e["M"], e["latticeIds"])
    assert not t["g0"].any() and not t["s"].any() and not t["lam"].any()
    for key in ("K", "N", "P", "Kmat"):
        assert R._rel(t[key], e[key]) <= 1e-12, key
    for z in e["zero_dofs"]:
        assert t["P"][z] == 0.0 and not t["Kmat"][z].any() and not t["Kmat"][:, z].any(), z


def _run(ops, name, tmp_path=None, **kw):
    restart = kw.pop("restart_at", None)
    rec = D.run_python(D.build(name, **kw), ops, restart_at=restart, workdir=str(tmp_path or "."))
    assert "stopped" not in rec, f"{rec['name']} stopped at step {len(rec['steps']) + 1}: {rec['stopped']}"
    return rec


@pytest.mark.parametrize("enforce", ["penalty", "al"])
@pytest.mark.parametrize("layout", ["BAR", "CROSSING"])
def test_n0_coupled_steps_against_the_oracle(layout, enforce):
    """N0 (ii), after every step at rel 1e-12: particles, FE displacements, and the tie's support,
    weights, slip, traction and multiplier (in BAR, whose K is `-k auto`, the last three may also
    lie within the plan's round-off floor, 0b). In CROSSING the tied node crosses x = 3 and comes
    back, with a slip 1e-2 h: a wrong commit order, a lost slip, a stale support or a g0 not
    re-captured moves the state by 1e-2 or more (`mpm_seam_reference --selftest` shows it)."""
    e = D.carry_eval(_run(_ops(), "carry", layout=layout, enforce=enforce))
    assert e["gate"], "\n".join(e["bad"])


@pytest.mark.parametrize("enforce", ["penalty", "al"])
@pytest.mark.parametrize("nsteps", [2, 3, 5])
def test_n0_seamcheck_with_carried_state(nsteps, enforce):
    """N0 (i) from a carried state: after 2, 3 (just across x = 3) and 5 steps of CROSSING,
    `seamCheck` against the oracle's own s, lambda, g0, support, P and Kmat."""
    ops = _ops()
    d = D.carry("CROSSING", enforce)
    d["stages"][0]["steps"] = nsteps
    rec = D.run_python(d, ops)
    assert "stopped" not in rec, rec["stopped"]
    t, = R.parse_seamcheck(_as_list(ops.mpm("debug", "seamCheck", SCALE)), 2)
    b = R.Bar(enforce=enforce, layout=R.CROSSING)
    for _ in range(nsteps):
        b.step()
    e = b.seamcheck(SCALE)
    assert t["latticeIds"] == e["ids"]
    assert max(map(abs, e["s"])) > 1e-4 and (enforce == "penalty" or max(map(abs, e["lam"])) > 1.0)
    for key in ("N", "g0", "K", "s", "lam", "P", "Kmat"):
        got = t[key].ravel().tolist() if hasattr(t[key], "ravel") else [t[key]]
        exp = [x for row in e[key] for x in row] if key == "Kmat" else e[key] if key != "K" else [e[key]]
        assert got == exp or _rel(got, exp) <= 1e-12, key


@pytest.mark.parametrize("enforce", ["penalty", "al"])
def test_n0_row_born_on_a_displaced_node(enforce):
    """N0 (i) at a birth after the FE node has moved (§2.4, §2.7): the slip and the multiplier start at
    exactly zero, g0 is the node's displacement, the weights are those of its present position, and P
    holds only what moves from there on. A slip that starts at the displacement would add K u, 86 times
    the largest entry of P."""
    ops = _ops()
    _deck(ops, mode="quasiStatic")
    u, K = [0.1, -0.05], 1.0e6
    for d in (1, 2):
        ops.setNodeDisp(FE, d, u[d - 1], "-commit")
    ops.mpm("seam", "s", "-nodes", FE, "-k", K, "-enforce", enforce)
    t, = _parse_check(_as_list(ops.mpm("debug", "seamCheck", SCALE)))
    assert t["ids"] == [14, 15, 20, 21] and t["K"] == K
    assert t["s"] == [0.0, 0.0] and t["lam"] == [0.0, 0.0] and t["g0"] == u
    S = [0.65 * 0.55, 0.35 * 0.55, 0.65 * 0.45, 0.35 * 0.45]        # at (1.35, 1.45)
    assert _rel(t["N"], [w for w in S for _ in range(2)]) <= 1e-12
    dl = _delta(SCALE, 10)
    g = [dl[d] - sum(S[a] * dl[2 + 2 * a + d] for a in range(4)) for d in range(2)]
    want = [K * g[d] for d in range(2)] + [-S[a] * K * g[d] for a in range(4) for d in range(2)]
    assert _rel(t["P"], want) <= 1e-12


@pytest.mark.parametrize("enforce", ["penalty", "al"])
def test_n0_3d_beam_with_carried_state(enforce):
    """N0 (i-b) from a carried state: three ties of a 6-DOF beam in 3D over four steps and a cell
    crossing. Per step the gap from both sides' nodal displacements, s and lambda as sums,
    t = K(s + g) + lambda, the ties' sum against the load; then P and Kmat of `seamCheck`."""
    e = D.carry_3d_eval(_run(_ops(), "carry_3d", enforce=enforce))
    assert e["gate"], "\n".join(e["bad"])


def test_seam_check_birth_and_ties_record():
    """`mpm debug seam ties` after seamCheck birthed the row: one tie, M = 4, K = 1000."""
    ops = _ops()
    _seam_check(ops, "A_linear")
    ties = _as_list(ops.mpm("debug", "seam", "ties"))
    assert ties[0] == FE and ties[2] == 2 and ties[3] == 4 and ties[4] == 1000.0
    assert len(ties) == 5 + 12 + 4 * (2 + 2)


def test_k_auto_example_f():
    """§8 F: -k auto on A's harness reads D = 1600 at every kept node, K = 1e3 * 1600."""
    ops = _ops()
    _deck(ops, basis="linear")
    ops.mpm("seam", "s", "-nodes", FE)
    t = _parse_check(_as_list(ops.mpm("debug", "seamCheck", SCALE)))[0]
    assert abs(t["K"] - 1.6e6) <= 1e-12 * 1.6e6, t["K"]


# ---------------------------------------------------------------------------- N1
def test_n1_off_path_t10_bit_for_bit(tmp_path):
    """N1: no seam row and no free FE DOF: the 24 single-phase T10 answers against the
    cfe478254 baseline, bit for bit on the baseline's platform (rel 1e-8 elsewhere, reported)."""
    _ops()
    from _testbed.subprocess_run import run_python_script
    out = tmp_path / "t10.json"
    script = ("import runpy, sys; sys.argv = ['mpm_twophase_t10_single.py', '--testbed', %r]; "
              "runpy.run_path(%r, run_name='__main__')" % (str(out), str(HERE / "mpm_twophase_t10_single.py")))
    rc, text = run_python_script(script, cwd=str(HERE), timeout=600)
    assert rc == 0 and out.exists(), "T10 child failed (rc %d):\n%s" % (rc, text[-4000:])
    new = json.loads(out.read_text())
    base = json.loads((HERE / "data" / "mpm" / "twophase" / "t10_baseline_cfe478254.json").read_text())
    cases = [k for k in base if k not in ("build", "platform", "compiler")]
    if sys.platform == base.get("platform"):
        assert [k for k in cases if new.get(k) != base[k]] == []
        return
    worst = 0.0
    for k in cases:
        for f, b in base[k].items():
            worst = max(worst, _rel(new[k][f], b))
    assert worst <= 1e-8, "compiler difference, reported: worst rel %.3e" % worst


def test_n1_no_row_tally_is_empty():
    """With no row the tally counts no rows, ties or refusals after an accepted step."""
    ops = _ops()
    _deck(ops, fe=None)
    ops.mpm("fix", "ymin", "y")
    _analysis(ops)
    ops.mpm("analyze", 1, 0.01)
    tally = _as_list(ops.mpm("debug", "seam"))
    assert len(tally) == 19 and tally[0] == 1.0 and all(x == 0.0 for x in tally[1:]), tally


# ---------------------------------------------------------------------------- the decks' solver
def test_the_decks_take_a_solver_this_build_has(monkeypatch, capfd):
    """Pardiso only where the build knows it (the hosted Linux build does not), else UmfPack, and
    LADRUNO_SEAM_SYSTEM before both. Asking prints nothing and leaves a live analysis as it is."""
    ops = _ops()
    monkeypatch.delenv("LADRUNO_SEAM_SYSTEM", raising=False)
    deck = D.build("n10_fe", ele="SSPquad")
    want = D.run_python(deck, ops)["steps"][-1]["u"]
    deck["stages"][0]["steps"] = 5
    D.run_python(deck, ops)                     # five of ten steps: a live model and its analysis
    D.knows_system.cache_clear()
    capfd.readouterr()
    system = D.seam_system()
    assert D.knows_system("NoSuchSystem") is False
    assert capfd.readouterr() == ("", "")
    assert ops.analyze(5) == 0 and D.PROBES["@node_disp"](ops, 2, *ops.getNodeTags()) == want
    ops.wipe()
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    try:
        ops.system("Pardiso")
        here = "Pardiso"
    except Exception:
        here = "UmfPack"
    ops.wipe()
    assert system == here and D.run_python(D.build("n10_fe"), ops)["system"] == here
    monkeypatch.setattr(D, "knows_system", lambda name: False)
    assert D.run_python(D.build("n10_fe"), ops)["system"] == "UmfPack"
    monkeypatch.setenv("LADRUNO_SEAM_SYSTEM", "FullGeneral")
    assert D.run_python(D.build("n10_fe"), ops)["system"] == "FullGeneral"


# ---------------------------------------------------------------------------- one run each
def _n6_every_step(rec):
    e = D.n6_clause1(rec)
    assert e["gate"], f"{rec['name']}: |FE + grid| / |FE| = {e['worst']:.2e} over {e['steps']} steps"


@pytest.mark.parametrize("fixed", [False, True])
def test_tied_node_runs_and_balances(fixed):
    """A tied FE node under the soil's weight, in `implicit`. Free, it hangs in the soil without
    force. Fixed, it carries the soil: `nodeReaction` on it is the tie's force of the converged
    step (§13.3), at every step, and the grid side takes the opposite."""
    ops = _ops()
    _deck(ops, basis="linear", fix_fe=fixed)
    for f, c in (("ymin", "y"), ("xmin", "x"), ("xmax", "x")):
        ops.mpm("fix", f, c)
    ops.mpm("gravity", 0.0, -9.81)
    ops.mpm("seam", "s", "-nodes", FE, "-k", "auto")
    _analysis(ops)
    for step in (1, 2, 3):
        ops.mpm("analyze", 1, 0.01)
        t = _as_list(ops.mpm("debug", "seam"))
        assert t[:3] == [step, 1.0, 1.0] and t[5] == 0.0 and len(t) == 20 and abs(t[19] - 1.0) <= 1e-14
        tie, = D.parse_ties(_as_list(ops.mpm("debug", "seam", "ties")), 2)
        if fixed:
            ops.reactions()
            assert tie["t_conv"][1] > 1e-3
            assert _rel(_as_list(ops.nodeReaction(FE)), tie["t_conv"][:2]) <= 1e-12
            assert _rel(t[6:8], tie["t_conv"][:2]) <= 1e-12
            assert _rel(t[9:11], [-x for x in t[6:8]]) <= 1e-10


@pytest.mark.parametrize("basis,mesh", [("linear", "matching"), ("bspline2", "offset")])
def test_n2_patch(basis, mesh):
    """N2, two of its four runs: sigma_yy = -p in every particle and FE Gauss point, rel 1e-6."""
    rec = _run(_ops(), "n2_seam", basis=basis, mesh=mesh)
    e = D.n2_eval(rec)
    assert e["gate"], e
    _n6_every_step(rec)


@pytest.mark.parametrize("test", [None, ["FixedNumIter", 10]], ids=["registered", "ten_iterations"])
def test_n6_support_reactions_carry_the_weight(test):
    """N6 on N4-G's coarsest rung: every step the two sides of the seam cancel to rel 1e-10; at the
    end the supports carry the soil and the footing to rel 1e-6. The footing is 0.7 % of the
    weight, so a seam that never loads the grid misses by 1e4 bands, whatever it reports. Such a
    seam also stops Newton at the first step, so the second run takes ten iterations a step as they
    are: there the two clauses judge it, not the convergence test."""
    d = D.build("n4_seam", h=0.5, variant="G")
    d["analysis"] = [(n, test if test and n == "test" else a) for n, a in d["analysis"]]
    rec = D.run_python(d, _ops())
    assert "stopped" not in rec, rec["stopped"]
    _n6_every_step(rec)
    e = D.n6_clause2(rec)
    assert e["W_fe_over_W"] > 1e-3 and e["gate"], e


@pytest.mark.parametrize("name,basis", [("n7_2d", "linear"), ("n7_2d", "bspline2"), ("n7_3d", "linear")])
def test_n7_rigid_translation(name, basis):
    """N7, three of its six runs: 25 steps through 3.25 cells, stress < 1e-8 E, both gaps < 1e-10 h,
    every tied node in a new support at least twice."""
    e = D.n7_eval(_run(_ops(), name, basis=basis))
    assert e["gate"], e


@pytest.mark.parametrize("enforce", ["penalty", "al"])
def test_n10_restart_with_carried_state(enforce, tmp_path):
    """N10 on CROSSING, saved right after the first crossing: the run continues bit for bit with
    the slip, the multiplier and the FE displacements it had."""
    ops = _ops()
    full = _run(ops, "carry", layout="CROSSING", enforce=enforce)
    cut = _run(ops, "carry", tmp_path, layout="CROSSING", enforce=enforce, restart_at=3)
    e = D.same_after(full, cut)
    assert e["gate"] and e["steps_compared"] == 3, e


def test_n10_restart_right_before_a_support_change(tmp_path):
    """N10 on CROSSING, saved after step 2 and after step 5: the tied node's grid support changes at
    the first step after the restart, and tally entry 18 counts it as the uninterrupted run does."""
    ops = _ops()
    full = _run(ops, "carry", layout="CROSSING", enforce="penalty")
    changed = [k for k, row in enumerate(full["steps"], start=1) if row["seam"][18]]
    assert changed == [3, 6]
    for k in changed:
        (tmp_path / str(k)).mkdir()
        cut = _run(ops, "carry", tmp_path / str(k), layout="CROSSING", enforce="penalty", restart_at=k - 1)
        e = D.same_after(full, cut)
        assert e["gate"] and e["steps_compared"] == 7 - k, e


@pytest.mark.parametrize("ele", ["SSPquad", pytest.param("quad", marks=pytest.mark.xfail(
    strict=True, raises=AssertionError,
    reason="#1268: a restore builds the stock quad with 15-digit Gauss points, the model command with "
           "17. If this passes, the stock code is fixed: close #1268, drop this mark, and N10 can go "
           "back to the stock quad (plan 0c)"))])
def test_n10_the_finite_elements_alone(ele, tmp_path):
    """Why N10's decks use SSPquad: 3 x 3 elements without MPM, saved and restored at step 5 of 10.
    SSPquad continues bit for bit, the stock quad does not (#1268). Only round-off is excused: a run
    that stops or a larger difference is an error, not the expected failure."""
    ops = _ops()
    full = D.run_python(D.build("n10_fe", ele=ele), ops)
    cut = D.run_python(D.build("n10_fe", ele=ele), ops, restart_at=5, workdir=str(tmp_path))
    for rec in (full, cut):
        if "stopped" in rec or len(rec["steps"]) != 10:
            raise RuntimeError(f"{rec['name']} stopped after {len(rec['steps'])} steps: {rec.get('stopped')}")
    worst = max(_rel(b[k], a[k]) for a, b in zip(full["steps"], cut["steps"]) for k in a)
    if not worst <= 1e-12:
        raise RuntimeError(f"{ele}: the restored run is off by rel {worst:.2e}, more than round-off")
    e = D.same_after(full, cut)
    assert e["gate"] and e["steps_compared"] == 5, (worst, e)


def test_n13_born_after_a_stage():
    """N13 on a small 2D copy: a displaced pile tied after the gravity stage takes no force
    (< 1e-10 of the soil weight, tie by tie) and moves no stress (rel 1e-10)."""
    ops = _ops()
    e = D.n13_eval(_run(ops, "n13_small", born="after"), _run(ops, "n13_small", born="control"))
    assert e["ties"] == 4 and e["gate"], e


# ---------------------------------------------------------------------------- N9
def _refused(ops, capfd, needle, *args, call=None):
    capfd.readouterr()
    with pytest.raises(Exception):
        if call is None:
            ops.mpm(*args)
        else:
            call()
    err = capfd.readouterr().err
    assert needle in err, err[-1200:]
    return err


COMMAND_REFUSALS = {
    "malformed": (("seam", "s"), "seam <name> -nodes <tag..> [-dofs <d..>]"),
    "not_a_node": (("seam", "s", "-nodes", 777), "seam s -- node 777 is not in the Domain"),
    "rot": (("seam", "s", "-nodes", FE, "-rot"), "rotation ties are not offered"),
    "kr": (("seam", "s", "-nodes", FE, "-krAuto"), "'-krAuto' refused"),
    "dof_rot": (("seam", "s", "-nodes", FE, "-dofs", 3), "'3' refused"),
    "dof_zero": (("seam", "s", "-nodes", FE, "-dofs", 0), "-dofs takes distinct translational components 1..2"),
    "dof_twice": (("seam", "s", "-nodes", FE, "-dofs", 1, 1), "-dofs takes distinct translational components 1..2"),
    "k_bad": (("seam", "s", "-nodes", FE, "-k", -5.0), "-k needs `auto` or a positive finite stiffness"),
    "alpha_numeric_k": (("seam", "s", "-nodes", FE, "-k", 10.0, "-alpha", 2.0),
                        "-alpha needs -k auto and a positive finite value"),
    "alpha_bad": (("seam", "s", "-nodes", FE, "-alpha", -1.0), "-alpha needs -k auto and a positive finite value"),
    "enforce_bad": (("seam", "s", "-nodes", FE, "-enforce", "lagrange"), "seam s -- -enforce penalty|al"),
    "free_with_k": (("seam", "s", "-nodes", FE, "-free", "-k", 10.0), "-free takes no -dofs, -k, -alpha or -enforce"),
    "unknown": (("seam", "s", "-nodes", FE, "-pressure"), "seam s -- unknown option '-pressure'"),
    "remove_unknown": (("seam", "nope", "-remove"), "seam -- no row named 'nope'"),
}


@pytest.mark.parametrize("why", sorted(COMMAND_REFUSALS))
def test_n9_command_refusals(why, capfd):
    ops = _ops()
    _deck(ops)
    args, needle = COMMAND_REFUSALS[why]
    _refused(ops, capfd, needle, *args)


def test_n9_command_needs_grid(capfd):
    ops = _ops()
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.node(FE, 0.0, 0.0)
    _refused(ops, capfd, "seam -- needs `mpm grid` first", "seam", "s", "-nodes", FE)


def test_n9_command_duplicates(capfd):
    ops = _ops()
    _deck(ops)
    ops.node(101, 0.5, 0.5)
    assert int(ops.mpm("seam", "s", "-nodes", FE)) == 1
    _refused(ops, capfd, "seam -- a row named 's' exists", "seam", "s", "-nodes", 101)
    _refused(ops, capfd, "seam t -- node 100 is already in row 's'", "seam", "t", "-nodes", 101, FE)
    _refused(ops, capfd, "seam u -- node 101 is already in row 'u'", "seam", "u", "-nodes", 101, 101)
    assert int(ops.mpm("seam", "s", "-remove")) == 0
    assert int(ops.mpm("seam", "s", "-nodes", FE, 101, "-free")) == 2


def test_n9_command_ndf_and_coordinates(capfd):
    ops = _ops()
    _deck(ops, fe=None)
    ops.model("basic", "-ndm", 2, "-ndf", 1)
    ops.node(FE, 1.25, 1.5)
    _refused(ops, capfd, "seam s -- node 100 has 1 DOFs, fewer than ndm = 2", "seam", "s", "-nodes", FE)
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    ops.node(101, 1.0, 1.0, 0.0)
    _refused(ops, capfd, "seam s -- node 101 has 3 coordinates; the MPM grid has ndm = 2",
             "seam", "s", "-nodes", 101)


def test_n9_command_grid_node(capfd):
    ops = _ops()
    _deck(ops, fe=None)
    ops.mpm("fix", "ymin", "y")
    _analysis(ops)
    ops.mpm("analyze", 1, 0.01)
    g = int(_as_list(ops.mpm("info", "gridNodeTags"))[0])
    _refused(ops, capfd, f"seam s -- node {g} is an MPM grid node; a seam ties FE nodes to the grid",
             "seam", "s", "-nodes", g)


def test_n9_mode_f_refuses_a_row(capfd):
    ops = _ops()
    _deck(ops, mode="explicit", fix_fe=True)
    ops.mpm("seam", "s", "-nodes", FE, "-free")
    _refused(ops, capfd, "`mpm seam` is mode A only: mode F has no FE-MPM seam", "analyze", 1, 1.0e-4)


def test_n9_mode_f_free_dof_message_unchanged(capfd):
    ops = _ops()
    _deck(ops, mode="explicit")
    _refused(ops, capfd, "v1 has no FE-MPM seam: an explicit MPM run with free FE DOFs is refused",
             "analyze", 1, 1.0e-4)


def test_n9_matrix_free_refuses_a_row(capfd):
    ops = _ops()
    _deck(ops, fix_fe=True)
    try:
        ops.mpm("mode", "implicit", "-matrixFree")
    except Exception:
        pytest.skip("this build has no `mpm mode implicit -matrixFree`")
    ops.mpm("seam", "s", "-nodes", FE)
    _analysis(ops)
    _refused(ops, capfd, "matrixFree implicit mode has no FE-MPM seam (seam row 's')", "analyze", 1, 0.01)


def test_n9_tie_row_with_two_phase(capfd):
    ops = _ops()
    _deck(ops, basis="gimp", fix_fe=True)
    ops.mpm("twoPhase", 1, "-Kf", 4444.0, "-poro", 0.4, "-rhoF", 1.0, "-perm", 0.01, 0.01)
    ops.mpm("seam", "s", "-nodes", FE)
    _analysis(ops)
    _refused(ops, capfd, "a seam row ('s') with a two-phase body is refused", "analyze", 1, 0.01)


def test_n9_tie_row_needs_renormalize(capfd):
    ops = _ops()
    _deck(ops)
    ops.mpm("emptyNodes", "exclude")
    ops.mpm("seam", "s", "-nodes", FE)
    _analysis(ops)
    _refused(ops, capfd, "a seam row ('s') needs `mpm emptyNodes renormalize`", "analyze", 1, 0.01)


def test_n9_dispcontrol_with_moving_gridvel(capfd):
    ops = _ops()
    _deck(ops, mode="quasiStatic")
    ops.mpm("seam", "s", "-nodes", FE)
    ops.mpm("gridvel", "push", "box", 0.0, 3.0, 3.0, 3.0, "v", 0.0, -0.1)
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.algorithm("Linear")
    ops.integrator("DisplacementControl", FE, 2, -0.001)
    ops.analysis("Static")
    _refused(ops, capfd, "DisplacementControl with gridvel 'push' is refused", "analyze", 1, 0.01)


STEP_REFUSALS = {
    # name: (deck kwargs, extra setup, needle)
    "b_outside": (dict(fe=(5.0, 1.0)), "tie", "seam 's' node 100 lies outside the grid at step 1"),
    "c_empty": (dict(boxes=((0.0, 0.0, 3.0, 1.0),), fe=(1.5, 2.75)), "tie",
                "seam 's' node 100 has no grid node with mass above the cutoff in its support at step 1"),
    "d_untied_inside": (dict(), None, "FE node 100 (dof 1 free) lies inside the particles at step 1"),
}


@pytest.mark.parametrize("why", sorted(STEP_REFUSALS))
def test_n9_step_refusals(why, capfd):
    ops = _ops()
    kw, setup, needle = STEP_REFUSALS[why]
    _deck(ops, **kw)
    ops.mpm("fix", "ymin", "y")
    if setup == "tie":
        ops.mpm("seam", "s", "-nodes", FE, "-k", 1000.0)
    _analysis(ops)
    err = _refused(ops, capfd, needle, "analyze", 1, 0.01)
    assert "step refused, nothing changed" in err
    assert _as_list(ops.mpm("debug", "seam"))[5] == 1.0
    assert _as_list(ops.mpm("info", "acceptedSteps"))[0] == 0.0


def test_n9_step_refusal_a_node_removed(capfd):
    ops = _ops()
    _deck(ops)
    ops.mpm("fix", "ymin", "y")
    ops.mpm("seam", "s", "-nodes", FE, "-k", 1000.0)
    ops.remove("node", FE)
    _analysis(ops)
    _refused(ops, capfd, "seam 's' node 100 is no longer a node with at least ndm DOFs at step 1",
             "analyze", 1, 0.01)


@pytest.mark.parametrize("what", ["element", "sp"])
def test_n9_step_refusal_e_on_a_grid_node(what, capfd):
    ops = _ops()
    _deck(ops, fix_fe=True)
    ops.mpm("fix", "ymin", "y")
    _analysis(ops)
    ops.mpm("analyze", 1, 0.01)
    g = int(_as_list(ops.mpm("info", "gridNodeTags"))[-1])
    if what == "element":
        ops.uniaxialMaterial("Elastic", 9, 1.0)
        ops.element("Truss", 900, FE, g, 1.0, 9)
        needle = f"element 900 (Truss) is connected to MPM grid node {g} at step 2"
    else:
        ops.fix(g, 1, 0)
        needle = f"is on MPM grid node {g} at step 2"
    err = _refused(ops, capfd, needle, "analyze", 1, 0.01)
    assert "grid nodes belong to the MPM host and are re-created every step (232n N-K4)" in err


def test_n9_al_in_implicit(capfd):
    """§13.1: refused at `mpm analyze`, before any step; quasiStatic keeps it, and so does the
    debug hook, which runs no analysis."""
    ops = _ops()
    _deck(ops)
    ops.mpm("fix", "ymin", "xy")
    ops.mpm("seam", "s", "-nodes", FE, "-k", 1000.0, "-enforce", "al")
    assert len(_parse_check(_as_list(ops.mpm("debug", "seamCheck", SCALE)))) == 1
    _analysis(ops)
    err = _refused(ops, capfd, "seam row 's' with `-enforce al` is refused in `mpm mode implicit`",
                   "analyze", 1, 0.01)
    assert "declare the row with `-enforce penalty`" in err
    assert _as_list(ops.mpm("info", "acceptedSteps"))[0] == 0.0


RAW = {
    # x_fe above a soil layer with its top at y = 1 -> (raw weight sum, what the step does)
    "0.6": ((1.5, 1.6), 0.4, "refused"),        # the key: how far outside the particles, in h
    "0.1": ((1.5, 1.1), 0.9, "warned"),
    "0.04": ((1.5, 1.04), 0.96, "silent"),
}


@pytest.mark.parametrize("off", sorted(RAW))
def test_n9_raw_weight_sum(off, capfd):
    """§13.2, §13.4: a node off the soil keeps only part of its weight on massive grid nodes.
    Below 0.5 and more than 0.25 h away the step is refused and changes nothing; below 0.95 and
    more than 0.05 h away it runs with one warning in three steps; otherwise it is silent. Both
    messages name the seam, the node, the step, x, the sum and the distance."""
    ops = _ops()
    x, raw, does = RAW[off]
    at = "(x = (%.17g, %.17g)" % x
    _deck(ops, boxes=((0.0, 0.0, 3.0, 1.0),), fe=x)
    ops.mpm("fix", "ymin", "xy")
    ops.mpm("seam", "s", "-nodes", FE, "-k", 1000.0)
    _analysis(ops)
    if does == "refused":
        err = _refused(ops, capfd, f"seam 's' node 100 lies {off} h outside the particles at step 1 {at}): its"
                       f" raw weight sum is {raw} (below 0.5), and the tie would hold it at full strength",
                       "analyze", 1, 0.01)
        assert "step refused, nothing changed" in err and "WARNING" not in err
        assert _as_list(ops.mpm("debug", "seam"))[5] == 1.0
        assert _as_list(ops.mpm("info", "acceptedSteps"))[0] == 0.0
        return
    capfd.readouterr()
    ops.mpm("analyze", 1, 0.01)
    ops.mpm("analyze", 2, 0.01)
    err = capfd.readouterr().err
    assert err.count("WARNING") == (1 if does == "warned" else 0), err
    if does == "warned":
        assert (f"WARNING mpm seam 's' -- node 100 keeps a raw weight sum of {raw} at step 1 {at}, {off} h outside"
                " the particles), yet the tie holds it at full strength") in err, err
        assert "1 such node(s) in this row; said once per seam and epoch" in err, err
    t = _as_list(ops.mpm("debug", "seam"))
    assert len(t) == 20 and abs(t[19] - raw) <= 1e-12, t


def test_n9_raw_weight_sum_on_the_surface(capfd):
    """§13.2: a node exactly on a surface that falls between two grid rows also loses weight (0.27
    here, on a row lighter than the cutoff) and must not be warned about or refused. Two rows:
    the tally gives each its smallest sum, in creation order (§13.4)."""
    ops = _ops()
    _deck(ops, boxes=(), fe=(1.5, 1.27))
    pid = 0
    for i in range(6):
        for y in (0.52, 1.02):                  # l_p = 0.25: the surface is y = 1.27
            pid += 1
            ops.mpm("particle", pid, 1, 1, 1.0, 0.25, "-x", 0.25 + 0.5 * i, y, "-lp", 0.25, 0.25,
                    "-v", 0.0, 0.0, "-s", 0.0, 0.0, 0.0)
    ops.node(101, 1.5, 0.9)
    ops.node(102, 0.7, 1.27)
    ops.mpm("fix", "ymin", "xy")
    ops.mpm("seam", "inside", "-nodes", 101, "-k", 1000.0)
    ops.mpm("seam", "top", "-nodes", FE, 102, "-k", 1000.0)
    _analysis(ops)
    capfd.readouterr()
    ops.mpm("analyze", 1, 0.01)
    assert "WARNING" not in capfd.readouterr().err
    t = _as_list(ops.mpm("debug", "seam"))
    assert len(t) == 21 and abs(t[19] - 1.0) <= 1e-12 and abs(t[20] - 0.73) <= 1e-12, t


def test_mpm_reset_warns_about_displaced_fe_nodes(capfd):
    """§13.6: one warning, only when an FE node was left displaced. It counts the FE nodes, names
    the first and says what to run."""
    ops = _ops()
    _deck(ops)
    ops.mpm("fix", "ymin", "xy")
    ops.mpm("gravity", 0.0, -9.81)
    ops.mpm("seam", "s", "-nodes", FE, "-k", 1000.0)
    _analysis(ops)
    capfd.readouterr()
    ops.mpm("reset")
    assert "WARNING" not in capfd.readouterr().err
    ops.mpm("analyze", 2, 0.01)
    assert abs(ops.nodeDisp(FE, 2)) > 0.0
    capfd.readouterr()
    ops.mpm("reset")
    err = capfd.readouterr().err
    assert err.count("WARNING") == 1, err
    assert ("WARNING mpm reset -- the particles and the seam ties are reset, the finite element side is NOT:"
            " 1 FE node(s) keep their displacement (first: node 100) and the FE elements their history. Run"
            " `reset` after `mpm reset`") in err, err


def test_n9_pack_version_with_rows(capfd):
    ops = _ops()
    _deck(ops)
    ops.mpm("seam", "s", "-nodes", FE)
    capfd.readouterr()
    with pytest.raises(Exception):
        ops.mpm("debug", "packVersion", 7)
    err = capfd.readouterr().err
    assert ("WARNING mpm debug packVersion 7 -- refused with seam rows: the restart pack needs"
            " version 8 (the seam rows)") in err, err
