"""WP-232n: the FE-MPM seam of mode A, tied coupling (tests/mpm_seam_interface.md).

- N0: `mpm debug seamCheck <scale>` on the §8 decks. (a) the interface's own closed form for
  §8 A (the weights, K = 1000 c c^T per component, P = K delta, zero rotational rows for C);
  (b) against the independent oracle tests/mpm_seam_reference.py (232n-V) when it exists,
  otherwise skipped. The oracle is imported inside the test only.
- N1: the off path. No seam row and no free FE DOF leave the single-phase answers bit for bit:
  the T10 child (tests/mpm_twophase_t10_single.py) against its baseline, as
  test_ladruno_mpm_twophase_gates.py::test_t10_single_phase_bit_for_bit runs it.
- N9: each refusal with its message: the command (§1.3), `mpm analyze` (§4.2), a step (§4.3),
  the restart pack (§5.3).
"""
from __future__ import annotations

import importlib.util
import json
import math
import sys
from pathlib import Path

import pytest

pytestmark = pytest.mark.zone_a

HERE = Path(__file__).resolve().parent
TAG = 232
FE = 100


def _ops():
    try:
        from _testbed import ops
    except Exception as exc:  # pragma: no cover - environment
        pytest.skip(f"opensees module not importable: {exc}")
    if not hasattr(ops, "mpm"):
        pytest.skip("this opensees build has no `mpm` command")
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


def _reference():
    path = HERE / "mpm_seam_reference.py"
    if not path.exists():
        pytest.skip("tests/mpm_seam_reference.py is not written yet (232n-V)")
    spec = importlib.util.spec_from_file_location("mpm_seam_reference", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    fn = getattr(mod, "seam_check", None)
    if fn is None:
        pytest.skip("tests/mpm_seam_reference.py has no seam_check(case) (the N0 hook this harness calls)")
    return fn


@pytest.mark.parametrize("name", sorted(N0_DECKS))
def test_n0_against_the_oracle(name):
    """N0 (i): the engine's weights, P and Kmat against the oracle at rel 1e-12. The harness hands
    the oracle the deck and the engine's record; it returns its own N, P and Kmat."""
    ops = _ops()
    fn = _reference()
    basis, cells, boxes, fe, ndf = N0_DECKS[name]
    t = _seam_check(ops, name)
    case = {"name": name, "basis": basis, "ndm": 2, "origin": [0.0, 0.0], "h": 1.0,
            "cells": list(cells), "boxes": [list(b) for b in boxes], "x_fe": list(fe), "ndf": ndf,
            "K": 1000.0, "tied": [0, 1], "scale": SCALE, "engine": t}
    ref = fn(case)
    for key in ("N", "P"):
        if key in ref:
            assert _rel(t[key], list(ref[key])) <= 1e-12, key
    if "Kmat" in ref:
        flat = [x for row in t["Kmat"] for x in row]
        rflat = [float(x) for row in ref["Kmat"] for x in row]
        assert _rel(flat, rflat) <= 1e-12
    if "ids" in ref:
        assert t["ids"] == [int(x) for x in ref["ids"]]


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
    assert abs(t["K"] - 1.6e6) <= 1e-9 * 1.6e6, t["K"]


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


# ---------------------------------------------------------------------------- a run
def test_tied_node_runs_and_balances():
    """A tied free FE node under the soil's weight: the step is accepted, the tie counts, and
    the FE-side and grid-side forces cancel (unfolded support, N6's identity)."""
    ops = _ops()
    _deck(ops, basis="linear")
    ops.mpm("fix", "ymin", "y")
    ops.mpm("fix", "xmin", "x")
    ops.mpm("fix", "xmax", "x")
    ops.mpm("gravity", 0.0, -9.81)
    ops.mpm("seam", "s", "-nodes", FE, "-k", "auto", "-enforce", "al")
    _analysis(ops)
    ops.mpm("analyze", 2, 0.01)
    t = _as_list(ops.mpm("debug", "seam"))
    assert t[0] == 2.0 and t[1] == 1.0 and t[2] == 1.0 and t[5] == 0.0
    for d in range(3):
        assert abs(t[6 + d] + t[9 + d]) <= 1e-10 * max(1.0, abs(t[6 + d])), t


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
