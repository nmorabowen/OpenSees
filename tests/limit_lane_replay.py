"""WP-237d, lane ``limit-open-solver``: levels L2 and L3 of ADR 237, section 16 (exit items 2 and 10 of 18.2).

* **L3, reduced set**: the coarse exact, exact-Lower and sandwich cases of the contract, on both their meshes, with
  the Lower, the control Upper and the jump Upper, judged by the contract's ``evaluate_case`` from certified values. The
  strip ``tresca_strip_vm_thin_slab`` is there on its coarsest mesh only, as a bracket of ``2 + pi``: its gap gate needs
  meshes that take a workstation. The three gravity cases of ADR 16.1 with a load factor are among them; the fourth, and
  the zero-gravity mutants, are in ``limit_lane_gravity.py``.
* **L2, replay**: every program above goes, byte for byte the same file, through two independent open solvers, and the
  certified values must agree. The two non-uniform blocks of ``limit_lane_property_gates.py`` are replayed as well.

The second path is **QOCO**: the solver table of ADR 14 names it the candidate independent second-order-cone solver. It is an
interior point code written apart from Clarabel, and it reaches the certificate's accuracy in the same time. The table
calls SCS, which the solver study also drives, a first-order cross-check. On the coarsest strip mesh its Lower took 13.5 s
where QOCO took 0.2 s, and on the coarsest Prandtl mesh one jump Upper passed 600 s, so SCS is not in the lane.

Agreement. Both certified values lie on the same side of one discrete optimum, each closer to it than
``TOL_CASE_EXACT_GAP = 1e-6``, the contract's allowance for a certified pair on one exact mesh. So they agree within that.

**One recorded exception.** The Upper optimum of the three uniform Drucker-Prager cases is one linear velocity field
without jumps. A solver returns jumps of size 1e-10 instead of 0, and the certificate measures jump violations relative to
the largest jump (interface 17.4 step 3), here noise by noise. So whether that jump Upper certifies depends on rounding and
not on the accuracy the solver is asked for: with Clarabel, ``dp_uniaxial_compression`` on mesh 0 ended as an estimate at 1e-8,
1e-9 and 1e-10. Such an item may stay uncertified, and only if the field shows that reason, the value is right, and the
continuous Upper is certified on the same mesh. It is then no bound, nothing here reads it as one, and the run prints a
warning that names it.

The rest of the file checks the lane itself: the pins, the linear solver, and that a missing or failing solver fails.
"""
import ast
import json
import math
import warnings
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

import numpy as np
import pytest

import limit_lane
import limit_lane_property_gates as gates
import limit_open_solver as child
import test_limit_contract as contract
from limit_lane import CONTROL, FIRST, JUMP, LOWER, SECOND, lane  # noqa: F401  (pytest fixture)

CASES = contract.parse_cases()
TOLERANCE = contract.TOLERANCES["TOL_CASE_EXACT_GAP"]
REDUCED = gates.SMALL
STRIP = "tresca_strip_vm_thin_slab"
HERE = Path(__file__).resolve().parent
WORKFLOW = HERE.parent / ".github" / "workflows" / "ladruno_limit.yml"
LANE_FILES = sorted(HERE.glob("limit_lane_*.py"))


# ---------------------------------------------------------------------------------------------
# L3 and L2
# ---------------------------------------------------------------------------------------------

def excused(name, formulation, bound):
    """Whether an uncertified value is the recorded exception: a uniform case whose field has no jump above rounding."""
    if name not in gates.NO_JUMPS or formulation != JUMP or bound.admissible:
        return False
    tets, velocity = bound.arrays["tets"], bound.result_arrays["element_velocity"]
    interior, _ = contract.mesh_facets(tets)
    jump = max(np.abs(contract.facet_nodal_jump(tets, velocity, e1, f1, e2)).max() for (e1, f1), (e2, _) in interior)
    target = CASES[name]["target"]
    return list(bound.reasons) == ["flow_violation_too_large"] and jump <= 1e-6 * np.abs(velocity).max() \
        and abs(bound.result["value"] - target) <= TOLERANCE * target


@pytest.mark.parametrize("solver", [FIRST, SECOND])
@pytest.mark.parametrize("name", REDUCED)
def test_reduced_case_passes_on_each_solver_path(lane, name, solver):  # noqa: F811
    case = CASES[name]
    bounds = {(mesh, formulation): lane.case_bound(case, mesh, formulation, solver)
              for mesh in range(len(case["mesh"])) for formulation in case["formulation"]}
    assert len(bounds) == 6
    noise = {mesh for (mesh, formulation), bound in bounds.items() if excused(name, formulation, bound)}
    assert all(bounds[mesh, CONTROL].admissible for mesh in noise)
    for mesh in noise:
        warnings.warn(f"not certified, a field without jumps: {bounds[mesh, JUMP].label}", stacklevel=1)
    verdict = limit_lane.verdict_of(case, bounds.values())
    assert not verdict["stop_program"] and not verdict["invalid_records"] and not verdict["foreign_records"]
    failed = [item for item in verdict["items"] if item["status"] == "fail"
              and not (item["cause"] == "estimate" and item["mesh"] in noise and JUMP in item["formulation"])]
    assert verdict["items"] and not failed, failed
    assert verdict["passed"] or noise


@pytest.mark.parametrize("name", REDUCED)
def test_both_solver_paths_certify_the_same_value(lane, name):  # noqa: F811
    case = CASES[name]
    for mesh in range(len(case["mesh"])):
        for formulation in case["formulation"]:
            pair = [lane.case_bound(case, mesh, formulation, solver) for solver in (FIRST, SECOND)]
            if not any(excused(name, formulation, bound) for bound in pair):
                assert gates.difference(*pair) <= TOLERANCE, (mesh, formulation, [bound.certified for bound in pair])


@pytest.mark.parametrize("formulation", [LOWER, JUMP])
@pytest.mark.parametrize("criterion", gates.REGIONS)
def test_the_blocks_replay(lane, criterion, formulation):  # noqa: F811
    problem, arrays = gates.full_block(criterion, load=gates.TILTED)
    pair = [lane.bound(problem, arrays, formulation, solver) for solver in (FIRST, SECOND)]
    assert gates.difference(*pair) <= TOLERANCE, [bound.certified for bound in pair]


def test_the_strip_brackets_two_plus_pi_on_both_paths(lane):  # noqa: F811
    case = CASES[STRIP]
    values = {(solver, formulation): lane.case_bound(case, 0, formulation, solver).certified
              for solver in (FIRST, SECOND) for formulation in (LOWER, JUMP)}
    for solver in (FIRST, SECOND):
        assert values[solver, LOWER] < 2.0 + math.pi < values[solver, JUMP], values
    for formulation in (LOWER, JUMP):
        assert abs(values[FIRST, formulation] - values[SECOND, formulation]) <= TOLERANCE * values[FIRST, formulation]


def test_the_replayed_file_is_the_references_program(lane):  # noqa: F811
    problem, arrays = contract.case_problem_cached(CASES["dp_weighted_apex_column"], 1)
    program, path = lane.program(problem, arrays, JUMP)
    document, matrix, b, c = child.read_program(path)
    assert abs(matrix - program.A).max() == 0.0 and np.array_equal(b, program.b) and np.array_equal(c, program.c)
    assert document["n_zero"] == program.document("x")["n_zero"]
    for solver in (FIRST, SECOND):
        lane.bound(problem, arrays, JUMP, solver)
        solution, _ = contract.load_document(path.parent / solver / path.name.replace(".program.json", ".solution.json"))
        assert solution["program_sha256"] == child.program_sha256(path) and solution["solver"]["name"] == solver


# ---------------------------------------------------------------------------------------------
# The lane itself
# ---------------------------------------------------------------------------------------------

@pytest.mark.parametrize("solver", [FIRST, SECOND])
def test_the_installed_solver_is_the_pinned_one(lane, solver):  # noqa: F811
    assert version(solver) == limit_lane.pinned(solver)
    problem, arrays = contract.case_problem_cached(CASES["vm_uniaxial_tension"], 0)
    record = lane.bound(problem, arrays, LOWER, solver).result["solver"]
    assert record["version"] == limit_lane.pinned(solver)
    # The solver says which factorisation it used. Neither path of this lane may need MKL (ADR 14.3).
    assert record["settings"]["linear_solver"] == {FIRST: "qdldl", SECOND: "builtin"}[solver]


def write_program(folder, name, matrix, b, c, n_zero):
    """A program file by hand, in the format of interface 15.4 as far as the child reads it."""
    matrix = child.sp.csc_matrix(np.asarray(matrix, dtype=float))
    np.savez(folder / f"{name}.program.npz", A_data=matrix.data, A_indices=matrix.indices, A_indptr=matrix.indptr,
             b=np.asarray(b, dtype=float), c=np.asarray(c, dtype=float))
    path = folder / f"{name}.program.json"
    path.write_text(json.dumps({"format": child.FORMAT_PROGRAM, "format_version": child.FORMAT_VERSION, "n_zero": n_zero,
                                "n_rows": matrix.shape[0], "n_variables": matrix.shape[1], "arrays": f"{name}.program.npz",
                                "cones": [{"dim": matrix.shape[0] - n_zero, "count": 1}]}), encoding="utf-8")
    return path


@pytest.mark.parametrize("solver", [FIRST, SECOND])
def test_a_solver_without_a_solution_fails_the_lane(tmp_path, solver):
    # min t, |(x)| <= t, x = 3: the answer is 3. With x = 3 and x = 4 there is none.
    good = write_program(tmp_path, "good", [[0, 1], [-1, 0], [0, -1]], [3, 0, 0], [1, 0], 1)
    _, x = limit_lane.run_child(solver, good, tmp_path / "good.solution.json")
    assert x == pytest.approx([3.0, 3.0], abs=1e-6)
    bad = write_program(tmp_path, "bad", [[0, 1], [0, 1], [-1, 0], [0, -1]], [3, 4, 0, 0], [1, 0], 2)
    with pytest.raises(limit_lane.LaneFailure, match="exited with 3"):
        limit_lane.run_child(solver, bad, tmp_path / "bad.solution.json")
    assert json.loads((tmp_path / "bad.solution.json").read_text(encoding="utf-8"))["objective"] is None


@pytest.mark.parametrize("solver", [FIRST, SECOND])
def test_a_missing_solver_fails_the_lane(tmp_path, monkeypatch, capsys, solver):
    good = write_program(tmp_path, "good", [[0, 1], [-1, 0], [0, -1]], [3, 0, 0], [1, 0], 1)

    def not_installed(name):
        raise PackageNotFoundError(name)

    monkeypatch.setattr(child, "version", not_installed)
    out = tmp_path / "good.solution.json"
    assert child.main(["--solver", solver, "--program", str(good), "--out", str(out)]) == child.EXIT_CANNOT_RUN
    assert "is not installed" in capsys.readouterr().err and not out.exists()
    # Any exit code but 0 is a failure for the parent, and so is a child that hangs.
    (tmp_path / "not_a_program.json").write_text("{}", encoding="utf-8")
    with pytest.raises(limit_lane.LaneFailure, match="exited with 2"):
        limit_lane.run_child(solver, tmp_path / "not_a_program.json", out)
    with pytest.raises(limit_lane.LaneFailure, match="passed 0 s"):
        limit_lane.run_child(solver, good, out, timeout=0.001)


def test_nothing_in_the_lane_can_skip():
    """ADR 16.2: a missing solver is a failure, never a skip."""
    forbidden = {"skip", "skipif", "importorskip", "xfail"}
    for path in [*LANE_FILES, HERE / "limit_lane.py", HERE / "limit_open_solver.py"]:
        for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
            name = node.attr if isinstance(node, ast.Attribute) else node.id if isinstance(node, ast.Name) else None
            assert name not in forbidden, f"{path.name}:{node.lineno} uses {name}"


def test_the_workflow_runs_every_lane_file():
    """pytest does not collect these files by itself, so one the workflow does not name would never run."""
    text = WORKFLOW.read_text(encoding="utf-8")
    assert len(LANE_FILES) == 3
    for path in LANE_FILES:
        assert f"tests/{path.name}" in text, f"{path.name} is not in {WORKFLOW.name}"
    assert "ci/limit_open_solver_requirements.txt" in text
