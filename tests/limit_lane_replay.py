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

No exceptions. Every item has to be certified on both paths. The Upper optimum of the three uniform Drucker-Prager cases is one
linear velocity field without jumps, for which a solver returns jumps of size 1e-10 instead of 0. Up to checker 0.2.0 such an
item could end as an estimate, because the violation of a jump was measured relative to the largest jump. Contract amendment 6
measures it relative to the velocity as well (interface 17.4 step 3, 19.6.2) and charges what is left, so the lane no longer
excuses it. ``test_jump_noise_costs_value_and_a_real_violation_is_refused`` checks that rule with the solvers' own fields.

The rest of the file checks the lane itself: the pins, which solver each path used, that a missing or failing solver and a
skipped test fail, and what the workflow runs.
"""
import ast
import fnmatch
import json
import math
import os
import re
import shlex
import shutil
import subprocess
import sys
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

import numpy as np
import pytest
import yaml

import limit_certificate as checker
import limit_lane
import limit_lane_property_gates as gates
import limit_open_solver as child
import limit_reference as reference
import test_limit_contract as contract
from limit_lane import FIRST, JUMP, LOWER, SECOND, lane  # noqa: F401  (pytest fixture)

pytest_plugins = ["limit_lane_guard"]
CASES = contract.parse_cases()
TOLERANCE = contract.TOLERANCES["TOL_CASE_EXACT_GAP"]
REDUCED = gates.SMALL
STRIP = "tresca_strip_vm_thin_slab"
HERE = Path(__file__).resolve().parent
WORKFLOW = HERE.parent / ".github" / "workflows" / "ladruno_limit.yml"
LANE_FILES = sorted(path for path in HERE.glob("limit_lane_*.py") if "\ndef test_" in path.read_text(encoding="utf-8"))


# ---------------------------------------------------------------------------------------------
# L3 and L2
# ---------------------------------------------------------------------------------------------

def recheck(bound, change):
    """The checker's answer to the same jump Upper after ``change(velocity, coordinates)``, both ``(E, 10, 3)``."""
    velocity = np.array(bound.result_arrays["element_velocity"])
    velocity += change(velocity, bound.arrays["nodes"][bound.arrays["tets"]])
    arrays = {**bound.result_arrays, "element_velocity": velocity}
    value = reference.upper_field_value(bound.problem, bound.arrays, "q", velocity, arrays["footing_velocity"])[0]
    result = {**bound.result, "value": value}
    result["result_sha256"] = contract.document_hash(result, arrays, "result_sha256")
    return limit_lane.Bound(bound.problem, bound.arrays, result, arrays, checker.check(bound.problem, bound.arrays, result, arrays))


def strained(velocity, x):
    """A continuous field ``(0, eps y, -eps z)``, ``eps`` 1% of the peak velocity: isochoric and without a jump, so it adds
    deviatoric strain and breaks the flow rule in the elements only."""
    eps = 0.01 * np.abs(velocity).max()
    return eps * np.stack([np.zeros(x.shape[:2]), x[..., 1], -x[..., 2]], axis=2)


def noisy(velocity, x):
    """Every element moved rigidly by 1e-9 of the peak velocity: jumps as a solver leaves them, and no strain."""
    return shifted(velocity, x, 1e-9)


def torn(velocity, x):
    """The same with 1e-4 of the peak velocity: jumps that no rounding explains."""
    return shifted(velocity, x, 1e-4)


def shifted(velocity, x, size):
    push = np.random.default_rng(1).normal(size=(len(x), 1, 3))
    return np.broadcast_to(size * np.abs(velocity).max() * push, x.shape)


def compare_paths(name, formulation, pair):
    """Both paths certify one value. ``Bound.certified`` raises for a bound that is not certified."""
    values = [bound.certified for bound in pair]
    assert gates.difference(*pair) <= TOLERANCE, (name, formulation, values)


@pytest.mark.parametrize("solver", [FIRST, SECOND])
@pytest.mark.parametrize("name", REDUCED)
def test_reduced_case_passes_on_each_solver_path(lane, name, solver):  # noqa: F811
    case = CASES[name]
    bounds = {(mesh, formulation): lane.case_bound(case, mesh, formulation, solver)
              for mesh in range(len(case["mesh"])) for formulation in case["formulation"]}
    assert len(bounds) == 6
    verdict = limit_lane.verdict_of(case, bounds.values())
    assert not verdict["stop_program"] and not verdict["invalid_records"] and not verdict["foreign_records"]
    assert verdict["items"] and verdict["passed"], [item for item in verdict["items"] if item["status"] == "fail"]


@pytest.mark.parametrize("name", REDUCED)
def test_both_solver_paths_certify_the_same_value(lane, name):  # noqa: F811
    case = CASES[name]
    for mesh in range(len(case["mesh"])):
        for formulation in case["formulation"]:
            compare_paths(name, formulation, [lane.case_bound(case, mesh, formulation, solver) for solver in (FIRST, SECOND)])


@pytest.mark.parametrize("name", ["dp_uniaxial_compression", "dp_uniaxial_tension"])
def test_jump_noise_costs_value_and_a_real_violation_is_refused(lane, name):  # noqa: F811
    """A solver's field with jumps of rounding size stays certified, and what they cost is added to the value. A field with a
    real jump or a real strain that breaks the flow rule is refused, and the comparison of the paths then fails."""
    target = CASES[name]["target"]
    for mesh in range(len(CASES[name]["mesh"])):
        for solver in (FIRST, SECOND):
            good = lane.case_bound(CASES[name], mesh, JUMP, solver)
            noise = recheck(good, noisy)
            assert target * (1.0 - contract.TOLERANCES["FLOOR_MIN_REL"]) <= noise.certified <= target * (1.0 + TOLERANCE), (noise.label, noise.certified)
            compare_paths(name, JUMP, [noise, good])
            for change, reason in ((strained, "flow_violation_too_large"), (torn, "projection_move_too_large")):
                defect = recheck(good, change)
                assert not defect.admissible and list(defect.reasons) == [reason], (defect.label, defect.reasons)
                with pytest.raises(limit_lane.LaneFailure, match="no certified bound"):
                    compare_paths(name, JUMP, [defect, good])


@pytest.mark.parametrize("formulation", [LOWER, JUMP])
@pytest.mark.parametrize("criterion", gates.REGIONS)
def test_the_blocks_replay(lane, criterion, formulation):  # noqa: F811
    problem, arrays = gates.full_block(criterion, load=gates.TILTED)
    pair = [lane.bound(problem, arrays, formulation, solver) for solver in (FIRST, SECOND)]
    assert gates.difference(*pair) <= TOLERANCE, [bound.certified for bound in pair]


def test_the_strip_brackets_two_plus_pi_on_both_paths(lane):  # noqa: F811
    case = CASES[STRIP]
    bounds = {(solver, formulation): lane.case_bound(case, 0, formulation, solver)
              for solver in (FIRST, SECOND) for formulation in (LOWER, JUMP)}
    for solver in (FIRST, SECOND):
        assert bounds[solver, LOWER].certified < 2.0 + math.pi < bounds[solver, JUMP].certified
    for formulation in (LOWER, JUMP):
        assert gates.difference(bounds[FIRST, formulation], bounds[SECOND, formulation]) <= TOLERANCE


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
    # Both read from the solver's own object. Neither factorisation needs MKL (ADR 14.3), and only QOCO has such names.
    assert record["settings"]["linear_solver"] == {FIRST: "qdldl", SECOND: "builtin"}[solver]
    assert record["settings"]["status_raw"].startswith("QOCO_") == (solver == SECOND)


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


@pytest.mark.parametrize("solver, other", [(FIRST, SECOND), (SECOND, FIRST)])
def test_a_path_that_runs_the_other_solver_fails_the_lane(tmp_path, monkeypatch, solver, other):
    good = write_program(tmp_path, "good", [[0, 1], [-1, 0], [0, -1]], [3, 0, 0], [1, 0], 1)
    source, entry = Path(child.__file__).read_text(encoding="utf-8"), f'"{solver}": solve_{solver}'
    assert source.count(entry) == 1
    (tmp_path / "fake.py").write_text(source.replace(entry, f'"{solver}": solve_{other}'), encoding="utf-8")
    monkeypatch.setattr(child, "__file__", str(tmp_path / "fake.py"))
    with pytest.raises(limit_lane.LaneFailure, match=f"the {solver} path imported {other}"):
        limit_lane.run_child(solver, good, tmp_path / "good.solution.json")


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
        tree = ast.parse(path.read_text(encoding="utf-8"))
        for node in ast.walk(tree):
            name = node.attr if isinstance(node, ast.Attribute) else node.id if isinstance(node, ast.Name) else None
            assert name not in forbidden, f"{path.name}:{node.lineno} uses {name}"
        plugins = [ast.literal_eval(node.value) for node in tree.body if isinstance(node, ast.Assign)
                   and getattr(node.targets[0], "id", None) == "pytest_plugins"]
        assert path not in LANE_FILES or plugins == [["limit_lane_guard"]], f"{path.name} does not load the guard"


# What tests/conftest.py and pytest can do to a test instead of running it, with the exit code of such a run.
MARKS = {"": 0, "@pytest.mark.slow": 1, "@pytest.mark.zone_a\n@pytest.mark.zone_b": 1, "@pytest.mark.skip(reason='r')": 1,
         "@pytest.mark.xfail": 1}


@pytest.mark.parametrize("marks", MARKS)
def test_a_skipped_test_fails_the_run(tmp_path, marks):
    """The lane's guard beside the repository's own ``conftest.py`` and ``pytest.ini``, which skip by marker."""
    for name in ("conftest.py", "pytest.ini"):
        shutil.copy(HERE / name, tmp_path / name)
    (tmp_path / "limit_lane_sample.py").write_text(
        'import pytest\npytest_plugins = ["limit_lane_guard"]\n\n\ndef test_plain():\n    pass\n\n\n'
        f"{marks}\ndef test_marked():\n    pass\n", encoding="utf-8")
    env = {key: value for key, value in os.environ.items() if key not in ("PYTEST_ADDOPTS", "LADRUNO_RUN_SLOW")}
    done = subprocess.run([sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider", "limit_lane_sample.py"],
                          cwd=tmp_path, env={**env, "PYTHONPATH": str(HERE)}, capture_output=True, text=True, check=False)
    assert done.returncode == MARKS[marks], done.stdout + done.stderr
    assert ("the limit lane may not skip" in done.stdout) == bool(MARKS[marks]), done.stdout


INSTALL = ["pip", "install", "-r", "ci/limit_open_solver_requirements.txt"]
RUN = ["python", "-m", "pytest", "-q", "-p", "no:cacheprovider", "--durations=10"]
THREADS = {"OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"}
DRIVER_TESTS = "Ladruno_files/testbed/limit_analysis/test_solver_study.py"
NEEDED = [WORKFLOW, limit_lane.PINS, HERE.parent / DRIVER_TESTS, *LANE_FILES, *(Path(module.__file__) for module in (limit_lane, child, reference, checker, contract)),
          *(HERE / name for name in ("limit_lane_guard.py", "test_limit_reference.py", "conftest.py", "pytest.ini", "limit_cases.txt",
                                     "data/limit/problem_hashes.json"))]
REPOSITORY = "github.repository == 'nmorabowen/OpenSees'"
LANE_IF = f"!cancelled() && {REPOSITORY} && (github.event_name != 'pull_request' || needs.changes.outputs.lane != 'false')"
PULL_REQUEST = {"branches": ["ladruno"], "types": ["opened", "synchronize", "reopened", "ready_for_review"]}


def scope_job(paths):
    """The ``changes`` job for these paths, with its command on one line. It says ``lane=false`` only if git finds no change."""
    wanted = " ".join(f'"{path}"' for path in paths)
    return {
        "name": "change scope (limit-analysis lane)", "if": f"{REPOSITORY} && github.event_name == 'pull_request'",
        "runs-on": "ubuntu-24.04", "timeout-minutes": 10, "outputs": {"lane": "${{ steps.scope.outputs.lane }}"},
        "steps": [
            {"uses": "actions/checkout@v4", "with": {"fetch-depth": 0}},
            {"name": "change scope", "id": "scope",
             "env": {"BASE_REV": "${{ github.event.pull_request.base.sha }}", "HEAD_REV": "${{ github.event.pull_request.head.sha }}"},
             "run": f'code=0\ngit diff --quiet --no-renames "${{BASE_REV:?}}...${{HEAD_REV:?}}" -- {wanted} || code=$?\n'
                    'if [ "$code" = 0 ]; then echo "lane=false"; else echo "lane=true"; fi >> "$GITHUB_OUTPUT"\n'}]}

def workflow_faults(text):
    """What lets the workflow of this text pass without running every lane file, not start on a change of one, or not
    report on a pull request (the check is to be a required one, O17, and one that never reports blocks the merge).

    The workflow is read as YAML, so a comment counts for nothing, and only what is known to be harmless is allowed. So
    ``continue-on-error``, a condition on a step, ``PYTEST_ADDOPTS`` and a selection of tests are all faults."""
    document = yaml.safe_load(text)
    job, changes, faults = document["jobs"]["limit-open-solver"], document["jobs"]["changes"], []

    def only(what, mapping, allowed):
        faults.extend(f"{what} has {key!r}" for key in mapping if key not in allowed)

    only("the workflow", document, {"name", True, "concurrency", "permissions", "jobs"})       # YAML reads `on` as True
    only("the list of jobs", document["jobs"], {"changes", "limit-open-solver"})
    only("the job", job, {"name", "needs", "if", "runs-on", "timeout-minutes", "env", "steps"})
    only("the environment", job["env"], THREADS)
    if (job["name"], job["needs"], job["if"]) != ("limit-open-solver", "changes", LANE_IF):
        faults.append(f"the job is {job['name']}, needs {job['needs']} and runs if {job['if']}")
    commands = []
    for step in job["steps"]:
        only("a step", step, {"uses", "with"} if "uses" in step else {"name", "run"})
        commands += [shlex.split(step["run"])] if "run" in step else []
    if len(commands) != 3 or commands[0] != INSTALL or commands[1][:len(RUN)] != RUN or commands[2] != [*RUN, DRIVER_TESTS]:
        faults.append(f"the commands are {commands}")
    elif sorted(commands[1][len(RUN):]) != [f"tests/{path.name}" for path in LANE_FILES]:
        faults.append(f"the second command does not run exactly the lane's files: {commands[1][len(RUN):]}")
    if document[True]["pull_request"] != PULL_REQUEST:
        faults.append(f"the job does not report on every pull request: {document[True]['pull_request']}")
    paths = document[True]["push"]["paths"]
    steps = [{**step, "run": re.sub(r"\s*\\\n\s*", " ", step["run"])} if "run" in step else step for step in changes["steps"]]
    if {**changes, "steps": steps} != scope_job(paths):
        faults.append(f"the job `changes` is not the one for the paths of `push`: {changes}")
    root = HERE.parent
    faults += [f"a change of {path.name} does not start the job" for path in NEEDED
               if not any(fnmatch.fnmatch(path.relative_to(root).as_posix(), pattern) for pattern in paths)]
    return faults


def test_the_workflow_runs_every_lane_file(pytestconfig):
    """pytest does not collect these files by itself, so one the workflow does not run would never run."""
    assert len(LANE_FILES) == 4
    assert workflow_faults(WORKFLOW.read_text(encoding="utf-8")) == []
    assert pytestconfig.getini("addopts") == [], "tests/pytest.ini adds options to the command"


GRAVITY = "tests/limit_lane_gravity.py"
PYTEST_STEP = "      - name: L2 replay"


@pytest.mark.parametrize("old, new", [
    (f"          {GRAVITY}\n", ""),
    (GRAVITY, f"{GRAVITY} -k nothing"),
    (GRAVITY, f"{GRAVITY} -m zone_a"),
    (GRAVITY, f"{GRAVITY} --deselect {GRAVITY}::test_rigid_motion_work_passes_at_l0"),
    (GRAVITY, f"{GRAVITY}::test_rigid_motion_work_passes_at_l0"),
    ("          tests/limit_lane_reference.py", "          tests/limit_lane_reference.py || true"),
    (f"          {DRIVER_TESTS}\n", f"          {DRIVER_TESTS} -k nothing\n"),
    (PYTEST_STEP, f"      - continue-on-error: true\n{PYTEST_STEP.replace('-', ' ')}"),
    ("    timeout-minutes: 15\n", "    timeout-minutes: 15\n    continue-on-error: true\n"),
    (PYTEST_STEP, f"      - if: github.event_name == 'push'\n{PYTEST_STEP.replace('-', ' ')}"),
    ("    timeout-minutes: 15\n    env:\n", '    timeout-minutes: 15\n    env:\n      PYTEST_ADDOPTS: "-k nothing"\n'),
    ('      - "tests/conftest.py"\n', ""),
    ('      - "tests/pytest.ini"\n', ""),
    ("    types: [opened,", '    paths: ["tests/limit_*"]\n    types: [opened,'),
    (", ready_for_review]", "]"),
    ("    name: limit-open-solver\n", "    name: open solvers\n"),
    ("outputs.lane != 'false'", "outputs.lane == 'true'"),
    ('            "tests/limit_*" \\\n', ""),
    ("|| code=$?", "|| true"),
    ("${BASE_REV:?}", "${HEAD_REV:?}"),
    ("${BASE_REV:?}", "${BASE_REV}"),
])
def test_the_check_of_the_workflow_sees_a_weaker_one(old, new):
    text = WORKFLOW.read_text(encoding="utf-8")
    assert old in text and workflow_faults(f"{text.replace(old, new)}# {GRAVITY} in a comment is not run\n")


def test_the_change_scope_skips_the_lane_only_for_other_files(tmp_path):
    """The command of ``changes``, run as GitHub runs it, on a pull request that changes, adds, deletes or moves one file."""
    command = yaml.safe_load(WORKFLOW.read_text(encoding="utf-8"))["jobs"]["changes"]["steps"][-1]["run"]
    repo, script, output = tmp_path / "repo", tmp_path / "scope.sh", tmp_path / "output"
    script.write_text(command, encoding="utf-8", newline="\n")
    needed = [path.relative_to(HERE.parent).as_posix() for path in NEEDED]
    other = ["SRC/main.cpp", "tests/test_other.py", "README.md"]
    for name in needed + other:
        (repo / name).parent.mkdir(parents=True, exist_ok=True)
        (repo / name).write_text(f"{name}\n", encoding="utf-8")

    def git(*args):
        done = subprocess.run(["git", "-c", "user.name=lane", "-c", "user.email=lane@example.invalid", "-c", "core.autocrlf=false", *args],
                              cwd=repo, capture_output=True, text=True)
        assert done.returncode == 0, done.stderr
        return done.stdout.strip()

    def commit():
        git("add", "--all")
        git("commit", "--quiet", "--allow-empty", "-m", "change")
        return git("rev-parse", "HEAD")

    def scope(base, head):
        output.write_text("", encoding="utf-8")
        env = {**os.environ, "BASE_REV": base, "HEAD_REV": head, "GITHUB_OUTPUT": output.as_posix()}
        done = subprocess.run([shutil.which("bash"), "-e", script.as_posix()], cwd=repo, env=env, capture_output=True, text=True)
        return output.read_text(encoding="utf-8") if done.returncode == 0 else "the job fails"

    git("init", "--quiet")
    start = commit()

    def pull_request(change):
        git("checkout", "--quiet", "--detach", start)
        change()
        return commit()

    for name in needed + other:
        head = pull_request(lambda name=name: (repo / name).write_text("changed\n", encoding="utf-8"))
        assert scope(start, head) == ("lane=true\n" if name in needed else "lane=false\n"), name
    child_file = repo / "tests/limit_open_solver.py"
    assert scope(start, pull_request((repo / "tests/limit_new.py").touch)) == "lane=true\n"
    assert scope(start, pull_request(child_file.unlink)) == "lane=true\n"
    assert scope(start, pull_request(lambda: child_file.rename(repo / "tests/moved.py"))) == "lane=true\n"
    # The lane changed on the base branch only, after the pull request left it: not a change of the pull request.
    moved_on = pull_request(lambda: child_file.write_text("newer\n", encoding="utf-8"))
    head = pull_request(lambda: (repo / "README.md").write_text("changed\n", encoding="utf-8"))
    assert scope(moved_on, head) == "lane=false\n"
    # git cannot answer, or GitHub gave no revision: the lane runs. Without the `:?` git would compare the head with itself.
    assert scope("0" * 40, head) == "lane=true\n"
    assert scope("", head) == scope(start, "") == "the job fails"
