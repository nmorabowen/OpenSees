"""WP-237d: the pipeline of the ``limit-open-solver`` CI lane (ADR 237, 16.2): export, solve in a child, certify.

One bound of one problem goes through these steps, and every lane test uses them:

1. the reference (``tests/limit_reference.py``) assembles the program and writes it in the frozen format (interface
   15.4), once per problem and formulation;
2. ``tests/limit_open_solver.py`` runs as a **child process**, reads that file and writes a solution file. A second
   solver reads the same bytes (:func:`bound` checks the SHA-256 the child reports);
3. the reference turns the solution vector into a result document (interface 15.3), with the interior field and the
   declared apex face the checker needs for the problem;
4. the independent checker (``tests/limit_certificate.py``) reads the problem and result files from disk and writes a
   certificate with its method report, or a refusal.

A number is a **bound** only when step 4 certified it: :meth:`Bound.certified` raises on anything else, and no test
reads ``result["value"]`` as a bound.

**A missing or failing solver is an error, never a skip.** :class:`LaneFailure` carries what the child printed. The
lane's test files are named ``limit_lane_*.py`` and not ``test_*.py`` on purpose: pytest collects them only when they
are named on the command line, as ``.github/workflows/ladruno_limit.yml`` does, so Zone-A and a developer without the
solvers do not run them, and no skip is needed to arrange that.

What does not go through the child: the interior fields and the apex face of step 3 are the reference's own auxiliary
solves (interface 17.4 step 4, 19.2.1) and call Clarabel in this process, on both solver paths. They are not exported
programs, the checker trusts neither, and a von Mises problem without fixed loads needs none, so there the second path
is free of Clarabel (:func:`needs_interior`).
"""
import copy
import os
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

import limit_certificate as checker
import limit_open_solver as child
import limit_reference as reference
import test_limit_contract as contract

LOWER, CONTROL, JUMP = contract.LOWER_ID, contract.CONTROL_ID, contract.JUMP_ID
FIRST, SECOND = "clarabel", "qoco"          # ADR 237, 14.3 and 16.2: Clarabel first; QOCO the independent second path
PINS = Path(__file__).resolve().parent.parent / "ci" / "limit_open_solver_requirements.txt"
CHILD_TIMEOUT_S = 180.0                     # wall clock of one child; the slowest lane solve takes a few seconds
START_ALLOWANCE_S = 60.0                    # what a child may take beyond the solver's own time limit


class LaneFailure(AssertionError):
    """The solver is missing, failed or was stopped, or the checker certified nothing. Never a skip."""


class NoSolution(LaneFailure):
    """The solver ran and gave no solution. Only a run outside the CI job may answer this with other settings."""


def pinned(name, text=None):
    """The version ``ci/limit_open_solver_requirements.txt`` pins, the one place that states it."""
    found = re.search(rf"^{re.escape(name)}==(\S+)", PINS.read_text(encoding="utf-8") if text is None else text, re.M)
    if not found:
        raise LaneFailure(f"{name} is not pinned in {PINS.name}")
    return found.group(1)


def run_child(solver, program_path, out, timeout=CHILD_TIMEOUT_S, options=()):
    """Run the solver process on an exported program file. Returns the solution document and ``x``."""
    command = [sys.executable, "-I", child.__file__, "--solver", solver, "--program", str(program_path), "--out", str(out),
               *options]
    threads = {name: os.environ.get(name, "2") for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS")}
    try:
        done = subprocess.run(command, capture_output=True, text=True, check=False, timeout=timeout,
                              env={**os.environ, **threads})
    except subprocess.TimeoutExpired as error:
        raise LaneFailure(f"{solver} passed {timeout:.0f} s on {Path(program_path).name}") from error
    if done.returncode != 0:
        kind = NoSolution if done.returncode == child.EXIT_NO_SOLUTION else LaneFailure
        raise kind(f"{solver} exited with {done.returncode} on {Path(program_path).name}: "
                   f"{(done.stderr or done.stdout).strip()[-600:]}")
    document, arrays = contract.load_document(out)
    if document["program_sha256"] != child.program_sha256(program_path) or document["solver"]["name"] != solver:
        raise LaneFailure(f"{Path(out).name} is not {solver}'s solution of {Path(program_path).name}")
    return document, arrays["x"]


def needs_interior(program):
    """Whether the checker needs a producer's interior field for a repair (interface 17.3 step 5, 17.4 step 4)."""
    geo = program.layout["geometry"]
    if program.bound == "upper":
        return bool(np.any(geo.alpha > 0.0))
    fixed_load = np.any(geo.b0) or np.any(np.asarray(geo.arrays["t0"])) or np.any(reference.query_tables(program.problem, program.query)[1])
    return bool(fixed_load or not np.all(geo.k > 0.0))


class Bound:
    """One bound of one problem after the pipeline: the result and what the checker said about it."""

    def __init__(self, problem, arrays, result, result_arrays, outcome):
        self.problem, self.arrays, self.result, self.result_arrays = problem, arrays, result, result_arrays
        self.certificate, self.method, self.refusal = outcome.certificate, outcome.method, outcome.refusal
        self.reasons = outcome.reasons

    @property
    def label(self):
        return f"{self.problem['name']} {self.result['formulation']} by {self.result['solver']['name']}"

    @property
    def admissible(self):
        """Certified, and admissible to a gate with its method report by the contract **and** the checker."""
        return self.certificate is not None \
            and contract.gate_admissible(self.certificate, "ray", self.method, self.result_arrays) \
            and checker.gate_admissible(self.certificate, "ray", self.method, self.result_arrays, self.result)

    @property
    def certified(self):
        """The certified value. Raises when there is none, so no estimate can enter a comparison."""
        if not self.admissible:
            why = f"refused ({self.refusal['kind']}, {self.refusal['stage']})" if self.refusal else f"estimate {self.reasons}"
            raise LaneFailure(f"no certified bound for {self.label}: {why}")
        return self.certificate["value_certified"]


class Lane:
    """Bounds computed through the pipeline, kept by problem, formulation and solver so that no gate solves twice.

    The CI job runs every child once with the child's own settings. A run outside it may give a ``time_limit`` in seconds
    and several ``regularisations``, tried in this order until the solver gives a solution."""

    def __init__(self, directory, time_limit=child.TIME_LIMIT_S, regularisations=(child.STATIC_REGULARISATION,)):
        self.directory, self._programs, self._repairs, self._bounds = Path(directory), {}, {}, {}
        self.time_limit, self.regularisations = float(time_limit), tuple(float(value) for value in regularisations)

    def _solve(self, solver, path, out):
        for value in self.regularisations:
            options = ["--time-limit", repr(self.time_limit), "--static-regularisation", repr(value)]
            try:
                return run_child(solver, path, out, self.time_limit + START_ALLOWANCE_S, options)
            except NoSolution:
                if value == self.regularisations[-1]:
                    raise

    def program(self, problem, arrays, formulation):
        """The reference's program and the exported file, written once."""
        key = (problem["problem_sha256"], formulation)
        if key not in self._programs:
            folder = self.directory / problem["problem_sha256"][:16]
            program = reference.assemble(problem, arrays, formulation, "q")
            reference.export_problem(folder, problem, arrays)
            self._programs[key] = program, reference.export_program(folder, program)
        return self._programs[key]

    def _repair_data(self, key):
        """Interior field and apex face of a program (step 3), shared by the solver paths."""
        if key not in self._repairs:
            program, interior, face = self._programs[key][0], None, None
            if needs_interior(program):
                if program.bound == "lower":
                    interior = reference.lower_interior_field(program)
                else:
                    face = reference.find_apex_zero(program)[0]
                    interior = reference.upper_interior_field(program, apex_zero=face)
            self._repairs[key] = (None if interior is None else interior[:2]), face
        return self._repairs[key]

    def bound(self, problem, arrays, formulation, solver=FIRST):
        key = (problem["problem_sha256"], formulation, solver)
        if key not in self._bounds:
            program, path = self.program(problem, arrays, formulation)
            folder = path.parent / solver
            folder.mkdir(exist_ok=True)
            solution, x = self._solve(solver, path, folder / path.name.replace(".program.json", ".solution.json"))
            interior, face = self._repair_data(key[:2])
            result, _ = reference.export_result(folder, program, solution["solver_status"], x, solution["solver"],
                                                solution["wall_time_s"], interior, face)
            # The checker reads the files, as any consumer of the export would.
            files = [folder / f"{reference.record_stem(problem, 'q', formulation)}.result.json",
                     path.parent / f"{reference.problem_stem(problem)}.problem.json"]
            result, result_arrays = checker.load_document(files[0])
            outcome = checker.check(*checker.load_document(files[1]), result, result_arrays)
            checker.write_outcome(folder, result, outcome)
            self._bounds[key] = Bound(problem, arrays, result, result_arrays, outcome)
        return self._bounds[key]

    def case_bound(self, case, mesh, formulation, solver=FIRST):
        return self.bound(*contract.case_problem_cached(case, mesh), formulation, solver)


_SESSION = {}


@pytest.fixture(scope="session")
def lane(tmp_path_factory):
    """The one lane of a run. The test files import this fixture; pytest would build one per file, so it is kept here."""
    if "lane" not in _SESSION:
        _SESSION["lane"] = Lane(tmp_path_factory.mktemp("limit_lane"))
    return _SESSION["lane"]


def verdict_of(case, bounds, **options):
    """The contract's verdict of a case (interface 17.9) from the records of the pipeline."""
    bounds = list(bounds)
    return contract.evaluate_case(
        case, [b.certificate for b in bounds if b.certificate is not None], [b.result for b in bounds],
        methods=[b.method for b in bounds if b.method is not None],
        refusals=[b.refusal for b in bounds if b.refusal is not None],
        result_arrays={b.result["result_sha256"]: b.result_arrays for b in bounds}, **options)


def changed(problem, arrays, name, **changes):
    """A copy of a problem under a new name, with top-level keys replaced and the hash recomputed."""
    problem = {**copy.deepcopy(problem), **copy.deepcopy(changes), "name": name}
    problem["problem_sha256"] = contract.document_hash(problem, arrays, "problem_sha256")
    return problem, arrays
