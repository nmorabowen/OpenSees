"""WP-237d: the child process of the ``limit-open-solver`` CI lane (ADR 237, 14.2 and 16.2).

It reads one exported program (interface 15.4, ``<stem>.program.json`` with its ``.npz``), hands it to one open
solver, and writes one solution file. It imports numpy, scipy and that solver, and nothing of the limit-analysis
code: not the reference, the contract, the checker or the solver study. So the exported file is the only thing two
solver paths share, and a program that lost information on export cannot be repaired here.

Usage::

    python -I tests/limit_open_solver.py --solver {clarabel,qoco} --program X.program.json --out DIR/X.solution.json

Solvers (versions pinned in ``ci/limit_open_solver_requirements.txt``):

* ``clarabel``: interior point in Rust, on its built-in ``qdldl`` linear solver. The direct solver is named, not left
  on ``auto``, and the solution file carries the name Clarabel reports, so a build that could load MKL is visible.
* ``qoco``: the second path. An independent interior-point code in C, with its own homogenisation, scaling and
  built-in LDL factorisation. It takes ``A_eq x = b_eq`` and ``G x <=_K h`` separately, so the zero cone of the program
  becomes the first block and the second-order cones the second.

Solution file (private to the lane; not a contract format): ``format`` = ``ladruno-limit-lane-solution``,
``format_version``, ``program_sha256`` (SHA-256 of the program's JSON bytes followed by its NPZ bytes, so a solution
names the file it solves), ``solver`` ``{name, version, settings}`` for the contract's result document,
``solver_status`` in the contract's terms (17.9), ``wall_time_s``, ``objective`` ``c^T x``, and ``arrays``, an NPZ with
``x``. Without a solution ``objective`` and ``arrays`` are ``null``.

**A path is one solver.** The linear solver and the raw status in ``settings`` come from the solver's own object, and the
process writes no solution when another solver of this file was imported as well.

Exit codes: 0, a solution was written (``solved`` or ``almost_solved``); 3, the solver ran and gave none (the file
says why); 2, the solver could not run at all (not installed, the program file is not one, or a second solver was imported).
Nothing here skips.
"""
import argparse
import hashlib
import json
import sys
import time
from importlib.metadata import version
from pathlib import Path

import numpy as np
import scipy.sparse as sp

FORMAT_PROGRAM = "ladruno-limit-program"
FORMAT_SOLUTION = "ladruno-limit-lane-solution"
FORMAT_VERSION = 0
TIME_LIMIT_S = 120.0
EXIT_CANNOT_RUN, EXIT_NO_SOLUTION = 2, 3

# The accuracy each solver is asked for, relative. Both sit well below the 1e-6 of the contract's case tolerances. An
# Upper value is a work ratio, so its error is first order in the primal residual: at 1e-8 a jump Upper of the lane was
# up to 3e-7 above its optimum, at 1e-9 about 3e-8. QOCO already ends that close at 1e-8 (its own default is 1e-7).
CLARABEL_TOLERANCE, QOCO_TOLERANCE = 1e-9, 1e-8
# The reference exports redundant equality rows (rank 1204 of 1228 in vm_uniaxial_tension, mesh 1, P2c), so the KKT
# matrix is singular without a static regularisation. With the default one QOCO 0.3.2 stops with a numerical error on
# such programs, and Clarabel ends some of them as almost solved. Both solvers undo it by iterative refinement.
# Not so on a 3D Lower, which is outside the lane: at 1e-7 Clarabel stops with ``InsufficientProgress`` and at its default of
# 1e-8 it answers (upper3d_roller_phi20, mesh 0). ``--static-regularisation`` is for such a run.
STATIC_REGULARISATION = 1e-7
QOCO_REFINEMENT_STEPS = 20
WITH_VALUE = ("solved", "almost_solved")
CLARABEL_STATUS = {"Solved": "solved", "AlmostSolved": "almost_solved", "PrimalInfeasible": "primal_infeasible",
                   "DualInfeasible": "dual_infeasible", "MaxIterations": "iteration_limit", "MaxTime": "time_limit"}
QOCO_STATUS = {"QOCO_SOLVED": "solved", "QOCO_SOLVED_INACCURATE": "almost_solved", "QOCO_MAX_ITER": "iteration_limit"}


class CannotRun(Exception):
    """The solver or the program file is missing or unusable, or two solvers were loaded: the lane fails, it never skips."""


def program_files(path):
    """The two files of an exported program."""
    path = Path(path)
    doc = json.loads(path.read_text(encoding="utf-8"))
    if doc.get("format") != FORMAT_PROGRAM or doc.get("format_version") != FORMAT_VERSION:
        raise CannotRun(f"{path.name}: not a {FORMAT_PROGRAM} file of version {FORMAT_VERSION}")
    return doc, path.with_name(doc["arrays"])


def program_sha256(path):
    """SHA-256 of the program's JSON bytes followed by its NPZ bytes."""
    _, arrays = program_files(path)
    return hashlib.sha256(Path(path).read_bytes() + arrays.read_bytes()).hexdigest()


def read_program(path):
    """``(document, A, b, c)`` of ``min c^T x, A x + s = b, s in {0}^n_zero x SOC x ...``."""
    doc, arrays = program_files(path)
    with np.load(arrays, allow_pickle=False) as npz:
        shape = (int(doc["n_rows"]), int(doc["n_variables"]))
        matrix = sp.csc_matrix((npz["A_data"], npz["A_indices"], npz["A_indptr"]), shape=shape)
        b, c = npz["b"].astype(float), npz["c"].astype(float)
    size = int(doc["n_zero"]) + sum(int(cone["dim"]) * int(cone["count"]) for cone in doc["cones"])
    if size != shape[0] or b.shape != (shape[0],) or c.shape != (shape[1],):
        raise CannotRun(f"{Path(path).name}: cones, b and c do not fit {shape}")
    return doc, matrix, b, c


def cone_dims(doc):
    return [int(cone["dim"]) for cone in doc["cones"] for _ in range(int(cone["count"]))]


def solve_clarabel(doc, matrix, b, c, time_limit, regularisation):
    import clarabel
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.time_limit = time_limit
    settings.direct_solve_method = "qdldl"
    settings.tol_gap_abs = settings.tol_gap_rel = settings.tol_feas = CLARABEL_TOLERANCE
    settings.static_regularization_constant = regularisation
    cones = [clarabel.ZeroConeT(int(doc["n_zero"]))] + [clarabel.SecondOrderConeT(dim) for dim in cone_dims(doc)]
    n = matrix.shape[1]
    solver = clarabel.DefaultSolver(sp.csc_matrix((n, n)), c, matrix, b, cones, settings)
    solution = solver.solve()
    raw = str(solution.status).split(".")[-1]
    used = {"linear_solver": solver.get_info().linsolver.name, "tol_gap_abs": CLARABEL_TOLERANCE,
            "tol_gap_rel": CLARABEL_TOLERANCE, "tol_feas": CLARABEL_TOLERANCE,
            "static_regularization_constant": regularisation, "time_limit": time_limit,
            "iterations": int(solution.iterations), "status_raw": raw}
    return CLARABEL_STATUS.get(raw, "numerical_error"), np.asarray(solution.x, dtype=float), used


def solve_qoco(doc, matrix, b, c, time_limit, regularisation):
    import qoco
    n_zero, dims = int(doc["n_zero"]), cone_dims(doc)
    equalities, cone_rows = sp.csc_matrix(matrix[:n_zero]), sp.csc_matrix(matrix[n_zero:])
    solver = qoco.QOCO()
    options = {"abstol": QOCO_TOLERANCE, "reltol": QOCO_TOLERANCE, "max_ir_iters": QOCO_REFINEMENT_STEPS,
               **{f"kkt_static_reg_{block}": regularisation for block in "PAG"}}
    # setup(n, m, p, P, c, A, b, G, h, l, nsoc, q): P None is a linear objective, l = 0 nonnegative rows. QOCO has no
    # time limit of its own; the parent's timeout stops it.
    solver.setup(matrix.shape[1], cone_rows.shape[0], n_zero, None, c, equalities, b[:n_zero], cone_rows, b[n_zero:],
                 0, len(dims), np.asarray(dims, dtype=np.int32), verbose=0, **options)
    solution = solver.solve()
    raw = str(solution.status)                      # QOCO's own name, "QOCO_..."
    used = {"linear_solver": solver.algebra, **options, "iterations": int(solution.iters), "status_raw": raw}
    return QOCO_STATUS.get(raw, "numerical_error"), np.asarray(solution.x, dtype=float), used


SOLVERS = {"clarabel": solve_clarabel, "qoco": solve_qoco}


def run(solver, program, out, time_limit=TIME_LIMIT_S, regularisation=STATIC_REGULARISATION):
    """Solve ``program`` and write the solution file ``out``. Returns the solver status."""
    try:
        installed = version(solver)
    except ImportError as error:        # PackageNotFoundError
        raise CannotRun(f"open solver {solver!r} is not installed") from error
    doc, matrix, b, c = read_program(program)
    start = time.perf_counter()
    try:
        status, x, settings = SOLVERS[solver](doc, matrix, b, c, float(time_limit), float(regularisation))
    except ImportError as error:
        raise CannotRun(f"open solver {solver!r} does not import: {error}") from error
    wall = time.perf_counter() - start
    others = sorted(name for name in SOLVERS if name != solver and name in sys.modules)
    if others:
        raise CannotRun(f"the {solver} path imported {', '.join(others)}, so it is not an independent path")
    if status in WITH_VALUE and not (x.shape == c.shape and np.all(np.isfinite(x))):
        status = "numerical_error"
    good, out = status in WITH_VALUE, Path(out)
    arrays = out.with_suffix(".npz").name if good else None
    record = {"format": FORMAT_SOLUTION, "format_version": FORMAT_VERSION, "program_sha256": program_sha256(program),
              "solver": {"name": solver, "version": installed, "settings": settings}, "solver_status": status,
              "wall_time_s": wall, "objective": float(c @ x) if good else None, "arrays": arrays}
    if good:
        np.savez(out.with_name(arrays), x=x)
    out.write_text(json.dumps(record, indent=1, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    return status


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--solver", required=True, choices=sorted(SOLVERS))
    parser.add_argument("--program", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--time-limit", type=float, default=TIME_LIMIT_S)
    parser.add_argument("--static-regularisation", type=float, default=STATIC_REGULARISATION)
    args = parser.parse_args(argv)
    try:
        status = run(args.solver, args.program, args.out, args.time_limit, args.static_regularisation)
    except CannotRun as error:
        print(f"limit_open_solver: {error}", file=sys.stderr)
        return EXIT_CANNOT_RUN
    if status not in WITH_VALUE:
        print(f"limit_open_solver: {args.solver} gave no solution of {Path(args.program).name}: {status}", file=sys.stderr)
        return EXIT_NO_SOLUTION
    return 0


if __name__ == "__main__":
    sys.exit(main())
