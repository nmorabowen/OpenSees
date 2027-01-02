"""WP-237d: P0 solver and certification study driver.

Every job is one (case, mesh, formulation, solver) run in its own worker process under a supervisor that
enforces a wall-clock limit and a resident-memory guard and records the peak working set. ``--time-limit`` stops one
solve; ``--wall-limit`` stops the whole job (main solve, apex face, interior field and checker together) and is by
default three solver limits plus 300 s, so a solve that ends near its own limit still reaches the checker. The worker builds
the program with the frozen reference (``tests/limit_reference.py``), solves it, writes problem, result and
interior-field files in the frozen formats, then runs the independent checker (``tests/limit_certificate.py``)
on the files it wrote and keeps each certificate with its ``.certificate.method.json``. Gate evidence is read
only through ``limit_certificate.read_gate_certificate``.

Nothing here edits the reference, the checker or the contract. Every number a run produces is an estimate
until the checker certifies it.

Commands::

    python solver_study.py job    --case C --mesh M --formulation F --solver S --data DIR [--time-limit s] [--wall-limit s]
                                  [--mem-gb g] [--no-apex-zero]     Upper without the declared apex face (tag "noz" by default)
    python solver_study.py queue  --file JOBS.txt --data DIR           one job per line: case mesh formulation solver
                                                                       [preset], or "ladder" in place of the solver
                                                                       (takes --time-limit, --wall-limit, --mem-gb)
    python solver_study.py ladder --case C --mesh M --formulation F --data DIR   the PARDISO ladder (LADDER), one row per rung
                                                                       (same limits, for each rung)
    python solver_study.py table  --data DIR --out SUMMARY.json [--md SUMMARY.md] [--base TEXT] [--diag DIR --diag-out FILE]
    python solver_study.py recheck --old DIR --new DIR [--only TEXT]  stored results through the current checker, no solve
    python solver_study.py feasibility --data DIR [--only TEXT] [--wall-limit s]   the kinematic records of stored jump Uppers
                                                                       of the true-3D cases, no solve (job, ladder and queue
                                                                       write them as they go; run it after a recheck)
    python solver_study.py sizes  --out FILE                           program sizes without solving (assemble only)
    python solver_study.py rankstudy --cases C:M ... --out FILE        dependent Lower equality rows, before and after presolve

Solvers: ``clarabel-qdldl``, ``clarabel-faer``, ``clarabel-pardiso`` (MKL PARDISO; ``not_run`` when the installed
Clarabel cannot load MKL), ``scs``, ``qoco`` (0.3.2; reported ``not_run`` when absent). The name states the linear
solver of the main solve in every row, file stem and record.
Presets (queue tag): see PRESETS; ``driver_presolve`` reduces and scales the program before the solver.
Apex face (contract amendment 2, interface 19.2.1): a frictional Upper declares the conditions the reference's
``find_apex_zero`` finds forced onto the apex as ``apex_zero`` (inside the result hash) and builds its interior
field on that face. On by default; ``--no-apex-zero`` or the preset ``noz`` (key ``driver_apex_zero: false``)
reproduces the behaviour before the amendment. A Lower never declares a face.
Kinematic record: the contract gates each upper3d case on ``kinematic_status`` for meshes 0 to 4 (interface 11.1, 11.2).
For the jump Upper there the checker's ``*.feasibility.json`` is written beside the certificate, with the checked result
as its witness. A record that is missing, failed or made from another result keeps the gate open.
Large data (problems, results, certificates) goes in ``--data``, outside git; the small row files are the
record.
"""
import argparse
import json
import math
import os
import re
import subprocess
import sys
import time
import traceback
import zipfile
import zlib
from pathlib import Path

HERE = Path(__file__).resolve().parent
TESTS = HERE.parents[2] / "tests"
for path in (str(TESTS),):
    if path not in sys.path:
        sys.path.insert(0, path)

ROW_FORMAT = "ladruno-limit-solver-study-row"
ROW_VERSION = 0
ROW_NAME = re.compile(r"(?P<case>[^.]+)\.m(?P<mesh>\d+)\.q\.(?P<formulation>[^.]+\.[^.]+\.[^.]+)\.(?P<solver>[^.]+)(\.(?P<tag>.+))?\.row\.json")
# What a JSON or NPZ file raises that is gone, empty or cut.
UNREADABLE = (OSError, ValueError, EOFError, zipfile.BadZipFile, zlib.error)

# Named budgets. Not certificate tolerances. Calibration: the brief caps a run at 30 minutes and 20 GB; this
# workstation has about 3 GB of free memory when the study starts, so the guard is far below the cap.
TIME_LIMIT_S = 1500.0          # wall-clock stop of one solve inside the worker
# The supervisor's stop for the whole job. The solver limit holds for each solve, and a frictional Upper still has its
# apex-face and interior-field solves and the checker to run after the main one. Calibration: upper3d_fixed_phi10 on
# 25,169 tets was certified after 15,178 s at a 14,400 s solver limit; one limit + 300 s would have killed that job.
WALL_LIMIT_FACTOR = 3.0
SUPERVISOR_SLACK_S = 300.0
MEMORY_GUARD_GB = 2.6          # resident-set guard of the supervisor
POLL_S = 0.2

# Option variants named in queue files. ``driver_*`` keys are consumed by the driver, the rest go to Clarabel.
# presolve: singleton-row elimination, empty and proportional duplicate equality rows dropped, Ruiz scaling with
# cone-preserving row factors (see presolve_program). Calibration note in solver_study_results/presolve.md.
# pd1: PARDISO without its Bunch-Kaufman 2x2 pivots (iparm[20] = 0, 1x1 diagonal pivots as QDLDL) and with pivot
# perturbation 1e-8 (iparm[9] = 8); -2**31 is Clarabel's "leave PARDISO's default". Calibration (2026-12-16, adaptive
# probe): on some Mmg meshes (upper3d_fixed_phi10, 898 tets) PARDISO stops the jump Upper at iteration 1 or 2 with
# InsufficientProgress on every other preset; pd1 solves it, and the value agrees with faer's.
PD1 = {"pardiso_iparm": [{9: 8, 20: 0}.get(i, -2 ** 31) for i in range(64)]}
PRESETS = {"nodyn": {"dynamic_regularization_enable": False},
           "presolve": {"driver_presolve": True},
           "presolve_nodyn": {"driver_presolve": True, "dynamic_regularization_enable": False},
           "relgap1e-3": {"reduced_tol_gap_rel": 1e-3, "reduced_tol_gap_abs": 1e-3},
           "presolve_relgap1e-3": {"driver_presolve": True, "reduced_tol_gap_rel": 1e-3, "reduced_tol_gap_abs": 1e-3},
           "nodyn_relgap1e-3": {"dynamic_regularization_enable": False, "reduced_tol_gap_rel": 1e-3,
                                "reduced_tol_gap_abs": 1e-3},
           "noz": {"driver_apex_zero": False},
           "pd1": PD1,
           "pd1_relgap1e-3": {**PD1, "reduced_tol_gap_rel": 1e-3, "reduced_tol_gap_abs": 1e-3}}
# Calibration of relgap1e-3 (2026-11-19, solver_study_results/presolve.md): Clarabel reports AlmostSolved when its
# last good iterate meets the reduced tolerances; the default reduced gap 5e-5 is missed by Lower runs that break
# down at gaps 5e-5 to 1e-3 with primal and dual residuals <= 2e-6. A looser gap changes only how close the stored
# stress field is to optimal (the Lower is lower by at most about the gap, 0.1 %); admissibility is proved by the
# checker on the full program, never by the solver status. It is not tuned to any reference value.
# Diagnostic variants: each changes one existing Clarabel option, for the cohesion Prandtl Lower stall study
# (2026-11-19). They are not study presets; only a variant that earns its place moves into PRESETS with a note.
DIAG_PRESETS = {
    "sreg1e-7": {"static_regularization_constant": 1e-7},
    "sreg1e-6": {"static_regularization_constant": 1e-6},
    "noequil": {"equilibrate_enable": False},
    "equil50": {"equilibrate_max_iter": 50, "equilibrate_min_scaling": 1e-6, "equilibrate_max_scaling": 1e6},
    "presolveoff": {"presolve_enable": False},
    "step95": {"max_step_fraction": 0.95},
    "irtight": {"iterative_refinement_reltol": 1e-15, "iterative_refinement_abstol": 1e-15,
                "iterative_refinement_max_iter": 50},
    "dyn1e-6": {"dynamic_regularization_delta": 1e-6, "dynamic_regularization_eps": 1e-10},
    "nodyn_sreg1e-7": {"dynamic_regularization_enable": False, "static_regularization_constant": 1e-7},
}
# Clarabel's ``direct_solve_method`` behind each name. MKL PARDISO is allowed by the owner's ruling of 2026-12-15 (ADR
# 237, 14.1) and never required. Its thread count comes from MKL_NUM_THREADS: in Clarabel 0.11.1 a ``max_threads``
# above 0 changes the count after PARDISO's analysis phase and every solve returns non-finite values.
CLARABEL_METHODS = {"clarabel-qdldl": "qdldl", "clarabel-faer": "faer", "clarabel-pardiso": "mkl"}
PARDISO = {"direct_solve_method": "mkl", "max_threads": 0}
SOLVERS = (*CLARABEL_METHODS, "scs", "qoco")
# The PARDISO ladder: (solver, preset) per formulation, tried in order until the checker certifies. A rung changes
# only the solver's path, never the problem. "+retry" repeats the rung before it, because threaded PARDISO is not
# deterministic (upper3d_roller_phi10 mesh 5, Lower: InsufficientProgress, then solved on the same settings).
UPPER_RUNGS = (("clarabel-pardiso", ""), ("clarabel-pardiso", "+retry"), ("clarabel-pardiso", "pd1"), ("clarabel-faer", ""))
LADDER = {
    "lower.p1d-vertex.v0": (("clarabel-pardiso", "relgap1e-3"), ("clarabel-pardiso", "relgap1e-3+retry"),
                            ("clarabel-pardiso", "pd1_relgap1e-3"), ("clarabel-faer", "relgap1e-3")),
    "upper.p2d-jump-bernstein.v0": UPPER_RUNGS,
    "upper.p2c-vertex.v0": UPPER_RUNGS,
}
LADDER_BIG_TETS = 5000         # above this, a fully solved rung that does not certify ends the ladder: hours per rung
SCS_MAX_ITERS = 100_000
SCS_EPS = 1e-6                 # SCS default eps_abs, eps_rel at 1e-4 in 3.2.x; a cross-check, never a certificate


def stem_of(case, mesh, formulation, solver, tag=""):
    return f"{case}.m{mesh}.q.{formulation}.{solver}" + (f".{tag}" if tag else "")


def label_of(row):
    """The solver and tag of a row, which also name its folder under ``certs/``."""
    return row["solver"] + (f".{row['tag']}" if row.get("tag") else "")


# ---------------------------------------------------------------------------------------------------
# Solvers: one canonical program  min c^T x,  A x + s = b,  s in K  (interface 15.4)
# ---------------------------------------------------------------------------------------------------

def peak_gb():
    import psutil
    info = psutil.Process().memory_info()
    return getattr(info, "peak_wset", info.rss) / 2 ** 30


def pardiso_missing():
    """Why the installed Clarabel cannot use MKL PARDISO, in its own words, or None when it can.

    Clarabel refuses an unavailable linear solver only when a solver is built, so a one-variable program asks it.
    """
    import clarabel
    import numpy as np
    import scipy.sparse as sp
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.direct_solve_method = "mkl"
    try:
        clarabel.DefaultSolver(sp.csc_matrix((1, 1)), np.ones(1), sp.csc_matrix([[-1.0]]), -np.ones(1),
                               [clarabel.NonnegativeConeT(1)], settings)
    except Exception as error:      # Clarabel raises a plain Exception
        return f"clarabel {clarabel.__version__}: {error}"
    return None


def solve_clarabel(program, method, time_limit, overrides=None):
    import clarabel
    import numpy as np
    import scipy.sparse as sp
    import limit_reference as ref
    if "direct_solve_method" in (overrides or {}):
        raise ValueError("direct_solve_method is not an override: choose the solver name, which the row and record state")
    if method == "mkl":
        reason = pardiso_missing()
        if reason is not None:
            return "not_run", None, 0.0, None, {"status_raw": "mkl_not_available", "reason": reason}
    cones = ref._clarabel_cones(clarabel, program.n_zero, program.cones)
    n = program.A.shape[1]
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.time_limit = float(time_limit)
    settings.direct_solve_method = method
    if method == "mkl":
        settings.max_threads = PARDISO["max_threads"]
    for key, value in (overrides or {}).items():
        setattr(settings, key, value)
    solver = clarabel.DefaultSolver(sp.csc_matrix((n, n)), np.asarray(program.c, float), sp.csc_matrix(program.A),
                                    np.asarray(program.b, float), cones, settings)
    start = time.perf_counter()
    solution = solver.solve()
    wall = time.perf_counter() - start
    linear = solver.get_info().linsolver
    raw = str(solution.status).split(".")[-1]
    status = ref.CLARABEL_STATUS.get(raw, "numerical_error")
    info = {
        "status_raw": raw, "iterations": int(solution.iterations), "solve_time_s": float(solution.solve_time),
        "linear_solver": linear.name, "linear_solver_threads": int(linear.threads),     # as Clarabel reports them
        "r_prim": float(solution.r_prim), "r_dual": float(solution.r_dual),
        "obj_primal": float(solution.obj_val), "obj_dual": float(solution.obj_val_dual),
        "rel_gap": abs(float(solution.obj_val) - float(solution.obj_val_dual))
        / max(1.0, abs(float(solution.obj_val)), abs(float(solution.obj_val_dual))),
    }
    record = {"name": "clarabel", "version": str(clarabel.__version__),
              "settings": {"defaults": True, "direct_solve_method": method, "overrides": dict(overrides or {}), "time_limit": float(time_limit),
                           "verbose": False, "tol_gap_abs": float(settings.tol_gap_abs),
                           "tol_gap_rel": float(settings.tol_gap_rel), "tol_feas": float(settings.tol_feas),
                           "max_iter": int(settings.max_iter), "status_raw": raw}}
    return status, np.asarray(solution.x, dtype=float), wall, record, info


SCS_STATUS = {"solved": "solved", "solved_inaccurate": "almost_solved", "infeasible": "primal_infeasible",
              "unbounded": "dual_infeasible", "infeasible_inaccurate": "numerical_error",
              "unbounded_inaccurate": "numerical_error", "failure": "numerical_error"}


def solve_scs(program, time_limit):
    import numpy as np
    import scipy.sparse as sp
    import scs
    q = []
    for cone in program.cones:
        q.extend([int(cone["dim"])] * int(cone["count"]))
    data = {"A": sp.csc_matrix(program.A), "b": np.asarray(program.b, float), "c": np.asarray(program.c, float)}
    cone = {"z": int(program.n_zero), "q": q}
    start = time.perf_counter()
    solver = scs.SCS(data, cone, max_iters=SCS_MAX_ITERS, eps_abs=SCS_EPS, eps_rel=SCS_EPS,
                     time_limit_secs=float(time_limit), verbose=False)
    solution = solver.solve()
    wall = time.perf_counter() - start
    info = solution["info"]
    raw = str(info["status"])
    status = SCS_STATUS.get(raw, "numerical_error")
    if raw == "solved (inaccurate - reached max_iters)" or "max_iters" in raw:
        status = "iteration_limit"
    if "time" in raw:
        status = "time_limit"
    x = np.asarray(solution["x"], dtype=float)
    out = {"status_raw": raw, "iterations": int(info["iter"]), "solve_time_s": float(info["solve_time"]) / 1000.0,
           "r_prim": float(info["res_pri"]), "r_dual": float(info["res_dual"]),
           "obj_primal": float(info["pobj"]), "obj_dual": float(info["dobj"]), "rel_gap": float(info["gap"])}
    record = {"name": "scs", "version": str(scs.__version__),
              "settings": {"eps_abs": SCS_EPS, "eps_rel": SCS_EPS, "max_iters": SCS_MAX_ITERS,
                           "time_limit_secs": float(time_limit), "status_raw": raw}}
    return status, x, wall, record, out


def solve_qoco(program, time_limit, overrides=None):
    """QOCO takes ``A_eq x = b_eq``, ``G x <=_K h`` with nonnegative and second-order cones only. The frozen
    programs have a zero cone and second-order cones, so they fit; no PSD cone exists in version 0."""
    try:
        import qoco
    except ImportError:
        return "not_run", None, 0.0, None, {"status_raw": "qoco_not_installed"}
    import numpy as np
    import scipy.sparse as sp
    nz = int(program.n_zero)
    A = sp.csc_matrix(program.A)
    Aeq, G = A[:nz], A[nz:]
    q = []
    for cone in program.cones:
        q.extend([int(cone["dim"])] * int(cone["count"]))
    model = qoco.QOCO()
    n = A.shape[1]
    # qoco 0.3.2: setup(n, m, p, P, c, A, b, G, h, l, nsoc, q, **settings); P=None is a linear objective. QOCO has
    # no time limit of its own; the supervisor's wall-clock kill is the budget.
    known = set(dir(qoco.qoco_ext.QOCOSettings))
    settings = {"verbose": 0}
    settings.update({k: v for k, v in (overrides or {}).items() if k in known})
    start = time.perf_counter()
    model.setup(n, G.shape[0], Aeq.shape[0], None, np.asarray(program.c, float), sp.csc_matrix(Aeq),
                np.asarray(program.b[:nz], float), sp.csc_matrix(G), np.asarray(program.b[nz:], float), 0, len(q),
                np.asarray(q, dtype=np.int32), **settings)
    solution = model.solve()
    wall = time.perf_counter() - start
    raw = str(solution.status)
    status = {"QOCO_SOLVED": "solved", "QOCO_SOLVED_INACCURATE": "almost_solved",
              "QOCO_MAX_ITER": "iteration_limit"}.get(raw, "numerical_error")
    out = {"status_raw": raw, "iterations": int(solution.iters), "solve_time_s": float(solution.solve_time_sec),
           "setup_time_s": float(solution.setup_time_sec), "obj_primal": float(solution.obj),
           "r_prim": float(solution.pres), "r_dual": float(solution.dres), "rel_gap": float(solution.gap)}
    used = {k: getattr(model.settings, k) for k in sorted(known) if not k.startswith("_")}
    from importlib.metadata import version
    record = {"name": "qoco", "version": version("qoco"), "settings": dict(used, status_raw=raw)}
    return status, np.asarray(solution.x, dtype=float), wall, record, out


DRIVER_KEYS = ("driver_presolve", "driver_apex_zero")   # preset keys the driver consumes; never passed to a solver


def solve_program(program, solver, time_limit, overrides=None):
    overrides = dict(overrides or {})
    driver = {key: overrides.pop(key) for key in DRIVER_KEYS if key in overrides}
    if driver.get("driver_presolve"):
        start = time.perf_counter()
        reduced, stats = presolve_program(program)
        stats["wall_s"] = round(time.perf_counter() - start, 3)
        if reduced is None:     # the presolve refused: the solver gets the full program, and the row says so
            status, x, wall, record, info = solve_program(program, solver, time_limit, overrides)
        else:
            status, x, wall, record, info = solve_program(reduced, solver, time_limit, overrides)
            x = None if x is None else reduced.expand(x)
        info["driver_presolve"] = stats
        if record is not None:
            record["settings"]["driver_presolve"] = {"applied": reduced is not None, "fix_tol": PRESOLVE_FIX_TOL,
                                                     "parallel_tol": PRESOLVE_PARALLEL_TOL,
                                                     "ruiz_iters": PRESOLVE_RUIZ_ITERS}
        return status, x, wall, record, info
    if solver in CLARABEL_METHODS:
        return solve_clarabel(program, CLARABEL_METHODS[solver], time_limit, overrides)
    if solver == "scs":
        return solve_scs(program, time_limit)
    if solver == "qoco":
        return solve_qoco(program, time_limit, overrides)
    raise SystemExit(f"unknown solver {solver}")


# ---------------------------------------------------------------------------------------------------
# Driver-side presolve: dependent equality rows and scaling (orchestrator request, 2026-11-19)
# ---------------------------------------------------------------------------------------------------
#
# The solver receives a reduced, scaled program; the field written for the checker is always the full-variable
# vector of the frozen program, so the checker still projects onto and verifies against every original row.
#
# Reduction, exact on the structure:
#   1. Singleton equality rows a_ij x_j = b_i fix x_j = b_i / a_ij. The fixed column is substituted into every row
#      (b <- b - A[:, j] x_j) and removed. Repeated until no singleton is left. Two singletons on one column must
#      agree to PRESOLVE_FIX_TOL (relative), else the presolve stops and the solver gets the full program.
#   2. Equality rows left with no entry are dependent; their right-hand side must be zero to PRESOLVE_FIX_TOL
#      (relative to the row's original norm and b), else the presolve stops as above.
#   3. Equality rows that are scalar multiples of an earlier row (same pattern, values proportional to the
#      relative tolerance) are dependent and dropped after the same right-hand-side check.
# Cone rows are never removed (a cone keeps its dimension); a fixed column only shifts their right-hand side.
# Any other linear dependence is left in place and is counted by ``rankstudy``.
#
# Scaling: PRESOLVE_RUIZ_ITERS sweeps of Ruiz equilibration in the infinity norm. Equality rows get one factor
# each; the rows of one second-order cone share one factor so that the cone is preserved; columns get one factor
# each. The solver sees A~ = R A C, b~ = R b, c~ = C c; the field is x = C x~. The objective value is unchanged.

PRESOLVE_FIX_TOL = 1e-12       # relative consistency of fixed values and of dropped right-hand sides
PRESOLVE_PARALLEL_TOL = 1e-12  # relative tolerance for proportional duplicate rows
PRESOLVE_RUIZ_ITERS = 10       # sweeps; calibration: row and column inf-norms within 2x of 1 after <= 10 sweeps


class Reduced:
    """A reduced program in the interface 15.4 shape, plus the map back to the full variable vector."""

    def __init__(self, A, b, c, n_zero, cones, free, fixed_values, n_full, col_scale, stats):
        self.A, self.b, self.c, self.n_zero, self.cones = A, b, c, n_zero, cones
        self.free, self.fixed_values, self.n_full, self.col_scale, self.stats = free, fixed_values, n_full, col_scale, stats

    def expand(self, x):
        import numpy as np
        full = self.fixed_values.copy()
        full[self.free] = self.col_scale * np.asarray(x, dtype=float)
        return full


def presolve_program(program, scale=True):
    import numpy as np
    import scipy.sparse as sp
    A = sp.csr_matrix(program.A, dtype=float)
    A.sum_duplicates()
    A.eliminate_zeros()
    b = np.asarray(program.b, dtype=float).copy()
    c = np.asarray(program.c, dtype=float).copy()
    m, n = A.shape
    nz = int(program.n_zero)
    row_norm0 = np.sqrt(np.asarray(A.multiply(A).sum(axis=1)).ravel())
    stats = {"rows": m, "n_zero": nz, "cols": n, "fixed_columns": 0, "empty_rows_dropped": 0,
             "duplicate_rows_dropped": 0, "sweeps": 0, "aborted": None}
    fixed = np.full(n, np.nan)
    alive_col = np.ones(n, dtype=bool)
    alive_row = np.ones(nz, dtype=bool)
    csc = A.tocsc()
    E = A[:nz].tocsr()
    counts = np.diff(E.indptr).astype(np.int64)          # live entries per equality row
    bref = np.maximum(row_norm0[:nz], np.abs(b[:nz]))
    # Singleton elimination with a work queue
    queue = [i for i in range(nz) if counts[i] == 1]
    Eind, Edat = E.indices, E.data
    while queue:
        stats["sweeps"] += 1
        next_queue = []
        for i in queue:
            if not alive_row[i] or counts[i] != 1:
                continue
            lo, hi = E.indptr[i], E.indptr[i + 1]
            live = [(Eind[k], Edat[k]) for k in range(lo, hi) if alive_col[Eind[k]]]
            if len(live) != 1:
                continue
            j, a = live[0]
            value = b[i] / a
            alive_row[i] = False
            if not alive_col[j]:
                continue
            fixed[j] = value
            alive_col[j] = False
            stats["fixed_columns"] += 1
            clo, chi = csc.indptr[j], csc.indptr[j + 1]
            rows, vals = csc.indices[clo:chi], csc.data[clo:chi]
            b[rows] -= vals * value
            for r in rows[rows < nz]:
                if alive_row[r]:
                    counts[r] -= 1
                    if counts[r] == 1:
                        next_queue.append(r)
                    elif counts[r] == 0:
                        alive_row[r] = False
                        if abs(b[r]) > PRESOLVE_FIX_TOL * max(1.0, bref[r]):
                            stats["aborted"] = f"inconsistent empty row {int(r)}: b={b[r]!r}"
                            return None, stats
                        stats["empty_rows_dropped"] += 1
        queue = next_queue
    c_fixed = np.where(alive_col, 0.0, np.nan_to_num(fixed))
    # Consistency of every removed equality row against the fixed values, on the original data.
    Afix = A[:nz][:, ~alive_col]
    removed = ~alive_row
    resid = (np.asarray(program.b, float)[:nz] - Afix @ fixed[~alive_col])[removed]
    # Rows removed may still have free columns only if they were singleton rows whose column got fixed elsewhere;
    # those rows have no free entries by construction.
    rel = np.abs(resid) / np.maximum(1.0, bref[removed])
    stats["removed_row_residual_max"] = float(rel.max()) if rel.size else 0.0
    if rel.size and rel.max() > PRESOLVE_FIX_TOL * 1e3:
        stats["aborted"] = f"removed rows inconsistent, max relative residual {rel.max()!r}"
        return None, stats
    free = np.flatnonzero(alive_col)
    keep_eq = np.flatnonzero(alive_row)
    Ared = A[:, free].tocsr()
    # Proportional duplicates among the surviving equality rows
    Eq = Ared[keep_eq]
    seen, drop = {}, []
    for local in range(Eq.shape[0]):
        lo, hi = Eq.indptr[local], Eq.indptr[local + 1]
        idx, val = Eq.indices[lo:hi], Eq.data[lo:hi]
        if idx.size == 0:
            continue
        order = np.argsort(idx)
        idx, val = idx[order], val[order]
        pivot = val[np.argmax(np.abs(val))]
        key = (tuple(idx.tolist()), tuple(np.round(val / pivot, 10).tolist()))
        row = keep_eq[local]
        if key in seen:
            first, first_pivot, first_val = seen[key]
            ratio = pivot / first_pivot
            if np.allclose(val, ratio * first_val, rtol=PRESOLVE_PARALLEL_TOL * 1e3, atol=0.0):
                if abs(b[row] - ratio * b[first]) > PRESOLVE_FIX_TOL * 1e3 * max(1.0, bref[row]):
                    stats["aborted"] = f"inconsistent duplicate rows {int(first)}, {int(row)}"
                    return None, stats
                drop.append(local)
                continue
        seen[key] = (row, pivot, val)
    stats["duplicate_rows_dropped"] = len(drop)
    keep_mask = np.ones(keep_eq.size, dtype=bool)
    keep_mask[drop] = False
    keep_eq = keep_eq[keep_mask]
    rows = np.concatenate([keep_eq, np.arange(nz, m)])
    Ared = Ared[rows].tocsr()
    bred = b[rows]
    cred = c[free]
    nz_red = int(keep_eq.size)
    # Ruiz scaling, cone-preserving
    col_scale = np.ones(free.size)
    if scale:
        row_scale = np.ones(Ared.shape[0])
        blocks = []
        start = nz_red
        for cone in program.cones:
            for _ in range(int(cone["count"])):
                blocks.append((start, start + int(cone["dim"])))
                start += int(cone["dim"])
        block_id = np.full(Ared.shape[0], -1)
        for k, (lo, hi) in enumerate(blocks):
            block_id[lo:hi] = k
        S = Ared.copy()
        for _ in range(PRESOLVE_RUIZ_ITERS):
            r = np.sqrt(np.asarray(abs(S).max(axis=1).todense()).ravel())
            if blocks:
                cone_rows = block_id >= 0
                bmax = np.zeros(len(blocks))
                np.maximum.at(bmax, block_id[cone_rows], r[cone_rows])
                r[cone_rows] = bmax[block_id[cone_rows]]
            r[r == 0.0] = 1.0
            cmax = np.sqrt(np.asarray(abs(S).max(axis=0).todense()).ravel())
            cmax[cmax == 0.0] = 1.0
            S = sp.diags(1.0 / r) @ S @ sp.diags(1.0 / cmax)
            row_scale /= r
            col_scale /= cmax
        Ared = S.tocsr()
        bred = row_scale * bred
        cred = col_scale * cred
        stats["row_scale_range"] = [float(row_scale.min()), float(row_scale.max())]
        stats["col_scale_range"] = [float(col_scale.min()), float(col_scale.max())]
    norms = np.sqrt(np.asarray(Ared[:nz_red].multiply(Ared[:nz_red]).sum(axis=1)).ravel())
    stats.update(rows_out=int(Ared.shape[0]), n_zero_out=nz_red, cols_out=int(free.size),
                 eq_rows_removed=int(nz - nz_red), objective_offset=float(np.asarray(program.c, float) @ c_fixed),
                 eq_row_norm_spread_in=float(row_norm0[:nz][row_norm0[:nz] > 0].max() / row_norm0[:nz][row_norm0[:nz] > 0].min()),
                 eq_row_norm_spread_out=float(norms.max() / norms.min()) if norms.size else None)
    fixed_values = np.nan_to_num(fixed)
    fixed_values[free] = 0.0
    return Reduced(Ared, bred, cred, nz_red, list(program.cones), free, fixed_values, n, col_scale, stats), stats


def equality_nullity(A_eq, shifts=(1e-10, 1e-9)):
    """Number of dependent rows of ``A_eq``: the count of eigenvalues of M = A A^T below a small shift.

    M - sigma I is factorised by SuperLU with no row pivoting in symmetric mode; by Sylvester's law of inertia the
    number of negative pivots is the number of eigenvalues below sigma. Rows with no entry are counted directly.
    The count is taken at two shifts (relative to the largest row norm squared, an upper bound on nothing but a
    scale); equal counts mean a clear spectral gap. Returns (count at each shift, rows with entries, empty rows).
    """
    import numpy as np
    import scipy.sparse as sp
    import scipy.sparse.linalg as sla
    A = sp.csr_matrix(A_eq)
    nnz_rows = np.diff(A.indptr) > 0
    A = A[nnz_rows]
    M = (A @ A.T).tocsc()
    scale = float(abs(M).max())
    counts = []
    for shift in shifts:
        sigma = shift * scale
        lu = sla.splu(M - sigma * sp.identity(M.shape[0], format="csc"), permc_spec="MMD_AT_PLUS_A",
                      diag_pivot_thresh=0.0, options={"SymmetricMode": True})
        pivots = lu.U.diagonal()
        if not np.array_equal(lu.perm_r, lu.perm_c):
            counts.append(None)          # row pivoting happened: the inertia count does not hold
            continue
        counts.append(int(np.sum(pivots < 0.0)))
    return counts, int(nnz_rows.sum()), int((~nnz_rows).sum())


def rank_study(cases, out):
    """Per case and mesh: equality rows, dependent rows before and after the presolve, row-norm spread."""
    import numpy as np
    import limit_reference as ref
    rows = []
    for spec in cases:
        name, mesh = spec.rsplit(":", 1)
        mesh = int(mesh)
        start = time.perf_counter()
        problem, arrays = ref.case_problem(name, mesh)
        program = ref.assemble(problem, arrays, "lower.p1d-vertex.v0", "q")
        nz = int(program.n_zero)
        import scipy.sparse as sp
        A = sp.csr_matrix(program.A)
        norms = np.sqrt(np.asarray(A[:nz].multiply(A[:nz]).sum(axis=1)).ravel())
        item = {"case": name, "mesh": mesh, "n_tets": int(len(arrays["tets"])), "eq_rows": nz, "cols": int(A.shape[1]),
                "eq_row_norm_min": float(norms[norms > 0].min()), "eq_row_norm_max": float(norms.max())}
        try:
            counts, live, empty = equality_nullity(A[:nz])
            item.update(dependent_before=counts, empty_rows_before=empty)
        except Exception as error:
            item["dependent_before"] = f"{type(error).__name__}: {error}"[:200]
        reduced, stats = presolve_program(program, scale=False)
        item["presolve"] = stats
        if reduced is not None:
            try:
                counts, live, empty = equality_nullity(reduced.A[:reduced.n_zero])
                item.update(dependent_after=counts, empty_rows_after=empty)
            except Exception as error:
                item["dependent_after"] = f"{type(error).__name__}: {error}"[:200]
        item["wall_s"] = round(time.perf_counter() - start, 2)
        item["peak_gb"] = round(peak_gb(), 3)
        rows.append(item)
        print(json.dumps({k: v for k, v in item.items() if k != "presolve"}), json.dumps(stats), flush=True)
        Path(out).write_text(json.dumps(rows, indent=1) + "\n", encoding="utf-8")
    return rows


# ---------------------------------------------------------------------------------------------------
# Worker: one job
# ---------------------------------------------------------------------------------------------------

def patch_interior_solves(overrides):
    """Give the reference's interior-field solves the same Clarabel options as the main solve.

    The reference calls ``_clarabel_solve`` with library defaults. This replaces that one function in the worker
    process only; no file of the reference changes. It is what the study's ``nodyn`` variant needs: the interior
    program of a frictional Upper is itself a conic program that stalls under dynamic regularisation.

    The replacement delegates to the reference's own ``_clarabel_solve`` with the merged options, so it follows that
    function's signature instead of copying it. A copy broke when 237b A2b added a ``quadratic`` argument (the
    proximal apex-clearance program): every frictional-Upper interior solve then raised TypeError, the interior
    field was lost, and the certificate fell back to an estimate. ``quadratic`` is passed on only when the reference
    gives one, so a reference without that argument still works.
    """
    import limit_reference as ref

    original = getattr(ref, "_clarabel_solve_unpatched", None) or ref._clarabel_solve
    ref._clarabel_solve_unpatched = original      # patching twice must not wrap the wrapper

    def patched(matrix, b, c, cones, time_limit, extra=None, quadratic=None):
        # ``extra`` is the reference's own per-call retry overrides (CLEARANCE_RETRIES); they apply on top.
        merged = {**overrides, **(extra or {})}
        if quadratic is None:
            return original(matrix, b, c, cones, time_limit, merged)
        return original(matrix, b, c, cones, time_limit, merged, quadratic)
    ref._clarabel_solve = patched


def needs_lower_interior(geo, program):
    """The checker takes a zero interior field for a homogeneous problem with every ``k > 0`` (interface 17.3)."""
    import numpy as np
    import limit_reference as ref
    f0 = ref.query_tables(program.problem, program.query)[1]
    homogeneous = not np.any(geo.b0) and not np.any(np.asarray(geo.arrays["t0"])) and not np.any(f0)
    return not (homogeneous and np.all(geo.k > 0.0))


def _plain(value):
    """A JSON-safe copy of a reference info dict (numpy scalars to Python numbers)."""
    return json.loads(json.dumps(value, default=lambda item: item.item() if hasattr(item, "item") else str(item)))


def kinematic_gate(case, mesh, formulation):
    """True when a ``kinematic_status`` gate line of a true-3D case reads this mesh and formulation (interface 11.2): the
    jump Upper on meshes 0 to 4. Mesh 5 gates nothing in P0 (amendment 3) and gets no record."""
    import test_limit_contract as contract
    if case not in contract.GATE_3D or formulation != contract.JUMP_ID:
        return False
    return ["kinematic_status", "formulation_feasible", "mesh", str(mesh)] in [list(t) for t in contract.ALL_CASES[case]["gate"]]


def feasibility_path(directory, result_path):
    return Path(directory) / (Path(result_path).name[: -len(".result.json")] + ".feasibility.json")


def record_feasibility(row, problem_path, result_path, directory, save):
    """The checker's kinematic record (interface 11.1, 15.5) in ``directory``, with the stored result as its witness.

    The checker runs its certificate procedure on the witness again, so this costs about one more check.
    ``row["feasibility"]`` says what came of it, and is saved as failed before the checker starts. An earlier record is
    removed first and a refusal or an error writes none: a failure leaves the gate item open and never reads as a pass.
    """
    import limit_certificate as lc
    feasibility_path(directory, result_path).unlink(missing_ok=True)
    row["feasibility"] = {"status": "failed", "note": "the checker did not finish"}
    save()
    if row["certificate"]["classification"] == "capacity_refusal":      # it would refuse this witness again
        row["feasibility"]["note"] = "the checker refused the witness: {kind} at {stage}".format(**row["certificate"])
        return
    try:
        problem, arrays = lc.load_document(problem_path)
        witness, fields = lc.load_document(result_path)
        record, _ = lc.feasibility(problem, arrays, witness, fields)
        lc.write_feasibility(directory, witness, record)
        row["feasibility"] = {key: record[key] for key in ("status", "rho_feas", "witness_projection_move",
                                                           "witness_work_reference", "rank", "nullity", "footing_modes")}
    except Exception as error:
        row["feasibility"]["note"] = f"{type(error).__name__}: {error}"[:400]


def declare_apex_zero(row, program, time_limit, enabled):
    """The apex face ``Z`` of interface 19.2.1 for one solved Upper program, or ``None``; records it in ``row``.

    ``find_apex_zero`` reads only the program (not the solution), so it runs on the full program whatever the
    presolve did. A failure (``no_interior_field`` or anything else) is recorded and the result goes to the checker
    without ``Z``, as before the amendment; it never stops the row.
    """
    import limit_reference as ref
    row["apex_zero_enabled"] = bool(enabled)
    row["apex_zero_declared"] = False
    row["n_apex_zero"] = 0
    if not enabled:
        return None
    start = time.perf_counter()
    face = None
    try:
        face, info = ref.find_apex_zero(program, time_limit)
        row["apex_zero_info"] = _plain(info)
    except Exception as error:
        row["apex_zero_info"] = {"failed": f"{type(error).__name__}: {error}"[:400],
                                 "code": getattr(error, "code", None)}
        face = None
    row["apex_zero_wall_s"] = round(time.perf_counter() - start, 3)
    if face is not None and len(face):
        row["apex_zero_declared"] = True
        row["n_apex_zero"] = int(len(face))
        row["n_apex_zero_flow"] = int((face[:, 0] == 0).sum())
        row["n_apex_zero_jump"] = int((face[:, 0] == 1).sum())
        return face
    return None


def worker(case, mesh, formulation, solver, data, time_limit, overrides=None, tag="", solve_only=False):
    import numpy as np
    import limit_certificate as lc
    import limit_reference as ref
    data = Path(data)
    data.mkdir(parents=True, exist_ok=True)
    row = {"format": ROW_FORMAT, "format_version": ROW_VERSION, "case": case, "mesh": mesh,
           "formulation": formulation, "solver": solver, "phases": {}, "peak_gb": {}}
    solver_overrides = {k: v for k, v in (overrides or {}).items() if k not in DRIVER_KEYS}
    if solver == "clarabel-pardiso":     # the reference's own solves too, except the clearance solves it puts on faer
        solver_overrides = {**PARDISO, **solver_overrides}
    if solver_overrides:
        patch_interior_solves(solver_overrides)
    stem = stem_of(case, mesh, formulation, solver, tag)
    row["tag"], row["overrides"] = tag, dict(overrides or {})

    def phase(name, start):
        row["phases"][name] = round(time.perf_counter() - start, 3)
        row["peak_gb"][name] = round(peak_gb(), 3)

    def save():
        (data / f"{stem}.row.json").write_text(json.dumps(row, indent=1, sort_keys=True) + "\n", encoding="utf-8")

    try:
        t = time.perf_counter()
        problem, arrays = ref.case_problem(case, mesh)
        ref.validate(problem, arrays)
        geo = ref.Geometry(problem, arrays)
        row["n_tets"] = int(geo.E)
        phase("build", t)
        t = time.perf_counter()
        program = ref.assemble(problem, arrays, formulation, "q", geometry=geo, validated=True)
        row.update(n_rows=int(program.A.shape[0]), n_vars=int(program.A.shape[1]), nnz=int(program.A.nnz),
                   n_zero=int(program.n_zero), bound=program.bound)
        phase("assemble", t)
        save()
        ref.export_problem(data, problem, arrays)

        t = time.perf_counter()
        status, x, wall, record, info = solve_program(program, solver, time_limit, overrides)
        phase("solve", t)
        row.update(solver_status=status, solver_wall_s=round(wall, 3), solver_record=record, solver_info=info)
        if x is not None and status in ("solved", "almost_solved"):
            row["zero_residual_inf"] = float(np.max(np.abs(program.zero_residual(x)), initial=0.0))
        save()
        if solve_only and x is not None:
            row["value_estimate"] = float(program.value(x)) if status in ("solved", "almost_solved") else None
            return
        if x is None or status not in ("solved", "almost_solved"):
            reason = info.get("reason")
            row["certificate"] = {"classification": "no_value",
                                  "note": f"solver_status {status}" + (f": {reason}" if reason else "")}
            save()
            return

        extra, face = None, None
        frictional = bool(np.any(geo.alpha > 0.0))
        if program.bound == "upper" and frictional:
            t = time.perf_counter()
            face = declare_apex_zero(row, program, time_limit, (overrides or {}).get("driver_apex_zero", True))
            phase("apex_zero", t)
            save()
        t = time.perf_counter()
        try:
            if program.bound == "upper" and frictional:
                extra = ref.upper_interior_field(program, time_limit, apex_zero=face)[:2]
            elif program.bound == "lower" and needs_lower_interior(geo, program):
                found = ref.lower_interior_field(program, time_limit)
                extra = None if found is None else found[:2]
            row["interior"] = "supplied" if extra is not None else "none"
        except Exception as error:   # an interior-field failure is a result, not a crash
            row["interior"] = f"failed: {type(error).__name__}: {error}"
        phase("interior", t)
        save()

        doc, result_arrays = ref.export_result(data, program, status, x, record, wall, extra, apex_zero=face)
        row["result_apex_zero"] = "apex_zero" in result_arrays
        row["result_sha256"] = doc.get("result_sha256")
        row["value_estimate"] = doc["value"]
        row["objective"] = doc["objective"]
        row["result_status"] = doc["solver_status"]
        del program, x
        save()
        if doc["value"] is None:
            row["certificate"] = {"classification": "no_value", "note": f"result status {doc['solver_status']}"}
            return

        t = time.perf_counter()
        stem_ref = ref.record_stem(problem, "q", formulation)
        # One file name per solver so that solvers on one problem do not overwrite each other.
        directory = data / "certs" / (solver + (f".{tag}" if tag else ""))
        directory.mkdir(parents=True, exist_ok=True)
        # The result files are large; keep them only in the certificate directory, beside the gate record.
        (data / f"{stem_ref}.result.json").replace(directory / f"{stem_ref}.result.json")
        (data / f"{stem_ref}.result.npz").replace(directory / f"{stem_ref}.result.npz")
        # The checker reads the files the reference wrote, as an independent consumer would.
        stored = data / f"{ref.problem_stem(problem)}.problem.json", directory / f"{stem_ref}.result.json"
        certify(row, *stored, directory, data)
        phase("check", t)
        if kinematic_gate(case, mesh, formulation):
            save()      # the certificate is on record before the checker runs again
            t = time.perf_counter()
            record_feasibility(row, *stored, directory, save)
            phase("feasibility", t)
    except MemoryError as error:
        row["error"] = {"type": "MemoryError", "message": str(error)[:300], "trace": traceback.format_exc()[-1500:]}
    except Exception as error:
        row["error"] = {"type": type(error).__name__, "message": str(error)[:300], "trace": traceback.format_exc()[-1500:]}
    finally:
        row["peak_gb"]["final"] = round(peak_gb(), 3)
        save()


def read_json(path):
    """(document, "") of one stored JSON file, or (None, why) when a killed job left it empty or cut."""
    try:
        return json.loads(Path(path).read_text(encoding="utf-8")), ""
    except UNREADABLE as error:
        return None, f"unreadable ({type(error).__name__})"


def load_stored(path):
    """(document, arrays, "") as the checker loads them, or (None, None, why) when either file is gone, empty or cut, or
    when the checker refuses the document (a non-finite number)."""
    import limit_certificate as lc
    try:
        return *lc.load_document(path), ""
    except lc.Refusal as error:
        return None, None, f"unreadable ({error.code})"
    except UNREADABLE as error:
        return None, None, read_json(path)[1] or f"arrays unreadable ({type(error).__name__})"


def read_row(path):
    """One row file. A job killed while it wrote its row leaves it empty or cut: then the row says what the file name says,
    without outcome or certificate, so that a result the job stored still counts, as unchecked."""
    path = Path(path)
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except ValueError as error:
        name = ROW_NAME.fullmatch(path.name)
        if name is None:
            raise
        return {"format": ROW_FORMAT, "format_version": ROW_VERSION, **name.groupdict(default=""), "mesh": int(name["mesh"]),
                "bound": name["formulation"].partition(".")[0], "phases": {}, "peak_gb": {},
                "row_file": f"unreadable ({type(error).__name__})"}


def row_result_path(data, row):
    """The stored result document of a row: the rechecked one, else the one beside its certificate or refusal.

    A fresh ``queue`` row carries no ``recheck``; its worker keeps the result beside the certificate (``certs/<label>/``).
    None when neither exists.
    """
    stored = row.get("recheck", {}).get("result_file")
    if stored is not None:
        path = Path(data) / stored
        return path if path.exists() else None
    file = row.get("certificate_file")
    if not file:
        return None
    for suffix in (".certificate.json", ".refusal.json"):
        if file.endswith(suffix):
            path = Path(data) / (file[: -len(suffix)] + ".result.json")
            return path if path.exists() else None
    return None


def stand_in(row, why):
    """The document offered for a result that is lost or unreadable: the row's problem, as the contract lists it, and its
    formulation, but no value. The evaluator can call it ``unchecked`` and nothing better."""
    import test_limit_contract as contract
    return {"unreadable": why, "formulation": row["formulation"],
            "problem_sha256": contract.load_problem_hashes().get(row["case"], {}).get(f"m{row['mesh']}"),
            "result_sha256": f"unreadable: m{row['mesh']} {row['formulation']} {row['solver']} {row.get('tag', '')}"}


def stored_answer(data, row):
    """(certificate or refusal, method report or None, why) that the checker wrote for a row. The document is None when the
    row names none (``why`` is empty) and when it cannot be read (``why`` says so)."""
    import limit_certificate as lc
    file = row.get("certificate_file")
    if not file:
        return None, None, ""
    try:
        if file.endswith(".refusal.json"):
            return lc.load_document(Path(data) / file)[0], None, ""
        return *lc.read_certificate(Path(data) / file), ""
    except UNREADABLE as error:
        return None, None, f"unreadable ({getattr(error, 'code', type(error).__name__)})"


def stored_results(data, row):
    """Every stored result document that a row without a certificate or refusal may have left: [(path, document)].

    The worker writes a result in the data directory, a name that all solvers of one mesh share, and moves it to
    ``certs/<label>/`` just before the checker starts; a killed job leaves it in either place. A stopped recheck names it.
    Only the JSON document is read: a job killed while it wrote may have left no complete array file. A document that is
    empty or cut is still a stored result that nothing checked, so its ``stand_in`` is returned.
    """
    data = Path(data)
    name = f"{row['case']}.m{row['mesh']}.q.{row['formulation']}.result.json"
    paths = [data / "certs" / label_of(row) / name, data / name]
    named = (row.get("recheck") or {}).get("result_file")
    if named is not None:
        paths.insert(0, data / named)
    found = [(path, *read_json(path)) for path in paths if path.exists()]
    return [(path, stand_in(row, why) if document is None else document) for path, document, why in found]


def file_notes(data, row):
    """One line for each file of a row that is lost or cannot be read: a job killed while it wrote leaves one, and so does
    a recheck directory whose results were moved. The table lists them all; ``gate_records`` never makes a pass of one."""
    def name(path):
        return Path(portable_path(path, data)).as_posix()

    stem = stem_of(row["case"], row["mesh"], row["formulation"], row["solver"], row.get("tag", ""))
    notes = [f"{stem}.row.json: {row['row_file']}, read from its name"] if "row_file" in row else []
    answer, _, why = stored_answer(data, row)
    if why:
        notes.append(f"{name(Path(data) / row['certificate_file'])}: {why}")
    if answer is None:
        stored = stored_results(data, row)
        notes += [f"{name(path)}: {document['unreadable']}" for path, document in stored if "unreadable" in document]
        if not stored and (why or row.get("result_sha256")):
            notes.append(f"{stem}: its result is not found")
        return notes
    result = row_result_path(data, row)
    if result is None:
        return notes + [f"{name(Path(data) / row['certificate_file'])}: its result is not found"]
    why = load_stored(result)[2]
    return notes + ([f"{name(result)}: {why}"] if why else [])


def read_gate(path, result_path=None, problem=None):
    """``read_gate_certificate`` with the bound result and its arrays (amendment 2, m1), and the problem.

    A method report that names result arrays (an interior field or a declared apex face) is refused for a gate
    without them (``result_arrays_missing``). The result is taken from ``result_path`` or, by default, from beside the
    certificate, where the worker keeps it; when no result file exists the certificate is read alone.
    ``problem`` is (problem document, problem arrays). Since checker 0.3.3 a record of 0.3.1 or 0.3.2 counts only with it
    (``problem_missing``), and any record is held against it.
    """
    import limit_certificate as lc
    path = Path(path)
    if result_path is None:
        result_path = path.with_name(path.name[: -len(".certificate.json")] + ".result.json")
    result_path = Path(result_path)
    if not result_path.exists():
        return lc.read_gate_certificate(path, problem=problem)
    result, arrays = lc.load_document(result_path)
    return lc.read_gate_certificate(path, result=result, result_arrays=arrays, problem=problem)


# What a row says of its last check. A new check clears all of it before it starts: a check that dies must not leave them.
CHECK_KEYS = ("certificate_file", "gate_admissible", "gate_refusal", "interior_field", "kappa_method", "kappa_eq",
              "repair_mu", "rho_apex", "method_apex_zero", "method_failures_with_arrays", "feasibility")


def clear_check(row):
    for key in CHECK_KEYS:
        row.pop(key, None)


def certify(row, problem_path, result_path, directory, data):
    """Run the independent checker on one stored problem and result and write what it returns.

    ``write_outcome`` writes ``<stem>.certificate.json`` with its ``.certificate.method.json`` beside it, or a
    ``<stem>.refusal.json`` instead (interface 15.6, 15.8, 15.9). Gate admissibility is decided only by
    ``read_gate_certificate`` on the written file; the method report is also checked once more against the result
    arrays, so that its interior-field hash is bound to the field actually stored. The kinematic record of an earlier
    check goes: it has to be made again (``record_feasibility``).
    """
    import limit_certificate as lc
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    clear_check(row)
    feasibility_path(directory, result_path).unlink(missing_ok=True)
    cproblem, carrays = lc.load_document(problem_path)
    cresult, cfields = lc.load_document(result_path)
    try:
        outcome = lc.check(cproblem, carrays, cresult, cfields)
    except lc.Refusal as error:      # malformed documents: nothing is written
        row["certificate"] = {"classification": "refusal", "code": error.code, "note": f"{error}"[:400]}
        return None
    path = lc.write_outcome(directory, cresult, outcome)
    row["certificate_file"] = str(path.relative_to(data))
    if outcome.refusal is not None:
        refusal = outcome.refusal
        row["certificate"] = {"classification": "capacity_refusal", "kind": refusal["kind"], "stage": refusal["stage"],
                              "note": refusal["detail"][:400]}
        row["gate_admissible"] = False
        return path
    cert = outcome.certificate
    row["certificate"] = {
        "classification": cert["classification"], "reasons": list(cert["reasons"]),
        "value_candidate": cert["value_candidate"], "value_certified": cert["value_certified"], "floor": cert["floor"],
        "domain_claim": cert["domain_claim"], "criteria": cert["criteria"], "flow_rule": cert["flow_rule"],
        "interface_laws": cert["interface_laws"], "checks": cert["checks"],
        "method_report": outcome.method is not None,
    }
    row["kappa_eq"] = cert["checks"]["kappa_eq"]
    row["repair_mu"] = cert["checks"]["repair_mu"]
    row["rho_apex"] = cert["checks"].get("rho_apex")
    if outcome.method is not None:
        row["interior_field"] = outcome.method["interior_field"]
        row["method_apex_zero"] = outcome.method.get("apex_zero")
        row["kappa_method"] = outcome.method["kappa"]["method"]
        row["method_failures_with_arrays"] = lc.method_failures(cert, outcome.method, cfields)
    try:
        read_gate(path, result_path, (cproblem, carrays))
        row["gate_admissible"] = not row.get("method_failures_with_arrays")
        if not row["gate_admissible"]:
            row["gate_refusal"] = row["method_failures_with_arrays"][0]
    except lc.Refusal as error:
        row["gate_admissible"] = False
        row["gate_refusal"] = str(error)[:300]
    return path


def normalise_outcome(row):
    """A job counts as completed only when the supervisor saw a clean exit and the worker raised nothing.

    A worker exception (for example ``ModuleNotFoundError``) is caught and stored in ``error`` with exit code 0;
    that row is an ``error``, never ``completed``. A row that the supervisor never finished is ``incomplete``.
    """
    if row.get("error"):
        row["outcome"] = "error"
        row.setdefault("certificate", {"classification": "no_value", "note": f"error {row['error'].get('type')}"})
    elif row.get("outcome") is None:
        row["outcome"] = "incomplete"
        row.setdefault("certificate", {"classification": "no_value", "note": "supervisor record missing"})
    return row


FAILED_OUTCOMES = ("error", "crash", "incomplete", "memory_guard", "timeout")


# ---------------------------------------------------------------------------------------------------
# Supervisor
# ---------------------------------------------------------------------------------------------------

def default_wall_limit(time_limit):
    """The supervisor's stop for one job when ``--wall-limit`` is not given."""
    return WALL_LIMIT_FACTOR * time_limit + SUPERVISOR_SLACK_S


def run_guarded(command, wall_limit, mem_gb):
    """Run one child process under the wall-clock limit and the resident-memory guard.

    Returns (outcome, wall, peak, returncode, tail). The child is left only once it has ended, also when an exception
    or Ctrl-C ends the watch, so ``completed`` always comes with its exit code. A failed sample (psutil raises plain
    ``OSError`` as well as its own errors) loses that sample only; the wall limit holds without samples.
    """
    import psutil
    env = dict(os.environ, LADRUNO_OPENSEES_QUIET="1", APEGMSH_QUIET="1", PYTHONUNBUFFERED="1")
    start = time.perf_counter()
    process = subprocess.Popen(command, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    peak, outcome = 0.0, "completed"
    try:
        while process.poll() is None:
            try:
                handle = psutil.Process(process.pid)
                rss = sum(item.memory_info().rss for item in [handle] + handle.children(recursive=True)) / 2 ** 30
            except Exception:
                rss = 0.0
            peak = max(peak, rss)
            if rss > mem_gb:
                outcome = "memory_guard"
                process.kill()
                break
            if time.perf_counter() - start > wall_limit:
                outcome = "timeout"
                process.kill()
                break
            time.sleep(POLL_S)
        try:
            tail = process.communicate(timeout=30)[0][-600:]
        except Exception:
            tail = ""
    finally:
        if process.poll() is None:
            process.kill()
        process.wait()
    return outcome, time.perf_counter() - start, peak, process.returncode, tail


def supervise(case, mesh, formulation, solver, data, time_limit=TIME_LIMIT_S, mem_gb=MEMORY_GUARD_GB, overrides=None, tag="", solve_only=False,
              wall_limit=None):
    data = Path(data)
    wall_limit = default_wall_limit(time_limit) if wall_limit is None else wall_limit
    data.mkdir(parents=True, exist_ok=True)
    stem = stem_of(case, mesh, formulation, solver, tag)
    row_path = data / f"{stem}.row.json"
    if row_path.exists():
        row_path.unlink()
    command = [sys.executable, str(Path(__file__).resolve()), "worker", "--case", case, "--mesh", str(mesh),
               "--formulation", formulation, "--solver", solver, "--data", str(data), "--time-limit", str(time_limit),
               "--overrides", json.dumps(overrides or {}), "--tag", tag] + (["--solve-only"] if solve_only else [])
    outcome, wall, peak, returncode, tail = run_guarded(command, wall_limit, mem_gb)
    row = read_row(row_path) if row_path.exists() else {
        "format": ROW_FORMAT, "format_version": ROW_VERSION, "case": case, "mesh": mesh,
        "formulation": formulation, "solver": solver, "phases": {}, "peak_gb": {}}
    row.update(outcome=outcome, supervisor_wall_s=round(wall, 2), supervisor_peak_rss_gb=round(peak, 3),
               exit_code=returncode, memory_guard_gb=mem_gb, wall_limit_s=wall_limit)
    if outcome == "completed" and returncode != 0:
        row["outcome"] = "crash"
        row["crash_tail"] = tail
    if outcome != "completed":
        row.setdefault("certificate", {"classification": "no_value", "note": outcome})
    normalise_outcome(row)
    row_path.write_text(json.dumps(row, indent=1, sort_keys=True) + "\n", encoding="utf-8")
    cert = row.get("certificate", {})
    print(f"{case} m{mesh} {formulation} {solver} {tag}: {row['outcome']} status={row.get('solver_status')} "
          f"it={row.get('solver_info', {}).get('iterations')} wall={wall:.1f}s peak={peak:.2f}GB "
          f"cert={cert.get('classification')} kappa={row.get('kappa_eq')} n_Z={row.get('n_apex_zero')} "
          f"kinematic={row.get('feasibility', {}).get('status')}", flush=True)
    return row


def ladder(case, mesh, formulation, data, time_limit=TIME_LIMIT_S, mem_gb=MEMORY_GUARD_GB, wall_limit=None):
    """Walk ``LADDER`` until the checker certifies. Every attempted rung is a job with its own row, named by its solver
    and preset (a retry's tag ends in ``retry``), so nothing that was tried is lost. Returns the rows in order.

    A retry runs only after a completed run whose solve gave no value. The ladder also ends where another rung cannot
    help: a time or memory stop (the supervisor's, or a solver that reached its own limit), a checker capacity refusal, a fully solved large mesh that did not certify, or a
    Clarabel without MKL (the machine lacks the ladder's solver; faer must then be asked for by name).
    """
    rows = []
    for solver, preset in LADDER[formulation]:
        name, retry, _ = preset.partition("+retry")
        if retry and (rows[-1]["outcome"] != "completed" or rows[-1].get("solver_status") in ("solved", "almost_solved")):
            continue
        row = supervise(case, mesh, formulation, solver, data, time_limit, mem_gb, PRESETS[name] if name else None,
                        preset.replace("+", "_").lstrip("_"), wall_limit=wall_limit)
        rows.append(row)
        kind, status = row.get("certificate", {}).get("classification"), row.get("solver_status")
        if (kind == "certified_bound" and row.get("gate_admissible")) or kind == "capacity_refusal" \
                or row["outcome"] in ("timeout", "memory_guard") or status in ("time_limit", "not_run") \
                or (status == "solved" and row.get("n_tets", 0) > LADDER_BIG_TETS):
            break
    return rows


def queue(path, data, time_limit, mem_gb, wall_limit=None):
    for line in Path(path).read_text().splitlines():
        line = line.split("#")[0].split()
        if len(line) == 4 and line[3] == "ladder":
            ladder(line[0], int(line[1]), line[2], data, time_limit, mem_gb, wall_limit)
        elif len(line) in (4, 5):
            tag = line[4] if len(line) == 5 else ""
            supervise(line[0], int(line[1]), line[2], line[3], data, time_limit, mem_gb, PRESETS.get(tag, DIAG_PRESETS.get(tag)), tag,
                      wall_limit=wall_limit)


# ---------------------------------------------------------------------------------------------------
# Recheck: stored results under an amended checker, without solving again
# ---------------------------------------------------------------------------------------------------

RECHECK_TIME_LIMIT_S = 1800.0   # one checker run; the slowest stored check took about 50 s


def stored_result(old, row):
    """The stored result of one row in the old data directory, or None.

    A row with a certificate or refusal names it; the result sits beside it. A row stopped before its checker answered
    leaves the result where ``stored_results`` looks. It is taken only when it is this row's: by the result hash the row
    recorded or, when the job died before that, by a solver record that names the row's solver path and overrides (a row
    read from its file name has no overrides to compare). An unreadable result is named when no readable one is this
    row's: its recheck fails, and it still reads ``unchecked`` in the new table.
    """
    file = row.get("certificate_file")
    if file:
        return row_result_path(old, {"certificate_file": file.replace("\\", "/")})
    unreadable = None
    for path, document in stored_results(old, row):
        if "unreadable" in document:
            unreadable = unreadable or path
            continue
        record = document.get("solver", {})
        settings = record.get("settings", {})
        if row.get("result_sha256"):
            same = document.get("result_sha256") == row["result_sha256"]
        elif row["solver"].startswith("clarabel"):
            same = record.get("name") == "clarabel" and settings.get("direct_solve_method") == CLARABEL_METHODS.get(row["solver"]) \
                and ("row_file" in row or settings.get("overrides", {}) == row.get("overrides", {}))
        else:
            same = record.get("name") == row["solver"]
        if same:
            return path
    return unreadable


def portable_path(path, base):
    """``path`` relative to the data directory ``base``, so that committed summaries name no machine paths.

    Readers join it back with ``Path(data) / stored``; a stored absolute path (rows written before 2026-11-22) still
    reads, because joining onto an absolute path keeps it.
    """
    try:
        return os.path.relpath(Path(path), Path(base))
    except ValueError:      # another drive: nothing relative exists
        return str(path)


def recheck_start(old, new, row_name):
    """(row, its stored result or None, its certificate entry) as a recheck starts from them: the row of ``old``, which
    keeps nothing of its own check but ``old_certificate``."""
    row = normalise_outcome(read_row(old / row_name))
    previous = row.pop("certificate", {})
    row["old_certificate"] = {"classification": previous.get("classification"),
                              "value_certified": previous.get("value_certified"),
                              "reasons": previous.get("reasons"), "file": row.get("certificate_file")}
    result = stored_result(old, row)
    clear_check(row)
    row["recheck"] = {"result_file": None if result is None else portable_path(result, new)}
    return row, result, previous


def recheck_one(old, new, row_name):
    """Worker of ``recheck``: the amended checker on one stored problem and result. Writes the new row."""
    old, new = Path(old), Path(new)
    row, result, previous = recheck_start(old, new, row_name)
    start = time.perf_counter()
    try:
        if result is None:
            row["certificate"] = dict(previous) if previous.get("classification") == "no_value" else \
                {"classification": "no_value", "note": "no stored result"}
        else:
            problem = old / f"{row['case']}.m{row['mesh']}.problem.json"
            certify(row, problem, result, new / "certs" / label_of(row), new)
    except Exception as error:
        row["recheck"]["error"] = {"type": type(error).__name__, "message": str(error)[:300],
                                   "trace": traceback.format_exc()[-1500:]}
        row["certificate"] = {"classification": "no_check", "note": f"recheck error {type(error).__name__}"}
    row["recheck"]["wall_s"] = round(time.perf_counter() - start, 3)
    row["recheck"]["peak_gb"] = round(peak_gb(), 3)
    (new / row_name).write_text(json.dumps(row, indent=1, sort_keys=True) + "\n", encoding="utf-8")


def recheck(old, new, mem_gb=MEMORY_GUARD_GB, only=None):
    """Every stored row of ``old`` through the current checker into ``new``; ``old`` is only read."""
    old, new = Path(old), Path(new)
    new.mkdir(parents=True, exist_ok=True)
    names = sorted(p.name for p in old.glob("*.row.json"))
    for name in names:
        if only and only not in name:
            continue
        target = new / name
        target.unlink(missing_ok=True)
        # Removed here too: a child that dies before ``certify`` must not leave the record of an earlier recheck.
        row = read_row(old / name)
        record = f"{row['case']}.m{row['mesh']}.q.{row['formulation']}.feasibility.json"
        (new / "certs" / label_of(row) / record).unlink(missing_ok=True)
        command = [sys.executable, str(Path(__file__).resolve()), "recheck-one", "--old", str(old), "--new", str(new),
                   "--row", name]
        outcome, wall, peak, code, tail = run_guarded(command, RECHECK_TIME_LIMIT_S, mem_gb)
        row = read_row(target) if target.exists() else {}
        if "recheck" not in row:    # the child died before it wrote its row, or while it did: the old row, with no certificate
            row = recheck_start(old, new, name)[0]
            row["certificate"] = {"classification": "no_check", "note": f"recheck {outcome} exit {code}"}
            row["recheck"]["tail"] = tail
        row["recheck"].update(outcome=outcome if code == 0 or outcome != "completed" else "crash",
                              supervisor_wall_s=round(wall, 2), supervisor_peak_rss_gb=round(peak, 3), exit_code=code)
        target.write_text(json.dumps(row, indent=1, sort_keys=True) + "\n", encoding="utf-8")
        old_c, new_c = row["old_certificate"]["classification"], row["certificate"].get("classification")
        print(f"{name}: {row['recheck']['outcome']} {old_c} -> {new_c} wall={wall:.1f}s peak={peak:.2f}GB "
              f"{row.get('gate_refusal', '')}", flush=True)


def problem_of(result_path, row):
    """The problem file of a stored result: the worker keeps it in the data directory, and the result beside it or in
    ``certs/<label>/`` below it. A rechecked row's result is still in the directory it was solved in."""
    name = f"{row['case']}.m{row['mesh']}.problem.json"
    folder = Path(result_path).parent
    return folder / name if (folder / name).exists() else folder.parent.parent / name


def stored_problem(data, row):
    """((problem document, problem arrays), "") of a row's stored result, or (None, why) when they cannot be read.

    ``why`` is empty when no result or no problem file is there. Without its problem a record of an older checker is refused
    (``problem_missing``) and one of the current checker counts on its own, as the checker decides.
    """
    result = row_result_path(data, row)
    path = None if result is None else problem_of(result, row)
    if path is None or not path.exists():
        return None, ""
    document, arrays, why = load_stored(path)
    return (None, f"{Path(portable_path(path, data)).as_posix()}: {why}") if why else ((document, arrays), "")


def feasibility_one(data, row_name):
    """Worker of ``feasibility``: one stored row. Writes the record beside its certificate, and the row."""
    data = Path(data)
    row = read_row(data / row_name)

    def save():
        (data / row_name).write_text(json.dumps(row, indent=1, sort_keys=True) + "\n", encoding="utf-8")

    result = row_result_path(data, row)
    record_feasibility(row, problem_of(result, row), result, (data / row["certificate_file"]).parent, save)
    save()


def feasibility(data, mem_gb=MEMORY_GUARD_GB, only=None, wall_limit=RECHECK_TIME_LIMIT_S):
    """The kinematic record of every stored result that a gate line of a true-3D case reads, without solving again."""
    data = Path(data)
    for path in sorted(data.glob("*.row.json")):
        row = read_row(path)
        if (only and only not in path.name) or not kinematic_gate(row["case"], row["mesh"], row["formulation"]):
            continue
        result = row_result_path(data, row)
        if not row.get("certificate_file") or result is None:
            print(f"{path.name}: no record, the row has no certificate with a stored result", flush=True)
            continue
        # Removed here too: a worker that dies on its first line must not leave the record it was asked to replace.
        feasibility_path((data / row["certificate_file"]).parent, result).unlink(missing_ok=True)
        command = [sys.executable, str(Path(__file__).resolve()), "feasibility-one", "--data", str(data), "--row", path.name]
        outcome, wall, peak, code, tail = run_guarded(command, wall_limit, mem_gb)
        after = read_row(path)
        if "row_file" not in after:     # else the child was killed while it wrote: the row stays as it was
            row = after
        if outcome != "completed" or code != 0:
            row["feasibility"] = {"status": "failed", "note": f"{outcome}, exit code {code}: {tail}"[:400]}
            path.write_text(json.dumps(row, indent=1, sort_keys=True) + "\n", encoding="utf-8")
        print(f"{path.name}: {row['feasibility']['status']} rho_feas={row['feasibility'].get('rho_feas')} wall={wall:.1f}s "
              f"peak={peak:.2f}GB {row['feasibility'].get('note', '')}", flush=True)


# ---------------------------------------------------------------------------------------------------
# Table and sizes
# ---------------------------------------------------------------------------------------------------

def _midpoint_gap(low, high):
    """The skill's gap: (U - L) / ((U + L) / 2), only for a certified pair with 0 < L <= U."""
    return (high - low) / (0.5 * (high + low)) if low is not None and high is not None and 0.0 < low <= high else None


def superseded(data, row, hashes):
    """True when a row's certificate or refusal (without either, its own stored result) names a problem that the contract
    no longer lists for that case and mesh.

    A re-meshed fixture (amendment 4, OD6: upper3d_phi10_d) leaves records that stay true of the old mesh and count
    for nothing on the new one; a value of theirs must not stand for the mesh, nor hide a current record.
    """
    current = hashes.get(row["case"], {}).get(f"m{row['mesh']}")
    if current is None:
        return False
    answer = stored_answer(data, row)[0]
    if answer is not None:
        return answer["problem_sha256"] != current
    return any(document["problem_sha256"] != current for _, document in stored_results(data, row)
               if document["result_sha256"] == row.get("result_sha256"))


def gate_records(data, rows, case):
    """The checker records of one case for the frozen contract evaluator (interface 17.9).

    Per (mesh, formulation) the best gate-admissible certificate is offered (largest Lower, smallest Upper), with its
    result document and method report; where none is admissible, every estimate certificate and refusal is offered
    so that the evaluator names the cause. Result documents are read from the stored result files.

    A row with neither certificate nor refusal (its checker was killed or never ran) offers its stored results alone,
    which the evaluator calls ``unchecked``: never withheld, P0 stays open (interface 11.3). Left out, they would read as
    ``missing``, which OD2 withholds at 30 degrees. The evaluator ignores a result of a problem it does not list.

    What is lost or unreadable stays open in the same way. A certificate or refusal whose result is not found is offered
    alone, and the evaluator calls it invalid (``certificate_without_candidate``); one that cannot be read itself leaves its
    result ``unchecked``, and so does one that a recheck could not repeat because the result is gone. ``file_notes`` names
    the files.
    """
    chosen, others, unanswered = {}, {}, {}
    for row in rows:
        if row["case"] != case or row.get("superseded"):
            continue
        key = (row["mesh"], row["formulation"])
        answer, _, why = stored_answer(data, row)
        if answer is None:
            documents = [document for _, document in stored_results(data, row)]
            if not documents and (why or (row.get("old_certificate") or {}).get("file")):
                documents = [stand_in(row, "its result is not found")]
            unanswered.setdefault(key, []).extend(documents)
            continue
        if row.get("gate_value") is not None and row_result_path(data, row) is not None:
            current = chosen.get(key)
            value = row["gate_value"]
            if current is None or (value > current["gate_value"] if row["bound"] == "lower" else value < current["gate_value"]):
                chosen[key] = row
        else:
            others.setdefault(key, []).append(row)
    offered = list(chosen.values()) + [row for key, items in others.items() if key not in chosen for row in items]
    certificates, methods, refusals, arrays_of = [], [], [], {}
    results = [document for key, documents in unanswered.items() if key not in chosen for document in documents]
    for row in offered:
        answer, method, _ = stored_answer(data, row)
        result_path = row_result_path(data, row)
        if result_path is not None:
            result, arrays, why = load_stored(result_path)
            results.append(stand_in(row, why) if result is None else result)
            if arrays is not None:
                arrays_of[result["result_sha256"]] = arrays
        if row["certificate_file"].endswith(".refusal.json"):
            refusals.append(answer)
            continue
        certificates.append(answer)
        if method is not None:
            methods.append(method)
    return certificates, results, methods, refusals, chosen, arrays_of


def kinematic_records(data, rows, case):
    """(the checker's ``*.feasibility.json`` records of one case under ``data``, one line per record that is no pass).

    A record speaks for the result it was made from, so it is offered only when the result or certificate stored beside it
    is that result, of the same problem. Another one beside it means that an earlier run left the record; nothing beside it,
    or a file that cannot be read, means that nothing in the study shows what it was made from. A record of a problem that
    the contract no longer lists counts for nothing and is not listed.
    """
    import test_limit_contract as contract
    current = contract.load_problem_hashes()[case].values()
    records, notes = [], []
    for path in sorted(data.rglob(f"{case}.m*.feasibility.json")):
        name = path.relative_to(data).as_posix()
        record, _, why = load_stored(path)
        if record is None:
            notes.append(f"{name}: {why}")
            continue
        if record["problem_sha256"] not in current:
            continue
        others = [path.with_name(path.name[: -len(".feasibility.json")] + end) for end in (".result.json", ".certificate.json")]
        beside = [read_json(other)[0] for other in others if other.exists()]
        if not beside:
            notes.append(f"{name}: not offered, neither a result nor a certificate is stored beside it")
            continue
        if None in beside:
            notes.append(f"{name}: not offered, the result or certificate beside it is unreadable")
            continue
        made_from = (record["witness_result_sha256"], record["problem_sha256"])
        if any((other["result_sha256"], other["problem_sha256"]) != made_from for other in beside):
            notes.append(f"{name}: not offered, its witness is not the result stored beside it")
            continue
        records.append(record)
        if record["status"] != "formulation_feasible":
            notes.append(f"{name}: {record['status']}, rho_feas {record['rho_feas']:.3g}")
    for row in rows:
        if row["case"] == case and not row.get("superseded") and row.get("feasibility", {}).get("status") == "failed":
            notes.append(stem_of(case, row["mesh"], row["formulation"], row["solver"], row.get("tag", ""))
                         + f": failed, {row['feasibility']['note']}")
    return records, notes


def gate_verdicts(data, rows):
    """Every active case with a frozen gap gate and every true-3D case, judged by the contract's own evaluator.

    The true-3D cases have no gap gate since amendment 3 (OD5): their P0 items are whatever gate lines the contract
    lists, the recorded gaps gate nothing, and the 3D gap limits are P4 targets, named here and not judged.
    """
    import test_limit_contract as contract
    out = []
    for name in contract.ACTIVE:
        case = contract.ALL_CASES[name]
        gap_gates = [tokens for tokens in case["gate"] if tokens[0] == "gap_le"]
        if not gap_gates and name not in contract.GATE_3D:
            continue
        certificates, results, methods, refusals, chosen, arrays_of = gate_records(data, rows, name)
        kinematic, kinematic_notes = kinematic_records(data, rows, name)
        verdict = contract.evaluate_case(case, certificates, results, kinematic, methods, refusals=refusals,
                                         result_arrays=arrays_of)
        lowers = [f for f in case["formulation"] if f.startswith("lower")]
        uppers = [f for f in case["formulation"] if f.startswith("upper")] + list(case.get("control") or [])
        mine = [row for row in rows if row["case"] == name and not row.get("superseded")]
        meshes_run = sorted({row["mesh"] for row in mine})
        per_mesh = []
        for mesh in range(len(case["mesh"])):
            entry = {"mesh": mesh, "run": mesh in meshes_run}
            low = chosen.get((mesh, lowers[0]))
            entry["lower"] = None if low is None else {"value": low["gate_value"], "run": low["label"]}
            if low is None:
                estimates = [r["value_estimate"] for r in mine if r["mesh"] == mesh and r["formulation"] == lowers[0]
                             and r.get("value_estimate") is not None]
                if estimates:
                    entry["lower_estimate"] = max(estimates)
            for upper in uppers:
                kind = "jump" if "jump" in upper else "control"
                up = chosen.get((mesh, upper))
                entry[f"upper_{kind}"] = None if up is None else {"value": up["gate_value"], "run": up["label"]}
                entry[f"gap_{kind}"] = _midpoint_gap(None if low is None else low["gate_value"],
                                                     None if up is None else up["gate_value"])
                if up is None:
                    estimates = [r["value_estimate"] for r in mine if r["mesh"] == mesh and r["formulation"] == upper
                                 and r.get("value_estimate") is not None]
                    if estimates:
                        entry[f"upper_{kind}_estimate"] = min(estimates)
            per_mesh.append(entry)
        if gap_gates:
            limit_name, gate_mesh = gap_gates[0][1], int(gap_gates[0][3])
            gap_items = [item for item in verdict["items"] if item["kind"] == "gap_le"]
            gate = {"gap_limit": limit_name, "gap_limit_value": contract.TOLERANCES[limit_name], "gate_mesh": gate_mesh,
                    "gate_mesh_run": gate_mesh in meshes_run, "gap_gate_items": gap_items,
                    "gap_gate_passed": bool(gap_items) and all(item["status"] == "pass" for item in gap_items)}
        else:
            target = "MAX_GAP_3D_VM" if case["phi_deg"] == 0.0 else "MAX_GAP_3D_DP"     # interface 11.2, 17.8
            gate = {"gate_items": verdict["items"], "gap_records": verdict["records"], "kinematic_notes": kinematic_notes,
                    "p4_target": {"name": target, "value": contract.TOLERANCES[target]}}
        out.append({
            **gate, "case": name, "class": case["class"], "meshes_run": meshes_run,
            "case_passed": verdict["passed"], "claim_withheld": verdict["claim_withheld"],
            "p0_blocking": verdict["p0_blocking"], "stop_program": verdict["stop_program"],
            "invalid_records": verdict["invalid_records"],
            "failed_items": [[item["kind"], item["mesh"], item["formulation"], item["cause"]] for item in verdict["items"]
                             if item["status"] == "fail"],
            "file_notes": [line for row in mine for line in row.get("file_notes", [])], "per_mesh": per_mesh,
        })
    return out


def gate_cell(items, kind):
    """One kind of gate item of an evaluated case: ``pass``, or every cause with the meshes it failed on."""
    causes = {}
    for item in items:
        if item["kind"] == kind and item["status"] == "fail":
            causes.setdefault(item["cause"], []).append(str(item["mesh"]))
    return "; ".join(f"{cause} m{','.join(meshes)}" for cause, meshes in causes.items()) or "pass"


def table(data, out, md=None, base=""):
    """Summary of every row, with the best certified bracket per (case, mesh) and the frozen gap gates.

    Certified values are read only through ``read_gate_certificate``. The best Lower is the largest certified Lower
    of any solver run, the best Upper the smallest certified Upper of one formulation; each is a certified bound on
    its own, so the pair is a bracket as the checker's ``bracket`` decides, never as arithmetic here. Gate verdicts
    come from the contract's own ``evaluate_case``. A row whose job raised, crashed, ran out of memory or time, or
    never finished counts as a failed job, whatever its certificate says. A file that is lost, empty or cut never stops the
    table and never passes: it is listed in ``file_notes``.
    """
    import datetime
    import limit_certificate as lc
    import test_limit_contract as contract
    data = Path(data)
    hashes = contract.load_problem_hashes()
    rows = [normalise_outcome(read_row(p)) for p in sorted(data.glob("*.row.json"))]
    gate, result_paths = {}, {}

    def loaded(path):
        """(result document, result arrays) for ``bracket``, read only when a pair is formed."""
        return None if path is None else lc.load_document(path)

    for index, row in enumerate(rows):
        row["label"] = label_of(row)
        file = row.get("certificate_file")
        row["gate_value"] = None
        notes = file_notes(data, row)
        problem, why = stored_problem(data, row)
        problem_notes = [why] if why else []
        if notes or problem_notes:
            row["file_notes"] = notes + problem_notes
        if superseded(data, row, hashes):
            row["superseded"] = True
            row["gate_refusal"] = "superseded_problem: the contract lists another problem for this case and mesh"
            continue
        if file and file.endswith(".certificate.json") and not row.get("method_failures_with_arrays"):
            try:
                result_path = row_result_path(data, row)
                certificate, method = read_gate(data / file, result_path, problem)
                result_paths[index] = result_path
                row["gate_value"], row["gate_floor"] = certificate["value_certified"], certificate["floor"]
                row["kappa_eq"] = certificate["checks"]["kappa_eq"]
                gate[index] = (certificate, method)
            except lc.Refusal as error:
                row["gate_refusal"] = str(error)[:200]
            except UNREADABLE:
                if not notes:
                    raise
                row["gate_refusal"] = f"unreadable_file: {notes[0]}"
    best = {}
    for index, (certificate, method) in gate.items():
        row = rows[index]
        key = (row["case"], row["mesh"])
        kind = "lower" if row["bound"] == "lower" else ("jump" if row["formulation"] == lc.JUMP_ID else "control")
        entry = best.setdefault(key, {})
        value = certificate["value_certified"]
        if kind not in entry or (kind == "lower" and value > entry[kind][0]) or (kind != "lower" and value < entry[kind][0]):
            entry[kind] = (value, certificate, method, row["label"], result_paths.get(index), row)
    brackets = []
    for (case, mesh), entry in sorted(best.items()):
        for kind in ("jump", "control"):
            if "lower" in entry and kind in entry:
                low, up = entry["lower"], entry[kind]
                item = {"case": case, "mesh": mesh, "upper_formulation": up[1]["formulation"], "lower": low[0],
                        "upper": up[0], "lower_run": low[3], "upper_run": up[3]}
                try:
                    # Either problem will do: ``bracket`` holds both certificates against the one that it is given.
                    problem = stored_problem(data, low[5])[0] or stored_problem(data, up[5])[0]
                    record = lc.bracket(low[1], up[1], low[2], up[2], lower_result=loaded(low[4]),
                                        upper_result=loaded(up[4]), problem=problem)
                    item.update(status=record["status"], gap=record["gap"], domain_claim=record["domain_claim"])
                except lc.Refusal as error:
                    item["status"] = f"refused: {error}"[:120]
                brackets.append(item)
        for kind in ("lower", "jump", "control"):
            if kind in entry and not any(b["case"] == case and b["mesh"] == mesh for b in brackets):
                brackets.append({"case": case, "mesh": mesh, "single": kind, "value": entry[kind][0], "run": entry[kind][3]})
    changes = []
    for row in rows:
        old = row.get("old_certificate")
        if old is None:
            continue
        before, after = old.get("classification"), row.get("certificate", {}).get("classification")
        if before != after or (before == "certified_bound") != (row["gate_value"] is not None):
            changes.append({"row": stem_of(row["case"], row["mesh"], row["formulation"], row["solver"], row.get("tag", "")),
                            "old": before, "new": after, "gate_admissible": row["gate_value"] is not None,
                            "old_value": old.get("value_certified"), "new_value": row["gate_value"],
                            "reasons": row.get("certificate", {}).get("reasons"), "refusal": row.get("gate_refusal"),
                            "note": row.get("certificate", {}).get("note")})
    failures = [stem_of(r["case"], r["mesh"], r["formulation"], r["solver"], r.get("tag", "")) + f": {r['outcome']}"
                for r in rows if r["outcome"] in FAILED_OUTCOMES]
    recheck_failures = [stem_of(r["case"], r["mesh"], r["formulation"], r["solver"], r.get("tag", ""))
                        + f": recheck {r['recheck'].get('outcome')}" for r in rows
                        if r.get("recheck") and r["recheck"].get("outcome") not in (None, "completed")]
    old_mesh = [stem_of(r["case"], r["mesh"], r["formulation"], r["solver"], r.get("tag", "")) for r in rows if r.get("superseded")]
    verdicts = gate_verdicts(data, rows)
    gates, gates_3d = [g for g in verdicts if "gap_limit" in g], [g for g in verdicts if "p4_target" in g]
    summary = {"format": "ladruno-limit-solver-study-summary", "format_version": 1,
               "date": datetime.date.today().isoformat(), "reference_checker_base": base, "data": Path(data).name,
               "driver": "Ladruno_files/testbed/limit_analysis/solver_study.py",
               "counts": {"rows": len(rows), "failed_jobs": len(failures), "failed_rechecks": len(recheck_failures),
                          "certified_gate_admissible": sum(r["gate_value"] is not None for r in rows),
                          "classification_changes": len(changes), "superseded_rows": len(old_mesh)},
               "failed_jobs": failures, "failed_rechecks": recheck_failures, "classification_changes": changes,
               "superseded_rows": old_mesh, "file_notes": [line for row in rows for line in row.get("file_notes", [])],
               "gates": gates, "gates_3d": gates_3d, "rows": rows, "brackets": brackets}
    Path(out).write_text(json.dumps(summary, indent=1, sort_keys=True) + chr(10), encoding="utf-8")
    if md:
        def fmt(value):
            return "-" if value is None else f"{value:.6g}"
        lines = ["# WP-237d solver study, rechecked under the amended checker", "",
                 f"Base: {base}. Driver: `Ladruno_files/testbed/limit_analysis/solver_study.py` (`table`). "
                 f"Data: `{data}`. Date: {summary['date']}. Rows {len(rows)}; failed jobs {len(failures)}; failed "
                 f"rechecks {len(recheck_failures)}; gate-admissible certificates "
                 f"{summary['counts']['certified_gate_admissible']}; classification changes {len(changes)}.", "",
                 "Every value below is a certified bound read through `read_gate_certificate`, unless it is in the "
                 "estimates column. Gap = (U - L) / ((U + L) / 2), computed only for a certified pair on one mesh.", "",
                 "## Frozen gap gates (contract `evaluate_case`)", "",
                 "| case | gate | limit | gate mesh run | meshes run | gap gate | case passed | withheld | P0 blocking |",
                 "|---|---|---|---|---|---|---|---|---|"]
        for g in gates:
            causes = sorted({item["cause"] for item in g["gap_gate_items"] if item["status"] == "fail"})
            lines.append(f"| {g['case']} | {g['gap_limit']} m{g['gate_mesh']} | {g['gap_limit_value']} | "
                         f"{g['gate_mesh_run']} | {g['meshes_run']} | "
                         f"{'pass' if g['gap_gate_passed'] else 'fail: ' + ', '.join(causes)} | {g['case_passed']} | "
                         f"{g['claim_withheld']} | {g['p0_blocking']} |")
        kinds = list(dict.fromkeys(item["kind"] for g in gates_3d for item in g["gate_items"]))
        lines += ["", "## P0 gate of the true-3D cases (contract `evaluate_case`, amendment 3)", "",
                  "Every gate line of the contract: meshes 0 to 4 and the nested pair (0, 4). Mesh 5 gates nothing. A cell is "
                  "`pass` or the evaluator's cause with its meshes; `missing` means that no record was offered, `unchecked` that a "
                  "stored result has neither a certificate nor a refusal. For kinematic_status the evaluator says `missing` "
                  "also of a record that is no pass; those are listed below the table.", "",
                  "| case | meshes run | " + " | ".join(kinds) + " | invalid records | case passed | withheld | P0 blocking | stop |",
                  "|---" * (len(kinds) + 7) + "|"]
        for g in gates_3d:
            invalid = ", ".join(sorted({f"{r['kind']} {r['code']}" for r in g["invalid_records"]})) or "-"
            lines.append(f"| {g['case']} | {g['meshes_run']} | " + " | ".join(gate_cell(g["gate_items"], k) for k in kinds)
                         + f" | {invalid} | {g['case_passed']} | {g['claim_withheld']} | {g['p0_blocking']} | {g['stop_program']} |")
        lines += ["", "Kinematic records that are no pass:", ""]
        lines += [f"- `{note}`" for g in gates_3d for note in g["kinematic_notes"]] or ["- none"]
        lines += ["", "## Lost and unreadable files", "",
                  "Left by a job killed while it wrote, or by a recheck directory whose results were moved. None of them is a "
                  "pass in the gates above. A certificate or refusal without its result is the invalid record "
                  "`certificate_without_candidate`. An unreadable result, the result of an unreadable certificate or row, and a "
                  "result that a recheck no longer found are `unchecked`. A result that is gone and never had a certificate or "
                  "refusal leaves nothing to offer: `missing`.", ""]
        lines += [f"- `{line}`" for line in summary["file_notes"]] or ["- none"]
        lines += ["", "## P4 targets of the true-3D cases (targets, not gates)", "",
                  "The certified gap that adaptive meshing must reach at P4 at a fixed budget. The gaps are the contract's "
                  "`record gap` lines on the uniform meshes, mesh 5 included: evidence, judged by nothing here.", "",
                  "| case | P4 target | value | " + " | ".join(f"gap m{m}" for m in range(6)) + " |", "|---" * 9 + "|"]
        for g in gates_3d:
            gaps = {r["mesh"]: r for r in g["gap_records"]}
            lines.append(f"| {g['case']} | {g['p4_target']['name']} | {g['p4_target']['value']} | " + " | ".join(
                fmt(gaps[m]["gap"]) if gaps[m]["gap"] is not None else gaps[m]["detail"] for m in sorted(gaps)) + " |")
        lines += ["", "## Best certified bounds per mesh", "",
                  "| case | m | Lower | Upper jump | gap jump | Upper P2c | gap P2c | estimates (no certificate) |",
                  "|---|---|---|---|---|---|---|---|"]
        for g in gates + gates_3d:
            for e in g["per_mesh"]:
                if not e["run"]:
                    continue
                est = [f"{key.replace('_estimate', '')}={e[key]:.6g}" for key in
                       ("lower_estimate", "upper_jump_estimate", "upper_control_estimate") if key in e]
                lines.append(f"| {g['case']} | {e['mesh']} | {fmt((e['lower'] or {}).get('value'))} | "
                             f"{fmt((e.get('upper_jump') or {}).get('value'))} | {fmt(e.get('gap_jump'))} | "
                             f"{fmt((e.get('upper_control') or {}).get('value'))} | {fmt(e.get('gap_control'))} | "
                             f"{'; '.join(est)} |")
        lines += ["", "## Classification changes under the amended checker", ""]
        lines += [f"- `{c['row']}`: {c['old']} -> {c['new']}, gate admissible {c['gate_admissible']}, reasons "
                  f"{c['reasons']} {c['refusal'] or ''} {c['note'] or ''}".rstrip() for c in changes] or ["- none"]
        lines += ["", "## Failed jobs (error, crash, incomplete, memory guard, timeout)", ""]
        lines += [f"- `{f}`" for f in failures + recheck_failures] or ["- none"]
        lines += ["", "## Rows on a superseded mesh (true of the old problem, counted nowhere above)", ""]
        lines += [f"- `{name}`" for name in old_mesh] or ["- none"]
        lines += ["", "## Rows", "",
                  "| case | m | formulation | solver | outcome | status | it | solve s | peak GB | old cert | cert | value | kappa_eq |",
                  "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
        for r in rows:
            info = r.get("solver_info", {})
            lines.append("| {case} | {mesh} | {f} | {solver} | {o} | {s} | {it} | {w} | {pk} | {oc} | {c} | {v} | {k} |".format(
                case=r["case"], mesh=r["mesh"], f=r["formulation"].split(".")[1], solver=r["label"],
                o=r.get("outcome"), s=r.get("solver_status"), it=info.get("iterations"),
                w=r.get("solver_wall_s"), pk=r.get("supervisor_peak_rss_gb"),
                oc=(r.get("old_certificate") or {}).get("classification"),
                c=r.get("certificate", {}).get("classification"),
                v=None if r.get("gate_value") is None else f"{r['gate_value']:.6g}", k=r.get("kappa_eq")))
        Path(md).write_text(chr(10).join(lines) + chr(10), encoding="utf-8")
    return summary


def diagnostics(data, out, base=""):
    """The solve-only diagnostic rows (no certificate is attempted), with job outcomes normalised."""
    import datetime
    rows = [normalise_outcome(read_row(p)) for p in sorted(Path(data).glob("*.row.json"))]
    failures = [stem_of(r["case"], r["mesh"], r["formulation"], r["solver"], r.get("tag", "")) + f": {r['outcome']}"
                for r in rows if r["outcome"] in FAILED_OUTCOMES]
    doc = {"format": "ladruno-limit-solver-study-diagnostics", "date": datetime.date.today().isoformat(),
           "reference_checker_base": base, "data": Path(data).name, "failed_jobs": failures, "rows": rows}
    Path(out).write_text(json.dumps(doc, indent=1, sort_keys=True) + chr(10), encoding="utf-8")


def sizes(out, cases=None, meshes=None):
    import limit_reference as ref
    import test_limit_contract as contract
    names = cases or [n for n, c in contract.parse_cases().items() if c.get("class") in ("one_sided_reference", "upper_gate_3d")]
    rows = []
    for name in names:
        case = contract.parse_cases()[name]
        for mesh in (meshes or range(len(case["meshes"]))):
            problem, arrays = ref.case_problem(name, mesh)
            rows.append({"case": name, "mesh": mesh, "n_tets": int(len(arrays["tets"]))})
    Path(out).write_text(json.dumps(rows, indent=1) + "\n", encoding="utf-8")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = parser.add_subparsers(dest="command", required=True)

    def add_wall_limit(p):
        p.add_argument("--wall-limit", type=float, help="seconds for one whole job: solves, apex face, interior field and "
                       f"checker (default {WALL_LIMIT_FACTOR:g} x --time-limit + {SUPERVISOR_SLACK_S:g})")

    for name in ("job", "worker"):
        p = sub.add_parser(name)
        p.add_argument("--case", required=True)
        p.add_argument("--mesh", type=int, required=True)
        p.add_argument("--formulation", required=True)
        p.add_argument("--solver", required=True, choices=SOLVERS)
        p.add_argument("--data", required=True)
        p.add_argument("--time-limit", type=float, default=TIME_LIMIT_S)
        p.add_argument("--mem-gb", type=float, default=MEMORY_GUARD_GB)
        p.add_argument("--overrides", default="{}")
        p.add_argument("--tag", default="")
        p.add_argument("--solve-only", action="store_true")
        p.add_argument("--no-apex-zero", action="store_true",
                       help="Upper without the declared apex face of interface 19.2.1 (behaviour before amendment 2)")
        if name == "job":
            add_wall_limit(p)
    p = sub.add_parser("ladder")
    p.add_argument("--case", required=True)
    p.add_argument("--mesh", type=int, required=True)
    p.add_argument("--formulation", required=True, choices=LADDER)
    p.add_argument("--data", required=True)
    add_wall_limit(p)
    p.add_argument("--time-limit", type=float, default=TIME_LIMIT_S)
    p.add_argument("--mem-gb", type=float, default=MEMORY_GUARD_GB)
    p = sub.add_parser("queue")
    p.add_argument("--file", required=True)
    p.add_argument("--data", required=True)
    add_wall_limit(p)
    p.add_argument("--time-limit", type=float, default=TIME_LIMIT_S)
    p.add_argument("--mem-gb", type=float, default=MEMORY_GUARD_GB)
    p = sub.add_parser("table")
    p.add_argument("--data", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--md")
    p.add_argument("--base", default="", help="reference and checker commits the certificates were made under")
    p.add_argument("--diag", help="directory of solve-only diagnostic rows")
    p.add_argument("--diag-out")
    p = sub.add_parser("recheck")
    p.add_argument("--old", required=True, help="data directory holding the stored rows and results (read only)")
    p.add_argument("--new", required=True, help="new data directory for rows, certificates and method reports")
    p.add_argument("--mem-gb", type=float, default=MEMORY_GUARD_GB)
    p.add_argument("--only", help="substring of the row names to recheck")
    p = sub.add_parser("feasibility")
    p.add_argument("--data", required=True, help="data directory of job, ladder, queue or recheck")
    p.add_argument("--mem-gb", type=float, default=MEMORY_GUARD_GB)
    p.add_argument("--wall-limit", type=float, default=RECHECK_TIME_LIMIT_S, help="seconds for one record")
    p.add_argument("--only", help="substring of the row names")
    p = sub.add_parser("feasibility-one")
    p.add_argument("--data", required=True)
    p.add_argument("--row", required=True)
    p = sub.add_parser("rankstudy")
    p.add_argument("--cases", nargs="+", required=True, help="case:mesh items")
    p.add_argument("--out", required=True)
    p = sub.add_parser("recheck-one")
    p.add_argument("--old", required=True)
    p.add_argument("--new", required=True)
    p.add_argument("--row", required=True)
    args = parser.parse_args(argv)
    if args.command in ("job", "worker") and args.no_apex_zero:
        overrides = dict(json.loads(args.overrides), driver_apex_zero=False)
        args.overrides = json.dumps(overrides)
        args.tag = args.tag or "noz"
    if args.command == "worker":
        worker(args.case, args.mesh, args.formulation, args.solver, args.data, args.time_limit, json.loads(args.overrides), args.tag, args.solve_only)
    elif args.command == "job":
        supervise(args.case, args.mesh, args.formulation, args.solver, args.data, args.time_limit, args.mem_gb, json.loads(args.overrides), args.tag, args.solve_only,
                  args.wall_limit)
    elif args.command == "ladder":
        ladder(args.case, args.mesh, args.formulation, args.data, args.time_limit, args.mem_gb, args.wall_limit)
    elif args.command == "queue":
        queue(args.file, args.data, args.time_limit, args.mem_gb, args.wall_limit)
    elif args.command == "table":
        table(args.data, args.out, args.md, args.base)
        if args.diag:
            diagnostics(args.diag, args.diag_out, args.base)
    elif args.command == "recheck":
        recheck(args.old, args.new, args.mem_gb, args.only)
    elif args.command == "feasibility":
        feasibility(args.data, args.mem_gb, args.only, args.wall_limit)
    elif args.command == "feasibility-one":
        feasibility_one(args.data, args.row)
    elif args.command == "rankstudy":
        rank_study(args.cases, args.out)
    elif args.command == "recheck-one":
        recheck_one(args.old, args.new, args.row)


if __name__ == "__main__":
    main()
