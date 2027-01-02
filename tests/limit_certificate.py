"""WP-237c: the independent certificate checker for limit-analysis bounds.

Written from the frozen contract alone: ``tests/limit_interface.md`` (sections 2 to 6, 11, 12, 14, 15, 17 and 19),
``tests/limit_cases.txt`` and the documents under ``tests/data/limit/``. It reads a problem document and a
result document, rebuilds every operator from the mesh, and runs, in this order: affine projection, inequality
repair, a recheck of the final field from scratch (interface 17.3 and 17.4). It never reads solver cones,
solver tolerances, stored strain rates, stored dissipation or any claim made by the producer.

Routes chosen to differ from a conic solver's:

* gradients from the facet route ``grad L_i = -(A_i / (3 V)) n_i`` (interface 3.3);
* yield from principal stresses, and the flow cone from principal strain rates;
* the jump cone from opening and slip taken directly, with no tangent basis and no second-order cone;
* quadrature weights from the factorial formula for barycentric monomials.

Entry points: ``check`` (a certificate with its method report, or a refusal), ``final_check`` (the recheck alone:
a verdict, never a certificate), ``bracket``, ``feasibility`` (the record of interface 15.5), ``conditioning_report``
and the ``conditioning`` command (kappa_eq, or the refusal, before any result exists), ``write_outcome`` and the
``read_*`` helpers.

Under contract amendment 1 (interface 19.1): ``kappa_eq`` is a proved upper bound, and every skipped row has a proof
(17.1); each certificate comes with the method report of 15.9, without which ``gate_admissible`` and ``bracket`` take
none; when no bound is proved, or the system exceeds the checker's capacity, ``check`` returns the refusal record of
15.8 instead of a certificate; symmetry rows use the set normal in both bounds; flow and jump conditions have their
own scales; and the feasibility witness is the projected field.

Under contract amendment 2 (interface 19.2): an Upper result may declare an apex face Z (``apex_zero``), validated by
``apex_zero_entries``; its exact rows join the step-2 system, kappa_eq is proved on that augmented system or the
checker refuses, Z leaves the repair set, the interior clearance test and the inequality recheck, its dissipation is
charged as max(0, pi), and ``rho_apex`` reports the size of its arguments. An attached ``apex_zero_dual`` is verified
as the diagnostic ``z_forced`` and never gates. Symmetry rows use the exact n_S formula of m6; refusals carry the
declared ``budget`` (m4); feasibility records carry the witness's projection move and reference work (m2); and the
gate path hash-checks the result's arrays when a method report names them (m1).

Under contract amendment 6 (interface 19.6): documents are held to every format rule before anything is computed, and
reference magnitudes, lengths, element shapes and facet owners to 19.6.1 and 19.6.4. A certificate states what its final
field leaves open, not how small its residuals are: ``UpperState.defect`` for an Upper (19.6.2), ``LowerMeasure`` for a
Lower (19.6.3), whose yield margin covers the distance to an exact field. The Lower residuals have two evaluations, in
doubles and, where rounding decides, in double-double arithmetic. ``SkippedRows`` admits a combination of Lower rows that
a numerical proof skips only when it looks like the identity 0 = 0. A breakdown after the documents are read is a refusal
record, and ``gate_failures`` applies every form rule to a record, its checker's version included (19.6.5).

Version 0.3.2 changes the cost of a check and no rule, so the gate takes the records of 0.3.1 as well. A sparse factorisation
takes the better of two elimination orders (``elimination_order``). kappa_eq is proved for the scales of the candidate, which
a Lower keeps to the end, and for an Upper also for those of the final field. It is no longer proved for those of the interior
field of a repair, which ``InteriorSolver`` projects and the residuals judge. A singular value decomposition that breaks down
is tried once more, with another routine (``_svd``). The proved smallest singular value of a sparse route leaves room for the
rounding of its reader.

Version 0.3.3 takes no problem that ``validate_problem`` refuses, and follows contract amendment 7 (interface 19.7). A row of
``facets`` is compared as a pair: as the number 4 e + f, the row (e + 1, f - 4) passed for (e, f), another facet was read, and
a false bound could be certified. A node is a vertex or the mid-edge node of one edge, and ``b1`` counts as a reference load
only in a region that has elements. Every limit on the geometry of a problem is decided in single operations, whose rounding is the same on every
processor, and with room for the rounding of any other way to compute the same numbers (``ROUNDING_ROOM``): numpy's norms, powers and
determinants round differently from one processor to another, and so can the contract's answer within a few roundings of a limit.
There this version refuses. Only the test that a unit normal has length one has no room: no element that passes the others comes near
its limit. For a problem that it takes, it computes what 0.3.2 computed; 0.3.1 has the same rules and acceptance tests, but another elimination order, so its
numbers can differ by rounding and a proof can end differently. So a record of 0.3.1 or 0.3.2 still counts, but only together with
its problem, which ``gate_failures`` and ``bracket`` then hold to the rules of this version: the record itself does not show
whether its problem has such a fault.

Uses the standard library, numpy and scipy. ``tests/test_limit_certificate.py`` cross-checks every table held
here against the contract test.
"""
import hashlib
import json
import math
import struct
from pathlib import Path

import numpy as np
import scipy.linalg
import scipy.sparse as sp
import scipy.sparse.linalg as spla

CHECKER_NAME = "ladruno-limit-checker"
CHECKER_VERSION = "0.3.3"
# The versions of this checker with the rules, tolerances and acceptance tests of this file, for every problem that this file takes:
# their records can count for a gate, and in a bracket beside one another.
VERSIONS_WITH_THESE_RULES = ("0.3.1", "0.3.2", CHECKER_VERSION)
# Those of them that took problems which this file refuses (#1719): their records count only together with their problem.
VERSIONS_THAT_NEED_THE_PROBLEM = ("0.3.1", "0.3.2")
# Interface 15.6, amendment 6 item K: every record that names one of these is invalid.
WITHDRAWN_CHECKERS = (("ladruno-limit-checker", "0.1.0"), ("ladruno-limit-checker", "0.2.0"), ("ladruno-limit-checker", "0.3.0"))
SCHEMA_FIXTURE_CHECKER = "schema-fixture"
PROCEDURE_DEMO_CHECKER = "procedure-demo"

FORMAT_VERSION = 0
FORMAT_PROBLEM = "ladruno-limit-problem"
FORMAT_RESULT = "ladruno-limit-result"
FORMAT_FEASIBILITY = "ladruno-limit-feasibility"
FORMAT_CERTIFICATE = "ladruno-limit-certificate"
FORMAT_BRACKET = "ladruno-limit-bracket"
FORMAT_METHOD = "ladruno-limit-certificate-method"      # amendment 1, interface 15.9
FORMAT_REFUSAL = "ladruno-limit-refusal"                # amendment 1, interface 15.8
FORMAT_CONDITIONING = "ladruno-limit-conditioning-report"
KAPPA_SVD_METHODS = ("dense_svd", "dense_svd_blocks")
KAPPA_EIGEN_METHODS = ("eigen_normal_rows", "eigen_normal_columns")
DEPENDENT_ROUTES = ("shape_forced_zeros", "dense_svd_blocks", "null_space_basis")
INTERIOR_SOURCES = ("none", "zero", "result")
REFUSAL_KINDS = ("capacity", "conditioning")
REFUSAL_STAGES = ("projection", "dependent_rows", "kappa_bound", "procedure")      # the last by amendment 6, item J
Z_FORCED = ("proved", "unproved", "absent")              # amendment 2, interface 19.2.1 item 11: diagnostic only
BUDGET_EXCEEDED = ("memory", "time")                     # amendment 2, m4
ETA_ROUTES = ("double", "double_double")                 # amendment 6, interface 15.9 and 19.6.3
DOMAIN_CLAIMS = ("box_stated", "halfspace_by_zero_extension", "unverified", "halfspace_by_extension_elements")     # interface 14
FEASIBILITY_STATUS = ("formulation_feasible", "formulation_infeasible", "inconclusive")
SOLVER_STATUS_WITH_VALUE = ("solved", "almost_solved")                            # interface 17.9
SOLVER_STATUS_NO_VALUE = ("primal_infeasible", "dual_infeasible", "time_limit", "iteration_limit", "numerical_error", "not_run")

LOWER_ID = "lower.p1d-vertex.v0"
CONTROL_ID = "upper.p2c-vertex.v0"
JUMP_ID = "upper.p2d-jump-bernstein.v0"
ADMITTED = {"lower": (LOWER_ID,), "upper": (CONTROL_ID, JUMP_ID)}

# Interface 17.8, transcribed. The test file pins this table to the interface text and to the contract test.
TOLERANCES = {
    "TOL_GEOM_STRAIGHT": 1e-9,
    "TOL_GEOM_VOLUME": 1e-10,
    "TOL_GEOM_PLANE": 1e-9,
    "TOL_GEOM_NORMAL": 1e-12,
    "TOL_RANGE_MIN": 1e-30,
    "TOL_RANGE_MAX": 1e30,
    "TOL_LENGTH_RATIO": 1e3,
    "TOL_RANK": 1e-10,
    "TOL_LOAD_BALANCE": 1e-12,
    "TOL_EQ_ROUNDING_FACTOR": 64.0,
    "TOL_DD_ROUNDING_FACTOR": 256.0,
    "TOL_COEFF_ROUNDING": 64.0,
    "TOL_STRESS_CAP": 1e3,
    "TOL_SPEED_CAP": 1e3,
    "TOL_FLOOR_MAX": 1e-6,
    "TOL_KAPPA_CAP": 1e8,
    "TOL_PROJECTION_MOVE": 1e-6,
    "TOL_VALUE_MATCH": 1e-6,
    "TOL_CONE_ACCEPT": 1e-6,
    "TOL_CONE_MARGIN": 1e-12,
    "TOL_INTERIOR_MIN": 1e-6,
    "TOL_REPAIR_MAX": 1e-3,
    "TOL_FLOW_ACCEPT": 1e-6,
    "TOL_WORK_MIN": 1e-12,
    "TOL_FEAS_OK": 1e-9,
    "TOL_FEAS_LOCKED": 1e-6,
    "TOL_MONOTONE": 1e-6,
    "FLOOR_MIN_REL": 1e-12,
    "TOL_CASE_ONE_SIDED": 1e-6,
    "TOL_CASE_EXACT_GAP": 1e-6,
    "MAX_GAP_STRIP": 0.05,
    "MAX_GAP_PRANDTL": 0.10,
    "MAX_GAP_3D_VM": 0.30,
    "MAX_GAP_3D_DP": 0.50,
}
VALUE_CHANGE_FACTOR = 100.0    # change of value explained by one unit of projection_move + repair_mu (interface 17.7)
UNIT_ROUNDOFF = 2.0 ** -53
TAU_EQ = TOLERANCES["TOL_EQ_ROUNDING_FACTOR"] * UNIT_ROUNDOFF

CONVENTIONS = {
    "sign": "tension_positive", "voigt": ["xx", "yy", "zz", "xy", "yz", "zx"], "stress_shear": "tensor",
    "strain_rate_shear": "engineering", "tet10": "vtk", "facets": "opposite_vertex_outward",
    "footing_resultant": "footing_on_soil",
}
CHECK_KEYS = (
    "rho_div", "rho_jump", "rho_bc", "rho_resultant", "projection_move", "omega_eq", "kappa_eq", "tau_eq",
    "rho_cone", "repair_mu", "straightness_max", "rho_flow", "rho_jump_cone", "work_reference",
    "rho_apex",                                          # amendment 2, interface 17.7 and 19.2.1 items 6 and 9
    "move_bound", "rho_defect", "reference_stress", "load_defect", "speed_ratio",       # amendment 6, interface 17.7
)
REASON_CODES = (
    "no_candidate", "hash_mismatch", "query_mismatch", "formulation_not_admitted", "formulation_not_applicable",
    "curved_element", "degenerate_element", "boundary_violation", "projection_move_too_large",
    "equality_residual_above_floor", "equality_ill_conditioned", "cone_violation_too_large", "no_interior_field",
    "interior_field_invalid", "repair_too_large", "flow_violation_too_large", "no_admissible_correction",
    "work_nonpositive", "value_mismatch", "unsupported_domain_claim", "literal_zero_violated",
)

# Interface 3.1 and 3.2.
EDGES = ((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3))
FACET_VERTICES = ((1, 2, 3), (0, 3, 2), (0, 1, 3), (0, 2, 1))
FACET_EDGES = ((0, 1), (1, 2), (2, 0))   # facet edge q joins facet vertices (a, b)
AXES = {"x": 0, "y": 1, "z": 2}
# Traction component c reads stress component v times normal component j (interface 2.1).
TRACTION_MAP = (((0, 0), (3, 1), (5, 2)), ((1, 1), (3, 0), (4, 2)), ((2, 2), (4, 1), (5, 0)))

# Capacity limits of this implementation. They bound cost; none is an acceptance threshold.
DENSE_ENTRIES_MAX = 3.6e7      # a dense singular value decomposition is used up to this many matrix entries
SPARSE_ROWS_MAX = 2_000_000    # largest normal matrix handed to the sparse direct factorisation
FACTOR_BYTES_MAX = 2.4e10      # most memory one sparse factorisation may hold, from its symbolic pass (A2: 32 GB a bound)
SHIFT_REL = 1e-12              # positive shift of the shift-invert step, relative to sigma_max^2 (interface 17.1)
PROBE_REL = 1e-6               # rows above this share of a null-space probe are examined for dependence
PROBES = 2                     # random probes of the null space of the normal matrix
NULL_STEPS_MAX = 40            # steps allowed to the subspace iteration of the null space: its share of the time budget
NULL_STEP_GAIN = 0.5           # ... stopped once the residual bound is met and a step no longer halves it
NULL_RITZ_REL = 1e-3           # ... or once a singular value above the rank threshold is located to this share of its square
LONG_ROW = 32                  # a row or sum of more terms is accumulated exactly (interface 19.6, common rounding facts)
NULL_CHUNK = 256               # null vectors multiplied at a time by the consistency screen
CORRECTIONS_MAX = 3            # corrections by the double-double residual (interface 19.6.3)
ESTIMATE_ITERATIONS = 300      # Lanczos restarts allowed to the report's sigma_r estimate (no proof rests on it)
SVD_PERTURBATION = 16.0        # stated bound on a dense singular value: this times max(m, n) u sigma_1
# What is left free inside every limit of the geometry, as a share of the natural size of the tested number (``plain_norm``). Another
# evaluation in doubles of a norm, of a unit normal or of a distance along one differs from the plain one by less than 16 u of that
# size, and one of a volume, by elimination with row exchanges or by a triple product, by less than 16 u h^3: twice that is left.
# For a normal this needs the same cross product, which cancels in a sliver: both programs take ``np.cross``, whose products and
# differences are single operations.
ROUNDING_ROOM = 32.0 * UNIT_ROUNDOFF
RESIDUAL_SAFETY = 2.0          # factor on every computed residual bound, for the rounding of its own evaluation
NULL_BASIS_ENTRIES_MAX = 1.0e8 # largest explicit null-space basis, with its image, held in memory
ND_LEAF = 128                  # pieces up to this many vertices are not dissected further
LDL_BLOCK = 128                # block size of the dense unpivoted L D L^T inside each front
SOLVE_BATCH_PIVOTS = 512      # fronts of at most this many pivots are solved together, one call per tree height
RESIDUAL_STEPS = 30            # power steps that tighten the Collatz-Wielandt bound on the factorisation residual
RESIDUAL_GAIN = 0.01           # ... stopped once a step gains less than this share
RESIDUAL_FLOOR = 1e-30         # smallest weight of a Collatz-Wielandt vector (it must stay positive)
RESIDUAL_TARGET = 0.01         # ... and once the bound is this share of the shift, where it moves sigma_min by < 0.5%
FEAS_DENSE_UNKNOWNS = 4000     # rank, nullity and footing modes are reported up to this many unknowns
LSMR_COMPATIBLE = 1e-9         # relative residual below which a least-squares system counts as solved exactly
# The budget this checker declares before every run (interface 15.8, amendment 2 m4): one workstation's memory and one
# hour, the scale of ADR kill criterion K1. The capacity limits above are how the checker keeps within it: a size
# limit protects the memory budget, an iteration limit the time budget.
BUDGET = {"memory_bytes": 6.4e10, "wall_s": 3600.0}


# What reading a document that is no such document can raise: a lone surrogate and ragged arrays are a ValueError, and lists nested
# some thousand deep a RecursionError.
MALFORMED = (KeyError, IndexError, TypeError, AttributeError, ValueError, OverflowError, RecursionError)


class Refusal(ValueError):
    """The documents are malformed, or a record is not fit for the use asked of it: nothing is written."""

    def __init__(self, code, detail=""):
        super().__init__(f"{code}: {detail}" if detail else code)
        self.code = code


class CapacityRefusal(Refusal):
    """The checker cannot finish: the system does not fit its capacity, or no conditioning bound is proved.

    ``check`` turns it into the refusal record of interface 15.8, written instead of a certificate. It is never an
    estimate and never a missing certificate, and it says nothing about the result.
    """

    def __init__(self, refusal, resources=None, exceeded=None):
        if not isinstance(refusal, dict):
            refusal = {"kind": "capacity", "stage": "kappa_bound", "detail": str(refusal)}
        super().__init__("checker_capacity", f"{refusal['kind']} at {refusal['stage']}: {refusal['detail']}")
        self.kind, self.stage, self.detail_text = refusal["kind"], refusal["stage"], refusal["detail"]
        self.resources = resources or {"n_rows": 0, "n_unknowns": 0, "nnz": 0}
        # Which declared budget a capacity refusal did not fit (15.8, m4); a conditioning refusal ran within both.
        if refusal["kind"] == "capacity":
            self.exceeded = exceeded or refusal.get("exceeded") or "memory"
        else:
            self.exceeded = None


def _require(condition, code, detail=""):
    if not condition:
        raise Refusal(code, detail)


def _facet_nodes():
    """All six P2 nodes of each local facet: three vertices, then edges (a, b), (b, c), (c, a)."""
    edge_node = {frozenset(edge): 4 + q for q, edge in enumerate(EDGES)}
    return tuple(tuple(v) + tuple(edge_node[frozenset((v[a], v[b]))] for a, b in FACET_EDGES)
                 for v in FACET_VERTICES)


FACET_NODES = _facet_nodes()


# ---------------------------------------------------------------------------------------------
# Documents: canonical hash (interface 15.1) and files
# ---------------------------------------------------------------------------------------------

def _encode(obj):
    if obj is None:
        return b"n"
    if obj is True:
        return b"t"
    if obj is False:
        return b"f"
    if isinstance(obj, (int, float)):
        return b"d" + struct.pack("<d", float(obj) + 0.0)
    if isinstance(obj, str):
        raw = obj.encode("utf-8")
        return b"s" + struct.pack("<Q", len(raw)) + raw
    if isinstance(obj, (list, tuple)):
        return b"l" + struct.pack("<Q", len(obj)) + b"".join(_encode(item) for item in obj)
    if isinstance(obj, dict):
        keys = sorted(obj, key=lambda key: key.encode("utf-8"))
        return b"m" + struct.pack("<Q", len(keys)) + b"".join(_encode(key) + _encode(obj[key]) for key in keys)
    raise Refusal("json_type", repr(type(obj)))


def document_hash(doc, arrays, hash_key):
    digest = hashlib.sha256()
    digest.update(_encode({key: value for key, value in doc.items() if key != hash_key}))
    for name in sorted(arrays):
        array = np.asarray(arrays[name])
        if array.dtype.kind == "f":
            array = array + 0.0
        digest.update(b"a" + _encode(name) + _encode(array.dtype.str))
        digest.update(struct.pack("<Q", array.ndim) + b"".join(struct.pack("<Q", dim) for dim in array.shape))
        digest.update(np.ascontiguousarray(array).tobytes(order="C"))
    return digest.hexdigest()


def load_document(path):
    """A JSON document and the arrays of its NPZ. Non-finite numbers are refused (interface 15), and so are lists nested deeper than
    Python follows. Any other file that cannot be read raises Python's own error, such as ``JSONDecodeError``."""
    def refuse(token):
        raise Refusal("json_non_finite", token)

    def finite(token):
        value = float(token)
        _require(math.isfinite(value), "json_non_finite", token)
        return value

    def finite_int(token):
        _require(math.isfinite(float(token)), "json_non_finite", token)
        return int(token)

    path = Path(path)
    try:
        doc = json.loads(path.read_text(encoding="utf-8"), parse_constant=refuse, parse_float=finite, parse_int=finite_int)
    except RecursionError as error:
        raise Refusal("malformed_document", "nested too deep") from error
    arrays = {}
    if doc.get("arrays"):
        with np.load(path.parent / doc["arrays"], allow_pickle=False) as npz:
            arrays = {name: npz[name] for name in npz.files}
    return doc, arrays


def write_document(path, doc):
    Path(path).write_text(json.dumps(doc, indent=1, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")


def record_stem(result):
    """``<case>.m<m>.<query>.<formulation-id>`` from the result's array file name (interface 15)."""
    name = result["arrays"]
    _require(isinstance(name, str) and name.endswith(".result.npz"), "result_name", repr(name))
    return name[: -len(".result.npz")]


def _number(value):
    """A finite JSON number. A boolean, a string and an integer beyond double precision are none."""
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        return False
    try:
        return math.isfinite(value)
    except OverflowError:
        return False


def _integer(value, size=None, minimum=0):
    """A JSON integer in [minimum, size). A boolean is none (amendment 6, item I)."""
    return isinstance(value, int) and not isinstance(value, bool) and value >= minimum and (size is None or value < size)


def _sha(value):
    return isinstance(value, str) and len(value) == 64 and all(c in "0123456789abcdef" for c in value)


def _in_range(value):
    """Interface 19.6.1: a finite reference magnitude in [TOL_RANGE_MIN, TOL_RANGE_MAX]."""
    return _number(value) and TOLERANCES["TOL_RANGE_MIN"] <= abs(value) <= TOLERANCES["TOL_RANGE_MAX"]


def _total(values):
    """The sum of all entries, rounded once (Shewchuk): the summation rule of interface 19.6 for sums of any length.
    NaN when it is no finite number; every acceptance test is written so that NaN fails it."""
    try:
        return math.fsum(np.asarray(values, dtype=float).reshape(-1).tolist())
    except (OverflowError, ValueError):
        return math.nan


# ---------------------------------------------------------------------------------------------
# Format of the two input documents (interface 15.2 and 15.3): whatever the format refuses, this checker refuses
# ---------------------------------------------------------------------------------------------

PROBLEM_KEYS = {"format", "format_version", "arrays", "name", "units", "conventions", "domain", "length_scale", "regions",
                "boundary_sets", "footings", "queries", "problem_sha256"}
PROBLEM_ARRAYS = {"nodes", "tets", "element_region", "facets", "facet_set", "t0", "t1"}
RESULT_KEYS = {"format", "format_version", "arrays", "problem_sha256", "query_id", "bound", "formulation", "producer",
               "solver", "solver_status", "objective", "value", "wall_time_s", "result_sha256"}
QUERY_KEYS = {"ray": {"id", "form", "restrained", "F0", "F1"}, "support": {"id", "form", "restrained", "direction"},
              "fixed_components": {"id", "form", "restrained", "fixed", "direction"}}


def _exact_keys(item, required, optional=(), code="unknown_key"):
    _require(isinstance(item, dict), code, f"not an object: {item!r}"[:80])
    _require(set(required) <= set(item), "missing_key", str(sorted(set(required) - set(item))))
    _require(set(item) <= set(required) | set(optional), code, str(sorted(map(str, set(item) - set(required) - set(optional)))))


def _numbers(row, length, code):
    _require(isinstance(row, list) and len(row) == length and all(_number(v) for v in row), code, repr(row)[:80])


def _table_format(query, key, n_f):
    _require(isinstance(query[key], list) and len(query[key]) == n_f, "query_shape", key)
    for row in query[key]:
        _numbers(row, 6, "query_shape")
    return np.array(query[key], dtype=float).reshape(n_f, 6)


def problem_format(problem, arrays):
    """The rules of interface 15.2 on the document alone, before anything is computed. Raises ``Refusal``."""
    _require(problem.get("format") == FORMAT_PROBLEM, "format", repr(problem.get("format")))
    _require(_integer(problem.get("format_version")) and problem["format_version"] == FORMAT_VERSION, "format_version")
    _exact_keys(problem, PROBLEM_KEYS)
    _require(problem["conventions"] == CONVENTIONS, "conventions")
    _require(isinstance(problem["units"], dict) and set(problem["units"]) == {"length", "force"}, "units")
    _require(_number(problem["length_scale"]) and problem["length_scale"] > 0.0, "length_scale")
    _require(set(arrays) == PROBLEM_ARRAYS, "array_names", str(sorted(set(arrays) ^ PROBLEM_ARRAYS)))

    regions = problem["regions"]
    _require(isinstance(regions, list) and len(regions) > 0, "regions")
    for region in regions:
        criterion = region.get("criterion")
        _require(criterion in ("von_mises", "drucker_prager"), "criterion", repr(criterion))
        frictional = criterion == "drucker_prager"
        _exact_keys(region, {"name", "criterion", "k", "b0", "b1"} | ({"alpha"} if frictional else set()))
        for key in ("b0", "b1"):
            _numbers(region[key], 3, "body_force")
        k = region["k"]
        _require(_number(k) and (k >= 0.0 if frictional else k > 0.0), "strength", criterion)
        _require(_in_range(k) or (frictional and k == 0.0), "value_range", "k")            # amendment 6, 19.6.1 rule 1
        if frictional:
            _require(_number(region["alpha"]) and 0.0 < region["alpha"] < 1.0 / math.sqrt(3.0), "strength", "alpha")
            _require(_in_range(region["alpha"]), "value_range", "alpha")

    footings = problem["footings"]
    _require(isinstance(footings, list), "footings")
    for footing in footings:
        _exact_keys(footing, {"name", "x_ref", "interface_law"})
        _numbers(footing["x_ref"], 3, "footing_x_ref")
        _require(footing["interface_law"] == "bonded", "interface_law", repr(footing["interface_law"]))

    sets = problem["boundary_sets"]
    _require(isinstance(sets, list) and len(sets) > 0, "boundary_sets")
    owners = set()
    for item in sets:
        kind = item.get("kind")
        _require(kind in ("free", "fixed", "symmetry", "traction", "footing"), "boundary_kind", repr(kind))
        _exact_keys(item, {"name", "kind"} | ({"footing"} if kind == "footing" else set()))
        if kind == "footing":
            _require(_integer(item["footing"], len(footings)), "boundary_footing", repr(item["footing"]))
            owners.add(item["footing"])
    names = [item["name"] for item in sets]
    _require(all(isinstance(name, str) for name in names) and len(set(names)) == len(names), "boundary_set_name", "duplicate")
    _require(owners == set(range(len(footings))), "footing_without_set")

    domain = problem["domain"]
    _exact_keys(domain, {"target", "truncation_sets", "symmetry_sets", "ground", "exterior_load_free"})
    _require(domain["target"] in ("box", "halfspace"), "domain_target", repr(domain["target"]))
    _require(isinstance(domain["exterior_load_free"], bool), "domain_target", "exterior_load_free")
    kind_of = {item["name"]: item["kind"] for item in sets}
    for key, code in (("truncation_sets", "domain_truncation"), ("symmetry_sets", "domain_symmetry")):
        _require(isinstance(domain[key], list) and all(isinstance(name, str) and name in kind_of for name in domain[key]), code,
                 "unknown set")
    _require(all(kind_of[name] == "symmetry" for name in domain["symmetry_sets"]), "domain_symmetry", "not of kind symmetry")
    if domain["target"] == "box":
        _require(not domain["truncation_sets"] and not domain["symmetry_sets"] and domain["ground"] is None, "domain_truncation",
                 "a box has no truncation sets, symmetry sets or ground plane")
    else:
        _require(len(domain["truncation_sets"]) > 0, "domain_truncation", "a half-space needs truncation sets")
        _require(isinstance(domain["ground"], dict), "domain_ground")
        _exact_keys(domain["ground"], {"axis", "coordinate"})
        _require(domain["ground"]["axis"] in AXES and _number(domain["ground"]["coordinate"]), "domain_ground")

    queries = problem["queries"]
    _require(isinstance(queries, list) and len(queries) > 0, "queries")
    ids = [query.get("id") for query in queries]
    _require(all(isinstance(item, str) and item for item in ids) and len(set(ids)) == len(ids), "query_id", "missing or duplicate")
    # A region without elements carries no load (amendment 7, item F). An index out of range is refused by ``Model``.
    used = set(np.asarray(arrays["element_region"]).reshape(-1).tolist())
    referenced = bool(np.any(np.asarray(arrays["t1"]) != 0.0)) or any(any(v != 0.0 for v in region["b1"])
                                                                      for index, region in enumerate(regions) if index in used)
    for query in queries:
        _query_format(query, len(footings), referenced)


def _query_format(query, n_f, referenced):
    """One query. ``referenced`` says whether a traction or a body force carries the reference load."""
    form = query.get("form")
    _require(form in QUERY_KEYS, "query_form", repr(form))
    _exact_keys(query, QUERY_KEYS[form])
    _require(isinstance(query["restrained"], list), "query_restrained")
    held = np.zeros((n_f, 6), dtype=bool)
    for item in query["restrained"]:
        _require(isinstance(item, list) and len(item) == 2 and _integer(item[0], n_f) and _integer(item[1], 6)
                 and not held[item[0], item[1]], "query_restrained", repr(item))
        held[item[0], item[1]] = True
    if form == "ray":
        f0, f1 = _table_format(query, "F0", n_f), _table_format(query, "F1", n_f)
        _require(not np.any(f0[held]) and not np.any(f1[held]), "query_restrained_load")
        _require(np.any(f1) or referenced, "query_no_reference_load")
        return
    direction = _table_format(query, "direction", n_f)
    _require(not np.any(direction[held]), "query_restrained_load")
    if form == "support":
        _require(n_f >= 1, "query_support_needs_footing")
        _require(np.any(direction), "query_zero_direction")
        _require(not referenced, "query_support_reference_load")
        return
    _require(isinstance(query["fixed"], list), "query_fixed")
    given = set()
    for item in query["fixed"]:
        _require(isinstance(item, list) and len(item) == 3 and _integer(item[0], n_f) and _integer(item[1], 6)
                 and _number(item[2]) and (item[0], item[1]) not in given, "query_fixed", repr(item))
        given.add((item[0], item[1]))
        _require(direction[item[0], item[1]] == 0.0, "query_fixed_direction")
        _require(not held[item[0], item[1]] or item[2] == 0.0, "query_restrained_load")
    _require(np.any(direction) or referenced, "query_no_reference_load")


def result_format(result, arrays):
    """The rules of interface 15.3 on the document alone; the arrays are held against the mesh later. Raises ``Refusal``."""
    _require(result.get("format") == FORMAT_RESULT, "format", repr(result.get("format")))
    _require(_integer(result.get("format_version")) and result["format_version"] == FORMAT_VERSION, "format_version")
    _exact_keys(result, RESULT_KEYS, {"interior_value"})
    _require(result["bound"] in ("lower", "upper"), "bound", repr(result["bound"]))
    _exact_keys(result["producer"], {"name", "version"})
    _exact_keys(result["solver"], {"name", "version", "settings"})
    status = result["solver_status"]
    _require(status in SOLVER_STATUS_WITH_VALUE + SOLVER_STATUS_NO_VALUE, "solver_status", repr(status))
    if status in SOLVER_STATUS_WITH_VALUE:
        _require(_number(result["value"]) and _number(result["objective"]), "result_value")
        if result["bound"] == "lower":
            _require(result["value"] == -result["objective"], "result_objective", "Lower value = objective_sign * objective")
    else:
        _require(result["value"] is None and result["objective"] is None, "result_value_without_solution")
        _require(not arrays, "result_arrays_without_solution")


# ---------------------------------------------------------------------------------------------
# Mesh, regions and boundary, rebuilt from the problem arrays
# ---------------------------------------------------------------------------------------------

def monomial_integral(powers, measure):
    """Integral of a barycentric monomial over a simplex of the given measure (length, area or volume)."""
    dimension = len(powers) - 1
    top = math.factorial(dimension)
    for power in powers:
        top *= math.factorial(power)
    return measure * top / math.factorial(sum(powers) + dimension)


def volume_weights():
    """int N_a dV / V for the ten P2 shape functions, N_i = 2 L_i^2 - L_i and N_ab = 4 L_a L_b."""
    vertex = 2.0 * monomial_integral((2, 0, 0, 0), 1.0) - monomial_integral((1, 0, 0, 0), 1.0)
    edge = 4.0 * monomial_integral((1, 1, 0, 0), 1.0)
    return np.array([vertex] * 4 + [edge] * 6)


def facet_work_table():
    """int L_i N_j dA / A: linear traction basis i against the six P2 facet functions j."""
    table = np.zeros((3, 6))
    for i in range(3):
        for j in range(3):
            square = [0, 0, 0]
            square[j] += 2
            square[i] += 1
            linear = [0, 0, 0]
            linear[j] += 1
            linear[i] += 1
            table[i, j] = 2.0 * monomial_integral(square, 1.0) - monomial_integral(linear, 1.0)
        for q, (a, b) in enumerate(FACET_EDGES):
            powers = [0, 0, 0]
            powers[a] += 1
            powers[b] += 1
            powers[i] += 1
            table[i, 3 + q] = 4.0 * monomial_integral(powers, 1.0)
    return table


def traction_moment_weights():
    """int L_a L_b dA / A (interface 6): 1/6 on the diagonal, 1/12 off it."""
    table = np.zeros((3, 3))
    for a in range(3):
        for b in range(3):
            powers = [0, 0, 0]
            powers[a] += 1
            powers[b] += 1
            table[a, b] = monomial_integral(powers, 1.0)
    return table


def bernstein_map():
    """Bernstein coefficients of a quadratic from its six nodal values (interface 12.1)."""
    out = np.eye(6)
    for q, (a, b) in enumerate(FACET_EDGES):
        out[3 + q, 3 + q] = 2.0
        out[3 + q, a] = out[3 + q, b] = -0.5
    return out


def p2_vertex_gradient_table():
    """T[m, a, i]: grad N_a at vertex m is sum_i T[m, a, i] grad L_i (interface 3.3)."""
    table = np.zeros((4, 10, 4))
    for m in range(4):
        for i in range(4):
            table[m, i, i] = 4.0 * (1.0 if i == m else 0.0) - 1.0
        for q, (a, b) in enumerate(EDGES):
            table[m, 4 + q, b] += 4.0 * (1.0 if a == m else 0.0)
            table[m, 4 + q, a] += 4.0 * (1.0 if b == m else 0.0)
    return table


def traction_matrix(normal):
    """N(n) of interface 2.1 for normals of shape (..., 3): shape (..., 3, 6)."""
    normal = np.asarray(normal, dtype=float)
    out = np.zeros(normal.shape[:-1] + (3, 6))
    for c, pairs in enumerate(TRACTION_MAP):
        for v, j in pairs:
            out[..., c, v] = normal[..., j]
    return out


def tangent_pair(normal):
    """T1, T2 of interface 5: m is the first index of the smallest |n_m|."""
    normal = np.asarray(normal, dtype=float)
    m = int(np.argmin(np.abs(normal)))
    axis = np.zeros(3)
    axis[m] = 1.0
    t1 = np.cross(axis, normal)
    t1 = t1 / np.linalg.norm(t1)
    return t1, np.cross(normal, t1)


def plain_norm(vector):
    """|v| along the last axis of three components, in single operations. IEEE 754 fixes the result of each of + - * / and the
    square root, and numpy makes one array operation at a time, so every processor gives the same double. numpy's own norm, its
    powers, ``det``, ``einsum`` and ``@`` go through libraries that choose other code, and another rounding, for each processor."""
    x, y, z = vector[..., 0], vector[..., 1], vector[..., 2]
    return np.sqrt(x * x + y * y + z * z)


def plain_volume(a, b, c):
    """a . (b x c) / 6 along the last axis, in single operations (``plain_norm``)."""
    return (a[..., 0] * (b[..., 1] * c[..., 2] - b[..., 2] * c[..., 1]) + a[..., 1] * (b[..., 2] * c[..., 0] - b[..., 0] * c[..., 2])
            + a[..., 2] * (b[..., 0] * c[..., 1] - b[..., 1] * c[..., 0])) / 6.0


def skew(vector):
    x, y, z = vector
    return np.array([[0.0, -z, y], [z, 0.0, -x], [-y, x, 0.0]])


class Model:
    """Geometry, strength, loads and boundary of one problem, from its arrays alone."""

    def __init__(self, problem, arrays):
        for name in PROBLEM_ARRAYS:
            _require(name in arrays, "missing_array", name)
            kind = "<i8" if name in ("tets", "element_region", "facets", "facet_set") else "<f8"
            _require(arrays[name].dtype.str == kind, "array_dtype", name)
        problem_format(problem, arrays)
        self.problem = problem
        self.nodes = np.asarray(arrays["nodes"], dtype=float)
        self.tets = np.asarray(arrays["tets"], dtype=np.int64)
        _require(self.nodes.ndim == 2 and self.nodes.shape[1] == 3 and np.all(np.isfinite(self.nodes)), "array_shape", "nodes")
        _require(self.tets.ndim == 2 and self.tets.shape[1] == 10 and len(self.tets) > 0, "array_shape", "tets")
        _require(self.tets.min() >= 0 and self.tets.max() < len(self.nodes), "tet_index")
        ranked = np.sort(self.tets, axis=1)
        _require(not np.any(ranked[:, 1:] == ranked[:, :-1]), "tet_index", "an element repeats a node")
        _require(len(np.unique(self.tets)) == len(self.nodes), "orphan_node")
        self.n_elements, self.n_nodes = len(self.tets), len(self.nodes)
        self.ell = float(problem["length_scale"])
        self.n_footings = len(problem["footings"])
        self.x_ref = np.array([item["x_ref"] for item in problem["footings"]], dtype=float).reshape(self.n_footings, 3)
        self._lengths()
        self._geometry()
        self._regions(arrays)
        self._facets(arrays)
        self._boundary(arrays)

    def _lengths(self):
        """Interface 19.6.1, rules 1 and E: L_ref in the reference range, and the length scale and every footing arm within
        a factor TOL_LENGTH_RATIO of it, so that no scale of section 17 leaves the range where a residual means something.
        ``l_ref`` enters the certified numbers, and ``l_plain`` decides the limits (``ROUNDING_ROOM``)."""
        ratio, low, high = TOLERANCES["TOL_LENGTH_RATIO"], 1.0 + ROUNDING_ROOM, 1.0 - ROUNDING_ROOM
        with np.errstate(over="ignore", invalid="ignore"):
            span = self.nodes.max(axis=0) - self.nodes.min(axis=0)
            self.l_ref, self.l_plain = float(np.linalg.norm(span)), float(plain_norm(span))
            _require(TOLERANCES["TOL_RANGE_MIN"] * low <= self.l_plain <= TOLERANCES["TOL_RANGE_MAX"] * high, "value_range",
                     f"L_ref {self.l_ref}")
            # The number of the document itself: a large JSON integer can round onto the limit as a double.
            _require(self.l_plain / ratio * low <= self.problem["length_scale"] <= ratio * self.l_plain * high, "length_scale",
                     "not comparable with L_ref")
            for q in range(self.n_footings):
                arm = float(np.max(plain_norm(self.nodes - self.x_ref[q])))
                _require(arm <= ratio * self.l_plain * high, "footing_x_ref", "a lever arm beyond the reach of the body")

    # geometry -------------------------------------------------------------------------------

    def _geometry(self):
        """Volumes, areas and gradients from edge vectors (interface 19.6, common rounding facts). ``degenerate`` marks an
        element or facet whose size or normal is no usable number (17.1 of the frozen text, and 19.6.4), ``straight`` a body whose
        mid-edge nodes are all in place. Both are decided on plain numbers (``ROUNDING_ROOM``), which enter nothing else."""
        t = TOLERANCES
        x = self.nodes[self.tets[:, :4]]
        fv = np.array(FACET_VERTICES)
        with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
            a, b, c = x[:, fv[:, 0]], x[:, fv[:, 1]], x[:, fv[:, 2]]
            cross = np.cross(b - a, c - a)                     # twice the facet area times the outward normal
            twice = np.linalg.norm(cross, axis=2)
            edges = np.array([[i, j] for i in range(4) for j in range(i + 1, 4)])
            lengths = np.linalg.norm(x[:, edges[:, 0]] - x[:, edges[:, 1]], axis=2)
            self.x = x
            self.h = lengths.max(axis=1)
            cube = self.h ** 3
            self.volume = np.einsum("ei,ei->e", x[:, 1] - x[:, 0], np.cross(x[:, 2] - x[:, 0], x[:, 3] - x[:, 0])) / 6.0
            h_plain = plain_norm(x[:, edges[:, 0]] - x[:, edges[:, 1]]).max(axis=1)
            v_plain = plain_volume(x[:, 1] - x[:, 0], x[:, 2] - x[:, 0], x[:, 3] - x[:, 0])
            normal = cross / twice[:, :, None]
            good = (np.isfinite(self.volume) & np.isfinite(cube) & (self.volume > 0.0) & (v_plain > 0.0)
                    & (v_plain >= (t["TOL_GEOM_VOLUME"] + ROUNDING_ROOM) * (h_plain * h_plain * h_plain))
                    & (h_plain >= t["TOL_RANGE_MIN"] * self.l_plain * (1.0 + ROUNDING_ROOM)))
            good &= np.all(np.isfinite(twice) & (twice > 0.0)
                           & (np.abs(np.linalg.norm(normal, axis=2) - 1.0) <= t["TOL_GEOM_NORMAL"]), axis=1)     # NaN fails too
        self.degenerate = not bool(np.all(good))
        if self.degenerate:
            self.straightness, self.straight = None, False
            return
        self.area = 0.5 * twice
        self.normal = normal
        self.grad = -cross / (6.0 * self.volume[:, None, None])      # grad L_i = -(A_i / (3 V)) n_i
        self.dn = np.einsum("mai,eic->emac", p2_vertex_gradient_table(), self.grad)   # grad N_a at vertex m
        edge = np.array(EDGES)
        mid = 0.5 * (x[:, edge[:, 0]] + x[:, edge[:, 1]])
        bend = self.nodes[self.tets[:, 4:]] - mid
        self.straightness = float(np.max(np.linalg.norm(bend, axis=2) / self.h[:, None]))
        self.straight = bool(np.all(plain_norm(bend) <= t["TOL_GEOM_STRAIGHT"] * (1.0 - ROUNDING_ROOM) * h_plain[:, None]))
        self.x10 = np.concatenate([x, mid], axis=1)       # affine geometry: mid-edge nodes at chord midpoints
        self.facet_h = np.stack([np.max(np.stack([np.linalg.norm(x[:, v[i]] - x[:, v[j]], axis=1)
                                                  for i, j in FACET_EDGES]), axis=0) for v in FACET_VERTICES], axis=1)
        # Shape numbers of interface 19.6: s_e = h_e^3 / (6 V_e) and s_F = h_F^2 / (2 A_F), at least 1 and never below it.
        self.shape_element = np.maximum(1.0, cube / (6.0 * self.volume))
        self.shape_facet = np.maximum(1.0, self.facet_h ** 2 / twice)
        self.shape_max = float(max(self.shape_element.max(), self.shape_facet.max()))

    # strength and body force -----------------------------------------------------------------

    def _regions(self, arrays):
        regions = self.problem["regions"]
        k = [float(region["k"]) for region in regions]
        alpha = [float(region.get("alpha", 0.0)) for region in regions]
        b0, b1 = [region["b0"] for region in regions], [region["b1"] for region in regions]
        index = np.asarray(arrays["element_region"])
        _require(index.shape == (self.n_elements,) and index.min() >= 0 and index.max() < len(regions), "element_region")
        self.k, self.alpha = np.array(k)[index], np.array(alpha)[index]
        self.b0, self.b1 = np.array(b0, dtype=float)[index], np.array(b1, dtype=float)[index]
        self.region_k, self.region_alpha = np.array(k), np.array(alpha)
        self.region_b0, self.region_b1 = np.array(b0, dtype=float), np.array(b1, dtype=float)

    # facets ---------------------------------------------------------------------------------

    def _facets(self, arrays):
        tets, n_e = self.tets, self.n_elements
        fv = np.array(FACET_VERTICES)
        triples = np.sort(tets[:, fv], axis=2).reshape(-1, 3)
        order = np.lexsort((triples[:, 2], triples[:, 1], triples[:, 0]))
        ranked = triples[order]
        same = np.all(ranked[1:] == ranked[:-1], axis=1)
        _require(not np.any(same[1:] & same[:-1]), "mesh_nonconforming", "facet with more than two owners")
        first = np.nonzero(same)[0]
        one, two = order[first], order[first + 1]
        low, high = np.minimum(one, two), np.maximum(one, two)
        rank = np.argsort(low)
        low, high = low[rank], high[rank]
        self.int_minus = np.stack([low // 4, low % 4], axis=1)
        self.int_plus = np.stack([high // 4, high % 4], axis=1)
        # Folds (interface 19.6.4): both owners list the vertices of their facet with their own outward normal, so owners on
        # opposite sides read them in orders that differ by an odd permutation. The test uses integers only.
        mine, theirs = tets[low[:, None] // 4, fv[low % 4]], tets[high[:, None] // 4, fv[high % 4]]
        place = np.argmax(theirs[:, :, None] == mine[:, None, :], axis=2)            # where e- lists each vertex of e+
        turns = (place[:, 1] - place[:, 0]) % 3                                      # 1: a cyclic, hence even, permutation
        _require(not np.any(turns == 1), "mesh_nonconforming", "two owners on the same side of their facet")
        paired = np.zeros(4 * n_e, dtype=bool)
        paired[low] = paired[high] = True
        exterior = np.nonzero(~paired)[0]
        exterior = np.stack([exterior // 4, exterior % 4], axis=1)
        listed = np.asarray(arrays["facets"])
        _require(listed.ndim == 2 and listed.shape[1] == 2, "array_shape", "facets")
        # As pairs (amendment 7, item I): 4 e + f is the same number for (e, f) and (e + 1, f - 4), and -1 is a valid numpy index.
        _require(np.array_equal(listed, exterior), "facets_mismatch",
                 "the facet list is not the sorted list of exterior facets")
        self.ext = listed.astype(np.int64)

        # Every mid-edge node is shared by the elements of its edge, so jumps can be matched by node id.
        edge = np.array(EDGES)
        pairs = np.sort(tets[:, edge], axis=2).reshape(-1, 2)
        mids = tets[:, 4:].reshape(-1)
        key = pairs[:, 0] * (self.n_nodes + 1) + pairs[:, 1]          # one number per pair: both lie in [0, n_nodes), tested above
        rank = np.argsort(key, kind="stable")
        key, mids = key[rank], mids[rank]
        _require(not np.any((key[1:] == key[:-1]) & (mids[1:] != mids[:-1])), "mesh_nonconforming", "mid-edge node")
        _require(len(np.unique(key)) == len(np.unique(mids)), "mesh_nonconforming", "mid-edge node reused")
        _require(len(np.intersect1d(tets[:, :4], tets[:, 4:])) == 0, "mesh_nonconforming", "a vertex is also a mid-edge node")

        # Local nodes of e+ that match the six facet nodes of e-, in the facet-node order of e-.
        fn = np.array(FACET_NODES)
        e1, f1, e2 = self.int_minus[:, 0], self.int_minus[:, 1], self.int_plus[:, 0]
        self.int_local_minus = fn[f1]
        ids = tets[e1[:, None], self.int_local_minus]
        match = tets[e2][:, None, :] == ids[:, :, None]
        _require(bool(np.all(match.sum(axis=2) == 1)), "mesh_nonconforming", "facet nodes do not match")
        self.int_local_plus = np.argmax(match, axis=2)

    def _boundary(self, arrays):
        problem = self.problem
        sets = problem["boundary_sets"]
        self.set_kind = kinds = [item["kind"] for item in sets]
        self.facet_set = np.asarray(arrays["facet_set"]).astype(np.int64)
        n_b = len(self.ext)
        _require(self.facet_set.shape == (n_b,) and self.facet_set.min() >= 0 and self.facet_set.max() < len(sets), "facet_set")
        _require(set(self.facet_set.tolist()) == set(range(len(sets))), "boundary_set_empty")
        self.facet_kind = np.array(kinds)[self.facet_set]
        self.t0, self.t1 = np.asarray(arrays["t0"], dtype=float), np.asarray(arrays["t1"], dtype=float)
        _require(self.t0.shape == (n_b, 3, 3) and self.t1.shape == (n_b, 3, 3), "array_shape", "t0, t1")
        _require(np.all(np.isfinite(self.t0)) and np.all(np.isfinite(self.t1)), "array_non_finite")
        other = self.facet_kind != "traction"
        _require(not np.any(self.t0[other]) and not np.any(self.t1[other]), "traction_on_other_kind")
        self.facet_footing = np.array([sets[s].get("footing", -1) if kinds[s] == "footing" else -1 for s in self.facet_set],
                                      dtype=np.int64)
        _require(set(self.facet_footing[self.facet_footing >= 0].tolist()) == set(range(self.n_footings)), "footing_without_set")
        if self.degenerate:
            return
        e, f = self.ext[:, 0], self.ext[:, 1]
        self.ext_normal, self.ext_area = self.normal[e, f], self.area[e, f]
        self.footing_area = np.array([self.ext_area[self.facet_footing == q].sum() for q in range(self.n_footings)])
        # Symmetry sets are planar: one normal and one plane (interface 5). The set normal is that of its first facet,
        # by the formula and evaluation order of amendment 2, m6.
        self.set_normal = {}
        tol = TOLERANCES["TOL_GEOM_PLANE"] - ROUNDING_ROOM
        for s, kind in enumerate(kinds):
            if kind != "symmetry":
                continue
            rows = np.nonzero(self.facet_set == s)[0]
            reference = set_normal_exact(self.x[e[rows[0]], list(FACET_VERTICES[f[rows[0]]])])
            origin = self.x[e[rows[0]], FACET_VERTICES[f[rows[0]]][0]]
            points = self.x[e[rows][:, None], np.array(FACET_VERTICES)[f[rows]]]
            cross = np.cross(points[:, 1] - points[:, 0], points[:, 2] - points[:, 0])
            away = points - origin
            height = away[..., 0] * reference[0] + away[..., 1] * reference[1] + away[..., 2] * reference[2]
            _require(np.all(plain_norm(cross / plain_norm(cross)[:, None] - reference) <= tol), "symmetry_not_planar", sets[s]["name"])
            _require(np.all(np.abs(height) <= tol * self.l_plain), "symmetry_not_planar", sets[s]["name"])
            self.set_normal[s] = reference
        self._tilts()

    def _tilts(self):
        """delta_F of interface 19.6.2 for every exterior facet, 0 off the rollers: a bound on the sine between the facet's
        normal, exact on the stored corners, and the set normal. With q = a x b, n x q = a (n . b) - b (n . a)."""
        self.facet_tilt = np.zeros(len(self.ext))
        pick = np.nonzero(self.facet_kind == "symmetry")[0]
        if len(pick) == 0:
            return
        corners = self.x[self.ext[pick, 0][:, None], np.array(FACET_VERTICES)[self.ext[pick, 1]]]
        n = np.array([self.set_normal[int(s)] for s in self.facet_set[pick]])
        a, b = corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]
        miss = [np.abs(np.sum(n * edge, axis=1)) + TAU_EQ * np.sum(np.abs(n) * np.abs(edge), axis=1) for edge in (a, b)]
        self.facet_tilt[pick] = 2.0 * (np.linalg.norm(a, axis=1) * miss[1] + np.linalg.norm(b, axis=1) * miss[0]) / (2.0 * self.ext_area[pick])


def set_normal_exact(points):
    """n_S of interface 5 (amendment 2, m6) from the facet's vertices a, b, c in 3.2 order: u = x_b - x_a,
    w = x_c - x_a, q = u x w by components, n_S = q / sqrt(q_x q_x + q_y q_y + q_z q_z), the sum left to right and every
    component divided by the same root, in IEEE double. Written with scalar floats so no library reorders a sum."""
    xa, xb, xc = ([float(v) for v in point] for point in points)
    u = (xb[0] - xa[0], xb[1] - xa[1], xb[2] - xa[2])
    w = (xc[0] - xa[0], xc[1] - xa[1], xc[2] - xa[2])
    q = (u[1] * w[2] - u[2] * w[1], u[2] * w[0] - u[0] * w[2], u[0] * w[1] - u[1] * w[0])
    root = math.sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2])
    return np.array([q[0] / root, q[1] / root, q[2] / root])


class Query:
    """One query of a validated problem (``problem_format``): its load tables and restrained components."""

    def __init__(self, model, query):
        n_f = model.n_footings
        self.id, self.form = query["id"], query["form"]
        self.is_ray = self.form != "support"
        self.restrained = np.zeros((n_f, 6), dtype=bool)
        for f, c in query["restrained"]:
            self.restrained[f, c] = True

        def table(key):
            return np.array(query[key], dtype=float).reshape(n_f, 6)

        self.f0, self.f1, self.direction = np.zeros((n_f, 6)), np.zeros((n_f, 6)), np.zeros((n_f, 6))
        if self.form == "ray":
            self.f0, self.f1 = table("F0"), table("F1")
        elif self.form == "fixed_components":
            self.f1 = table("direction")
            for f, c, value in query["fixed"]:
                self.f0[f, c] = value
        else:
            self.direction = table("direction")
        # The size of a prescribed motion, max(|d_u|, L_ref |d_w|) over the footings (interface 17.7 and 19.6.3).
        self.motion = float(max(np.max(np.linalg.norm(self.direction[:, :3], axis=1), initial=0.0),
                                model.l_ref * np.max(np.linalg.norm(self.direction[:, 3:], axis=1), initial=0.0)))


def supported_domain_claim(model, bound):
    """The strongest claim version 0 supports for one bound (interface 14)."""
    domain = model.problem["domain"]
    if domain["target"] == "box":
        return "box_stated"
    names = [item["name"] for item in model.problem["boundary_sets"]]
    axis, coordinate = AXES[domain["ground"]["axis"]], domain["ground"]["coordinate"]
    tol = TOLERANCES["TOL_GEOM_PLANE"] * model.l_ref         # no room here: the contract wants the claim that it finds itself
    e, f = model.ext[:, 0], model.ext[:, 1]
    points = model.x[e[:, None], np.array(FACET_VERTICES)[f]]
    on_ground = np.all(np.abs(points[:, :, axis] - coordinate) <= tol, axis=1)
    declared = set(domain["truncation_sets"]) | set(domain["symmetry_sets"])
    for row in np.nonzero(~on_ground)[0]:
        s = int(model.facet_set[row])
        if model.set_kind[s] in ("traction", "footing") or names[s] not in declared:
            return "unverified"       # a loaded or undeclared face off the ground plane: no coverage
    walls = [model.set_kind[names.index(name)] for name in domain["truncation_sets"]]
    if bound == "upper":
        return "halfspace_by_zero_extension" if all(kind == "fixed" for kind in walls) else "unverified"
    weightless = not np.any(model.region_b0) and not np.any(model.region_b1)
    if all(kind == "free" for kind in walls) and weightless and domain["exterior_load_free"] is True:
        return "halfspace_by_zero_extension"
    return "unverified"


# ---------------------------------------------------------------------------------------------
# Double-double arithmetic for the second evaluation of interface 19.6.3
# ---------------------------------------------------------------------------------------------
# A number is an unevaluated sum of two doubles, held as a pair of arrays. ``two_sum`` and ``two_prod`` are exact as long
# as every operation is one correctly rounded double operation: numpy rounds each array operation on its own, and none of
# these lines may be merged into a fused product. The relative errors are those of Joldes, Muller and Popescu (2017) for
# the algorithms without a fused multiply-add.

def two_sum(a, b):
    """a + b exactly, as (rounded sum, error) (Knuth)."""
    s = a + b
    t = s - a
    return s, (a - (s - t)) + (b - t)


def _renormalise(a, b):
    """two_sum when |a| >= |b| (Dekker)."""
    s = a + b
    return s, b - (s - a)


def two_prod(a, b):
    """a b exactly, as (rounded product, error) (Dekker, with Veltkamp's splitting)."""
    p = a * b
    wide_a, wide_b = 134217729.0 * a, 134217729.0 * b        # 2^27 + 1
    a_high, b_high = wide_a - (wide_a - a), wide_b - (wide_b - b)
    a_low, b_low = a - a_high, b - b_high
    return p, ((a_high * b_high - p) + a_high * b_low + a_low * b_high) + a_low * b_low


def dd_add(x, y):
    """Relative error at most 3 u^2 + 13 u^3, also under cancellation."""
    high, high_error = two_sum(x[0], y[0])
    low, low_error = two_sum(x[1], y[1])
    high, rest = _renormalise(high, high_error + low)
    return _renormalise(high, low_error + rest)


def dd_mul(x, y):
    """Relative error at most 7 u^2."""
    high, low = two_prod(x[0], y[0])
    return _renormalise(high, low + (x[0] * y[1] + x[1] * y[0]))


def dd_sqrt(x):
    """One Newton step on the rounded root of a positive pair: relative error at most 8 u^2."""
    root = np.sqrt(x[0])
    square = two_prod(root, root)
    rest = dd_add(x, (-square[0], -square[1]))[0]
    return _renormalise(root, rest / (2.0 * root))


def dd_sum(x):
    """The pairwise sum over the first axis: a term passes at most ceil(log2 n) additions."""
    high, low = np.asarray(x[0], dtype=float), np.asarray(x[1], dtype=float)
    while high.shape[0] > 1:
        half = high.shape[0] // 2
        a, b = dd_add((high[:half], low[:half]), (high[half: 2 * half], low[half: 2 * half]))
        high, low = np.concatenate([a, high[2 * half:]]), np.concatenate([b, low[2 * half:]])
    return high[0], low[0]


def _front(pair):
    """A pair with its last axis moved to the front, for ``dd_sum``."""
    return np.moveaxis(pair[0], -1, 0), np.moveaxis(pair[1], -1, 0)


def dd_cross(a, b):
    """The cross product over the last axis: each component to 10 u^2 of the sum of its two absolute products."""
    parts = []
    for i, j in ((1, 2), (2, 0), (0, 1)):
        one = dd_mul((a[0][..., i], a[1][..., i]), (b[0][..., j], b[1][..., j]))
        two = dd_mul((a[0][..., j], a[1][..., j]), (b[0][..., i], b[1][..., i]))
        parts.append(dd_add(one, (-two[0], -two[1])))
    return np.stack([part[0] for part in parts], axis=-1), np.stack([part[1] for part in parts], axis=-1)


def _facet_vector(corners):
    """q = (x_b - x_a) x (x_c - x_a) of facets with corners (..., 3, 3) in the order of interface 3.2: 2 A n, outward."""
    return dd_cross(two_sum(corners[..., 1, :], -corners[..., 0, :]), two_sum(corners[..., 2, :], -corners[..., 0, :]))


def _dd_norm(vector):
    return dd_sqrt(dd_sum(_front(dd_mul(vector, vector))))


def _tangent_rows(normal):
    """The two symmetry rows of a set normal times |e_m x n_S|: pairs of six stress coefficients each, and that length.

    e_m x n_S only permutes and negates components of n_S, so it is exact; the second tangent is n_S x (e_m x n_S)."""
    axis = np.zeros(3)
    axis[int(np.argmin(np.abs(normal)))] = 1.0
    zero = np.zeros(3)
    first = (np.cross(axis, normal), zero)
    out = []
    for tangent in (first, dd_cross((normal, zero), first)):
        high, low = np.zeros(6), np.zeros(6)
        for c, pairs in enumerate(TRACTION_MAP):
            for v, j in pairs:                                                 # coefficient of sigma_v: sum_c t_c N(n)[c, v]
                term = dd_mul((tangent[0][c], tangent[1][c]), (normal[j], 0.0))
                high[v], low[v] = dd_add((high[v], low[v]), term)
        out.append((high, low))
    return out, _dd_norm(first)


# ---------------------------------------------------------------------------------------------
# Affine systems
# ---------------------------------------------------------------------------------------------

class _Rows:
    """Row blocks of A x = g in coordinate form, with a kind per row."""

    def __init__(self, n_unknowns):
        self.n, self.m = n_unknowns, 0
        self.rows, self.cols, self.values, self.rhs, self.kinds = [], [], [], [], []

    def block(self, kind, rhs, entries):
        rhs = np.asarray(rhs, dtype=float).reshape(-1)
        for local, cols, values in entries:
            local, cols, values = np.broadcast_arrays(np.asarray(local), np.asarray(cols), np.asarray(values, dtype=float))
            self.rows.append(local.reshape(-1) + self.m)
            self.cols.append(cols.reshape(-1))
            self.values.append(values.reshape(-1))
        self.rhs.append(rhs)
        self.kinds.extend([kind] * len(rhs))
        self.m += len(rhs)

    def build(self):
        if self.rows:
            rows, cols, values = (np.concatenate(item) for item in (self.rows, self.cols, self.values))
        else:
            rows, cols, values = np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int64), np.zeros(0)
        matrix = sp.coo_matrix((values, (rows, cols)), shape=(self.m, self.n)).tocsr()
        matrix.sum_duplicates()
        matrix.eliminate_zeros()
        rhs = np.concatenate(self.rhs) if self.rhs else np.zeros(0)
        return matrix, rhs, np.array(self.kinds, dtype=object)


def enforced_rows(matrix, weight):
    """The enforced rows of interface 17.1 and 19.6.4: the matrix without its rounding-only coefficients.

    A coefficient times ``weight`` of its column is dropped when it is at most TOL_COEFF_ROUNDING u times the largest such
    product of its row. Weight 0 marks the column of lambda: it is never dropped and never counts as the largest. The
    rotation of a footing has a length as its coefficient, so its weight is 1 / L_ref and the rule does not depend on
    the unit of length."""
    size = np.abs(matrix.data) * weight[matrix.indices]
    row = np.repeat(np.arange(matrix.shape[0]), np.diff(matrix.indptr))
    top = np.zeros(matrix.shape[0])
    np.maximum.at(top, row, size)
    drop = (weight[matrix.indices] > 0.0) & (size <= TOLERANCES["TOL_COEFF_ROUNDING"] * UNIT_ROUNDOFF * top[row])
    if not np.any(drop):
        return matrix
    out = matrix.copy()
    out.data[drop] = 0.0
    out.eliminate_zeros()
    return out


def row_values(matrix, x, rhs):
    """matrix x - rhs. A row of LONG_ROW terms or more, such as a footing resultant, is summed exactly: a long sum is
    never accumulated term by term (interface 19.6, common rounding facts)."""
    out = matrix @ x - rhs
    for row in np.nonzero(np.diff(matrix.indptr) >= LONG_ROW)[0]:
        part = slice(matrix.indptr[row], matrix.indptr[row + 1])
        out[row] = _total(np.append(matrix.data[part] * x[matrix.indices[part]], -rhs[row]))
    return out


class _System:
    """What both affine systems share: the original rows ``matrix``, which every residual uses, and the enforced rows
    ``enforced``, which say in which direction a field is corrected."""

    def _finish(self, rows, weight):
        self.matrix, self.rhs, self.kinds = rows.build()
        self.enforced = enforced_rows(self.matrix, weight)

    def residual(self, x, matrix=None):
        """A x - g over every row, of the original rows by default."""
        return row_values(self.matrix if matrix is None else matrix, x, self.rhs)

    def omega(self, x, scale):
        """The backward error of interface 17.1 on the original rows."""
        return backward_error(self.matrix, self.rhs, x, scale, self.residual(x))

    def move(self, x, start, scale):
        """projection_move of interface 17.1."""
        return float(np.max(np.abs(x - start) / scale, initial=0.0))


class LowerSystem(_System):
    """Rows of interface 9 and 17.3: equilibrium, facet continuity, boundary tractions, footing resultants.

    For the two numbers of 19.6.3 each row also has: ``size``, s_ij a_bar_ij of every structural stress entry, computed
    zeros included; ``coordinate``, e_ij s_ij a_bar_ij, what the rounding of the row and of the stored coordinates explains
    in units of u; and ``power``, its weight q_i in the load defect. ``double_double`` evaluates the exact rows."""

    def __init__(self, model, query):
        self.model, self.query = model, query
        n_e = model.n_elements
        self.offset = 1 if query.is_ray else 0
        self.n = self.offset + 24 * n_e
        off, rows = self.offset, _Rows(self.n)
        sizes, coordinates, power = _Rows(self.n), _Rows(self.n), []

        def structure(kind, count, entries, weight):
            """Sizes of one block: entries are (row, column, s_ij a_bar_ij, e_ij)."""
            sizes.block(kind, np.zeros(count), [(r, c, s) for r, c, s, _ in entries])
            coordinates.block(kind, np.zeros(count), [(r, c, s * k) for r, c, s, k in entries])
            power.append(np.asarray(weight, dtype=float).reshape(-1))

        fv = np.array(FACET_VERTICES)
        facet_x = model.x[:, fv]                                                      # (E, 4, 3, 3)
        facet_top = np.abs(facet_x).max(axis=(2, 3))                                  # X of a facet's corners
        self.facet_xi = facet_top / model.facet_h
        element_xi = np.abs(model.x).max(axis=(1, 2)) / model.h
        e = np.arange(n_e)

        entries, shape = [], []
        gradient = np.linalg.norm(model.grad, axis=2) * model.shape_element[:, None]
        for c, pairs in enumerate(TRACTION_MAP):
            for v, j in pairs:
                for i in range(4):
                    entries.append((3 * e + c, off + 24 * e + 6 * i + v, model.grad[:, i, j]))
                    shape.append((3 * e + c, off + 24 * e + 6 * i + v, gradient[:, i], 18.0 + 13.0 * element_xi))
            if off:
                entries.append((3 * e + c, np.zeros(n_e, dtype=np.int64), model.b1[:, c]))
        rows.block("equilibrium", -model.b0.reshape(-1), entries)
        structure("equilibrium", 3 * n_e, shape, np.repeat(model.volume, 3))

        n_i = len(model.int_minus)
        if n_i:
            e1, f1, e2 = model.int_minus[:, 0], model.int_minus[:, 1], model.int_plus[:, 0]
            normal, facet = model.normal[e1, f1], np.arange(n_i)
            s_f, constant = model.shape_facet[e1, f1], 10.0 + 7.0 * self.facet_xi[e1, f1]
            entries, shape = [], []
            for c, pairs in enumerate(TRACTION_MAP):
                for v, j in pairs:
                    for slot in range(3):
                        row = 9 * facet + 3 * slot + c
                        minus = off + 24 * e1 + 6 * model.int_local_minus[:, slot] + v
                        plus = off + 24 * e2 + 6 * model.int_local_plus[:, slot] + v
                        entries += [(row, minus, normal[:, j]), (row, plus, -normal[:, j])]
                        shape += [(row, minus, s_f, constant), (row, plus, s_f, constant)]
            rows.block("continuity", np.zeros(9 * n_i), entries)
            structure("continuity", 9 * n_i, shape, np.repeat(model.area[e1, f1] / 3.0, 9))

        for kind in ("free", "traction"):
            pick = np.nonzero(model.facet_kind == kind)[0]
            if len(pick) == 0:
                continue
            eb, fb, normal, facet = model.ext[pick, 0], model.ext[pick, 1], model.ext_normal[pick], np.arange(len(pick))
            s_f, constant = model.shape_facet[eb, fb], 10.0 + 7.0 * self.facet_xi[eb, fb]
            entries, shape = [], []
            for c, pairs in enumerate(TRACTION_MAP):
                for slot in range(3):
                    row = 9 * facet + 3 * slot + c
                    for v, j in pairs:
                        entries.append((row, off + 24 * eb + 6 * fv[fb, slot] + v, normal[:, j]))
                        shape.append((row, off + 24 * eb + 6 * fv[fb, slot] + v, s_f, constant))
                    if off and kind == "traction":
                        entries.append((row, np.zeros(len(pick), dtype=np.int64), -model.t1[pick, slot, c]))
            rows.block("boundary", model.t0[pick].reshape(-1) if kind == "traction" else np.zeros(9 * len(pick)), entries)
            structure("boundary", 9 * len(pick), shape, np.repeat(model.ext_area[pick] / 3.0, 9))

        pick = np.nonzero(model.facet_kind == "symmetry")[0]
        if len(pick):
            eb, fb, facet = model.ext[pick, 0], model.ext[pick, 1], np.arange(len(pick))
            normal = np.array([model.set_normal[int(index)] for index in model.facet_set[pick]])     # n_S, never the facet's own
            tangents = np.array([tangent_pair(n) for n in normal])                    # (n, 2, 3)
            coefficient = np.einsum("ntc,ncv->ntv", tangents, traction_matrix(normal))  # (n, 2, 6)
            # The frame comes from the first facet of the set, so the error of a coefficient is that of this facet.
            first = {int(s): np.nonzero(model.facet_set == s)[0][0] for s in np.unique(model.facet_set[pick])}
            lead = np.array([first[int(s)] for s in model.facet_set[pick]])
            constant = model.shape_facet[tuple(model.ext[lead].T)] * (33.0 + 16.0 * self.facet_xi[tuple(model.ext[lead].T)])
            entries, shape = [], []
            for slot in range(3):
                for t in range(2):
                    for v in range(6):
                        row, col = 6 * facet + 2 * slot + t, off + 24 * eb + 6 * fv[fb, slot] + v
                        entries.append((row, col, coefficient[:, t, v]))
                        shape.append((row, col, np.ones(len(pick)), constant))
            rows.block("boundary", np.zeros(6 * len(pick)), entries)
            structure("boundary", 6 * len(pick), shape, np.repeat(model.ext_area[pick] / 3.0, 6))

        # Footing resultants (interface 6), all six components of every footing, as an operator on x.
        n_f = model.n_footings
        table = {key: ([], [], []) for key in ("value", "bar", "size", "coordinate")}

        def put(key, r, c, v):
            for store, item in zip(table[key], np.broadcast_arrays(r, c, v)):
                store.append(np.asarray(item).reshape(-1))

        self.footing_rows = pick = np.nonzero(model.facet_footing >= 0)[0]
        if len(pick):
            q, eb, fb = model.facet_footing[pick], model.ext[pick, 0], model.ext[pick, 1]
            corners, x_ref = facet_x[eb, fb], model.x_ref[q]
            area, nmat, s_f = model.ext_area[pick], traction_matrix(model.ext_normal[pick]), model.shape_facet[eb, fb]
            arm = corners - x_ref[:, None, :]
            lever = area[:, None, None] * np.einsum("ab,nbc->nac", traction_moment_weights(), arm)   # A sum_a w_ab (x_a - x_ref)
            reach = np.linalg.norm(arm, axis=2).max(axis=1)
            remote = np.maximum(facet_top[eb, fb], np.abs(x_ref).max(axis=1)) / np.minimum(model.facet_h[eb, fb], reach)
            third = monomial_integral((1, 0, 0), 1.0) * area
            for slot in range(3):
                base = off + 24 * eb + 6 * fv[fb, slot]
                for c in range(3):
                    i, j = (c + 1) % 3, (c + 2) % 3
                    moment = lever[:, slot, i, None] * nmat[:, j] - lever[:, slot, j, None] * nmat[:, i]     # (r x N sigma)_c
                    for v in range(6):
                        put("value", 6 * q + c, base + v, third * nmat[:, c, v])
                        put("value", 6 * q + 3 + c, base + v, moment[:, v])
                    for v, _ in TRACTION_MAP[c]:
                        put("bar", 6 * q + c, base + v, third)
                        put("size", 6 * q + c, base + v, third * s_f)
                        put("coordinate", 6 * q + c, base + v, third * s_f * (22.0 + 7.0 * self.facet_xi[eb, fb]))
                    for v in sorted({v for v, _ in TRACTION_MAP[i]} | {v for v, _ in TRACTION_MAP[j]}):
                        put("bar", 6 * q + 3 + c, base + v, third * reach)
                        put("size", 6 * q + 3 + c, base + v, third * reach * s_f)
                        put("coordinate", 6 * q + 3 + c, base + v, third * reach * s_f * (26.0 + 10.0 * remote))

        def resultant(key):
            if not table[key][0]:
                return sp.csr_matrix((6 * n_f, self.n))
            r, c, v = (np.concatenate(item) for item in table[key])
            return sp.coo_matrix((v, (r, c)), shape=(6 * n_f, self.n)).tocsr()

        self.resultant, self.resultant_bar = resultant("value"), resultant("bar")
        self.resultant_size, self.resultant_coordinate = resultant("size"), resultant("coordinate")
        self.free_components = np.nonzero(~query.restrained.reshape(-1))[0] if query.is_ray and n_f else np.zeros(0, dtype=np.int64)
        if query.is_ray and n_f:
            free = self.free_components
            block = self.resultant[free].tocoo()
            entries = [(block.row, block.col, block.data)]
            if np.any(query.f1.reshape(-1)[free]):
                entries.append((np.arange(len(free)), np.zeros(len(free), dtype=np.int64), -query.f1.reshape(-1)[free]))
            rows.block("resultant", query.f0.reshape(-1)[free], entries)
            for store, part in ((sizes, self.resultant_size), (coordinates, self.resultant_coordinate)):
                block = part[free].tocoo()
                store.block("resultant", np.zeros(len(free)), [(block.row, block.col, block.data)])
            power.append(np.where(free % 6 < 3, 1.0, 1.0 / model.l_ref))
        weight = np.ones(self.n)
        weight[: off] = 0.0
        self._finish(rows, weight)
        self.size, self.coordinate = sizes.build()[0], coordinates.build()[0]
        self.power = np.concatenate(power)
        self.lambda_column = self.matrix[:, 0].toarray().reshape(-1) if off else np.zeros(self.matrix.shape[0])

    def resultants(self, x):
        """The six components of the resultant of every footing (interface 6)."""
        return row_values(self.resultant, x, np.zeros(6 * self.model.n_footings)).reshape(-1, 6)

    def value(self, x):
        """lambda, or d^T R of a support query."""
        return float(x[0]) if self.query.is_ray else _total(self.query.direction * self.resultants(x))

    def allowance(self, x):
        """sum_j s_ij a_bar_ij |x_j| + |a_i,lambda lambda| + |g_i| of every row (interface 19.6.3)."""
        size = np.abs(x)
        if self.offset:
            size[0] = 0.0
            return self.size @ size + np.abs(self.lambda_column * x[0]) + np.abs(self.rhs)
        return self.size @ size + np.abs(self.rhs)

    def double_double(self, x):
        """The exact original rows, built from the stored doubles, at x: r_ex to about 116 u^2 of the allowance, divided by the
        positive factor c_i of the table of 19.6.3. Coefficients that the enforced rows drop are in here."""
        model, query = self.model, self.query
        value, sigma = (float(x[0]) if self.offset else 0.0), self.sigma(x)
        out = []

        def product(vector, stress):
            """The three terms q_j sigma_v of each component of N(q) sigma: pairs with the shape (3 components, 3 terms, ...)."""
            parts = [[dd_mul((vector[0][..., j], vector[1][..., j]), (stress[..., v], 0.0)) for v, j in pairs] for pairs in TRACTION_MAP]
            return tuple(np.array([[term[k] for term in row] for row in parts]) for k in (0, 1))

        def load(size, constant, multiplier):
            """c_i (g + lambda a) as two terms: pairs with the shape (2, ...)."""
            constant, multiplier = np.asarray(constant, dtype=float), np.asarray(multiplier, dtype=float)
            terms = [dd_mul(size, (constant, 0.0)), dd_mul(size, two_prod(value, multiplier))]
            return tuple(np.array([np.broadcast_to(term[k], constant.shape) for term in terms]) for k in (0, 1))

        def close(size, *terms):
            """The sum of all terms over their first axis, divided by the leading part of c_i."""
            total = dd_sum(tuple(np.concatenate([term[k] for term in terms]) for k in (0, 1)))
            return (total[0] / size[0]) if isinstance(size, tuple) else total[0] / size

        def negative(pair):
            return -pair[0], -pair[1]

        # Equilibrium: -sum_i N(q_i) sigma_i + 6 V (b0 + lambda b1), over 6 V.
        x4 = model.x
        base = two_sum(x4[:, 1], -x4[:, 0])
        six_volume = dd_sum(_front(dd_mul(base, dd_cross(two_sum(x4[:, 2], -x4[:, 0]), two_sum(x4[:, 3], -x4[:, 0])))))
        q = [_facet_vector(x4[:, list(FACET_VERTICES[i])]) for i in range(4)]
        parts = [negative(product(q[i], sigma[:, i])) for i in range(4)]
        out.append(np.stack([close(six_volume, *[(p[0][c], p[1][c]) for p in parts],
                                   load(six_volume, model.b0[:, c], model.b1[:, c])) for c in range(3)], axis=1).reshape(-1))
        fv = np.array(FACET_VERTICES)
        if len(model.int_minus):
            e1, f1, e2 = model.int_minus[:, 0], model.int_minus[:, 1], model.int_plus[:, 0]
            q = _facet_vector(x4[e1[:, None], fv[f1]])
            size, block = _dd_norm(q), np.empty((len(e1), 3, 3))
            for slot in range(3):
                minus = product(q, sigma[e1, model.int_local_minus[:, slot]])
                plus = negative(product(q, sigma[e2, model.int_local_plus[:, slot]]))
                for c in range(3):
                    block[:, slot, c] = close(size, (minus[0][c], minus[1][c]), (plus[0][c], plus[1][c]))
            out.append(block.reshape(-1))
        for kind in ("free", "traction"):
            pick = np.nonzero(model.facet_kind == kind)[0]
            if len(pick) == 0:
                continue
            eb, fb = model.ext[pick, 0], model.ext[pick, 1]
            q = _facet_vector(x4[eb[:, None], fv[fb]])
            size, block = _dd_norm(q), np.empty((len(pick), 3, 3))
            for slot in range(3):
                part = product(q, sigma[eb, fv[fb, slot]])
                for c in range(3):
                    terms = [(part[0][c], part[1][c])]
                    if kind == "traction":
                        terms.append(load(size, -model.t0[pick, slot, c], -model.t1[pick, slot, c]))
                    block[:, slot, c] = close(size, *terms)
            out.append(block.reshape(-1))
        pick = np.nonzero(model.facet_kind == "symmetry")[0]
        if len(pick):
            eb, fb, block = model.ext[pick, 0], model.ext[pick, 1], np.empty((len(pick), 3, 2))
            for s in np.unique(model.facet_set[pick]):
                on = np.nonzero(model.facet_set[pick] == s)[0]
                coefficients, size = _tangent_rows(model.set_normal[int(s)])
                for slot in range(3):
                    stress = sigma[eb[on], fv[fb[on], slot]].T                          # (6, n)
                    for t in range(2):
                        high, low = coefficients[t]
                        block[on, slot, t] = close(size, dd_mul((high[:, None], low[:, None]), (stress, 0.0)))
            out.append(block.reshape(-1))
        if len(self.free_components):
            # 6 R - 6 (F0 + lambda F1), and 24 times the moments with the arm x_b + sum_a x_a - 4 x_ref.
            pick = self.footing_rows
            owner, eb, fb = model.facet_footing[pick], model.ext[pick, 0], model.ext[pick, 1]
            corners = x4[eb[:, None], fv[fb]]
            q = _facet_vector(corners)
            arms = two_sum(corners, -model.x_ref[owner][:, None, :])                       # (n, 3 vertices, 3)
            total = dd_sum(tuple(np.moveaxis(part, 1, 0) for part in arms))
            force, moment = [], []
            for slot in range(3):
                part = product(q, sigma[eb, fv[fb, slot]])
                lever = dd_add((arms[0][:, slot], arms[1][:, slot]), total)
                force.append(part)
                turn = []
                for c in range(3):
                    i, j = (c + 1) % 3, (c + 2) % 3
                    turn.append([dd_mul((sign * lever[0][:, r], sign * lever[1][:, r]), (part[0][t], part[1][t]))
                                 for sign, r, t in ((1.0, i, j), (-1.0, j, i))])
                moment.append(turn)
            block = np.empty(len(self.free_components))
            for row, index in enumerate(self.free_components):
                f, c = divmod(int(index), 6)
                on = np.nonzero(owner == f)[0]
                if c < 3:
                    size, terms = 6.0, [(part[0][c][:, on], part[1][c][:, on]) for part in force]
                else:
                    size, terms = 24.0, [(term[0][:, on], term[1][:, on]) for turn in moment for term in turn[c - 3]]
                terms = [(high.reshape(-1, 1), low.reshape(-1, 1)) for high, low in terms]
                terms.append(load((size, 0.0), np.array([-query.f0[f, c]]), np.array([-query.f1[f, c]])))
                block[row] = float(close(size, *terms)[0])
            out.append(block)
        return np.concatenate(out)

    def pack(self, value, sigma):
        x = np.zeros(self.n)
        if self.offset:
            x[0] = value
        x[self.offset:] = np.asarray(sigma, dtype=float).reshape(-1)
        return x

    def sigma(self, x):
        return x[self.offset:].reshape(self.model.n_elements, 4, 6)

    def scales(self, s_ref, value):
        d = np.full(self.n, s_ref)
        if self.offset:
            d[0] = abs(value)
        return d


class UpperSystem(_System):
    """Rows of interface 17.4 step 2 for the continuous control or the broken jump formulation.

    With a declared apex face ``apex`` (amendment 2, 19.2.1 item 4) the exact homogeneous rows of Z follow, in Z order:
    six rows d_ei = B_ei v_e = 0 (Voigt, engineering shear) per flow entry, three rows c_B = 0 per jump entry. Their
    kind is ``apex``. ``z_flow`` (E, 4) and ``z_jump`` (F, 6) mark the conditions of Z."""

    def __init__(self, model, query, formulation, apex=None):
        self.model, self.query, self.broken = model, query, formulation == JUMP_ID
        self.apex = list(apex) if apex else None
        n_e, n_f = model.n_elements, model.n_footings
        self.nv = 30 * n_e if self.broken else 3 * model.n_nodes
        self.n = self.nv + 6 * n_f
        local = np.arange(10)[None, :]
        element = np.arange(n_e)[:, None]
        self.key = (10 * element + local) if self.broken else model.tets          # (E, 10): velocity node of (e, a)
        self.n_keys = 10 * n_e if self.broken else model.n_nodes
        self.key_x = np.zeros((self.n_keys, 3))
        self.key_x[self.key.reshape(-1)] = model.x10.reshape(-1, 3)
        rows = _Rows(self.n)
        fn = np.array(FACET_NODES)
        facet_keys = self.key[model.ext[:, 0][:, None], fn[model.ext[:, 1]]]          # (Fb, 6)
        comp = np.arange(3)

        fixed = np.unique(facet_keys[model.facet_kind == "fixed"])
        if len(fixed):
            index = np.arange(3 * len(fixed))
            rows.block("fixed", np.zeros(3 * len(fixed)), [(index, (3 * fixed[:, None] + comp).reshape(-1), 1.0)])
        for s, kind in enumerate(model.set_kind):
            if kind != "symmetry":
                continue
            keys = np.setdiff1d(np.unique(facet_keys[model.facet_set == s]), fixed)
            if len(keys):
                index = np.repeat(np.arange(len(keys)), 3)
                rows.block("symmetry", np.zeros(len(keys)),
                           [(index, (3 * keys[:, None] + comp).reshape(-1), np.tile(model.set_normal[s], len(keys)))])
        self.footing_keys = []
        for q in range(n_f):
            keys = np.unique(facet_keys[model.facet_footing == q])
            self.footing_keys.append(keys)
            arm = self.key_x[keys] - model.x_ref[q]
            entries = []
            for c in range(3):
                row = 3 * np.arange(len(keys)) + c
                entries.append((row, 3 * keys + c, 1.0))
                entries.append((row, np.full(len(keys), self.nv + 6 * q + c), -1.0))
                for j in range(3):       # -(w x r)_c = (r x w)_c = sum_j skew(r)[c, j] w_j
                    if j != c:
                        entries.append((row, np.full(len(keys), self.nv + 6 * q + 3 + j),
                                        np.array([skew(r)[c, j] for r in arm])))
            rows.block("footing", np.zeros(3 * len(keys)), entries)
        restrained = np.nonzero(query.restrained.reshape(-1))[0]
        if len(restrained):
            rows.block("restrained", np.zeros(len(restrained)), [(np.arange(len(restrained)), self.nv + restrained, 1.0)])
        if not query.is_ray:
            free = np.nonzero(~query.restrained.reshape(-1))[0]
            rows.block("support", query.direction.reshape(-1)[free], [(np.arange(len(free)), self.nv + free, 1.0)])

        isochoric = np.nonzero(model.alpha == 0.0)[0]
        if len(isochoric):
            entries = []
            for m in range(4):
                for a in range(10):
                    for c in range(3):
                        entries.append((4 * np.arange(len(isochoric)) + m, 3 * self.key[isochoric, a] + c,
                                        model.dn[isochoric, m, a, c]))
            rows.block("isochory", np.zeros(4 * len(isochoric)), entries)

        self.bernstein = bernstein_map()
        self._normal_jump_rows(rows)
        self.z_flow = np.zeros((n_e, 4), dtype=bool)
        self.z_jump = np.zeros((len(model.int_minus) if self.broken else 0, 6), dtype=bool)
        if self.apex:
            self._apex_rows(rows)
        weight = np.ones(self.n)
        weight[self.nv:].reshape(-1, 6)[:, 3:] = 1.0 / model.l_ref
        self._finish(rows, weight)

    def apex_row_operator(self, entries):
        """(row, column, value) of the arguments of ``entries`` stacked in their order, and the row count."""
        model = self.model
        rr, cc, vv, start = [], [], [], 0
        for kind, index in entries:
            if kind == 0:
                e, i = divmod(index, 4)
                g = model.dn[e, i]                              # (10, 3): grad N_a at vertex i
                keys = self.key[e]
                for a in range(10):
                    for c in range(3):                          # d_cc = sum_a dN_a/dx_c v_ac
                        rr.append(start + c), cc.append(3 * keys[a] + c), vv.append(g[a, c])
                    # engineering shear: 2 D_xy, 2 D_yz, 2 D_zx (Voigt order xy, yz, zx)
                    for row, (c, d) in ((3, (0, 1)), (4, (1, 2)), (5, (2, 0))):
                        rr.append(start + row), cc.append(3 * keys[a] + c), vv.append(g[a, d])
                        rr.append(start + row), cc.append(3 * keys[a] + d), vv.append(g[a, c])
                start += 6
            else:
                f, b = divmod(index, 6)
                e1, e2 = model.int_minus[f, 0], model.int_plus[f, 0]
                minus, plus = self.key[e1, model.int_local_minus[f]], self.key[e2, model.int_local_plus[f]]
                for p in np.nonzero(self.bernstein[b])[0]:
                    for c in range(3):                          # c_B = sum_p B_bp (v+_p - v-_p)
                        rr.append(start + c), cc.append(3 * plus[p] + c), vv.append(self.bernstein[b, p])
                        rr.append(start + c), cc.append(3 * minus[p] + c), vv.append(-self.bernstein[b, p])
                start += 3
        return np.array(rr, dtype=np.int64), np.array(cc, dtype=np.int64), np.array(vv, dtype=float), start

    def _apex_rows(self, rows):
        for kind, index in self.apex:
            if kind == 0:
                self.z_flow[index // 4, index % 4] = True
            else:
                self.z_jump[index // 6, index % 6] = True
        r, c, v, count = self.apex_row_operator(self.apex)
        rows.block("apex", np.zeros(count), [(r, c, v)])

    def _normal_jump_rows(self, rows):
        """n . c_B = 0 on all six Bernstein coefficients of every interior facet with tau = 0 (interface 12.3)."""
        model = self.model
        if not self.broken or len(model.int_minus) == 0:
            return
        e1, f1, e2 = model.int_minus[:, 0], model.int_minus[:, 1], model.int_plus[:, 0]
        tight = np.nonzero(model.alpha[e1] == 0.0)[0]
        if len(tight) == 0:
            return
        normal = model.normal[e1[tight], f1[tight]]
        minus = self.key[e1[tight][:, None], model.int_local_minus[tight]]
        plus = self.key[e2[tight][:, None], model.int_local_plus[tight]]
        entries = []
        for b in range(6):
            for p in np.nonzero(self.bernstein[b])[0]:
                for c in range(3):
                    row = 6 * np.arange(len(tight)) + b
                    entries.append((row, 3 * plus[:, p] + c, self.bernstein[b, p] * normal[:, c]))
                    entries.append((row, 3 * minus[:, p] + c, -self.bernstein[b, p] * normal[:, c]))
        rows.block("normal_jump", np.zeros(6 * len(tight)), entries)

    def pack(self, velocity, footing_velocity):
        x = np.zeros(self.n)
        x[: self.nv] = np.asarray(velocity, dtype=float).reshape(-1)
        x[self.nv:] = np.asarray(footing_velocity, dtype=float).reshape(-1)
        return x

    def element_field(self, x):
        return x[: self.nv].reshape(-1, 3)[self.key]

    def footing(self, x):
        return x[self.nv:].reshape(self.model.n_footings, 6)

    def move(self, x, start, scale):
        """projection_move of interface 17.1. In a support query the footings are also measured against the prescribed
        motion: against v_ref alone one fast body turns a plate that does not move as prescribed into a rounding."""
        move = super().move(x, start, scale)
        if self.query.is_ray:
            return move
        against = np.abs(self.footing(x) - self.footing(start)) / self.query.motion
        against[:, 3:] *= self.model.l_ref
        return max(move, float(np.max(against)))

    def speeds(self, x):
        """(v_ref, max |w|): the largest velocity or footing translation, and the largest rotation, by component (17.1)."""
        footing = self.footing(x)
        return (max(float(np.max(np.abs(x[: self.nv]), initial=0.0)), float(np.max(np.abs(footing[:, :3]), initial=0.0))),
                float(np.max(np.abs(footing[:, 3:]), initial=0.0)))

    def scales(self, x):
        """The scales of interface 17.1. A field at rest has none and is refused before this (19.6.1); the nominal report
        of ``conditioning_report`` asks for unit velocities with x = 0."""
        v_ref, spin = self.speeds(x)
        if v_ref == 0.0:
            v_ref = 1.0
        d = np.full(self.n, v_ref)
        rotation = max(v_ref / self.model.ell, spin)
        d[self.nv:].reshape(-1, 6)[:, 3:] = rotation
        return d


def literal_zeros(matrix, rhs):
    """Unknowns fixed to zero by homogeneous rows with one remaining entry, to a fixed point (interface 17.1)."""
    pattern = matrix.copy()
    pattern.data = np.ones_like(pattern.data)
    homogeneous = (rhs == 0.0)
    zero = np.zeros(matrix.shape[1], dtype=bool)
    while True:
        alive = (~zero).astype(float)
        count = pattern @ alive
        single = np.nonzero(homogeneous & (count == 1.0))[0]
        if len(single) == 0:
            return zero
        column = pattern[single] @ (alive * np.arange(matrix.shape[1]))     # the one surviving column of each row
        new = np.unique(np.rint(column).astype(np.int64))
        if np.all(zero[new]):
            return zero
        zero[new] = True


def backward_error(matrix, rhs, x, scale, residual=None):
    """omega of interface 17.1 over all rows. A row with zero denominator must have zero residual."""
    if matrix.shape[0] == 0:
        return 0.0
    residual = np.abs(matrix @ x - rhs if residual is None else residual)
    if not np.all(np.isfinite(residual)):
        return math.inf
    denominator = abs(matrix) @ scale + np.abs(rhs)
    if np.any((denominator == 0.0) & (residual != 0.0)):
        return math.inf
    active = denominator > 0.0
    return float(np.max(residual[active] / denominator[active], initial=0.0))


class SkippedRows:
    """The rule of interface 19.6.3 for the combinations of Lower rows that a numerical proof skips: each must look like
    the identity 0 = 0, stress and loads alike.

    ``prepare`` takes the reduced system and gives ``coefficient_error``, the norm C_A of every coefficient error of its
    rows, and the table E. ``judge`` takes the null basis Z that the rank proof delivered and gives the five numbers of the
    method report. Every numerator is a proved upper bound: the product with Z is formed directly, the rounding of that
    product is added entry by entry, and a norm over all of Z is divided by sqrt(1 - |Z^T Z - I|)."""

    UP = 1.0 + 1e-9                 # covers the rounding of a norm or of a sum of positive numbers

    def __init__(self, system, zero):
        self.system, self.zero = system, zero
        self.coefficient_error, self.table, self.consistency, self.skipped_load = 0.0, None, None, 0.0

    def prepare(self, item, scale):
        system = self.system
        stress = np.nonzero(~self.zero)[0]
        stress = stress[stress >= system.offset]
        left, right = sp.diags(1.0 / item.row_max), sp.diags(scale[stress])
        dropped = abs(system.matrix - system.enforced)[item.rows][:, stress]
        size, coordinate = system.size[item.rows][:, stress], system.coordinate[item.rows][:, stress]
        self.coefficient_error = float(np.linalg.norm((left @ (TAU_EQ * size + dropped) @ right).tocsr().data)) * self.UP
        self.table = (left @ (UNIT_ROUNDOFF * coordinate + dropped) @ right).tocsr()
        self.right_side = system.rhs[item.rows] / item.row_max

    def judge(self, item, index, basis, departure):
        """The refusal text, or None when every number is within its limit. ``basis`` holds Z on the rows ``index``."""
        on_stress = item.cols >= self.system.offset
        rows = item.a_hat[index].tocsr()
        stress, table = rows[:, np.nonzero(on_stress)[0]].tocsr(), self.table[index].tocsr()
        loads = [rows[:, [0]].toarray().reshape(-1) if len(on_stress) and not on_stress[0] else np.zeros(len(index)),
                 self.right_side[index]]
        whole = [item.a_hat[:, [0]].toarray().reshape(-1) if len(on_stress) and not on_stress[0] else np.zeros(1), self.right_side]
        shrink = self.UP / math.sqrt(1.0 - departure)
        basis = basis.tocsc() if sp.issparse(basis) else basis
        length, ratio, held, spreads = [], 0.0, [[], []], 0.0
        for start in range(0, basis.shape[1], NULL_CHUNK):
            z = basis[:, start: start + NULL_CHUNK]
            if sp.issparse(z):
                touched = np.unique(z.indices)
                z = z[touched].toarray()
            else:
                touched = np.arange(len(index))
            part = stress[touched].tocsc()
            part = part[:, np.nonzero(np.diff(part.indptr))[0]]
            size = np.abs(z)
            # Rounding of the product: a column of A with t entries gives sums of t products (exact zeros add none).
            spread = (np.diff(part.indptr) + 2.0)[:, None] * UNIT_ROUNDOFF * (abs(part).T @ size)
            number = (np.linalg.norm(part.T @ z, axis=0) + np.linalg.norm(spread, axis=0)) * self.UP
            allowed = np.linalg.norm(table[touched].T @ size, axis=0) / self.UP
            for c in np.nonzero(number > allowed)[0]:       # the product's own rounding may be what fails: evaluate it exactly
                number[c] = min(number[c], self._exact_length(part, z[:, c]))
            with np.errstate(divide="ignore", invalid="ignore"):
                shares = np.where(number > 0.0, number / allowed, 0.0)
            ratio = max(ratio, float(np.max(shares, initial=0.0)))
            length.append(number)
            spreads += float(np.sum(spread ** 2))
            for store, load in zip(held, loads):
                terms = load[touched][:, None] * z
                levels = math.ceil(math.log2(max(2, len(touched)))) + 2.0
                store.append(np.abs(_pairwise(terms)) + levels * UNIT_ROUNDOFF * np.sum(np.abs(terms), axis=0))
        limit = min(self.coefficient_error, TOLERANCES["TOL_RANK"] * item.sigma_max_upper)
        total = float(np.linalg.norm(np.concatenate(length))) * shrink
        if total > limit and (stress.shape[1] + 1.0) * basis.shape[1] <= NULL_BASIS_ENTRIES_MAX:
            total = min(total, self._spectral(stress, basis, math.sqrt(spreads)) * shrink)
        held = [float(np.linalg.norm(np.concatenate(item_))) * shrink for item_ in held]
        whole = [float(np.linalg.norm(vector)) for vector in whole]
        self.skipped_load = held[0]
        self.consistency = {
            "stress": total, "coefficient_error": self.coefficient_error, "identity_ratio": ratio,
            "reference_load": held[0] / whole[0] if whole[0] > 0.0 else 0.0,
            "dead_load": held[1] / whole[1] if whole[1] > 0.0 else 0.0}
        failed = [name for name, bad in (("stress", not total <= limit), ("identity_ratio", not ratio <= 1.0),
                                         ("reference_load", not self.consistency["reference_load"] <= TOLERANCES["TOL_LOAD_BALANCE"]),
                                         ("dead_load", not self.consistency["dead_load"] <= TOLERANCES["TOL_LOAD_BALANCE"])) if bad]
        if not failed:
            return None
        numbers = ", ".join(f"{key} {value:.3e}" for key, value in self.consistency.items())
        return (f"a skipped combination of Lower rows is not shown to be an identity: {' and '.join(failed)} above the limit "
                f"({basis.shape[1]} combinations; {numbers})")

    @staticmethod
    def _exact_length(part, z):
        """|A^T z|_2 with every entry in double-double arithmetic, rounded up."""
        counts = np.diff(part.indptr)
        slot = np.arange(part.nnz) - np.repeat(part.indptr[:-1], counts)
        column = np.repeat(np.arange(part.shape[1]), counts)
        value, vector = np.zeros((int(counts.max()), part.shape[1])), np.zeros((int(counts.max()), part.shape[1]))
        value[slot, column], vector[slot, column] = part.data, z[part.indices]
        terms = two_prod(value, vector)
        entry = np.abs(dd_sum(terms)[0]) + 128.0 * UNIT_ROUNDOFF ** 2 * np.sum(np.abs(terms[0]), axis=0)
        return float(np.linalg.norm(entry)) * SkippedRows.UP

    @staticmethod
    def _spectral(stress, basis, spread):
        """|A^T Z|_2 from the largest eigenvalue of its Gram matrix, with the rounding of both added."""
        image = stress.T @ (basis.toarray() if sp.issparse(basis) else basis)
        gram, frobenius = image.T @ image, float(np.sum(image ** 2))
        top = float(scipy.linalg.eigvalsh(gram, subset_by_index=[len(gram) - 1, len(gram) - 1])[0])
        return math.sqrt(max(0.0, top) + 4.0 * (sum(image.shape) + 8.0) * UNIT_ROUNDOFF * frobenius) + spread


def _pairwise(terms):
    """The pairwise sum over the first axis."""
    while terms.shape[0] > 1:
        half = terms.shape[0] // 2
        terms = np.concatenate([terms[:half] + terms[half: 2 * half], terms[2 * half:]])
    return terms[0] if terms.shape[0] else np.zeros(terms.shape[1:])


def _svd(matrix, **options):
    """The singular value decomposition of a dense matrix: by LAPACK's gesdd, and by gesvd when gesdd breaks down.

    gesdd, divide and conquer, gives up on rare matrices ("SVD did not converge"). Whether it does depends on the rounding, so on
    the number of threads, and a verdict must not. gesvd, by QR iteration, takes no more memory (measured). LAPACK states one
    error bound for both, a modest function of the size times u sigma_1, and SVD_PERTURBATION is this checker's reading of it.
    When gesvd breaks down too, its error is the caller's."""
    try:
        return scipy.linalg.svd(matrix, **options)
    except np.linalg.LinAlgError:
        pass                        # the second attempt waits for the end of this block: the error holds the arrays of the first
    return scipy.linalg.svd(matrix, lapack_driver="gesvd", **options)


class MinimumNorm:
    """The minimum-norm solver of a reduced, scaled system A_hat (interface 17.3 step 2), as ``project`` uses it.

    It solves with the first of these that is not None: ``_dense``, the kept part of a singular value decomposition, or
    ``_normal_shift``, the normal matrix of the rows K, its order and K (None for every row), factorised once for all
    sweeps; and otherwise by LSMR."""

    task = "the minimum-norm correction"        # what a refusal says has failed

    def minimum_norm(self, residual_hat):
        """The minimum-norm correction of the scaled unknowns for one scaled residual."""
        if self._dense is not None:
            u, s, vt = self._dense
            return vt.T @ ((u.T @ residual_hat) / s)
        if self._normal_shift is not None:
            normal, order, keep = self._normal_shift
            if normal is None:             # not formed yet: that of the kept rows A_K
                kept = self.a_hat if keep is None else self.a_hat[keep]
                normal = (kept @ kept.T).tocsc()
                order = elimination_order(normal)
                self._normal_shift = (normal, order, keep)
            if self._lu is None:           # factorised again on first use: only one factorisation is held at a time
                self._lu = FrontalLDL(normal, order, self.factor_bytes_max)     # positive definite: no shift
            if keep is None:
                return self.a_hat.T @ self._lu.solve(residual_hat)
            # The deleted rows are combinations of the kept ones: the kept rows' correction, checked on all rows after.
            return self.a_hat[keep].T @ self._lu.solve(residual_hat[keep])
        return spla.lsmr(self.a_hat, residual_hat, atol=1e-15, btol=1e-15, conlim=1e14, maxiter=20 * max(self.a_hat.shape))[0]

    def release(self):
        """Drop the factor or the decomposition after its last use, so that the next one does not stand beside it."""
        self._dense, self._lu = None, None


class Conditioning(MinimumNorm):
    """The reduced, scaled system A_hat of interface 17.1 (amendment 1): a proved bound on its conditioning, the
    proofs of its dependent rows, and its minimum-norm solver.

    The reduced system keeps every row and the unknowns that are not literal zeros. ``kappa`` is a proved upper bound
    on sigma_max / sigma_r, with r the rows not proved dependent, or it is None and ``refusal`` says why
    (``kind``, ``stage``, ``detail``). Rows are skipped only with a proof:

    * ``shape_forced_zeros``: the row has no entry left after the literal zeros;
    * ``dense_svd_blocks``: the dense route, one block, with the perturbation bound ``delta`` of its decomposition and
      both separation checks;
    * ``null_space_basis``: left null vectors, from dense decompositions of the row blocks that carry the null space
      or from subspace iteration, with a computed bound on ``|Z^T A_hat|`` and on the departure from orthonormality.

    The eigenvalue routes take ``sigma_min_lower`` from a counted inertia: the factorised normal matrix has exactly as
    many eigenvalues below the shift as rows were skipped, and ``residual`` bounds everything that separates the
    factorised matrix from the exact normal matrix.
    """

    def __init__(self, matrix, rhs, scale, zero, dense_entries_max=DENSE_ENTRIES_MAX, sparse_rows_max=SPARSE_ROWS_MAX,
                 block_entries_max=DENSE_ENTRIES_MAX, factor_bytes_max=FACTOR_BYTES_MAX, screen=None):
        self.screen, self.kept_scale = screen, scale
        self.sparse_rows_max, self.block_entries_max = sparse_rows_max, block_entries_max
        self.factor_bytes_max, self.factor_bytes = factor_bytes_max, 0.0
        # Before any row is measured: a row whose largest entry is a NaN would pass for a row without entries.
        finite = bool(np.all(np.isfinite(matrix.data)) and np.all(np.isfinite(scale)) and np.all(np.isfinite(rhs)))
        keep_cols = np.nonzero(~zero)[0]
        reduced = (matrix[:, keep_cols] @ sp.diags(scale[keep_cols])).tocsr()
        row_max = abs(reduced).max(axis=1).toarray().reshape(-1) if reduced.shape[1] else np.zeros(reduced.shape[0])
        self.rows = np.nonzero(row_max > 0.0)[0]
        used = np.unique(reduced[self.rows].indices) if len(self.rows) else np.zeros(0, dtype=np.int64)
        self.cols = keep_cols[used]
        self.row_max = row_max[self.rows]
        self.a_hat = (sp.diags(1.0 / self.row_max) @ reduced[self.rows][:, used]).tocsr() if len(self.rows) else None
        self.scale = scale[self.cols]
        self.n_rows, self.n_cols = len(self.rows), len(self.cols)                # rows and unknowns that hold entries
        self.total_rows, self.total_unknowns = int(matrix.shape[0]), int(len(keep_cols))
        self.empty_rows = self.total_rows - self.n_rows
        self.nnz = int(self.a_hat.nnz) if self.a_hat is not None else 0
        self.kappa = self.sigma_max_upper = self.sigma_min_lower = self.perturbation = self.residual = None
        self.completeness, self.method, self.refusal, self.estimate, self.ritz_residual = None, None, None, None, None
        self.dependent, self.proofs, self.text, self.null_route = 0, [], "", ""
        self._dense, self._lu, self._normal_shift, self.grey = None, None, None, None
        if not finite or (self.n_rows and not np.all(np.isfinite(self.a_hat.data))):
            self._refuse("conditioning", "kappa_bound", "the scaled rows hold a number that is not finite")
            return
        if self.screen is not None and self.n_rows:
            self.screen.prepare(self, scale)
        if self.empty_rows:
            self.proofs.append({"route": "shape_forced_zeros", "count": int(self.empty_rows), "residual_bound": None})
        if self.n_rows == 0:
            # No equality system: kappa_eq is 1 by convention, with unit bounds.
            self.method, self.kappa, self.sigma_max_upper, self.sigma_min_lower, self.perturbation = "dense_svd", 1.0, 1.0, 1.0, 0.0
            self.estimate, self.text = 1.0, "no equality row holds an entry"
        elif self.n_rows * self.n_cols <= dense_entries_max:
            try:
                self._factor_dense()
            except MemoryError:
                self._refuse("capacity", "kappa_bound", f"no memory for a dense decomposition of {self.n_rows} by {self.n_cols}")
            except np.linalg.LinAlgError as error:
                self._refuse("conditioning", "kappa_bound", f"the dense decomposition broke down: {error}")
        else:
            self._factor_sparse()

    @property
    def rows_skipped(self):
        return int(self.empty_rows + self.dependent)

    @property
    def rank(self):
        return None if self.kappa is None else int(self.total_rows - self.rows_skipped)

    def _refuse(self, kind, stage, detail):
        self.refusal, self.kappa = {"kind": kind, "stage": stage, "detail": detail}, None

    def _identities(self, index, basis, departure):
        """The rule of 19.6.3 for the skipped combinations of a Lower. True when it holds or does not apply."""
        if self.screen is None:
            return True
        failure = self.screen.judge(self, index, basis, departure)
        if failure is not None:
            self._refuse("conditioning", "dependent_rows", failure)
        return failure is None

    def for_scales(self, scale):
        """This proof for other scales of the unknowns, or None when they need a proof of their own.

        A common factor of all scales changes nothing: each row of A_hat is divided by its largest entry. When the
        quotients of the scales agree within delta, every entry of the new A_hat is that of the old one times a row factor
        and a column factor within delta of 1, so kappa grows by at most ((1 + delta) / (1 - delta))^2."""
        quotient = scale / self.kept_scale
        delta = float(np.max(np.abs(quotient / quotient[0] - 1.0), initial=0.0)) + 4.0 * UNIT_ROUNDOFF
        if not delta <= 1e-6:
            return None
        self.kappa = max(self.kappa, self.sigma_max_upper / self.sigma_min_lower * ((1.0 + delta) / (1.0 - delta)) ** 2)
        return self

    @staticmethod
    def _start(size):
        """The fixed start vector of every Lanczos run: ARPACK's own start is random, and a certificate must repeat."""
        return np.random.default_rng(3).standard_normal(size)

    def _factor_dense(self):
        """Dense singular values of the whole of A_hat: one block, with both separation checks of 17.1."""
        # A Lower with more rows than unknowns has null vectors beyond the thin factor, and its screen needs them all.
        full = self.screen is not None and self.n_rows > self.n_cols
        u, s, vt = _svd(self.a_hat.toarray(), full_matrices=full)
        vt = vt[: len(s)]
        delta = SVD_PERTURBATION * max(self.a_hat.shape) * UNIT_ROUNDOFF * float(s[0])
        upper = float(s[0]) + delta
        threshold = TOLERANCES["TOL_RANK"] * upper
        keep = s > threshold
        kept = float(s[keep][-1])
        if delta > threshold or not kept - delta > threshold + delta:
            self._refuse("conditioning", "dependent_rows",
                         f"dense singular values: the smallest kept value {kept:.3e} is not separated from the rank threshold "
                         f"{threshold:.3e} by the perturbation bound {delta:.3e}")
            return
        self._dense = (u[:, : len(s)][:, keep], s[keep], vt[keep])
        self.dependent = int(self.n_rows - keep.sum())
        self.sigma_max_upper = upper
        if self.dependent:
            self.proofs.append({"route": "dense_svd_blocks", "count": self.dependent, "residual_bound": delta})
            if self.screen is not None:
                null = u[:, int(keep.sum()):]
                if not self._identities(np.arange(self.n_rows), null, _departure(null)):
                    return
        self.method, self.sigma_max_upper, self.sigma_min_lower, self.perturbation = "dense_svd", upper, kept - delta, delta
        self.kappa = self.sigma_max_upper / self.sigma_min_lower
        self.estimate = float(s[0]) / kept
        self.text = "dense singular value decomposition of the whole reduced system"

    direct_first = True     # tests switch it off to exercise the deflation route on small cases
    # The shift sweep stops at the first shift with the right inertia whose residual bound reaches the first estimate:
    # every later shift is smaller than that estimate, and the bound of a factor at a smaller shift of the same pattern
    # has not been seen to shrink by that much (WP-237c kappa fix: mesh 5 spent 3,529 s refactorising seven shifts
    # that could not succeed). A refusal proves nothing, so the stop cannot make a bound unsound; tests switch it off
    # to show it refuses where the full sweep refuses.
    early_stop = True

    def _factor_sparse(self):
        """An eigenvalue route on a normal matrix of A_hat (17.1): A_hat A_hat^T, with its proved dependent rows, and,
        when A_hat has no more rows than unknowns, A_hat^T A_hat, which can prove full row rank only; the sparser one
        first (footing rows that all share the six footing unknowns). The first refusal is the one reported."""
        first = None
        counts = np.bincount(self.a_hat.indices, minlength=self.n_cols).astype(float)
        fill_rows, fill_cols = float(np.sum(counts ** 2)), float(np.sum(np.diff(self.a_hat.indptr).astype(float) ** 2))
        order = (True, False) if fill_rows <= fill_cols else (False, True)       # the sparser normal matrix first
        for by_rows in (order if self.n_rows <= self.n_cols else (True,)):
            self.refusal, self.dependent, self.proofs = None, 0, [proof for proof in self.proofs if proof["route"] == "shape_forced_zeros"]
            if self.screen is not None:
                self.screen.consistency, self.screen.skipped_load = None, 0.0
            try:
                self._normal_route(by_rows)
            except (MemoryError, RuntimeError, ArithmeticError, np.linalg.LinAlgError) as error:
                # Exhausted memory is a capacity refusal; a breakdown of the arithmetic, such as a zero pivot or a
                # Lanczos run without convergence, is one of conditioning (interface 15.8, amendment 6 item J).
                self._refuse("capacity" if isinstance(error, MemoryError) else "conditioning", "kappa_bound",
                             f"sparse factorisation of {self.n_rows} rows by {self.n_cols} unknowns failed: "
                             f"{type(error).__name__}" + (f" ({error})" if str(error) else ""))
            if self.kappa is not None:
                return
            first = first or self.refusal
        self.kappa, self.refusal = None, first or {"kind": "conditioning", "stage": "kappa_bound",
                                                   "detail": "no normal matrix gave a counted inertia"}
        self.dependent, self.proofs = 0, [proof for proof in self.proofs if proof["route"] == "shape_forced_zeros"]

    def _normal_route(self, by_rows):
        """One normal matrix; on success sets kappa, otherwise leaves a refusal (or nothing, to hand over).

        Rows (amendment 1 route, A2 form): the inertia of A_hat A_hat^T - s I at a small s counts the eigenvalues to
        explain; the null space is then proved on the factorised A_hat A_hat^T + s I, which is positive definite, so its
        unpivoted factorisation does not grow; and the n_dep rows a pivoted QR of the null basis selects are deleted.
        The kept rows A_K give sigma_min_lower by a counted inertia of A_K A_K^T - s I with none below: by interlacing
        sigma_r(A_hat) >= sigma_min(A_K) for any n_dep rows deleted, and A_hat A_hat^T then has at most n_dep
        eigenvalues below s, which the basis shows lie at or below its bound, so exactly n_dep (the reported count).
        Factorising A_hat A_hat^T - s I with n_dep eigenvalues near -s instead would grow the factors by about
        sigma_max^2 / s and cap the provable kappa near 10^3 (measured, A2)."""
        size = self.n_rows if by_rows else self.n_cols
        if size > self.sparse_rows_max:
            self._refuse("capacity", "kappa_bound", f"{self.n_rows} rows and {self.n_cols} unknowns exceed the sparse factorisation "
                         f"limit of {self.sparse_rows_max:.0f}")
            return
        normal = (self.a_hat @ self.a_hat.T if by_rows else self.a_hat.T @ self.a_hat).tocsc()
        norm_one, norm_inf = float(abs(self.a_hat).sum(axis=0).max()), float(abs(self.a_hat).sum(axis=1).max())
        # A proved bound on lambda_max: Gershgorin on the normal matrix and the product of the 1 and infinity norms.
        upper = math.sqrt(min(float(abs(normal).sum(axis=1).max()), norm_one * norm_inf)) * (1.0 + 1e-12)
        threshold = TOLERANCES["TOL_RANK"] * upper
        formation = (int(np.diff(self.a_hat.indptr).max()) + int(counts_max(self.a_hat)) + 4) * UNIT_ROUNDOFF * norm_one * norm_inf
        self.sigma_max_upper = upper
        top = float(spla.eigsh(normal, k=1, which="LA", v0=self._start(size), return_eigenvectors=False, tol=1e-10)[0])
        low = SHIFT_REL * top
        order = elimination_order(normal)       # one order for every shift: the pattern is the same

        def factor(matrix, shift, pattern_order):
            lu = FrontalLDL((matrix - shift * sp.identity(matrix.shape[0], format="csc")).tocsc(), pattern_order, self.factor_bytes_max)
            self.factor_bytes = max(self.factor_bytes, lu.bytes_peak)
            return lu

        def look(matrix, pattern_order, wanted=None):
            """One factorisation of ``matrix`` just above zero, and the two numbers read from it.

            Returns (eigenvalues below ``low``, first estimate of the next one, the error of that estimate). The estimate is
            taken when the count is ``wanted``, or whatever it is with None. The factor is released on return: one
            factorisation in memory at a time, so a search that comes after other factorisations is given these numbers and
            not the factor. A failed estimate is raised by the search that needs it, never before: until then an earlier
            stage may refuse for its own reason."""
            lu = factor(matrix, low, pattern_order)
            if wanted is not None and lu.negative != wanted:
                return lu.negative, None, None
            inverse = spla.LinearOperator(matrix.shape, matvec=lu.solve, dtype=float)
            try:
                rough = float(spla.eigsh(matrix, k=1, sigma=low, which="LA", OPinv=inverse, v0=self._start(matrix.shape[0]),
                                         return_eigenvectors=False, tol=1e-6)[0])
            except Exception as error:
                return lu.negative, None, error.with_traceback(None)        # its traceback would hold the factor
            return lu.negative, rough, None

        def search(matrix, pattern_order, wanted, first=None):
            """A shift with exactly ``wanted`` eigenvalues of ``matrix`` below it, above its own residual bound.

            ``first`` is the ``look`` at this same matrix, when it was already taken.
            Returns (shift, Ritz value or None, residual, first estimate, refusal text or None)."""
            negative, rough, error = first or look(matrix, pattern_order, wanted)
            if negative != wanted:
                return (None, None, None, None,
                        f"{negative - wanted} eigenvalues of the normal matrix lie below {low:.3e} beyond the {wanted} "
                        f"proved zeros: a singular value may lie between the rank threshold and {math.sqrt(SHIFT_REL):.0e} sigma_max")
            if error is not None:
                raise error
            size = matrix.shape[0]
            residual = None
            for share in (0.9, 0.7, 0.5, 0.25, 0.1, 0.01, 0.001):       # the rough value may sit above the eigenvalue
                trial = share * rough
                if trial <= 2.0 * low:
                    break
                lu_two = factor(matrix, trial, pattern_order)
                if lu_two.negative == wanted:
                    residual = (lu_two.residual(RESIDUAL_TARGET * trial) + formation + 4.0 * UNIT_ROUNDOFF * (upper ** 2 + trial)) * RESIDUAL_SAFETY
                    if trial > 2.0 * residual and math.sqrt(trial - residual) > threshold:      # residual < sigma_min_lower^2 (15.9)
                        value = None
                        try:
                            inverse_two = spla.LinearOperator((size, size), matvec=lu_two.solve, dtype=float)
                            pair = spla.eigsh(matrix, k=1, sigma=trial, which="LA", OPinv=inverse_two, v0=self._start(size), tol=1e-10)
                            z, value = pair[1][:, 0], float(pair[0][0])
                            self.ritz_residual = float(np.linalg.norm(matrix @ z - value * z) / (abs(value) * np.linalg.norm(z)))
                        except spla.ArpackError:
                            value = None
                        return trial, value, residual, rough, None
                    if self.early_stop and residual >= rough:
                        break                   # every later shift lies below the first estimate, so below this bound
                del lu_two                      # an eigenvalue lies below this shift, or the shift is within its residual
            return (None, None, residual, rough,
                    f"no shift above {low:.3e} has exactly the {wanted} proved zero eigenvalues below it and exceeds twice "
                    f"its residual bound (first estimate {rough:.3e}, last residual bound {residual})")

        keep, full_value, found = None, None, None
        # A first look just above zero: how many zeros to explain, and the estimate that starts the search on this matrix.
        first = look(normal, order, None if by_rows else self.n_cols - self.n_rows)
        seen = first[0]
        if by_rows:
            wanted = 0
            if seen:
                plus = factor(normal, -low, order)
                proved = self._dependent_rows(plus, low, threshold, seen)
                if proved is None:
                    return
                bound, drop, null, departure = proved
                if null is not None and not self._identities(*null, departure):
                    return
                # The report's estimate is of sigma_r(A_hat), the proof's of sigma_min(A_K) <= sigma_r(A_hat): the
                # smallest eigenvalue of A_hat A_hat^T off the proved null basis (no proof; WP-237c kappa fix).
                full_value = self._rank_value(normal, plus, low, null)
                del plus, null
                self.dependent = seen
                self.proofs.append({"route": "null_space_basis", "count": int(seen), "residual_bound": bound})
                # Direct first: A_hat A_hat^T - s I with exactly the seen proved eigenvalues below s. It is the tighter
                # bound (sigma_r(A_hat) itself) and holds unless the factors grow; then deflate (below).
                found = search(normal, order, seen, first) if self.direct_first else (None,) * 5
                keep = np.setdiff1d(np.arange(self.n_rows), drop)     # the minimum-norm correction uses the kept rows
                if found[0] is None:
                    kept = self.a_hat[keep]
                    normal = (kept @ kept.T).tocsc()
                    order = elimination_order(normal)
        else:
            wanted = self.n_cols - self.n_rows          # the zeros of A_hat^T A_hat when no row is dependent
            if seen != wanted:
                return
        if found is None:
            found = search(normal, order, wanted, first)        # nothing was deleted: the matrix of the first look
        elif found[0] is None:
            found = search(normal, order, wanted)               # A_K A_K^T, a matrix not factorised yet
        shift, value, residual, rough, message = found
        if shift is None:
            self._refuse("conditioning", "kappa_bound", message)
            return
        deflated = keep is not None and normal.shape[0] == len(keep) and len(keep) < self.n_rows
        if by_rows:
            self._normal_shift = (normal, order, keep) if keep is None or deflated else (None, None, keep)
        else:
            self._normal_shift = None
        self.refusal = None
        self.method = "eigen_normal_rows" if by_rows else "eigen_normal_columns"
        # A reader squares the bound with the C library's power, which may err by nearly one unit in the last place. A product
        # that rounds below shift - residual shows that the exact square lies below it, and then no such power exceeds it.
        lower = math.sqrt(shift - residual)
        while lower * lower >= shift - residual:
            lower = math.nextafter(lower, 0.0)
        self.sigma_max_upper, self.sigma_min_lower = upper, lower
        self.perturbation, self.residual = residual, residual
        # The interface counts zeros over the whole reduced system: rows without entries and unknowns in no row included.
        below = (seen + self.empty_rows) if by_rows else wanted + self.total_unknowns - self.n_cols
        self.completeness = {"route": "inertia", "shift": shift, "count_below": int(below)}
        self.kappa = self.sigma_max_upper / self.sigma_min_lower
        # On the deflated route the estimate of sigma_r(A_hat)^2 must not lie below the square of the proved bound on
        # sigma_min(A_K) <= sigma_r(A_hat); one that does is contaminated, and the kept rows' Ritz value is reported.
        estimate_value = full_value if deflated and full_value and full_value >= shift - residual else value
        self.estimate = math.sqrt(top / estimate_value) if estimate_value else None
        what = "A_hat^T A_hat" if not by_rows else ("A_K A_K^T, the rows kept after the proved dependent ones" if deflated
                                                     else "A_hat A_hat^T")
        self.text = (f"inertia of the factorised {what} at shift {shift:.3e}; sigma_max from a norm bound"
                     + (f"; null-space basis from {self.null_route}" if self.dependent else "") + ("; interlacing" if deflated else ""))

    def _rank_value(self, normal, plus, low, null):
        """An estimate of sigma_r(A_hat)^2, the smallest eigenvalue of A_hat A_hat^T off the proved null space, or None.

        One eigenvalue (k = 1) of (I - Z Z^T) (M + low I)^-1 (I - Z Z^T), with Z the proved null basis, by Lanczos on the
        factor already held; its vector's Rayleigh quotient on M is the estimate. It replaces a shift-invert call for
        the seen + 1 lowest eigenvalues, whose Lanczos basis held n (2 seen + 1) numbers: 89% of the check at mesh 6,
        and 36 GB at mesh 5 (WP-237c kappa fix). It proves nothing and refuses nothing: any failure gives None."""
        index, basis = null
        if basis is None or basis.shape[1] == 0:
            return None
        size = normal.shape[0]

        def off(vector):
            vector = np.array(vector, dtype=float).reshape(-1)
            vector[index] -= basis @ (basis.T @ vector[index])
            return vector
        try:
            operator = spla.LinearOperator((size, size), matvec=lambda v: off(plus.solve(off(v))), dtype=float)
            start = off(np.random.default_rng(2).standard_normal(size))
            vector = spla.eigsh(operator, k=1, which="LA", v0=start, tol=1e-8, maxiter=ESTIMATE_ITERATIONS)[1][:, 0]
            vector = off(vector)
            value = float(vector @ (normal @ vector)) / float(vector @ vector)
        except (spla.ArpackError, MemoryError, ValueError, RuntimeError, np.linalg.LinAlgError):
            return None
        return value if math.isfinite(value) and value > 0.0 else None

    def _dependent_rows(self, lu, low, threshold, seen):
        """Prove ``seen`` dependent rows with left null vectors. Returns the residual bound, or None after a refusal.

        ``lu`` factorises M + low I, M = A_hat A_hat^T, positive definite. low (M + low I)^-1 is, to rounding, the
        projector onto the null space of M (its other eigenvalues map to low / (lambda + low)). Applied to random
        vectors it marks the rows that null vectors touch. Marked rows that share an unknown form a block; blocks share
        no unknown, so the null space splits over them, and the left singular vectors of each block for its values at
        or below the threshold, extended by zero, are null vectors Z of A_hat with |Z^T A_hat| the largest block
        residual. If a block is too large for a dense decomposition, subspace iteration gives the basis instead.
        Missing a row can lose a proof; it cannot create one. Returns (bound, rows to delete, (rows, Z)): a pivoted QR of
        each piece of Z picks rows on which Z is non-singular, so the kept rows have the rank of A_hat when the proof
        holds; any choice keeps the interlacing bound valid, a poor one only fails the count that follows. Z, on the
        listed rows, feeds only the report's estimate.

        A block singular value between the rank threshold and sqrt(low) is a row combination with |z^T A_hat| in the
        grey band: counted with the zeros by the inertia, too large for TOL_RANK. When such values account for every
        row the blocks did not prove, no basis of any size proves those rows, and the refusal is one of conditioning,
        whether or not the full basis would fit (WP-237c kappa fix; it used to read as capacity).
        """
        from scipy.sparse.csgraph import connected_components
        rng = np.random.default_rng(0)
        marked = np.zeros(self.n_rows, dtype=bool)
        for _ in range(PROBES):
            probe = rng.standard_normal(self.n_rows)
            for _ in range(3):
                probe = low * lu.solve(probe)
            size = float(np.max(np.abs(probe)))
            if size > 0.0:
                marked |= np.abs(probe) > PROBE_REL * size
        rows = np.nonzero(marked)[0]
        sub = self.a_hat[rows].tocsr()
        pattern = sub.copy()
        pattern.data = np.ones_like(pattern.data)
        blocks, label = connected_components(pattern @ pattern.T, directed=False) if len(rows) else (0, np.zeros(0, dtype=int))
        order = np.argsort(label, kind="stable")
        proved, residual, departure, start, too_large, drop, grey = 0, 0.0, 0.0, 0, 0, [], []
        z_rows, z_cols, z_vals = [], [], []
        for stop in np.cumsum(np.bincount(label, minlength=blocks)):
            members = order[start:stop]
            start = stop
            piece = sub[members]
            cols = np.unique(piece.indices)
            if len(members) * max(len(members), len(cols)) > self.block_entries_max:
                too_large = len(members)
                break
            dense = piece[:, cols].toarray()
            # All left singular vectors are needed, and no more of the right ones than the block has rows.
            u, values, _ = _svd(dense, full_matrices=dense.shape[0] > dense.shape[1])
            small = np.ones(len(members), dtype=bool)
            small[: len(values)] = values <= threshold
            grey.extend(float(v) for v in values[(values > threshold) & (values * values < low)])
            if not small.any():
                continue
            z = u[:, small]
            drop.append(rows[members[_pivot_rows(z)]])
            at_row, at_col = np.nonzero(z)
            z_rows.append(rows[members[at_row]]), z_cols.append(at_col + proved), z_vals.append(z[at_row, at_col])
            # The product z^T A is a sum of at most as many rounded terms as A has entries in that column.
            spread = np.abs(z).T @ np.abs(dense) * ((np.count_nonzero(dense, axis=0) + 2.0) * UNIT_ROUNDOFF)
            residual = max(residual, float(np.linalg.norm(z.T @ dense)) + float(np.linalg.norm(spread)))
            departure = max(departure, _departure(z))
            proved += int(small.sum())

        def bound_of(item):
            """The proved bound on the skipped singular values from (residual, departure, ...), or infinity."""
            if item is None or not item[1] < 0.5:
                return math.inf
            return item[0] / math.sqrt(1.0 - item[1]) * RESIDUAL_SAFETY

        if too_large or proved != seen or not bound_of((residual, departure)) <= threshold:
            basis, room = None, (self.n_rows + self.n_cols) * seen <= NULL_BASIS_ENTRIES_MAX
            if too_large or proved <= seen:
                # First on the marked rows alone (rows that hold no null vector cost nothing), then on every row: also when
                # the marked rows gave a basis whose bound misses the threshold, because the probes may have missed a row.
                basis = self._marked_null_space_basis(rows, low, seen, threshold)
                self.null_route = f"subspace iteration on the {len(rows)} marked rows"
                if basis is not None:
                    basis = basis[:2] + (rows[basis[2]], (rows[basis[3][0]], basis[3][1]))
                if room and not bound_of(basis) <= threshold:
                    self.grey = None                # what the marked rows showed is no singular value of A_hat
                    full = self._null_space_basis(lu, low, seen, threshold)
                    if bound_of(full) < bound_of(basis) or basis is None:
                        basis, self.null_route = full, "subspace iteration"
            if basis is None:
                # Capacity only when a route that could still prove the rows did not run: the full basis did not fit,
                # and the blocks show no grey-band values that account for the rows they did not prove.
                grey_explains = not too_large and proved + len(grey) >= seen
                kind = "conditioning" if room or grey_explains else "capacity"
                self._refuse(kind, "dependent_rows",
                             f"{seen} eigenvalues of A_hat A_hat^T lie just above zero; row blocks prove {proved} dependent rows"
                             + (f", one block of {too_large} rows is too large for a dense decomposition" if too_large else "")
                             + (f", {len(grey)} block singular values lie in the grey band (largest "
                                f"{max(grey) / math.sqrt(low / SHIFT_REL):.2e} sigma_max)" if grey else "")
                             + ", and no null-space basis of that size meets TOL_RANK sigma_max: a singular value may lie between "
                             f"the rank threshold and {math.sqrt(SHIFT_REL):.0e} sigma_max")
                return None
            residual, departure, drop, null = basis
        else:
            drop = np.concatenate(drop) if drop else np.zeros(0, dtype=np.int64)
            self.null_route = f"left singular vectors of {blocks} row blocks"
            # The blocks share no row and each block's vectors are orthonormal: Z is orthonormal to rounding.
            null = (np.arange(self.n_rows), sp.csr_matrix((np.concatenate(z_vals), (np.concatenate(z_rows), np.concatenate(z_cols))),
                                                          shape=(self.n_rows, proved)) if z_vals else None)
        bound = bound_of((residual, departure))
        if not bound <= threshold:
            self._refuse("conditioning", "dependent_rows", f"the null-space basis of {seen} vectors has residual bound {bound:.3e} "
                         f"above the rank threshold {threshold:.3e}"
                         + (f": a singular value of {self.grey:.3e} lies above that threshold and below the {math.sqrt(low):.3e} "
                            "up to which rows were counted, so not all of them are dependent"
                            if self.grey and self.grey ** 2 * (1.0 + NULL_RITZ_REL) < low else ""))
            return None
        return bound, np.asarray(drop, dtype=np.int64), null, departure

    def _null_space_basis(self, lu, low, count, threshold):
        """(|Y^T A_hat| bound, departure of Y from orthonormality) of a basis from subspace iteration, or None."""
        if (self.n_rows + self.n_cols) * count > NULL_BASIS_ENTRIES_MAX:
            return None
        return self._subspace_bound(self.a_hat, lu, low, count, threshold)

    def _marked_null_space_basis(self, rows, low, count, threshold):
        """The same basis from the marked rows alone, or None.

        Every left null vector of the marked rows A_R, extended by zero, is one of A_hat, and Z^T A_hat = Z_R^T A_R
        exactly, because the other rows enter with weight zero. A_R A_R^T is the principal submatrix of A_hat A_hat^T on
        those rows. So the bound below is the bound of the extended basis; the inertia that counted ``count`` is that of
        the whole normal matrix and is unchanged. A row that the probes missed can only leave the iteration short of rank
        and lose the proof (17.1 item 3): it cannot create one.
        """
        if len(rows) < count:
            return None
        sub = self.a_hat[rows].tocsr()
        sub = sub[:, np.unique(sub.indices)].tocsr()
        if (sub.shape[0] + sub.shape[1]) * count > NULL_BASIS_ENTRIES_MAX:
            return None
        normal = (sub @ sub.T + low * sp.identity(sub.shape[0], format="csr")).tocsc()
        try:
            return self._subspace_bound(sub, FrontalLDL(normal, bytes_max=self.factor_bytes_max), low, count, threshold)
        except (RuntimeError, MemoryError, np.linalg.LinAlgError):
            return None

    def _subspace_bound(self, matrix, lu, low, count, threshold):
        """Subspace iteration with low (M + low I)^-1, M = matrix matrix^T, from a fixed random start; then (a bound on
        |Y^T matrix|_2, departure of Y from orthonormality, rows to delete, (rows, Y)), or None if the iterate lost rank.

        ``count`` eigenvalues of M lie below ``low``. Every other eigenvalue shrinks by low / (lambda + low) < 1/2 a step, so
        a fixed number of steps does not suffice when one lies just above ``low`` (finding 16: three steps left 1e-8 of it).
        The iteration stops when the bound meets the threshold, and for a Lower, whose combinations are judged one by
        one, when a step no longer halves it; and at NULL_STEPS_MAX steps, its share of the declared time budget. A step that
        gains little is no reason to stop: while many eigenvalues just above ``low`` hide a zero, the norm stays where it is
        for several steps. It stops then only if nothing is left to gain, as ``_nothing_to_gain`` finds. Any iterate gives a
        valid bound."""
        basis = np.random.default_rng(1).standard_normal((matrix.shape[0], count))
        terms = (np.bincount(matrix.indices, minlength=matrix.shape[1]) + 2.0) * UNIT_ROUNDOFF
        previous, enough = math.inf, 0.25 * threshold / RESIDUAL_SAFETY
        for step in range(NULL_STEPS_MAX):
            basis, triangle = np.linalg.qr(low * lu.solve(basis))
            diagonal = np.abs(np.diag(triangle))
            if not diagonal.min() > 1e-8 * diagonal.max():
                return None                 # the iterate lost rank: fewer independent null vectors than counted
            if step == 0:
                continue
            image = matrix.T @ basis
            size = float(np.linalg.norm(image))
            gained = size <= NULL_STEP_GAIN * previous
            if (size <= enough and not (gained and self.screen is not None)) or \
                    (size > 0.9 * previous and self._nothing_to_gain(matrix, basis, image, threshold)):
                break
            previous = size
        image = matrix.T @ basis
        # Rounding of the product matrix^T Y, entry by entry: a sum of as many products as the column has entries.
        rounding = 0.0
        for start in range(0, count, NULL_CHUNK):
            rounding += float(np.sum((terms[:, None] * (abs(matrix).T @ np.abs(basis[:, start: start + NULL_CHUNK]))) ** 2))
        frobenius = float(np.linalg.norm(image))
        worst = frobenius
        if worst > enough:
            gram = float(scipy.linalg.eigvalsh(image.T @ image, subset_by_index=[count - 1, count - 1])[0])
            worst = min(worst, math.sqrt(max(0.0, gram) + 4.0 * (sum(image.shape) + 8.0) * UNIT_ROUNDOFF * frobenius ** 2))
        return worst + math.sqrt(rounding), _departure(basis), _pivot_rows(basis), (np.arange(matrix.shape[0]), basis)

    def _nothing_to_gain(self, matrix, basis, image, threshold):
        """Whether further steps of the subspace iteration are of no use. ``image`` is matrix^T basis.

        The largest Ritz value t of M = matrix matrix^T on the basis belongs to a vector y, and an eigenvalue of M lies within
        |M y - t y| of t. When that interval is narrow and above threshold^2, an eigenvalue that is not a zero holds the
        basis up: no basis of so many vectors meets the threshold, and ``grey`` keeps the singular value for the refusal.
        When t itself is below, what is left is the rounding of the norms, which no step reduces."""
        count = basis.shape[1]
        value, vector = scipy.linalg.eigh(image.T @ image, subset_by_index=[count - 1, count - 1])
        value, combined = float(value[0]), image @ vector[:, 0]
        if value <= (0.25 * threshold) ** 2:
            return True
        residual = float(np.linalg.norm(matrix @ combined - value * (basis @ vector[:, 0])))
        if not (residual <= NULL_RITZ_REL * value and value - residual > threshold ** 2):
            return False
        self.grey = math.sqrt(value)
        return True


class InteriorSolver(MinimumNorm):
    """The minimum-norm correction for the interior field of a repair, in that field's own scales (interface 17.3 step 5 and
    17.4 step 4). It proves nothing and has no kappa, because nothing rests on the conditioning in these scales: the interior
    field is judged by its omega over every row, its move and its admissibility, and the blend by the recheck.

    From ``proof``, the Conditioning of the field to repair, it takes the rows that are combinations of the others: scaling
    the unknowns does not change which they are. A row left out wrongly keeps its residual, and omega shows it. The other way
    round, rows that the proof kept can be dependent to rounding in these scales, when the stresses of the interior field are
    many powers of ten above the strength. The factorisation then stops, a refusal at the stage ``projection``, or omega stays
    too large, ``interior_field_invalid``: a bound is lost, and none is certified wrongly. The route is that of the proof:

    * dense: a decomposition of its own, without the singular values at or below TOL_RANK of the largest;
    * by rows: one factorisation of A_K A_K^T, with K the rows that the proof kept, or all of them;
    * by columns: every row counts, and LSMR, because rows that share unknowns would fill A_hat A_hat^T."""

    task = "the minimum-norm correction of the interior field"

    def __init__(self, matrix, scale, proof):
        self.rows, self.cols, self.scale, self.n_rows = proof.rows, proof.cols, scale[proof.cols], proof.n_rows
        self.total_rows, self.total_unknowns, self.nnz = proof.total_rows, proof.total_unknowns, proof.nnz
        self.factor_bytes_max, self.dense = proof.factor_bytes_max, proof.method == "dense_svd"
        self._dense, self._lu = None, None
        self._normal_shift = None if proof._normal_shift is None else (None, None, proof._normal_shift[2])
        if self.n_rows:
            reduced = (matrix[self.rows][:, self.cols] @ sp.diags(self.scale)).tocsr()
            self.row_max = abs(reduced).max(axis=1).toarray().reshape(-1)
            self.a_hat = (sp.diags(1.0 / self.row_max) @ reduced).tocsr()

    def minimum_norm(self, residual_hat):
        if self.dense and self._dense is None:          # here and not before: whatever fails is a refusal of ``_correction``
            u, s, vt = _svd(self.a_hat.toarray(), full_matrices=False)
            keep = s > TOLERANCES["TOL_RANK"] * s[0]
            self._dense = u[:, keep], s[keep], vt[keep]
        return super().minimum_norm(residual_hat)


CAPACITY_OPTIONS = ("dense_entries_max", "sparse_rows_max", "block_entries_max", "feasibility_dense_unknowns", "factor_bytes_max")


def _capacity(options):
    """The capacity options a caller may set. They bound cost and change no acceptance rule. No other option exists."""
    unknown = sorted(set(options) - set(CAPACITY_OPTIONS))
    if unknown:
        raise TypeError(f"unknown option {unknown}: only capacity limits can be set")
    return {"dense_entries_max": options.get("dense_entries_max", DENSE_ENTRIES_MAX),
            "sparse_rows_max": options.get("sparse_rows_max", SPARSE_ROWS_MAX),
            "block_entries_max": options.get("block_entries_max", DENSE_ENTRIES_MAX),
            "factor_bytes_max": options.get("factor_bytes_max", FACTOR_BYTES_MAX)}


def _departure(basis):
    """A bound on |Z^T Z - I|_2 of a computed basis: the Frobenius norm of the computed difference and of its rounding."""
    count = basis.shape[1]
    return float(np.linalg.norm(basis.T @ basis - np.eye(count))) + (basis.shape[0] + 2.0) * UNIT_ROUNDOFF * count


def _pivot_rows(basis):
    """The rows a pivoted QR of basis^T takes first, one per column: rows on which the basis is non-singular."""
    if basis.shape[1] == 0:
        return np.zeros(0, dtype=np.int64)
    return np.asarray(scipy.linalg.qr(basis.T, mode="r", pivoting=True)[1][: basis.shape[1]], dtype=np.int64)


def counts_max(matrix):
    """The largest number of entries in a column of a sparse matrix."""
    return np.bincount(matrix.indices, minlength=matrix.shape[1]).max() if matrix.nnz else 0


def _hops(graph, start):
    """The number of edges from ``start`` to every vertex."""
    from scipy.sparse.csgraph import shortest_path
    return shortest_path(graph, method="D", indices=start, unweighted=True, directed=False)


def level_split(graph):
    """George's split of a connected piece: the smallest breadth-first level from one end of the piece in its middle third,
    thinned to the vertices that touch the far side. Returns two masks, (separator, far), or None with fewer than three levels."""
    start = 0
    for _ in range(2):
        start = int(np.argmax(_hops(graph, start)))
    level = _hops(graph, start).astype(np.int64)
    sizes = np.bincount(level)
    if len(sizes) < 3:
        return None
    cumulative = np.cumsum(sizes)
    low = max(1, int(np.searchsorted(cumulative, cumulative[-1] / 3.0)))
    high = max(low, min(len(sizes) - 2, int(np.searchsorted(cumulative, 2.0 * cumulative[-1] / 3.0))))
    cut = low + int(np.argmin(sizes[low:high + 1]))
    far = level > cut
    on_cut = np.nonzero(level == cut)[0]
    separator = np.zeros(graph.shape[0], dtype=bool)
    separator[on_cut[(graph[on_cut] @ far.astype(float)) > 0.0]] = True
    return separator, far


def cut_split(graph):
    """The lightest set of vertices that separates the two ends of a connected piece. ``graph`` holds a 1 for each edge and no
    diagonal. Returns two masks, (separator, far), or None when nothing separates the two ends.

    Vertices with the same closed neighbourhood, such as the components of one tetrahedron, are merged first. A sum of random
    integers over the neighbourhood finds them, and a wrong merge does no harm: the merged graph has the union of the edges,
    so whatever separates it separates the piece. With a and b the ends of a double breadth-first sweep, the vertices are
    sorted by "hops from b minus hops from a". The first quarter of the weight is near, the last quarter is far."""
    size = graph.shape[0]
    key = np.random.default_rng(4).integers(0, 2 ** 64, size=size, dtype=np.uint64)
    _, first, label = np.unique(graph.astype(np.uint64) @ key + key, return_index=True, return_inverse=True)
    label = np.argsort(np.argsort(first))[label]            # merged vertices in the order of their first members
    weight = np.bincount(label)
    member = sp.csr_matrix((np.ones(size), (np.arange(size), label)), shape=(size, len(weight)))
    merged = (member.T @ graph @ member).tocsr()
    merged.setdiag(0.0)
    merged.eliminate_zeros()
    a = int(np.argmax(_hops(merged, 0)))
    from_a = _hops(merged, a)
    order = np.argsort(_hops(merged, int(np.argmax(from_a))) - from_a, kind="stable")
    upto = np.cumsum(weight[order])
    near, far = np.zeros((2, len(weight)), dtype=bool)
    near[order[4 * (upto - weight[order]) < size]] = True
    far[order[4 * upto > 3 * size]] = True
    far &= ~near
    cut = smallest_cut(merged, weight, near, far)
    return None if cut is None else (cut[0][label], cut[1][label])


def smallest_cut(graph, weight, near, far):
    """The lightest set of vertices whose removal leaves no path from ``near`` to ``far``: a minimum cut, by maximum flow.

    Every vertex of the band between the two is an arc of its own weight, from an in to an out node. Every edge is a pair of
    arcs that hold more than the total weight, so no smallest cut takes one. A near vertex that touches the far part joins the
    band, because otherwise nothing separates the two. Returns two masks: the cut, and everything beyond it as seen from
    ``near``. None when no near or no far vertex is left, or when the weights leave the 32-bit integers of the flow."""
    from scipy.sparse.csgraph import breadth_first_order, maximum_flow
    near = near & ~((graph @ far.astype(float)) > 0.0)
    total = int(weight.sum())
    if not (near.any() and far.any()) or 2 * total + 1 > np.iinfo(np.int32).max:
        return None
    band = np.nonzero(~near & ~far)[0]
    count, inner = len(band), graph[band][:, band].tocoo()
    entry = np.nonzero(graph[band] @ near.astype(float))[0]
    leave = np.nonzero(graph[band] @ far.astype(float))[0]
    source, sink = 2 * count, 2 * count + 1                # after the in nodes 0 .. count - 1 and the out nodes
    tail = np.concatenate([np.arange(count), count + inner.row, np.full(len(entry), source), count + leave])
    head = np.concatenate([count + np.arange(count), inner.col, entry, np.full(len(leave), sink)])
    held = np.concatenate([weight[band], np.full(len(tail) - count, total + 1)]).astype(np.int32)
    capacity = sp.csr_matrix((held, (tail, head)), shape=(sink + 1, sink + 1))
    residual = capacity - maximum_flow(capacity, source, sink).flow
    residual.eliminate_zeros()
    reached = np.zeros(sink + 1, dtype=bool)
    reached[breadth_first_order(residual, source, return_predecessors=False)] = True
    cut, beyond = np.zeros(len(weight), dtype=bool), ~near
    cut[band] = reached[:count] & ~reached[count: 2 * count]
    beyond[band] = ~reached[:count]
    return cut, beyond


def nested_dissection(pattern, leaf=ND_LEAF, split=cut_split):
    """A fill-reducing order of a symmetric pattern and its separator tree, by nested dissection. An entry that a rounded sum has
    left on one side of the diagonal only is an edge too.

    ``split`` gives the separator of a connected piece, ``cut_split`` or ``level_split``. Removing it leaves two pieces with
    no edge between them, so every vertex is adjacent only to vertices of its own subtree and of its ancestors' separators:
    the one fact about the order that the factorisation relies on, and it stops when an entry breaks it. Vertices of outlying
    degree form one root node, ordered last. Returns ``perm`` (new position to old index) and the tree in postorder:
    ``(start, stop, parent)`` per node, each node the contiguous positions ``start:stop``. An order proves nothing and needs
    no trust: inertia and the factorisation error bound hold for P M P^T with any permutation P, and that matrix is
    congruent to M.
    """
    from scipy.sparse.csgraph import connected_components
    graph = sp.csr_matrix(pattern, copy=True)
    graph.setdiag(0.0)
    graph.eliminate_zeros()         # neither the diagonal nor a stored zero is an edge
    graph.data = np.ones_like(graph.data)
    graph = graph.maximum(graph.T)
    nodes, parents, children = [], [], []
    # Dense vertices (degree far above the rest: footing-resultant rows, rows sharing the footing unknowns) collapse the
    # BFS levels, so they are set aside as one root node, ordered last, above every other piece (AMD's dense rows).
    degree = np.diff(graph.indptr)
    limit = max(64.0, min(10.0 * math.sqrt(graph.shape[0]), 64.0 * float(np.median(degree)) if len(degree) else 0.0))
    dense = degree > limit
    if dense.sum() > math.sqrt(graph.shape[0]):
        dense[:] = False            # many: a clique of rows, not a few hubs; dissection handles it (measured, A2)
    top = -1
    if np.any(dense) and not np.all(dense):
        nodes.append(np.nonzero(dense)[0])
        parents.append(-1)
        children.append([])
        top = 0
    stack = [(np.nonzero(~dense)[0] if top == 0 else np.arange(graph.shape[0]), top, False)]
    while stack:
        part, parent, final = stack.pop()
        if len(part) == 0:
            continue
        sub = None if final or len(part) <= leaf else graph[part][:, part]
        count, label = connected_components(sub, directed=False) if sub is not None else (1, None)
        if count > 1:
            # Split in one pass. Pieces small enough to stay whole are packed together, a leaf of up to ``leaf`` vertices
            # holding several pieces: a front may hold unknowns with no edge between them.
            sizes = np.bincount(label)
            for piece in np.split(part[np.argsort(label, kind="stable")], np.cumsum(sizes)[:-1]):
                if len(piece) > leaf:
                    stack.append((piece, parent, False))
            small = np.nonzero(sizes <= leaf)[0]
            if len(small):
                # Whole pieces only: a group closes at a piece boundary once it holds ``leaf`` vertices or more.
                packed = part[np.isin(label, small)]
                packed = packed[np.argsort(label[np.isin(label, small)], kind="stable")]
                ends = np.cumsum(sizes[small])
                cuts, base = [], 0
                for end in ends[:-1]:
                    if end - base >= leaf:
                        cuts.append(int(end))
                        base = end
                stack.extend((group, parent, True) for group in np.split(packed, cuts))
            continue
        separator = None
        cut = split(sub) if sub is not None else None
        if cut is not None:
            separator, far = cut
            near = ~far & ~separator
            if max(near.sum(), far.sum()) > 0.95 * len(part):
                separator = None            # no balanced cut, or no far side: the piece stays one front, sized by the symbolic pass
        own = part if separator is None else part[separator]
        nodes.append(own)
        parents.append(parent)
        children.append([])
        if parent >= 0:
            children[parent].append(len(nodes) - 1)
        if separator is not None:
            stack.append((part[far], len(nodes) - 1, False))
            stack.append((part[near], len(nodes) - 1, False))
    # Postorder: every node after its subtree.
    order, visit = [], [(t, False) for t in range(len(nodes)) if parents[t] < 0]
    while visit:
        t, done = visit.pop()
        if done:
            order.append(t)
        else:
            visit.append((t, True))
            visit.extend((c, False) for c in children[t])
    rank = np.empty(len(nodes), dtype=np.int64)
    rank[order] = np.arange(len(order))
    perm = np.concatenate([nodes[t] for t in order]) if order else np.zeros(0, dtype=np.int64)
    bounds = np.concatenate([[0], np.cumsum([len(nodes[t]) for t in order])]).astype(np.int64)
    tree = [(int(bounds[i]), int(bounds[i + 1]), int(rank[parents[t]]) if parents[t] >= 0 else -1) for i, t in enumerate(order)]
    return perm, tree


def symbolic_pass(matrix, order):
    """What a multifrontal factorisation of ``matrix`` in this order will hold, before anything is allocated for it.

    This pass and the numeric one read the entries on and below the diagonal of P K P^T, without the stored zeros, and the graph
    of the order has an edge for each. Which of two sides that differ by a rounding is read does not matter: the error bound of
    the normal matrix covers both.

    Returns (P K P^T, children of each node, height of each node, rows below the pivots of each front, peak bytes). The peak is
    the number the memory guard compares with its limit, and the number by which ``elimination_order`` chooses. It is an
    estimate and no bound: it holds up to the last front, but batching takes more than the 12 bytes an entry counted here
    (about 20, measured), so a small system can hold 1.5 times the peak and one of 100,000 rows 1.35 times."""
    perm, tree = order
    k = matrix[perm][:, perm].tocsc()
    k.eliminate_zeros()             # stored zeros (exact cancellations) are not edges of the order's graph
    k.sort_indices()
    children = [[] for _ in tree]
    height = np.zeros(len(tree), dtype=np.int64)
    for t, (_, _, parent) in enumerate(tree):           # postorder: every child before its parent
        if parent >= 0:
            children[parent].append(t)
            height[parent] = max(height[parent], height[t] + 1)
    structs, live, stored, peak = [], {}, 0.0, 0.0
    batched = np.zeros(int(height.max(initial=0)) + 1)   # entries of the fronts each height batches
    for t, (start, stop, _) in enumerate(tree):
        column = k[:, start:stop]
        pieces = [column.indices[column.indices >= stop]] + [structs[c][structs[c] >= stop] for c in children[t]]
        struct = np.unique(np.concatenate(pieces)).astype(np.int64)
        structs.append(struct)
        size, p = stop - start + len(struct), stop - start
        pending = sum(live.values())
        peak = max(peak, 8.0 * (stored + pending + 3.0 * size * size))
        for c in children[t]:
            live.pop(c, None)
        stored += size * p
        if p <= SOLVE_BATCH_PIVOTS:
            batched[height[t]] += size * p
        if len(struct):
            live[t] = float(len(struct)) ** 2
    # Batching one height holds its fronts twice for a moment: dense, and as sparse entries, counted as 12 bytes each.
    return k, children, height, structs, max(peak, 8.0 * stored + 12.0 * float(batched.max(initial=0.0)))


def elimination_order(matrix):
    """The order to factorise a symmetric matrix in: the level-set or the smallest-cut dissection, whichever has the smaller
    predicted peak memory, and the first on a tie. With the smallest cuts the normal matrices of 4,000 to 5,000 tetrahedra
    need a third to a half of the memory. Large cliques, such as the thousands of rows that share the six unknowns of a
    footing, can turn the comparison round."""
    return min((nested_dissection(matrix, split=split) for split in (level_split, cut_split)),
               key=lambda order: symbolic_pass(matrix, order)[-1])


def _ldl_partial(front, p):
    """Eliminate the first ``p`` columns of a dense symmetric ``front`` in place, with diagonal pivots only.

    On return front[:, :p] holds the unit lower factor L (its upper triangle is stale), ``d`` the pivots, and
    front[p:, p:] the Schur complement. Blocked: an unpivoted step on a diagonal block, a triangular solve for the
    panel, a product for the trailing matrix. Every entry is a_ij minus a sum of l_ik d_k l_jk, so the componentwise
    rounding bound of ``FrontalLDL.residual`` covers each of its forms."""
    d = np.empty(p)
    for k in range(0, p, LDL_BLOCK):
        e = min(k + LDL_BLOCK, p)
        block = front[k:e, k:e]
        for j in range(e - k):
            pivot = block[j, j]
            if not (pivot != 0.0 and math.isfinite(pivot)):
                raise RuntimeError("zero or non-finite pivot in the unpivoted factorisation")
            d[k + j] = pivot
            column = block[j + 1:, j].copy()
            block[j + 1:, j + 1:] -= np.outer(column / pivot, column)
            block[j + 1:, j] = column / pivot
        if e < front.shape[0]:
            unit = np.tril(block, -1) + np.eye(e - k)
            scaled = scipy.linalg.solve_triangular(unit, front[e:, k:e].T, lower=True, unit_diagonal=True,
                                                   check_finite=False).T            # L_panel D
            panel = scaled / d[k:e]
            front[e:, e:] -= panel @ scaled.T
            front[e:, k:e] = panel
    return d


class FrontalLDL:
    """L D L^T = P K P^T + E for a sparse symmetric K, with unit lower L, diagonal D and no pivoting: a multifrontal
    factorisation over the nested-dissection tree, the dense fronts in BLAS. Diagonal pivots make it a congruence, so
    the negative entries of D count the negative eigenvalues of K + E (Sylvester); ``residual`` bounds |E|_2.

    It replaces SuperLU with diagonal pivots (amendment 1 route, same proof): SuperLU with a minimum-degree order runs
    single-threaded and did not finish a 280,000-row normal matrix within the hour (track E, A2).

    Solves run by tree height: fronts of one height are not ancestors of one another, so their triangular solves are
    independent. The fronts of at most ``SOLVE_BATCH_PIVOTS`` pivots at one height are held as one sparse unit lower
    triangle and one sparse update, and solved in one compiled call; larger fronts keep their dense blocks and BLAS. A
    split-refined mesh has thousands of small fronts, and one Python call per front made the solve the cost of the
    whole check (WP-237c kappa fix: 1.6 M calls at mesh 4). The factor itself, and every number a proof uses, is the
    same: the batched pieces hold the same entries, with exact zeros dropped."""

    def __init__(self, matrix, order=None, bytes_max=None):
        matrix = sp.csc_matrix(matrix)
        self.n = matrix.shape[0]
        order = elimination_order(matrix) if order is None else order
        self.perm, tree = order
        k, children, height, structs, self.bytes_peak = symbolic_pass(matrix, order)
        if bytes_max is not None and self.bytes_peak > bytes_max:
            raise MemoryError(f"the factorisation would hold {self.bytes_peak:.3e} bytes, above the limit of {bytes_max:.3e}")
        fronts, self.d = [], np.empty(self.n)
        updates = {}                                               # child -> its Schur complement, lower triangle
        for t, (start, stop, parent) in enumerate(tree):
            p, struct = stop - start, structs[t]
            index = np.concatenate([np.arange(start, stop), struct])
            front = np.zeros((len(index), len(index)))
            coo = k[:, start:stop].tocoo()
            keep = coo.row >= start
            rows, cols = np.searchsorted(index, coo.row[keep]), coo.col[keep]
            lower = rows >= cols                                   # each entry once, from its lower triangle
            np.add.at(front, (rows[lower], cols[lower]), coo.data[keep][lower])
            for c in children[t]:
                if c in updates:
                    where = np.searchsorted(index, structs[c])
                    if where[-1] >= len(index) or not np.array_equal(index[where], structs[c]):
                        raise RuntimeError("a row of a child front is missing from its parent: the elimination tree does not fit")
                    front[np.ix_(where, where)] += updates.pop(c)
            front += np.tril(front, -1).T
            self.d[start:stop] = _ldl_partial(front, p)
            fronts.append((start, stop, struct, front[:, :p].copy()))
            if len(struct):
                _require(parent >= 0, "checker_internal", "a root front with ancestors")
                updates[t] = np.tril(front[p:, p:])
            del front
        if not np.all(np.isfinite(self.d)):
            raise RuntimeError("non-finite pivot")
        self.negative = int(np.sum(self.d < 0.0))
        # The solve schedule, by height: ("front", start, stop, struct, block) or ("batch", idx, T, srows, S), with T
        # the unit lower triangle of the batched fronts (CSC, unit diagonal stored) on positions idx, and S their rows
        # below, on the positions srows.
        self.pieces = []
        for level in range(int(height.max(initial=0)) + 1):
            members = np.nonzero(height == level)[0]
            small = [t for t in members if fronts[t][1] - fronts[t][0] <= SOLVE_BATCH_PIVOTS]
            if small:
                self.pieces.append(self._batch([fronts[t] for t in small]))
                for t in small:
                    fronts[t] = None
            self.pieces.extend(("front",) + fronts[t] for t in members if fronts[t] is not None)

    def _batch(self, group):
        """One height's small fronts as a sparse unit lower triangle and a sparse update."""
        idx = np.concatenate([np.arange(start, stop) for start, stop, _, _ in group])
        tri_r, tri_c, tri_v, up_r, up_c, up_v, offset = [], [], [], [], [], [], 0
        for start, stop, struct, block in group:
            p = stop - start
            r, c = np.nonzero(np.tril(block[:p], -1))
            tri_r.append(r + offset), tri_c.append(c + offset), tri_v.append(block[r, c])
            if len(struct):
                r, c = np.nonzero(block[p:])
                up_r.append(struct[r]), up_c.append(c + offset), up_v.append(block[p:][r, c])
            offset += p
        m = len(idx)
        diagonal = np.arange(m)
        tri = sp.csc_matrix((np.concatenate(tri_v + [np.ones(m)]), (np.concatenate(tri_r + [diagonal]),
                                                                    np.concatenate(tri_c + [diagonal]))), shape=(m, m))
        tri.sort_indices()
        if up_r:
            rows = np.concatenate(up_r)
            srows, local = np.unique(rows, return_inverse=True)
            update = sp.csr_matrix((np.concatenate(up_v), (local, np.concatenate(up_c))), shape=(len(srows), m))
        else:
            srows, update = np.zeros(0, dtype=np.int64), None
        return ("batch", idx, tri, srows, update)

    def solve(self, rhs):
        """(P^T L D L^T P)^-1 rhs, for a vector or a matrix of right sides."""
        x = np.array(rhs, dtype=float)[self.perm]
        for piece in self.pieces:
            if piece[0] == "batch":
                _, idx, tri, srows, update = piece
                part = spla.spsolve_triangular(tri, x[idx], lower=True, unit_diagonal=True, overwrite_A=True)
                x[idx] = part
                if update is not None:
                    x[srows] -= update @ part
            else:
                _, start, stop, struct, block = piece
                p = stop - start
                x[start:stop] = scipy.linalg.solve_triangular(block[:p], x[start:stop], lower=True, unit_diagonal=True,
                                                              check_finite=False)
                if len(struct):
                    x[struct] -= block[p:] @ x[start:stop]
        x = (x.T / self.d).T
        for piece in reversed(self.pieces):
            if piece[0] == "batch":
                _, idx, tri, srows, update = piece
                part = x[idx]
                if update is not None:
                    part = part - update.T @ x[srows]
                # The CSR transpose of a CSC lower triangle is solved as the transposed system, in place of the matrix.
                x[idx] = spla.spsolve_triangular(tri.T, part, lower=False, unit_diagonal=True, overwrite_A=True)
            else:
                _, start, stop, struct, block = piece
                p = stop - start
                if len(struct):
                    x[start:stop] -= block[p:].T @ x[struct]
                x[start:stop] = scipy.linalg.solve_triangular(block[:p], x[start:stop], lower=True, trans="T",
                                                              unit_diagonal=True, check_finite=False)
        out = np.empty_like(x)
        out[self.perm] = x
        return out

    def lower_factor(self):
        """L as one sparse matrix in the permuted order (for tests and small systems)."""
        rows, cols, vals = [], [], []
        for piece in self.pieces:
            if piece[0] == "batch":
                _, idx, tri, srows, update = piece
                coo = tri.tocoo()
                rows.append(idx[coo.row]), cols.append(idx[coo.col]), vals.append(coo.data)
                if update is not None:
                    coo = update.tocoo()
                    rows.append(srows[coo.row]), cols.append(idx[coo.col]), vals.append(coo.data)
            else:
                _, start, stop, struct, block = piece
                p = stop - start
                r, c = np.nonzero(np.tril(block[:p], -1) + np.eye(p))
                rows.append(start + r), cols.append(start + c), vals.append((np.tril(block[:p], -1) + np.eye(p))[r, c])
                if len(struct):
                    r, c = np.nonzero(block[p:])
                    rows.append(struct[r]), cols.append(start + c), vals.append(block[p:][r, c])
        return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(self.n, self.n))

    def _abs_product(self, vector, transpose):
        """|L| v (or |L|^T v) from the stored pieces, one piece at a time: no copy of the whole factor."""
        out = np.zeros(self.n)
        for piece in self.pieces:
            if piece[0] == "batch":
                _, idx, tri, srows, update = piece
                if transpose:
                    out[idx] += abs(tri).T @ vector[idx] + (abs(update).T @ vector[srows] if update is not None else 0.0)
                else:
                    out[idx] += abs(tri) @ vector[idx]
                    if update is not None:
                        out[srows] += abs(update) @ vector[idx]
            else:
                _, start, stop, struct, block = piece
                p = stop - start
                unit = np.abs(np.tril(block[:p], -1)) + np.eye(p)
                if transpose:
                    out[start:stop] += unit.T @ vector[start:stop] + (np.abs(block[p:]).T @ vector[struct] if len(struct) else 0.0)
                else:
                    out[start:stop] += unit @ vector[start:stop]
                    if len(struct):
                        out[struct] += np.abs(block[p:]) @ vector[start:stop]
                del unit
        return out

    def residual(self, target=0.0):
        """A proved bound on |E|_2, E = L D L^T - P K P^T; the power steps stop once it is at most ``target``.

        Each entry of the factorisation is formed as a_ij minus a sum of products l_ik d_k l_jk, followed for L by one
        division, so |e_ij| <= gamma_(c_ij + 4) (|L| |D| |L|^T)_ij, with c_ij the number of k for which l_ik and l_jk are
        both nonzero (Higham, 2002, Thms 9.3 and 10.3; blocked and multifrontal orders change the order of the sums, not
        their length; a zero term is exact and adds no rounding). c_ij is at most r_i and at most r_j, the off-diagonal
        nonzeros in rows i and j of L, so with g_i = gamma_(r_i + 4) and S = diag(sqrt(g)), |E| <= B = S T S,
        T = |L| |D| |L|^T: gamma is increasing, and min(g_i, g_j) <= sqrt(g_i g_j).

        E is symmetric, so |E|_2 = rho(E) <= rho(|E|) <= rho(B) (Perron-Frobenius: rho is monotone on non-negative
        matrices; Horn and Johnson, 8.1.18), and for any positive w, rho(B) <= max_i (B w)_i / w_i (Collatz-Wielandt;
        H&J 8.1.26). Every positive w gives a valid bound; power steps on B make it tighter, and the smallest bound seen
        is returned. The first step, w = 1, is at most the former bound gamma_(max r + 4) |T|_inf, up to the rounding
        factors of the two evaluations (about 1e-10 relative at 4e5 rows). The steps stop when one gains less than RESIDUAL_GAIN or
        the bound reaches ``target``: the shift sweep asks for RESIDUAL_TARGET of its shift, below which a tighter bound
        moves sigma_min_lower by less than half a percent and costs a pass over L per step (16% of the check at mesh 4).

        WP-237c kappa fix: the former bound took the longest row of L for every row. A split-refined mesh has dense
        hub rows at the root with 88,690 terms, while the median row has 45, so the global gamma overstated |E| about
        18 times (mesh 5: 1.7e-7 against 9.1e-9) and the shift sweep could not certify a smallest eigenvalue of 2e-7.

        The evaluation itself rounds: every operation on non-negative numbers, each output a sum of at most 2n + 2
        products, so the computed B w is at least (1 - gamma_(2n + 8)) times the exact one, and one division per ratio."""
        row_terms = np.zeros(self.n, dtype=np.int64)
        for piece in self.pieces:
            if piece[0] == "batch":
                _, idx, tri, srows, update = piece
                row_terms[idx] += np.diff(tri.tocsr().indptr) - 1        # batched pieces store no zero; the diagonal is not a term
                if update is not None:
                    row_terms[srows] += np.diff(update.indptr)            # CSR on the distinct rows srows
            else:
                _, start, stop, struct, block = piece
                p = stop - start
                row_terms[start:stop] += np.count_nonzero(np.tril(block[:p], -1), axis=1)
                if len(struct):
                    row_terms[struct] += np.count_nonzero(block[p:], axis=1)
        terms = row_terms + 4
        gamma = terms * UNIT_ROUNDOFF / (1.0 - terms * UNIT_ROUNDOFF)
        root = np.sqrt(gamma) * (1.0 + 4.0 * UNIT_ROUNDOFF)        # sqrt rounded up, so S S >= the gammas
        size = 2 * self.n + 8
        evaluation = (1.0 + 4.0 * UNIT_ROUNDOFF) / (1.0 - size * UNIT_ROUNDOFF / (1.0 - size * UNIT_ROUNDOFF))
        weight, best, previous = np.ones(self.n), math.inf, math.inf
        absd = np.abs(self.d)
        for _ in range(RESIDUAL_STEPS):
            image = root * self._abs_product(absd * self._abs_product(root * weight, True), False)
            bound = float(np.max(image / weight)) * evaluation
            best = min(best, bound)
            if best <= target or bound > previous * (1.0 - RESIDUAL_GAIN):
                break
            previous = bound
            top = float(image.max())
            if not top > 0.0:
                break
            weight = np.maximum(image / top, RESIDUAL_FLOOR)       # positive: a floor keeps every ratio finite
        return best


def _resources(item):
    return {"n_rows": item.total_rows, "n_unknowns": item.total_unknowns, "nnz": item.nnz}


def _conditioning(system, scale, zero, options, screen=None):
    """The conditioning of one system, or a refusal: a kappa_eq that is not proved is never used (interface 17.1)."""
    item = Conditioning(system.enforced, system.rhs, scale, zero, screen=screen, **_capacity(options))
    if item.kappa is None:
        raise CapacityRefusal(item.refusal, _resources(item))
    return item


def _correction(conditioning, residual):
    """The minimum-norm correction of the unknowns in rows for a residual of the reduced rows, or a refusal."""
    try:
        return conditioning.scale * conditioning.minimum_norm(residual / conditioning.row_max)
    except (MemoryError, RuntimeError, ArithmeticError, np.linalg.LinAlgError) as error:
        raise CapacityRefusal({"kind": "capacity" if isinstance(error, MemoryError) else "conditioning", "stage": "projection",
                               "detail": f"{conditioning.task} failed: {type(error).__name__}"
                                         + (f" ({error})" if str(error) else "")}, _resources(conditioning)) from error


def project(system, scale, x, zero, conditioning):
    """Literal zeros, then the scaled minimum-norm correction with iterative refinement (interface 17.3 step 2).

    The correction solves the enforced rows; omega, which says when to stop, is that of the original rows (17.1).
    ``conditioning`` is the solver in these scales: a proved Conditioning, or the InteriorSolver of an interior field.
    Returns the field, its omega and the number of sweeps."""
    x = np.where(zero, 0.0, x)
    omega = system.omega(x, scale)
    sweeps = 0
    if conditioning.n_rows:
        for _ in range(5):
            trial = x.copy()
            trial[conditioning.cols] -= _correction(conditioning, system.residual(x, system.enforced)[conditioning.rows])
            trial_omega = system.omega(trial, scale)
            if not trial_omega < omega:
                break
            x, omega, sweeps = trial, trial_omega, sweeps + 1
    return x, omega, sweeps


# ---------------------------------------------------------------------------------------------
# Yield and flow, by principal values
# ---------------------------------------------------------------------------------------------

def principal_yield(sigma, k, alpha):
    """sqrt(J2) + alpha I1 - k from the principal stresses. sigma (..., 6); k, alpha broadcast."""
    s = np.asarray(sigma, dtype=float)
    tensor = np.empty(s.shape[:-1] + (3, 3))
    tensor[..., 0, 0], tensor[..., 1, 1], tensor[..., 2, 2] = s[..., 0], s[..., 1], s[..., 2]
    tensor[..., 0, 1] = tensor[..., 1, 0] = s[..., 3]
    tensor[..., 1, 2] = tensor[..., 2, 1] = s[..., 4]
    tensor[..., 0, 2] = tensor[..., 2, 0] = s[..., 5]
    p = np.linalg.eigvalsh(tensor)
    j2 = ((p[..., 0] - p[..., 1]) ** 2 + (p[..., 1] - p[..., 2]) ** 2 + (p[..., 2] - p[..., 0]) ** 2) / 6.0
    return np.sqrt(j2) + alpha * p.sum(axis=-1) - k


def strain_rates(model, field):
    """theta, |e| and |D|_F at the four vertices of every element, and N = sum_a |grad N_a| |v_a - v_i|, the size that the
    rounding of D is relative to (interface 19.6.2).

    D comes from velocity differences, which changes nothing in exact arithmetic because the gradients sum to zero: a
    rigid translation of any size then costs no digit."""
    moved = field[:, None, :, :] - field[:, :4, None, :]                              # (E, vertex i, node a, component)
    gradient = np.einsum("emac,emad->emcd", moved, model.dn)
    rate = 0.5 * (gradient + np.swapaxes(gradient, 2, 3))
    theta = np.trace(rate, axis1=2, axis2=3)
    deviator = rate - theta[:, :, None, None] / 3.0 * np.eye(3)
    size = np.sum(np.linalg.norm(model.dn, axis=3) * np.linalg.norm(moved, axis=3), axis=2)
    return theta, np.linalg.norm(deviator, axis=(2, 3)), np.linalg.norm(rate, axis=(2, 3)), size


def flow_majorant(theta, enorm, k, alpha, allowance):
    """(psi, zeta, L_psi) of interface 19.6.2: sigma : D <= psi + P zeta for every stress inside yield with a mean part of
    at most P, and L_psi the Lipschitz constant of psi. ``allowance`` is the rounding allowance rho of the condition."""
    root = math.sqrt(2.0)
    safe = np.where(alpha > 0.0, alpha, 1.0)
    psi = np.where(alpha > 0.0, np.maximum(k * theta / (3.0 * safe), root * k * enorm), root * k * enorm)
    zeta = np.where(alpha > 0.0, np.maximum(0.0, 3.0 * root * alpha * enorm - theta + allowance), np.abs(theta) + allowance)
    slope = np.where(alpha > 0.0, np.maximum(root * k, k / (math.sqrt(3.0) * safe)), root * k)
    return psi, zeta, slope


def nodal_jumps(model, field):
    """v+ - v- at the six nodes of every interior facet (F, 6, 3), in the facet-node order of e-."""
    e1, e2 = model.int_minus[:, 0], model.int_plus[:, 0]
    return field[e2[:, None], model.int_local_plus] - field[e1[:, None], model.int_local_minus]


def jump_parts(model, coefficients):
    """Opening o = n . c and slip s = |c - o n| of every coefficient."""
    normal = model.normal[model.int_minus[:, 0], model.int_minus[:, 1]]
    opening = np.einsum("fbc,fc->fb", coefficients, normal)
    slip = np.linalg.norm(coefficients - opening[:, :, None] * normal[:, None, :], axis=2)
    return opening, slip


def _violation(values, scale):
    """max(0, largest value) / scale. A violated condition without a scale has an infinite ratio (amendment 6)."""
    worst = float(np.max(values, initial=-math.inf))
    if worst <= 0.0:
        return 0.0
    return worst / scale if scale > 0.0 else math.inf


class UpperState:
    """Everything the Upper procedure evaluates on one field (interface 17.4 and 19.6.2)."""

    def __init__(self, model, system, query, x):
        self.model, self.query = model, query
        self.field, self.footing = system.element_field(x), system.footing(x)
        self.v_ref, self.spin = system.speeds(x)
        alpha, k = model.alpha[:, None], model.k[:, None]
        self.theta, self.enorm, self.dnorm, size = strain_rates(model, self.field)
        self.flow = np.where(alpha > 0.0, 3.0 * math.sqrt(2.0) * alpha * self.enorm - self.theta, -math.inf)
        weight = np.broadcast_to(0.25 * model.volume[:, None], self.theta.shape)
        rounding = 4.0 * TAU_EQ * model.shape_element[:, None] * size
        psi, zeta, slope = flow_majorant(self.theta, self.enorm, k, alpha, rounding)
        plain = np.where(alpha > 0.0, k * self.theta / (3.0 * np.where(alpha > 0.0, alpha, 1.0)), psi)
        power, unsaid, charge, plain = [weight * psi], [weight * zeta], [weight * slope * rounding], [weight * plain]
        # A strain rate and a velocity are never scaled together, and neither scale lies below what the field's own velocity
        # gives it: the largest strain rate or jump may be rounding (19.6.2). They run over every condition, Z included.
        self.d_scale_vol = max(float(np.max(self.dnorm, initial=0.0)), self.v_ref / model.l_ref)
        self.d_scale_jump, self.jump, self.coefficients = self.v_ref, np.zeros((0, 6)), None
        if system.broken and len(model.int_minus):
            e1, f1 = model.int_minus[:, 0], model.int_minus[:, 1]
            alpha, k = model.alpha[e1][:, None], model.k[e1][:, None]
            _require(bool(np.all(12.0 * alpha ** 2 < 1.0)), "formulation_not_applicable")
            nodal = nodal_jumps(model, self.field)
            self.coefficients = np.einsum("bp,fpc->fbc", system.bernstein, nodal)
            self.opening, self.slip = jump_parts(model, self.coefficients)
            self.jump = np.where(alpha > 0.0, 3.0 * alpha / np.sqrt(1.0 - 12.0 * alpha ** 2) * self.slip - self.opening, -math.inf)
            self.d_scale_jump = max(self.d_scale_jump, float(np.max(np.linalg.norm(self.coefficients, axis=2), initial=0.0)))
            size = np.linalg.norm(nodal, axis=2) @ np.abs(system.bernstein).T
            weight = np.broadcast_to(model.area[e1, f1][:, None] / 6.0, self.opening.shape)
            rounding = 4.0 * TAU_EQ * model.shape_facet[e1, f1][:, None] * size
            enorm = np.sqrt(self.slip ** 2 / 2.0 + 2.0 * self.opening ** 2 / 3.0)              # of sym(c (x) n)
            psi, zeta, slope = flow_majorant(self.opening, enorm, k, alpha, rounding)
            power.append(weight * psi), unsaid.append(weight * zeta), charge.append(weight * slope * rounding)
            plain.append(weight * np.where(alpha > 0.0, k * self.opening / (3.0 * np.where(alpha > 0.0, alpha, 1.0)), k * self.slip))
        self.signed = np.concatenate([self.flow.reshape(-1), self.jump.reshape(-1)])
        self.kind_scale = np.concatenate([np.full(self.flow.size, self.d_scale_vol), np.full(self.jump.size, self.d_scale_jump)])
        self.is_jump = np.concatenate([np.zeros(self.flow.size, dtype=bool), np.ones(self.jump.size, dtype=bool)])
        # Conditions of the declared apex face: equalities, never tested again as inequalities (19.2.1 items 6, 7, 9).
        z_flow = system.z_flow
        z_jump = system.z_jump if self.jump.size else np.zeros(self.jump.shape, dtype=bool)
        self.in_z = np.concatenate([z_flow.reshape(-1), z_jump.reshape(-1)])
        self.rho_flow = _violation(self.flow[~z_flow], self.d_scale_vol)
        self.rho_jump = _violation(self.jump[~z_jump], self.d_scale_jump)
        self.rho_apex = None
        if system.apex:
            # rho_apex = max(|d_ei|_F / D_scale_vol over flow entries, |c_B| / D_scale_jump over jump entries).
            self.rho_apex = _violation(self.dnorm[z_flow], self.d_scale_vol)
            if np.any(z_jump):
                self.rho_apex = max(self.rho_apex, _violation(np.linalg.norm(self.coefficients[z_jump], axis=1), self.d_scale_jump))

        # The certified value charges psi, which never credits a missing dilation (17.4 step 6, amendment 6); the stored
        # value is compared with the plain formulas of 4.3 and 12.2, with no test of the domain (step 1).
        self.dissipation, self.unsaid = _total(_joined(power)), _total(_joined(unsaid))
        self.charge = _total(_joined(charge))
        self.w0, _, self.w0_abs = work_rate(model, self.field, self.footing, model.b0, model.t0, query.f0 if query.is_ray else None)
        self.w1, self.w_scale, self.w1_abs = work_rate(model, self.field, self.footing, model.b1, model.t1, query.f1)
        self.work = self.w1 if query.is_ray else 1.0
        self.value = (self.dissipation - self.w0) / self.work if self.work != 0.0 else None
        self.plain_value = (_total(_joined(plain)) - self.w0) / self.work if self.work != 0.0 else None

    def reference(self, value):
        """S_ref of interface 17.7 at this value; an Upper has no stress of its own."""
        return _reference_stress(self.model, self.query, value)

    def in_range(self, value):
        """Rules 2 and 3 of interface 19.6.1 for this field and ``value``. Rule 3 needs a positive reference work: a field
        without one fails the test of 17.4 step 5, under its own code."""
        low, high = TOLERANCES["TOL_RANGE_MIN"], TOLERANCES["TOL_RANGE_MAX"]
        if value is None or not (_in_range(value) and _in_range(self.v_ref) and self.model.l_ref * self.spin <= high
                                 and _in_range(self.reference(value))):
            return False
        power = low * self.reference(value) * self.v_ref * self.model.l_ref ** 2
        return self.work <= 0.0 or self.work * abs(value) >= power

    def open_boundary(self):
        """B of interface 19.6.2: what footing and roller facets leave open, 2 A times the largest gap at the six nodes.

        The value of a support query bounds d^T R, so there the soil is held against the prescribed motion d. The field's
        own V equals d only up to a rounding of its largest velocity: a gap to V would prove a bound on V^T R."""
        model, parts = self.model, [np.zeros(1)]
        motion = self.footing if self.query.is_ray else self.query.direction
        for kind in ("footing", "symmetry"):
            pick = np.nonzero(model.facet_kind == kind)[0]
            if len(pick) == 0:
                continue
            e, f = model.ext[pick, 0], model.ext[pick, 1]
            v = self.field[e[:, None], np.array(FACET_NODES)[f]]                          # (facets, 6 nodes, 3)
            size = np.linalg.norm(v, axis=2)
            if kind == "footing":
                q = model.facet_footing[pick]
                u, w = motion[q, None, :3], motion[q, None, 3:]
                arm = model.x[e[:, None], np.array(FACET_VERTICES)[f]] - model.x_ref[q][:, None, :]
                ends = np.array(FACET_EDGES)
                arm = np.concatenate([arm, 0.5 * (arm[:, ends[:, 0]] + arm[:, ends[:, 1]])], axis=1)
                gap = np.linalg.norm(u + np.cross(np.broadcast_to(w, arm.shape), arm) - v, axis=2)
                size = size + np.linalg.norm(u, axis=2) + np.linalg.norm(w, axis=2) * np.linalg.norm(arm, axis=2)
            else:
                normal = np.array([model.set_normal[int(s)] for s in model.facet_set[pick]])[:, None, :]
                gap = np.abs(np.sum(normal * v, axis=2)) + model.facet_tilt[pick][:, None] * size
                size = np.sum(np.abs(normal) * np.abs(v), axis=2)
            parts.append(2.0 * model.ext_area[pick] * np.max(gap + 4.0 * TAU_EQ * size, axis=1))
        return _total(_joined(parts))

    def defect(self):
        """rho_defect of interface 19.6.2: every admissible stress whose mean part is at most TOL_STRESS_CAP S_ref carries at
        most value (1 + rho_defect), whatever this field leaves open."""
        cap = TOLERANCES["TOL_STRESS_CAP"] * self.reference(self.value)
        spent = self.dissipation + self.w0_abs + (abs(self.value) * self.w1_abs if self.query.is_ray else 0.0)
        open_power = (cap * self.unsaid + 4.0 * cap * self.open_boundary() + self.charge
                      + 2.0 * TAU_EQ * self.model.shape_max * spent)
        return 2.0 * open_power / (self.work * abs(self.value))

    def speed_ratio(self):
        """speed_ratio of interface 17.7: the fastest point, from above, against the speed at which the load works."""
        speed = max(2.0 * float(np.max(np.linalg.norm(self.field, axis=2))),
                    float(np.max(np.linalg.norm(self.footing[:, :3], axis=1), initial=0.0)),
                    self.model.l_ref * float(np.max(np.linalg.norm(self.footing[:, 3:], axis=1), initial=0.0)))
        return reference_force(self.model, self.query) * speed / self.w1 if self.query.is_ray else speed / self.query.motion


def _joined(parts):
    return np.concatenate([np.asarray(part, dtype=float).reshape(-1) for part in parts])


def work_rate(model, field, footing, body, traction, load):
    """A work rate of interface 10, the sum of the absolute values of its element, facet and footing terms (the W_scale of
    17.4 step 5), and that of all its elementary products (W_abs of 19.6.2). No plain sum has more than 32 products."""
    weights = volume_weights()
    parts = [np.einsum("ec,ec->e", body, np.einsum("a,eac->ec", weights, field)) * model.volume]
    sizes = [np.einsum("ec,ec->e", np.abs(body), np.einsum("a,eac->ec", np.abs(weights), np.abs(field))) * model.volume]
    pick = np.nonzero(model.facet_kind == "traction")[0]
    if len(pick):
        e, f = model.ext[pick, 0], model.ext[pick, 1]
        facet_field, table = field[e[:, None], np.array(FACET_NODES)[f]], facet_work_table()
        nodal = np.einsum("fic,ij->fjc", traction[pick], table)
        nodal_size = np.einsum("fic,ij->fjc", np.abs(traction[pick]), np.abs(table))
        parts.append(model.ext_area[pick] * np.einsum("fjc,fjc->f", nodal, facet_field))
        sizes.append(model.ext_area[pick] * np.einsum("fjc,fjc->f", nodal_size, np.abs(facet_field)))
    if load is not None:
        parts.append(load * footing)
        sizes.append(np.abs(load * footing))
    return _total(_joined(parts)), _total(np.abs(_joined(parts))), _total(_joined(sizes))


# ---------------------------------------------------------------------------------------------
# Reference magnitudes, and what a Lower field leaves open (interface 17.7 and 19.6.3)
# ---------------------------------------------------------------------------------------------

def _reference_stress(model, query, value, sigma=None, resultant=None):
    """S_ref of interface 17.7. A ray enters by F0 + value F1, a Lower support query by the resultant of its field, and any
    support query by its value over the prescribed motion; a support value is a power, so no other term holds it."""
    load = abs(value) if query.is_ray else 0.0
    terms = [float(np.max(model.region_k)), float(np.max(np.abs(model.t0), initial=0.0)),
             load * float(np.max(np.abs(model.t1), initial=0.0)),
             model.l_ref * float(np.max(np.linalg.norm(model.region_b0, axis=1)
                                        + (load * np.linalg.norm(model.region_b1, axis=1) if query.is_ray else 0.0)))]
    if sigma is not None:
        terms.append(float(np.max(np.abs(sigma), initial=0.0)))
    if model.n_footings:
        force = query.f0 + value * query.f1 if query.is_ray else (np.zeros((model.n_footings, 6)) if resultant is None else resultant)
        terms += [float(np.max(np.linalg.norm(force[:, :3], axis=1) / model.footing_area)),
                  float(np.max(np.linalg.norm(force[:, 3:], axis=1) / model.footing_area)) / model.l_ref]
    if not query.is_ray:
        reach = np.linalg.norm(query.direction[:, :3], axis=1) + model.l_ref * np.linalg.norm(query.direction[:, 3:], axis=1)
        terms.append(abs(value) / float(model.footing_area @ reach))
    return float(np.max(terms))


def reference_force(model, query):
    """F_ref of interface 19.6.3: the total size of the reference load, moments over L_ref."""
    parts = [model.volume * np.linalg.norm(model.b1, axis=1), model.ext_area / 3.0 * np.sum(np.linalg.norm(model.t1, axis=2), axis=1),
             np.linalg.norm(query.f1[:, :3], axis=1), np.linalg.norm(query.f1[:, 3:], axis=1) / model.l_ref]
    return _total(_joined(parts))


class LowerMeasure:
    """What the rows of a Lower field leave open, by the two evaluations of interface 19.6.3.

    ``choose`` decides on the projected field which evaluation counts, and corrects the field when even the second one is
    above the limit; ``final`` evaluates the final field in that form. Scales, divisors m_i and kappa_eq are those of the
    candidate throughout, as 19.6.3 allows, so ``s_ref`` is never below the candidate's. ``move_bound`` is eps."""

    def __init__(self, system, conditioning, s_ref):
        self.system, self.conditioning, self.s_ref = system, conditioning, s_ref
        model, query = system.model, system.query
        self.tilted_area = _total(model.ext_area * model.facet_tilt)
        self.force = reference_force(model, query)
        self.route, self.steps, self.omega = "double", 0, 0.0
        if not query.is_ray:
            # c_bar_j = sum_c |d_c| a_bar_cj, and s_j the largest s_cj, over the footing rows.
            bar, size = system.resultant_bar, system.resultant_size
            self.reach = np.abs(query.direction.reshape(-1)) @ bar
            shape = np.zeros(system.n)
            np.maximum.at(shape, bar.indices, size.data / bar.data)
            self.reach_size = shape * self.reach

    def _numbers(self, x, opening, inside):
        """(|eta|_2, load_defect) from what an evaluation leaves open in every row, and in the rows of the reduced system."""
        system, model, query, t = self.system, self.system.model, self.system.query, TOLERANCES
        value, reduced = system.value(x), self.conditioning
        s_ref = max(self.s_ref, _reference_stress(model, query, value, system.sigma(x), system.resultants(x)))
        force = _total(system.power * opening) + 6.0 * s_ref * self.tilted_area
        if query.is_ray:
            load = 2.0 * t["TOL_SPEED_CAP"] * force / (self.force * abs(value))
        else:
            load = (2.0 * t["TOL_SPEED_CAP"] * force * query.motion + TAU_EQ * float(self.reach_size @ np.abs(x))) / abs(value)
        eta = float(np.linalg.norm(inside[reduced.rows] / reduced.row_max)) if reduced.n_rows else 0.0
        return eta, load

    def first(self, x):
        """The first evaluation: residuals in doubles, and tau_eq of every product for their rounding."""
        system = self.system
        rounding, residual = TAU_EQ * system.allowance(x), np.abs(system.residual(x))
        inside = np.maximum(residual, np.abs(system.residual(x, system.enforced)))
        return self._numbers(x, residual + rounding, inside + rounding) + (None,)

    def second(self, x):
        """The second evaluation: the residuals of the exact rows, in double-double arithmetic, as its third number."""
        system = self.system
        residual = system.double_double(x)
        opening = 1.001 * np.abs(residual) + TOLERANCES["TOL_DD_ROUNDING_FACTOR"] * UNIT_ROUNDOFF ** 2 * system.allowance(x)
        return self._numbers(x, opening, opening) + (residual,)

    def _largest(self, numbers):
        """The larger of 2 kappa_eq |eta|_2 and load_defect, which decides; NaN counts as infinite."""
        largest = max(2.0 * self.conditioning.kappa * numbers[0], numbers[1])
        return largest if numbers[0] >= 0.0 and numbers[1] >= 0.0 else math.inf

    def choose(self, x):
        """Steps 1 to 3 of the order of 19.6.3 on the projected field. Returns the field, corrected where that helped."""
        limit, numbers = TOLERANCES["TOL_FLOOR_MAX"], self.first(x)
        self.decided = numbers
        if self._largest(numbers) > limit:
            self.route, numbers = "double_double", self.second(x)
            while self._largest(numbers) > limit and self.steps < CORRECTIONS_MAX:
                trial = x.copy()
                trial[self.conditioning.cols] -= _correction(self.conditioning, numbers[2][self.conditioning.rows])
                after = self.second(trial)
                if not self._largest(after) < self._largest(numbers):
                    break
                x, numbers, self.steps = trial, after, self.steps + 1
        self.eta, self.load_defect = numbers[:2]
        return x

    def final(self, x):
        """Step 4 of that order: the same form on the final field; the second one replaces a first that now exceeds."""
        numbers = self.first(x) if self.route == "double" else self.second(x)
        if self.route == "double":
            self.decided = numbers
            if self._largest(numbers) > TOLERANCES["TOL_FLOOR_MAX"]:
                self.route, numbers = "double_double", self.second(x)
        self.eta, self.load_defect = numbers[:2]

    @property
    def move_bound(self):
        return 2.0 * self.conditioning.kappa * max(self.eta, self.omega)

    def rank_is_exact_enough(self):
        """The coefficient condition of 19.6.3: 4 kappa_eq (C_A + |Z^T a_lambda|_2) <= 1."""
        screen = self.conditioning.screen
        return 4.0 * self.conditioning.kappa * (screen.coefficient_error + screen.skipped_load) <= 1.0

    def defect(self, x, value, candidate):
        """rho_defect of a Lower (interface 19.6.3), with the value scale that was kept, the candidate's."""
        if self.system.query.is_ray:
            return max(self.move_bound * max(1.0, abs(candidate) / abs(value)), self.load_defect)
        s_ref = max(self.s_ref, _reference_stress(self.system.model, self.system.query, value, self.system.sigma(x), self.system.resultants(x)))
        moved = self.move_bound * s_ref * float(np.linalg.norm(self.reach)) + TAU_EQ * float(self.reach_size @ np.abs(x))
        return max(moved / abs(value), self.load_defect)

    def report(self):
        """The ``move_bound`` of the method report (interface 15.9)."""
        return {"route": self.route, "eta": float(self.eta), "eta_double": float(self.decided[0]),
                "load_defect_double": float(self.decided[1]), "refinement_steps": int(self.steps)}


# ---------------------------------------------------------------------------------------------
# The certificate procedure
# ---------------------------------------------------------------------------------------------

class Outcome:
    """What one run of the checker gives.

    ``check`` gives a certificate in the frozen format with its method report, or, when the checker cannot prove a
    conditioning bound or lacks the capacity, a ``refusal`` record and no certificate. ``final_check`` gives a
    verdict only: ``passed`` is True or False, an estimate certificate carries the code when it is False, and there
    is never a certified bound.
    """

    def __init__(self, certificate, method, report, fields=None, passed=None, refusal=None):
        self.certificate, self.method, self.report, self.fields = certificate, method, report, fields or {}
        self.passed, self.refusal = passed, refusal

    @property
    def certified(self):
        return self.certificate is not None and self.certificate["classification"] == "certified_bound"

    @property
    def reasons(self):
        return [] if self.certificate is None else list(self.certificate["reasons"])


def certificate_hash(certificate):
    """certificate_sha256 of interface 15.9: the 15.1 hash of the whole certificate document, with no arrays."""
    return document_hash(certificate, {}, "certificate_sha256")


def interior_array_names(bound, formulation):
    if bound == "lower":
        return ["interior_sigma"]
    return sorted(["interior_element_velocity" if formulation == JUMP_ID else "interior_velocity", "interior_footing_velocity"])


def interior_field_sha256(bound, formulation, arrays):
    """Identity of the interior field (interface 15.9): the 15.1 hash of {} with the bound's interior arrays."""
    return document_hash({}, {name: arrays[name] for name in interior_array_names(bound, formulation)}, None)


def apex_zero_sha256(arrays):
    """Identity of Z in a method report (amendment 2, 19.2.1 item 12): the 15.1 hash of {} with the array apex_zero."""
    return document_hash({}, {"apex_zero": arrays["apex_zero"]}, None)


def apex_zero_forced(model, system, arrays):
    """The diagnostic z_forced of interface 19.2.1 item 11: ``absent`` without a dual, ``proved`` when this checker
    verified the attached dual with its own operators, ``unproved`` otherwise. Never a gate.

    The dual claims a one-step facial reduction: each y_z strictly inside the dual cone of its condition's cone, and
    M^T y = A^T lambda with lambda^T g = 0, A x = g the step-2 rows without Z and M the map from x to the stacked
    arguments of Z. Dual cones, by the pairings sigma^T d and t . c: for the flow cone theta >= 3 sqrt(2) alpha |e|,
    alpha I1(y) > sqrt(J2(y)); for the jump cone o >= tau |c_t|, tau (t . n) > |t - (t . n) n|."""
    if "apex_zero_dual" not in arrays:
        return "absent"
    dual = np.asarray(arrays["apex_zero_dual"], dtype=float)
    try:
        stacked = []
        for (kind, index), y in zip(system.apex, dual):
            if kind == 0:
                alpha = float(model.alpha[index // 4])
                if not float(principal_yield(y, 0.0, -alpha)) < 0.0:      # sqrt(J2) - alpha I1 < 0
                    return "unproved"
                stacked.append(y)
            else:
                f = index // 6
                e1, f1 = model.int_minus[f]
                normal = model.normal[e1, f1]
                alpha = float(model.alpha[e1])
                tau = 3.0 * alpha / math.sqrt(1.0 - 12.0 * alpha ** 2)
                t_n = float(y[:3] @ normal)
                if not tau * t_n > float(np.linalg.norm(y[:3] - t_n * normal)):
                    return "unproved"
                stacked.append(y[:3])
        r, c, v, count = system.apex_row_operator(system.apex)
        m_map = sp.coo_matrix((v, (r, c)), shape=(count, system.n)).tocsr()
        target = m_map.T @ np.concatenate(stacked)
        size = float(np.linalg.norm(target))
        if size == 0.0:
            return "proved"
        keep = np.nonzero(system.kinds != "apex")[0]
        a_rows, g = system.matrix[keep].tocsr(), system.rhs[keep]
        if a_rows.shape[0] == 0:
            return "unproved"
        lam = spla.lsmr(a_rows.T.tocsr(), target, atol=1e-15, btol=1e-15, conlim=1e14, maxiter=20 * max(a_rows.shape))[0]
        residual = float(np.linalg.norm(a_rows.T @ lam - target)) / size
        offset = abs(float(lam @ g))
        if residual <= TOLERANCES["TOL_FEAS_OK"] and \
                offset <= TOLERANCES["TOL_FEAS_OK"] * float(np.linalg.norm(lam)) * max(float(np.linalg.norm(g)), 1e-300):
            return "proved"
    except (ValueError, ArithmeticError, MemoryError, RuntimeError):
        pass
    return "unproved"


def method_report(certificate, item, interior, arrays, z_forced=None, measure=None):
    """The method report of interface 15.9 for one certificate: how kappa_eq was proved, which rows were skipped
    and by what proof, which evaluation gave the move bound of a Lower, which interior field repaired the bound, and the
    declared apex face (amendment 2). Bound to the certificate by its hash."""
    sha = interior_field_sha256(certificate["bound"], certificate["formulation"], arrays) if interior == "result" else None
    face = None
    if certificate["bound"] == "upper" and "apex_zero" in arrays:
        face = {"count": int(len(arrays["apex_zero"])), "sha256": apex_zero_sha256(arrays),
                "z_forced": z_forced if z_forced in Z_FORCED else ("absent" if "apex_zero_dual" not in arrays else "unproved")}
    return {
        "format": FORMAT_METHOD, "format_version": FORMAT_VERSION,
        "problem_sha256": certificate["problem_sha256"], "result_sha256": certificate["result_sha256"],
        "certificate_sha256": certificate_hash(certificate), "query_id": certificate["query_id"],
        "bound": certificate["bound"], "formulation": certificate["formulation"], "checker": dict(certificate["checker"]),
        "kappa": {"method": item.method, "sigma_max_upper": float(item.sigma_max_upper), "sigma_min_lower": float(item.sigma_min_lower),
                  "kappa_upper": float(item.kappa), "perturbation_bound": float(item.perturbation),
                  "residual": None if item.residual is None else float(item.residual),
                  "completeness": None if item.completeness is None else dict(item.completeness)},
        "dependent_rows": {"n_rows": int(item.total_rows), "n_unknowns": int(item.total_unknowns), "rank": int(item.rank),
                           "proofs": [dict(proof) for proof in item.proofs],
                           "consistency": None if item.screen is None or item.screen.consistency is None else dict(item.screen.consistency)},
        "rows_skipped": int(item.rows_skipped),
        "interior_field": {"source": interior, "sha256": sha},
        "apex_zero": face,
        "move_bound": None if certificate["checks"]["move_bound"] is None else measure.report(),
        "tolerances": dict(TOLERANCES),
    }


def method_failures(certificate, method, result_arrays=None):
    """Why a method report does not support its certificate (interface 15.9). Empty means it does.

    This is the checker's own reading of the frozen rules; the test file holds it against the contract's validator.
    """
    try:
        return _method_failures(certificate, method, result_arrays)
    except MALFORMED:
        return ["method_malformed"]


def _method_failures(certificate, method, result_arrays):
    keys = {"format", "format_version", "problem_sha256", "result_sha256", "certificate_sha256", "query_id", "bound",
            "formulation", "checker", "kappa", "dependent_rows", "rows_skipped", "interior_field", "apex_zero",
            "move_bound", "tolerances"}
    if not isinstance(method, dict) or method.get("format") != FORMAT_METHOD or method.get("format_version") != FORMAT_VERSION:
        return ["method_report_missing"]
    if set(method) != keys:
        return ["method_keys"]
    failures = []
    if method["certificate_sha256"] != certificate_hash(certificate):
        failures.append("method_certificate_hash")
    if any(method[key] != certificate.get(key) for key in ("problem_sha256", "result_sha256", "query_id", "bound", "formulation", "checker")):
        failures.append("method_identity")
    if method["tolerances"] != TOLERANCES:
        failures.append("tolerances")

    def count(value, minimum=0):
        return _integer(value, minimum=minimum)

    def sizes(item, names):
        """A dict with exactly these keys, each a non-negative number."""
        return isinstance(item, dict) and set(item) == set(names) and all(_number(v) and v >= 0.0 for v in item.values())

    kappa, rows, interior = method["kappa"], method["dependent_rows"], method["interior_field"]
    kappa_keys = {"method", "sigma_max_upper", "sigma_min_lower", "kappa_upper", "perturbation_bound", "residual", "completeness"}
    if not isinstance(kappa, dict) or set(kappa) != kappa_keys or kappa["method"] not in KAPPA_SVD_METHODS + KAPPA_EIGEN_METHODS \
            or not all(_number(kappa[key]) for key in ("sigma_max_upper", "sigma_min_lower", "kappa_upper", "perturbation_bound")):
        return failures + ["method_kappa"]
    eigen = kappa["method"] in KAPPA_EIGEN_METHODS
    if not (kappa["sigma_min_lower"] > 0.0 and kappa["perturbation_bound"] >= 0.0 and kappa["sigma_max_upper"] >= kappa["sigma_min_lower"]):
        return failures + ["method_kappa"]
    if eigen and not (_number(kappa["residual"]) and kappa["residual"] >= 0.0):
        return failures + ["method_kappa"]
    if not eigen and not (kappa["residual"] is None and kappa["completeness"] is None):
        failures.append("method_kappa")
    if not kappa["kappa_upper"] >= kappa["sigma_max_upper"] / kappa["sigma_min_lower"]:
        failures.append("method_kappa_not_proved")
    # sigma_min_lower is what a computed value leaves after its error bound; a bound no smaller than that resolved nothing.
    if not kappa["perturbation_bound"] < kappa["sigma_min_lower"] ** (2 if eigen else 1):
        failures.append("method_kappa_not_proved")
    if certificate["checks"].get("kappa_eq") != kappa["kappa_upper"]:
        failures.append("method_kappa_mismatch")

    # Amendment 6 (19.6.3): which evaluation gave the move bound, and that both numbers of the first one say so.
    checks, how, t = certificate["checks"], method["move_bound"], TOLERANCES
    if how is None or checks.get("move_bound") is None:
        good = how is None and checks.get("move_bound") is None
    else:
        good = (isinstance(how, dict) and how.get("route") in ETA_ROUTES and count(how.get("refinement_steps"))
                and sizes({key: how[key] for key in how if key != "route"}, ("eta", "eta_double", "load_defect_double", "refinement_steps"))
                and _number(checks.get("omega_eq")))
        if good:
            twice = 2.0 * kappa["kappa_upper"]
            exceeded = max(twice * how["eta_double"], how["load_defect_double"]) > t["TOL_FLOOR_MAX"]
            good = (math.isclose(checks["move_bound"], twice * max(how["eta"], checks["omega_eq"]), rel_tol=1e-9, abs_tol=1e-300)
                    and exceeded == (how["route"] == "double_double"))
            if good and how["route"] == "double":
                good = (how["refinement_steps"] == 0 and how["eta"] == how["eta_double"]
                        and how["load_defect_double"] == checks.get("load_defect"))
    if not good:
        failures.append("method_move_bound")

    if not isinstance(rows, dict) or set(rows) != {"n_rows", "n_unknowns", "rank", "proofs", "consistency"} or not isinstance(rows["proofs"], list) \
            or not all(count(rows[key]) for key in ("n_rows", "n_unknowns", "rank")):
        return failures + ["method_dependent_rows"]
    threshold = TOLERANCES["TOL_RANK"] * kappa["sigma_max_upper"]
    proved = 0
    for proof in rows["proofs"]:
        if not isinstance(proof, dict) or set(proof) != {"route", "count", "residual_bound"} or proof["route"] not in DEPENDENT_ROUTES \
                or not count(proof["count"], 1):
            return failures + ["method_dependent_rows"]
        bound = proof["residual_bound"]
        if proof["route"] == "shape_forced_zeros":
            good = bound is None
        else:
            good = _number(bound) and 0.0 <= bound <= threshold
            if good and proof["route"] == "dense_svd_blocks":
                good = kappa["sigma_min_lower"] > threshold + bound        # the kept values are separated from the skipped ones
        if not good:
            failures.append("method_dependent_rows")
        proved += proof["count"]
    # Amendment 6 (19.6.3): a Lower that skips a combination by a numerical proof shows that it looks like 0 = 0.
    shown, numerical = rows["consistency"], any(proof["route"] != "shape_forced_zeros" for proof in rows["proofs"])
    if shown is None or not (method["bound"] == "lower" and numerical):
        good = shown is None and not (method["bound"] == "lower" and numerical)
    else:
        good = (sizes(shown, ("stress", "coefficient_error", "identity_ratio", "reference_load", "dead_load"))
                and shown["stress"] <= min(shown["coefficient_error"], threshold) and shown["identity_ratio"] <= 1.0
                and max(shown["reference_load"], shown["dead_load"]) <= t["TOL_LOAD_BALANCE"]
                # the coefficient condition of 19.6.3; a Lower that misses it is an estimate whose report may show it
                and (certificate.get("classification") != "certified_bound"
                     or 4.0 * kappa["kappa_upper"] * shown["coefficient_error"] <= 1.0))
    if not good:
        failures.append("method_consistency")
    if not count(method["rows_skipped"]) or method["rows_skipped"] != proved or rows["rank"] != rows["n_rows"] - proved:
        failures.append("method_rows_skipped")          # a row skipped without a proof
    if rows["rank"] > rows["n_unknowns"]:
        failures.append("method_dependent_rows")
    if eigen:
        complete = kappa["completeness"]
        if not isinstance(complete, dict) or set(complete) != {"route", "shift", "count_below"} \
                or complete["route"] not in ("full_spectrum", "inertia") or not _number(complete["shift"]) or not count(complete["count_below"]):
            failures.append("method_kappa_completeness")
        else:
            zeros = proved if kappa["method"] == "eigen_normal_rows" else rows["n_unknowns"] - rows["rank"]
            if complete["count_below"] != zeros or not complete["shift"] > kappa["residual"]:
                failures.append("method_kappa_completeness")
            elif not kappa["sigma_min_lower"] ** 2 <= complete["shift"] - kappa["residual"]:
                failures.append("method_kappa_not_proved")

    repair = certificate["checks"].get("repair_mu")
    if not isinstance(interior, dict) or set(interior) != {"source", "sha256"} or interior["source"] not in INTERIOR_SOURCES:
        return failures + ["method_interior"]
    if interior["source"] == "none":
        good = interior["sha256"] is None and repair in (None, 0, 0.0)
    elif interior["source"] == "zero":
        good = interior["sha256"] is None and method["bound"] == "lower"
    else:
        sha = interior["sha256"]
        good = _sha(sha)
        if good and result_arrays is not None:
            names = interior_array_names(method["bound"], method["formulation"])
            good = all(name in result_arrays for name in names) and \
                sha == interior_field_sha256(method["bound"], method["formulation"], result_arrays)
    if not good:
        failures.append("method_interior")

    # Amendment 2 (19.2.1 items 6 and 12): the declared apex face, its identity, rho_apex exactly with a face.
    face, certified = method["apex_zero"], certificate.get("classification") == "certified_bound"
    rho_apex = certificate["checks"].get("rho_apex")
    if face is None:
        good = rho_apex is None and (result_arrays is None or "apex_zero" not in result_arrays)
    else:
        good = (isinstance(face, dict) and set(face) == {"count", "sha256", "z_forced"} and method["bound"] == "upper"
                and count(face["count"], 1) and _sha(face["sha256"]) and face["z_forced"] in Z_FORCED
                and (not certified or _number(rho_apex)))
        if good and result_arrays is not None:
            good = ("apex_zero" in result_arrays and face["count"] == len(result_arrays["apex_zero"])
                    and face["sha256"] == apex_zero_sha256(result_arrays)
                    and (face["z_forced"] == "absent") == ("apex_zero_dual" not in result_arrays))
    if not good:
        failures.append("method_apex_zero")
    return failures


def method_needs_result_arrays(method):
    """Amendment 2, m1: a report naming result arrays (a ``result`` interior field, or a face Z) is checked against
    them, so its certificate counts for a gate only when they are supplied and hash to the result."""
    return method["interior_field"].get("source") == "result" or method.get("apex_zero") is not None


def refusal_record(problem, result, kind, stage, detail, resources, exceeded=None):
    """The refusal of interface 15.8, written instead of a certificate. It carries no value and no classification.

    ``budget`` (amendment 2, m4) is the budget declared before the run, with the one a capacity refusal exceeded."""
    _require(kind in REFUSAL_KINDS and stage in REFUSAL_STAGES and isinstance(detail, str) and detail, "refusal_record")
    if kind == "capacity":
        exceeded = exceeded or "memory"
        _require(exceeded in BUDGET_EXCEEDED, "refusal_record", repr(exceeded))
    else:
        exceeded = None
    own = isinstance(result.get("producer"), dict) and result["producer"].get("name") in (CHECKER_NAME, PROCEDURE_DEMO_CHECKER)
    return {
        "format": FORMAT_REFUSAL, "format_version": FORMAT_VERSION, "problem_sha256": problem["problem_sha256"],
        "result_sha256": result["result_sha256"], "query_id": result["query_id"], "bound": result["bound"],
        "formulation": result["formulation"], "kind": kind, "stage": stage, "detail": detail,
        "resources": {key: int(resources[key]) for key in ("n_rows", "n_unknowns", "nnz")},
        "budget": {"memory_bytes": BUDGET["memory_bytes"], "wall_s": BUDGET["wall_s"], "exceeded": exceeded},
        "checker": {"name": PROCEDURE_DEMO_CHECKER if own else CHECKER_NAME, "version": CHECKER_VERSION},
        "tolerances": dict(TOLERANCES),
    }


def _clean(value):
    if value is None:
        return None
    value = float(value)
    return value if math.isfinite(value) else None


class _Run:
    """State shared by the Lower and Upper procedures: identity, checks, reasons."""

    def __init__(self, problem, result, model, bound, requested_claim, options):
        self.problem, self.result, self.model, self.bound = problem, result, model, bound
        self.requested_claim, self.options = requested_claim, options
        self.checks = {key: None for key in CHECK_KEYS}
        self.checks["tau_eq"] = TAU_EQ
        self.report = {"checker": CHECKER_NAME, "kappa_method": None}
        self.value_certified = None
        self.fields = {}
        self.final_only = False
        self.item, self.interior, self.interior_candidate, self.result_arrays = None, "none", "none", {}
        self.apex, self.z_forced, self.measure = None, None, None
        self.resources = {"n_rows": 0, "n_unknowns": 0, "nnz": 0}              # of the rows, once they are built

    def passed(self):
        """A final check that found nothing: a verdict, with no certificate."""
        self.report["interior_field"] = self.interior
        return Outcome(None, None, self.report, self.fields, passed=True)

    def stop(self, code):
        _require(code in REASON_CODES, "reason_code", code)
        return self.finish([code])

    def finish(self, reasons):
        model, result, checks = self.model, self.result, self.checks
        candidate = result.get("value")
        certified = not reasons
        _require(not (certified and self.final_only), "checker_internal", "a final check never certifies")
        claim = "box_stated"
        if model is not None and not model.degenerate:
            claim = supported_domain_claim(model, self.bound)
            if certified and self.requested_claim is not None and self.requested_claim != claim:
                reasons, certified = ["unsupported_domain_claim"], False
        floor = None
        if certified:
            floor = relative_floor(checks) * abs(self.value_certified)
        # A producer that is this checker's own code cannot be certified by it for a gate.
        own = isinstance(result.get("producer"), dict) and result["producer"].get("name") in (CHECKER_NAME, PROCEDURE_DEMO_CHECKER)
        name = PROCEDURE_DEMO_CHECKER if own else CHECKER_NAME
        document = {
            "format": FORMAT_CERTIFICATE, "format_version": FORMAT_VERSION,
            "problem_sha256": self.problem.get("problem_sha256"), "result_sha256": result.get("result_sha256"),
            "query_id": result.get("query_id"), "bound": result.get("bound"), "formulation": result.get("formulation"),
            "classification": "certified_bound" if certified else "estimate", "reasons": list(reasons),
            "value_candidate": candidate if _number(candidate) else None,
            "value_certified": _clean(self.value_certified) if certified else None, "floor": _clean(floor),
            "domain_claim": claim,
            "criteria": sorted({region.get("criterion") for region in self.problem.get("regions", [])}),
            "flow_rule": "associated",
            "interface_laws": sorted({item.get("interface_law") for item in self.problem.get("footings", [])}),
            "checks": {key: _clean(checks[key]) for key in CHECK_KEYS},
            "checker": {"name": name, "version": CHECKER_VERSION},
            "tolerances": dict(TOLERANCES),
        }
        # A method report exists as soon as a conditioning bound was proved; an estimate that stopped earlier has none.
        self.report["interior_field"] = self.interior
        method = None
        if self.item is not None and document["checks"]["kappa_eq"] == self.item.kappa:
            method = method_report(document, self.item, self.interior, self.result_arrays, self.z_forced, self.measure)
        failures = certificate_form_failures(document, self.report.get("query_form"))
        if method is not None or certified:
            failures += method_failures(document, method, self.result_arrays)
        if failures:
            raise CapacityRefusal({"kind": "conditioning", "stage": "procedure",
                                   "detail": f"the finished record contradicts itself: {', '.join(failures)}"}, self.resources)
        return Outcome(document, method, self.report, self.fields, passed=False if self.final_only else None)

    def value_reason(self, final):
        """The rule of interface 17.7 that a certificate speaks about the submitted field: a reason code when the final value
        differs from the candidate's by more than the projection and the repair explain, or None."""
        value, move, repair = float(self.result["value"]), self.checks["projection_move"], self.checks["repair_mu"]
        self.report["value_change"] = abs(final - value) / abs(value)
        if value_explained(value, final, move, repair):
            return None
        return "repair_too_large" if repair > 0.0 else "projection_move_too_large"

    def built(self, system):
        """The rows exist: from here on a refusal states their size."""
        self.resources = {"n_rows": int(system.matrix.shape[0]), "n_unknowns": int(system.n), "nnz": int(system.matrix.nnz)}
        return system

    def conditioning(self, system, scale, zero, screen=None):
        self.item = None                    # a proof for other scales no longer stands behind this run
        item = _conditioning(system, scale, zero, self.options, screen)
        self.item, self.resources = item, _resources(item)
        self.checks["kappa_eq"] = item.kappa
        self.report.update(kappa_method=item.method, kappa_route=item.text, kappa_estimate=item.estimate, rank=item.rank,
                           rows_with_entries=item.n_rows, unknowns_in_rows=item.n_cols, rows=int(system.matrix.shape[0]),
                           unknowns=int(system.n), literal_zeros=int(zero.sum()), ritz_residual=item.ritz_residual,
                           rows_skipped=item.rows_skipped)
        return item

    def recheck_equalities(self, system, x, scale, zero, conditioning):
        """Interface 17.3 step 6 and 17.4 step 7, the part both bounds share. Returns a reason code or None."""
        self.checks.update(move_bound=None, load_defect=None, rho_defect=None)      # they belong to an earlier field
        if np.any(x[zero] != 0.0):
            return "literal_zero_violated"
        omega, kappa = system.omega(x, scale), conditioning.kappa
        self.checks.update(omega_eq=omega, kappa_eq=kappa)
        if not omega <= TAU_EQ:
            return "equality_residual_above_floor"
        if not kappa <= TOLERANCES["TOL_KAPPA_CAP"] or not kappa * omega <= TOLERANCES["TOL_FLOOR_MAX"]:
            return "equality_ill_conditioned"
        return None

    def record_measure(self, measure, omega):
        """The two numbers of a Lower field with its omega. A number that is not finite is not recorded."""
        measure.omega, self.measure = omega, measure
        numbers = (measure.move_bound, measure.load_defect) + tuple(measure.decided[:2])
        known = all(_number(value) for value in numbers)
        self.checks.update(omega_eq=omega, move_bound=numbers[0] if known else None, load_defect=numbers[1] if known else None)
        return known


def relative_floor(checks):
    """The floor over |value_certified| (interface 17.5 item 4)."""
    return max(TOLERANCES["FLOOR_MIN_REL"], checks["kappa_eq"] * checks["omega_eq"], checks["rho_defect"])


def value_explained(candidate, certified, move, repair):
    """Interface 17.7: a certified value within TOL_VALUE_MATCH + 100 (projection_move + repair_mu) of the candidate's."""
    return abs(certified - candidate) <= (TOLERANCES["TOL_VALUE_MATCH"] + VALUE_CHANGE_FACTOR * (move + repair)) * abs(candidate)


def certified_check_failures(document, query_form):
    """The numbers a certified_bound must show (interface 17.7), read back from the finished document."""
    checks, t, lower = document["checks"], TOLERANCES, document["bound"] == "lower"
    ray = query_form in ("ray", "fixed_components")
    need = ["omega_eq", "kappa_eq", "tau_eq", "projection_move", "repair_mu", "straightness_max", "rho_defect", "reference_stress"]
    need += ["rho_cone", "move_bound", "load_defect"] if lower else ["rho_flow", "speed_ratio"]
    if not lower and document["formulation"] == JUMP_ID:
        need.append("rho_jump_cone")
    if not lower and ray:
        need.append("work_reference")
    missing = [key for key in need if not _number(checks.get(key))]
    missing += [key for key in ("value_candidate", "value_certified", "floor") if not _number(document[key])]
    if missing:
        return missing
    omega, kappa, defect, value = checks["omega_eq"], checks["kappa_eq"], checks["rho_defect"], document["value_certified"]
    tests = {
        "omega_eq": 0.0 <= omega <= checks["tau_eq"], "tau_eq": checks["tau_eq"] == TAU_EQ,
        "kappa_eq": 1.0 <= kappa <= t["TOL_KAPPA_CAP"] and kappa * omega <= t["TOL_FLOOR_MAX"],
        "projection_move": 0.0 <= checks["projection_move"] <= t["TOL_PROJECTION_MOVE"],
        "repair_mu": 0.0 <= checks["repair_mu"] <= t["TOL_REPAIR_MAX"],
        "straightness_max": 0.0 <= checks["straightness_max"] <= t["TOL_GEOM_STRAIGHT"],
        "value_candidate": value_explained(document["value_candidate"], value, checks["projection_move"], checks["repair_mu"]),
        "value_certified": _in_range(value), "reference_stress": checks["reference_stress"] > 0.0 and _in_range(checks["reference_stress"]),
        "rho_defect": 0.0 <= defect <= t["TOL_FLOOR_MAX"],
    }
    if lower:
        move, load = checks["move_bound"], checks["load_defect"]
        tests["move_bound"] = 2.0 * kappa * omega * (1.0 - 1e-9) <= move <= t["TOL_FLOOR_MAX"]
        tests["rho_cone"] = checks["rho_cone"] <= -(t["TOL_CONE_MARGIN"] + 2.0 * move)
        tests["load_defect"] = 0.0 <= load <= defect
        if ray and value != 0.0:
            share = max(1.0, abs(document["value_candidate"] / value))
            tests["rho_defect"] &= math.isclose(defect, max(move * share, load), rel_tol=1e-9, abs_tol=1e-300)
        foreign = ("speed_ratio", "rho_flow", "rho_jump_cone", "work_reference", "rho_apex")
    else:
        tests["speed_ratio"] = checks["speed_ratio"] >= 1.0 - 1e-9
        tests["rho_flow"] = 0.0 <= checks["rho_flow"] <= t["TOL_CONE_MARGIN"]
        if document["formulation"] == JUMP_ID:
            tests["rho_jump_cone"] = 0.0 <= checks["rho_jump_cone"] <= t["TOL_CONE_MARGIN"]
        if checks.get("work_reference") is not None:    # stated whatever the query: never a sign that shows no work
            tests["work_reference"] = _number(checks["work_reference"]) and checks["work_reference"] > 0.0
        if checks.get("rho_apex") is not None:      # amendment 2: the Z arguments within the cone margin (19.2.1 item 9)
            tests["rho_apex"] = _number(checks["rho_apex"]) and 0.0 <= checks["rho_apex"] <= t["TOL_CONE_MARGIN"]
        foreign = ("move_bound", "load_defect", "rho_cone")
    failures = [key for key, passed in tests.items() if not passed] + [key for key in foreign if checks.get(key) is not None]
    if not math.isclose(document["floor"], relative_floor(checks) * abs(value), rel_tol=1e-9, abs_tol=1e-300):
        failures.append("floor")
    return failures


CERTIFICATE_KEYS = {"format", "format_version", "problem_sha256", "result_sha256", "query_id", "bound", "formulation",
                    "classification", "reasons", "value_candidate", "value_certified", "floor", "domain_claim", "criteria",
                    "flow_rule", "interface_laws", "checks", "checker", "tolerances"}
FEASIBILITY_KEYS = {"format", "format_version", "problem_sha256", "query_id", "formulation", "status", "rho_feas", "numerator",
                    "denominator", "n_unknowns", "n_rows", "rank", "nullity", "footing_modes", "method", "witness_result_sha256",
                    "witness_residual", "witness_projection_move", "witness_work_reference", "witness_omega_eq",
                    "witness_rho_defect", "checker", "tolerances"}


def _record_failures(document, kind, keys, bound):
    """The rules every record shares: format, version, exact keys, formulation of the bound, checker and tolerances."""
    if not isinstance(document, dict) or document.get("format") != kind:
        return ["format"]
    if not _integer(document.get("format_version")) or document["format_version"] != FORMAT_VERSION:
        return ["format_version"]
    if set(document) != keys:
        return ["unknown_key" if set(document) - keys else "missing_key"]
    checker = document["checker"]
    if not isinstance(checker, dict) or set(checker) != {"name", "version"} or \
            not all(isinstance(checker[key], str) and checker[key] for key in checker):
        return ["checker_identity"]
    failures = []
    if (checker["name"], checker["version"]) in WITHDRAWN_CHECKERS:
        failures.append("checker_withdrawn")
    elif checker["name"] == CHECKER_NAME and checker["version"] not in VERSIONS_WITH_THESE_RULES:
        failures.append("checker_version")          # a version whose rules this file does not know
    if document["tolerances"] != TOLERANCES:
        failures.append("tolerances")
    if bound not in ("lower", "upper") or document["formulation"] not in ADMITTED[bound]:
        failures.append("formulation_not_admitted")
    return failures


def certificate_form_failures(document, query_form=None):
    """Every rule that a certificate can be tested on by itself (interface 15.6 and 17.7, amendment 6 item H)."""
    try:
        failures = _record_failures(document, FORMAT_CERTIFICATE, CERTIFICATE_KEYS, document["bound"] if isinstance(document, dict)
                                    and "bound" in document else None)
        if failures:
            # An estimate of a formulation that is not admitted says so; it is the one record that may name such an id.
            named = failures == ["formulation_not_admitted"] and document["reasons"] == ["formulation_not_admitted"]
            return [] if named and document["classification"] == "estimate" and document["value_certified"] is None else failures
        reasons, certified = document["reasons"], document["classification"] == "certified_bound"
        tests = {
            "certificate_checks": isinstance(document["checks"], dict) and set(document["checks"]) == set(CHECK_KEYS)
            and all(value is None or _number(value) for value in document["checks"].values()),
            "certificate_flow_rule": document["flow_rule"] == "associated",
            "domain_claim": document["domain_claim"] in DOMAIN_CLAIMS,
            "certificate_classification": certified or document["classification"] == "estimate",
            "certificate_reason": isinstance(reasons, list) and all(code in REASON_CODES for code in reasons) and certified == (not reasons),
            "certificate_value": certified or (document["value_certified"] is None and document["floor"] is None),
            "certificate_lists": all(isinstance(document[key], list) and document[key] == sorted(set(document[key]))
                                     for key in ("criteria", "interface_laws")),
            "certificate_identity": not certified or (_sha(document["problem_sha256"]) and _sha(document["result_sha256"])
                                                      and isinstance(document["query_id"], str)),
        }
        failures = [key for key, passed in tests.items() if not passed]
        return failures + (certified_check_failures(document, query_form) if certified and not failures else [])
    except MALFORMED:
        return ["certificate_malformed"]


def witness_accepted(record):
    """Does a feasibility record show a witness that the certificate procedure accepts (interface 11.1 and 19.6.5)?"""
    t, work = TOLERANCES, record["witness_work_reference"]
    limits = {"witness_residual": t["TOL_FEAS_OK"], "witness_projection_move": t["TOL_PROJECTION_MOVE"],
              "witness_omega_eq": TAU_EQ, "witness_rho_defect": t["TOL_FLOOR_MAX"]}
    return (_sha(record["witness_result_sha256"]) and all(_number(record[key]) and 0.0 <= record[key] <= limit for key, limit in limits.items())
            and (work is None or (_number(work) and work >= t["TOL_WORK_MIN"])))


def feasibility_form_failures(record):
    """Every rule that a feasibility record can be tested on by itself (interface 15.5, amendment 6 item H)."""
    try:
        failures = _record_failures(record, FORMAT_FEASIBILITY, FEASIBILITY_KEYS, "upper")
        if failures:
            return failures
        rho, modes = record["rho_feas"], record["footing_modes"]
        numbers = all(_number(record[key]) and record[key] >= 0.0 for key in ("rho_feas", "numerator", "denominator"))
        witness = [record[key] is None for key in ("witness_result_sha256", "witness_residual", "witness_projection_move",
                                                   "witness_omega_eq", "witness_rho_defect")]
        feasible = numbers and rho <= TOLERANCES["TOL_FEAS_OK"] and witness_accepted(record) and (modes is None or modes >= 1)
        tests = {
            "feasibility_status": record["status"] in FEASIBILITY_STATUS,
            "feasibility_number": numbers and record["denominator"] > 0.0,
            "feasibility_ratio": numbers and record["denominator"] > 0.0
            and abs(rho - record["numerator"] / record["denominator"]) <= 1e-12 * max(1.0, rho),
            "feasibility_rank": (record["rank"] is None and record["nullity"] is None and modes is None) if record["rank"] is None
            else _integer(record["rank"]) and record["nullity"] == record["n_unknowns"] - record["rank"]
            and (modes is None or _integer(modes)),
            "feasibility_witness": len(set(witness)) == 1 and (not witness[0] or record["witness_work_reference"] is None),
            "feasibility_verdict": record["status"] != "formulation_feasible" or feasible,
        }
        return [key for key, passed in tests.items() if not passed]
    except (*MALFORMED, ZeroDivisionError):
        return ["feasibility_malformed"]


def result_arrays_failure(record, result, result_arrays):
    """None when ``result`` with ``result_arrays`` is the result the record names, by the 15.1 hash; else a code."""
    if result is None or result_arrays is None:
        return "result_arrays_missing"
    try:
        same = result.get("result_sha256") == record.get("result_sha256") == document_hash(result, result_arrays, "result_sha256")
    except MALFORMED:
        return "malformed_document"
    return None if same else "hash_mismatch"


def problem_failure(record, problem):
    """None when ``problem``, (problem document, problem arrays), is the problem that the record names, by the 15.1 hash, and
    this version would take it; else a code. These are all the tests that ``check`` makes of a problem by itself."""
    try:
        document, arrays = problem
        if document.get("problem_sha256") != record["problem_sha256"] or \
                document_hash(document, arrays, "problem_sha256") != record["problem_sha256"]:
            return "hash_mismatch"
        model = Model(document, arrays)
    except Refusal as error:
        return error.code
    except MALFORMED:
        return "malformed_document"
    if model.degenerate:
        return "degenerate_element"
    return None if model.straight else "curved_element"


def gate_failures(record, query_form="ray", method=None, result_arrays=None, result=None, problem=None):
    """Why a record cannot satisfy a gate (interface 15.6). Empty means it can.

    Only a real checker's certified bound with a valid method report, or its feasible verdict with an accepted witness,
    counts. The record first passes every rule it can be tested on by itself (amendment 6, item H). A report naming result
    arrays (a ``result`` interior field, or a face Z) counts only when the result document and its arrays are supplied,
    hash to the result the certificate binds (15.1), and match the report; supplied arrays are always hash-checked
    (amendment 2, m1). Its domain claim against the problem is the caller's to check: the record does not hold the problem.

    ``problem`` is (problem document, problem arrays). A record of this checker in one of VERSIONS_THAT_NEED_THE_PROBLEM
    counts only with it, and only when this version would take that problem (``problem_failure``); without it the code is
    ``problem_missing``. For any other record it is optional, and tested in the same way when it is supplied."""
    if isinstance(record, dict) and record.get("format") == FORMAT_FEASIBILITY:
        failures = feasibility_form_failures(record)
        if not failures and record["status"] != "formulation_feasible":
            failures = ["feasibility_status"]
    else:
        failures = certificate_form_failures(record, query_form) if query_form in QUERY_KEYS else ["query_form"]
        if not failures and record["classification"] != "certified_bound":
            failures = ["certificate_not_certified"]
    if failures:
        return failures
    if record["checker"]["name"] in (SCHEMA_FIXTURE_CHECKER, PROCEDURE_DEMO_CHECKER):
        return ["checker_reserved"]
    if problem is not None:
        failure = problem_failure(record, problem)
    else:
        own = record["checker"]["name"] == CHECKER_NAME
        failure = "problem_missing" if own and record["checker"]["version"] in VERSIONS_THAT_NEED_THE_PROBLEM else None
    if failure or record["format"] == FORMAT_FEASIBILITY:
        return [failure] if failure else []
    if method is None:
        return ["method_report_missing"]
    failure = None if result_arrays is None else result_arrays_failure(record, result, result_arrays)
    failures = ([failure] if failure else []) + method_failures(record, method, result_arrays)
    if not failures and result_arrays is None and method_needs_result_arrays(method):
        failures = ["result_arrays_missing"]
    return failures


def gate_admissible(record, query_form="ray", method=None, result_arrays=None, result=None, problem=None):
    """Whether a record can satisfy a gate: ``gate_failures`` names the reasons when it cannot."""
    return not gate_failures(record, query_form, method, result_arrays, result, problem)


def _identity(problem, arrays, result, result_arrays):
    """Step 1, the identity part. Returns (reason or None, model, query). A malformed document is refused."""
    try:
        return _identify(problem, arrays, result, result_arrays)
    except Refusal:
        raise
    except MALFORMED as error:
        raise Refusal("malformed_document", repr(error)) from error


def _identify(problem, arrays, result, result_arrays):
    result_format(result, result_arrays)
    bound = result["bound"]
    model = Model(problem, arrays)
    if problem.get("problem_sha256") != document_hash(problem, arrays, "problem_sha256"):
        return "hash_mismatch", model, None
    if result.get("problem_sha256") != problem["problem_sha256"]:
        return "hash_mismatch", model, None
    if result.get("result_sha256") != document_hash(result, result_arrays, "result_sha256"):
        return "hash_mismatch", model, None
    queries = [query for query in problem["queries"] if query.get("id") == result.get("query_id")]
    if len(queries) != 1:
        return "query_mismatch", model, None
    formulation = result.get("formulation")
    if formulation not in ADMITTED[bound]:
        return "formulation_not_admitted", model, None      # interface 8: any other id, prefixed or not
    if formulation == JUMP_ID and np.any(12.0 * model.region_alpha ** 2 >= 1.0):
        return "formulation_not_applicable", model, None
    if model.degenerate:
        return "degenerate_element", model, None
    if not model.straight:
        return "curved_element", model, None
    query = Query(model, queries[0])
    _result_arrays(model, result, result_arrays)
    if result["solver_status"] not in SOLVER_STATUS_WITH_VALUE:
        return "no_candidate", model, query
    return None, model, query


def apex_zero_entries(model, result, arrays):
    """The declared apex face Z of interface 19.2.1 (amendment 2), validated: a list of (kind, index), or None.

    Kind 0 is the flow condition at element vertex (e, i), index 4 e + i, only where alpha_e > 0; kind 1 the jump
    condition at Bernstein coefficient (F, B), index 6 F + B, only in the jump formulation and only where tau > 0, from
    the region of e-. Rows sorted lexicographically and unique, n_Z >= 1. A Lower carrying Z or its dual is
    ``apex_zero_lower``; a result with no field declares no face; every other defect is ``apex_zero_invalid``."""
    face = {"apex_zero", "apex_zero_dual"} & set(arrays)
    if not face:
        return None
    _require(result.get("bound") == "upper", "apex_zero_lower", str(sorted(face)))
    _require("apex_zero" in arrays, "apex_zero_invalid", "a dual without a declared face")
    z = np.asarray(arrays["apex_zero"])
    _require(z.dtype.str == "<i8" and z.ndim == 2 and z.shape[1:] == (2,) and z.shape[0] >= 1, "apex_zero_invalid",
             f"dtype {z.dtype.str}, shape {z.shape}")
    rows = [(int(kind), int(index)) for kind, index in z]
    _require(all(rows[r] < rows[r + 1] for r in range(len(rows) - 1)), "apex_zero_invalid",
             "rows sorted lexicographically and unique")
    n_int = len(model.int_minus)
    for kind, index in rows:
        if kind == 0:
            _require(0 <= index < 4 * model.n_elements, "apex_zero_invalid", f"flow index {index}")
            element = index // 4
        else:
            _require(kind == 1, "apex_zero_invalid", f"kind {kind}")
            _require(result.get("formulation") == JUMP_ID, "apex_zero_invalid", "jump conditions exist in the jump formulation")
            _require(0 <= index < 6 * n_int, "apex_zero_invalid", f"jump index {index}")
            element = int(model.int_minus[index // 6, 0])
        _require(model.alpha[element] > 0.0, "apex_zero_invalid", f"({kind}, {index}): no cone apex where alpha = 0")
    if "apex_zero_dual" in arrays:
        dual = np.asarray(arrays["apex_zero_dual"])
        _require(dual.dtype.str == "<f8" and dual.shape == (len(rows), 6) and bool(np.all(np.isfinite(dual))),
                 "apex_zero_invalid", "apex_zero_dual")
        for (kind, _), row in zip(rows, dual):
            _require(kind == 0 or not np.any(row[3:]), "apex_zero_invalid", "a jump dual has three components")
    return rows


def _result_arrays(model, result, arrays):
    """Interface 15.3: a result holds the arrays of its own bound and formulation, and no others."""
    apex_zero_entries(model, result, arrays)
    arrays = {name: arrays[name] for name in arrays if name not in ("apex_zero", "apex_zero_dual")}
    n_e, n_n, n_f = model.n_elements, model.n_nodes, model.n_footings
    broken = result["formulation"] == JUMP_ID
    velocity, other = ("element_velocity", "velocity") if broken else ("velocity", "element_velocity")
    shape = (n_e, 10, 3) if broken else (n_n, 3)
    lower = {"sigma": (n_e, 4, 6), "resultant": (n_f, 6), "interior_sigma": (n_e, 4, 6), "equilibrium_multiplier": (n_e, 3)}
    upper = {velocity: shape, "footing_velocity": (n_f, 6), f"interior_{velocity}": shape, "interior_footing_velocity": (n_f, 6),
             "strain_rate": (n_e, 4, 6), "dissipation": (n_e, 4)}
    own, foreign = (lower, upper) if result["bound"] == "lower" else (upper, lower)
    wrong = (set(foreign) | {other, f"interior_{other}"}) & set(arrays)
    _require(not wrong, "result_wrong_bound_arrays", str(sorted(wrong)))
    _require(set(arrays) <= set(own), "array_names", str(sorted(set(arrays) - set(own))))
    needed = ("sigma", "resultant") if result["bound"] == "lower" else (velocity, "footing_velocity")
    missing = set(needed) - set(arrays) if result["solver_status"] in SOLVER_STATUS_WITH_VALUE else set()
    _require(not missing, "missing_array", str(sorted(missing)))
    for name in arrays:
        array = np.asarray(arrays[name])
        _require(array.dtype.str == "<f8" and array.shape == own[name] and bool(np.all(np.isfinite(array))), "array_shape", name)
    _require(("interior_sigma" in arrays) == ("interior_value" in result), "result_interior")
    _require("interior_value" not in result or _number(result["interior_value"]), "result_interior", "interior_value")
    _require((f"interior_{velocity}" in arrays) == ("interior_footing_velocity" in arrays), "result_interior")


def _field(arrays, name, shape):
    _require(name in arrays, "missing_array", name)
    array = np.asarray(arrays[name])
    _require(array.dtype.str == "<f8" and array.shape == tuple(shape) and bool(np.all(np.isfinite(array))), "array_shape", name)
    return array.astype(float)


def check(problem, arrays, result, result_arrays, requested_claim=None, **options):
    """Run interface 17.3 or 17.4 on one result. Returns an Outcome whose certificate is in the frozen format.

    ``requested_claim`` names a domain claim the caller wants: one the problem does not support gives an estimate.
    Whenever the checker cannot finish, for want of capacity, of a proof or of trustworthy arithmetic, the Outcome holds a
    refusal record and no certificate (interface 15.8). A malformed document raises ``Refusal`` and gives no record.
    """
    return _run(problem, arrays, result, result_arrays, requested_claim, False, options)


def final_check(problem, arrays, result, result_arrays, **options):
    """The recheck of interface 17.3 step 6 or 17.4 step 7 on the stored field, with no projection and no repair.

    It never certifies. ``passed`` says whether the stored field meets every final condition; when it does not, the
    Outcome carries an estimate with the one code. Where ``check`` would refuse, it raises ``CapacityRefusal``.
    """
    return _run(problem, arrays, result, result_arrays, None, True, options)


def _run(problem, arrays, result, result_arrays, requested_claim, final_only, options):
    _capacity(options)
    reason, model, query = _identity(problem, arrays, result, result_arrays)
    run = _Run(problem, result, model, result["bound"], requested_claim, options)
    run.final_only, run.result_arrays = final_only, result_arrays
    if model is not None and not model.degenerate:
        run.checks["straightness_max"] = model.straightness
    if reason is not None:
        return run.stop(reason)
    run.report["query_form"] = query.form
    procedure = _check_lower if result["bound"] == "lower" else _check_upper
    try:
        # A number that overflows is not trusted and not fatal: no acceptance test passes an infinity or a NaN.
        with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
            return procedure(run, model, query, result, result_arrays, final_only)
    except CapacityRefusal as caught:
        error = caught
    except MemoryError as caught:
        error = CapacityRefusal({"kind": "capacity", "stage": "procedure", "detail": f"out of memory: {caught or 'no detail'}"}, run.resources)
    except (ArithmeticError, RuntimeError, np.linalg.LinAlgError) as caught:
        error = CapacityRefusal({"kind": "conditioning", "stage": "procedure",
                                 "detail": f"the arithmetic broke down: {type(caught).__name__} ({caught})"}, run.resources)
    if final_only:
        raise error
    # Interface 15.8: a refusal instead of a certificate. Not an estimate, and not a missing certificate.
    record = refusal_record(problem, result, error.kind, error.stage, error.detail_text, error.resources, error.exceeded)
    return Outcome(None, None, run.report, refusal=record)


def _check_lower(run, model, query, result, arrays, final_check):
    """Interface 17.3 with amendment 6: 19.6.1 for the ranges, 19.6.3 for the move bound, the load defect and the clearance."""
    t, checks = TOLERANCES, run.checks
    n_e, n_f = model.n_elements, model.n_footings
    sigma, stored = _field(arrays, "sigma", (n_e, 4, 6)), _field(arrays, "resultant", (n_f, 6))
    value = float(result["value"])
    system = run.built(LowerSystem(model, query))
    x = start = system.pack(value, sigma)

    # Step 1: the reference range, then the value and the resultant are those of the stored field.
    resultant = system.resultants(x)
    s_ref = _reference_stress(model, query, value, sigma, resultant)
    run.report["s_ref"] = s_ref
    if not (_in_range(value) and _in_range(s_ref)):
        return run.stop("no_candidate")
    if n_f:
        size = s_ref * model.footing_area[:, None] * np.array([1.0] * 3 + [model.ell] * 3)
        checks["rho_resultant"] = float(np.max(np.abs(resultant - stored) / size))
        if not np.all(np.abs(resultant - stored) <= t["TOL_VALUE_MATCH"] * size):
            return run.stop("value_mismatch")
    if not query.is_ray and not abs(system.value(x) - value) <= t["TOL_VALUE_MATCH"] * abs(value):
        return run.stop("value_mismatch")
    residual = np.abs(system.residual(x))

    def worst(kind, weight=1.0):
        rows = system.kinds == kind
        return float(np.max(residual[rows] * weight)) / s_ref if np.any(rows) else None

    checks.update(rho_div=worst("equilibrium", np.repeat(model.h, 3)), rho_jump=worst("continuity"), rho_bc=worst("boundary"))

    scale = system.scales(s_ref, value)
    zero = literal_zeros(system.enforced, system.rhs)
    conditioning = run.conditioning(system, scale, zero, SkippedRows(system, zero))
    measure = LowerMeasure(system, conditioning, s_ref)

    def cone(vector):
        return principal_yield(system.sigma(vector), model.k[:, None], model.alpha[:, None])

    if final_check:
        checks["projection_move"], checks["repair_mu"] = 0.0, 0.0
    else:
        # Step 2: exact affine projection, and which evaluation measures what it leaves open.
        x, _, run.report["refinement_sweeps"] = project(system, scale, x, zero, conditioning)
        x = measure.choose(x)
        conditioning.release()
        run.record_measure(measure, system.omega(x, scale))
        checks["projection_move"] = system.move(x, start, scale)
        if not checks["projection_move"] <= t["TOL_PROJECTION_MOVE"]:
            return run.stop("projection_move_too_large")
        # Step 3: yield from principal stresses.
        g = cone(x)
        checks["rho_cone"] = float(np.max(g)) / s_ref
        if not checks["rho_cone"] <= t["TOL_CONE_ACCEPT"]:
            return run.stop("cone_violation_too_large")
        # Steps 4 and 5: admissible repair with a strictly admissible field, to twice the clearance of the move bound.
        clearance = (t["TOL_CONE_MARGIN"] + 2.0 * measure.move_bound) * s_ref
        checks["repair_mu"] = 0.0
        if not np.all(g <= -clearance):
            target = 2.0 * clearance
            interior = _lower_interior(run, model, query, system, zero, result, arrays, conditioning)
            if isinstance(interior, str):
                return run.stop(interior)
            g_int = cone(interior)
            if not np.all(g_int <= -max(t["TOL_INTERIOR_MIN"] * s_ref, 2.0 * target)):
                return run.stop("interior_field_invalid")
            need = g > -target
            mu = float(np.max((g[need] + target) / (g[need] - g_int[need])))
            checks["repair_mu"] = mu
            run.interior = run.interior_candidate
            if not mu <= t["TOL_REPAIR_MAX"]:
                return run.stop("repair_too_large")
            x = (1.0 - mu) * x + mu * interior

    # Step 6: the final field, from scratch. The scales, and the kappa_eq proved with them, stay those of the candidate
    # (19.6.3); a stress is compared with the larger of the two reference stresses.
    final_value = system.value(x)
    final_s_ref = _reference_stress(model, query, final_value, system.sigma(x), system.resultants(x))
    if not (_in_range(final_value) and _in_range(final_s_ref)):
        return run.stop("no_candidate")
    checks["reference_stress"] = final_s_ref
    reason = run.recheck_equalities(system, x, scale, zero, conditioning)
    if reason:
        return run.stop(reason)
    measure.final(x)
    if not run.record_measure(measure, checks["omega_eq"]):
        return run.stop("equality_ill_conditioned")
    checks["rho_defect"] = measure.defect(x, final_value, value)
    if not (max(checks["move_bound"], checks["load_defect"], checks["rho_defect"]) <= t["TOL_FLOOR_MAX"] and measure.rank_is_exact_enough()):
        return run.stop("equality_ill_conditioned")
    checks["rho_cone"] = float(np.max(cone(x))) / max(s_ref, final_s_ref)
    if not checks["rho_cone"] <= -(t["TOL_CONE_MARGIN"] + 2.0 * checks["move_bound"]):
        return run.stop("cone_violation_too_large")
    reason = run.value_reason(final_value)
    if reason:
        return run.stop(reason)
    run.value_certified = final_value
    run.fields = {"sigma": system.sigma(x).copy(), "resultant": system.resultants(x)}
    return run.passed() if final_check else run.finish([])


def _lower_interior(run, model, query, system, zero, result, arrays, conditioning):
    """The strictly admissible field of interface 17.3 step 5, projected with its own scales, or a reason code.
    ``conditioning`` is the proof for the field to repair; the interior field needs none."""
    t = TOLERANCES
    homogeneous = not np.any(model.region_b0) and not np.any(model.t0) and not np.any(query.f0)
    if homogeneous and np.all(model.region_k > 0.0):
        run.interior_candidate = "zero"
        return np.zeros(system.n)
    if "interior_sigma" not in arrays:
        return "no_interior_field"
    run.interior_candidate = "result"
    sigma, value = _field(arrays, "interior_sigma", (model.n_elements, 4, 6)), float(result["interior_value"])
    start = system.pack(value, sigma)
    s_ref = _reference_stress(model, query, value, sigma, system.resultants(start))
    if not (_in_range(value) and _in_range(s_ref)):
        return "interior_field_invalid"
    if not query.is_ray and not abs(system.value(start) - value) <= t["TOL_VALUE_MATCH"] * abs(value):
        return "interior_field_invalid"
    scale = system.scales(s_ref, value)
    x, omega, _ = project(system, scale, start, zero, InteriorSolver(system.enforced, scale, conditioning))
    if not (system.move(x, start, scale) <= t["TOL_PROJECTION_MOVE"] and omega <= TAU_EQ):
        return "interior_field_invalid"
    return x


def _check_upper(run, model, query, result, arrays, final_check):
    """Interface 17.4 with amendment 6: 19.6.1 for the ranges and the power, 19.6.2 for the value and its defect."""
    t, checks = TOLERANCES, run.checks
    n_e, n_f = model.n_elements, model.n_footings
    apex = apex_zero_entries(model, result, arrays)
    system = run.built(UpperSystem(model, query, result["formulation"], apex))
    run.apex = apex
    if apex:
        run.z_forced = apex_zero_forced(model, system, arrays)
        run.report["z_forced"] = run.z_forced
    name = "element_velocity" if system.broken else "velocity"
    shape = (n_e, 10, 3) if system.broken else (model.n_nodes, 3)
    x = system.pack(_field(arrays, name, shape), _field(arrays, "footing_velocity", (n_f, 6)))
    value = float(result["value"])

    # Step 1: the ranges and the power, then the value is that of the stored field, by the plain formulas alone.
    state = UpperState(model, system, query, x)
    if not state.in_range(value):
        return run.stop("no_candidate")
    if state.plain_value is None:
        checks["work_reference"] = state.w1
        return run.stop("work_nonpositive")
    if not abs(state.plain_value - value) <= t["TOL_VALUE_MATCH"] * abs(state.plain_value):
        return run.stop("value_mismatch")
    scale, start = system.scales(x), x
    run.report["v_ref"] = state.v_ref
    residual = np.abs(system.residual(x))
    velocity_rows = np.isin(system.kinds, ADMISSIBLE_ROWS)
    checks["rho_bc"] = float(np.max(residual[velocity_rows], initial=0.0)) / state.v_ref if np.any(velocity_rows) else None

    zero = literal_zeros(system.enforced, system.rhs)
    conditioning = run.conditioning(system, scale, zero)
    if final_check:
        checks["projection_move"], checks["repair_mu"] = 0.0, 0.0
    else:
        # Step 2: exact affine projection.
        x, checks["omega_eq"], run.report["refinement_sweeps"] = project(system, scale, x, zero, conditioning)
        conditioning.release()
        checks["projection_move"] = system.move(x, start, scale)
        if not checks["projection_move"] <= t["TOL_PROJECTION_MOVE"]:
            return run.stop("projection_move_too_large")
        # Step 3: the signed conditions with the checker's own operators.
        state = UpperState(model, system, query, x)
        run.fields = {name: (state.field if system.broken else x[: system.nv].reshape(-1, 3)).copy(), "footing_velocity": state.footing.copy()}
        checks["rho_flow"], checks["rho_jump_cone"] = state.rho_flow, (state.rho_jump if system.broken else None)
        if not max(state.rho_flow, state.rho_jump) <= t["TOL_FLOW_ACCEPT"]:
            return run.stop("flow_violation_too_large")
        # Step 4: repair only by an admissible construction. P holds no condition of Z (19.2.1 item 7).
        checks["repair_mu"] = 0.0
        repair = (state.signed > t["TOL_CONE_MARGIN"] * state.kind_scale) & ~state.in_z
        if np.any(repair):
            interior = _upper_interior(conditioning, state, system, zero, arrays, name, repair)
            if isinstance(interior, str):
                return run.stop(interior)
            x_int, signed_int = interior
            mu = float(np.max(state.signed[repair] / (state.signed[repair] - signed_int[repair])))
            checks["repair_mu"] = mu
            run.interior = "result"
            if not mu <= t["TOL_REPAIR_MAX"]:
                return run.stop("repair_too_large")
            x = (1.0 - mu) * x + mu * x_int
        state = UpperState(model, system, query, x)
        # The projected, and where needed repaired, field: the witness field of interface 11.1.
        run.fields = {name: (state.field if system.broken else x[: system.nv].reshape(-1, 3)).copy(), "footing_velocity": state.footing.copy()}

    # Step 5: reference work.
    if query.is_ray:
        checks["work_reference"] = state.w1
        if not (state.w1 > 0.0 and state.w1 >= t["TOL_WORK_MIN"] * state.w_scale):
            return run.stop("work_nonpositive")
    if not state.in_range(state.value):
        return run.stop("no_candidate")
    # Steps 6 and 7: the value and the final field, from scratch.
    final_scale = system.scales(x)
    conditioning = conditioning.for_scales(final_scale) or run.conditioning(system, final_scale, zero)
    reason = run.recheck_equalities(system, x, final_scale, zero, conditioning)
    if reason:
        return run.stop(reason)
    checks.update(reference_stress=state.reference(state.value), rho_defect=state.defect(), speed_ratio=state.speed_ratio())
    checks["rho_flow"], checks["rho_jump_cone"] = state.rho_flow, (state.rho_jump if system.broken else None)
    checks["rho_apex"] = state.rho_apex
    if not max(state.rho_flow, state.rho_jump) <= t["TOL_CONE_MARGIN"]:
        return run.stop("flow_violation_too_large")
    if state.rho_apex is not None and not state.rho_apex <= t["TOL_CONE_MARGIN"]:
        # A Z argument above the cone rounding margin (19.2.1 item 9). No new reason code: the cone test fails.
        return run.stop("flow_violation_too_large")
    if not checks["rho_defect"] <= t["TOL_FLOOR_MAX"]:
        return run.stop("equality_ill_conditioned")
    if apex:
        run.report["repair_mu_with_z"] = checks["repair_mu"]      # calibration watch, 19.2.1 item 14
    reason = run.value_reason(state.value)
    if reason:
        return run.stop(reason)
    run.value_certified = state.value
    run.report.update(d_scale_vol=state.d_scale_vol, d_scale_jump=state.d_scale_jump, dissipation=state.dissipation, work_fixed=state.w0)
    run.fields = {name: (state.field if system.broken else x[: system.nv].reshape(-1, 3)).copy(), "footing_velocity": state.footing.copy()}
    return run.passed() if final_check else run.finish([])


def _upper_interior(conditioning, state, system, zero, arrays, name, repair):
    """The relative-interior field of interface 17.4 step 4, projected with its own scales and checked, or a reason code.
    ``conditioning`` and ``state`` are those of the field to repair; the interior field needs no proof of its own."""
    t = TOLERANCES
    if f"interior_{name}" not in arrays:
        return "no_admissible_correction"
    start = system.pack(np.asarray(arrays[f"interior_{name}"], dtype=float), np.asarray(arrays["interior_footing_velocity"], dtype=float))
    own = UpperState(state.model, system, state.query, start)
    if not own.in_range(own.value):                       # the ranges of 19.6.1, an undefined value included
        return "interior_field_invalid"
    scale = system.scales(start)
    x, omega, _ = project(system, scale, start, zero, InteriorSolver(system.enforced, scale, conditioning))
    if not (system.move(x, start, scale) <= t["TOL_PROJECTION_MOVE"] and omega <= TAU_EQ):
        return "interior_field_invalid"
    own = UpperState(state.model, system, state.query, x)
    for jump, size in ((False, own.d_scale_vol), (True, own.d_scale_jump)):
        if np.any(repair & (own.is_jump == jump)) and not size > 0.0:
            return "interior_field_invalid"         # D_scale_int > 0 for each kind that has a condition to repair
    # Projected with the same augmented rows, so on the face Z declares; tested on the conditions not in Z (19.2.1 item 7).
    if not np.all((own.signed <= t["TOL_CONE_MARGIN"] * own.kind_scale) | own.in_z):
        return "interior_field_invalid"
    if not np.all(own.signed[repair] <= -t["TOL_INTERIOR_MIN"] * own.kind_scale[repair]):
        return "interior_field_invalid"
    return x, own.signed


# ---------------------------------------------------------------------------------------------
# Brackets (interface 15.6 and 17.9)
# ---------------------------------------------------------------------------------------------

def bracket(lower, upper, lower_method=None, upper_method=None, query_form="ray", lower_result=None, upper_result=None, problem=None):
    """The bracket record of two gate-admissible bounds of one problem and query.

    Each certificate comes with its method report: an estimate, a certificate under a reserved checker name, or one
    without a valid report forms no bracket. ``query_form`` is the form of the query both bounds answer.
    ``lower_result`` and ``upper_result`` are ``(result document, result arrays)``: a report that names result arrays
    (an interior field from the result, or a declared face Z) counts only with them, hash-checked (amendment 2, m1).
    ``problem`` is ``(problem document, problem arrays)``, needed when a bound was written by an older version (``gate_failures``).

    Amendment 6: the Lower has to bound the mechanism of this Upper and the Upper the stress of this Lower, so each floor
    grows with what its partner needs beyond the cap of its claim (interface 15.6). A pair that only a floor wider than
    TOL_FLOOR_MAX could order is ``not_comparable`` and shows nothing.
    """
    _require(lower["bound"] == "lower" and upper["bound"] == "upper", "bracket_labels")
    _require(lower["classification"] == upper["classification"] == "certified_bound", "bracket_uncertified")
    for certificate, method, supplied in ((lower, lower_method, lower_result), (upper, upper_method, upper_result)):
        doc, arrays = supplied if supplied is not None else (None, None)
        failures = gate_failures(certificate, query_form, method, arrays, doc, problem)
        _require(not failures, failures[0] if failures else "", ", ".join(failures))
    _require(lower["problem_sha256"] == upper["problem_sha256"], "hash_mismatch")
    _require(lower["query_id"] == upper["query_id"], "query_mismatch")
    low, high = lower["value_certified"], upper["value_certified"]
    speed = upper["checks"]["speed_ratio"] / TOLERANCES["TOL_SPEED_CAP"]
    reach = lower["checks"]["reference_stress"] / (TOLERANCES["TOL_STRESS_CAP"] * upper["checks"]["reference_stress"])
    floor_lower, floor_upper = lower["floor"] * max(1.0, speed), upper["floor"] * max(1.0, reach)
    if low <= high:
        status = "bracket"
    elif low > high + (floor_lower + floor_upper):
        status = "contradiction"
    else:
        # Only a floor that a certificate may carry orders the pair. A stretched floor has no limit of its own, and one above
        # this says that the two bounds speak of different mechanisms or stresses (interface 17.9).
        widest = max(floor_lower / abs(low), floor_upper / abs(high)) if low != 0.0 and high != 0.0 else math.inf
        status = "order_within_floor" if widest <= TOLERANCES["TOL_FLOOR_MAX"] * (1.0 + 1e-9) else "not_comparable"
    both = lower["domain_claim"] == upper["domain_claim"] == "halfspace_by_zero_extension"
    return {
        "format": FORMAT_BRACKET, "format_version": FORMAT_VERSION, "problem_sha256": lower["problem_sha256"],
        "query_id": lower["query_id"], "lower_formulation": lower["formulation"], "upper_formulation": upper["formulation"],
        "lower_result_sha256": lower["result_sha256"], "upper_result_sha256": upper["result_sha256"],
        "lower": low, "upper": high, "floor_lower": floor_lower, "floor_upper": floor_upper, "status": status,
        "gap": (high - low) / (0.5 * (high + low)) if status == "bracket" and low > 0.0 else None,
        "domain_claim": "halfspace_by_zero_extension" if both else "box_stated",
        "lower_domain_claim": lower["domain_claim"], "upper_domain_claim": upper["domain_claim"],
    }


def write_outcome(directory, result, outcome):
    """Write what ``check`` returned: ``<stem>.certificate.json`` with ``<stem>.certificate.method.json`` beside it
    when a method report exists, or ``<stem>.refusal.json`` instead of both (interface 15.6, 15.8, 15.9)."""
    stem = Path(directory) / record_stem(result)
    if outcome.refusal is not None:
        path = stem.with_name(stem.name + ".refusal.json")
        write_document(path, outcome.refusal)
        return path
    _require(outcome.certificate is not None, "no_certificate", "a final check writes nothing")
    path = stem.with_name(stem.name + ".certificate.json")
    write_document(path, outcome.certificate)
    if outcome.method is not None:
        write_document(stem.with_name(stem.name + ".certificate.method.json"), outcome.method)
    return path


def read_certificate(path):
    """A certificate and its method report, or None for the report when the file beside it is missing."""
    path = Path(path)
    certificate, _ = load_document(path)
    beside = path.with_name(path.name[: -len(".json")] + ".method.json")
    return certificate, (load_document(beside)[0] if beside.exists() else None)


def read_gate_certificate(path, query_form="ray", result=None, result_arrays=None, problem=None):
    """A certificate for a gate: refused unless it is certified, real, and comes with a valid method report. A report
    that names result arrays needs the result and its arrays, which must hash to the bound result (amendment 2, m1). One of an
    older version needs ``problem``, (problem document, problem arrays), as ``gate_failures`` says. A file whose JSON cannot be read,
    or is no object, is a ``malformed_document``."""
    path = Path(path)
    _require(not path.with_name(path.name[: -len(".certificate.json")] + ".refusal.json").exists(), "refusal_conflict", path.name)
    try:
        certificate, method = read_certificate(path)
    except Refusal:
        raise
    except MALFORMED as error:                  # only here: other readers of a document see what Python raised
        raise Refusal("malformed_document", f"{path.name}: {type(error).__name__}") from error
    failures = gate_failures(certificate, query_form, method, result_arrays, result, problem)
    _require(not failures, failures[0] if failures else "", f"{path.name}: {', '.join(failures)}")
    return certificate, method


def write_feasibility(directory, result, record):
    path = Path(directory) / f"{record_stem(result)}.feasibility.json"
    write_document(path, record)
    return path


def write_bracket(directory, lower_result, upper_result, record):
    low, high = record_stem(lower_result), record_stem(upper_result)
    head = low[: -len(lower_result["formulation"])]
    _require(low.endswith(lower_result["formulation"]) and high == head + upper_result["formulation"], "bracket_names")
    path = Path(directory) / f"{head}{lower_result['formulation']}__{upper_result['formulation']}.bracket.json"
    write_document(path, record)
    return path


# ---------------------------------------------------------------------------------------------
# Kinematic feasibility (interface 11.1 and 15.5)
# ---------------------------------------------------------------------------------------------

# The rows of the admissible set A of interface 11.1: boundary, footing and prescribed-motion rows.
ADMISSIBLE_ROWS = ("fixed", "symmetry", "footing", "restrained", "support")


def kinematic_residual(model, system, state):
    """Numerator and denominator of rho(v, V) of interface 11.1 at one field."""
    w_vertex = 0.25 * model.volume[:, None]
    frictional = (model.alpha > 0.0)[:, None]
    c_vertex = np.where(frictional, np.maximum(0.0, np.where(frictional, state.flow, 0.0)), np.abs(state.theta))
    top, bottom = [w_vertex * c_vertex ** 2], [w_vertex * state.dnorm ** 2]
    if state.coefficients is not None:
        e1, f1 = model.int_minus[:, 0], model.int_minus[:, 1]
        w_facet = (model.area[e1, f1] / (6.0 * model.facet_h[e1, f1]))[:, None]
        loose = (model.alpha[e1] > 0.0)[:, None]
        c_facet = np.where(loose, np.maximum(0.0, np.where(loose, state.jump, 0.0)), np.abs(state.opening))
        top.append(w_facet * c_facet ** 2)
        bottom.append(w_facet * np.sum(state.coefficients ** 2, axis=2))
    return math.sqrt(_total(_joined(top))), math.sqrt(_total(_joined(bottom)))


def _weighted_rows(model, system):
    """Sparse C and G with ||C x||^2 and ||G x||^2 the squared numerator and denominator at alpha = 0."""
    n_e = model.n_elements
    root_v = np.sqrt(0.25 * model.volume)
    numerator, denominator = _Rows(system.n), _Rows(system.n)
    e = np.arange(n_e)
    entries = []
    for m in range(4):
        for a in range(10):
            for c in range(3):
                entries.append((4 * e + m, 3 * system.key[:, a] + c, root_v * model.dn[:, m, a, c]))
    numerator.block("theta", np.zeros(4 * n_e), entries)
    # |D|_F^2 = sum_c D_cc^2 + 2 sum_{c<d} D_cd^2, with D the symmetric part of the velocity gradient.
    entries, row = [], 0
    for m in range(4):
        for c in range(3):
            for d in range(c, 3):
                index = 24 * e + row
                for a in range(10):
                    if c == d:
                        entries.append((index, 3 * system.key[:, a] + c, root_v * model.dn[:, m, a, c]))
                    else:
                        half = root_v * math.sqrt(2.0) * 0.5
                        entries.append((index, 3 * system.key[:, a] + c, half * model.dn[:, m, a, d]))
                        entries.append((index, 3 * system.key[:, a] + d, half * model.dn[:, m, a, c]))
                row += 1
    denominator.block("rate", np.zeros(24 * n_e), entries)
    if system.broken and len(model.int_minus):
        e1, f1, e2 = model.int_minus[:, 0], model.int_minus[:, 1], model.int_plus[:, 0]
        n_i = len(e1)
        root_f = np.sqrt(model.area[e1, f1] / (6.0 * model.facet_h[e1, f1]))
        normal = model.normal[e1, f1]
        minus, plus = system.key[e1[:, None], model.int_local_minus], system.key[e2[:, None], model.int_local_plus]
        top, bottom = [], []
        for b in range(6):
            for p in np.nonzero(system.bernstein[b])[0]:
                weight = root_f * system.bernstein[b, p]
                for c in range(3):
                    top.append((6 * np.arange(n_i) + b, 3 * plus[:, p] + c, weight * normal[:, c]))
                    top.append((6 * np.arange(n_i) + b, 3 * minus[:, p] + c, -weight * normal[:, c]))
                    bottom.append((18 * np.arange(n_i) + 3 * b + c, 3 * plus[:, p] + c, weight))
                    bottom.append((18 * np.arange(n_i) + 3 * b + c, 3 * minus[:, p] + c, -weight))
        numerator.block("opening", np.zeros(6 * n_i), top)
        denominator.block("jump", np.zeros(18 * n_i), bottom)
    return numerator.build()[0], denominator.build()[0]


def _admissible_basis(system, query):
    """x = x_p + Z y for every (v, V) meeting the boundary and footing rows of A, without the normalisation.

    Three exact steps keep it sparse: literal zeros leave; a row holding an unknown that no other row holds gives that
    unknown in terms of the rest (every footing node follows the footing); the few rows left are solved densely.
    """
    rows = np.isin(system.kinds, ADMISSIBLE_ROWS)
    matrix, rhs = system.enforced[np.nonzero(rows)[0]].tocsr(), system.rhs[rows]
    n = system.n
    zero = literal_zeros(matrix, rhs)
    matrix = (matrix @ sp.diags((~zero).astype(float))).tocsr()
    matrix.eliminate_zeros()
    live = np.nonzero(np.diff(matrix.indptr) > 0)[0]
    _require(not np.any(rhs[np.diff(matrix.indptr) == 0]), "boundary_rows_inconsistent")
    matrix, rhs = matrix[live], rhs[live]

    # Rows with a private unknown: that unknown is a slave of the others in its row.
    count = np.bincount(matrix.indices, minlength=n)
    coo = matrix.tocoo()
    private = count[coo.col] == 1
    slave_of = np.full(matrix.shape[0], -1, dtype=np.int64)
    pivot = np.zeros(matrix.shape[0])
    for row, col, value in zip(coo.row[private][::-1], coo.col[private][::-1], coo.data[private][::-1]):
        slave_of[row], pivot[row] = col, value          # the first private entry of each row wins
    with_slave = np.nonzero(slave_of >= 0)[0]
    is_slave = np.zeros(n, dtype=bool)
    is_slave[slave_of[with_slave]] = True
    master = ~zero & ~is_slave
    master_index = np.cumsum(master) - 1
    n_m = int(master.sum())

    # The rows left over constrain masters only: a particular solution and a null space, densely.
    rest = np.nonzero(slave_of < 0)[0]
    particular_m = np.zeros(n_m)
    blocks = [sp.identity(n_m, format="csr")]
    if len(rest):
        block = matrix[rest]
        touched = np.unique(block.indices)
        u, sv, vt = _svd(block[:, touched].toarray(), full_matrices=True)
        rank = int(np.sum(sv > TOLERANCES["TOL_RANK"] * sv[0])) if len(sv) else 0
        local = vt[:rank].T @ ((u[:, :rank].T @ rhs[rest]) / sv[:rank])
        _require(float(np.max(np.abs(block[:, touched] @ local - rhs[rest]), initial=0.0))
                 <= 1e-9 * max(1.0, float(np.max(np.abs(rhs[rest]), initial=0.0))), "boundary_rows_inconsistent")
        particular_m[master_index[touched]] = local
        null = vt[rank:].T
        null[np.abs(null) < 1e-14] = 0.0
        untouched = np.setdiff1d(np.arange(n_m), master_index[touched])
        keep = sp.coo_matrix((np.ones(len(untouched)), (untouched, np.arange(len(untouched)))), shape=(n_m, len(untouched)))
        span = sp.coo_matrix((null.reshape(-1), (np.repeat(master_index[touched], null.shape[1]),
                                                 np.tile(np.arange(null.shape[1]), len(touched)))), shape=(n_m, null.shape[1]))
        blocks = [sp.hstack([keep, span]).tocsr()]
    masters = blocks[0]

    # Lift to all unknowns: masters in place, slaves from their rows, literal zeros at zero.
    lift = sp.coo_matrix((np.ones(n_m), (np.nonzero(master)[0], np.arange(n_m))), shape=(n, n_m)).tocsr()
    offset = np.zeros(n)
    if len(with_slave):
        slave_rows = (sp.diags(-1.0 / pivot[with_slave]) @ matrix[with_slave]).tocsr()
        on_masters = slave_rows @ lift                                   # the slave's own entry drops out here
        place = sp.coo_matrix((np.ones(len(with_slave)), (slave_of[with_slave], np.arange(len(with_slave)))),
                              shape=(n, len(with_slave))).tocsr()
        lift = lift + place @ on_masters
        offset[slave_of[with_slave]] = rhs[with_slave] / pivot[with_slave]
    particular = lift @ particular_m + offset
    basis = (lift @ masters).tocsr()
    check_rows = system.matrix[np.nonzero(rows)[0]]
    _require(float(np.max(np.abs(check_rows @ particular - system.rhs[rows]), initial=0.0)) <= 1e-9 * max(1.0, float(np.max(np.abs(system.rhs[rows]), initial=0.0)))
             and float(abs(check_rows @ basis).max() if basis.shape[1] and check_rows.shape[0] else 0.0) <= 1e-9, "boundary_rows_inconsistent")
    return particular, basis


def _lsmr(matrix, rhs):
    """LSMR with its stop status. A run that did not converge is a capacity refusal, never a number."""
    out = spla.lsmr(matrix, rhs, atol=1e-14, btol=1e-14, conlim=1e14, maxiter=50 * max(matrix.shape))
    status = {"istop": int(out[1]), "iterations": int(out[2]), "residual": float(out[3]), "normal_residual": float(out[4])}
    if status["istop"] not in (0, 1, 2, 4, 5):
        raise CapacityRefusal(f"LSMR stopped with status {status['istop']} after {status['iterations']} iterations on a "
                              f"{matrix.shape[0]} by {matrix.shape[1]} system", exceeded="time")
    return out[0], status


def _least_seminorm(operator, particular, basis, reference):
    """min ||operator x|| over x = particular + basis y, with reference^T x = 1 when a reference is given.

    Returns ``upper``, the value at an explicit admissible point, and ``lower``, a bound from below: the minimum of a
    converged least-squares problem, or the dual value 1 / ||z|| when reference = operator^T z holds to
    LSMR_COMPATIBLE, and 0 otherwise. The LSMR stop statuses and residuals are returned with them.
    """
    reduced = (operator @ basis).tocsr()
    if reference is None:
        offset = operator @ particular
        y, status = _lsmr(reduced, -offset)
        value = float(np.linalg.norm(offset + reduced @ y))
        return {"upper": value, "lower": value, "lsmr": [status]}
    w = basis.T @ reference
    size = float(np.linalg.norm(w))
    _require(size > 0.0, "work_nonpositive", "no admissible field does reference work")
    # w = reduced^T z + y_n, with y_n the part of w in the null space of the operator: a free mechanism.
    z, first = _lsmr(reduced.T.tocsr(), w)
    mechanism = w - reduced.T @ z
    first["relative_residual"] = float(np.linalg.norm(mechanism)) / size
    back, second = _lsmr(reduced, z)
    candidates = []
    if float(w @ mechanism) > 1e-12 * size * size:
        candidates.append(float(np.linalg.norm(reduced @ mechanism)) / float(w @ mechanism))
    if float(w @ back) > 0.0:
        candidates.append(float(np.linalg.norm(reduced @ back)) / float(w @ back))
    _require(bool(candidates), "feasibility_minimum")
    upper = min(candidates)
    # With w = reduced^T z, w^T y = 1 gives 1 <= ||z|| ||reduced y||.
    size_z = float(np.linalg.norm(z))
    lower = 1.0 / size_z if first["relative_residual"] <= LSMR_COMPATIBLE and size_z > 0.0 else 0.0
    return {"upper": upper, "lower": min(lower, upper), "lsmr": [first, second]}


def feasibility(problem, arrays, witness, witness_arrays, **options):
    """The feasibility record of interface 15.5 for the formulation of one witness result.

    Returns (record, report). The record is in the frozen format. Readings this implementation had to choose,
    each reported to the contract owner:

    * the witness residual is evaluated on the projected field of interface 11.1 (amendment 1): the stored field after
      the projection of 17.4 step 2 and the blend of step 4. The stored field's own residual goes into the report;
    * ``rank`` is that of the equality rows E of interface 11.1, without the query normalisation rows, with each
      row divided by its largest entry and rotations scaled by the length scale;
    * ``rho_feas`` is not below the true ratio: its numerator is an explicit admissible point and its denominator a
      bound from below. ``formulation_infeasible`` is given only when the opposite pair, a numerator from below
      over a denominator at an explicit point, is locked too. LSMR stop statuses and residuals go into ``method``;
    * ``footing_modes`` is ``null`` for a problem without footings (11.1), and with footings it is computed with
      ``rank`` and ``nullity`` or all three are ``null``.

    A refusal of the certificate procedure (15.8) gives no feasibility record: ``CapacityRefusal`` is raised.
    """
    _capacity(options)
    reason, model, query = _identity(problem, arrays, witness, witness_arrays)
    _require(witness.get("bound") == "upper", "feasibility_bound")
    _require(reason in (None, "no_candidate"), reason or "")
    formulation = witness["formulation"]
    system = UpperSystem(model, query, formulation)
    frictional = bool(np.any(model.alpha > 0.0))
    t = TOLERANCES
    report = {"query_form": query.form}

    # The witness is the stored field after the certificate procedure's projection and repair (17.4 steps 2 to 4). It has
    # to lie in the admissible set A of 11.1 and to bound the load by itself: rho alone is a ratio that one fast element
    # makes as small as wanted (amendment 6, 19.6.5).
    shown = {f"witness_{key}": None for key in ("result_sha256", "residual", "projection_move", "work_reference", "omega_eq", "rho_defect")}
    witness_parts, stored_parts, accepted = None, None, False
    if reason is None:
        name = "element_velocity" if system.broken else "velocity"
        outcome = check(problem, arrays, witness, witness_arrays, **options)
        if outcome.refusal is not None:
            raise CapacityRefusal(outcome.refusal, outcome.refusal["resources"], outcome.refusal["budget"]["exceeded"])
        report["witness_reasons"] = outcome.reasons
        stored = system.pack(witness_arrays[name], witness_arrays["footing_velocity"])
        stored = np.ldexp(stored, -int(math.frexp(float(np.max(np.abs(stored), initial=0.0)))[1]))    # a ratio: no square may vanish
        stored_parts = kinematic_residual(model, system, UpperState(model, system, query, stored))
        report["stored_field_residual"] = stored_parts[0] / stored_parts[1] if stored_parts[1] > 0.0 else None
        if outcome.fields:
            # It exists once the projection is accepted; the raw arrays never are the witness.
            x = system.pack(outcome.fields[name], outcome.fields["footing_velocity"])
            state = UpperState(model, system, query, x)
            witness_parts = kinematic_residual(model, system, state)
            free = not np.any(x[literal_zeros(system.enforced, system.rhs)])
            if free and state.work > 0.0 and state.in_range(state.value) and witness_parts[1] > 0.0:
                admissible = np.nonzero(np.isin(system.kinds, ADMISSIBLE_ROWS))[0]
                shown.update(
                    witness_result_sha256=witness["result_sha256"], witness_residual=witness_parts[0] / witness_parts[1],
                    witness_projection_move=float(outcome.certificate["checks"]["projection_move"]),
                    witness_omega_eq=backward_error(system.matrix[admissible], system.rhs[admissible], x, system.scales(x),
                                                    system.residual(x)[admissible]),
                    witness_rho_defect=state.defect())
                if query.is_ray:
                    shown["witness_work_reference"] = state.w1 / state.w_scale if state.w_scale > 0.0 else 0.0
                if not all(value is None or key == "witness_result_sha256" or _number(value) for key, value in shown.items()):
                    shown = dict.fromkeys(shown)
                accepted = witness_accepted(shown)

    witness_rho, rank, nullity, modes = shown["witness_residual"], None, None, None
    equality = system.enforced[np.nonzero(system.kinds != "support")[0]]     # E of 11.1: the normalisation is not in it
    n_unknowns, n_rows = int(system.n), int(equality.shape[0])
    if n_unknowns <= options.get("feasibility_dense_unknowns", FEAS_DENSE_UNKNOWNS):
        scale = np.ones(system.n)
        scale[system.nv:].reshape(-1, 6)[:, 3:] = 1.0 / model.ell
        scaled = (equality @ sp.diags(scale)).toarray()
        norms = np.max(np.abs(scaled), axis=1) if n_rows else np.zeros(0)
        scaled = scaled[norms > 0.0] / norms[norms > 0.0][:, None]
        if scaled.shape[0]:
            _, s, vt = _svd(scaled, full_matrices=True)
            rank = int(np.sum(s > t["TOL_RANK"] * s[0]))
            kernel = vt[rank:].T
        else:
            rank, kernel = 0, np.eye(system.n)
        nullity = n_unknowns - rank
        if model.n_footings:
            part = kernel[system.nv:]
            values = _svd(part, compute_uv=False) if part.size else np.zeros(0)
            modes = int(np.sum(values > t["TOL_RANK"] * max(1.0, float(values[0])))) if len(values) else 0

    if frictional:
        method = "frictional: rho_feas is the residual of the witness after the checker's projection and repair"
        if witness_rho is not None:
            numerator, denominator = witness_parts
        else:
            _require(stored_parts is not None, "no_candidate", "no witness field to evaluate")
            numerator, denominator = stored_parts
    else:
        top, bottom = _weighted_rows(model, system)
        particular, basis = _admissible_basis(system, query)
        reference = _work_functional(model, system, query) if query.is_ray else None
        above, below = _least_seminorm(top, particular, basis, reference), _least_seminorm(bottom, particular, basis, reference)
        report["least_squares"] = {"numerator": above, "denominator": below}
        numerator, denominator = above["upper"], below["lower"]
        if accepted:
            # The witness, scaled to the query normalisation, is a point of the admissible set: the minimum is not above it.
            numerator = min(numerator, witness_parts[0] / state.work)
        if not denominator > 0.0:
            raise CapacityRefusal("the least-squares minimum of the denominator of rho_feas has no bound from below")
        locked_ratio = above["lower"] / below["upper"]
        runs = above["lsmr"] + below["lsmr"]
        method = ("two linear least-squares problems over the admissible set by LSMR: numerator at an explicit point, "
                  "denominator bounded below by duality; stop statuses " + ",".join(str(item["istop"]) for item in runs)
                  + "; largest relative residual of the dual systems "
                  + f"{max(item.get('relative_residual', 0.0) for item in runs):.1e}")
    _require(denominator > 0.0, "feasibility_denominator", "a mechanism without strain rate or jump")
    rho = numerator / denominator
    _require(_number(rho), "feasibility_number", "the field offered has no finite residual")
    if rho <= t["TOL_FEAS_OK"] and accepted and (modes is None or modes >= 1):
        status = "formulation_feasible"
    elif not frictional and rho >= t["TOL_FEAS_LOCKED"]:
        if not locked_ratio >= t["TOL_FEAS_LOCKED"]:
            raise CapacityRefusal(f"rho_feas is {rho:.3e} at explicit points, but the least-squares minima bound it below only "
                                  f"by {locked_ratio:.3e}: the locked verdict is not established")
        status = "formulation_infeasible"
    else:
        status = "inconclusive"
    own = isinstance(witness.get("producer"), dict) and witness["producer"].get("name") in (CHECKER_NAME, PROCEDURE_DEMO_CHECKER)
    record = {
        "format": FORMAT_FEASIBILITY, "format_version": FORMAT_VERSION, "problem_sha256": problem["problem_sha256"],
        "query_id": query.id, "formulation": formulation, "status": status, "rho_feas": rho, "numerator": numerator,
        "denominator": denominator, "n_unknowns": n_unknowns, "n_rows": n_rows, "rank": rank, "nullity": nullity,
        "footing_modes": modes, "method": method, **shown,
        "checker": {"name": PROCEDURE_DEMO_CHECKER if own else CHECKER_NAME, "version": CHECKER_VERSION},
        "tolerances": dict(TOLERANCES),
    }
    return record, report


def _work_functional(model, system, query):
    """W1 of interface 10 as a vector over the unknowns (v, V)."""
    out = np.zeros(system.n)
    weights = volume_weights()
    for c in range(3):
        np.add.at(out, (3 * system.key + c).reshape(-1), (model.volume[:, None] * weights[None, :] * model.b1[:, c][:, None]).reshape(-1))
    pick = np.nonzero(model.facet_kind == "traction")[0]
    if len(pick):
        e, f = model.ext[pick, 0], model.ext[pick, 1]
        keys = system.key[e[:, None], np.array(FACET_NODES)[f]]
        nodal = model.ext_area[pick][:, None, None] * np.einsum("fic,ij->fjc", model.t1[pick], facet_work_table())
        for c in range(3):
            np.add.at(out, (3 * keys + c).reshape(-1), nodal[:, :, c].reshape(-1))
    out[system.nv:] += query.f1.reshape(-1)
    return out


def conditioning_report(problem, arrays, query_id, formulation, **options):
    """kappa_eq of one formulation on one problem at nominal scales, before any result exists.

    Nominal scales: every stress scale and the multiplier scale are 1; every velocity scale is 1 and the rotation
    scale is 1 / length_scale. A certificate recomputes kappa_eq with the scales of its own candidate.
    """
    model = Model(problem, arrays)
    _require(not model.degenerate, "degenerate_element")
    query = Query(model, [item for item in problem["queries"] if item["id"] == query_id][0])
    if formulation == LOWER_ID:
        system = LowerSystem(model, query)
        scale = system.scales(1.0, 1.0)
    else:
        _require(formulation in ADMITTED["upper"], "formulation_not_admitted", repr(formulation))
        system = UpperSystem(model, query, formulation)
        scale = system.scales(np.zeros(system.n))
    zero = literal_zeros(system.enforced, system.rhs)
    screen = SkippedRows(system, zero) if formulation == LOWER_ID else None
    item = Conditioning(system.enforced, system.rhs, scale, zero, screen=screen, **_capacity(options))
    proved = item.kappa is not None
    return {"formulation": formulation, "elements": model.n_elements, "unknowns": int(system.n), "literal_zeros": int(zero.sum()),
            "n_rows": item.total_rows, "n_unknowns": item.total_unknowns, "nnz": item.nnz, "rows_with_entries": item.n_rows,
            "rank": item.rank, "rows_skipped": item.rows_skipped if proved else None, "proofs": item.proofs if proved else None,
            "kappa_eq": item.kappa, "kappa_estimate": item.estimate if proved else None, "method": item.method if proved else None,
            "sigma_max_upper": item.sigma_max_upper if proved else None, "sigma_min_lower": item.sigma_min_lower if proved else None,
            "perturbation_bound": item.perturbation if proved else None, "residual": item.residual if proved else None,
            "completeness": item.completeness if proved else None, "route": item.text if proved else None,
            "consistency": screen.consistency if proved and screen is not None else None,
            "refusal": item.refusal}


# ---------------------------------------------------------------------------------------------
# Command: kappa_eq on the gate meshes (interface 17.1)
# ---------------------------------------------------------------------------------------------

GATE_CLASSES = ("upper_gate_3d", "one_sided_reference")


def conditioning_table(case_names=None, meshes=None, out=None, echo=None, **options):
    """kappa_eq at nominal scales for every binding formulation of the gate cases, on every listed mesh.

    The cases are built by the contract's own case builder. A system beyond the checker's capacity is recorded with
    the kind, stage and detail of its ``refusal`` (interface 15.8) and no number. Returns the document, and writes it to
    ``out`` after every system.
    """
    import datetime
    import gc
    import time
    import test_limit_contract as contract      # the frozen case parser and builder; nothing else is taken from it

    cases = contract.parse_cases()
    if case_names is None:
        case_names = [name for name, case in cases.items() if case.get("status") == "active" and case.get("class") in GATE_CLASSES]
    document = {
        "format": FORMAT_CONDITIONING, "format_version": FORMAT_VERSION,
        "checker": {"name": CHECKER_NAME, "version": CHECKER_VERSION}, "date": datetime.date.today().isoformat(),
        "scales": "nominal: stress and multiplier scales 1, velocity scale 1, rotation scale 1 / length_scale",
        "capacity": {key: float(value) for key, value in _capacity(options).items()}, "rows": [],
    }
    for name in case_names:
        _require(name in cases, "case_unknown", name)
        case = cases[name]
        for mesh in (range(len(case["mesh"])) if meshes is None else meshes):
            problem, arrays = contract.build_case_problem(case, mesh)
            for formulation in case["formulation"]:
                started = time.time()
                try:
                    row = conditioning_report(problem, arrays, case["queries"][0]["id"], formulation, **options)
                except MemoryError:
                    row = {"formulation": formulation, "kappa_eq": None, "rank": None,
                           "refusal": {"kind": "capacity", "stage": "kappa_bound", "detail": "out of memory while assembling the system"}}
                row.update(case=name, mesh=int(mesh), problem_sha256=problem["problem_sha256"], seconds=round(time.time() - started, 1))
                gc.collect()                # factorisations sit in reference cycles; release them before the next system
                document["rows"].append({key: row[key] for key in sorted(row)})
                if echo:
                    echo(f"{name} m{mesh} {formulation}: kappa_eq {row.get('kappa_eq')} rank {row.get('rank')} "
                         f"{row.get('refusal') or row.get('route')} ({row['seconds']} s)")
                if out:
                    write_document(out, document)
    return document


def main(argv=None):
    """``python tests/limit_certificate.py conditioning --out FILE [--cases a,b] [--meshes 0,1]``"""
    import argparse
    import sys

    parser = argparse.ArgumentParser(description="Limit-analysis certificate checker (WP-237c).")
    commands = parser.add_subparsers(dest="command", required=True)
    table = commands.add_parser("conditioning", help="kappa_eq at nominal scales on the gate meshes, or the refusal")
    table.add_argument("--out", required=True, help="JSON file to write")
    table.add_argument("--cases", help="comma-separated case names; default: the eight true-3D cases and the strips")
    table.add_argument("--meshes", help="comma-separated mesh indices; default: every listed mesh")
    table.add_argument("--dense-entries-max", type=float, default=DENSE_ENTRIES_MAX)
    table.add_argument("--sparse-rows-max", type=float, default=SPARSE_ROWS_MAX)
    args = parser.parse_args(argv)
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    document = conditioning_table(
        case_names=args.cases.split(",") if args.cases else None,
        meshes=[int(item) for item in args.meshes.split(",")] if args.meshes else None, out=args.out,
        echo=lambda line: print(line, flush=True), dense_entries_max=args.dense_entries_max, sparse_rows_max=args.sparse_rows_max)
    refused = sum(1 for row in document["rows"] if row["kappa_eq"] is None)
    print(f"{len(document['rows'])} systems, {refused} refusals, written to {args.out}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
