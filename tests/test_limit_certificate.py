"""WP-237c: tests of the independent certificate checker, ``tests/limit_certificate.py``.

The checker is written from the frozen contract alone. These tests pin its tables to the contract test, compare its
operators with the contract's convention helpers (which use other routes), run every committed valid fixture and
every negative fixture through the full procedure, and read the checker's certificates back through the contract's
validators and case evaluator. They also hold the review probes: a nearly dependent row block, a von Mises opening
with the normal-jump mutant, final checks that must refuse, a restrained component, capacity refusals, and the method
report without which no certificate reaches a gate. ``tests/limit_conditioning_report.json`` is the committed output
of ``python tests/limit_certificate.py conditioning``.

Uses the standard library, numpy, scipy and pytest.
"""
import copy
import itertools
import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

import limit_altered_problems as altered
import limit_certificate as lc
import test_limit_contract as ct

pytestmark = pytest.mark.zone_a

DATA = ct.DATA
CASES = ct.parse_cases()
T = ct.TOLERANCES
NO_FOOTING = np.zeros((0, 6))


# ---------------------------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------------------------

def stored(name, formulation, mesh=0):
    problem, arrays = ct.load_document(DATA / f"{ct.case_stem(name, mesh)}.problem.json")
    result, fields = ct.load_document(DATA / f"{ct.record_stem(name, formulation, mesh)}.result.json")
    return problem, arrays, result, fields


def make_result(name, problem, arrays, bound, value, fields, formulation, mesh=0, **extra):
    """A result document of an analytic producer, valid by the contract's validator. The hash is the contract's."""
    fields = {key: np.asarray(item, dtype="<f8") for key, item in fields.items()}
    doc = ct._result(name, problem, bound, value, fields, formulation, mesh)
    doc.update(extra)
    doc["result_sha256"] = ct.document_hash(doc, fields, "result_sha256")
    ct.validate_result(doc, fields, problem, arrays)
    return doc, fields


def upper_result(name, problem, arrays, velocity, footing, formulation, mesh=0, **more):
    """An Upper result whose value is that of its field, computed by the contract's fixture tooling."""
    broken = formulation == ct.JUMP_ID
    field = velocity[arrays["tets"]] if broken and velocity.ndim == 2 else velocity
    fields = {"element_velocity" if broken else "velocity": field, "footing_velocity": footing, **more}
    value = ct.fixture_upper_value(problem, arrays, field, footing)
    # Amendment 1, item 2: value is the field value; objective is c^T x = D - W0.
    return make_result(name, problem, arrays, "upper", value, fields, formulation, mesh,
                       objective=ct.fixture_upper_objective(problem, arrays, field, footing))


def lower_result(name, problem, arrays, value, sigma, mesh=0, extra_fields=None, **extra):
    fields = {"sigma": sigma, "resultant": ct.fixture_resultant(problem, arrays, sigma), **(extra_fields or {})}
    return make_result(name, problem, arrays, "lower", value, fields, ct.LOWER_ID, mesh, **extra)


def certified(problem, arrays, result, fields, **options):
    """Run the checker and read its certificate and method report back through the contract: valid, real and
    gate-admissible, and not gate-admissible without the report."""
    outcome = lc.check(problem, arrays, result, fields, **options)
    assert outcome.refusal is None, outcome.refusal
    certificate, method = outcome.certificate, outcome.method
    assert certificate["reasons"] == [], certificate["reasons"]
    ct.validate_certificate(certificate, problem, arrays, result)
    ct.validate_method_report(method, certificate, problem, result, fields, arrays)
    assert lc.method_failures(certificate, method, fields) == []
    form = ct.query_by_id(problem, result["query_id"])["form"]
    # Amendment 2, m1: on the gate path the result's arrays are supplied and hash-checked; a report that names them
    # (an interior field from the result, or a face Z) counts only with them.
    assert ct.gate_admissible(certificate, form, method, result_arrays=fields)
    assert lc.gate_admissible(certificate, form, method, fields, result)
    needs = ct.method_needs_result_arrays(method)
    assert lc.method_needs_result_arrays(method) == needs
    assert ct.gate_admissible(certificate, form, method) == (not needs) == lc.gate_admissible(certificate, form, method)
    assert not lc.gate_admissible(certificate, form, method, fields), "arrays without the result cannot be hash-checked"
    assert not ct.gate_admissible(certificate, form) and not lc.gate_admissible(certificate, form), "no report, no gate"
    assert certificate["checker"]["name"] == lc.CHECKER_NAME and outcome.passed is None
    return outcome


def estimate(problem, arrays, result, fields, code, **options):
    """Run the checker and require an estimate with exactly one reason code."""
    outcome = lc.check(problem, arrays, result, fields, **options)
    return is_estimate(outcome, code)


def is_estimate(outcome, code):
    certificate = outcome.certificate
    assert outcome.refusal is None and certificate["classification"] == "estimate" and certificate["reasons"] == [code], certificate["reasons"]
    assert certificate["value_certified"] is None and certificate["floor"] is None
    if outcome.method is not None:
        ct.validate_method_report(outcome.method, certificate)
    assert not ct.gate_admissible(certificate, method=outcome.method) and not lc.gate_admissible(certificate, method=outcome.method)
    return outcome


def refused_final(problem, arrays, result, fields, code):
    """The final check alone must refuse the stored field with exactly one code."""
    outcome = lc.final_check(problem, arrays, result, fields)
    assert outcome.passed is False
    return is_estimate(outcome, code)


def passes_final(problem, arrays, result, fields):
    """A final check that finds nothing gives a verdict and no certificate of any kind."""
    outcome = lc.final_check(problem, arrays, result, fields)
    assert outcome.passed is True and outcome.certificate is None and outcome.method is None and not outcome.certified
    return outcome


def case_problem(name, mesh=0):
    return ct.build_case_problem(CASES[name], mesh)


def exact_fields(name, arrays):
    """Analytic fields of interface 16 on any mesh of a case: (value, sigma, velocity, footing velocity)."""
    x = arrays["nodes"]
    sigma = np.zeros((len(arrays["tets"]), 4, 6))
    velocity = np.zeros_like(x)
    if name == "vm_uniaxial_tension":
        sigma[..., 0] = ct.S3
        velocity[:, 0], velocity[:, 1], velocity[:, 2] = x[:, 0], -0.5 * x[:, 1], -0.5 * x[:, 2]
        return ct.S3, sigma, velocity, NO_FOOTING
    if name in ("vm_plate_shear", "vm_plate_shear_offset_ref"):
        sigma[..., 3] = 1.0
        velocity[:, 0] = x[:, 1]
        return 1.0, sigma, velocity, np.array([[1.0, 0, 0, 0, 0, 0]])
    if name == "dp_hydrostatic_tension":
        sigma[..., :3] = 1.0 / 0.6
        return 1.0 / 0.6, sigma, x.copy(), NO_FOOTING
    raise KeyError(name)


# ---------------------------------------------------------------------------------------------
# The checker's tables are the frozen ones
# ---------------------------------------------------------------------------------------------

def test_tables_match_the_frozen_contract():
    assert lc.TOLERANCES == ct.TOLERANCES
    assert lc.TAU_EQ == ct.tau_eq() == 64.0 * 2.0 ** -53
    assert set(lc.CHECK_KEYS) == ct.CHECK_KEYS and set(lc.REASON_CODES) == ct.REASON_CODES
    assert lc.CONVENTIONS == ct.CONVENTIONS
    assert (lc.EDGES, lc.FACET_VERTICES, lc.FACET_NODES) == (ct.EDGES, ct.FACET_VERTICES, ct.FACET_NODES)
    assert (lc.LOWER_ID, lc.CONTROL_ID, lc.JUMP_ID) == (ct.LOWER_ID, ct.CONTROL_ID, ct.JUMP_ID)
    assert {lc.SCHEMA_FIXTURE_CHECKER, lc.PROCEDURE_DEMO_CHECKER} == ct.NON_GATE_CHECKERS
    assert (lc.FORMAT_METHOD, lc.FORMAT_REFUSAL) == (ct.FORMAT_METHOD, ct.FORMAT_REFUSAL)
    assert set(lc.KAPPA_SVD_METHODS) == ct.KAPPA_SVD_METHODS and set(lc.KAPPA_EIGEN_METHODS) == ct.KAPPA_EIGEN_METHODS
    assert set(lc.DEPENDENT_ROUTES) == ct.DEPENDENT_ROUTES and set(lc.INTERIOR_SOURCES) == ct.INTERIOR_SOURCES
    assert set(lc.DOMAIN_CLAIMS) == set(ct.DOMAIN_CLAIMS) and set(lc.ETA_ROUTES) == ct.ETA_ROUTES
    assert set(lc.WITHDRAWN_CHECKERS) == ct.WITHDRAWN_CHECKERS
    assert set(lc.REFUSAL_KINDS) == ct.REFUSAL_KINDS and set(lc.REFUSAL_STAGES) == ct.REFUSAL_STAGES
    assert lc.CHECKER_NAME not in ct.NON_GATE_CHECKERS


def test_tolerance_table_is_the_one_printed_in_the_interface():
    text = ct.INTERFACE.read_text(encoding="utf-8")
    for name, value in lc.TOLERANCES.items():
        row = [line for line in text.splitlines() if line.startswith(f"| `{name}` |")]
        assert len(row) == 1 and float(row[0].split("|")[2]) == value, name


def test_hash_is_the_frozen_one():
    doc = {"b": [1, None, True], "a": "x"}
    arrays = {"v": np.array([0.5, -0.0], dtype="<f8")}
    assert lc.document_hash(doc, arrays, "h") == "bba0e8c06001808c4f198c1956e7d81423a19daf45369b633cfc14b0c9f12a46"
    for path in sorted(DATA.glob("*.problem.json")) + sorted(DATA.glob("*.result.json")):
        key = "problem_sha256" if path.name.endswith("problem.json") else "result_sha256"
        loaded, arrays = lc.load_document(path)
        assert lc.document_hash(loaded, arrays, key) == loaded[key] == ct.document_hash(loaded, arrays, key), path.name


def test_quadrature_tables_come_out_of_the_monomial_formula():
    np.testing.assert_allclose(lc.volume_weights(), [-1 / 20] * 4 + [1 / 5] * 6, rtol=1e-15)
    np.testing.assert_allclose(lc.facet_work_table(), ct.facet_work_table(1.0), rtol=1e-14)
    np.testing.assert_allclose(lc.traction_moment_weights(), (np.ones((3, 3)) + np.eye(3)) / 12.0, rtol=1e-15)
    nodal = np.random.default_rng(0).normal(size=(6, 3))
    np.testing.assert_allclose(lc.bernstein_map() @ nodal, ct.bernstein_from_nodal(nodal), rtol=1e-15)


# ---------------------------------------------------------------------------------------------
# L0: operators rebuilt from the problem, against the contract's helpers on an unstructured mesh
# ---------------------------------------------------------------------------------------------

@pytest.fixture(scope="module")
def gate_model():
    problem, arrays = case_problem("upper3d_fixed_phi10", 0)
    return problem, arrays, lc.Model(problem, arrays)


def test_geometry_by_the_facet_route_matches_the_inverse_route(gate_model):
    _, arrays, model = gate_model
    nodes, tets = arrays["nodes"], arrays["tets"]
    for e in range(0, model.n_elements, 7):
        grads, volume = ct.tet_gradients(nodes[tets[e][:4]])
        np.testing.assert_allclose(model.grad[e], grads, rtol=1e-11, atol=1e-13)
        assert model.volume[e] == pytest.approx(volume, rel=1e-13)
        for f in range(4):
            normal, area = ct.facet_geometry(nodes[tets[e][:4]], f)
            np.testing.assert_allclose(model.normal[e, f], normal, atol=1e-14)
            assert model.area[e, f] == pytest.approx(area, rel=1e-13)
        for m in range(4):
            np.testing.assert_allclose(model.dn[e, m], ct.p2_gradients_at_vertex(grads, m), rtol=1e-11, atol=1e-12)
    interior, exterior = ct.mesh_facets(tets)
    assert [tuple(row) for row in model.ext.tolist()] == exterior
    mine = [((int(a), int(b)), (int(c), int(d))) for (a, b), (c, d) in zip(model.int_minus, model.int_plus)]
    assert mine == interior


def test_interior_facet_nodes_are_matched_by_node_id(gate_model):
    _, arrays, model = gate_model
    tets = arrays["tets"]
    e1, e2 = model.int_minus[:, 0], model.int_plus[:, 0]
    np.testing.assert_array_equal(tets[e1[:, None], model.int_local_minus], tets[e2[:, None], model.int_local_plus])


def test_principal_routes_match_the_invariant_routes(gate_model):
    _, arrays, model = gate_model
    rng = np.random.default_rng(1)
    sigma = rng.normal(size=(40, 6))
    for alpha, k in ((0.0, 1.0), (0.2, 0.3)):
        np.testing.assert_allclose(lc.principal_yield(sigma, k, alpha), [ct.yield_value(s, k, alpha) for s in sigma], atol=1e-13)
    field = rng.normal(size=(model.n_elements, 10, 3))
    theta, enorm, dnorm, _ = lc.strain_rates(model, field)
    nodes, tets = arrays["nodes"], arrays["tets"]
    for e in range(0, model.n_elements, 11):
        for m in range(4):
            d = ct.strain_rate_at_vertex(nodes[tets[e]], field[e], m)
            expected = ct.strain_split(d)
            assert theta[e, m] == pytest.approx(expected[0], abs=1e-11)
            assert enorm[e, m] == pytest.approx(expected[1], rel=1e-11)
            assert dnorm[e, m] == pytest.approx(math.sqrt(d[:3] @ d[:3] + 0.5 * d[3:] @ d[3:]), rel=1e-11)


def test_lower_rows_vanish_on_a_linear_equilibrated_stress_field(gate_model):
    problem, arrays, model = gate_model
    query = lc.Query(model, problem["queries"][0])
    system = lc.LowerSystem(model, query)
    # sigma = G z with constant divergence d: sigma_zz = c z, sigma_zx = s y. div = (0, 0, c).
    x = model.x
    sigma = np.zeros((model.n_elements, 4, 6))
    sigma[..., 2] = 0.7 * x[..., 2]
    sigma[..., 5] = -0.3 * x[..., 1]
    residual = system.matrix @ system.pack(0.0, sigma) - system.rhs
    equilibrium = residual[system.kinds == "equilibrium"].reshape(-1, 3)
    np.testing.assert_allclose(equilibrium, np.tile([0.0, 0.0, 0.7], (model.n_elements, 1)), atol=1e-12)
    np.testing.assert_allclose(residual[system.kinds == "continuity"], 0.0, atol=1e-12)


def test_footing_resultant_operator_is_exact_for_linear_traction(gate_model):
    problem, arrays, model = gate_model
    query = lc.Query(model, problem["queries"][0])
    system = lc.LowerSystem(model, query)
    # sigma_zz = a + b x + c y on the footing z = 0, [-0.5, 0.5]^2, normal +z, x_ref at the origin.
    a, b, c = -2.0, 0.6, -0.4
    x = model.x
    sigma = np.zeros((model.n_elements, 4, 6))
    sigma[..., 2] = a + b * x[..., 0] + c * x[..., 1]
    resultant = (system.resultant @ system.pack(0.0, sigma)).reshape(1, 6)
    # F_z = a; M = int r x t = (c/12, -b/12, 0) for the unit square.
    np.testing.assert_allclose(resultant[0], [0, 0, a, c / 12.0, -b / 12.0, 0], atol=1e-13)
    np.testing.assert_allclose(resultant, ct.fixture_resultant(problem, arrays, sigma), atol=1e-13)


def test_rigid_motion_has_no_strain_and_exact_gravity_work():
    case = CASES["gravity_work_rigid_motion"]
    probe = case["probe"]
    for mesh in range(len(case["mesh"])):
        vertices, tet4 = ct.case_tet4(case, mesh)
        nodes, tets = ct.tet10_from_tet4(vertices, tet4)
        problem, arrays = case_problem("vm_uniaxial_tension", 0)
        problem = copy.deepcopy(problem)
        problem["regions"][0]["b1"] = case["regions"][0]["b0"]
        _, exterior = ct.mesh_facets(tets)
        arrays = {"nodes": nodes, "tets": tets, "element_region": np.zeros(len(tets), dtype="<i8"),
                  "facets": np.array(exterior, dtype="<i8"), "facet_set": np.arange(len(exterior), dtype="<i8") % 6,
                  "t0": np.zeros((len(exterior), 3, 3)), "t1": np.zeros((len(exterior), 3, 3))}
        for item in problem["boundary_sets"]:
            item["kind"] = "free"
        model = lc.Model(problem, arrays)
        velocity = np.array(probe["u"]) + np.cross(np.array(probe["w"]), nodes - np.array(probe["about"]))
        field = velocity[tets]
        theta, enorm, dnorm, _ = lc.strain_rates(model, field)
        assert max(np.abs(theta).max(), enorm.max(), dnorm.max()) < 1e-14
        work, _, _ = lc.work_rate(model, field, NO_FOOTING, model.b1, model.t1, None)
        assert work == pytest.approx(case["target"], rel=T["TOL_VALUE_MATCH"] * 1e-6)


def test_rigid_footing_rows_and_the_power_identity(gate_model):
    """Interface 6: v = u + w x (x - x_ref) meets the footing rows, has no jump, and int t . v dA = R^T V."""
    problem, arrays, model = gate_model
    query = lc.Query(model, problem["queries"][0])
    motion = np.array([[0.3, -0.2, 0.5, 0.11, -0.07, 0.23]])
    for formulation in (ct.CONTROL_ID, ct.JUMP_ID):
        system = lc.UpperSystem(model, query, formulation)
        velocity = motion[0, :3] + np.cross(motion[0, 3:], system.key_x - model.x_ref[0])
        x = system.pack(velocity, motion)
        residual = system.matrix @ x - system.rhs
        np.testing.assert_allclose(residual[system.kinds == "footing"], 0.0, atol=1e-14)
        assert np.sum(system.kinds == "footing") == 3 * len(system.footing_keys[0])
        flipped = system.pack(velocity, motion * np.array([1, 1, 1, -1, -1, -1]))
        assert np.max(np.abs((system.matrix @ flipped - system.rhs)[system.kinds == "footing"])) > 0.05, "the sign of w is seen"
        field = system.element_field(x)
        assert lc.strain_rates(model, field)[2].max() < 1e-13
        if formulation == ct.JUMP_ID:
            assert np.max(np.abs(lc.nodal_jumps(model, field))) < 1e-14
    # A linear traction on the footing: its power on the rigid motion, by the P2 facet table, against R^T V.
    lower = lc.LowerSystem(model, query)
    sigma = np.zeros((model.n_elements, 4, 6))
    xv = model.x
    sigma[..., 2] = -2.0 + 0.6 * xv[..., 0] - 0.4 * xv[..., 1]
    sigma[..., 5] = 0.3 + 0.2 * xv[..., 1]
    sigma[..., 4] = -0.1 * xv[..., 0]
    resultant = (lower.resultant @ lower.pack(0.0, sigma)).reshape(1, 6)
    power = 0.0
    for row in np.nonzero(model.facet_footing == 0)[0]:
        e, f = model.ext[row]
        traction = np.einsum("cv,iv->ic", lc.traction_matrix(model.ext_normal[row]), sigma[e, list(lc.FACET_VERTICES[f])])
        nodal = field[e, list(lc.FACET_NODES[f])]
        power += model.ext_area[row] * np.einsum("ic,ij,jc->", traction, lc.facet_work_table(), nodal)
    assert power == pytest.approx(float(np.sum(resultant * motion)), rel=1e-12)


def test_malformed_documents_are_refused_not_certified():
    problem, arrays, result, fields = stored("vm_plate_shear", ct.LOWER_ID)
    broken = copy.deepcopy(problem)
    del broken["queries"][0]["F1"]
    broken["problem_sha256"] = ct.document_hash(broken, arrays, "problem_sha256")
    moved = dict(result, problem_sha256=broken["problem_sha256"])
    moved["result_sha256"] = ct.document_hash(moved, fields, "result_sha256")
    with pytest.raises(lc.Refusal) as error:
        lc.check(broken, arrays, moved, fields)
    assert error.value.code == "missing_key"
    short = dict(arrays, facets=arrays["facets"][:-1], facet_set=arrays["facet_set"][:-1], t0=arrays["t0"][:-1], t1=arrays["t1"][:-1])
    with pytest.raises(lc.Refusal) as error:
        lc.check(problem, short, result, fields)
    assert error.value.code == "facets_mismatch", "an exterior facet left out of the list would drop its boundary condition"
    wrong = dict(fields, sigma=fields["sigma"][:, :3])
    estimate(problem, arrays, result, wrong, "hash_mismatch")
    rehashed = dict(result)
    rehashed["result_sha256"] = ct.document_hash(rehashed, wrong, "result_sha256")
    with pytest.raises(lc.Refusal) as error:
        lc.check(problem, arrays, rehashed, wrong)
    assert error.value.code == "array_shape"


def test_tangent_basis_and_traction_operator_follow_the_interface():
    rng = np.random.default_rng(2)
    for normal in list(np.eye(3)) + [-np.eye(3)[0]] + [v / np.linalg.norm(v) for v in rng.normal(size=(5, 3))]:
        for mine, theirs in zip(lc.tangent_pair(normal), ct.tangent_basis(normal)):
            np.testing.assert_allclose(mine, theirs, atol=1e-15)
        np.testing.assert_array_equal(lc.traction_matrix(normal), ct.voigt_n(normal))


# ---------------------------------------------------------------------------------------------
# Equality machinery: literal zeros, row-normwise omega, conditioning
# ---------------------------------------------------------------------------------------------

def test_literal_zeros_run_to_a_fixed_point_and_skip_inhomogeneous_rows():
    import scipy.sparse as sp
    matrix = sp.csr_matrix(np.array([
        [1.0, 0, 0, 0, 0],      # x0 = 0
        [2.0, 3.0, 0, 0, 0],    # then x1 = 0
        [0, 1.0, 1.0, 1.0, 0],  # two entries remain: not literal
        [0, 0, 0, 0, 4.0],      # x4 = 5: inhomogeneous, not a literal zero
    ]))
    rhs = np.array([0.0, 0.0, 0.0, 5.0])
    np.testing.assert_array_equal(lc.literal_zeros(matrix, rhs), [True, True, False, False, False])


def test_omega_is_row_normwise_with_scales():
    import scipy.sparse as sp
    rng = np.random.default_rng(3)
    dense = rng.normal(size=(6, 9))
    rhs, x, scale = rng.normal(size=6), rng.normal(size=9), np.abs(rng.normal(size=9)) + 1.0
    assert lc.backward_error(sp.csr_matrix(dense), rhs, x, scale) == pytest.approx(ct.row_backward_error(dense, rhs, x, scale), rel=1e-13)
    # A homogeneous row of rounding-small entries is measured against its own size, with the scales (interface 17.1):
    # a componentwise form would put this row at 1 for every field.
    tiny = sp.csr_matrix(np.array([[1e-17, -1e-17, 0.0], [0.0, 0.0, 0.0]]))
    assert lc.backward_error(tiny, np.zeros(2), np.array([1.0, 1.0 - 1e-15, 0.0]), np.ones(3)) < lc.TAU_EQ
    # A row with nothing in it and a right side holds for no field; a row with zero denominator must be exact.
    assert lc.backward_error(sp.csr_matrix((1, 3)), np.array([1e-30]), np.zeros(3), np.ones(3)) == 1.0
    single = sp.csr_matrix(np.array([[1.0, 0.0, 0.0]]))
    assert lc.backward_error(single, np.zeros(1), np.array([1e-30, 0.0, 0.0]), np.zeros(3)) == math.inf
    assert lc.backward_error(single, np.zeros(1), np.zeros(3), np.zeros(3)) == 0.0


@pytest.mark.parametrize("name,formulation", [
    ("vm_plate_shear", ct.LOWER_ID), ("vm_plate_shear", ct.CONTROL_ID), ("vm_plate_shear", ct.JUMP_ID),
    ("tresca_strip_vm_thin_slab", ct.CONTROL_ID),
])
def test_both_conditioning_routes_prove_a_bound_and_every_skipped_row(name, formulation):
    problem, arrays = case_problem(name, 1 if name == "vm_plate_shear" else 0)
    dense = lc.conditioning_report(problem, arrays, "q", formulation)
    sparse = lc.conditioning_report(problem, arrays, "q", formulation, dense_entries_max=0)
    assert dense["method"] == "dense_svd" and sparse["method"] == "eigen_normal_rows"
    assert dense["refusal"] is None and sparse["refusal"] is None
    ratio = dense["kappa_estimate"]                          # the ratio of the computed singular values
    for report in (dense, sparse):
        assert report["kappa_eq"] == report["sigma_max_upper"] / report["sigma_min_lower"]
        assert ratio * (1.0 - 1e-9) <= report["kappa_eq"] <= T["TOL_KAPPA_CAP"], "a bound, never below the ratio"
        assert sum(proof["count"] for proof in report["proofs"]) == report["rows_skipped"] == report["n_rows"] - report["rank"]
        assert report["proofs"][0]["route"] == "shape_forced_zeros", "rows emptied by the literal zeros"
        assert report["proofs"][0]["count"] == report["n_rows"] - report["rows_with_entries"]
    assert dense["kappa_eq"] <= ratio * (1.0 + 1e-6) and sparse["kappa_eq"] <= 4.0 * ratio
    assert sparse["kappa_estimate"] == pytest.approx(ratio, rel=1e-6)
    assert sparse["rank"] == dense["rank"] and sparse["rows_skipped"] == dense["rows_skipped"]
    dependent = dense["proofs"][1]
    assert dependent["route"] == "dense_svd_blocks" and dependent["count"] > 0, "these systems have dependent rows"
    threshold = T["TOL_RANK"] * dense["sigma_max_upper"]
    assert dependent["residual_bound"] == dense["perturbation_bound"] <= threshold
    assert dense["sigma_min_lower"] > threshold + dependent["residual_bound"], "both separation checks of 17.1"
    assert dense["residual"] is None and dense["completeness"] is None
    basis = sparse["proofs"][1]
    assert basis["route"] == "null_space_basis" and basis["count"] == dependent["count"]
    assert 0.0 <= basis["residual_bound"] <= T["TOL_RANK"] * sparse["sigma_max_upper"]
    complete = sparse["completeness"]
    assert complete["route"] == "inertia" and complete["count_below"] == sparse["rows_skipped"]
    assert complete["shift"] > sparse["residual"] >= 0.0 and sparse["sigma_min_lower"] ** 2 <= complete["shift"] - sparse["residual"]


def near_dependent_block(perturbation):
    """A 60 by 60 block whose last row is a combination of the others plus a perturbation, among easy blocks."""
    import scipy.sparse as sp
    rng = np.random.default_rng(42)
    block = rng.normal(size=(60, 60))
    block[59] = rng.normal(size=59) @ block[:59] / 8.0 + perturbation * rng.normal(size=60)
    easy = [np.eye(60) + 0.1 * rng.normal(size=(60, 60)) for _ in range(5)]
    matrix = sp.block_diag([block] + easy, format="csr")
    n = matrix.shape[1]
    return matrix, np.zeros(matrix.shape[0]), np.ones(n), np.zeros(n, dtype=bool)


def test_near_dependent_block_is_never_counted_as_dependent_rows():
    """The review probe: a singular value of 1e-8 sigma_max gives an eigenvalue of the normal matrix that sits with
    the zeros. A count alone would call it a dependent row and bound kappa by the next singular value. No route
    proves it dependent at TOL_RANK, so the eigenvalue route refuses, and the dense route keeps it."""
    matrix, rhs, scale, zero = near_dependent_block(1e-7)
    dense = lc.Conditioning(matrix, rhs, scale, zero)
    assert dense.method == "dense_svd" and dense.rank == 360 and dense.rows_skipped == 0 and dense.proofs == []
    assert 1e6 < dense.kappa < 1e10, "the block is nearly dependent, not dependent"
    sparse = lc.Conditioning(matrix, rhs, scale, zero, dense_entries_max=0)
    assert sparse.kappa is None and sparse.rank is None and sparse.method is None
    assert sparse.refusal["kind"] == "conditioning" and sparse.refusal["stage"] == "dependent_rows"
    assert "above the rank threshold" in sparse.refusal["detail"], "its best null vector misses TOL_RANK sigma_max by decades"
    # The same block with the row exactly dependent: one dependent row is proved, and the bound holds.
    matrix, rhs, scale, zero = near_dependent_block(0.0)
    dense = lc.Conditioning(matrix, rhs, scale, zero)
    sparse = lc.Conditioning(matrix, rhs, scale, zero, dense_entries_max=0)
    assert dense.rank == 359 == sparse.rank and sparse.rows_skipped == 1 == dense.rows_skipped
    assert dense.proofs == [{"route": "dense_svd_blocks", "count": 1, "residual_bound": dense.perturbation}]
    assert [proof["route"] for proof in sparse.proofs] == ["null_space_basis"] and "1 row blocks" in sparse.text
    assert dense.estimate <= dense.kappa <= sparse.kappa <= 4.0 * dense.estimate
    # When the block is too large to decompose, subspace iteration gives the basis.
    basis = lc.Conditioning(matrix, rhs, scale, zero, dense_entries_max=0, block_entries_max=100)
    assert basis.rank == 359 and "subspace iteration" in basis.text and dense.estimate <= basis.kappa <= 4.0 * dense.estimate
    assert basis.proofs[0]["residual_bound"] <= T["TOL_RANK"] * basis.sigma_max_upper
    # That basis does not rescue the nearly dependent block either.
    matrix, rhs, scale, zero = near_dependent_block(1e-7)
    near = lc.Conditioning(matrix, rhs, scale, zero, dense_entries_max=0, block_entries_max=100)
    assert near.kappa is None and near.refusal["kind"] == "conditioning" and near.refusal["stage"] == "dependent_rows"
    # With neither a decomposable block nor room for a basis, the refusal is one of capacity.
    room = lc.NULL_BASIS_ENTRIES_MAX
    try:
        lc.NULL_BASIS_ENTRIES_MAX = 10.0
        matrix, rhs, scale, zero = near_dependent_block(0.0)
        none = lc.Conditioning(matrix, rhs, scale, zero, dense_entries_max=0, block_entries_max=100)
        assert none.kappa is None and none.refusal["kind"] == "capacity" and none.refusal["stage"] == "dependent_rows"
    finally:
        lc.NULL_BASIS_ENTRIES_MAX = room


def grid_laplacian(n):
    """The 7-point Laplacian of an n^3 grid: a sparse, mesh-like symmetric positive definite matrix."""
    import scipy.sparse as sp
    one = sp.identity(n, format="csr")
    path = sp.diags([-np.ones(n - 1), 2.0 * np.ones(n), -np.ones(n - 1)], [-1, 0, 1], format="csr")
    return (sp.kron(sp.kron(path, one), one) + sp.kron(sp.kron(one, path), one) + sp.kron(sp.kron(one, one), path)).tocsc()


def test_nested_dissection_separates_every_subtree():
    """A2: the order is a permutation, the tree is in postorder, and no edge joins two nodes of which neither is an
    ancestor of the other: the property that lets each front hold only its own and its ancestors' unknowns."""
    matrix = grid_laplacian(9)
    perm, tree = lc.nested_dissection(matrix, leaf=16)
    assert sorted(perm.tolist()) == list(range(matrix.shape[0])) and len(tree) > 10
    assert tree[0][0] == 0 and tree[-1][1] == matrix.shape[0]
    assert all(tree[t][1] == tree[t + 1][0] for t in range(len(tree) - 1)), "contiguous ranges"
    assert all(parent > t for t, (_, _, parent) in enumerate(tree) if parent >= 0), "children precede their parent"
    node = np.empty(matrix.shape[0], dtype=np.int64)
    for t, (start, stop, _) in enumerate(tree):
        node[start:stop] = t

    def ancestors(t):
        chain = {t}
        while tree[t][2] >= 0:
            t = tree[t][2]
            chain.add(t)
        return chain
    permuted = matrix[perm][:, perm].tocoo()
    for i, j in zip(node[permuted.row], node[permuted.col]):
        assert i in ancestors(j) or j in ancestors(i)


def graph_matrix(n, i, j):
    """The matrix of a graph with the edges (i, j): -1 on each edge, and on the diagonal 1 more than its row needs to dominate."""
    import scipy.sparse as sp
    half = sp.csr_matrix((-np.ones(len(i)), (i, j)), shape=(n, n))
    whole = half + half.T
    return (whole + sp.diags(np.asarray(abs(whole).sum(axis=1)).reshape(-1) + 1.0)).tocsc()


def symmetric_patterns():
    """Symmetric positive definite matrices whose graphs are of every kind an order has to take, by name."""
    import scipy.sparse as sp
    rng, line = np.random.default_rng(8), np.arange(149)
    path, grid, clique = graph_matrix(150, line, line + 1), grid_laplacian(4), graph_matrix(50, *np.triu_indices(50, 1))
    hub = np.concatenate([line, np.full(149, 70)]), np.concatenate([line + 1, np.delete(np.arange(150), 70)])
    six = (np.concatenate([np.repeat(np.arange(70, 160), 6), np.arange(70, 159)]),
           np.concatenate([np.tile(np.arange(64, 70), 90), np.arange(71, 160)]))
    zeros = path.tocoo()                       # stored zeros are no entries: these would join the two halves of the path
    zeros = (np.concatenate([zeros.data, np.zeros(100)]), (np.concatenate([zeros.row, line[:50], line[:50] + 100]),
                                                           np.concatenate([zeros.col, line[:50] + 100, line[:50]])))
    out = {
        "empty": sp.csc_matrix((0, 0)), "one vertex": sp.identity(1, format="csc"), "no edges": sp.identity(150, format="csc"),
        "complete": graph_matrix(150, *np.triu_indices(150, 1)), "path": path, "stored zeros": sp.csc_matrix(zeros, shape=(150, 150)),
        "long and thin": sp.kronsum(graph_matrix(50, line[:49], line[:49] + 1), graph_matrix(3, [0, 1], [1, 2]), format="csc"),
        "star": graph_matrix(150, np.zeros(149, dtype=int), line + 1), "star, centre last": graph_matrix(150, np.full(149, 149), line),
        "disconnected": sp.block_diag([grid, sp.identity(20), clique, path, clique], format="csc"),
        "two cliques and a bridge": (sp.block_diag([clique] * 3) + graph_matrix(150, [3, 70], [90, 120])).tocsc(),
        "three rows at each vertex": (sp.kron(grid, np.ones((3, 3))) + 20.0 * sp.identity(192)).tocsc(),
        "a hub": graph_matrix(150, *hub),
        "rows that share six unknowns": (sp.block_diag([grid, 7.0 * sp.identity(96)]) + graph_matrix(160, *six)).tocsc(),
    }
    for degree in (1, 2, 4):
        out[f"random, {degree} edges a vertex"] = graph_matrix(150, rng.integers(0, 150, 150 * degree), rng.integers(0, 150, 150 * degree))
    return out


def assert_separated(matrix, order):
    """The one fact that the factorisation takes from an order, read from the entries of ``matrix`` itself: strike out the
    rows of a node and of its ancestors, and no entry joins the pieces below the node to anything else, nor to each other."""
    perm, tree = order
    n = matrix.shape[0]
    assert sorted(perm.tolist()) == list(range(n))
    entry = matrix.toarray()[np.ix_(perm, perm)] != 0.0
    first = [start for start, _, _ in tree]
    for t, (start, stop, parent) in enumerate(tree):
        assert start == (tree[t - 1][1] if t else 0) < stop and (parent == -1 or parent > t), "contiguous ranges in postorder"
        if parent >= 0:
            first[parent] = min(first[parent], first[t])
    assert n == (tree[-1][1] if tree else 0)
    for t, (_, stop, parent) in enumerate(tree):
        other = np.ones(n, dtype=bool)
        other[first[t]: stop] = False
        while parent >= 0:
            other[tree[parent][0]: tree[parent][1]] = False
            parent = tree[parent][2]
        assert not entry[first[t]: stop][:, other].any(), t


@pytest.mark.parametrize("split", ["cut_split", "level_split"])
def test_no_entry_joins_two_separated_pieces(split):
    """0.3.2: both orders, on every kind of pattern and down to leaves of one vertex. The order repeats, and the factor in it
    multiplies back to the whole matrix, so no entry was lost."""
    split = getattr(lc, split)
    for name, matrix in symmetric_patterns().items():
        small, again = lc.nested_dissection(matrix, 4, split), lc.nested_dissection(matrix.copy(), 4, split)
        assert np.array_equal(small[0], again[0]) and small[1] == again[1], (name, "the order repeats")
        for order in (small, lc.nested_dissection(matrix, split=split)):
            assert_separated(matrix, order)
        if matrix.shape[0]:
            factor = lc.FrontalLDL(matrix, small)
            lower, whole = factor.lower_factor().toarray(), matrix.toarray()
            error = lower @ np.diag(factor.d) @ lower.T - whole[np.ix_(factor.perm, factor.perm)]
            assert np.abs(error).max() <= 1e-12 * np.abs(whole).max() and factor.negative == 0, name
    path, zeros = (lc.nested_dissection(symmetric_patterns()[name], 4, split) for name in ("path", "stored zeros"))
    assert np.array_equal(path[0], zeros[0]) and path[1] == zeros[1], "a stored zero is no edge"


def test_entry_on_one_side_of_the_diagonal_is_an_edge():
    """0.3.2: a sum of products can round to zero on one side of the diagonal and not on the other. The order is that of the
    symmetric pattern whichever side is left, for one entry and for all of them, so no piece hides an entry from another. The
    factor is that of the entries on and below the diagonal, the ones that the symbolic pass has counted."""
    import scipy.sparse as sp
    rng = np.random.default_rng(3)
    for name, matrix in symmetric_patterns().items():
        whole, below = sp.coo_matrix(matrix), np.tri(*matrix.shape, dtype=bool)
        either = rng.random(matrix.shape) < 0.5
        expected = [lc.nested_dissection(matrix, 4, split) for split in (lc.cut_split, lc.level_split)]
        for gone in (below, np.where(below, ~either.T, either)):            # one side of each pair, the lower one or either
            side = whole.copy()
            side.data[(whole.row != whole.col) & gone[whole.row, whole.col]] = 0.0
            side = side.tocsc()                                                                 # the zeros stay stored
            for split, one in zip((lc.cut_split, lc.level_split), expected):
                order = lc.nested_dissection(side, 4, split)
                assert np.array_equal(order[0], one[0]) and order[1] == one[1], name
                if matrix.shape[0]:
                    factor = lc.FrontalLDL(side, order)
                    lower, read = factor.lower_factor().toarray(), np.tril(side.toarray()[np.ix_(factor.perm, factor.perm)])
                    error = lower @ np.diag(factor.d) @ lower.T - read - np.tril(read, -1).T
                    assert np.abs(error).max() <= 1e-12 * np.abs(read).max() and factor.negative == 0, name


def test_splitting_rules_on_graphs_drawn_by_hand(monkeypatch):
    """0.3.2: each rule picks what its docstring says. A poorer pick would be valid too, and cost memory only."""
    def edges(n, i, j):
        return (graph_matrix(n, i, j) < 0.0).astype(float).tocsr()
    # Level sets: every member of a layer is joined to the whole next layer, but for the first member of the smallest layer
    # of the middle third, unless it is the only one. It does not touch the far side and stays out of the separator.
    for widths, smallest in (((1, 2, 5, 4, 3, 4, 2, 1), 4), ((1, 1, 1), 1), ((1, 6, 4), 1)):
        layer = np.repeat(np.arange(len(widths)), widths)
        touches = layer == smallest
        touches[np.argmax(touches)] = widths[smallest] == 1
        joined = (layer[:, None] + 1 == layer) & (touches | (layer != smallest))[:, None]
        separator, far = lc.level_split(edges(len(layer), *np.nonzero(joined)))
        assert np.array_equal(separator, touches) and np.array_equal(far, layer > smallest), widths
    # Smallest cut: a path 0 .. 20 with a side branch at 4. The branch and the vertex 15 are pairs with one closed
    # neighbourhood each. By "hops from one end minus hops from the other" the branch stands beside 4, although it is
    # further from both ends. A vertex on the boundary of a quarter of the 24 belongs to it.
    path, twins = np.arange(20), [(14, 21), (21, 16), (15, 21), (4, 22), (4, 23), (22, 23)]
    seen, real = [], lc.smallest_cut
    monkeypatch.setattr(lc, "smallest_cut", lambda *args: seen.append(args[1:]) or real(*args))
    separator, _ = lc.cut_split(edges(24, *np.concatenate([np.column_stack([path, path + 1]), twins]).T))
    (weight, near, far), = seen
    assert weight.tolist() == [1] * 15 + [2] + [1] * 5 + [2], "21 is one with 15, and the branch is the last vertex"
    assert np.nonzero(near)[0].tolist() == [0, 1, 2, 3, 4, 21] and np.nonzero(far)[0].tolist() == [15, 16, 17, 18, 19, 20]
    assert separator.sum() == 1 and 4 < np.nonzero(separator)[0][0] < 15
    # Balance: a cut that leaves more than 95 % of the piece on one side is refused, and the piece stays one front.
    line = graph_matrix(100, np.arange(99), np.arange(1, 100))
    for at, nodes in ((95, 3), (96, 1), (4, 3), (3, 1)):
        _, tree = lc.nested_dissection(line, 96, lambda piece: (np.arange(100) == at, np.arange(100) > at))
        assert len(tree) == nodes, at


def test_predicted_peak_counted_by_hand():
    """0.3.2: the number that chooses the order and that the memory guard reads. During the fronts it is 8 bytes for each number
    of the factor so far, of the updates that wait, and of three squares of the front; at the end 8 for each number of the
    factor and 12 more for each of the largest height."""
    def peak(matrix, tree):
        return lc.symbolic_pass(lc.sp.csc_matrix(matrix), (np.arange(len(matrix)), tree))[-1]
    assert peak(np.ones((150, 150)), [(0, 150, -1)]) == 8 * 3 * 150 ** 2
    # Two leaves of 2 rows under a root of 4. Each leaf is a front of 6: it leaves 2 x 6 numbers and an update of 4 x 4.
    fork = np.ones((8, 8))
    fork[:2, 2:4] = fork[2:4, :2] = 0.0
    assert peak(fork, [(0, 2, 2), (2, 4, 2), (4, 8, -1)]) == 8 * (2 * 6 + 4 * 4 + 3 * 6 ** 2), "at the second leaf"
    assert peak(np.eye(10), [(k, k + 1, -1) for k in range(10)]) == 8 * 10 + 12 * 10, "one height holds all"


def test_smallest_cut_is_the_lightest_that_separates():
    """0.3.2: against every subset of the band, on small graphs with weights. A near vertex that touches the far part is in the
    band; without that nothing would separate the two. Weights beyond the 32-bit integers of the flow give no cut."""
    import scipy.sparse as sp
    rng = np.random.default_rng(12)
    n, moved, none = 11, 0, 0
    near, far = np.arange(n) < 3, np.arange(n) >= n - 3

    def separates(edges, cut, start):
        reach = start.copy()
        for _ in range(n):
            reach |= edges[reach].any(axis=0) & ~cut
        return not (reach & far).any()
    for _ in range(80):
        edges = np.triu(rng.random((n, n)) < rng.choice([0.12, 0.25, 0.4]), 1)
        edges, weight = edges | edges.T, rng.integers(1, 6, n)
        inside = near & ~edges[far].any(axis=0)
        found = lc.smallest_cut(sp.csr_matrix(edges.astype(float)), weight, near, far)
        moved += int(near.sum() - inside.sum())
        if not inside.any():
            none += 1
            assert found is None
            continue
        band = np.nonzero(~inside & ~far)[0]
        subsets = ((np.arange(2 ** len(band))[:, None] >> np.arange(len(band))) & 1).astype(bool)
        lightest = min(int(weight[band[chosen]].sum()) for chosen in subsets
                       if separates(edges, np.isin(np.arange(n), band[chosen]), inside))
        cut, beyond = found
        assert separates(edges, cut, inside) and int(weight[cut].sum()) == lightest
        assert not (cut & (inside | far)).any() and not (beyond & (inside | cut)).any() and beyond[far].all()
        assert not edges[beyond][:, ~beyond & ~cut].any(), "no edge between the two sides"
    assert moved > 20 and 0 < none < 40
    chain = graph_matrix(3, [0, 1], [1, 2]).tocsr()
    ends = np.array([True, False, False]), np.array([False, False, True])
    for middle, good in ((2 ** 30 - 3, True), (2 ** 30 - 2, False)):
        found = lc.smallest_cut(chain, np.array([1, middle, 1]), *ends)
        assert (found is not None and found[0].tolist() == [False, True, False]) if good else found is None


def test_merged_rows_lose_no_edge(monkeypatch):
    """0.3.2: rows with one closed neighbourhood are one vertex of the cut, of their number as weight. A merge that is wrong
    makes a poorer cut and still a valid one."""
    import scipy.sparse as sp
    triple = (sp.kron(abs(grid_laplacian(6)) > 0.0, np.ones((3, 3))) - sp.identity(648)).tocsr()        # each entry 1, no diagonal
    triple.eliminate_zeros()
    shuffle = np.random.default_rng(1).permutation(648)
    seen, real = [], lc.smallest_cut
    monkeypatch.setattr(lc, "smallest_cut", lambda *args: seen.append(args[1:]) or real(*args))
    separator, _ = lc.cut_split(triple[shuffle][:, shuffle])
    (weight, near, far), = seen
    assert weight.tolist() == [3] * 216 and near.sum() == far.sum() == 54, "a quarter of the weight at each end"
    assert set(np.bincount(shuffle[separator] // 3, minlength=216)) == {0, 3} and separator.sum() <= 3 * 36, "whole triples, one layer"
    generator, collide = np.random.default_rng, []

    class Poor:                                 # keys from 0 to 3 only: many sums agree by chance
        def integers(self, low, high, size, dtype):
            keys = generator(0).integers(0, 4, size, dtype)
            collide.append(size)
            return keys
    matrices = symmetric_patterns()
    monkeypatch.setattr(lc.np.random, "default_rng", lambda seed=None: Poor())
    orders = {name: lc.nested_dissection(matrix, 8) for name, matrix in matrices.items()}
    monkeypatch.undo()
    for name, matrix in matrices.items():
        assert_separated(matrix, orders[name])
    assert len(collide) > 20


@pytest.mark.parametrize("nodes,best", [(7, "cut_split"), (8, "level_split")])
def test_every_factorisation_takes_the_order_with_the_smaller_peak(nodes, best, monkeypatch):
    """0.3.2: every matrix is ordered both ways, and the smaller predicted peak decides, the number that the memory guard
    compares with its limit; on a tie the level sets. The places are the normal matrix, that of the kept rows, that of the
    marked rows and that of the minimum-norm correction."""
    import scipy.sparse as sp
    grid = (grid_laplacian(nodes) + sp.identity(nodes ** 3)).tocsr()
    part = (np.arange(nodes ** 3) < 200).astype(float)
    twice = [sp.csr_matrix(vector @ grid / 4.0) for vector in (part, part[::-1])]
    matrix = sp.vstack([grid] + twice, format="csr")                    # two dependent rows
    system = (matrix, np.zeros(matrix.shape[0]), np.ones(matrix.shape[1]), np.zeros(matrix.shape[1], dtype=bool))
    real, made = lc.FrontalLDL.__init__, []

    def logged(self, normal, order=None, bytes_max=None):
        real(self, normal, order, bytes_max)
        both = {split: lc.nested_dissection(normal, split=getattr(lc, split)) for split in ("cut_split", "level_split")}
        made.append((order is None, self.n, self.bytes_peak, {split: lc.symbolic_pass(normal, one)[-1] for split, one in both.items()}))
    monkeypatch.setattr(lc.FrontalLDL, "__init__", logged)
    sizes = {}
    for direct_first in (True, False):
        monkeypatch.setattr(lc.Conditioning, "direct_first", direct_first)
        item = lc.Conditioning(*system, dense_entries_max=0, block_entries_max=100)
        assert item.dependent == 2 and "marked rows" in item.text and ("interlacing" in item.text) == (not direct_first)
        proof = len(made)
        item.minimum_norm(np.ones(item.n_rows))
        assert len(made) == proof + 1
        sizes[direct_first] = {size for _, size, _, _ in made}
    whole, kept = nodes ** 3 + 2, nodes ** 3
    assert {whole, kept} <= sizes[True] and any(own for own, _, _, _ in made), "every place was visited"
    for _, size, peak, peaks in made:
        assert peak == min(peaks.values()), size
        if size in (whole, kept):
            assert min(peaks, key=peaks.get) == best and peaks["cut_split"] != peaks["level_split"]
    monkeypatch.undo()
    normal = (matrix @ matrix.T).tocsc()
    peaks = sorted(lc.symbolic_pass(normal, lc.nested_dissection(normal, split=split))[-1] for split in (lc.level_split, lc.cut_split))
    assert lc.FrontalLDL(normal + sp.identity(len(matrix.indptr) - 1)).bytes_peak == peaks[0], "a factorisation given no order chooses too"
    room = lc.Conditioning(*system, dense_entries_max=0, factor_bytes_max=0.5 * sum(peaks))
    assert room.kappa is not None, "a limit between the two peaks leaves room"
    tight = lc.Conditioning(*system, dense_entries_max=0, factor_bytes_max=0.9 * peaks[0])
    assert tight.kappa is None and tight.refusal["kind"] == "capacity"
    monkeypatch.setattr(lc, "symbolic_pass", lambda matrix, order: (1.0,))
    tied, level, cut = lc.elimination_order(normal), *(lc.nested_dissection(normal, split=split) for split in (lc.level_split, lc.cut_split))
    assert np.array_equal(tied[0], level[0]) and not np.array_equal(level[0], cut[0])


def test_frontal_ldl_counts_inertia_and_bounds_its_residual():
    """A2: the multifrontal L D L^T with diagonal pivots solves the shifted matrix, its negative pivots are the
    eigenvalues below the shift, and its stated residual bound covers the residual formed in exact terms."""
    import scipy.sparse as sp
    laplacian = grid_laplacian(6)
    eigen = np.linalg.eigvalsh(laplacian.toarray())
    rng = np.random.default_rng(3)
    for shift in (0.0, 0.3, 0.9):
        matrix = (laplacian - shift * sp.identity(laplacian.shape[0])).tocsc()
        factor = lc.FrontalLDL(matrix, lc.nested_dissection(matrix, leaf=8))
        assert factor.negative == int(np.sum(eigen < shift))
        right = rng.standard_normal((matrix.shape[0], 2))
        assert np.abs(matrix @ factor.solve(right) - right).max() < 1e-10
        lower = factor.lower_factor().toarray()
        error = lower @ np.diag(factor.d) @ lower.T - matrix[factor.perm][:, factor.perm].toarray()
        assert np.linalg.norm(error, 2) <= factor.residual()
    # The symbolic pass refuses a factorisation that would not fit, before any front is formed.
    with pytest.raises(MemoryError):
        lc.FrontalLDL(laplacian, bytes_max=1000.0)
    refused = lc.Conditioning(*near_dependent_block(0.0), dense_entries_max=0, factor_bytes_max=1000.0)
    assert refused.kappa is None and refused.refusal["kind"] == "capacity" and "MemoryError" in refused.refusal["detail"]


def test_marked_row_basis_proves_only_what_the_marked_rows_hold(monkeypatch):
    """A2: a null-space basis built on the marked rows alone proves the dependent rows when the full basis would not
    fit; Z^T A_hat = Z_R^T A_R because the other rows enter with weight zero. A row the probes miss loses the proof: with
    no row marked, the only proof left is the full basis, and without room for it the refusal is one of capacity."""
    matrix, rhs, scale, zero = near_dependent_block(0.0)
    monkeypatch.setattr(lc, "NULL_BASIS_ENTRIES_MAX", 300.0)       # the 60-row block fits, the 360-row system does not
    marked = lc.Conditioning(matrix, rhs, scale, zero, dense_entries_max=0, block_entries_max=100)
    assert marked.rank == 359 and "marked rows" in marked.text
    assert marked.proofs[0]["route"] == "null_space_basis" and marked.proofs[0]["residual_bound"] <= T["TOL_RANK"] * marked.sigma_max_upper
    monkeypatch.setattr(lc, "PROBE_REL", 2.0)                       # no row is marked
    missed = lc.Conditioning(matrix, rhs, scale, zero, dense_entries_max=0, block_entries_max=100)
    assert missed.kappa is None and missed.refusal["kind"] == "capacity" and missed.refusal["stage"] == "dependent_rows"
    monkeypatch.setattr(lc, "NULL_BASIS_ENTRIES_MAX", 1e8)
    full = lc.Conditioning(matrix, rhs, scale, zero, dense_entries_max=0, block_entries_max=100)
    assert full.rank == 359 and full.null_route == "subspace iteration"
    # The nearly dependent block is not rescued by the marked rows either.
    matrix, rhs, scale, zero = near_dependent_block(1e-7)
    monkeypatch.setattr(lc, "PROBE_REL", 1e-6)
    monkeypatch.setattr(lc, "NULL_BASIS_ENTRIES_MAX", 300.0)
    near = lc.Conditioning(matrix, rhs, scale, zero, dense_entries_max=0, block_entries_max=100)
    assert near.kappa is None and near.refusal["stage"] == "dependent_rows"


def test_dense_route_refuses_a_singular_value_inside_the_rank_band(monkeypatch):
    """17.1: a value counts as zero only at or below TOL_RANK sigma_max_upper, and the kept ones must clear that
    threshold by the perturbation bound on both sides. A value in between proves nothing either way."""
    import scipy.sparse as sp
    monkeypatch.setattr(lc, "SVD_PERTURBATION", 1e5)          # a wide band, so that a value can be placed inside it

    def item(eta):
        matrix = sp.csr_matrix(np.array([[1.0, 1.0], [1.0, 1.0 + eta]]))
        return lc.Conditioning(matrix, np.zeros(2), np.ones(2), np.zeros(2, dtype=bool))

    inside = item(5e-10)                                      # sigma_min is about 1.25 TOL_RANK sigma_max
    assert inside.kappa is None and inside.refusal["kind"] == "conditioning" and inside.refusal["stage"] == "dependent_rows"
    assert "not separated from the rank threshold" in inside.refusal["detail"]
    zero = item(1e-13)                                        # clearly a zero: skipped, with its proof
    threshold = T["TOL_RANK"] * zero.sigma_max_upper
    assert zero.rank == 1 and zero.proofs == [{"route": "dense_svd_blocks", "count": 1, "residual_bound": zero.perturbation}]
    assert zero.perturbation <= threshold and zero.sigma_min_lower > threshold + zero.perturbation
    kept = item(1e-6)                                         # clearly kept
    assert kept.rank == 2 and kept.proofs == [] and 1e6 < kept.kappa < 1e7


def test_kappa_eq_is_reported_on_a_gate_mesh_before_any_result_exists():
    """Interface 17.1: 237c reports kappa_eq, or the refusal, on the gate meshes. The first one is run here."""
    problem, arrays = case_problem("upper3d_fixed_phi00", 0)
    report = lc.conditioning_report(problem, arrays, "q", ct.JUMP_ID, dense_entries_max=0)
    assert report["elements"] == 243 and report["method"] == "eigen_normal_rows"
    assert [proof["route"] for proof in report["proofs"]] == ["shape_forced_zeros"], "no dependent row on this mesh"
    assert 10.0 < report["kappa_estimate"] <= report["kappa_eq"] < 1e3
    frictional = lc.conditioning_report(*case_problem("upper3d_fixed_phi30", 0), "q", ct.JUMP_ID)
    assert frictional["method"] == "dense_svd" and frictional["kappa_eq"] < 1e3, "only footprint rows remain"
    # Those rows all share the six footing unknowns: the eigenvalue route takes A_hat^T A_hat, whose zeros below the
    # shift are exactly the unknowns beyond the rank.
    arrow = lc.conditioning_report(*case_problem("upper3d_fixed_phi30", 0), "q", ct.JUMP_ID, dense_entries_max=0)
    assert arrow["method"] == "eigen_normal_columns" and arrow["rank"] == frictional["rank"] == arrow["rows_with_entries"]
    assert arrow["completeness"]["count_below"] == arrow["n_unknowns"] - arrow["rank"]
    assert frictional["kappa_estimate"] <= arrow["kappa_eq"] <= 4.0 * frictional["kappa_estimate"]


def test_proved_bound_above_the_cap_is_an_estimate_and_an_unproved_one_is_a_refusal(monkeypatch):
    """17.2: a proved kappa_eq above the cap gives equality_ill_conditioned; a bound that cannot be proved gives the
    refusal record of 15.8 instead of any certificate."""
    problem, arrays, result, fields = stored("vm_plate_shear", ct.CONTROL_ID)
    refused = lc.check(problem, arrays, result, fields, dense_entries_max=0, sparse_rows_max=10)
    assert refused.certificate is None and refused.method is None and not refused.certified
    record = refused.refusal
    ct.validate_refusal(record, problem, result)
    assert (record["kind"], record["stage"]) == ("capacity", "kappa_bound") and "sparse factorisation limit of 10" in record["detail"]
    assert record["resources"]["n_rows"] > record["resources"]["n_unknowns"] > 0 and record["resources"]["nnz"] > 0
    assert record["checker"]["name"] == lc.CHECKER_NAME and ct.is_gate_checker(record)
    for call in (lc.final_check, lc.feasibility):       # neither has a refusal record of its own: nothing is written
        with pytest.raises(lc.CapacityRefusal) as error:
            call(problem, arrays, result, fields, dense_entries_max=0, sparse_rows_max=10)
        assert error.value.code == "checker_capacity" and error.value.kind == "capacity"
    report = lc.conditioning_report(problem, arrays, "q", ct.CONTROL_ID, dense_entries_max=0, sparse_rows_max=10)
    assert report["kappa_eq"] is None and report["rank"] is None and report["refusal"]["kind"] == "capacity"

    # A proved bound above the cap: the estimate carries its method report, and no gate takes it.
    real = lc.Conditioning

    class Stiff(real):
        def __init__(self, *args, **kwargs):
            super().__init__(*args, **kwargs)
            self.sigma_min_lower = self.sigma_max_upper / (2.0 * T["TOL_KAPPA_CAP"])
            self.kappa = self.sigma_max_upper / self.sigma_min_lower

    monkeypatch.setattr(lc, "Conditioning", Stiff)
    outcome = estimate(problem, arrays, result, fields, "equality_ill_conditioned")
    assert outcome.certificate["checks"]["kappa_eq"] > T["TOL_KAPPA_CAP"] and outcome.method["kappa"]["kappa_upper"] > T["TOL_KAPPA_CAP"]


# ---------------------------------------------------------------------------------------------
# Valid fixtures
# ---------------------------------------------------------------------------------------------

VALID = [
    ("vm_uniaxial_tension", ct.LOWER_ID, ct.S3), ("vm_uniaxial_tension", ct.CONTROL_ID, ct.S3),
    ("vm_uniaxial_tension", ct.JUMP_ID, ct.S3), ("vm_plate_shear", ct.LOWER_ID, 1.0), ("vm_plate_shear", ct.CONTROL_ID, 1.0),
    ("vm_plate_shear", ct.JUMP_ID, 1.0), ("dp_uniaxial_tension", ct.CONTROL_ID, 1.0 / (1.0 / ct.S3 + 0.2)),
    ("dp_uniaxial_tension", ct.JUMP_ID, 1.0 / (1.0 / ct.S3 + 0.2)), ("dp_free_hydrostatic", ct.JUMP_ID, 1.0 / 0.6),
    ("vm_ground_patch_halfspace", ct.JUMP_ID, None), ("vm_dead_gravity_shear_layer", ct.CONTROL_ID, None),
]


@pytest.mark.parametrize("name,formulation,target", VALID, ids=lambda item: str(item))
def test_committed_valid_fixture_is_certified(name, formulation, target):
    problem, arrays, result, fields = stored(name, formulation)
    outcome = certified(problem, arrays, result, fields)
    certificate, checks = outcome.certificate, outcome.certificate["checks"]
    value, lower = certificate["value_certified"], result["bound"] == "lower"
    # An exact Lower lies on the yield surface, so the clearance of its move bound costs it a little (19.6.3).
    assert value == pytest.approx(result["value"], rel=1e-9 if lower else 1e-11)
    if target is not None:
        assert value == pytest.approx(target, rel=1e-9 if lower else 1e-11) and (not lower or value < target)
    assert checks["omega_eq"] <= lc.TAU_EQ and checks["projection_move"] <= 1e-12 and checks["repair_mu"] <= (1e-9 if lower else 0.0)
    assert certificate["floor"] == max(T["FLOOR_MIN_REL"], checks["kappa_eq"] * checks["omega_eq"], checks["rho_defect"]) * abs(value)
    assert checks["rho_defect"] <= 3e-8, "an exact field leaves nothing open but rounding"
    assert certificate["domain_claim"] == ct.supported_domain_claim(problem, arrays, result["bound"])
    assert outcome.report["kappa_method"]
    # The certified field itself passes the final check when it is handed back, and that check certifies nothing.
    again, again_fields = make_result(name, problem, arrays, result["bound"], value, outcome.fields, formulation)
    passes_final(problem, arrays, again, again_fields)


def test_half_space_fixture_carries_the_zero_extension_claim():
    problem, arrays, result, fields = stored("vm_ground_patch_halfspace", ct.JUMP_ID)
    assert lc.check(problem, arrays, result, fields).certificate["domain_claim"] == "halfspace_by_zero_extension"


def test_exact_lower_at_yield_under_dead_load_needs_a_supplied_interior_field():
    """The committed Lower fixture of the dead-gravity layer is exact and sits on the yield surface at the base.

    Step 4 must repair it, zero stress is not admissible under dead loads, and the fixture supplies no
    ``interior_sigma``: it stays an estimate with ``no_interior_field``. With the field sigma_zx = lambda + gamma (H - z)
    at the multiplier 0.1 supplied, the same candidate is certified.
    """
    problem, arrays, result, fields = stored("vm_dead_gravity_shear_layer", ct.LOWER_ID)
    estimate(problem, arrays, result, fields, "no_interior_field")
    z = arrays["nodes"][arrays["tets"][:, :4], 2]
    interior = np.zeros_like(fields["sigma"])
    interior[..., 5] = 0.1 + 0.3 * (1.0 - z)
    doc, more = lower_result("vm_dead_gravity_shear_layer", problem, arrays, result["value"], fields["sigma"],
                             extra_fields={"interior_sigma": interior}, interior_value=0.1)
    outcome = certified(problem, arrays, doc, more)
    value = outcome.certificate["value_certified"]
    assert 0.7 * (1.0 - 1e-9) <= value < 0.7 and 0.0 < outcome.certificate["checks"]["repair_mu"] < 1e-9
    assert outcome.method["interior_field"] == {"source": "result", "sha256": ct.interior_field_sha256("lower", ct.LOWER_ID, more)}
    # An interior field that is not strictly inside, or does not meet the equalities, is refused.
    doc, more = lower_result("vm_dead_gravity_shear_layer", problem, arrays, result["value"], fields["sigma"],
                             extra_fields={"interior_sigma": fields["sigma"]}, interior_value=result["value"])
    estimate(problem, arrays, doc, more, "interior_field_invalid")
    doc, more = lower_result("vm_dead_gravity_shear_layer", problem, arrays, result["value"], fields["sigma"],
                             extra_fields={"interior_sigma": np.zeros_like(interior)}, interior_value=0.1)
    estimate(problem, arrays, doc, more, "interior_field_invalid")
    # Amendment 6, 19.6.1 rule 2: the ranges of a candidate hold for the interior field too, so its value is not 0.
    interior[..., 5] -= 0.1
    doc, more = lower_result("vm_dead_gravity_shear_layer", problem, arrays, result["value"], fields["sigma"],
                             extra_fields={"interior_sigma": interior}, interior_value=0.0)
    estimate(problem, arrays, doc, more, "interior_field_invalid")


def test_zero_gravity_mutant_of_the_checker_is_killed(monkeypatch):
    problem, arrays, result, fields = stored("vm_dead_gravity_shear_layer", ct.LOWER_ID)
    original = lc.Model._regions

    def weightless(self, arrays_):
        original(self, arrays_)
        self.b0 = np.zeros_like(self.b0)

    monkeypatch.setattr(lc.Model, "_regions", weightless)
    estimate(problem, arrays, result, fields, "projection_move_too_large")


def test_moment_sign_mutant_of_the_checker_is_killed(monkeypatch):
    problem, arrays = case_problem("vm_plate_shear_offset_ref", 0)
    value, sigma, _, _ = exact_fields("vm_plate_shear_offset_ref", arrays)
    doc, fields = lower_result("vm_plate_shear_offset_ref", problem, arrays, value, sigma)
    assert fields["resultant"][0, 5] == pytest.approx(0.3), "Mz = 0.3 Fx with x_ref above the plate"
    certified(problem, arrays, doc, fields)
    build = lc.LowerSystem.__init__

    def mutant(self, model, query):
        build(self, model, query)
        self.resultant = lc.sp.diags(np.tile([1.0, 1.0, 1.0, -1.0, -1.0, -1.0], model.n_footings)) @ self.resultant

    monkeypatch.setattr(lc.LowerSystem, "__init__", mutant)
    estimate(problem, arrays, doc, fields, "value_mismatch")


# ---------------------------------------------------------------------------------------------
# Negative fixtures: one expected code each
# ---------------------------------------------------------------------------------------------

@pytest.mark.parametrize("entry", [e for e in ct.NEGATIVE if e["stage"] == "checker"], ids=lambda e: e["id"])
def test_checker_negative_fixture_ends_with_its_one_code(entry):
    problem, arrays, result, fields, _ = ct.apply_negative(entry)
    outcome = estimate(problem, arrays, result, fields, entry["expect"])
    ct.validate_certificate(outcome.certificate, problem, arrays, result)


@pytest.mark.parametrize("entry", [e for e in ct.NEGATIVE if e["stage"] == "final_check"], ids=lambda e: e["id"])
def test_final_check_negative_fixture_is_refused_without_projection(entry):
    problem, arrays, result, fields, _ = ct.apply_negative(entry)
    outcome = refused_final(problem, arrays, result, fields, entry["expect"])
    omega = outcome.certificate["checks"]["omega_eq"]
    assert lc.TAU_EQ < omega < 6.0 * lc.TAU_EQ, "just above the floor: a few rounding units, far below any solver tolerance"
    # The same candidate through the whole procedure is projected back and certified: the defect is a rounding-level one.
    certified(problem, arrays, result, fields)


def test_schema_negative_fixtures_never_become_certificates():
    seen = set()
    for entry in [e for e in ct.NEGATIVE if e["stage"] == "schema"]:
        problem, arrays, result, fields, forged = ct.apply_negative(entry)
        kind = entry["mutation"]["kind"]
        seen.add(kind)
        if kind == "relabel_upper":
            with pytest.raises(lc.Refusal) as error:
                lc.check(problem, arrays, result, fields)
            assert error.value.code == entry["expect"] == "result_wrong_bound_arrays"
        elif kind == "move_mid_node":
            good, good_fields = ct.load_document(DATA / f"{ct.record_stem('vm_plate_shear', ct.LOWER_ID)}.result.json")
            good["problem_sha256"] = problem["problem_sha256"]
            good["result_sha256"] = ct.document_hash(good, good_fields, "result_sha256")
            outcome = estimate(problem, arrays, good, good_fields, "curved_element")
            assert outcome.certificate["checks"]["straightness_max"] > T["TOL_GEOM_STRAIGHT"]
        elif kind == "problem_hash":
            estimate(problem, arrays, result, fields, "hash_mismatch")
        elif kind == "add_apex_zero":
            # Amendment 2, 19.2.1 item 3: a Lower never declares a face; the document is refused, nothing is written.
            with pytest.raises(lc.Refusal) as error:
                lc.check(problem, arrays, result, fields)
            assert error.value.code == entry["expect"] == "apex_zero_lower"
        elif kind == "add_apex_zero_unhashed":
            # Item 2: Z is a result array, so a face added after hashing is another result.
            assert entry["expect"] == "hash_mismatch"
            estimate(problem, arrays, result, fields, "hash_mismatch")
        else:
            # A forged claim: the checker derives the claim itself and gives an estimate for the one asked for.
            outcome = estimate(problem, arrays, result, fields, "unsupported_domain_claim", requested_claim=forged["domain_claim"])
            claim = outcome.certificate["domain_claim"]
            assert claim == ct.supported_domain_claim(problem, arrays, "upper") != forged["domain_claim"]
            assert lc.check(problem, arrays, result, fields).certificate["domain_claim"] == claim
    assert seen == {"relabel_upper", "move_mid_node", "problem_hash", "certificate_claim", "drop_truncation_set",
                    "add_apex_zero", "add_apex_zero_unhashed"}


@pytest.mark.parametrize("entry", [e for e in ct.NEGATIVE if e["stage"] == "certify"], ids=lambda e: e["id"])
def test_certify_fixture_is_certified(entry):
    """Amendment 2, review fix M1: the full procedure of 17.4 with 19.2.1 must end certified_bound. Amendment 6 adds a
    Lower on leaning rollers whose skipped combinations pass every rule: its floor pays for what they hide."""
    problem, arrays, result, fields, _ = ct.apply_negative(entry)
    assert entry["expect"] == "certified_bound"
    outcome = certified(problem, arrays, result, fields)
    checks = outcome.certificate["checks"]
    if result["bound"] == "lower":
        slope = entry["mutation"]["slope"]
        for limit in (10.0, T["TOL_SPEED_CAP"]):                 # the exact load over mechanisms up to these speed ratios
            load, ratio = ct.rising_block(slope, limit)
            assert ratio <= limit * (1.0 + 1e-9) and outcome.certificate["value_certified"] - outcome.certificate["floor"] <= load
        assert outcome.method["dependent_rows"]["consistency"]["identity_ratio"] <= 1.0
        return
    assert checks["repair_mu"] == 0.0 and 0.0 <= checks["rho_apex"] <= T["TOL_CONE_MARGIN"]
    assert outcome.method["apex_zero"] == {"count": len(fields["apex_zero"]), "sha256": ct.apex_zero_sha256(fields),
                                           "z_forced": "absent"}


@pytest.mark.parametrize("entry", [e for e in ct.NEGATIVE if e["stage"] == "refusal"], ids=lambda e: e["id"])
def test_refusal_fixture_ends_with_a_refusal_of_its_stage(entry):
    """Amendment 6, 19.6.3: a skipped combination of rows that is no identity gives no certificate of any kind."""
    problem, arrays, result, fields, _ = ct.apply_negative(entry)
    for options in ({}, {"dense_entries_max": 0}):
        outcome = lc.check(problem, arrays, result, fields, **options)
        assert outcome.certificate is None and outcome.method is None
        ct.validate_refusal(outcome.refusal, problem, result)
        assert (outcome.refusal["kind"], outcome.refusal["stage"]) == ("conditioning", entry["expect"])
        assert "identity_ratio" in outcome.refusal["detail"]


def test_every_negative_fixture_is_exercised():
    stages = {entry["stage"] for entry in ct.NEGATIVE}
    assert stages == {"schema", "checker", "final_check", "certify", "refusal"} and len(ct.NEGATIVE) == 35
    ids = {entry["id"] for entry in ct.NEGATIVE}
    assert {"normal_jump_isochoric", "vm_jump_opening", "restrained_footing_component"} <= ids and "normal_jump_one_node" not in ids


def test_other_identity_failures_have_their_codes():
    problem, arrays, result, fields = stored("vm_plate_shear", ct.CONTROL_ID)
    for other_id in ("upper.p2c-vertex.v1", "p2c-vertex", "lower.p1d-vertex.v0", ""):       # prefixed or not (interface 8)
        late = dict(result, formulation=other_id)
        late["result_sha256"] = ct.document_hash(late, fields, "result_sha256")
        estimate(problem, arrays, late, fields, "formulation_not_admitted")
    other = dict(result, query_id="other")
    other["result_sha256"] = ct.document_hash(other, fields, "result_sha256")
    estimate(problem, arrays, other, fields, "query_mismatch")
    stale = dict(result, wall_time_s=1.0)
    estimate(problem, arrays, stale, fields, "hash_mismatch")
    empty = dict(result, solver_status="time_limit", value=None, objective=None)
    empty["result_sha256"] = ct.document_hash(empty, {}, "result_sha256")
    outcome = estimate(problem, arrays, empty, {}, "no_candidate")
    assert outcome.certificate["value_candidate"] is None
    # alpha >= 1/sqrt(12): the jump formulation does not apply.
    wide, wide_arrays = case_problem("dp_uniaxial_tension", 0)
    wide = copy.deepcopy(wide)
    wide["regions"][0]["alpha"] = 0.3
    wide["problem_sha256"] = ct.document_hash(wide, wide_arrays, "problem_sha256")
    _, _, jump, jump_fields = stored("dp_uniaxial_tension", ct.JUMP_ID)
    jump = dict(jump, problem_sha256=wide["problem_sha256"])
    jump["result_sha256"] = ct.document_hash(jump, jump_fields, "result_sha256")
    estimate(wide, wide_arrays, jump, jump_fields, "formulation_not_applicable")


VM_FREE_PULL = """
case vm_free_pull
units       length m; force kN; stress kPa
box         0 0 0 1 1 1
mesh        1 1 1
region      soil von_mises k 1.0
boundary    x0 traction plane x 0 t1 -1 0 0
boundary    x1 traction plane x 1 t1 1 0 0
boundary    y0 free plane y 0
boundary    y1 free plane y 1
boundary    z0 free plane z 0
boundary    z1 free plane z 1
query       q ray
end
"""


def opened_cube(amount):
    """A von Mises cube with no velocity condition, and its exact field with one side of the plane x = y moved
    rigidly along the plane's normal: strain-free, so the only defect is an opening on whole facets."""
    problem, arrays = ct.build_case_problem(ct.parse_case_text(VM_FREE_PULL)["vm_free_pull"], 0)
    ct.validate_problem(problem, arrays)
    nodes, tets = arrays["nodes"], arrays["tets"]
    exact = np.column_stack([nodes[:, 0], -0.5 * nodes[:, 1], -0.5 * nodes[:, 2]])[tets]
    side = np.nonzero(nodes[tets[:, :4]].mean(axis=1)[:, 1] > nodes[tets[:, :4]].mean(axis=1)[:, 0])[0]
    opened = exact.copy()
    opened[side] += amount * np.array([-1.0, 1.0, 0.0]) / ct.S2
    return problem, arrays, exact, opened


def test_von_mises_jump_opening_is_refused_by_the_normal_jump_rows():
    problem, arrays, exact, opened = opened_cube(1e-3)
    doc, fields = upper_result("vm_free_pull", problem, arrays, exact, NO_FOOTING, ct.JUMP_ID)
    assert certified(problem, arrays, doc, fields).certificate["value_certified"] == pytest.approx(ct.S3, rel=1e-12)
    doc, fields = upper_result("vm_free_pull", problem, arrays, opened, NO_FOOTING, ct.JUMP_ID)
    # Nothing but the normal jump is wrong: every vertex is isochoric and no boundary row exists.
    model = lc.Model(problem, arrays)
    system = lc.UpperSystem(model, lc.Query(model, problem["queries"][0]), ct.JUMP_ID)
    residual = np.abs(system.matrix @ system.pack(opened, NO_FOOTING) - system.rhs)
    assert set(system.kinds.tolist()) == {"isochory", "normal_jump"}
    assert residual[system.kinds == "isochory"].max() < 1e-14 and residual[system.kinds == "normal_jump"].max() == pytest.approx(1e-3)
    assert np.sum(residual[system.kinds == "normal_jump"] > 9e-4) == 12, "all six coefficients of both facets of the plane"
    outcome = estimate(problem, arrays, doc, fields, "projection_move_too_large")
    assert outcome.certificate["checks"]["projection_move"] > 1e-4
    refused_final(problem, arrays, doc, fields, "equality_residual_above_floor")


def test_normal_jump_mutant_of_the_checker_is_killed(monkeypatch):
    """Dropping the normal-jump rows must turn tests red. The fixtures of amendment 1 touch nothing but the normal
    jump, so a checker without those rows projects nothing: before amendment 6 it certified every one of them, now the
    defect power still refuses them, under another code."""
    problem, arrays, _, opened = opened_cube(1e-3)
    doc, fields = upper_result("vm_free_pull", problem, arrays, opened, NO_FOOTING, ct.JUMP_ID)
    fixtures = {name: ct.apply_negative([e for e in ct.NEGATIVE if e["id"] == name][0])[:4]
                for name in ("normal_jump_isochoric", "vm_jump_opening")}
    for name, fixture in fixtures.items():
        outcome = estimate(*fixture, "projection_move_too_large")
        model = lc.Model(fixture[0], fixture[1])
        system = lc.UpperSystem(model, lc.Query(model, fixture[0]["queries"][0]), ct.JUMP_ID)
        residual = np.abs(system.matrix @ system.pack(fixture[3]["element_velocity"], fixture[3]["footing_velocity"]) - system.rhs)
        assert residual[system.kinds != "normal_jump"].max() < 1e-14 < 1e-4 < residual[system.kinds == "normal_jump"].max(), name
        assert outcome.certificate["checks"]["projection_move"] > 1e-5
    monkeypatch.setattr(lc.UpperSystem, "_normal_jump_rows", lambda self, rows: None)
    for fixture in list(fixtures.values()) + [(problem, arrays, doc, fields)]:
        checks = estimate(*fixture, "equality_ill_conditioned").certificate["checks"]
        assert checks["projection_move"] < 1e-15 and checks["rho_defect"] > 100.0 * T["TOL_FLOOR_MAX"], "the opening is charged"
    monkeypatch.setattr(lc.UpperState, "defect", lambda self: 0.0)
    for name, fixture in fixtures.items():      # the flow majorant charges the opening, so the value is not the candidate's
        assert estimate(*fixture, "projection_move_too_large").certificate["checks"]["projection_move"] == 0.0, name
    monkeypatch.setattr(lc, "value_explained", lambda *numbers: True)
    for name, fixture in fixtures.items():
        assert lc.check(*fixture).certified, f"without the rows and both later tests {name} is certified: the fixture kills the mutant"
    assert lc.check(problem, arrays, doc, fields).certified
    monkeypatch.undo()
    estimate(problem, arrays, doc, fields, "projection_move_too_large")


def test_restrained_component_fixture_touches_only_its_own_row():
    entry = [e for e in ct.NEGATIVE if e["id"] == "restrained_footing_component"][0]
    problem, arrays, result, fields, _ = ct.apply_negative(entry)
    model = lc.Model(problem, arrays)
    system = lc.UpperSystem(model, lc.Query(model, problem["queries"][0]), ct.CONTROL_ID)
    residual = np.abs(system.matrix @ system.pack(fields["velocity"], fields["footing_velocity"]) - system.rhs)
    assert residual[system.kinds != "restrained"].max() < 1e-14 and residual[system.kinds == "restrained"].max() == pytest.approx(1e-3)
    outcome = estimate(problem, arrays, result, fields, "projection_move_too_large")
    assert outcome.certificate["checks"]["projection_move"] == pytest.approx(1e-3)
    clean = stored("vm_plate_shear_restrained", ct.CONTROL_ID)
    assert certified(*clean).fields["footing_velocity"][0, 2] == 0.0


def test_final_check_never_certifies():
    """A final check gives a verdict. A field that meets every final condition gets no certificate from it."""
    for name, formulation in (("vm_plate_shear", ct.CONTROL_ID), ("vm_plate_shear", ct.JUMP_ID), ("dp_free_hydrostatic", ct.JUMP_ID),
                              ("vm_ground_patch_halfspace", ct.JUMP_ID)):
        outcome = passes_final(*stored(name, formulation))
        assert outcome.report["kappa_method"]
    problem, arrays, result, fields = stored("vm_plate_shear", ct.LOWER_ID)
    doc, more = lower_result("vm_plate_shear", problem, arrays, 0.5, 0.5 * fields["sigma"])       # strictly inside yield
    passes_final(problem, arrays, doc, more)
    with pytest.raises(TypeError):
        lc.check(problem, arrays, doc, more, final_check=True)      # the old switch is gone: check always runs the whole procedure


def test_final_check_refuses_a_stress_outside_the_yield_surface():
    problem, arrays, result, fields = stored("vm_plate_shear", ct.LOWER_ID)
    for factor in (1.01, 1.0 + 1e-9):       # far outside, and inside what the whole procedure would repair
        doc, more = lower_result("vm_plate_shear", problem, arrays, factor, factor * fields["sigma"])
        outcome = refused_final(problem, arrays, doc, more, "cone_violation_too_large")
        assert outcome.certificate["checks"]["rho_cone"] > 0.0 and outcome.certificate["checks"]["omega_eq"] <= lc.TAU_EQ
    certified(problem, arrays, doc, more)   # the 1e-9 one is repaired by the whole procedure, which the final check never does
    entry = [e for e in ct.NEGATIVE if e["id"] == "stress_scaled_1p01"][0]
    refused_final(*ct.apply_negative(entry)[:4], "cone_violation_too_large")


def test_final_check_refuses_a_velocity_outside_the_flow_and_jump_cones():
    for fixture in ("dp_flow_cone_one_vertex", "dissipation_charge_as_repair", "jump_between_nodes"):
        entry = [e for e in ct.NEGATIVE if e["id"] == fixture][0]
        outcome = refused_final(*ct.apply_negative(entry)[:4], "flow_violation_too_large")
        checks = outcome.certificate["checks"]
        assert max(checks["rho_flow"], checks["rho_jump_cone"] or 0.0) > T["TOL_CONE_MARGIN"]
    # A jump just outside its cone on a Drucker-Prager plane: within TOL_FLOW_ACCEPT, outside the final margin.
    problem, arrays, candidate, _ = opening_with_slip(1e-3, 1e-10)
    doc, more = upper_result("dp_free_hydrostatic", problem, arrays, candidate, NO_FOOTING, ct.JUMP_ID)
    outcome = refused_final(problem, arrays, doc, more, "flow_violation_too_large")
    assert outcome.certificate["checks"]["rho_flow"] == 0.0
    assert T["TOL_CONE_MARGIN"] < outcome.certificate["checks"]["rho_jump_cone"] < T["TOL_FLOW_ACCEPT"]


def test_nonzero_velocity_on_a_restrained_component_is_refused():
    """v = (y, 0, a y) under a plate moving with (1, 0, a): every row holds except the restrained uz."""
    base, arrays = case_problem("vm_plate_shear", 0)
    problem = variant(base, arrays, dict(base["queries"][0], restrained=[[0, 2], [0, 4]]))
    nodes = arrays["nodes"]
    for formulation in (ct.CONTROL_ID, ct.JUMP_ID):
        clean = np.column_stack([nodes[:, 1], 0.0 * nodes[:, 1], 0.0 * nodes[:, 1]])
        doc, fields = upper_result("vm_plate_shear", problem, arrays, clean, np.array([[1.0, 0, 0, 0, 0, 0]]), formulation)
        outcome = certified(problem, arrays, doc, fields)
        assert outcome.fields["footing_velocity"][0, 2] == 0.0 and outcome.fields["footing_velocity"][0, 4] == 0.0
        lifted = np.column_stack([nodes[:, 1], 0.0 * nodes[:, 1], 1e-3 * nodes[:, 1]])
        footing = np.array([[1.0, 0, 1e-3, 0, 0, 0]])
        doc, fields = upper_result("vm_plate_shear", problem, arrays, lifted, footing, formulation)
        model = lc.Model(problem, arrays)
        system = lc.UpperSystem(model, lc.Query(model, problem["queries"][0]), formulation)
        key = "element_velocity" if formulation == ct.JUMP_ID else "velocity"
        residual = np.abs(system.matrix @ system.pack(fields[key], footing) - system.rhs)
        assert residual[system.kinds != "restrained"].max() < 1e-14, "only the restrained row is violated"
        assert sorted(residual[system.kinds == "restrained"].tolist()) == [0.0, 1e-3]
        outcome = estimate(problem, arrays, doc, fields, "projection_move_too_large")
        assert outcome.certificate["checks"]["projection_move"] == pytest.approx(1e-3)
        refused_final(problem, arrays, doc, fields, "literal_zero_violated")
        # The same field is fine when uz is not restrained.
        free = variant(base, arrays, dict(base["queries"][0], restrained=[[0, 4]]))
        doc, fields = upper_result("vm_plate_shear", free, arrays, lifted, footing, formulation)
        certified(free, arrays, doc, fields)


def test_a_literal_zero_must_be_exactly_zero_in_the_final_field():
    problem, arrays, result, fields = stored("vm_plate_shear", ct.CONTROL_ID)
    base = int(np.nonzero(np.abs(arrays["nodes"][:, 1]) < 1e-12)[0][0])
    velocity = fields["velocity"].copy()
    velocity[base, 2] = 1e-30      # far below every residual threshold, and still not zero
    doc, more = make_result("vm_plate_shear", problem, arrays, "upper", result["value"],
                            {"velocity": velocity, "footing_velocity": fields["footing_velocity"]}, ct.CONTROL_ID)
    refused_final(problem, arrays, doc, more, "literal_zero_violated")
    outcome = certified(problem, arrays, doc, more)
    assert outcome.fields["velocity"][base, 2] == 0.0 and outcome.report["literal_zeros"] > 0


# ---------------------------------------------------------------------------------------------
# Projection and repair on fields that are not exact
# ---------------------------------------------------------------------------------------------

def test_projection_brings_a_solver_like_lower_field_to_the_rounding_floor():
    problem, arrays, result, fields = stored("vm_plate_shear", ct.LOWER_ID)
    rng = np.random.default_rng(7)
    sigma = fields["sigma"] + 1e-9 * rng.normal(size=fields["sigma"].shape)
    doc, more = lower_result("vm_plate_shear", problem, arrays, 1.0, sigma)
    outcome = certified(problem, arrays, doc, more)
    checks = outcome.certificate["checks"]
    assert max(checks["rho_div"], checks["rho_jump"], checks["rho_bc"]) > 1e-10, "the candidate misses the equalities"
    assert 1e-11 < checks["projection_move"] < 1e-7 and checks["omega_eq"] <= lc.TAU_EQ
    assert checks["rho_cone"] <= 0.0 and 0.0 < checks["repair_mu"] < 1e-7
    assert outcome.certificate["value_certified"] <= 1.0, "a Lower bound of an exact case never exceeds the collapse load"
    assert outcome.certificate["value_certified"] == pytest.approx(1.0, rel=1e-7)


@pytest.mark.parametrize("formulation", [ct.CONTROL_ID, ct.JUMP_ID])
def test_projection_brings_a_solver_like_upper_field_to_the_rounding_floor(formulation):
    problem, arrays, result, fields = stored("vm_plate_shear", formulation)
    rng = np.random.default_rng(8)
    key = "element_velocity" if formulation == ct.JUMP_ID else "velocity"
    velocity = fields[key] + 1e-9 * rng.normal(size=fields[key].shape)
    footing = fields["footing_velocity"] + 1e-9 * rng.normal(size=(1, 6))
    doc, more = upper_result("vm_plate_shear", problem, arrays, velocity, footing, formulation)
    outcome = certified(problem, arrays, doc, more)
    checks = outcome.certificate["checks"]
    assert 1e-11 < checks["projection_move"] < 1e-7 and checks["omega_eq"] <= lc.TAU_EQ
    value = outcome.certificate["value_certified"]
    assert value >= 1.0 - outcome.certificate["floor"], "an Upper bound of an exact case never undercuts the collapse load"
    assert value == pytest.approx(1.0, rel=1e-7)


@pytest.mark.parametrize("bound,formulation", [("lower", ct.LOWER_ID), ("upper", ct.CONTROL_ID), ("upper", ct.JUMP_ID)])
def test_sparse_route_certifies_the_same_field_with_the_same_numbers(bound, formulation):
    """The whole procedure with the iterative conditioning and the factorised projection, against the dense one."""
    problem, arrays = case_problem("vm_plate_shear", 1)
    value, sigma, velocity, footing = exact_fields("vm_plate_shear", arrays)
    rng = np.random.default_rng(11)
    if bound == "lower":
        doc, fields = lower_result("vm_plate_shear", problem, arrays, value, sigma + 1e-9 * rng.normal(size=sigma.shape), 1)
    else:
        noisy = velocity[arrays["tets"]] if formulation == ct.JUMP_ID else velocity
        noisy = noisy + 1e-9 * rng.normal(size=noisy.shape)
        doc, fields = upper_result("vm_plate_shear", problem, arrays, noisy, footing, formulation, 1)
    dense = certified(problem, arrays, doc, fields)
    sparse = certified(problem, arrays, doc, fields, dense_entries_max=0)
    assert dense.method["kappa"]["method"] == "dense_svd" and sparse.method["kappa"]["method"] == "eigen_normal_rows"
    one, two = dense.certificate, sparse.certificate
    # The clearance of a Lower is a multiple of kappa_eq, so its repair follows the route.
    assert two["value_certified"] == pytest.approx(one["value_certified"], rel=1e-8 if bound == "lower" else 1e-12)
    assert dense.report["kappa_estimate"] <= two["checks"]["kappa_eq"] <= 4.0 * dense.report["kappa_estimate"]
    assert sparse.report["kappa_estimate"] == pytest.approx(dense.report["kappa_estimate"], rel=1e-6)
    assert sparse.method["rows_skipped"] == dense.method["rows_skipped"] > 0
    assert [proof["route"] for proof in sparse.method["dependent_rows"]["proofs"]] == ["shape_forced_zeros", "null_space_basis"]
    assert [proof["route"] for proof in dense.method["dependent_rows"]["proofs"]] == ["shape_forced_zeros", "dense_svd_blocks"]
    assert two["checks"]["projection_move"] == pytest.approx(one["checks"]["projection_move"], rel=1e-6)
    assert max(one["checks"]["omega_eq"], two["checks"]["omega_eq"]) <= lc.TAU_EQ
    assert sparse.report["rank"] == dense.report["rank"] == dense.method["dependent_rows"]["rank"]


def test_drucker_prager_volume_cone_is_repaired_with_a_relative_interior_field():
    problem, arrays, result, fields = stored("dp_uniaxial_tension", ct.CONTROL_ID)
    target = CASES["dp_uniaxial_tension"]["target"]
    mutation = [e for e in ct.NEGATIVE if e["id"] == "dissipation_charge_as_repair"][0]["mutation"]
    velocity = fields["velocity"].copy()
    velocity[mutation["node"], mutation["component"]] += mutation["amount"]
    signed, size = ct.signed_flow_conditions(problem, arrays, velocity)
    assert T["TOL_CONE_MARGIN"] < signed.max() / size < T["TOL_FLOW_ACCEPT"], "outside the cone, within reach of a repair"
    interior = {"interior_velocity": arrays["nodes"].copy(), "interior_footing_velocity": NO_FOOTING}     # v = x: strictly dilating
    doc, more = upper_result("dp_uniaxial_tension", problem, arrays, velocity, NO_FOOTING, ct.CONTROL_ID, **interior)
    outcome = certified(problem, arrays, doc, more)
    checks = outcome.certificate["checks"]
    assert 0.0 < checks["repair_mu"] < 1e-7 and checks["rho_flow"] <= T["TOL_CONE_MARGIN"]
    final, final_size = ct.signed_flow_conditions(problem, arrays, outcome.fields["velocity"])
    assert final.max() <= T["TOL_CONE_MARGIN"] * final_size, "the contract's own evaluation agrees"
    value = outcome.certificate["value_certified"]
    assert target - outcome.certificate["floor"] <= value <= target * (1.0 + 1e-6)
    # Without the interior field, and with a field that is not strictly inside, there is no certificate.
    doc, more = upper_result("dp_uniaxial_tension", problem, arrays, velocity, NO_FOOTING, ct.CONTROL_ID)
    estimate(problem, arrays, doc, more, "no_admissible_correction")
    flat = {"interior_velocity": fields["velocity"], "interior_footing_velocity": NO_FOOTING}             # on the cone boundary
    doc, more = upper_result("dp_uniaxial_tension", problem, arrays, velocity, NO_FOOTING, ct.CONTROL_ID, **flat)
    estimate(problem, arrays, doc, more, "interior_field_invalid")
    still = {"interior_velocity": np.zeros_like(velocity), "interior_footing_velocity": NO_FOOTING}       # D_scale_int = 0
    doc, more = upper_result("dp_uniaxial_tension", problem, arrays, velocity, NO_FOOTING, ct.CONTROL_ID, **still)
    estimate(problem, arrays, doc, more, "interior_field_invalid")


def opening_with_slip(opening, excess):
    """The free Drucker-Prager cube with one side of the plane x = y moved by an opening and a slip that leaves the
    jump cone by ``excess``: tau s - o = excess on every coefficient of the plane. Also the purely opening field."""
    problem, arrays, _, _ = stored("dp_free_hydrostatic", ct.JUMP_ID)
    nodes, tets = arrays["nodes"], arrays["tets"]
    centroids = nodes[tets[:, :4]].mean(axis=1)
    side = np.nonzero(centroids[:, 1] > centroids[:, 0])[0]
    normal = np.array([-1.0, 1.0, 0.0]) / ct.S2
    tau, _ = ct.jump_constants(problem["regions"][0]["alpha"])
    candidate, open_only = nodes[tets].copy(), nodes[tets].copy()
    candidate[side] += opening * normal + (opening + excess) / tau * np.array([0.0, 0.0, 1.0])
    open_only[side] += 0.1 * normal
    return problem, arrays, candidate, open_only


def test_drucker_prager_jump_cone_is_repaired_on_bernstein_coefficients():
    """A jump that leaves its cone by 1e-10 on one plane is repaired with a field that only opens there."""
    problem, arrays, candidate, open_only = opening_with_slip(1e-3, 1e-10)
    rows = ct.signed_jump_conditions(problem, arrays, candidate)
    assert max(float(coefficient.max()) for _, coefficient in rows) == pytest.approx(1e-10, rel=1e-3)
    interior = {"interior_element_velocity": open_only, "interior_footing_velocity": NO_FOOTING}
    doc, more = upper_result("dp_free_hydrostatic", problem, arrays, candidate, NO_FOOTING, ct.JUMP_ID, **interior)
    outcome = certified(problem, arrays, doc, more)
    checks = outcome.certificate["checks"]
    assert 0.0 < checks["repair_mu"] < 1e-7 and checks["rho_jump_cone"] <= T["TOL_CONE_MARGIN"]
    assert outcome.method["interior_field"] == {"source": "result", "sha256": ct.interior_field_sha256("upper", ct.JUMP_ID, more)}
    rows = ct.signed_jump_conditions(problem, arrays, outcome.fields["element_velocity"])
    assert max(float(coefficient.max()) for _, coefficient in rows) <= T["TOL_CONE_MARGIN"] * 2e-3
    value = outcome.certificate["value_certified"]
    assert 5.0 / 3.0 - 2.0 * outcome.certificate["floor"] <= value <= (5.0 / 3.0) * 1.01, "an admissible field bounds from above"
    doc, more = upper_result("dp_free_hydrostatic", problem, arrays, candidate, NO_FOOTING, ct.JUMP_ID)
    estimate(problem, arrays, doc, more, "no_admissible_correction")
    # A repair that would move the field by more than TOL_REPAIR_MAX is refused.
    _, _, far, weak = opening_with_slip(1e-1, 5e-8)
    weak = arrays["nodes"][arrays["tets"]] + (weak - arrays["nodes"][arrays["tets"]]) * 2e-5       # opens by 2e-6 only
    weak_interior = {"interior_element_velocity": weak, "interior_footing_velocity": NO_FOOTING}
    doc, more = upper_result("dp_free_hydrostatic", problem, arrays, far, NO_FOOTING, ct.JUMP_ID, **weak_interior)
    estimate(problem, arrays, doc, more, "repair_too_large")


def test_jump_conditions_have_a_velocity_scale_of_their_own():
    """17.4 step 3 under amendments 1 and 6: a jump is never scaled by a strain rate, nor by less than the field's own
    velocity, because the largest jump may be rounding. What a ratio within the margin leaves open is charged."""
    problem, arrays, _, _ = stored("dp_free_hydrostatic", ct.JUMP_ID)
    nodes, tets = arrays["nodes"], arrays["tets"]
    side = np.nonzero(nodes[tets[:, :4]].mean(axis=1)[:, 1] > nodes[tets[:, :4]].mean(axis=1)[:, 0])[0]
    model = lc.Model(problem, arrays)
    query = lc.Query(model, problem["queries"][0])
    system = lc.UpperSystem(model, query, ct.JUMP_ID)
    tau, _ = ct.jump_constants(0.2)
    for slip, code in ((1e-9, None), (1e-2, "flow_violation_too_large")):
        field = 1e3 * nodes[tets]
        field[side] += slip * np.array([0.0, 0.0, 1.0])
        state = lc.UpperState(model, system, query, system.pack(field, NO_FOOTING))
        assert state.d_scale_vol == pytest.approx(1e3 * math.sqrt(3.0)) and state.v_ref == pytest.approx(1e3, rel=1e-4)
        assert state.d_scale_jump == state.v_ref and state.rho_flow == 0.0
        assert state.rho_jump == pytest.approx(tau * slip / state.v_ref, rel=1e-3)
        doc, more = upper_result("dp_free_hydrostatic", problem, arrays, field, NO_FOOTING, ct.JUMP_ID)
        if code:
            estimate(problem, arrays, doc, more, code)
        else:
            certificate = certified(problem, arrays, doc, more).certificate
            still = lc.UpperState(model, system, query, system.pack(1e3 * nodes[tets], NO_FOOTING))
            assert certificate["checks"]["rho_defect"] > still.defect() + 1e-10, "the slip is paid for at the stress cap"
            assert certificate["value_certified"] >= 5.0 / 3.0 * (1.0 - 1e-12)
    # No jump at all: the jump ratio is 0, on the scale of the velocity.
    assert still.d_scale_jump == still.v_ref and still.rho_jump == 0.0


def test_lower_symmetry_rows_use_the_set_normal():
    """Interface 5 under amendment 1: every symmetry row of a set uses n_S, the normal of its first facet."""
    problem, arrays = case_problem("upper3d_roller_phi10", 0)
    model = lc.Model(problem, arrays)
    system = lc.LowerSystem(model, lc.Query(model, problem["queries"][0]))
    pick = np.nonzero(model.facet_kind == "symmetry")[0]
    assert len(pick) > 20 and len(model.set_normal) == 5
    rng = np.random.default_rng(3)
    sigma = rng.normal(size=(model.n_elements, 4, 6))
    boundary = (system.matrix @ system.pack(0.0, sigma))[system.kinds == "boundary"]
    free = np.sum(model.facet_kind == "free")
    rows = boundary[9 * free:].reshape(len(pick), 3, 2)
    for index, row in enumerate(pick):
        e, f = arrays["facets"][row]
        first = int(np.nonzero(arrays["facet_set"] == arrays["facet_set"][row])[0][0])
        normal, _ = ct.facet_geometry(arrays["nodes"][arrays["tets"][arrays["facets"][first][0]][:4]], int(arrays["facets"][first][1]))
        np.testing.assert_array_equal(model.set_normal[int(arrays["facet_set"][row])], normal)
        tangents = ct.tangent_basis(normal)
        for slot, vertex in enumerate(ct.FACET_VERTICES[int(f)]):
            traction = ct.voigt_n(normal) @ sigma[e, vertex]
            np.testing.assert_allclose(rows[index, slot], [tangents[0] @ traction, tangents[1] @ traction], atol=1e-13)


def test_lower_repair_larger_than_the_limit_is_refused():
    problem, arrays, result, fields = stored("vm_plate_shear", ct.LOWER_ID)
    factor = 1.0 + 5e-7           # inside TOL_CONE_ACCEPT, but zero stress repairs it only with mu of about 5e-7
    doc, more = lower_result("vm_plate_shear", problem, arrays, factor, fields["sigma"] * factor)
    outcome = certified(problem, arrays, doc, more)
    assert outcome.certificate["checks"]["repair_mu"] == pytest.approx(5e-7, rel=1e-3)
    assert outcome.certificate["value_certified"] <= 1.0
    # Under a dead load zero is not available; an interior field 1e-4 inside cannot repair 5e-7 within TOL_REPAIR_MAX.
    dead, dead_arrays = case_problem("vm_tension_dead_load", 0)
    sigma = np.zeros((len(dead_arrays["tets"]), 4, 6))
    sigma[..., 0] = ct.S3 * factor
    value = 0.6 * ct.S3 + ct.S3 * (factor - 1.0)
    near = np.zeros_like(sigma)
    near[..., 0] = ct.S3 * (1.0 - 1e-4)
    doc, more = lower_result("vm_tension_dead_load", dead, dead_arrays, value, sigma, extra_fields={"interior_sigma": near},
                             interior_value=0.6 * ct.S3 - 1e-4 * ct.S3)
    estimate(dead, dead_arrays, doc, more, "repair_too_large")


# ---------------------------------------------------------------------------------------------
# The producer cannot certify itself, and stored producer claims are ignored
# ---------------------------------------------------------------------------------------------

def test_a_field_produced_by_the_checker_itself_gets_no_gate_admissible_certificate():
    problem, arrays, result, fields = stored("vm_plate_shear", ct.CONTROL_ID)
    own = dict(result, producer={"name": lc.CHECKER_NAME, "version": lc.CHECKER_VERSION})
    own["result_sha256"] = ct.document_hash(own, fields, "result_sha256")
    certificate = lc.check(problem, arrays, own, fields).certificate
    ct.validate_certificate(certificate, problem, arrays, own)
    assert certificate["checker"]["name"] == ct.PROCEDURE_DEMO_CHECKER
    outcome = lc.check(problem, arrays, own, fields)
    ct.validate_method_report(outcome.method, certificate)
    assert not ct.gate_admissible(certificate, "ray", outcome.method) and not lc.gate_admissible(certificate, "ray", outcome.method)
    record, _ = lc.feasibility(problem, arrays, own, fields)
    assert not ct.gate_admissible(record)


def test_stored_strain_rate_and_dissipation_are_never_read():
    problem, arrays, result, fields = stored("vm_plate_shear", ct.CONTROL_ID)
    n_e = len(arrays["tets"])
    lies = dict(fields, strain_rate=np.full((n_e, 4, 6), 7.0), dissipation=np.full((n_e, 4), -3.0))
    doc, more = make_result("vm_plate_shear", problem, arrays, "upper", result["value"], lies, ct.CONTROL_ID)
    assert certified(problem, arrays, doc, more).certificate["value_certified"] == pytest.approx(1.0, rel=1e-12)


def test_reserved_checker_names_stay_out_of_the_checker():
    for path in DATA.glob("*.certificate.json"):
        committed = ct.load_document(path)[0]
        assert committed["checker"]["name"] == ct.SCHEMA_FIXTURE_CHECKER and not lc.gate_admissible(committed)


# ---------------------------------------------------------------------------------------------
# Domain claims
# ---------------------------------------------------------------------------------------------

@pytest.mark.parametrize("target,kind,weight,free,bound,expected", [
    ("box", "fixed", False, True, "upper", "box_stated"),
    ("box", "free", False, True, "lower", "box_stated"),
    ("halfspace", "fixed", False, True, "upper", "halfspace_by_zero_extension"),
    ("halfspace", "symmetry", False, True, "upper", "unverified"),
    ("halfspace", "fixed", False, True, "lower", "unverified"),
    ("halfspace", "free", False, True, "lower", "halfspace_by_zero_extension"),
    ("halfspace", "free", True, True, "lower", "unverified"),
    ("halfspace", "free", False, False, "lower", "unverified"),
    ("halfspace", "free", True, True, "upper", "unverified"),
])
def test_domain_claim_is_derived_per_bound(target, kind, weight, free, bound, expected):
    problem, arrays = ct.halfspace_problem()
    for item in problem["boundary_sets"]:
        if item["name"] in problem["domain"]["truncation_sets"]:
            item["kind"] = kind
    problem["regions"][0]["b0"] = [0.0, -1.0 if weight else 0.0, 0.0]
    problem["domain"]["exterior_load_free"] = free
    if target == "box":
        problem["domain"].update(target="box", truncation_sets=[], ground=None)
    model = lc.Model(problem, arrays)
    assert lc.supported_domain_claim(model, bound) == expected == ct.supported_domain_claim(problem, arrays, bound)


@pytest.mark.parametrize("change,code", [
    ({"truncation_sets": ["xmin", "nowhere"]}, "domain_truncation"),
    ({"truncation_sets": []}, "domain_truncation"),
    ({"symmetry_sets": ["nowhere"]}, "domain_symmetry"),
    ({"symmetry_sets": ["xmax"]}, "domain_symmetry"),            # a fixed set declared as a symmetry plane
    ({"ground": None}, "domain_ground"),
    ({"ground": {"axis": "w", "coordinate": 0.0}}, "domain_ground"),
    ({"target": "strip"}, "domain_target"),
    ({"exterior_load_free": "yes"}, "domain_target"),
    ({"target": "box"}, "domain_truncation"),                    # a box with truncation sets
])
def test_invalid_domain_declarations_are_refused_by_name(change, code):
    problem, arrays = ct.halfspace_problem()
    problem["domain"].update(change)
    problem["problem_sha256"] = ct.document_hash(problem, arrays, "problem_sha256")
    with pytest.raises(lc.Refusal) as error:
        lc.Model(problem, arrays)
    assert error.value.code == code
    _, _, result, fields = stored("vm_ground_patch_halfspace", ct.JUMP_ID)
    moved = dict(result, problem_sha256=problem["problem_sha256"])
    moved["result_sha256"] = ct.document_hash(moved, fields, "result_sha256")
    for call in (lc.check, lc.final_check, lc.feasibility):
        with pytest.raises(lc.Refusal) as error:
            call(problem, arrays, moved, fields)
        assert error.value.code == code


def test_half_space_claim_needs_coverage_of_every_face_off_the_ground():
    problem, arrays = ct.halfspace_problem()
    problem["domain"]["truncation_sets"].remove("xmin")
    assert lc.supported_domain_claim(lc.Model(problem, arrays), "upper") == "unverified"
    problem["domain"]["truncation_sets"].append("xmin")
    problem["domain"]["ground"]["coordinate"] = -1.0          # the loaded face is now off the ground plane
    assert lc.supported_domain_claim(lc.Model(problem, arrays), "upper") == "unverified"
    plate, plate_arrays = case_problem("vm_plate_shear", 0)
    plate = copy.deepcopy(plate)
    plate["domain"].update(target="halfspace", truncation_sets=["base"], ground={"axis": "y", "coordinate": 1.0})
    assert lc.supported_domain_claim(lc.Model(plate, plate_arrays), "upper") == "unverified"


# ---------------------------------------------------------------------------------------------
# Brackets, files and the contract's case evaluator
# ---------------------------------------------------------------------------------------------

def admissible_stress(problem, arrays, value, sigma):
    """(lambda, sigma) in equilibrium and well inside yield: the smallest correction of a guess that meets the rows at a
    held multiplier, scaled down. For weightless bodies whose loads all grow with lambda."""
    model = lc.Model(problem, arrays)
    system = lc.LowerSystem(model, lc.Query(model, problem["queries"][0]))
    x = system.pack(value, sigma)
    stress = system.matrix[:, system.offset:]
    for _ in range(3):
        x[system.offset:] -= lc.spla.lsmr(stress, system.matrix @ x - system.rhs, atol=1e-14, btol=1e-14, conlim=1e14, maxiter=5000)[0]
    assert np.abs(system.matrix @ x - system.rhs).max() <= 1e-12 * np.abs(x).max()
    use = np.max(lc.principal_yield(system.sigma(x), 0.0, model.alpha[:, None]) / model.k[:, None])
    x *= 0.5 / use
    return system.value(x), system.sigma(x).copy()


def case_records(name):
    """Results, certificates, method reports and feasibility records of the exact fields on every listed mesh."""
    case = CASES[name]
    results, certificates, methods, feasibility = [], [], [], []
    for mesh in range(len(case["mesh"])):
        problem, arrays = case_problem(name, mesh)
        value, sigma, velocity, footing = exact_fields(name, arrays)
        pairs = [lower_result(name, problem, arrays, value, sigma, mesh)]
        pairs += [upper_result(name, problem, arrays, velocity, footing, form, mesh) for form in (ct.CONTROL_ID, ct.JUMP_ID)]
        for doc, fields in pairs:
            outcome = lc.check(problem, arrays, doc, fields)
            results.append(doc)
            certificates.append(outcome.certificate)
            methods.append(outcome.method)
            if doc["bound"] == "upper":
                feasibility.append(lc.feasibility(problem, arrays, doc, fields)[0])
    return case, results, certificates, methods, feasibility


@pytest.mark.parametrize("name", ["vm_uniaxial_tension", "vm_plate_shear", "vm_plate_shear_offset_ref", "dp_hydrostatic_tension"])
def test_exact_case_passes_the_contract_evaluator_on_the_checker_records(name):
    case, results, certificates, methods, feasibility = case_records(name)
    assert all(item["classification"] == "certified_bound" for item in certificates)
    verdict = ct.evaluate_case(case, certificates, results, feasibility, methods)
    assert verdict["passed"] and not verdict["invalid_records"] and not verdict["stop_program"], ct.failed(verdict)
    assert {item["kind"] for item in verdict["items"]} == {"lower_le_target", "upper_ge_target", "gap_le"}
    # Without the method reports every certificate is unproved, and the case fails.
    bare = ct.evaluate_case(case, certificates, results, feasibility)
    assert not bare["passed"] and {cause for _, cause in ct.failed(bare)} == {"unproved"}
    # An estimate in place of one certificate fails the case.
    spoiled = [dict(item) for item in certificates]
    spoiled[0].update(classification="estimate", reasons=["no_interior_field"], value_certified=None, floor=None)
    assert not ct.evaluate_case(case, spoiled, results, feasibility, methods)["passed"]


def test_what_the_checker_leaves_unproved_is_never_withheld_by_the_evaluator(monkeypatch):
    """Interface 11.3 and 15.8: at 30 degrees OD2 withholds a missing certificate and nothing else. A refusal, a
    certificate without a valid method report, an ill-conditioned estimate and a result nobody answered all keep P0
    open, read through the contract's own evaluator from the checker's own records."""
    case = CASES["upper3d_fixed_phi30"]
    problem, arrays = case_problem("upper3d_fixed_phi30", 0)
    value, sigma = admissible_stress(problem, arrays, 1.0, np.zeros((len(arrays["tets"]), 4, 6)))
    result, fields = lower_result("upper3d_fixed_phi30", problem, arrays, value, sigma)
    good = lc.check(problem, arrays, result, fields)
    assert good.certified and good.method["kappa"]["method"] == "eigen_normal_rows"
    assert good.certificate["value_certified"] == pytest.approx(value) and good.certificate["checks"]["repair_mu"] == 0.0

    def lower_items(verdict):
        """The gate that reads the Lower bound of mesh 0: lower_nondecrease 0 4, which the evaluator files under mesh 4."""
        return [item for item in verdict["items"] if item["kind"] == "lower_nondecrease" and item["mesh"] == 4]

    def causes(verdict):
        return {item["cause"] for item in lower_items(verdict) if item["status"] == "fail"}

    def blocking(verdict):
        """No failed item on this mesh and formulation is withholdable, whatever else the verdict holds."""
        return all(not ct._withholdable(case, item) for item in lower_items(verdict) if item["status"] == "fail")

    def withholdable(verdict):
        return all(ct._withholdable(case, item) for item in lower_items(verdict) if item["status"] == "fail")

    # No result offered at all: missing, the one absence OD2 withholds.
    nothing = ct.evaluate_case(case)
    assert causes(nothing) == {"missing"} and withholdable(nothing)
    # The certificate with its report: the nested-pair item of mesh 0 no longer fails for mesh 0.
    proved = ct.evaluate_case(case, [good.certificate], [result], (), [good.method])
    assert not proved["invalid_records"] and causes(proved) <= {"missing"}, causes(proved)
    # A certificate without its method report, or with one that proves nothing: unproved.
    bare = ct.evaluate_case(case, [good.certificate], [result])
    assert "unproved" in causes(bare) and blocking(bare) and bare["p0_blocking"] and not bare["claim_withheld"]
    weak = dict(good.method, kappa=dict(good.method["kappa"], completeness=None))
    unproved = ct.evaluate_case(case, [good.certificate], [result], (), [weak])
    assert "unproved" in causes(unproved) and unproved["p0_blocking"] and unproved["invalid_records"][0]["kind"] == "method"
    # A refusal instead of a certificate: refused.
    refusal = lc.check(problem, arrays, result, fields, sparse_rows_max=100).refusal
    refused = ct.evaluate_case(case, (), [result], (), (), refusals=[refusal])
    assert not refused["invalid_records"] and causes(refused) == {"refused"} and blocking(refused)
    assert refused["p0_blocking"] and not refused["claim_withheld"]
    program = ct.evaluate_program([refused], required=[case["name"]])
    assert program["p0_open"] and case["name"] not in program["withheld_claims"]
    # A result that nobody answered: unchecked.
    unchecked = ct.evaluate_case(case, (), [result])
    assert causes(unchecked) == {"unchecked"} and unchecked["p0_blocking"] and not unchecked["claim_withheld"]
    # A proved bound above the cap: an estimate with equality_ill_conditioned, read as ill_conditioned.
    real = lc.Conditioning

    class Stiff(real):
        def __init__(self, *args, **kwargs):
            super().__init__(*args, **kwargs)
            self.sigma_min_lower = self.sigma_max_upper / (2.0 * T["TOL_KAPPA_CAP"])
            self.perturbation = self.residual = 0.5 * self.sigma_min_lower ** 2        # an eigenvalue route resolves it
            self.kappa = self.sigma_max_upper / self.sigma_min_lower

    monkeypatch.setattr(lc, "Conditioning", Stiff)
    stiff = estimate(problem, arrays, result, fields, "equality_ill_conditioned")
    monkeypatch.undo()
    ill = ct.evaluate_case(case, [stiff.certificate], [result], (), [stiff.method])
    assert not ill["invalid_records"] and "ill_conditioned" in causes(ill) and ill["p0_blocking"] and not ill["claim_withheld"]
    # An ordinary estimate stays an estimate, which OD2 may withhold at 30 degrees.
    ordinary = dict(stiff.certificate, reasons=["no_interior_field"])
    plain = ct.evaluate_case(case, [ordinary], [result])
    assert causes(plain) == {"estimate"} and withholdable(plain)


def test_bracket_record_and_files_are_in_the_frozen_format(tmp_path):
    name = "vm_plate_shear"
    problem, arrays, low, low_fields = stored(name, ct.LOWER_ID)
    lower = lc.check(problem, arrays, low, low_fields)
    for formulation in (ct.CONTROL_ID, ct.JUMP_ID):
        _, _, high, high_fields = stored(name, formulation)
        upper = lc.check(problem, arrays, high, high_fields)
        record = lc.bracket(lower.certificate, upper.certificate, lower.method, upper.method)
        ct.validate_bracket(record, lower.certificate, upper.certificate, lower.method, upper.method)
        assert record["status"] == "bracket" and 0.0 <= record["gap"] <= 1e-9 and record["domain_claim"] == "box_stated"
        paths = [lc.write_outcome(tmp_path, low, lower), lc.write_outcome(tmp_path, high, upper),
                 lc.write_bracket(tmp_path, low, high, record)]
        assert [path.name for path in paths] == [
            f"{ct.record_stem(name, ct.LOWER_ID)}.certificate.json", f"{ct.record_stem(name, formulation)}.certificate.json",
            f"{ct.bracket_stem(name, ct.LOWER_ID, formulation)}.bracket.json"]
        for path, document in zip(paths, (lower.certificate, upper.certificate, record)):
            assert ct.load_document(path)[0] == document, "strict JSON, no non-finite number, nothing lost"
        assert (tmp_path / f"{ct.record_stem(name, formulation)}.certificate.method.json").exists()
        feasibility, _ = lc.feasibility(problem, arrays, high, high_fields)
        path = lc.write_feasibility(tmp_path, high, feasibility)
        assert path.name == f"{ct.record_stem(name, formulation)}.feasibility.json"
        ct.validate_feasibility(ct.load_document(path)[0], problem)


def test_method_report_is_written_in_the_frozen_schema_and_gates_need_it(tmp_path):
    """Interface 15.9: the report beside the certificate says how kappa_eq was proved and which rows were skipped.
    The checker's own reading of the rules and the contract's validator must agree on every bent report."""
    problem, arrays, result, fields = stored("vm_plate_shear", ct.LOWER_ID)
    outcome = certified(problem, arrays, result, fields)
    path = lc.write_outcome(tmp_path, result, outcome)
    beside = path.with_name(f"{ct.record_stem('vm_plate_shear', ct.LOWER_ID)}.certificate.method.json")
    assert path.name.endswith(".certificate.json") and beside.exists()
    certificate, method = lc.read_gate_certificate(path)
    assert certificate == outcome.certificate and method == outcome.method == ct.load_document(beside)[0]
    ct.validate_method_report(method, certificate, problem, result, fields, arrays)
    assert method["certificate_sha256"] == ct.certificate_hash(certificate) == lc.certificate_hash(certificate)
    kappa = method["kappa"]
    assert kappa["method"] == "dense_svd" and kappa["kappa_upper"] == certificate["checks"]["kappa_eq"]
    assert kappa["kappa_upper"] == kappa["sigma_max_upper"] / kappa["sigma_min_lower"] and kappa["perturbation_bound"] > 0.0
    assert kappa["residual"] is None and kappa["completeness"] is None
    rows = method["dependent_rows"]
    assert method["rows_skipped"] == sum(proof["count"] for proof in rows["proofs"]) == rows["n_rows"] - rows["rank"] > 0

    def bent(**changes):
        doc = {key: (dict(value) if isinstance(value, dict) else value) for key, value in method.items()}
        for key, value in changes.items():
            if "." in key:
                outer, inner = key.split(".")
                doc[outer][inner] = value
            else:
                doc[key] = value
        return doc

    cases = [
        bent(**{"kappa.kappa_upper": kappa["kappa_upper"] * 0.5}), bent(**{"kappa.sigma_min_lower": kappa["sigma_min_lower"] * 0.5}),
        bent(**{"kappa.sigma_min_lower": 0.0}), bent(**{"kappa.method": "lanczos"}), bent(**{"kappa.residual": 1e-9}),
        bent(**{"kappa.method": "eigen_normal_rows", "kappa.residual": 1e-12}),               # an eigenvalue route with no completeness
        bent(**{"kappa.method": "eigen_normal_rows", "kappa.residual": 1e-12,
                "kappa.completeness": {"route": "inertia", "shift": 1e-13, "count_below": method["rows_skipped"]}}),
        bent(**{"kappa.method": "eigen_normal_rows", "kappa.residual": 1e-12,
                "kappa.completeness": {"route": "inertia", "shift": kappa["sigma_min_lower"] ** 2 * 2.0, "count_below": 0}}),
        bent(rows_skipped=method["rows_skipped"] + 1), bent(**{"dependent_rows.proofs": rows["proofs"][:1]}),
        bent(**{"dependent_rows.proofs": [dict(proof, residual_bound=1.0) if proof["route"] != "shape_forced_zeros" else proof
                                          for proof in rows["proofs"]]}),
        bent(**{"dependent_rows.proofs": rows["proofs"] + [{"route": "guess", "count": 1, "residual_bound": 0.0}]}),
        bent(interior_field={"source": "none", "sha256": None}), bent(interior_field={"source": "result", "sha256": "abc"}),
        bent(certificate_sha256="0" * 64), bent(checker={"name": "someone", "version": "1"}), bent(query_id="other"),
        {key: value for key, value in method.items() if key != "rows_skipped"}, dict(method, extra=1),
    ]
    for doc in cases:
        assert lc.method_failures(certificate, doc), doc
        with pytest.raises(ct.ContractError):
            ct.validate_method_report(doc, certificate)
        assert not lc.gate_admissible(certificate, "ray", doc) and not ct.gate_admissible(certificate, "ray", doc)
    # A valid eigenvalue report passes both readers, and each of its completeness rules is live in both.
    sparse = certified(problem, arrays, result, fields, dense_entries_max=0)
    eigen = sparse.method["kappa"]
    assert eigen["method"] == "eigen_normal_rows" and eigen["completeness"]["route"] == "inertia"
    assert eigen["completeness"]["count_below"] == sparse.method["rows_skipped"] and eigen["residual"] < eigen["completeness"]["shift"]
    assert eigen["sigma_min_lower"] ** 2 <= eigen["completeness"]["shift"] - eigen["residual"]
    for change in ({"shift": eigen["sigma_min_lower"] ** 2 * 0.5}, {"count_below": eigen["completeness"]["count_below"] - 1},
                   {"route": "ritz"}, {"shift": 0.5 * eigen["residual"]}):
        doc = dict(sparse.method, kappa=dict(eigen, completeness=dict(eigen["completeness"], **change)))
        assert lc.method_failures(sparse.certificate, doc), change
        with pytest.raises(ct.ContractError):
            ct.validate_method_report(doc, sparse.certificate)
    # A report cannot be moved to another certificate, and a certificate that changed no longer matches its report.
    other = certified(*stored("vm_plate_shear", ct.CONTROL_ID))
    assert not lc.gate_admissible(other.certificate, "ray", method) and not lc.gate_admissible(certificate, "ray", other.method)
    assert not lc.gate_admissible(dict(certificate, value_certified=certificate["value_certified"] * 2.0), "ray", method)

    beside.unlink()
    assert lc.read_certificate(path) == (certificate, None)
    with pytest.raises(lc.Refusal) as error:
        lc.read_gate_certificate(path)
    assert error.value.code == "method_report_missing"
    lc.write_document(beside, bent(**{"kappa.kappa_upper": 1.0}))
    with pytest.raises(lc.Refusal) as error:
        lc.read_gate_certificate(path)
    assert error.value.code in ("method_kappa_not_proved", "method_kappa_mismatch")

    # An estimate keeps its report and stays out of every gate; one that stopped before any bound has none.
    stopped = estimate(*stored("vm_dead_gravity_shear_layer", ct.LOWER_ID), "no_interior_field")
    assert stopped.method is not None and stopped.method["kappa"]["kappa_upper"] == stopped.certificate["checks"]["kappa_eq"]
    estimate_path = lc.write_outcome(tmp_path, stored("vm_dead_gravity_shear_layer", ct.LOWER_ID)[2], stopped)
    with pytest.raises(lc.Refusal) as error:
        lc.read_gate_certificate(estimate_path)
    assert error.value.code == "certificate_not_certified"
    entry = [e for e in ct.NEGATIVE if e["id"] == "wrong_load_normalisation"][0]
    assert estimate(*ct.apply_negative(entry)[:4], "value_mismatch").method is None
    with pytest.raises(lc.Refusal) as error:
        lc.write_outcome(tmp_path, result, passes_final(*stored("vm_plate_shear", ct.CONTROL_ID)))
    assert error.value.code == "no_certificate"


def test_refusal_record_is_written_instead_of_a_certificate(tmp_path):
    """Interface 15.8: no proved bound, no certificate. The record names the kind, the stage and the system."""
    problem, arrays, result, fields = stored("vm_plate_shear", ct.JUMP_ID)
    outcome = lc.check(problem, arrays, result, fields, dense_entries_max=0, sparse_rows_max=10)
    assert outcome.certificate is None and outcome.method is None
    path = lc.write_outcome(tmp_path, result, outcome)
    assert path.name == f"{ct.record_stem('vm_plate_shear', ct.JUMP_ID)}.refusal.json"
    assert not list(tmp_path.glob("*.certificate*.json")), "a refusal is written instead of a certificate, never beside one"
    record = ct.load_document(path)[0]
    ct.validate_refusal(record, problem, result)
    assert record == outcome.refusal and set(record) == {
        "format", "format_version", "problem_sha256", "result_sha256", "query_id", "bound", "formulation", "kind", "stage",
        "detail", "resources", "budget", "checker", "tolerances"}
    assert record["kind"] == "capacity" and record["stage"] == "kappa_bound" and "value" not in record
    # Amendment 2, m4: the budget declared before the run, and the one a size limit protects.
    assert record["budget"] == {**lc.BUDGET, "exceeded": "memory"}
    # A certificate beside a refusal is an invalid record set for a gate reader.
    good = lc.check(problem, arrays, result, fields)
    lc.write_outcome(tmp_path, result, good)
    with pytest.raises(lc.Refusal) as error:
        lc.read_gate_certificate(tmp_path / f"{ct.record_stem('vm_plate_shear', ct.JUMP_ID)}.certificate.json")
    assert error.value.code == "refusal_conflict"
    # A conditioning refusal: the bound exists in no proved form, whatever the capacity.
    real = lc.Conditioning

    class Unproved(real):
        def __init__(self, *args, **kwargs):
            super().__init__(*args, **kwargs)
            self._refuse("conditioning", "dependent_rows", "a row that is only nearly dependent")

    try:
        lc.Conditioning = Unproved
        outcome = lc.check(problem, arrays, result, fields)
    finally:
        lc.Conditioning = real
    ct.validate_refusal(outcome.refusal, problem, result)
    assert (outcome.refusal["kind"], outcome.refusal["stage"]) == ("conditioning", "dependent_rows")
    assert outcome.refusal["budget"] == {**lc.BUDGET, "exceeded": None}, "a conditioning refusal ran within its budget"
    # A field made by the checker's own code is refused under the reserved name, like its certificates.
    own = dict(result, producer={"name": lc.CHECKER_NAME, "version": lc.CHECKER_VERSION})
    own["result_sha256"] = ct.document_hash(own, fields, "result_sha256")
    demo = lc.check(problem, arrays, own, fields, dense_entries_max=0, sparse_rows_max=10).refusal
    assert demo["checker"]["name"] == ct.PROCEDURE_DEMO_CHECKER and not ct.is_gate_checker(demo)


def test_interior_field_of_a_repair_is_recorded():
    problem, arrays, result, fields = stored("dp_uniaxial_tension", ct.CONTROL_ID)
    assert certified(problem, arrays, result, fields).method["interior_field"] == {"source": "none", "sha256": None}
    mutation = [e for e in ct.NEGATIVE if e["id"] == "dissipation_charge_as_repair"][0]["mutation"]
    velocity = fields["velocity"].copy()
    velocity[mutation["node"], mutation["component"]] += mutation["amount"]
    interior = {"interior_velocity": arrays["nodes"].copy(), "interior_footing_velocity": NO_FOOTING}
    doc, more = upper_result("dp_uniaxial_tension", problem, arrays, velocity, NO_FOOTING, ct.CONTROL_ID, **interior)
    outcome = certified(problem, arrays, doc, more)
    assert outcome.certificate["checks"]["repair_mu"] > 0.0
    assert outcome.method["interior_field"] == {"source": "result", "sha256": ct.interior_field_sha256("upper", ct.CONTROL_ID, more)}
    # The identity is that of the arrays used: with other interior arrays the report no longer matches the result.
    swapped = dict(more, interior_velocity=2.0 * more["interior_velocity"])
    assert lc.method_failures(outcome.certificate, outcome.method, swapped) == ["method_interior"]
    with pytest.raises(ct.ContractError) as error:
        ct.validate_method_report(outcome.method, outcome.certificate, problem, doc, swapped, arrays)
    assert error.value.code == "method_interior"
    zero = certified(*stored("vm_plate_shear", ct.LOWER_ID))
    assert zero.method["interior_field"] == {"source": "zero", "sha256": None} and zero.certificate["checks"]["repair_mu"] > 0.0


def rebound(certificate, method, **changes):
    """A certificate with changed numbers and a method report bound to it again: test tooling for bracket statuses."""
    changed = dict(certificate, **changes)
    if "value_certified" in changes:                # the value is that of the submitted field (17.7)
        changed["value_candidate"] = changes.get("value_candidate", changes["value_certified"])
    checks = changed["checks"] = dict(changed["checks"])
    if changed["bound"] == "lower":                 # rho_defect states the move in units of the certified value (19.6.3)
        share = max(1.0, abs(changed["value_candidate"] / changed["value_certified"]))
        checks["rho_defect"] = max(checks["move_bound"] * share, checks["load_defect"])
    changed["floor"] = max(T["FLOOR_MIN_REL"], checks["kappa_eq"] * checks["omega_eq"], checks["rho_defect"]) * abs(changed["value_certified"])
    return changed, dict(method, certificate_sha256=ct.certificate_hash(changed), problem_sha256=changed["problem_sha256"],
                         result_sha256=changed["result_sha256"], query_id=changed["query_id"])


def test_bracket_statuses_and_refusals():
    problem, arrays, low, low_fields = stored("vm_plate_shear", ct.LOWER_ID)
    _, _, high, high_fields = stored("vm_plate_shear", ct.CONTROL_ID)
    one, two = lc.check(problem, arrays, low, low_fields), lc.check(problem, arrays, high, high_fields)
    lower, upper, lower_method, upper_method = one.certificate, two.certificate, one.method, two.method
    within, within_method = rebound(lower, lower_method, value_certified=upper["value_certified"] + 0.5 * upper["floor"])
    record = lc.bracket(within, upper, within_method, upper_method)
    ct.validate_bracket(record, within, upper, within_method, upper_method)
    assert record["status"] == "order_within_floor" and record["gap"] is None
    above, above_method = rebound(lower, lower_method, value_certified=1.01)
    record = lc.bracket(above, upper, above_method, upper_method)
    ct.validate_bracket(record, above, upper, above_method, upper_method)
    assert record["status"] == "contradiction" and record["gap"] is None, "a certified Lower above a certified Upper"

    def refused(code, low_pair, high_pair):
        with pytest.raises(lc.Refusal) as error:
            lc.bracket(low_pair[0], high_pair[0], low_pair[1], high_pair[1])
        assert error.value.code == code

    good_low, good_high = (lower, lower_method), (upper, upper_method)
    refused("bracket_labels", good_high, good_low)
    refused("bracket_uncertified", (dict(lower, classification="estimate"), lower_method), good_high)
    refused("hash_mismatch", rebound(lower, lower_method, problem_sha256="0" * 64), good_high)
    refused("query_mismatch", rebound(lower, lower_method, query_id="other"), good_high)
    # Only gate-admissible inputs form a bracket: no missing report, no report of another certificate, no bent
    # certificate, no reserved checker name. The contract's bracket validator refuses the same pairs.
    refused("method_report_missing", (lower, None), good_high)
    refused("method_report_missing", good_low, (upper, None))
    refused("method_certificate_hash", good_low, (upper, lower_method))
    refused("method_certificate_hash", (dict(lower, value_candidate=lower["value_candidate"] * (1.0 + 5e-7)), lower_method), good_high)
    refused("floor", (dict(lower, floor=2.0 * lower["floor"]), lower_method), good_high)
    refused("value_candidate", (dict(lower, value_certified=0.5), lower_method), good_high)
    good = lc.bracket(lower, upper, lower_method, upper_method)
    for bad_low, bad_high, code in (((lower, None), good_high, "method_report_missing"),
                                    (good_low, (upper, lower_method), "method_certificate_hash")):
        with pytest.raises(ct.ContractError) as error:
            ct.validate_bracket(good, bad_low[0], bad_high[0], bad_low[1], bad_high[1])
        assert error.value.code == code
    own = dict(low, producer={"name": lc.CHECKER_NAME, "version": lc.CHECKER_VERSION})
    own["result_sha256"] = ct.document_hash(own, low_fields, "result_sha256")
    demo = lc.check(problem, arrays, own, low_fields)
    assert demo.certified and demo.certificate["checker"]["name"] == ct.PROCEDURE_DEMO_CHECKER
    refused("checker_reserved", (demo.certificate, demo.method), good_high)
    for committed in ("vm_plate_shear", "vm_uniaxial_tension"):
        stem = ct.record_stem(committed, ct.LOWER_ID)
        fixture = ct.load_document(DATA / f"{stem}.certificate.json")[0]
        fixture_method = ct.load_document(DATA / f"{stem}.certificate.method.json")[0]
        ct.validate_method_report(fixture_method, fixture)
        assert lc.method_failures(fixture, fixture_method) == [], "the committed reports are valid by both readers"
        refused("checker_reserved", (fixture, fixture_method), good_high)

    zero = "halfspace_by_zero_extension"
    low_wide, high_wide = rebound(lower, lower_method, domain_claim=zero), rebound(upper, upper_method, domain_claim=zero)
    assert lc.bracket(low_wide[0], high_wide[0], low_wide[1], high_wide[1])["domain_claim"] == zero
    assert lc.bracket(lower, high_wide[0], lower_method, high_wide[1])["domain_claim"] == "box_stated"


# ---------------------------------------------------------------------------------------------
# Kinematic feasibility
# ---------------------------------------------------------------------------------------------

@pytest.mark.parametrize("name,formulation", [
    ("vm_plate_shear", ct.CONTROL_ID), ("vm_plate_shear", ct.JUMP_ID), ("vm_uniaxial_tension", ct.JUMP_ID),
    ("vm_ground_patch_halfspace", ct.JUMP_ID), ("dp_uniaxial_tension", ct.CONTROL_ID), ("dp_free_hydrostatic", ct.JUMP_ID),
])
def test_certified_upper_is_a_feasibility_witness(name, formulation):
    problem, arrays, result, fields = stored(name, formulation)
    record, report = lc.feasibility(problem, arrays, result, fields)
    ct.validate_feasibility(record, problem)
    assert record["status"] == "formulation_feasible" and ct.gate_admissible(record) and lc.gate_admissible(record)
    assert record["witness_result_sha256"] == result["result_sha256"] and record["witness_residual"] <= T["TOL_FEAS_OK"]
    assert record["rho_feas"] <= T["TOL_FEAS_OK"] and record["denominator"] > 0.0
    assert record["nullity"] == record["n_unknowns"] - record["rank"]
    if problem["footings"]:
        assert record["footing_modes"] >= 1
    else:
        assert record["footing_modes"] is None, "no footing: the count does not apply"
    if any(region.get("alpha", 0.0) > 0.0 for region in problem["regions"]):
        assert record["rho_feas"] == record["witness_residual"], "frictional: the witness alone"
    assert report["witness_reasons"] == []


LOCKED_PULL = """
case vm_locked_pull
units       length m; force kN; stress kPa
box         0 0 0 1 1 1
mesh        1 1 1
mesh        2 2 2
region      soil von_mises k 1.0
boundary    x0 fixed plane x 0
boundary    x1 fixed plane x 1
boundary    z0 fixed plane z 0
boundary    z1 fixed plane z 1
boundary    y0 fixed plane y 0
boundary    y1 traction plane y 1 t1 0 1 0
query       q ray
end
"""


@pytest.mark.parametrize("mesh", [0, 1])
@pytest.mark.parametrize("formulation", [ct.CONTROL_ID, ct.JUMP_ID])
def test_locked_space_is_reported_as_a_formulation_result(mesh, formulation):
    """Five fixed faces and a normal pull on the sixth: the divergence theorem gives W1 = 0 for every isochoric
    field with no normal jump, so the space has no mechanism for this load, whatever its nullity."""
    case = ct.parse_case_text(LOCKED_PULL)["vm_locked_pull"]
    problem, arrays = ct.build_case_problem(case, mesh)
    nodes = arrays["nodes"]
    velocity = np.zeros_like(nodes)
    velocity[:, 1] = np.where(np.abs(nodes[:, 1] - 1.0) < 1e-12, 1.0, 0.0)       # does work, is not isochoric
    doc, fields = upper_result("vm_locked_pull", problem, arrays, velocity, NO_FOOTING, formulation, mesh)
    record, report = lc.feasibility(problem, arrays, doc, fields)
    ct.validate_feasibility(record, problem)
    assert record["status"] == "formulation_infeasible" and record["rho_feas"] >= 0.1 > T["TOL_FEAS_LOCKED"]
    assert record["witness_result_sha256"] is None and record["witness_residual"] is None
    assert report["witness_reasons"] == ["projection_move_too_large"] and not ct.gate_admissible(record)
    if formulation == ct.JUMP_ID and mesh == 1:
        assert record["nullity"] > 100, "a large kernel and still locked: nullity does not decide"


def test_locked_verdict_shows_its_least_squares_status_and_bounds():
    case = ct.parse_case_text(LOCKED_PULL)["vm_locked_pull"]
    problem, arrays = ct.build_case_problem(case, 1)
    nodes = arrays["nodes"]
    velocity = np.zeros_like(nodes)
    velocity[:, 1] = np.where(np.abs(nodes[:, 1] - 1.0) < 1e-12, 1.0, 0.0)
    doc, fields = upper_result("vm_locked_pull", problem, arrays, velocity, NO_FOOTING, ct.JUMP_ID, 1)
    record, report = lc.feasibility(problem, arrays, doc, fields)
    for part in ("numerator", "denominator"):
        item = report["least_squares"][part]
        assert all(run["istop"] in (0, 1, 2, 4, 5) for run in item["lsmr"]) and len(item["lsmr"]) == 2
        assert item["lsmr"][0]["relative_residual"] <= lc.LSMR_COMPATIBLE, "the reference work lies in the row space: no mechanism"
        assert 0.0 < item["lower"] <= item["upper"] and item["lower"] == pytest.approx(item["upper"], rel=1e-6)
    assert "stop statuses" in record["method"] and "relative residual" in record["method"]
    assert record["numerator"] == report["least_squares"]["numerator"]["upper"]
    assert record["denominator"] == report["least_squares"]["denominator"]["lower"]


def test_least_squares_that_did_not_converge_gives_no_feasibility_record(monkeypatch):
    case = ct.parse_case_text(LOCKED_PULL)["vm_locked_pull"]
    problem, arrays = ct.build_case_problem(case, 0)
    velocity = np.zeros_like(arrays["nodes"])
    velocity[:, 1] = np.where(np.abs(arrays["nodes"][:, 1] - 1.0) < 1e-12, 1.0, 0.0)
    doc, fields = upper_result("vm_locked_pull", problem, arrays, velocity, NO_FOOTING, ct.JUMP_ID)
    real = lc.spla.lsmr

    def stalled(*args, **kwargs):
        out = list(real(*args, **kwargs))
        out[1] = 7                                       # the iteration limit
        return tuple(out)

    monkeypatch.setattr(lc.spla, "lsmr", stalled)
    with pytest.raises(lc.CapacityRefusal) as error:
        lc.feasibility(problem, arrays, doc, fields)
    assert "LSMR stopped with status 7" in str(error.value)
    monkeypatch.undo()

    # Explicit points alone bound the minimum from above only: without a bound from below there is no locked verdict.
    seminorm = lc._least_seminorm

    def unbounded(*args, **kwargs):
        return dict(seminorm(*args, **kwargs), lower=0.0)

    monkeypatch.setattr(lc, "_least_seminorm", unbounded)
    with pytest.raises(lc.CapacityRefusal):
        lc.feasibility(problem, arrays, doc, fields)


def test_feasibility_rank_leaves_out_the_query_normalisation_rows():
    case = copy.deepcopy(CASES["vm_plate_shear"])
    for item in case["boundaries"]:
        if item["kind"] == "traction":
            item["kind"] = "free"
            item.pop("t1")
    base, arrays = ct.build_case_problem(case, 0)
    problem = variant(base, arrays, {"id": "q", "form": "support", "restrained": [[0, 2]], "direction": [[1.0, 0, 0, 0, 0, 0]]})
    velocity = np.zeros_like(arrays["nodes"])
    velocity[:, 0] = arrays["nodes"][:, 1]
    made = {"velocity": velocity, "footing_velocity": np.array([[1.0, 0, 0, 0, 0, 0]])}
    doc, fields = make_result("vm_plate_shear", problem, arrays, "upper", 1.0, made, ct.CONTROL_ID)
    record, report = lc.feasibility(problem, arrays, doc, fields)
    ct.validate_feasibility(record, problem)
    model = lc.Model(problem, arrays)
    system = lc.UpperSystem(model, lc.Query(model, problem["queries"][0]), ct.CONTROL_ID)
    assert np.sum(system.kinds == "support") == 5 and np.sum(system.kinds == "restrained") == 1
    assert record["n_rows"] == system.matrix.shape[0] - 5, "V = d is the normalisation, not a row of E"
    ray, _ = lc.feasibility(*stored("vm_plate_shear", ct.CONTROL_ID))
    assert record["rank"] == ray["rank"] + 1 and record["footing_modes"] == ray["footing_modes"] - 1, "one restrained component more"
    assert record["status"] == "formulation_feasible" and record["rho_feas"] <= T["TOL_FEAS_OK"]


def test_feasible_space_without_a_valid_witness_is_inconclusive():
    problem, arrays, result, fields = stored("vm_plate_shear", ct.JUMP_ID)
    backwards = {"element_velocity": -fields["element_velocity"], "footing_velocity": -fields["footing_velocity"]}
    doc, more = make_result("vm_plate_shear", problem, arrays, "upper", -result["value"], backwards, ct.JUMP_ID)
    record, report = lc.feasibility(problem, arrays, doc, more)
    ct.validate_feasibility(record, problem)
    assert report["witness_reasons"] == ["work_nonpositive"]
    assert record["status"] == "inconclusive" and record["rho_feas"] <= T["TOL_FEAS_OK"] and record["witness_residual"] is None
    assert not ct.gate_admissible(record)


def test_frictional_witness_outside_the_cone_is_inconclusive_never_infeasible():
    entry = [e for e in ct.NEGATIVE if e["id"] == "dp_flow_cone_one_vertex"][0]
    problem, arrays, result, fields, _ = ct.apply_negative(entry)
    record, report = lc.feasibility(problem, arrays, result, fields)
    ct.validate_feasibility(record, problem)
    # The projection was accepted, so the projected field is the witness field (11.1); its residual is far from zero.
    assert report["witness_reasons"] == ["flow_violation_too_large"] and record["status"] == "inconclusive"
    assert record["witness_result_sha256"] == result["result_sha256"]
    assert record["witness_residual"] == record["rho_feas"] > 1e-5 > T["TOL_FEAS_OK"]


def test_witness_residual_is_taken_at_the_projected_field_not_at_the_stored_arrays():
    """11.1 under amendment 1: stored arrays meet the equality rows only to solver accuracy. The witness field is
    what the projection of 17.4 makes of them."""
    problem, arrays, result, fields = stored("vm_plate_shear", ct.JUMP_ID)
    rng = np.random.default_rng(21)
    noisy = fields["element_velocity"] + 1e-8 * rng.normal(size=fields["element_velocity"].shape)
    doc, more = upper_result("vm_plate_shear", problem, arrays, noisy, fields["footing_velocity"], ct.JUMP_ID)
    record, report = lc.feasibility(problem, arrays, doc, more)
    ct.validate_feasibility(record, problem)
    assert report["stored_field_residual"] > 10.0 * T["TOL_FEAS_OK"], "the stored arrays alone would not pass"
    assert record["witness_residual"] <= 1e-12 and record["status"] == "formulation_feasible" and ct.gate_admissible(record)
    assert record["witness_result_sha256"] == doc["result_sha256"]
    # Without a footing the count of footing modes is null, with the rank computed or not (11.1).
    for name, formulation in (("vm_uniaxial_tension", ct.JUMP_ID), ("dp_free_hydrostatic", ct.JUMP_ID)):
        for options in ({}, {"feasibility_dense_unknowns": 0}):
            free, _ = lc.feasibility(*stored(name, formulation), **options)
            ct.validate_feasibility(free, stored(name, formulation)[0])
            assert free["footing_modes"] is None and (free["rank"] is None) == bool(options) and free["status"] == "formulation_feasible"
    skipped, _ = lc.feasibility(problem, arrays, doc, more, feasibility_dense_unknowns=0)
    assert (skipped["rank"], skipped["nullity"], skipped["footing_modes"]) == (None, None, None), "skipped together"


# ---------------------------------------------------------------------------------------------
# Other query forms
# ---------------------------------------------------------------------------------------------

def variant(problem, arrays, query):
    doc = copy.deepcopy(problem)
    doc["queries"] = [query]
    doc["problem_sha256"] = ct.document_hash(doc, arrays, "problem_sha256")
    ct.validate_problem(doc, arrays)
    return doc


def test_fixed_components_query_is_a_ray_with_its_fixed_values():
    base, arrays = case_problem("vm_plate_shear", 0)
    direction = base["queries"][0]["F1"]
    problem = variant(base, arrays, {"id": "q", "form": "fixed_components", "restrained": [], "fixed": [[0, 1, 0.0], [0, 2, 0.0]],
                                     "direction": direction})
    value, sigma, velocity, footing = exact_fields("vm_plate_shear", arrays)
    doc, fields = lower_result("vm_plate_shear", problem, arrays, value, sigma)
    low = certified(problem, arrays, doc, fields)
    lower = low.certificate
    # The contract's fixture tooling reads F0 and F1 of a ray; the value of this field is k = 1 (interface 16.2).
    made = {"element_velocity": velocity[arrays["tets"]], "footing_velocity": footing}
    doc, fields = make_result("vm_plate_shear", problem, arrays, "upper", 1.0, made, ct.JUMP_ID)
    high = certified(problem, arrays, doc, fields)
    upper = high.certificate
    assert 1.0 - 1e-9 <= lower["value_certified"] < 1.0 and upper["value_certified"] == pytest.approx(1.0, rel=1e-11)
    assert upper["checks"]["work_reference"] == pytest.approx(1.0)
    ct.validate_bracket(lc.bracket(lower, upper, low.method, high.method, "fixed_components"), lower, upper, low.method, high.method)


def test_support_query_gives_a_point_and_a_half_space():
    """Plate on a block with free sides and no reference load: d^T R with d the plate's x translation."""
    case = copy.deepcopy(CASES["vm_plate_shear"])
    for item in case["boundaries"]:
        if item["kind"] == "traction":
            item["kind"] = "free"
            item.pop("t1")
    base, arrays = ct.build_case_problem(case, 0)
    problem = variant(base, arrays, {"id": "q", "form": "support", "restrained": [], "direction": [[1.0, 0, 0, 0, 0, 0]]})
    guess = np.zeros((len(arrays["tets"]), 4, 6))
    # A value of 0 is no candidate: a floor relative to it means nothing (19.6.1).
    estimate(problem, arrays, *lower_result("vm_plate_shear", problem, arrays, 0.0, guess), "no_candidate")
    guess[..., 3] = 1.0
    value, sigma = admissible_stress(problem, arrays, None, guess)
    doc, fields = lower_result("vm_plate_shear", problem, arrays, value, sigma)
    low = certified(problem, arrays, doc, fields)
    lower = low.certificate
    assert 0.1 < value < 1.0 and lower["value_certified"] == pytest.approx(value) and lower["checks"]["repair_mu"] == 0.0
    velocity = np.zeros_like(arrays["nodes"])
    velocity[:, 0] = arrays["nodes"][:, 1]
    footing = np.array([[1.0, 0, 0, 0, 0, 0]])
    # The contract's fixture tooling divides by W1, which a support query does not have: the value is D - W0 = k V.
    made = {"velocity": velocity, "footing_velocity": footing}
    doc, fields = make_result("vm_plate_shear", problem, arrays, "upper", 1.0, made, ct.CONTROL_ID)
    high = certified(problem, arrays, doc, fields)
    upper = high.certificate
    assert upper["value_certified"] == pytest.approx(1.0, rel=1e-12) and upper["checks"]["work_reference"] is None
    record = lc.bracket(lower, upper, low.method, high.method, "support")
    ct.validate_bracket(record, lower, upper, low.method, high.method)
    assert record["status"] == "bracket" and record["gap"] == pytest.approx((1.0 - value) / (0.5 * (1.0 + value)))
    # A plate velocity other than d is not this query's field.
    made = {"velocity": 2.0 * velocity, "footing_velocity": 2.0 * footing}
    doc, fields = make_result("vm_plate_shear", problem, arrays, "upper", 2.0, made, ct.CONTROL_ID)
    estimate(problem, arrays, doc, fields, "projection_move_too_large")


# ---------------------------------------------------------------------------------------------
# Public files
# ---------------------------------------------------------------------------------------------

def test_conditioning_command_writes_the_table(tmp_path):
    out = tmp_path / "table.json"
    assert lc.main(["conditioning", "--out", str(out), "--cases", "vm_plate_shear", "--meshes", "0"]) == 0
    document = ct.load_document(out)[0]
    assert document["format"] == lc.FORMAT_CONDITIONING and len(document["rows"]) == 3
    assert [row["formulation"] for row in document["rows"]] == CASES["vm_plate_shear"]["formulation"]
    assert all(row["refusal"] is None and row["kappa_eq"] >= 1.0 and row["method"] == "dense_svd" for row in document["rows"])
    refusing = lc.conditioning_table(["vm_plate_shear"], [0], dense_entries_max=0, sparse_rows_max=10)
    for row in refusing["rows"]:
        assert row["kappa_eq"] is None and row["method"] is None and row["proofs"] is None
        assert row["refusal"]["kind"] == "capacity" and row["refusal"]["stage"] == "kappa_bound"


CONDITIONING_RECORD = Path(__file__).with_name("limit_conditioning_report.json")
# Amendment 3 (interface 11.2, 19.3, owner OD5): the true-3D P0 gate is meshes 0 to 4. Mesh 5 gates nothing in P0;
# its rows may stay in the record as evidence for P4 and K1 (18.3), and a refusal there fails no P0 item.
GATE_MESHES_3D = range(5)
# Amendment 4 (interface 19.4.2, owner OD7): continuous P2 is a control on the cohesion strip. The command wrote the
# committed record before that decision, when it still bound there, and the record is not edited by hand. These four rows,
# and no other control row, may stay as evidence; a record written since has none, because the command lists binding
# formulations only.
CONTROL_ROWS = {("dp_prandtl_cohesion_thin_slab", mesh, "upper.p2c-vertex.v0") for mesh in (0, 1, 2, 3)}


def test_committed_conditioning_record_covers_every_gate_mesh_and_hides_no_refusal():
    """kappa_eq on every gate mesh, as the command wrote it (interface 17.1), for every binding formulation: meshes 0 to
    4 of the eight true-3D cases (amendment 3) and every mesh of the strips. Continuous P2 is a control, so it has no
    required row, on the two Tresca strips (OD3, amendment 2 item B) and on the cohesion strip (OD7, amendment 4 item B);
    it still binds on the surcharge strip. No gate mesh is refused. Two kinds of row are optional, and no other row may
    appear: mesh-5 rows of the 3D cases, where a refusal is allowed and is a capacity refusal; and the four cohesion P2c
    rows of ``CONTROL_ROWS``, which gate nothing but, while they are in the record, meet every check of a binding row."""
    document = ct.load_document(CONDITIONING_RECORD)[0]
    assert document["format"] == lc.FORMAT_CONDITIONING and document["checker"]["name"] == lc.CHECKER_NAME
    hashes = ct.load_problem_hashes()
    gate_cases = [name for name in ct.ACTIVE if CASES[name]["class"] in lc.GATE_CLASSES]
    assert len(gate_cases) == 12 and sorted(name for name in gate_cases if CASES[name]["class"] == "upper_gate_3d") == sorted(ct.GATE_3D)
    def meshes(name):
        return GATE_MESHES_3D if CASES[name]["class"] == "upper_gate_3d" else range(len(CASES[name]["mesh"]))

    required = {(name, mesh, formulation) for name in gate_cases for mesh in meshes(name)
                for formulation in CASES[name]["formulation"]}
    evidence = {(name, mesh, formulation) for name in ct.GATE_3D for mesh in range(5, len(CASES[name]["mesh"]))
                for formulation in CASES[name]["formulation"]}
    for name, mesh, formulation in CONTROL_ROWS:
        assert CASES[name]["control"] == [formulation] and mesh in meshes(name), "a control of the contract, on a listed mesh"
    assert not CONTROL_ROWS & (required | evidence)
    rows = {(row["case"], row["mesh"], row["formulation"]): row for row in document["rows"]}
    assert len(rows) == len(document["rows"]) and required <= set(rows) <= required | evidence | CONTROL_ROWS
    assert len(required) == 116 and len(CONTROL_ROWS) == 4
    assert {("dp_prandtl_surcharge_thin_slab", mesh, ct.CONTROL_ID) for mesh in range(4)} <= required, "OD7 is cohesion only"
    assert not any(formulation == ct.CONTROL_ID and name.startswith("tresca_strip") for name, _, formulation in rows)
    refused = set()
    for (name, mesh, formulation), row in rows.items():
        assert row["problem_sha256"] == hashes[name][f"m{mesh}"], "the record is of this case on this mesh"
        if row["kappa_eq"] is None:
            assert row["refusal"]["kind"] in ct.REFUSAL_KINDS and row["refusal"]["stage"] in ct.REFUSAL_STAGES and row["refusal"]["detail"]
            assert row["rank"] is None and row["method"] is None and row["proofs"] is None, "no proof, no number"
            refused.add((name, mesh, formulation))
            continue
        assert row["refusal"] is None and row["method"] in ct.KAPPA_SVD_METHODS | ct.KAPPA_EIGEN_METHODS
        assert row["kappa_eq"] == row["sigma_max_upper"] / row["sigma_min_lower"] <= T["TOL_KAPPA_CAP"]
        assert row["kappa_eq"] * lc.TAU_EQ <= T["TOL_FLOOR_MAX"] and row["kappa_eq"] >= 1.0
        threshold = T["TOL_RANK"] * row["sigma_max_upper"]
        assert sum(proof["count"] for proof in row["proofs"]) == row["rows_skipped"] == row["n_rows"] - row["rank"]
        for proof in row["proofs"]:
            assert proof["route"] in ct.DEPENDENT_ROUTES
            assert proof["residual_bound"] is None if proof["route"] == "shape_forced_zeros" else 0.0 <= proof["residual_bound"] <= threshold
        if row["method"] in ct.KAPPA_EIGEN_METHODS:
            complete = row["completeness"]
            zeros = row["rows_skipped"] if row["method"] == "eigen_normal_rows" else row["n_unknowns"] - row["rank"]
            assert complete["route"] == "inertia" and complete["count_below"] == zeros
            assert complete["shift"] > row["residual"] >= 0.0 and row["sigma_min_lower"] ** 2 <= complete["shift"] - row["residual"]
    assert not refused & (required | CONTROL_ROWS), "every gate mesh, and every control row kept, has a proved kappa_eq"
    assert all(rows[key]["refusal"]["kind"] == "capacity" for key in refused)
    # One row is recomputed here, with the capacity the record states.
    key = ("upper3d_fixed_phi30", 0, ct.JUMP_ID)
    again = lc.conditioning_report(*case_problem(key[0], key[1]), "q", key[2], **document["capacity"])
    assert again["kappa_eq"] == pytest.approx(rows[key]["kappa_eq"], rel=1e-9) and again["rank"] == rows[key]["rank"]


# ---------------------------------------------------------------------------------------------
# Amendment 2 (interface 19.2): the declared apex face Z, n_S, budgets, witness keys, the gate path
# ---------------------------------------------------------------------------------------------

def apex_fixture(name):
    entry = [e for e in ct.NEGATIVE if e["id"] == name][0]
    problem, arrays, result, fields, _ = ct.apply_negative(entry)
    return problem, arrays, result, fields


def rehash(result, fields):
    result = dict(result)
    result["result_sha256"] = ct.document_hash(result, fields, "result_sha256")
    return result


def test_set_normal_is_the_stated_formula_bitwise_on_a_tilted_plane():
    """Amendment 2, m6: n_S by the exact formula and evaluation order, the same bits as the contract's executable form,
    on every stored symmetry set and on the same sets after a rotation that tilts every plane."""
    angle = 0.3
    turn = np.array([[1.0, 0.0, 0.0], [0.0, math.cos(angle), -math.sin(angle)], [0.0, math.sin(angle), math.cos(angle)]])
    turn = turn @ np.array([[math.cos(0.7), 0.0, math.sin(0.7)], [0.0, 1.0, 0.0], [-math.sin(0.7), 0.0, math.cos(0.7)]])
    seen = 0
    for path in sorted(DATA.glob("*.m0.problem.json")):
        problem, arrays = ct.load_document(path)
        kinds = [item["kind"] for item in problem["boundary_sets"]]
        if "symmetry" not in kinds:
            continue
        for tilted in (False, True):
            mesh = dict(arrays, nodes=arrays["nodes"] @ turn.T) if tilted else arrays
            model = lc.Model(problem, mesh)
            for s, kind in enumerate(kinds):
                if kind == "symmetry":
                    np.testing.assert_array_equal(model.set_normal[s], ct.symmetry_set_normal(problem, mesh, s))
                    seen += 1
    assert seen >= 4


def test_apex_face_rows_are_the_arguments_the_contract_names():
    """19.2.1 item 4: six rows d_ei (Voigt, engineering shear) per flow entry and three rows c_B per jump entry, in Z
    order, checked against the contract's own operator on a random broken field."""
    problem, arrays, result, fields = apex_fixture("apex_zero_full_face")
    model = lc.Model(problem, arrays)
    query = lc.Query(model, problem["queries"][0])
    entries = [(0, 0), (0, 7), (0, 4 * model.n_elements - 1), (1, 2), (1, 6 * len(model.int_minus) - 1)]
    system = lc.UpperSystem(model, query, ct.JUMP_ID, entries)
    field = np.random.default_rng(3).standard_normal((model.n_elements, 10, 3))
    x = system.pack(field, np.zeros((model.n_footings, 6)))
    rows = system.kinds == "apex"
    assert int(rows.sum()) == 3 * 6 + 2 * 3
    np.testing.assert_allclose(system.matrix[np.nonzero(rows)[0]] @ x, ct.apex_zero_row_values(arrays, field, entries),
                               rtol=1e-12, atol=1e-12)
    plain = lc.UpperSystem(model, query, ct.JUMP_ID)
    assert system.matrix.shape[0] == plain.matrix.shape[0] + int(rows.sum()) and list(system.kinds[: len(plain.kinds)]) == list(plain.kinds)


@pytest.mark.parametrize("change, code", [
    ("unsorted", "apex_zero_invalid"), ("duplicate", "apex_zero_invalid"), ("kind", "apex_zero_invalid"),
    ("index", "apex_zero_invalid"), ("empty", "apex_zero_invalid"), ("dtype", "apex_zero_invalid"),
    ("dual_alone", "apex_zero_invalid"), ("dual_shape", "apex_zero_invalid"), ("dual_tail", "apex_zero_invalid"),
    ("no_field", "result_arrays_without_solution"),
])
def test_declared_face_is_validated(change, code):
    """19.2.1 item 1: encoding, order, uniqueness, the dual's form, and no face without a field."""
    problem, arrays, result, fields = apex_fixture("apex_zero_full_face")
    fields = dict(fields)
    z = fields["apex_zero"]
    result = dict(result)
    if change == "unsorted":
        fields["apex_zero"] = z[::-1].copy()
    elif change == "duplicate":
        fields["apex_zero"] = np.vstack([z[:1], z]).astype("<i8")
    elif change == "kind":
        fields["apex_zero"] = np.vstack([z, [[2, 0]]]).astype("<i8")
    elif change == "index":
        fields["apex_zero"] = np.vstack([z, [[1, 10 ** 6]]]).astype("<i8")
    elif change == "empty":
        fields["apex_zero"] = np.zeros((0, 2), dtype="<i8")
    elif change == "dtype":
        fields["apex_zero"] = z.astype("<i4")
    elif change == "dual_alone":
        del fields["apex_zero"]
        fields["apex_zero_dual"] = np.ones((len(z), 6))
    elif change == "dual_shape":
        fields["apex_zero_dual"] = np.ones((len(z), 3))
    elif change == "dual_tail":
        dual = np.zeros((len(z), 6))
        dual[0, 4] = 1.0
        fields["apex_zero_dual"] = dual
    elif change == "no_field":
        result.update(solver_status="primal_infeasible", value=None, objective=None)
    result = rehash(result, fields)
    with pytest.raises(lc.Refusal) as error:
        lc.check(problem, arrays, result, fields)
    assert error.value.code == code
    with pytest.raises(ct.ContractError) as contract:
        ct.validate_result(result, fields, problem, arrays)
    assert contract.value.code in (code, "array_shape", "result_value_without_solution", "result_arrays_without_solution")


def test_face_is_refused_where_no_cone_has_an_apex_and_outside_the_jump_formulation():
    """19.2.1 item 1: a flow entry needs alpha > 0, a jump entry the jump formulation with tau > 0."""
    problem, arrays, result, fields = stored("vm_plate_shear", ct.JUMP_ID)
    for rows in ([[0, 0]], [[1, 0]]):
        faced = dict(fields, apex_zero=np.array(rows, dtype="<i8"))
        with pytest.raises(lc.Refusal) as error:
            lc.check(problem, arrays, rehash(result, faced), faced)
        assert error.value.code == "apex_zero_invalid", rows
    problem, arrays, result, fields = stored("dp_uniaxial_tension", ct.CONTROL_ID)
    faced = dict(fields, apex_zero=np.array([[1, 0]], dtype="<i8"))
    with pytest.raises(lc.Refusal) as error:
        lc.check(problem, arrays, rehash(result, faced), faced)
    assert error.value.code == "apex_zero_invalid"
    faced = dict(fields, apex_zero=np.array([[0, 0]], dtype="<i8"))      # a flow entry is allowed in the control
    outcome = lc.check(problem, arrays, rehash(result, faced), faced)
    assert outcome.refusal is None and outcome.method is not None and outcome.method["apex_zero"]["count"] == 1


def test_face_rows_and_not_only_the_exclusion_stop_a_hidden_violation(monkeypatch):
    """Review fix M1: the Z rows are what end the hiding fixture with projection_move_too_large. Without them the
    field is never moved, and only the rho_apex limit (item 9) still stops it; a checker that also left that out would
    certify a violated field. A checker that ignores Z altogether fails the full face. This checker does neither."""
    hide = apex_fixture("apex_zero_hides_violation")
    full = apex_fixture("apex_zero_full_face")
    estimate(*hide, "projection_move_too_large")
    certified(*full)
    with monkeypatch.context() as patch:
        patch.setattr(lc.UpperSystem, "apex_row_operator",
                      lambda self, entries: (np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int64), np.zeros(0), 0))
        mutant = is_estimate(lc.check(*hide), "flow_violation_too_large")
        checks = mutant.certificate["checks"]
        assert checks["projection_move"] == 0.0 and checks["rho_flow"] <= T["TOL_CONE_MARGIN"]
        assert checks["rho_jump_cone"] <= T["TOL_CONE_MARGIN"], "outside Z every condition holds"
        assert 1e-5 < checks["rho_apex"] < 1e-2, "only the size of the Z arguments shows the violation"
    with monkeypatch.context() as patch:
        patch.setattr(lc, "apex_zero_entries", lambda model, result, arrays: None)
        assert not lc.check(*full).certified, "the mutant that ignores Z cannot certify the full face"


def test_dissipation_is_never_credited_on_the_face_or_off_it():
    """19.2.1 item 8 as amendment 6 replaces it: psi >= 0 of 19.6.2 for every condition, Z included, so a face changes no
    value and an opening of the wrong sign takes nothing off it."""
    problem, arrays, result, fields = apex_fixture("apex_zero_full_face")
    model = lc.Model(problem, arrays)
    query = lc.Query(model, problem["queries"][0])
    entries = [tuple(int(v) for v in row) for row in fields["apex_zero"]]
    faced, plain = lc.UpperSystem(model, query, ct.JUMP_ID, entries), lc.UpperSystem(model, query, ct.JUMP_ID)
    field = fields["element_velocity"].copy()
    f, b = divmod(entries[0][1], 6)
    e1, f1 = model.int_minus[f]
    field[e1, model.int_local_minus[f]] += 1e-3 * model.normal[e1, f1]      # the owners overlap: o < 0 on the facet
    x = faced.pack(field, fields["footing_velocity"])
    with_z, without = lc.UpperState(model, faced, query, x), lc.UpperState(model, plain, query, x)
    assert without.opening[f].min() < -9e-4 and with_z.dissipation == without.dissipation
    assert with_z.value > with_z.plain_value + 1e-4, "the plain formula credits the overlap"
    assert with_z.rho_apex > 0.0 and without.rho_apex is None


def test_kappa_is_proved_on_the_augmented_system_or_refused():
    """19.2.1 item 5: kappa_eq of the system with the Z rows, by the routes of 17.1, or a refusal; never the kappa_eq
    of the system without Z."""
    problem, arrays, result, fields = apex_fixture("apex_zero_full_face")
    outcome = certified(problem, arrays, result, fields)
    model = lc.Model(problem, arrays)
    query = lc.Query(model, problem["queries"][0])
    entries = [tuple(int(v) for v in row) for row in fields["apex_zero"]]
    faced = lc.UpperSystem(model, query, ct.JUMP_ID, entries)
    rows = outcome.method["dependent_rows"]
    assert rows["n_rows"] == faced.matrix.shape[0] == 3 * len(entries) + lc.UpperSystem(model, query, ct.JUMP_ID).matrix.shape[0]
    assert outcome.method["rows_skipped"] == rows["n_rows"] - rows["rank"]
    assert outcome.report["rows"] == faced.matrix.shape[0]
    # The sparse route proves the same system, with its own proofs of every dependent row.
    sparse = lc.check(problem, arrays, result, fields, dense_entries_max=0)
    if sparse.refusal is None:
        assert sparse.certified and sparse.method["dependent_rows"]["n_rows"] == rows["n_rows"]
        assert sparse.method["dependent_rows"]["rank"] == rows["rank"]
    else:
        ct.validate_refusal(sparse.refusal, problem, result)
    # Without the capacity, a refusal and no certificate: kind capacity, the memory budget named.
    refused = lc.check(problem, arrays, result, fields, dense_entries_max=0, sparse_rows_max=10)
    assert refused.certificate is None and refused.method is None
    ct.validate_refusal(refused.refusal, problem, result)
    assert refused.refusal["kind"] == "capacity" and refused.refusal["budget"]["exceeded"] == "memory"
    assert refused.refusal["resources"]["n_rows"] == rows["n_rows"]


def test_z_forced_is_a_diagnostic_and_never_a_gate():
    """19.2.1 item 11: proved only when this checker verifies the dual, unproved otherwise, absent without one; the
    certificate does not depend on it."""
    problem, arrays, result, fields = apex_fixture("apex_zero_full_face")
    absent = certified(problem, arrays, result, fields)
    assert absent.method["apex_zero"]["z_forced"] == "absent"
    for dual in (np.zeros((len(fields["apex_zero"]), 6)), np.tile([1.0, 0.0, 0.0, 0.0, 0.0, 0.0], (len(fields["apex_zero"]), 1))):
        faced = dict(fields, apex_zero_dual=dual)
        outcome = certified(problem, arrays, rehash(result, faced), faced)
        assert outcome.method["apex_zero"]["z_forced"] == "unproved"     # no step-2 row to carry the reduction
        assert outcome.certificate["value_certified"] == absent.certificate["value_certified"]
        assert outcome.certificate["checks"] == absent.certificate["checks"]

    # A proved instance: every face of the cube fixed, so a flow condition whose seven nodes all sit on exterior
    # facets of its element is forced by the fixed rows alone, with y any stress strictly inside the dual cone.
    fixed = copy.deepcopy(problem)
    for item in fixed["boundary_sets"]:
        item["kind"] = "fixed"
    fixed["regions"][0]["b1"] = [1.0, 0.0, 0.0]                      # the query needs a reference load
    zero = dict(arrays, t0=np.zeros_like(arrays["t0"]), t1=np.zeros_like(arrays["t1"]))
    model = lc.Model(fixed, zero)
    query = lc.Query(model, fixed["queries"][0])
    exterior = {(int(e), int(f)) for e, f in model.ext}
    entry = None
    for e in range(model.n_elements):
        covered = set()
        for f in range(4):
            if (e, f) in exterior:
                covered |= set(lc.FACET_NODES[f])
        for i in range(4):
            touched = set(range(4)) | {4 + q for q, edge in enumerate(lc.EDGES) if i in edge}
            if touched <= covered:
                entry = (0, 4 * e + i)
                break
        if entry:
            break
    assert entry is not None
    system = lc.UpperSystem(model, query, ct.JUMP_ID, [entry])
    inside, outside = np.array([[1.0, 1.0, 1.0, 0.0, 0.0, 0.0]]), np.array([[1.0, -1.0, 0.0, 0.0, 0.0, 0.0]])
    assert lc.apex_zero_forced(model, system, {"apex_zero_dual": inside}) == "proved"
    assert lc.apex_zero_forced(model, system, {"apex_zero_dual": outside}) == "unproved"
    assert lc.apex_zero_forced(model, system, {}) == "absent"


def test_rho_apex_is_reported_and_bounded():
    """17.7 and 19.2.1 items 6 and 9: rho_apex is null without Z, shown and within TOL_CONE_MARGIN with it."""
    problem, arrays, result, fields = stored("dp_uniaxial_tension", ct.CONTROL_ID)
    plain = certified(problem, arrays, result, fields)
    assert plain.certificate["checks"]["rho_apex"] is None and plain.method["apex_zero"] is None
    full = certified(*apex_fixture("apex_zero_full_face")).certificate
    for value, bad in ((0.0, False), (T["TOL_CONE_MARGIN"], False), (2.0 * T["TOL_CONE_MARGIN"], True), (-1e-30, True)):
        changed = copy.deepcopy(full)
        changed["checks"]["rho_apex"] = value
        assert ("rho_apex" in lc.certified_check_failures(changed, "ray")) == bad == \
            ("rho_apex" in ct.certified_check_failures(changed, "ray")), value


def test_method_report_names_the_face_and_the_gate_path_checks_it(tmp_path):
    """15.9 and m1: the report's apex_zero key matches the result's arrays; arrays that do not hash to the result,
    or a report whose face differs from them, are refused on the gate path."""
    problem, arrays, result, fields = apex_fixture("apex_zero_full_face")
    outcome = certified(problem, arrays, result, fields)
    certificate, method = outcome.certificate, outcome.method
    assert lc.method_needs_result_arrays(method)
    assert not lc.gate_admissible(certificate, "ray", method), "a face counts only with the result's arrays"
    tampered = dict(fields, element_velocity=fields["element_velocity"] * (1.0 + 1e-12))
    assert not lc.gate_admissible(certificate, "ray", method, tampered, result)
    for change in ({"count": 1}, {"sha256": "0" * 64}, {"z_forced": "proved"}, {"z_forced": "maybe"}):
        broken = copy.deepcopy(method)
        broken["apex_zero"].update(change)
        assert "method_apex_zero" in lc.method_failures(certificate, broken, fields), change
        with pytest.raises(ct.ContractError) as error:
            ct.validate_method_report(broken, certificate, result_arrays=fields)
        assert error.value.code == "method_apex_zero", change
    silent = copy.deepcopy(method)
    silent["apex_zero"] = None
    assert "method_apex_zero" in lc.method_failures(certificate, silent)
    # A gate reader refuses a face without the result, and arrays that are not the result's.
    path = lc.write_outcome(tmp_path, result, outcome)
    with pytest.raises(lc.Refusal) as error:
        lc.read_gate_certificate(path)
    assert error.value.code == "result_arrays_missing"
    with pytest.raises(lc.Refusal) as error:
        lc.read_gate_certificate(path, result=result, result_arrays=tampered)
    assert error.value.code == "hash_mismatch"
    assert lc.read_gate_certificate(path, result=result, result_arrays=fields)[0] == certificate


def test_feasibility_record_carries_the_witness_keys():
    """11.1 and 15.5, amendment 2 m2: the witness's projection move and W1 / W_scale, both null without a witness."""
    problem, arrays, result, fields = stored("vm_plate_shear", ct.JUMP_ID)
    record, _ = lc.feasibility(problem, arrays, result, fields)
    ct.validate_feasibility(record, problem)
    assert record["witness_result_sha256"] == result["result_sha256"]
    assert 0.0 <= record["witness_projection_move"] <= T["TOL_PROJECTION_MOVE"]
    assert record["witness_work_reference"] >= T["TOL_WORK_MIN"]
    face = apex_fixture("apex_zero_full_face")
    record, _ = lc.feasibility(*face)
    ct.validate_feasibility(record, face[0])
    assert record["witness_projection_move"] == pytest.approx(lc.check(*face).certificate["checks"]["projection_move"])


def test_face_that_makes_the_equalities_unprovable_is_a_conditioning_refusal():
    """19.2.1 item 5 with OD4: when no route proves kappa_eq on the augmented system the checker writes a refusal,
    kind conditioning, no budget exceeded, which the evaluator counts as cause refused."""
    problem, arrays, result, fields = apex_fixture("apex_zero_full_face")
    real = lc.Conditioning

    class Unproved(real):
        def __init__(self, matrix, *args, **kwargs):
            super().__init__(matrix, *args, **kwargs)
            self.seen_rows = matrix.shape[0]
            self._refuse("conditioning", "kappa_bound", "no route proves the augmented system")

    try:
        lc.Conditioning = Unproved
        outcome = lc.check(problem, arrays, result, fields)
    finally:
        lc.Conditioning = real
    ct.validate_refusal(outcome.refusal, problem, result)
    assert outcome.certificate is None and outcome.refusal["kind"] == "conditioning"
    assert outcome.refusal["budget"]["exceeded"] is None


def test_checker_files_carry_no_private_material():
    forbidden = ["TI" + "Ms", "Op" + "tum", "Fa" + "ble", "C:" + "\\Users", "nmo" + "ra"]
    for path in (Path(lc.__file__), Path(__file__), CONDITIONING_RECORD):
        text = path.read_text(encoding="utf-8")
        assert text.isascii(), path.name
        for word in forbidden:
            assert word not in text, f"{word!r} in {path.name}"


def test_deflation_route_proves_a_looser_bound_on_the_kept_rows(monkeypatch):
    """A2: when A_hat A_hat^T - s I cannot be counted (factor growth), the proved dependent rows are deleted and the
    kept rows' normal matrix is counted instead. Interlacing makes its bound sound and no tighter than the direct one."""
    problem, arrays = case_problem("vm_plate_shear", 1)
    value, sigma, velocity, footing = exact_fields("vm_plate_shear", arrays)
    rng = np.random.default_rng(11)
    doc, fields = lower_result("vm_plate_shear", problem, arrays, value, sigma + 1e-9 * rng.normal(size=sigma.shape), 1)
    direct = certified(problem, arrays, doc, fields, dense_entries_max=0)
    monkeypatch.setattr(lc.Conditioning, "direct_first", False)
    deflated = certified(problem, arrays, doc, fields, dense_entries_max=0)
    assert "interlacing" not in direct.report["kappa_route"] and "interlacing" in deflated.report["kappa_route"]
    assert deflated.method["rows_skipped"] == direct.method["rows_skipped"] > 0
    assert deflated.certificate["checks"]["kappa_eq"] >= direct.certificate["checks"]["kappa_eq"]
    assert deflated.report["kappa_estimate"] == pytest.approx(direct.report["kappa_estimate"], rel=1e-6)
    assert deflated.certificate["value_certified"] == pytest.approx(direct.certificate["value_certified"], rel=1e-9)


def test_rank_estimate_takes_one_eigenvalue_and_never_refuses(monkeypatch):
    """WP-237c kappa fix, change 1: the report's sigma_r estimate is one eigenvalue (k = 1) off the proved null basis,
    never the seen + 1 lowest (a Lanczos basis of n (2 seen + 1) numbers: 36 GB at the refined mesh 5). It matches the
    direct route's estimate, and when it fails, even with MemoryError, the proof stands and the kept rows' value is
    reported instead: an unproved estimate never becomes a refusal."""
    problem, arrays = case_problem("vm_plate_shear", 1)
    real, calls = lc.spla.eigsh, []

    def counted(*args, **kwargs):
        calls.append(kwargs.get("k", 6))
        return real(*args, **kwargs)
    monkeypatch.setattr(lc.spla, "eigsh", counted)
    direct = lc.conditioning_report(problem, arrays, "q", ct.LOWER_ID, dense_entries_max=0)
    assert direct["refusal"] is None and direct["proofs"][-1]["route"] == "null_space_basis" and calls and set(calls) == {1}
    monkeypatch.setattr(lc.Conditioning, "direct_first", False)
    calls.clear()
    deflated = lc.conditioning_report(problem, arrays, "q", ct.LOWER_ID, dense_entries_max=0)
    assert "interlacing" in deflated["route"] and set(calls) == {1}
    assert deflated["kappa_estimate"] == pytest.approx(direct["kappa_estimate"], rel=1e-6)

    def starved(*args, **kwargs):
        if "sigma" not in kwargs and kwargs.get("maxiter") == lc.ESTIMATE_ITERATIONS:
            raise MemoryError("the estimate's basis does not fit")
        return real(*args, **kwargs)
    monkeypatch.setattr(lc.spla, "eigsh", starved)
    fallback = lc.conditioning_report(problem, arrays, "q", ct.LOWER_ID, dense_entries_max=0)
    assert fallback["refusal"] is None and fallback["kappa_eq"] == pytest.approx(deflated["kappa_eq"], rel=1e-12)
    assert fallback["rank"] == deflated["rank"] and fallback["proofs"] == deflated["proofs"]
    # The kept rows' sigma_min(A_K) <= sigma_r(A_hat): the fallback estimate is no smaller, and still below the bound.
    assert deflated["kappa_estimate"] <= fallback["kappa_estimate"] <= fallback["kappa_eq"]


def test_batched_solve_is_the_front_by_front_solve(monkeypatch):
    """WP-237c kappa fix, change 2: fronts of one tree height solve in one sparse call. The schedule gives the same
    solution, factor and residual bound as one dense triangular solve per front, with one Python-level call per height
    instead of one per front."""
    import scipy.sparse as sp
    laplacian = grid_laplacian(8)
    matrix = (laplacian - 0.7 * sp.identity(laplacian.shape[0])).tocsc()      # indefinite: negative pivots too
    order = lc.nested_dissection(matrix, leaf=8)
    right = np.random.default_rng(5).standard_normal((matrix.shape[0], 3))
    monkeypatch.setattr(lc, "SOLVE_BATCH_PIVOTS", 0)                        # every front dense: the A2 solve
    dense = lc.FrontalLDL(matrix, order)
    assert all(piece[0] == "front" for piece in dense.pieces)
    monkeypatch.setattr(lc, "SOLVE_BATCH_PIVOTS", 16)                       # small fronts batched, separators dense
    mixed = lc.FrontalLDL(matrix, order)
    kinds = [piece[0] for piece in mixed.pieces]
    assert "batch" in kinds and "front" in kinds and len(mixed.pieces) < len(dense.pieces) / 2
    real, count = lc.scipy.linalg.solve_triangular, [0]

    def counted(*args, **kwargs):
        count[0] += 1
        return real(*args, **kwargs)
    monkeypatch.setattr(lc.scipy.linalg, "solve_triangular", counted)
    solution = mixed.solve(right)
    assert count[0] == 2 * kinds.count("front"), "batched fronts make no per-front call"
    reference = dense.solve(right)
    assert np.abs(solution - reference).max() <= 1e-12 * np.abs(reference).max()
    assert np.abs(matrix @ solution - right).max() < 1e-10
    assert np.abs(mixed.solve(right[:, 0]) - reference[:, 0]).max() <= 1e-12 * np.abs(reference).max(), "a vector too"
    assert mixed.negative == dense.negative and np.array_equal(mixed.d, dense.d)
    assert (mixed.lower_factor() != dense.lower_factor()).nnz == 0, "the same factor, entry for entry"
    assert mixed.residual() == pytest.approx(dense.residual(), rel=1e-12)
    # The symbolic pass counts the batched copy of one height: never less than the dense factor alone.
    assert mixed.bytes_peak >= dense.bytes_peak


def test_grey_band_rows_are_refused_as_conditioning_whatever_the_basis_room(monkeypatch):
    """WP-237c kappa fix, change 3: a block singular value between TOL_RANK sigma_max and sqrt(SHIFT_REL) sigma_max is
    counted with the zeros and cannot be proved dependent by any basis. With no room for a basis the refusal used to
    read as capacity; it is one of conditioning, and says so. Without such values the capacity label stays."""
    matrix, rhs, scale, zero = near_dependent_block(1e-7)                  # sigma_min / sigma_max = 4.9e-9
    monkeypatch.setattr(lc, "NULL_BASIS_ENTRIES_MAX", 10.0)
    grey = lc.Conditioning(matrix, rhs, scale, zero, dense_entries_max=0)
    assert grey.kappa is None and grey.refusal["kind"] == "conditioning" and grey.refusal["stage"] == "dependent_rows"
    assert "1 block singular values lie in the grey band" in grey.refusal["detail"]
    # The same room with an exactly dependent row too large for a dense block: no grey value, so capacity.
    matrix, rhs, scale, zero = near_dependent_block(0.0)
    none = lc.Conditioning(matrix, rhs, scale, zero, dense_entries_max=0, block_entries_max=100)
    assert none.kappa is None and none.refusal["kind"] == "capacity" and "grey" not in none.refusal["detail"]


def test_factor_residual_bound_counts_each_row_and_covers_the_residual():
    """WP-237c kappa fix 2, the bound: |E|_2 <= rho(S T S), S = diag(sqrt(gamma_(r_i + 4))), T = |L| |D| |L|^T, bounded by
    Collatz-Wielandt. On a mesh-like matrix with a few dense hub rows (the root of a split-refined mesh) the hub rows'
    long sums no longer set gamma for every row: the bound still covers the residual formed in exact terms, and it is
    at least twice below the former gamma_(max r + 4) |T|_inf (18 times on the refined mesh 5)."""
    import scipy.sparse as sp
    laplacian = grid_laplacian(7)
    n = laplacian.shape[0]
    rng = np.random.default_rng(5)
    hub = sp.lil_matrix((n, n))
    for h in range(3):                                   # three hub unknowns coupled to every node, weakly
        hub[h, :] = 0.05 * rng.random(n)
    hub = hub.tocsr()
    matrix = (laplacian + hub + hub.T + sp.diags(np.full(n, 3.0))).tocsc()
    for shift in (0.0, 2.0):
        shifted = (matrix - shift * sp.identity(n)).tocsc()
        factor = lc.FrontalLDL(shifted, lc.nested_dissection(shifted, leaf=8))
        lower = factor.lower_factor().toarray()
        error = lower @ np.diag(factor.d) @ lower.T - shifted[factor.perm][:, factor.perm].toarray()
        bound = factor.residual()
        assert np.linalg.norm(error, 2) <= bound
        terms = np.count_nonzero(lower, axis=1) - 1 + 4
        gamma = terms.max() * lc.UNIT_ROUNDOFF / (1.0 - terms.max() * lc.UNIT_ROUNDOFF)
        former = gamma * float((np.abs(lower) @ np.diag(np.abs(factor.d)) @ np.abs(lower).T).sum(axis=1).max())
        assert bound <= former / 2.0, (bound, former)


def test_shift_sweep_stops_where_the_full_sweep_refuses(monkeypatch):
    """WP-237c kappa fix 2, the early stop: once a shift with the right inertia has a residual bound at or above the
    first estimate, the sweep refuses without refactorising the smaller shifts, with the same refusal as the full sweep.
    A residual bound that never shrinks (a constant here) is the case: one shift tried per search, not seven."""
    matrix, rhs, scale, zero = near_dependent_block(0.0)
    plain = lc.Conditioning(matrix, rhs, scale, zero, dense_entries_max=0)
    assert plain.refusal is None and plain.kappa is not None
    monkeypatch.setattr(lc.FrontalLDL, "residual", lambda self, target=0.0: 1.0)
    real, made = lc.FrontalLDL.__init__, []

    def counted(self, *args, **kwargs):
        made.append(1)
        return real(self, *args, **kwargs)
    monkeypatch.setattr(lc.FrontalLDL, "__init__", counted)
    outcomes = {}
    for stop in (False, True):
        monkeypatch.setattr(lc.Conditioning, "early_stop", stop)
        made.clear()
        item = lc.Conditioning(matrix, rhs, scale, zero, dense_entries_max=0)
        outcomes[stop] = (item.refusal, len(made))
    assert outcomes[True][0] == outcomes[False][0] and outcomes[True][0]["stage"] == "kappa_bound"
    assert "no shift above" in outcomes[True][0]["detail"]
    assert outcomes[True][1] < outcomes[False][1] - 6, outcomes


def test_no_matrix_is_factorised_twice_and_one_factor_is_held_at_a_time(monkeypatch):
    """0.2.0: the look just above zero gives the count and the estimate that starts the shift search, so the search on
    the same matrix does not factorise it again at the same shift. The number waits, not the factor: none is alive when
    the next one is built, also when A_hat A_hat^T + low I is factorised in between."""
    import weakref
    real, made, alive = lc.FrontalLDL.__init__, [], weakref.WeakSet()

    def logged(self, matrix, *args, **kwargs):
        assert not len(alive), "one factorisation in memory at a time"
        made.append((matrix.shape[0], matrix.tocsc().sorted_indices().data.tobytes()))
        real(self, matrix, *args, **kwargs)
        alive.add(self)
    monkeypatch.setattr(lc.FrontalLDL, "__init__", logged)

    def run(make, direct_first=True):
        made.clear()
        monkeypatch.setattr(lc.Conditioning, "direct_first", direct_first)
        item = make()
        assert len(set(made)) == len(made), "a matrix was factorised twice at one shift"
        return item, len(made)
    dependent = near_dependent_block(0.0)
    keep = np.arange(60, 360)
    full_rank = (dependent[0][keep][:, keep], np.zeros(300), np.ones(300), np.zeros(300, dtype=bool))
    item, count = run(lambda: lc.Conditioning(*full_rank, dense_entries_max=0))
    assert item.kappa is not None and item.dependent == 0 and count == 2, "the look and one shift"
    item, count = run(lambda: lc.Conditioning(*dependent, dense_entries_max=0))
    assert item.kappa is not None and item.dependent == 1 and count == 3, "the look, the null space, one shift"
    item, count = run(lambda: lc.Conditioning(*dependent, dense_entries_max=0), direct_first=False)
    assert "interlacing" in item.text and count == 4, "the kept rows are another matrix: a look of its own"
    problem, arrays = case_problem("upper3d_fixed_phi30", 0)
    report, count = run(lambda: lc.conditioning_report(problem, arrays, "q", ct.JUMP_ID, dense_entries_max=0))
    assert report["method"] == "eigen_normal_columns" and count == 2


def test_failed_first_estimate_is_raised_only_by_the_search_that_needs_it(monkeypatch):
    """0.2.0: the estimate is taken before the dependent rows are proved, and used after. When it fails, a refusal of the
    dependent-row stage is still the one reported; otherwise the failure is a refusal at the kappa bound, as in a search
    that factorises for itself: of kind conditioning, because no budget was exceeded (amendment 6, item J)."""
    real = lc.spla.eigsh

    def stalled(*args, **kwargs):
        if kwargs.get("sigma") is not None and kwargs.get("tol") == 1e-6:
            raise lc.spla.ArpackNoConvergence("no convergence", np.zeros(0), np.zeros((0, 0)))
        return real(*args, **kwargs)
    plain = lc.Conditioning(*near_dependent_block(1e-7), dense_entries_max=0)
    monkeypatch.setattr(lc.spla, "eigsh", stalled)
    near = lc.Conditioning(*near_dependent_block(1e-7), dense_entries_max=0)
    assert near.refusal == plain.refusal and near.refusal["stage"] == "dependent_rows"
    exact = lc.Conditioning(*near_dependent_block(0.0), dense_entries_max=0)
    assert exact.kappa is None and exact.refusal["kind"] == "conditioning" and exact.refusal["stage"] == "kappa_bound"
    assert "ArpackNoConvergence" in exact.refusal["detail"]


# ---------------------------------------------------------------------------------------------
# Amendment 6: the false certificates of version 0.2.0, one test for each (19.6)
# ---------------------------------------------------------------------------------------------

def offered(name, problem, arrays, formulation, fields, value=None, **extra):
    """A result document around any field. Without ``value`` it carries the plain value of the field (17.4 step 1), or 1
    where that is not a finite number: what a producer in good faith, or one after a certificate, would write."""
    if value is None:
        model = lc.Model(problem, arrays)
        query = lc.Query(model, problem["queries"][0])
        system = lc.UpperSystem(model, query, formulation)
        with np.errstate(all="ignore"):
            state = lc.UpperState(model, system, query, system.pack(fields.get("element_velocity", fields.get("velocity")),
                                                                    fields["footing_velocity"]))
        value = state.plain_value if state.plain_value is not None and math.isfinite(state.plain_value) else 1.0
    bound = "lower" if formulation == ct.LOWER_ID else "upper"
    return make_result(name, problem, arrays, bound, float(value), fields, formulation, **extra)


def moving(arrays, velocity, formulation, footing=NO_FOOTING):
    """Arrays of an Upper result from nodal velocities, which the jump formulation takes element by element."""
    if formulation == ct.JUMP_ID:
        return {"element_velocity": velocity if velocity.ndim == 3 else velocity[arrays["tets"]], "footing_velocity": footing}
    return {"velocity": velocity, "footing_velocity": footing}


def never_false(problem, arrays, result, fields, exact, **options):
    """Check a field against the known collapse load. "certified" is said only of a true bound; otherwise the reason."""
    with np.errstate(all="ignore"):
        outcome = lc.check(problem, arrays, result, fields, **options)
    if outcome.refusal is not None:
        return outcome.refusal["stage"]
    if not outcome.certified:
        assert not lc.gate_admissible(outcome.certificate, method=outcome.method, result_arrays=fields, result=result)
        return outcome.reasons[0]
    value, floor = outcome.certificate["value_certified"], outcome.certificate["floor"]
    if result["bound"] == "upper":
        assert value + floor >= exact and value >= exact * (1.0 - 1e-9), (value, floor, exact)
    else:
        assert value - floor <= exact and value <= exact * (1.0 + 1e-9), (value, floor, exact)
    return "certified"


UPPERS = pytest.mark.parametrize("formulation", [ct.CONTROL_ID, ct.JUMP_ID])
MISES_BAR, FRICTION_BAR = "von_mises k 1.0", "drucker_prager k 1.0 alpha 0.2"
FRICTION_LOAD = 1.0 / (1.0 / ct.S3 + 0.2)


@UPPERS
def test_velocity_whose_squares_vanish_certifies_nothing(formulation):
    """Finding 1. Scaled down to where the squares of the strain rates are below the smallest double, an inadmissible
    field had no violation and no dissipation left. The ranges of 19.6.1 end it as ``no_candidate``."""
    problem, arrays = ct.free_bar(FRICTION_BAR)
    outside = arrays["nodes"] * np.array([1.0, -0.4, -0.4])
    seen = {}
    for power in (0, 40, -60, -300, -530, -537, -541, -560):
        doc, fields = offered("bar", problem, arrays, formulation, moving(arrays, 2.0 ** power * outside, formulation))
        seen[power] = never_false(problem, arrays, doc, fields, FRICTION_LOAD)
    assert seen.pop(0) == seen.pop(40) == seen.pop(-60) == "flow_violation_too_large"
    assert set(seen.values()) == {"no_candidate"}
    # Rule 3: a translation of unit speed keeps v_ref in its range while the strain rate vanishes under it.
    problem, arrays = ct.free_bar(MISES_BAR)
    for power in (-300, -530, -537, -541):
        for size in (1.0, 1.2, 1.4):
            v = size * 2.0 ** power * arrays["nodes"] * np.array([1.0, 0.0, -1.0]) + np.array([0.0, 1.0, 0.0])
            doc, fields = offered("bar", problem, arrays, formulation, moving(arrays, v, formulation), ct.S3)
            assert never_false(problem, arrays, doc, fields, ct.S3) == "no_candidate"


@UPPERS
def test_velocity_whose_squares_overflow_certifies_nothing(formulation):
    """Finding 2. Where |D|^2 overflows and the deviator does not, the violation was finite over an infinite scale."""
    problem, arrays = ct.free_bar(FRICTION_BAR)
    for share in (-0.25, -0.2, -0.15):
        for scale in (2.0 ** 100, 1.3e154, 1.33e154, 1.36e154, 1e200):
            v = scale * arrays["nodes"] * np.array([1.0, share, share])
            doc, fields = offered("bar", problem, arrays, formulation, moving(arrays, v, formulation))
            assert never_false(problem, arrays, doc, fields, FRICTION_LOAD) == "no_candidate"


def refused_alike(problem, arrays, code):
    """The checker and the contract's validator refuse a rehashed problem document with the same code."""
    ct.rehashed_problem(problem, arrays)
    with pytest.raises(ct.ContractError) as error:
        ct.validate_problem(problem, arrays)
    assert error.value.code == code
    with pytest.raises(lc.Refusal) as error, np.errstate(all="ignore"):
        lc.Model(problem, arrays)
        lc.Query(lc.Model(problem, arrays), problem["queries"][0])
    assert error.value.code == code


def test_strength_and_size_have_a_range():
    """Findings 1, 2 and 10. A strength of 1e-165 made the stress invariants of a field far outside yield vanish, and a
    body of 1e80 metres made areas and volumes overflow."""
    for strength in (1e-165, 1e-31, 1e31):
        problem, arrays = ct.free_bar(MISES_BAR)
        problem["regions"][0]["k"] = strength
        refused_alike(problem, arrays, "value_range")
    for size in (1e-80, 1e-31, 1e31, 1e80, 1e103):
        problem, arrays = ct.free_bar(MISES_BAR)
        arrays["nodes"] = arrays["nodes"] * size
        problem["length_scale"] = size
        refused_alike(problem, arrays, "value_range")


@pytest.mark.parametrize("miss", [1e-1, 1e-3])
def test_vanishing_squares_make_no_feasible_witness(miss):
    """Finding 3. A frictional field with a violation of ``miss`` times its size, shrunk until the squares of the violation
    vanished and those of the field did not, was a witness with rho = 0. The ratio no longer depends on the size."""
    problem, arrays = ct.free_bar(FRICTION_BAR)
    slope = 3.0 * math.sqrt(2.0) * 0.2 * math.sqrt(2.0 / 3.0)
    share = (slope - 1.0) / (2.0 + slope) - miss
    seen = []
    for scale in (1.0, 1e-159, 1e-160, 3e-162, 1e-165):
        v = scale * arrays["nodes"] * np.array([1.0, share, share])
        doc, fields = offered("bar", problem, arrays, ct.JUMP_ID, moving(arrays, v, ct.JUMP_ID), FRICTION_LOAD if scale < 1.0 else None)
        record, report = lc.feasibility(problem, arrays, doc, fields)
        ct.validate_feasibility(record, problem)
        assert record["status"] == "inconclusive" and (scale == 1.0 or record["witness_result_sha256"] is None)
        assert not lc.gate_admissible(record) and not ct.gate_admissible(record)
        seen.append(record["rho_feas"])
    assert seen[0] > 0.5 * miss and seen == pytest.approx([seen[0]] * len(seen), rel=1e-12)


@UPPERS
def test_translation_cannot_hide_a_missing_contraction(formulation):
    """Finding 4. Every flow condition was relative to the largest velocity, and a rigid translation costs nothing."""
    problem, arrays = ct.free_bar(MISES_BAR)
    seen = {}
    for power in (0, 20, 30, 40, 48, 60):
        for miss in (0.0, 1e-9, 1e-4, 1.0):
            v = arrays["nodes"] * np.array([1.0, -0.5 * (1.0 - miss), -0.5 * (1.0 - miss)]) + 2.0 ** power * np.array([1.0, 1.0 / 3.0, 0.7])
            doc, fields = offered("bar", problem, arrays, formulation, moving(arrays, v, formulation))
            seen[power, miss] = never_false(problem, arrays, doc, fields, ct.S3)
    assert seen[0, 0.0] == "certified" and all(seen[power, miss] != "certified" for power, miss in seen if miss >= 1e-4 or power >= 48)


TALL_CAP_CASE = """
case am6_tall_cap
units       length m; force kN; stress kPa
box         0 0 0 1 100000 1
mesh        1 4 1
region      soil von_mises k 1.0
footing     cap xref 0.5 100000 0.5 law bonded
boundary    base fixed plane y 0
boundary    top footing plane y 100000 footing cap
boundary    x0 footing plane x 0 footing cap
boundary    x1 footing plane x 1 footing cap
boundary    z0 symmetry plane z 0
boundary    z1 symmetry plane z 1
query       q ray
F1          cap 1 0 0 0 0 0
restrained  cap uy uz rx ry rz
end
"""


def test_free_pressure_cannot_hide_a_missing_force():
    """Finding 5. In a closed von Mises body a uniform pressure costs nothing, and the stress scale grew with it until the
    equality test no longer saw the load. A cap slides over a fixed base of unit area, so the exact load is k = 1; with a
    pressure of 2^36 and a shear of 0.89 any load up to several times that was certified. The last field leans the
    pressure by one unit in the last place over the height, a real thrust that the stored numbers barely show."""
    problem, arrays = ct.build_case_problem(ct.parse_case_text(TALL_CAP_CASE)["am6_tall_cap"], 0)
    x = arrays["nodes"][arrays["tets"][:, :4], 0]
    for pressure in (2.0 ** 20, 2.0 ** 36, 2.0 ** 38):
        shear = 1.0 - 1.6e-12 * pressure
        for more in (0.2, 0.4, None):
            sigma = np.zeros((len(arrays["tets"]), 4, 6))
            sigma[..., :3], sigma[..., 3] = pressure, shear
            if more is None:
                sigma[..., 0] += np.spacing(pressure) * x
            load = shear + (max(0.4, np.spacing(pressure) * 1e5) if more is None else more)
            doc, fields = offered("am6_tall_cap", problem, arrays, ct.LOWER_ID,
                                  {"sigma": sigma, "resultant": ct.fixture_resultant(problem, arrays, sigma)}, load)
            assert never_false(problem, arrays, doc, fields, 1.0) != "certified"
    # The same pressure on a body of ordinary shape, with loads above the exact one. Next to it the projection may bring
    # the claim back; 0.2 above it nothing can.
    problem, arrays = ct.build_case_problem(ct.parse_case_text(ct.SLIP_BLOCK_CASE)["vm_slip_block"], 0)
    for pressure in (1e6, 1e9, 1e12, 1e13):
        for load, shear in ((1.0 + 1e-13 * pressure, 1.0), (1.2, 0.9), (1.2, 1.2)):
            sigma = np.zeros((len(arrays["tets"]), 4, 6))
            sigma[..., :3], sigma[..., 3] = -pressure, shear
            doc, fields = offered("vm_slip_block", problem, arrays, ct.LOWER_ID,
                                  {"sigma": sigma, "resultant": ct.fixture_resultant(problem, arrays, sigma)}, load)
            assert never_false(problem, arrays, doc, fields, 1.0) != "certified" or load < 1.0 + 1e-6


@pytest.mark.parametrize("height", [1, 2])
def test_skipped_combination_cannot_hide_an_unbalanced_load(height):
    """Finding 5, second form (19.6.3): a free body under a pressure of 1e9 k and a load on its top alone. The exact
    multiplier is 0, and the only row combination that says so is one that the kappa proof leaves out."""
    problem, arrays = ct.free_block(height, 0)
    sigma = np.zeros((len(arrays["tets"]), 4, 6))
    sigma[..., :3] = -1e9
    doc, fields = offered("am6_free_block", problem, arrays, ct.LOWER_ID, {"sigma": sigma, "resultant": NO_FOOTING}, 5e-5)
    outcome = lc.check(problem, arrays, doc, fields)
    assert outcome.refusal is not None or not outcome.certified
    # The balanced load of the same body is no trouble.
    problem, arrays = ct.free_block(height, -1)
    sigma[..., 2] += 1e-3
    doc, fields = offered("am6_free_block", problem, arrays, ct.LOWER_ID, {"sigma": sigma, "resultant": NO_FOOTING}, 1e-3)
    assert lc.check(problem, arrays, doc, fields).refusal is None


@UPPERS
@pytest.mark.parametrize("alpha", [1e-13, 1e-12, 1e-11, 1e-9, 1e-6, 1e-3])
def test_margin_of_the_flow_rule_is_never_a_credit(formulation, alpha):
    """Finding 6. For a small friction the dissipation k theta / (3 alpha) lives in the dilation, and the cone margin
    allowed most of that dilation to be missing. A vertex never dissipates less than its isochoric part (19.6.2)."""
    problem, arrays = ct.free_bar(f"drucker_prager k 1.0 alpha {alpha!r}")
    exact = 1.0 / (1.0 / ct.S3 + alpha)
    slope = 3.0 * math.sqrt(2.0) * alpha * math.sqrt(2.0 / 3.0)
    for share in (0.0, 0.5, 0.95):
        theta = slope * 1.5 - share * 1e-12 * math.sqrt(1.5)
        v = arrays["nodes"] * np.array([1.0, 0.5 * (theta - 1.0), 0.5 * (theta - 1.0)])
        doc, fields = offered("bar", problem, arrays, formulation, moving(arrays, v, formulation))
        verdict = never_false(problem, arrays, doc, fields, exact)
        assert verdict in (("certified",) if alpha >= 1e-6 else ("equality_ill_conditioned", "value_mismatch"))


COHESIONLESS_NEIGHBOUR = """
case am6_two_soils
units       length m; force kN; stress kPa
box         0 0 0 2 1 1
mesh        2 1 1
region      soil drucker_prager k 1.0 alpha 0.2
boundary    sym symmetry plane z 0 range x 0 1
boundary    load traction plane z 1 range x 0 1 t1 0 0 1
boundary    z0 free plane z 0
boundary    z1 free plane z 1
boundary    x0 free plane x 0
boundary    x1 free plane x 2
boundary    y0 free plane y 0
boundary    y1 free plane y 1
query       q ray
end
"""


@pytest.mark.parametrize("weak", [0.0, 1e-13, 1e-9])
def test_free_region_cannot_set_the_velocity_scale(weak):
    """Finding 7. A cohesionless neighbour may expand as fast as it likes at no cost, and its speed was the scale that the
    violation in the loaded soil was compared with."""
    problem, arrays = ct.build_case_problem(ct.parse_case_text(COHESIONLESS_NEIGHBOUR)["am6_two_soils"], 0)
    problem = copy.deepcopy(problem)
    x = arrays["nodes"][arrays["tets"]]
    loose = x[:, :4, 0].mean(axis=1) > 1.0
    problem["regions"].append(dict(problem["regions"][0], name="loose", k=weak))
    arrays = dict(arrays, element_region=loose.astype("<i8"))
    ct.rehashed_problem(problem, arrays)
    for speed in (1.0, 1e10, 1e12, 1e14):
        field = x * np.array([-0.5, -0.5, 1.0])
        field[loose] = speed * (x[loose] - np.array([-0.5, 0.5, 0.5]))
        doc, fields = offered("am6_two_soils", problem, arrays, ct.JUMP_ID, moving(arrays, field, ct.JUMP_ID))
        assert never_false(problem, arrays, doc, fields, FRICTION_LOAD) != "certified"


def test_geometry_and_reference_points_are_tied_to_the_body():
    """Finding 9. With a tiny length_scale, or a reference point far from the plate, the rotation columns drowned the
    translation of the plate, and the soil was free to stay at rest under a moving plate."""
    for change in ({"length_scale": 1e-15}, {"length_scale": 1e-4}, {"length_scale": 1e4}, {"length_scale": 1e12}):
        problem, arrays = case_problem("vm_plate_shear")
        problem = dict(copy.deepcopy(problem), **change)
        refused_alike(problem, arrays, "length_scale")
    for far in (2e3, 1e15, 1e20):
        problem, arrays = case_problem("vm_plate_shear")
        problem = copy.deepcopy(problem)
        problem["footings"][0]["x_ref"] = [far, 1.0, 0.0]
        refused_alike(problem, arrays, "footing_x_ref")
    problem, arrays, result, fields = stored("vm_plate_shear", ct.CONTROL_ID)
    still = moving(arrays, np.zeros_like(fields["velocity"]), ct.CONTROL_ID, fields["footing_velocity"])
    doc, still = offered("vm_plate_shear", problem, arrays, ct.CONTROL_ID, still, 1e-3)
    assert never_false(problem, arrays, doc, still, 1.0) != "certified"


def test_witness_off_the_rows_is_no_witness():
    """Finding 11. A support query prescribes the motion of a plate that shares an edge with a fixed facet, so no field
    meets the rows. A projected field with a violation of order one still had rho <= 1e-9 on a frictional soil."""
    tet = np.array([[0.0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]])
    nodes = np.vstack([tet, [0.5 * (tet[a] + tet[b]) for a, b in ct.EDGES]])
    kind = {3: 1, 0: 0}         # the facet z = 0 is fixed, the inclined one is the plate
    problem, arrays = case_problem("vm_plate_shear")
    problem = copy.deepcopy(problem)
    problem.update(name="am6_corner", length_scale=1.0,
                   regions=[dict(problem["regions"][0], criterion="drucker_prager", k=1.0, alpha=0.01)],
                   boundary_sets=[{"name": "foot", "kind": "footing", "footing": 0}, {"name": "fix", "kind": "fixed"}, {"name": "free", "kind": "free"}])
    problem["footings"][0]["x_ref"] = [0.3, 0.3, 0.3]
    arrays = {"nodes": nodes, "tets": np.arange(10, dtype="<i8")[None], "element_region": np.zeros(1, "<i8"),
              "facets": np.array([[0, f] for f in range(4)], "<i8"), "facet_set": np.array([kind.get(f, 2) for f in range(4)], "<i8"),
              "t0": np.zeros((4, 3, 3)), "t1": np.zeros((4, 3, 3))}
    rng, met = np.random.default_rng(3), 0
    for _ in range(200):
        motion = rng.standard_normal(6)
        problem["queries"] = [{"id": "q", "form": "support", "restrained": [], "direction": [motion.tolist()]}]
        ct.rehashed_problem(problem, arrays)
        model = lc.Model(problem, arrays)
        query = lc.Query(model, problem["queries"][0])
        system = lc.UpperSystem(model, query, ct.JUMP_ID)
        zero = lc.literal_zeros(system.enforced, system.rhs)
        x = np.concatenate([rng.standard_normal(system.nv), motion])
        x[zero] = 0.0
        item = lc.Conditioning(system.enforced, system.rhs, system.scales(x), zero)
        x, _, _ = lc.project(system, system.scales(x), x, zero, item)
        state = lc.UpperState(model, system, query, x)
        if state.rho_flow > 0.0:
            continue
        met += 1
        fields = {"element_velocity": x[: system.nv].reshape(1, 10, 3), "footing_velocity": x[system.nv:].reshape(1, 6)}
        doc, fields = offered("am6_corner", problem, arrays, ct.JUMP_ID, fields)
        record, _ = lc.feasibility(problem, arrays, doc, fields)
        assert np.max(np.abs(system.residual(x))) > 0.1 and record["rho_feas"] <= T["TOL_FEAS_OK"]
        assert record["status"] == "inconclusive" and not lc.gate_admissible(record, "support")
        ct.validate_feasibility(record, problem)
    assert met >= 3


@pytest.mark.parametrize("folded,code", [(True, "mesh_nonconforming"), (False, "facets_mismatch")])
def test_folded_mesh_is_no_mesh(folded, code):
    """Finding 12. Two elements on the same side of their shared facet have positive volumes and overlap."""
    problem, arrays = case_problem("vm_plate_shear")
    problem, arrays = copy.deepcopy(problem), {key: item.copy() for key, item in arrays.items()}
    ct._two_tets(folded)(problem, arrays)
    refused_alike(problem, arrays, code)


# ---------------------------------------------------------------------------------------------
# Amendment 6: documents, gate, refusals and proofs
# ---------------------------------------------------------------------------------------------

BAD_NUMBERS = ["nan", "1.0", math.nan, math.inf, True, None, [1.0]]


@pytest.mark.parametrize("path", [("regions", 0, "k"), ("regions", 0, "b0", 0), ("regions", 0, "b1", 2), ("footings", 0, "x_ref", 0),
                                  ("queries", 0, "F0", 0, 1), ("queries", 0, "F1", 0, 1), ("length_scale",)])
def test_numbers_of_a_problem_are_finite_json_numbers(path):
    """Finding 8. A string such as 'nan' became the number NaN, no residual was larger than it, and the rows left the test:
    with F0 = 'nan' any multiplier was certified."""
    for bad in BAD_NUMBERS:
        problem, arrays, result, fields = stored("vm_plate_shear", ct.LOWER_ID)
        problem = copy.deepcopy(problem)
        ct._set(path, bad)(problem, arrays)
        with pytest.raises((ct.ContractError, TypeError, KeyError, ValueError)):
            ct.validate_problem(problem, arrays)
        doc = dict(result, problem_sha256=problem["problem_sha256"], value=1000.0, objective=-1000.0)
        with pytest.raises(lc.Refusal):
            lc.check(problem, arrays, doc, fields)
    # The arrays of a query count too: a fixed component and a restrained pair hold numbers and indices of the right kind.
    for bad in BAD_NUMBERS:
        problem, arrays = case_problem("vm_plate_shear")
        problem = copy.deepcopy(problem)
        problem["queries"][0] = {"id": "q", "form": "fixed_components", "restrained": [], "fixed": [[0, 1, bad]],
                                 "direction": [[1.0, 0, 0, 0, 0, 0]]}
        with pytest.raises(lc.Refusal):
            lc.Query(lc.Model(problem, arrays), problem["queries"][0])


def test_no_number_that_is_not_finite_enters_a_system():
    """Finding 8, inside: a system with a NaN proves no kappa, and a residual that is not finite has no small omega."""
    matrix, rhs, scale, zero = near_dependent_block(0.0)
    spoiled = matrix.copy()
    spoiled.data[3] = math.nan

    def proves(*item):
        try:
            return lc.Conditioning(*item, zero, dense_entries_max=0).kappa is not None
        except (lc.Refusal, ArithmeticError):
            return False
    assert proves(matrix, rhs, scale) and not proves(spoiled, rhs, scale)
    assert not proves(matrix, np.where(np.arange(len(rhs)) == 4, math.nan, rhs), scale)
    assert not proves(matrix, rhs, np.where(np.arange(len(scale)) == 4, math.inf, scale))
    x = np.ones(matrix.shape[1])
    x[7] = math.nan
    assert not lc.backward_error(matrix, rhs, x, scale) <= lc.TAU_EQ


AMENDED_PROBLEMS = [
    ("short_length_scale", ct._set(["length_scale"], 1e-4), "length_scale"), ("long_length_scale", ct._set(["length_scale"], 1e4), "length_scale"),
    ("far_x_ref", ct._far_reference, "footing_x_ref"), ("tiny_k", ct._set(["regions", 0, "k"], 1e-31), "value_range"),
    ("huge_k", ct._set(["regions", 0, "k"], 1e31), "value_range"), ("tiny_body", ct._tiny_body, "value_range"),
    ("duplicate_fixed", ct._duplicate_fixed, "query_fixed"), ("boolean_index", ct._boolean_restrained, "query_restrained"),
    ("boolean_footing", ct._boolean_footing, "boundary_footing"),
    ("region_key", ct._set(["regions", 0, "tension_cutoff"], 0.0), "unknown_key"),
    ("query_key", ct._set(["queries", 0, "note"], "x"), "unknown_key"),
    ("footing_key", ct._set(["footings", 0, "gap"], 0.0), "unknown_key"),
    ("boundary_key", ct._set(["boundary_sets", 0, "friction"], 0.3), "unknown_key"),
    ("domain_key", ct._set(["domain", "depth"], 1.0), "unknown_key"),
]


@pytest.mark.parametrize("label,mutate,code", ct.PROBLEM_MUTATIONS + AMENDED_PROBLEMS, ids=[m[0] for m in ct.PROBLEM_MUTATIONS + AMENDED_PROBLEMS])
def test_checker_refuses_every_problem_the_contract_refuses(label, mutate, code):
    """Findings 9 and 21: the checker reads the whole document, unknown keys included. The rules of amendment 6 have the
    contract's code; the older ones may be found by another test first."""
    base, base_arrays = case_problem("vm_plate_shear")
    problem, arrays = copy.deepcopy(base), {key: item.copy() for key, item in base_arrays.items()}
    arrays = mutate(problem, arrays) or arrays
    ct.rehashed_problem(problem, arrays)
    with pytest.raises(ct.ContractError) as error:
        ct.validate_problem(problem, arrays)
    assert error.value.code == code
    _, _, result, fields = stored("vm_plate_shear", ct.CONTROL_ID)
    moved = dict(result, problem_sha256=problem["problem_sha256"])
    moved["result_sha256"] = ct.document_hash(moved, fields, "result_sha256")
    if code == "element_curved":                                # the checker's own code of a certificate (17.2)
        estimate(problem, arrays, moved, fields, "curved_element")
        return
    with pytest.raises(lc.Refusal) as error, np.errstate(all="ignore"):
        lc.check(problem, arrays, moved, fields)
    assert error.value.code == code or label not in [item[0] for item in AMENDED_PROBLEMS]


@pytest.mark.parametrize("missing", ["name", "units", "conventions", "domain", "regions", "footings", "boundary_sets", "length_scale", "problem_sha256"])
def test_missing_key_of_a_problem_is_refused(missing):
    problem, arrays, result, fields = stored("vm_plate_shear", ct.CONTROL_ID)
    problem = {key: item for key, item in problem.items() if key != missing}
    with pytest.raises((ct.ContractError, KeyError)):
        ct.validate_problem(problem, arrays)
    with pytest.raises(lc.Refusal):
        lc.check(problem, arrays, result, fields)


@pytest.mark.parametrize("bound", ["lower", "upper"])
def test_checker_refuses_every_result_the_contract_refuses(bound):
    """Finding 21, the result document: an unknown or a missing key, a number of the wrong kind, arrays without a field."""
    problem, arrays, result, fields = stored("vm_plate_shear", ct.LOWER_ID if bound == "lower" else ct.CONTROL_ID)
    changes = [("unknown_key", {"extra": 1}), ("solver_status", {"solver_status": "lucky"}), ("bound", {"bound": "middle"}),
               ("format", {"format": "other"}), ("format_version", {"format_version": 1}), ("value", {"value": "1.0"}),
               ("value", {"value": math.nan}), ("value", {"value": True}), ("objective", {"objective": None}),
               ("solver_key", {"solver": dict(result["solver"], seed=1)}), ("producer_key", {"producer": {"name": "x"}})]
    changes += [("missing " + key, {key: None}) for key in result if key not in ("interior_value", "wall_time_s")]
    if bound == "lower":
        changes.append(("objective_sign", {"objective": result["value"]}))
    for label, change in changes:
        doc = {key: item for key, item in result.items() if not (label.startswith("missing") and key in change)}
        if not label.startswith("missing"):
            doc.update(change)
        if "result_sha256" in doc:
            doc["result_sha256"] = ct.document_hash(doc, fields, "result_sha256")
        with pytest.raises((ct.ContractError, KeyError, TypeError)):
            ct.validate_result(doc, fields, problem, arrays)
        try:
            outcome = lc.check(problem, arrays, doc, fields)
        except lc.Refusal:
            continue
        assert not outcome.certified and outcome.reasons, label


def edited(certificate, method, **changes):
    """A certificate with changes, checks included, and its method report tied to it again in every number they share."""
    certificate, method = copy.deepcopy(certificate), copy.deepcopy(method)
    for key, item in changes.items():
        if key in certificate["checks"]:
            certificate["checks"][key] = item
        else:
            certificate[key] = item
    for key in ("problem_sha256", "result_sha256", "query_id", "bound", "formulation", "checker"):
        method[key] = certificate.get(key)
    method["certificate_sha256"] = lc.certificate_hash(certificate)
    return certificate, method


@pytest.mark.parametrize("name,formulation", [("vm_plate_shear", ct.LOWER_ID), ("vm_plate_shear", ct.CONTROL_ID), ("vm_plate_shear", ct.JUMP_ID)])
def test_gate_reads_the_whole_certificate(name, formulation):
    """Finding 20. A gate takes no certificate that the frozen validator would refuse: every field is changed in turn, with
    the method report bound to the changed document again. The contract's gate refuses the same ones."""
    problem, arrays, result, fields = stored(name, formulation)
    outcome = certified(problem, arrays, result, fields)
    certificate, method = outcome.certificate, outcome.method
    assert lc.gate_failures(*edited(certificate, method)[:1], "ray", edited(certificate, method)[1]) == []
    checks, value, lower = certificate["checks"], certificate["value_certified"], certificate["bound"] == "lower"
    changes = [dict(format="other"), dict(format_version=9), dict(classification="estimate"), dict(classification="maybe"),
               dict(reasons=["value_mismatch"]), dict(reasons=["no_such_code"]), dict(reasons=None), dict(flow_rule="non_associated"),
               dict(domain_claim="box"), dict(formulation=ct.CONTROL_ID if lower else ct.LOWER_ID), dict(bound="upper" if lower else "lower"),
               dict(tolerances={}), dict(tolerances=dict(T, TOL_CONE_MARGIN=1e-3)), dict(extra=1), dict(value_certified=None),
               dict(value_certified=1e31), dict(value_certified=math.nan), dict(floor=None), dict(floor=0.5 * certificate["floor"]),
               dict(floor=0.0), dict(checker={"name": lc.CHECKER_NAME, "version": "0.1.0"}), dict(checker={"name": lc.CHECKER_NAME, "version": "0.2.0"}),
               dict(checker={"name": lc.SCHEMA_FIXTURE_CHECKER, "version": "1"}), dict(checker="someone"),
               dict(omega_eq=2.0 * lc.TAU_EQ), dict(omega_eq=None), dict(kappa_eq=1e13), dict(tau_eq=1.0), dict(projection_move=1e-3),
               dict(repair_mu=1e-2), dict(straightness_max=1e-3), dict(rho_defect=1e-3), dict(rho_defect=None), dict(reference_stress=1e40)]
    if lower:
        changes += [dict(rho_cone=0.0), dict(move_bound=1e-3), dict(move_bound=0.0), dict(load_defect=1e-3), dict(load_defect=None)]
    else:
        changes += [dict(rho_flow=1e-6), dict(work_reference=0.0), dict(work_reference=None), dict(work_reference=-1.0), dict(speed_ratio=0.5),
                    dict(speed_ratio=None), dict(move_bound=1e-12)]
    if formulation == ct.JUMP_ID:
        changes += [dict(rho_jump_cone=1e-6), dict(rho_jump_cone=None)]
    for change in changes:
        bent, report = edited(certificate, method, **change)
        assert lc.gate_failures(bent, "ray", report), change
        assert not ct.gate_admissible(bent, "ray", report), change
        with pytest.raises(lc.Refusal):
            pair = (bent, report), (certificate, method)
            low, high = pair if lower else pair[::-1]
            lc.bracket(low[0], high[0], low[1], high[1])
    for key in certificate:
        bent, report = edited({k: v for k, v in certificate.items() if k != key} if key != "checks" else dict(certificate, checks={}), method)
        assert lc.gate_failures(bent, "ray", report), key
    # The contract's gate leaves these to its validator, which holds the problem and the result.
    for change, code in ((dict(criteria=["von_mises", "drucker_prager"]), "certificate_lists"), (dict(problem_sha256="x"), "certificate_identity"),
                         (dict(result_sha256=None), "certificate_identity"), (dict(query_id=None), "certificate_identity"),
                         (dict(rho_flow=0.0) if lower else dict(rho_cone=-1.0), "rho_flow" if lower else "rho_cone")):
        bent, report = edited(certificate, method, **change)
        assert lc.gate_failures(bent, "ray", report) == [code]
    # A method report with other tolerances supports nothing, whichever document carries them.
    bent = dict(method, tolerances=dict(T, TOL_RANK=1e-3))
    assert "tolerances" in lc.method_failures(certificate, bent) and not lc.gate_admissible(certificate, "ray", bent)
    assert checks["rho_defect"] <= certificate["floor"] / abs(value) * (1.0 + 1e-12)
    assert lc.gate_failures(certificate, "push", method) == ["query_form"]
    for junk in (None, 3, [], {}, "certificate"):
        assert lc.gate_failures(junk, "ray", method) and lc.gate_failures(certificate, "ray", junk if junk is not None else 7)


def test_gate_reader_refuses_a_withdrawn_version_on_disk(tmp_path):
    """Finding 20: the file of a 0.2.0 certificate, whole and consistent, opens no gate and joins no bracket."""
    problem, arrays, result, fields = stored("vm_plate_shear", ct.CONTROL_ID)
    outcome = certified(problem, arrays, result, fields)
    path = lc.write_outcome(tmp_path, result, outcome)
    lc.read_gate_certificate(path)
    old, report = edited(outcome.certificate, outcome.method, checker={"name": lc.CHECKER_NAME, "version": "0.2.0"})
    lc.write_document(path, old)
    lc.write_document(path.with_name(path.name.replace(".certificate.json", ".certificate.method.json")), report)
    with pytest.raises(lc.Refusal) as error:
        lc.read_gate_certificate(path)
    assert error.value.code == "checker_withdrawn"
    assert ("ladruno-limit-checker", "0.2.0") in ct.WITHDRAWN_CHECKERS and lc.CHECKER_VERSION == "0.3.3"
    for version in ("0.3.1", "0.3.2"):
        assert ("ladruno-limit-checker", version) not in ct.WITHDRAWN_CHECKERS, "a sound record stays usable, with its problem"


# What version 0.3.1 wrote for two results of the fixture vm_plate_shear: every number that a run computes, the hash that it gave
# the certificate, and the hash of its whole method report.
WRITTEN_BY_0_3_1 = {
    ct.LOWER_ID: (
        {"value_certified": 0.9999999997690292, "floor": 5.287763178843129e-10},
        {"rho_div": 0.0, "rho_jump": 0.0, "rho_bc": 0.0, "rho_resultant": 0.0, "projection_move": 0.0, "omega_eq": 0.0,
         "kappa_eq": 36.14019886344053, "tau_eq": 7.105427357601002e-15, "rho_cone": -2.3097079804301757e-10,
         "repair_mu": 2.3097083796350591e-10, "straightness_max": 0.0, "move_bound": 5.7242384219477597e-11,
         "rho_defect": 5.287763180064447e-10, "reference_stress": 1.0, "load_defect": 5.287763180064447e-10},
        {"kappa": {"method": "dense_svd", "sigma_max_upper": 3.7599119923675, "sigma_min_lower": 0.10403683738915535,
                   "kappa_upper": 36.14019886344053, "perturbation_bound": 5.14278794505177e-13, "residual": None, "completeness": None},
         "dependent_rows": {"n_rows": 150, "n_unknowns": 77, "rank": 69,
                            "proofs": [{"route": "shape_forced_zeros", "count": 76, "residual_bound": None},
                                       {"route": "dense_svd_blocks", "count": 5, "residual_bound": 5.14278794505177e-13}],
                            "consistency": {"stress": 4.652943991503945e-15, "coefficient_error": 6.313531961924189e-13, "dead_load": 0.0,
                                            "identity_ratio": 0.2534269756291889, "reference_load": 1.3822751804279339e-15}},
         "move_bound": {"route": "double", "eta": 7.919489380201511e-13, "eta_double": 7.919489380201511e-13,
                        "load_defect_double": 5.287763180064447e-10, "refinement_steps": 0}},
        "66bb5c5517d52e3a772d15aa80d0ddfb71074f300c2920f6c34ae5cf9bc69d99",
        "ca8e04df178cd18f9378af851c68e24cfd7c6c5d7d02d84d410a2f538435315c"),
    ct.CONTROL_ID: (
        {"value_certified": 1.0, "floor": 2.6337501080102776e-09},
        {"rho_bc": 0.0, "projection_move": 0.0, "omega_eq": 0.0, "kappa_eq": 51.84032007369309, "tau_eq": 7.105427357601002e-15,
         "repair_mu": 0.0, "straightness_max": 0.0, "rho_flow": 0.0, "work_reference": 1.0, "rho_defect": 2.6337501080102776e-09,
         "reference_stress": 1.0, "speed_ratio": 6.0},
        {"kappa": {"method": "dense_svd", "sigma_max_upper": 3.471038191132314, "sigma_min_lower": 0.06695634182424222,
                   "kappa_upper": 51.84032007369309, "perturbation_bound": 3.6994814583820215e-13, "residual": None, "completeness": None},
         "dependent_rows": {"n_rows": 78, "n_unknowns": 60, "rank": 47,
                            "proofs": [{"route": "shape_forced_zeros", "count": 27, "residual_bound": None},
                                       {"route": "dense_svd_blocks", "count": 4, "residual_bound": 3.6994814583820215e-13}],
                            "consistency": None},
         "move_bound": None},
        "66c032d439b39405b17e45f982aada68a4cbda00db95002dd015fd96f2f4a01c",
        "476d83d25ed0b6c3d2b00601bd75eb27d786b37a0a025abf6c312eac63a2f268"),
}


def record_of_0_3_1(outcome):
    """The certificate and the method report that version 0.3.1 wrote for the result of ``outcome``, rebuilt from its numbers.
    What no run computes, such as the keys, the identities and the tolerances, is taken from ``outcome``, a record of this
    version. The two hashes show that every byte is the one that 0.3.1 wrote."""
    numbers, checks, report, sha, report_sha = WRITTEN_BY_0_3_1[outcome.certificate["formulation"]]
    checker = {"name": lc.CHECKER_NAME, "version": "0.3.1"}
    certificate = dict(outcome.certificate, checker=checker, checks={**dict.fromkeys(lc.CHECK_KEYS), **checks}, **numbers)
    method = dict(outcome.method, checker=checker, certificate_sha256=sha, **report)
    assert lc.certificate_hash(certificate) == sha and lc.certificate_hash(method) == report_sha
    return certificate, method


def test_gate_takes_the_records_of_a_version_with_the_same_rules(tmp_path):
    """0.3.3 (15.6, 19.7): what 0.3.1 wrote passes the gate together with its problem, from disk too, and forms a bracket with a
    partner of either version. Without the problem it does not count. Every other version is refused, as before. The test
    shows that the reader takes two records of the dense route. It does not show that the versions compute the same, because a
    second checker cannot be imported here."""
    assert lc.CHECKER_VERSION in lc.VERSIONS_WITH_THESE_RULES
    assert not {(lc.CHECKER_NAME, version) for version in lc.VERSIONS_WITH_THESE_RULES} & set(lc.WITHDRAWN_CHECKERS)
    records = {}
    for formulation in (ct.LOWER_ID, ct.CONTROL_ID):
        problem, arrays, result, fields = stored("vm_plate_shear", formulation)
        outcome = certified(problem, arrays, result, fields)
        certificate, method = record_of_0_3_1(outcome)
        ct.validate_certificate(certificate, problem, arrays, result)
        ct.validate_method_report(method, certificate, problem, result, fields, arrays)
        own = problem, arrays
        assert lc.gate_failures(certificate, "ray", method, fields, result, own) == [] == lc.gate_failures(certificate, "ray", method, problem=own)
        assert lc.gate_admissible(certificate, "ray", method, problem=own) and not lc.gate_admissible(certificate, "ray", method)
        assert lc.gate_failures(certificate, "ray", method, fields, result) == ["problem_missing"]
        path = lc.write_outcome(tmp_path, result, lc.Outcome(certificate, method, {}))
        assert lc.read_gate_certificate(path, problem=own) == (certificate, method)
        with pytest.raises(lc.Refusal) as error:
            lc.read_gate_certificate(path)
        assert error.value.code == "problem_missing"
        records[formulation] = (certificate, method), (outcome.certificate, outcome.method)
    for low, low_method in records[ct.LOWER_ID]:
        for high, high_method in records[ct.CONTROL_ID]:
            made = lc.bracket(low, high, low_method, high_method, problem=own)
            ct.validate_bracket(made, low, high, low_method, high_method)
            if {low["checker"]["version"], high["checker"]["version"]} == {lc.CHECKER_VERSION}:
                assert lc.bracket(low, high, low_method, high_method) == made
            else:
                with pytest.raises(lc.Refusal) as error:
                    lc.bracket(low, high, low_method, high_method)
                assert error.value.code == "problem_missing"
            assert made["status"] == "bracket" and made["lower"] == low["value_certified"] and made["upper"] == high["value_certified"]
    (low, low_method), (high, high_method) = records[ct.LOWER_ID][0], records[ct.CONTROL_ID][0]
    for version in ("0.1.0", "0.2.0", "0.3.0", "0.3.4", "0.3", "0.3.10", "0.3.1rc1"):
        code = "checker_withdrawn" if (lc.CHECKER_NAME, version) in ct.WITHDRAWN_CHECKERS else "checker_version"
        bent, report = edited(low, low_method, checker={"name": lc.CHECKER_NAME, "version": version})
        assert lc.gate_failures(bent, "ray", report) == [code] == lc.gate_failures(bent, "ray", report, problem=own), version
        with pytest.raises(lc.Refusal) as error:
            lc.bracket(bent, high, report, high_method, problem=own)
        assert error.value.code == code
    assert lc.gate_failures(low, "ray", dict(low_method, checker=records[ct.LOWER_ID][1][1]["checker"]), problem=own) == ["method_identity"]
    feasible, _ = lc.feasibility(*stored("vm_plate_shear", ct.CONTROL_ID))
    for version, alone, with_problem in (("0.3.1", ["problem_missing"], []), ("0.3.2", ["problem_missing"], []), ("0.3.3", [], []),
                                         ("0.3.4", ["checker_version"], ["checker_version"])):
        record = dict(feasible, checker={"name": lc.CHECKER_NAME, "version": version})
        assert lc.gate_failures(record) == alone and lc.gate_failures(record, problem=own) == with_problem
        other = dict(record, checker={"name": "another-checker", "version": version})
        assert lc.gate_failures(other) == [] == lc.gate_failures(other, problem=own), "the numbers are those of this checker"
    for version in ("0.3.1", "0.3.2"):
        bent, report = edited(low, low_method, checker={"name": "another-checker", "version": version})
        assert lc.gate_failures(bent, "ray", report) == [] and ct.gate_admissible(bent, "ray", report)


@pytest.mark.parametrize("formulation", [ct.LOWER_ID, ct.CONTROL_ID, "feasibility"])
def test_an_old_record_does_not_count_for_a_problem_that_is_refused_now(formulation, tmp_path):
    """0.3.3 (#1719): a record does not show what its problem is like. Its form is perfect here, and its problem has the alias row
    of the facet list, a tetrahedron that is curved, one that is flat, or is another one than the record names."""
    problem, arrays, result, fields = stored("vm_plate_shear", ct.CONTROL_ID if formulation == "feasibility" else formulation)
    if formulation == "feasibility":
        whole, method = lc.feasibility(problem, arrays, result, fields)[0], None
    else:
        outcome = certified(problem, arrays, result, fields)
        whole, method = outcome.certificate, outcome.method

    def bent_problem(mutate):
        doc, more = copy.deepcopy(problem), {key: item.copy() for key, item in arrays.items()}
        mutate(doc, more)
        ct.rehashed_problem(doc, more)
        return doc, more

    def curved(doc, more):
        more["nodes"][more["tets"][0, 4]] += 1e-6

    def flat(doc, more):
        more["nodes"][:] = with_tetrahedron("vm_plate_shear", UNIT_CORNERS)[1]["nodes"][: len(more["nodes"])]
        more["nodes"][:, 2] *= 1e-12
    for mutate, code in ((alias_row(+1), "facets_mismatch"), (alias_row(-1), "facets_mismatch"), (curved, "curved_element"),
                         (flat, "degenerate_element"), (lambda doc, more: doc.pop("regions"), "missing_key"),
                         (lambda doc, more: doc.update(regions=[3]), "malformed_document")):
        other = bent_problem(mutate)
        for version in ("0.3.1", "0.3.2", lc.CHECKER_VERSION):
            changes = dict(problem_sha256=other[0]["problem_sha256"], checker={"name": lc.CHECKER_NAME, "version": version})
            record, report = (dict(whole, **changes), None) if method is None else edited(whole, method, **changes)
            assert lc.gate_failures(record, "ray", report) == ([] if version == lc.CHECKER_VERSION else ["problem_missing"])
            assert lc.gate_failures(record, "ray", report, problem=other) == [code], (code, version)
            assert lc.gate_failures(record, "ray", report, problem=(problem, arrays)) == ["hash_mismatch"], "the sound one of them"
            assert lc.gate_failures(record, "ray", report, problem=(dict(problem, problem_sha256=other[0]["problem_sha256"]), arrays)) \
                == ["hash_mismatch"], "a document that only says it is"
            for junk in (3, (None, None), ({}, {}), (problem,), (other[0], None)):
                assert lc.gate_failures(record, "ray", report, problem=junk) in (["malformed_document"], ["hash_mismatch"])
            if method is None:
                continue
            # The two functions that ask the gate pass the problem on and take its answer.
            partner = certified(*stored("vm_plate_shear", ct.CONTROL_ID if formulation == ct.LOWER_ID else ct.LOWER_ID))
            partner = edited(partner.certificate, partner.method, problem_sha256=other[0]["problem_sha256"])
            (low, low_report), (high, high_report) = ((record, report), partner)[:: 1 if formulation == ct.LOWER_ID else -1]
            path = lc.write_outcome(tmp_path, result, lc.Outcome(record, report, {}))
            for supplied, expected in ((other, code), ((problem, arrays), "hash_mismatch")):
                for ask in (lambda: lc.bracket(low, high, low_report, high_report, problem=supplied),
                            lambda: lc.read_gate_certificate(path, problem=supplied)):
                    with pytest.raises(lc.Refusal) as error:
                        ask()
                    assert error.value.code == expected


@pytest.mark.parametrize("change", [
    dict(witness_projection_move=2e-6), dict(witness_work_reference=1e-13), dict(witness_work_reference=0.0), dict(footing_modes=0),
    dict(witness_omega_eq=0.4), dict(witness_omega_eq=None), dict(witness_rho_defect=1e-3), dict(witness_residual=1e-3),
    dict(witness_result_sha256=None), dict(numerator=1.0), dict(rho_feas=1e-3), dict(denominator=0.0), dict(status="inconclusive"),
    dict(status="maybe"), dict(rank=3), dict(tolerances={}), dict(extra=1), dict(bound="lower"),
    dict(checker={"name": "ladruno-limit-checker", "version": "0.2.0"}),
], ids=lambda change: "-".join(f"{key}={str(item)[:12]}" for key, item in change.items()))
def test_gate_reads_the_whole_feasibility_record(change):
    """Findings 11, 20 and 23: each condition on the witness, and each rule of the record, closes the gate on its own."""
    record, _ = lc.feasibility(*stored("vm_plate_shear", ct.CONTROL_ID))
    assert lc.gate_failures(record) == [] and ct.gate_admissible(record)
    bent = dict(record, **change)
    assert lc.gate_failures(bent)
    # The contract's gate leaves the rank and the count of modes to its validator, which holds the problem.
    with pytest.raises((ct.ContractError, AssertionError)):
        ct.validate_feasibility(bent, case_problem("vm_plate_shear")[0])
        assert ct.gate_admissible(bent)


def test_witness_conditions_are_those_of_the_procedure(monkeypatch):
    """Finding 23: ``feasibility`` itself gives no feasible verdict when one witness condition fails, not only the gate."""
    problem, arrays, result, fields = stored("vm_plate_shear", ct.CONTROL_ID)
    record, _ = lc.feasibility(problem, arrays, result, fields)
    assert record["status"] == "formulation_feasible" and lc.witness_accepted(record)
    for change in (dict(witness_projection_move=2e-6), dict(witness_work_reference=1e-13), dict(witness_omega_eq=2.0 * lc.TAU_EQ),
                   dict(witness_rho_defect=1.0), dict(witness_residual=1e-8), dict(witness_result_sha256=None)):
        assert not lc.witness_accepted(dict(record, **change)) and not ct.witness_accepted(dict(record, **change)), change
    # A projection that moved the stored field too far, reported by the procedure and not by the gate.
    real = lc.check

    def moved(*args, **kwargs):
        outcome = real(*args, **kwargs)
        outcome.certificate["checks"]["projection_move"] = 2e-6
        return outcome
    monkeypatch.setattr(lc, "check", moved)
    record, _ = lc.feasibility(problem, arrays, result, fields)
    ct.validate_feasibility(record, problem)
    assert record["status"] == "inconclusive" and record["witness_projection_move"] == 2e-6
    monkeypatch.setattr(lc, "check", real)
    # A kernel in which no plate moves.
    svd = lc._svd
    monkeypatch.setattr(lc, "_svd", lambda part, compute_uv=True, **options: svd(part, **options) if compute_uv else 0.0 * svd(part, compute_uv=False))
    record, _ = lc.feasibility(problem, arrays, result, fields)
    assert record["footing_modes"] == 0 and record["status"] == "inconclusive"


def test_locked_verdict_needs_a_ratio_bounded_below(monkeypatch):
    """Finding 23: with a lower bound that is positive but far below the locked limit there is no locked verdict."""
    problem, arrays = ct.build_case_problem(ct.parse_case_text(LOCKED_PULL)["vm_locked_pull"], 0)
    velocity = np.zeros_like(arrays["nodes"])
    velocity[:, 1] = np.where(np.abs(arrays["nodes"][:, 1] - 1.0) < 1e-12, 1.0, 0.0)
    doc, fields = upper_result("vm_locked_pull", problem, arrays, velocity, NO_FOOTING, ct.JUMP_ID)
    real = lc._least_seminorm

    def weak(*args, **kwargs):
        made = real(*args, **kwargs)
        return dict(made, lower=1e-3 * T["TOL_FEAS_LOCKED"] * made["upper"])
    monkeypatch.setattr(lc, "_least_seminorm", weak)
    with pytest.raises(lc.CapacityRefusal) as error:
        lc.feasibility(problem, arrays, doc, fields)
    assert "not established" in str(error.value)


def test_hash_of_the_problem_and_the_reference_work_are_tested():
    """Finding 23: a changed problem under its old hash, and a reference work that is positive but only rounding."""
    problem, arrays, result, fields = stored("vm_plate_shear", ct.CONTROL_ID)
    changed = copy.deepcopy(problem)
    changed["regions"][0]["k"] = 2.0
    assert changed["problem_sha256"] == result["problem_sha256"]
    estimate(changed, arrays, result, fields, "hash_mismatch")
    # A translation along the load of 1e-13 of a motion that does no work: w1 > 0, far below TOL_WORK_MIN of its terms.
    case = ct.parse_case_text(VM_FREE_PULL)["vm_free_pull"]
    problem, arrays = ct.build_case_problem(case, 0)
    nodes = arrays["nodes"]
    velocity = np.column_stack([1e-13 * nodes[:, 0], nodes[:, 1], -nodes[:, 2]]) + np.array([1.0, 0.0, 0.0])
    velocity[:, 1] -= 0.5e-13 * nodes[:, 1]
    velocity[:, 2] -= 0.5e-13 * nodes[:, 2]
    doc, fields = offered("vm_free_pull", problem, arrays, ct.CONTROL_ID, moving(arrays, velocity, ct.CONTROL_ID))
    outcome = estimate(problem, arrays, doc, fields, "work_nonpositive")
    assert outcome.certificate["checks"]["work_reference"] > 0.0


def test_half_space_claims_need_all_walls_and_no_load_on_them():
    """Finding 23: one free wall among fixed ones spoils an Upper's half-space claim, and so does a loaded wall that is
    declared as a truncation set. (The test for loaded faces is implied by the ones for the walls: removing it alone
    changes no verdict.)"""
    problem, arrays = ct.halfspace_problem()
    walls = problem["domain"]["truncation_sets"]
    kinds = {item["name"]: item for item in problem["boundary_sets"]}
    assert len(walls) > 1 and all(kinds[name]["kind"] == "fixed" for name in walls)
    assert lc.supported_domain_claim(lc.Model(problem, arrays), "upper") == "halfspace_by_zero_extension"
    kinds[walls[0]]["kind"] = "free"
    assert lc.supported_domain_claim(lc.Model(problem, arrays), "upper") == "unverified" == ct.supported_domain_claim(problem, arrays, "upper")
    problem, arrays = ct.halfspace_problem()
    problem = copy.deepcopy(problem)
    for item in problem["boundary_sets"]:
        if item["name"] in walls:
            item["kind"] = "free"
    model = lc.Model(problem, arrays)
    assert lc.supported_domain_claim(model, "lower") == "halfspace_by_zero_extension"
    model.set_kind = ["traction" if item["name"] == walls[0] else kind for item, kind in zip(problem["boundary_sets"], model.set_kind)]
    problem["boundary_sets"][[item["name"] for item in problem["boundary_sets"]].index(walls[0])]["kind"] = "traction"
    assert lc.supported_domain_claim(model, "lower") == "unverified" == ct.supported_domain_claim(problem, arrays, "lower")


def test_interior_field_of_an_upper_is_projected_and_tested_everywhere():
    """Finding 23: an interior field off the rows, and one that is inside where the repair needs it and outside elsewhere."""
    problem, arrays, candidate, open_only = opening_with_slip(1e-3, 1e-10)
    whole = {"interior_element_velocity": open_only, "interior_footing_velocity": NO_FOOTING}
    certified(problem, arrays, *upper_result("dp_free_hydrostatic", problem, arrays, candidate, NO_FOOTING, ct.JUMP_ID, **whole))
    # An element with no facet on that plane slides by 1e-6: too little to spoil the blend, enough to leave the jump cone.
    nodes, tets = arrays["nodes"], arrays["tets"]
    on_plane = np.sum(np.abs(nodes[tets[:, :4], 0] - nodes[tets[:, :4], 1]) < 1e-12, axis=1)
    away = np.nonzero(on_plane < 3)[0]
    spoiled = open_only.copy()
    spoiled[away[0]] += 1e-6 * np.array([1.0, 2.0, -1.0])
    part = {"interior_element_velocity": spoiled, "interior_footing_velocity": NO_FOOTING}
    doc, more = upper_result("dp_free_hydrostatic", problem, arrays, candidate, NO_FOOTING, ct.JUMP_ID, **part)
    estimate(problem, arrays, doc, more, "interior_field_invalid")
    # The control on a mesh with symmetry planes: a strictly dilating field that leaves one plane by 1e-3.
    problem, arrays, result, fields = stored("dp_uniaxial_tension", ct.CONTROL_ID)
    mutation = [e for e in ct.NEGATIVE if e["id"] == "dissipation_charge_as_repair"][0]["mutation"]
    velocity = fields["velocity"].copy()
    velocity[mutation["node"], mutation["component"]] += mutation["amount"]
    for shift, code in ((0.0, None), (1e-3, "interior_field_invalid")):
        interior = {"interior_velocity": arrays["nodes"] + shift, "interior_footing_velocity": NO_FOOTING}
        doc, more = upper_result("dp_uniaxial_tension", problem, arrays, velocity, NO_FOOTING, ct.CONTROL_ID, **interior)
        estimate(problem, arrays, doc, more, code) if code else certified(problem, arrays, doc, more)


def test_final_scales_carry_the_proof_of_kappa(monkeypatch):
    """Finding 23: kappa_eq of an Upper holds for the scales of the final field. A proof is carried to other scales with a
    bound that covers them, or made again."""
    problem, arrays, result, fields = stored("vm_plate_shear", ct.CONTROL_ID)
    asked, made = [], []
    real_scales, real_init = lc.Conditioning.for_scales, lc.Conditioning.__init__

    def counted(self, *args, **kwargs):
        made.append(np.array(args[2]))
        real_init(self, *args, **kwargs)
    monkeypatch.setattr(lc.Conditioning, "__init__", counted)
    monkeypatch.setattr(lc.Conditioning, "for_scales", lambda self, scale: asked.append(np.array(scale)))      # None: prove again
    outcome = certified(problem, arrays, result, fields)
    model = lc.Model(problem, arrays)
    system = lc.UpperSystem(model, lc.Query(model, problem["queries"][0]), ct.CONTROL_ID)
    final = system.scales(system.pack(outcome.fields["velocity"], outcome.fields["footing_velocity"]))
    assert len(asked) == 1 and np.array_equal(asked[0], final) and len(made) == 2 and np.array_equal(made[1], final)
    monkeypatch.undo()
    # The carried bound covers the true value at the new scales, a common factor costs nothing, and too large a change nothing covers.
    zero = lc.literal_zeros(system.enforced, system.rhs)
    base = lc.Conditioning(system.enforced, system.rhs, final, zero)
    first = base.kappa
    bent = final * (1.0 + 5e-7 * np.random.default_rng(2).uniform(-1.0, 1.0, len(final)))
    truth = lc.Conditioning(system.enforced, system.rhs, bent, zero).estimate
    assert base.for_scales(bent) is base and truth <= base.kappa <= first * (1.0 + 1e-5) and base.kappa > first
    assert base.for_scales(4.0 * final) is base
    assert base.for_scales(final * np.where(np.arange(len(final)) == 0, 1.01, 1.0)) is None


@pytest.mark.parametrize("alpha", [0.0, 1e-9, 1e-3, 0.2, 0.28])
def test_flow_majorant_covers_every_stress_below_the_cap(alpha):
    """Findings 6 and 23: psi + P zeta is never below sigma : D for a stress inside yield with a mean part of at most P,
    whatever the strain rate, and psi is never negative: a contracting vertex, on a declared apex face or not, earns nothing."""
    rng = np.random.default_rng(6)
    k, cap = 1.7, 50.0
    theta, enorm = rng.normal(size=400) * 10.0 ** rng.integers(-3, 3, 400), np.abs(rng.normal(size=400))
    psi, zeta, slope = lc.flow_majorant(theta, enorm, k, np.full(400, alpha), 0.0)
    assert np.all(psi >= 0.0) and np.all(zeta >= 0.0) and np.all(slope > 0.0)
    for mean in np.linspace(-cap, cap, 41):
        shear = k - 3.0 * alpha * mean                         # sqrt(J2) allowed at this mean stress
        if shear >= 0.0:
            work = mean * theta + math.sqrt(2.0) * shear * enorm
            assert np.all(work <= (psi + cap * zeta) * (1.0 + 1e-12) + 1e-300)
    for t_, e_, p_, z_ in zip(theta[:50], enorm, psi, zeta):
        assert (p_, z_) == pytest.approx(ct.flow_majorant(t_, e_, k, alpha), rel=1e-14, abs=1e-300)


def test_floor_of_a_bracket_grows_beyond_the_caps():
    """19.6.2 and 19.6.3: an Upper faster than TOL_SPEED_CAP needs more of the Lower, and a Lower stressed above
    TOL_STRESS_CAP needs more of the Upper. Below the caps the floors are those of the certificates."""
    low = certified(*stored("vm_plate_shear", ct.LOWER_ID))
    high = certified(*stored("vm_plate_shear", ct.CONTROL_ID))
    low, high = (low.certificate, low.method), (high.certificate, high.method)
    plain = lc.bracket(low[0], high[0], low[1], high[1])
    assert (plain["floor_lower"], plain["floor_upper"]) == (low[0]["floor"], high[0]["floor"])
    fast = edited(*high, speed_ratio=7.0 * T["TOL_SPEED_CAP"])
    tall = edited(*low, reference_stress=3.0 * T["TOL_STRESS_CAP"] * high[0]["checks"]["reference_stress"])
    for one, two, factors in ((low, fast, (7.0, 1.0)), (tall, high, (1.0, 3.0))):
        record = lc.bracket(one[0], two[0], one[1], two[1])
        ct.validate_bracket(record, one[0], two[0], one[1], two[1])
        assert record["floor_lower"] == pytest.approx(factors[0] * low[0]["floor"], rel=1e-12)
        assert record["floor_upper"] == pytest.approx(factors[1] * high[0]["floor"], rel=1e-12)


@pytest.mark.parametrize("by_blocks", [True, False])
def test_rounding_of_a_facet_normal_is_no_constraint(by_blocks, monkeypatch):
    """Finding 13. A roller plane whose coordinates carry one unit of rounding has facet normals a few u off the axis. The
    leftover coefficients were scaled up to full rows, and valid Lowers were refused. They leave the enforced rows, on
    either route, and the final test is on the full ones."""
    base, arrays = case_problem("vm_uniaxial_tension", 1 if len(CASES["vm_uniaxial_tension"]["mesh"]) > 1 else 0)
    problem, arrays = copy.deepcopy(base), {key: item.copy() for key, item in arrays.items()}
    value, sigma, _, _ = exact_fields("vm_uniaxial_tension", arrays)
    nodes, tets = arrays["nodes"], arrays["tets"]
    nodes += 0.3
    on_plane = np.unique(tets[:, :4])
    on_plane = on_plane[np.abs(nodes[on_plane, 2] - nodes[:, 2].min()) < 1e-12]
    nodes[on_plane, 2] += np.random.default_rng(4).choice([-1, 0, 1], len(on_plane)) * np.spacing(0.3)
    for edge, (a, b) in enumerate(ct.EDGES):                    # straight edges: every mid-edge node follows its ends
        nodes[tets[:, 4 + edge]] = 0.5 * (nodes[tets[:, a]] + nodes[tets[:, b]])
    ct.rehashed_problem(problem, arrays)
    ct.validate_problem(problem, arrays)
    model = lc.Model(problem, arrays)
    system = lc.LowerSystem(model, lc.Query(model, problem["queries"][0]))
    assert 0.0 < model.facet_tilt.max() < 1e-14
    assert system.matrix.count_nonzero() > system.enforced.count_nonzero(), "some coefficients are rounding only"
    doc, fields = lower_result("vm_uniaxial_tension", problem, arrays, value, sigma)
    options = dict(dense_entries_max=0) if by_blocks else {}
    outcome = certified(problem, arrays, doc, fields, **options)
    assert outcome.certificate["value_certified"] == pytest.approx(value, rel=1e-8) and outcome.certificate["checks"]["kappa_eq"] < 1e4


def test_noise_in_a_continuous_field_is_not_a_jump():
    """Finding 14. The optimum of a frictional problem may be continuous. The largest jump was then the solver's own noise
    and served as the scale of the jump conditions, so the noise violated them by order one."""
    problem, arrays, result, fields = stored("dp_uniaxial_tension", ct.JUMP_ID)
    size = float(np.max(np.abs(fields["element_velocity"])))
    # The volume conditions sit on the cone in the exact field. Move strictly inside, as a solver's field is.
    strict = fields["element_velocity"] + 1e-6 * arrays["nodes"][arrays["tets"]]
    for seed in range(4):
        noise = np.random.default_rng(seed).normal(size=(len(arrays["tets"]), 1, 3)) * 1e-14 * size      # one shift per element
        doc, more = offered("dp_uniaxial_tension", problem, arrays, ct.JUMP_ID, moving(arrays, strict + noise, ct.JUMP_ID))
        outcome = certified(problem, arrays, doc, more)
        exact = CASES["dp_uniaxial_tension"]["target"]
        assert exact * (1.0 - 1e-12) <= outcome.certificate["value_certified"] <= exact * (1.0 + 1e-4)


@pytest.mark.parametrize("opening", [0.7, 1.3, 1e3])
def test_rounding_in_a_rigid_block_is_not_a_strain_rate(opening):
    """Finding 15. Blocks that only turn and translate have the strain rate of rounding, which was compared with itself."""
    problem, arrays = ct.free_bar(FRICTION_BAR)
    size = np.array([0.9, 1.1, 0.7])
    problem, arrays = copy.deepcopy(problem), dict(arrays, nodes=arrays["nodes"] * size)
    ct.rehashed_problem(problem, arrays)
    centroids = (arrays["nodes"] / size)[arrays["tets"][:, :4]].mean(axis=1)
    side = centroids[:, 1] > centroids[:, 0]
    tau, _ = ct.jump_constants(0.2)
    normal = np.array([-size[1], size[0], 0.0]) / math.hypot(size[0], size[1])                # of the plane between the blocks
    x = arrays["nodes"][arrays["tets"]]
    blocks = opening * (np.array([0.1, 0.7, 0.3]) + np.cross(0.3 * normal, x))
    blocks[side] += opening * (normal + 0.5 / tau * np.array([0.0, 0.0, 1.0]) + np.cross(0.01 * normal, x[side]))
    doc, fields = offered("bar", problem, arrays, ct.JUMP_ID, moving(arrays, blocks, ct.JUMP_ID))
    outcome = certified(problem, arrays, doc, fields)
    model = lc.Model(problem, arrays)
    query = lc.Query(model, problem["queries"][0])
    system = lc.UpperSystem(model, query, ct.JUMP_ID)
    state = lc.UpperState(model, system, query, system.pack(blocks, NO_FOOTING))
    assert 0.0 < float(state.dnorm.max()) < 1e-14 * opening and state.d_scale_vol == state.v_ref / model.l_ref
    assert outcome.certificate["value_certified"] >= FRICTION_LOAD * (1.0 - 1e-12)


def test_translated_field_keeps_its_value_and_pays_for_its_rounding():
    """19.6.2: a translation of size s adds rounding of order s u to every strain rate, and the defect says so."""
    problem, arrays = ct.free_bar(FRICTION_BAR)
    slope = 3.0 * math.sqrt(2.0) * 0.2 * math.sqrt(1.5)
    theta = slope * 1.0
    seen = []
    for power in (0, 8, 14):
        v = arrays["nodes"] * np.array([1.0, 0.5 * (theta - 1.0), 0.5 * (theta - 1.0)]) + 2.0 ** power * np.array([1.0, 0.5, 0.25])
        v[:, 1:] += 1e-3 * arrays["nodes"][:, 1:]
        doc, fields = offered("bar", problem, arrays, ct.CONTROL_ID, moving(arrays, v, ct.CONTROL_ID))
        outcome = certified(problem, arrays, doc, fields)
        assert outcome.certificate["value_certified"] >= FRICTION_LOAD * (1.0 - 1e-9)
        seen.append(outcome.certificate["checks"]["rho_defect"])
    assert seen == sorted(seen) and seen[-1] > 10.0 * seen[0]


# ---------------------------------------------------------------------------------------------
# Amendment 6: the conditioning proof
# ---------------------------------------------------------------------------------------------

def graded_rows(ratio, zeros=3, n=60, m=90):
    """Exactly dependent rows beside one independent row pair at ``ratio`` 1e-6 of the largest singular value."""
    import scipy.sparse as sp
    rng = np.random.default_rng(3)
    base = sp.random(n, m, density=5 / m, random_state=5, format="lil")
    base[np.arange(n), np.arange(n)] = 2.0

    def build(gap):
        pieces = [base.tocsr(), sp.csr_matrix(np.array([[1.0, 1.0, 0.0], [1.0, 1.0, gap]]))]
        return sp.block_diag(pieces + [sp.csr_matrix(np.array([[1.0, 2.0], [2.0, 4.0]]))] * zeros).tocsr()
    whole = build(1.0)
    top = np.linalg.svd((sp.diags(1.0 / abs(whole).max(axis=1).toarray().ravel()) @ whole).toarray(), compute_uv=False)[0]
    made = build(ratio * 1e-6 * top * math.sqrt(2.0))
    made = made[rng.permutation(made.shape[0])]
    return made, np.zeros(made.shape[0]), np.ones(made.shape[1]), np.zeros(made.shape[1], dtype=bool)


@pytest.mark.parametrize("ratio", [1.5, 2.0, 3.0, 5.0])
def test_null_space_iteration_runs_until_it_proves_or_meets_its_cap(ratio, monkeypatch):
    """Finding 16. Three steps left a part of the smallest kept value in the null basis, and dependent rows that are
    exact were refused. The iteration goes on while it gains, up to NULL_STEPS_MAX."""
    system = graded_rows(ratio)
    dense = lc.Conditioning(*system)
    full = lc.Conditioning(*system, dense_entries_max=0, block_entries_max=0)
    assert full.kappa is not None and full.dependent == 3 == dense.dependent and "subspace iteration" in full.null_route
    assert dense.estimate <= full.kappa <= 4.0 * dense.estimate
    assert full.proofs[0]["residual_bound"] <= T["TOL_RANK"] * full.sigma_max_upper
    monkeypatch.setattr(lc, "NULL_STEPS_MAX", 3)
    short = lc.Conditioning(*system, dense_entries_max=0, block_entries_max=0)
    assert short.kappa is None and short.refusal["kind"] == "conditioning" and short.refusal["stage"] == "dependent_rows"


@pytest.mark.parametrize("quotient,rows", [(0.3, 40), (0.5, 60), (0.7, 90), (0.9, 300)])
def test_decaying_null_vector_is_proved_on_every_row(quotient, rows):
    """Finding 17. The probes mark the rows where a null vector is not small. When its tail decays the marked rows are not
    dependent by themselves, and the basis on every row, which was never tried then, proves the dependence."""
    import scipy.sparse as sp
    matrix = sp.diags([1.0, quotient], [0, -1], shape=(rows, rows - 1)).tocsr()
    data = matrix, np.zeros(rows), np.ones(rows - 1), np.zeros(rows - 1, dtype=bool)
    made = lc.Conditioning(*data, dense_entries_max=0)
    dense = lc.Conditioning(*data)
    assert made.dependent == 1 == dense.dependent and dense.estimate <= made.kappa <= 4.0 * dense.estimate
    assert made.null_route == "subspace iteration", "on every row"


def test_factorisation_refuses_a_tree_of_another_matrix():
    """Finding 18. With an elimination tree that does not fit the matrix a child front has a row its parent has not. It
    was added in the wrong place, and the residual bound did not see it."""
    import scipy.sparse as sp
    path = sp.diags([-1.0, 2.5, -1.0], [-1, 0, 1], shape=(60, 60)).tolil()
    order = lc.nested_dissection(path.tocsc(), leaf=8)
    lc.FrontalLDL(path.tocsc(), order)
    path[5, 40] = path[40, 5] = -1.0
    with pytest.raises(RuntimeError, match="elimination tree"):
        lc.FrontalLDL(path.tocsc(), order)


@pytest.mark.parametrize("rows,cols", [(50, 40), (300, 3)])
def test_rounding_of_the_null_basis_is_covered(rows, cols, monkeypatch):
    """Finding 19. The bound on |Z^T A_hat| carries an allowance for the rounding of that product, as large as the sums are
    long. The product is formed here again without rounding."""
    import scipy.sparse as sp
    rng = np.random.default_rng(rows)
    matrix = rng.uniform(-1.0, 1.0, (rows, cols))
    matrix[0] = matrix[1]
    data = sp.csr_matrix(matrix), np.zeros(rows), np.ones(cols), np.zeros(cols, dtype=bool)
    kept, real = [], lc.Conditioning._dependent_rows

    def spy(self, *args):
        kept.append((self, real(self, *args)))
        return kept[-1][1]
    monkeypatch.setattr(lc.Conditioning, "_dependent_rows", spy)
    for blocks, norm in (({}, "fro"), ({"block_entries_max": 0}, 2)):
        kept.clear()
        made = lc.Conditioning(*data, dense_entries_max=0, **blocks)
        assert made.kappa is not None
        item, (bound, _, (index, basis), departure) = kept[0]
        basis = basis.toarray() if sp.issparse(basis) else np.asarray(basis)
        hat = item.a_hat[index].toarray()
        product = basis.T @ hat
        exact = np.array([[math.fsum(x for a, b in zip(basis[:, i], hat[:, j]) for x in two_product(a, b))
                           for j in range(hat.shape[1])] for i in range(basis.shape[1])])
        allowance = bound / lc.RESIDUAL_SAFETY * math.sqrt(1.0 - departure) - np.linalg.norm(product, norm)
        assert allowance >= np.linalg.norm(product - exact, norm) * (1.0 - 1e-6) > 0.0


def two_product(a, b):
    """a b as a sum of two doubles, exactly (Dekker, Veltkamp)."""
    p = a * b
    ah, bh = 134217729.0 * a, 134217729.0 * b
    ah, bh = ah - (ah - a), bh - (bh - b)
    al, bl = a - ah, b - bh
    return p, ((ah * bh - p) + ah * bl + al * bh) + al * bl


def test_inertia_count_proves_that_no_value_is_missed(monkeypatch):
    """Finding 22. Lanczos misses the smallest eigenvalue 1e-4 and returns the next one, 0.25. The inertia of the factorised
    matrix shows one eigenvalue below the shift that nobody explained, and there is no kappa at that shift."""
    import scipy.sparse as sp
    values = np.ones(60)
    values[0], values[1] = 1e-2, 0.5
    matrix = sp.diags(values).tocsr()
    real = lc.spla.eigsh

    def misses(item, *args, **kwargs):
        if kwargs.get("sigma") is not None and kwargs.get("return_eigenvectors") is False:
            return np.array([0.25])
        return real(item, *args, **kwargs)
    made = lc.Conditioning(matrix, np.zeros(60), np.ones(60), np.zeros(60, dtype=bool))
    monkeypatch.setattr(lc.spla, "eigsh", misses)
    made.a_hat, made._dense, made.kappa, made.refusal, made.sigma_min_lower = matrix, None, None, None, None      # rows not rescaled
    made.proofs, made.dependent = [], 0
    made._factor_sparse()
    assert made.kappa is None or made.sigma_min_lower <= 1e-2
    assert made.kappa is not None or made.refusal["kind"] == "conditioning"


def test_dense_route_gives_away_its_perturbation():
    """Finding 23: the dense route's bounds are the computed values widened by the perturbation bound, on both sides."""
    matrix, rhs, scale, zero = near_dependent_block(0.0)
    made = lc.Conditioning(matrix, rhs, scale, zero)
    values = made._dense[1]
    assert made.perturbation > 0.0
    assert made.sigma_min_lower == values[-1] - made.perturbation and made.sigma_max_upper == values[0] + made.perturbation


@pytest.mark.parametrize("fault,kind,options", [
    (MemoryError("no room"), "capacity", {}), (np.linalg.LinAlgError("SVD did not converge"), "conditioning", {}),
    (RuntimeError("zero pivot"), "conditioning", {"dense_entries_max": 0}), (MemoryError("no room"), "capacity", {"dense_entries_max": 0}),
])
def test_breakdown_is_a_refusal_with_its_kind(fault, kind, options, monkeypatch):
    """Finding 24 (interface 15.8, amendment 6 item J): exhausted memory is a capacity refusal, a breakdown of the arithmetic
    one of conditioning, and neither escapes without a record."""
    def fails(*args, **kwargs):
        raise fault
    if options:
        monkeypatch.setattr(lc, "_ldl_partial", fails)
    else:
        monkeypatch.setattr(lc.scipy.linalg, "svd", fails)
    problem, arrays, result, fields = stored("vm_plate_shear", ct.CONTROL_ID)
    outcome = lc.check(problem, arrays, result, fields, **options)
    assert outcome.certificate is None and outcome.refusal["kind"] == kind
    ct.validate_refusal(outcome.refusal, problem, result)
    assert outcome.refusal["budget"]["exceeded"] is None or kind == "capacity"


def test_decomposition_that_breaks_down_is_tried_with_another_routine(monkeypatch):
    """0.3.2: gesdd gave up on a stored matrix with 3 threads and not with 1, 2, 4 or 8. Here it gives up on every matrix, and
    gesvd answers: every decomposition of the file, on each route and in the feasibility record, ends in the same verdict."""
    import inspect
    import sys

    def held():                             # a plate that cannot move under its load
        with pytest.raises(lc.Refusal) as error:
            lc.feasibility(*between_fixed_walls("ray"))
        return error.value.code
    assert inspect.getsource(lc).count("linalg.svd") == 2, "both in _svd, through which every decomposition goes"
    lower, upper, layer = stored("vm_plate_shear", ct.LOWER_ID), stored("vm_plate_shear", ct.CONTROL_ID), REPAIRS["layer"][0]()
    runs = [lambda: lc.check(*lower), lambda: lc.check(*lower, dense_entries_max=0), lambda: lc.check(*upper), lambda: lc.check(*layer),
            lambda: lc.feasibility(*upper)[0], held]
    before, real, asked, callers = [run() for run in runs], lc.scipy.linalg.svd, [], set()

    def gives_up(matrix, **options):
        asked.append(options.pop("lapack_driver", "gesdd"))
        callers.add(sys._getframe(2).f_code.co_name)
        if asked[-1] == "gesdd":
            raise np.linalg.LinAlgError("SVD did not converge")
        return real(matrix, lapack_driver=asked[-1], **options)
    monkeypatch.setattr(lc.scipy.linalg, "svd", gives_up)
    after = [run() for run in runs]
    assert asked == ["gesdd", "gesvd"] * (len(asked) // 2)
    assert callers == {"_factor_dense", "_dependent_rows", "minimum_norm", "_admissible_basis", "feasibility"}
    for old, new in zip(before[:4], after[:4]):
        assert new.certified and new.certificate["value_certified"] == pytest.approx(old.certificate["value_certified"], rel=1e-8)
        assert lc.method_failures(new.certificate, new.method) == [] and new.method["rows_skipped"] == old.method["rows_skipped"]
        kappa, bound = new.method["kappa"], old.method["kappa"]["perturbation_bound"]
        for key in ("sigma_max_upper", "sigma_min_lower"):
            assert abs(kappa[key] - old.method["kappa"][key]) <= bound, "the stated bound holds for either routine"
    for key in ("status", "rank", "nullity", "footing_modes"):
        assert after[4][key] == before[4][key]
    assert after[5] == before[5] == "work_nonpositive"


@pytest.mark.parametrize("second,kind", [(np.linalg.LinAlgError("no convergence"), "conditioning"), (MemoryError("no room"), "capacity")])
def test_second_routine_starts_alone_and_can_fail_too(second, kind, monkeypatch):
    """0.3.2: the arrays of the first attempt are gone when the second one starts, so one decomposition is held at a time, within
    the limit that let the first one start. A failure of the second is the refusal that a failure of the first used to be."""
    import weakref
    real, first, calls = lc.scipy.linalg.svd, [], []

    def breaks(matrix, **options):
        calls.append(options)
        if "lapack_driver" not in options:
            workspace = np.zeros(4)
            first.append(weakref.ref(workspace))
            raise np.linalg.LinAlgError("SVD did not converge")
        assert first[-1]() is None and options.pop("lapack_driver") == "gesvd" and options == calls[-2], "alone, and with the same options"
        if len(calls) == 2:
            return real(matrix, **options)
        raise second
    monkeypatch.setattr(lc.scipy.linalg, "svd", breaks)
    matrix = np.arange(6.0).reshape(2, 3)
    assert np.allclose(lc._svd(matrix, compute_uv=False), np.sqrt(np.linalg.eigvalsh(matrix @ matrix.T))[::-1])
    problem, arrays, result, fields = stored("vm_plate_shear", ct.CONTROL_ID)
    outcome = lc.check(problem, arrays, result, fields)
    assert outcome.certificate is None and (outcome.refusal["kind"], outcome.refusal["stage"]) == (kind, "kappa_bound") and len(calls) == 4
    ct.validate_refusal(outcome.refusal, problem, result)

    def no_room(matrix, **options):
        calls.append(options)
        raise MemoryError("no room")
    monkeypatch.setattr(lc.scipy.linalg, "svd", no_room)
    with pytest.raises(MemoryError):
        lc._svd(matrix)
    assert len(calls) == 5, "a lack of memory is no breakdown of the routine, and is not tried again"


@pytest.mark.parametrize("fault,kind", [(MemoryError("no room"), "capacity"), (FloatingPointError("overflow"), "conditioning"),
                                        (np.linalg.LinAlgError("no convergence"), "conditioning"), (ZeroDivisionError("0"), "conditioning")])
def test_breakdown_outside_the_factorisation_is_a_refusal(fault, kind, monkeypatch):
    def fails(*args, **kwargs):
        raise fault
    monkeypatch.setattr(lc, "UpperState", fails)
    problem, arrays, result, fields = stored("vm_plate_shear", ct.CONTROL_ID)
    outcome = lc.check(problem, arrays, result, fields)
    assert outcome.certificate is None and outcome.refusal["kind"] == kind and outcome.refusal["stage"] == "procedure"
    ct.validate_refusal(outcome.refusal, problem, result)
    with pytest.raises(lc.CapacityRefusal):
        lc.final_check(problem, arrays, result, fields)


@pytest.mark.parametrize("formulation", [ct.LOWER_ID, ct.CONTROL_ID, ct.JUMP_ID])
def test_a_certificate_reproduces_itself(formulation, monkeypatch):
    """ARPACK drew a random start vector, so two runs of one check gave two values of kappa. Every start is fixed now."""
    problem, arrays, result, fields = stored("vm_plate_shear", formulation)
    seen, real = [], lc.spla.eigsh

    def started(*args, **kwargs):
        assert kwargs.get("v0") is not None, "a run of ARPACK without a start vector"
        return real(*args, **kwargs)
    monkeypatch.setattr(lc.spla, "eigsh", started)
    for seed in (1, 2):
        np.random.seed(seed)
        np.random.standard_normal(seed * 7)
        outcome = certified(problem, arrays, result, fields, dense_entries_max=0)
        assert outcome.method["kappa"]["method"].startswith("eigen_normal")
        seen.append((lc.certificate_hash(outcome.certificate), lc.certificate_hash(outcome.method)))
    assert seen[0] == seen[1]


# ---------------------------------------------------------------------------------------------
# Amendment 6: the Lower's move bound and the Upper's defect, against the contract's own evaluation
# ---------------------------------------------------------------------------------------------

def contract_row_order(arrays, model):
    """Row of the contract's reduced system behind each row of the checker's."""
    interior = 3 * len(arrays["tets"]) + 9 * len(model.int_minus)
    out, position, start = list(range(interior)), interior, {}
    for row, kind in enumerate(model.facet_kind):
        start[row] = position
        position += {"free": 9, "traction": 9, "symmetry": 6}.get(kind, 0)
    for kind, count in (("free", 9), ("traction", 9), ("symmetry", 6)):
        for row in np.nonzero(model.facet_kind == kind)[0]:
            out += range(start[row], start[row] + count)
    return np.array(out, dtype=np.int64), position


RAY_LOWERS = [name for name in sorted(CASES) if (DATA / f"{ct.record_stem(name, ct.LOWER_ID)}.result.json").exists()
              and case_problem(name)[0]["queries"][0]["form"] != "support"]


@pytest.mark.parametrize("name", RAY_LOWERS)
def test_lower_measure_agrees_with_the_contract(name):
    """19.6.3 written twice: rows, sizes, both residuals, eta, load defect and consistency."""
    problem, arrays, result, fields = stored(name, ct.LOWER_ID)
    model = lc.Model(problem, arrays)
    query = lc.Query(model, problem["queries"][0])
    system = lc.LowerSystem(model, query)
    rows = ct.lower_rows(problem, arrays)
    order, position = contract_row_order(arrays, model)
    order = np.concatenate([order, np.arange(position, len(rows))])
    matrix = np.zeros((len(rows), system.n))
    for i, row in enumerate(rows):
        matrix[i, row["cols"]] = row["a"]
        matrix[i, 0] = row["lam"]
    assert np.abs(matrix[order] - system.matrix.toarray()).max() <= 1e-15 * np.abs(matrix).max()
    x = system.pack(result["value"], fields["sigma"])
    s_ref = lc._reference_stress(model, query, result["value"], fields["sigma"], system.resultants(x))
    assert s_ref == pytest.approx(ct.reference_stress(problem, arrays, result["value"], fields["sigma"]), rel=1e-14)
    zero, scale = lc.literal_zeros(system.enforced, system.rhs), system.scales(s_ref, result["value"])
    screen = lc.SkippedRows(system, zero)
    conditioning = lc.Conditioning(system.enforced, system.rhs, scale, zero, screen=screen)
    measure = lc.LowerMeasure(system, conditioning, s_ref)
    reduced = ct.reduced_lower_system(rows, system.n, scale)
    kept = ct.skipped_combinations(reduced)
    r, a, _ = ct.lower_eta(reduced, x)
    one = measure.first(x)
    assert one[0] == pytest.approx(np.linalg.norm((r + ct.tau_eq() * a) / reduced["top"][reduced["live"]]), rel=1e-6)
    assert one[1] == pytest.approx(ct.load_defect(problem, arrays, reduced, x, ct.first_opening(reduced, x)), rel=1e-6)
    exact = ct.exact_lower_rows(problem, arrays)
    opening = ct.second_opening(*ct.lower_eta_double_double(rows, exact, x))
    two = measure.second(x)
    assert two[0] == pytest.approx(ct.lower_eta_norm(reduced, opening), rel=1e-6, abs=1e-25)
    assert two[1] == pytest.approx(ct.load_defect(problem, arrays, reduced, x, opening), rel=1e-6, abs=1e-25)
    assert two[0] < 1e-3 * one[0], "the second evaluation is what the field leaves open, not the rounding of the test"
    if conditioning.dependent:
        assert screen.coefficient_error == pytest.approx(reduced["coefficient_error"], rel=1e-6)
        assert (screen.consistency is None) == (kept["consistency"] is None)


UPPER_RESULTS = [(name, form) for name in sorted(CASES) for form in (ct.CONTROL_ID, ct.JUMP_ID)
                 if (DATA / f"{ct.record_stem(name, form)}.result.json").exists()]


@pytest.mark.parametrize("name,formulation", UPPER_RESULTS)
def test_upper_defect_agrees_with_the_contract(name, formulation):
    """19.6.2 written twice: value, defect and speed ratio of a field that violates every kind of condition a little."""
    problem, arrays, result, fields = stored(name, formulation)
    key = "element_velocity" if formulation == ct.JUMP_ID else "velocity"
    rng = np.random.default_rng(8)
    velocity = fields[key] + 1e-7 * rng.normal(size=fields[key].shape)
    footing = fields["footing_velocity"] + 1e-7 * rng.normal(size=fields["footing_velocity"].shape)
    model = lc.Model(problem, arrays)
    query = lc.Query(model, problem["queries"][0])
    system = lc.UpperSystem(model, query, formulation)
    for v, plate in ((fields[key], fields["footing_velocity"]), (velocity, footing)):
        state = lc.UpperState(model, system, query, system.pack(v, plate))
        value, defect = ct.upper_defect(problem, arrays, v, plate)[:2]
        assert state.value == pytest.approx(value, rel=1e-12) and state.defect() == pytest.approx(defect, rel=1e-6)
        if formulation == ct.CONTROL_ID:
            assert state.speed_ratio() == pytest.approx(ct.speed_ratio(problem, arrays, v, plate), rel=1e-12)
    assert state.defect() > 1e-8, "the violation is priced at the cap"


def test_second_evaluation_certifies_what_rounding_would_refuse():
    """19.6.3: with a pressure of many k the first evaluation of the residual is all rounding and its move bound is above
    the limit. The second one, in double-double on the exact rows, shows a field in equilibrium."""
    problem, arrays = ct.build_case_problem(ct.parse_case_text(ct.SLIP_BLOCK_CASE)["vm_slip_block"], 0)
    routes = {}
    for pressure in (0.0, 1e4, 1e6):
        sigma = np.zeros((len(arrays["tets"]), 4, 6))
        sigma[..., :3], sigma[..., 3] = -pressure, 0.9
        doc, fields = offered("vm_slip_block", problem, arrays, ct.LOWER_ID,
                              {"sigma": sigma, "resultant": ct.fixture_resultant(problem, arrays, sigma)}, 0.9)
        outcome = lc.check(problem, arrays, doc, fields)
        if outcome.certified:
            ct.validate_certificate(outcome.certificate, problem, arrays, doc)
            ct.validate_method_report(outcome.method, outcome.certificate, problem, doc, fields, arrays)
            assert outcome.certificate["value_certified"] <= 1.0
            routes[pressure] = outcome.method["move_bound"]
        else:
            routes[pressure] = outcome.reasons or outcome.refusal["detail"]
    assert routes[0.0]["route"] == "double", routes
    chosen = [how for how in routes.values() if isinstance(how, dict) and how["route"] == "double_double"]
    assert chosen and all(how["eta"] < 1e-2 * how["eta_double"] for how in chosen), routes


# ---------------------------------------------------------------------------------------------
# After the review of version 0.3.0 (19.6.6): the prescribed motion of a support query, and the value of the candidate
# ---------------------------------------------------------------------------------------------

def upper_state(problem, arrays, formulation, fields):
    model = lc.Model(problem, arrays)
    query = lc.Query(model, problem["queries"][0])
    system = lc.UpperSystem(model, query, formulation)
    return lc.UpperState(model, system, query, system.pack(fields.get("element_velocity", fields.get("velocity")), fields["footing_velocity"]))


@UPPERS
def test_support_upper_is_charged_for_the_gap_to_the_prescribed_motion(formulation):
    """CK2B-1, the false certificate of 0.3.0: a soil and a plate that move together at V leave no gap between them, but the
    value bounds d^T R. Version 0.3.0 gave rho_defect = 2.6e-9 for every V here. The exact value is 1 for d = e_x."""
    problem, arrays = ct.support_shear()
    jump, limit = formulation == ct.JUMP_ID, T["TOL_FLOOR_MAX"]
    for motion in ((1.0, 0, 0), (0.999, 0, 0), (0.5, 0, 0), (0.001, 0, 0), (0, 0, 1.0), (-1.0, 0, 0)):
        fields = ct.shear_motion(arrays, motion + (0, 0, 0), jump)
        state, share = upper_state(problem, arrays, formulation, fields), math.hypot(*motion)
        gap = math.hypot(motion[0] - 1.0, motion[2])
        value, defect, _ = ct.upper_defect(problem, arrays, fields["element_velocity" if jump else "velocity"], fields["footing_velocity"])
        assert state.value == pytest.approx(share, rel=1e-12) == value and state.w1 == 0.0
        assert state.defect() == pytest.approx(defect, rel=1e-6) == pytest.approx(16.0 * T["TOL_STRESS_CAP"] * gap / share, rel=1e-6, abs=1e-8)
        assert state.defect() <= limit if gap == 0.0 else state.defect() > 1e6 * limit
        assert state.value * (1.0 + state.defect()) >= 1.0


@UPPERS
def test_support_defect_agrees_with_the_contract(formulation):
    """CK2B-2: 19.6.2 written twice for a support query, with translations and rotations of the plate, and with a field, a
    motion V and a prescribed motion d that have nothing to do with one another."""
    rng = np.random.default_rng(31)
    for direction in ((1.0, 0, 0, 0, 0, 0), (0, 0, 0, 0, 0, 1.0), (0.3, -0.2, 0.5, 0.4, 0.1, -0.6)):
        problem, arrays = ct.support_shear(direction)
        plate = np.array([direction])
        for noise, turn in ((0.0, 0.0), (1e-7, 0.0), (1e-2, 1.0)):
            velocity = arrays["nodes"][:, 1:2] * plate[:, :3] + noise * rng.normal(size=arrays["nodes"].shape)
            velocity += 1e-3 * arrays["nodes"][:, [1, 2, 0]]
            footing = plate + noise * rng.normal(size=(1, 6)) + turn * rng.normal(size=(1, 6))
            fields = moving(arrays, velocity, formulation, footing)
            state = upper_state(problem, arrays, formulation, fields)
            value, defect, terms = ct.upper_defect(problem, arrays, *[fields[key] for key in fields])
            assert state.value == pytest.approx(value, rel=1e-12) and state.defect() == pytest.approx(defect, rel=1e-6)
            cap = T["TOL_STRESS_CAP"] * ct.reference_stress(problem, arrays, value)
            assert 4.0 * cap * state.open_boundary() == pytest.approx(terms["boundary"], rel=1e-6)


# A second free tetrahedron beside the idle one of ct.support_shear, strained at a rate that gives some value.
def locked_press():
    """The cube of ct.support_shear between four rollers and pressed down by its plate: the soil keeps its volume, so no
    mechanism has V = d = -e_y and no finite value bounds d^T R from above. Two free tetrahedra stand beside it."""
    problem, arrays = ct.support_shear((0, -1.0, 0, 0, 0, 0), idle=True)
    sets = problem["boundary_sets"]
    apart = arrays["facets"][:, 0] == len(arrays["tets"]) - 1
    for item in sets:
        if item["name"] in ("x0", "x1", "z0", "z1"):
            item["kind"] = "symmetry"
    arrays["t0"][:] = 0.0
    sets.append({"name": "idle", "kind": "free"})
    arrays["facet_set"][apart] = len(sets) - 1
    own = arrays["tets"][-1]
    arrays["tets"] = np.vstack([arrays["tets"], len(arrays["nodes"]) + np.arange(10)])
    arrays["nodes"] = np.vstack([arrays["nodes"], arrays["nodes"][own] + np.array([2.0, 0, 0])])
    arrays["element_region"] = np.append(arrays["element_region"], arrays["element_region"][-1:])
    arrays["facets"] = np.vstack([arrays["facets"], [[len(arrays["tets"]) - 1, f] for f in range(4)]])
    arrays["facet_set"] = np.append(arrays["facet_set"], [len(sets) - 1] * 4)
    for key in ("t0", "t1"):
        arrays[key] = np.concatenate([arrays[key], np.zeros((4, 3, 3))])
    for key in ("tets", "facets", "facet_set", "element_region"):
        arrays[key] = arrays[key].astype("<i8")
    ct.validate_problem(ct.rehashed_problem(problem, arrays) or problem, arrays)
    return problem, arrays


SLANTED = np.array([0.6, 0.7, 0.3])


@UPPERS
@pytest.mark.parametrize("speed", [1e6, 1e10, 1e16, 1e18, 1e20])
def test_fast_idle_body_hides_no_plate_that_misses_its_prescribed_motion(formulation, speed):
    """CK2B-1 from end to end. The rows V = d hold up to a rounding of the largest velocity, so one free body at 1e20 made
    them hold for any V: 0.3.0 certified this cube, of exact value 1, at 0.5 and at 0.001. At lower speeds the projection
    replaced the motion and the certificate was about another field (C2-4)."""
    problem, arrays = ct.support_shear(idle=True)
    jump = formulation == ct.JUMP_ID
    for motion in ((0.5, 0, 0), (0.001, 0, 0), (0, 0, 0.5)):
        fields = ct.shear_motion(arrays, motion + (0, 0, 0), jump, speed * SLANTED)
        doc, fields = offered("vm_plate_shear", problem, arrays, formulation, fields)
        assert doc["value"] == pytest.approx(math.hypot(*motion), rel=1e-12)
        outcome = lc.check(problem, arrays, doc, fields)
        assert not outcome.certified and outcome.reasons[0] in ("projection_move_too_large", "equality_ill_conditioned")
        with np.errstate(all="ignore"):
            assert lc.final_check(problem, arrays, doc, fields).passed is False
        record, _ = lc.feasibility(problem, arrays, doc, fields)
        ct.validate_feasibility(record, problem)
        assert record["status"] == "inconclusive"
    if speed <= 1e6:
        fields = ct.shear_motion(arrays, (1.0, 0, 0, 0, 0, 0), jump, 1e-3 * speed * SLANTED)
        good = certified(problem, arrays, *offered("vm_plate_shear", problem, arrays, formulation, fields))
        assert good.certificate["value_certified"] == pytest.approx(1.0, rel=1e-9), "the idle body itself is no fault"


@UPPERS
def test_locked_direction_has_no_finite_upper(formulation):
    """CK2B-1 in a direction in which the plate cannot move. The cube is at rest, one free body flies at 1e20, another one
    deforms and gives the value."""
    problem, arrays = locked_press()
    velocity, tets = np.zeros_like(arrays["nodes"]), arrays["tets"]
    velocity[tets[-2]] = 1e20 * SLANTED
    velocity[tets[-1]] = arrays["nodes"][tets[-1]] * np.array([1.0, 0, -1.0])
    doc, fields = offered("vm_plate_shear", problem, arrays, formulation, moving(arrays, velocity, formulation, np.zeros((1, 6))))
    assert 0.1 < doc["value"] < 1.0
    estimate(problem, arrays, doc, fields, "equality_ill_conditioned")
    refused_final(problem, arrays, doc, fields, "equality_ill_conditioned")
    record, _ = lc.feasibility(problem, arrays, doc, fields)
    ct.validate_feasibility(record, problem)
    assert record["status"] != "formulation_feasible" and not lc.gate_admissible(record)


def test_move_of_the_plate_is_measured_against_the_prescribed_motion():
    """C2-4 (17.1): translations over d*, rotations times L_ref over d*, d* the largest prescribed velocity."""
    problem, arrays = ct.support_shear((0.3, 0, 0, 0, 0.4, 0))
    model = lc.Model(problem, arrays)
    query = lc.Query(model, problem["queries"][0])
    system = lc.UpperSystem(model, query, ct.CONTROL_ID)
    reach = 0.4 * ct.reference_length(arrays)
    assert query.motion == pytest.approx(reach) and reach > 0.3
    start = system.pack(np.full_like(arrays["nodes"], 1e9), np.zeros((1, 6)))
    for component, size in ((0, 1.0 / reach), (4, ct.reference_length(arrays) / reach)):
        x = start.copy()
        x[system.nv + component] = 2e-3
        assert system.move(x, start, system.scales(start)) == pytest.approx(2e-3 * size, rel=1e-12)
    problem, arrays = case_problem("vm_plate_shear")
    model = lc.Model(problem, arrays)
    ray = lc.UpperSystem(model, lc.Query(model, problem["queries"][0]), ct.CONTROL_ID)
    x = start.copy()
    x[ray.nv] = 2e-3
    assert ray.move(x, start, ray.scales(start)) == pytest.approx(2e-12, rel=1e-12), "a ray query prescribes no motion"


@UPPERS
def test_certified_value_is_that_of_the_submitted_upper(formulation):
    """C2-4 for a ray query, whose plate has no prescribed motion: the base slips by as much as the plate moves, which is a
    rounding beside the idle body, and the projection put the slip right. The bound was true, about another field."""
    problem, arrays = ct.support_shear(idle=True)
    arrays["t0"], arrays["t1"] = arrays["t1"], arrays["t0"]
    problem["queries"][0] = case_problem("vm_plate_shear")[0]["queries"][0]
    ct.rehashed_problem(problem, arrays)
    fields = ct.shear_motion(arrays, (1.0, 0, 0, 0, 0, 0), formulation == ct.JUMP_ID, 1e10 * SLANTED)
    name = "element_velocity" if formulation == ct.JUMP_ID else "velocity"
    part = fields[name][:-1] if formulation == ct.JUMP_ID else fields[name][:-10]
    part[...] += np.array([1.0, 0, 0])
    fields["footing_velocity"][0, 0] = 2.0
    doc, fields = offered("vm_plate_shear", problem, arrays, formulation, fields)
    assert doc["value"] == pytest.approx(0.5)
    checks = estimate(problem, arrays, doc, fields, "projection_move_too_large").certificate["checks"]
    assert checks["projection_move"] < 1e-9 and checks["repair_mu"] == 0.0 and checks["rho_defect"] <= T["TOL_FLOOR_MAX"], checks


def test_value_that_only_a_large_repair_field_explains_is_an_estimate():
    """C2-4 (17.7): a repair_mu of 1e-9 with an interior field of enormous dissipation, which hardly lies inside its cone,
    moves the value by more than a repair of that size may."""
    problem, arrays, _, fields = stored("dp_uniaxial_tension", ct.CONTROL_ID)
    velocity = fields["velocity"].copy()
    mutation = [e for e in ct.NEGATIVE if e["id"] == "dissipation_charge_as_repair"][0]["mutation"]
    velocity[mutation["node"], mutation["component"]] += mutation["amount"]
    slope = 3.0 * math.sqrt(2.0) * problem["regions"][0]["alpha"]           # the cone: tr d >= slope |dev d|
    codes = {}
    for inside in (1.0, 1e-3, 3e-6):
        # v = 1e6 (1e-3 x, y, -b z) does little work on the loaded face. b puts tr d a share ``inside`` above the cone.
        low, high = -1.0, 1.0
        for _ in range(200):
            b = 0.5 * (low + high)
            trace = 1.001 - b
            deviator = math.sqrt(1e-6 + 1.0 + b * b - trace ** 2 / 3.0)
            low, high = (b, high) if trace > (1.0 + inside) * slope * deviator else (low, b)
        inner = {"interior_velocity": 1e6 * arrays["nodes"] * np.array([1e-3, 1.0, -b]), "interior_footing_velocity": NO_FOOTING}
        doc, more = upper_result("dp_uniaxial_tension", problem, arrays, velocity, NO_FOOTING, ct.CONTROL_ID, **inner)
        outcome = lc.check(problem, arrays, doc, more)
        checks, change = outcome.certificate["checks"], outcome.report["value_change"]
        explained = T["TOL_VALUE_MATCH"] + 100.0 * (checks["projection_move"] + checks["repair_mu"])
        assert 0.0 < checks["repair_mu"] < 1e-8 and outcome.certified == (change <= explained)
        codes[inside] = "certified" if outcome.certified else outcome.reasons
    assert codes[1.0] == "certified" and codes[3e-6] == ["repair_too_large"], codes


def test_certified_value_is_that_of_the_submitted_lower():
    """C2-4 for a Lower of a support query: under a pressure of 1e3 k, free in this closed body, a stress error that moves
    d^T R by 2e-4 is a move of 1e-7. The certified number belonged to another field."""
    problem, arrays = ct.build_case_problem(ct.parse_case_text(ct.SLIP_BLOCK_CASE)["vm_slip_block"], 0)
    problem["queries"][0] = {"id": "q", "form": "support", "restrained": [], "direction": [[1.0, 0, 0, 0, 0, 0]]}
    ct.rehashed_problem(problem, arrays)
    model = lc.Model(problem, arrays)
    system = lc.LowerSystem(model, lc.Query(model, problem["queries"][0]))
    for error in (0.0, 2e-4):
        sigma = np.zeros((len(arrays["tets"]), 4, 6))
        sigma[..., :3], sigma[..., 3] = -1e3, 0.9 + error * (arrays["nodes"][arrays["tets"][:, :4], 1] > 2.5)
        doc, fields = offered("vm_slip_block", problem, arrays, ct.LOWER_ID,
                              {"sigma": sigma, "resultant": ct.fixture_resultant(problem, arrays, sigma)}, system.value(system.pack(None, sigma)))
        if error == 0.0:
            assert certified(problem, arrays, doc, fields).certificate["value_certified"] == pytest.approx(0.9, rel=1e-9)
        else:
            outcome = estimate(problem, arrays, doc, fields, "projection_move_too_large")
            assert outcome.certificate["checks"]["projection_move"] < 0.2 * T["TOL_PROJECTION_MOVE"] and outcome.report["value_change"] > 1e-4


def test_both_readers_hold_the_value_against_the_candidate():
    """17.7: the certificate shows both values, so a gate reads the rule again."""
    for formulation in (ct.LOWER_ID, ct.CONTROL_ID):
        outcome = certified(*stored("vm_plate_shear", formulation))
        value = outcome.certificate["value_certified"]
        for change, extra, good in ((9e-7, {}, True), (3e-6, {}, False), (-3e-6, {}, False), (3e-6, dict(projection_move=1e-7), True),
                                    (3e-6, dict(repair_mu=1e-7), True), (3e-4, dict(projection_move=1e-6, repair_mu=1e-6), False)):
            if formulation == ct.LOWER_ID and "repair_mu" not in extra:
                extra = dict(extra, repair_mu=0.0)
            bent, report = edited(outcome.certificate, outcome.method, value_candidate=value / (1.0 + change), **extra)
            if formulation == ct.LOWER_ID:
                bent["checks"]["rho_defect"] = max(bent["checks"]["move_bound"] * max(1.0, 1.0 / (1.0 + change)), bent["checks"]["load_defect"])
                bent["floor"] = lc.relative_floor(bent["checks"]) * abs(value)
                bent, report = edited(bent, report)
            assert (lc.certified_check_failures(bent, "ray") == ([] if good else ["value_candidate"])), (change, extra)
            assert lc.certified_check_failures(bent, "ray") == ct.certified_check_failures(bent, "ray")
            move, repair = bent["checks"]["projection_move"], bent["checks"]["repair_mu"]
            assert lc.value_explained(1.0, 1.0 + change, move, repair) == ct.value_is_explained(1.0, 1.0 + change, move, repair) == good
    assert lc.VALUE_CHANGE_FACTOR == ct.VALUE_CHANGE_FACTOR


def test_pair_that_only_a_wide_floor_orders_is_not_comparable():
    """C2-2: a stretched floor above TOL_FLOOR_MAX of its value orders nothing. In 0.3.0 the pair below, a Lower above an
    Upper, was ``order_within_floor`` and an exact case read it as gap 0."""
    low = certified(*stored("vm_plate_shear", ct.LOWER_ID))
    high = certified(*stored("vm_plate_shear", ct.CONTROL_ID))
    lower, upper, lower_method, upper_method = low.certificate, high.certificate, low.method, high.method
    above, above_method = rebound(lower, lower_method, value_certified=upper["value_certified"] * (1.0 + 5e-7))
    room = T["TOL_FLOOR_MAX"] / (above["floor"] / above["value_certified"])
    reach = T["TOL_FLOOR_MAX"] / (upper["floor"] / upper["value_certified"])
    s_ref = T["TOL_STRESS_CAP"] * upper["checks"]["reference_stress"]
    for speed, stress, status in ((1.0, 1.0, "contradiction"), (0.99 * room, 1.0, "order_within_floor"), (1.01 * room, 1.0, "not_comparable"),
                                  (1e6 * room, 1.0, "not_comparable"), (1.0, 0.99 * reach, "order_within_floor"),
                                  (1.0, 1.01 * reach, "not_comparable")):
        fast = edited(upper, upper_method, speed_ratio=speed * T["TOL_SPEED_CAP"])
        tall = edited(above, above_method, reference_stress=stress * s_ref)
        record = lc.bracket(tall[0], fast[0], tall[1], fast[1])
        ct.validate_bracket(record, tall[0], fast[0], tall[1], fast[1])
        assert record["status"] == status == ct.bracket_status(tall[0], fast[0]) and record["gap"] is None, (speed, stress)
    record = lc.bracket(lower, edited(upper, upper_method, speed_ratio=1e9)[0], lower_method, edited(upper, upper_method, speed_ratio=1e9)[1])
    assert (record["status"] == "bracket") == (lower["value_certified"] <= upper["value_certified"])


def test_method_report_shows_that_its_perturbation_and_coefficient_errors_are_small():
    """C2-3 (15.9): in 0.3.0 a report could state a perturbation larger than the singular value it proves, and coefficient
    errors beyond the condition of 19.6.3, and open a gate."""
    outcome = certified(*stored("vm_plate_shear", ct.LOWER_ID), dense_entries_max=0)
    problem, arrays, result, fields = stored("vm_plate_shear", ct.LOWER_ID)
    for name in ("dense_svd", "eigen_normal_rows"):
        method, kappa = copy.deepcopy(outcome.method), outcome.method["kappa"]
        assert kappa["method"].startswith("eigen_normal")
        limit = kappa["sigma_min_lower"] ** 2
        if name == "dense_svd":
            dense = certified(problem, arrays, result, fields)
            method, limit = copy.deepcopy(dense.method), dense.method["kappa"]["sigma_min_lower"]
        certificate = (dense if name == "dense_svd" else outcome).certificate
        for share, good in ((0.5, True), (1.0, False), (2.0, False), (1e6, False)):
            method["kappa"]["perturbation_bound"] = share * limit
            assert lc.method_failures(certificate, method, fields) == ([] if good else ["method_kappa_not_proved"]), (name, share)
            assert ct.gate_admissible(certificate, "ray", method, result_arrays=fields) == good
    s, certificate, method = ct.skipped_lower_case()
    kappa, shown = method["kappa"]["kappa_upper"], method["dependent_rows"]["consistency"]
    threshold = T["TOL_RANK"] * method["kappa"]["sigma_max_upper"]
    for share, good in ((0.99, True), (1.01, False), (1e6, False)):
        shown.update(coefficient_error=share / (4.0 * kappa), stress=min(shown["stress"], threshold))
        assert ("method_consistency" in lc.method_failures(certificate, method)) == (not good), share
        assert ct.gate_admissible(certificate, method=method) == good
    # A Lower that misses the condition is an estimate, and its report may say so.
    certificate = dict(certificate, classification="estimate", reasons=["equality_ill_conditioned"], value_certified=None, floor=None)
    method["certificate_sha256"] = lc.certificate_hash(certificate)
    assert lc.method_failures(certificate, method) == []


def test_eigenvalue_route_keeps_its_residual_below_what_is_left(monkeypatch):
    """C2-3: a shift counts only when it exceeds twice the residual, so that perturbation_bound < sigma_min_lower^2. The first
    shift is 0.9 of the first estimate; 0.3.0 took one that left less than its own error."""
    system = near_dependent_block(0.0)
    plain = lc.Conditioning(*system, dense_entries_max=0)
    estimate_of_square = plain.sigma_min_lower ** 2 / 0.9
    for share, proved in ((0.3, True), (0.4, True), (0.5, False), (0.8, False)):
        monkeypatch.setattr(lc.FrontalLDL, "residual", lambda self, target=0.0, size=share * estimate_of_square / lc.RESIDUAL_SAFETY: size)
        made = lc.Conditioning(*system, dense_entries_max=0)
        assert (made.kappa is not None) == proved and (not proved or made.perturbation < made.sigma_min_lower ** 2), share
        assert proved or made.refusal["stage"] == "kappa_bound"


def crowded_rows(ratio, crowd):
    """``crowd`` equal singular values at ``ratio`` times sqrt(low), the shift of the rank count, and one exact zero."""
    import scipy.sparse as sp

    def build(small, count):
        blocks = [sp.csr_matrix(np.array([[1.0, 1.0, 0.0], [1.0, 1.0, small]]))] * count
        return sp.block_diag(blocks + [sp.csr_matrix(np.array([[1.0, 2.0], [2.0, 4.0]]))]).tocsr()
    one = build(0.0, 1).toarray()
    top = np.linalg.norm(one / np.abs(one).max(axis=1)[:, None], 2)
    made = build(ratio * 1e-6 * top * math.sqrt(2.0), crowd)
    made = made[np.random.default_rng(5).permutation(made.shape[0])]
    return made, np.zeros(made.shape[0]), np.ones(made.shape[1]), np.zeros(made.shape[1], dtype=bool)


@pytest.mark.parametrize("ratio,crowd", [(1.5, 2000), (2.0, 3000), (3.0, 500)])
def test_null_space_iteration_goes_on_through_a_crowded_spectrum(ratio, crowd):
    """C2-5: thousands of singular values just above the shift hide one zero from a random start, and the first steps gain
    less than a tenth. Version 0.3.0 took that for the sign of a counted value that is no zero, and refused the first two."""
    system = crowded_rows(ratio, crowd)
    made = lc.Conditioning(*system, dense_entries_max=0, block_entries_max=0)
    assert made.kappa is not None and made.dependent == 1 and "subspace iteration" in made.null_route and made.grey is None
    exact = 1.0 / (ratio * 1e-6)                                    # sigma_max / sigma_min of the kept rows
    assert 0.9 * exact <= made.kappa <= 4.0 * exact
    assert made.proofs[0]["residual_bound"] <= T["TOL_RANK"] * made.sigma_max_upper


def test_null_space_iteration_stops_on_a_proof_that_it_cannot_succeed(monkeypatch):
    """C2-5: a counted singular value between the rank threshold and the shift is no zero, however long the iteration runs.
    The refusal names it, and comes long before the cap."""
    system = crowded_rows(0.5, 3)
    used, real = [], lc.FrontalLDL.solve
    monkeypatch.setattr(lc.FrontalLDL, "solve", lambda self, rhs: used.append(1) or real(self, rhs))
    made = lc.Conditioning(*system, dense_entries_max=0, block_entries_max=0)
    quick = len(used)
    values = np.linalg.svd(made.a_hat.toarray(), compute_uv=False)
    between = values[(values > 1e-9 * values[0]) & (values < 1e-6 * values[0])]
    assert made.kappa is None and made.refusal["stage"] == "dependent_rows" and len(between) == 3
    assert made.grey == pytest.approx(between[0], rel=1e-3) and f"a singular value of {made.grey:.3e} lies above" in made.refusal["detail"]
    monkeypatch.setattr(lc.Conditioning, "_nothing_to_gain", lambda self, *args: False)
    used.clear()
    slow = lc.Conditioning(*system, dense_entries_max=0, block_entries_max=0)
    assert slow.refusal["stage"] == "dependent_rows" and slow.grey is None and "a singular value of" not in slow.refusal["detail"]
    assert len(used) > quick + lc.NULL_STEPS_MAX - 10


@UPPERS
def test_weight_of_a_rotation_does_not_depend_on_the_unit_of_length(formulation):
    """CK2B-3: a reference point one rounding off a node of the plate gives lever arms that are rounding only. The rule
    weighs a rotation by 1 / L_ref, in the checker and in the contract, so a body of any size drops the same coefficients."""
    dropped = {}
    for side in (0.01, 1.0, 100.0):
        problem, arrays = case_problem("vm_plate_shear")
        problem, arrays = copy.deepcopy(problem), {key: item.copy() for key, item in arrays.items()}
        arrays["nodes"] *= side
        problem["length_scale"] = side
        problem["footings"][0]["x_ref"] = [float(np.nextafter(side, 0.0)), side, float(np.nextafter(side, 0.0))]
        ct.rehashed_problem(problem, arrays)
        ct.validate_problem(problem, arrays)
        model = lc.Model(problem, arrays)
        system = lc.UpperSystem(model, lc.Query(model, problem["queries"][0]), formulation)
        weight = np.ones(system.n)
        weight[system.nv:].reshape(-1, 6)[:, 3:] = 1.0 / ct.reference_length(arrays)
        counts = [0, 0]
        for row in range(system.matrix.shape[0]):
            part = slice(*system.matrix.indptr[row: row + 2])
            data, cols = system.matrix.data[part], system.matrix.indices[part]
            drop = ct.rounding_only(data, weight[cols])
            kept = dict(zip(system.enforced[row].indices, system.enforced[row].data))
            assert kept == {c: v for c, v, gone in zip(cols, data, drop) if not gone and v != 0.0}, (side, row)
            counts[0] += int(np.sum(drop & (data != 0.0)))
            counts[1] += int(np.sum(ct.rounding_only(data) & (data != 0.0)))
        dropped[side] = counts
    assert dropped[0.01][0] == dropped[1.0][0] == dropped[100.0][0] > 0, dropped
    assert dropped[100.0][1] < dropped[1.0][1], "the unweighted rule depends on the unit"


# ---------------------------------------------------------------------------------------------
# After the review of version 0.3.0: the rules of the Lower that a mutant survived (R1, R2, R3)
# ---------------------------------------------------------------------------------------------

def every_row(lean=0.0, skew=None):
    """A body with every kind of Lower row, a body force, tractions and a plate with moments; ``lean`` takes one roller off
    its plane and ``skew`` gives the body coordinates without a zero."""
    problem, arrays = ct.build_case_problem(ct.parse_case_text(ct.EVERY_ROW_CASE)["am6_every_row"], 0)
    problem, arrays = copy.deepcopy(problem), {key: item.copy() for key, item in arrays.items()}
    nodes, tets = arrays["nodes"], arrays["tets"]
    nodes[:, 0] += lean * nodes[:, 1] * nodes[:, 2] * (2.0 - nodes[:, 0])
    if skew is not None:
        problem, arrays = ct.skewed(problem, arrays, skew)
        nodes, tets = arrays["nodes"], arrays["tets"]
    for edge, (a, b) in enumerate(ct.EDGES):
        nodes[tets[:, 4 + edge]] = 0.5 * (nodes[tets[:, a]] + nodes[tets[:, b]])
    ct.rehashed_problem(problem, arrays)
    return problem, arrays


class BothLowers:
    """One Lower system by the checker and by the contract, the rows of the second in the order of the first."""

    def __init__(self, problem, arrays, s_ref, value):
        self.problem, self.arrays = problem, arrays
        self.model = lc.Model(problem, arrays)
        self.query = lc.Query(self.model, problem["queries"][0])
        self.system = lc.LowerSystem(self.model, self.query)
        self.rows = ct.lower_rows(problem, arrays)
        order, position = contract_row_order(arrays, self.model)
        self.order = np.concatenate([order, np.arange(position, len(self.rows))])
        self.scale, self.s_ref = self.system.scales(s_ref, value), s_ref
        self.reduced = ct.reduced_lower_system(self.rows, self.system.n, self.scale)
        self.zero = lc.literal_zeros(self.system.enforced, self.system.rhs)
        self.screen = lc.SkippedRows(self.system, self.zero)

    def conditioning(self, **options):
        return lc.Conditioning(self.system.enforced, self.system.rhs, self.scale, self.zero, screen=self.screen, **options)


SKEW = [[1.0, 0.3, 0.1], [-0.2, 0.9, 0.4], [0.05, -0.3, 1.0]]


def test_double_double_residual_is_that_of_the_exact_rows():
    """R1: the second evaluation against rational arithmetic, row by row, for doubles in no equilibrium at all. A route that
    stopped measuring one kind of row passed every test, because every test used fields that satisfy it."""
    from fractions import Fraction
    problem, arrays = every_row(skew=SKEW)
    both = BothLowers(problem, arrays, 1.0, 1.0)
    system = both.system
    assert np.any(both.model.b1) and np.any(both.model.t1) and np.any(both.model.t0) and np.any(both.model.b0)
    kinds = np.array([row["kind"] for row in both.rows])[both.order]
    free = both.system.free_components % 6
    resultant = np.nonzero(system.kinds == "resultant")[0]
    kinds[resultant] = np.where(free < 3, "force", "moment")
    assert set(kinds) == {"equilibrium", "continuity", "free", "traction", "symmetry", "force", "moment"}
    rational = ct.rational_lower_rows(problem, arrays)
    for seed, value in ((1, 0.7), (2, -40.0)):
        x = np.random.default_rng(seed).normal(size=system.n)
        x[0] = value
        exact = ct.exact_row_errors(both.rows, rational, x)
        exact = [exact[i] for i in both.order]
        computed, allowance = system.double_double(x), system.allowance(x)
        assert np.all(np.abs(np.array([float(e) for e in exact])) < allowance)
        for e, r, a in zip(exact, computed, allowance):
            assert abs(Fraction(e) - Fraction(float(r))) <= Fraction(4.0 * lc.UNIT_ROUNDOFF * abs(r) + 256.0 * lc.UNIT_ROUNDOFF ** 2 * a)
        for kind in set(kinds):
            assert np.abs(computed[kinds == kind]).min() > 1e-6, f"{kind}: every row is far from zero here"
        measure = lc.LowerMeasure(system, both.conditioning(), 1.0)
        opening = 1.001 * np.abs(computed) + 256.0 * lc.UNIT_ROUNDOFF ** 2 * allowance
        true = np.array([float(abs(e)) for e in exact])[measure.conditioning.rows] / measure.conditioning.row_max
        assert measure.second(x)[0] >= np.linalg.norm(true)
        assert measure.second(x)[1] == pytest.approx(ct.load_defect(problem, arrays, both.reduced, x, opening[np.argsort(both.order)]), rel=1e-9)


def slip_block_measure(pressure, shear=0.9):
    """The closed block, whose uniform pressure costs nothing: field, system and measure at the scales of the field."""
    problem, arrays = ct.build_case_problem(ct.parse_case_text(ct.SLIP_BLOCK_CASE)["vm_slip_block"], 0)
    sigma = np.zeros((len(arrays["tets"]), 4, 6))
    sigma[..., :3], sigma[..., 3] = -pressure, shear
    both = BothLowers(problem, arrays, max(1.0, pressure), shear)
    x = both.system.pack(shear, sigma)
    return both, x, lc.LowerMeasure(both.system, both.conditioning(), both.s_ref)


def test_first_evaluation_above_the_limit_calls_the_second_on_the_projected_field():
    """R1: ``choose`` switches by itself; the switch in ``final`` hid its loss."""
    limit = T["TOL_FLOOR_MAX"]
    for pressure, route in ((0.0, "double"), (1e7, "double_double")):
        both, x, measure = slip_block_measure(pressure)
        first, second = measure.first(x), measure.second(x)
        assert (measure._largest(first) > limit) == (route == "double_double") and measure._largest(second) < limit
        same = measure.choose(x)
        assert np.array_equal(same, x) and measure.route == route and measure.steps == 0 and measure.decided[:2] == first[:2]
        assert (measure.eta, measure.load_defect) == (first if route == "double" else second)[:2]


def test_first_evaluation_above_the_limit_calls_the_second_on_the_final_field():
    """R1: a repair can take a field above the limit whose projection was below it. ``final`` then switches."""
    limit = T["TOL_FLOOR_MAX"]
    both, quiet, measure = slip_block_measure(0.0)
    measure.choose(quiet)
    assert measure.route == "double"
    loud = slip_block_measure(1e8)[1]
    first, second = measure.first(loud), measure.second(loud)
    assert measure._largest(first) > limit > measure._largest(second)
    measure.final(loud)
    assert measure.route == "double_double" and (measure.eta, measure.load_defect) == second[:2] and measure.decided[:2] == first[:2]
    assert measure.report()["route"] == "double_double" and measure.report()["eta_double"] == first[0]
    measure.final(quiet)
    assert measure.route == "double_double" and measure.eta == measure.second(quiet)[0], "no way back"


def test_correction_of_a_field_stops_when_a_step_does_not_help(monkeypatch):
    """R1 (19.6.3): at most three corrections by the double-double residual, each only if it lowers the larger number."""
    limit = T["TOL_FLOOR_MAX"]
    both, x, measure = slip_block_measure(1e5)
    off = x.copy()
    off[1:] += 1e-2 * np.random.default_rng(3).normal(size=len(x) - 1)
    off[both.zero] = 0.0
    assert measure._largest(measure.second(off)) > limit
    good = measure.choose(off)
    assert 1 <= measure.steps <= lc.CORRECTIONS_MAX and measure._largest(measure.second(good)) <= limit
    assert np.max(np.abs(good - off) / both.scale) <= T["TOL_PROJECTION_MOVE"]
    real = lc._correction
    for factor, steps in ((0.0, 0), (-1.0, 0), (0.5, lc.CORRECTIONS_MAX)):
        monkeypatch.setattr(lc, "_correction", lambda item, residual, factor=factor: factor * real(item, residual))
        _, _, measure = slip_block_measure(1e5)
        got = measure.choose(off)
        assert measure.steps == steps and (steps or np.array_equal(got, off)), factor
        assert (measure.eta, measure.load_defect) == measure.second(got)[:2] and measure._largest(measure.second(got)) > limit


def squeezed_lower(gap):
    problem, arrays, _, _, x = ct.squeezed_tension(gap)
    return problem, arrays, *offered("vm_uniaxial_tension", problem, arrays, ct.LOWER_ID,
                                     {"sigma": x[1:].reshape(-1, 4, 6), "resultant": NO_FOOTING}, x[0])


def test_coefficient_condition_is_a_condition_of_its_own():
    """R2 (19.6.3): on flat elements the coefficient errors reach 1 / (4 kappa_eq) while every other number is small."""
    from types import SimpleNamespace
    for gap, code in ((1e-6, None), (1e-7, "equality_ill_conditioned")):
        case = squeezed_lower(gap)
        if code is None:
            outcome = certified(*case)
        else:
            outcome = estimate(*case, code)
        checks, shown = outcome.certificate["checks"], outcome.method["dependent_rows"]["consistency"]
        assert max(checks["move_bound"], checks["load_defect"]) < 1e-2 * T["TOL_FLOOR_MAX"] and checks["kappa_eq"] < T["TOL_KAPPA_CAP"]
        assert (4.0 * checks["kappa_eq"] * shown["coefficient_error"] > 1.0) == (code is not None)
        if code:
            assert outcome.report.get("s_ref") and checks["rho_defect"] is not None, "the last condition of step 6"
    for kappa, error, load, good in ((1e4, 2.4e-5, 0.0, True), (1e4, 2.6e-5, 0.0, False), (1e4, 0.0, 2.6e-5, False), (1e4, 1.3e-5, 1.3e-5, False)):
        item = SimpleNamespace(conditioning=SimpleNamespace(kappa=kappa, screen=SimpleNamespace(coefficient_error=error, skipped_load=load)))
        assert lc.LowerMeasure.rank_is_exact_enough(item) is good


def pressed_block(pressure, below):
    """The closed block at a shear whose yield function is ``below`` S_ref under zero, as a result."""
    problem, arrays = ct.build_case_problem(ct.parse_case_text(ct.SLIP_BLOCK_CASE)["vm_slip_block"], 0)
    sigma = np.zeros((len(arrays["tets"]), 4, 6))
    sigma[..., :3], sigma[..., 3] = -pressure, 1.0 - below * pressure
    return problem, arrays, sigma


def test_clearance_to_yield_holds_twice_the_move_bound():
    """R2: a field farther than TOL_CONE_MARGIN from yield and nearer than twice what it may still have to move."""
    pressure = 30.0
    problem, arrays, sigma = pressed_block(pressure, 1e-5)
    fields = {"sigma": sigma, "resultant": ct.fixture_resultant(problem, arrays, sigma)}
    checks = certified(problem, arrays, *offered("vm_slip_block", problem, arrays, ct.LOWER_ID, fields, float(sigma[0, 0, 3]))).certificate["checks"]
    eps, margin = checks["move_bound"], T["TOL_CONE_MARGIN"]
    assert eps > 20.0 * margin
    for share, passes in ((2.2, True), (1.5, False), (0.5, False)):
        problem, arrays, sigma = pressed_block(pressure, margin + share * eps)
        fields = {"sigma": sigma, "resultant": ct.fixture_resultant(problem, arrays, sigma)}
        doc, fields = offered("vm_slip_block", problem, arrays, ct.LOWER_ID, fields, float(sigma[0, 0, 3]))
        if passes:
            passes_final(problem, arrays, doc, fields)
        else:
            shown = refused_final(problem, arrays, doc, fields, "cone_violation_too_large").certificate["checks"]
            assert -(margin + 2.0 * shown["move_bound"]) < shown["rho_cone"] < -margin
            # The procedure repairs it to the clearance instead.
            repaired = certified(problem, arrays, doc, fields).certificate["checks"]
            assert repaired["repair_mu"] > 0.0 and repaired["rho_cone"] <= -(margin + 2.0 * repaired["move_bound"])


def test_record_shows_the_clearance_of_its_own_move_bound():
    """R2: the same condition read back from the certificate, by both readers."""
    outcome = certified(*stored("vm_plate_shear", ct.LOWER_ID))
    margin = T["TOL_CONE_MARGIN"]
    for eps, cone, good in ((1e-9, -(margin + 2.1e-9), True), (1e-9, -(margin + 1.5e-9), False), (1e-9, -2.0 * margin, False), (1e-9, 1e-9, False)):
        bent, report = edited(outcome.certificate, outcome.method, move_bound=eps, rho_cone=cone)
        bent["checks"]["rho_defect"] = max(eps * max(1.0, bent["value_candidate"] / bent["value_certified"]), bent["checks"]["load_defect"])
        bent["floor"] = lc.relative_floor(bent["checks"]) * abs(bent["value_certified"])
        assert lc.certified_check_failures(bent, "ray") == ct.certified_check_failures(bent, "ray") == ([] if good else ["rho_cone"])


def test_interior_field_lies_twice_the_target_inside():
    """R2 (17.3 step 5): the blend aims at m = 2 (margin + 2 eps) S_ref below yield, and the interior field lies 2 m below. A
    field between m and 2 m is refused as such, although TOL_INTERIOR_MIN would take it."""
    problem, arrays, _, _, x = ct.squeezed_tension(2.5e-4)              # flat elements: eps is 3e-7 by the first evaluation
    problem, arrays = copy.deepcopy(problem), {key: item.copy() for key, item in arrays.items()}
    dead = 1e-3
    arrays["t0"] = dead * arrays["t1"]                                  # with a dead load the zero field is no interior field
    ct.rehashed_problem(problem, arrays)

    def pulled(stress, **more):
        sigma = np.zeros((len(arrays["tets"]), 4, 6))
        sigma[..., 0] = stress
        extra = {"interior_value": float(more["interior_sigma"][0, 0, 0]) - dead} if more else {}
        return offered("vm_uniaxial_tension", problem, arrays, ct.LOWER_ID, {"sigma": sigma, "resultant": NO_FOOTING, **more}, stress - dead, **extra)
    calm = certified(problem, arrays, *pulled(0.99 * ct.S3)).certificate["checks"]
    target = 2.0 * (T["TOL_CONE_MARGIN"] + 2.0 * calm["move_bound"]) * ct.S3
    assert 1.2 * target > T["TOL_INTERIOR_MIN"] * ct.S3 and calm["move_bound"] < T["TOL_FLOOR_MAX"]
    for share, code in ((1.2, "interior_field_invalid"), (1.8, "interior_field_invalid"), (2.2, "repair_too_large"), (1e5, None)):
        inner = np.zeros((len(arrays["tets"]), 4, 6))
        inner[..., 0] = ct.S3 * (1.0 - share * target)                  # yield function sigma / sqrt(3) - 1
        doc, fields = pulled(ct.S3, interior_sigma=inner)
        estimate(problem, arrays, doc, fields, code) if code else certified(problem, arrays, doc, fields)


def tilts_by_the_contract(problem, arrays, model):
    """delta_F (19.6.2) of every exterior facet by the contract, 0 off the rollers, and how far from it the checker's may lie.

    On an edge that lies in its roller n . edge is mostly rounding, and its last bits depend on the BLAS. Whatever the order
    of its three products, fused with the additions or not, a sum is within 3u |n| . |edge| of the exact one, so two of them
    are at most 6u |n| . |edge| apart, of the 64u that delta_F charges. All the rest costs a few u of delta_F."""
    tilt, apart = np.zeros((2, len(model.ext)))
    for row in np.nonzero(model.facet_kind == "symmetry")[0]:
        e, f = model.ext[row]
        corners = arrays["nodes"][arrays["tets"][e][:4]][list(ct.FACET_VERTICES[f])]
        normal = ct.symmetry_set_normal(problem, arrays, int(model.facet_set[row]))
        tilt[row] = ct.facet_tilt(corners, normal)
        a, b, size = corners[1] - corners[0], corners[2] - corners[0], np.abs(normal)
        reach = np.linalg.norm(a) * (np.abs(b) @ size) + np.linalg.norm(b) * (np.abs(a) @ size)
        apart[row] = 2.0 * 6.0 * ct.UNIT_ROUNDOFF * reach / np.linalg.norm(np.cross(a, b)) + 1e-12 * tilt[row]
    return tilt, apart


@pytest.mark.parametrize("lean", [0.0, 1e-13, 3e-13])
def test_load_defect_holds_the_tilt_of_the_rollers(lean):
    """R2 (19.6.3): 6 S_ref A delta_F of every roller facet, for a body with every kind of row, and for a field that
    satisfies every row, where nothing else is left."""
    problem, arrays = every_row(lean=lean, skew=SKEW)
    both = BothLowers(problem, arrays, 1.0, 0.7)
    assert both.model.facet_tilt.max() > 0.5 * lean
    x = np.random.default_rng(9).normal(size=both.system.n)
    x[0] = 0.7
    s_ref = lc._reference_stress(both.model, both.query, 0.7, x[1:].reshape(-1, 4, 6))
    measure = lc.LowerMeasure(both.system, both.conditioning(), s_ref)
    assert measure.first(x)[1] == pytest.approx(ct.load_defect(problem, arrays, both.reduced, x, ct.first_opening(both.reduced, x)), rel=1e-9)
    nothing = np.zeros(len(both.rows))
    only = measure._numbers(x, nothing, nothing)[1]
    worth = 2.0 * T["TOL_SPEED_CAP"] * 6.0 * s_ref * both.model.ext_area / (ct.reference_force(problem, arrays) * 0.7)      # of delta_F
    apart = tilts_by_the_contract(problem, arrays, both.model)[1]
    assert abs(only - ct.load_defect(problem, arrays, both.reduced, x, nothing)) <= worth @ apart
    roller = both.model.facet_kind == "symmetry"
    assert only == pytest.approx(worth[roller] @ both.model.facet_tilt[roller], rel=1e-9, abs=1e-300)


def turned_tension():
    """Tension in a bar whose loaded faces are a rounding off the axis, so that some coefficients are rounding only."""
    problem, arrays = case_problem("vm_uniaxial_tension")
    problem, arrays = copy.deepcopy(problem), {key: item.copy() for key, item in arrays.items()}
    nodes, tets = arrays["nodes"], arrays["tets"]
    nodes += 0.3
    corner = np.unique(tets[:, :4])
    moved = corner[np.abs(nodes[corner, 2] - nodes[:, 2].min()) < 1e-12]
    nodes[moved, 2] += np.random.default_rng(4).choice([-8, 0, 8], len(moved)) * np.spacing(0.3)
    for edge, (a, b) in enumerate(ct.EDGES):
        nodes[tets[:, 4 + edge]] = 0.5 * (nodes[tets[:, a]] + nodes[tets[:, b]])
    ct.rehashed_problem(problem, arrays)
    ct.validate_problem(problem, arrays)
    return problem, arrays


def tables(both, made):
    """E of 19.6.3 over all rows and unknowns, by the checker and by the contract."""
    ours, theirs = np.zeros((both.system.matrix.shape[0], both.system.n)), np.zeros((len(both.rows), both.system.n))
    stress = np.nonzero(~both.zero)[0]
    ours[np.ix_(made.rows, stress[stress > 0])] = both.screen.table.toarray()
    theirs[np.nonzero(both.reduced["live"])[0], 1:] = both.reduced["table_error"]
    return ours, theirs[both.order]


def test_dropped_coefficient_counts_in_the_residual_and_in_the_errors(monkeypatch):
    """R2 (19.6.3, 19.6.4): the enforced rows leave a coefficient of rounding size out. The first evaluation takes the larger
    of the two residuals of a row, and C_A counts the whole coefficient."""
    problem, arrays = turned_tension()
    both = BothLowers(problem, arrays, 1.0, 1.0)
    system, made = both.system, both.conditioning()
    gone = abs(system.matrix - system.enforced).tocsr()
    gone.eliminate_zeros()
    assert gone.nnz > 0 and both.screen.coefficient_error == pytest.approx(both.reduced["coefficient_error"], rel=1e-9)
    whole = np.linalg.norm((lc.TAU_EQ * system.size[made.rows][:, 1:].toarray() / made.row_max[:, None] * both.scale[1:])[:, ~both.zero[1:]])
    assert both.screen.coefficient_error > (1.0 + 1e-6) * whole, "the dropped ones are in it"
    ours, theirs = tables(both, made)
    assert np.allclose(ours, theirs, rtol=1e-9, atol=0.0), "and in the table E"
    without = lc.UNIT_ROUNDOFF * system.coordinate[made.rows].toarray() / made.row_max[:, None] * both.scale
    assert np.any(ours[made.rows] > (1.0 + 1e-6) * without)
    row = int(np.nonzero(np.diff(gone.indptr))[0][0])
    lost, kept = int(gone.indices[gone.indptr[row]]), [int(c) for c in system.enforced[row].indices if c > 0]
    seen, measure = [], lc.LowerMeasure(system, made, 1.0)
    monkeypatch.setattr(measure, "_numbers", lambda x, opening, inside: seen.append((opening, inside)) or (0.0, 0.0))
    for balanced in (True, False):
        # Balanced, the kept coefficient carries what the lost one does and only the enforced row is open; else the other way round.
        x = np.zeros(system.n)
        x[lost] = 1.0
        x[kept[0]] = -system.matrix[row, lost] / system.enforced[row, kept[0]] if balanced else 0.0
        original, enforced = abs(system.residual(x)[row]), abs(system.residual(x, system.enforced)[row])
        assert (original < enforced) == balanced and max(original, enforced) > 0.0
        rounding = lc.TAU_EQ * system.allowance(x)[row]
        measure.first(x)
        assert seen[-1][1][row] == pytest.approx(max(original, enforced) + rounding, rel=1e-12, abs=0.0)
        assert seen[-1][0][row] == pytest.approx(original + rounding, rel=1e-12, abs=0.0)


def screened(pairs, columns, size=1.0, spread=64.0, load=None, blind=(), extra=()):
    """A constructed system for the screen of skipped combinations: for each entry delta of ``pairs`` two rows that are equal
    but for delta in a column of their own. ``size`` is s_ij a_bar_ij over |a_ij|, ``spread`` the constant e_ij of 19.6.3,
    and the pairs in ``blind`` have no allowance at all."""
    from types import SimpleNamespace
    import scipy.sparse as sp
    rows = []
    for number, delta in enumerate(pairs):
        for own in (0.0, delta):
            row = np.zeros(columns)
            row[3 * number: 3 * number + 3] = 1.0, 0.5, own
            rows.append(row)
    rows += [np.asarray(row, dtype=float) for row in extra]
    matrix = np.array(rows)
    sizes, coordinate = size * (matrix != 0.0), spread * size * (matrix != 0.0)
    for number in blind:
        coordinate[2 * number: 2 * number + 2] = 0.0
    right = np.zeros(len(rows)) if load is None else np.asarray(load, dtype=float)
    system = SimpleNamespace(offset=0, matrix=sp.csr_matrix(matrix), enforced=sp.csr_matrix(matrix), size=sp.csr_matrix(sizes),
                             coordinate=sp.csr_matrix(coordinate), rhs=right)
    screen = lc.SkippedRows(system, np.zeros(columns, dtype=bool))
    made = lc.Conditioning(system.enforced, right, np.ones(columns), np.zeros(columns, dtype=bool), screen=screen)
    return made, screen


def why_refused(made):
    text = made.refusal["detail"] if made.refusal else ""
    return [name for name in ("stress", "identity_ratio", "reference_load", "dead_load") if f"{name}" in text.split("above the limit")[0]]


def test_skipped_stress_has_a_limit_of_its_own():
    """R3 (19.6.3): each combination may be what the stored coordinates explain and all of them together more than C_A, the
    coefficient errors that the proof of the rank covers. (The other limit, TOL_RANK sigma_max, holds for every combination
    that the rank proof skips.)"""
    delta = 1e-13
    made, screen = screened([delta], 3, size=1.0, spread=1e5)
    assert why_refused(made) == ["stress"] and screen.consistency["identity_ratio"] < 0.1
    assert screen.coefficient_error < screen.consistency["stress"] == pytest.approx(delta / math.sqrt(2.0), rel=1e-2, abs=0.0)
    made, screen = screened([delta], 3, size=100.0, spread=1e5)
    assert made.kappa is not None and made.dependent == 1 and screen.consistency["stress"] <= screen.coefficient_error


def test_norm_over_many_skipped_combinations_is_the_spectral_one():
    """R3: sixteen orthogonal combinations have a Frobenius norm four times their spectral norm. The rule is on the second."""
    count = 16
    for share, good in ((0.8, True), (1.2, False)):
        limit = screened([1e-14] * count, 3 * count, size=100.0, spread=1e5)[1].coefficient_error
        made, screen = screened([share * math.sqrt(2.0) * limit] * count, 3 * count, size=100.0, spread=1e5)
        assert screen.coefficient_error == pytest.approx(limit, rel=1e-6, abs=0.0)
        assert screen.consistency["stress"] == pytest.approx(share * limit, rel=1e-3, abs=0.0)
        assert (made.kappa is not None) == good and (good or why_refused(made) == ["stress"])
    rng = np.random.default_rng(2)
    import scipy.sparse as sp
    for shape in ((40, 7), (7, 40)):
        block = sp.random(shape[0], 30, density=0.4, random_state=rng, format="csr")
        basis = np.linalg.qr(rng.normal(size=(shape[0], min(shape))))[0]
        true = np.linalg.norm(block.T @ basis, 2)
        assert true <= lc.SkippedRows._spectral(block, basis, 0.0) <= true * (1.0 + 1e-6)


def test_every_skipped_combination_of_a_tall_system_is_judged():
    """R3: with more rows than unknowns most null vectors lie beyond the thin factor of the decomposition. The load that no
    stress carries is here in one of those, orthogonal to the null vector that the thin factor does show."""
    import scipy.linalg
    rows = np.array([[1.0, 0.5, 0.5], [0.0, 1.0, 1.0], [1.0, -0.5, -0.5], [1.0, 0.25, 0.25], [0.5, 1.0, 1.0], [1.0, 1.0, 1.0]])      # rank 2
    honest = rows @ np.array([0.3, -0.2, 0.7])
    made, _ = screened([], 3, size=10.0, extra=rows, load=honest)
    assert made.kappa is not None and made.dependent == 4
    thin = scipy.linalg.svd(made.a_hat.toarray(), full_matrices=False)[0]
    full = scipy.linalg.svd(made.a_hat.toarray(), full_matrices=True)[0][:, 2:]
    hidden = full @ (full.T @ np.arange(1.0, 7.0))                      # in the null space ...
    hidden -= thin[:, 2] * (thin[:, 2] @ hidden)                        # ... and not in what the thin factor shows of it
    made, screen = screened([], 3, size=10.0, extra=rows, load=honest + 1e-3 * hidden * made.row_max)
    assert made.kappa is None and why_refused(made) == ["dead_load"] and screen.consistency["dead_load"] > 1e-4


def test_combination_without_an_allowance_has_to_vanish():
    """R3: a stress left by rows whose coefficients are exact is explained by nothing, whatever the other rows allow."""
    heavy = [np.append(np.zeros(6), [1.0, 0.5])]
    for blind, good in (((), True), ((0,), False)):
        made, screen = screened([1e-13, 0.0], 8, size=100.0, spread=1e5, blind=blind, extra=heavy)
        assert (made.kappa is not None) == good and screen.consistency["stress"] <= screen.coefficient_error
        if not good:
            assert why_refused(made) == ["identity_ratio"] and screen.consistency["identity_ratio"] == math.inf


def test_rounding_of_the_coordinates_explains_a_combination_and_no_more():
    """R3: the coordinate part of the table E governs, e_ij u s_ij a_bar_ij with nothing dropped, in the constructed system and
    in every kind of row of a body."""
    spread, size = 1000.0, 30.0
    explained = spread * size * lc.UNIT_ROUNDOFF * math.sqrt(4.5)      # | |z|^T E |, z = (1, -1) / sqrt(2)
    for share, good in ((0.9, True), (1.2, False)):
        made, screen = screened([share * math.sqrt(2.0) * explained], 3, size=size, spread=spread, extra=[])
        assert screen.consistency["identity_ratio"] == pytest.approx(share, rel=1e-3)
        assert ("identity_ratio" in why_refused(made)) == (not good)
    problem, arrays = every_row(skew=SKEW)
    both = BothLowers(problem, arrays, 1.0, 0.7)
    made = both.conditioning()
    assert (both.system.matrix != both.system.enforced).nnz == 0, "nothing is dropped here"
    ours, theirs = tables(both, made)
    assert ours.max() > 0.0 and np.allclose(ours, theirs, rtol=1e-9, atol=0.0)


# ---------------------------------------------------------------------------------------------
# After the review of version 0.3.0: reference magnitudes, tilt, jump charge, ranges (R4)
# ---------------------------------------------------------------------------------------------

def test_every_term_of_the_reference_stress_can_govern():
    """R4 (17.7): S_ref written twice, on cases where each of its terms is the largest by far."""
    problem, arrays = every_row(skew=SKEW)
    n_e, l_ref, area = len(arrays["tets"]), ct.reference_length(arrays), lc.Model(problem, arrays).footing_area[0]
    small, zero = np.full((n_e, 4, 6), 1e-3), [[0.0] * 6]

    def build(form="ray", **changes):
        doc, data = copy.deepcopy(problem), {key: item.copy() for key, item in arrays.items()}
        query = doc["queries"][0]
        doc["regions"][0].update(k=changes.get("k", 1e-3), b0=changes.get("b0", [0.0] * 3), b1=changes.get("b1", [0.0] * 3))
        data["t0"], data["t1"] = data["t0"] * changes.get("t0", 0.0), data["t1"] * changes.get("t1", 0.0)
        query.update(F0=changes.get("F0", zero), F1=changes.get("F1", [[1e-6, 0, 0, 0, 0, 0]]))
        if form == "support":
            doc["queries"][0] = {"id": "q", "form": "support", "restrained": [], "direction": changes["direction"]}
        ct.rehashed_problem(doc, data)
        return doc, data
    value, big = -2.0, small.copy()
    big[3, 2, 4] = -700.0
    top0, top1 = np.max(np.abs(arrays["t0"])), np.max(np.abs(arrays["t1"]))
    cases = {
        "strength": (build(k=700.0), value, small, None, 700.0),
        "dead traction": (build(t0=700.0), value, small, None, 700.0 * top0),
        "live traction": (build(t1=700.0), value, small, None, 1400.0 * top1),
        "dead weight": (build(b0=[300.0, 0.0, 400.0]), value, small, None, 500.0 * l_ref),
        "live weight": (build(b1=[300.0, 0.0, -400.0]), value, small, None, 1000.0 * l_ref),
        "both weights": (build(b0=[500.0, 0, 0], b1=[0, 200.0, 0]), value, small, None, 900.0 * l_ref),
        "stress": (build(), value, big, None, 700.0),
        "dead force": (build(F0=[[300.0, 0, 400.0, 0, 0, 0]]), value, small, None, 500.0 / area),
        "live force": (build(F1=[[300.0, 0, 400.0, 0, 0, 0]]), value, small, None, 1000.0 / area),
        "dead and live force": (build(F0=[[900.0, 0, 0, 0, 0, 0]], F1=[[300.0, 0, 0, 0, 0, 0]]), value, small, None, 300.0 / area),
        "moment": (build(F1=[[0, 0, 0, 300.0, 0, 400.0]]), value, small, None, 1000.0 / (area * l_ref)),
        "power": (build("support", direction=[[3.0, 0, 4.0, 0, 0, 0]]), -700.0, small, np.zeros((1, 6)), 700.0 / (5.0 * area)),
        "power on a rotation": (build("support", direction=[[0, 0, 0, 0, 0.5, 0]]), 700.0, small, np.zeros((1, 6)), 700.0 / (0.5 * l_ref * area)),
        "resultant force": (build("support", direction=[[1.0, 0, 0, 0, 0, 0]]), 1e-3, small, np.array([[300.0, 0, 400.0, 0, 0, 0]]), 500.0 / area),
        "resultant moment": (build("support", direction=[[1.0, 0, 0, 0, 0, 0]]), 1e-3, small, np.array([[0, 0, 0, 300.0, 0, 400.0]]),
                             500.0 / (area * l_ref)),
    }
    for name, ((doc, data), number, sigma, resultant, expected) in cases.items():
        model = lc.Model(doc, data)
        query = lc.Query(model, doc["queries"][0])
        assert lc._reference_stress(model, query, number, sigma, resultant) == pytest.approx(expected, rel=1e-7), name
        assert ct.reference_stress(doc, data, number, sigma, resultant) == pytest.approx(expected, rel=1e-7), name
        assert lc._reference_stress(model, query, number) == pytest.approx(ct.reference_stress(doc, data, number), rel=1e-12), name


@pytest.mark.parametrize("lean", [0.0, 1e-13, 3e-13])
def test_tilt_of_a_roller_facet_agrees_with_the_contract(lean):
    """R4 (19.6.2): delta_F of every roller facet, up to the rounding of n . edge, and exactly 0 on a wall along an axis."""
    for skew in (None, SKEW):
        problem, arrays = every_row(lean=lean, skew=skew)
        model = lc.Model(problem, arrays)
        theirs, apart = tilts_by_the_contract(problem, arrays, model)
        assert np.all(np.abs(model.facet_tilt - theirs) <= apart)
        assert np.any(model.facet_kind == "symmetry") and theirs.max() >= 0.5 * lean
        assert np.any(model.facet_tilt) == np.any(theirs) == bool(lean or skew)


@pytest.mark.parametrize("region", ["von_mises k 1.0", "drucker_prager k 1.0 alpha 0.2"])
@pytest.mark.parametrize("kind", ["pieces", "smooth", "both"])
def test_every_part_of_the_upper_defect_agrees_with_the_contract(region, kind):
    """R4 (19.6.2): the parts of E one by one. In a field of moving rigid pieces nothing but the jumps is open and nothing but
    their rounding is charged; in a smooth one nothing but the volume."""
    problem, arrays = ct.free_bar(region)
    rng, tets, nodes = np.random.default_rng(14), arrays["tets"], arrays["nodes"]
    pieces = np.repeat(rng.normal(size=(len(tets), 1, 3)), 10, axis=1)
    smooth = np.einsum("ij,nj->ni", rng.normal(size=(3, 3)), nodes)[tets]
    field = {"pieces": pieces, "smooth": smooth, "both": pieces + smooth}[kind]
    work = 0.0
    for shift in (0.0, 5.0):                                    # a motion along the bar gives the reference load its work
        moved = field + shift * nodes[tets][:, :, :1] * np.array([1.0, 0, 0])
        value, defect, terms = ct.upper_defect(problem, arrays, moved, NO_FOOTING)
        if not terms:
            continue
        work += 1.0
        fields = {"element_velocity": moved, "footing_velocity": NO_FOOTING}
        state = upper_state(problem, arrays, ct.JUMP_ID, fields)
        cap = T["TOL_STRESS_CAP"] * state.reference(state.value)
        assert state.value == pytest.approx(value, rel=1e-12) and state.defect() == pytest.approx(defect, rel=1e-9)
        assert state.charge == pytest.approx(terms["charge"], rel=1e-9, abs=0.0) and state.charge > 0.0
        assert cap * state.unsaid == pytest.approx(terms["volume"] + terms["jump"], rel=1e-9)
        if kind == "pieces" and shift == 0.0:
            assert terms["volume"] < 1e-9 * terms["jump"] and terms["jump"] > 0.0
    assert work, "no reference work at all"


def test_magnitudes_of_a_field_are_compared_at_its_reference_stress():
    """R4 (19.6.1, rule 3): W |U| >= 1e-30 S_ref v_ref L^2, for strengths far from 1. A bar translates at unit speed and
    strains at a rate epsilon, so the rule reads epsilon >= 1e-30 or so whatever its strength is."""
    for strength in (1e20, 1.0, 1e-20):
        problem, arrays = ct.free_bar(MISES_BAR)
        problem["regions"][0]["k"] = strength
        ct.rehashed_problem(problem, arrays)
        for rate, good in ((1e-24, True), (1e-28, True), (1e-32, False), (1e-40, False)):
            velocity = rate * arrays["nodes"] * np.array([1.0, 0.0, -1.0]) + np.array([0.0, 1.0, 0.0])
            state = upper_state(problem, arrays, ct.CONTROL_ID, {"velocity": velocity, "footing_velocity": NO_FOOTING})
            assert state.in_range(state.value) == good, (strength, rate)
            assert math.isfinite(ct.upper_defect(problem, arrays, velocity, NO_FOOTING)[1]) == good, (strength, rate)
            doc, fields = offered("bar", problem, arrays, ct.CONTROL_ID, {"velocity": velocity, "footing_velocity": NO_FOOTING}, state.plain_value)
            assert good or lc.check(problem, arrays, doc, fields).reasons == ["no_candidate"]


def test_support_lower_pays_for_its_move_and_for_the_rounding_of_its_power():
    """R2 and R4 (19.6.3): d^T R = sum_j c_j x_j over the footing rows. A move by eps S_ref changes it by at most
    eps S_ref |c_bar|, and its own evaluation is worth tau_eq sum_j s_j c_bar_j |x_j|. Both from the facets here."""
    direction = 3.0 * np.array([0.6, 0.0, 0.8, 0, 0, 0])
    problem, arrays = ct.support_shear(direction)
    model = lc.Model(problem, arrays)
    query = lc.Query(model, problem["queries"][0])
    system = lc.LowerSystem(model, query)
    rng = np.random.default_rng(6)
    sigma = rng.normal(size=(len(arrays["tets"]), 4, 6))
    x = system.pack(None, sigma)
    value = system.value(x)
    s_ref = ct.reference_stress(problem, arrays, value, sigma, ct.fixture_resultant(problem, arrays, sigma))
    zero = lc.literal_zeros(system.enforced, system.rhs)
    made = lc.Conditioning(system.enforced, system.rhs, system.scales(s_ref, value), zero, screen=lc.SkippedRows(system, zero))
    measure = lc.LowerMeasure(system, made, s_ref)
    # c_bar of a column: |d_x| + |d_z| over the components whose traction holds it, times a third of the facet.
    bar, rounding = np.zeros(system.n), 0.0
    for row in np.nonzero(model.facet_kind == "footing")[0]:
        e, f = model.ext[row]
        corners = arrays["nodes"][arrays["tets"][e][:4]]
        area, shape = ct.facet_geometry(corners, int(f))[1], ct.shape_number_facet(corners, int(f))
        for a in ct.FACET_VERTICES[f]:
            for component in range(3):
                for column in ct.TRACTION_PATTERN[component]:
                    part = abs(direction[component]) * area / 3.0
                    bar[24 * e + 6 * a + column] += part
                    rounding += lc.TAU_EQ * shape * part * abs(sigma[e, a, column])
    nothing = np.zeros(len(system.rhs))
    tilt = 2.0 * T["TOL_SPEED_CAP"] * 6.0 * s_ref * float(model.ext_area @ model.facet_tilt)
    assert tilt == 0.0 and measure._numbers(x, nothing, nothing)[1] == pytest.approx(rounding / abs(value), rel=1e-9, abs=0.0)
    opening = np.zeros(len(system.rhs))
    opening[5] = 1e-3
    more = measure._numbers(x, opening, nothing)[1]
    assert more == pytest.approx((2.0 * T["TOL_SPEED_CAP"] * system.power[5] * 1e-3 * 3.0 + rounding) / abs(value), rel=1e-9), "|d| = 3"
    for eps in (0.0, 1e-9):
        measure.eta, measure.omega, measure.load_defect = eps / (2.0 * made.kappa), 0.0, 0.0
        expected = (eps * s_ref * np.linalg.norm(bar) + rounding) / abs(value)
        assert measure.defect(x, value, value) == pytest.approx(expected, rel=1e-9, abs=0.0)
    measure.load_defect = 1.0
    assert measure.defect(x, value, value) == 1.0


# ---------------------------------------------------------------------------------------------
# After the review of version 0.3.0: one negative document for each rule (R5)
# ---------------------------------------------------------------------------------------------

def at(*path):
    """at("regions", 0, "k")(value): the mutation that sets this entry of the document."""
    return lambda value: ct._set(list(path), value)


def with_arrays(name, change):
    def mutate(problem, arrays):
        arrays[name] = change(arrays[name])
    return mutate


def several(*changes):
    def mutate(problem, arrays):
        for change in changes:
            change(problem, arrays)
    return mutate


def appended(path, item):
    def mutate(problem, arrays):
        target = problem
        for key in path:
            target = target[key]
        target.append(copy.deepcopy(item))
    return mutate


def set_entry(name, index, value):
    def mutate(problem, arrays):
        arrays[name][index] = value
    return mutate


def as_query(**query):
    def mutate(problem, arrays):
        problem["queries"][0] = {"id": "q", "restrained": [], **query}
        if query["form"] == "support":
            arrays["t1"][:] = 0.0
    return mutate


def without_footing(problem, arrays):
    """The plate becomes a loaded face, so that the body has no footing."""
    problem["footings"], problem["boundary_sets"] = [], [{"name": item["name"], "kind": "traction"} if item["kind"] == "footing" else item
                                                         for item in problem["boundary_sets"]]


def halfspace(**changes):
    return at("domain")({"target": "halfspace", "truncation_sets": ["base"], "symmetry_sets": [], "exterior_load_free": True,
                         "ground": {"axis": "y", "coordinate": 1.0}, **changes})


def beside(size, shift=2.0):
    """One free tetrahedron of the given size beside the body."""
    def mutate(problem, arrays):
        more = ct.support_shear(idle=True)[1]
        for key in ("tets", "element_region", "facets", "facet_set", "t0", "t1"):
            arrays[key] = more[key].copy()
        arrays["t0"], arrays["t1"] = arrays["t1"], arrays["t0"]
        arrays["nodes"] = more["nodes"].copy()
        own = arrays["nodes"][-10:]
        own[:] = (own - own[0]) * size + np.array([shift, 0.0, 0.0])
    return mutate


def alias_row(step):
    """One row (e, f) of ``facets`` as (e + step, f - 4 step): another pair, the same number 4 e + f. Step +1 on row 7 of
    ``vm_plate_shear`` is the problem of #1719, [3, 3] as [4, -1]."""
    def mutate(problem, arrays):
        rows = arrays["facets"]
        row = 7 if step == 1 else int(np.nonzero(rows[:, 0] > 0)[0][0])
        rows[row] += np.array([step, -4 * step])
    return mutate


def idle_region(problem, arrays):
    """A second region with a body force and without elements."""
    problem["regions"].append(dict(problem["regions"][0], name="idle", b1=[0.0, -1.0, 0.0]))


def t_junction(problem, arrays, turn=(0, 1, 2, 3)):
    """One tetrahedron on two: the edge from node 0 to 1 is whole above, and its mid-edge node is a vertex of both below, so
    the plane between them is a slit that every node of it hides. ``turn`` is the order of the corners in every element."""
    points = np.array([[0.0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [0.5, 0, 0], [0.2, 0.2, -1]])
    corners, middle, nodes, tets = [(0, 1, 2, 3), (0, 2, 4, 5), (4, 2, 1, 5)], {(0, 1): 4}, points.tolist(), []
    for tet in corners:
        tet = [tet[i] for i in turn]
        row = list(tet)
        for a, b in ct.EDGES:
            key = tuple(sorted((tet[a], tet[b])))
            if key not in middle:
                middle[key] = len(nodes)
                nodes.append((0.5 * (points[key[0]] + points[key[1]])).tolist())
            row.append(middle[key])
        tets.append(row)
    arrays["nodes"], arrays["tets"] = np.array(nodes), np.array(tets, dtype="<i8")
    arrays["element_region"], arrays["facets"] = np.zeros(3, dtype="<i8"), np.array(ct.mesh_facets(arrays["tets"])[1], dtype="<i8")
    count = len(arrays["facets"])
    arrays["facet_set"], arrays["t0"], arrays["t1"] = np.zeros(count, dtype="<i8"), np.zeros((count, 3, 3)), np.zeros((count, 3, 3))
    problem["boundary_sets"], problem["footings"] = [{"name": "skin", "kind": "free"}], []
    problem["regions"][0]["b1"] = [1.0, 0.0, 0.0]
    problem["queries"][0].update(F0=[], F1=[], restrained=[])


ONE, SHEAR, FRICTION = [[1.0, 0, 0, 0, 0, 0]], [[1.0, 0, 0, 0, 0, 0]], {"name": "soil", "criterion": "drucker_prager", "k": 1.0, "alpha": 0.2,
                                                                      "b0": [0.0] * 3, "b1": [0.0] * 3}
BROKEN_PROBLEMS = [
    ("version_is_a_boolean", at("format_version")(False), "format_version"),
    ("units_no_object", at("units")(["length", "force"]), "units"), ("units_short", at("units")({"length": "m"}), "units"),
    ("array_too_many", lambda problem, arrays: arrays.update(extra=np.zeros(3)), "array_names"),
    ("regions_no_list", at("regions")({"soil": FRICTION}), "regions"), ("regions_empty", at("regions")([]), "regions"),
    ("mises_without_strength", at("regions", 0, "k")(0.0), "strength"),
    ("friction_negative_strength", at("regions", 0)(dict(FRICTION, k=-1.0)), "strength"),
    ("friction_strength_range", at("regions", 0)(dict(FRICTION, k=1e-31)), "value_range"),
    ("friction_zero", at("regions", 0)(dict(FRICTION, alpha=0.0)), "strength"),
    ("friction_too_large", at("regions", 0)(dict(FRICTION, alpha=0.6)), "strength"),
    ("friction_no_number", at("regions", 0)(dict(FRICTION, alpha="0.2")), "strength"),
    ("friction_range", at("regions", 0)(dict(FRICTION, alpha=1e-31)), "value_range"),
    ("footings_no_list", at("footings")({"plate": 1}), "footings"),
    ("sets_no_list", at("boundary_sets")({"base": {"name": "base", "kind": "fixed"}}), "boundary_sets"),
    ("sets_empty", at("boundary_sets")([]), "boundary_sets"),
    ("footing_beyond", at("boundary_sets", 1, "footing")(1), "boundary_footing"),
    ("footing_negative", at("boundary_sets", 1, "footing")(-1), "boundary_footing"),
    ("set_name_no_text", at("boundary_sets", 0, "name")(7), "boundary_set_name"),
    ("set_name_twice", at("boundary_sets", 0, "name")("top"), "boundary_set_name"),
    ("footing_without_set", appended(["footings"], {"name": "idle", "x_ref": [0.0, 0.0, 0.0], "interface_law": "bonded"}), "footing_without_set"),
    ("load_free_no_boolean", at("domain", "exterior_load_free")(1), "domain_target"),
    ("truncation_no_list", at("domain", "truncation_sets")({}), "domain_truncation"),
    ("truncation_no_text", halfspace(truncation_sets=[0]), "domain_truncation"),
    ("truncation_unknown", halfspace(truncation_sets=["wall"]), "domain_truncation"),
    ("symmetry_unknown", halfspace(symmetry_sets=["wall"]), "domain_symmetry"),
    ("symmetry_of_another_kind", halfspace(symmetry_sets=["z0"]), "domain_symmetry"),
    ("box_with_walls", at("domain", "truncation_sets")(["base"]), "domain_truncation"),
    ("box_with_symmetry", several(at("boundary_sets", 4, "kind")("symmetry"), at("domain", "symmetry_sets")(["z0"])), "domain_truncation"),
    ("box_with_ground", at("domain", "ground")({"axis": "y", "coordinate": 1.0}), "domain_truncation"),
    ("halfspace_without_truncation", halfspace(truncation_sets=[]), "domain_truncation"),
    ("ground_no_object", halfspace(ground=["y", 1.0]), "domain_ground"),
    ("ground_axis", halfspace(ground={"axis": "w", "coordinate": 1.0}), "domain_ground"),
    ("ground_coordinate", halfspace(ground={"axis": "y", "coordinate": "1"}), "domain_ground"),
    ("queries_no_list", at("queries")({"q": 1}), "queries"), ("queries_empty", at("queries")([]), "queries"),
    ("query_id_empty", at("queries", 0, "id")(""), "query_id"), ("query_id_no_text", at("queries", 0, "id")(3), "query_id"),
    ("query_id_twice", lambda problem, arrays: problem["queries"].append(copy.deepcopy(problem["queries"][0])), "query_id"),
    ("query_form", at("queries", 0, "form")("lever"), "query_form"),
    ("table_no_list", lambda problem, arrays: (without_footing_ray(problem, arrays), problem["queries"][0].update(F0={})), "query_shape"),
    ("table_too_long", at("queries", 0, "F0")([[0.0] * 6, [0.0] * 6]), "query_shape"),
    ("table_row_no_list", at("queries", 0, "F0")(["000000"]), "query_shape"),
    ("table_row_short", at("queries", 0, "F1")([[1.0, 0, 0]]), "query_shape"),
    ("restrained_no_list", at("queries", 0, "restrained")({}), "query_restrained"),
    ("restrained_item_no_list", at("queries", 0, "restrained")(["01"]), "query_restrained"),
    ("restrained_item_long", at("queries", 0, "restrained")([[0, 1, 2]]), "query_restrained"),
    ("restrained_footing", at("queries", 0, "restrained")([[1, 1]]), "query_restrained"),
    ("restrained_component", at("queries", 0, "restrained")([[0, 6]]), "query_restrained"),
    ("restrained_twice", at("queries", 0, "restrained")([[0, 1], [0, 1]]), "query_restrained"),
    ("restrained_dead_load", several(at("queries", 0, "restrained")([[0, 1]]), at("queries", 0, "F0")([[0, 1.0, 0, 0, 0, 0]])),
     "query_restrained_load"),
    ("restrained_live_load", at("queries", 0, "restrained")([[0, 0]]), "query_restrained_load"),
    ("restrained_direction", as_query(form="support", direction=ONE, restrained=[[0, 0]]), "query_restrained_load"),
    ("support_without_footing", several(without_footing, as_query(form="support", direction=[])), "query_support_needs_footing"),
    ("fixed_no_list", as_query(form="fixed_components", direction=ONE, fixed={}), "query_fixed"),
    ("fixed_item_no_list", as_query(form="fixed_components", direction=ONE, fixed=["010"]), "query_fixed"),
    ("fixed_item_short", as_query(form="fixed_components", direction=ONE, fixed=[[0, 1]]), "query_fixed"),
    ("fixed_footing", as_query(form="fixed_components", direction=ONE, fixed=[[1, 1, 0.5]]), "query_fixed"),
    ("fixed_component", as_query(form="fixed_components", direction=ONE, fixed=[[0, 6, 0.5]]), "query_fixed"),
    ("fixed_no_number", as_query(form="fixed_components", direction=ONE, fixed=[[0, 1, "0.5"]]), "query_fixed"),
    ("fixed_and_restrained", as_query(form="fixed_components", direction=ONE, fixed=[[0, 1, 0.5]], restrained=[[0, 1]]), "query_restrained_load"),
    ("fixed_without_load", several(as_query(form="fixed_components", direction=[[0.0] * 6], fixed=[[0, 1, 0.5]]), with_arrays("t1", np.zeros_like)),
     "query_no_reference_load"),
    ("nodes_flat", with_arrays("nodes", np.ravel), "array_shape"),
    ("nodes_in_a_plane", with_arrays("nodes", lambda x: x[:, :2].copy()), "array_shape"),
    ("node_infinite", set_entry("nodes", (0, 0), math.inf), "array_shape"),
    ("tets_flat", with_arrays("tets", np.ravel), "array_shape"), ("tets_linear", with_arrays("tets", lambda t: t[:, :4].copy()), "array_shape"),
    ("tets_none", with_arrays("tets", lambda t: t[:0].copy()), "array_shape"),
    ("tet_index_negative", set_entry("tets", (0, 0), -1), "tet_index"), ("tet_index_beyond", set_entry("tets", (0, 0), 10 ** 6), "tet_index"),
    ("tet_repeats_a_node", lambda problem, arrays: arrays["tets"].__setitem__((0, 9), arrays["tets"][0, 8]), "tet_index"),
    ("orphan_node", with_arrays("nodes", lambda x: np.vstack([x, x[:1] + 0.01])), "orphan_node"),
    ("region_shape", with_arrays("element_region", lambda r: r[:-1].copy()), "element_region"),
    ("region_negative", set_entry("element_region", 0, -1), "element_region"), ("region_beyond", set_entry("element_region", 0, 1), "element_region"),
    ("facets_flat", with_arrays("facets", np.ravel), "array_shape"),
    ("facets_wide", with_arrays("facets", lambda f: np.hstack([f, f[:, :1]])), "array_shape"),
    ("facets_alias", alias_row(+1), "facets_mismatch"), ("facets_alias_below", alias_row(-1), "facets_mismatch"),      # amendment 7
    ("facets_alias_by_overflow", lambda problem, arrays: arrays["facets"].__setitem__((7, 0), arrays["facets"][7, 0] + 2 ** 62), "facets_mismatch"),
    ("vertex_in_the_middle_of_an_edge", t_junction, "mesh_nonconforming"),
    ("ray_load_in_an_idle_region", several(as_query(form="ray", F0=[[0.0] * 6], F1=[[0.0] * 6]), with_arrays("t1", np.zeros_like), idle_region),
     "query_no_reference_load"),
    ("fixed_load_in_an_idle_region", several(as_query(form="fixed_components", direction=[[0.0] * 6], fixed=[[0, 1, 0.5]]),
                                             with_arrays("t1", np.zeros_like), idle_region), "query_no_reference_load"),
    ("support_load_in_a_region", several(as_query(form="support", direction=ONE), at("regions", 0, "b1")([0.0, -1.0, 0.0])),
     "query_support_reference_load"),
    ("facet_set_shape", with_arrays("facet_set", lambda s: s[:-1].copy()), "facet_set"),
    ("facet_set_negative", set_entry("facet_set", 0, -1), "facet_set"), ("facet_set_beyond", set_entry("facet_set", 0, 99), "facet_set"),
    ("dead_traction_shape", with_arrays("t0", lambda t: t[:-1].copy()), "array_shape"),
    ("live_traction_shape", with_arrays("t1", lambda t: t[:-1].copy()), "array_shape"),
    ("dead_traction_infinite", set_entry("t0", (0, 0, 0), math.nan), "array_non_finite"),
    ("live_traction_infinite", set_entry("t1", (0, 0, 0), math.inf), "array_non_finite"),
    ("dead_traction_elsewhere", lambda problem, arrays: arrays["t0"].__setitem__(np.nonzero(arrays["facet_set"] == 0)[0][0], 1.0),
     "traction_on_other_kind"),
    ("live_traction_elsewhere", lambda problem, arrays: arrays["t1"].__setitem__(np.nonzero(arrays["facet_set"] == 0)[0][0], 1.0),
     "traction_on_other_kind"),
]


def refusal_code(problem, arrays):
    try:
        with np.errstate(all="ignore"):
            lc.Model(problem, arrays)
    except lc.Refusal as error:
        return error.code


@pytest.mark.parametrize("label,mutate,code", BROKEN_PROBLEMS, ids=[item[0] for item in BROKEN_PROBLEMS])
def test_every_rule_on_a_problem_has_a_document_that_breaks_it(label, mutate, code):
    """R5: for each rule of interface 15.2 that a mutant survived, one document that breaks this rule and no other. The
    contract's validator refuses it too."""
    problem, arrays = case_problem("vm_plate_shear")
    problem, arrays = copy.deepcopy(problem), {key: item.copy() for key, item in arrays.items()}
    mutate(problem, arrays)
    ct.rehashed_problem(problem, arrays)
    ours = refusal_code(problem, arrays)
    try:
        with np.errstate(all="ignore"):
            ct.validate_problem(problem, arrays)
        theirs = None
    except (ct.ContractError, KeyError, TypeError, AttributeError, ValueError, IndexError) as error:
        theirs = getattr(error, "code", type(error).__name__)
    assert ours == code
    assert theirs is not None


def test_every_rule_on_a_problem_accepts_what_it_should():
    """The bases of the table above are valid documents: a half-space, a frictional region, a support query, no footing."""
    for mutate in (halfspace(), at("regions", 0)(FRICTION), at("regions", 0)(dict(FRICTION, k=0.0)), as_query(form="support", direction=ONE),
                   as_query(form="fixed_components", direction=ONE, fixed=[[0, 1, 0.5]]), without_footing_ray, beside(1.0),
                   idle_region, several(as_query(form="support", direction=ONE), idle_region),
                   at("queries", 0, "restrained")([[0, 1], [0, 2]])):
        problem, arrays = case_problem("vm_plate_shear")
        problem, arrays = copy.deepcopy(problem), {key: item.copy() for key, item in arrays.items()}
        mutate(problem, arrays)
        ct.rehashed_problem(problem, arrays)
        ct.validate_problem(problem, arrays)
        assert refusal_code(problem, arrays) is None


def without_footing_ray(problem, arrays):
    without_footing(problem, arrays)
    problem["queries"][0].update(F0=[], F1=[], restrained=[])


UNIT_CORNERS = np.array([[0.0, 0, 0], [1.0, 0, 0], [0.0, 1, 0], [0.0, 0, 1]])


def with_tetrahedron(name, corners, wall=None):
    """A case with one tetrahedron more, which shares nothing with its mesh. All its facets are free but the one opposite
    its last corner, which joins the set ``wall``."""
    problem, arrays = case_problem(name)
    problem, arrays = copy.deepcopy(problem), {key: item.copy() for key, item in arrays.items()}
    names, kinds = [item["name"] for item in problem["boundary_sets"]], [item["kind"] for item in problem["boundary_sets"]]
    count, element, corners = len(arrays["nodes"]), len(arrays["tets"]), np.asarray(corners, dtype=float)
    arrays["nodes"] = np.vstack([arrays["nodes"], corners, [0.5 * (corners[a] + corners[b]) for a, b in ct.EDGES]])
    arrays["tets"] = np.vstack([arrays["tets"], np.arange(count, count + 10, dtype="<i8")])
    arrays["element_region"] = np.append(arrays["element_region"], arrays["element_region"][:1])
    arrays["facets"] = np.vstack([arrays["facets"], np.array([[element, f] for f in range(4)], dtype="<i8")])
    sets = np.full(4, kinds.index("free"), dtype="<i8")
    if wall is not None:
        sets[[f for f in range(4) if 3 not in ct.FACET_VERTICES[f]]] = names.index(wall)
    arrays["facet_set"] = np.append(arrays["facet_set"], sets)
    for key in ("t0", "t1"):
        arrays[key] = np.concatenate([arrays[key], np.zeros((4, 3, 3))])
    ct.rehashed_problem(problem, arrays)
    return problem, arrays


def refused_by_the_contract(problem, arrays):
    try:
        with np.errstate(all="ignore"):
            ct.validate_problem(problem, arrays)
    except ct.ContractError as error:
        return error.code


def test_element_that_is_no_body_is_refused():
    """R5 (17.1, 19.6.4): an inverted tetrahedron, a flat one whose facets are all well shaped, one far below the size of
    the body, and one whose facet is a needle without a normal. None of them has a certificate, whatever its field is."""
    beside = np.array([2.0, 0.0, 0.0])
    small = 1e-31 * ct.reference_length(case_problem("vm_plate_shear")[1])

    def flat(height):
        return beside + np.array([[0.0, 0, 0], [1.0, 1, 0], [0.0, 1, height], [1.0, 0, height]])
    cases = [("as built", beside + UNIT_CORNERS, None), ("thin", flat(1e-6), None), ("small", 1e2 * small * UNIT_CORNERS, None),
             ("inverted", beside + UNIT_CORNERS[[1, 0, 2, 3]], "element_orientation"), ("flat", flat(1e-11), "element_degenerate"),
             ("far below the body", small * UNIT_CORNERS, "value_range"),
             ("needle", np.array([[0.0, 0, 0], [1e-170, 0, 0], [0.0, 1e-170, 0], [0, 0, 1.0]]), "element_degenerate")]
    for label, corners, code in cases:
        problem, arrays = with_tetrahedron("vm_plate_shear", corners)
        with np.errstate(all="ignore"):
            model = lc.Model(problem, arrays)
        theirs = refused_by_the_contract(problem, arrays)
        assert model.degenerate == (code is not None) and (theirs is not None) == (code is not None), (label, model.degenerate, theirs)
        if code is not None:
            doc, fields = offered("vm_plate_shear", problem, arrays, ct.CONTROL_ID,
                                  {"velocity": np.zeros_like(arrays["nodes"]), "footing_velocity": np.zeros((1, 6))}, 1.0)
            assert estimate(problem, arrays, doc, fields, "degenerate_element").certificate["checks"]["kappa_eq"] is None


def test_a_mid_edge_node_belongs_to_one_edge():
    """R5: two bodies that share nothing but the node in the middle of one edge of each."""
    problem, arrays = with_tetrahedron("vm_plate_shear", UNIT_CORNERS + np.array([2.0, 0, 0]))
    refused = arrays["tets"][-1, 4]
    arrays["tets"][-1, 4] = arrays["tets"][0, 4]
    arrays["nodes"] = np.delete(arrays["nodes"], refused, axis=0)
    arrays["tets"][arrays["tets"] > refused] -= 1
    ct.rehashed_problem(problem, arrays)
    with pytest.raises(lc.Refusal) as error:
        lc.Model(problem, arrays)
    assert error.value.code == "mesh_nonconforming" and refused_by_the_contract(problem, arrays) is not None


def test_symmetry_set_lies_in_one_plane():
    """R5 (interface 5): two parallel facets at different heights are no plane of symmetry, nor are two that lean. The last
    facet is so small that its corners are within the tolerance of the plane while its normal is not."""
    for size, height, lean, code in ((1.0, 0.0, 0.0, None), (1.0, 1e-6, 0.0, "symmetry_not_planar"), (1.0, 0.5, 0.0, "symmetry_not_planar"),
                                     (0.01, 0.0, 0.0, None), (0.01, 0.0, 1e-8, "symmetry_not_planar")):
        corners = size * UNIT_CORNERS
        corners[1, 2] += size * lean
        corners += np.array([2.0, 0.0, height])
        problem, arrays = with_tetrahedron("vm_uniaxial_tension", corners, wall="z0")
        assert (refusal_code(problem, arrays), refused_by_the_contract(problem, arrays)) == (code, code), (size, height, lean)


def test_a_vertex_in_the_middle_of_an_edge_is_refused_wherever_it_stands():
    """Amendment 7, item E: with the corners in each of the twelve orders of positive volume, the shared node takes every local
    vertex of one element and every local edge of another."""
    places = set()
    for turn in itertools.permutations(range(4)):
        if np.linalg.det(np.eye(4)[list(turn)]) < 0.0:
            continue
        problem, arrays = case_problem("vm_plate_shear")
        problem, arrays = copy.deepcopy(problem), {key: item.copy() for key, item in arrays.items()}
        t_junction(problem, arrays, turn)
        ct.rehashed_problem(problem, arrays)
        assert refused_by_the_contract(problem, arrays) == "mesh_nonconforming" == refusal_code(problem, arrays), turn
        both = np.intersect1d(arrays["tets"][:, :4], arrays["tets"][:, 4:])
        places |= set(np.nonzero(np.isin(arrays["tets"], both))[1].tolist())
    assert places == set(range(10))


def test_a_problem_beyond_a_limit_of_the_geometry_by_one_rounding_is_refused():
    """A mid-edge node one double beyond 1e-9 h, whose quotient rounds to 1e-9, and a length scale that is an integer one above the
    limit and rounds onto it as a double: version 0.3.2 certified both, with a true value, and the contract refuses them. On the
    limit itself the contract takes both, where it runs here, and the checker refuses them: another rounding would put them beyond it."""
    problem, arrays, result, fields = stored("vm_plate_shear", ct.CONTROL_ID)

    def asked(doc, more, theirs, ours):
        ct.rehashed_problem(doc, more)
        assert (refused_by_the_contract(doc, more), lc.problem_failure(doc, (doc, more))) == (theirs, ours)
    edge = 1.7320508075688770e-09
    for height, theirs, ours in ((1.7320508075688774e-09, "element_curved", "curved_element"), (edge, None, "curved_element"),
                                 (edge * (1.0 - 1e-14), None, None)):
        doc, more = copy.deepcopy(problem), {key: item.copy() for key, item in arrays.items()}
        more["nodes"][8, 1] = height
        asked(doc, more, theirs, ours)
        offer = dict(result, problem_sha256=doc["problem_sha256"])
        offer["result_sha256"] = ct.document_hash(offer, fields, "result_sha256")
        assert lc.check(doc, more, offer, fields).reasons == ([ours] if ours else [])
        if ours and not theirs:
            assert estimate(doc, more, offer, fields, ours).certificate["checks"]["straightness_max"] <= T["TOL_GEOM_STRAIGHT"]
    edge = 243764480361061312
    for scale, theirs, ours in ((edge + 1, "length_scale", "length_scale"), (edge, None, "length_scale"), (edge - edge // 10 ** 14, None, None)):
        doc, more = copy.deepcopy(problem), {key: item.copy() for key, item in arrays.items()}
        more["nodes"] *= 2.0 ** 47
        doc["length_scale"], doc["footings"][0]["x_ref"] = scale, [value * 2.0 ** 47 for value in doc["footings"][0]["x_ref"]]
        asked(doc, more, theirs, ours)


class OtherPowers(np.ndarray):
    """An array whose powers come out some doubles off, and products ``@`` with it off by some u times the lengths, as from
    another processor's code for them."""
    steps = 0

    def __rmatmul__(self, other):
        return other @ np.asarray(self) + 2.0 * OtherPowers.steps * lc.UNIT_ROUNDOFF * np.sqrt(np.sum(np.square(other), axis=-1))

    def __pow__(self, exponent):
        return doubles_off(np.asarray(self) ** exponent, OtherPowers.steps)


def doubles_off(value, steps):
    for _ in range(abs(steps)):
        value = np.nextafter(value, math.copysign(math.inf, steps))
    return value


def on_another_processor(monkeypatch, steps, run):
    """``run()`` where numpy's norms, products of ``einsum``, array powers and determinants round otherwise than here: by ``steps``
    doubles, one number for the norm of a vector and one for norms along an axis, which are different code, and for a determinant,
    whose rounding is relative to the rows and not to itself, by 4 u times their lengths."""
    norm, det, einsum, set_normal = np.linalg.norm, np.linalg.det, np.einsum, lc.set_normal_exact
    facet = ct.facet_geometry
    vector_steps, axis_steps, power_steps, det_steps = steps

    def other_norm(*args, **more):
        out = doubles_off(norm(*args, **more), axis_steps if "axis" in more else vector_steps)
        return out.view(OtherPowers) if isinstance(out, np.ndarray) else out

    def other_det(rows):
        return det(rows) + 4.0 * det_steps * lc.UNIT_ROUNDOFF * np.prod(norm(rows, axis=-1), axis=-1)
    with monkeypatch.context() as patch:
        patch.setattr(np.linalg, "norm", other_norm)
        patch.setattr(np.linalg, "det", other_det)
        patch.setattr(np, "einsum", lambda *args, **more: doubles_off(einsum(*args, **more), power_steps))
        patch.setattr(OtherPowers, "steps", power_steps)
        patch.setattr(lc, "set_normal_exact", lambda points: set_normal(points).view(OtherPowers))
        patch.setattr(ct, "facet_geometry", lambda *args: (facet(*args)[0].view(OtherPowers), facet(*args)[1]))
        return run()


# Doubles off for the norm of a vector, norms along an axis, powers and einsum; and the determinant.
PROCESSORS = [(0, 0, 0, 0), (0, 0, -1, 0), (0, 0, 1, 1), (1, 0, 1, -1), (0, 1, -1, 1), (2, -2, -2, -2), (-2, 2, 2, 2)]
GEOMETRY_LIMITS = {"mid-edge node": (0, "curved_element"), "volume": (1, "degenerate_element"), "length scale": (2, "length_scale"),
                   "lever arm": (3, "footing_x_ref"), "normal of a symmetry plane": (4, "symmetry_not_planar"), "size of the body": (5, "value_range"),
                   "size of an element": (6, "degenerate_element"),
                   "distance from a symmetry plane": (7, "symmetry_not_planar")}
# Where the checker's own answer turns: each limit with the room for rounding inside it.
CHECKER_LIMITS = {"TOL_GEOM_STRAIGHT": 1e-9 * (1.0 - lc.ROUNDING_ROOM), "TOL_GEOM_VOLUME": 1e-10 + lc.ROUNDING_ROOM,
                  "TOL_LENGTH_RATIO": 1e3 * (1.0 - lc.ROUNDING_ROOM), "TOL_GEOM_PLANE": 1e-9 - lc.ROUNDING_ROOM,
                  "TOL_RANGE_MIN": 1e-30 * (1.0 + lc.ROUNDING_ROOM), "TOL_RANGE_MAX": 1e30 * (1.0 - lc.ROUNDING_ROOM)}


@pytest.mark.parametrize("name", GEOMETRY_LIMITS)
def test_a_limit_of_the_geometry_is_decided_alike_on_every_processor(monkeypatch, name):
    """#1773: on a runner with other code for array powers the checker took a sliver that the contract refused. Within a few roundings
    of a limit the contract's own answer depends on the processor. The checker's does not, and it takes no problem that the
    contract refuses on any of them, whichever of them either program runs on. Every refusal that the contract does not share is due to
    the room for these roundings alone: with room on the other side of the limit the same problem is taken. Half of the problems lie
    at the limit of the contract and half where the checker's own answer turns."""
    way, code = GEOMETRY_LIMITS[name]
    fits = {3: lambda name, problem: problem["footings"], 6: lambda name, problem: name == "loose element",
            4: lambda name, problem: any(item["kind"] == "symmetry" for item in problem["boundary_sets"])}
    start = [item for item in altered.bases() if way not in fits or fits[way](*item[:2])] if way != 7 else \
        [("two bodies", *with_tetrahedron("vm_uniaxial_tension", UNIT_CORNERS + np.array([2.0, 0.0, 0.0]), wall="z0"))]
    rng, answers, varied = np.random.default_rng(1773), set(), 0
    for turn in range(60):
        _, problem, arrays = start[turn % len(start)]
        problem, arrays = copy.deepcopy(problem), {key: item.copy() for key, item in arrays.items()}
        with monkeypatch.context() as patch:
            for key, value in CHECKER_LIMITS.items() if turn >= 30 else ():
                patch.setitem(ct.TOLERANCES, key, value)
            altered.limit(rng, problem, arrays, way)
        ct.rehashed_problem(problem, arrays)
        theirs = [on_another_processor(monkeypatch, steps, lambda: altered.contract_code(problem, arrays)) for steps in PROCESSORS]
        ours = {on_another_processor(monkeypatch, steps, lambda: altered.checker_code(problem, arrays)) for steps in PROCESSORS}
        assert len(ours) == 1, (turn, ours)
        ours = ours.pop()
        assert ours is not None or set(theirs) == {None}, (turn, theirs)
        if ours is not None and None in theirs:
            assert ours == code
            with monkeypatch.context() as patch:
                patch.setattr(lc, "ROUNDING_ROOM", -lc.ROUNDING_ROOM)
                assert altered.checker_code(problem, arrays) is None, turn
        varied += len(set(theirs)) > 1
        answers.add((theirs[0] is None, ours is None))
    assert (False, False) in answers and (True, False) in answers and varied, "the problems lie on both sides of the limit"
    assert (True, True) in answers, "and on both sides of where the checker's answer turns"


def test_the_room_below_a_limit_holds_every_rounding():
    """``ROUNDING_ROOM`` against exact arithmetic: numpy's evaluations and the plain ones differ from the true norm and the true
    volume by less than half of it, also for slivers, whose volume is all but cancelled."""
    rng, half = np.random.default_rng(1773), Fraction(lc.ROUNDING_ROOM) / 2
    for turn in range(300):
        rows = rng.normal(size=(3, 3)) * 10.0 ** rng.integers(-3, 4)
        if turn % 3:
            rows[2] = rng.normal(size=2) @ rows[:2] + 10.0 ** -rng.integers(6, 16) * rows[2]
        exact = [[Fraction(float(value)) for value in row] for row in rows]
        squares = [sum(value * value for value in row) for row in exact]
        for size in (lc.plain_norm(rows), np.linalg.norm(rows, axis=1), [np.linalg.norm(row) for row in rows]):
            for value, square in zip(size, squares):
                assert square * (1 - half) ** 2 <= Fraction(float(value)) ** 2 <= square * (1 + half) ** 2
        (a, b, c), h = exact, Fraction(float(max(np.linalg.norm(rows, axis=1).max(), np.linalg.norm(rows[0] - rows[1]))))
        volume = (a[0] * (b[1] * c[2] - b[2] * c[1]) + a[1] * (b[2] * c[0] - b[0] * c[2]) + a[2] * (b[0] * c[1] - b[1] * c[0])) / 6
        for value in (lc.plain_volume(*rows), np.linalg.det(rows) / 6.0, np.einsum("i,i->", rows[0], np.cross(rows[1], rows[2])) / 6.0):
            assert abs(Fraction(float(value)) - volume) <= half * h ** 3


def test_a_document_that_is_none_ends_with_a_code_at_the_gate(tmp_path):
    """A list for a document, an integer that no double holds, ragged arrays, lists nested deeper than Python follows, and files
    that hold no JSON object."""
    problem, arrays, result, fields = stored("vm_plate_shear", ct.CONTROL_ID)
    outcome = certified(problem, arrays, result, fields)
    deep = []
    for _ in range(100000):
        deep = [deep]
    ragged = {**fields, "velocity": [[0.0, 0.0, 0.0], [0.0]]}

    def gate(result=result, fields=fields, record=outcome.certificate, method=outcome.method, problem=None):
        return lc.gate_failures(record, "ray", method, fields, result, problem)
    assert gate() == []
    for broken, more in (([result], fields), (dict(result, wall_time_s=10 ** 400), fields), (result, ragged), (result, [1]),
                         (dict(result, producer=deep), fields)):
        assert gate(broken, more) == ["malformed_document"]
    for other, more in ([problem], arrays), (dict(problem, length_scale=10 ** 400), arrays), (problem, {**arrays, "t0": ragged["velocity"]}), \
            (dict(problem, units=deep), arrays):
        assert gate(problem=(other, more)) == ["malformed_document"]
    assert gate(problem=problem) == ["malformed_document"]
    assert gate(record=dict(outcome.certificate, query_id=deep)) != [] and gate(method=dict(outcome.method, rows_skipped=deep)) != []
    path = tmp_path / "x.certificate.json"
    for text in (b'{"a": ' + b"[" * 100000 + b"]" * 100000 + b"}", b"[1, 2]", b"3", b"null", b'"x"', b"", b'{"a": 1', b'{"a": "\xff"}'):
        path.write_bytes(text)
        with pytest.raises(lc.Refusal) as error:
            lc.read_gate_certificate(path)
        assert error.value.code == "malformed_document", text[:20]
    for text, raised in ((b"", json.JSONDecodeError), (b'{"a": 1', json.JSONDecodeError), (b'{"a": "\xff"}', UnicodeDecodeError)):
        path.write_bytes(text)
        with pytest.raises(raised):                         # the study driver reports the error that Python raised
            lc.load_document(path)


def test_the_claim_at_the_ground_plane_is_the_one_that_the_contract_finds():
    """A ground plane just inside and just beyond 1e-9 L_ref of the facets: the contract refuses a record with another claim."""
    problem, arrays, result, fields = stored("vm_ground_patch_halfspace", ct.JUMP_ID)
    seen = set()
    for share in (0.0, 0.99, 0.999997, 0.999999, 1.0 - 1e-12, 1.000001, 1.01):
        doc = copy.deepcopy(problem)
        doc["domain"]["ground"]["coordinate"] += share * T["TOL_GEOM_PLANE"] * ct.reference_length(arrays)
        ct.rehashed_problem(doc, arrays)
        offer = dict(result, problem_sha256=doc["problem_sha256"])
        offer["result_sha256"] = ct.document_hash(offer, fields, "result_sha256")
        claim = lc.check(doc, arrays, offer, fields).certificate["domain_claim"]
        assert claim == ct.supported_domain_claim(doc, arrays, "upper"), share
        seen.add(claim)
    assert len(seen) == 2


def test_another_result_with_its_own_honest_hash_is_not_the_one_that_the_record_names():
    problem, arrays, result, fields = stored("vm_plate_shear", ct.CONTROL_ID)
    outcome = certified(problem, arrays, result, fields)
    other = dict(result, wall_time_s=1.0)
    other["result_sha256"] = ct.document_hash(other, fields, "result_sha256")
    assert lc.gate_failures(outcome.certificate, "ray", outcome.method, fields, other) == ["hash_mismatch"]


def test_a_lone_surrogate_is_a_malformed_document():
    """JSON can hold half of a character pair, which has no UTF-8 form and so no hash."""
    problem, arrays, result, fields = stored("vm_plate_shear", ct.CONTROL_ID)
    outcome = certified(problem, arrays, result, fields)
    for run in (lc.check, lc.feasibility):
        with pytest.raises(lc.Refusal) as error:
            run(dict(problem, name="\ud800"), arrays, result, fields)
        assert error.value.code == "malformed_document"
    record = dict(outcome.certificate, query_id="\ud800")
    assert lc.gate_failures(record, "ray", outcome.method) == ["method_malformed"]
    broken = dict(result, producer=dict(result["producer"], name="\ud800"))
    assert lc.gate_failures(outcome.certificate, "ray", outcome.method, fields, broken) == ["malformed_document"]
    assert lc.gate_failures(outcome.certificate, "ray", outcome.method, {**fields, "\ud800": fields["velocity"]}, result) == ["malformed_document"]


@pytest.mark.parametrize("formulation", [ct.CONTROL_ID, ct.JUMP_ID])
def test_a_facet_row_is_a_pair_and_not_a_number(formulation):
    """#1719: [3, 3] written as [4, -1] puts the load of row 7 on facet 3 of element 4. The field below is made for that load: its
    value is below 0.99, while the exact load of the sound problem is 1, and version 0.3.2 certified it."""
    sound, arrays, result, fields = stored("vm_plate_shear", formulation)
    problem, more = copy.deepcopy(sound), {key: item.copy() for key, item in arrays.items()}
    assert more["facets"][7].tolist() == [3, 3]
    alias_row(+1)(problem, more)
    ct.rehashed_problem(problem, more)
    assert more["facets"][7].tolist() == [4, -1] and refused_by_the_contract(problem, more) in ("facets_mismatch", "facets_order")
    # What a reader sees that takes -1 for the last facet of the element: the sound body with one loaded facet moved.
    model, moved = lc.Model(sound, arrays), lc.Model(sound, arrays)
    moved.ext, moved.ext_area = model.ext.copy(), model.ext_area.copy()
    moved.ext[7], moved.ext_area[7] = [4, 3], model.area[4, 3]
    query = lc.Query(model, sound["queries"][0])
    system = lc.UpperSystem(model, query, ct.CONTROL_ID)                        # the jump formulation takes the same continuous field
    start = system.pack(exact_fields("vm_plate_shear", arrays)[2], fields["footing_velocity"])
    _, values, rows = np.linalg.svd(system.matrix.toarray())
    free = rows[int(np.sum(values > 1e-10 * values[0])):]                       # fields that satisfy every row

    def work(body, x):
        return lc.work_rate(body, system.element_field(x), system.footing(x), body.b1, body.t1, query.f1)[0]
    gain = free.T @ np.array([work(moved, x) - work(model, x) for x in free])
    states = [lc.UpperState(moved, system, query, start + step * gain) for step in np.linspace(0.0, 2.0, 41)]
    best = int(np.argmin([state.plain_value for state in states]))
    x, value = start + np.linspace(0.0, 2.0, 41)[best] * gain, states[best].plain_value
    assert value < 0.99 and lc.UpperState(model, system, query, x).plain_value >= 1.0
    made = moving(arrays, x[: system.nv].reshape(-1, 3).copy(), formulation, system.footing(x).copy())
    doc = dict(result, problem_sha256=problem["problem_sha256"], value=float(value), objective=float(states[best].dissipation))
    doc["result_sha256"] = ct.document_hash(doc, made, "result_sha256")
    for run in (lc.check, lc.final_check, lc.feasibility):
        with pytest.raises(lc.Refusal) as error:
            run(problem, more, doc, made)
        assert error.value.code == "facets_mismatch"
    with pytest.raises(lc.Refusal) as error:
        lc.conditioning_report(problem, more, query.id, formulation)
    assert error.value.code == "facets_mismatch"


def test_a_load_in_an_idle_region_is_no_load_of_a_support_query():
    """Amendment 7, item F: both bounds of a ``support`` query are certified beside a region without elements whose b1 is not
    zero, with the values that they have without it, also where the square of that b1 is no double. Version 0.3.2 refused the problem."""
    for idle in (0.0, 1.0, 1e300):
        problem, arrays = ct.support_shear()
        problem["regions"][0]["k"] = 1.01                   # the Lower field sigma_xy = 1 clears yield and needs no repair
        if idle:
            idle_region(problem, arrays)
            problem["regions"][-1]["b1"] = [0.0, -idle, 0.0]
        ct.validate_problem(ct._with_hash(problem, arrays), arrays)
        sigma = np.zeros((len(arrays["tets"]), 4, 6))
        sigma[..., 3] = 1.0
        bounds = [lower_result("vm_plate_shear", problem, arrays, 1.0, sigma)]
        for formulation in (ct.CONTROL_ID, ct.JUMP_ID):
            made = ct.shear_motion(arrays, (1.0, 0, 0, 0, 0, 0), formulation == ct.JUMP_ID)
            bounds.append(offered("vm_plate_shear", problem, arrays, formulation, made))
        found = [certified(problem, arrays, *bound).certificate for bound in bounds]
        if not idle:
            plain = found
        for one, two in zip(plain, found):
            assert one["value_certified"] == two["value_certified"] and one["checks"] == two["checks"]


@pytest.mark.parametrize("seed", [1719, 1720, 1721])
def test_no_problem_that_the_contract_refuses_gets_a_certificate(seed):
    """#1719: valid problems with one to three random alterations, and the answers of both programs. Only the contract takes a
    ``format_version`` of 0.0, which is no JSON integer, and a body within a few roundings of a limit of the geometry, where the
    checker leaves room for them (``ROUNDING_ROOM``)."""
    found = altered.compare(seed, 1000)
    assert found["only the checker takes"] == [] and found["certified against the contract"] == []
    codes = {code for _, code in GEOMETRY_LIMITS.values()}
    for label, _, ours, problem, _ in found["only the contract takes"]:
        assert (ours == "format_version" and problem["format_version"] == 0) or (ours in codes and "limit" in label)
    assert len(found["both take"]) > 50 and len({item[1] for item in found["both refuse"]}) > 30, "the alterations reach most rules"


def test_reader_of_a_document_takes_finite_numbers_only(tmp_path):
    """R5 (interface 15): strict JSON holds no NaN, but 1e999 and a 400-digit integer are JSON and no doubles."""
    path = tmp_path / "x.json"
    for text, good in (('{"value": 1e300, "count": 12}', True), ('{"value": 1e999}', False), ('{"value": -1e999}', False),
                       ('{"count": 1' + "0" * 400 + "}", False), ('{"value": NaN}', False), ('{"value": -Infinity}', False)):
        path.write_text(text, encoding="utf-8")
        if good:
            assert lc.load_document(path)[0] == {"value": 1e300, "count": 12}
        else:
            with pytest.raises((lc.Refusal, OverflowError)) as error:
                lc.load_document(path)
            assert getattr(error.value, "code", "json_non_finite") == "json_non_finite"
    for name in ("vm.result.npy", 7, None, ".result.npz.zip"):
        with pytest.raises(lc.Refusal) as error:
            lc.record_stem({"arrays": name})
        assert error.value.code == "result_name"


def with_fields(**changes):
    def mutate(doc, fields):
        for key, item in changes.items():
            if item is None:
                del fields[key]
            else:
                fields[key] = item(fields) if callable(item) else item
    return mutate


def spoiled(name, value=math.nan):
    def change(fields):
        array = fields[name].copy()
        array.flat[0] = value
        return array
    return change


def without_a_solution(**changes):
    def mutate(doc, fields):
        doc.update({"solver_status": "primal_infeasible", "value": None, "objective": None, **changes})
        if not changes.get("fields"):
            fields.clear()
        doc.pop("fields", None)
    return mutate


BROKEN_RESULTS = [
    ("version_is_a_boolean", ct.LOWER_ID, at("format_version")(False), "format_version"),
    ("bound", ct.LOWER_ID, at("bound")("middle"), "bound"),
    ("producer_no_object", ct.LOWER_ID, at("producer")("solver"), "unknown_key"),
    ("solver_short", ct.LOWER_ID, at("solver")({"name": "x"}), "missing_key"),
    ("status", ct.LOWER_ID, at("solver_status")("lucky"), "solver_status"),
    ("value_no_number", ct.CONTROL_ID, at("value")(True), "result_value"),
    ("objective_no_number", ct.CONTROL_ID, at("objective")(None), "result_value"),
    ("objective_sign", ct.LOWER_ID, lambda doc, fields: doc.update(objective=doc["value"]), "result_objective"),
    ("value_without_solution", ct.LOWER_ID, without_a_solution(value=1.0), "result_value_without_solution"),
    ("objective_without_solution", ct.LOWER_ID, without_a_solution(objective=1.0), "result_value_without_solution"),
    ("arrays_without_solution", ct.LOWER_ID, without_a_solution(fields=True), "result_arrays_without_solution"),
    ("velocity_in_a_lower", ct.LOWER_ID, with_fields(velocity=lambda fields: np.zeros((27, 3))), "result_wrong_bound_arrays"),
    ("stress_in_an_upper", ct.CONTROL_ID, with_fields(sigma=lambda fields: np.zeros((6, 4, 6))), "result_wrong_bound_arrays"),
    ("broken_field_in_a_control", ct.CONTROL_ID, with_fields(element_velocity=lambda fields: np.zeros((6, 10, 3))), "result_wrong_bound_arrays"),
    ("unknown_array", ct.LOWER_ID, with_fields(plastic_multiplier=lambda fields: np.zeros(3)), "array_names"),
    ("no_stress", ct.LOWER_ID, with_fields(sigma=None), "missing_array"), ("no_resultant", ct.LOWER_ID, with_fields(resultant=None), "missing_array"),
    ("no_velocity", ct.CONTROL_ID, with_fields(velocity=None), "missing_array"),
    ("no_footing", ct.CONTROL_ID, with_fields(footing_velocity=None), "missing_array"),
    ("stress_shape", ct.LOWER_ID, with_fields(sigma=lambda fields: fields["sigma"][:-1].copy()), "array_shape"),
    ("stress_single", ct.LOWER_ID, with_fields(sigma=lambda fields: fields["sigma"].astype("<f4")), "array_shape"),
    ("stress_nan", ct.LOWER_ID, with_fields(sigma=spoiled("sigma")), "array_shape"),
    ("velocity_infinite", ct.CONTROL_ID, with_fields(velocity=spoiled("velocity", math.inf)), "array_shape"),
    ("spare_shape", ct.LOWER_ID, with_fields(equilibrium_multiplier=lambda fields: np.zeros((6, 4))), "array_shape"),
    ("spare_single", ct.CONTROL_ID, with_fields(dissipation=lambda fields: np.zeros((6, 4), dtype="<f4")), "array_shape"),
    ("spare_nan", ct.CONTROL_ID, with_fields(dissipation=lambda fields: np.full((6, 4), math.nan)), "array_shape"),
    ("interior_without_value", ct.LOWER_ID, with_fields(interior_sigma=lambda fields: 0.0 * fields["sigma"]), "result_interior"),
    ("interior_value_alone", ct.LOWER_ID, at("interior_value")(0.5), "result_interior"),
    ("interior_value_no_number", ct.LOWER_ID, several(at("interior_value")("0.5"), with_fields(interior_sigma=lambda fields: 0.0 * fields["sigma"])),
     "result_interior"),
    ("interior_without_footing", ct.CONTROL_ID, with_fields(interior_velocity=lambda fields: 0.0 * fields["velocity"]), "result_interior"),
    ("interior_footing_alone", ct.CONTROL_ID, with_fields(interior_footing_velocity=lambda fields: 0.0 * fields["footing_velocity"]),
     "result_interior"),
]


@pytest.mark.parametrize("label,formulation,mutate,code", BROKEN_RESULTS, ids=[item[0] for item in BROKEN_RESULTS])
def test_every_rule_on_a_result_has_a_document_that_breaks_it(label, formulation, mutate, code):
    """R5: the same table for interface 15.3. ``check`` raises, so no such result has a record of any kind. The contract's
    validator lets two of them pass: a version ``false``, and an interior value that is a text."""
    problem, arrays, result, fields = stored("vm_plate_shear", formulation)
    result, fields = copy.deepcopy(result), {key: item.copy() for key, item in fields.items()}
    mutate(result, fields)
    result["result_sha256"] = ct.document_hash(result, fields, "result_sha256")
    with pytest.raises(lc.Refusal) as error:
        lc.check(problem, arrays, result, fields)
    try:
        ct.validate_result(result, fields, problem, arrays)
        theirs = None
    except (ct.ContractError, KeyError, TypeError, AttributeError, ValueError) as problem_seen:
        theirs = getattr(problem_seen, "code", type(problem_seen).__name__)
    assert error.value.code == code
    assert (theirs is None) == (label in ("version_is_a_boolean", "interior_value_no_number")), theirs


def test_result_that_names_another_document_is_an_estimate():
    """R5: a result of another problem, one that was edited, one for a query that is not there, and one of a formulation
    that is not admitted."""
    problem, arrays, result, fields = stored("vm_plate_shear", ct.CONTROL_ID)
    for change, code, again in ((dict(problem_sha256="0" * 64), "hash_mismatch", True), (dict(value=2.0), "hash_mismatch", False),
                                (dict(query_id="other"), "query_mismatch", True), (dict(formulation="x.upper.v9"), "formulation_not_admitted", True)):
        doc = dict(result, **change)
        if again:
            doc["result_sha256"] = ct.document_hash(doc, fields, "result_sha256")
        estimate(problem, arrays, doc, fields, code)


def test_ranges_of_a_result_are_tested_one_by_one():
    """R5 (19.6.1, rule 2): the value, the velocity and L_ref times the spin of a plate, each out of range alone. A value
    out of range is no candidate, whatever its field gives."""
    for formulation in (ct.LOWER_ID, ct.CONTROL_ID):
        problem, arrays, result, fields = stored("vm_plate_shear", formulation)
        for value in (0.0, 1e-31, -1e31):
            doc = dict(result, value=value, objective=-value if formulation == ct.LOWER_ID else value)
            doc["result_sha256"] = ct.document_hash(doc, fields, "result_sha256")
            estimate(problem, arrays, doc, fields, "no_candidate")
    model = lc.Model(problem, arrays)
    system = lc.UpperSystem(model, lc.Query(model, problem["queries"][0]), ct.CONTROL_ID)

    def in_range(speed=1.0, spin=0.0, value=1.0):
        footing = speed * fields["footing_velocity"] + np.array([[0, 0, 0, 0, spin, 0]])
        with np.errstate(over="ignore", invalid="ignore"):
            return lc.UpperState(model, system, system.query, system.pack(speed * fields["velocity"], footing)).in_range(value)
    assert in_range() and in_range(1e20) and in_range(spin=0.5e30) and in_range(value=-1e30)
    assert not in_range(value=None) and not in_range(value=0.0) and not in_range(value=2e30)
    assert not in_range(1e-31) and not in_range(1e31) and not in_range(spin=2e30)
    # A unit of the load is now 1e25 k: a reference stress beyond the range with a value inside it, and the other way round.
    problem = copy.deepcopy(problem)
    problem["queries"][0]["F1"] = [[1e25, 0, 0, 0, 0, 0]]
    ct.rehashed_problem(problem, arrays)
    model = lc.Model(problem, arrays)
    system = lc.UpperSystem(model, lc.Query(model, problem["queries"][0]), ct.CONTROL_ID)
    assert in_range(value=1e-20) and not in_range(value=1e10) and not in_range(value=1e-31)


# ---------------------------------------------------------------------------------------------
# After the review of version 0.3.0: one record for each rule of the readers (R5)
# ---------------------------------------------------------------------------------------------

def bent_at(document, changes):
    """A copy with entries replaced: "kappa.residual" names an entry of an entry, and a function gets the old value."""
    document = copy.deepcopy(document)
    for path, item in changes.items():
        *outer, last = path.split(".")
        target = document
        for key in outer:
            target = target[int(key)] if isinstance(target, list) else target[key]
        last = int(last) if isinstance(target, list) else last
        if item is LEFT_OUT:
            del target[last]
        else:
            target[last] = item(target[last]) if callable(item) else item
    return document


LEFT_OUT = object()
TWICE, HALF = (lambda value: 2.0 * value), (lambda value: 0.5 * value)


METHOD_BASES = {}


def method_base(kind):
    """(certificate, method report, result arrays, problem and result) of one run for each kind of report, made once."""
    if kind in METHOD_BASES:
        return METHOD_BASES[kind]
    if kind == "dense":
        case, options = stored("vm_plate_shear", ct.LOWER_ID), {}
    elif kind == "eigen":
        case, options = stored("vm_plate_shear", ct.LOWER_ID), {"dense_entries_max": 0}
    elif kind == "second":
        problem, arrays = ct.build_case_problem(ct.parse_case_text(ct.SLIP_BLOCK_CASE)["vm_slip_block"], 0)
        sigma = np.zeros((len(arrays["tets"]), 4, 6))
        sigma[..., :3], sigma[..., 3] = -1e4, 0.9
        case, options = (problem, arrays, *lower_result("vm_slip_block", problem, arrays, 0.9, sigma)), {}
    elif kind == "face":
        case, options = apex_fixture("apex_zero_full_face"), {}
    else:
        case, options = stored("vm_plate_shear", ct.CONTROL_ID), {}
    outcome = certified(*case, **options)
    METHOD_BASES[kind] = outcome.certificate, outcome.method, case[3], case[:3]
    return METHOD_BASES[kind]


COLUMNS = {"kappa.method": "eigen_normal_columns"}
METHOD_RULES = [
    ("format", "upper", {"format": "other"}, "method_report_missing"), ("version", "upper", {"format_version": 1}, "method_report_missing"),
    ("key_missing", "upper", {"rows_skipped": LEFT_OUT}, "method_keys"), ("key_unknown", "upper", {"note": 1}, "method_keys"),
    ("tied_to_another", "upper", {"certificate_sha256": "0" * 64}, "method_certificate_hash"),
    *[("other_" + key, "upper", {key: "x"}, "method_identity") for key in ("problem_sha256", "result_sha256", "query_id", "formulation", "checker")],
    ("tolerances", "upper", {"tolerances.TOL_RANK": 1e-3}, "tolerances"),
    ("kappa_no_object", "upper", {"kappa": [1.0]}, "method_kappa"), ("kappa_key_missing", "upper", {"kappa.residual": LEFT_OUT}, "method_kappa"),
    ("kappa_key_unknown", "upper", {"kappa.note": 1}, "method_kappa"), ("kappa_method", "upper", {"kappa.method": "lanczos"}, "method_kappa"),
    *[("kappa_text_" + key, "upper", {"kappa." + key: "1"}, "method_kappa") for key in ("sigma_max_upper", "sigma_min_lower", "kappa_upper",
                                                                                        "perturbation_bound")],
    ("smallest_value_zero", "upper", {"kappa.sigma_min_lower": 0.0}, "method_kappa"),
    ("perturbation_negative", "upper", {"kappa.perturbation_bound": -1e-20}, "method_kappa"),
    ("values_swapped", "upper", {"kappa.sigma_max_upper": lambda value: 1e-6 * value}, "method_kappa"),
    ("residual_of_dense_values", "upper", {"kappa.residual": 0.0}, "method_kappa"),
    ("completeness_of_dense_values", "upper", {"kappa.completeness": {"route": "inertia", "shift": 1.0, "count_below": 0}}, "method_kappa"),
    ("residual_missing", "eigen", {"kappa.residual": None}, "method_kappa"),
    ("residual_negative", "eigen", {"kappa.residual": -1e-20}, "method_kappa"),
    ("quotient", "upper", {"kappa.sigma_max_upper": TWICE}, "method_kappa_not_proved"),
    ("other_kappa", "upper", {"kappa.kappa_upper": TWICE}, "method_kappa_mismatch"),
    ("completeness_missing", "eigen", {"kappa.completeness": None}, "method_kappa_completeness"),
    ("completeness_key", "eigen", {"kappa.completeness.note": 1}, "method_kappa_completeness"),
    ("completeness_route", "eigen", {"kappa.completeness.route": "ritz"}, "method_kappa_completeness"),
    ("completeness_shift", "eigen", {"kappa.completeness.shift": "1"}, "method_kappa_completeness"),
    ("completeness_count", "eigen", {"kappa.completeness.count_below": -1}, "method_kappa_completeness"),
    ("completeness_count_no_integer", "eigen", {"kappa.completeness.count_below": float}, "method_kappa_completeness"),
    ("completeness_other_count", "eigen", {"kappa.completeness.count_below": lambda value: value - 1}, "method_kappa_completeness"),
    ("completeness_of_columns", "eigen", COLUMNS, "method_kappa_completeness"),
    ("shift_below_residual", "eigen", {"kappa.completeness.shift": 1e-30}, "method_kappa_completeness"),
    ("bound_beyond_the_shift", "eigen", {"kappa.completeness.shift": lambda value: 0.5 * value}, "method_kappa_not_proved"),
    ("move_bound_missing", "dense", {"move_bound": None}, "method_move_bound"),
    ("move_bound_of_an_upper", "upper",
     {"move_bound": {"route": "double", "eta": 0.0, "eta_double": 0.0, "load_defect_double": 0.0, "refinement_steps": 0}},
     "method_move_bound"),
    ("move_bound_no_object", "dense", {"move_bound": 1.0}, "method_move_bound"),
    ("move_bound_route", "dense", {"move_bound.route": "quad"}, "method_move_bound"),
    ("move_bound_key", "dense", {"move_bound.note": 0.0}, "method_move_bound"),
    ("move_bound_key_missing", "dense", {"move_bound.eta_double": LEFT_OUT}, "method_move_bound"),
    ("move_bound_negative", "dense", {"move_bound.load_defect_double": -1.0}, "method_move_bound"),
    ("move_bound_steps", "second", {"move_bound.refinement_steps": 0.5}, "method_move_bound"),
    ("move_bound_steps_of_one_evaluation", "dense", {"move_bound.refinement_steps": 1}, "method_move_bound"),
    ("move_bound_other_eta", "second", {"move_bound.eta": 1e-12}, "method_move_bound"),
    ("move_bound_two_etas", "dense", {"move_bound.eta_double": HALF}, "method_move_bound"),
    ("move_bound_other_load", "dense", {"move_bound.load_defect_double": lambda value: 0.5 * value + 1e-12}, "method_move_bound"),
    ("second_evaluation_without_need", "second", {"move_bound.eta_double": 0.0, "move_bound.load_defect_double": 0.0}, "method_move_bound"),
    ("second_evaluation_not_said", "second", {"move_bound.route": "double"}, "method_move_bound"),
    ("rows_no_object", "dense", {"dependent_rows": 3}, "method_dependent_rows"),
    ("rows_key", "dense", {"dependent_rows.note": 1}, "method_dependent_rows"),
    ("rows_proofs_no_list", "dense", {"dependent_rows.proofs": {}}, "method_dependent_rows"),
    ("rows_count", "dense", {"dependent_rows.n_unknowns": float}, "method_dependent_rows"),
    ("proof_no_object", "dense", {"dependent_rows.proofs.0": "zeros"}, "method_dependent_rows"),
    ("proof_key", "dense", {"dependent_rows.proofs.0.note": 1}, "method_dependent_rows"),
    ("proof_route", "dense", {"dependent_rows.proofs.1.route": "guess"}, "method_dependent_rows"),
    ("proof_count", "dense", {"dependent_rows.proofs.0.count": 0}, "method_dependent_rows"),
    ("zeros_with_a_bound", "dense", {"dependent_rows.proofs.0.residual_bound": 0.0}, "method_dependent_rows"),
    ("proof_without_a_bound", "dense", {"dependent_rows.proofs.1.residual_bound": None}, "method_dependent_rows"),
    ("proof_negative_bound", "dense", {"dependent_rows.proofs.1.residual_bound": -1e-20}, "method_dependent_rows"),
    ("proof_above_the_threshold", "eigen", {"dependent_rows.proofs.1.residual_bound": 1e-3}, "method_dependent_rows"),
    ("more_rank_than_unknowns", "dense", {"dependent_rows.n_unknowns": 1}, "method_dependent_rows"),
    ("consistency_missing", "dense", {"dependent_rows.consistency": None}, "method_consistency"),
    ("consistency_of_an_upper", "upper",
     {"dependent_rows.consistency": {"stress": 0.0, "coefficient_error": 0.0, "identity_ratio": 0.0, "reference_load": 0.0, "dead_load": 0.0}},
     "method_consistency"),
    ("consistency_key", "dense", {"dependent_rows.consistency.note": 0.0}, "method_consistency"),
    ("consistency_stress", "dense", {"dependent_rows.consistency.stress": 1e-11}, "method_consistency"),
    ("consistency_stress_above_the_threshold", "dense",
     {"dependent_rows.consistency.stress": 1e-6, "dependent_rows.consistency.coefficient_error": 1e-5}, "method_consistency"),
    ("consistency_ratio", "dense", {"dependent_rows.consistency.identity_ratio": 1.01}, "method_consistency"),
    ("consistency_reference_load", "dense", {"dependent_rows.consistency.reference_load": 2e-12}, "method_consistency"),
    ("consistency_dead_load", "dense", {"dependent_rows.consistency.dead_load": 2e-12}, "method_consistency"),
    ("skipped_no_count", "dense", {"rows_skipped": lambda value: float(value)}, "method_rows_skipped"),
    ("skipped_without_proof", "dense", {"rows_skipped": lambda value: value + 1}, "method_rows_skipped"),
    ("rank_without_proof", "dense", {"dependent_rows.rank": lambda value: value + 1}, "method_rows_skipped"),
    ("interior_no_object", "upper", {"interior_field": "none"}, "method_interior"),
    ("interior_key", "upper", {"interior_field.note": 1}, "method_interior"),
    ("interior_source", "upper", {"interior_field": {"source": "guess", "sha256": "0" * 64}}, "method_interior"),
    ("none_with_a_hash", "upper", {"interior_field.sha256": "0" * 64}, "method_interior"),
    ("zero_with_a_hash", "dense", {"interior_field": {"source": "zero", "sha256": "0" * 64}}, "method_interior"),
    ("zero_of_an_upper", "upper", {"interior_field": {"source": "zero", "sha256": None}}, "method_interior"),
    ("interior_hash", "dense", {"interior_field": {"source": "result", "sha256": "xyz"}}, "method_interior"),
    ("interior_not_in_the_result", "dense", {"interior_field": {"source": "result", "sha256": "0" * 64}}, "method_interior"),
    ("face_no_object", "face", {"apex_zero": 4}, "method_apex_zero"), ("face_key", "face", {"apex_zero.note": 1}, "method_apex_zero"),
    ("face_count", "face", {"apex_zero.count": 0}, "method_apex_zero"), ("face_hash", "face", {"apex_zero.sha256": "xyz"}, "method_apex_zero"),
    ("face_forced", "face", {"apex_zero.z_forced": "maybe"}, "method_apex_zero"), ("face_not_said", "face", {"apex_zero": None}, "method_apex_zero"),
    ("face_of_a_plain_result", "upper", {"apex_zero": {"count": 1, "sha256": "0" * 64, "z_forced": "absent"}}, "method_apex_zero"),
]


@pytest.mark.parametrize("label,kind,changes,code", METHOD_RULES, ids=[item[0] for item in METHOD_RULES])
def test_every_rule_on_a_method_report_has_a_report_that_breaks_it(label, kind, changes, code):
    """R5 (15.9): for each rule one report that breaks it and no other. The contract's validator refuses the same reports."""
    certificate, method, arrays, _ = method_base(kind)
    assert lc.method_failures(certificate, method) == [] == lc.method_failures(certificate, method, arrays)
    bent = bent_at(method, changes)
    assert lc.method_failures(certificate, bent, arrays) == [code]
    assert lc.method_failures(certificate, bent) == ([] if label == "interior_not_in_the_result" else [code])
    with pytest.raises((ct.ContractError, KeyError, TypeError, AttributeError)):
        ct.validate_method_report(bent, certificate, result_arrays=arrays)


@pytest.mark.parametrize("kind,change,code", [
    ("upper", dict(repair_mu=1e-9), "method_interior"), ("upper", dict(rho_apex=0.0), "method_apex_zero"),
    ("face", dict(rho_apex=None), "method_apex_zero"),
    ("dense", dict(move_bound=None), "method_move_bound"), ("dense", dict(omega_eq=None), "method_move_bound"),
    ("dense", dict(move_bound=lambda value: 1.001 * value), "method_move_bound"),
    ("dense", dict(load_defect=lambda value: 1.001 * value), "method_move_bound"),
    ("upper", dict(kappa_eq=None), "method_kappa_mismatch")],
    ids=["repair", "apex", "no_apex", "no_move", "no_omega", "other_move", "other_load", "no_kappa"])
def test_every_rule_between_a_certificate_and_its_report_has_a_pair_that_breaks_it(kind, change, code):
    """R5 (15.9): the rules that compare the report with a number of its certificate, here with that number changed."""
    certificate, method, arrays, _ = method_base(kind)
    (key, item), = change.items()
    bent, report = edited(certificate, method, **{key: item(certificate["checks"][key]) if callable(item) else item})
    assert lc.method_failures(bent, report, arrays) == [code]
    with pytest.raises((ct.ContractError, KeyError, TypeError)):
        ct.validate_method_report(report, bent, result_arrays=arrays)
    assert lc.method_failures(bent, 7) == ["method_report_missing"] == lc.method_failures(bent, None)


def test_a_face_belongs_to_an_upper_and_to_its_result():
    """R5 (19.2.1 item 12): a report of a face beside a certificate that shows rho_apex, for a Lower and for an Upper whose
    result declares none."""
    face = {"count": 1, "sha256": "0" * 64, "z_forced": "absent"}
    for kind in ("dense", "upper"):
        certificate, method, arrays, _ = method_base(kind)
        bent, report = edited(certificate, dict(method, apex_zero=face), rho_apex=0.0)
        assert lc.method_failures(bent, report, arrays) == ["method_apex_zero"]
        assert lc.method_failures(bent, report) == (["method_apex_zero"] if kind == "dense" else [])
    certificate, method, arrays, _ = method_base("face")
    bent, report = edited(certificate, dict(method, apex_zero=None), rho_apex=None)
    assert lc.method_failures(bent, report, arrays) == ["method_apex_zero"] and lc.method_failures(bent, report) == []


def test_kept_singular_values_are_separated_from_the_skipped_ones():
    """R5 (17.1, 15.9): a smallest kept value above the rank threshold by less than the bound of the skipped ones proves no
    rank. The pair below is consistent in everything else, for a system with kappa just under 1 / TOL_RANK."""
    certificate, method, arrays, _ = method_base("dense")
    kappa = method["kappa"]
    threshold = T["TOL_RANK"] * kappa["sigma_max_upper"]
    bound = max(proof["residual_bound"] or 0.0 for proof in method["dependent_rows"]["proofs"])
    for above, good in ((2.0, True), (0.5, False)):
        smallest = threshold + above * bound
        report = bent_at(method, {"kappa.sigma_min_lower": smallest, "kappa.kappa_upper": kappa["sigma_max_upper"] / smallest,
                                  "move_bound.eta": 0.0, "move_bound.eta_double": 0.0})
        bent, report = edited(certificate, report, kappa_eq=report["kappa"]["kappa_upper"], omega_eq=0.0, move_bound=0.0)
        assert lc.method_failures(bent, report, arrays) == ([] if good else ["method_dependent_rows"])
        if not good:
            with pytest.raises(ct.ContractError) as error:
                ct.validate_method_report(report, bent, result_arrays=arrays)
            assert error.value.code == "method_dependent_rows"


ABOVE = 1.0 + 1e-6
CERTIFICATE_RULES = [
    ("format", "upper", {"format": "other"}, "format"), ("version", "upper", {"format_version": 1}, "format_version"),
    ("version_boolean", "upper", {"format_version": False}, "format_version"),
    ("key_unknown", "upper", {"note": 1}, "unknown_key"), ("key_missing", "upper", {"floor": LEFT_OUT}, "missing_key"),
    ("checker_no_object", "upper", {"checker": "x"}, "checker_identity"), ("checker_key", "upper", {"checker.date": "x"}, "checker_identity"),
    ("checker_no_text", "upper", {"checker.version": 3}, "checker_identity"), ("checker_empty", "upper", {"checker.name": ""}, "checker_identity"),
    ("checker_withdrawn", "upper", {"checker.version": "0.3.0"}, "checker_withdrawn"),
    ("checker_later", "upper", {"checker.version": "9.9"}, "checker_version"),
    ("tolerances", "upper", {"tolerances.TOL_RANK": 1e-3}, "tolerances"),
    ("bound", "upper", {"bound": "middle"}, "formulation_not_admitted"),
    ("formulation", "upper", {"formulation": ct.LOWER_ID}, "formulation_not_admitted"),
    ("checks_no_object", "upper", {"checks": [1.0]}, "certificate_checks"), ("checks_key", "upper", {"checks.note": 1.0}, "certificate_checks"),
    ("checks_no_number", "upper", {"checks.rho_bc": "0"}, "certificate_checks"),
    ("flow_rule", "upper", {"flow_rule": "non_associated"}, "certificate_flow_rule"),
    ("domain_claim", "upper", {"domain_claim": "box"}, "domain_claim"), ("reasons_no_list", "upper", {"reasons": {}}, "certificate_reason"),
    ("reasons_code", "upper", {"classification": "estimate", "value_certified": None, "floor": None, "reasons": ["because"]}, "certificate_reason"),
    ("reasons_of_a_bound", "upper", {"reasons": ["value_mismatch"]}, "certificate_reason"),
    ("estimate_without_a_reason", "upper", {"classification": "estimate", "value_certified": None, "floor": None}, "certificate_reason"),
    ("classification", "upper", {"classification": "maybe", "value_certified": None, "floor": None, "reasons": ["value_mismatch"]},
     "certificate_classification"),
    ("estimate_with_a_value", "upper", {"classification": "estimate", "reasons": ["value_mismatch"], "floor": None}, "certificate_value"),
    ("estimate_with_a_floor", "upper", {"classification": "estimate", "reasons": ["value_mismatch"], "value_certified": None}, "certificate_value"),
    ("criteria_no_list", "upper", {"criteria": "von_mises"}, "certificate_lists"),
    ("criteria_twice", "upper", {"criteria": ["von_mises", "von_mises"]}, "certificate_lists"),
    ("laws_unsorted", "upper", {"interface_laws": ["bonded", "a"]}, "certificate_lists"),
    ("problem_hash", "upper", {"problem_sha256": "x"}, "certificate_identity"),
    ("result_hash", "upper", {"result_sha256": "X" * 64}, "certificate_identity"), ("query_id", "upper", {"query_id": 3}, "certificate_identity"),
    *[("missing_" + key, "upper", {"checks." + key: None}, key)
      for key in ("omega_eq", "kappa_eq", "tau_eq", "projection_move", "repair_mu", "straightness_max", "rho_defect", "reference_stress",
                  "rho_flow", "speed_ratio", "work_reference")],
    *[("missing_" + key, "dense", {"checks." + key: None}, key) for key in ("rho_cone", "move_bound", "load_defect")],
    ("missing_rho_jump_cone", "face", {"checks.rho_jump_cone": None}, "rho_jump_cone"),
    *[("missing_" + key, "upper", {key: None}, key) for key in ("value_candidate", "value_certified", "floor")],
    ("omega_above", "upper", {"checks.omega_eq": lc.TAU_EQ * ABOVE}, "omega_eq"),
    ("omega_negative", "upper", {"checks.omega_eq": -1e-20}, "omega_eq"),
    ("tau", "upper", {"checks.tau_eq": lc.TAU_EQ * ABOVE}, "tau_eq"), ("kappa_below_one", "upper", {"checks.kappa_eq": 0.5}, "kappa_eq"),
    ("kappa_above_the_cap", "upper", {"checks.kappa_eq": T["TOL_KAPPA_CAP"] * ABOVE, "checks.omega_eq": 0.0}, "kappa_eq"),
    ("move_above", "upper", {"checks.projection_move": T["TOL_PROJECTION_MOVE"] * ABOVE}, "projection_move"),
    ("move_negative", "upper", {"checks.projection_move": -1e-20}, "projection_move"),
    ("repair_above", "upper", {"checks.repair_mu": T["TOL_REPAIR_MAX"] * ABOVE}, "repair_mu"),
    ("repair_negative", "upper", {"checks.repair_mu": -1e-20}, "repair_mu"),
    ("straightness_above", "upper", {"checks.straightness_max": T["TOL_GEOM_STRAIGHT"] * ABOVE}, "straightness_max"),
    ("straightness_negative", "upper", {"checks.straightness_max": -1e-20}, "straightness_max"),
    ("value_not_explained", "upper", {"value_candidate": lambda value: 1.01 * value}, "value_candidate"),
    ("value_range", "upper", {key: lambda value: 1e31 * value for key in ("value_candidate", "value_certified", "floor")}, "value_certified"),
    ("reference_negative", "upper", {"checks.reference_stress": -1.0}, "reference_stress"),
    ("reference_range", "upper", {"checks.reference_stress": 1e31}, "reference_stress"),
    ("defect_negative", "upper", {"checks.rho_defect": -1e-20}, "rho_defect"),
    ("move_bound_below_the_product", "dense", {"checks.omega_eq": lc.TAU_EQ, "checks.move_bound": 0.0}, "move_bound"),
    ("cone_without_clearance", "dense", {"checks.rho_cone": -T["TOL_CONE_MARGIN"]}, "rho_cone"),
    ("load_negative", "dense", {"checks.load_defect": -1e-20}, "load_defect"),
    ("load_above_the_defect", "dense", {"checks.load_defect": lambda value: 1.001 * value}, "load_defect"),
    ("defect_not_of_its_parts", "dense", {"checks.load_defect": 0.0}, "rho_defect"),
    *[("lower_with_" + key, "dense", {"checks." + key: 1.0}, key) for key in ("speed_ratio", "rho_flow", "rho_jump_cone", "work_reference",
                                                                              "rho_apex")],
    *[("upper_with_" + key, "upper", {"checks." + key: 1e-12}, key) for key in ("move_bound", "load_defect", "rho_cone")],
    ("speed_below_one", "upper", {"checks.speed_ratio": 1.0 - 1e-6}, "speed_ratio"),
    ("flow_above", "upper", {"checks.rho_flow": T["TOL_CONE_MARGIN"] * ABOVE}, "rho_flow"),
    ("flow_negative", "upper", {"checks.rho_flow": -1e-20}, "rho_flow"),
    ("jump_above", "face", {"checks.rho_jump_cone": T["TOL_CONE_MARGIN"] * ABOVE}, "rho_jump_cone"),
    ("jump_negative", "face", {"checks.rho_jump_cone": -1e-20}, "rho_jump_cone"),
    ("no_work", "upper", {"checks.work_reference": 0.0}, "work_reference"),
    ("apex_above", "face", {"checks.rho_apex": T["TOL_CONE_MARGIN"] * ABOVE}, "rho_apex"),
    ("floor", "upper", {"floor": lambda value: 0.999 * value}, "floor"),
]


SEVERAL = ("defect_negative", "load_negative", "load_above_the_defect")       # rho_defect is the larger of its two parts
# The contract's validator lets these pass: it holds a certificate against limits, not against signs and foreign numbers.
CHECKER_ONLY = ("version_boolean", "checker_later", "checks_no_number", "omega_negative", "straightness_negative", "reference_negative",
                "lower_with_rho_flow", "lower_with_rho_jump_cone", "lower_with_work_reference", "upper_with_rho_cone", "flow_negative",
                "jump_negative")


@pytest.mark.parametrize("label,kind,changes,code", CERTIFICATE_RULES, ids=[item[0] for item in CERTIFICATE_RULES])
def test_every_rule_on_a_certificate_has_a_document_that_breaks_it(label, kind, changes, code):
    """R5 (15.6, 17.7): the same for the certificate, read by itself. (kappa omega <= TOL_FLOOR_MAX has no document of its own:
    the limits on kappa and on omega imply it.)"""
    assert T["TOL_KAPPA_CAP"] * lc.TAU_EQ < T["TOL_FLOOR_MAX"]
    certificate, _, _, case = method_base(kind)
    assert lc.certificate_form_failures(certificate, "ray") == []
    bent = bent_at(certificate, changes)
    failures = lc.certificate_form_failures(bent, "ray")
    assert failures == [code] or label in SEVERAL and code in failures, failures
    report = edited(bent, method_base(kind)[1])[1]
    assert lc.gate_failures(bent, "ray", report) and not lc.gate_admissible(bent, "ray", report)
    try:
        ct.validate_certificate(bent, *case)
        both = False
    except (ct.ContractError, KeyError, TypeError, AttributeError):
        both = True
    assert both == (label not in CHECKER_ONLY)


FEASIBILITY_RULES = [
    ("format", {"format": "other"}, "format"), ("version", {"format_version": 1}, "format_version"),
    ("key_missing", {"rank": LEFT_OUT}, "missing_key"),
    ("formulation", {"formulation": ct.LOWER_ID}, "formulation_not_admitted"), ("status", {"status": "maybe"}, "feasibility_status"),
    ("number", {"numerator": "0"}, "feasibility_number"), ("negative", {"numerator": -1e-20}, "feasibility_number"),
    ("denominator", {"denominator": 0.0}, "feasibility_number"), ("ratio", {"numerator": lambda value: value + 1.0}, "feasibility_ratio"),
    ("rank_missing", {"rank": None}, "feasibility_rank"), ("nullity_alone", {"rank": None, "footing_modes": None}, "feasibility_rank"),
    ("modes_alone", {"rank": None, "nullity": None}, "feasibility_rank"), ("rank_no_count", {"rank": 0.5}, "feasibility_rank"),
    ("nullity", {"nullity": lambda value: value + 1}, "feasibility_rank"), ("modes_no_count", {"footing_modes": 1.5}, "feasibility_rank"),
    *[("witness_without_" + key[8:], {key: None}, "feasibility_witness") for key in ("witness_result_sha256", "witness_residual",
                                                                                     "witness_projection_move",
                                                                                      "witness_omega_eq", "witness_rho_defect")],
    ("work_without_a_witness", {**{key: None for key in ("witness_result_sha256", "witness_residual", "witness_projection_move", "witness_omega_eq",
                                                          "witness_rho_defect")}, "status": "inconclusive"}, "feasibility_witness"),
    ("ratio_too_large", {"rho_feas": 1e-3, "numerator": lambda value: 1e-3, "denominator": 1.0}, "feasibility_verdict"),
    ("no_mode", {"footing_modes": 0}, "feasibility_verdict"), ("witness_hash", {"witness_result_sha256": "x"}, "feasibility_verdict"),
    ("witness_negative", {"witness_residual": -1e-20}, "feasibility_verdict"),
    ("witness_no_number", {"witness_omega_eq": "0"}, "feasibility_verdict"),
    ("witness_work", {"witness_work_reference": 0.5 * T["TOL_WORK_MIN"]}, "feasibility_verdict"),
    ("witness_work_text", {"witness_work_reference": "1"}, "feasibility_verdict"),
]


@pytest.mark.parametrize("label,changes,code", FEASIBILITY_RULES, ids=[item[0] for item in FEASIBILITY_RULES])
def test_every_rule_on_a_feasibility_record_has_a_record_that_breaks_it(label, changes, code):
    """R5 (15.5, 11.1): the same for the feasibility record."""
    if "feasibility" not in METHOD_BASES:
        METHOD_BASES["feasibility"] = lc.feasibility(*stored("vm_plate_shear", ct.CONTROL_ID))[0]
    record = METHOD_BASES["feasibility"]
    assert lc.feasibility_form_failures(record) == [] and record["footing_modes"] >= 1
    failures = lc.feasibility_form_failures(bent_at(record, changes))
    assert code in failures or failures == ["feasibility_malformed"], failures
    assert not lc.gate_admissible(bent_at(record, changes))


# ---------------------------------------------------------------------------------------------
# After the review of version 0.3.0: each stop of the two procedures (R5)
# ---------------------------------------------------------------------------------------------

def test_a_record_that_contradicts_itself_is_not_written(monkeypatch):
    """R5 (15.8, 19.6.5): a refusal names a known kind, stage and budget; a run stops with a code of 17.7 only; a final
    check certifies nothing; and a finished certificate that fails its own reader becomes a refusal."""
    problem, arrays, result, fields = stored("vm_plate_shear", ct.CONTROL_ID)
    size = {"n_rows": 1, "n_unknowns": 1, "nnz": 1}
    good = dict(kind="capacity", stage="projection", detail="why", resources=size, exceeded="time")
    assert lc.refusal_record(problem, result, **good)["budget"]["exceeded"] == "time"
    for change in (dict(kind="mood"), dict(stage="lunch"), dict(detail=""), dict(detail=3), dict(exceeded="patience")):
        with pytest.raises(lc.Refusal) as error:
            lc.refusal_record(problem, result, **{**good, **change})
        assert error.value.code == "refusal_record"
    run = lc._Run(problem, result, lc.Model(problem, arrays), "upper", None, {})
    with pytest.raises(lc.Refusal) as error:
        run.stop("because")
    assert error.value.code == "reason_code"
    run.final_only = True
    with pytest.raises(lc.Refusal) as error:
        run.finish([])
    assert error.value.code == "checker_internal"

    class Endless:
        move_bound, load_defect, decided = math.inf, 0.0, (0.0, 0.0)
    assert not run.record_measure(Endless, 0.0) and run.checks["move_bound"] is None and run.checks["load_defect"] is None
    Endless.move_bound = 1e-9
    assert run.record_measure(Endless, 0.0) and run.checks["move_bound"] == 1e-9
    monkeypatch.setattr(lc.UpperState, "speed_ratio", lambda self: 0.5)
    outcome = lc.check(problem, arrays, result, fields)
    assert outcome.certificate is None and outcome.refusal["stage"] == "procedure" and "contradicts itself: speed_ratio" in outcome.refusal["detail"]


def leaning_press(value_shift=0.0, interior=None, interior_value=None):
    """``ct.support_shear`` with half of its side tractions, its plate moved by d = (0.6, 0.8, 0): the uniform stress
    sigma_xy = 1/2, sigma_yy = 3/2 is at yield and gives d^T R = 1.5, and sigma_yy = 0 is inside and gives 0.3."""
    problem, arrays = ct.support_shear((0.6, 0.8, 0, 0, 0, 0))
    arrays["t0"] = 0.5 * arrays["t0"]
    ct.rehashed_problem(problem, arrays)
    sigma = np.zeros((len(arrays["tets"]), 4, 6))
    sigma[..., 3], inner = 0.5, sigma.copy()
    inner[..., 3], sigma[..., 1] = 0.5, 1.5
    if interior is not None:
        inner = interior(arrays, inner)
    extra = {} if interior_value is None else dict(extra_fields={"interior_sigma": inner}, interior_value=interior_value)
    return (problem, arrays, *lower_result("vm_plate_shear", problem, arrays, 1.5 * (1.0 + value_shift), sigma, **extra))


def test_support_lower_is_repaired_by_an_interior_field_of_its_own(monkeypatch):
    """R5 (17.3 step 5): the interior field of a support Lower states its own d^T R, meets the rows, and is projected to
    the floor; each of the three alone makes it no interior field."""
    outcome = certified(*leaning_press(interior_value=0.3))
    assert 1.5 * (1.0 - 1e-9) < outcome.certificate["value_certified"] < 1.5 and outcome.certificate["checks"]["repair_mu"] > 0.0
    estimate(*leaning_press(), "no_interior_field")
    estimate(*leaning_press(value_shift=2e-6, interior_value=0.3), "value_mismatch")
    estimate(*leaning_press(interior_value=0.3 * (1.0 + 2e-6)), "interior_field_invalid")

    def off_the_rows(arrays, inner):
        inner[..., 0] = 1e-4 * (1.0 + arrays["nodes"][arrays["tets"][:, :4], 0])
        return inner
    estimate(*leaning_press(interior=off_the_rows, interior_value=0.3), "interior_field_invalid")
    real, calls = lc.project, []

    def coarse(*args, **kwargs):
        calls.append(1)
        x, omega, sweeps = real(*args, **kwargs)
        return x, (2.0 * lc.TAU_EQ if len(calls) == 2 else omega), sweeps
    monkeypatch.setattr(lc, "project", coarse)
    estimate(*leaning_press(interior_value=0.3), "interior_field_invalid")
    assert len(calls) == 2


def inclined_rollers(formulation, noise=0.0, turn=None):
    """The block between two rollers of ``vm_roller_tension``, of a frictional soil and turned in space, so that each roller row
    has three entries. The velocity stretches the block and lies 1e-7 outside its flow cone; the interior field dilates it.
    Without friction every element would add rows; with it the rows of the rollers are the whole system."""
    turn = np.linalg.qr(np.random.default_rng(5).standard_normal((3, 3)))[0] if turn is None else np.array(turn)
    problem, arrays, _, _ = stored("vm_roller_tension", ct.LOWER_ID)
    problem, arrays = copy.deepcopy(problem), {key: item.copy() for key, item in arrays.items()}
    problem["regions"][0].update(criterion="drucker_prager", alpha=0.2)
    x, turn = arrays["nodes"].copy(), turn * np.linalg.det(turn)
    arrays["nodes"], arrays["t1"] = x @ turn.T, arrays["t1"] @ turn.T
    ct.rehashed_problem(problem, arrays)
    widening = 0.0
    for _ in range(60):                                                             # theta = 3 sqrt(2) alpha |e| of the rates (0, -c, 1)
        widening = 1.0 - 0.6 * math.sqrt(2.0 * (widening ** 2 + 1.0 - (1.0 - widening) ** 2 / 3.0))
    fields = [np.column_stack([0.0 * x[:, 0], rate * x[:, 1], x[:, 2]]) @ turn.T for rate in (-widening - 1e-7, 0.5)]
    fields[1] += noise * np.random.default_rng(6).standard_normal(x.shape)
    name = "interior_element_velocity" if formulation == ct.JUMP_ID else "interior_velocity"
    interior = {name: fields[1][arrays["tets"]] if formulation == ct.JUMP_ID else fields[1], "interior_footing_velocity": NO_FOOTING}
    return (problem, arrays, *upper_result("vm_roller_tension", problem, arrays, fields[0], NO_FOOTING, formulation, **interior))


def weighed_layer(noise=0.0):
    """The dead-gravity layer, at yield, with the interior field at the multiplier 0.1: 14 of its rows are dependent."""
    problem, arrays, result, fields = stored("vm_dead_gravity_shear_layer", ct.LOWER_ID)
    interior = np.zeros_like(fields["sigma"])
    interior[..., 5] = 0.1 + 0.3 * (1.0 - arrays["nodes"][arrays["tets"][:, :4], 2])
    interior += noise * np.random.default_rng(6).standard_normal(interior.shape)
    return (problem, arrays, *lower_result("vm_dead_gravity_shear_layer", problem, arrays, result["value"], fields["sigma"],
                                           extra_fields={"interior_sigma": interior}, interior_value=0.1))


def loaded_bar():
    """A bar at yield under a dead load, with an interior field: no row is dependent, and its proof is by columns."""
    problem, arrays = case_problem("vm_tension_dead_load", 0)
    sigma = np.zeros((len(arrays["tets"]), 4, 6))
    sigma[..., 0] = ct.S3
    return (problem, arrays, *lower_result("vm_tension_dead_load", problem, arrays, 0.6 * ct.S3, sigma,
                                           extra_fields={"interior_sigma": 0.5 * sigma}, interior_value=0.1 * ct.S3))


# Repairs by a supplied interior field: the candidate, how the sparse route proves its kappa_eq, the rows it proves
# dependent, the factorisations up to the end of the first projection, and the sweeps that the interior field needs.
REPAIRS = {
    "layer": (lambda: weighed_layer(1e-9), "eigen_normal_rows", 14, 5, 1),
    "press": (lambda: leaning_press(interior_value=0.3), "eigen_normal_rows", 4, 4, 0),
    "bar": (loaded_bar, "eigen_normal_columns", 0, 2, 0),
    "rollers": (lambda: inclined_rollers(ct.CONTROL_ID, 1e-9), "eigen_normal_rows", 0, 3, 1),
    "rollers, jumps": (lambda: inclined_rollers(ct.JUMP_ID), "eigen_normal_rows", 0, 3, 1),
}


@pytest.mark.parametrize("name", REPAIRS)
def test_a_repair_takes_one_proof_and_one_more_factorisation(name, monkeypatch):
    """0.3.2 (17.3 step 5, 17.4 step 4): the interior field is projected and tested, and its scales need no kappa_eq. The proof
    is made once, for the candidate, and the certificate describes it. The interior field costs one factorisation for all its
    sweeps, or none by columns. No factor is alive when the next one is built, also when the final scales of an Upper need a
    proof of their own. Each of the two fields is projected in its own scales."""
    import weakref
    proofs, factors, projected, alive, orders, svds = [], [], [], weakref.WeakSet(), [], []
    real_proof, real_factor, real_project = lc.Conditioning.__init__, lc.FrontalLDL.__init__, lc.project
    real_order, real_svd = lc.elimination_order, lc.scipy.linalg.svd

    def proved(self, *args, **kwargs):
        real_proof(self, *args, **kwargs)
        proofs.append(self)

    def factorised(self, *args, **kwargs):
        assert not len(alive), "one factorisation in memory at a time"
        real_factor(self, *args, **kwargs)
        alive.add(self)
        factors.append(self.n)

    def project(system, scale, x, zero, solver):
        assert solver is proofs[0] or (proofs[0]._dense is None and proofs[0]._lu is None), "nor the decomposition of the dense route"
        own = system.scales(x) if data[2]["bound"] == "upper" else system.scales(
            lc._reference_stress(system.model, system.query, system.value(x), system.sigma(x), system.resultants(x)), system.value(x))
        assert np.allclose(scale, own, rtol=1e-12, atol=0.0) and np.array_equal(solver.scale, scale[solver.cols])
        orders.clear(), svds.clear()
        out = real_project(system, scale, x, zero, solver)
        projected.append((type(solver), out[2], len(factors)))
        if solver is not proofs[0]:
            route = proofs[0].method
            assert not np.array_equal(scale, proofs[0].kept_scale), "a fixture that tells the two scales apart"
            assert (len(svds), len(orders)) == (int(route == "dense_svd"), int(route == "eigen_normal_rows")), "once for all sweeps"
        return out
    make, method, dependent, count, sweeps = REPAIRS[name]
    data = make()
    monkeypatch.setattr(lc.Conditioning, "__init__", proved)
    monkeypatch.setattr(lc.FrontalLDL, "__init__", factorised)
    monkeypatch.setattr(lc, "project", project)
    monkeypatch.setattr(lc, "elimination_order", lambda matrix: orders.append(1) or real_order(matrix))
    monkeypatch.setattr(lc.scipy.linalg, "svd", lambda *args, **kwargs: svds.append(1) or real_svd(*args, **kwargs))
    dense = certified(*data)
    assert len(proofs) == 1 and len(projected) == 2 and not factors and dense.method["kappa"]["method"] == "dense_svd"
    proofs.clear(), projected.clear()
    outcome = certified(*data, dense_entries_max=0)
    assert outcome.certificate["checks"]["repair_mu"] > 0.0 and outcome.method["interior_field"]["source"] == "result"
    assert outcome.certificate["value_certified"] == pytest.approx(dense.certificate["value_certified"], rel=1e-8)
    one = int(method == "eigen_normal_rows")
    assert [kind for kind, _, _ in projected] == [lc.Conditioning, lc.InteriorSolver] and projected[1][1] >= sweeps
    assert [made for _, _, made in projected] == [count, count + one] and len(factors) == count + one
    proof, = proofs
    assert proof.method == method and proof.dependent == dependent
    assert outcome.method["kappa"]["kappa_upper"] == outcome.certificate["checks"]["kappa_eq"] == proof.kappa
    assert outcome.method["kappa"]["completeness"] == proof.completeness and outcome.method["dependent_rows"]["proofs"] == proof.proofs
    if data[2]["bound"] == "upper":
        proofs.clear(), factors.clear()
        monkeypatch.setattr(lc.Conditioning, "for_scales", lambda self, scale: None)
        again = certified(*data, dense_entries_max=0)
        assert len(proofs) == 2 and len(factors) == count + one + 2 and again.certificate["checks"]["kappa_eq"] == proofs[1].kappa


@pytest.mark.parametrize("options", [{}, {"dense_entries_max": 0}])
def test_first_solver_is_released_after_its_last_correction(options, monkeypatch):
    """0.3.2: the choice of the residual (19.6.3) can correct the projected field again, with the solver of the first proof. The
    solver is released after that. Released before, it would solve by LSMR, or factorise once more, and say nothing."""
    problem, arrays = ct.build_case_problem(ct.parse_case_text(ct.SLIP_BLOCK_CASE)["vm_slip_block"], 0)
    sigma = np.zeros((len(arrays["tets"]), 4, 6))
    sigma[..., :3], sigma[..., 3] = -1e9, 0.9
    data = offered("vm_slip_block", problem, arrays, ct.LOWER_ID, {"sigma": sigma, "resultant": ct.fixture_resultant(problem, arrays, sigma)}, 1.2)
    calls, real_correction, real_release = [], lc._correction, lc.MinimumNorm.release
    monkeypatch.setattr(lc, "_correction", lambda *args: calls.append("correct") or real_correction(*args))
    monkeypatch.setattr(lc.MinimumNorm, "release", lambda self: calls.append("release") or real_release(self))
    outcome = lc.check(problem, arrays, *data, **options)
    assert outcome.method["move_bound"]["refinement_steps"] > 0, "the field was corrected after its projection"
    assert calls.count("release") == 1 and calls[-1] == "release"


@pytest.mark.parametrize("name,formulation,options,method,dependent", [
    ("vm_plate_shear", ct.LOWER_ID, {}, "dense_svd", 40), ("vm_plate_shear", ct.LOWER_ID, {"dense_entries_max": 0}, "eigen_normal_rows", 40),
    ("vm_plate_shear", ct.CONTROL_ID, {"dense_entries_max": 0}, "eigen_normal_rows", 40),
    ("vm_plate_shear", ct.JUMP_ID, {"dense_entries_max": 0}, "eigen_normal_rows", 12),
    ("upper3d_fixed_phi20", ct.CONTROL_ID, {"dense_entries_max": 0}, "eigen_normal_columns", 0),
    ("upper3d_fixed_phi20", ct.JUMP_ID, {}, "dense_svd", 0), ("upper3d_fixed_phi20", ct.JUMP_ID, {"dense_entries_max": 0}, "eigen_normal_columns", 0),
    ("apex face", ct.JUMP_ID, {}, "dense_svd", 0), ("apex face", ct.JUMP_ID, {"dense_entries_max": 0}, "eigen_normal_rows", 0),
])
def test_interior_projection_is_the_one_a_proof_of_its_own_would_make(name, formulation, options, method, dependent):
    """0.3.2: on every route of the first proof, for both bounds and with an apex face, the solver gives the minimum-norm
    projection in the scales of the interior field: the one of the dense decomposition that these scales get when they are
    proved themselves, as version 0.3.1 did."""
    apex = None
    if name == "apex face":
        entry, = [item for item in ct.NEGATIVE if item["id"] == "apex_zero_omits_a_condition"]
        problem, arrays, result, fields, _ = ct.apply_negative(entry)
    else:
        problem, arrays = case_problem(name, 1 if name == "vm_plate_shear" else 0)
    model = lc.Model(problem, arrays)
    query = lc.Query(model, problem["queries"][0])
    if formulation == ct.LOWER_ID:
        system = lc.LowerSystem(model, query)
        scales = system.scales(1.0, 1.0), system.scales(3.0, 0.02)
    else:
        if name == "apex face":
            apex = lc.apex_zero_entries(model, result, fields)
            assert len(apex)
        system = lc.UpperSystem(model, query, formulation, apex)
        turning = np.zeros(system.n)
        turning[system.nv:].reshape(-1, 6)[:, 3:] = 50.0
        turning[0] = 1.0
        scales = system.scales(np.zeros(system.n)), system.scales(turning)
    assert not np.any(system.rhs), "so that 0 satisfies the rows, and a field of noise is all departure"
    zero = lc.literal_zeros(system.enforced, system.rhs)
    proof = lc.Conditioning(system.enforced, system.rhs, scales[0], zero, **options)
    assert proof.method == method and proof.dependent == dependent
    start = 1e-7 * scales[1] * np.random.default_rng(9).standard_normal(system.n)
    solver = lc.InteriorSolver(system.enforced, scales[1], proof)
    x, omega, sweeps = lc.project(system, scales[1], start, zero, solver)
    own, _, _ = lc.project(system, scales[1], start, zero, lc.Conditioning(system.enforced, system.rhs, scales[1], zero))
    assert omega <= lc.TAU_EQ and sweeps >= 1 and system.move(start, x, scales[1]) > 1e-8
    assert system.move(x, own, scales[1]) <= 1e-13
    assert not hasattr(solver, "kappa"), "it proves nothing, and says so"
    if method == "eigen_normal_rows":
        proof.factor_bytes_max = 10.0
        with pytest.raises(MemoryError):
            lc.InteriorSolver(system.enforced, scales[1], proof).minimum_norm(np.ones(proof.n_rows))
    other, _, _ = lc.project(system, scales[0], start, zero, lc.Conditioning(system.enforced, system.rhs, scales[0], zero))
    assert (system.move(other, own, scales[1]) > 1e-10) == (name != "apex face"), "which depends on the scales, unless all are equal"


def one_rounding_off(problem, arrays, result, fields):
    """The same result for the body with every vertex moved by a rounding, so that some coefficients are rounding only."""
    problem, arrays = copy.deepcopy(problem), {key: item.copy() for key, item in arrays.items()}
    nodes, tets = arrays["nodes"], arrays["tets"]
    nodes += np.random.default_rng(4).choice([-1, 0, 1], nodes.shape) * np.spacing(1.0)
    for edge, (a, b) in enumerate(ct.EDGES):
        nodes[tets[:, 4 + edge]] = 0.5 * (nodes[tets[:, a]] + nodes[tets[:, b]])
    ct.rehashed_problem(problem, arrays)
    ct.validate_problem(problem, arrays)
    result = dict(result, problem_sha256=problem["problem_sha256"])
    result["result_sha256"] = ct.document_hash(result, fields, "result_sha256")
    return problem, arrays, result, fields


@pytest.mark.parametrize("options", [{}, {"dense_entries_max": 0}])
@pytest.mark.parametrize("name", ["layer", "press", "rollers", "rollers, jumps"])
def test_interior_field_is_projected_by_the_enforced_rows(name, options, monkeypatch):
    """0.3.2 (17.1, 17.3 step 5, 17.4 step 4): the enforced rows define the projection of the interior field too. What they leave
    out is at most 64 u of its row, too little to change a verdict, so the rows of the solver themselves are read here."""
    import scipy.sparse as sp
    if name.startswith("rollers"):
        # The third entry of the rows of the two rollers is a rounding, and the face y = 0, at rest in both fields, is a roller
        # too: where they meet, its rows hold the unknown of that entry.
        data = inclined_rollers(ct.JUMP_ID if "jumps" in name else ct.CONTROL_ID, turn=[[0.8, -0.48, 0.36], [0.6, 0.64, -0.48], [0.0, 0.6, 0.8]])
        data[0]["boundary_sets"][2]["kind"] = "symmetry"
    else:
        data = REPAIRS[name][0]()
    data, real, solvers = one_rounding_off(*data), lc.InteriorSolver.__init__, []
    monkeypatch.setattr(lc.InteriorSolver, "__init__", lambda self, *args: real(self, *args) or solvers.append(self))
    outcome = certified(*data, **options)
    assert outcome.certificate["checks"]["repair_mu"] > 0.0 and outcome.method["interior_field"]["source"] == "result"
    solver, = solvers
    model = lc.Model(*data[:2])
    query = lc.Query(model, data[0]["queries"][0])
    system = lc.LowerSystem(model, query) if data[2]["bound"] == "lower" else lc.UpperSystem(model, query, data[2]["formulation"])

    def scaled(matrix):
        rows = (matrix[solver.rows][:, solver.cols] @ sp.diags(solver.scale)).toarray()
        return rows / np.abs(rows).max(axis=1)[:, None]
    assert np.allclose(solver.a_hat.toarray(), scaled(system.enforced), rtol=1e-14, atol=0.0)
    assert np.count_nonzero(scaled(system.matrix)) > np.count_nonzero(scaled(system.enforced)), "a fixture that tells the two apart"


class RoughPower(float):
    """A number whose power is the farthest double that an error below one unit in the last place allows: the first one that is
    not below the exact value (``up``), or the first one not above it."""
    up = True

    def __pow__(self, exponent):
        exact, value = Fraction(float(self)) ** exponent, float(self) ** exponent
        while Fraction(value) < exact:
            value = math.nextafter(value, math.inf)
        while Fraction(value) > exact:
            value = math.nextafter(value, 0.0)
        return value if Fraction(value) == exact or not self.up else math.nextafter(value, math.inf)


def test_square_of_the_smallest_value_leaves_room_for_any_library():
    """0.3.2: the bound of an eigenvalue route is written so that its exact square lies below shift - residual, the number that
    the readers compare with ``sigma_min_lower ** 2``. A record of 0.3.1, written on a cluster, was refused by a reader there: its
    product rounds to that number, its exact square lies above it, and the power of that library gave the double above."""
    value, limit = RoughPower(0.004028445808339254), 1.622842026812926e-05 - 4.4637403151718153e-11
    assert float(value) * float(value) == limit and Fraction(float(value)) ** 2 > Fraction(limit) and value ** 2 > limit, "that record"
    closest = math.inf
    for seed in range(40):
        rng = np.random.default_rng(seed)
        matrix = lc.sp.diags([rng.uniform(0.05, 1.0, 60), rng.uniform(0.0, 1e-3, 59)], [0, 1]).tocsr()
        made = lc.Conditioning(matrix, np.zeros(60), np.ones(60), np.zeros(60, dtype=bool), dense_entries_max=0)
        lower, limit = float(made.sigma_min_lower), float(made.completeness["shift"] - made.residual)
        assert made.method.startswith("eigen_normal") and Fraction(lower) ** 2 < Fraction(limit) and RoughPower(lower) ** 2 <= limit
        assert made.kappa >= made.sigma_max_upper / made.sigma_min_lower
        closest = min(closest, 1.0 - lower * lower / limit)
        assert Fraction(math.nextafter(math.nextafter(math.nextafter(lower, 1.0), 1.0), 1.0)) ** 2 > Fraction(limit), "no more room than it takes"
    assert closest < 1e-15


@pytest.mark.parametrize("name,formulation", [("vm_plate_shear", ct.CONTROL_ID), ("vm_ground_patch_halfspace", ct.JUMP_ID)])
def test_reports_pass_their_readers_with_any_library(name, formulation):
    """The same through both readers of a report, with powers rounded either way. Where this was written, the bound of 0.3.1 has its
    exact square above shift - residual on these two bodies; the last digits depend on the machine."""
    data = stored(name, formulation)
    outcome = certified(*data, dense_entries_max=0)
    for up in (True, False):
        report = copy.deepcopy(outcome.method)
        report["kappa"]["sigma_min_lower"] = square = RoughPower(report["kappa"]["sigma_min_lower"])
        square.up = up
        assert report["kappa"]["method"].startswith("eigen_normal") and lc.method_failures(outcome.certificate, report) == []
        ct.validate_method_report(report, outcome.certificate, data[0], data[2], data[3], data[1])


def test_row_left_out_wrongly_keeps_its_residual(monkeypatch):
    """0.3.2: the interior solver leaves out the rows that the first proof skipped, and omega runs over all rows. A row that is
    no combination of the others and is left out too makes the interior field invalid; it cannot pass unseen."""
    data, real = weighed_layer(1e-9), lc.InteriorSolver.__init__
    left_out = []

    def spoiled(self, matrix, scale, proof):
        real(self, matrix, scale, proof)
        keep = self._normal_shift[2]
        assert len(keep) == proof.n_rows - proof.dependent
        self._normal_shift = (None, None, np.delete(keep, left_out))
    monkeypatch.setattr(lc.InteriorSolver, "__init__", spoiled)
    certified(*data, dense_entries_max=0)
    for row in (0, 60, 155):
        left_out[:] = [row]
        estimate(*data, "interior_field_invalid", dense_entries_max=0)


def test_interior_field_needs_no_proof_in_its_own_scales():
    """0.3.2: rows that only a small scale brings within the rank threshold of one another. No kappa_eq is proved in these
    scales, and 0.3.1 refused such a run. The field on the rows is what the contract asks for, and that is judged."""
    import scipy.sparse as sp
    matrix, rhs, _, zero = near_dependent_block(0.0)
    column = sp.csr_matrix((np.ones(1), ([59], [0])), shape=(360, 1))
    matrix = sp.hstack([matrix, column]).tocsr()                              # the dependent row now has an unknown of its own
    zero, near = np.append(zero, False), np.append(np.ones(360), 1e-7)
    proof = lc.Conditioning(matrix, rhs, np.ones(361), zero, dense_entries_max=0)
    assert proof.kappa is not None and proof.dependent == 0
    own = lc.Conditioning(matrix, rhs, near, zero, dense_entries_max=0)
    assert own.kappa is None and own.refusal["stage"] == "dependent_rows"

    class System(lc._System):
        def __init__(self):
            self.matrix = self.enforced = matrix
            self.rhs = rhs
    start = 1e-7 * np.random.default_rng(4).standard_normal(361) * (np.arange(361) >= 60) * (near == 1.0)
    assert System().omega(start, near) > 1e6 * lc.TAU_EQ
    x, omega, sweeps = lc.project(System(), near, start, zero, lc.InteriorSolver(matrix, near, proof))
    assert omega <= lc.TAU_EQ and sweeps >= 1 and System().move(x, start, near) <= T["TOL_PROJECTION_MOVE"]


@pytest.mark.parametrize("fault,kind", [(MemoryError("no room"), "capacity"), (RuntimeError("zero pivot"), "conditioning"),
                                        (np.linalg.LinAlgError("no convergence"), "conditioning")])
@pytest.mark.parametrize("name", ["layer", "rollers"])
@pytest.mark.parametrize("options", [{}, {"dense_entries_max": 0}])
def test_interior_solver_that_cannot_be_built_is_a_refusal(options, name, fault, kind, monkeypatch):
    """0.3.2 (15.8): the proof of the candidate stands and the solver for the interior field fails: a refusal at the stage
    ``projection`` that says so, never an estimate. Its resources are those of the reduced system: every row, every unknown
    that is no literal zero, in a row or not, and the entries in these."""
    data, real = REPAIRS[name][0](), lc.MinimumNorm.minimum_norm
    model = lc.Model(*data[:2])
    query = lc.Query(model, data[0]["queries"][0])
    system = lc.LowerSystem(model, query) if data[2]["bound"] == "lower" else lc.UpperSystem(model, query, data[2]["formulation"])
    reduced = system.enforced.toarray()[:, ~lc.literal_zeros(system.enforced, system.rhs)] != 0.0
    rows = certified(*data).method["dependent_rows"]

    def fails(*args, **kwargs):
        raise fault

    def second(self, residual_hat):
        if isinstance(self, lc.InteriorSolver):
            monkeypatch.setattr(lc, "_ldl_partial", fails)
        return real(self, residual_hat)
    svd, calls = lc.scipy.linalg.svd, []
    if options:
        monkeypatch.setattr(lc.MinimumNorm, "minimum_norm", second)
    else:
        monkeypatch.setattr(lc.scipy.linalg, "svd", lambda *args, **kwargs: calls.append(1) or (fails() if len(calls) >= 2 else svd(*args, **kwargs)))
    outcome = lc.check(*data, **options)
    assert outcome.certificate is None and (outcome.refusal["kind"], outcome.refusal["stage"]) == (kind, "projection")
    assert "of the interior field failed" in outcome.refusal["detail"] and str(fault) in outcome.refusal["detail"]
    ct.validate_refusal(outcome.refusal, data[0], data[2])
    assert outcome.refusal["resources"] == dict(zip(("n_rows", "n_unknowns", "nnz"), (*reduced.shape, reduced.sum())))
    assert reduced.shape == (rows["n_rows"], rows["n_unknowns"])
    assert reduced.any(axis=0).all() == (name == "layer"), "the velocities of the free nodes are in no row"


def scaled_shear(strength):
    problem, arrays = case_problem("vm_plate_shear")
    problem, arrays = copy.deepcopy(problem), {key: item.copy() for key, item in arrays.items()}
    problem["regions"][0]["k"] = strength
    ct.rehashed_problem(problem, arrays)
    return problem, arrays


def test_final_value_is_in_range_too():
    """R5 (19.6.1, rule 2): a candidate at the end of the range whose repaired, or whose own, value lies beyond it."""
    for strength, good in ((1e-29, True), (1e-30, False)):
        problem, arrays = scaled_shear(strength)
        sigma = np.zeros((len(arrays["tets"]), 4, 6))
        sigma[..., 3] = strength
        doc, fields = lower_result("vm_plate_shear", problem, arrays, strength, sigma)
        certified(problem, arrays, doc, fields) if good else estimate(problem, arrays, doc, fields, "no_candidate")
    for strength, good in ((1e29, True), (1e30, False)):
        problem, arrays = scaled_shear(strength)
        y = arrays["nodes"][:, 1]
        velocity = np.column_stack([y, 0.0 * y, 1e-3 * (y * y - y)])                 # D = k (1 + 1.7e-7)
        doc, fields = offered("vm_plate_shear", problem, arrays, ct.CONTROL_ID,
                              {"velocity": velocity, "footing_velocity": np.array([[1.0, 0, 0, 0, 0, 0]])}, strength)
        certified(problem, arrays, doc, fields) if good else estimate(problem, arrays, doc, fields, "no_candidate")
    # A stress beyond the range with a value inside it.
    problem, arrays, result, fields = stored("vm_plate_shear", ct.LOWER_ID)
    doc, more = lower_result("vm_plate_shear", problem, arrays, 1.0, 1e31 * fields["sigma"])
    estimate(problem, arrays, doc, more, "no_candidate")


def test_interior_field_of_an_upper_that_moves_nothing_is_none(monkeypatch):
    """R5 (17.4 step 4): an interior field at rest has no value, one that is not projected to the floor proves nothing."""
    problem, arrays, candidate, open_only = opening_with_slip(1e-3, 1e-10)
    for interior in (0.0 * open_only, open_only + 1.0 - open_only):
        doc, fields = upper_result("dp_free_hydrostatic", problem, arrays, candidate, NO_FOOTING, ct.JUMP_ID,
                                   interior_element_velocity=interior, interior_footing_velocity=NO_FOOTING)
        estimate(problem, arrays, doc, fields, "interior_field_invalid")
    doc, fields = upper_result("dp_free_hydrostatic", problem, arrays, candidate, NO_FOOTING, ct.JUMP_ID,
                               interior_element_velocity=open_only, interior_footing_velocity=NO_FOOTING)
    certified(problem, arrays, doc, fields)
    real, calls = lc.project, []

    def coarse(*args, **kwargs):
        calls.append(1)
        x, omega, sweeps = real(*args, **kwargs)
        return x, (2.0 * lc.TAU_EQ if len(calls) == 2 else omega), sweeps
    monkeypatch.setattr(lc, "project", coarse)
    estimate(problem, arrays, doc, fields, "interior_field_invalid")
    assert len(calls) == 2


def test_feasibility_and_the_nominal_report_refuse_what_they_cannot_judge():
    """R5 (11.1, 17.1): a Lower is no witness, nor is a document that does not match; a frictional problem has no ratio
    without a field; and a nominal kappa needs a known formulation and a mesh of bodies."""
    def code(call, *args, **kwargs):
        with pytest.raises(lc.Refusal) as error, np.errstate(all="ignore"):
            call(*args, **kwargs)
        return error.value.code
    assert code(lc.feasibility, *stored("vm_plate_shear", ct.LOWER_ID)) == "feasibility_bound"
    problem, arrays, result, fields = stored("vm_plate_shear", ct.CONTROL_ID)
    assert code(lc.feasibility, problem, arrays, dict(result, value=2.0), fields) == "hash_mismatch"
    problem, arrays, result, fields = stored("dp_uniaxial_tension", ct.CONTROL_ID)
    empty = dict(result, solver_status="time_limit", value=None, objective=None)
    empty["result_sha256"] = ct.document_hash(empty, {}, "result_sha256")
    assert code(lc.feasibility, problem, arrays, empty, {}) == "no_candidate"
    assert lc.conditioning_report(problem, arrays, "q", ct.CONTROL_ID)["kappa_eq"] >= 1.0
    assert code(lc.conditioning_report, problem, arrays, "q", "x.upper.v9") == "formulation_not_admitted"
    flat = with_tetrahedron("vm_plate_shear", 1e-31 * UNIT_CORNERS)
    assert code(lc.conditioning_report, *flat, "q", ct.CONTROL_ID) == "degenerate_element"


def test_bracket_file_names_the_two_results_it_holds(tmp_path):
    """R5 (interface 15): both results belong to one case, mesh and query, and each name ends with its formulation."""
    lower, upper = stored("vm_plate_shear", ct.LOWER_ID)[2], stored("vm_plate_shear", ct.CONTROL_ID)[2]
    assert lc.write_bracket(tmp_path, lower, upper, {}).name == \
        lower["arrays"].replace(".result.npz", f"__{ct.CONTROL_ID}.bracket.json")
    other = stored("dp_uniaxial_tension", ct.CONTROL_ID)[2]
    for one, two in ((lower, other), (dict(lower, formulation=ct.CONTROL_ID), upper), (lower, dict(upper, formulation=ct.JUMP_ID))):
        with pytest.raises(lc.Refusal) as error:
            lc.write_bracket(tmp_path, one, two, {})
        assert error.value.code == "bracket_names"


def test_every_rule_on_a_declared_face_has_a_face_that_breaks_it():
    """R5 (19.2.1): the shape of Z, its two index ranges, and the kind and the numbers of its dual."""
    problem, arrays, result, fields = apex_fixture("apex_zero_full_face")
    model = lc.Model(problem, arrays)
    z = fields["apex_zero"]
    assert lc.apex_zero_entries(model, result, {"apex_zero": z}) == [tuple(row) for row in z.tolist()]
    dual = np.zeros((len(z), 6))
    assert lc.apex_zero_entries(model, result, {"apex_zero": z, "apex_zero_dual": dual}) is not None
    beyond, loose = np.array([[0, 4 * model.n_elements]], dtype="<i8"), dual.copy()
    loose[0, 0] = math.nan
    for bad in ({"apex_zero": z.reshape(-1)}, {"apex_zero": np.hstack([z, z[:, :1]])}, {"apex_zero": z[:0]}, {"apex_zero": z.astype("<i4")},
                {"apex_zero": z[::-1].copy()}, {"apex_zero": beyond}, {"apex_zero": np.array([[0, -1]], dtype="<i8")},
                {"apex_zero": np.array([[2, 0]], dtype="<i8")}, {"apex_zero": np.array([[1, 6 * len(model.int_minus)]], dtype="<i8")},
                {"apex_zero": z, "apex_zero_dual": dual.astype("<f4")}, {"apex_zero": z, "apex_zero_dual": loose},
                {"apex_zero": z, "apex_zero_dual": dual[:, :5]}, {"apex_zero_dual": dual}):
        with pytest.raises(lc.Refusal) as error:
            lc.apex_zero_entries(model, result, bad)
        assert error.value.code == "apex_zero_invalid", bad
        with pytest.raises(ct.ContractError):
            moved = {**{key: item for key, item in fields.items() if not key.startswith("apex_zero")}, **bad}
            doc = dict(result)
            doc["result_sha256"] = ct.document_hash(doc, moved, "result_sha256")
            ct.validate_result(doc, moved, problem, arrays)


def test_a_gate_reads_the_result_that_the_certificate_names():
    """R5 (15.6, m1): the gate path tells a missing report, missing arrays, a result with another name and one with other
    contents apart, and a record that is no object from one that is malformed."""
    certificate, method, arrays, (_, _, result) = method_base("face")
    assert lc.gate_failures(certificate, "ray", method, arrays, result) == []
    assert lc.gate_failures(certificate, "ray") == ["method_report_missing"]
    assert lc.gate_failures(certificate, "ray", method) == ["result_arrays_missing"]
    assert lc.gate_failures(certificate, "ray", method, arrays) == ["result_arrays_missing"] == [lc.result_arrays_failure(certificate, result, None)]
    assert lc.gate_failures(certificate, "ray", method, arrays, dict(result, result_sha256="0" * 64)) == ["hash_mismatch"]
    assert lc.gate_failures(certificate, "ray", method, arrays, dict(result, value=2.0 * result["value"])) == ["hash_mismatch"]
    for junk in (None, 7, [certificate], "certificate"):
        assert lc.certificate_form_failures(junk) == ["format"] == lc.feasibility_form_failures(junk)


def renumbered(problem, arrays):
    """Nodes that no element holds leave, and the others close up."""
    used, tets = np.unique(arrays["tets"], return_inverse=True)
    arrays["nodes"], arrays["tets"] = arrays["nodes"][used], tets.reshape(arrays["tets"].shape).astype("<i8")
    ct.rehashed_problem(problem, arrays)
    return problem, arrays


def test_a_facet_has_two_owners_and_an_edge_one_node():
    """R5 (interface 3): a third element on a facet, on the side of its first owner so that no two neighbours in the list
    fold; and two elements that share an edge, no facet and no node in its middle, in a mesh whose counts agree."""
    problem, arrays = with_tetrahedron("vm_plate_shear", UNIT_CORNERS)
    model = lc.Model(problem, arrays)
    (e, f), third = model.int_minus[0], len(arrays["tets"]) - 1
    face, apex = list(ct.FACET_VERTICES[f]), int(f)
    first, own = arrays["tets"][e], arrays["tets"][third].copy()
    corners = arrays["nodes"][first[:4]].copy()
    corners[apex] = 0.5 * corners[apex] + 0.5 * corners[face].mean(axis=0)
    arrays["nodes"][own] = np.vstack([corners, [0.5 * (corners[a] + corners[b]) for a, b in ct.EDGES]])
    shared = face + [4 + q for q, (a, b) in enumerate(ct.EDGES) if apex not in (a, b)]
    arrays["tets"][third, shared] = first[shared]
    keep = ~((arrays["facets"][:, 0] == third) & (arrays["facets"][:, 1] == f))
    for key in ("facets", "facet_set", "t0", "t1"):
        arrays[key] = arrays[key][keep].copy()
    problem, arrays = renumbered(problem, arrays)
    assert refusal_code(problem, arrays) == "mesh_nonconforming" and refused_by_the_contract(problem, arrays) is not None
    # Two more elements: the second takes the first edge of the first, with a node of its own, and a middle of the mesh.
    problem, arrays = with_tetrahedron("vm_plate_shear", UNIT_CORNERS + np.array([2.0, 0, 0]))
    count, tets = len(arrays["nodes"]), arrays["tets"]
    corners = arrays["nodes"][tets[-1, :4]] * np.array([1.0, -1.0, -1.0])
    arrays["nodes"] = np.vstack([arrays["nodes"], corners, [0.5 * (corners[a] + corners[b]) for a, b in ct.EDGES]])
    other = np.arange(count, count + 10)
    assert tuple(ct.EDGES[0]) == (0, 1) and tuple(ct.EDGES[5]) == (2, 3)
    other[:2], other[9] = tets[-1, :2], tets[0, 4]
    arrays["tets"] = np.vstack([tets, other])
    arrays["element_region"] = np.append(arrays["element_region"], arrays["element_region"][:1])
    arrays["facets"] = np.vstack([arrays["facets"], np.array([[len(tets), i] for i in range(4)], dtype="<i8")])
    arrays["facet_set"] = np.append(arrays["facet_set"], arrays["facet_set"][-4:])
    for key in ("t0", "t1"):
        arrays[key] = np.concatenate([arrays[key], np.zeros((4, 3, 3))])
    problem, arrays = renumbered(problem, arrays)
    assert refusal_code(problem, arrays) == "mesh_nonconforming" and refused_by_the_contract(problem, arrays) is not None


def test_null_space_iteration_goes_on_until_a_ritz_value_is_located():
    """C2-5: an unsettled Ritz value is no reason to stop, nor is one that may lie below the threshold."""
    item = lc.Conditioning.__new__(lc.Conditioning)
    threshold, values = 1e-10, np.array([1.0, 1e-3, 0.0, 0.5e-10, 0.1e-10])
    matrix = lc.sp.diags(values).tocsr()

    def gives_up(*columns):
        item.grey = None
        basis = np.array(columns, dtype=float).T
        return item._nothing_to_gain(matrix, basis, matrix.T @ basis, threshold), item.grey
    lean = math.sqrt(1.0 - 0.01)
    assert gives_up([0, lean, 0.1, 0, 0]) == (False, None), "a tenth of a null vector: the next step may keep it"
    assert gives_up([0, 1, 0, 0, 0], [0, 0, 1, 0, 0]) == (True, 1e-3), "a singular value of 1e-3 is no zero"
    assert gives_up([0, 0, 0, 1, 0]) == (False, None), "below the threshold, and above a quarter of it"
    assert gives_up([0, 0, 0, 0, 1], [0, 0, 1, 0, 0]) == (True, None), "nothing left but rounding"


def test_factor_with_a_pivot_that_is_no_number_is_not_used():
    """R5: the unpivoted factorisation stops at a pivot of zero, infinity or NaN, and the caller refuses."""
    assert np.allclose(lc._ldl_partial(np.array([[2.0, 1.0], [1.0, 2.0]]), 2), [2.0, 1.5])
    for first, last in ((0.0, 2.0), (math.inf, 2.0), (math.nan, 2.0), (2.0, 0.5)):          # the last one: pivots 2 and 0
        with pytest.raises(RuntimeError), np.errstate(all="ignore"):
            lc._ldl_partial(np.array([[first, 1.0], [1.0, last]]), 2)


def test_dense_rank_needs_an_error_below_the_threshold(monkeypatch):
    """R5 (17.1): a decomposition whose own error is above the rank threshold tells no zero from a small value, even when
    every kept value is far above both."""
    matrix, rhs, scale, zero = near_dependent_block(0.0)
    assert lc.Conditioning(matrix, rhs, scale, zero).method == "dense_svd"
    size = max(matrix.shape) * lc.UNIT_ROUNDOFF
    monkeypatch.setattr(lc, "SVD_PERTURBATION", 3.0 * T["TOL_RANK"] / size)
    item = lc.Conditioning(matrix, rhs, scale, zero)
    assert item.kappa is None and "not separated from the rank threshold" in item.refusal["detail"]


def test_bracket_needs_one_bound_of_each_kind():
    lower, upper = method_base("dense")[:2], method_base("upper")[:2]
    assert lc.bracket(lower[0], upper[0], lower[1], upper[1])["status"] in ("bracket", "order_within_floor")
    for one, two in ((lower, lower), (upper, upper), (upper, lower)):
        with pytest.raises(lc.Refusal) as error:
            lc.bracket(one[0], two[0], one[1], two[1])
        assert error.value.code == "bracket_labels"
    with pytest.raises(lc.Refusal) as error:
        lc.conditioning_table(["no_such_case"])
    assert error.value.code == "case_unknown"


def between_fixed_walls(form):
    """The plate of the cube with both its neighbours fixed: its edges cannot move, so neither can it."""
    problem, arrays = ct.support_shear() if form == "support" else case_problem("vm_plate_shear")
    problem, arrays = copy.deepcopy(problem), {key: item.copy() for key, item in arrays.items()}
    for item in problem["boundary_sets"]:
        if item["name"] in ("x0", "x1"):
            item["kind"] = "fixed"
    arrays["t0"][:], arrays["t1"][:] = 0.0, 0.0
    ct.rehashed_problem(problem, arrays)
    y = arrays["nodes"][:, 1]
    doc, fields = offered("vm_plate_shear", problem, arrays, ct.CONTROL_ID,
                          {"velocity": np.column_stack([y, 0.0 * y, 0.0 * y]), "footing_velocity": np.array([[1.0, 0, 0, 0, 0, 0]])}, 1.0)
    return problem, arrays, doc, fields


def test_feasibility_without_an_admissible_field_is_refused_by_name():
    """R5 (11.1): a prescribed motion that the boundary contradicts, a plate that cannot move under its load, and a
    frictional body that moves as one piece."""
    for form, code in (("support", "boundary_rows_inconsistent"), ("ray", "work_nonpositive")):
        with pytest.raises(lc.Refusal) as error:
            lc.feasibility(*between_fixed_walls(form))
        assert error.value.code == code, form
    problem, arrays = ct.free_bar("drucker_prager k 1.0 alpha 0.2")
    velocity = np.zeros_like(arrays["nodes"])
    velocity[:, 1] = 1.0
    doc, fields = offered("bar", problem, arrays, ct.CONTROL_ID, {"velocity": velocity, "footing_velocity": NO_FOOTING}, 1.0)
    with pytest.raises(lc.Refusal) as error:
        lc.feasibility(problem, arrays, doc, fields)
    assert error.value.code == "feasibility_denominator"


def test_interior_field_has_a_scale_for_each_kind_it_repairs():
    """R5 (17.4 step 4): a smooth interior field opens no facet, so it is inside no jump condition and repairs none."""
    problem, arrays, candidate, open_only = opening_with_slip(1e-3, 1e-10)
    smooth = arrays["nodes"][arrays["tets"]] - arrays["nodes"].mean(axis=0)
    doc, fields = upper_result("dp_free_hydrostatic", problem, arrays, candidate, NO_FOOTING, ct.JUMP_ID,
                               interior_element_velocity=smooth, interior_footing_velocity=NO_FOOTING)
    estimate(problem, arrays, doc, fields, "interior_field_invalid")


def test_skipped_combination_carries_no_reference_load():
    """R3 (19.6.3): two rows that differ in the column of the multiplier alone, by less than the rank proof can see. The rule
    on the load is the only one that does."""
    from types import SimpleNamespace
    for delta, good in ((1e-12, True), (1e-11, False)):
        matrix = lc.sp.csr_matrix(np.array([[1.0, 1.0, 0.5], [1.0 + delta, 1.0, 0.5]]))
        size = lc.sp.csr_matrix(1e4 * np.abs(matrix.toarray()))
        system = SimpleNamespace(offset=1, matrix=matrix, enforced=matrix, size=size, coordinate=64.0 * size, rhs=np.zeros(2))
        screen = lc.SkippedRows(system, np.zeros(3, dtype=bool))
        made = lc.Conditioning(matrix, np.zeros(2), np.ones(3), np.zeros(3, dtype=bool), screen=screen)
        # The null vector balances both parts of the difference, so of delta / 2 the share 1 - 1 / 2.25 is left on the load.
        assert screen.consistency["reference_load"] == pytest.approx(0.5 * delta * (1.0 - 1.0 / 2.25), rel=1e-2, abs=0.0)
        assert (made.kappa is not None) == good and (good or why_refused(made) == ["reference_load"])
