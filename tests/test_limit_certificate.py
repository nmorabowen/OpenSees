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
import math
from pathlib import Path

import numpy as np
import pytest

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
    for name, fixture in fixtures.items():
        assert lc.check(*fixture).certified, f"without the rows and the defect {name} is certified: the fixture kills the mutant"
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
    refused("method_certificate_hash", (dict(lower, value_candidate=0.5), lower_method), good_high)
    refused("floor", (dict(lower, value_certified=0.5), lower_method), good_high)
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
    assert ("ladruno-limit-checker", "0.2.0") in ct.WITHDRAWN_CHECKERS and lc.CHECKER_VERSION == "0.3.0"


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
    svdvals = lc.scipy.linalg.svdvals
    monkeypatch.setattr(lc.scipy.linalg, "svdvals", lambda part, *args, **kwargs: 0.0 * svdvals(part, *args, **kwargs))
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
