"""WP-237d, lane ``limit-open-solver``: the gravity cases of ADR 237, section 16.1 (exit item 6 of 18.2).

Level-ground von Mises footings do not feel gravity (ADR 16.1), so four cases of the contract carry that requirement.
Three have a load factor. Each is solved on both its meshes with the Lower, the continuous control Upper and the jump
Upper, certified by the checker, and judged by the contract's own ``evaluate_case``.

**``gravity_work_rigid_motion`` is an operator check, and ``evaluate_case`` cannot judge it.** The case has no boundary
and no load, so there is no problem to solve and no entry in ``problem_hashes.json`` (the evaluator raises ``KeyError``),
and the evaluator passes over ``gravity_work_eq`` by design ("an L0 operator check, tested directly"). With an empty hash
table it returns a verdict without items, which counts as blocking, so ``evaluate_program`` could never close P0 with it.
:func:`operator_verdict` therefore fills that verdict's items from the work operators themselves, the reference's and the
checker's, at the tolerance the case states. ``test_the_evaluator_cannot_judge_the_operator_case`` records the gap: it
fails, and this file must change, when the contract learns to judge the case.

**Zero-gravity mutants**, each of which has to fail. The problem document always keeps its self-weight.

* the *producer's mutant* assembles the program without body forces. The right checker reads the self-weight from the
  problem file and certifies nothing: the Lower stress is out of equilibrium, and the Upper value is not that of its field;
* the *shared mutant* drops the body forces in the reference **and** in the checker. Both agree on wrong values, and only
  the closed forms of the cases catch them. This is the mutant ADR 16.1 asks the cases to kill;
* for the operator case, dropping the body force gives no work at all.

The mutants run on mesh 0 only, so ``evaluate_case`` misses the records of mesh 1 and fails the case with or without a
mutant. That says nothing. :func:`reading` therefore keeps the items of mesh 0, and each mutant test first shows that the
unmutated case passes every one of them.
"""
import numpy as np
import pytest

import limit_certificate as checker
import limit_lane
import limit_reference as reference
import test_limit_contract as contract
from limit_lane import FIRST, lane  # noqa: F401  (pytest fixture)

pytest_plugins = ["limit_lane_guard"]
CASES = contract.parse_cases()
OPERATOR = "gravity_work_rigid_motion"
SOLVED = ["vm_dead_gravity_shear_layer", "dp_weighted_apex_column", "vm_weighted_column_sandwich"]


def bounds_of(lane, case, meshes=None):  # noqa: F811
    meshes = range(len(case["mesh"])) if meshes is None else meshes
    return [lane.case_bound(case, mesh, formulation, FIRST) for mesh in meshes for formulation in case["formulation"]]


def failures(verdict):
    return {(item["kind"], item["mesh"], item["formulation"]): item["cause"]
            for item in verdict["items"] if item["status"] == "fail"}


# ---------------------------------------------------------------------------------------------
# The operator case
# ---------------------------------------------------------------------------------------------

def rigid_motion_work(case, mesh):
    """Body-force work of the case's rigid motion by the reference's operator and by the checker's."""
    probe = case["probe"]
    nodes, tets = contract.tet10_from_tet4(*contract.case_tet4(case, mesh))
    _, exterior = contract.mesh_facets(tets)
    # Six one-plane sets keep the checker's mesh reader content; all are free, so nothing but the body force works.
    corner = nodes[tets[[e for e, _ in exterior]][:, None, :], :][:, 0]
    owner = []
    for (_, f), x in zip(exterior, corner):
        face = x[list(contract.FACET_VERTICES[f])]
        axis = int(np.argmin(np.ptp(face, axis=0)))
        owner.append(2 * axis + int(face[0, axis] > 0.5 * (case["box"][axis] + case["box"][axis + 3])))
    zero = np.zeros((len(exterior), 3, 3))
    problem = {**contract.case_problem_cached(CASES["vm_uniaxial_tension"], 0)[0], "footings": [], "queries": [],
               "regions": [dict(region) for region in case["regions"]],
               "boundary_sets": [{"name": f"side{i}", "kind": "free"} for i in range(6)]}
    arrays = {"nodes": nodes, "tets": tets, "element_region": np.zeros(len(tets), dtype="<i8"),
              "facets": np.array(exterior, dtype="<i8"), "facet_set": np.array(owner, dtype="<i8"), "t0": zero, "t1": zero}
    velocity = np.array(probe["u"]) + np.cross(probe["w"], nodes - np.array(probe["about"]))
    field = velocity[tets]
    model = checker.Model(problem, arrays)
    return {"reference operator": float(np.sum(reference.element_node_work(reference.Geometry(problem, arrays), 0) * field)),
            "checker operator": checker.work_rate(model, field, np.zeros((0, 6)), model.b0, model.t0, None)[0]}


def operator_verdict(case):
    """The contract's verdict of an ``operator_work`` case, its items filled from the two work operators."""
    verdict = contract.evaluate_case(case, hashes={case["name"]: {}})
    for kind, tolerance in case["assert"]:
        assert kind == "gravity_work_eq"
        for mesh in range(len(case["mesh"])):
            for operator, work in rigid_motion_work(case, mesh).items():
                good = abs(work - case["target"]) <= float(tolerance) * abs(case["target"])
                verdict["items"].append({"kind": kind, "mesh": mesh, "formulation": operator, "cause": "" if good else "violated",
                                         "status": "pass" if good else "fail", "detail": f"work {work!r} target {case['target']!r}"})
    verdict["passed"] = bool(verdict["items"]) and not failures(verdict)
    verdict["p0_blocking"] = not verdict["passed"]
    return verdict


def test_the_evaluator_cannot_judge_the_operator_case():
    case = CASES[OPERATOR]
    with pytest.raises(KeyError):
        contract.evaluate_case(case)
    verdict = contract.evaluate_case(case, hashes={OPERATOR: {}})
    assert verdict["items"] == [] and not verdict["passed"] and verdict["p0_blocking"]


# ---------------------------------------------------------------------------------------------
# Verdicts
# ---------------------------------------------------------------------------------------------

@pytest.mark.parametrize("name", SOLVED)
def test_gravity_case_passes_with_certified_values(lane, name):  # noqa: F811
    case, bounds = CASES[name], bounds_of(lane, CASES[name])
    assert len(bounds) == 6 and all(bound.admissible for bound in bounds)
    verdict = limit_lane.verdict_of(case, bounds)
    assert verdict["passed"], failures(verdict)
    assert {item["mesh"] for item in verdict["items"]} == {0, 1}
    assert not verdict["invalid_records"] and not verdict["foreign_records"] and not verdict["stop_program"]


def test_rigid_motion_work_passes_at_l0():
    verdict = operator_verdict(CASES[OPERATOR])
    assert verdict["passed"], failures(verdict)
    assert len(verdict["items"]) == 4, "two meshes, two operators"


def test_the_four_gravity_cases_close_the_program_reading(lane):  # noqa: F811
    required = [OPERATOR, *SOLVED]
    active = {name for name, case in CASES.items() if case["status"] == "active" and case.get("gravity_sensitive") == "yes"}
    assert active == {*required, "vm_body_force_shear_block"}, "ADR 16.1 lists four; the fifth has its weight on the multiplier"
    verdicts = [operator_verdict(CASES[OPERATOR])]
    verdicts += [limit_lane.verdict_of(CASES[name], bounds_of(lane, CASES[name])) for name in SOLVED]
    program = contract.evaluate_program(verdicts, required)
    assert not program["p0_open"] and not program["blocking_cases"] and not program["missing_cases"]


# ---------------------------------------------------------------------------------------------
# Zero-gravity mutants
# ---------------------------------------------------------------------------------------------

class WeightlessGeometry(reference.Geometry):
    """The reference's element data with the dead body force dropped."""

    def __init__(self, problem, arrays):
        super().__init__(problem, arrays)
        self.b0 = np.zeros_like(self.b0)


def reading(case, bounds, mesh=0):
    """The verdict's items of one mesh: ``{(kind, formulation): cause}``, the cause of an item that passes being ``""``."""
    return {(item["kind"], item["formulation"]): item["cause"]
            for item in limit_lane.verdict_of(case, bounds)["items"] if item["mesh"] == mesh}


def passes_unmutated(lane, case):  # noqa: F811
    """Whether the case passes every item of mesh 0. Call it before a mutant is set: ``lane`` keeps its bounds."""
    items = reading(case, bounds_of(lane, case, meshes=[0]))
    bounds_judged = {formulation for _, formulation in items}
    return bounds_judged == set(case["formulation"]) and set(items.values()) == {""}


def drop_gravity_in_checker(monkeypatch):
    read_regions = checker.Model._regions

    def regions(self, arrays):
        read_regions(self, arrays)
        self.b0, self.region_b0 = np.zeros_like(self.b0), np.zeros_like(self.region_b0)

    monkeypatch.setattr(checker.Model, "_regions", regions)


# Why the right checker certifies no bound of the producer's mutant. The projection has to carry the missing weight into the
# Lower stress. An Upper field meets every condition, but its value was formed without the work of the weight.
REJECTED = {"lower": ["projection_move_too_large"], "upper": ["value_mismatch"]}


@pytest.mark.parametrize("name", SOLVED)
def test_the_producers_zero_gravity_mutant_fails(lane, name, tmp_path, monkeypatch):  # noqa: F811
    case = CASES[name]
    assert passes_unmutated(lane, case)
    monkeypatch.setattr(reference, "Geometry", WeightlessGeometry)
    bounds = bounds_of(limit_lane.Lane(tmp_path), case, meshes=[0])
    assert [bound.result["formulation"] for bound in bounds] == case["formulation"] and len(bounds) == 3
    for bound in bounds:
        assert bound.result["value"] is not None, "the solver answered; the program was wrong"
        assert not bound.admissible and bound.refusal is None, bound.label
        assert list(bound.reasons) == REJECTED[bound.result["bound"]], bound.label
    assert set(reading(case, bounds).values()) == {"estimate"}


# The assertions of each case that a weightless Lower and a weightless Upper break.
SHARED = {
    "vm_dead_gravity_shear_layer": ("lower_ge_target", "upper_le_formula"),
    "dp_weighted_apex_column": ("lower_le_target", "upper_le_formula"),
    "vm_weighted_column_sandwich": ("lower_le_formula", "upper_le_formula"),
}


def limit_of(case, kind, mesh=0):
    """The closed form an assertion of the case compares with."""
    tokens = next(tokens for tokens in case["assert"] if tokens[0] == kind)
    if kind.endswith("_target"):
        return case["target"]
    return contract._formula_value(case, mesh, tokens[1], contract.parse_key_values(tokens[2:]))


@pytest.mark.parametrize("name", SOLVED)
def test_the_shared_zero_gravity_mutant_fails(lane, name, tmp_path, monkeypatch):  # noqa: F811
    case = CASES[name]
    assert passes_unmutated(lane, case)
    monkeypatch.setattr(reference, "Geometry", WeightlessGeometry)
    drop_gravity_in_checker(monkeypatch)
    bounds = bounds_of(limit_lane.Lane(tmp_path), case, meshes=[0])
    assert len(bounds) == 3 and all(bound.admissible for bound in bounds), "reference and checker agree on the wrong problem"
    failed = reading(case, bounds)
    for bound in bounds:
        kind = SHARED[name][bound.result["bound"] == "upper"]
        # "unproved": the contract checks a repaired field's interior field against the problem file, weight included,
        # so it can reject the method report before the value is compared. The value is wrong either way.
        assert failed[kind, bound.result["formulation"]] in ("violated", "unproved")
        off = bound.certified / limit_of(case, kind) - 1.0
        assert (off < -0.05) if "_ge_" in kind else (off > 0.05)


def test_the_zero_gravity_mutant_of_the_operator_case_fails(monkeypatch):
    monkeypatch.setattr(reference, "Geometry", WeightlessGeometry)
    drop_gravity_in_checker(monkeypatch)
    assert set(rigid_motion_work(CASES[OPERATOR], 0).values()) == {0.0}
    verdict = operator_verdict(CASES[OPERATOR])
    assert not verdict["passed"] and set(failures(verdict).values()) == {"violated"}
