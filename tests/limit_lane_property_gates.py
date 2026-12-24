"""WP-237d, lane ``limit-open-solver``: the property gates of ADR 237, section 16 (exit item 8 of 18.2).

ADR 16 names five property gates. Certified ordering and nested monotonicity are gates of the contract's evaluator
(interface 17.9). This file has the other three. Each takes a problem, changes it in a way whose effect on the exact
discrete optimum is known, solves both problems with the reference through the lane, and compares **certified** values:

* **rotation**: turning the whole problem (mesh, body forces, tractions, footings and their loads) changes no bound;
* **doubling**: ``k -> 2 k`` on a problem without fixed loads doubles both bounds;
* **half model**: a half model and the full model unfolded from it by reflection have the same bounds.

Every gate has a **negative control**: the same comparison on a problem that breaks the premise. There the certified
values must differ by more than ``CONTROL_MARGIN``, so a gate that compared nothing would be noticed.

Problems. A von Mises and a Drucker-Prager block under a bonded pad with self-weight carry the gates and the controls:
nothing in them is uniform, the optimum has jumps, and gravity matters because two sides are free. The coarse exact,
gravity and sandwich cases of the contract follow, each wherever the gate applies.

Where a gate does not apply, and why (:func:`why_not_doubled`, :func:`symmetry_planes`; the lists are asserted):

* **rotation** applies to every problem. A restrained footing component is a coordinate direction, so only a turn that
  maps axes to axes can express a problem that has one (the half blocks and the strips); the others take a general turn.
* **doubling** does not apply with any fixed load: self-weight, a dead traction or a fixed footing load. There
  ``lambda*(2 k)`` is not ``2 lambda*(k)``; the bounds double only if the fixed load doubles too.
  ``dp_prandtl_surcharge_thin_slab`` has ``k = 0`` as well, so doubling its cohesion is no change at all. A body force on
  the load multiplier (``vm_body_force_shear_block``) is not a fixed load, and the gate applies.
* **half model** applies to a case that is one: it has a symmetry plane whose reflection preserves the loads. The two
  plate-shear cases have none, and neither do the fixed-wall 3D cases. An antisymmetric load (a shear force or a moment
  across the plane) has no half model in version 0, which has no antisymmetry condition. A symmetry plane that is a
  physical roller, as in the roller 3D cases, still unfolds.

The coarse cases use the jump Upper, except the three uniform Drucker-Prager ones (:data:`NO_JUMPS`), which use the
control Upper. Their Upper optimum is one linear velocity field without jumps, and the certificate measures a jump
violation relative to the largest jump (interface 17.4 step 3). There that is rounding noise divided by rounding noise,
so whether the jump Upper certifies changes with the solver, with ``k`` and with the mesh, and says nothing about the
gate. The optimum is the same in both spaces. (Von Mises has no inequality on a jump, so it is not affected.)

Not run here, because they are too large for this lane: the strip, Prandtl and 3D cases. ``test_coverage`` lists them.

Tolerance. The two problems have the same discrete optimum, or one and its double. A certified Lower value is below it
and a certified Upper value above it, each by the solver's error and the checker's repair. The contract allows a
certified pair on one mesh ``TOL_CASE_EXACT_GAP = 1e-6`` when the optimum is exact there, and that is the case here, so the
gates use it. The child solves to 1e-9 and measured differences are below 1e-7. A value of the wrong side cannot use the
allowance to pass, because only certified values are compared.
"""
import math

import numpy as np
import pytest

import limit_lane
import test_limit_contract as contract
from limit_lane import CONTROL, JUMP, LOWER, lane  # noqa: F401  (pytest fixture)

TOLERANCE = contract.TOLERANCES["TOL_CASE_EXACT_GAP"]
CONTROL_MARGIN = 1e-3                       # a broken premise must show at 1000 tolerances; the smallest measured is 4e-3
BOUNDS = [LOWER, JUMP]
TURN_AXIS, TURN_ANGLE = (1.0, 2.0, 3.0), 0.7

BLOCK = """
case {name}
units       length m; force kN; stress kPa
box         0 0 -1 1 1 0
mesh        2 1 2
region      soil {region} b0 0 0 {weight}
footing     pad xref 0 0.5 0 law bonded
boundary    contact footing plane z 0 range x 0 0.5 footing pad
boundary    surface free plane z 0
boundary    base fixed plane z -1
boundary    y0 free plane y 0
boundary    y1 free plane y 1
boundary    middle symmetry plane x 0
boundary    side symmetry plane x 1
query       q ray
F1          pad 0 0 -0.5 0 0 0
{restrained}
end
"""
K_20, ALPHA_20 = contract.plane_strain_match(1.0, 20.0)
REGIONS = {"von_mises": "von_mises k 1.0", "drucker_prager": f"drucker_prager k {K_20!r} alpha {ALPHA_20!r}"}
WEIGHT = -0.5
TILTED = [0.3, 0.1, -1.0, 0.05, 0.1, 0.02]  # a pad load that no symmetry of the full block preserves


# ---------------------------------------------------------------------------------------------
# The three changes of a problem
# ---------------------------------------------------------------------------------------------

def rotation(axis, angle):
    """Rotation matrix about ``axis`` (Rodrigues)."""
    axis = np.asarray(axis, dtype=float) / np.linalg.norm(axis)
    cross = np.array([[0.0, -axis[2], axis[1]], [axis[2], 0.0, -axis[0]], [-axis[1], axis[0], 0.0]])
    return np.eye(3) + math.sin(angle) * cross + (1.0 - math.cos(angle)) * cross @ cross


QUARTER_TURN = np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])


def turn_for(problem):
    """A general turn, or a quarter turn when a restrained component needs the coordinate axes."""
    return QUARTER_TURN if any(query["restrained"] for query in problem["queries"]) else rotation(TURN_AXIS, TURN_ANGLE)


def rotated(problem, arrays, turn, loads=True):
    """The problem turned about the origin. ``loads=False`` turns the body and leaves the loads: the control."""
    def vector(v):
        return (turn @ np.asarray(v, dtype=float)).tolist() if loads else list(v)

    def resultant(row):
        return vector(row[:3]) + vector(row[3:])

    def component(c):
        image = np.abs(turn[:, c % 3])
        assert np.count_nonzero(image == 1.0) == 1 and image.sum() == 1.0, "a restrained component needs an axis turn"
        return int(np.argmax(image)) + 3 * (c // 3)

    regions = [{**region, "b0": vector(region["b0"]), "b1": vector(region["b1"])} for region in problem["regions"]]
    footings = [{**f, "x_ref": (turn @ np.asarray(f["x_ref"], dtype=float)).tolist()} for f in problem["footings"]]
    queries = [{**q, "F0": [resultant(row) for row in q["F0"]], "F1": [resultant(row) for row in q["F1"]],
                "restrained": [[f, component(c)] for f, c in q["restrained"]]} for q in problem["queries"]]
    tractions = {name: arrays[name] @ turn.T if loads else arrays[name] for name in ("t0", "t1")}
    return limit_lane.changed(problem, {**arrays, "nodes": arrays["nodes"] @ turn.T, **tractions},
                              f"{problem['name']}:{'turned' if loads else 'body turned, loads not'}",
                              regions=regions, footings=footings, queries=queries)


def doubled(problem, arrays):
    """The problem with twice the cohesion ``k`` in every region."""
    return limit_lane.changed(problem, arrays, f"{problem['name']}:2k",
                              regions=[{**region, "k": 2.0 * region["k"]} for region in problem["regions"]])


def plane_of(problem, arrays, name):
    """``(set index, axis, coordinate)`` of an axis-normal boundary set."""
    index = [item["name"] for item in problem["boundary_sets"]].index(name)
    corners = [arrays["nodes"][arrays["tets"][e][list(contract.FACET_VERTICES[f])]]
               for (e, f), owner in zip(arrays["facets"], arrays["facet_set"]) if owner == index]
    points = np.concatenate(corners)
    axis = int(np.argmin(np.ptp(points, axis=0)))
    assert np.ptp(points[:, axis]) == 0.0, f"{name} is not a coordinate plane"
    return index, axis, float(points[0, axis])


def odd_components(axis):
    """Footing components a reflection in ``axis`` reverses: that force, and the moments about the other two axes."""
    return {axis} | {3 + a for a in range(3) if a != axis}


def unfolded(problem, arrays, name):
    """The full model of a half model: the body and its reflection in the symmetry set ``name``.

    The mesh, the boundary sets, the tractions and the footing are reflected, so the full mesh has the symmetry of the
    load. The set itself disappears, the restraints it needs on the footing are released, and a footing on the plane
    gets twice its half load. What the reflection does not preserve is refused by an assertion."""
    index, axis, coordinate = plane_of(problem, arrays, name)
    assert problem["boundary_sets"][index]["kind"] == "symmetry"
    odd = odd_components(axis)
    for region in problem["regions"]:
        assert region["b0"][axis] == region["b1"][axis] == 0.0, "a body force across the plane is not symmetric"
    for footing in problem["footings"]:
        assert footing["x_ref"][axis] == coordinate, "the footing is not centred on the plane"
    mirror = np.ones(3)
    mirror[axis] = -1.0

    corners = arrays["tets"][:, :4]
    vertices = [tuple(x) for x in arrays["nodes"][: int(corners.max()) + 1]]
    index_of, twin = {x: i for i, x in enumerate(vertices)}, []
    for x in list(vertices):
        image = list(x)
        image[axis] = 2.0 * coordinate - x[axis] if x[axis] != coordinate else coordinate
        if tuple(image) not in index_of:
            index_of[tuple(image)] = len(vertices)
            vertices.append(tuple(image))
        twin.append(index_of[tuple(image)])
    twin = np.array(twin)
    # A reflection reverses the orientation, so two vertices of every reflected tetrahedron change places.
    nodes, tets = contract.tet10_from_tet4(np.array(vertices), np.vstack([corners, twin[corners][:, [0, 1, 3, 2]]]))

    # A symmetry set is one plane (interface 5), so a roller the reflection moves becomes a set of its own.
    sets, reflected_set = list(problem["boundary_sets"]), {}
    for i, item in enumerate(problem["boundary_sets"]):
        reflected_set[i] = i
        if item["kind"] == "symmetry" and i != index and plane_of(problem, arrays, item["name"])[1] == axis:
            reflected_set[i] = len(sets)
            sets.append({**item, "name": f"{item['name']}_reflected"})
    data = {}                               # the three vertices of a facet -> set, tractions at each of them
    for (e, f), owner, t0, t1 in zip(arrays["facets"], arrays["facet_set"], arrays["t0"], arrays["t1"]):
        if owner == index:
            continue
        face = [int(v) for v in corners[e][list(contract.FACET_VERTICES[f])]]
        image = [int(v) for v in twin[face]]
        for side, sign, group in ((face, np.ones(3), int(owner)), (image, mirror, reflected_set[int(owner)])):
            data[frozenset(side)] = group, {v: (t0[i] * sign, t1[i] * sign) for i, v in enumerate(side)}
    _, exterior = contract.mesh_facets(tets)
    owners, tractions = [], []
    for e, f in exterior:
        face = [int(v) for v in tets[e][list(contract.FACET_VERTICES[f])]]
        owner, values = data[frozenset(face)]
        owners.append(owner - (owner > index))
        tractions.append([values[v] for v in face])
    tractions = np.array(tractions)         # (facet, vertex, t0 or t1, component)

    queries = []
    for query in problem["queries"]:
        for table in (query["F0"], query["F1"]):
            assert not any(row[c] for row in table for c in odd), "a load across the plane is not symmetric"
        queries.append({**query, "F0": [[2.0 * v for v in row] for row in query["F0"]],
                        "F1": [[2.0 * v for v in row] for row in query["F1"]],
                        "restrained": [[f, c] for f, c in query["restrained"] if c not in odd]})
    full = {"nodes": nodes.astype("<f8"), "tets": tets.astype("<i8"),
            "element_region": np.tile(arrays["element_region"], 2), "facets": np.array(exterior, dtype="<i8"),
            "facet_set": np.array(owners, dtype="<i8"), "t0": tractions[:, :, 0].astype("<f8"),
            "t1": tractions[:, :, 1].astype("<f8")}
    return limit_lane.changed(problem, full, f"{problem['name']}:unfolded in {name}", queries=queries,
                              boundary_sets=[item for i, item in enumerate(sets) if i != index],
                              length_scale=float(np.max(np.ptp(nodes, axis=0))))


# ---------------------------------------------------------------------------------------------
# Where a gate applies
# ---------------------------------------------------------------------------------------------

def why_not_doubled(problem, arrays):
    """The fixed loads that make doubling cohesion something else than doubling the bounds, or an empty list."""
    reasons = [f"self-weight in {region['name']}" for region in problem["regions"] if np.any(region["b0"])]
    if np.any(arrays["t0"]):
        reasons.append("dead traction")
    if any(np.any(query["F0"]) for query in problem["queries"]):
        reasons.append("fixed footing load")
    return reasons


def symmetry_planes(problem, arrays):
    """The symmetry sets in which :func:`unfolded` accepts the problem."""
    planes = []
    for item in problem["boundary_sets"]:
        if item["kind"] == "symmetry":
            try:
                unfolded(problem, arrays, item["name"])
            except AssertionError:
                continue
            planes.append(item["name"])
    return planes


# ---------------------------------------------------------------------------------------------
# The block problems
# ---------------------------------------------------------------------------------------------

def half_block(criterion, weight=WEIGHT, restrained="restrained  pad ux ry rz"):
    """Half of the block: symmetry plane x = 0 through the middle of the pad."""
    name = f"gate_{criterion}_half{'' if restrained else '_unrestrained'}{'' if weight else '_weightless'}"
    text = BLOCK.format(name=name, region=REGIONS[criterion], weight=weight, restrained=restrained)
    return contract.build_case_problem(contract.parse_case_text(text)[name], 0)


def full_block(criterion, weight=WEIGHT, load=None):
    """The full block, unfolded from the half; ``load`` replaces the pad's reference load."""
    problem, arrays = unfolded(*half_block(criterion, weight), "middle")
    if load is None:
        return problem, arrays
    queries = [{**query, "F1": [list(load)]} for query in problem["queries"]]
    return limit_lane.changed(problem, arrays, f"{problem['name']}:tilted load", queries=queries)


def difference(first, second, factor=1.0):
    """Relative difference of two certified values, ``|second - factor first| / (factor first)``."""
    return abs(second.certified - factor * first.certified) / (factor * first.certified)


CASES = contract.parse_cases()
SMALL = [name for name, case in CASES.items() if case["status"] == "active"
         and case["class"] in ("exact_on_mesh", "exact_lower_on_mesh", "sandwich")]
NO_JUMPS = {"dp_uniaxial_tension", "dp_uniaxial_compression", "dp_hydrostatic_tension"}
DOUBLED = ["vm_uniaxial_tension", "dp_uniaxial_tension", "dp_uniaxial_compression", "dp_hydrostatic_tension",
           "vm_plate_shear", "vm_plate_shear_offset_ref", "vm_body_force_shear_block"]
UNFOLDED = {"vm_uniaxial_tension": "x0", "dp_uniaxial_tension": "x0", "dp_uniaxial_compression": "x0",
            "dp_hydrostatic_tension": "x0", "vm_tension_dead_load": "y0", "vm_body_force_shear_block": "z0",
            "vm_dead_gravity_shear_layer": "y0", "dp_weighted_apex_column": "x0", "vm_weighted_column_sandwich": "x0"}


def small_case(name, bound):
    """A coarse case on its first mesh, and the formulation that gives its Lower or Upper bound here."""
    formulation = LOWER if bound == "lower" else CONTROL if name in NO_JUMPS else JUMP
    return *contract.case_problem_cached(CASES[name], 0), formulation


# ---------------------------------------------------------------------------------------------
# Rotation
# ---------------------------------------------------------------------------------------------

@pytest.mark.parametrize("formulation", BOUNDS)
@pytest.mark.parametrize("criterion", REGIONS)
def test_rotation_leaves_the_certified_bound_unchanged(lane, criterion, formulation):  # noqa: F811
    problem, arrays = full_block(criterion, load=TILTED)
    turn = turn_for(problem)
    assert np.abs(turn).max() < 0.99, "a general turn: no facet stays on a coordinate plane"
    still = lane.bound(problem, arrays, formulation)
    assert difference(still, lane.bound(*rotated(problem, arrays, turn), formulation)) <= TOLERANCE
    # Control: the body turned under loads that did not turn is another problem.
    assert difference(still, lane.bound(*rotated(problem, arrays, turn, loads=False), formulation)) > CONTROL_MARGIN


@pytest.mark.parametrize("formulation", BOUNDS)
def test_rotation_of_a_half_model_takes_an_axis_turn(lane, formulation):  # noqa: F811
    problem, arrays = half_block("drucker_prager")
    turned, turned_arrays = rotated(problem, arrays, turn_for(problem))
    assert turned["queries"][0]["restrained"] == [[0, 1], [0, 3], [0, 5]], "ux ry rz became uy rx rz"
    assert difference(lane.bound(problem, arrays, formulation), lane.bound(turned, turned_arrays, formulation)) <= TOLERANCE


@pytest.mark.parametrize("bound", ["lower", "upper"])
@pytest.mark.parametrize("name", SMALL)
def test_rotation_of_the_coarse_cases(lane, name, bound):  # noqa: F811
    problem, arrays, formulation = small_case(name, bound)
    turned = rotated(problem, arrays, turn_for(problem))
    assert difference(lane.bound(problem, arrays, formulation), lane.bound(*turned, formulation)) <= TOLERANCE


# ---------------------------------------------------------------------------------------------
# Doubling cohesion
# ---------------------------------------------------------------------------------------------

@pytest.mark.parametrize("formulation", BOUNDS)
@pytest.mark.parametrize("criterion", REGIONS)
def test_doubling_cohesion_doubles_the_certified_bound(lane, criterion, formulation):  # noqa: F811
    problem, arrays = full_block(criterion, weight=0.0, load=TILTED)
    assert not why_not_doubled(problem, arrays)
    single, double = lane.bound(problem, arrays, formulation), lane.bound(*doubled(problem, arrays), formulation)
    assert difference(single, double, factor=2.0) <= TOLERANCE
    # Control: with self-weight the premise is false, and the bound does not double.
    problem, arrays = full_block(criterion, load=TILTED)
    assert why_not_doubled(problem, arrays) == ["self-weight in soil"]
    single, double = lane.bound(problem, arrays, formulation), lane.bound(*doubled(problem, arrays), formulation)
    assert difference(single, double, factor=2.0) > CONTROL_MARGIN


@pytest.mark.parametrize("bound", ["lower", "upper"])
@pytest.mark.parametrize("name", DOUBLED)
def test_doubling_cohesion_of_the_coarse_cases(lane, name, bound):  # noqa: F811
    problem, arrays, formulation = small_case(name, bound)
    assert difference(lane.bound(problem, arrays, formulation), lane.bound(*doubled(problem, arrays), formulation),
                      factor=2.0) <= TOLERANCE


# ---------------------------------------------------------------------------------------------
# Half model
# ---------------------------------------------------------------------------------------------

@pytest.mark.parametrize("formulation", BOUNDS)
@pytest.mark.parametrize("criterion", REGIONS)
def test_half_model_equals_the_full_model(lane, criterion, formulation):  # noqa: F811
    half, full = half_block(criterion), full_block(criterion)
    assert len(full[1]["tets"]) == 2 * len(half[1]["tets"]) and not full[0]["queries"][0]["restrained"]
    whole = lane.bound(*full, formulation)
    assert difference(whole, lane.bound(*half, formulation)) <= TOLERANCE
    # Control: a pad free to slide off the plane and to rock is not half of the symmetric footing (interface 6).
    assert difference(whole, lane.bound(*half_block(criterion, restrained=""), formulation)) > CONTROL_MARGIN


@pytest.mark.parametrize("bound", ["lower", "upper"])
@pytest.mark.parametrize("name", UNFOLDED)
def test_the_coarse_cases_equal_their_unfolded_model(lane, name, bound):  # noqa: F811
    problem, arrays, formulation = small_case(name, bound)
    full = unfolded(problem, arrays, UNFOLDED[name])
    assert difference(lane.bound(problem, arrays, formulation), lane.bound(*full, formulation)) <= TOLERANCE


def test_a_load_across_the_plane_has_no_half_model():
    problem, arrays = half_block("von_mises")
    sheared = [{**query, "F1": [[1.0, 0.0, -0.5, 0.0, 0.0, 0.0]]} for query in problem["queries"]]
    with pytest.raises(AssertionError, match="not symmetric"):
        unfolded(*limit_lane.changed(problem, arrays, "sheared", queries=sheared), "middle")
    leaning = [{**region, "b0": [0.1, 0.0, WEIGHT]} for region in problem["regions"]]
    with pytest.raises(AssertionError, match="not symmetric"):
        unfolded(*limit_lane.changed(problem, arrays, "leaning", regions=leaning), "middle")


# ---------------------------------------------------------------------------------------------
# Coverage: which gate applies to which P0 case, read from the problems themselves
# ---------------------------------------------------------------------------------------------

def test_coverage():
    active = {name: case for name, case in CASES.items() if case["status"] == "active" and case["class"] != "operator_work"}
    problems = {name: contract.case_problem_cached(case, 0) for name, case in active.items()}
    excused = {name: why_not_doubled(*problem) for name, problem in problems.items() if why_not_doubled(*problem)}
    assert excused == {"vm_tension_dead_load": ["dead traction"], "vm_weighted_column_sandwich": ["self-weight in soil"],
                       "vm_dead_gravity_shear_layer": ["self-weight in soil", "dead traction"],
                       "dp_weighted_apex_column": ["self-weight in soil"],
                       "tresca_strip_weighted_insensitive": ["self-weight in soil"],
                       "dp_prandtl_surcharge_thin_slab": ["dead traction"]}
    assert set(DOUBLED) == set(SMALL) - set(excused)
    foldable = {name for name in SMALL if symmetry_planes(*problems[name])}
    assert foldable == set(UNFOLDED) == set(SMALL) - {"vm_plate_shear", "vm_plate_shear_offset_ref"}
    assert all(UNFOLDED[name] in symmetry_planes(*problems[name]) for name in UNFOLDED)
    # Too large for this lane, so no property gate of this file has run on them.
    assert set(active) - set(SMALL) == {
        "tresca_strip_vm_thin_slab", "tresca_strip_weighted_insensitive", "dp_prandtl_cohesion_thin_slab",
        "dp_prandtl_surcharge_thin_slab", *(f"upper3d_{wall}_phi{phi}" for wall in ("fixed", "roller") for phi in ("00", "10", "20", "30"))}
