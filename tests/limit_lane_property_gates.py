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
* **half model** applies to a case that is one: it has a symmetry plane whose reflection preserves the loads. (Where
  ``alpha > 0`` the full jump Upper may also open along that plane, which the half model cannot express, so in principle it
  can be lower. It is equal on every problem of this file, and the gate asks for that.) The two
  plate-shear cases have none, and neither do the fixed-wall 3D cases. An antisymmetric load (a shear force or a moment
  across the plane) has no half model in version 0, which has no antisymmetry condition. A roller wall away from the
  footing is a symmetry plane as well: the full model of a roller 3D case has the footing and its reflection, each a rigid
  body of its own under its own load. A footing that only touches the plane, such as the strip's at the two faces of its
  slab, would share nodes with its reflection, so those planes do not unfold.

The coarse cases use the jump Upper, the three uniform Drucker-Prager ones included. Their optimum has no jumps, and before
contract amendment 6 the checker could refuse the rounding noise that a solver leaves there, so they used the control Upper.

The large cases. Of the strips, the Prandtl strips and the eight 3D cases, the CI job runs only doubling on the coarsest
strip mesh. A certified 3D Lower alone takes minutes. This file is also a command that runs one gate on one case at its
coarsest mesh, outside the job, and writes a small JSON record (:func:`run_gate`)::

    python tests/limit_lane_property_gates.py list
    python tests/limit_lane_property_gates.py run --case upper3d_roller_phi20 --gate doubling --out DIR

``list`` says for every active case and gate whether the job runs it (``ci``), this command does (``run``), or the gate
does not apply (``no``), and why not. ``test_coverage`` fixes that table. ``run`` ends with 0 when both certified values
agree, 1 when they differ or one is missing, and 2 when the gate does not apply.

Tolerance. The two problems have the same discrete optimum, or one and its double. A certified Lower value is below it
and a certified Upper value above it, each by the solver's error and the checker's repair. The contract allows a
certified pair on one mesh ``TOL_CASE_EXACT_GAP = 1e-6`` when the optimum is exact there, and that is the case here, so the
gates use it. The child solves to 1e-9 and measured differences are below 1e-7. A value of the wrong side cannot use the
allowance to pass, because only certified values are compared.

The command allows ``RUN_TOLERANCE = 1e-5`` when the solver called either problem almost solved, and 1e-6 otherwise. Most
large cases end almost solved. Clarabel with ``qdldl``, ``faer`` and PARDISO then gives certified Lowers of one problem up to
2.4e-6 apart, and the two problems of a gate were up to 3.7e-6 apart. The value was chosen on 2026-12-24 **after** six Lowers had missed 1e-6 by that much;
the ADR sets none. It still shows a wrong half model: the strip cases without ``rz`` are 7e-5 off (:func:`held`).
"""
import argparse
import functools
import hashlib
import json
import math
import platform
import sys
import tempfile
import time
from datetime import date
from importlib.metadata import version
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

import limit_certificate as checker
import limit_lane
import limit_open_solver as child
import limit_reference as reference
import test_limit_contract as contract
from limit_lane import FIRST, JUMP, LOWER, SECOND, lane  # noqa: F401  (pytest fixture)

pytest_plugins = ["limit_lane_guard"]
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


def held(problem, arrays, name):
    """The half model whose footings on the symmetry plane carry every reaction of the plane.

    A footing on the plane cannot move across it or turn out of it, whatever the case says, so its nodes hold the Upper in
    any case. The Lower balances every component that the case does not restrain. A case that leaves one of the three
    free asks its Lower for one balance more than the full model does, and that Lower is lower. The strips do so: they
    restrain ``ux ry`` and not ``rz``, which costs their Lower 7e-5 on mesh 0. A case that restrains all three is returned
    as it is."""
    _, axis, coordinate = plane_of(problem, arrays, name)
    on_plane = [i for i, footing in enumerate(problem["footings"]) if footing["x_ref"][axis] == coordinate]
    queries = [{**query, "restrained": sorted({(f, c) for f, c in query["restrained"]}
                                              | {(i, c) for i in on_plane for c in odd_components(axis)})}
               for query in problem["queries"]]
    if all(sorted(map(tuple, old["restrained"])) == new["restrained"] for old, new in zip(problem["queries"], queries)):
        return problem, arrays
    queries = [{**query, "restrained": [list(pair) for pair in query["restrained"]]} for query in queries]
    return limit_lane.changed(problem, arrays, f"{problem['name']}:held in {name}", queries=queries)


def unfolded(problem, arrays, name):
    """The full model of a half model: the body and its reflection in the symmetry set ``name``.

    The mesh, the boundary sets, the tractions and the footing are reflected, so the full mesh has the symmetry of the
    load. The set itself disappears, the restraints it needs on the footing are released, and a footing on the plane
    gets twice its half load. A footing away from the plane gets a twin with the reflected load and the same restraints.
    What the reflection does not preserve is refused by an assertion."""
    index, axis, coordinate = plane_of(problem, arrays, name)
    assert problem["boundary_sets"][index]["kind"] == "symmetry"
    odd = odd_components(axis)
    for region in problem["regions"]:
        assert region["b0"][axis] == region["b1"][axis] == 0.0, "a body force across the plane is not symmetric"
    mirror = np.ones(3)
    mirror[axis] = -1.0
    footings, twin_footing = list(problem["footings"]), {}
    for i, footing in enumerate(problem["footings"]):
        twin_footing[i] = i
        if footing["x_ref"][axis] != coordinate:
            twin_footing[i] = len(footings)
            x_ref = [2.0 * coordinate - x if a == axis else x for a, x in enumerate(footing["x_ref"])]
            footings.append({**footing, "name": f"{footing['name']}_reflected", "x_ref": x_ref})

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

    # A symmetry set is one plane (interface 5), so a roller the reflection moves becomes a set of its own, and so does the
    # contact of a footing that gets a twin.
    sets, reflected_set = list(problem["boundary_sets"]), {}
    for i, item in enumerate(problem["boundary_sets"]):
        reflected_set[i], own = i, {}
        if item["kind"] == "footing" and twin_footing[item["footing"]] != item["footing"]:
            own = {"footing": twin_footing[item["footing"]]}
            face = [arrays["nodes"][arrays["tets"][e][list(contract.FACET_VERTICES[f])]][:, axis]
                    for (e, f), owner in zip(arrays["facets"], arrays["facet_set"]) if owner == i]
            assert not np.any(np.array(face) == coordinate), "the footing touches the plane away from its centre"
        moved = item["kind"] == "symmetry" and i != index and plane_of(problem, arrays, item["name"])[1] == axis
        if own or moved:
            reflected_set[i] = len(sets)
            sets.append({**item, **own, "name": f"{item['name']}_reflected"})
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

    def loads(table):
        centred = [twin_footing[i] == i for i in range(len(table))]
        assert not any(row[c] for row, on in zip(table, centred) if on for c in odd), "a load across the plane is not symmetric"
        return [[2.0 * v for v in row] if on else list(row) for row, on in zip(table, centred)] \
            + [[-v if c in odd else v for c, v in enumerate(row)] for row, on in zip(table, centred) if not on]

    queries = [{**query, "F0": loads(query["F0"]), "F1": loads(query["F1"]),
                "restrained": [[f, c] for f, c in query["restrained"] if twin_footing[f] != f or c not in odd]
                + [[twin_footing[f], c] for f, c in query["restrained"] if twin_footing[f] != f]}
               for query in problem["queries"]]
    full = {"nodes": nodes.astype("<f8"), "tets": tets.astype("<i8"),
            "element_region": np.tile(arrays["element_region"], 2), "facets": np.array(exterior, dtype="<i8"),
            "facet_set": np.array(owners, dtype="<i8"), "t0": tractions[:, :, 0].astype("<f8"),
            "t1": tractions[:, :, 1].astype("<f8")}
    return limit_lane.changed(problem, full, f"{problem['name']}:unfolded in {name}", queries=queries, footings=footings,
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


def why_not_unfolded(problem, arrays):
    """``{symmetry set: why it does not unfold}``, with ``""`` for one that :func:`unfolded` accepts."""
    reasons = {}
    for item in problem["boundary_sets"]:
        if item["kind"] == "symmetry":
            try:
                unfolded(problem, arrays, item["name"])
                reasons[item["name"]] = ""
            except AssertionError as error:
                reasons[item["name"]] = str(error).splitlines()[0]
    return reasons


def symmetry_planes(problem, arrays):
    """The symmetry sets in which :func:`unfolded` accepts the problem, one through the centre of the footing first."""
    planes = [name for name, why in why_not_unfolded(problem, arrays).items() if not why]
    return sorted(planes, key=lambda name: len(unfolded(problem, arrays, name)[0]["footings"]))


GATES = ("rotation", "doubling", "half")
NO_PLANE = "no symmetry set, the case is a full model"


def why_not(gate, problem, arrays):
    """Why a gate does not apply to a problem, or ``""`` when it does."""
    if gate == "rotation":
        return ""
    if gate == "doubling":
        return "; ".join(why_not_doubled(problem, arrays))
    reasons = why_not_unfolded(problem, arrays)
    return "" if "" in reasons.values() else "; ".join(f"{n}: {why}" for n, why in reasons.items()) or NO_PLANE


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
    """Relative difference of two certified values, ``|second - factor first| / |factor first|``."""
    return abs(second.certified - factor * first.certified) / abs(factor * first.certified)


CASES = contract.parse_cases()
SMALL = [name for name, case in CASES.items() if case["status"] == "active"
         and case["class"] in ("exact_on_mesh", "exact_lower_on_mesh", "sandwich")]
DOUBLED = ["vm_uniaxial_tension", "dp_uniaxial_tension", "dp_uniaxial_compression", "dp_hydrostatic_tension",
           "vm_plate_shear", "vm_plate_shear_offset_ref", "vm_body_force_shear_block"]
UNFOLDED = {"vm_uniaxial_tension": "x0", "dp_uniaxial_tension": "x0", "dp_uniaxial_compression": "x0",
            "dp_hydrostatic_tension": "x0", "vm_tension_dead_load": "y0", "vm_body_force_shear_block": "z0",
            "vm_dead_gravity_shear_layer": "y0", "dp_weighted_apex_column": "x0", "vm_weighted_column_sandwich": "x0"}
STRIP = "tresca_strip_vm_thin_slab"
IN_JOB = {"rotation": SMALL, "doubling": [*DOUBLED, STRIP], "half": list(UNFOLDED)}    # what the CI job runs


def formulation_of(bound):
    """The formulation that gives a case's Lower or Upper bound here."""
    return LOWER if bound == "lower" else JUMP


def small_case(name, bound):
    """A coarse case on its first mesh, with that formulation."""
    return *contract.case_problem_cached(CASES[name], 0), formulation_of(bound)


def test_the_difference_does_not_depend_on_the_sign():
    first, second = SimpleNamespace(certified=-0.2), SimpleNamespace(certified=-0.6)
    assert difference(first, second) == pytest.approx(2.0) == difference(second, first) * 3.0
    assert difference(first, second, factor=3.0) == pytest.approx(0.0, abs=1e-15)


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
@pytest.mark.parametrize("name", IN_JOB["doubling"])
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


@pytest.mark.parametrize("formulation", BOUNDS)
@pytest.mark.parametrize("criterion", REGIONS)
def test_a_roller_wall_reflects_the_footing(lane, criterion, formulation):  # noqa: F811
    """As in the roller 3D cases: two footings, here the block's pad and its image in the wall ``side``."""
    half = half_block(criterion)
    full = unfolded(*half, "side")
    assert [footing["x_ref"] for footing in full[0]["footings"]] == [[0.0, 0.5, 0.0], [2.0, 0.5, 0.0]]
    assert full[0]["queries"][0]["restrained"] == [[0, 0], [0, 4], [0, 5], [1, 0], [1, 4], [1, 5]]
    assert difference(lane.bound(*full, formulation), lane.bound(*half, formulation)) <= TOLERANCE


def test_a_reflected_footing_carries_the_reflected_load():
    problem, arrays = half_block("von_mises")
    query = problem["queries"][0]
    problem, arrays = limit_lane.changed(problem, arrays, "loaded", queries=[{**query, "F1": [[1.0, 2.0, 3.0, 4.0, 5.0, 6.0]]}])
    # A force along the normal of the plane turns round, and so does a moment about an axis in the plane.
    assert unfolded(problem, arrays, "side")[0]["queries"][0]["F1"][1] == [-1.0, 2.0, 3.0, 4.0, -5.0, -6.0]
    corner = half_block("von_mises")
    corner = limit_lane.changed(*corner, "corner", footings=[{**corner[0]["footings"][0], "x_ref": [0.1, 0.5, 0.0]}])
    with pytest.raises(AssertionError, match="touches the plane"):
        unfolded(*corner, "middle")


@pytest.mark.parametrize("bound", ["lower", "upper"])
@pytest.mark.parametrize("name", UNFOLDED)
def test_the_coarse_cases_equal_their_unfolded_model(lane, name, bound):  # noqa: F811
    problem, arrays, formulation = small_case(name, bound)
    full = unfolded(problem, arrays, UNFOLDED[name])
    assert difference(lane.bound(problem, arrays, formulation), lane.bound(*full, formulation)) <= TOLERANCE


def test_a_half_model_gets_every_reaction_of_its_plane():
    for name in ("tresca_strip_vm_thin_slab", "dp_prandtl_cohesion_thin_slab"):
        problem, arrays = contract.case_problem_cached(CASES[name], 0)
        assert problem["queries"][0]["restrained"] == [[0, 0], [0, 4]]
        assert held(problem, arrays, "axis")[0]["queries"][0]["restrained"] == [[0, 0], [0, 4], [0, 5]]
    half = half_block("von_mises")
    assert held(*half, "middle")[0] is half[0], "ux ry rz are restrained already"
    assert held(*half, "side")[0] is half[0], "the pad does not touch the side"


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

ACTIVE = {name: case for name, case in CASES.items() if case["status"] == "active"}
CI, RUN, NO = "ci", "run", "no"


@functools.lru_cache(maxsize=None)
def coverage():
    """``((case, tets, gate, status, why), ...)`` of every active case and gate; ``why`` only where the gate does not apply."""
    table = []
    for name, case in ACTIVE.items():
        operator = case["class"] == "operator_work"
        problem, arrays = (None, None) if operator else contract.case_problem_cached(case, 0)
        for gate in GATES:
            why = "an operator check, no bound to compare" if operator else why_not(gate, problem, arrays)
            status = NO if why else CI if name in IN_JOB[gate] else RUN
            assert not why or name not in IN_JOB[gate], f"the job runs {gate} on {name}, where it does not apply: {why}"
            table.append((name, 0 if operator else len(arrays["tets"]), gate, status, why))
    return tuple(table)


def test_coverage():
    table = {(name, gate): (status, why) for name, _, gate, status, why in coverage()}
    strips = ["tresca_strip_vm_thin_slab", "tresca_strip_weighted_insensitive", "dp_prandtl_cohesion_thin_slab",
              "dp_prandtl_surcharge_thin_slab"]
    boxes = {wall: [f"upper3d_{wall}_phi{phi}" for phi in ("00", "10", "20", "30")] for wall in ("fixed", "roller")}
    assert set(ACTIVE) == {*SMALL, *strips, *boxes["fixed"], *boxes["roller"], "gravity_work_rigid_motion"}
    # Where a gate does not apply, and why.
    operator = "an operator check, no bound to compare"
    assert {key: why for key, (status, why) in table.items() if status == NO} == {
        **{("gravity_work_rigid_motion", gate): operator for gate in GATES},
        ("vm_tension_dead_load", "doubling"): "dead traction",
        ("vm_weighted_column_sandwich", "doubling"): "self-weight in soil",
        ("vm_dead_gravity_shear_layer", "doubling"): "self-weight in soil; dead traction",
        ("dp_weighted_apex_column", "doubling"): "self-weight in soil",
        ("tresca_strip_weighted_insensitive", "doubling"): "self-weight in soil",
        ("dp_prandtl_surcharge_thin_slab", "doubling"): "dead traction",
        **{(name, "half"): NO_PLANE for name in ("vm_plate_shear", "vm_plate_shear_offset_ref", *boxes["fixed"])}}
    # Where it applies and this job does not run it: exit item 8 of ADR 237, 18.2 needs a record of the command below.
    assert {key for key, (status, _) in table.items() if status == RUN} == {
        *((name, "rotation") for name in (*strips, *boxes["fixed"], *boxes["roller"])),
        *((name, "doubling") for name in ("dp_prandtl_cohesion_thin_slab", *boxes["fixed"], *boxes["roller"])),
        *((name, "half") for name in (*strips, *boxes["roller"]))}
    planes = {name: symmetry_planes(*contract.case_problem_cached(ACTIVE[name], 0))
              for name in (*UNFOLDED, *strips, *boxes["roller"])}
    assert all(UNFOLDED[name] in planes[name] for name in UNFOLDED)
    assert all(planes[name][0] == "axis" for name in strips) and all(planes[name][0] == "xmin" for name in boxes["roller"])


# ---------------------------------------------------------------------------------------------
# One gate on one case, outside the CI job
# ---------------------------------------------------------------------------------------------

FORMAT_RECORD, RECORD_VERSION = "ladruno-limit-property-gate", 1
SOURCES = [Path(module.__file__) for module in (checker, reference, contract, limit_lane, child)] + [Path(__file__)]
# The job's regularisation, then Clarabel's own default, because at the first one Clarabel gives no 3D Lower. The order
# matters for a frictional 3D Upper: at 1e-8 it ends as almost solved, the checker has more to repair, and the repair
# alone moves the certified value by up to 4e-6 (upper3d_roller_phi20). At 1e-7 it is solved and that falls below 1e-7.
RUN_REGULARISATIONS = (child.STATIC_REGULARISATION, 1e-8)
RUN_TOLERANCE = 1e-5                        # for a pair with an almost solved side; see "Tolerance" at the top


def run_tolerance(first, second):
    """The allowed relative difference of two bounds of a record, from what the solver said about them."""
    return TOLERANCE if first["solver_status"] == second["solver_status"] == "solved" else RUN_TOLERANCE


def changed_by(gate, problem, arrays):
    """The problem of a gate, the changed problem, the factor between their bounds, and what was changed."""
    if gate == "rotation":
        turn = turn_for(problem)
        axis_turn = turn is QUARTER_TURN
        return (problem, arrays), rotated(problem, arrays, turn), 1.0, "a quarter turn about z" if axis_turn else f"{TURN_ANGLE} rad about {TURN_AXIS}"
    if gate == "doubling":
        return (problem, arrays), doubled(problem, arrays), 2.0, "k doubled in every region"
    plane = symmetry_planes(problem, arrays)[0]
    return held(problem, arrays, plane), unfolded(problem, arrays, plane), 1.0, f"unfolded in {plane}"


def text_sha256(path):
    """SHA-256 of a source file with LF line ends, so that a Windows checkout gives the same digest."""
    return hashlib.sha256(Path(path).read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def side_record(limits, problem, arrays, formulation, solver):
    """One bound of a record, and the :class:`limit_lane.Bound` when it is certified. A failure is recorded, not raised."""
    start = time.perf_counter()
    side = {"name": problem["name"], "tets": len(arrays["tets"]), "problem_sha256": problem["problem_sha256"],
            "value_certified": None, "failure": None}
    try:
        bound = limits.bound(problem, arrays, formulation, solver)
    except (limit_lane.LaneFailure, contract.ContractError) as error:
        return {**side, "failure": str(error), "wall_time_s": time.perf_counter() - start}, None
    certificate = bound.certificate
    side.update(program_sha256=child.program_sha256(limits.program(problem, arrays, formulation)[1]),
                result_sha256=bound.result["result_sha256"], solver_status=bound.result["solver_status"],
                solver_settings=bound.result["solver"]["settings"], solver_wall_time_s=bound.result["wall_time_s"],
                wall_time_s=time.perf_counter() - start, certificate_sha256=certificate and contract.certificate_hash(certificate),
                refusal=bound.refusal)
    if bound.admissible:
        # The candidate is no bound. It is here because a large repair is the first thing to look for in a difference.
        side.update(value_certified=bound.certified, floor=certificate["floor"], value_candidate=certificate["value_candidate"],
                    repair_mu=certificate["checks"]["repair_mu"])
        return side, bound
    return {**side, "failure": f"not certified: {bound.reasons}"}, None


def run_gate(name, gate, out, solver=FIRST, time_limit=1800.0, regularisations=RUN_REGULARISATIONS, files=None):
    """Run one gate on mesh 0 of one case for the Lower and the Upper. Writes the record and returns it with its path."""
    problem, arrays = contract.case_problem_cached(ACTIVE[name], 0)
    (problem, arrays), changed, factor, change = changed_by(gate, problem, arrays)
    record = {"format": FORMAT_RECORD, "format_version": RECORD_VERSION, "case": name, "mesh": 0, "gate": gate, "change": change,
              "factor": factor, "date": date.today().isoformat(),
              "solver": {"name": solver, "version": version(solver), "static_regularisations": list(regularisations)},
              "checker": {"name": checker.CHECKER_NAME, "version": checker.CHECKER_VERSION},
              "sources": {path.name: text_sha256(path) for path in SOURCES},
              "platform": f"{platform.system()} {platform.machine()}, Python {platform.python_version()}, numpy {np.__version__}",
              "bounds": []}
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as scratch:
        limits = limit_lane.Lane(files or scratch, time_limit, regularisations)
        for formulation in (formulation_of("lower"), formulation_of("upper")):
            first, one = side_record(limits, problem, arrays, formulation, solver)
            second, two = side_record(limits, *changed, formulation, solver)
            apart = difference(one, two, factor) if one and two else None
            allowed = run_tolerance(first, second) if one and two else None
            record["bounds"].append({"formulation": formulation, "case": first, "changed": second, "relative_difference": apart,
                                     "tolerance": allowed, "passed": apart is not None and apart <= allowed})
    record["passed"] = all(bound["passed"] for bound in record["bounds"])
    path = Path(out) / f"{name}.m0.{gate}.{solver}.property.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(record, indent=1, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    return record, path


def main(argv=None):
    parser = argparse.ArgumentParser(description="The property gates of ADR 237, section 16, outside the CI job.")
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("list", help="which gate applies to which case, and why not")
    run = commands.add_parser("run", help="run one gate on the coarsest mesh of one case and write a JSON record")
    run.add_argument("--case", required=True, choices=sorted(ACTIVE), metavar="NAME")
    run.add_argument("--gate", required=True, choices=GATES)
    run.add_argument("--out", required=True, metavar="DIR", help="where the record goes")
    run.add_argument("--solver", default=FIRST, choices=(FIRST, SECOND))
    run.add_argument("--time-limit", type=float, default=1800.0, help="seconds for one solve; QOCO is stopped by the parent")
    run.add_argument("--static-regularisation", type=float, nargs="+", default=RUN_REGULARISATIONS, metavar="VALUE",
                     help="tried in this order until the solver gives a solution")
    run.add_argument("--files", metavar="DIR", help="keep the programs, results and certificates there")
    args = parser.parse_args(argv)
    if args.command == "list":
        for name, tets, gate, status, why in coverage():
            print(f"{name:34s} {tets or '-':>5} tets  {gate:9s} {status:4s} {why}".rstrip())
        return 0
    why = next(why for name, _, gate, _, why in coverage() if (name, gate) == (args.case, args.gate))
    if why:
        print(f"{args.gate} does not apply to {args.case}: {why}", file=sys.stderr)
        return 2
    record, path = run_gate(args.case, args.gate, args.out, args.solver, args.time_limit, args.static_regularisation, args.files)
    for bound in record["bounds"]:
        values = [bound[side]["value_certified"] or bound[side]["failure"] for side in ("case", "changed")]
        print(f"{'pass' if bound['passed'] else 'FAIL'} {bound['formulation']}: {values[0]} and {values[1]}, "
              f"factor {record['factor']}, relative difference {bound['relative_difference']}, allowed {bound['tolerance']}")
    print(path)
    return 0 if record["passed"] else 1


def test_the_command_allows_more_only_when_the_solver_stopped_early():
    solved, almost = {"solver_status": "solved"}, {"solver_status": "almost_solved"}
    assert run_tolerance(solved, solved) == TOLERANCE == 1e-6
    assert run_tolerance(solved, almost) == run_tolerance(almost, solved) == run_tolerance(almost, almost) == RUN_TOLERANCE == 1e-5


def test_the_command_writes_a_record(tmp_path, capsys):
    assert main(["run", "--case", "vm_uniaxial_tension", "--gate", "doubling", "--out", str(tmp_path)]) == 0
    path = Path(capsys.readouterr().out.splitlines()[-1])
    record = json.loads(path.read_text(encoding="utf-8"))
    assert record["passed"] and [bound["formulation"] for bound in record["bounds"]] == [LOWER, JUMP]
    for bound in record["bounds"]:
        one, two = bound["case"], bound["changed"]
        assert two["value_certified"] == pytest.approx(2.0 * one["value_certified"], rel=TOLERANCE)
        assert bound["relative_difference"] <= TOLERANCE and one["failure"] is two["failure"] is None
        assert all(len(side[key]) == 64 for side in (one, two) for key in
                   ("problem_sha256", "program_sha256", "result_sha256", "certificate_sha256"))
    assert record["checker"]["version"] == checker.CHECKER_VERSION and "limit_certificate.py" in record["sources"]
    # A solve that gives nothing is recorded and fails the run; a gate that does not apply is refused.
    assert main(["run", "--case", "vm_uniaxial_tension", "--gate", "half", "--out", str(tmp_path), "--time-limit", "0"]) == 1
    failed = json.loads(Path(capsys.readouterr().out.splitlines()[-1]).read_text(encoding="utf-8"))
    assert not failed["passed"] and "time_limit" in failed["bounds"][0]["case"]["failure"]
    assert main(["run", "--case", "vm_plate_shear", "--gate", "half", "--out", str(tmp_path)]) == 2
    assert main(["list"]) == 0 and "vm_plate_shear" in capsys.readouterr().out


if __name__ == "__main__":
    sys.exit(main())
