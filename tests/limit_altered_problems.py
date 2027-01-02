"""WP-237c: the checker against ``validate_problem`` on altered problems (#1719).

A problem that the contract's validator refuses must never get a certificate. ``compare`` starts from valid problems
(``bases``), alters each copy one to three times, rebuilds its hash, and asks both programs. The checker's answer is
``problem_failure``: the tests that ``check`` makes of a problem before it reads a field. ``certificates`` does not rely on that:
it offers results of the base to ``check`` itself and counts what is certified. On a mesh with another number of nodes or elements
it offers the same uniform velocity gradient or stress; a body that was only moved or deformed keeps the nodal values of the base,
so there the answer rests on ``problem_failure``. So it does on another mesh for the four bases whose fields are not uniform (the
gravity layer, the ground patch, the slip block and the loose element). The base ``two materials`` has no result that certifies.

The alterations (``ALTERATIONS``), each drawn at random:

* ``entry``: one entry of one of the seven arrays becomes a neighbour, another entry of the same array, or an extreme value;
* ``rows``: a row of an array is removed, repeated or swapped, or its rows are reversed or all removed, alone or in all four
  facet arrays together;
* ``layout``: another dtype, shape or number of dimensions, an array missing or too many;
* ``alias``: a row of ``facets`` becomes another pair with the same number 4 e + f, in exact or in 64-bit arithmetic;
* ``document``: any key or list item of the document, at any depth, is removed, repeated, renamed, replaced by a value of
  another kind or by another part of the document, or scaled; or a key is added;
* ``mesh``: two nodes become one (any two, a vertex and a mid-edge node, or two mid-edge nodes), a node is doubled, moved or
  bent, an element is removed, repeated, turned, mirrored or reordered, the body is scaled or flattened; the facet list is made
  again for the new mesh, or is left as it was;
* ``cut``: some of the elements round an edge, or all, are cut in two at its mid-edge node. All give a valid finer mesh, some a
  T-junction whose only fault is that a vertex is also a mid-edge node;
* ``limit``: a mid-edge node, the volume of an element, often of a skew body, the length scale, a footing's reference point, a
  symmetry plane, often of a turned body, the size of the whole body, or that of an element that stands alone is put within a few
  roundings of its limit;
* ``region``: a region without elements, with or without loads, comes before, between or after the others, an element changes
  its region, or a region gets another alpha;
* ``domain``: the lists of the domain name sets of any kind;
* ``query``: the list of queries becomes one or two other queries, valid or nearly so.

A few in a hundred alterations change nothing, as when a row is swapped with itself.

``python tests/limit_altered_problems.py --count 20000 --seed 1`` prints every kind of difference with its number.
"""
import argparse
import collections
import copy
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import limit_certificate as lc          # noqa: E402
import test_limit_contract as ct        # noqa: E402

FACET_ARRAYS = ("facets", "facet_set", "t0", "t1")
INTEGERS = (-(2 ** 63), -(2 ** 62), -(2 ** 32), -5, -4, -2, -1, 0, 1, 2, 3, 4, 5, 7, 2 ** 31, 2 ** 32, 2 ** 62, 2 ** 63 - 1)
NUMBERS = (0.0, -0.0, 1.0, -1.0, 0.5, 1e-9, 1e-12, 5e-324, 1e-31, 1e-30, 1e30, 1e31, 1e200, 1e308, math.inf, -math.inf, math.nan)
VALUES = (None, True, False, 0, 1, -1, 2, 6, 0.0, 1.0, -0.5, 0.2, 1.0 / math.sqrt(3.0), 1e-31, 1e31, math.nan, math.inf, 2 ** 70, 10 ** 400,
          "", "x", "0", "nan", "free", "fixed", "symmetry", "traction", "footing", "interface", "von_mises", "drucker_prager", "ray",
          "support", "fixed_components", "box", "halfspace", "bonded", "coulomb", [], {}, [0], [0, 0], [0.0] * 3, [[0, 0]], [[0.0] * 6], {"a": 1})


# --- valid problems --------------------------------------------------------------------------------------------------

def _plate(**query):
    problem, arrays = ct.load_document(ct.DATA / "vm_plate_shear.m0.problem.json")
    if query:
        problem["queries"] = [{"id": "q", "restrained": [], **query}]
        if query["form"] == "support":
            arrays["t1"][:] = 0.0
    return problem, arrays


def idle_region(problem, arrays, at=None, **values):
    """A region that no element has, at the end of the list or at index ``at``."""
    at = len(problem["regions"]) if at is None else at
    problem["regions"].insert(at, dict(copy.deepcopy(problem["regions"][0]), name=f"idle{len(problem['regions'])}", **values))
    if "element_region" in arrays and arrays["element_region"].dtype.kind == "i":
        arrays["element_region"][arrays["element_region"] >= at] += 1


def bases():
    """(name, problem, arrays), each accepted by both programs."""
    found = {path.name[: -len(".problem.json")]: ct.load_document(path) for path in sorted(ct.DATA.glob("*.problem.json"))}
    found["support"] = _plate(form="support", direction=[[1.0, 0, 0, 0, 0, 0]])
    found["support"][0]["queries"][0]["restrained"] = [[0, 5]]
    found["fixed"] = _plate(form="fixed_components", direction=[[1.0, 0, 0, 0, 0, 0]], fixed=[[0, 1, 0.25], [0, 5, 0.0]])
    found["fixed"][0]["queries"][0]["restrained"] = [[0, 5]]
    found["idle support"] = copy.deepcopy(found["support"])
    idle_region(*found["idle support"], b1=[0.0, -1.0, 0.0])
    found["idle region first"] = _plate()
    idle_region(*found["idle region first"], at=0, b1=[0.0, -1.0, 0.0])
    sand = {"name": "sand", "criterion": "drucker_prager", "k": 0.0, "alpha": 0.2, "b0": [0.0, -1.0, 0.0], "b1": [0.0, 1.0, 0.0]}
    for name in ("two regions", "two materials"):
        found[name] = _plate()
        found[name][0]["regions"].append(dict(sand))
        found[name][1]["element_region"][::2] = 1
    found["two regions"][0]["regions"][0].update(criterion="drucker_prager", alpha=0.1)
    found["two queries"] = _plate()
    found["two queries"][0]["queries"].append({"id": "r", "form": "fixed_components", "restrained": [[0, 5]], "fixed": [[0, 1, 0.25]],
                                               "direction": [[1.0, 0, 0, 0, 0, 0]]})
    found["two footings"] = _plate()
    problem, arrays = found["two footings"]
    problem["footings"].append({"name": "second", "interface_law": "bonded", "x_ref": [0.25, 1.0, 0.5]})
    problem["boundary_sets"].append({"name": "top of second", "kind": "footing", "footing": 1})
    arrays["facet_set"][np.nonzero(arrays["facet_set"] == 1)[0][0]] = len(problem["boundary_sets"]) - 1
    problem["queries"][0].update(F0=[[0.0] * 6] * 2, F1=[[0.5, 0, 0, 0, 0, 0], [0.5, 0, 0, 0, 0, 0]])
    found["loose element"] = ct.support_shear(idle=True)
    found["half space"] = _plate()
    found["half space"][0]["domain"] = {"target": "halfspace", "truncation_sets": ["base"], "symmetry_sets": [], "exterior_load_free": True,
                                        "ground": {"axis": "y", "coordinate": 1.0}}
    found["body force"] = _plate()
    problem, arrays = found["body force"]
    problem["footings"], problem["boundary_sets"] = [], [{"name": item["name"], "kind": "free" if item["kind"] != "fixed" else "fixed"}
                                                         for item in problem["boundary_sets"]]
    problem["regions"][0]["b1"], arrays["t1"][:] = [1.0, 0.0, 0.0], 0.0
    problem["queries"][0].update(F0=[], F1=[], restrained=[])
    out = []
    for name, (problem, arrays) in found.items():
        ct.rehashed_problem(problem, arrays)
        ct.validate_problem(problem, arrays)
        if lc.problem_failure(problem, (problem, arrays)) is not None:
            raise AssertionError(name)
        out.append((name, problem, arrays))
    return out


def _gradient(motion):
    """The velocity gradient of v = y * motion."""
    return np.outer(motion, [0.0, 1.0, 0.0])


def base_results(start):
    """{base: [(result document, fields, uniform gradient or stress or None)]}: the stored results with a value, those of
    ``vm_plate_shear`` for the bases made from it, and an Upper of either formulation made here where they do not fit."""
    found, plate = collections.defaultdict(list), []
    for path in sorted(ct.DATA.glob("*.result.json")):
        result, fields = ct.load_document(path)
        if result["value"] is not None:
            found[".".join(path.name.split(".")[:2])].append((result, fields))
    plate = found["vm_plate_shear.m0"]
    motions = {"two regions": (1.0, 3.0, 0.0), "two footings": (1.0, 0.0, 0.0), "loose element": (1.0, 0.0, 0.0), "body force": (1.0, 0.0, 0.0)}
    out = {}
    for name, problem, arrays in start:
        items = found.get(name) or plate
        if name in motions:
            items = []
            for stored, _ in plate[1:]:
                velocity = arrays["nodes"] @ _gradient(motions[name]).T
                if name == "loose element":
                    velocity[arrays["tets"][-1]] = 0.0
                footing = np.tile([*motions[name], 0.0, 0.0, 0.0], (len(problem["footings"]), 1))
                field = velocity if stored["formulation"] == ct.CONTROL_ID else velocity[arrays["tets"]]
                model = lc.Model(problem, arrays)
                query = lc.Query(model, problem["queries"][0])
                system = lc.UpperSystem(model, query, stored["formulation"])
                state = lc.UpperState(model, system, query, system.pack(field, footing))
                items.append((dict(stored, value=float(state.plain_value), objective=float(state.dissipation)),
                              {"velocity" if stored["formulation"] == ct.CONTROL_ID else "element_velocity": field, "footing_velocity": footing}))
        out[name] = [(result, fields, _uniform(fields, arrays)) for result, fields in items]
    return out


def _uniform(fields, arrays):
    """(gradient, velocity at the origin) of a velocity that is affine on the whole mesh, a stress that is constant, or None."""
    if "sigma" in fields:
        return fields["sigma"][0, 0] if np.ptp(fields["sigma"], axis=(0, 1)).max() < 1e-12 else None
    velocity = fields["velocity"] if "velocity" in fields else fields["element_velocity"].reshape(-1, 3)
    points = arrays["nodes"] if "velocity" in fields else arrays["nodes"][arrays["tets"]].reshape(-1, 3)
    if len(points) != len(velocity):
        return None
    columns = np.hstack([points, np.ones((len(points), 1))])
    fit = np.linalg.lstsq(columns, velocity, rcond=None)[0]
    return fit if np.abs(columns @ fit - velocity).max() < 1e-9 else None


def fitted(fields, uniform, arrays):
    """The fields of a result for a mesh with other nodes or elements: the same uniform gradient or stress, where it has one."""
    nodes, tets = arrays["nodes"], arrays["tets"]
    if "sigma" in fields:
        same = len(fields["sigma"]) == len(tets)
    else:
        same = len(fields["velocity"]) == len(nodes) if "velocity" in fields else len(fields["element_velocity"]) == len(tets)
    if same or uniform is None:
        return fields
    if "sigma" in fields:
        return dict(fields, sigma=np.broadcast_to(uniform, (len(tets), 4, 6)).copy())
    velocity = np.hstack([nodes, np.ones((len(nodes), 1))]) @ uniform
    return dict(fields, velocity=velocity) if "velocity" in fields else dict(fields, element_velocity=velocity[tets])


# --- alterations -----------------------------------------------------------------------------------------------------

def pick(rng, items):
    return items[int(rng.integers(len(items)))]


def entry(rng, problem, arrays):
    name = pick(rng, sorted(arrays))
    array = arrays[name]
    if array.size == 0:
        return
    where = tuple(int(rng.integers(n)) for n in array.shape)
    integer, way = array.dtype.kind == "i", int(rng.integers(3))
    if way == 0:
        array[where] += pick(rng, (-4, -2, -1, 1, 2, 4)) if integer else pick(rng, (-1.0, 1.0, 1e-13, 1e-10, 1e-8, 1e-3))
    elif way == 1:
        array[where] = array[tuple(int(rng.integers(n)) for n in array.shape)]
    else:
        array[where] = pick(rng, INTEGERS if integer else NUMBERS)


def rows(rng, problem, arrays):
    name = pick(rng, sorted(arrays))
    together = FACET_ARRAYS if name in FACET_ARRAYS and rng.random() < 0.5 and set(FACET_ARRAYS) <= set(arrays) else (name,)
    n = min(len(arrays[key]) for key in together)
    if n == 0:
        return
    i, j, way = int(rng.integers(n)), int(rng.integers(n)), int(rng.integers(5))
    index = np.arange(n)
    if way == 0:
        index = np.delete(index, i)
    elif way == 1:
        index = np.insert(index, j, i)
    elif way == 2:
        index[[i, j]] = index[[j, i]]
    elif way == 3:
        index = index[::-1]
    else:
        index = index[:0] if rng.random() < 0.2 else np.append(index, i)
    for key in together:
        arrays[key] = arrays[key][index].copy()


def layout(rng, problem, arrays):
    name, way = pick(rng, sorted(arrays)), int(rng.integers(7))
    array = arrays[name]
    with np.errstate(all="ignore"):
        if way == 0:
            arrays[name] = array.astype(pick(rng, ("<i4", "<i8", "<f4", "<f8", ">f8", ">i8", "<u8", "?", "<c16")))
        elif way == 1:
            arrays[name] = array.reshape(-1)
        elif way == 2:
            arrays[name] = array[None]
        elif way == 3:
            arrays[name] = np.asarray(array.T, order="C").copy()
        elif way == 4 and array.ndim > 1:
            arrays[name] = np.concatenate([array, array[:, :1]], axis=1)
        elif way == 5:
            del arrays[name]
        else:
            arrays[pick(rng, ("extra", "T0", "node"))] = array.copy()


def alias(rng, problem, arrays):
    facets = arrays.get("facets")
    if facets is None or facets.dtype.str != "<i8" or facets.ndim != 2 or facets.shape[1] != 2 or len(facets) == 0:
        return
    row, step = int(rng.integers(len(facets))), pick(rng, (1, 1, 1, -1, -1, 2, -2, 2 ** 62, -(2 ** 62)))
    with np.errstate(all="ignore"):
        facets[row, 0] += np.int64(step)
        facets[row, 1] -= np.int64(4 * step) if abs(step) < 3 else 0


def _places(node, path=()):
    """Every (container, key) of a document."""
    found = []
    for key in (list(node) if isinstance(node, dict) else range(len(node))) if isinstance(node, (dict, list)) else ():
        found.append((node, key))
        found += _places(node[key])
    return found


def document(rng, problem, arrays):
    places = [place for place in _places(problem) if not (place[0] is problem and place[1] == "problem_sha256")]
    if not places:
        return
    node, key = pick(rng, places)
    way = int(rng.integers(8))
    if way == 0:
        del node[key]
    elif way == 1 and isinstance(node, list):
        node.insert(key, copy.deepcopy(node[key]))
    elif way == 1 or way == 2:
        if isinstance(node, dict):
            node[pick(rng, ("extra", "name", "alpha", "footing", "fixed", "F0", "direction"))] = copy.deepcopy(pick(rng, VALUES))
        else:
            node.append(copy.deepcopy(pick(rng, VALUES)))
    elif way == 3:
        other, name = pick(rng, places)
        node[key] = copy.deepcopy(other[name])
    elif way in (4, 5) and isinstance(node[key], (int, float)) and not isinstance(node[key], bool):
        factor = pick(rng, (-1, 0, 2, 10, 1e-3, 1e3, 1e-32, 1e32))
        node[key] = int(node[key] * factor) if isinstance(node[key], int) and abs(factor) < 1e4 and rng.random() < 0.5 else node[key] * factor
    else:
        node[key] = copy.deepcopy(pick(rng, VALUES))


def _sound(arrays):
    """The arrays still have the layout of a mesh, whatever their numbers are."""
    shapes = {"nodes": ("<f8", 2, 3), "tets": ("<i8", 2, 10), "facets": ("<i8", 2, 2)}
    return (all(name in arrays and arrays[name].dtype.str == kind and arrays[name].ndim == n and arrays[name].shape[1] == width
                and len(arrays[name]) for name, (kind, n, width) in shapes.items())
            and arrays["tets"].min() >= 0 and arrays["tets"].max() < len(arrays["nodes"])
            and all(len(arrays.get(name, ())) == len(arrays["facets"]) for name in FACET_ARRAYS)
            and len(arrays.get("element_region", ())) == len(arrays["tets"]))


def _listed(arrays):
    """{the three vertices of a facet: [set, t0, t1]} of the facet list."""
    fv, tets = np.array(ct.FACET_VERTICES), arrays["tets"]
    return {tuple(sorted(tets[e][fv[f]].tolist())): item
            for (e, f), *item in zip(arrays["facets"].tolist(), arrays["facet_set"], arrays["t0"], arrays["t1"])
            if 0 <= e < len(tets) and 0 <= f < 4}


def _list_facets(problem, arrays, before):
    """The facet arrays for the present mesh. A facet that the old list had keeps its set and loads, by its three vertices; a new
    one comes to a free set, if there is one."""
    sets = problem.get("boundary_sets")
    free = next((i for i, item in enumerate(sets if isinstance(sets, list) else ()) if isinstance(item, dict) and item.get("kind") == "free"), 0)
    fv = np.array(ct.FACET_VERTICES)
    owners = collections.Counter(tuple(sorted(row)) for tet in arrays["tets"].tolist() for row in np.array(tet)[fv].tolist())
    new = {name: [] for name in FACET_ARRAYS}
    for e, tet in enumerate(arrays["tets"]):
        for f in range(4):
            key = tuple(sorted(tet[fv[f]].tolist()))
            if owners[key] == 1:
                facet_set, t0, t1 = before.get(key, (free, np.zeros((3, 3)), np.zeros((3, 3))))
                for name, item in zip(FACET_ARRAYS, ([e, f], facet_set, t0, t1)):
                    new[name].append(item)
    if new["facets"]:
        for name in FACET_ARRAYS:
            arrays[name] = np.array(new[name], dtype=arrays[name].dtype)


def mesh(rng, problem, arrays):
    if not _sound(arrays):
        return
    nodes, tets = arrays["nodes"], arrays["tets"]
    n, e, before = len(nodes), int(rng.integers(len(tets))), _listed(arrays)
    way = int(rng.integers(13))
    renumber = None
    if way <= 2:                                                        # two nodes become one
        vertices, middles = np.unique(tets[:, :4]), np.unique(tets[:, 4:])
        gone, kept = [(pick(rng, range(n)), pick(rng, range(n))), (pick(rng, middles), pick(rng, vertices)),
                      (pick(rng, middles), pick(rng, middles))][way]
        if rng.random() < 0.5:
            nodes[int(gone)] = nodes[int(kept)]
        tets[tets == gone] = kept
        renumber = {int(gone): int(kept)}
    elif way == 3:                                                      # a node of one element is doubled
        a = int(rng.integers(10))
        arrays["nodes"] = np.vstack([nodes, nodes[tets[e, a]]])
        tets[e, a] = n
    elif way == 4:
        nodes[int(rng.integers(n))] += rng.normal(size=3) * pick(rng, (1e-14, 1e-11, 1e-10, 1e-9, 1e-8, 1e-4, 0.1))
    elif way == 5:                                                      # a vertex moves and every mid-edge node follows
        nodes[pick(rng, np.unique(tets[:, :4]))] += rng.normal(size=3) * pick(rng, (1e-12, 1e-9, 1e-8, 1e-3, 0.2, 2.0))
        for q, (a, b) in enumerate(ct.EDGES):
            nodes[tets[:, 4 + q]] = 0.5 * (nodes[tets[:, a]] + nodes[tets[:, b]])
    elif way == 6 and len(tets) > 1:
        keep = np.delete(np.arange(len(tets)), e)
        arrays["tets"], arrays["element_region"] = tets[keep], arrays["element_region"][keep]
    elif way == 7:
        arrays["tets"], arrays["element_region"] = np.vstack([tets, tets[e]]), np.append(arrays["element_region"], arrays["element_region"][e])
    elif way == 8:                                                      # turned (valid) or mirrored
        order = pick(rng, ((1, 2, 0, 3), (0, 2, 3, 1), (1, 0, 3, 2), (1, 0, 2, 3), (0, 1, 3, 2)))
        place = {frozenset(edge): 4 + q for q, edge in enumerate(ct.EDGES)}
        tets[e] = tets[e][list(order) + [place[frozenset((order[a], order[b]))] for a, b in ct.EDGES]]
    elif way == 9:
        order = rng.permutation(len(tets))
        arrays["tets"], arrays["element_region"] = tets[order].copy(), arrays["element_region"][order].copy()
    elif way == 10:
        factor = pick(rng, (1e-40, 1e-3, 0.5, 2.0, 1e3, 1e4, 1e40))
        nodes *= factor
        if rng.random() < 0.5 and isinstance(problem.get("length_scale"), (int, float)):
            problem["length_scale"] *= factor
    elif way == 11:
        nodes[:, int(rng.integers(3))] *= pick(rng, (-1.0, 0.0, 1e-4, 1e-9, 1e-11, 1e-200))
    else:
        nodes += rng.normal(size=3) * pick(rng, (1.0, 1e3, 1e9, 1e15))
    if renumber and rng.random() < 0.9:                                 # the node that is gone leaves its row
        used, tight = np.unique(arrays["tets"], return_inverse=True)
        arrays["nodes"], arrays["tets"] = arrays["nodes"][used].copy(), tight.reshape(arrays["tets"].shape).astype("<i8")
        place = {int(old): new for new, old in enumerate(used)}
        before = {tuple(sorted(place.get(renumber.get(v, v), -1) for v in key)): item for key, item in before.items()}
    if rng.random() < 0.8:
        _list_facets(problem, arrays, before)


def cut(rng, problem, arrays):
    if not _sound(arrays):
        return
    tets, nodes = arrays["tets"], arrays["nodes"].tolist()
    before, middle = _listed(arrays), {}
    for tet in tets.tolist():
        for q, (a, b) in enumerate(ct.EDGES):
            middle[frozenset((tet[a], tet[b]))] = tet[4 + q]
    a, b = ct.EDGES[int(rng.integers(6))]
    ends = tets[int(rng.integers(len(tets)))][[a, b]].tolist()
    m = middle[frozenset(ends)]
    around = [e for e, tet in enumerate(tets[:, :4].tolist()) if set(ends) <= set(tet)]
    chosen = around if rng.random() < 0.3 else [e for e in around if rng.random() < 0.5]
    made, home = [], []
    for e, tet in enumerate(tets.tolist()):
        for gone in ends if e in chosen else (None,):
            corners = [m if v == gone else v for v in tet[:4]]
            if gone is not None:
                corners = [corners[i] for i in pick(rng, ((0, 1, 2, 3), (1, 2, 0, 3), (0, 2, 3, 1), (1, 0, 3, 2), (3, 2, 1, 0), (2, 3, 0, 1)))]
            for i, j in ct.EDGES:
                key = frozenset((corners[i], corners[j]))
                if key not in middle:
                    middle[key] = len(nodes)
                    nodes.append([0.5 * (x + y) for x, y in zip(nodes[corners[i]], nodes[corners[j]])])
            made.append(corners + [middle[frozenset((corners[i], corners[j]))] for i, j in ct.EDGES])
            home.append(e)
    for key, item in list(before.items()):                              # both halves of a facet keep its set and loads
        if set(ends) <= set(key):
            for gone in ends:
                before[tuple(sorted(m if v == gone else v for v in key))] = item
    arrays["nodes"], arrays["tets"], arrays["element_region"] = np.array(nodes), np.array(made, dtype="<i8"), arrays["element_region"][home]
    _list_facets(problem, arrays, before)


def _middles(arrays):
    nodes, tets = arrays["nodes"], arrays["tets"]
    for q, (a, b) in enumerate(ct.EDGES):
        nodes[tets[:, 4 + q]] = 0.5 * (nodes[tets[:, a]] + nodes[tets[:, b]])


def _resize(problem, arrays, factor):
    arrays["nodes"] *= factor
    problem["length_scale"] *= factor
    for item in problem["footings"]:
        item["x_ref"] = [value * factor for value in item["x_ref"]]


def _tilt(rng, problem, arrays, steps):
    """One corner of a symmetry set leaves the plane of the set's first facet, as far as the contract allows."""
    nodes, tets = arrays["nodes"], arrays["tets"]
    sets = [s for s, item in enumerate(problem["boundary_sets"]) if item["kind"] == "symmetry" and np.sum(arrays["facet_set"] == s) > 1]
    if not sets:
        return
    if rng.random() < 0.7:
        nodes[...] = nodes @ np.linalg.qr(rng.normal(size=(3, 3)))[0]
        if np.linalg.det(nodes[tets[0, 1:4]] - nodes[tets[0, 0]]) < 0.0:
            nodes *= -1.0
    corners = [tets[e, list(ct.FACET_VERTICES[f])] for e, f in arrays["facets"][arrays["facet_set"] == pick(rng, sets)]]
    free = sorted(set(np.ravel(corners[1:]).tolist()) - set(corners[0].tolist()))
    if not free:
        return

    def normal(ids):
        cross = np.cross(nodes[ids[1]] - nodes[ids[0]], nodes[ids[2]] - nodes[ids[0]])
        return cross / np.linalg.norm(cross)
    plane, node, away = normal(corners[0]), pick(rng, free), ct.TOLERANCES["TOL_GEOM_PLANE"]
    start = nodes[node].copy()
    for _ in range(4):
        nodes[node] = start + away * plane
        lean = max(float(np.linalg.norm(normal(ids) - plane)) for ids in corners)
        away *= ct.TOLERANCES["TOL_GEOM_PLANE"] / lean
    nodes[node] = start + away * (1.0 + steps * 1e-7 * rng.random()) * plane
    _middles(arrays)


def _lift(rng, problem, arrays, steps):
    """The last element, which stands alone with a facet in a symmetry set, leaves the plane of the set as far as the contract allows."""
    nodes, tets, facets = arrays["nodes"], arrays["tets"], arrays["facets"]
    if rng.random() < 0.7:
        turn = np.linalg.qr(rng.normal(size=(3, 3)))[0]
        nodes[...] = nodes @ (turn * np.sign(np.linalg.det(turn)))
    kinds = np.array([item["kind"] for item in problem["boundary_sets"]])[arrays["facet_set"]]
    own = arrays["facet_set"][(facets[:, 0] == len(tets) - 1) & (kinds == "symmetry")][0]
    e, f = facets[arrays["facet_set"] == own][0]
    a, b, c = nodes[tets[e, list(ct.FACET_VERTICES[f])]]
    plane = np.cross(b - a, c - a)
    nodes[tets[-1]] += ct.TOLERANCES["TOL_GEOM_PLANE"] * ct.reference_length(arrays) * (1.0 + steps * 3e-7 * rng.random()) * plane / np.linalg.norm(plane)
    _middles(arrays)


def limit(rng, problem, arrays, way=None):
    """``way`` 7, the distance from a symmetry plane, needs a body made for it (``_lift``) and is not drawn at random."""
    if not _sound(arrays):
        return
    nodes, tets, way = arrays["nodes"], arrays["tets"], int(rng.integers(7)) if way is None else way
    steps = int(rng.integers(-3, 4))

    def size(x):
        return max(float(np.linalg.norm(x[a] - x[b])) for a, b in ct.EDGES)
    if way == 0:                                                        # the node lies at the origin and keeps all its digits
        node = int(pick(rng, np.unique(tets[:, 4:])))
        nodes -= nodes[node].copy()
        h = min(size(nodes[tet[:4]]) for tet in tets if node in tet[4:])
        direction = np.eye(3)[int(rng.integers(3))] if rng.random() < 0.5 else rng.normal(size=3)
        nodes[node] = direction / np.linalg.norm(direction) * (ct.TOLERANCES["TOL_GEOM_STRAIGHT"] * h * (1.0 + steps * 1.1e-16))
    elif way == 1:
        axis = int(rng.integers(3))
        if rng.random() < 0.7:                                          # a skew body: two ways to a volume round differently
            nodes[...] = nodes @ (np.eye(3) + 0.3 * rng.random((3, 3)))
        for _ in range(3):
            share = min(np.linalg.det(x[1:4] - x[0]) / 6.0 / size(x) ** 3 for x in nodes[tets[:, :4]])
            nodes[:, axis] *= ct.TOLERANCES["TOL_GEOM_VOLUME"] / share
        nodes[:, axis] *= 1.0 + steps * 1e-7 * rng.random()
        _middles(arrays)
    elif way == 3 and problem["footings"]:
        item, direction = pick(rng, problem["footings"]), rng.normal(size=3)
        direction *= ct.TOLERANCES["TOL_LENGTH_RATIO"] * ct.reference_length(arrays) / np.linalg.norm(direction)
        for _ in range(4):
            reach = np.linalg.norm(nodes - direction, axis=1).max()
            direction *= ct.TOLERANCES["TOL_LENGTH_RATIO"] * ct.reference_length(arrays) / reach
        item["x_ref"] = (direction * (1.0 + steps * 1.1e-16)).tolist()
    elif way == 4:
        _tilt(rng, problem, arrays, steps)
    elif way == 7:
        _lift(rng, problem, arrays, steps)
    elif way == 5:
        size_wanted = ct.TOLERANCES[pick(rng, ("TOL_RANGE_MIN", "TOL_RANGE_MAX"))] * (1.0 + steps * 1.1e-16)
        for _ in range(2):
            _resize(problem, arrays, size_wanted / ct.reference_length(arrays))
    elif way == 6 and len(tets) > 1 and not np.isin(tets[-1], tets[:-1]).any():
        nodes -= nodes[tets[-1, 0]].copy()                              # its corner at the origin, so the small element keeps its digits
        for _ in range(2):
            nodes[tets[-1]] *= ct.TOLERANCES["TOL_RANGE_MIN"] * ct.reference_length(arrays) / size(nodes[tets[-1]])
        nodes[tets[-1]] *= 1.0 + steps * 1.1e-16
    else:
        nodes *= 2.0 ** int(pick(rng, (0, 0, 47, 50, 60)))
        reach = ct.reference_length(arrays) * pick(rng, (ct.TOLERANCES["TOL_LENGTH_RATIO"], 1.0 / ct.TOLERANCES["TOL_LENGTH_RATIO"]))
        problem["length_scale"] = int(reach) + steps if reach > 2.0 ** 53 else reach * (1.0 + steps * 1.1e-16)


def region(rng, problem, arrays):
    if not isinstance(problem.get("regions"), list) or not problem["regions"] or not isinstance(problem["regions"][0], dict):
        return
    way = int(rng.integers(6))
    if way == 2:
        pick(rng, problem["regions"]).update(criterion="drucker_prager", alpha=pick(rng, (0.0, 1e-9, 0.3, 0.57, 1.0 / math.sqrt(3.0), 0.6, 0.9, 1.1)))
        return
    if way == 0 and "element_region" in arrays and arrays["element_region"].size:
        arrays["element_region"].reshape(-1)[int(rng.integers(arrays["element_region"].size))] = pick(rng, (-1, 0, 1, 2))
        return
    at = int(rng.integers(len(problem["regions"]) + 1))
    idle_region(problem, arrays, at, **pick(rng, ({}, {"b1": [0.0, -1.0, 0.0]}, {"b0": [0.0, 2.0, 0.0]}, {"k": 5.0}, {"b1": [1e-300, 0, 0]})))
    if way == 1:                                                        # only the idle region holds the reference load
        for index, item in enumerate(problem["regions"]):
            if isinstance(item, dict) and index != at:
                item["b1"] = [0.0, 0.0, 0.0]
        if "t1" in arrays and arrays["t1"].dtype.kind == "f":
            arrays["t1"][...] = 0.0
        for item in problem["queries"] if isinstance(problem.get("queries"), list) else ():
            for key in {"F1", "direction"} & set(item if isinstance(item, dict) else ()):
                if isinstance(item[key], list):
                    item[key] = [[0.0] * 6 for _ in item[key]]


def domain(rng, problem, arrays):
    names = [item["name"] for item in problem["boundary_sets"]]
    for key in ("truncation_sets", "symmetry_sets"):
        if rng.random() < 0.6:
            chosen = [name for name in names if rng.random() < 0.3]
            problem["domain"][key] = sorted(chosen) if rng.random() < 0.8 else chosen[::-1]


def query(rng, problem, arrays):
    problem["queries"] = [_query(rng, name, problem, arrays) for name in pick(rng, (("q",), ("q",), ("q", "r"), ("q", "q")))]


def _query(rng, name, problem, arrays):
    n = len(problem["footings"]) if isinstance(problem.get("footings"), list) else 0
    form = pick(rng, ("ray", "support", "fixed_components"))

    def table():
        return [[float(v) for v in rng.integers(-1, 2, size=6) * (rng.random(6) < 0.3)] for _ in range(n)]
    made = {"id": name, "form": form, "restrained": [[int(rng.integers(max(n, 1))), int(rng.integers(6))] for _ in range(int(rng.integers(3)))]}
    if form == "ray":
        made.update(F0=table(), F1=table())
    else:
        made["direction"] = table()
    if form == "fixed_components":
        made["fixed"] = [[int(rng.integers(max(n, 1))), int(rng.integers(6)), pick(rng, (0, 0.0, 0.5))] for _ in range(int(rng.integers(3)))]
    if form == "support" and rng.random() < 0.8 and "t1" in arrays and arrays["t1"].dtype.kind == "f":
        arrays["t1"][...] = 0.0
    return made


ALTERATIONS = {"entry": entry, "rows": rows, "layout": layout, "alias": alias, "document": document, "mesh": mesh, "cut": cut, "limit": limit,
               "region": region, "domain": domain, "query": query}
SHARES = {"entry": 0.15, "rows": 0.06, "layout": 0.04, "alias": 0.06, "document": 0.25, "mesh": 0.16, "cut": 0.07, "limit": 0.06, "region": 0.07,
          "domain": 0.02, "query": 0.06}


def altered(seed, count, start=None):
    """Yields (label, problem, arrays): ``count`` altered copies, the same for the same seed."""
    rng, start = np.random.default_rng(seed), start or bases()
    names = list(ALTERATIONS)
    shares = np.array([SHARES[name] for name in names])
    for _ in range(count):
        base, problem, arrays = pick(rng, start)
        problem, arrays = copy.deepcopy(problem), {key: item.copy() for key, item in arrays.items()}
        label = [base]
        for _ in range(pick(rng, (1, 1, 1, 2, 2, 3))):
            name = names[int(rng.choice(len(names), p=shares / shares.sum()))]
            try:
                with np.errstate(all="ignore"):
                    ALTERATIONS[name](rng, problem, arrays)
            except (ValueError, TypeError, ArithmeticError, KeyError, IndexError, AttributeError):
                name += "?"                                             # an earlier alteration left nothing to work on
            label.append(name)
        if rng.random() < 0.98:
            try:
                ct.rehashed_problem(problem, arrays)
            except (ct.ContractError, ValueError, TypeError, OverflowError, AttributeError):
                label.append("no hash")
        yield label, problem, arrays


# --- the two answers -------------------------------------------------------------------------------------------------

def contract_code(problem, arrays):
    """None when ``validate_problem`` takes the problem, else its code, or the exception that it ended with."""
    try:
        with np.errstate(all="ignore"):
            ct.validate_problem(problem, arrays)
    except ct.ContractError as error:
        return error.code
    except (KeyError, IndexError, TypeError, AttributeError, ValueError, OverflowError, np.linalg.LinAlgError) as error:
        return type(error).__name__
    return None


def checker_code(problem, arrays, checker=lc):
    """None when nothing in the problem itself keeps the checker from a certificate, else the code. ``checker`` may be another
    version of the module: one without ``problem_failure`` is asked step by step."""
    try:
        with np.errstate(all="ignore"):
            if hasattr(checker, "problem_failure"):
                return checker.problem_failure({"problem_sha256": problem.get("problem_sha256")}, (problem, arrays))
            model = checker.Model(problem, arrays)
            if problem["problem_sha256"] != checker.document_hash(problem, arrays, "problem_sha256"):
                return "hash_mismatch"
    except checker.Refusal as error:
        return error.code
    except (KeyError, IndexError, TypeError, AttributeError, ValueError, OverflowError) as error:
        return type(error).__name__
    if model.degenerate:
        return "degenerate_element"
    if hasattr(model, "straight"):
        return None if model.straight else "curved_element"
    return None if model.straightness <= checker.TOLERANCES["TOL_GEOM_STRAIGHT"] else "curved_element"


def certificates(base, problem, arrays, results, checker=lc):
    """How many of the results of the base (``base_results``) are certified for the altered problem, with every hash rebuilt."""
    count = 0
    for result, fields, uniform in results[base]:
        doc = dict(result, problem_sha256=problem.get("problem_sha256"))
        try:
            with np.errstate(all="ignore"):
                fields = fitted(fields, uniform, arrays)
                doc["result_sha256"] = ct.document_hash(doc, fields, "result_sha256")
                outcome = checker.check(problem, arrays, doc, fields)
        except (ct.ContractError, ValueError, TypeError, OverflowError, AttributeError, KeyError, IndexError):        # a Refusal is a ValueError
            continue
        count += outcome.certified
    return count


def compare(seed, count, checker=lc):
    """{"both take", "both refuse", "only the checker takes", "only the contract takes", "certified against the contract"}: lists
    of (label, contract's code, checker's code, problem, arrays); the two that agree hold no documents."""
    out = {"both take": [], "both refuse": [], "only the checker takes": [], "only the contract takes": [],
           "certified against the contract": []}
    start = bases()
    results = base_results(start)
    for label, problem, arrays in altered(seed, count, start):
        theirs, ours = contract_code(problem, arrays), checker_code(problem, arrays, checker)
        if theirs is not None and certificates(label[0], problem, arrays, results, checker):
            out["certified against the contract"].append((label, theirs, ours, problem, arrays))
        if (theirs is None) == (ours is None):
            out["both take" if ours is None else "both refuse"].append((label, theirs, ours))
        else:
            out["only the checker takes" if ours is None else "only the contract takes"].append((label, theirs, ours, problem, arrays))
    return out


def main(argv=None):
    parser = argparse.ArgumentParser(description="The checker against validate_problem on altered problems.")
    parser.add_argument("--count", type=int, default=5000)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--out", help="JSON file for the counts")
    args = parser.parse_args(argv)
    found = compare(args.seed, args.count)
    kinds = collections.Counter(name for items in found.values() for item in items for name in item[0][1:])
    report = {"seed": args.seed, "count": args.count, "checker": lc.CHECKER_VERSION, "alterations": dict(kinds),
              "outcomes": {key: len(items) for key, items in found.items()},
              "codes": {key: {f"{a} / {b}": n for (a, b), n in collections.Counter((item[1], item[2]) for item in items).most_common()}
                        for key, items in found.items()}}
    print(json.dumps(report, indent=1))
    if args.out:
        Path(args.out).write_text(json.dumps(report, indent=1) + "\n", encoding="utf-8")
    return 1 if found["only the checker takes"] or found["certified against the contract"] else 0


if __name__ == "__main__":
    raise SystemExit(main())
