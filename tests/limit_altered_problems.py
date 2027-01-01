"""WP-237c: the checker against ``validate_problem`` on altered problems (#1719).

A problem that the contract's validator refuses must never get a certificate. ``compare`` starts from valid problems
(``bases``), alters each copy one to three times, rebuilds its hash, and asks both programs. The checker's answer is
``problem_failure``: the tests that ``check`` makes of a problem before it reads a field. ``certificates`` does not rely on that:
it offers the stored fields of the base to ``check`` itself and counts what is certified.

The alterations (``ALTERATIONS``), each drawn at random:

* ``entry``: one entry of one of the seven arrays becomes a neighbour, another entry of the same array, or an extreme value;
* ``rows``: a row of an array is removed, repeated, swapped or reversed, alone or in all four facet arrays together;
* ``layout``: another dtype, shape or number of dimensions, an array missing or too many;
* ``alias``: a row of ``facets`` becomes another pair with the same number 4 e + f, in exact or in 64-bit arithmetic;
* ``document``: any key or list item of the document, at any depth, is removed, repeated, renamed, replaced by a value of
  another kind or by another part of the document, or scaled; or a key is added;
* ``mesh``: two nodes become one (any two, a vertex and a mid-edge node, or two mid-edge nodes), a node is doubled, moved or
  bent, an element is removed, repeated, turned, mirrored or reordered, the body is scaled or flattened; the facet list is made
  again for the new mesh, or is left as it was;
* ``region``: a region without elements, with or without loads, is added, or an element changes its region;
* ``query``: another valid or nearly valid query takes the place of the first.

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


def idle_region(problem, **values):
    """A region that no element has."""
    problem["regions"].append(dict(copy.deepcopy(problem["regions"][0]), name=f"idle{len(problem['regions'])}", **values))


def bases():
    """(name, problem, arrays), each accepted by both programs."""
    found = {path.name[: -len(".problem.json")]: ct.load_document(path) for path in sorted(ct.DATA.glob("*.problem.json"))}
    found["support"] = _plate(form="support", direction=[[1.0, 0, 0, 0, 0, 0]])
    found["support"][0]["queries"][0]["restrained"] = [[0, 5]]
    found["fixed"] = _plate(form="fixed_components", direction=[[1.0, 0, 0, 0, 0, 0]], fixed=[[0, 1, 0.25], [0, 5, 0.0]])
    found["fixed"][0]["queries"][0]["restrained"] = [[0, 5]]
    found["idle support"] = copy.deepcopy(found["support"])
    idle_region(found["idle support"][0], b1=[0.0, -1.0, 0.0])
    found["two regions"] = _plate()
    found["two regions"][0]["regions"].append({"name": "sand", "criterion": "drucker_prager", "k": 0.0, "alpha": 0.2, "b0": [0.0, -1.0, 0.0],
                                               "b1": [0.0, 1.0, 0.0]})
    found["two regions"][1]["element_region"][::2] = 1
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
        if lc.problem_failure(problem, (problem, arrays)) is not None and name != "idle support":     # 0.3.2 refuses that one
            raise AssertionError(name)
        out.append((name, problem, arrays))
    return out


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


def _list_facets(arrays, before):
    """The facet arrays for the present mesh. A facet that the old list had keeps its set and loads, by its three vertices."""
    fv = np.array(ct.FACET_VERTICES)
    owners = collections.Counter(tuple(sorted(row)) for tet in arrays["tets"].tolist() for row in np.array(tet)[fv].tolist())
    new = {name: [] for name in FACET_ARRAYS}
    for e, tet in enumerate(arrays["tets"]):
        for f in range(4):
            key = tuple(sorted(tet[fv[f]].tolist()))
            if owners[key] == 1:
                facet_set, t0, t1 = before.get(key, (0, np.zeros((3, 3)), np.zeros((3, 3))))
                for name, item in zip(FACET_ARRAYS, ([e, f], facet_set, t0, t1)):
                    new[name].append(item)
    if new["facets"]:
        for name in FACET_ARRAYS:
            arrays[name] = np.array(new[name], dtype=arrays[name].dtype)


def mesh(rng, problem, arrays):
    if not _sound(arrays):
        return
    nodes, tets = arrays["nodes"], arrays["tets"]
    fv, n, e = np.array(ct.FACET_VERTICES), len(nodes), int(rng.integers(len(tets)))
    before = {}
    for (owner, f), *item in zip(arrays["facets"].tolist(), arrays["facet_set"], arrays["t0"], arrays["t1"]):
        if 0 <= owner < len(tets) and 0 <= f < 4:
            before[tuple(sorted(tets[owner][fv[f]].tolist()))] = item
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
        _list_facets(arrays, before)


def region(rng, problem, arrays):
    if not isinstance(problem.get("regions"), list) or not problem["regions"] or not isinstance(problem["regions"][0], dict):
        return
    way = int(rng.integers(5))
    if way == 0 and "element_region" in arrays and arrays["element_region"].size:
        arrays["element_region"].reshape(-1)[int(rng.integers(arrays["element_region"].size))] = pick(rng, (-1, 0, 1, 2))
        return
    idle_region(problem, **pick(rng, ({}, {"b1": [0.0, -1.0, 0.0]}, {"b0": [0.0, 2.0, 0.0]}, {"k": 5.0}, {"b1": [1e-300, 0, 0]})))
    if way == 1:                                                        # only the idle region holds the reference load
        for item in problem["regions"][:-1]:
            if isinstance(item, dict):
                item["b1"] = [0.0, 0.0, 0.0]
        if "t1" in arrays and arrays["t1"].dtype.kind == "f":
            arrays["t1"][...] = 0.0
        for item in problem["queries"] if isinstance(problem.get("queries"), list) else ():
            for key in {"F1", "direction"} & set(item if isinstance(item, dict) else ()):
                if isinstance(item[key], list):
                    item[key] = [[0.0] * 6 for _ in item[key]]


def query(rng, problem, arrays):
    n = len(problem["footings"]) if isinstance(problem.get("footings"), list) else 0
    form = pick(rng, ("ray", "support", "fixed_components"))

    def table():
        return [[float(v) for v in rng.integers(-1, 2, size=6) * (rng.random(6) < 0.3)] for _ in range(n)]
    made = {"id": "q", "form": form, "restrained": [[int(rng.integers(max(n, 1))), int(rng.integers(6))] for _ in range(int(rng.integers(3)))]}
    if form == "ray":
        made.update(F0=table(), F1=table())
    else:
        made["direction"] = table()
    if form == "fixed_components":
        made["fixed"] = [[int(rng.integers(max(n, 1))), int(rng.integers(6)), pick(rng, (0, 0.0, 0.5))] for _ in range(int(rng.integers(3)))]
    if form == "support" and rng.random() < 0.8 and "t1" in arrays and arrays["t1"].dtype.kind == "f":
        arrays["t1"][...] = 0.0
    problem["queries"] = [made]


ALTERATIONS = {"entry": entry, "rows": rows, "layout": layout, "alias": alias, "document": document, "mesh": mesh, "region": region, "query": query}
SHARES = {"entry": 0.17, "rows": 0.07, "layout": 0.05, "alias": 0.08, "document": 0.28, "mesh": 0.21, "region": 0.06, "query": 0.08}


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
            except (ValueError, TypeError, OverflowError, KeyError, IndexError, AttributeError):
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
    return None if model.straightness <= checker.TOLERANCES["TOL_GEOM_STRAIGHT"] else "curved_element"


def stored_results():
    """{stem: [(result document, arrays)]} of the fixtures that hold a result with a value."""
    found = collections.defaultdict(list)
    for path in sorted(ct.DATA.glob("*.result.json")):
        result, fields = ct.load_document(path)
        if result["value"] is not None:
            found[".".join(path.name.split(".")[:2])].append((result, fields))
    return found


def certificates(base, problem, arrays, results, checker=lc):
    """How many of the stored results of the base are certified for the altered problem, with every hash rebuilt. The bases that
    are made from ``vm_plate_shear`` take its results."""
    count = 0
    for result, fields in results.get(base) or results["vm_plate_shear.m0"]:
        doc = dict(result, problem_sha256=problem.get("problem_sha256"))
        try:
            doc["result_sha256"] = ct.document_hash(doc, fields, "result_sha256")
            with np.errstate(all="ignore"):
                outcome = checker.check(problem, arrays, doc, fields)
        except (ct.ContractError, ValueError, TypeError, OverflowError, AttributeError):        # a Refusal is a ValueError
            continue
        count += outcome.certified
    return count


def compare(seed, count, checker=lc):
    """{"both take", "both refuse", "only the checker takes", "only the contract takes", "certified against the contract"}: lists
    of (label, contract's code, checker's code, problem, arrays); the two that agree hold no documents."""
    out = {"both take": [], "both refuse": [], "only the checker takes": [], "only the contract takes": [],
           "certified against the contract": []}
    results = stored_results()
    for label, problem, arrays in altered(seed, count):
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
