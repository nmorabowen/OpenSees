"""The limit-analysis engine's exported programs (WP-237f part 1): known fields through every row, and the stored results.

Nothing here compares with the Python reference. A field whose strains, tractions, jumps and powers are computed in this
file (by quadrature, or with the contract's own helpers) goes through the exported rows, in the exact order of
tests/limit_interface.md 15.4. The refusals and the command are in test_limit_engine_command.py.

The mutants of family LIMIT that change the program die here: NOTRACTION, NOGRAVITY and RESULTANTFLIP in
test_lower_rows_are_the_balance_of_a_stress_field, WEAKCONE in test_the_lower_cone_is_the_yield_surface.

Slow tier (--runslow): the finer meshes of the cases, 63 tests, 71 s on one core of an Esmeralda node (2027-01-01). The longest
takes 6 s. The other 54 tests take 4 s there.
"""

import copy
import math

import numpy as np
import pytest

import test_limit_contract as contract
from ladruno_limit_engine_harness import (CASES, CONTROL, FORMULATIONS, JUMP, LOWER, admits, area_normal, body, load,
                                          export, problem_on, program, ray)

pytestmark = pytest.mark.zone_a

FORMS = ("ray", "fixed_components", "support")
S2 = math.sqrt(2.0)


# --- a problem with everything in it ---------------------------------------------------------------------------------

def mixed(form, alpha=0.2):
    """Two rollers that share an edge, a fixed base, two footings that share nodes, loads and weight, two regions.

    Footing 0 has two sets, on the top and on a side, so one element owns two of its facets.
    """
    unit, vertices, tets = body()
    on = lambda axis, value: lambda x: np.abs(x[:, axis] - value) < 1e-9  # noqa: E731
    sets = [({"name": "base", "kind": "fixed"}, on(2, 0.0)), ({"name": "wall x", "kind": "symmetry"}, on(0, 0.0)),
            ({"name": "wall y", "kind": "symmetry"}, on(1, 0.0)),
            ({"name": "top 1", "kind": "footing", "footing": 1}, lambda x: on(2, 1.0)(x) & (x[:, 0] < 0.6)),
            ({"name": "top 0", "kind": "footing", "footing": 0}, on(2, 1.0)),
            ({"name": "side 0", "kind": "footing", "footing": 0}, lambda x: on(0, 1.0)(x) & (x[:, 2] > 0.4)),
            ({"name": "push", "kind": "traction"}, on(1, 1.0)), ({"name": "rest", "kind": "free"}, on(0, 1.0))]
    rng = np.random.default_rng(11)
    with_reference = form != "support"
    regions = [{"name": "sand", "criterion": "drucker_prager", "k": 0.8, "alpha": alpha, "b0": [0.3, -0.4, -1.7],
                "b1": [0.2, 0.1, -0.3] if with_reference else [0.0] * 3},
               {"name": "clay", "criterion": "von_mises", "k": 1.5, "b0": [0.0, 0.6, -2.1], "b1": [0.0] * 3}]
    restrained = [[1, 5], [0, 1]]
    F = rng.uniform(-1, 1, (2, 2, 6))
    F[:, 1, 5] = F[:, 0, 1] = 0.0
    query = {"id": "q", "form": form, "restrained": restrained}
    if form == "ray":
        query.update(F0=F[0].tolist(), F1=F[1].tolist())
    elif form == "fixed_components":
        F[0] = 0.0
        F[0][0][2], F[0][1][0], F[1][0][2], F[1][1][0] = 0.7, -0.2, 0.0, 0.0
        query.update(fixed=[[1, 0, -0.2], [0, 2, 0.7]], direction=F[1].tolist())
    else:
        query.update(direction=F[1].tolist())
    footings = [{"name": "A", "x_ref": [0.9, -0.3, 1.4], "interface_law": "bonded"},
                {"name": "B", "x_ref": [0.0, 0.0, 0.0], "interface_law": "bonded"}]
    push = rng.uniform(-1, 1, (2, 3, 3))
    doc, arrays = problem_on(unit, vertices, tets, sets, regions, footings, [query], np.arange(len(tets)) % 3 == 0,
                             t0=lambda n, x: push[0] + x, t1=(lambda n, x: push[1]) if with_reference else None)
    return doc, arrays, F


class Mesh:
    """Geometry of a problem by the contract's helpers."""

    def __init__(self, doc, arrays):
        self.doc, self.arrays = doc, arrays
        self.nodes, self.tets = arrays["nodes"], arrays["tets"]
        self.interior, _ = contract.mesh_facets(self.tets)
        self.kinds = [item["kind"] for item in doc["boundary_sets"]]
        self.restrained = {tuple(pair) for pair in doc["queries"][0]["restrained"]}

    def corners(self, e):
        return self.nodes[self.tets[e][:4]]

    def points(self, e):
        x = self.corners(e)
        return np.vstack([x, [0.5 * (x[a] + x[b]) for a, b in contract.EDGES]])

    def region(self, e):
        return self.doc["regions"][self.arrays["element_region"][e]]

    def exterior(self):
        """(row, e, f, set) in `facets` order."""
        for row, ((e, f), s) in enumerate(zip(self.arrays["facets"], self.arrays["facet_set"])):
            yield row, int(e), int(f), int(s)

    def set_nodes(self, kind, broken, footing=None, one=None):
        """Ascending velocity nodes of the sets of a kind, each with the element node that carries it."""
        found = {}
        for _, e, f, s in self.exterior():
            item = self.doc["boundary_sets"][s]
            if item["kind"] == kind and item.get("footing") == footing and one in (None, s):
                for a in contract.FACET_NODES[f]:
                    found[10 * e + a if broken else int(self.tets[e][a])] = (e, a)
        return dict(sorted(found.items()))


def triangle_rule(order=4):
    """Barycentric points and weights (summing to 1) exact to degree 2 order - 2: products of a line rule."""
    points, weights = np.polynomial.legendre.leggauss(order)
    points, weights = 0.5 * (points + 1.0), 0.5 * weights
    for u, wu in zip(points, weights):
        for v, wv in zip(points, weights):
            yield np.array([1.0 - u, u * (1.0 - v), u * v]), 2.0 * u * wu * wv


def tet_rule():
    """Four points, exact to degree 2."""
    inner = (5.0 - math.sqrt(5.0)) / 20.0
    for i in range(4):
        bary = np.full(4, inner)
        bary[i] = 1.0 - 3.0 * inner
        yield bary, 0.25


def reference_loads(doc, F):
    """(b, t, footing) of the fixed part and of the part that lambda multiplies."""
    arrays_of = ("b0", "t0"), ("b1", "t1")
    return [(b, t, F[i]) for i, (b, t) in enumerate(arrays_of)]


# --- the Lower -------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("form", FORMS)
def test_lower_rows_are_the_balance_of_a_stress_field(form, tmp_path):
    """A random linear stress in every element: each row of 15.4, in order, against its own integral or traction."""
    doc, arrays, F = mixed(form)
    P, M = program(tmp_path, doc, arrays, LOWER), Mesh(doc, arrays)
    rng = np.random.default_rng(5)
    load_factor = 0.0 if form == "support" else 0.7
    sigma = rng.uniform(-1, 1, (len(M.tets), 4, 6))
    x = np.concatenate([[] if form == "support" else [load_factor], sigma.ravel()])

    def traction(e, f, n):
        return sigma[e][list(contract.FACET_VERTICES[f])] @ contract.voigt_n(n).T

    want = []
    for e in range(len(M.tets)):
        grads, _ = contract.tet_gradients(M.corners(e))
        region = M.region(e)
        want += list(sum(contract.voigt_n(grads[i]) @ sigma[e][i] for i in range(4))
                     + region["b0"] + load_factor * np.array(region["b1"]))
    for (e1, f1), (e2, f2) in M.interior:
        n, _ = contract.facet_geometry(M.corners(e1), f1)
        mine, its = traction(e1, f1, n), traction(e2, f2, n)
        order = [int(M.tets[e2][a]) for a in contract.FACET_VERTICES[f2]]
        want += list((mine - its[[order.index(M.tets[e1][a]) for a in contract.FACET_VERTICES[f1]]]).ravel())
    resultant = np.zeros((2, 6))
    for row, e, f, s in M.exterior():
        n, area = contract.facet_geometry(M.corners(e), f)
        t = traction(e, f, n)
        if M.kinds[s] in ("free", "traction"):
            want += list((t - arrays["t0"][row] - load_factor * arrays["t1"][row]).ravel())
        elif M.kinds[s] == "symmetry":
            n_set = contract.symmetry_set_normal(doc, arrays, s)
            want += list((traction(e, f, n_set) @ np.array(contract.tangent_basis(n_set)).T).ravel())
        elif M.kinds[s] == "footing":
            footing = doc["boundary_sets"][s]["footing"]
            corner = M.corners(e)[list(contract.FACET_VERTICES[f])]
            for bary, weight in triangle_rule():
                force = bary @ t
                resultant[footing] += area * weight * np.concatenate(
                    [force, np.cross(bary @ corner - doc["footings"][footing]["x_ref"], force)])
    if form == "support":
        assert P.c @ x == pytest.approx(-float(np.sum(F[1] * resultant)), rel=1e-12)
    else:
        want += [resultant[f][c] - load_factor * F[1][f][c] - F[0][f][c] for f in range(2) for c in range(6)
                 if (f, c) not in M.restrained]
        assert np.array_equal(np.flatnonzero(P.c), [0]) and P.c[0] == -1.0
    assert P.n_zero == len(want)
    np.testing.assert_allclose(P.zero(x) - P.b[:P.n_zero], want, rtol=0, atol=1e-12)


@pytest.mark.parametrize("alpha", [0.05, 0.2, 0.5])
def test_the_lower_cone_is_the_yield_surface(alpha, tmp_path):
    """A stress on the yield surface is on the boundary of its cone; 1 % less is inside and 1 % more outside."""
    doc, arrays, _ = mixed("ray", alpha)
    P, M = program(tmp_path, doc, arrays, LOWER), Mesh(doc, arrays)
    rng = np.random.default_rng(2)
    sigma = rng.uniform(-1, 1, (len(M.tets), 4, 6))
    for e in range(len(M.tets)):
        region = M.region(e)
        k, a = region["k"], region.get("alpha", 0.0)
        for i in range(4):
            value = contract.yield_value(sigma[e][i], 0.0, a)  # sqrt(J2) + alpha I1, positively homogeneous
            if value <= 0.05:
                sigma[e][i][:3] -= sigma[e][i][:3].mean()
                value = contract.yield_value(sigma[e][i], 0.0, a)
            sigma[e][i] *= k / value
    k = np.repeat([M.region(e)["k"] for e in range(len(M.tets))], 4)
    for factor, sign in ((1.0, 0.0), (0.99, 1.0), (1.01, -1.0)):
        slack = P.slack(np.concatenate([[0.0], factor * sigma.ravel()]))
        room = slack[:, 0] - np.linalg.norm(slack[:, 1:], axis=1)
        np.testing.assert_allclose(room, sign * 0.01 * S2 * k, rtol=1e-9, atol=1e-12)


# --- the two Uppers --------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("form", FORMS)
@pytest.mark.parametrize("formulation", [CONTROL, JUMP])
def test_upper_rows_are_the_rates_of_a_velocity_field(formulation, form, tmp_path):
    """A random quadratic velocity and random cone variables: each row of 15.4, in order, and the whole objective."""
    doc, arrays, F = mixed(form)
    P, M = program(tmp_path, doc, arrays, formulation), Mesh(doc, arrays)
    broken, n_e = formulation == JUMP, len(M.tets)
    rng = np.random.default_rng(8)
    nodal = rng.uniform(-1, 1, (10 * n_e if broken else len(M.nodes), 3))
    V = rng.uniform(-1, 1, (2, 6))
    flow = rng.uniform(-1, 1, (n_e, 4, 6))
    jump = rng.uniform(-1, 1, (len(M.interior) if broken else 0, 6, 3))
    x = np.concatenate([nodal.ravel(), V.ravel(), flow.ravel(), jump.ravel()])
    at = lambda e: nodal[10 * e:10 * e + 10] if broken else nodal[M.tets[e]]  # noqa: E731

    want, cost = [], 0.0
    for e in range(n_e):
        region, (_, volume) = M.region(e), contract.tet_gradients(M.corners(e))
        for i in range(4):
            r, z = flow[e][i][0], flow[e][i][1:]
            want += list(contract.strain_rate_at_vertex(M.points(e), at(e), i)
                         - S2 * region.get("alpha", 0.0) * r * contract.ONE - contract.Q.T @ z)
            cost += volume / 4.0 * S2 * region["k"] * r
    for index, ((e1, f1), (e2, f2)) in enumerate(M.interior if broken else ()):
        n, area = contract.facet_geometry(M.corners(e1), f1)
        its = {int(M.tets[e2][a]): at(e2)[a] for a in contract.FACET_NODES[f2]}
        opening = [its[int(M.tets[e1][a])] - at(e1)[a] for a in contract.FACET_NODES[f1]]
        region = M.region(e1)
        tau, root = contract.jump_constants(region.get("alpha", 0.0))
        coefficients = contract.bernstein_from_nodal(opening) @ np.array([n, *contract.tangent_basis(n)]).T
        want += list((coefficients - jump[index] * [tau, 1.0, 1.0]).ravel())
        cost += area / 6.0 * region["k"] / root * jump[index][:, 0].sum()
    fixed = M.set_nodes("fixed", broken)
    for e, a in fixed.values():
        want += list(at(e)[a])
    for s, kind in enumerate(M.kinds):
        if kind == "symmetry":
            n = contract.symmetry_set_normal(doc, arrays, s)
            want += [n @ at(e)[a] for key, (e, a) in M.set_nodes("symmetry", broken, one=s).items() if key not in fixed]
    for f, footing in enumerate(doc["footings"]):
        for e, a in M.set_nodes("footing", broken, footing=f).values():
            want += list(at(e)[a] - V[f][:3] - np.cross(V[f][3:], M.points(e)[a] - footing["x_ref"]))
    want += [V[f][c] for f, c in doc["queries"][0]["restrained"]]

    power = []
    for b, t, resultant in reference_loads(doc, F):
        total = 0.0 if form == "support" else float(np.sum(resultant * V))
        for e in range(n_e):
            _, volume = contract.tet_gradients(M.corners(e))
            total += sum(volume * w * np.dot(M.region(e)[b], contract.p2_values(bary) @ at(e)) for bary, w in tet_rule())
        for row, e, f, _ in M.exterior():
            _, area = contract.facet_geometry(M.corners(e), f)
            for bary, w in triangle_rule():
                full = np.zeros(4)
                full[list(contract.FACET_VERTICES[f])] = bary
                total += area * w * float((bary @ arrays[t][row]) @ (contract.p2_values(full) @ at(e)))
        power.append(total)
    if form == "support":
        want += [V[f][c] - F[1][f][c] for f in range(2) for c in range(6) if (f, c) not in M.restrained]
    else:
        want += [power[1] - 1.0]
    assert P.n_zero == len(want)
    np.testing.assert_allclose(P.zero(x) - P.b[:P.n_zero], want, rtol=0, atol=1e-11)
    assert P.c @ x == pytest.approx(cost - power[0], rel=1e-11)
    assert np.array_equal(P.slack(x).ravel(), flow.ravel())
    if broken:
        assert np.array_equal(P.slack(x, 1).ravel(), jump.ravel())


def test_fixed_components_is_the_ray_with_these_loads(tmp_path):
    """Contract 7: the fixed values are F0 and the direction is F1."""
    doc, arrays, F = mixed("fixed_components")
    twin = copy.deepcopy(doc)
    twin["queries"] = [ray(2, F[0].tolist(), F[1].tolist(), doc["queries"][0]["restrained"])]
    twin["problem_sha256"] = contract.document_hash(twin, arrays, "problem_sha256")
    for formulation in FORMULATIONS:
        one, two = (program(tmp_path, d, arrays, formulation) for d in (doc, twin))
        assert (one.A != two.A).nnz == 0 and np.array_equal(one.b, two.b) and np.array_equal(one.c, two.c)


def test_the_stored_middle_of_an_edge_is_checked_and_not_used(tmp_path):
    """Contract 3.1: every operator uses the vertices. A mid-edge node within the tolerance changes no entry."""
    doc, arrays, _ = mixed("ray")
    moved = {name: value.copy() for name, value in arrays.items()}
    middle = np.unique(arrays["tets"][:, 4:])
    moved["nodes"][middle] += np.random.default_rng(1).uniform(-1e-11, 1e-11, (len(middle), 3))
    moved_doc = copy.deepcopy(doc)
    moved_doc["problem_sha256"] = contract.document_hash(moved_doc, moved, "problem_sha256")
    for formulation in FORMULATIONS:
        one, two = program(tmp_path, doc, arrays, formulation), program(tmp_path, moved_doc, moved, formulation)
        assert (one.A != two.A).nnz == 0 and np.array_equal(one.b, two.b) and np.array_equal(one.c, two.c)


def test_a_body_far_from_the_origin_keeps_its_lever_arms(tmp_path):
    """In map coordinates the arm of a mid-edge node is the mean of the two vertex arms (19.6.2), to the last digits."""
    from fractions import Fraction
    doc, arrays, _ = mixed("ray")
    far = np.array([4.1e4, 9.7e4, 2.8e3])  # much farther, and rounding bends the turned symmetry plane beyond its tolerance
    arrays["nodes"][:] += far
    middle = contract.EDGES
    for tet in arrays["tets"]:  # the file's own middles, rounded at the new place
        for a, (p, q) in enumerate(middle):
            arrays["nodes"][tet[4 + a]] = 0.5 * (arrays["nodes"][tet[p]] + arrays["nodes"][tet[q]])
    for footing in doc["footings"]:
        footing["x_ref"] = (np.array(footing["x_ref"]) + far).tolist()
    doc["problem_sha256"] = contract.document_hash(doc, arrays, "problem_sha256")
    M = Mesh(doc, arrays)
    for formulation in (CONTROL, JUMP):
        P, broken = program(tmp_path, doc, arrays, formulation), formulation == JUMP
        row = P.n_zero - 1 - len(M.restrained) - 3 * sum(len(M.set_nodes("footing", broken, footing=f)) for f in range(2))
        first = 3 * (10 * len(M.tets) if broken else len(M.nodes))
        for f, footing in enumerate(doc["footings"]):
            for e, a in M.set_nodes("footing", broken, footing=f).values():
                ends = [a, a] if a < 4 else middle[a - 4]
                x, y, z = (float(sum(Fraction(M.nodes[M.tets[e][p]][c]) for p in ends) / 2 - Fraction(footing["x_ref"][c]))
                           for c in range(3))
                spin = P.A[row:row + 3, first + 6 * f + 3:first + 6 * f + 6].toarray()
                np.testing.assert_allclose(spin, [[0, -z, y], [z, 0, -x], [-y, x, 0]], rtol=0, atol=2.0 ** -42)
                row += 3
        assert row == P.n_zero - 1 - len(M.restrained)


# --- the stored results ----------------------------------------------------------------------------------------------

def completed(P, head, doc, problem_arrays, broken):
    """The velocities with the cheapest cone variables the exported rows allow."""
    blocks = [(6, 4 * len(problem_arrays["tets"]))]
    if broken:
        blocks.append((3, 6 * len(contract.mesh_facets(problem_arrays["tets"])[0])))
    x, row, column = np.concatenate([head, np.zeros(P.A.shape[1] - len(head))]), 0, len(head)
    drive = P.zero(x)
    for size, count in blocks:
        for _ in range(count):
            own = P.A[row:row + size, column:column + size].toarray()
            value = np.linalg.lstsq(own[:, 1:], -drive[row:row + size], rcond=None)[0] if not own[:, 0].any() \
                else np.linalg.solve(own, -drive[row:row + size])
            if len(value) == size - 1:  # no dilation: the head of the cone is the length of the rest
                value = np.concatenate([[np.linalg.norm(value)], value])
            x[column:column + size] = value
            row, column = row + size, column + size
    return x


@pytest.mark.parametrize("path", sorted(contract.DATA.glob("*.result.json")), ids=lambda p: p.name.removesuffix(".result.json"))
def test_a_stored_result_solves_the_exported_program(path, tmp_path):
    """Feasible in the exported rows, and its objective there is the stored value."""
    result, fields = contract.load_document(path)
    doc, arrays = contract.load_document(path.with_name(".".join(path.name.split(".")[:2]) + ".problem.json"))
    formulation, value = result["formulation"], result["value"]
    P = program(tmp_path, doc, arrays, formulation)
    if formulation == LOWER:
        x = np.concatenate([[value], fields["sigma"].ravel()])
        assert P.c @ x == -value
    else:
        velocity = fields["element_velocity" if formulation == JUMP else "velocity"]
        head = np.concatenate([velocity.ravel(), fields["footing_velocity"].ravel()])
        work = (P.A[P.n_zero - 1, :len(head)] @ head).item()  # the last zero row of a ray is W1 = 1
        assert work > 0.0
        x = completed(P, head / work, doc, arrays, formulation == JUMP)
        assert P.c @ x == pytest.approx(value, rel=1e-9)
    np.testing.assert_allclose(P.zero(x), P.b[:P.n_zero], rtol=0, atol=1e-9)
    room = np.concatenate([s[:, 0] - np.linalg.norm(s[:, 1:], axis=1)
                           for s in (P.slack(x, block) for block in range(len(P.doc["cones"])))])
    assert room.min() > -1e-9
    assert room.min() < 1e-5  # every stored field yields somewhere


# --- the cases of ADR 237 --------------------------------------------------------------------------------------------

def accepted(case, mesh, folder):
    doc, arrays = contract.build_case_problem(case, mesh)
    load(folder, doc, arrays)
    for formulation in FORMULATIONS:
        if not admits(doc, formulation):
            continue
        record, data = export(folder, doc["queries"][0]["id"], formulation)
        contract.validate_program(record, data, doc, arrays)
        step = np.diff(data["A_indices"])
        step[data["A_indptr"][1:-1][(data["A_indptr"][1:-1] > 0) & (data["A_indptr"][1:-1] < len(data["A_indices"]))] - 1] = 1
        assert step.min() > 0  # rows ascend in every column, without a duplicate
        assert np.all(data["A_data"] != 0.0)


@pytest.mark.parametrize("case", CASES, ids=lambda case: case["name"])
def test_every_case_exports_a_valid_program(case, tmp_path):
    accepted(case, 0, tmp_path)


@pytest.mark.slow
@pytest.mark.parametrize("case, mesh", [(case, mesh) for case in CASES for mesh in range(1, len(case["mesh"]))],
                         ids=lambda item: item["name"] if isinstance(item, dict) else f"m{item}")
def test_every_finer_mesh_exports_a_valid_program(case, mesh, tmp_path):
    accepted(case, mesh, tmp_path)


def test_area_normal_is_the_contracts():
    """The harness and the contract agree on a facet, so that the loads of `mixed` are on the outward side."""
    _, vertices, tets = body()
    for f in range(4):
        n, area = contract.facet_geometry(vertices[tets[0]], f)
        mine = area_normal(vertices[tets[0]][list(contract.FACET_VERTICES[f])])
        assert mine[0] == pytest.approx(area) and mine[1] == pytest.approx(n)
