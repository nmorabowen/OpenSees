"""Shared by the tests of the limit-analysis engine (WP-237f): the two interpreters, the exported program, small problems."""

import contextlib
import io
import os
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

import limit_problem_file as files
import test_limit_contract as contract
from _engine import NOT_BUILT, bind_worktree_engine, engine_dir
from _tcl_exe import tcl_exe

_DIST = engine_dir()
if _DIST is None:
    pytest.skip(NOT_BUILT, allow_module_level=True)
ops = bind_worktree_engine(_DIST)

LOWER, CONTROL, JUMP = contract.LOWER_ID, contract.CONTROL_ID, contract.JUMP_ID
FORMULATIONS = (LOWER, CONTROL, JUMP)
CASES = [case for case in contract.parse_cases().values() if case["status"] == "active" and case["boundaries"]]


# --- the command -----------------------------------------------------------------------------------------------------

@contextlib.contextmanager
def captured():
    """What the command prints: its messages go to Python's sys.stderr."""
    old, sys.stderr = sys.stderr, io.StringIO()
    try:
        yield sys.stderr
    finally:
        sys.stderr = old


def refusal(*args):
    """The text of a command that must be refused, and the contract's code in it (None for a usage error)."""
    with captured() as text, pytest.raises(ops.OpenSeesError):
        ops.limitAnalysis(*args)
    message = text.getvalue()
    assert message.startswith(f"WARNING limitAnalysis {args[0]} -- "), message
    found = re.match(r"WARNING limitAnalysis \w+ -- (\w+)(?:: |\n)", message)
    return message, found and found.group(1)


def bound_of(formulation):
    return "lower" if formulation == LOWER else "upper"


def admits(doc, formulation):
    try:
        contract.validate_formulation(bound_of(formulation), formulation, doc)
        return True
    except contract.ContractError:
        return False


def load(folder, doc, arrays, name="p.la.h5"):
    path = Path(folder) / name
    files.write_problem(path, doc, arrays)
    assert ops.limitAnalysis("problem", "-file", str(path)) == doc["problem_sha256"]
    return path


def export(folder, query, formulation):
    """The program of the loaded problem, as the contract's record."""
    path = Path(folder) / f"p.{query}.{formulation}.program.h5"
    ops.limitAnalysis("export", "-query", query, "-formulation", formulation, "-file", str(path))
    return files.read_program(path)


def run_tcl(script, folder):
    """Runs a deck in OpenSees.exe and returns what it printed. The deck must reach its last line."""
    exe = tcl_exe()
    if exe is None:
        pytest.skip("classic Tcl program OpenSees not found")
    deck = Path(folder) / "deck.tcl"
    deck.write_text(script + '\nputs "DECK-DONE"\n', encoding="utf-8")
    run = subprocess.run([exe, str(deck)], cwd=folder, stdin=subprocess.DEVNULL, capture_output=True, text=True,
                         errors="replace", timeout=300, env=dict(os.environ, LADRUNO_OPENSEES_QUIET="1"))
    text = run.stdout + run.stderr
    assert "DECK-DONE" in text, text
    return text


# --- the program as a matrix -----------------------------------------------------------------------------------------

class Program:
    """A x + s = b with the contract's layout of columns (15.4)."""

    def __init__(self, doc, arrays, problem):
        from scipy.sparse import csc_matrix
        self.doc, self.b, self.c = doc, arrays["b"], arrays["c"]
        self.A = csc_matrix((arrays["A_data"], arrays["A_indices"], arrays["A_indptr"]),
                            shape=(doc["n_rows"], doc["n_variables"])).tocsr()
        self.n_f, self.n_zero = len(problem["footings"]), doc["n_zero"]

    def zero(self, x):
        """A x of the rows of the zero cone."""
        return (self.A @ x)[:self.n_zero]

    def slack(self, x, block=0):
        """The cone slacks of one block, one row per cone."""
        start = self.n_zero + sum(c["dim"] * c["count"] for c in self.doc["cones"][:block])
        cone = self.doc["cones"][block]
        return (self.b - self.A @ x)[start:start + cone["dim"] * cone["count"]].reshape(-1, cone["dim"])


def program(folder, doc, arrays, formulation, query=0):
    """Loads a problem, exports one program, validates it against the contract and wraps it."""
    load(folder, doc, arrays)
    record = export(folder, doc["queries"][query]["id"], formulation)
    contract.validate_program(*record, doc, arrays)
    return Program(*record, doc)


# --- problems --------------------------------------------------------------------------------------------------------

def body(counts=(2, 2, 2), seed=3):
    """An uneven, sheared and rotated block: the vertices on the unit block, the same vertices moved, and the tets."""
    rng = np.random.default_rng(seed)
    unit, tets = contract.kuhn_tet4((0, 0, 0), (1, 1, 1), counts)
    inside = np.all((unit > 1e-9) & (unit < 1 - 1e-9), axis=1)
    moved = unit + np.where(inside[:, None], rng.uniform(-0.1, 0.1, unit.shape), 0.0)
    turn, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    turn *= np.sign(np.linalg.det(turn))
    return unit, moved @ (turn @ (np.diag([1.0, 1.3, 0.8]) + np.triu(np.full((3, 3), 0.2), 1))).T + [0.3, -0.2, 0.5], tets


def problem_on(unit, vertices, tets, sets, regions, footings=(), queries=(), region_of=None, t0=None, t1=None):
    """A problem whose boundary sets are chosen on the unit block: `sets` is [(entry, test(x))], first match wins.

    t0 and t1 map an outward normal n and the three vertices of a facet to its (3, 3) table, on traction sets.
    """
    nodes, tet10 = contract.tet10_from_tet4(vertices, tets)
    _, exterior = contract.mesh_facets(tet10)
    facets = np.array(exterior, dtype="<i8")
    facet_set = np.empty(len(facets), dtype="<i8")
    loads = np.zeros((2, len(facets), 3, 3))
    for row, (e, f) in enumerate(facets):
        corner = tets[e][list(contract.FACET_VERTICES[f])]
        facet_set[row] = next(i for i, (_, test) in enumerate(sets) if np.all(test(unit[corner])))
        if sets[facet_set[row]][0]["kind"] == "traction":
            _, n = area_normal(vertices[corner])
            for table, load_of in zip(loads, (t0, t1)):
                if load_of is not None:
                    table[row] = load_of(n, vertices[corner])
    arrays = {"nodes": nodes.astype("<f8"), "tets": tet10.astype("<i8"),
              "element_region": np.zeros(len(tets), "<i8") if region_of is None else np.asarray(region_of, "<i8"),
              "facets": facets, "facet_set": facet_set, "t0": loads[0], "t1": loads[1]}
    doc = {"format": contract.FORMAT_PROBLEM, "format_version": 0, "arrays": "p.problem.npz", "name": "engine test",
           "units": {"length": "m", "force": "kN"}, "conventions": dict(contract.CONVENTIONS),
           "domain": {"target": "box", "truncation_sets": [], "symmetry_sets": [], "ground": None, "exterior_load_free": True},
           "length_scale": 1.0, "regions": regions, "boundary_sets": [entry for entry, _ in sets],
           "footings": list(footings), "queries": list(queries)}
    return sealed(doc, arrays)


def area_normal(x):
    cross = np.cross(x[1] - x[0], x[2] - x[0])
    return 0.5 * np.linalg.norm(cross), cross / np.linalg.norm(cross)


def sealed(doc, arrays):
    doc["problem_sha256"] = contract.document_hash(doc, arrays, "problem_sha256")
    return doc, arrays


def ray(n_f=0, F0=None, F1=None, restrained=(), name="q"):
    zero = [[0.0] * 6 for _ in range(n_f)]
    return {"id": name, "form": "ray", "restrained": [list(p) for p in restrained], "F0": F0 or zero, "F1": F1 or zero}
