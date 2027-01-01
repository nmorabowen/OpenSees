"""WP-237f: the program that ``limitAnalysis export`` writes is the program of the Python reference, entry by entry.

The engine and ``limit_reference.py`` have separate authors and one contract (``tests/limit_interface.md`` 15.4). The rule
for "the same program" and its tolerance are in ``Ladruno_implementation/237f_limit_files.md`` 3.1. The engine's author does
not read this file's imports; a difference is reported to them as a case, a formulation, a row and two values.

Any other problem, for instance a full-size footing:

    python tests/test_limit_engine_identity.py <stem>.problem.json [<formulation-id> ...]
"""

import sys
import tempfile
import time
from pathlib import Path

import numpy as np
import pytest
from scipy import sparse

import limit_problem_file as files
import limit_reference as reference
import test_limit_contract as contract

TOLERANCE = 2.0 ** -40  # 237f_limit_files.md 3.1, set before the engine exported anything
CASES = {name: case for name, case in contract.parse_cases().items() if case["status"] == "active" and case["boundaries"]}
RUNS = [(name, mesh, formulation) for name, case in CASES.items() for mesh in range(len(case["mesh"]))
        for formulation in (contract.LOWER_ID, contract.CONTROL_ID, contract.JUMP_ID)]


def matrix(doc, arrays):
    return sparse.csc_matrix((arrays["A_data"], arrays["A_indices"], arrays["A_indptr"]),
                             shape=(doc["n_rows"], doc["n_variables"])).tocsr()


def row_block(row, doc, problem_arrays):
    """Which rows of 15.4 a row belongs to, as far as the counts alone tell."""
    n_e, n_i = len(problem_arrays["tets"]), (4 * len(problem_arrays["tets"]) - len(problem_arrays["facets"])) // 2
    if row >= doc["n_zero"]:
        return "cones"
    blocks = {contract.LOWER_ID: (("equilibrium", 3 * n_e), ("interior facets", 9 * n_i), ("exterior facets, then footings", None)),
              contract.CONTROL_ID: (("flow", 24 * n_e), ("fixed, symmetry, footings, restrained, load", None)),
              contract.JUMP_ID: (("flow", 24 * n_e), ("jumps", 18 * n_i), ("fixed, symmetry, footings, restrained, load", None))}
    for name, count in blocks[doc["formulation"]]:
        if count is None or row < count:
            return f"{name}, its row {row}"
        row -= count
    raise AssertionError("unreachable")


def differences(expected, expected_arrays, found, found_arrays, problem_arrays, most=10):
    """Where two programs differ, as sentences; an empty list when they are the same program. ``worst`` is the largest
    difference over the size it is compared with."""
    header = [f"{key}: expected {expected[key]!r}, found {found.get(key)!r}" for key in expected
              if key not in ("arrays", "format") and expected[key] != found.get(key)]
    if header:
        return header, np.inf
    left, right = matrix(expected, expected_arrays), matrix(found, found_arrays)
    size = abs(left).max(axis=1).toarray().ravel()
    gap = abs(left - right).tocsr()
    worst_entry = gap.max(axis=1).toarray().ravel()
    with np.errstate(divide="ignore", invalid="ignore"):
        a_ratio = np.where(worst_entry == 0.0, 0.0, worst_entry / size)
        b_gap, b_size = abs(expected_arrays["b"] - found_arrays["b"]), np.maximum(abs(expected_arrays["b"]), size)
        b_ratio = np.where(b_gap == 0.0, 0.0, b_gap / b_size)
        c_gap, c_size = abs(expected_arrays["c"] - found_arrays["c"]), np.max(abs(expected_arrays["c"]), initial=0.0)
        c_ratio = np.where(c_gap == 0.0, 0.0, c_gap / c_size)
    out = []
    for name, ratio in (("A", a_ratio), ("b", b_ratio), ("c", c_ratio)):
        bad = np.nonzero(~(ratio <= TOLERANCE))[0]  # a NaN fails
        if len(bad):
            out.append(f"{name}: {len(bad)} of {len(ratio)} {'variables' if name == 'c' else 'rows'} differ")
        for i in bad[:most]:
            if name == "A":
                j = gap[[i]].indices[np.argmax(gap[[i]].data)]
                out.append(f"  row {i} ({row_block(i, expected, problem_arrays)}), column {j}: "
                           f"expected {left[i, j]!r}, found {right[i, j]!r}")
            else:
                where = f" ({row_block(i, expected, problem_arrays)})" if name == "b" else ""
                out.append(f"  {name}[{i}]{where}: expected {expected_arrays[name][i]!r}, found {found_arrays[name][i]!r}")
    return out, float(max(a_ratio.max(initial=0.0), b_ratio.max(initial=0.0), c_ratio.max(initial=0.0)))


def reference_program(doc, arrays, formulation, query_id):
    program = reference.assemble(doc, arrays, formulation, query_id, validated=True)
    return program.document("reference.npz"), program.arrays()


def engine_program(ops, problem_file, folder, formulation, query_id):
    target = Path(folder) / f"engine.{query_id}.{formulation}.program.h5"
    ops.limitAnalysis("reset")
    ops.limitAnalysis("problem", "-file", str(problem_file))
    ops.limitAnalysis("export", "-query", query_id, "-formulation", formulation, "-file", str(target))
    return files.read_program(target)


# --- the comparison itself -------------------------------------------------------------------------------------------

@pytest.fixture(scope="module")
def small():
    doc, arrays = contract.case_problem_cached(CASES["vm_plate_shear_offset_ref"], 1)
    return doc, arrays, {name: reference_program(doc, arrays, name, "q")
                         for name in (contract.LOWER_ID, contract.CONTROL_ID, contract.JUMP_ID)}


@pytest.mark.parametrize("formulation", [contract.LOWER_ID, contract.CONTROL_ID, contract.JUMP_ID])
def test_the_comparison_sees_one_entry(small, formulation):
    _, problem_arrays, programs = small
    doc, arrays = programs[formulation]
    assert differences(doc, arrays, doc, arrays, problem_arrays) == ([], 0.0)
    # Another storage of the same matrix is the same program: columns unsorted, and a stored zero.
    shuffled = {key: value.copy() for key, value in arrays.items()}
    for j in range(doc["n_variables"]):
        part = slice(arrays["A_indptr"][j], arrays["A_indptr"][j + 1])
        shuffled["A_indices"][part] = arrays["A_indices"][part][::-1]
        shuffled["A_data"][part] = arrays["A_data"][part][::-1]
    assert differences(doc, arrays, doc, shuffled, problem_arrays) == ([], 0.0)

    size = abs(matrix(doc, arrays)).max(axis=1).toarray().ravel()
    for index in np.linspace(0, len(arrays["A_data"]) - 1, 25).astype(int):
        row = arrays["A_indices"][index]
        for step, same in ((0.5 * TOLERANCE, True), (2.0 * TOLERANCE, False), (-2.0 * TOLERANCE, False)):
            moved = dict(arrays, A_data=arrays["A_data"].copy())
            moved["A_data"][index] += step * size[row]
            assert (differences(doc, arrays, doc, moved, problem_arrays)[0] == []) is same, (index, row, step)
    for name in ("b", "c"):
        moved = dict(arrays, **{name: arrays[name].copy()})
        moved[name][len(moved[name]) // 2] += 1e-6 * (1.0 + np.max(abs(moved[name])))
        assert differences(doc, arrays, doc, moved, problem_arrays)[0]
    gone = dict(arrays, A_data=arrays["A_data"].copy())
    gone["A_data"][np.argmax(abs(arrays["A_data"]))] = 0.0
    assert differences(doc, arrays, doc, gone, problem_arrays)[0]
    broken = dict(arrays, A_data=np.full_like(arrays["A_data"], np.nan))
    assert differences(doc, arrays, doc, broken, problem_arrays)[0]
    assert differences(doc, arrays, dict(doc, n_zero=doc["n_zero"] + 1), arrays, problem_arrays)[0]


@pytest.mark.parametrize("name", ["vm_plate_shear_offset_ref", "vm_dead_gravity_shear_layer", "tresca_strip_vm_thin_slab",
                                  "dp_prandtl_surcharge_thin_slab", "upper3d_fixed_phi20", "upper3d_roller_phi30"])
def test_the_tolerance_leaves_room_for_another_order_of_operations(name):
    """The contract test builds the Lower's rows its own way, by edge vectors. That is a second assembly of the same program,
    and its distance from the reference is what the tolerance has to leave room for."""
    doc, arrays = contract.case_problem_cached(CASES[name], 0)
    program, expected = reference_program(doc, arrays, contract.LOWER_ID, "q")
    rows = contract.lower_rows(doc, arrays)
    assert len(rows) == program["n_zero"]
    left, worst = matrix(program, expected), 0.0
    for i, row in enumerate(rows):
        dense = np.zeros(program["n_variables"])
        dense[row["cols"]] += row["a"]
        dense[0] += row["lam"]
        want = left[[i]].toarray().ravel()
        worst = max(worst, np.max(abs(dense - want)) / np.max(abs(want)), abs(row["g"] - expected["b"][i]) / np.max(abs(want)))
    assert worst <= TOLERANCE / 16.0, worst


# --- the engine ------------------------------------------------------------------------------------------------------

@pytest.fixture(scope="session")
def ops():
    module = pytest.importorskip("opensees", reason="opensees.pyd not built")
    assert hasattr(module, "limitAnalysis"), f"{module.__file__} has no limitAnalysis: another build is on the path"
    return module


@pytest.mark.parametrize("name, mesh, formulation", RUNS, ids=lambda item: str(item))
def test_the_engine_exports_the_references_program(ops, name, mesh, formulation, tmp_path):
    doc, arrays = contract.case_problem_cached(CASES[name], mesh)
    files.write_problem(tmp_path / "p.la.h5", doc, arrays)
    for query in doc["queries"]:
        expected, expected_arrays = reference_program(doc, arrays, formulation, query["id"])
        found, found_arrays = engine_program(ops, tmp_path / "p.la.h5", tmp_path, formulation, query["id"])
        contract.validate_program(found, found_arrays, doc, arrays)
        report, _ = differences(expected, expected_arrays, found, found_arrays, arrays)
        assert not report, "\n".join([f"{name}, mesh {mesh}, query {query['id']}, {formulation}", *report])


def main(argv):
    import opensees as ops
    doc, arrays = contract.load_document(argv[0])
    formulations = argv[1:] or [contract.LOWER_ID, contract.CONTROL_ID, contract.JUMP_ID]
    failed = False
    with tempfile.TemporaryDirectory() as folder:
        problem_file = Path(folder) / "p.la.h5"
        files.write_problem(problem_file, doc, arrays)
        for formulation in formulations:
            for query in doc["queries"]:
                start = time.perf_counter()
                found, found_arrays = engine_program(ops, problem_file, folder, formulation, query["id"])
                seconds = time.perf_counter() - start
                expected, expected_arrays = reference_program(doc, arrays, formulation, query["id"])
                report, worst = differences(expected, expected_arrays, found, found_arrays, arrays)
                failed = failed or bool(report)
                print(f"{doc['name']} {query['id']} {formulation}: {'DIFFERENT' if report else 'the same program'}, "
                      f"{expected['n_rows']} rows, worst {worst:.1e}, engine {seconds:.1f} s", *report, sep="\n  ")
    return int(failed)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
