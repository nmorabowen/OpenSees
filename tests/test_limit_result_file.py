"""The engine's results file (``Ladruno_implementation/237f_limit_results.md``): round trips and refusals. No OpenSees."""

import copy
import functools
import json
import re
from pathlib import Path

import h5py
import numpy as np
import pytest

import limit_problem_file as files
import limit_result_file as results
import limit_result_fixtures as fixtures
import test_limit_contract as contract
from limit_result_file import ladruno_format
from test_limit_contract import CONTROL_ID, JUMP_ID, LOWER_ID, ContractError

pytestmark = pytest.mark.zone_a

LAYOUT = Path(__file__).resolve().parents[1] / "Ladruno_implementation" / "237f_limit_results.md"
STORED = sorted(contract.DATA.glob("*.result.json"))
MODEL = f"MODEL/ELEMENTS/{results.ELEMENT_GROUP}"
STRESS = f"RESULTS/ON_ELEMENTS/material.stress/{results.ELEMENT_BUCKET}"
JUMP = f"RESULTS/ON_ELEMENTS/elementVelocity/{results.ELEMENT_BUCKET}"
GROUP = "MODEL/LIMIT_ANALYSIS"


@functools.cache
def problem_of(stem):
    return contract.load_document(contract.DATA / f"{stem}.problem.json")


@functools.cache
def skew_problem():
    """A valid problem on an unstructured mesh without any symmetry (276 tetrahedra), with two footings, two queries and three regions."""
    case = contract.parse_cases()["upper3d_fixed_phi10"]
    doc, arrays = contract.build_case_problem(case)
    doc, arrays = json.loads(json.dumps(doc)), dict(arrays)
    arrays["element_region"] = np.arange(len(arrays["tets"]), dtype="<i8") % 3
    doc["regions"] = [{**doc["regions"][0], "name": name} for name in ("a", "b", "")]
    doc["name"], doc["units"] = "ünsymmetrical", {"length": "", "force": "kN"}
    doc["footings"].append({**doc["footings"][0], "name": "second"})
    free = next(i for i, item in enumerate(doc["boundary_sets"]) if item["kind"] == "free")
    arrays["facet_set"] = arrays["facet_set"].copy()
    arrays["facet_set"][np.nonzero(arrays["facet_set"] == free)[0][0]] = len(doc["boundary_sets"])
    doc["boundary_sets"].append({"name": "second", "kind": "footing", "footing": 1})
    query = doc["queries"][0]
    query["F0"], query["F1"] = query["F0"] + [[0.0] * 6], query["F1"] + [[0.0] * 6]
    doc["queries"] = [query, {**query, "id": "second query"}]
    doc["problem_sha256"] = contract.document_hash(doc, arrays, "problem_sha256")
    contract.validate_problem(doc, arrays)
    return doc, arrays


def renamed(**keys):
    """The skew problem with other texts: ``ids`` for the two queries, or a key of the problem."""
    doc, arrays = copy.deepcopy(skew_problem()[0]), skew_problem()[1]
    for query, name in zip(doc["queries"], keys.pop("ids", ())):
        query["id"] = name
    doc.update(keys)
    doc["problem_sha256"] = contract.document_hash(doc, arrays, "problem_sha256")
    contract.validate_problem(doc, arrays)
    return doc, arrays


def made(problem, problem_arrays, formulation, query="q", status="solved", optional=(), seed=0, **keys):
    """A record with numbers of no meaning, all different, and every key of the contract. Nobody would certify it."""
    rng = np.random.default_rng(seed)
    bound = formulation.split(".")[0]
    rows = {"elements": len(problem_arrays["tets"]), "nodes": len(problem_arrays["nodes"]), "footings": len(problem["footings"]), None: 3}
    shapes = {"sigma": ("elements", 4, 6), "velocity": ("nodes", 3), "element_velocity": ("elements", 10, 3),
              "strain_rate": ("elements", 4, 6), "dissipation": ("elements", 4)}
    arrays = {}
    for name in (*results.ARRAYS_OF[formulation][0], *optional) if status in contract.SOLVER_STATUS_WITH_VALUE else ():
        if name == "apex_zero":
            arrays[name] = np.array([[0, 1], [0, 6], [1, 2]] if formulation == JUMP_ID else [[0, 1], [0, 6], [0, 9]], dtype="<i8")
            continue
        first, *rest = shapes.get(name) or (results.GROUP_ARRAYS[name][1], *results.GROUP_ARRAYS[name][2])
        arrays[name] = rng.standard_normal((rows[first], *rest)) * 10.0 ** rng.integers(-9, 9, (rows[first], *rest))
        arrays[name].flat[:2] = (-0.0, 5e-324)
    if "apex_zero_dual" in arrays and formulation == JUMP_ID:
        arrays["apex_zero_dual"][2, 3:] = 0.0
    value = 1.0 / 3.0 if arrays else None
    doc = {
        "format": contract.FORMAT_RESULT, "format_version": 0, "arrays": f"made.m0.{query}.{formulation}.result.npz",
        "problem_sha256": problem["problem_sha256"], "query_id": query, "bound": bound, "formulation": formulation,
        "producer": {"name": "test-maker", "version": ""},
        "solver": {"name": "none", "version": "0", "settings": {"time_limit": None, "ids": [1, 2.5, "é", True], "empty": {}, "tol": 1e-8}},
        "solver_status": status, "value": value, "objective": -value if value and bound == "lower" else value and 0.1 + 0.2,
        "wall_time_s": 12.345678901234567, **keys}
    if "interior_sigma" in arrays:
        doc["interior_value"] = 0.1
    doc["result_sha256"] = contract.document_hash(doc, arrays, "result_sha256")
    return doc, arrays


def same(back, doc, arrays):
    assert back[0] == doc and json.dumps(back[0]["solver"]["settings"]) == json.dumps(doc["solver"]["settings"])
    assert set(back[1]) == set(arrays)
    for name, values in arrays.items():
        mine = back[1][name]
        assert mine.dtype == values.dtype and mine.shape == values.shape and mine.tobytes() == values.tobytes(), name


def fork_accepts(path):
    return ladruno_format.validate(str(path)) + ladruno_format.round_trip_oracle(str(path))


# --- round trips -----------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("path", STORED, ids=lambda item: item.name.removesuffix(".result.json"))
def test_a_stored_result_keeps_every_bit_and_its_hash(path, tmp_path):
    doc, arrays = contract.load_document(path)
    problem = problem_of(path.name.split(".q.")[0])
    target = tmp_path / "p.ladruno"
    results.write_result(target, *problem, doc, arrays)
    (back,) = results.read_results(target, *problem).values()
    same(back, doc, arrays)
    assert fork_accepts(target) == []
    results.to_records(target, tmp_path)
    again = contract.load_document(tmp_path / path.name)
    contract.validate_result(*again, *problem)
    same(again, doc, arrays)
    assert (tmp_path / doc["arrays"]).exists()


ALL_ARRAYS = [(formulation, name) for formulation, (_, optional) in results.ARRAYS_OF.items() for name in optional]
PARTNER = {"interior_velocity": ("interior_footing_velocity",), "interior_element_velocity": ("interior_footing_velocity",),
           "apex_zero_dual": ("apex_zero",)}


@pytest.mark.parametrize("formulation, optional", [
    *[(f, (name, *PARTNER.get(name, ()))) for f, name in ALL_ARRAYS if name != "interior_footing_velocity"],
    *[(f, optional) for f, (_, optional) in results.ARRAYS_OF.items()]], ids=lambda item: item if isinstance(item, str) else "+".join(item))
def test_every_array_goes_through_a_mesh_without_symmetry(formulation, optional, tmp_path):
    problem = skew_problem()
    doc, arrays = made(*problem, formulation, optional=optional)
    target = tmp_path / "p.ladruno"
    results.write_result(target, *problem, doc, arrays)
    (back,) = results.read_results(target, *problem).values()
    same(back, doc, arrays)
    assert fork_accepts(target) == []


@pytest.mark.parametrize("stem, formulation", [("vm_uniaxial_tension.m0", f) for f in (CONTROL_ID, JUMP_ID)])
def test_without_a_footing_the_empty_arrays_come_back(stem, formulation, tmp_path):
    problem = problem_of(stem)
    assert problem[0]["footings"] == []
    doc, arrays = made(*problem, formulation, optional=(results.ARRAYS_OF[formulation][1][0], "interior_footing_velocity"))
    assert arrays["interior_footing_velocity"].shape == (0, 6)
    results.write_result(tmp_path / "p.ladruno", *problem, doc, arrays)
    (back,) = results.read_results(tmp_path / "p.ladruno", *problem).values()
    same(back, doc, arrays)
    with h5py.File(tmp_path / "p.ladruno", "r") as root:
        assert "FOOTING_VELOCITY" not in root[f"MODEL_STAGE[1]/{GROUP}"]


@pytest.mark.parametrize("status", sorted(contract.SOLVER_STATUS_NO_VALUE))
def test_a_result_without_a_value(status, tmp_path):
    problem = skew_problem()
    doc, arrays = made(*problem, LOWER_ID, status=status, wall_time_s=None)
    assert arrays == {} and doc["value"] is None
    target = tmp_path / "p.ladruno"
    results.write_result(target, *problem, doc, arrays)
    (back,) = results.read_results(target, *problem).values()
    same(back, doc, arrays)
    assert fork_accepts(target) == []
    with h5py.File(target, "r") as root:
        stage = root["MODEL_STAGE[1]"]
        assert all(len(stage["RESULTS"][name]) == 0 for name in stage["RESULTS"]) and not {"VALUE", "OBJECTIVE"} & set(stage[GROUP].attrs)
    (written,) = results.to_records(target, tmp_path)
    same(contract.load_document(written), doc, arrays)
    with np.load(tmp_path / doc["arrays"]) as npz:
        assert npz.files == []


def test_many_results_in_one_file_and_a_new_solve_replaces_its_own(tmp_path):
    problem, target = skew_problem(), tmp_path / "p.ladruno"
    records = [made(*problem, formulation, query, seed=i) for i, (query, formulation) in enumerate(
        (q, f) for q in ("q", "second query") for f in results.ARRAYS_OF)]
    records[4] = made(*problem, CONTROL_ID, "second query", status="time_limit")
    for record in records:
        results.write_result(target, *problem, *record)
    back = results.read_results(target, *problem)
    assert list(back) == [f"MODEL_STAGE[{i}]" for i in range(1, 7)]
    for stored, record in zip(back.values(), records):
        same(stored, *record)
    size = target.stat().st_size

    records[1] = made(*problem, CONTROL_ID, "q", seed=99)
    assert results.write_result(target, *problem, *records[1]) == "MODEL_STAGE[7]"
    back = results.read_results(target, *problem)
    assert list(back) == [f"MODEL_STAGE[{i}]" for i in (1, 3, 4, 5, 6, 7)]
    for name, record in zip(back, [records[i] for i in (0, 2, 3, 4, 5, 1)]):
        same(back[name], *record)
    assert abs(target.stat().st_size - size) < 0.02 * size  # the replaced stage left no hole
    assert fork_accepts(target) == [] and [p.name for p in tmp_path.iterdir()] == ["p.ladruno"]
    assert len({p.name for p in results.to_records(target, tmp_path)}) == 6


@pytest.mark.parametrize("status_before", sorted(contract.SOLVER_STATUS_WITH_VALUE))
@pytest.mark.parametrize("value", [1.0 / 3.0, 0.0])
def test_a_solve_without_a_value_never_removes_one_with_a_value(status_before, value, tmp_path):
    problem, target = skew_problem(), tmp_path / "p.ladruno"
    without = sorted(contract.SOLVER_STATUS_NO_VALUE)
    other, first = made(*problem, LOWER_ID, "second query"), made(*problem, LOWER_ID, status=without[0])
    results.write_result(target, *problem, *other)
    assert results.write_result(target, *problem, *first) == "MODEL_STAGE[2]"          # no earlier result
    for number, status in enumerate(without, 3):                                       # an earlier one without a value
        assert results.write_result(target, *problem, *made(*problem, LOWER_ID, status=status)) == f"MODEL_STAGE[{number}]"
    good = made(*problem, LOWER_ID, seed=5, status=status_before, value=value, objective=-value)
    kept = results.write_result(target, *problem, *good)
    before = target.read_bytes()
    for status in without:
        assert results.write_result(target, *problem, *made(*problem, LOWER_ID, status=status)) is None
        assert target.read_bytes() == before and [p.name for p in tmp_path.iterdir()] == ["p.ladruno"]
    # Another formulation or query of the same problem has no value to keep.
    failed = [made(*problem, CONTROL_ID, status="time_limit"), made(*problem, JUMP_ID, "second query", status="time_limit")]
    names = [results.write_result(target, *problem, *record) for record in failed]
    back = results.read_results(target, *problem)
    assert list(back) == ["MODEL_STAGE[1]", kept, *names]
    for stored, record in zip(back.values(), [other, good, *failed]):
        same(stored, *record)
    newer = made(*problem, LOWER_ID, seed=6, status=status_before, value=value, objective=-value)
    assert results.write_result(target, *problem, *newer) not in (None, kept)
    assert kept not in results.read_results(target, *problem) and fork_accepts(target) == []


def test_settings_keep_what_json_says(tmp_path):
    problem = skew_problem()
    for i, settings in enumerate([None, 3, "text", [], {}, {"b": [1, 1.0, None, False], "a": {"ü": 0.1, "": "\u0000"}, "big": 2**63},
                                  {"long": "x" * 100_000}]):
        doc, arrays = made(*problem, LOWER_ID, status="not_run")
        doc["solver"]["settings"] = settings
        doc["result_sha256"] = contract.document_hash(doc, arrays, "result_sha256")
        results.write_result(tmp_path / f"{i}.ladruno", *problem, doc, arrays)
        (back,) = results.read_results(tmp_path / f"{i}.ladruno").values()
        same(back, doc, arrays)


def test_the_fork_writer_encoding_reads_the_same(tmp_path):
    """Ladruno_Hdf5.h writes attributes as arrays of length 1 and fixed-length, null-terminated strings; h5py writes scalars."""
    problem, target = skew_problem(), tmp_path / "p.ladruno"
    record = made(*problem, JUMP_ID, optional=results.ARRAYS_OF[JUMP_ID][1])
    results.write_result(target, *problem, *record)
    with h5py.File(target, "r+") as root:
        nodes = [root]
        root.visititems(lambda _, item: nodes.append(item))
        for node in nodes:
            for name, value in list(node.attrs.items()):
                if isinstance(value, str):
                    raw = value.encode()
                    del node.attrs[name]
                    kind = h5py.h5t.C_S1.copy()
                    kind.set_size(len(raw))
                    kind.set_strpad(h5py.h5t.STR_NULLTERM)
                    attr = h5py.h5a.create(node.id, name.encode(), kind, h5py.h5s.create_simple((1,)))
                    attr.write(np.array([raw], dtype=f"S{len(raw)}"), mtype=kind)  # no room for a zero at the end, as in C++
                elif np.ndim(value) == 0:
                    node.attrs[name] = np.array([value])
    (back,) = results.read_results(target, *problem).values()
    same(back, *record)
    assert fork_accepts(target) == []


def test_a_scalar_and_an_empty_text_read_the_same(tmp_path):
    problem, target = skew_problem(), tmp_path / "p.ladruno"
    record = made(*problem, JUMP_ID)
    results.write_result(target, *problem, *record)
    with h5py.File(target, "r+") as root:
        nodes = []
        root["MODEL_STAGE[1]"].visititems(lambda _, item: nodes.append(item))
        for node in nodes:
            for name, value in list(node.attrs.items()):
                if np.shape(value) == (1,):
                    node.attrs[name] = value[0]
        assert np.shape(root[f"MODEL_STAGE[1]/{MODEL}"].attrs["ORDER"]) == ()
        assert "PRODUCER_VERSION" not in root[f"MODEL_STAGE[1]/{GROUP}"].attrs  # empty in the record
        root[f"MODEL_STAGE[1]/{GROUP}"].attrs["PRODUCER_VERSION"] = ""
        root["INFO/PROVENANCE/MODEL"] = h5py.ExternalLink("model.h5", "/")  # the consumer's group, not the page's business
    (back,) = results.read_results(target, *problem).values()
    same(back, *record)
    assert fork_accepts(target) == []


def test_the_zero_objective_of_a_lower_comes_back_as_minus_the_value(tmp_path):
    problem = skew_problem()
    doc, arrays = made(*problem, LOWER_ID)
    doc["value"] = doc["objective"] = 0.0
    doc["result_sha256"] = contract.document_hash(doc, arrays, "result_sha256")
    results.write_result(tmp_path / "p.ladruno", *problem, doc, arrays)
    (back,) = results.read_results(tmp_path / "p.ladruno", *problem).values()
    same(back, doc, arrays)
    assert np.signbit(back[0]["objective"]) and not np.signbit(back[0]["value"])


@pytest.mark.parametrize("stem", fixtures.STEMS)
def test_the_committed_files_hold_their_records(stem):
    """If this fails after a change of the minor version or of the layout: python tests/limit_result_fixtures.py"""
    path = fixtures.FOLDER / f"{stem}.ladruno"
    problem, records = fixtures.records(stem)
    back = results.read_results(path, *problem)
    assert len(back) == 3 and fork_accepts(path) == []
    for stored, record in zip(back.values(), records):
        same(stored, *record)
    with h5py.File(path, "r") as root:
        assert root["INFO"].attrs["FORMAT_MINOR_VERSION"] == [results.MINOR]


def test_the_committed_files_are_these_two_with_and_without_a_number():
    assert {path.name for path in fixtures.FOLDER.iterdir()} == {f"{stem}.ladruno" for stem in fixtures.STEMS}
    statuses = [[doc["solver_status"] for doc, _ in fixtures.records(stem)[1]] for stem in fixtures.STEMS]
    assert statuses == [["solved"] * 3, ["time_limit", "solved", "solved"]]


# --- node order ------------------------------------------------------------------------------------------------------

def test_the_file_uses_the_node_order_of_the_format(tmp_path):
    """P2 interpolation with the format's own shape functions finds the nodes, and the velocities, where the contract has them."""
    import ladruno_basis
    problem = skew_problem()
    doc, arrays = made(*problem, JUMP_ID)
    results.write_result(tmp_path / "p.ladruno", *problem, doc, arrays)
    with h5py.File(tmp_path / "p.ladruno", "r") as root:
        stage = root["MODEL_STAGE[1]"]
        nodes, rows = stage["MODEL/NODES/COORDINATES"][()], stage[f"{MODEL}/CONNECTIVITY"][()]
        field = stage[f"{JUMP}/DATA"][0].reshape(-1, 10, 3)
        names = stage[f"{JUMP}/COLUMN_MAP"].attrs["COMP_NAMES"].split(",")
    assert names[:4] == ["Vx_1", "Vy_1", "Vz_1", "Vx_2"] and names[-1] == "Vz_10"
    for bary in np.random.default_rng(2).dirichlet(np.ones(4), 5):
        mine = ladruno_basis.shape_functions("tet", 10, bary[:3])
        theirs = contract.p2_values(bary)
        tets = problem[1]["tets"]
        assert np.allclose(np.einsum("a,eac->ec", mine, nodes[rows[:, 1:] - 1]), np.einsum("a,eac->ec", theirs, problem[1]["nodes"][tets]))
        scale = np.abs(arrays["element_velocity"]).max()
        assert np.allclose(np.einsum("a,eac->ec", mine, field), np.einsum("a,eac->ec", theirs, arrays["element_velocity"]), atol=1e-12 * scale)


def test_a_writer_that_forgets_the_node_order_is_caught(tmp_path):
    """In CONNECTIVITY by the geometry, without the problem file; in the ten velocities by the hash of the record."""
    problem = skew_problem()
    for where, axis, code in ((f"{MODEL}/CONNECTIVITY", "tets", "limit_mesh"), (f"{JUMP}/DATA", "velocity", "hash_mismatch")):
        target = tmp_path / f"{axis}.ladruno"
        results.write_result(target, *problem, *made(*problem, JUMP_ID))
        with h5py.File(target, "r+") as root:
            data = root[f"MODEL_STAGE[1]/{where}"]
            values = data[()]
            if axis == "tets":
                values[:, 1:] = values[:, 1:][:, results.FILE_ORDER]
            else:
                values = values.reshape(1, -1, 10, 3)[:, :, results.FILE_ORDER].reshape(values.shape)
            data[...] = values
        assert fork_accepts(target) == []  # the format's own checks cannot see it
        assert results.validate(target)[0].startswith(code)


# --- writing ---------------------------------------------------------------------------------------------------------

def test_a_solve_that_dies_while_writing_leaves_the_earlier_results(tmp_path, monkeypatch):
    problem, target = skew_problem(), tmp_path / "p.ladruno"
    results.write_result(target, *problem, *made(*problem, LOWER_ID))
    before = target.read_bytes()
    monkeypatch.setattr(results, "_write_group", lambda *_: (_ for _ in ()).throw(RuntimeError("disk full")))
    with pytest.raises(RuntimeError, match="disk full"):
        results.write_result(target, *problem, *made(*problem, JUMP_ID))
    assert target.read_bytes() == before and [p.name for p in tmp_path.iterdir()] == ["p.ladruno"]


def test_a_finished_result_that_cannot_take_its_name_is_kept(tmp_path, monkeypatch):
    problem, target = skew_problem(), tmp_path / "p.ladruno"
    (tmp_path / "p.ladruno.partial").write_text("of somebody else")
    record = made(*problem, LOWER_ID)

    def refuse(*_):
        raise PermissionError("a viewer holds the file")
    monkeypatch.setattr(results.os, "replace", refuse)
    with pytest.raises(OSError, match="partial2"):
        results.write_result(target, *problem, *record)
    (back,) = results.read_results(tmp_path / "p.ladruno.partial2", *problem).values()
    same(back, *record)
    assert (tmp_path / "p.ladruno.partial").read_text() == "of somebody else"


def _foreign(name):
    def make(path):
        if name == "text":
            path.write_text("notes")
        elif name == "problem file":
            files.write_problem(path, *skew_problem())
        elif name == "recorder file":
            import make_synthetic
            make_synthetic.build(str(path))
        else:
            other = problem_of("vm_plate_shear.m0")
            results.write_result(path, *other, *made(*other, LOWER_ID))
            with h5py.File(path, "r+") as root:
                if name in OWN_BUT_NOT_TODAYS:
                    OWN_BUT_NOT_TODAYS[name](root)
    return make


def _linked(root):
    root.move("MODEL_STAGE[1]/MODEL/NODES", "INFO/PROVENANCE/NODES")
    root["MODEL_STAGE[1]/MODEL/NODES"] = h5py.SoftLink("/INFO/PROVENANCE/NODES")


#: Results of the same problem that this writer may not add to: it could not read the file afterwards, or would lose something.
OWN_BUT_NOT_TODAYS = {
    "newer fork": lambda root: root["INFO"].attrs.__setitem__("FORMAT_MINOR_VERSION", np.int32(results.MINOR + 1)),
    "another format": lambda root: root["INFO"].attrs.__setitem__("FORMAT_VERSION", np.int32(2)),
    "another generator": lambda root: root["INFO"].attrs.__setitem__("GENERATOR", "STKO"),
    "another layout": lambda root: root[f"MODEL_STAGE[1]/{GROUP}"].attrs.__setitem__("LAYOUT_VERSION", np.int32(2)),
    "a foreign group": lambda root: root.copy("MODEL_STAGE[1]", "NOTES"),
    "a link": _linked,
    "the last number": lambda root: root.move("MODEL_STAGE[1]", "MODEL_STAGE[999999999]"),
}


@pytest.mark.parametrize("name", ["text", "problem file", "recorder file", "another problem", *OWN_BUT_NOT_TODAYS])
def test_a_file_that_is_something_else_is_left_as_it_is(name, tmp_path):
    problem = problem_of("vm_plate_shear.m0") if name in OWN_BUT_NOT_TODAYS else skew_problem()
    target = tmp_path / "p.ladruno"
    _foreign(name)(target)
    before = target.read_bytes()
    with pytest.raises(ContractError) as error:
        results.write_result(target, *problem, *made(*problem, LOWER_ID))
    assert error.value.code == "limit_target"
    assert target.read_bytes() == before and [p.name for p in tmp_path.iterdir()] == ["p.ladruno"]


@pytest.mark.parametrize("change, code", [
    (lambda d: d["producer"].update(version=3), "h5_dtype"), (lambda d: d["solver"].update(name="a\0b"), "h5_dtype"),
    (lambda d: d.update(wall_time_s="12 s"), "h5_dtype"), (lambda d: d["solver"].update(settings={"a": "x\ud800"}), "h5_dtype"),
    (lambda d: d["solver"].update(version="v" * 60_001), "h5_shape"), (lambda d: d["solver"].update(version="é" * 30_001), "h5_shape"),
    (lambda d: d.update(arrays="a.npz"), "array_names"), (lambda d: d.update(arrays="../" + d["arrays"]), "array_names"),
    (lambda d: d.update(arrays=d["arrays"].replace("lower.p1d-vertex", "upper.p2c-vertex")), "array_names"),
    (lambda d: d.update(arrays=d["arrays"].replace(".q.", ".second query.")), "array_names"),
    (lambda d: d.update(arrays=d["arrays"].removeprefix("made.m0")), "array_names")],
    ids=["number", "zero byte", "time as text", "half a pair", "long", "long in bytes", "name", "folder", "formulation", "query", "no stem"])
def test_a_record_the_file_cannot_hold_is_refused_before_it_is_written(change, code, tmp_path):
    problem = skew_problem()
    doc, arrays = made(*problem, LOWER_ID)
    change(doc)
    if doc["solver"]["settings"] != {"a": "x\ud800"}:  # that one has no hash
        doc["result_sha256"] = contract.document_hash(doc, arrays, "result_sha256")
    with pytest.raises(ContractError) as error:
        results.write_result(tmp_path / "p.ladruno", *problem, doc, arrays)
    assert error.value.code == code and not any(tmp_path.iterdir())


def test_an_interior_value_is_a_number(tmp_path):
    problem = skew_problem()
    doc, arrays = made(*problem, LOWER_ID, optional=("interior_sigma",))
    doc["interior_value"] = "0.1"
    doc["result_sha256"] = contract.document_hash(doc, arrays, "result_sha256")
    with pytest.raises(ContractError) as error:
        results.write_result(tmp_path / "p.ladruno", *problem, doc, arrays)
    assert error.value.code == "h5_dtype" and not any(tmp_path.iterdir())


@pytest.mark.parametrize("keys, query, code", [
    ({"ids": ["V/H=1", "b"]}, "V/H=1", "array_names"), ({"ids": ["a\0b", "b"]}, "a\0b", "h5_dtype"), ({"ids": ["x" * 60_001, "b"]}, "x" * 60_001, "h5_shape"),
    ({"name": None}, "q", "h5_dtype"), ({"name": "a\0b"}, "q", "h5_dtype"), ({"units": {"length": 1, "force": "N"}}, "q", "h5_dtype")],
    ids=["slash", "zero byte", "long", "no name", "zero byte in the name", "unit"])
def test_a_problem_whose_texts_do_not_fit_is_refused_before_the_solve(keys, query, code, tmp_path):
    """The contract accepts all of them, so the engine has to look."""
    problem = renamed(**keys)
    with pytest.raises(ContractError) as error:
        results.before_solving(tmp_path / "p.ladruno", problem[0], query, LOWER_ID, f"made.m0.{query}.{LOWER_ID}.result.npz")
    assert error.value.code == code
    with pytest.raises(ContractError) as error:
        results.write_result(tmp_path / "p.ladruno", *problem, *made(*problem, LOWER_ID, query))
    assert error.value.code == code and not any(tmp_path.iterdir())


def test_a_second_result_may_not_take_the_name_of_the_first(tmp_path):
    """Ids that differ in the case of a letter give names that are one file on Windows."""
    problem, target = renamed(ids=["q", "Q"]), tmp_path / "p.ladruno"
    first = made(*problem, LOWER_ID, "q")
    results.write_result(target, *problem, *first)
    before = target.read_bytes()
    with pytest.raises(ContractError) as error:
        results.write_result(target, *problem, *made(*problem, LOWER_ID, "Q"))
    assert error.value.code == "array_names" and target.read_bytes() == before and len(list(tmp_path.iterdir())) == 1
    results.write_result(target, *problem, *first)  # a result may always replace itself
    assert list(results.read_results(target, *problem)) == ["MODEL_STAGE[2]"]


def test_the_case_rule_is_for_a_to_z_and_the_converter_guards_the_rest(tmp_path):
    problem, target = renamed(ids=["é", "É"]), tmp_path / "p.ladruno"
    for query in "éÉ":
        results.write_result(target, *problem, *made(*problem, LOWER_ID, query))
    assert len(results.read_results(target, *problem)) == 2
    with pytest.raises(ContractError) as error:
        results.to_records(target, tmp_path, *problem)
    assert error.value.code == "array_names" and [p.name for p in tmp_path.iterdir()] == ["p.ladruno"]


# --- refusals --------------------------------------------------------------------------------------------------------

def _set(where, name, value):
    return lambda stage: stage[where].attrs.__setitem__(name, value)


def _drop(where, name=None):
    def edit(stage):
        if name:
            del stage[where].attrs[name]
        else:
            del stage[where]
    return edit


def _put(where, change, **options):
    def edit(stage):
        data = change(stage[where][()])
        del stage[where]
        stage.create_dataset(where, data=data, **options)
    return edit


def _one(index, value):
    def change(data):
        data = data.copy()
        data[index] = value
        return data
    return change


def _half_written(stage):
    shape = stage[f"{STRESS}/DATA"].shape
    del stage[f"{STRESS}/DATA"]
    stage.create_dataset(f"{STRESS}/DATA", shape, "<f8", chunks=(1, 1, shape[2]))[0, 0] = 1.0


def _settings(text):
    return lambda stage: (_drop(f"{GROUP}/SOLVER_SETTINGS")(stage), stage.create_dataset(f"{GROUP}/SOLVER_SETTINGS", data=[text]))


def _twice(stage):
    stage.parent.copy(stage, "MODEL_STAGE[9]")


def _a_stage_of_another_problem(stage):
    other = problem_of("vm_plate_shear.m0")
    path = Path(stage.file.filename).with_name("other.ladruno")
    results.write_result(path, *other, *made(*other, CONTROL_ID))
    with h5py.File(path, "r") as root:
        root.copy("MODEL_STAGE[1]", stage.parent, "MODEL_STAGE[9]")
    path.unlink()


def _same_record_name(stage):
    """A second result of its own, of a query whose id is that of the first one in capitals."""
    _twice(stage)
    other = stage.parent["MODEL_STAGE[9]"]
    other.attrs["LIMIT_QUERY_ID"] = "Q"
    doc, arrays, _, _ = results._read_stage(stage)
    doc = {**doc, "query_id": "Q", "arrays": doc["arrays"].replace(".q.", ".Q.")}
    other[GROUP].attrs["RECORD_ARRAYS"] = doc["arrays"]
    other[GROUP].attrs["RESULT_SHA256"] = contract.document_hash(doc, arrays, "result_sha256")


def _settings_stored(**options):
    def edit(stage):
        data = np.array([stage[f"{GROUP}/SOLVER_SETTINGS"][0]])
        del stage[f"{GROUP}/SOLVER_SETTINGS"]
        stage.create_dataset(f"{GROUP}/SOLVER_SETTINGS", data=data, **options)
    return edit


def _settings_outside(text):
    """The settings in a file of their own: external storage for a text of fixed length."""
    def edit(stage):
        raw = Path(stage.file.filename).with_name("settings.bin")
        del stage[f"{GROUP}/SOLVER_SETTINGS"]
        stage.create_dataset(f"{GROUP}/SOLVER_SETTINGS", data=np.array([text]), external=[(str(raw), 0, h5py.h5f.UNLIMITED)])
        raw.unlink(missing_ok=True)
    return edit


def _soft(stage):
    stage.file["INFO"].create_group("PROVENANCE/SHARED")
    stage.move("MODEL/NODES", "/INFO/PROVENANCE/SHARED/NODES")
    stage["MODEL/NODES"] = h5py.SoftLink("/INFO/PROVENANCE/SHARED/NODES")


def _into_another_file(stage):
    del stage["RESULTS/ON_ELEMENTS/material.stress"]
    stage["RESULTS/ON_ELEMENTS/material.stress"] = h5py.ExternalLink("other.h5", "/x")


def _renumber(stage):
    """The vertices of every element in another order, which is as good a mesh, but not the one of the fields."""
    turn = [1, 2, 0, 3]
    edge = {frozenset(pair): at for at, pair in enumerate(results.FILE_EDGES, start=4)}
    order = turn + [edge[frozenset((turn[a], turn[b]))] for a, b in results.FILE_EDGES]
    rows = stage[f"{MODEL}/CONNECTIVITY"]
    rows[...] = np.column_stack([rows[:, 0], rows[:, 1:][:, order]])
    del stage[f"{MODEL}/GLOBAL_GP_COORDS"]


def _scale(stage):
    for where in ("MODEL/NODES/COORDINATES", f"{MODEL}/GLOBAL_GP_COORDS"):
        stage[where][...] = 2.0 * stage[where][()]


MALFORMED = {
    "h5_format": [_set("/INFO", "GENERATOR", "STKO")],
    "h5_version": [_set("/INFO", "FORMAT_VERSION", np.int32(2)), _set("/INFO", "FORMAT_MINOR_VERSION", np.int32(5)),
                   _set(GROUP, "LAYOUT_VERSION", np.int32(2))],
    "h5_missing": [_drop("/INFO"), _drop(GROUP), _drop(GROUP, "RESULT_SHA256"), _drop(GROUP, "VALUE"), _drop(STRESS), _drop(".", "LIMIT_BOUND"),
                   _drop(f"{GROUP}/RESULTANT"), _drop(f"{GROUP}/INTERIOR_SIGMA"), _drop(GROUP, "INTERIOR_VALUE"), _drop("RESULTS/ON_DOMAIN"),
                   _drop(f"{MODEL}/QUADRATURE"), _drop(f"{GROUP}/SOLVER_SETTINGS"), lambda stage: stage.parent.__delitem__("MODEL_STAGE[1]"),
                   _set(GROUP, "RECORD_ARRAYS", "")],
    "h5_unknown": [_set(GROUP, "OBJECTIVE", 1.0), _set(".", "EMPTY_PARTITION", np.int32(1)), lambda stage: stage.parent.create_group("EXTRA"),
                   lambda stage: stage["RESULTS/ON_DOMAIN"].create_group("limitAnalysis"), lambda stage: stage.create_group("RESULTS/ON_NODES/VELOCITY"),
                   lambda stage: stage[GROUP].create_dataset("APEX_ZERO", data=np.zeros((1, 2), "<i8")),
                   lambda stage: stage.move(MODEL, "MODEL/ELEMENTS/256-TenNodeTetrahedron[0:0]"), _set(f"{STRESS}/DATA", "UNIT", "kPa"),
                   lambda stage: stage.parent.move("MODEL_STAGE[1]", "MODEL_STAGE[01]"), _set(f"{GROUP}/SOLVER_SETTINGS", "FORMAT", "json"),
                   _set("/", "CERTIFIED", 1.0),
                   lambda stage: stage.parent.move("MODEL_STAGE[1]", "MODEL_STAGE[1000000000]")],
    "h5_dtype": [_put(f"{STRESS}/DATA", lambda a: a.astype("<f4")), _put(f"{MODEL}/CONNECTIVITY", lambda a: a.astype("<i8")),
                 _set(GROUP, "VALUE", np.float32(1)), _set(GROUP, "N_FOOTINGS", np.int64(2)), _set(".", "LIMIT_BOUND", np.int32(1)),
                 _put(f"{GROUP}/SOLVER_SETTINGS", lambda _: np.zeros(4, "u1")), _settings(b'{"a": "\xff"}'),
                 _put(f"{GROUP}/SOLVER_SETTINGS", lambda _: np.array([b'"a\0b"']))],
    "h5_shape": [_put(f"{STRESS}/DATA", lambda a: a.reshape(1, -1, 4, 6)), _put(f"{GROUP}/RESULTANT", lambda a: a[:1]),
                 _put("MODEL/NODES/COORDINATES", lambda a: a[:, :2]), _put(f"{STRESS}/STEP", lambda a: np.zeros(2, a.dtype)),
                 _put(f"{GROUP}/INTERIOR_SIGMA", lambda a: a.reshape(-1, 24)), _put(f"{STRESS}/COLUMN_MAP/LEVELS", lambda a: a[:, 0]),
                 _put("MODEL/NODES/COORDINATES", lambda a: a[:0]), _set(GROUP, "PROBLEM_NAME", "x" * 60_001),
                 _put(f"{GROUP}/SOLVER_SETTINGS", lambda a: np.array([a[0], a[0]]))],
    "h5_storage": [_put(f"{STRESS}/DATA", lambda a: a, scaleoffset=3), _half_written, _settings_outside(b"{}"),
                   _settings_stored(chunks=(1,), compression="lzf"),
                   lambda stage: (_drop(f"{GROUP}/SOLVER_SETTINGS")(stage), stage.create_dataset(f"{GROUP}/SOLVER_SETTINGS", (1,), h5py.string_dtype())),
                   _soft, _into_another_file],
    "limit_nonfinite": [_put(f"{STRESS}/DATA", _one((0, 0, 0), np.nan)), _put(f"{GROUP}/RESULTANT", _one((0, 0), np.inf)), _set(GROUP, "VALUE", np.nan)],
    "limit_stage": [_set(".", "KIND", "transient"), _set(".", "STEP", np.int32(1)), _set(".", "TIME", 1.0), _set("/INFO", "PARTITIONED", np.int32(1)),
                    _set("/INFO", "SPATIAL_DIM", np.int32(2)), _set("/INFO", "STORED_PRECISION", "f32")],
    "limit_problem": [_a_stage_of_another_problem, _set(GROUP, "PROBLEM_NAME", "another name"), _set(GROUP, "UNITS_FORCE", "N"),
                      _set(GROUP, "QUERY_FORM", "support")],
    "limit_duplicate": [_twice],
    "limit_mesh": [_put("MODEL/NODES/ID", lambda a: a[::-1]), _put(f"{MODEL}/CONNECTIVITY", lambda a: a[::-1]),
                   _put(f"{MODEL}/CONNECTIVITY", _one((0, 1), 10**6)), _put("MODEL/NODES/COORDINATES", _one((-1, 0), 9.0)),
                   _put("MODEL/NODES/COORDINATES", lambda a: 2.0 * a), _scale, _renumber,
                   _put(f"{MODEL}/CONNECTIVITY", lambda a: a + np.eye(1, 11, dtype=a.dtype)), _put(f"{MODEL}/QUADRATURE/GP_PARAM", lambda a: a[::-1]),
                   _put(f"{MODEL}/GLOBAL_GP_COORDS", _one((0, 0), 9.0)), _set(MODEL, "FAMILY", "bernstein"), _set(MODEL, "NUM_CTRL", np.int32(4))],
    "limit_bucket": [_set(f"{STRESS}/COLUMN_MAP", "COMP_NAMES", "\n".join(["sigma11,sigma22,sigma33,sigma12,sigma23,sigma31"] * 4)),
                     _put(f"{STRESS}/COLUMN_MAP/GAUSS_ID", lambda a: a[::-1]), _put(f"{STRESS}/ID", lambda a: a + 100),
                     _put(f"{STRESS}/TIME", lambda a: a + 1.0), _set(STRESS, "NUM_COLUMNS", np.int32(6)), _set(STRESS, "DISPLAY_NAME", "Certified stress")],
    "limit_status": [_set(GROUP, "SOLVER_STATUS", "optimal"), _set(GROUP, "SOLVER_STATUS", "time_limit")],
    "limit_settings": [_settings("{"), _settings('{"a": 1, "a": 2}'), _settings('{"a": NaN}'), _settings('{"a": 1e999}'), _settings('"\\ud800"')],
    "array_names": [_set(GROUP, "RECORD_ARRAYS", f"../a.q.{LOWER_ID}.result.npz"), _set(GROUP, "RECORD_ARRAYS", "a.npz"), _same_record_name,
                    _set(GROUP, "RECORD_ARRAYS", f"made.m0.q.{JUMP_ID}.result.npz"), _set(GROUP, "RECORD_ARRAYS", f"made.m0.Q.{LOWER_ID}.result.npz")],
    "hash_mismatch": [_set(GROUP, "WALL_TIME_S", 12.345), _put(f"{GROUP}/RESULTANT", _one((0, 0), 1.0)), _put(f"{STRESS}/DATA", lambda a: a * 2),
                      _set(GROUP, "RESULT_SHA256", "0" * 64), _set(GROUP, "PROBLEM_SHA256", "not a hash")],
    "limit_target": [],  # a writer's refusal: test_a_file_that_is_something_else_is_left_as_it_is
}


@pytest.fixture(scope="module")
def whole_file(tmp_path_factory):
    """One Lower result with every optional array."""
    problem = skew_problem()
    path = tmp_path_factory.mktemp("limit") / "p.ladruno"
    results.write_result(path, *problem, *made(*problem, LOWER_ID, optional=results.ARRAYS_OF[LOWER_ID][1]))
    return path.read_bytes()


@pytest.mark.parametrize("code, edit", [(code, edit) for code, edits in MALFORMED.items() for edit in edits])
def test_a_malformed_file_is_refused_by_its_code(code, edit, whole_file, tmp_path):
    path = tmp_path / "p.ladruno"
    path.write_bytes(whole_file)
    with h5py.File(path, "r+") as root:
        edit(root["MODEL_STAGE[1]"])
    with pytest.raises(ContractError) as error:
        results.read_results(path, *skew_problem())
    assert error.value.code == code, str(error.value)
    with pytest.raises(ContractError):
        results.to_records(path, tmp_path, *skew_problem())
    assert [p.name for p in tmp_path.iterdir()] == ["p.ladruno"]


@pytest.mark.parametrize("edit, code", [
    (_drop(f"{GROUP}/INTERIOR_FOOTING_VELOCITY"), "h5_missing"), (_drop(f"{GROUP}/INTERIOR_ELEMENT_VELOCITY"), "h5_missing"),
    (_drop(f"{GROUP}/APEX_ZERO"), "h5_missing"), (_put(f"{GROUP}/APEX_ZERO_DUAL", lambda a: a[:2]), "h5_shape"),
    (_put(f"{GROUP}/APEX_ZERO", lambda a: a.astype("<i4")), "h5_dtype"), (_drop(GROUP, "OBJECTIVE"), "h5_missing"),
    (_set(GROUP, "INTERIOR_VALUE", 1.0), "h5_unknown"), (_drop("RESULTS/ON_ELEMENTS/strainRate"), "hash_mismatch"),
    (lambda stage: (_set(".", "LIMIT_FORMULATION", CONTROL_ID)(stage), _set(GROUP, "RECORD_ARRAYS", f"made.m0.q.{CONTROL_ID}.result.npz")(stage)),
     "h5_unknown"), (_set(".", "LIMIT_FORMULATION", "upper.p9.v0"), "formulation_not_admitted"),
    (_set(".", "LIMIT_BOUND", "lower"), "formulation_unknown"), (_set(".", "LIMIT_BOUND", "both"), "bound"),
    (_set(GROUP, "QUERY_FORM", "push"), "query_form"), (_set(GROUP, "RECORD_VERSION", np.int32(1)), "format_version")])
def test_an_upper_result_with_a_part_missing_is_refused(edit, code, tmp_path):
    problem, path = skew_problem(), tmp_path / "p.ladruno"
    results.write_result(path, *problem, *made(*problem, JUMP_ID, optional=results.ARRAYS_OF[JUMP_ID][1]))
    with h5py.File(path, "r+") as root:
        edit(root["MODEL_STAGE[1]"])
    assert results.validate(path)[0].split(":")[0] == code


def _read_after(edit, tmp_path, problem, *record):
    path = tmp_path / "p.ladruno"
    results.write_result(path, *problem, *record)
    with h5py.File(path, "r+") as root:
        edit(root["MODEL_STAGE[1]"])
    return path


@pytest.mark.parametrize("edit", [_scale, _renumber, lambda stage: stage["MODEL/NODES/COORDINATES"].__setitem__((-1, 0), np.nextafter(
    stage["MODEL/NODES/COORDINATES"][-1, 0], 9.0)), _set(GROUP, "PROBLEM_NAME", "x")], ids=["scaled", "renumbered", "one bit", "name"])
def test_only_the_problem_file_protects_the_mesh_and_the_display_copies(edit, tmp_path):
    """No hash of the file covers them: without the problem such a file is accepted."""
    problem = skew_problem()
    path = _read_after(lambda stage: (edit(stage), stage[MODEL].pop("GLOBAL_GP_COORDS", None)), tmp_path, problem, *made(*problem, LOWER_ID))
    assert results.validate(path) == [] and results.validate(path, *problem)[0].split(":")[0] in ("limit_mesh", "limit_problem")


def _hashed(name, value):
    """A wrong text that the producer also hashed, so only the rule itself can see it."""
    def edit(stage):
        doc, arrays, _, _ = results._read_stage(stage)
        stage[GROUP].attrs[name.upper()] = value
        stage[GROUP].attrs["RESULT_SHA256"] = contract.document_hash({**doc, name: value}, arrays, "result_sha256")
    return edit


@pytest.mark.parametrize("edit, code, status", [
    (_a_stage_of_another_problem, "limit_problem", "solved"), (_hashed("problem_sha256", "not a hash"), "hash_mismatch", "solved"),
    (lambda stage: _set(GROUP, "RESULT_SHA256", stage[GROUP].attrs["RESULT_SHA256"].upper())(stage), "hash_mismatch", "solved"),
    (_hashed("solver_status", "optimal"), "limit_status", "not_run"), (_set(GROUP, "N_FOOTINGS", np.int32(-1)), "h5_shape", "not_run")],
    ids=["two problems", "no hash", "capitals", "status", "footings"])
def test_a_fault_is_found_without_the_problem_file(edit, code, status, tmp_path):
    problem = skew_problem()
    path = _read_after(edit, tmp_path, problem, *made(*problem, LOWER_ID, status=status))
    assert results.validate(path)[0].split(":")[0] == code


def test_a_table_of_footings_without_a_footing_is_refused(tmp_path):
    problem = problem_of("vm_uniaxial_tension.m0")
    path = _read_after(lambda stage: stage[GROUP].create_dataset("RESULTANT", data=np.zeros((1, 6))), tmp_path, problem, *made(*problem, LOWER_ID))
    assert results.validate(path)[0].startswith("h5_unknown")


def test_the_contract_speaks_when_the_problem_is_given(tmp_path):
    """Two rows of Z in the wrong order, hashed as they are: only the contract, with the problem, knows that rule."""
    problem, path = skew_problem(), tmp_path / "p.ladruno"
    doc, arrays = made(*problem, JUMP_ID, optional=("apex_zero",))
    results.write_result(path, *problem, doc, arrays)
    arrays["apex_zero"] = arrays["apex_zero"][::-1]
    with h5py.File(path, "r+") as root:
        group = root[f"MODEL_STAGE[1]/{GROUP}"]
        group["APEX_ZERO"][...] = arrays["apex_zero"]
        group.attrs["RESULT_SHA256"] = contract.document_hash(doc, arrays, "result_sha256")
    assert results.validate(path) == [] and results.validate(path, *problem)[0].startswith("apex_zero_invalid")
    other = problem_of("vm_plate_shear.m0")
    assert results.validate(path, *other)[0].startswith("limit_problem")


def test_the_forks_own_validator_sees_what_it_used_to_pass(whole_file, tmp_path):
    """Its arm needs no contract: the marks, the minor, what is never absent, a value with its status, and no lost bit."""
    for i, (edit, code) in enumerate([
            (_drop(".", "LIMIT_BOUND"), "limit_stage"), (_drop(GROUP), "limit_stage"), (_set("/INFO", "FORMAT_MINOR_VERSION", np.int32(5)), "h5_version"),
            (_put(f"{STRESS}/DATA", lambda a: a.astype("<f4")), "h5_dtype"), (_put(f"{STRESS}/DATA", lambda a: a, scaleoffset=3), "h5_storage"),
            (_put(f"{STRESS}/DATA", _one((0, 0, 0), np.nan)), "limit_nonfinite"), (_set(GROUP, "VALUE", np.nan), "limit_nonfinite"),
            (_set(GROUP, "VALUE", np.float32(1)), "h5_dtype"), (_put(f"{GROUP}/RESULTANT", lambda a: a.astype("<f4")), "h5_dtype"),
            (_put(f"{GROUP}/RESULTANT", _one((0, 0), np.inf)), "limit_nonfinite"), (_drop(GROUP, "VALUE"), "h5_missing"),
            (_set(GROUP, "SOLVER_STATUS", "time_limit"), "limit_status"), (_drop(f"{GROUP}/SOLVER_SETTINGS"), "h5_missing"),
            *[(_drop(GROUP, name), "h5_missing") for name in ladruno_format.LIMIT_GROUP_ATTRS]]):
        path = tmp_path / f"{i}.ladruno"
        path.write_bytes(whole_file)
        assert ladruno_format.validate(str(path)) == []
        with h5py.File(path, "r+") as root:
            edit(root["MODEL_STAGE[1]"])
        assert [line.split(":")[0] for line in ladruno_format.validate(str(path))] == [code]


def test_the_forks_own_validator_has_the_names_of_the_page():
    never = {name for name, _, meaning in re.findall(r"^\| `([A-Z_0-9]+)` \| ([^|]*) \|(.*)\| never \|$", LAYOUT.read_text(encoding="utf-8"), flags=re.M)}
    assert never == set(ladruno_format.LIMIT_GROUP_ATTRS) and results.GROUP_NUMBERS == set(ladruno_format.LIMIT_GROUP_REALS)
    assert contract.SOLVER_STATUS_WITH_VALUE == set(ladruno_format.LIMIT_STATUS_WITH_VALUE)


# --- the page and the command line -----------------------------------------------------------------------------------

def _rows(text):
    return set(re.findall(r"^\| `([^`]+)` \|", text, flags=re.M))


def test_every_code_of_the_page_has_a_case():
    section = LAYOUT.read_text(encoding="utf-8").split("\n## 7. ")[1].split("\n## 8. ")[0]
    assert _rows(section) == set(MALFORMED)
    assert [code for code, cases in MALFORMED.items() if not cases] == ["limit_target"]


def test_every_name_of_the_page_is_written_and_no_other(tmp_path):
    problem, target = skew_problem(), tmp_path / "p.ladruno"
    for formulation, (_, optional) in results.ARRAYS_OF.items():
        doc, arrays = made(*problem, formulation, optional=optional)
        doc["producer"]["version"] = "1"
        doc["result_sha256"] = contract.document_hash(doc, arrays, "result_sha256")
        results.write_result(target, *problem, doc, arrays)
    written = set()
    with h5py.File(target, "r") as root:
        items = []
        root.visititems(lambda _, item: items.append(item))
        for item in items:
            written |= set(item.attrs)
            last = item.name.rsplit("/", 1)[1]
            if isinstance(item, h5py.Dataset) or item.name.split("/")[-2] in ("ON_NODES", "ON_ELEMENTS"):
                written.add(last)
    text = LAYOUT.read_text(encoding="utf-8").split("\n## 2. ")[1].split("\n## 7. ")[0]
    page = {name for name in _rows(text)}
    absent = {"UNITS_LENGTH"}  # empty in this problem; an empty text is left out
    assert page - written == absent and written - page == set()


def test_the_page_says_the_columns_and_texts_of_every_bucket():
    text = LAYOUT.read_text(encoding="utf-8")
    for place, points, components, _, display, dimension, description, _ in results.BUCKETS.values():
        for item in (place.split("/")[1], components if points != 1 else "Vx_1,Vy_1,Vz_1,Vx_2", display, description):
            assert f"`{item}" in text, item
    assert results.ELEMENT_GROUP in text and results.ELEMENT_BUCKET in text


def test_no_word_of_the_file_promises_a_bound():
    """A value is an estimate until a checker certifies it: what a viewer shows says candidate."""
    for _, _, _, _, display, _, description, _ in results.BUCKETS.values():
        assert "(candidate)" in display and "not certified" in description
        assert "bound" not in (display + description).lower()


def test_the_command_line(tmp_path, capsys):
    path = next(p for p in STORED if "lower" in p.name)
    problem = problem_of(path.name.split(".q.")[0])
    record = contract.load_document(path)
    results.write_result(tmp_path / "p.ladruno", *problem, *record)
    files.write_problem(tmp_path / "p.la.h5", *problem)
    results.main(["check", str(tmp_path / "p.ladruno"), "--problem", str(tmp_path / "p.la.h5")])
    shown = capsys.readouterr().out
    assert f"estimate {record[0]['value']!r}" in shown and "not compared" not in shown
    (tmp_path / "out").mkdir()
    results.main(["to-record", str(tmp_path / "p.ladruno"), str(tmp_path / "out")])
    assert "not compared" in capsys.readouterr().out
    same(contract.load_document(tmp_path / "out" / path.name), *record)
