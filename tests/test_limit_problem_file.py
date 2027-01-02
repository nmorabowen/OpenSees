"""The engine's two HDF5 files (``Ladruno_implementation/237f_limit_files.md``): round trips and refusals. No OpenSees."""

import copy
import json
import re
from pathlib import Path

import h5py
import numpy as np
import pytest

import ladruno_limit_bad_files as bad_files
import limit_problem_file as files
import test_limit_contract as contract
from test_limit_contract import ContractError

pytestmark = pytest.mark.zone_a

LAYOUT = Path(__file__).resolve().parents[1] / "Ladruno_implementation" / "237f_limit_files.md"
CASES = [case for case in contract.parse_cases().values() if case["status"] == "active" and case["boundaries"]]
STORED = sorted(contract.DATA.glob("*.problem.json"))


def same_arrays(left, right):
    assert set(left) == set(right)
    for name in left:
        assert left[name].dtype == right[name].dtype and np.array_equal(left[name], right[name]), name


def halfspace_problem():
    """A ground plane, truncation sets in their own order, a second region without a name, a negative zero."""
    doc, arrays = contract.load_document(contract.DATA / "vm_ground_patch_halfspace.m0.problem.json")
    fixed = [item["name"] for item in doc["boundary_sets"] if item["kind"] == "fixed"]
    doc["domain"] = {"target": "halfspace", "truncation_sets": fixed[::-1], "ground": {"axis": "z", "coordinate": -0.0},
                     "symmetry_sets": [item["name"] for item in doc["boundary_sets"] if item["kind"] == "symmetry"],
                     "exterior_load_free": False}
    doc["regions"].append({"name": "", "criterion": "drucker_prager", "k": 0.0, "alpha": 0.1, "b0": [0.0, 0.0, -2.0],
                           "b1": [0.0, 0.0, 0.0]})
    arrays["element_region"][0] = 1
    doc["problem_sha256"] = contract.document_hash(doc, arrays, "problem_sha256")
    return doc, arrays


@pytest.mark.parametrize("case", CASES, ids=lambda item: item["name"])
def test_a_case_keeps_its_hash_through_the_file(case, tmp_path):
    doc, arrays = contract.case_problem_cached(case, 0)
    files.write_problem(tmp_path / "p.la.h5", doc, arrays)
    back, back_arrays = files.read_problem(tmp_path / "p.la.h5")  # its validation recomputes the hash
    assert back == doc
    same_arrays(back_arrays, arrays)


@pytest.mark.parametrize("path", STORED, ids=lambda item: item.name)
def test_a_stored_record_keeps_its_hash_through_the_file(path, tmp_path):
    doc, arrays = contract.load_document(path)
    files.write_problem(tmp_path / "p.la.h5", doc, arrays)
    back, back_arrays = files.read_problem(tmp_path / "p.la.h5")
    assert back == doc
    same_arrays(back_arrays, arrays)


def test_forms_no_case_uses(tmp_path):
    doc, arrays = halfspace_problem()
    files.write_problem(tmp_path / "p.la.h5", doc, arrays)
    back, _ = files.read_problem(tmp_path / "p.la.h5")
    assert back == doc

    case = next(item for item in CASES if item["footings"] and item["restrained"])
    doc, arrays = copy.deepcopy(contract.build_case_problem(case))
    for region in doc["regions"]:
        region["b1"] = [0.0, 0.0, 0.0]
    arrays["t1"][:] = 0.0
    used = {tuple(pair) for pair in doc["queries"][0]["restrained"]}
    first, second = [c for c in range(6) if (0, c) not in used][:2]
    direction = [[0.0] * 6 for _ in doc["footings"]]
    direction[0][first] = -1.0
    restrained = doc["queries"][0]["restrained"]
    doc["queries"] = [
        {"id": "fix", "form": "fixed_components", "restrained": restrained, "fixed": [[0, second, 0.25]],
         "direction": direction},
        {"id": "none", "form": "fixed_components", "restrained": [], "fixed": [], "direction": direction},
        {"id": "sup", "form": "support", "restrained": restrained, "direction": direction},
    ]
    doc["problem_sha256"] = contract.document_hash(doc, arrays, "problem_sha256")
    files.write_problem(tmp_path / "q.la.h5", doc, arrays)
    back, _ = files.read_problem(tmp_path / "q.la.h5")
    assert back == doc


def test_the_fork_writer_encoding_reads_the_same(tmp_path):
    """Ladruno_Hdf5.h writes attributes as arrays of length 1 and fixed-length strings; h5py writes scalars."""
    doc, arrays = contract.case_problem_cached(CASES[0], 0)
    path = tmp_path / "p.la.h5"
    files.write_problem(path, doc, arrays)
    with h5py.File(path, "r+") as root:
        nodes = [root]
        root.visititems(lambda _, item: nodes.append(item))
        for node in nodes:
            for name, value in list(node.attrs.items()):
                if isinstance(value, str):
                    node.attrs[name] = np.array([value.encode()])
                elif np.ndim(value) == 0:
                    node.attrs[name] = np.array([value])
    assert files.read_problem(path)[0] == doc


def _set(where, name, value):
    def edit(root):
        root[where].attrs[name] = value
    return edit


def _replace(where, change):
    def edit(root):
        data = change(root[where][()])
        del root[where]
        root.create_dataset(where, data=data)
    return edit


def _delete(where, attribute=None):
    def edit(root):
        if attribute:
            del root[where].attrs[attribute]
        else:
            del root[where]
    return edit


MALFORMED = {
    "h5_format": [_set("/", "FORMAT", "ladruno-particles")],
    "h5_version": [_set("/", "FORMAT_VERSION", np.int32(2))],
    "h5_missing": [_delete("/", "PROBLEM_SHA256"), _delete("/MESH/TETS"), _delete("/LOADS"), _delete("/REGIONS/0", "K")],
    "h5_unknown": [_set("/", "COMMENT", "x"), _set("/REGIONS/0", "COHESION", 1.0),
                   lambda root: root.create_dataset("/MESH/EXTRA", data=[1.0]), lambda root: root.create_group("/RESULTS")],
    "h5_dtype": [_replace("/MESH/NODES", lambda a: a.astype("<f4")), _replace("/MESH/TETS", lambda a: a.astype("<i4")),
                 _replace("/MESH/NODES", lambda a: a.astype(">f8")), _set("/", "FORMAT_VERSION", np.int64(1)),
                 _set("/", "LENGTH_SCALE", np.float32(1.0)), _set("/", "NAME", 3)],
    "h5_shape": [_replace("/MESH/NODES", lambda a: a[:, :2]), _replace("/LOADS/T0", lambda a: a[1:]),
                 _replace("/MESH/ELEMENT_REGION", lambda a: a[:0]), _set("/REGIONS/0", "B0", np.zeros(2)),
                 _set("/", "LENGTH_SCALE", np.ones(2))],
    "h5_index": [lambda root: root.move("/REGIONS/0", "/REGIONS/1"), lambda root: root.move("/REGIONS/0", "/REGIONS/00"),
                 lambda root: root["/DOMAIN"].create_dataset("TRUNCATION_SETS", data=np.array([99], dtype="<i8"))],
    "h5_storage": [lambda root: (root.move("/LOADS/T0", "/LOADS/old"), root.create_dataset("/LOADS/T0", data=root["/LOADS/old"][()], compression="gzip"),
                                 root.__delitem__("/LOADS/old")),
                   lambda root: (root.__delitem__("/LOADS/T0"), root.create_dataset("/LOADS/T0", root["/LOADS/T1"].shape, "<f8"))],
    "hash_mismatch": [_set("/", "NAME", "another name"), _set("/", "PROBLEM_SHA256", "0" * 64)],
}


@pytest.mark.parametrize("code, edit", [(code, edit) for code, edits in MALFORMED.items() for edit in edits])
def test_a_malformed_file_is_refused_by_its_code(code, edit, tmp_path):
    doc, arrays = contract.case_problem_cached(CASES[0], 0)
    path = tmp_path / "p.la.h5"
    files.write_problem(path, doc, arrays)
    with h5py.File(path, "r+") as root:
        edit(root)
    with pytest.raises(ContractError) as error:
        files.read_problem(path)
    assert error.value.code == code


@pytest.mark.parametrize("change", [lambda d: d["queries"][0].update(id="q\0x"), lambda d: d["regions"][0].update(name=3),
                                    lambda d: d["units"].update(length=None), lambda d: d.update(arrays="a\0.npz"),
                                    lambda d: d["boundary_sets"][0].update(name="s\0x"), lambda d: d.update(name="\0"),
                                    lambda d: d["footings"][0].update(name="f\0x")],
                         ids=["zero byte", "number", "null", "zero byte in arrays", "zero byte in a set", "zero byte in the name", "zero byte in a footing"])
def test_a_text_the_file_cannot_hold_is_refused_before_it_is_written(change, tmp_path):
    doc, arrays = contract.load_document(contract.DATA / "vm_plate_shear.m0.problem.json")
    doc = json.loads(json.dumps(doc))
    change(doc)
    doc["problem_sha256"] = contract.document_hash(doc, arrays, "problem_sha256")
    with pytest.raises(ContractError) as error:
        files.write_problem(tmp_path / "p.la.h5", doc, arrays)
    assert error.value.code == "h5_dtype" and not any(tmp_path.iterdir())


def test_half_a_surrogate_pair_is_refused(tmp_path):
    doc, arrays = contract.case_problem_cached(CASES[0], 0)
    with pytest.raises(ContractError) as error:
        files.write_problem(tmp_path / "p.la.h5", {**doc, "name": "x\ud800"}, arrays)
    assert error.value.code == "h5_dtype" and not any(tmp_path.iterdir())


@pytest.mark.parametrize("change, code", [
    (lambda d: d.update(format_version=False), "format_version"), (lambda d: d.update(units=["length", "force"]), "units"),
    (lambda d: d["domain"].update(truncation_sets=""), "domain_truncation"), (lambda d: d["domain"].update(symmetry_sets={}), "domain_symmetry")],
    ids=["version", "units", "truncation", "symmetry"])
def test_a_record_of_another_json_type_is_refused(change, code):
    """The file would give it back with the right type, and then the hash would differ."""
    doc, arrays = contract.case_problem_cached(CASES[0], 0)
    doc = json.loads(json.dumps(doc))
    change(doc)
    doc["problem_sha256"] = contract.document_hash(doc, arrays, "problem_sha256")
    with pytest.raises(ContractError) as error:
        contract.validate_problem(doc, arrays)
    assert error.value.code == code


@pytest.mark.parametrize("where, name", [("/MESH/NODES", "ODD"), ("/", "LENGTH_SCALE"), ("/REGIONS/0", "B0")])
def test_what_hdf5_cannot_list_is_refused(where, name, tmp_path):
    """8 * 2^61 is 0 in 64 bits, so HDF5 creates this attribute and then cannot read it back. The page leaves the code open."""
    path = tmp_path / "p.la.h5"
    files.write_problem(path, *contract.case_problem_cached(CASES[0], 0))
    with h5py.File(path, "r+") as root:
        if name in root[where].attrs:
            del root[where].attrs[name]
        h5py.h5a.create(root[where].id, name.encode(), h5py.h5t.IEEE_F64LE, h5py.h5s.create_simple((2**61,)))
    with pytest.raises(ContractError):
        files.read_problem(path)


@pytest.mark.parametrize("name", ["../victim.npz", "a/b.npz", "C:/victim.npz", "Q:victim.npz", "a\\b.npz", "victim.json", "a*.npz", "a\n.npz"])
def test_the_converter_writes_only_in_its_folder(name, tmp_path):
    doc, arrays = contract.case_problem_cached(CASES[0], 0)
    (tmp_path / "out").mkdir()
    with pytest.raises(ContractError) as error:
        files.write_record(tmp_path / "out", "p.problem", {**doc, "arrays": name}, arrays)
    assert error.value.code == "array_names" and [p.name for p in tmp_path.rglob("*")] == ["out"]


@pytest.mark.parametrize("item", bad_files.refused() + bad_files.accepted(), ids=lambda item: item.name)
def test_the_reader_answers_the_engines_odd_files_as_the_page_says(item, tmp_path):
    path = item.write(tmp_path)
    if item.code is None:
        files.read_problem(path)
        return
    with pytest.raises(ContractError) as error:
        files.read_problem(path)
    assert error.value.code == item.code, str(error.value)


TEXTS = {"generator": "apeGmsh", "generator_version": "1.2.0", "generator_commit": "unknown", "fem_hash": "ab" * 32,
         "region_strength": '[{"c":10.0,"phi_deg":20.0,"match":"plane_strain"}]', "footing_part": "[0.25]", "apegmsh_note": "\u03c6"}


def test_provenance_goes_through_the_file_and_changes_nothing_else(tmp_path):
    doc, arrays = contract.load_document(contract.DATA / "vm_plate_shear.m0.problem.json")
    files.write_problem(tmp_path / "without.la.h5", doc, arrays)
    files.write_problem(tmp_path / "with.la.h5", doc, arrays, {**TEXTS, "apegmsh_empty": ""})
    assert files.read_provenance(tmp_path / "without.la.h5") is None
    assert files.read_provenance(tmp_path / "with.la.h5") == TEXTS
    for name in ("without", "with"):
        back, back_arrays = files.read_problem(tmp_path / f"{name}.la.h5")
        assert back == doc and back["problem_sha256"] == doc["problem_sha256"]
        same_arrays(back_arrays, arrays)
        (tmp_path / name).mkdir()
        files.main(["to-record", str(tmp_path / f"{name}.la.h5"), str(tmp_path / name)])
    for record in (tmp_path / "with").glob("*.json"):  # the contract's record has no place for it
        assert json.loads(record.read_text(encoding="utf-8")) == doc


def test_a_provenance_without_a_text_is_not_written(tmp_path):
    doc, arrays = contract.load_document(contract.DATA / "vm_plate_shear.m0.problem.json")
    for texts in (None, {}, {"generator": ""}):
        files.write_problem(tmp_path / "p.la.h5", doc, arrays, texts)
        with h5py.File(tmp_path / "p.la.h5", "r") as root:
            assert "PROVENANCE" not in root


@pytest.mark.parametrize("texts, code", [
    ({"Generator": "x"}, "h5_unknown"), ({"fem_hash\n": "x"}, "h5_unknown"), ({"n" * 65: "x"}, "h5_unknown"), ({3: "x"}, "h5_unknown"),
    ({"c": 10.0}, "h5_dtype"), ({"c": None}, "h5_dtype"), ({"c": np.str_("x")}, "h5_dtype"), ({"c": "a\0b"}, "h5_dtype"), ({"c": "x\ud800"}, "h5_dtype"),
    ({"c": "\u00e9" * (2**19 + 1)}, "h5_shape"), ({f"k{i}": "x" for i in range(257)}, "h5_shape")],
    ids=["upper case", "newline", "65 characters", "number as name", "number", "null", "numpy text", "zero byte", "surrogate", "too long", "too many"])
def test_a_provenance_that_readers_refuse_is_not_written(texts, code, tmp_path):
    doc, arrays = contract.load_document(contract.DATA / "vm_plate_shear.m0.problem.json")
    path = tmp_path / "p.la.h5"
    path.write_bytes(b"an older file")
    with pytest.raises(ContractError) as error:
        files.write_problem(path, doc, arrays, texts)
    assert error.value.code == code and path.read_bytes() == b"an older file"


def test_the_page_lists_the_names_of_the_provenance():
    section = LAYOUT.read_text(encoding="utf-8").split("### 2.9 ")[1].split("\n## 3.")[0]
    assert tuple(re.findall(r"^\| `(\w+)` \|", section, flags=re.M)) == files.PROVENANCE_NAMES
    assert f"More than {files.MAX_PROVENANCE_TEXTS} attributes" in section and f"{files.MAX_PROVENANCE_BYTES:,} bytes" in section


def test_every_code_of_the_layout_has_a_case():
    codes = set(re.findall(r"^\| `(h5_\w+|hash_mismatch)` \|", LAYOUT.read_text(encoding="utf-8"), flags=re.M))
    assert codes == set(MALFORMED)


def test_every_name_of_the_layout_is_written(tmp_path):
    """The page and the writer name the same attributes and datasets."""
    text = LAYOUT.read_text(encoding="utf-8")
    page = set(re.findall(r"^\| `([A-Z][A-Z0-9_]*)` \|", text, flags=re.M))
    doc, arrays = halfspace_problem()
    files.write_problem(tmp_path / "p.la.h5", doc, arrays)
    program = {"format_version": 0, "problem_sha256": "x", "query_id": "q", "bound": "lower", "formulation": "f",
               "objective_sign": -1, "n_variables": 1, "n_rows": 1, "n_zero": 1, "cones": [{"dim": 6, "count": 4}]}
    files.write_program(tmp_path / "p.program.h5", program, {key: np.zeros(1) for key in files.PROGRAM_ARRAYS.values()})
    written = {"RESTRAINED", "F0", "F1", "DIRECTION", "FIXED_COMPONENTS", "FIXED_VALUES", "FOOTING", "X_REF",
               "INTERFACE_LAW", "SYMMETRY_SETS"}  # forms this problem does not have; the other tests write them
    for name in ("p.la.h5", "p.program.h5"):
        with h5py.File(tmp_path / name, "r") as root:
            items = [root]
            root.visititems(lambda _, item, items=items: items.append(item))
            for item in items:
                written |= set(item.attrs)
                if isinstance(item, h5py.Dataset):
                    written.add(item.name.rsplit("/", 1)[1])
    assert page == written


def test_a_program_goes_through_its_file(tmp_path):
    case = CASES[0]
    doc, arrays = contract.case_problem_cached(case, 0)
    query = doc["queries"][0]
    n_var, n_row, n_zero, cones = contract.expected_program_shape(doc, arrays, query, "lower", contract.LOWER_ID)
    stem = contract.record_stem(case["name"], contract.LOWER_ID, query=query["id"])
    program = {"format": contract.FORMAT_PROGRAM, "format_version": 0, "arrays": f"{stem}.program.npz",
               "problem_sha256": doc["problem_sha256"], "query_id": query["id"], "bound": "lower",
               "formulation": contract.LOWER_ID, "objective_sign": -1, "n_variables": n_var, "n_rows": n_row,
               "n_zero": n_zero, "cones": cones}
    data = {"A_indptr": np.minimum(np.arange(n_var + 1), 1).astype("<i8"), "A_indices": np.array([0], dtype="<i8"),
            "A_data": np.array([2.5]), "b": np.zeros(n_row), "c": np.zeros(n_var)}
    files.write_program(tmp_path / f"{stem}.program.h5", program, data)
    files.main(["program", str(tmp_path / f"{stem}.program.h5")])
    back, back_arrays = contract.load_document(tmp_path / f"{stem}.program.json")
    contract.validate_program(back, back_arrays, doc, arrays)
    assert back == program
    same_arrays(back_arrays, data)
