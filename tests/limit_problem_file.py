"""The two HDF5 files of the limit-analysis engine: the problem ``<stem>.la.h5`` and the program ``<stem>.program.h5``.

Executable form of ``Ladruno_implementation/237f_limit_files.md``. Pure h5py + numpy, no OpenSees, no assembler. It
converts both ways between these files and the version-0 records of ``tests/limit_interface.md`` (15.2 and 15.4).

    python tests/limit_problem_file.py to-h5     <stem>.problem.json [<out>.la.h5]
    python tests/limit_problem_file.py to-record <stem>.la.h5        [<out folder>]
    python tests/limit_problem_file.py program   <stem>.program.h5   [<out folder>]
"""

import contextlib
import json
import math
import re
import sys
from pathlib import Path

import h5py
import numpy as np

import test_limit_contract as contract
from test_limit_contract import CONVENTIONS, ContractError, fail, require

FILE_FORMAT = "ladruno-limit-problem-h5"
PROGRAM_FILE_FORMAT = "ladruno-limit-program-h5"
FILE_VERSION = 1

MESH_ARRAYS = {  # dataset -> (record array, dtype, trailing shape)
    "NODES": ("nodes", "<f8", (3,)), "TETS": ("tets", "<i8", (10,)), "ELEMENT_REGION": ("element_region", "<i8", ()),
    "FACETS": ("facets", "<i8", (2,)), "FACET_SET": ("facet_set", "<i8", ()),
}
LOAD_ARRAYS = {"T0": ("t0", "<f8", (3, 3)), "T1": ("t1", "<f8", (3, 3))}
STORED_TYPES = {"<f8": h5py.h5t.IEEE_F64LE, "<i8": h5py.h5t.STD_I64LE, "<i4": h5py.h5t.STD_I32LE}
CONVENTION_KEYS = ("sign", "stress_shear", "strain_rate_shear", "tet10", "facets", "footing_resultant")
PROVENANCE_NAMES = ("generator", "generator_version", "generator_commit", "fem_hash", "region_strength", "footing_part")
PROVENANCE_PATTERN = re.compile("[a-z][a-z0-9_]{0,63}")  # other names of this form are accepted too
MAX_PROVENANCE_TEXTS, MAX_PROVENANCE_BYTES = 256, 2**20
PROGRAM_ARRAYS = {"A_INDPTR": "A_indptr", "A_INDICES": "A_indices", "A_DATA": "A_data", "B": "b", "C": "c"}


# --- small readers: exact dtypes, no silent cast ---------------------------------------------------------------------

@contextlib.contextmanager
def _open(path):
    """The file, for reading. What HDF5 itself cannot list or open inside it is refused; a missing file stays an OSError."""
    with h5py.File(path, "r") as root:
        try:
            yield root
        except (KeyError, OSError, RuntimeError) as error:
            fail("h5_unknown", f"HDF5: {error}")


def _names(node, allowed_attrs, allowed_items):
    for name in node.attrs:
        require(name in allowed_attrs, "h5_unknown", f"{node.name}@{name}")
    for name in getattr(node, "keys", tuple)():
        require(name in allowed_items, "h5_unknown", f"{node.name}/{name}")


def _attr(node, name):
    """The stored type and the shape of an attribute. The value is read after both were looked at: h5py converts it, and fails
    on some types."""
    require(name in node.attrs, "h5_missing", f"{node.name}@{name}")
    stored = h5py.h5a.open(node.id, name.encode())
    require(stored.get_space().get_simple_extent_type() != h5py.h5s.NULL, "h5_shape", f"{node.name}@{name}")
    return stored.get_type(), stored.shape


def _text(node, name, optional=False):
    """A string attribute, scalar or of length 1. Absent means "" where the layout says so."""
    if optional and name not in node.attrs:
        return ""
    stored, shape = _attr(node, name)
    require(shape in ((), (1,)), "h5_shape", f"{node.name}@{name}")
    require(stored.get_class() == h5py.h5t.STRING, "h5_dtype", f"{node.name}@{name}")
    value = node.attrs[name][0] if shape else node.attrs[name]
    try:
        value = value.decode("utf-8") if isinstance(value, bytes) else str(value)
        value.encode("utf-8")  # h5py hides bytes that are not UTF-8 in a variable-length text as surrogates
    except UnicodeError:
        fail("h5_dtype", f"{node.name}@{name}: not UTF-8")
    require("\0" not in value, "h5_dtype", f"{node.name}@{name}: a zero byte inside the text")
    return value


def _numbers(node, name, dtype, count=None):
    """A numeric attribute: a scalar (``count`` None, also stored with length 1) or ``count`` values."""
    stored, shape = _attr(node, name)
    require(stored.equal(STORED_TYPES[dtype]), "h5_dtype", f"{node.name}@{name}")
    require(shape in (((), (1,)) if count is None else ((count,),)), "h5_shape", f"{node.name}@{name}")
    value = np.asarray(node.attrs[name]).reshape(-1)
    return value[0].item() if count is None else [item.item() for item in value]


def _item(parent, name, kind):
    """A child of the right kind. A link to nothing, or to itself, is no child."""
    try:
        child = parent[name]
    except (KeyError, OSError, RuntimeError):
        child = None
    require(isinstance(child, kind), "h5_missing", f"{parent.name}/{name}")
    return child


def _stored(data):
    """Every value has its bytes in the file (layout page 1). The product is exact here; in 64 bits it can wrap around."""
    layout = data.id.get_create_plist()
    return (layout.get_layout() in (h5py.h5d.CONTIGUOUS, h5py.h5d.COMPACT) and layout.get_external_count() == 0
            and data.id.get_storage_size() == math.prod(data.shape) * data.id.get_type().get_size())


def _dataset(group, name, dtype, trailing, rows=None):
    data = _item(group, name, h5py.Dataset)
    _names(data, (), ())
    require(data.id.get_type().equal(STORED_TYPES[dtype]), "h5_dtype", data.name)
    require(data.shape is not None and data.ndim == 1 + len(trailing) and data.shape[1:] == trailing, "h5_shape", data.name)
    require(rows is None or data.shape[0] == rows, "h5_shape", data.name)
    require(data.shape[0] > 0, "h5_shape", f"{data.name}: a dataset without rows is left out")
    require(_stored(data), "h5_storage", data.name)
    return data[()]


def _group(parent, name):
    return _item(parent, name, h5py.Group)


def _children(root, name):
    """The children of an indexed group, in order. Their names are 0, 1, ..., n-1. An absent group has none."""
    if name not in root:
        return []
    group = _group(root, name)
    _names(group, (), set(group))
    require(set(group) == {str(i) for i in range(len(group))} and len(group) > 0, "h5_index", group.name)
    return [_group(group, str(i)) for i in range(len(group))]


def _write_text(node, name, value):
    if value != "":  # the fork's own string writer leaves an empty string out
        node.attrs[name] = value


# --- problem ---------------------------------------------------------------------------------------------------------

def _check_texts(doc):
    """What the file cannot hold is refused before it is opened."""
    texts = [doc["name"], doc["arrays"], *doc["units"].values(), *(item["id"] for item in doc["queries"])]
    texts += [item["name"] for key in ("regions", "footings", "boundary_sets") for item in doc[key]]
    for text in texts:
        require(type(text) is str and "\0" not in text, "h5_dtype", repr(text))  # h5py cannot store a subclass such as numpy.str_


def _provenance_names(names):
    """The names of ``/PROVENANCE`` in the order in which their texts are checked. h5py gives a name that is not UTF-8 as bytes."""
    require(len(names) <= MAX_PROVENANCE_TEXTS, "h5_shape", f"/PROVENANCE: more than {MAX_PROVENANCE_TEXTS} attributes")
    for name in names:
        require(isinstance(name, str) and PROVENANCE_PATTERN.fullmatch(name), "h5_unknown", f"/PROVENANCE@{name!r}")
    return sorted(names)


def _provenance_length(name, size):
    require(size <= MAX_PROVENANCE_BYTES, "h5_shape", f"/PROVENANCE@{name}: more than {MAX_PROVENANCE_BYTES} bytes")


def _check_provenance(provenance):
    """The rules of ``_read_provenance``, before the file is opened."""
    for name in _provenance_names(list(provenance)):
        value = provenance[name]
        require(type(value) is str and "\0" not in value, "h5_dtype", f"/PROVENANCE@{name}")
        try:
            size = len(value.encode("utf-8"))
        except UnicodeEncodeError as error:
            fail("h5_dtype", f"/PROVENANCE@{name}: {error}")
        _provenance_length(name, size)


def _read_provenance(root):
    """The texts of the optional group ``/PROVENANCE``, or None without it. Their meaning is not checked (layout page 2.9)."""
    if "PROVENANCE" not in root:
        return None
    group = _group(root, "PROVENANCE")
    names = _provenance_names(list(group.attrs))
    _names(group, names, ())
    texts = {}
    for name in names:
        texts[name] = _text(group, name)
        _provenance_length(name, len(texts[name].encode("utf-8")))
    return texts


def write_problem(path, doc, arrays, provenance=None):
    """Write a valid version-0 problem record as ``.la.h5``. ``provenance`` holds the texts of ``/PROVENANCE``, by name."""
    try:
        contract.validate_problem(doc, arrays)
    except UnicodeEncodeError as error:  # half of a surrogate pair, which JSON can hold and UTF-8 cannot
        fail("h5_dtype", str(error))
    _check_texts(doc)
    _check_provenance(provenance or {})
    n_f = len(doc["footings"])
    set_index = {item["name"]: i for i, item in enumerate(doc["boundary_sets"])}
    with h5py.File(path, "w") as root:
        root.attrs["FORMAT"] = FILE_FORMAT
        root.attrs["FORMAT_VERSION"] = np.int32(FILE_VERSION)
        root.attrs["RECORD_VERSION"] = np.int32(doc["format_version"])
        _write_text(root, "NAME", doc["name"])
        root.attrs["RECORD_ARRAYS"] = doc["arrays"]
        _write_text(root, "UNITS_LENGTH", doc["units"]["length"])
        _write_text(root, "UNITS_FORCE", doc["units"]["force"])
        root.attrs["LENGTH_SCALE"] = np.float64(doc["length_scale"])
        root.attrs["PROBLEM_SHA256"] = doc["problem_sha256"]

        if any((provenance or {}).values()):
            group = root.create_group("PROVENANCE")
            for name, value in provenance.items():
                _write_text(group, name, value)

        group = root.create_group("CONVENTIONS")
        for key in CONVENTION_KEYS:
            group.attrs[key.upper()] = doc["conventions"][key]
        group.attrs["VOIGT"] = ",".join(doc["conventions"]["voigt"])

        domain, group = doc["domain"], root.create_group("DOMAIN")
        group.attrs["TARGET"] = domain["target"]
        group.attrs["EXTERIOR_LOAD_FREE"] = np.int32(domain["exterior_load_free"])
        if domain["ground"] is not None:
            group.attrs["GROUND_AXIS"] = domain["ground"]["axis"]
            group.attrs["GROUND_COORDINATE"] = np.float64(domain["ground"]["coordinate"])
        for key in ("truncation_sets", "symmetry_sets"):
            if domain[key]:
                group.create_dataset(key.upper(), data=np.array([set_index[n] for n in domain[key]], dtype="<i8"))

        for name, table in (("MESH", MESH_ARRAYS), ("LOADS", LOAD_ARRAYS)):
            group = root.create_group(name)
            for dataset, (key, dtype, _) in table.items():
                group.create_dataset(dataset, data=np.asarray(arrays[key], dtype=dtype))

        for i, region in enumerate(doc["regions"]):
            group = root.create_group(f"REGIONS/{i}")
            _write_text(group, "NAME", region["name"])
            group.attrs["CRITERION"] = region["criterion"]
            for key in ("k", "alpha"):
                if key in region:
                    group.attrs[key.upper()] = np.float64(region[key])
            for key in ("b0", "b1"):
                group.attrs[key.upper()] = np.array(region[key], dtype="<f8")
        for i, item in enumerate(doc["boundary_sets"]):
            group = root.create_group(f"BOUNDARY_SETS/{i}")
            _write_text(group, "NAME", item["name"])
            group.attrs["KIND"] = item["kind"]
            if "footing" in item:
                group.attrs["FOOTING"] = np.int32(item["footing"])
        for i, footing in enumerate(doc["footings"]):
            group = root.create_group(f"FOOTINGS/{i}")
            _write_text(group, "NAME", footing["name"])
            group.attrs["X_REF"] = np.array(footing["x_ref"], dtype="<f8")
            group.attrs["INTERFACE_LAW"] = footing["interface_law"]
        for i, query in enumerate(doc["queries"]):
            group = root.create_group(f"QUERIES/{i}")
            group.attrs["ID"] = query["id"]
            group.attrs["FORM"] = query["form"]
            if query["restrained"]:
                group.create_dataset("RESTRAINED", data=np.array(query["restrained"], dtype="<i8"))
            for key in ("F0", "F1", "direction"):
                if key in query and n_f:
                    group.create_dataset(key.upper(), data=np.array(query[key], dtype="<f8").reshape(n_f, 6))
            if query.get("fixed"):
                group.create_dataset("FIXED_COMPONENTS", data=np.array([row[:2] for row in query["fixed"]], dtype="<i8"))
                group.create_dataset("FIXED_VALUES", data=np.array([row[2] for row in query["fixed"]], dtype="<f8"))


def _read_query(group, n_f):
    form = _text(group, "FORM")
    tables = {"ray": ("F0", "F1"), "fixed_components": ("direction",), "support": ("direction",)}
    require(form in tables, "query_form", repr(form))
    allowed = {"RESTRAINED"} | ({key.upper() for key in tables[form]} if n_f else set())
    if form == "fixed_components":
        allowed |= {"FIXED_COMPONENTS", "FIXED_VALUES"}
    _names(group, {"ID", "FORM"}, allowed)
    query = {"id": _text(group, "ID"), "form": form, "restrained": []}
    if "RESTRAINED" in group:
        query["restrained"] = _dataset(group, "RESTRAINED", "<i8", (2,)).tolist()
    for key in tables[form]:
        query[key] = _dataset(group, key.upper(), "<f8", (6,), n_f).tolist() if n_f else []
    if form == "fixed_components":
        query["fixed"] = []
        if "FIXED_COMPONENTS" in group or "FIXED_VALUES" in group:
            pairs = _dataset(group, "FIXED_COMPONENTS", "<i8", (2,))
            values = _dataset(group, "FIXED_VALUES", "<f8", (), len(pairs))
            query["fixed"] = [[int(f), int(c), float(v)] for (f, c), v in zip(pairs, values)]
    return query


def read_problem(path, validate=True):
    """Read ``.la.h5`` back into the record it stands for: ``(doc, arrays)``, with the record's own hash."""
    with _open(path) as root:
        require(_text(root, "FORMAT") == FILE_FORMAT, "h5_format", _text(root, "FORMAT"))
        require(_numbers(root, "FORMAT_VERSION", "<i4") == FILE_VERSION, "h5_version")
        require(_numbers(root, "RECORD_VERSION", "<i4") == contract.FORMAT_VERSION, "format_version")
        _names(root, {"FORMAT", "FORMAT_VERSION", "RECORD_VERSION", "NAME", "RECORD_ARRAYS", "UNITS_LENGTH", "UNITS_FORCE",
                      "LENGTH_SCALE", "PROBLEM_SHA256"},
               {"CONVENTIONS", "DOMAIN", "MESH", "LOADS", "REGIONS", "BOUNDARY_SETS", "FOOTINGS", "QUERIES", "PROVENANCE"})

        arrays = {}
        for name, table in (("MESH", MESH_ARRAYS), ("LOADS", LOAD_ARRAYS)):
            group = _group(root, name)
            _names(group, (), table)
            for dataset, (key, dtype, trailing) in table.items():
                arrays[key] = _dataset(group, dataset, dtype, trailing)
        require(len(arrays["element_region"]) == len(arrays["tets"]), "h5_shape", "/MESH/ELEMENT_REGION")
        for key in ("facet_set", "t0", "t1"):
            require(len(arrays[key]) == len(arrays["facets"]), "h5_shape", key)

        group = _group(root, "CONVENTIONS")
        _names(group, {key.upper() for key in CONVENTION_KEYS} | {"VOIGT"}, ())
        conventions = {key: _text(group, key.upper()) for key in CONVENTION_KEYS}
        conventions["voigt"] = _text(group, "VOIGT").split(",")
        require(conventions == CONVENTIONS, "conventions")

        regions = []
        for group in _children(root, "REGIONS"):
            _names(group, {"NAME", "CRITERION", "K", "ALPHA", "B0", "B1"}, ())
            region = {"name": _text(group, "NAME", optional=True), "criterion": _text(group, "CRITERION"),
                      "k": _numbers(group, "K", "<f8")}
            if "ALPHA" in group.attrs:
                region["alpha"] = _numbers(group, "ALPHA", "<f8")
            region["b0"], region["b1"] = _numbers(group, "B0", "<f8", 3), _numbers(group, "B1", "<f8", 3)
            regions.append(region)
        footings = []
        for group in _children(root, "FOOTINGS"):
            _names(group, {"NAME", "X_REF", "INTERFACE_LAW"}, ())
            footings.append({"name": _text(group, "NAME", optional=True), "x_ref": _numbers(group, "X_REF", "<f8", 3),
                             "interface_law": _text(group, "INTERFACE_LAW")})
        sets = []
        for group in _children(root, "BOUNDARY_SETS"):
            _names(group, {"NAME", "KIND", "FOOTING"}, ())
            item = {"name": _text(group, "NAME", optional=True), "kind": _text(group, "KIND")}
            if "FOOTING" in group.attrs:
                item["footing"] = _numbers(group, "FOOTING", "<i4")
            sets.append(item)

        group = _group(root, "DOMAIN")
        _names(group, {"TARGET", "EXTERIOR_LOAD_FREE", "GROUND_AXIS", "GROUND_COORDINATE"},
               {"TRUNCATION_SETS", "SYMMETRY_SETS"})
        flag = _numbers(group, "EXTERIOR_LOAD_FREE", "<i4")
        require(flag in (0, 1), "domain_target", "EXTERIOR_LOAD_FREE is 0 or 1")
        domain = {"target": _text(group, "TARGET"), "exterior_load_free": bool(flag), "ground": None}
        if "GROUND_AXIS" in group.attrs or "GROUND_COORDINATE" in group.attrs:
            domain["ground"] = {"axis": _text(group, "GROUND_AXIS"),
                                "coordinate": _numbers(group, "GROUND_COORDINATE", "<f8")}
        for key in ("truncation_sets", "symmetry_sets"):
            indices = _dataset(group, key.upper(), "<i8", ()).tolist() if key.upper() in group else []
            require(all(0 <= i < len(sets) for i in indices), "h5_index", key)
            domain[key] = [sets[i]["name"] for i in indices]

        doc = {
            "format": contract.FORMAT_PROBLEM, "format_version": contract.FORMAT_VERSION,
            "arrays": _text(root, "RECORD_ARRAYS"), "name": _text(root, "NAME", optional=True),
            "units": {"length": _text(root, "UNITS_LENGTH", optional=True), "force": _text(root, "UNITS_FORCE", optional=True)},
            "conventions": conventions, "domain": domain, "length_scale": _numbers(root, "LENGTH_SCALE", "<f8"),
            "regions": regions, "boundary_sets": sets, "footings": footings,
            "queries": [_read_query(group, len(footings)) for group in _children(root, "QUERIES")],
            "problem_sha256": _text(root, "PROBLEM_SHA256"),
        }
        _read_provenance(root)  # refused like the rest of the layout; the record has no place for it
    if validate:
        contract.validate_problem(doc, arrays)
    return doc, arrays


def read_provenance(path):
    """The texts of ``/PROVENANCE`` by name, or None when the file has no such group. Claims, which no hash covers."""
    with _open(path) as root:
        require(_text(root, "FORMAT") == FILE_FORMAT, "h5_format", _text(root, "FORMAT"))
        require(_numbers(root, "FORMAT_VERSION", "<i4") == FILE_VERSION, "h5_version")
        return _read_provenance(root)


# --- program ---------------------------------------------------------------------------------------------------------

def write_program(path, doc, arrays):
    """Write a version-0 program record as ``.program.h5``. The engine writes this file itself; this is for fixtures."""
    with h5py.File(path, "w") as root:
        root.attrs["FORMAT"] = PROGRAM_FILE_FORMAT
        root.attrs["FORMAT_VERSION"] = np.int32(FILE_VERSION)
        root.attrs["RECORD_VERSION"] = np.int32(doc["format_version"])
        for key in ("problem_sha256", "query_id", "bound", "formulation"):
            root.attrs[key.upper()] = doc[key]
        root.attrs["OBJECTIVE_SIGN"] = np.int32(doc["objective_sign"])
        for key in ("n_variables", "n_rows", "n_zero"):
            root.attrs[key.upper()] = np.int64(doc[key])
        root.create_dataset("CONES", data=np.array([[c["dim"], c["count"]] for c in doc["cones"]], dtype="<i8"))
        for dataset, key in PROGRAM_ARRAYS.items():
            root.create_dataset(dataset, data=arrays[key])


def read_program(path):
    """Read ``.program.h5`` into the version-0 program record of interface 15.4: ``(doc, arrays)``, not yet validated."""
    with _open(path) as root:
        require(_text(root, "FORMAT") == PROGRAM_FILE_FORMAT, "h5_format", _text(root, "FORMAT"))
        require(_numbers(root, "FORMAT_VERSION", "<i4") == FILE_VERSION, "h5_version")
        require(_numbers(root, "RECORD_VERSION", "<i4") == contract.FORMAT_VERSION, "format_version")
        _names(root, {"FORMAT", "FORMAT_VERSION", "RECORD_VERSION", "PROBLEM_SHA256", "QUERY_ID", "BOUND", "FORMULATION",
                      "OBJECTIVE_SIGN", "N_VARIABLES", "N_ROWS", "N_ZERO"}, {"CONES", *PROGRAM_ARRAYS})
        arrays = {key: _dataset(root, name, "<i8" if name in ("A_INDPTR", "A_INDICES") else "<f8", ())
                  for name, key in PROGRAM_ARRAYS.items()}
        doc = {
            "format": contract.FORMAT_PROGRAM, "format_version": contract.FORMAT_VERSION,
            "arrays": Path(path).name.removesuffix(".h5") + ".npz",
            **{key: _text(root, key.upper()) for key in ("problem_sha256", "query_id", "bound", "formulation")},
            "objective_sign": _numbers(root, "OBJECTIVE_SIGN", "<i4"),
            **{key: _numbers(root, key.upper(), "<i8") for key in ("n_variables", "n_rows", "n_zero")},
            "cones": [{"dim": int(d), "count": int(n)} for d, n in _dataset(root, "CONES", "<i8", (2,))],
        }
    return doc, arrays


def write_record(folder, stem, doc, arrays):
    """Write ``<stem>.json`` and the NPZ it names in ``folder``. The name comes from the file, so it may not lead elsewhere."""
    folder, name = Path(folder), doc["arrays"]
    require(name.endswith(".npz") and not set(name) & set('/\\:*?"<>|') and min(name) >= " ", "array_names", repr(name))
    np.savez(folder / doc["arrays"], **arrays)
    target = folder / f"{stem}.json"
    target.write_text(json.dumps(doc, indent=1, allow_nan=False) + "\n", encoding="utf-8")
    return target


def main(argv):
    if len(argv) not in (2, 3) or argv[0] not in ("to-h5", "to-record", "program"):
        raise SystemExit(__doc__)
    source = Path(argv[1])
    if argv[0] == "to-h5":
        doc, arrays = contract.load_document(source)
        target = Path(argv[2]) if len(argv) == 3 else source.with_name(source.name.removesuffix(".problem.json") + ".la.h5")
        write_problem(target, doc, arrays)
    else:
        folder = Path(argv[2]) if len(argv) == 3 else source.parent
        if argv[0] == "to-record":
            doc, arrays = read_problem(source)
            target = write_record(folder, source.name.removesuffix(".la.h5") + ".problem", doc, arrays)
        else:
            doc, arrays = read_program(source)
            target = write_record(folder, source.name.removesuffix(".h5"), doc, arrays)
    print(target)


if __name__ == "__main__":
    try:
        main(sys.argv[1:])
    except ContractError as error:
        raise SystemExit(f"refused: {error}") from error
