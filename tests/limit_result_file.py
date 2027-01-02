"""The results file of the limit-analysis engine: one ``<stem>.ladruno`` per problem, one stage per result.

Executable form of ``Ladruno_implementation/237f_limit_results.md``. Pure h5py + numpy, no OpenSees, no solver. The writer stands
in for the engine; the reader gives back the version-0 result record of ``tests/limit_interface.md`` 15.3, document and arrays.
Nothing here certifies anything: a value read from this file is an estimate.

    python tests/limit_result_file.py check     <stem>.ladruno [--problem <stem>.la.h5 | <stem>.problem.json]
    python tests/limit_result_file.py to-record <stem>.ladruno [<out folder>] [--problem ...]
"""

import json
import math
import os
import re
import sys
import uuid
from pathlib import Path

import h5py
import numpy as np

import limit_problem_file as files
import test_limit_contract as contract
from test_limit_contract import ContractError, fail, require

_FORMAT = Path(__file__).resolve().parents[1] / "Ladruno_scripts" / "ladruno_recorder_tests"
if str(_FORMAT) not in sys.path:
    sys.path.insert(0, str(_FORMAT))

import ladruno_format  # noqa: E402  (the fork's .ladruno format: the one place of the minor version)

LAYOUT_VERSION = 1
MINOR = ladruno_format.FORMAT_MINOR_VERSION_LIMIT
STAGE = re.compile(r"MODEL_STAGE\[(0|[1-9][0-9]{0,8})\]")  # nine digits fit an int32
SHA256 = re.compile(r"[0-9a-f]{64}")
MAX_TEXT = 60_000  # bytes of an attribute text: HDF5's older file format holds no attribute of 64 KB
CLASS = "33030-LadrunoLimitTet10"  # a proposed tag and a name of its own: no OpenSees element exists
ELEMENT_GROUP, ELEMENT_BUCKET = f"{CLASS}[0:0]", f"{CLASS}[0:0:0]"

#: Position a of a file row holds the contract's local node FILE_ORDER[a]. The permutation is its own inverse.
FILE_ORDER = [0, 1, 2, 3, 4, 5, 6, 7, 9, 8]
FILE_EDGES = [contract.EDGES[a - 4] for a in FILE_ORDER[4:]]
VERTICES = np.array([[1.0, 0, 0], [0, 1.0, 0], [0, 0, 1.0], [0, 0, 0]])  # barycentric, the fourth is implicit

STAGE_KEYS = {"LIMIT_BOUND": "bound", "LIMIT_QUERY_ID": "query_id", "LIMIT_FORMULATION": "formulation"}
GROUP_TEXTS = {"RECORD_ARRAYS", "PROBLEM_SHA256", "RESULT_SHA256", "SOLVER_STATUS", "QUERY_FORM"}
GROUP_TEXTS_EMPTY = {"PROBLEM_NAME", "UNITS_LENGTH", "UNITS_FORCE", "PRODUCER_NAME", "PRODUCER_VERSION", "SOLVER_NAME",
                     "SOLVER_VERSION"}
GROUP_NUMBERS = {"OBJECTIVE", "VALUE", "INTERIOR_VALUE", "WALL_TIME_S"}
ELEMENT_ATTRS = {"TOPOLOGY": "tet", "FAMILY": "lagrange", "ORDER": 2, "PARAM_DOMAIN": "bary", "RATIONAL": 0, "NUM_CTRL": 10,
                 "NUM_GP": 4, "NDIR": 3}

CANDIDATE = "Candidate field of an optimiser, not certified."
SCALE = " Its size is a normalisation, not a predicted motion."
#: record array -> (place below RESULTS, points per element, components, level, DISPLAY_NAME, DIMENSION, DESCRIPTION, DATA_TYPE)
BUCKETS = {
    "sigma": ("ON_ELEMENTS/material.stress", 4, "sigma11,sigma22,sigma33,sigma12,sigma23,sigma13", 4,
              "Stress (candidate)", "F/L^2", CANDIDATE + " Tension positive.", 2),
    "velocity": ("ON_NODES/VELOCITY", 0, "Vx,Vy,Vz", None, "Velocity (candidate)", "L/t", CANDIDATE + SCALE, 1),
    "element_velocity": ("ON_ELEMENTS/elementVelocity", 1, ",".join(f"V{c}_{a}" for a in range(1, 11) for c in "xyz"), 0,
                         "Element velocity (candidate)", "L/t", CANDIDATE + SCALE + " Each element has its own ten nodal values.", 1),
    "strain_rate": ("ON_ELEMENTS/strainRate", 4, "d11,d22,d33,gamma12,gamma23,gamma13", 1,
                    "Strain rate (candidate)", "1/t", CANDIDATE + " Engineering shear.", 2),
    "dissipation": ("ON_ELEMENTS/dissipation", 4, "dissipation", 1, "Dissipation (candidate)", "", CANDIDATE, 0),
}
#: record array -> (type, rows, trailing shape); the dataset in MODEL/LIMIT_ANALYSIS has the same name in upper case
GROUP_ARRAYS = {
    "resultant": ("<f8", "footings", (6,)), "footing_velocity": ("<f8", "footings", (6,)),
    "interior_sigma": ("<f8", "elements", (4, 6)), "interior_velocity": ("<f8", "nodes", (3,)),
    "interior_element_velocity": ("<f8", "elements", (10, 3)), "interior_footing_velocity": ("<f8", "footings", (6,)),
    "equilibrium_multiplier": ("<f8", "elements", (3,)),
    "apex_zero": ("<i8", None, (2,)), "apex_zero_dual": ("<f8", None, (6,)),
}
_FACE = ("strain_rate", "dissipation", "apex_zero", "apex_zero_dual", "interior_footing_velocity")
#: formulation -> (required arrays, optional arrays), contract 15.3 and 19.2.1
ARRAYS_OF = {
    contract.LOWER_ID: (("sigma", "resultant"), ("interior_sigma", "equilibrium_multiplier")),
    contract.CONTROL_ID: (("velocity", "footing_velocity"), ("interior_velocity", *_FACE)),
    contract.JUMP_ID: (("element_velocity", "footing_velocity"), ("interior_element_velocity", *_FACE)),
}
NODE_AXIS = {"element_velocity", "interior_element_velocity"}  # arrays with one row per node of an element: in file order


# --- writer ----------------------------------------------------------------------------------------------------------

def _int(node, name, value):
    node.attrs[name] = np.atleast_1d(np.asarray(value, dtype="<i4"))


def _series(group, name, values):
    """One step of a result, in the recorder's layout: DATA (1, ids, columns), compressed without loss."""
    data = np.asarray(values, dtype="<f8")[None]
    options = {"compression": "gzip", "compression_opts": 1, "shuffle": True} if data.nbytes >= 4096 else {}
    rows = max(1, min(data.shape[1], 2**20 // (8 * data.shape[2])))
    group.create_dataset(name, data=data, maxshape=(None, *data.shape[1:]), chunks=(1, rows, data.shape[2]), **options)


def _write_bucket(results, name, values):
    place, points, components, level, display, dimension, description, kind = BUCKETS[name]
    n = len(values)
    group = results.create_group(place + ("" if points == 0 else f"/{ELEMENT_BUCKET}"))
    for key, text in (("DISPLAY_NAME", display), ("DIMENSION", dimension), ("DESCRIPTION", description),
                      ("PARTITION_REDUCTION", "NONE")):
        files._write_text(group, key, text)
    _int(group, "TYPE", 0)
    _int(group, "DATA_TYPE", kind)
    if points == 0:
        group.attrs["COMPONENTS"] = components
    else:
        columns = group.create_group("COLUMN_MAP")
        columns.attrs["COMP_NAMES"] = "\n".join([components] * points)
        for key, value in _column_map(points, components, level).items():
            columns.create_dataset(key, data=value)
        _int(group, "NUM_COLUMNS", points * len(components.split(",")))
    group.create_dataset("ID", data=np.arange(1, n + 1, dtype="<i4").reshape(n, 1))
    _series(group, "DATA", values.reshape(n, -1))
    group.create_dataset("STEP", data=np.zeros(1, dtype="<i4"))
    group.create_dataset("TIME", data=np.zeros(1))


def _column_map(points, components, level):
    """One block per point. An element-level result has one block without a point."""
    gauss = np.arange(points) if level != 0 else [-1]
    table = {"LEVELS": [level] * points, "GAUSS_ID": gauss, "SECTION_TAG": [-1] * points, "FIBER_ID": [-1] * points,
             "NUM_COMP": [len(components.split(","))] * points, "MULTIPLICITY": [1] * points}
    return {key: np.asarray(value, dtype="<i4").reshape(points, 1) for key, value in table.items()}


def _write_info(root, run_id):
    info = root.create_group("INFO")
    for key, text in (("GENERATOR", "Ladruno"), ("SOLVER_NAME", "OpenSees"), ("STORED_PRECISION", "f64"),
                      ("RUN_ID", run_id or f"python-{uuid.uuid4().hex}"), ("RUN_ID_SCOPE", "user" if run_id else "process")):
        info.attrs[key] = text
    for key, value in (("FORMAT_VERSION", 1), ("FORMAT_MINOR_VERSION", MINOR), ("SOLVER_VERSION", [3, 5, 1]), ("SPATIAL_DIM", 3),
                       ("PARTITIONED", 0), ("PARTITION_ID", 0), ("NUM_PARTITIONS", 1)):
        _int(info, key, value)
    info.create_group("PROVENANCE")


def _write_model(stage, problem_arrays):
    nodes, tets = problem_arrays["nodes"], problem_arrays["tets"]
    group = stage.create_group("MODEL/NODES")
    group.create_dataset("ID", data=np.arange(1, len(nodes) + 1, dtype="<i4").reshape(-1, 1))
    group.create_dataset("COORDINATES", data=nodes)
    group = stage.create_group(f"MODEL/ELEMENTS/{ELEMENT_GROUP}")
    for key, value in ELEMENT_ATTRS.items():
        if isinstance(value, str):
            group.attrs[key] = value
        else:
            _int(group, key, value)
    rows = np.column_stack([np.arange(len(tets)), tets[:, FILE_ORDER]]) + 1
    group.create_dataset("CONNECTIVITY", data=rows.astype("<i4"))
    group.create_dataset("GLOBAL_GP_COORDS", data=nodes[tets[:, :4]].reshape(len(tets), 12))
    group.create_dataset("QUADRATURE/GP_PARAM", data=VERTICES)
    group.create_dataset("QUADRATURE/GP_WEIGHT", data=np.full(4, 1.0 / 24.0))


def _write_group(stage, problem, doc, arrays):
    group = stage.create_group("MODEL/LIMIT_ANALYSIS")
    _int(group, "LAYOUT_VERSION", LAYOUT_VERSION)
    _int(group, "RECORD_VERSION", doc["format_version"])
    _int(group, "N_FOOTINGS", len(problem["footings"]))
    form = contract.query_by_id(problem, doc["query_id"])["form"]
    for name, text in (("RECORD_ARRAYS", doc["arrays"]), ("PROBLEM_SHA256", doc["problem_sha256"]),
                       ("SOLVER_STATUS", doc["solver_status"]), ("RESULT_SHA256", doc["result_sha256"]),
                       ("PRODUCER_NAME", doc["producer"]["name"]), ("PRODUCER_VERSION", doc["producer"]["version"]),
                       ("SOLVER_NAME", doc["solver"]["name"]), ("SOLVER_VERSION", doc["solver"]["version"]),
                       ("PROBLEM_NAME", problem["name"]), ("QUERY_FORM", form),
                       ("UNITS_LENGTH", problem["units"]["length"]), ("UNITS_FORCE", problem["units"]["force"])):
        files._write_text(group, name, text)
    for name in ("value", "objective", "interior_value", "wall_time_s"):
        if doc.get(name) is not None and not (name == "objective" and doc["bound"] == "lower"):
            group.attrs[name.upper()] = np.float64(doc[name])
    settings = json.dumps(doc["solver"]["settings"], ensure_ascii=False, allow_nan=False).encode("utf-8")
    group.create_dataset("SOLVER_SETTINGS", data=np.array([settings], dtype=h5py.string_dtype("utf-8", len(settings))))
    for name in GROUP_ARRAYS:
        if name in arrays and len(arrays[name]):
            values = arrays[name][:, FILE_ORDER] if name in NODE_AXIS else arrays[name]
            group.create_dataset(name.upper(), data=values)


def _write_stage(stage, problem, problem_arrays, doc, arrays):
    _int(stage, "STEP", 0)
    stage.attrs["TIME"] = np.zeros(1)
    stage.attrs["KIND"] = "static"
    for name, key in STAGE_KEYS.items():
        stage.attrs[name] = doc[key]
    _write_model(stage, problem_arrays)
    results = stage.create_group("RESULTS")
    for name in ("ON_NODES", "ON_ELEMENTS", "ON_DOMAIN", "ON_REGIONS"):
        results.create_group(name)
    for name in BUCKETS:
        if name in arrays:
            _write_bucket(results, name, arrays[name][:, FILE_ORDER] if name in NODE_AXIS else arrays[name])
    _write_group(stage, problem, doc, arrays)


def _check_text(text):
    require(isinstance(text, str) and "\0" not in text, "h5_dtype", repr(text)[:80])
    require(len(text.encode("utf-8")) <= MAX_TEXT, "h5_shape", f"a text of more than {MAX_TEXT} bytes: {text[:40]!r}...")


def _check_record(doc):
    """What the file cannot hold is refused before anything is written. The contract leaves these types open."""
    for text in (*doc["producer"].values(), doc["solver"]["name"], doc["solver"]["version"]):
        _check_text(text)
    for name in ("wall_time_s", "interior_value"):
        if doc.get(name) is not None:
            contract._finite_number(doc[name], "h5_dtype")


def _check_array_name(name, query_id, formulation):
    """``<stem>.<query>.<formulation-id>.result.npz`` (contract 15), and a name that stays in its folder."""
    end = f".{query_id}.{formulation}.result.npz"
    clean = not set(name) & set('/\\:*?"<>|') and min(name, default="") >= " "
    require(clean and name.endswith(end) and name != end, "array_names", f"{name!r} is not <stem>{end}, or cannot name a file")


def _caseless(name):
    """The name with A to Z as a to z. Other letters stay, so that C++ can have the same rule without tables."""
    return name.encode("utf-8").lower()


def before_solving(path, problem, query_id, formulation, record_arrays):
    """All that can keep a result out of the file at ``path`` and is known before the solve. The engine calls this before it solves,
    and again before it writes. Gives the stages that stay, the name of the new one, and the name of the earlier result of the same
    query and formulation when that one has a value (else None). A refused file is left as it is."""
    for text in (query_id, problem["name"], *problem["units"].values(), record_arrays):
        _check_text(text)
    _check_array_name(record_arrays, query_id, formulation)
    stay, highest, valued = {}, 0, None
    if Path(path).exists():
        try:
            with files._open(path) as root:
                info = files._group(root, "INFO")
                require(_text(info, "GENERATOR") == "Ladruno", "h5_format")
                require(files._numbers(info, "FORMAT_VERSION", "<i4") == 1, "h5_version")
                require(files._numbers(info, "FORMAT_MINOR_VERSION", "<i4") <= MINOR, "h5_version", "a newer fork wrote this file")
                _no_links(root)
                for name in root:
                    if name == "INFO":
                        continue
                    require(STAGE.fullmatch(name), "h5_unknown", name)
                    group = files._item(files._group(root, name), "MODEL/LIMIT_ANALYSIS", h5py.Group)
                    require(files._numbers(group, "LAYOUT_VERSION", "<i4") == LAYOUT_VERSION, "h5_version", f"{name}: LAYOUT_VERSION")
                    require(_text(group, "PROBLEM_SHA256") == problem["problem_sha256"], "limit_problem", name)
                    highest = max(highest, int(STAGE.fullmatch(name)[1]))
                    if (_text(root[name], "LIMIT_QUERY_ID"), _text(root[name], "LIMIT_FORMULATION")) != (query_id, formulation):
                        stay[name] = _text(group, "RECORD_ARRAYS")
                    elif "VALUE" in group.attrs:
                        valued = name
                require(STAGE.fullmatch(f"MODEL_STAGE[{highest + 1}]"), "h5_unknown", "no number is left for a stage")
        except (ContractError, OSError) as error:
            fail("limit_target", f"{path} is not a results file of this problem, and is left as it is: {error}")
    for name, other in stay.items():
        require(_caseless(other) != _caseless(record_arrays), "array_names", f"{name} already has the name {other}")
    return list(stay), f"MODEL_STAGE[{highest + 1}]", valued


def _free_name(path):
    """``<name>.partial``, or ``.partial2``, ... : another file keeps its name."""
    number = 1
    while True:
        partial = Path(f"{path}.partial{number if number > 1 else ''}")
        try:
            partial.open("xb").close()
            return partial
        except FileExistsError:
            number += 1


def write_result(path, problem, problem_arrays, doc, arrays, run_id=None):
    """Put one result into ``<stem>.ladruno``, beside the results of the other queries and formulations of the problem. Gives the
    name of its stage, or None when a result without a value met an earlier one that has a value: then the file is not touched, and
    the caller has to report the status."""
    try:
        contract.validate_result(doc, arrays, problem, problem_arrays)
    except UnicodeEncodeError as error:  # half of a surrogate pair, which JSON can hold and UTF-8 cannot
        fail("h5_dtype", str(error))
    _check_record(doc)
    stay, new, valued = before_solving(path, problem, doc["query_id"], doc["formulation"], doc["arrays"])
    if valued and doc["value"] is None:
        return None
    partial = _free_name(path)
    try:
        with h5py.File(partial, "w") as root:
            _write_info(root, run_id)
            if stay:
                with h5py.File(path, "r") as source:
                    for name in stay:
                        source.copy(name, root)
            _write_stage(root.create_group(new), problem, problem_arrays, doc, arrays)
    except BaseException:
        partial.unlink()
        raise
    try:
        os.replace(partial, path)
    except OSError as error:
        raise OSError(f"cannot put the finished file in place of {path}; the complete result stays in {partial}") from error
    return new


# --- reader ----------------------------------------------------------------------------------------------------------

def _text(node, name, optional=False):
    """A text attribute. A present empty text counts as absent."""
    value = files._text(node, name, optional)
    require(value or optional, "h5_missing", f"{node.name}@{name} is empty")
    require(len(value.encode("utf-8")) <= MAX_TEXT, "h5_shape", f"{node.name}@{name}: more than {MAX_TEXT} bytes")
    return value


def _no_links(root):
    """A stage holds its objects itself: a soft link breaks when a stage is replaced, and one into another file when that moves."""
    def link(name, info):  # any value but None ends the walk; an exception would not come through the library unharmed
        return name if name.startswith(b"MODEL_STAGE[") and info.type != h5py.h5l.TYPE_HARD else None
    found = root.id.links.visit(link, info=True)
    require(found is None, "h5_storage", f"/{(found or b'').decode(errors='replace')} is a soft link or leads to another file")


def _stored(data):
    """Every value has its bytes in the file, and no filter that can lose a bit."""
    layout = data.id.get_create_plist()
    kind = data.id.get_type()
    if layout.get_layout() != h5py.h5d.CHUNKED:
        if kind.get_class() == h5py.h5t.STRING and kind.is_variable_str():  # the dataset itself holds only where its text is
            return layout.get_external_count() == 0 and data.id.get_storage_size() > 0
        return files._stored(data)
    filters = {layout.get_filter(i)[0] for i in range(layout.get_nfilters())}
    return filters <= {1, 2, 3} and data.id.get_num_chunks() == math.prod(-(-n // c) for n, c in zip(data.shape, data.chunks))


def _values(group, name, dtype, shape):
    """A numeric dataset of exactly this type and shape (``None`` leaves a dimension open, not empty), finite, as stored."""
    data = files._item(group, name, h5py.Dataset)
    files._names(data, (), ())
    require(data.id.get_type().equal(files.STORED_TYPES[dtype]), "h5_dtype", data.name)
    fits = data.shape is not None and len(data.shape) == len(shape) and all(
        n == want if want is not None else n > 0 for n, want in zip(data.shape, shape))
    require(fits, "h5_shape", f"{data.name}: {data.shape}, not {shape}")
    require(_stored(data), "h5_storage", data.name)
    values = data[()]
    require(dtype != "<f8" or np.isfinite(values).all(), "limit_nonfinite", data.name)
    return values


def _is(node, name, want):
    """An attribute with one prescribed value, text or int32."""
    return (_text(node, name, optional=want == "") if isinstance(want, str) else files._numbers(node, name, "<i4")) == want


def _read_settings(group):
    data = files._item(group, "SOLVER_SETTINGS", h5py.Dataset)
    files._names(data, (), ())
    require(data.id.get_type().get_class() == h5py.h5t.STRING, "h5_dtype", data.name)
    require(data.shape in ((), (1,)), "h5_shape", data.name)
    require(_stored(data), "h5_storage", data.name)
    text = data[()] if data.shape == () else data[0]
    try:
        text = text.decode("utf-8") if isinstance(text, bytes) else str(text)
        text.encode("utf-8")
    except UnicodeError:
        fail("h5_dtype", f"{data.name}: not UTF-8")
    require("\0" not in text, "h5_dtype", f"{data.name}: a zero byte inside the text")

    def unique(pairs):
        require(len({key for key, _ in pairs}) == len(pairs), "limit_settings", "a key occurs twice in one object")
        return dict(pairs)
    try:
        json.loads(text, object_pairs_hook=unique)
        settings = contract.strict_json_loads(text)
        contract.canonical_encode(settings)
    except ContractError as error:
        fail("limit_settings", str(error))
    except (ValueError, OverflowError, RecursionError) as error:  # not JSON, half a surrogate pair, too deep
        fail("limit_settings", f"{type(error).__name__}: {error}")
    return settings


def _read_model(stage):
    """The mesh in the contract's order: (nodes, tets)."""
    group = files._group(stage, "MODEL/NODES")
    files._names(group, (), {"ID", "COORDINATES"})
    nodes = _values(group, "COORDINATES", "<f8", (None, 3))
    ids = _values(group, "ID", "<i4", (len(nodes), 1))
    require(np.array_equal(ids[:, 0], np.arange(1, len(nodes) + 1)), "limit_mesh", f"{group.name}/ID is not 1 to {len(nodes)}")
    elements = files._group(stage, "MODEL/ELEMENTS")
    files._names(elements, (), {ELEMENT_GROUP})
    group = files._group(elements, ELEMENT_GROUP)
    files._names(group, ELEMENT_ATTRS, {"CONNECTIVITY", "GLOBAL_GP_COORDS", "QUADRATURE"})
    for name, want in ELEMENT_ATTRS.items():
        require(_is(group, name, want), "limit_mesh", f"{group.name}@{name}")
    rows = _values(group, "CONNECTIVITY", "<i4", (None, 11)).astype("<i8")
    require(np.array_equal(rows[:, 0], np.arange(1, len(rows) + 1)), "limit_mesh", f"the element ids are not 1 to {len(rows)}")
    tets = rows[:, 1:] - 1
    require(tets.min() >= 0 and tets.max() < len(nodes), "limit_mesh", "CONNECTIVITY names a node that does not exist")
    points = nodes[tets]
    edges = points[:, [b for _, b in contract.EDGES]] - points[:, [a for a, _ in contract.EDGES]]
    longest = np.sqrt((edges**2).sum(axis=2).max(axis=1))
    for position, (a, b) in enumerate(FILE_EDGES, start=4):
        gap = np.linalg.norm(points[:, position] - 0.5 * (points[:, a] + points[:, b]), axis=1)
        require((gap <= contract.TOLERANCES["TOL_GEOM_STRAIGHT"] * longest).all(), "limit_mesh",
                f"node {position + 1} of a row is not the midpoint of its vertices {a + 1} and {b + 1}: wrong node order")
    rule = files._group(group, "QUADRATURE")
    files._names(rule, (), {"GP_PARAM", "GP_WEIGHT"})
    require(np.array_equal(_values(rule, "GP_PARAM", "<f8", (4, 3)), VERTICES), "limit_mesh", "GP_PARAM: not the four vertices")
    _values(rule, "GP_WEIGHT", "<f8", (4,))
    if "GLOBAL_GP_COORDS" in group:
        world = _values(group, "GLOBAL_GP_COORDS", "<f8", (len(tets), 12))
        require(np.array_equal(world.reshape(-1, 4, 3), points[:, :4]), "limit_mesh", "GLOBAL_GP_COORDS: not the four vertices")
    return nodes, tets[:, FILE_ORDER]


def _read_bucket(results, name, n_rows):
    place, points, components, level, display, dimension, description, kind = BUCKETS[name]
    group = files._group(results, place)
    if points:
        files._names(group, (), {ELEMENT_BUCKET})
        group = files._group(group, ELEMENT_BUCKET)
    texts = {"DISPLAY_NAME": display, "DIMENSION": dimension, "DESCRIPTION": description, "PARTITION_REDUCTION": "NONE"}
    numbers = {"TYPE": 0, "DATA_TYPE": kind}
    width = len(components.split(","))
    if points:
        numbers["NUM_COLUMNS"] = width = points * width
    else:
        texts["COMPONENTS"] = components
    files._names(group, {*texts, *numbers}, {"ID", "DATA", "STEP", "TIME"} | ({"COLUMN_MAP"} if points else set()))
    for key, want in {**texts, **numbers}.items():
        require(_is(group, key, want), "limit_bucket", f"{group.name}@{key}")
    if points:
        columns = files._group(group, "COLUMN_MAP")
        table = _column_map(points, components, level)
        files._names(columns, {"COMP_NAMES"}, table)
        require(_is(columns, "COMP_NAMES", "\n".join([components] * points)), "limit_bucket", f"{columns.name}@COMP_NAMES")
        for key, want in table.items():
            require(np.array_equal(_values(columns, key, "<i4", want.shape), want), "limit_bucket", f"{columns.name}/{key}")
    ids = _values(group, "ID", "<i4", (n_rows, 1))
    require(np.array_equal(ids[:, 0], np.arange(1, n_rows + 1)), "limit_bucket", f"{group.name}/ID is not 1 to {n_rows}")
    for axis, dtype in (("STEP", "<i4"), ("TIME", "<f8")):
        require(not _values(group, axis, dtype, (1,)).any(), "limit_bucket", f"{group.name}/{axis} is not 0")
    return _values(group, "DATA", "<f8", (1, n_rows, width))[0]


def _read_arrays(stage, group, formulation, sizes):
    """The record's arrays of a result with a value, in the contract's shapes and node order."""
    results = files._group(stage, "RESULTS")
    required, optional = ARRAYS_OF[formulation]
    shapes = {"sigma": (-1, 4, 6), "strain_rate": (-1, 4, 6), "dissipation": (-1, 4), "velocity": (-1, 3),
              "element_velocity": (-1, 10, 3)}
    arrays = {}
    for name in (*required, *optional):
        if name in BUCKETS:
            if name in required or BUCKETS[name][0] in results:
                n_rows = sizes["nodes"] if name == "velocity" else sizes["elements"]
                arrays[name] = _read_bucket(results, name, n_rows).reshape(shapes[name])
            continue
        dtype, rows, trailing = GROUP_ARRAYS[name]
        if rows == "footings" and sizes["footings"] == 0:
            require(name.upper() not in group, "h5_unknown", f"{group.name}/{name.upper()} without a footing")
            if name in required:
                arrays[name] = np.zeros((0, *trailing))
        elif name in required or name.upper() in group:
            arrays[name] = _values(group, name.upper(), dtype, (sizes.get(rows), *trailing))
    for name in NODE_AXIS & set(arrays):
        arrays[name] = arrays[name][:, FILE_ORDER]
    # The pairs: an interior field is stored whole, and a dual belongs to a declared face.
    field = next((name for name in ("interior_velocity", "interior_element_velocity") if name in optional), None)
    if field in arrays and sizes["footings"] == 0:
        arrays["interior_footing_velocity"] = np.zeros((0, 6))
    for left, right in (((field, "interior_footing_velocity"), ("interior_footing_velocity", field)) if field else ()):
        require(left not in arrays or right in arrays, "h5_missing", f"{group.name}/{right.upper()}, the pair of {left.upper()}")
    if "apex_zero_dual" in arrays:
        require("apex_zero" in arrays, "h5_missing", f"{group.name}/APEX_ZERO, the face of APEX_ZERO_DUAL")
        require(len(arrays["apex_zero_dual"]) == len(arrays["apex_zero"]), "h5_shape", f"{group.name}/APEX_ZERO_DUAL")
    return arrays


def _read_stage(stage):
    """One result: (document, arrays, what the file repeats from the problem, mesh). Its hash is checked."""
    for name, want in (("KIND", "static"), ("STEP", 0), ("TIME", 0.0)):
        value = _text(stage, name) if name == "KIND" else files._numbers(stage, name, "<i4" if name == "STEP" else "<f8")
        require(value == want, "limit_stage", f"{stage.name}@{name} is {value!r}")
    files._names(stage, {"KIND", "STEP", "TIME", *STAGE_KEYS}, {"MODEL", "RESULTS"})
    files._names(files._group(stage, "MODEL"), (), {"NODES", "ELEMENTS", "LIMIT_ANALYSIS"})
    group = files._group(stage, "MODEL/LIMIT_ANALYSIS")
    require(files._numbers(group, "LAYOUT_VERSION", "<i4") == LAYOUT_VERSION, "h5_version", f"{group.name}@LAYOUT_VERSION")
    require(files._numbers(group, "RECORD_VERSION", "<i4") == contract.FORMAT_VERSION, "format_version")
    head = {key: _text(stage, name) for name, key in STAGE_KEYS.items()}
    require(head["bound"] in ("lower", "upper"), "bound", repr(head["bound"]))
    contract.validate_formulation(head["bound"], head["formulation"])
    texts = {name: _text(group, name) for name in GROUP_TEXTS}
    texts |= {name: _text(group, name, optional=True) for name in GROUP_TEXTS_EMPTY}
    numbers = {name: files._numbers(group, name, "<f8") if name in group.attrs else None for name in GROUP_NUMBERS}
    for name, value in numbers.items():
        require(value is None or math.isfinite(value), "limit_nonfinite", f"{group.name}@{name}")
    for name in ("PROBLEM_SHA256", "RESULT_SHA256"):
        require(SHA256.fullmatch(texts[name]), "hash_mismatch", f"{group.name}@{name} is not 64 lower-case hex digits")
    _check_array_name(texts["RECORD_ARRAYS"], head["query_id"], head["formulation"])
    require(texts["QUERY_FORM"] in contract.QUERY_FORMS, "query_form", repr(texts["QUERY_FORM"]))
    status = texts["SOLVER_STATUS"]
    has_value = status in contract.SOLVER_STATUS_WITH_VALUE
    require(has_value or status in contract.SOLVER_STATUS_NO_VALUE, "limit_status", repr(status))

    required, optional = ARRAYS_OF[head["formulation"]]
    mine = (*required, *optional)
    lower = head["bound"] == "lower"
    allowed = GROUP_NUMBERS - ({"OBJECTIVE"} if lower else {"INTERIOR_VALUE"})
    files._names(group, {"LAYOUT_VERSION", "RECORD_VERSION", "N_FOOTINGS", *GROUP_TEXTS, *GROUP_TEXTS_EMPTY, *allowed},
                 {"SOLVER_SETTINGS", *(name.upper() for name in mine if name in GROUP_ARRAYS)})
    results = files._group(stage, "RESULTS")
    files._names(results, (), {"ON_NODES", "ON_ELEMENTS", "ON_DOMAIN", "ON_REGIONS"})
    places = [BUCKETS[name][0] for name in mine if name in BUCKETS]
    for family in ("ON_NODES", "ON_ELEMENTS", "ON_DOMAIN", "ON_REGIONS"):
        files._names(files._group(results, family), (), {p.split("/")[1] for p in places if p.startswith(family)})

    nodes, tets = _read_model(stage)
    sizes = {"nodes": len(nodes), "elements": len(tets), "footings": files._numbers(group, "N_FOOTINGS", "<i4")}
    require(sizes["footings"] >= 0, "h5_shape", f"{group.name}@N_FOOTINGS")
    arrays = {}
    if has_value:
        require(numbers["VALUE"] is not None, "h5_missing", f"{group.name}@VALUE")
        require(lower or numbers["OBJECTIVE"] is not None, "h5_missing", f"{group.name}@OBJECTIVE")
        arrays = _read_arrays(stage, group, head["formulation"], sizes)
        require(("interior_sigma" in arrays) == (numbers["INTERIOR_VALUE"] is not None), "h5_missing",
                f"{group.name}: INTERIOR_SIGMA and INTERIOR_VALUE come together")
    else:
        left = [name for name in GROUP_NUMBERS - {"WALL_TIME_S"} if numbers[name] is not None]
        left += [name for name in group if name != "SOLVER_SETTINGS"] + [name for family in results for name in results[family]]
        require(not left, "limit_status", f"{status} has no value, but the stage holds {sorted(left)}")

    doc = {
        "format": contract.FORMAT_RESULT, "format_version": contract.FORMAT_VERSION, "arrays": texts["RECORD_ARRAYS"],
        "problem_sha256": texts["PROBLEM_SHA256"], "query_id": head["query_id"], "bound": head["bound"],
        "formulation": head["formulation"],
        "producer": {"name": texts["PRODUCER_NAME"], "version": texts["PRODUCER_VERSION"]},
        "solver": {"name": texts["SOLVER_NAME"], "version": texts["SOLVER_VERSION"], "settings": _read_settings(group)},
        "solver_status": status, "value": numbers["VALUE"],
        "objective": numbers["OBJECTIVE"] if not (lower and has_value) else -numbers["VALUE"],
        "wall_time_s": numbers["WALL_TIME_S"], "result_sha256": texts["RESULT_SHA256"],
    }
    if numbers["INTERIOR_VALUE"] is not None:
        doc["interior_value"] = numbers["INTERIOR_VALUE"]
    require(contract.document_hash(doc, arrays, "result_sha256") == doc["result_sha256"], "hash_mismatch", stage.name)
    shown = {"name": texts["PROBLEM_NAME"], "form": texts["QUERY_FORM"],
             "units": {"length": texts["UNITS_LENGTH"], "force": texts["UNITS_FORCE"]}, "n_footings": sizes["footings"]}
    return doc, arrays, shown, (nodes, tets)


def _compare_with_problem(doc, arrays, shown, mesh, problem, problem_arrays):
    require(doc["problem_sha256"] == problem["problem_sha256"], "limit_problem", "the results are of another problem")
    contract.validate_result(doc, arrays, problem, problem_arrays)
    for name, mine in zip(("nodes", "tets"), mesh):
        require(np.array_equal(mine, problem_arrays[name]), "limit_mesh", f"the {name} of the problem differ")
    want = {"name": problem["name"], "form": contract.query_by_id(problem, doc["query_id"])["form"], "units": problem["units"],
            "n_footings": len(problem["footings"])}
    require(shown == want, "limit_problem", f"{shown} repeats the problem wrongly, which says {want}")


def read_results(path, problem=None, problem_arrays=None):
    """Every result of ``<stem>.ladruno``: ``{stage name: (doc, arrays)}``, in the order of the stage numbers. With the problem,
    also its mesh, its hash and the contract's own ``validate_result`` are checked."""
    with files._open(path) as root:
        info = files._group(root, "INFO")
        require(_text(info, "GENERATOR") == "Ladruno", "h5_format", _text(info, "GENERATOR"))
        require(files._numbers(info, "FORMAT_VERSION", "<i4") == 1, "h5_version", "FORMAT_VERSION")
        require(files._numbers(info, "FORMAT_MINOR_VERSION", "<i4") >= MINOR, "h5_version", "FORMAT_MINOR_VERSION")
        for name, want in (("SPATIAL_DIM", 3), ("PARTITIONED", 0), ("STORED_PRECISION", "f64")):
            require(_is(info, name, want), "limit_stage", f"/INFO@{name}")
        files._names(root, (), set(root))
        names = [name for name in root if name != "INFO"]
        for name in names:
            require(STAGE.fullmatch(name), "h5_unknown", f"/{name}")
        require(names, "h5_missing", "no MODEL_STAGE")
        _no_links(root)
        results, seen, files_named = {}, set(), set()
        for name in sorted(names, key=lambda item: int(STAGE.fullmatch(item)[1])):
            doc, arrays, shown, mesh = _read_stage(files._group(root, name))
            key = (doc["query_id"], doc["formulation"])
            require(key not in seen, "limit_duplicate", f"{name}: {key} a second time")
            require(all(doc["problem_sha256"] == other["problem_sha256"] for other, _ in results.values()), "limit_problem",
                    f"{name} is of another problem than the stages before it")
            require(_caseless(doc["arrays"]) not in files_named, "array_names", f"{name}: {doc['arrays']} a second time")
            seen.add(key)
            files_named.add(_caseless(doc["arrays"]))
            if problem is not None:
                _compare_with_problem(doc, arrays, shown, mesh, problem, problem_arrays)
            results[name] = (doc, arrays)
    return results


def validate(path, problem=None, problem_arrays=None):
    """The first refusal as a list of one line, ``code: detail``, or an empty list."""
    try:
        read_results(path, problem, problem_arrays)
    except ContractError as error:
        return [str(error)]
    return []


# --- converter and command line --------------------------------------------------------------------------------------

def to_records(path, folder, problem=None, problem_arrays=None):
    """Write ``<name>.result.json`` and ``<name>.result.npz`` for every result, over files of the same names. Nothing is written
    unless all are accepted."""
    records = list(read_results(path, problem, problem_arrays).values())
    require(len({doc["arrays"].casefold() for doc, _ in records}) == len(records), "array_names",
            "two names differ only in the case of a letter, and would be one file on Windows")
    return [files.write_record(folder, doc["arrays"].removesuffix(".npz"), doc, arrays) for doc, arrays in records]


def load_problem(path):
    if str(path).endswith(".la.h5"):
        return files.read_problem(path)
    doc, arrays = contract.load_document(path)
    contract.validate_problem(doc, arrays)
    return doc, arrays


def main(argv):
    problem = (None, None)
    if "--problem" in argv[:-1]:
        at = argv.index("--problem")
        problem, argv = load_problem(argv[at + 1]), argv[:at] + argv[at + 2:]
    if len(argv) not in (2, 3) or argv[0] not in ("check", "to-record") or (argv[0] == "check" and len(argv) == 3):
        raise SystemExit(__doc__)
    source = Path(argv[1])
    if argv[0] == "check":
        for name, (doc, _) in read_results(source, *problem).items():
            number = "no number" if doc["value"] is None else f"estimate {doc['value']!r}"
            print(f"{name}  {doc['query_id']}  {doc['formulation']}  {doc['solver_status']}  {number}")
    else:
        for target in to_records(source, Path(argv[2]) if len(argv) == 3 else source.parent, *problem):
            print(target)
    if problem[0] is None:
        print("The mesh and the query were not compared with a problem file (--problem).")


if __name__ == "__main__":
    try:
        main(sys.argv[1:])
    except ContractError as error:
        raise SystemExit(f"refused: {error}") from error
    except OSError as error:  # no such file, or not an HDF5 file
        raise SystemExit(f"not read: {error}") from error
