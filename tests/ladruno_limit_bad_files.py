"""Malformed, and unusual but valid, problem files ``.la.h5`` for the limit-analysis engine's reader (WP-237f).

Every file starts from a valid problem and gets one edit (two in TWO_FAULTS, where the order of the reader's checks decides the
code). Its PROBLEM_SHA256 is rebuilt whenever the record can still be read, so that the intended code is the first one hit.

The engine and tests/limit_problem_file.py refuse every file of refused() by the same code and read every file of accepted().
"""

import copy
import warnings
from typing import Callable, NamedTuple, Optional

import h5py
import numpy as np
from h5py import h5a, h5d, h5s, h5t

import limit_problem_file as files
import test_limit_contract as contract

EDGES, FACETS = contract.EDGES, contract.FACET_VERTICES


# --- bases: valid records --------------------------------------------------------------------------------------------

def stored(stem):
    return contract.load_document(contract.DATA / f"{stem}.problem.json")


def sealed(doc, arrays):
    doc["problem_sha256"] = contract.document_hash(doc, arrays, "problem_sha256")
    return doc, arrays


def base_support():
    doc, arrays = stored("vm_plate_shear.m0")
    arrays["t1"][:] = 0.0
    doc["queries"] = [{"id": "s", "form": "support", "restrained": [[0, 5]], "direction": [[0.0, -1.0, 0, 0, 0, 0]]}]
    return sealed(doc, arrays)


def base_fixed():
    doc, arrays = stored("vm_plate_shear.m0")
    doc["queries"] = [{"id": "f", "form": "fixed_components", "restrained": [[0, 5]], "fixed": [[0, 1, 0.25], [0, 3, -0.0]],
                       "direction": [[1.0, 0, 0, 0, 0, 0]]}]
    return sealed(doc, arrays)


def base_halfspace():
    """The slip block as a half space: every kind of DOMAIN entry, a second region without a name, unused."""
    doc, arrays = stored("vm_slip_block.m0")
    doc["domain"] = {"target": "halfspace", "truncation_sets": ["foot1", "base", "foot0"], "symmetry_sets": ["wall0", "wall1"],
                     "ground": {"axis": "y", "coordinate": -0.0}, "exterior_load_free": False}
    doc["regions"].append({"name": "", "criterion": "drucker_prager", "k": 0.0, "alpha": 0.1, "b0": [0.0, 0.0, -2.0], "b1": [0.0] * 3})
    return sealed(doc, arrays)


def small_mesh(vertices, tets, kind="fixed"):
    """A problem on a few tetrahedra: mid-edge nodes numbered in the order met, one boundary set of every exterior facet."""
    nodes, middle, rows = [list(map(float, v)) for v in vertices], {}, []
    for tet in tets:
        row = list(tet)
        for a, b in EDGES:
            key = (min(tet[a], tet[b]), max(tet[a], tet[b]))
            if key not in middle:
                middle[key] = len(nodes)
                nodes.append([0.5 * (p + q) for p, q in zip(nodes[key[0]], nodes[key[1]])])
            row.append(middle[key])
        rows.append(row)
    owners = {}
    for e, tet in enumerate(tets):
        for f, local in enumerate(FACETS):
            owners.setdefault(frozenset(tet[v] for v in local), []).append([e, f])
    exterior = sorted(v[0] for v in owners.values() if len(v) == 1)
    n = len(exterior)
    nodes = np.array(nodes, dtype="<f8")
    arrays = {"nodes": nodes, "tets": np.array(rows, dtype="<i8"), "element_region": np.zeros(len(rows), dtype="<i8"),
              "facets": np.array(exterior, dtype="<i8"), "facet_set": np.zeros(n, dtype="<i8"), "t0": np.zeros((n, 3, 3)),
              "t1": np.zeros((n, 3, 3))}
    doc = {"format": "ladruno-limit-problem", "format_version": 0, "arrays": "small.problem.npz", "name": "small",
           "units": {"length": "m", "force": "kN"}, "conventions": copy.deepcopy(contract.CONVENTIONS),
           "domain": {"target": "box", "truncation_sets": [], "symmetry_sets": [], "ground": None, "exterior_load_free": True},
           "length_scale": float(np.linalg.norm(nodes.max(axis=0) - nodes.min(axis=0))),
           "regions": [{"name": "soil", "criterion": "von_mises", "k": 1.0, "b0": [0.0] * 3, "b1": [0.0, 0.0, -1.0]}],
           "boundary_sets": [{"name": "all", "kind": kind}], "footings": [],
           "queries": [{"id": "q", "form": "ray", "restrained": [], "F0": [], "F1": []}]}
    return sealed(doc, arrays)


UNIT = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0.2, 0.2, 1.0], [0.2, 0.2, -1.0]]
TWO = [[0, 1, 2, 3], [0, 2, 1, 4]]  # one on each side of z = 0


def base_twelve_sets():
    """One set per facet, so the indexed group holds 10 and 11, which HDF5 lists before 2."""
    doc, arrays = stored("vm_plate_shear.m0")
    old = doc["boundary_sets"]
    doc["boundary_sets"] = [dict(old[s], name=f"{old[s]['name']}_{i}") for i, s in enumerate(arrays["facet_set"])]
    arrays["facet_set"] = np.arange(12, dtype="<i8")
    return sealed(doc, arrays)


BASES = {
    "plate": lambda: stored("vm_plate_shear.m0"),       # footing, two traction sets, ray
    "dp": lambda: stored("dp_uniaxial_tension.m0"),     # Drucker-Prager, three symmetry sets, no footing
    "slip": lambda: stored("vm_slip_block.m0"),         # footing with three sets, five restrained components
    "ground": lambda: stored("vm_ground_patch_halfspace.m0"),  # halfspace, no footing
    "support": base_support, "fixed": base_fixed, "half": base_halfspace, "two": lambda: small_mesh(UNIT, TWO),
    "twelve": base_twelve_sets,
}


# --- edits on the open file ------------------------------------------------------------------------------------------

def attr(where, name, value, dtype=None):
    def edit(root):
        root[where].attrs.create(name, value, dtype=dtype)
    return edit


def drop(where, name=None):
    def edit(root):
        if name is None:
            del root[where]
        else:
            del root[where].attrs[name]
    return edit


def data(where, change):
    """Replace a dataset by change(its array)."""
    def edit(root):
        new = change(root[where][()])
        del root[where]
        root.create_dataset(where, data=new)
    return edit


def cells(where, *changes):
    """Set single entries of a dataset: (index, value)."""
    def change(array):
        for index, value in changes:
            array[index] = value
        return array
    return data(where, change)


def new(where, value, dtype=None):
    def edit(root):
        root.create_dataset(where, data=np.array(value, dtype=dtype))
    return edit


def group(where, **attrs):
    def edit(root):
        item = root.create_group(where)
        for name, value in attrs.items():
            item.attrs[name] = value
    return edit


def raw_text(where, name, payload, pad=h5t.STR_NULLTERM, length_one=True, utf8=False):
    """A fixed-length string as Ladruno_Hdf5.h writes it: NULLTERM, and no room for the terminator."""
    def edit(root):
        kind = h5t.C_S1.copy()
        kind.set_size(len(payload))
        kind.set_strpad(pad)
        kind.set_cset(h5t.CSET_UTF8 if utf8 else h5t.CSET_ASCII)
        node = root[where]
        if name in node.attrs:
            del node.attrs[name]
        space = h5s.create_simple((1,)) if length_one else h5s.create(h5s.SCALAR)
        value = np.frombuffer(payload, dtype=f"S{len(payload)}").reshape((1,) if length_one else ())
        h5a.create(node.id, name.encode(), kind, space).write(value, mtype=kind)
    return edit


def both(*edits):
    def edit(root):
        for item in edits:
            item(root)
    return edit


def replace_arrays(make):
    """Put the mesh of another record into the file."""
    def edit(root):
        _, arrays = make()
        for name, table in (("MESH", files.MESH_ARRAYS), ("LOADS", files.LOAD_ARRAYS)):
            for dataset, (key, dtype, _) in table.items():
                del root[name][dataset]
                root[name].create_dataset(dataset, data=arrays[key].astype(dtype))
    return edit


def rename(where, target):
    return lambda root: root.move(where, target)


def second_query(**changes):
    """Copy /QUERIES/0 to /QUERIES/1 and change attributes."""
    def edit(root):
        root.copy("/QUERIES/0", "/QUERIES/1")
        for name, value in changes.items():
            root["/QUERIES/1"].attrs[name] = value
    return edit


def invert(e):
    """Exchange local vertices 2 and 3 of element e, with their mid-edge nodes (contract 3.1)."""
    def change(tets):
        tets[e] = tets[e][[0, 1, 3, 2, 4, 8, 7, 6, 5, 9]]
        return tets
    return data("/MESH/TETS", change)


def reverse_facets(root):
    for name in ("/MESH/FACETS", "/MESH/FACET_SET", "/LOADS/T0", "/LOADS/T1"):
        data(name, lambda a: a[::-1].copy())(root)


def facet_rows(keep):
    def edit(root):
        for name in ("/MESH/FACETS", "/MESH/FACET_SET", "/LOADS/T0", "/LOADS/T1"):
            data(name, lambda a: a[keep(len(a))].copy())(root)
    return edit


def split_mid_node(root):
    """Element 0 gets its own copy of the mid-edge node of its first edge, which its neighbour shares."""
    tets, nodes = root["/MESH/TETS"][()], root["/MESH/NODES"][()]
    tets[0, 4] = len(nodes)
    data("/MESH/TETS", lambda _: tets)(root)
    data("/MESH/NODES", lambda a: np.vstack([a, a[root["/MESH/TETS"][1, 4]]]))(root)


def scale_nodes(factor):
    return data("/MESH/NODES", lambda a: a * factor)


def alias_facet(root):
    """A row (e, f) becomes (e - 1, f + 4): another pair, the same number 4 e + f, and still in order."""
    rows = root["/MESH/FACETS"][()].tolist()
    for i, (e, f) in enumerate(rows):
        other = rows[:i] + [[e - 1, f + 4]] + rows[i + 1:]
        if e > 0 and other == sorted(other):
            return data("/MESH/FACETS", lambda _: np.array(other, dtype="<i8"))(root)
    raise ValueError("no row to replace")


NAN, INF = float("nan"), float("inf")
I4, I8, F8 = np.int32, "<i8", "<f8"
ZERO6 = np.zeros((1, 6))
far = UNIT[:4] + [[0, 0, 5], [1, 0, 5], [0, 1, 5], [0.2, 0.2, 6.0]]
tiny = UNIT[:4] + [[0, 0, 0], [1e-31, 0, 0], [0, 1e-31, 0], [0, 0, 1e-31]]
flat = UNIT[:3] + [[0.2, 0.2, 1.0], [0.4, 0.4, 0.0]]
thin = UNIT[:4] + [[0.2, 0.2, -1e-11]]

BAD = [
    # file, code, base, edit, note
    ("h5_format", "h5_format", "plate", attr("/", "FORMAT", "ladruno-particles"), ""),
    ("h5_version", "h5_version", "plate", attr("/", "FORMAT_VERSION", I4(2)), ""),
    ("format_version", "format_version", "plate", attr("/", "RECORD_VERSION", I4(1)), "RECORD_VERSION has the contract's code"),

    ("h5_unknown_root_attr", "h5_unknown", "plate", attr("/", "COMMENT", "x"), ""),
    ("h5_unknown_root_item", "h5_unknown", "plate", group("/RESULTS"), ""),
    ("h5_unknown_mesh_attr", "h5_unknown", "plate", attr("/MESH", "N", I4(1)), "/MESH has no attributes"),
    ("h5_unknown_mesh_item", "h5_unknown", "plate", new("/MESH/EXTRA", [1.0]), ""),
    ("h5_unknown_region_attr", "h5_unknown", "plate", attr("/REGIONS/0", "COHESION", 1.0), ""),
    ("h5_unknown_group_attr", "h5_unknown", "plate", attr("/REGIONS", "COUNT", I4(1)), "an attribute on an indexed group"),
    ("h5_unknown_fixed_in_ray", "h5_unknown", "plate", new("/QUERIES/0/FIXED_VALUES", [1.0]), "a name of another form"),
    ("h5_unknown_table_without_footing", "h5_unknown", "dp", new("/QUERIES/0/F0", ZERO6),
     "with n_f = 0 the tables are not among the names"),
    ("h5_unknown_empty_table_without_footing", "h5_unknown", "dp", new("/QUERIES/0/F0", np.zeros((0, 6))),
     "not h5_shape: the name is refused before the rows are counted"),

    ("h5_missing_hash", "h5_missing", "plate", drop("/", "PROBLEM_SHA256"), ""),
    ("h5_missing_tets", "h5_missing", "plate", drop("/MESH/TETS"), ""),
    ("h5_missing_loads", "h5_missing", "plate", drop("/LOADS"), ""),
    ("h5_missing_k", "h5_missing", "plate", drop("/REGIONS/0", "K"), ""),
    ("h5_missing_record_arrays", "h5_missing", "plate", drop("/", "RECORD_ARRAYS"), ""),
    ("h5_missing_half_ground", "h5_missing", "ground", drop("/DOMAIN", "GROUND_COORDINATE"), ""),
    ("h5_missing_fixed_values", "h5_missing", "fixed", drop("/QUERIES/0/FIXED_VALUES"), ""),
    ("h5_missing_f1", "h5_missing", "plate", drop("/QUERIES/0/F1"), ""),
    ("h5_missing_group_for_dataset", "h5_missing", "plate", both(drop("/MESH/NODES"), group("/MESH/NODES")),
     "an object of the wrong kind counts as absent"),
    ("h5_missing_dataset_for_group", "h5_missing", "plate", both(drop("/REGIONS"), new("/REGIONS", [1.0])), ""),
    ("h5_missing_dataset_for_child", "h5_missing", "plate", both(drop("/REGIONS/0"), new("/REGIONS/0", [1.0])), ""),

    ("h5_dtype_f4_nodes", "h5_dtype", "plate", data("/MESH/NODES", lambda a: a.astype("<f4")), ""),
    ("h5_dtype_i4_tets", "h5_dtype", "plate", data("/MESH/TETS", lambda a: a.astype("<i4")), ""),
    ("h5_dtype_u8_tets", "h5_dtype", "plate", data("/MESH/TETS", lambda a: a.astype("<u8")), "unsigned"),
    ("h5_dtype_big_endian", "h5_dtype", "plate", data("/MESH/NODES", lambda a: a.astype(">f8")), ""),
    ("h5_dtype_big_endian_vector", "h5_dtype", "plate", attr("/REGIONS/0", "B0", np.zeros(3, ">f8")), ""),
    ("h5_dtype_i8_version", "h5_dtype", "plate", attr("/", "FORMAT_VERSION", np.int64(1)), ""),
    ("h5_dtype_f4_length", "h5_dtype", "plate", attr("/", "LENGTH_SCALE", np.float32(1.0)), ""),
    ("h5_dtype_integer_length", "h5_dtype", "plate", attr("/", "LENGTH_SCALE", I4(1)), "an integer is not cast"),
    ("h5_dtype_number_name", "h5_dtype", "plate", attr("/", "NAME", 3), ""),
    ("h5_dtype_bool_flag", "h5_dtype", "plate", attr("/DOMAIN", "EXTERIOR_LOAD_FREE", np.bool_(True)), "an H5T_ENUM of int8"),
    ("h5_dtype_bad_utf8_fixed", "h5_dtype", "plate", raw_text("/", "NAME", b"caf\xe9", utf8=True), "Latin-1 bytes"),
    ("h5_dtype_overlong_utf8", "h5_dtype", "plate", raw_text("/", "NAME", b"a\xc0\xafb", utf8=True), "overlong form"),
    ("h5_dtype_surrogate_utf8", "h5_dtype", "plate", raw_text("/", "NAME", b"a\xed\xa0\x80b", utf8=True), "a UTF-16 surrogate"),

    ("h5_shape_nodes", "h5_shape", "plate", data("/MESH/NODES", lambda a: a[:, :2]), ""),
    ("h5_shape_flat_tets", "h5_shape", "plate", data("/MESH/TETS", lambda a: a.ravel()), "the rank counts"),
    ("h5_shape_rows_t0", "h5_shape", "plate", data("/LOADS/T0", lambda a: a[1:]), ""),
    ("h5_shape_rows_region", "h5_shape", "plate", data("/MESH/ELEMENT_REGION", lambda a: a[1:]), ""),
    ("h5_shape_no_rows", "h5_shape", "plate", data("/MESH/TETS", lambda a: a[:0]), "a dataset without rows is left out"),
    ("h5_shape_empty_restrained", "h5_shape", "plate", new("/QUERIES/0/RESTRAINED", np.zeros((0, 2), dtype=I8)), ""),
    ("h5_shape_b0", "h5_shape", "plate", attr("/REGIONS/0", "B0", np.zeros(2)), ""),
    ("h5_shape_b0_matrix", "h5_shape", "plate", attr("/REGIONS/0", "B0", np.zeros((1, 3))), ""),
    ("h5_shape_length", "h5_shape", "plate", attr("/", "LENGTH_SCALE", np.ones(2)), ""),
    ("h5_shape_null_space", "h5_shape", "plate", attr("/", "NAME", h5py.Empty("S1")), "an H5S_NULL dataspace"),
    ("h5_shape_two_names", "h5_shape", "plate", attr("/", "NAME", np.array([b"a", b"b"])), ""),
    ("h5_shape_table_rows", "h5_shape", "plate", data("/QUERIES/0/F1", lambda a: np.vstack([a, a])), "rows are the footings"),
    ("h5_shape_fixed_rows", "h5_shape", "fixed", data("/QUERIES/0/FIXED_VALUES", lambda a: a[:1]), ""),

    ("h5_index_gap", "h5_index", "plate", rename("/REGIONS/0", "/REGIONS/1"), ""),
    ("h5_index_leading_zero", "h5_index", "plate", rename("/REGIONS/0", "/REGIONS/00"), ""),
    ("h5_index_name", "h5_index", "plate", rename("/QUERIES/0", "/QUERIES/q"), ""),
    ("h5_index_empty_group", "h5_index", "dp", group("/FOOTINGS"), "a group without children is left out"),
    ("h5_index_truncation", "h5_index", "plate", new("/DOMAIN/TRUNCATION_SETS", [99], I8), ""),
    ("h5_index_negative", "h5_index", "plate", new("/DOMAIN/SYMMETRY_SETS", [-1], I8), ""),

    ("conventions_sign", "conventions", "plate", attr("/CONVENTIONS", "SIGN", "compression_positive"), ""),
    ("conventions_voigt", "conventions", "plate", attr("/CONVENTIONS", "VOIGT", "xx,yy,zz,yz,zx,xy"), ""),
    ("query_form", "query_form", "plate", attr("/QUERIES/0", "FORM", "pushover"), ""),
    ("domain_target_flag", "domain_target", "plate", attr("/DOMAIN", "EXTERIOR_LOAD_FREE", I4(2)), ""),

    ("length_scale_zero", "length_scale", "plate", attr("/", "LENGTH_SCALE", 0.0), ""),
    ("length_scale_nan", "length_scale", "plate", attr("/", "LENGTH_SCALE", NAN), ""),
    ("length_scale_long", "length_scale", "plate", attr("/", "LENGTH_SCALE", 1e4), "against L_ref"),
    ("length_scale_short", "length_scale", "plate", attr("/", "LENGTH_SCALE", 1e-4), ""),
    ("regions", "regions", "plate", drop("/REGIONS"), "not h5_missing"),
    ("criterion_reserved", "criterion_reserved", "plate", attr("/REGIONS/0", "CRITERION", "tresca"), ""),
    ("criterion", "criterion", "plate", attr("/REGIONS/0", "CRITERION", "hoek_brown"), ""),
    ("strength_nan", "strength", "plate", attr("/REGIONS/0", "K", NAN), ""),
    ("strength_zero_von_mises", "strength", "plate", attr("/REGIONS/0", "K", 0.0), ""),
    ("strength_alpha", "strength", "dp", attr("/REGIONS/0", "ALPHA", 0.6), "above 1/sqrt(3)"),
    ("strength_alpha_zero", "strength", "dp", attr("/REGIONS/0", "ALPHA", 0.0), ""),
    ("strength_negative_dp", "strength", "dp", attr("/REGIONS/0", "K", -1.0), ""),
    ("body_force", "body_force", "plate", attr("/REGIONS/0", "B1", np.array([0.0, INF, 0.0])), ""),
    ("unknown_key_alpha", "unknown_key", "plate", attr("/REGIONS/0", "ALPHA", 0.1), "von_mises with ALPHA"),
    ("unknown_key_footing", "unknown_key", "plate", attr("/BOUNDARY_SETS/0", "FOOTING", I4(0)), "FOOTING on a fixed set"),
    ("missing_key_alpha", "missing_key", "dp", drop("/REGIONS/0", "ALPHA"), "drucker_prager without ALPHA"),
    ("missing_key_footing", "missing_key", "plate", drop("/BOUNDARY_SETS/1", "FOOTING"), ""),
    ("value_range_k", "value_range", "plate", attr("/REGIONS/0", "K", 1e-31), ""),
    ("value_range_k_dp", "value_range", "dp", attr("/REGIONS/0", "K", 1e31), ""),
    ("value_range_alpha", "value_range", "dp", attr("/REGIONS/0", "ALPHA", 1e-31), ""),
    ("value_range_small_body", "value_range", "plate", both(scale_nodes(1e-31), attr("/", "LENGTH_SCALE", 1e-31)), "L_ref"),
    ("value_range_overflow", "value_range", "plate", both(scale_nodes(1e200), attr("/", "LENGTH_SCALE", 1e200)),
     "the square of L_ref overflows"),
    ("footing_x_ref_nan", "footing_x_ref", "plate", attr("/FOOTINGS/0", "X_REF", np.array([NAN, 0, 0])), ""),
    ("footing_x_ref_far", "footing_x_ref", "plate", attr("/FOOTINGS/0", "X_REF", np.array([2e3, 0, 0])), ""),
    ("interface_law_reserved", "interface_law_reserved", "plate", attr("/FOOTINGS/0", "INTERFACE_LAW", "no_tension"), ""),
    ("interface_law", "interface_law", "plate", attr("/FOOTINGS/0", "INTERFACE_LAW", "glued"), ""),
    ("boundary_sets", "boundary_sets", "plate", drop("/BOUNDARY_SETS"), "not h5_missing"),
    ("boundary_set_name", "boundary_set_name", "plate", attr("/BOUNDARY_SETS/4", "NAME", "base"), ""),
    ("boundary_set_name_empty", "boundary_set_name", "plate",
     both(drop("/BOUNDARY_SETS/4", "NAME"), drop("/BOUNDARY_SETS/5", "NAME")), "two sets without NAME are both named ''"),
    ("boundary_kind_reserved", "boundary_kind_reserved", "plate", attr("/BOUNDARY_SETS/0", "KIND", "interface"), ""),
    ("boundary_kind", "boundary_kind", "plate", attr("/BOUNDARY_SETS/0", "KIND", "roller"), ""),
    ("boundary_footing", "boundary_footing", "plate", attr("/BOUNDARY_SETS/1", "FOOTING", I4(1)), ""),
    ("boundary_footing_negative", "boundary_footing", "plate", attr("/BOUNDARY_SETS/1", "FOOTING", I4(-1)), ""),
    ("footing_without_set", "footing_without_set", "plate",
     both(group("/FOOTINGS/1", NAME="second", X_REF=np.zeros(3), INTERFACE_LAW="bonded"),
          data("/QUERIES/0/F0", lambda a: np.vstack([a, a])), data("/QUERIES/0/F1", lambda a: np.vstack([a, a]))), ""),
    ("domain_target", "domain_target", "plate", attr("/DOMAIN", "TARGET", "sphere"), ""),
    ("domain_symmetry", "domain_symmetry", "ground", new("/DOMAIN/SYMMETRY_SETS", [0], I8), "a fixed set"),
    ("domain_truncation_box", "domain_truncation", "plate", new("/DOMAIN/TRUNCATION_SETS", [0], I8), ""),
    ("domain_truncation_box_ground", "domain_truncation", "plate",
     both(attr("/DOMAIN", "GROUND_AXIS", "y"), attr("/DOMAIN", "GROUND_COORDINATE", 1.0)), "a box with a ground plane"),
    ("domain_truncation_none", "domain_truncation", "ground", drop("/DOMAIN/TRUNCATION_SETS"), ""),
    ("domain_ground_absent", "domain_ground", "ground",
     both(drop("/DOMAIN", "GROUND_AXIS"), drop("/DOMAIN", "GROUND_COORDINATE")), ""),
    ("domain_ground_axis", "domain_ground", "ground", attr("/DOMAIN", "GROUND_AXIS", "Z"), "case counts"),
    ("domain_ground_nan", "domain_ground", "ground", attr("/DOMAIN", "GROUND_COORDINATE", NAN), ""),

    ("array_non_finite_nodes", "array_non_finite", "plate", cells("/MESH/NODES", ((26, 2), NAN)), ""),
    ("array_non_finite_t0", "array_non_finite", "plate", cells("/LOADS/T0", ((0, 0, 0), INF)), ""),
    ("array_non_finite_t1", "array_non_finite", "plate", cells("/LOADS/T1", ((11, 2, 2), NAN)), ""),
    ("tet_index_high", "tet_index", "plate", cells("/MESH/TETS", ((5, 9), 27)), ""),
    ("tet_index_negative", "tet_index", "plate", cells("/MESH/TETS", ((0, 0), -1)), ""),
    ("tet_index_wide", "tet_index", "plate", cells("/MESH/TETS", ((0, 0), 2 ** 32)), "0 after a cast to 32 bits"),
    ("tet_index_repeated", "tet_index", "plate", cells("/MESH/TETS", ((0, 9), 17)), "a node twice in element 0"),
    ("orphan_node", "orphan_node", "plate", data("/MESH/NODES", lambda a: np.vstack([a, [[0.5, 0.5, 0.25]]])), ""),
    ("element_region", "element_region", "plate", cells("/MESH/ELEMENT_REGION", (3, 1)), ""),
    ("element_region_negative", "element_region", "plate", cells("/MESH/ELEMENT_REGION", (3, -1)), ""),
    ("element_degenerate_thin", "element_degenerate", "two", replace_arrays(lambda: small_mesh(thin, TWO)), "V / h^3 = 6e-13"),
    ("element_degenerate_tiny", "element_degenerate", "two",
     replace_arrays(lambda: small_mesh(tiny, [[0, 1, 2, 3], [4, 5, 6, 7]])), "h = 1e-31 L_ref"),
    ("element_orientation", "element_orientation", "plate", invert(0), ""),
    ("element_orientation_flat", "element_orientation", "two", replace_arrays(lambda: small_mesh(flat, TWO)),
     "volume exactly 0, by any route"),
    ("element_curved", "element_curved", "plate",
     data("/MESH/NODES", lambda a: np.vstack([a[:14], a[14:15] + 1e-6, a[15:]])), ""),
    ("mesh_nonconforming_edge", "mesh_nonconforming", "plate", split_mid_node, "two mid-edge nodes on one edge"),
    ("mesh_nonconforming_fold", "mesh_nonconforming", "two",
     replace_arrays(lambda: small_mesh(UNIT[:4] + [[0.3, 0.3, 0.8]], [[0, 1, 2, 3], [0, 1, 2, 4]])), "both owners on one side"),
    ("mesh_nonconforming_three", "mesh_nonconforming", "two",
     replace_arrays(lambda: small_mesh(UNIT + [[0.3, 0.3, 0.8]], TWO + [[0, 1, 2, 5]])), "three owners of a facet"),
    ("facets_order", "facets_order", "plate", reverse_facets, ""),
    ("facets_mismatch_missing", "facets_mismatch", "plate", facet_rows(lambda n: np.arange(1, n)), ""),
    ("facets_mismatch_twice", "facets_mismatch", "plate", facet_rows(lambda n: np.r_[0, np.arange(n)]), "equal rows are in order"),
    ("facets_mismatch_interior", "facets_mismatch", "plate", cells("/MESH/FACETS", ((1, 1), 2)), ""),
    ("facets_mismatch_wild", "facets_mismatch", "plate", cells("/MESH/FACETS", ((11, 0), 2 ** 40)), "no index check of its own"),
    ("facet_set", "facet_set", "plate", cells("/MESH/FACET_SET", (0, 6)), ""),
    ("facet_set_negative", "facet_set", "plate", cells("/MESH/FACET_SET", (0, -1)), ""),
    ("boundary_set_empty", "boundary_set_empty", "plate", group("/BOUNDARY_SETS/6", NAME="unused", KIND="free"), ""),
    ("traction_on_other_kind", "traction_on_other_kind", "plate", cells("/LOADS/T0", ((3, 0, 0), 1.0)), "on a fixed facet"),
    ("traction_on_footing", "traction_on_other_kind", "plate", cells("/LOADS/T1", ((4, 2, 2), 1e-320)), "a denormal on a footing"),
    ("symmetry_not_planar_normal", "symmetry_not_planar", "plate",
     both(attr("/BOUNDARY_SETS/4", "KIND", "symmetry"), cells("/MESH/FACET_SET", (8, 4))), "z = 0 and z = 1 in one set"),
    ("symmetry_not_planar_offset", "symmetry_not_planar", "two",
     both(replace_arrays(lambda: small_mesh(far, [[0, 1, 2, 3], [4, 5, 6, 7]])), attr("/BOUNDARY_SETS/0", "KIND", "symmetry"),
          group("/BOUNDARY_SETS/1", NAME="rest", KIND="fixed"), cells("/MESH/FACET_SET", (slice(None), 1), (3, 0), (7, 0)),
          attr("/", "LENGTH_SCALE", 6.0)), "two parallel planes, equal normals"),

    ("queries", "queries", "plate", drop("/QUERIES"), "not h5_missing"),
    ("query_id_empty", "query_id", "plate", attr("/QUERIES/0", "ID", ""), ""),
    ("query_id_twice", "query_id", "plate", second_query(), ""),
    ("query_restrained_component", "query_restrained", "plate", new("/QUERIES/0/RESTRAINED", [[0, 6]], I8), ""),
    ("query_restrained_footing", "query_restrained", "dp", new("/QUERIES/0/RESTRAINED", [[0, 0]], I8), "no footing"),
    ("query_restrained_twice", "query_restrained", "slip", cells("/QUERIES/0/RESTRAINED", ((1, 1), 1)), ""),
    ("query_shape", "query_shape", "plate", cells("/QUERIES/0/F0", ((0, 0), NAN)), "a number that is not finite"),
    ("query_restrained_load_ray", "query_restrained_load", "plate", new("/QUERIES/0/RESTRAINED", [[0, 0]], I8), ""),
    ("query_restrained_load_fixed", "query_restrained_load", "fixed", cells("/QUERIES/0/FIXED_COMPONENTS", ((0, 1), 5)),
     "a restrained component fixed at 0.25"),
    ("query_no_reference_load", "query_no_reference_load", "plate",
     both(data("/LOADS/T1", np.zeros_like), data("/QUERIES/0/F1", np.zeros_like)), ""),
    ("query_no_reference_load_fixed", "query_no_reference_load", "fixed",
     both(data("/LOADS/T1", np.zeros_like), data("/QUERIES/0/DIRECTION", np.zeros_like)), ""),
    ("query_fixed_twice", "query_fixed", "fixed", cells("/QUERIES/0/FIXED_COMPONENTS", ((1, 1), 1)), ""),
    ("query_fixed_component", "query_fixed", "fixed", cells("/QUERIES/0/FIXED_COMPONENTS", ((1, 1), 6)), ""),
    ("query_fixed_nan", "query_fixed", "fixed", cells("/QUERIES/0/FIXED_VALUES", (1, NAN)), ""),
    ("query_fixed_direction", "query_fixed_direction", "fixed", cells("/QUERIES/0/FIXED_COMPONENTS", ((1, 1), 0)), ""),
    ("query_support_needs_footing", "query_support_needs_footing", "dp", attr("/QUERIES/0", "FORM", "support"), ""),
    ("query_zero_direction", "query_zero_direction", "support", data("/QUERIES/0/DIRECTION", np.zeros_like), ""),
    ("query_support_reference_load_t1", "query_support_reference_load", "support", cells("/LOADS/T1", ((0, 0, 1), 1.0)), ""),
    ("query_support_reference_load_b1", "query_support_reference_load", "support",
     attr("/REGIONS/0", "B1", np.array([0.0, -1.0, 0.0])), ""),

    # codes that another file has already, from another place in the file
    ("h5_missing_format", "h5_missing", "plate", drop("/", "FORMAT"), "a file of another program"),
    ("h5_missing_mesh", "h5_missing", "plate", drop("/MESH"), ""),
    ("h5_unknown_loads_item", "h5_unknown", "plate", new("/LOADS/T2", [1.0]), ""),
    ("h5_missing_conventions", "h5_missing", "plate", drop("/CONVENTIONS"), ""),
    ("h5_unknown_conventions_attr", "h5_unknown", "plate", attr("/CONVENTIONS", "UNITS", "SI"), ""),
    ("h5_missing_voigt", "h5_missing", "plate", drop("/CONVENTIONS", "VOIGT"), ""),
    ("h5_index_sets_gap", "h5_index", "plate", rename("/BOUNDARY_SETS/2", "/BOUNDARY_SETS/6"), ""),
    ("h5_unknown_set_attr", "h5_unknown", "plate", attr("/BOUNDARY_SETS/0", "NORMAL", np.zeros(3)), ""),
    ("h5_missing_domain", "h5_missing", "plate", drop("/DOMAIN"), ""),
    ("h5_unknown_domain_attr", "h5_unknown", "plate", attr("/DOMAIN", "GROUND", "z"), ""),
    ("h5_missing_target", "h5_missing", "plate", drop("/DOMAIN", "TARGET"), ""),
    ("h5_missing_ground_axis", "h5_missing", "ground", drop("/DOMAIN", "GROUND_AXIS"), "the other half of the ground plane"),
    ("h5_dtype_number_length_label", "h5_dtype", "plate", attr("/", "UNITS_LENGTH", 1.0), ""),
    ("h5_dtype_number_force_label", "h5_dtype", "plate", attr("/", "UNITS_FORCE", 1.0), ""),
    ("h5_missing_form", "h5_missing", "plate", drop("/QUERIES/0", "FORM"), ""),
    ("query_shape_fixed", "query_shape", "fixed", cells("/QUERIES/0/DIRECTION", ((0, 2), INF)), ""),
    ("query_restrained_load_direction", "query_restrained_load", "fixed", cells("/QUERIES/0/DIRECTION", ((0, 5), 1.0)), ""),
    ("query_shape_support", "query_shape", "support", cells("/QUERIES/0/DIRECTION", ((0, 2), NAN)), ""),
    ("query_restrained_load_support", "query_restrained_load", "support", cells("/QUERIES/0/DIRECTION", ((0, 5), 1.0)), ""),
    ("facets_mismatch_alias", "facets_mismatch", "plate", alias_facet, "the same 4 e + f as the right row, with f above 3"),
    ("facets_mismatch_alias_below", "facets_mismatch", "plate", cells("/MESH/FACETS", (7, [4, -1])),
     "[3, 3] as [4, -1]: an index that Python reads as facet 3 of the next element (#1719)"),
]

KEEP_HASH = [  # the edit IS the hash, so it is not rebuilt
    ("hash_mismatch_name", "hash_mismatch", "plate", attr("/", "NAME", "another name"), ""),
    ("hash_mismatch_zeros", "hash_mismatch", "plate", attr("/", "PROBLEM_SHA256", "0" * 64), ""),
    ("hash_mismatch_empty", "hash_mismatch", "plate", attr("/", "PROBLEM_SHA256", ""), "no rule on the 64 digits of its own"),
    ("hash_mismatch_one_bit", "hash_mismatch", "plate", cells("/LOADS/T1", ((0, 0, 1), np.nextafter(1.0, 2.0))), "one bit of T1"),
    ("hash_mismatch_upper_case", "hash_mismatch", "plate",
     lambda root: root.attrs.__setitem__("PROBLEM_SHA256", root.attrs["PROBLEM_SHA256"].upper()), "the digits are lower case"),
]

TWO_FAULTS = [
    ("two_format_version", "h5_format", "plate", both(attr("/", "FORMAT", "x"), attr("/", "FORMAT_VERSION", I4(2))), ""),
    ("two_version_unknown", "h5_version", "plate", both(attr("/", "FORMAT_VERSION", I4(2)), attr("/", "COMMENT", "x")), ""),
    ("two_unknown_missing", "h5_unknown", "plate", both(attr("/", "COMMENT", "x"), drop("/MESH")), ""),
    ("two_typo", "h5_unknown", "plate", rename("/MESH/NODES", "/MESH/NODE"), "a misspelled name is unknown before it is missing"),
    ("two_dtype_shape", "h5_dtype", "plate", data("/MESH/NODES", lambda a: a[:, :2].astype("<f4")), "dataset: type before shape"),
    ("two_attr_dtype_shape", "h5_dtype", "plate", attr("/", "LENGTH_SCALE", np.ones(2, "<f4")), "number: type before shape"),
    ("two_text_shape_dtype", "h5_shape", "plate", attr("/", "NAME", np.array([1, 2])), "text: shape before type"),
    ("two_nodes_tets", "h5_shape", "plate", both(data("/MESH/NODES", lambda a: a[:, :2]), drop("/MESH/TETS")), ""),
    ("two_rows_t1_missing", "h5_missing", "plate", both(data("/LOADS/T0", lambda a: a[1:]), drop("/LOADS/T1")),
     "the rows are compared after all seven datasets were read"),
    ("two_conventions_region", "conventions", "plate",
     both(attr("/CONVENTIONS", "SIGN", "x"), drop("/REGIONS/0", "K")), ""),
    ("two_mesh_conventions", "h5_dtype", "plate",
     both(drop("/CONVENTIONS"), data("/MESH/TETS", lambda a: a.astype("<i4"))), "the arrays are read before the conventions"),
    ("two_index_region", "h5_index", "plate",
     both(group("/REGIONS/2"), drop("/REGIONS/0", "K")), "the names of all children before the contents of the first"),
    ("two_footing_set", "h5_missing", "plate",
     both(drop("/FOOTINGS/0", "X_REF"), attr("/BOUNDARY_SETS/0", "COLOUR", "x")), "FOOTINGS are read before BOUNDARY_SETS"),
    ("two_length_query", "h5_dtype", "plate",
     both(attr("/", "LENGTH_SCALE", np.float32(1)), attr("/QUERIES/0", "FORM", "x")), ""),
    ("two_form_names", "query_form", "plate",
     both(attr("/QUERIES/0", "FORM", "x"), attr("/QUERIES/0", "COLOUR", "x")), "the form before the names of the query"),
    ("two_form_hash_absent", "query_form", "plate", both(attr("/QUERIES/0", "FORM", "x"), drop("/", "PROBLEM_SHA256")), ""),
    ("two_form_nan", "query_form", "plate", both(attr("/QUERIES/0", "FORM", "x"), cells("/MESH/NODES", ((0, 0), NAN))),
     "the layout of the whole file before any rule of the contract"),
    ("two_hash_absent_curved", "h5_missing", "plate",
     both(drop("/", "PROBLEM_SHA256"), cells("/MESH/NODES", ((14, 0), 0.6))), ""),
    ("two_length_criterion", "length_scale", "plate",
     both(attr("/", "LENGTH_SCALE", -1.0), attr("/REGIONS/0", "CRITERION", "tresca")), ""),
    ("two_strength_body_force", "body_force", "plate",
     both(attr("/REGIONS/0", "K", -1.0), attr("/REGIONS/0", "B0", np.array([NAN, 0, 0]))), "k is finite, so b0 comes before k > 0"),
    ("two_body_force_alpha", "body_force", "plate",
     both(attr("/REGIONS/0", "ALPHA", 0.1), attr("/REGIONS/0", "B0", np.array([NAN, 0, 0]))), ""),
    ("two_alpha_strength", "unknown_key", "plate", both(attr("/REGIONS/0", "ALPHA", 0.1), attr("/REGIONS/0", "K", -1.0)), ""),
    ("two_footing_region", "value_range", "plate",
     both(attr("/REGIONS/0", "K", 1e31), attr("/FOOTINGS/0", "INTERFACE_LAW", "glued")), ""),
    ("two_name_kind", "boundary_set_name", "plate",
     both(attr("/BOUNDARY_SETS/5", "NAME", "z0"), attr("/BOUNDARY_SETS/0", "KIND", "roller")), ""),
    ("two_symmetry_box", "domain_symmetry", "plate", new("/DOMAIN/SYMMETRY_SETS", [0], I8), "before the box rule"),
    ("two_domain_nan", "domain_target", "plate",
     both(attr("/DOMAIN", "TARGET", "sphere"), cells("/MESH/NODES", ((0, 0), NAN))), ""),
    ("two_orphan_region", "orphan_node", "plate",
     both(data("/MESH/NODES", lambda a: np.vstack([a, [[0.5, 0.5, 0.25]]])), cells("/MESH/ELEMENT_REGION", (0, 9))), ""),
    ("two_region_curved", "element_region", "plate",
     both(cells("/MESH/NODES", ((14, 0), 0.6)), cells("/MESH/ELEMENT_REGION", (0, 9))), ""),
    ("two_range_length", "value_range", "plate", scale_nodes(1e-31), "L_ref before the ratio with LENGTH_SCALE"),
    ("two_far_element", "footing_x_ref", "plate",
     both(attr("/FOOTINGS/0", "X_REF", np.array([2e3, 0, 0])), invert(0)), ""),
    ("two_curved_0_inverted_3", "element_curved", "plate", both(cells("/MESH/NODES", ((8, 2), 1e-6)), invert(3)),
     "the lowest element decides, not the kind of fault"),
    ("two_inverted_0_curved_3", "element_orientation", "plate", both(cells("/MESH/NODES", ((26, 2), 1.001)), invert(0)), ""),
    ("two_repeated_3_inverted_0", "element_orientation", "plate",
     both(cells("/MESH/TETS", ((3, 9), 20)), invert(0)), "a repeated node in a later element waits"),
    ("two_element_t0", "element_orientation", "plate", both(invert(5), cells("/LOADS/T0", ((0, 0, 0), NAN))),
     "T0 and T1 are tested after the mesh"),
    ("two_t0_order", "array_non_finite", "plate", both(reverse_facets, cells("/LOADS/T0", ((0, 0, 0), NAN))), ""),
    ("two_order_set", "facets_order", "plate", both(reverse_facets, cells("/MESH/FACET_SET", (0, 9))), ""),
    ("two_set_empty", "facet_set", "plate", cells("/MESH/FACET_SET", (7, 9)), "set 2 keeps facet 11; the range comes first"),
    ("two_empty_traction", "boundary_set_empty", "plate",
     both(group("/BOUNDARY_SETS/6", NAME="unused", KIND="free"), cells("/LOADS/T0", ((3, 0, 0), 1.0))), ""),
    ("two_traction_query", "traction_on_other_kind", "plate",
     both(cells("/LOADS/T0", ((3, 0, 0), 1.0)), attr("/QUERIES/0", "ID", "")), ""),
    ("two_ids_load", "query_id", "plate",
     both(second_query(), data("/LOADS/T1", np.zeros_like), data("/QUERIES/0/F1", np.zeros_like)), "ids of all queries first"),
    ("two_restrained_shape", "query_restrained", "plate",
     both(new("/QUERIES/0/RESTRAINED", [[0, 6]], I8), cells("/QUERIES/0/F0", ((0, 0), NAN))), ""),
    ("two_fixed_direction_nan", "query_fixed_direction", "fixed",
     both(cells("/QUERIES/0/FIXED_COMPONENTS", ((0, 1), 0)), cells("/QUERIES/0/FIXED_VALUES", (1, NAN))), "entry by entry"),
]
TWO_FAULTS_KEEP = [
    ("two_query_hash", "query_id", "plate", attr("/QUERIES/0", "ID", ""), "the hash is the last rule of all"),
    ("two_curved_hash", "element_curved", "plate", cells("/MESH/NODES", ((14, 0), 0.6)), ""),
]


def fork_encoding(root):
    """Every attribute as SRC/recorder/Ladruno_Hdf5.h writes it: length 1, and strings NULLTERM without a terminator."""
    nodes = [root]
    root.visititems(lambda _, item: nodes.append(item))
    for node in nodes:
        for name, value in list(node.attrs.items()):
            if isinstance(value, str):
                raw_text(node.name, name, value.encode())(root)
            elif np.ndim(value) == 0:
                node.attrs[name] = np.array([value])


def linked_nodes(root):
    with h5py.File(f"{root.filename}.nodes.h5", "w") as other:
        other["x"] = root["/MESH/NODES"][()]
    del root["/MESH/NODES"]
    root["/MESH/NODES"] = h5py.ExternalLink(f"{root.filename}.nodes.h5", "/x")


GOOD = [
    *((f"good_{name}", name, lambda root: None, "the base of other files") for name in BASES),
    ("good_fork_encoding", "half", fork_encoding, "as Ladruno_Hdf5.h writes attributes"),
    ("good_external_link", "plate", linked_nodes, "NODES is a link into another HDF5 file beside this one"),
    ("good_utf8", "plate", both(attr("/", "NAME", "zapata n\u00b01 \u03c6=30\u00b0 \U0001d11e"), attr("/", "UNITS_LENGTH", "\u00b5m")),
     "variable-length UTF-8 with 2, 3 and 4 byte characters"),
    ("good_utf8_fixed", "plate", raw_text("/", "NAME", "Ca\u00f1ar".encode()), "UTF-8 bytes under the ASCII character set"),
    ("good_space_padded", "plate", raw_text("/", "NAME", b"soil    ", pad=h5t.STR_SPACEPAD), "reads as 'soil'"),
    ("good_space_padded_zero", "plate", raw_text("/", "NAME", b"soil\0  ", pad=h5t.STR_SPACEPAD),
     "blanks go first, then the zeros before them: 'soil'"),
    ("good_trailing_blanks", "plate", raw_text("/", "NAME", b"soil  ", pad=h5t.STR_NULLPAD), "blanks are kept: 'soil  '"),
    ("good_null_inside_terminated", "plate", raw_text("/", "NAME", b"ab\0cd"), "NULLTERM: reads as 'ab'"),
    ("good_no_labels", "plate", both(drop("/", "NAME"), drop("/", "UNITS_LENGTH"), drop("/", "UNITS_FORCE"),
                                              drop("/REGIONS/0", "NAME"), drop("/BOUNDARY_SETS/3", "NAME")), "absent reads as ''"),
    ("good_empty_label_present", "plate", attr("/", "NAME", ""), "a variable-length '' (the C library returns a NULL pointer)"),
    ("good_negative_zero", "plate",
     both(data("/MESH/NODES", lambda a: np.where(a == 0.0, -0.0, a)), data("/LOADS/T0", lambda a: -a),
          attr("/REGIONS/0", "B0", np.array([-0.0, 0.0, -0.0]))), "same hash as good_plate"),
    ("good_truncation_twice", "ground", data("/DOMAIN/TRUNCATION_SETS", lambda a: np.r_[a, a[:1]]), "a set listed twice has no rule against it"),
    ("good_zero_k_dp", "dp", attr("/REGIONS/0", "K", -0.0), "k = -0.0 is 0"),
    ("good_soft_link", "support", both(drop("/LOADS/T1"), lambda root: root.__setitem__("/LOADS/T1", h5py.SoftLink("/LOADS/T0"))),
     "T1 is a soft link to T0; links that resolve are followed"),
]


def t_junction():
    """The facet (0, 1, 2) of element 0 is not split on the other side, where two elements share the mid-edge node of (0, 1)."""
    doc, arrays = small_mesh(UNIT[:4], [[0, 1, 2, 3]])
    nodes, tets = arrays["nodes"].tolist(), arrays["tets"].tolist()
    m, low = tets[0][4], len(nodes)
    nodes.append([0.2, 0.2, -1.0])
    other = [[0, 2, m, low], [m, 2, 1, low]]
    middle = {(min(tets[0][a], tets[0][b]), max(tets[0][a], tets[0][b])): tets[0][4 + i] for i, (a, b) in enumerate(EDGES)}
    for tet in other:
        row = list(tet)
        for a, b in EDGES:
            key = (min(tet[a], tet[b]), max(tet[a], tet[b]))
            if key not in middle:
                middle[key] = len(nodes)
                nodes.append([0.5 * (p + q) for p, q in zip(nodes[key[0]], nodes[key[1]])])
            row.append(middle[key])
        tets.append(row)
    owners = {}
    for e, tet in enumerate(tets):
        for f, local in enumerate(FACETS):
            owners.setdefault(frozenset(tet[v] for v in local), []).append([e, f])
    exterior = sorted(v[0] for v in owners.values() if len(v) == 1)
    n = len(exterior)
    arrays = {"nodes": np.array(nodes), "tets": np.array(tets, dtype="<i8"), "element_region": np.zeros(3, dtype="<i8"),
              "facets": np.array(exterior, dtype="<i8"), "facet_set": np.zeros(n, dtype="<i8"), "t0": np.zeros((n, 3, 3)),
              "t1": np.zeros((n, 3, 3))}
    return doc, arrays


def low_level_type(where, name, kind, value):
    """An attribute or dataset of an exact HDF5 type; `value` is written from its own native bytes."""
    def edit(root):
        node, old = root[where], name in root[where].attrs
        if old:
            del node.attrs[name]
        h5a.create(node.id, name.encode(), kind, h5s.create(h5s.SCALAR)).write(value, mtype=kind)
    return edit


def odd_float(root):
    nodes = root["/MESH/NODES"][()]
    del root["/MESH/NODES"]
    kind = h5t.IEEE_F64LE.copy()
    kind.set_ebias(1000)
    h5d.create(root["/MESH"].id, b"NODES", kind, h5s.create_simple(nodes.shape))


def enum_regions(root):
    size = len(root["/MESH/ELEMENT_REGION"])
    del root["/MESH/ELEMENT_REGION"]
    root.create_dataset("/MESH/ELEMENT_REGION", data=np.zeros(size, dtype="<i8"), dtype=h5py.enum_dtype({"soil": 0}, basetype="<i8"))


def gzip_nodes(root):
    nodes = root["/MESH/NODES"][()]
    del root["/MESH/NODES"]
    root.create_dataset("/MESH/NODES", data=nodes, compression="gzip")


def unwritten(where, rows=None, kind=None):
    """A contiguous dataset in place of `where` that was created and never written. HDF5 stores nothing for it."""
    def edit(root):
        old = root[where]
        shape = (rows or old.shape[0], *old.shape[1:])
        stored_type = old.id.get_type() if kind is None else h5t.py_create(np.dtype(kind))
        del root[where]
        h5d.create(root.id, where.encode(), stored_type, h5s.create_simple(shape))
    return edit


def chunked(where):
    """The right values in chunks, without a filter."""
    def edit(root):
        values = root[where][()]
        del root[where]
        root.create_dataset(where, data=values, chunks=(4, *values.shape[1:]))
    return edit


def short_chunk(rows):
    """NODES as one chunk that holds 8 bytes. HDF5 calls it allocated and does not look at its size."""
    def edit(root):
        del root["/MESH/NODES"]
        nodes = root.create_dataset("/MESH/NODES", shape=(rows, 3), dtype="<f8", chunks=(rows, 3))
        nodes.id.write_direct_chunk((0, 0), b"12345678")
    return edit


def wrapped_nodes(root):
    """3 * 8 * rows is 16 in 64 bits. HDF5 stores 16 bytes and calls the dataset complete."""
    del root["/MESH/NODES"]
    space = h5s.create_simple((2**64 // 3 + 1, 3))
    nodes = h5d.create(root.id, b"/MESH/NODES", h5t.IEEE_F64LE, space)
    space.select_hyperslab((0, 0), (1, 1))
    nodes.write(h5s.create_simple((1,)), space, np.zeros(1))


def tagged():
    kind = h5t.create(h5t.OPAQUE, 4)
    kind.set_tag(b"colour")
    return kind


def strange_attribute(where, name, kind):
    """An attribute of a type that h5py cannot convert, without a value."""
    def edit(root):
        del root[where].attrs[name]
        h5a.create(root[where].id, name.encode(), kind, h5s.create(h5s.SCALAR))
    return edit


def virtual_nodes(root):
    del root["/MESH/NODES"]
    layout = h5py.VirtualLayout(shape=(120_000_000, 3), dtype="<f8")
    layout[:4] = h5py.VirtualSource("nowhere.h5", "x", shape=(4, 3), dtype="<f8")
    root["/MESH"].create_virtual_dataset("NODES", layout)


def external_nodes(root):
    shape = root["/MESH/NODES"].shape
    del root["/MESH/NODES"]
    root.create_dataset("/MESH/NODES", shape=shape, dtype="<f8", external=[("values.raw", 0, h5py.h5f.UNLIMITED)])


def compact_nodes(root):
    nodes = root["/MESH/NODES"][()]
    del root["/MESH/NODES"]
    layout = h5py.h5p.create(h5py.h5p.DATASET_CREATE)
    layout.set_layout(h5d.COMPACT)
    h5d.create(root.id, b"/MESH/NODES", h5t.IEEE_F64LE, h5s.create_simple(nodes.shape), dcpl=layout).write(h5s.ALL, h5s.ALL, nodes)


def shared_mid_node():
    """Two tetrahedra that touch where the middles of two of their edges fall together, with one node for both."""
    points = [[-1, 0, 0], [1, 0, 0], [0, 1, 1], [0, -1, 1], [0, -1, 0], [0, 1, 0], [1, 0, -1], [-1, 0, -1]]
    doc, arrays = small_mesh(points, [[0, 1, 2, 3], [4, 5, 6, 7]])
    tets = arrays["tets"]
    gone, kept = int(tets[1, 4]), int(tets[0, 4])
    tets[1, 4] = kept
    arrays["tets"] = tets - (tets > gone)
    arrays["nodes"] = np.delete(arrays["nodes"], gone, axis=0)
    return doc, arrays


def tilted_roller(root):
    """Two loose tetrahedra on one roller. The second plane is turned by 9e-10, less than the tolerance for a normal; of its three
    vertices only the last one is farther from the first plane than 1e-9 of the span."""
    first = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0.2, 0.2, 1.0]])
    second = first + [0, 1.5, 0]
    second[:, 2] += 2.2e-9 + 0.9e-9 * first[:, 0]
    doc, arrays = small_mesh(np.vstack([first, second]).tolist(), [[0, 1, 2, 3], [4, 5, 6, 7]])
    arrays["facet_set"] = np.array([1 if f == 3 else 0 for _, f in arrays["facets"]], dtype="<i8")
    replace_arrays(lambda: (doc, arrays))(root)
    group("/BOUNDARY_SETS/1", NAME="roller", KIND="symmetry")(root)


def idle_load(root):
    """A second region with a body force and without elements."""
    root.copy("/REGIONS/0", "/REGIONS/1")
    root["/REGIONS/1"].attrs["B1"] = np.array([0.0, -1.0, 0.0])


def no_rows_in_chunks(root):
    del root["/MESH/NODES"]
    root.create_dataset("/MESH/NODES", shape=(0, 3), maxshape=(None, 3), dtype="<f8", chunks=(4, 3))


def dangling(where, target="/nowhere"):
    def edit(root):
        if where in root:
            del root[where]
        root[where] = h5py.SoftLink(target)
    return edit


def low_precision_tets(root):
    tets = root["/MESH/TETS"][()]
    del root["/MESH/TETS"]
    h5d.create(root["/MESH"].id, b"TETS", low_precision(h5t.STD_I64LE, 40), h5s.create_simple(tets.shape)).write(h5s.ALL, h5s.ALL, tets)


def low_precision(kind, bits):
    kind = kind.copy()
    kind.set_precision(bits)
    return kind


def sequence(where, name, values):
    """One variable-length sequence (H5T_VLEN) in place of a number or a 3-vector."""
    def edit(root):
        kind = h5py.vlen_dtype(np.dtype("<f8"))
        value = np.empty((), dtype=kind)
        value[()] = np.array(values, dtype="<f8")
        root[where].attrs.create(name, value, shape=(), dtype=kind)
    return edit


ODD = [  # accepted or not understood by the first version of limit_problem_file.py
    ("odd_attribute_on_dataset", "h5_unknown", "plate", attr("/MESH/NODES", "UNITS", "m"),
     "page 1: an unknown name is refused, attribute or item. The reader never looks at the attributes of a dataset"),
    ("odd_big_endian_scalar", "h5_dtype", "plate", attr("/", "LENGTH_SCALE", np.array(1.0, ">f8"), ">f8"),
     "page 1: little-endian. h5py turns a scalar attribute into a native number, so its dtype test passes"),
    ("odd_big_endian_scalar_version", "h5_dtype", "plate", attr("/", "FORMAT_VERSION", np.array(1, ">i4"), ">i4"), "likewise"),
    ("odd_enum_attribute", "h5_dtype", "plate",
     attr("/", "FORMAT_VERSION", 1, h5py.enum_dtype({"ONE": 1}, basetype="<i4")), "an H5T_ENUM over int32 is not an int32"),
    ("odd_enum_dataset", "h5_dtype", "plate", enum_regions, "likewise over int64"),
    ("odd_array_type", "h5_dtype", "plate", attr("/REGIONS/0", "B0", np.zeros(3), np.dtype((F8, (3,)))),
     "a scalar of type H5T_ARRAY[3] instead of three values"),
    ("odd_sequence_vector", "h5_dtype", "plate", sequence("/REGIONS/0", "B0", [0.0, 0.0, 0.0]),
     "a scalar of type H5T_VLEN with three values, which h5py hands back as an array"),
    ("odd_sequence_number", "h5_dtype", "plate", sequence("/", "LENGTH_SCALE", [1.0]), "likewise with one value"),
    ("odd_precision_attribute", "h5_dtype", "plate",
     low_level_type("/", "FORMAT_VERSION", low_precision(h5t.STD_I32LE, 24), np.array(1, dtype="<i4")),
     "a 4-byte integer of 24 bits: h5py looks at the size, H5Tequal at the precision too"),
    ("odd_precision_dataset", "h5_dtype", "plate", low_precision_tets, "an 8-byte integer of 40 bits"),
    ("odd_float_layout", "h5_dtype", "plate", odd_float, "an 8-byte float with another exponent bias"),
    ("odd_bad_utf8_variable", "h5_dtype", "plate",
     attr("/", "NAME", b"caf\xe9", h5py.string_dtype("utf-8")), "the same bytes as h5_dtype_bad_utf8_fixed, variable length"),
    ("odd_dangling_dataset", "h5_missing", "plate", dangling("/MESH/NODES"), "a soft link to nothing"),
    ("odd_dangling_group", "h5_missing", "plate", dangling("/REGIONS"), ""),
    ("odd_dangling_optional", "h5_missing", "plate", dangling("/FOOTINGS"), ""),
    ("odd_self_link", "h5_missing", "plate", dangling("/MESH/NODES", "/MESH/NODES"), "a soft link to itself"),
    ("odd_self_link_group", "h5_missing", "plate", dangling("/REGIONS", "/REGIONS"), ""),
    ("odd_self_link_optional", "h5_missing", "slip", dangling("/QUERIES/0/RESTRAINED", "/QUERIES/0/RESTRAINED"), ""),
    ("odd_time_text", "h5_dtype", "plate", strange_attribute("/", "NAME", h5t.UNIX_D32LE), "the type before the value"),
    ("odd_time_number", "h5_dtype", "plate", strange_attribute("/", "LENGTH_SCALE", h5t.UNIX_D32LE), ""),
    ("odd_opaque_text", "h5_dtype", "plate", strange_attribute("/", "NAME", tagged()), ""),
    ("odd_opaque_number", "h5_dtype", "plate", strange_attribute("/REGIONS/0", "K", tagged()), ""),
    # Amendment 7 and page 1, after the review by another model family: what a small file may make a reader do.
    ("odd_gzip", "h5_storage", "plate", gzip_nodes, "a filter: the values can be far larger than the file"),
    ("odd_chunked", "h5_storage", "plate", chunked("/MESH/NODES"), "sound values, but the size of a chunk cannot be trusted"),
    ("odd_chunked_load", "h5_storage", "plate", chunked("/LOADS/T1"), ""),
    ("odd_short_chunk", "h5_storage", "plate", short_chunk(27), "the right shape with 8 of its 648 bytes"),
    ("odd_short_chunk_crash", "h5_storage", "plate", short_chunk(43_000), "reading it ended the process"),
    ("odd_short_chunk_memory", "h5_storage", "plate", short_chunk(100_000_000), "2.4 GB in 32 KB"),
    ("odd_wraps_around", "h5_storage", "plate", wrapped_nodes, "the product of the shape has to be exact"),
    ("odd_never_written", "h5_storage", "plate", unwritten("/MESH/NODES", 120_000_000), "3 GB stated in 30 KB"),
    ("odd_never_written_lone", "h5_storage", "plate", unwritten("/MESH/ELEMENT_REGION", 2**50),
     "the storage of a dataset before its rows are compared with those of another"),
    ("odd_never_written_load", "h5_storage", "plate", unwritten("/LOADS/T0"), "the right shape, never written: a reader would see zeros"),
    ("odd_never_written_list", "h5_storage", "ground", unwritten("/DOMAIN/TRUNCATION_SETS", 300_000_000), "nothing else bounds this list"),
    ("odd_never_written_restrained", "h5_storage", "slip", unwritten("/QUERIES/0/RESTRAINED", 120_000_000), ""),
    ("odd_virtual", "h5_storage", "plate", virtual_nodes, "a virtual dataset reports its storage as allocated"),
    ("odd_external", "h5_storage", "plate", external_nodes, "and so does one whose values lie in another file"),
    ("odd_storage_dtype", "h5_dtype", "plate", unwritten("/MESH/NODES", 120_000_000, kind=">f8"), "type and shape before storage"),
    ("odd_storage_rows", "h5_shape", "plate", unwritten("/QUERIES/0/F0", 2**50), "n_f is known, so the rows are part of the shape"),
    ("odd_zero_in_name", "h5_dtype", "plate", raw_text("/", "NAME", b"ab\0cd", pad=h5t.STR_NULLPAD), "no text holds a zero byte"),
    ("odd_zero_in_query_id", "h5_dtype", "plate", raw_text("/QUERIES/0", "ID", b"q\0x", pad=h5t.STR_NULLPAD),
     "both interpreters would show 'q'"),
    ("odd_zero_in_kind", "h5_dtype", "plate", raw_text("/BOUNDARY_SETS/0", "KIND", b"fixed\0x", pad=h5t.STR_SPACEPAD),
     "the text rule before the contract's list of kinds"),
    ("odd_t_junction", "mesh_nonconforming", "two", replace_arrays(t_junction), "a mid-edge node that is a vertex of other elements"),
    ("odd_shared_mid_node", "mesh_nonconforming", "two", replace_arrays(shared_mid_node),
     "two elements that meet in one point, the middle of an edge of each"),
    ("odd_roller_last_vertex", "symmetry_not_planar", "two", tilted_roller, "only the last vertex of the second facet leaves the plane"),
    ("odd_load_in_unused_region", "query_no_reference_load", "plate",
     both(data("/LOADS/T1", np.zeros_like), data("/QUERIES/0/F1", np.zeros_like), idle_load), "b1 of a region without elements is no load"),
    ("odd_fixed_load_in_unused_region", "query_no_reference_load", "fixed",
     both(data("/LOADS/T1", np.zeros_like), data("/QUERIES/0/DIRECTION", np.zeros_like), idle_load), "the same for fixed_components"),
    # Two faults: the order where the new rules enter.
    ("odd_two_rows_storage", "h5_shape", "plate", no_rows_in_chunks, "a dataset without rows before its storage"),
    ("odd_two_attribute_storage", "h5_unknown", "plate", both(chunked("/MESH/NODES"), attr("/MESH/NODES", "UNITS", "m")), ""),
    ("odd_two_zero_format", "h5_dtype", "plate", raw_text("/", "FORMAT", files.FILE_FORMAT.encode() + b"\0x", pad=h5t.STR_NULLPAD),
     "the text rule before the value"),
    ("odd_two_zero_form", "h5_dtype", "plate", raw_text("/QUERIES/0", "FORM", b"ray\0x", pad=h5t.STR_NULLPAD), ""),
    ("odd_two_zero_sign", "h5_dtype", "plate", raw_text("/CONVENTIONS", "SIGN", b"x\0x", pad=h5t.STR_NULLPAD), ""),
    ("odd_two_mesh_facets", "mesh_nonconforming", "two", both(replace_arrays(t_junction), reverse_facets), "the nodes before the facets"),
]

ODD_ACCEPTED = [
    ("odd_zero_fixed_restrained", "fixed",
     both(data("/QUERIES/0/FIXED_COMPONENTS", lambda a: np.vstack([a, [[0, 5]]]).astype("<i8")), data("/QUERIES/0/FIXED_VALUES", lambda a: np.r_[a, 0.0])),
     "contract 7, amendment 7: zero is what F0 must be there"),
    ("odd_support_load_in_unused_region", "support", idle_load, "it is no reference load either, so support allows it"),
    ("odd_compact", "plate", compact_nodes, "values kept in the header of the dataset are stored too"),
    ("odd_zero_direction", "fixed", data("/QUERIES/0/DIRECTION", np.zeros_like),
     "contract 7, amendment 7: zero is allowed when t1 or b1 is not"),
]


def provenance(*edits, track_order=False, **texts):
    """The group /PROVENANCE with these attributes, in this order, and then more edits."""
    def edit(root):
        node = root.create_group("PROVENANCE", track_order=track_order)
        for name, value in texts.items():
            node.attrs[name] = value
        for item in edits:
            item(root)
    return edit


def bare_name(name):
    """An attribute whose name is given as bytes."""
    def edit(root):
        kind = h5t.C_S1.copy()
        kind.set_size(1)
        h5a.create(root["PROVENANCE"].id, name, kind, h5s.create(h5s.SCALAR)).write(np.array(b"x"), mtype=kind)
    return edit


def null_space(root):
    h5a.create(root["PROVENANCE"].id, b"generator", h5t.C_S1, h5s.create(h5s.NULL))


def linked_provenance(root):
    with h5py.File(f"{root.filename}.provenance.h5", "w") as other:
        other.create_group("x").attrs["generator"] = "apeGmsh"
    root["/PROVENANCE"] = h5py.ExternalLink(f"{root.filename}.provenance.h5", "/x")


def padded_provenance(root):
    """A fixed-length text stored with more than 1 MiB, most of it padding. Only the newer file format can hold it in an attribute."""
    size = 2**20 + 1000
    kind = h5t.C_S1.copy()
    kind.set_size(size)
    kind.set_strpad(h5t.STR_NULLPAD)
    with h5py.File(f"{root.filename}.provenance.h5", "w", libver="latest") as other:
        h5a.create(other.create_group("x").id, b"generator", kind, h5s.create(h5s.SCALAR)).write(np.array(b"apeGmsh", dtype=f"S{size}"), mtype=kind)
    root["/PROVENANCE"] = h5py.ExternalLink(f"{root.filename}.provenance.h5", "/x")


P, MIB = "/PROVENANCE", 2**20

PROVENANCE = [  # layout page 2.9
    ("prov_dataset", "h5_missing", "plate", new(P, [1.0]), "not a group"),
    ("prov_dangling", "h5_missing", "plate", dangling(P), ""),
    ("prov_named_type", "h5_missing", "plate", lambda root: root.__setitem__(P, np.dtype("<f8")), ""),
    ("prov_case", "h5_unknown", "plate", lambda root: root.create_group("Provenance"), "the group's own name is not free"),
    ("prov_many", "h5_shape", "plate", provenance(**{f"k{i}": "x" for i in range(257)}), ""),
    ("prov_upper_case", "h5_unknown", "plate", provenance(GENERATOR="x"), ""),
    ("prov_digit_first", "h5_unknown", "plate", provenance(bare_name(b"1st")), ""),
    ("prov_underscore_first", "h5_unknown", "plate", provenance(bare_name(b"_x")), ""),
    ("prov_blank_in_name", "h5_unknown", "plate", provenance(bare_name(b"fem hash")), ""),
    ("prov_newline_in_name", "h5_unknown", "plate", provenance(bare_name(b"fem_hash\n")), "a pattern with $ would pass it"),
    ("prov_name_utf8", "h5_unknown", "plate", provenance(bare_name("a\u00f1o".encode())), ""),
    ("prov_name_latin1", "h5_unknown", "plate", provenance(bare_name(b"a\xf1o")), "h5py gives this name as bytes"),
    ("prov_name_65", "h5_unknown", "plate", provenance(bare_name(b"n" * 65)), ""),
    ("prov_group", "h5_unknown", "plate", provenance(group(P + "/regions")), ""),
    ("prov_dataset_inside", "h5_unknown", "plate", provenance(new(P + "/c", [10.0])), ""),
    ("prov_dangling_inside", "h5_unknown", "plate", provenance(dangling(P + "/c")), "a name inside is unknown before it is missing"),
    ("prov_number", "h5_dtype", "plate", provenance(c=10.0), ""),
    ("prov_number_listed", "h5_dtype", "plate", provenance(footing_part=0.25), "a listed name is a text too"),
    ("prov_opaque", "h5_dtype", "plate", provenance(lambda root: h5a.create(root[P].id, b"c", tagged(), h5s.create(h5s.SCALAR))), ""),
    ("prov_latin1", "h5_dtype", "plate", provenance(attr(P, "generator", b"caf\xe9", h5py.string_dtype("utf-8"))), ""),
    ("prov_zero_byte", "h5_dtype", "plate", provenance(raw_text(P, "generator", b"ab\0cd", pad=h5t.STR_NULLPAD)), ""),
    ("prov_two_texts", "h5_shape", "plate", provenance(generator=np.array([b"a", b"b"])), ""),
    ("prov_table", "h5_shape", "plate", provenance(generator=np.array([[b"a"]])), "one text, but in two dimensions"),
    ("prov_null_space", "h5_shape", "plate", provenance(null_space), ""),
    ("prov_long", "h5_shape", "plate", provenance(region_strength="x" * (MIB + 1)), ""),
    ("prov_long_utf8", "h5_shape", "plate", provenance(apegmsh_note="\u00e9" * (MIB // 2 + 1)), "bytes count, not characters"),
    # Two faults: the order of the page.
    ("prov_two_many_name", "h5_shape", "plate", provenance(GENERATOR="x", **{f"k{i}": "x" for i in range(256)}), ""),
    ("prov_two_name_text", "h5_unknown", "plate", provenance(a=3.0, z_="x", Z="x"), "all names before the first text"),
    ("prov_two_link_text", "h5_unknown", "plate", provenance(group(P + "/regions"), a=3.0), ""),
    ("prov_two_texts_order", "h5_shape", "plate", provenance(track_order=True, z=3.0, a=np.array([b"a", b"b"])),
     "by name, not in the order of creation"),
    ("prov_two_long_zero", "h5_dtype", "plate",
     provenance(attr(P, "a", b"\xe9" * (MIB + 1), h5py.string_dtype("utf-8"))), "the length is the last rule"),
    ("prov_two_many_link", "h5_shape", "plate", provenance(group(P + "/regions"), **{f"k{i}": "x" for i in range(257)}), ""),
    ("prov_two_long_number", "h5_shape", "plate", provenance(a="x" * (MIB + 1), z=3.0), "one text completely before the next"),
    ("prov_two_hash_absent", "h5_missing", "plate", both(provenance(GENERATOR="x"), drop("/", "PROBLEM_SHA256")), "the group is read last"),
    ("prov_two_form", "query_form", "plate", both(provenance(GENERATOR="x"), attr("/QUERIES/0", "FORM", "pushover")), ""),
    ("prov_two_layout", "h5_dtype", "plate", both(provenance(GENERATOR="x"), attr("/", "LENGTH_SCALE", np.float32(1))),
     "the rest of the layout first"),
    ("prov_two_contract", "h5_unknown", "plate", both(provenance(GENERATOR="x"), cells("/MESH/NODES", ((14, 0), 0.6))),
     "the group before the rules of the contract"),
]

PROVENANCE_ACCEPTED = [
    ("prov_listed", "plate", provenance(generator="apeGmsh", generator_version="1.2.0", generator_commit="unknown", fem_hash="ab" * 32,
                                        region_strength='[{"c":10.0,"phi_deg":20.0,"match":"plane_strain"}]', footing_part="[0.25]"), ""),
    ("prov_empty", "plate", provenance(), "a group without attributes"),
    ("prov_empty_text", "plate", provenance(generator=""), ""),
    ("prov_other_name", "plate", provenance(apegmsh_session="x", n="y"), "names that the page does not list"),
    ("prov_wrong_values", "plate", provenance(generator_commit="xyz", region_strength="{", footing_part="[7, 8]"), "no reader checks a value"),
    ("prov_name_64", "plate", provenance(bare_name(b"n" * 64)), ""),
    ("prov_256", "plate", provenance(**{f"k{i}": "x" for i in range(256)}), ""),
    ("prov_1_mib", "plate", provenance(region_strength="x" * MIB), ""),
    ("prov_1_mib_utf8", "plate", provenance(region_strength="\u00e9" * (MIB // 2)), ""),
    ("prov_fixed_length", "plate", provenance(raw_text(P, "generator", b"apeGmsh"), raw_text(P, "fem_hash", b"ab   ", pad=h5t.STR_SPACEPAD)), ""),
    ("prov_padded", "plate", padded_provenance, "the length counts without padding"),
    ("prov_external_link", "plate", linked_provenance, "the group lies in another HDF5 file beside this one"),
]


# --- the files -------------------------------------------------------------------------------------------------------

class BadFile(NamedTuple):
    name: str
    code: Optional[str]  # None: the file is valid
    base: str
    edit: Callable
    rehash: bool = True

    def write(self, folder):
        path = folder / f"{self.name}.la.h5"
        files.write_problem(path, *BASES[self.base]())
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            with h5py.File(path, "r+") as root:
                self.edit(root)
            if self.rehash:
                try:
                    digest = contract.document_hash(*files.read_problem(path, validate=False), "problem_sha256")
                except Exception:  # a fault of the layout: the reader stops before the hash
                    return path
                with h5py.File(path, "r+") as root:
                    kept = root.attrs["PROBLEM_SHA256"]
                    root.attrs["PROBLEM_SHA256"] = np.array([digest.encode()]) if isinstance(kept, np.ndarray) else digest
        return path


def refused():
    return [BadFile(name, code, base, edit, rehash)
            for table, rehash in ((BAD, True), (KEEP_HASH, False), (TWO_FAULTS, True), (TWO_FAULTS_KEEP, False), (ODD, True),
                                  (PROVENANCE, True))
            for name, code, base, edit, _ in table]


def accepted():
    return [BadFile(name, None, base, edit) for name, base, edit, _ in GOOD + ODD_ACCEPTED + PROVENANCE_ACCEPTED]
