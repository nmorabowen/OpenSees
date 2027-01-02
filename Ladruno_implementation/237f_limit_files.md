---
title: "WP-237f — the limit-analysis engine's two files: the problem (.la.h5) and the exported program (.program.h5)"
project: Ladruno
status: "version 1, written for WP-237f part 1 (program issue #1118)"
owner: nmora
wp: "WP-237f"
related:
  - "[[237_ladruno_limit_analysis_adr]] (§4, §5)"
  - "tests/limit_interface.md (the P0 contract: §15.1 hash, §15.2 problem record, §15.4 program record)"
  - "[[232a_mpm_contracts]] (§0, the same attribute rules)"
tags: [limit-analysis, contract, hdf5, wp-237f]
updated: 2027-01-01
---

# The limit-analysis engine's two files

The engine reads one file and, in part 1, writes one file. Both hold exactly what the version-0 records of the P0 contract
(`tests/limit_interface.md` §15.2 and §15.4) hold, in HDF5 instead of JSON and NPZ, because the fork already reads and writes HDF5.
Nothing here changes the contract: what a field means is said there, and only where it is stored is said here.

| | Problem | Program |
|---|---|---|
| Name | `<stem>.la.h5` | `<stem>.<query>.<formulation-id>.program.h5` |
| Written by | apeGmsh, a user's script, or the converter | `limitAnalysis export` |
| Read by | `limitAnalysis problem -file` | the converter, then any solver or comparison that reads the record |
| Stands for | the record of contract §15.2 | the record of contract §15.4 |

**Executable form:** `tests/limit_problem_file.py` writes and reads both, and converts both ways. `tests/test_limit_problem_file.py` sends
every P0 case and every stored problem through the file and back with the same hash, and refuses at least one malformed file for every code
below. Where this page and that code disagree, the code is the bug. Fix both in one pull request.

## 1. Rules for both files

- **Exact dtypes, little-endian.** Datasets are `<f8` or `<i8`. Integer attributes are int32, except `N_VARIABLES`, `N_ROWS` and `N_ZERO`, which are
  int64. Real attributes are `<f8`. A reader refuses any other type and never casts.
- **Attributes.** A scalar is stored as a scalar or as an array of length 1. A string is fixed-length or variable-length, ASCII or UTF-8. Both
  occur: h5py writes a scalar, and a text in variable length; the fork's `Ladruno_Hdf5.h` writes an array of length 1, and a text in fixed length.
- **An empty string is left out.** `NAME` and the two unit labels may be empty, and then the attribute is absent.
- **A dataset without rows is left out**, and so is a group without children. An absent optional dataset is an empty list.
- **Indices are 0-based**, as everywhere in the contract.
- **Indexed groups** (`REGIONS`, `BOUNDARY_SETS`, `FOOTINGS`, `QUERIES`) have children named `0`, `1`, …, `n-1`, in decimal without leading
  zeros. That number is the index the other fields use, so the order is numeric, not the alphabetical order in which HDF5 lists names.
- **An unknown name is refused**, attribute or item, as the contract refuses an unknown key. This holds for attributes of datasets too. A link that
  leads nowhere, or to itself, is a missing item.
- **Planned, and not in version 1 yet:** an optional group `PROVENANCE` with text attributes outside the hash, which say where the problem came from
  (owner, 2027-01-02; ADR 237, §19.2). Until this page lists it and the readers take it, a file that has it is refused.
- **No text holds a zero byte.** A fixed-length string may end in zeros, which are padding, and a null-terminated one ends at its first zero: what
  follows is not part of it. Both interpreters cut a text at its first zero, so two ids could look the same.
- **Every value is stored.** A dataset is contiguous (what `create_dataset(name, data=values)` writes) or compact, without external files, and
  HDF5 stores exactly as many bytes for it as its shape needs. That excludes chunks, filters, virtual datasets and a dataset without storage.
  A reader checks this after type and shape and before it reads, so the array it reads is never larger than the bytes stored for it. (HDF5's own
  description of a dataset, and lists that a reader makes from an array, can take more.) The rows of the arrays of `MESH` and `LOADS` are compared
  with each other after all seven were read.
- **The writer writes every value, zeros included.** HDF5 reserves a contiguous dataset at the first write, or at creation if it is asked to, and a
  compact one at creation. So a reader cannot see values that nobody wrote. Only the hash shows them.
- **Links are followed**, soft, hard and into other HDF5 files. An object that several links lead to is read once for each of them, so the memory of
  a reader is bounded by the size of the file only when nothing is linked twice.

## 2. The problem, `<stem>.la.h5`

### 2.1 Root attributes

| Name | Type | Record key |
|---|---|---|
| `FORMAT` | string | none: `ladruno-limit-problem-h5` |
| `FORMAT_VERSION` | int32 | none: the version of this page, 1 |
| `RECORD_VERSION` | int32 | `format_version`, 0 |
| `NAME` | string | `name` |
| `RECORD_ARRAYS` | string | `arrays`, the NPZ name of the record. It is part of the hash, so it is kept. The converter refuses, with `array_names`, a name that does not end in `.npz` or that holds a control character or one of `/ \ : * ? " < >` and the vertical bar |
| `UNITS_LENGTH` | string | `units.length` |
| `UNITS_FORCE` | string | `units.force` |
| `LENGTH_SCALE` | float64 | `length_scale` |
| `PROBLEM_SHA256` | string, 64 hex digits | `problem_sha256` |

### 2.2 `/CONVENTIONS`

The literal object of contract §15.7. Any other value is refused with `conventions`.

| Name | Value |
|---|---|
| `SIGN` | `tension_positive` |
| `VOIGT` | `xx,yy,zz,xy,yz,zx` |
| `STRESS_SHEAR` | `tensor` |
| `STRAIN_RATE_SHEAR` | `engineering` |
| `TET10` | `vtk` |
| `FACETS` | `opposite_vertex_outward` as an attribute of this group; in `/MESH`, the dataset of §2.4 |
| `FOOTING_RESULTANT` | `footing_on_soil` |

### 2.3 `/DOMAIN`

| Name | Kind | Record key |
|---|---|---|
| `TARGET` | string attribute | `domain.target` |
| `EXTERIOR_LOAD_FREE` | int32 attribute, 0 or 1 | `domain.exterior_load_free` |
| `GROUND_AXIS` | string attribute | `domain.ground.axis`. Absent together with the next one when `ground` is null |
| `GROUND_COORDINATE` | float64 attribute | `domain.ground.coordinate` |
| `TRUNCATION_SETS` | int64 dataset `(n,)` | `domain.truncation_sets`: indices into `BOUNDARY_SETS`, in the listed order |
| `SYMMETRY_SETS` | int64 dataset `(n,)` | `domain.symmetry_sets`, likewise |

### 2.4 `/MESH` and `/LOADS`

| Name | Group | Type, shape | Record array |
|---|---|---|---|
| `NODES` | `/MESH` | `<f8` `(N, 3)` | `nodes` |
| `TETS` | `/MESH` | `<i8` `(E, 10)` | `tets`, in the VTK node order of contract §3.1 |
| `ELEMENT_REGION` | `/MESH` | `<i8` `(E,)` | `element_region` |
| `FACET_SET` | `/MESH` | `<i8` `(Fb,)` | `facet_set` |
| `T0` | `/LOADS` | `<f8` `(Fb, 3, 3)` | `t0` |
| `T1` | `/LOADS` | `<f8` `(Fb, 3, 3)` | `t1` |

`/MESH/FACETS` is the record's `facets`, `<i8` `(Fb, 2)`. `T0` and `T1` are always present, also when they are zero.

### 2.5 `/REGIONS/<i>`, `/BOUNDARY_SETS/<i>`, `/FOOTINGS/<i>`

All are attributes. Each group also has its `NAME`.

| Name | Group | Type | Record key |
|---|---|---|---|
| `CRITERION` | region | string | `criterion` |
| `K` | region | float64 | `k` |
| `ALPHA` | region | float64 | `alpha`; present exactly when the record has it |
| `B0` | region | float64, 3 values | `b0` |
| `B1` | region | float64, 3 values | `b1` |
| `KIND` | boundary set | string | `kind` |
| `FOOTING` | boundary set | int32 | `footing`; present exactly when the record has it |
| `X_REF` | footing | float64, 3 values | `x_ref` |
| `INTERFACE_LAW` | footing | string | `interface_law` |

### 2.6 `/QUERIES/<i>`

| Name | Kind | Record key |
|---|---|---|
| `ID` | string attribute | `id` |
| `FORM` | string attribute | `form` |
| `RESTRAINED` | `<i8` `(n, 2)` | `restrained`: footing, component |
| `F0` | `<f8` `(n_f, 6)` | `F0`; `ray` only |
| `F1` | `<f8` `(n_f, 6)` | `F1`; `ray` only |
| `DIRECTION` | `<f8` `(n_f, 6)` | `direction`; `fixed_components` and `support` only |
| `FIXED_COMPONENTS` | `<i8` `(n, 2)` | the footing and component of each entry of `fixed` |
| `FIXED_VALUES` | `<f8` `(n,)` | the value of each entry of `fixed` |

With `n_f = 0` the tables `F0`, `F1` and `DIRECTION` have no rows, so they are absent.

### 2.7 Hash

`PROBLEM_SHA256` is the hash of the **record**, contract §15.1, not of this file. So a problem has one identity, whichever file it
travels in, and the program, the result and the certificate name the same problem.

A reader rebuilds the hash from what it read and refuses a difference with `hash_mismatch`. The document is the record of contract §15.2
without `problem_sha256`, with every key it has there: `format` is `ladruno-limit-problem`, `format_version` is `RECORD_VERSION`, `ground` is null when its
attributes are absent, `exterior_load_free` is a boolean, every number is encoded as a double, and the keys of each object go in UTF-8 byte order. The arrays
are the seven of contract §15.2 under their record names. Negative zero hashes as zero.

### 2.8 Refusals

A reader refuses every problem that the contract's `validate_problem` refuses, with the same code. Two readers may differ within rounding of a
tolerance, below about 1e-6 of it for `TOL_GEOM_VOLUME`. The codes of the file itself are:

| Code | When |
|---|---|
| `h5_format` | `FORMAT` is not the expected one |
| `h5_version` | `FORMAT_VERSION` is not 1 |
| `h5_missing` | a required attribute, group or dataset is absent |
| `h5_unknown` | a name this page does not list |
| `h5_dtype` | another type than the listed one, or a zero byte inside a text |
| `h5_shape` | another shape, rows that do not match between arrays, or a dataset without rows |
| `h5_storage` | a dataset that is not contiguous or compact, has external files, or stores another number of bytes than its shape needs |
| `h5_index` | the children of an indexed group are not `0` to `n-1`, or a set index is out of range |
| `hash_mismatch` | the rebuilt hash is not `PROBLEM_SHA256` |

These codes are for a sound HDF5 file with wrong contents. A file with damaged bytes, a type nested thousands deep or a filter on a group can end the
whole process inside the HDF5 library, before a reader sees anything wrong. An object that HDF5 itself cannot list or open, for instance an
attribute of 2^61 numbers, is refused, but the two readers may name another code for it.

## 3. The program, `<stem>.<query>.<formulation-id>.program.h5`

The record of contract §15.4, with the same rows, columns and signs, no scaling and no presolve. `FORMAT` is `ladruno-limit-program-h5`, and
`FORMAT_VERSION`, `RECORD_VERSION` and `PROBLEM_SHA256` are as above. The `arrays` key of the record is the file's name with `.h5` replaced by `.npz`; the converter sets it.

| Name | Kind | Record key |
|---|---|---|
| `QUERY_ID` | string attribute | `query_id` |
| `BOUND` | string attribute | `bound` |
| `FORMULATION` | string attribute | `formulation` |
| `OBJECTIVE_SIGN` | int32 attribute | `objective_sign` |
| `N_VARIABLES` | int64 attribute | `n_variables` |
| `N_ROWS` | int64 attribute | `n_rows` |
| `N_ZERO` | int64 attribute | `n_zero` |
| `CONES` | `<i8` `(n, 2)` | `cones`: dimension, count |
| `A_INDPTR` | `<i8` `(N_VARIABLES + 1,)` | `A_indptr` |
| `A_INDICES` | `<i8` | `A_indices` |
| `A_DATA` | `<f8` | `A_data` |
| `B` | `<f8` `(N_ROWS,)` | `b` |
| `C` | `<f8` `(N_VARIABLES,)` | `c` |

Within a column, row indices increase and none repeats. Whether an entry that is exactly zero is stored is left to the writer.

### 3.1 When two programs are the same

The engine's program is compared with the one of the Python reference, which another author wrote from the same contract. They are the same
program when the header fields and the cone list are equal and, for every row `i`,

```text
max_j |a_ij - a'_ij|  <=  2^-40 max_j |a_ij|        |b_i - b'_i|  <=  2^-40 max(|b_i|, max_j |a_ij|)
max_j |c_j - c'_j|    <=  2^-40 max_j |c_j|
```

with an entry that is not stored counted as zero. `2^-40` is about `9e-13`. It was set on 2027-01-01, before the engine exported anything, and it
leaves room only for the rounding of the same formulas in another order. A row that misses it is a finding to explain, not a reason to
widen it. One explanation is known beforehand: rounding grows with the shape number of an element (contract §19.6, common notation), and by the engine author's
estimate two correct writers can miss the limit above a shape number of about 130. The elements of the P0 meshes stay below 60.
