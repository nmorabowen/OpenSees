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
updated: 2027-01-02
---

# The limit-analysis engine's two files

The engine reads one file and, in part 1, writes one file. Both hold exactly what the version-0 records of the P0 contract
(`tests/limit_interface.md` §15.2 and §15.4) hold, in HDF5 instead of JSON and NPZ, because the fork already reads and writes HDF5.
Nothing here changes the contract: what a field means is said there, and only where it is stored is said here. The one addition is the group
`PROVENANCE` of a problem, which is in no record and is defined here (§2.9).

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
  The one exception is the group `PROVENANCE` of a problem, whose attributes may have other names than the listed ones (§2.9).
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
| `h5_missing` | a required attribute, group or dataset is absent, or the name leads to another kind of object |
| `h5_unknown` | a name this page does not list; in `PROVENANCE`, an attribute name outside the pattern of §2.9, or any item |
| `h5_dtype` | another type than the listed one, a text that is not UTF-8, or a zero byte inside a text |
| `h5_shape` | another shape, rows that do not match between arrays, or a dataset without rows; in `PROVENANCE`, a text that is too long or too many of them |
| `h5_storage` | a dataset that is not contiguous or compact, has external files, or stores another number of bytes than its shape needs |
| `h5_index` | the children of an indexed group are not `0` to `n-1`, or a set index is out of range |
| `hash_mismatch` | the rebuilt hash is not `PROBLEM_SHA256` |

These codes are for a sound HDF5 file with wrong contents. A file with damaged bytes, a type nested thousands deep or a filter on a group can end the
whole process inside the HDF5 library, before a reader sees anything wrong. An object that HDF5 itself cannot list or open, for instance an
attribute of 2^61 numbers, is refused, but the two readers may name another code for it.

### 2.9 `/PROVENANCE`

An optional group of text attributes that say where the problem came from, and nothing else. **The hash does not cover it**, the record of the
contract has no place for it, and no number of the engine depends on it. The engine checks the group and forgets it: neither `info` nor the
`.ladruno` file shows it. Each attribute is optional.

| Name | Value |
|---|---|
| `generator` | the program that wrote the file, name only: `apeGmsh` |
| `generator_version` | its version, as it prints it |
| `generator_commit` | its git commit, 40 lowercase hex digits, or `unknown` |
| `fem_hash` | the hash of the `FEMData` snapshot that the problem was written from, which apeGmsh stores as `fem_hash` in the lineage of `model.h5`. It names the mesh, not the problem, and does not say that row `i` is node `i + 1` |
| `region_strength` | JSON list, one entry for each region in the order of `/REGIONS`: `{"c":10.0,"phi_deg":20.0,"match":"plane_strain"}`, or `null` where `K` and `ALPHA` were given directly. `c` is in `UNITS_FORCE` per `UNITS_LENGTH` squared |
| `footing_part` | JSON list, one entry for each footing in the order of `/FOOTINGS`: the modelled fraction `p`, `0 < p <= 1`: the contact area in the model divided by that of the footing before symmetry planes cut it. `null` is "not stated", which does not mean 1 |

`plane_strain` is the match of contract §4.4: `ALPHA = tan(phi) / sqrt(9 + 12 tan^2 phi)` and `K = 3 c / sqrt(9 + 12 tan^2 phi)`.

**What `footing_part` means.** Every resultant in the file is that of the modelled piece, and that of the whole footing is the stored one divided by `p`,
for the components that the symmetry lets the footing carry.

- The value of a `ray` or `fixed_components` query is a factor, and the same factor holds for the whole footing under its own loads, which are `F0`, `F1`, the
  fixed values and the direction of the file divided by `p`. So do not divide the factor. A resultant `F0 + lambda F1` taken from the file is that of the piece.
- The value of a `support` query is a power of the piece. Divided by `p` it is that of the whole footing, and only if all footings with a non-zero
  direction have the same `p`.
- For a strip on a slab, the footing is the strip over the thickness of the slab. Half a strip has `p = 0.5`, and its values are for that thickness.

**Other names.** Readers accept any attribute here whose whole name is a letter `a-z` followed by at most 63 of `a-z`, `0-9` and `_`, compared as
bytes. So this page can list another one without a new `FORMAT_VERSION`, and files with it can still be read by an older release.

**What a reader refuses, in this order.** The group is the last thing read. It comes after all of the layout, with the codes that are found while reading
it (`format_version`, `conventions`, `query_form`, and `domain_target` for `EXTERIOR_LOAD_FREE`), and before the other rules of the contract and the hash.

1. The name `PROVENANCE` does not lead to a group: `h5_missing`.
2. More than 256 attributes: `h5_shape`.
3. An attribute name outside the pattern: `h5_unknown`.
4. Any link inside the group, also one that leads nowhere: `h5_unknown`.
5. Then each text, in byte order of the names, by the rules of §1: first its shape (`h5_shape`), then type, UTF-8 and zero bytes (`h5_dtype`), and last
   its length. More than 1,048,576 bytes of UTF-8, counted without padding, is `h5_shape`. One text is checked completely before the next.

An empty group and an empty text are accepted. **No reader checks a value**: not the commit, not the hash, not the JSON or its number of entries.

**Rules for a writer.**

- Leave out an empty text and an empty group. Leave out a text that is too long, or refuse to write; never cut it. HDF5 stores a fixed-length text in an attribute only up to
  a little under 64 KiB with its default settings, and a variable-length one of any length.
- A list has exactly one entry for each region or footing, and an entry has all three keys. Numbers are finite and read back to the same double. Without a
  footing, `footing_part` is absent.
- Names without a prefix belong to this page. A name of a program's own starts with that program: `apegmsh_...`.
- Nothing in this group changes the meaning of anything outside it; what would do so needs a new `FORMAT_VERSION`. Nothing in it states a bound, an
  estimate or a certificate.
- The same hash with another group is another file. A writer that finds one under its name replaces it or refuses. It never keeps the old group
  silently: in a `support` problem a corrected `footing_part` does not change the hash.
- No path, user name or machine name. The file travels with its certificate.

**Rules for whoever shows it.** It is a claim, not evidence.

- `footing_part` and `fem_hash` cannot be checked against the rest of the file. Show the value of a `support` query, and any resultant, as that of the
  modelled piece, and mark one for the whole footing as derived from an unverified fraction. If the attribute is absent, the fraction is unknown.
- `c` and `phi_deg` can be checked: compute `ALPHA` and `K` from them, and show nothing if one differs by more than 1e-9 of it. An absent `ALPHA` counts
  as 0. Show them with the match, as the source of `K` and `ALPHA`.
- In a 3D problem a bound is for that cone, not for a Mohr-Coulomb soil (contract §4.1). Only in plane strain with associated flow are the two the same (§4.4).
- Invalid JSON, or a list of another length, makes the whole attribute absent. An entry that breaks a rule of the table counts as `null`, and the other entries
  stay: a `p` that is no number with `0 < p <= 1`, a `c` or `phi_deg` that is missing or no finite number, an unknown match. Unknown keys inside an
  entry are ignored.
- `fem_hash` goes into `INFO/PROVENANCE` of a results file only by the rule of [[237f_limit_results]] §9, which asks for equal node ids. Two meshes that agree row by
  row are not enough.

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
