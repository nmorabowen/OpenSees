---
title: "WP-237f — the limit-analysis engine's results file: one .ladruno per problem"
project: Ladruno
status: "version 1, written for WP-237f part 2 (program issue #1118), before the C++ writer"
owner: nmora
wp: "WP-237f"
related:
  - "[[237_ladruno_limit_analysis_adr]] (§6, §17.4)"
  - "[[237f_limit_files]] (the problem and program files; its §1 rules and its codes are reused here)"
  - "[[ladruno_schema_v1]] (the .ladruno format this adds to; §7.6 points here)"
  - "tests/limit_interface.md (the contract: §3 mesh, §15.1 hash, §15.3 result record, §15.6 certificate, §19.2.1 apex face)"
  - "apeGmsh ADR 0147 (proposed: its D4 pairs results with a model, its D6 reads them)"
tags: [limit-analysis, contract, hdf5, ladruno-format, wp-237f]
updated: 2027-01-01
---

# The limit-analysis engine's results file

`limitAnalysis solve` writes one file per problem, `<stem>.ladruno`. It holds one result for every query and formulation that was solved, in the
fork's results format, so that the viewers that read a recorder's file read this one too. From each result a converter gives back the result record of
contract §15.3, `<stem>.<query>.<formulation-id>.result.json` and `.npz`, with equal bits and an equal `result_sha256`. The contract says what a field
means. This page says only where it is stored.

**Nothing in this file is certified.** `VALUE` is the number the producer claims, and every field is a candidate. A reader calls the number an
**estimate**, also after a certificate was written. A bound exists only where a valid certificate names this result's `RESULT_SHA256` and has the
classification `certified_bound`, and then the bound is that certificate's `value_certified` with its `floor` (contract §15.6), not `VALUE`. A
certificate of the classification `estimate` gives no bound. Certificates are separate files. `LIMIT_BOUND` says which of the two problems was solved,
not that the number holds.

**Executable form:** `tests/limit_result_file.py` writes, reads, checks and converts the file. `tests/test_limit_result_file.py` sends every stored
result through it and back, and refuses at least one malformed file for every code of §7. Where this page and that code disagree, the code is the bug.
Fix both in one pull request. `tests/data/limit_results/` has two small files for readers, one with and one without a failed solve;
`tests/limit_result_fixtures.py` writes them.

## 1. Rules

The rules of [[237f_limit_files]] §1 hold here with the changes marked *changed*.

- **Exact dtypes, little-endian.** `<f8` for every real number, `<i8` only for `APEX_ZERO`, and `<i4` for ids, connectivity, column maps and `STEP`
  (*changed*: the results format uses int32 there). Integer attributes are int32, real ones `<f8`. A reader refuses any other type and never casts.
- **Attributes** are scalars or arrays of length 1, except `INFO/SOLVER_VERSION`, which has 3 values. Texts are fixed-length or variable-length, ASCII
  or UTF-8, and hold no zero byte. An attribute text has at most 60,000 bytes, because HDF5's older file format holds none of 64 KB.
- **An empty text is left out**, and an absent text is empty. §5 says for which attributes that is allowed. A text that is present and empty counts as
  absent.
- **A dataset without rows is left out.** §8 says which empty arrays the converter puts back.
- **Finite values only.** No NaN and no infinity, in any dataset or attribute.
- **No lost bit** (*changed*: chunks and filters are allowed). A dataset is contiguous, compact or chunked, with no filter but shuffle, deflate and
  fletcher32 (HDF5 filters 2, 1 and 3), and every chunk is stored. No external files, no virtual datasets, no float32. This holds for
  `SOLVER_SETTINGS` too.
- **No links** (*changed*). A stage holds its own objects, without soft links and links into other files: they break when a stage is replaced or a
  file moves.
- **An unknown name is refused** at the root and in a stage, attribute or item, and so is an attribute on a dataset. `INFO` may hold more than §2.2 lists, because the
  whole format shares it.
- **Ids are a position plus one.** Node `i` of the problem (row `i` of `NODES` in the `.la.h5`, from 0) has id `i + 1` and is row `i` of every nodal
  table. Element `e` has id `e + 1` and is row `e` of every element table. The way back is `id - 1`. These are not the tags of the model the mesh came
  from, which matters for a viewer that joins by id (§9).
- **One copy of each array.** An array is either in a result bucket (§4) or in `MODEL/LIMIT_ANALYSIS` (§5), never in both.

## 2. The file and its stages

### 2.1 One stage per result

The root holds `INFO` and the stages `MODEL_STAGE[<k>]`, with `k` a decimal integer of at most nine digits without leading zeros. Each stage is one
**result**: one query with one formulation. A file has at most one result for such a pair, and all its results are of one problem.

`k` only names the stage. A new result takes the highest number in the file plus one, or 1 in a new file, so numbers can be missing. **The order of
the stages has no meaning**, and no reader may tell a Lower from an Upper by it. The stage's attributes say what it is.

The recorder's rules for opening a stage ([[ladruno_schema_v1]] §2a) are about a Domain that changes in time. They do not apply here: two results are
two stages although both are static.

### 2.2 `INFO`

As [[ladruno_schema_v1]] §2 defines it. The writer writes all of it. A reader of limit results requires and checks the values marked *checked*, and
passes over the rest.

| Name | Type | Value |
|---|---|---|
| `GENERATOR` | text | `Ladruno`, checked |
| `FORMAT_VERSION` | int32 | 1, checked |
| `FORMAT_MINOR_VERSION` | int32 | 6, assigned on 2027-01-02 (#1118); checked to be at least that |
| `SPATIAL_DIM` | int32 | 3, checked |
| `STORED_PRECISION` | text | `f64`, checked |
| `PARTITIONED` | int32 | 0, checked |
| `PARTITION_ID` | int32 | 0 |
| `NUM_PARTITIONS` | int32 | 1 |
| `SOLVER_NAME` | text | `OpenSees`. Not the conic solver, which is in §5 |
| `SOLVER_VERSION` | int32, 3 values | 3, 5, 1, as the recorder writes it |
| `RUN_ID` | text | the run that wrote the file last |
| `RUN_ID_SCOPE` | text | where that id comes from: `user`, `launcher` or `process` |

`INFO/PROVENANCE` is an empty group. It belongs to the consumer, which stamps a closed file ([[ladruno_schema_v1]] §7b.1). The engine puts nothing in
it.

### 2.3 Attributes of a stage

| Name | Type | Value |
|---|---|---|
| `STEP` | int32 | 0 |
| `TIME` | float64 | 0.0 |
| `KIND` | text | `static`. Readers refuse a file with a kind they do not know |
| `LIMIT_BOUND` | text | the record's `bound`: `lower` or `upper` |
| `LIMIT_QUERY_ID` | text | the record's `query_id` |
| `LIMIT_FORMULATION` | text | the record's `formulation`, one of the three ids of contract §8 |

A reader takes the three from here. `RECORD_ARRAYS` (§5.1) repeats the last two inside a file name and has to agree. `EMPTY_PARTITION` is not written:
it would tell a reader that the stage has no nodes.

A stage has the groups `MODEL/NODES`, `MODEL/ELEMENTS`, `MODEL/LIMIT_ANALYSIS`, `RESULTS/ON_NODES`, `RESULTS/ON_ELEMENTS`, `RESULTS/ON_DOMAIN` and
`RESULTS/ON_REGIONS`. All seven are always there, also when they are empty.

## 3. The mesh

Every stage has its own copy of the mesh, because every reader looks for it there.

### 3.1 `MODEL/NODES`

| Name | Type, shape | Content |
|---|---|---|
| `ID` | `<i4` `(N, 1)` | 1 to N |
| `COORDINATES` | `<f8` `(N, 3)` | the problem's nodes, same rows, same bits |

### 3.2 `MODEL/ELEMENTS/33030-LadrunoLimitTet10[0:0]`

One group with this exact name holds all elements. Its attributes describe a straight ten-node tetrahedron:

| Name | Type | Value |
|---|---|---|
| `TOPOLOGY` | text | `tet` |
| `FAMILY` | text | `lagrange`. The velocities of contract §§10 and 12 are nodal values of the P2 functions of §3.3. Bernstein coefficients occur only for the jumps on facets, and no field here stores them |
| `ORDER` | int32 | 2 |
| `PARAM_DOMAIN` | text | `bary` |
| `RATIONAL` | int32 | 0 |
| `NUM_CTRL` | int32 | 10 |
| `NUM_GP` | int32 | 4 |
| `NDIR` | int32 | 3 |

| Name | Type, shape | Content |
|---|---|---|
| `CONNECTIVITY` | `<i4` `(E, 11)` | element id, then the ids of its ten nodes **in the order of §3.3** |
| `GP_PARAM` | `<f8` `(4, 3)`, in the group `QUADRATURE` | the four vertices: rows (1,0,0), (0,1,0), (0,0,1), (0,0,0) |
| `GP_WEIGHT` | `<f8` `(4,)`, in the group `QUADRATURE` | 1/24 each, the vertex rule on the reference volume 1/6. Its values are not checked |
| `GLOBAL_GP_COORDS` | `<f8` `(E, 12)` | optional, recommended: x, y, z of vertex 0 of the element, then of vertices 1, 2 and 3, bits copied from `COORDINATES`. It feeds the format's own geometry check |

**What the class name means.** OpenSees has no such element. The name says that these tetrahedra are cells of a conic program, that no element with
stiffness or material existed, and that the shape is given by the attributes above. The number is the next free element tag of the fork.
It must be a non-negative integer, because a reader drops a group whose name does not start with one. `SRC/classTags.h` holds it as
`ELE_TAG_LadrunoLimitTet10`.

### 3.3 The order of the ten nodes

The contract (§3.1) and the results format order the last two mid-edge nodes differently. **Every table of this file with one entry per node of an
element uses the format's order**: `CONNECTIVITY`, the columns of `elementVelocity`, and the second axis of `INTERIOR_ELEMENT_VELOCITY`.

| Position in the file, from 1 | 1 to 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|---|---|
| Edge between vertices, from 1 | the vertices | 1, 2 | 2, 3 | 3, 1 | 1, 4 | **3, 4** | **2, 4** |
| Local node of the contract, from 0 | 0 to 3 | 4 | 5 | 6 | 7 | **9** | **8** |

The step is a swap of the last two entries, and the same swap leads back.

*Why the ten velocities are swapped too.* A reader that pairs the velocity at position `a` with the node at position `a` of `CONNECTIVITY` is then
right without knowing this page. A writer that forgets this swap is caught: the converter swaps back, and the rebuilt hash differs. With the
contract's order in the file, the first reader would draw two velocities at each other's place, and nothing would say so. The hash does not cover
`CONNECTIVITY`, so a reader checks that order by the geometry: every mid-edge node lies at the midpoint of its edge of the table above, within
`TOL_GEOM_STRAIGHT` times the longest edge (`limit_mesh`). Without that check nothing would tell: at the four vertices the mid-edge functions are
zero, so the stress of a Lower sits in the right place with either order.

## 4. Result buckets

| Name | Group | Record array | Formulation | Columns |
|---|---|---|---|---|
| `material.stress` | `ON_ELEMENTS` | `sigma` | Lower, required | `sigma11,sigma22,sigma33,sigma12,sigma23,sigma13` at each of the four vertices |
| `VELOCITY` | `ON_NODES` | `velocity` | `upper.p2c-vertex.v0`, required | `Vx,Vy,Vz` at each node |
| `elementVelocity` | `ON_ELEMENTS` | `element_velocity` | `upper.p2d-jump-bernstein.v0`, required | `Vx_1,Vy_1,Vz_1,Vx_2,...,Vz_10` per element; the number is the position of §3.3 |
| `strainRate` | `ON_ELEMENTS` | `strain_rate` | both Uppers, optional | `d11,d22,d33,gamma12,gamma23,gamma13` at each of the four vertices |
| `dissipation` | `ON_ELEMENTS` | `dissipation` | both Uppers, optional | `dissipation` at each of the four vertices |

- **Numbers are copied, never changed.** The columns are the contract's order xx, yy, zz, xy, yz, zx. `sigma13` is its zx, the same number. Write it
  `13`: one of today's readers takes the label `31` for another quantity and leaves that shear out of its invariants. Shear strain rates are
  engineering.
- **Vertex `i`** of an element is local node `i` of the contract and row `i` of `GP_PARAM`. Stresses differ between elements that share a node.
- **`elementVelocity`** holds ten nodal velocities of each element. Neighbours may jump, so there is no single velocity at a node, and the file must
  not invent one.
- **The engine need not write `strainRate` and `dissipation`.** If a record has them, they are part of its hash and must be here.

Each bucket has `T = 1`. `ON_NODES/VELOCITY` holds its contents itself. Each of the others has one child, `33030-LadrunoLimitTet10[0:0:0]`, which
holds them:

| Name | Type, shape | Content |
|---|---|---|
| `ID` | `<i4` `(n, 1)` | 1 to n, with n = N for the nodal bucket and E for the others |
| `DATA` | `<f8` `(1, n, c)` | the record array, its trailing axes laid out in row-major order: `c` = 24, 3, 30, 24 and 4 for the five buckets |
| `STEP` | `<i4` `(1,)` | 0 |
| `TIME` | `<f8` `(1,)` | 0.0 |
| `DISPLAY_NAME` | text attribute | see below |
| `DIMENSION` | text attribute | see below |
| `DESCRIPTION` | text attribute | see below |
| `TYPE` | int32 attribute | 0 |
| `DATA_TYPE` | int32 attribute | 2 for stress and strain rate, 1 for the velocities, 0 for the dissipation |
| `PARTITION_REDUCTION` | text attribute | `NONE` |
| `COMPONENTS` | text attribute | `Vx,Vy,Vz`; only in `ON_NODES/VELOCITY` |
| `NUM_COLUMNS` | int32 attribute | `c`; in the element buckets |

The texts are literal, and a reader compares them, because they are the words meant for display (today's readers do not show them, §9):

| Bucket | `DISPLAY_NAME` | `DIMENSION` | `DESCRIPTION` |
|---|---|---|---|
| stress | `Stress (candidate)` | `F/L^2` | `Candidate field of an optimiser, not certified. Tension positive.` |
| nodal velocity | `Velocity (candidate)` | `L/t` | `Candidate field of an optimiser, not certified. Its size is a normalisation, not a predicted motion.` |
| element velocity | `Element velocity (candidate)` | `L/t` | `Candidate field of an optimiser, not certified. Its size is a normalisation, not a predicted motion. Each element has its own ten nodal values.` |
| strain rate | `Strain rate (candidate)` | `1/t` | `Candidate field of an optimiser, not certified. Engineering shear.` |
| dissipation | `Dissipation (candidate)` | empty, so absent | `Candidate field of an optimiser, not certified.` |

An element bucket also has the group `COLUMN_MAP`, with `k` blocks: `k` = 4, one per vertex, or `k` = 1 for `elementVelocity`.

| Name | Type, shape | Content |
|---|---|---|
| `COMP_NAMES` | text attribute | `k` lines joined by a line feed, without one at the end. Every line is the list of columns above |
| `LEVELS` | `<i4` `(k, 1)` | 4 for the stress, 1 for strain rate and dissipation, 0 for the element velocity |
| `GAUSS_ID` | `<i4` `(k, 1)` | 0, 1, 2, 3; for the element velocity -1 |
| `SECTION_TAG` | `<i4` `(k, 1)` | -1 |
| `FIBER_ID` | `<i4` `(k, 1)` | -1 |
| `NUM_COMP` | `<i4` `(k, 1)` | columns per block: 6, 6, 1, or 30 for the element velocity |
| `MULTIPLICITY` | `<i4` `(k, 1)` | 1 |

**`ON_DOMAIN` and `ON_REGIONS` stay empty.** ADR 237 §6 proposed `ON_DOMAIN/limitAnalysis` for the multiplier and the resultants. It would repeat
numbers of §5, and the two copies could differ. No reader shows it today, it has no place for a solve without a number, and `VALUE` is a multiplier
for two query forms and a power for the third, so one column name cannot be right.

## 5. `MODEL/LIMIT_ANALYSIS`

The rest of the record. What the contract lets anyone compute exactly is not stored: `format`, `format_version` as a key, and the `objective` of a
Lower.

### 5.1 Attributes

| Name | Type | Record key or meaning | Absent when |
|---|---|---|---|
| `LAYOUT_VERSION` | int32 | the version of this page, 1 | never |
| `RECORD_VERSION` | int32 | `format_version`, 0 | never |
| `RECORD_ARRAYS` | text | `arrays`, the NPZ name of the record: `<stem>.<query>.<formulation-id>.result.npz`, with the query and formulation of the stage. `<stem>` is the name of the `.la.h5` that was read, without folder and `.la.h5`, whatever the output is called; it is not empty. The name is part of the hash, so it is kept, also without a value and when the `.ladruno` is renamed. It holds no character below U+0020 and none of `/ \ : * ? " < >` and the vertical bar | never |
| `PROBLEM_SHA256` | text, 64 lower-case hex digits | `problem_sha256` | never |
| `RESULT_SHA256` | text, 64 lower-case hex digits | `result_sha256`, the hash of the **record** by contract §15.1, not of this file | never |
| `PRODUCER_NAME` | text | `producer.name`; the engine writes `ladruno-limit-engine` | empty |
| `PRODUCER_VERSION` | text | `producer.version` | empty |
| `SOLVER_NAME` | text | `solver.name`, the conic solver | empty |
| `SOLVER_VERSION` | text | `solver.version` | empty |
| `SOLVER_STATUS` | text | `solver_status`, one of the eight of contract §17.9 | never |
| `VALUE` | float64 | `value`, an estimate | null: the status has no value |
| `OBJECTIVE` | float64 | `objective` of an Upper | null. **Never written for a Lower**, where it is `-VALUE` by contract §15.3 |
| `INTERIOR_VALUE` | float64 | `interior_value` | the record has no such key; present exactly with `INTERIOR_SIGMA` |
| `WALL_TIME_S` | float64 | `wall_time_s`, seconds of the main solve | null |
| `N_FOOTINGS` | int32 | none: `n_f`, the rows of the footing tables | never |
| `PROBLEM_NAME` | text | none: the problem's `name`, for display | empty |
| `QUERY_FORM` | text | none: the query's `form`, for display. `VALUE` is the multiplier of the reference loads for `ray` and `fixed_components`, and a power for `support` | never |
| `UNITS_LENGTH` | text | none: the problem's label, for display | empty |
| `UNITS_FORCE` | text | none: the problem's label, for display | empty |

A number is stored exactly as it was hashed. A rounded time changes the record's hash. The contract does not fix the type of `wall_time_s` or of the
names and versions; here the first is a finite number or null, and the others are texts.

**`ladruno-limit-engine` is the engine's name and no other writer's**, and its `PRODUCER_VERSION` is never empty. A consumer can look for it when it
has to know that the engine accepted the problem, because the engine solves nothing that it refused to load. The name is covered by the hash, but it
is a claim: anyone can write it.

### 5.2 Datasets

| Name | Type, shape | Record key or array | Present |
|---|---|---|---|
| `SOLVER_SETTINGS` | one text of fixed or variable length, `(1,)` or scalar | `solver.settings` | always |
| `RESULTANT` | `<f8` `(n_f, 6)` | `resultant` | Lower |
| `INTERIOR_SIGMA` | `<f8` `(E, 4, 6)` | `interior_sigma` | Lower, optional |
| `EQUILIBRIUM_MULTIPLIER` | `<f8` `(E, 3)` | `equilibrium_multiplier` | Lower, optional. **The engine does not write it**: the contract gives it no sign, scale or unit |
| `FOOTING_VELOCITY` | `<f8` `(n_f, 6)` | `footing_velocity` | both Uppers |
| `INTERIOR_VELOCITY` | `<f8` `(N, 3)` | `interior_velocity` | `upper.p2c-vertex.v0`, optional |
| `INTERIOR_ELEMENT_VELOCITY` | `<f8` `(E, 10, 3)` | `interior_element_velocity`, nodes **in the order of §3.3** | `upper.p2d-jump-bernstein.v0`, optional |
| `INTERIOR_FOOTING_VELOCITY` | `<f8` `(n_f, 6)` | `interior_footing_velocity` | exactly with the interior velocity of its formulation |
| `APEX_ZERO` | `<i8` `(n_Z, 2)` | `apex_zero`, rows as in contract §19.2.1. Its indices count elements, vertices and facets **of the contract**; nothing is renumbered | both Uppers, optional, `n_Z >= 1` |
| `APEX_ZERO_DUAL` | `<f8` `(n_Z, 6)` | `apex_zero_dual` | optional, only with `APEX_ZERO` |

With `n_f = 0` the three footing tables have no rows, so they are absent, and a present one is refused. The interior fields are here and not in a
bucket, because a reader that finds two stresses for one element refuses both or shows either.

**`SOLVER_SETTINGS` is JSON text** (UTF-8, any JSON value, as one string in a dataset, because of the limit on attribute texts). The contract leaves
the content open. The text must read back to the values that were hashed: write a double with 17 significant digits or in its shortest exact form,
keep the difference between `null` and a missing key, between `true` and 1, and keep empty objects. No key occurs twice in one object. `NaN`,
`Infinity`, numbers that overflow and unpaired surrogates are refused. Hash the values you write, from one tree, not from a second list of the same
settings.

### 5.3 A solve without a value

The statuses `primal_infeasible`, `dual_infeasible`, `time_limit`, `iteration_limit`, `numerical_error` and `not_run` have no value. Such a result is
a stage too, with its mesh, settings and time, unless the file holds an earlier one of the same query and formulation that has a value (§6). `VALUE`, `OBJECTIVE` and `INTERIOR_VALUE` are absent, `SOLVER_SETTINGS` is the only dataset of this
group, and the four `RESULTS` groups are empty. Not even the last iterate is stored: a time limit gives no number.

`SOLVER_STATUS` is the contract's word. The solver's own word, and why the engine gave up, belong in `SOLVER_SETTINGS`.

## 6. Writing

1. **Before solving**, check everything that could refuse the finished result, so that nobody loses an hour of solving to find out:
   - **The texts.** The query id, the problem's name and its unit labels keep to the 60,000 bytes of §1.
   - **The name.** Build `RECORD_ARRAYS` and check it by §5.1. The contract accepts a query id such as `V/H=1`, but no file can have that name.
   - **The file.** If `<stem>.ladruno` is there, it must be a results file of this problem: `GENERATOR` and `FORMAT_VERSION` of §2.2, a minor version
     not above the writer's own, no links (§1), only stages that have a `MODEL/LIMIT_ANALYSIS` with the writer's `LAYOUT_VERSION` and this
     `PROBLEM_SHA256`, and a free number for the new stage. Anything else, the results of another problem included, is refused with `limit_target` and
     left as it is. So an edited problem needs another name for its results.
   - **The place.** An empty `.partial` can be made beside it, and is deleted again. Otherwise `limit_target`: a mistyped folder must not show only
     after the solve. A name that cannot be looked at, for instance for want of rights, counts as taken and not as free.
   - **Both.** No stage that stays has the same `RECORD_ARRAYS` when A to Z count as a to z (`array_names`). The queries `q` and `Q` of one problem
     cannot share a file.
2. Solve, and build the record: final fields, `value` and `objective`, document, hash (contract §15.1, negative zero as zero).
3. Look again, as in step 1. If the new result has no value and the file holds one of the same query and formulation that has a value, stop here:
   the file is not touched, no `.partial` is made, and the engine reports the failure (below). This is no refusal and has no code of §7.
4. Create `<stem>.ladruno.partial`, and only if no file has that name (`H5F_ACC_EXCL`). Otherwise it is somebody else's: take `.partial2`, then
   `.partial3`.
5. Write `INFO` and the new stage, and flush them. Then copy every stage of the old file except the one of the same query and formulation, whole and
   unread (`H5Ocopy`). In this order because `H5Ocopy` of HDF5 1.14.0 ends the process, and returns no error, when the disk is full or the old file is
   damaged. So look at the free space before it. If the copy cannot be made, the new result stays alone under its `.partial` name. The order inside it is free, because nobody reads this file yet, and so are HDF5's library version bounds. Check the status of every HDF5
   call, the closing ones included: a small dataset reaches the disk only there.
6. Close both files, then rename the new one over `<stem>.ladruno` with a call that replaces a file: `std::filesystem::rename`, or `MoveFileExW` with
   `MOVEFILE_REPLACE_EXISTING`. The C function `rename` does not replace on Windows, so every solve after the first would fail.

What follows from this:

- **A solve that dies changes nothing.** The old file is complete until the rename. If writing fails, the writer deletes its own `.partial`.
- **A finished result is not thrown away.** If step 3 refuses, or the rename fails because a viewer holds the file open (Windows), the writer leaves
  the complete file under its `.partial` name and says so in the error. After a refusal of step 3 that file holds the new result alone.
- **So look before deleting a `.partial`.** It is the rest of a dead process or a finished result. `check` (§8) accepts the second and refuses the
  first.
- **A new solve with a value replaces the result of the same query and formulation**, also when the earlier value was better. The stage and its space
  are gone, and the new one has a new number. A certificate of the old result names a `RESULT_SHA256` that is in no file any more.
- **A solve without a value never removes one with a value** (owner, 2027-01-02): a second try that runs out of time must not cost hours of work. It
  replaces only an earlier result that has no value either. An earlier value counts whatever it is, zero included, with either status that has one
  (`solved`, `almost_solved`). Nothing of the failed solve is stored, so the file does not show that it took place. Therefore the engine must
  report it: in its message the status, the solver's own word, the reason and the time, and that the file still holds the earlier result; and in
  what the command returns, so that a script does not take the old number for a new one. A reader sees the settings of the solve that gave
  the number.
- **Consumer stamps are not carried over.** `INFO/PROVENANCE` is empty after every write, because stamps such as `stage_names` describe the stages of
  the old file. The consumer stamps again.
- **One writer at a time.** Two processes that solve queries of one problem into one file both start from the old file, and the later rename drops the
  result of the other, and a failed solve can then remove a value after all. Give them different output names, and convert those files into
  different folders: their records have the same names, and `to-record` writes over files.

The file is never open for a reader while it is written, so none of the SWMR rules of [[ladruno_schema_v1]] §7b.2 are needed. Recommended for `DATA`:
chunks `(1, rows, c)` of at most 1 MiB, shuffle and deflate level 1, and no filter below 4 KiB, as the recorder does.

## 7. Refusals

| Code | When |
|---|---|
| `h5_format` | `GENERATOR` is not `Ladruno` |
| `h5_version` | `FORMAT_VERSION` is not 1, `FORMAT_MINOR_VERSION` is too small, or `LAYOUT_VERSION` is not 1 |
| `h5_missing` | a required attribute, group or dataset is absent, a required text is empty, or one half of a pair is (`INTERIOR_SIGMA` and `INTERIOR_VALUE`; the two interior velocities; `APEX_ZERO` of a dual); a file without a stage |
| `h5_unknown` | a name this page does not list for this formulation |
| `h5_dtype` | another type than the listed one, or a zero byte inside a text |
| `h5_shape` | another shape, a dataset without rows, a negative `N_FOOTINGS`, or an attribute text of more than 60,000 bytes |
| `h5_storage` | a filter that can lose a bit, external or virtual storage, values that are not stored, or a link in a stage |
| `limit_nonfinite` | a NaN or an infinity |
| `limit_stage` | `KIND`, `STEP` or `TIME` of a stage, or `SPATIAL_DIM`, `PARTITIONED` or `STORED_PRECISION` of the file, is not as listed |
| `limit_problem` | two stages are of different problems; or, with the problem given, the file is of another one, or `PROBLEM_NAME`, `QUERY_FORM`, `N_FOOTINGS` or a unit label differs from it |
| `limit_duplicate` | two stages have the same query and formulation |
| `limit_mesh` | ids, connectivity, node order, element attributes or the four points are not as in §3; or, with the problem given, the mesh is not the problem's |
| `limit_bucket` | ids, `STEP`, `TIME`, labels, column map or texts of a bucket are not as in §4 |
| `limit_status` | an unknown `SOLVER_STATUS`, or a number or an array beside a status without a value |
| `limit_settings` | `SOLVER_SETTINGS` is not JSON as §5.2 wants it |
| `array_names` | `RECORD_ARRAYS` is not as in §5.1, or two stages have the same one when A to Z count as a to z |
| `hash_mismatch` | the rebuilt hash is not `RESULT_SHA256`, or one of the two hash texts is not 64 lower-case hex digits |
| `limit_target` | the writer only: the path holds something that this result cannot be added to (§6, step 1) |

A file with several faults gets one of its codes; which one is not fixed. As in [[237f_limit_files]] §2.8, the codes are for a sound HDF5 file:
damaged bytes inside one give `h5_unknown` at best, and a path without an HDF5 file is an error of the operating system, without a code.

Codes of the contract come besides. Without the problem: `bound`, `formulation_unknown`, `formulation_not_admitted`, `query_form` and
`format_version`. With the problem, a reader refuses every result that the contract's `validate_result` refuses, with the same code: for instance a
query the problem does not have, or a malformed face `Z`.

A reader checks type and shape of a dataset before it reads it. A compressed dataset can be much larger in memory than in the file, so unlike the
`.la.h5` this file does not bound a reader's memory.

## 8. Conversion, both ways

**File to record**, for each stage:

| Record key | From |
|---|---|
| `format`, `format_version` | `ladruno-limit-result`, `RECORD_VERSION` |
| `arrays`, `problem_sha256`, `solver_status`, `result_sha256` | the attributes of §5.1 |
| `query_id`, `bound`, `formulation` | the stage's attributes, §2.3 |
| `producer`, `solver` | `{name, version}` and `{name, version, settings}` from §5; an absent text is `""` |
| `value` | `VALUE`; absent is null |
| `objective` | Upper: `OBJECTIVE`, absent is null. Lower: `-VALUE`, or null without a value. Equal bits, except that the objective of a Lower of value 0 can come back with the other sign |
| `wall_time_s` | `WALL_TIME_S`; absent is null |
| `interior_value` | `INTERIOR_VALUE`; absent means that the record has no such key |
| `sigma`, `strain_rate` | `DATA[0]` of the bucket, reshaped to `(E, 4, 6)` |
| `dissipation` | `DATA[0]` of the bucket, `(E, 4)` |
| `velocity` | `DATA[0]` of the bucket, `(N, 3)` |
| `element_velocity` | `DATA[0]` of the bucket, reshaped to `(E, 10, 3)`, then the last two nodes swapped back |
| `interior_element_velocity` | the dataset of §5.2, then the last two nodes swapped back |
| the other arrays | the datasets of §5.2 as they are |

With `n_f = 0`, and only for a result with a value, the converter puts back the empty arrays the contract requires: `resultant` or `footing_velocity`,
and `interior_footing_velocity` if the interior field is there, all `(0, 6)` of `<f8`. They are part of the hash. Then it rebuilds the hash of the
record and refuses a difference. It compares the mesh, the query and the display copies with the problem if it is given the problem file; **without it
the mesh is checked only by §3.3, because no hash in this file covers it.** It writes `RECORD_ARRAYS` and the JSON of the same name, `.json` instead
of `.npz`, **over files of the same names in that folder**. A result without a value gets an NPZ file that holds no array, so the name in the record
leads to a file. Nothing is written if one stage is refused, or if two names differ only in the case of a letter beyond A to Z, which Windows takes
for one file (`array_names`).

```text
python tests/limit_result_file.py check     <stem>.ladruno --problem <stem>.la.h5
python tests/limit_result_file.py to-record <stem>.ladruno <folder> --problem <stem>.la.h5
```

**Record to file** is the same table read from right to left. It needs the problem, for the mesh, `N_FOOTINGS` and the display copies, and it starts
with the contract's `validate_result`. Before it writes, it refuses what the file cannot hold, which is more than step 1 of §6 finds because JSON
holds more than a `.la.h5`: with `h5_dtype` a text of the producer, the solver or the problem that is no text, has a zero byte or an unpaired
surrogate, and a time or `interior_value` that is no number; with `h5_shape` a text that is too long; and with `array_names` a name that is not as in
§5.1.

## 9. What today's readers show

Run on 2027-01-01, on one file of the Python writer with a Lower, both Uppers and a solve without a value, 276 tetrahedra, all optional arrays.
apeGmsh and its viewer at `ad9796f61`.

| | fork `validate()` and geometry check | apeGmsh in Python | the viewer's file reader |
|---|---|---|---|
| The file | accepted | opens; four static stages | opens without a warning; four static stages |
| Lower stress | accepted | all six components, equal bits | all six, equal bits |
| Position of the vertices | exact | **wrong by up to 2.1 in a box 4 wide, with a warning**: it does not know the node order of this class | from the file's own points |
| Nodal velocity | accepted | read | read, equal bits |
| Element velocity | accepted | served as 30 columns per element | listed as not read |
| Strain rate, dissipation | accepted | not listed, without a word; asked for by name, 24 and 4 columns per element | read, equal bits |
| `MODEL/LIMIT_ANALYSIS`, `LIMIT_BOUND` | the part below | **not shown, without a word** | **not shown, without a word** |
| A solve without a value | accepted | a stage with 0 steps | a stage with 0 steps |
| Pairing with a `model.h5` | | binds it after comparing the coordinates, else warns | **refused until the file is stamped** with `fem_hash`; then by that hash alone |

**No reader says which stage is the Lower, what the number is, or that it is an estimate**, and none shows the display texts of §4. The fields look
like ordinary stress and velocity. A reader that wants to do better must read §2.3, §4 and §5.

**The viewer draws nothing from this file until a consumer stamps it** with the hash of a `model.h5`, and every write removes the stamp (§6). The mesh
it then draws is the model's, whatever the element class here is called. Its list of drawable classes matters only for a `model.h5` that was itself
rebuilt from a `.ladruno`. This class is not in it.

**A stamp is right only if the model's node ids are 1 to N, in the order of the rows.** The viewer joins nodal values to the model by id and compares
no coordinates. A model of the same mesh with its ids in reverse order was stamped without a warning and paired as "the mesh matches"; its velocities
would be drawn at other nodes, and nothing would say so. So a consumer stamps `fem_hash` only if the ids are equal, and translates them first if they
are not. That the two meshes agree row by row is not enough.

**The fork's own validator**, `ladruno_format.validate()`, knew nothing of limit stages. It now checks what needs no contract: that the three
attributes of §2.3 and the group come together, the minor version, the attributes that §5.1 marks *never* and `SOLVER_SETTINGS` are there, `VALUE` is
there exactly with a status that has one, no array stands beside another status, and every real number of the group and the buckets is `<f8`, finite
and stored without loss. The arrays, the mesh, the record and its hash need the contract, and `tests/limit_result_file.py` checks them.

## 10. What no hash covers

`RESULT_SHA256` covers the record: every key of §8 and every array. Not covered are

- the mesh: `COORDINATES`, `CONNECTIVITY`, the points. Only the comparison with the problem protects it;
- `PROBLEM_NAME`, `QUERY_FORM`, the unit labels and `N_FOOTINGS`, which the same comparison checks;
- labels, texts and column maps, which a reader compares with this page;
- `INFO`. Nothing proves which program wrote the file: `PRODUCER_NAME` is in the hash, but it is a claim (§5.1);
- the sign of a zero. Two arrays that differ only there have one hash. The file keeps the sign, except in the objective of a Lower (§8).

## 11. Decided by the owner, and steps before the merge

- **The element class (2027-01-02).** The mesh has a class of its own, `33030-LadrunoLimitTet10`, because it says what the file holds. Its price
  today: apeGmsh in Python places the vertex stresses only roughly, with a warning, until the class is in its list of known node orders, and a
  `model.h5` rebuilt from this file is not drawn until the class is in apeGmsh's response catalogue, of which the viewer has a pinned copy.
  `256-TenNodeTetrahedron` has neither problem, but claims elements that never existed.
- **A failed solve keeps an earlier value (2027-01-02).** The first draft let the last solve win whatever its status. The rule is now that of §6.
- **Not about this file.** How a consumer finds certificates, where its list of valid checker versions comes from, and how its rules for brackets and
  method reports are kept equal to the contract's stay open for the amendment of apeGmsh ADR 0147 (its D6).
- **The numbers (2027-01-02, recorded on #1118).** Minor version 6 and element tag 33030. No remote branch used either on that day: the highest minor
  version was 5, and the highest element tag 33029. Materials have a 33030 of their own in another registry. The minor version is set in two
  places, `ladruno_format.FORMAT_MINOR_VERSION_LIMIT` and `RESULTS_MINOR` of `LadrunoLimitIO.cpp`; a test compares them.
- **The C++ writer** is `writeResult` in `SRC/analysis/limit/LadrunoLimitIO.cpp`. The element tag is in `SRC/classTags.h`, with its manifest row.

## 12. What was not tested

- When this page was written, no C++ wrote the file; `tests/test_limit_engine_solve.py` now compares the engine's file with that of the Python writer. The encoding of the fork's helper (arrays of length 1, fixed-length texts without a closing zero) was imitated in Python and
  read.
- The fields of the optional arrays, of the queries beside the first, and of the results without a value are numbers made for the test, not solutions.
  The 15 stored results are small (at most 48 tetrahedra), and all their queries are of the form `ray`.
- No mesh above 4,823 tetrahedra. At that size, the certified Lower and jump Upper of both one-eighth pieces of the target footing (4,463 and 4,823)
  came back with equal documents, bits and hashes; the larger file has 4.6 MB, and each step took at most 0.1 s from Python. Copying the old stages
  costs one reading and one writing of the whole file per solve.
- The viewer's window was not started, only its file reader and its pairing. That velocities land on other nodes when the ids differ is read from its
  source.
- The second look of §6, step 3, and the `.partial` that stays after its refusal are in the C++ writer and tested there. The Python writer solves
  nothing, so nothing can happen between the two looks. That a failed solve keeps an earlier value is in the writer and tested, but not the report that the engine owes.
- The rename over a file that another program holds open was run with a Python reader on Windows: it fails, and the complete `.partial` stays. The
  C++ writer does the same with `MoveFileExW`. A power failure between closing and renaming was not considered: the writer does not force the data to
  the disk.
