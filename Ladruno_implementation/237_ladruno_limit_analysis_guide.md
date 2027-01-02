---
title: "WP-237f — the limit-analysis engine (`limitAnalysis`): user guide"
project: Ladruno
tags: [limit-analysis, wp-237f, guide]
related:
  - "[[237_ladruno_limit_analysis_adr]]"
  - "[[237f_limit_files]] (the two files)"
  - "tests/limit_interface.md (the contract: units, signs, formulations, refusal codes)"
---

# The limit-analysis engine (`limitAnalysis`): user guide

`limitAnalysis` turns a limit-analysis problem into the conic program whose optimum bounds the collapse load: a Lower bound from a
stress field, or an Upper bound from a velocity field. It writes that program to a file for a solver outside OpenSees (`export`), or it hands
the program to a solver adapter and stores the result (`solve`). **A value that it reports is an estimate.** Only the independent checker of the
contract can certify it as a bound.

The command needs no model, no analysis and no Domain. It works the same in Python (`opensees`) and in classic Tcl (`OpenSees.exe`).

## A minimal run

```python
import opensees as ops

ops.limitAnalysis("problem", "-file", "footing.la.h5")      # returns the problem's hash
for name in ops.limitAnalysis("info")["formulations"]:
    ops.limitAnalysis("export", "-query", "q", "-formulation", name, "-file", f"footing.q.{name}.program.h5")
```

```tcl
limitAnalysis problem -file footing.la.h5
limitAnalysis export -query q -formulation lower.p1d-vertex.v0 -file footing.q.lower.p1d-vertex.v0.program.h5
```

## Commands

| Command | What it does |
|---|---|
| `limitAnalysis problem -file <path>` | reads and validates a `.la.h5` file, and returns its `PROBLEM_SHA256`. It replaces the problem that was loaded. If the file is refused, no problem is loaded |
| `limitAnalysis export -query <id> -formulation <id> -file <path>` | writes the program of one query and one formulation. `<path>` is the whole name; nothing is added to it |
| `limitAnalysis solve -query <id> -formulation <id> -file <stem>.ladruno [-adapter <path>] [-linearSolver <name>] [-timeLimit <seconds>] [-threads <n>]` | solves one program and stores the result in the file. See "Solving" below |
| `limitAnalysis info` | a dictionary: `formulations`, `hdf5`, `loaded` and, with a problem loaded, `file`, `name`, `problem_sha256`, `queries`, and the numbers of `nodes`, `elements`, `interiorFacets`, `exteriorFacets`, `regions`, `boundarySets` and `footings` |
| `limitAnalysis reset` | forgets the problem. `wipe` does it too |

The options of a command go in any order, each of them once. Python removes blanks at both ends of every text argument, so do not pass a
text with blanks at its ends from Python (#1720): a query id or a file name that starts or ends with a blank can only be used from Tcl. Python
also cuts a text at a zero byte, so `"q\0x"` asks for the query `q`.

There is no `material` and no `query` sub-command, because the problem file already holds the strengths and the queries, and its hash
covers them. A second way to give them would let the program and the hash disagree.

## Formulations

| Id | Bound | Field | Use |
|---|---|---|---|
| `lower.p1d-vertex.v0` | Lower | linear stress in each element, with continuous tractions | every problem |
| `upper.p2c-vertex.v0` | Upper | quadratic velocity, continuous | the control. It locks on some meshes, and then its program has no solution |
| `upper.p2d-jump-bernstein.v0` | Upper | quadratic velocity in each element, with jumps between elements | the production Upper |

The jump Upper is refused with `formulation_not_applicable` when any region has `ALPHA` of 1/√12 ≈ 0.2887 or more: above that
value no velocity jump is admissible. The other two accept every `ALPHA` below 1/√3.

Strength criteria are `von_mises` (`K`) and `drucker_prager` (`K`, `ALPHA`), and they belong to the problem file, not to `nDMaterial`. `tresca` and
`mohr_coulomb` are refused with `criterion_reserved`.

## Solving

```python
out = ops.limitAnalysis("solve", "-query", "q", "-formulation", "lower.p1d-vertex.v0", "-file", "footing.ladruno", "-timeLimit", 600)
if "value" in out:
    print(out["status"], out["value"])
```

**The solver is not a part of OpenSees.** It is a shared library behind a small C interface (`SRC/analysis/limit/LadrunoLimitAdapter.h`). The
command takes the first of these that is given: the option `-adapter`, the environment variable `LADRUNO_LIMIT_ADAPTER`, and
`ladruno_limit_adapter.dll` (`.so` on Linux) beside the program or the Python module. Without one, `solve` is refused with `no_adapter`, and every
other command works as before.

The command returns a dictionary:

| Key | Meaning |
|---|---|
| `status` | the contract's status. Only `solved` and `almost_solved` come with a value |
| `value` | the load factor, or `dᵀR` for a `support` query. **The key is absent when there is no value** |
| `reason` | why there is no value |
| `interior` | Lowers only: `stored`, `not needed`, or `missing` (see below) |
| `stored`, `stage`, `resultSha256` | `stored` is 1 when the result is in the file, and then the other two say where and with which hash |
| `statusRaw`, `iterations`, `wallTime` | the solver's own word, its iterations and its seconds, of the one solve that gave the status. The other attempts and the interior field are in the file's `SOLVER_SETTINGS`, under `steps` |
| `adapter`, `file` | the two paths |

- **The value is computed from the stored field**, not taken from the solver's objective.
- **A solve without a value is not an error.** It prints a warning with the status, the reason and the time. An earlier result with a value stays
  in the file, the warning says so, and `stored` is 0.
- **`-timeLimit`** holds for the whole run with all its attempts. The solver looks at its clock only between iterations, and late, so a run can
  last two iterations longer, and never less than its setup. A solution that is only almost converged when a limit ends the run gives no value.
- **`-linearSolver`** is a name the adapter knows: `mkl` when the computer has Intel MKL, else `faer`, unless you name another. When the one you name is
  missing, the status is `not_run`. On Windows the adapter finds MKL through `PATH`, `MKLROOT` or `MKL_PARDISO_PATH` (the folder of `mkl_rt*.dll`).
  The rest of MKL must lie beside `mkl_rt`; otherwise the adapter
  leaves MKL out, because MKL ends the whole program when it misses a part.
- **`-threads`** is for `faer`. Without it the engine uses one thread up to 1,500 tetrahedra and at most four above. More did not pay: on a busy
  24-thread workstation a Lower of 768 tetrahedra took 1.9 s with one thread and 11 s with all of them. `mkl` takes its number from `MKL_NUM_THREADS`.
- **A Lower with fixed loads, or with a strength `K` of zero, needs a second stress field**, one that carries the same fixed loads strictly inside the
  yield surface. The checker mixes a little of it into the solution. The engine solves a second program for it. With `interior` = `missing` the
  value is stored, but the checker cannot certify it; the warning says why. For some problems no such field exists, for example soil without cohesion
  beside an unloaded free face.
- **The solver runs inside OpenSees.** If it runs out of memory, the whole program can end. The results that earlier commands stored are safe.

`<stem>.ladruno` holds all results of one problem. [[237f_limit_results]] describes it, and lists the refusals for a file that belongs to another
problem or to no limit analysis, and for a place where no file can be written (`limit_target`, before the solve). `array_names` is the refusal for names that could not be told apart or written as files; it also
asks that the problem file is called `<stem>.la.h5`.

## The files

[[237f_limit_files]] has every name and type of both files. Two ways to write a problem:

- `tests/limit_problem_file.py to-h5 <stem>.problem.json` converts a record of the contract.
- From Python, `limit_problem_file.write_problem(path, doc, arrays)` writes the record directly.

The same script turns an exported program into the JSON and NPZ record: `limit_problem_file.py program <file>.program.h5`.

The program is `minimise cᵀx` subject to `A x + s = b`, with `s` zero on the first `N_ZERO` rows and in the listed second-order cones on
the rest. `A` is stored by columns. Multiply the optimum by `OBJECTIVE_SIGN` to get the bound: on the load
factor for `ray` and `fixed_components`, and on the power `dᵀR` of the footing resultants in the given direction `d` for `support`.

## Refusals

A refusal is an error: an exception in Python, and a caught `1` in Tcl. The reason goes to stderr with the code of the contract first:

```text
WARNING limitAnalysis problem -- element_curved: element 14
```

The codes of the file are in §2.8 of the files page, and those of the problem in `validate_problem` of `tests/test_limit_contract.py`, the
executable form of the contract. A problem with two faults gets the code of the first check that fails.

- **`h5_storage`: a dataset is not stored as one plain block.** It is chunked, compressed, virtual or external, or it was never written. Write every
  dataset whole; with h5py that is `create_dataset(name, data=values)` and nothing more, because `chunks`, `maxshape` and `compression` all make
  chunks. The engine checks this before it reads, so no dataset can state more values than its file has room for. Rows that were left out of a plain
  block are not noticed here: HDF5 reserves the whole block at the first write, and only the hash of the intended values shows them.
- **A failed export leaves no program** under its name. An older program there is deleted, because it could pass for the one that was refused.
  If it cannot be deleted, the message says that it is still there; on Windows this happens while another program has it open. A command with
  a missing or misspelled option changes no file.
- **Another kind of file is never replaced.** If `<path>` exists and is not an exported program, the export is refused and the file stays as it was.
  The same holds for a file that appears under that name while the export runs, and for an older program that another program has open for writing.
- **OpenSeesSP, OpenSeesMP and `openseesmp` refuse the command.** One problem is one sequential assembly.
- **A build without HDF5** refuses `problem` and `export` with `no_hdf5`. HDF5 1.12 or later is needed.

## Size

Time and memory grow linearly with the mesh, and the matrix is held once. Measured on 2027-01-01 on a 24-thread Windows workstation
shared with other builds, a cube of 41,154 tetrahedra:

| Formulation | Variables | Non-zeros | Read | Assemble | Write | Largest memory of the process |
|---|---|---|---|---|---|---|
| `lower.p1d-vertex.v0` | 0.99 million | 4.3 million | 0.2 s | 0.5 s | 0.1 s | 0.11 GiB |
| `upper.p2c-vertex.v0` | 1.17 million | 7.5 million | 0.2 s | 0.7 s | 0.2 s | 0.16 GiB |
| `upper.p2d-jump-bernstein.v0` | 3.66 million | 17.7 million | 0.2 s | 1.7 s | 0.5 s | 0.39 GiB |

## Limits

- No certificate. The certificate checker of the contract up to version 0.3.2 could certify a false bound
  for a file with a wrong row in `FACETS` (#1719). Version 0.3.3 refuses such a file, and takes a certificate of 0.3.1 or 0.3.2 only together
  with its problem.
- Only the query forms `ray`, `fixed_components` and `support`, and only bonded footings.
- Straight-sided 10-node tetrahedra in VTK order. A mid-edge node is checked against the middle of its edge and then not used.
- Two rows can differ between two correct writers on a facet whose normal has two equal smallest components, because the tangent basis
  starts from the smallest one. The engine evaluates the normal as contract §5 writes it, without fused multiply-add.

## Tests

`tests/test_limit_engine.py` puts known fields through every row of the three programs, puts the stored results of `tests/data/limit` into the
exported rows, and validates every P0 case; its finer meshes are in the slow tier (71 s on one core of an Esmeralda node). `tests/test_limit_engine_command.py` has a
malformed file for every refusal code that a file can reach, and compares Python with Tcl. `tests/test_limit_problem_file.py` tests the Python
reader and writer of the two files without the engine.

`tests/test_limit_engine_identity.py` compares the exported programs with those of the Python reference, which was written separately. It is
in Zone-A. Its meshes 2 and finer are in the slow tier (57 to 81 s on the workstation above), and no CI job runs them.

`tests/test_limit_engine_solve.py` tests `solve` without a solver: it compiles a fake adapter that gives back stored solutions, and passes every
file to the reader of `tests/limit_result_file.py`.

The mutation family is `LIMIT`: four mutants change the program, and five switch off one rule of the problem file each.
