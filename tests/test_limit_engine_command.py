"""The `limitAnalysis` command (WP-237f part 1): what it refuses, what it keeps, and the same file from both interpreters.

The malformed files are those of ladruno_limit_bad_files.py. The engine and tests/limit_problem_file.py refuse each one with the
same code, the one that the contract or the layout page gives it.

The mutants LAXSTORAGE, ZEROTEXT, SHAREDNODE, ONEVERTEX and IDLELOAD of family LIMIT die here, each in
test_a_malformed_file_is_refused_by_its_code on the files of its rule.
"""

import os
import re
import subprocess
import sys
from pathlib import Path

import h5py
import numpy as np
import pytest

import ladruno_limit_bad_files as bad_files
import limit_problem_file as files
import test_limit_contract as contract
from _tcl_exe import REPO
from ladruno_limit_engine_harness import (CONTROL, FORMULATIONS, JUMP, LOWER, export, load, ops, refusal, run_tcl, sealed)

pytestmark = pytest.mark.zone_a


def plate():
    return contract.load_document(contract.DATA / "vm_plate_shear.m0.problem.json")


def export_args(path, query="q", formulation=LOWER):
    return "export", "-query", query, "-formulation", formulation, "-file", str(path)


@pytest.fixture(autouse=True)
def no_problem_left():
    ops.limitAnalysis("reset")
    yield
    ops.limitAnalysis("reset")


# --- the problem file ------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("item", bad_files.refused(), ids=lambda item: item.name)
def test_a_malformed_file_is_refused_by_its_code(item, tmp_path):
    path = item.write(tmp_path)
    with pytest.raises(contract.ContractError) as error:
        files.read_problem(path)
    assert error.value.code == item.code
    message, code = refusal("problem", "-file", str(path))
    assert code == item.code, message


@pytest.mark.parametrize("item", bad_files.accepted(), ids=lambda item: item.name)
def test_an_unusual_file_is_read_with_its_hash(item, tmp_path):
    """Other encodings of attributes, text in UTF-8, absent labels, negative zeros: the hash covers what was read."""
    path = item.write(tmp_path)
    doc, _ = files.read_problem(path)
    assert ops.limitAnalysis("problem", "-file", str(path)) == doc["problem_sha256"]


def test_every_code_of_the_problem_has_a_file():
    """No code that a .la.h5 file can reach in validate_problem or read_problem is left untested."""
    sources = [(contract.__file__, r"^def (?:_validate_query|validate_problem|_validate_problem_arrays)\(.*?(?=^def )"),
               (files.__file__, r"^# --- problem -.*?(?=^# --- program -)")]
    codes = set()
    for path, block in sources:
        text = open(path, encoding="utf-8").read()
        for part in re.findall(block, text, flags=re.S | re.M):
            codes |= set(re.findall(r"(?:require|fail)\((?:[^\"]*?, )?\"([a-z_0-9]+)\"", part))
    assert len(codes) > 30
    assert codes - {item.code for item in bad_files.refused()} <= {
        # of the JSON and NPZ record only: in a .la.h5 file these are h5_format, h5_missing, h5_dtype, h5_shape and h5_index
        "format", "array_names", "array_dtype", "array_shape", "footings"}


def test_a_file_that_cannot_be_opened(tmp_path):
    (tmp_path / "text.la.h5").write_text("not HDF5")
    for name in ("absent.la.h5", "text.la.h5"):
        message, code = refusal("problem", "-file", str(tmp_path / name))
        assert code is None and name in message


@pytest.mark.parametrize("change", [-1, 1], ids=["one row less", "one row more"])
@pytest.mark.parametrize("name", ["MESH/ELEMENT_REGION", "MESH/FACET_SET", "LOADS/T0", "LOADS/T1"])
def test_rows_that_do_not_match_are_refused(name, change, tmp_path):
    """All rows are written, so only the comparison with the other arrays can refuse them."""
    path = tmp_path / "rows.la.h5"
    files.write_problem(path, *plate())
    with h5py.File(path, "r+") as file:
        values = file[name][()]
        del file[name]
        file[name] = values[:-1] if change < 0 else np.concatenate([values, values[-1:]])
    with pytest.raises(contract.ContractError) as error:
        files.read_problem(path)
    message, code = refusal("problem", "-file", str(path))
    assert code == error.value.code == "h5_shape" and name in message


def test_provenance_changes_neither_the_hash_nor_the_program(tmp_path):
    """Two files of one problem, one with /PROVENANCE: the same hash, the same info and byte for byte the same program arrays."""
    doc, arrays = plate()
    found = []
    for name, texts in (("without", None), ("with", {"generator": "apeGmsh", "footing_part": "[0.25]", "apegmsh_note": "x"})):
        folder = tmp_path / name
        folder.mkdir()
        files.write_problem(folder / "p.la.h5", doc, arrays, texts)
        assert ops.limitAnalysis("problem", "-file", str(folder / "p.la.h5")) == doc["problem_sha256"]
        info = ops.limitAnalysis("info")
        assert info.pop("file") == str(folder / "p.la.h5")
        found.append((info, [export(folder, "q", formulation) for formulation in FORMULATIONS]))
    (info, programs), (info_with, programs_with) = found
    assert info == info_with
    for (left, left_arrays), (right, right_arrays) in zip(programs, programs_with):
        assert left == right and left["problem_sha256"] == doc["problem_sha256"]
        assert {key: value.tobytes() for key, value in left_arrays.items()} == {key: value.tobytes() for key, value in right_arrays.items()}


def test_a_path_outside_ascii(tmp_path):
    folder = tmp_path / "cálculo φ"
    folder.mkdir()
    doc, arrays = plate()
    load(folder, doc, arrays, "zapata ñ.la.h5")
    record, data = export(folder, "q", LOWER)
    contract.validate_program(record, data, doc, arrays)


# --- the state -------------------------------------------------------------------------------------------------------

def test_info_reset_and_wipe(tmp_path):
    empty = ops.limitAnalysis("info")
    assert empty == {"formulations": list(FORMULATIONS), "hdf5": 1, "loaded": 0}
    doc, arrays = plate()
    path = load(tmp_path, doc, arrays)
    info = ops.limitAnalysis("info")
    assert (info["loaded"], info["file"], info["name"], info["problem_sha256"], info["queries"]) == (
        1, str(path), doc["name"], doc["problem_sha256"], ["q"])
    interior, exterior = contract.mesh_facets(arrays["tets"])
    assert [info[key] for key in ("nodes", "elements", "interiorFacets", "exteriorFacets", "regions", "boundarySets",
                                  "footings")] == [len(arrays["nodes"]), len(arrays["tets"]), len(interior), len(exterior),
                                                   len(doc["regions"]), len(doc["boundary_sets"]), 1]
    for forget in (lambda: ops.limitAnalysis("reset"), ops.wipe):
        load(tmp_path, doc, arrays)
        forget()
        assert ops.limitAnalysis("info") == empty
        assert "no problem is loaded" in refusal(*export_args(tmp_path / "x.program.h5"))[0]


def test_a_refused_problem_leaves_none_and_a_usage_error_changes_nothing(tmp_path):
    doc, arrays = plate()
    load(tmp_path, doc, arrays)
    refusal("problem", "-fil", "x")
    refusal("problem")
    assert ops.limitAnalysis("info")["loaded"] == 1
    refusal("problem", "-file", str(tmp_path / "absent.la.h5"))
    assert ops.limitAnalysis("info")["loaded"] == 0


# --- export ----------------------------------------------------------------------------------------------------------

def test_export_refusals_leave_no_file(tmp_path):
    doc, arrays = plate()
    load(tmp_path, doc, arrays)
    out = tmp_path / "x.program.h5"
    for query, formulation, want in (("other", LOWER, "query_mismatch"), ("q", "lower.p2.v0", "formulation_not_admitted"),
                                     ("q", "lower.p1d-vertex.V0", "formulation_not_admitted")):
        assert refusal(*export_args(out, query, formulation))[1] == want
        assert not out.exists()
    ops.limitAnalysis(*export_args(out))
    assert out.exists()
    assert refusal(*export_args(out, "other"))[1] == "query_mismatch"
    assert not out.exists()  # the older program would pass for the one that was refused
    message, code = refusal(*export_args(tmp_path / "no folder" / "x.program.h5"))
    assert code is None and "cannot create" in message
    assert sorted(path.name for path in tmp_path.iterdir()) == ["p.la.h5"]


def test_the_jump_upper_is_refused_where_no_jump_is_admissible(tmp_path):
    """Contract 12.2: alpha >= 1/sqrt(12), in any region, also one without an element."""
    doc, arrays = plate()
    doc["regions"].append({"name": "steep", "criterion": "drucker_prager", "k": 1.0, "alpha": 0.3, "b0": [0.0] * 3,
                           "b1": [0.0] * 3})
    sealed(doc, arrays)
    load(tmp_path, doc, arrays)
    for formulation in (LOWER, CONTROL):
        contract.validate_program(*export(tmp_path, "q", formulation), doc, arrays)
    assert refusal(*export_args(tmp_path / "x.program.h5", "q", JUMP))[1] == "formulation_not_applicable"


def test_export_never_replaces_another_file(tmp_path):
    doc, arrays = plate()
    problem = load(tmp_path, doc, arrays)
    notes = tmp_path / "notes.txt"
    notes.write_text("keep me")
    for path in (problem, notes):
        before = path.read_bytes()
        assert "is not an exported program" in refusal(*export_args(path))[0]
        assert path.read_bytes() == before


def test_export_keeps_a_file_under_its_temporary_name(tmp_path):
    load(tmp_path, *plate())
    path, notes = tmp_path / "x.program.h5", tmp_path / "x.program.h5.partial"
    notes.write_text("my notes")
    ops.limitAnalysis(*export_args(path))
    assert files.read_program(path)[0]["formulation"] == LOWER
    assert notes.read_text() == "my notes" and sorted(tmp_path.glob("x.*")) == [path, notes]


WATCHER = """
import glob, sys, time
path = sys.argv[1]
print("ready", flush=True)
end = time.time() + 60
while time.time() < end and not glob.glob(path + ".partial*"):
    pass
try:
    with open(path, "x") as file:
        file.write("notes")
    print("written")
except FileExistsError:
    print("late")
"""


def test_a_file_that_appears_during_the_export_is_kept(tmp_path):
    """Another process saves a file under the name as soon as the export has begun to write."""
    load(tmp_path, *plate())
    for i in range(40):
        path = tmp_path / f"x{i}.program.h5"
        watcher = subprocess.Popen([sys.executable, "-c", WATCHER, str(path)], stdout=subprocess.PIPE, text=True)
        assert watcher.stdout.readline().strip() == "ready"
        try:
            ops.limitAnalysis(*export_args(path))
            exported = True
        except ops.OpenSeesError:
            exported = False
        written = watcher.communicate(timeout=90)[0].strip() == "written"
        assert exported != written and not list(tmp_path.glob("*.partial*"))
        if written:
            assert path.read_text() == "notes"
            return
    pytest.skip("the other process was late 40 times")


FULL_DISK = """
import resource, sys
from ladruno_limit_engine_harness import LOWER, ops
source, out, limit = sys.argv[1], sys.argv[2], int(sys.argv[3])
ops.limitAnalysis("problem", "-file", source)
resource.setrlimit(resource.RLIMIT_FSIZE, (limit, resource.RLIM_INFINITY))
try:
    ops.limitAnalysis("export", "-query", "q", "-formulation", LOWER, "-file", out)
    print("RESULT exported")
except ops.OpenSeesError:
    print("RESULT refused")
"""


# ci-coverage: partial -- this test needs RLIMIT_FSIZE, so it runs in the Ubuntu CI and not on Windows; the one on deleting an
# open older program is for Windows, which keeps such a file, and runs locally. No CI job builds OpenSeesSP, OpenSeesMP or
# openseesmp, so test_the_parallel_programs_refuse runs locally only, where they are built. All other tests run on both.
@pytest.mark.skipif(os.name == "nt", reason="Windows has no limit on the size of a file")
def test_an_export_that_cannot_write_all_of_it_leaves_nothing(tmp_path):
    """A full disk, imitated: no file may grow beyond the limit, from nothing at all to one byte too few."""
    source = load(tmp_path, *plate())
    export(tmp_path, "q", LOWER)
    size = (tmp_path / f"p.q.{LOWER}.program.h5").stat().st_size
    before = sorted(tmp_path.iterdir())
    for limit in [0, 1, 512, *range(1024, size - 1, max(1, size // 12)), size - 1, size]:
        done = subprocess.run([sys.executable, "-c", FULL_DISK, str(source), str(tmp_path / "x.h5"), str(limit)], cwd=REPO / "tests",
                              capture_output=True, text=True, timeout=120)
        result = [line for line in done.stdout.splitlines() if line.startswith("RESULT")]
        if limit == size:
            assert result == ["RESULT exported"], done.stderr
            files.read_program(tmp_path / "x.h5")
        else:
            assert result == ["RESULT refused"] and sorted(tmp_path.iterdir()) == before, (limit, done.stderr)


OPEN_FOR_WRITING = """
import sys
import h5py
from ladruno_limit_engine_harness import LOWER, ops, refusal
source, out = sys.argv[1:]
export = "export", "-query", "q", "-formulation", LOWER, "-file", out
ops.limitAnalysis("problem", "-file", source)
ops.limitAnalysis(*export)
with h5py.File(out, "r+"):
    print("RESULT", refusal(*export)[0])
"""


def test_an_older_program_open_for_writing_is_left(tmp_path):
    """On Linux only HDF5's file lock shows that the file is open. HDF5 reads HDF5_USE_FILE_LOCKING when it is loaded, and other
    tests of a full run switch the lock off for the whole process, so this test has a process of its own."""
    source, path = load(tmp_path, *plate()), tmp_path / "x.program.h5"
    env = {name: value for name, value in os.environ.items() if name != "HDF5_USE_FILE_LOCKING"}
    done = subprocess.run([sys.executable, "-c", OPEN_FOR_WRITING, str(source), str(path)], cwd=REPO / "tests", env=env,
                          capture_output=True, text=True, timeout=120)
    assert done.returncode == 0 and "RESULT WARNING limitAnalysis export" in done.stdout, done.stdout + done.stderr
    assert "another program has it open" in done.stdout or "cannot be deleted" in done.stdout
    assert files.read_program(path)[0]["formulation"] == LOWER


@pytest.mark.skipif(os.name != "nt", reason="only Windows keeps an open file from being deleted")
def test_an_older_program_that_cannot_be_deleted_is_named(tmp_path):
    load(tmp_path, *plate())
    path = tmp_path / "x.program.h5"
    ops.limitAnalysis(*export_args(path))
    with h5py.File(path, "r"):
        for query in ("q", "no such query"):
            assert "cannot be deleted, and it is still there" in refusal(*export_args(path, query))[0]


def test_export_replaces_an_older_program(tmp_path):
    doc, arrays = plate()
    load(tmp_path, doc, arrays)
    out = tmp_path / "x.program.h5"
    for formulation in (LOWER, CONTROL):
        ops.limitAnalysis(*export_args(out, "q", formulation))
        assert files.read_program(out)[0]["formulation"] == formulation


def test_the_program_file_is_the_layout(tmp_path):
    """237f_limit_files.md 3: exact types, contiguous datasets, and nothing else in the file."""
    doc, arrays = plate()
    load(tmp_path, doc, arrays)
    record, data = export(tmp_path, "q", JUMP)
    files.write_program(tmp_path / "twin.h5", record, data)
    with h5py.File(tmp_path / f"p.q.{JUMP}.program.h5") as mine, h5py.File(tmp_path / "twin.h5") as twin:
        assert set(mine) == set(twin) and set(mine.attrs) == set(twin.attrs)
        for name in twin:
            assert mine[name].dtype == twin[name].dtype and mine[name].shape == twin[name].shape
            assert mine[name].chunks is None and mine[name].compression is None and not len(mine[name].attrs)


@pytest.mark.parametrize("args", [
    (), ("solve",), ("info", "x"), ("reset", 1), ("problem",), ("problem", "-file"), ("problem", "-file", 3),
    ("problem", "-file", "a", "-file", "b"), ("problem", "a"), ("export", "-query", "q"),
    ("export", "-query", "q", "-formulation", LOWER, "-file", "x", "-scale", "1"),
], ids=str)
def test_usage_errors(args):
    from ladruno_limit_engine_harness import captured
    with captured() as text, pytest.raises(ops.OpenSeesError):
        ops.limitAnalysis(*args)
    assert text.getvalue().startswith("WARNING limitAnalysis ")


# --- the other programs ----------------------------------------------------------------------------------------------

def test_tcl_writes_the_same_programs(tmp_path):
    doc, arrays = plate()
    load(tmp_path, doc, arrays)
    bad = tmp_path / "bad.la.h5"
    files.write_problem(bad, doc, arrays)
    with h5py.File(bad, "r+") as root:
        root.attrs["NAME"] = "another name"
    exports = "\n".join(f"limitAnalysis export -file tcl.{name}.h5 -formulation {name} -query q" for name in FORMULATIONS)
    text = run_tcl(f"""
puts "SHA [limitAnalysis problem -file p.la.h5]"
{exports}
puts "ELEMENTS [dict get [limitAnalysis info] elements]"
puts "CAUGHT [catch {{limitAnalysis export -file tcl.x.h5 -formulation upper -query q}}] [file exists tcl.x.h5]"
wipe
puts "LOADED [dict get [limitAnalysis info] loaded]"
puts "CAUGHT [catch {{limitAnalysis problem -file bad.la.h5}}]"
""", tmp_path)
    assert f"SHA {doc['problem_sha256']}" in text and f"ELEMENTS {len(arrays['tets'])}" in text and "LOADED 0" in text
    assert "CAUGHT 1 0" in text and text.count("CAUGHT 1") == 2
    assert "limitAnalysis export -- formulation_not_admitted" in text and "limitAnalysis problem -- hash_mismatch" in text
    for name in FORMULATIONS:
        mine, its = export(tmp_path, "q", name), files.read_program(tmp_path / f"tcl.{name}.h5")
        assert {**mine[0], "arrays": ""} == {**its[0], "arrays": ""}
        assert all(np.array_equal(mine[1][key], its[1][key]) for key in mine[1])


def parallel_program(name):
    """(mpiexec, the program or module), by the variables of the other MPI tests and then in dist/. None for what is not there."""
    exe, module = (".exe", ".pyd") if os.name == "nt" else ("", ".so")
    mpiexec = Path(os.environ.get("LADRUNO_MPIEXEC") or REPO / "dist" / "openseesmp" / f"mpiexec{exe}")
    mp = Path(os.environ.get("LADRUNO_MP_EXE") or REPO / "dist" / "bin" / f"OpenSeesMP{exe}")
    target = {"OpenSeesMP": mp, "OpenSeesSP": mp.with_name(f"OpenSeesSP{exe}"),
              "openseesmp": REPO / "dist" / "openseesmp" / f"openseesmp{module}"}[name]
    return [path if path.is_file() else None for path in (mpiexec, target)]


PARALLEL_PYTHON = """
import openseesmp as ops
try:
    ops.limitAnalysis('info')
    print('CAUGHT 0')
except ops.OpenSeesError:
    print('CAUGHT 1')
"""


@pytest.mark.parametrize("program", ["OpenSeesSP", "OpenSeesMP", "openseesmp"])
def test_the_parallel_programs_refuse(program, tmp_path):
    """The refusal is an error that a script can catch, and not only a message: these programs return 0 after a script error."""
    mpiexec, target = parallel_program(program)
    if mpiexec is None or target is None:
        pytest.skip(f"{program} or mpiexec is not built here")
    (tmp_path / "deck.tcl").write_text('puts "CAUGHT [catch {limitAnalysis info}]"\n', encoding="utf-8")
    run = [sys.executable, "-c", PARALLEL_PYTHON] if program == "openseesmp" else [str(target), "deck.tcl"]
    path = [str(mpiexec.parent), str(target.parent), str(REPO / "dist" / "bin"), os.environ["PATH"]]
    env = dict(os.environ, PYTHONPATH=str(target.parent), PATH=os.pathsep.join(path))
    done = subprocess.run([str(mpiexec), "-n", "1", *run], cwd=tmp_path, env=env, stdin=subprocess.DEVNULL,
                          capture_output=True, text=True, errors="replace", timeout=120)
    text = done.stdout + done.stderr
    assert "limitAnalysis -- not available in OpenSeesSP or OpenSeesMP" in text
    assert "CAUGHT 1" in text and done.returncode == 0, text
