"""WP-237d: the study driver: the apex face Z of contract amendment 2 (interface 19.2.1), the PARDISO solver and its
ladder, and the true-3D verdict of the table (amendment 3). MKL is never needed: its Clarabel calls are faked.

The worker runs in process on the 54-tet ``mini_pad`` miniature of ``upper3d_fixed_phi30`` from the reference tests
(an Upper whose cones and rows force conditions onto the apex at the wall corners and the footing rim), substituted for
the named case through ``limit_reference.case_problem``. Each test takes a few seconds with Clarabel.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
TESTS = HERE.parents[2] / "tests"
for path in (str(HERE), str(TESTS)):
    if path not in sys.path:
        sys.path.insert(0, path)

clarabel = pytest.importorskip("clarabel")

import test_limit_contract as contract     # noqa: E402
import limit_certificate as lc             # noqa: E402
import limit_reference as lr               # noqa: E402
import solver_study as study               # noqa: E402
from test_limit_reference import MINI_PAD  # noqa: E402


@pytest.fixture
def mini_pad_case(monkeypatch):
    """The reference's ``mini_pad`` between rollers. Its fixed walls almost lock 54 elements: the value is 5e4 times the
    cohesion, a repair of 4e-8 moves it by 3e-4, and checker 0.3.1 refuses such a change (interface 17.7, value rule)."""
    text = MINI_PAD
    for wall in ("xmin", "xmax", "ymin", "ymax"):
        text = text.replace(f"{wall} fixed", f"{wall} symmetry")
    assert text.count("symmetry") == 4
    case = contract.parse_case_text(text)["mini_pad"]
    real = lr.case_problem
    monkeypatch.setattr(lr, "case_problem",
                        lambda name, mesh=0: contract.build_case_problem(case, mesh) if name == "mini_pad"
                        else real(name, mesh))
    return "mini_pad"


def run_row(tmp_path, case, formulation, overrides=None, tag=""):
    study.worker(case, 0, formulation, "clarabel-qdldl", tmp_path, 300.0, overrides, tag)
    stem = study.stem_of(case, 0, formulation, "clarabel-qdldl", tag)
    return json.loads((tmp_path / f"{stem}.row.json").read_text(encoding="utf-8"))


def stored_result(tmp_path, row):
    result = tmp_path / Path(row["certificate_file"].replace("\\", "/"))
    result = result.with_name(result.name[: -len(".certificate.json")] + ".result.json")
    return contract.load_document(result)


def test_jump_upper_declares_the_face_and_certifies(tmp_path, mini_pad_case):
    row = run_row(tmp_path, mini_pad_case, lr.JUMP_ID)
    assert "error" not in row, row.get("error")
    assert row["apex_zero_enabled"] and row["apex_zero_declared"] and row["result_apex_zero"]
    assert row["n_apex_zero"] == row["n_apex_zero_flow"] + row["n_apex_zero_jump"] > 0
    assert row["n_apex_zero_jump"] > 0
    info = row["apex_zero_info"]
    assert info["n_apex_zero"] == row["n_apex_zero"] and info["stuck_off_apex"] == 0
    assert row["apex_zero_wall_s"] >= 0.0 and "apex_zero" in row["phases"]
    assert row["interior"] == "supplied"
    cert = row["certificate"]
    assert cert["classification"] == "certified_bound", cert
    assert row["rho_apex"] is not None and row["rho_apex"] <= contract.TOLERANCES["TOL_CONE_MARGIN"]
    assert row["method_apex_zero"]["count"] == row["n_apex_zero"]
    assert row["gate_admissible"] is True, row.get("gate_refusal")
    # Z is a result array, so the stored hash covers it (19.2.1 item 2).
    doc, arrays = stored_result(tmp_path, row)
    assert arrays["apex_zero"].shape == (row["n_apex_zero"], 2)
    assert doc["result_sha256"] == row["result_sha256"]
    assert doc["result_sha256"] == contract.document_hash(doc, arrays, "result_sha256")


def test_no_apex_zero_reproduces_the_old_result(tmp_path, mini_pad_case):
    row = run_row(tmp_path, mini_pad_case, lr.JUMP_ID, {"driver_apex_zero": False}, "noz")
    assert "error" not in row, row.get("error")
    assert row["apex_zero_enabled"] is False and row["apex_zero_declared"] is False and row["n_apex_zero"] == 0
    assert "apex_zero_info" not in row and row["result_apex_zero"] is False
    assert row["certificate"]["classification"] == "estimate"
    assert "interior_field_invalid" in row["certificate"]["reasons"]
    assert row["rho_apex"] is None
    _, arrays = stored_result(tmp_path, row)
    assert "apex_zero" not in arrays


def test_finder_failure_is_recorded_and_the_row_goes_on(tmp_path, mini_pad_case, monkeypatch):
    def refuse(program, time_limit=None):
        raise contract.ContractError("no_interior_field", "forced in a test")
    monkeypatch.setattr(lr, "find_apex_zero", refuse)
    row = run_row(tmp_path, mini_pad_case, lr.JUMP_ID)
    assert "error" not in row, row.get("error")
    assert row["apex_zero_declared"] is False and row["apex_zero_info"]["code"] == "no_interior_field"
    assert row["result_apex_zero"] is False
    assert row["certificate"]["classification"] in ("estimate", "certified_bound")


def test_lower_never_declares_a_face(tmp_path, mini_pad_case, monkeypatch):
    def forbidden(program, time_limit=None):
        raise AssertionError("find_apex_zero called on a Lower")
    monkeypatch.setattr(lr, "find_apex_zero", forbidden)
    row = run_row(tmp_path, mini_pad_case, lr.LOWER_ID)
    assert "error" not in row, row.get("error")
    assert "apex_zero_declared" not in row and "result_apex_zero" in row and row["result_apex_zero"] is False


def test_cli_flag_sets_the_driver_key_and_a_tag(tmp_path, monkeypatch):
    seen = {}
    monkeypatch.setattr(study, "supervise", lambda *args: seen.setdefault("args", args))
    study.main(["job", "--case", "c", "--mesh", "0", "--formulation", lr.JUMP_ID, "--solver", "clarabel-faer",
                "--data", str(tmp_path), "--no-apex-zero"])
    overrides, tag = seen["args"][7], seen["args"][8]
    assert overrides == {"driver_apex_zero": False} and tag == "noz"
    assert study.PRESETS["noz"] == {"driver_apex_zero": False}
    assert "driver_apex_zero" in study.DRIVER_KEYS


def test_table_brackets_a_fresh_jump_upper_with_its_arrays(tmp_path, mini_pad_case):
    """A fresh ``queue`` row has no ``recheck``: the table must still find the result beside the certificate and hand
    its arrays to ``bracket``, or a jump Upper whose report names the face Z is refused (``result_arrays_missing``)."""
    upper = run_row(tmp_path, mini_pad_case, lr.JUMP_ID)
    lower = run_row(tmp_path, mini_pad_case, lr.LOWER_ID)
    assert "recheck" not in upper and study.row_result_path(tmp_path, upper) is not None
    summary = study.table(tmp_path, tmp_path / "summary.json")
    pairs = [b for b in summary["brackets"] if b.get("upper_formulation") == lr.JUMP_ID]
    if upper["gate_admissible"] and lower.get("gate_admissible"):
        assert pairs and pairs[0]["status"] in ("bracket", "order_within_floor"), pairs
    assert not any(str(b.get("status", "")).startswith("refused: result_arrays_missing") for b in summary["brackets"])


def signed_by(path, version):
    """Give a stored certificate and its method report the version of another checker, with the hash that binds them."""
    report = path.with_name(path.name[: -len(".json")] + ".method.json")
    certificate, method = (json.loads(item.read_text(encoding="utf-8")) for item in (path, report))
    certificate["checker"]["version"] = method["checker"]["version"] = version
    method["certificate_sha256"] = lc.certificate_hash(certificate)
    path.write_text(json.dumps(certificate), encoding="utf-8")
    report.write_text(json.dumps(method), encoding="utf-8")


def test_certificates_of_an_older_checker_count_with_their_problem(tmp_path, mini_pad_case):
    """Since checker 0.3.3 a certificate of 0.3.1 or 0.3.2 counts only together with its problem. The driver hands it over:
    the table keeps the values and the bracket, and a problem file that is lost or cut costs the older ones alone."""
    rows = [run_row(tmp_path, mini_pad_case, formulation) for formulation in (lr.LOWER_ID, lr.JUMP_ID)]
    assert all(row["gate_admissible"] is True for row in rows), [row.get("gate_refusal") for row in rows]
    values = [row["certificate"]["value_certified"] for row in rows]
    files = [tmp_path / Path(row["certificate_file"].replace("\\", "/")) for row in rows]
    problem = tmp_path / f"{mini_pad_case}.m0.problem.json"
    whole = problem.read_bytes()

    def read():
        summary = study.table(tmp_path, tmp_path / "s.json")
        found = {row["formulation"]: row for row in summary["rows"]}
        ordered = [found[formulation] for formulation in (lr.LOWER_ID, lr.JUMP_ID)]
        return summary, [row["gate_value"] for row in ordered], [row.get("gate_refusal", "").split(":")[0] for row in ordered]

    for version in (lc.CHECKER_VERSION, *lc.VERSIONS_THAT_NEED_THE_PROBLEM):
        for file in files:
            signed_by(file, version)
        older = version != lc.CHECKER_VERSION
        problem.write_bytes(whole)
        summary, seen, _ = read()
        assert seen == values and summary["file_notes"] == [], version
        assert [b["status"] for b in summary["brackets"]] in (["bracket"], ["order_within_floor"]), summary["brackets"]
        for left in (None, b"", whole[: len(whole) // 2]):
            problem.unlink() if left is None else problem.write_bytes(left)
            summary, seen, refusals = read()
            assert seen == ([None, None] if older else values), (version, left)
            assert refusals == (["problem_missing"] * 2 if older else [""] * 2)
            assert len([b for b in summary["brackets"] if "status" in b]) == (0 if older else 1)
            assert all(problem.name in note and "unreadable" in note for note in summary["file_notes"])
            assert len(summary["file_notes"]) == (0 if left is None else 2)
    # One of the two is older: the pair needs the problem too.
    signed_by(files[0], lc.CHECKER_VERSION)
    problem.write_bytes(whole)
    summary, seen, _ = read()
    assert seen == values and len([b for b in summary["brackets"] if "status" in b]) == 1


def test_a_certificate_is_held_against_the_problem_beside_it(tmp_path, mini_pad_case):
    row = run_row(tmp_path, mini_pad_case, lr.LOWER_ID)
    path = tmp_path / f"{mini_pad_case}.m0.problem.json"
    document = json.loads(path.read_text(encoding="utf-8"))
    document["problem_sha256"] = "0" * 64
    path.write_text(json.dumps(document), encoding="utf-8")
    summary = study.table(tmp_path, tmp_path / "s.json")
    assert row["gate_admissible"] is True and summary["rows"][0]["gate_value"] is None
    assert summary["rows"][0]["gate_refusal"].startswith("hash_mismatch")


def test_interior_patch_delegates_and_follows_the_reference_signature(monkeypatch):
    """The interior-solve patch merges the study's options under the reference's per-call extras and hands
    everything, ``quadratic`` included, to the reference's own solve; patching twice does not wrap the wrapper.

    It used to copy the reference's solve with a fixed signature, which raised TypeError on every frictional-Upper
    interior solve once the reference added ``quadratic`` (237b A2b).
    """
    calls = []

    def fake(matrix, b, c, cones, time_limit, overrides=None, quadratic=None):
        calls.append((overrides, quadratic))
        return "solved", np.zeros(1), 0.0, {}

    monkeypatch.setattr(lr, "_clarabel_solve", fake)
    monkeypatch.delattr(lr, "_clarabel_solve_unpatched", raising=False)
    study.patch_interior_solves({"static_regularization_enable": False, "max_iter": 50})
    study.patch_interior_solves({"static_regularization_enable": False, "max_iter": 50})
    assert lr._clarabel_solve_unpatched is fake
    lr._clarabel_solve(None, None, None, None, 1.0)
    lr._clarabel_solve(None, None, None, None, 1.0, {"max_iter": 80}, "Q")
    assert calls == [({"static_regularization_enable": False, "max_iter": 50}, None),
                     ({"static_regularization_enable": False, "max_iter": 80}, "Q")]


def test_interior_patch_solves_a_real_program(monkeypatch):
    """Through the patch, a tiny LP still solves with the reference's own Clarabel call and the study's options."""
    import scipy.sparse as sp
    monkeypatch.setattr(lr, "_clarabel_solve", lr._clarabel_solve)
    monkeypatch.delattr(lr, "_clarabel_solve_unpatched", raising=False)
    study.patch_interior_solves({"max_iter": 100})
    # min x  s.t.  x >= 1  (as  -x + s = -1, s >= 0)
    status, x, _, record = lr._clarabel_solve(sp.csc_matrix([[-1.0]]), np.array([-1.0]), np.array([1.0]),
                                             [clarabel.NonnegativeConeT(1)], 10.0)
    assert status == "solved" and abs(x[0] - 1.0) < 1e-6
    assert record["settings"]["max_iter"] == 100


# ---------------------------------------------------------------------------------------------------
# clarabel-pardiso and the ladder
# ---------------------------------------------------------------------------------------------------

LP = ([[-1.0]], np.array([-1.0]), np.array([1.0]), [clarabel.NonnegativeConeT(1)])     # min x  s.t.  x >= 1


@pytest.fixture
def mkl(monkeypatch):
    """Clarabel with a stand-in for MKL: a solver asked for ``mkl`` is built on qdldl, or refused in Clarabel's words
    once ``mkl.missing`` is set. ``mkl.asked`` lists the (direct_solve_method, max_threads) of every solver built."""
    real = clarabel.DefaultSolver

    class Fake:
        asked, missing = [], False

    def build(P, q, A, b, cones, settings):
        method = settings.direct_solve_method
        Fake.asked.append((method, settings.max_threads))
        if method == "mkl":
            if Fake.missing:
                raise Exception("Bad settings: Problem with mkl solver (not available)")
            settings.direct_solve_method = "qdldl"
        return real(P, q, A, b, cones, settings)

    monkeypatch.setattr(clarabel, "DefaultSolver", build)
    monkeypatch.setattr(lr, "_clarabel_solve", lr._clarabel_solve)      # the worker patches it for good
    monkeypatch.delattr(lr, "_clarabel_solve_unpatched", raising=False)
    return Fake


def pardiso_row(tmp_path, case, preset="relgap1e-3", overrides=None):
    study.worker(case, 0, lr.LOWER_ID, "clarabel-pardiso", tmp_path, 300.0, overrides or study.PRESETS[preset], preset)
    stem = study.stem_of(case, 0, lr.LOWER_ID, "clarabel-pardiso", preset)
    assert ".clarabel-pardiso." in stem
    return json.loads((tmp_path / f"{stem}.row.json").read_text(encoding="utf-8"))


def test_pardiso_is_named_in_the_row_the_files_and_the_record(tmp_path, mini_pad_case, mkl):
    import scipy.sparse as sp
    row = pardiso_row(tmp_path, mini_pad_case)
    assert "error" not in row, row.get("error")
    assert mkl.asked == [("mkl", 0), ("mkl", 0)]        # the probe and the main solve, threads left to MKL_NUM_THREADS
    assert row["solver"] == "clarabel-pardiso" and row["overrides"] == study.PRESETS["relgap1e-3"]
    assert row["solver_info"]["linear_solver"] == "qdldl"                   # what Clarabel reports, here the stand-in
    assert Path(row["certificate_file"].replace("\\", "/")).parts[1] == "clarabel-pardiso.relgap1e-3"
    settings = stored_result(tmp_path, row)[0]["solver"]["settings"]
    assert settings["direct_solve_method"] == "mkl" and "direct_solve_method" not in settings["overrides"]
    # The reference's own solves of this worker run on PARDISO too.
    status, _, _, record = lr._clarabel_solve(sp.csc_matrix(LP[0]), *LP[1:], 10.0)
    assert status == "solved" and mkl.asked[-1] == ("mkl", 0)
    assert record["settings"]["overrides"] == {**study.PARDISO, **study.PRESETS["relgap1e-3"]}


def test_pardiso_without_mkl_is_not_run_with_the_reason(tmp_path, mini_pad_case, mkl):
    mkl.missing = True
    row = pardiso_row(tmp_path, mini_pad_case)
    assert "error" not in row, row.get("error")
    assert mkl.asked == [("mkl", 0)]                     # nothing else was tried in its place
    assert row["solver_status"] == "not_run" and row["solver_info"]["status_raw"] == "mkl_not_available"
    assert "mkl solver (not available)" in row["solver_info"]["reason"]
    assert row["certificate"]["classification"] == "no_value" and "not available" in row["certificate"]["note"]
    assert "value_estimate" not in row and not list(tmp_path.rglob("*.result.json"))


def test_linear_solver_is_chosen_by_name_only(tmp_path, mini_pad_case, mkl):
    """An override used to run MKL under the name clarabel-faer, and the row and record said faer."""
    row = pardiso_row(tmp_path, mini_pad_case, "x", {"direct_solve_method": "faer"})
    assert row["error"]["type"] == "ValueError" and "direct_solve_method" in row["error"]["message"]
    assert not any("direct_solve_method" in preset for preset in (*study.PRESETS.values(), *study.DIAG_PRESETS.values()))


def test_pd1_presets_reach_clarabel():
    iparm = study.PRESETS["pd1"]["pardiso_iparm"]
    assert len(iparm) == 64 and (iparm[9], iparm[20]) == (8, 0) and set(iparm) == {8, 0, -2 ** 31}
    assert study.PRESETS["pd1_relgap1e-3"] == {**study.PRESETS["pd1"], **study.PRESETS["relgap1e-3"]}
    settings = clarabel.DefaultSettings()
    settings.pardiso_iparm = json.loads(json.dumps(iparm))      # as the supervisor hands it to the worker
    assert list(settings.pardiso_iparm) == iparm


def test_stored_pardiso_result_is_found_by_its_real_solver(tmp_path):
    row = {"case": "c", "mesh": 0, "formulation": lr.LOWER_ID, "solver": "clarabel-pardiso", "overrides": {}}
    path = tmp_path / f"c.m0.q.{lr.LOWER_ID}.result.json"
    for method, found in (("mkl", path), ("faer", None)):
        path.write_text(json.dumps({"solver": {"name": "clarabel", "settings": {"direct_solve_method": method}}}))
        assert study.stored_result(tmp_path, row) == found


CERTIFIED = {"solver_status": "almost_solved", "certificate": {"classification": "certified_bound"}, "gate_admissible": True}
ESTIMATE = {"solver_status": "almost_solved", "certificate": {"classification": "estimate"}, "gate_admissible": False}
NO_VALUE = {"solver_status": "numerical_error", "certificate": {"classification": "no_value"}}
TIME_LIMIT = {**NO_VALUE, "solver_status": "time_limit"}        # the solver's own stop; the job itself completed
LOWER_RUNGS = [("clarabel-pardiso", "relgap1e-3"), ("clarabel-pardiso", "relgap1e-3_retry"),
               ("clarabel-pardiso", "pd1_relgap1e-3"), ("clarabel-faer", "relgap1e-3")]
JUMP_RUNGS = [("clarabel-pardiso", ""), ("clarabel-pardiso", "retry"), ("clarabel-pardiso", "pd1"), ("clarabel-faer", "")]


@pytest.mark.parametrize("formulation, replies, rungs", [
    (lr.LOWER_ID, [CERTIFIED], LOWER_RUNGS[:1]),
    (lr.LOWER_ID, [NO_VALUE, CERTIFIED], LOWER_RUNGS[:2]),
    (lr.LOWER_ID, [NO_VALUE] * 4, LOWER_RUNGS),
    (lr.LOWER_ID, [ESTIMATE, CERTIFIED], [LOWER_RUNGS[0], LOWER_RUNGS[2]]),     # it gave a value: no retry
    (lr.LOWER_ID, [{"outcome": "crash"}, CERTIFIED], [LOWER_RUNGS[0], LOWER_RUNGS[2]]),     # it did not complete: no retry
    (lr.JUMP_ID, [NO_VALUE, NO_VALUE, ESTIMATE, CERTIFIED], JUMP_RUNGS),
    (lr.JUMP_ID, [{"outcome": "timeout"}], JUMP_RUNGS[:1]),
    (lr.JUMP_ID, [{"outcome": "memory_guard"}], JUMP_RUNGS[:1]),
    (lr.JUMP_ID, [TIME_LIMIT], JUMP_RUNGS[:1]),                 # each further rung would cost the full limit again
    (lr.LOWER_ID, [NO_VALUE, TIME_LIMIT], LOWER_RUNGS[:2]),
    (lr.JUMP_ID, [{"solver_status": "solved", "certificate": {"classification": "capacity_refusal"}}], JUMP_RUNGS[:1]),
    (lr.JUMP_ID, [{**ESTIMATE, "solver_status": "solved", "n_tets": 5001}], JUMP_RUNGS[:1]),
    (lr.JUMP_ID, [{**ESTIMATE, "n_tets": 5001}, CERTIFIED], [JUMP_RUNGS[0], JUMP_RUNGS[2]]),    # only almost solved
    (lr.JUMP_ID, [{"solver_status": "not_run", "certificate": {"classification": "no_value"}}], JUMP_RUNGS[:1]),
    (lr.CONTROL_ID, [CERTIFIED], JUMP_RUNGS[:1]),
    (lr.CONTROL_ID, [NO_VALUE] * 4, JUMP_RUNGS),
])
def test_ladder_attempts_exactly_these_rungs(tmp_path, monkeypatch, formulation, replies, rungs):
    seen, left = [], list(replies)

    def supervise(case, mesh, form, solver, data, time_limit, mem_gb, overrides, tag, wall_limit=None):
        seen.append((solver, tag))
        assert (case, mesh, form) == ("c", 3, formulation)
        assert overrides == study.PRESETS.get(tag.replace("retry", "").rstrip("_"))
        return {"outcome": "completed", **left.pop(0)}

    monkeypatch.setattr(study, "supervise", supervise)
    jobs = tmp_path / "jobs.txt"
    jobs.write_text(f"c 3 {formulation} ladder   # through the queue file\n")
    study.main(["queue", "--file", str(jobs), "--data", str(tmp_path)])
    assert seen == rungs and not left


# ---------------------------------------------------------------------------------------------------
# The supervisor
# ---------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("command", [
    ["job", "--case", "c", "--mesh", "0", "--formulation", lr.JUMP_ID, "--solver", "clarabel-faer"],
    ["ladder", "--case", "c", "--mesh", "0", "--formulation", lr.JUMP_ID],
    ["queue", "--file", "JOBS"],
])
@pytest.mark.parametrize("options, wall", [
    (["--time-limit", "14400"], 43500.0),                           # three solver limits + 300 s
    (["--time-limit", "14400", "--wall-limit", "20000"], 20000.0),
])
def test_the_job_has_its_own_wall_limit(tmp_path, monkeypatch, command, options, wall):
    """The job used to be killed at the solver limit + 300 s: a recorded certified bound (upper3d_fixed_phi10, 25,169
    tets, 15,178 s at a 14,400 s solver limit) would have died in its interior field or its checker."""
    seen = []

    def run_guarded(command, wall_limit, mem_gb):
        seen.append((wall_limit, float(command[command.index("--time-limit") + 1])))
        return "timeout", wall_limit, 0.0, 1, ""

    monkeypatch.setattr(study, "run_guarded", run_guarded)
    jobs = tmp_path / "jobs.txt"
    jobs.write_text(f"c 0 {lr.JUMP_ID} ladder\nc 1 {lr.JUMP_ID} clarabel-faer\n")
    study.main([str(jobs) if word == "JOBS" else word for word in command] + ["--data", str(tmp_path), *options])
    assert seen == [(wall, 14400.0)] * (2 if command[0] == "queue" else 1)      # the solver's own limit does not move
    rows = [json.loads(path.read_text(encoding="utf-8")) for path in tmp_path.glob("*.row.json")]
    assert rows and all(row["wall_limit_s"] == wall for row in rows)


@pytest.fixture
def flaky_psutil(monkeypatch):
    """psutil whose samples raise ``error`` when ``failing(n)`` says so, n counting from 1; ``children`` lists what was
    started. By default the error is psutil's own ``NoSuchProcess``."""
    import subprocess
    import psutil
    real_memory, real_popen = psutil.Process.memory_info, subprocess.Popen

    class Control:
        calls, children, failing, error = 0, [], staticmethod(lambda n: False), psutil.NoSuchProcess(0)

    def memory_info(self):
        Control.calls += 1
        if Control.failing(Control.calls):
            raise Control.error
        return real_memory(self)

    def popen(*args, **kwargs):
        Control.children.append(real_popen(*args, **kwargs))
        return Control.children[-1]

    monkeypatch.setattr(psutil.Process, "memory_info", memory_info)
    monkeypatch.setattr(subprocess, "Popen", popen)
    yield Control
    for child in Control.children:
        if child.poll() is None:
            child.kill()


@pytest.mark.parametrize("error", [None, OSError(22, "a raw Windows error")])
def test_a_failed_sample_does_not_abandon_the_child(flaky_psutil, error):
    """One psutil error used to end the watch: the child ran on unguarded and its row said ``completed``, exit code None.
    An error that is not psutil's own left the supervisor, and the child ran on without any guard."""
    flaky_psutil.failing = lambda n: n == 1
    flaky_psutil.error = error or flaky_psutil.error
    outcome, _, peak, code, tail = study.run_guarded([sys.executable, "-c", "import time; time.sleep(2); print('end')"], 60.0, 5.0)
    assert (outcome, code, tail.strip()) == ("completed", 0, "end") and peak > 0.0
    assert flaky_psutil.children[0].poll() == 0


def test_the_wall_limit_holds_when_every_sample_fails(flaky_psutil):
    flaky_psutil.failing = lambda n: True
    outcome, wall, peak, code, _ = study.run_guarded([sys.executable, "-c", "import time; time.sleep(60)"], 1.0, 5.0)
    assert outcome == "timeout" and wall < 30.0 and peak == 0.0 and code != 0
    assert flaky_psutil.children[0].poll() is not None


def test_ctrl_c_in_the_supervisor_ends_the_child(flaky_psutil):
    flaky_psutil.failing, flaky_psutil.error = lambda n: n == 2, KeyboardInterrupt()
    with pytest.raises(KeyboardInterrupt):
        study.run_guarded([sys.executable, "-c", "import time; time.sleep(60)"], 60.0, 5.0)
    assert flaky_psutil.children[0].returncode is not None      # killed and waited for, not only asked to stop


# ---------------------------------------------------------------------------------------------------
# The true-3D verdict of the table (contract amendment 3)
# ---------------------------------------------------------------------------------------------------

FIXED10 = "upper3d_fixed_phi10"


def table_3d(tmp_path, monkeypatch, name, kinematic=True, **records):
    """(gate entry of one 3D case, the Markdown table) when the checker's records are the contract's synthetic ones."""
    certificates, results, feasibility, methods = contract.synthetic_records(contract.ALL_CASES[name], 8.0, 12.0, **records)
    if kinematic:
        results_of = {result["result_sha256"]: result for result in results}
        for index, record in enumerate(feasibility):
            for end, document in (("feasibility", record), ("result", results_of[record["witness_result_sha256"]])):
                (tmp_path / f"{name}.m{index}.{end}.json").write_text(json.dumps(document), encoding="utf-8")
    monkeypatch.setattr(study, "gate_records", lambda data, rows, case:
                        (certificates, results, methods, [], {}, {}) if case == name else ([], [], [], [], {}, {}))
    summary = study.table(tmp_path, tmp_path / "s.json", tmp_path / "s.md")
    assert [g["case"] for g in summary["gates_3d"]] == contract.GATE_3D
    assert not {g["case"] for g in summary["gates"]} & set(contract.GATE_3D)
    return next(g for g in summary["gates_3d"] if g["case"] == name), (tmp_path / "s.md").read_text(encoding="utf-8")


def line_of(md, name, section):
    return next(line for line in md.split(section)[1].splitlines() if line.startswith(f"| {name} |"))


def test_3d_gate_is_meshes_0_to_4_and_the_gaps_are_p4_targets(tmp_path, monkeypatch):
    entry, md = table_3d(tmp_path, monkeypatch, FIXED10, meshes=range(5))      # mesh 5 has no record at all
    assert entry["case_passed"] and not entry["p0_blocking"] and not entry["failed_items"]
    assert {(i["kind"], i["mesh"]) for i in entry["gate_items"]} == {
        *((kind, mesh) for kind in ("kinematic_status", "certified_upper", "certified_bracket") for mesh in range(5)),
        ("upper_nonincrease", 4), ("lower_nondecrease", 4)}
    assert entry["p4_target"] == {"name": "MAX_GAP_3D_DP", "value": 0.5}
    assert [(r["mesh"], r["gap"]) for r in entry["gap_records"]] == [(m, 0.4) for m in range(5)] + [(5, None)]
    assert "| pass | pass | pass | pass | pass | - | True | False | False | False |" in line_of(md, FIXED10, "## P0 gate of")
    assert line_of(md, FIXED10, "## P4 targets").endswith("| MAX_GAP_3D_DP | 0.5 | 0.4 | 0.4 | 0.4 | 0.4 | 0.4 | missing |")
    assert "| MAX_GAP_3D_VM | 0.3 |" in line_of(md, "upper3d_roller_phi00", "## P4 targets")


@pytest.mark.parametrize("records, failures", [
    ({"values": {(5, "upper"): 90.0, (5, "lower"): 1.0}}, set()),           # mesh 5 is evidence only
    ({"values": {(4, "lower"): 7.0}}, {("lower_nondecrease", 4, "violated")}),
    ({"values": {(4, "upper"): 13.0}}, {("upper_nonincrease", 4, "violated")}),
    ({"meshes": (0, 1, 3, 4)}, {(kind, 2, "missing") for kind in ("kinematic_status", "certified_upper", "certified_bracket")}),
    ({"kinematic": False}, {("kinematic_status", mesh, "missing") for mesh in range(5)}),
])
def test_3d_gate_names_what_keeps_p0_open(tmp_path, monkeypatch, records, failures):
    entry, md = table_3d(tmp_path, monkeypatch, FIXED10, **records)
    assert {(kind, mesh, cause) for kind, mesh, _, cause in entry["failed_items"]} == failures
    assert entry["case_passed"] is (not failures) and entry["p0_blocking"] is bool(failures)
    if records.get("kinematic") is False:
        assert "| missing m0,1,2,3,4 | pass |" in line_of(md, FIXED10, "## P0 gate of")


FIXED30 = "upper3d_fixed_phi30"
UPPER3 = f"{FIXED30}.m3.q.{lr.JUMP_ID}"


def store(data, name, unanswered=(), kinematic=True, solver="clarabel-pardiso"):
    """The contract's synthetic records of one 3D case as the files a study leaves: a row per (mesh, bound), its result
    its certificate and its kinematic record under ``certs/<solver>/``. The checker never answered the (mesh, bound) pairs
    ``unanswered``, so these have a result alone."""
    case = contract.ALL_CASES[name]
    mesh_of = {sha: int(key[1:]) for key, sha in contract.load_problem_hashes()[name].items()}
    certificates, results, feasibility, methods = contract.synthetic_records(case, 8.0, 12.0)
    directory = data / "certs" / solver
    directory.mkdir(parents=True, exist_ok=True)

    def write(path, document):
        path.write_text(json.dumps(document), encoding="utf-8")

    for certificate, result, method in zip(certificates, results, methods):
        mesh, formulation, bound = mesh_of[result["problem_sha256"]], result["formulation"], result["bound"]
        stem = f"{name}.m{mesh}.q.{formulation}"
        row = {"case": name, "mesh": mesh, "formulation": formulation, "solver": solver, "tag": "", "bound": bound,
               "solver_status": "solved", "value_estimate": result["value"], "result_sha256": result["result_sha256"]}
        write(directory / f"{stem}.result.json", result)
        if (mesh, bound) in unanswered:
            row.update(outcome="timeout", certificate={"classification": "no_value", "note": "timeout"})
        else:
            write(directory / f"{stem}.certificate.json", certificate)
            write(directory / f"{stem}.certificate.method.json", method)
            row.update(outcome="completed", certificate={"classification": "certified_bound"},
                       certificate_file=f"certs/{solver}/{stem}.certificate.json")
        write(data / f"{stem}.{solver}.row.json", row)
        if kinematic and bound == "upper" and (mesh, bound) not in unanswered:
            record = next(r for r in feasibility if r["witness_result_sha256"] == result["result_sha256"])
            write(directory / f"{stem}.feasibility.json", record)
    return directory


@pytest.fixture
def no_arrays(monkeypatch):
    """The synthetic results name an array file that does not exist: read them as documents without arrays."""
    real = lc.load_document
    monkeypatch.setattr(lc, "load_document", lambda path: (real(path)[0], None))


def judged(data, name):
    summary = study.table(data, data / "s.json", data / "s.md")
    entry = next(g for g in summary["gates_3d"] if g["case"] == name)
    return entry, {(kind, mesh, cause) for kind, mesh, _, cause in entry["failed_items"]}, summary


KINEMATIC3 = ("kinematic_status", 3, "missing")
MISSING3 = {("certified_upper", 3, "missing"), ("certified_bracket", 3, "missing")}
UNCHECKED3 = {("certified_upper", 3, "unchecked"), ("certified_bracket", 3, "unchecked")}


@pytest.mark.parametrize("place", ["certs", "top"])
@pytest.mark.parametrize("bound", ["upper", "lower"])
def test_a_result_whose_checker_was_killed_is_unchecked_not_missing(tmp_path, no_arrays, bound, place):
    """At 30 degrees OD2 withholds a missing certificate and never an unchecked result (interface 11.3). The table left
    the row out, so it said ``missing``, withheld the claim and let P0 pass over an open item."""
    directory = store(tmp_path, FIXED30, unanswered={(3, bound)})
    result = directory / f"{FIXED30}.m3.q.{lr.JUMP_ID if bound == 'upper' else lr.LOWER_ID}.result.json"
    if place == "top":      # killed before the worker moved the result to the certificate directory
        result = result.replace(tmp_path / result.name)
    entry, failed, _ = judged(tmp_path, FIXED30)
    assert failed == (UNCHECKED3 | {KINEMATIC3} if bound == "upper" else {("certified_bracket", 3, "unchecked")})
    assert entry["p0_blocking"] is True and entry["claim_withheld"] is False and entry["case_passed"] is False
    cells = "| missing m3 | unchecked m3 | unchecked m3 |" if bound == "upper" else "| pass | pass | unchecked m3 |"
    assert cells in line_of((tmp_path / "s.md").read_text(encoding="utf-8"), FIXED30, "## P0 gate of")
    # Only without a stored result is the certificate missing, and only then is the claim withheld. An Upper without one
    # has no kinematic record either, and that item is never withheld.
    result.unlink()
    entry, failed, _ = judged(tmp_path, FIXED30)
    assert failed == (MISSING3 | {KINEMATIC3} if bound == "upper" else {("certified_bracket", 3, "missing")})
    assert entry["p0_blocking"] is (bound == "upper") and entry["claim_withheld"] is (bound == "lower")
    assert len(entry["file_notes"]) == 1 and entry["file_notes"][0].endswith(": its result is not found")


def test_an_unchecked_result_of_a_superseded_mesh_is_no_result(tmp_path, no_arrays):
    directory = store(tmp_path, FIXED30, unanswered={(3, "upper")})
    result = directory / f"{UPPER3}.result.json"
    document = json.loads(result.read_text(encoding="utf-8"))
    result.write_text(json.dumps({**document, "problem_sha256": "0" * 64}), encoding="utf-8")
    entry, failed, summary = judged(tmp_path, FIXED30)
    assert failed == MISSING3 | {KINEMATIC3}
    assert summary["superseded_rows"] == [f"{UPPER3}.clarabel-pardiso"]


def test_an_unchecked_result_yields_to_an_admissible_certificate(tmp_path, no_arrays):
    store(tmp_path, FIXED30)
    store(tmp_path, FIXED30, unanswered={(3, "upper")}, solver="clarabel-faer")
    entry, failed, _ = judged(tmp_path, FIXED30)
    assert not failed and entry["case_passed"] is True


def refuse(directory, name=FIXED30, mesh=3):
    """Put a refusal in the place of the certificate of one jump Upper that ``store`` wrote."""
    stem = f"{name}.m{mesh}.q.{lr.JUMP_ID}"
    result = json.loads((directory / f"{stem}.result.json").read_text(encoding="utf-8"))
    refusal = contract.synthetic_refusal(contract.ALL_CASES[name], mesh, result)
    (directory / f"{stem}.refusal.json").write_text(json.dumps(refusal), encoding="utf-8")
    for end in (".certificate.json", ".certificate.method.json", ".feasibility.json"):
        (directory / f"{stem}{end}").unlink()
    path = next(directory.parents[1].glob(f"{stem}.*.row.json"))
    row = json.loads(path.read_text(encoding="utf-8"))
    row.update(certificate={"classification": "capacity_refusal"}, gate_admissible=False,
               certificate_file=row["certificate_file"].replace(".certificate.json", ".refusal.json"))
    path.write_text(json.dumps(row), encoding="utf-8")


@pytest.mark.parametrize("answer", ["certificate", "refusal"])
def test_a_certificate_or_refusal_whose_result_is_lost_keeps_p0_open(tmp_path, no_arrays, answer):
    """The row was dropped, so the table said ``missing``, withheld, P0 not blocking, where the contract calls the same
    records invalid (``certificate_without_candidate``)."""
    directory = store(tmp_path, FIXED30)
    if answer == "refusal":
        refuse(directory)
    (directory / f"{UPPER3}.result.json").unlink()
    entry, failed, summary = judged(tmp_path, FIXED30)
    assert [(r["kind"], r["code"]) for r in entry["invalid_records"]] == [(answer, "certificate_without_candidate")]
    assert entry["p0_blocking"] is True and entry["claim_withheld"] is False and MISSING3 <= failed
    line = f"certs/clarabel-pardiso/{UPPER3}.{answer}.json: its result is not found"
    assert entry["file_notes"] == summary["file_notes"] == [line]
    assert f"- `{line}`" in (tmp_path / "s.md").read_text(encoding="utf-8")
    # A certificate with its result, of another solver, answers for the mesh; the loss is still listed.
    store(tmp_path, FIXED30, solver="clarabel-faer")
    entry, failed, _ = judged(tmp_path, FIXED30)
    assert entry["case_passed"] is True and not failed and entry["file_notes"] == [line]


def test_a_recheck_directory_that_outlives_its_results_keeps_p0_open(tmp_path, no_arrays):
    old, new = tmp_path / "old", tmp_path / "new"
    store(new, FIXED30)
    (old / "certs" / "clarabel-pardiso").mkdir(parents=True)
    for path in new.rglob("*.result.json"):
        path.replace(old / path.relative_to(new))
    for path in new.glob("*.row.json"):
        row = json.loads(path.read_text(encoding="utf-8"))
        result = row["certificate_file"].replace(".certificate.json", ".result.json")
        row["recheck"] = {"outcome": "completed", "result_file": f"../old/{result}"}
        path.write_text(json.dumps(row), encoding="utf-8")
    entry, _, _ = judged(new, FIXED30)
    assert entry["case_passed"] is True and entry["file_notes"] == []
    old.rename(tmp_path / "archived")
    entry, _, _ = judged(new, FIXED30)
    assert entry["p0_blocking"] is True and entry["claim_withheld"] is False
    assert len(entry["file_notes"]) == len(list(new.glob("*.row.json"))) == len(entry["invalid_records"])


@pytest.mark.parametrize("left", ["", '{"format": "ladr'])
@pytest.mark.parametrize("defect, failures, invalid, note", [
    ("result", UNCHECKED3, [], f"{UPPER3}.result.json: unreadable (JSONDecodeError)"),
    ("result of a certificate", UNCHECKED3, ["certificate_without_candidate"],
     f"{UPPER3}.result.json: unreadable (JSONDecodeError)"),
    ("certificate", UNCHECKED3, [], f"{UPPER3}.certificate.json: unreadable (JSONDecodeError)"),
    ("row", UNCHECKED3, [], f"{UPPER3}.clarabel-pardiso.row.json: unreadable (JSONDecodeError), read from its name"),
    ("kinematic record", {KINEMATIC3}, [], None),
])
def test_an_unreadable_file_is_unchecked_and_does_not_stop_the_table(tmp_path, no_arrays, left, defect, failures, invalid,
                                                                    note):
    """A job killed while it wrote leaves an empty or cut file, and the whole table raised JSONDecodeError. At 30 degrees
    ``missing`` would be withheld, so the result has to count as stored."""
    directory = store(tmp_path, FIXED30, unanswered={(3, "upper")} if defect == "result" else ())
    path = {"certificate": directory / f"{UPPER3}.certificate.json",
            "row": tmp_path / f"{UPPER3}.clarabel-pardiso.row.json",
            "kinematic record": directory / f"{UPPER3}.feasibility.json"}.get(defect, directory / f"{UPPER3}.result.json")
    path.write_text(left, encoding="utf-8")
    entry, failed, summary = judged(tmp_path, FIXED30)
    assert failures <= failed and entry["p0_blocking"] is True and entry["claim_withheld"] is False
    assert [record["code"] for record in entry["invalid_records"]] == invalid
    if defect == "kinematic record":
        assert entry["kinematic_notes"] == [f"certs/clarabel-pardiso/{UPPER3}.feasibility.json: unreadable (JSONDecodeError)"]
        assert failed == failures and entry["file_notes"] == []
        return
    # The kinematic record beside what cannot be read is no pass either: nothing shows that it was made from this result.
    assert len(entry["kinematic_notes"]) == (defect in ("result of a certificate", "certificate"))
    assert (KINEMATIC3 in failed) == (defect != "row")
    assert len(entry["file_notes"]) == 1 and entry["file_notes"][0].endswith(note), entry["file_notes"]
    assert next(e for e in entry["per_mesh"] if e["mesh"] == 3)["upper_jump"] is None
    row = next(r for r in summary["rows"] if (r["mesh"], r["formulation"]) == (3, lr.JUMP_ID))
    assert row["gate_value"] is None


def test_a_result_whose_array_file_is_cut_is_no_pass(tmp_path, mini_pad_case):
    """The worker stores a result as a document and its arrays; a certificate counts only with both."""
    row = run_row(tmp_path, mini_pad_case, lr.JUMP_ID)
    assert study.table(tmp_path, tmp_path / "s.json")["counts"]["certified_gate_admissible"] == 1
    arrays = tmp_path / Path(row["certificate_file"].replace("\\", "/").replace(".certificate.json", ".result.npz"))
    arrays.write_bytes(arrays.read_bytes()[:1000])
    summary = study.table(tmp_path, tmp_path / "s.json")
    assert summary["counts"]["certified_gate_admissible"] == 0 and summary["brackets"] == []
    assert summary["file_notes"][0].endswith(".result.json: arrays unreadable (BadZipFile)")
    assert summary["rows"][0]["gate_refusal"] == f"unreadable_file: {summary['file_notes'][0]}"


def test_a_row_cut_by_the_wall_limit_does_not_stop_the_queue(tmp_path, monkeypatch):
    """The supervisor reads the row of the worker it has just killed; the ladder and the queue go on."""
    name = study.stem_of("c", 3, lr.JUMP_ID, "clarabel-pardiso", "pd1")

    def run_guarded(command, wall_limit, mem_gb):
        (tmp_path / f"{name}.row.json").write_text('{"case": "c", "me', encoding="utf-8")
        return "timeout", wall_limit, 1.0, 1, ""

    monkeypatch.setattr(study, "run_guarded", run_guarded)
    study.supervise("c", 3, lr.JUMP_ID, "clarabel-pardiso", tmp_path, tag="pd1")
    row = json.loads((tmp_path / f"{name}.row.json").read_text(encoding="utf-8"))
    assert [row[key] for key in ("case", "mesh", "formulation", "solver", "tag", "bound", "outcome")] == \
        ["c", 3, lr.JUMP_ID, "clarabel-pardiso", "pd1", "upper", "timeout"]
    assert row["certificate"]["classification"] == "no_value" and row["row_file"] == "unreadable (JSONDecodeError)"


@pytest.mark.parametrize("answer", ["none", "refusal"])
def test_recheck_finds_the_result_of_a_killed_checker_and_of_a_refusal(tmp_path, monkeypatch, answer):
    """Both used to read ``no stored result``, so the rechecked table called the certificate missing."""
    old, new = tmp_path / "old", tmp_path / "new"
    directory = store(old, FIXED30, unanswered={(3, "upper")})
    row_path = old / f"{UPPER3}.clarabel-pardiso.row.json"
    row = json.loads(row_path.read_text(encoding="utf-8"))
    if answer == "refusal":
        row["certificate_file"] = f"certs/clarabel-pardiso/{UPPER3}.refusal.json"
        row_path.write_text(json.dumps(row), encoding="utf-8")
    assert study.stored_result(old, row) == directory / f"{UPPER3}.result.json"
    monkeypatch.setattr(study, "run_guarded", lambda command, wall, mem: ("timeout", wall, 0.0, 1, ""))
    study.recheck(old, new, only=UPPER3)
    row = json.loads((new / row_path.name).read_text(encoding="utf-8"))
    assert row["certificate"]["classification"] == "no_check"
    assert [document["result_sha256"] for _, document in study.stored_results(new, row)] == [row["result_sha256"]]
    # A result of another run under the same name is not this row's.
    assert study.stored_result(old, {**row, "certificate_file": None, "result_sha256": "1" * 64}) is None


@pytest.mark.parametrize("death", ["before the checker", "while it wrote its row"])
def test_a_recheck_that_dies_leaves_nothing_of_an_earlier_check(tmp_path, monkeypatch, no_arrays, death):
    """The kinematic record of the recheck before it survived and still passed, and the row said gate_admissible beside
    ``no_check``."""
    old, new = tmp_path / "old", tmp_path / "new"
    store(old, FIXED30)
    record = store(new, FIXED30) / f"{UPPER3}.feasibility.json"         # an earlier recheck and its kinematic records
    row_name = f"{UPPER3}.clarabel-pardiso.row.json"
    row = json.loads((old / row_name).read_text(encoding="utf-8"))
    for key in study.CHECK_KEYS:
        row.setdefault(key, True)
    (old / row_name).write_text(json.dumps(row), encoding="utf-8")

    def run_guarded(command, wall_limit, mem_gb):
        assert not record.exists() and not (new / row_name).exists()
        if death == "while it wrote its row":
            (new / row_name).write_text('{"case": "upp', encoding="utf-8")
        return "timeout", wall_limit, 0.0, 1, "the tail"

    monkeypatch.setattr(study, "run_guarded", run_guarded)
    study.recheck(old, new, only=UPPER3)
    row = json.loads((new / row_name).read_text(encoding="utf-8"))
    assert row["certificate"] == {"classification": "no_check", "note": "recheck timeout exit 1"}
    assert not set(study.CHECK_KEYS) & set(row) and "row_file" not in row
    assert row["old_certificate"]["classification"] == "certified_bound" and row["recheck"]["tail"] == "the tail"
    entry, failed, _ = judged(new, FIXED30)
    assert failed == UNCHECKED3 | {KINEMATIC3} and entry["p0_blocking"] is True


@pytest.mark.parametrize("defect, answered, classification",
                         [("lost", True, "no_value"), ("cut", True, "no_check"), ("cut", False, "no_check")])
def test_a_recheck_without_a_readable_result_keeps_p0_open(tmp_path, monkeypatch, no_arrays, defect, answered,
                                                           classification):
    """The recheck has nothing to check, so its own directory must not call the certificate ``missing`` and withhold."""
    old, new = tmp_path / "old", tmp_path / "new"
    result = store(old, FIXED30, unanswered=() if answered else {(3, "upper")}) / f"{UPPER3}.result.json"
    store(new, FIXED30)
    result.unlink()
    if defect == "cut":
        result.write_text('{"format": ', encoding="utf-8")

    def run_guarded(command, wall_limit, mem_gb):
        study.main(command[2:])
        return "completed", 0.1, 0.1, 0, ""

    monkeypatch.setattr(study, "run_guarded", run_guarded)
    study.recheck(old, new, only=UPPER3)
    (new / "certs" / "clarabel-pardiso" / f"{UPPER3}.result.json").unlink()     # the recheck directory never had it
    row = json.loads((new / f"{UPPER3}.clarabel-pardiso.row.json").read_text(encoding="utf-8"))
    assert row["certificate"]["classification"] == classification and "certificate_file" not in row
    entry, failed, _ = judged(new, FIXED30)
    assert UNCHECKED3 <= failed and entry["p0_blocking"] is True and entry["claim_withheld"] is False
    assert len(entry["file_notes"]) == 1


# ---------------------------------------------------------------------------------------------------
# The checker's kinematic record of the jump Upper (interface 11.1, 15.5)
# ---------------------------------------------------------------------------------------------------

def test_the_kinematic_record_is_for_the_gated_uppers_only():
    gated = {(case, mesh, formulation) for case in contract.ACTIVE for mesh in range(6)
             for formulation in (lr.LOWER_ID, lr.JUMP_ID, lr.CONTROL_ID) if study.kinematic_gate(case, mesh, formulation)}
    assert gated == {(case, mesh, lr.JUMP_ID) for case in contract.GATE_3D for mesh in range(5)}


@pytest.fixture
def gated_pad(mini_pad_case, monkeypatch):
    """``mini_pad`` as a true-3D gate case, with the supervisor's child processes run in this process."""
    monkeypatch.setattr(study, "kinematic_gate", lambda case, mesh, form: case == mini_pad_case and form == lr.JUMP_ID)

    def run_guarded(command, wall_limit, mem_gb):
        study.main(command[2:])
        return "completed", 0.1, 0.1, 0, ""

    monkeypatch.setattr(study, "run_guarded", run_guarded)
    return mini_pad_case


def test_the_jump_upper_gets_its_kinematic_record_and_so_does_a_stored_result(tmp_path, gated_pad, monkeypatch):
    old, new, on_disk = tmp_path / "old", tmp_path / "new", []
    row_name = study.stem_of(gated_pad, 0, lr.JUMP_ID, "clarabel-qdldl") + ".row.json"
    real = lc.feasibility

    def spy(*args):
        on_disk.append(json.loads((old / row_name).read_text(encoding="utf-8")))
        return real(*args)

    monkeypatch.setattr(lc, "feasibility", spy)
    row = run_row(old, gated_pad, lr.JUMP_ID)
    # The certificate was on record, and the kinematic item open, before the checker started again.
    assert on_disk[0]["certificate"]["classification"] == "certified_bound" and on_disk[0]["gate_admissible"] is True
    assert on_disk[0]["feasibility"] == {"status": "failed", "note": "the checker did not finish"}
    assert row["feasibility"]["status"] == "formulation_feasible" and "feasibility" in row["phases"]
    certificate_path = old / Path(row["certificate_file"].replace("\\", "/"))
    path = certificate_path.with_name(certificate_path.name.replace(".certificate.json", ".feasibility.json"))
    record, certificate = (json.loads(p.read_text(encoding="utf-8")) for p in (path, certificate_path))
    assert record["witness_result_sha256"] == certificate["result_sha256"] == row["result_sha256"]
    assert record["problem_sha256"] == certificate["problem_sha256"]
    contract.validate_feasibility(record, contract.load_document(old / f"{gated_pad}.m0.problem.json")[0])
    assert contract.gate_admissible(record)

    # A stored result gets the same record from the command, with no solve; also in a recheck directory.
    monkeypatch.setattr(study, "solve_program", lambda *args: pytest.fail("the command solved again"))
    path.unlink()
    study.main(["feasibility", "--data", str(old)])
    assert json.loads(path.read_text(encoding="utf-8")) == record
    for _ in range(2):      # a recheck makes the certificate again, so an earlier record goes and has to be made again too
        study.recheck(old, new)
        assert not list(new.rglob("*.feasibility.json"))
        assert "feasibility" not in json.loads((new / row_name).read_text(encoding="utf-8"))
        study.main(["feasibility", "--data", str(new)])
        assert json.loads((new / path.relative_to(old)).read_text(encoding="utf-8")) == record

    # A checker that refuses, and one that never answers, leave no record: neither the new one nor the old one.
    def refuse(*args):
        raise lc.CapacityRefusal("forced in a test")

    monkeypatch.setattr(lc, "feasibility", refuse)
    study.main(["feasibility", "--data", str(old)])
    after = json.loads((old / row_name).read_text(encoding="utf-8"))
    assert not path.exists() and after["feasibility"]["status"] == "failed" and "forced in a test" in after["feasibility"]["note"]
    assert after["certificate"] == row["certificate"] and after["gate_admissible"] is True
    path = new / path.relative_to(old)
    monkeypatch.setattr(study, "run_guarded", lambda command, wall, mem: ("timeout", wall, 0.0, 1, ""))
    study.main(["feasibility", "--data", str(new)])
    after = json.loads((new / row_name).read_text(encoding="utf-8"))
    assert not path.exists() and after["feasibility"] == {"status": "failed", "note": "timeout, exit code 1: "}


@pytest.mark.parametrize("defect, note", [
    ("missing", None),
    ("failed", "failed, the checker did not finish"),
    ("inconclusive", "inconclusive, rho_feas 0.01"),
    ("another result", "not offered, its witness is not the result stored beside it"),
    ("another mesh", None),
    ("no witness", "not offered, its witness is not the result stored beside it"),
    ("nothing beside it", "loose.feasibility.json: not offered, neither a result nor a certificate is stored beside it"),
    ("the witness of another mesh", "not offered, its witness is not the result stored beside it"),
])
def test_a_missing_or_failed_kinematic_record_never_reads_as_a_pass(tmp_path, no_arrays, defect, note):
    directory = store(tmp_path, FIXED30)
    entry, failed, _ = judged(tmp_path, FIXED30)
    assert entry["case_passed"] is True and entry["kinematic_notes"] == []
    path = directory / f"{UPPER3}.feasibility.json"
    record = json.loads(path.read_text(encoding="utf-8"))
    if defect == "inconclusive":
        record.update(status="inconclusive", rho_feas=0.01, witness_residual=0.01, numerator=0.01 * record["denominator"])
    elif defect == "another result":        # of an earlier run: the solve was repeated and the checker stopped after it
        record["witness_result_sha256"] = "1" * 64
    elif defect == "another mesh":          # superseded by a contract amendment
        record["problem_sha256"] = "0" * 64
    elif defect == "no witness":
        record["witness_result_sha256"] = None
    path.write_text(json.dumps(record), encoding="utf-8")
    if defect in ("missing", "failed"):
        path.unlink()
    elif defect == "nothing beside it":     # moved away from the result it was made from
        path.rename(tmp_path / f"{UPPER3}.loose.feasibility.json")
    elif defect == "the witness of another mesh":       # beside the result it names, of another problem than the record's
        path.unlink()
        other = directory / f"{FIXED30}.m2.q.{lr.JUMP_ID}.feasibility.json"
        record["witness_result_sha256"] = json.loads(other.read_text(encoding="utf-8"))["witness_result_sha256"]
        (tmp_path / "copy").mkdir()
        for end in ("result", "certificate"):
            source = other.with_name(other.name.replace("feasibility", end))
            (tmp_path / "copy" / source.name).write_text(source.read_text(encoding="utf-8"), encoding="utf-8")
        (tmp_path / "copy" / other.name).write_text(json.dumps(record), encoding="utf-8")
    if defect == "failed":
        row_path = tmp_path / f"{UPPER3}.clarabel-pardiso.row.json"
        row = json.loads(row_path.read_text(encoding="utf-8"))
        row["feasibility"] = {"status": "failed", "note": "the checker did not finish"}
        row_path.write_text(json.dumps(row), encoding="utf-8")
    entry, failed, _ = judged(tmp_path, FIXED30)
    assert failed == {("kinematic_status", 3, "missing")} and not entry["invalid_records"]
    assert entry["case_passed"] is False and entry["claim_withheld"] is False and entry["p0_blocking"] is True
    assert len(entry["kinematic_notes"]) == (note is not None)
    if note is not None:
        assert entry["kinematic_notes"][0].endswith(note)
        assert f"- `{entry['kinematic_notes'][0]}`" in (tmp_path / "s.md").read_text(encoding="utf-8")


def test_a_feasibility_run_killed_in_its_row_keeps_the_certificate(tmp_path, monkeypatch, no_arrays):
    directory = store(tmp_path, FIXED30)
    path = tmp_path / f"{UPPER3}.clarabel-pardiso.row.json"
    before = json.loads(path.read_text(encoding="utf-8"))

    def run_guarded(command, wall_limit, mem_gb):
        path.write_text("", encoding="utf-8")
        return "timeout", wall_limit, 0.0, 1, ""

    monkeypatch.setattr(study, "run_guarded", run_guarded)
    study.feasibility(tmp_path, only=UPPER3)
    assert json.loads(path.read_text(encoding="utf-8")) == \
        {**before, "feasibility": {"status": "failed", "note": "timeout, exit code 1: "}}
    assert not (directory / f"{UPPER3}.feasibility.json").exists()


def test_rows_of_a_superseded_mesh_count_for_nothing(tmp_path, mini_pad_case, monkeypatch):
    """Amendment 4 (OD6) moved two nodes of upper3d_phi10_d: a certificate of the old mesh 3 is no bound on the new one."""
    run_row(tmp_path, mini_pad_case, lr.JUMP_ID)
    summary = study.table(tmp_path, tmp_path / "summary.json")
    assert summary["rows"][0]["gate_value"] is not None and summary["superseded_rows"] == []
    assert summary["brackets"][0]["single"] == "jump"
    real = contract.load_problem_hashes()
    monkeypatch.setattr(contract, "load_problem_hashes", lambda: {**real, mini_pad_case: {"m0": "0" * 64}})
    summary = study.table(tmp_path, tmp_path / "summary.json", tmp_path / "summary.md")
    assert summary["rows"][0]["gate_value"] is None and summary["brackets"] == []
    assert summary["rows"][0]["gate_refusal"].startswith("superseded_problem")
    assert len(summary["superseded_rows"]) == 1 == summary["counts"]["superseded_rows"]
    assert summary["superseded_rows"][0] in (tmp_path / "summary.md").read_text(encoding="utf-8")
