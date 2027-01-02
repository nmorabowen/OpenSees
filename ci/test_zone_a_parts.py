"""Zone-A in parts (WP-1806): each test in exactly one part, and the check at the end can fail."""
import json
import os
import pathlib
import subprocess
import sys

import pytest
import yaml

import zone_a_parts as z

CI = pathlib.Path(__file__).resolve().parent
TIMES = json.loads(z.TIMES.read_text(encoding="utf-8"))


def test_every_file_is_in_one_part_and_the_order_does_not_matter():
    files = [f for f in TIMES if f.endswith(".py")] + [f"test_new_{i}.py" for i in range(50)]
    for parts in (1, 2, 3, 7):
        owner = z.share(files, parts, TIMES)
        assert set(owner) == set(files) and set(owner.values()) == set(range(1, parts + 1))
        assert z.share(files[::-1] + files[:5], parts, TIMES) == owner


def test_the_parts_take_the_same_time():
    owner, load = z.share(list(TIMES), 3, TIMES), {1: 0.0, 2: 0.0, 3: 0.0}
    for name, part in owner.items():
        load[part] += TIMES[name]
    assert max(load.values()) - min(load.values()) < 0.05 * max(load.values()), load


@pytest.mark.parametrize("text", ["0/3", "4/3", "3", "a/b", "1/0", "-1/3", "1/3 "])
def test_a_wrong_part_is_refused(text):
    with pytest.raises(pytest.UsageError):
        z.parse_part(text)


SUITE = {"test_a.py": "import pytest\npytestmark = pytest.mark.zone_a\n@pytest.mark.parametrize('i', range(4))\ndef test_x(i): pass\n",
         "test_b.py": "import pytest\n@pytest.mark.zone_a\ndef test_in(): pass\ndef test_not_in_zone_a(): assert 0\n",
         "test_c.py": "import pytest\n@pytest.mark.zone_a\ndef test_skipped(): pytest.skip('no')\n",
         "test_d.py": "import pytest\npytestmark = pytest.mark.zone_a\ndef test_1(): pass\ndef test_2(): pass\n"}


def _run(folder, part, parts=3, **change):
    """Run one part of a small suite in a process of its own. Returns (exit code, report or None, the names that ran)."""
    for name, text in dict(SUITE, **change).items():
        (folder / name).write_text(text, encoding="utf-8")
    (folder / "pytest.ini").write_text("[pytest]\nmarkers =\n    zone_a: x\n", encoding="utf-8")
    report = folder / f"r{part}.json"
    done = subprocess.run([sys.executable, "-m", "pytest", "-v", "-p", "no:cacheprovider", "-m", "zone_a", "-p", "zone_a_parts",
                           "--part", f"{part}/{parts}", "--part-report", str(report)], cwd=folder, capture_output=True, text=True,
                          env=dict(os.environ, PYTHONPATH=str(CI), PYTEST_ADDOPTS=""), timeout=120)
    ran = [line.split(" ")[0] for line in done.stdout.splitlines() if line.startswith("test_") and "::" in line]
    return done.returncode, json.loads(report.read_text(encoding="utf-8")) if report.exists() else None, ran


def test_three_parts_run_every_test_once(tmp_path):
    runs = [_run(tmp_path, part) for part in (1, 2, 3)]
    assert [code for code, _, _ in runs] == [0, 0, 0]
    names = [name for _, _, ran in runs for name in ran]
    assert len(names) == len(set(names)) == 8 and not any("not_in_zone_a" in n for n in names)
    assert z.wrong([report for _, report, _ in runs], 3) == []


def test_a_failure_shows_in_the_report(tmp_path):
    bad = {"test_d.py": SUITE["test_d.py"] + "def test_3(): assert 0\n"}
    runs = [_run(tmp_path, part, **bad) for part in (1, 2, 3)]
    assert sorted(code for code, _, _ in runs) == [0, 0, 1]
    assert [p for p in z.wrong([r for _, r, _ in runs], 3) if "pytest ended with 1" in p]


def test_a_process_that_leaves_early_with_0_has_no_report(tmp_path):
    early = {"test_a.py": SUITE["test_a.py"] + "def test_leave():\n    import os\n    os._exit(0)\n"}
    runs = [_run(tmp_path, part, **early) for part in (1, 2, 3)]
    assert [code for code, _, _ in runs] == [0, 0, 0] and sum(report is None for _, report, _ in runs) == 1


def _reports(**change):
    good = [dict(part=p, parts=3, whole=30, own=10, ran=10, digest="d", exit=0) for p in (1, 2, 3)]
    good[1].update(change)
    return good


@pytest.mark.parametrize("change, says", [
    ({}, None), (dict(exit=1), "ended with 1"), (dict(ran=9), "9 of its 10"), (dict(digest="e"), "same tests"),
    (dict(whole=31), "same tests"), (dict(own=9, ran=9), "29 tests, the suite has 30"), (dict(part=3), "one report of each"),
    (dict(parts=2), "one report of each")])
def test_what_is_wrong_is_found(change, says):
    found = z.wrong(_reports(**change), 3)
    assert found == [] if says is None else any(says in f for f in found), found


def test_a_missing_part_and_an_empty_suite_are_wrong():
    assert z.wrong(_reports()[:2], 3)
    assert "no test was collected" in z.wrong([dict(r, whole=0, own=0, ran=0) for r in _reports()], 3)


def _wait(tmp_path, monkeypatch, answers, reports=None, minutes=1.0):
    """wait() against answers of `gh` written here. Each answer is a list of jobs, or None for a failed call."""
    monkeypatch.setenv("GITHUB_REPOSITORY", "o/r")
    monkeypatch.setenv("GITHUB_RUN_ID", "7")
    reports, left, clock = reports or _reports(), list(answers), [0.0]
    (tmp_path / "own.json").write_text(json.dumps(reports[0]), encoding="utf-8")

    def ask(*args):
        if args[0] == "api":
            jobs = left.pop(0) if len(left) > 1 else left[0]
            text = "" if jobs is None else "\n".join("\t".join(map(str, j)) for j in jobs)
            return subprocess.CompletedProcess(args, int(jobs is None), text, "HTTP 502" if jobs is None else "")
        part = int(args[args.index("--name") + 1].rsplit("-", 1)[1])
        folder = pathlib.Path(args[args.index("--dir") + 1])
        folder.mkdir(parents=True)
        (folder / "zone_a_part.json").write_text(json.dumps(reports[part - 1]), encoding="utf-8")
        return subprocess.CompletedProcess(args, 0, "", "")

    def sleep(seconds):
        clock[0] += seconds

    return z.wait(3, tmp_path / "own.json", minutes, ask=ask, sleep=sleep, clock=lambda: clock[0])


def _jobs(two=("completed", "success"), three=("completed", "success"), attempt=1):
    return [(z.JOB.format(2, 3), attempt, 20 + attempt, *two), (z.JOB.format(3, 3), attempt, 30 + attempt, *three),
            ("Zone-A (Ubuntu)", attempt, 10 + attempt, "in_progress", "-")]


def test_wait_passes_when_all_parts_did(tmp_path, monkeypatch):
    assert _wait(tmp_path, monkeypatch, [[], None, _jobs(three=("in_progress", "-")), _jobs()]) == 0


@pytest.mark.parametrize("end", ["failure", "cancelled", "skipped", "timed_out", "neutral", "action_required", "-"])
def test_wait_fails_when_a_part_did_not_succeed(tmp_path, monkeypatch, end):
    assert _wait(tmp_path, monkeypatch, [_jobs(three=("completed", end))]) == 1


@pytest.mark.parametrize("answers", [[None], [[]], [_jobs()[:1]], [_jobs(two=("queued", "-"))]])
def test_wait_gives_up_with_a_failure(tmp_path, monkeypatch, answers):
    assert _wait(tmp_path, monkeypatch, answers) == 1


def test_wait_fails_when_a_test_did_not_run(tmp_path, monkeypatch):
    assert _wait(tmp_path, monkeypatch, [_jobs()], _reports(ran=9)) == 1


def test_wait_looks_at_the_newest_attempt(tmp_path, monkeypatch):
    red, green = _jobs(two=("completed", "failure")), _jobs(attempt=2)
    assert _wait(tmp_path, monkeypatch, [green + red]) == 0
    assert _wait(tmp_path, monkeypatch, [_jobs() + _jobs(two=("completed", "failure"), attempt=2)]) == 1


def test_the_times_come_from_the_lines_of_a_log():
    log = ["2027-01-02T05:50:21.0000000Z collecting ... collected 3 items", "2027-01-02T05:50:25.5000000Z test_a.py::test_1[x y] PASSED [ 1%]",
           "2027-01-02T05:50:26.0000000Z WARNING test_b.py::no", "2027-01-02T05:50:27.0000000Z \x1b[32mtest_b.py::test_2 SKIPPED (a)\x1b[0m",
           "2027-01-02T05:50:28.5000000Z test_a.py::test_3 XFAIL"]
    assert z.read_times(log) == {"test_a.py": 6.0, "test_b.py": 1.5}
    assert z.table({"test_a.py": 6.0, "test_b.py": 1.5}) == {"other files": 1.5, "test_a.py": 6.0}


def test_the_workflow_runs_the_parts_that_the_check_waits_for():
    jobs = yaml.safe_load((CI.parent / ".github/workflows/ladruno.yml").read_text(encoding="utf-8"))["jobs"]
    first, others = jobs["zone-a-ubuntu"], jobs["zone-a-part"]
    numbers, parts = others["strategy"]["matrix"]["part"], len(others["strategy"]["matrix"]["part"]) + 1
    assert numbers == list(range(2, parts + 1)) and others["strategy"]["fail-fast"] is False
    assert others["name"].replace("${{ matrix.part }}", "2") == z.JOB.format(2, parts)
    assert first["name"] == "Zone-A (Ubuntu)"                   # the required check
    assert first["needs"] == others["needs"] == "changes"       # it must not wait behind `needs:` (see zone_a_parts.py)
    assert first["if"] == others["if"] and first["permissions"]["actions"] == "read"
    runs = [s.get("run", "") for s in first["steps"]]
    assert f"run_zone_a_part.sh 1 {parts} " in "".join(runs) and f"wait --parts {parts} " in runs[-1] and "if" not in first["steps"][-1]
    assert any(f"run_zone_a_part.sh ${{{{ matrix.part }}}} {parts} " in s.get("run", "") for s in others["steps"])
    assert any(s.get("with", {}).get("name") == z.REPORT.format("${{ matrix.part }}") for s in others["steps"])
