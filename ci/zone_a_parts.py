#!/usr/bin/env python3
"""Zone-A in parts that run side by side (WP-1806).

    pytest -p zone_a_parts --part 2/3 --part-report r.json ...   run one part (ci/ on PYTHONPATH; ci/run_zone_a_part.sh)
    python ci/zone_a_parts.py wait --parts 3 --own r.json        in the job of part 1: wait for the others, check them all
    python ci/zone_a_parts.py times <log of a run> [...]         write ci/zone_a_times.json again

Whole files are shared out, the longest first, each to the part with the least to do. Every part collects the whole suite
and leaves out what is not its own, so each test is in exactly one part: a file without a known time too. Each part
reports the set of tests it saw (as a digest), how many are its own, and how many ran. `wait` fails unless all the sets
are equal, the numbers add up to the whole, and every part ran all of its own.

The job of part 1 waits, instead of a last job behind `needs:`. Such a job has no check run until the parts end, so the
check "skipped" of the draft run would stand for it until then, and a skipped required check counts as passed
(Ladruno_internal/WORKFLOW_GOTCHAS.md section 8).
"""
import argparse
import collections
import datetime
import hashlib
import json
import os
import pathlib
import re
import subprocess
import sys
import tempfile
import time

import pytest

TIMES = pathlib.Path(__file__).with_name("zone_a_times.json")
JOB = "Zone-A part {} of {}"                    # the name in ladruno.yml
REPORT = "zone-a-part-{}"                       # the artifact that holds the report of a part


def share(files, parts, times):
    """{file: part, from 1}. The same for the same files: every part works it out for itself."""
    usual = times.get("other files", 1.0)
    load, owner = [0.0] * parts, {}
    for name in sorted(set(files), key=lambda f: (-times.get(f, usual), f)):
        part = min(range(parts), key=lambda k: (load[k], k))
        owner[name] = part + 1
        load[part] += times.get(name, usual)
    return owner


def parse_part(text):
    found = re.fullmatch(r"([1-9]\d*)/([1-9]\d*)", text or "")
    if not found or int(found[1]) > int(found[2]):
        raise pytest.UsageError(f"--part wants <part>/<parts>, for example 2/3, not {text!r}")
    return int(found[1]), int(found[2])


# ---- the pytest plugin ------------------------------------------------------------------------------------------------
def pytest_addoption(parser):
    parser.addoption("--part", default=None, help="run one part of the collected test files, for example 2/3")
    parser.addoption("--part-report", default=None, help="write what this part saw and ran to this JSON file")


@pytest.hookimpl(trylast=True)                  # after `-m zone_a` has taken its tests out
def pytest_collection_modifyitems(config, items):
    if config.getoption("--part") is None:
        return
    part, parts = parse_part(config.getoption("--part"))
    file_of = {item: item.nodeid.split("::")[0] for item in items}
    owner = share(file_of.values(), parts, json.loads(TIMES.read_text(encoding="utf-8")))
    own = [item for item in items if owner[file_of[item]] == part]
    names = "\n".join(sorted(item.nodeid for item in items))
    config.zone_a_part = dict(part=part, parts=parts, whole=len(items), own=len(own), ran=0,
                              digest=hashlib.sha256(names.encode("utf-8")).hexdigest())
    config.hook.pytest_deselected(items=[item for item in items if owner[file_of[item]] != part])
    items[:] = own


class _Count:
    def __init__(self, config):
        self.config = config

    def pytest_runtest_logfinish(self):
        if hasattr(self.config, "zone_a_part"):
            self.config.zone_a_part["ran"] += 1

    def pytest_sessionfinish(self, exitstatus):
        report, path = getattr(self.config, "zone_a_part", None), self.config.getoption("--part-report")
        if report and path:
            pathlib.Path(path).write_text(json.dumps(dict(report, exit=int(exitstatus))), encoding="utf-8")


def pytest_configure(config):
    config.pluginmanager.register(_Count(config), "zone-a-count")


# ---- the check at the end ---------------------------------------------------------------------------------------------
def wrong(reports, parts):
    """What is wrong with the reports of the parts, as a list of sentences. Empty: every test ran once."""
    found = collections.Counter(r["part"] for r in reports)
    if found != collections.Counter(range(1, parts + 1)) or any(r["parts"] != parts for r in reports):
        return [f"expected one report of each of {parts} parts, got {sorted(found.elements())}"]
    out = [f"part {r['part']}: pytest ended with {r['exit']}" for r in reports if r["exit"] != 0]
    out += [f"part {r['part']}: {r['ran']} of its {r['own']} tests ran" for r in reports if r["ran"] != r["own"]]
    if len({(r["whole"], r["digest"]) for r in reports}) != 1:
        out.append("the parts did not collect the same tests: " + ", ".join(f"{r['whole']} in part {r['part']}" for r in reports))
    elif sum(r["own"] for r in reports) != reports[0]["whole"]:
        out.append(f"the parts have {sum(r['own'] for r in reports)} tests, the suite has {reports[0]['whole']}")
    if not reports[0]["whole"]:
        out.append("no test was collected")
    return out


def _gh(*args):
    return subprocess.run(["gh", *args], capture_output=True, text=True, timeout=120)


def newest(rows):
    """{job name: (status, conclusion)} of the latest attempt, from (name, attempt, id, status, conclusion)."""
    last = {}
    for name, attempt, number, status, conclusion in rows:
        key = (int(attempt), int(number))
        if name not in last or key > last[name][0]:
            last[name] = (key, status, conclusion)
    return {name: value[1:] for name, value in last.items()}


def wait(parts, own, minutes, ask=_gh, sleep=time.sleep, clock=time.monotonic):
    """Wait until the jobs of the other parts have ended, then check all reports. Returns the exit code."""
    repo, run = os.environ["GITHUB_REPOSITORY"], os.environ["GITHUB_RUN_ID"]
    names = {part: JOB.format(part, parts) for part in range(2, parts + 1)}
    until, said = clock() + 60.0 * minutes, None
    while True:
        answer = ask("api", "--paginate", f"repos/{repo}/actions/runs/{run}/jobs?filter=all&per_page=100", "--jq",
                     ".jobs[]|[.name,.run_attempt,.id,.status,(.conclusion // \"-\")]|@tsv")
        state = {}
        if answer.returncode == 0:
            state = newest(line.split("\t") for line in answer.stdout.splitlines() if line.count("\t") == 4)
        now = {name: state.get(name, ("not seen", "-")) for name in names.values()}
        if now != said:
            print("; ".join(f"{name}: {s} {c}" for name, (s, c) in now.items()), answer.stderr.strip()[:200], flush=True)
            said = now
        bad = [f"{name} ended with {c}" for name, (s, c) in now.items() if s == "completed" and c != "success"]
        if bad:
            print("::error::" + "; ".join(bad))
            return 1
        if all(s == "completed" for s, _ in now.values()):
            break
        if clock() > until:
            print(f"::error::after {minutes} minutes: " + "; ".join(f"{name} is {s}" for name, (s, _) in now.items()))
            return 1
        sleep(20)
    reports = [json.loads(pathlib.Path(own).read_text(encoding="utf-8"))]
    with tempfile.TemporaryDirectory() as folder:
        for part in names:
            for _ in range(5):
                got = ask("run", "download", run, "--repo", repo, "--name", REPORT.format(part), "--dir", f"{folder}/{part}")
                if got.returncode == 0:
                    break
                sleep(10)
            else:
                print(f"::error::no report of part {part}: {got.stderr.strip()[:300]}")
                return 1
            reports += [json.loads(f.read_text(encoding="utf-8")) for f in pathlib.Path(folder, str(part)).glob("*.json")]
    for r in reports:
        print(f"part {r['part']}: {r['ran']} of {r['own']} tests ran, {r['whole']} in the suite, digest {r['digest'][:12]}")
    problems = wrong(reports, parts)
    for problem in problems:
        print("::error::" + problem)
    return 1 if problems else 0


# ---- the times --------------------------------------------------------------------------------------------------------
def read_times(lines):
    """{file: seconds} from the log of a job that ran `pytest -v`: each line starts with its time."""
    last, out = None, collections.Counter()
    for line in lines:
        line = re.sub(r"\x1b\[[0-9;]*[A-Za-z]", "", line).lstrip("\ufeff")
        stamp = re.match(r"(\d{4}-\d\d-\d\dT\d\d:\d\d:\d\d)\.(\d+)Z (.*)", line)
        if not stamp:
            continue
        now = datetime.datetime.fromisoformat(stamp[1]).timestamp() + float("0." + stamp[2])
        if stamp[3].startswith("collecting"):
            last = now
        test = re.match(r"(\S*test_\w+\.py)::.* (PASSED|FAILED|SKIPPED|XFAIL|XPASS|ERROR)\b", stamp[3])
        if test and last is not None:
            out[test[1]] += now - last
            last = now
    return dict(out)


def table(seconds, least=3.0):
    """The files that take `least` seconds or more, and the mean of the rest."""
    rest = [s for s in seconds.values() if s < least]
    out = {"other files": round(sum(rest) / max(len(rest), 1), 2)}
    return dict(out, **{f: round(s, 1) for f, s in sorted(seconds.items()) if s >= least})


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    command = parser.add_subparsers(dest="command", required=True)
    w = command.add_parser("wait")
    w.add_argument("--parts", type=int, required=True)
    w.add_argument("--own", required=True)
    w.add_argument("--minutes", type=float, default=45.0)
    command.add_parser("times").add_argument("log", nargs="+")
    args = parser.parse_args(argv)
    if args.command == "wait":
        return wait(args.parts, args.own, args.minutes)
    seconds = {}
    for log in args.log:                        # the parts of one run have a log each
        with open(log, encoding="utf-8", errors="replace") as lines:
            seconds.update(read_times(lines))
    if not seconds:
        print("no test found in the log")
        return 1
    TIMES.write_text(json.dumps(table(seconds), indent=0) + "\n", encoding="utf-8", newline="\n")
    print(f"{TIMES.name}: {len(seconds)} files, {sum(seconds.values()) / 60:.1f} minutes")
    return 0


if __name__ == "__main__":
    sys.exit(main())
