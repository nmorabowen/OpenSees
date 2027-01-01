"""Loaded force-based members give the same forces on several threads as on one (#1672).

The elements that keep their loads (forceBeamColumn, LadrunoForceBeamColumn) ask each load for
its data at every section, on the worker threads. Every load class returned one static vector,
so a member could read the load of another one: wrong forces, often with analyze 0.

Each member here has its own load. The cantilevers are checked against statics (support
reactions and the forces of the section at the support), the fixed members with a uniform load
against w L^2 / 12, and every number against the one-thread run, bit for bit.
"""
import os
import re
import subprocess
from pathlib import Path

import pytest

from _testbed import ops
from _testbed.subprocess_run import pinned_child

pytestmark = [pytest.mark.zone_a]

REPO = Path(__file__).resolve().parents[1]
L = 4.0
MEMBERS = 480
STEPS = 5
A, B, X = 0.2, 0.65, 0.4          # span of the partial load, place of the point load (x/L)
KINDS = ("uniform", "partial", "point")
ELEMENTS = ("forceBeamColumn", "LadrunoForceBeamColumn")


def _thread_counts():
    most = ops.ladrunoThreads(1024)
    ops.ladrunoThreads(1)
    counts = [n for n in (2, 3, 4, 8) if n <= most]
    if not counts:
        pytest.skip("one processor: nothing runs at the same time")
    return counts


def _kind(i):
    return KINDS[i % 3]


def _is_cantilever(i):
    return i % 2 == 0


def _load_values(i, ndm):
    """Load of member i along x, y, z: at the start and at the end of its span."""
    start = (0.3 * i, -float(i), 0.5 * i + 7.0)
    end = (0.1 * i, -2.0 * i, 0.25 * i)
    if ndm == 2:
        start, end = start[:2] + (0.0,), end[:2] + (0.0,)
    return start, (end if _kind(i) == "partial" else start)


def _ele_load_args(i, ndm):
    (x, y, z), (xe, ye, ze) = _load_values(i, ndm)
    if _kind(i) == "point":
        return ("-beamPoint", y, X, x) if ndm == 2 else ("-beamPoint", y, z, X, x)
    if _kind(i) == "uniform":
        return ("-beamUniform", y, x) if ndm == 2 else ("-beamUniform", y, z, x)
    if ndm == 2:
        return ("-beamUniform", y, x, A, B, ye, xe)
    return ("-beamUniform", y, z, x, A, B, ye, ze, xe)


def _resultant(i, ndm):
    """(force, moment about the support) of the load of member i, for x, y and z."""
    out = []
    for q0, q1 in zip(*_load_values(i, ndm)):
        if _kind(i) == "point":
            out.append((q0, q0 * X * L))
            continue
        a, b = (A * L, B * L) if _kind(i) == "partial" else (0.0, L)
        out.append((0.5 * (q0 + q1) * (b - a),
                    (b - a) * (q0 * (2 * a + b) + q1 * (a + 2 * b)) / 6.0))
    return out


def _build(element, ndm):
    ndf = 3 * (ndm - 1)
    ops.wipe()
    ops.model("basic", "-ndm", ndm, "-ndf", ndf)
    if ndm == 2:
        ops.geomTransf("Linear", 1)
        ops.section("Elastic", 1, 2.0e8, 0.04, 1.6e-4)
    else:
        ops.geomTransf("Linear", 1, 0.0, 0.0, 1.0)
        ops.section("Elastic", 1, 2.0e8, 0.04, 1.6e-4, 1.2e-4, 8.0e7, 2.0e-4)
    ops.beamIntegration("Lobatto", 1, 1, 5)
    for i in range(1, MEMBERS + 1):
        rest = [0.0] * (ndm - 2)
        ops.node(2 * i - 1, 0.0, float(i), *rest)
        ops.node(2 * i, L, float(i), *rest)
        ops.fix(2 * i - 1, *[1] * ndf)
        if not _is_cantilever(i):
            ops.fix(2 * i, *[1] * ndf)
        ops.element(element, i, 2 * i - 1, 2 * i, 1, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)


def _analysis(threads):
    ops.ladrunoThreads(threads)
    ops.constraints("Plain")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.test("NormUnbalance", 1.0e-7, 10, 5)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static", "-noWarnings")


def _run(element, ndm, threads):
    """One dict per step: analyze code, reactions of the supports, section forces, displacements."""
    _build(element, ndm)
    for i in range(1, MEMBERS + 1):
        ops.eleLoad("-ele", i, "-type", *_ele_load_args(i, ndm))
    _analysis(threads)
    members = range(1, MEMBERS + 1)
    steps = []
    for _ in range(STEPS):
        code = ops.analyze(1)
        ops.reactions()
        steps.append({
            "analyze": code,
            "reaction": {i: ops.nodeReaction(2 * i - 1) for i in members},
            "section": {i: ops.eleResponse(i, "section", 1, "force") for i in members},
            "disp": {i: ops.nodeDisp(2 * i) for i in members if _is_cantilever(i)},
        })
    ops.ladrunoThreads(1)
    return steps


def _errors(steps, ndm):
    """What is wrong against statics, as text."""
    bad = []
    for n, step in enumerate(steps, 1):
        if step["analyze"] != 0:
            bad.append(f"step {n}: analyze {step['analyze']}")
        for i in range(1, MEMBERS + 1):
            (fx, _), (fy, my), (fz, mz) = _resultant(i, ndm)
            got = list(step["reaction"][i]) + list(step["section"][i])
            if _is_cantilever(i):
                if ndm == 2:
                    want = [-fx, -fy, -my, fx, my]
                else:
                    want = [-fx, -fy, -fz, 0.0, mz, -my, fx, my, -mz, 0.0]
            elif _kind(i) == "uniform":
                (_, wy, wz), _ = _load_values(i, ndm)
                ey, ez = wy * L * L / 12.0, wz * L * L / 12.0
                if ndm == 2:
                    want = [-fx / 2, -fy / 2, -ey, fx / 2, ey]
                else:
                    want = [-fx / 2, -fy / 2, -fz / 2, 0.0, ez, -ey, fx / 2, ey, -ez, 0.0]
            else:
                continue
            tol = 1.0e-9 * n * (abs(fx) + abs(fy) + abs(fz)) * L
            if len(got) != len(want) or any(abs(g - n * w) > tol for g, w in zip(got, want)):
                bad.append(f"step {n}, member {i} ({_kind(i)}): {got}, statics {[n * w for w in want]}")
    return bad


def _differences(many, one):
    """Members whose numbers are not those of the one-thread run, bit for bit."""
    return [(n, key, i, a[key][i], v)
            for n, (a, b) in enumerate(zip(many, one), 1) for key in b if key != "analyze"
            for i, v in b[key].items() if a[key][i] != v]


@pytest.mark.parametrize("ndm", (2, 3))
@pytest.mark.parametrize("element", ELEMENTS)
def test_every_member_keeps_its_own_load(element, ndm):
    counts = _thread_counts()
    one = _run(element, ndm, 1)
    bad = _errors(one, ndm)
    assert not bad, f"1 thread: {len(bad)} wrong, first {bad[:2]}"
    for threads in counts:
        many = _run(element, ndm, threads)
        bad = _errors(many, ndm)
        assert not bad, f"{threads} threads: {len(bad)} wrong, first {bad[:2]}"
        bad = _differences(many, one)
        assert not bad, f"{threads} threads: {len(bad)} results are not those of 1 thread, first {bad[:2]}"


def warning_run(element, ndm, threads):
    """For a child process: every 8th member also gets a load that it does not know."""
    _build(element, ndm)
    for i in range(1, MEMBERS + 1):
        if i % 8 == 0:
            ops.eleLoad("-ele", i, "-type", "-BrickW")
        ops.eleLoad("-ele", i, "-type", *_ele_load_args(i, ndm))
    _analysis(threads)
    for _ in range(2):
        print("analyze", ops.analyze(1))
        for i in range(1, MEMBERS + 1):
            print(i, *map(repr, ops.eleResponse(i, "section", 1, "force")))


@pytest.mark.parametrize("element, ndm", (("forceBeamColumn", 2), ("forceBeamColumn", 3),
                                          ("LadrunoForceBeamColumn", 2)))
def test_warnings_of_a_load_the_member_does_not_know(element, ndm):
    """These members take any load and say in update() that they do not know its type. Every thread
    writes to the one opserr, so each line must come out whole, and the other loads must count.
    In a child process: a worker thread writes to the C stderr, which capfd does not see."""
    threads = _thread_counts()[-1]
    result = {}
    for n in (1, threads):
        script = f"import {__name__} as t; t.warning_run({element!r}, {ndm}, {n})"
        argv, env = pinned_child(["-c", script])
        proc = subprocess.run(argv, capture_output=True, text=True, encoding="utf-8", errors="replace",
                              timeout=120, env=env, stdin=subprocess.DEVNULL)
        assert proc.returncode == 0, proc.stderr[-3000:]
        result[n] = (proc.stdout.splitlines(),
                     sorted(re.findall(r"^.*(?:unknown|tag:).*$", proc.stderr, flags=re.M)))
    numbers, warnings = result[1]
    assert numbers.count("analyze 0") == 2 and len(set(warnings)) == MEMBERS // 8
    numbers_n, warnings_n = result[threads]
    bad = [(a, b) for a, b in zip(numbers_n, numbers) if a != b]
    assert not bad, f"{threads} threads: {len(bad)} results are not those of 1 thread, first {bad[:2]}"
    assert warnings_n == warnings


# --------------------------------------------------------------------------
# classic Tcl: the same loads through the other parser
# --------------------------------------------------------------------------
def _find_exe():
    exe = os.environ.get("LADRUNO_TCL_EXE")
    if exe:
        return exe if Path(exe).is_file() else None
    name = "OpenSees.exe" if os.name == "nt" else "OpenSees"
    for cand in (REPO / "dist" / "bin" / name,           # build.bat, build.sh
                 REPO / "build" / "Release" / name):     # the Zone-A build tree
        if cand.is_file():
            return str(cand)
    return None


TCL_EXE = _find_exe()


def _deck(element, ndm, threads):
    ndf = 3 * (ndm - 1)
    rest = " 0.0" * (ndm - 2)
    ones = " 1" * ndf
    out = [f"model basic -ndm {ndm} -ndf {ndf}"]
    if ndm == 2:
        out += ["geomTransf Linear 1", "section Elastic 1 2.0e8 0.04 1.6e-4"]
    else:
        out += ["geomTransf Linear 1 0.0 0.0 1.0",
                "section Elastic 1 2.0e8 0.04 1.6e-4 1.2e-4 8.0e7 2.0e-4"]
    for i in range(1, MEMBERS + 1):
        out += [f"node {2 * i - 1} 0.0 {i}.0{rest}", f"node {2 * i} {L} {i}.0{rest}",
                f"fix {2 * i - 1}{ones}"]
        if not _is_cantilever(i):
            out.append(f"fix {2 * i}{ones}")
        out.append(f'element {element} {i} {2 * i - 1} {2 * i} 1 "Lobatto 1 5"')
    out += ["timeSeries Linear 1", "pattern Plain 1 1 {"]
    out += [f"eleLoad -ele {i} -type " + " ".join(map(str, _ele_load_args(i, ndm)))
            for i in range(1, MEMBERS + 1)]
    out += ["}", f"ladrunoThreads {threads}", "constraints Plain", "numberer RCM", "system UmfPack",
            "test NormUnbalance 1.0e-7 10 5", "algorithm Newton", "integrator LoadControl 1.0",
            "analysis Static",
            f"for {{set n 1}} {{$n <= {STEPS}}} {{incr n}} {{",
            "  set code [analyze 1]", "  reactions", '  puts "STEP $code"',
            f"  for {{set i 1}} {{$i <= {MEMBERS}}} {{incr i}} {{",
            '    puts "M $i [nodeReaction [expr {2*$i-1}]] [eleResponse $i section 1 force]"',
            "  }", "}"]
    return "\n".join(out) + "\n"


@pytest.mark.skipif(TCL_EXE is None,
                    reason="classic OpenSees exe not found (build it, or set LADRUNO_TCL_EXE)")
@pytest.mark.parametrize("ndm", (2, 3))
def test_classic_tcl(ndm, tmp_path):
    threads = _thread_counts()[-1]
    ndf = 3 * (ndm - 1)
    text = {}
    for n in (1, threads):
        deck = tmp_path / f"threads{n}.tcl"
        deck.write_text(_deck("forceBeamColumn", ndm, n), encoding="utf-8", newline="\n")
        proc = subprocess.run([TCL_EXE, str(deck)], capture_output=True, text=True, timeout=120,
                              env=dict(os.environ, LADRUNO_OPENSEES_QUIET="1"), cwd=str(tmp_path),
                              stdin=subprocess.DEVNULL)
        out = proc.stdout + proc.stderr
        text[n] = [line.split() for line in out.splitlines() if line.startswith(("STEP ", "M "))]
        steps = []
        for w in text[n]:
            if w[0] == "STEP":
                steps.append({"analyze": int(w[1]), "reaction": {}, "section": {}})
            else:
                v = [float(x) for x in w[2:]]
                steps[-1]["reaction"][int(w[1])], steps[-1]["section"][int(w[1])] = v[:ndf], v[ndf:]
        assert len(steps) == STEPS, out[-3000:]
        bad = _errors(steps, ndm)
        assert not bad, f"{n} threads: {len(bad)} wrong, first {bad[:2]}"
    bad = [(a, b) for a, b in zip(text[threads], text[1]) if a != b]
    assert not bad, f"{threads} threads: {len(bad)} results are not those of 1 thread, first {bad[:2]}"
