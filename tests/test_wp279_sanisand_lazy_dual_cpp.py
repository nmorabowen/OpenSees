"""WP-279: LadrunoSANISAND's lazy dual tangent, on the real classes.

g++ compiles and links LadrunoSANISAND, its two wrappers and ManzariDafalias as they are (only
the interpreter, LAPACK and a few unrelated materials are stubbed; the file list and the stubs are
WP-278's, tests/test_wp278_sanisand_dual_window_cpp.py) with
tests/ladruno_sanisand_lazy_dual_check.cpp, which drives each point under the three strategies
(eager, lazy, adaptive) through the same calls, for IntScheme 1 and 2, 3D and plane strain, and
requires the same tangent bits at every read: after an update, after a commit, after a revert,
after a new update, from a getCopy, across a strategy switch, in mode 2's window; a read to
leave the state and the census untouched; and the census of what was computed.

BREAK THE GATE: each sabotaged copy in MUTANTS must make that program fail on the checks named
for it. A mutant is an exact text replacement in one source file, and its anchor must still be
in the source, so a refactor cannot turn one into a no-op unnoticed.
"""
import os

import pytest

import test_wp278_sanisand_dual_window_cpp as w278

pytestmark = [pytest.mark.zone_a]

_HERE = os.path.dirname(os.path.abspath(__file__))
_SRC = os.path.join(os.path.dirname(_HERE), "SRC")
_TARGETS = {
    "mat": os.path.join(_SRC, "material", "nD", "LadrunoSANISAND.cpp"),
    "w3d": os.path.join(_SRC, "material", "nD", "LadrunoSANISAND3D.cpp"),
}
_CHECK = os.path.join(_HERE, "ladruno_sanisand_lazy_dual_check.cpp")

_ENSURE_REPLAY = ("    double D[36], Ce[36];\n"
                  "    if (!KGlue::replayME(mLadrunoDualRec, D, Ce))")
_CPPM_COMPUTE = ("    double D[36];\n"
                 "    if (!KGlue::cppmTangent(mLadrunoDualRec, D)) {")

# name -> (target file, [(old, new), ...], the checks that must fail)
MUTANTS = {
    # the replay re-integrates the material in place instead of a scratch copy (the census moves)
    "replay_writes_state": ("mat", [
        (_ENSURE_REPLAY, "    double D[36], Ce[36];\n"
                         "    KGlue::integrateME<ladruno_dual::Dual<6> >(*this, D);\n"
                         "    if (!KGlue::replayME(mLadrunoDualRec, D, Ce))")],
        ["a read leaves the state and the census untouched"]),
    "cppm_replay_writes_state": ("mat", [
        (_CPPM_COMPUTE, "    double D[36];\n"
                        "    ManzariDafalias::integrate();\n"
                        "    if (!KGlue::cppmTangent(mLadrunoDualRec, D)) {")],
        ["a read leaves the state and the census untouched"]),
    # the owed dual is forgotten at the commit / the revert (eager keeps its tangent across both)
    "record_dropped_at_commit": ("mat", [
        ("    mLadrunoDualReadThisStep = false;\n\n",
         "    mLadrunoDualReadThisStep = false;\n    this->ladrunoDualDrop();\n\n")],
        ["a read after the commit is eager's (the record survives the commit)"]),
    "record_dropped_at_revert": ("mat", [
        ("    int res = ManzariDafalias::revertToLastCommit();",
         "    this->ladrunoDualDrop();\n    int res = ManzariDafalias::revertToLastCommit();")],
        ["a read after a revert is eager's (the record survives the revert)"]),
    # the replay reads the inputs off the members at the read: after a commit they have moved
    "inputs_read_at_the_read": ("mat", [
        (_ENSURE_REPLAY, "    double D[36], Ce[36];\n"
                         "    KGlue::record(*this, mLadrunoDualRec.preZ, mLadrunoDualRec.preDG, mLadrunoDualRec);\n"
                         "    if (!KGlue::replayME(mLadrunoDualRec, D, Ce))")],
        ["a read after the commit is eager's (the record survives the commit)"]),
    # IntScheme 2: the IFT reads the committed state, mK, mG off the members at the read
    "cppm_inputs_read_at_the_read": ("mat", [
        (_CPPM_COMPUTE, "    double D[36];\n"
                        "    KGlue::record(*this, mLadrunoDualRec.preZ, mDGamma, mLadrunoDualRec);\n"
                        "    if (!KGlue::cppmTangent(mLadrunoDualRec, D)) {")],
        ["a read after the commit is eager's (the record survives the commit)"]),
    # a cache that outlives the update it belongs to
    "stale_cache_after_a_new_integrate": ("mat", [
        ("    mLadrunoDualValid = false;\n    // Another path produced the state",
         "    // Another path produced the state"),
        ("    if (kind == 0)\n        return;", "    if (kind == 0 || mLadrunoDualValid)\n        return;")],
        ["a read after a new update is eager's (no stale cache)"]),
    # the read does not compute the owed dual
    "read_skips_the_replay": ("mat", [
        ("    const int kind = mLadrunoDualPending;\n", "    const int kind = 0;\n")],
        ["Newton pattern: lazy and adaptive hand out eager's bits at every read"]),
    # the adaptive guess ignores reads (cost only: caught by the census)
    "adaptive_ignores_the_read": ("mat", [
        ("    mLadrunoDualReadSinceUpdate = true;\n    mLadrunoDualReadThisStep = true;\n",
         "    mLadrunoDualReadThisStep = true;\n")],
        ["after a read the adaptive update runs eagerly"]),
    "no_carry_at_commit": ("mat", [
        ("    if (mLadrunoDualReadThisStep)\n        mLadrunoDualReadSinceUpdate = true;\n", "")],
        ["a read before the commit makes the update after it eager (the carry)"]),
    # the 3D wrapper's getTangent bypasses the gate
    "getTangent_without_the_gate": ("w3d", [
        ("\tif (mLadrunoDualTangent != 0)                             // Ladruno WP-279: compute an owed dual tangent\n"
         "\t\tthis->ladrunoDualEnsure();\n", "")],
        ["Newton pattern: lazy and adaptive hand out eager's bits at every read"]),
}
CASES = ["scheme1_3d", "scheme1_ps", "scheme2_3d", "scheme2_ps"]


def _source(target):
    with open(_TARGETS[target], encoding="utf-8", newline="") as fh:
        return fh.read().replace("\r\n", "\n")


def _mutate(name):
    target, reps, _ = MUTANTS[name]
    s = _source(target)
    for old, new in reps:
        assert s.count(old) == 1, f"mutant {name}: its anchor is gone or ambiguous (found {s.count(old)}): {old!r}"
        s = s.replace(old, new)
    return s


@pytest.mark.parametrize("name", sorted(MUTANTS))
def test_mutant_anchors_are_in_the_source(name):
    assert _mutate(name) != _source(MUTANTS[name][0])


@pytest.fixture(scope="module")
def build(tmp_path_factory):
    import concurrent.futures
    b = w278._Build(tmp_path_factory.mktemp("wp279_lazy"))
    jobs = [(os.path.join(_SRC, f), os.path.basename(f)[:-4]) for f in w278._FILES]
    jobs.append((_CHECK, "check279"))
    jobs.append((_TARGETS["mat"], "LadrunoSANISAND"))
    with concurrent.futures.ThreadPoolExecutor(os.cpu_count() or 2) as ex:
        objs = list(ex.map(lambda j: b.obj(*j), jobs))
    b.objs = dict(zip([j[1] for j in jobs], objs))
    return b


def _link(build, replace=None):
    """Every object, with `replace` = {basename: object} swapped in."""
    objs = dict(build.objs)
    objs.update(replace or {})
    return list(objs.values())


def test_lazy_dual_on_the_real_classes(build):
    rc, ok, bad, out = build.run(_link(build), "real279")
    assert rc == 0 and not bad, "\n".join(bad) or out[-3000:]
    assert {ln.split("/")[0] for ln in ok} == set(CASES)
    assert len(ok) >= 4 * 30, len(ok)
    print(f"\n{len(ok)} checks passed")


@pytest.mark.parametrize("name", sorted(MUTANTS))
def test_break_the_gate(build, name):
    target = MUTANTS[name][0]
    src = os.path.join(build.td, f"mut279_{name}.cpp")
    with open(src, "w", encoding="utf-8") as fh:
        fh.write(_mutate(name))
    base = "LadrunoSANISAND" if target == "mat" else "LadrunoSANISAND3D"
    obj = build.obj(src, f"mut279_{name}")
    rc, _, bad, out = build.run(_link(build, {base: obj}), f"mut279_{name}")
    assert rc != 0 and bad, f"mutant {name} SURVIVED:\n{out[-2000:]}"
    for want in MUTANTS[name][2]:
        assert any(want in ln for ln in bad), (name, want, bad)
