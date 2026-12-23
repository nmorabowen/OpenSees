"""WP-300: FiberSection2d and FiberSection2dThermal rebuild s and ks on a revert.

revertToLastCommit() and revertToStart() of both classes assigned each fibre's force to the
stress resultant inside the fibre loop (``sData[0] = fs0;``) instead of summing it, so after a
revert getStressResultant() returned the last fibre's force only. No caller in the tree saw it:
Domain::revertToLastCommit() ends in update(), and ForceBeamColumn2d/3d call
setTrialSectionDeformation() right after the revert. A script cannot reach the window, so the
gate is a g++ program on the real classes: tests/fibersection2d_revert_check.cpp reverts and
reads s and ks with no setTrial in between, against a hand sum over the fibres.

BREAK THE GATE: each mutant puts the pre-WP-300 assignment back into one revert of one class,
and the program must then fail on the check named for it. A mutant is an exact text
replacement whose anchor must still be in the source, so a refactor cannot turn it into a no-op.
"""
import concurrent.futures
import os
import shutil
import subprocess

import pytest

from _cxx import cxx_runtime_flags  # WP-199: static GCC runtime on Windows

pytestmark = [pytest.mark.zone_a]

_HERE = os.path.dirname(os.path.abspath(__file__))
_SRC = os.path.join(os.path.dirname(_HERE), "SRC")
_CHECK = os.path.join(_HERE, "fibersection2d_revert_check.cpp")
_SECTIONS = {
    "FiberSection2d": "material/section/FiberSection2d.cpp",
    "FiberSection2dThermal": "material/section/FiberSection2dThermal.cpp",
}
_FILES = ["material/section/SectionForceDeformation.cpp", "material/section/fiber/Fiber.cpp",
          "material/section/fiber/UniaxialFiber2d.cpp", "material/uniaxial/UniaxialMaterial.cpp",
          "material/Material.cpp", "matrix/Vector.cpp", "matrix/Matrix.cpp", "matrix/ID.cpp",
          "tagged/TaggedObject.cpp", "tagged/storage/MapOfTaggedObjects.cpp",
          "tagged/storage/MapOfTaggedObjectsIter.cpp", "actor/actor/MovableObject.cpp",
          "actor/channel/Channel.cpp", "element/Information.cpp", "recorder/response/Response.cpp",
          "recorder/response/MaterialResponse.cpp", "recorder/response/FiberResponse.cpp",
          "domain/component/Parameter.cpp", "handler/OPS_Stream.cpp", "handler/DummyStream.cpp",
          "handler/StandardStream.cpp"]

# the fixed sums, and the pre-WP-300 assignments a mutant puts back
_ANCHORS = [("sData[0] += fs0;", "sData[0] = fs0;"), ("sData[1] += fs0 * -y;", "sData[1] = fs0 * -y;")]
_REVERTS = {"last": ("revertToLastCommit", "revertToLastCommit rebuilds the committed resultant"),
            "start": ("revertToStart", "revertToStart rebuilds the start resultant")}
# name -> (section class, method, the check that must fail)
MUTANTS = {f"{cls}_{key}": (cls, meth, want)
           for cls in _SECTIONS for key, (meth, want) in _REVERTS.items()}


def _source(cls):
    with open(os.path.join(_SRC, _SECTIONS[cls]), encoding="utf-8", newline="") as fh:
        return fh.read().replace("\r\n", "\n")


def _body(src, cls, meth):
    """(start, end) of `cls::meth`'s body, up to the next top-level definition."""
    head = f"\n{cls}::{meth}("
    start = src.index(head)
    end = src.index("\n}\n", start)
    return start, end


def _mutate(name):
    cls, meth, _ = MUTANTS[name]
    src = _source(cls)
    start, end = _body(src, cls, meth)
    body = src[start:end]
    for new, old in _ANCHORS:
        assert body.count(new) == 1, f"mutant {name}: {new!r} is not once in {cls}::{meth}"
        body = body.replace(new, old)
    return src[:start] + body + src[end:]


@pytest.mark.parametrize("name", sorted(MUTANTS))
def test_mutant_anchors_are_in_the_source(name):
    cls = MUTANTS[name][0]
    assert _mutate(name) != _source(cls)


class _Build:
    def __init__(self, td):
        self.gpp = shutil.which("g++") or shutil.which("c++") or shutil.which("clang++")
        if self.gpp is None:
            pytest.skip("no C++ compiler available")
        self.td = str(td)
        inc = [a for d, _, fs in os.walk(_SRC) if any(f.endswith(".h") for f in fs)
               for a in ("-I", d)]
        rsp = os.path.join(self.td, "inc.rsp")     # a response file: the list exceeds a Windows command line
        with open(rsp, "w", encoding="utf-8") as fh:
            fh.write("\n".join('"%s"' % a.replace("\\", "/") if a != "-I" else a for a in inc))
        self.rsp = "@" + rsp

    def obj(self, src, name):
        out = os.path.join(self.td, name + ".o")
        cc = subprocess.run([self.gpp, "-O1", "-std=c++17", "-DOPS_PROFILE_DISABLE", "-w",
                             self.rsp, "-c", src, "-o", out],
                            stdin=subprocess.DEVNULL, capture_output=True, text=True)
        assert cc.returncode == 0, f"g++ failed on {src}:\n{cc.stderr[-4000:]}"
        return out

    def run(self, objs, name):
        exe = os.path.join(self.td, name + ".exe")
        ld = subprocess.run([self.gpp, *objs, "-o", exe, *cxx_runtime_flags()],
                            stdin=subprocess.DEVNULL, capture_output=True, text=True)
        assert ld.returncode == 0, f"link failed:\n{ld.stderr[-4000:]}"
        rr = subprocess.run([exe], stdin=subprocess.DEVNULL, capture_output=True, text=True,
                            timeout=120)
        ok = [ln[3:] for ln in rr.stdout.splitlines() if ln.startswith("ok ")]
        bad = [ln[5:] for ln in rr.stdout.splitlines() if ln.startswith("FAIL ")]
        return rr.returncode, ok, bad, rr.stdout + rr.stderr


@pytest.fixture(scope="module")
def build(tmp_path_factory):
    b = _Build(tmp_path_factory.mktemp("wp300_revert"))
    jobs = [(os.path.join(_SRC, f), os.path.basename(f)[:-4]) for f in _FILES]
    jobs.append((_CHECK, "check"))
    jobs += [(os.path.join(_SRC, f), cls) for cls, f in _SECTIONS.items()]
    with concurrent.futures.ThreadPoolExecutor(os.cpu_count() or 2) as ex:
        objs = list(ex.map(lambda j: b.obj(*j), jobs))
    n = len(_SECTIONS)
    b.common, b.sections = objs[:-n], dict(zip(_SECTIONS, objs[-n:]))
    return b


def test_revert_rebuilds_the_section_state(build):
    rc, ok, bad, out = build.run(build.common + list(build.sections.values()), "real")
    assert rc == 0 and not bad, "\n".join(bad) or out[-3000:]
    assert "WP-300 REVERT GATE: PASS" in out, out[-3000:]
    assert {ln.split("/")[0] for ln in ok} == set(_SECTIONS)
    assert len(ok) == 2 * 11, ok


@pytest.mark.parametrize("name", sorted(MUTANTS))
def test_break_the_gate(build, name):
    cls, _, want = MUTANTS[name]
    src = os.path.join(build.td, f"mut_{name}.cpp")
    with open(src, "w", encoding="utf-8") as fh:
        fh.write(_mutate(name))
    objs = build.common + [o for c, o in build.sections.items() if c != cls]
    objs.append(build.obj(src, f"mut_{name}"))
    rc, _, bad, out = build.run(objs, f"mut_{name}")
    assert rc != 0 and bad, f"mutant {name} SURVIVED:\n{out[-2000:]}"
    assert any(ln.startswith(f"{cls}/{want}") for ln in bad), (name, want, bad)
