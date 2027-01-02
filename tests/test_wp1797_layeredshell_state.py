"""WP-1797: LayeredShell keeps one state. What test_section_contract.py does not ask of it, or cannot:

  * a parameter behind the crack gives the same bits as a section that keeps no answers, reaches nothing else, and a name
    that no layer knows is still refused;
  * the initial tangent is the one of the virgin layers, also for laws that can only give the current one, and it goes with
    the section into a copy and into a record;
  * a strain that is not finite is refused once, and leaves nothing; a shell that made it from a missing initial tangent goes on;
  * a database of a build before this one means what it meant, and a record of an unknown kind is refused;
  * all of it together gives the same bits on 1 and on 8 threads.

The oracle is equality of bits, but where a number says otherwise. Units kN and m.
"""
import hashlib
import math
import struct

import numpy as np
import pytest

import test_section_contract as C
from _testbed import ops
from _testbed.subprocess_run import run_python_script

pytestmark = [pytest.mark.zone_a]
REFUSED = -33086                                            # LADRUNO_MATERIAL_REFUSED
DECLARED = "elastic", "one-asd", "asd", "asd-pf", "native", "owner", "rc", "hysteretic"      # laws that promise stored answers
SILENT = "ortho", "ladj2", "j2", "uneven", "refuses-commit"                                         # and those that do not


@pytest.fixture(autouse=True)
def _leave_nothing():
    yield
    ops.wipe()


def silent(layers):
    """One layer more, without thickness, of a law that promises nothing: the section asks every time, and no bit moves."""
    ops.nDMaterial("ElasticIsotropic", 98, C.E1, C.NU)
    ops.nDMaterial("PlateFiber", 99, 98)
    return [*layers, (99, 0.)]


def new(law, section="LayeredShell", **how): return C.Section(section, law, **how)
def stored(s): return ops.SectionTest("stored", s.raw.h) == 1
def bits(s): return [*s.raw.force(), *s.raw.tangent(), *s.raw.initial(), *s.raw.strain()]


def change(s, *words, value):
    q = s.raw.parameter(*words)
    assert q > 0
    ops.SectionTest("update", q, value)


# ---------------------------------------------------------------- rule A: answers are kept until the section is touched
def test_who_promises_stored_answers():
    for law in C.LAWS:
        answers = {stored(new(law, section)) for section in ("LayeredShell", "LadrunoShellModifier")}
        assert answers == {law not in SILENT}, law
    ops.section("ElasticMembranePlateSection", 50, C.E1, C.NU, C.T, 2.5)
    assert ops.SectionTest("stored", ops.SectionTest("new", 50)) == 1
    ops.section("PlateFiber", 51, 1, C.T)
    assert ops.SectionTest("stored", ops.SectionTest("new", 51)) == 0


@pytest.mark.parametrize("law", ["elastic", "one-asd", "asd", "asd-pf", "asd-dead"])
def test_a_parameter_behind_the_crack(law):
    """Read, changed, and read again before a new strain comes: as the section that asks its layers every time. The answers
    are kept after it too: before, one parameter switched that off for good."""
    p = C.path(1)

    def run(keeps, value=1.2 * C.E1, before=6):             # one at a time: a new model forgets the sections of the last one
        s = new(law, **({} if keeps else {"layup": silent}))
        assert stored(s) == keeps
        virgin = s.raw.initial()
        for e in p[:before]:
            s.step(e)
        if value:
            change(s, "E", value=value)
        assert stored(s) == keeps
        out, k0 = [bits(s)], s.raw.initial()
        for e in p[6:9]:
            s.step(e)
            out.append(bits(s))
        assert (s.raw.initial() == k0).all()
        return [x[:72] + x[136:] for x in out], virgin, k0

    got, virgin, k0 = run(True)
    want, _, kept = run(False)
    assert got == want
    untouched = run(True, None)[0]
    assert got[3] != untouched[3] and (law != "elastic" or got[0] != untouched[0])      # the ASD laws feel it at the next strain
    # the initial tangent is made again only if all promise: then it is the one of a new section with the new value
    assert (k0 == run(True, before=0)[2]).all() and abs(k0 - virgin).max() > .1 * abs(virgin).max()
    assert (kept == virgin).all()


@pytest.mark.parametrize("law", ["elastic", "asd"])
def test_a_parameter_of_another_object(law):
    """The section beside it, of the same tag and the same materials, does not feel it, before the crack or behind it."""
    for steps in (1, 8):
        s = new(law)
        other = s.twin()
        for x in s, other:
            x.walk(C.path(1)[:steps])
        before = bits(s)
        change(other, "E", value=2 * C.E1)
        assert bits(s) == before and stored(s)
        got = []
        for e in C.path(1)[steps:]:
            s.step(e)
            got.append(bits(s))
        alone = new(law)
        alone.walk(C.path(1)[:steps])
        for e, x in zip(C.path(1)[steps:], got):
            alone.step(e)
            assert x == bits(alone)


def test_a_name_that_no_layer_knows(capfd):
    """The section stands in the Parameter only behind a layer that took it: or a typing error would pass in silence. The
    return code does not tell: a Parallel bar answers 0 for any name."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.nDMaterial("ElasticIsotropic", 1, C.E1, C.NU)
    ops.nDMaterial("PlateFiber", 2, 1)
    ops.uniaxialMaterial("Elastic", 3, C.ES)
    ops.uniaxialMaterial("Parallel", 4, 3, 3)
    ops.nDMaterial("PlateRebar", 5, 4, 0.)
    ops.section("LayeredShell", 10, 3, 2, .1, 5, .001, 2, .1)
    C.shell()
    capfd.readouterr()
    ops.parameter(1, "element", 1, "nosuch")
    assert "no objects were able to identify parameter" in capfd.readouterr().err
    ops.parameter(2, "element", 1, "E")
    assert "no objects" not in capfd.readouterr().err


def test_layers_that_are_asked_without_their_adapter():
    """Concrete in PlateFromPlaneStress and bars at 0 and 90 degrees are summed by a shorter way, the initial tangent goes the
    long one. With elastic layers both are the same matrix, to the bit. And the force is that matrix times the strain."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.nDMaterial("ElasticIsotropic", 1, C.E1, C.NU)
    ops.nDMaterial("PlateFromPlaneStress", 2, 1, 1.1e7)
    ops.uniaxialMaterial("Elastic", 3, C.ES)
    for tag, angle in C.ANGLE.items():
        ops.nDMaterial("PlateRebar", tag, 3, angle)
    layers = [(2, .03), (4, .001), (2, .05), (6, .0015), (2, .07), (5, .0008), (2, .0467)]
    h = C.Raw.new(C.layered(layers))
    K0 = h.initial()
    assert np.count_nonzero(K0) > 30
    assert K0[54] == pytest.approx(1.1e7 * sum(t for m, t in layers if m == 2), rel=1e-12)
    for e in np.diag([1e-4, 2e-4, 3e-4, 1e-3, 2e-3, 3e-3, 4e-4, 5e-4]):
        h.set(e)
        assert (h.tangent() == K0).all()
        assert h.force() == pytest.approx(K0.reshape(8, 8) @ e, rel=1e-12, abs=1e-16 * K0[0])


# ---------------------------------------------------------------- rule B: one initial tangent
def sj2():
    ops.nDMaterial("PlaneStressSimplifiedJ2", 1, 1.2e7, 1.6e7, 3e3, 0., 1e5)
    ops.nDMaterial("PlateFromPlaneStress", 2, 1, 1e7)


def tdp():
    ops.nDMaterial("TruncatedDP", 1, 3, 2.4, 1.2e7, 1.6e7, .1, 3e3, 1e3, 0.)
    ops.nDMaterial("PlateFiber", 2, 1)


CURRENT = {"PlaneStressSimplifiedJ2": sj2, "TruncatedDP": tdp}       # their getInitialTangent is the current one; 0 or nan before the first strain


@pytest.mark.parametrize("section", ["LayeredShell", "LadrunoShellModifier"])
@pytest.mark.parametrize("law", CURRENT)
def test_the_initial_tangent_of_a_law_that_has_none(law, section):
    """E / (1 - nu2) t at the first strain and for good: behind the yield, in a copy, in a record."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    CURRENT[law]()
    h = C.Raw.new(C.SECTIONS[section][0]([(2, .05)] * 4, 1., 10))
    untouched = h.copy()
    unstrained = h.save()
    h.set([1e-4, 0, 0, 0, 0, 0, 0, 0])
    k0 = h.initial()
    assert k0[0] == pytest.approx(28.8e6 / (1 - .2 ** 2) * .2, rel=1e-6)
    for k in range(1, 6):
        h.set([1e-3 * k, 2e-4 * k, 5e-4 * k, 2e-3 * k, 0, 0, 0, 0])
        h.commit()
    assert abs(h.tangent() - k0).max() > .3 * k0[0]                          # far behind the yield
    assert (h.initial() == k0).all()
    c = h.copy()
    assert (c.initial() == k0).all()
    c.set([2e-3] * 8)
    assert (c.initial() == k0).all()
    other = untouched.copy()                                                  # refused, and the layers have had a strain of 0 all the same
    assert other.set(np.full(8, math.nan)) == REFUSED and (other.initial() == k0).all()
    assert other.tangent() == pytest.approx(k0, rel=1e-9, abs=1e-9 * k0[0]) and not other.force().any()
    untouched.set([2e-3] * 8)                                                 # a copy from before the first strain makes its own
    assert (untouched.initial() == k0).all()
    if law == "PlaneStressSimplifiedJ2":                                      # TruncatedDP cannot be sent
        r = h.save()
        n = h.restore(r, False)
        assert (n.initial() == k0).all() and (h.restore(r, True).initial() == k0).all()
        assert (h.restore(unstrained, False).initial() == k0).all()


def test_a_copy_has_the_initial_tangent_of_its_own_layers():
    """A copy makes its thicknesses anew, and they can differ in the last bit. The shells work on copies: an initial tangent of
    the original moves ordinary walls by round-off. With elastic layers it is the tangent at a strain of 0, to the bit."""
    lost = 0
    for n in range(3, 9):
        for t in .15, .2, .25, .3, .4:
            ops.wipe()
            ops.model("basic", "-ndm", 3, "-ndf", 6)
            ops.nDMaterial("ElasticIsotropic", 1, C.E1, C.NU)
            ops.nDMaterial("PlateFromPlaneStress", 2, 1, 1.1e7)
            ops.uniaxialMaterial("Elastic", 3, C.ES)
            ops.nDMaterial("PlateRebar", 4, 3, 0.)
            layers = [.03, 4e-4, *[(t - .06) / n] * n, 4e-4, .03]
            h = sum(layers)
            lost += any(.5 * (2 * x / h) * h != x for x in layers)
            new_one = C.Raw.new(C.layered([(4 if x == 4e-4 else 2, x) for x in layers]))
            for s in new_one, new_one.copy(), new_one.copy().copy():
                k0 = s.initial()
                s.set([0.] * 8)
                assert (s.tangent() == k0).all(), (n, t)
    assert lost > 5                                                            # else the layouts above ask nothing


@pytest.mark.parametrize("sequence", ["load", "displacement", "transient"])
@pytest.mark.parametrize("law", ["cap", "tdp"])
def test_a_triangle_that_reads_nan_before_the_first_strain(law, sequence):
    """The initial tangent of CapPlasticity and TruncatedDP is nan until a strain came, and ASDShellT3 makes its first strain from
    it: nan. That one is refused, and the section answers for the strain before it, or the shell never makes a step: a load step
    asks for the tangent before it gives a second strain. So far below their limits both laws are elastic."""
    def run(law):
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        if law == "cap":
            ops.nDMaterial("CapPlasticity", 1, 3, 2.4, 1.2e7, 1.6e7, 2e4, 4e-7, .11, 1e4, 4.43, 1.1e5, 4.6e-7, .42, 3e3)
        elif law == "tdp":
            ops.nDMaterial("TruncatedDP", 1, 3, 2.4, 1.2e7, 1.6e7, .1, 3e3, 1e3, 0.)
        else:
            ops.nDMaterial("ElasticIsotropic", 1, 2.88e7, .2, 2.4)
        ops.nDMaterial("PlateFiber", 2, 1)
        C.layered([(2, .05)] * 4)
        s = C.Raw.new(10)
        assert np.isnan(s.initial()).any() == (law != "elastic")
        if law != "elastic":
            assert s.set(np.full(8, math.nan)) == REFUSED
            assert np.isfinite(s.initial()).all() and not s.strain().any() and not s.force().any()
            assert s.tangent() == pytest.approx(s.initial(), abs=1e-9 * s.initial()[0])
            assert s.set(np.full(8, math.nan)) == REFUSED and np.isnan(s.force()).all()       # a second one cannot come from there
        for i, (x, z) in enumerate(((0, 0), (1, 0), (1, 1), (0, 1))):
            ops.node(i + 1, float(x), 0., float(z))
            ops.fix(i + 1, *[int(i < 2)] * 6)
        for e, nodes in enumerate(((1, 2, 3), (1, 3, 4))):
            ops.element("ASDShellT3", e + 1, *nodes, 10)
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        for n in 3, 4:
            if sequence == "displacement":
                ops.sp(n, 1, 1e-6)
            else:
                ops.load(n, 10., 2., 0., 0., 0., 0.)
        ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("FullGeneral")
        ops.test("NormDispIncr", 1e-10, 20); ops.algorithm("Newton")
        if sequence == "transient":
            for n in 3, 4:
                ops.mass(n, 1., 1., 1., .1, .1, .1)
            ops.integrator("Newmark", .5, .25); ops.analysis("Transient")
            assert ops.analyze(2, .01) == 0
        else:
            ops.integrator("LoadControl", .5); ops.analysis("Static")
            assert ops.analyze(2) == 0
        return [*ops.nodeDisp(3), *ops.nodeDisp(4)]
    assert run(law) == pytest.approx(run("elastic"), rel=1e-7, abs=1e-13)


@pytest.mark.parametrize("law", ["elastic", "asd"])
def test_the_initial_tangent_of_a_changed_law_goes_along(law):
    """Changed behind the crack, then copied and saved: the copy and the restored one have the new one. And a live section
    that was changed after the save gets the old one back."""
    s = new(law)
    first = s.raw.initial()
    s.walk(C.path(1)[:6])
    old = s.save()
    change(s, "E", value=1.3 * C.E1)
    k0 = s.raw.initial()
    assert k0[0] == pytest.approx(1.3 * first[0], rel=.05)
    assert (s.copy().raw.initial() == k0).all()
    assert (s.restore(s.save(), False).raw.initial() == k0).all()
    assert (s.restore(old, False).raw.initial() == first).all()
    assert (s.restore(old, True).raw.initial() == first).all()


ONE_MESSAGE = """
import sys; sys.path[:0] = %r
import opensees as ops, test_section_contract as C
for law in ("ladj2", "uneven"):
    s = C.Section("LayeredShell", law)
    k0 = s.raw.initial()
    for _ in range(3):
        ops.SectionTest("update", s.raw.parameter(%r), 2e7)
    print("KEPT", (s.raw.initial() == k0).all())
"""


@pytest.mark.parametrize("name,times", [("K", 1)])
def test_an_initial_tangent_that_stays_says_so_once(name, times):
    """Layers that do not promise stored answers: K0 stays the one of the old value, and one line names the layer."""
    import os
    import sys
    code, out = run_python_script(ONE_MESSAGE % ([os.path.dirname(os.path.abspath(ops.__file__)), *sys.path], name))
    assert code == 0, out
    assert out.count("KEPT True") == 2, out
    assert out.count("does not promise a constant one") == times and "LadrunoJ2" in out, out


# ---------------------------------------------------------------- rules C and D: the strain that is shown, and the one that is refused
@pytest.mark.parametrize("law", DECLARED)
@pytest.mark.parametrize("section", ["LayeredShell", "LadrunoShellModifier"])
def test_a_strain_that_is_not_finite(law, section):
    """Refused in any component, with one code, before a layer sees it: the steps after the revert have the bits of a
    section that never heard of it. Nothing can be committed on it, and the force is no number: some shells do not look at the code."""
    p = C.path(1)
    a = new(law, section)
    b = a.twin()
    a.walk(p[:6]), b.walk(p[:6])
    for k in range(8):
        for x in math.nan, math.inf, -math.inf:
            assert a.set(np.where(np.arange(8) == k, x, p[6])) == REFUSED
            assert np.isnan(a.force()).all()
            assert a.raw.commit() == REFUSED
    a.revert(), b.revert()
    assert np.isfinite(a.force()).all() and bits(a)[:136] == bits(b)[:136]
    for e in p[6:]:
        a.step(e), b.step(e)
        assert bits(a) == bits(b)


def test_several_refusals_are_one():
    """The elements look for the code itself: the sum of two would pass for the code of some other failure, or for none."""
    s = new("refuses")                                                        # all four layers refuse
    assert s.set(C.path(1)[3]) == REFUSED
    s = new("refuses", layup=lambda layers: [(20, t) if k % 2 else (m, t) for k, (m, t) in enumerate(layers)])
    assert s.set(C.path(1)[3]) == REFUSED


@pytest.mark.parametrize("law", ["elastic", "ladj2", "rc", "native"])
def test_shown_and_answered_after_a_revert_belong_together(law):
    """The force that is read at once is the one of the strain that is shown, also if nothing is read, and a revert twice is one."""
    p = C.path(2)
    s = new(law)
    t = s.twin()
    for x in s, t:
        x.walk(p[:6])
        x.set(3 * p[6])
        x.revert()
    t.revert()
    assert s.raw.strain() == pytest.approx(p[5], abs=0)
    assert bits(s) == bits(t)
    t.held(p[5])
    assert bits(s) == bits(t)
    s.start()
    assert not s.raw.strain().any() and not s.raw.force().any()


@pytest.mark.parametrize("law", ["ladj2", "uneven", "native", "rc"])
def test_the_tangent_may_be_asked_first(law):
    """After a revert, a start and a restore: the same one as behind the force. A step begins with the tangent."""
    p = C.path(2)
    virgin = new(law)
    s, t = virgin.twin(), virgin.twin()
    for x in s, t:
        x.walk(p[:6])
        x.set(3 * p[6])
    rec = s.save()

    def same(what):
        t.raw.force()
        assert (s.raw.tangent() == t.raw.tangent()).all(), what
        assert (s.raw.force() == t.raw.force()).all(), what
    s.revert(), t.revert()
    same("revert")
    for live in False, True:
        s, t = virgin.restore(rec, False), t.restore(rec, live)
        same("restore")
    s.start(), t.start()
    same("start")
    if law != "native":                                                       # IMPL-EX looks ahead: its first tangent is another question
        virgin.held(np.zeros(8))
        assert s.raw.tangent() == pytest.approx(virgin.raw.tangent(), rel=1e-12)


def test_a_commit_that_is_refused_leaves_the_strain_before_it():
    """By a caller that does not look at the code of the strain: the law refuses one of these strains, and the commit on it."""
    s = new("refuses-commit")
    last = np.zeros(8)
    for e in C.path(1):
        s.set(e)
        if s.raw.commit() == REFUSED:
            s.revert()
            assert (s.raw.strain() == last).all() and last.any()
            return
        last = e
    pytest.fail("no commit was refused")


@pytest.mark.parametrize("law", ["elastic", "ladj2", "native"])
def test_a_copy_of_a_used_section_shows_its_strain(law):
    """The trial strain, and after a revert the committed one; with a law whose copy keeps its state the force too."""
    p = C.path(1)
    s = new(law)
    s.walk(p[:6])
    s.set(p[6])
    c = s.copy()
    assert (c.raw.strain() == s.raw.strain()).all() and (c.raw.strain() == p[6]).all()
    if law == "elastic":
        assert bits(c) == bits(s)
    c.revert()
    assert (c.raw.strain() == p[5]).all()


@pytest.mark.parametrize("law", ["elastic", "ladj2", "native"])
def test_a_record_made_in_a_trial(law):
    """It holds the committed strain. Restored into a section that has just refused a strain, it ends the refusal."""
    p = C.path(1)
    s = new(law)
    t = s.twin()
    s.walk(p[:6]), t.walk(p[:6])
    s.set(p[6])
    rec, want = s.save(), t.restore(t.save(), False)
    n = s.restore(rec, False)
    assert (n.raw.strain() == p[5]).all() and bits(n) == bits(want)
    assert s.set(np.full(8, math.nan)) == REFUSED
    s = s.restore(rec, True)
    assert (s.raw.strain() == p[5]).all() and np.isfinite(s.raw.force()).all()
    assert s.raw.commit() == 0


@pytest.mark.parametrize("law", ["native", "one-asd", "j2", "asd"])
def test_a_restored_section_asks_its_layers_about_threads(law):
    """Else it runs on one thread, in silence. SectionTest makes the restored one from nothing, as a database does."""
    s = new(law)
    may = ops.SectionTest("threads", s.raw.h)
    assert may == (law in ("native", "one-asd"))
    for live in False, True:
        s = new(law)
        r = s.restore(s.save(), live)
        assert ops.SectionTest("threads", r.raw.h) == may and stored(r) == stored(s)


# ---------------------------------------------------------------- the record
def patched(name, commit, tag, kind):
    """The third number of the record of section `tag`, which was never set before WP-1797, so 0."""
    path = "%s.IDs.3.%d" % (name, commit)
    with open(path, "rb") as f:
        raw = f.read()
    n, rest = struct.unpack("i", raw[:4])[0], list(struct.unpack("%di" % (len(raw[4:]) // 4), raw[4:]))
    hits = [k for k in range(0, len(rest), 4) if rest[k + 1] == tag and rest[k + 3] in (1, 2)]
    assert len(hits) == 4, (n, rest[:12])                                     # the four Gauss points
    if kind is None:
        return {rest[k + 3] for k in hits}
    for k in hits:
        rest[k + 3] = kind
    with open(path, "wb") as f:
        f.write(raw[:4] + struct.pack("%di" % len(rest), *rest))


def shell_answers():
    out = []
    for e in ops.getEleTags():
        out += ops.eleResponse(e, "forces")
        for g in "1234":
            out += ops.eleResponse(e, "material", g, "forces")
    return [*out, *ops.nodeDisp(2), *ops.nodeDisp(3)]


@pytest.mark.parametrize("law", ["native", "ladj2", "elastic"])
def test_a_database_of_a_build_before_this_one(law, tmp_path):
    """Kind 0 is read as it was: without a strain, and with the initial tangent that the layers give now. The run goes on with
    the same bits. An unknown kind is refused, with its name."""
    def saved(name):
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        C.layered(C.LAWS[law][0](1.))
        C.shell(3e-4)
        ops.database("File", name)
        for _ in range(5):
            assert ops.analyze(1) == 0
        ops.save(1)
        strain = ops.eleResponse(1, "material", "1", "deformations")
        ops.wipe()
        return strain

    def back(name):
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.database("File", name)
        ops.restore(1)

    def on():
        ops.integrator("LoadControl", .1)
        ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("FullGeneral")
        ops.test("NormDispIncr", 1e-10, 50); ops.algorithm("Newton"); ops.analysis("Static")
        out = []
        for _ in range(3):
            assert ops.analyze(1) == 0
            out += shell_answers()
        return out

    now, old, later = (str(tmp_path / x) for x in ("now", "old", "later"))
    strain = saved(now)
    assert max(map(abs, strain)) > 1e-5
    back(now)
    want = on()
    saved(old)
    patched(old, 1, 10, 0)
    back(old)
    assert on() == want
    saved(later)
    patched(later, 1, 10, 7)
    code, out = run_python_script(
        "import sys; sys.path[:0] = [%r]\nimport opensees as ops\nops.model('basic', '-ndm', 3, '-ndf', 6)\nops.database('File', %r)\n"
        "try: print('CODE', ops.restore(1))\nexcept Exception as x: print('REFUSED', x)\n" % (__import__("os").path.dirname(ops.__file__), later))
    assert "the record of section 10 is of a kind (7) that this build does not know" in out, out


def one_mitc4(law):
    """Four steps of one shell that gives its sections a strain only when it is asked for forces."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    C.layered(C.LAWS[law][0](1.))
    for i, (x, z) in enumerate(((0, 0), (1, 0), (1, 1), (0, 1))):
        ops.node(i + 1, float(x), 0., float(z))
        ops.fix(i + 1, *[int(i < 2)] * 6)
    ops.element("ShellMITC4", 1, 1, 2, 3, 4, 10)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.sp(3, 1, 4e-4)
    ops.sp(4, 1, 3e-4)
    ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("FullGeneral")
    ops.test("FixedNumIter", 8); ops.algorithm("Newton"); ops.integrator("LoadControl", .25); ops.analysis("Static")
    assert ops.analyze(4) == 0


def test_an_owed_strain_leaves_the_time_step_alone(tmp_path):
    """After a restore the section gives its layers the old strain again, with a time step of 0. The time step of the
    process must come back: an IMPL-EX law outside reads it."""
    def outside(read):
        one_mitc4("native")
        ops.database("File", str(tmp_path / str(read)))
        ops.save(1)
        ops.restore(1)
        ops.nDMaterial("ASDConcrete3D", 7, C.E1, C.NU, "-Ce", *C.BE, "-Cs", *C.BS, "-Cd", *C.BD, "-Te", *C.TAIL[0], "-Ts", *C.TAIL[1], "-Td", *C.TAIL[2], "-implex")
        out = []
        for k in range(4):
            if read and k == 2:
                assert max(map(abs, ops.eleResponse(1, "material", "1", "forces"))) > 1.
            ops.NDTest("SetStrain", 7, 1e-4 * (k + 1), 0., 0., 0., 0., 0.)
            out += ops.NDTest("GetStress", 7)
            ops.NDTest("CommitState", 7)
        return out
    assert outside(True) == outside(False)


def test_what_a_restored_section_shows_and_answers_at_once(tmp_path):
    """ShellMITC4 gives a strain only when it is asked for forces, so here the section answers alone. It shows the strain that
    was saved; of an older record it knows none, shows 0 as before, and the stress is the one that came back in the layers."""
    def read(): return [[v for g in "1234" for v in ops.eleResponse(1, "material", g, what)] for what in ("deformations", "forces")]

    def saved(name):
        one_mitc4("one-asd")
        ops.database("File", name)
        ops.save(1)
        return read()

    def back(name):
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.database("File", name)
        ops.restore(1)
        return read()

    now, old = str(tmp_path / "now"), str(tmp_path / "old")
    strain, force = saved(now)
    assert max(map(abs, strain)) > 1e-4
    assert back(now)[0] == strain
    saved(old)
    patched(old, 1, 10, 0)
    assert back(old) == [[0.] * 32, force]
    one_mitc4("one-asd")                                                      # and into the live model that it was saved from
    live = str(tmp_path / "live")
    ops.database("File", live)
    ops.save(1)
    patched(live, 1, 10, 0)
    ops.restore(1)                                                            # by the same channel, or the domain would make new elements
    assert read() == [[0.] * 32, force]


@pytest.mark.parametrize("law", ["one-asd", "ladj2", "native", "rc"])
def test_an_old_record_has_no_strain_to_go_back_to(law, tmp_path):
    """The 0 that is shown is not the strain: a refused step before the first commit must not give it to the cracked layers. And
    who saves such a section again saves that it is not known."""
    def read(what="forces"): return np.array([v for g in "1234" for v in ops.eleResponse(1, "material", g, what)])

    def refused_step():
        ops.wipeAnalysis()
        ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("FullGeneral")
        ops.test("NormDispIncr", 1e-30, 2, 0); ops.algorithm("Newton"); ops.integrator("LoadControl", .05); ops.analysis("Static", "-noWarnings")
        assert ops.analyze(1) != 0
        return read()

    def back(tag):
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.database("File", name)
        ops.restore(tag)
        return read()

    name = str(tmp_path / "old")
    one_mitc4(law)
    force = read()
    ops.database("File", name)
    ops.save(1)
    ops.wipe()
    patched(name, 1, 10, 0)
    first = back(1)
    assert abs(refused_step() - force).max() < .1 * abs(force).max() and not read("deformations").any()
    back(1)
    ops.save(2)
    ops.reset()                                                               # at the start the strain is 0, and that is known
    ops.save(3)
    assert (back(2) == first).all() and not read("deformations").any()
    assert patched(name, 2, 10, None) == {2} and patched(name, 3, 10, None) == {1}
    assert abs(refused_step() - force).max() < .1 * abs(force).max()
    ops.integrator("LoadControl", .05); ops.test("FixedNumIter", 6)           # after a step it knows its strain again
    assert ops.analyze(1) == 0
    strain = read("deformations")
    refused_step()
    assert (read("deformations") == strain).all() and strain.any()


# ---------------------------------------------------------------- everything at once, on threads
def test_one_and_eight_threads(tmp_path):
    """Push, a refused step that is read at once, a parameter on half of the shells, a restore into the live and into a new
    model: the same bits on 1 and on 8 threads."""
    n = 6

    def analysis(du=2e-4, test=("FixedNumIter", 6)):       # six iterations and on: what this law does at a crack plane is not asked here
        ops.wipeAnalysis()
        ops.constraints("Plain"); ops.numberer("RCM"); ops.system("UmfPack"); ops.test(*test)
        ops.algorithm("Newton"); ops.integrator("DisplacementControl", top[0], 1, du); ops.analysis("Static", "-noWarnings")

    def run(threads):
        nonlocal top
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        C.layered(C.LAWS["native"][0](1.))
        for k in range(n + 1):
            for i in range(n + 1):
                ops.node(1 + i + k * (n + 1), 2. * i / n, 0., 2. * k / n)
        for i in range(n + 1):
            ops.fix(1 + i, 1, 1, 1, 1, 1, 1)
        for k in range(n):
            for i in range(n):
                a = 1 + i + k * (n + 1)
                ops.element("ASDShellQ4", 1 + i + n * k, a, a + 1, a + n + 2, a + n + 1, 10, "-noeas", "-drillingNL")
        top = [n * (n + 1) + 1 + i for i in range(n + 1)]
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        for t in top:
            ops.load(t, 1., 0., 0., 0., 0., 0.)
        ops.ladrunoThreads(threads)
        h, codes = hashlib.sha256(), []

        def read():
            x = [v for t in ops.getNodeTags() for v in ops.nodeDisp(t)]
            for e in ops.getEleTags():
                x += ops.eleResponse(e, "forces")
                x += ops.eleResponse(e, "material", "2", "forces") + ops.eleResponse(e, "material", "2", "deformations")
            h.update(struct.pack("%dd" % len(x), *x))

        def push(steps, **how):
            analysis(**how)
            for _ in range(steps):
                codes.append(ops.analyze(1))
                read()

        name = str(tmp_path / ("db%d" % threads))
        ops.database("File", name)
        push(5)
        push(1, du=3e-3, test=("NormDispIncr", 1e-30, 2, 0))
        ops.parameter(1, "element", 1, "E")
        for e in range(2, n * n // 2):
            ops.addToParameter(1, "element", e, "E")
        ops.updateParameter(1, 1.5 * C.E1)
        read()
        push(3)
        ops.save(1)
        push(2)
        ops.restore(1)
        read()
        push(2)
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.database("File", name)
        ops.restore(1)
        read()
        push(2)
        return h.hexdigest(), codes

    top = []
    try:
        one, codes = run(1)
        eight, again = run(8)
    finally:
        ops.ladrunoThreads(1)
    assert [c != 0 for c in codes] == [k == 5 for k in range(15)], codes
    assert eight == one and again == codes
