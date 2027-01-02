"""WP-1575 -- a saved ASDConcrete3D or ASDConcrete1D comes back as the same material.

#1575  With -autoRegularization a point needs its law as it was given, before the softening
       was scaled to the element. It asked a table of the process for it, by material tag,
       and the table kept the first law it saw. So, if another concrete had the tag when a
       database was restored, `save` wrote the law of that one as the original: past the end
       of the record when it has more points (the process died), and silently a wrong one
       otherwise. The table also gave the law of the database to a concrete defined later,
       and that of a definition which had been refused to the corrected one.
#1414  The ratio fc/ft of ASDConcrete3D, which weighs its tensile strain measure, is not in
       the record. A restored point had 10.

Everything is compared with a run that is not saved, or with a model of that concrete alone. What is compared is the path
after the restore: a cracked point that is asked before the next step answers another stress than it had (#1603).
"""
import json
import struct
import subprocess
from pathlib import Path

import pytest
from _testbed import ops
from _testbed.subprocess_run import pinned_child

np = pytest.importorskip('numpy')

pytestmark = [pytest.mark.zone_a]

E = 30000.0
SIZE = 200.0                                 # of an element, mm
LCH = ('-autoRegularization', 100.0)         # the laws are given for another size
IMPLEX = ('-implex', *LCH)
STEPS = [1.0, 0.5, 1.0, 1.0]                 # cracks in the third
MORE = [1.0, 0.5, 1.5, -2.0, -1.0, 2.0, 2.0]


def _law(ft=3.0, fc=36.0, points=2):
    """`points` on the softening branch in tension. fc/ft is not 10 unless asked for."""
    s = [(i + 1) / points for i in range(points)]
    return ('-Te', 0.0, ft / E, *(ft / E + x * (2e-3 - ft / E) for x in s), '-Ts', 0.0, ft, *(ft * (1 - 0.9 * x) for x in s),
            '-Td', 0.0, 0.0, *(0.8 * x for x in s),
            '-Ce', 0.0, 0.5 * fc / E, 2 * fc / E, 1e-2, '-Cs', 0.0, 0.5 * fc, fc, 0.2 * fc, '-Cd', 0.0, 0.0, 0.0, 0.7)


CONCRETE = _law()                            # that of the database
OTHER = {'fewer points': _law(2.0, 25.0, 1), 'as many points': _law(2.0, 25.0, 2), 'more points': _law(2.0, 25.0, 400)}


class Brick:
    """ASDConcrete3D in a cube, stretched along x and pressed along y."""
    head, tail = 139, 42                     # numbers before and after the laws in its record

    @staticmethod
    def model():
        ops.model('basic', '-ndm', 3, '-ndf', 3)

    @staticmethod
    def concrete(tag, law, *options):
        ops.nDMaterial('ASDConcrete3D', tag, E, 0.2, *law, *options)

    @staticmethod
    def element(tag, material, size=SIZE, ux=0.02, uy=-0.02):
        corners = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
        n = [8 * tag + i for i in range(8)]
        for node, (x, y, z) in zip(n, corners):
            ops.node(node, tag * 1e3 + size * x, size * y, size * z)
            ops.fix(node, int(x == 0), int(y == 0), int(z == 0))
        ops.element('stdBrick', tag, *n, material)
        ops.timeSeries('Linear', tag)
        ops.pattern('Plain', tag, tag)
        for node, (x, y, z) in zip(n, corners):
            if x:
                ops.sp(node, 1, ux)
            if y:
                ops.sp(node, 2, uy)

    @staticmethod
    def state(tag):
        return [v for gp in range(1, 9) for v in ops.eleResponse(tag, 'material', gp, 'stress')]

    @staticmethod
    def damage(tag):
        return ops.eleResponse(tag, 'material', 1, 'damage')[0]

    @staticmethod
    def law(tag):
        return [list(ops.eleResponse(tag, 'material', 1, x)) for x in ('Te', 'Ts', 'Tq', 'Ce', 'Cs', 'Cq')]


class Truss:
    """ASDConcrete1D in a bar, stretched."""
    head, tail = 28, 0

    @staticmethod
    def model():
        ops.model('basic', '-ndm', 2, '-ndf', 2)

    @staticmethod
    def concrete(tag, law, *options):
        ops.uniaxialMaterial('ASDConcrete1D', tag, E, *law, *options)

    @staticmethod
    def element(tag, material, size=SIZE, ux=0.02):
        ops.node(2 * tag, 0.0, tag * 1e3)
        ops.node(2 * tag + 1, size, tag * 1e3)
        ops.fix(2 * tag, 1, 1)
        ops.fix(2 * tag + 1, 0, 1)
        ops.element('Truss', tag, 2 * tag, 2 * tag + 1, 1.0, material)
        ops.timeSeries('Linear', tag)
        ops.pattern('Plain', tag, tag)
        ops.sp(2 * tag + 1, 1, ux)

    @staticmethod
    def state(tag):
        return list(ops.eleResponse(tag, 'axialForce'))

    @staticmethod
    def damage(tag):
        return ops.eleResponse(tag, 'material', 'damage')[0]

    @staticmethod
    def law(tag):
        return [list(ops.eleResponse(tag, 'material', x)) for x in ('Te', 'Ts', 'Tq', 'Ce', 'Cs', 'Cq')]


KINDS = {'3D': Brick, '1D': Truss}
both = pytest.mark.parametrize('kind', KINDS.values(), ids=KINDS)


def _build(kind, laws, options=IMPLEX):
    """One element of each concrete; the tag of an element is that of its material."""
    ops.wipe()
    kind.model()
    for tag, law in laws.items():
        kind.concrete(tag, law, *options)
        kind.element(tag, tag)


def _analysis():
    ops.wipeAnalysis()
    ops.constraints('Transformation'); ops.numberer('Plain'); ops.system('FullGeneral')
    ops.test('NormDispIncr', 1e-11, 60, 0)
    ops.algorithm('Newton')
    ops.integrator('LoadControl', 1.0)
    ops.analysis('Static', '-noWarnings')


def _run(kind, steps):
    """Steps of these sizes. Returns the stresses of all elements after each."""
    _analysis()
    out = []
    for dt in steps:
        ops.integrator('LoadControl', dt)
        assert ops.analyze(1) == 0
        out.append([v for e in ops.getEleTags() for v in kind.state(e)])
    return np.array(out)


def _save(db):
    ops.database('File', str(db))
    ops.save(1)


def _restore(kind, db, present=(), options=IMPLEX):
    """Into an empty model that has the concretes `present`."""
    ops.wipe()
    kind.model()
    for tag, law in dict(present).items():
        kind.concrete(tag, law, *options)
    ops.database('File', str(db))
    ops.restore(1)


def _same(a, b):
    a, b = np.asarray(a), np.asarray(b)
    assert a.shape == b.shape
    gap = abs(a - b).max() / abs(a).max()
    assert gap < 1e-9                        # the restored model is assembled in another order


# --- the record ------------------------------------------------------------------

def _vectors(kind, db):
    """The Vector in the record of each material of a saved database: its file, its place there
    and its numbers. A file holds those of one length: an int, then an int and the numbers of
    each."""
    for f in sorted(Path(db).parent.glob(Path(db).name + '.VECs.*.1')):
        size, raw = int(f.name.split('.')[-2]), f.read_bytes()
        if size >= kind.head + 4 * 10:
            for at in range(8, len(raw), 4 + 8 * size):
                yield f, at, struct.unpack_from(f'{size}d', raw, at)


def _laws(kind, vector):
    """The hardening laws in it, one and its original in tension and the two in compression, and
    what follows them. A law: tag, type, number of points, 7 more, and 4 per point."""
    out, n = [], kind.head
    for _ in range(4):
        end = n + 10 + 4 * int(vector[n + 2])
        out.append(vector[n:end])
        n = end
    return out, vector[n:]


def _records(kind, db):
    return sorted(_laws(kind, v)[0] for _, _, v in _vectors(kind, db))


@both
def test_the_record_is_what_it_was(kind, tmp_path):
    """Its length and the place of the laws, with which a database of an older build is read
    (the length, in the name of its file, was the same before WP-1575)."""
    _build(kind, {7: CONCRETE})
    _run(kind, STEPS)
    _save(tmp_path / 'db')
    vectors = [v for _, _, v in _vectors(kind, tmp_path / 'db')]
    assert len(vectors) == (8 if kind is Brick else 1)
    law = kind.law(7)
    for v in vectors:
        (t, t0, c, c0), rest = _laws(kind, v)
        assert len(rest) == kind.tail
        assert t[:3] == t0[:3] == (7, 0, 4) and c[:3] == c0[:3] == (7, 1, 4)
        # strain and stress of each point: as the element has them, and as they were given
        assert (list(t[10::4]), list(t[11::4])) == (law[0], law[1])
        assert (list(c[10::4]), list(c[11::4])) == (law[3], law[4])
        assert t0[10::4] == pytest.approx(CONCRETE[1:5], rel=1e-9) and t0[11::4] == pytest.approx(CONCRETE[6:10], rel=1e-9)
        assert c0[10::4] == pytest.approx(CONCRETE[16:20], rel=1e-9) and c0[11::4] == pytest.approx(CONCRETE[21:25], rel=1e-9)
        assert t != t0 and c != c0


# --- #1575: over another concrete --------------------------------------------------

def _save_over(name, present, folder):
    """Saves, restores where other concretes have the tags, and saves again."""
    kind, folder = KINDS[name], Path(folder)
    _build(kind, {1: CONCRETE, 2: _law(4.0, 30.0, 2)})
    _run(kind, STEPS)
    _save(folder / 'a')
    out = {'alone': _run(kind, MORE).tolist()}
    _restore(kind, folder / 'a', present)
    _save(folder / 'b')
    out['restored'] = _run(kind, MORE).tolist()
    _restore(kind, folder / 'b')
    out['restored twice'] = _run(kind, MORE).tolist()
    out['laws'] = [_records(kind, folder / x) for x in 'ab']
    return json.dumps(out)


@pytest.mark.parametrize('other', [*OTHER, 'the two swapped'])
@pytest.mark.parametrize('name', KINDS)
def test_save_after_a_restore_over_another_concrete(name, other, tmp_path):
    """In a process of its own: it died in the second `save` when the other one has more points."""
    present = {1: _law(4.0, 30.0, 2), 2: CONCRETE} if 'swapped' in other else {1: OTHER[other]}
    script = f'import {Path(__file__).stem} as t; print("OUT", t._save_over({name!r}, {present!r}, {str(tmp_path)!r}))'
    argv, env = pinned_child(['-c', script])
    p = subprocess.run(argv, env=env, stdin=subprocess.DEVNULL, capture_output=True, text=True, encoding='utf-8',
                       errors='replace', timeout=120)
    assert p.returncode == 0, f'exit code {p.returncode}\n{p.stderr[-800:]}'
    out = json.loads(p.stdout.split('OUT ', 1)[1])
    first, again = out['laws']
    assert len(first) == (16 if name == '3D' else 2)
    assert again == first, 'the second database holds the law of the other concrete'
    _same(out['alone'], out['restored'])
    _same(out['alone'], out['restored twice'])


def _given(te, ts, ce, cs):
    """A law from its points; the damage grows from the third."""
    return ('-Te', *te, '-Ts', *ts, '-Td', 0.0, 0.0, 0.3, 0.8, '-Ce', *ce, '-Cs', *cs, '-Cd', 0.0, 0.0, 0.1, 0.7)


def _again(second=60.0, damage=0.0, peak=2e-3, third=(3e-3, 25.0)):
    """A law that hardens again in compression: its second peak, the damage and the strain at the first one, and the point after that."""
    return ('-Te', *T4, '-Ts', *SOFT_T, '-Td', 0.0, 0.0, 0.3, 0.8, '-Ce', 0.0, 5e-4, peak, third[0], 5e-3, 9e-3,
            '-Cs', 0.0, 15.0, 30.0, third[1], second, 3.0, '-Cd', 0.0, 0.0, damage, damage + 0.05, damage + 0.1, 0.9)


T4, C4 = (0.0, 1e-4, 4e-4, 2e-3), (0.0, 5e-4, 2e-3, 1e-2)
SOFT_T, SOFT_C = (0.0, 3.0, 1.5, 0.3), (0.0, 15.0, 30.0, 6.0)
# the concrete that was saved, with fc/ft = 10, and the one that had its tag: what tells them apart is ...
FOREIGN = {
    'the strength': (_law(3.0, 30.0), OTHER['as many points']),
    'the number of points': (_law(3.0, 30.0), OTHER['fewer points']),
    'half a percent': (_law(3.0, 30.0), _law(3.015, 30.0)),
    'the place of the peak': (_given(T4, (0.0, 3.0, 4.5, 0.3), C4, (0.0, 15.0, 45.0, 6.0)), _given(T4, SOFT_T, C4, SOFT_C)),
    'the other one does not soften': (_given(T4, SOFT_T, C4, SOFT_C), _given(T4, SOFT_T, C4, (0.0, 15.0, 60.0, 60.0))),
    'this one does not soften': (_given(T4, SOFT_T, C4, (0.0, 15.0, 30.0, 30.0)), _given(T4, SOFT_T, C4, (0.0, 15.0, 60.0, 12.0))),
    'the damage at the peak': (_again(20.0), _again(damage=0.45)),
    'the strain at the peak': (_again(20.0), _again(peak=2.5e-3)),
    'the smallest step in strain': (_again(20.0), _again(third=(2.4e-3, 25.0))),
    'the smallest step in stress': (_again(20.0), _again(third=(3e-3, 26.0))),
    'neither softens': (_given(T4, SOFT_T, C4, (0.0, 15.0, 30.0, 30.0)), _given(T4, SOFT_T, C4, (0.0, 15.0, 60.0, 60.0))),
}


@pytest.mark.parametrize('name, what', [*(('3D', w) for w in FOREIGN), ('1D', 'the number of points')])
def test_a_database_with_the_law_of_another_concrete(name, what, tmp_path):
    """As the build before WP-1575 wrote it. The state and the law of each point are right, and fc/ft was: 10. Now it comes from
    the original in the record, so the law of the other concrete must be recognized. ASDConcrete1D has no such ratio, and keeps
    what is in the record."""
    kind, (law, other) = KINDS[name], FOREIGN[what]
    _build(kind, {1: other})
    _save(tmp_path / 'other')
    _, t0, _, c0 = _records(kind, tmp_path / 'other')[0]
    _build(kind, {1: law})
    _run(kind, STEPS)
    _save(tmp_path / 'db')
    own = [x for r in _records(kind, tmp_path / 'db') for x in r]
    for f, at, v in list(_vectors(kind, tmp_path / 'db')):
        (t, _, c, _), rest = _laws(kind, v)
        new = (*v[:kind.head], *t, *t0, *c, *c0, *rest)
        raw = bytearray(f.read_bytes())
        struct.pack_into(f'{len(v)}d', raw, at, *new, *[0.0] * (len(v) - len(new)))
        f.write_bytes(raw)
    alone = _run(kind, MORE)
    _restore(kind, tmp_path / 'db')
    _save(tmp_path / 'again')
    _same(alone, _run(kind, MORE))
    _restore(kind, tmp_path / 'again')
    _same(alone, _run(kind, MORE))
    kept = [x for r in _records(kind, tmp_path / 'again') for x in r]
    assert {len(_laws(kind, v)[1]) for _, _, v in _vectors(kind, tmp_path / 'again')} == {kind.tail}, 'the length of the record'
    assert [x for x in (t0, c0) if x not in own], 'the two concretes are the same'
    assert any(x in kept for x in (t0, c0) if x not in own) == (name == '1D')


@pytest.mark.parametrize('present', [None, 'fewer points'], ids=lambda x: x or 'nothing there')
@both
def test_an_element_added_to_a_restored_model(kind, present, tmp_path):
    """It takes the law of its own material. The tag of the saved one is free: a database
    holds the materials of its elements, not the definitions."""
    _build(kind, {1: CONCRETE})
    _run(kind, STEPS)
    _save(tmp_path / 'a')
    _restore(kind, tmp_path / 'a', {1: OTHER[present]} if present else {})
    _save(tmp_path / 'b')
    _restore(kind, tmp_path / 'b')
    new = _law(5.0, 40.0, 3)
    kind.concrete(1, new, *IMPLEX)
    kind.element(2, 1)
    law = kind.law(2)
    _build(kind, {1: new})
    assert law == kind.law(1)


ONE_STRAIN = [('-Te', 0.0, 1e-4, x, 4e-4, 2e-3, '-Ts', 0.0, 3.0, 3.3, 3.5, 0.5, '-Ce', 0.0, 1e-3, 1e-2, '-Cs', 0.0, 30.0, 6.0)
              for x in (2e-4, 3e-4)]
ONE_DAMAGE = [('-Te', 0.0, 1e-4, 2e-3, '-Ts', 0.0, 3.0, 0.5, '-Td', 0.0, 0.0, x, '-Ce', 0.0, 1e-3, 1e-2, '-Cs', 0.0, 30.0, 6.0)
              for x in (0.5, 0.8)]


@pytest.mark.parametrize('refused, law', [(OTHER['fewer points'], CONCRETE), ONE_STRAIN, ONE_DAMAGE],
                         ids=['another law', 'one strain', 'one damage'])
@both
def test_a_refused_definition_leaves_nothing_behind(kind, refused, law):
    """The others have the same energy, number of points and peak: only a strain before the peak differs, or the last damage."""
    _build(kind, {})
    with pytest.raises(Exception):
        kind.concrete(1, refused, *LCH, '-implexClock', 'step')      # needs -implex
    kind.concrete(1, law, *IMPLEX)
    kind.element(1, 1)
    after = kind.law(1)
    _build(kind, {1: law})
    assert after == kind.law(1)


@pytest.mark.parametrize('present', [None, *OTHER], ids=lambda x: x or 'nothing there')
def test_reference_length_changed_after_a_restore(present, tmp_path):
    """ASDConcrete1D has it as a parameter. A point that is already regularized then goes
    back to its original law: the one in the record, whoever has the tag."""
    paths = []
    for restore in (False, True):
        _build(Truss, {1: CONCRETE})
        _run(Truss, STEPS)
        if restore:
            _save(tmp_path / 'db')
            _restore(Truss, tmp_path / 'db', {1: OTHER[present]} if present else {})
        ops.parameter(1, 'element', 1, 'lch_ref')
        ops.updateParameter(1, 50.0)
        paths.append(_run(Truss, MORE))
    _same(*paths)


# --- #1414: fc/ft --------------------------------------------------------------------

def _path(kind, law, options, db=None):
    """Steps, and more steps; with `db`, from the database in between."""
    _build(kind, {1: law}, options)
    _run(kind, STEPS)
    assert kind.damage(1) > 0.05                                # else there is nothing to forget
    if db:
        _save(db)
        _restore(kind, db)
    return _run(kind, MORE)


@pytest.mark.parametrize('cdf', [0.0, 1.0])
@pytest.mark.parametrize('ratio', [3.0, 7.0, 10.0, 20.0])       # the law takes 5 for 3
def test_strength_ratio_after_a_restore(ratio, cdf, tmp_path):
    options = (*LCH, '-cdf', cdf)
    law = _law(3.0, 3.0 * ratio)
    _same(_path(Brick, law, options), _path(Brick, law, options, tmp_path / 'db'))


@pytest.mark.parametrize('law, stresses, peak', [
    (('-Te', 0.0, 1e-4, 2e-4, 4e-4, 2e-3, '-Ts', 0.0, 3.0, 1.0, 5.0, 0.5, '-Td', 0.0, 0.0, 0.3, 0.3, 0.9,
      '-Ce', 0.0, 1e-3, 4e-3, 1e-2, '-Cs', 0.0, 30.0, 60.0, 10.0), 1, 5.0),
    (_again(third=(3.5e-3, 25.0)), 4, 60.0)], ids=['in tension', 'in compression'])
def test_strength_ratio_of_a_law_that_hardens_again(law, stresses, peak, tmp_path):
    """Its second peak is the strength, and the one of this element is lower: what follows the
    first peak is scaled, and cut where it gets steeper than elastic. The ratio is that of the
    law as given, 12 and 20."""
    a = _path(Brick, law, LCH[:1] + (80.0,))
    assert max(Brick.law(1)[stresses]) < 0.8 * peak             # regularized: another ratio
    _same(a, _path(Brick, law, LCH[:1] + (80.0,), tmp_path / 'db'))


# --- what must not change ---------------------------------------------------------------

OPTIONS = {'implicit': LCH, 'as given': (), 'tangent': (*LCH, '-tangent'), 'viscous': (*LCH, '-eta', 0.2),
           'implex': IMPLEX, 'implex viscous': (*IMPLEX, '-eta', 0.2), 'implex alpha': (*IMPLEX, '-implexAlpha', 0.7),
           'implex clock': (*IMPLEX, '-implexClock', 'step'), 'implex control': (*IMPLEX, '-implexControl', 0.9, 0.01)}
ONLY_3D = {'planes': (*LCH, '-crackPlanes', 4, 3, 30.0), 'implex planes': (*IMPLEX, '-crackPlanes', 4, 3, 30.0),
           'shear retention': (*LCH, '-shearRetention', 0.5, 1e-3), 'implex cdf': (*IMPLEX, '-cdf', 0.6)}


@pytest.mark.parametrize('name, options', [*((k, o) for k in KINDS for o in OPTIONS), *(('3D', o) for o in ONLY_3D)])
def test_nothing_else_is_forgotten(name, options, tmp_path):
    """With fc/ft = 10, which a restored point always had."""
    law, options = _law(3.0, 30.0), {**OPTIONS, **ONLY_3D}[options]
    _same(_path(KINDS[name], law, options), _path(KINDS[name], law, options, tmp_path / 'db'))


@both
def test_restore_without_wipe(kind, tmp_path):
    """Back to an earlier state of the model that is there. The first time the restore builds
    it again, then the materials receive in place."""
    _build(kind, {1: CONCRETE, 2: _law(4.0, 30.0, 2)})
    _run(kind, STEPS)
    _save(tmp_path / 'db')
    first = _run(kind, MORE)
    for _ in range(3):
        ops.restore(1)
        _same(first, _run(kind, MORE))


def _energy(law):
    """Of the softening, per volume, as HardeningLaw::computeFractureEnergy has it."""
    x, y = law[0], law[1]
    k = y.index(max(y))
    g = y[k] ** 2 / E / 2 + sum((x[i + 1] - x[i]) * (y[i + 1] + y[i]) / 2 for i in range(k, len(x) - 1))
    return g + y[-1] ** 2 / 2 * (x[-1] - x[-2]) / (y[-2] - y[-1])


@both
def test_each_size_from_the_law_as_given(kind):
    """Elements of other sizes share the material: one is not regularized from another, and
    the energy per crack area is the same in all."""
    _build(kind, {})
    kind.concrete(1, CONCRETE, *IMPLEX)
    laws = []
    for tag, size in enumerate((50.0, 100.0, 300.0, 50.0), 1):
        kind.element(tag, 1, size)
        laws.append(kind.law(tag))
    assert laws[0] == laws[3] and laws[0] != laws[2]
    assert laws[1][1] == pytest.approx(CONCRETE[6:10])
    per_area = [_energy(law) * size for law, size in zip(laws, (50.0, 100.0, 300.0))]
    assert per_area == pytest.approx([per_area[1]] * 3, rel=3e-3)
