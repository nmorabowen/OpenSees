"""#1464: stdBrick and bbarBrick keep their mass type (consistent, or -lumped) through a save and a restore.

Neither element saved it, and the empty constructor that a restore uses left it as the memory was. A restored brick
came back with the other mass matrix, now and then and without a message.

Each case takes the frequencies of a small box before the save and after the restore. Both mass types are needed: fresh
memory of zeros hides the fault of a consistent brick, any other memory that of a lumped one.

  * a restore into a new model, and into the live one;
  * with Rayleigh damping, because the record of stdBrick holds its flag and the mass type in one number;
  * a second generation: save, restore, save again, restore again;
  * with a damping object of its own (`-damp`), for stdBrick, which alone has one.

The three sides of the box differ. In a box that is the same along x and y two frequencies are equal, and
-fullGenLapack can return such a pair as complex numbers.

Measured wall time: about 1 s.
"""
import pytest

import opensees as ops

pytestmark = [pytest.mark.zone_a]

N = 2   # bricks along each side
SIDES = (1.0, 1.1, 1.2)   # of one brick


def _new():
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)


def _build(kind, lumped, damped, options=()):
    _new()
    ops.nDMaterial("ElasticIsotropic", 1, 1e4, 0.3, 2.0)
    if options:
        ops.damping("Uniform", 1, 0.05, 0.5, 50.0)
    tag = {}
    for k in range(N + 1):
        for j in range(N + 1):
            for i in range(N + 1):
                tag[i, j, k] = len(tag) + 1
                ops.node(tag[i, j, k], i * SIDES[0], j * SIDES[1], k * SIDES[2])
                if k == 0:
                    ops.fix(tag[i, j, k], 1, 1, 1)
    corners = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
    number = 0
    for k in range(N):
        for j in range(N):
            for i in range(N):
                number += 1
                nodes = [tag[i + a, j + b, k + c] for a, b, c in corners]
                ops.element(kind, number, *nodes, 1, 0.0, 0.0, 0.0, *(["-lumped"] if lumped else []), *options)
    if damped:
        ops.rayleigh(0.1, 0.0, 0.0, 0.001)


def _eigenvalues():
    return ops.eigen("-fullGenLapack", 4)


def _restore(db, live):
    if not live:
        _new()
        ops.database("File", db)
    ops.restore(1)


@pytest.mark.parametrize("damped", [False, True], ids=["no damping", "Rayleigh"])
@pytest.mark.parametrize("live", [False, True], ids=["new model", "live model"])
@pytest.mark.parametrize("lumped", [False, True], ids=["consistent", "lumped"])
@pytest.mark.parametrize("kind", ["stdBrick", "bbarBrick"])
def test_the_mass_type_survives_a_restore(tmp_path, kind, lumped, live, damped):
    _build(kind, lumped, damped)
    before = _eigenvalues()
    for generation in range(2):
        db = str(tmp_path / f"db{generation}")
        ops.database("File", db)
        ops.save(1)
        _restore(db, live)
        assert _eigenvalues() == pytest.approx(before, rel=1e-9)
    ops.wipe()


@pytest.mark.parametrize("live", [False, True], ids=["new model", "live model"])
@pytest.mark.parametrize("lumped", [False, True], ids=["consistent", "lumped"])
def test_the_mass_type_survives_beside_a_damping_object(tmp_path, lumped, live):
    _build("stdBrick", lumped, False, ("-damp", 1))
    before = _eigenvalues()
    for generation in range(2):
        db = str(tmp_path / f"db{generation}")
        ops.database("File", db)
        ops.save(1)
        _restore(db, live)
        assert _eigenvalues() == pytest.approx(before, rel=1e-9)
    ops.wipe()


@pytest.mark.parametrize("kind", ["stdBrick", "bbarBrick"])
def test_the_two_mass_types_are_told_apart(kind):
    """The test above would pass with any mass if both types gave the same frequencies."""
    first = []
    for lumped in (False, True):
        _build(kind, lumped, False)
        first.append(_eigenvalues()[0])
    ops.wipe()
    assert abs(first[0] - first[1]) > 1e-3 * first[0]
