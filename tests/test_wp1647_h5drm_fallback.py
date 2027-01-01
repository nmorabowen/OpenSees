"""WP-1647: pattern H5DRM loads the layer of its box and nothing outside it.

A mesh may not fit the stations of the DRM box. A corner node without a station then takes the
motion of the nearest one (ADR-88). The first rule gave this to every node within 10 length
units of a station, so a brick above the edge of the box, or a footing that stands on it, was
loaded with the motion of the soil. Now an element takes part through the fallback only if it
reaches into the box of the stations, has nodes on both sides of the layer, and has no node
farther from its station than its own diagonal plus that of one cell of the layer.

The boxes are made here: two nested shells of stations and a vertical shear wave with its
reflection at the free surface. Inside the layer the soil must follow that motion.

  outside     a brick that touches nothing stays at rest in six places; a footing on the layer
              gets no load and changes no load of the soil; in metres and in kilometres
  fallback    meshes of 2, 3 and 1.5 m on stations 1 m apart, bricks of 8 and 20 nodes and
              tetrahedra: exactly the elements of the layer are loaded and the soil moves as
              before; the same in millimetres and for a box that is turned and shifted
  order       the tags of the elements do not change the loads
  report      the log gives the number of elements that take part through the fallback

Measured wall time: about 12 s.
"""
import itertools
import math
import subprocess
import sys

import numpy as np
import pytest

h5py = pytest.importorskip("h5py")
import opensees as ops  # noqa: E402

pytestmark = [pytest.mark.zone_a]

RHO, VS, NU = 2000.0, 200.0, 0.25
AMP, FREQ, DT, NT, T0 = 0.01, 5.0, 0.005, 60, 0.05
RING = ((0, 0), (1, 0), (1, 1), (0, 1))
EDGES = ((0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6), (6, 7), (7, 4), (0, 4), (1, 5), (2, 6), (3, 7))
TETS = ((0, 1, 3, 4), (1, 2, 3, 6), (1, 3, 4, 6), (3, 4, 6, 7), (1, 4, 5, 6))


@pytest.fixture(autouse=True)
def _wipe():
    yield
    ops.wipe()


# ------------------------------------------------------------------------- the box
def _stations(a, h):
    """Two nested shells, h apart: four sides and the bottom; half width and depth a; True = inner."""
    out = {}
    for inner, b in ((True, a), (False, a + h)):
        n, m = round(2 * b / h), round(b / h)
        for i, j, k in itertools.product(range(n + 1), range(n + 1), range(m + 1)):
            if i in (0, n) or j in (0, n) or k == 0:
                out[(-b + i * h, -b + j * h, -b + k * h)] = inner
    return np.array(list(out), float), np.array(list(out.values()), bool)


def _wave(t):
    w = 2 * math.pi * FREQ
    on = (t > 0) & (t < 1 / FREQ)
    return (np.where(on, AMP / 2 * (1 - np.cos(w * t)), 0.0), np.where(on, AMP / 2 * w * w * np.cos(w * t), 0.0))


def _write(path, a, h, unit=1.0, direction=(1.0, 0.0, 0.0)):
    """The wave moves along `direction` in the axes of the model: T turns the stations, not the motion, and
    the third row is positive downwards (WP-186)."""
    xyz, inner = _stations(a, h)
    n, t = len(xyz), np.arange(NT) * DT - T0
    dis, acc = np.zeros((3 * n, NT)), np.zeros((3 * n, NT))
    for i, z in enumerate(xyz[:, 2]):
        up, down = _wave(t - z / VS), _wave(t + z / VS)
        for c, sign in enumerate((1, 1, -1)):
            dis[3 * i + c] = sign * direction[c] * unit * (up[0] + down[0])
            acc[3 * i + c] = sign * direction[c] * unit * (up[1] + down[1])
    with h5py.File(path, "w") as f:
        d, m = f.create_group("DRM_Data"), f.create_group("DRM_Metadata")
        d["xyz"], d["internal"] = xyz * unit, inner
        d["data_location"] = (3 * np.arange(n)).astype(np.int32)
        d["displacement"], d["acceleration"] = dis, acc
        d["velocity"] = np.gradient(dis, DT, axis=1)
        m["dt"], m["tstart"], m["tend"] = DT, 0.0, (NT - 1) * DT
        m["drmbox_x0"], m["h"] = np.zeros(3), np.full(3, h * unit)
        for c, name in enumerate("xyz"):
            m[f"drmbox_{name}min"] = float(xyz[:, c].min() * unit)
            m[f"drmbox_{name}max"] = float(xyz[:, c].max() * unit)
    return str(path)


# ----------------------------------------------------------------------- the model
class _Model:
    """Solids on a grid. Lengths are in metres here and in `unit` per metre in the model."""

    def __init__(self, kind="stdBrick", unit=1.0, R=None, x0=(0.0, 0.0, 0.0)):
        self.kind, self.unit = kind, unit
        self.R, self.x0 = np.eye(3) if R is None else R, np.array(x0, float)
        self.tag, self.elements = {}, {}
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 3)
        ops.nDMaterial("ElasticIsotropic", 1, 2 * RHO * VS ** 2 * (1 + NU) / unit, NU, RHO / unit ** 3)

    def node(self, p, body="soil"):
        key = (body,) + tuple(round(float(c), 6) for c in p)
        if key not in self.tag:
            self.tag[key] = len(self.tag) + 1
            ops.node(self.tag[key], *(float(c) * self.unit for c in self.R @ np.array(p, float) + self.x0))
        return self.tag[key]

    def solid(self, p, e, body="soil", cell=None):
        """One cube of size e with its lower corner at p."""
        cell = cell or len(self.elements) + 1
        corners = [np.array(p, float) + e * np.array([i, j, k]) for k in (0, 1) for i, j in RING]
        n = [self.node(c, body) for c in corners]
        if self.kind == "tetrahedra":
            parts = [("FourNodeTetrahedron", 10 * cell + q, [n[c] for c in t]) for q, t in enumerate(TETS)]
        elif self.kind == "LadrunoBrick20":
            n += [self.node((corners[a] + corners[b]) / 2, body) for a, b in EDGES]
            parts = [(self.kind, 10 * cell, n)]
        else:
            parts = [("stdBrick", 10 * cell, n)]
        for name, tag, nodes in parts:
            ops.element(name, tag, *nodes, 1)
            self.elements[tag] = nodes
        return n

    def soil(self, half, e, reverse=False):
        n, m = round(2 * half / e), round(half / e)
        cells = list(itertools.product(range(n), range(n), range(m)))
        for q, (i, j, k) in enumerate(cells):
            self.solid((-half + i * e, -half + j * e, -half + k * e), e,
                       cell=len(cells) - q if reverse else q + 1)

    def run(self, path, steps=40):
        """Loads, velocities and displacements: arrays (step, tag - 1, direction)."""
        ops.pattern("H5DRM", 1, path, 1.0, 1.0, 1e-3 * self.unit, 1,
                    *(float(v) for v in self.R.ravel()), *(float(v) * self.unit for v in self.x0))
        ops.constraints("Plain")
        ops.numberer("RCM")
        ops.system("UmfPack")
        ops.test("NormUnbalance", 1e-6, 10)
        ops.algorithm("Linear", "-factorOnce")
        ops.integrator("Newmark", 0.5, 0.25)
        ops.analysis("Transient")
        tags = range(1, len(self.tag) + 1)
        out = []
        for _ in range(steps):
            assert ops.analyze(1, DT) == 0
            out.append([[f(t) for t in tags] for f in (ops.nodeUnbalance, ops.nodeVel, ops.nodeDisp)])
        return np.array(out).transpose(1, 0, 2, 3)

    def layer(self, a, h):
        """The corner nodes of the solids with nodes nearest to stations of both shells."""
        xyz, inner = _stations(a, h)
        points = {t: np.array(k[1:]) for k, t in self.tag.items()}
        side = {t: bool(inner[((xyz - p) ** 2).sum(1).argmin()]) for t, p in points.items()}
        both = [n for n in self.elements.values() if len({side[t] for t in n}) == 2]
        return len(both), {t for n in both for t in n}


def _loaded(F):
    return {int(i) + 1 for i in np.where(np.abs(F).max(axis=(0, 2)) > 0)[0]}


def _surface_error(model, U):
    """Largest error of the motion at the middle of the free surface, over the peak of the theory."""
    t = np.arange(1, len(U) + 1) * DT - T0
    theory = 2 * _wave(t)[0] * model.unit
    u = (U[:, model.node((0, 0, 0)) - 1] @ model.R)[:, 0]
    return np.abs(u - theory).max() / theory.max()


# ------------------------------------------------------------------------- outside
PLACES = {
    "over the middle, 3 m up": (-0.5, -0.5, 3.0),
    "over the edge, 3 m up": (4.5, -0.5, 3.0),
    "over the edge, 8 m up": (4.5, -0.5, 8.0),
    "over the edge, 12 m up": (4.5, -0.5, 12.0),
    "beside the box": (8.0, -0.5, -1.0),
    "over the corner, 1 cm up": (4.5, 4.5, 0.01),
}


@pytest.mark.parametrize("unit", [1.0, 0.001], ids=["m", "km"])
@pytest.mark.parametrize("place", PLACES)
def test_a_loose_brick_stays_at_rest(tmp_path, place, unit):
    """The model of the issue: a box of 12 x 12 x 6 m of 2 m bricks, and one brick of 1 m."""
    path = _write(tmp_path / "box.h5drm", 4, 2, unit)
    model = _Model(unit=unit)
    model.soil(6, 2)
    loose = [t - 1 for t in model.solid(PLACES[place], 1.0, body="loose")]
    F, V, _ = model.run(path)
    assert np.abs(V).max() > 0.2 * unit, "the soil is not shaken"
    assert not F[:, loose].any()
    assert not V[:, loose].any()


@pytest.mark.parametrize("h", [2, 1], ids=["matched mesh", "coarse mesh"])
@pytest.mark.parametrize("kind", ["stdBrick", "LadrunoBrick20", "tetrahedra"])
def test_a_footing_on_the_layer_gets_no_load(tmp_path, kind, h):
    """It shares four loaded nodes, two of each side of the layer, and must not count."""
    path = _write(tmp_path / "box.h5drm", 4, h)
    loads = []
    for footing in (False, True):
        model = _Model(kind)
        model.soil(6, 2)
        soil = len(model.tag)
        if footing:
            for x in (2, 4):
                model.solid((x, 0, 0), 2.0)
        F, _, _ = model.run(path, steps=20)
        assert not F[:, soil:].any()
        loads.append(F[:, :soil])
    assert np.abs(loads[0]).max() > 0
    assert np.array_equal(*loads)


# ------------------------------------------------------------------------ the fallback
# spacing of the stations, mesh size, half width of the inner shell, of the soil, largest error at the
# surface (measured + margin; a mesh finer than the stations follows them badly, before and after #1647)
MESHES = {
    "matched": (1, 1.0, 4, 6, 0.01),
    "twice as coarse": (1, 2.0, 4, 8, 0.13),
    "three times as coarse": (1, 3.0, 6, 12, 0.20),
    "1.5 times, no node of the layer matched": (1, 1.5, 4, 7.5, 0.05),
    "finer than the stations": (2, 0.7, 2, 4.2, None),   # stations farther than the diagonal of a brick
}


@pytest.mark.parametrize("name", MESHES)
def test_the_layer_is_loaded_and_only_the_layer(tmp_path, name):
    h, e, a, half, limit = MESHES[name]
    path = _write(tmp_path / "box.h5drm", a, h)
    model = _Model()
    model.soil(half, e)
    F, _, U = model.run(path)
    count, nodes = model.layer(a, h)
    assert count > 50
    assert _loaded(F) == nodes
    assert limit is None or _surface_error(model, U) < limit


@pytest.mark.parametrize("kind", ["LadrunoBrick20", "tetrahedra"])
def test_other_solids_keep_the_fallback(tmp_path, kind):
    """The use ADR-88 made it for: a mesh twice as coarse as the stations."""
    path = _write(tmp_path / "box.h5drm", 4, 1)
    model = _Model(kind)
    model.soil(8, 2)
    F, _, U = model.run(path)
    # a tetrahedron may have both sides only at nodes without stiffness between them: a subset
    loaded, nodes = _loaded(F), model.layer(4, 1)[1]
    assert loaded <= nodes and len(loaded) > 0.9 * len(nodes)
    assert _surface_error(model, U) < 0.20


def test_the_units_do_not_matter(tmp_path):
    """10 mm was the old limit in a model in millimetres, so the layer got no load at all."""
    runs = []
    for unit in (1.0, 1000.0):
        path = _write(tmp_path / f"box{unit:g}.h5drm", 4, 1, unit)
        model = _Model(unit=unit)
        model.soil(8, 2)
        F, _, U = model.run(path)
        assert _loaded(F) == model.layer(4, 1)[1]
        runs.append(U / unit)
    assert np.abs(runs[0] - runs[1]).max() < 1e-9 * np.abs(runs[0]).max()


@pytest.mark.parametrize("unit", [1.0, 1000.0], ids=["m", "mm"])
def test_a_turned_and_shifted_box(tmp_path, unit):
    """Turned about the vertical and tilted: what lies in the box is a question for the axes of the box."""
    c, s = math.cos(math.radians(35)), math.sin(math.radians(35))
    turned = np.array([[c, -s, 0], [s, c, 0], [0, 0, 1.0]]) @ np.array([[1.0, 0, 0], [0, c, -s], [0, s, c]])
    runs = []
    for R, x0 in ((np.eye(3), (0, 0, 0)), (turned, (100.0, -50.0, 7.0))):
        path = _write(tmp_path / f"box{len(runs)}.h5drm", 4, 1, unit, R[:, 0])
        model = _Model(unit=unit, R=R, x0=x0)
        model.soil(8, 2)
        loose = [t - 1 for t in model.solid((4.5, 4.5, 1.0), 1.0, body="loose")]
        F, _, U = model.run(path)
        assert not F[:, loose].any()
        runs.append(U @ R)
    assert np.abs(runs[0]).max() > 0.5 * AMP * unit
    assert np.abs(runs[0] - runs[1]).max() < 1e-6 * np.abs(runs[0]).max()


@pytest.mark.parametrize("e, half", [(2.0, 8), (1.5, 7.5)])
def test_the_order_of_the_elements_does_not_matter(tmp_path, e, half):
    path = _write(tmp_path / "box.h5drm", 4, 1)
    loads = []
    for reverse in (False, True):
        model = _Model()
        model.soil(half, e, reverse)
        F, _, _ = model.run(path, steps=20)
        loads.append({k: F[:, t - 1] for k, t in model.tag.items()})
    peak = max(np.abs(f).max() for f in loads[0].values())
    assert peak > 0
    assert max(np.abs(loads[0][k] - loads[1][k]).max() for k in loads[0]) < 1e-12 * peak


def _one_step(path, h, e, half):
    _write(path, 4, int(h))
    model = _Model()
    model.soil(float(half), float(e))
    model.run(path, steps=1)
    ops.wipe()


@pytest.mark.parametrize("h, e, half, count", [(1, 2.0, 8, 76), (1, 1.5, 7.5, 148), (2, 2.0, 8, 0)],
                         ids=["coarse mesh", "no node matched", "matched mesh"])
def test_the_log_counts_the_elements_of_the_fallback(tmp_path, h, e, half, count):
    """In a process of its own: the log goes through the buffer of std::cout."""
    r = subprocess.run([sys.executable, __file__, str(tmp_path / "box.h5drm"), str(h), str(e), str(half)],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr[-2000:]
    log = r.stdout + r.stderr
    assert f"Found  {count or 76} elements on DRM boundary" in log
    assert (f"in {count} element(s) of the layer" in log) == (count > 0)
    assert ("nearest-station fallback" in log) == (count > 0)


if __name__ == "__main__":
    _one_step(*sys.argv[1:])
