"""WP-1647: pattern H5DRM loads every element that joins the two sides of its layer, and nothing else.

A mesh may not fit the stations of the DRM box. A corner node without a station then takes the
motion and the side of the nearest one (ADR-88). The first rule did this within 10 length units of
a station, so a brick that touches nothing was shaken, and a model in millimetres got no load.

A node on the boundary carries the total motion, a node outside only the scattered motion. So every
element with nodes of both sides needs its load, also a footing, fill or a wall on the layer, if it
is joined to the soil. A loose one does not. The check is exact: give all stations the same
translation u0, statically, with the outer soil fixed. Inside everything must move by u0 and outside
everything must rest, for any mesh and any stations. One element left out, and it does not.

  translation  footings, fill, strut, storeys, tall wall, ties; coarse, fine, graded and random
               meshes of bricks and tetrahedra; slice, column, cylinder, turned stations, an inner
               shell with fewer stations; a scale or a mirror in T
  loose        bricks that touch nothing stay at rest: above, beside, next to a footing, over the
               low side of a slope; in metres and in kilometres
  wave         a shear pulse: the layer of four meshes, other solids, millimetres, a turned box, the
               order of the elements, and a footing on the layer against a larger box around it
  report       the log counts the elements; a warning when no element joins the sides, for a loose
               body across the layer and for elements with nodes of 6 DOF

Measured wall time: about 27 s.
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

RHO, VS, NU, E_CONCRETE = 2000.0, 200.0, 0.25, 25e9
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


def _write(path, stations, motion, unit=1.0):
    """stations = (points, inner) in metres; motion(z) = displacement and acceleration (3, NT) in metres."""
    xyz, inner = stations
    n = len(xyz)
    dis, acc = np.zeros((3 * n, NT)), np.zeros((3 * n, NT))
    for i, z in enumerate(xyz[:, 2]):
        u, a = motion(z)
        for c, sign in enumerate((1, 1, -1)):   # the third row is positive downwards (WP-186)
            dis[3 * i + c], acc[3 * i + c] = sign * unit * u[c], sign * unit * a[c]
    with h5py.File(path, "w") as f:
        d, m = f.create_group("DRM_Data"), f.create_group("DRM_Metadata")
        d["xyz"], d["internal"] = xyz * unit, inner
        d["data_location"] = (3 * np.arange(n)).astype(np.int32)
        d["displacement"], d["acceleration"] = dis, acc
        d["velocity"] = np.gradient(dis, DT, axis=1)
        m["dt"], m["tstart"], m["tend"] = DT, 0.0, (NT - 1) * DT
        m["drmbox_x0"], m["h"] = np.zeros(3), np.full(3, unit)
        for c, name in enumerate("xyz"):
            m[f"drmbox_{name}min"] = float(xyz[:, c].min() * unit)
            m[f"drmbox_{name}max"] = float(xyz[:, c].max() * unit)
    return str(path)


def _write_wave(path, a, h, unit=1.0, direction=(1.0, 0.0, 0.0)):
    """A vertical shear wave and its reflection at z = 0. It moves along `direction` in the axes of the
    model: T turns the stations, not the motion."""
    t = np.arange(NT) * DT - T0

    def motion(z):
        up, down = _wave(t - z / VS), _wave(t + z / VS)
        return [np.outer(direction, up[q] + down[q]) for q in (0, 1)]
    return _write(path, _stations(a, h), motion, unit)


U0 = np.array([1.0, 0.5, -0.3]) * AMP


def _write_translation(path, stations, unit=1.0):
    """All stations move by U0 * t / (3 DT), without acceleration."""
    return _write(path, stations, lambda z: (np.outer(U0, np.arange(NT) / 3), np.zeros((3, NT))), unit)


# ----------------------------------------------------------------------- the model
class _Model:
    """Solids on a grid. Lengths are in metres here and in `unit` per metre in the model."""

    def __init__(self, kind="stdBrick", unit=1.0, R=None, x0=(0.0, 0.0, 0.0)):
        self.kind, self.unit = kind, unit
        self.R, self.x0 = np.eye(3) if R is None else R, np.array(x0, float)
        self.tag, self.elements = {}, {}
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 3)
        for tag, E in ((1, 2 * RHO * VS ** 2 * (1 + NU)), (2, E_CONCRETE)):
            ops.nDMaterial("ElasticIsotropic", tag, E / unit, NU, RHO / unit ** 3)

    def node(self, p, body="soil"):
        key = (body,) + tuple(round(float(c), 6) for c in p)
        if key not in self.tag:
            self.tag[key] = len(self.tag) + 1
            ops.node(self.tag[key], *(float(c) * self.unit for c in self.R @ np.array(p, float) + self.x0))
        return self.tag[key]

    def solid(self, p, e, body="soil", cell=None, material=1):
        """One box with its lower corner at p; e = size, one number or three."""
        cell = cell or len(self.elements) + 1
        corners = [np.array(p, float) + e * np.array([i, j, k]) for k in (0, 1) for i, j in RING]
        return self.hexahedron(corners, body, cell, material)

    def hexahedron(self, corners, body, cell, material=1):
        n = [self.node(c, body) for c in corners]
        if self.kind == "tetrahedra":
            parts = [("FourNodeTetrahedron", 10 * cell + q, [n[c] for c in t]) for q, t in enumerate(TETS)]
        elif self.kind == "LadrunoBrick20":
            n += [self.node((corners[a] + corners[b]) / 2, body) for a, b in EDGES]
            parts = [(self.kind, 10 * cell, n)]
        else:
            parts = [("stdBrick", 10 * cell, n)]
        for name, tag, nodes in parts:
            ops.element(name, tag, *nodes, material)
            self.elements[tag] = nodes
        return n

    def soil(self, half, e, reverse=False):
        n, m = round(2 * half / e), round(half / e)
        cells = list(itertools.product(range(n), range(n), range(m)))
        for q, (i, j, k) in enumerate(cells):
            self.solid((-half + i * e, -half + j * e, -half + k * e), e,
                       cell=len(cells) - q if reverse else q + 1)

    def grid(self, x, y, z, move=lambda p: p):
        """Soil between the lines x, y and z; `move` shifts the nodes."""
        for i, j, k in itertools.product(range(len(x) - 1), range(len(y) - 1), range(len(z) - 1)):
            self.hexahedron([move(np.array([x[i + q], y[j + r], z[k + t]], float)) for t in (0, 1) for q, r in RING],
                            "soil", len(self.elements) + 1)

    def translation_error(self, path, stations, args=None, sides=(0, 1)):
        """Largest error over |u0| after a uniform translation of the free field, statically: u0 inside and
        nothing outside. Fixed are the bottom of the soil and its sides along the axes `sides`."""
        points = {t: np.array(k[1:]) for k, t in self.tag.items()}
        soil = {t: points[t] for k, t in self.tag.items() if k[0] == "soil"}
        lo, hi = np.min(list(soil.values()), 0) + 1e-6, np.max(list(soil.values()), 0) - 1e-6
        for t, p in soil.items():
            if p[2] < lo[2] or any(p[c] < lo[c] or p[c] > hi[c] for c in sides):
                ops.fix(t, 1, 1, 1)
        ops.pattern("H5DRM", 1, path, 1.0, *(args or (1.0, 1e-3, 0)))
        ops.constraints("Plain")
        ops.numberer("RCM")
        ops.system("UmfPack")
        ops.algorithm("Linear")
        ops.integrator("LoadControl", DT)
        ops.analysis("Static")
        assert ops.analyze(3) == 0
        xyz, inner = stations
        error = 0.0
        for t, p in points.items():
            inside = inner[((p[0] - xyz[:, 0]) ** 2 + (p[1] - xyz[:, 1]) ** 2 + (p[2] - xyz[:, 2]) ** 2).argmin()]
            error = max(error, np.abs(np.array(ops.nodeDisp(t)) / self.unit - inside * U0).max())
        return error / np.abs(U0).max()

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
    "over the corner, 1 cm up": (4.2, 4.2, 0.01),
}


@pytest.mark.parametrize("unit", [1.0, 0.001], ids=["m", "km"])
@pytest.mark.parametrize("place", PLACES)
def test_a_loose_brick_stays_at_rest(tmp_path, place, unit):
    """The model of the issue: a box of 12 x 12 x 6 m of 2 m bricks, and one brick of 1 m."""
    path = _write_wave(tmp_path / "box.h5drm", 4, 2, unit)
    model = _Model(unit=unit)
    model.soil(6, 2)
    loose = [t - 1 for t in model.solid(PLACES[place], 1.0, body="loose")]
    F, V, _ = model.run(path)
    assert np.abs(V).max() > 0.2 * unit, "the soil is not shaken"
    assert not F[:, loose].any()
    assert not V[:, loose].any()


def test_a_loose_brick_beside_a_footing_stays_at_rest(tmp_path):
    """What stands on the layer is loaded; its neighbours that touch nothing are not."""
    path = _write_wave(tmp_path / "box.h5drm", 4, 2)
    model = _Model()
    model.soil(6, 2)
    _row((2, 4), 0)(model)
    loose = [t - 1 for p in ((4.5, 2.5, 0.5), (4.5, 0.5, 2.01)) for t in model.solid(p, 1.0, body="loose")]
    F, V, _ = model.run(path)
    assert F[:, [model.node((x, 0, 2)) - 1 for x in (4, 6)]].any(axis=(0, 2)).all()
    assert not F[:, loose].any()
    assert not V[:, loose].any()


@pytest.mark.parametrize("up", [0.3, 1.0])
def test_a_loose_brick_over_the_low_side_of_a_slope_stays_at_rest(tmp_path, up):
    """It lies in the box around all stations, but no station lies in it."""
    def slope(p):
        return p + np.outer(p[..., 0], [0, 0, 0.25]).reshape(p.shape)
    xyz, inner = _stations(4, 1)
    stations = (slope(xyz), inner)
    path = _write_translation(tmp_path / "box.h5drm", stations)
    model = _Model()
    g = np.arange(-7.5, 7.6, 1.5)
    model.grid(g, g, g[:6], slope)
    loose = model.solid((-5.5, -0.5, -0.25 * 4.5 + up), 1.0, body="loose")
    for t in loose:
        ops.fix(t, 1, 1, 1)
    model.tag = {k: t for k, t in model.tag.items() if k[0] == "soil"}
    assert model.translation_error(path, stations) < EXACT
    assert not any(any(ops.nodeUnbalance(t)) for t in loose)


# ------------------------------------------------------------------ uniform translation
EXACT = 1e-9


def _row(x, z, height=2.0, material=2, body="soil", e=2.0):
    return lambda m: [m.solid((a, 0, z), (e, e, height), body, material=material) for a in x]


def _whole_surface(height):
    return lambda m: [m.solid((x, y, 0), (2, 2, height)) for x in range(-8, 8, 2) for y in range(-8, 8, 2)]


def _strut(m):
    """It shares no node with the layer: from a footing inside to one outside."""
    _row([0], 0)(m)
    _row([6], 0)(m)
    ops.uniaxialMaterial("Elastic", 9, 200e9)
    ops.element("Truss", 1, m.node((2, 0, 2)), m.node((6, 0, 2)), 0.01, 9)


def _tower(levels):
    return lambda m: [_row((2, 4), 2.0 * k)(m) for k in range(levels)]


def _upper_storey_first(m):
    """The lowest tags for the upper storey: it hangs on elements that come after it."""
    for q, (x, z) in enumerate(((2, 2), (4, 2), (2, 0), (4, 0))):
        m.solid((x, 0, z), 2.0, cell=q - 10, material=2)


STRUCTURES = {
    "soil only": lambda m: None,
    "stiff footing": _row((2, 4), 0),
    "footing as soft as the soil": _row((2, 4), 0, material=1),
    "slab of 5 cm": _row((2, 4), 0, 0.05),
    "0.25 m of fill": _whole_surface(0.25),
    "2 m of fill": _whole_surface(2.0),
    "strut between two footings": _strut,
    "two storeys": _tower(2),
    "two storeys, the upper one first": _upper_storey_first,
    "wall 30 m high": _tower(15),
    "frame over the layer, inside foot only": lambda m: (_row([2], 0)(m), _row((2, 4, 6), 2)(m)),
}


@pytest.mark.parametrize("h", [2, 1], ids=["matched mesh", "coarse mesh"])
@pytest.mark.parametrize("name", STRUCTURES)
def test_what_stands_on_the_layer_follows_the_soil(tmp_path, name, h):
    stations = _stations(4, h)
    model = _Model()
    model.soil(8, 2)
    STRUCTURES[name](model)
    assert model.translation_error(_write_translation(tmp_path / "box.h5drm", stations), stations) < EXACT


@pytest.mark.parametrize("kind", ["LadrunoBrick20", "tetrahedra"])
def test_a_footing_of_other_solids(tmp_path, kind):
    stations = _stations(4, 1)
    model = _Model(kind)
    model.soil(8, 2)
    _row((2, 4), 0)(model)
    assert model.translation_error(_write_translation(tmp_path / "box.h5drm", stations), stations) < EXACT


def test_a_footing_tied_by_constraints(tmp_path):
    """Nodes of its own, tied to the soil with equalDOF; no node of the model has a station."""
    stations = _stations(4, 1)
    model = _Model()
    model.soil(7.5, 1.5)
    _row((3, 4.5), 0, 1.5, body="footing", e=1.5)(model)
    for k, t in list(model.tag.items()):
        if k[0] == "footing" and k[3] == 0:
            ops.equalDOF(model.node(k[1:]), t, 1, 2, 3)
    assert model.translation_error(_write_translation(tmp_path / "box.h5drm", stations), stations) < EXACT


@pytest.mark.parametrize("seed", range(8))
@pytest.mark.parametrize("kind", ["stdBrick", "tetrahedra"])
def test_random_meshes(tmp_path, kind, seed):
    """Graded lines at random places, shifted nodes, and a few bricks of concrete on the surface."""
    rng = np.random.default_rng(seed)

    def lines(lo, hi):
        q = np.cumsum(rng.uniform(0.6, 3.0, 40))
        q = q[q < hi - lo - 0.6]
        return np.concatenate([[lo], lo + q, [hi]])
    x, y, z = lines(-8, 8), lines(-8, 8), lines(-8, 0)
    shift = {}

    def move(p):
        free = (np.abs(p[:2]) < 7.9).all() and -7.9 < p[2] < -0.1
        return p + shift.setdefault(tuple(p), rng.uniform(-0.1, 0.1, 3) * free)
    stations = _stations(4, 1)
    model = _Model(kind)
    model.grid(x, y, z, move)
    for _ in range(6):
        i, j = rng.integers(len(x) - 1), rng.integers(len(y) - 1)
        model.solid((x[i], y[j], 0), (x[i + 1] - x[i], y[j + 1] - y[j], 1.0), material=2)
    assert model.translation_error(_write_translation(tmp_path / "box.h5drm", stations), stations) < 100 * EXACT


def _turned(a, degrees=30):
    c, s = math.cos(math.radians(degrees)), math.sin(math.radians(degrees))
    return a @ np.array([[c, s, 0], [-s, c, 0], [0, 0, 1.0]])


def _cylinder(r, h):
    """Shells of radius and depth r and r + h."""
    out = {}
    for inner, q in ((True, r), (False, r + h)):
        for t in np.linspace(0, 2 * math.pi, round(2 * math.pi * q / h), endpoint=False):
            for z in np.arange(-q, h / 2, h):
                out[(q * math.cos(t), q * math.sin(t), float(z))] = inner
        for x, y in itertools.product(np.arange(-q, q + h / 2, h), repeat=2):
            if math.hypot(x, y) < q - 0.3 * h:
                out[(float(x), float(y), -float(q))] = inner
    return np.array(list(out), float), np.array(list(out.values()), bool)


def _inner_shell_with_fewer_stations():
    xyz, inner = _stations(4, 1)
    keep = ~inner | (np.abs(xyz / 4 - np.round(xyz / 4)) < 1e-9).all(1)
    return xyz[keep], inner[keep]


LAYOUTS = {
    "turned in the file": lambda: tuple(f(q) for f, q in zip((_turned, lambda i: i), _stations(4, 1))),
    "cylinder": lambda: _cylinder(5, 1),
    "inner shell with fewer stations": _inner_shell_with_fewer_stations,
}


@pytest.mark.parametrize("e", [2.0, 1.6], ids=["mesh 2 m", "mesh 1.6 m"])
@pytest.mark.parametrize("name", LAYOUTS)
def test_stations_that_are_no_plain_box(tmp_path, name, e):
    stations = LAYOUTS[name]()
    model = _Model()
    model.soil(8, e)
    _row((3.2, 4.8) if e == 1.6 else (2, 4), 0, e=e)(model)
    assert model.translation_error(_write_translation(tmp_path / "box.h5drm", stations), stations) < EXACT


@pytest.mark.parametrize("y", [(0.0, 2.0), (0.0,), (1.0,)], ids=["both faces", "one face", "middle"])
@pytest.mark.parametrize("h, e", [(2, 2.0), (1, 2.0), (1, 1.6)], ids=["matched mesh", "coarse mesh", "no node matched"])
def test_a_slice_of_one_element(tmp_path, h, e, y):
    """All stations in one plane: the box has no extent along y."""
    xyz, inner = _stations(4, h)
    flat = (xyz[:, 1] == 0) & ((np.abs(xyz[:, 0]) >= 4) | (xyz[:, 2] <= -4))
    stations = (np.concatenate([xyz[flat] + [0, v, 0] for v in y]), np.tile(inner[flat], len(y)))
    model = _Model()
    model.grid(np.arange(-8, 8 + e / 2, e), [0, 2], np.arange(-8, e / 2, e))
    assert model.translation_error(_write_translation(tmp_path / "box.h5drm", stations), stations, sides=(0,)) < EXACT


@pytest.mark.parametrize("at", [(0.0, 0.0), (0.5, 0.5)], ids=["at a corner", "in the middle"])
def test_a_column_with_one_station_at_each_level(tmp_path, at):
    """The box has no extent along x and y. Only the bottom is fixed."""
    stations = (np.array([[*at, -4.0], [*at, -5.0]]), np.array([True, False]))
    model = _Model()
    model.grid([0, 1], [0, 1], np.arange(-8, 1, 1))
    for a, c in itertools.product(((1, 0), (1, 1), (0, 1)), range(-8, 1)):
        ops.equalDOF(model.node((0, 0, c)), model.node((*a, c)), 1, 2, 3)
    assert model.translation_error(_write_translation(tmp_path / "box.h5drm", stations), stations, sides=()) < EXACT


@pytest.mark.parametrize("unit, scale, crd_scale",
                         [(1e-3, 1e3, 1.0), (1e3, 1e-3, 1.0), (1e-3, 10.0, 100.0), (1.0, -1.0, 1.0)],
                         ids=["km", "mm", "km, both scales", "mirrored"])
def test_a_scale_in_the_matrix(tmp_path, unit, scale, crd_scale):
    """The file in km or mm, the model in metres: T may hold the scale, or half of it, or a mirror."""
    xyz, inner = _stations(4, 1)
    path = _write_translation(tmp_path / "box.h5drm", (xyz * unit, inner))
    T = np.diag([scale, abs(scale), abs(scale)])
    model = _Model()
    model.soil(8, 2)
    _row((2, 4), 0)(model)
    assert model.translation_error(path, (xyz, inner), (crd_scale, 1e-3, 1, *T.ravel(), 0.0, 0.0, 0.0)) < EXACT


def test_a_footing_on_the_layer_moves_as_in_a_larger_box(tmp_path):
    """A shear pulse, twice: the layer under the footing, and a larger box with the footing inside. What is
    inside the first box moves alike; at the rim of the first box little but the free field is left."""
    runs = []
    for a in (4, 6):
        path = _write_wave(tmp_path / f"box{a}.h5drm", a, 2)
        model = _Model()
        model.soil(12, 2)
        _row((2, 4), 0)(model)
        runs.append(model.run(path, steps=50)[2])
    inside = [t - 1 for k, t in model.tag.items() if max(abs(k[1]), abs(k[2]), -k[3]) <= 4 and k[3] <= 0]
    outside = [t - 1 for k, t in model.tag.items() if max(abs(k[1]), abs(k[2]), -k[3]) >= 8]
    peak = np.abs(runs[1][:, inside]).max()
    assert peak > 1.5 * AMP
    assert np.abs(runs[0][:, inside] - runs[1][:, inside]).max() < 0.02 * peak
    assert np.abs(runs[0][:, outside]).max() < 0.03 * peak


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
    path = _write_wave(tmp_path / "box.h5drm", a, h)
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
    path = _write_wave(tmp_path / "box.h5drm", 4, 1)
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
        path = _write_wave(tmp_path / f"box{unit:g}.h5drm", 4, 1, unit)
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
        path = _write_wave(tmp_path / f"box{len(runs)}.h5drm", 4, 1, unit, R[:, 0])
        model = _Model(unit=unit, R=R, x0=x0)
        model.soil(8, 2)
        loose = [t - 1 for t in model.solid((4.2, 4.2, 0.01), 1.0, body="loose")]
        F, _, U = model.run(path)
        assert not F[:, loose].any()
        runs.append(U @ R)
    assert np.abs(runs[0]).max() > 0.5 * AMP * unit
    assert np.abs(runs[0] - runs[1]).max() < 1e-6 * np.abs(runs[0]).max()


@pytest.mark.parametrize("e, half", [(2.0, 8), (1.5, 7.5)])
def test_the_order_of_the_elements_does_not_matter(tmp_path, e, half):
    path = _write_wave(tmp_path / "box.h5drm", 4, 1)
    loads = []
    for reverse in (False, True):
        model = _Model()
        model.soil(half, e, reverse)
        F, _, _ = model.run(path, steps=20)
        loads.append({k: F[:, t - 1] for k, t in model.tag.items()})
    peak = max(np.abs(f).max() for f in loads[0].values())
    assert peak > 0
    assert max(np.abs(loads[0][k] - loads[1][k]).max() for k in loads[0]) < 1e-12 * peak


def _one_step(path, h, e, half, extra):
    _write_wave(path, 4, int(h), 1e3 if extra == "millimetres" else 1.0)
    model = _Model()
    model.soil(float(half), float(e))
    if extra == "loose":
        model.solid((4.5, -0.5, 0.01), 1.0, body="loose")
    if extra == "beam":
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        ends = []
        for x in (4, 6):
            ends.append(10000 + x)
            ops.node(ends[-1], x, 0, 0, "-ndf", 6)
            ops.equalDOF(model.node((x, 0, 0)), ends[-1], 1, 2, 3)
            ops.fix(ends[-1], 0, 0, 0, 1, 1, 1)
        ops.geomTransf("Linear", 1, 0, 0, 1)
        ops.element("elasticBeamColumn", 1, *ends, 0.1, 3e10, 1e10, 1e-3, 1e-3, 1e-3, 1)
    model.run(path, steps=1)
    ops.wipe()


@pytest.mark.parametrize("h, e, half, extra, found, fallback, warning", [
    (1, 2.0, 8, "", 76, 76, ""),
    (1, 1.5, 7.5, "", 148, 148, ""),
    (2, 2.0, 8, "", 76, 0, ""),
    (2, 2.0, 8, "millimetres", 0, 0, "gives NO load"),
    (1, 2.0, 8, "loose", 76, 76, "1 element(s) with nodes on both sides of the DRM layer"),
    (2, 2.0, 8, "beam", 76, 0, "1 element(s) across the DRM layer have nodes with a number of DOF other than 3"),
], ids=["coarse mesh", "no node matched", "matched mesh", "scale forgotten", "loose brick", "beam with 6 DOF"])
def test_the_log_counts_and_warns(tmp_path, h, e, half, extra, found, fallback, warning):
    """In a process of its own: the log goes through the buffer of std::cout."""
    r = subprocess.run([sys.executable, __file__, str(tmp_path / "box.h5drm"), str(h), str(e), str(half), extra],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr[-2000:]
    log = r.stdout + r.stderr
    assert f"Found  {found} elements on DRM boundary" in log
    assert (f"in {fallback} element(s) across the layer" in log) == (fallback > 0)
    assert ("nearest-station fallback" in log) == (fallback > 0)
    assert log.count("WARNING H5DRM pattern") == (1 if warning else 0)
    assert warning in log


if __name__ == "__main__":
    _one_step(*sys.argv[1:])
