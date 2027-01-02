"""#1733: a dry body and a two-phase body in one grid (explicit mode, route S).

Two-phase particles took their strain from v1, the grid velocity after the pressure, and dry particles in the same
step took it from v**, the projection of the new particle velocities. Where the two kinds share nodes that feeds
energy in at every step size: a dry elastic layer on a saturated one shook itself apart. Every particle of such a step
takes v1 now (interface 7c (2), Ladruno_implementation/1733_mpm_dry_on_saturated.md).

- the theory: the step as a matrix (mpm_mixed_step_reference.py); only v1 for all has no eigenvalue above 1
- one step of the program against that matrix: mixed models take v1 everywhere, also far from the water; models with
  two-phase bodies only keep v1, models without any keep v**
- the numbers of pure models after 200 steps, recorded before the change
- small blocks with a random start velocity, and the column of the issue: no growth, and the settlement by hand
- the same with a plate, a traction and the motion of the base
"""
from __future__ import annotations

import math
import random
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import mpm_mixed_step_reference as R  # noqa: E402

pytestmark = pytest.mark.zone_a

KF, PORO, RHO, NU = 2.2e6, 0.3, 2.0, 0.2
KINDS = ("dry on wet", "wet on dry", "side by side")


@pytest.fixture
def ops():
    try:
        from _testbed import ops as o
    except Exception as exc:  # pragma: no cover - environment
        pytest.skip(f"opensees module not importable: {exc}")
    if not hasattr(o, "mpm"):
        pytest.skip("this opensees build has no `mpm` command")
    yield o
    o.wipe()


def _get(ops, field):
    return np.array(ops.mpm("particleData", field), float)


def _vmax(ops):
    return float(np.abs(_get(ops, "v")).max())


def _pencil(ops):
    return float(ops.mpm("criticalTimeStep", "drainedPencil"))


def _run(ops, n, dt):
    """True when the n steps were taken"""
    try:
        return ops.mpm("analyze", n, dt) == 0
    except Exception:
        return False


def _two_boxes(ops, lower, upper, h, cells, basis, wet, E, k=1e-4, origin=None, fluid_body=True):
    """two elastic boxes ((lo), (hi)), body 1 and body 2; `wet`: the numbers of the two-phase ones; E: per body"""
    nd = len(cells)
    ops.wipe()
    ops.model("basic", "-ndm", nd, "-ndf", nd)
    ops.mpm("grid", 1, "-origin", *(origin or [0.0] * nd), "-h", h, "-cells", *cells, "-basis", basis)
    ops.mpm("mode", "explicit")
    for b, (lo, hi) in ((1, lower), (2, upper)):
        ops.nDMaterial("ElasticIsotropic", b, E[b - 1], NU, RHO)
        ops.mpm("body", b, "box", *lo, *hi, "-ppc", 2, "-mat", b, "-rho", RHO)
    for b in wet:
        ops.mpm("twoPhase", b, "-Kf", KF, "-poro", PORO, "-rhoF", 1.0, "-perm", *[k] * nd,
                *(["-fluidBody", *[0.0] * nd] if basis == "bspline2" and fluid_body else []))


def _rollers(ops, nd):
    for s in "xyz"[:nd - 1]:
        ops.mpm("fix", s + "min", s)
        ops.mpm("fix", s + "max", s)
    ops.mpm("fix", "xyz"[nd - 1] + "min", "xyz"[:nd])


# ---- the theory -------------------------------------------------------------------------------------------------------
@pytest.mark.parametrize("nd, cells, wet, split, near", [(2, 4, 2, 1.0135, 1.0), (2, 14, 2, 1.0028, 1.0004),
                                                         (3, 4, 2, 1.0135, 1.0)])
def test_only_one_velocity_for_all_has_no_growing_motion(nd, cells, wet, split, near):
    """Dry on wet, 0.499 of the pencil: growth per step of the worst motion for the four rules."""
    s = R.column(nd, cells, wet)
    g = {r: s.growth(0.499, r) for r in R.RULES}
    assert g["v1"] <= 1.0 + 1e-8, g
    assert g["split"] > split and g["v2"] > split, g
    assert g["near"] > near or near == 1.0, g                 # the local rule moves the mismatch, a taller dry part shows it
    for f in (0.05, 0.1, 0.2):                                  # a smaller step does not help the old rule
        assert s.growth(f, "v1") <= 1.0 + 1e-8 and s.growth(f, "split") > 1.0 + 1e-5, f


def test_random_blocks_have_no_growing_motion_up_to_0707_of_the_pencil():
    rng, n, old = random.Random(7), 0, 0
    while n < 25:
        try:
            s, flip, text = R.random_block(rng)
        except np.linalg.LinAlgError:                           # refused by the program too
            continue
        n += 1
        old += s.growth(0.499, "split", flip) > 1.0 + 2e-6
        for f in (0.2, 0.499, 0.707):
            assert s.growth(f, "v1", flip) <= 1.0 + 1e-6, (text, f, flip)
    assert old >= 2                                             # the blocks are of the kind that the old rule shakes


# ---- one step of the program against the matrix ----------------------------------------------------------------------
ONE_STEP = [(nd, b, kind) for nd, b in ((2, "gimp"), (2, "linear"), (2, "bspline2"), (3, "gimp"))
            for kind in ("dry on wet", "wet on dry", "dry far away", "all wet", "all dry")]


@pytest.mark.parametrize("nd, basis, kind", ONE_STEP, ids=["%dD-%s-%s" % (a, b, c.replace(" ", "-")) for a, b, c in ONE_STEP])
def test_which_velocity_makes_the_strain(ops, nd, basis, kind):
    """The second step of two blocks with a random velocity, away from the grid's faces. The first step makes the stress
    and the pore pressure; the state after it goes into the matrix. `small`, so that the new stress is the old one
    + dt D B v with the weights and volumes of the start."""
    h, o = 0.1, 3
    w = 4 if basis == "bspline2" else 2                         # cells across; two are too few for a pressure on bspline2
    gap = 3 if kind == "dry far away" else 0
    lo = ([0.0] * nd, [w * h] * (nd - 1) + [3 * h])
    up = ([0.0] * (nd - 1) + [(3 + gap) * h], [w * h] * (nd - 1) + [(6 + gap) * h])
    wet = {"dry on wet": (1,), "wet on dry": (2,), "dry far away": (1,), "all wet": (1, 2), "all dry": ()}[kind]
    E, k = (4e4, 1.3e4), 1e-3
    _two_boxes(ops, lo, up, h, [w + 2 * o] * (nd - 1) + [6 + gap + 2 * o], basis, wet, E, k, [-o * h] * nd, False)
    ops.mpm("kinematics", "small")
    ops.mpm("gravity", *[0.0] * nd)
    if not wet:                                                 # the cutoff of a two-phase step, so that one matrix fits all
        ops.mpm("massCutoff", 5e-2)
    body = _get(ops, "body")
    is_wet = np.isin(body, wet)
    rng = random.Random(3)
    ops.mpm("particleVelocity", *[1e-3 * rng.uniform(-1, 1) for _ in range(nd * len(body))])
    dt = 0.25 * _pencil(ops)
    assert _run(ops, 1, dt)
    v, sig = _get(ops, "v"), _get(ops, "sig")
    p = _get(ops, "p")[is_wet] if wet else np.zeros(0)
    ref = R.MixedStep(_get(ops, "x").reshape(-1, nd), h, h / 4, basis, is_wet, np.where(body == 1, *E), nu=NU, rho=RHO,
                      Kf=KF, n=PORO, k=k)
    assert _run(ops, 1, dt)
    d_sig = (_get(ops, "sig") - sig).reshape(-1, ref.nv)
    out = {r: ref.step(dt, r, v[:, None], sig[:, None], p[:, None]) for r in ("v1", "v2")}
    want = {r: (q[1][:, 0] - sig).reshape(-1, ref.nv) for r, q in out.items()}
    size = np.abs(want["v1"]).max()
    rule, other = ("v1", "v2") if wet else ("v2", "v1")
    for name, part in (("two-phase", is_wet), ("dry", ~is_wet)):
        if part.any():
            assert np.abs(want[other] - want[rule])[part].max() > 1e-3 * size, name          # the two are not the same
            off = np.abs(d_sig - want[rule])[part].max() / size
            assert off < 1e-8, "%s particles do not take %s: the stress of the step is %.1e off" % (name, rule, off)
    assert np.abs(_get(ops, "v") - out[rule][0][:, 0]).max() < 1e-12 * np.abs(v).max()


# ---- models of one kind keep their numbers ------------------------------------------------------------------------------
# sum of |v|, |sigma'| and |p| over the particles after 200 steps, recorded on the program before the change
RECORDED = {
    ("wet", "gimp"): [0.06206824462284507, 302.07404554818373, 2426.5884060717995],
    ("dry", "gimp"): [6.633178453916318, 1298.2996802066723],
    ("dry with a traction", "gimp"): [14.07407744412336, 2851.252390631686],
    ("wet", "bspline2"): [0.1556625381580513, 534.5135608093955, 2366.185805909373],
    ("dry", "bspline2"): [7.216498662697807, 1353.6190650851672],
    ("dry under a plate", "bspline2"): [14.024085488864113, 2728.4754276809253],
}


@pytest.mark.parametrize("basis", ["gimp", "bspline2"])
@pytest.mark.parametrize("kind", ["wet", "dry", "dry with a traction"])
def test_models_of_one_kind_keep_their_numbers(ops, kind, basis):
    if (kind, basis) == ("dry with a traction", "bspline2"):
        kind = "dry under a plate"                                # no traction on a B-spline face
    got = _pure(ops, kind, basis)
    assert got == pytest.approx(RECORDED[kind, basis], rel=1e-8, abs=1e-9)


def _pure(ops, kind, basis):
    h = 0.25
    top = kind in ("dry with a traction", "dry under a plate")
    _two_boxes(ops, ((0.0, 0.0), (1.0, 1.0)), ((0.0, 1.0), (1.0, 2.0)), h, (4, 8 if top else 10), basis,
               (1, 2) if kind == "wet" else (), (4e4, 2e4))
    _rollers(ops, 2)
    ops.mpm("gravity", 0.0, -9.81)
    if kind == "dry with a traction":
        ops.mpm("traction", "q", "ymax", 0.0, 1.0, 1.0, 2.0, 3.0, -20.0)
    if kind == "dry under a plate":
        ops.mpm("plate", "ymax", 20.0)
    assert _run(ops, 200, 2.5e-4)
    return [float(np.abs(_get(ops, f)).sum()) for f in ("v", "sig")] + (
        [float(np.abs(_get(ops, "p")).sum())] if kind == "wet" else [])


# ---- no growth ----------------------------------------------------------------------------------------------------------
def _quarters(ops, steps, dt, every=5):
    """largest velocity in the quarters of the run; None when a step was refused"""
    out = [0.0] * 4
    for i in range(0, steps, every):
        if not _run(ops, every, dt):
            return None
        out[4 * i // steps] = max(out[4 * i // steps], _vmax(ops))
    return out


@pytest.mark.parametrize("nd, basis", [(2, "gimp"), (2, "linear"), (2, "bspline2"), (3, "gimp")])
@pytest.mark.parametrize("kind", KINDS)
def test_small_blocks_do_not_grow(ops, kind, nd, basis):
    """Two elastic blocks with a random velocity of 1 mm/s, no gravity, 0.499 of the pencil."""
    h, sp = 0.1, basis == "bspline2"
    w, tall = (3 if sp else 2), (6 if nd == 2 else 4)
    ax = 0 if kind == "side by side" else nd - 1
    size = [w * h] * nd
    size[ax] = tall * h
    mid, start = list(size), [0.0] * nd
    mid[ax] = start[ax] = tall * h / 2
    # the stiffness and permeability at which the old rule grew on this basis
    E, k = ((4e3, 4e4), 1e-2) if sp else ((4e4, 4e4), 1e-4)
    wet = (2,) if kind == "wet on dry" else (1,)
    cells = [round(s / h) for s in size]
    _two_boxes(ops, ([0.0] * nd, mid), (start, size), h, cells[:-1] + [cells[-1] + 2], basis, wet,
               E if wet == (1,) else E[::-1], k, fluid_body=False)
    _rollers(ops, nd)
    ops.mpm("gravity", *[0.0] * nd)
    rng = random.Random(3)
    ops.mpm("particleVelocity", *[1e-3 * rng.uniform(-1, 1) for _ in range(len(_get(ops, "v")))])
    q = _quarters(ops, 2000 if nd == 2 else 800, 0.499 * _pencil(ops))
    assert q is not None, "a step was refused"
    assert q[3] < 1.02 * q[1], q


# 3 m on 3 m, elastic, the own weight at once. By hand, no drainage in this time: M = E (1 - nu) / ((1 + nu)(1 - 2 nu)),
# the two-phase layer with M + K_f / n. The pair of numbers is (E below, E above)
def _by_hand(E, wet):
    M = [e * (1 - NU) / ((1 + NU) * (1 - 2 * NU)) + (KF / PORO if b in wet else 0.0) for b, e in ((1, E[0]), (2, E[1]))]
    g, H = RHO * 9.81, 3.0
    return (g * H * H + g * H * H / 2) / M[0] + g * H * H / 2 / M[1]


COLUMN = [(2, "gimp", (4e4, 2e4), (1,)), (2, "gimp", (4e4, 4e4), (1,)), (2, "bspline2", (4e4, 2e4), (1,)),
          (2, "gimp", (4e4, 2e4), (2,)), (2, "bspline2", (4e4, 2e4), (2,)),
          (3, "gimp", (4e4, 2e4), (1,)), (3, "bspline2", (4e4, 2e4), (1,))]


def _column(ops, nd, basis, E, wet, top=0):
    h = 0.5
    one = [1.0] * (nd - 1)
    _two_boxes(ops, ([0.0] * nd, one + [3.0]), ([0.0] * (nd - 1) + [3.0], one + [6.0]), h, [2] * (nd - 1) + [12 + top],
               basis, wet, E)
    _rollers(ops, nd)
    ops.mpm("gravity", *[0.0] * (nd - 1), -9.81)


@pytest.mark.parametrize("nd, basis, E, wet", COLUMN,
                         ids=["%dD-%s-%g-on-%g-%s" % (a, b, E[1] / 1e3, E[0] / 1e3, "dry-on-wet" if w == (1,) else "wet-on-dry")
                              for a, b, E, w in COLUMN])
def test_the_column_of_the_issue_comes_to_rest(ops, nd, basis, E, wet):
    _column(ops, nd, basis, E, wet)
    dt, T = 0.45 * _pencil(ops), 4.0 if nd == 2 else 1.0
    steps = 4 * round(T / dt / 20) * 5
    top0 = _get(ops, "x")[nd - 1::nd].max()
    v, y = [0.0] * 4, []
    for i in range(0, steps, 5):
        assert _run(ops, 5, dt), "a step was refused at %.2f s; largest velocity %s" % (i * dt, v)
        v[4 * i // steps] = max(v[4 * i // steps], _vmax(ops))
        if 2 * i >= steps:
            y.append(top0 - _get(ops, "x")[nd - 1::nd].max())
    assert v[3] < v[1] < v[0], v
    w = np.sin(np.pi * (np.arange(len(y)) + 0.5) / len(y)) ** 2      # the column still swings: a mean that fades in and out
    assert float(w @ y / w.sum()) == pytest.approx(_by_hand(E, wet), rel=0.05), v


@pytest.mark.parametrize("load", ["plate", "traction", "base"])
def test_loads_on_a_dry_layer_do_not_make_it_grow(ops, load):
    """1.5 m dry on 1.5 m saturated, 1 s."""
    _two_boxes(ops, ((0.0, 0.0), (1.0, 1.5)), ((0.0, 1.5), (1.0, 3.0)), 0.25, (4, 12 + 3 * (load == "base")), "gimp", (1,),
               (3e4, 3e4))
    _rollers(ops, 2)
    ops.mpm("gravity", 0.0, -9.81)
    if load == "plate":
        ops.mpm("plate", "ymax", 20.0)
    if load == "traction":
        ops.mpm("traction", "q", "ymax", 0.0, 3.0, 1.0, 3.0, 0.0, -20.0)
    if load == "base":
        ops.timeSeries("Trig", 9, 0.0, 10.0, 0.2)
        ops.mpm("baseAcceleration", "x", 9, "-factor", 2.0)
    dt = 0.48 * _pencil(ops)
    q = _quarters(ops, 4 * round(1.0 / dt / 20) * 5, dt)
    assert q is not None, "a step was refused"
    assert q[3] < q[1] < q[0], q


if __name__ == "__main__":                                       # print RECORDED of the build in use
    from _testbed import ops as _o
    for _b in ("gimp", "bspline2"):
        for _k in ("wet", "dry", "dry with a traction" if _b == "gimp" else "dry under a plate"):
            print('    (%r, %r): %r,' % (_k, _b, _pure(_o, _k, _b)))
