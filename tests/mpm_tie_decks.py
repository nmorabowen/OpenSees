"""The level sites and the slope of test_ladruno_mpm_tie.py (#1669): decks A to E, and how their results are measured.

A deck is a layer of height H on a base that is fixed in every direction. Its sides are tied: `mpm tie x`, or `xy` in 3D.

  weight    30 steps that ramp gravity and 20 more, each of 10 s, Newmark 1.0 / 0.5625, `mpm flip 0`: it ends at rest
  shaking   `mpm baseAcceleration` with a(t) = peak g sin(2 pi f t) and ramps of 0.5 s at both ends, Newmark 0.5 / 0.25,
            `mpm flip 1`

What `run` returns:

  X                the first positions, as seeded
  weight, end      positions, velocities and stresses at the end of each stage
  settlement, mm   how far the uppermost particle row went down since the end of the weight (its mean)
  sideways, m      the same row, along the axis that is shaken
  surface, m/s     per axis, the largest |mean velocity of that row| over the steps
  sigma_h, tau     means over the two rows beside H / 2 at the end
"""
from __future__ import annotations

import math

import numpy as np

GRAVITY, RHO, PPC = 9.81, 2000.0, 2
G, NU = 8.0e7, 1.0 / 3.0                                 # shear waves of 200 m/s
E, K = 2.0 * G * (1.0 + NU), 2.0 * G * (1.0 + NU) / (3.0 * (1.0 - 2.0 * NU))
CONE = math.sqrt(2.0 / 3.0) / 3.0                        # DruckerPrager's rho for a slope of 1 in the p-q plane


def friction(cohesion, slope=0.9, contraction=0.0):
    """`DruckerPrager`: q <= slope p + cohesion. contraction: the volume lost per unit of plastic shear strain"""
    return ("DruckerPrager", K, G, cohesion, slope * CONE, -contraction * CONE, *[0.0] * 6, RHO)


def no_friction(q):
    return ("LadrunoJ2", K, G, "-iso", "voce", q, 0.0, 0.0, 0.0)


ELASTIC = ("ElasticIsotropic", E, NU)
SLOPE = math.radians(12.0)
LEVEL = dict(H=20.0, h=2.0, g=(0.0, -GRAVITY), dt=0.02)
INCLINED = dict(H=8.0, h=1.0, g=(GRAVITY * math.sin(SLOPE), -GRAVITY * math.cos(SLOPE)), dt=0.01)
DECKS = {
    "A": dict(LEVEL, soil=friction(2.0e3), peak=0.15, shaken=5.0, T=6.0),
    "B": dict(LEVEL, soil=no_friction(1.0e5), peak=0.3, shaken=5.0, T=6.0),
    "C": dict(INCLINED, soil=no_friction(6.0e4), peak=0.3, shaken=10.0, T=10.5),
    "D": dict(LEVEL, soil=friction(2.0e3, contraction=0.1), peak=0.15, shaken=10.0, T=11.0),
    "E": dict(LEVEL, soil=friction(2.0e3, contraction=0.1), peak=0.2, shaken=15.0, T=16.0),
    # T7: the slope of C in elastic soil, its weight alone
    "slope": dict(INCLINED, soil=ELASTIC),
    # T16: friction soil without change of volume, shaken until its lateral stress is the vertical one
    "closed": dict(LEVEL, soil=friction(100.0), peak=0.2, shaken=15.0, T=16.0),
    # T17: an initial stress in elastic soil acts as a loss of volume; its weight alone
    "volume": dict(LEVEL, soil=ELASTIC, stress=0.005 * (K + 4.0 * G / 3.0)),
    # the explicit step has no weight stage: the stress of the weight is there from the start, which needs elastic soil
    "explicit": dict(LEVEL, soil=ELASTIC, peak=0.3, shaken=5.0, T=0.6, dt=2.0e-3),
}


def _record(d, f):
    """The values of a Path with the steps of the deck; two more points, because a Path is 0 at its last one"""
    t = d["dt"] * np.arange(int(round(d["T"] / d["dt"])) + 3)
    ramp = np.clip(np.minimum(t / 0.5, (d["shaken"] - t) / 0.5), 0.0, 1.0)
    return (d["peak"] * GRAVITY * np.sin(2.0 * math.pi * f * t) * ramp).tolist()


def field(ops, name, n):
    return np.array([float(q) for q in ops.mpm("particleData", name)]).reshape(-1, n)


def tie(ops, axes):
    """The one place where the decks join their sides"""
    ops.mpm("tie", axes)


def solver(ops, driver, gamma, beta):
    """Newmark's numbers and the tolerance of each driver"""
    if driver == "explicit":
        return
    if driver.startswith("mf"):
        ops.mpm("solver", "matrixFree", "-tol", 1.0e-10, "-maxIter", 100, "-newmark", gamma, beta)
        return
    ops.wipeAnalysis()
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.test("NormDispIncr", 1.0e-12, 100)
    ops.algorithm("Newton")
    if driver == "quasiStatic":
        ops.integrator("LoadControl", 10.0)
        ops.analysis("Static")
    else:
        ops.integrator("Newmark", gamma, beta)
        ops.analysis("Transient")


def build(ops, d, cells=1, basis="gimp", fbar=False, driver="mfImplicit", ties="x", held="", shift=None, light=None):
    """The layer before its first step. cells: along x, or (x, y) in 3D. ties: the tied axes. held: the horizontal axes
    with their normal fixed on both faces. shift: added to the first positions, a row per particle. light: what
    `mpm emptyNodes` does with nodes of little mass. A step that fails is not cut (`mpm cut 2 0`), it raises: a cut step
    alone makes two lengths differ by 1 %."""
    plan = (cells,) if isinstance(cells, int) else tuple(cells)
    nd, H, h = len(plan) + 1, d["H"], d["h"]
    size = [n * h for n in plan] + [H]
    ops.wipe()
    ops.model("basic", "-ndm", nd, "-ndf", nd)
    ops.nDMaterial(d["soil"][0], 1, *d["soil"][1:])
    ops.mpm("grid", 1, "-origin", *[0.0] * nd, "-h", h, "-cells", *plan, int(round(H / h)) + 1, "-basis", basis)
    if driver != "explicit":
        ops.mpm("mode", "quasiStatic" if driver.endswith("uasiStatic") else "implicit",
                *(["-matrixFree"] if driver.startswith("mf") else []))
    if shift is None:
        ops.mpm("body", 1, "box", *[0.0] * nd, *size, "-ppc", PPC, "-mat", 1, "-rho", RHO)
    else:
        s = h / PPC
        for k, i in enumerate(np.ndindex(*[int(round(q / s)) for q in size])):
            x = s * (np.array(i) + 0.5) + shift[k]
            ops.mpm("particle", k + 1, 1, 1, RHO, s ** nd, "-x", *x.tolist(), "-lp", *[0.5 * s] * nd)
    if fbar:
        ops.mpm("antiLocking", "fbar")
    tie(ops, ties)
    for a in held:
        ops.mpm("fix", a + "min", a)
        ops.mpm("fix", a + "max", a)
    ops.mpm("fix", "xyz"[nd - 1] + "min", "xyz"[:nd])
    ops.mpm("gravity", d["g"][0], *[0.0] * (nd - 2), d["g"][1])
    if driver == "explicit":
        ops.mpm("stress", 1, "geostatic", H, RHO, GRAVITY, 0.5)
        return nd
    if "stress" in d:
        ops.mpm("stress", 1, "uniform", *[d["stress"]] * nd, *[0.0] * (2 * nd - 3))
    ops.timeSeries("Path", 7, "-time", 0.0, 300.0, 1.0e9, "-values", 0.0, 1.0, 1.0)
    ops.mpm("timeSeries", 7)
    ops.mpm("cut", 2.0, 0)
    if light:
        ops.mpm("emptyNodes", light)
    ops.mpm("flip", 0.0)
    solver(ops, driver, 1.0, 0.5625)
    return nd


def _state(ops, nd):
    return dict(x=field(ops, "x", nd), v=field(ops, "v", nd), sig=field(ops, "sig", 3 * nd - 3))


def run(ops, deck, cells=1, basis="gimp", fbar=False, driver="mfImplicit", shaken="x", steps=None, **kw):
    """One deck, from its weight to the end of its shaking. shaken: the axes with a record, 2 Hz along the first one and
    2.6 Hz along the second. steps: stop after so many steps of the shaking; 0 is the weight alone."""
    d = DECKS[deck]
    nd = build(ops, d, cells, basis, fbar, driver, **kw)
    X = field(ops, "x", nd)
    z = X[:, -1]
    top, mid = z > z.max() - 1.0e-6, abs(z - 0.5 * d["H"]) < 0.5 * d["h"]
    row = np.round(z * PPC / d["h"] - 0.5).astype(int)
    if driver != "explicit":
        ops.mpm("analyze", 50, 10.0)
        ops.loadConst("-time", 0.0)
        ops.mpm("flip", 1.0)
    r = dict(X=X, top=top, mid=mid, row=row, weight=_state(ops, nd))
    n = int(round(d.get("T", 0.0) / d["dt"])) if steps is None else steps
    if n:
        solver(ops, driver, 0.5, 0.25)
        for k, a in enumerate(shaken):
            ops.timeSeries("Path", 21 + k, "-dt", d["dt"], "-values", *_record(d, (2.0, 2.6)[k]))
            ops.mpm("baseAcceleration", a, 21 + k)
        v = []
        for _ in range(n):
            ops.mpm("analyze", 1, d["dt"])
            v.append(field(ops, "v", nd)[top].mean(0))
        r["surface"] = np.abs(v).max(0)
    end = r["end"] = _state(ops, nd)
    moved, a = (end["x"] - r["weight"]["x"])[top].mean(0), "xy".index(shaken[0])
    r.update(settlement=-1.0e3 * moved[-1], sideways=moved[a], along=a, sigma_h=end["sig"][mid, a].mean(),
             tau=end["sig"][mid, 2 if nd == 2 else 5 - a].mean(), retries=int(ops.mpm("info", "retries")))
    return r


def numbers(r):
    """The five numbers of the reference table"""
    return np.array([r["settlement"], r["sideways"], r["surface"][r["along"]], r["sigma_h"], r["tau"]])


def rows(r, name="sig"):
    """A field at the end, one array per particle row"""
    return [r["end"][name][r["row"] == k] for k in range(r["row"].max() + 1)]


def row_spread(r, name="sig"):
    """The largest difference between two particles of one row, over the largest value of the field"""
    return max(np.ptp(q, axis=0).max() for q in rows(r, name)) / np.abs(r["end"][name]).max()
