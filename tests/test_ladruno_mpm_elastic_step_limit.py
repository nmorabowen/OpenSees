"""#1615, #1656, #1459: the step limit of route S (explicit u-p) comes from the elastic stiffness of now.

Until 2027-01-01 the limit was s times the drained pencil of the particles' current tangents, made once and kept for up to
100 steps. It missed a soil that gets stiffer after that (an update, a stage, a load), and the softer tangent of a point
that flows or is open, which is elastic again as soon as the strain turns. Runs went on far above their limit with return
code 0. Now every particle has its elastic stiffness at the committed stress, and the limit is made anew when that rises.

The measure in this file is `by_hand`: a dense pencil in numpy (GIMP and bspline2, 2D and 3D), with K and G of every particle
from the formulas of the laws and the stresses of the run. It shares no code with the program. `edge` then asks the run itself: a
step of 1.06 times s x that limit is refused and changes nothing, a step of 0.98 times it is taken. (1.05 is allowed: a
rise of the stiffness of 10 % makes no new limit.) The results are compared with a run with a tenth of the step.

* every law, in both stages, after an update up and down: limit = by hand; the same after save, restore and reset;
* the faults: an update and back, small strain at rest, Msf, a load that rises, `mpm stage`, a tension cut-off, 3D;
* what the message says, and what it does not say;
* several bodies and Parameters; a finite element in the same Parameter; the same value again; mode A;
* LadrunoSANISAND: its first step after an update has the new stiffness, in all three schemes, in MPM and in an element.

The file takes four to ten minutes; five long runs (2200 steps, 30 to 210 s each on Linux) are slow rows.
"""
from __future__ import annotations

import itertools
import math
import re
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
from mpm_twophase_reference import OGrid, bmat, bspline2_1d, gimp1  # noqa: E402

pytestmark = pytest.mark.zone_a

K0, G0 = 5555.6, 4166.7                       # E 1e4, nu 0.2
HS = (35.0e3, 35.0e3, 105.0e3, 0.5, 10.0)     # E50, Eoed, Eur, m, c
SAN = (264.32, 0.3129, 0.6944, 1.3309, 0.71, 0.027, 0.83, 0.45, 101.0, 0.005, 1.3, 0.968, 3.5, 0.05, 5.75, 12.5, 1100.0, 2.0)
SCHEMES = {"scheme 1": (1, 0), "scheme 2": (2, 2), "scheme 129": (129, 0)}      # IntScheme, TanType
KINDS = ["elastic", "DP elastic", "DP plastic", "DP pressure", "J2 elastic", "J2 plastic", "HS stage 0", "HS stage 0 phi 20",
         "HS stage 1", "HS small stage 1"] + ["SANISAND %s stage %d" % (s, i) for s in SCHEMES for i in (0, 1)]
kinds = pytest.mark.parametrize("kind", KINDS)
SAN1 = [k for k in KINDS if k.startswith("SANI") and k.endswith("1")]


@pytest.fixture(scope="module")
def ops():
    from _testbed import ops as o
    if not hasattr(o, "mpm"):
        pytest.skip("this opensees build has no `mpm` command")
    yield o
    o.wipe()


# --------------------------------------------------------------------------- #
#  The limit by hand                                                            #
# --------------------------------------------------------------------------- #
def stresses(ops, nd):
    s = np.array(ops.mpm("particleData", "sig")).reshape(-1, 3 if nd == 2 else 6)
    T = np.zeros((len(s), 3, 3))
    for k, (i, j) in enumerate(((0, 0), (1, 1), (0, 1)) if nd == 2 else ((0, 0), (1, 1), (2, 2), (0, 1), (1, 2), (0, 2))):
        T[:, i, j] = T[:, j, i] = s[:, k]
    if nd == 2:
        T[:, 2, 2] = ops.mpm("particleData", "sigZZ")
    return T


def elastic(E, nu):
    return E / 3 / (1 - 2 * nu), E / 2 / (1 + nu)


def moduli(ops, d):
    """K and G of every particle from the formula of its law: numbers d, stress and strain of now."""
    law, T = d["law"], stresses(ops, d["nd"])
    one, p = np.ones(len(T)), -np.trace(T, axis1=1, axis2=2) / 3
    if law == "const":                                            # elastic, LadrunoJ2, DruckerPrager in stage 0 and 2
        return d["K"] * one, d["G"] * one
    if law == "DP walk":                                          # right after the walk to stage 1
        f = np.sqrt(1 + np.maximum(p, 0) / d["patm"])
        return d["K"] * f, d["G"] * f
    if law == "HS":
        nu, phi = d["nu"], math.radians(d["phi"])
        G = d["Eur"] / 2 / (1 + nu) * one
        if d["stage"] == 0:
            k0 = max(.15, 1 - math.sin(phi))
            nu = max(nu, min(.49, k0 / (1 + k0)))
        else:
            a = d["c"] / math.tan(phi)
            s3 = np.maximum(-np.linalg.eigvalsh(T)[:, 2] + a, .1)
            G = np.maximum(G, d["G0"]) * (s3 / (100. + a)) ** d["m"]
        return G * 2 * (1 + nu) / 3 / (1 - 2 * nu), G
    G = d["G0"] * 101. * (2.97 - d["e"]) ** 2 / (1 + d["e"]) * one   # LadrunoSANISAND: the void ratio of its input, not the one of now
    if d["stage"]:
        G = G * np.sqrt(np.maximum(p, 1.01e-2) / 101.)
    return 2 / 3 * (1 + d["nu"]) / (1 - 2 * d["nu"]) * G, G


def support(grid, x, lp, basis, fix):
    """{node: [W, grad W, S'_c, grad S'_c]} of a particle. On a B-spline grid a ghost behind a held face adds to its mirror node,
    with the opposite sign in the held components (mpm_twophase_interface.md, P9); S'_c is the one of component c."""
    nd, axes = grid.ndm, []
    for a in range(nd):
        e, i0 = {}, math.floor((x[a] - grid.x0[a]) / grid.h)
        for i in range(i0 - 2, i0 + 4):
            r = x[a] - grid.x0[a] - i * grid.h
            S, dS = gimp1(r, grid.h, lp[a]) if basis == "gimp" else bspline2_1d(r, grid.h)
            face = "xyz"[a] + ("min" if i < 0 else "max") if i < 0 or i > grid.n[a] else None
            held, odd = dict(fix).get(face), [1.] * nd
            if basis != "gimp" and held:
                i, odd = -i if i < 0 else 2 * grid.n[a] - i, [-1. if "xyz"[c] in held else 1. for c in range(nd)]
            if S or dS:
                e[i] = e.get(i, 0) + np.array([[S, dS]] + [[s * S, s * dS] for s in odd])
        axes.append(e)
    out = {}
    for node in itertools.product(*axes):
        v = [axes[a][i] for a, i in enumerate(node)]
        S = np.prod([q[:, 0] for q in v], axis=0)
        dS = np.array([np.prod([q[:, int(a == b)] for a, q in enumerate(v)], axis=0) for b in range(nd)]).T
        out[node] = S[0], dS[0], S[1:], dS[1:]
    return out


def by_hand(ops, d, KG=None, volume=None):
    """2 / omega_max of M_L^-1 K, K = sum V B^T D B: interface 7c (3), for bodies between the walls d["fix"]."""
    grid, basis = d["grid"], d.get("basis", "gimp")
    nd = grid.ndm
    data = {k: np.array(ops.mpm("particleData", k)) for k in ("x", "lp", "V", "m")}
    K, G = KG or moduli(ops, d)
    V, m = data["V"] if volume is None else volume, data["m"]
    sup = [support(grid, x, lp, basis, d["fix"]) for x, lp in zip(data["x"].reshape(-1, nd), data["lp"].reshape(-1, nd))]
    nodes = {i: k for k, i in enumerate(sorted({i for s in sup for i in s}))}
    mass = np.zeros(len(nodes))
    for s, mp in zip(sup, m):
        for i, q in s.items():
            mass[nodes[i]] += q[0] * mp
    layers = np.ones(len(nodes))                                  # on a B-spline wall the mirror image counts
    if basis != "gimp":
        for i, k in nodes.items():
            layers[k] = 2. ** sum(i["xyz".index(f[0])] == (0 if f[1:] == "min" else grid.n["xyz".index(f[0])]) for f, _ in d["fix"])
    on = mass * layers > .05 * max(m)
    lumped, A = np.zeros(len(nodes)), np.zeros((nd * len(nodes),) * 2)
    nv = 3 if nd == 2 else 6
    for p, s in enumerate(sup):
        s = [(nodes[i], *q) for i, q in s.items() if on[nodes[i]]]
        w, g = sum(q[1] for q in s), sum(q[2] for q in s)
        D = np.zeros((nv, nv))
        D[:nd, :nd] = K[p] - 2 / 3 * G[p]
        D[range(nv), range(nv)] = [K[p] + 4 / 3 * G[p]] * nd + [G[p]] * (nv - nd)
        B = np.hstack([bmat((dS[c] - S[c] / w * g) / w, nd)[:, [c]] for _, _, _, S, dS in s for c in range(nd)])
        r = [n * nd + c for n, *_ in s for c in range(nd)]
        A[np.ix_(r, r)] += V[p] * B.T @ D @ B
        for n, W, *_ in s:
            lumped[n] += W / w * m[p]
    free = [n * nd + c for i, n in nodes.items() if on[n] for c in range(nd)
            if not any(grid.on_face(i, face) and "xyz"[c] in held for face, held in d["fix"])]
    q = 1 / np.sqrt(lumped[[r // nd for r in free]])
    return 2 / math.sqrt(np.linalg.eigvalsh(q[:, None] * A[np.ix_(free, free)] * q).max())


# --------------------------------------------------------------------------- #
#  The decks                                                                    #
# --------------------------------------------------------------------------- #
def dp(ops, K=K0, G=G0, sy=.5, patm=101., tag=1):
    ops.nDMaterial("DruckerPrager", tag, K, G, sy, .3, .1, 0., 0., 0., 0., 0., 1., 2., patm)
    return dict(law="const", K=K, G=G, patm=patm)


def hs(ops, E50=HS[0], Eoed=HS[1], Eur=HS[2], m=.5, c=10., phi=38., psi=8., nu=.2, G0=0., OCR=1.5, tag=1, more=()):
    ops.nDMaterial("LadrunoHS", tag, E50, Eoed, Eur, m, c, phi, psi, "-nu", nu, "-pref", 100., "-Rf", .9, "-OCR", OCR, "-stage", 0,
                   *(["-smallStrain", G0, 1e-4] if G0 else []), *more)
    return dict(law="HS", Eur=Eur, m=m, c=c, phi=phi, nu=nu, G0=G0, stage=0)


def sand(ops, G0=SAN[0], scheme=(1, 0), tag=1):
    ops.nDMaterial("LadrunoSANISAND", tag, G0, *SAN[1:], *scheme, 1, 1e-7, 1e-7, "-Presidual", 0.0, "-Pmin", 1.01e-2)
    return dict(law="SAN", G0=G0, nu=SAN[1], e=SAN[2], stage=0)


def material(ops, kind, f=1.0):
    """-> its stiffness parameters with their values, the stage of `mpm stage` (None: no walk), the numbers for `moduli`.
    Stiffnesses times f."""
    if kind == "elastic":
        ops.nDMaterial("ElasticIsotropic", 1, 1e4 * f, .2, 2.)
        K, G = elastic(1e4 * f, .2)
        return {"E": 1e4}, None, dict(law="const", K=K, G=G)
    if kind.startswith("DP"):
        d = dp(ops, K0 * f, G0 * f, .5 if "plastic" in kind else 1e3, 5. if "pressure" in kind else 101.)
        return {"bulkModulus": K0, "shearModulus": G0}, (1 if "pressure" in kind else 2), d
    if kind.startswith("J2"):
        ops.nDMaterial("LadrunoJ2", 1, K0 * f, G0 * f, "-iso", "voce", 0.5 if "plastic" in kind else 1e3, 0., 0., 0.)
        return {"K": K0, "G": G0}, None, dict(law="const", K=K0 * f, G=G0 * f)
    if kind.startswith("HS"):
        phi, small = 20. if "phi 20" in kind else 38., 3e5 if "small" in kind else 0.
        d = hs(ops, *[v * f for v in HS[:3]], phi=phi, psi=8. if phi > 30 else 0., G0=small * f)
        return ({"Eur": HS[2], "E50": HS[0], "Eoed": HS[1], **({"G0": small} if small else {})}, 1 if "stage 1" in kind else None, d)
    return ({"refShearModulus": SAN[0]}, (1 if "stage 1" in kind else None),
            sand(ops, SAN[0] * f, SCHEMES[re.search(r"scheme \d+", kind)[0]]))


WALLS = {2: (("xmin", "x"), ("xmax", "x"), ("ymin", "xy")),
         3: (("xmin", "x"), ("xmax", "x"), ("ymin", "y"), ("ymax", "y"), ("zmin", "xyz"))}


def body(ops, make, nd=2, cells=None, two=True, q=0., qx=0., g=9.81, basis=None, ramp=None, perm=1e-3):
    """A box of 1 x 2 m (3D: 0.5 x 0.25 x 1 m, on B-splines 0.5 x 0.5 x 1 m) full of soil and water. q: a pressure on its top, qx: a shear. ramp: both, and
    the own weight, come in that time. -> the numbers of make(ops), and what `by_hand` needs"""
    ops.wipe()
    ops.model("basic", "-ndm", nd, "-ndf", nd)
    d = make(ops)
    d = d if isinstance(d, dict) else dict(d[2], names=d[0], walk=d[1])
    basis = basis or ("bspline2" if d["law"] == "SAN" else "gimp")   # mode F admits LadrunoSANISAND on B-splines only
    cells = cells or ((4, 8) if nd == 2 else (2, 1 if basis == "gimp" else 2, 4))
    top, size = ("ymax", "zmax")[nd - 2], [.25 * n for n in cells]
    ops.mpm("grid", 1, "-origin", *[0.] * nd, "-h", .25, "-cells", *cells, "-basis", basis)
    ops.mpm("mode", "explicit")
    ops.mpm("body", 1, "box", *[0.] * nd, *size, "-ppc", 2, "-mat", 1, "-rho", 2.)
    if two:
        saturated(ops, 1, basis, perm, nd)
        ops.mpm("pfix", top, 0.)
    if q:
        ops.mpm("traction", "q", top, *[0.] * (nd - 1), size[-1], *size, qx, *[0.] * (nd - 2), -q)
    for face, held in WALLS[nd]:
        ops.mpm("fix", face, held)
    ops.mpm("gravity", *[0.] * (nd - 1), -g)
    if ramp:
        ops.timeSeries("Path", 5, "-time", 0., ramp, 1e3, "-values", 0., 1., 1., "-useLast")
        ops.mpm("timeSeries", 5)
    return dict(d, nd=nd, grid=OGrid([0.] * nd, .25, cells), fix=WALLS[nd], basis=basis)


def saturated(ops, tag, basis="gimp", perm=1e-3, nd=2):
    ops.mpm("twoPhase", tag, "-Kf", 2.2e6, "-poro", .4, "-rhoF", 1., "-perm", *[perm] * nd,
            *(["-fluidBody", *[0.] * nd] if basis != "gimp" else []))


def hc(ops):
    return ops.mpm("criticalTimeStep")


def pencil(ops):
    return ops.mpm("criticalTimeStep", "drainedPencil")


def step(ops, n, dt):
    try:
        return ops.mpm("analyze", n, dt) == 0
    except Exception:
        return False


def state(ops):
    return tuple(tuple(ops.mpm("particleData", k)) for k in ("x", "v", "sig")) + (ops.getTime(),)


def vmax(ops):
    return max(map(abs, ops.mpm("particleData", "v")))


def go(ops, n, f=.2, ask=hc):
    """n steps of f times what the program answers now; a shorter one where that one is refused"""
    for _ in range(n):
        assert step(ops, 1, f * ask(ops)) or step(ops, 1, .2 * f * ask(ops)) or step(ops, 1, .04 * f * ask(ops))


def settle(ops, until):
    while ops.getTime() < until:
        assert step(ops, 20, .35 * pencil(ops)) or step(ops, 5, .1 * pencil(ops))


def keep(ops, n, f):
    """n steps as a user takes them: f x the limit once, and a new one only when a step is refused. -> how often that was"""
    limit, asked = pencil(ops), 0
    for _ in range(n):
        if not step(ops, 1, f * limit):
            limit, asked = pencil(ops), asked + 1
            assert step(ops, 1, f * limit)
    return asked


def walk(ops, d, stage):
    ops.mpm("stage", 1, stage)
    d["stage"] = stage
    if d["law"] == "const" and stage == 1:                        # DruckerPrager: its numbers follow the stress of now, once
        K, G = moduli(ops, dict(d, law="DP walk"))
        d.update(law="frozen", KG=(K, G), K=None)


def numbers(ops, d):
    return d["KG"] if d["law"] == "frozen" else None


def run(ops, kind, f=1.0, n=60, **k):
    """A column that lies on its base; stage 0, `mpm stage`, stage 1, n steps each"""
    d = body(ops, lambda o: material(o, kind, f), **k)
    if d["walk"] is not None:
        assert kind.startswith("DP") or step(ops, n, .2 * hc(ops))
        walk(ops, d, d["walk"])
    for _ in range(n):
        assert step(ops, 1, .2 * hc(ops))
    return d


def put(ops, tag, name, value, *more):
    if tag not in (ops.getParamTags() or []):
        ops.parameter(tag, "loadPattern", 1, name, *more)
    ops.updateParameter(tag, value)


def update(ops, kind, d, f, base=100):
    """All stiffnesses times f. LadrunoHS refuses Eur < 2 E50, so E50 is the first one on the way down."""
    was = d.get("f", 1.)
    for i, (name, v) in sorted(enumerate(d["names"].items()), reverse=f < was):
        put(ops, base + i, name, v * f, *([1] if kind.startswith(("SANI", "HS")) else []))
    d["f"] = f
    if d["law"] == "frozen":                                      # DruckerPrager: numbers that an update writes over
        d["KG"] = (np.ones_like(d["KG"][0]) * K0 * f, np.ones_like(d["KG"][1]) * G0 * f)
    for k in ("K", "G", "Eur", "G0"):
        if d.get(k):
            d[k] *= f / was


def right(ops, ask=pencil, n=1):
    ops.mpm("debug", "routeSLimit", "off")
    assert step(ops, n, 1e-9)
    r = ask(ops)
    ops.mpm("debug", "routeSLimit", "on")
    return r


LIMIT = re.compile(r"exceeds s \* dt_\w+ = \S+ \* (\S+) =")
STIFFER = re.compile(r"the last step had the limit (\S+), made (\d+) steps? ago, and since then the soil got up to (\S+) times stiffer,"
                     r" by a load, an update or a stage; step refused, nothing changed")


def refused(ops, capfd, dt=1., whole=False):
    """The step is refused and changes nothing. -> the limit that the message names, and how many times stiffer the soil got
    (None: it does not say that); whole: also the limit of the last step and its age in steps"""
    s = state(ops)
    capfd.readouterr()
    assert not step(ops, 1, dt), "a step of %g is taken" % dt
    err = capfd.readouterr().err
    assert state(ops) == s, "a refused step changed the state"
    m = LIMIT.search(err)
    assert m, err[-600:]
    w = STIFFER.search(err)
    assert bool(w) == ("stiffer" in err)
    return (float(m[1]), w and float(w[3])) + ((w and float(w[1]), w and int(w[2])) if whole else ())


def edge(ops, capfd, limit):
    """What the run does at the edge of s x limit"""
    refused(ops, capfd, 1.06 * .5 * limit)
    assert step(ops, 1, .98 * .5 * limit), "a step below the limit is refused"


def factor(kind, up=True):                    # 16 is minutes on a build without the repair, for a SANISAND that yields
    f = 4. if kind in SAN1 else 16.
    return f if up else 1 / f


SAME = dict(rel=5e-3)                         # 200 power iterations against a dense solution


def versus_tenth(ops, start, f=.499, N=60):
    """start(): a state, and the limit that the run has there. N steps of f x that limit, or until one is refused, against the
    same time in steps of a tenth. -> (steps, largest v, the same of the fine run, largest difference of the
    displacements over the largest one; for a soil that hardly moves, over 0.05 mm)"""
    out = []
    for part in (1., .1):
        limit = start(ops)
        dt = f * limit if part == 1. else dt
        x, t0, v, n = np.array(ops.mpm("particleData", "x")), ops.getTime(), 0., 0
        while n < N if part == 1. else ops.getTime() - t0 < T - 1e-12:
            if not step(ops, 1, part * dt):
                assert part == 1., "the fine run stops"
                break
            n, v = n + 1, max(v, vmax(ops))
        T = ops.getTime() - t0
        out.append((n, v, np.array(ops.mpm("particleData", "x")) - x))
    (n, v, u), (_, v10, u10) = out
    return n, v, v10, abs(u - u10).max() / max(abs(u10).max(), 5e-5)


# --------------------------------------------------------------------------- #
#  Every law: the limit is the one by hand                                      #
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("f", [1., 16., 1 / 16.], ids=["as it is", "stiffer", "softer"])
@kinds
def test_the_limit_is_the_elastic_one(ops, capfd, kind, f):
    """At rest or yielding, before and after an update: the pencil, the limit in use, and the next one."""
    d = run(ops, kind)
    if f != 1.:
        update(ops, kind, d, f)
    for _ in range(3):
        r = by_hand(ops, d, numbers(ops, d))
        assert pencil(ops) == pytest.approx(r, **SAME)
        assert refused(ops, capfd)[0] == pytest.approx(r, **SAME)
        assert step(ops, 1, .49 * r)


@kinds
def test_a_stiffer_material_refuses_the_old_step(ops, capfd, kind):
    d = run(ops, kind)
    old, f = pencil(ops), factor(kind)
    update(ops, kind, d, f)
    lim, times = refused(ops, capfd, .45 * old)
    assert lim == pytest.approx(pencil(ops), rel=1e-4) and lim < .56 * old
    assert times == pytest.approx(f if d["law"] != "frozen" else max(np.ravel(numbers(ops, d))) / G0, rel=.35)
    v = vmax(ops)
    for _ in range(150):
        assert step(ops, 1, .45 * lim)
    assert vmax(ops) < 3 * max(v, .02), "the run grows below the new limit"


@kinds
def test_a_softer_material_gets_the_longer_step(ops, kind):
    """At once: the step is above the old limit, so the run makes a new one before it refuses."""
    d = run(ops, kind)
    old = pencil(ops)
    update(ops, kind, d, 1 / 16.)
    new = pencil(ops)
    assert new > 1.9 * old
    for _ in range(60):
        assert step(ops, 1, .4 * new)


@kinds
def test_route_F_knows_it_at_once(ops, capfd, kind):
    """h/c is computed in every step, from getInitialTangent(). Only LadrunoSANISAND kept its old one for a step."""
    d = run(ops, kind, two=False)
    old = hc(ops)
    update(ops, kind, d, factor(kind))
    lim, times = refused(ops, capfd, .45 * old)
    assert times is None
    assert step(ops, 1, 1e-9)
    assert lim == pytest.approx(hc(ops), rel=.02) and lim < .56 * old


def test_the_deck_of_the_issue(ops, capfd):
    """E to 9 E in the run: the step is refused as it is for a body born with 9 E, and at the same limit. It ran for 90
    steps, up to a velocity of 84."""
    limits = []
    for born, then in ((1e4, None), (9e4, None), (1e4, 9e4)):
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 2)
        ops.nDMaterial("ElasticIsotropic", 1, born, .2, 2.)
        ops.mpm("grid", 1, "-origin", 0., 0., "-h", 1., "-cells", 2, 2, "-basis", "gimp")
        ops.mpm("mode", "explicit")
        ops.mpm("body", 1, "box", 0., 0., 2., 2., "-ppc", 2, "-mat", 1, "-rho", 2.)
        ops.mpm("twoPhase", 1, "-Kf", 4444., "-poro", .4, "-rhoF", 1., "-perm", .01, .01)
        ops.mpm("fix", "ymin", "y")
        ops.mpm("pfix", "ymax", 0.)
        ops.mpm("gravity", 0., -10.)
        assert step(ops, 2, 5e-4)
        if then:
            put(ops, 1, "E", then)
        if born == 1e4 and not then:
            assert all(step(ops, 1, 4e-3) for _ in range(90)) and vmax(ops) < .05
        else:
            limits.append(refused(ops, capfd, 4e-3))
    assert limits[0][1] is None and limits[1][1] == pytest.approx(9., rel=1e-3)
    assert limits[1][0] == pytest.approx(limits[0][0], rel=1e-3) and .5 * limits[0][0] == pytest.approx(2.218e-3, rel=1e-3)


# --------------------------------------------------------------------------- #
#  LadrunoHS: one number of its law alone                                       #
# --------------------------------------------------------------------------- #
def soil(ops, m=.8, small=False, q=0., c=1., phi=38., nd=2, more=(), n=60):
    """LadrunoHS in stage 1, under its own weight (20 kPa at the base, p_ref = 100) or with a load q that comes in 0.1 s."""
    d = body(ops, lambda o: hs(o, m=m, c=c, phi=phi, OCR=1., G0=3e5 * small, more=more), nd=nd, q=q, ramp=.1)
    assert step(ops, 5, 1e-4)
    walk(ops, d, 1)
    go(ops, n, .35, pencil)
    return d


MOVES = {"c": (50., {}), "m": (.5, dict(m=.9)), "phi": (20., dict(more=("-K0nc", .5))), "nu": (.4, dict(small=True)),
         "G0": (6e5, dict(small=True)), "Eur": (315e3, dict(q=200.))}


@pytest.mark.parametrize("name", list(MOVES))
def test_one_number_of_HS_that_makes_it_stiffer(ops, capfd, name):
    """With c from 1 to 50 kPa the run went on at 3.9 times the right limit, up to a velocity of 22."""
    value, deck = MOVES[name]
    d = soil(ops, **deck)
    old = by_hand(ops, d)
    put(ops, 7, name, value, 1)
    d[name] = value
    r = by_hand(ops, d)
    assert r < .96 * old, "this row shows nothing"
    edge(ops, capfd, r)
    v = vmax(ops)
    assert keep(ops, 99, .45) < 5
    assert vmax(ops) < 1.3 * max(v, .02)


@pytest.mark.parametrize("name,value", [("psi", 20.), ("sigmat", .5), ("OCR", 4.), ("pop", 50.), ("E50", 35e2), ("Eoed", 105e3),
                                        ("Rf", .98), ("K0nc", .7), ("gamma07", 1e-2), ("resetSmallStrain", 1.), ("Msf", 1.5)])
def test_a_number_of_HS_that_is_no_elastic_stiffness(ops, capfd, name, value):
    """It changes the next stresses, and with them the stiffness. So the limit follows in the steps after it, and a run
    that is too near to it is refused."""
    d = soil(ops, small=True, q=200.)
    old = pencil(ops)
    put(ops, 7, name, value, 1)
    assert pencil(ops) == old
    for _ in range(5):
        edge(ops, capfd, by_hand(ops, d))


# --------------------------------------------------------------------------- #
#  The faults that were found, each with its result                             #
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("f", [1 / 9., 9.], ids=["softer", "stiffer"])
@pytest.mark.parametrize("kind", ["elastic", "J2 plastic", "DP plastic", "HS stage 1", "SANISAND scheme 1 stage 1"])
def test_an_update_a_refused_step_and_back(ops, capfd, kind, f):
    """The limit of the refused step must not stay when the old stiffness is back: v went from 0.0097 to 5.3 in 7 steps."""
    d = run(ops, kind, n=40)
    old = refused(ops, capfd)[0]
    update(ops, kind, d, f)
    assert refused(ops, capfd)[0] == pytest.approx(by_hand(ops, d), **SAME)
    update(ops, kind, d, 1.)
    assert by_hand(ops, d) == pytest.approx(old, **SAME)
    assert refused(ops, capfd, .53 * old)[0] == pytest.approx(old, **SAME)
    v = vmax(ops)
    for _ in range(99):
        assert step(ops, 1, .45 * old)
    assert vmax(ops) < 1.5 * max(v, .01)


REST = {"phi 38 to 35": [("phi", 35.)], "phi 38 to 25": [("phi", 25.)], "Eur x 3": [("Eur", 315e3)], "Msf 1.5 in one jump": [("Msf", 1.5)],
        "nothing": []}


@pytest.fixture(scope="module")
def at_rest(ops, tmp_path_factory):
    """(nd, small strain) -> the numbers of a soil that comes to rest under 100 kPa (v 0.002), as the model of now. It is made
    once and saved."""
    made = {}

    def get(nd, small):
        key = nd, small
        if key not in made:
            d = soil(ops, small=small, q=100., c=10., nd=nd, n=0)
            settle(ops, {2: .25, 3: .12}[nd])
            made[key] = d, str(tmp_path_factory.mktemp("rest") / "db")
            ops.database("File", made[key][1])
            ops.save(1)
        ops.wipe()
        ops.model("basic", "-ndm", nd, "-ndf", nd)
        ops.database("File", made[key][1])
        ops.restore(1)
        return dict(made[key][0])
    return get


@pytest.mark.parametrize("nd", [2, 3], ids=["2D", "3D"])
@pytest.mark.parametrize("what", list(REST))
def test_small_strain_at_rest(ops, capfd, at_rest, what, nd):
    """100 kPa that do not change, the soil at rest. Its current tangent is the one of a path that goes on, a third of the
    elastic one that comes back when the strain turns. The limit in use was 3.3 times too long, and the settlement 15 mm
    for 0.1 mm. (Eur x 3 with small strain: G0 stays the larger one, so the elastic limit does not move at once.)"""
    def start(ops):
        d = at_rest(nd, True)
        for name, value in REST[what]:
            put(ops, 7, name, value, 1)
            d.update({name: value} if name in d else {})
        r = by_hand(ops, d)
        assert step(ops, 1, .49 * r)
        edge(ops, capfd, by_hand(ops, d))
        return refused(ops, capfd)[0]
    n, v, v10, du = versus_tenth(ops, start, .48)
    assert n >= 5
    assert v < 1.5 * max(v10, 1e-4) and du < .15


@pytest.mark.parametrize("small", [False, True], ids=["", "small"])
def test_a_strength_reduction_in_small_steps(ops, capfd, at_rest, small):
    """Msf from 1 to 1.1 in 50 steps. v went to 0.0069 for 3.0e-5 with small strain."""
    out = []
    for part in (1, 10):
        d = at_rest(2, small)
        dt, v = .45 * by_hand(ops, d) if part == 1 else dt, 0.
        for i in range(99 * part):
            put(ops, 7, "Msf", 1. + .002 * min(50, 1 + i // part), 1)
            assert step(ops, 1, dt / part)
            v = max(v, vmax(ops))
            if part == 1 and i % 20 == 10:
                edge(ops, capfd, by_hand(ops, d))
        out.append(v)
    assert out[0] < 2 * out[1]


LOADS = {"LadrunoHS": lambda o: hs(o, m=.8, c=1., OCR=1.), "LadrunoHS small": lambda o: hs(o, m=.8, c=1., OCR=1., G0=3e5),
         "LadrunoSANISAND": sand}


@pytest.mark.parametrize("nd", [2, 3], ids=["2D", "3D"])
@pytest.mark.parametrize("soil_", list(LOADS))
def test_a_load_that_rises(ops, capfd, soil_, nd):
    """200 kPa in 0.1 s, no update. The stiffness rises with the stress, and v went to 1.5 for 0.18 at 0.499 of the limit at
    the start, without a message before step 98. Now the limit holds all along: the first step is the last one of that
    size, and a run that asks again and takes 0.4 of the pencil ends where a fine run ends.

    A wave runs through the soil at the end, so the stresses there carry the error of the step, which is of first order. In
    LadrunoHS small in 3D it is 10.7, 5.5, 2.3 and 0.5 % for 1, 1/2, 1/4 and 1/10 of a step of 0.4 of the pencil. So at 0.4 this
    row misses the band of 10 % by the size of the step and not by growth, and it compares its stresses at 0.2."""
    def start(ops):
        d = body(ops, LOADS[soil_], nd=nd, **(dict(q=200.) if "HS" in soil_ else dict(g=981.)), ramp=.1)
        assert step(ops, 5, 1e-4)
        walk(ops, d, 1)
        assert step(ops, 1, 1e-4)
        return d
    end = .1 if nd == 2 and "HS" in soil_ else .03 if nd == 2 or "HS" in soil_ else .02         # the others are slow
    d = start(ops)
    dt, n = .499 * by_hand(ops, d), 0
    while n < 99 and step(ops, 1, dt):
        n += 1
    assert n < 30
    times = refused(ops, capfd, dt)[1]
    assert n == 0 or times is None or times > 1.01
    while ops.getTime() < end:
        edge(ops, capfd, by_hand(ops, d))
        go(ops, 20, .4, pencil)
    share, out = .2 if (soil_, nd) == ("LadrunoHS small", 3) else .4, {}
    for f in {.4, share, .04}:
        start(ops)
        v = 0.
        while ops.getTime() < end - 1e-12:
            dt = f * pencil(ops)
            for i in range(round(2 / f)):
                if ops.getTime() > end - 1e-12 or not step(ops, 1, min(dt, end - ops.getTime())):
                    break
                v = max(v, vmax(ops))
            assert i or ops.getTime() > end - 1e-12, "%g of the limit of now is refused" % f
        out[f] = v, np.array(ops.mpm("particleData", "sig"))
    (v, _), (_, sig), (fine, right_) = out[.4], out[share], out[.04]
    off = abs(sig - right_).max() / abs(right_).max()
    print("largest v %.4g for %.4g; stresses at %g of the pencil: %.4f off (band 0.10)" % (v, fine, share, off))
    assert v < 1.6 * fine
    assert off < .10


STAGES = {"LadrunoSANISAND 0 to 1, 100 g": (sand, dict(g=981.), None, 1),
          "LadrunoSANISAND 0 to 1, 1 g": (sand, {}, None, 1),
          "DruckerPrager 0 to 1, 200 kPa": (lambda o: dp(o, sy=1e3, patm=5.), dict(q=200., qx=60.), 0, 1),
          "DruckerPrager 2 to 1, 20 kPa": (lambda o: dp(o, sy=1e3, patm=5.), dict(q=20., qx=6.), 2, 1),
          "DruckerPrager 2 to 0, tension": (dp, dict(g=-300.), 2, 0),
          "LadrunoHS 0 to 1, 400 kPa": (hs, dict(q=400., qx=120.), None, 1),
          "LadrunoHS small 0 to 1, 400 kPa": (lambda o: hs(o, G0=3e5), dict(q=400., qx=120.), None, 1)}


@pytest.mark.parametrize("nd", [2, 3], ids=["2D", "3D"])
@pytest.mark.parametrize("row", list(STAGES))
def test_a_stage_in_the_run(ops, capfd, row, nd):
    """#1656. The elastic stiffness right after `mpm stage` is the one of the new stage at the stress of now. It was the one
    of the old stage: LadrunoSANISAND at 100 g ran at 1.9 times the right limit, v 1.48 for 0.0146; DruckerPrager at
    200 kPa, with 6.4 times the stiffness, to v 10 and its end in 5 steps."""
    make, deck, before, after = STAGES[row]

    def start(ops):
        d = body(ops, make, nd=nd, **deck)
        if before is not None:
            walk(ops, d, before)
        go(ops, 150 if nd == 2 or "SANI" in row else 60)
        walk(ops, d, after)
        r = by_hand(ops, d, numbers(ops, d))
        assert pencil(ops) == pytest.approx(r, **SAME)
        refused(ops, capfd, .53 * r)
        return refused(ops, capfd)[0]
    n, v, v10, du = versus_tenth(ops, start, .49, 60 if nd == 2 else 30)
    assert n >= 5 and v < 1.2 * v10 and du < .15


SHAKEN = {"LadrunoHS-2D": (2, LOADS["LadrunoHS"], 9.81, 60.), "LadrunoHS small-2D": (2, LOADS["LadrunoHS small"], 9.81, 60.),
          "DruckerPrager-2D": (2, lambda o: dp(o, sy=1.), 9.81, 30.), "LadrunoSANISAND-2D": (2, sand, 98.1, 0.),
          "LadrunoHS-3D": (3, LOADS["LadrunoHS"], 9.81, 60.)}


def taken(ops, capfd, n, dt):
    """n steps. False: the limit refused one. Any other end is a fault of the deck and not of the limit, for example a particle
    that leaves the grid, and fails with the words of the program."""
    capfd.readouterr()
    if step(ops, n, dt):
        return True
    err = capfd.readouterr().err
    assert LIMIT.search(err), "the run ended at t = %g, and not by the limit: %s" % (ops.getTime(), err[-500:])
    return False


def walk_at_a_stress_that_sand_can_carry(ops, capfd, d):
    """Stage 1 for LadrunoSANISAND. A particle outside the strength surface gets a raised friction there for the rest of the run, with
    a WARNING, and one below -Pmin or in tension a new stress. So p must be above -Pmin, and q/p below c M_c, the strength in
    extension at the critical state: the smallest one, because this sand is dense (psi < 0)."""
    T = stresses(ops, d["nd"])
    p = -np.trace(T, axis1=1, axis2=2) / 3
    dev = T + p[:, None, None] * np.eye(3)
    eta = np.sqrt(1.5 * (dev ** 2).sum((1, 2))) / np.where(p > 0, p, np.nan)
    assert p.min() > 1.01e-2 and eta.max() < SAN[3] * SAN[4], "p from %.3g kPa, q/p up to %.3f" % (p.min(), eta.max())
    capfd.readouterr()
    walk(ops, d, 1)
    assert "raising M_c" not in capfd.readouterr().err, "the friction of a particle was raised"


@pytest.mark.slow
@pytest.mark.parametrize("row", list(SHAKEN))
def test_a_long_shaken_run(ops, capfd, row):
    """2200 steps at 0.499 of the pencil, which is asked every 5 steps and after a refusal: a layer of 3 x 1 m (3D: 1.5 x 0.5 x
    0.75 m) with 60 kPa on a third of it, and load and weight that swing 8 times in a second between 0.1 and 1.9 of their
    value, with 0.3 g sideways. A slow growth would show against the same steps in four parts. (LadrunoHS in 2D settles by 73 mm,
    the finer run by 72; LadrunoSANISAND has no strip, its basis takes none. DruckerPrager of 1 kPa has 30 kPa: beside 50 or
    60 kPa it heaves until a particle leaves the grid, with the whole step and with a tenth of it; here 26 mm are left.)

    LadrunoSANISAND has its own start and measure (owner's decision of 2027-01-01). Its moves do not repeat particle by particle: the
    re-seat of alpha_in in IntScheme 1 and 2 often misses a reversal, and then a change of 1e-15 makes single particles jump by about
    1 mm (#1785). Part of the difference to the finer run is a true effect of the step size. So its stage changes at 0.1 s under
    the full weight, where no particle is in tension or outside the strength surface, and the 0.3 g come in over the first 300 of the 2200
    steps. Judged are the rms speed of all particles and the moves of 90 % of them. No longer judged: the largest speed of one particle and
    the worst tenth of the moves. They are printed, and a fault in less than a tenth of the particles can pass."""
    nd, make, g, strip = SHAKEN[row]
    sanisand, steps, out = row == "LadrunoSANISAND-2D", [], []
    for part in (1, 4):
        d = body(ops, make, nd=nd, cells=(12, 4) if nd == 2 else (6, 2, 3), g=g)
        t = [.05 + .004 * i for i in range(2500)]
        ops.timeSeries("Path", 5, "-time", 0., *t, "-values", 0., *[1 + .9 * math.sin(16 * math.pi * (x - .05)) for x in t], "-useLast")
        ops.mpm("timeSeries", 5)
        ops.mpm("gravity", 0. if sanisand else .3 * g, *[0.] * (nd - 2), -g)
        if strip:
            ops.mpm("traction", "strip", ("ymax", "zmax")[nd - 2], *((0., 1., 1., 1.) if nd == 2 else (0., 0., .75, .5, .5, .75)),
                    *[0.] * (nd - 1), -strip)
        if d["law"] != "const":
            go(ops, 60)
        if sanisand:
            while ops.getTime() < .1:
                go(ops, 1, .35, pencil)
            walk_at_a_stress_that_sand_can_carry(ops, capfd, d)
        else:
            walk(ops, d, 2 if d["law"] == "const" else 1)
            settle(ops, .1)
        x, v, rms = np.array(ops.mpm("particleData", "x")), [], []
        for i in range(2200):
            if sanisand and i <= 300:
                ops.mpm("gravity", .3 * g * i / 300, -g)
            if part == 1:
                lim = .499 * pencil(ops) if i % 5 == 0 else lim
                if not taken(ops, capfd, 1, lim):
                    lim = .499 * pencil(ops)
                    assert taken(ops, capfd, 1, lim), "0.499 of the pencil of now is refused by the limit"
                steps.append(lim)
            else:
                assert taken(ops, capfd, part, steps[i] / part), "a part of an accepted step is refused by the limit"
            v.append(vmax(ops))
            rms.append(math.sqrt(nd * np.square(ops.mpm("particleData", "v")).mean()) if sanisand else 0.)
        out.append((np.array(v), np.array(ops.mpm("particleData", "x")) - x, np.array(rms)))
    (v, u, r), (w, fine, s) = out
    quarters = [slice(a, a + 550) for a in range(0, 2200, 550)]
    print("largest move %.2f mm for %.2f; largest v by quarters over the finer run: %s" % (1e3 * abs(u).max(), 1e3 * abs(fine).max(), " ".join(
        "%.3f" % (v[q].max() / w[q].max()) for q in quarters)))
    if sanisand:
        speed = [math.sqrt(np.square(r[q]).mean() / np.square(s[q]).mean()) for q in quarters]
        off, band = abs(u - fine).reshape(-1, nd).max(1), .1 * abs(fine).max() + 5e-5
        print("rms speed by quarters over the finer run: %s; in the band of %.3f mm: %.1f %% of %d particles; 90 %% of them within %.3f mm;"
              " not judged: the worst one %.3f mm off" % (" ".join("%.3f" % q for q in speed), 1e3 * band, 100 * (off < band).mean(),
                                                         len(off), 1e3 * np.quantile(off, .9), 1e3 * off.max()))
        assert all(q < 1.2 for q in speed)
        assert (off < band).mean() >= .9
        return
    for q in quarters:
        assert v[q].max() < 1.2 * w[q].max()
    assert abs(u - fine).max() < .1 * abs(fine).max() + 5e-5


@pytest.mark.parametrize("phi", [38., 20.])
def test_a_new_HS_in_stage_0(ops, capfd, phi):
    """Its first limit came from getInitialTangent(), which has nu and not the one of K0nc: 1.10 and 1.48 times too long."""
    d = body(ops, lambda o: hs(o, phi=phi, psi=0.))
    edge(ops, capfd, by_hand(ops, d))


@pytest.mark.parametrize("dt", [1e-4, 4.4e-4, 9e-4, .499])
def test_open_at_the_tension_cut_off_and_closed(ops, capfd, dt):
    """The deck of #1459: a column is torn open and its own weight closes it. Its tangent was nearly nothing while it was
    open, 9e-4 s was accepted, and the largest stress was 403 kPa for 71. 'The limit follows the stiffness that the soil
    has on contact, so 9e-4 s is refused here.'"""
    E, nu = 4.28e5, .313
    K, G = elastic(E, nu)
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.nDMaterial("DruckerPrager", 1, K, G, 0.2, 0.2264, 0., 0., 0., 0., 0., 0., 0., 2.0)
    ops.mpm("grid", 1, "-origin", 0., 0., "-h", 0.5, "-cells", 4, 12, "-basis", "gimp")
    ops.mpm("mode", "explicit")
    ops.mpm("body", 1, "box", 0., 0., 2., 4., "-ppc", 2, "-mat", 1, "-rho", 2.0)
    for face, held in WALLS[2]:
        ops.mpm("fix", face, held)
    ops.mpm("twoPhase", 1, "-Kf", 1.0, "-poro", 0.4, "-rhoF", 1.0, "-perm", 0.01, 0.01)
    x = ops.mpm("particleData", "x")
    intact = pencil(ops)
    ops.mpm("gravity", 0., -9.81)
    ops.mpm("particleVelocity", *[0.3 * c if i % 2 else 0. for i, c in enumerate(x)])
    assert step(ops, 110, 2e-4)
    d = dict(law="const", K=K, G=G, nd=2, grid=OGrid([0., 0.], .5, (4, 12)), fix=WALLS[2])
    r = by_hand(ops, d)
    assert .9 * intact < r < 1.2 * intact
    if dt == 9e-4:
        assert refused(ops, capfd, dt)[0] == pytest.approx(r, rel=.01)
        return
    dt = dt if dt < .1 else dt * r
    worst, n = 0., 0
    while n * dt < .0801:
        assert step(ops, 1, dt), "a limit above %g" % (2 * dt)
        n, worst = n + 1, max(worst, max(-s for s in ops.mpm("particleData", "sig")[1::3]))
    assert 60. < worst < 82.


def test_opening_closed_keeps_its_volume(ops, capfd):
    """`mpm opening closed`: the elastic stiffness on the volume without the gap, as before."""
    d = body(ops, lambda o: dp(o, sy=.2), g=0.)
    ops.mpm("opening", "closed")
    walk(ops, d, 2)
    x = ops.mpm("particleData", "x")
    ops.mpm("particleVelocity", *[2. * c if i % 2 else 0. for i, c in enumerate(x)])
    go(ops, 60)
    gap = np.array(ops.mpm("particleData", "opening"))
    assert gap.max() > 1e-3, "nothing is open"
    V = np.array(ops.mpm("particleData", "V"))
    lo, hi = by_hand(ops, d), by_hand(ops, d, volume=V / (1 + gap))
    assert lo < .999 * hi and refused(ops, capfd)[0] == pytest.approx(hi, rel=.01)


@pytest.mark.parametrize("nd", [2, 3], ids=["2D", "3D"])
def test_four_laws_in_one_model(ops, capfd, nd):
    """The stiffest particle of now decides, and it is another one after each change."""
    ops.wipe()
    ops.model("basic", "-ndm", nd, "-ndf", nd)
    made = [hs(ops, tag=1, c=1., OCR=1.), sand(ops, tag=2), dp(ops, tag=3, K=3e4, G=2e4, sy=5.)]
    ops.nDMaterial("LadrunoJ2", 4, K0, G0, "-iso", "voce", 5., 0., 0., 0.)
    made.append(dict(law="const", K=K0, G=G0))
    cells = (4, 8) if nd == 2 else (2, 2, 8)
    ops.mpm("grid", 1, "-origin", *[0.] * nd, "-h", .25, "-cells", *cells, "-basis", "bspline2")
    ops.mpm("mode", "explicit")
    for b in range(4):
        ops.mpm("body", b + 1, "box", *[0.] * (nd - 1), .5 * b, *[.25 * n for n in cells[:-1]], .5 * (b + 1), "-ppc", 2, "-mat", b + 1,
                "-rho", 2.)
        saturated(ops, b + 1, "bspline2", nd=nd)
    ops.mpm("pfix", ("ymax", "zmax")[nd - 2], 0.)
    for face, held in WALLS[nd]:
        ops.mpm("fix", face, held)
    ops.mpm("gravity", *[0.] * (nd - 1), -98.1)
    of = np.array(ops.mpm("particleData", "body"), int) - 1

    def check():
        parts = [moduli(ops, dict(d, nd=nd)) for d in made]
        KG = [np.choose(of, [q[i] for q in parts]) for i in (0, 1)]
        edge(ops, capfd, by_hand(ops, dict(nd=nd, grid=OGrid([0.] * nd, .25, cells), fix=WALLS[nd], basis="bspline2"), KG))
    go(ops, 60)
    check()
    for b in (1, 2):
        ops.mpm("stage", b, 1)
        made[b - 1]["stage"] = 1
        check()
    go(ops, 40)
    check()
    for tag, names, d, k in ((1, ("K", "G"), made[3], 40.), (5, ("refShearModulus",), made[1], 9.), (7, ("bulkModulus", "shearModulus"), made[2], .1),
                             (1, ("K", "G"), made[3], 1 / 40.)):
        for i, name in enumerate(names):
            key = {"K": "K", "G": "G", "bulkModulus": "K", "shearModulus": "G", "refShearModulus": "G0"}[name]
            d[key] *= k
            put(ops, tag + i, name, d[key], *([2] if name == "refShearModulus" else []))
        check()
        go(ops, 5)


# --------------------------------------------------------------------------- #
#  A record at the base: `mpm baseAcceleration` (#1639)                         #
# --------------------------------------------------------------------------- #
QUAKES = {"LadrunoHS-2D": (2, LOADS["LadrunoHS"]), "LadrunoHS small-2D": (2, LOADS["LadrunoHS small"]), "LadrunoHS-3D": (3, LOADS["LadrunoHS"]),
          "DruckerPrager-2D": (2, lambda o: dp(o, sy=5.))}


@pytest.mark.parametrize("row", list(QUAKES))
def test_a_base_acceleration_acts_on_the_limit_as_a_load(ops, capfd, tmp_path, row):
    """The record is a body force in the frame of the base and no number of the pencil: the command alone moves no limit. Its steps
    move the stresses, and the limit follows them as after any load, by hand all along. The same accelerations given with `mpm
    gravity` before each step make the same run to the last bit, with the same limits at the same refusals. A restore in the record
    has the limit of the run. (LadrunoSANISAND is not here: on its basis a record with water is refused.)"""
    nd, make = QUAKES[row]
    axes, log, seen = (0, nd - 1), [], []

    def start():
        d = body(ops, make, nd=nd, cells=(4, 6) if nd == 2 else (2, 1, 4), q=5.)
        assert step(ops, 20, .2 * hc(ops))
        walk(ops, d, 2 if d["law"] == "const" else 1)
        go(ops, 100, .3, pencil)
        return d

    def attempt(dt):
        """-> None, or the limit that refuses the step"""
        capfd.readouterr()
        return None if step(ops, 1, dt) else float(LIMIT.search(capfd.readouterr().err)[1])

    def shaken(dt):
        log.append((dt, attempt(dt), ops.mpm("info", "baseAcceleration")[:nd]))
        return log[-1][1] is None
    d = start()
    still = pencil(ops), refused(ops, capfd)[0]
    for axis, a in zip(axes, (5., 7.)):
        ops.timeSeries("Trig", 50 + axis, 0., 1e3, .15)
        ops.mpm("baseAcceleration", "xyz"[axis], 50 + axis, "-factor", a)
    assert (pencil(ops), refused(ops, capfd)[0]) == still, "the command alone moves the limit"
    for i in range(240):
        if i % 8 == 0:
            seen.append(pencil(ops))
            lim = .49 * seen[-1]
        if i % 20 == 19:
            r = by_hand(ops, d)
            assert not shaken(1.06 * .5 * r) and shaken(.98 * .5 * r)
        elif not shaken(lim):
            lim = .49 * pencil(ops)
            assert shaken(lim)
        if i == 110:
            ops.database("File", str(tmp_path / "db"))
            ops.save(1)
            saved = pencil(ops)
    end = state(ops)
    assert d["law"] == "const" or min(seen) < .95 * max(seen), "the record does not move the stiffness"
    ops.restore(1)
    assert pencil(ops) == pytest.approx(saved, rel=1e-9) and max(map(abs, ops.mpm("info", "baseAcceleration")[:nd])) > .1
    edge(ops, capfd, by_hand(ops, d))
    start()
    refused(ops, capfd)
    for dt, lim, a in log:
        ops.mpm("gravity", *[(-9.81 if k == nd - 1 else 0.) - a[k] for k in range(nd)])
        assert attempt(dt) == lim
    assert state(ops) == end
    print("pencil %.4g at rest, %.4g to %.4g in the record; %d of %d steps refused" % (
        still[0], min(seen), max(seen), sum(q[1] is not None for q in log), len(log)))


# --------------------------------------------------------------------------- #
#  The message                                                                  #
# --------------------------------------------------------------------------- #
def test_what_the_message_says(ops, capfd):
    d = run(ops, "HS stage 1")
    lim = pencil(ops)
    capfd.readouterr()
    assert refused(ops, capfd, .52 * lim)[1] is None, "nothing got stiffer"
    assert step(ops, 1, .4 * lim)
    update(ops, "HS", d, 4.)
    assert refused(ops, capfd, .4 * lim)[1] == pytest.approx(4., rel=.02)
    assert refused(ops, capfd, .4 * lim)[1] == pytest.approx(4., rel=.02), "the second time too"
    update(ops, "HS", d, .25)
    assert refused(ops, capfd)[1] is None, "softer"
    update(ops, "HS", d, 4.)
    ops.mpm("reset")
    assert refused(ops, capfd)[1] is None, "after a reset there is no last step"


def test_the_message_names_the_limit_of_the_last_step_and_its_age(ops, capfd):
    """Limit, age and rise against the pencil and the stiffness that this test kept of every step. The limit can be as old as 100
    steps: after 95 small ones under a load that comes, the message gave the one of the start as the one of the last step."""
    d = body(ops, LOADS["LadrunoHS"], q=200., ramp=.1)
    walk(ops, d, 1)
    first, past, ages = pencil(ops), [], []

    def take(n, dt):
        for _ in range(n):
            past.append((.5 * pencil(ops), np.ravel(moduli(ops, d))))
            assert step(ops, 1, dt)

    def told(dt=1.):
        new, r, old, n = refused(ops, capfd, dt, whole=True)
        assert .5 * new == pytest.approx(.5 * pencil(ops), rel=1e-4)
        then, KG = past[-n]
        assert old == pytest.approx(then, rel=1e-3) and r == pytest.approx((np.ravel(moduli(ops, d)) / KG).max(), rel=.01)
        ages.append(n)
        return old, r, n
    take(95, .02 * first)
    old, r, n = told(.499 * first)
    assert n > 50 and r > 2 and past[-1][0] < .7 * old, "the limit in use is not an old one"
    assert told() == (old, r, n), "the second refusal says something else"
    for n in (1, 2, 7, 1, 30):
        take(n, .1 * pencil(ops))
        assert told()[2] <= n
    put(ops, 7, "c", 50., 1)
    d["c"] = 50.
    told()
    assert ages[-2:] == [30, 30] and ages.count(1) == 2, ages


@pytest.mark.parametrize("s", [.25, .7])
def test_a_new_safety_does_not_change_the_limit_of_the_last_step(ops, capfd, s):
    """`mpm safety` after the last step: that one had 0.5 times its pencil, 0.002988 s. The message gave its pencil times the new
    factor: 0.001494 and 0.004183."""
    d = body(ops, LOADS["LadrunoHS"], q=200., ramp=.1)
    walk(ops, d, 1)
    first = pencil(ops)
    assert step(ops, 60, .02 * first)
    ops.mpm("safety", s)
    _, r, old, n = refused(ops, capfd, whole=True)
    assert n == 60 and r > 1.3 and old == pytest.approx(.5 * first, rel=1e-3)
    now = pencil(ops)
    assert step(ops, 1, .1 * now)
    put(ops, 7, "c", 50., 1)
    _, r, old, n = refused(ops, capfd, whole=True)
    assert n == 1 and r > 1.3 and old == pytest.approx(s * now, rel=1e-3), "the next step has the new factor"


def test_a_step_refused_for_a_load_or_a_stage(ops, capfd):
    d = body(ops, LOADS["LadrunoHS"], q=200., ramp=.1)
    assert step(ops, 5, 1e-4)
    assert refused(ops, capfd)[1] is None
    walk(ops, d, 1)
    go(ops, 5, .1, pencil)
    lim = refused(ops, capfd)[0]
    assert step(ops, 1, .45 * lim)
    for _ in range(40):
        ok = step(ops, 1, .49 * lim)
        if not ok:
            break
    assert not ok and refused(ops, capfd, .49 * lim)[1] > 1.01
    body(ops, lambda o: dp(o, sy=1e3, patm=5.), q=200., qx=60.)
    ops.mpm("stage", 1, 0)
    go(ops, 150)
    lim = pencil(ops)
    ops.mpm("stage", 1, 1)
    assert refused(ops, capfd, .4 * lim)[1] > 5.


# --------------------------------------------------------------------------- #
#  Mode A: no limit, but the same answer to `mpm criticalTimeStep`              #
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("kind,f", [("J2 plastic", 16.), ("HS stage 1", 1 / 16.)], ids=["J2-up", "HS-down"])
@pytest.mark.parametrize("mf", [None, "block", "twoLevel"], ids=["assembled", "matrixFree", "coarse cells"])
def test_mode_A_answers_the_same_pencil(ops, mf, kind, f):
    """The coarse cells of the matrix-free solver (#1625) are its preconditioner. Route S has none, and the pencil does not read
    them."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    names, stage, d = material(ops, kind)
    ops.mpm("grid", 1, "-origin", 0., 0., "-h", .25, "-cells", 4, 5, "-basis", "gimp")
    ops.mpm("body", 1, "box", 0., 0., 1., 1., "-ppc", 2, "-mat", 1, "-rho", 2.)
    for face, held in WALLS[2]:
        ops.mpm("fix", face, held)
    ops.mpm("gravity", 1., -9.81)
    ops.mpm("massCutoff", .05)                                    # the one of `by_hand`, and of route S
    d.update(names=names, nd=2, grid=OGrid([0., 0.], .25, (4, 5)), fix=WALLS[2])
    if mf:
        ops.mpm("mode", "implicit", "-matrixFree")
        ops.mpm("solver", "matrixFree", "-tol", 1e-10, "-newmark", .6, .3025, "-precond", mf, *(["-coarseAfter", 0] if mf == "twoLevel" else []))
    else:
        ops.mpm("mode", "implicit")
        ops.system("UmfPack")
        ops.numberer("RCM")
        ops.constraints("Transformation")
        ops.test("NormUnbalance", 1e-8, 40)
        ops.algorithm("Newton")
        ops.integrator("Newmark", .6, .3025)
        ops.analysis("Transient", "-noWarnings")
    assert step(ops, 10, 5e-3)
    if stage is not None:
        walk(ops, d, stage)
    assert step(ops, 20, 5e-3)
    assert pencil(ops) == pytest.approx(by_hand(ops, d), rel=.01)
    update(ops, kind, d, f)
    assert pencil(ops) == pytest.approx(by_hand(ops, d), rel=.01)


# --------------------------------------------------------------------------- #
#  What must not move the limit, and what must not change the answer            #
# --------------------------------------------------------------------------- #
def test_two_updates_in_one_step_and_back(ops):
    d = run(ops, "J2 plastic")
    p = [pencil(ops)]
    for fs in ((16.,), (1.,), (4., 16.)):
        for f in fs:
            update(ops, "J2", d, f)
        p.append(pencil(ops))
    assert p[2] == p[0] and p[3] == p[1] == pytest.approx(p[0] / 4)


def test_a_strength_of_J2_does_not_move_it(ops):
    run(ops, "J2 plastic")
    old = pencil(ops)
    put(ops, 7, "sigmaY", .45)
    assert pencil(ops) == old


@pytest.mark.parametrize("kind", ["DP plastic", "HS stage 0", "HS stage 1", "HS small stage 1"] + SAN1)
def test_an_update_and_then_a_stage(ops, capfd, kind):
    """No step between. With the value that is there already the limit is the one of `mpm stage` alone."""
    lim = {}
    for f in (None, 1., 4.):
        d = body(ops, lambda o: material(o, kind))
        assert step(ops, 30, .2 * hc(ops))
        if f:
            update(ops, kind, d, f)
        walk(ops, d, 1 if d["walk"] is None else d["walk"])
        lim[f] = refused(ops, capfd)[0]
        assert lim[f] == pytest.approx(by_hand(ops, d), **SAME)
    assert lim[1.] == lim[None] and lim[4.] == pytest.approx(lim[None] / 2, rel=.01)


@pytest.mark.parametrize("two", [True, False], ids=["routeS", "routeF"])
@pytest.mark.parametrize("before", [0, 1, 60])
@pytest.mark.parametrize("kind", SAN1)
def test_the_same_value_again_changes_nothing(ops, kind, before, two):
    """Right after `mpm stage 1 1` the elastic tangent of the material is still the one of stage 0. An update to the value
    that is there must not renew it: the limit of route F went up ten times in an earlier form of the repair."""
    after = []
    for again in (False, True):
        d = body(ops, lambda o: material(o, kind), two=two)
        assert before == 0 or step(ops, before, .2 * hc(ops))
        ops.mpm("stage", 1, d["walk"])
        limits = hc(ops), pencil(ops)
        if again:
            update(ops, kind, d, 1.)
            assert (hc(ops), pencil(ops)) == limits
        for _ in range(10):                   # no stress yet: the sand gets stiffer in every step
            assert step(ops, 1, (.02 if before < 60 else .4) * limits[1] if two else .3 * hc(ops))
        after.append(state(ops))
    assert after[0] == after[1]


@pytest.mark.parametrize("kind", ["elastic", "J2 plastic", "HS stage 1"] + SAN1)
def test_only_the_refusal_is_new_not_the_answer(ops, kind):
    end = []
    for limit in ("on", "off"):
        d = run(ops, kind)
        update(ops, kind, d, 4.)
        dt = .4 * pencil(ops)
        ops.mpm("debug", "routeSLimit", limit)
        assert all(step(ops, 1, dt) for _ in range(40))
        end.append(state(ops))
    assert end[0] == end[1]


def test_an_update_before_the_first_step_is_a_body_born_with_it(ops):
    d = body(ops, lambda o: material(o, "elastic"))
    update(ops, "elastic", d, 9.)
    assert step(ops, 30, 3e-4)
    a = state(ops)
    body(ops, lambda o: material(o, "elastic", 9.))
    assert step(ops, 30, 3e-4) and state(ops) == a


def test_permeability_and_fluid_stiffness_cannot_change_in_a_run(ops):
    run(ops, "elastic")
    old = pencil(ops)
    for name in ("perm", "Kf", "permeability"):
        try:
            put(ops, 20, name, 1e-5)
        except Exception:
            pass
        ops.remove("parameter", 20)
    with pytest.raises(Exception):
        saturated(ops, 1, perm=1e-5)
    assert pencil(ops) == old and step(ops, 1, .49 * old)


# --------------------------------------------------------------------------- #
#  Several bodies, materials and Parameters                                     #
# --------------------------------------------------------------------------- #
def layers(ops):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    for tag in (1, 2):
        ops.nDMaterial("ElasticIsotropic", tag, 1e4, .2, 2.)
    ops.nDMaterial("LadrunoJ2", 3, K0, G0, "-iso", "voce", 1e3, 0., 0., 0.)
    ops.mpm("grid", 1, "-origin", 0., 0., "-h", .25, "-cells", 4, 9, "-basis", "gimp")
    ops.mpm("mode", "explicit")
    for b in (1, 2, 3):
        ops.mpm("body", b, "box", 0., .75 * (b - 1), 1., .75 * b, "-ppc", 2, "-mat", b, "-rho", 2.)
        saturated(ops, b)
    ops.mpm("pfix", "ymax", 0.)
    for face, held in WALLS[2]:
        ops.mpm("fix", face, held)
    ops.mpm("gravity", 0., -9.81)
    assert step(ops, 20, 5e-4)


def test_one_parameter_over_two_of_three_bodies(ops, capfd):
    layers(ops)
    old = pencil(ops)
    put(ops, 1, "E", 16e4)
    lim, times = refused(ops, capfd, .45 * old)
    assert times == pytest.approx(16., rel=1e-3) and lim < .3 * old and step(ops, 1, .49 * lim)


def test_a_parameter_over_two_materials_a_removed_one_and_a_removed_host(ops, capfd):
    layers(ops)
    old = pencil(ops)
    ops.parameter(1, "loadPattern", 1, "E")
    ops.addToParameter(1, "loadPattern", 1, "K")
    ops.addToParameter(1, "loadPattern", 1, "G")
    assert ops.getParamValue(1) == 1e4, "the host answers a value of its own"
    ops.updateParameter(1, 16e4)
    lim = refused(ops, capfd, .45 * old)[0]
    assert lim < .2 * old and step(ops, 1, .49 * lim)
    ops.remove("parameter", 1)
    put(ops, 1, "E", 64e4)
    refused(ops, capfd, .49 * lim)
    assert ops.getParamValue(1) == 64e4
    ops.remove("loadPattern", 1)
    ops.updateParameter(1, 1e4)               # no host any more: nothing to reach, and no crash
    ops.wipe()


def test_a_name_that_no_material_answers(ops, capfd):
    """It is reported as before."""
    run(ops, "elastic", n=5)
    old = pencil(ops)
    capfd.readouterr()
    try:
        ops.parameter(5, "loadPattern", 1, "noSuchName")
    except Exception:
        pass
    assert "no particle material answers parameter 'noSuchName'" in capfd.readouterr().err
    if 5 in (ops.getParamTags() or []):
        ops.updateParameter(5, 3.)
    assert pencil(ops) == old
    ops.remove("loadPattern", 1)
    if 5 in (ops.getParamTags() or []):
        ops.updateParameter(5, 4.)
    ops.wipe()


@pytest.mark.parametrize("first", ["element", "pattern"])
def test_an_element_stays_in_a_parameter_whose_other_name_nobody_answers(ops, first):
    """The Parameter of a finite element is also given to the pattern, with a name that no particle knows. It must still
    reach the element when the pattern is gone."""
    run(ops, "elastic", n=3)
    ops.nDMaterial("ElasticIsotropic", 2, 1e4, .2, 2.)
    for i, (x, y) in enumerate(((50., 0.), (51., 0.), (51., 1.), (50., 1.)), 1):
        ops.node(9000 + i, x, y)
        ops.fix(9000 + i, 1, 1)
    ops.element("quad", 9000, 9001, 9002, 9003, 9004, 1., "PlaneStrain", 2)
    where = {"element": ("element", 9000, "E"), "pattern": ("loadPattern", 1, "noSuchName")}
    for command, w in zip((ops.parameter, ops.addToParameter), sorted(where, key=lambda k: k != first)):
        try:
            command(5, *where[w])
        except Exception:
            assert w == "pattern"
    ops.remove("loadPattern", 1)
    k = ops.eleResponse(9000, "material", "1", "tangent")[0]
    ops.updateParameter(5, 2e4)
    assert ops.eleResponse(9000, "material", "1", "tangent")[0] == pytest.approx(2 * k)


def test_two_bodies_in_contact(ops, capfd):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    names, _, d = material(ops, "J2 plastic")
    ops.mpm("grid", 1, "-origin", 0., 0., "-h", .25, "-cells", 4, 6, "-basis", "gimp")
    ops.mpm("mode", "explicit")
    ops.mpm("body", 1, "box", 0., 0., 1., .5, "-ppc", 2, "-mat", 1, "-rho", 2.)
    ops.mpm("body", 2, "box", .25, .5, .75, 1., "-ppc", 2, "-mat", 1, "-rho", 2.)
    ops.mpm("contact", 1, 2, "-mu", .3)
    ops.mpm("fix", "ymin", "xy")
    ops.mpm("gravity", 1., -9.81)
    assert step(ops, 20, 2e-4)
    old = hc(ops)
    update(ops, "J2", dict(d, names=names), 16.)
    lim = refused(ops, capfd, .45 * old)[0]
    assert lim < .26 * old and step(ops, 5, .45 * lim)


# --------------------------------------------------------------------------- #
#  Reset, save and restore                                                      #
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("ask", ["drainedPencil", "undrainedPencil"])
@kinds
def test_the_pencil_right_after_a_restore(ops, tmp_path, kind, ask):
    """It is the one before the save, for every law, also right after an update and right after a walk. Until 2027-01-01
    the command refused there, and the first limit of the run came from the initial tangent (#1578)."""
    def asked():
        return ops.mpm("criticalTimeStep", ask)
    d = run(ops, kind)
    a = [asked()]
    ops.database("File", str(tmp_path / "db"))
    ops.save(1)
    update(ops, kind, d, 4.)
    a.append(asked())
    ops.save(2)
    if d["walk"]:
        d = body(ops, lambda o: material(o, kind), **(dict(g=49.) if "SANI" in kind else dict(q=20.)))
        assert step(ops, 60, .2 * hc(ops))
        ops.mpm("stage", 1, d["walk"])
        a.append(asked())
        ops.database("File", str(tmp_path / "db"))
        ops.save(3)
    for i in reversed(range(len(a))):
        ops.restore(i + 1)
        assert asked() == pytest.approx(a[i], rel=1e-9)


@pytest.mark.parametrize("way", ["reset", "restored in place", "restored anew", "new process"])
@pytest.mark.parametrize("small", [False, True], ids=["", "small"])
def test_c_alone_then_a_reset_or_a_restore(ops, capfd, tmp_path, way, small):
    """No step between. The first limit came from getInitialTangent(), which is never below the one at p_ref: 0.62 and 0.68
    of the right one here. After a reset the stress is zero, and the limit is long."""
    d = soil(ops, small=small)
    if way == "restored in place":            # an FE node keeps the host; the first restore makes the model anew also then
        ops.node(9001, 50., 50.)
        ops.fix(9001, 1, 1)
        ops.database("File", str(tmp_path / "db"))
        ops.save(1)
        ops.restore(1)
    put(ops, 7, "c", 50., 1)
    d["c"] = 50.
    r = by_hand(ops, d)
    if way == "reset":
        ops.mpm("reset")
        r = by_hand(ops, d)
    else:
        ops.database("File", str(tmp_path / "db"))
        ops.save(2)
        if way == "new process":
            ops.wipe()
            from _testbed.subprocess_run import run_python_script
            rc, text = run_python_script(
                "import sys; sys.path.insert(0, %r)\nfrom _testbed import ops\nimport %s as t\nops.model('basic', '-ndm', 2, '-ndf', 2)\n"
                "ops.database('File', %r)\nops.restore(2)\nassert not t.step(ops, 1, %r)\nassert t.step(ops, 1, %r)\n"
                % (str(Path(__file__).parent), Path(__file__).stem, str(tmp_path / "db"), .53 * r, .49 * r))
            assert rc == 0 and float(LIMIT.search(text)[1]) == pytest.approx(r, **SAME), text[-2000:]
            return
        ops.restore(2)
        assert (7 in (ops.getParamTags() or [])) == (way == "restored in place")
    lim, times = refused(ops, capfd, .53 * r)
    assert times is None and lim == pytest.approx(r, **SAME)
    go(ops, 20, .4, pencil)


@pytest.mark.parametrize("kind", ["elastic", "DP plastic", "J2 plastic", "HS stage 0 phi 20", "HS stage 1", "HS small stage 1"] + SAN1)
def test_save_and_restore_on_both_sides_of_an_update(ops, capfd, tmp_path, kind):
    """1 is saved before the update, 2 after it. The step dt is good for 1 and too long for 2. These restores make the model
    anew, without its Parameters."""
    d, f = run(ops, kind), factor(kind)
    ops.database("File", str(tmp_path / "db"))
    ops.save(1)
    old = by_hand(ops, d)
    update(ops, kind, d, f)
    new = by_hand(ops, d)
    ops.save(2)
    ops.restore(1)
    dt = .45 * old
    assert refused(ops, capfd)[0] == pytest.approx(old, **SAME)
    ops.restore(2)
    lim, times = refused(ops, capfd, dt)
    assert times is None and lim == pytest.approx(new, **SAME)
    ops.restore(1)
    assert step(ops, 1, dt)
    update(ops, kind, d, f)
    assert refused(ops, capfd, dt)[1]
    ops.wipe()
    body(ops, lambda o: material(o, kind))
    ops.database("File", str(tmp_path / "db"))
    ops.restore(2)
    assert refused(ops, capfd, dt) == (lim, None) and step(ops, 1, .49 * lim)


@pytest.mark.parametrize("kind", ["elastic", "J2 plastic", "HS stage 1", "SANISAND scheme 1 stage 1"])
def test_a_restore_in_place_keeps_the_parameter(ops, capfd, tmp_path, kind):
    """With an FE node in the model the live host receives, and the Parameters stay. (The first restore from a database
    makes the model anew also then.)"""
    d = body(ops, lambda o: material(o, kind))
    ops.node(9001, 50., 50.)
    ops.fix(9001, 1, 1)
    assert step(ops, 40, .2 * hc(ops))
    if d["walk"] is not None:
        walk(ops, d, d["walk"])
        go(ops, 40)
    ops.database("File", str(tmp_path / "db"))
    ops.save(1)
    ops.restore(1)
    update(ops, kind, d, 1.)
    ops.save(2)
    a = refused(ops, capfd)[0]
    update(ops, kind, d, 4.)
    b = refused(ops, capfd)[0]
    assert b == pytest.approx(a / 2, rel=1e-3)
    ops.restore(2)
    assert sorted(ops.getParamTags()) == [100 + i for i in range(len(d["names"]))], "not a restore in place"
    assert refused(ops, capfd) == (a, None)
    update(ops, kind, d, 4.)
    assert refused(ops, capfd)[0] == b, "the Parameter does not reach the restored materials"
    ops.save(3)
    ops.restore(3)
    assert refused(ops, capfd) == (b, None) and step(ops, 1, .49 * b)


# --------------------------------------------------------------------------- #
#  LadrunoSANISAND: which numbers its first step uses                           #
# --------------------------------------------------------------------------- #
CHANGES = {"G0 x 4": dict(refShearModulus=4 * SAN[0]), "nu": dict(poissonRatio=.45), "void ratio": dict(voidRatio=.5),
           "all": dict(voidRatio=.5, poissonRatio=.45, refShearModulus=SAN[0] / 9)}


@pytest.mark.parametrize("change", CHANGES)
@pytest.mark.parametrize("two", [True, False], ids=["routeS", "routeF"])
@pytest.mark.parametrize("kind", SAN1)
def test_SANISAND_the_second_step_has_the_new_limit_too(ops, kind, two, change):
    """IntScheme 1 starts from the moduli that the last commit left, and the elastic tangent is the one of the last update."""
    d = run(ops, kind, two=two)
    ask = pencil if two else hc
    for i, (name, v) in enumerate(CHANGES[change].items()):
        put(ops, 20 + i, name, v, 1)
        d[{"refShearModulus": "G0", "poissonRatio": "nu", "voidRatio": "e"}[name]] = v
    first = ask(ops)
    if two:
        assert first == pytest.approx(by_hand(ops, d), **SAME)
    assert step(ops, 1, .3 * first)
    second = ask(ops)
    r = right(ops, ask)
    assert first == pytest.approx(r, rel=.05) and second == pytest.approx(r, rel=.05)


@pytest.mark.parametrize("scheme", SCHEMES)
def test_SANISAND_in_a_finite_element_takes_the_new_stiffness_in_the_first_step(ops, scheme):
    """One quad in a K0 state, then a small relief of the top load, with G0 as it was and with 4 G0. The heave is a
    quarter. With IntScheme 1 the first step had the old stiffness until #1615."""
    heave = []
    for f in (1., 4.):
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 2)
        for i, (x, y) in enumerate(((0., 0.), (1., 0.), (1., 1.), (0., 1.)), 1):
            ops.node(i, x, y)
            ops.fix(i, 1, int(i < 3))
        ops.equalDOF(3, 4, 2)
        sand(ops, scheme=SCHEMES[scheme])
        ops.element("quad", 1, 1, 2, 3, 4, 1., "PlaneStrain", 1)
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(3, 0., -100.)
        ops.constraints("Transformation")
        ops.numberer("RCM")
        ops.system("FullGeneral")
        ops.test("NormUnbalance", 1e-7, 100)
        ops.algorithm("KrylovNewton")
        ops.integrator("LoadControl", .02)
        ops.analysis("Static", "-noWarnings")
        ops.updateMaterialStage("-material", 1, "-stage", 0)
        assert ops.analyze(50) == 0
        ops.updateMaterialStage("-material", 1, "-stage", 1)
        assert ops.analyze(5) == 0
        if f != 1.:
            ops.parameter(1, "element", 1, "refShearModulus", 1)
            ops.updateParameter(1, f * SAN[0])
        u = ops.nodeDisp(3, 2)
        ops.integrator("LoadControl", -1e-3)
        assert ops.analyze(1) == 0
        heave.append(ops.nodeDisp(3, 2) - u)
    assert heave[0] > 0 and heave[1] / heave[0] == pytest.approx(.25, rel=.02)


# --------------------------------------------------------------------------- #
#  A current tangent with negative directions                                   #
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("f", [1 / 9, 1 / 16], ids=["ninth", "sixteenth"])
def test_softening_does_not_give_a_limit_of_infinity(ops, capfd, f):
    """LadrunoHS with small strain under a strip load, stiffness lowered. After the first step some current tangents have
    large negative directions, the power iteration ended below zero, and that was read as "no limit": 15 steps of 0.014
    were taken, up to a velocity of 16."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    d = dict(names={"Eur": 105e3, "E50": 35e3, "Eoed": 35e3, "G0": 3e5}, law="const")
    ops.nDMaterial("LadrunoHS", 1, 35e3, 35e3, 105e3, .5, 10., 38., 0., "-nu", .2, "-pref", 100., "-Rf", .9, "-OCR", 1.2, "-stage", 0,
                   "-smallStrain", 3e5, 1e-4)
    ops.nDMaterial("ElasticIsotropic", 9, 2e4, .3, 2.)
    ops.mpm("grid", 1, "-origin", 0., 0., "-h", 1., "-cells", 6, 6, "-basis", "gimp")
    ops.mpm("mode", "explicit")
    ops.mpm("body", 2, "box", 0., 0., 6., 1., "-ppc", 2, "-mat", 9, "-rho", 2.)
    ops.mpm("body", 1, "box", 0., 1., 6., 6., "-ppc", 2, "-mat", 1, "-rho", 2.)
    for b in (1, 2):
        saturated(ops, b, perm=1e-2)
    ops.mpm("pfix", "ymax", 0.)
    ops.mpm("traction", "s", "ymax", 0., 6., 3., 6., 0., -80.)
    for face, held in WALLS[2]:
        ops.mpm("fix", face, held)
    ops.mpm("gravity", 0., -9.81)
    ops.timeSeries("Path", 5, "-time", 0., .5, 1e3, "-values", 0., 1., 1., "-useLast")
    ops.mpm("timeSeries", 5)
    for until in (.25, .5):
        while ops.getTime() < until:
            assert step(ops, 5, min(.35 * pencil(ops), .02)) or step(ops, 1, .15 * pencil(ops))
        if until == .25:
            ops.mpm("stage", 1, 1)
    update(ops, "HS", d, f)
    dt = .3 * pencil(ops)
    assert all(step(ops, 1, dt) for _ in range(10))
    v = vmax(ops)
    for big in (.014, .028):
        assert refused(ops, capfd, big)[0] < .02
    assert vmax(ops) == v < .3
