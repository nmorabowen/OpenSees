"""WP-318: the decks of the mode-A tangent and mass cut-off gates (used by test_ladruno_mpm_modea_tangent.py).

Normative text: Ladruno_implementation/318_mpm_modea_tangent.md, section 4 (gates) and 5 (decks).

  block          a strained block on a fixed base, pushed at the top; every particle has a deformed F_n
  particle       one particle of that block as the oracle sees it (tests/mpm_modea_tangent_reference.py),
                 with the binary's own matrices and forces for the same trial displacements
  cutoff         two blocks with unequal particle masses, and the same model with equal ones
  active_nodes   the active node set under a cut-off rule, in numpy (gimp and bspline2, 2D)
  twophase_cutoff  a two-phase block under a light one-phase one, with its displacement and pressure nodes
  vertical_cut   an undrained vertical cut under rising gravity, plain Newton
  slope          the V2 slope under rising gravity, with the campaign's solution ladder
  bits           hashes of the particle state of many decks (`python ladruno_mpm_modea_tangent_harness.py out.json`)
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mpm_modea_tangent_reference as T  # noqa: E402


def as_list(v):
    return [float(x) for x in (v if isinstance(v, (list, tuple)) else [v])]


def data(ops, field):
    return np.array(as_list(ops.mpm("particleData", field)))


def has_tangent(ops):
    """Does this binary know `mpm tangent`?"""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.mpm("grid", 1, "-origin", 0.0, 0.0, "-h", 1.0, "-cells", 2, 2)
    try:
        ops.mpm("tangent", "full")
        return True
    except Exception:
        return False
    finally:
        ops.wipe()


# --------------------------------------------------------------------------- #
#  The strained block                                                          #
# --------------------------------------------------------------------------- #
H = 0.5


def analysis(ops, system="UmfPack", steps=16, twophase=False, tol=None):
    """The assembled solver of the blocks."""
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system(system)
    ops.test("NormDispIncr", tol or (1e-7 if twophase else 1e-11), 40, 0)
    ops.algorithm("Newton")
    if twophase:
        ops.integrator("Newmark", 0.5, 0.25)
        ops.analysis("Transient")
    else:
        ops.integrator("LoadControl", 1.0 / steps)
        ops.analysis("Static")


def block(ops, d, basis, fbar, mat, level, tangent=None, betaK=0.0, twophase=False, system="UmfPack",
          matrix_free=False, small=False, steps=16, run=True, tol=None, leave=0, alphaM=0.0):
    """A block of n x n (x n) cells, 2 particles per cell and axis, on `fix ymin xy` (3D: `zmin xyz`).

    The nodes at the top move sideways and down in `steps` steps. mat: "el" (ElasticIsotropic), "j2" (LadrunoJ2 that
    has yielded), "j2e" (LadrunoJ2 below yield) or "dp" (DruckerPrager, not associated, that has yielded). level: 1e-3 or
    1e-2, the size of max |sigma| / E. tol: another tolerance for Newton. leave: the last `leave` steps are not run."""
    n, nu = (3 if d == 2 else 2), 0.3
    E = 1.0e6 if twophase else 1.0e4
    top = n * H
    sy = {"el": 0.0, "j2": 1.15 * level * E, "j2e": 100.0 * level * E, "dp": 1.15 * level * E}[mat]
    push = (2.5 if mat in ("j2", "dp") else 1.0) * level * top
    ops.wipe()
    ops.model("basic", "-ndm", d, "-ndf", d)
    if mat == "el":
        ops.nDMaterial("ElasticIsotropic", 1, E, nu)
    elif mat == "dp":                               # friction 0.2, dilation 0.05, no hardening
        ops.nDMaterial("DruckerPrager", 1, E / 3 / (1 - 2 * nu), E / 2 / (1 + nu), sy, 0.2, 0.05, *[0.0] * 7)
    else:
        ops.nDMaterial("LadrunoJ2", 1, E / 3 / (1 - 2 * nu), E / 2 / (1 + nu), "-iso", "voce", sy, 0.0, 0.0, 0.0)
    cells = [n + 2, n + 2] if d == 2 else [n + 1, n + 1, n + 2]
    ops.mpm("grid", 1, "-origin", *[0.0] * d, "-h", H, "-cells", *cells, "-basis", basis)
    ops.mpm("mode", "implicit" if twophase or betaK else "quasiStatic", *(["-matrixFree"] if matrix_free else []))
    if small:
        ops.mpm("kinematics", "small")
    lo, hi = ([H, 0.0], [H + top, top]) if d == 2 else ([0.0] * 3, [top] * 3)
    ops.mpm("body", 1, "box", *lo, *hi, "-ppc", 2, "-mat", 1, "-rho", 2000.0 if twophase else 1.0)
    if twophase:
        ops.mpm("twoPhase", 1, "-Kf", 2.2e6, "-poro", 0.4, "-rhoF", 1000.0, "-perm", *[1e-6] * d)
    ops.mpm("fix", "ymin" if d == 2 else "zmin", "xy" if d == 2 else "xyz")
    if fbar:
        ops.mpm("antiLocking", "fbar")
    if tangent:
        ops.mpm("tangent", tangent)
    if betaK:
        ops.mpm("rayleigh", alphaM, betaK)
    v = [2.0 * push, -push] if d == 2 else [2.0 * push, 0.7 * push, -push]
    ops.mpm("gridvel", "top", "box", *[-9.0] * (d - 1), top - 0.25 * H, *[9.0] * d, "v", *v)
    if matrix_free:
        ops.mpm("solver", "matrixFree", "-tol", 1e-12)
    else:
        analysis(ops, system, steps, twophase or betaK > 0.0, tol)
    ops.mpm("cut", 2.0, 6)
    m = dict(d=d, basis=basis, fbar=fbar, mat=mat, E=E, nu=nu, sy=sy, twophase=twophase,
             x0=data(ops, "x").reshape(-1, d))
    if run:
        if ops.mpm("analyze", steps - leave, 1.0 / steps) != 0:
            raise RuntimeError("the strained block did not converge")
        m["N"] = int(ops.mpm("info", "numParticles"))
        m["zz"] = data(ops, "sigZZ") if d == 2 else None      # read before any debug hook moves the material
        m["x"], m["F"] = data(ops, "x").reshape(-1, d), data(ops, "F").reshape(-1, d, d)
        m["eps"], m["sigHat"] = data(ops, "epsHat"), data(ops, "sigHat")
        m["V0"], m["sig0"] = data(ops, "V0"), data(ops, "sig0")
        m["level"] = np.abs(data(ops, "sig")).max() / E
        m["defgrad"], m["retries"] = np.abs(m["F"] - np.eye(d)).max(), int(ops.mpm("info", "retries"))
    return m


def _bspline2(r):
    a = abs(r)
    if a <= 0.5:
        return 0.75 - r * r, -2.0 * r
    return (0.5 * (1.5 - a) ** 2, -math.copysign(1.5 - a, r)) if a < 1.5 else (0.0, 0.0)


def _component_gradients(m, x, X, dS):
    """The gradients of the B-spline particles near the `fix` face: the image about the face enters the fixed
    components with a minus sign. Both sums are divided by the unsigned one, as the binary's dS is."""
    d, ax, n = m["d"], m["d"] - 1, len(X)
    W, dW, S, dSg = (np.zeros((n, d)) for _ in range(4))
    for a in range(n):
        for e in range(d):
            s, g = _bspline2((x[e] - X[a, e]) / H)
            W[a, e], dW[a, e], S[a, e], dSg[a, e] = s, g / H, s, g / H
            if e == ax and X[a, e] > 1e-9:
                s, g = _bspline2((x[e] + X[a, e]) / H)
                W[a, e] += s
                dW[a, e] += g / H
                S[a, e] -= s
                dSg[a, e] -= g / H

    def product(f, df):
        return f.prod(1), np.array([[df[a, e] * np.prod(np.delete(f[a], e)) for e in range(d)] for a in range(n)])

    w, dw = product(W, dW)
    s, ds = product(S, dSg)
    tot, gtot = w.sum(), dw.sum(0)
    if not np.allclose((dw - (w / tot)[:, None] * gtot) / tot, dS, atol=1e-9):
        raise AssertionError("the rebuilt B-spline gradients do not match the binary's dS")
    return np.repeat(((ds - (s / tot)[:, None] * gtot) / tot)[:, None, :], d, 1)      # every component is fixed


def blocks_json(ops, p, su, sv=0.0):
    f = os.path.join(tempfile.gettempdir(), f"wp318_blocks_{os.getpid()}.json")
    try:
        ops.mpm("debug", "particleBlocks", p, f, su, 0.0, sv, 0.0, 0.0, 0.0)
        with open(f, encoding="utf-8") as h:
            return json.load(h)
    finally:
        if os.path.exists(f):
            os.remove(f)


def particle(ops, m, p, su):
    """(Particle, u, K, R): particle p at the trial u_j = su sin(1.7 j + 0.3) of `debug particleBlocks`, with
    the binary's stiffness and static force on the displacement DOFs."""
    d = m["d"]
    J = blocks_json(ops, p, su)
    nv, ndf, X, dS = (3 if d == 2 else 6), J["ndf"], np.array(J["coords"]), np.array(J["dS"])
    x, eps, sh = m["x"][p], m["eps"][nv * p:nv * p + nv], m["sigHat"][nv * p:nv * p + nv]
    grads = np.repeat(dS[:, None, :], d, 1)
    if m["basis"] == "bspline2":
        grads = _component_gradients(m, x, X, dS)
    corners = gN = None
    if m["fbar"]:
        cell = np.floor(x / H + 1e-12) * H
        corners, rows = [], []
        for k in range(2 ** d):
            b = np.array([(k >> e) & 1 for e in range(d)])
            corners.append(int(np.where(np.all(np.abs(X - (cell + b * H)) < 1e-9, 1))[0][0]))
            rows.append((2 * b - 1) * 0.5 ** (d - 1) / H)
        gN = np.array(rows)
    if m["mat"] == "el":
        mat = T.Elastic(m["E"], m["nu"])
    else:                                           # the plastic strain, from the committed stress
        t = np.zeros((3, 3))
        t[:d, :d] = T.to_tensor(d, sh)
        if d == 2:
            t[2, 2] = m["zz"][p]
        e3 = T._dev3(d, eps)
        dev = lambda q: q - np.trace(q) / 3 * np.eye(3)  # noqa: E731
        mat = T.J2(m["E"], m["nu"], m["sy"], dev(e3) - dev(t) * (1 + m["nu"]) / m["E"])
    P = T.Particle(d, grads, m["F"][p], eps, m["sig0"][nv * p:nv * p + nv], m["V0"][p], mat, corners, gN)
    iu = [ndf * a + i for a in range(J["nen"]) for i in range(d)]
    return P, np.array(J["trial"]["u"]), np.array(J["K"])[np.ix_(iu, iu)], np.array(J["R_static"])[iu]


# --------------------------------------------------------------------------- #
#  The mass cut-off                                                            #
# --------------------------------------------------------------------------- #
# case: the boxes (x0, y0, x1, y1, ppc). "size": the same density in both gives masses 4 : 1.
BOXES = {"far": [(2.0, 0.0, 5.0, 2.0, 2), (10.0, 0.0, 12.0, 2.0, 2)],
         "touch": [(2.0, 0.0, 5.0, 1.0, 2), (2.0, 1.0, 5.0, 2.0, 2)],
         "size": [(2.0, 0.0, 5.0, 1.0, 2), (2.0, 1.0, 5.0, 2.0, 4)]}


def cutoff(ops, case, basis, off, rho2, matrix_free=False, rho1=1000.0, bodies=2, tangent=None):
    """One quasi-static step without gravity: two blocks with an initial stress relax. The side faces sit
    `off` cells past a grid line. The particle mass enters this model through the cut-off alone.
    bodies=1 leaves the second block out."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.nDMaterial("ElasticIsotropic", 1, 2e7, 0.25)
    ops.mpm("grid", 1, "-origin", 0.0, 0.0, "-h", H, "-cells", 30, 6, "-basis", basis)
    ops.mpm("mode", "quasiStatic", *(["-matrixFree"] if matrix_free else []))
    if tangent:
        ops.mpm("tangent", tangent)
    for k, (x0, y0, x1, y1, ppc) in enumerate(BOXES[case][:bodies]):
        ops.mpm("body", k + 1, "box", x0, y0, x1, y1, "-ppc", ppc, "-mat", 1, "-rho", (rho1, rho2)[k])
        ops.mpm("shift", k + 1, off * H, 0.0)
        ops.mpm("stress", k + 1, "uniform", -5e3, -2e3, 0.0, 5e2)
    ops.mpm("gridvel", "a", "box", 3.4, 0.0, 3.6, 2.6, "v", 0.0, "free")
    if case == "far" and bodies == 2:
        ops.mpm("gridvel", "b", "box", 10.9, 0.0, 11.1, 2.6, "v", 0.0, "free")
    ops.mpm("fix", "ymin", "xy")
    r = dict(x=data(ops, "x").reshape(-1, 2), lp=data(ops, "lp").reshape(-1, 2), m=data(ops, "m"),
             body=data(ops, "body").astype(int), basis=basis)
    if matrix_free:
        ops.mpm("solver", "matrixFree", "-tol", 1e-12)
    else:
        ops.constraints("Transformation")
        ops.numberer("RCM")
        ops.system("UmfPack")
        ops.test("NormUnbalance", 1e-8, 25, 0)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0)
        ops.analysis("Static")
    if ops.mpm("analyze", 1, 1.0) != 0:
        raise RuntimeError("the cut-off deck did not converge")
    r["sig"], r["nodes"] = data(ops, "sig"), int(ops.mpm("info", "gridNodes"))
    return r


def _weight1(basis, r, lp):
    r = abs(r)
    if basis == "bspline2":
        return _bspline2(r / H)[0]
    if r < lp:
        return 1 - (r * r + lp * lp) / (2 * H * lp)
    if r < H - lp:
        return 1 - r / H
    return (H + lp - r) ** 2 / (4 * H * lp) if r < H + lp else 0.0


def active_nodes(x, lp, m, body, basis, rule, cm=0.05):
    """The active nodes (i, j) of a 2D model whose only `fix` face is ymin. rule: "weight" (section 3),
    "global" (today: the heaviest particle of the model), "local" (the heaviest particle in reach),
    "body" (each body against its own heaviest particle)."""
    S = {}
    for p in range(len(x)):
        i0 = [int(math.floor(x[p, e] / H)) for e in (0, 1)]
        for i in range(i0[0] - 1, i0[0] + 3):
            for j in range(i0[1] - 1, i0[1] + 3):
                w = _weight1(basis, x[p, 0] - i * H, lp[p, 0]) * _weight1(basis, x[p, 1] - j * H, lp[p, 1])
                if w > 0.0 and i >= 0 and (j >= 0 or basis == "bspline2"):
                    S.setdefault((i, abs(j)), []).append((p, w))
    out = set()
    for node, entries in S.items():
        f = 2.0 if basis == "bspline2" and node[1] == 0 else 1.0
        mass = f * sum(w * m[p] for p, w in entries)
        if rule == "weight":
            on = f * sum(w for _, w in entries) > cm
        elif rule == "global":
            on = mass > cm * m.max()
        elif rule == "local":
            on = mass > cm * max(m[p] for p, _ in entries)
        elif rule == "body":
            on = any(f * sum(w * m[p] for p, w in entries if body[p] == b) > cm * m[body == b].max()
                     for b in {body[p] for p, _ in entries})
        else:
            raise ValueError(rule)
        if on:
            out.add(node)
    return out


def twophase_cutoff(ops, basis, off, rho_top=600.0):
    """A two-phase block (rho 2000) under a one-phase one (rho_top), one implicit step. Returns the active
    displacement nodes and the active pressure nodes, as (i, j), with the particle data active_nodes needs."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.nDMaterial("ElasticIsotropic", 1, 2e4, 0.25)
    ops.mpm("grid", 1, "-origin", 0.0, 0.0, "-h", H, "-cells", 12, 6, "-basis", basis)
    ops.mpm("mode", "implicit")
    for k, rho in ((1, 2000.0), (2, rho_top)):
        ops.mpm("body", k, "box", 1.0, k - 1.0, 4.0, float(k), "-ppc", 2, "-mat", 1, "-rho", rho)
        ops.mpm("shift", k, off * H, 0.0)
    ops.mpm("twoPhase", 1, "-Kf", 2.2e6, "-poro", 0.4, "-rhoF", 1000.0, "-perm", 1e-4, 1e-4)
    ops.mpm("fix", "ymin", "xy")
    ops.mpm("gravity", 0.0, -1.0)
    r = dict(x=data(ops, "x").reshape(-1, 2), lp=data(ops, "lp").reshape(-1, 2), m=data(ops, "m"),
             body=data(ops, "body").astype(int))
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.test("NormDispIncr", 1e-7, 25, 0)
    ops.algorithm("Newton")
    ops.integrator("Newmark", 0.5, 0.25)
    ops.analysis("Transient")
    if ops.mpm("analyze", 1, 1e-3) != 0:
        raise RuntimeError("the two-phase cut-off deck did not converge")
    r["u"], r["p"] = set(), set()
    for tag in ops.getNodeTags():
        node = tuple(int(round(c / H)) for c in ops.nodeCoord(tag))
        r["u"].add(node)
        if 3 not in as_list(ops.getFixedDOFs(tag)):
            r["p"].add(node)
    return r


# --------------------------------------------------------------------------- #
#  Collapse decks                                                              #
# --------------------------------------------------------------------------- #
def vertical_cut(ops, fbar=False, tangent=None, end=4.5, wall=60.0):
    """An undrained vertical cut: H 4 m, c_u 10 kPa, E 1e4 kPa, nu 0.3, a 2 m thick base, 4 m of soil behind the
    face and 4 m in front, h 0.5 m, gimp, 2 x 2 particles per cell. gamma H / c_u = t rises by 0.1 per step.
    Plain Newton (NormUnbalance 1e-5 kN, 30 iterations); a failed step is halved, an accepted one doubled."""
    cu, E, nu = 10.0, 1.0e4, 0.3
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.nDMaterial("LadrunoJ2", 1, E / 3 / (1 - 2 * nu), E / 2 / (1 + nu), "-iso", "voce", math.sqrt(3) * cu,
                   0.0, 0.0, 0.0)
    ops.timeSeries("Path", 7, "-time", 0.0, 100.0, "-values", 0.0, 100.0)
    ops.mpm("grid", 1, "-origin", 0.0, 0.0, "-h", 0.5, "-cells", 16, 14, "-basis", "gimp")
    ops.mpm("mode", "quasiStatic")
    ops.mpm("body", 1, "box", 0.0, 0.0, 8.0, 2.0, "-ppc", 2, "-mat", 1, "-rho", 1.0)
    ops.mpm("body", 2, "box", 0.0, 2.0, 4.0, 6.0, "-ppc", 2, "-mat", 1, "-rho", 1.0)
    for face, comp in (("xmin", "x"), ("xmax", "x"), ("ymin", "xy")):
        ops.mpm("fix", face, comp)
    ops.mpm("gravity", 0.0, -cu / 4.0)
    ops.mpm("timeSeries", 7)
    ops.mpm("cut", 2.0, 0)
    if fbar:
        ops.mpm("antiLocking", "fbar")
    if tangent:
        ops.mpm("tangent", tangent)
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.integrator("LoadControl", 1.0)
    ops.test("NormUnbalance", 1e-5, 30, 0)
    ops.algorithm("Newton")
    ops.analysis("Static")
    t0, t, dt, failed = time.time(), 0.0, 0.1, 0
    while t < end - 1e-9 and dt > 1e-3 and failed < 60 and time.time() - t0 < wall:
        s = min(dt, end - t)
        try:
            ok = ops.mpm("analyze", 1, s) == 0
        except Exception:
            ok = False
        if ok:
            t, dt = t + s, min(0.1, 2 * dt)
        else:
            failed, dt = failed + 1, s / 2
    return dict(load=t, failed=failed, wall=time.time() - t0)


LADDER = (("KrylovNewton", 1e-3, 40), ("NewtonLineSearch", 1e-3, 60), ("KrylovNewton", 1e-2, 80))


def slope(ops, r, tangent=None, lam_end=1.5, wall=600.0, stop_ratio=None, stiffness=1.0, fine=None, basis="gimp",
          fbar=True):
    """The V2 slope of the validation campaign (r cells over H = 10 m; gimp, fbar, LadrunoJ2) with the
    campaign's ladder: three tries per step, a failed step is halved, an accepted one doubled. Steps end at most
    0.02 apart in lambda up to 1.2 and 0.01 beyond. Returns lam, W (section 1) and the failed attempts so far, one entry per accepted step.

    stop_ratio: stop once kappa = lam c_el / W is below 1 / stop_ratio. The rest is for Amendment 4 of the brief
    (mpm_slope_collapse_moving.py), not for a gate: stiffness multiplies E; fine = (lambda, factor) makes the steps
    shorter by `factor` from that load on; basis and fbar."""
    import mpm_slope_collapse as C
    h, cu = 10.0 / r, 50.0
    sp, E = h / 2, stiffness * 1000.0 * cu
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.nDMaterial("LadrunoJ2", 1, E / 3 / 0.4, E / 2.6, "-iso", "voce", math.sqrt(3) * cu, 0.0, 0.0, 0.0)
    ops.timeSeries("Path", 7, "-time", 0.0, 300.0, 1e9, "-values", 0.0, 1.0, 1.0)
    ops.mpm("grid", 1, "-origin", 0.0, 0.0, "-h", h, "-cells", round(40 / h), round(17 / h), "-basis", basis)
    ops.mpm("mode", "quasiStatic")
    n = 0
    for i in range(round(40 / sp)):
        x, j = (i + 0.5) * sp, 0
        while (j + 0.5) * sp < C.surface(x):
            n += 1
            ops.mpm("particle", n, 1, 1, 2.0, sp * sp, "-x", x, (j + 0.5) * sp, "-lp", sp / 2, sp / 2)
            j += 1
    for face, comp in (("xmin", "x"), ("xmax", "x"), ("ymin", "xy")):
        ops.mpm("fix", face, comp)
    ops.mpm("gravity", 0.0, -30.0)
    ops.mpm("timeSeries", 7)
    if fbar:
        ops.mpm("antiLocking", "fbar")
    if tangent:
        ops.mpm("tangent", tangent)
    ops.mpm("cut", 2.0, 0)
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.integrator("LoadControl", 1.0)
    ops.test("NormUnbalance", 1e-3, 40, 0)
    ops.algorithm("Newton")
    ops.analysis("Static")
    y0, V0 = data(ops, "x")[1::2], data(ops, "V0")
    lam, W, failed_at, t, dt, failed, relaxed, halved, t0 = [], [], [], 0.0, 2.0, 0, 0, 0, time.time()
    while t < 100 * lam_end - 1e-9 and dt > 5e-4 and time.time() - t0 < wall:
        most = 2.0 if t < 120 - 1e-9 else 1.0
        if fine and t >= 100 * fine[0] - 1e-9:
            most *= fine[1]
        s, ok = min(dt, most), False
        for alg, tol, it in LADDER:
            ops.test("NormUnbalance", tol, it, 0)
            ops.algorithm(alg)
            try:
                ok = ops.mpm("analyze", 1, s) == 0
            except Exception:
                ok = False
            if ok:
                relaxed += tol > 5e-3
                break
            failed += 1
        if not ok:
            halved, dt = halved + 1, s / 2
            continue
        t, dt = t + s, min(2.0, 2 * dt)
        lam.append(t / 100)
        failed_at.append(failed)
        W.append(float(np.sum(V0 * (y0 - data(ops, "x")[1::2])) / np.sum(V0)))
        if stop_ratio and lam[-1] > C.LAM_EL and \
                lam[-1] * C.elastic_compliance(lam, W) / W[-1] < 1.0 / stop_ratio:
            break
    return dict(lam=lam, W=W, failed_at=failed_at, failed=failed, relaxed=relaxed, halved=halved, n=n, wall=time.time() - t0)


# --------------------------------------------------------------------------- #
#  T4: the bits of `mpm tangent reduced`                                       #
# --------------------------------------------------------------------------- #
FIELDS = ("x", "v", "sig", "epsHat", "F")
CASES = ("cantilever_qs_r1", "column_selfweight_qs", "column_selfweight_small_qs", "retry_bar",
         "reseed_bar_normal", "restart_bar", "restart_footing", "recorder_sync_cantilever")


class Reduced:
    """`ops` with `mpm tangent reduced` after every `mpm grid`, for decks written before WP-318."""

    def __init__(self, ops):
        self._ops = ops

    def __getattr__(self, name):
        return getattr(self._ops, name)

    def mpm(self, *a):
        r = self._ops.mpm(*a)
        if a and a[0] == "grid":
            self._ops.mpm("tangent", "reduced")
        return r


def bits(ops):
    """{deck: hash of the particle state at its end}. On a build that knows `mpm tangent` every deck runs under
    `reduced`; on the build before WP-318 as it is."""
    import ladruno_mpm_implicit_harness as I
    known = has_tangent(ops)
    o = Reduced(ops) if known else ops
    out = {"has_tangent": known}

    def keep(name):
        h = hashlib.sha256()
        for f in FIELDS:
            h.update(data(ops, f).tobytes())
        out[name] = h.hexdigest()

    for d in (2, 3):
        for basis in ("gimp", "bspline2"):
            for fbar in (0, 1):
                for mat in ("el", "j2"):
                    block(o, d, basis, fbar, mat, 1e-2)
                    keep(f"block {d} {basis} {fbar} {mat}")
    for basis in ("gimp", "bspline2"):
        block(o, 2, basis, 0, "el", 1e-2, betaK=0.02)
        keep(f"betaK {basis}")
        block(o, 2, basis, 0, "el", 1e-3, twophase=True)
        keep(f"two-phase {basis}")
        for fbar in (0, 1):
            block(o, 2, basis, fbar, "j2", 1e-2, matrix_free=True)
            keep(f"matrix-free {basis} {fbar}")
        for case in BOXES:
            for mf in (False, True):
                cutoff(o, case, basis, 0.25 if basis == "gimp" else 0.10, 4000.0 if case == "size" else 1000.0, mf)
                keep(f"cut-off {case} {basis} {mf}")
    for name in CASES:
        r = I.run_python(I.case_by_name(name), o)
        if r["stopped"] is not None:
            raise RuntimeError(f"{name} stopped at step {r['stopped']}")
        keep(name)
    ops.wipe()
    return out


if __name__ == "__main__":
    from _testbed import ops as _o
    Path(sys.argv[1]).write_text(json.dumps(bits(_o)), encoding="utf-8")
