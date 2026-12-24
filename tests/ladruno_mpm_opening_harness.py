"""WP-320 decks: `mpm opening off | closed` (Ladruno_implementation/320_mpm_opening_memory.md).

Shared by the tests/test_ladruno_mpm_opening_*.py files. Every deck takes `law`: "off" issues no
`mpm opening` command at all, so it runs on a binary without WP-320 and pins today's answer.

* onepoint -- a homogeneous block, every grid node prescribed an affine velocity, so each particle
  sees the strain path of a case of tests/mpm_opening_cases.txt exactly (modes F and A);
* bounce   -- a laterally confined block on a rough base, thrown upwards at 1 m/s: it opens at the
  base, flies, lands and must come back to its volume (modes F, A assembled, A matrix-free);
* undrained -- the saturated column of the 2026-12-23 review, sudden gravity, routes S and E;
* v1       -- the dry column collapse of the V1 campaign.
Units kPa, m, t, s.
"""
from __future__ import annotations

import math
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
CMD_SRC = REPO / "SRC" / "domain" / "pattern" / "ladrunoMPM" / "OPS_LadrunoMPM.cpp"
HOST = 320
PS = [0, 1, 3]                                          # 11, 22, 12 of the 3D order: plane strain


def lst(v):
    return [float(x) for x in (v if isinstance(v, (list, tuple)) else [v])]


def arr(ops, *a):
    return np.array(lst(ops.mpm(*a)))


def has_opening(ops):
    """True when the running binary knows `mpm opening` (WP-320)."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    try:
        ops.mpm("grid", HOST, "-origin", 0.0, 0.0, "-h", 1.0, "-cells", 2, 2)
        ops.mpm("opening", "off")
        return True
    except Exception as exc:
        if "opening" not in str(exc) and not _quiet_unknown(ops):
            raise
        return False
    finally:
        ops.wipe()


def _quiet_unknown(ops):
    """The engine reports a refused command on stderr and raises a bare error; tell an unknown
    subcommand from a broken deck by a command every MPM build has."""
    try:
        ops.mpm("info", "numParticles")
        return True
    except Exception:
        return False


def source_has_opening():
    """True when this source tree implements WP-320 (the command is in the parser)."""
    return CMD_SRC.exists() and '"opening"' in CMD_SRC.read_text(encoding="utf-8", errors="replace")


def material(ops, tag, m, density=2.0):
    """nDMaterial DruckerPrager from (K, G, sigma_y, rho, rho_bar), no hardening of any kind."""
    K, G, sy, rho, rb = m
    ops.nDMaterial("DruckerPrager", tag, K, G, sy, rho, rb, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, density)


def analysis(ops, integrator, tol=1e-12, it=30, system="UmfPack"):
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system(system)
    ops.test("NormDispIncr", tol, it)
    ops.algorithm("Newton")
    ops.integrator(*integrator)
    ops.analysis("Static" if integrator[0] == "LoadControl" else "Transient")


def dF_of(de, nd):
    """The step's deformation gradient whose midpoint increment is the strain de (11 22 33 12 23 31)."""
    D = np.array([[de[0], de[3] / 2, de[5] / 2], [de[3] / 2, de[1], de[4] / 2], [de[5] / 2, de[4] / 2, de[2]]])
    I3 = np.eye(3)
    return (np.linalg.solve(I3 - D / 2, I3 + D / 2))[:nd, :nd]


def block(ops, m, nd, mode, law, basis="gimp", antilocking=False, stage=2, after=False, density=2.0):
    """A 1 m block, h 0.5, 2 particles per cell side, every node driven by the affine `gridvel all`.
    after=True puts `mpm opening` behind the body and the stage (the order must not matter)."""
    ops.wipe()
    ops.model("basic", "-ndm", nd, "-ndf", nd)
    material(ops, 1, m, density)
    ops.mpm("grid", HOST, "-origin", *([-1.0] * nd), "-h", 0.5, "-cells", *([6] * nd), "-basis", basis)
    ops.mpm("mode", "quasiStatic" if mode == "A" else "explicit")
    if law == "closed" and not after:
        ops.mpm("opening", "closed")
    ops.mpm("body", 1, "box", *([0.0] * nd), *([1.0] * nd), "-ppc", 2, "-mat", 1, "-rho", density)
    ops.mpm("massCutoff", 0.0)
    if antilocking:
        ops.mpm("antiLocking", "fbar")
    ops.mpm("gridvel", "all", "box", *([-1.6] * nd), *([2.6] * nd), "affine", *([0.0] * (nd * nd)),
            "ref", *([0.5] * nd))
    if mode == "A":
        analysis(ops, ("LoadControl", 1.0), it=10)
    ops.mpm("stage", 1, stage)
    if law == "closed" and after:
        ops.mpm("opening", "closed")


def onepoint(ops, m, form, path, mode="F", law="off", **kw):
    """Drive the block along the total strains `path`; per step: sigma (6), gap, kind, fraction, tangent
    of the particle that is farthest from the block's mean, i.e. the worst one of the homogeneous block."""
    nd = 3 if form == "3D" else 2
    dt = 1.0 if mode == "A" else 1.0e-4
    block(ops, m, nd, mode, law, **kw)
    out, e0 = [], np.zeros(6)
    for e in path:
        dF = dF_of(np.asarray(e) - e0, nd)
        e0 = np.asarray(e)
        ops.mpm("gridvel", "all", "setAffine", *[float(x) for x in ((dF - np.eye(nd)) / dt).ravel()])
        ops.mpm("analyze", 1, dt)
        s = arr(ops, "particleData", "sigHat")
        if nd == 2:
            s = s.reshape(-1, 3)
            z = arr(ops, "particleData", "sigZZ")
            s6 = np.stack([s[:, 0], s[:, 1], z, s[:, 2], 0 * z, 0 * z], axis=1)
        else:
            s6 = s.reshape(-1, 6)
        r = {"sig": s6, "V": arr(ops, "particleData", "V") / arr(ops, "particleData", "V0")}
        if law == "closed":
            r["g"] = arr(ops, "particleData", "opening")
            r["open"] = arr(ops, "particleResponse", "opening").reshape(-1, 3)      # gap, kind, fraction
            # 36 values per particle in plane strain too: the material answers with its 3D matrix
            C = arr(ops, "particleResponse", "ladrunoTangent").reshape(len(s6), 6, 6)
            r["C"] = C if nd == 3 else C[:, PS][:, :, PS]
        out.append(r)
    return out


# --------------------------------------------------------------------------- #
#  bounce                                                                      #
# --------------------------------------------------------------------------- #
BK, BG, BSY = 1.0e4, 4.6e3, 0.2                        # soft, so that the runs are short
BRHO = math.sqrt(2.0) * math.tan(math.pi / 6) / math.sqrt(9.0 + 12.0 * math.tan(math.pi / 6) ** 2)


def bounce_build(ops, route, law, *, h=0.125, v0=1.0, rho_bar=0.0, flip=0.9, antilocking=False, split=False,
                 mat="dp"):
    """route: "F" explicit, "A" implicit with particle elements, "MF" implicit matrix-free.
    split=True seeds the block as two bodies with a frictional contact row (route F)."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    if mat == "dp":
        material(ops, 1, (BK, BG, BSY, BRHO, rho_bar * BRHO))
    else:
        E = 9 * BK * BG / (3 * BK + BG)
        ops.nDMaterial("ElasticIsotropic", 1, E, (3 * BK - 2 * BG) / (2 * (3 * BK + BG)), 2.0)
    ops.mpm("grid", HOST, "-origin", 0.0, 0.0, "-h", h, "-cells", int(round(0.5 / h)), int(round(2.0 / h)),
            "-basis", "bspline2")
    ops.mpm("mode", *{"F": ("explicit",), "A": ("implicit",), "MF": ("implicit", "-matrixFree")}[route])
    if law == "closed":
        ops.mpm("opening", "closed")
    boxes = [(0.0, 0.5), (0.5, 1.0)] if split else [(0.0, 1.0)]
    for k, (lo, hi) in enumerate(boxes):
        ops.mpm("body", k + 1, "box", 0.0, lo, 0.5, hi, "-ppc", 2, "-mat", 1, "-rho", 2.0)
        ops.mpm("velocity", k + 1, "uniform", 0.0, v0)
    if split:
        ops.mpm("contact", 1, 2, "-mu", 0.3)
    ops.mpm("fix", "xmin", "x")
    ops.mpm("fix", "xmax", "x")
    ops.mpm("fix", "ymin", "xy")
    ops.mpm("gravity", 0.0, -9.81)
    if antilocking:
        ops.mpm("antiLocking", "fbar")
    if route == "F":
        ops.mpm("flip", flip)
    elif route == "A":
        analysis(ops, ("Newmark", 0.6, 0.3025), tol=1e-10, it=40)
    else:
        ops.mpm("solver", "matrixFree", "-newmark", 0.6, 0.3025)
    if mat == "dp":
        ops.mpm("stage", 1, 2)
    return (0.25 * h / math.sqrt((BK + 4 * BG / 3) / 2.0)) if route == "F" else 5.0e-3


def bounce_state(ops, law):
    V, V0, x = arr(ops, "particleData", "V"), arr(ops, "particleData", "V0"), arr(ops, "particleData", "x")
    o = {"V": V.sum() / V0.sum(), "y": x[1::2].mean(), "ymax": x[1::2].max()}
    if law == "closed":
        g = arr(ops, "particleData", "opening")
        o.update(solid=(V * np.exp(-g)).sum() / V0.sum(), nopen=int((g > 0).sum()), gmax=g.max())
    return o


def bounce(ops, route, law, T=None, **kw):
    """The bounce to T; the states at 0.125 s (in flight) and at T."""
    dt = bounce_build(ops, route, law, **kw)
    T = T or (2.0 if route == "F" else 1.0)
    y0 = arr(ops, "particleData", "x")[1::2].mean()
    n1, n = int(round(0.125 / dt)), int(round(T / dt))
    ops.mpm("analyze", n1, dt)
    fly = bounce_state(ops, law)
    ops.mpm("analyze", n - n1, dt)
    end = bounce_state(ops, law)
    for s in (fly, end):
        s["dy"] = s["y"] - y0
    return fly, end


# --------------------------------------------------------------------------- #
#  the undrained column                                                        #
# --------------------------------------------------------------------------- #
def undrained(ops, route, law, T=0.4, confined=False, wall=600.0):
    """The saturated column under sudden gravity, on route S (explicit) or E (implicit).
    K 1e4, G 4600, phi 30, sigma_y 0.1; B 0.75, H 1.5, h 0.125, gimp; Kf 2.2e6, k 1e-7.
    Per step: (t, mean p', mean p, e, front). e is the largest |p' - prediction| over max(mean p', 1 kPa),
    with theta = ln(V / V0) and the prediction K max(0, -theta) under `closed`, K (max theta - theta)
    under `off`: with rho_bar = 0 a particle's p' is its own squeezed volume."""
    K, G, h, B, H = 1.0e4, 4.6e3, 0.125, 0.75, 1.5
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    if route == "E":
        ops.model("basic", "-ndm", 2, "-ndf", 3)
    material(ops, 1, (K, G, 0.1, BRHO, 0.0))
    ops.mpm("grid", HOST, "-origin", 0.0, 0.0, "-h", h, "-cells", 6 if confined else 24, 17, "-basis", "gimp")
    ops.mpm("mode", "explicit" if route == "S" else "implicit")
    if law == "closed":
        ops.mpm("opening", "closed")
    ops.mpm("body", 1, "box", 0.0, 0.0, B, H, "-ppc", 2, "-mat", 1, "-rho", 2.0)
    ops.mpm("twoPhase", 1, "-Kf", 2.2e6, "-poro", 0.4, "-rhoF", 1.0, "-perm", 1.0e-7, 1.0e-7,
            "-stab", "auto", 0.25)
    ops.mpm("fix", "xmin", "x")
    if confined:
        ops.mpm("fix", "xmax", "x")
    ops.mpm("fix", "ymin", "xy")
    ops.mpm("gravity", 0.0, -9.81)
    ops.mpm("stage", 1, 2)
    if route == "S":
        dt = 0.4 * lst(ops.mpm("criticalTimeStep", "drainedPencil"))[0]
    else:
        dt = 2.0e-3
        analysis(ops, ("Newmark", 0.6, 0.3025), tol=1e-9)
    V0 = arr(ops, "particleData", "V0")
    w = V0 / V0.sum()
    mx, out, t, t0 = np.zeros(V0.size), [], 0.0, time.time()
    while t < T - 1e-9 and time.time() - t0 < wall:
        ops.mpm("analyze", 1, dt)
        t += dt
        th = np.log(arr(ops, "particleData", "V") / V0)
        mx = np.maximum(mx, th)
        s, z = arr(ops, "particleData", "sig").reshape(-1, 3), arr(ops, "particleData", "sigZZ")
        pe = -(s[:, 0] + s[:, 1] + z) / 3.0
        pred = K * (np.maximum(-th, 0.0) if law == "closed" else mx - th)
        x = arr(ops, "particleData", "x")[0::2].max()
        out.append((t, float(w @ pe), float(w @ arr(ops, "particleData", "p")),
                    float(np.abs(pe - pred).max() / max(float(w @ pe), 1.0)), float(x)))
    return out


# --------------------------------------------------------------------------- #
#  V1                                                                          #
# --------------------------------------------------------------------------- #
def v1(ops, a, law, nh=8, reach=1.5, wall=3600.0):
    """The V1 column with F-bar, no damping after the release: total and solid volume over V0 at the
    end, and the run-out (printed only: run-out is not a gate of WP-320). `reach`: the grid's length
    beyond R0, in units of the run-out of Lube et al., plus 2 R0."""
    from mpm_opening_reference import G_V1, K_V1, RHO30
    R0, g, rho = 1.0, 9.81, 2.0
    h, H0 = R0 / nh, a * R0
    lube = 1.2 * a if a < 2.3 else 1.9 * a ** (2.0 / 3.0)
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    material(ops, 1, (K_V1, G_V1, 0.2, RHO30, 0.0), rho)
    ops.mpm("grid", HOST, "-origin", 0.0, 0.0, "-h", h, "-cells", math.ceil((R0 + reach * lube + 2 * R0) / h),
            math.ceil((H0 + 2 * h) / h), "-basis", "bspline2")
    ops.mpm("mode", "explicit")
    if law == "closed":
        ops.mpm("opening", "closed")
    ops.mpm("body", 1, "box", 0.0, 0.0, R0, H0, "-ppc", 2, "-mat", 1, "-rho", rho)
    ops.mpm("fix", "xmin", "x")
    ops.mpm("fix", "ymin", "xy")
    ops.mpm("gravity", 0.0, -g)
    ops.mpm("antiLocking", "fbar")
    ops.mpm("stage", 1, 0)
    x, m = arr(ops, "particleData", "x").reshape(-1, 2), arr(ops, "particleData", "m")
    sp = h / 2
    gate = np.where(x[:, 0] > R0 - sp, -0.5 * rho * g * (H0 - x[:, 1]) * sp / m, 0.0)
    t0, t = time.time(), 0.0
    dtmax = 0.25 * lst(ops.mpm("criticalTimeStep"))[0]

    def run(T):
        nonlocal t
        te = t + T
        while t < te - 1e-12:
            if time.time() - t0 > wall:
                raise TimeoutError(f"V1 a = {a}: {wall} s of wall time at t = {t:.3f}")
            dt = min(dtmax, 0.25 * lst(ops.mpm("criticalTimeStep"))[0])
            n = max(1, int(round(0.05 / dt)))
            ops.mpm("analyze", n, dt)
            t += n * dt

    ops.mpm("particleBodyForce", *[float(v) for q in gate for v in (q, 0.0)])
    ops.mpm("damping", "local", 0.8)
    run(1.0)
    ops.mpm("stage", 1, 2)
    run(0.5)
    ops.mpm("particleBodyForce", *([0.0] * (2 * m.size)))
    ops.mpm("damping", "local", 0.0)
    run(3.0 + 2.0 * math.sqrt(a))
    V, V0 = arr(ops, "particleData", "V"), arr(ops, "particleData", "V0")
    gap = arr(ops, "particleData", "opening") if law == "closed" else 0 * V
    x, lp = arr(ops, "particleData", "x"), arr(ops, "particleData", "lp")
    return {"V": V.sum() / V0.sum(), "solid": (V * np.exp(-gap)).sum() / V0.sum(),
            "runout": float((x[0::2] + lp[0::2]).max() - R0), "wall": time.time() - t0}


# --------------------------------------------------------------------------- #
#  the geostatic column (O4)                                                    #
# --------------------------------------------------------------------------- #
def geostatic(ops, mode, law):
    """A confined DruckerPrager column, V1's moduli, phi 30, sigma_y 5 kPa so that its light top row
    stays away from the cut-off: gravity in stage 0, then stage 2 and a hold."""
    from mpm_opening_reference import G_V1, K_V1, RHO30
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    material(ops, 1, (K_V1, G_V1, 5.0, RHO30, 0.5 * RHO30))
    ops.mpm("grid", HOST, "-origin", 0.0, 0.0, "-h", 0.25, "-cells", 2, 9, "-basis", "bspline2")
    ops.mpm("mode", "explicit" if mode == "F" else "quasiStatic")
    if law == "closed":
        ops.mpm("opening", "closed")
    ops.mpm("body", 1, "box", 0.0, 0.0, 0.5, 2.0, "-ppc", 2, "-mat", 1, "-rho", 2.0)
    ops.mpm("fix", "xmin", "x")
    ops.mpm("fix", "xmax", "x")
    ops.mpm("fix", "ymin", "y")
    ops.mpm("gravity", 0.0, -9.81)
    ops.mpm("stage", 1, 0)
    if mode == "F":
        ops.mpm("damping", "local", 0.8)
        dt = 0.25 * lst(ops.mpm("criticalTimeStep"))[0]
        steps = (1500, 500)
    else:
        ops.timeSeries("Path", HOST, "-time", 0.0, 1.0, 1.0e9, "-values", 0.0, 1.0, 1.0)
        ops.mpm("timeSeries", HOST)
        analysis(ops, ("LoadControl", 0.1), tol=1e-10)
        dt, steps = 0.1, (10, 5)
    ops.mpm("analyze", steps[0], dt)
    ops.mpm("stage", 1, 2)
    ops.mpm("analyze", steps[1], dt)
    return state(ops)


def state(ops):
    return {f: arr(ops, "particleData", f) for f in ("x", "v", "V", "sig", "sigZZ", "epsHat")}


def max_rel_diff(a, b):
    """The largest difference of two states, each field against its own largest value."""
    return max(float(np.abs(a[f] - b[f]).max() / max(np.abs(b[f]).max(), 1e-12)) for f in b)
