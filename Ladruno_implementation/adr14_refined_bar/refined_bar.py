"""WP-1423, ADR 14 section 10: LadrunoRebarBuckling against a refined model of the same bar.

The bar between two ties is 20 corotational forceBeamColumn elements with fiber sections (Steel02,
round section, 40 strips), both ends clamped against rotation, bowed L/1000 at mid-length: the
modelling of Bosco et al., Engineering Structures 323 (2025) 119293, section 2. Its average stress
(axial force / area) against its average strain (shortening / L) is what the wrapper stands for, so
the wrapper over the same Steel02 is driven along the refined bar's own strains and compared.

    python refined_bar.py [--dist <folder with opensees.pyd/.so>] [--jobs 8]

About 20 s on 8 processes. Prints, for each law, slenderness and -restraighten option, on the
branches that reload into tension: the largest stress over the bare bar, and the mean and rms of
(wrapper - refined bar)/fy; and the energy of the loops over the refined bar's.
"""
import argparse
import math
import multiprocessing as mp
import os
import sys

FY, E, L, NE = 420.0, 200000.0, 240.0, 20
SLENDERNESS = (6.0, 10.0, 15.0)
HISTORIES = {
    "cycles 2, 3 %": [0.02, -0.02, 0.03, -0.03, 0.03],
    "cycles 1 %": [0.01, -0.01, 0.01, -0.01, 0.01],
    "repeated 2 %": [0.02, -0.02, 0.02, -0.02, 0.02, -0.02, 0.02],
    "growing": [0.005, -0.005, 0.01, -0.01, 0.015, -0.015, 0.02, -0.02, 0.025, -0.025, 0.03, -0.03, 0.03],
    "partial": [0.02, -0.02, 0.0, -0.02, 0.01, -0.02, 0.02, -0.01, 0.025],
}
OPTIONS = {"c 1": ("c", 1.0), "c 0.5": ("c", 0.5), "lambda": ("lambda",)}


def _ops(dist):
    if dist:
        if hasattr(os, "add_dll_directory"):
            os.add_dll_directory(os.path.abspath(dist))
        sys.path.insert(0, os.path.abspath(dist))
    try:
        import opensees as ops
    except ModuleNotFoundError:
        import openseespy.opensees as ops
    return ops


def _steel(ops, tag):
    ops.uniaxialMaterial("Steel02", tag, FY, E, 0.01, 20.0, 0.925, 0.15)


def refined(ops, lam, peaks):
    """[(average strain, average stress)] of the bowed bar."""
    d = L / lam
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    for i in range(NE + 1):
        ops.node(i + 1, L * i / NE, L / 1000.0 * (1.0 - abs(2.0 * i / NE - 1.0)))
    ops.fix(1, 1, 1, 1)
    ops.fix(NE + 1, 0, 1, 1)
    _steel(ops, 1)
    ops.section("Fiber", 1)
    r, nf = d / 2.0, 40
    area = lambda y: y * math.sqrt(max(r * r - y * y, 0.0)) + r * r * math.asin(max(-1.0, min(1.0, y / r)))
    first = lambda y: -2.0 / 3.0 * max(r * r - y * y, 0.0) ** 1.5
    for k in range(nf):
        a, b = -r + d * k / nf, -r + d * (k + 1) / nf
        ar = area(b) - area(a)
        ops.fiber((first(b) - first(a)) / ar, 0.0, ar, 1)
    ops.geomTransf("Corotational", 1)
    ops.beamIntegration("Lobatto", 1, 1, 3)
    for i in range(NE):
        ops.element("forceBeamColumn", i + 1, i + 1, i + 2, 1, 1, "-iter", 20, 1.0e-10)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(NE + 1, 1.0, 0.0, 0.0)
    ops.system("BandGeneral")
    ops.numberer("RCM")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-7, 60, 0)
    ops.algorithm("Newton")
    ops.analysis("Static")

    def step(de, depth=0):
        ops.integrator("DisplacementControl", NE + 1, 1, de * L)
        for alg in (("Newton",), ("KrylovNewton",), ("ModifiedNewton", "-initial")):
            ops.algorithm(*alg)
            if ops.analyze(1) == 0:
                return True
        return depth < 7 and all(step(de / 4.0, depth + 1) for _ in range(4))

    out, cur = [], 0.0
    for p in peaks:
        n = max(1, int(round(abs(p - cur) / 1.0e-4)))
        for _ in range(n):
            if not step((p - cur) / n):
                raise RuntimeError(f"refined bar stopped: s/d {lam}, {peaks}, strain {ops.nodeDisp(NE + 1, 1) / L}")
            out.append((ops.nodeDisp(NE + 1, 1) / L, ops.getTime() / (math.pi * d * d / 4.0)))
        cur = p
    return out


def law(ops, cfg, strains):
    """Stresses of the wrapper, cfg = (law, s/d, option), or of the bare bar (cfg None)."""
    ops.wipe()
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    _steel(ops, 1)
    if cfg:
        ops.uniaxialMaterial("LadrunoRebarBuckling", 2, 1, "-lsr", cfg[1], "-model", cfg[0],
                             "-fy", FY, "-E", E, "-restraighten", *cfg[2])
    ops.testUniaxialMaterial(2 if cfg else 1)
    out = []
    for e in strains:
        ops.setStrain(e)
        out.append(ops.getStress())
    return out


def one(job):
    dist, lam, name = job
    ops = _ops(dist)
    rows = refined(ops, lam, HISTORIES[name])
    eps, ref = [r[0] for r in rows], [r[1] for r in rows]
    bare = law(ops, None, eps)
    # steps that reload into tension after the first compression half cycle
    top, seen, pick = 0.0, False, []
    for i, e in enumerate(eps):
        top = max(top, e)
        seen = seen or top - e > 0.005
        pick.append(seen and i > 0 and e > eps[i - 1] and ref[i] > 0.0)
    area = lambda s: sum(0.5 * (s[i] + s[i - 1]) * (eps[i] - eps[i - 1]) for i in range(1, len(s)))
    res = {"refined": (max(r - max(b, 0.0) for r, b, p in zip(ref, bare, pick) if p), [], 1.0)}
    for lw in ("dm", "ga"):
        for on, opt in OPTIONS.items():
            s = law(ops, (lw, lam, opt), eps)
            res[lw, on] = (max(a - max(b, 0.0) for a, b, p in zip(s, bare, pick) if p),
                           [(a - r) / FY for a, r, p in zip(s, ref, pick) if p], area(s) / area(ref))
    return lam, name, res


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--dist", default="")
    ap.add_argument("--jobs", type=int, default=8)
    a = ap.parse_args()
    with mp.get_context("spawn").Pool(a.jobs) as pool:
        got = pool.map(one, [(a.dist, lam, n) for lam in SLENDERNESS for n in HISTORIES], chunksize=1)
    print("law option  s/d   over bare [MPa]   (wrapper - refined)/fy mean, rms   energy ratio")
    for lam in SLENDERNESS:
        rs = [r for x, _, r in got if x == lam]
        print(f"refined bar {lam:4.0f}   {max(r['refined'][0] for r in rs):8.1f}")
        for key in (k for k in rs[0] if k != "refined"):
            d = [x for r in rs for x in r[key][1]]
            print(f"{key[0]:3s} {key[1]:7s} {lam:4.0f}   {max(r[key][0] for r in rs):8.1f}          "
                  f"{sum(d) / len(d):+.2f}  {math.sqrt(sum(x * x for x in d) / len(d)):.2f}"
                  f"                     {sum(r[key][2] for r in rs) / len(rs):.2f}")
