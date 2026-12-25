"""WP-318 section 1: the collapse criterion of the V2 slope, and the finite element model that chose it.

The criterion reads a curve of load factor against settlement. It never reads the state of a solver.
Definitions (normative text: Ladruno_implementation/318_mpm_modea_tangent.md, section 1):

  W(lambda)    the mean settlement: minus the vertical displacement, averaged over the ORIGINAL volume
  c_el         W / lambda at lambda = 0.1, on the same model (both models are elastic there)
  kappa        lambda c_el / W, the secant stiffness ratio: 1 while elastic, towards 0 at collapse
  lambda_c(a)  the first crossing of kappa = 1 / a, linear in kappa between two accepted steps

ALPHA was chosen on the finite element model alone (`--choose`), before any MPM run was read with it.
The model is the campaign's V2 slope: H 10 m, 45 degrees, depth factor 1.5, LadrunoJ2 without hardening,
c_u 50 kPa, E 1000 c_u, nu 0.3, gamma 20 kN/m3, so N_s = lambda gamma H / c_u = 4 lambda. Load control
to lambda = 1.1, then the load is found by prescribing the settlement of the crest edge (integrator
DisplacementControl on the gravity pattern), so the curve runs along the plateau instead of stopping.

    python tests/mpm_slope_collapse.py --run 8 16 32 --write      # rewrites the stored curves (about 90 s)
    python tests/mpm_slope_collapse.py --choose                   # the choice of ALPHA, from the stored curves
"""
from __future__ import annotations

import argparse
import math
import os
import sys
import time
from pathlib import Path

CURVES = Path(__file__).resolve().with_name("mpm_slope_collapse_fe.txt")
LAM_EL = 0.1                 # c_el is read here
ALPHA = 3                    # the registered ratio; --choose reproduces it
FLAT = 1.5                   # lambda_c(FLAT * ALPHA) is reported beside lambda_c(ALPHA)
TOL_PLATEAU, TOL_FLAT = 0.005, 0.001     # the two conditions of the choice
NS_PER_LAMBDA = 4.0          # gamma H / c_u at lambda = 1


# --------------------------------------------------------------------------- #
#  The criterion                                                               #
# --------------------------------------------------------------------------- #
def elastic_compliance(lam, W, lam_el=LAM_EL):
    """W / lambda at lam_el: the accepted step that ends there, else linear between its neighbours."""
    for k in range(len(lam)):
        if abs(lam[k] - lam_el) <= 1e-9:
            return W[k] / lam[k]
        if lam[k] > lam_el:
            l0, w0 = (lam[k - 1], W[k - 1]) if k else (0.0, 0.0)
            return (w0 + (W[k] - w0) * (lam_el - l0) / (lam[k] - l0)) / lam_el
    raise ValueError(f"the curve does not reach lambda = {lam_el}")


def collapse_load(lam, W, alpha=ALPHA, lam_el=LAM_EL):
    """lambda_c(alpha), or None when the curve ends before kappa = 1/alpha ("not reached").

    lam, W: one entry per ACCEPTED step after the first, in order (no entry at lambda = 0)."""
    c = elastic_compliance(lam, W, lam_el)
    prev = None
    for lk, wk in zip(lam, W):
        kappa = lk * c / wk if wk > 0.0 else math.inf
        if lk > lam_el and prev is not None and kappa <= 1.0 / alpha:
            l0, k0 = prev
            return l0 + (k0 - 1.0 / alpha) / (k0 - kappa) * (lk - l0)
        prev = (lk, kappa)
    return None


def choose_alpha(curves, candidates=range(2, 51)):
    """The smallest integer for which, on every curve, lambda_c is within TOL_PLATEAU of the plateau
    and lambda_c(FLAT alpha) is within TOL_FLAT of lambda_c(alpha). Returns (alpha, rows)."""
    rows, best = [], None
    for a in candidates:
        ok, row = True, []
        for name, (lam, W) in curves.items():
            p, l1, l2 = max(lam), collapse_load(lam, W, a), collapse_load(lam, W, FLAT * a)
            if l1 is None or l2 is None:
                return best, rows
            row.append((name, l1, l1 / p - 1.0, l2 / l1 - 1.0))
            ok = ok and abs(l1 / p - 1.0) <= TOL_PLATEAU and abs(l2 / l1 - 1.0) <= TOL_FLAT
        rows.append((a, ok, row))
        if ok and best is None:
            best = a
    return best, rows


# --------------------------------------------------------------------------- #
#  The finite element reference                                                #
# --------------------------------------------------------------------------- #
def surface(x):
    return 15.0 if x <= 15.0 else 5.0 if x >= 25.0 else 30.0 - x


def fe_curve(ops, r, element="bbarQuad", ratio_end=20.0, growth=1.25, wall=100.0):
    """(lambda, W, info) for r elements over H. `element`: bbarQuad, LadrunoBrick (the campaign's
    one-element-thick slab with -formulation bbar), or LadrunoQuad (Amendment 4 of the brief, not a reference: finite
    strain on the moving geometry, -geom finite with LogStrain2D, so von Mises acts on the Kirchhoff stress)."""
    t0 = time.time()
    h, c_u, gamma = 10.0 / r, 50.0, 20.0
    E, nu, sy = 1000.0 * c_u, 0.3, math.sqrt(3.0) * c_u
    nx, ny = round(40.0 / h), round(15.0 / h)
    slab = element == "LadrunoBrick"
    ops.wipe()
    ops.model("basic", "-ndm", 3 if slab else 2, "-ndf", 3 if slab else 2)
    ops.nDMaterial("LadrunoJ2", 1, E / (3 * (1 - 2 * nu)), E / (2 * (1 + nu)), "-iso", "voce", sy, 0.0, 0.0, 0.0)
    if element == "LadrunoQuad":
        ops.nDMaterial("LogStrain2D", 2, 1)
    nz = 2 if slab else 1

    def nid(i, j, k=0):
        return 1 + k + nz * (j + (ny + 1) * i)

    X = {}
    for i in range(nx + 1):
        for j in range(ny + 1):
            X[i, j] = (i * h, surface(i * h) * j / ny)
            fx, fy = int(i in (0, nx) or j == 0), int(j == 0)
            for k in range(nz):
                if slab:
                    ops.node(nid(i, j, k), *X[i, j], k * h)
                    ops.fix(nid(i, j, k), fx, fy, 1)
                else:
                    ops.node(nid(i, j), *X[i, j])
                    ops.fix(nid(i, j), fx, fy)
    load, weight, area, e = {}, {}, 0.0, 0
    q = 1.0 / math.sqrt(3.0)
    t = h if slab else 1.0
    for i in range(nx):
        for j in range(ny):
            e += 1
            c4 = [(i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)]
            if slab:
                ops.element("LadrunoBrick", e, *[nid(*c, k) for k in (0, 1) for c in c4], 1, "-formulation", "bbar")
            elif element == "LadrunoQuad":
                ops.element("LadrunoQuad", e, *[nid(*c) for c in c4], 2, "-formulation", "bbar", "-geom", "finite")
            else:
                ops.element("bbarQuad", e, *[nid(*c) for c in c4], 1.0, 1)
            # the campaign's load: each element's weight, in equal parts to its nodes
            a_el = 0.5 * (surface(i * h) + surface((i + 1) * h)) / ny * h
            P = [X[c] for c in c4]
            for c in c4:
                load[c] = load.get(c, 0.0) + gamma * a_el * t / (4 * nz)
            # the weights of W: integral of N_a over the element (2 x 2 Gauss is exact here)
            for s in (-q, q):
                for u in (-q, q):
                    N = [(1 - s) * (1 - u) / 4, (1 + s) * (1 - u) / 4, (1 + s) * (1 + u) / 4, (1 - s) * (1 + u) / 4]
                    ds = [-(1 - u) / 4, (1 - u) / 4, (1 + u) / 4, -(1 + u) / 4]
                    du = [-(1 - s) / 4, -(1 + s) / 4, (1 + s) / 4, (1 - s) / 4]
                    xs, ys = (sum(ds[m] * P[m][n] for m in range(4)) for n in (0, 1))
                    xu, yu = (sum(du[m] * P[m][n] for m in range(4)) for n in (0, 1))
                    J = xs * yu - ys * xu
                    area += J
                    for m, c in enumerate(c4):
                        weight[c] = weight.get(c, 0.0) + N[m] * J
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for c, w in load.items():
        for k in range(nz):
            ops.load(nid(*c, k), *([0.0, -w, 0.0] if slab else [0.0, -w]))
    ops.constraints("Plain")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.test("NormUnbalance", 1e-3 * r / 8, 25, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.05)
    ops.analysis("Static")
    crest = nid(round(15.0 / h), ny)
    lam, W = [], []

    def record():
        lam.append(ops.getTime())
        W.append(-sum(w * ops.nodeDisp(nid(*c), 2) for c, w in weight.items()) / area)

    for _ in range(22):                               # load control to lambda = 1.1
        if ops.analyze(1) != 0:
            raise RuntimeError("the FE slope failed below lambda = 1.1")
        record()
    c_el, du, failed = elastic_compliance(lam, W), -2.0e-4, 0
    while lam[-1] * c_el / W[-1] > 1.0 / ratio_end and time.time() - t0 < wall:
        ops.integrator("DisplacementControl", crest, 2, du)
        if ops.analyze(1) == 0:
            record()
            du *= growth
        else:
            failed += 1
            du /= 2.0
            if abs(du) < 1e-6:
                break
    return lam, W, {"r": r, "element": element, "area": area, "c_el": c_el, "failed": failed,
                    "wall": time.time() - t0}


# --------------------------------------------------------------------------- #
#  The stored curves                                                           #
# --------------------------------------------------------------------------- #
def read_curves(path=CURVES):
    out, cur = {}, None
    for raw in Path(path).read_text(encoding="utf-8").splitlines():
        t = raw.split("#")[0].split()
        if not t:
            continue
        if t[0] == "curve":
            cur = out[t[1]] = ([], [])
        else:
            cur[0].append(float(t[0]))
            cur[1].append(float(t[1]))
    return out


def report(name, lam, W):
    p = max(lam)
    l1, l2 = collapse_load(lam, W), collapse_load(lam, W, FLAT * ALPHA)
    f = lambda v: "not reached" if v is None else f"{v:.5f} (N_s {NS_PER_LAMBDA * v:.4f}, {100 * (v / p - 1):+.3f} %)"  # noqa: E731
    print(f"{name}: plateau {p:.5f} (N_s {NS_PER_LAMBDA * p:.4f}), c_el {elastic_compliance(lam, W):.6e}, "
          f"lambda_c({ALPHA}) {f(l1)}, lambda_c({FLAT * ALPHA:g}) {f(l2)}", flush=True)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", type=int, nargs="*", default=[])
    ap.add_argument("--element", default="bbarQuad", choices=["bbarQuad", "LadrunoBrick"])
    ap.add_argument("--write", action="store_true")
    ap.add_argument("--choose", action="store_true")
    a = ap.parse_args(argv)
    if a.run:
        sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
        from _testbed import ops
        lines = ["# WP-318 section 1: lambda and the mean settlement W [m] of the FE slope, one line per accepted",
                 "# step (tests/mpm_slope_collapse.py --run 8 16 32 --write; bbarQuad, displacement control).",
                 "# The largest lambda of a curve is its plateau."]
        for r in a.run:
            lam, W, info = fe_curve(ops, r, a.element)
            print(info, flush=True)
            report(f"fe_r{r}", lam, W)
            lines.append(f"curve fe_r{r}")
            lines += [f"{x:.12g} {w:.12g}" for x, w in zip(lam, W)]
        if a.write:
            CURVES.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    if a.choose:
        curves = read_curves()
        for name, (lam, W) in curves.items():
            report(name, lam, W)
        best, rows = choose_alpha(curves)
        for al, ok, row in rows:
            print(f"alpha {al:2d} {'qualifies' if ok else 'no       '} " + "  ".join(
                f"{n}: {100 * d:+.3f} % of the plateau, flat {100 * fl:+.3f} %" for n, _, d, fl in row))
        print(f"smallest integer that qualifies: {best}; registered: {ALPHA}")


if __name__ == "__main__":
    main()
