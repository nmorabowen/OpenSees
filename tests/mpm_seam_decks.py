"""WP-232n reference and seam decks: N2, N3, N4, N5a, N5b', N5c', N13 (232n-V, Round 2).

Every deck of `tests/mpm_seam_verification_plan.md` section 1, as data: a list of interpreter
commands `(name, [args])` (the shape `tests/ladruno_mpm_implicit_harness.py` uses), the stages to
run, and the probes to record. One runner executes a deck through `opensees` (the fork's Python
module) and returns a JSON-able record; `--tcl` prints the same deck for OpenSees.exe. Each gate
has an evaluator that turns the record(s) into the gate's observable.

Nothing here reads the seam's C++. The seam decks use the frozen grammar of
`tests/mpm_seam_interface.md` section 1 (`mpm seam <name> -nodes .. [-dofs ..] [-k ..]
[-enforce ..]`, `-free`, `-remove`) and its observables (section 6: `mpm debug seam`, 19 doubles).
Nothing depends on N8's point list (held for the owner): N8 has no deck here.

    python3.12 tests/mpm_seam_decks.py list                       # decks, rungs, run-time estimates
    python3.12 tests/mpm_seam_decks.py run n4_fe --h 0.03125 --out rec.json
    python3.12 tests/mpm_seam_decks.py tcl n5b_seam --h 1.0 --head free > n5b_r1.tcl

Runs belong to the orchestrator, one at a time; the estimates in `list` are for the nmb box
(PARDISO) unless marked esmeralda. Units kN, m, s, kPa, t/m^3; plane strain thickness 1.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time

HOST = 232                 # the MPM host pattern tag (as the 232f harness)
TS_HOST = 9001             # the host's own time series (gravity, `mpm timeSeries`)
SYSTEM = os.environ.get("LADRUNO_SEAM_SYSTEM", "Pardiso")   # esmeralda: UmfPack

# --------------------------------------------------------------------------- #
#  Deck container                                                              #
# --------------------------------------------------------------------------- #


def deck(name, gate, model, analysis, stages, probes_step=(), probes_end=(), meta=None):
    """stages: [{"kind": "mpm"|"fe", "steps": n, "dt": dt, "pre": [(cmd, args)], "hold": None|
    {"max": n, "tol": rel}}]. probes: [(label, cmd, args)] recorded after every step / at the end."""
    return {"name": name, "gate": gate, "model": list(model), "analysis": list(analysis),
            "stages": list(stages), "probes_step": list(probes_step),
            "probes_end": list(probes_end), "meta": dict(meta or {})}


SEAM_TALLY = ("seam", "mpm", ["debug", "seam"])       # 19 doubles, section 6.1


def _analysis(test=("NormUnbalance", 1e-8, 25), constraints="Plain", integrator=None,
              transient=False):
    integ = integrator or (["Newmark", 0.5, 0.25] if transient else ["LoadControl", 1.0])
    return [("constraints", [constraints]), ("numberer", ["RCM"]), ("system", [SYSTEM]),
            ("test", list(test)), ("algorithm", ["Newton"]), ("integrator", integ),
            ("analysis", ["Transient" if transient else "Static"])]


def _grid(origin, h, cells, basis):
    return ("mpm", ["grid", HOST, "-origin", *origin, "-h", h, "-cells", *cells, "-basis", basis])


# --------------------------------------------------------------------------- #
#  Mesh helpers                                                                #
# --------------------------------------------------------------------------- #

class Tags:
    def __init__(self, node=1, ele=1):
        self.n, self.e = node, ele

    def node(self):
        self.n += 1
        return self.n - 1

    def ele(self):
        self.e += 1
        return self.e - 1


def quad_block(cmds, tags, xs, ys, mat, rho=0.0, existing=None):
    """Quads on the tensor mesh xs x ys; returns {(i, j): node tag}. `existing` maps (x, y) keys
    (rounded) to already-created node tags (shared nodes)."""
    nodes = {}
    for j, y in enumerate(ys):
        for i, x in enumerate(xs):
            key = (round(x, 9), round(y, 9))
            if existing is not None and key in existing:
                nodes[(i, j)] = existing[key]
                continue
            t = tags.node()
            cmds.append(("node", [t, float(x), float(y)]))
            nodes[(i, j)] = t
    eles = []
    for j in range(len(ys) - 1):
        for i in range(len(xs) - 1):
            e = tags.ele()
            args = [e, nodes[(i, j)], nodes[(i + 1, j)], nodes[(i + 1, j + 1)], nodes[(i, j + 1)],
                    1.0, "PlaneStrain", mat]
            if rho:
                args += [0.0, rho, 0.0, 0.0]
            cmds.append(("element", ["quad"] + args))
            eles.append(e)
    return nodes, eles


def linspace(a, b, n):
    return [a + (b - a) * k / n for k in range(n + 1)]


def tributary(xs):
    """Consistent nodal weights of a uniform line load on nodes xs (linear elements)."""
    w = [0.0] * len(xs)
    for k in range(len(xs) - 1):
        L = xs[k + 1] - xs[k]
        w[k] += L / 2
        w[k + 1] += L / 2
    return w


# =========================================================================== #
#  N2 — patch, 2D plane strain                                                #
# =========================================================================== #
N2 = {"h": 0.5, "Es": 1.0e5, "nus": 0.3, "rhos": 2.0, "Ef": 3.0e5, "nuf": 0.2, "p": 1.0e-3}


def n2_seam(basis="linear", mesh="matching", enforce="al"):
    """Soil x in [0, 4], y in [-2, 0] (MPM, ppc 2); FE block y in [0, 2]; tie at y = 0.

    mesh: matching (h x h) | offset (h/6 x h/2, nested: contains the h/3 offsets, ruling 9) |
    nonnested (2h/3 x h/2, reported only, risk R2). 1 load + 3 hold steps, dt = 1.
    """
    h = N2["h"]
    c, t = [], Tags(1, 1)
    c += [("wipe", []), ("model", ["basic", "-ndm", 2, "-ndf", 2]),
          ("nDMaterial", ["ElasticIsotropic", 1, N2["Es"], N2["nus"], N2["rhos"]]),
          ("nDMaterial", ["ElasticIsotropic", 2, N2["Ef"], N2["nuf"], 0.0])]
    nx = {"matching": 8, "offset": 48, "nonnested": 12}[mesh]
    ny = {"matching": 4, "offset": 8, "nonnested": 8}[mesh]
    xs, ys = linspace(0.0, 4.0, nx), linspace(0.0, 2.0, ny)
    nodes, eles = quad_block(c, t, xs, ys, 2)
    for j in range(len(ys)):
        c.append(("fix", [nodes[(0, j)], 1, 0]))
        c.append(("fix", [nodes[(nx, j)], 1, 0]))
    c.append(("timeSeries", ["Constant", 1]))
    c.append(("pattern", ["Plain", 1, 1]))
    for i, w in enumerate(tributary(xs)):
        c.append(("load", [nodes[(i, ny)], 0.0, -N2["p"] * w]))
    c += [_grid((0.0, -2.0), h, (8, 6), basis), ("mpm", ["mode", "quasiStatic"]),
          ("mpm", ["body", 1, "box", 0.0, -2.0, 4.0, 0.0, "-ppc", 2, "-mat", 1, "-rho", N2["rhos"]]),
          ("mpm", ["fix", "xmin", "x"]), ("mpm", ["fix", "xmax", "x"]), ("mpm", ["fix", "ymin", "xy"])]
    iface = [nodes[(i, 0)] for i in range(nx + 1)]
    c.append(("mpm", ["seam", "iface", "-nodes", *iface, "-enforce", enforce]))
    st = [{"kind": "mpm", "steps": 4, "dt": 1.0}]
    return deck(f"n2_seam_{basis}_{mesh}_{enforce}", "N2", c,
                _analysis(test=("NormUnbalance", 1e-14, 25)), st,
                probes_step=[SEAM_TALLY, ("sig", "mpm", ["particleData", "sig"])] +
                [(f"q{e}", "eleResponse", [e, "stresses"]) for e in eles],
                meta={"est": "< 10 s, box", "p": N2["p"], "fe_eles": eles,
                      "reference": "closed form sigma_yy = -p"})


def n2_eval(rec):
    """max |sigma_yy + p| / p over every particle and FE Gauss point, per step."""
    p = rec["meta"]["p"]
    out = []
    for st in rec["steps"]:
        sig = st["sig"]
        e = max(abs(sig[k + 1] + p) for k in range(0, len(sig), 3)) / p
        for e_ in rec["meta"]["fe_eles"]:
            s = st[f"q{e_}"]
            e = max(e, max(abs(s[k + 1] + p) for k in range(0, len(s), 3)) / p)
        out.append(e)
    return {"err_per_step": out, "gate": out[-1] <= 1e-6}


# =========================================================================== #
#  N3 — bar dynamics                                                          #
# =========================================================================== #
N3 = {"L": 16.0, "E": 100.0, "rho": 1.0}


def _n3_common(h, basis, c, t):
    L = N3["L"]
    c += [("wipe", []), ("model", ["basic", "-ndm", 2, "-ndf", 2]),
          ("nDMaterial", ["ElasticIsotropic", 1, N3["E"], 0.0, N3["rho"]]),
          ("nDMaterial", ["ElasticIsotropic", 2, N3["E"], 0.0, N3["rho"]])]
    nfe = int(round(L / 2 / h))
    xs, ys = linspace(L / 2, L, nfe), linspace(0.0, 2 * h, 2)
    nodes, eles = quad_block(c, t, xs, ys, 2, rho=N3["rho"])
    for k in nodes.values():
        c.append(("fix", [k, 0, 1]))
    ncx = int(round((L + 2 * h) / h))
    c += [_grid((0.0, 0.0), h, (ncx, 2), basis), ("mpm", ["mode", "implicit"])]
    return nodes, eles, xs


def _n3_particles(h, vfun, sfun):
    """`mpm particle` lines for x in [0, L/2], y in [0, 2h], ppc 2 (V0 = h^2/4, l_p = h/4)."""
    L = N3["L"]
    out, pid = [], 1
    for j in range(4):
        y = (j + 0.5) * h / 2
        for i in range(int(round(L / 2 / h)) * 2):
            x = (i + 0.5) * h / 2
            v = vfun(x)
            s = sfun(x)
            out.append(("mpm", ["particle", pid, 1, 1, N3["rho"], h * h / 4, "-x", x, y,
                                "-lp", h / 4, h / 4, "-v", v, 0.0, "-s", s, 0.0, 0.0]))
            pid += 1
    return out


def n3_freq_seam(h=0.5, basis="gimp"):
    """Frequency leg: first-mode initial velocity, Newmark 0.5/0.25, dt = T/1000, 3000 steps
    (~3 periods: three downward zero crossings of the tip, so two full periods are averaged)."""
    L, c_ = N3["L"], math.sqrt(N3["E"] / N3["rho"])
    w1 = math.pi * c_ / (2 * L)
    v0 = 0.1 * h * w1
    T = 4 * L / c_
    c, t = [], Tags(1, 1)
    nodes, eles, xs = _n3_common(h, basis, c, t)
    c += _n3_particles(h, lambda x: v0 * math.sin(math.pi * x / (2 * L)), lambda x: 0.0)
    c += [("mpm", ["fix", "xmin", "x"]), ("mpm", ["fix", "ymin", "y"]), ("mpm", ["fix", "ymax", "y"])]
    for (i, j), k in nodes.items():
        c.append(("setNodeVel", [k, 1, v0 * math.sin(math.pi * xs[i] / (2 * L)), "-commit"]))
    seam = [nodes[(0, j)] for j in range(3)]
    c.append(("mpm", ["seam", "bar", "-nodes", *seam, "-dofs", 1]))
    tip = nodes[(len(xs) - 1, 1)]
    return deck(f"n3_freq_seam_{basis}_h{h:g}", "N3", c,
                _analysis(test=("NormDispIncr", 1e-14, 30), transient=True),
                [{"kind": "mpm", "steps": 3000, "dt": T / 1000}],
                probes_step=[("time", "getTime", []), ("tip", "nodeDisp", [tip, 1]), SEAM_TALLY],
                meta={"est": "< 1 min, box", "T_closed": T, "tip": tip,
                      "T_discrete": n3_discrete_period(h, T / 1000)})


def n3_fe_freq(h=0.5):
    """The same bar all FE (quads, lumped mass): the discretisation's own period."""
    L, c_ = N3["L"], math.sqrt(N3["E"] / N3["rho"])
    w1 = math.pi * c_ / (2 * L)
    v0 = 0.1 * h * w1
    T = 4 * L / c_
    c, t = [("wipe", []), ("model", ["basic", "-ndm", 2, "-ndf", 2]),
            ("nDMaterial", ["ElasticIsotropic", 2, N3["E"], 0.0, N3["rho"]])], Tags(1, 1)
    xs = linspace(0.0, L, int(round(L / h)))
    nodes, _ = quad_block(c, t, xs, linspace(0.0, 2 * h, 2), 2, rho=N3["rho"])
    for (i, j), k in nodes.items():
        c.append(("fix", [k, 1 if i == 0 else 0, 1]))
        c.append(("setNodeVel", [k, 1, v0 * math.sin(math.pi * xs[i] / (2 * L)), "-commit"]))
    tip = nodes[(len(xs) - 1, 1)]
    return deck(f"n3_fe_freq_h{h:g}", "N3", c,
                _analysis(test=("NormDispIncr", 1e-14, 30), transient=True),
                [{"kind": "fe", "steps": 3000, "dt": T / 1000}],
                probes_step=[("time", "getTime", []), ("tip", "nodeDisp", [tip, 1])],
                meta={"est": "seconds, box", "T_closed": T, "tip": tip,
                      "T_discrete": n3_discrete_period(h, T / 1000)})


def n3_period(rec):
    """Mean period from the downward zero crossings of the tip's u_x (linear interpolation)."""
    t = [r["time"][0] for r in rec["steps"]]
    u = [r["tip"][0] for r in rec["steps"]]
    cr = [t[k] + (0 - u[k]) * (t[k + 1] - t[k]) / (u[k + 1] - u[k])
          for k in range(len(u) - 1) if u[k] > 0 >= u[k + 1]]
    T = (cr[-1] - cr[0]) / (len(cr) - 1)
    m = rec["meta"]
    return {"T": T, "crossings": cr, "err_closed": T / m["T_closed"] - 1,
            "err_discrete": T / m.get("T_discrete", m["T_closed"]) - 1,
            "gate": abs(T / m["T_closed"] - 1) <= 0.01}


def n3_discrete_period(h, dt):
    """Lumped linear bar, fixed-free, first mode, Newmark average acceleration (closed form):
    omega_h = (2c/h) sin(k h / 2), k = pi/(2L); Omega = (2/dt) arctan(omega_h dt / 2)."""
    L, c_ = N3["L"], math.sqrt(N3["E"] / N3["rho"])
    wh = 2 * c_ / h * math.sin(math.pi / (2 * L) * h / 2)
    return 2 * math.pi / ((2 / dt) * math.atan(wh * dt / 2))


def n3_pulse_seam(h, basis="bspline2"):
    """Pulse leg: right-going Hann pulse, width L/4 on [3, 7]; peak strain 1e-4; dt = 0.1 h/c;
    record at t_m = 5L/(16c) = 0.5."""
    L, E = N3["L"], N3["E"]
    c_ = math.sqrt(E / N3["rho"])
    w, x0 = L / 4, 3.0
    A = 1.0e-4 * w / math.pi

    def eps(x):
        if x0 <= x <= x0 + w:
            return A * 0.5 * (2 * math.pi / w) * math.sin(2 * math.pi * (x - x0) / w)
        return 0.0
    c, t = [], Tags(1, 1)
    nodes, eles, xs = _n3_common(h, basis, c, t)
    c += _n3_particles(h, lambda x: -c_ * eps(x), lambda x: E * eps(x))
    c += [("mpm", ["fix", "xmin", "x"]), ("mpm", ["fix", "ymin", "y"]), ("mpm", ["fix", "ymax", "y"])]
    c.append(("mpm", ["seam", "bar", "-nodes", *[nodes[(0, j)] for j in range(3)], "-dofs", 1]))
    dt = 0.1 * h / c_
    n = int(round(5 * L / (16 * c_) / dt))
    return deck(f"n3_pulse_seam_{basis}_h{h:g}", "N3", c,
                _analysis(test=("NormDispIncr", 1e-14, 30), transient=True),
                [{"kind": "mpm", "steps": n, "dt": dt}], probes_step=[SEAM_TALLY],
                probes_end=[(f, "mpm", ["particleData", f]) for f in ("x", "m", "v", "sig")],
                meta={"est": "seconds, box", "c": c_, "E": E, "init": "particles (x, m) from step 0"})


def n3_pulse_energy(rec0, rec_end, c_, E):
    """E_ref / E_inc: left-going characteristic energy in x in [L/4, L/2] at t_m over the
    right-going energy at t = 0, E = sum m (v -+ c eps)^2 / 4 with eps = sigma_xx / E."""
    def split(r, sign, lo=-1e300, hi=1e300):
        x, m, v, s = r["x"], r["m"], r["v"], r["sig"]
        tot = 0.0
        for p in range(len(m)):
            if lo <= x[2 * p] <= hi:
                tot += m[p] * (v[2 * p] + sign * c_ * s[3 * p] / E) ** 2 / 4
        return tot
    L = N3["L"]
    return split(rec_end, +1, L / 4, L / 2) / split(rec0, -1)


# =========================================================================== #
#  N4 — rigid footing, plane strain                                           #
# =========================================================================== #
N4 = {"B": 2.0, "Es": 1.0e5, "nus": 0.3, "rhos": 2.0, "Ef": 1.0e8, "nuf": 0.2, "rhof": 2.4, "q": 100.0}


def _n4_footing(c, t, h, mat, existing=None):
    xs = linspace(0.0, N4["B"] / 2, int(round(N4["B"] / 2 / h)))
    ys = linspace(0.0, 0.5, max(1, int(round(0.5 / h))))
    nodes, eles = quad_block(c, t, xs, ys, mat, existing=existing)
    return nodes, eles, xs, ys


def n4_seam(h, variant="Q"):
    """MPM layer x in [0, 10] (half model), y in [-8, 0]; FE footing x in [0, 1], y in [0, 0.5].

    variant Q: q = 100 on a Path ramp over t in [0, 5], 5 load + 5 hold steps (the gate).
    variant G: gravity, no q (N6's second clause). variant T: Newmark, dt = 0.005, q over 0.1 s,
    60 steps (N10 restart / N12 rows; the harness adds `database` / `save` at step 30)."""
    c, t = [], Tags(1, 1)
    c += [("wipe", []), ("model", ["basic", "-ndm", 2, "-ndf", 2]),
          ("nDMaterial", ["ElasticIsotropic", 1, N4["Es"], N4["nus"], N4["rhos"]]),
          ("nDMaterial", ["ElasticIsotropic", 2, N4["Ef"], N4["nuf"], N4["rhof"] if variant == "G" else 0.0])]
    nodes, eles, xs, ys = _n4_footing(c, t, h, 2)
    for j in range(len(ys)):
        c.append(("fix", [nodes[(0, j)], 1, 0]))
    nyc = int(round(8 / h)) + 2
    transient = variant == "T"
    c += [_grid((0.0, -8.0), h, (int(round(10 / h)), nyc), "gimp"),
          ("mpm", ["mode", "implicit" if transient else "quasiStatic"]),
          ("mpm", ["body", 1, "box", 0.0, -8.0, 10.0, 0.0, "-ppc", 2, "-mat", 1, "-rho", N4["rhos"]]),
          ("mpm", ["fix", "xmin", "x"]), ("mpm", ["fix", "xmax", "x"]), ("mpm", ["fix", "ymin", "xy"])]
    top = len(ys) - 1
    if variant == "G":
        c += [("timeSeries", ["Path", TS_HOST, "-time", 0.0, 5.0, 1.0e9, "-values", 0.0, 1.0, 1.0]),
              ("mpm", ["timeSeries", TS_HOST]), ("mpm", ["gravity", 0.0, -9.81])]
        c += [("timeSeries", ["Path", 1, "-time", 0.0, 5.0, 1.0e9, "-values", 0.0, 1.0, 1.0]),
              ("pattern", ["Plain", 1, 1])]
        dx, dy = xs[1] - xs[0], ys[1] - ys[0]
        for (i, j), k in nodes.items():       # lumped FE weight: rho g x tributary area
            a = dx * dy * (0.5 if i in (0, len(xs) - 1) else 1.0) * (0.5 if j in (0, top) else 1.0)
            c.append(("load", [k, 0.0, -N4["rhof"] * 9.81 * a]))
    else:
        T = 0.1 if transient else 5.0
        c += [("timeSeries", ["Path", 1, "-time", 0.0, T, 1.0e9, "-values", 0.0, 1.0, 1.0]),
              ("pattern", ["Plain", 1, 1])]
        for i, w in enumerate(tributary(xs)):
            c.append(("load", [nodes[(i, top)], 0.0, -N4["q"] * w]))
    base = [nodes[(i, 0)] for i in range(len(xs))]
    c.append(("mpm", ["seam", "footing", "-nodes", *base]))
    stages = [{"kind": "mpm", "steps": 60, "dt": 0.005}] if transient else \
        [{"kind": "mpm", "steps": 10, "dt": 1.0}]
    test = ("NormUnbalance", 1e-8, 25)
    if variant == "G":
        W = N4["rhos"] * 9.81 * 80.0 + N4["rhof"] * 9.81 * 0.5
        test = ("NormUnbalance", 1e-9 * W, 30)
    est = {0.5: "~10 s", 0.25: "~40 s", 0.125: "2-4 min"}.get(h, "?")
    return deck(f"n4_seam_{variant}_h{h:g}", "N4" if variant == "Q" else ("N6" if variant == "G" else "N10"),
                c, _analysis(test=test, transient=transient), stages,
                probes_step=[("u00", "nodeDisp", [nodes[(0, 0)], 2]), SEAM_TALLY],
                probes_end=[("reactions_fe", "nodeReaction", [nodes[(0, 0)]])],
                meta={"est": est + ", box", "settlement_node": nodes[(0, 0)], "h": h})


def n4_fe(h_fe):
    """Pure FE: soil and footing quads, the footing sharing its base nodes (bonded = rough)."""
    c, t = [], Tags(1, 1)
    c += [("wipe", []), ("model", ["basic", "-ndm", 2, "-ndf", 2]),
          ("nDMaterial", ["ElasticIsotropic", 1, N4["Es"], N4["nus"], 0.0]),
          ("nDMaterial", ["ElasticIsotropic", 2, N4["Ef"], N4["nuf"], 0.0])]
    xs = linspace(0.0, 10.0, int(round(10 / h_fe)))
    ys = linspace(-8.0, 0.0, int(round(8 / h_fe)))
    soil, _ = quad_block(c, t, xs, ys, 1)
    shared = {(round(xs[i], 9), 0.0): soil[(i, len(ys) - 1)] for i in range(len(xs))}
    fnodes, _, fx, fy = _n4_footing(c, t, h_fe, 2, existing=shared)
    for (i, j), k in soil.items():
        if j == 0:
            c.append(("fix", [k, 1, 1]))
        elif i == 0 or i == len(xs) - 1:
            c.append(("fix", [k, 1, 0]))
    for j in range(1, len(fy)):
        c.append(("fix", [fnodes[(0, j)], 1, 0]))
    c += [("timeSeries", ["Linear", 1]), ("pattern", ["Plain", 1, 1])]
    for i, w in enumerate(tributary(fx)):
        c.append(("load", [fnodes[(i, len(fy) - 1)], 0.0, -N4["q"] * w]))
    est = {0.125: "~2 s", 0.0625: "~5 s", 0.03125: "~30 s", 0.015625: "2-4 min, ~6 GB"}.get(h_fe, "?")
    return deck(f"n4_fe_h{h_fe:g}", "N4", c,
                _analysis(test=("NormUnbalance", 1e-6, 5)), [{"kind": "fe", "steps": 1, "dt": 1.0}],
                probes_end=[("u00", "nodeDisp", [fnodes[(0, 0)], 2])],
                meta={"est": est + ", box", "ladder": [0.125, 0.0625, 0.03125, 0.015625]})


# =========================================================================== #
#  N5a — embedded wall, plane strain                                          #
# =========================================================================== #
N5A = {"Lw": 8.0, "Es": 5.0e4, "nus": 0.3, "rhos": 2.0, "Ew": 3.0e7, "nuw": 0.2, "t": 0.5, "H": 100.0}


def _wall(c, t, h):
    """Wall nodes on x = 0 from y = 0 (head) to y = -8, spacing h; ElasticTimoshenkoBeam 2D."""
    E = N5A["Ew"]
    G = E / (2 * (1 + N5A["nuw"]))
    A = N5A["t"]
    I = N5A["t"] ** 3 / 12
    ys = linspace(0.0, -N5A["Lw"], int(round(N5A["Lw"] / h)))
    c += [("model", ["basic", "-ndm", 2, "-ndf", 3]), ("geomTransf", ["Linear", 1])]
    wn = []
    for y in ys:
        k = t.node()
        c.append(("node", [k, 0.0, y]))
        wn.append(k)
    we = []
    for a, b in zip(wn[1:], wn[:-1]):          # i = lower, j = upper
        e = t.ele()
        c.append(("element", ["ElasticTimoshenkoBeam", e, a, b, E, G, A, I, 5 * A / 6, 1]))
        we.append(e)
    c += [("timeSeries", ["Linear", 1]), ("pattern", ["Plain", 1, 1]),
          ("load", [wn[0], N5A["H"], 0.0, 0.0])]
    return wn, we, ys


def n5a_seam(h):
    c, t = [], Tags(100001, 100001)
    c += [("wipe", []), ("model", ["basic", "-ndm", 2, "-ndf", 2]),
          ("nDMaterial", ["ElasticIsotropic", 1, N5A["Es"], N5A["nus"], N5A["rhos"]])]
    wn, we, _ = _wall(c, t, h)
    c += [_grid((-16.0, -16.0), h, (int(round(32 / h)), int(round(16 / h)) + 2), "linear"),
          ("mpm", ["mode", "quasiStatic"]),
          ("mpm", ["body", 1, "box", -16.0, -16.0, 16.0, 0.0, "-ppc", 2, "-mat", 1, "-rho", N5A["rhos"]]),
          ("mpm", ["fix", "xmin", "x"]), ("mpm", ["fix", "xmax", "x"]), ("mpm", ["fix", "ymin", "xy"]),
          ("mpm", ["seam", "wall", "-nodes", *wn, "-k", 1e3 * N5A["Es"] * h])]
    est = {1.0: "~5 s", 0.5: "~20 s", 0.25: "1-2 min"}.get(h, "?")
    return deck(f"n5a_seam_h{h:g}", "N5a", c, _analysis(), [{"kind": "mpm", "steps": 1, "dt": 1.0}],
                probes_step=[SEAM_TALLY],
                probes_end=[("u_head", "nodeDisp", [wn[0], 1])] +
                [(f"lf{e}", "eleResponse", [e, "localForce"]) for e in we],
                meta={"est": est + ", box", "beam_eles": we, "dim": 2})


def n5a_fe(h_fe):
    """Quad soil at h_fe; the wall on the node line x = 0, each wall node tied to its coincident
    soil node by LadrunoEmbeddedNode (host = the 4 nodes of the quad below-right, weights 0 0 0 1),
    K = 1e3 E_s h_fe. Ladder 1, 0.5, 0.25, 0.125, 0.0625."""
    c, t = [], Tags(1, 1)
    c += [("wipe", []), ("model", ["basic", "-ndm", 2, "-ndf", 2]),
          ("nDMaterial", ["ElasticIsotropic", 1, N5A["Es"], N5A["nus"], 0.0])]
    xs = linspace(-16.0, 16.0, int(round(32 / h_fe)))
    ys = linspace(-16.0, 0.0, int(round(16 / h_fe)))
    soil, _ = quad_block(c, t, xs, ys, 1)
    for (i, j), k in soil.items():
        if j == 0:
            c.append(("fix", [k, 1, 1]))
        elif i == 0 or i == len(xs) - 1:
            c.append(("fix", [k, 1, 0]))
    t.n = max(t.n, 100001)
    t.e = max(t.e, 1000001)
    wn, we, wys = _wall(c, t, h_fe)
    i0 = int(round(16 / h_fe))
    K = 1e3 * N5A["Es"] * h_fe
    for k, y in zip(wn, wys):
        j = int(round((y + 16) / h_fe))
        host = [soil[(i0, j - 1)], soil[(i0 + 1, j - 1)], soil[(i0 + 1, j)], soil[(i0, j)]]
        c.append(("element", ["LadrunoEmbeddedNode", t.ele(), k, 4, *host, "-shape", 0.0, 0.0, 0.0, 1.0,
                              "-k", K]))
    est = {1.0: "~1 s", 0.5: "~2 s", 0.25: "~5 s", 0.125: "~20 s", 0.0625: "1-2 min"}.get(h_fe, "?")
    return deck(f"n5a_fe_h{h_fe:g}", "N5a", c, _analysis(), [{"kind": "fe", "steps": 1, "dt": 1.0}],
                probes_end=[("u_head", "nodeDisp", [wn[0], 1])] +
                [(f"lf{e}", "eleResponse", [e, "localForce"]) for e in we],
                meta={"est": est + ", box", "beam_eles": we, "dim": 2,
                      "ladder": [1.0, 0.5, 0.25, 0.125, 0.0625]})


# =========================================================================== #
#  N5b' / N5c' — 3D pile, beam nodes, matched resolution                      #
# =========================================================================== #
N5B = {"D": 1.0, "Lp": 5.0, "Ep": 3.0e7, "nup": 0.2, "Es": 5.0e4, "nus": 0.3, "rhos": 2.0,
       "Z": 10.0, "H": 100.0}


def n5b_box(h):
    nx = 2 * int(round(5.0 / h)) + 1
    return nx, nx * h / 2


def _pile(c, t, h, head, depth=None, P_axial=None, base_fixed=False):
    D = N5B["D"]
    E = N5B["Ep"]
    G = E / (2 * (1 + N5B["nup"]))
    A = math.pi * D * D / 4
    I = math.pi * D ** 4 / 64
    J = math.pi * D ** 4 / 32
    L = N5B["Lp"] if depth is None else depth
    zs = linspace(0.0, -L, int(round(L / h)))
    c += [("model", ["basic", "-ndm", 3, "-ndf", 6]), ("geomTransf", ["Linear", 1, 1.0, 0.0, 0.0])]
    pn = []
    for z in zs:
        k = t.node()
        c.append(("node", [k, 0.0, 0.0, z]))
        pn.append(k)
    pe = []
    for a, b in zip(pn[1:], pn[:-1]):          # i = lower, j = upper
        e = t.ele()
        c.append(("element", ["ElasticTimoshenkoBeam", e, a, b, E, G, A, J, I, I, 0.9 * A, 0.9 * A, 1]))
        pe.append(e)
    c.append(("fix", [pn[0], 0, 0, 0, 0, 0, 1] if head == "free" else [pn[0], 0, 0, 0, 1, 1, 1]))
    if base_fixed:
        c.append(("fix", [pn[-1], 1, 1, 1, 1, 1, 1]))
    return pn, pe, zs


def n5b_seam(h, head="free"):
    """head free = N5b', fixed = N5c'. linear, ppc 2; pile on the cell-centre line x = y = 0."""
    nx, W = n5b_box(h)
    nzc = int(round(N5B["Z"] / h)) + 1
    c, t = [], Tags(1, 1)
    c += [("wipe", []), ("model", ["basic", "-ndm", 3, "-ndf", 3]),
          ("nDMaterial", ["ElasticIsotropic", 1, N5B["Es"], N5B["nus"], N5B["rhos"]])]
    pn, pe, _ = _pile(c, t, h, head)
    c += [("timeSeries", ["Linear", 1]), ("pattern", ["Plain", 1, 1]),
          ("load", [pn[0], N5B["H"], 0.0, 0.0, 0.0, 0.0, 0.0])]
    c += [_grid((-W, -W, -N5B["Z"]), h, (nx, nx, nzc), "linear"), ("mpm", ["mode", "quasiStatic"]),
          ("mpm", ["body", 1, "box", -W, -W, -N5B["Z"], W, W, 0.0, "-ppc", 2, "-mat", 1, "-rho", N5B["rhos"]]),
          ("mpm", ["fix", "xmin", "x"]), ("mpm", ["fix", "xmax", "x"]), ("mpm", ["fix", "ymin", "y"]),
          ("mpm", ["fix", "ymax", "y"]), ("mpm", ["fix", "zmin", "xyz"]),
          ("mpm", ["seam", "pile", "-nodes", *pn, "-k", 1e3 * N5B["Es"] * h])]
    est = {1.0: "~1 min, box", 0.5: "~10 min, esmeralda", 1 / 3: "15-40 min, 3-6 GB, esmeralda"}
    return deck(f"n5{'b' if head == 'free' else 'c'}_seam_h{h:.4g}", "N5b'" if head == "free" else "N5c'",
                c, _analysis(), [{"kind": "mpm", "steps": 1, "dt": 1.0}], probes_step=[SEAM_TALLY],
                probes_end=[("u_head", "nodeDisp", [pn[0], 1])] +
                [(f"lf{e}", "eleResponse", [e, "localForce"]) for e in pe],
                meta={"est": est.get(min(est, key=lambda k: abs(k - h)), "?"), "beam_eles": pe,
                      "dim": 3, "head": head, "particles": (nx * 2) ** 2 * int(round(N5B["Z"] / h)) * 2})


def n5b_fe(h, head="free"):
    """stdBrick soil on exactly the MPM lattice restricted to z <= 0; the pile tied at every node
    by LadrunoEmbeddedNode to the four nodes of its z-plane around (0, 0), -shape 1/4 x 4, the
    same numeric K = 1e3 E_s h."""
    nx, W = n5b_box(h)
    nz = int(round(N5B["Z"] / h))
    c, t = [], Tags(1, 1)
    c += [("wipe", []), ("model", ["basic", "-ndm", 3, "-ndf", 3]),
          ("nDMaterial", ["ElasticIsotropic", 1, N5B["Es"], N5B["nus"], 0.0])]
    nid = {}
    for k in range(nz + 1):
        for j in range(nx + 1):
            for i in range(nx + 1):
                tag = t.node()
                nid[(i, j, k)] = tag
                c.append(("node", [tag, -W + i * h, -W + j * h, -N5B["Z"] + k * h]))
    for k in range(nz):
        for j in range(nx):
            for i in range(nx):
                n = [nid[(i, j, k)], nid[(i + 1, j, k)], nid[(i + 1, j + 1, k)], nid[(i, j + 1, k)],
                     nid[(i, j, k + 1)], nid[(i + 1, j, k + 1)], nid[(i + 1, j + 1, k + 1)],
                     nid[(i, j + 1, k + 1)]]
                c.append(("element", ["stdBrick", t.ele(), *n, 1]))
    for (i, j, k), tag in nid.items():
        fx = 1 if i in (0, nx) or k == 0 else 0
        fy = 1 if j in (0, nx) or k == 0 else 0
        fz = 1 if k == 0 else 0
        if fx or fy or fz:
            c.append(("fix", [tag, fx, fy, fz]))
    pn, pe, zs = _pile(c, t, h, head)
    ci = nx // 2
    K = 1e3 * N5B["Es"] * h
    for p, z in zip(pn, zs):
        k = int(round((z + N5B["Z"]) / h))
        host = [nid[(ci, ci, k)], nid[(ci + 1, ci, k)], nid[(ci, ci + 1, k)], nid[(ci + 1, ci + 1, k)]]
        c.append(("element", ["LadrunoEmbeddedNode", t.ele(), p, 4, *host, "-shape", 0.25, 0.25, 0.25,
                              0.25, "-k", K]))
    c += [("timeSeries", ["Linear", 1]), ("pattern", ["Plain", 1, 1]),
          ("load", [pn[0], N5B["H"], 0.0, 0.0, 0.0, 0.0, 0.0])]
    est = {1.0: "seconds", 0.5: "~10 s", 1 / 3: "< 2 min"}
    return deck(f"n5{'b' if head == 'free' else 'c'}_fe_h{h:.4g}", "N5b'" if head == "free" else "N5c'",
                c, _analysis(), [{"kind": "fe", "steps": 1, "dt": 1.0}],
                probes_end=[("u_head", "nodeDisp", [pn[0], 1])] +
                [(f"lf{e}", "eleResponse", [e, "localForce"]) for e in pe],
                meta={"est": est.get(min(est, key=lambda k: abs(k - h)), "?") + ", box",
                      "beam_eles": pe, "dim": 3, "head": head})


def beam_moments(rec, dim):
    """(max |M| over elements and ends, |M| at the head end of the top element).

    localForce: 2D [N_i V_i M_i N_j V_j M_j]; 3D [N Vy Vz T My Mz]_i then _j. The top element
    is the first listed (its j end is the head)."""
    Ms, head = [], None
    for k, e in enumerate(rec["meta"]["beam_eles"]):
        f = rec["end"][f"lf{e}"]
        if dim == 2:
            m = [abs(f[2]), abs(f[5])]
            hm = abs(f[5])
        else:
            m = [max(abs(f[4]), abs(f[5])), max(abs(f[10]), abs(f[11]))]
            hm = m[1]
        Ms += m
        if k == 0:
            head = hm
    return max(Ms), head


def n5_eval(rec_seam, rec_fe, band_u, band_m, head_moment=False):
    d = rec_seam["meta"]["dim"]
    us, uf = rec_seam["end"]["u_head"], rec_fe["end"]["u_head"]
    us = us[0] if isinstance(us, list) else us
    uf = uf[0] if isinstance(uf, list) else uf
    ms, hs = beam_moments(rec_seam, d)
    mf, hf = beam_moments(rec_fe, d)
    m_s, m_f = (hs, hf) if head_moment else (ms, mf)
    eu, em = abs(us / uf - 1), abs(m_s / m_f - 1)
    return {"u_seam": us, "u_fe": uf, "err_u": eu, "M_seam": m_s, "M_fe": m_f, "err_M": em,
            "gate": eu <= band_u and em <= band_m}


# =========================================================================== #
#  N13 — born after a stage                                                   #
# =========================================================================== #

def n13_seam(born="after"):
    """N5b' r1 (h = 1, linear, ppc 2, W = 5.5, Z = 10); the pile runs the full depth, its base
    node fixed in 6 DOF (exempt from N-K4 and from both rows). Stage 1: gravity ramp over 5 + an
    axial head load P = -500 on the same ramp; the pile `-free`; holds until stationary (<= 30).
    born = after: `-remove` the free row, add the tie row, one step (the gate).
    born = control: the same one step with no row change (risk R9).
    born = start: the tie row present from t = 0 (reported, the R3F squeeze)."""
    h = 1.0
    nx, W = n5b_box(h)
    c, t = [], Tags(1, 1)
    c += [("wipe", []), ("model", ["basic", "-ndm", 3, "-ndf", 3]),
          ("nDMaterial", ["ElasticIsotropic", 1, N5B["Es"], N5B["nus"], N5B["rhos"]])]
    pn, pe, _ = _pile(c, t, h, "free", depth=N5B["Z"], base_fixed=True)
    c += [("timeSeries", ["Path", 1, "-time", 0.0, 5.0, 1.0e9, "-values", 0.0, 1.0, 1.0]),
          ("pattern", ["Plain", 1, 1]), ("load", [pn[0], 0.0, 0.0, -500.0, 0.0, 0.0, 0.0])]
    c += [_grid((-W, -W, -N5B["Z"]), h, (nx, nx, int(round(N5B["Z"] / h)) + 1), "linear"),
          ("mpm", ["mode", "quasiStatic"]),
          ("mpm", ["body", 1, "box", -W, -W, -N5B["Z"], W, W, 0.0, "-ppc", 2, "-mat", 1, "-rho", N5B["rhos"]]),
          ("mpm", ["fix", "xmin", "x"]), ("mpm", ["fix", "xmax", "x"]), ("mpm", ["fix", "ymin", "y"]),
          ("mpm", ["fix", "ymax", "y"]), ("mpm", ["fix", "zmin", "xyz"]),
          ("timeSeries", ["Path", TS_HOST, "-time", 0.0, 5.0, 1.0e9, "-values", 0.0, 1.0, 1.0]),
          ("mpm", ["timeSeries", TS_HOST]), ("mpm", ["gravity", 0.0, 0.0, -9.81])]
    nodes = pn[:-1]                                   # the fixed base node is in no row
    K = 1e3 * N5B["Es"] * h
    tie = ("mpm", ["seam", "pile", "-nodes", *nodes, "-k", K])
    c.append(tie if born == "start" else ("mpm", ["seam", "pile0", "-nodes", *nodes, "-free"]))
    W_soil = N5B["rhos"] * 9.81 * (2 * W) ** 2 * N5B["Z"]
    stages = [{"kind": "mpm", "steps": 5, "dt": 1.0},
              {"kind": "mpm", "steps": 30, "dt": 1.0, "hold": {"tol": 1e-12}}]
    pre = []
    if born == "after":
        pre = [("mpm", ["seam", "pile0", "-remove"]), tie]
    stages.append({"kind": "mpm", "steps": 1, "dt": 1.0, "pre": pre, "snapshot_before": True})
    return deck(f"n13_seam_{born}", "N13", c, _analysis(test=("NormUnbalance", 1e-12 * W_soil, 40)),
                stages, probes_step=[SEAM_TALLY, ("sig", "mpm", ["particleData", "sig"])],
                probes_end=[("ties", "mpm", ["debug", "seam", "ties"])],
                meta={"est": "~5 min, box", "W_soil": W_soil})


def n13_eval(rec):
    """(a) max |Sigma t_FE| at the row's first step / W_soil (from the tally; per tie from
    `ties`); (b) max_p |sigma_after - sigma_before| / max_p |sigma_before|."""
    last = rec["steps"][-1]
    before = rec["snapshot_before"]["sig"]
    after = last["sig"]
    db = max(abs(a - b) for a, b in zip(after, before)) / max(abs(b) for b in before)
    ft = max(abs(v) for v in last["seam"][6:9])
    W = rec["meta"]["W_soil"]
    return {"tie_over_W": ft / W, "dsig_rel": db, "gate": ft / W < 1e-10 and db <= 1e-10}


# =========================================================================== #
#  Registry, runner, Tcl                                                      #
# =========================================================================== #

REGISTRY = {
    "n2_seam": (n2_seam, {"basis": ["linear", "bspline2"], "mesh": ["matching", "offset", "nonnested"],
                          "enforce": ["al", "penalty"]}),
    "n3_freq_seam": (n3_freq_seam, {"h": [0.5], "basis": ["gimp"]}),
    "n3_fe_freq": (n3_fe_freq, {"h": [0.5]}),
    "n3_pulse_seam": (n3_pulse_seam, {"h": [1.0, 0.5, 0.25], "basis": ["bspline2", "linear", "gimp"]}),
    "n4_seam": (n4_seam, {"h": [0.5, 0.25, 0.125], "variant": ["Q", "G", "T"]}),
    "n4_fe": (n4_fe, {"h_fe": [0.125, 0.0625, 0.03125, 0.015625]}),
    "n5a_seam": (n5a_seam, {"h": [1.0, 0.5, 0.25]}),
    "n5a_fe": (n5a_fe, {"h_fe": [1.0, 0.5, 0.25, 0.125, 0.0625]}),
    "n5b_seam": (n5b_seam, {"h": [1.0, 0.5, 1 / 3], "head": ["free", "fixed"]}),
    "n5b_fe": (n5b_fe, {"h": [1.0, 0.5, 1 / 3], "head": ["free", "fixed"]}),
    "n13_seam": (n13_seam, {"born": ["after", "control", "start"]}),
}


def _as_list(v):
    if isinstance(v, (list, tuple)):
        return [float(x) for x in v]
    return [float(v)]


def _call(ops, name, args):
    return getattr(ops, name)(*args)


def run_python(d, ops=None):
    """Execute a deck through `opensees` (or a given ops); return the record."""
    if ops is None:
        import opensees as ops                     # noqa: F811 (the fork's module)
    rec = {"name": d["name"], "gate": d["gate"], "meta": d["meta"], "steps": [], "end": {}}
    try:
        rec["build"] = ops.ladrunoBuild()
    except Exception:                               # a non-fork build: recorded, not fatal
        rec["build"] = None
    t0 = time.time()
    for name, args in d["model"]:
        _call(ops, name, args)
    for name, args in d["analysis"]:
        _call(ops, name, args)
    try:
        for st in d["stages"]:
            for name, args in st.get("pre", []):
                _call(ops, name, args)
            if st.get("snapshot_before"):
                rec["snapshot_before"] = {"sig": _as_list(ops.mpm("particleData", "sig"))}
            prev = None
            for _ in range(st["steps"]):
                if st["kind"] == "mpm":
                    ops.mpm("analyze", 1, st["dt"])
                else:
                    ok = ops.analyze(1, st["dt"]) if "Transient" in str(d["analysis"]) else ops.analyze(1)
                    if ok != 0:
                        raise RuntimeError(f"analyze returned {ok}")
                row = {lab: _as_list(_call(ops, cmd, args)) for lab, cmd, args in d["probes_step"]}
                rec["steps"].append(row)
                if st.get("hold") and "sig" in row:
                    if prev is not None:
                        dmax = max(abs(a - b) for a, b in zip(row["sig"], prev))
                        if dmax <= st["hold"]["tol"] * max(abs(v) for v in row["sig"]):
                            break
                    prev = row["sig"]
    except Exception as exc:                        # a refusal or a failed step is a record
        rec["stopped"] = repr(exc)
    for lab, cmd, args in d["probes_end"]:
        rec["end"][lab] = _as_list(_call(ops, cmd, args))
    rec["wall_s"] = time.time() - t0
    return rec


def _tcl_arg(a):
    return repr(a) if isinstance(a, float) else str(a)


def _tcl_line(n, args):
    """One command; `timeSeries Path` lists are braced."""
    if n == "timeSeries" and args and args[0] == "Path":
        out, cur = [], None
        for a in args:
            if a in ("-time", "-values"):
                if cur is not None:
                    out.append("{" + " ".join(cur) + "}")
                out.append(a)
                cur = []
            elif cur is not None:
                cur.append(_tcl_arg(a))
            else:
                out.append(_tcl_arg(a))
        out.append("{" + " ".join(cur) + "}")
        return f"{n} {' '.join(out)}"
    return f"{n} {' '.join(_tcl_arg(a) for a in args)}"


def _tcl_block(cmds):
    """Commands to Tcl lines; the `load` lines after a `pattern` go inside its block."""
    L, i = [], 0
    while i < len(cmds):
        n, args = cmds[i]
        if n == "pattern":
            j = i + 1
            body = []
            while j < len(cmds) and cmds[j][0] == "load":
                body.append("  " + _tcl_line(*cmds[j]))
                j += 1
            L.append(_tcl_line(n, args) + " {")
            L += body
            L.append("}")
            i = j
            continue
        L.append(_tcl_line(n, args))
        i += 1
    return L


def tcl_deck(d):
    """The deck for OpenSees.exe; probes print `P <label> <values>` lines. A hold stage runs its
    full step count (the Python runner stops it early on stationarity)."""
    L = _tcl_block(d["model"] + d["analysis"])
    for st in d["stages"]:
        L += _tcl_block(st.get("pre", []))
        if st.get("snapshot_before"):
            L.append('puts "SNAP sig [mpm particleData sig]"')
        L.append(f"for {{set s 0}} {{$s < {st['steps']}}} {{incr s}} {{")
        if st["kind"] == "mpm":
            L.append(f"  if {{[catch {{mpm analyze 1 {st['dt']!r}}} msg]}} {{ puts \"STOP $msg\"; break }}")
        else:
            L.append("  if {[analyze 1" + (f" {st['dt']!r}" if "Transient" in str(d["analysis"]) else "")
                     + "] != 0} { puts STOP; break }")
        for lab, cmd, args in d["probes_step"]:
            L.append(f'  puts "P {lab} [{cmd} {" ".join(_tcl_arg(a) for a in args)}]"')
        L.append("}")
    for lab, cmd, args in d["probes_end"]:
        L.append(f'puts "E {lab} [{cmd} {" ".join(_tcl_arg(a) for a in args)}]"')
    L.append('puts "DECK-DONE"')
    return "\n".join(L) + "\n"


def build(name, **kw):
    fn, _ = REGISTRY[name]
    return fn(**kw)


def _list():
    print(f"{'deck':16s} {'gate':6s}  parameters  ->  estimate")
    for name, (fn, params) in REGISTRY.items():
        import itertools
        keys = list(params)
        for combo in itertools.product(*[params[k] for k in keys]):
            kw = dict(zip(keys, combo))
            if name == "n2_seam" and kw["enforce"] == "penalty" and kw["mesh"] != "matching":
                continue
            if name == "n2_seam" and kw["mesh"] == "nonnested" and kw["basis"] != "linear":
                continue
            est = _estimate(name, kw)
            print(f"{name:16s} {REGISTRY_GATES[name]:6s}  {kw}  ->  {est}")


REGISTRY_GATES = {"n2_seam": "N2", "n3_freq_seam": "N3", "n3_fe_freq": "N3", "n3_pulse_seam": "N3",
                  "n4_seam": "N4", "n4_fe": "N4", "n5a_seam": "N5a", "n5a_fe": "N5a",
                  "n5b_seam": "N5b'", "n5b_fe": "N5b'", "n13_seam": "N13"}


def _estimate(name, kw):
    if name in ("n5b_seam", "n5b_fe") and kw.get("h", 1) < 0.4:
        return {"n5b_seam": "15-40 min, 3-6 GB, esmeralda", "n5b_fe": "< 2 min, box"}[name]
    return build(name, **kw)["meta"]["est"]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("cmd", choices=["list", "run", "tcl"])
    ap.add_argument("deck", nargs="?")
    ap.add_argument("--out", default=None)
    ap.add_argument("--h", type=float)
    ap.add_argument("--h_fe", type=float)
    ap.add_argument("--head")
    ap.add_argument("--basis")
    ap.add_argument("--mesh")
    ap.add_argument("--enforce")
    ap.add_argument("--variant")
    ap.add_argument("--born")
    a = ap.parse_args(argv)
    if a.cmd == "list":
        _list()
        return
    kw = {k: v for k, v in vars(a).items()
          if k not in ("cmd", "deck", "out") and v is not None}
    d = build(a.deck, **kw)
    if a.cmd == "tcl":
        sys.stdout.write(tcl_deck(d))
        return
    rec = run_python(d)
    text = json.dumps(rec)
    if a.out:
        with open(a.out, "w") as fh:
            fh.write(text)
    else:
        print(text)


if __name__ == "__main__":
    main()
