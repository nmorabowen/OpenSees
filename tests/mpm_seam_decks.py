"""WP-232n reference and seam decks, and the gate evaluators (232n-V).

One command per gate. Each runs its decks (a record that exists in --outdir for the same build is
reused), prints the table and the verdict, and exits 0 pass, 1 miss, 2 incomplete. PYTHONPATH
names the directory of the seam build's opensees.pyd. N0 runs first; nothing else counts before it.

    N0   py -3.12 -m pytest tests/test_ladruno_mpm_seam.py -k n0
    N1   py -3.12 -m pytest tests/test_ladruno_mpm_seam.py -k n1_         (and the whole MPM suite)
    N2   py -3.12 tests/mpm_seam_decks.py gate N2  --outdir <dir>             < 1 min, box
    N3   py -3.12 tests/mpm_seam_decks.py gate N3  --outdir <dir>             ~2 min, box
    N4   py -3.12 tests/mpm_seam_decks.py gate N4  --outdir <dir>             ~8 min, ~6 GB, box
    N5a  py -3.12 tests/mpm_seam_decks.py gate N5a --outdir <dir>             ~5 min, box
    N5b' py -3.12 tests/mpm_seam_decks.py gate N5b --h 1.0 --outdir <dir>     ~2 min, box; r2 and r3
         (--h 0.5, --h 0.3333333333333333) on esmeralda, then `gate N5b` over the same --outdir
    N5c' py -3.12 tests/mpm_seam_decks.py gate N5c --h 1.0 --outdir <dir>     as N5b'
    N6   py -3.12 tests/mpm_seam_decks.py gate N6  --outdir <dir>             ~5 min, box; clause 1 also
         reads every other seam record in --outdir, so run it last
    N7   py -3.12 tests/mpm_seam_decks.py gate N7  --outdir <dir>             < 2 min, box
    N8   py -3.12 tests/mpm_seam_decks.py gate N8  --outdir <dir>             ~20 min, box or esmeralda
    N9   py -3.12 -m pytest tests/test_ladruno_mpm_seam.py -k n9
    N10  py -3.12 tests/mpm_seam_decks.py gate N10 --outdir <dir>             < 1 min, box: the N4-T row, and
         "incomplete" for the N8 row, which --r 2 runs on a build with WP-318; one solver thread (plan 0c, 0e)
    N11  py -3.12 tests/mpm_seam_mutants.py <SLUG>                            on each mutant build
    N13  py -3.12 tests/mpm_seam_decks.py gate N13 --outdir <dir>             ~10 min, box

Every deck is data: a list of interpreter commands `(name, [args])`, the stages to run and the
probes to record. `run <deck>` executes one and writes its record, `tcl <deck>` prints it for
OpenSees.exe, `list` prints the rungs and run-time estimates. Bands and parameters are those of
`tests/mpm_seam_verification_plan.md` section 1; none is chosen here. Nothing here reads the
seam's C++: grammar and observables are those of `tests/mpm_seam_interface.md`.

The solver is LADRUNO_SEAM_SYSTEM when set, else Pardiso if the build has it and UmfPack if not (N8
takes LADRUNO_MPM_SYSTEM, as its reference leg does). Every record names it.

    py -3.12 tests/mpm_seam_decks.py run n4_fe --h_fe 0.03125 --out rec.json
    py -3.12 tests/mpm_seam_decks.py tcl n5b_seam --h 1.0 --head free > n5b_r1.tcl

Units kN, m, s, kPa, t/m^3; plane strain thickness 1.
"""
from __future__ import annotations

import argparse
import functools
import hashlib
import json
import math
import os
import subprocess
import sys
import time

HOST = 232                 # the MPM host pattern tag (as the 232f harness)
TS_HOST = 9001             # the host's own time series (gravity, `mpm timeSeries`)

_ASK_SYSTEM = """from _testbed import ops
ops.model('basic', '-ndm', 1, '-ndf', 1)
try:
    ops.system(%r)
except Exception:
    raise SystemExit('ANSWER no')
raise SystemExit('ANSWER yes')
"""


@functools.lru_cache(maxsize=None)
def knows_system(name):
    """Does this build have `system <name>`? Asked once, in a process of its own on the same engine:
    `system` replaces the solver of a live analysis, and a build that lacks it prints a warning. Without
    an opensees module (`list`, `tcl`) the answer is no; any other failure to ask is an error."""
    try:
        from _testbed.subprocess_run import pinned_child
    except ModuleNotFoundError:
        return False
    argv, env = pinned_child(["-c", _ASK_SYSTEM % name])
    p = subprocess.run(argv, env=env, stdin=subprocess.DEVNULL, capture_output=True, text=True,
                       encoding="utf-8", errors="replace", timeout=120)
    if "ANSWER " in p.stderr:
        return "ANSWER yes" in p.stderr
    raise RuntimeError(f"could not ask the opensees build for `system {name}` (exit {p.returncode}); "
                       f"set LADRUNO_SEAM_SYSTEM. {p.stderr[-1500:]}")


def seam_system():
    return os.environ.get("LADRUNO_SEAM_SYSTEM") or ("Pardiso" if knows_system("Pardiso") else "UmfPack")


# --------------------------------------------------------------------------- #
#  Deck container                                                              #
# --------------------------------------------------------------------------- #


def deck(name, gate, model, analysis, stages, probes_step=(), probes_end=(), meta=None,
         probes_start=()):
    """stages: [{"kind": "mpm"|"fe", "steps": n, "dt": dt, "pre": [(cmd, args)], "hold": None|
    {"tol": rel}, "ladder": None|LADDER, "dc": None|{"node", "dof", "ds"}}]. probes: [(label, cmd,
    args)] recorded before the first step / after every step / at the end; a cmd that starts with
    "@" is one of PROBES."""
    return {"name": name, "gate": gate, "model": list(model), "analysis": list(analysis),
            "stages": list(stages), "probes_step": list(probes_step),
            "probes_end": list(probes_end), "probes_start": list(probes_start),
            "meta": dict(meta or {})}


SEAM_TALLY = ("seam", "mpm", ["debug", "seam"])       # section 6.1
SEAM_TIES = ("ties", "mpm", ["debug", "seam", "ties"])  # section 6.2


def _analysis(test=("NormUnbalance", 1e-8, 25), constraints="Plain", integrator=None,
              transient=False):
    integ = integrator or (["Newmark", 0.5, 0.25] if transient else ["LoadControl", 1.0])
    return [("constraints", [constraints]), ("numberer", ["RCM"]), ("system", [seam_system()]),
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


def quad_block(cmds, tags, xs, ys, mat, rho=0.0, existing=None, ele="quad"):
    """Quads on the tensor mesh xs x ys; returns {(i, j): node tag}. `existing` maps (x, y) keys
    (rounded) to already-created node tags (shared nodes). ele "SSPquad" (its mass is the material's)
    for the decks of N10: a restored stock quad is not the saved one bit for bit (#1268, plan 0c)."""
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
            args = [e, nodes[(i, j)], nodes[(i + 1, j)], nodes[(i + 1, j + 1)], nodes[(i, j + 1)]]
            args += {"quad": [1.0, "PlaneStrain", mat], "SSPquad": [mat, "PlaneStrain", 1.0]}[ele]
            if rho:
                assert ele == "quad"
                args += [0.0, rho, 0.0, 0.0]
            cmds.append(("element", [ele] + args))
            eles.append(e)
    return nodes, eles


REACH = {"linear": 0.0, "gimp": 0.0, "bspline2": 0.5, "bspline3": 1.0}


def folded(basis, h, nodes, faces):
    """Seam nodes whose support reaches a ghost behind a fixed face (interface 2.3 item 3), and
    the components those faces fix: ruling 8 gates N6's per-step identity on the others only."""
    n, comps = 0, set()
    for x in nodes:
        hit = False
        for f, x0 in faces.items():
            d = "xyz".index(f[0])
            if abs(x[d] - x0) < REACH[basis] * h - 1e-12:
                hit = True
                comps.add(d)
        n += hit
    return {"nodes": n, "comps": sorted(comps)}


def stopped_runs(a):
    """Every record in `a` (a record, or {rung: record}) whose run stopped before its end."""
    if isinstance(a, dict):
        if "stopped" in a:
            yield a
        for v in a.values():
            yield from stopped_runs(v)


def needs_every_run(evaluate):
    """A run that stopped is a miss with its reason. Its end state is that of another time, or is
    not there at all, so `evaluate` never sees it."""
    @functools.wraps(evaluate)
    def row(*recs, **kw):
        for r in stopped_runs(dict(enumerate(recs))):
            return {"stopped": f"{r['name']} after {len(r['steps'])} step(s): {r['stopped']}", "gate": False}
        return evaluate(*recs, **kw)
    return row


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
                _analysis(test=("NormUnbalance", 1e-10, 25)), st,     # less is round-off: plan 0b
                probes_step=[SEAM_TALLY, ("sig", "mpm", ["particleData", "sig"])] +
                [(f"q{e}", "eleResponse", [e, "stresses"]) for e in eles],
                meta={"est": "< 10 s, box", "p": N2["p"], "fe_eles": eles, "ndm": 2,
                      "folded": folded(basis, h, [(x, 0.0) for x in xs], {"xmin": 0.0, "xmax": 4.0}),
                      "reference": "closed form sigma_yy = -p"})


@needs_every_run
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
                meta={"est": "< 1 min, box", "T_closed": T, "tip": tip, "ndm": 2,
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


@needs_every_run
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
                probes_start=[(f, "mpm", ["particleData", f]) for f in ("x", "m", "v", "sig")],
                probes_end=[(f, "mpm", ["particleData", f]) for f in ("x", "m", "v", "sig")],
                meta={"est": "seconds, box", "c": c_, "E": E, "ndm": 2,
                      "folded": folded(basis, h, [(L / 2, j * h) for j in range(3)],
                                       {"ymin": 0.0, "ymax": 2 * h})})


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


@needs_every_run
def n3_pulse_eval(recs):
    """recs {h: record}: E_ref / E_inc <= 0.05 at h = L/64 and strictly decreasing from L/16."""
    r = {h: n3_pulse_energy(q["start"], q["end"], q["meta"]["c"], q["meta"]["E"])
         for h, q in recs.items()}
    v = [r[h] for h in sorted(r, reverse=True)]
    full = sorted(r, reverse=True) == [1.0, 0.5, 0.25]
    return {"ratio": r, "gate": (v[-1] <= 0.05 and all(b < a for a, b in zip(v, v[1:])))
            if full else None}


# =========================================================================== #
#  N4 — rigid footing, plane strain                                           #
# =========================================================================== #
N4 = {"B": 2.0, "Es": 1.0e5, "nus": 0.3, "rhos": 2.0, "Ef": 1.0e8, "nuf": 0.2, "rhof": 2.4, "q": 100.0}


def _n4_footing(c, t, h, mat, existing=None, ele="quad"):
    xs = linspace(0.0, N4["B"] / 2, int(round(N4["B"] / 2 / h)))
    ys = linspace(0.0, 0.5, max(1, int(round(0.5 / h))))
    nodes, eles = quad_block(c, t, xs, ys, mat, existing=existing, ele=ele)
    return nodes, eles, xs, ys


def n4_seam(h, variant="Q"):
    """MPM layer x in [0, 10] (half model), y in [-8, 0]; FE footing x in [0, 1], y in [0, 0.5].

    variant Q: q = 100 on a Path ramp over t in [0, 5], 5 load + 5 hold steps (the gate).
    variant G: gravity, no q (N6's second clause). variant T: Newmark, dt = 0.005, q over 0.1 s,
    60 steps, an SSPquad footing (N10 restart / N12 rows; the harness adds `database` / `save` at step
    30)."""
    c, t = [], Tags(1, 1)
    c += [("wipe", []), ("model", ["basic", "-ndm", 2, "-ndf", 2]),
          ("nDMaterial", ["ElasticIsotropic", 1, N4["Es"], N4["nus"], N4["rhos"]]),
          ("nDMaterial", ["ElasticIsotropic", 2, N4["Ef"], N4["nuf"], N4["rhof"] if variant == "G" else 0.0])]
    nodes, eles, xs, ys = _n4_footing(c, t, h, 2, ele="SSPquad" if variant == "T" else "quad")
    for j in range(len(ys)):
        c.append(("fix", [nodes[(0, j)], 1, 0]))
    nyc = int(round(8 / h)) + 2
    transient = variant == "T"
    c += [_grid((0.0, -8.0), h, (int(round(10 / h)), nyc), "gimp"),
          ("mpm", ["mode", "implicit" if transient else "quasiStatic"]),
          ("mpm", ["body", 1, "box", 0.0, -8.0, 10.0, 0.0, "-ppc", 2, "-mat", 1, "-rho", N4["rhos"]]),
          ("mpm", ["fix", "xmin", "x"]), ("mpm", ["fix", "xmax", "x"]), ("mpm", ["fix", "ymin", "xy"])]
    top, W_fe = len(ys) - 1, 0.0
    if variant == "G":
        c += [("timeSeries", ["Path", TS_HOST, "-time", 0.0, 5.0, 1.0e9, "-values", 0.0, 1.0, 1.0]),
              ("mpm", ["timeSeries", TS_HOST]), ("mpm", ["gravity", 0.0, -9.81])]
        c += [("timeSeries", ["Path", 1, "-time", 0.0, 5.0, 1.0e9, "-values", 0.0, 1.0, 1.0]),
              ("pattern", ["Plain", 1, 1])]
        dx, dy = xs[1] - xs[0], ys[1] - ys[0]
        for (i, j), k in nodes.items():       # lumped FE weight: rho g x tributary area
            a = dx * dy * (0.5 if i in (0, len(xs) - 1) else 1.0) * (0.5 if j in (0, top) else 1.0)
            W_fe += N4["rhof"] * 9.81 * a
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
                probes_step=[("u00", "nodeDisp", [nodes[(0, 0)], 2]), SEAM_TALLY, SEAM_TIES],
                probes_end=[("m", "mpm", ["particleData", "m"]),
                            ("R_ymin", "@face_reaction", [1, -8.0]),
                            ("R_fe", "@node_reaction_sum", [nodes[(0, j)] for j in range(len(ys))])] +
                [(f, "mpm", ["particleData", f]) for f in (("x", "v", "F", "sig") if transient else ())],
                meta={"est": est + ", box", "settlement_node": nodes[(0, 0)], "h": h, "ndm": 2,
                      "W_fe": W_fe, "g": 9.81})


@needs_every_run
def n4_eval(seam, fe):
    """N4: seam {h: record of variant Q}, fe {h_fe: record}. Settlement at the end of the load
    (step 5) within 5 % of the bonded FE reference at B/64 at the finest rung, and the error not
    increasing over B/h = 4, 8, 16. Reported: the drift over the holds, and how far the reference
    still moves from B/64 to B/128 (the row is ill-posed if that is not well below 5 %)."""
    ref = -fe[0.03125]["end"]["u00"][0]
    err, drift = {}, {}
    for h, r in seam.items():
        s = [-q["u00"][0] for q in r["steps"]]
        err[h] = abs(s[4] - ref) / ref
        drift[h] = max(abs(v - s[4]) for v in s[5:]) / s[4]
    e = [err[h] for h in sorted(err, reverse=True)]
    full = sorted(err, reverse=True) == [0.5, 0.25, 0.125]
    moved = abs(fe[0.015625]["end"]["u00"][0] / -ref - 1) if 0.015625 in fe else None
    return {"s_fe": ref, "err": err, "hold_drift": drift, "ref_B64_to_B128": moved,
            "gate": (e[-1] <= 0.05 and all(b <= a for a, b in zip(e, e[1:]))) if full else None}


def parse_ties(flat, ndm):
    """Section 6.2's flat record, one dict per tie."""
    out, i = [], 0
    while i < len(flat):
        t = {"fe": int(flat[i]), "ele": int(flat[i + 1]), "ndf": int(flat[i + 2]),
             "M": int(flat[i + 3]), "K": flat[i + 4]}
        i += 5
        for f in ("s", "lam", "g_conv", "t_conv"):
            t[f] = list(flat[i:i + 3])
            i += 3
        rows = [flat[i + k * (2 + ndm):i + (k + 1) * (2 + ndm)] for k in range(t["M"])]
        i += t["M"] * (2 + ndm)
        t["tags"], t["ids"] = [int(r[0]) for r in rows], [int(r[1]) for r in rows]
        t["N"] = [list(r[2:]) for r in rows]
        out.append(t)
    if i != len(flat):
        raise ValueError("`mpm debug seam ties` does not parse at ndm = %d" % ndm)
    return out


def _norm(v):
    return math.sqrt(sum(x * x for x in v))


def n6_clause1(rec):
    """N6 (i), every step: |sum_FE + sum_grid| / |sum_FE| <= 1e-10 over the components no folded
    face fixes (ruling 8). Where the individual forces cancel, |sum_FE| is itself round-off and
    the ratio measures nothing (risk R10, N7): such a step is listed with both sums and not
    judged, but only if the residual is round-off of the tie forces too (64 eps sum|t_i|). A side
    that is missing is far above that, so it is never excused. A run that stopped is judged on the
    steps it accepted; with none it gives no verdict."""
    skip = rec["meta"].get("folded", {}).get("comps", [])
    comp = [d for d in range(3) if d not in skip]
    worst, degenerate = 0.0, []
    for k, st in enumerate(rec["steps"]):
        fe = [st["seam"][6 + d] for d in comp]
        gr = [st["seam"][9 + d] for d in comp]
        res, net = _norm([a + b for a, b in zip(fe, gr)]), _norm(fe)
        if net > 0.0 and res <= 1e-10 * net:
            worst = max(worst, res / net)
            continue
        size = sum(_norm(t["t_conv"]) for t in parse_ties(st["ties"], rec["meta"]["ndm"])) \
            if "ties" in st else 0.0
        if res <= 64 * 2.220446049250313e-16 * size:
            degenerate.append({"step": k + 1, "fe": fe, "grid": gr, "sum_abs": size})
        else:
            worst = max(worst, res / net if net > 0.0 else float("inf"))
    n = len(rec["steps"]) - len(degenerate)
    return {"worst": worst, "steps": n, "degenerate": degenerate,
            "folded_nodes": rec["meta"].get("folded", {}).get("nodes", 0),
            **({"stopped": rec["stopped"]} if "stopped" in rec else {}),
            "gate": (worst <= 1e-10) if n else None}


@needs_every_run
def n6_clause2(rec):
    """N6 (ii), N4-G at the last hold step: the support reactions against the weight, rel 1e-6.
    Reactions of the grid nodes on ymin plus every FE SP; the seam's own debug output is not read."""
    W = sum(rec["end"]["m"]) * rec["meta"]["g"] + rec["meta"]["W_fe"]
    R = rec["end"]["R_ymin"][1] + rec["end"]["R_fe"][1]
    return {"W": W, "R": R, "W_fe_over_W": rec["meta"]["W_fe"] / W, "err": abs(R - W) / W,
            "gate": abs(R - W) / W <= 1e-6}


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
                probes_step=[SEAM_TALLY, SEAM_TIES],
                probes_end=[("u_head", "nodeDisp", [wn[0], 1])] +
                [(f"lf{e}", "eleResponse", [e, "localForce"]) for e in we],
                meta={"est": est + ", box", "beam_eles": we, "dim": 2, "ndm": 2})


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
                c, _analysis(), [{"kind": "mpm", "steps": 1, "dt": 1.0}],
                probes_step=[SEAM_TALLY, SEAM_TIES],
                probes_end=[("u_head", "nodeDisp", [pn[0], 1])] +
                [(f"lf{e}", "eleResponse", [e, "localForce"]) for e in pe],
                meta={"est": est.get(min(est, key=lambda k: abs(k - h)), "?"), "beam_eles": pe,
                      "dim": 3, "ndm": 3, "head": head,
                      "particles": (nx * 2) ** 2 * int(round(N5B["Z"] / h)) * 2})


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


@needs_every_run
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
#  N7 — cell crossing under a rigid translation                               #
# =========================================================================== #
N7 = {"h": 0.5, "Es": 1.0e5, "nus": 0.3, "rhos": 2.0, "Ef": 3.0e5, "nuf": 0.2, "D": 0.2,
      "steps": 25, "step_h": (0.13, 0.068, 0.041)}


def _n7_drive(lo, cells, h, ndm):
    """One gridvel box over every real and ghost node, every component, from t = 0."""
    v = [f * h for f in N7["step_h"][:ndm]]
    a = [x - 3 * h for x in lo]
    b = [x + (n + 3) * h for x, n in zip(lo, cells)]
    return v, ("mpm", ["gridvel", "move", "box", *a, *b, "v", *v, "start", 0.0])


def n7_2d(basis="linear"):
    """The N2 geometry, matching mesh, in an 18 x 16 grid; no FE node has an SP, so the block
    follows the grid through its ties alone. 25 steps of (0.13 h, 0.068 h): 3.25 h and 1.7 h."""
    h, lo, cells = N7["h"], (-1.5, -3.5), (18, 16)
    c, t = [], Tags(1, 1)
    c += [("wipe", []), ("model", ["basic", "-ndm", 2, "-ndf", 2]),
          ("nDMaterial", ["ElasticIsotropic", 1, N7["Es"], N7["nus"], N7["rhos"]]),
          ("nDMaterial", ["ElasticIsotropic", 2, N7["Ef"], N7["nuf"], 0.0])]
    nodes, eles = quad_block(c, t, linspace(0.0, 4.0, 8), linspace(0.0, 2.0, 4), 2)
    v, drive = _n7_drive(lo, cells, h, 2)
    c += [_grid(lo, h, cells, basis), ("mpm", ["mode", "quasiStatic"]),
          ("mpm", ["body", 1, "box", 0.0, -2.0, 4.0, 0.0, "-ppc", 2, "-mat", 1, "-rho", N7["rhos"]]),
          drive, ("mpm", ["seam", "iface", "-nodes", *[nodes[(i, 0)] for i in range(9)]])]
    return deck(f"n7_2d_{basis}", "N7", c,
                _analysis(test=("NormUnbalance", 1e-6, 25), constraints="Transformation"),
                [{"kind": "mpm", "steps": N7["steps"], "dt": 1.0}],
                probes_step=[SEAM_TALLY, SEAM_TIES, ("sig", "mpm", ["particleData", "sig"]),
                             ("u", "@node_disp", [2, *nodes.values()])] +
                [(f"q{e}", "eleResponse", [e, "stresses"]) for e in eles],
                meta={"est": "seconds, box", "ndm": 2, "h": h, "v": v, "E": N7["Es"], "quads": eles,
                      "beams": []})


def n7_3d(basis="linear"):
    """A 3h x 3h x 2h soil block with a vertical 6-DOF beam inside it on a cell-centre line, tied
    at every node, only the top node's twist fixed (N-K10). The one gate that re-points a 6-DOF
    seam node."""
    h, lo, cells, D = N7["h"], (-1.0, -1.0, -1.0), (11, 9, 8), N7["D"]
    c, t = [], Tags(1, 1)
    E, G = N5B["Ep"], N5B["Ep"] / (2 * (1 + N5B["nup"]))
    A, I, J = math.pi * D * D / 4, math.pi * D ** 4 / 64, math.pi * D ** 4 / 32
    c += [("wipe", []), ("model", ["basic", "-ndm", 3, "-ndf", 3]),
          ("nDMaterial", ["ElasticIsotropic", 1, N7["Es"], N7["nus"], N7["rhos"]]),
          ("model", ["basic", "-ndm", 3, "-ndf", 6]), ("geomTransf", ["Linear", 1, 1.0, 0.0, 0.0])]
    pn = [t.node() for _ in range(3)]
    c += [("node", [k, 1.5 * h, 1.5 * h, i * h]) for i, k in enumerate(pn)]
    pe = []
    for a, b in zip(pn, pn[1:]):
        pe.append(t.ele())
        c.append(("element", ["ElasticTimoshenkoBeam", pe[-1], a, b, E, G, A, J, I, I, 0.9 * A,
                              0.9 * A, 1]))
    c.append(("fix", [pn[-1], 0, 0, 0, 0, 0, 1]))
    v, drive = _n7_drive(lo, cells, h, 3)
    c += [_grid(lo, h, cells, basis), ("mpm", ["mode", "quasiStatic"]),
          ("mpm", ["body", 1, "box", 0.0, 0.0, 0.0, 3 * h, 3 * h, 2 * h, "-ppc", 2, "-mat", 1,
                   "-rho", N7["rhos"]]),
          drive, ("mpm", ["seam", "pile", "-nodes", *pn])]
    return deck(f"n7_3d_{basis}", "N7", c,
                _analysis(test=("NormUnbalance", 1e-6, 25), constraints="Transformation"),
                [{"kind": "mpm", "steps": N7["steps"], "dt": 1.0}],
                probes_step=[SEAM_TALLY, SEAM_TIES, ("sig", "mpm", ["particleData", "sig"]),
                             ("u", "@node_disp", [3, *pn])] +
                [(f"b{e}", "eleResponse", [e, "localForce"]) for e in pe],
                meta={"est": "seconds, box", "ndm": 3, "h": h, "v": v, "E": N7["Es"], "quads": [],
                      "beams": pe, "A": A, "Av": 0.9 * A, "Wb": I / (D / 2), "Wt": J / (D / 2)})


@needs_every_run
def n7_eval(rec):
    """Every step: max |stress| (particles, FE Gauss points, beam forces over the section) below
    1e-8 E; both gaps below 1e-10 h, the seam's own report (step increment and carried slip) and
    max |u_FE - d(t)| against the prescribed motion, which the seam cannot fool. Every tied node
    must have changed its support at least twice, or the deck tested nothing."""
    m = rec["meta"]
    nd, sig, gap_seam, gap_u, ids, moves = m["ndm"], 0.0, 0.0, 0.0, {}, {}
    for k, st in enumerate(rec["steps"], start=1):
        sig = max(sig, max(abs(x) for x in st["sig"]),
                  max((abs(x) for e in m["quads"] for x in st[f"q{e}"]), default=0.0))
        for e in m["beams"]:
            f = st[f"b{e}"]
            for N, V1, V2, T, M1, M2 in (f[:6], f[6:]):
                sig = max(sig, abs(N) / m["A"], abs(V1) / m["Av"], abs(V2) / m["Av"],
                          abs(T) / m["Wt"], abs(M1) / m["Wb"], abs(M2) / m["Wb"])
        gap_seam = max(gap_seam, st["seam"][12], st["seam"][14])
        u = st["u"]
        gap_u = max(gap_u, max(_norm([u[i + d] - k * m["v"][d] for d in range(nd)])
                               for i in range(0, len(u), nd)))
        for t in parse_ties(st["ties"], nd):
            if t["fe"] in ids and ids[t["fe"]] != t["ids"]:
                moves[t["fe"]] = moves.get(t["fe"], 0) + 1
            ids[t["fe"]] = t["ids"]
    crossed = min((moves.get(f, 0) for f in ids), default=0)
    done = len(rec["steps"]) == N7["steps"]
    return {"steps": len(rec["steps"]), "sig_over_E": sig / m["E"], "gap_seam_over_h": gap_seam / m["h"],
            "gap_u_over_h": gap_u / m["h"], "min_support_changes": crossed,
            "gate": done and crossed >= 2 and sig < 1e-8 * m["E"]
            and gap_seam < 1e-10 * m["h"] and gap_u < 1e-10 * m["h"]}


# =========================================================================== #
#  N8 — large deformation: the WP-244 rough footing, driven through the seam  #
# =========================================================================== #
N8 = {"B": 2.0, "ds": 0.002, "points": (0.05, 0.10, 0.15), "nds": 77, "Ef": 4.5e7, "nuf": 0.2}


def _n8_case(r):
    import ladruno_mpm_antilocking_harness as AL
    return AL, AL.case_by_name(f"footing_mildcone_r{r}_al")


def n8_seam(r=2, born="start", ele="quad"):
    """`footing_mildcone_r<r>_al` with its gridvel footing replaced by an FE footing (quads,
    B/2 x 0.5 m, mesh h, E_f = 1e3 E_soil) tied at its base; everything else is that case, read
    from its file. Stage 1: the surcharge, 10 LoadControl steps. Stage 2: DisplacementControl on
    the top node at x = 0, 0.002 m per step to s = 0.154 m, on the case's own ladder. The pattern
    is 1 kPa on the footing top from t = 10 on, so q = lambda - 10.

    born = stage2 (reported, N-K9): the footing is held and `-free` through stage 1. ele = SSPquad:
    both runs of N10's second row."""
    AL, case = _n8_case(r)
    h, lad = case["h"], case["ladder"]
    c = [(n, AL.H._py_args(a)) for n, a in AL.model_commands(case)
         if not (n == "mpm" and a[0] == "gridvel")]
    c.append(("nDMaterial", ["ElasticIsotropic", 2, N8["Ef"], N8["nuf"], 0.0]))
    xs = linspace(0.0, N8["B"] / 2, int(round(N8["B"] / 2 / h)))
    ys = linspace(0.0, 0.5, int(round(0.5 / h)))
    nodes, _ = quad_block(c, Tags(1, 1), xs, ys, 2, ele=ele)
    top = len(ys) - 1
    late = born == "stage2"
    for (i, j), k in nodes.items():
        if i == 0 or (late and j == top):
            c.append(("fix", [k, 1 if i == 0 else 0, 1 if late and j == top else 0]))
    c += [("timeSeries", ["Path", 1, "-time", 0.0, 10.0, 1.0e6 + 10.0, "-values", 0.0, 0.0, 1.0e6]),
          ("pattern", ["Plain", 1, 1])]
    c += [("load", [nodes[(i, top)], 0.0, -w]) for i, w in enumerate(tributary(xs))]
    base = [nodes[(i, 0)] for i in range(len(xs))]
    rest = [k for (i, j), k in nodes.items() if j > 0]
    tie = ("mpm", ["seam", "footing", "-nodes", *base])
    c.append(("mpm", ["seam", "sides", "-nodes", *rest, "-free"]))
    c.append(("mpm", ["seam", "footing0", "-nodes", *base, "-free"]) if late else tie)
    c.append(("mpm", ["cut", 2.0, 0]))             # the ladder cuts, not the driver
    ctl = nodes[(0, top)]
    pre = []
    if late:
        pre = [("mpm", ["seam", "footing0", "-remove"]), tie]
        pre += [("remove", ["sp", nodes[(i, top)], 2]) for i in range(len(xs))]
    an = _analysis(test=("NormUnbalance", 1e-6, 40))
    an[2] = ("system", [os.environ.get("LADRUNO_MPM_SYSTEM", "UmfPack")])   # as the reference leg
    est = {2: "~10 min, box or esmeralda", 3: "1-3 h, esmeralda"}.get(r, "?")
    return deck(f"n8_seam_r{r}" + ("_stage2" if late else "") + ("" if ele == "quad" else f"_{ele}"),
                "N8", c, an,
                [{"kind": "mpm", "steps": 10, "dt": 1.0, "ladder": lad},
                 {"kind": "mpm", "steps": N8["nds"], "dt": 1.0, "ladder": lad, "pre": pre,
                  "dc": {"node": ctl, "dof": 2, "ds": -N8["ds"]}}],
                probes_step=[("time", "getTime", []), ("u", "nodeDisp", [ctl, 2]), SEAM_TALLY, SEAM_TIES],
                meta={"est": est, "ndm": 2, "h": h, "half_B": N8["B"] / 2, "r": r})


def n8_reference(r=2, ops=None):
    """The gridvel run of the same case, on this build, to the same settlement."""
    if ops is None:
        import opensees as ops                     # noqa: F811 (the fork's module)
    AL, case = _n8_case(r)
    case["steps"] = 10 + N8["nds"]
    run = AL.run_ladder(case, ops, log=lambda m: print(m, file=sys.stderr, flush=True))
    t, q = AL.footing_series(run, width=N8["B"] / 2)
    return {"name": f"n8_gridvel_r{r}", "gate": "N8", "meta": {"r": r}, "build": build_id(ops),
            "system": os.environ.get("LADRUNO_MPM_SYSTEM", "UmfPack"),
            "wall_s": run["wall_s"], "stopped_at_step": run["stopped"],
            "failed_attempts": run["failed_attempts"], "curve": curve_from_t(t, q)}


def curve_from_t(t, q):
    return [[N8["ds"] * (a - 10.0), b] for a, b in zip(t, q) if a >= 10.0 - 1e-9]


def n8_curve(rec):
    """[(s, q)] from the seam run: s from the end of stage 1, q = lambda - 10 (kPa); empty if it
    stopped in stage 1."""
    st = rec["steps"][9:]
    if not st:
        return []
    u0 = st[0]["u"][0]
    return [[-(x["u"][0] - u0), x["time"][0] - 10.0] for x in st]


def at_s(curve, s):
    """Linear in s; None past the end of the curve (a run that stopped has no value there)."""
    for (a, qa), (b, qb) in zip(curve, curve[1:]):
        if a - 1e-12 <= s <= b + 1e-12:
            return qa + (qb - qa) * (s - a) / (b - a)
    return None


def n8_eval(rec, ref):
    """q within 10 % of the gridvel run at s = 0.05, 0.10 and 0.15 m (owner's Q7). A point the
    reference did not reach has no reference and is not judged; one the seam run did not reach is a
    miss. Reported: q from the tie forces against q from lambda."""
    curve, rows, ok = n8_curve(rec), [], []
    for s in N8["points"]:
        a, b = at_s(curve, s), at_s(ref["curve"], s)
        e = abs(a - b) / b if a is not None and b is not None else None
        rows.append({"s": s, "q_seam": a, "q_gridvel": b, "err": e,
                     "verdict": "no reference" if b is None else
                     "pass" if e is not None and e <= 0.10 else "miss"})
        if b is not None:
            ok.append(rows[-1]["verdict"] == "pass")
    tie = max((abs(-x["seam"][7] / rec["meta"]["half_B"] - (x["time"][0] - 10.0))
               / max(abs(x["time"][0] - 10.0), 1.0) for x in rec["steps"][10:]), default=None)
    return {"points": rows, "q_tie_vs_lambda": tie, "failed_attempts": rec.get("failed_attempts"),
            **({"stopped": rec["stopped"]} if "stopped" in rec else {}),
            "gate": (all(ok) and len(ok) == 3) if len(ok) == 3 or not all(ok) else None}


# =========================================================================== #
#  N10 — restart: the finite elements alone                                   #
# =========================================================================== #

def n10_fe(ele="quad"):
    """3 x 3 elements and no MPM: base fixed, a load on the top nodes, ten static steps. Saved and
    restored at step 5, it says whether the finite elements alone survive a restart bit for bit."""
    c, t = [("wipe", []), ("model", ["basic", "-ndm", 2, "-ndf", 2]),
            ("nDMaterial", ["ElasticIsotropic", 1, 1.0e5, 0.3, 0.0])], Tags(1, 1)
    xs = linspace(0.0, 1.5, 3)
    nodes, eles = quad_block(c, t, xs, xs, 1, ele=ele)
    c += [("fix", [nodes[(i, 0)], 1, 1]) for i in range(4)]
    c += [("timeSeries", ["Linear", 1]), ("pattern", ["Plain", 1, 1])]
    c += [("load", [nodes[(i, 3)], 7.0, -100.0 * w]) for i, w in enumerate(tributary(xs))]
    return deck(f"n10_fe_{ele}", "N10", c, _analysis(integrator=["LoadControl", 0.1]),
                [{"kind": "fe", "steps": 10, "dt": 1.0}],
                probes_step=[("u", "@node_disp", [2, *nodes.values()])] +
                [(f"f{e}", "eleResponse", [e, "forces"]) for e in eles], meta={"est": "< 1 s, box"})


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
                meta={"est": "~5 min, box", "W_soil": W_soil, "ndm": 3, "head": pn[0], "K": K})


def n13_small(born="after"):
    """N13 in 2D at 80 particles, for the automatic suite: soil 5 x 4 (h = 1, linear, ppc 2), an
    ndf-3 pile on the cell-centre line x = 0 over the full depth, base fixed, axial head load.
    Same stages, same bands."""
    h, W2, Z = 1.0, 2.5, 4.0
    c = [("wipe", []), ("model", ["basic", "-ndm", 2, "-ndf", 2]),
         ("nDMaterial", ["ElasticIsotropic", 1, N5B["Es"], N5B["nus"], N5B["rhos"]]),
         ("model", ["basic", "-ndm", 2, "-ndf", 3]), ("geomTransf", ["Linear", 1])]
    pn = list(range(1, 6))
    c += [("node", [k, 0.0, -(k - 1) * h]) for k in pn]
    E, G, A, I = N5A["Ew"], N5A["Ew"] / 2.4, 0.5, 0.5 ** 3 / 12
    c += [("element", ["ElasticTimoshenkoBeam", k, k + 1, k, E, G, A, I, 5 * A / 6, 1]) for k in pn[:-1]]
    c += [("fix", [pn[-1], 1, 1, 1]),
          ("timeSeries", ["Path", 1, "-time", 0.0, 5.0, 1.0e9, "-values", 0.0, 1.0, 1.0]),
          ("pattern", ["Plain", 1, 1]), ("load", [pn[0], 0.0, -500.0, 0.0]),
          _grid((-W2, -Z), h, (5, 5), "linear"), ("mpm", ["mode", "quasiStatic"]),
          ("mpm", ["body", 1, "box", -W2, -Z, W2, 0.0, "-ppc", 2, "-mat", 1, "-rho", N5B["rhos"]]),
          ("mpm", ["fix", "xmin", "x"]), ("mpm", ["fix", "xmax", "x"]), ("mpm", ["fix", "ymin", "xy"]),
          ("timeSeries", ["Path", TS_HOST, "-time", 0.0, 5.0, 1.0e9, "-values", 0.0, 1.0, 1.0]),
          ("mpm", ["timeSeries", TS_HOST]), ("mpm", ["gravity", 0.0, -9.81])]
    K, W_soil = 1e3 * N5B["Es"] * h, N5B["rhos"] * 9.81 * 2 * W2 * Z
    c.append(("mpm", ["seam", "pile0", "-nodes", *pn[:-1], "-free"]))
    pre = [("mpm", ["seam", "pile0", "-remove"]), ("mpm", ["seam", "pile", "-nodes", *pn[:-1], "-k", K])]
    return deck(f"n13_small_{born}", "N13", c, _analysis(test=("NormUnbalance", 1e-12 * W_soil, 40)),
                [{"kind": "mpm", "steps": 5, "dt": 1.0},
                 {"kind": "mpm", "steps": 30, "dt": 1.0, "hold": {"tol": 1e-12}},
                 {"kind": "mpm", "steps": 1, "dt": 1.0, "pre": pre if born == "after" else [],
                  "snapshot_before": True}],
                probes_step=[SEAM_TALLY, ("sig", "mpm", ["particleData", "sig"])],
                probes_end=[SEAM_TIES, ("u_head", "nodeDisp", [pn[0], 2])],
                meta={"est": "seconds, box", "W_soil": W_soil, "ndm": 2, "head": pn[0], "K": K})


@needs_every_run
def n13_eval(rec, control=None):
    """(a) max over ties of |t| at the row's first step / W_soil < 1e-10, tie by tie (a sum would
    let opposite forces cancel); (b) max_p |sigma_after - sigma_before| / max_p |sigma_before|
    <= 1e-10. `control`, the same step with no row added: if it moves sigma by more than the band
    itself, the holds had not converged and the row is ill-posed (risk R9)."""
    def moved(r):
        b, a = r["snapshot_before"]["sig"], r["steps"][-1]["sig"]
        return max(abs(x - y) for x, y in zip(a, b)) / max(abs(y) for y in b)
    m = rec["meta"]
    ties = parse_ties(rec["end"]["ties"], m["ndm"])
    ft = max((_norm(t["t_conv"]) for t in ties), default=float("nan"))
    out = {"ties": len(ties), "tie_over_W": ft / m["W_soil"], "dsig_rel": moved(rec),
           "control_dsig_rel": moved(control) if control else None}
    out["ill_posed"] = bool(control) and out["control_dsig_rel"] > 1e-10
    out["gate"] = None if out["ill_posed"] else \
        bool(ties) and out["tie_over_W"] < 1e-10 and out["dsig_rel"] <= 1e-10
    return out


# =========================================================================== #
#  N0 (ii) — the coupled strip of the oracle, and its two-crossing variant    #
# =========================================================================== #

def _oracle():
    import mpm_seam_reference as R
    return R


def carry(layout="BAR", enforce="penalty"):
    """The engine side of `mpm_seam_reference.Bar`: one deck per layout, compared step by step.
    Quasi-static, so `-enforce al` is allowed. The tolerance is far below the band: the
    comparison is of converged states."""
    L = getattr(_oracle(), layout)
    n = len(L["series"])
    c = [("wipe", []), ("model", ["basic", "-ndm", 2, "-ndf", 2]),
         ("nDMaterial", ["ElasticIsotropic", 1, 1000.0, L["nu"], 1.0]),
         ("uniaxialMaterial", ["Elastic", 2, 1000.0])]
    c += [("node", [i + 1, *x]) for i, x in enumerate(L["x_fe"])]
    for i in range(len(L["x_fe"])):
        f = [1 if (i, d) in L["fixed"] else 0 for d in range(2)]
        if any(f):
            c.append(("fix", [i + 1, *f]))
    c += [("element", ["truss", k + 1, a + 1, b + 1, 2.0, 2]) for k, (a, b) in enumerate(L["trusses"])]
    c += [("timeSeries", ["Path", 1, "-time", *[float(i) for i in range(n + 1)], "-values", 0.0,
                          *L["series"]]),
          ("pattern", ["Plain", 1, 1]), ("load", [L["load"][0] + 1, *L["load"][1]]),
          _grid((0.0, 0.0), 1.0, (5, 2), "linear"), ("mpm", ["mode", "quasiStatic"]),
          ("mpm", ["body", 1, "box", 0.0, 0.0, 4.0, 2.0, "-ppc", 2, "-mat", 1, "-rho", 1.0]),
          ("mpm", ["fix", "xmin", "x"]), ("mpm", ["fix", "ymin", "y"]), ("mpm", ["fix", "ymax", "y"])]
    row = ["seam", "bar", "-nodes", 1]
    if L["dofs"] != (0, 1):
        row += ["-dofs", *[d + 1 for d in L["dofs"]]]
    c.append(("mpm", row + ["-k", L["k"], "-enforce", enforce]))
    return deck(f"carry_{layout.lower()}_{enforce}", "N0", c, _analysis(test=("NormDispIncr", 1e-14, 40)),
                [{"kind": "mpm", "steps": n, "dt": 1.0}],
                probes_step=[(f, "mpm", ["particleData", f]) for f in ("x", "F", "sig", "V")] +
                [("u", "@node_disp", [2, *range(1, len(L["x_fe"]) + 1)]), SEAM_TALLY, SEAM_TIES],
                meta={"est": "seconds, box", "ndm": 2, "layout": layout, "enforce": enforce})


def carry_state(row):
    """One recorded step in the shape of the oracle's step record."""
    t, = parse_ties(row["ties"], 2)
    u = row["u"]
    return {"x": row["x"], "F": row["F"], "sig": row["sig"], "V": row["V"],
            "fe_disp": [u[i:i + 2] for i in range(0, len(u), 2)], "K": t["K"], "ids": t["ids"],
            "N": [n[0] for n in t["N"]], **{f: t[f][:2] for f in ("s", "lam", "g_conv", "t_conv")}}


def carry_eval(rec):
    """N0 (ii): after every step the particles, the FE displacements and the tie's support, slip,
    traction and multiplier against the oracle at rel 1e-12; with `-k auto` (BAR) `state_check`
    also admits the round-off floor of the last four."""
    R = _oracle()
    L = getattr(R, rec["meta"]["layout"])
    exp = R.bar_newton(enforce=rec["meta"]["enforce"], layout=L)
    bad = [] if len(rec["steps"]) == len(exp) else \
        [f"{len(rec['steps'])} of {len(exp)} steps: {rec.get('stopped')}"]
    worst = 0.0
    for k, (row, e) in enumerate(zip(rec["steps"], exp), start=1):
        g = carry_state(row)
        if g["ids"] != [a["latticeId"] for a in e["tie_support"]]:
            bad.append(f"step {k}: support {g['ids']}")
            continue
        for f, a, b in (("K", [g["K"]], [e["K"]]), ("N", g["N"], [t["N"] for t in e["tie_support"]])):
            if max(abs(x - y) for x, y in zip(a, b)) > 1e-12 * max(abs(y) for y in b):
                bad.append(f"step {k}: {f} {a} against {b}")
        bad += [f"step {k}: {f} off by {err:.3e} (allowed {ok:.3e})"
                for f, err, ok in R.state_check(g, e, e["K"], auto=L["k"] == "auto")]
        worst = max(worst, R.state_error(g, e)[0])
    return {"worst_rel": worst, "bad": bad, "gate": not bad and "stopped" not in rec}


CARRY3D = {"k": 1.0e3, "load": (30.0, 12.0, -9.0), "series": (1.0, 1.7, 2.6, 2.0)}


def carry_3d(enforce="penalty"):
    """A 6-DOF beam in a 3D block, tied at three nodes by a soft K and pushed by its top node, which
    starts 0.06 from a cell face and crosses it. There is no 3D oracle of the coupled step, so
    the carried state is checked by its own rules (`carry_3d_eval`)."""
    ndm, h, D = 3, 1.0, 0.5
    A, I = math.pi * D * D / 4, math.pi * D ** 4 / 64
    c = [("wipe", []), ("model", ["basic", "-ndm", 3, "-ndf", 3]),
         ("nDMaterial", ["ElasticIsotropic", 1, 1000.0, 0.2, 1.0]),
         ("model", ["basic", "-ndm", 3, "-ndf", 6]), ("geomTransf", ["Linear", 1, 1.0, 0.0, 0.0])]
    c += [("node", [i + 1, 1.94, 1.45, z]) for i, z in enumerate((0.4, 1.1, 1.8))]
    c += [("element", ["ElasticTimoshenkoBeam", i, i, i + 1, 1.0e5, 4.0e4, A, 2 * I, I, I, 0.9 * A,
                       0.9 * A, 1]) for i in (1, 2)]
    n = len(CARRY3D["series"])
    c += [("fix", [3, 0, 0, 0, 0, 0, 1]),
          ("timeSeries", ["Path", 1, "-time", *[float(i) for i in range(n + 1)], "-values", 0.0,
                          *CARRY3D["series"]]),
          ("pattern", ["Plain", 1, 1]), ("load", [3, *CARRY3D["load"], 0.0, 0.0, 0.0]),
          _grid((0.0,) * ndm, h, (4, 4, 4), "linear"), ("mpm", ["mode", "quasiStatic"]),
          ("mpm", ["body", 1, "box", 0.0, 0.0, 0.0, 3.0, 3.0, 2.0, "-ppc", 2, "-mat", 1, "-rho", 1.0]),
          ("mpm", ["fix", "zmin", "xyz"]),
          ("mpm", ["seam", "pile", "-nodes", 1, 2, 3, "-k", CARRY3D["k"], "-enforce", enforce])]
    return deck(f"carry_3d_{enforce}", "N0", c, _analysis(test=("NormDispIncr", 1e-13, 40)),
                [{"kind": "mpm", "steps": n, "dt": 1.0}],
                probes_step=[SEAM_TALLY, SEAM_TIES, ("gap", "@tie_motion", [3]),
                             ("u", "@node_disp", [3, 1, 2, 3])],
                probes_end=[("check", "mpm", ["debug", "seamCheck", 1e-3])],
                meta={"est": "seconds, box", "ndm": 3, "enforce": enforce})


def carry_3d_eval(rec):
    """Sections 2.4-2.8 step by step, on numbers the tie does not supply where there are any: the
    step's gap from `nodeDisp` of both sides, s and lambda as running sums, t = K(s + g) + lambda,
    the ties' sum against the applied load; then the carried-state P and K of `seamCheck`."""
    R = _oracle()
    bad, K, al = [], CARRY3D["k"], rec["meta"]["enforce"] == "al"
    if "stopped" in rec or len(rec["steps"]) != len(CARRY3D["series"]):
        return {"bad": [rec.get("stopped", "steps missing")], "gate": False}
    s, lam, u0, ids, moves = {}, {}, [0.0] * 9, {}, 0

    def near(what, a, b):
        e = max(abs(x - y) for x, y in zip(a, b))
        if not e <= 1e-12 * max(abs(y) for y in b):
            bad.append(f"step {k}: {what} off by {e:.3e}")

    for k, (row, f) in enumerate(zip(rec["steps"], CARRY3D["series"]), start=1):
        u, tot = row["u"], [0.0] * 3
        for i, t in enumerate(parse_ties(row["ties"], 3)):
            n = t["fe"]
            moves += n in ids and ids[n] != t["ids"]
            ids[n] = t["ids"]
            g = [u[3 * i + d] - u0[3 * i + d] - row["gap"][3 * i + d] for d in range(3)]
            near(f"node {n} gap", t["g_conv"], g)
            s[n] = [a + b for a, b in zip(s.get(n, [0.0] * 3), t["g_conv"])]
            near(f"node {n} s", t["s"], s[n])
            old = lam.get(n, [0.0] * 3)
            near(f"node {n} t", t["t_conv"], [K * a + b for a, b in zip(s[n], old)])
            lam[n] = [K * a + b for a, b in zip(s[n], old)] if al else [0.0] * 3
            near(f"node {n} lambda", t["lam"], lam[n])
            tot = [a + b for a, b in zip(tot, t["t_conv"])]
        near("sum of tie forces against the load", tot, [f * p for p in CARRY3D["load"]])
        u0 = u
    if moves < 1:
        bad.append("no tied node changed its support")
    for t in R.expected_from_seamcheck(rec["end"]["check"], 3, 1e-3):
        n = t["fe"] if "fe" in t else t["feTag"]
        if not (t["relP"] <= 1e-12 and t["relK"] <= 1e-12 and t["zeros_exact"]):
            bad.append(f"seamCheck node {n}: P {t['relP']:.1e}, K {t['relK']:.1e}, zeros {t['zeros_exact']}")
        if max(abs(a - b) for a, b in zip(t["s"], s[n])) > 1e-12 * max(map(abs, s[n])) or \
                max(abs(a - b) for a, b in zip(t["lam"], lam[n])) > 1e-12 * max(max(map(abs, lam[n])), 1e-300):
            bad.append(f"seamCheck node {n}: the record does not carry s and lambda")
    return {"support_changes": moves, "bad": bad, "gate": not bad}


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
    "n7_2d": (n7_2d, {"basis": ["linear", "gimp", "bspline2", "bspline3"]}),
    "n7_3d": (n7_3d, {"basis": ["linear", "bspline2"]}),
    "n8_seam": (n8_seam, {"r": [2, 3], "born": ["start", "stage2"], "ele": ["quad", "SSPquad"]}),
    "n10_fe": (n10_fe, {"ele": ["quad", "SSPquad"]}),
    "n13_seam": (n13_seam, {"born": ["after", "control", "start"]}),
    "n13_small": (n13_small, {"born": ["after", "control"]}),
    "carry": (carry, {"layout": ["BAR", "CROSSING"], "enforce": ["penalty", "al"]}),
    "carry_3d": (carry_3d, {"enforce": ["penalty", "al"]}),
}


def _as_list(v):
    if isinstance(v, (list, tuple)):
        return [float(x) for x in v]
    return [float(v)]


def _face_reaction(ops, axis, x0):
    """[sum R (ndm), node count] over the live grid nodes on the plane x[axis] = x0."""
    ops.reactions()
    tot, n = None, 0
    for t in _as_list(ops.mpm("info", "gridNodeTags")):
        if abs(_as_list(ops.nodeCoord(int(t)))[int(axis)] - x0) < 1e-9:
            r = _as_list(ops.nodeReaction(int(t)))
            tot = r if tot is None else [a + b for a, b in zip(tot, r)]
            n += 1
    return (tot or [0.0, 0.0, 0.0]) + [float(n)]


def _node_reaction_sum(ops, *tags):
    ops.reactions()
    return [sum(v) for v in zip(*[_as_list(ops.nodeReaction(int(t))) for t in tags])]


def _tie_motion(ops, ndm):
    """Per tie, sum_a N_a u_a of the accepted step, u_a read back from the grid nodes themselves
    (their displacement restarts at zero every step, so it is the step's increment)."""
    out = []
    for t in parse_ties(_as_list(ops.mpm("debug", "seam", "ties")), ndm):
        u = [_as_list(ops.nodeDisp(g)) for g in t["tags"]]
        out += [sum(N[d] * v[d] for N, v in zip(t["N"], u)) for d in range(ndm)]
    return out


def _node_disp(ops, ndm, *tags):
    return [v for t in tags for v in _as_list(ops.nodeDisp(int(t)))[:int(ndm)]]


PROBES = {"@face_reaction": _face_reaction, "@node_reaction_sum": _node_reaction_sum,
          "@node_disp": _node_disp, "@tie_motion": _tie_motion}


def _call(ops, name, args):
    if name in PROBES:
        return PROBES[name](ops, *args)
    return getattr(ops, name)(*args)


def _roundtrip(ops, d, path, tag):
    """Save, wipe and restore through a File database, then the analysis again (N10)."""
    ops.database("File", path)
    ops.save(tag)
    ops.wipe()
    m = next(a for n, a in d["model"] if n == "model")
    ops.model(*m)
    ops.database("File", path)
    ops.restore(tag)
    for name, args in d["analysis"]:
        _call(ops, name, args)


def _heard(do, *args):
    """do(*args) with the engine's messages passed on; a failure raises with the engine's reason,
    because its Python exception says no more than "See stderr output"."""
    import ladruno_mpm_harness as H1
    exc = None
    with H1._StderrCapture() as cap:
        try:
            do(*args)
        except Exception as e:                  # raised again below, with the reason
            exc = e
    sys.stderr.write(cap.text)
    if exc is not None:
        last = {k: ln.strip() for ln in cap.text.splitlines() for k in ("ERROR", "current Norm") if k in ln}
        why = [w for w in (str(exc), *last.values()) if w and w != "See stderr output"]
        raise RuntimeError("; ".join(why) or repr(exc)) from exc


def _advance(ops, st, transient, frac=1.0):
    """One step of a stage, or the fraction `frac` of it. Raises on a refused or failed step."""
    if st.get("dc"):              # DisplacementControl is never cut by the driver: re-issue it
        q = st["dc"]
        ops.integrator("DisplacementControl", q["node"], q["dof"], q["ds"] * frac)
    if st["kind"] == "mpm":
        ops.mpm("analyze", 1, st["dt"] if st.get("dc") else st["dt"] * frac)
        return
    ok = ops.analyze(1, st["dt"] * frac) if transient else ops.analyze(1)
    if ok != 0:
        raise RuntimeError(f"analyze returned {ok}")


def _ladder_step(ops, st, transient, count, state):
    """One recorded step on the K6 ladder of tests/ladruno_mpm_antilocking_harness.py: each try sets
    the algorithm and the test, all tries failing halves the step, an accepted part doubles it back,
    and the case's floor stops the run."""
    lad, left = st["ladder"], 1.0
    while left > 1e-9:
        f = min(state["f"], left)
        for i, (alg, tol, it) in enumerate(lad["tries"]):
            ops.algorithm(alg)
            ops.test("NormUnbalance", tol, it)
            try:
                _advance(ops, st, transient, f)
                break
            except Exception:                   # a failed try: the last accepted state stands
                count["failed_attempts"] += 1
        else:
            state["f"] = f / 2.0
            count["halvings"] += 1
            if state["f"] * st["dt"] < lad["h_min"]:
                raise RuntimeError("the ladder reached its floor")
            continue
        count["relaxed_steps"] += i + 1 >= lad["relaxed"]
        left -= f
        state["f"] = min(2.0 * f, 1.0)


def run_python(d, ops=None, restart_at=None, workdir=None, wall_cap=None, log=None):
    """Execute a deck through `opensees` (or a given ops); return the record. `restart_at`: after
    that many recorded steps the model goes through a database round trip (N10). `wall_cap`
    (seconds) stops at a step boundary and says so in the record."""
    if ops is None:
        import opensees as ops                     # noqa: F811 (the fork's module)
    rec = {"name": d["name"], "gate": d["gate"], "meta": d["meta"], "steps": [], "end": {},
           "system": next(a[0] for n, a in d["analysis"] if n == "system"),
           "threads": os.environ.get("MKL_NUM_THREADS", "default")}
    try:
        rec["build"] = build_id(ops)
    except Exception:                               # a non-fork build: recorded, not fatal
        rec["build"] = None
    t0 = told = time.time()
    transient = "Transient" in str(d["analysis"])
    for name, args in d["model"]:
        _call(ops, name, args)
    for name, args in d["analysis"]:
        _call(ops, name, args)
    if d["probes_start"]:
        rec["start"] = {lab: _as_list(_call(ops, cmd, args)) for lab, cmd, args in d["probes_start"]}
    count = {"failed_attempts": 0, "relaxed_steps": 0, "halvings": 0}
    if any(st.get("ladder") for st in d["stages"]):
        rec.update(count)
    try:
        for st in d["stages"]:
            for name, args in st.get("pre", []):
                _heard(_call, ops, name, args)
            if st.get("snapshot_before"):
                rec["snapshot_before"] = {"sig": _as_list(ops.mpm("particleData", "sig"))}
            prev, state = None, {"f": 1.0}
            for _ in range(st["steps"]):
                if st.get("ladder"):
                    _heard(_ladder_step, ops, st, transient, count, state)
                    rec.update(count)
                else:
                    _heard(_advance, ops, st, transient)
                row = {lab: _as_list(_call(ops, cmd, args)) for lab, cmd, args in d["probes_step"]}
                rec["steps"].append(row)
                n = len(rec["steps"])
                if log and time.time() - told > 30.0:
                    told = time.time()
                    log(f"{d['name']}: step {n}, {told - t0:.0f} s")
                if restart_at == n:
                    _roundtrip(ops, d, os.path.join(workdir, "seamdb"), n)
                    rec["restart_at"] = n
                if wall_cap and time.time() - t0 > wall_cap:
                    raise RuntimeError(f"wall cap {wall_cap:g} s")
                if st.get("hold") and "sig" in row:
                    if prev is not None:
                        dmax = max(abs(a - b) for a, b in zip(row["sig"], prev))
                        if dmax <= st["hold"]["tol"] * max(abs(v) for v in row["sig"]):
                            break
                    prev = row["sig"]
    except Exception as exc:                        # a refusal or a failed step is a record
        rec["stopped"] = str(exc) or repr(exc)
    for lab, cmd, args in d["probes_end"]:
        try:
            rec["end"][lab] = _as_list(_call(ops, cmd, args))
        except Exception:                           # a run that stopped may have no end state
            if "stopped" not in rec:
                raise
    rec["wall_s"] = time.time() - t0
    return rec


def run_one_thread(name, kw, restart_at=None, workdir=".", wall_cap=None):
    """run_python on `build(name, **kw)` in a process of its own with one solver thread (N10, plan 0c).
    MKL and OpenMP read their thread count when they start, so a process that has the engine loaded
    cannot change it; the engine is the caller's."""
    from _testbed.subprocess_run import pinned_child
    out = os.path.join(os.path.abspath(workdir), "one_thread.json")
    if os.path.exists(out):
        os.remove(out)
    script = ("import json, mpm_seam_decks as D\n"
              f"rec = D.run_python(D.build({name!r}, **{kw!r}), restart_at={restart_at!r}, "
              f"workdir={os.path.dirname(out)!r}, wall_cap={wall_cap!r})\n"
              f"json.dump(rec, open({out!r}, 'w', encoding='utf-8'))\n")
    one = {k: "1" for k in ("MKL_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS")}
    argv, env = pinned_child(["-c", script], {**os.environ, **one, "LADRUNO_SEAM_SYSTEM": seam_system()})
    p = subprocess.run(argv, env=env, stdin=subprocess.DEVNULL, capture_output=True, text=True,
                       encoding="utf-8", errors="replace", timeout=(wall_cap or 3600) + 120)
    if p.returncode != 0 or not os.path.exists(out):
        raise RuntimeError(f"{name}: the one-thread run failed (exit {p.returncode}): {p.stderr[-3000:]}")
    with open(out, encoding="utf-8") as fh:
        rec = json.load(fh)
    os.remove(out)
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


TCL_PROBES = """proc @face_reaction {axis x0} {
  reactions
  set tot {0.0 0.0 0.0}
  foreach t [mpm info gridNodeTags] {
    if {abs([lindex [nodeCoord [expr {int($t)}]] $axis] - $x0) < 1e-9} {
      set k 0
      foreach r [nodeReaction [expr {int($t)}]] { lset tot $k [expr {[lindex $tot $k] + $r}]; incr k }
    }
  }
  return $tot
}
proc @node_reaction_sum {args} {
  reactions
  set tot {0.0 0.0 0.0 0.0 0.0 0.0}
  foreach t $args {
    set k 0
    foreach r [nodeReaction $t] { lset tot $k [expr {[lindex $tot $k] + $r}]; incr k }
  }
  return $tot
}
proc @node_disp {ndm args} {
  set out {}
  foreach t $args { foreach v [lrange [nodeDisp $t] 0 [expr {$ndm - 1}]] { lappend out $v } }
  return $out
}
"""


def tcl_deck(d):
    """The deck for OpenSees.exe; probes print `P <label> <values>` lines. A hold stage runs its
    full step count (the Python runner stops it early on stationarity)."""
    used = [q[1] for q in d["probes_step"] + d["probes_end"] + d["probes_start"]]
    if any(st.get("ladder") for st in d["stages"]) or "@tie_motion" in used:
        raise ValueError(f"{d['name']} runs in Python only")
    L = ([TCL_PROBES] if any(u in PROBES for u in used) else [])
    L += _tcl_block(d["model"] + d["analysis"])
    for lab, cmd, args in d["probes_start"]:
        L.append(f'puts "S {lab} [{cmd} {" ".join(_tcl_arg(a) for a in args)}]"')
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
                  "n5b_seam": "N5b'", "n5b_fe": "N5b'", "n7_2d": "N7", "n7_3d": "N7", "n8_seam": "N8",
                  "n10_fe": "N10", "n13_seam": "N13", "n13_small": "N13", "carry": "N0", "carry_3d": "N0"}


def _estimate(name, kw):
    if name in ("n5b_seam", "n5b_fe") and kw.get("h", 1) < 0.4:
        return {"n5b_seam": "15-40 min, 3-6 GB, esmeralda", "n5b_fe": "< 2 min, box"}[name]
    return build(name, **kw)["meta"]["est"]


# =========================================================================== #
#  The gates: run what is missing, evaluate, print the verdict                #
# =========================================================================== #

def seam_known(ops):
    """False only when this build says it does not know `mpm seam`. Any other answer counts as
    known, so a broken command fails the tests instead of skipping them. Wipes the model."""
    import ladruno_mpm_harness as H1
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.mpm("grid", HOST, "-origin", 0.0, 0.0, "-h", 1.0, "-cells", 2, 2)   # else every build says "no grid"
    with H1._StderrCapture() as cap:
        try:
            ops.mpm("seam", "probe", "-remove")
        except Exception:                       # refused by every build: only the message matters
            pass
    ops.wipe()
    return "unknown sub-command 'seam'" not in cap.text


def build_id(ops):
    """The commit and the mutation: a mutant is built from the same commit as the clean build."""
    return f"{ops.ladrunoBuild()} {ops.ladrunoMutation()}"


class Runs:
    """Records in `outdir`, one JSON per run, keyed by the deck name. A record of another build, or of
    the deck before an amendment, is never reused. One that carries no deck digest (written before
    the digest was) is reused unless its run stopped."""

    def __init__(self, outdir, ops=None, rerun=False, wall_cap=None):
        self.dir, self.ops, self.rerun, self.cap = outdir, ops, rerun, wall_cap
        os.makedirs(outdir, exist_ok=True)
        self._build = None

    def build(self):
        if self._build is None:
            if self.ops is None:
                import opensees                  # the fork's module, on PYTHONPATH
                self.ops = opensees
            self._build = build_id(self.ops)
        return self._build

    def cached(self, key, make, digest=None):
        path = os.path.join(self.dir, key + ".json")
        if not self.rerun and os.path.exists(path):
            with open(path, encoding="utf-8") as fh:
                rec = json.load(fh)
            same = rec["deck"] == digest if "deck" in rec else "stopped" not in rec
            if same and rec.get("build") == self.build():
                return rec
        self.build()
        print(f"  running {key} ...", file=sys.stderr, flush=True)
        rec = {**make(), "deck": digest}
        with open(path, "w", encoding="utf-8") as fh:
            json.dump(rec, fh)
        return rec

    def run(self, name, restart_at=None, one_thread=False, **kw):
        d = build(name, **kw)
        text = json.dumps({k: v for k, v in d.items() if k != "meta"}) + ("one thread" if one_thread else "")
        key = d["name"] + (f"_restart{restart_at}" if restart_at else "")
        if one_thread:
            def make():
                return run_one_thread(name, kw, restart_at, self.dir, self.cap)
        else:
            def make():
                return run_python(d, self.ops, restart_at=restart_at, workdir=self.dir, wall_cap=self.cap,
                                  log=lambda m: print("  " + m, file=sys.stderr, flush=True))
        return self.cached(key, make, hashlib.sha256(text.encode()).hexdigest())

    def every_seam_record(self):
        """A run with no accepted step is listed too: N6 has nothing on it, and must say so."""
        for f in sorted(os.listdir(self.dir)):
            if f.endswith(".json") and not f.startswith("verdict_"):
                with open(os.path.join(self.dir, f), encoding="utf-8") as fh:
                    rec = json.load(fh)
                if rec.get("build") == self.build() and "ndm" in rec["meta"]:     # no FE reference has one
                    yield f[:-5], rec


def gate_n2(R, a):
    out = {f"{b} {m}": n2_eval(R.run("n2_seam", basis=b, mesh=m)) for b in ("linear", "bspline2")
           for m in ("matching", "offset")}
    rep = {"linear nonnested (reported)": n2_eval(R.run("n2_seam", mesh="nonnested")),
           "linear penalty (reported)": n2_eval(R.run("n2_seam", enforce="penalty"))}
    return {**out, **{k: {**v, "gate": "reported"} for k, v in rep.items()}}


def gate_n3(R, a):
    out = {"frequency": n3_period(R.run("n3_freq_seam")),
           "frequency, all FE (reported)": {**n3_period(R.run("n3_fe_freq")), "gate": "reported"}}
    for b in ("bspline2", "linear", "gimp"):
        e = n3_pulse_eval({h: R.run("n3_pulse_seam", h=h, basis=b) for h in (1.0, 0.5, 0.25)})
        out[f"pulse {b}" + ("" if b == "bspline2" else " (reported)")] = \
            e if b == "bspline2" else {**e, "gate": "reported"}
    return out


def gate_n4(R, a):
    return {"settlement": n4_eval({h: R.run("n4_seam", h=h) for h in a.h or (0.5, 0.25, 0.125)},
                                  {h: R.run("n4_fe", h_fe=h) for h in (0.125, 0.0625, 0.03125, 0.015625)})}


def gate_n5a(R, a):
    out = {}
    fe = {h: R.run("n5a_fe", h_fe=h) for h in (1.0, 0.5, 0.25, 0.125, 0.0625)}
    ref = n5_eval(fe[0.25], fe[0.0625], 0.05, 0.10)
    out["FE at 0.25 against FE at 0.0625 (risk R6)"] = {**ref, "gate": "reported"}
    for h in a.h or (1.0, 0.5, 0.25):
        e = n5_eval(R.run("n5a_seam", h=h), fe[0.0625], 0.05, 0.10)
        out[f"h = {h:g}"] = e if h == 0.25 else {**e, "gate": "reported"}
    if 0.25 not in (a.h or (0.25,)):
        out["h = 0.25"] = {"gate": None}
    return out


def _gate_n5bc(R, a, head):
    out = {}
    for h in (1.0, 0.5, 1 / 3):
        key = f"h = {h:.4g}"
        name = build_name_n5(h, head)
        have = os.path.exists(os.path.join(R.dir, name + ".json"))
        if a.h and not any(abs(h - x) < 1e-6 for x in a.h) and not have:
            out[key] = {"gate": None}
            continue
        out[key] = n5_eval(R.run("n5b_seam", h=h, head=head), R.run("n5b_fe", h=h, head=head),
                           0.10, 0.15, head_moment=head == "fixed")
    return out


def build_name_n5(h, head):
    return f"n5{'b' if head == 'free' else 'c'}_seam_h{h:.4g}"


def gate_n6(R, a):
    out = {}
    for h in a.h or (0.5, 0.25, 0.125):
        out[f"clause 2, N4-G h = {h:g}"] = n6_clause2(R.run("n4_seam", h=h, variant="G"))
    for name, rec in R.every_seam_record():
        e = n6_clause1(rec)
        n = len(e["degenerate"])
        e["degenerate"] = e["degenerate"][:2] + [f"... {n} in all"] if n > 2 else e["degenerate"]
        if e["gate"] is None and rec["steps"] and rec["gate"] in ("N7", "N13"):
            e["gate"] = "reported"                # no net force by design: listed, not judged
        out[f"clause 1, {name}"] = e
    return out


def gate_n7(R, a):
    out = {f"2D {b}": n7_eval(R.run("n7_2d", basis=b)) for b in ("linear", "gimp", "bspline2", "bspline3")}
    out.update({f"3D {b}": n7_eval(R.run("n7_3d", basis=b)) for b in ("linear", "bspline2")})
    return out


def gate_n8(R, a):
    out = {}
    for r in a.r or (2,):
        ref = R.cached(f"n8_gridvel_r{r}", lambda r=r: n8_reference(r, R.ops),
                       "system " + os.environ.get("LADRUNO_MPM_SYSTEM", "UmfPack"))
        e = n8_eval(R.run("n8_seam", r=r), ref)
        out[f"r{r}" + ("" if r == 2 else " (reported)")] = e if r == 2 else {**e, "gate": "reported"}
    return out


@needs_every_run
def same_after(full, cut):
    """N10: every number recorded after the round trip, and the end state, bit for bit. The ties
    are compared without their element and grid-node tags, which are labels, not state."""
    def plain(rec):
        def f(lab, v):
            return [[t[q] for q in t if q not in ("ele", "tags")] for t in
                    parse_ties(v, rec["meta"]["ndm"])] if lab == "ties" else v
        return {**rec, "steps": [{q: f(q, v) for q, v in row.items()} for row in rec["steps"]],
                "end": {q: f(q, v) for q, v in rec["end"].items()}}
    k, full, cut = cut["restart_at"], plain(full), plain(cut)
    bad = [(i + 1, lab) for i in range(k, len(full["steps"]))
           for lab in full["steps"][i] if i >= len(cut["steps"])
           or cut["steps"][i].get(lab) != full["steps"][i][lab]]
    bad += [("end", lab) for lab in full["end"] if cut["end"].get(lab) != full["end"][lab]]
    ok = len(full["steps"]) > k
    return {"steps_compared": len(full["steps"]) - k, "different": bad[:6], "gate": ok and not bad}


def gate_n10(R, a):
    """One solver thread and SSPquad finite elements (plan 0c)."""
    def row(restart_at, name, **kw):
        full, cut = (R.run(name, k, one_thread=True, **kw) for k in (None, restart_at))
        return {**same_after(full, cut), "system": cut["system"], "threads": cut["threads"]}
    out = {"N4-T, saved at step 30 of 60": row(30, "n4_seam", h=0.5, variant="T")}
    if a.r:                                     # --r 2: N8 as well, two more N8 runs
        out["N8 r2, saved at step 45 of 87"] = row(45, "n8_seam", r=2, ele="SSPquad")
    else:
        out["N8 r2, not run (--r 2 runs it, plan 0e)"] = {"gate": None}
    return out


@needs_every_run
def n13_squeeze(rec):
    """The row present from the start: the largest tie force of the R3F squeeze over W_soil."""
    ties = parse_ties(rec["end"]["ties"], rec["meta"]["ndm"])
    return {"max_tie_over_W": max(_norm(t["t_conv"]) for t in ties) / rec["meta"]["W_soil"]}


def gate_n13(R, a):
    ctl = R.run("n13_seam", born="control")
    return {"born after": n13_eval(R.run("n13_seam", born="after"), ctl),
            "present from the start (reported)": {**n13_squeeze(R.run("n13_seam", born="start")),
                                                  "gate": "reported"}}


GATES = {"N2": gate_n2, "N3": gate_n3, "N4": gate_n4, "N5a": gate_n5a,
         "N5b": lambda R, a: _gate_n5bc(R, a, "free"), "N5c": lambda R, a: _gate_n5bc(R, a, "fixed"),
         "N6": gate_n6, "N7": gate_n7, "N8": gate_n8, "N10": gate_n10, "N13": gate_n13}


def run_gate(gate, outdir, ops=None, h=None, r=None, rerun=False, wall_cap=None):
    """(verdict, table): verdict True / False / None (a rung is missing or a row is ill-posed)."""
    R = Runs(outdir, ops, rerun, wall_cap)
    table = GATES[gate](R, argparse.Namespace(h=h, r=r))
    v = [row["gate"] for row in table.values() if row["gate"] != "reported"]
    verdict = False if any(x is False for x in v) else None if any(x is None for x in v) or not v else True
    with open(os.path.join(outdir, f"verdict_{gate}.json"), "w", encoding="utf-8") as fh:
        json.dump({"gate": gate, "build": R.build(), "verdict": verdict, "table": table}, fh, indent=1)
    return verdict, table


def _show(gate, verdict, table):
    word = {True: "pass", False: "MISS", None: "incomplete", "reported": "reported"}
    for key, row in table.items():
        nums = ", ".join(f"{k} {v:.4g}" if isinstance(v, float) else f"{k} {v}"
                         for k, v in row.items() if k != "gate")
        print(f"{gate} | {key} | {word[row['gate']]} | {nums}")
    print(f"{gate}: {word[verdict]}")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("cmd", choices=["list", "run", "tcl", "gate"])
    ap.add_argument("deck", nargs="?", help="a deck of `list`, or a gate: " + " ".join(GATES))
    ap.add_argument("--out", default=None)
    ap.add_argument("--outdir", default="seam_gates")
    ap.add_argument("--rerun", action="store_true", help="gate: ignore the records in --outdir")
    ap.add_argument("--wall-cap", type=float, default=None, help="seconds per run")
    ap.add_argument("--h", type=float, action="append", help="gate: repeat to pick rungs")
    ap.add_argument("--r", type=int, action="append")
    ap.add_argument("--h_fe", type=float)
    ap.add_argument("--head")
    ap.add_argument("--basis")
    ap.add_argument("--mesh")
    ap.add_argument("--enforce")
    ap.add_argument("--variant")
    ap.add_argument("--born")
    ap.add_argument("--ele")
    a = ap.parse_args(argv)
    if a.cmd == "list":
        _list()
        return 0
    if a.cmd == "gate":
        import opensees
        if not seam_known(opensees):
            print("this opensees build has no `mpm seam`", file=sys.stderr)
            return 2
        verdict, table = run_gate(a.deck, a.outdir, h=a.h, r=a.r, rerun=a.rerun, wall_cap=a.wall_cap)
        _show(a.deck, verdict, table)
        return {True: 0, False: 1, None: 2}[verdict]
    kw = {k: v for k, v in vars(a).items()
          if k in ("h_fe", "head", "basis", "mesh", "enforce", "variant", "born", "ele") and v is not None}
    kw.update({k: v[0] for k, v in (("h", a.h), ("r", a.r)) if v})
    d = build(a.deck, **kw)
    if a.cmd == "tcl":
        sys.stdout.write(tcl_deck(d))
        return 0
    rec = run_python(d, wall_cap=a.wall_cap)
    text = json.dumps(rec)
    if a.out:
        with open(a.out, "w", encoding="utf-8") as fh:
            fh.write(text)
    else:
        print(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
