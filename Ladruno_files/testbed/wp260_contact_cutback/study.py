"""WP-260 measure-first study (#1225): wall time lost to rejected steps in implicit
LadrunoContact runs, and whether each rejected step starts with penetration.

Script-only instrumentation, no C++ change. Two passes per run:

1. TIMED pass. A standard driver-script cutback loop: analyze(1) at the current
   increment; on failure halve it and retry; after 2 straight successes double it
   back (capped at the nominal increment). Each analyze() call is timed with
   perf_counter, so wall time splits exactly into accepted and rejected attempts.
   Newton iterations come from ops.testIter() after every attempt.

2. FORENSIC pass (not timed, not part of the wall-time numbers). A failed step is
   rolled back by the analysis (Domain::revertToLastCommit), so its iterates are
   gone by the time the script regains control. Newton is deterministic, so the
   script rebuilds the model, replays every attempt before the failure (failed
   ones too, so whatever a failed attempt leaves behind is replayed as well), and
   re-runs the failed increment under `test FixedNumIter k`: the step then
   "converges" after exactly k iterations and commits iterate k, whose contact
   gaps the script reads from node coordinates + displacements. Repeating for
   k = 1..K gives the penetration trajectory of the failed attempt.

   Classification of each rejected attempt (pen_k = max over slaves of max(0, -gap)),
   first match wins (full definitions in classify()). Only iterates up to the
   divergence onset k_div (first norm > 10x the smallest so far) count: penetration
   that shows up after the blow-up has started is a symptom, not the origin.
     CROSS  a slave open at the start of the step is through the surface at some
            iterate (an update crossed the master surface).
     GROW   pen_K > max(2*pen_0, pen_0 + tol_pen) AND pen rises on at least half of
            the iterations before the failure.
     CHAT   the active set changes >= 2 times over the iterates.
     DIVERGE  blows up with none of the above before the onset.
     STALL  no blow-up (stagnating / cycling norm), in contact.
     FREE   no slave in contact at any iterate.
   "Starts with penetration" (the #1225 rule) = CROSS + GROW.
   pen_0 is the committed penetration at the start of the step; tol_pen is a
   model-specific penetration that matters (a fraction of the initial gap or of
   the element size).

Usage (Python 3.12, the fork's opensees.pyd):
    python Ladruno_files/testbed/wp260_contact_cutback/study.py --bin dist/bin \
        --model pound --dt0 1e-3 --out pound_dt1e-3.json
    python Ladruno_files/testbed/wp260_contact_cutback/study.py --bin dist/bin \
        --model footing --dlam0 0.1 --out footing.json

Models (both small, built from existing fork decks, see each builder's docstring):
    pound    ADR-78 P4 pounding columns (Ladruno_files/testbed/contact_p4/pound.tcl,
             np=1 branch) run IMPLICIT (Newmark avg. accel. + Newton), the way the
             ADR-41 D2 test runs its implicit impact.
    footing  a stiff square footing on an undrained J2 soil block, NTS contact with
             friction, vertical then eccentric horizontal load (uplift + sliding),
             LoadControl with increment cutbacks.
"""
import argparse
import json
import math
import os
import sys
import time


def load_ops(bindir):
    bindir = os.path.abspath(bindir)
    sys.path.insert(0, bindir)
    if hasattr(os, "add_dll_directory"):
        os.add_dll_directory(bindir)
    os.environ.setdefault("LADRUNO_OPENSEES_QUIET", "1")
    # one thread: per-attempt CPU time then measures work, not how busy the box is
    for v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ.setdefault(v, "1")
    import opensees as ops  # noqa: E402
    if os.path.normcase(os.path.dirname(os.path.abspath(ops.__file__))) != os.path.normcase(bindir):
        raise ImportError("imported opensees from %s, wanted %s" % (ops.__file__, bindir))
    return ops


# --------------------------------------------------------------------------- models
class Pound:
    """ADR-78 P4 pounding deck, np=1 branch, run implicit.

    Two 1x1xNB stdBrick columns (E=2e7, nu=0), lateral DOFs fixed everywhere; the
    bottom body is fixed at its base (its top face = master), the top body starts
    GAP above it (its bottom nodes = slaves), carries a constant downward nodal
    load PNODE on its top face and falls -> repeated impact / bounce / separation.
    Nodal mass MNODE everywhere. Contact `contact 1 1 2 <kn> -outward 0 0 1`.
    As in the P4 deck the slave nodes sit exactly above the master facet's corner
    nodes; --inset c moves them inside the facet (the top body becomes
    [c, 1-c]^2 in plan) to test that geometry.
    """
    kind = "transient"

    def __init__(self, a):
        self.NB = a.nb
        self.GAP = 5.0e-3
        self.MNODE = 1.0
        self.PNODE = -2500.0 * a.pscale
        self.kn = a.kn
        self.T = a.tend
        self.inc0 = a.dt0
        self.tol = a.tol
        self.maxit = a.maxit
        self.tol_pen = 0.1 * self.GAP
        self.exact = a.exact_tangent
        self.inset = a.inset

    def bnode(self, i, j):
        return 100 + 4 * i + j

    def tnode(self, i, j):
        return 200 + 4 * i + j

    def build(self, ops):
        NB, GAP = self.NB, self.GAP
        XY = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 3)
        ops.nDMaterial("ElasticIsotropic", 1, 2.0e7, 0.0)
        ops.timeSeries("Constant", 1)
        for i in range(NB + 1):
            for j in range(1, 5):
                x, y = XY[j - 1]
                ops.node(self.bnode(i, j), x, y, float(i))
                ops.fix(self.bnode(i, j), 1, 1, 1 if i == 0 else 0)
                ops.mass(self.bnode(i, j), self.MNODE, self.MNODE, self.MNODE)
                c = self.inset   # 0: slaves sit exactly on the master facet's corner nodes
                ops.node(self.tnode(i, j), c + (1 - 2 * c) * x, c + (1 - 2 * c) * y, NB + GAP + i)
                ops.fix(self.tnode(i, j), 1, 1, 0)
                ops.mass(self.tnode(i, j), self.MNODE, self.MNODE, self.MNODE)
        for i in range(NB):
            for base, fn in ((100, self.bnode), (200, self.tnode)):
                ops.element("stdBrick", base + i,
                            fn(i, 1), fn(i, 2), fn(i, 3), fn(i, 4),
                            fn(i + 1, 1), fn(i + 1, 2), fn(i + 1, 3), fn(i + 1, 4), 1)
        ops.contactSurface(1, "-master", 4, *[self.bnode(NB, j) for j in range(1, 5)])
        ops.contactSurface(2, "-slave", *[self.tnode(0, j) for j in range(1, 5)])
        kn = "auto" if self.kn is None else self.kn
        if kn == "auto":
            ops.contact(1, 1, 2, "auto", "-outward", 0.0, 0.0, 1.0)
        else:
            ops.contact(1, 1, 2, float(kn), 0.0, 0.0, "-outward", 0.0, 0.0, 1.0)
        if self.exact:
            ops.contactTangent(1, "exact")
        ops.pattern("Plain", 1, 1)
        for j in range(1, 5):
            ops.load(self.tnode(NB, j), 0.0, 0.0, self.PNODE)
        ops.constraints("LadrunoContact")
        ops.numberer("Plain")
        ops.system("FullGeneral")
        ops.test("NormDispIncr", self.tol, self.maxit, 0)
        ops.algorithm("Newton")
        ops.integrator("Newmark", 0.5, 0.25)
        ops.analysis("Transient")

    def set_test(self, ops, fixed_k=None):
        if fixed_k is None:
            ops.test("NormDispIncr", self.tol, self.maxit, 0)
        else:
            ops.test("FixedNumIter", fixed_k, 0)

    def step(self, ops, h):
        return ops.analyze(1, h)

    def gaps(self, ops):
        NB, GAP = self.NB, self.GAP
        return [GAP + ops.nodeDisp(self.tnode(0, j), 3) - ops.nodeDisp(self.bnode(NB, j), 3)
                for j in range(1, 5)]

    def target(self):
        return self.T


class Footing:
    """Stiff square footing on an undrained (J2) soil block, NTS contact with friction.

    Soil: LX x LX x HZ block of stdBrick, J2Plasticity (E=3e4 kPa, nu=0.3,
    sigY=100 kPa -> su=57.7 kPa, perfectly plastic), base fixed, sides on rollers.
    Footing: B x B x 0.5 m elastic block (E=3e7 kPa) centred on the surface, its
    bottom nodes coincide with soil-surface nodes (flush, zero gap; --offset shifts
    them off those nodes) and are the NTS slaves; the soil-surface facets under and around it are the master.
    Contact `contact 1 1 2 <kn> <kt> <mu> -outward 0 0 1`. Weak springs (k=1)
    hold the footing's top corners so the first iteration is not singular (the
    ADR-41/85 decks do the same with a weak truss).
    Load: pattern 1 vertical V (on the footing top) ramped for lambda in [0,1] and held; then
    pattern 2 a horizontal load H at the footing top (eccentric -> moment, uplift
    of the heel, sliding) ramped lambda in [1, 1+LH]. LoadControl; the increment
    is what the cutback loop halves.
    """
    kind = "static"

    def __init__(self, a):
        self.n = a.nel           # soil elements per side
        self.LX = 4.0
        self.HZ = 2.0
        self.nz = max(2, a.nel // 2)
        self.B = 1.0
        self.V = a.vfrac * 6.17 * 57.7 * self.B * self.B   # fraction of q_ult*B^2
        self.H = a.hfrac * self.V
        self.LH = 1.0
        self.kn = 1.5e6 if a.kn is None else a.kn   # ~100x the soil's nodal axial stiffness
        self.mu = a.mu
        self.inc0 = a.dlam0
        self.tol = a.tol
        self.maxit = a.maxit
        self.tol_pen = 0.02 * (self.LX / self.n)
        self.h = self.LX / self.n
        self.exact = a.exact_tangent
        self.off = a.offset * self.h   # plan shift of the footing, in soil elements

    def snode(self, i, j, k):
        return 1 + i + (self.n + 1) * (j + (self.n + 1) * k)

    def fnode(self, i, j, k):
        return 100000 + i + 10 * j + 100 * k

    def build(self, ops):
        n, nz, h = self.n, self.nz, self.h
        hz = self.HZ / nz
        nb = int(round(self.B / h))
        i0 = (n - nb) // 2
        self.i0, self.nb = i0, nb
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 3)
        E, nu = 3.0e4, 0.3
        K, G = E / (3 * (1 - 2 * nu)), E / (2 * (1 + nu))
        ops.nDMaterial("J2Plasticity", 1, K, G, 100.0, 100.0, 0.0, 0.0)
        ops.nDMaterial("ElasticIsotropic", 2, 3.0e7, 0.2)
        for k in range(nz + 1):
            for j in range(n + 1):
                for i in range(n + 1):
                    t = self.snode(i, j, k)
                    ops.node(t, i * h, j * h, -self.HZ + k * hz)
                    if k == 0:
                        ops.fix(t, 1, 1, 1)
                    else:
                        ops.fix(t, 1 if i in (0, n) else 0, 1 if j in (0, n) else 0, 0)
        e = 1
        for k in range(nz):
            for j in range(n):
                for i in range(n):
                    nd = [self.snode(i, j, k), self.snode(i + 1, j, k), self.snode(i + 1, j + 1, k),
                          self.snode(i, j + 1, k), self.snode(i, j, k + 1), self.snode(i + 1, j, k + 1),
                          self.snode(i + 1, j + 1, k + 1), self.snode(i, j + 1, k + 1)]
                    ops.element("stdBrick", e, *nd, 1)
                    e += 1
        # footing: nb x nb x 1 bricks, bottom flush with the surface
        for k in range(2):
            for j in range(nb + 1):
                for i in range(nb + 1):
                    ops.node(self.fnode(i, j, k), (i0 + i) * h + self.off, (i0 + j) * h + self.off, k * 0.5)
        for j in range(nb):
            for i in range(nb):
                nd = [self.fnode(i, j, 0), self.fnode(i + 1, j, 0), self.fnode(i + 1, j + 1, 0),
                      self.fnode(i, j + 1, 0), self.fnode(i, j, 1), self.fnode(i + 1, j, 1),
                      self.fnode(i + 1, j + 1, 1), self.fnode(i, j + 1, 1)]
                ops.element("stdBrick", 50000 + e, *nd, 2)
                e += 1
        # weak springs on the four top corners
        ops.uniaxialMaterial("Elastic", 9, 1.0)
        for c, (i, j) in enumerate(((0, 0), (nb, 0), (nb, nb), (0, nb))):
            g = 900000 + c
            x, y, z = (i0 + i) * h + self.off, (i0 + j) * h + self.off, 0.5
            ops.node(g, x, y, z)
            ops.fix(g, 1, 1, 1)
            ops.element("zeroLength", 900000 + c, g, self.fnode(i, j, 1),
                        "-mat", 9, 9, 9, "-dir", 1, 2, 3)
        # master facets: the surface under the footing plus a 2-element ring
        lo, hi = max(0, i0 - 2), min(n, i0 + nb + 2)
        facets = []
        for j in range(lo, hi):
            for i in range(lo, hi):
                facets += [self.snode(i, j, nz), self.snode(i + 1, j, nz),
                           self.snode(i + 1, j + 1, nz), self.snode(i, j + 1, nz)]
        ops.contactSurface(1, "-master", 4, *facets)
        self.slaves = [self.fnode(i, j, 0) for j in range(nb + 1) for i in range(nb + 1)]
        ops.contactSurface(2, "-slave", *self.slaves)
        ops.contact(1, 1, 2, float(self.kn), float(self.kn), self.mu, "-outward", 0.0, 0.0, 1.0)
        if self.exact:
            ops.contactTangent(1, "exact")
        top = [self.fnode(i, j, 1) for j in range(nb + 1) for i in range(nb + 1)]
        # V ramps over lambda in [0, 1] and is then HELD (a Linear series would keep
        # growing it and the run would end in a vertical bearing collapse)
        ops.timeSeries("Path", 1, "-time", 0.0, 1.0, 1.0 + self.LH, "-values", 0.0, 1.0, 1.0)
        ops.pattern("Plain", 1, 1)
        for t in top:
            ops.load(t, 0.0, 0.0, -self.V / len(top))
        # pattern 2 starts at lambda = 1 (Path series: 0 until t=1, then t-1)
        ops.timeSeries("Path", 2, "-time", 0.0, 1.0, 1.0 + self.LH, "-values", 0.0, 0.0, 1.0)
        ops.pattern("Plain", 2, 2)
        for t in top:
            ops.load(t, self.H / len(top), 0.0, 0.0)
        ops.constraints("LadrunoContact")
        ops.numberer("RCM")
        ops.system("BandGeneral")   # UmfPack measured ~40x slower on this deck
        ops.test("NormDispIncr", self.tol, self.maxit, 0)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", self.inc0)
        ops.analysis("Static")
        # facet lookup for gaps
        self._nz = nz

    def set_test(self, ops, fixed_k=None):
        if fixed_k is None:
            ops.test("NormDispIncr", self.tol, self.maxit, 0)
        else:
            ops.test("FixedNumIter", fixed_k, 0)

    def step(self, ops, h):
        ops.integrator("LoadControl", h)
        return ops.analyze(1)

    def _surface_z(self, ops, x, y):
        """Deformed soil-surface elevation at plan point (x, y), bilinear on the
        reference grid with the nodes' vertical displacement (lateral surface
        motion is small next to the element size here)."""
        n, h, nz = self.n, self.h, self._nz
        i = min(n - 1, max(0, int(math.floor(x / h))))
        j = min(n - 1, max(0, int(math.floor(y / h))))
        xi = min(1.0, max(0.0, x / h - i))
        eta = min(1.0, max(0.0, y / h - j))
        u = [ops.nodeDisp(self.snode(i, j, nz), 3), ops.nodeDisp(self.snode(i + 1, j, nz), 3),
             ops.nodeDisp(self.snode(i + 1, j + 1, nz), 3), ops.nodeDisp(self.snode(i, j + 1, nz), 3)]
        return ((1 - xi) * (1 - eta) * u[0] + xi * (1 - eta) * u[1]
                + xi * eta * u[2] + (1 - xi) * eta * u[3])

    def gaps(self, ops):
        out = []
        for t in self.slaves:
            X = ops.nodeCoord(t)
            d = ops.nodeDisp(t)
            out.append((X[2] + d[2]) - self._surface_z(ops, X[0] + d[0], X[1] + d[1]))
        return out

    def target(self):
        return 1.0 + self.LH


MODELS = {"pound": Pound, "footing": Footing}


# --------------------------------------------------------------------------- driver
def timed_run(ops, m, inc_min, verbose=False):
    m.build(ops)
    t, inc, ok_streak = 0.0, m.inc0, 0
    T = m.target()
    accepted, rejected, attempts = [], [], []
    wall0 = time.perf_counter()
    while t < T - 1e-12 * max(1.0, T):
        h = min(inc, T - t)
        t0, c0 = time.perf_counter(), time.process_time()
        rc = m.step(ops, h)
        el, cpu = time.perf_counter() - t0, time.process_time() - c0
        it = int(ops.testIter())
        attempts.append({"h": h, "ok": rc == 0})
        if rc == 0:
            g = m.gaps(ops)
            accepted.append({"t": t, "h": h, "iters": it, "wall": el, "cpu": cpu,
                             "pen": max([0.0] + [-x for x in g]), "nact": sum(1 for x in g if x < 0)})
            t += h
            ok_streak += 1
            if ok_streak >= 2 and inc < m.inc0:
                inc = min(m.inc0, 2.0 * inc)
                ok_streak = 0
        else:
            norms = [float(x) for x in ops.testNorm()] if hasattr(ops, "testNorm") else []
            rejected.append({"t": t, "h": h, "iters": it, "wall": el, "cpu": cpu, "rc": int(rc),
                             "index": len(accepted), "attempt": len(attempts) - 1, "norms": norms})
            ok_streak = 0
            inc = 0.5 * h
            if verbose:
                print("  reject t=%.6g h=%.3g iters=%d rc=%d" % (t, h, it, rc), flush=True)
            if inc < inc_min:
                break
    wall = time.perf_counter() - wall0
    finished = t >= T - 1e-12 * max(1.0, T)
    return {"accepted": accepted, "rejected": rejected, "attempts": attempts, "wall_total": wall,
            "t_reached": t, "finished": finished}


def replay_to(ops, m, run, r):
    """Rebuild and re-run EVERY attempt before rejected attempt r, failed ones included
    (each with the normal test), so the state at r's start is the timed run's even if a
    failed attempt leaves something behind. Raises if an attempt's outcome differs."""
    m.build(ops)
    for n, a in enumerate(run["attempts"][:r["attempt"]]):
        if (m.step(ops, a["h"]) == 0) != a["ok"]:
            raise RuntimeError("replay outcome differs at attempt %d" % n)


def accepted_only_replay_ok(ops, m, run, r):
    """Does replaying only the ACCEPTED increments reach r's start and fail r again with
    the same iteration count? False flags path dependence through failed attempts (or
    roundoff sensitivity strong enough to change the outcome)."""
    m.build(ops)
    for a in run["accepted"][:r["index"]]:
        if m.step(ops, a["h"]) != 0:
            return False
    rc = m.step(ops, r["h"])
    return bool(rc != 0 and int(ops.testIter()) == r["iters"])


def probe_ks(K, cap):
    if K <= cap:
        return list(range(1, K + 1))
    ks = sorted(set([1, 2, 3, 4, 5] + [int(round(1 + (K - 1) * i / (cap - 1))) for i in range(cap)]))
    return [k for k in ks if 1 <= k <= K]


def forensics(ops, m, run, max_rejected, kcap, verbose=False):
    out = []
    for r in run["rejected"][:max_rejected]:
        K = max(1, r["iters"])
        # sanity: the replayed attempt must fail again with the same iteration count
        replay_to(ops, m, run, r)
        m.set_test(ops)
        rc_re = m.step(ops, r["h"])
        r["repro"] = bool(rc_re != 0 and int(ops.testIter()) == r["iters"])
        r["accepted_only_repro"] = accepted_only_replay_ok(ops, m, run, r)
        m.set_test(ops)
        replay_to(ops, m, run, r)
        g0 = m.gaps(ops)
        traj = [{"k": 0, "pen": max([0.0] + [-g for g in g0]),
                 "state": [1 if g < 0 else 0 for g in g0], "ncon": ncontacts(ops)}]
        for k in probe_ks(K, kcap):
            m.set_test(ops)
            replay_to(ops, m, run, r)
            m.set_test(ops, fixed_k=k)
            rc = m.step(ops, r["h"])
            if rc != 0:
                traj.append({"k": k, "pen": None, "state": None, "rc": int(rc)})
                continue
            g = m.gaps(ops)
            traj.append({"k": k, "pen": max([0.0] + [-x for x in g]),
                         "state": [1 if x < 0 else 0 for x in g], "ncon": ncontacts(ops)})
        r["traj"] = traj
        r["kdiv"] = divergence_onset(r["norms"])
        r["class"] = classify(traj, m.tol_pen, r["norms"])
        r["overshoot"] = overshoot(traj, r["norms"])
        if verbose:
            pens = ["%.2e" % p["pen"] if p["pen"] is not None else "fail" for p in traj]
            print("  t=%.6g h=%.3g K=%d kdiv=%s %s pen: %s" % (r["t"], r["h"], K, r["kdiv"], r["class"],
                                                     " ".join(pens)), flush=True)
        out.append(r)
    return out


def ncontacts(ops):
    try:
        return int(ops.ladrunoContactInfo()[0])
    except Exception:
        return -1


def divergence_onset(norms):
    """First iteration k (1-based) whose displacement-increment norm exceeds 10x the
    smallest norm seen so far: the start of the blow-up. None if the norms never do
    (a stall)."""
    lo = None
    for k, x in enumerate(norms, start=1):
        if lo is not None and x > 10.0 * lo:
            return k
        lo = x if lo is None else min(lo, x)
    return None


def classify(traj, tol_pen, norms=()):
    """First match wins. Only iterates up to the divergence onset k_div count (all of
    them if the attempt stalls instead of blowing up): penetration that appears after
    the blow-up has started is a symptom, not the origin.
    CROSS    a slave open (gap >= 0) at the start of the step is through the master
             surface at an iterate <= k_div: an update crossed the surface, the case a
             CCD step-length cap acts on.
    GROW     penetration exceeds max(2*pen_0, pen_0 + tol_pen) at an iterate <= k_div.
    CHAT     the active set (gap sign of any slave) changes >= 2 times before k_div.
    DIVERGE  blows up with none of the above before the onset.
    STALL    no blow-up (the norm stagnates or cycles), in contact.
    FREE     no slave in contact at any iterate (contact not involved)."""
    kdiv = divergence_onset(norms)
    good = [p for p in traj if p["pen"] is not None and (kdiv is None or p["k"] <= kdiv)]
    if not good:
        return "DIVERGE" if kdiv is not None else "STALL"
    s0, p0 = good[0]["state"], good[0]["pen"]
    for p in good[1:]:
        if any(a == 0 and b == 1 for a, b in zip(s0, p["state"])):
            return "CROSS"
    if any(p["pen"] > max(2.0 * p0, p0 + tol_pen) for p in good[1:]):
        return "GROW"
    flips = 0
    for sl in range(len(s0)):
        flips = max(flips, sum(1 for a, b in zip(good, good[1:]) if a["state"][sl] != b["state"][sl]))
    if flips >= 2:
        return "CHAT"
    if not any(any(p["state"]) for p in traj if p["state"]):
        return "FREE"
    return "DIVERGE" if kdiv is not None else "STALL"


def overshoot(traj, norms=()):
    """max penetration over the iterates before the onset / the larger of the start and
    end-of-window penetration: > 1 means an iterate went deeper than either end."""
    kdiv = divergence_onset(norms)
    good = [p["pen"] for p in traj if p["pen"] is not None and (kdiv is None or p["k"] <= kdiv)]
    if len(good) < 2:
        return None
    ref = max(good[0], good[-1], 1e-30)
    return max(good) / ref


def summarize(run, rej):
    acc = run["accepted"]
    w_rej = sum(r["wall"] for r in run["rejected"])
    w_acc = sum(a["wall"] for a in acc)
    c_rej = sum(r["cpu"] for r in run["rejected"])
    c_acc = sum(a["cpu"] for a in acc)
    i_rej = sum(r["iters"] for r in run["rejected"])
    i_acc = sum(a["iters"] for a in acc)
    cls, cls_cpu, cls_wall = {}, {}, {}
    for r in rej:
        cls[r["class"]] = cls.get(r["class"], 0) + 1
        cls_cpu[r["class"]] = cls_cpu.get(r["class"], 0.0) + r["cpu"]
        cls_wall[r["class"]] = cls_wall.get(r["class"], 0.0) + r["wall"]
    its = [a["iters"] for a in acc]
    return {
        "finished": run["finished"], "t_reached": run["t_reached"],
        "wall_total_s": run["wall_total"], "wall_analyze_s": w_acc + w_rej,
        "wall_rejected_s": w_rej,
        "rejected_frac_of_analyze": (w_rej / (w_acc + w_rej)) if (w_acc + w_rej) > 0 else 0.0,
        "cpu_analyze_s": c_acc + c_rej, "cpu_rejected_s": c_rej,
        "rejected_cpu_frac": (c_rej / (c_acc + c_rej)) if (c_acc + c_rej) > 0 else 0.0,
        "rejected_iter_frac": (i_rej / (i_acc + i_rej)) if (i_acc + i_rej) > 0 else 0.0,
        "n_accepted": len(acc), "n_rejected": len(run["rejected"]),
        "newton_iters_accepted_mean": (sum(its) / len(its)) if its else 0.0,
        "newton_iters_accepted_max": max(its) if its else 0,
        "newton_iters_rejected_total": sum(r["iters"] for r in run["rejected"]),
        "newton_iters_accepted_total": sum(its),
        "max_pen_accepted": max([a["pen"] for a in acc] + [0.0]),
        "steps_in_contact": sum(1 for a in acc if a["nact"] > 0),
        "classified": len(rej), "class_counts": cls,
        "class_cpu_s": cls_cpu, "class_wall_s": cls_wall,
        "replay_reproduced": sum(1 for r in rej if r.get("repro")),
        "accepted_only_replay_reproduced": sum(1 for r in rej if r.get("accepted_only_repro")),
    }


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--bin", required=True)
    p.add_argument("--model", choices=sorted(MODELS), required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--kn", type=float, default=None, help="penalty kn (default: auto)")
    p.add_argument("--tol", type=float, default=1e-8)
    p.add_argument("--maxit", type=int, default=25)
    p.add_argument("--inc-min", type=float, default=None)
    p.add_argument("--max-rejected", type=int, default=60, help="forensic cap")
    p.add_argument("--kcap", type=int, default=12, help="max probes per rejected step")
    p.add_argument("--no-forensics", action="store_true")
    p.add_argument("-v", action="store_true")
    p.add_argument("--exact-tangent", action="store_true",
                   help="contactTangent 1 exact (consistent NTS normal) instead of the default")
    # pound
    p.add_argument("--nb", type=int, default=4)
    p.add_argument("--dt0", type=float, default=1e-3)
    p.add_argument("--tend", type=float, default=0.06)
    p.add_argument("--pscale", type=float, default=1.0, help="scale the falling body's load")
    p.add_argument("--inset", type=float, default=0.0,
                   help="shrink the top body's plan by this much per side, so its slave nodes "
                        "project inside the master facet instead of onto its corner nodes")
    # footing
    p.add_argument("--nel", type=int, default=8)
    p.add_argument("--dlam0", type=float, default=0.1)
    p.add_argument("--vfrac", type=float, default=0.5)
    p.add_argument("--hfrac", type=float, default=0.35)
    p.add_argument("--mu", type=float, default=0.5)
    p.add_argument("--offset", type=float, default=0.0,
                   help="shift the footing in plan by this fraction of a soil element, so its "
                        "slave nodes stop coinciding with soil-surface (master corner) nodes")
    a = p.parse_args()
    ops = load_ops(a.bin)
    m = MODELS[a.model](a)
    inc_min = a.inc_min if a.inc_min is not None else m.inc0 / 2 ** 12
    run = timed_run(ops, m, inc_min, verbose=a.v)
    rej = [] if a.no_forensics else forensics(ops, m, run, a.max_rejected, a.kcap, verbose=a.v)
    s = summarize(run, rej)
    s["args"] = vars(a)
    s["tol_pen"] = m.tol_pen
    s["opensees"] = os.path.abspath(ops.__file__)
    print(json.dumps({k: v for k, v in s.items() if k != "args"}, indent=1))
    with open(a.out, "w") as f:
        json.dump({"summary": s, "accepted": run["accepted"], "rejected": run["rejected"],
                   "attempts": run["attempts"]}, f, indent=1)


if __name__ == "__main__":
    main()
