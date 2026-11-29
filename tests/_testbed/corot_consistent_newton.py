"""WP-269 (D-COROT) -- Newton iterations, default (v2.0) vs ``-corotTangent
consistent``, on -geom corot decks; a byte-exact digest of the DEFAULT paths;
and the issue #1186 forced-iteration probe.

WHAT IT RUNS
    brick_elastic   a 1 x 1 x 6 column of LadrunoBrick (std, -geom corot), base
                    fixed, driven by DisplacementControl of the tip x-displacement
                    to --tip (default 4.0, i.e. 2/3 of the length: large rotation),
                    ElasticIsotropic E = 200, nu = 0.3.
    brick_plastic   the same with J2Plasticity (sigY = --sigy, H = --hiso).
    tet10_elastic   a 1 x 1 x 4 column of BezierTet10 (6 tets per cube cell), the
                    same drive to --tip * 4/6.
    up_column       the issue #1186 deck: tests/_testbed/up_hypo_consolidation_newton.py's
                    oedometric column with -geom corot and no -kozenyCarman, q/E = 0.2,
                    dt = 0.2, 40 steps, under Newmark(0.6, 0.3025) (the battery) and
                    Newmark(0.6, 0.6) (gamma = beta: matched c2).

    Each case runs twice: default (v2.0 tangent) and -corotTangent consistent.
    THE CURVES ARE COMPARED FIRST (the WP-263 lesson): the per-step trajectory
    (load factor and tip / settlement values) of the two runs must agree to
    --curve-tol relative (default 1e-6; both converge to the same equilibrium, the
    tolerance is the Newton test's). Only when they agree does the harness print
    the iteration counts and the wall time; otherwise it prints CURVES DIFFER
    and the first differing step, and no iteration claim.

    A run where one variant fails a step is reported as such (a RESULT): the
    curves are compared on the common converged prefix and the failure is named.

#1186 PROBE (--probe1186)
    After step 1 of up_column (Newmark 0.6, 0.6), step 2 is run with the test
    forced to keep iterating (NormUnbalance 1e-30, --probe-iters iterations) and
    prints the residual norms (ops.testNorm()) and the per-iteration ratio, for
    default and consistent. The issue's symptom is a ratio of 1.5-1.7 once the
    residual reaches round-off; a consistent tangent should stagnate at round-off
    (ratio ~1, norms ~1e-10 or below). The g++ model of this deck
    (tests/ladruno_corot_dual_check.cpp leg G) predicts rho = 1.97 for v2.0 and
    ~0 for the consistent tangent at q/E = 0.2, matched c2.

DIGEST MODE (--digest)
    Prints ONLY the DEFAULT-tangent physics of every case, one value per line as
    float.hex() plus the iteration counts. WP-269 leaves the default corot path
    unchanged, so the digest of a pre-WP-269 build and of the WP-269 build must be
    IDENTICAL AS BYTES. Build stamps go to stderr.

USAGE (the orchestrator, after building; from tests/)
    py -3.12 -S _testbed/corot_consistent_newton.py
    py -3.12 -S _testbed/corot_consistent_newton.py --probe1186
    py -3.12 -S _testbed/corot_consistent_newton.py --digest > wp269.digest.txt
    py -3.12 -S _testbed/corot_consistent_newton.py --digest --dist <pre-WP dist/bin> > pre.digest.txt
    fc /b wp269.digest.txt pre.digest.txt

    (--digest on a pre-WP-269 engine never passes -corotTangent, so it runs there.)

    exit 0: every case ran (failed steps are results); exit 2: no engine.
"""
import argparse
import math
import os
import sys
import time
from pathlib import Path

_HERE = Path(__file__).resolve()
_TESTS = _HERE.parents[1]
_ROOT = _HERE.parents[2]

os.environ.setdefault("LADRUNO_OPENSEES_QUIET", "1")


def _bind(dist):
    dist = Path(dist)
    if not ((dist / "opensees.pyd").is_file() or (dist / "opensees.so").is_file()):
        sys.stderr.write("corot_consistent_newton: FATAL - no engine at %s\n" % dist)
        raise SystemExit(2)
    if str(_TESTS) not in sys.path:
        sys.path.insert(0, str(_TESTS))
    from _engine import bind_worktree_engine
    return bind_worktree_engine(str(dist))


CONS = ["-corotTangent", "consistent"]


# --------------------------------------------------------------------------
# solid columns
# --------------------------------------------------------------------------
def _material(ops, kind, a):
    E, nu = 200.0, 0.3
    if kind == "elastic":
        ops.nDMaterial("ElasticIsotropic", 1, E, nu)
    else:
        K = E / (3.0 * (1.0 - 2.0 * nu))
        G = E / (2.0 * (1.0 + nu))
        ops.nDMaterial("J2Plasticity", 1, K, G, a.sigy, a.sigy, 0.0, a.hiso)


def _grid_nodes(ops, nz, lz):
    tags, t = {}, 1
    for k in range(nz + 1):
        for (x, y) in ((0, 0), (1, 0), (1, 1), (0, 1)):
            ops.node(t, float(x), float(y), lz * k / nz)
            tags[(k, (x, y))] = t
            t += 1
    return tags


def _brick_column(ops, kind, extra, a):
    nz = 6
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    tags = _grid_nodes(ops, nz, float(nz))
    _material(ops, kind, a)
    for k in range(nz):
        c = [tags[(k, (0, 0))], tags[(k, (1, 0))], tags[(k, (1, 1))], tags[(k, (0, 1))],
             tags[(k + 1, (0, 0))], tags[(k + 1, (1, 0))], tags[(k + 1, (1, 1))], tags[(k + 1, (0, 1))]]
        ops.element("LadrunoBrick", k + 1, *c, 1, "-geom", "corot", *extra)
    return tags, nz, a.tip


def _tet10_column(ops, kind, extra, a):
    """1 x 1 x nz cube cells, 6 Bezier tets each (straight edges: control point =
    edge midpoint, shared through a midpoint registry)."""
    nz = 4
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    tags = _grid_nodes(ops, nz, float(nz))
    _material(ops, kind, a)
    xyz = {}
    for (k, (x, y)), t in tags.items():
        xyz[t] = (float(x), float(y), float(k))
    nxt = [max(tags.values()) + 1]
    mids = {}

    def mid(i, j):
        key = (min(i, j), max(i, j))
        if key not in mids:
            p = tuple(0.5 * (xyz[i][d] + xyz[j][d]) for d in range(3))
            ops.node(nxt[0], *p)
            xyz[nxt[0]] = p
            mids[key] = nxt[0]
            nxt[0] += 1
        return mids[key]

    def vol(v):
        a0, a1, a2, a3 = (xyz[t] for t in v)
        u = [a1[d] - a0[d] for d in range(3)]
        w = [a2[d] - a0[d] for d in range(3)]
        z = [a3[d] - a0[d] for d in range(3)]
        return (u[0] * (w[1] * z[2] - w[2] * z[1]) - u[1] * (w[0] * z[2] - w[2] * z[0])
                + u[2] * (w[0] * z[1] - w[1] * z[0]))

    e = 1
    for k in range(nz):
        c = [tags[(k, (0, 0))], tags[(k, (1, 0))], tags[(k, (1, 1))], tags[(k, (0, 1))],
             tags[(k + 1, (0, 0))], tags[(k + 1, (1, 0))], tags[(k + 1, (1, 1))], tags[(k + 1, (0, 1))]]
        # the 6-tet Kuhn split of a cube along the 0-6 diagonal
        for (p, q, r) in ((1, 2, 6), (2, 3, 6), (3, 7, 6), (7, 4, 6), (4, 5, 6), (5, 1, 6)):
            v = [c[0], c[p], c[q], c[r]]
            if vol(v) < 0.0:
                v[2], v[3] = v[3], v[2]
            edges = [(0, 1), (1, 2), (0, 2), (0, 3), (2, 3), (1, 3)]   # BezierTet10 order
            m = [mid(v[i], v[j]) for (i, j) in edges]
            ops.element("BezierTet10", e, *v, *m, 1, "-geom", "corot", *extra)
            e += 1
    return tags, nz, a.tip * nz / 6.0


def _solid_run(ops, builder, kind, extra, a):
    tags, nz, tip = builder(ops, kind, extra, a)
    for xy in ((0, 0), (1, 0), (1, 1), (0, 1)):
        ops.fix(tags[(0, xy)], 1, 1, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for xy in ((0, 0), (1, 0), (1, 1), (0, 1)):
        ops.load(tags[(nz, xy)], 0.25, 0.0, 0.0)
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.test("NormUnbalance", a.tol, a.maxit, 0)
    ops.algorithm("Newton")
    ctrl = tags[(nz, (0, 0))]
    ops.integrator("DisplacementControl", ctrl, 1, tip / a.nsteps)
    ops.analysis("Static")
    its, traj, failed = [], [], 0
    t0 = time.perf_counter()
    for _ in range(a.nsteps):
        rc = ops.analyze(1)
        its.append(ops.testIter() if rc == 0 else -ops.testIter())
        if rc != 0:
            failed = 1
            break
        traj.append(ops.getLoadFactor(1))
        traj.append(ops.nodeDisp(ctrl, 3))
    return its, traj, failed, time.perf_counter() - t0


# --------------------------------------------------------------------------
# the #1186 column (up_hypo_consolidation_newton.py with -geom corot)
# --------------------------------------------------------------------------
E_UP, NU_UP, RHO_SAT, KF, PORO, PERM = 1.0e4, 0.3, 2.0, 2.2e6, 0.4, 1.0e-4


def _up_build(ops, extra, qfrac, nz=8, lz=4.0):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 4)
    tags = _grid_nodes(ops, nz, lz)
    ops.nDMaterial("ElasticIsotropic", 1, E_UP, NU_UP, RHO_SAT)
    for k in range(nz):
        c = [tags[(k, (0, 0))], tags[(k, (1, 0))], tags[(k, (1, 1))], tags[(k, (0, 1))],
             tags[(k + 1, (0, 0))], tags[(k + 1, (1, 0))], tags[(k + 1, (1, 1))], tags[(k + 1, (0, 1))]]
        ops.element("LadrunoUP", k + 1, *c, 1, "-Kf", KF, "-poro", PORO, "-rhoF", 1.0,
                    "-perm", PERM, PERM, PERM, "-geom", "corot", *extra)
    for (k, xy), t in tags.items():
        ops.fix(t, 1, 1, 1 if k == 0 else 0, 1 if k == nz else 0)
    q = qfrac * E_UP
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    for xy in ((0, 0), (1, 0), (1, 1), (0, 1)):
        ops.load(tags[(nz, xy)], 0.0, 0.0, -q / 4.0, 0.0)
    return tags, nz


def _up_run(ops, extra, gamma, beta, a):
    tags, nz = _up_build(ops, extra, a.qfrac)
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.test("NormUnbalance", 1.0e-8, 100, 0)
    ops.algorithm("Newton")
    ops.integrator("Newmark", gamma, beta)
    ops.analysis("Transient")
    its, traj, failed = [], [], 0
    t0 = time.perf_counter()
    for _ in range(40):
        rc = ops.analyze(1, 0.2)
        its.append(ops.testIter() if rc == 0 else -ops.testIter())
        if rc != 0:
            failed = 1
            break
        traj.append(ops.nodeDisp(tags[(nz, (0, 0))], 3))
        traj.append(ops.nodeDisp(tags[(0, (0, 0))], 4))
    return its, traj, failed, time.perf_counter() - t0


def _probe(ops, extra, a):
    tags, nz = _up_build(ops, extra, 0.2)
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.test("NormUnbalance", 1.0e-8, 100, 0)
    ops.algorithm("Newton")
    ops.integrator("Newmark", 0.6, 0.6)
    ops.analysis("Transient")
    if ops.analyze(1, 0.2) != 0:
        return None
    ops.test("NormUnbalance", 1.0e-30, a.probe_iters, 0)
    ops.analyze(1, 0.2)
    return list(ops.testNorm())


# --------------------------------------------------------------------------
def _cases(a):
    return [
        ("brick_elastic", "solid", _brick_column, "elastic"),
        ("brick_plastic", "solid", _brick_column, "plastic"),
        ("tet10_elastic", "solid", _tet10_column, "elastic"),
        ("up_column_battery", "up", (0.6, 0.3025), None),
        ("up_column_matched", "up", (0.6, 0.6), None),
    ]


def _run(ops, case, extra, a):
    name, kind, b, mat = case
    if kind == "solid":
        return _solid_run(ops, b, mat, extra, a)
    return _up_run(ops, extra, b[0], b[1], a)


def _compare(t0, t1, tol):
    n = min(len(t0), len(t1))
    for i in range(n):
        sc = max(abs(t0[i]), abs(t1[i]), 1e-12)
        if abs(t0[i] - t1[i]) > tol * sc:
            return i // 2 + 1, abs(t0[i] - t1[i]) / sc
    return 0, 0.0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--dist", default=str(_ROOT / "dist" / "bin"))
    ap.add_argument("--nsteps", type=int, default=40)
    ap.add_argument("--tip", type=float, default=4.0)
    ap.add_argument("--sigy", type=float, default=3.0)
    ap.add_argument("--hiso", type=float, default=10.0)
    ap.add_argument("--tol", type=float, default=1.0e-9)
    ap.add_argument("--maxit", type=int, default=50)
    ap.add_argument("--qfrac", type=float, default=0.2)
    ap.add_argument("--curve-tol", type=float, default=1.0e-6)
    ap.add_argument("--only", default="", help="comma list of case names")
    ap.add_argument("--digest", action="store_true")
    ap.add_argument("--probe1186", action="store_true")
    ap.add_argument("--probe-iters", type=int, default=30)
    a = ap.parse_args(argv)

    ops = _bind(a.dist)
    build = str(ops.ladrunoBuild()) if hasattr(ops, "ladrunoBuild") else "unknown"
    cases = _cases(a)
    if a.only:
        keep = set(a.only.split(","))
        cases = [c for c in cases if c[0] in keep]

    if a.digest:
        sys.stderr.write("ladrunoBuild %s  engine %s\n" % (build, a.dist))
        for case in cases:
            its, traj, failed, _ = _run(ops, case, [], a)
            print("case %s" % case[0])
            print("iters %s" % " ".join(str(i) for i in its))
            for v in traj:
                print(float(v).hex())
            print("failed %d" % failed)
        return 0

    print("ladrunoBuild %s" % build)
    print("engine %s" % a.dist)

    if a.probe1186:
        for label, extra in (("default", []), ("consistent", CONS)):
            norms = _probe(ops, extra, a)
            if norms is None:
                print("PROBE %s: step 1 failed" % label)
                continue
            ratios = [norms[i + 1] / norms[i] for i in range(len(norms) - 1) if norms[i] > 0]
            tail = ratios[-10:] if len(ratios) >= 10 else ratios
            gm = math.exp(sum(math.log(r) for r in tail) / len(tail)) if tail else float("nan")
            print("PROBE %s: norms %s" % (label, " ".join("%.2e" % x for x in norms)))
            print("PROBE %s: last-10 geometric-mean ratio %.3f  min norm %.2e" % (label, gm, min(norms)))
        return 0

    for case in cases:
        r0 = _run(ops, case, [], a)
        r1 = _run(ops, case, CONS, a)
        (i0, t0, f0, w0), (i1, t1, f1, w1) = r0, r1
        step, rel = _compare(t0, t1, a.curve_tol)
        print("CASE %s" % case[0])
        print("  default    iters/step %s  failed %d" % (" ".join(str(i) for i in i0), f0))
        print("  consistent iters/step %s  failed %d" % (" ".join(str(i) for i in i1), f1))
        if step:
            print("  CURVES DIFFER at step %d (rel %.2e > %.0e): no iteration claim" % (step, rel, a.curve_tol))
            continue
        common = min(len(t0), len(t1)) // 2
        if f0 or f1:
            print("  curves agree on the %d common converged steps; a variant FAILED "
                  "(default %s, consistent %s)" % (common, "failed" if f0 else "ok", "failed" if f1 else "ok"))
        n0 = sum(abs(i) for i in i0)
        n1 = sum(abs(i) for i in i1)
        print("  CURVES AGREE (%d steps, rel <= %.0e)" % (common, a.curve_tol))
        print("  total iterations default %d  consistent %d  (x%.2f)" % (n0, n1, n0 / max(n1, 1)))
        print("  wall default %.3f s  consistent %.3f s  (x%.2f)" % (w0, w1, w0 / max(w1, 1e-9)))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
