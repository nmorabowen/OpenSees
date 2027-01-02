"""WP-1776: one wall that cracks, yields and passes its largest load, for the tangents of `-nativePlaneStress`.

    python rc_native_ps_wall.py <dir with opensees> <view> <tangent> [implex] [full] [n=8] [end=40.0] [step=0.25] [tol=1.0] [maxit=30]

view: search | plane | platefiber (LayeredShell on the material itself) | platefiber_plane (the same, with the option)
tangent: default | dual
full: with tension stiffening and the crack-shear law `vc` as well (with implex, which refuses it, the legacy interlock)

2.0 x 4.0 m cantilever wall, 200 mm thick, ASDShellQ4 -noeas -drillingNL on LayeredShell, six concrete layers through
PlateFromPlaneStress and smeared bars, axial load 0.1 fc Ag, pushed at the top under DisplacementControl with plain Newton
and a test on the unbalanced force. A step that fails is tried again 0.6 times as large. Prints one JSON line: the curve,
iterations, refused steps and the time of the push alone. It is a deck for answers, iterations and time, and no
validation: see section 17.1 of the guide.
"""
import json
import math
import os
import sys
import time

FC, FT, E, NU, EC0 = 35.0, 2.4, 28000.0, 0.2, 2.2e-3
L, H, T = 2000.0, 4000.0, 200.0


def concrete():
    ce = [0.0, 0.4 * FC / E, 1.1e-3, EC0, 8.0e-3, 2.0e-2]
    cs = [0.0, 0.4 * FC, 0.80 * FC, FC, 0.25 * FC, 0.2 * FC]
    te, ts = [0.0, FT / E, 6.0e-4, 3.0e-3, 1.5e-2], [0.0, FT, 0.45 * FT, 0.12 * FT, 0.01 * FT]
    dmg = lambda e, s: [max(0.0, 0.8 * (1.0 - y / (E * max(x, 1.0e-9)))) if y else 0.0 for x, y in zip(e, s)]      # noqa: E731
    return ["-Ce", *ce, "-Cs", *cs, "-Cd", *dmg(ce, cs), "-Te", *te, "-Ts", *ts, "-Td", *dmg(te, ts),
            "-beta", "-betaC", 0.34 / EC0, "-lublinerReduced", "-crackedNu", 0.0, "-crackGate", "damage", "-autoRegularization", 250.0]


def run(ops, view, tangent, implex=False, full=False, n=8, end=40.0, step=0.25, tol=1.0, maxit=30, threads=1):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    plane = view in ("plane", "platefiber_plane")
    ops.nDMaterial("LadrunoRCConcrete", 1, E, NU, *concrete(), *(["-nativePlaneStress"] if plane else []),
                   *(["-dualTangent"] if tangent == "dual" else []),
                   *(["-tensStiff", "vc", *(["-interlock"] if implex else ["-crackShearLaw", "vc"]), "-agg", 16.0, "-crackSpacing", 150.0] if full else []), *(["-implex", "-implexClock", "step"] if implex else []))
    c = 1
    if view in ("search", "plane"):
        ops.nDMaterial("PlateFromPlaneStress", 2, 1, E / 2.4)
        c = 2
    ops.uniaxialMaterial("Steel02", 3, 450.0, 2.0e5, 0.01, 20.0, 0.925, 0.15)
    ops.nDMaterial("PlateRebar", 4, 3, 0.0)
    ops.nDMaterial("PlateRebar", 5, 3, 90.0)
    for sec, vert in ((1, 0.0035), (2, 0.0150)):                      # web, and the outer quarter at each side
        h, v, core = 0.5 * 0.0035 * T, 0.5 * vert * T, T / 6.0
        layers = [(c, core), (4, h), (5, v), (c, core), (c, core), (c, core), (c, core), (5, v), (4, h), (c, core)]
        ops.section("LayeredShell", sec, len(layers), *[x for ly in layers for x in ly])
    m = 2 * n
    nid = lambda i, k: 1 + i + (n + 1) * k                             # noqa: E731
    for k in range(m + 1):
        for i in range(n + 1):
            ops.node(nid(i, k), L * i / n, 0.0, H * k / m)
    for k in range(m):
        for i in range(n):
            side = i < n / 4 or i >= 3 * n / 4
            ops.element("ASDShellQ4", 1 + i + n * k, nid(i, k), nid(i + 1, k), nid(i + 1, k + 1), nid(i, k + 1), 2 if side else 1,
                        "-noeas", "-drillingNL", "-local", 1.0, 0.0, 0.0)
    base, top = [nid(i, 0) for i in range(n + 1)], nid(n // 2, m)
    for b in base:
        ops.fix(b, 1, 1, 1, 1, 1, 1)
    for i in range(n + 1):
        if nid(i, m) != top:
            ops.rigidLink("beam", top, nid(i, m))
    for k in range(1, m):                                              # in its plane; not at the retained node of the links (#1474)
        for i in range(n + 1):
            ops.fix(nid(i, k), 0, 1, 0, 1, 0, 1)
    ops.ladrunoThreads(threads)

    def solve(integrator):
        ops.constraints("Transformation")
        ops.numberer("RCM")
        ops.system("UmfPack")
        ops.test("NormUnbalance", tol, maxit, 0)
        ops.algorithm("Newton")
        ops.integrator(*integrator)
        ops.analysis("Static")

    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(top, 0.0, 0.0, -0.1 * FC * L * T, 0.0, 0.0, 0.0)
    solve(("LoadControl", 1.0))
    assert ops.analyze(1) == 0, "axial load"
    ops.loadConst("-time", 0.0)
    ops.wipeAnalysis()
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    ops.load(top, 1.0e3, 0.0, 0.0, 0.0, 0.0, 0.0)
    solve(("DisplacementControl", top, 1, step))
    curve, its, lost, cuts, h = [], 0, 0, 0, step
    t0, c0 = time.perf_counter(), time.process_time()
    while ops.nodeDisp(top, 1) < end - 1.0e-9:
        h = min(h, end - ops.nodeDisp(top, 1))
        ops.integrator("DisplacementControl", top, 1, h)
        if ops.analyze(1) == 0:
            its += ops.testIter()
            curve.append((ops.nodeDisp(top, 1), ops.getTime()))        # mm, kN
            h = min(step, h * 1.5)
        else:
            lost += maxit
            cuts += 1
            h *= 0.6
            if h < 1.0e-4 * step:
                break
    wall, cpu = time.perf_counter() - t0, time.process_time() - c0
    dmg = [max(ops.eleResponse(e, "material", str(g), "fiber", "1", "damage")[j] for e in range(1, n * m + 1) for g in range(1, 5)) for j in (0, 1)]
    return {"view": view, "tangent": tangent, "implex": implex, "full": full, "n": n, "steps": len(curve), "its": its, "cuts": cuts, "lost": lost,
            "seconds": wall, "cpu": cpu, "damage": dmg, "curve": curve}


if __name__ == "__main__":
    bindir, view_, tangent_, rest = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:]
    sys.path.insert(0, bindir)
    import opensees as _ops

    assert os.path.realpath(os.path.dirname(_ops.__file__)) == os.path.realpath(bindir), _ops.__file__
    kw = {k: float(v) for k, v in (r.split("=") for r in rest if "=" in r)}
    for key in {"n", "maxit"} & kw.keys():
        kw[key] = int(kw[key])
    out = run(_ops, view_, tangent_, implex="implex" in rest, full="full" in rest, **kw)
    peak = max(out["curve"], key=lambda p: p[1])
    out["peak"], out["mean_secant"] = peak, bool(os.environ.get("RC_MEAN_SECANT"))
    assert math.isfinite(peak[1])
    print("WALL", json.dumps(out), flush=True)
    os._exit(0)
