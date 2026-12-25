"""Decks of WP-260r2 (`-implexClock step` on LadrunoRCConcrete / LadrunoRCFiniteStrain).

Shared by `tests/test_wp260r2_rc_implex_clock.py` and by its child processes: run as a script,
`python rc_implex_decks.py <dir with opensees.pyd> <case> <threads> [clock]` prints `DIGEST <sha256>` of one case,
so the same no-flag deck can run on an unmodified build, and `FLAG 1` if `-implexClock step` changes a result
there (0 on an unmodified build).
"""
import hashlib

E, NU, FT = 30000.0, 0.2, 3.0
CE, CS = [0.0, 0.0007, 0.0020, 0.0100], [0.0, 24.0, 30.0, 8.0]
CD = [0.0, 0.0, 0.25, 1.0 - 8.0 / (E * 0.0100)]
TE, TS = [0.0, FT / E, 2.0e-3, 1.5e-2], [0.0, FT, 1.8, 0.15]
TD = [0.0, 0.0, 1.0 - 1.8 / (E * 2.0e-3), 1.0 - 0.15 / (E * 1.5e-2)]
LAWS = ["-Ce", *CE, "-Cs", *CS, "-Cd", *CD, "-Te", *TE, "-Ts", *TS, "-Td", *TD]


def clock_args(clock):
    """clock: None (no flag) or "step"."""
    return [] if clock is None else ["-implexClock", clock]


class Digest:
    """sha256 over the exact bits of every number fed in."""

    def __init__(self):
        self.h = hashlib.sha256()

    def add(self, values):
        for v in values:
            self.h.update(float(v).hex().encode())

    def hex(self):
        return self.h.hexdigest()


# --------------------------------------------------------------------------- one strain-driven point per view
# "3d" and "finite" are the two classes; the other three are the reduced views of LadrunoRCConcrete.
VIEWS = ("3d", "platefiber", "planestress", "beamfiber", "finite")
CUBE = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
UNIT = 2.0e-5                       # strain per unit load factor; ft / E = 1e-4
CUT = [1.0] * 20 + [0.1] * 5 + [1.0] * 10                 # uniform steps, a cut by ten, the restored step


def material(ops, view, clock=None, *, implex=True, extra=()):
    kind = "LadrunoRCFiniteStrain" if view == "finite" else "LadrunoRCConcrete"
    ops.nDMaterial(kind, 1, E, NU, *LAWS, *(["-implex", *clock_args(clock)] if implex else []), *extra)


def point(ops, view, clock=None, *, implex=True, extra=()):
    """One element stretched along x by an imposed displacement in a Linear pattern, lateral displacements free.
    The load factor counts strain increments of UNIT, so under LoadControl ops_Dt is the step in that unit."""
    ops.wipe()
    if view in ("3d", "finite"):
        ops.model("basic", "-ndm", 3, "-ndf", 3)
        material(ops, view, clock, implex=implex, extra=extra)
        for i, xyz in enumerate(CUBE, 1):
            ops.node(i, *map(float, xyz))
            ops.fix(i, *(0 if c else 1 for c in xyz))
        if view == "3d":
            ops.element("stdBrick", 1, *range(1, 9), 1)
        else:
            ops.element("LadrunoBrick", 1, *range(1, 9), 1, "-formulation", "std", "-geom", "finite")
        drive = [i for i, xyz in enumerate(CUBE, 1) if xyz[0]]
    elif view == "beamfiber":                             # one fibre of a zero-length section, elastic-plastic ties
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        material(ops, view, clock, implex=implex, extra=["-ties", 0.004, 0.004, 420.0, 200000.0, *extra])
        ops.section("NDFiber", 1, "-GJ", 1.0e12)
        ops.fiber(0.0, 0.0, 1.0, 1)
        for i in (1, 2):
            ops.node(i, 0.0, 0.0, 0.0)
        ops.element("zeroLengthSection", 1, 1, 2, 1)
        ops.fix(1, 1, 1, 1, 1, 1, 1)
        ops.fix(2, 0, 1, 1, 1, 1, 1)
        ops.node(3, 0.0, 0.0, 0.0)                        # a free node on a spring: without it there is no equation
        ops.fix(3, 0, 1, 1, 1, 1, 1)
        ops.uniaxialMaterial("Elastic", 9, 1.0)
        ops.element("zeroLength", 2, 2, 3, "-mat", 9, "-dir", 1)
        drive = [2]
    else:
        shell = view == "platefiber"
        ops.model("basic", "-ndm", 3 if shell else 2, "-ndf", 6 if shell else 2)
        material(ops, view, clock, implex=implex, extra=extra)
        for i, (x, y, z) in enumerate(CUBE[:4], 1):
            ops.node(i, *((float(x), float(y), float(z)) if shell else (float(x), float(y))))
            ops.fix(i, 0 if x else 1, 0 if y else 1, *([1] * 4 if shell else []))
        if shell:
            ops.section("LayeredShell", 1, 4, *[1, 0.25] * 4)
            ops.element("ShellMITC4", 1, 1, 2, 3, 4, 1)
        else:
            ops.element("quad", 1, 1, 2, 3, 4, 1.0, "PlaneStress", 1)
        drive = [2, 3]
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for d in drive:
        ops.sp(d, 1, UNIT)
    analysis(ops)


def analysis(ops, tol=1.0e-12):
    ops.constraints("Transformation")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", tol, 60, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")


def resp(ops, view, name):
    args = {"beamfiber": ("section", "fiber", 0.0, 0.0, 1, name), "platefiber": ("material", "1", "fiber", "1", name)}
    return [float(v) for v in ops.eleResponse(1, *args.get(view, ("material", "1", name)))]


def read(ops, view):
    return resp(ops, view, "stress") + resp(ops, view, "damage") + [resp(ops, view, "implexError")[0]]


def roundtrip(ops, view, db):
    """Save the committed state, wipe, and restore into an EMPTY model: the object broker makes the materials."""
    ndm, ndf = {"platefiber": (3, 6), "beamfiber": (3, 6), "planestress": (2, 2)}.get(view, (3, 3))
    ops.database("File", db)
    ops.save(1)
    ops.wipe()
    ops.model("basic", "-ndm", ndm, "-ndf", ndf)
    ops.database("File", db)
    ops.restore(1)
    analysis(ops)


def run_point(ops, view, clock, sched, *, extra=(), save_at=None, db=None):
    """Run the load-factor increments `sched` (saved and restored before step `save_at`). Rows: stress, damage,
    implexError of every step."""
    point(ops, view, clock, extra=extra)
    rows = []
    for i, d in enumerate(sched):
        if i == save_at:
            roundtrip(ops, view, db)
        ops.integrator("LoadControl", d)
        assert ops.analyze(1) == 0, (view, clock, d, i)
        rows.append(read(ops, view))
    ops.wipe()
    return rows


def after_a_failed_step(ops, view, clock, nsteps=15, extra=(), last=1.0):
    """`nsteps` equal steps and one `last` times as large, then one that is refused (one iteration at an unreachable tolerance), so that the Domain
    reverts. Returns the stress read before and after the refused step."""
    point(ops, view, clock, extra=extra)
    assert ops.analyze(nsteps) == 0
    ops.integrator("LoadControl", last)
    assert ops.analyze(1) == 0
    before = resp(ops, view, "stress")
    ops.integrator("LoadControl", 1.0)
    ops.test("NormDispIncr", 1.0e-30, 1, 0)
    assert ops.analyze(1) != 0
    ops.eleForce(1)                       # ShellMITC4 has no update(): its material keeps the refused stress until then
    after = resp(ops, view, "stress")
    ops.wipe()
    return before, after


# --------------------------------------------------------------------------- layered wall
HYST = [491.0, 0.002455, 492.18599, 0.02, 652.29469, 0.1,
        -491.0, -0.002455, -492.18599, -0.02, -652.29469, -0.1, 0.5, 0.8, 0.0, 0.0]
# what the guide recommends under -implex, and the same with the add-ons of a shear wall
WALLS = {
    "dual": ["-dualTangent"],
    "full": ["-beta", "-tensStiff", "vc", "-interlock", "-cyclic", "-agg", 16.0, "-crackSpacing", 150.0,
             "-dualTangent"],
}


def wall(ops, opts, clock=None, *, drive="dc", threads=1, nsteps=12, n=6, algorithm=("Newton",)):
    """3.0 x 3.0 m layered wall (six concrete layers, two bar meshes), n x n ASDShellQ4, fixed base, rigid top beam,
    axial load, then pushed 0.25 mm per step past cracking. `drive`: "dc" DisplacementControl; "sp" the same path as
    a displacement imposed through a stiff spring under LoadControl, where ops_Dt is constant (not on the top node
    itself: the retained node of a rigidLink with an sp drifts under the Transformation handler, #1474). Returns iterations and base shear (kN) per
    completed step, the largest tensile damage, whether every step converged, and a digest of all displacements and
    base reactions."""
    L = 3000.0
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.nDMaterial("LadrunoRCConcrete", 1, E, NU, *LAWS, "-implex", *clock_args(clock), *opts,
                   "-autoRegularization", 50.0)
    ops.uniaxialMaterial("Hysteretic", 2, *HYST)
    ops.nDMaterial("PlateFromPlaneStress", 3, 1, 11910.0)
    ops.nDMaterial("PlateRebar", 4, 2, 0.0)
    ops.nDMaterial("PlateRebar", 5, 2, 90.0)
    layers = [(3, 25.0), (4, 1.5), (5, 1.5), (3, 50.0), (3, 50.0), (3, 50.0), (5, 1.5), (4, 1.5), (3, 25.0)]
    ops.section("LayeredShell", 10, len(layers), *[v for ly in layers for v in ly])

    def nid(i, k):
        return 1 + i + (n + 1) * k

    for k in range(n + 1):
        for i in range(n + 1):
            ops.node(nid(i, k), L * i / n, 0.0, L * k / n)
    for k in range(n):
        for i in range(n):
            ops.element("ASDShellQ4", 1 + i + n * k, nid(i, k), nid(i + 1, k), nid(i + 1, k + 1), nid(i, k + 1),
                        10, "-noeas", "-drillingNL", "-local", 1.0, 0.0, 0.0)
    base, top = [nid(i, 0) for i in range(n + 1)], nid(n // 2, n)
    for b in base:
        ops.fix(b, 1, 1, 1, 1, 1, 1)
    for i in range(n + 1):
        if nid(i, n) != top:
            ops.rigidLink("beam", top, nid(i, n))

    def solve(integrator, tol, alg):
        ops.constraints("Transformation")
        ops.numberer("RCM")
        ops.system("BandGeneral")
        ops.test("NormDispIncr", tol, 60, 0)
        ops.algorithm(*alg)
        ops.integrator(*integrator)
        ops.analysis("Static")

    ops.ladrunoThreads(threads)
    try:
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(top, 0.0, 0.0, -9.0e5, 0.0, 0.0, 0.0)
        solve(("LoadControl", 1.0), 1e-7, ("Newton",))
        assert ops.analyze(1) == 0, "axial preload"
        ops.loadConst("-time", 0.0)
        ops.wipeAnalysis()
        ops.timeSeries("Linear", 2)
        ops.pattern("Plain", 2, 2)
        if drive == "dc":
            ops.load(top, 1.0e5, 0.0, 0.0, 0.0, 0.0, 0.0)
            solve(("DisplacementControl", top, 1, 0.25), 1e-6, algorithm)
        else:
            far = (n + 1) ** 2 + 1
            ops.node(far, *ops.nodeCoord(top))
            ops.fix(far, 0, 1, 1, 1, 1, 1)
            ops.uniaxialMaterial("Elastic", 9, 1.0e10)
            ops.element("zeroLength", n * n + 1, top, far, "-mat", 9, "-dir", 1)
            ops.sp(far, 1, 0.25)
            solve(("LoadControl", 1.0), 1e-6, algorithm)
        its, shear, dg, ok = [], [], Digest(), True
        for _ in range(nsteps):
            if ops.analyze(1) != 0:
                ok = False
                break
            its.append(ops.testIter())
            ops.reactions()
            r = [ops.nodeReaction(b) for b in base]
            shear.append(-sum(x[0] for x in r) / 1e3)
            for v in r:
                dg.add(v)
            for nd in range(1, (n + 1) ** 2 + 1):
                dg.add(ops.nodeDisp(nd))
        dmax = max(ops.eleResponse(e, "material", str(gp), "fiber", "1", "damage")[0]
                   for e in range(1, n * n + 1) for gp in range(1, 5))
        return {"its": its, "shear": shear, "damage": dmax, "ok": ok, "digest": dg.hex()}
    finally:
        ops.ladrunoThreads(1)


# --------------------------------------------------------------------------- digests in a child process
CASES = VIEWS + tuple("wall_" + w for w in WALLS)


def flag_works(ops):
    """Does `-implexClock step` change a result on this build? False on one that does not know the flag."""
    try:
        on = run_point(ops, "3d", "step", CUT)
    except Exception:
        return False
    return on != run_point(ops, "3d", None, CUT)


def case_digest(ops, case, threads=1, clock=None):
    if case.startswith("wall_"):
        return wall(ops, WALLS[case[5:]], clock, threads=threads, nsteps=6)["digest"]
    dg = Digest()
    for row in run_point(ops, case, clock, CUT):
        dg.add(row)
    return dg.hex()


if __name__ == "__main__":
    import os
    import sys

    bindir, case, threads = sys.argv[1], sys.argv[2], int(sys.argv[3])
    clock = sys.argv[4] if len(sys.argv) > 4 else None
    getattr(os, "add_dll_directory", lambda _d: None)(bindir)
    sys.path.insert(0, bindir)
    import opensees as _ops

    assert os.path.normcase(os.path.dirname(os.path.abspath(_ops.__file__))) == os.path.normcase(
        os.path.abspath(bindir)), _ops.__file__
    print("DIGEST", case_digest(_ops, case, threads, clock), flush=True)
    print("FLAG", int(flag_works(_ops)), flush=True)
    os._exit(0)
