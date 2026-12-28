"""Decks of WP-260r (`-implexClock step` on ASDConcrete3D / ASDConcrete1D / ASDSteel1D).

Shared by `tests/test_wp260r_asd_implex_clock.py` and by its child processes: run as a script,
`python asd_implex_decks.py <dir with opensees.pyd> <case> <threads> [clock]` prints
`DIGEST <sha256>` of one case, so the same no-flag deck can run on an unmodified build, and `FLAG 1` if
`-implexClock step` changes a result there (0 on an unmodified build).
"""
import hashlib

# Backbones of the WP-260 layered-wall deck (d6a).
TE = [0.0, 0.00011553, 0.00019255, 0.00439755, 0.0216028, 0.216028]
TS = [0.0, 3.276, 3.64, 0.728, 0.00364, 0.00364]
TD = [0.0, 0.0, 0.259259, 0.992231, 0.999992, 0.999999]
CE = [0.0, 0.000641834, 0.000903853, 0.00116587, 0.00142789, 0.00168991, 0.00195193, 0.00221394,
      0.00247596, 0.00273798, 0.003, 0.28206, 0.28262]
CS = [0.0, 18.2, 24.0932, 28.0248, 30.8124, 32.8264, 34.2723, 35.278, 35.9297, 36.2886, 36.4, 7.28, 7.28]
CD = [0.0, 0.0, 0.0, 0.0, 0.0283541, 0.109709, 0.184949, 0.252924, 0.314092, 0.369252, 0.419201,
      0.998847, 0.998849]
LAWS = ["-Te", *TE, "-Ts", *TS, "-Td", *TD, "-Ce", *CE, "-Cs", *CS, "-Cd", *CD]
HYST = [491.0, 0.002455, 492.18599, 0.02, 652.29469, 0.1,
        -491.0, -0.002455, -492.18599, -0.02, -652.29469, -0.1, 0.5, 0.8, 0.0, 0.0]
E_C = 28356.2
STEEL = [200000.0, 491.0, 652.3, 0.10]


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


# --------------------------------------------------------------------------- layered wall
def wall(ops, clock=None, *, threads=1, nsteps=12, n=6, rebar="hysteretic", after_preload=None, extra=(), scale=1.0,
         shell=("-noeas", "-drillingNL")):
    """3.0 x 3.0 m layered RC wall, n x n ASDShellQ4, fixed base, rigid top beam, 5 % axial load, then a
    uniform DisplacementControl push past cracking (the d6a deck, coarser). Returns a dict: iterations and
    base shear (kN) per step, the largest tensile damage at the end, the digest of all displacements and
    base reactions. `extra`: more options of the concrete; `scale`: a factor on the axial load."""
    L = 3000.0
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.nDMaterial("ASDConcrete3D", 1, E_C, 0.2, *LAWS, "-Kc", 2.0 / 3.0, "-implex", *clock_args(clock),
                   "-crackPlanes", 4, 4, 45.0, "-autoRegularization", 6.37755, *extra)
    if rebar == "asd":
        ops.uniaxialMaterial("ASDSteel1D", 2, *STEEL, "-implex", *clock_args(clock))
    else:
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
                        10, *shell, "-local", 1.0, 0.0, 0.0)
    base = [nid(i, 0) for i in range(n + 1)]
    for b in base:
        ops.fix(b, 1, 1, 1, 1, 1, 1)
    top = nid(n // 2, n)
    for i in range(n + 1):
        if nid(i, n) != top:
            ops.rigidLink("beam", top, nid(i, n))
    ops.ladrunoThreads(threads)
    try:
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(top, 0.0, 0.0, -0.05 * 36.4 * L * 200.0 * scale, 0.0, 0.0, 0.0)
        ops.constraints("Transformation")
        ops.numberer("RCM")
        ops.system("BandGeneral")
        ops.test("NormDispIncr", 1e-7, 50, 0)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0)
        ops.analysis("Static")
        assert ops.analyze(1) == 0, "axial preload"
        ops.loadConst("-time", 0.0)
        ops.wipeAnalysis()
        if after_preload is not None:
            after_preload(ops, n * n)
        ops.timeSeries("Linear", 2)
        ops.pattern("Plain", 2, 2)
        ops.load(top, 1.0e5, 0.0, 0.0, 0.0, 0.0, 0.0)
        ops.constraints("Transformation")
        ops.numberer("RCM")
        ops.system("BandGeneral")
        ops.test("NormDispIncr", 1e-5, 100, 0)
        ops.algorithm("KrylovNewton", "-maxDim", 20)   # plain Newton fails here without the clock
        ops.integrator("DisplacementControl", top, 1, 0.25)
        ops.analysis("Static")
        its, shear, dg = [], [], Digest()
        for step in range(nsteps):
            assert ops.analyze(1) == 0, (clock, threads, "step", step + 1)
            its.append(ops.testIter())
            ops.reactions()
            r = [ops.nodeReaction(b) for b in base]
            shear.append(-sum(x[0] for x in r) / 1e3)
            for v in r:
                dg.add(v)
            for nd in range(1, (n + 1) ** 2 + 1):
                dg.add(ops.nodeDisp(nd))
        dmax = 0.0
        for e in range(1, n * n + 1):
            for gp in range(1, 5):
                dmax = max(dmax, ops.eleResponse(e, "material", str(gp), "fiber", "1", "damage")[0])
        return {"its": its, "shear": shear, "damage": dmax, "digest": dg.hex()}
    finally:
        ops.ladrunoThreads(1)


# --------------------------------------------------------------------------- one strain-driven point
CUBE = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
MATS = ("concrete3d", "concrete1d", "steel1d", "steel1d_buckling")


def point(ops, mat, clock=None, *, implex=True, extra=(), sign=1.0):
    """One element under an imposed displacement (sp in a Linear pattern). The load factor counts strain
    increments of `sign` * UNIT[mat], so under LoadControl ops_Dt is the step in that unit. After a commit the
    two concretes report the implicit stress and ASDSteel1D the extrapolated one; `implexError` holds what the
    extrapolation missed."""
    opts = (["-implex", *clock_args(clock)] if implex else []) + list(extra)
    u = sign * UNIT[mat]
    ops.wipe()
    if mat == "concrete3d":
        ops.model("basic", "-ndm", 3, "-ndf", 3)
        ops.nDMaterial("ASDConcrete3D", 1, E_C, 0.2, *LAWS, *opts)
        for i, xyz in enumerate(CUBE, 1):
            ops.node(i, *map(float, xyz))
        ops.element("stdBrick", 1, *range(1, 9), 1)
        for i, (x, y, z) in enumerate(CUBE, 1):
            ops.fix(i, 0 if x else 1, 0 if y else 1, 0 if z else 1)
        drive = [i for i, (x, _, _) in enumerate(CUBE, 1) if x]
    else:
        ops.model("basic", "-ndm", 1, "-ndf", 1)
        if mat == "concrete1d":
            ops.uniaxialMaterial("ASDConcrete1D", 1, E_C, *LAWS, *opts)
        elif mat == "steel1d":
            ops.uniaxialMaterial("ASDSteel1D", 1, *STEEL, *opts)
        else:
            ops.uniaxialMaterial("ASDSteel1D", 1, *STEEL, *opts, "-buckling", 120.0, 8.0)
        ops.node(1, 0.0)
        ops.node(2, 1.0)
        ops.fix(1, 1)
        ops.element("Truss", 1, 1, 2, 1.0, 1)
        drive = [2]
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for d in drive:
        ops.sp(d, 1, u)
    _point_analysis(ops)


# strain per unit load factor: concrete in tension past the peak (1.9e-4), steel past yield (2.455e-3; the
# buckling bar in compression)
UNIT = {"concrete3d": 2.0e-5, "concrete1d": 2.0e-5, "steel1d": 5.0e-4, "steel1d_buckling": -5.0e-4}


def resp(ops, mat, name):
    args = ("material", "1", name) if mat == "concrete3d" else ("material", name)
    return [float(v) for v in ops.eleResponse(1, *args)]


def _point_analysis(ops):
    ops.constraints("Transformation")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", 1.0e-12, 30, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")


def _roundtrip(ops, mat, db):
    """Save the committed state, wipe, and restore into an EMPTY model: elements and materials come from the
    object broker and recvSelf alone."""
    ndm = 3 if mat == "concrete3d" else 1
    ops.database("File", db)
    ops.save(1)
    ops.wipe()
    ops.model("basic", "-ndm", ndm, "-ndf", ndm)
    ops.database("File", db)
    ops.restore(1)
    _point_analysis(ops)


def run_point(ops, mat, clock, sched, *, implex=True, extra=(), sign=1.0, save_at=None, db=None):
    """Run the load-factor increments `sched` (saved and restored before step `save_at`). Returns the rows
    [stress, tangent, implexError] of every step."""
    point(ops, mat, clock, implex=implex, extra=extra, sign=sign)
    rows = []
    for i, d in enumerate(sched):
        if i == save_at:
            _roundtrip(ops, mat, db)
        ops.integrator("LoadControl", d)
        assert ops.analyze(1) == 0, (mat, clock, d, i)
        rows.append(resp(ops, mat, "stress") + resp(ops, mat, "tangent")
                    + (resp(ops, mat, "implexError") if implex else []))
    ops.wipe()
    return rows


# uniform steps, a cut by ten, the restored step
CUT = [1.0] * 20 + [0.1] * 5 + [1.0] * 10


# DisplacementControl steps the no-flag law gets through before plain Newton loses the moving target
DC_STEPS = {"concrete1d": 7, "steel1d": 7, "steel1d_buckling": 7}


def point_digest(ops, mat):
    """No flag: the exact bits of a path with a cut-back, of the bar in series with a spring over the same
    path, and of that series under DisplacementControl, where ops_Dt moves inside the step."""
    dg = Digest()
    for row in run_point(ops, mat, None, CUT):
        dg.add(row)
    if mat != "concrete3d":
        for row in sp_series(ops, mat, None, CUT) + dc_series(ops, mat, None, DC_STEPS[mat]):
            dg.add(row)
    return dg.hex()


def series(ops, mat, clock, *, implex=True):
    """The bar in series with an elastic spring; node 2 is free. The spring end is node 3 (no drive yet)."""
    opts = ["-implex", *clock_args(clock)] if implex else []
    ops.wipe()
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    if mat == "concrete1d":
        ops.uniaxialMaterial("ASDConcrete1D", 1, E_C, *LAWS, *opts)
        k = E_C
    else:
        ops.uniaxialMaterial("ASDSteel1D", 1, *STEEL, *opts,
                             *(["-buckling", 120.0, 8.0] if mat == "steel1d_buckling" else []))
        k = STEEL[0]
    ops.uniaxialMaterial("Elastic", 2, k)
    for i in (1, 2, 3):
        ops.node(i, float(i - 1))
    ops.fix(1, 1)
    ops.element("Truss", 1, 1, 2, 1.0, 1)
    ops.element("Truss", 2, 2, 3, 1.0, 2)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)


def _analysis(ops, tol):
    ops.constraints("Transformation")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", tol, 100, 0)
    ops.algorithm("Newton")


def dc_series(ops, mat, clock, nsteps=30):
    """`series` pushed by DisplacementControl at the spring end: rows [u2, u3, lambda, stress, iterations]. The
    reference load points along the push, so the load factor rises: on a falling one the no-flag ratio is 1."""
    series(ops, mat, clock)
    ops.load(3, 1.0 if UNIT[mat] > 0.0 else -1.0)
    _analysis(ops, 1.0e-10)
    ops.integrator("DisplacementControl", 3, 1, 2.0 * UNIT[mat])
    ops.analysis("Static")
    rows = []
    for i in range(nsteps):
        assert ops.analyze(1) == 0, (mat, clock, "DC step", i + 1)
        rows.append([ops.nodeDisp(2, 1), ops.nodeDisp(3, 1), ops.getTime(), resp(ops, mat, "stress")[0],
                     ops.testIter()])
    ops.wipe()
    return rows


def _sp_series(ops, mat, clock, implex=True):
    series(ops, mat, clock, implex=implex)
    ops.sp(3, 1, 2.0 * UNIT[mat])
    _analysis(ops, 1.0e-10)
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")


def after_a_failed_step(ops, mat, clock, nsteps=15):
    """`nsteps` equal LoadControl steps, then one that is refused (one iteration at an unreachable tolerance), so
    that the Domain reverts. Returns [stress, tangent, end force] read before and after the refused step."""
    if mat == "concrete3d":
        point(ops, mat, clock)                            # its lateral displacements are free
    else:
        _sp_series(ops, mat, clock)
    assert ops.analyze(nsteps) == 0

    def read():
        return resp(ops, mat, "stress") + resp(ops, mat, "tangent") + list(ops.eleForce(1))
    before = read()
    ops.test("NormDispIncr", 1.0e-30, 1, 0)
    assert ops.analyze(1) != 0
    after = read()
    ops.wipe()
    return before, after


# ASDShellQ4 evaluates its materials in update(). The other three have no update(): they evaluate them whenever a
# force or a tangent is asked for, also between two steps.
SHELLS = ("ASDShellQ4", "ShellMITC4", "ShellDKGQ", "ShellNLDKGQ")


def shell(ops, element, clock, concrete=None):
    """One layered unit shell (concrete, and ASDSteel1D bars that stay elastic) free to stretch in its plane.
    `concrete`: the arguments of another nDMaterial to use in place of ASDConcrete3D (tag 1)."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.nDMaterial(*(concrete or ("ASDConcrete3D", 1, E_C, 0.2, *LAWS)), "-implex", *clock_args(clock))
    ops.uniaxialMaterial("ASDSteel1D", 2, *STEEL, "-implex", *clock_args(clock))
    ops.nDMaterial("PlateRebar", 4, 2, 0.0)
    ops.section("LayeredShell", 1, 5, 1, 0.25, 1, 0.25, 4, 0.01, 1, 0.25, 1, 0.25)
    for i, (x, y, _) in enumerate(CUBE[:4], 1):
        ops.node(i, float(x), float(y), 0.0)
        ops.fix(i, 0 if x else 1, 0 if y else 1, 1, 1, 1, 1)
        ops.mass(i, 1.0e-3, 1.0e-3, 0.0, 0.0, 0.0, 0.0)
    ops.element(element, 1, 1, 2, 3, 4, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)


def _shell_analysis(ops, integrator, tol=1.0e-10):
    ops.constraints("Transformation")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", tol, 30, 0)
    ops.algorithm("Newton")
    ops.integrator(*integrator)
    ops.analysis("Static")


def _axial(ops):
    f = ops.eleForce(1)
    return f[6] + f[12]


def _reaction(ops):
    ops.reactions()
    return -ops.nodeReaction(1, 1) - ops.nodeReaction(4, 1)


def shell_forces(ops, element, clock, folder, nsteps=15, concrete=None):
    """`shell` stretched past cracking in equal LoadControl steps. Returns the axial force of the last converged step
    read in every way there is: right after the step, after a load applied at another time and taken back, after a
    refused step, and restored from a database, into an empty model and once more over the live one."""
    import os

    shell(ops, element, clock, concrete)
    for d in (2, 3):
        ops.sp(d, 1, UNIT["concrete3d"])
    files = [os.path.join(folder, f"{element}_{clock}_{k}.out") for k in ("ele", "node")]
    ops.recorder("Element", "-file", files[0], "-ele", 1, "force")
    ops.recorder("Node", "-file", files[1], "-node", 1, 4, "-dof", 1, "reaction")
    _shell_analysis(ops, ("LoadControl", 1.0))
    assert ops.analyze(nsteps) == 0
    out = {"eleForce": _axial(ops), "reactions": _reaction(ops)}
    ops.remove("recorders")
    rows = [[float(v) for v in open(f).read().split("\n")[nsteps - 1].split()] for f in files]
    out["element recorder"], out["reaction recorder"] = rows[0][6] + rows[0][12], -sum(rows[1])
    if element != "ASDShellQ4":                           # that one keeps the forces of the probe in update()
        ops.ladrunoTrialResidualNorm(nsteps - 0.5)
        out["eleForce after a load probe"], out["reactions after a load probe"] = _axial(ops), _reaction(ops)
    ops.test("NormDispIncr", 1.0e-30, 1, 0)
    assert ops.analyze(1) != 0
    out["eleForce after a refused step"], out["reactions after a refused step"] = _axial(ops), _reaction(ops)
    db = os.path.join(folder, f"{element}_{clock}_db")
    ops.database("File", db)
    ops.save(1)
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.database("File", db)
    for k in ("a restore", "a second restore"):
        ops.restore(1)
        out[f"eleForce after {k}"], out[f"reactions after {k}"] = _axial(ops), _reaction(ops)
    ops.loadConst("-time", 0.0)
    out["eleForce after loadConst"] = _axial(ops)
    ops.wipe()
    return out


def _shell_dc(ops, element, clock, concrete, p):
    shell(ops, element, clock, concrete)
    ops.equalDOF(2, 3, 1)
    ops.load(2, p, 0.0, 0.0, 0.0, 0.0, 0.0)
    _shell_analysis(ops, ("DisplacementControl", 2, 1, UNIT["concrete3d"]))


def shell_dc(ops, element, clock, eigen_at=None, nsteps=18, concrete=None):
    """`shell` pushed by DisplacementControl. `eigen_at`: ask for one eigenvalue after that step; the first call makes
    the integrator rebuild its reference load at the committed state. Rows: iterations, eleForce, reaction. Last,
    after a loadConst, the force in a response-spectrum mode of zero amplitude imposed about the committed state."""
    _shell_dc(ops, element, clock, concrete, 1.0)
    rows = []
    for i in range(1, nsteps + 1):
        assert ops.analyze(1) == 0, (element, clock, i)
        its = ops.testIter()
        if i == eigen_at:
            ops.eigen("-fullGenLapack", 1)
        rows.append([its, _axial(ops), _reaction(ops)])
    ops.loadConst("-time", 0.0)
    ops.eigen("-fullGenLapack", 1)
    ops.modalProperties("-unorm")
    ops.responseSpectrumAnalysis(1, "-Tn", 0.0, 100.0, "-Sa", 1.0e-14, 1.0e-14, "-mode", 1, "-increment")
    mode = _axial(ops)
    ops.wipe()
    return rows, mode


def after_an_eigen(ops, element, clock, p, concrete=None):
    """15 steps as in `shell_dc` with the reference load `p`, then `eigen`, then one LoadControl pass of size 0. To form
    its reference load, the integrator adds 1 to the load factor and takes it away again. That comes back exactly for
    p = 1 (a load factor of about 4) and not for p = 1000 (0.004). The sides are held: free ones carry a stress of about
    0, whose sign is round-off and decides the lowest mode of this shell (#1415)."""
    _shell_dc(ops, element, clock, concrete, p)
    for i in (3, 4):
        ops.fix(i, 0, 1, 0, 0, 0, 0)
    assert ops.analyze(15) == 0
    out = {"force before": _axial(ops)}
    t = ops.getTime()
    out["eigenvalue"] = ops.eigen("-fullGenLapack", 1)[0]
    out["time shift"] = ops.getTime() - t
    out["force after"] = _axial(ops)
    u = ops.nodeDisp(2, 1)
    ops.integrator("LoadControl", 0.0)
    assert ops.analyze(1) == 0
    out["u, held / before"] = ops.nodeDisp(2, 1) / u
    ops.wipe()
    return out


def zero_control_step(ops, element, clock):
    """Load factor before and after a DisplacementControl step of size 0."""
    _shell_dc(ops, element, clock, None, 1.0)
    assert ops.analyze(15) == 0
    before = ops.getTime()
    ops.integrator("DisplacementControl", 2, 1, 0.0)
    assert ops.analyze(1) == 0
    after = ops.getTime()
    ops.wipe()
    return before, after


# Integrators whose no-flag ratio is 1 inside every step of a constant size, and the time at which they evaluate the
# materials, in steps. KRAlphaExplicit_TP and the starter of CentralDifferenceLadruno also form the unbalance at the
# old time, where that ratio is 0.
TRANSIENT = {
    "Newmark": (1.0, "Newmark", 0.5, 0.25),
    "HHT": (0.9, "HHT", 0.9),
    "HHT_TP": (1.0, "HHT_TP", 0.9),
    "KRAlphaExplicit": (2.0 / 3.0, "KRAlphaExplicit", 0.5),
    "KRAlphaExplicit_TP": (1.0, "KRAlphaExplicit_TP", 0.5),
    "CentralDifferenceLadruno": (1.0, "CentralDifferenceLadruno"),
}


def transient(ops, clock, integrator, dt=0.01, nsteps=60):
    """An ASDConcrete1D bar beside an elastic one, with a mass and a rising force: 30 static steps into the softening
    branch, then `nsteps` of a transient analysis with the step `dt`. The static steps have the size that makes the
    no-flag ratio 1 in the first transient step too. Rows: displacement, stress, damage."""
    ops.wipe()
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    ops.uniaxialMaterial("ASDConcrete1D", 1, E_C, *LAWS, "-implex", *clock_args(clock))
    ops.uniaxialMaterial("Elastic", 2, 0.5 * E_C)
    ops.node(1, 0.0)
    ops.node(2, 1.0)
    ops.fix(1, 1)
    ops.mass(2, 40.0)
    ops.element("Truss", 1, 1, 2, 1.0, 1)
    ops.element("Truss", 2, 1, 2, 1.0, 2)
    ops.timeSeries("Linear", 1, "-factor", 18.0)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 1.0)
    at, *args = TRANSIENT[integrator]
    _shell_analysis(ops, ("LoadControl", at * dt), 1.0e-13)
    assert ops.analyze(round(30 / at)) == 0
    ops.wipeAnalysis()
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", 1.0e-13, 60, 0)
    explicit = "Explicit" in integrator or "CentralDifference" in integrator
    ops.algorithm("Linear" if explicit else "Newton")
    ops.integrator(*args)
    ops.analysis("Transient")
    rows = []
    for _ in range(nsteps):
        assert ops.analyze(1, dt) == 0, (integrator, clock)
        rows.append([ops.nodeDisp(2, 1)] + resp(ops, "concrete1d", "stress") + resp(ops, "concrete1d", "damage"))
    ops.wipe()
    return rows


def tester_curve(ops, clock):
    """An ASDSteel1D bar yields in a model; then, without a wipe, the material tester runs the same law."""
    _sp_series(ops, "steel1d", clock)
    assert ops.analyze(8) == 0
    ops.uniaxialMaterial("ASDSteel1D", 7, *STEEL, "-implex", *clock_args(clock))
    ops.testUniaxialMaterial(7)
    out = []
    for k in range(1, 16):
        ops.setStrain(k * UNIT["steel1d"])
        out.append(ops.getStress())
    ops.wipe()
    return out


def nd_tester_curve(ops, clock):
    """The same with ASDConcrete3D and NDTest."""
    point(ops, "concrete3d", clock)
    assert ops.analyze(8) == 0
    ops.nDMaterial("ASDConcrete3D", 7, E_C, 0.2, *LAWS, "-implex", *clock_args(clock))
    out = []
    for k in range(1, 16):
        ops.NDTest("SetStrain", 7, k * UNIT["concrete3d"], 0.0, 0.0, 0.0, 0.0, 0.0)
        out.append(ops.NDTest("GetStress", 7)[0])
        ops.NDTest("CommitState", 7)
    ops.wipe()
    return out


# One committed step of an elastic truss: the Domain is left with dT = 0.
TCL_ANALYSIS = """model basic -ndm 1 -ndf 1
uniaxialMaterial Elastic 1 1000.0
node 1 0.0; node 2 1.0; fix 1 1; element Truss 1 1 2 1.0 1
timeSeries Linear 1; pattern Plain 1 1 { load 2 1.0 }
constraints Plain; numberer Plain; system FullGeneral; test NormDispIncr 1e-12 30 0; algorithm Newton
integrator LoadControl 1.0; analysis Static; analyze 1
"""
_TCL_STEEL = "uniaxialMaterial ASDSteel1D 7 " + " ".join(map(str, STEEL)) + " -implex @"
_TCL_CONCRETE = f"nDMaterial ASDConcrete3D 7 {E_C} 0.2 " + " ".join(map(str, LAWS)) + " -implex @"
# 15 strain steps in each Tcl tester; @ is the clock option
TCL_TESTERS = {
    "uniaxial": f"""model testUniaxial
{_TCL_STEEL}
uniaxialTest 7
for {{set k 1}} {{$k <= 15}} {{incr k}} {{ strainUniaxialTest [expr $k*5.0e-4]; puts "OUT [stressUniaxialTest]" }}
""",
    "section": f"""model testSection
{_TCL_STEEL}
section Uniaxial 1 7 P
sectionTest 1
for {{set k 1}} {{$k <= 15}} {{incr k}} {{ strainSectionTest [expr $k*5.0e-4]; puts "OUT [lindex [stressSectionTest] 0]" }}
""",
    # every second call commits: the stress is read at the trial
    "planestress": f"""model testPlaneStress 2
{_TCL_CONCRETE}
setMaterial 7
for {{set k 1}} {{$k <= 15}} {{incr k}} {{
  setStrain [expr $k*2.0e-5] 0.0 0.0; puts "OUT [lindex [getStress] 0]"; setStrain [expr $k*2.0e-5] 0.0 0.0
}}
""",
    "nd": f"""model testNDMaterial
{_TCL_CONCRETE}
ndTest material 7 ThreeDimensional
for {{set k 1}} {{$k <= 15}} {{incr k}} {{
  ndTest strain [expr $k*2.0e-5] 0.0 0.0 0.0 0.0 0.0; puts "OUT [lindex [ndTest getStress] 0]"; ndTest commit
}}
puts "COMMITTED [lindex [ndTest getStress] 0]"
ndTest revert
puts "REVERTED [lindex [ndTest getStress] 0]"
""",
}


def sp_series(ops, mat, clock, sched, *, implex=True):
    """`series` with the spring end driven by an imposed displacement under LoadControl. Rows [u2, stress,
    implexError]."""
    _sp_series(ops, mat, clock, implex)
    rows = []
    for i, d in enumerate(sched):
        ops.integrator("LoadControl", d)
        assert ops.analyze(1) == 0, (mat, clock, d, i)
        rows.append([ops.nodeDisp(2, 1), resp(ops, mat, "stress")[0]]
                    + ([resp(ops, mat, "implexError")[0]] if implex else [0.0]))
    ops.wipe()
    return rows


CASES = MATS + ("wall", "wall_asdsteel")


def flag_works(ops):
    """Does `-implexClock step` change a result on this build? False on one that does not know the flag."""
    try:
        on = run_point(ops, "concrete1d", "step", CUT)
    except Exception:
        return False
    return on != run_point(ops, "concrete1d", None, CUT)


def case_digest(ops, case, threads=1, clock=None):
    if case == "wall":
        return wall(ops, clock, threads=threads)["digest"]
    if case == "wall_asdsteel":
        return wall(ops, clock, threads=threads, rebar="asd")["digest"]
    if case == "wall_native":        # WP-260s
        return wall(ops, clock, threads=threads, extra=("-nativePlaneStress",))["digest"]
    assert clock is None
    return point_digest(ops, case)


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
