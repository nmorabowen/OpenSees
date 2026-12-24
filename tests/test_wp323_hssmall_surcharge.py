"""WP-323: LadrunoHSSmall load cycles keep their small-strain stiffness after a surcharge.

The overlay measured the strain history by the norm of the whole history tensor, so the strain of a surcharge
counted in full against a later shear in another direction. Small cycles then ran at Gur (after 50 kPa on a K0
state: 0.33 G0 for 0.96 G0). Since WP-323 the history is read in the axes of the strain increment (Benz 2007,
App. A; PLAXIS Material Models 2026.1, Eq. 7-4, p. 85). The kernel itself is checked in
tests/test_wp323_hssmall_axis_history_cpp.py; here is the engine:

  * one element: loops of +-1e-5 after a surcharge of 0 to 100 kPa, OCR 1 and 4;
  * a published PLAXIS curve: Eman (2025, MSc thesis, TU Delft), Fig. 5.11a, original HSsmall model: simple shear
    after a triaxial load and unload, with and without small stress cycles;
  * a strip footing with load cycles on ground that carries a surcharge, and a vertical face released after a
    surcharge of 200 kPa;
  * proportional paths, on which the rule changes nothing;
  * a 3D body, KrylovNewton, IMPL-EX, plane stress with IMPL-EX and a database restore in the middle of cycles.

Bars were fixed before the first run, except the footing: its first gate (plain Newton at 50 and 100 kPa) passed, but a
wider scan showed that this is not general, so it was replaced by the line search at four surcharges. Units kN, m, kPa. Stresses and strains of the element responses are tension
positive.
"""
import json
import math
import os
import tempfile

import numpy as np
import pytest

from _testbed import ops

pytestmark = [pytest.mark.zone_a]

SAND = (30000.0, 30000.0, 90000.0, 0.5)              # E50, Eoed, Eur (pref 100), m
GUR = 90000.0 / 2.4
CUBE = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
PIN = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "wp323_proportional_paths.json")


def _static(test, algorithm=("Newton",), constraints="Transformation", system="FullGeneral"):
    ops.wipeAnalysis()
    ops.constraints(constraints)
    ops.numberer("RCM")
    ops.system(system)
    ops.test(*test)
    ops.algorithm(*algorithm)
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static", "-noWarnings")


def _advance(to, step, halvings=0):
    """LoadControl to time `to` in steps of `step`; a failed step is halved up to `halvings` times. Returns
    (converged steps, failed attempts), or None when the run is lost."""
    ok = failed = level = 0
    while ops.getTime() < to - 1.0e-10:
        ops.integrator("LoadControl", min(step / 2 ** level, to - ops.getTime()))
        if ops.analyze(1) == 0:
            ok += 1
        else:
            failed += 1
            level += 1
            if level > halvings:
                return None
    return ok, failed


def _response(name, ele=1, gp="1"):
    return ops.eleResponse(ele, "material", gp, name)


# ---------------------------------------------------------------------------------------------
# (a) one element: small loops after a surcharge
# ---------------------------------------------------------------------------------------------
def _loops(surcharge, ocr, amplitude=1.0e-5, n=20):
    """A cube at rest under 100 kPa (stage 0, then the flip), a drained surcharge with the sides held, three simple
    shear loops of +-amplitude at constant vertical stress. Returns the secant of the last loop over the present G0."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    ops.nDMaterial("LadrunoHSSmall", 1, *SAND, 1.0, 35.0, 5.0, 3.0 * GUR, 1.0e-4, "-stage", 0, "-OCR", ocr)
    for i, x in enumerate(CUBE, 1):
        ops.node(i, *map(float, x))
        ops.fix(i, 1, 1, 0 if x[2] else 1)
    ops.element("stdBrick", 1, *range(1, 9), 1)
    for i in (6, 7, 8):
        ops.equalDOF(5, i, 3)

    def vertical(tag, q):
        ops.timeSeries("Linear", tag)
        ops.pattern("Plain", tag, tag)
        for i in (5, 6, 7, 8):
            ops.load(i, 0.0, 0.0, -0.25 * q)

    vertical(1, 100.0)
    _static(("NormUnbalance", 1.0e-9, 60, 0))
    assert _advance(1.0, 0.1) is not None
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    ops.loadConst("-time", 0.0)
    if surcharge:
        vertical(2, surcharge)
        assert _advance(1.0, 0.02) is not None
        ops.loadConst("-time", 0.0)
    path = [0.0] + [amplitude * i / n for i in range(1, n + 1)]
    for _ in range(3):
        path += [amplitude * (1.0 - i / n) for i in range(1, 2 * n + 1)]
        path += [amplitude * (i / n - 1.0) for i in range(1, 2 * n + 1)]
    for i in (5, 6, 7, 8):
        ops.remove("sp", i, 1)
    ops.timeSeries("Path", 9, "-dt", 1.0, "-values", *path, path[-1])
    ops.pattern("Plain", 9, 9)
    for i in (5, 6, 7, 8):
        ops.sp(i, 1, 1.0)
    _static(("NormUnbalance", 1.0e-9, 60, 0))
    tau = []
    for k in range(1, len(path)):
        assert ops.analyze(1) == 0, f"surcharge {surcharge}, OCR {ocr}: step {k} of {len(path) - 1}"
        tau.append(_response("stress")[5])
    last = tau[-4 * n:]
    return (max(last) - min(last)) / (2.0 * amplitude) / _response("currentStiffness")[2]


@pytest.mark.parametrize("ocr", [1.0, 4.0])
@pytest.mark.parametrize("surcharge", [0.0, 10.0, 20.0, 50.0, 100.0])
def test_small_loops_keep_g0_after_a_surcharge(surcharge, ocr):
    """Masing's secant at 1e-5 with gamma07 1e-4 is 1 / 1.0385 = 0.963, whatever the surcharge. Before WP-323:
    0.963 / 0.617 / 0.412 / 0.333 / 0.333 (OCR 1) and 0.963 / 0.886 / 0.743 / 0.412 / 0.333 (OCR 4)."""
    g = _loops(surcharge, ocr)
    print(f"surcharge {surcharge:g} kPa, OCR {ocr:g}: G/G0 = {g:.4f}")
    assert abs(g - 0.963) <= 0.005


# ---------------------------------------------------------------------------------------------
# (b) a published PLAXIS curve
# ---------------------------------------------------------------------------------------------
# Eman (2025), Fig. 5.11a, "HSsmall": digitised shear strain at the shear stress (kPa)
EMAN = {"mono": {10.0: 4.328e-4, 20.0: 8.662e-4, 34.5: 14.939e-4, 35.0: 15.17e-4},
        "cycles": {10.0: 2.789e-4, 20.0: 4.023e-4, 34.5: 5.807e-4, 35.0: 5.87e-4}}


def _eman(cycles, n=100):
    """Isotropic 300 -> 100 kPa, q 0 -> 195 -> 0 at constant lateral stress, then simple shear at constant normal
    stresses to 35 kPa; with `cycles`, every 5 kPa an unload-reload of 0.5 kPa. All stresses are applied as tractions
    on a cube that is only held against rigid motion. Returns [(tau, shear strain since the start of the shear)]."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    ops.nDMaterial("LadrunoHSSmall", 1, 20000.0, 20000.0, 60000.0, 0.0, 0.0, 30.0, 0.0, 90000.0, 1.1e-4,
                   "-smallStrainMeasure", "plaxis", "-nu", 0.3, "-Rf", 0.9, "-K0nc", 0.5, "-sig0", 300.0)
    for i, (x, y, z) in enumerate(CUBE, 1):
        ops.node(i, float(x), float(y), float(z))
        ops.fix(i, int(x == 0 and y == 0), int(y == 0), int(z == 0))
    ops.element("stdBrick", 1, *range(1, 9), 1)
    count = [0]

    def tractions(sx, sy, sz, sxy, series):
        count[0] += 1
        ops.timeSeries(series, count[0])
        ops.pattern("Plain", count[0], count[0])
        for i, (x, y, z) in enumerate(CUBE, 1):
            nx, ny, nz = (0.25 if v else -0.25 for v in (x, y, z))
            ops.load(i, sx * nx + sxy * ny, sxy * nx + sy * ny, sz * nz)

    def phase(sx, sy, sz, sxy, steps, record=None):
        tractions(sx, sy, sz, sxy, "Linear")
        assert _advance(1.0, 1.0 / steps, 12) is not None, (sx, sy, sz, sxy)
        ops.loadConst("-time", 0.0)

    tractions(-300.0, -300.0, -300.0, 0.0, "Constant")
    _static(("NormUnbalance", 1.0e-8, 60, 0))
    phase(200.0, 200.0, 200.0, 0.0, 100)
    phase(0.0, -195.0, 0.0, 0.0, 400)
    phase(0.0, 195.0, 0.0, 0.0, 400)
    g0 = _response("strain")[3]
    curve = [(0.0, 0.0)]

    def shear(to, steps):
        now = _response("stress")[3]
        tractions(0.0, 0.0, 0.0, to - now, "Linear")
        for k in range(1, steps + 1):
            assert _advance(k / steps, 1.0 / steps, 12) is not None, (now, to, k)
            curve.append((_response("stress")[3], _response("strain")[3] - g0))
        ops.loadConst("-time", 0.0)

    shear(0.35, 1)
    if cycles:
        for k in range(1, 7):
            for to in (5.0 * k, 5.0 * k - 0.5, 5.0 * k):
                shear(to, n)
        shear(35.0, n)
    else:
        shear(35.0, 4 * n)
    s = _response("stress")
    assert max(abs(s[0] + 100.0), abs(s[1] + 100.0), abs(s[2] + 100.0)) < 1.0e-5, s
    return curve


@pytest.mark.parametrize("case", ["mono", "cycles"])
def test_published_plaxis_curve(case):
    """Within 2 % of the digitised curve at 34.5 and 35 kPa. Without cycles the overlay is used up from the start
    (Gur), before and after WP-323. With cycles PLAXIS recovers the small-strain stiffness at every reversal; before
    WP-323 LadrunoHSSmall did not and gave 14.95e-4 at 34.5 kPa for 5.81e-4."""
    curve = _eman(case == "cycles")
    first = [curve[0]]                       # strain at the first arrival at each stress
    for t, g in curve[1:]:
        if t > first[-1][0] + 1.0e-9:
            first.append((t, g))
    got = np.interp(list(EMAN[case]), [p[0] for p in first], [p[1] for p in first])
    err = [a / b - 1.0 for a, b in zip(got, EMAN[case].values())]
    print(case, " ".join(f"tau {t:g}: {g:.4e} ({100 * e:+.2f} %)" for t, g, e in zip(EMAN[case], got, err)))
    assert max(abs(e) for t, e in zip(EMAN[case], err) if t > 34.0) <= 0.02


# ---------------------------------------------------------------------------------------------
# (c) plane strain decks: 10 x 6 m, 20 x 12 LadrunoQuad bbar, gravity 18 kN/m3 at stage 0, then the flip
# ---------------------------------------------------------------------------------------------
class Deck:
    W, H, NX, NY, GAMMA = 10.0, 6.0, 20, 12, 18.0
    K0 = 1.0 - math.sin(math.radians(35.0))

    def __init__(self, cohesion, face, algorithm=("Newton",), options=()):
        self.face, self.nt = face, 2
        hx, hy = self.W / self.NX, self.H / self.NY
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 2)
        for j in range(self.NY + 1):
            for i in range(self.NX + 1):
                ops.node(self.node(i, j), i * hx, j * hy)
                if j == 0:
                    ops.fix(self.node(i, j), 1, 1)
                elif i == self.NX or (i == 0 and not face):
                    ops.fix(self.node(i, j), 1, 0)
        ops.nDMaterial("LadrunoHSSmall", 77, *SAND, cohesion, 35.0, 5.0, 3.0 * GUR, 1.0e-4, "-nu", 0.2, "-stage", 0,
                       *options)
        self.elements = self.NX * self.NY
        for j in range(self.NY):
            for i in range(self.NX):
                ops.element("LadrunoQuad", j * self.NX + i + 1, self.node(i, j), self.node(i + 1, j),
                            self.node(i + 1, j + 1), self.node(i, j + 1), 77, "-type", "PlaneStrain",
                            "-formulation", "bbar", "-body", 0.0, -self.GAMMA)
        self.path(1, [0, 1, 99], [0, 1, 1])
        ops.eleLoad("-range", 1, self.elements, "-type", "-selfWeight", 0.0, 1.0)
        if face:                          # the K0 traction of the soil taken away on the left
            self.release = [0, 1, 2, 3, 3.2, 3.4, 3.6, 3.8, 4.0, 4.2, 4.4, 4.6, 99]
            self.path(2, self.release, [0, 1, 1] + self.release_values())
            for j in range(self.NY):
                a, b = (self.K0 * self.GAMMA * (self.H - (j + k) * hy) for k in (0, 1))
                ops.load(self.node(0, j), hy * (2 * a + b) / 6, 0.0)
                ops.load(self.node(0, j + 1), hy * (a + 2 * b) / 6, 0.0)
        ops.constraints("Plain")
        ops.numberer("RCM")
        ops.system("UmfPack")
        ops.test("NormUnbalance", 1.0e-4, 25, 0)
        ops.algorithm(*algorithm)
        ops.integrator("LoadControl", 0.25)
        ops.analysis("Static", "-noWarnings")
        assert _advance(1.0, 0.25) == (4, 0)
        ops.updateMaterialStage("-material", 77, "-stage", 1)

    def node(self, i, j):
        return j * (self.NX + 1) + i + 1

    @staticmethod
    def release_values():
        return [0.7] + 4 * [0.8, 0.7] + [0.7]

    @staticmethod
    def path(tag, t, v):
        ops.timeSeries("Path", tag, "-time", *map(float, t), "-values", *map(float, v))
        ops.pattern("Plain", tag, tag)

    def surcharge(self, q):
        """q on the whole surface over t = 1 to 2, with its K0 pressure on a free face."""
        self.path(3, [0, 1, 2, 99], [0, 0, 1, 1])
        self.strip(q, self.NX)
        if self.face:
            self.path(4, self.release, [0, 0, 1] + self.release_values())
            for j in range(self.NY):
                f = self.K0 * q * self.H / self.NY / 2
                ops.load(self.node(0, j), f, 0.0)
                ops.load(self.node(0, j + 1), f, 0.0)
        return _advance(2.0, 0.2)

    def strip(self, q, n):
        f = -q * self.W / self.NX / 2
        for i in range(n):
            ops.load(self.node(i, self.NY), 0.0, f)
            ops.load(self.node(i + 1, self.NY), 0.0, f)


def _footing(surcharge, algorithm=("Newton",), options=()):
    """Four cycles 0-20 kPa on a strip of half width 1 m (5 steps per leg), then 200 kPa in 20 steps. Returns
    (converged steps, failed attempts, settlement under the centre and at the end of the cycles)."""
    d = Deck(1.0, False, algorithm, options)
    ok, failed = 4, 0
    run = d.surcharge(surcharge)
    assert run is not None, f"surcharge {surcharge}"
    ok += run[0]
    failed += run[1]
    t = [0, 2] + [2 + k for k in range(1, 9)] + [14, 99]
    d.path(5, t, [0, 0] + 4 * [0.1, 0.0] + [1, 1])
    d.strip(200.0, 2)
    u0 = ops.nodeDisp(d.node(0, d.NY), 2)
    u = []
    for to, step in ((10.0, 0.2), (14.0, 0.2)):
        run = _advance(to, step)
        if run is None:
            return ok, failed + 1, u
        ok += run[0]
        failed += run[1]
        u.append(1000.0 * (ops.nodeDisp(d.node(0, d.NY), 2) - u0))
    return ok, failed, u


@pytest.mark.parametrize("surcharge", [0.0, 20.0, 50.0, 100.0])
def test_footing_cycles_after_a_surcharge_converge(surcharge):
    """69 load steps with NewtonLineSearch, |R| 1e-4 kN, 25 iterations, no retry: none may fail. Before WP-323 G_sec
    jumped with the direction of the strain increment and all four runs stopped in the first load cycle, with a line
    search or without: at 0, 50 and 100 kPa in the first load leg, at 20 kPa in the first unloading leg. At 50 kPa
    Newton was in an exact 2-cycle (the only run that was traced).

    Plain Newton is run and printed, not asserted. It finishes at 50 and 100 kPa, but at 0 and 20 kPa it stops at the
    first unloading step (the first iterate uses the soft loading tangent and overshoots), and at 100 kPa a change of
    E50 by 1e-6 makes it stop there too."""
    ok, failed, u = _footing(surcharge, ("NewtonLineSearch",))
    print(f"surcharge {surcharge:g}: {ok} steps, {failed} failed, settlement {u} mm")
    plain = _footing(surcharge)
    print(f"plain Newton: {plain[0]} steps, {plain[1]} failed, settlement {plain[2]} mm (steps counted per finished stage)")
    assert (ok, failed) == (69, 0)


def _vertical_face(algorithm, reset, halvings=6):
    """Surcharge 200 kPa behind a vertical face that is held by the K0 traction, then the traction is released to 70 %
    in 20 steps and cycled by 10 %. Returns (time reached, converged steps, failed attempts, crest movement in mm)."""
    d = Deck(10.0, True, algorithm)
    assert d.surcharge(200.0) is not None
    if reset:
        ops.setParameter("-val", 1.0, "-eleRange", 1, d.elements, "resetSmallStrain")
    ok = failed = 0
    for to, step in ((3.0, 0.05), (4.6, 0.05)):
        run = _advance(to, step, halvings)
        if run is None:
            failed = -1
            break
        ok += run[0]
        failed += run[1]
    return ops.getTime(), ok, failed, 1000.0 * ops.nodeDisp(d.node(0, d.NY), 1)


def test_vertical_face_after_a_surcharge():
    """After a surcharge of 200 kPa the history is long and G_sec turns fast with the direction of the increment, so
    plain Newton can stop at the first release step, also with halved steps. NewtonLineSearch with halving finishes;
    so does resetSmallStrain at the new stage (plain Newton), which starts again at G0. The plain run is printed, not
    asserted."""
    line = _vertical_face(("NewtonLineSearch",), False)
    reset = _vertical_face(("Newton",), True)
    plain = _vertical_face(("Newton",), False)
    for name, r in (("line search", line), ("reset, plain Newton", reset), ("plain Newton", plain)):
        print(f"{name}: reached t = {r[0]:.4f} of 4.6, {r[1]} steps, {r[2]} failed attempts, crest {r[3]:.3f} mm")
    assert line[0] == pytest.approx(4.6, abs=1.0e-9)
    assert reset[0] == pytest.approx(4.6, abs=1.0e-9)


# ---------------------------------------------------------------------------------------------
# (d) proportional paths: the rule changes nothing
# ---------------------------------------------------------------------------------------------
def _strain_path(direction, amplitudes, *options, phi=35.0, c=5.0):
    """A cube with every node held, strain = amplitude * direction (xx, yy, zz, xy; tension positive), 20 steps per
    leg. Returns the stresses (6 components every 5 steps)."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    ops.nDMaterial("LadrunoHSSmall", 1, *SAND, c, phi, 0.0 if phi == 0.0 else 5.0, 3.0 * GUR, 1.0e-4, *options)
    for i, x in enumerate(CUBE, 1):
        ops.node(i, *map(float, x))
        ops.fix(i, 1, 1, 1)
    ops.element("stdBrick", 1, *range(1, 9), 1)
    _static(("NormUnbalance", 1.0e-9, 20, 0), constraints="Plain")
    exx, eyy, ezz, gxy = direction
    out, a0 = [], 0.0
    for a in amplitudes:
        for k in range(1, 21):
            s = a0 + (a - a0) * k / 20
            for i, (x, y, z) in enumerate(CUBE, 1):
                ops.setNodeDisp(i, 1, s * (exx * x + gxy * y), "-commit")
                ops.setNodeDisp(i, 2, s * eyy * y, "-commit")
                ops.setNodeDisp(i, 3, s * ezz * z, "-commit")
            assert ops.analyze(1) == 0
            if k % 5 == 0:
                out.append(list(_response("stress")))
        a0 = a
    return out


def _drained_triaxial(*options):
    """Axial strain 0 -> 0.2 % -> 0.15 % -> 0.4 % at constant lateral stress 100 kPa."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    ops.nDMaterial("LadrunoHSSmall", 1, *SAND, 5.0, 35.0, 5.0, 3.0 * GUR, 1.0e-4, "-sig0", 100.0, *options)
    for i, x in enumerate(CUBE, 1):
        ops.node(i, *map(float, x))
        ops.fix(i, *(int(v == 0) for v in x))
    ops.element("stdBrick", 1, *range(1, 9), 1)
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    for i, (x, y, _) in enumerate(CUBE, 1):
        ops.load(i, -25.0 * x, -25.0 * y, 0.0)
    ops.timeSeries("Path", 2, "-time", 0.0, 1.0, 2.0, 3.0, 99.0, "-values", 0.0, 2.0e-3, 1.5e-3, 4.0e-3, 4.0e-3)
    ops.pattern("Plain", 2, 2)
    for i in (5, 6, 7, 8):
        ops.sp(i, 3, -1.0)
    _static(("NormUnbalance", 1.0e-10, 60, 0))
    out = []
    for k in range(1, 13):
        assert _advance(0.25 * k, 0.05) is not None, k
        out.append(list(_response("stress")) + [ops.nodeDisp(7, 1)])
    return out


OED = (0.0, -1.0, 0.0, 0.0)
SHEAR = (0.0, 0.0, 0.0, 1.0)
TRIAXIAL = (0.5, -1.0, 0.5, 0.0)       # constant volume
LEGS = (2.0e-3, 1.0e-3, 3.0e-3)


def proportional_paths():
    """The paths of tests/data/wp323_proportional_paths.json."""
    k0 = ("-sig03", 42.6, 100.0, 42.6)
    out = {}
    for ocr in (1.0, 3.0):
        out[f"oedometer, OCR {ocr:g}"] = _strain_path(OED, LEGS, *k0, "-OCR", ocr)
        out[f"triaxial, constant volume, OCR {ocr:g}"] = _strain_path(TRIAXIAL, LEGS, "-sig0", 100.0, "-OCR", ocr)
        out[f"simple shear, OCR {ocr:g}"] = _strain_path(SHEAR, (1.0e-3, -1.0e-3, 2.0e-3), "-sig0", 100.0, "-OCR", ocr)
        out[f"triaxial, drained, OCR {ocr:g}"] = _drained_triaxial("-OCR", ocr)
    out["simple shear, phi 0"] = _strain_path(SHEAR, (1.0e-3, -1.0e-3, 2.0e-3), "-sig0", 100.0, phi=0.0, c=40.0)
    return out


def test_proportional_paths_are_unchanged():
    """The strain increment keeps its axes and ratios on these paths, so the projected history is the norm of the
    history (round-off apart). The file was written by the engine before WP-323 (ladrunoBuild in it)."""
    with open(PIN, encoding="utf-8") as f:
        old = json.load(f)["paths"]
    new = proportional_paths()
    assert set(new) == set(old)
    worst = 0.0
    for name, rows in old.items():
        a, b = np.array(rows), np.array(new[name])
        dev = np.abs(a[:, :6] - b[:, :6]).max() / np.abs(a[:, :6]).max()
        if a.shape[1] > 6:
            dev = max(dev, np.abs(a[:, 6] - b[:, 6]).max() / np.abs(a[:, 6]).max())
        worst = max(worst, dev)
        print(f"{name}: {dev:.2e}")
        assert dev <= 1.0e-9, name
    assert worst < 1.0e-9


# ---------------------------------------------------------------------------------------------
# where else the material runs: one short check each
# ---------------------------------------------------------------------------------------------
def _block(surcharge=50.0, n=3):
    """n x n x n LadrunoBrick bbar on a fixed base, sides on rollers normal to y; gravity, flip, surcharge, then four
    cycles of a horizontal load of 5 kPa on the top (8 steps per leg). Returns (failed steps, top drift in mm)."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    ops.nDMaterial("LadrunoHSSmall", 1, *SAND, 5.0, 35.0, 5.0, 3.0 * GUR, 1.0e-4, "-stage", 0)

    def node(i, j, k):
        return k * (n + 1) ** 2 + j * (n + 1) + i + 1

    for k in range(n + 1):
        for j in range(n + 1):
            for i in range(n + 1):
                ops.node(node(i, j, k), float(i), float(j), float(k))
                ops.fix(node(i, j, k), int(k == 0), int(k == 0 or j in (0, n)), int(k == 0))
    e = 0
    for k in range(n):
        for j in range(n):
            for i in range(n):
                e += 1
                c = [node(i + a, j + b, k + d) for d in (0, 1) for a, b in ((0, 0), (1, 0), (1, 1), (0, 1))]
                ops.element("LadrunoBrick", e, *c, 1, "-formulation", "bbar")
    for k in range(1, n + 1):             # the two ends move together, as in a wide layer
        for j in range(n + 1):
            ops.equalDOF(node(0, j, k), node(n, j, k), 1, 3)

    def top(tag, fx, fz, series):
        ops.timeSeries(*series)
        ops.pattern("Plain", tag, tag)
        for i in range(n):
            for j in range(n):
                for a, b in ((0, 0), (1, 0), (0, 1), (1, 1)):
                    ops.load(node(i + a, j + b, n), fx / 4, 0.0, fz / 4)

    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for i in range(n):                    # weight of the block, 18 kN/m3
        for j in range(n):
            for k in range(n):
                for a, b, d in CUBE:
                    ops.load(node(i + a, j + b, k + d), 0.0, 0.0, -18.0 / 8)
    _static(("NormUnbalance", 1.0e-6, 25, 0), system="UmfPack")
    assert _advance(1.0, 0.25) is not None
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    ops.loadConst("-time", 0.0)
    top(2, 0.0, -surcharge, ("Linear", 2))
    assert _advance(1.0, 0.1) is not None
    ops.loadConst("-time", 0.0)
    top(3, 5.0, 0.0, ("Path", 3, "-dt", 1.0, "-values", 0.0, 1.0, -1.0, 1.0, -1.0, 1.0, -1.0, 1.0, -1.0, 0.0, 0.0))
    u = []
    for k in range(72):
        ops.integrator("LoadControl", 0.125)
        if ops.analyze(1) != 0:
            return k + 1, u
        u.append(1000.0 * ops.nodeDisp(node(1, 1, n), 1))
    return 0, u


def test_3d_block_with_a_surcharge():
    """72 plain Newton steps, |R| 1e-6 kN, 25 iterations: none fails."""
    failed, u = _block()
    print(f"failed at step {failed} (0 = none), {len(u)} steps, peak drift {max(map(abs, u), default=0.0):.4f} mm")
    assert failed == 0


def test_footing_with_krylov_newton():
    """The footing deck with KrylovNewton: no failed step, the settlements of the line search run within 1e-4."""
    ok, failed, u = _footing(50.0, ("NewtonLineSearch",))
    okk, failedk, uk = _footing(50.0, ("KrylovNewton",))
    print(f"NewtonLineSearch {ok}/{failed} {u}, KrylovNewton {okk}/{failedk} {uk}")
    assert (failed, failedk) == (0, 0) and len(u) == len(uk) == 2
    assert np.abs(np.array(uk) / np.array(u) - 1.0).max() <= 1.0e-4


def _shaken_column(surcharge, *options, reset=False):
    """10 m column of 1 m quads: gravity, flip, surcharge, resetSmallStrain or not, then 0.1 g at 2 Hz for 1 s (Newmark,
    dt 0.005, Rayleigh 2 % at 2 and 10 Hz). Returns (first failed step or 0, peak displacement of the top in mm)."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.nDMaterial("LadrunoHSSmall", 1, *SAND, 1.0, 35.0, 5.0, 3.0 * GUR, 1.0e-4, "-stage", 0, "-rho", 2.0, *options)
    for j in range(11):
        for i in (1, 2):
            ops.node(2 * j + i, float(i - 1), float(j))
    ops.fix(1, 1, 1)
    ops.fix(2, 1, 1)
    for j in range(1, 11):
        ops.equalDOF(2 * j + 1, 2 * j + 2, 1, 2)
        ops.element("quad", j, 2 * j - 1, 2 * j, 2 * j + 2, 2 * j + 1, 1.0, "PlaneStrain", 1, 0.0, 0.0, 0.0, -19.62)
    _static(("NormDispIncr", 1.0e-8, 50, 0), system="UmfPack")
    assert _advance(1.0, 0.1) is not None
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    ops.loadConst("-time", 0.0)
    ops.timeSeries("Linear", 3)
    ops.pattern("Plain", 3, 3)
    ops.load(21, 0.0, -surcharge)
    assert _advance(1.0, 0.05) is not None
    if reset:
        ops.setParameter("-val", 1.0, "-eleRange", 1, 10, "resetSmallStrain")
    ops.loadConst("-time", 0.0)
    ops.wipeAnalysis()
    ops.timeSeries("Trig", 2, 0.0, 1.0, 0.5, "-factor", 0.981)
    ops.pattern("UniformExcitation", 2, 1, "-accel", 2)
    w1, w2 = 4.0 * math.pi, 20.0 * math.pi
    ops.rayleigh(0.04 * w1 * w2 / (w1 + w2), 0.0, 0.0, 0.04 / (w1 + w2))
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.test("NormDispIncr", 1.0e-8, 50, 0)
    ops.algorithm("Newton")
    ops.integrator("Newmark", 0.5, 0.25)
    ops.analysis("Transient", "-noWarnings")
    peak = 0.0
    for k in range(200):
        if ops.analyze(1, 0.005) != 0:
            return k + 1, 1000.0 * peak
        peak = max(peak, abs(ops.nodeDisp(21, 1)))
    return 0, 1000.0 * peak


@pytest.mark.parametrize("surcharge, reset", [(50.0, False), (100.0, True), (200.0, True)])
def test_shaken_column_with_implex(surcharge, reset):
    """IMPL-EX runs all 200 steps and its peak drift is within 15 % of the implicit run's: after 50 kPa, and after 100
    and 200 kPa with resetSmallStrain before the shaking.

    Without the reset the two larger surcharges are a known limit, printed and not asserted: the peak was 19 and 27 %
    lower than the implicit one, and at 200 kPa half the step gave 47 %. IMPL-EX leaves out the correction of the last
    static step. In the first dynamic steps the column then stretches by 1e-11 to 3e-10, which is a reversal for the
    published rule: the static strain is cleared at once, in the implicit run only after the first pulse."""
    fail, peak = _shaken_column(surcharge, reset=reset)
    fail_x, peak_x = _shaken_column(surcharge, "-implex", reset=reset)
    print(f"implicit: failed step {fail}, peak {peak:.3f} mm; -implex: failed step {fail_x}, peak {peak_x:.3f} mm")
    if reset:
        kept = _shaken_column(surcharge)[1], _shaken_column(surcharge, "-implex")[1]
        print(f"without the reset: implicit {kept[0]:.3f} mm, -implex {kept[1]:.3f} mm ({kept[1] / kept[0] - 1.0:+.0%})")
    assert (fail, fail_x) == (0, 0)
    assert abs(peak_x / peak - 1.0) <= 0.15


def _membrane_path(rng, size, bias, steps, p0, ocr, *options):
    """A PlaneStress quad with every node held; the strain increment changes every six steps: `size` in all, uniform in
    +-1 plus `bias` in xx and yy, engineering shear doubled (tension positive). Returns the step that failed, or None."""
    xy = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.nDMaterial("LadrunoHSSmall", 1, *SAND, 5.0, 35.0, 5.0, 3.0 * GUR, 1.0e-4, "-sig0", p0, "-OCR", ocr, *options)
    for i, (x, y) in enumerate(xy, 1):
        ops.node(i, x, y)
        ops.fix(i, 1, 1)
    ops.element("quad", 1, 1, 2, 3, 4, 1.0, "PlaneStress", 1)
    _static(("NormDispIncr", 1.0e-10, 20, 0), constraints="Plain")
    e = np.zeros(3)
    for k in range(steps):
        if k % 6 == 0:
            d = size / 6 * (rng.uniform(-1.0, 1.0, 3) + np.array([bias, bias, 0.0])) * np.array([1.0, 1.0, 2.0])
        e += d
        for i, (x, y) in enumerate(xy, 1):
            ops.setNodeDisp(i, 1, e[0] * x + e[2] * y, "-commit")
            ops.setNodeDisp(i, 2, e[1] * y, "-commit")
        if ops.analyze(1) != 0:
            return k
    return None


def test_plane_stress_with_implex():
    """12 random membrane strain paths (30 steps each, up to 1e-3, biased to compression) on a PlaneStress quad with
    -implex. The sigma_33 iteration must find its root in every step. Since WP-323 it uses the exact slope and a
    bracket: with the slope of the elastic law alone most such paths stop, because G_sec depends on the direction of
    the increment."""
    rng = np.random.default_rng(323)
    lost = []
    for n in range(12):
        size = 10.0 ** rng.uniform(-4.0, -3.0)
        k = _membrane_path(rng, size, -0.5, 30, 100.0, 2.0, "-implex")
        if k is not None:
            lost.append((n, k))
    print("lost (path, step):", lost)
    assert not lost


def test_plane_stress_implicit_near_failure():
    """The same iteration in the implicit form: 40 random paths of 60 steps that drift to extension, start 20 to 200 kPa
    in the plane, OCR 1 to 4. The states reach failure and the tension cut-off, where plain Newton can cycle. Since
    WP-323 HSsmall goes on with a bracket after 25 iterations: no path may stop. With plain Newton alone this engine
    lost paths 71, 86 and 91, and 19 of 400 in all (plain LadrunoHS: 1 of 400)."""
    lost = []
    for n in range(52, 92):
        rng = np.random.default_rng(323000 + n)
        p0, size = 20.0 * 10.0 ** rng.uniform(0.0, 1.0), 10.0 ** rng.uniform(-4.15, -2.85)
        k = _membrane_path(rng, size, 0.5 * (n % 3), 60, p0, 1.0 + n % 4)
        if k is not None:
            lost.append((n, k))
    print("lost (path, step):", lost)
    assert not lost


def test_database_restore_in_the_middle_of_a_cycle():
    """Surcharge strain, then shear loops, on a cube whose nodes are held: saved in the third leg, restored into a new
    model and continued. The stresses are those of the uninterrupted run (1e-9; H is symmetrised to round-off)."""
    legs = [(0.0, -1.0e-3 * k / 10) for k in range(1, 11)]
    turns = (0.0, 1.0e-5, -1.0e-5, 1.2e-5, -1.2e-5)
    for a, b in zip(turns, turns[1:]):
        legs += [(a + (b - a) * k / 10, -1.0e-3) for k in range(1, 11)]
    cut = 35                                # the middle of the third shear leg

    def model():
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 3)
        ops.nDMaterial("LadrunoHSSmall", 1, *SAND, 5.0, 35.0, 5.0, 3.0 * GUR, 1.0e-4, "-sig03", 42.6, 100.0, 42.6)
        for i, x in enumerate(CUBE, 1):
            ops.node(i, *map(float, x))
            ops.fix(i, 1, 1, 1)
        ops.element("stdBrick", 1, *range(1, 9), 1)
        _static(("NormUnbalance", 1.0e-9, 20, 0), constraints="Plain")

    def run(points):
        out = []
        for g, eyy in points:
            for i, (_, y, _) in enumerate(CUBE, 1):
                ops.setNodeDisp(i, 1, g * y, "-commit")
                ops.setNodeDisp(i, 2, eyy * y, "-commit")
                ops.setNodeDisp(i, 3, 0.0, "-commit")
            assert ops.analyze(1) == 0
            out.append(list(_response("stress")) + list(_response("smallStrainState")))
        return np.array(out)

    model()
    whole = run(legs)
    with tempfile.TemporaryDirectory(prefix="ladruno_wp323_", ignore_cleanup_errors=True) as td:
        db = os.path.join(td, "wp323")
        model()
        run(legs[:cut])
        ops.database("File", db)
        ops.save(1)
        model()
        ops.database("File", db)
        ops.restore(1)
        rest = run(legs[cut:])
        ops.wipe()
    dev = np.abs(rest[:, :6] - whole[cut:, :6]).max() / np.abs(whole[:, :6]).max()
    dev_h = np.abs(rest[:, 6:8] - whole[cut:, 6:8]).max() / np.abs(whole[:, 6:8]).max()
    print(f"restored against uninterrupted: stress {dev:.1e}, history {dev_h:.1e}")
    assert dev <= 1.0e-9 and dev_h <= 1.0e-9
