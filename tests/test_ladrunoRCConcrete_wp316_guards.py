"""LadrunoRCConcrete (classTag 33015) -- WP-316: the defaults that gave wrong answers silently.

* ``-tensStiff`` without ``-crackGate`` takes the damage gate. The strain gate reads the TOTAL
  principal strain, so Poisson expansion opened the tension-stiffening floor in concrete that had
  never cracked: a plane-stress point in uniaxial compression lost equilibrium at half of fc, and a
  lightly reinforced wall panel under axial load lost it, or left its branch, at the first crack.
* The onset scale of the damage gate is taken where the crack opens inside the step, not at the end
  of the step, where the softened stress froze a scale that fell with the step size.
  The kernel gate of that is tests/_testbed/rc_onset_gpp.cpp (oracle, held axial load, IMPL-EX).
* ``-interlock`` needs a crack spacing. The old fallback was 1.0 length unit.
* ``-autoRegularization`` on an element too large to keep the fracture energy says so, once per tag
  and branch.

Some tests pass without the change on purpose: the published-peak panels (they must not move), the
accepted cases (what must stay legal or silent, -crackGate strain included), the held lateral tension
with the damage gate (it ran before; an earlier version of the interior onset broke it), and
test_implex_tension_stiffening_follows_the_implicit_material, which only guards the IMPL-EX commit
against a regression. Everything else fails on the code before WP-316.

The panels are Vecchio & Collins (1986) PV19 / PV20 / PV27 in the deployment path: one ASDShellQ4 +
LayeredShell (4 concrete layers, one x and one y PlateRebar layer per face), affine boundary, the
average normal stresses zero (or a held axial stress). The reference peaks are the ones the guide
publishes (section 5.1). N, mm, MPa.
"""
import math
import os
import re
import shutil
import subprocess
import tempfile

import pytest
from _cxx import cxx_runtime_flags  # WP-199: static GCC runtime on Windows
from _testbed import ops

pytestmark = [pytest.mark.zone_a]

E, NU, KC = 30000.0, 0.2, 2.0 / 3.0
CE, CS, CD = [0.0, 0.0007, 0.0020, 0.0100], [0.0, 24.0, 30.0, 5.0], [0.0, 0.0, 0.25, 1.0 - 5.0 / 45.0]
TE, TS, TD = [0.0, 0.0001, 0.0010], [0.0, 3.0, 0.5], [0.0, 0.0, 1.0 - 0.5 / 5.0]
FC = max(CS)
QUAD = {1: (0, 0), 2: (1, 0), 3: (1, 1), 4: (0, 1)}


def _rc(tag, *flags, te=TE, ts=TS, td=TD):
    ops.nDMaterial("LadrunoRCConcrete", tag, E, NU, "-Ce", *CE, "-Cs", *CS, "-Cd", *CD,
                   "-Te", *te, "-Ts", *ts, "-Td", *td, "-Kc", KC, *flags)


# --------------------------------------------------------------------- one plane-stress quad, uniaxial
def _uniaxial(flags, eps, nsteps, size=1.0, rho=0.0, **backbone):
    """Uniaxial stress along y (x free, optional smeared x steel). [(eps_y, sig_y)], converged?"""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    for n, (x, y) in QUAD.items():
        ops.node(n, size * x, size * y)
        ops.fix(n, int(x == 0), int(y == 0))
    _rc(1, *flags, **backbone)
    ops.element("quad", 1, 1, 2, 3, 4, 1.0, "PlaneStress", 1)
    if rho:
        ops.uniaxialMaterial("Elastic", 5, 2.0e5)
        ops.element("Truss", 2, 1, 2, 0.5 * rho * size, 5)
        ops.element("Truss", 3, 4, 3, 0.5 * rho * size, 5)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for n in (3, 4):
        ops.sp(n, 2, eps * size)
    ops.constraints("Transformation")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", 1.0e-10 * size, 60, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0 / nsteps)
    ops.analysis("Static")
    out = []
    for k in range(nsteps):
        if ops.analyze(1) != 0:
            return out, False
        out.append((eps * (k + 1) / nsteps, ops.eleResponse(1, "material", 1, "stress")[1]))
    return out, True


@pytest.mark.t1
@pytest.mark.parametrize("rho", [0.0, 0.02])
@pytest.mark.parametrize("mode", ["vc", "cm"])
def test_tensstiff_default_leaves_uniaxial_compression_alone(mode, rho):
    """No crack forms in uniaxial compression, so -tensStiff must not change it: same stress as
    without the flag, up to fc. (Strain gate: no equilibrium past ~0.5 fc.)"""
    off, ok_off = _uniaxial([], -2.0e-3, 80, rho=rho)
    on, ok_on = _uniaxial(["-tensStiff", mode], -2.0e-3, 80, rho=rho)
    assert ok_off
    assert ok_on, f"lost equilibrium at {on[-1][1]:.2f} MPa (fc = {FC})"
    assert -on[-1][1] > 0.99 * FC
    assert max(abs(a[1] - b[1]) for a, b in zip(on, off)) < 1.0e-9 * FC


@pytest.mark.t1
@pytest.mark.parametrize("gate", [[], ["-crackGate", "damage"]], ids=["default", "damage"])
@pytest.mark.parametrize("lat", [0.1, 0.5, 1.2])
def test_plain_newton_passes_the_first_crack_under_a_held_tension(lat, gate):
    """Lateral tension held as a load, then compression along y: the point cracks with a scale s < 1. The
    tangent of the opening step took s as constant (K_xx < 0 where the slope is ~E): Newton cycled at
    every step size, with a root right there. The 0.5 % of lateral bars came with WP-321: without bars a cracked
    point cannot hold the tension, and it did so only because the floor kept the crack at its first width."""
    for nsteps in (16, 64):
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 2)
        for n, (x, y) in QUAD.items():
            ops.node(n, x, y)
            ops.fix(n, int(x == 0), int(y == 0))
        _rc(1, "-tensStiff", "vc", "-tensStiffC", 200.0, *gate)
        ops.element("quad", 1, 1, 2, 3, 4, 1.0, "PlaneStress", 1)
        ops.uniaxialMaterial("Elastic", 5, 2.0e5)
        ops.element("Truss", 2, 1, 2, 0.5 * 0.005, 5)
        ops.element("Truss", 3, 4, 3, 0.5 * 0.005, 5)
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        for n in (2, 3):
            ops.load(n, 0.5 * lat, 0.0)
        ops.constraints("Transformation")
        ops.numberer("Plain")
        ops.system("FullGeneral")
        ops.test("NormDispIncr", 1.0e-10, 60, 0)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0)
        ops.analysis("Static")
        assert ops.analyze(1) == 0
        ops.loadConst("-time", 0.0)
        ops.timeSeries("Linear", 2)
        ops.pattern("Plain", 2, 2)
        for n in (3, 4):
            ops.sp(n, 2, -1.6e-3)
        ops.integrator("LoadControl", 1.0 / nsteps)
        for k in range(nsteps):
            assert ops.analyze(1) == 0, f"{nsteps} steps: stopped at eps_y = {-1.6e-3 * (k + 1) / nsteps:.2e}"
        bars = 0.005 * 2.0e5 * ops.nodeDisp(2, 1)
        assert ops.eleResponse(1, "material", 1, "stress")[0] + bars == pytest.approx(lat, abs=1.0e-5)


@pytest.mark.parametrize("flags, warned", [
    (["-crackStrain", 2.0e-4], True), (["-crackStrain", 1.2e-4], False), ([], False),
    (["-crackStrain", 1.0e-3, "-crackGate", "strain"], False),
    (["-crackStrain", 1.0e-3, "-crackGate", "damage"], False)])
def test_a_late_crack_strain_with_the_default_gate_is_reported(flags, warned, capfd):
    """The damage gate opens the floor at -crackStrain when that comes after the peak, on a stress that has
    softened: far past ft/E (1e-4 here) the tension stiffening is gone. The strain gate kept it."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    capfd.readouterr()
    _rc(1, "-tensStiff", "vc", *flags)
    assert ("times ft/E" in capfd.readouterr().err) == warned


def test_explicit_strain_gate_is_still_selectable():
    """-crackGate strain keeps the documented old behaviour (guide 5.2): the choice is honoured."""
    out, ok = _uniaxial(["-tensStiff", "vc", "-crackGate", "strain"], -2.0e-3, 80)
    assert not ok and -out[-1][1] < 0.6 * FC


# ------------------------------------------------------------------------------------ PV shear panels
# fc, eps_c0, rho_x, fy_x, rho_y, fy_y (Vecchio & Collins 1986, Table 1)
PV = {"PV19": (19.0, 2.2e-3, 0.0179, 458.0, 0.0071, 299.0),
      "PV20": (19.6, 1.8e-3, 0.0179, 460.0, 0.0089, 297.0),
      "PV27": (20.5, 1.9e-3, 0.0179, 442.0, 0.0179, 442.0)}
L_PANEL, T_PANEL = 890.0, 70.0
MCFT = ["-beta", "-lublinerReduced", "-tensStiff", "vc", "-tensStiffC", 200.0]
# published peaks (guide 5.1): nu kept, and -crackedNu 0
PUBLISHED = {("PV19", "nu"): 3.71, ("PV20", "nu"): 4.25, ("PV27", "nu"): 5.93,
             ("PV19", "nu0"): 4.08, ("PV20", "nu0"): 4.62, ("PV27", "nu0"): 6.41}


def _curves(fc, ec0, lch=L_PANEL / 2.0):
    """The -fc backbones of ASDConcrete3D (6-point tension, 13-point compression), as the published
    panels used them: E = 2 fc/ec0, ft = 0.33 sqrt(fc), Gf = 0.073 fc^0.18, Gc = 2 Gf (fc/ft)^2."""
    e, ft = 2.0 * fc / ec0, 0.33 * math.sqrt(fc)
    gf = 0.073 * fc ** 0.18
    gc = 2.0 * gf * (fc / ft) ** 2

    def damage(x, y, pl):
        return [0.0 if i < 2 else max(0.0, 1.0 - s / ((a - min(p, a - s / e)) * e))
                for i, (a, s, p) in enumerate(zip(x, y, pl))]

    ep, w = 0.5 * ft / e, gf / lch / ft
    e2, e3 = w + 0.2 * ft / e + ep, 5.0 * w + 1.0e-3 * ft / e + ep
    te = [0.0, 0.9 * ft / e, 1.5 * ft / e, e2, e3, 10.0 * e3]
    ts = [0.0, 0.9 * ft, ft, 0.2 * ft, 1.0e-3 * ft, 1.0e-3 * ft]
    td = damage(te, ts, [0.0, 0.0, ep, 0.9 * e2, 0.8 * e3, 0.8 * e3])

    c0, c1 = 0.5 * fc / e, fc / e
    ce, cs, pl = [0.0, c0], [0.0, 0.5 * fc], [0.0, 0.0]
    for i in range(1, 10):                                   # quadratic Bezier up to the peak
        x = c0 + i * (ec0 - c0) / 9.0
        a, b = c0 - 2.0 * c1 + ec0, 2.0 * (c1 - c0)
        u = (x - c0) / b if abs(a) < 1.0e-12 else (math.sqrt(b * b - 4.0 * a * (c0 - x)) - b) / (2.0 * a)
        ce.append(x)
        cs.append(0.5 * fc * (1.0 + 2.0 * u - u * u))
        pl.append(pl[-1] + 0.7 * (x - pl[-1]))
    g1 = 0.5 * fc * (ec0 - ((ec0 - c1) * 0.4 + c1))
    er = ec0 + 2.0 * max(0.01 * g1, gc / lch - g1) / (1.1 * fc)
    ce += [er, er + c0]
    cs += [0.1 * fc, 0.1 * fc]
    pl += [pl[-1] + 0.7 * (er - pl[-1])] * 2
    return e, (te, ts, td), (ce, cs, damage(ce, cs, pl))


def _panel(name, flags, nsteps, gmax=0.012, axial=0.0, rho=None):
    """Shear strain ramped to gmax (after a held axial stress on y, if any). [(gamma, tau)], ok?"""
    fc, ec0, rx, fyx, ry, fyy = PV[name]
    if rho is not None:
        rx = ry = rho
    e, (te, ts, td), (ce, cs, cd) = _curves(fc, ec0)
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    for n, (x, y) in QUAD.items():
        ops.node(n, L_PANEL * x, L_PANEL * y, 0.0)
        ops.fix(n, int(n == 1), int(n == 1), 1, 1, 1, 0)
    ops.nDMaterial("LadrunoRCConcrete", 1, e, NU, "-Ce", *ce, "-Cs", *cs, "-Cd", *cd,
                   "-Te", *te, "-Ts", *ts, "-Td", *td, *flags)
    ops.uniaxialMaterial("Steel02", 2, fyx, 2.0e5, 0.001, 20.0, 0.925, 0.15)
    ops.uniaxialMaterial("Steel02", 3, fyy, 2.0e5, 0.001, 20.0, 0.925, 0.15)
    ops.nDMaterial("PlateRebar", 4, 2, 0.0)
    ops.nDMaterial("PlateRebar", 5, 3, 90.0)
    tx, ty = 0.5 * rx * T_PANEL, 0.5 * ry * T_PANEL
    tc = (T_PANEL - 2.0 * (tx + ty)) / 4.0
    ops.section("LayeredShell", 1, 8, 1, tc, 4, tx, 5, ty, 1, tc, 1, tc, 5, ty, 4, tx, 1, tc)
    ops.element("ASDShellQ4", 1, 1, 2, 3, 4, 1)
    for dof in (1, 2):                                       # affine: u(3) = u(2) + u(4)
        ops.equationConstraint(3, dof, 1.0, 2, dof, -1.0, 4, dof, -1.0)
    ops.constraints("Penalty", 1.0e12, 1.0e12)
    ops.numberer("RCM")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", 1.0e-6, 60, 0)
    ops.algorithm("Newton")
    if axial:
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(4, 0.0, axial * L_PANEL * T_PANEL, 0.0, 0.0, 0.0, 0.0)
        for n, dof in ((2, 2), (4, 1)):
            ops.sp(n, dof, 0.0)
        ops.integrator("LoadControl", 1.0 / 20)
        ops.analysis("Static")
        for _ in range(20):
            if ops.analyze(1) != 0:
                return [(0.0, 0.0)], False
        ops.loadConst("-time", 0.0)
        ops.remove("sp", 2, 2, 1)
        ops.remove("sp", 4, 1, 1)
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    ops.sp(2, 2, 0.5 * gmax * L_PANEL)
    ops.sp(4, 1, 0.5 * gmax * L_PANEL)
    ops.integrator("LoadControl", 1.0 / nsteps)
    ops.analysis("Static")
    out = []
    for k in range(nsteps):
        rc = ops.analyze(1)
        for alg in (("KrylovNewton",), ("NewtonLineSearch",), ("ModifiedNewton", "-initial")):
            if rc == 0:
                break
            ops.algorithm(*alg)
            rc = ops.analyze(1)
            ops.algorithm("Newton")
        if rc != 0:
            return out, False
        s = ops.eleResponse(1, "stresses")
        out.append((gmax * (k + 1) / nsteps, sum(s[8 * g + 2] for g in range(4)) / 4.0 / T_PANEL))
    return out, True


@pytest.mark.parametrize("name", sorted(PV))
@pytest.mark.parametrize("nu", ["nu", "nu0"])
def test_published_panel_peaks_do_not_move(name, nu):
    """The new default against the published peaks and against the old (strain) gate."""
    flags = MCFT + (["-crackedNu", 0.0] if nu == "nu0" else [])
    new, ok = _panel(name, flags, 240)
    old, ok_old = _panel(name, flags + ["-crackGate", "strain"], 240)
    assert ok and ok_old, (new[-1:], old[-1:])
    pk, pk_old = max(t for _, t in new), max(t for _, t in old)
    assert pk == pytest.approx(pk_old, rel=3.0e-3), (pk, pk_old)
    assert pk == pytest.approx(PUBLISHED[name, nu], rel=5.0e-3), pk


@pytest.mark.parametrize("name", ["PV19", "PV27"])
def test_damage_gate_onset_does_not_depend_on_the_step_size(name):
    """Same panel, damage gate, 60 against 240 steps. The onset scale is frozen for the rest of the
    run, so reading it from the softened end of a coarse step lost up to 13 % of the peak."""
    flags = MCFT + ["-crackedNu", 0.0, "-crackGate", "damage"]
    pk = []
    for n in (60, 240):
        out, ok = _panel(name, flags, n)
        assert ok, (n, out[-1:])
        pk.append(max(t for _, t in out))
    assert pk[0] == pytest.approx(pk[1], rel=5.0e-3), pk


@pytest.mark.parametrize("n_fc,rho", [(0.1, 0.005), (0.2, 0.0025), (0.4, 0.005)])
def test_tensstiff_default_carries_a_wall_panel_through_cracking(n_fc, rho):
    """Axial compression held, then shear: the load path of a wall web. The strain gate lost
    equilibrium at the first crack (0.1 and 0.2 fc) or, worse, converged on a branch that carried
    0.18 MPa (0.4 fc). Independent bound: the elastic cracking shear sqrt(ft^2 + ft N), less 15 %
    for the biaxial (tension-compression) loss of tensile strength."""
    fc = PV["PV20"][0]
    n, ft = n_fc * fc, 0.33 * math.sqrt(fc)
    out, ok = _panel("PV20", MCFT, 100, gmax=4.0e-3, axial=-n, rho=rho)
    assert ok, f"lost equilibrium at gamma {out[-1][0]:.2e}, tau {out[-1][1]:.2f} MPa"
    assert max(t for _, t in out) > 0.85 * math.sqrt(ft * ft + ft * n)


@pytest.mark.parametrize("n_fc", [0.1, 0.2, 0.3, 0.4])
def test_peak_shear_under_axial_load_does_not_depend_on_the_step_size(n_fc):
    """The production wall path is not proportional: the compression is there before the shear. 20
    against 400 shear steps up to gamma = 4e-3. Rescaling the end-of-step stress to the onset, as if the
    path were proportional, left 1.7 to 3.1 % between them at 0.2 to 0.4 fc."""
    pk = []
    for n in (20, 400):
        out, ok = _panel("PV20", MCFT, n, gmax=4.0e-3, axial=-n_fc * PV["PV20"][0], rho=0.005)
        assert ok, (n, out[-1:])
        pk.append(max(t for _, t in out))
    assert pk[0] == pytest.approx(pk[1], rel=0.008), pk


@pytest.mark.t1
def test_onset_gpp_gate():
    here = os.path.dirname(os.path.abspath(__file__))
    gpp = shutil.which("g++") or shutil.which("c++") or shutil.which("clang++")
    if gpp is None:
        pytest.skip("no C++ compiler available")
    with tempfile.TemporaryDirectory() as td:
        exe = os.path.join(td, "rc_onset.exe")
        cc = subprocess.run([gpp, "-O2", "-std=c++17", "-I", os.path.join(here, "..", "SRC", "material", "nD"),
                             os.path.join(here, "_testbed", "rc_onset_gpp.cpp"), "-o", exe, *cxx_runtime_flags()],
                            stdin=subprocess.DEVNULL, capture_output=True, text=True, check=False)
        assert cc.returncode == 0, f"g++ failed to compile the kernel gate:\n{cc.stderr}"
        rr = subprocess.run([exe], stdin=subprocess.DEVNULL, capture_output=True, text=True, check=False)
    assert rr.returncode == 0 and "GPP ONSET GATE: PASS" in rr.stdout, f"onset gate FAILED:\n{rr.stdout}\n{rr.stderr}"
    for head in ("O1 oracle", "O2 compressive", "O3 backbone", "O4 implex", "O5 cracked", "O6 dual"):
        assert head in rr.stdout, rr.stdout


def _bar(flags, history, force):
    """One plane-stress quad in uniaxial stress along y, one step per value of the history: forces (the
    stress Newton has to balance; returns the strains) or strains (returns the committed stresses)."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    for n, (x, y) in QUAD.items():
        ops.node(n, x, y)
        ops.fix(n, int(x == 0), int(y == 0))
    _rc(1, "-tensStiff", "vc", *flags)
    ops.element("quad", 1, 1, 2, 3, 4, 1.0, "PlaneStress", 1)
    ops.timeSeries("Path", 1, "-time", *[float(k) for k in range(len(history) + 1)], "-values", 0.0, *history)
    ops.pattern("Plain", 1, 1)
    for n in (3, 4):
        ops.load(n, 0.0, 0.5) if force else ops.sp(n, 2, 1.0)
    ops.constraints("Transformation")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", 1.0e-12, 80, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    out = []
    for k, v in enumerate(history):
        assert ops.analyze(1) == 0, f"{flags}: no equilibrium at step {k + 1}, {v}"
        out.append(ops.nodeDisp(3, 2) if force else ops.eleResponse(1, "material", 1, "stress")[1])
    return out


@pytest.mark.t1
def test_implex_tension_stiffening_has_equilibrium_on_unloading():
    """2.1 MPa (uncracked, ft = 3), then down to 0.3 and 0.003 MPa. The explicit pass extrapolates the
    threshold past the peak while the point unloads; the floor then held ~ft at any positive strain, so
    no strain carried the load."""
    load = [2.1, 0.3, 0.003, 0.3]
    eps = _bar(["-implex"], load, force=True)
    for s, e in zip(load, eps):
        assert s / E * 0.999 < e < 2.0 * s / E, (load, eps)   # secant between E and the extrapolated damage


@pytest.mark.t1
def test_implex_tension_stiffening_follows_the_implicit_material():
    """Load, unload before the crack, reload through it: the committed stress is the implicit one."""
    eps = [0.7e-4, 0.1e-4] + [0.1e-4 * k for k in range(2, 60)]
    assert _bar(["-implex"], eps, force=False) == pytest.approx(_bar([], eps, force=False), rel=1.0e-6)


# ------------------------------------------------------------------------------------ crack spacing
_IL = [["-interlock"], ["-cyclic"], ["-xcrack"], ["-shearRetention", "const"], ["-shearRetention", "dsfm"]]


@pytest.mark.parametrize("flags", _IL + [["-interlock", "-crackSpacing", 0.0],
                                         ["-interlock", "-autoRegularization", 100.0]],
                         ids=lambda f: "_".join(str(x).strip("-") for x in f))
def test_interlock_without_a_crack_spacing_is_refused(flags, capfd):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    capfd.readouterr()
    with pytest.raises(Exception):
        _rc(7, *flags)
    err = capfd.readouterr().err
    assert "tag 7" in err and "-crackSpacing" in err, err


@pytest.mark.parametrize("bad", [0.0, -200.0, float("inf"), float("nan")])
@pytest.mark.parametrize("more", [["-interlock", "-lch", 150.0], ["-interlock"], []], ids=["with_lch", "alone", "no_interlock"])
def test_a_crack_spacing_that_is_not_a_length_is_refused(bad, more, capfd):
    """-lch used to hide it: a negative spacing was ignored, an infinite one gave a NaN crack width."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    capfd.readouterr()
    with pytest.raises(Exception):
        _rc(7, *more, "-crackSpacing", bad)
    assert "-crackSpacing must be a positive" in capfd.readouterr().err


def test_interlock_with_a_length_is_accepted():
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for tag, flags in enumerate(_IL, 1):
        _rc(tag, *flags, "-crackSpacing", 200.0)
    _rc(10, "-interlock", "-lch", 150.0)                     # the documented second source
    _rc(11, "-shearRetention", "rots")                       # no interlock shear: no spacing needed


# ----------------------------------------------------------------- elements too large to regularize
# Linear softening to ~0 with Gf = 0.12 N/mm at lch_ref = 100: no residual plateau to add energy.
_U = 2.0 * 0.12 / 100.0 / 3.0
SOFT = dict(te=[0.0, 1.0e-4, _U, 2.0 * _U], ts=[0.0, 3.0, 3.0e-3, 3.0e-3], td=[0.0, 0.0, 0.95, 0.95])
_PAT = re.compile(r"length ([0-9.eE+-]+) is too large for -autoRegularization to keep the fracture energy in (tension|compression): "
                  r"the largest length is ([0-9.eE+-]+), so about ([0-9.eE+-]+) times")


def _energy(size, capfd):
    """Dissipated energy per crack area of one element of side `size`, and what it printed."""
    capfd.readouterr()
    out, ok = _uniaxial(["-autoRegularization", 100.0], max(1.02e-4, 1.05 * _U * 100.0 / size), 600, size=size, **SOFT)
    err = capfd.readouterr().err
    assert ok
    pts = [(0.0, 0.0)] + out
    return size * sum(0.5 * (a[1] + b[1]) * (b[0] - a[0]) for a, b in zip(pts, pts[1:])), err


def test_oversized_element_warns_with_the_measured_factor(capfd):
    """Below the limit: silent, and Gf is kept. Above it: one message whose factor is the measured
    excess of dissipated energy."""
    g_ref, quiet = _energy(100.0, capfd)
    g_ok, quiet2 = _energy(500.0, capfd)
    assert g_ref == pytest.approx(0.12, rel=0.01)
    assert g_ok == pytest.approx(g_ref, rel=0.02)
    assert "too large" not in quiet + quiet2, quiet2
    g_big, err = _energy(1500.0, capfd)
    m = _PAT.search(err)
    assert m, err
    assert m.group(2) == "tension"
    size, limit, factor = (float(m.group(k)) for k in (1, 3, 4))
    assert (size, factor) == pytest.approx((1500.0, 1500.0 / limit), rel=1.0e-3)
    assert 700.0 < limit < 800.0                             # 2 E Gf / ft^2 = 800, floored 1 % below
    # the factor is an estimate; the rescaling loop stops short of its floor, so allow 10 %
    assert g_big / g_ref == pytest.approx(factor, rel=0.10), (g_big / g_ref, factor)


def test_oversized_element_warns_once_per_branch_and_again_after_wipe(capfd):
    """4 Gauss points of one element give one message for each branch over its limit (here both); the
    same tag in a new model warns again."""
    for _ in range(2):
        _, err = _energy(1500.0, capfd)
        assert sorted(m[1] for m in _PAT.findall(err)) == ["compression", "tension"], err


def _touch(sizes, lch_ref=100.0, comp=None, capfd=None):
    """One element of each size, all of material tag 1, one small step. The parsed warnings."""
    ops.wipe()
    capfd.readouterr()                                       # the first update may come before analyze
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ce, cs, cd = comp or (CE, CS, CD)
    ops.nDMaterial("LadrunoRCConcrete", 1, E, NU, "-Ce", *ce, "-Cs", *cs, "-Cd", *cd, "-Te", *SOFT["te"],
                   "-Ts", *SOFT["ts"], "-Td", *SOFT["td"], "-Kc", KC, "-autoRegularization", lch_ref)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for k, size in enumerate(sizes):
        for n, (x, y) in QUAD.items():
            ops.node(4 * k + n, size * x, size * y)
            ops.fix(4 * k + n, int(x == 0), int(y == 0))
        ops.element("quad", k + 1, *(4 * k + n for n in QUAD), 1.0, "PlaneStress", 1)
        for n in (3, 4):
            ops.sp(4 * k + n, 2, 1.0e-6 * size)
    ops.constraints("Transformation")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", 1.0e-8, 20, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    assert ops.analyze(1) == 0
    return [(m[1], float(m[0]), float(m[2])) for m in _PAT.findall(capfd.readouterr().err)]


def test_oversized_warning_is_separate_for_tension_and_compression(capfd):
    """Graded mesh, one tag: the first element passes only the tension limit, the second both. The
    tension message used to use up the only warning."""
    # crushing energy large enough for the compression limit to sit above the tension one
    comp = ([0.0, 0.0007, 0.0020, 0.0400], CS, [0.0, 0.0, 0.25, 1.0 - 5.0 / 45.0])
    both = _touch([5000.0], comp=comp, capfd=capfd)
    limit = {branch: lim for branch, _, lim in both}
    assert set(limit) == {"tension", "compression"} and limit["tension"] < limit["compression"], both
    mid = 0.5 * (limit["tension"] + limit["compression"])
    got = _touch([mid, 5000.0], comp=comp, capfd=capfd)
    assert [(b, round(s)) for b, s, _ in got] == [("tension", round(mid)), ("compression", 5000)], got


def test_no_warning_at_the_reference_length(capfd):
    """At lch = lch_ref the backbone is used as written, even one steeper than the rescaling floor."""
    steep = ([0.0, 0.0005, 0.0020, 0.0021], [0.0, 15.0, 30.0, 0.1], [0.0, 0.0, 0.25, 0.99])
    assert _touch([100.0], comp=steep, capfd=capfd) == []
    assert [b for b, _, _ in _touch([101.0], comp=steep, capfd=capfd)] == ["compression"]
