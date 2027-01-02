"""`ladrunoSchema` v1 capability promises: fork-fix capabilities.

Each test asserts BOTH that the capability name is listed in `ladrunoSchema`
AND that the promised behaviour holds on the running build, in Python and in
classic Tcl (via `tests/tcl/fork_fix_capabilities.tcl`):

  * `asdShellPDelta`:
      - ASDShellQ4 / ASDShellT3 `-pDelta` softens under axial preload to match
        Euler buckling theory (WP-205, ccbf92b33), refuses `-corotational`
        combined with `-pDelta`, and freezes the preload membrane forces N0
        after `loadConst` so a subsequent lateral step stays exact in 1 step
        (WP-209). Works on every build flavor.
  * `feastModalProperties`:
      - When `eigen -feast` runs, `modalProperties` after it is right and does
        not end the process: the reconcile trims every node's eigenvector
        matrix via `FeastEigenSOE::trimDomainModes` (WP-203, c83ee812e). It
        does NOT promise that FEAST is compiled in: listed on every flavor,
        while a build without MKL (`free` / `threaded`) still refuses
        `eigen -feast` itself via the MKL stub error.
  * `membraneDiaphragmOptions`:
      - `LadrunoMembrane` accepts `-diaphragmNodes`, `-f11`, `-f22`, `-f12`,
        transfers in-plane forces to interior diaphragm nodes (WP-204), and
        passes the refined-edge constant-strain patch test to round-off
        (WP-208, b6d3e3d2).
  * `beam3dPartialLoad`:
      - 3-D `eleLoad -beamUniform` partial-span / trapezoidal load
        (`LOAD_TAG_Beam3dPartialUniformLoad`) matches closed-form fixed-end
        forces on ElasticBeam3d, ModElasticBeam3d, ElasticTimoshenkoBeam3d,
        DispBeamColumn3d, LadrunoDispBeamColumn3d, and LadrunoIMKBeam (WP-098,
        WP-200, 34df942c7) AND everything `forceBeamPartialLoad` promises,
        including ONE `eleLoad` targeting a mix of `forceBeamColumn` and
        another beam.
  * `forceBeamPartialLoad`:
      - 3-D `eleLoad -beamUniform` partial-span / trapezoidal load matches
        closed-form fixed-end forces, reactions, and section forces (including
        `SECTION_RESPONSE_VZ`) on ForceBeamColumn3d, ForceBeamColumnCBDI3d, and
        LadrunoForceBeamColumn3d (upstream f4c791df6 + WP-098 + WP-200).
"""
import json
import math
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from _testbed import ops

# ci-coverage: partial FEAST execution runs on Windows/oneAPI and Linux MKL builds; Ubuntu Zone-A (free) runs asdShellPDelta, WP-203 source tripwire, and MKL-stub refusal plus all other capabilities
pytestmark = [pytest.mark.zone_a]

REPO = Path(__file__).resolve().parents[1]
TCL_DECK = REPO / "tests" / "tcl" / "fork_fix_capabilities.tcl"
TCL_MARKER = "FORK_FIX_CAPS"

ALL_NEW_CAPABILITIES = (
    "asdShellPDelta",
    "beam3dPartialLoad",
    "feastModalProperties",
    "forceBeamPartialLoad",
    "membraneDiaphragmOptions",
)


def _require_fork_module():
    if ops.__name__.startswith("openseespy"):
        pytest.skip("openseespy wheel fallback in use -- fork build required")


def _schema_capabilities():
    _require_fork_module()
    return json.loads(ops.ladrunoSchema())["capabilities"]


def _binary_has_feast(binary_path: str | None) -> bool:
    """True iff the running binary was compiled with MKL FEAST.

    Matches `FeastEigenSolver.cpp:54` (`#if defined(_WIN32) || defined(_LADRUNO_MKL_FEAST)`)
    and `CMakeLists.txt:710-724, 960, 1009`: on Linux, FEAST is compiled ONLY with
    `LADRUNO_MKL_FEAST_LINUX=ON`, which links `libmkl_intel_lp64` + `libmkl_sequential`
    (never `free`, and never `threaded`, which CMake refuses alongside FEAST).
    """
    if sys.platform == "win32":
        return True
    if not binary_path or not Path(binary_path).exists():
        return False
    p = Path(binary_path).resolve()
    cand = p.with_suffix(".bin") if p.suffix == "" and p.with_suffix(".bin").exists() else p
    tool = shutil.which("readelf")
    if tool:
        proc = subprocess.run([tool, "-d", str(cand)], capture_output=True, text=True)
        needed = [ln for ln in proc.stdout.splitlines() if "NEEDED" in ln]
        joined = "\n".join(needed)
        return "libmkl_intel_lp64" in joined and "libmkl_sequential" in joined
    ldd = shutil.which("ldd")
    if ldd:
        proc = subprocess.run([ldd, str(cand)], capture_output=True, text=True)
        return "libmkl_intel_lp64" in proc.stdout and "libmkl_sequential" in proc.stdout
    return False


def _find_exe():
    exe = os.environ.get("LADRUNO_TCL_EXE")
    if exe:
        return exe if Path(exe).exists() else None
    name = "OpenSees.exe" if os.name == "nt" else "OpenSees"
    for cand in (REPO / "dist" / "bin" / name,
                 REPO / "build" / "Release" / name):
        if cand.exists():
            return str(cand)
    return None


TCL_EXE = _find_exe()


# ---------------------------------------------------------------------------
# Analytical helpers for 3-D partial trapezoidal beam loads
# ---------------------------------------------------------------------------

def _exact_trapezoidal_moments(w_a: float, w_b: float, a: float, b: float, L: float):
    ell = b - a
    if ell <= 0.0 or a < 0.0 or b > L:
        return 0.0, 0.0, 0.0, 0.0
    J0 = 0.5 * ell * (w_a + w_b)
    J1 = (ell ** 2 / 6.0) * (w_a + 2.0 * w_b)
    J2 = (ell ** 3 / 12.0) * (w_a + 3.0 * w_b)
    J3 = (ell ** 4 / 20.0) * (w_a + 4.0 * w_b)
    I0 = J0
    I1 = a * J0 + J1
    I2 = (a ** 2) * J0 + 2.0 * a * J1 + J2
    I3 = (a ** 3) * J0 + 3.0 * (a ** 2) * J1 + 3.0 * a * J2 + J3
    V2 = I1 / L
    V1 = I0 - V2
    M1 = -I1 + (2.0 / L) * I2 - (1.0 / (L ** 2)) * I3
    M2 = (1.0 / L) * I2 - (1.0 / (L ** 2)) * I3
    return V1, V2, M1, M2


def _exact_axial_reactions(wa_a: float, wa_b: float, a: float, b: float, L: float):
    ell = b - a
    if ell <= 0.0 or a < 0.0 or b > L:
        return 0.0, 0.0, 0.0
    P = 0.5 * ell * (wa_a + wa_b)
    PJ = (a * P + (ell ** 2 / 6.0) * (wa_a + 2.0 * wa_b)) / L
    return P, P - PJ, PJ


def _exact_3d_fef(wya, wyb, wza, wzb, waa, wab, aL, bL, L, phiZ=0.0, phiY=0.0):
    a, b = aL * L, bL * L
    Vy1, Vy2, M1y, M2y = _exact_trapezoidal_moments(wya, wyb, a, b, L)
    Vz1, Vz2, M1z, M2z = _exact_trapezoidal_moments(wza, wzb, a, b, L)
    _, PI, PJ = _exact_axial_reactions(waa, wab, a, b, L)
    Mz1 = (M1y + 0.5 * phiZ * (M1y - M2y)) / (1.0 + phiZ)
    Mz2 = (M2y - 0.5 * phiZ * (M1y - M2y)) / (1.0 + phiZ)
    My1 = -(M1z + 0.5 * phiY * (M1z - M2z)) / (1.0 + phiY)
    My2 = -(M2z - 0.5 * phiY * (M1z - M2z)) / (1.0 + phiY)
    dVy = (Mz1 + Mz2) / L
    dVz = (My1 + My2) / L
    return [
        -PI, -Vy1 + dVy, -Vz1 - dVz, 0.0, My1, Mz1,
        -PJ, -Vy2 - dVy, -Vz2 + dVz, 0.0, My2, Mz2,
    ]


# ---------------------------------------------------------------------------
# 1. asdShellPDelta (WP-205, WP-209)
# ---------------------------------------------------------------------------

def _run_shell_cantilever(el: str, opt: list[str], pfac: float, tri: bool):
    E, nu, t, B, H, M = 25.0e6, 0.2, 0.3, 1.0, 30.0, 100.0
    pcr = math.pi ** 2 * E * (B * t ** 3 / 12.0) / (4.0 * H ** 2)
    nx, nz = 2, 16
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    tg = lambda i, k: 1 + i + k * (nx + 1)
    for k in range(nz + 1):
        for i in range(nx + 1):
            ops.node(tg(i, k), i * B / nx, 0.0, k * H / nz)
            if k == 0:
                ops.fix(tg(i, k), 1, 1, 1, 1, 1, 1)
    ops.section("ElasticMembranePlateSection", 1, E, nu, t, 0.0)
    e = 1
    for k in range(nz):
        for i in range(nx):
            a, b, c, d = tg(i, k), tg(i + 1, k), tg(i + 1, k + 1), tg(i, k + 1)
            if tri:
                ops.element(el, e, a, b, c, 1, *opt); e += 1
                ops.element(el, e, a, c, d, 1, *opt); e += 1
            else:
                ops.element(el, e, a, b, c, d, 1, *opt); e += 1
    top = [tg(i, nz) for i in range(nx + 1)]
    for n in top:
        ops.mass(n, M / len(top), M / len(top), 0.0, 0.0, 0.0, 0.0)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for n in top:
        ops.load(n, 0.0, 0.0, -pfac * pcr / len(top), 0.0, 0.0, 0.0)
    ops.system("UmfPack"); ops.numberer("RCM"); ops.constraints("Plain")
    ops.integrator("LoadControl", 1.0)
    ops.test("NormDispIncr", 1.0e-10, 50)
    ops.algorithm("Newton"); ops.analysis("Static")
    assert ops.analyze(1) == 0
    ops.loadConst("-time", 0.0)
    lam = ops.eigen("-fullGenLapack", 1)[0]
    return 2.0 * math.pi / math.sqrt(lam)


@pytest.mark.parametrize("el,tri", [("ASDShellQ4", False), ("ASDShellT3", True)])
def test_asd_shell_pdelta_capability_listed_and_kept(el, tri):
    caps = _schema_capabilities()
    assert "asdShellPDelta" in caps, caps

    t0 = _run_shell_cantilever(el, ["-pDelta"], 0.0, tri)
    tp = _run_shell_cantilever(el, ["-pDelta"], 0.5, tri)
    t_lin = _run_shell_cantilever(el, [], 0.5, tri)

    # WP-205: Euler period softening at P = 0.5 Pcr is sqrt(2); linear stays 1.0
    assert tp / t0 == pytest.approx(math.sqrt(2.0), rel=1.5e-2)
    assert t_lin / t0 == pytest.approx(1.0, rel=1.0e-3)

    # -pDelta and -corotational must remain mutually exclusive
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    for i, (x, y) in enumerate([(0, 0), (1, 0), (1, 1), (0, 1)], start=1):
        ops.node(i, x, y, 0.0)
    ops.section("ElasticMembranePlateSection", 1, 25.0e6, 0.2, 0.3, 0.0)
    nodes = (1, 2, 3) if tri else (1, 2, 3, 4)
    with pytest.raises(Exception):
        ops.element(el, 1, *nodes, 1, "-corotational", "-pDelta")

    # WP-209: after loadConst, -pDelta holds K_sigma at the committed preload N0
    # so a lateral Linear step on a wide wall keeps exact horizontal & vertical
    # equilibrium (no spurious P/(E*A) base-shear drift).
    bw, hw, tw, ew, nuw = 4.0, 9.0, 0.25, 30.0e6, 0.2
    p_grav, f_lat, nx, nz = 10000.0, 100.0, 2, 4
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    tg = lambda i, k: 1 + i + k * (nx + 1)
    for k in range(nz + 1):
        for i in range(nx + 1):
            ops.node(tg(i, k), i * bw / nx, 0.0, k * hw / nz)
            if k == 0:
                ops.fix(tg(i, k), 1, 1, 1, 1, 1, 1)
    ops.section("ElasticMembranePlateSection", 1, ew, nuw, tw, 0.0)
    e = 1
    for k in range(nz):
        for i in range(nx):
            a, b, c, d = tg(i, k), tg(i + 1, k), tg(i + 1, k + 1), tg(i, k + 1)
            if tri:
                ops.element(el, e, a, b, c, 1, "-pDelta"); e += 1
                ops.element(el, e, a, c, d, 1, "-pDelta"); e += 1
            else:
                ops.element(el, e, a, b, c, d, 1, "-pDelta"); e += 1
    top = [tg(i, nz) for i in range(nx + 1)]
    base = [tg(i, 0) for i in range(nx + 1)]
    ops.timeSeries("Linear", 1); ops.pattern("Plain", 1, 1)
    for i, n in enumerate(top):
        w = 0.5 if i in (0, nx) else 1.0
        ops.load(n, 0.0, 0.0, -p_grav * (w / nx), 0.0, 0.0, 0.0)
    ops.system("UmfPack"); ops.numberer("RCM"); ops.constraints("Plain")
    ops.integrator("LoadControl", 1.0); ops.test("NormUnbalance", 1.0e-8, 50)
    ops.algorithm("Newton"); ops.analysis("Static")
    assert ops.analyze(1) == 0
    ops.loadConst("-time", 0.0)
    ops.timeSeries("Linear", 2); ops.pattern("Plain", 2, 2)
    for i, n in enumerate(top):
        w = 0.5 if i in (0, nx) else 1.0
        ops.load(n, f_lat * (w / nx), 0.0, 0.0, 0.0, 0.0, 0.0)
    ops.algorithm("Linear")
    assert ops.analyze(1) == 0
    ops.reactions()
    rx = sum(ops.nodeReaction(n, 1) for n in base)
    rz = sum(ops.nodeReaction(n, 3) for n in base)
    assert rx == pytest.approx(-f_lat, rel=1e-11)
    assert rz == pytest.approx(p_grav, abs=1e-9)


# ---------------------------------------------------------------------------
# 2. feastModalProperties (WP-203, c83ee812e)
# ---------------------------------------------------------------------------

def test_feast_trim_wiring_present_in_source():
    """Source tripwire for WP-203 so non-MKL (Zone-A free) builds still guard the
    reconcile call in both the DL and classic Tcl command layers."""
    for rel_path in ("SRC/interpreter/OpenSeesCommands.cpp", "SRC/tcl/commands.cpp"):
        text = (REPO / rel_path).read_text(encoding="utf-8", errors="replace")
        assert re.search(r"FeastEigenSOE::trimDomainModes\s*\(", text), (
            f"{rel_path} no longer calls FeastEigenSOE::trimDomainModes in the FEAST reconcile")


def _feast_frame_model():
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    E, G = 25.0e6, 10.0e6
    tag = lambda k, i, j: 1 + i + 2 * j + 4 * k
    for k in range(3):
        for j in range(2):
            for i in range(2):
                ops.node(tag(k, i, j), 6.0 * i, 5.0 * j, 3.0 * k)
                if k == 0:
                    ops.fix(tag(k, i, j), 1, 1, 1, 1, 1, 1)
    ops.geomTransf("Linear", 1, 1.0, 0.0, 0.0)
    ops.geomTransf("Linear", 2, 0.0, 0.0, 1.0)
    e = 0
    for k in range(1, 3):
        for j in range(2):
            for i in range(2):
                e += 1
                ops.element("elasticBeamColumn", e, tag(k - 1, i, j), tag(k, i, j),
                            0.25, E, G, 0.009, 0.0052, 0.0052, 1)
        for j in range(2):
            e += 1
            ops.element("elasticBeamColumn", e, tag(k, 0, j), tag(k, 1, j),
                        0.12, E, G, 0.002, 0.0016, 0.0036, 2)
        for i in range(2):
            e += 1
            ops.element("elasticBeamColumn", e, tag(k, i, 0), tag(k, i, 1),
                        0.12, E, G, 0.002, 0.0016, 0.0036, 2)
        master = 100 + k
        ops.node(master, 3.0, 2.5, 3.0 * k)
        ops.fix(master, 0, 0, 1, 1, 1, 0)
        ops.mass(master, 40.0, 40.0, 0.0, 0.0, 0.0, 40.0 * (36.0 + 25.0) / 12.0)
        ops.rigidDiaphragm(3, master, *[tag(k, i, j) for j in range(2) for i in range(2)])
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.integrator("LoadControl", 1.0)
    ops.algorithm("Linear")
    ops.analysis("Static")


def test_feast_modal_properties_capability_listed_and_kept(capfd):
    caps = _schema_capabilities()
    assert "feastModalProperties" in caps, caps

    has_feast = _binary_has_feast(getattr(ops, "__file__", None))
    _feast_frame_model()
    lam_ref = list(ops.eigen("-fullGenLapack", 6))
    mp_ref = ops.modalProperties("-return")
    f_cut = 0.5 * (math.sqrt(lam_ref[2]) + math.sqrt(lam_ref[3])) / (2.0 * math.pi)

    _feast_frame_model()
    if not has_feast:
        # Non-MKL build (free / threaded): FEAST must refuse cleanly via the MKL stub
        with pytest.raises(Exception):
            ops.eigen("-feast", 0.0, f_cut)
        err = "".join(capfd.readouterr())
        assert "FEAST requires the MKL Extended Eigensolver" in err, err
        pytest.skip("FEAST execution requires an MKL-FEAST build (free/threaded build runs stub refusal)")

    lam_f = list(ops.eigen("-feast", 0.0, f_cut))
    mp_f = ops.modalProperties("-return")
    assert len(lam_f) == 3
    for a, b in zip(lam_f, lam_ref[:3]):
        assert a == pytest.approx(b, rel=1e-7)
    for key in ("partiMassRatiosMX", "partiMassRatiosMY", "partiMassRatiosRMZ"):
        for a, b in zip(mp_f[key], mp_ref[key][:3]):
            assert a == pytest.approx(b, abs=1e-5), key
    for n in ops.getNodeTags():
        with pytest.raises(Exception):
            ops.nodeEigenvector(n, 4)


# ---------------------------------------------------------------------------
# 3. membraneDiaphragmOptions (WP-204 + WP-208, b6d3e3d2)
# ---------------------------------------------------------------------------

def test_membrane_diaphragm_options_capability_listed_and_kept():
    caps = _schema_capabilities()
    assert "membraneDiaphragmOptions" in caps, caps

    # (a) WP-208 constant-strain patch test with refined -meshSize:
    # pre-WP-208 gave 0.624 of exact reaction when -meshSize refined the edge
    S, E, nu, T, eps = 2.0, 30.0e6, 0.2, 0.25, 1.0e-4
    step = 0.5
    n_seg = int(round(S / step))
    pts = ([(i * step, 0.0) for i in range(n_seg)]
           + [(S, j * step) for j in range(n_seg)]
           + [(S - i * step, S) for i in range(n_seg)]
           + [(0.0, S - j * step) for j in range(n_seg)])
    ops.wipe(); ops.model("basic", "-ndm", 3, "-ndf", 6)
    for k, (x, y) in enumerate(pts, start=1):
        ops.node(k, x, y, 0.0)
        ops.fix(k, int(abs(x) < 1e-12), int(k == 1), 1, 1, 1, 1)
    ops.element("LadrunoMembrane", 100, "-nodes", *range(1, len(pts) + 1),
                "-stiff", E, nu, T, "-meshSize", 0.25)
    ops.timeSeries("Linear", 1); ops.pattern("Plain", 1, 1)
    right = [k for k, (x, _) in enumerate(pts, start=1) if abs(x - S) < 1e-12]
    for k in right:
        ops.sp(k, 1, eps * S)
    ops.system("UmfPack"); ops.numberer("RCM"); ops.constraints("Transformation")
    ops.integrator("LoadControl", 1.0); ops.algorithm("Linear"); ops.analysis("Static")
    assert ops.analyze(1) == 0
    ops.reactions()
    R = sum(ops.nodeReaction(k, 1) for k in right)
    assert R == pytest.approx(E * T * eps * S, rel=1e-9)
    mean_n = ops.eleResponse(100, "meanMembraneForce")
    assert mean_n == pytest.approx([E * T * eps, 0.0, 0.0], rel=1e-7, abs=1e-5)

    # (b) WP-204 -diaphragmNodes + -f11/-f22/-f12 modifiers under general patch strain
    exx, eyy, gxy = 1.0e-4, -3.0e-5, 6.0e-5
    f11, f22, f12 = 0.5, 0.3, 0.4
    hole = [(0.5, 0.5), (1.0, 0.5), (1.0, 1.0), (0.5, 1.0)]
    dia = [(1.5, 1.25), (0.25, 0.0)]  # interior + on-edge diaphragm nodes
    all_pts = pts + hole + dia
    no, nh = len(pts), len(hole)
    ops.wipe(); ops.model("basic", "-ndm", 3, "-ndf", 6)
    for k, (x, y) in enumerate(all_pts, start=1):
        ops.node(k, x, y, 0.0)
        ops.fix(k, 0, 0, 1, 1, 1, 1)
    ops.element("LadrunoMembrane", 101,
                "-nodes", *range(1, no + 1),
                "-hole", *range(no + 1, no + nh + 1),
                "-diaphragmNodes", no + nh + 1, no + nh + 2,
                "-stiff", E, nu, T, "-meshSize", 0.25,
                "-f11", f11, "-f22", f22, "-f12", f12)
    ops.timeSeries("Linear", 1); ops.pattern("Plain", 1, 1)
    for k, (x, y) in enumerate(all_pts, start=1):
        ops.sp(k, 1, exx * x + 0.5 * gxy * y)
        ops.sp(k, 2, 0.5 * gxy * x + eyy * y)
    ops.system("UmfPack"); ops.numberer("RCM"); ops.constraints("Transformation")
    ops.integrator("LoadControl", 1.0); ops.algorithm("Linear"); ops.analysis("Static")
    assert ops.analyze(1) == 0
    s = np.sqrt([f11, f22, f12])
    c = E / (1.0 - nu ** 2)
    D = np.array([[c, nu * c, 0.0], [nu * c, c, 0.0], [0.0, 0.0, 0.5 * (1.0 - nu) * c]])
    expect = T * (np.outer(s, s) * D) @ np.array([exx, eyy, gxy])
    assert ops.eleResponse(101, "meanMembraneForce") == pytest.approx(list(expect), rel=1e-7)

    # Verify -diaphragmNodes actually carries load at an interior node (not zero stiffness)
    ops.wipe(); ops.model("basic", "-ndm", 3, "-ndf", 6)
    sq = [(0.0, 0.0), (4.0, 0.0), (4.0, 4.0), (0.0, 4.0), (2.0, 2.0)]
    for k, (x, y) in enumerate(sq, start=1):
        ops.node(k, x, y, 0.0)
        ops.fix(k, int(k == 1), int(k in (1, 2)), 1, 1, 1, 1)
    ops.element("LadrunoMembrane", 102, "-nodes", 1, 2, 3, 4,
                "-diaphragmNodes", 5, "-stiff", E, nu, T,
                "-f11", 0.5, "-f22", 0.5, "-f12", 0.5)
    ops.timeSeries("Linear", 1); ops.pattern("Plain", 1, 1)
    ops.load(5, 20.0, -10.0, 0.0, 0.0, 0.0, 0.0)
    ops.system("UmfPack"); ops.numberer("Plain"); ops.constraints("Plain")
    ops.integrator("LoadControl", 1.0); ops.algorithm("Linear"); ops.analysis("Static")
    assert ops.analyze(1) == 0
    df = np.array(ops.eleResponse(102, "diaphragmForces")).reshape(-1, 3)
    assert df[4, :2] == pytest.approx([20.0, -10.0], rel=1e-8)


# ---------------------------------------------------------------------------
# 4. beam3dPartialLoad (WP-098, WP-200, 34df942c7 + forceBeamPartialLoad)
# ---------------------------------------------------------------------------

BEAM3D_FAMILIES = (
    "ElasticBeam3d",
    "ModElasticBeam3d",
    "ElasticTimoshenkoBeam3d",
    "DispBeamColumn3d",
    "LadrunoDispBeamColumn3d",
    "LadrunoIMKBeam",
)


def _build_3d_beam(family: str, E, G, A, Jx, Iy, Iz, Avy, Avz):
    ops.geomTransf("Linear", 1, 0.0, 0.0, 1.0)
    if family == "ElasticBeam3d":
        ops.element("elasticBeamColumn", 1, 1, 2, A, E, G, Jx, Iy, Iz, 1)
    elif family == "ModElasticBeam3d":
        ops.element("ModElasticBeam3d", 1, 1, 2, A, E, G, Jx, Iy, Iz,
                    4.0, 2.0, 4.0, 4.0, 2.0, 4.0, 1)
    elif family == "ElasticTimoshenkoBeam3d":
        ops.element("ElasticTimoshenkoBeam", 1, 1, 2, E, G, A, Jx, Iy, Iz, Avy, Avz, 1)
    elif family == "DispBeamColumn3d":
        ops.section("Elastic", 1, E, A, Iz, Iy, G, Jx)
        ops.beamIntegration("Lobatto", 1, 1, 5)
        ops.element("dispBeamColumn", 1, 1, 2, 1, 1)
    elif family == "LadrunoDispBeamColumn3d":
        ops.section("Elastic", 1, E, A, Iz, Iy, G, Jx)
        ops.beamIntegration("Lobatto", 1, 1, 5)
        ops.element("ladrunoDispBeamColumn", 1, 1, 2, 1, 1)
    elif family == "LadrunoIMKBeam":
        ops.element("LadrunoIMKBeam", 1, 1, 2, A, E, G, Jx, Iy, Iz, 1)
    else:
        raise ValueError(family)


@pytest.mark.parametrize("family", BEAM3D_FAMILIES)
def test_beam3d_partial_load_capability_listed_and_kept(family):
    caps = _schema_capabilities()
    assert "beam3dPartialLoad" in caps, caps

    L = 5.0
    E, G, A, Jx, Iy, Iz = 2.0e11, 8.0e10, 0.04, 2.0e-4, 1.2e-4, 1.6e-4
    Avy, Avz = 0.015, 0.012
    wya, wyb = -10.0e3, -26.0e3
    wza, wzb = 6.0e3, -18.0e3
    waa, wab = 3.0e3, 7.0e3
    aL, bL = 0.2, 0.8

    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0); ops.fix(1, 1, 1, 1, 1, 1, 1)
    ops.node(2, L, 0.0, 0.0); ops.fix(2, 1, 1, 1, 1, 1, 1)
    _build_3d_beam(family, E, G, A, Jx, Iy, Iz, Avy, Avz)

    ops.timeSeries("Linear", 1); ops.pattern("Plain", 1, 1)
    ops.eleLoad("-ele", 1, "-type", "-beamUniform", wya, wza, waa, aL, bL, wyb, wzb, wab)
    ops.system("BandGeneral"); ops.numberer("Plain"); ops.constraints("Plain")
    ops.integrator("LoadControl", 1.0); ops.algorithm("Linear"); ops.analysis("Static")
    assert ops.analyze(1) == 0

    phiZ = (12.0 * E * Iz / (L * L * G * Avy)) if family == "ElasticTimoshenkoBeam3d" else 0.0
    phiY = (12.0 * E * Iy / (L * L * G * Avz)) if family == "ElasticTimoshenkoBeam3d" else 0.0
    expected = _exact_3d_fef(wya, wyb, wza, wzb, waa, wab, aL, bL, L, phiZ=phiZ, phiY=phiY)
    assert ops.eleForce(1) == pytest.approx(expected, rel=1e-11, abs=1e-11)


def test_beam3d_full_span_trapezoid_python():
    """Full-span [0, 1] 3-D trapezoid in Python differs from uniform and matches FEF."""
    caps = _schema_capabilities()
    assert "beam3dPartialLoad" in caps, caps

    L = 5.0
    E, G, A, Jx, Iy, Iz = 2.0e11, 8.0e10, 0.04, 2.0e-4, 1.2e-4, 1.6e-4
    wya, wyb, wza, wzb, waa, wab = -10.0e3, -30.0e3, 4.0e3, -12.0e3, 2.0e3, 8.0e3
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0); ops.fix(1, 1, 1, 1, 1, 1, 1)
    ops.node(2, L, 0.0, 0.0); ops.fix(2, 1, 1, 1, 1, 1, 1)
    _build_3d_beam("ElasticBeam3d", E, G, A, Jx, Iy, Iz, 1.0, 1.0)
    ops.timeSeries("Linear", 1); ops.pattern("Plain", 1, 1)
    ops.eleLoad("-ele", 1, "-type", "-beamUniform", wya, wza, waa, 0.0, 1.0, wyb, wzb, wab)
    ops.system("BandGeneral"); ops.numberer("Plain"); ops.constraints("Plain")
    ops.integrator("LoadControl", 1.0); ops.algorithm("Linear"); ops.analysis("Static")
    assert ops.analyze(1) == 0
    expected = _exact_3d_fef(wya, wyb, wza, wzb, waa, wab, 0.0, 1.0, L)
    assert ops.eleForce(1) == pytest.approx(expected, rel=1e-11, abs=1e-11)


def test_beam3d_partial_load_single_eleload_mixed_force_and_other_beam():
    """`beam3dPartialLoad` covers BOTH the six non-force beams AND everything
    `forceBeamPartialLoad` promises: ONE `eleLoad` targeting a mix of
    `elasticBeamColumn` (ele 1) and `forceBeamColumn` (ele 2) matches exact
    fixed-end forces on both elements simultaneously."""
    caps = _schema_capabilities()
    assert "beam3dPartialLoad" in caps, caps

    L = 5.0
    E, G, A, Jx, Iy, Iz = 2.0e11, 8.0e10, 0.04, 2.0e-4, 1.2e-4, 1.6e-4
    wya, wyb = -10.0e3, -26.0e3
    wza, wzb = 6.0e3, -18.0e3
    waa, wab = 3.0e3, 7.0e3

    # (a) Full-span [0, 1] trapezoid via ONE eleLoad on fixed-fixed ele 1 + ele 2
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0); ops.fix(1, 1, 1, 1, 1, 1, 1)
    ops.node(2, L,   0.0, 0.0); ops.fix(2, 1, 1, 1, 1, 1, 1)
    ops.node(3, 0.0, 2.0, 0.0); ops.fix(3, 1, 1, 1, 1, 1, 1)
    ops.node(4, L,   2.0, 0.0); ops.fix(4, 1, 1, 1, 1, 1, 1)
    ops.geomTransf("Linear", 1, 0.0, 0.0, 1.0)
    ops.element("elasticBeamColumn", 1, 1, 2, A, E, G, Jx, Iy, Iz, 1)
    ops.section("Elastic", 1, E, A, Iz, Iy, G, Jx)
    ops.beamIntegration("Lobatto", 1, 1, 10)
    ops.element("forceBeamColumn", 2, 3, 4, 1, 1)
    ops.timeSeries("Linear", 1); ops.pattern("Plain", 1, 1)
    ops.eleLoad("-ele", 1, 2, "-type", "-beamUniform",
                wya, wza, waa, 0.0, 1.0, wyb, wzb, wab)
    ops.system("BandGeneral"); ops.numberer("Plain"); ops.constraints("Plain")
    ops.integrator("LoadControl", 1.0); ops.algorithm("Newton"); ops.analysis("Static")
    assert ops.analyze(1) == 0

    exp_full = _exact_3d_fef(wya, wyb, wza, wzb, waa, wab, 0.0, 1.0, L)
    assert ops.eleForce(1) == pytest.approx(exp_full, rel=1e-11, abs=1e-11)
    assert ops.eleForce(2) == pytest.approx(exp_full, rel=1e-11, abs=1e-11)

    # (b) Partial-span [0.2, 0.8] trapezoid via ONE eleLoad on simply-supported
    # dispBeamColumn (ele 1) + forceBeamColumn (ele 2)
    aL, bL = 0.2, 0.8
    a, b = aL * L, bL * L
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0); ops.fix(1, 1, 1, 1, 1, 0, 0)
    ops.node(2, L,   0.0, 0.0); ops.fix(2, 0, 1, 1, 1, 0, 0)
    ops.node(3, 0.0, 2.0, 0.0); ops.fix(3, 1, 1, 1, 1, 0, 0)
    ops.node(4, L,   2.0, 0.0); ops.fix(4, 0, 1, 1, 1, 0, 0)
    ops.geomTransf("Linear", 1, 0.0, 0.0, 1.0)
    ops.section("Elastic", 1, E, A, Iz, Iy, G, Jx)
    ops.beamIntegration("Lobatto", 1, 1, 7)
    ops.element("dispBeamColumn", 1, 1, 2, 1, 1)
    ops.element("forceBeamColumn", 2, 3, 4, 1, 1)
    ops.timeSeries("Linear", 1); ops.pattern("Plain", 1, 1)
    ops.eleLoad("-ele", 1, 2, "-type", "-beamUniform",
                wya, wza, waa, aL, bL, wyb, wzb, wab)
    ops.system("BandGeneral"); ops.numberer("Plain"); ops.constraints("Plain")
    ops.integrator("LoadControl", 1.0); ops.algorithm("Newton"); ops.analysis("Static")
    assert ops.analyze(1) == 0

    Vy1, Vy2, _, _ = _exact_trapezoidal_moments(wya, wyb, a, b, L)
    Vz1, Vz2, _, _ = _exact_trapezoidal_moments(wza, wzb, a, b, L)
    Fa, _, _ = _exact_axial_reactions(waa, wab, a, b, L)
    for eid in (1, 2):
        ef = ops.eleForce(eid)
        assert ef[0] == pytest.approx(-Fa, rel=1e-11)
        assert ef[1] == pytest.approx(-Vy1, rel=1e-11)
        assert ef[2] == pytest.approx(-Vz1, rel=1e-11)
        assert ef[7] == pytest.approx(-Vy2, rel=1e-11)
        assert ef[8] == pytest.approx(-Vz2, rel=1e-11)


# ---------------------------------------------------------------------------
# 5. forceBeamPartialLoad (upstream f4c791df6 + WP-098 + WP-200)
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("ele_cmd", ["forceBeamColumn", "forceBeamColumnCBDI", "LadrunoForceBeamColumn"])
def test_force_beam_partial_load_capability_listed_and_kept(ele_cmd):
    caps = _schema_capabilities()
    assert "forceBeamPartialLoad" in caps, caps

    L = 5.0
    E, G, A, Jx, Iy, Iz = 2.0e11, 8.0e10, 0.04, 2.0e-4, 1.2e-4, 1.6e-4
    wya, wyb = -10.0e3, -25.0e3
    wza, wzb = 6.0e3, -18.0e3
    waa, wab = 3.0e3, 7.0e3
    aL, bL = 0.2, 0.8
    a, b = aL * L, bL * L

    # (a) Full-span [0, 1] trapezoidal fixed-end forces
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0); ops.fix(1, 1, 1, 1, 1, 1, 1)
    ops.node(2, L, 0.0, 0.0); ops.fix(2, 1, 1, 1, 1, 1, 1)
    ops.geomTransf("Linear", 1, 0.0, 0.0, 1.0)
    ops.section("Elastic", 1, E, A, Iz, Iy, G, Jx)
    ops.beamIntegration("Lobatto", 1, 1, 10)
    ops.element(ele_cmd, 1, 1, 2, 1, 1)
    ops.timeSeries("Linear", 1); ops.pattern("Plain", 1, 1)
    ops.eleLoad("-ele", 1, "-type", "-beamUniform", wya, wza, waa, 0.0, 1.0, wyb, wzb, wab)
    ops.system("BandGeneral"); ops.numberer("Plain"); ops.constraints("Plain")
    ops.integrator("LoadControl", 1.0); ops.algorithm("Newton"); ops.analysis("Static")
    assert ops.analyze(1) == 0
    exp_full = _exact_3d_fef(wya, wyb, wza, wzb, waa, wab, 0.0, 1.0, L)
    got_full = ops.eleForce(1)
    if ele_cmd == "forceBeamColumnCBDI":
        assert (got_full[0] + got_full[6]) == pytest.approx(exp_full[0] + exp_full[6], rel=1e-11)
        assert (got_full[1] + got_full[7]) == pytest.approx(exp_full[1] + exp_full[7], rel=1e-11)
        assert (got_full[2] + got_full[8]) == pytest.approx(exp_full[2] + exp_full[8], rel=1e-11)
    else:
        assert got_full == pytest.approx(exp_full, rel=1e-11, abs=1e-11)

    # (b) Simply-supported partial-span [0.2, 0.8] trapezoidal load:
    # checks exact reactions AND section forces [P, Mz, My, T, Vy, Vz] (incl. Vz sign)
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0); ops.fix(1, 1, 1, 1, 1, 0, 0)
    ops.node(2, L, 0.0, 0.0); ops.fix(2, 0, 1, 1, 1, 0, 0)
    ops.geomTransf("Linear", 1, 0.0, 0.0, 1.0)
    ops.section("Elastic", 10, E, A, Iz, Iy, G, Jx)
    ops.uniaxialMaterial("Elastic", 20, G * A)
    ops.section("Aggregator", 1, 20, "Vy", 20, "Vz", "-section", 10)
    ops.beamIntegration("Lobatto", 1, 1, 7)
    ops.element(ele_cmd, 1, 1, 2, 1, 1)
    ops.timeSeries("Linear", 1); ops.pattern("Plain", 1, 1)
    ops.eleLoad("-ele", 1, "-type", "-beamUniform", wya, wza, waa, aL, bL, wyb, wzb, wab)
    ops.system("BandGeneral"); ops.numberer("Plain"); ops.constraints("Plain")
    ops.integrator("LoadControl", 1.0); ops.algorithm("Newton"); ops.analysis("Static")
    assert ops.analyze(1) == 0

    Vy1, Vy2, _, _ = _exact_trapezoidal_moments(wya, wyb, a, b, L)
    Vz1, Vz2, _, _ = _exact_trapezoidal_moments(wza, wzb, a, b, L)
    Fa, _, _ = _exact_axial_reactions(waa, wab, a, b, L)
    ef = ops.eleForce(1)
    assert ef[0] == pytest.approx(-Fa, rel=1e-11)
    assert ef[1] == pytest.approx(-Vy1, rel=1e-11)
    assert ef[2] == pytest.approx(-Vz1, rel=1e-11)
    assert ef[7] == pytest.approx(-Vy2, rel=1e-11)
    assert ef[8] == pytest.approx(-Vz2, rel=1e-11)

    for isec, x in enumerate(ops.sectionLocation(1), start=1):
        sf = ops.eleResponse(1, "section", isec, "forces")
        if x <= a:
            exp_sf = [Fa, -Vy1 * x, Vz1 * x, 0.0, -Vy1, Vz1]
        elif x >= b:
            exp_sf = [0.0, Vy2 * (x - L), -Vz2 * (x - L), 0.0, Vy2, -Vz2]
        else:
            dx = x - a
            wyy = wya + (wyb - wya) / (b - a) * dx
            wzz = wza + (wzb - wza) / (b - a) * dx
            exp_sf = [
                Fa - waa * dx - 0.5 * (wab - waa) / (b - a) * dx * dx,
                -Vy1 * x + 0.5 * wya * dx * dx + 0.5 * (wyy - wya) * dx * dx / 3.0,
                Vz1 * x - 0.5 * wza * dx * dx - 0.5 * (wzz - wza) * dx * dx / 3.0,
                0.0,
                -Vy1 + wya * dx + 0.5 * (wyy - wya) * dx,
                Vz1 - wza * dx - 0.5 * (wzz - wza) * dx,
            ]
        if ele_cmd == "forceBeamColumnCBDI":      # V = -dM/dx in this element, for the end forces as well (#1698)
            exp_sf[4:] = [-v for v in exp_sf[4:]]
        assert sf == pytest.approx(exp_sf, rel=1e-10, abs=1e-8)


# ---------------------------------------------------------------------------
# 6. Classic Tcl twin (all five capabilities)
# ---------------------------------------------------------------------------

@pytest.mark.skipif(TCL_EXE is None,
                    reason="classic OpenSees exe not found (build it, or set LADRUNO_TCL_EXE)")
def test_classic_tcl_capabilities_listed_and_kept():
    has_feast = "1" if _binary_has_feast(TCL_EXE) else "0"
    env = dict(os.environ, LADRUNO_OPENSEES_QUIET="1")
    proc = subprocess.run([TCL_EXE, str(TCL_DECK), has_feast],
                          capture_output=True, text=True, timeout=300,
                          env=env, cwd=str(REPO), stdin=subprocess.DEVNULL)
    out = proc.stdout + proc.stderr
    assert f"{TCL_MARKER}: PASS" in out, out[-4000:]
