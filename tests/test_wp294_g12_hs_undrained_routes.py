# ------------------------------------------------------------------------------
# Ladruno OpenSees fork — file added by the Ladruno project
# Author:    Nicolas Mora Bowen — APE Ingenieria (ladruno.com)
# Provenance: Original fork-authored source; not present in upstream OpenSees.
# License:   See root LICENSE.md (upstream academic/non-commercial terms apply
#            to upstream-derived portions; fork additions are (c) the author).
# ------------------------------------------------------------------------------
"""WP-294 gap G12: the undrained (PLAXIS "Undrained A" analogue) and consolidation routes for
LadrunoHS / LadrunoHSSmall, verified.

LadrunoHS has no material-level drainage type (no Kw, no Skempton B; owner question 2: none is
added). Undrained and consolidation analyses go through two existing routes, and before WP-294 no
fork test paired either with LadrunoHS (the validated "undrained" rows are isochoric strain paths):

  * FluidSolidPorous (FSP) over LadrunoHS in a displacement element: `nDMaterial FluidSolidPorous
    $tag $nd $hsTag $Qbar`, Qbar = Kw / n, switched undrained by the WRAPPER's own stage
    (`updateMaterialStage -material $fspTag -stage 1`);
  * u-p elements: brickUP, bbarBrickUP, SSPbrickUP (upstream; the pore pressure is the nodal
    VELOCITY of the p DOF) and LadrunoUP (honest p: the nodal displacement of the p DOF).

What is checked (soft Bangkok clay of the validation suite, `-lodeShape mn -sig0 100` for CIU):

  1. the in-file isochoric twin (the suite's `hs_common.strain_path`, one stdBrick, every DOF
     prescribed, deps (-0.2, -0.2, 0.4), 4000 steps) reproduces RESULTS rows 21-22
     (q at eps_a 5 % = 62.679 kPa, p' at 40 % = 73.506 kPa) within 1e-4 (provenance pin);
  2. CIU at a total cell pressure of 100 kPa to eps_a = 40 % through FSP (3D and plane strain) and
     through the four 3D u-p elements with closed drainage: q5 and p'40 within 0.5 % of the twin,
     the pore pressure equal to 100 + sigma'_x (lateral equilibrium) within 0.1 kPa, and the storage
     identity u = Qbar eps_v exactly (FSP, LadrunoUP);
  3. a 1D consolidation column (LadrunoUP and quadUP, 10 Q4, HS at K0nc, a 2 kPa step on 100 kPa)
     against the Terzaghi series with the drained oedometer's secant modulus;
  4. FSP forwards every response key it does not own to its soil (owner question 1 (a), the only
     source change of G12): HS state (`gamma_p`, `state`, `regime`, `preconsolidationPressure`,
     `K0nc`, `G_sec`) through FSP equals a bare-HS twin bit for bit, and FSP's own `stress`,
     `strain`, `pressure`, `tangent` keep their meaning (also `Tangent`, NDMaterial's alias of
     `tangent`; review round 1).

Two quirk pins (they assert a PRESENT defect, so a later fix flips them on purpose; the assertion
message names the quirk file):
  * D1, `WP-294-transient-sp-dof-has-no-velocity-under-transformation`: in a Transient analysis
    under `constraints Transformation` (or Plain) a DOF moved by `sp` keeps velocity 0, so the u-p
    storage row (Q^T du/dt) never sees the prescribed motion. A displacement-controlled undrained
    u-p test then drains (brickUP: rc 0 and eps_v = 37 % at eps_a = 40 %, u = -63 940 kPa;
    LadrunoUP: the same path until Newton fails). Penalty and Lagrange are exact, so every u-p
    CIU here runs under `constraints Penalty 1e12 1e12`.
  * D3, `WP-294-fluidsolidporous-stage-and-cavitation-clamp`: FSP stays drained (u = 0) until its
    OWN tag is flipped; flipping the HS tag flips HS only.

Before WP-294 G12 (ladrunoBuild c490c658a, the build before this gap): every test passes except
`test_fsp_forwards_hs_responses` and `test_fsp_plane_strain_p_prime_from_forwarded_state`, which
fail because FSP answered only `stress`, `strain`, `tangent`, `backbone` and `pressure` and returned
no response for every other key (empty lists).

Tolerances (spec sec. 3.3 and scratch criteria_impl.md, both written before the runs they judge):
  * CIU 0.5 %: the only physical difference from the isochoric row is eps_v = u / Qbar <= 2.7e-5,
    which moves sigma' by at most K_ur eps_v = 0.18 kPa = 0.25 % of p'40 (elastic bound), doubled.
    Measured +0.0285 % (q5) and +0.0485 % (p'40) on every route.
  * identities: equilibrium to the Newton tolerance, 0.1 kPa (0.1 % of the cell pressure; measured
    3.2e-10 kPa FSP 3D, 2.1e-10 FSP plane strain, <= 1.2e-11 kPa u-p); storage exact by
    construction, 1e-6 relative (measured 2e-13 FSP, 5e-10 LadrunoUP).
  * Terzaghi: max |p - p0 series| / p0 <= 2 / 1 / 1 % at Tv 0.1 / 0.2 / 0.5 (the elastic LadrunoUP
    gate of test_terzaghi_1d_consolidation_vs_series is 2 / 1 / 0.5 %; HS varies its modulus by
    r = dq / sigma'_v0 = 2 % over the step, which moves p by at most 0.4 % of p0, so 0.5 + 0.4 ->
    1 % at Tv 0.5); |U - U_series| <= 0.02; settlement at Tv 3 within 0.5 % of L d eps_drained
    (residual consolidation 0.05 % plus the default return map's step-size error below 0.1 %).
    Measured LadrunoUP 0.39 / 0.22 / 0.056 %, dU <= 0.0031, +0.040 %; quadUP (uniform dt)
    0.58 / 0.39 / 0.025 %, dU <= 0.0053, -0.044 %.

Element notes the tests rely on: the upstream rate-DOF elements want a uniform dt after an
instantaneous load (quadUP with a 1e-3 s first step then 0.137 s: 3.1 / 2.7 / 1.2 % at Tv 0.1 /
0.2 / 0.5, the same with ElasticIsotropic, so not HS), and the LadrunoUP column runs
`-stab off -dynSeepage off` (`-stab auto` delays U by 0.014 at Tv 0.1).

Every case uses its own LadrunoHS tag (12xx): the LadrunoHS stage registry is process-wide.
Runtime about 14 s (16 tests).
"""
import numpy as np
import pytest

from _testbed import ops

pytestmark = [pytest.mark.zone_a]

# ---- the material (validation suite: run_independent_element_tests.py SOFT_CLAY, HSSet.args order)
_SOFT_CLAY = [3000.0, 2000.0, 12000.0, 1.0, 4.0, 23.0, 0.0, "-nu", 0.2, "-pref", 100.0, "-Rf", 0.9]


def _hs(tag, lode="mn", sig0=100.0):
    a = list(_SOFT_CLAY) + ["-OCR", 1.0, "-lodeShape", lode, "-K0nc", 0.61]
    if np.ndim(sig0) == 0:
        a += ["-sig0", float(sig0)]
    else:
        a += ["-sig03", *map(float, sig0)]
    ops.nDMaterial("LadrunoHS", tag, *a)


# ---- RESULTS rows 21-22 (validation repo; isochoric strain path, 4000 steps) -----------------
_Q5_RESULTS, _P40_RESULTS = 62.679, 73.506

_QBAR = 2.2e6          # undrained bulk of the pore fluid, Kw / n, in every route
_N, _EPS = 4000, 0.40  # CIU: eps_a 0 -> 40 % in 4000 steps (the reference row's step count)
_CUBE = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
_SQ = [(0, 0), (1, 0), (1, 1), (0, 1)]

_TOL_CIU = 5.0e-3      # spec 3.3: K_ur eps_v bound 0.25 %, doubled
_TOL_IDENT = 0.1       # kPa: lateral equilibrium u = 100 + sigma'_x
_TOL_STORE = 1.0e-6    # relative: u = Qbar eps_v (exact by construction)

_Q_D1 = "Ladruno_implementation/ledger/quirks/WP-294-transient-sp-dof-has-no-velocity-under-transformation.md"
_Q_D3 = "Ladruno_implementation/ledger/quirks/WP-294-fluidsolidporous-stage-and-cavitation-clamp.md"


def _value_at(x, y, x0):
    order = np.argsort(x)
    return float(np.interp(x0, np.asarray(x)[order], np.asarray(y)[order]))


def _mat(ele, key, prefix=("material", 1)):
    return [float(v) for v in ops.eleResponse(ele, *prefix, key)]


# =============================================================================================
#  the isochoric twin (validation hs_common.strain_path, inlined)
# =============================================================================================
@pytest.fixture(scope="module")
def iso3d():
    """One stdBrick, every DOF prescribed, u_i = -e_i(t) x_i with e = (-0.2, -0.2, 0.4)
    (compression positive), 4000 LoadControl steps: the suite's `strain_path`, line for line."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for i, (x, y, z) in enumerate(_CUBE, 1):
        ops.node(i, float(x), float(y), float(z))
    _hs(1201)
    ops.element("stdBrick", 1, *range(1, 9), 1201)
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    e1, e2, e3 = -0.20, -0.20, 0.40
    for i, (x, y, z) in enumerate(_CUBE, 1):
        ops.sp(i, 1, -e1 * x)
        ops.sp(i, 2, -e2 * y)
        ops.sp(i, 3, -e3 * z)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Transformation")
    ops.test("NormDispIncr", 1.0e-11, 50, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0 / _N)
    ops.analysis("Static")
    sig = [-np.array(_mat(1, "stress"))[:3]]
    eps = [np.zeros(3)]
    rc = 0
    for _ in range(_N):
        rc = ops.analyze(1)
        if rc != 0:
            break
        sig.append(-np.array(_mat(1, "stress"))[:3])
        eps.append(-np.array(_mat(1, "strain"))[:3])
    sig, eps = np.array(sig), np.array(eps)
    q = sig[:, 2] - sig[:, :2].mean(axis=1)
    p = sig.mean(axis=1)
    ops.wipe()
    return {"rc": rc, "n": len(sig) - 1, "q5": _value_at(eps[:, 2], q, 0.05), "p40": float(p[-1]),
            "eps_a_end": float(eps[-1, 2])}


def test_isochoric_twin_matches_the_validated_row(iso3d):
    """Provenance pin: the in-file twin is the validated row. Measured 3.7e-7 (q5) and 6.7e-6
    (p'40) on the build before; the RESULTS values carry 3 decimals (rounding <= 8e-6). A miss
    means LadrunoHS moved a default: re-check RESULTS, never widen this pin."""
    assert iso3d["rc"] == 0 and iso3d["n"] == _N
    assert iso3d["eps_a_end"] == pytest.approx(_EPS, rel=1e-9)
    assert abs(iso3d["q5"] / _Q5_RESULTS - 1.0) <= 1.0e-4, iso3d
    assert abs(iso3d["p40"] / _P40_RESULTS - 1.0) <= 1.0e-4, iso3d


# =============================================================================================
#  CIU through FluidSolidPorous and through the u-p elements
# =============================================================================================
def _cube_nodes(ndf):
    for i, (x, y, z) in enumerate(_CUBE, 1):
        ops.node(i, float(x), float(y), float(z))
        ops.fix(i, int(x == 0), int(y == 0), int(z == 0), *([0] if ndf == 4 else []))


def _ciu_loads(ndf):
    """Total cell pressure 100 kPa on the x = 1 and y = 1 faces (nodal loads), the top face
    prescribed to eps_a = 40 % (pseudo time 0 -> 1)."""
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    for i, (x, y, z) in enumerate(_CUBE, 1):
        ops.load(i, -25.0 * (x == 1), -25.0 * (y == 1), 0.0, *([0.0] if ndf == 4 else []))
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    for i, (x, y, z) in enumerate(_CUBE, 1):
        if z == 1:
            ops.sp(i, 3, -_EPS)


def _run_ciu(upress, analyze, n=_N, prefix=("material", 1)):
    """Rows (step, eps_a, eps_v, s'x, s'y, s'z, u, u_min, u_max), compression positive."""
    rows = []
    rc = 0
    for k in range(n + 1):
        if k > 0:
            rc = analyze()
            if rc != 0:
                break
        s = np.array(_mat(1, "stress", prefix))
        e = np.array(_mat(1, "strain", prefix))
        u, umin, umax = upress()
        rows.append((k, -e[2], -(e[:3].sum()), -s[0], -s[1], -s[2], u, umin, umax))
    return np.array(rows), rc


def _ciu_metrics(a):
    eps_a, eps_v = a[:, 1], a[:, 2]
    sx, sy, sz = a[:, 3], a[:, 4], a[:, 5]
    u = a[:, 6]
    q = sz - 0.5 * (sx + sy)
    p = (sx + sy + sz) / 3.0
    return {
        "steps": int(a[-1, 0]),
        "q5": _value_at(eps_a, q, 0.05),
        "p40": float(p[-1]),
        "eps_a_end": float(eps_a[-1]),
        "u_end": float(u[-1]),
        "ident_max": float(np.max(np.abs(u - (100.0 - sx)))),       # sigma_x,total = 100
        "store_excess": float(np.max(np.abs(u - _QBAR * eps_v) - (_TOL_STORE * np.abs(u) + 1e-9))),
        "spread_excess": float(np.max((a[:, 8] - a[:, 7]) - (_TOL_STORE * np.abs(u) + 1e-9))),
    }


def _assert_ciu_vs_twin(m, iso3d, what):
    assert m["steps"] == _N and m["eps_a_end"] == pytest.approx(_EPS, rel=1e-9), (what, m)
    dq = m["q5"] / iso3d["q5"] - 1.0
    dp = m["p40"] / iso3d["p40"] - 1.0
    assert abs(dq) <= _TOL_CIU, f"{what}: q5 {m['q5']:.6f} vs twin {iso3d['q5']:.6f} ({dq:+.4%})"
    assert abs(dp) <= _TOL_CIU, f"{what}: p'40 {m['p40']:.6f} vs twin {iso3d['p40']:.6f} ({dp:+.4%})"
    assert m["ident_max"] <= _TOL_IDENT, f"{what}: |u - (100 + sigma'_x)| = {m['ident_max']:.3e} kPa"
    assert m["u_end"] > 0.0, (what, m)


def test_fsp_hs_ciu_matches_isochoric_row(iso3d):
    """FSP(3D, Qbar 2.2e6) over LadrunoHS in a stdBrick, Static LoadControl, the FSP stage flipped
    by the FSP tag. Measured: q5 +0.0285 %, p'40 +0.0485 %, u40 = 51.306 kPa, identity 3e-10 kPa,
    storage 2e-13. FSP 'stress' is the effective (soil) stress; the element 'stresses' are total."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    _cube_nodes(3)
    _hs(1202)
    ops.nDMaterial("FluidSolidPorous", 1203, 3, 1202, _QBAR)
    ops.element("stdBrick", 1, *range(1, 9), 1203)
    _ciu_loads(3)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Transformation")
    ops.test("NormDispIncr", 1.0e-10, 50, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0 / _N)
    ops.analysis("Static")
    ops.updateMaterialStage("-material", 1203, "-stage", 1)

    def upress():
        u = -_mat(1, "pressure")[0]          # FSP 'pressure'[0]: excess pressure, tension positive
        return u, u, u

    a, rc = _run_ciu(upress, lambda: ops.analyze(1))
    assert rc == 0
    m = _ciu_metrics(a)
    _assert_ciu_vs_twin(m, iso3d, "FSP stdBrick")
    assert m["store_excess"] <= 0.0, f"FSP storage identity u = Qbar eps_v broken: {m}"
    # element 'stresses' are TOTAL (sigma' + Kc eps_v on the normals): lateral = -100
    tot = [float(v) for v in ops.eleResponse(1, "stresses")]
    assert tot[0] == pytest.approx(-100.0, abs=_TOL_IDENT)
    ops.wipe()


@pytest.mark.parametrize("mode", ["no_flip", "flip_hs_tag_only", "flip_fsp"])
def test_fsp_is_drained_until_its_own_stage_flip(mode):
    """QUIRK PIN (D3). FSP's undrained switch is the wrapper's own stage. Without it, or with only
    the HS tag flipped (the flip reaches HS, not FSP), the CIU deck stays drained: u = 0 exactly,
    eps_v = 2.1 % at eps_a = 5 % (500 steps). Flipped by the FSP tag: u > 0, eps_v = 1.8e-5."""
    hs_tag, fsp_tag = {"no_flip": (1204, 1205), "flip_hs_tag_only": (1206, 1207),
                       "flip_fsp": (1208, 1209)}[mode]
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    _cube_nodes(3)
    _hs(hs_tag)
    ops.nDMaterial("FluidSolidPorous", fsp_tag, 3, hs_tag, _QBAR)
    ops.element("stdBrick", 1, *range(1, 9), fsp_tag)
    _ciu_loads(3)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Transformation")
    ops.test("NormDispIncr", 1.0e-10, 50, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0 / _N)
    ops.analysis("Static")
    if mode == "flip_hs_tag_only":
        ops.updateMaterialStage("-material", hs_tag, "-stage", 1)
    if mode == "flip_fsp":
        ops.updateMaterialStage("-material", fsp_tag, "-stage", 1)
    assert ops.analyze(500) == 0
    u = -_mat(1, "pressure")[0]
    eps_v = -sum(_mat(1, "strain")[:3])
    ops.wipe()
    if mode == "flip_fsp":
        assert u > 0.0 and abs(eps_v) < 1.0e-4, (u, eps_v)
    else:
        assert u == 0.0 and eps_v > 1.0e-2, (
            f"{mode}: u = {u}, eps_v = {eps_v}: FSP no longer stays drained without its own "
            f"stage flip. If this is a deliberate fix, update the quirk {_Q_D3} and this pin.")


# ---- plane strain: FSP(2D) in a quad vs the isochoric plane-strain twin ---------------------
@pytest.fixture(scope="module")
def ps_runs():
    """FSP(nd 2) over LadrunoHS in a PlaneStrain quad (lateral total stress 100 by nodal loads,
    eps_y prescribed to 40 % in 4000 static steps), and the twin: LadrunoHS alone, every DOF
    prescribed on eps_x = -eps_y, eps_z = 0. Rows (eps_y, s'x, s'y, u), compression positive."""
    def rec(getu):
        rows = []
        for k in range(_N + 1):
            if k > 0 and ops.analyze(1) != 0:
                return np.array(rows), False
            s = _mat(1, "stress", ("material", "1"))
            e = _mat(1, "strain", ("material", "1"))
            rows.append([-e[1], -s[0], -s[1], getu() if getu else 0.0])
        return np.array(rows), True

    def analysis():
        ops.system("FullGeneral")
        ops.numberer("Plain")
        ops.constraints("Transformation")
        ops.test("NormDispIncr", 1e-10, 50, 0)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0 / _N)
        ops.analysis("Static")

    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    for i, (x, y) in enumerate(_SQ, 1):
        ops.node(i, float(x), float(y))
        ops.fix(i, int(x == 0), int(y == 0))
    _hs(1210)
    ops.nDMaterial("FluidSolidPorous", 1211, 2, 1210, _QBAR)
    ops.element("quad", 1, 1, 2, 3, 4, 1.0, "PlaneStrain", 1211)
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, -50.0, 0.0)
    ops.load(3, -50.0, 0.0)
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    ops.sp(3, 2, -_EPS)
    ops.sp(4, 2, -_EPS)
    analysis()
    ops.updateMaterialStage("-material", 1211, "-stage", 1)
    a, ok = rec(lambda: -_mat(1, "pressure", ("material", "1"))[0])
    fsp_state = _mat(1, "state", ("material", "1"))        # forwarded to HS since WP-294 G12
    fsp_stress_len = len(_mat(1, "stress", ("material", "1")))

    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    for i, (x, y) in enumerate(_SQ, 1):
        ops.node(i, float(x), float(y))
    _hs(1212)
    ops.element("quad", 1, 1, 2, 3, 4, 1.0, "PlaneStrain", 1212)
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    for i, (x, y) in enumerate(_SQ, 1):
        ops.sp(i, 1, _EPS * x)
        ops.sp(i, 2, -_EPS * y)
    analysis()
    b, okb = rec(None)
    twin_state = _mat(1, "state", ("material", "1"))
    ops.wipe()
    return {"fsp": a, "ok_fsp": ok, "twin": b, "ok_twin": okb, "fsp_state": fsp_state,
            "twin_state": twin_state, "fsp_stress_len": fsp_stress_len}


def test_fsp_hs_plane_strain_matches_isochoric_twin(ps_runs):
    """Measured: q at eps_y 5 % +0.037 %, at 40 % +0.048 %, sigma'_x at 40 % +0.059 %, identity
    2e-10 kPa. The FSP 'stress' has 3 components in 2D (no sigma_zz, so no p' from it)."""
    a, b = ps_runs["fsp"], ps_runs["twin"]
    assert ps_runs["ok_fsp"] and ps_runs["ok_twin"]
    assert len(a) == _N + 1 and len(b) == _N + 1
    assert ps_runs["fsp_stress_len"] == 3

    def q_at(r, e):
        return float(np.interp(e, r[:, 0], r[:, 2] - r[:, 1]))

    for name, x, y in (("q5", q_at(a, 0.05), q_at(b, 0.05)),
                       ("q40", float(a[-1, 2] - a[-1, 1]), float(b[-1, 2] - b[-1, 1])),
                       ("sx40", float(a[-1, 1]), float(b[-1, 1]))):
        assert abs(x / y - 1.0) <= _TOL_CIU, f"plane strain {name}: FSP {x:.6f} vs twin {y:.6f}"
    ident = float(np.max(np.abs(a[:, 3] - (100.0 - a[:, 1]))))
    assert ident <= _TOL_IDENT, ident
    assert a[-1, 3] > 0.0


def test_fsp_plane_strain_p_prime_from_forwarded_state(ps_runs):
    """With the FSP forwarding (owner question 1 (a)), p' of a plane-strain FSP point is readable
    through the soil's `state` (state[0] = p', compression positive): within 0.5 % of the twin at
    eps_y = 40 % (the spec's declared tolerance, same reason as the CIU). Before WP-294 G12 the
    forwarded `state` was empty."""
    fs, ts = ps_runs["fsp_state"], ps_runs["twin_state"]
    assert len(ts) == 7
    assert len(fs) == 7, f"FSP does not forward 'state' to LadrunoHS: {fs}"
    assert abs(fs[0] / ts[0] - 1.0) <= _TOL_CIU, (fs[0], ts[0])


# ---- the u-p elements, closed drainage -----------------------------------------------------
def _build_up(elem, hs_tag, cons, gamma=0.6, beta=0.3025):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 4)
    _cube_nodes(4)                      # p DOFs free everywhere: closed drainage
    _hs(hs_tag)
    nodes = list(range(1, 9))
    if elem in ("brickUP", "bbarBrickUP"):
        ops.element(elem, 1, *nodes, hs_tag, _QBAR, 0.0, 0.0, 0.0, 0.0)
    elif elem == "SSPbrickUP":
        e = 0.4 / 0.6
        ops.element("SSPbrickUP", 1, *nodes, hs_tag, 0.4 * _QBAR, 0.0, 1e-12, 1e-12, 1e-12, e, 1.0e-5)
    else:
        ops.element("LadrunoUP", 1, *nodes, hs_tag, "-Kf", 0.4 * _QBAR, "-poro", 0.4, "-rhoF", 1.0,
                    "-perm", 1e-6, 1e-6, 1e-6)
    _ciu_loads(4)
    ops.system("UmfPack" if elem == "LadrunoUP" else "FullGeneral")
    ops.numberer("Plain")
    ops.constraints(*cons)
    ops.test("NormDispIncr", 1.0e-10, 50, 0)
    ops.algorithm("Newton")
    ops.integrator("Newmark", gamma, beta)
    ops.analysis("Transient")


def _up_pressure(elem):
    def f():
        if elem == "LadrunoUP":
            ps = [ops.nodeDisp(i, 4) for i in range(1, 9)]     # honest p
        else:
            ps = [ops.nodeVel(i, 4) for i in range(1, 9)]      # upstream: p is the rate DOF
        return float(np.mean(ps)), float(np.min(ps)), float(np.max(ps))
    return f


_PENALTY = ("Penalty", 1.0e12, 1.0e12)


@pytest.mark.parametrize("elem,hs_tag", [("brickUP", 1220), ("bbarBrickUP", 1221),
                                         ("SSPbrickUP", 1222), ("LadrunoUP", 1223)])
def test_up_closed_drainage_ciu_matches_isochoric_row(iso3d, elem, hs_tag):
    """Transient Newmark 0.6/0.3025, dt 2.5e-4 over a pseudo time of 1 (no inertia: material and
    fluid mass terms are zero or negligible; no flow: closed p DOFs, a homogeneous element).
    `constraints Penalty 1e12 1e12`, NOT Transformation: see the D1 pin below. Measured on all four:
    q5 +0.0285 %, p'40 +0.0485 %, identity <= 1.2e-11 kPa; LadrunoUP storage 5e-10."""
    _build_up(elem, hs_tag, _PENALTY)
    prefix = () if elem == "SSPbrickUP" else ("material", 1)
    dt = 1.0 / _N
    a, rc = _run_ciu(_up_pressure(elem), lambda: ops.analyze(1, dt), prefix=prefix)
    ops.wipe()
    assert rc == 0
    m = _ciu_metrics(a)
    _assert_ciu_vs_twin(m, iso3d, elem)
    assert m["spread_excess"] <= 0.0, f"{elem}: nodal p not uniform: {m}"
    if elem == "LadrunoUP":
        assert m["store_excess"] <= 0.0, f"LadrunoUP storage identity Q^T u + S p broken: {m}"


@pytest.mark.parametrize("elem,tags", [("brickUP", (1230, 1231)), ("LadrunoUP", (1232, 1233))])
def test_transient_sp_dof_has_no_velocity_under_transformation(elem, tags):
    """QUIRK PIN (D1). Five steps of the closed-drainage CIU (Newmark 0.6/0.3025). Under
    Transformation the prescribed top DOF moves (nodeDisp(5, 3) = -5e-4) with velocity 0.0, because
    SP_Constraint applies a displacement only and DOF_Group::setNodeVel writes only free DOFs; the
    u-p storage row integrates Q^T du/dt and never sees the prescribed motion, so brickUP drains
    (eps_v >= 0.9 eps_a; measured 0.9996). Under Penalty the same DOF has a velocity."""
    dt = 1.0 / _N
    for cons, tag in ((("Transformation",), tags[0]), (_PENALTY, tags[1])):
        _build_up(elem, tag, cons)
        rcs = [ops.analyze(1, dt) for _ in range(5)]
        vz, uz = ops.nodeVel(5, 3), ops.nodeDisp(5, 3)
        e = _mat(1, "strain")
        eps_a, eps_v = -e[2], -sum(e[:3])
        ops.wipe()
        assert rcs == [0] * 5, (elem, cons[0], rcs)
        if cons[0] == "Transformation":
            assert uz == pytest.approx(-5.0e-4, rel=1e-12), uz
            msg = (f"{elem}: the sp-prescribed DOF now has a velocity under Transformation "
                   f"(vz = {vz}). If this is a deliberate fix, update the quirk {_Q_D1} and this pin.")
            assert vz == 0.0, msg
            if elem == "brickUP":
                assert eps_v >= 0.9 * eps_a, (eps_v, eps_a, msg)
        else:
            assert vz != 0.0, (elem, vz)


# =============================================================================================
#  1D consolidation with HS against Terzaghi
# =============================================================================================
_SIG_K0 = (61.0, 100.0, 61.0)   # K0nc state, y vertical, z out of plane (plane-strain view)
_DQ = 2.0                        # step load: r = dq / sigma'_v0 = 2 %
_L, _NELY = 10.0, 10
_KF, _PORO, _KBAR = 2.2e6, 0.4, 1.0e-4


def _terzaghi_series(Z, Tv, nterms=300):
    """p / p0, Z = distance from the drained face / H (single drainage)."""
    m = np.arange(nterms)
    M = (2 * m + 1) * np.pi / 2.0
    return float(np.sum((2.0 / M) * np.sin(M * Z) * np.exp(-M * M * Tv)))


def _terzaghi_U(Tv, nterms=300):
    m = np.arange(nterms)
    M = (2 * m + 1) * np.pi / 2.0
    return float(1.0 - np.sum((2.0 / M**2) * np.exp(-M * M * Tv)))


@pytest.fixture(scope="module")
def drained_oedometer():
    """The reference modulus: a drained one-element PlaneStrain `quad` oedometer, the same material
    and initial stress, the same 2 kPa in 200 LoadControl steps. Eoed_sec = dq / d eps (measured
    2049.10; the tangent runs 2031 -> 2067 across the step)."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    for i, (x, y) in enumerate(_SQ, 1):
        ops.node(i, float(x), float(y))
        ops.fix(i, 1, int(y == 0))
    _hs(1240, lode="mc", sig0=_SIG_K0)
    ops.element("quad", 1, 1, 2, 3, 4, 1.0, "PlaneStrain", 1240)
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(3, 0.0, -50.0)
    ops.load(4, 0.0, -50.0)
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    ops.load(3, 0.0, -_DQ / 2)
    ops.load(4, 0.0, -_DQ / 2)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Transformation")
    ops.test("NormDispIncr", 1e-14, 50, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0 / 200)
    ops.analysis("Static")
    rc = ops.analyze(200)
    d_eps = -ops.nodeDisp(3, 2)
    ops.wipe()
    assert rc == 0
    return {"d_eps": d_eps, "Eoed_sec": _DQ / d_eps}


@pytest.mark.parametrize("elem,hs_tag", [("LadrunoUP", 1242), ("quadUP", 1243)])
def test_hs_consolidation_column_vs_terzaghi(drained_oedometer, elem, hs_tag):
    """1 x 10 Q4 column (L = 10, H = L, drained top p = 0, sealed sides and base, ux = 0, base
    uy = 0), LadrunoHS soft clay `-lodeShape mc -sig03 61 100 61` (K0nc state, homogeneous: no
    self-weight). A constant top load of 100 kPa balances the initial stress, plus the 2 kPa step.
    kbar 1e-4, Kf 2.2e6, n 0.4; Newmark 0.6/0.3025, UmfPack, Newton, NormDispIncr 1e-10.
    dTv 2.8e-4 to Tv 0.5, then 2e-3 to Tv 3. LadrunoUP: `-stab off -dynSeepage off`, first step
    1e-3 s. quadUP (p = nodal velocity of DOF 3): uniform dt from the first step (an upstream
    rate-DOF element keeps a 3-4 % p error after a dt change, with or without HS).
    cv = kbar / (1/Eoed_sec + n/Kf), p0 = dq / (1 + Eoed_sec n / Kf)."""
    Eo = drained_oedometer["Eoed_sec"]
    s_inf = _L * drained_oedometer["d_eps"]
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    nid = {}
    k = 1
    for j in range(_NELY + 1):
        for i in range(2):
            ops.node(k, float(i), _L * j / _NELY)
            nid[(i, j)] = k
            k += 1
    _hs(hs_tag, lode="mc", sig0=_SIG_K0)
    for j in range(_NELY):
        nodes = (nid[(0, j)], nid[(1, j)], nid[(1, j + 1)], nid[(0, j + 1)])
        if elem == "LadrunoUP":
            ops.element("LadrunoUP", j + 1, *nodes, hs_tag, "-Kf", _KF, "-poro", _PORO, "-rhoF", 1.0,
                        "-perm", _KBAR, _KBAR, "-stab", "off", "-dynSeepage", "off")
        else:
            ops.element("quadUP", j + 1, *nodes, 1.0, hs_tag, _KF / _PORO, 0.0, _KBAR, _KBAR,
                        0.0, 0.0, 0.0)
    for j in range(_NELY + 1):
        for i in range(2):
            ops.fix(nid[(i, j)], 1, (1 if j == 0 else 0), (1 if j == _NELY else 0))
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    for i in range(2):
        ops.load(nid[(i, _NELY)], 0.0, -50.0 - _DQ / 2.0, 0.0)
    ops.system("UmfPack")
    ops.numberer("RCM")
    ops.constraints("Transformation")
    ops.test("NormDispIncr", 1.0e-10, 50, 0)
    ops.algorithm("Newton")
    ops.integrator("Newmark", 0.6, 0.3025)
    ops.analysis("Transient")
    pdof = (lambda n: ops.nodeDisp(n, 3)) if elem == "LadrunoUP" else (lambda n: ops.nodeVel(n, 3))
    ooQ = _PORO / _KF
    cv = _KBAR / (1.0 / Eo + ooQ)
    p0 = _DQ / (1.0 + ooQ * Eo)
    H = _L
    dt_first = 1.0e-3 if elem == "LadrunoUP" else 2.8e-4 * H * H / cv
    assert ops.analyze(1, dt_first) == 0
    t = dt_first
    s0 = -ops.nodeDisp(nid[(0, _NELY)], 2)
    res = {}
    for Tv in (0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 3.0):
        dt = (2.8e-4 if Tv <= 0.5 else 2.0e-3) * H * H / cv
        nst = int(round((Tv * H * H / cv - t) / dt))
        for _ in range(nst):
            rc = ops.analyze(1, dt)
            assert rc == 0, (elem, Tv, t, rc)
            t += dt
        TvA = t * cv / (H * H)
        perr = max(abs(pdof(nid[(0, j)]) - p0 * _terzaghi_series((_L - _L * j / _NELY) / H, TvA))
                   for j in range(1, _NELY)) / p0
        settle = -ops.nodeDisp(nid[(0, _NELY)], 2)
        res[Tv] = {"perr": perr, "dU": (settle - s0) / (s_inf - s0) - _terzaghi_U(TvA),
                   "final": settle / s_inf - 1.0}
    ops.wipe()
    for Tv, gate in ((0.1, 0.02), (0.2, 0.01), (0.5, 0.01)):
        assert res[Tv]["perr"] <= gate, f"{elem} Tv {Tv}: max |p - p0 series| / p0 = {res[Tv]['perr']:.3%}"
        assert abs(res[Tv]["dU"]) <= 0.02, f"{elem} Tv {Tv}: U - U_series = {res[Tv]['dU']:+.4f}"
    assert abs(res[3.0]["final"]) <= 5.0e-3, f"{elem}: settlement at Tv 3 vs drained {res[3.0]['final']:+.4%}"


# =============================================================================================
#  FSP forwards the keys it does not own to its soil (owner question 1 (a))
# =============================================================================================
_HS_KEYS = ("gamma_p", "state", "regime", "preconsolidationPressure", "K0nc", "G_sec")


def test_fsp_forwards_hs_responses():
    """Two stdBricks on the SAME 8 nodes, every DOF prescribed on u_i = -e_i(t) x_i,
    e = (-0.002, -0.002, 0.02) (compression positive; eps_v = 1.6 %, plastic: shear and cap) in 20
    steps. Element 1: FSP(Qbar 2.2e6, stage 1 by its own tag) over LadrunoHS 1250; element 2: bare
    LadrunoHS 1252, the same arguments. The soil copy inside FSP sees exactly the twin's strain, so
    every forwarded HS key equals the twin bit for bit; FSP's own keys keep their meaning: 'stress'
    and 'strain' are the committed soil state, 'pressure'[0] = Qbar eps_v, 'tangent' = the soil
    tangent + Qbar on the normal block, and 'Tangent' (NDMaterial's alias) the same. Before WP-294
    G12 every forwarded key returned []; on G12's first build (b3a3e8fb5 .. dc7722919) 'Tangent'
    was forwarded and gave the drained soil tangent (review round 1)."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for i, (x, y, z) in enumerate(_CUBE, 1):
        ops.node(i, float(x), float(y), float(z))
    _hs(1250)
    _hs(1252)
    ops.nDMaterial("FluidSolidPorous", 1251, 3, 1250, _QBAR)
    ops.element("stdBrick", 1, *range(1, 9), 1251)
    ops.element("stdBrick", 2, *range(1, 9), 1252)
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    e1, e2, e3 = -0.002, -0.002, 0.02
    for i, (x, y, z) in enumerate(_CUBE, 1):
        ops.sp(i, 1, -e1 * x)
        ops.sp(i, 2, -e2 * y)
        ops.sp(i, 3, -e3 * z)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Transformation")
    ops.test("NormDispIncr", 1.0e-11, 50, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0 / 20)
    ops.analysis("Static")
    ops.updateMaterialStage("-material", 1251, "-stage", 1)
    try:
        for step in range(1, 21):
            assert ops.analyze(1) == 0, step
            for key in _HS_KEYS:
                a, b = _mat(1, key), _mat(2, key)
                assert len(b) > 0, (key, b)
                assert a == b, f"step {step}: '{key}' through FSP {a} != bare LadrunoHS {b}"
            for key in ("stress", "strain"):
                assert _mat(1, key) == _mat(2, key), (step, key)
            eps_v = sum(_mat(1, "strain")[:3])                  # OpenSees sign
            pr = _mat(1, "pressure")
            assert len(pr) == 2, pr
            assert abs(pr[0] - _QBAR * eps_v) <= 1e-9 * abs(pr[0]) + 1e-9, (pr, _QBAR * eps_v)
            # NDMaterial::setResponse treats "Tangent" as an alias of "tangent"; FSP owns both
            # spellings (review round 1: forwarded, "Tangent" gave the drained soil tangent)
            assert _mat(1, "Tangent") == _mat(1, "tangent"), step
            dK = np.array(_mat(1, "tangent")).reshape(6, 6) - np.array(_mat(2, "tangent")).reshape(6, 6)
            kc = np.zeros((6, 6))
            kc[:3, :3] = _QBAR
            assert np.max(np.abs(dK - kc)) <= 1e-9 * _QBAR, dK
        assert _mat(1, "gamma_p")[0] > 0.0
    finally:
        ops.wipe()
