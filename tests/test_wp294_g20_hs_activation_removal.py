# ------------------------------------------------------------------------------
# Ladruno OpenSees fork — file added by the Ladruno project
# Author:    Nicolas Mora Bowen — APE Ingenieria (ladruno.com)
# Provenance: Original fork-authored source; not present in upstream OpenSees.
# License:   See root LICENSE.md (upstream academic/non-commercial terms apply
#            to upstream-derived portions; fork additions are (c) the author).
# ------------------------------------------------------------------------------
"""WP-294 gap G20: LadrunoHS element activation, removal and staged construction, verified.

Before WP-294 no fork test paired LadrunoHS with an element added mid-analysis, with `remove
element`, or with the `StagedStrain` wrapper (test_ladruno_hs_material.py only checks that an
element added after the flip on a `-sig0 100` tag plastifies). G20 changes no source: the routes
are pinned here and documented (210 plan "Activation, removal and staged construction",
LadrunoStaged_guide.md sec. 8.5).

Deck (the probe's): a plane-strain column of 1 m x 1 m elements, rollers on both sides (an
oedometric column), lumped self-weight 18 kN/m3 (4.5 kN per element corner), medium sand
E50 = Eoed = 30000, Eur = 90000, m 0.5, c 0, phi 35, psi 5 (p_min = pMinRatio pref = 0.1 kPa),
Newton, NormDispIncr 1e-12, 10 load steps per ramp. M, the reference, is 14 elements built in
one piece (stress-free, stage 1). A staged run puts 10 elements through stage-0 gravity, flips
the tag, holds one step, then adds 4 elements (8 new nodes) whose self-weight is ramped.

What is checked:
  1. a stress-free activation after the flip equals the one-piece column at every step
     (sxx, syy, p_p, gamma_p within 1e-6 over the 16 new Gauss points) and is normally
     consolidated at the end (p_p = p_eq within 1e-6): `quad` plain, `quad` with `setNodeDisp`,
     `quad`, `bbarQuad` and `LadrunoQuad` with `StagedStrain`, `StagedStrain` over the fill's own
     new stress-free tag, and the documented recipe (that, with the new nodes moved onto the
     settled surface by `setNodeDisp`) (measured <= 4.1e-13). The layer's compression is the
     same on every route; its top is not (review round 1): on the settled surface (plain,
     `setNodeDisp`, the recipe) u14 - u10 equals the one-piece column's, while `StagedStrain` with
     the new nodes at their mesh positions adds the old top's settlement (a fill to the mesh
     elevation);
  2. F3 (by design): an element on a `-sig0` tag is born at sig0, not stress-free (not PLAXIS's
     NC activation: the new layer's end sxx is 34 % off the NC column);
  3. F2 (documented): an element on a stress-free `-pop` tag is born with the POP pre-state's
     p_p and gamma_p (p_p = p_eq(POP, K0nc POP, K0nc POP)), the same as a one-piece column on
     that tag, not PLAXIS's NC activation;
  4. the birth strain: `addElement` evaluates a new element at the current nodal displacements,
     and plain LadrunoHS books that strain into its first increment (quirk pin, below);
     `StagedStrain` removes it;
  5. removal: elements, their nodes, `sp` and loads removed, the removed action ramped off
     (P_shared - R_removed, the PLAXIS-style excavation ramp): elastic unloading, p_p and
     gamma_p untouched, the vertical stress back to its own-weight value; one-shot removal with
     KrylovNewton or NewtonLineSearch ends in the same state (plain Newton 2-cycles there:
     rc -3 in the probe, so the docs recommend the ramp or those algorithms);
  6. the stage registry: the stage survives the removal of every element of a flipped tag
     (the prototype keeps the refcount); `updateMaterialStage` with no element of the tag in the
     domain is lost (quirk pin, below);
  7. activation and removal under `ladrunoThreads` (stdBrick column, child process per thread
     count): bit-identical to one thread;
  8. the first increment from a stress-free c' = 0 point: 2 p_min starts (the documented
     minimum); 0.05 kPa does not (G20-F1, strict xfail: the point admits only sigma = p_min I and
     Newton finds no state; a follow-up issue in the #1271 family, not fixed in wave C).

Quirk pins (they assert a PRESENT behaviour, so a later fix flips them on purpose; the assertion
message names the quirk file):
  * `WP-294-plain-activation-loads-the-birth-strain`: a quad born on nodes displaced in simple
    shear (gamma 0.01) books gamma_p = 0.01 at a stress-free c' = 0 point in a no-load step.
  * `WP-294-update-material-stage-without-elements-is-lost`: the flip finds no element to carry
    it, prints "no effect", and a later element of the tag runs stage 0.
Not tested on purpose: an Element recorder on an element that is later removed segfaults at the
next `analyze` (quirk `WP-294-element-recorder-on-removed-element-segfaults`, a follow-up).

Before WP-294 G20 (ladrunoBuild b3a3e8fb5, the build before this gap; G20 changes no source):
every test passes and the F1 test xfails. G20 is a verification gap: the evidence is the pin.

Tolerances (declared in the G20 probe declarations and the implementation criteria, before the
runs): 1e-6 relative for path-equal quantities (measured 3e-13), 1e-9 relative for what elastic
unloading must not move (measured 0), 1e-12 relative for the formula pins (measured 0).

Every case uses its own LadrunoHS tag (20xx): the LadrunoHS stage registry is process-wide.
Runtime about 1 to 2 s (measured 1.1 s; the two thread children together about 0.3 s).
"""
import json
import math
import os
from functools import lru_cache

import pytest

from _testbed import ops
from _testbed.subprocess_run import run_python_script

pytestmark = [pytest.mark.zone_a]

_DIST_BIN = os.path.dirname(os.path.abspath(ops.__file__))
_TESTS = os.path.dirname(os.path.abspath(__file__))

_GAM = 18.0                                               # kN/m3, lumped: 4.5 kN per corner
_SAND = [30000.0, 30000.0, 90000.0, 0.5, 0.0, 35.0, 5.0]  # E50 Eoed Eur m c phi psi
_PREF, _PMIN_RATIO = 100.0, 1.0e-3                        # the LadrunoHS defaults
_PMIN = max(1.0e-6, _PMIN_RATIO * _PREF)                  # 0.1 kPa: the stress-free apex
_POP, _SIG0 = 50.0, 50.0
_GPS = (1, 2, 3, 4)
_OLD = tuple(range(1, 11))
_NEW = tuple(range(11, 15))
_NSTEPS = 10

_TOL_PATH = 1.0e-6     # path-equal quantities (declared C1 / C5 / T5)
_TOL_FROZEN = 1.0e-9   # what elastic unloading must not move (declared C5)
_TOL_FORMULA = 1.0e-12  # formula pins (birth sig0, birth p_p of the POP pre-state)
_TOL_ABS = 1.0e-9      # kPa: the birth apex and the oedometer's vertical stress

_Q_BIRTH = "Ladruno_implementation/ledger/quirks/WP-294-plain-activation-loads-the-birth-strain.md"
_Q_STAGE = ("Ladruno_implementation/ledger/quirks/"
            "WP-294-update-material-stage-without-elements-is-lost.md")


# ---------------------------------------------------------------------------------------------
#  the deck
# ---------------------------------------------------------------------------------------------
def _nid(j, i):
    return 2 * j + i + 1


def _model():
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)


def _hs(tag, *extra):
    ops.nDMaterial("LadrunoHS", tag, *_SAND, *extra)


def _row(j):
    for i in (0, 1):
        ops.node(_nid(j, i), float(i), float(j))
        ops.fix(_nid(j, i), 1, 1 if j == 0 else 0)


def _element(kind, e, mat):
    n = (_nid(e - 1, 0), _nid(e - 1, 1), _nid(e, 1), _nid(e, 0))
    if kind == "quad":
        ops.element("quad", e, *n, 1.0, "PlaneStrain", mat)
    elif kind == "bbarQuad":
        ops.element("bbarQuad", e, *n, 1.0, mat)
    elif kind == "LadrunoQuad":
        ops.element("LadrunoQuad", e, *n, mat, "-type", "PlaneStrain")
    else:
        raise ValueError(kind)


def _weight(ptag, elems):
    loads = {}
    for e in elems:
        for n in (_nid(e - 1, 0), _nid(e - 1, 1), _nid(e, 0), _nid(e, 1)):
            loads[n] = loads.get(n, 0.0) - _GAM / 4.0
    ops.timeSeries("Linear", ptag)
    ops.pattern("Plain", ptag, ptag)
    for n, f in sorted(loads.items()):
        ops.load(n, 0.0, f)


def _analysis(dl):
    ops.system("FullGeneral")
    ops.numberer("RCM")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-12, 100, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", dl)
    ops.analysis("Static")


def _r(e, k, key):
    return [float(v) for v in ops.eleResponse(e, "material", k, key)]


def _snap(elems):
    out = {}
    for e in elems:
        for k in _GPS:
            st = _r(e, k, "state")            # [p, q, Theta q, gamma_p, p_p, e, regime]
            out[(e, k)] = {"stress": _r(e, k, "stress"), "strain": _r(e, k, "strain"),
                           "pp": _r(e, k, "pp")[0], "gamma_p": _r(e, k, "gamma_p")[0],
                           "regime": _r(e, k, "regime")[0], "p": st[0], "q": st[1],
                           "alpha": _r(e, k, "capParams")[0]}
    return out


def _uy(j):
    return float(ops.nodeDisp(_nid(j, 0), 2))


_Q = {"sxx": lambda v: v["stress"][0], "syy": lambda v: v["stress"][1],
      "pp": lambda v: v["pp"], "gamma_p": lambda v: v["gamma_p"]}


def _err(a, b, f):
    """max |a - b| / max |b| over the Gauss points of b (the declared metric)."""
    ref = max(max(abs(f(b[k])) for k in b), 1.0e-12)
    return max(abs(f(a[k]) - f(b[k])) for k in b) / ref


def _nc_ratio(v):
    """p_p / p_eq with the kernel's p_eq (c = 0, so the apex shift a = 0)."""
    p_hat = max(_PMIN, v["p"])
    return v["pp"] / math.sqrt(p_hat * p_hat + (v["q"] / v["alpha"]) ** 2)


@lru_cache(maxsize=None)
def _monolithic(kind, tag, extra=()):
    """M: 14 elements on one stress-free tag (stage 1), the whole self-weight in 10 steps."""
    _model()
    _hs(tag, *extra)
    for j in range(15):
        _row(j)
    for e in range(1, 15):
        _element(kind, e, tag)
    _weight(1, range(1, 15))
    _analysis(1.0 / _NSTEPS)
    rcs, steps = [], []
    for _ in range(_NSTEPS):
        rcs.append(ops.analyze(1))
        steps.append(_snap(_NEW))
    res = {"rcs": rcs, "steps": steps, "end": _snap(range(1, 15)), "u10": _uy(10), "u14": _uy(14)}
    ops.wipe()
    return res


def _build_and_activate(kind, route, tag, colextra=()):
    """The staged column up to the end of the new layer's ramp; the domain is left alive.

    route: plain (new nodes at zero displacement), setNodeDisp (new nodes moved to the old top's
    settlement first), StagedStrain (new elements on `StagedStrain tag+1 tag`, nodes at zero),
    fillTag (`StagedStrain tag+1` over a new stress-free stage-1 tag tag+2, the same sand, nodes at
    zero), fillTagSND (the recipe: fillTag with the nodes as setNodeDisp) or sig0 (new elements on
    tag+1 = the same sand with -sig0, nodes as setNodeDisp)."""
    log = {}
    _model()
    _hs(tag, "-stage", 0, *colextra)
    for j in range(11):
        _row(j)
    for e in _OLD:
        _element(kind, e, tag)
    _weight(1, _OLD)
    _analysis(0.1)
    log["stage0_rcs"] = [ops.analyze(1) for _ in range(10)]
    ops.loadConst("-time", 0.0)
    ops.updateMaterialStage("-material", tag, "-stage", 1)
    log["hold_rc"] = ops.analyze(1)
    log["own"] = _snap(_OLD)
    ops.loadConst("-time", 0.0)
    u10 = _uy(10)
    log["u10_act"] = u10                      # the old top's settlement when the layer is created
    for j in range(11, 15):
        _row(j)
        if route in ("setNodeDisp", "sig0", "fillTagSND"):
            for i in (0, 1):
                ops.setNodeDisp(_nid(j, i), 2, u10, "-commit")
    newmat = tag
    if route == "StagedStrain":
        ops.nDMaterial("StagedStrain", tag + 1, tag)
        newmat = tag + 1
    elif route in ("fillTag", "fillTagSND"):
        _hs(tag + 2)                          # the documented recipe: the fill's own tag
        ops.nDMaterial("StagedStrain", tag + 1, tag + 2)
        newmat = tag + 1
    elif route == "sig0":
        _hs(tag + 1, *colextra, "-sig0", _SIG0)
        newmat = tag + 1
    for e in _NEW:
        _element(kind, e, newmat)
    log["birth"] = _snap(_NEW)
    _weight(2, _NEW)
    ops.integrator("LoadControl", 1.0 / _NSTEPS)
    rcs, steps = [], []
    for _ in range(_NSTEPS):
        rcs.append(ops.analyze(1))
        steps.append(_snap(_NEW))
    log["rcs"], log["steps"] = rcs, steps
    log["end"] = _snap(range(1, 15))
    log["u10"], log["u14"] = _uy(10), _uy(14)
    return log


@lru_cache(maxsize=None)
def _staged(kind, route, tag, colextra=()):
    log = _build_and_activate(kind, route, tag, colextra)
    ops.wipe()
    return log


def _remove_new_layer():
    """Elements 11-14, their loads, their sp and their nodes; returns element 11's resisting
    force at the shared nodes (taken before the removal)."""
    r11 = [float(v) for v in ops.eleResponse(11, "forces")]
    for e in _NEW:
        ops.remove("element", e)
    ops.remove("loadPattern", 2)
    for j in range(11, 15):
        for i in (0, 1):
            ops.remove("sp", _nid(j, i), 1)
            ops.remove("node", _nid(j, i))
    ops.loadConst("-time", 0.0)
    return r11


@lru_cache(maxsize=None)
def _removal(mode, tag):
    """Construction (quad, StagedStrain route), then the removal of the new layer.

    mode "ramp": the removed action on the shared nodes, P3 = P2 - R11, applied as a Path series
    1 -> 0 in 10 steps (the PLAXIS-style excavation ramp); otherwise mode is the algorithm of a
    one-shot removal (one zero-load step). Then 2 hold steps."""
    log = _build_and_activate("quad", "StagedStrain", tag)
    log["u10_before"] = _uy(10)
    r11 = _remove_new_layer()
    if mode == "ramp":
        ops.timeSeries("Path", 3, "-time", 0.0, 1.0, "-values", 1.0, 0.0)
        ops.pattern("Plain", 3, 3)
        ops.load(_nid(10, 0), -r11[0], -_GAM / 4.0 - r11[1])
        ops.load(_nid(10, 1), -r11[2], -_GAM / 4.0 - r11[3])
        nrem = 10
    else:
        ops.algorithm(mode)
        nrem = 1
    ops.integrator("LoadControl", 0.1)
    rcs, regimes = [], []
    for _ in range(nrem):
        rcs.append(ops.analyze(1))
        regimes.append(sorted({v["regime"] for v in _snap(_OLD).values()}))
    rcs += [ops.analyze(1) for _ in range(2)]
    log["removal_rcs"], log["removal_regimes"] = rcs, regimes
    log["after"] = _snap(_OLD)
    log["u10_after"] = _uy(10)
    ops.wipe()
    return log


def _oedo_quad(tag, ele=1):
    for n, (x, y) in ((1, (0.0, 0.0)), (2, (1.0, 0.0)), (3, (1.0, 1.0)), (4, (0.0, 1.0))):
        ops.node(n, x, y)
    ops.fix(1, 1, 1)
    ops.fix(2, 1, 1)
    ops.fix(3, 1, 0)
    ops.fix(4, 1, 0)
    ops.element("quad", ele, 1, 2, 3, 4, 1.0, "PlaneStrain", tag)


def _oedo_load(ptag, kpa, nsteps):
    ops.timeSeries("Linear", ptag)
    ops.pattern("Plain", ptag, ptag)
    ops.load(3, 0.0, -kpa / 2.0)
    ops.load(4, 0.0, -kpa / 2.0)
    ops.integrator("LoadControl", 1.0 / nsteps)
    return [ops.analyze(1) for _ in range(nsteps)]


def _text(capfd):
    out, err = capfd.readouterr()
    return out + err


# ---------------------------------------------------------------------------------------------
#  1. stress-free activation = the one-piece column, normally consolidated
# ---------------------------------------------------------------------------------------------
_ROUTES = [("quad", "plain", 2001), ("quad", "setNodeDisp", 2003), ("quad", "StagedStrain", 2005),
           ("bbarQuad", "StagedStrain", 2007), ("LadrunoQuad", "StagedStrain", 2009),
           ("quad", "fillTag", 2014), ("quad", "fillTagSND", 2081)]
_MONO_TAG = {"quad": 2021, "bbarQuad": 2022, "LadrunoQuad": 2023}
# routes whose fill is the meshed thickness on the settled surface (the others leave the new
# nodes at their mesh positions under StagedStrain: the first new element spans the settlement)
_ON_SETTLED_SURFACE = ("plain", "setNodeDisp", "fillTagSND")


@pytest.mark.parametrize("kind,route,tag", _ROUTES, ids=["-".join(r[:2]) for r in _ROUTES])
def test_stress_free_activation_matches_monolithic(kind, route, tag):
    """Declared C1 (T7 for bbarQuad, criteria_impl 1 for LadrunoQuad): every analyze() returns
    0; e(sxx), e(syy), e(p_p), e(gamma_p) over the 16 new Gauss points <= 1e-6 at every step
    against the one-piece column built with the same element; at the end every new point is
    normally consolidated (p_p / p_eq within 1e-6 of 1, PLAXIS's activation rule). The new
    elements adopt the registry stage (stage 1) without an updateMaterialStage of their own.

    The geometry (review round 1, criteria R4): the layer's compression is the same on every
    route, but its top is not. With the new nodes on the settled surface (setNodeDisp, or plain,
    whose stress-free elements take their zero strain at the mesh geometry and fall into place)
    u14 - u10 equals the one-piece column's within 1e-6: a fill of the meshed thickness on the
    settled surface. Under StagedStrain with the new nodes at their mesh positions the first new
    element is born spanning the settlement gap g = -u10 at the activation (0.0069 m here), so
    u14 - u10 is the one-piece value + g: a fill up to the mesh elevation."""
    m = _monolithic(kind, _MONO_TAG[kind])
    s = _staged(kind, route, tag)
    assert m["rcs"] == [0] * _NSTEPS, m["rcs"]
    assert s["stage0_rcs"] == [0] * 10 and s["hold_rc"] == 0, (s["stage0_rcs"], s["hold_rc"])
    assert s["rcs"] == [0] * _NSTEPS, s["rcs"]
    for i, (a, b) in enumerate(zip(s["steps"], m["steps"])):
        for name, f in _Q.items():
            e = _err(a, b, f)
            assert e <= _TOL_PATH, (kind, route, "step", i + 1, name, e)
    ratios = [_nc_ratio(v) for k, v in s["end"].items() if k[0] in _NEW]
    assert max(abs(x - 1.0) for x in ratios) <= _TOL_PATH, (min(ratios), max(ratios))
    # the layer is on the cap at the end (regime 4: shear + cap, as the one-piece column)
    assert {s["end"][(e, k)]["regime"] for e in _NEW for k in _GPS} == \
        {m["end"][(e, k)]["regime"] for e in _NEW for k in _GPS}
    dm = m["u14"] - m["u10"]
    gap = -s["u10_act"]
    assert gap > 0.0, s["u10_act"]
    want = dm if route in _ON_SETTLED_SURFACE else dm + gap
    got = s["u14"] - s["u10"]
    assert abs(got - want) <= _TOL_PATH * abs(dm), (kind, route, got, want, dm, gap)


# ---------------------------------------------------------------------------------------------
#  2. F3: an element on a -sig0 tag is born at sig0 (by design; not PLAXIS's NC activation)
# ---------------------------------------------------------------------------------------------
def test_activation_on_sig0_tag_starts_at_sig0():
    """Every instance of a `-sig0` tag starts at sig0, also one created in a later phase: the
    new layer is born at (-sig0, -sig0) (tension positive), carries that unbalanced stress and
    expands, so it is not PLAXIS's NC activation (an activated cluster starts from the current
    stress). The end sxx of the new layer is more than 10 % off the NC column (measured 34 %).
    Recipe: a fill goes on its own stress-free tag without -sig0 / -sig03."""
    s = _staged("quad", "sig0", 2011)
    m = _monolithic("quad", _MONO_TAG["quad"])
    assert s["rcs"] == [0] * _NSTEPS, s["rcs"]
    for v in s["birth"].values():
        assert abs(v["stress"][0] + _SIG0) <= _TOL_FORMULA * _SIG0, v["stress"]
        assert abs(v["stress"][1] + _SIG0) <= _TOL_FORMULA * _SIG0, v["stress"]
    new_end = {k: v for k, v in s["end"].items() if k[0] in _NEW}
    m_end = {k: v for k, v in m["end"].items() if k[0] in _NEW}
    assert _err(new_end, m_end, _Q["sxx"]) > 0.10


# ---------------------------------------------------------------------------------------------
#  3. F2: an element on a stress-free -pop tag is born with the POP pre-state
# ---------------------------------------------------------------------------------------------
def test_activation_on_pop_tag_starts_at_the_pop_prestate():
    """A stress-free tag with POP > 0 starts every instance with the K0nc pre-state of POP
    (PLAXIS Eqs 2.41-2.46 as coded in initialize_state_with_history): sigma_p = POP (sigma_v = 0),
    pre-state (POP, K0nc POP, K0nc POP), p_p = p_eq(pre) and gamma_p = Phi_s(pre) > 0. An element
    activated in a later phase therefore starts overconsolidated, not NC as PLAXIS's activated
    cluster (end p_p 65 % above the NC column in the probe); it equals a one-piece column on the
    same tag (internal consistency). Recipe: a fill goes on its own tag with POP 0 and OCR 1."""
    s = _staged("quad", "setNodeDisp", 2013, ("-pop", _POP))
    mp = _monolithic("quad", 2024, ("-pop", _POP))
    assert s["rcs"] == [0] * _NSTEPS and mp["rcs"] == [0] * _NSTEPS, (s["rcs"], mp["rcs"])
    _model()
    _hs(2025, "-pop", _POP)
    _oedo_quad(2025)
    k0 = _r(1, 1, "K0nc")[0]
    ops.wipe()
    for v in s["birth"].values():
        p_pre = _POP * (1.0 + 2.0 * k0) / 3.0
        q_pre = _POP * (1.0 - k0)
        p_hat = max(_PMIN, p_pre)
        p_eq = math.sqrt(p_hat * p_hat + (q_pre / v["alpha"]) ** 2)
        assert abs(v["pp"] - p_eq) <= _TOL_FORMULA * p_eq, (v["pp"], p_eq)
        assert v["gamma_p"] > 0.0, v
    new_end = {k: v for k, v in s["end"].items() if k[0] in _NEW}
    mp_end = {k: v for k, v in mp["end"].items() if k[0] in _NEW}
    for name, f in _Q.items():
        e = _err(new_end, mp_end, f)
        assert e <= _TOL_PATH, (name, e)


# ---------------------------------------------------------------------------------------------
#  4. the birth strain: plain loads it (quirk pin), StagedStrain removes it
# ---------------------------------------------------------------------------------------------
def _born_on_sheared_nodes(tag, wrapped):
    """One quad on 4 existing nodes, all fixed, moved in simple shear u_x = 0.01 y before the
    element exists; then one analyze step with no load."""
    _model()
    _hs(tag)
    for n, (x, y) in ((1, (0.0, 0.0)), (2, (1.0, 0.0)), (3, (1.0, 1.0)), (4, (0.0, 1.0))):
        ops.node(n, x, y)
        ops.fix(n, 1, 1)
        ops.setNodeDisp(n, 1, 0.01 * y, "-commit")
    mat = tag
    if wrapped:
        ops.nDMaterial("StagedStrain", tag + 1, tag)
        mat = tag + 1
    ops.element("quad", 1, 1, 2, 3, 4, 1.0, "PlaneStrain", mat)
    _analysis(1.0)
    rc = ops.analyze(1)
    gps = {k: {"stress": _r(1, k, "stress"), "strain": _r(1, k, "strain"),
               "gamma_p": _r(1, k, "gamma_p")[0]} for k in _GPS}
    ops.wipe()
    return rc, gps


def test_birth_strain_is_loaded_without_stagedstrain():
    """Declared T6. `Domain::addElement` updates a new element at the current nodal
    displacements, and plain LadrunoHS takes that strain as its first increment: at a stress-free
    c' = 0 point the whole birth shear (0.01) is booked as plastic shear (measured gamma_p =
    0.009999) while the stress stays at the apex. `StagedStrain` captures the birth strain and is
    born virgin: gamma_p = 0, relative strain 0, stress at the birth apex (-p_min, -p_min, 0)."""
    rc, plain = _born_on_sheared_nodes(2031, wrapped=False)
    assert rc == 0
    for k, v in plain.items():
        assert v["gamma_p"] >= 0.9 * 0.01, ("present behaviour changed, see " + _Q_BIRTH, k, v)
    rc, ss = _born_on_sheared_nodes(2033, wrapped=True)
    assert rc == 0
    for k, v in ss.items():
        assert v["gamma_p"] == 0.0, (k, v)
        assert v["strain"] == [0.0, 0.0, 0.0], (k, v)
        for got, want in zip(v["stress"], (-_PMIN, -_PMIN, 0.0)):
            assert abs(got - want) <= _TOL_ABS, (k, v)


# ---------------------------------------------------------------------------------------------
#  5. removal
# ---------------------------------------------------------------------------------------------
def test_removal_by_ramped_equivalent_forces():
    """Declared C5 (R-ramp). After construction (StagedStrain route) the new layer is removed
    and its action on the shared nodes, P3 = P2 - R11, ramped 1 -> 0 in 10 steps, then 2 hold
    steps: every step returns 0; every remaining Gauss point stays elastic (regime 0) at every
    removal step; syy returns to its own-weight value (the state before the activation) within
    1e-6; p_p and gamma_p keep their end-of-construction values within 1e-9 (measured exactly);
    the old top rebounds."""
    r = _removal("ramp", 2041)
    assert r["rcs"] == [0] * _NSTEPS, r["rcs"]
    assert r["removal_rcs"] == [0] * 12, r["removal_rcs"]
    assert all(reg == [0.0] for reg in r["removal_regimes"]), r["removal_regimes"]
    end_old = {k: v for k, v in r["end"].items() if k[0] in _OLD}
    assert _err(r["after"], r["own"], _Q["syy"]) <= _TOL_PATH
    assert _err(r["after"], end_old, _Q["pp"]) <= _TOL_FROZEN
    assert _err(r["after"], end_old, _Q["gamma_p"]) <= _TOL_FROZEN
    assert r["u10_after"] > r["u10_before"], (r["u10_before"], r["u10_after"])


@pytest.mark.parametrize("algo", ["KrylovNewton", "NewtonLineSearch"])
def test_one_shot_removal_converges_with_krylov_or_linesearch(algo):
    """Declared T5 and criteria_impl 2: a one-shot removal is a full load reversal of the
    remaining column, where plain Newton 2-cycles (probe: rc -3 after 100 iterations). With the
    algorithm switched to KrylovNewton or NewtonLineSearch at the removal step, the removal and
    2 hold steps return 0 and end in the ramp's state: syy within 1e-6, p_p and gamma_p within
    1e-9 (the rebound differs: forward Euler on the stress-dependent Eur, step size, G14)."""
    shot = _removal(algo, 2043 if algo == "KrylovNewton" else 2045)
    ramp = _removal("ramp", 2041)
    assert shot["removal_rcs"] == [0, 0, 0], shot["removal_rcs"]
    assert _err(shot["after"], ramp["after"], _Q["syy"]) <= _TOL_PATH
    assert _err(shot["after"], ramp["after"], _Q["pp"]) <= _TOL_FROZEN
    assert _err(shot["after"], ramp["after"], _Q["gamma_p"]) <= _TOL_FROZEN
    assert shot["removal_regimes"] == [[0.0]], shot["removal_regimes"]
    assert shot["u10_after"] > shot["u10_before"]


# ---------------------------------------------------------------------------------------------
#  6. the stage registry under removal, and a flip with no element
# ---------------------------------------------------------------------------------------------
def test_stage_survives_removal_of_every_element_of_the_tag():
    """Declared C6a. One-element oedometer on a `-stage 0` tag, the flip, a hold step, then the
    only element of the tag is removed; the tag's prototype keeps a reference, so the registry
    keeps stage 1 and a new element on the tag (on the same, re-zeroed nodes) hardens under a
    50 kPa oedometric load: gamma_p > 1e-8 and p_p > 1 kPa (measured 3.0e-3 and 35.0 kPa)."""
    tag = 2051
    _model()
    _hs(tag, "-stage", 0)
    _oedo_quad(tag)
    _analysis(0.1)
    assert _oedo_load(1, 20.0, 10) == [0] * 10
    ops.loadConst("-time", 0.0)
    ops.updateMaterialStage("-material", tag, "-stage", 1)
    assert ops.analyze(1) == 0
    ops.remove("element", 1)
    ops.remove("loadPattern", 1)
    for n in (1, 2, 3, 4):
        ops.setNodeDisp(n, 1, 0.0, "-commit")
        ops.setNodeDisp(n, 2, 0.0, "-commit")
    ops.loadConst("-time", 0.0)
    ops.element("quad", 2, 1, 2, 3, 4, 1.0, "PlaneStrain", tag)
    assert _r(2, 1, "pp")[0] == _PMIN            # born stress-free (POP 0): the cap at p_min
    assert _oedo_load(2, 50.0, 10) == [0] * 10
    gp, pp = _r(2, 1, "gamma_p")[0], _r(2, 1, "pp")[0]
    ops.wipe()
    assert gp > 1.0e-8 and pp > 1.0, (gp, pp)


def test_update_material_stage_without_elements_is_lost(capfd):
    """Declared C6b, quirk pin. `updateMaterialStage` on a `-stage 0` tag with no element of the
    tag in the domain: MaterialStageParameter visits domain elements only, finds none, prints
    "no effect" and raises nothing; the flip is lost, so an element created later on the tag
    runs stage 0 (elastic: gamma_p == 0 and p_p == p_min after 50 kPa). Recipe: flip after at
    least one element of the tag exists (owner question 2 (a); a repository fallback is a
    follow-up decision)."""
    tag = 2053
    _model()
    _hs(tag, "-stage", 0)
    _text(capfd)
    raised = None
    try:
        ops.updateMaterialStage("-material", tag, "-stage", 1)
    except Exception as exc:  # noqa: BLE001 -- the pin is that nothing is raised
        raised = exc
    text = _text(capfd)
    assert raised is None, ("present behaviour changed, see " + _Q_STAGE, raised)
    assert ("no effect with material tag %d" % tag) in text, text
    _oedo_quad(tag, ele=2)
    _analysis(0.1)
    assert _oedo_load(2, 50.0, 10) == [0] * 10
    gp, pp = _r(2, 1, "gamma_p")[0], _r(2, 1, "pp")[0]
    ops.wipe()
    assert gp == 0.0 and pp == _PMIN, ("present behaviour changed, see " + _Q_STAGE, gp, pp)


# ---------------------------------------------------------------------------------------------
#  7. threads: activation and removal bit-identical
# ---------------------------------------------------------------------------------------------
_THREAD_CHILD = r'''
import json, sys
sys.path.insert(0, sys.argv[1])
sys.path.insert(0, sys.argv[2])
from _testbed import ops
NT = int(sys.argv[3])
SAND = [30000.0, 30000.0, 90000.0, 0.5, 0.0, 35.0, 5.0]
CORN = ((0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0))
nid = lambda k, i: 4 * k + i + 1


def add_row(k):
    for i, (x, y) in enumerate(CORN):
        ops.node(nid(k, i), x, y, float(k))
        ops.fix(nid(k, i), 1, 1, 1 if k == 0 else 0)


def add_elem(e, mat):
    ops.element("stdBrick", e, *[nid(e - 1, i) for i in range(4)], *[nid(e, i) for i in range(4)], mat)


def weight(ptag, elems):
    loads = {}
    for e in elems:
        for k in (e - 1, e):
            for i in range(4):
                loads[nid(k, i)] = loads.get(nid(k, i), 0.0) - 18.0 / 8.0
    ops.timeSeries("Linear", ptag)
    ops.pattern("Plain", ptag, ptag)
    for n, f in sorted(loads.items()):
        ops.load(n, 0.0, 0.0, f)


def digest():
    return [float(v).hex() for n in sorted(ops.getNodeTags()) for v in ops.nodeDisp(n)]


ops.wipe()
ops.model("basic", "-ndm", 3, "-ndf", 3)
ops.nDMaterial("LadrunoHS", 2061, *SAND, "-stage", 0)
for k in range(11):
    add_row(k)
for e in range(1, 11):
    add_elem(e, 2061)
weight(1, range(1, 11))
ops.ladrunoThreads(NT)
ops.system("BandGeneral")
ops.numberer("RCM")
ops.constraints("Plain")
ops.test("NormDispIncr", 1.0e-12, 100, 0)
ops.algorithm("Newton")
ops.integrator("LoadControl", 0.1)
ops.analysis("Static")
rcs, dig = [], []
for _ in range(10):
    rcs.append(ops.analyze(1))
    dig.append(digest())
ops.loadConst("-time", 0.0)
ops.updateMaterialStage("-material", 2061, "-stage", 1)
rcs.append(ops.analyze(1))
dig.append(digest())
ops.loadConst("-time", 0.0)
u10 = ops.nodeDisp(nid(10, 0), 3)
for k in range(11, 15):
    add_row(k)
    for i in range(4):
        ops.setNodeDisp(nid(k, i), 3, u10, "-commit")
for e in range(11, 15):
    add_elem(e, 2061)
weight(2, range(11, 15))
for _ in range(10):
    rcs.append(ops.analyze(1))
    dig.append(digest())
for e in range(11, 15):
    ops.remove("element", e)
ops.remove("loadPattern", 2)
for k in range(11, 15):
    for i in range(4):
        ops.remove("sp", nid(k, i), 1)
        ops.remove("sp", nid(k, i), 2)
        ops.remove("node", nid(k, i))
ops.loadConst("-time", 0.0)
ops.algorithm("KrylovNewton")
for _ in range(3):
    rcs.append(ops.analyze(1))
    dig.append(digest())
ops.ladrunoThreads(1)
print("RESULT " + json.dumps({"build": ops.ladrunoBuild(), "rcs": rcs, "digest": dig}), flush=True)
'''


def _thread_run(n):
    code, out = run_python_script(_THREAD_CHILD, argv=[_DIST_BIN, _TESTS, str(n)])
    assert code == 0, out[-3000:]
    res = [ln for ln in out.splitlines() if ln.startswith("RESULT ")]
    assert res, out[-3000:]
    return json.loads(res[-1][len("RESULT "):]), out


def test_activation_and_removal_bit_identical_on_threads(capfd):
    """Declared C8 (criteria_impl 3). A stdBrick column, 10 elements through stage-0 gravity and
    the flip, 4 added (setNodeDisp route) and loaded, then removed in one shot (KrylovNewton):
    24 steps, each node's displacement after every step identical (float.hex) at 1 and n =
    min(4, hardware) threads; the n-thread run threads the element update at 14 elements, so
    elements constructed and destroyed on the main thread between analyses keep the WP-258 loops
    bit-identical."""
    _text(capfd)
    hw = ops.ladrunoThreads(1024)
    probe = _text(capfd)
    ops.ladrunoThreads(1)
    if "WITHOUT LADRUNO_OPENMP" in probe or "so the element loop stays SERIAL" in probe:
        pytest.skip("binary built without LADRUNO_OPENMP")
    if hw < 2:
        pytest.skip("box reports a single hardware thread")
    n = min(4, hw)
    base, _ = _thread_run(1)
    got, text = _thread_run(n)
    assert base["rcs"] == [0] * 24, base["rcs"]
    assert got["build"] == base["build"] and got["rcs"] == base["rcs"], (base["rcs"], got["rcs"])
    for s, (a, b) in enumerate(zip(base["digest"], got["digest"])):
        assert a == b, ("nodal displacements differ at step", s + 1)
    assert ("element update loop THREADED on %d threads (14 elements)" % n) in text, text[-3000:]
    assert ("element update loop THREADED on %d threads (10 elements)" % n) in text, text[-3000:]


# ---------------------------------------------------------------------------------------------
#  8. the first increment from a stress-free c' = 0 point (G20-F1)
# ---------------------------------------------------------------------------------------------
def _first_step(tag, kpa):
    _model()
    _hs(tag)
    _oedo_quad(tag)
    birth = _r(1, 1, "stress")
    _analysis(1.0)
    rcs = _oedo_load(1, kpa, 1)
    syy = _r(1, 1, "stress")[1]
    ops.wipe()
    return birth, rcs[0], syy


def test_stress_free_start_takes_a_first_increment_of_2pmin():
    """criteria_impl 4: the documented minimum. A stress-free c' = 0 point is born at the apex
    (-p_min, -p_min); a one-quad oedometer whose first vertical stress is 2 p_min (0.2 kPa)
    starts: rc 0 and syy = -2 p_min."""
    birth, rc, syy = _first_step(2071, 2.0 * _PMIN)
    assert abs(birth[0] + _PMIN) <= _TOL_ABS and abs(birth[1] + _PMIN) <= _TOL_ABS, birth
    assert rc == 0
    assert abs(syy + 2.0 * _PMIN) <= _TOL_ABS, syy


@pytest.mark.xfail(strict=True, reason=(
    "G20-F1, follow-up issue draft (#1271 family), not fixed in wave C: a stress-free c' = 0 "
    "LadrunoHS point admits only sigma = p_min I (the cap has collapsed to the apex), so a first "
    "vertical stress below about 2 p_min has no state Newton finds (0.05, 0.09, 0.11 kPa: rc -3; "
    "-substep, KrylovNewton and -sigmat do not help; -pMinRatio 1e-5 moves the threshold)"))
def test_stress_free_start_takes_a_first_increment_below_2pmin():
    """The one-quad oedometer with a first vertical stress of 0.05 kPa (half of p_min): rc 0
    and syy = -0.05 kPa. Fails today (rc -3); the strict marker forces its removal once the
    follow-up fixes the stress-free start."""
    _, rc, syy = _first_step(2073, 0.5 * _PMIN)
    assert rc == 0
    assert abs(syy + 0.5 * _PMIN) <= _TOL_ABS, syy
