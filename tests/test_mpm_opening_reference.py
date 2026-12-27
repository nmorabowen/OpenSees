"""WP-320: the numpy oracle of `mpm opening closed` checked on itself, without any OpenSees binary.

It shows, before any C++, that the three-state law of Ladruno_implementation/320_mpm_opening_memory.md
(section 3) gives rows O1, O2 and O3, that a pure open-close cycle does no net work, that the
closing tangent is the derivative of the stress, and that each mutant turns named rows red.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import mpm_opening_reference as R  # noqa: E402

pytestmark = pytest.mark.zone_a
P0 = 19.0
PATHS = R.case_paths()


def mat(k):
    return R.Mat(*R.MATS[k])


def end(name, law="closed", mutant=None):
    k, _, path = PATHS[name]
    return R.run(R.Point(mat(k), law, mutant), path)


@pytest.mark.parametrize("form", ["PS", "3D"])
@pytest.mark.parametrize("op", ["0.002", "0.01", "0.05"])
@pytest.mark.parametrize("k", ["V1", "V1D", "SAND0", "COH"])
def test_o1_volume_cycle(k, op, form):
    """O1: p comes back to p0. In 3D the path has no deviator and p is p0 exactly; in plane strain the
    path itself shears the point (eps_33 = 0), so a dilative cone keeps a little of its own volume."""
    t = end(f"cycle_{k}_{form}_{op}")
    exact = form == "3D" or k in ("V1", "SAND0")
    assert t[-1].g == 0.0
    if exact:
        assert t[-1].p == pytest.approx(P0, rel=1e-9)
    elif k == "V1D":
        assert t[-1].p == pytest.approx(P0, rel=0.01)
    if exact and k != "COH":
        assert end(f"cycle_{k}_{form}_{op}", "off")[-1].p > 1.05 * P0      # the defect of today


def test_o1_partial_cycles_do_not_ratchet():
    for name in (n for n in PATHS if n.startswith("partial")):
        t = end(name)
        k, form, _ = PATHS[name]
        assert max(x.g for x in t) > 1e-3 and t[-1].g == 0.0, name
        if form == "3D" or k in ("V1", "SAND0"):
            assert t[-1].p == pytest.approx(P0, rel=1e-9), name


def test_o2_no_shear_stress_while_open_and_strength_after_closing():
    for name in (n for n in PATHS if n.startswith(("shear", "big"))):
        k, _, _ = PATHS[name]
        m, t = mat(k), end(name)
        for x in t:
            I1 = x.sig[:3].sum()
            s = R.stress_norm(x.sig - I1 / 3.0 * R.M)
            if x.kind in (R.ENTRY, R.OPEN):
                assert s == 0.0 and I1 == pytest.approx(m.T0, rel=1e-12), name
            assert s <= m.rho * (m.T0 - I1) * (1 + 1e-10) + 1e-9, name          # never outside the cone
        assert any(x.kind == R.OPEN for x in t) and any(x.kind >= R.CLOSING_ELASTIC for x in t), name
        x = t[-1]                                                             # the last leg shears to the cone
        I1 = x.sig[:3].sum()
        assert R.stress_norm(x.sig - I1 / 3.0 * R.M) == pytest.approx(m.rho * (m.T0 - I1), rel=1e-9), name


def test_o3_dilation_is_kept():
    """Shear at falling volume strain, never at the cut-off: closed = off to the last bit."""
    for k in ("V1D", "COH"):
        m = mat(k)
        a = R.vol(-P0 / m.K)
        path = [a] + R.ramp(a, a + np.array([0.0, 0, 0, 40 * P0 / m.G, 0, 0]), 20)
        t, o = (R.run(R.Point(m, law), path) for law in ("closed", "off"))
        assert all(x.kind in (R.ELASTIC, R.CONE) for x in t) and t[-1].kind == R.CONE
        assert all((x.sig == y.sig).all() and (x.epsp == y.epsp).all() for x, y in zip(t, o))
        assert t[-1].epsp[:3].sum() > 1e-3                                    # it did dilate


def cycle_through_the_corners(m, op):
    """p0 -> apex -> open by op -> apex -> p0 with a point at every corner: the trapezoid is exact."""
    a, apex = R.vol(-P0 / m.K), R.vol(m.T0 / (3.0 * m.K))
    return a, [apex, apex + R.vol(op), apex, a]


@pytest.mark.parametrize("k", ["V1", "V1D", "SAND0", "COH"])
def test_o12_pure_cycle_does_no_net_work(k):
    m = mat(k)
    for op in (0.002, 0.01, 0.05):
        a, path = cycle_through_the_corners(m, op)
        for law, mutant, zero in (("closed", None, True), ("off", None, False), ("closed", "GAPFORGET", False)):
            pt = R.Point(m, law, mutant)
            s0 = pt.step(a).sig
            W = R.work(R.run(pt, path), a, s0) / (P0 * op)
            assert (abs(W) <= 1e-9) if zero else (W > 1.0), (k, op, law, mutant, W)


def test_o7_closing_tangent_is_the_derivative():
    """Random closing steps with shear, elastic and on the cone: C against central differences."""
    rng = np.random.default_rng(320)
    n = {R.CLOSING_ELASTIC: 0, R.CLOSING_CONE: 0}
    for i in range(400):
        m = mat(list(R.MATS)[i % 4])
        pt = R.Point(m)
        ps = bool(i % 2)
        a = R.vol(-P0 / m.K, ps)
        pt.step(a)
        g = 10 ** rng.uniform(-3.5, -1.5)
        pt.step(a + R.vol((P0 + m.T0 / 3) / m.K + g, ps))
        d = rng.normal(size=6) * P0 / m.G * 10 ** rng.uniform(-1, 1)
        if ps:
            d[[2, 4, 5]] = 0.0
        d[:3] -= d[:3].sum() / (2.0 if ps else 3.0) * np.array([1, 1, 0 if ps else 1])
        e = pt.eps_n + d - R.vol(pt.g_n + rng.uniform(0.2, 3) * P0 / m.K, ps)
        base = pt.clone()
        t = pt.trial(e)
        assert t.kind in n
        h = 1.0e-9
        kinds = {base.trial(e + s * 20 * h * np.eye(6)[j]).kind for j in range(6) for s in (1, -1)}
        if kinds != {t.kind}:
            continue                                                       # next to a switch point
        n[t.kind] += 1
        assert np.linalg.norm(t.C) > 0.0
        assert np.abs(R.fd_tangent(base, e, h) - t.C).max() <= 1e-6 * m.Ce.max()
    assert min(n.values()) >= 20, n


def test_closing_on_the_cone():
    """Kind 5 on the paths cone_*: the step that closes the gap ends on the cone, its flow is all the
    volume that stays, and its tangent is the derivative and is not symmetric. Three closings per path."""
    for name in (n for n in PATHS if n.startswith("cone")):
        k, form, path = PATHS[name]
        m, pt, n = mat(k), R.Point(mat(k)), 0
        for e in path:
            base = pt.clone()
            t = pt.step(e)
            if t.kind != R.CLOSING_CONE:
                continue
            n += 1
            I1 = t.sig[:3].sum()
            assert R.stress_norm(t.sig - I1 / 3.0 * R.M) == pytest.approx(m.rho * (m.T0 - I1), rel=1e-9), name
            grown = t.epsp[:3].sum() - base.epsp_n[:3].sum()
            assert t.gam0 > 0.0 and grown == pytest.approx(3.0 * m.rho_bar * t.gam0, rel=1e-6, abs=1e-15), name
            assert np.abs(R.fd_tangent(base, e) - t.C).max() <= 1e-6 * m.Ce.max(), name
            assert np.abs(t.C - t.C.T).max() > 1e-3 * m.Ce.max(), name
        assert n == 3, name


def test_every_kind_occurs_in_the_cases():
    """Read from the file, which the C++ gates replay step by step: every kind 0 to 5, in 3D and in
    plane strain, without and with dilation."""
    mats, cases = R.read_cases()
    for form in ("PS", "3D"):
        for dilative in (False, True):
            kinds = {s["kind"] for c in cases.values() for s in c["steps"]
                     if c["form"] == form and (mats[c["mat"]][4] > 0.0) == dilative}
            assert kinds == {R.ELASTIC, R.CONE, R.ENTRY, R.OPEN, R.CLOSING_ELASTIC, R.CLOSING_CONE}, (form, dilative)


def test_o7_open_point_has_no_stiffness():
    m = mat("V1D")
    pt = R.Point(m, floor=R.FLOOR)
    pt.step(R.vol(-P0 / m.K))
    t = pt.step(R.vol(0.01))
    e = pt.eps_n + np.array([1e-4, -5e-5, 2e-5, 1e-4, 0, 0])
    assert t.kind == R.ENTRY and pt.trial(e).kind == R.OPEN
    assert (R.fd_tangent(pt, e) == 0.0).all()
    assert (pt.trial(e).C == R.FLOOR * m.Ce).all()


def test_the_step_split():
    """The entry split lands on the fine-step answer; not splitting misses a quarter of the gap here,
    inside the bound 3 rho_bar (1 - alpha) ||de||. With rho_bar = 0 the two are the same number."""
    for k, tol in (("V1D", 1e-3), ("V1", 1e-9)):
        m = mat(k)
        a = R.vol(-P0 / m.K, True)
        b = a + R.vol(1e-2, True) + np.array([0, 0, 0, 1e-2, 0, 0])
        g = R.run(R.Point(m), [a, b])[-1]
        fine = R.run(R.Point(m), [a] + R.ramp(a, b, 2000))[-1].g
        ns = R.run(R.Point(m, "closed", "NOSPLIT"), [a, b])[-1].g
        assert g.g == pytest.approx(fine, rel=tol)
        de = R.strain_norm(R.IDEV_STRAIN @ (b - a))
        assert abs(g.g - ns) <= 3 * m.rho_bar * (1 - g.frac) * de * (1 + 1e-9) + 1e-15
        assert (abs(ns / g.g - 1) > 0.2) if k == "V1D" else (ns == pytest.approx(g.g, rel=1e-12))


def test_stress_is_continuous_at_contact_only_with_the_closed_fraction():
    """A step with shear that ends just before and just after contact. With dilation, keeping the
    whole deviatoric increment jumps by tens of kPa; the closed fraction does not."""
    jump = {}
    for k in ("V1", "V1D"):
        for mu in (None, "FULLSHEAR"):
            m = mat(k)
            pt = R.Point(m, "closed", mu)
            pt.step(R.vol(-P0 / m.K))
            pt.step(R.vol(-P0 / m.K + 0.003))
            e = pt.eps_n + np.array([0, 0, 0, 1e-3, 0, 0])
            lo, hi = (pt.trial(e - R.vol(pt.g_n * f)) for f in (1 - 1e-9, 1 + 1e-9))
            assert lo.kind == R.OPEN and hi.kind >= R.CLOSING_ELASTIC
            jump[k, mu] = np.abs(hi.sig - lo.sig).max()
    assert jump["V1", None] < 1e-5 and jump["V1D", None] < 1e-5 and jump["V1", "FULLSHEAR"] < 1e-5
    assert jump["V1D", "FULLSHEAR"] > 10.0


def test_mutants_change_the_cases():
    """GAPFORGET breaks the volume cycles; OPENDILATE breaks the dilative cases that shear while open
    and leaves the cases without dilation alone."""
    for n in ("cycle_V1_PS_0.05", "cycle_V1_3D_0.002", "partial_V1D_3D", "shear_V1_PS"):
        assert end(n, mutant="GAPFORGET")[-1].p > 1.5 * abs(end(n)[-1].p), n
    for n in ("shear_V1D_PS", "shear_V1D_3D"):
        assert abs(end(n, mutant="OPENDILATE")[-1].p / end(n)[-1].p - 1) > 0.1, n
    assert end("shear_V1_PS", mutant="OPENDILATE")[-1].p == pytest.approx(end("shear_V1_PS")[-1].p, rel=1e-12)


def test_the_cases_file_is_current():
    mats, cases = R.read_cases()
    assert mats == {k: tuple(map(float, v)) for k, v in R.MATS.items()} and set(cases) == set(PATHS)
    for name, c in cases.items():
        t = end(name)
        assert len(t) == len(c["steps"]), name
        for x, s in zip(t, c["steps"]):
            scale = max(P0, np.abs(x.sig).max())
            assert np.abs(x.eps - s["eps"]).max() <= 1e-15, name
            assert np.abs(x.sig - s["sig"]).max() <= 1e-9 * scale, name
            assert abs(x.g - s["g"]) <= 1e-12 and x.kind == s["kind"], name
            assert (s["C"] is None) == (x.kind not in (R.CLOSING_ELASTIC, R.CLOSING_CONE)), name
