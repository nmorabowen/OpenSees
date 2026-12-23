"""UW `DruckerPrager`: the kinematic part of the linear hardening has the right sign.

`theta` splits the hardening modulus H: theta*H is isotropic, (1 - theta)*H is kinematic. The
return map solves for the multiplier with the hardening of both parts, but the back stress was
then moved by -(2/3)(1 - theta)*H*gamma*n instead of +. So the returned point was off the yield
surface, theta = 0 softened, and theta = 0.5 was perfectly plastic. theta = 1 or H = 0 has no
back stress and was right.

Two oracles, neither taken from the material's code:

* rho = 0 on a proportional deviatoric path is one-dimensional linear hardening. In terms of the
  equivalent shear (tau, gamma) the line has slope G*H/(3G + H) after yield for every theta, and
  a reversal yields after an elastic range of twice the current radius: smaller for theta = 0
  (Bauschinger effect) than for theta = 1. Radial return is exact here, so the step size is free.
* On any path, the plastic strain read back from the stress and strain gives Prager's back stress
  beta = (2/3)(1 - theta)*H*e_p and the accumulated alpha. The point must be on that surface.

One element, every displacement prescribed: `quad` reaches DruckerPragerPlaneStrain and
`stdBrick` reaches DruckerPrager3D. The brick path uses all six strain components, so a wrong
factor on the shear terms would show.
"""
import math
import os
import sys

import numpy as np
import pytest

_DIST_BIN = os.environ.get("LADRUNO_DIST_BIN") or os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "dist", "bin")
if os.path.isdir(_DIST_BIN) and _DIST_BIN not in sys.path:
    sys.path.insert(0, _DIST_BIN)

from _testbed import ops  # noqa: E402

pytestmark = [pytest.mark.zone_a]

K, G, SY, H = 5.0e4, 2.0e4, 30.0, 8.0e3
THETAS = [0.0, 0.5, 1.0]
R0 = math.sqrt(2.0 / 3.0) * SY          # initial radius, ||s - beta||
VOIGT = [(0, 0), (1, 1), (2, 2), (0, 1), (1, 2), (2, 0)]
NODES = {
    "quad": [(0, 0), (1, 0), (1, 1), (0, 1)],
    "stdBrick": [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0),
                 (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)],
}


def _drive(element, theta, strains, rho=0.0, rho_bar=0.0):
    """Impose u = eps.x for each 3x3 strain in turn; return [(eps, sig, ||eta||)], 3x3 arrays."""
    coords = np.array(NODES[element], dtype=float)
    ndm = coords.shape[1]
    ops.wipe()
    ops.model("basic", "-ndm", ndm, "-ndf", ndm)
    for i, x in enumerate(coords, start=1):
        ops.node(i, *map(float, x))
    # K G sigma_y rho rho_bar Kinf Ko delta1 delta2 H theta density
    ops.nDMaterial("DruckerPrager", 1, K, G, SY, rho, rho_bar, 0.0, 0.0, 0.0, 0.0, H, theta, 0.0)
    if element == "quad":
        ops.element("quad", 1, 1, 2, 3, 4, 1.0, "PlaneStrain", 1)
    else:
        ops.element("stdBrick", 1, *range(1, 9), 1)

    # one Path series per dof, so any strain history can be prescribed
    u = np.array([coords @ e[:ndm, :ndm] for e in strains])
    tag = 0
    for i in range(len(coords)):
        for j in range(ndm):
            tag += 1
            hist = [0.0, *map(float, u[:, i, j])]
            ops.timeSeries("Path", tag, "-dt", 1.0, "-values", *hist, hist[-1])
            ops.pattern("Plain", tag, tag)
            ops.sp(i + 1, j + 1, 1.0)
    ops.constraints("Penalty", 1.0e14, 1.0e14)
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", 1.0e-12, 50, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static", "-noWarnings")

    out = []
    for e in strains:
        assert ops.analyze(1) == 0
        s = ops.eleResponse(1, "material", 1, "stress")
        sig = np.zeros((3, 3))
        for v, (a, b) in zip(s, VOIGT if ndm == 3 else [(0, 0), (1, 1), (0, 1)]):
            sig[a, b] = sig[b, a] = v
        state = ops.eleResponse(1, "material", 1, "state")
        if ndm == 2:                    # the plane-strain response has no s_zz: take it from I1
            sig[2, 2] = state[0] - sig[0, 0] - sig[1, 1]
        out.append((e, sig, state[1]))
    ops.wipe()
    return out


def _dev(a):
    return a - np.trace(a) / 3.0 * np.eye(3)


# ---------------------------------------------------------------------------------------------
# the exact line, with one reversal
# ---------------------------------------------------------------------------------------------
G_MAX, G_MIN = 6.0e-3, -3.0e-3


def _exact(gamma, theta, reversed_):
    """tau(gamma) for 0 -> G_MAX, then back down."""
    slope = G * H / (3.0 * G + H)
    k0 = SY / math.sqrt(3.0)
    if not reversed_:
        return min(G * gamma, k0 + slope * (gamma - k0 / G))
    tau_top = k0 + slope * (G_MAX - k0 / G)
    gamma_p = G_MAX - tau_top / G
    k_top = k0 + theta * H * gamma_p / 3.0       # only the isotropic part grows the surface
    gamma_y = G_MAX - 2.0 * k_top / G
    if gamma >= gamma_y:
        return tau_top - G * (G_MAX - gamma)
    return tau_top - 2.0 * k_top - slope * (gamma_y - gamma)


_SHEAR = np.array([[0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 0.0]])
_MIXED = np.array([[1.0, 0.4, -0.3], [0.4, -0.6, 0.5], [-0.3, 0.5, -0.4]])


@pytest.mark.parametrize("theta", THETAS)
@pytest.mark.parametrize("element, direction", [("quad", _SHEAR), ("stdBrick", _MIXED)],
                         ids=["plane_strain_simple_shear", "brick_mixed_direction"])
def test_shear_and_reversal_follow_the_exact_line(element, direction, theta):
    d = direction / np.linalg.norm(direction)
    up = np.linspace(0.0, G_MAX, 21)[1:]
    down = np.linspace(G_MAX, G_MIN, 31)[1:]
    gammas = np.concatenate([up, down])
    res = _drive(element, theta, [g / math.sqrt(2.0) * d for g in gammas])

    k0 = SY / math.sqrt(3.0)
    bad = []
    for n, (g, (_, sig, _)) in enumerate(zip(gammas, res)):
        tau = float(np.sum(sig * d)) / math.sqrt(2.0)
        want = _exact(g, theta, n >= len(up))
        if abs(tau - want) > 1.0e-3 * k0:
            bad.append(f"gamma {g:+.5f}: tau {tau:.4f}, exact {want:.4f}")
        # nothing off the path direction: beta moves along n, shear terms included
        assert np.linalg.norm(sig - math.sqrt(2.0) * tau * d) < 1.0e-6 * k0
    assert not bad, f"theta {theta}: {len(bad)} of {len(gammas)} steps off, first and last: " \
                    f"{bad[0]}; {bad[-1]}"


# ---------------------------------------------------------------------------------------------
# the committed point is on the yield surface
# ---------------------------------------------------------------------------------------------
def _path(confined):
    """xy shear, its reversal, then yz shear at the held xy strain (n turns)."""
    base = -2.0e-4 * np.eye(3) if confined else np.zeros((3, 3))
    legs = [((0, 1), 0.0, 3.0e-3, 10), ((0, 1), 3.0e-3, -2.0e-3, 15), ((1, 2), 0.0, 3.0e-3, 10)]
    eps, strains = base.copy(), [base.copy()]
    for (a, b), start, end, n in legs:
        for v in np.linspace(start, end, n + 1)[1:]:
            eps[a, b] = eps[b, a] = v
            strains.append(eps.copy())
    return strains


@pytest.mark.parametrize("theta", THETAS)
@pytest.mark.parametrize("rho, rho_bar", [(0.0, 0.0), (0.2, 0.1)], ids=["von_mises", "cone"])
def test_committed_point_is_on_the_yield_surface(rho, rho_bar, theta):
    res = _drive("stdBrick", theta, _path(rho > 0.0), rho, rho_bar)
    alpha, ep_old, plastic = 0.0, np.zeros((3, 3)), 0
    for n, (eps, sig, eta_code) in enumerate(res):
        ep = _dev(eps) - _dev(sig) / (2.0 * G)
        dep = np.linalg.norm(ep - ep_old)
        alpha += math.sqrt(2.0 / 3.0) * dep
        ep_old = ep
        beta = 2.0 / 3.0 * (1.0 - theta) * H * ep
        radius = math.sqrt(2.0 / 3.0) * (SY + theta * H * alpha) - rho * np.trace(sig)
        eta = np.linalg.norm(_dev(sig) - beta)
        assert eta < radius + 1.0e-6 * R0, f"step {n}: ||s - beta|| {eta:.4f}, radius {radius:.4f}"
        # the norm the `state` recorder reports is the same one
        assert eta_code == pytest.approx(eta, abs=1.0e-6 * R0)
        if dep > 1.0e-8:
            plastic += 1
            assert eta == pytest.approx(radius, abs=1.0e-6 * R0), f"plastic step {n}"
    assert plastic >= 15, plastic
