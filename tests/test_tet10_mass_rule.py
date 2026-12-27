"""Regression and verification gates for TenNodeTetrahedron 14-point mass rule (#1566).

Previously, TenNodeTetrahedron::formInertiaTerms integrated N^T N with the 4
stiffness Gauss points, capping the consistent mass matrix at rank 4 per
direction (leaving 6 massless modes per direction, including the mesh-wide
corners = 6 / midsides = 1 mode) and causing unrestrained-body accelerations
under short pulses to explode.  Additionally, addInertiaLoadToUnbalance checked
rho at material point 0 only (numberGauss = 1).

These gates verify the 14-point degree-5 positive-weight rule (Walkington 2000)
for inertia terms only, leaving stiffness, stress points, and static results
untouched:
  - 14-point rule exactness on all degree <= 5 tetrahedral monomials to 1e-14
  - full rank 10 per direction, exact closed-form match to 1e-12, total mass
  - positive mass on the corners=6 / midsides=1 motion
  - inertia residual (formInertiaTerms(0)) equals M * a
  - ground load (addInertiaLoadToUnbalance) equals M * 1 * a_g
  - curved element mass, residual, and ground load vs 8x8x8 Duffy reference
  - free 3D block under a short pulse: bounded corner acceleration matching
    BezierTet10 -cMass to machine-level agreement
  - unequal density across the 4 stiffness GPs: exact linear mapping for mild
    gradients, Barth-Jespersen non-negativity guard for extreme contrasts,
    exact total mass preservation, and addInertiaLoadToUnbalance checking all 4
    material points when GP 0 has rho = 0
  - Rayleigh damping (alphaM != 0, betaK != 0) transient regression
"""
import math

import numpy as np
import pytest

from _testbed import ops

pytestmark = pytest.mark.zone_a

# Mid-edge connectivity in TenNodeTetrahedron order (note N8<->N9 swap).
EDGES = ((0, 1), (1, 2), (0, 2), (0, 3), (2, 3), (1, 3))

# Walkington (2000) Table 3.1 / Zhang-Cui-Liu (2009) Table 4.1 14-pt deg-5 rule
# (weights sum to 1/6, matching TenNodeTetrahedron::shp3d xsj convention).
_B = 0.31088591926330060980
_A = 1.0 - 3.0 * _B
_W1 = 0.01878132095300264180
_D = 0.09273525031089122640
_C = 1.0 - 3.0 * _D
_W2 = 0.01224884051939365826
_E = 0.04550370412564964949
_F = 0.5 - _E
_W3 = 0.00709100346284691107

RULE14 = (
    (_A, _B, _B, _B, _W1), (_B, _A, _B, _B, _W1),
    (_B, _B, _A, _B, _W1), (_B, _B, _B, _A, _W1),
    (_C, _D, _D, _D, _W2), (_D, _C, _D, _D, _W2),
    (_D, _D, _C, _D, _W2), (_D, _D, _D, _C, _W2),
    (_E, _E, _F, _F, _W3), (_E, _F, _E, _F, _W3),
    (_E, _F, _F, _E, _W3), (_F, _E, _E, _F, _W3),
    (_F, _E, _F, _E, _W3), (_F, _F, _E, _E, _W3),
)

_SKEW_VERTS = np.array([
    [0.0, 0.0, 0.0],
    [1.2, 0.1, -0.05],
    [0.3, 0.9, 0.15],
    [0.2, 0.1, 1.1],
], dtype=float)


def _straight_coords(verts=_SKEW_VERTS):
    mids = np.array([0.5 * (verts[a] + verts[b]) for a, b in EDGES], dtype=float)
    return np.vstack([verts, mids])


def _curved_coords():
    P = _straight_coords().copy()
    # Perturb several mid-edge nodes (~5% of edge length), keeping detJ > 0 everywhere.
    P[4] += np.array([0.0, 0.05, 0.02])
    P[5] += np.array([0.04, 0.03, -0.02])
    P[7] += np.array([-0.03, 0.02, 0.04])
    return P


def _tet_vol(verts):
    J = np.column_stack([verts[1] - verts[0], verts[2] - verts[0], verts[3] - verts[0]])
    return float(np.linalg.det(J)) / 6.0


def _closed_form_unit_mass():
    """Exact 10x10 scalar consistent mass matrix divided by (rho * V)."""
    M = np.zeros((10, 10), dtype=float)
    for i in range(4):
        for j in range(4):
            M[i, j] = 6.0 if i == j else 1.0
        for m, edge in enumerate(EDGES):
            M[i, 4 + m] = M[4 + m, i] = -4.0 if i in edge else -6.0
    for m, e1 in enumerate(EDGES):
        for n, e2 in enumerate(EDGES):
            shared = len(set(e1) & set(e2))
            M[4 + m, 4 + n] = {2: 32.0, 1: 16.0, 0: 8.0}[shared]
    return M / 420.0


def _shape_N(z0, z1, z2, z3):
    return np.array([
        z0 * (2.0 * z0 - 1.0),
        z1 * (2.0 * z1 - 1.0),
        z2 * (2.0 * z2 - 1.0),
        z3 * (2.0 * z3 - 1.0),
        4.0 * z0 * z1,
        4.0 * z1 * z2,
        4.0 * z2 * z0,
        4.0 * z0 * z3,
        4.0 * z2 * z3,
        4.0 * z1 * z3,
    ], dtype=float)


def _xsj(z0, z1, z2, z3, P):
    """Exact raw Jacobian determinant (6*Jdet) matching TenNodeTetrahedron::shp3d."""
    c0, c1, c2, c3 = 4.0 * z0 - 1.0, 4.0 * z1 - 1.0, 4.0 * z2 - 1.0, 4.0 * z3 - 1.0
    f0, f1, f2, f3 = 4.0 * z0, 4.0 * z1, 4.0 * z2, 4.0 * z3
    J = np.empty((3, 3), dtype=float)
    for d in range(3):
        x = P[:, d]
        j1 = x[0] * c0 + x[4] * f1 + x[6] * f2 + x[7] * f3
        j2 = x[1] * c1 + x[4] * f0 + x[5] * f2 + x[9] * f3
        j3 = x[2] * c2 + x[5] * f1 + x[6] * f0 + x[8] * f3
        j4 = x[3] * c3 + x[7] * f0 + x[8] * f2 + x[9] * f1
        J[d, 0] = j2 - j1
        J[d, 1] = j3 - j1
        J[d, 2] = j4 - j1
    return float(np.linalg.det(J))


def _duffy_curved_mass(P, rho, order=8):
    """High-order collapsed Duffy quadrature (exact to degree 2*order-1) for curved tet10."""
    gx, gw = np.polynomial.legendre.leggauss(order)
    t = 0.5 * (gx + 1.0)
    wt = 0.5 * gw
    M10 = np.zeros((10, 10), dtype=float)
    vol = 0.0
    for a, wa in zip(t, wt):
        om_a = 1.0 - a
        for b, wb in zip(t, wt):
            om_b = 1.0 - b
            w_ab = wa * wb * (om_a * om_a) * om_b
            for c, wc in zip(t, wt):
                z0 = a
                z1 = om_a * b
                z2 = om_a * om_b * c
                z3 = 1.0 - z0 - z1 - z2
                jdet = _xsj(z0, z1, z2, z3, P)
                assert jdet > 0.0
                w = w_ab * wc * jdet
                vol += w
                N = _shape_N(z0, z1, z2, z3)
                M10 += (rho * w) * np.outer(N, N)
    return M10, vol


def _build_single_element(P, E=2.0e5, nu=0.25, rho=2.4):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for i, xyz in enumerate(P, start=1):
        ops.node(i, float(xyz[0]), float(xyz[1]), float(xyz[2]))
    ops.nDMaterial("ElasticIsotropic", 1, E, nu, rho)
    ops.element("TenNodeTetrahedron", 1, *range(1, 11), 1)


def _extract_M_K():
    """Extract 30x30 M and K matrices of the current 1-element free model."""
    out = []
    for m_fac, k_fac in ((1.0, 0.0), (0.0, 1.0)):
        ops.wipeAnalysis()
        ops.constraints("Plain")
        ops.numberer("Plain")
        ops.system("FullGeneral")
        ops.algorithm("Linear")
        ops.integrator("GimmeMCK", m_fac, 0.0, k_fac)
        ops.analysis("Transient", "-noWarnings")
        ops.analyze(1, 0.0)
        out.append(np.array(ops.printA("-ret"), dtype=float).reshape(30, 30))
    ops.wipeAnalysis()
    return out[0], out[1]


def _ground_reactions(P, direction, ag, rho=2.4, param_rho0=None):
    _build_single_element(P, rho=rho)
    if param_rho0 is not None:
        ops.parameter(1, "element", 1, "rho")
        ops.updateParameter(1, float(param_rho0))
    for i in range(1, 11):
        ops.fix(i, 1, 1, 1)
    ops.timeSeries("Constant", 1)
    ops.pattern("UniformExcitation", 1, direction, "-accel", 1, "-fact", float(ag))
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.algorithm("Linear")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static", "-noWarnings")
    assert ops.analyze(1) == 0
    ops.reactions()
    return np.array([v for i in range(1, 11) for v in ops.nodeReaction(i)], dtype=float)


def _check_inertia_residual(P, rho=2.4, param_rho0=None):
    """Verify formInertiaTerms(0) == M * a on a free 1-element Newmark step."""
    _build_single_element(P, E=2.0e5, nu=0.25, rho=rho)
    if param_rho0 is not None:
        ops.parameter(1, "element", 1, "rho")
        ops.updateParameter(1, float(param_rho0))
    M, K = _extract_M_K()

    # Load includes the corners=6 / midsides=1 pattern (massless on the old 4-pt rule)
    # plus distinct components in all 3 directions.
    F = np.zeros(30, dtype=float)
    for n in range(10):
        w = 6.0 if n < 4 else 1.0
        F[3 * n + 0] = 10.0 * w + 0.7 * (n + 1)
        F[3 * n + 1] = -5.0 * w + 1.3 * (n - 4)
        F[3 * n + 2] = 3.0 * w - 0.9 * (n % 3)

    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    for n in range(10):
        ops.load(n + 1, float(F[3 * n]), float(F[3 * n + 1]), float(F[3 * n + 2]))

    dt = 1.0e-3
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormUnbalance", 1.0e-12, 20)
    ops.algorithm("Newton")
    ops.integrator("Newmark", 0.5, 0.25)
    ops.analysis("Transient", "-noWarnings")
    assert ops.analyze(1, dt) == 0

    u = np.array([v for i in range(1, 11) for v in ops.nodeDisp(i)], dtype=float)
    a = np.array([v for i in range(1, 11) for v in ops.nodeAccel(i)], dtype=float)
    f_static = np.array(ops.eleResponse(1, "forces"), dtype=float)
    f_inertia = F - f_static

    assert np.allclose(f_static, K @ u, rtol=1.0e-11, atol=1.0e-11)
    assert np.allclose(f_inertia, M @ a, rtol=1.0e-11, atol=1.0e-11)

    # Also cross-check against direct linear Newmark solve (K + 4/dt^2 * M) u = F.
    u_exact = np.linalg.solve(K + (4.0 / (dt * dt)) * M, F)
    a_exact = (4.0 / (dt * dt)) * u_exact
    assert np.allclose(a, a_exact, rtol=1.0e-11, atol=1.0e-11)
    return M, a


def _structured_tet10_block(dims, divs):
    """Structured conforming 6-tet Kuhn mesh of a 3D box with quadratic mid-edges."""
    Lx, Ly, Lz = dims
    nx, ny, nz = divs
    # Corner grid nodes
    xs = np.linspace(0.0, Lx, nx + 1)
    ys = np.linspace(0.0, Ly, ny + 1)
    zs = np.linspace(0.0, Lz, nz + 1)

    coords = []
    cid = {}
    for k in range(nz + 1):
        for j in range(ny + 1):
            for i in range(nx + 1):
                cid[(i, j, k)] = len(coords)
                coords.append([xs[i], ys[j], zs[k]])

    # 6 Kuhn tetrahedra decomposing [0,1]^3 along the (0,0,0)->(1,1,1) diagonal.
    # All 6 have positive orientation (det([v1-v0, v2-v0, v3-v0]) > 0).
    kuhn = (
        ((0, 0, 0), (1, 0, 0), (1, 1, 0), (1, 1, 1)),
        ((0, 0, 0), (1, 1, 0), (0, 1, 0), (1, 1, 1)),
        ((0, 0, 0), (0, 1, 0), (0, 1, 1), (1, 1, 1)),
        ((0, 0, 0), (0, 1, 1), (0, 0, 1), (1, 1, 1)),
        ((0, 0, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1)),
        ((0, 0, 0), (1, 0, 1), (1, 0, 0), (1, 1, 1)),
    )

    mid_map = {}
    tets = []
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                for tet_local in kuhn:
                    verts = [cid[(i + dx, j + dy, k + dz)] for dx, dy, dz in tet_local]
                    v_xyz = np.array([coords[v] for v in verts], dtype=float)
                    if _tet_vol(v_xyz) < 0.0:
                        verts[1], verts[2] = verts[2], verts[1]
                    mids = []
                    for a, b in EDGES:
                        va, vb = verts[a], verts[b]
                        key = (va, vb) if va < vb else (vb, va)
                        if key not in mid_map:
                            mid_map[key] = len(coords)
                            coords.append([
                                0.5 * (coords[va][0] + coords[vb][0]),
                                0.5 * (coords[va][1] + coords[vb][1]),
                                0.5 * (coords[va][2] + coords[vb][2]),
                            ])
                        mids.append(mid_map[key])
                    tets.append(verts + mids)

    return np.array(coords, dtype=float), np.array(tets, dtype=int)


def test_quadrature_rule_exact_to_degree_5():
    """All 126 barycentric monomials of degree <= 5 integrate to 1e-14 with w > 0."""
    assert len(RULE14) == 14
    for z0, z1, z2, z3, w in RULE14:
        assert w > 0.0
        assert min(z0, z1, z2, z3) > 0.0
        assert abs(z0 + z1 + z2 + z3 - 1.0) < 1.0e-15

    max_err = 0.0
    for deg in range(6):
        for p in range(deg + 1):
            for q in range(deg - p + 1):
                for r in range(deg - p - q + 1):
                    s = deg - p - q - r
                    exact = (
                        math.factorial(p) * math.factorial(q)
                        * math.factorial(r) * math.factorial(s)
                        / math.factorial(deg + 3)
                    )
                    approx = sum(
                        w * (z0 ** p) * (z1 ** q) * (z2 ** r) * ((1.0 - z0 - z1 - z2) ** s)
                        for z0, z1, z2, _z3, w in RULE14
                    )
                    max_err = max(max_err, abs(approx - exact))
    assert max_err < 1.0e-14


def test_straight_mass_rank_closed_form_total_and_61_mode():
    """Straight-sided skewed tet10: rank 10/dir, closed-form to 1e-12, total mass, 6/1 mode."""
    rho = 2.4
    P = _straight_coords()
    V = _tet_vol(P[:4])
    assert V > 0.0

    _build_single_element(P, rho=rho)
    M, _K = _extract_M_K()

    M_exact_10 = rho * V * _closed_form_unit_mass()
    M_exact_30 = np.kron(M_exact_10, np.eye(3))

    assert np.allclose(M, M.T, atol=1.0e-14)
    assert np.max(np.abs(M - M_exact_30)) <= 1.0e-12 * np.max(np.abs(M_exact_30))

    # Corner-6 / midside-1 motion: vanishes at all 4 stiffness GPs (massless on base).
    v61 = np.array([6.0, 6.0, 6.0, 6.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0], dtype=float)
    exact_61 = float(v61 @ M_exact_10 @ v61)
    assert exact_61 > 0.0

    for d in range(3):
        Md = M[d::3, d::3]
        eigs = np.linalg.eigvalsh(Md)
        rank = int(np.sum(eigs > 1.0e-9 * np.max(np.abs(eigs))))
        assert rank == 10, f"direction {d} has rank {rank}, expected 10 (eigs={eigs})"
        assert eigs[0] > 0.0
        assert float(Md.sum()) == pytest.approx(rho * V, rel=1.0e-12)
        assert float(v61 @ Md @ v61) == pytest.approx(exact_61, rel=1.0e-12)


def test_inertia_residual_equals_M_times_a():
    """Inertia residual from formInertiaTerms(0) matches M * a on straight and curved tets."""
    P = _straight_coords()
    M, _a = _check_inertia_residual(P, rho=2.4)
    # Fail on base even if M and f_inertia matched each other with the wrong rank-4 matrix:
    V = _tet_vol(P[:4])
    assert np.allclose(M, np.kron(2.4 * V * _closed_form_unit_mass(), np.eye(3)), rtol=1.0e-12)


def test_ground_load_equals_M_times_1_times_ag():
    """UniformExcitation ground load equals exact M * 1 * a_g in all 3 directions."""
    rho = 2.4
    ag = 3.5
    P = _straight_coords()
    V = _tet_vol(P[:4])
    M_exact = np.kron(rho * V * _closed_form_unit_mass(), np.eye(3))

    _build_single_element(P, rho=rho)
    M, _K = _extract_M_K()

    for d in (1, 2, 3):
        r = np.zeros(30, dtype=float)
        r[(d - 1)::3] = 1.0
        got = _ground_reactions(P, d, ag, rho=rho)
        assert np.allclose(got, M @ r * ag, rtol=1.0e-12, atol=1.0e-12)
        assert np.allclose(got, M_exact @ r * ag, rtol=1.0e-12, atol=1.0e-12)
        assert float(got[(d - 1)::3].sum()) == pytest.approx(rho * V * ag, rel=1.0e-12)


def test_curved_element_against_high_order_duffy_reference():
    """Curved tet10: rank 10/dir, exact total mass, close to 8x8x8 Duffy reference."""
    rho = 2.4
    P = _curved_coords()
    M_duffy_10, V_curved = _duffy_curved_mass(P, rho=rho, order=8)
    M_duffy_30 = np.kron(M_duffy_10, np.eye(3))

    # Expected 14-point quadrature result on the curved element.
    M_14_10 = np.zeros((10, 10), dtype=float)
    for z0, z1, z2, z3, w in RULE14:
        N = _shape_N(z0, z1, z2, z3)
        M_14_10 += (rho * w * _xsj(z0, z1, z2, z3, P)) * np.outer(N, N)
    M_14_30 = np.kron(M_14_10, np.eye(3))

    _build_single_element(P, rho=rho)
    M, _K = _extract_M_K()

    for d in range(3):
        Md = M[d::3, d::3]
        eigs = np.linalg.eigvalsh(Md)
        assert int(np.sum(eigs > 1.0e-9 * np.max(eigs))) == 10
        # Volume det(J) has degree 3 <= 5, so total mass is exact even when curved.
        assert float(Md.sum()) == pytest.approx(rho * V_curved, rel=1.0e-12)

    # Matches our independent 14-pt curved integration to machine precision.
    assert np.max(np.abs(M - M_14_30)) <= 1.0e-12 * np.max(np.abs(M_14_30))
    # Close to exact degree-7 Duffy integral (base 4-pt error is > 0.3 and rank 4).
    rel_err = np.max(np.abs(M - M_duffy_30)) / np.max(np.abs(M_duffy_30))
    assert rel_err < 5.0e-4, f"curved 14-pt vs Duffy error too large: {rel_err:.3e}"

    # Verify curved inertia residual and ground load use the exact same curved matrix.
    _check_inertia_residual(P, rho=rho)
    r = np.zeros(30, dtype=float)
    r[0::3] = 1.0
    got = _ground_reactions(P, 1, 2.0, rho=rho)
    assert np.allclose(got, M @ r * 2.0, rtol=1.0e-12, atol=1.0e-12)


def test_free_block_short_pulse_against_beziertet10_cmass():
    """Free 3D block under a short face pulse matches BezierTet10 -cMass corner accel."""
    E, nu, rho = 1000.0, 0.3, 1.0
    dims = (3.0, 2.0, 1.2)
    X, T = _structured_tet10_block(dims, (3, 2, 2))  # 72 tet10 elements, 175 nodes
    n_nodes = len(X)

    # Consistent Lagrange face traction on x = 0 (total force = 1 in +x):
    # for a quadratic triangle, corner integrals vanish and each mid-edge gets A/3.
    f_lag = np.zeros(n_nodes, dtype=float)
    area_tot = 0.0
    for c in T:
        for fc in ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)):
            pts = X[c[list(fc)]]
            if np.all(np.abs(pts[:, 0]) < 1.0e-9):
                area = 0.5 * float(np.linalg.norm(np.cross(pts[1] - pts[0], pts[2] - pts[0])))
                for a, b in ((0, 1), (1, 2), (0, 2)):
                    edge = tuple(sorted((fc[a], fc[b])))
                    m = next(k for k, ed in enumerate(EDGES) if tuple(sorted(ed)) == edge)
                    f_lag[c[4 + m]] += area / 3.0
                area_tot += area
    f_lag /= area_tot

    # Map Lagrange nodal loads to Bernstein control loads via B^T f_lag so both
    # elements solve the identical continuous Galerkin problem on the same mesh.
    f_bez = f_lag.copy()
    seen_mid = set()
    for c in T:
        for m, (a, b) in enumerate(EDGES):
            mid = int(c[4 + m])
            if mid in seen_mid:
                continue
            seen_mid.add(mid)
            val = f_lag[mid]
            if val != 0.0:
                f_bez[mid] = 0.5 * val
                f_bez[c[a]] += 0.25 * val
                f_bez[c[b]] += 0.25 * val

    # Far-face corner node (corners have identical values in Lagrange and Bernstein).
    corners = np.zeros(n_nodes, dtype=bool)
    corners[np.unique(T[:, :4])] = True
    probe = int(np.flatnonzero(corners & (np.abs(X[:, 0] - dims[0]) < 1.0e-9))[0]) + 1

    # P-wave speed c_p = sqrt(E*(1-nu)/((1+nu)*(1-2*nu)*rho)) ~ 36.7
    cp = math.sqrt(E * (1.0 - nu) / ((1.0 + nu) * (1.0 - 2.0 * nu) * rho))
    tp = dims[0] / cp
    dt = tp / 25.0
    nsteps = 120

    hist = {}
    for kind, extra, fload in (
        ("TenNodeTetrahedron", (), f_lag),
        ("BezierTet10", ("-cMass",), f_bez),
    ):
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 3)
        for i, xyz in enumerate(X, start=1):
            ops.node(i, float(xyz[0]), float(xyz[1]), float(xyz[2]))
        ops.nDMaterial("ElasticIsotropic", 1, E, nu, rho)
        for e, c in enumerate(T, start=1):
            ops.element(kind, e, *[int(v) + 1 for v in c], 1, *extra)
        ops.timeSeries("Trig", 1, 0.0, tp, 2.0 * tp)
        ops.pattern("Plain", 1, 1)
        for i, fx in enumerate(fload, start=1):
            if fx != 0.0:
                ops.load(i, float(fx), 0.0, 0.0)
        ops.constraints("Plain")
        ops.numberer("RCM")
        ops.system("UmfPack")
        ops.algorithm("Linear")
        ops.integrator("Newmark", 0.5, 0.25)
        ops.analysis("Transient", "-noWarnings")
        rows = []
        for _ in range(nsteps):
            assert ops.analyze(1, dt) == 0
            rows.append((ops.nodeDisp(probe, 1), ops.nodeVel(probe, 1), ops.nodeAccel(probe, 1)))
        hist[kind] = np.array(rows, dtype=float)

    tet = hist["TenNodeTetrahedron"]
    bez = hist["BezierTet10"]
    # On the base 4-pt mass, peak corner acceleration explodes due to the massless 6/1 mode.
    for col, name in ((2, "acc"), (1, "vel"), (0, "disp")):
        peak_ref = float(np.max(np.abs(bez[:, col])))
        assert peak_ref > 0.0
        max_diff = float(np.max(np.abs(tet[:, col] - bez[:, col])))
        assert max_diff <= 1.0e-7 * peak_ref, (
            f"free block {name}: peak_tet={np.max(np.abs(tet[:, col])):.4g}, "
            f"peak_bez={peak_ref:.4g}, max_diff={max_diff:.3e}"
        )


def test_unequal_density_linear_map_guard_and_ground_load():
    """Unequal GP densities: exact linear map, non-negativity guard, all-4-GP ground check."""
    P = _straight_coords()
    V = _tet_vol(P[:4])
    xsj = 6.0 * V
    sqrt5 = math.sqrt(5.0)
    beta = (5.0 - sqrt5) / 20.0

    def expected_M10(rhos):
        avg = sum(rhos) / 4.0
        raw = [
            sum(((z[k] - beta) * sqrt5) * rhos[k] for k in range(4))
            for z in (p[:4] for p in RULE14)
        ]
        rmin = min(raw)
        if min(rhos) >= 0.0 and avg > 0.0 and rmin < 0.0:
            theta = avg / (avg - rmin)
            rho14 = [max(0.0, avg + theta * (r - avg)) for r in raw]
        else:
            rho14 = raw
        M10 = np.zeros((10, 10), dtype=float)
        for (z0, z1, z2, z3, w), rq in zip(RULE14, rho14):
            N = _shape_N(z0, z1, z2, z3)
            M10 += (rq * w * xsj) * np.outer(N, N)
        return M10

    # TenNodeTetrahedron::setParameter forwards to materialPointers[0] only, so
    # updating "rho" creates unequal densities [rho0_new, 2.0, 2.0, 2.0].
    # Case 1 (4.0): mild gradient -> exact unconstrained linear field (theta = 1).
    # Case 2 (0.0): GP0 == 0 -> tests BOTH the non-negativity slope limiter AND
    #               addInertiaLoadToUnbalance checking all 4 points (not GP 0 only).
    # Case 3 (20.0): steep 10x contrast -> triggers non-negativity slope limiter.
    for rho0_new in (4.0, 0.0, 20.0):
        rhos = (rho0_new, 2.0, 2.0, 2.0)
        avg_rho = sum(rhos) / 4.0
        M_exp = np.kron(expected_M10(rhos), np.eye(3))

        _build_single_element(P, rho=2.0)
        ops.parameter(1, "element", 1, "rho")
        ops.updateParameter(1, float(rho0_new))
        M, _K = _extract_M_K()

        assert np.max(np.abs(M - M_exp)) <= 1.0e-12 * np.max(np.abs(M_exp))
        for d in range(3):
            Md = M[d::3, d::3]
            eigs = np.linalg.eigvalsh(Md)
            assert int(np.sum(eigs > 1.0e-9 * np.max(eigs))) == 10
            assert eigs[0] > 0.0
            assert float(Md.sum()) == pytest.approx(avg_rho * V, rel=1.0e-12)

        # Inertia residual uses the exact same mapped/guarded mass matrix.
        _check_inertia_residual(P, rho=2.0, param_rho0=rho0_new)

        # Ground load uses the exact same matrix and does NOT early-return when rho0 == 0.
        ag = 2.5
        r = np.zeros(30, dtype=float)
        r[0::3] = 1.0
        got = _ground_reactions(P, 1, ag, rho=2.0, param_rho0=rho0_new)
        assert np.allclose(got, M @ r * ag, rtol=1.0e-12, atol=1.0e-12)
        assert float(got[0::3].sum()) == pytest.approx(avg_rho * V * ag, rel=1.0e-12)


def test_rayleigh_damping_dynamic_regression():
    """Transient step with alphaM and betaK Rayleigh damping matches discrete Newmark."""
    P = _straight_coords()
    _build_single_element(P, E=2.0e5, nu=0.25, rho=2.4)
    M_full, K_full = _extract_M_K()

    alphaM, betaK = 0.2, 0.01
    dt = 0.01
    # Fix the base face (nodes 1, 2, 3, 5, 6, 7); leave apex + 3 edges free (4, 8, 9, 10).
    fixed_nodes = (1, 2, 3, 5, 6, 7)
    free_nodes = (4, 8, 9, 10)
    for n in fixed_nodes:
        ops.fix(n, 1, 1, 1)

    ops.rayleigh(alphaM, betaK, 0.0, 0.0)
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(4, 15.0, -7.0, 4.0)

    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormUnbalance", 1.0e-12, 20)
    ops.algorithm("Newton")
    ops.integrator("Newmark", 0.5, 0.25)
    ops.analysis("Transient", "-noWarnings")
    for _ in range(5):
        assert ops.analyze(1, dt) == 0

    free_dofs = [3 * (n - 1) + d for n in free_nodes for d in range(3)]
    M = M_full[np.ix_(free_dofs, free_dofs)]
    K = K_full[np.ix_(free_dofs, free_dofs)]
    C = alphaM * M + betaK * K
    F = np.zeros(len(free_dofs), dtype=float)
    F[0:3] = [15.0, -7.0, 4.0]

    # Reference Newmark (gamma=0.5, beta=0.25) over 5 steps.
    c0 = 4.0 / (dt * dt)
    c1 = 2.0 / dt
    Keff = K + c1 * C + c0 * M
    u = np.zeros_like(F)
    v = np.zeros_like(F)
    a = np.zeros_like(F)
    for _ in range(5):
        rhs = F + M @ (c0 * u + (4.0 / dt) * v + a) + C @ (c1 * u + v)
        u1 = np.linalg.solve(Keff, rhs)
        a1 = c0 * (u1 - u) - (4.0 / dt) * v - a
        v1 = v + 0.5 * dt * (a + a1)
        u, v, a = u1, v1, a1

    u_ops = np.array([v for n in free_nodes for v in ops.nodeDisp(n)], dtype=float)
    a_ops = np.array([v for n in free_nodes for v in ops.nodeAccel(n)], dtype=float)
    assert np.allclose(u_ops, u, rtol=1.0e-10, atol=1.0e-10)
    assert np.allclose(a_ops, a, rtol=1.0e-10, atol=1.0e-10)
