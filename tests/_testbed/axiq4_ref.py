# ------------------------------------------------------------------------------
# Ladruno OpenSees fork — file added by the Ladruno project
# Author:    Nicolas Mora Bowen — APE Ingenieria (ladruno.com)
# Provenance: Original fork-authored source; not present in upstream OpenSees.
# License:   See root LICENSE.md (upstream academic/non-commercial terms apply
#            to upstream-derived portions; fork additions are (c) the author).
# ------------------------------------------------------------------------------
"""Independent numpy oracle for the axisymmetric 4-node quad (WP-294 gap G21).

Element: 4-node bilinear, 2x2 Gauss, per radian (dV = r detJ w), strain
[e_rr, e_zz, e_tt, g_rz] (the AxiSymmetric view order of LadrunoHS /
ElasticIsotropicAxiSymm, engineering shear), std and mean-dilatation B-bar with the
factor 1/3 over rr, zz, tt (Hughes 1980, IJNME 15:1413-1418). Coordinates x = r,
y = z. This is the design prototype of the G21 spec (scratch proto_axiq4.py),
committed so the tests have an oracle that does not share code with the C++
element: the same discrete equations are written here from the textbook
(Zienkiewicz, Taylor & Zhu, axisymmetric stress analysis), and a dense
`numpy.linalg.solve` is used, so it is meant for small meshes (n <= 16 per side).

Also here: the exact half-space data of a uniformly loaded circular area
(Boussinesq's point-load solution integrated over the disc by Gauss-Legendre),
used as boundary data of the elastic footing check, and its closed-form axis
settlement for the self-check.
"""
import math

import numpy as np

G = 1.0 / math.sqrt(3.0)
GP = [(-G, -G), (G, -G), (G, G), (-G, G)]


def dmat(E, nu):
    """Isotropic elastic D in the order [rr, zz, tt, rz] (engineering shear)."""
    lam = E * nu / ((1 + nu) * (1 - 2 * nu))
    mu = E / (2 * (1 + nu))
    D = np.zeros((4, 4))
    D[:3, :3] = lam
    for i in range(3):
        D[i, i] += 2 * mu
    D[3, 3] = mu
    return D


def shape(X, xi, eta):
    """N (4), physical gradients dNx (2 x 4: d/dr, d/dz) and detJ at (xi, eta)."""
    N = 0.25 * np.array([(1 - xi) * (1 - eta), (1 + xi) * (1 - eta),
                         (1 + xi) * (1 + eta), (1 - xi) * (1 + eta)])
    dN = 0.25 * np.array([[-(1 - eta), (1 - eta), (1 + eta), -(1 + eta)],
                          [-(1 - xi), -(1 + xi), (1 + xi), (1 - xi)]])
    J = dN @ X
    detJ = float(np.linalg.det(J))
    dNx = np.linalg.solve(J, dN)
    return N, dNx, detJ


def bmat(N, dNx, r):
    B = np.zeros((4, 8))
    for a in range(4):
        B[0, 2 * a] = dNx[0, a]
        B[1, 2 * a + 1] = dNx[1, a]
        B[2, 2 * a] = N[a] / r
        B[3, 2 * a] = dNx[1, a]
        B[3, 2 * a + 1] = dNx[0, a]
    return B


def element(X, D, form, theta=1.0):
    """Element stiffness and the per-Gauss-point (B, dV, r, N) list.
    X: 4 x 2 nodal (r, z), CCW. form: 'std' or 'bbar'."""
    gps = []
    for xi, eta in GP:
        N, dNx, detJ = shape(X, xi, eta)
        r = float(N @ X[:, 0])
        gps.append((bmat(N, dNx, r), theta * r * detJ, r, N))
    if form == "bbar":
        vol = sum(w for _, w, _, _ in gps)
        bbar = sum(B[:3].sum(axis=0) * w for B, w, _, _ in gps) / vol
        new = []
        for B, w, r, N in gps:
            Bb = B.copy()
            Bb[:3] += (bbar - B[:3].sum(axis=0)) / 3.0
            new.append((Bb, w, r, N))
        gps = new
    K = sum(B.T @ D @ B * w for B, w, _, _ in gps)
    return K, gps


def solve(nodes, elems, D, form, fixed, loads, theta=1.0):
    """Dense linear solve. fixed: {dof: value}; loads: {dof: value}. Returns u."""
    n = len(nodes)
    K = np.zeros((2 * n, 2 * n))
    for e in elems:
        Ke, _ = element(nodes[e], D, form, theta)
        dofs = np.ravel([[2 * i, 2 * i + 1] for i in e])
        K[np.ix_(dofs, dofs)] += Ke
    F = np.zeros(2 * n)
    for d, v in loads.items():
        F[d] += v
    u = np.zeros(2 * n)
    fd = np.array(sorted(fixed), dtype=int)
    for d in fd:
        u[d] = fixed[d]
    free = np.setdiff1d(np.arange(2 * n), fd)
    rhs = F[free] - K[np.ix_(free, fd)] @ u[fd]
    u[free] = np.linalg.solve(K[np.ix_(free, free)], rhs)
    return u


def grid(r0, r1, z0, z1, nr, nz, distort=0.0):
    """Structured mesh; interior nodes shifted by a fixed pattern when distort > 0.
    Node k = j (nr + 1) + i; element CCW [a, a+1, a+nr+2, a+nr+1]."""
    nodes = []
    for j in range(nz + 1):
        for i in range(nr + 1):
            r = r0 + (r1 - r0) * i / nr
            z = z0 + (z1 - z0) * j / nz
            if distort and 0 < i < nr and 0 < j < nz:
                r += distort * (r1 - r0) / nr * ((i + 2 * j) % 3 - 1)
                z += distort * (z1 - z0) / nz * ((2 * i + j) % 3 - 1)
            nodes.append((r, z))
    elems = []
    for j in range(nz):
        for i in range(nr):
            a = j * (nr + 1) + i
            elems.append([a, a + 1, a + nr + 2, a + nr + 1])
    return np.array(nodes), np.array(elems)


def edge_loads(r1, r2, q):
    """Consistent per-radian nodal forces of a uniform traction q on a radial
    segment r1 -> r2 (int N r dr): (q (r2-r1)(2 r1 + r2)/6, q (r2-r1)(r1 + 2 r2)/6)."""
    return q * (r2 - r1) * (2 * r1 + r2) / 6.0, q * (r2 - r1) * (r1 + 2 * r2) / 6.0


def pressure_vector(X, p, theta=1.0):
    """The element `-pressure p` nodal vector (spec G21 sec. 2.3): for each CCW edge
    i -> j, F_i += p theta (dz, -dr)(2 r_i + r_j)/6, F_j += p theta (dz, -dr)(r_i + 2 r_j)/6."""
    F = np.zeros(8)
    for e in range(4):
        i, j = e, (e + 1) % 4
        ri, zi = X[i]
        rj, zj = X[j]
        dr, dz = rj - ri, zj - zi
        wi = p * theta * (2 * ri + rj) / 6.0
        wj = p * theta * (ri + 2 * rj) / 6.0
        F[2 * i] += wi * dz
        F[2 * i + 1] += -wi * dr
        F[2 * j] += wj * dz
        F[2 * j + 1] += -wj * dr
    return F


# ----------------------------------------------------------------------------- Lame
def lame_exact_ur(r, p, a, b, E, nu):
    """Thick-walled cylinder, internal pressure p, plane strain (Timoshenko & Goodier)."""
    A = p * a * a / (b * b - a * a)
    B = p * a * a * b * b / (b * b - a * a)
    return (1 + nu) / E * ((1 - 2 * nu) * A * r + B / r)


# ----------------------------------------------------------------------------- Boussinesq
def disc_field(rho, zeta, q, a, E, nu, ng=96):
    """(u_rho, u_zeta) at radius rho and depth zeta (zeta positive down) of a uniform
    pressure q on r <= a on an elastic half-space: Boussinesq's point-load solution
    integrated over the disc with an ng x ng Gauss-Legendre rule (s in [0, a],
    phi in [0, pi], doubled by symmetry)."""
    Gm = E / (2 * (1 + nu))
    xs, ws = np.polynomial.legendre.leggauss(ng)
    s = 0.5 * a * (xs + 1)
    wsr = 0.5 * a * ws
    ph = 0.5 * math.pi * (xs + 1)
    wph = 0.5 * math.pi * ws
    S, PH = np.meshgrid(s, ph, indexing="ij")
    W = np.outer(wsr, wph) * 2.0 * S
    dx = rho - S * np.cos(PH)
    dy = -S * np.sin(PH)
    d2 = dx * dx + dy * dy
    R = np.sqrt(d2 + zeta * zeta)
    pref = q / (4 * math.pi * Gm * R)
    ur = float(np.sum(W * pref * (zeta / R ** 2 - (1 - 2 * nu) / (R + zeta)) * dx))
    uz = float(np.sum(W * pref * (2 * (1 - nu) + zeta ** 2 / R ** 2)))
    return ur, uz


def axis_settlement(zeta, q, a, E, nu):
    """Closed-form settlement on the axis at depth zeta (Poulos & Davis 1974)."""
    Gm = E / (2 * (1 + nu))
    t = math.sqrt(a * a + zeta * zeta)
    return q / (2 * Gm) * (2 * (1 - nu) * (t - zeta) + zeta - zeta ** 2 / t)


def boussinesq_problem(n, q=10.0, a=1.0, E=1000.0, nu=0.3, Lfac=4.0):
    """The footing deck of the G21 spec (T5): body r in [0, L], z in [-L, 0], n x n
    uniform, exact half-space displacements on r = L and z = -L, u_r = 0 on the axis,
    consistent r-weighted pressure q on r <= a at z = 0. Returns
    (nodes, elems, fixed, loads)."""
    L = Lfac * a
    nodes, elems = grid(0.0, L, -L, 0.0, n, n)
    fixed, loads = {}, {}
    for i, (r, z) in enumerate(nodes):
        if r < 1e-12:
            fixed[2 * i] = 0.0
        if abs(r - L) < 1e-12 or abs(z + L) < 1e-12:
            ur, uzeta = disc_field(r, -z, q, a, E, nu)
            fixed[2 * i] = ur
            fixed[2 * i + 1] = -uzeta
    top = sorted([i for i, (r, z) in enumerate(nodes) if abs(z) < 1e-12], key=lambda i: nodes[i][0])
    for i, j in zip(top[:-1], top[1:]):
        r1, r2 = nodes[i][0], nodes[j][0]
        if r2 <= a + 1e-12:
            fi, fj = edge_loads(r1, r2, q)
            loads[2 * i + 1] = loads.get(2 * i + 1, 0.0) - fi
            loads[2 * j + 1] = loads.get(2 * j + 1, 0.0) - fj
    return nodes, elems, fixed, loads
