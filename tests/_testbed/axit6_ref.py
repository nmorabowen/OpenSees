# ------------------------------------------------------------------------------
# Ladruno OpenSees fork — file added by the Ladruno project
# Author:    Nicolas Mora Bowen — APE Ingenieria (ladruno.com)
# Provenance: Original fork-authored source; not present in upstream OpenSees.
# License:   See root LICENSE.md (upstream academic/non-commercial terms apply
#            to upstream-derived portions; fork additions are (c) the author).
# ------------------------------------------------------------------------------
"""Independent numpy oracle for the axisymmetric 6-node triangle (#1398).

Element: quadratic triangle, corners 1-2-3 CCW, midsides 4 = (1-2), 5 = (2-3), 6 = (3-1);
x = r, y = z, dV = theta r detJ w, strain [e_rr, e_zz, e_tt, g_rz] with e_tt = u_r / r and
engineering shear. Stiffness and stress on the 3-point interior rule (degree 2); body force
and mass on a 6-point rule (degree 4: N r is cubic on a straight triangle and N^2 r quintic).

Written from the textbook formulation (Zienkiewicz, Taylor & Zhu, axisymmetric stress analysis)
with area coordinates and a chain rule of its own, so it shares no code with LadrunoLST. The
constitutive matrix, the grids and the closed forms are those of axiq4_ref.
"""
import numpy as np

try:
    from _testbed import axiq4_ref as q4
except ImportError:                       # run from inside tests/_testbed
    import axiq4_ref as q4

dmat = q4.dmat
RULE3 = [((2 / 3, 1 / 6, 1 / 6), 1 / 6), ((1 / 6, 2 / 3, 1 / 6), 1 / 6), ((1 / 6, 1 / 6, 2 / 3), 1 / 6)]


def _rule6():
    """Degree 4, positive weights, all points inside (Strang & Fix 1973; Dunavant 1985). The
    orbit parameters are computed here from the moment equations, not typed in."""
    s10 = np.sqrt(10.0)
    t = np.sqrt(38.0 - 44.0 * np.sqrt(2.0 / 5.0))
    a, b = (8.0 - s10 + t) / 18.0, (8.0 - s10 - t) / 18.0
    u = np.sqrt(213125.0 - 53320.0 * s10)
    wa, wb = (620.0 + u) / 7440.0, (620.0 - u) / 7440.0
    out = []
    for c, w in ((a, wa), (b, wb)):
        for k in range(3):
            L = [c, c, c]
            L[k] = 1.0 - 2.0 * c
            out.append((tuple(L), w))
    return out


RULE6 = _rule6()


def shape(X, L):
    """N (6), d/dr and d/dz (2 x 6), detJ (twice the area) at area coordinates L."""
    L1, L2, L3 = L
    N = np.array([L1 * (2 * L1 - 1), L2 * (2 * L2 - 1), L3 * (2 * L3 - 1), 4 * L1 * L2, 4 * L2 * L3, 4 * L3 * L1])
    dL = np.array([[4 * L1 - 1, 0, 0, 4 * L2, 0, 4 * L3],
                   [0, 4 * L2 - 1, 0, 4 * L1, 4 * L3, 0],
                   [0, 0, 4 * L3 - 1, 0, 4 * L2, 4 * L1]])
    # [1; r; z] = A dL-map: solve for dLi/dr, dLi/dz with sum dLi = 0
    A = np.vstack([np.ones(3), (dL @ X).T])
    detJ = float(np.linalg.det(A))
    G = np.linalg.solve(A, np.array([[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]]))   # 3 x 2: dLi/d(r, z)
    return N, (dL.T @ G).T, detJ


def bmat(N, dN, r):
    B = np.zeros((4, 12))
    B[0, 0::2] = dN[0]
    B[1, 1::2] = dN[1]
    B[2, 0::2] = N / r
    B[3, 0::2] = dN[1]
    B[3, 1::2] = dN[0]
    return B


def points(X, rule, theta=1.0):
    """[(N, dN, r, dV)] over a rule."""
    out = []
    for L, w in rule:
        N, dN, detJ = shape(X, L)
        r = float(N @ X[:, 0])
        out.append((N, dN, r, theta * r * detJ * w))
    return out


def stiffness(X, D, theta=1.0, rule=RULE3):
    return sum(bmat(N, dN, r).T @ D @ bmat(N, dN, r) * dv for N, dN, r, dv in points(X, rule, theta))


def body_force(X, b, theta=1.0, rule=RULE6):
    f = np.zeros(12)
    for N, _, _, dv in points(X, rule, theta):
        f[0::2] += N * b[0] * dv
        f[1::2] += N * b[1] * dv
    return f


def lumped_mass(X, rho, theta=1.0, rule=RULE6):
    """HRZ: the diagonal of int rho N N dV scaled to the total mass; one value per node."""
    pts = points(X, rule, theta)
    d = sum(rho * N * N * dv for N, _, _, dv in pts)
    return d * sum(rho * dv for _, _, _, dv in pts) / d.sum()


def edge_vector(Xe, p, theta=1.0):
    """Nodal forces (3 x 2) of the element `-pressure p` on one CCW edge (start, mid, end):
    p theta int N (dz, -dr) r, exact (Gauss-Legendre, 5 points)."""
    xs, ws = np.polynomial.legendre.leggauss(5)
    F = np.zeros((3, 2))
    for x, w in zip(xs, ws):
        N = np.array([0.5 * x * (x - 1), 1 - x * x, 0.5 * x * (x + 1)])
        dN = np.array([x - 0.5, -2 * x, x + 0.5])
        r, t = N @ Xe[:, 0], dN @ Xe
        F += np.outer(N, [t[1], -t[0]]) * p * theta * r * w
    return F


EDGES = ((0, 3, 1), (1, 4, 2), (2, 5, 0))


def pressure_vector(X, p, theta=1.0):
    F = np.zeros(12)
    for e in EDGES:
        f = edge_vector(X[list(e)], p, theta)
        for k, a in enumerate(e):
            F[2 * a:2 * a + 2] += f[k]
    return F


def grid(r0, r1, z0, z1, nr, nz, distort=0.0):
    """axiq4_ref.grid, each quad cut in two triangles (alternating diagonal), midsides added."""
    corners, quads = q4.grid(r0, r1, z0, z1, nr, nz, distort)
    nodes, mid, elems = [tuple(x) for x in corners], {}, []

    def m(i, j):
        key = (min(i, j), max(i, j))
        if key not in mid:
            mid[key] = len(nodes)
            nodes.append(tuple(0.5 * (np.array(nodes[i]) + np.array(nodes[j]))))
        return mid[key]

    for k, (a, b, c, d) in enumerate(quads):
        cut = ((a, b, c), (a, c, d)) if (k + k // nr) % 2 == 0 else ((a, b, d), (b, c, d))
        for i, j, l in cut:
            elems.append([i, j, l, m(i, j), m(j, l), m(l, i)])
    return np.array(nodes), np.array(elems, dtype=int)


def solve(nodes, elems, D, fixed, loads, theta=1.0, b=(0.0, 0.0), rule=RULE3, body_rule=RULE6):
    """Dense linear solve. fixed, loads: {dof: value}; b: body force per unit volume."""
    n = 2 * len(nodes)
    K, F = np.zeros((n, n)), np.zeros(n)
    for e in elems:
        dofs = np.ravel([[2 * i, 2 * i + 1] for i in e])
        K[np.ix_(dofs, dofs)] += stiffness(nodes[e], D, theta, rule)
        if b[0] or b[1]:
            F[dofs] += body_force(nodes[e], b, theta, body_rule)
    for d, v in loads.items():
        F[d] += v
    u = np.zeros(n)
    fd = np.array(sorted(fixed), dtype=int)
    u[fd] = [fixed[d] for d in fd]
    free = np.setdiff1d(np.arange(n), fd)
    u[free] = np.linalg.solve(K[np.ix_(free, free)], F[free] - K[np.ix_(free, fd)] @ u[fd])
    return u


def stresses(nodes, elems, D, u, rule=RULE3):
    """(ne, 3, 4) stresses and (ne, 3) radii at the stiffness points."""
    S, R = [], []
    for e in elems:
        ue = np.ravel([[u[2 * i], u[2 * i + 1]] for i in e])
        pts = points(nodes[e], rule)
        S.append([D @ bmat(N, dN, r) @ ue for N, dN, r, _ in pts])
        R.append([r for _, _, r, _ in pts])
    return np.array(S), np.array(R)
