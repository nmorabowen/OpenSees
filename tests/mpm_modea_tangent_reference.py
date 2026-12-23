"""WP-318 oracle: the exact mode-A particle tangent under `mpm kinematics hypo`, with and without F-bar.

Written from Ladruno_implementation/318_mpm_modea_tangent.md, section 2, and nothing under SRC/.
Everything is per particle and dense; clarity before speed.

  residual(P, u)         the internal force of one particle, f[a, i], as section 2.1 defines it. It accepts
                         complex numbers, so its derivative can be taken without truncation error:
  tangent_complex(P, u)  d f / d u by the complex step (Im f(u + i h e_j) / h, h = 1e-30)
  tangent_full(P, u)     the closed form of section 2.2: the stress modulus S and the F-bar terms
  product_full(P, u, w)  the same matrix times a vector, without the matrix (the matrix-free form)
  tangent_reduced(P, u)  the matrix assembled before WP-318 (section 2.4)

`python tests/mpm_modea_tangent_reference.py` prints the error of the closed form and of the partial forms
of section 2.3 against the complex step, and `--write` rewrites tests/mpm_modea_tangent_cases.txt (the
cases of tests/mpm_modea_tangent_kernel_check.cpp).

Conventions: d = 2 (plane strain) or 3; tensors are d x d arrays; Voigt order {xx, yy, xy} in 2D and
{xx, yy, zz, xy, yz, zx} in 3D, strain with engineering shear; tr_d is the sum of the first d diagonal terms.
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

CASES = Path(__file__).resolve().with_name("mpm_modea_tangent_cases.txt")
PAIRS = {2: [(0, 0), (1, 1), (0, 1)], 3: [(0, 0), (1, 1), (2, 2), (0, 1), (1, 2), (2, 0)]}


# --------------------------------------------------------------------------- #
#  Materials: stress (complex-safe) and algorithmic tangent, Voigt             #
# --------------------------------------------------------------------------- #
def _dev3(d, e):
    """The strain as a full 3 x 3 tensor (plane strain embedded)."""
    t = np.zeros((3, 3), dtype=e.dtype)
    for r, (i, j) in enumerate(PAIRS[d]):
        t[i, j] = t[j, i] = e[r] if i == j else 0.5 * e[r]
    return t


@dataclass
class Elastic:
    E: float
    nu: float

    def stress(self, d, e):
        K, G = self.E / 3 / (1 - 2 * self.nu), self.E / 2 / (1 + self.nu)
        t = _dev3(d, e)
        tr = t[0, 0] + t[1, 1] + t[2, 2]
        s = 2 * G * t + (K - 2 * G / 3) * tr * np.eye(3)
        return np.array([s[i, j] for i, j in PAIRS[d]])

    def tangent(self, d, e):
        n = len(PAIRS[d])
        return np.column_stack([self.stress(d, np.eye(n)[c]) for c in range(n)])


@dataclass
class J2:
    """von Mises without hardening: radial return from the elastic strain e - ep (ep a 3 x 3 deviator)."""
    E: float
    nu: float
    sy: float
    ep: np.ndarray = field(default_factory=lambda: np.zeros((3, 3)))

    def _trial(self, d, e):
        K, G = self.E / 3 / (1 - 2 * self.nu), self.E / 2 / (1 + self.nu)
        t = _dev3(d, e) - self.ep
        tr = t[0, 0] + t[1, 1] + t[2, 2]
        s = 2 * G * (t - tr / 3 * np.eye(3))
        return K, G, tr, s, np.sqrt(1.5 * np.sum(s * s))

    def stress(self, d, e):
        K, G, tr, s, q = self._trial(d, e)
        f = 1.0 if q.real <= self.sy else self.sy / q
        t = f * s + K * tr * np.eye(3)
        return np.array([t[i, j] for i, j in PAIRS[d]])

    def tangent(self, d, e):
        K, G, tr, s, q = self._trial(d, np.asarray(e, float))
        n = len(PAIRS[d])
        f = 1.0 if q <= self.sy else self.sy / q
        D = np.zeros((n, n))
        for c in range(n):
            de = _dev3(d, np.eye(n)[c])
            dt = de[0, 0] + de[1, 1] + de[2, 2]
            ds = 2 * G * (de - dt / 3 * np.eye(3))
            dq = 1.5 * np.sum(s * ds) / q if q > self.sy else 0.0
            t = f * ds - f * dq / q * s + K * dt * np.eye(3) if q > self.sy else ds + K * dt * np.eye(3)
            D[:, c] = [t[i, j] for i, j in PAIRS[d]]
        return D


# --------------------------------------------------------------------------- #
#  The kinematics (complex-safe)                                               #
# --------------------------------------------------------------------------- #
def polar(F):
    """The rotation of F = R U by Newton's iteration; differentiable by the complex step."""
    X = np.array(F)
    for _ in range(60):
        Y = 0.5 * (X + np.linalg.inv(X).T)
        done = np.max(np.abs(Y - X)) < 1e-15
        X = Y
        if done:
            break
    return 0.5 * (X + np.linalg.inv(X).T)       # one more, so the derivative has settled too


def to_voigt(d, t):
    return np.array([t[i, j] if i == j else t[i, j] + t[j, i] for i, j in PAIRS[d]])


def to_tensor(d, s):
    t = np.zeros((d, d), dtype=s.dtype)
    for r, (i, j) in enumerate(PAIRS[d]):
        t[i, j] = t[j, i] = s[r]
    return t


@dataclass
class Particle:
    """grads[a, i, K]: d S_{a,i} / d X_K at the start of the step (the three gradients of a node are equal
    unless the particle has an odd image). corners/gN: F-bar's cell corners and their centre gradients."""
    d: int
    grads: np.ndarray
    Fn: np.ndarray
    eps: np.ndarray
    sig0: np.ndarray
    V0: float
    mat: object
    corners: list | None = None
    gN: np.ndarray | None = None

    @property
    def n(self):
        return len(self.grads)


def _state(P, u):
    d, I = P.d, np.eye(P.d)
    Frel = I + np.einsum("ai,aiK->iK", u, P.grads)
    Fbar, Fc = Frel, None
    if P.corners is not None:
        Fc = I + np.einsum("ci,cK->iK", u[P.corners], P.gN)
        Fbar = (np.linalg.det(Fc) / np.linalg.det(Frel)) ** (1.0 / d) * Frel
    F1 = Fbar @ P.Fn
    Fm = 0.5 * (P.Fn + F1)
    G = (F1 - P.Fn) @ np.linalg.inv(Fm)
    e = 0.5 * (G + G.T)
    Rm, R1 = polar(Fm), polar(F1)
    eps = P.eps + to_voigt(d, Rm.T @ e @ Rm)
    sig = R1 @ to_tensor(d, P.sig0 + P.mat.stress(d, eps)) @ R1.T
    return dict(Frel=Frel, Fbar=Fbar, Fc=Fc, F1=F1, Fm=Fm, G=G, e=e, Rm=Rm, R1=R1, eps=eps, sig=sig,
                V=np.linalg.det(F1) * P.V0, g=np.einsum("aiK,Kj->aij", P.grads, np.linalg.inv(Frel)))


def _hat(P, s, dtype):
    """ghat[a, j]: the F-bar cell gradients in the current configuration, 0 off the corners."""
    h = np.zeros((P.n, P.d), dtype=dtype)
    if P.corners is not None:
        h[P.corners] = P.gN @ np.linalg.inv(s["Fc"])
    return h


def residual(P, u):
    s = _state(P, u)
    f = s["V"] * np.einsum("ij,aij->ai", s["sig"], s["g"])
    if P.corners is not None:
        p = np.trace(s["sig"]) / P.d
        f = f + s["V"] * p * (_hat(P, s, f.dtype) - np.einsum("aii->ai", s["g"]))
    return f


def tangent_complex(P, u, h=1e-30):
    n = u.size
    K = np.zeros((n, n))
    for j in range(n):
        w = u.astype(complex).reshape(-1)
        w[j] += 1j * h
        K[:, j] = residual(P, w.reshape(u.shape)).imag.reshape(-1) / h
    return K


# --------------------------------------------------------------------------- #
#  Section 2.2: the closed form                                                #
# --------------------------------------------------------------------------- #
def axial(w):
    return np.array([w[2, 1], w[0, 2], w[1, 0]])


def skew(a):
    return np.array([[0.0, -a[2], a[1]], [a[2], 0.0, -a[0]], [-a[1], a[0], 0.0]])


def spin(V, W):
    """The skew X with V X + X V = W (V symmetric positive definite, W skew)."""
    if len(V) == 2:
        return W / np.trace(V)
    return skew(np.linalg.solve(np.trace(V) * np.eye(3) - V, axial(W)))


def stress_modulus(d, Fn, F1, Dmat, sig, drop=()):
    """S[i, j, k, l]: d sigma_ij = S_ijkl Lbar_kl for d F_1 = Lbar F_1. `drop` removes terms (section 2.3)."""
    I = np.eye(d)
    Fm = 0.5 * (Fn + F1)
    G = (F1 - Fn) @ np.linalg.inv(Fm)
    e = 0.5 * (G + G.T)
    Rm, R1 = polar(Fm), polar(F1)
    V1, Vm = F1 @ R1.T, Fm @ Rm.T
    V1, Vm = 0.5 * (V1 + V1.T), 0.5 * (Vm + Vm.T)
    S = np.zeros((d, d, d, d))
    for k in range(d):
        for l in range(d):  # noqa: E741
            L = np.zeros((d, d))
            L[k, l] = 1.0
            O1 = spin(V1, L @ V1 - V1 @ L.T)
            A = L @ F1 @ Rm.T
            Om = spin(Vm, 0.5 * (A - A.T))
            dG = (I - 0.5 * G) @ L @ (I + 0.5 * G)
            RR = Rm
            if "midpoint" in drop:
                dG, Om, RR = L, np.zeros((d, d)), R1
            if "polar" in drop:
                O1 = 0.5 * (L - L.T)
            de = RR.T @ (0.5 * (dG + dG.T) + e @ Om - Om @ e) @ RR
            S[:, :, k, l] = R1 @ to_tensor(d, Dmat @ to_voigt(d, de)) @ R1.T + O1 @ sig - sig @ O1
    return S


def _parts(P, u, drop=()):
    s = _state(P, u)
    return s, stress_modulus(P.d, P.Fn, s["F1"], P.mat.tangent(P.d, s["eps"]), s["sig"], drop)


def tangent_full(P, u, drop=(), fbar_before=False):
    """K[a i, b k] of section 2.2. fbar_before: the F-bar formula of WP-232j on the exact S (a mutant)."""
    d, I, n = P.d, np.eye(P.d), P.n
    s, S = _parts(P, u, drop)
    sig, V, g = s["sig"], s["V"], s["g"]
    A = S + np.einsum("ij,kl->ijkl", sig, I) - np.einsum("il,jk->ijkl", sig, I)
    if "on top" in drop:                      # the first brief: the new terms on top of L sigma
        A = A + np.einsum("ik,lj->ijkl", I, sig)
    K = V * np.einsum("aij,ijkl,bkl->aibk", g, A, g)
    if P.corners is not None:
        gh = _hat(P, s, float)
        D = gh - np.einsum("aii->ai", g)
        p = np.trace(sig) / d
        c = np.einsum("ijkk->ij", S) / d      # the stress answer to a unit volume change, over d
        q = np.einsum("iikl->kl", S) / d
        r = np.trace(c) / d
        Q = c + sig
        row = np.einsum("kl,bkl->bk", q, g) + r * D + p * gh
        if fbar_before:
            Q = c + 2.0 / d * sig
            row = np.einsum("kl,bkl->bk", q, g) + 2.0 / d * np.einsum("bkm,mk->bk", g, sig) + (r + 2 * p / d) * D
        K = K + V * np.einsum("ij,aij,bk->aibk", Q, g, D)
        K = K + V * np.einsum("ai,bk->aibk", D, row)
        K = K + V * p * (np.einsum("aik,bki->aibk", g, g) - np.einsum("ak,bi->aibk", gh, gh))
    return K.reshape(n * d, n * d)


def product_full(P, u, w):
    """K w without K (section 2.2, the matrix-free form); w has the shape of u."""
    d, I = P.d, np.eye(P.d)
    s, S = _parts(P, u)
    sig, V, g, p = s["sig"], s["V"], s["g"], np.trace(s["sig"]) / P.d
    L = np.einsum("bk,bkl->kl", w, g)
    gh = _hat(P, s, float)
    Lh = np.einsum("bk,bl->kl", w, gh) if P.corners is not None else L
    al = np.trace(Lh) - np.trace(L)
    ds = np.einsum("ijkl,kl->ij", S, L + al / d * I)
    T = ds + np.trace(Lh) * sig - sig @ L.T
    if P.corners is None:
        return V * np.einsum("ij,aij->ai", T, g)
    dp = np.trace(ds) / d + p * np.trace(Lh)
    T = T - dp * I + p * L.T
    return V * (np.einsum("ij,aij->ai", T, g) + dp * gh - p * np.einsum("ak,ki->ai", gh, Lh))


# --------------------------------------------------------------------------- #
#  Section 2.4: the matrix before WP-318                                       #
# --------------------------------------------------------------------------- #
def tangent_reduced(P, u):
    """The pushed material tangent, the L sigma term, and the WP-232j F-bar terms on them."""
    d, I, n = P.d, np.eye(P.d), P.n
    s = _state(P, u)
    Dm, R1, sig, V, g = P.mat.tangent(d, s["eps"]), s["R1"], s["sig"], s["V"], s["g"]
    c = np.zeros((d, d, d, d))
    for k in range(d):
        for l in range(d):  # noqa: E741
            L = np.zeros((d, d))
            L[k, l] = 1.0
            c[:, :, k, l] = R1 @ to_tensor(d, Dm @ to_voigt(d, R1.T @ (0.5 * (L + L.T)) @ R1)) @ R1.T
    K = V * np.einsum("aij,ijkl,bkl->aibk", g, c + np.einsum("ik,lj->ijkl", I, sig), g)
    if P.corners is not None:
        gh = _hat(P, s, float)
        D, p = gh - np.einsum("aii->ai", g), np.trace(sig) / d
        cI, q = np.einsum("ijkk->ij", c) / d, np.einsum("iikl->kl", c) / d
        row = (np.einsum("kl,bkl->bk", q, g) + 2.0 / d * np.einsum("bkm,mk->bk", g, sig)
               + (np.trace(cI) / d + 2 * p / d) * D)
        K = K + V * (np.einsum("ij,aij,bk->aibk", cI + 2.0 / d * sig, g, D) + np.einsum("ai,bk->aibk", D, row)
                     + p * (np.einsum("aik,bki->aibk", g, g) - np.einsum("ak,bi->aibk", gh, gh)))
    return K.reshape(n * d, n * d)


# --------------------------------------------------------------------------- #
#  Random particles, the table of section 2.3, the kernel cases                #
# --------------------------------------------------------------------------- #
def relerr(A, B):
    return float(np.linalg.norm(np.asarray(A) - B) / np.linalg.norm(B))


def random_particle(seed, d, per_component, fbar, plastic):
    """3^d nodes with random gradients (sum 0), F_n 3 % from the unit tensor, stress about 1 to 3 % of E = 1."""
    rng = np.random.default_rng(seed)
    n, nv = 3 ** d, len(PAIRS[d])
    dN = rng.normal(size=(n, d))
    dN -= dN.mean(0)
    grads = np.repeat(dN[:, None, :], d, 1)
    if per_component:
        grads = grads + 0.3 * rng.normal(size=grads.shape)
    Fn = np.eye(d) + 3e-2 * rng.normal(size=(d, d))
    eps, sig0 = 2e-2 * rng.normal(size=nv), 2e-3 * rng.normal(size=nv)
    corners = gN = None
    if fbar:
        corners, gN = list(range(2 ** d)), rng.normal(size=(2 ** d, d))
        gN -= gN.mean(0)
    mat = J2(1.0, 0.3, 1e-2) if plastic else Elastic(1.0, 0.3)
    return Particle(d, grads, Fn, eps, sig0, 1.0, mat, corners, gN), rng.normal(size=(n, d))


FORMS = {                                     # the partial forms of section 2.3
    "exact": dict(),
    "no midpoint terms": dict(drop=("midpoint",)),
    "plain spin": dict(drop=("midpoint", "polar")),
    "first brief": dict(drop=("midpoint", "polar", "on top")),
    "WP-232j F-bar": dict(fbar_before=True),
}
INCREMENTS = (0.0, 1e-6, 1e-2)


def table(seeds=range(3)):
    """{(form, F-bar, increment): (smallest, largest) error against the complex step} over 2D / 3D, scalar and
    per-component gradients, elastic and plastic particles."""
    out = {}
    for d in (2, 3):
        for pc in (False, True):
            for fb in (False, True):
                for plastic in (False, True):
                    for seed in seeds:
                        P, w = random_particle(seed, d, pc, fb, plastic)
                        for inc in INCREMENTS:
                            u = inc * w
                            ref = tangent_complex(P, u)
                            rows = {k: tangent_full(P, u, **kw) for k, kw in FORMS.items()}
                            rows["reduced"] = tangent_reduced(P, u)
                            for k, K in rows.items():
                                if k == "WP-232j F-bar" and not fb:
                                    continue
                                lo, hi = out.get((k, fb, inc), (np.inf, 0.0))
                                r = relerr(K, ref)
                                out[k, fb, inc] = (min(lo, r), max(hi, r))
    return out


def kernel_cases(n_each=4):
    """Inputs and the exact modulus for the C++ kernel function: (d, Fn, F1, Dmat, sig, S)."""
    out = []
    for d in (2, 3):
        for plastic in (False, True):
            for seed in range(n_each):
                P, w = random_particle(100 + seed, d, False, bool(seed % 2), plastic)
                u = (0.0, 1e-6, 1e-2, 5e-2)[seed] * w
                s = _state(P, u)
                D = P.mat.tangent(d, s["eps"])
                D = D + 0.05 * np.outer(np.arange(1, len(D) + 1), np.ones(len(D)))      # an unsymmetric D
                out.append((d, P.Fn, s["F1"], D, s["sig"], stress_modulus(d, P.Fn, s["F1"], D, s["sig"])))
    return out


def write_cases(path=CASES):
    lines = ["# WP-318: the stress modulus S of section 2.2 (tests/mpm_modea_tangent_reference.py --write).",
             "# One case: `case <d>`, then Fn (d x d), F1 (d x d), Dmat (nv x nv), sigma (d x d) and",
             "# S (d^2 x d^2, row i d + j, column k d + l), row by row."]
    for d, Fn, F1, D, sig, S in kernel_cases():
        lines.append(f"case {d}")
        for A in (Fn, F1, D, sig, S.reshape(d * d, d * d)):
            lines += [" ".join(f"{v:.17g}" for v in row) for row in A]
    Path(path).write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")


def read_cases(path=CASES):
    rows = [ln.split() for ln in Path(path).read_text(encoding="utf-8").splitlines() if ln and ln[0] != "#"]
    out, i = [], 0
    while i < len(rows):
        d = int(rows[i][1])
        i += 1
        parts = []
        for m in (d, d, len(PAIRS[d]), d, d * d):
            parts.append(np.array([[float(v) for v in r] for r in rows[i:i + m]]))
            i += m
        out.append((d, *parts))
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true", help="rewrite the kernel cases file")
    a = ap.parse_args(argv)
    if a.write:
        write_cases()
    t = table()
    print("error against the complex step, Frobenius, relative (smallest .. largest)")
    for form in list(FORMS) + ["reduced"]:
        for fb in (False, True):
            if (form, fb, 0.0) in t:
                cells = "   ".join("%.1e .. %.1e" % t[form, fb, inc] for inc in INCREMENTS)
                print(f"{form:18s} {'F-bar' if fb else 'plain'}  {cells}")


if __name__ == "__main__":
    main()
