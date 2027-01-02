"""An outside judge for layered shell sections: the same sums in numpy. It shares no code with OpenSees (WP-1764).

tests/test_section_contract.py asks a section whether it agrees with itself; a section that is too soft by a third does
that too. This file says what the answer has to be. Written to be read next to LayeredShellFiberSection.cpp, whose order
and signs it has:

    E = (exx eyy gxy kxx kyy kxy gxz gyz)        S = (Nxx Nyy Nxy Mxx Myy Mxy Vxz Vyz)
    strain of a layer at z = E[0:3] - z E[3:6]   N = sum w s    M = sum w z s    so D[3:6, 3:6] is negative

The strains of a point are (xx yy xy yz xz): yz BEFORE xz, as in the form PlateFiber, while E has gxz before gyz.

It agrees with the build to round-off for elastic layers and to the tolerance of the layer laws for J2 and bars. It is a
check of sums and of three simple laws. It says nothing about concrete.
"""
import numpy as np

LOBATTO5 = np.array([-1., -(3 / 7) ** .5, 0., (3 / 7) ** .5, 1.]), np.array([.1, 49 / 90, 32 / 45, 49 / 90, .1])  # weights: sum 2


class Elastic:
    """Isotropic. Stresses and strains (points, 6) in the order xx yy zz xy yz xz, engineering shears."""
    history = 0

    def __init__(self, E, nu, rho=0.):
        self.E, self.nu, self.rho, self.mu = E, nu, rho, E / 2 / (1 + nu)
        self.C = np.diag([2 * self.mu] * 3 + [self.mu] * 3)
        self.C[:3, :3] += E * nu / (1 + nu) / (1 - 2 * nu)

    def stress(self, e, h):
        return e @ self.C, h


class Orthotropic(Elastic):
    """Nine constants: E xx yy zz, nu xy yz zx, G xy yz zx, with nu_xy the strain in y under a stress in x."""

    def __init__(self, Ex, Ey, Ez, nxy, nyz, nzx, Gxy, Gyz, Gzx, rho=0.):
        self.E, self.rho = Ex, rho
        soft = np.diag([1 / Ex, 1 / Ey, 1 / Ez, 1 / Gxy, 1 / Gyz, 1 / Gzx])
        soft[0, 1] = soft[1, 0] = -nxy / Ex
        soft[1, 2] = soft[2, 1] = -nyz / Ey
        soft[2, 0] = soft[0, 2] = -nzx / Ez
        self.C = np.linalg.inv(soft)


class J2(Elastic):
    """Radial return with linear isotropic hardening H. History: plastic strain (6) and its measure."""
    history = 7

    def __init__(self, E, nu, fy, H):
        super().__init__(E, nu)
        self.fy, self.H = fy, H

    def stress(self, e, h):
        s = (e - h[:, :6]) @ self.C
        d = s.copy()
        d[:, :3] -= s[:, :3].mean(1)[:, None]
        q = np.sqrt(1.5 * ((d[:, :3] ** 2).sum(1) + 2 * (d[:, 3:] ** 2).sum(1)))
        dl = np.maximum(q - self.fy - self.H * h[:, 6], 0) / (3 * self.mu + self.H)
        n = 1.5 * d / np.maximum(q, 1e-30)[:, None]
        h = h.copy()
        h[:, :6] += dl[:, None] * n * [1, 1, 1, 2, 2, 2]
        h[:, 6] += dl
        return s - 2 * self.mu * dl[:, None] * n, h


class Bar:
    """Steel with linear kinematic hardening Hk. History: plastic strain."""

    def __init__(self, E, fy, Hk):
        self.E, self.fy, self.Hk = E, fy, Hk

    def stress(self, e, ep):
        s = self.E * (e - ep)
        x = s - self.Hk * ep
        ep += max(abs(x) - self.fy, 0) / (self.E + self.Hk) * np.sign(x)
        return self.E * (e - ep), ep


def no_stress_across(law, e5, h):
    """The strain e33 of each point for which s33 = 0, by bisection: slow and safe. Gives the stresses (points, 5) and the history."""
    e = np.zeros((len(e5), 6))
    e[:, [0, 1, 3, 4, 5]] = e5

    def at(e33):
        e[:, 2] = e33
        return law.stress(e, h)

    mid, d = -(e @ law.C[:, 2]) / law.C[2, 2], np.full(len(e5), 1e-6)                    # the elastic answer
    s, new = at(mid)
    if np.abs(s[:, 2]).max() > 1e-13 * law.E:
        lo, hi = mid - d, mid + d
        while True:                                                                      # bounds: s33 < 0 at lo, > 0 at hi
            low, high = at(lo)[0][:, 2] > 0, at(hi)[0][:, 2] < 0
            if not (low.any() or high.any()):
                break
            d = d * 2
            lo, hi = np.where(low, lo - d, lo), np.where(high, hi + d, hi)
        for _ in range(48):
            mid = (lo + hi) / 2
            r = at(mid)[0][:, 2]
            lo, hi = np.where(r < 0, mid, lo), np.where(r < 0, hi, mid)
        s, new = at((lo + hi) / 2)
    return s[:, [0, 1, 3, 4, 5]], new


class Section:
    """points: [(z, weight, law)], bars: [(z, area for a unit of width, angle in degrees from x, law)], z from the plane of the nodes.
    k: shear factor; the points see sqrt(k) of the shear across, and give back sqrt(k) of its stress."""

    def __init__(self, points, bars=(), k=1.):
        self.z, self.w = (np.array([p[i] for p in points], float) for i in (0, 1))
        laws = [p[2] for p in points]
        self.groups = [(a, np.array([i for i, b in enumerate(laws) if b is a])) for a in dict.fromkeys(laws)]
        t = [np.radians(b[2]) for b in bars]
        self.bars = [(z, a, np.array([np.cos(t) ** 2, np.sin(t) ** 2, np.sin(t) * np.cos(t)]), law) for (z, a, _, law), t in zip(bars, t)]
        self.f, self.rho = np.sqrt(k), sum(w * law.rho for _, w, law in points)            # mass of a unit of area, without the bars
        self.state = [np.zeros((len(i), law.history)) for law, i in self.groups], [0.] * len(self.bars)

    def stress(self, E, commit=False, by_point=False):
        """The eight resultants, or the stresses of each point."""
        E = np.asarray(E, float)
        e = np.c_[E[:3] - np.outer(self.z, E[3:6]), np.tile(self.f * E[[7, 6]], (len(self.z), 1))]
        s, S = np.zeros_like(e), np.zeros(8)
        points, bars = [], []
        for (law, i), h in zip(self.groups, self.state[0]):
            s[i], h = no_stress_across(law, e[i], h)
            points.append(h)
        if by_point:
            return s
        S[:3], S[3:6], S[[7, 6]] = self.w @ s[:, :3], (self.w * self.z) @ s[:, :3], self.f * (self.w @ s[:, 3:])
        for (z, a, m, law), h in zip(self.bars, self.state[1]):
            x, h = law.stress(m @ (E[:3] - z * E[3:6]), h)
            S[:3] += a * x * m
            S[3:6] += a * z * x * m
            bars.append(h)
        if commit:
            self.state = points, bars
        return S

    def walk(self, path):
        return np.array([self.stress(e, commit=True) for e in path])

    def tangent(self, d=1e-9):
        """Central differences about zero strain at the state as it is: the initial tangent of a new section."""
        return np.array([(self.stress(x) - self.stress(-x)) / 2 / d for x in d * np.eye(8)]).T
