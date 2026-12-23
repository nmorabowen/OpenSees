"""WP-320 oracle: one Drucker-Prager point with a memory of its opening (numpy only).

Written from Ladruno_implementation/320_mpm_opening_memory.md, sections 3 and 4. It reads nothing
under SRC/. The author of the C++ must not read this file: the brief and
tests/mpm_opening_cases.txt are the shared surface.

Conventions (the material's own): stress and strain are tension positive, in the order
11, 22, 33, 12, 23, 31, with ENGINEERING shear strain. I1 = tr(sigma). A plane-strain point is the
3D point with eps_33 = eps_23 = eps_31 = 0; its sigma_33 is part of the state.

The material is perfectly plastic: H = 0, delta2 = 0, Kinf = Ko. Its cone is
||s|| + rho I1 <= rho T0, T0 = sqrt(2/3) sigma_y / rho, and its apex is the cut-off I1 = T0. So the
kinematic-hardening term, whose sign is being corrected on another branch, never appears here.

Laws:
  "off"     today's converged return: elastic, cone, or cone + cut-off (the apex). The strain past
            the apex is booked as plastic strain and never given back.
  "closed"  the three-state law of the brief: closed, entry (split where the apex is reached), open;
            a closing step first closes the gap and keeps only the closed fraction of the
            deviatoric increment.

Mutants of "closed" (each must turn named gates red):
  "GAPFORGET"  the gap is set to 0 at every commit;
  "OPENDILATE" the cone keeps dilating while the point is open;
  "FULLSHEAR"  a closing step keeps the whole deviatoric increment (oracle only);
  "NOSPLIT"    the entry step is not split (oracle only: it measures the error of not splitting).

Usage:
    python tests/mpm_opening_reference.py --write-cases   # regenerates tests/mpm_opening_cases.txt
    python tests/mpm_opening_reference.py                 # prints the numbers quoted in the brief
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np

R23 = math.sqrt(2.0 / 3.0)
M = np.array([1.0, 1.0, 1.0, 0.0, 0.0, 0.0])
IDEV_STRAIN = np.eye(6) - np.outer(M, M) / 3.0                 # deviator of a strain (shear untouched)
IDEV_STRESS = np.diag([1.0, 1.0, 1.0, 0.5, 0.5, 0.5]) - np.outer(M, M) / 3.0   # strain -> s / 2G
PS = [0, 1, 3]                                                  # the plane-strain components

# the kinds of the last update, as `mpm particleResponse opening` reports them
ELASTIC, CONE, ENTRY, OPEN, CLOSING_ELASTIC, CLOSING_CONE = 0, 1, 2, 3, 4, 5

FLOOR = 1.0e-3                       # the declared tangent of an open point: FLOOR * Ce (section 3.6)
GTOL = 1.0e-14                       # a gap not larger than this is stored as 0 (section 3.4)


class Mat:
    """K, G, sigma_y, rho, rho_bar of the material command (no hardening)."""

    def __init__(self, K, G, sig_y, rho, rho_bar=0.0):
        if not (rho > 0.0 and rho_bar >= 0.0 and sig_y >= 0.0):
            raise ValueError("rho > 0, rho_bar >= 0 and sigma_y >= 0 are required")
        self.K, self.G, self.sig_y, self.rho, self.rho_bar = map(float, (K, G, sig_y, rho, rho_bar))
        self.T0 = R23 * self.sig_y / self.rho
        self.Ce = self.K * np.outer(M, M) + 2.0 * self.G * IDEV_STRESS


def rho_plane_strain(phi_deg):
    """The plane-strain Mohr-Coulomb match of V1: rho from the friction angle."""
    t = math.tan(math.radians(phi_deg))
    return math.sqrt(2.0) * t / math.sqrt(9.0 + 12.0 * t * t)


def strain_norm(e):
    """||e|| of a deviatoric strain with engineering shear: ||s|| = 2G ||e||."""
    return math.sqrt(e[0] ** 2 + e[1] ** 2 + e[2] ** 2 + 0.5 * (e[3] ** 2 + e[4] ** 2 + e[5] ** 2))


def stress_norm(s):
    return math.sqrt(s[0] ** 2 + s[1] ** 2 + s[2] ** 2 + 2.0 * (s[3] ** 2 + s[4] ** 2 + s[5] ** 2))


def entry_fraction(u, v, en, d, c):
    """The fraction alpha in [0, 1] of the step at which the apex is reached (brief, 3.3).

    Solves  u + alpha v = c ||en + alpha d||  with u <= 0, given that the end of the step is past
    the apex. The left side minus the right side is concave in alpha, not positive at 0 and positive
    at 1, so there is exactly one root. The discriminant is written so that it is exactly 0 when
    c = 0: the textbook B^2 - A C loses half the digits there (1e-8 of alpha)."""
    dot = lambda a, b: a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + 0.5 * (a[3] * b[3] + a[4] * b[4] + a[5] * b[5])
    dd, nd, nn = dot(d, d), dot(en, d), dot(en, en)
    w = v * en - u * d
    r = c * math.sqrt(max(dot(w, w) - c * c * (dd * nn - nd * nd), 0.0))
    A, B, C = v * v - c * c * dd, u * v - c * c * nd, u * u - c * c * nn
    if B >= 0.0:
        alpha = 0.0 if B + r == 0.0 else -C / (B + r)
    else:
        alpha = (r - B) / A
    return min(max(alpha, 0.0), 1.0)


class Trial:
    __slots__ = ("sig", "C", "eps", "epsp", "g", "kind", "frac", "gam0")

    def __init__(self, sig, C, eps, epsp, g, kind, frac, gam0):
        self.sig, self.C, self.eps, self.epsp = sig, C, eps, epsp
        self.g, self.kind, self.frac, self.gam0 = g, kind, frac, gam0

    @property
    def p(self):                                                # mean stress, compression positive
        return -(self.sig[0] + self.sig[1] + self.sig[2]) / 3.0


class Point:
    def __init__(self, mat, law="closed", mutant=None, floor=0.0):
        if law not in ("off", "closed"):
            raise ValueError(law)
        self.m, self.law, self.mutant, self.floor = mat, law, mutant, floor
        self.eps_n = np.zeros(6)
        self.epsp_n = np.zeros(6)
        self.g_n = 0.0
        self.last = None

    def clone(self):
        q = Point(self.m, self.law, self.mutant, self.floor)
        q.eps_n, q.epsp_n, q.g_n = self.eps_n.copy(), self.epsp_n.copy(), self.g_n
        return q

    # ---- the closed map: elastic or cone, from a trial elastic strain ---------------------
    def _cone_map(self, ee):
        """(sigma, C, elastic strain, gamma0, plastic?) of a trial below the apex."""
        m = self.m
        sig = m.Ce @ ee
        I1 = sig[0] + sig[1] + sig[2]
        s = sig - I1 / 3.0 * M
        ns = stress_norm(s)
        f1 = ns + m.rho * I1 - m.rho * m.T0
        if f1 <= 0.0:
            return sig, m.Ce.copy(), ee.copy(), 0.0, False
        D = 2.0 * m.G + 9.0 * m.K * m.rho * m.rho_bar
        g0 = f1 / D
        n = s / ns if ns >= 1.0e-13 else np.zeros(6)
        ncov = n * np.array([1.0, 1.0, 1.0, 2.0, 2.0, 2.0])
        sig = sig - 3.0 * m.K * m.rho_bar * g0 * M - 2.0 * m.G * g0 * n
        t1 = -(2.0 * m.G * n + 3.0 * m.K * m.rho * M) / D
        C = (m.Ce + 3.0 * m.K * m.rho_bar * np.outer(M, t1) + 2.0 * m.G * np.outer(n, t1)
             - (4.0 * m.G * m.G * g0 / ns if ns > 1.0e-13 else 0.0) * (IDEV_STRESS - np.outer(n, n)))
        return sig, C, ee - m.rho_bar * g0 * M - g0 * ncov, g0, True

    def _at_apex(self, eps, g, kind, frac, gam0):
        m = self.m
        if g <= GTOL:
            g = 0.0
        sig = m.T0 / 3.0 * M
        epsp = eps - (g / 3.0) * M - (m.T0 / (9.0 * m.K)) * M
        return Trial(sig.copy(), self.floor * m.Ce, eps.copy(), epsp, g, kind, frac, gam0)

    # ---- one trial from the committed state ------------------------------------------------
    def trial(self, eps):
        m = self.m
        eps = np.asarray(eps, float)
        c = 3.0 * m.rho_bar
        ee = eps - self.epsp_n - (self.g_n / 3.0) * M           # elastic strain if nothing flows
        tr = ee[0] + ee[1] + ee[2]
        e = IDEV_STRAIN @ ee
        if self.g_n > 0.0:                                      # open at the start of the step
            v = tr - m.T0 / (3.0 * m.K)                         # the volume increment of the step
            if self.mutant == "OPENDILATE":
                v = v - c * strain_norm(e)
            gt = self.g_n + v
            if gt >= 0.0:
                t = self._at_apex(eps, gt, OPEN, 0.0, 0.0)
            else:
                theta = gt / v                                  # the closed fraction, in (0, 1)
                w = 1.0 if self.mutant == "FULLSHEAR" else theta
                es = (m.T0 / (9.0 * m.K) + gt / 3.0) * M + w * e
                sig, C, eel, g0, pl = self._cone_map(es)
                A = np.outer(M, M) / 3.0 + w * IDEV_STRAIN
                if self.mutant != "FULLSHEAR":
                    A = A - (self.g_n / (v * v)) * np.outer(e, M)
                t = Trial(sig, C @ A, eps.copy(), eps - eel, 0.0,
                          CLOSING_CONE if pl else CLOSING_ELASTIC, theta, g0)
        else:
            past = tr - m.T0 / (3.0 * m.K) - c * strain_norm(e)
            if past <= 0.0:                                     # closed: today's elastic / cone map
                sig, C, eel, g0, pl = self._cone_map(ee)
                t = Trial(sig, C, eps.copy(), eps - eel, 0.0, CONE if pl else ELASTIC, 1.0, g0)
            elif self.law == "off":                             # today's apex: all of it is plastic
                t = self._at_apex(eps, 0.0, ENTRY, 1.0, strain_norm(e))
            else:                                               # entry
                een = self.eps_n - self.epsp_n
                u = een[0] + een[1] + een[2] - m.T0 / (3.0 * m.K)
                v = tr - (een[0] + een[1] + een[2])
                en = IDEV_STRAIN @ een
                if self.mutant == "NOSPLIT":
                    t = self._at_apex(eps, past, ENTRY, 1.0, strain_norm(e))
                else:
                    a = entry_fraction(u, v, en, e - en, c)
                    t = self._at_apex(eps, (1.0 - a) * v, ENTRY, a, strain_norm(en + a * (e - en)))
        self.last = t
        return t

    def commit(self):
        t = self.last
        self.eps_n, self.epsp_n, self.g_n = t.eps, t.epsp, t.g
        if self.mutant == "GAPFORGET" and self.g_n > 0.0:       # the gap becomes plastic strain
            self.epsp_n = self.epsp_n + (self.g_n / 3.0) * M
            self.g_n = 0.0
        return t

    def step(self, eps):
        self.trial(eps)
        return self.commit()


def fd_tangent(pt, eps, h=1.0e-9):
    """Central finite difference of the trial stress from the committed state of `pt`."""
    C = np.zeros((6, 6))
    for j in range(6):
        d = np.zeros(6)
        d[j] = h
        C[:, j] = (pt.trial(eps + d).sig - pt.trial(eps - d).sig) / (2.0 * h)
    return C


def run(pt, path):
    """Commit every strain of the path; returns the list of committed trials."""
    return [pt.step(np.asarray(e, float)) for e in path]


def ramp(a, b, n):
    a, b = np.asarray(a, float), np.asarray(b, float)
    return [a + (b - a) * (k + 1) / n for k in range(n)]


def vol(x, ps=False):
    """A strain of volume x: equal in three axes, or in the two axes of the plane (eps_33 = 0)."""
    return np.array([x / 2, x / 2, 0, 0, 0, 0]) if ps else np.array([x / 3, x / 3, x / 3, 0, 0, 0])


def work(pts, eps0=np.zeros(6), sig0=None):
    """Work of the committed path per unit volume, trapezoidal."""
    W, e0 = 0.0, np.asarray(eps0, float)
    s0 = np.zeros(6) if sig0 is None else np.asarray(sig0, float)
    for t in pts:
        W += float(0.5 * (s0 + t.sig) @ (t.eps - e0))
        e0, s0 = t.eps, t.sig
    return W


# --------------------------------------------------------------------------- #
#  The cases shared with the C++ author                                         #
# --------------------------------------------------------------------------- #
K_V1, G_V1 = 190837.58540443616, 81588.19155115394            # V1's moduli (kPa)
RHO30 = rho_plane_strain(30.0)
MATS = {
    "V1": (K_V1, G_V1, 0.2, RHO30, 0.0),                       # V1's material, psi = 0
    "V1D": (K_V1, G_V1, 0.2, RHO30, 0.5 * RHO30),              # the same with dilation
    "SAND0": (1.0e4, 4.6e3, 0.0, RHO30, 0.0),                  # no cohesion at all: T0 = 0
    "COH": (1.0e4, 4.6e3, 10.0, RHO30, 0.3 * RHO30),           # cohesion: T0 = 36 kPa, soft
}


def case_paths():
    """name -> (material, 'PS' or '3D', list of total strains). Every path starts at zero strain."""
    out = {}
    e_p0 = {k: -19.0 / MATS[k][0] for k in MATS}               # the volume strain of p0 = 19 kPa
    for k in MATS:
        for ps in (True, False):
            tag = "PS" if ps else "3D"
            a = vol(e_p0[k], ps)
            for op in (0.002, 0.01, 0.05):
                b = a + vol(op, ps)
                out[f"cycle_{k}_{tag}_{op:g}"] = (k, tag, [a] + ramp(a, b, 7) + ramp(b, a, 9))
            # partial closes and re-opens, then the way home
            b, c_ = a + vol(0.01, ps), a + vol(0.004, ps)
            d, f = a + vol(0.012, ps), a + vol(0.001, ps)
            out[f"partial_{k}_{tag}"] = (k, tag, [a] + ramp(a, b, 5) + ramp(b, c_, 3) + ramp(c_, d, 4)
                                         + ramp(d, f, 6) + ramp(f, a, 3))
    # plane strain from a K0-like state: eps_22 only, so sigma_33 is not the in-plane mean
    for k in ("V1", "V1D", "COH"):
        e0 = np.zeros(6)
        e0[1] = -30.0 / (MATS[k][0] + 4.0 * MATS[k][1] / 3.0)
        b = e0 + vol(0.004, True)
        out[f"k0_{k}_PS"] = (k, "PS", ramp(0 * e0, e0, 4) + ramp(e0, b, 6) + ramp(b, e0, 7))
    # shear and opening together, more shear while open, closing with shear, shear after closing
    for k in ("V1", "V1D", "COH"):
        for ps in (True, False):
            tag = "PS" if ps else "3D"
            a = vol(e_p0[k], ps)
            g1 = np.array([0, 0, 0, 1.0, 0, 0]) if ps else np.array([0.3, -0.5, 0.2, 1.0, 0.4, -0.6])
            q = 19.0 / MATS[k][1]
            s1 = a + 0.6 * q * g1                               # shear while closed
            o = 0.003 + (19.0 + Mat(*MATS[k]).T0 / 3.0) / MATS[k][0]    # the gap opens by about 0.3 %
            s2 = s1 + vol(o, ps) + 1.0e-3 * g1                  # open with shear
            s3 = s2 + 2.0e-3 * g1                               # shear while open
            s4 = s3 + vol(-o + 1.5 * e_p0[k], ps) - 0.7e-3 * g1        # close with shear, further than a
            s5 = s4 + 4.0 * q * g1                              # shear to the cone after closing
            out[f"shear_{k}_{tag}"] = (k, tag, [a] + ramp(a, s1, 3) + ramp(s1, s2, 5) + ramp(s2, s3, 3)
                                       + ramp(s3, s4, 7) + ramp(s4, s5, 5))
            # the same corner points in single steps: one entry step and one closing step carry all
            out[f"big_{k}_{tag}"] = (k, tag, [a, s1, s2, s3, s4, s5])
    # closing on the cone (kind 5): the gap closes in a step whose shear is more than the pressure can carry
    for k in ("V1", "V1D", "COH"):
        for ps in (True, False):
            tag = "PS" if ps else "3D"
            m, z = Mat(*MATS[k]), np.zeros(6)
            apex = m.T0 / (3.0 * m.K)                           # the volume strain of the apex
            q, o = (19.0 + m.T0 / 3.0) / m.G, -20.0 * e_p0[k]   # o: 0.2 % for V1, 3.8 % for the soft COH
            g1 = np.array([0.2, -0.2, 0, 1.0, 0, 0]) if ps else np.array([0.3, -0.5, 0.2, 1.0, 0.4, -0.6])
            a = vol(e_p0[k], ps)
            s1 = z + vol(apex + o, ps)                          # opens
            s2 = s1 + vol(1.9 * e_p0[k] - apex - o, ps) + 9.0 * q * g1               # closes on the cone in one step
            s3 = s2 + 1.0 * q * g1                              # shear on the cone
            s4 = s3 + vol(apex + 0.5 * o - 1.9 * e_p0[k], ps) - 0.5 * q * g1         # opens again
            s5 = s4 + vol(4.0 * e_p0[k] - apex - 0.5 * o, ps) - 9.0 * q * g1         # closes, sheared the other way
            s6 = s5 + 0.2 * q * g1                              # unloads inside the cone
            s7 = s6 + vol(apex + 0.5 * o - 4.0 * e_p0[k], ps) + 3.0 * q * g1         # opens a third time
            s8 = s7 + vol(2.0 * e_p0[k] - apex - 0.5 * o, ps) + 5.0 * q * g1         # and closes in four steps
            out[f"cone_{k}_{tag}"] = (k, tag, [a, s1, s2, s3, s4, s5, s6, s7] + ramp(s7, s8, 4))
    return out


CASES = Path(__file__).with_name("mpm_opening_cases.txt")


def write_cases(path=CASES):
    L = ["# WP-320 cases: one Drucker-Prager point under `mpm opening closed`.",
         "# Generated by `python tests/mpm_opening_reference.py --write-cases`; do not edit by hand.",
         "# The law is Ladruno_implementation/320_mpm_opening_memory.md, section 3. Units kPa.",
         "# material <name> <K> <G> <sigma_y> <rho> <rho_bar>   (Kinf Ko delta1 delta2 H theta all 0)",
         "# case <name> <material> <PS|3D> <steps>",
         "#   s <eps 11 22 33 12 23 31 (engineering shear)> | <sig 11 22 33 12 23 31> | <gap> <kind> <fraction>",
         "# Total strain, committed step by step from zero strain; tension positive.",
         "# kind: 0 elastic, 1 cone, 2 entry, 3 open, 4 closing elastic, 5 closing on the cone.",
         "# fraction: entry -> alpha; closing -> theta; open -> 0; closed -> 1.",
         "# t <36 values>: the consistent tangent of the step above, row by row (closing steps only)."]
    for k, v in MATS.items():
        L.append("material " + k + " " + " ".join(repr(float(x)) for x in v))
    for name, (k, tag, p) in case_paths().items():
        L.append(f"case {name} {k} {tag} {len(p)}")
        for t in run(Point(Mat(*MATS[k])), p):
            L.append("s " + " ".join(repr(float(x)) for x in t.eps) + " | "
                     + " ".join(repr(float(x) + 0.0) for x in t.sig)
                     + f" | {float(t.g)!r} {t.kind} {float(t.frac)!r}")
            if t.kind in (CLOSING_ELASTIC, CLOSING_CONE):
                L.append("t " + " ".join(repr(float(x)) for x in t.C.ravel()))
        L.append("end")
    path.write_text("\n".join(L) + "\n", encoding="utf-8", newline="\n")
    return path


def read_cases(path=CASES):
    mats, cases, cur = {}, {}, None
    for raw in Path(path).read_text(encoding="utf-8").splitlines():
        w = raw.split()
        if not w or w[0].startswith("#"):
            continue
        if w[0] == "material":
            mats[w[1]] = tuple(float(x) for x in w[2:7])
        elif w[0] == "case":
            cur = {"mat": w[2], "form": w[3], "steps": []}
            cases[w[1]] = cur
        elif w[0] == "s":
            a, b, c = (seg.split() for seg in raw[1:].split("|"))
            cur["steps"].append({"eps": np.array(a, float), "sig": np.array(b, float), "g": float(c[0]),
                                 "kind": int(c[1]), "frac": float(c[2]), "C": None})
        elif w[0] == "t":
            cur["steps"][-1]["C"] = np.array(w[1:], float).reshape(6, 6)
    return mats, cases


def report():
    print("one-point cycle, p at the end from p0 = 19 kPa (plane strain, 7 + 9 steps)")
    for k in ("V1", "V1D", "COH"):
        for op in (0.002, 0.01, 0.05):
            _, _, path = case_paths()[f"cycle_{k}_PS_{op:g}"]
            a, b = (run(Point(Mat(*MATS[k]), law), path)[-1].p for law in ("off", "closed"))
            print(f"  {k:4s} open {100 * op:4.1f} %   off {a:10.3f}   closed {b:.12f}")
    print("error of not splitting the entry step (V1D, one step, shear and opening equal)")
    for d in (2e-4, 1e-3, 1e-2):
        a = vol(-19.0 / K_V1, True)
        b = a + vol(d, True) + np.array([0, 0, 0, d, 0, 0])
        g = [run(Point(Mat(*MATS["V1D"]), "closed", mu), [a, b])[-1].g for mu in (None, "NOSPLIT")]
        print(f"  step {d:.0e}: gap {g[0]:.6e} split, {g[1]:.6e} not split ({100 * (g[1] / g[0] - 1):+.2f} %)")


if __name__ == "__main__":
    if "--write-cases" in sys.argv:
        print(write_cases())
    else:
        report()
