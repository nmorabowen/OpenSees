"""
concrete3d_ref.py — numpy reference oracle for LadrunoConcrete3D (CDPM2-grade solid concrete).
ADR: Ladruno_implementation/31_ladruno_concrete3d_adr.md.

P0 SCOPE (this file, gateable BEFORE any return-map / C++ code — red-team blocking fix):
    Implement the fc-NORMALIZED Menetrey-Willam three-invariant FAILURE surface and PROVE it is
    correctly normalized:
      (G1) uniaxial compression  sigma=(-fc,0,0)   lands on f=0 EXACTLY (independent of m0, e),
      (G2) uniaxial tension      sigma=(+ft,0,0)   lands on f=0 EXACTLY  => fixes m0,
      (G3) deviatoric meridian ratio  rho_t/rho_c == e   (the eccentricity IS that ratio),
      (G4) KUPFER equibiaxial: solve e from the target equibiaxial strength fcc/fc (default 1.16),
           recovering the canonical concrete eccentricity e ~ 0.52  (ADR 4.1 option (b)).
    Also: the lateral-sigma3 MIXED-CONTROL residual contract (a stub here — the constant-/passive-
    confinement boundary condition that P1's return map and §4.6's confined-fiber view consume).

Surface (ADR 4.1; PIN against Grassl et al. 2013 IJSS 50:3805-3816 + Menetrey-Willam 1995 by Eq.
number at code-review). With xi = I1/sqrt(3), rho = sqrt(2*J2), Lode angle theta in [0, pi/3]:

    f(xi,rho,theta) = (sqrt(1.5)*rho/fc)^2
                    + m0 * ( rho*r(theta,e)/(sqrt(6)*fc) + xi/(sqrt(3)*fc) )
                    - 1                                   (un-hardened: qh1=qh2=1)
    m0 = 3*(fc^2 - ft^2)/(fc*ft) * e/(e+1)
    r(theta,e) = Willam-Warnke elliptic Lode function, e in [0.5, 1]  (0.5 = convexity limit)

Sign convention: COMPRESSION NEGATIVE (continuum-mechanics / OpenSees). fc, ft are entered as
POSITIVE magnitudes; compressive stresses are negative.
Voigt order matches the C++ spine: {00,11,22,01,12,02}.
Run standalone (any numpy interpreter, no OpenSees):  python tests/_testbed/concrete3d_ref.py
"""

import numpy as np

SQRT3 = np.sqrt(3.0)
SQRT6 = np.sqrt(6.0)
F_TOL_HONEST = 3.1e-6   # B5: units-free honest-f tolerance (was 1e-7*(fc+1): 0.3 in Pa); mirrors the kernel
SQRT1_5 = np.sqrt(1.5)
TOL_ONSURF = 1.0e-12   # algebraic on-surface identities (G1/G2) must be machine-exact
TOL_RATIO = 1.0e-10    # meridian-ratio identity (G3)


# ---------------------------------------------------------------------------
# Stress invariants  (xi, rho, Lode angle theta)
# ---------------------------------------------------------------------------
def invariants(sig):
    """sig = Voigt {s00,s11,s22,s01,s12,s02}. Returns (xi, rho, theta, I1, J2, J3)."""
    s = np.asarray(sig, float)
    s00, s11, s22, s01, s12, s02 = s
    I1 = s00 + s11 + s22
    p = I1 / 3.0
    # deviator
    d00, d11, d22 = s00 - p, s11 - p, s22 - p
    J2 = 0.5 * (d00 * d00 + d11 * d11 + d22 * d22) + s01 * s01 + s12 * s12 + s02 * s02
    # J3 = det of the deviatoric tensor
    J3 = (d00 * (d11 * d22 - s12 * s12)
          - s01 * (s01 * d22 - s12 * s02)
          + s02 * (s01 * s12 - d11 * s02))
    xi = I1 / SQRT3
    rho = np.sqrt(max(2.0 * J2, 0.0))
    # Lode angle: cos(3 theta) = (3*sqrt(3)/2) * J3 / J2^(3/2),  theta in [0, pi/3]
    if J2 <= 1.0e-300:
        theta = 0.0
    else:
        c3 = (3.0 * SQRT3 / 2.0) * J3 / (J2 ** 1.5)
        c3 = min(1.0, max(-1.0, c3))
        theta = np.arccos(c3) / 3.0
    return xi, rho, theta, I1, J2, J3


def principal_to_voigt(s1, s2, s3):
    return np.array([s1, s2, s3, 0.0, 0.0, 0.0], float)


# ---------------------------------------------------------------------------
# Willam-Warnke elliptic Lode function r(theta, e)
#   verified by hand (ADR review):  r(theta=0)=1/e (tensile meridian),
#                                    r(theta=pi/3)=1 (compressive meridian)
#   => deviatoric meridian ratio  rho_t/rho_c = r_c/r_t = e
# ---------------------------------------------------------------------------
def lode_r(theta, e):
    # Convex for e in [0.5,1] (Willam-Warnke 1975). NOTE: a naive per-sextant 1/r second-derivative
    # ("g+g''") polar test reports false violations near theta~52deg for larger e and is NOT the
    # correct convexity criterion for the elliptic interpolation — do not "fix" a non-bug.
    ct = np.cos(theta)
    num = 4.0 * (1.0 - e * e) * ct * ct + (2.0 * e - 1.0) ** 2
    rad = 4.0 * (1.0 - e * e) * ct * ct + 5.0 * e * e - 4.0 * e
    rad = max(rad, 0.0)
    den = 2.0 * (1.0 - e * e) * ct + (2.0 * e - 1.0) * np.sqrt(rad)
    return num / den


def m0_of(fc, ft, e):
    return 3.0 * (fc * fc - ft * ft) / (fc * ft) * e / (e + 1.0)


def yield_f(sig, fc, ft, e, qh1v=1.0, qh2v=1.0):
    """CDPM2 yield function f_p — Grassl et al. 2013 IJSS Eq. (18). qh1v=qh2v=1 => failure surface
    Eq. (21) = Menetrey-Willam. COMPRESSION NEGATIVE. Note xi/(sqrt3 fc) = (I1/3)/fc = sigV/fc."""
    xi, rho, theta, *_ = invariants(sig)
    m0 = m0_of(fc, ft, e)
    r = lode_r(theta, e)
    sigV_fc = xi / (SQRT3 * fc)                       # = sigma_V/fc  (Eq.12: sigV=I1/3)
    AV = rho / (SQRT6 * fc) + sigV_fc                 # the ellipsoidal hardening-cap base
    RR = rho * r / (SQRT6 * fc) + sigV_fc             # the m0-friction bracket (carries Lode r)
    quad = SQRT1_5 * rho / fc                         # sqrt(3/2) rho/fc
    # Eq. (18): {[1-qh1]AV^2 + quad}^2 + m0 qh1^2 qh2 RR - qh1^2 qh2^2
    return ((1.0 - qh1v) * AV * AV + quad) ** 2 \
        + m0 * qh1v * qh1v * qh2v * RR - (qh1v * qh1v) * (qh2v * qh2v)


# ---------------------------------------------------------------------------
# CDPM2 plasticity HARDENING building blocks (Grassl et al. 2013, Sec. 2.2.3-2.2.4).
# Unit-verified here; wired into the hardening return map in the next increment.
#   qh1(kp)  Eq. (30)   pre-peak size: qh0 -> 1 over kp in [0,1], slope Hp at kp=1^-
#   qh2(kp)  Eq. (31)   post-peak: 1 (kp<1), then 1+Hp(kp-1)
#   xh(sigV) Eqs. (33-36)  hardening DUCTILITY measure; Rh=-sigV/fc-1/3 (Eq.34) => more ductile
#            under compression (sigV<0 => Rh>0 => larger xh => slower kp => more plastic strain to peak)
# ---------------------------------------------------------------------------
def qh1(kp, qh0, Hp):
    if kp < 1.0:
        return qh0 + (1.0 - qh0) * (kp**3 - 3.0 * kp**2 + 3.0 * kp) \
            - Hp * (kp**3 - 3.0 * kp**2 + 2.0 * kp)
    return 1.0


def qh2(kp, Hp):
    return 1.0 if kp < 1.0 else 1.0 + Hp * (kp - 1.0)


# WP-312 (mirror of the kernel hardTolF/hardTolK): the round-off floor of the hardening return's dimensionless tests --
# R3 is a difference of terms of size qh2^2, R4 of size 1 + kp, so neither resolves below a few ULP of that size.
_HARD_ROUNDOFF = 16.0 * 2.220446049250313e-16


def _hard_tol_f(tol, kp, Hp):
    q = qh2(kp, Hp)
    return max(tol, _HARD_ROUNDOFF * q * q)


def _hard_tol_k(tol, kp):
    return max(tol, _HARD_ROUNDOFF * (1.0 + abs(kp)))


def ductility_xh(sigV, fc, Ah, Bh, Ch, Dh):
    Rh = -sigV / fc - 1.0 / 3.0                       # Eq. (34)
    if Rh >= 0.0:
        return Ah - (Ah - Bh) * np.exp(-Rh / Ch)      # Eq. (33) upper branch
    Eh = Bh - Dh                                      # Eq. (35)
    Fh = (Bh - Dh) * Ch / (Ah - Bh)                   # Eq. (36)
    return Eh * np.exp(Rh / Fh) + Dh                  # Eq. (33) lower branch


# ---------------------------------------------------------------------------
# Meridian radii rho(xi) on the tensile (theta=0) and compressive (theta=pi/3)
# meridians, by root-finding rho on the failure surface at a fixed xi.
# ---------------------------------------------------------------------------
def _rho_on_meridian(xi, theta, fc, ft, e):
    """Solve f=0 for rho at fixed (xi, theta). f is quadratic in rho => closed form."""
    m0 = m0_of(fc, ft, e)
    r = lode_r(theta, e)
    A = 1.5 / (fc * fc)                  # coeff of rho^2
    B = m0 * r / (SQRT6 * fc)            # coeff of rho^1
    C = m0 * xi / (SQRT3 * fc) - 1.0     # constant
    disc = B * B - 4.0 * A * C
    if disc < 0.0:
        return np.nan
    return (-B + np.sqrt(disc)) / (2.0 * A)


def meridian_ratio(fc, ft, e, xi_over_fc=-1.0):
    """rho_t/rho_c at a representative compressive xi (default xi = -fc)."""
    xi = xi_over_fc * fc
    rho_t = _rho_on_meridian(xi, 0.0, fc, ft, e)         # tensile meridian
    rho_c = _rho_on_meridian(xi, np.pi / 3.0, fc, ft, e)  # compressive meridian
    return rho_t / rho_c


# ---------------------------------------------------------------------------
# Kupfer equibiaxial strength  fcc = |sigma| at sigma=(-fcc,-fcc,0) on the surface,
# and the inverse: solve eccentricity e so fcc/fc == target (ADR 4.1 option b).
# ---------------------------------------------------------------------------
def equibiaxial_strength(fc, ft, e):
    """Return fcc (positive magnitude) at biaxial compression on the failure surface."""
    def f_of_b(b):
        return yield_f(principal_to_voigt(-b, -b, 0.0), fc, ft, e)
    lo, hi = 0.5 * fc, 3.0 * fc
    flo, fhi = f_of_b(lo), f_of_b(hi)
    # f increases with b (more compression -> off the surface positive); bracket sign change
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        fm = f_of_b(mid)
        if flo * fm <= 0.0:
            hi, fhi = mid, fm
        else:
            lo, flo = mid, fm
        if hi - lo < 1.0e-12 * fc:
            break
    return 0.5 * (lo + hi)


def eccentricity_from_kupfer(fc, ft, target_fcc_ratio=1.16):
    """Solve e in [0.5,1] so equibiaxial fcc/fc == target. ADR 4.1(b)."""
    def g(e):
        return equibiaxial_strength(fc, ft, e) / fc - target_fcc_ratio
    lo, hi = 0.5 + 1.0e-6, 1.0 - 1.0e-9
    glo, ghi = g(lo), g(hi)
    if glo * ghi > 0.0:
        raise RuntimeError(f"no e in [0.5,1] hits fcc/fc={target_fcc_ratio} for ft/fc={ft/fc:.3f}"
                           f" (g(lo)={glo:+.4f}, g(hi)={ghi:+.4f})")
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        gm = g(mid)
        if glo * gm <= 0.0:
            hi, ghi = mid, gm
        else:
            lo, glo = mid, gm
        if hi - lo < 1.0e-12:
            break
    return 0.5 * (lo + hi)


# ---------------------------------------------------------------------------
# Lateral-sigma3 MIXED-CONTROL residual contract (stub for P1 + §4.6).
# The confined uniaxial / triaxial driver holds the axial strain and Newton-solves the
# lateral strains so a chosen lateral residual vanishes:
#     free surface (plain reduction):   R = sigma_lat                  = 0
#     ACTIVE confinement (prescribed):  R = sigma_lat + p              = 0
#     PASSIVE confinement (hoop spring): R = sigma_lat + sigma_hoop(eps_lat) = 0
# At P0 there is no stress update yet; this documents the contract the return map will satisfy.
# ---------------------------------------------------------------------------
def lateral_residual(sigma_lat, eps_lat, mode="free", p=0.0, hoop_law=None):
    if mode == "free":
        return sigma_lat
    if mode == "active":
        return sigma_lat + p
    if mode == "passive":
        if hoop_law is None:
            raise ValueError("passive confinement needs hoop_law(eps_lat) -> sigma_hoop")
        return sigma_lat + hoop_law(eps_lat)
    raise ValueError(f"unknown confinement mode {mode!r}")


# ---------------------------------------------------------------------------
# P0 GATE
# ---------------------------------------------------------------------------
def run_p0_gate(fc=30.0, ft=3.0, target_fcc_ratio=1.16, verbose=True):
    results = {}

    # derive e from Kupfer (ADR 4.1 option b), then m0 follows
    e = eccentricity_from_kupfer(fc, ft, target_fcc_ratio)
    m0 = m0_of(fc, ft, e)
    results["e"] = e
    results["m0"] = m0

    # G1: uniaxial compression on surface (must be machine-exact, independent of m0/e)
    f_uc = yield_f(principal_to_voigt(-fc, 0.0, 0.0), fc, ft, e)
    results["G1_uniaxial_compression_f"] = f_uc

    # G2: uniaxial tension on surface (must be machine-exact; this is what fixes m0)
    f_ut = yield_f(principal_to_voigt(ft, 0.0, 0.0), fc, ft, e)
    results["G2_uniaxial_tension_f"] = f_ut

    # G3: ECCENTRICITY identity of the Lode function (exact, machine-precision).
    # e is the DEVIATORIC out-of-roundness: r(theta=0)=1/e, r(theta=pi/3)=1 => r_c/r_t = e.
    # (NOT the full-surface meridian ratio rho_t/rho_c, which the quadratic rho^2 term shifts
    #  away from e and which is reported below as physical output.)
    r_t = lode_r(0.0, e)
    r_c = lode_r(np.pi / 3.0, e)
    g3_err = max(abs(r_t * e - 1.0), abs(r_c - 1.0))
    results["G3_r_tensile"] = r_t
    results["G3_r_compressive"] = r_c
    results["G3_ecc_identity_err"] = g3_err
    # physical surface meridian ratios (informational): should rise toward 1 with confinement
    surf_mr = {x: meridian_ratio(fc, ft, e, xi_over_fc=x) for x in (-1.0, -3.0, -5.0)}
    results["surface_meridian_ratio"] = surf_mr

    # G4: Kupfer equibiaxial fcc/fc reproduces target
    fcc = equibiaxial_strength(fc, ft, e)
    results["G4_fcc_over_fc"] = fcc / fc

    ok = (abs(f_uc) < TOL_ONSURF and abs(f_ut) < TOL_ONSURF
          and g3_err < TOL_RATIO
          and abs(fcc / fc - target_fcc_ratio) < 1.0e-10   # bisection-tight, not the loose 1e-6
          and 0.50 < e < 0.55)                             # canonical concrete band (independent fact)
    results["PASS"] = bool(ok)

    if verbose:
        smr = "  ".join(f"xi={x:+.0f}fc:{v:.3f}" for x, v in surf_mr.items())
        print(f"  fc={fc}  ft={ft}  ft/fc={ft/fc:.3f}  target fcc/fc={target_fcc_ratio}")
        print(f"  e (from Kupfer)              = {e:.6f}   (canonical concrete ~0.52, convex>0.5)")
        print(f"  m0                           = {m0:.6f}")
        print(f"  G1 |f| uniaxial compression  = {abs(f_uc):.3e}   (tol {TOL_ONSURF:.0e})")
        print(f"  G2 |f| uniaxial tension      = {abs(f_ut):.3e}   (tol {TOL_ONSURF:.0e})")
        print(f"  G3 ecc identity r(0)e=1,r(60)=1 err = {g3_err:.3e}   (tol {TOL_RATIO:.0e})")
        print(f"     surface meridian rho_t/rho_c: {smr}   (rises to 1 with confinement)")
        print(f"  G4 equibiaxial fcc/fc        = {fcc/fc:.6f}  (target {target_fcc_ratio})")
        print(f"  => P0 GATE {'PASS' if ok else 'FAIL'}")
    return results


# ===========================================================================
# P1 — semi-implicit Menetrey-Willam return map (perfect plasticity, qh=1).
#
# Return in INVARIANT (xi, rho) space with the Lode angle theta FROZEN at the trial value
# (the ADR semi-implicit scheme): the deviatoric return is radial, so it sidesteps the
# d(theta)/d(sigma) Lode-corner singularity. Unknowns (xi, rho, dlam); 3x3 Newton on:
#     xi  = xi_tr  - 3K * dlam * m_v        (m_v = dg/dxi  = Df * m0/(sqrt3 fc), dilatancy-scaled)
#     rho = rho_tr - 2G * dlam * m_s        (m_s = dg/drho = 3 rho/fc^2 + m0 r/(sqrt6 fc))
#     f(xi, rho; theta_tr) = 0
# NON-ASSOCIATED flow: Df in (0,1] scales the volumetric (dilatant) flow; Df=1 => associated.
# Apex: if the deviatoric return would drive rho<=0, return to the hydrostatic-tension apex
#       xi_apex = sqrt3 fc / m0 (where f(xi,0)=0), rho=0.
# Hardening qh1/qh2 + ductility measure x(sigma) = the NEXT P1 increment (this slice gives the
# PEAK-STRENGTH envelope, which is the failure surface and the headline confined-triaxial gate).
# ===========================================================================
# Sub-incrementation mode the gates below build their materials with ("det" = the deterministic DEFAULT, "adaptive" =
# the direct-then-halving path). The two OOFEM-referenced gates (run_flow_potential_gate F2, run_compression_drive_gate G1)
# pin the DIRECT backward-Euler value of a far-outside increment (OOFEM's own one-step con2dpm2 -2.5448 MPa, and the
# step-converged 10-sub values), which is by definition what a single direct return gives; the deterministic default
# deliberately subdivides such increments (n = ceil(f_trial/0.3) pieces) and lands elsewhere (-2.25 at one sub-step,
# +1.1 % at ten), so those gates run in "adaptive" mode (direct where it converges) -- see _pin_adaptive().
_DEFAULT_SUBINCR_MODE = "det"


class _pin_adaptive:
    def __enter__(self):
        global _DEFAULT_SUBINCR_MODE
        self._old, _DEFAULT_SUBINCR_MODE = _DEFAULT_SUBINCR_MODE, "adaptive"

    def __exit__(self, *a):
        global _DEFAULT_SUBINCR_MODE
        _DEFAULT_SUBINCR_MODE = self._old


def make_material(E, nu, fc, ft, Df=1.0, target_fcc_ratio=1.16, e=None,
                  qh0=0.3, Hp=0.5, Ah=0.08, Bh=0.003, Ch=2.0, Dh=1.0e-6, eta=0.0,
                  ct_temper="none", tension_law="exp", eps_fc=0.0, flow_potential="legacy",
                  max_subincr=0, compression_drive="legacy", tc_temper="none", subincr_mode=None):
    # qh0,Hp: hardening laws Eq.30-31.  Ah,Bh,Ch,Dh: ductility measure Eq.33 (literature defaults;
    # calibrated per-concrete from peak strains — flagged in ADR 6 as recalibrate-for-fork-data).
    # eta: Duvaut-Lions viscoplastic relaxation time (ADR 4.4). eta=0 => inviscid, BYTE-identical to
    #   the Tier-1 path. eta>0 relaxes the plastic return toward the inviscid solution with the factor
    #   beta = dt/(eta+dt); see `damaged_step_tensor`. Units of TIME (consistent with the analysis dt).
    if e is None:
        e = eccentricity_from_kupfer(fc, ft, target_fcc_ratio)
    K = E / (3.0 * (1.0 - 2.0 * nu))
    G = E / (2.0 * (1.0 + nu))
    # tension_law: 'exp' (the ORACLE default — keeps every P2 gate byte-identical; the pre-2026-09 fork law)
    #   or 'bilinear' (Grassl 2013 Eq.51/58/59 + the literal Eq.45 kdt2 history; the MATERIAL default in the
    #   nDMaterial wrapper since WP concrete3d-oracle-diagnosis). eps_fc > 0: the compressive softening
    #   strain used DIRECTLY (the wrapper's -epsFc, or its Gc-calibrated value); 0 => legacy Gc/(fc*lch).
    return dict(E=E, nu=nu, fc=fc, ft=ft, e=e, m0=m0_of(fc, ft, e), Df=Df, K=K, G=G,
                qh0=qh0, Hp=Hp, Ah=Ah, Bh=Bh, Ch=Ch, Dh=Dh, eta=eta, ct_temper=ct_temper,
                tension_law=tension_law, eps_fc=eps_fc, flow_potential=flow_potential,
                max_subincr=max_subincr, compression_drive=compression_drive, tc_temper=tc_temper,
                subincr_mode=(subincr_mode or _DEFAULT_SUBINCR_MODE))


# ---------------------------------------------------------------------------
# P2h — compression->tension damage-coupling TEMPER (the `-ctTemper` modes). Per literal CDPM2 (Eq.43,
# kappa_dt-dot = eps_tilde-dot, NO (1-alpha_c) factor) the tensile damage history accumulates during
# compression too, so a compression excursion PRE-DAMAGES a subsequent tension reload to ~0 (the DT5
# diagnostic). `ct_temper` scales the tensile-history (kdt1/kdt2) accumulation by a tensile weight w_t:
#   'none'   : w_t = 1            -> literal CDPM2 (default; BYTE-identical to the un-tempered drivers)
#   'alphat' : w_t = 1 - alpha_c  -> stress-state weight; compression (alpha_c~1) => w_t~0, no tension
#              pre-damage. Leaves BOTH monotonic backbones EXACT (alpha_c=0 in tension => w_t=1; the
#              compression backbone rides the kdc channel) and removes ONLY the cross-coupling.
#   'proj'   : w_t = ||proj of d eps_p onto TENSILE-stress directions|| / ||d eps_p||  -> the fraction of
#              the plastic-strain increment that acts along POSITIVE effective-stress principal directions.
#              In compression ALL principals are compressive => the projection is empty => w_t=0 (full
#              shield). NB the plastic strain's OWN positive part is NOT a valid shield: compression's
#              dilatant flow makes the lateral plastic strains positive, so ||<deps_p>+||/||deps_p|| stays
#              large in compression. Projecting onto the tensile-STRESS frame is the correct mechanistic
#              measure. 'proj' lightly softens the monotonic TENSION backbone (the loaded axial direction
#              carries < 100% of ||deps_p|| because of the lateral plastic flow).
# Both temper modes -> 0 in pure compression and -> 1 (alphat) / <1 (proj) in pure tension.
# ---------------------------------------------------------------------------
def tensile_damage_weight(mp, ac, depl6, w_stress, V_stress):
    """Tensile-damage-history weight w_t for the -ctTemper modes. `ac`=alpha_c (Eq.46); `depl6`=the
    plastic-strain increment (Voigt tensor); `w_stress`,`V_stress`=the EFFECTIVE-stress eigenvalues and
    eigenvectors (proj projects depl onto the directions where w_stress>0)."""
    mode = mp.get("ct_temper", "none")
    if mode == "alphat":
        w = 1.0 - ac
        return w if w > 0.0 else 0.0
    if mode == "proj":
        M = voigt_to_mat(depl6)
        nrm = float(np.sqrt(np.sum(M * M)))
        if nrm <= 1.0e-300:
            return 1.0
        Deig = V_stress.T @ M @ V_stress                 # plastic-strain increment in the stress eigenframe
        floor = 1.0e-6 * mp["ft"]
        tens = sum(Deig[a, a] ** 2 for a in range(3) if w_stress[a] > floor)   # tensile-stress directions
        return float(np.sqrt(tens) / nrm)
    return 1.0   # 'none' (literal CDPM2)


# ---------------------------------------------------------------------------
# PV20 — tension->compression damage-coupling TEMPER (the `-tcTemper` modes; the mirror of -ctTemper).
# Literal CDPM2 (Eq.48) feeds the compressive plastic history kdc1 with alpha_c * beta_c * ||d eps_p||, the
# FULL plastic-strain increment. In a cracked-then-compressed state (RC panel in shear: crack at ~45 deg, strut
# orthogonal) CDPM2 represents the crack opening as plastic strain along the TENSILE principal; once the strut
# dominates (alpha_c -> 1) that crack-opening plastic strain is counted as compressive (crushing) damage history,
# and the strut softens at ~0.2 fc while the steel is elastic (PV20: tau 1.76 -> 0.03 MPa vs test 4.26).
#   'none' : w_c = 1 -> literal CDPM2 (byte-identical; `-tcTemper none`)
#   'proj' : w_c = ||Phi d eps_p Phi|| / ||d eps_p||, Phi = diag(phi_a) in the effective-stress eigenframe,
#            phi_a = 1 for sigma_bar_a <= TC_DEAD ft, 0 for sigma_bar_a >= TC_BAND ft, linear in between: 1 on
#            non-tensile directions, 0 on a crack direction, continuous. The dead zone keeps a nominally-zero
#            lateral effective stress (uniaxial-stress compression with omega_t ~ 1 leaves sigma_bar_lat ~ 1e-5 ft
#            undetermined) on the literal path: w_c == 1.0 and eps_tilde_c == eps_tilde EXACTLY when every
#            effective principal is <= TC_DEAD ft.
# ---------------------------------------------------------------------------
TC_DEAD, TC_BAND = 1.0e-3, 0.05


def _tc_phi(mp, w_stress):
    ft = mp["ft"]
    return np.clip(1.0 - (np.asarray(w_stress, float) - TC_DEAD * ft) / ((TC_BAND - TC_DEAD) * ft), 0.0, 1.0)


def compressive_damage_weight(mp, depl6, w_stress, V_stress):
    """kdc1 (Eq.48) weight w_c for the -tcTemper modes (see the block comment above)."""
    if mp.get("tc_temper", "none") != "proj":
        return 1.0
    if float(np.max(w_stress)) <= TC_DEAD * mp["ft"]:
        return 1.0
    M = voigt_to_mat(depl6)
    nrm = float(np.sqrt(np.sum(M * M)))
    if nrm <= 1.0e-300:
        return 1.0
    phi = _tc_phi(mp, w_stress)
    Deig = V_stress.T @ M @ V_stress
    P = phi[:, None] * Deig * phi[None, :]
    return float(np.sqrt(np.sum(P * P)) / nrm)


def compressive_equiv_strain(mp, w_stress, et):
    """Equivalent strain that drives the CDPM2 compressive history (Eq.47). 'none': the full eps_tilde (literal).
    'proj': eps_tilde of the COMPRESSIVE part (tensile principals scaled by phi_a -> zeroed on a crack; see
    compressive_damage_weight) — identical whenever every effective principal is <= TC_DEAD ft; in a cracked state the hardened crack stress (qh2 ft, qh2 = 1 + Hp (kp-1)
    grows to ~3 across a crack) no longer pushes kappa_dc past eps0 while the strut is at ~0.2 fc."""
    if mp.get("tc_temper", "none") != "proj":
        return et
    if float(np.max(w_stress)) <= TC_DEAD * mp["ft"]:
        return et
    w = np.asarray(w_stress, float)
    return equiv_strain_general(np.minimum(w, 0.0) + _tc_phi(mp, w) * np.maximum(w, 0.0), mp)


def _yf_inv(xi, rho, r, mp):
    """MW yield value from invariants directly (theta enters via the frozen r)."""
    return (SQRT1_5 * rho / mp["fc"]) ** 2 \
        + mp["m0"] * (rho * r / (SQRT6 * mp["fc"]) + xi / (SQRT3 * mp["fc"])) - 1.0


def return_map_principal(sig_tr, mp, tol=1.0e-12):
    """sig_tr = 3 trial principal stresses.
    Returns (sig_new[3], plastic, f_after, dlam, converged)."""
    fc, m0, Df, K, G = mp["fc"], mp["m0"], mp["Df"], mp["K"], mp["G"]
    sv = np.array([sig_tr[0], sig_tr[1], sig_tr[2], 0.0, 0.0, 0.0])
    xi_tr, rho_tr, th_tr, *_ = invariants(sv)
    f_tr = yield_f(sv, fc, mp["ft"], mp["e"])
    if f_tr <= tol * fc:
        return np.array(sig_tr, float), False, f_tr, 0.0, True
    r = lode_r(th_tr, mp["e"])
    m_v = Df * m0 / (SQRT3 * fc)            # dg/dxi (constant, dilatancy-scaled)
    p_tr = xi_tr / SQRT3
    s_tr = np.array(sig_tr, float) - p_tr   # trial deviator principals

    # smooth semi-implicit Newton in (xi, rho, dlam); theta frozen at th_tr.
    # FLOW gradient m_s = dg/drho is Lode-INDEPENDENT (CDPM2 potential has no r; Eq.22-25) — NOT
    # df/drho. The YIELD gradient (Jacobian row 3) keeps r. Volumetric flow m_v carries dilatancy Df.
    xi, rho, dlam = xi_tr, rho_tr, 0.0
    apex = False
    converged = False
    for _ in range(100):
        m_s = 3.0 * rho / (fc * fc) + m0 / (SQRT6 * fc)          # dg/drho (flow, NO Lode r)
        R1 = xi - xi_tr + 3.0 * K * dlam * m_v
        R2 = rho - rho_tr + 2.0 * G * dlam * m_s
        R3 = _yf_inv(xi, rho, r, mp)
        if abs(R1) + abs(R2) + abs(R3) < tol * (fc + 1.0):
            converged = True
            break
        J = np.array([
            [1.0, 0.0, 3.0 * K * m_v],
            [0.0, 1.0 + 2.0 * G * dlam * (3.0 / (fc * fc)), 2.0 * G * m_s],
            [m0 / (SQRT3 * fc), 3.0 * rho / (fc * fc) + m0 * r / (SQRT6 * fc), 0.0],
        ])
        dx = np.linalg.solve(J, -np.array([R1, R2, R3]))
        xi, rho, dlam = xi + dx[0], rho + dx[1], dlam + dx[2]
        if rho < 0.0:
            apex = True
            break

    if apex:
        # Hydrostatic-tension APEX return: the deviatoric flow would drive rho<0, so project to
        # the cone vertex (rho=0, xi=sqrt3 fc/m0 where f(xi,0)=0). dlam is reconciled to the
        # VOLUMETRIC-only flow that reaches the vertex (NOT the stale deviatoric iterate):
        # dlam = (xi_tr - xi_apex)/(3K m_v). The rigorous non-unique vertex multiplier
        # (Koiter multi-surface, ADR 4.2) is deferred to the dedicated vertex sub-algorithm; the
        # trigger here is a transient-overshoot heuristic (a-priori cone test = P2+). See LEDGER_quirks.
        xi = SQRT3 * fc / m0
        p_new = xi / SQRT3
        sig_new = np.array([p_new, p_new, p_new])
        f_apex = _yf_inv(xi, 0.0, r, mp)
        dlam_apex = (xi_tr - xi) / (3.0 * K * m_v) if m_v > 0.0 else 0.0
        return sig_new, True, f_apex, dlam_apex, abs(f_apex) < tol * (fc + 1.0)

    p_new = xi / SQRT3
    dev_scale = rho / rho_tr if rho_tr > 0.0 else 0.0
    sig_new = s_tr * dev_scale + p_new
    f_after = yield_f(np.array([sig_new[0], sig_new[1], sig_new[2], 0, 0, 0]),
                      fc, mp["ft"], mp["e"])
    return sig_new, True, f_after, dlam, converged


def _elastic_pred(sig_n, deps, mp):
    lam = mp["K"] - 2.0 * mp["G"] / 3.0
    tr = deps.sum()
    return sig_n + lam * tr + 2.0 * mp["G"] * deps


def drive_axial(mp, eps11_path, confine="free", sigma3=0.0, hoop_k=0.0):
    """Strain-driven principal-stress integrator with lateral mixed control (sym eps22=eps33).
    confine: 'free' (sigma_lat=0), 'active' (sigma_lat=-sigma3), 'passive' (sigma_lat=-hoop_k*eps_lat).
    Returns dict of arrays."""
    def _hoop():
        return (lambda x: hoop_k * x) if confine == "passive" else None
    eps = np.zeros(3)
    sig = np.zeros(3)
    el = 0.0
    out = {k: [] for k in ("eps11", "sig11", "eps_lat", "sig_lat", "f", "epl_lat", "plastic", "conv")}
    for e11 in eps11_path:
        # inner Newton on lateral strain el so the lateral residual vanishes (FD Jacobian, |J| floor)
        inner_conv = False
        for _ in range(80):
            deps = np.array([e11 - eps[0], el - eps[1], el - eps[2]])
            snew, _, _, _, _ = return_map_principal(_elastic_pred(sig, deps, mp), mp)
            slat = 0.5 * (snew[1] + snew[2])
            res = lateral_residual(slat, el, confine, p=sigma3, hoop_law=_hoop())
            if abs(res) < 1.0e-10 * (mp["fc"] + 1.0):
                inner_conv = True
                break
            d = 1.0e-8 * (abs(el) + 1.0e-6)
            deps2 = np.array([e11 - eps[0], (el + d) - eps[1], (el + d) - eps[2]])
            snew2, _, _, _, _ = return_map_principal(_elastic_pred(sig, deps2, mp), mp)
            slat2 = 0.5 * (snew2[1] + snew2[2])
            res2 = lateral_residual(slat2, el + d, confine, p=sigma3, hoop_law=_hoop())
            Jd = (res2 - res) / d
            if abs(Jd) < 1.0e-12:                       # |J| floor through the elastic/plastic kink
                Jd = 1.0e-12 if Jd >= 0.0 else -1.0e-12
            el -= res / Jd
        deps = np.array([e11 - eps[0], el - eps[1], el - eps[2]])
        snew, plastic, f_after, _, map_conv = return_map_principal(_elastic_pred(sig, deps, mp), mp)
        sig = snew
        eps = np.array([e11, el, el])
        # lateral plastic strain PROXY (ordering-only: conflates volumetric + deviatoric parts)
        epl_lat = el - (sig[1] - mp["nu"] * (sig[0] + sig[2])) / mp["E"]
        for k, v in (("eps11", e11), ("sig11", sig[0]), ("eps_lat", el),
                     ("sig_lat", 0.5 * (sig[1] + sig[2])), ("f", f_after),
                     ("epl_lat", epl_lat), ("plastic", plastic),
                     ("conv", bool(inner_conv and map_conv))):
            out[k].append(v)
    return {k: np.array(v) for k, v in out.items()}


def confined_strength_analytic(mp, sigma3):
    """fcc: axial magnitude where sigma=(-s,-sigma3,-sigma3) crosses f=0 (oracle-of-oracle)."""
    def f_of_s(s):
        return yield_f(principal_to_voigt(-s, -sigma3, -sigma3), mp["fc"], mp["ft"], mp["e"])
    lo, hi = sigma3, sigma3 + 5.0 * mp["fc"]
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if f_of_s(lo) * f_of_s(mid) <= 0.0:
            hi = mid
        else:
            lo = mid
        if hi - lo < 1.0e-12 * mp["fc"]:
            break
    return 0.5 * (lo + hi)


def run_p1_gate(E=30000.0, nu=0.2, fc=30.0, ft=3.0, verbose=True):
    mp = make_material(E, nu, fc, ft, Df=1.0)
    res = {}

    # H1: return-to-surface — f recomputed INDEPENDENTLY from the recorded principal stresses
    # (NOT the map's self-reported f_after, which is tautological for the reconstruction step).
    # Never OUTSIDE the surface (signed max f<=tol; elastic states sit INSIDE with f<0); plastic
    # steps land ON it (|f|~0); every step's Newton CONVERGED.
    d = drive_axial(mp, np.linspace(0, -0.01, 400), confine="active", sigma3=0.1 * fc)
    pmask = d["plastic"].astype(bool)
    f_indep = np.array([yield_f(principal_to_voigt(d["sig11"][i], d["sig_lat"][i], d["sig_lat"][i]),
                                fc, ft, mp["e"]) for i in range(len(d["sig11"]))])
    res["H1_max_f_signed"] = float(np.max(f_indep))                  # must be <= tol (no overshoot)
    res["H1_max_f_on_plastic"] = float(np.max(np.abs(f_indep[pmask]))) if pmask.any() else 0.0
    res["H1_all_converged"] = bool(d["conv"].all())
    # also exercise a COARSE-step confined case to stress the elastic/plastic-kink inner Newton
    dc = drive_axial(mp, np.linspace(0, -0.012, 8), confine="active", sigma3=0.1 * fc)
    res["H1_coarse_converged"] = bool(dc["conv"].all())

    # H2: uniaxial compression strength -> fc
    duc = drive_axial(mp, np.linspace(0, -0.006, 300), confine="free")
    fc_sim = -np.min(duc["sig11"])
    res["H2_uniaxial_fc"] = fc_sim
    res["H2_err"] = abs(fc_sim / fc - 1.0)

    # H3: uniaxial tension strength -> ft
    dut = drive_axial(mp, np.linspace(0, 0.0008, 300), confine="free")
    ft_sim = np.max(dut["sig11"])
    res["H3_uniaxial_ft"] = ft_sim
    res["H3_err"] = abs(ft_sim / ft - 1.0)

    # H4: confined triaxial fcc(sigma3) — CONSISTENCY gate: the driver return map lands on the
    # SAME surface the analytic root-finder uses (both share yield_f/invariants; this is NOT an
    # independent oracle — see the Richart band test for the independent physical check), monotone.
    fcc_sim, fcc_ana = {}, {}
    for p in (0.0, 0.05 * fc, 0.10 * fc, 0.20 * fc):
        dd = drive_axial(mp, np.linspace(0, -0.012, 500), confine="active", sigma3=p)
        fcc_sim[p] = -np.min(dd["sig11"])
        fcc_ana[p] = confined_strength_analytic(mp, p)
    res["H4_fcc_sim"] = fcc_sim
    res["H4_fcc_ana"] = fcc_ana
    res["H4_max_rel_err"] = max(abs(fcc_sim[p] / fcc_ana[p] - 1.0) for p in fcc_sim)
    ps = sorted(fcc_sim)
    res["H4_monotone"] = all(fcc_sim[ps[i]] < fcc_sim[ps[i + 1]] for i in range(len(ps) - 1))

    # H6: APEX / hydrostatic-tension return (exercises the apex branch the drivers never reach)
    xi_apex = SQRT3 * fc / mp["m0"]
    p_apex = xi_apex / SQRT3
    sa, _, fa, _, conv_a = return_map_principal([10.0 * ft, 10.0 * ft, 10.0 * ft], mp)
    res["H6_apex_p"] = float(sa[0])
    res["H6_apex_p_target"] = float(p_apex)
    res["H6_apex_f"] = float(abs(fa))
    res["H6_apex_ok"] = bool(abs(sa[0] - p_apex) < 1.0e-9 * fc and abs(fa) < 1.0e-9 * fc
                             and np.allclose(sa, sa[0]) and conv_a)

    # H5: dilatancy knob — Df<1 reduces lateral plastic dilation vs Df=1 (associated)
    mp_assoc = make_material(E, nu, fc, ft, Df=1.0)
    mp_low = make_material(E, nu, fc, ft, Df=0.3)
    da = drive_axial(mp_assoc, np.linspace(0, -0.006, 300), confine="free")
    dl = drive_axial(mp_low, np.linspace(0, -0.006, 300), confine="free")
    res["H5_lat_plastic_assoc"] = float(da["epl_lat"][-1])
    res["H5_lat_plastic_low"] = float(dl["epl_lat"][-1])
    res["H5_dilatancy_reduced"] = abs(dl["epl_lat"][-1]) < abs(da["epl_lat"][-1])

    ok = (res["H1_max_f_signed"] < 1.0e-7 and res["H1_max_f_on_plastic"] < 1.0e-7
          and res["H1_all_converged"] and res["H1_coarse_converged"]
          and res["H2_err"] < 1.0e-8 and res["H3_err"] < 1.0e-8
          and res["H4_max_rel_err"] < 1.0e-8 and res["H4_monotone"]
          and res["H6_apex_ok"]
          and res["H5_dilatancy_reduced"])
    res["PASS"] = bool(ok)

    if verbose:
        print(f"  E={E} nu={nu} fc={fc} ft={ft}  e={mp['e']:.4f} m0={mp['m0']:.4f}")
        print(f"  H1 return-to-surface (INDEPENDENT f): max f signed={res['H1_max_f_signed']:.3e},"
              f"  max|f| plastic={res['H1_max_f_on_plastic']:.3e},  converged={res['H1_all_converged']}"
              f"/{res['H1_coarse_converged']}(coarse)")
        print(f"  H2 uniaxial fc_sim = {fc_sim:.4f}  (target {fc})  err={res['H2_err']:.2e}")
        print(f"  H3 uniaxial ft_sim = {ft_sim:.4f}  (target {ft})  err={res['H3_err']:.2e}")
        print("  H4 confined fcc(sigma3): driver vs analytic surface crossing —")
        for p in sorted(fcc_sim):
            print(f"       sigma3={p:6.2f} (p/fc={p/fc:.2f}):  sim={fcc_sim[p]:7.3f}"
                  f"  ana={fcc_ana[p]:7.3f}  fcc/fc={fcc_sim[p]/fc:.3f}")
        print(f"       max rel err={res['H4_max_rel_err']:.2e} (consistency)  monotone={res['H4_monotone']}")
        print(f"  H6 apex (hydrostatic tension): p={res['H6_apex_p']:.4f} target={res['H6_apex_p_target']:.4f}"
              f"  |f|={res['H6_apex_f']:.2e}  ok={res['H6_apex_ok']}")
        print(f"  H5 dilatancy (ordering-only): lat plastic Df=1.0 -> {res['H5_lat_plastic_assoc']:+.3e},"
              f"  Df=0.3 -> {res['H5_lat_plastic_low']:+.3e}  reduced={res['H5_dilatancy_reduced']}")
        print(f"  => P1 GATE {'PASS' if ok else 'FAIL'}")
    return res


# ===========================================================================
# P1-hardening — CDPM2 plasticity with hardening (qh1/qh2/kappa_p/ductility).
#
# Semi-implicit (theta frozen) return map with FOUR unknowns (xi, rho, dlam, kappa_p):
#     xi  = xi_tr  - 3K dlam m_v                          (m_v = Df m0/(sqrt3 fc), dilatancy)
#     rho = rho_tr - 2G dlam m_s                          (m_s = 3 rho/fc^2 + m0/(sqrt6 fc), NO Lode r)
#     f_p(xi, rho, theta_tr, kappa_p) = 0                 (Eq.18 with qh1(kp), qh2(kp))
#     kappa_p = kappa_p,n + dlam (||m||/xh(sigV)) (2 cos theta)^2   (Eq.32)
# with ||m|| = sqrt(m_v^2 + m_s^2). Jacobian = NUMERICAL (oracle is a correctness reference; the
# analytic 4x4 tangent is the C++ kernel's job, FD-checked against this). FLOW kept simplified
# (constant-Df dilatancy, not the full mg potential Eq.22-29) — documented; mg = follow-on.
# Reduce-to-P1 (qh0=1, Hp=0 => qh1=qh2=1 => Eq.21) is the safety gate.
# ===========================================================================
def _yf_inv_hard(xi, rho, r, kp, mp):
    """CDPM2 Eq.18 in invariant space with hardening qh1(kp), qh2(kp). _yf_inv == this at kp s.t.
    qh1=qh2=1 (the failure surface Eq.21)."""
    fc, m0 = mp["fc"], mp["m0"]
    q1 = qh1(kp, mp["qh0"], mp["Hp"])
    q2 = qh2(kp, mp["Hp"])
    sigV_fc = xi / (SQRT3 * fc)
    AV = rho / (SQRT6 * fc) + sigV_fc
    RR = rho * r / (SQRT6 * fc) + sigV_fc
    quad = SQRT1_5 * rho / fc
    return ((1.0 - q1) * AV * AV + quad) ** 2 + m0 * q1 * q1 * q2 * RR - (q1 * q1) * (q2 * q2)


# ---------------------------------------------------------------------------
# FULL CDPM2 PLASTIC POTENTIAL (WP concrete3d-flow-potential, plan item B1). Grassl et al. 2013 Eq.22-29 in
# the OOFEM ConcreteDPM2 form (computeDGDInv / computeDDGDDInv), sigV = I1/3:
#   g  = Al^2 + qh1^2 (m0 rho/(sqrt6 fc) + m_g/fc),  Al = (1-qh1) Bl^2 + sqrt(3/2) rho/fc,  Bl = sigV/fc + rho/(sqrt6 fc)
#   m_g = A_g B_g fc exp(R),  R = (sigV - qh2 ft/3)/(B_g fc),  A_g = 3 ft qh2/fc + m0/2,
#   B_g = qh2/3 (1+ft/fc) / (ln A_g + ln(Df+1) - ln(2Df-1) - ln(3 qh2 + m0/2))      (Df = CDPM2 dilation constant)
#   dg/dsigV = 4(1-qh1) Al Bl/fc + qh1^2 A_g e^R/fc ,  dg/drho = Al/(sqrt6 fc) (4(1-qh1) Bl + 6) + m0 qh1^2/(sqrt6 fc)
# The [1-qh1] cap term makes the volumetric flow COMPACTIVE on the closed cap (dg/dsigV < 0 for Bl << 0 while
# qh1 < 1); the legacy v1 flow (m_v = Df m0/(sqrt3 fc), qh1=1-shaped m_s) is always dilatant. Post-peak
# (qh1 = 1) dg/drho reduces EXACTLY to the legacy m_s; only the volumetric part (A_g e^R vs Df m0) differs.
# In the fork's orthonormal (xi, rho) frame: m_v = dg/dxi = (dg/dsigV)/sqrt3, m_s = dg/drho.
# mp["flow_potential"]: 'legacy' (the ORACLE default — every pre-B1 gate/fixture byte-identical) | 'cdpm2' (the
# nDMaterial default since B1).
# ---------------------------------------------------------------------------
def _dqh1(kp, qh0, Hp):
    if kp >= 1.0:
        return 0.0
    return (1.0 - qh0) * (3.0 * kp * kp - 6.0 * kp + 3.0) - Hp * (3.0 * kp * kp - 6.0 * kp + 2.0)


def _dqh2(kp, Hp):
    return 0.0 if kp < 1.0 else Hp


def _flowp(mp):
    return mp.get("flow_potential", "legacy")


def cdpm2_potential(sigV, rho, kp, mp):
    """Value of the CDPM2 plastic potential g (Eq.22) — used only to FD-verify the analytic gradient."""
    fc, ft, m0 = mp["fc"], mp["ft"], mp["m0"]
    Df = max(mp["Df"], 0.5 + 1.0e-6)
    q1, q2 = qh1(kp, mp["qh0"], mp["Hp"]), qh2(kp, mp["Hp"])
    AG = 3.0 * ft * q2 / fc + m0 / 2.0
    BG = q2 / 3.0 * (1.0 + ft / fc) / (np.log(AG) + np.log(Df + 1.0) - np.log(2.0 * Df - 1.0) - np.log(3.0 * q2 + m0 / 2.0))
    mg = AG * BG * fc * np.exp(min((sigV - ft * q2 / 3.0) / (fc * BG), 700.0))
    Bl = sigV / fc + rho / (SQRT6 * fc)
    Al = (1.0 - q1) * Bl * Bl + SQRT1_5 * rho / fc
    return Al * Al + q1 * q1 * (m0 * rho / (SQRT6 * fc) + mg / fc)


def cdpm2_potential_derivs(sigV, rho, kp, mp):
    """Analytic (dg/dsigV, dg/drho) AND their derivatives w.r.t. (sigV, rho, kp) — the Hessian rows the
    hardening-map Jacobian and the consistent tangent need. Returns (gs, gr, [gs_s, gs_r, gs_k], [gr_s, gr_r, gr_k]).
    Df clamped > 0.5 (B_g contains ln(2Df-1))."""
    fc, ft, m0 = mp["fc"], mp["ft"], mp["m0"]
    Df = max(mp["Df"], 0.5 + 1.0e-6)
    q1, q2 = qh1(kp, mp["qh0"], mp["Hp"]), qh2(kp, mp["Hp"])
    dq1, dq2 = _dqh1(kp, mp["qh0"], mp["Hp"]), _dqh2(kp, mp["Hp"])
    a = 1.0 - q1
    c = 1.0 + ft / fc
    AG = 3.0 * ft * q2 / fc + m0 / 2.0
    AG_k = 3.0 * ft * dq2 / fc
    L = np.log(AG) + np.log(Df + 1.0) - np.log(2.0 * Df - 1.0) - np.log(3.0 * q2 + m0 / 2.0)
    L_k = AG_k / AG - 3.0 * dq2 / (3.0 * q2 + m0 / 2.0)
    BG = q2 / 3.0 * c / L
    BG_k = (dq2 / 3.0 * c * L - q2 / 3.0 * c * L_k) / (L * L)
    X = sigV - ft * q2 / 3.0
    R = min(X / (fc * BG), 700.0)             # overflow guard for far-off Newton iterates (never a real state)
    eR = np.exp(R)
    mQ = AG * eR
    R_s = 1.0 / (fc * BG)
    R_k = -(ft * dq2 / 3.0) / (fc * BG) - X * BG_k / (fc * BG * BG)
    mQ_s = mQ * R_s
    mQ_k = AG_k * eR + mQ * R_k
    Bl = sigV / fc + rho / (SQRT6 * fc)
    Bl_s, Bl_r = 1.0 / fc, 1.0 / (SQRT6 * fc)
    Al = a * Bl * Bl + SQRT1_5 * rho / fc
    Al_s = 2.0 * a * Bl * Bl_s
    Al_r = 2.0 * a * Bl * Bl_r + SQRT1_5 / fc
    Al_k = -dq1 * Bl * Bl
    gs = 4.0 * a * Al * Bl / fc + q1 * q1 * mQ / fc
    gr = Al / (SQRT6 * fc) * (4.0 * a * Bl + 6.0) + m0 * q1 * q1 / (SQRT6 * fc)
    gs_s = 4.0 * a * (Al_s * Bl + Al * Bl_s) / fc + q1 * q1 * mQ_s / fc
    gs_r = 4.0 * a * (Al_r * Bl + Al * Bl_r) / fc
    gs_k = (-4.0 * dq1 * Al * Bl + 4.0 * a * Al_k * Bl) / fc + (2.0 * q1 * dq1 * mQ + q1 * q1 * mQ_k) / fc
    gr_s = (Al_s * (4.0 * a * Bl + 6.0) + Al * 4.0 * a * Bl_s) / (SQRT6 * fc)
    gr_r = (Al_r * (4.0 * a * Bl + 6.0) + Al * 4.0 * a * Bl_r) / (SQRT6 * fc)
    gr_k = (Al_k * (4.0 * a * Bl + 6.0) - Al * 4.0 * dq1 * Bl) / (SQRT6 * fc) + 2.0 * m0 * q1 * dq1 / (SQRT6 * fc)
    return gs, gr, [gs_s, gs_r, gs_k], [gr_s, gr_r, gr_k]


def flow_grad(xi, rho, kp, mp):
    """(m_v, m_s) = (dg/dxi, dg/drho) of the ACTIVE plastic potential in the fork's (xi, rho) frame."""
    if _flowp(mp) == "cdpm2":
        gs, gr, _, _ = cdpm2_potential_derivs(xi / SQRT3, rho, kp, mp)
        return gs / SQRT3, gr
    fc, m0 = mp["fc"], mp["m0"]
    return mp["Df"] * m0 / (SQRT3 * fc), 3.0 * rho / (fc * fc) + m0 / (SQRT6 * fc)


def flow_grad_jac(xi, rho, kp, mp):
    """(m_v, m_s, dm_v/d(xi,rho,kp), dm_s/d(xi,rho,kp)) of the active potential (d/dxi = d/dsigV / sqrt3)."""
    if _flowp(mp) == "cdpm2":
        gs, gr, dgs, dgr = cdpm2_potential_derivs(xi / SQRT3, rho, kp, mp)
        return (gs / SQRT3, gr, [dgs[0] / 3.0, dgs[1] / SQRT3, dgs[2] / SQRT3],
                [dgr[0] / SQRT3, dgr[1], dgr[2]])
    fc, m0 = mp["fc"], mp["m0"]
    return (mp["Df"] * m0 / (SQRT3 * fc), 3.0 * rho / (fc * fc) + m0 / (SQRT6 * fc),
            [0.0, 0.0, 0.0], [0.0, 3.0 / (fc * fc), 0.0])



def return_map_hardening(sig_tr, mp, kp_n, tol=1.0e-11, u0=None, out=None):
    """sig_tr = 3 trial principal stresses, kp_n = committed kappa_p.
    Returns (sig_new[3], kp_new, plastic, f_after, converged).
    u0 (optional, the F2 C1 reference): start the plain Newton from u0 = (xi, rho, dlam, kp) instead of the trial and run
    nothing else (no globalized Newton, no vertex): the branch of a neighbouring converged root. out (optional dict):
    receives "u" (the converged unknowns of a regular return) and "vertex". Both default off: byte-identical."""
    fc, m0, Df, K, G = mp["fc"], mp["m0"], mp["Df"], mp["K"], mp["G"]
    sv = np.array([sig_tr[0], sig_tr[1], sig_tr[2], 0.0, 0.0, 0.0])
    xi_tr, rho_tr, th_tr, *_ = invariants(sv)
    r = lode_r(th_tr, mp["e"])
    f_tr = _yf_inv_hard(xi_tr, rho_tr, r, kp_n, mp)
    if f_tr <= max(tol * fc, _hard_tol_f(tol, kp_n, mp["Hp"])):    # WP-312: round-off floor
        return np.array(sig_tr, float), kp_n, False, f_tr, True
    p_tr = xi_tr / SQRT3
    s_tr = np.array(sig_tr, float) - p_tr
    cos2 = (2.0 * np.cos(th_tr)) ** 2
    m_v = Df * m0 / (SQRT3 * fc)

    cdpm2_flow = _flowp(mp) == "cdpm2"

    def resid(u):
        xi, rho, dlam, kp = u
        if cdpm2_flow:                        # B1: full CDPM2 potential (cap-compactive volumetric flow)
            m_v_, m_s = flow_grad(xi, rho, kp, mp)
        else:                                 # legacy v1 flow (byte-identical)
            m_v_ = m_v
            m_s = 3.0 * rho / (fc * fc) + m0 / (SQRT6 * fc)
        mnorm = np.sqrt(m_v_ * m_v_ + m_s * m_s)
        xh = ductility_xh(xi / SQRT3, fc, mp["Ah"], mp["Bh"], mp["Ch"], mp["Dh"])
        return np.array([
            xi - xi_tr + 3.0 * K * dlam * m_v_,
            rho - rho_tr + 2.0 * G * dlam * m_s,
            _yf_inv_hard(xi, rho, r, kp, mp),
            kp - kp_n - dlam * mnorm / xh * cos2,
        ])

    def _newton(clamp_rho, start=None):
        # clamp_rho=False: the ORIGINAL scheme — an iterate crossing the hydrostatic axis (rho<0) aborts
        # (apex=True -> vertex candidate). clamp_rho=True: the RETRY used only after a rejected vertex (the
        # trial is OUTSIDE the cone of normals, so a regular rho>0 solution exists and the abort was a
        # Newton overshoot): rho is clamped to >=0 and the iteration continues (OOFEM's max(rho,0)).
        u = np.array([xi_tr, rho_tr, 0.0, kp_n]) if start is None else np.array(start, float)
        for _ in range(100):
            R = resid(u)
            if (abs(R[0]) < tol * fc and abs(R[1]) < tol * fc                     # WP-312: R3/R4 round-off floors
                    and abs(R[2]) < _hard_tol_f(tol, u[3], mp["Hp"]) and abs(R[3]) < _hard_tol_k(tol, u[3])):
                return u, True, False
            J = np.zeros((4, 4))
            for j in range(4):
                du = 1.0e-8 * (abs(u[j]) + 1.0e-6)
                up = u.copy()
                up[j] += du
                J[:, j] = (resid(up) - R) / du
            try:
                u = u + np.linalg.solve(J, -R)
            except np.linalg.LinAlgError:    # singular (retry iterate pinned at rho=0): not converged
                if not clamp_rho:
                    raise                    # the original scheme never hit this (kept byte-identical)
                return u, False, False
            if u[1] < 0.0:                   # deviatoric return overshoots the hydrostatic axis
                if not clamp_rho:
                    return u, False, True
                u[1] = 0.0
        return u, False, False

    def _newton_glob():
        # B1 GLOBALIZED Newton (cdpm2 flow only): OOFEM's projections (rho >= 0, dlam >= 0, kp >= kp_n) + a
        # backtracking line search on the scaled residual. The plain Newton fails SPORADICALLY on far trials
        # (the iterate crosses the kp = 1 kink / goes kp < 0), which made the sub-incremented fallback kick in
        # at isolated strains => a DISCONTINUOUS stress(strain) map with spurious roots for the element Newton
        # (OOFEM con2dpm2 at one sub-step: C++ -3.22 vs -2.55). A trial whose solution is the VERTEX cannot
        # satisfy R2 with rho pinned at 0 => it stops early (rho stuck at 0) and returns apex=True.
        #
        # WP concrete3d-hang-diagnosis review, defect 2 (MAJOR), option A: the ORIGINAL scheme projected
        # (rho, dlam, kp) onto their admissible ranges on EVERY line-search trial iterate, not just the
        # accepted one. In a TENSION-dominated trial at kappa_p < 1 (m0*RR > 1, the hardening system is
        # locally INDEFINITE there -- df/dkappa_p > 0), that per-iterate projection repeatedly pins the
        # iterate back onto the same clamped face: the line search bottoms out at a=1/64 almost every
        # step, and the loop burns its full 100-iteration budget (~800 residual evaluations) before
        # falling through to the plain Newton anyway -- which measured orders of magnitude faster on the
        # same trial. Clamping every iterate also makes the scheme's OWN internal trajectory
        # path-dependent in a way the unclamped Newton is not, part of why the direct and sub-incremented
        # returns can land on visibly different states near first cracking.
        #
        # Fix: clamp ONLY at acceptance. The line search still evaluates the residual at the raw
        # (unprojected) `un` to decide whether to keep halving `a`; the projection that used to feed BACK
        # into `u` (and so into the next Jacobian and the "stuck" apex heuristic) is gone. The physically-
        # required projection (rho>=0, dlam>=0, kp>=kp_n) is enforced exactly once, on the FINAL returned
        # iterate -- the caller already runs u through the ADMISSIBILITY gate (dlam>=-1e-12,
        # kp>=kp_n-1e-12, on-surface f_after) before accepting "converged", so a root this raw Newton
        # finds outside the admissible cone is rejected there and falls through to the plain scheme /
        # vertex return, exactly as for any other non-convergence.
        sc = np.array([1.0 / fc, 1.0 / fc, 1.0, 1.0])
        u = np.array([xi_tr, rho_tr, 0.0, kp_n])
        Rr = resid(u)
        stuck = 0
        for _ in range(100):
            if (abs(Rr[0]) < tol * fc and abs(Rr[1]) < tol * fc                    # WP-312: R3/R4 round-off floors
                    and abs(Rr[2]) < _hard_tol_f(tol, u[3], mp["Hp"]) and abs(Rr[3]) < _hard_tol_k(tol, u[3])):
                break
            J = np.zeros((4, 4))
            for j in range(4):
                du = 1.0e-8 * (abs(u[j]) + 1.0e-6)
                up = u.copy()
                up[j] += du
                J[:, j] = (resid(up) - Rr) / du
            try:
                step = np.linalg.solve(J, -Rr)
            except np.linalg.LinAlgError:
                return u, False, False
            if not np.all(np.isfinite(step)):
                return u, False, False
            n0 = float(np.linalg.norm(Rr * sc))
            a = 1.0
            while True:
                un = u + a * step            # UNPROJECTED -- no per-iterate clamp (option A)
                Rn = resid(un)
                if (np.all(np.isfinite(Rn)) and float(np.linalg.norm(Rn * sc)) < (1.0 - 1.0e-4 * a) * n0) or a < 1.0 / 64.0:
                    break
                a *= 0.5
            u, Rr = un, Rn
            stuck = stuck + 1 if u[1] <= 0.0 else 0
            if stuck >= 3:
                u[1] = max(u[1], 0.0); u[2] = max(u[2], 0.0); u[3] = max(u[3], kp_n)
                return u, False, True
        else:
            return u, False, False
        # Converged (residual small at the raw iterate). ADMISSIBILITY is decided on the UNPROJECTED root (review #877 minor 1:
        # the caller's gate used to see the already-projected dlam / kappa_p, which are admissible by construction, so a root
        # with dlam < 0 or kappa_p < kappa_n was silently accepted as its clamp): a root outside the cone is a non-convergence
        # and falls through to the plain scheme / vertex return. Only an admissible root is then projected once, here --
        # downstream sign conventions (rho used as a norm, kp used in qh1Of/qh2Of ranges) assume the physical ranges.
        admissible_root = (u[2] >= -1.0e-12) and (u[3] >= kp_n - 1.0e-12)
        u[1] = max(u[1], 0.0); u[2] = max(u[2], 0.0); u[3] = max(u[3], kp_n)
        return u, bool(admissible_root), False

    if u0 is not None:                        # the warm-started branch (see the docstring): plain Newton only
        u, converged, apex = _newton(False, u0)
        xi, rho, dlam, kp = u
        if converged and not apex:
            p_new = xi / SQRT3
            sig_new = s_tr * (rho / rho_tr if rho_tr > 0.0 else 0.0) + p_new
            f_indep = yield_f(np.array([sig_new[0], sig_new[1], sig_new[2], 0.0, 0.0, 0.0]),
                              fc, mp["ft"], mp["e"], qh1(kp, mp["qh0"], mp["Hp"]), qh2(kp, mp["Hp"]))
            if np.isfinite(f_indep) and abs(f_indep) < _hard_tol_f(F_TOL_HONEST, kp, mp["Hp"]) and dlam >= -1.0e-12 and kp >= kp_n - 1.0e-12:
                if out is not None:
                    out["u"], out["vertex"] = np.array(u, float), False
                return sig_new, kp, True, f_indep, True
        return np.array(sig_tr, float), kp_n, True, f_tr, False
    if cdpm2_flow and xi_tr > 0.0:
        # TENSION-dominated trial (sigma_V_trial > 0): plain Newton FIRST (#877 follow-up, defect 2 cost). Measured
        # on the first-crack step (virgin sigma_xx = 2 MPa, kappa_p < 1): the globalized Newton burns 660-900
        # residual evaluations failing (its line search bottoms out where the hardening system is locally
        # indefinite, m0*RR > 1) and the plain Newton then converges in ~25 iterations to the SAME state, so
        # the plain scheme goes first here and newtonGlob (option A) is the rescue. If the plain scheme aborted on
        # an axis overshoot (apex) and the rescue does not converge either, keep the apex verdict so the vertex
        # test below still runs, exactly as when the plain scheme ran second.
        u, converged, apex = _newton(False)
        if not converged:
            plain_apex = apex
            u, converged, apex = _newton_glob()
            if not converged and not apex:
                apex = plain_apex
    elif cdpm2_flow:                          # compressive / mixed: globalized first; plain scheme (+ vertex + clamped retry) as fallback
        u, converged, apex = _newton_glob()
        if not converged and not apex:
            u, converged, apex = _newton(False)
    else:
        # LEGACY flow (WP concrete3d-hang-diagnosis review #877 follow-up): the direct plain Newton runs FIRST
        # exactly as before (every converging case, hence every pinned fixture, is byte-identical); only on
        # a non-convergent, non-apex outcome does the globalized (unprojected-line-search, option A) Newton
        # get its turn as a rescue before the honest failure. Measured on the legacy plain Newton alone:
        # 10-13 % of ordinary tension-dominated first-cracking increments (expansive lateral strain, the
        # kind an FE Newton iterate produces) failed the return map and silently fell to the elastic trial.
        u, converged, apex = _newton(False)
        if not converged and not apex:
            u, converged, apex = _newton_glob()
    xi, rho, dlam, kp = u
    if not apex:
        p_new = xi / SQRT3
        dev_scale = rho / rho_tr if rho_tr > 0.0 else 0.0
        sig_new = s_tr * dev_scale + p_new
        # HONEST convergence: recompute f INDEPENDENTLY at the returned stress with its OWN (updated)
        # Lode angle — the frozen-theta residual R[2] can read ~0 while the point is off-surface near
        # the apex (the frozen theta != the returned stress's true theta). Never report converged for
        # an off-surface point.
        f_indep = yield_f(np.array([sig_new[0], sig_new[1], sig_new[2], 0.0, 0.0, 0.0]),
                          fc, mp["ft"], mp["e"], qh1(kp, mp["qh0"], mp["Hp"]), qh2(kp, mp["Hp"]))
        # ADMISSIBILITY (PR #249 adversarial-review fix, mirrored in the C++ kernel): a valid plastic
        # return needs dlam>=0 AND a non-decreasing hardening variable kp>=kp_n.
        admissible = bool(np.isfinite(f_indep) and dlam >= -1.0e-12 and kp >= kp_n - 1.0e-12)
        if converged and abs(f_indep) < _hard_tol_f(F_TOL_HONEST, kp, mp["Hp"]) and admissible:
            if out is not None:
                out["u"], out["vertex"] = np.array(u, float), False
            return sig_new, kp, True, f_indep, True
    # VERTEX RETURN (WP concrete3d-oracle-diagnosis, 2026-09). Reached when the regular (radial) return
    # overshot the hydrostatic axis (rho<0), did not converge, or landed inadmissible. The OLD branch here
    # projected EVERY such trial onto the hydrostatic-TENSION vertex with the kp of the ABORTED Newton
    # iterate: (i) a deep-compression trial was sign-flipped to tension (then rejected by the PR #249
    # gate => elastic fallback: OOFEM con2dpm3 hydrostatic compression stayed ELASTIC), and (ii) the
    # tension-vertex kp was an arbitrary iterate value => the hydrostatic-tension response was step-size
    # dependent and did not converge under refinement (con2dpm4). return_map_vertex solves
    # f(sigV, rho=0; kp(sigV)) = 0 on the hydrostatic axis with kp CONSISTENT with the vertex plastic
    # strain, on the TENSION vertex (sigV_tr>0) or — while the [1-qh1] cap closes the surface (kp_n<1) —
    # the COMPRESSION vertex (sigV_tr<0), accepted only if the trial lies in the cone of plastic-potential
    # normals at the vertex. Otherwise: SAFE honest failure (elastic predictor, converged=False => the
    # caller step-cuts) — the PR #249 contract is unchanged.
    vx = return_map_vertex(xi_tr / SQRT3, rho_tr, mp, kp_n)
    if vx is not None:
        sV, kpv, _dl = vx
        sig_new = np.array([sV, sV, sV])
        f_indep = yield_f(np.array([sV, sV, sV, 0.0, 0.0, 0.0]),
                          fc, mp["ft"], mp["e"], qh1(kpv, mp["qh0"], mp["Hp"]), qh2(kpv, mp["Hp"]))
        if np.isfinite(f_indep) and abs(f_indep) < _hard_tol_f(F_TOL_HONEST, kpv, mp["Hp"]) and kpv >= kp_n - 1.0e-12:
            if out is not None:
                out["vertex"] = True
            return sig_new, kpv, True, f_indep, True
    if apex:                                  # regular RETRY with rho clamped at 0 (vertex rejected)
        u, converged, _ = _newton(True)
        xi, rho, dlam, kp = u
        if converged and rho > 0.0:
            p_new = xi / SQRT3
            dev_scale = rho / rho_tr if rho_tr > 0.0 else 0.0
            sig_new = s_tr * dev_scale + p_new
            f_indep = yield_f(np.array([sig_new[0], sig_new[1], sig_new[2], 0.0, 0.0, 0.0]),
                              fc, mp["ft"], mp["e"], qh1(kp, mp["qh0"], mp["Hp"]), qh2(kp, mp["Hp"]))
            admissible = bool(np.isfinite(f_indep) and dlam >= -1.0e-12 and kp >= kp_n - 1.0e-12)
            if abs(f_indep) < _hard_tol_f(F_TOL_HONEST, kp, mp["Hp"]) and admissible:
                if out is not None:
                    out["u"], out["vertex"] = np.array(u, float), False
                return sig_new, kp, True, f_indep, True
    f_tr_now = _yf_inv_hard(xi_tr, rho_tr, r, kp_n, mp)
    return np.array(sig_tr, float), kp_n, True, f_tr_now, False


def _vertex_kappa(kp_n, sigV_tr, rho_tr, sigV, mp):
    """Hardening variable consistent with a VERTEX return from (sigV_tr, rho_tr) to (sigV, rho=0):
    kp = kp_n + ||d eps_p|| (2 cos theta)^2 / xh(sigV)  (Grassl 2013 Eq.32 with the plastic strain of the
    vertex projection). ||d eps_p|| is the tensor FROBENIUS norm — volumetric (sigV_tr-sigV)/(sqrt3 K) and
    deviatoric rho_tr/(2G) — the same norm the regular map's R4 uses (||m|| in the orthonormal (xi,rho)
    frame). theta is undefined on the axis: theta = pi/3 => (2cos)^2 = 1 (OOFEM computeTempKappa's choice).
    NB OOFEM ConcreteDPM2::computeTempKappa uses sqrt(1/9 (dsig/K)^2 + (rho/2G)^2), i.e. its volumetric part
    is 1/sqrt3 of the Frobenius norm (and of its OWN regular-return norm, computeDKappaDDeltaLambda). We keep
    the self-consistent Frobenius norm; this is the one deliberate difference to OOFEM on the axis."""
    K, G = mp["K"], mp["G"]
    eq = np.sqrt((sigV_tr - sigV) ** 2 / (3.0 * K * K) + (rho_tr / (2.0 * G)) ** 2)
    xh = ductility_xh(sigV, mp["fc"], mp["Ah"], mp["Bh"], mp["Ch"], mp["Dh"])
    return kp_n + eq / xh


def cdpm2_vertex_potential_grad(sigV, kp, mp):
    """(dg/dsigV, dg/drho) of the FULL CDPM2 plastic potential (Grassl 2013 Eq.22-29: the [1-qh1] cap +
    the dilatancy function m_g(sigV) with A_g, B_g from Df) at rho=0 — OOFEM ConcreteDPM2::computeDGDInv at
    rho=0. Used ONLY to delimit the compressive-vertex region (the cone-of-normals test in
    return_map_vertex): the regular map still uses the simplified v1 flow (m_v = Df m0/(sqrt3 fc), no cap —
    handoff §3a/§6-5), which has NO compressive cone at all (its volumetric flow is always dilatant), so the
    compressive vertex can only be delimited with the potential that actually closes. Df is clamped to
    >0.5 (B_g contains log(2Df-1))."""
    fc, ft, m0 = mp["fc"], mp["ft"], mp["m0"]
    Df = max(mp["Df"], 0.5 + 1.0e-6)
    q1, q2 = qh1(kp, mp["qh0"], mp["Hp"]), qh2(kp, mp["Hp"])
    AG = 3.0 * ft * q2 / fc + m0 / 2.0
    BG = q2 / 3.0 * (1.0 + ft / fc) / (np.log(AG) + np.log(Df + 1.0) - np.log(2.0 * Df - 1.0)
                                       - np.log(3.0 * q2 + m0 / 2.0))
    mQ = AG * np.exp((sigV - ft * q2 / 3.0) / (fc * BG))
    Bl = sigV / fc
    Al = (1.0 - q1) * Bl * Bl
    dgs = 4.0 * (1.0 - q1) / fc * Al * Bl + q1 * q1 * mQ / fc
    dgr = Al / (SQRT6 * fc) * (4.0 * (1.0 - q1) * Bl + 6.0) + m0 * q1 * q1 / (SQRT6 * fc)
    return dgs, dgr


def return_map_vertex(sigV_tr, rho_tr, mp, kp_n):
    """Dedicated hydrostatic VERTEX return (tension apex, or the compressive cap vertex while qh1<1).
    Solves F(sigV) = f_p(sigV, rho=0; kp(sigV)) = 0 by bisection between sigV_tr and 0, kp(sigV) from
    _vertex_kappa (so kp is CONSISTENT with the projection — not the aborted regular-Newton iterate), then
    checks the trial lies in the cone of plastic-potential normals at the vertex:
        dlam = (sigV_tr - sigV)/(K dg/dsigV) >= 0   and   rho_tr <= 2G dlam dg/drho
    (tension: the fork's own flow m_v=Df m0/(sqrt3 fc), m_s(0)=m0/(sqrt6 fc); compression: the CDPM2
    potential, see cdpm2_vertex_potential_grad). f_p is evaluated ON the axis, where the Lode function
    multiplies rho=0 — the yield function is regular there (no theta singularity). Returns
    (sigV, kp, dlam) or None (not a vertex state)."""
    fc, K, G = mp["fc"], mp["K"], mp["G"]
    if sigV_tr > 0.0:
        tension = True
    elif sigV_tr < 0.0 and kp_n < 1.0:
        tension = False
    else:
        return None
    F = lambda s: _yf_inv_hard(SQRT3 * s, 0.0, 1.0, _vertex_kappa(kp_n, sigV_tr, rho_tr, s, mp), mp)
    if not (F(sigV_tr) > 0.0 and F(0.0) < 0.0):
        return None
    a, b = (0.0, sigV_tr) if tension else (sigV_tr, 0.0)     # a < b
    Fa = F(a)
    for _ in range(200):
        mid = 0.5 * (a + b)
        if mid <= a or mid >= b:
            break
        Fm = F(mid)
        if Fm == 0.0:
            a = b = mid
            break
        if (Fm > 0.0) == (Fa > 0.0):
            a, Fa = mid, Fm
        else:
            b = mid
    s = 0.5 * (a + b)
    kp = _vertex_kappa(kp_n, sigV_tr, rho_tr, s, mp)
    if tension and _flowp(mp) == "cdpm2":     # B1: the SAME potential as the regular map
        dgs, dgr, _, _ = cdpm2_potential_derivs(s, 0.0, kp, mp)
    elif tension:
        dgs, dgr = mp["Df"] * mp["m0"] / fc, mp["m0"] / (SQRT6 * fc)
    else:
        dgs, dgr = cdpm2_vertex_potential_grad(s, kp, mp)
    if dgs == 0.0:
        return None
    dlam = (sigV_tr - s) / (K * dgs)
    if not (dlam >= 0.0) or rho_tr > 2.0 * G * dlam * dgr * (1.0 + 1.0e-10) + 1.0e-14 * fc:
        return None
    return s, kp, dlam


def drive_hardening(mp, eps11_path, confine="free", sigma3=0.0):
    """Hardening counterpart of drive_axial (tracks kappa_p). Principal-stress, lateral mixed control."""
    eps = np.zeros(3)
    sig = np.zeros(3)
    el = 0.0
    kp = 0.0
    out = {k: [] for k in ("eps11", "sig11", "kp", "plastic", "conv")}
    for e11 in eps11_path:
        inner_conv = False
        for _ in range(80):
            deps = np.array([e11 - eps[0], el - eps[1], el - eps[2]])
            snew, _, _, _, _ = return_map_hardening(_elastic_pred(sig, deps, mp), mp, kp)
            res = lateral_residual(0.5 * (snew[1] + snew[2]), el, confine, p=sigma3)
            if abs(res) < 1.0e-10 * (mp["fc"] + 1.0):
                inner_conv = True
                break
            d = 1.0e-8 * (abs(el) + 1.0e-6)
            deps2 = np.array([e11 - eps[0], (el + d) - eps[1], (el + d) - eps[2]])
            snew2, _, _, _, _ = return_map_hardening(_elastic_pred(sig, deps2, mp), mp, kp)
            res2 = lateral_residual(0.5 * (snew2[1] + snew2[2]), el + d, confine, p=sigma3)
            Jd = (res2 - res) / d
            if abs(Jd) < 1.0e-12:
                Jd = 1.0e-12 if Jd >= 0.0 else -1.0e-12
            el -= res / Jd
        deps = np.array([e11 - eps[0], el - eps[1], el - eps[2]])
        snew, kp_new, plastic, _, map_conv = return_map_hardening(_elastic_pred(sig, deps, mp), mp, kp)
        sig, kp = snew, kp_new
        eps = np.array([e11, el, el])
        for k, v in (("eps11", e11), ("sig11", sig[0]), ("kp", kp),
                     ("plastic", plastic), ("conv", bool(inner_conv and map_conv))):
            out[k].append(v)
    return {k: np.array(v) for k, v in out.items()}


def drive_triaxial_strain(mp, eps_end, nsteps):
    """Fully strain-controlled OFF-MERIDIAN hardening path (3 DISTINCT principal strains, no lateral
    solve) — the axisymmetric drive_hardening cannot generate off-meridian (theta != 60deg) states.
    Returns (max independent-f drift over the path, final kappa_p, max |theta-theta_frozen| proxy)."""
    eps = np.zeros(3)
    sig = np.zeros(3)
    kp = 0.0
    max_f = 0.0
    for i in range(1, nsteps + 1):
        et = np.array(eps_end, float) * (i / nsteps)
        sig, kp, _, f_indep, _ = return_map_hardening(_elastic_pred(sig, et - eps, mp), mp, kp)
        eps = et
        max_f = max(max_f, abs(f_indep))          # f_indep is the INDEPENDENT-theta drift (post-M1)
    return max_f, kp


def run_hardening_gate(E=30000.0, nu=0.2, fc=30.0, ft=3.0, verbose=True):
    res = {}
    # U1: hardening building-block unit identities (Eqs.30-36)
    q1_0 = qh1(0.0, 0.3, 0.5)
    q1_1 = qh1(1.0, 0.3, 0.5)
    ks = np.linspace(0.0, 1.0, 60)
    q1_mono = all(qh1(ks[i], 0.3, 0.5) <= qh1(ks[i + 1], 0.3, 0.5) + 1e-12 for i in range(len(ks) - 1))
    xh_comp = ductility_xh(-fc, fc, 0.08, 0.003, 2.0, 1.0e-6)        # compression (Rh>0)
    xh_tens = ductility_xh(+0.2 * fc, fc, 0.08, 0.003, 2.0, 1.0e-6)  # tension (Rh<0)
    res["U1_ok"] = bool(abs(q1_0 - 0.3) < 1e-14 and abs(q1_1 - 1.0) < 1e-14 and q1_mono
                        and qh2(0.5, 0.5) == 1.0 and qh2(1.5, 0.5) > 1.0 and xh_comp > xh_tens)

    # HA: reduce-to-P1 — qh0=1, Hp=0 => qh1=qh2=1 => hardening map == perfect-plastic map.
    # (compression/deviatoric states only; hydrostatic-tension apex+hardening is deferred to P2.)
    mp_rigid = make_material(E, nu, fc, ft, qh0=1.0, Hp=0.0)
    maxd = 0.0
    for st in ([-40, -3, -3], [-50, 0, 0], [-30, -10, -8], [-35, -5, -2], [3.5, 0, 0]):
        sh, _, _, _, _ = return_map_hardening(st, mp_rigid, 0.0)
        sp, _, _, _, _ = return_map_principal(st, mp_rigid)
        maxd = max(maxd, float(np.max(np.abs(sh - sp))))
    res["HA_reduce_to_P1"] = maxd

    # NB: effective-stress plasticity is MONOTONIC hardening (no peak — the peak/softening comes
    # from DAMAGE, P2). The failure surface is reached EXACTLY at kappa_p=1, where uniaxial
    # compression sits at sig11 = -fc. Gate on that, not on a (nonexistent) plasticity peak.
    mp = make_material(E, nu, fc, ft)
    d0 = drive_hardening(mp, np.linspace(0, -0.006, 800), confine="free")
    pl = d0["plastic"].astype(bool)
    first_yield = -d0["sig11"][pl][0] if pl.any() else 0.0
    # HB: sig11 at the step where kappa_p first crosses 1  ==  fc (failure surface reached)
    ik = int(np.argmax(d0["kp"] >= 1.0)) if (d0["kp"] >= 1.0).any() else -1
    sig_at_kp1 = -d0["sig11"][ik] if ik >= 0 else np.nan
    res["HB_sig_at_kp1"] = float(sig_at_kp1)
    res["HB_err"] = abs(sig_at_kp1 / fc - 1.0) if ik >= 0 else 1.0
    res["HB_all_conv"] = bool(d0["conv"].all())
    # HC: pre-peak nonlinearity — first yield near qh0*fc (<< fc), monotone-rising hardening to fc
    res["HC_first_yield_over_fc"] = first_yield / fc
    mono = all(-d0["sig11"][i] <= -d0["sig11"][i + 1] + 1e-9 for i in range(np.argmax(d0["kp"] >= 1.0)))
    res["HC_nonlinear"] = bool(first_yield < 0.6 * fc and mono and ik >= 0)

    # HD: confinement ductility — axial strain at kappa_p=1 grows with sigma3 (Eq.32-34 ductility)
    eps_at_kp1 = {}
    for p in (0.0, 0.10 * fc):
        dd = drive_hardening(mp, np.linspace(0, -0.02, 1000), confine="active", sigma3=p)
        j = int(np.argmax(dd["kp"] >= 1.0)) if (dd["kp"] >= 1.0).any() else -1
        eps_at_kp1[p] = abs(dd["eps11"][j]) if j >= 0 else np.nan
    res["HD_eps_at_kp1"] = eps_at_kp1
    res["HD_confinement_more_ductile"] = bool(eps_at_kp1[0.10 * fc] > eps_at_kp1[0.0])

    # HE (DIAGNOSTIC, not a pass gate): off-meridian hardening drift. The axisymmetric HB/HC/HD are
    # stuck on the compressive meridian (theta=60, frozen=true, no drift). A 3-distinct-principal
    # strain path exposes a KNOWN LIMITATION: near FIRST YIELD off-meridian (kappa_p~0, the surface
    # is small + qh1 ramps steeply) the semi-implicit return leaves an off-surface drift that the
    # honest independent-f flag (M1) correctly reports as converged=False. The build PR must address
    # it (sub-stepping near first yield / off-meridian, and the apex sub-algorithm). Recorded so the
    # handoff states it honestly; NOT gated because the fix is build-PR scope.
    eps_end = [-3.0e-3, 8.0e-4, 1.0e-4]
    res["HE_drift_offmeridian"] = drive_triaxial_strain(mp, eps_end, 256)[0]

    ok = (res["U1_ok"] and res["HA_reduce_to_P1"] < 1.0e-8
          and res["HB_err"] < 0.02 and res["HB_all_conv"]
          and res["HC_nonlinear"] and res["HD_confinement_more_ductile"])
    res["PASS"] = bool(ok)
    if verbose:
        print(f"  E={E} nu={nu} fc={fc} ft={ft}  qh0={mp['qh0']} Hp={mp['Hp']}")
        print(f"  U1 hardening unit identities (qh1/qh2/ductility) ok={res['U1_ok']}")
        print(f"  HA reduce-to-P1 (qh0=1,Hp=0): max|sig_hard-sig_pp|={res['HA_reduce_to_P1']:.2e}")
        print(f"  HB sig11 at kappa_p=1 = {res['HB_sig_at_kp1']:.4f} (target fc={fc}) err={res['HB_err']:.2e}"
              f"  conv={res['HB_all_conv']}")
        print(f"  HC pre-peak: first yield/fc={res['HC_first_yield_over_fc']:.3f} (~qh0), monotone hardening"
              f"  ok={res['HC_nonlinear']}")
        print(f"  HE off-meridian drift (DIAGNOSTIC, known limitation, not gated) = "
              f"{res['HE_drift_offmeridian']:.2e}  (honest-f flags these converged=False; build-PR fix)")
        print(f"  HD confinement ductility: eps(kp=1) unconf={eps_at_kp1[0.0]:.5f}"
              f"  conf(0.1fc)={eps_at_kp1[0.10*fc]:.5f}  more_ductile={res['HD_confinement_more_ductile']}")
        print(f"  => HARDENING GATE {'PASS' if ok else 'FAIL'}")
    return res


# ===========================================================================
# P1-tangent — general-tensor return map (spectral recompose) + CONSISTENT (algorithmic) tangent.
#
# The principal-stress return maps above are lifted to full 6-tensor strain control via the
# spectral split: eigendecompose the trial stress, return the principal stresses (radial
# deviatoric return preserves eigenvectors), recompose with the trial eigenvectors. The consistent
# tangent dsigma/depsilon is NUMERICAL here (the algorithmic tangent of the discrete map — the
# oracle reference). The C++ kernel's ANALYTIC tangent is FD-checked against this in the build PR.
# Tensor (NOT engineering) shear convention throughout: voigt {00,11,22,01,12,02}, off-diag = eps_ij.
# ===========================================================================
def voigt_to_mat(v):
    return np.array([[v[0], v[3], v[5]], [v[3], v[1], v[4]], [v[5], v[4], v[2]]], float)


def mat_to_voigt(M):
    return np.array([M[0, 0], M[1, 1], M[2, 2], M[0, 1], M[1, 2], M[0, 2]], float)


def elastic_C(mp):
    lam = mp["K"] - 2.0 * mp["G"] / 3.0
    G = mp["G"]
    C = np.zeros((6, 6))
    for i in range(3):
        for j in range(3):
            C[i, j] = lam
        C[i, i] += 2.0 * G
    for i in range(3, 6):
        C[i, i] = 2.0 * G                      # tensor: dsig_ij = 2G deps_ij
    return C


def elastic_pred_tensor(sig_n, deps, mp):
    lam = mp["K"] - 2.0 * mp["G"] / 3.0
    G = mp["G"]
    tr = deps[0] + deps[1] + deps[2]
    s = np.array(sig_n, float).copy()
    for i in range(3):
        s[i] += lam * tr + 2.0 * G * deps[i]
    for i in range(3, 6):
        s[i] += 2.0 * G * deps[i]
    return s


def return_map_tensor(sig_n, deps, mp, kp_n, hardening=True):
    """6-tensor return: elastic predict -> eigendecompose -> principal return -> recompose.
    Returns (sig_new[6], kp_new, plastic, converged).

    SUB-INCREMENTATION (B1; mp["max_subincr"] > 0, hardening map only): if the direct return fails, the
    strain increment is halved (OOFEM ConcreteDPM2::performPlasticityReturn) and the sub-increments are
    integrated in sequence from the committed state, doubling back up (to at most 2x the size that just
    succeeded) after each success, down to a floor of 2^-max_subincr of the increment. max_subincr = 0
    (the oracle default) => the direct return only, byte-identical to the pre-B1 map. The damage update
    downstream sees only the final effective state.

    ATTEMPT BUDGET (WP concrete3d-hang-diagnosis): a Gauss point that only ever succeeds near the floor
    alternates fail/succeed and can legally spend up to ~2 * 2^max_subincr return maps (of up to 100
    Newton iterations each -- see return_map_hardening) reaching done=1.0. At max_subincr=10 (the CDPM2
    wrapper default, LadrunoConcrete3D.cpp -- ensureGcTable's Params) that is ~2048 attempts per material
    point per Newton iteration; over a full mesh x algorithm iterations that is the multi-hour hang
    (C3/B1 vecchio_shim, sheikh_uzumeri confined column) diagnosed 2026-09-27 -- nothing ever failed, so
    the analysis never cut the step and nothing was logged. max_sub_attempts caps the TOTAL number of
    _return_map_tensor_1 calls (successes + failures) in this loop; once exhausted, return the honest
    failure (the direct-return fallback) so the caller's status != 0 cuts the step, exactly like any
    other non-convergence. Default 64 keeps the worst case at 64 * 100 Newton iterations -- bounded and
    fast -- instead of up to 2048 * 100.

    SUB-INCREMENTATION MODE (WP concrete3d-hang-diagnosis #877 follow-up): with max_subincr > 0 the DEFAULT is
    the DETERMINISTIC path (mp["subincr_mode"] = "det", see _return_map_tensor_det): the piece count is a
    function of the trial overshoot only, so one (state, increment) always takes the same path -- measured on
    the study's 562 random plastic-trial states the "direct, then halving on failure" path below is
    discontinuous under a 1e-11 strain perturbation in 12.8 % of states (worst jump ratio 1e8) because the
    direct and the sub-incremented returns land on different roots. mp["subincr_mode"] = "adaptive" keeps
    the path described above (opt-in, so old numbers stay reproducible)."""
    nmax = int(mp.get("max_subincr", 0))
    if nmax > 0 and hardening and mp.get("subincr_mode", "det") != "adaptive":
        return _return_map_tensor_det(sig_n, deps, mp, kp_n)
    return _return_map_tensor_adaptive(sig_n, deps, mp, kp_n, hardening)


def _return_map_tensor_adaptive(sig_n, deps, mp, kp_n, hardening=True):
    """ADAPTIVE sub-incrementation (subincr_mode = "adaptive", and the deterministic mode's last resort): the
    direct return first; on failure halving/doubling down to 2^-max_subincr, bounded by max_sub_attempts."""
    nmax = int(mp.get("max_subincr", 0))
    out = _return_map_tensor_1(sig_n, deps, mp, kp_n, hardening)
    if out[3] or nmax <= 0 or not hardening:
        return out
    max_attempts = int(mp.get("max_sub_attempts", 64))
    s = np.array(sig_n, float).copy()
    k = kp_n
    done, frac, floor = 0.0, 0.5, 0.5 ** nmax
    deps = np.asarray(deps, float)
    attempts = 0
    while done < 1.0:
        if attempts >= max_attempts:
            return out                         # honest failure: budget exhausted, keep the elastic fallback
        attempts += 1
        f = min(frac, 1.0 - done)
        sn, kn, _pl, cv = _return_map_tensor_1(s, deps * f, mp, k, True)
        if cv:
            s, k, done = sn, kn, done + f
            frac = min(2.0 * f, 1.0)           # at most 2x the size that just succeeded, not the stale frac
        else:
            frac *= 0.5
            if frac < floor:
                return out                     # honest failure: the direct-return fallback (elastic predictor)
    return s, k, True, True


def _trial_overshoot(sig_n, deps, mp, kp_n):
    """Dimensionless yield-function value f_tr of the elastic trial (the same f_tr return_map_hardening tests)."""
    sig_tr = elastic_pred_tensor(sig_n, deps, mp)
    w, _V = np.linalg.eigh(voigt_to_mat(sig_tr))
    xi, rho, th = invariants(np.array([w[0], w[1], w[2], 0.0, 0.0, 0.0]))[:3]
    return _yf_inv_hard(xi, rho, lode_r(th, mp["e"]), kp_n, mp)


def det_pieces(sig_n, deps, mp, kp_n):
    """The deterministic piece count n = clamp(ceil(f_tr / c), 1, nmax_pieces), c = mp["subincr_c"] (0.3), nmax_pieces =
    mp["subincr_max_pieces"] (64). mp["subincr_force_n"] > 0 pins n (the finite-difference reference of the algorithmic
    tangent must use the CENTRAL evaluation's n on both legs, or a leg can straddle an n boundary)."""
    force = int(mp.get("subincr_force_n", 0))
    if force > 0:
        return force
    c = float(mp.get("subincr_c", 0.3))
    nmax_pieces = int(mp.get("subincr_max_pieces", 64))
    f_tr = _trial_overshoot(sig_n, np.asarray(deps, float), mp, kp_n)
    return 1 if f_tr <= 0.0 else int(min(nmax_pieces, max(1, np.ceil(f_tr / c))))


def _return_map_tensor_det(sig_n, deps, mp, kp_n):
    """DETERMINISTIC sub-incrementation (hardening map): n = clamp(ceil(f_tr / c), 1, nmax_pieces) equal pieces,
    each a direct return, chained from the committed state; ALWAYS applied (no 'try direct first'), so a given
    (state, increment) always takes the same path. If a piece fails, the whole chain is redone with 2n and then
    4n pieces (a deterministic ladder: each regime is a continuous function of the increment; the only branch is
    the level, which changes only where a level fails). Refuse (honest failure = the direct-return fallback)
    only after the ladder. The total work is structurally bounded by n + 2n + 4n <= 7 * nmax_pieces direct
    returns. c = mp["subincr_c"] (0.3), nmax_pieces = mp["subincr_max_pieces"] (64). n = 1 (f_tr <= c, incl.
    elastic trials) is one direct return, byte-identical to the direct map.

    DISCONTINUITIES (measured on the reviewer's probes, honest): the map is a function of the increment, but it is NOT
    continuous where n changes (a chain of n and of n + 1 pieces are two different integrations of the same increment) nor
    where the ladder switches level; the jump is the difference between two consistent integrations, ~0.4-1.5 % of
    sigma_eff and up to ~2.5 in kappa_p near first cracking for the compressive/tensile probes (see the kernel comment).
    It is smaller than the failure-driven adaptive path's (1.8 % vs 13.3 % measured), which is discontinuous at every
    attempt boundary and depends on the Newton iterate's noise."""
    deps = np.asarray(deps, float)
    n = det_pieces(sig_n, deps, mp, kp_n)
    if n == 1:
        r = _return_map_tensor_1(sig_n, deps, mp, kp_n, True)
        if r[3]:
            return r
    for level in ((n, 2 * n, 4 * n) if n > 1 else (2, 4)):
        s, k, ok = np.array(sig_n, float).copy(), kp_n, True
        for _ in range(level):
            s, k, _pl, cv = _return_map_tensor_1(s, deps / level, mp, k, True)
            if not cv:
                ok = False
                break
        if ok:
            return s, k, True, True
    if mp.get("subincr_rescue", True):
        # ladder exhausted: last resort = the ADAPTIVE path (bounded by max_sub_attempts), then the honest failure.
        # Reached only in the small share of states the fixed-n chains cannot integrate at all, where the
        # alternative is a step cut; the map can only be discontinuous THERE.
        return _return_map_tensor_adaptive(sig_n, deps, mp, kp_n, True)
    return _return_map_tensor_1(sig_n, deps, mp, kp_n, True)   # honest failure: the direct-return fallback


def _return_map_tensor_1(sig_n, deps, mp, kp_n, hardening=True, u0=None, out=None):
    """One direct (un-sub-incremented) tensor return — the pre-B1 return_map_tensor. u0 / out: see return_map_hardening."""
    sig_tr = elastic_pred_tensor(sig_n, deps, mp)
    w, V = np.linalg.eigh(voigt_to_mat(sig_tr))           # w ascending, V columns = eigenvectors
    if hardening:
        sp, kp_new, plastic, _, conv = return_map_hardening(w, mp, kp_n, u0=u0, out=out)
    else:
        sp, plastic, _, _, conv = return_map_principal(w, mp)
        kp_new = kp_n
    sig_new = mat_to_voigt(V @ np.diag(sp) @ V.T)          # radial return preserves V
    return sig_new, kp_new, plastic, conv


def _adaptive_schedule(sig_n, deps, mp, kp_n):
    """The piece schedule _return_map_tensor_adaptive integrates after a failed direct return: the fractions (in order),
    or None when it fails (doubling back to at most 2x the size that just succeeded, max_sub_attempts budget)."""
    nmax = int(mp.get("max_subincr", 0))
    max_attempts = int(mp.get("max_sub_attempts", 64))
    s, k = np.array(sig_n, float).copy(), kp_n
    done, frac, floor, fs, attempts = 0.0, 0.5, 0.5 ** nmax, [], 0
    deps = np.asarray(deps, float)
    while done < 1.0:
        if attempts >= max_attempts:
            return None
        attempts += 1
        f = min(frac, 1.0 - done)
        sn, kn, _pl, cv = _return_map_tensor_1(s, deps * f, mp, k, True)
        if cv:
            s, k, done = sn, kn, done + f
            fs.append(f)
            frac = min(2.0 * f, 1.0)
        else:
            frac *= 0.5
            if frac < floor:
                return None
    return fs


def return_map_schedule(sig_n, deps, mp, kp_n, hardening=True):
    """The piece schedule return_map_tensor integrates: [] = the direct return, a list of fractions of deps
    (in order) when it sub-increments, None when it fails (apeGmsh #2621 F2). Follows the mode return_map_tensor
    takes (#877): the DETERMINISTIC default (n = det_pieces equal pieces, the n/2n/4n ladder, then the adaptive
    rescue) or the ADAPTIVE path (direct first, halving on failure)."""
    nmax = int(mp.get("max_subincr", 0))
    deps = np.asarray(deps, float)
    if nmax <= 0 or not hardening:
        return [] if _return_map_tensor_1(sig_n, deps, mp, kp_n, hardening)[3] else None
    if mp.get("subincr_mode", "det") == "adaptive":
        if _return_map_tensor_1(sig_n, deps, mp, kp_n, True)[3]:
            return []
        return _adaptive_schedule(sig_n, deps, mp, kp_n)
    n = det_pieces(sig_n, deps, mp, kp_n)
    if n == 1 and _return_map_tensor_1(sig_n, deps, mp, kp_n, True)[3]:
        return []
    for level in ((n, 2 * n, 4 * n) if n > 1 else (2, 4)):
        s, k, ok = np.array(sig_n, float).copy(), kp_n, True
        for _ in range(level):
            s, k, _pl, cv = _return_map_tensor_1(s, deps / level, mp, k, True)
            if not cv:
                ok = False
                break
        if ok:
            return [1.0 / level] * level
    if mp.get("subincr_rescue", True):
        if _return_map_tensor_1(sig_n, deps, mp, kp_n, True)[3]:
            return []
        return _adaptive_schedule(sig_n, deps, mp, kp_n)
    return [] if _return_map_tensor_1(sig_n, deps, mp, kp_n, True)[3] else None


def return_map_tensor_frozen(sig_n, deps, mp, kp_n, fs, hardening=True):
    """The return map with its piece schedule FROZEN at `fs` ([] = direct). Returns (sig, kp, ok)."""
    s, k = np.array(sig_n, float).copy(), kp_n
    deps = np.asarray(deps, float)
    for f in (fs if fs else [1.0]):
        sn, kn, _pl, cv = _return_map_tensor_1(s, deps * f, mp, k, hardening)
        if not cv:
            return s, k, False
        s, k = sn, kn
    return s, k, True


def _branch_piece(sx, d, mp, kx, branch):
    """One piece on a GIVEN branch: ("regular", u_c) warm-starts the plain Newton from the root u_c, ("vertex", None)
    evaluates the vertex return directly, ("elastic", None) / None the default return. Returns (sig, kp, ok)."""
    if branch is not None and branch[0] == "regular":
        o = _return_map_tensor_1(sx, d, mp, kx, True, u0=branch[1])
        return o[0], o[1], bool(o[3])
    if branch is not None and branch[0] == "vertex":
        tr = elastic_pred_tensor(sx, d, mp)
        xi_t, rho_t, _th, *_ = invariants(tr)
        vx = return_map_vertex(xi_t / SQRT3, rho_t, mp, kx)
        if vx is None:
            return np.array(sx, float), kx, False
        return np.array([vx[0], vx[0], vx[0], 0.0, 0.0, 0.0]), vx[1], True
    o = _return_map_tensor_1(sx, d, mp, kx, True)
    return o[0], o[1], bool(o[3])


def consistent_tangent_kp_branch(sig_n, deps, mp, kp_n, rel_step=1.0e-6):
    """consistent_tangent_kp's frozen-schedule central FD, with every piece of every leg following the CENTRE piece's
    branch (its regular root warm-started, its vertex, or elastic; _branch_piece) and a failed leg reported, not
    differenced: (C, dk) or None. For the C1 gate (apeGmsh #2621 F2 review): an adaptive schedule's pieces sit at the
    edge of their Newton's convergence, so the default solve of a leg can fail or land on another branch."""
    fs = return_map_schedule(sig_n, deps, mp, kp_n, True) if int(mp.get("max_subincr", 0)) > 0 else []
    if fs is None:
        return None
    deps = np.asarray(deps, float)
    branches, s, k = [], np.array(sig_n, float).copy(), kp_n
    for f in (fs if fs else [1.0]):
        cen = {}
        sn, kn, pl, cv = _return_map_tensor_1(s, deps * f, mp, k, True, out=cen)
        if not cv:
            return None
        branches.append(("regular", cen["u"]) if "u" in cen else (("vertex", None) if (pl and cen.get("vertex")) else ("elastic", None)))
        s, k = sn, kn

    def run(dl):
        sx, kx = np.array(sig_n, float).copy(), kp_n
        for f, br in zip((fs if fs else [1.0]), branches):
            sx, kx, ok = _branch_piece(sx, dl * f, mp, kx, br)
            if not ok:
                return None
        return sx, kx
    base = mp["fc"] / mp["E"]
    C, dk = np.zeros((6, 6)), np.zeros(6)
    for j in range(6):
        h = rel_step * (abs(deps[j]) + base)
        dp = deps.copy(); dp[j] += h
        dm = deps.copy(); dm[j] -= h
        a, b = run(dp), run(dm)
        if a is None or b is None:
            return None
        C[:, j] = (a[0] - b[0]) / (2.0 * h)
        dk[j] = (a[1] - b[1]) / (2.0 * h)
    return C, dk


def consistent_tangent_kp(sig_n, deps, mp, kp_n, hardening=True, rel_step=1.0e-6):
    """Numerical algorithmic tangent (dsigma/depsilon 6x6, dkp/depsilon 6) by central difference of the map.
    A sub-incremented return is differenced with its piece schedule FROZEN (F2): the as-is map changes its piece
    count inside the stencil, so its FD is not a derivative there (the record-dump review, #2621). A direct return
    is differenced exactly as before (byte-identical)."""
    fs = return_map_schedule(sig_n, deps, mp, kp_n, hardening) if (hardening and int(mp.get("max_subincr", 0)) > 0) else []
    base = mp["fc"] / mp["E"]
    C = np.zeros((6, 6))
    dk = np.zeros(6)
    for j in range(6):
        d = rel_step * (abs(deps[j]) + base)
        dp = np.array(deps, float).copy(); dp[j] += d
        dm = np.array(deps, float).copy(); dm[j] -= d
        if fs:
            sp, kpp, _ = return_map_tensor_frozen(sig_n, dp, mp, kp_n, fs, hardening)
            sm, kpm, _ = return_map_tensor_frozen(sig_n, dm, mp, kp_n, fs, hardening)
        else:
            sp, kpp, _, _ = return_map_tensor(sig_n, dp, mp, kp_n, hardening)
            sm, kpm, _, _ = return_map_tensor(sig_n, dm, mp, kp_n, hardening)
        C[:, j] = (sp - sm) / (2.0 * d)
        dk[j] = (kpp - kpm) / (2.0 * d)
    return C, dk


def consistent_tangent(sig_n, deps, mp, kp_n, hardening=True, rel_step=1.0e-6):
    """Numerical algorithmic tangent dsigma/depsilon (6x6) by central difference of the map (frozen piece schedule
    on a sub-incremented return; see consistent_tangent_kp)."""
    return consistent_tangent_kp(sig_n, deps, mp, kp_n, hardening, rel_step)[0]


def chain_rule_tangent(sig_n, deps, mp, kp_n, rel_step=1.0e-7):
    """The sub-step chain rule (Perez-Foguet, Rodriguez-Ferran & Huerta, CMAME 2001), the oracle of the kernel's
    returnMapTensor tangent (#2621 F2), assembled from NUMERICAL per-piece partials of the one-piece map:
    A = dsig/dsig_n, b = dsig/dkp_n, a = dkp/dsig_n, e = dkp/dkp_n (central FD of _return_map_tensor_1; a shear
    Voigt slot of sig_n moves both symmetric entries, the kernel's convention), then
        J_k = A_k (J_{k-1} + f_k C) + b_k (x) K_{k-1},   K_k = a_k . (J_{k-1} + f_k C) + e_k K_{k-1},  J_0 = K_0 = 0.
    Returns (J, K, fs) or None if the map fails, or if a perturbed piece of the per-piece FD does not converge (its
    partials would be the FD of the fallback, not of the piece). Every perturbed piece follows the CENTRE piece's
    branch: a regular centre's root warm-starts the leg's plain Newton (u0), a vertex centre evaluates the leg on the
    vertex (return_map_vertex). An adaptive schedule's pieces sit at the edge of their Newton's convergence by
    construction, so a leg 1e-7 away could fail from the trial start, or converge to another branch, while the root
    branch the centre converged to, the one the chain differentiates, is still there (C1's skips, apeGmsh #2621 F2
    review: 20 skipped vs 16 tested before)."""
    fs = return_map_schedule(sig_n, deps, mp, kp_n, True)
    if fs is None:
        return None
    Cel = elastic_C(mp)
    deps = np.asarray(deps, float)
    J, K = np.zeros((6, 6)), np.zeros(6)
    s, k = np.array(sig_n, float).copy(), kp_n
    for f in (fs if fs else [1.0]):
        d = deps * f
        A, a = np.zeros((6, 6)), np.zeros(6)
        cen = {}
        oc = _return_map_tensor_1(s, d, mp, k, True, out=cen)
        branch = ("regular", cen["u"]) if "u" in cen else (("vertex", None) if (oc[2] and cen.get("vertex")) else ("elastic", None))

        def piece(sx, kx):
            # every leg follows the CENTRE's branch (_branch_piece): its regular root warm-started, its vertex, or elastic
            sg, kk, ok = _branch_piece(sx, d, mp, kx, branch)
            return sg, kk, True, ok
        for m in range(6):
            hs = rel_step * (np.max(np.abs(s)) + mp["fc"])
            sp_, sm_ = s.copy(), s.copy()
            sp_[m] += hs; sm_[m] -= hs
            o1 = piece(sp_, k)
            o2 = piece(sm_, k)
            if not (o1[3] and o2[3]):
                return None
            A[:, m] = (o1[0] - o2[0]) / (2.0 * hs)
            a[m] = (o1[1] - o2[1]) / (2.0 * hs)
        hk = rel_step * (1.0 + abs(k))
        o1 = piece(s, k + hk)
        o2 = piece(s, k - hk)
        if not (o1[3] and o2[3]):
            return None
        b = (o1[0] - o2[0]) / (2.0 * hk)
        e = (o1[1] - o2[1]) / (2.0 * hk)
        T = J + f * Cel
        J, K = A @ T + np.outer(b, K), a @ T + e * K
        sn, kn, _pl, _cv = _return_map_tensor_1(s, d, mp, k, True)
        s, k = sn, kn
    return J, K, fs


def run_tangent_gate(E=30000.0, nu=0.2, fc=30.0, ft=3.0, verbose=True):
    res = {}
    mp = make_material(E, nu, fc, ft)
    Cel = elastic_C(mp)
    nrm = lambda A: float(np.sqrt(np.sum(A * A)))

    # T1: tensor return reduces to the principal map for a DIAGONAL plastic trial
    deps_diag = np.array([-2.0e-3, 5.0e-4, 7.0e-4, 0.0, 0.0, 0.0])
    st, _, _, _ = return_map_tensor(np.zeros(6), deps_diag, mp, 0.0)
    sig_tr = elastic_pred_tensor(np.zeros(6), deps_diag, mp)
    w = np.sort(sig_tr[:3])
    sp_ref, _, _, _, _ = return_map_hardening(w, mp, 0.0)
    res["T1_reduce_diag"] = float(np.max(np.abs(np.sort(st[:3]) - np.sort(sp_ref))))

    # Tangent gate runs on the PERFECT-PLASTIC map because it has an ANALYTIC inner Jacobian
    # (machine-clean inner solve). NOT because the hardening FD tangent is noisy — the outer
    # central-difference tangent of the hardening map is actually just as step-stable (~2.8e-10).
    # The hardening map's analytic 4x4 tangent is the C++ build-PR deliverable, FD-checked against
    # this machinery. hardening=False.
    HP = dict(hardening=False)

    # T2: elastic step -> tangent == elastic C
    C_el = consistent_tangent(np.zeros(6), np.array([-1.0e-5, 0, 0, 0, 0, 0]), mp, 0.0, **HP)
    res["T2_elastic_err"] = nrm(C_el - Cel) / nrm(Cel)

    # PLASTIC, off-meridian (Lode ~52deg), low-confinement (lateral expansion) so it actually
    # yields, 3 distinct principals + shear (clean eigvecs). Df=0.3 = non-associated DILATANCY.
    # Same state at (e=1,Df=1) is fully associated (T3b) => the symmetric/asymmetric pair isolates
    # exactly the non-associativity that forces an unsymmetric solver (ADR 4.4/4.5).
    deps_pl = np.array([-2.0e-3, 6.0e-4, 2.0e-4, 1.0e-4, 0.0, 0.0])
    mp_na = make_material(E, nu, fc, ft, Df=0.3)
    C_pl = consistent_tangent(np.zeros(6), deps_pl, mp_na, 0.0, **HP)
    res["T3_asym_nonassoc"] = nrm(C_pl - C_pl.T) / nrm(C_pl)        # non-associated => NON-symmetric

    # T3b: associated limit e=1 (no Lode r), Df=1 => flow == yield gradient. The asymmetry drops
    # ~20x vs the non-associated model, confirming Df+Lode drive the BULK asymmetry. The residual
    # (~2.4%) is the FROZEN-EIGENVECTOR SPECTRAL RECOMPOSE (V diag(sp) V^T with V held at the trial
    # drops the eigenprojection/spin terms dV/deps), NOT the Lode theta-freeze. FALSIFIED that it is
    # the theta-freeze (see T3c probe below): in principal space (no recompose) the same off-meridian
    # associated state is machine-symmetric (~2e-10); the 2.4% appears ONLY with shear and scales
    # LINEARLY with shear magnitude, FD-step-independent. Conclusion is unchanged: Tier-1 is non-
    # symmetric even when associated => unsymmetric solver required UNCONDITIONALLY (ADR 4.4).
    mp_as = make_material(E, nu, fc, ft, Df=1.0, e=1.0)
    C_as = consistent_tangent(np.zeros(6), deps_pl, mp_as, 0.0, **HP)
    res["T3b_sym_assoc"] = nrm(C_as - C_as.T) / nrm(C_as)

    # T3c: FALSIFICATION probe — the associated-limit asymmetry is the spectral recompose, not the
    # theta-freeze. (i) principal-space associated off-meridian state is machine-symmetric; (ii) the
    # full-tensor asymmetry scales linearly with shear and ->0 as shear->0.
    deps_noshear = np.array([-2.0e-3, 6.0e-4, 2.0e-4, 0.0, 0.0, 0.0])
    C_ns = consistent_tangent(np.zeros(6), deps_noshear, mp_as, 0.0, **HP)
    res["T3c_assoc_noshear_sym"] = nrm(C_ns - C_ns.T) / nrm(C_ns)            # ~0 (no recompose spin)
    asy = []
    for g in (1.0e-5, 5.0e-5):
        dps = np.array([-2.0e-3, 6.0e-4, 2.0e-4, g, 0.0, 0.0])
        Cg = consistent_tangent(np.zeros(6), dps, mp_as, 0.0, **HP)
        asy.append(nrm(Cg - Cg.T) / nrm(Cg))
    res["T3c_shear_linear"] = asy[1] / asy[0] if asy[0] > 0 else 0.0        # ~5 (linear in shear)

    # T4: quadratic-Taylor consistency — sigma(eps+d*v) - sigma(eps) - C:(d*v) = O(d^2), so the
    # residual ratio -> ~4 as d halves. Strictly stronger than step-stability: it proves C is the
    # ACTUAL derivative, not merely a step-converged FD operator. (Base state is deep plastic so
    # perturbations stay C1.) This is the gate the C++ analytic tangent will be FD-checked against.
    sig0t, _, _, _ = return_map_tensor(np.zeros(6), deps_pl, mp_na, 0.0, **HP)
    vdir = np.array([1.0, -0.3, 0.2, 0.15, -0.1, 0.05])
    tay = []
    for dd in (1.0e-4, 5.0e-5):
        s1, _, _, _ = return_map_tensor(np.zeros(6), deps_pl + dd * vdir, mp_na, 0.0, **HP)
        tay.append(nrm(s1 - (sig0t + C_pl @ (dd * vdir))))
    res["T4_taylor_ratio"] = tay[0] / tay[1] if tay[1] > 0 else 0.0

    # T5: frame objectivity — rotate strain by Q => stress rotates by Q (isotropic map)
    sig0, _, _, _ = return_map_tensor(np.zeros(6), deps_pl, mp_na, 0.0, **HP)
    th = 0.5
    Q = np.array([[np.cos(th), -np.sin(th), 0], [np.sin(th), np.cos(th), 0], [0, 0, 1]])
    Emat = voigt_to_mat(deps_pl)
    s_rot, _, _, _ = return_map_tensor(np.zeros(6), mat_to_voigt(Q @ Emat @ Q.T), mp_na, 0.0, **HP)
    s_base = voigt_to_mat(sig0)
    res["T5_objectivity"] = nrm(voigt_to_mat(s_rot) - Q @ s_base @ Q.T) / nrm(s_base)

    ok = (res["T1_reduce_diag"] < 1.0e-9 and res["T2_elastic_err"] < 1.0e-6
          and res["T3_asym_nonassoc"] > 1.0e-1                       # strongly non-symmetric
          and res["T3b_sym_assoc"] < 0.05                            # ~20x smaller (recompose-spin residual)
          and res["T3_asym_nonassoc"] > 5.0 * res["T3b_sym_assoc"]   # non-association dominates
          and res["T3c_assoc_noshear_sym"] < 1.0e-6                  # associated + NO shear => symmetric
          and 4.0 < res["T3c_shear_linear"] < 6.0                    # asymmetry LINEAR in shear (=> recompose)
          and res["T4_taylor_ratio"] > 3.5                           # quadratic Taylor convergence (~4)
          and res["T5_objectivity"] < 1.0e-9)
    res["PASS"] = bool(ok)
    if verbose:
        print(f"  E={E} nu={nu} fc={fc} ft={ft}")
        print(f"  T1 tensor-reduce-to-principal (diag)   = {res['T1_reduce_diag']:.2e}  (<1e-9)")
        print(f"  T2 elastic tangent == C_elastic        = {res['T2_elastic_err']:.2e}  (<1e-6)")
        print(f"  T3 asymmetry ||C-C^T||/||C|| (Df=0.3)  = {res['T3_asym_nonassoc']:.3e}  (non-associated)")
        print(f"  T3b associated limit (e=1,Df=1)        = {res['T3b_sym_assoc']:.2e}  (~20x smaller)")
        print(f"  T3c assoc+NO-shear symmetric           = {res['T3c_assoc_noshear_sym']:.2e}  (<1e-6) ;"
              f" shear-linearity = {res['T3c_shear_linear']:.2f} (~5 => SPECTRAL RECOMPOSE, not theta-freeze)")
        print(f"  T4 Taylor quadratic ratio (~4)         = {res['T4_taylor_ratio']:.2f}  (>3.5)")
        print(f"  T5 frame objectivity                   = {res['T5_objectivity']:.2e}  (<1e-9)")
        print(f"  => TANGENT GATE {'PASS' if ok else 'FAIL'}")
    return res


# ===========================================================================
# P2 — dual scalar DAMAGE (CDPM2 §2.3, Grassl et al. 2013), crack-band regularized.
#
# This is where the stress PEAK + softening come from. P1 effective-stress plasticity is
# MONOTONIC (no peak — the failure surface is reached at kappa_p=1); damage then knocks the
# NOMINAL stress down below the effective stress. PINNED to Grassl 2013 by Eq. number:
#   Eq.1  sigma = (1-wt) sig_t_eff + (1-wc) sig_c_eff   (Macauley split of the EFFECTIVE stress)
#   Eq.38 uniaxial-tension equivalent strain  eps_eq = sig_t_eff/E ; onset eps0 = ft/E
#         (<=> qh2 = eps_eq/eps0 = 1 <=> kappa_p = 1 — damage starts exactly at the P1 failure
#          surface, so pre-peak is pure plasticity and post-peak is damage; no double-count)
#   Eq.6-7 history kappa_dt = max(eps_eq) ; Eq.51-59 softening, crack-band eps_f = wf/lch
#          with wf = Gf/ft (exponential)  =>  damage dissipation over the INELASTIC driver
#          (kappa_dt-eps0) times lch  ==  Gf  (Bazant crack-band size-objectivity)
#
# P2a SCOPE (this slice): TENSILE damage wt on the uniaxial path + the ADR §4.3 BLOCKING Gf
# energy-objectivity gate. Compression wc + the alpha_c spectral split (Eq.46) + unilateral
# crack-closure recovery + the dual-projector damaged tangent are the P2b+ increments.
# ===========================================================================
def _solve_omega_bracketed(kd1, kd2, sig_eff, f, eps_f):
    """Solve the implicit damage residual F(w) = (1-w)*sig_eff - f*exp(-(kd1+w*kd2)/eps_f) = 0 for
    w in [0,1]. The exponential softening makes eps_i = kd1 + w*kd2 carry w, so F is NON-MONOTONE in
    w when eps_f is small (steep softening) — a raw clamped Newton can step the wrong way and STALL at
    w=0 (the cracked material spuriously HEALS: PR #261 adversarial-review CRITICAL). During damage
    the root is ALWAYS bracketed: F(0)=sig_eff - f*exp(-kd1/eps_f) > 0, F(1) = -f*exp(...) < 0 — so use
    a SAFEGUARDED Newton-with-bisection-fallback that never leaves the bracket (Brent-lite)."""
    def Fof(w):
        return (1.0 - w) * sig_eff - f * np.exp(-(kd1 + w * kd2) / eps_f)
    lo, hi = 0.0, 1.0
    if Fof(lo) <= 0.0:       # not damage-loading (or already relaxed) => no damage
        return 0.0
    if Fof(hi) >= 0.0:       # fully damaged
        return 1.0
    w = 0.5
    for _ in range(100):
        Fw = Fof(w)
        if abs(Fw) < 1.0e-13 * (f + 1.0):
            break
        if Fw > 0.0:
            lo = w
        else:
            hi = w
        dF = -sig_eff + f * np.exp(-(kd1 + w * kd2) / eps_f) * kd2 / eps_f   # safeguarded Newton...
        wn = w - Fw / dF if dF != 0.0 else w
        w = wn if (lo < wn < hi) else 0.5 * (lo + hi)                        # ...fall back to bisection
    return min(1.0, max(0.0, w))


# ---------------------------------------------------------------------------
# CDPM2 BILINEAR tension law + literal Eq.45 history (WP concrete3d-oracle-diagnosis, 2026-09).
# Grassl et al. 2013 Eq.51/58: sigma(w) = ft - (ft-s1) w/wf1 (0<w<=wf1), s1 (wf-w)/(wf-wf1) (wf1<w<=wf),
# 0 beyond; s1 = 0.3 ft, wf1 = 0.15 wf; w = h*eps_i (crack band, h = lch), eps_i = kdt1 + wt*kdt2 (Eq.52),
# and Eq.59 GFt = ft*wf1/2 + s1*wf/2 = 0.225 ft wf  =>  wf = Gf/(0.225 ft) = 4.444 Gf/ft.
# The literal Eq.45 is d kdt2 = d kdt / x_s from the START of loading (OOFEM ConcreteDPM2 accumulates it
# pre-peak too), so in uniaxial tension wt*kdt2 = wt*eps = the TRUE inelastic strain eps - sigma/E. The
# legacy fork history kdt2 = (kdt - eps0)/x_s under-counts the crack opening by wt*eps0*h — with
# eps0*h ~ wf that stretched the softening curve (+~25 % dissipation over Gf, Fig.7 tail far too high).
# Eq.44 kdt1 takes only the POST-onset part of the crossing step's plastic strain (OOFEM's fraction).
# ---------------------------------------------------------------------------
_BILIN_S1, _BILIN_W1 = 0.3, 0.15           # s1/ft, wf1/wf (Jirasek-Zimmermann, Grassl 2013 Sec.5)
_OMEGA_TAN_FLOOR = 1.0e-6                   # residual (1-omega) in the damaged TANGENT only (see damaged_tangent_analytic)
_BILIN_GF = 0.5 * (_BILIN_W1 + _BILIN_S1)  # Gf/(ft wf) = wf1/(2wf) + s1/(2ft) = 0.225


def _tlaw(mp):
    return mp.get("tension_law", "exp")


def _eps_fc(mp, Gc, lch):
    """Compressive softening strain: mp['eps_fc'] if set (>0) else the legacy Gc/(fc*lch)."""
    v = mp.get("eps_fc", 0.0)
    return v if v > 0.0 else Gc / (mp["fc"] * lch)


def _bilinear_sigma(wcr, ft, wf):
    """Eq.51/58 stress at crack opening wcr, and its slope d sigma/d w."""
    wf1, s1 = _BILIN_W1 * wf, _BILIN_S1 * ft
    if wcr <= wf1:
        return ft - (ft - s1) * wcr / wf1, -(ft - s1) / wf1
    if wcr <= wf:
        return s1 * (wf - wcr) / (wf - wf1), -s1 / (wf - wf1)
    return 0.0, 0.0


def _solve_omega_bilinear(kd1, kd2, D, ft, Gf, lch):
    """omega_t for the bilinear law: (1-w) D = sigma(h (kd1 + w kd2)) (Eq.53 with Eq.51/52). Closed form per
    branch (Eq.58, as OOFEM computeDamageParamTension); fully open => 1; a local snap-back (non-positive
    branch denominator) falls back to a bracketed bisection on the same residual."""
    wf = Gf / (_BILIN_GF * ft)
    wf1, s1, h = _BILIN_W1 * wf, _BILIN_S1 * ft, lch
    if D <= ft:
        return 0.0
    den = D * wf1 + (s1 - ft) * kd2 * h
    if den > 0.0:
        w = ((D - ft) * wf1 - (s1 - ft) * kd1 * h) / den
        if 0.0 <= w <= 1.0 and h * (kd1 + w * kd2) <= wf1:
            return w
    den = D * (wf - wf1) - s1 * kd2 * h
    if den > 0.0:
        w = (D * (wf - wf1) + s1 * (kd1 * h - wf)) / den
        if 0.0 <= w <= 1.0 and wf1 < h * (kd1 + w * kd2) <= wf:
            return w
    if h * kd1 >= wf:
        return 1.0
    F = lambda w: (1.0 - w) * D - _bilinear_sigma(h * (kd1 + w * kd2), ft, wf)[0]
    lo, hi = 0.0, 1.0
    if F(lo) <= 0.0:
        return 0.0
    if F(hi) >= 0.0:
        return 1.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if mid <= lo or mid >= hi:
            break
        if F(mid) > 0.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


# RESIDUAL STRESS FRACTION (B2): omega is capped at OMEGA_MAX = 1 - 1e-6 (the same floor as the tangent's
# _OMEGA_TAN_FLOOR). With omega = 1 EXACTLY (bilinear law past wf) every fully-cracked state carries IDENTICALLY
# zero stress, so a whole plateau of far states is an exact "root" of any equilibrium: the element Newton of
# OOFEM con2dpm2 at one sub-step jumped at step 5 from the physical lateral root (+2.04e-3) to a fully cracked
# state (+1.21e-2, all effective principals tensile, sigma == 0). With the cap the plateau keeps a 1e-6 residual
# of the (large) effective stress, so it is no longer a root and the Newton is driven back. Dissipation /
# every stress fixture unchanged (only omega > 1 - 1e-6 is affected).
OMEGA_MAX = 1.0 - 1.0e-6


def _omega_t(mp, kdt1, kdt2, D, Gf, lch):
    """Tensile damage for the active law ('exp': the legacy exponential, eps_f = Gf/(ft lch)); <= OMEGA_MAX."""
    ft = mp["ft"]
    if _tlaw(mp) == "bilinear":                   # the cap applies to the NEW laws only (legacy byte-identical)
        return min(_solve_omega_bilinear(kdt1, kdt2, D, ft, Gf, lch), OMEGA_MAX)
    return _solve_omega_bracketed(kdt1, kdt2, D, ft, Gf / (ft * lch))


def _tension_hist_update(mp, kdt1, kdt2, et, et_max, dnorm, xs, wt_w):
    """Tensile damage histories after one step (et_max = COMMITTED running max of eps_tilde).
    'exp' (legacy, byte-identical): kdt2 += w (et - max(et_max,eps0))/xs, kdt1 += w dnorm/xs, both only
    past onset. 'bilinear' (literal Eq.44/45): kdt2 += w (et-et_max)/xs whenever the history advances
    (pre-peak included); kdt1 += w frac dnorm/xs past onset, frac = post-onset fraction of the step."""
    eps0 = mp["ft"] / mp["E"]
    det_raw = max(et - et_max, 0.0)
    if _tlaw(mp) == "bilinear":
        if det_raw > 0.0:
            kdt2 += wt_w * det_raw / xs
            if et > eps0:
                frac = 1.0 if et_max >= eps0 else (et - eps0) / det_raw
                kdt1 += wt_w * frac * dnorm / xs
        return kdt1, kdt2
    if det_raw > 0.0 and et > eps0:
        above = max(et - max(et_max, eps0), 0.0)
        kdt2 += wt_w * above / xs
        kdt1 += wt_w * dnorm / xs
    return kdt1, kdt2


# ---------------------------------------------------------------------------
# CDPM2 COMPRESSIVE DAMAGE DRIVE (B2, WP concrete3d-damage-drive). Grassl 2013 Eq.47-49/53/55 and OOFEM
# ConcreteDPM2::computeDamage / computeDamageParamCompression:
#   eqc += alpha_c (eps_tilde - eps_tilde_prev)            (Eq.47, the compressive equivalent strain)
#   kappa_dc = running max of eqc;  when it advances:
#     kdc2 += d kappa_dc / x_s                              (Eq.49, from the START of loading)
#     kdc1 += alpha_c beta_c frac ||d eps_p|| / x_s          (Eq.48, past eps0; frac = post-onset part of the step)
#   (1 - wc) E kappa_dc = ft exp(-(kdc1 + wc kdc2)/eps_fc)  (Eq.53/55 — ft and E*kappa_dc, NOT fc and -sig_min)
# The legacy fork drive ((1-wc)(-sig_min) = fc exp(..), histories from the onset only) makes the nominal stress
# drop from fcc to fc in the first damaging step under confinement (sig_min/fc = fcc/fc at onset, while
# E*kappa_dc/ft == 1 on ANY failure-surface point). mp["compression_drive"]: 'legacy' (oracle default,
# byte-identical) | 'cdpm2' (the nDMaterial default since B2). Not modelled: OOFEM's in-step unload/reload
# search (checkForUnAndReloading) — relevant only when eps_tilde dips and recovers within ONE step.
# ---------------------------------------------------------------------------
def _cdrive(mp):
    return mp.get("compression_drive", "legacy")


def _comp_hist_update_cdpm2(mp, kdc, kdc1, kdc2, eqc, etp, et, ac, bc, dnorm, xs):
    """CDPM2 compressive histories after one step (committed kdc, kdc1, kdc2, eqc, etp -> new ones)."""
    eps0 = mp["ft"] / mp["E"]
    eqc_new = eqc + ac * (et - etp)
    if eqc_new > kdc:
        d = eqc_new - kdc
        if eqc_new > eps0:
            frac = 1.0 if kdc >= eps0 else (eqc_new - eps0) / d
            kdc1 += ac * bc * frac * dnorm / xs
        kdc2 += d / xs
        kdc = eqc_new
    return kdc, kdc1, kdc2, eqc_new, et


def _omega_c(mp, kdc, kdc1, kdc2, sigc_max, eps_fc):
    """Compressive damage for the active drive ('legacy': (1-w)(-sig_min)max = fc exp(..), the pre-B2 fork)."""
    if _cdrive(mp) == "cdpm2":
        E, ft = mp["E"], mp["ft"]
        return min(_solve_omega_bracketed(kdc1, kdc2, E * kdc, ft, eps_fc), OMEGA_MAX) if kdc > ft / E else 0.0
    fc = mp["fc"]
    return _solve_omega_bracketed(kdc1, kdc2, sigc_max, fc, eps_fc) if (kdc > 0.0 and sigc_max > 1.0e-6 * fc) else 0.0


def _solve_omega_t_exp(kappa_dt, kdt1, kdt2, sig_t_eff, E, ft, eps_f):
    """CDPM2 tensile damage, EXPONENTIAL softening (Eq.55) with the inelastic-strain split Eq.52.
    eps_i = kdt1 + wt*kdt2 (Eq.52); nominal sig_t_nom = ft*exp(-eps_i/eps_f) (Eq.55); and
    sig_t_nom = (1-wt)*sig_t_eff (Eq.1). wt IMPLICIT (eps_i carries wt) => bracketed root solve.
    eps_f = wf/lch = Gf/(ft*lch) so int sig_t_nom d eps_i == ft*eps_f == Gf/lch (size-objective)."""
    if sig_t_eff <= 0.0 or kappa_dt <= ft / E:
        return 0.0
    return _solve_omega_bracketed(kdt1, kdt2, sig_t_eff, ft, eps_f)


def drive_uniaxial_tension_damaged(mp, eps11_path, Gf, lch):
    """Uniaxial-STRESS tension: P1 effective-stress return + CDPM2 tensile damage (Eq.1,38,44-45,
    52,55). Damage driver = the equivalent strain kappa_dt = max(eps_eq), eps_eq = sig_t_eff/E
    (Eq.38). The INELASTIC strain eps_i = kdt1 + wt*kdt2 (Eq.52): kdt1 = accumulated plastic-strain
    norm /x_s (Eq.44), kdt2 = (kappa_dt-eps0)/x_s (Eq.45); x_s = softening ductility (Eq.56, =1 in
    uniaxial tension since Rs=0). wt solved implicitly per step. Tracks eps_i for the energy gate."""
    E, ft, nu = mp["E"], mp["ft"], mp["nu"]
    eps0 = ft / E
    eps_f = Gf / (ft * lch)
    eps = np.zeros(3); sig_eff = np.zeros(3); kp = 0.0; el = 0.0
    kappa_dt = 0.0; kdt1 = 0.0; sigt_max = 0.0             # P2g: monotone running-max drive (no heal)
    epl_prev = np.zeros(3)
    out = {k: [] for k in ("eps11", "sig11", "wt", "kp", "sig_eff", "epsi", "kappa_dt")}
    for e11 in eps11_path:
        for _ in range(80):                       # lateral Newton: EFFECTIVE lateral stress -> 0
            deps = np.array([e11 - eps[0], el - eps[1], el - eps[2]])
            snew, _, _, _, _ = return_map_hardening(_elastic_pred(sig_eff, deps, mp), mp, kp)
            res = 0.5 * (snew[1] + snew[2])
            if abs(res) < 1.0e-10 * (mp["fc"] + 1.0):
                break
            d = 1.0e-8 * (abs(el) + 1.0e-6)
            deps2 = np.array([e11 - eps[0], (el + d) - eps[1], (el + d) - eps[2]])
            snew2, _, _, _, _ = return_map_hardening(_elastic_pred(sig_eff, deps2, mp), mp, kp)
            Jd = (0.5 * (snew2[1] + snew2[2]) - res) / d
            if abs(Jd) < 1.0e-12:
                Jd = 1.0e-12 if Jd >= 0 else -1.0e-12
            el -= res / Jd
        deps = np.array([e11 - eps[0], el - eps[1], el - eps[2]])
        sig_eff, kp, _, _, _ = return_map_hardening(_elastic_pred(sig_eff, deps, mp), mp, kp)
        eps = np.array([e11, el, el])
        s_eff = sig_eff[0]
        # equivalent strain (Eq.38 uniaxial) + history (Eq.6-7)
        eps_eq = max(s_eff, 0.0) / E
        kappa_dt_new = max(kappa_dt, eps_eq)
        loading = kappa_dt_new > kappa_dt + 1.0e-300
        # plastic strain (principal): eps_p = eps_total - effective-elastic strain
        epl = eps - np.array([(sig_eff[0] - nu * (sig_eff[1] + sig_eff[2])) / E,
                              (sig_eff[1] - nu * (sig_eff[0] + sig_eff[2])) / E,
                              (sig_eff[2] - nu * (sig_eff[0] + sig_eff[1])) / E])
        if kappa_dt_new > eps0 and loading:                 # Eq.44: accumulate ||d eps_p||/x_s (x_s=1 tension)
            kdt1 += float(np.linalg.norm(epl - epl_prev))
        epl_prev = epl
        kappa_dt = kappa_dt_new
        kdt2 = max(kappa_dt - eps0, 0.0)                    # Eq.45 (x_s=1)
        sigt_max = max(sigt_max, max(s_eff, 0.0))           # P2g: monotone drive => omega_t never heals
        wt = _solve_omega_t_exp(kappa_dt, kdt1, kdt2, sigt_max, E, ft, eps_f)
        epsi = kdt1 + wt * kdt2                             # Eq.52
        sig11_nom = (1.0 - wt) * s_eff                      # Eq.1
        for k, v in (("eps11", e11), ("sig11", sig11_nom), ("wt", wt),
                     ("kp", kp), ("sig_eff", s_eff), ("epsi", epsi), ("kappa_dt", kappa_dt)):
            out[k].append(v)
    return {k: np.array(v) for k, v in out.items()}


# ---------------------------------------------------------------------------
# P2b — COMPRESSIVE damage wc + the alpha_c tension/compression split (CDPM2 Eq.37,46-57).
# ---------------------------------------------------------------------------
def equiv_strain_general(sig_pr, mp):
    """CDPM2 equivalent strain eps_tilde (Eq.37): the closed form from setting f=0 with qh1=1,
    qh2=eps_tilde/eps0. Reduces to eps0 on the failure surface (ANY state) and to sig_t/E in
    uniaxial tension (Eq.38). sig_pr = 3 EFFECTIVE principal stresses."""
    fc, ft, E, m0, e = mp["fc"], mp["ft"], mp["E"], mp["m0"], mp["e"]
    eps0 = ft / E
    sv = np.array([sig_pr[0], sig_pr[1], sig_pr[2], 0.0, 0.0, 0.0])
    xi, rho, theta, *_ = invariants(sv)
    sigV = xi / SQRT3
    A = rho * lode_r(theta, e) / (SQRT6 * fc) + sigV / fc
    rad = (eps0 * eps0 * m0 * m0 / 4.0) * A * A + 3.0 * eps0 * eps0 * rho * rho / (2.0 * fc * fc)
    return (eps0 * m0 / 2.0) * A + np.sqrt(max(rad, 0.0))


def alpha_compression(sig_pr):
    """alpha_c (Eq.46): 0 for pure tension, 1 for pure compression. sig_pc=negative principal parts,
    sig_pt=positive parts; alpha_c = sum_i sig_pc,i*(sig_pt,i+sig_pc,i)/||sig_p||^2 = sum sig_pc,i*sig_i/||sig||^2."""
    s = np.asarray(sig_pr, float)
    nrm2 = float(np.dot(s, s))
    if nrm2 <= 1.0e-300:
        return 0.0
    spc = np.minimum(s, 0.0)                       # negative parts
    return float(np.sum(spc * s) / nrm2)


def beta_c(sig_pr, kp, mp):
    """CDPM2 beta_c (Eq.50): the factor scaling the PLASTIC-strain part of the compressive damage
    driver kappa_dc1 (Eq.48). beta_c = ft * qh2(kp) * sqrt(2/3) / (rho_bar * sqrt(1 + 2 Df^2)),
    rho_bar = sqrt(2 J2) of the EFFECTIVE stress. It provides "a smooth transition from pure damage to
    damage-plasticity softening during cyclic loading" (Grassl 2013 2.3.5): the more deviatoric the
    effective stress (large rho_bar), the LESS the plastic strain feeds compressive damage. In monotonic
    uniaxial compression on the failure surface (qh2=1, rho_bar=fc*sqrt(2/3)) it is ~ft/(fc*sqrt(1+2Df^2))
    (~0.058 for ft/fc=0.1, Df=1) — so it makes compression markedly MORE DUCTILE than the beta_c=1
    simplification the monotonic slice used (P2b/P2c). Guarded for rho_bar->0 (hydrostatic); clamped to
    [0,1] (a plastic-contribution fraction is physically <=1 — inactive in the damaging regime where
    rho_bar is large, so the clamp never binds there and the analytic tangent stays smooth).
    sig_pr = 3 EFFECTIVE principal stresses (or the deviatoric invariant can be passed via rho)."""
    ft, Df, Hp = mp["ft"], mp["Df"], mp["Hp"]
    sv = np.array([sig_pr[0], sig_pr[1], sig_pr[2], 0.0, 0.0, 0.0])
    _, rho, *_ = invariants(sv)
    if rho <= 1.0e-12:
        return 1.0                                    # hydrostatic: no deviatoric drive -> fall back (clamp)
    bc = ft * qh2(kp, Hp) * np.sqrt(2.0 / 3.0) / (rho * np.sqrt(1.0 + 2.0 * Df * Df))
    return min(max(bc, 0.0), 1.0)


def _solve_omega_c_exp(kdc1, kdc2, sig_c_mag, fc, eps_fc):
    """Compressive damage, exponential softening (Eq.55 analog with fc, Gc). eps_i = kdc1 + wc*kdc2
    (Eq.52 analog); |sig_c_nom| = fc*exp(-eps_i/eps_fc) = (1-wc)*|sig_c_eff|; wc implicit -> Newton.
    eps_fc = wfc/lch = Gc/(fc*lch) => int |sig_c_nom| d eps_i == fc*eps_fc == Gc/lch (objective).
    wc IMPLICIT (eps_i carries wc) => bracketed root solve (same non-monotone-F healing guard as wt)."""
    if sig_c_mag <= 0.0:
        return 0.0
    return _solve_omega_bracketed(kdc1, kdc2, sig_c_mag, fc, eps_fc)


def drive_uniaxial_compression_damaged(mp, eps11_path, Gc, lch, As=5.0, beta_c_on=True):
    """Uniaxial-STRESS compression: P1 effective return + CDPM2 compressive damage (Eq.37,46-57).
    Tracks the compressive history kdc1 (Eq.48, alpha_c*beta_c-scaled plastic strain) and
    kdc2 (Eq.49, alpha_c-scaled equivalent strain /x_s). x_s = 1+(As-1)*Rs, Rs=-sqrt6 sigV/rho for
    sigV<=0 (Eq.56-57, =As in uniaxial compression -> ductility). Returns nominal axial stress.
    `beta_c_on` (default True) applies the full CDPM2 beta_c (Eq.50); False forces beta_c=1 (the old
    monotonic simplification) for the P2f non-tautology comparison (real beta_c is markedly more ductile)."""
    E, fc, nu, Df = mp["E"], mp["fc"], mp["nu"], mp["Df"]
    ft = mp["ft"]; eps0 = ft / E
    eps_fc = _eps_fc(mp, Gc, lch)
    eps = np.zeros(3); sig_eff = np.zeros(3); kp = 0.0; el = 0.0
    et_prev = 0.0; kdc = 0.0; kdc1 = 0.0; sigc_max = 0.0   # P2g: monotone running-max drive (no heal)
    epl_prev = np.zeros(3)
    out = {k: [] for k in ("eps11", "sig11", "wc", "kp", "sig_eff", "epsi", "alpha_c")}
    for e11 in eps11_path:
        for _ in range(80):                       # lateral Newton: EFFECTIVE lateral stress -> 0
            deps = np.array([e11 - eps[0], el - eps[1], el - eps[2]])
            snew, _, _, _, _ = return_map_hardening(_elastic_pred(sig_eff, deps, mp), mp, kp)
            res = 0.5 * (snew[1] + snew[2])
            if abs(res) < 1.0e-10 * (mp["fc"] + 1.0):
                break
            d = 1.0e-8 * (abs(el) + 1.0e-6)
            deps2 = np.array([e11 - eps[0], (el + d) - eps[1], (el + d) - eps[2]])
            snew2, _, _, _, _ = return_map_hardening(_elastic_pred(sig_eff, deps2, mp), mp, kp)
            Jd = (0.5 * (snew2[1] + snew2[2]) - res) / d
            if abs(Jd) < 1.0e-12:
                Jd = 1.0e-12 if Jd >= 0 else -1.0e-12
            el -= res / Jd
        deps = np.array([e11 - eps[0], el - eps[1], el - eps[2]])
        sig_eff, kp, _, _, _ = return_map_hardening(_elastic_pred(sig_eff, deps, mp), mp, kp)
        eps = np.array([e11, el, el])
        et = equiv_strain_general(sig_eff, mp)               # Eq.37
        det = max(et - et_prev, 0.0); et_prev = et
        ac = alpha_compression(sig_eff)                      # Eq.46
        sv6 = np.array([sig_eff[0], sig_eff[1], sig_eff[2], 0, 0, 0])
        xi, rho, theta, *_ = invariants(sv6); sigV = xi / SQRT3
        Rs = (-SQRT6 * sigV / rho) if (sigV <= 0.0 and rho > 1.0e-12) else 0.0     # Eq.57
        xs = 1.0 + (As - 1.0) * Rs                                                 # Eq.56
        epl = eps - np.array([(sig_eff[0] - nu * (sig_eff[1] + sig_eff[2])) / E,
                              (sig_eff[1] - nu * (sig_eff[0] + sig_eff[2])) / E,
                              (sig_eff[2] - nu * (sig_eff[0] + sig_eff[1])) / E])
        if et > eps0 and det > 0.0:                          # damage active (kappa_p>1)
            kdc += ac * det / xs                             # Eq.47+49: kdc2 driver (alpha_c eps_tilde /x_s)
            bc = beta_c(sig_eff, kp, mp) if beta_c_on else 1.0   # Eq.50 (P2f) cyclic damage<->plasticity factor
            kdc1 += ac * bc / xs * float(np.linalg.norm(epl - epl_prev))       # Eq.48 (full CDPM2 beta_c)
        epl_prev = epl
        kdc2 = kdc
        sig_c_mag = max(-sig_eff[0], 0.0)                    # compressive axial magnitude (uniaxial)
        sigc_max = max(sigc_max, sig_c_mag)                  # P2g: monotone drive => omega_c never heals
        wc = _solve_omega_c_exp(kdc1, kdc2, sigc_max, fc, eps_fc)
        epsi = kdc1 + wc * kdc2
        sig11_nom = (1.0 - wc) * sig_eff[0]                  # Eq.1 (compression branch; sig_eff[0]<0)
        for k, v in (("eps11", e11), ("sig11", sig11_nom), ("wc", wc),
                     ("kp", kp), ("sig_eff", sig_eff[0]), ("epsi", epsi), ("alpha_c", ac)):
            out[k].append(v)
    return {k: np.array(v) for k, v in out.items()}


def run_p2b_gate(E=30000.0, nu=0.2, fc=30.0, ft=3.0, Gc=5.0, As=2.0, verbose=True):
    mp = make_material(E, nu, fc, ft)
    res = {}
    # C0: the alpha_c split — ~0 in uniaxial tension, ~1 in uniaxial compression (Eq.46)
    res["C0_alpha_tens"] = alpha_compression([ft, 0.0, 0.0])
    res["C0_alpha_comp"] = alpha_compression([-fc, 0.0, 0.0])
    res["C0_ok"] = bool(res["C0_alpha_tens"] < 1e-9 and abs(res["C0_alpha_comp"] - 1.0) < 1e-9)
    # equivalent strain sanity: eps_tilde == eps0 on the failure surface (uniaxial comp -fc, tens +ft)
    res["C0_eqstrain_comp"] = equiv_strain_general([-fc, 0, 0], mp) / (ft / E)   # -> ~1
    res["C0_eqstrain_tens"] = equiv_strain_general([ft, 0, 0], mp) / (ft / E)    # -> ~1
    res["C0_eqstrain_ok"] = bool(abs(res["C0_eqstrain_comp"] - 1.0) < 1e-6 and abs(res["C0_eqstrain_tens"] - 1.0) < 1e-6)

    # C1: nominal uniaxial-compression PEAKS at fc then softens (the peak is damage); eff monotone.
    # (P2f: range extended 0.15->0.4 — the full beta_c makes compression more ductile, so it needs more
    # strain to soften to <10% fc.)
    d = drive_uniaxial_compression_damaged(mp, np.linspace(0, -0.4, 4000), Gc, lch=50.0, As=As)
    res["C1_peak"] = float(-np.min(d["sig11"]))
    res["C1_peak_err"] = abs(res["C1_peak"] / fc - 1.0)
    res["C1_softens"] = bool(-d["sig11"][-1] < 0.1 * fc and d["wc"][-1] > 0.85)
    res["C1_eff_monotone"] = bool(-d["sig_eff"][-1] > -d["sig_eff"][np.argmin(d["sig11"])])
    # C0b onset coincidence (PR #261 review): compression damage initiates at kappa_p=1 / sig_eff=-fc
    ci = np.argmax(d["wc"] > 1.0e-9)
    res["C0b_kp_at_onset"] = float(d["kp"][ci]) if d["wc"][ci] > 1.0e-9 else -1.0
    res["C0b_ok"] = bool(abs(res["C0b_kp_at_onset"] - 1.0) < 0.05
                         and abs(-d["sig_eff"][ci] / fc - 1.0) < 0.05)

    # C2 — crack-band SOFTENING-LAW lch-scaling (the eps_fc WIRING; Gc/lch BY CONSTRUCTION), NOT an
    # independent objectivity proof (PR #261 review: int over eps_i is tautological). C3 reports the
    # honest FE-visible total. NOTE (review MEDIUM): uniaxial compression has Rs=1 exactly, so x_s=As
    # is constant across all lch here — this leg does NOT exercise the confinement-ductility (x_s) effect
    # on dissipation; a multi-confinement Gc leg (sigma3!=0, ADR §4.3 [MAJOR]) is a documented P2c gap.
    # P2f re-gate: the full CDPM2 beta_c (Eq.50) makes compression markedly more ductile, so over a
    # FIXED compression strain the softening no longer fully completes at small lch (large eps_fc). The
    # omega_c solve enforces |sig_c_nom| = fc*exp(-eps_i/eps_fc) EXACTLY, so the integral tail from the
    # path's last eps_i to infinity is the analytic exp tail eps_fc*|sig_c_last|; adding it removes the
    # truncation (the dominant error) and keeps the path short/fast — the residual is the trapezoidal
    # discretization of the post-peak exponential.
    gc_lch = {}
    for lch in (50.0, 100.0, 200.0):
        dd = drive_uniaxial_compression_damaged(mp, np.linspace(0, -0.4, 4000), Gc, lch, As=As)
        epsi = dd["epsi"]
        area = float(np.sum(0.5 * (-dd["sig11"][1:] - dd["sig11"][:-1]) * np.diff(epsi)))  # |sig| d epsi
        tail = (Gc / (fc * lch)) * float(-dd["sig11"][-1])     # eps_fc * |sig_c_last| (analytic exp tail)
        gc_lch[lch] = (area + tail) * lch
    res["C2_gc_lch"] = gc_lch
    res["C2_max_rel_err"] = max(abs(gc_lch[l] / Gc - 1.0) for l in gc_lch)

    # C3 — HONEST FE-visible compression energy (REPORTED, not gated): same CDPM2 damage-only-
    # regularization caveat as tension D3 (un-regularized effective-plasticity dissipation makes the
    # FE-visible total lch-dependent).
    wtot = {}
    for lch in (50.0, 100.0, 200.0):
        dd = drive_uniaxial_compression_damaged(mp, np.linspace(0, -0.15, 4000), Gc, lch, As=As)
        s = -dd["sig11"]; et = -dd["eps11"]
        Wel = 0.5 * float(s[-1]) ** 2 / E
        wtot[lch] = (float(np.sum(0.5 * (s[1:] + s[:-1]) * np.diff(et))) - Wel) * lch
    res["C3_wtot_lch"] = wtot
    res["C3_total_spread"] = (max(wtot.values()) - min(wtot.values())) / Gc

    ok = (res["C0_ok"] and res["C0_eqstrain_ok"] and res["C0b_ok"] and res["C1_peak_err"] < 0.03
          and res["C1_softens"] and res["C1_eff_monotone"] and res["C2_max_rel_err"] < 0.02)
    res["PASS"] = bool(ok)
    if verbose:
        print(f"  E={E} nu={nu} fc={fc} ft={ft} Gc={Gc} As={As}")
        print(f"  C0 alpha_c: tension={res['C0_alpha_tens']:.3e} compression={res['C0_alpha_comp']:.4f}"
              f"  eps_tilde/eps0 on surface: comp={res['C0_eqstrain_comp']:.5f} tens={res['C0_eqstrain_tens']:.5f}")
        print(f"  C0b onset: kappa_p={res['C0b_kp_at_onset']:.4f} (=1)  ok={res['C0b_ok']}")
        print(f"  C1 nominal peak = {res['C1_peak']:.4f} (target fc={fc}) err={res['C1_peak_err']:.2e}"
              f"  eff-monotone={res['C1_eff_monotone']}  softens={res['C1_softens']}")
        print(f"  C2 crack-band softening-law wiring (Gc/lch BY CONSTRUCTION): "
              + "  ".join(f"lch={int(l)}:{gc_lch[l]:.3f}" for l in sorted(gc_lch)) + f"  err={res['C2_max_rel_err']:.2e}")
        print(f"  C3 [REPORTED, not gated] FE-visible TOTAL/crack-area: "
              + "  ".join(f"lch={int(l)}:{wtot[l]:.3f}" for l in sorted(wtot))
              + f"  spread={res['C3_total_spread']:.2f}*Gc  [CDPM2 damage-only; confined x_s leg = P2c gap]")
        print(f"  => P2b GATE {'PASS' if ok else 'FAIL'}")
    return res


# ===========================================================================
# P2c — UNIFIED TENSOR dual damage: the spectral T/C split on a GENERAL effective
# stress + automatic per-step unilateral crack-closure (CDPM2 Eq.1, Grassl 2013).
#
# P2a/P2b validated the two scalar softening laws on separate uniaxial-STRESS drivers.
# P2c fuses them into ONE constitutive update (the shape the C++ nDMaterial wrapper calls):
#   1. effective-stress return map (P1 kernel) -> sig_bar (6-tensor / principal)
#   2. spectral split sig_bar = sig_bar_t + sig_bar_c  (Macaulay on eigenvalues, Eq.1)
#   3. ONE equivalent strain eps_tilde (Eq.37) + alpha_c (Eq.46) drive BOTH histories:
#        tension  kappa_dt  <- FULL eps_tilde         (Eq.43:  d kappa_dt = d eps_tilde)
#        compr.   kappa_dc  <- alpha_c * eps_tilde    (Eq.47:  d kappa_dc = alpha_c d eps_tilde)
#      with kdt1/kdc1 the plastic-strain parts (Eq.44/48, beta_c=1 monotonic) and
#      kdt2/kdc2 the damage-scaled parts (Eq.45/49), all /x_s ductility (Eq.56-57).
#   4. omega_t, omega_c solved implicitly per channel (Eq.52,55; bracketed root, no healing)
#   5. NOMINAL sigma = (1-omega_t) sig_bar_t + (1-omega_c) sig_bar_c   (Eq.1)
#
# UNILATERAL recovery is AUTOMATIC and tier-independent (ADR 4.3 BLOCKING): because the
# split is recomputed from the CONVERGED effective stress EVERY step, a principal that flips
# negative (crack closing) is routed into the (1-omega_c) channel — it is no longer multiplied
# by (1-omega_t), so the cracked stiffness is recovered with NO extra state. The partial-recovery
# knob s_rec * g_close (ADR 4.3) and the dual-projector analytic tangent + beta_c cyclic are P2d.
#
# DRIVE CHOICE (reduces EXACTLY to the gated P2a/P2b): each channel's scalar softening law is
# driven by the EXTREME effective principal of its sign — sig_t_drive = max_i<sig_bar_i>+ ,
# sig_c_drive = max_i<-sig_bar_i>+ . In uniaxial tension/compression these collapse to the single
# axial effective stress P2a/P2b used. The genuinely MULTIAXIAL apportioning (biaxial/triaxial
# peak: extreme-principal vs ||sig_bar_t|| norm) is gated coaxially here and pinned in P2d.
# ===========================================================================
def spectral_split_principal(sig_pr):
    """Macaulay split of principal stresses into tension/compression parts (Eq.1). Returns
    (st, sc) with st = <sig>+ (>=0), sc = <sig>- (<=0), st + sc == sig elementwise."""
    s = np.asarray(sig_pr, float)
    return np.maximum(s, 0.0), np.minimum(s, 0.0)


def apply_damage_principal(sig_pr, wt, wc):
    """Nominal principal stress from the dual-scalar spectral split (Eq.1):
    sig = (1-wt) <sig_bar>+ + (1-wc) <sig_bar>- . Unilateral recovery is automatic — a
    principal < 0 sits in the (1-wc) channel regardless of wt."""
    st, sc = spectral_split_principal(sig_pr)
    return (1.0 - wt) * st + (1.0 - wc) * sc


def damaged_stress_tensor(sig_eff6, wt, wc):
    """Full 6-tensor nominal stress: eigendecompose the effective stress, split its eigenvalues,
    apply (1-wt)/(1-wc), recompose on the SAME eigenvectors. The frame-objective form of
    apply_damage_principal — the eigenvectors carry the rotation."""
    w, V = np.linalg.eigh(voigt_to_mat(sig_eff6))
    sp = apply_damage_principal(w, wt, wc)
    return mat_to_voigt(V @ np.diag(sp) @ V.T)


def _damage_drivers(sig_eff_pr, mp, As):
    """Per-step damage kinematics from the EFFECTIVE principal stress: equivalent strain
    eps_tilde (Eq.37), compressive weight alpha_c (Eq.46), softening ductility x_s (Eq.56-57)."""
    et = equiv_strain_general(sig_eff_pr, mp)                       # Eq.37
    ac = alpha_compression(sig_eff_pr)                             # Eq.46
    sv6 = np.array([sig_eff_pr[0], sig_eff_pr[1], sig_eff_pr[2], 0, 0, 0])
    xi, rho, _, *_ = invariants(sv6)
    sigV = xi / SQRT3
    Rs = (-SQRT6 * sigV / rho) if (sigV <= 0.0 and rho > 1.0e-12) else 0.0   # Eq.57
    xs = 1.0 + (As - 1.0) * Rs                                               # Eq.56
    return et, ac, xs


def drive_damaged_unified(mp, eps11_path, Gf, Gc, lch, As=2.0, sigma3=0.0):
    """UNIFIED dual-damage uniaxial-STRESS driver (lateral mixed control). Default `sigma3=0` holds the
    EFFECTIVE lateral stress at 0 (uniaxial stress); `sigma3>0` holds it at -sigma3 (ACTIVE confinement
    — a small confining pressure keeps the lateral principals clearly compressive, off the sigma_lat=0
    Macaulay kink, and is the STRESS-controlled = cross-platform-robust way to a confined-compression-
    damaged state). Handles tension, compression, AND tension<->compression reversal in one update —
    the spectral split routes each principal to its channel every step (automatic unilateral).
    Returns nominal axial stress + both damage variables + effective stress (for ratio checks)."""
    E, fc, ft, nu = mp["E"], mp["fc"], mp["ft"], mp["nu"]
    eps0 = ft / E
    eps_f = Gf / (ft * lch)
    eps_fc = _eps_fc(mp, Gc, lch)
    eps = np.zeros(3); sig_eff = np.zeros(3); kp = 0.0; el = 0.0
    et_max = 0.0                                          # running max of eps_tilde (Eq.43 history)
    sigt_max = sigc_max = 0.0                             # P2g: monotone running-max effective drive (no heal)
    kdt1 = kdt2 = kdc = kdc1 = kdc2 = 0.0
    eqc = etp = 0.0                                       # B2 compressive equivalent strain + previous eps_tilde
    epl_prev = np.zeros(3)
    out = {k: [] for k in ("eps11", "eps_lat", "sig11", "wt", "wc", "sig_eff", "kp", "epsi_t", "epsi_c")}
    for e11 in eps11_path:
        for _ in range(80):                              # lateral Newton: EFFECTIVE lateral -> -sigma3
            deps = np.array([e11 - eps[0], el - eps[1], el - eps[2]])
            snew, _, _, _, _ = return_map_hardening(_elastic_pred(sig_eff, deps, mp), mp, kp)
            res = 0.5 * (snew[1] + snew[2]) + sigma3        # target EFFECTIVE lateral stress = -sigma3
            if abs(res) < 1.0e-10 * (mp["fc"] + 1.0):
                break
            d = 1.0e-8 * (abs(el) + 1.0e-6)
            deps2 = np.array([e11 - eps[0], (el + d) - eps[1], (el + d) - eps[2]])
            snew2, _, _, _, _ = return_map_hardening(_elastic_pred(sig_eff, deps2, mp), mp, kp)
            Jd = (0.5 * (snew2[1] + snew2[2]) + sigma3 - res) / d
            if abs(Jd) < 1.0e-12:
                Jd = 1.0e-12 if Jd >= 0 else -1.0e-12
            el -= res / Jd
        deps = np.array([e11 - eps[0], el - eps[1], el - eps[2]])
        sig_eff, kp, _, _, _ = return_map_hardening(_elastic_pred(sig_eff, deps, mp), mp, kp)
        eps = np.array([e11, el, el])

        # damage kinematics (frame-invariant; computed from the EFFECTIVE stress)
        et, ac, xs = _damage_drivers(sig_eff, mp, As)
        det_raw = max(et - et_max, 0.0)                   # Eq.43 raw increment d kappa_dt
        above = max(et - max(et_max, eps0), 0.0)          # increment ABOVE the onset eps0 (kappa_p>1)
        loading = det_raw > 0.0 and et > eps0             # damage active <=> past the failure surface
        # plastic principal strain (effective elastic strain removed)
        epl = eps - np.array([(sig_eff[0] - nu * (sig_eff[1] + sig_eff[2])) / E,
                              (sig_eff[1] - nu * (sig_eff[0] + sig_eff[2])) / E,
                              (sig_eff[2] - nu * (sig_eff[0] + sig_eff[1])) / E])
        dnorm_epl = float(np.linalg.norm(epl - epl_prev))
        # coaxial uniaxial-stress path: stress frame = principal axes (V=I), depl principal = epl-epl_prev
        wt_w = tensile_damage_weight(mp, ac, np.array([(epl - epl_prev)[0], (epl - epl_prev)[1],
                                                       (epl - epl_prev)[2], 0.0, 0.0, 0.0]),
                                     sig_eff, np.eye(3))        # P2h ctTemper weight (1 if 'none')
        # Eq.44/45 tensile histories (law-dependent, see _tension_hist_update; 'exp' = the legacy form:
        # kdt2 from the onset eps0, telescoping to max(kappa_dt-eps0,0) at x_s=1 == the P2a driver)
        kdt1, kdt2 = _tension_hist_update(mp, kdt1, kdt2, et, et_max, dnorm_epl, xs, wt_w)
        if _cdrive(mp) == "cdpm2":                        # B2: CDPM2 Eq.47-49 (OOFEM computeDamage)
            kdc, kdc1, kdc2, eqc, etp = _comp_hist_update_cdpm2(mp, kdc, kdc1, kdc2, eqc, etp, et, ac,
                                                                beta_c(sig_eff, kp, mp), dnorm_epl, xs)
        elif loading:
            # kdc2 integrates d kappa_dc/x_s from the onset eps0 (Eq.49); kdc1 takes the FULL plastic-
            # strain increment (Eq.48), matching P2b. (Variable-x_s onset harmonization = P2d.)
            kdc += ac * above                             # Eq.47  d kappa_dc = alpha_c d eps_tilde
            kdc2 += ac * above / xs                       # Eq.49
            bc = beta_c(sig_eff, kp, mp)                  # Eq.50  (P2f) cyclic damage<->plasticity factor
            kdc1 += ac * bc * dnorm_epl / xs              # Eq.48  (full CDPM2 beta_c)
        et_max = max(et_max, et)                          # ALWAYS track the eps_tilde history (Eq.43)
        epl_prev = epl

        # P2i — multiaxial-consistent TENSILE drive E*eps_tilde (Eq.37), gated by a real tensile
        # principal; compressive drive stays the extreme principal (ft-scaled eps_tilde can't onset wc).
        # Reduces to the extreme principal uniaxially (E*eps_tilde == sig_bar_t). See damaged_step_tensor.
        sig_t_drive = E * et if float(np.max(sig_eff)) > 1.0e-6 * ft else 0.0
        sig_c_drive = max(-float(np.min(sig_eff)), 0.0)
        # P2g — MONOTONE (no-heal) cyclic damage: drive each omega with the running MAX of its drive
        # stress (see damaged_step_tensor). On an elastic unload the live drive drops but the max (and the
        # frozen histories) keep omega fixed => no healing; the nominal stress unloads along the secant
        # (1-omega)*sig_bar. Identical to the live drive on monotonic loading (max == live).
        sigt_max = max(sigt_max, sig_t_drive)
        sigc_max = max(sigc_max, sig_c_drive)
        # PHYSICAL FLOOR on the softening drive: only solve omega when the extreme principal of that
        # sign is a REAL stress (> 1e-6 * strength), never on the ~1e-10 MPa lateral-Newton residual.
        # Without it the residual's SIGN spuriously flips wt 0<->1 in pure compression (review-fix).
        wt = _omega_t(mp, kdt1, kdt2, sigt_max, Gf, lch) if (et_max > eps0 and sigt_max > 1.0e-6 * ft) else 0.0
        wc = _omega_c(mp, kdc, kdc1, kdc2, sigc_max, eps_fc)

        sig_nom = apply_damage_principal(sig_eff, wt, wc)            # Eq.1
        for k, v in (("eps11", e11), ("eps_lat", el), ("sig11", sig_nom[0]), ("wt", wt), ("wc", wc),
                     ("sig_eff", sig_eff[0]), ("kp", kp),
                     ("epsi_t", kdt1 + wt * kdt2), ("epsi_c", kdc1 + wc * kdc2)):
            out[k].append(v)
    return {k: np.array(v) for k, v in out.items()}


# ---------------------------------------------------------------------------
# P5 — CONFINED-FIBER view (ADR 4.6): the SAME kernel condensed against a PASSIVE hoop spring, so the
# confinement strength + ductility gain ("Mander by mechanism") EMERGE from the MW cap + non-associated
# dilatancy + ductility measure, with NO pre-baked Mander backbone. Identical to drive_damaged_unified
# except the lateral Newton targets the HOOP residual R = sig_lat_eff(eps_lat) + sig_hoop(eps_lat) = 0
# instead of the free/active target (sigma3=0 / -sigma3). The non-associated dilatancy sets the lateral
# expansion -> mobilizes the hoop tension -> supplies the confining pressure self-consistently.
# ---------------------------------------------------------------------------
def hoop_stress(eps_lat, hoop_K, hoop_fy=1.0e30):
    """Passive circular-hoop spring: tension only (slack in lateral contraction), elastic-perfectly-plastic
    with stiffness hoop_K and yield hoop_fy. sig_hoop>0 is the confining pressure the hoop applies on the
    concrete lateral face (so the concrete's effective lateral stress is -sig_hoop at equilibrium)."""
    if eps_lat <= 0.0:
        return 0.0
    return min(hoop_K * eps_lat, hoop_fy)


def hoop_stiffness(eps_lat, hoop_K, hoop_fy=1.0e30):
    """d sig_hoop / d eps_lat (for the lateral-Newton Jacobian + the condensed tangent): hoop_K below
    yield, 0 once yielded (or slack)."""
    return hoop_K if (eps_lat > 0.0 and hoop_K * eps_lat < hoop_fy) else 0.0


def mander_fcc_ratio(p_over_fc):
    """Mander et al. (1988) confined strength ratio for CIRCULAR hoops (uniform confining pressure f_l=p):
    fcc/fc = -1.254 + 2.254 sqrt(1 + 7.94 p/fc) - 2 p/fc. The empirical target the mechanism reproduces."""
    x = p_over_fc
    return -1.254 + 2.254 * np.sqrt(1.0 + 7.94 * x) - 2.0 * x


def _confined_state0():
    """Initial committed state for the confined-fiber single-step driver (mirrors the kernel State for
    the §4.6 view: 3-principal eps/sig_eff, the lateral guess `el`, and the CDPM2 damage histories)."""
    return dict(eps=np.zeros(3), sig_eff=np.zeros(3), kp=0.0, el=0.0, et_max=0.0,
                sigt_max=0.0, sigc_max=0.0, kdt1=0.0, kdt2=0.0, kdc=0.0, kdc1=0.0, kdc2=0.0,
                epl_prev=np.zeros(3))


def confined_step(st, e11, mp, Gf, Gc, lch, As=2.0, hoop_K=0.0, hoop_fy=1.0e30):
    """ONE confined-fiber step from committed state `st` (the single-step contract the C++ kernel
    driveConfinedFiber reproduces, mirroring damaged_step_tensor for the §4.6 hoop condensation). The
    axial strain `e11` is imposed; the lateral strain `el` (=eps22=eps33) is Newton-solved so the
    EFFECTIVE lateral stress balances the passive hoop: sig_lat_eff(el) + sig_hoop(el) = 0. After the
    plastic return the CDPM2 dual-damage update runs EXACTLY as drive_damaged_unified / damaged_step_tensor
    (P2a-P2i: tensile_damage_weight, beta_c, the monotone sigt/sigc_max no-heal drive, the P2i E*eps_tilde
    tensile drive). Returns (sig_nom_3, p_conf, new_state, diag{wt,wc,sig_eff,kp}). hoop_K=0 => sig_hoop=0
    => the free uniaxial-stress step (drive_damaged_unified sigma3=0). The byte-check (CFIB) drives this."""
    E, fc, ft, nu = mp["E"], mp["fc"], mp["ft"], mp["nu"]
    eps0 = ft / E
    eps_f = Gf / (ft * lch)
    eps_fc = _eps_fc(mp, Gc, lch)
    eps = st["eps"].copy(); sig_eff = st["sig_eff"].copy(); kp = st["kp"]; el = st["el"]
    et_max = st["et_max"]; sigt_max = st["sigt_max"]; sigc_max = st["sigc_max"]
    kdt1 = st["kdt1"]; kdt2 = st["kdt2"]; kdc = st["kdc"]; kdc1 = st["kdc1"]; kdc2 = st["kdc2"]
    epl_prev = st["epl_prev"].copy()
    # DEAD POINTS (review M2: the BeamFiber view had no dead-point treatment; same rule as damaged_step_tensor): decided on
    # the COMMITTED damage. omega_c >= omega_dead (crushed): frozen -- elastic effective stress on the fixed plastic strain,
    # both damages at OMEGA_MAX, nominal (1-OMEGA_MAX) sig_eff, histories and kappa_p as committed. omega_t >= omega_dead
    # (cracked): the tensile PART of the trial effective stress (this fibre is diagonal, so its positive principals) is
    # carried elastically and the return map runs on the compressive remainder; the plastic-strain increment the damage
    # histories see is the compressive return's alone (epl_prev is re-based on the trial).
    om_dead = _omega_dead(mp)
    wt_c, wc_c = st.get("wt", 0.0), st.get("wc", 0.0)
    crushed = wc_c >= om_dead
    cut = (not crushed) and _tension_exhausted(mp, st)   # WP-299 (P-A)
    sig_eff_n, kp_n = sig_eff.copy(), kp

    def _eff(deps):
        """Effective-stress return of the trial from the committed (sig_eff_n, kp_n): -> (sig_eff, kp)."""
        sig_tr = _elastic_pred(sig_eff_n, deps, mp)
        if crushed:
            return sig_tr, kp_n
        if cut:
            sm, kpn, _, _, _ = return_map_hardening(np.minimum(sig_tr, 0.0), mp, kp_n)
            return sm + np.maximum(sig_tr, 0.0), kpn
        s_, kpn, _, _, _ = return_map_hardening(sig_tr, mp, kp_n)
        return s_, kpn

    for _ in range(80):                              # lateral Newton: sig_lat_eff + sig_hoop(el) -> 0
        deps = np.array([e11 - eps[0], el - eps[1], el - eps[2]])
        snew = _eff(deps)[0]
        res = 0.5 * (snew[1] + snew[2]) + hoop_stress(el, hoop_K, hoop_fy)
        if abs(res) < 1.0e-10 * (fc + 1.0):
            break
        d = 1.0e-8 * (abs(el) + 1.0e-6)
        deps2 = np.array([e11 - eps[0], (el + d) - eps[1], (el + d) - eps[2]])
        snew2 = _eff(deps2)[0]
        Jd = (0.5 * (snew2[1] + snew2[2]) + hoop_stress(el + d, hoop_K, hoop_fy) - res) / d
        if abs(Jd) < 1.0e-12:
            Jd = 1.0e-12 if Jd >= 0 else -1.0e-12
        el -= res / Jd
    deps = np.array([e11 - eps[0], el - eps[1], el - eps[2]])
    sig_eff, kp = _eff(deps)
    eps_prev_n = eps
    eps = np.array([e11, el, el])
    if crushed:
        new = dict(st)
        new.update(eps=eps, sig_eff=sig_eff, el=el, wt=OMEGA_MAX, wc=OMEGA_MAX)
        return ((1.0 - OMEGA_MAX) * sig_eff, hoop_stress(el, hoop_K, hoop_fy), new,
                dict(wt=OMEGA_MAX, wc=OMEGA_MAX, sig_eff=sig_eff.copy(), kp=kp))
    if cut:                                          # re-base the plastic-strain reference on the elastic trial
        sig_tr_f = _elastic_pred(sig_eff_n, deps, mp)
        epl_prev = eps - np.array([(sig_tr_f[0] - nu * (sig_tr_f[1] + sig_tr_f[2])) / E,
                                   (sig_tr_f[1] - nu * (sig_tr_f[0] + sig_tr_f[2])) / E,
                                   (sig_tr_f[2] - nu * (sig_tr_f[0] + sig_tr_f[1])) / E])

    et, ac, xs = _damage_drivers(sig_eff, mp, As)
    above = max(et - max(et_max, eps0), 0.0)
    det_raw = max(et - et_max, 0.0)
    loading = det_raw > 0.0 and et > eps0
    epl = eps - np.array([(sig_eff[0] - nu * (sig_eff[1] + sig_eff[2])) / E,
                          (sig_eff[1] - nu * (sig_eff[0] + sig_eff[2])) / E,
                          (sig_eff[2] - nu * (sig_eff[0] + sig_eff[1])) / E])
    dnorm = float(np.linalg.norm(epl - epl_prev))
    wt_w = tensile_damage_weight(mp, ac, np.array([(epl - epl_prev)[0], (epl - epl_prev)[1],
                                                   (epl - epl_prev)[2], 0.0, 0.0, 0.0]),
                                 sig_eff, np.eye(3))
    kdt1, kdt2 = _tension_hist_update(mp, kdt1, kdt2, et, et_max, dnorm, xs, wt_w)
    eqc, etp = st.get("eqc", 0.0), st.get("etp", 0.0)
    if _cdrive(mp) == "cdpm2":                        # B2: CDPM2 Eq.47-49
        kdc, kdc1, kdc2, eqc, etp = _comp_hist_update_cdpm2(mp, kdc, kdc1, kdc2, eqc, etp, et, ac,
                                                            beta_c(sig_eff, kp, mp), dnorm, xs)
    elif loading:
        kdc += ac * above;           kdc2 += ac * above / xs
        kdc1 += ac * beta_c(sig_eff, kp, mp) * dnorm / xs
    et_max = max(et_max, et); epl_prev = epl

    sig_t_drive = E * et if float(np.max(sig_eff)) > 1.0e-6 * ft else 0.0
    sig_c_drive = max(-float(np.min(sig_eff)), 0.0)
    sigt_max = max(sigt_max, sig_t_drive); sigc_max = max(sigc_max, sig_c_drive)
    wt = _omega_t(mp, kdt1, kdt2, sigt_max, Gf, lch) if (et_max > eps0 and sigt_max > 1.0e-6 * ft) else 0.0
    wc = _omega_c(mp, kdc, kdc1, kdc2, sigc_max, eps_fc)
    sig_nom = apply_damage_principal(sig_eff, wt, wc)
    new = dict(eps=eps, sig_eff=sig_eff, kp=kp, el=el, et_max=et_max, sigt_max=sigt_max,
               sigc_max=sigc_max, kdt1=kdt1, kdt2=kdt2, kdc=kdc, kdc1=kdc1, kdc2=kdc2, epl_prev=epl,
               eqc=eqc, etp=etp, wt=wt, wc=wc)
    return sig_nom, hoop_stress(el, hoop_K, hoop_fy), new, dict(wt=wt, wc=wc, sig_eff=sig_eff.copy(), kp=kp)


def drive_confined_fiber(mp, eps11_path, Gf, Gc, lch, As=2.0, hoop_K=0.0, hoop_fy=1.0e30):
    """PASSIVE confined-fiber driver (ADR 4.6). Axial strain eps11 is prescribed (the fiber section); the
    lateral strain eps_lat=eps22=eps33 is Newton-solved so the EFFECTIVE lateral stress balances the hoop
    spring: sig_lat_eff + sig_hoop(eps_lat) = 0. hoop_K=0 reduces EXACTLY to the free uniaxial-stress driver
    (drive_damaged_unified, sigma3=0). Returns the nominal axial stress + the mobilized confining pressure.
    Circular/spiral hoops only (the symmetric eps22=eps33 condensation; rectangular ties are anisotropic)."""
    E, fc, ft, nu = mp["E"], mp["fc"], mp["ft"], mp["nu"]
    eps0 = ft / E
    eps_f = Gf / (ft * lch)
    eps_fc = _eps_fc(mp, Gc, lch)
    eps = np.zeros(3); sig_eff = np.zeros(3); kp = 0.0; el = 0.0
    et_max = 0.0
    sigt_max = sigc_max = 0.0
    kdt1 = kdt2 = kdc = kdc1 = kdc2 = 0.0
    eqc = etp = 0.0                                       # B2
    epl_prev = np.zeros(3)
    out = {k: [] for k in ("eps11", "eps_lat", "sig11", "wc", "p_conf", "sig_eff", "kp")}
    for e11 in eps11_path:
        for _ in range(80):                              # lateral Newton: sig_lat_eff + sig_hoop(el) -> 0
            deps = np.array([e11 - eps[0], el - eps[1], el - eps[2]])
            snew, _, _, _, _ = return_map_hardening(_elastic_pred(sig_eff, deps, mp), mp, kp)
            res = 0.5 * (snew[1] + snew[2]) + hoop_stress(el, hoop_K, hoop_fy)
            if abs(res) < 1.0e-10 * (fc + 1.0):
                break
            d = 1.0e-8 * (abs(el) + 1.0e-6)
            deps2 = np.array([e11 - eps[0], (el + d) - eps[1], (el + d) - eps[2]])
            snew2, _, _, _, _ = return_map_hardening(_elastic_pred(sig_eff, deps2, mp), mp, kp)
            Jd = (0.5 * (snew2[1] + snew2[2]) + hoop_stress(el + d, hoop_K, hoop_fy) - res) / d
            if abs(Jd) < 1.0e-12:
                Jd = 1.0e-12 if Jd >= 0 else -1.0e-12
            el -= res / Jd
        deps = np.array([e11 - eps[0], el - eps[1], el - eps[2]])
        sig_eff, kp, _, _, _ = return_map_hardening(_elastic_pred(sig_eff, deps, mp), mp, kp)
        eps = np.array([e11, el, el])

        et, ac, xs = _damage_drivers(sig_eff, mp, As)
        above = max(et - max(et_max, eps0), 0.0)
        det_raw = max(et - et_max, 0.0)
        loading = det_raw > 0.0 and et > eps0
        epl = eps - np.array([(sig_eff[0] - nu * (sig_eff[1] + sig_eff[2])) / E,
                              (sig_eff[1] - nu * (sig_eff[0] + sig_eff[2])) / E,
                              (sig_eff[2] - nu * (sig_eff[0] + sig_eff[1])) / E])
        dnorm = float(np.linalg.norm(epl - epl_prev))
        wt_w = tensile_damage_weight(mp, ac, np.array([(epl - epl_prev)[0], (epl - epl_prev)[1],
                                                       (epl - epl_prev)[2], 0.0, 0.0, 0.0]),
                                     sig_eff, np.eye(3))
        kdt1, kdt2 = _tension_hist_update(mp, kdt1, kdt2, et, et_max, dnorm, xs, wt_w)
        if _cdrive(mp) == "cdpm2":                    # B2: CDPM2 Eq.47-49
            kdc, kdc1, kdc2, eqc, etp = _comp_hist_update_cdpm2(mp, kdc, kdc1, kdc2, eqc, etp, et, ac,
                                                                beta_c(sig_eff, kp, mp), dnorm, xs)
        elif loading:
            kdc += ac * above;           kdc2 += ac * above / xs
            kdc1 += ac * beta_c(sig_eff, kp, mp) * dnorm / xs
        et_max = max(et_max, et); epl_prev = epl

        sig_t_drive = E * et if float(np.max(sig_eff)) > 1.0e-6 * ft else 0.0
        sig_c_drive = max(-float(np.min(sig_eff)), 0.0)
        sigt_max = max(sigt_max, sig_t_drive); sigc_max = max(sigc_max, sig_c_drive)
        wt = _omega_t(mp, kdt1, kdt2, sigt_max, Gf, lch) if (et_max > eps0 and sigt_max > 1.0e-6 * ft) else 0.0
        wc = _omega_c(mp, kdc, kdc1, kdc2, sigc_max, eps_fc)
        sig_nom = apply_damage_principal(sig_eff, wt, wc)
        for k, v in (("eps11", e11), ("eps_lat", el), ("sig11", sig_nom[0]), ("wc", wc),
                     ("p_conf", hoop_stress(el, hoop_K, hoop_fy)), ("sig_eff", sig_eff[0]), ("kp", kp)):
            out[k].append(v)
    return {k: np.array(v) for k, v in out.items()}


def run_p5_gate(E=30000.0, nu=0.2, fc=30.0, ft=3.0, Gf=0.1, Gc=5.0, As=2.0, verbose=True):
    """P5 — CONFINED-FIBER view ("Mander by mechanism"). F1 reduce-to-plain-1D (hoop_K=0 == the free
    uniaxial-stress driver, BYTE-identical); F2 confined gain emerges (peak strength fcc>fc AND the
    strain-at-peak ductility grow monotonically with a realistic hoop stiffness, with a self-mobilized
    confining pressure p>0); F3 the HEADLINE — fcc/fc matches the Mander circular-hoop formula evaluated
    at the SELF-MOBILIZED pressure p_conf@peak to within 5% for p/fc in [~0.1, 0.2] (the mechanism analog
    of the 3-D active-confinement Gate 2); F4 hoop YIELD caps the mobilized pressure (stirrup yields =>
    bounded confinement)."""
    mp = make_material(E, nu, fc, ft)
    path = np.linspace(0.0, -0.02, 1500)
    res = {}

    # F1 — reduce-to-plain-1D: hoop_K=0 => sig_hoop=0 => the free uniaxial-stress driver, byte-for-byte.
    a = drive_confined_fiber(mp, path, Gf, Gc, lch=50.0, As=As, hoop_K=0.0)
    b = drive_damaged_unified(mp, path, Gf, Gc, lch=50.0, As=As, sigma3=0.0)
    res["F1_reduce_1d"] = float(np.max(np.abs(a["sig11"] - b["sig11"])))

    # F2/F3 — sweep a realistic hoop stiffness; read fcc, eps_peak, the mobilized p, and the Mander target.
    peaks = []                          # (hoop_K, fcc, eps_peak, p_conf@peak, mander fcc)
    for K in (0.0, 1200.0, 2000.0):
        r = drive_confined_fiber(mp, path, Gf, Gc, lch=50.0, As=As, hoop_K=K)
        s = -r["sig11"]; ip = int(np.argmax(s))
        p = float(r["p_conf"][ip])
        peaks.append((K, float(s[ip]), -float(path[ip]), p, fc * mander_fcc_ratio(p / fc)))
    res["F2_peaks"] = peaks
    fccs = [p[1] for p in peaks]; epks = [p[2] for p in peaks]
    res["F2_strength_monotone"] = all(fccs[i + 1] > fccs[i] * 1.001 for i in range(len(fccs) - 1))
    res["F2_ductility_monotone"] = all(epks[i + 1] > epks[i] * 1.001 for i in range(len(epks) - 1))
    # F3: the two confined points (p/fc in the Mander-valid band) match the Mander formula within 5%.
    f3 = []
    for K, fcc, epk, p, mander in peaks:
        if 0.05 < p / fc < 0.25:
            f3.append(abs(fcc - mander) / mander)
    res["F3_mander_relerr"] = max(f3) if f3 else 1.0
    res["F3_npts"] = len(f3)

    # F4 — hoop YIELD caps the mobilized pressure: a low hoop_fy plateaus p_conf below the elastic value.
    r_el = drive_confined_fiber(mp, path, Gf, Gc, lch=50.0, As=As, hoop_K=2000.0)
    r_yl = drive_confined_fiber(mp, path, Gf, Gc, lch=50.0, As=As, hoop_K=2000.0, hoop_fy=3.0)
    res["F4_p_capped"] = float(np.max(r_yl["p_conf"]))
    res["F4_caps_below_elastic"] = float(np.max(r_yl["p_conf"])) <= 3.0 + 1.0e-9 < float(np.max(r_el["p_conf"]))

    # F5 — the single-step primitive confined_step (the C++ kernel byte-check contract) reproduces the
    # full-path drive_confined_fiber EXACTLY when looped over the same axial path (so the CFIB fixture,
    # which dumps a committed state + one confined_step, is a faithful slice of the validated driver).
    Kf5 = 1200.0
    full = drive_confined_fiber(mp, path, Gf, Gc, lch=50.0, As=As, hoop_K=Kf5)
    stp = _confined_state0(); s11 = []
    for e11 in path:
        sig_nom, _p, stp, _d = confined_step(stp, e11, mp, Gf, Gc, lch=50.0, As=As, hoop_K=Kf5)
        s11.append(sig_nom[0])
    res["F5_step_eq_path"] = float(np.max(np.abs(np.asarray(s11) - full["sig11"])))

    ok = (res["F1_reduce_1d"] < 1.0e-9
          and res["F2_strength_monotone"] and res["F2_ductility_monotone"]
          and res["F3_npts"] >= 1 and res["F3_mander_relerr"] < 0.05
          and res["F4_caps_below_elastic"]
          and res["F5_step_eq_path"] < 1.0e-12)
    res["PASS"] = bool(ok)
    if verbose:
        print(f"  F1 reduce-to-plain-1D       max|dsig11| = {res['F1_reduce_1d']:.2e}   (< 1e-9, hoop_K=0)")
        for K, fcc, epk, p, mander in peaks:
            print(f"  F2 hoop_K={K:7.0f}  fcc/fc={fcc / fc:.3f}  eps_peak={epk:.4f}  p/fc={p / fc:.3f}"
                  f"  mander fcc/fc={mander / fc:.3f}")
        print(f"  F3 Mander-by-mechanism      max rel err = {res['F3_mander_relerr']:.3e} over {res['F3_npts']} pts  (< 5%)")
        print(f"  F4 hoop-yield caps pressure p_max={res['F4_p_capped']:.3f}  ({'ok' if res['F4_caps_below_elastic'] else 'FAIL'})")
        print(f"  F5 confined_step==path      max|dsig11| = {res['F5_step_eq_path']:.2e}   (< 1e-12, byte-faithful primitive)")
        print(f"  => P5 GATE {'PASS' if ok else 'FAIL'}")
    return res


def run_p2c_gate(E=30000.0, nu=0.2, fc=30.0, ft=3.0, Gf=0.1, Gc=5.0, As=2.0, verbose=True):
    mp = make_material(E, nu, fc, ft)
    res = {}

    # DT0: the pure-kinematics identities the unified update rests on.
    #   - spectral split is a partition: st + sc == sig, st>=0>=sc
    #   - apply_damage with wt=wc=0 is the identity (no damage => effective stress unchanged)
    sp = np.array([5.0, -2.0, -7.0])
    st, sc = spectral_split_principal(sp)
    res["DT0_split_partition"] = float(np.max(np.abs((st + sc) - sp)))
    res["DT0_identity"] = float(np.max(np.abs(apply_damage_principal(sp, 0.0, 0.0) - sp)))
    # DT0c: the UNILATERAL routing mechanism, tested DIRECTLY (the sharp check the path-level DT3
    # cannot make — under reversal the driver floors wt to 0 once all principals are compressive).
    # A high tensile damage wt=0.95 must leave the COMPRESSIVE principals scaled by (1-wc) ONLY
    # (wt-invariant = the crack closes), and the tensile principal scaled by (1-wt).
    mixed = np.array([-5.0, -1.0, 2.0])
    expect = np.array([0.8 * -5.0, 0.8 * -1.0, 0.05 * 2.0])           # (1-0.2)*compr, (1-0.95)*tens
    res["DT0_unilateral"] = float(np.max(np.abs(apply_damage_principal(mixed, 0.95, 0.2) - expect)))
    wt_invar = apply_damage_principal(mixed, 0.95, 0.2)[:2]
    wt_invar2 = apply_damage_principal(mixed, 0.10, 0.2)[:2]          # change wt only
    res["DT0_compr_wt_invariant"] = float(np.max(np.abs(wt_invar - wt_invar2)))   # compressive entries unchanged
    # DT0d: the physical FLOOR — pure monotonic compression must NOT spuriously activate tensile
    # damage off the ~1e-10 MPa lateral-Newton residual (review-fix; was wt->1, mask-hidden behind
    # the compressive channel). Mirror: pure tension must not activate wc.
    dpc = drive_damaged_unified(mp, np.linspace(0, -0.05, 1500), Gf, Gc, 50.0, As)
    dpt = drive_damaged_unified(mp, np.linspace(0, 0.004, 1500), Gf, Gc, 50.0, As)
    res["DT0_pure_compression_wt"] = float(np.max(dpc["wt"]))         # ~0
    res["DT0_pure_tension_wc"] = float(np.max(dpt["wc"]))             # ~0

    # DT1: REDUCE-TO-P2a — pure uniaxial tension. The unified driver's nominal stress + wt must be
    # byte-identical to the validated tensile-only driver (same crack-band eps_f, same softening).
    lch = 50.0
    du = drive_damaged_unified(mp, np.linspace(0, 0.008, 3000), Gf, Gc, lch, As)
    da = drive_uniaxial_tension_damaged(mp, np.linspace(0, 0.008, 3000), Gf, lch)
    res["DT1_sig_maxdiff"] = float(np.max(np.abs(du["sig11"] - da["sig11"])))
    res["DT1_wt_maxdiff"] = float(np.max(np.abs(du["wt"] - da["wt"])))
    res["DT1_peak"] = float(np.max(du["sig11"]))
    res["DT1_peak_err"] = abs(res["DT1_peak"] / ft - 1.0)

    # DT2: REDUCE-TO-P2b — pure uniaxial compression vs the validated compressive-only driver.
    duc = drive_damaged_unified(mp, np.linspace(0, -0.15, 4000), Gf, Gc, lch, As)
    db = drive_uniaxial_compression_damaged(mp, np.linspace(0, -0.15, 4000), Gc, lch, As=As)
    res["DT2_sig_maxdiff"] = float(np.max(np.abs(duc["sig11"] - db["sig11"])))
    res["DT2_wc_maxdiff"] = float(np.max(np.abs(duc["wc"] - db["wc"])))
    res["DT2_peak"] = float(-np.min(duc["sig11"]))
    res["DT2_peak_err"] = abs(res["DT2_peak"] / fc - 1.0)

    # DT3: UNILATERAL crack-closure at the PATH level — load tension into softening (wt->1), reverse
    # through 0 into compression, confirm the nominal compressive branch recovers full stiffness
    # (nominal/effective -> 1). NOTE (review-fix, honest): once the reversal makes ALL principals
    # compressive the driver floors wt to 0, so in this window the recovery is the per-step RE-SPLIT
    # routing the (now-compressive) axial principal into the (1-wc~0) channel. The wt-INVARIANT
    # closed-crack mechanism itself (a compressive principal carried by (1-wc) regardless of a LIVE
    # wt) is tested directly + unconditionally by DT0_unilateral above; DT3 is the end-to-end check.
    path = np.concatenate([np.linspace(0, 0.006, 600),       # tension to deep softening
                           np.linspace(0.006, -0.012, 1200)])  # reverse into compression
    dr = drive_damaged_unified(mp, path, Gf, Gc, lch, As)
    safe = np.where(dr["sig_eff"] == 0.0, 1.0, dr["sig_eff"])
    ratio = dr["sig11"] / safe                              # nominal/effective = (1-omega) on the live channel
    ten = dr["sig_eff"] > 0.01 * ft
    comp_early = (dr["sig_eff"] < -0.02 * fc) & (dr["wc"] < 1.0e-3)   # real compression, pre-compression-damage
    res["DT3_wt_peak"] = float(np.max(dr["wt"]))
    res["DT3_min_ratio_tension"] = float(np.min(ratio[ten])) if ten.any() else 1.0       # << 1 (damaged)
    res["DT3_recovery_ratio"] = float(np.max(ratio[comp_early])) if comp_early.any() else 0.0  # ~1 (recovered)
    res["DT3_recovered"] = bool(res["DT3_min_ratio_tension"] < 0.5 and res["DT3_recovery_ratio"] > 0.98
                                and res["DT3_wt_peak"] > 0.8)

    # DT4: FRAME OBJECTIVITY of the damaged stress — rotate a damaged tensor state by Q, the nominal
    # stress rotates by Q (the spectral recompose carries the eigenvectors; wt/wc are invariant).
    sig_eff6 = np.array([4.0, -1.5, -6.0, 0.8, -0.3, 0.5])    # an arbitrary off-axis effective state
    wt0, wc0 = 0.6, 0.25
    th = 0.7
    Q = np.array([[np.cos(th), -np.sin(th), 0.0], [np.sin(th), np.cos(th), 0.0], [0.0, 0.0, 1.0]])
    base = voigt_to_mat(damaged_stress_tensor(sig_eff6, wt0, wc0))
    rot_in = mat_to_voigt(Q @ voigt_to_mat(sig_eff6) @ Q.T)
    got = voigt_to_mat(damaged_stress_tensor(rot_in, wt0, wc0))
    nrm = lambda A: float(np.sqrt(np.sum(A * A)))
    res["DT4_objectivity"] = nrm(got - Q @ base @ Q.T) / nrm(base)

    # DT5 [DIAGNOSTIC, REPORTED not gated] — compression->tension damage COUPLING. Per CDPM2 Eq.43 the
    # tensile history kappa_dt tracks the FULL equivalent strain (no (1-alpha_c) factor), so a
    # compression excursion accumulates kappa_dt1/kdt2 and PRE-DAMAGES a subsequent tension reload. In
    # this MONOTONIC slice (beta_c=1, no tensile/compressive plastic-strain projection) that coupling
    # is un-tempered, so compression-then-tension currently loses ALL tensile strength. The honest
    # tempering (the cyclic beta_c transition Eq.50 + the alpha_t-weighting question — literal CDPM2 vs
    # a tensile-plastic-strain projection) is the P2f cyclic increment. Reported so the limitation is
    # tracked, NOT gated (the monotonic tension/compression responses DT1/DT2 are correct).
    cpath = np.concatenate([np.linspace(0, -0.01, 800), np.linspace(-0.01, 0.004, 800)])
    dcyc = drive_damaged_unified(mp, cpath, Gf, Gc, lch, As)
    res["DT5_tension_after_compression_peak"] = float(np.max(dcyc["sig11"][800:]))   # ~0 today (vs ft fresh)

    # DT1 (tension) telescopes EXACTLY to the P2a driver (x_s=1 => clamped kdt2 == max(kdt-eps0,0)).
    # DT2 (compression) matches P2b up to ONE onset-crossing step (the kdc2 sliver between the last
    # sub-eps0 eps_tilde and eps0; P2b doesn't clamp it) => a tight non-zero floor, vanishing under
    # step refinement. Stress diffs are in MPa (fc=30), so 1e-3 is ~3e-5 relative.
    ok = (res["DT0_split_partition"] < 1.0e-14 and res["DT0_identity"] < 1.0e-14
          and res["DT0_unilateral"] < 1.0e-14 and res["DT0_compr_wt_invariant"] < 1.0e-14
          and res["DT0_pure_compression_wt"] < 1.0e-6 and res["DT0_pure_tension_wc"] < 1.0e-6
          and res["DT1_sig_maxdiff"] < 1.0e-7 and res["DT1_wt_maxdiff"] < 1.0e-7
          and res["DT1_peak_err"] < 0.02
          and res["DT2_sig_maxdiff"] < 1.0e-2 and res["DT2_wc_maxdiff"] < 1.0e-2
          and res["DT2_peak_err"] < 0.03
          and res["DT3_recovered"]
          and res["DT4_objectivity"] < 1.0e-9)
    res["PASS"] = bool(ok)
    if verbose:
        print(f"  E={E} nu={nu} fc={fc} ft={ft} Gf={Gf} Gc={Gc} As={As}")
        print(f"  DT0 split partition={res['DT0_split_partition']:.1e}  wt=wc=0 identity={res['DT0_identity']:.1e}"
              f"  unilateral(compr wt-invariant)={res['DT0_unilateral']:.1e}/{res['DT0_compr_wt_invariant']:.1e}"
              f"  pure-compr wt={res['DT0_pure_compression_wt']:.2e} pure-tens wc={res['DT0_pure_tension_wc']:.2e}")
        print(f"  DT1 reduce->P2a (tension): sig maxdiff={res['DT1_sig_maxdiff']:.2e}"
              f"  wt maxdiff={res['DT1_wt_maxdiff']:.2e}  peak={res['DT1_peak']:.3f} (ft={ft})")
        print(f"  DT2 reduce->P2b (compression): sig maxdiff={res['DT2_sig_maxdiff']:.2e}"
              f"  wc maxdiff={res['DT2_wc_maxdiff']:.2e}  peak={res['DT2_peak']:.3f} (fc={fc})")
        print(f"  DT3 unilateral: wt_peak={res['DT3_wt_peak']:.3f}  tension nom/eff(min)={res['DT3_min_ratio_tension']:.3f}"
              f"  early-compression nom/eff(recovery)={res['DT3_recovery_ratio']:.3f}  recovered={res['DT3_recovered']}")
        print(f"  DT4 frame objectivity (rotated damaged stress) = {res['DT4_objectivity']:.2e}")
        print(f"  DT5 [DIAGNOSTIC] tension-after-compression peak = {res['DT5_tension_after_compression_peak']:.3f}"
              f" (fresh ft={ft}; ~0 = un-tempered CDPM2 T/C coupling, P2f beta_c/alpha_t task)")
        print(f"  => P2c GATE {'PASS' if ok else 'FAIL'}")
    return res


# ===========================================================================
# P2d — the SINGLE-STEP tensor damaged update (what the C++ setTrialStrain mirrors) + its
# numerical DAMAGED CONSISTENT TANGENT (the reference the C++ analytic dual-projector tangent
# is FD-checked against — exactly the P1-tangent slice pattern: oracle = numerical, C++ = analytic).
#
# The path drivers above carry their state in locals; here it is an explicit committed `state` dict
# so a single update can be perturbed for the tangent (fixed committed state, vary the strain
# increment) and chained step-by-step (== the path driver, gate TD0). The damaged consistent tangent
#   dsigma/deps = (1-w_t) dsig_t/deps + (1-w_c) dsig_c/deps  -  sig_t (x) dw_t/deps  -  sig_c (x) dw_c/deps
# is the full dual-projector operator (ADR 4.3 [MAJOR]); its ANALYTIC form (spectral projector
# derivatives dP_T/dsig + the implicit-omega chain rule) is the C++ deliverable. Here it is the
# central difference of `damaged_step_tensor` — the honest reference + the gates that characterize it
# (degraded, INDEFINITE on softening => the Tier-2 IMPL-EX motivation, non-symmetric, frame-objective,
# finite across a reversal AND an eigenvalue-crossing).
# ===========================================================================
def make_damage_state(mp):
    """Committed state for the single-step tensor damaged update (all tensors Voigt {00,11,22,01,12,02},
    tensor shear convention). sigt_max/sigc_max (P2g) are the MONOTONE running maxima of the per-channel
    effective drive stress — they make omega_t/omega_c monotone (no healing on elastic unload)."""
    return dict(sig_bar=np.zeros(6), kp=0.0, eps=np.zeros(6),
                et_max=0.0, kdt1=0.0, kdt2=0.0, kdc=0.0, kdc1=0.0, kdc2=0.0,
                sigt_max=0.0, sigc_max=0.0)


def _plastic_strain6(sig_bar6, eps6, mp):
    """Plastic strain tensor eps_p = eps - C^-1 : sig_bar (tensor Voigt). Generalizes the principal
    compliance the path drivers use; off-diagonal handled via the tensor elastic C."""
    return np.asarray(eps6, float) - np.linalg.solve(elastic_C(mp), np.asarray(sig_bar6, float))


def _dl_beta(mp, dt):
    """Duvaut-Lions relaxation factor beta = dt/(eta+dt) (ADR 4.4). Returns 1.0 (=> inviscid, the
    Tier-1 path BYTE-for-byte) whenever eta<=0 OR dt<=0 — so eta=0 is byte-identical AND a missing
    time increment (static / no pseudo-time) safely falls back to the inviscid return rather than the
    elastic limit beta->0. The viscous regime needs BOTH a positive viscosity and a positive dt."""
    eta = mp.get("eta", 0.0)
    if eta > 0.0 and dt > 0.0:
        return dt / (eta + dt)
    return 1.0


OMEGA_DEAD = 0.998     # default dead-point threshold on the committed damage (mp["omega_dead"]); >= 1 disables


def _tension_exhausted(mp, state):
    """WP-299 (ADR-297 D1, variant P-A; mirror of the kernel tensionExhausted): the cut on the plastic flow switches on once the
    softening law is exhausted -- omega_t >= omega_dead AND ((1 - omega_t) sigt_max <= (1 - omega_dead) ft or omega_t at
    the cap OMEGA_MAX)."""
    om = _omega_dead(mp)
    wt = state.get("wt", 0.0)
    return wt >= om and (wt >= OMEGA_MAX or (1.0 - wt) * state.get("sigt_max", 0.0) <= (1.0 - om) * mp["ft"])


def _omega_dead(mp):
    return float(mp.get("omega_dead", OMEGA_DEAD))


def _tension_split_trial(state, deps6, mp):
    """Spectral split of the elastic trial sig_tr = sig_bar + C:deps of a tension-dead point (omega_t >= omega_dead):
    returns (sig_plus, sig_minus, state_rebased) where sig_plus/sig_minus are the tensile/compressive spectral parts of
    sig_tr and state_rebased is the committed state re-based on the TRIAL (sig_bar = sig_tr, eps = the new strain), so a
    zero-increment update of it sees a plastic-strain increment made of the compressive return alone."""
    sig_tr = elastic_pred_tensor(state["sig_bar"], deps6, mp)
    w, V = np.linalg.eigh(voigt_to_mat(sig_tr))
    plus = mat_to_voigt(V @ np.diag(np.maximum(w, 0.0)) @ V.T)
    minus = mat_to_voigt(V @ np.diag(np.minimum(w, 0.0)) @ V.T)
    st = dict(state)
    st.update(sig_bar=sig_tr, eps=state["eps"] + np.asarray(deps6, float))
    return plus, minus, st


def damaged_step_tensor(state, deps6, mp, Gf, Gc, lch, As=2.0, dt=0.0):
    """ONE constitutive update: committed `state` + strain increment `deps6` -> (nominal sigma[6],
    NEW state, diagnostics). Pure (does not mutate `state`). Identical kinematics to
    drive_damaged_unified (gate TD0), lifted to a general 6-strain via the spectral split.

    Duvaut-Lions viscoplasticity (ADR 4.4, applied at the PLASTIC/effective-stress level): with
    `mp["eta"]>0` and `dt>0` the inviscid effective return `sig_bar` and its hardening variable `kp`
    are RELAXED toward the elastic trial by `beta=dt/(eta+dt)`:
        sig_bar <- (1-beta) sig_tr + beta sig_bar_inviscid ,  kp <- (1-beta) kp_n + beta kp_inviscid
    (the Simo-Hughes closed form: beta->1 as eta->0 recovers the inviscid return EXACTLY; beta->0 as
    eta->inf freezes the elastic trial). Damage is then computed from the RELAXED effective stress, so
    the implied plastic strain (and thus the damage drivers) shrink consistently with the relaxation."""
    E, fc, ft = mp["E"], mp["fc"], mp["ft"]
    eps0 = ft / E
    eps_f = Gf / (ft * lch)
    eps_fc = _eps_fc(mp, Gc, lch)
    deps6 = np.asarray(deps6, float)
    # DEAD POINTS (WP concrete3d-hang-diagnosis #877 follow-up, owner decision 2026-09-28). Without this kappa_p and sig_bar
    # run away on a point that has already lost its strength (K&R: kappa_p 3.4e4, sig_bar 813 MPa at fc = 24; G5 band:
    # kappa_p 3.2e4, 779 MPa at omega_t = 0.9993) until the return map cannot integrate them, and the nominal residual
    # (1-omega)*sig_bar is a spurious fraction of ft. Decided on the COMMITTED damage, threshold mp["omega_dead"]
    # (default OMEGA_DEAD = 0.998, i.e. a residual strength fraction of 2e-3; >= 1 disables):
    #   * omega_c >= omega_dead (crushed): STRICT FREEZE -- kappa_p, the plastic strain and every damage history frozen, the
    #     effective stress purely ELASTIC on the frozen plastic strain (sig_bar + C:deps, zero again when the strain returns
    #     to eps_p, no return map can fail), nominal (1-OMEGA_MAX)*sig_bar (both damages go to the floor OMEGA_MAX and stay
    #     there), kernel tangent (1-OMEGA_MAX)*C.
    #   * omega_t >= omega_dead (crack fully open): TENSION CUTOFF ON THE PLASTIC FLOW -- the tensile spectral part of the
    #     trial effective stress is carried ELASTICALLY (no flow, no kappa_p growth from tension, back to zero at eps_p on
    #     unloading) and the ordinary return map runs on the compressive remainder only (a cracked point keeps its
    #     compressive strut: plasticity, hardening, omega_c). Realised by re-basing the committed state on the trial
    #     (sig_bar = sig_tr, eps = new strain) and a zero increment, so the plastic-strain increment seen by the damage
    #     histories is the compressive return's alone. (Absorbing the tension into the plastic strain was measured and
    #     rejected: the permanent strain locks a full-stiffness compression in on unloading.)
    om_dead = _omega_dead(mp)
    wt_c, wc_c = state.get("wt", 0.0), state.get("wc", 0.0)
    if wc_c >= om_dead:
        # the point is dead in every direction: both damages go to the floor OMEGA_MAX and stay there. (Freezing at the
        # COMMITTED damage instead -- review #877 minor 2 -- was measured and rejected: the residual (1-omega) sig_bar then
        # grows with the elastic sig_bar and the Gc-calibration gate goes 62 % off. The nominal drop at the freeze is at most
        # (1-omega_dead)*|sig_bar| = 2e-3 |sig_bar|.)
        sig_bar_d = elastic_pred_tensor(state["sig_bar"], deps6, mp)
        new_state = dict(state)
        new_state.update(sig_bar=sig_bar_d, eps=state["eps"] + deps6, wt=OMEGA_MAX, wc=OMEGA_MAX)
        return (1.0 - OMEGA_MAX) * sig_bar_d, new_state, dict(wt=OMEGA_MAX, wc=OMEGA_MAX, plastic=False, conv=True, dead=True)
    if _tension_exhausted(mp, state):                    # WP-299 (P-A)
        sig_plus, sig_minus, state = _tension_split_trial(state, deps6, mp)
        deps6 = np.zeros(6)
        sig_bar_m, kp_new, plastic, conv = return_map_tensor(sig_minus, deps6, mp, state["kp"])
        sig_bar = sig_plus + sig_bar_m
    else:
        sig_bar, kp_new, plastic, conv = return_map_tensor(state["sig_bar"], deps6, mp, state["kp"])
    beta = _dl_beta(mp, dt)
    if beta < 1.0:                                        # Duvaut-Lions: relax toward the inviscid return
        sig_tr = elastic_pred_tensor(state["sig_bar"], deps6, mp)
        sig_bar = (1.0 - beta) * sig_tr + beta * sig_bar
        kp_new = (1.0 - beta) * state["kp"] + beta * kp_new
    eps_new = state["eps"] + deps6
    w, V = np.linalg.eigh(voigt_to_mat(sig_bar))          # effective principal stresses (ascending)
    et, ac, xs = _damage_drivers(w, mp, As)
    # plastic-strain increment (TENSOR Frobenius norm; reduces to the principal norm when coaxial)
    depl = _plastic_strain6(sig_bar, eps_new, mp) - _plastic_strain6(state["sig_bar"], state["eps"], mp)
    dnorm_epl = float(np.sqrt(np.sum(voigt_to_mat(depl) ** 2)))
    et_max = state["et_max"]
    det_raw = max(et - et_max, 0.0)
    above = max(et - max(et_max, eps0), 0.0)
    loading = det_raw > 0.0 and et > eps0
    kdt1, kdt2 = state["kdt1"], state["kdt2"]
    kdc, kdc1, kdc2 = state["kdc"], state["kdc1"], state["kdc2"]
    wt_w = tensile_damage_weight(mp, ac, depl, w, V)         # P2h ctTemper weight (1 if 'none')
    wc_w = compressive_damage_weight(mp, depl, w, V)         # PV20 tcTemper weight (1 if 'none')
    kdt1, kdt2 = _tension_hist_update(mp, kdt1, kdt2, et, et_max, dnorm_epl, xs, wt_w)   # Eq.44/45
    eqc, etp = state.get("eqc", 0.0), state.get("etp", 0.0)
    if _cdrive(mp) == "cdpm2":                            # B2: CDPM2 Eq.47-49
        etc = compressive_equiv_strain(mp, w, et)          # PV20 tcTemper: eps_tilde of <sig_bar>- ('none': et)
        kdc, kdc1, kdc2, eqc, etp = _comp_hist_update_cdpm2(mp, kdc, kdc1, kdc2, eqc, etp, etc, ac,
                                                            beta_c(w, kp_new, mp), dnorm_epl * wc_w, xs)
    elif loading:                                         # same accumulation as drive_damaged_unified
        kdc += ac * above
        kdc2 += ac * above / xs
        kdc1 += ac * beta_c(w, kp_new, mp) * dnorm_epl * wc_w / xs   # Eq.48 (full CDPM2 beta_c, Eq.50, P2f)
    et_max = max(et_max, et)
    # P2i — multiaxial-consistent TENSILE drive: E*eps_tilde (Eq.37 equivalent strain) instead of the
    # extreme tensile principal, GATED by the presence of a real tensile principal. In uniaxial tension
    # E*eps_tilde == sig_bar_t so it reduces to the extreme principal; in biaxial/triaxial tension
    # eps_tilde folds in ALL tensile principals (E*eps_tilde > the extreme principal) => damage onsets at
    # a lower per-principal stress (the CDPM2-consistent tensile envelope, Eq.37). The COMPRESSIVE drive
    # stays the extreme principal: eps_tilde is ft-scaled (== eps0 on ANY failure surface), so E*eps_tilde
    # can never reach fc and would NEVER onset wc. The tension gate keeps the tensile history clean in
    # pure/dominant compression (wt affects the stress only through the positive-part split anyway).
    # USER decision 2026-06-21 ([[LadrunoConcrete3D_dev_handoff]] §0).
    sig_t_drive = E * et if float(np.max(w)) > 1.0e-6 * ft else 0.0
    sig_c_drive = max(-float(np.min(w)), 0.0)
    # P2g — MONOTONE (no-heal) cyclic damage. Drive each omega with the running MAXIMUM of its effective
    # drive stress, not the live value. The histories kd*1/kd*2 are already monotone (they accumulate only
    # when loading), so the live drive is the ONLY non-monotone input to the bracketed omega-solve: on an
    # elastic UNLOAD the drive drops while the histories are frozen, and F(0)=drive-f*exp(-kd1/eps_f) goes
    # <=0 => the solve relaxes omega back ("heals", the F4 diagnostic). The running max freezes omega on
    # unload (no heal; the nominal stress then unloads along the damage secant (1-omega)*sig_bar) and is
    # BYTE-IDENTICAL on any monotonic path (max == live), so DT1/DT2 reduce-to-P2a/P2b still hold. This is
    # the CDPM2 statement that omega = omega(kappa_d) is a function of the monotone history only.
    sigt_max = max(state.get("sigt_max", 0.0), sig_t_drive)
    sigc_max = max(state.get("sigc_max", 0.0), sig_c_drive)
    # physical floor (see drive_damaged_unified): no omega-solve on a numerical-residual stress
    wt = _omega_t(mp, kdt1, kdt2, sigt_max, Gf, lch) if (et_max > eps0 and sigt_max > 1.0e-6 * ft) else 0.0
    wc = _omega_c(mp, kdc, kdc1, kdc2, sigc_max, eps_fc)
    sig_nom = mat_to_voigt(V @ np.diag(apply_damage_principal(w, wt, wc)) @ V.T)   # Eq.1, recompose
    new_state = dict(sig_bar=sig_bar, kp=kp_new, eps=eps_new, et_max=et_max,
                     kdt1=kdt1, kdt2=kdt2, kdc=kdc, kdc1=kdc1, kdc2=kdc2,
                     sigt_max=sigt_max, sigc_max=sigc_max, eqc=eqc, etp=etp, wt=wt, wc=wc)
    return sig_nom, new_state, dict(wt=wt, wc=wc, plastic=plastic, conv=conv)


def damaged_consistent_tangent(state, deps6, mp, Gf, Gc, lch, As=2.0, rel_step=1.0e-6, dt=0.0):
    """Numerical algorithmic tangent dsigma/deps (6x6) of the damaged update by central difference,
    at fixed COMMITTED state (the algorithmic operator the global Newton consumes). `dt` forwards the
    Duvaut-Lions relaxation (beta is constant in deps, so the FD picks up the blended effective tangent)."""
    base = mp["fc"] / mp["E"]
    C = np.zeros((6, 6))
    mp_leg = mp
    if mp.get("subincr_mode", "det") != "adaptive" and int(mp.get("max_subincr", 0)) > 0             and state.get("wt", 0.0) < _omega_dead(mp) and state.get("wc", 0.0) < _omega_dead(mp):
        # the deterministic map is discontinuous where n = ceil(f_tr/c) changes: pin the CENTRAL evaluation's n on both
        # FD legs (dead points take their own path; their n follows the remainder, left unpinned here)
        mp_leg = dict(mp, subincr_force_n=det_pieces(state["sig_bar"], np.asarray(deps6, float), mp, state["kp"]))
    for j in range(6):
        d = rel_step * (abs(deps6[j]) + base)
        dp = np.array(deps6, float); dp[j] += d
        dm = np.array(deps6, float); dm[j] -= d
        sp, _, _ = damaged_step_tensor(state, dp, mp_leg, Gf, Gc, lch, As, dt=dt)
        sm, _, _ = damaged_step_tensor(state, dm, mp_leg, Gf, Gc, lch, As, dt=dt)
        C[:, j] = (sp - sm) / (2.0 * d)
    return C


def _advance_damaged(state, eps_path6, mp, Gf, Gc, lch, As=2.0):
    """Chain damaged_step_tensor along a prescribed list of TOTAL strain tensors; return the state +
    the per-step (sigma, wt, wc). Used to build committed softening/reversal states for the tangent."""
    sig, wt, wc = [], [], []
    for eps_t in eps_path6:
        deps = np.asarray(eps_t, float) - state["eps"]
        s, state, info = damaged_step_tensor(state, deps, mp, Gf, Gc, lch, As)
        sig.append(s); wt.append(info["wt"]); wc.append(info["wc"])
    return state, np.array(sig), np.array(wt), np.array(wc)


def run_p2d_gate(E=30000.0, nu=0.2, fc=30.0, ft=3.0, Gf=0.1, Gc=5.0, As=2.0, verbose=True):
    mp = make_material(E, nu, fc, ft)
    nrm = lambda A: float(np.sqrt(np.sum(A * A)))
    res = {}
    lch = 50.0

    # TD0: the single-step tensor update == the validated P2c path driver. Feed the unified driver's
    # OWN (axial, lateral) strain history through damaged_step_tensor step-by-step and match sig11.
    du = drive_damaged_unified(mp, np.linspace(0, 0.008, 1500), Gf, Gc, lch, As)
    st = make_damage_state(mp)
    # the path driver has no dead-point logic (it is the P2c reference), so the equivalence is checked with the
    # dead-point treatment disabled (omega_dead = 2); the treatment itself is gated by the dead-point tests
    mp_td0 = dict(mp, omega_dead=2.0)
    sig_step = []
    for i in range(len(du["eps11"])):
        eps_i = np.array([du["eps11"][i], du["eps_lat"][i], du["eps_lat"][i], 0.0, 0.0, 0.0])
        s, st, _ = damaged_step_tensor(st, eps_i - st["eps"], mp_td0, Gf, Gc, lch, As)
        sig_step.append(s[0])
    res["TD0_tension_maxdiff"] = float(np.max(np.abs(np.array(sig_step) - du["sig11"])))
    duc = drive_damaged_unified(mp, np.linspace(0, -0.12, 2000), Gf, Gc, lch, As)
    st = make_damage_state(mp); sigc_step = []
    for i in range(len(duc["eps11"])):
        eps_i = np.array([duc["eps11"][i], duc["eps_lat"][i], duc["eps_lat"][i], 0.0, 0.0, 0.0])
        s, st, _ = damaged_step_tensor(st, eps_i - st["eps"], mp, Gf, Gc, lch, As)
        sigc_step.append(s[0])
    res["TD0_compression_maxdiff"] = float(np.max(np.abs(np.array(sigc_step) - duc["sig11"])))

    # TD1: with NO damage (w=0) the damaged tangent is the P1 EFFECTIVE consistent tangent.
    #   (a) tiny elastic step -> elastic C; (b) a plastic-but-pre-peak step (kappa_p<1, w=0) -> the
    #   effective P1 tangent (consistent_tangent on the same trial). Confirms the (1-w) factor and the
    #   -sig (x) dw rank-update both vanish before onset.
    st0 = make_damage_state(mp)
    Cel = elastic_C(mp)
    C_el = damaged_consistent_tangent(st0, np.array([-1.0e-6, 0, 0, 0, 0, 0]), mp, Gf, Gc, lch, As)
    res["TD1a_elastic_err"] = nrm(C_el - Cel) / nrm(Cel)
    deps_pp = np.array([-9.0e-4, 2.0e-4, 2.0e-4, 0.0, 0.0, 0.0])        # plastic, pre-peak (kp<1)
    _, _, info_pp = damaged_step_tensor(st0, deps_pp, mp, Gf, Gc, lch, As)
    res["TD1b_predamage"] = bool(info_pp["wt"] == 0.0 and info_pp["wc"] == 0.0 and info_pp["plastic"])
    C_dmg_pp = damaged_consistent_tangent(st0, deps_pp, mp, Gf, Gc, lch, As)
    C_eff_pp = consistent_tangent(np.zeros(6), deps_pp, mp, 0.0, hardening=True)
    res["TD1b_match_effective"] = nrm(C_dmg_pp - C_eff_pp) / nrm(C_eff_pp)

    # TD2: in the SOFTENING regime the damaged tangent is DEGRADED and INDEFINITE. Drive a prescribed
    # uniaxial-STRAIN tension path just past the nominal peak, freeze that committed state, take the
    # axial tangent for a further tension increment: C[0,0] < 0 (snap-back) and lambda_min(sym C) < 0.
    path = [np.array([e, 0, 0, 0, 0, 0]) for e in np.linspace(0, 6.0e-4, 400)]
    sstate, sig_path, wt_path, _ = _advance_damaged(make_damage_state(mp), path, mp, Gf, Gc, lch, As)
    ipk = int(np.argmax(sig_path[:, 0]))
    res["TD2_softening_reached"] = bool(wt_path[-1] > 0.5 and sig_path[-1, 0] < sig_path[ipk, 0])
    # rebuild the committed state at a post-peak point (2/3 into the softening tail)
    isoft = (ipk + len(path)) // 2 + (len(path) - ipk) // 6
    sstate2, _, wt2, _ = _advance_damaged(make_damage_state(mp), path[:isoft], mp, Gf, Gc, lch, As)
    C_soft = damaged_consistent_tangent(sstate2, np.array([2.0e-7, 0, 0, 0, 0, 0]), mp, Gf, Gc, lch, As)
    res["TD2_wt_at_state"] = float(wt2[-1])
    res["TD2_axial_tangent"] = float(C_soft[0, 0])
    sym = 0.5 * (C_soft + C_soft.T)
    res["TD2_min_eig_sym"] = float(np.min(np.linalg.eigvalsh(sym)))
    res["TD2_degraded_indefinite"] = bool(C_soft[0, 0] < 0.0 and res["TD2_min_eig_sym"] < 0.0)

    # TD3: NON-symmetric — a damaged, sheared, non-associated state. Both the non-associated plastic
    # flow AND the -sig (x) dw damage rank-update break symmetry => unsymmetric solver (ADR 4.4).
    mp_na = make_material(E, nu, fc, ft, Df=0.3)
    st_sh = make_damage_state(mp_na)
    pre = [np.array([e, -0.2 * e, -0.2 * e, 0.3 * e, 0, 0]) for e in np.linspace(0, 5.0e-4, 300)]
    st_sh, _, wts, _ = _advance_damaged(st_sh, pre, mp_na, Gf, Gc, lch, As)
    C_sh = damaged_consistent_tangent(st_sh, np.array([3.0e-6, -0.6e-6, -0.6e-6, 0.9e-6, 0, 0]),
                                      mp_na, Gf, Gc, lch, As)
    res["TD3_wt"] = float(wts[-1])
    res["TD3_asym"] = nrm(C_sh - C_sh.T) / nrm(C_sh)

    # TD4: frame objectivity of the UPDATE (state + increment rotated by Q -> stress rotates by Q).
    # Exercises the histories (invariant) + the spectral recompose under a non-trivial committed state.
    base_state = make_damage_state(mp)
    bp = [np.array([e, -0.1 * e, 0.05 * e, 0.2 * e, -0.1 * e, 0.05 * e]) for e in np.linspace(0, 4.0e-4, 200)]
    base_state, _, _, _ = _advance_damaged(base_state, bp, mp, Gf, Gc, lch, As)
    deps_o = np.array([2.0e-6, -0.5e-6, 0.3e-6, 0.4e-6, -0.2e-6, 0.1e-6])
    s_base, _, _ = damaged_step_tensor(base_state, deps_o, mp, Gf, Gc, lch, As)
    th = 0.6
    Q = np.array([[np.cos(th), -np.sin(th), 0.0], [np.sin(th), np.cos(th), 0.0], [0.0, 0.0, 1.0]])
    rot_state = dict(base_state)
    rot_state["sig_bar"] = mat_to_voigt(Q @ voigt_to_mat(base_state["sig_bar"]) @ Q.T)
    rot_state["eps"] = mat_to_voigt(Q @ voigt_to_mat(base_state["eps"]) @ Q.T)
    deps_rot = mat_to_voigt(Q @ voigt_to_mat(deps_o) @ Q.T)
    s_rot, _, _ = damaged_step_tensor(rot_state, deps_rot, mp, Gf, Gc, lch, As)
    res["TD4_objectivity"] = nrm(voigt_to_mat(s_rot) - Q @ voigt_to_mat(s_base) @ Q.T) / nrm(voigt_to_mat(s_base))

    # TD5: the HARD cases stay finite (no NaN / blow-up). (i) load REVERSAL — committed state is
    # tension-damaged (wt high), tangent for a COMPRESSION increment (the (1-wt) channel switches off,
    # the (1-wc) channel switches on). (ii) near-DEGENERATE eigenvalues (sig_bar ~ hydrostatic) where
    # the analytic dP_T/dsig term is singular — the numerical tangent must still be finite (the C++
    # analytic tangent must regularize the eigenvalue-crossing or accept Tier-2 drops; ADR 4.3 [MAJOR]).
    rev_state, _, wt_rev, _ = _advance_damaged(make_damage_state(mp),
                                               [np.array([e, 0, 0, 0, 0, 0]) for e in np.linspace(0, 5.0e-4, 300)],
                                               mp, Gf, Gc, lch, As)
    C_rev = damaged_consistent_tangent(rev_state, np.array([-2.0e-6, 0, 0, 0, 0, 0]), mp, Gf, Gc, lch, As)
    res["TD5_reversal_wt"] = float(wt_rev[-1])
    res["TD5_reversal_finite"] = bool(np.all(np.isfinite(C_rev)) and nrm(C_rev) < 1.0e3 * nrm(Cel))
    deg_state = make_damage_state(mp)
    deg_state["sig_bar"] = np.array([2.0, 2.0, 2.0 + 1.0e-7, 0.0, 0.0, 0.0])     # near-triple eigenvalue
    C_deg = damaged_consistent_tangent(deg_state, np.array([1.0e-6, 1.0e-6, -2.0e-6, 0, 0, 0]), mp, Gf, Gc, lch, As)
    res["TD5_degenerate_finite"] = bool(np.all(np.isfinite(C_deg)))

    # TD0 tension is exact (1e-14); the compression residual (~5e-9 MPa, ~2e-10 relative to fc) is the
    # eigendecompose route (return_map_tensor) vs the direct principal path driver accumulated over the
    # long deep-compression path — numerically "the same stress", with a platform-robust floor for the
    # LAPACK eigensolver. The genuine physics-equivalence is the tension leg + TD1's tangent reductions.
    ok = (res["TD0_tension_maxdiff"] < 1.0e-9 and res["TD0_compression_maxdiff"] < 1.0e-6
          and res["TD1a_elastic_err"] < 1.0e-6
          and res["TD1b_predamage"] and res["TD1b_match_effective"] < 1.0e-6
          and res["TD2_softening_reached"] and res["TD2_degraded_indefinite"]
          and res["TD3_wt"] > 0.05 and res["TD3_asym"] > 1.0e-2
          and res["TD4_objectivity"] < 1.0e-9
          and res["TD5_reversal_finite"] and res["TD5_degenerate_finite"])
    res["PASS"] = bool(ok)
    if verbose:
        print(f"  E={E} nu={nu} fc={fc} ft={ft} Gf={Gf} Gc={Gc} As={As}")
        print(f"  TD0 single-step==path-driver: tension={res['TD0_tension_maxdiff']:.2e}"
              f"  compression={res['TD0_compression_maxdiff']:.2e}")
        print(f"  TD1a elastic tangent == C_el = {res['TD1a_elastic_err']:.2e}")
        print(f"  TD1b pre-damage (w=0,plastic)={res['TD1b_predamage']}  tangent==P1 effective:"
              f" {res['TD1b_match_effective']:.2e}")
        print(f"  TD2 softening: wt@state={res['TD2_wt_at_state']:.3f}  C[0,0]={res['TD2_axial_tangent']:.1f}"
              f"  lambda_min(sym)={res['TD2_min_eig_sym']:.1f}  degraded+indefinite={res['TD2_degraded_indefinite']}")
        print(f"  TD3 non-symmetric (Df=0.3, damaged, shear): wt={res['TD3_wt']:.3f}"
              f"  ||C-C^T||/||C||={res['TD3_asym']:.3e}")
        print(f"  TD4 frame objectivity of the update = {res['TD4_objectivity']:.2e}")
        print(f"  TD5 reversal finite (wt={res['TD5_reversal_wt']:.2f})={res['TD5_reversal_finite']}"
              f"  near-degenerate-eig finite={res['TD5_degenerate_finite']}")
        print(f"  => P2d GATE {'PASS' if ok else 'FAIL'}")
    return res


# ===========================================================================
# P2e — the ANALYTIC dual-projector DAMAGED CONSISTENT TANGENT (the C++ deliverable), FD-verified
# against the P2d numerical reference (`damaged_consistent_tangent`). Structure (ADR 4.3 [MAJOR]):
#     dsigma/deps = D_dam : C_eff  -  sig_t (x) dw_t/deps  -  sig_c (x) dw_c/deps
#   * C_eff = the P1 EFFECTIVE consistent tangent dsig_bar/deps (numerical here; ANALYTIC in the C++
#     kernel #249). P2e adds the analytic DAMAGE linearization on top.
#   * D_dam = the spectral derivative of the per-principal damaged stress with omega FROZEN
#     (de Souza Neto Box A.6 isotropic tensor-function derivative; the same machinery as the P1
#     spectral tangent). This IS the (1-w_t)dsig_t/deps + (1-w_c)dsig_c/deps dual-projector secant.
#   * dw_t/deps, dw_c/deps via the implicit-function theorem on the bracketed omega-solve, chained
#     through the histories. The scalar sub-gradients d(eps_tilde)/dsig, d(x_s)/dsig, d(alpha_c)/dsig
#     are ISOLATED scalar micro-FDs (the LadrunoJ2/P1 "Lode directional gradient by micro-FD" pattern);
#     d(lambda_extreme)/dsig is the analytic eigenprojection; d||deps_p||/deps is closed form.
#
# KEY non-smooth point (NOT a bug): at sigma_lat = 0 (uniaxial-STRESS compression) the lateral
# eigenvalues sit on the Macaulay kink, so the central-difference tangent crosses into tension and
# disagrees with the analytic subgradient by O(w_c-w_t) on the ~zero-stress lateral directions. The
# analytic tangent returns a VALID subgradient (the committed-sign side); the gate verifies it at
# smooth states (eigenvalues bounded from 0) and characterizes the kink on the loaded component only.
# ===========================================================================
_TENSOR_W6 = np.array([1.0, 1.0, 1.0, 2.0, 2.0, 2.0])   # double-contraction weights, tensor-shear Voigt


def ddot6(a, b):
    """Tensor double contraction A:B for symmetric tensors in Voigt {00,11,22,01,12,02} (tensor shear)."""
    a = np.asarray(a, float); b = np.asarray(b, float)
    return float(a[0]*b[0] + a[1]*b[1] + a[2]*b[2] + 2.0*(a[3]*b[3] + a[4]*b[4] + a[5]*b[5]))


def isotropic_tangent(lam, V, yv, ypv, tol=1.0e-8):
    """6x6 derivative dY/dX of an isotropic symmetric-tensor function Y = sum_a y(lam_a) E_a, given the
    eigenvalues `lam`, eigenvectors `V` (columns), and the per-eigenvalue values `yv`=y(lam_a) and
    `ypv`=y'(lam_a). de Souza Neto Box A.6 operational form:
        (dY/dX : S) = sum_a ypv_a (E_a:S) E_a + sum_{a!=b} G_ab E_a S E_b,
        G_ab = (yv_a - yv_b)/(lam_a - lam_b)   (-> ypv_a as lam_b -> lam_a, l'Hopital)."""
    E = [np.outer(V[:, a], V[:, a]) for a in range(3)]

    def apply(S):
        out = np.zeros((3, 3))
        for a in range(3):
            out += ypv[a] * np.sum(E[a] * S) * E[a]
        for a in range(3):
            for b in range(3):
                if a == b:
                    continue
                dl = lam[a] - lam[b]
                G = ypv[a] if abs(dl) < tol else (yv[a] - yv[b]) / dl
                out += G * (E[a] @ S @ E[b])
        return out

    D = np.zeros((6, 6))
    for j in range(6):
        Sj = np.zeros(6); Sj[j] = 1.0
        D[:, j] = mat_to_voigt(apply(voigt_to_mat(Sj)))
    return D


def _dscalar_dsig(fn, sig6, h):
    """Isolated micro-FD gradient d(fn)/d(sig) of a scalar-of-stress function (per Voigt component). h is the
    caller's scaled step, _DRIVER_FD_REL * _driver_stress_scale (mirror of the kernel dscalarDsig; no default:
    the former absolute h = 1e-6 was right in MPa only, apeGmsh #2639)."""
    g = np.zeros(6)
    for k in range(6):
        dp = np.array(sig6, float); dp[k] += h
        dm = np.array(sig6, float); dm[k] -= h
        g[k] = (fn(dp) - fn(dm)) / (2.0 * h)
    return g


# the hydrostatic-axis test and the one driver-gradient FD step (on and off the axis), relative to the stress scale
# S = max(ft, max|lam|) (mirror of the kernel AXIS_RHO_REL / DRIVER_FD_REL / driverStressScale, which justify the
# constants; an absolute 1e-12 test and a 1e-6 step held only in MPa: apeGmsh #2621 F2 review r2 and #2639)
_AXIS_RHO_REL, _DRIVER_FD_REL = 1.0e-13, 1.0e-6


def _driver_stress_scale(lam, mp):
    return max(float(mp["ft"]), float(np.max(np.abs(lam))))


def _dscalar_dsig_axis(fn, sig6, h):
    """The same gradient ON THE HYDROSTATIC AXIS (rho_bar == 0; mirror of the kernel dscalarDsigAxis, apeGmsh #2621).
    The damage drivers are cones there (+h e_k and -h e_k sit on different meridians), so the per-component central FD
    averages two different slopes into a spurious hydrostatic gradient. Only the derivative along the axis exists:
    g_k = (1/3) d/dp fn(sig + p I) on the three normal slots, 0 on the shears (exact for the apex return).
    h is the caller's scaled step (1e-6 S)."""
    dp = np.array(sig6, float); dp[:3] += h
    dm = np.array(sig6, float); dm[:3] -= h
    d = (fn(dp) - fn(dm)) / (2.0 * h)
    return np.array([d / 3.0, d / 3.0, d / 3.0, 0.0, 0.0, 0.0])


def compressive_damage_weight_grad(mp, depl6, w, V):
    """Closed-form gradients (gs = d w_c/d sig_bar6 with depl held, gd = d w_c/d depl6 with sig_bar held, per Voigt
    component) of compressive_damage_weight (#2621 F2, mirror of the kernel). ||Phi P Phi||^2 = tr(S M S M) with
    S = sum_a tc_phi(w_a)^2 E_a an isotropic tensor function: d/d sig_bar = its Box A.6 derivative, d/dM = 2 S M S."""
    gs, gd = np.zeros(6), np.zeros(6)
    if mp.get("tc_temper", "none") != "proj" or float(np.max(w)) <= TC_DEAD * mp["ft"]:
        return gs, gd
    M = voigt_to_mat(depl6)
    n2 = float(np.sum(M * M))
    if n2 <= 1.0e-300:
        return gs, gd
    band = (TC_BAND - TC_DEAD) * mp["ft"]
    v = 1.0 - (np.asarray(w, float) - TC_DEAD * mp["ft"]) / band
    phi = _tc_phi(mp, w)
    dphi = np.where((v > 0.0) & (v < 1.0), -1.0 / band, 0.0)
    psi, dpsi = phi * phi, 2.0 * phi * dphi
    S = V @ np.diag(psi) @ V.T
    SM = S @ M
    p2 = float(np.trace(SM @ SM))
    if not p2 > 0.0:
        return gs, gd
    q = np.sqrt(p2) / np.sqrt(n2)
    gd = q * _TENSOR_W6 * (mat_to_voigt(SM @ S) / p2 - np.asarray(depl6, float) / n2)
    Dpsi = isotropic_tangent(w, V, psi, dpsi)
    gs = q * (Dpsi.T @ (_TENSOR_W6 * mat_to_voigt(M @ SM))) / p2
    return gs, gd


def tensile_damage_weight_grad(mp, depl6, w, V):
    """Closed-form gradients of tensile_damage_weight 'proj' (#2621 F2, mirror of the kernel): d/dM = sum_a 2 P_aa E_a
    over the tensile directions; d/d sig_bar through the eigenvectors, dP_aa = 2 sum_{c!=a} P_ca (v_c . dsig v_a) /
    (w_a - w_c); a (numerically) repeated pair is skipped."""
    gs, gd = np.zeros(6), np.zeros(6)
    if mp.get("ct_temper", "none") != "proj":
        return gs, gd
    M = voigt_to_mat(depl6)
    n2 = float(np.sum(M * M))
    if n2 <= 1.0e-300:
        return gs, gd
    floor = 1.0e-6 * mp["ft"]
    P = V.T @ M @ V
    T = [a for a in range(3) if w[a] > floor]
    tens = sum(P[a, a] ** 2 for a in T)
    if not tens > 0.0:
        return gs, gd
    q = np.sqrt(tens) / np.sqrt(n2)
    R = sum(2.0 * P[a, a] * np.outer(V[:, a], V[:, a]) for a in T)
    gd = q * _TENSOR_W6 * (mat_to_voigt(R) / (2.0 * tens) - np.asarray(depl6, float) / n2)
    tol = 1.0e-9 * (mp["fc"] + 1.0)
    dt6 = np.zeros(6)
    for a in T:
        for c in range(3):
            if c == a or abs(w[a] - w[c]) <= tol:
                continue
            sym = mat_to_voigt(np.outer(V[:, c], V[:, a]) + np.outer(V[:, a], V[:, c])) * np.array([0.5, 0.5, 0.5, 1, 1, 1])
            dt6 += 4.0 * P[a, a] * P[c, a] * sym / (w[a] - w[c])
    gs = q * dt6 / (2.0 * tens)
    return gs, gd


def damaged_tangent_analytic(state, deps6, mp, Gf, Gc, lch, As=2.0, dt=0.0, ceff_rel_step=1.0e-6):
    """ANALYTIC dual-projector damaged consistent tangent (6x6). Recomputes the same step as
    `damaged_step_tensor` (so it is self-contained) and assembles D_dam:C_eff - sig_t(x)dw_t -
    sig_c(x)dw_c. FD-verified against `damaged_consistent_tangent` at smooth states (run_p2e_gate).

    Duvaut-Lions (ADR 4.4): with `mp["eta"]>0` and `dt>0` the effective stress is relaxed exactly as in
    `damaged_step_tensor`, and the effective consistent tangent blends `C_eff <- (1-beta)C_elastic +
    beta C_eff_inviscid` (since beta is constant in deps and sig_tr is linear in deps). The damage
    linearization then chains through the RELAXED effective stress and its blended tangent automatically.

    The effective tangent C_eff and d kp/d eps are themselves a central FD of the return map (consistent_tangent_kp,
    relative step `ceff_rel_step`, 1e-6 by default), so this "analytic" damaged tangent carries that FD's error:
    ~1e-6 relative on far-compressive states at the default step (C6 path 0, apeGmsh #2621), ~2e-7 at 1e-5."""
    E, fc, ft = mp["E"], mp["fc"], mp["ft"]
    eps0 = ft / E
    eps_f = Gf / (ft * lch)
    eps_fc = _eps_fc(mp, Gc, lch)
    deps6 = np.asarray(deps6, float)
    om_dead = _omega_dead(mp)
    wt_c, wc_c = state.get("wt", 0.0), state.get("wc", 0.0)
    if wc_c >= om_dead:
        # crushed (see damaged_step_tensor): tangent = the floored (1-OMEGA_MAX) * elastic operator
        return _OMEGA_TAN_FLOOR * elastic_C(mp)
    if _tension_exhausted(mp, state):                    # WP-299 (P-A)
        # tension cutoff on the plastic flow: the tangent of the split step is taken by central difference of the update
        return damaged_consistent_tangent(state, deps6, mp, Gf, Gc, lch, As, dt=dt)
    sig_bar, kp_new, plastic, conv = return_map_tensor(state["sig_bar"], deps6, mp, state["kp"])
    beta = _dl_beta(mp, dt)
    if beta < 1.0:                                        # relax the effective stress + kp (mirror the update)
        sig_tr = elastic_pred_tensor(state["sig_bar"], deps6, mp)
        sig_bar = (1.0 - beta) * sig_tr + beta * sig_bar
        kp_new = (1.0 - beta) * state["kp"] + beta * kp_new
    eps_new = state["eps"] + deps6
    lam, V = np.linalg.eigh(voigt_to_mat(sig_bar))
    et, ac, xs = _damage_drivers(lam, mp, As)
    depl = _plastic_strain6(sig_bar, eps_new, mp) - _plastic_strain6(state["sig_bar"], state["eps"], mp)
    dnorm = float(np.sqrt(ddot6(depl, depl)))
    et_max = state["et_max"]
    det_raw = max(et - et_max, 0.0)
    above = max(et - max(et_max, eps0), 0.0)
    loading = det_raw > 0.0 and et > eps0
    kdt1, kdt2 = state["kdt1"], state["kdt2"]
    kdc, kdc1, kdc2 = state["kdc"], state["kdc1"], state["kdc2"]
    bc = beta_c(lam, kp_new, mp)                          # Eq.50 (P2f): scales the kdc1 plastic part
    wt_w = tensile_damage_weight(mp, ac, depl, lam, V)    # P2h ctTemper weight
    wc_w = compressive_damage_weight(mp, depl, lam, V)    # PV20 tcTemper weight (1 if 'none')
    dnc = dnorm * wc_w                                    # kdc1 plastic measure (== dnorm for 'none')
    etc = compressive_equiv_strain(mp, lam, et)           # kdc drive (== et for 'none')
    kdt1, kdt2 = _tension_hist_update(mp, kdt1, kdt2, et, et_max, dnorm, xs, wt_w)
    bilin = _tlaw(mp) == "bilinear"
    cdc = _cdrive(mp) == "cdpm2"
    kdc_n, eqc_n, etp_n = kdc, state.get("eqc", 0.0), state.get("etp", 0.0)
    if cdc:                                               # B2: CDPM2 Eq.47-49
        kdc, kdc1, kdc2, eqc_new, _ = _comp_hist_update_cdpm2(mp, kdc, kdc1, kdc2, eqc_n, etp_n, etc, ac, bc,
                                                              dnc, xs)
        c_adv = eqc_new > kdc_n
    elif loading:
        kdc += ac * above; kdc2 += ac * above / xs; kdc1 += ac * bc * dnc / xs
    et_max2 = max(et_max, et)
    Dt = E * et if float(np.max(lam)) > 1.0e-6 * ft else 0.0   # P2i: E*eps_tilde tensile drive (Eq.37)
    Dc = max(-float(np.min(lam)), 0.0)                          # compressive drive: extreme principal
    # P2g — MONOTONE drive (mirror damaged_step_tensor). Solve omega against the running max, and mark
    # whether each channel is ADVANCING its max (== loading). On UNLOAD (live drive < committed max) the
    # drive is frozen AND the histories are frozen, so d(omega)/d(eps)=0 and the tangent collapses to the
    # damage SECANT D_dam:C_eff (SPD) — the well-conditioned unloading branch. During loading max == live
    # and the channel advances, so the tangent is byte-identical to the pre-P2g analytic tangent (the P2e
    # gates are unaffected).
    sigt_max = max(state.get("sigt_max", 0.0), Dt)
    sigc_max = max(state.get("sigc_max", 0.0), Dc)
    t_loading = Dt >= state.get("sigt_max", 0.0)          # live tensile drive at/above the committed max
    c_loading = Dc >= state.get("sigc_max", 0.0)
    # SAME physical floor as damaged_step_tensor (keeps the analytic tangent's omega == the update's)
    wt = _omega_t(mp, kdt1, kdt2, sigt_max, Gf, lch) if (et_max2 > eps0 and sigt_max > 1.0e-6 * ft) else 0.0
    wc = _omega_c(mp, kdc, kdc1, kdc2, sigc_max, eps_fc)

    Ceff, dkp_deps = consistent_tangent_kp(state["sig_bar"], deps6, mp, state["kp"], hardening=True,
                                           rel_step=ceff_rel_step)
    if beta < 1.0:                                        # Duvaut-Lions blended effective tangent
        Ceff = (1.0 - beta) * elastic_C(mp) + beta * Ceff
        dkp_deps = beta * dkp_deps                        # kp = (1-beta) kp_n + beta kp

    # D_dam: spectral derivative of the per-principal damage with omega FROZEN
    # residual TANGENT stiffness (mirror of the kernel OMEGA_TAN_FLOOR): (1-omega) >= 1e-6 in the tangent only
    # — the bilinear law reaches omega_t = 1 exactly, which made every tensile direction stiffness-free
    # (singular global system). The stress is untouched.
    kT, kC = max(1.0 - wt, _OMEGA_TAN_FLOOR), max(1.0 - wc, _OMEGA_TAN_FLOOR)
    yv = [kT * max(lam[a], 0.0) + kC * min(lam[a], 0.0) for a in range(3)]
    ypv = [kT if lam[a] > 0.0 else kC for a in range(3)]
    Ddam = isotropic_tangent(lam, V, yv, ypv)
    sig_t = mat_to_voigt(V @ np.diag(np.maximum(lam, 0.0)) @ V.T)
    sig_c = mat_to_voigt(V @ np.diag(np.minimum(lam, 0.0)) @ V.T)
    C = Ddam @ Ceff

    # chain-rule pieces (each a 6-vector d(.)/deps)
    Cinv = np.linalg.inv(elastic_C(mp))
    depl_deps = np.eye(6) - Cinv @ Ceff                                  # d(eps_p)/d(eps)
    # on the hydrostatic axis (rho_bar == 0, the beta_c guard) the drivers are cones: gradient along the axis (#2621)
    _, rb_ax, *_ = invariants(np.array([lam[0], lam[1], lam[2], 0.0, 0.0, 0.0]))
    s_drv = _driver_stress_scale(lam, mp)
    h_drv = _DRIVER_FD_REL * s_drv                                     # relative step on and off the axis (#2639)
    _gfd = _dscalar_dsig_axis if rb_ax <= _AXIS_RHO_REL * s_drv else _dscalar_dsig
    _grad = lambda fn, s6: _gfd(fn, s6, h_drv)
    det_deps = Ceff.T @ _grad(lambda s: equiv_strain_general(np.linalg.eigvalsh(voigt_to_mat(s)), mp), sig_bar)
    dxs_deps = Ceff.T @ _grad(lambda s: _damage_drivers(np.linalg.eigvalsh(voigt_to_mat(s)), mp, As)[2], sig_bar)
    dac_deps = Ceff.T @ _grad(lambda s: alpha_compression(np.linalg.eigvalsh(voigt_to_mat(s))), sig_bar)
    Emax = np.outer(V[:, 2], V[:, 2]); Emin = np.outer(V[:, 0], V[:, 0])  # eigh ascending
    # d(drive_max)/d(eps): the live eigenprojection ONLY while the channel advances its running max
    # (P2g); frozen (zero) on unload so the -sig(x)d(omega) rank-update vanishes => secant tangent.
    # P2i: d(E*eps_tilde)/d(eps) = E * d(eps_tilde)/d(eps) = E * det_deps (the equiv-strain gradient
    # already assembled below), REPLACING the extreme-principal eigenprojection (Emax) for the tensile
    # channel. The compressive channel keeps the extreme-principal eigenprojection (Emin).
    dDt_deps = E * det_deps if (Dt > 0.0 and t_loading) else np.zeros(6)
    dDc_deps = -(Ceff.T @ (_TENSOR_W6 * mat_to_voigt(Emin))) if (Dc > 0.0 and c_loading) else np.zeros(6)
    dnorm_deps = (depl_deps.T @ (_TENSOR_W6 * depl)) / dnorm if dnorm > 1.0e-14 else np.zeros(6)
    # d(beta_c)/d(eps), CLOSED FORM (#2621 F2; mirror of the kernel): beta_c = ft qh2(kp) sqrt(2/3) / (rho_bar
    # sqrt(1+2Df^2)), clamped to [0,1], 1 on the hydrostatic axis. d rho_bar/d sig6 = W6 s6 / rho_bar (per Voigt
    # component), qh2(kp) chains through dkp_deps (the effective map's own d kp/d eps). Replaces the composite
    # micro-FD THROUGH the return map (which crossed sub-step piece-count changes). Only under compressive loading.
    dbc_deps = np.zeros(6)
    need_bc = (c_adv and eqc_new > eps0) if cdc else loading
    if need_bc and bc > 0.0:
        _, rb, *_ = invariants(np.array([lam[0], lam[1], lam[2], 0.0, 0.0, 0.0]))
        if rb > 1.0e-12:
            q2 = qh2(kp_new, mp["Hp"])
            raw = ft * q2 * np.sqrt(2.0 / 3.0) / (rb * np.sqrt(1.0 + 2.0 * mp["Df"] ** 2))
            if raw < 1.0:
                dev = np.array(sig_bar, float).copy(); dev[:3] -= np.sum(dev[:3]) / 3.0
                g = -raw / (rb * rb) * _TENSOR_W6 * dev
                dbc_deps = Ceff.T @ g + raw * (_dqh2(kp_new, mp["Hp"]) / q2) * dkp_deps

    # d(w_t)/d(eps) for the ctTemper modes (P2h): 'none' -> 0 (unchanged tangent); 'alphat' -> -d(alpha_c)/deps
    # (analytic, reuses dac_deps); 'proj' -> the closed-form weight gradient (F2) chained through Ceff and
    # depl_deps. Only under loading.
    mode = mp.get("ct_temper", "none")
    dwt_w_deps = np.zeros(6)
    t_adv = (det_raw > 0.0) if bilin else loading         # the tensile history advances this step
    if t_adv and mode == "alphat":
        dwt_w_deps = -dac_deps
    elif t_adv and mode == "proj":
        gs, gd = tensile_damage_weight_grad(mp, depl, lam, V)
        dwt_w_deps = Ceff.T @ gs + depl_deps.T @ gd

    # PV20 tcTemper 'proj': d(dnorm * w_c)/d(eps) (the closed-form weight gradient, F2) and d(eps_tilde_c)/d(eps).
    # 'none' -> dnc_deps == dnorm_deps, detc_deps == det_deps.
    dnc_deps, detc_deps = dnorm_deps, det_deps
    if mp.get("tc_temper", "none") == "proj" and float(np.max(lam)) > TC_DEAD * ft:
        gs, gd = compressive_damage_weight_grad(mp, depl, lam, V)
        dwcw = Ceff.T @ gs + depl_deps.T @ gd
        dnc_deps = wc_w * dnorm_deps + dnorm * dwcw

        def _etc_of(s_):
            ev = np.linalg.eigvalsh(voigt_to_mat(s_))
            return compressive_equiv_strain(mp, ev, equiv_strain_general(ev, mp))

        detc_deps = Ceff.T @ _grad(_etc_of, sig_bar)

    if bilin:
        # literal Eq.45/44: kdt2 += w det_raw/xs (history advancing), kdt1 += w frac dnorm/xs (past onset)
        if det_raw > 0.0:
            dkdt2 = wt_w * (det_deps / xs - det_raw * dxs_deps / xs**2) + (det_raw / xs) * dwt_w_deps
            if et > eps0:
                frac = 1.0 if et_max >= eps0 else (et - eps0) / det_raw
                dfrac = np.zeros(6) if et_max >= eps0 else ((eps0 - et_max) / det_raw**2) * det_deps
                dkdt1 = wt_w * (frac * dnorm_deps / xs + dnorm * dfrac / xs - frac * dnorm * dxs_deps / xs**2) \
                    + (frac * dnorm / xs) * dwt_w_deps
            else:
                dkdt1 = np.zeros(6)
        else:
            dkdt2 = dkdt1 = np.zeros(6)
    if loading:
        if not bilin:
            # kdt2 = w_t * above / xs ; kdt1 = w_t * dnorm / xs  (Eq.45/44 with the ctTemper weight) => product rule
            dkdt2 = wt_w * (det_deps / xs - above * dxs_deps / xs**2) + (above / xs) * dwt_w_deps
            dkdt1 = wt_w * (dnorm_deps / xs - dnorm * dxs_deps / xs**2) + (dnorm / xs) * dwt_w_deps
        dkdc2 = (dac_deps * above + ac * det_deps) / xs - ac * above * dxs_deps / xs**2
        # kdc1 = ac * bc * dnorm / xs  (Eq.48 with beta_c) => product rule over ac, bc, dnorm, xs
        dkdc1 = (dac_deps * bc * dnc + ac * dbc_deps * dnc + ac * bc * dnc_deps) / xs \
            - ac * bc * dnc * dxs_deps / xs**2
    else:
        if not bilin:
            dkdt2 = dkdt1 = np.zeros(6)
        dkdc2 = dkdc1 = np.zeros(6)
    if cdc:
        # B2: kappa_dc = eqc_n + ac (et - etp_n) while advancing; kdc2 += d/xs; kdc1 += ac bc frac dnorm/xs
        dkdc = dkdc2 = dkdc1 = np.zeros(6)
        if c_adv:
            dkdc = ac * detc_deps + (etc - etp_n) * dac_deps
            dd = eqc_new - kdc_n
            dkdc2 = dkdc / xs - dd * dxs_deps / xs**2
            if eqc_new > eps0:
                cross = kdc_n < eps0
                frac = (eqc_new - eps0) / dd if cross else 1.0
                dfrac = ((eps0 - kdc_n) / dd**2) * dkdc if cross else np.zeros(6)
                inc = ac * bc * frac * dnc / xs
                dkdc1 = (dac_deps * bc * frac * dnc + ac * dbc_deps * frac * dnc + ac * bc * dfrac * dnc
                         + ac * bc * frac * dnc_deps) / xs - inc * dxs_deps / xs

    # omega via IFT on F(w) = (1-w)D - f exp(-(kd1+w kd2)/eps_f) = 0 ; H = dF/dw = D[(1-w)kd2/eps_f - 1]
    # (P2g) D = the MONOTONE drive sigt_max/sigc_max; dDt_deps/dDc_deps are already zeroed on unload, so
    # an unloading channel contributes d(omega)=0 (secant). On loading D == live drive => unchanged.
    if 0.0 < wt < OMEGA_MAX and bilin:
        # IFT on F(w) = (1-w)D - sigma(h(kd1+w kd2)): F_w = -D - sigma' h kd2, F_D = 1-w, F_kd1 = -sigma' h,
        # F_kd2 = -sigma' h w  (sigma' = the active bilinear branch slope)
        wf_b = Gf / (_BILIN_GF * ft)
        spd = _bilinear_sigma(lch * (kdt1 + wt * kdt2), ft, wf_b)[1] * lch
        Fw = -sigt_max - spd * kdt2
        dwt = (-(1.0 - wt) / Fw) * dDt_deps + (spd / Fw) * dkdt1 + (spd * wt / Fw) * dkdt2
    elif (not bilin) and 0.0 < wt < 1.0:             # F2: legacy law only; a bilinear omega_t at the cap is flat
        Ht = sigt_max * ((1.0 - wt) * kdt2 / eps_f - 1.0)
        dwt = (-(1.0 - wt) / Ht) * dDt_deps + (-(1.0 - wt) * sigt_max / (eps_f * Ht)) * dkdt1 \
            + (-(1.0 - wt) * sigt_max * wt / (eps_f * Ht)) * dkdt2
    else:
        dwt = np.zeros(6)
    if 0.0 < wc < OMEGA_MAX and cdc:                           # B2: D = E kappa_dc (IFT independent of the f = ft factor)
        Dcc = E * kdc
        Hc = Dcc * ((1.0 - wc) * kdc2 / eps_fc - 1.0)
        dDcc = E * dkdc
        dwc = (-(1.0 - wc) / Hc) * dDcc + (-(1.0 - wc) * Dcc / (eps_fc * Hc)) * dkdc1 \
            + (-(1.0 - wc) * Dcc * wc / (eps_fc * Hc)) * dkdc2
    elif (not cdc) and 0.0 < wc < 1.0:                # F2: legacy drive only; a CDPM2 omega_c at the cap is flat
        Hc = sigc_max * ((1.0 - wc) * kdc2 / eps_fc - 1.0)
        dwc = (-(1.0 - wc) / Hc) * dDc_deps + (-(1.0 - wc) * sigc_max / (eps_fc * Hc)) * dkdc1 \
            + (-(1.0 - wc) * sigc_max * wc / (eps_fc * Hc)) * dkdc2
    else:
        dwc = np.zeros(6)

    return C - np.outer(sig_t, dwt) - np.outer(sig_c, dwc)


def run_p2e_gate(E=30000.0, nu=0.2, fc=30.0, ft=3.0, Gf=0.1, Gc=5.0, As=2.0, verbose=True):
    mp = make_material(E, nu, fc, ft)
    nrm = lambda A: float(np.sqrt(np.sum(A * A)))
    rel = lambda Ca, Cn: nrm(Ca - Cn) / nrm(Cn)
    lch = 50.0
    res = {}

    def tangents(state, deps, m=mp):
        return (damaged_tangent_analytic(state, deps, m, Gf, Gc, lch, As),
                damaged_consistent_tangent(state, deps, m, Gf, Gc, lch, As))

    # PE0: the spectral isotropic-function derivative is correct vs a numerical dY/dX — for the known
    # Y=X^2 (distinct eigvals) AND the damage function (incl. a near-degenerate eigenvalue, l'Hopital).
    def Yof(X6, y):
        l, Vv = np.linalg.eigh(voigt_to_mat(X6)); return mat_to_voigt(Vv @ np.diag([y(z) for z in l]) @ Vv.T)
    def numD(X6, y, h=1.0e-6):
        D = np.zeros((6, 6))
        for j in range(6):
            dp = X6.copy(); dp[j] += h; dm = X6.copy(); dm[j] -= h
            D[:, j] = (Yof(dp, y) - Yof(dm, y)) / (2.0 * h)
        return D
    def specD(X6, y, yp):
        l, Vv = np.linalg.eigh(voigt_to_mat(X6))
        return isotropic_tangent(l, Vv, [y(z) for z in l], [yp(z) for z in l])
    Xd = np.array([3.0, -1.0, 2.0, 0.4, -0.2, 0.3])
    res["PE0_sq"] = nrm(specD(Xd, lambda z: z*z, lambda z: 2*z) - numD(Xd, lambda z: z*z))
    yd = lambda z: 0.4*max(z, 0.0) + 0.8*min(z, 0.0); ypd = lambda z: 0.4 if z > 0 else 0.8
    res["PE0_damage"] = nrm(specD(Xd, yd, ypd) - numD(Xd, yd))
    Xdeg = np.array([2.0, 2.0 + 1.0e-7, -1.0, 0.0, 0.0, 0.0])
    res["PE0_degenerate"] = nrm(specD(Xdeg, yd, ypd) - numD(Xdeg, yd, h=1.0e-7))

    # PE1: TENSION-damaged — analytic == numerical reference.
    st_t, _, wt_t, _ = _advance_damaged(make_damage_state(mp),
                                        [np.array([e, 0, 0, 0, 0, 0]) for e in np.linspace(0, 4.5e-4, 300)],
                                        mp, Gf, Gc, lch, As)
    Ca, Cn = tangents(st_t, np.array([1.0e-6, 0, 0, 0, 0, 0]))
    res["PE1_tension_rel"] = rel(Ca, Cn); res["PE1_wt"] = float(wt_t[-1])

    # PE2: CONFINED COMPRESSION-damaged (smooth — lateral effective stress held at -sigma3 so the
    # principals stay clearly compressive, OFF the sigma_lat=0 Macaulay kink, AND alpha_c<1 so the
    # d(alpha_c)/dsig term is exercised). Built STRESS-controlled (cross-platform-robust, unlike the
    # confined-STRAIN return-map regime which is chaotic near the apex); the committed state is taken
    # at the first step past wc>0.5 so it is well inside softening with margin.
    dconf = drive_damaged_unified(mp, np.linspace(0, -0.05, 2000), Gf, Gc, lch, As, sigma3=0.05 * fc)
    ic = int(np.argmax(dconf["wc"] > 0.5)) if (dconf["wc"] > 0.5).any() else -1
    st_c, _, _, _ = _advance_damaged(make_damage_state(mp),
                                     [np.array([dconf["eps11"][i], dconf["eps_lat"][i], dconf["eps_lat"][i], 0, 0, 0]) for i in range(ic)],
                                     mp, Gf, Gc, lch, As)
    lam_c = np.linalg.eigvalsh(voigt_to_mat(st_c["sig_bar"]))
    dc = np.array([dconf["eps11"][ic], dconf["eps_lat"][ic], dconf["eps_lat"][ic], 0, 0, 0]) - st_c["eps"]
    Ca, Cn = tangents(st_c, dc)
    res["PE2_compression_rel"] = rel(Ca, Cn); res["PE2_wc"] = float(dconf["wc"][ic]) if ic > 0 else 0.0
    res["PE2_lam_max"] = float(lam_c.max())

    # PE3: SHEAR, NON-ASSOCIATED (Df=0.3), damaged — exercises the off-diagonal spectral terms +
    # the non-symmetric coupling.
    mp_na = make_material(E, nu, fc, ft, Df=0.3)
    st_s, _, wt_s, _ = _advance_damaged(make_damage_state(mp_na),
                                        [np.array([e, -0.2*e, -0.2*e, 0.3*e, 0, 0]) for e in np.linspace(0, 5.0e-4, 300)],
                                        mp_na, Gf, Gc, lch, As)
    Ca, Cn = tangents(st_s, np.array([3.0e-6, -0.6e-6, -0.6e-6, 0.9e-6, 0, 0]), m=mp_na)
    res["PE3_shear_rel"] = rel(Ca, Cn); res["PE3_wt"] = float(wt_s[-1])

    # PE4: load REVERSAL — committed tension-damaged, tangent for a compression increment.
    Ca, Cn = tangents(st_t, np.array([-2.0e-6, 0, 0, 0, 0, 0]))
    res["PE4_reversal_rel"] = rel(Ca, Cn)

    # PE5: reduce-to — no damage => analytic tangent is the elastic C / the P1 effective tangent.
    res["PE5_elastic_rel"] = nrm(damaged_tangent_analytic(make_damage_state(mp), np.array([-1.0e-6, 0, 0, 0, 0, 0]),
                                                          mp, Gf, Gc, lch, As) - elastic_C(mp)) / nrm(elastic_C(mp))
    deps_pp = np.array([-9.0e-4, 2.0e-4, 2.0e-4, 0, 0, 0])
    _, _, info_pp = damaged_step_tensor(make_damage_state(mp), deps_pp, mp, Gf, Gc, lch, As)
    Ca = damaged_tangent_analytic(make_damage_state(mp), deps_pp, mp, Gf, Gc, lch, As)
    Ceff_pp = consistent_tangent(np.zeros(6), deps_pp, mp, 0.0, hardening=True)
    res["PE5_predamage_rel"] = rel(Ca, Ceff_pp); res["PE5_predamage_w0"] = bool(info_pp["wt"] == 0.0 and info_pp["wc"] == 0.0)

    # PE6: the Macaulay-KINK at sigma_lat=0 (uniaxial-STRESS compression, the lateral eigenvalues
    # degenerate near zero) is a valid-subgradient point, NOT a bug. The analytic tangent matches the
    # numerical on the LOADED axial column (gated below); the disagreement (~33%) is in the columns
    # whose perturbation crosses the kink — the near-zero-stress LATERAL-normal directions AND the
    # coupled in-plane SHEAR (the central diff straddles the t/c boundary there). PE1-PE5 gate the FULL
    # 6x6 at smooth states (eigenvalues bounded from 0, incl. confined compression PE2); PE6 only
    # asserts the axial column + REPORTS the kink spread.
    duc = drive_damaged_unified(mp, np.linspace(0, -0.12, 2000), Gf, Gc, lch, As)
    ik = int(np.argmax(duc["wc"] > 0.5))
    st_k, _, _, _ = _advance_damaged(make_damage_state(mp),
                                     [np.array([duc["eps11"][i], duc["eps_lat"][i], duc["eps_lat"][i], 0, 0, 0]) for i in range(ik)],
                                     mp, Gf, Gc, lch, As)
    # the PHYSICAL next increment (lateral expanding to hold sigma_lat=0) — perturbing the near-zero
    # lateral directions is what crosses the Macaulay kink under the central difference.
    dk = np.array([duc["eps11"][ik], duc["eps_lat"][ik], duc["eps_lat"][ik], 0, 0, 0]) - st_k["eps"]
    Ca = damaged_tangent_analytic(st_k, dk, mp, Gf, Gc, lch, As)
    Cn = damaged_consistent_tangent(st_k, dk, mp, Gf, Gc, lch, As)
    res["PE6_kink_axial_rel"] = abs(Ca[0, 0] - Cn[0, 0]) / abs(Cn[0, 0])      # loaded axial component agrees
    res["PE6_kink_full_rel"] = rel(Ca, Cn)                                     # full tangent: the kink shows here

    TOL = 1.0e-6
    ok = (res["PE0_sq"] < 1.0e-5 and res["PE0_damage"] < 1.0e-7 and res["PE0_degenerate"] < 1.0e-7
          and res["PE1_tension_rel"] < TOL and res["PE1_wt"] > 0.5
          and res["PE2_compression_rel"] < TOL and res["PE2_wc"] > 0.3 and res["PE2_lam_max"] < -0.5
          and res["PE3_shear_rel"] < TOL and res["PE3_wt"] > 0.5
          and res["PE4_reversal_rel"] < TOL
          and res["PE5_elastic_rel"] < 1.0e-9 and res["PE5_predamage_w0"] and res["PE5_predamage_rel"] < TOL
          and res["PE6_kink_axial_rel"] < 1.0e-3)
    res["PASS"] = bool(ok)
    if verbose:
        print(f"  E={E} nu={nu} fc={fc} ft={ft} Gf={Gf} Gc={Gc} As={As}")
        print(f"  PE0 spectral dY/dX: X^2={res['PE0_sq']:.2e}  damage={res['PE0_damage']:.2e}"
              f"  near-degenerate(l'Hopital)={res['PE0_degenerate']:.2e}")
        print(f"  PE1 TENSION (wt={res['PE1_wt']:.3f}) analytic==numerical: rel={res['PE1_tension_rel']:.2e}")
        print(f"  PE2 CONFINED-COMPRESSION (wc={res['PE2_wc']:.3f}, lam_max={res['PE2_lam_max']:.2f}): rel={res['PE2_compression_rel']:.2e}")
        print(f"  PE3 SHEAR non-assoc (wt={res['PE3_wt']:.3f}, Df=0.3): rel={res['PE3_shear_rel']:.2e}")
        print(f"  PE4 REVERSAL (tension-damaged + compression incr): rel={res['PE4_reversal_rel']:.2e}")
        print(f"  PE5 reduce: elastic={res['PE5_elastic_rel']:.2e}  pre-damage(w=0)={res['PE5_predamage_w0']}"
              f" tangent==P1-effective rel={res['PE5_predamage_rel']:.2e}")
        print(f"  PE6 Macaulay-kink (uniaxial-stress compression sigma_lat=0): axial rel={res['PE6_kink_axial_rel']:.2e}"
              f" (matches); full rel={res['PE6_kink_full_rel']:.2e} (kink on ~zero-stress lateral — valid subgradient)")
        print(f"  => P2e GATE {'PASS' if ok else 'FAIL'}")
    return res


def run_p2f_gate(E=30000.0, nu=0.2, fc=30.0, ft=3.0, Gf=0.1, Gc=5.0, As=2.0, verbose=True):
    """P2f — the CDPM2 cyclic beta_c (Eq.50), restored into the compressive-damage plastic driver
    kappa_dc1 (Eq.48). beta_c = ft*qh2(kp)*sqrt(2/3) / (rho_bar*sqrt(1+2*Df^2)) gives "a smooth
    transition from pure damage to damage-plasticity during cyclic loading" (Grassl 2013 2.3.5); in
    MONOTONIC compression it is ~ft/(fc*sqrt(1+2*Df^2)) << 1, so it makes compression markedly MORE
    DUCTILE than the beta_c=1 simplification the P2b/P2c monotonic slice used (the chosen 'faithful'
    direction). Gates: F1 the closed-form beta_c at the uniaxial-compression peak + bounds; F2 the
    monotonic backbone STILL valid (peak=fc, softens, effective-stress monotone); F3 NON-tautology — the
    real beta_c suppresses damage vs beta_c=1 (more ductile) AND is a genuine state-dependent factor in
    (0,1); F4 cyclic compression load->unload->reload is consistent (no damage healing, reload follows
    the degraded secant, reload stays at/under the monotonic envelope)."""
    mp = make_material(E, nu, fc, ft); Df = mp["Df"]; lch = 50.0; res = {}

    # F1: beta_c at the uniaxial-compression peak (kp=1 => qh2=1, rho_bar = fc*sqrt(2/3))
    bc_peak = beta_c([-fc, 0.0, 0.0], 1.0, mp)
    bc_expect = ft / (fc * np.sqrt(1.0 + 2.0 * Df * Df))     # ft*qh2*sqrt(2/3)/(fc*sqrt(2/3)*sqrt(1+2Df^2))
    res["F1_bc_peak"] = bc_peak; res["F1_bc_expect"] = bc_expect
    res["F1_ok"] = bool(abs(bc_peak - bc_expect) < 1.0e-12 and 0.0 < bc_peak < 1.0)

    # F2 + F3: monotonic compression with the real beta_c vs the beta_c=1 simplification (fine resolution
    # — the damage onset region is step-sensitive, so use a resolved path)
    path = np.linspace(0, -0.3, 5000)
    dr = drive_uniaxial_compression_damaged(mp, path, Gc, lch, As=As, beta_c_on=True)
    d1 = drive_uniaxial_compression_damaged(mp, path, Gc, lch, As=As, beta_c_on=False)
    res["F2_peak"] = float(-np.min(dr["sig11"])); res["F2_peak_err"] = abs(res["F2_peak"] / fc - 1.0)
    res["F2_softens"] = bool(-dr["sig11"][-1] < 0.1 * fc and dr["wc"][-1] > 0.85)
    res["F2_eff_monotone"] = bool(-dr["sig_eff"][-1] > -dr["sig_eff"][int(np.argmin(dr["sig11"]))])
    res["F2_ok"] = bool(res["F2_peak_err"] < 0.03 and res["F2_softens"] and res["F2_eff_monotone"])
    # F3 non-tautology: the real beta_c is markedly MORE DUCTILE than beta_c=1 — the post-peak STRESS
    # differs by tens of MPa (omega_c eventually saturates to ~1 for both at deep strain, so the wc gap
    # is small there; the STRESS gap is the unambiguous metric). beta_c is a genuine state-dependent
    # factor in (0,1), not a constant.
    res["F3_stress_gap"] = float(np.max(np.abs(dr["sig11"] - d1["sig11"])))
    bcs = [beta_c([dr["sig_eff"][k], 0.0, 0.0], dr["kp"][k], mp) for k in range(len(path)) if dr["wc"][k] > 1.0e-9]
    res["F3_bc_min"] = float(min(bcs)); res["F3_bc_max"] = float(max(bcs))
    res["F3_ok"] = bool(res["F3_stress_gap"] > 0.1 * fc                       # real beta_c clearly more ductile
                        and 0.0 < res["F3_bc_min"] <= res["F3_bc_max"] < 1.0)  # beta_c in (0,1) (~const in uniaxial comp)

    # F4 — full cyclic compression load->unload->reload. beta_c (Eq.50) supplies the correct compressive-
    # damage RATE but does NOT by itself make the damage variable monotone. P2g drives omega_c with the
    # MONOTONE running-max of the effective drive stress, so an elastic UNLOAD (drive drops, histories
    # frozen) keeps omega_c FIXED (no healing) and the nominal stress unloads along the degraded secant.
    # Now a real gate (was a reported diagnostic in #321).
    seg1 = np.linspace(0.0, -2.0e-3, 700)
    seg2 = np.linspace(-2.0e-3, -0.5e-3, 250)        # elastic unload
    seg3 = np.linspace(-0.5e-3, -4.0e-3, 1200)       # reload past the previous max
    cyc = np.concatenate([seg1, seg2[1:], seg3[1:]])
    dc = drive_uniaxial_compression_damaged(mp, cyc, Gc, lch, As=As, beta_c_on=True)
    res["F4_wc_heals_on_unload"] = bool(np.min(np.diff(dc["wc"])) < -1.0e-9)   # False now (monotone omega_c)
    res["F4_wc_peak"] = float(np.max(dc["wc"]))
    res["F4_ok"] = bool(not res["F4_wc_heals_on_unload"] and res["F4_wc_peak"] > 0.1)

    ok = res["F1_ok"] and res["F2_ok"] and res["F3_ok"] and res["F4_ok"]
    res["PASS"] = bool(ok)
    if verbose:
        print(f"  E={E} nu={nu} fc={fc} ft={ft} Gc={Gc} As={As} Df={Df} lch={lch}")
        print(f"  F1 beta_c peak={bc_peak:.5f} (closed form {bc_expect:.5f}) in (0,1) ({res['F1_ok']})")
        print(f"  F2 monotonic backbone: peak={res['F2_peak']:.3f} (fc={fc}) softens={res['F2_softens']} "
              f"eff-monotone={res['F2_eff_monotone']} ({res['F2_ok']})")
        print(f"  F3 non-tautology: max stress gap (real beta_c vs beta_c=1)={res['F3_stress_gap']:.2f} MPa (>{0.1*fc:.1f}); "
              f"beta_c in [{res['F3_bc_min']:.3f},{res['F3_bc_max']:.3f}] ({res['F3_ok']})")
        print(f"  F4 cyclic omega_c heals on unload = {res['F4_wc_heals_on_unload']} (=False; monotone-omega_c, P2g) "
              f"wc_peak={res['F4_wc_peak']:.3f} ({res['F4_ok']})")
        print(f"  => P2f GATE {'PASS' if ok else 'FAIL'}")
    return res


# ===========================================================================
# P2g — MONOTONE (no-heal) cyclic damage. omega_t/omega_c were re-solved every step against the LIVE
# effective drive stress (sig_t_drive/sig_c_drive). The kappa-histories are already monotone (they
# accumulate only when loading), so the live drive is the ONLY non-monotone input: on an elastic UNLOAD
# the drive drops, F(0)=drive - f*exp(-kd1/eps_f) goes <=0, and the bracketed solve relaxes omega back
# (the material spuriously HEALS — the #321 F4 diagnostic). CDPM2 states omega = omega(kappa_d): a
# function of the MONOTONE history only. The fix tracks the running max of each channel's drive stress
# (sigt_max/sigc_max) and solves omega against THAT, so omega is monotone-nondecreasing and the nominal
# stress unloads along the degraded damage secant (1-omega)*sig_bar. On any MONOTONIC path max == live,
# so the change is byte-identical to the pre-P2g drivers (DT1/DT2/P2e/P2f backbones are unaffected).
# The analytic damaged tangent drops the -sig(x)d(omega) rank-update on an unloading channel (frozen
# drive => d(omega)=0), so the unload tangent is the SPD damage secant D_dam:C_eff (well-conditioned,
# contrast the INDEFINITE Tier-1 loading tangent of gate TD2).
# ===========================================================================
def run_p2g_gate(E=30000.0, nu=0.2, fc=30.0, ft=3.0, Gf=0.1, Gc=5.0, As=2.0, verbose=True):
    """P2g — monotone (no-heal) cyclic damage. Gates:
      G1 tension load->unload: omega_t monotone (no heal) + secant unload (sig_nom == (1-wt)*sig_bar)
      G2 tension reload BELOW the previous peak retraces the secant (omega_t frozen, no strength regain)
      G3 compression load->unload: omega_c monotone (no heal) + secant unload (the F4 fix)
      G4 omega never decreases across a tension->compression reversal (persistent crack, no cross-heal)
      G5 reduce-to-monotonic: the single-step tensor update == the path driver on a monotonic path
      G6 the UNLOAD damaged tangent is the SPD secant (analytic == numerical; -sig(x)d(omega) vanished)"""
    mp = make_material(E, nu, fc, ft); lch = 50.0; res = {}

    # ---- G1/G2 tension: load deep into softening, elastic-unload to half, reload past the previous peak
    pk = 0.0012
    nL, nU, nR = 600, 300, 600
    tpath = np.concatenate([np.linspace(0.0, pk, nL),
                            np.linspace(pk, 0.5 * pk, nU)[1:],            # elastic unload
                            np.linspace(0.5 * pk, 1.5 * pk, nR)[1:]])     # reload past previous max
    d = drive_damaged_unified(mp, tpath, Gf, Gc, lch, As)
    wt, se, sn = d["wt"], d["sig_eff"], d["sig11"]
    wt_peak = float(wt[nL - 1])
    unl = slice(nL, nL + nU - 1)                                          # the unload window
    res["G1_wt_min_diff"] = float(np.min(np.diff(wt)))                    # >= ~0 over the WHOLE path
    res["G1_wt_peak"] = wt_peak
    res["G1_secant_err"] = float(np.max(np.abs(sn[unl] - (1.0 - wt_peak) * se[unl])) / ft)
    res["G1_ok"] = bool(res["G1_wt_min_diff"] > -1.0e-9 and 0.3 < wt_peak < 0.999
                        and res["G1_secant_err"] < 1.0e-9)
    rel = slice(nL + nU - 1, nL + nU - 1 + 200)                          # reload, safely below the peak
    res["G2_wt_frozen"] = float(np.max(wt[rel]) - np.min(wt[rel]))        # ~0 (omega frozen on reload<peak)
    res["G2_ok"] = bool(res["G2_wt_frozen"] < 1.0e-9)

    # ---- G3 compression: load past the damage onset into softening, elastic-unload (the F4 fix). The
    #      unload stays COMPRESSIVE (a small dEps; a large unload would elastically overshoot the big
    #      residual plastic strain into tension, where the stress routes through the (1-wc) -> (1-wt)
    #      channel and the single-channel secant identity no longer applies).
    pc = -0.06
    cpath = np.concatenate([np.linspace(0.0, pc, 1500), np.linspace(pc, pc + 0.002, 400)[1:]])
    dc = drive_damaged_unified(mp, cpath, Gf, Gc, lch, As)
    wc, sec, snc = dc["wc"], dc["sig_eff"], dc["sig11"]
    wc_peak = float(wc[1500 - 1])
    unlc = slice(1500, 1500 + 399)
    res["G3_wc_min_diff"] = float(np.min(np.diff(wc)))
    res["G3_wc_peak"] = wc_peak
    res["G3_secant_err"] = float(np.max(np.abs(snc[unlc] - (1.0 - wc_peak) * sec[unlc])) / fc)
    res["G3_ok"] = bool(res["G3_wc_min_diff"] > -1.0e-9 and 0.1 < wc_peak < 0.999
                        and res["G3_secant_err"] < 1.0e-9)

    # ---- G4 monotone omega across a tension->compression reversal (the crack persists, no cross-heal)
    rpath = np.concatenate([np.linspace(0.0, 0.0009, 400), np.linspace(0.0009, -0.02, 800)[1:]])
    dr4 = drive_damaged_unified(mp, rpath, Gf, Gc, lch, As)
    res["G4_wt_min_diff"] = float(np.min(np.diff(dr4["wt"])))
    res["G4_wc_min_diff"] = float(np.min(np.diff(dr4["wc"])))
    res["G4_ok"] = bool(res["G4_wt_min_diff"] > -1.0e-9 and res["G4_wc_min_diff"] > -1.0e-9)

    # ---- G5 reduce-to-monotonic: chain the single-step tensor update (the C++ setTrialStrain contract)
    #      along the recorded uniaxial-stress monotonic tension path; nominal axial == the path driver.
    mono = np.linspace(0.0, 0.0009, 500)
    dm = drive_damaged_unified(mp, mono, Gf, Gc, lch, As)
    st = make_damage_state(mp); chain = []
    for k in range(len(mono)):
        eps_t = np.array([mono[k], dm["eps_lat"][k], dm["eps_lat"][k], 0.0, 0.0, 0.0])
        s, st, _ = damaged_step_tensor(st, eps_t - st["eps"], mp, Gf, Gc, lch, As)
        chain.append(s[0])
    res["G5_maxdiff"] = float(np.max(np.abs(np.array(chain) - dm["sig11"])))
    res["G5_ok"] = bool(res["G5_maxdiff"] < 1.0e-9)

    # ---- G6 the UNLOAD tangent is the SPD damage secant. Build a tensile-damaged committed state on a
    #      uniaxial-STRAIN path (no apex fragility), take one elastic-UNLOAD step, and check the analytic
    #      damaged tangent == the numerical central difference AND its symmetric part is SPD (lambda_min>0)
    #      — i.e. the -sig(x)d(omega) rank-update vanished (frozen omega) leaving D_dam:C_eff.
    st = make_damage_state(mp)
    for e in np.linspace(0.0, 0.0009, 400):
        st = damaged_step_tensor(st, np.array([e, 0, 0, 0, 0, 0]) - st["eps"], mp, Gf, Gc, lch, As)[1]
    deps_unl = np.array([-2.0e-5, 0.0, 0.0, 0.0, 0.0, 0.0])
    _, _, info = damaged_step_tensor(st, deps_unl, mp, Gf, Gc, lch, As)
    Ca = damaged_tangent_analytic(st, deps_unl, mp, Gf, Gc, lch, As)
    Cn = damaged_consistent_tangent(st, deps_unl, mp, Gf, Gc, lch, As)
    res["G6_wt_at_unload"] = float(info["wt"])
    res["G6_tangent_relerr"] = float(np.max(np.abs(Ca - Cn)) / (np.max(np.abs(Cn)) + 1.0e-30))
    res["G6_lambda_min"] = float(np.min(np.linalg.eigvalsh(0.5 * (Ca + Ca.T))))
    res["G6_ok"] = bool(info["wt"] > 0.3 and res["G6_tangent_relerr"] < 1.0e-6 and res["G6_lambda_min"] > 0.0)

    ok = (res["G1_ok"] and res["G2_ok"] and res["G3_ok"] and res["G4_ok"]
          and res["G5_ok"] and res["G6_ok"])
    res["PASS"] = bool(ok)
    if verbose:
        print(f"  E={E} nu={nu} fc={fc} ft={ft} Gf={Gf} Gc={Gc} As={As} lch={lch}")
        print(f"  G1 tension no-heal: wt_peak={wt_peak:.3f} min d(wt)={res['G1_wt_min_diff']:.1e} "
              f"secant_err={res['G1_secant_err']:.1e} ({res['G1_ok']})")
        print(f"  G2 reload<peak omega frozen: span={res['G2_wt_frozen']:.1e} ({res['G2_ok']})")
        print(f"  G3 compression no-heal (F4 fix): wc_peak={wc_peak:.3f} min d(wc)={res['G3_wc_min_diff']:.1e} "
              f"secant_err={res['G3_secant_err']:.1e} ({res['G3_ok']})")
        print(f"  G4 reversal monotone: min d(wt)={res['G4_wt_min_diff']:.1e} min d(wc)={res['G4_wc_min_diff']:.1e} "
              f"({res['G4_ok']})")
        print(f"  G5 single-step == path driver (monotonic): maxdiff={res['G5_maxdiff']:.1e} ({res['G5_ok']})")
        print(f"  G6 unload tangent SPD secant: wt={res['G6_wt_at_unload']:.3f} "
              f"analytic-vs-FD relerr={res['G6_tangent_relerr']:.1e} lambda_min={res['G6_lambda_min']:.3e} "
              f"({res['G6_ok']})")
        print(f"  => P2g GATE {'PASS' if ok else 'FAIL'}")
    return res


# ===========================================================================
# P2h — compression->tension damage-coupling TEMPER (the `-ctTemper` modes). Per literal CDPM2 (Eq.43,
# kappa_dt-dot = eps_tilde-dot, no (1-alpha_c)) a compression excursion accumulates the TENSILE damage
# history, so a subsequent tension reload comes back PRE-DAMAGED to ~0 (the DT5 diagnostic). The temper
# scales the tensile-history accumulation by a weight w_t (see tensile_damage_weight):
#   'none'   (default) w_t=1            -> literal CDPM2 (byte-identical to the shipped un-tempered material)
#   'alphat'           w_t=1-alpha_c    -> compression (alpha_c~1)=>w_t~0; restores tension after compression
#                                          AND leaves both monotonic backbones exact (alpha_c=0 in tension)
#   'proj'             w_t=||<deps_p>+||/||deps_p|| -> kinematic tensile fraction; restores tension but also
#                                          lightly softens the monotonic tension backbone.
# ===========================================================================
def run_p2h_gate(E=30000.0, nu=0.2, fc=30.0, ft=3.0, Gf=0.1, Gc=5.0, As=2.0, verbose=True):
    """P2h — the ctTemper compression->tension coupling modes. H0 'none' keeps faithful CDPM2 (tension
    dies after compression, byte-identical monotonic tension to the default); H1 'alphat' restores
    tension-after-compression to ~ft AND keeps the monotonic tension backbone byte-identical; H2 'proj'
    restores tension (looser) with a lightly-softened monotonic tension backbone; H3 both modes keep
    omega monotone (P2g no-heal preserved); H4 analytic == numerical damaged tangent for both modes."""
    lch = 50.0; res = {}
    cpath = np.concatenate([np.linspace(0, -0.01, 800), np.linspace(-0.01, 0.004, 800)[1:]])
    mono_t = np.linspace(0, 0.004, 800)

    def _tac(mode):                                          # tension-after-compression peak + the path
        mp = make_material(E, nu, fc, ft, ct_temper=mode)
        d = drive_damaged_unified(mp, cpath, Gf, Gc, lch, As)
        return float(np.max(d["sig11"][800:])), d

    def _mono(mode):
        mp = make_material(E, nu, fc, ft, ct_temper=mode)
        return drive_damaged_unified(mp, mono_t, Gf, Gc, lch, As)["sig11"]

    p_none, _ = _tac("none")
    p_at, d_at = _tac("alphat")
    p_pr, d_pr = _tac("proj")
    res["H0_none_tac"] = p_none; res["H1_alphat_tac"] = p_at; res["H2_proj_tac"] = p_pr
    res["H0_ok"] = bool(p_none < 0.2 * ft)                   # faithful: tension dies after compression

    mn = _mono("none")
    res["H1_mono_maxdiff"] = float(np.max(np.abs(mn - _mono("alphat"))))
    res["H1_restored"] = bool(p_at > 0.7 * ft)
    res["H1_ok"] = bool(res["H1_restored"] and res["H1_mono_maxdiff"] < 1.0e-7)

    res["H2_mono_reldiff"] = float(np.max(np.abs(_mono("proj") - mn)) / ft)
    res["H2_ok"] = bool(p_pr > 0.5 * ft and res["H2_mono_reldiff"] < 0.2)

    res["H3_alphat_wt_mono"] = float(np.min(np.diff(d_at["wt"])))
    res["H3_proj_wt_mono"] = float(np.min(np.diff(d_pr["wt"])))
    res["H3_ok"] = bool(res["H3_alphat_wt_mono"] > -1.0e-9 and res["H3_proj_wt_mono"] > -1.0e-9)

    def _tan_rel(mode):                                      # analytic vs numerical damaged tangent
        mp = make_material(E, nu, fc, ft, ct_temper=mode)
        st = make_damage_state(mp)
        for e in np.linspace(0, 0.0009, 400):
            st = damaged_step_tensor(st, np.array([e, 0, 0, 0, 0, 0]) - st["eps"], mp, Gf, Gc, lch, As)[1]
        deps = np.array([3.0e-5, 0, 0, 0, 0, 0])
        Ca = damaged_tangent_analytic(st, deps, mp, Gf, Gc, lch, As)
        Cn = damaged_consistent_tangent(st, deps, mp, Gf, Gc, lch, As)
        return float(np.max(np.abs(Ca - Cn)) / (np.max(np.abs(Cn)) + 1.0e-30))
    res["H4_alphat_tan"] = _tan_rel("alphat")
    res["H4_proj_tan"] = _tan_rel("proj")
    res["H4_ok"] = bool(res["H4_alphat_tan"] < 1.0e-5 and res["H4_proj_tan"] < 1.0e-4)

    ok = res["H0_ok"] and res["H1_ok"] and res["H2_ok"] and res["H3_ok"] and res["H4_ok"]
    res["PASS"] = bool(ok)
    if verbose:
        print(f"  E={E} nu={nu} fc={fc} ft={ft} Gf={Gf} Gc={Gc} As={As} lch={lch}")
        print(f"  H0 none (faithful): tension-after-compression peak={p_none:.4f} (<{0.2*ft:.2f}; dies) ({res['H0_ok']})")
        print(f"  H1 alphat: tac peak={p_at:.4f} (>{0.7*ft:.2f}=restored)  monotonic-tension maxdiff vs none="
              f"{res['H1_mono_maxdiff']:.1e} (byte) ({res['H1_ok']})")
        print(f"  H2 proj: tac peak={p_pr:.4f} (>{0.5*ft:.2f}=restored)  monotonic-tension reldiff vs none="
              f"{res['H2_mono_reldiff']:.3f} (<0.2) ({res['H2_ok']})")
        print(f"  H3 omega monotone (no heal): alphat min d(wt)={res['H3_alphat_wt_mono']:.1e} "
              f"proj min d(wt)={res['H3_proj_wt_mono']:.1e} ({res['H3_ok']})")
        print(f"  H4 analytic==numerical tangent: alphat rel={res['H4_alphat_tan']:.1e} "
              f"proj rel={res['H4_proj_tan']:.1e} ({res['H4_ok']})")
        print(f"  => P2h GATE {'PASS' if ok else 'FAIL'}")
    return res


def run_p2i_gate(E=30000.0, nu=0.2, fc=30.0, ft=3.0, Gf=0.1, Gc=5.0, As=2.0, verbose=True):
    """P2i — MULTIAXIAL-DAMAGE APPORTIONING. The tensile omega-solve is now driven by E*eps_tilde (the
    CDPM2 equivalent strain, Eq.37) instead of the extreme tensile principal max<sig_bar_i>+; the
    COMPRESSIVE channel keeps the extreme principal (eps_tilde is ft-scaled => E*eps_tilde could never
    reach fc, so it would never onset wc). USER decision 2026-06-21.

    I1  reduce-to-uniaxial (byte): in uniaxial tension E*eps_tilde == sig_bar_t, so the unified driver
        still matches the uniaxial-tension reference driver byte-for-byte (the change is invisible there,
        hence DT1/D1/P2a are unaffected).
    I2  multiaxial escalation: BOTH equibiaxial and triaxial tension drive E*eps_tilde ABOVE the uniaxial
        ft, so they reach the damage onset eps0 at a LOWER per-principal stress than ft — the CDPM2-
        consistent tensile envelope the extreme-principal model can't reproduce (it keeps every principal
        at ft). Ordering is uni < TRI < BI (NOT uni<bi<tri): hydrostatic-triaxial tension is APEX-CAPPED
        by the MW hydrostatic-tension vertex, so it escalates LESS than the deviatoric equibiaxial state.
    I3  no spurious compression->tension damage: the tension gate keeps wt == 0 in pure compression
        (E*eps_tilde > 0 there, but the gate blocks it; wt only affects the stress via the positive-part
        split anyway).
    I4  the analytic damaged tangent, with its tensile drive-gradient now d(E*eps_tilde)/deps = E*det_deps
        (replacing the extreme-principal eigenprojection), == the numerical reference at a genuinely
        biaxial-tension DAMAGED state."""
    mp = make_material(E, nu, fc, ft)
    eps0 = ft / E
    res = {}

    # I1 — reduce to the uniaxial-tension reference driver byte-for-byte.
    path = np.linspace(0.0, 6.0 * eps0, 120)
    uni = drive_uniaxial_tension_damaged(mp, path, Gf, lch=50.0)
    unified = drive_damaged_unified(mp, path, Gf, Gc, lch=50.0, As=As)
    i1 = float(np.max(np.abs(uni["sig11"] - unified["sig11"])))
    res["I1_reduce_uniaxial"] = i1

    # I2 — E*eps_tilde escalates with added tensile principals (extreme-principal would stay == ft).
    Et_uni = E * equiv_strain_general(np.array([ft, 0.0, 0.0]), mp)       # == ft (Eq.38)
    Et_bi = E * equiv_strain_general(np.array([ft, ft, 0.0]), mp)         # > ft
    Et_tri = E * equiv_strain_general(np.array([ft, ft, ft]), mp)         # > equibiaxial
    res["I2_uni"], res["I2_bi"], res["I2_tri"] = Et_uni, Et_bi, Et_tri

    # I3 — pure (uniaxial-strain) compression: the tensile drive gate keeps wt == 0.
    st = make_damage_state(mp)
    wt_comp = 0.0
    for e in np.linspace(0.0, -0.01, 80):
        _, st, info = damaged_step_tensor(st, np.array([e, 0.0, 0.0, 0.0, 0.0, 0.0]) - st["eps"],
                                          mp, Gf, Gc, 50.0, As)
        wt_comp = max(wt_comp, info["wt"])
    res["I3_pure_compression_wt"] = wt_comp

    # I4 — analytic == numerical tangent at an UNEQUAL biaxial-tension DAMAGED state, built like the P2e
    # gates: advance to a damaged committed state, then evaluate the tangent at a SMALL loading PROBE (NOT
    # at the large onset-crossing step). Unequal biaxial (e, 0.6e, 0) keeps the tensile principals DISTINCT
    # (an equal-biaxial (e,e,0) state has an exact eigenvalue degeneracy sig_bar_11==sig_bar_22, where the
    # FD rotates the degenerate eigenvectors while the analytic holds them frozen — a known frozen-
    # eigenvector limitation, not a drive-gradient bug). Here E*eps_tilde > the extreme principal, so this
    # genuinely exercises the new tensile drive-gradient E*det_deps in a multiaxial regime.
    nrm = lambda A: float(np.sqrt(np.sum(A * A)))
    st_b, _, wt_b, _ = _advance_damaged(
        make_damage_state(mp),
        [np.array([e, 0.6 * e, 0.0, 0.0, 0.0, 0.0]) for e in np.linspace(0.0, 6.0e-4, 300)],
        mp, Gf, Gc, 50.0, As)
    probe = np.array([1.0e-6, 0.6e-6, 0.0, 0.0, 0.0, 0.0])
    Ca = damaged_tangent_analytic(st_b, probe, mp, Gf, Gc, 50.0, As)
    Cn = damaged_consistent_tangent(st_b, probe, mp, Gf, Gc, 50.0, As)
    i4 = nrm(Ca - Cn) / nrm(Cn)
    res["I4_tangent_rel"] = i4
    res["I4_wt"] = float(wt_b[-1])

    # I2 — both equibiaxial AND triaxial tension ESCALATE above uniaxial (damage onsets at a lower
    # per-principal stress than ft), the CDPM2-consistent multiaxial behavior the extreme-principal model
    # CANNOT reproduce (it keeps every principal at ft). NB the ordering is uni < TRI < BI, NOT uni<bi<tri:
    # equibiaxial (deviatoric) drives eps_tilde HIGHER than hydrostatic-triaxial tension, which is
    # APEX-CAPPED (the MW hydrostatic-tension vertex limits how far eps_tilde grows under (ft,ft,ft)). So
    # assert each escalates above uniaxial; do NOT assume tri>bi. (Plus the Eq.38 identity uni==ft.)
    ok = (i1 < 1.0e-9
          and abs(Et_uni - ft) < 1.0e-6 * ft
          and Et_bi > Et_uni * (1.0 + 1.0e-4) and Et_tri > Et_uni * (1.0 + 1.0e-4)
          and wt_comp < 1.0e-9
          and i4 < 1.0e-6)
    res["PASS"] = ok
    if verbose:
        print(f"  I1 reduce-to-uniaxial       max|dsig11| = {i1:.2e}   (< 1e-9)")
        print(f"  I2 E*eps_tilde escalation   uni={Et_uni:.4f} (=ft) bi={Et_bi:.4f} tri={Et_tri:.4f}")
        print(f"  I3 pure-compression wt      = {wt_comp:.2e}   (< 1e-9, no spurious tension damage)")
        print(f"  I4 analytic==numerical tan  rel = {i4:.2e}   (< 1e-6)")
        print(f"  => P2i GATE {'PASS' if ok else 'FAIL'}")
    return res


# ===========================================================================
# P3 — Tier-2 IMPL-EX robustness (ADR 4.4). The Tier-1 implicit return map + dual-damage solve is
# accurate, but its consistent tangent is NON-SYMMETRIC and INDEFINITE on the softening branch
# (gate TD2: C[0,0]<0, lambda_min(sym)<0) => the global Newton stalls past the limit point (the
# snap-back stalls we hit on the single-element softening tests). IMPL-EX (Oliver/Huespe) reports an
# EXPLICIT stress assembled from EXTRAPOLATED internal variables (the plastic-strain increment AND
# the dual damage frozen at the committed-history rate) so the algorithmic tangent is a CONSTANT
# degraded-elastic secant D_dam(w~):C0 — symmetric-part SPD across the snap-back — while the
# COMMITTED internal variables are the exact IMPLICIT ones (so the explicit error -> 0 as dt -> 0 and
# the committed trajectory is byte-identical to Tier-1). ADR 4.4 [BLOCKING]: freeze the PLASTIC state
# too, not just damage — freezing only omega leaves Ceff non-associated/non-symmetric and the SPD
# promise is false. Here freezing the plastic-strain increment collapses the effective tangent to the
# elastic C0; freezing omega drops the -sig(x)dw rank-update; the product is the SPD secant.
#
# Extrapolation (ASDConcrete3D pattern): x~ = x_n + (dt/dt_n)*(x_n - x_{n-1}). We carry the committed
# IMPLICIT increment of each frozen variable (dwt, dwc, depl) + the committed dt, so x~ = x_n +
# (dt/dt_n)*dx_n. First step / no history (dt_n=0) => factor 0 => pure elastic-predictor explicit.
# ===========================================================================
# IMPL-EX extrapolation time-ratio cap r = dt/dt_n (adversarial-review ALG-2/NUM-2/NUM-3): an adaptive
# step-GROWTH (a small step then a much larger one, exactly what a step-cutting solver produces) makes
# r large, over-extrapolates the bounded damage past [0,1) (reported stress collapses, tangent goes
# near-singular/indefinite) and injects an unbounded spurious plastic strain via depl_x = r*depl.
# ASDConcrete3D likewise guards the IMPL-EX time ratio (there via error-control step reduction); we use
# a hard cap. r<0 (a backward/negative dt) is floored to 0 — extrapolation only advances forward.
_IMPLEX_RMAX = 2.0


def make_implex_state(mp):
    """Committed IMPL-EX state = the Tier-1 damage state + the frozen-variable increments and dt."""
    s = make_damage_state(mp)
    s.update(wt=0.0, wc=0.0, dwt=0.0, dwc=0.0, depl=np.zeros(6), dt_n=0.0)
    return s


def _implex_secant_tangent(sig_bar_x, wt_x, wc_x, mp):
    """The Tier-2 secant tangent: D_dam(omega FROZEN) : C_elastic. With the plastic flow frozen the
    effective tangent collapses to the elastic C0, and freezing omega drops the -sig(x)dw rank-update.
    SPD CAVEAT (adversarial-review NUM-1): D_dam is symmetric, but D_dam @ C0 does NOT commute, so the
    secant is symmetric-part SPD only in SINGLE-SIGN principal regimes (all-tensile or all-compressive
    sig_bar_x, where D_dam is a single positive scaling). On a MIXED-SIGN, high-omega direction-contrast
    state (a tensile-damaged principal beside an undamaged compressive one, omega_t > ~0.97) the two
    branch slopes (1-wt) != (1-wc) make the symmetric part lose definiteness — the intrinsic dual-damage
    IMPL-EX limitation (gate PI5 pins it). It is still far better-conditioned than the Tier-1 tangent and
    the COMMITTED physics is exact (PI2). This IS the consistent tangent of the reported explicit stress
    (gate PI5 FD-verifies), so the global Newton consumes exactly d(sig_rep)/d(deps)."""
    lam, V = np.linalg.eigh(voigt_to_mat(sig_bar_x))
    yv = [(1.0 - wt_x) * max(lam[a], 0.0) + (1.0 - wc_x) * min(lam[a], 0.0) for a in range(3)]
    ypv = [(1.0 - wt_x) if lam[a] > 0.0 else (1.0 - wc_x) for a in range(3)]
    return isotropic_tangent(lam, V, yv, ypv) @ elastic_C(mp)


def damaged_step_implex(state, deps6, dt, mp, Gf, Gc, lch, As=2.0):
    """ONE Tier-2 IMPL-EX update (pure). Returns (sig_reported[6], C_spd[6,6], new_state, diag).
      * EXPLICIT (reported): effective stress with the plastic-strain increment FROZEN (extrapolated)
        + dual damage FROZEN (extrapolated) => sig_bar_x is LINEAR in deps => tangent D_dam(w~):C0.
      * IMPLICIT (committed): the exact `damaged_step_tensor`; commit its internal variables + the
        per-variable increments (dwt, dwc, depl) and dt for the NEXT step's extrapolation.
    The extrapolation time-ratio is CLAMPED to [0, _IMPLEX_RMAX] (see the module note) so adaptive /
    step-cutting stepping cannot over-extrapolate the bounded damage or inject unbounded plastic strain."""
    deps6 = np.asarray(deps6, float)
    # extrapolation factor r = dt/dt_n, clamped to [0, R_MAX]; r<0 (negative dt) -> 0 (forward-only)
    r = min(dt / state["dt_n"], _IMPLEX_RMAX) if (state["dt_n"] > 0.0 and dt > 0.0) else 0.0
    wt_x = min(max(state["wt"] + r * state["dwt"], 0.0), 1.0 - 1.0e-12)
    wc_x = min(max(state["wc"] + r * state["dwc"], 0.0), 1.0 - 1.0e-12)
    depl_x = r * np.asarray(state["depl"], float)                     # frozen plastic-strain increment
    # explicit effective stress = sig_bar_n + C0:(deps - depl_x)  (LINEAR in deps => elastic tangent)
    sig_bar_x = elastic_pred_tensor(state["sig_bar"], deps6 - depl_x, mp)
    lam_x, V_x = np.linalg.eigh(voigt_to_mat(sig_bar_x))
    sig_rep = mat_to_voigt(V_x @ np.diag(apply_damage_principal(lam_x, wt_x, wc_x)) @ V_x.T)
    C_spd = _implex_secant_tangent(sig_bar_x, wt_x, wc_x, mp)
    # implicit solve -> the COMMITTED internal variables (accuracy + the next extrapolation source)
    sig_impl, st_impl, info = damaged_step_tensor(state, deps6, mp, Gf, Gc, lch, As)
    depl_new = _plastic_strain6(st_impl["sig_bar"], st_impl["eps"], mp) \
        - _plastic_strain6(state["sig_bar"], state["eps"], mp)
    new_state = dict(st_impl)
    new_state.update(wt=info["wt"], wc=info["wc"],
                     dwt=info["wt"] - state["wt"], dwc=info["wc"] - state["wc"],
                     depl=depl_new, dt_n=dt)
    diag = dict(wt_x=wt_x, wc_x=wc_x, wt_impl=info["wt"], wc_impl=info["wc"],
                implex_err=max(abs(wt_x - info["wt"]), abs(wc_x - info["wc"])),
                sig_impl=sig_impl, min_eig_sym=float(np.min(np.linalg.eigvalsh(0.5 * (C_spd + C_spd.T)))))
    return sig_rep, C_spd, new_state, diag


def drive_damaged_implex(mp, eps_path6, Gf, Gc, lch, As=2.0, dt=1.0):
    """Chain `damaged_step_implex` along a list of TOTAL strain tensors (uniform dt). Returns dict of
    per-step arrays: reported sigma, implicit sigma, wt/wc (implicit), implex_err, min_eig_sym; and
    the final committed state (for a Tier-1 cross-check)."""
    st = make_implex_state(mp)
    sig_rep, sig_impl, wt, wc, err, mineig = [], [], [], [], [], []
    for eps_t in eps_path6:
        deps = np.asarray(eps_t, float) - st["eps"]
        s, _C, st, d = damaged_step_implex(st, deps, dt, mp, Gf, Gc, lch, As)
        sig_rep.append(s); sig_impl.append(d["sig_impl"])
        wt.append(d["wt_impl"]); wc.append(d["wc_impl"])
        err.append(d["implex_err"]); mineig.append(d["min_eig_sym"])
    return dict(sig_rep=np.array(sig_rep), sig_impl=np.array(sig_impl),
                wt=np.array(wt), wc=np.array(wc), err=np.array(err),
                min_eig_sym=np.array(mineig), state=st)


def _advance_implex(mp, eps_path6, Gf, Gc, lch, As=2.0, dt=1.0):
    """Chain IMPL-EX steps and return the final COMMITTED implex state (for the FD/robustness gates)."""
    st = make_implex_state(mp)
    for eps_t in eps_path6:
        _, _, st, _ = damaged_step_implex(st, np.asarray(eps_t, float) - st["eps"], dt, mp, Gf, Gc, lch, As)
    return st


def run_p3_implex_gate(E=30000.0, nu=0.2, fc=30.0, ft=3.0, Gf=0.1, Gc=5.0, As=2.0, verbose=True):
    """Tier-2 IMPL-EX falsification battery (ADR 4.4). Oracle-only (numpy); the C++ kernel port is a
    follow-up build PR. PI1: the symmetrized Tier-2 secant stays POSITIVE-DEFINITE across a SINGLE-SIGN
    softening snap-back where the Tier-1 tangent is INDEFINITE (gate TD2). PI2 committed==Tier-1; PI3
    smooth-region O(dt) order across >=3 levels; PI4 error monitor; PI5 secant==d(sig_rep)/d(deps) +
    the PINNED dual-damage SPD limitation (mixed-sign high-omega is NOT SPD — conditional, see NUM-1);
    PI6 robustness under non-uniform dt (the extrapolation-ratio clamp). Adversarial-review-hardened."""
    mp = make_material(E, nu, fc, ft)
    lch = 100.0
    nrm = lambda A: float(np.sqrt(np.sum(np.asarray(A) ** 2)))
    res = {}

    # ---- a uniaxial-STRAIN tension path that drives WELL past the nominal peak into deep softening
    # (same construction as gate TD2, where the Tier-1 tangent is degraded + indefinite). ----
    eps_end = 6.0e-4
    nN = 400
    path = [np.array([e, 0, 0, 0, 0, 0]) for e in np.linspace(eps_end / nN, eps_end, nN)]
    run = drive_damaged_implex(mp, path, Gf, Gc, lch, As)
    ipk = int(np.argmax(run["sig_rep"][:, 0]))
    res["softening_reached"] = bool(run["wt"][-1] > 0.5 and run["sig_rep"][-1, 0] < run["sig_rep"][ipk, 0])

    # PI1 [HEADLINE]: SPD across the snap-back. Every post-onset IMPL-EX tangent has lambda_min(sym)>0,
    # while the Tier-1 tangent at the SAME deep-softening committed state is INDEFINITE (lambda_min<0).
    post = run["min_eig_sym"][run["wt"] > 1.0e-6]
    res["PI1_implex_min_eig"] = float(np.min(post)) if post.size else 0.0
    res["PI1_implex_SPD"] = bool(post.size > 0 and np.all(post > 0.0))
    # the Tier-1 reference at a deep-softening state (rebuild the committed state ~2/3 down the tail)
    isoft = (ipk + nN) // 2 + (nN - ipk) // 6
    s_t1, _, wt1, _ = _advance_damaged(make_damage_state(mp), path[:isoft], mp, Gf, Gc, lch, As)
    C_t1 = damaged_consistent_tangent(s_t1, np.array([2.0e-7, 0, 0, 0, 0, 0]), mp, Gf, Gc, lch, As)
    res["PI1_tier1_min_eig"] = float(np.min(np.linalg.eigvalsh(0.5 * (C_t1 + C_t1.T))))
    res["PI1_tier1_indefinite"] = bool(res["PI1_tier1_min_eig"] < 0.0 and float(wt1[-1]) > 0.5)

    # PI2 consistency: the COMMITTED internal trajectory is the IMPLICIT one => byte-identical to a
    # pure Tier-1 run (IMPL-EX must not corrupt the implicit state; ADR 4.4 finite-strain contract).
    s_ref, sig_ref, wt_ref, wc_ref = _advance_damaged(make_damage_state(mp), path, mp, Gf, Gc, lch, As)
    res["PI2_commit_sig_bar_err"] = nrm(run["state"]["sig_bar"] - s_ref["sig_bar"]) / (nrm(s_ref["sig_bar"]) + 1e-30)
    res["PI2_commit_wt_err"] = abs(run["wt"][-1] - wt_ref[-1])
    res["PI2_commit_matches_tier1"] = bool(res["PI2_commit_sig_bar_err"] < 1e-12 and res["PI2_commit_wt_err"] < 1e-12)

    # PI3 explicit error -> 0 under step refinement. (adversarial-review ALG-1/GAT-2) The GLOBAL-max gap
    # is dominated by an IRREDUCIBLE one-step lag at the damage-ONSET C0 kink (dwt jumps 0->finite, an
    # O(1)-in-rate event that does NOT refine away and is non-monotone) — gating it at a hardcoded N was
    # brittle. Instead measure the gap at a FIXED strain in the SMOOTH softening tail and assert a clean
    # convergence ORDER across >=3 refinement levels.
    eps_eval = 3.5e-4                                                 # smooth softening tail (onset ~ ft/E ~ 1e-4)
    def _gap_at_strain(nsteps):
        grid = np.linspace(eps_end / nsteps, eps_end, nsteps)
        p = [np.array([e, 0, 0, 0, 0, 0]) for e in grid]
        rr = drive_damaged_implex(mp, p, Gf, Gc, lch, As, dt=eps_end / nsteps)
        gap = np.abs(rr["sig_rep"][:, 0] - rr["sig_impl"][:, 0])
        return float(np.interp(eps_eval, grid, gap)), float(np.max(gap))
    levels = [200, 400, 800]
    gaps, gmax = zip(*[_gap_at_strain(n) for n in levels])
    orders = [np.log(gaps[i] / gaps[i + 1]) / np.log(levels[i + 1] / levels[i]) for i in range(len(levels) - 1)]
    res["PI3_gaps_smooth"] = list(gaps)
    res["PI3_orders"] = [float(o) for o in orders]
    res["PI3_min_order"] = float(np.min(orders))
    res["PI3_smooth_monotone"] = bool(all(gaps[i] > gaps[i + 1] for i in range(len(gaps) - 1)))
    res["PI3_onset_lag_floors"] = bool(min(gmax) < max(gmax) * 1.5 and min(gmax) > 0.0)  # global-max does NOT refine (documented)
    res["PI3_converges"] = bool(res["PI3_smooth_monotone"] and res["PI3_min_order"] > 0.8 and max(gaps) < ft)

    # PI4 error monitor is meaningful: > 0 while damage evolves, ~0 in the pre-onset elastic regime.
    res["PI4_err_softening"] = float(np.max(run["err"]))
    res["PI4_err_preonset"] = float(np.max(run["err"][run["wt"] <= 0.0])) if np.any(run["wt"] <= 0.0) else 0.0
    res["PI4_monitor_ok"] = bool(res["PI4_err_softening"] > 1e-4 and res["PI4_err_preonset"] < 1e-12)

    # PI5 the secant IS the consistent tangent of the reported explicit stress (the IMPL-EX quadratic-
    # convergence contract) + the HONEST SPD scope (adversarial-review NUM-1). (a) FD-verify C_spd ==
    # d(sig_rep)/d(deps) at a deep-softening committed state; (b) PIN the dual-damage SPD limitation:
    # the secant is SPD in SINGLE-SIGN regimes but the symmetric part goes INDEFINITE on a MIXED-SIGN
    # high-omega state (tension crack carrying lateral compression), so PI1's SPD is conditional.
    st_soft = _advance_implex(mp, path[:isoft], Gf, Gc, lch, As)
    deps_fd = np.array([2.0e-7, -0.5e-7, 0.3e-7, 1.0e-7, 0.0, 0.0])
    s0, C0c, _, _ = damaged_step_implex(st_soft, deps_fd, 1.0, mp, Gf, Gc, lch, As)
    Cfd = np.zeros((6, 6)); h = 1.0e-9
    for j in range(6):
        dp = np.array(deps_fd, float); dp[j] += h
        dm = np.array(deps_fd, float); dm[j] -= h
        sp, _, _, _ = damaged_step_implex(st_soft, dp, 1.0, mp, Gf, Gc, lch, As)
        sm, _, _, _ = damaged_step_implex(st_soft, dm, 1.0, mp, Gf, Gc, lch, As)
        Cfd[:, j] = (sp - sm) / (2.0 * h)
    res["PI5_fd_consistency_rel"] = nrm(C0c - Cfd) / (nrm(Cfd) + 1e-30)
    # single-sign vs mixed-sign secant at high omega_t (the NUM-1 boundary, directly probed)
    single = _implex_secant_tangent(np.array([2.0, 1.0, 0.5, 0, 0, 0]), 0.99, 0.0, mp)   # all-tensile
    mixed = _implex_secant_tangent(np.array([1.0, -2.0, -2.0, 0, 0, 0]), 0.99, 0.0, mp)   # tension + lateral compression
    res["PI5_singlesign_min_eig"] = float(np.min(np.linalg.eigvalsh(0.5 * (single + single.T))))
    res["PI5_mixedsign_min_eig"] = float(np.min(np.linalg.eigvalsh(0.5 * (mixed + mixed.T))))
    res["PI5_consistent_and_scope_pinned"] = bool(
        res["PI5_fd_consistency_rel"] < 1e-5            # C_spd == d(sig_rep)/d(deps)
        and res["PI5_singlesign_min_eig"] > 0.0         # SPD in single-sign regimes (PI1 generalizes)
        and res["PI5_mixedsign_min_eig"] < 0.0)         # NOT SPD on mixed-sign high-omega (the pinned limitation)

    # PI6 robustness under NON-UNIFORM dt (the r-clamp; adversarial-review ALG-2/NUM-2/NUM-3). From a
    # softening committed state: (a) a large dt-GROWTH step keeps the reported stress finite + sane and
    # SPD (the clamp stops omega over-extrapolating past [0,1) / a plastic-strain blow-up); (b) a
    # NEGATIVE dt floors r to 0 => no backward damage (wt_x == committed wt).
    base = _peak_state = _advance_implex(mp, path[:isoft], Gf, Gc, lch, As)
    dt0 = 1.0
    deps_next = np.array([eps_end / nN, 0, 0, 0, 0, 0])
    sj, Cj, _, dj = damaged_step_implex(base, deps_next, 100.0 * dt0, mp, Gf, Gc, lch, As)  # r would be 100 unclamped
    res["PI6_jump_sig_finite"] = bool(np.all(np.isfinite(sj)) and nrm(sj) < 10.0 * ft)
    res["PI6_jump_wt_x_bounded"] = bool(dj["wt_x"] < 1.0 - 1e-9)                  # NOT saturated to 1
    res["PI6_jump_min_eig"] = float(np.min(np.linalg.eigvalsh(0.5 * (Cj + Cj.T))))
    res["PI6_jump_SPD"] = bool(res["PI6_jump_min_eig"] > 0.0)                     # single-sign path stays SPD
    _, _, _, dn = damaged_step_implex(base, deps_next, -dt0, mp, Gf, Gc, lch, As)  # negative dt
    res["PI6_negdt_no_backward"] = bool(abs(dn["wt_x"] - base["wt"]) < 1e-14)
    res["PI6_robust"] = bool(res["PI6_jump_sig_finite"] and res["PI6_jump_wt_x_bounded"]
                             and res["PI6_jump_SPD"] and res["PI6_negdt_no_backward"])

    ok = (res["softening_reached"] and res["PI1_implex_SPD"] and res["PI1_tier1_indefinite"]
          and res["PI2_commit_matches_tier1"] and res["PI3_converges"] and res["PI4_monitor_ok"]
          and res["PI5_consistent_and_scope_pinned"] and res["PI6_robust"])
    res["PASS"] = bool(ok)
    if verbose:
        print(f"  E={E} nu={nu} fc={fc} ft={ft} Gf={Gf} Gc={Gc} As={As} lch={lch}")
        print(f"  softening reached (wt_final={run['wt'][-1]:.3f}): {res['softening_reached']}")
        print(f"  PI1 [HEADLINE, single-sign] IMPL-EX SPD across snap-back: lambda_min(sym)={res['PI1_implex_min_eig']:.3e}>0 "
              f"({res['PI1_implex_SPD']}); Tier-1 at same state INDEFINITE lambda_min={res['PI1_tier1_min_eig']:.3e}<0 "
              f"({res['PI1_tier1_indefinite']})")
        print(f"  PI2 committed trajectory == Tier-1: sig_bar rel={res['PI2_commit_sig_bar_err']:.2e} "
              f"wt err={res['PI2_commit_wt_err']:.2e} ({res['PI2_commit_matches_tier1']})")
        print(f"  PI3 smooth-region order (>=3 levels): orders={[f'{o:.2f}' for o in res['PI3_orders']]} "
              f"min={res['PI3_min_order']:.2f} monotone={res['PI3_smooth_monotone']} "
              f"(onset global-max lag floors={res['PI3_onset_lag_floors']}) ({res['PI3_converges']})")
        print(f"  PI4 error monitor: softening max={res['PI4_err_softening']:.3e} pre-onset={res['PI4_err_preonset']:.2e} "
              f"({res['PI4_monitor_ok']})")
        print(f"  PI5 secant==d(sig_rep)/d(deps) rel={res['PI5_fd_consistency_rel']:.2e}; "
              f"SPD scope: single-sign min_eig={res['PI5_singlesign_min_eig']:.2e}>0, "
              f"MIXED-SIGN min_eig={res['PI5_mixedsign_min_eig']:.2e}<0 (pinned limitation) "
              f"({res['PI5_consistent_and_scope_pinned']})")
        print(f"  PI6 non-uniform dt (r-clamp): jump sig finite={res['PI6_jump_sig_finite']} "
              f"wt_x bounded={res['PI6_jump_wt_x_bounded']} SPD={res['PI6_jump_SPD']} "
              f"neg-dt no-backward={res['PI6_negdt_no_backward']} ({res['PI6_robust']})")
        print(f"  => P3 IMPL-EX GATE {'PASS' if ok else 'FAIL'}")
    return res


# ===========================================================================
# P3 Duvaut-Lions viscoplastic regularization (-eta, ADR 4.4)
# ---------------------------------------------------------------------------
# The Duvaut-Lions model relaxes the inviscid (rate-independent) plastic return toward the elastic
# trial over a characteristic time eta. Simo & Hughes (Computational Inelasticity, Box) backward-Euler
# closed form:  sigma_{n+1} = (sigma_trial + (dt/eta) sigma_bar_inviscid) / (1 + dt/eta)
#            =  (1-beta) sigma_trial + beta sigma_bar_inviscid ,   beta = dt/(eta+dt) in [0,1].
#   eta -> 0   (beta -> 1): the inviscid return, recovered BYTE-for-byte (the byte gate).
#   eta -> inf (beta -> 0): the frozen elastic trial (infinitely fast loading, no time to relax).
# We apply it at the PLASTIC (effective-stress) level (ADR: "Duvaut-Lions at the PLASTIC level"), so
# the EFFECTIVE stress and its hardening variable kappa_p relax; the damage then follows from the
# relaxed effective stress. The consistent tangent blends C_eff <- (1-beta)C_elastic + beta C_inviscid.
#
# Closed-form 1-D overstress oracle (the ADR's named validation): a scalar perfectly-plastic bar
# (yield sigY) under constant strain rate. The DISCRETE backward-Euler fixed point has overstress
#   sigma_steady - sigY = E * eps_rate * eta   EXACTLY (independent of dt) — see derivation in PV3.
# The CONTINUOUS solution is sigma(t) = sigY + E eps_rate eta (1 - exp(-(t-t_y)/eta)) for t > t_y.
# ===========================================================================
def duvaut_lions_1d_discrete(E, sigY, eps_rate, eta, dt, n):
    """Independent scalar Duvaut-Lions backward-Euler integrator, 1-D perfect plasticity from rest.
    Inviscid projection = clip(sigma_trial, -sigY, sigY); blend with beta=dt/(eta+dt). Returns (t, sigma)."""
    beta = dt / (eta + dt) if (eta > 0.0 and dt > 0.0) else 1.0
    sig = 0.0
    t = np.empty(n); s = np.empty(n)
    for k in range(n):
        sig_tr = sig + E * eps_rate * dt
        sig_bar = min(max(sig_tr, -sigY), sigY)          # 1-D inviscid return (perfect plasticity)
        sig = (1.0 - beta) * sig_tr + beta * sig_bar
        t[k] = (k + 1) * dt; s[k] = sig
    return t, s


def duvaut_lions_1d_analytic(E, sigY, eps_rate, eta, t):
    """Continuous Duvaut-Lions solution, 1-D perfect plasticity, constant strain rate from rest:
    elastic sigma=E eps_rate t until yield at t_y=sigY/(E eps_rate); then the overstress relaxes
    sigma(t) = sigY + E eps_rate eta (1 - exp(-(t-t_y)/eta))."""
    t = np.asarray(t, float)
    t_y = sigY / (E * eps_rate)
    return np.where(t <= t_y, E * eps_rate * t,
                    sigY + E * eps_rate * eta * (1.0 - np.exp(-(t - t_y) / eta)))


def _confined_compression_state(mp, Gf, Gc, lch, As, e11_end=-3.0e-3, n=120):
    """A CLEAN plastic, PRE-onset (omega=0) committed state + the next strain increment, for the eta
    tangent/overstress gates. Built from the uniaxial-STRESS mixed-control driver (which holds the
    effective lateral stress at ~0 and stays on the compressive meridian) — its diagonal total-strain
    path [eps11, eps_lat, eps_lat] is replayed through `damaged_step_tensor`, reproducing a genuinely
    plastic hardening state WITHOUT the oracle's uniaxial-STRAIN deep-compression apex chaos (kp<0,
    spuriously elastic). Returns (state, deps_probe, kp_probe, plastic_probe)."""
    d = drive_damaged_unified(mp, np.linspace(0.0, e11_end, n), Gf, Gc, lch, As)
    path = [np.array([d["eps11"][k], d["eps_lat"][k], d["eps_lat"][k], 0.0, 0.0, 0.0]) for k in range(n)]
    idx = next(k for k in range(1, n) if 0.5 < d["kp"][k] < 0.98 and d["wc"][k] < 1.0e-12)  # hardening, pre-damage
    st, _, _, _ = _advance_damaged(make_damage_state(mp), path[:idx], mp, Gf, Gc, lch, As)
    deps = path[idx] - path[idx - 1]
    _, kp_probe, plastic_probe, _ = return_map_tensor(st["sig_bar"], deps, mp, st["kp"])
    return st, deps, kp_probe, plastic_probe


def run_p3_eta_gate(E=30000.0, nu=0.2, fc=30.0, ft=3.0, Gf=0.1, Gc=5.0, As=2.0, verbose=True):
    """Duvaut-Lions viscoplastic (-eta) falsification battery (ADR 4.4). Oracle-only (numpy); the C++
    kernel port is a follow-up build PR. PV1 eta=0 byte-identical to the inviscid Tier-1 path; PV2 the
    scalar backward-Euler integrator converges to the CONTINUOUS closed-form overstress as dt->0; PV3
    the EXACT discrete steady overstress = E eps_rate eta (the closed-form 1-D oracle, dt-independent);
    PV4 the tensor kernel's relaxed effective stress IS the (1-beta)trial + beta inviscid blend;
    PV5 the viscous damaged tangent matches its numerical FD (PV5a) and reduces to the blended effective
    tangent pre-onset (PV5b); PV6 the overstress grows monotonically with eta (regularization signature)."""
    mp = make_material(E, nu, fc, ft)
    mp_eta = lambda eta: make_material(E, nu, fc, ft, eta=eta)
    nrm = lambda A: float(np.sqrt(np.sum(np.asarray(A) ** 2)))
    lch = 50.0
    res = {}

    # --- PV1: eta=0 is BYTE-identical to the inviscid Tier-1 damaged update (over a damaging path) ---
    st0 = make_damage_state(mp); st_e = make_damage_state(mp_eta(0.0))
    max_byte = 0.0
    for k in range(200):
        deps = np.array([4.0e-5, 0, 0, 0, 0, 0])          # uniaxial-strain tension into softening
        s_inv, st0, _ = damaged_step_tensor(st0, deps, mp, Gf, Gc, lch, As)
        s_eta, st_e, _ = damaged_step_tensor(st_e, deps, mp_eta(0.0), Gf, Gc, lch, As, dt=1.0)
        max_byte = max(max_byte, nrm(s_eta - s_inv))
    res["PV1_eta0_byte"] = max_byte
    res["PV1_byte_exact"] = bool(max_byte == 0.0)

    # --- PV2 + PV3: the closed-form 1-D overstress oracle ---
    sigY, eps_rate, eta = 30.0, 1.0e-3, 0.5
    # PV3 (EXACT): the discrete backward-Euler fixed point. In the plastic regime sig_bar=sigY:
    #   sig* = (1-beta) sig* + (1-beta) E eps_rate dt + beta sigY  =>  sig* - sigY = ((1-beta)/beta) E eps_rate dt
    #   (1-beta)/beta = eta/dt  =>  sig* - sigY = (eta/dt) E eps_rate dt = E eps_rate eta  (dt CANCELS).
    over_exact = E * eps_rate * eta
    res["PV3_overstress_target"] = over_exact
    pv3_err = []
    for dt in (1.0, 0.25, 0.05):                           # many steps to reach the fixed point
        n = int(60.0 / (eps_rate * E) / dt) + 4000         # well past yield, into steady state
        _, s = duvaut_lions_1d_discrete(E, sigY, eps_rate, eta, dt, n)
        pv3_err.append(abs((s[-1] - sigY) - over_exact) / over_exact)
    res["PV3_steady_rel_err"] = max(pv3_err)
    res["PV3_exact"] = bool(res["PV3_steady_rel_err"] < 1.0e-10)
    # PV2 (transient): the discrete blend IS backward-Euler of the Duvaut-Lions ODE (1/(1+dt/eta) per
    # step vs the exact exp(-dt/eta)) so it carries an O(dt) GLOBAL error that must converge at order 1.
    # Evaluate MID-transient (t_y + 2*eta, where exp(-2)~0.14 of the overstress is still relaxing — NOT
    # at steady state, where both would be exact and the order is undefined). t_y = sigY/(E*eps_rate) =
    # 1.0; pick T = t_y + 2*eta = 2.0 (a clean multiple of every dt so yield lands on a step boundary,
    # isolating the ODE-integration error from the yield-crossing error).
    t_y = sigY / (E * eps_rate)
    T = t_y + 2.0 * eta
    pv2_err = []
    for dt in (0.5, 0.25, 0.125):
        n = int(round(T / dt))
        t, s = duvaut_lions_1d_discrete(E, sigY, eps_rate, eta, dt, n)
        pv2_err.append(abs(s[-1] - float(duvaut_lions_1d_analytic(E, sigY, eps_rate, eta, t[-1]))))
    res["PV2_transient_errs"] = pv2_err
    res["PV2_order"] = float(np.log(pv2_err[0] / pv2_err[-1]) / np.log(4.0))   # dt halved twice => /4
    res["PV2_converges"] = bool(pv2_err[-1] < pv2_err[0] and res["PV2_order"] > 0.8)

    # --- PV4: the TENSOR kernel relaxed effective stress IS the independent (1-beta)trial+beta inviscid blend ---
    eta4, dt4 = 0.3, 1.0
    beta4 = dt4 / (eta4 + dt4)
    m4 = mp_eta(eta4)
    pv4 = []
    # tension and compression committed states, plus a fresh state, each probed with a plastic increment
    stT, _, _, _ = _advance_damaged(make_damage_state(m4), [np.array([2.0e-4 * i, 0, 0, 0, 0, 0]) for i in range(1, 30)], m4, Gf, Gc, lch, As)
    stC, _, _, _ = _advance_damaged(make_damage_state(m4), [np.array([-3.0e-4 * i, 0, 0, 0, 0, 0]) for i in range(1, 30)], m4, Gf, Gc, lch, As)
    for st, deps in ((make_damage_state(m4), np.array([3.0e-4, 0, 0, 0, 0, 0])),
                     (stT, np.array([2.0e-4, 0, 0, 0, 0, 0])),
                     (stC, np.array([-3.0e-4, 0, 0, 0, 0, 0])),
                     (stC, np.array([1.0e-4, 1.0e-4, 0, 0.5e-4, 0, 0]))):   # mixed/shear increment
        # the inviscid reference is the material's own eta = 0 step, not the bare return_map_tensor: at a tension-dead point
        # (stT) the inviscid return is the cut one (elastic tension part + return of the compressive remainder), and the
        # bare return only matched it because base's stT happened to return elastically (WP-299: under the exhaustion
        # clock stT reaches the cut with a plastic history and the bare return differed by 1.2e-3)
        _, st_inv, _ = damaged_step_tensor(st, deps, mp_eta(0.0), Gf, Gc, lch, As, dt=dt4)
        sig_bar_inv = st_inv["sig_bar"]
        sig_tr = elastic_pred_tensor(st["sig_bar"], deps, m4)
        blend = (1.0 - beta4) * sig_tr + beta4 * sig_bar_inv
        _, new_st, _ = damaged_step_tensor(st, deps, m4, Gf, Gc, lch, As, dt=dt4)
        pv4.append(nrm(new_st["sig_bar"] - blend) / max(nrm(blend), 1.0))
    res["PV4_blend_rel"] = max(pv4)
    res["PV4_is_blend"] = bool(res["PV4_blend_rel"] < 1.0e-12)

    # --- PV5: the viscous damaged consistent tangent ---
    # PV5a: analytic == numerical FD at a smooth viscous-damaged state (the C++ deliverable's check).
    eta5, dt5 = 0.4, 1.0
    m5 = mp_eta(eta5)
    st5, _, _, _ = _advance_damaged(make_damage_state(m5), [np.array([5.0e-5 * i, 0, 0, 0, 0, 0]) for i in range(1, 60)], m5, Gf, Gc, lch, As)
    deps5 = np.array([5.0e-5, 0, 0, 0, 0, 0])
    Ca = damaged_tangent_analytic(st5, deps5, m5, Gf, Gc, lch, As, dt=dt5)
    Cn = damaged_consistent_tangent(st5, deps5, m5, Gf, Gc, lch, As, dt=dt5)
    res["PV5a_fd_rel"] = nrm(Ca - Cn) / nrm(Cn)
    res["PV5a_ok"] = bool(res["PV5a_fd_rel"] < 1.0e-5)
    # PV5b: at a genuinely PLASTIC but PRE-onset step (omega=0) the viscous damaged tangent reduces to
    # the blended effective tangent (1-beta)C_el + beta C_eff_inviscid (D_dam=I and the -sig(x)domega
    # rank-updates vanish at omega=0). The state is a CLEAN confined-compression hardening state (NOT a
    # tautological elastic step — PV5b_plastic asserts the probe yields).
    beta5 = dt5 / (eta5 + dt5)
    stc, deps5b, _, plastic5b = _confined_compression_state(m5, Gf, Gc, lch, As)
    _, _, infob = damaged_step_tensor(stc, deps5b, m5, Gf, Gc, lch, As, dt=dt5)
    Cb = damaged_tangent_analytic(stc, deps5b, m5, Gf, Gc, lch, As, dt=dt5)
    Ceff_inv = consistent_tangent(stc["sig_bar"], deps5b, m5, stc["kp"], hardening=True)
    Cblend = (1.0 - beta5) * elastic_C(m5) + beta5 * Ceff_inv
    res["PV5b_plastic"] = bool(plastic5b)
    res["PV5b_omega"] = max(infob["wt"], infob["wc"])
    res["PV5b_rel"] = nrm(Cb - Cblend) / nrm(Cblend)
    res["PV5b_ok"] = bool(plastic5b and res["PV5b_omega"] < 1.0e-9 and res["PV5b_rel"] < 1.0e-9)

    # --- PV6: the overstress NORM grows monotonically with eta (the viscous-regularization signature) ---
    # At the clean confined-compression PLASTIC state, ||sig_visc - sig_inv|| = (1-beta)||sig_tr-sig_inv||
    # (the effective stress lags the rate-independent backbone) grows as eta increases (beta decreases)
    # and is > 0 whenever the step is plastic. The committed state is inviscid (built with eta=0).
    st6, deps6v, _, _ = _confined_compression_state(mp, Gf, Gc, lch, As)
    s_inv6, _, _, _ = return_map_tensor(st6["sig_bar"], deps6v, mp, st6["kp"])   # eta-independent inviscid backbone
    over = []
    for eta in (0.1, 0.5, 2.0, 10.0):
        me = mp_eta(eta)
        _, nst, _ = damaged_step_tensor(st6, deps6v, me, Gf, Gc, lch, As, dt=1.0)
        over.append(nrm(nst["sig_bar"] - s_inv6))           # overstress tensor norm above the backbone
    res["PV6_overstress"] = over
    res["PV6_monotone"] = bool(all(over[i + 1] > over[i] for i in range(len(over) - 1)) and over[0] > 0.0)

    ok = (res["PV1_byte_exact"] and res["PV2_converges"] and res["PV3_exact"]
          and res["PV4_is_blend"] and res["PV5a_ok"] and res["PV5b_ok"] and res["PV6_monotone"])
    res["PASS"] = bool(ok)
    if verbose:
        print(f"  E={E} nu={nu} fc={fc} ft={ft} Gf={Gf} Gc={Gc} As={As} lch={lch}")
        print(f"  PV1 eta=0 BYTE-identical to inviscid: max|dsig|={res['PV1_eta0_byte']:.1e} ({res['PV1_byte_exact']})")
        print(f"  PV2 1-D transient -> continuous closed form: errs={[f'{e:.2e}' for e in pv2_err]} "
              f"order={res['PV2_order']:.2f} ({res['PV2_converges']})")
        print(f"  PV3 [HEADLINE] 1-D EXACT steady overstress = E*eps_rate*eta = {over_exact:.4f}: "
              f"rel err={res['PV3_steady_rel_err']:.2e} ({res['PV3_exact']})")
        print(f"  PV4 tensor relaxed sig_bar == (1-beta)trial+beta inviscid: rel={res['PV4_blend_rel']:.2e} ({res['PV4_is_blend']})")
        print(f"  PV5a viscous damaged tangent analytic==FD: rel={res['PV5a_fd_rel']:.2e} ({res['PV5a_ok']})")
        print(f"  PV5b plastic={res['PV5b_plastic']} pre-onset (omega={res['PV5b_omega']:.1e}) == blended effective tangent: "
              f"rel={res['PV5b_rel']:.2e} ({res['PV5b_ok']})")
        print(f"  PV6 overstress NORM monotone in eta: {[f'{o:.3f}' for o in over]} ({res['PV6_monotone']})")
        print(f"  => P3 ETA GATE {'PASS' if ok else 'FAIL'}")
    return res


def run_vertex_gate(verbose=True):
    """VERTEX-return gate (WP concrete3d-oracle-diagnosis). Pins the dedicated hydrostatic-axis return
    (return_map_vertex) that replaced the aborted-iterate tension-apex teleport. Uses the OOFEM ConcreteDPM2
    regression parameters (con2dpm3/con2dpm4: E=30e9 nu=.15 fc=3e6 ft=1e6 e=.525 Df=.85 qh0=.3 Hp=.01, SI).
      V1 hydrostatic COMPRESSION yields on the closed [1-qh1] cap vertex: every step converged + plastic,
         |sigma| far below the elastic E/(1-2nu)*eps, kp increasing, f=0. Pre-fix: ELASTIC (-21.43 MPa at
         eps=-5e-4, every step a silent non-converged fallback). Reference: an independent numpy
         transcription of OOFEM ConcreteDPM2 with the Frobenius vertex-kappa gives -3.1396 / -4.8810 MPa at
         steps 1/5 (OOFEM itself: -2.9636 / -4.0676 with its 1/9 volumetric vertex-kappa factor).
      V2 hydrostatic TENSION converges under step refinement (1 vs 1000 substeps within 1e-2, 100 vs 1000
         4x closer: backward-Euler on kp). Pre-fix: the kp of the aborted Newton iterate made
         the damaged response drift (+1.08 / +0.80 / +0.82 / +0.91 MPa at 1/10/100/1000 substeps).
      V3 NO sign flip: over a random fuzz no converged return with a compressive mean trial stress lands on
         an all-tensile state (pre-fix: 4.6% of plastic fuzz trials did — admissible, so the PR #249 gate
         let them through).
      V4 the cone of normals delimits the vertex: a slightly off-axis trial still returns to the axis
         (rho=0), a strongly deviatoric one does not."""
    E, nu, fc, ft = 30.0e9, 0.15, 3.0e6, 1.0e6
    mp = make_material(E, nu, fc, ft, Df=0.85, e=0.525, qh0=0.3, Hp=0.01)
    res = {}
    # V1
    sig = np.zeros(6); kp = 0.0; ok = True; out = []
    for k in range(1, 6):
        sig, kp_new, plastic, conv = return_map_tensor(sig, np.array([-5.0e-4] * 3 + [0, 0, 0.0]), mp, kp)
        ok = ok and plastic and conv and kp_new > kp
        kp = kp_new
        f = yield_f(sig, fc, ft, mp["e"], qh1(kp, mp["qh0"], mp["Hp"]), qh2(kp, mp["Hp"]))
        ok = ok and abs(f) < 1.0e-9 and abs(sig[3]) + abs(sig[4]) + abs(sig[5]) == 0.0
        out.append(sig[0])
    res["V1_sigma_MPa"] = [s / 1e6 for s in out]
    res["V1_ok"] = bool(ok and abs(out[0] / 1e6 + 3.1396) < 1e-3 and abs(out[4] / 1e6 + 4.8810) < 1e-3
                        and abs(out[0]) < 0.2 * E / (1 - 2 * nu) * 5.0e-4)
    # V2
    def hyd_t(n):
        s = np.zeros(6); k = 0.0; c = True
        for _ in range(n):
            s, k, _, cv = return_map_tensor(s, np.array([1.0e-3 / n] * 3 + [0, 0, 0.0]), mp, k)
            c = c and cv
        return s[0], c
    s1, c1 = hyd_t(1); s100, c100 = hyd_t(100); s1000, c1000 = hyd_t(1000)
    res["V2_rel"] = abs(s1 - s1000) / abs(s1000)
    res["V2_rel100"] = abs(s100 - s1000) / abs(s1000)
    # backward-Euler on kp (xh at the end point) => a small step error that SHRINKS with refinement
    res["V2_ok"] = bool(c1 and c100 and c1000 and res["V2_rel"] < 1.0e-2 and res["V2_rel100"] < 0.25 * res["V2_rel"])
    # V3
    rng = np.random.default_rng(7)
    flips = conv_n = 0
    m30 = make_material(30000.0, 0.2, 30.0, 3.0, Df=1.0)
    for _ in range(3000):
        w = (rng.random(3) * 2.0 - 1.0) * 80.0
        sp, _, plastic, _, cv = return_map_hardening(w, m30, rng.random() * 1.2)
        if plastic and cv:
            conv_n += 1
            if np.mean(w) < 0.0 and np.min(sp) > 0.0:
                flips += 1
    res["V3_flips"] = flips; res["V3_converged"] = conv_n
    res["V3_ok"] = bool(flips == 0 and conv_n > 0)
    # V4 (committed plastic cap state, then a hydrostatic probe with a small / a large shear)
    sig = np.zeros(6); kp = 0.0
    for _ in range(3):
        sig, kp, _, _ = return_map_tensor(sig, np.array([-5.0e-4] * 3 + [0, 0, 0.0]), mp, kp)
    s_small, _, _, c_small = return_map_tensor(sig, np.array([-5.0e-4] * 3 + [1.0e-6, 0, 0.0]), mp, kp)
    s_big, _, _, c_big = return_map_tensor(sig, np.array([-5.0e-4] * 3 + [2.0e-3, 0, 0.0]), mp, kp)
    rho_small = invariants(s_small)[1]; rho_big = invariants(s_big)[1]
    res["V4_rho_small"] = rho_small; res["V4_rho_big"] = rho_big
    res["V4_ok"] = bool(c_small and rho_small < 1.0e-6 * fc and (not c_big or rho_big > 1.0e-3 * fc))
    res["PASS"] = bool(res["V1_ok"] and res["V2_ok"] and res["V3_ok"] and res["V4_ok"])
    if verbose:
        print(f"  V1 hydrostatic compression (cap vertex): sigma = {np.round(res['V1_sigma_MPa'], 4)} MPa  ok={res['V1_ok']}")
        print(f"  V2 hydrostatic tension vs 1000 substeps: rel(1) = {res['V2_rel']:.2e} rel(100) = {res['V2_rel100']:.2e}  ok={res['V2_ok']}")
        print(f"  V3 sign-flip fuzz: {flips} flips / {conv_n} converged  ok={res['V3_ok']}")
        print(f"  V4 cone: rho(small shear)={rho_small:.3e}  rho(large shear)={rho_big:.3e}  ok={res['V4_ok']}")
    return res


def run_tension_law_gate(verbose=True):
    """CDPM2 BILINEAR tension law gate (WP concrete3d-oracle-diagnosis; the nDMaterial default since then).
    Grassl et al. 2013 Fig.7 parameters (Gopalaratnam & Shah 1985): E=28 GPa nu=0.2 fc=40 ft=3.5 MPa
    GFt=55 J/m^2 h=0.1 m, CDPM2 defaults (e=0.525 Df=0.85 qh0=0.3 Hp=0.01); units MPa, mm, N/mm.
      T1 the uniaxial-tension softening reproduces the paper's CDPM2 curve (monotonic ENVELOPE of the
         published cyclic response, digitised from the vector figure) within 5% at 0.2/0.3/0.4 mm/m:
         0.957 / 0.769 / 0.580 MPa. The legacy exponential law gives 2.34 / 1.23 / 0.63 there.
      T2 ENERGY: total work to full separation  lch*int(sigma d eps) = Gf + lch*W_p,pre (the pre-peak
         plastic work, which CDPM2 does not regularize) + a residual of -1.4% (<3% gated): Eq.44 feeds the
         Frobenius norm ||d eps_p|| (> the axial plastic increment, lateral flow) into eps_i, so the law
         reaches its end a little early — inherent CDPM2 (OOFEM identical). Legacy 'exp' over-dissipates
         by +40% (its kdt2 = kdt - eps0 under-counts the crack opening by wt*eps0*h).
      T3 lch-objectivity of the damage dissipation (lch = 25/50/100 mm; 200 mm is beyond the bilinear
         snap-back limit h < wf1 ft/((ft-s1) eps0) = 120 mm for these parameters): spread < 1%.
      T4 the analytic damaged tangent == its numerical FD on bilinear branch-1 and branch-2 states."""
    E, nu, fc, ft, Gf = 28000.0, 0.2, 40.0, 3.5, 0.055
    res = {}
    env = [(0.2, 0.957), (0.3, 0.769), (0.4, 0.580)]      # Fig.7 CDPM2 envelope (MPa at mm/m)

    def uni(law, lch, emax=1.2e-3, n=1201):
        mp = make_material(E, nu, fc, ft, Df=0.85, e=0.525, qh0=0.3, Hp=0.01, tension_law=law)
        d = drive_damaged_unified(mp, np.linspace(0.0, emax, n), Gf, 1.0, lch, 15.0)
        s, e = np.array(d["sig11"]), np.array(d["eps11"])
        # pre-peak plastic work: sigma * d eps_p on the undamaged (wt=0) part of the path
        epl = e - np.array(d["sig_eff"]) / E
        pre = np.array(d["wt"]) <= 0.0
        wp_pre = float(np.sum(0.5 * (s[1:] + s[:-1]) * np.diff(epl) * pre[1:]))
        return mp, s, e, lch * float(np.trapezoid(s, e)), lch * wp_pre

    _, s, e, W, Wp = uni("bilinear", 100.0)
    res["T1_sigma"] = [float(np.interp(em * 1e-3, e, s)) for em, _ in env]
    res["T1_rel"] = [abs(v - r) / r for v, (_, r) in zip(res["T1_sigma"], env)]
    res["T1_ok"] = bool(max(res["T1_rel"]) < 0.05 and s[-1] < 1e-4 * ft)   # omega <= 1-1e-6 (B2) leaves a 1e-6 residual
    res["T2_W"] = W; res["T2_Wp_pre"] = Wp
    res["T2_residual"] = (W - Wp - Gf) / Gf
    _, se, ee, We, Wpe = uni("exp", 100.0)
    res["T2_exp_excess"] = (We - Wpe - Gf) / Gf
    res["T2_ok"] = bool(abs(res["T2_residual"]) < 0.03 and res["T2_exp_excess"] > 0.2)
    dis = []
    for lch in (25.0, 50.0, 100.0):
        _, s_, e_, W_, Wp_ = uni("bilinear", lch, emax=9.0e-4 * 100.0 / lch, n=1201)
        dis.append(W_ - Wp_)
    res["T3_dissipation"] = dis
    res["T3_ok"] = bool((max(dis) - min(dis)) / Gf < 0.01 and max(abs(x - Gf) for x in dis) / Gf < 0.03)
    # T4 tangent (uniaxial-STRAIN tension path into branch 1 and branch 2)
    mpb = make_material(E, nu, fc, ft, Df=0.85, e=0.525, qh0=0.3, Hp=0.01, tension_law="bilinear")
    rels = []
    for e_end in (1.6e-4, 3.0e-4):
        st = make_damage_state(mpb)
        st, _, wts, _ = _advance_damaged(st, [np.array([x, 0, 0, 0, 0, 0]) for x in np.linspace(0, e_end, 400)],
                                         mpb, Gf, 1.0, 100.0, 15.0)
        deps = np.array([2.0e-7, 0, 0, 0, 0, 0])
        Ca = damaged_tangent_analytic(st, deps, mpb, Gf, 1.0, 100.0, 15.0)
        Cn = damaged_consistent_tangent(st, deps, mpb, Gf, 1.0, 100.0, 15.0)
        rels.append(float(np.sqrt(np.sum((Ca - Cn) ** 2)) / np.sqrt(np.sum(Cn ** 2))))
    res["T4_rel"] = rels
    res["T4_ok"] = bool(max(rels) < 1.0e-5)
    res["PASS"] = bool(res["T1_ok"] and res["T2_ok"] and res["T3_ok"] and res["T4_ok"])
    if verbose:
        print("  T1 Fig.7 envelope: " + "  ".join(f"{em} mm/m: {v:.3f} (paper {r:.3f})" for (em, r), v in zip(env, res["T1_sigma"]))
              + f"  ok={res['T1_ok']}")
        print(f"  T2 energy: W={W*1e3:.2f} J/m2 = Gf {Gf*1e3:.1f} + pre-peak plastic {Wp*1e3:.2f} + residual "
              f"{res['T2_residual']*100:+.2f}%   (legacy exp excess {res['T2_exp_excess']*100:+.1f}%)  ok={res['T2_ok']}")
        print(f"  T3 lch 25/50/100: damage dissipation = {[round(x*1e3, 3) for x in dis]} J/m2  ok={res['T3_ok']}")
        print(f"  T4 analytic vs FD tangent (branch 1 / 2): {rels}  ok={res['T4_ok']}")
    return res


# ---------------------------------------------------------------------------
# Gc = PHYSICAL compressive fracture energy (WP concrete3d-oracle-diagnosis). The CDPM2 compressive law is
# in STRAIN form, sigma_c = f exp(-(kdc1 + wc kdc2)/eps_fc), with the plastic driver kdc1 = sum alpha_c beta_c
# ||d eps_p||/x_s (Eq.48/50): beta_c ~ ft/(fc sqrt(1+2Df^2)) and x_s = As in uniaxial compression scale the
# driver, so the legacy mapping eps_fc = Gc/(fc lch) dissipates ~(x_s/beta_c)/(||d eps_p||/d eps_p,11) ~ 14x Gc
# per unit crack area (Grassl 2013 Sec.5 itself only writes G_Fc = fc eps_fc l_c As). Because the uniaxial
# stress-strain response depends on eps_fc but NOT on lch (lch only enters through eps_fc), the post-peak
# energy per unit VOLUME g(eps_fc) = int_peak sigma d(eps - sigma/E) is a material function; Gc per unit area
# = lch g(eps_fc). calibrate_eps_fc_table tabulates g on a log grid of eps_fc with the SAME single-step
# contract the C++ kernel uses (confined_step, hoop_K=0 == driveConfinedFiber free uniaxial stress), and
# eps_fc_from_gc inverts it (log-log interpolation) for the target Gc/lch. Mirrored by the C++
# calibrateEpsFcTable / epsFcFromGc (the wrapper default; -epsFc bypasses it).
# ---------------------------------------------------------------------------
GC_TABLE_N = 8
GC_TABLE_LO, GC_TABLE_HI = 0.01, 3.0          # eps_fc range in units of fc/E (the elastic peak strain)


def compression_energy_density(mp, eps_fc, Gf, As=2.0, max_steps=20000):
    """Post-peak dissipated energy per unit volume in uniaxial compression for a DIRECT eps_fc:
    g = int_{peak}^{end} sigma d(eps11 - sigma/E) (+ an exponential tail estimate), driven with
    confined_step(hoop_K=0) (free uniaxial stress) at a FIXED axial step fc/(20E) (the fork's compressive
    response is step-converged to ~1.5% there; an adaptive step invited return-map failures that
    corrupt the integral). Stops at sigma < 1% of the peak (tail sigma^2/|d sigma/d eps_inel| added) or at
    max_steps. Returns (g, sigma_peak, n_steps)."""
    m = dict(mp); m["eps_fc"] = eps_fc
    E, fc = m["E"], m["fc"]
    st = _confined_state0()
    de = fc / (20.0 * E)
    e11 = 0.0
    s_prev = 0.0; einel_prev = 0.0
    peak = 0.0; post = False; g = 0.0
    n = 0
    for n in range(1, max_steps + 1):
        e11 -= de
        sig, _p, st, _d = confined_step(st, e11, m, Gf, 1.0, 1.0, As, 0.0, 1.0e30)
        s = -float(sig[0]); e = -e11
        einel = e - s / E
        if s > peak and not post:
            peak = s
        elif s < peak:
            post = True
        if post:
            g += 0.5 * (s + s_prev) * (einel - einel_prev)
            if s < 0.01 * peak or n == max_steps:
                ds = s_prev - s
                if ds > 0.0:                                   # exponential tail beyond the stop
                    g += s * s * (einel - einel_prev) / ds
                break
        s_prev, einel_prev = s, einel
    return g, peak, n


def calibrate_eps_fc_table(mp, Gf, As=2.0, npts=GC_TABLE_N):
    """Tabulate g(eps_fc) on a log grid eps_fc = (fc/E) * logspace(lo, hi) — returns (eps_fc[], g[])."""
    base = mp["fc"] / mp["E"]
    lo, hi = np.log(GC_TABLE_LO), np.log(GC_TABLE_HI)
    efc = [base * float(np.exp(lo + (hi - lo) * k / (npts - 1))) for k in range(npts)]
    g = [compression_energy_density(mp, x, Gf, As)[0] for x in efc]
    return efc, g


def eps_fc_from_gc(table, Gc, lch):
    """Invert the monotone g(eps_fc) table for g = Gc/lch (log-log linear; clamped to the table ends).
    Returns (eps_fc, status): status 0 inside, -1 below (Gc too small for this lch: brittle / snap-back
    limit, clamped to the smallest eps_fc), +1 above (clamped to the largest)."""
    efc, g = table
    tgt = Gc / lch
    if tgt <= g[0]:
        return efc[0], -1
    if tgt >= g[-1]:
        return efc[-1], 1
    for k in range(1, len(g)):
        if tgt <= g[k]:
            t = (np.log(tgt) - np.log(g[k - 1])) / (np.log(g[k]) - np.log(g[k - 1]))
            return float(np.exp(np.log(efc[k - 1]) + t * (np.log(efc[k]) - np.log(efc[k - 1])))), 0
    return efc[-1], 1


def run_gc_energy_gate(verbose=True):
    """Gc-as-energy gate. Fork wrapper defaults (Df=1, As=2, qh0=0.3, Hp=0.5), E=30 GPa nu=0.2 fc=30 ft=3 MPa,
    Gf=0.1 N/mm (units MPa/mm). G1: for three (Gc, lch) pairs the single-element uniaxial compression
    dissipates Gc (post-peak lch*int sigma d eps_inel) within 5% when eps_fc comes from the calibration table.
    G2: the legacy mapping eps_fc = Gc/(fc lch) over-dissipates by >5x (the defect). G3: a direct eps_fc
    (the wrapper's -epsFc) reproduces the legacy Gc/(fc lch) path byte-for-byte."""
    E, nu, fc, ft, Gf, As = 30000.0, 0.2, 30.0, 3.0, 0.1, 2.0
    mp = make_material(E, nu, fc, ft, Df=1.0, qh0=0.3, Hp=0.5)
    table = calibrate_eps_fc_table(mp, Gf, As)
    res = {"table": table}
    rows = []
    for Gc, lch in ((30.0, 100.0), (10.0, 50.0), (40.0, 50.0)):
        efc, stt = eps_fc_from_gc(table, Gc, lch)
        g, pk, n = compression_energy_density(mp, efc, Gf, As)
        g_leg, _, _ = compression_energy_density(mp, Gc / (fc * lch), Gf, As)
        rows.append((Gc, lch, efc, stt, lch * g, lch * g_leg))
    res["G1_rel"] = [abs(r[4] - r[0]) / r[0] for r in rows]
    res["G1_ok"] = bool(max(res["G1_rel"]) < 0.05 and all(r[3] == 0 for r in rows))
    res["G2_legacy_ratio"] = [r[5] / r[0] for r in rows]
    res["G2_ok"] = bool(min(res["G2_legacy_ratio"]) > 5.0)
    # G3: direct eps_fc == legacy Gc/(fc lch) byte-for-byte (damaged_step_tensor on a compression path)
    Gc3, lch3 = 30.0, 100.0
    mdir = dict(mp); mdir["eps_fc"] = Gc3 / (fc * lch3)
    sa = make_damage_state(mp); sb = make_damage_state(mdir); same = True
    for k in range(1, 80):
        d6 = np.array([-5.0e-5, 1.2e-5, 1.2e-5, 0, 0, 0.0])
        s1, sa, _ = damaged_step_tensor(sa, d6, mp, Gf, Gc3, lch3, As)
        s2, sb, _ = damaged_step_tensor(sb, d6, mdir, Gf, Gc3, lch3, As)
        same = same and bool(np.array_equal(s1, s2))
    res["G3_byte"] = same
    res["rows"] = rows
    res["PASS"] = bool(res["G1_ok"] and res["G2_ok"] and res["G3_byte"])
    if verbose:
        for (Gc, lch, efc, stt, G, Gl), rl in zip(rows, res["G1_rel"]):
            print(f"  Gc={Gc:6.1f} N/mm lch={lch:6.1f} mm -> eps_fc={efc:.4e} (status {stt}): dissipated {G:7.3f} "
                  f"({rl*100:+.2f}%)   legacy eps_fc=Gc/(fc lch) -> {Gl:8.2f} ({Gl/Gc:.1f}x)")
        print(f"  G3 -epsFc == legacy byte-for-byte: {same}   PASS={res['PASS']}")
    return res


def _uniaxial_stress_step(st, exx, mp, Gf, Gc, lch, As):
    """Uniaxial-STRESS damaged step: eps_xx prescribed, eps_yy = eps_zz bracketed-bisected so the NOMINAL
    lateral stress vanishes (the bracket grows outward from the elastic guess). Returns (sig, state, info)."""
    lat0 = st["eps"][1]
    dexx = exx - st["eps"][0]

    def ev(lat):
        e6 = np.array([exx, lat, lat, 0.0, 0.0, 0.0])
        return damaged_step_tensor(st, e6 - st["eps"], mp, Gf, Gc, lch, As)

    g = lambda lat: ev(lat)[0][1]
    guess = lat0 - mp["nu"] * dexx
    h = abs(dexx) * 0.05 + 1.0e-10
    a, b = guess - h, guess + h
    fa, fb = g(a), g(b)
    k = 0
    while fa * fb > 0.0 and k < 80:
        h *= 1.3
        a, b = guess - h, guess + h
        fa, fb = g(a), g(b)
        k += 1
    m = 0.5 * (a + b)
    for _ in range(200):
        m = 0.5 * (a + b)
        fm = g(m)
        if abs(fm) < 1.0e-9 * mp["fc"] or b - a < 1.0e-16:
            break
        if fa * fm <= 0.0:
            b, fb = m, fm
        else:
            a, fa = m, fm
    return ev(m)


def _run_flow_potential_gate_impl(verbose=True, fuzz_n=1500):
    """B1 — the FULL CDPM2 plastic potential (Eq.22-29) replacing the v1 always-dilatant flow.
      F1 the analytic gradient (dg/dsigV, dg/drho) and its Hessian rows == central FD of the potential value
         (grad < 1e-6, Hessian < 1e-4 relative) at cap / pre-peak / post-peak / tension / deep-compression states;
         on the closed cap the volumetric flow is COMPACTIVE (dg/dsigV < 0).
      F2 OOFEM con2dpm2 uniaxial compression (SI, eps_fc = 1e-4, bilinear, 10 sub-steps per 5e-4 step): step 1
         == the independent numpy transcription of OOFEM ConcreteDPM2 at the same sub-steps (-2.7895, 0.5 %) —
         the PLASTICITY is now OOFEM's; step 5 within 5 % of that transcription's -1.3222 (the residual is the
         fork's compressive damage driver, ADR-31 §11-4b). OOFEM's own -2.545/-1.682 are ONE-step values; the
         step-converged CDPM2 is -2.82/-1.26. Legacy flow: step 5 is >15 % off (discriminating).
      F3 Kupfer -1/0 (Grassl Fig.9: E=32e9-equivalent MPa units, fc=32.8, ft=3.3, As=1.5, Hp=0.01, e=0.525,
         Df=0.85): peak -32.81 MPa at -2.19 mm/m reproduced (peak 2 %, strain 15 %; legacy peaks at -1.50);
         post-peak with eps_fc = 6e-4 within 5 % of the paper curve (-30.05 at -3, -28.96 at -3.29 mm/m). With
         the paper's stated eps_fc = 1e-4, BOTH this kernel and the OOFEM transcription give ~-13..-19 MPa at -3
         mm/m (reported, not gated) — the figure is not reproducible with 1e-4 in OOFEM's CDPM2 either.
      F4 fuzz (fuzz_n random committed-origin tensor increments, random kappa_p in [0,1.5]: generic, deep
         near-axis compression, uniaxial-ish compression) with sub-incrementation: 0 failed returns, 0 sign flips."""
    res = {}
    # F1
    mp = make_material(30000.0, 0.2, 30.0, 3.0, Df=0.85, e=0.525, qh0=0.3, Hp=0.01, flow_potential="cdpm2")
    wg = wh = 0.0
    for (sV, rho, kp) in [(-40., 5., 0.1), (-20., 20., 0.5), (-10., 24.5, 0.95), (-10., 24.5, 1.5), (2., 5., 0.3),
                          (1., 2., 3.), (-60., 1., 0.05), (-5., 30., 0.8)]:
        gs, gr, dgs, dgr = cdpm2_potential_derivs(sV, rho, kp, mp)
        h = 1.0e-6
        fs = (cdpm2_potential(sV + h, rho, kp, mp) - cdpm2_potential(sV - h, rho, kp, mp)) / (2 * h)
        fr = (cdpm2_potential(sV, rho + h, kp, mp) - cdpm2_potential(sV, rho - h, kp, mp)) / (2 * h)
        wg = max(wg, abs(fs - gs) / abs(gs), abs(fr - gr) / abs(gr))
        for j, dd in enumerate([(h, 0, 0), (0, h, 0), (0, 0, 1.0e-7)]):
            p = cdpm2_potential_derivs(sV + dd[0], rho + dd[1], kp + dd[2], mp)
            m = cdpm2_potential_derivs(sV - dd[0], rho - dd[1], kp - dd[2], mp)
            d = 2.0 * sum(dd)
            wh = max(wh, abs((p[0] - m[0]) / d - dgs[j]) / max(abs(dgs[j]), 1e-9 * abs(gs)),
                     abs((p[1] - m[1]) / d - dgr[j]) / max(abs(dgr[j]), 1e-9 * abs(gr)))
    cap_gs = cdpm2_potential_derivs(-40.0, 5.0, 0.1, mp)[0]
    res.update(F1_grad=wg, F1_hess=wh, F1_cap_dgdsigV=cap_gs,
               F1_ok=bool(wg < 1e-6 and wh < 1e-4 and cap_gs < 0.0))
    # F2 OOFEM con2dpm2
    def uni(m, Gf, Gc, lch, As, inc, nsteps, sub):
        st = make_damage_state(m); out = []; nf = 0
        for k in range(1, nsteps + 1):
            for j in range(sub):
                s, st, info = _uniaxial_stress_step(st, inc * ((k - 1) + (j + 1) / sub), m, Gf, Gc, lch, As)
                nf += (not info["conv"])
            out.append((st["eps"][0], s[0]))
        return out, nf
    f2 = {}
    for flow in ("cdpm2", "legacy"):
        m = make_material(30e9, 0.15, 3e6, 1e6, Df=0.85, e=0.525, qh0=0.3, Hp=0.01, tension_law="bilinear",
                          eps_fc=1e-4, flow_potential=flow, max_subincr=10)
        o, nf = uni(m, 210.95, 30.0, 0.1, 5.0, -5e-4, 5, 10)
        f2[flow] = (o[0][1] / 1e6, o[4][1] / 1e6, nf)
    # ONE sub-step per 5e-4 step (the far-outside trial; the coordinator's C++ -3.22 MPa regression): step 1 must
    # equal OOFEM's own regression value (-2.5448) and the OOFEM transcription (-2.5457) — the globalized Newton
    # converges the DIRECT return here instead of dropping into the sub-increment fallback.
    m1 = make_material(30e9, 0.15, 3e6, 1e6, Df=0.85, e=0.525, qh0=0.3, Hp=0.01, tension_law="bilinear",
                       eps_fc=1e-4, flow_potential="cdpm2", max_subincr=10)
    o1, nf1 = uni(m1, 210.95, 30.0, 0.1, 5.0, -5e-4, 5, 1)
    f2["cdpm2_1sub"] = (o1[0][1] / 1e6, o1[4][1] / 1e6, nf1)
    res["F2"] = f2
    res["F2_ok"] = bool(abs(f2["cdpm2"][0] / -2.7895 - 1) < 0.005 and abs(f2["cdpm2"][1] / -1.3222 - 1) < 0.05
                        and abs(f2["legacy"][1] / -1.3222 - 1) > 0.15 and f2["cdpm2"][2] == 0
                        and abs(f2["cdpm2_1sub"][0] / -2.5448 - 1) < 0.005 and nf1 == 0)
    # F3 Kupfer -1/0 (MPa, mm)
    f3 = {}
    for flow, efc in (("cdpm2", 1e-4), ("cdpm2", 6e-4), ("legacy", 1e-4)):
        m = make_material(32000.0, 0.2, 32.8, 3.3, Df=0.85, e=0.525, qh0=0.3, Hp=0.01, tension_law="bilinear",
                          eps_fc=efc, flow_potential=flow, max_subincr=10)
        o, nf = uni(m, 0.1, 1.0, 100.0, 1.5, -1e-4, 42, 1)
        e = -np.array([x[0] for x in o]) * 1e3; s = np.array([x[1] for x in o]); i = int(np.argmin(s))
        f3[(flow, efc)] = (s[i], -e[i], float(np.interp(3.0, e, s)), float(np.interp(3.29, e, s)),
                           float(np.interp(4.0, e, s)), nf)
    a, b = f3[("cdpm2", 1e-4)], f3[("cdpm2", 6e-4)]
    res["F3"] = f3
    res["F3_ok"] = bool(abs(a[0] / -32.81 - 1) < 0.02 and abs(a[1] / -2.19 - 1) < 0.15
                        and abs(b[2] / -30.05 - 1) < 0.05 and abs(b[3] / -28.96 - 1) < 0.05
                        and abs(f3[("legacy", 1e-4)][1] / -2.19 - 1) > 0.15 and a[5] == 0 and b[5] == 0)
    # F4 fuzz
    mf = make_material(30000.0, 0.2, 30.0, 3.0, Df=0.85, e=0.525, qh0=0.3, Hp=0.01, flow_potential="cdpm2",
                       max_subincr=10)
    rng = np.random.default_rng(3)
    nf = flips = pl = 0
    for t in range(fuzz_n):
        mode = t % 3
        if mode == 0:
            d = (rng.random(6) * 2 - 1) * 3e-3; d[3:] *= 0.5
        elif mode == 1:
            v = -rng.random() * 6e-3
            d = np.array([v, v, v, 0, 0, 0.0]) + (rng.random(6) * 2 - 1) * 2e-4
        else:
            d = np.array([-rng.random() * 4e-3, (rng.random() * 2 - 1) * 1e-3, (rng.random() * 2 - 1) * 1e-3, 0, 0, 0.0])
        with np.errstate(all="ignore"):
            s, k, p, c = return_map_tensor(np.zeros(6), d, mf, rng.random() * 1.5)
        pl += bool(p)
        nf += (not c)
        tr = elastic_pred_tensor(np.zeros(6), d, mf)
        if c and p and tr[:3].sum() < 0 and np.linalg.eigvalsh(voigt_to_mat(s)).min() > 0:
            flips += 1
    res.update(F4_plastic=pl, F4_failed=nf, F4_flips=flips, F4_ok=bool(nf == 0 and flips == 0 and pl > fuzz_n // 3))
    res["PASS"] = bool(res["F1_ok"] and res["F2_ok"] and res["F3_ok"] and res["F4_ok"])
    if verbose:
        print(f"  F1 potential FD: grad {wg:.1e} hess {wh:.1e}; cap dg/dsigV = {cap_gs:+.3e} (compactive)  ok={res['F1_ok']}")
        print(f"  F2 con2dpm2 (10 sub): cdpm2 {f2['cdpm2'][0]:+.4f}/{f2['cdpm2'][1]:+.4f}  legacy {f2['legacy'][0]:+.4f}/"
              f"{f2['legacy'][1]:+.4f}  (OOFEM-transcription -2.7895/-1.3222; OOFEM 1-step -2.545/-1.682)  ok={res['F2_ok']}")
        print(f"     1 sub-step: {f2['cdpm2_1sub'][0]:+.4f}/{f2['cdpm2_1sub'][1]:+.4f} (OOFEM -2.5448/-1.6820; transcription -2.5457/-1.6183)")
        for key, v in f3.items():
            print(f"  F3 Kupfer {key}: peak {v[0]:.2f} at {v[1]:.2f} mm/m  s(-3)={v[2]:.2f} s(-3.29)={v[3]:.2f} s(-4)={v[4]:.2f}")
        print(f"  F4 fuzz {fuzz_n}: plastic {pl}, failed {nf}, sign flips {flips}  ok={res['F4_ok']}   PASS={res['PASS']}")
    return res


def _run_compression_drive_gate_impl(verbose=True):
    """B2 — CDPM2 compressive damage drive (Grassl 2013 Eq.47-49/53/55; OOFEM computeDamage).
      G1 OOFEM con2dpm2 (SI, eps_fc 1e-4, CDPM2 flow, 10 sub-steps): step 5 == the independent OOFEM
         transcription (-1.3222) to 0.5 % (the legacy drive gives -1.3482).
      G2 confined compression sigma3/fc = 0.05 / 0.10 (stress-controlled lateral): the nominal stress is
         CONTINUOUS at damage onset (largest step change within +-3 steps of onset < 0.5 % of the peak, 25e-6
         strain per step) and the peak equals the CDPM2 failure-surface strength to 1 %; the legacy drive drops
         by > 10 % of the peak in ONE step (fcc -> fc: 8.4 / 15.7 MPa).
      G3 analytic damaged tangent == FD at a CDPM2-drive softening state (confined, wc ~ 0.3)."""
    res = {}
    m = make_material(30e9, 0.15, 3e6, 1e6, Df=0.85, e=0.525, qh0=0.3, Hp=0.01, tension_law="bilinear",
                      eps_fc=1e-4, flow_potential="cdpm2", max_subincr=10, compression_drive="cdpm2")
    st = make_damage_state(m)
    for k in range(1, 6):
        for j in range(10):
            s, st, _ = _uniaxial_stress_step(st, -5e-4 * ((k - 1) + (j + 1) / 10), m, 210.95, 30.0, 0.1, 5.0)
    res["G1_step5"] = s[0] / 1e6
    res["G1_ok"] = bool(abs(res["G1_step5"] / -1.3222 - 1) < 0.005)
    g2 = {}
    for drive in ("cdpm2", "legacy"):
        mc = make_material(30000.0, 0.2, 30.0, 3.0, Df=0.85, e=0.525, qh0=0.3, Hp=0.01, tension_law="bilinear",
                           eps_fc=1e-3, flow_potential="cdpm2", max_subincr=10, compression_drive=drive)
        for r in (0.05, 0.10):
            d = drive_damaged_unified(mc, np.linspace(0, -0.012, 480), 0.1, 1.0, 100.0, 2.0, sigma3=r * 30.0)
            sg, wc = np.array(d["sig11"]), np.array(d["wc"])
            i0 = int(np.argmax(wc > 0.0))
            jump = max(abs(sg[i + 1] - sg[i]) for i in range(max(i0 - 3, 0), min(i0 + 3, len(sg) - 1)))
            typ = float(np.median(np.abs(np.diff(sg[max(i0 - 40, 1):i0]))))
            g2[(drive, r)] = (float(sg.min()), confined_strength_analytic(mc, r * 30.0), jump, typ, i0)
    res["G2"] = g2
    res["G2_ok"] = bool(all(g2[("cdpm2", r)][2] < 0.005 * abs(g2[("cdpm2", r)][0])
                            and abs(-g2[("cdpm2", r)][0] / g2[("cdpm2", r)][1] - 1) < 0.01 for r in (0.05, 0.10))
                        and all(g2[("legacy", r)][2] > 0.1 * abs(g2[("legacy", r)][0]) for r in (0.05, 0.10)))
    mt = make_material(30000.0, 0.2, 30.0, 3.0, Df=0.85, e=0.525, qh0=0.3, Hp=0.01, tension_law="bilinear",
                       eps_fc=2e-4, flow_potential="cdpm2", max_subincr=10, compression_drive="cdpm2")
    d = drive_damaged_unified(mt, np.linspace(0, -6e-3, 150), 0.1, 5.0, 50.0, 2.0, sigma3=0.6)
    i = int(np.argmax(np.array(d["wc"]) > 0.3))
    path = [np.array([d["eps11"][k], d["eps_lat"][k], d["eps_lat"][k], 0, 0, 0]) for k in range(i)]
    sst, _, _, _ = _advance_damaged(make_damage_state(mt), path, mt, 0.1, 5.0, 50.0, 2.0)
    dps = np.array([d["eps11"][i] - d["eps11"][i - 1], d["eps_lat"][i] - d["eps_lat"][i - 1],
                    d["eps_lat"][i] - d["eps_lat"][i - 1], 0, 0, 0])
    Ca = damaged_tangent_analytic(sst, dps, mt, 0.1, 5.0, 50.0, 2.0)
    Cn = damaged_consistent_tangent(sst, dps, mt, 0.1, 5.0, 50.0, 2.0)
    res["G3_rel"] = float(np.sqrt(np.sum((Ca - Cn) ** 2) / np.sum(Cn ** 2)))
    res["G3_ok"] = bool(res["G3_rel"] < 1e-4)
    res["PASS"] = bool(res["G1_ok"] and res["G2_ok"] and res["G3_ok"])
    if verbose:
        print(f"  G1 con2dpm2 (10 sub) step 5: {res['G1_step5']:+.4f} (OOFEM transcription -1.3222)  ok={res['G1_ok']}")
        for k, v in g2.items():
            print(f"  G2 {k}: peak {v[0]:.2f} (CDPM2 surface {-v[1]:.2f}), onset step {v[4]}: max jump {v[2]:.3f} MPa "
                  f"vs typical {v[3]:.3f}")
        print(f"  G3 analytic vs FD damaged tangent: {res['G3_rel']:.2e}   PASS={res['PASS']}")
    return res


def run_p2_gate(E=30000.0, nu=0.2, fc=30.0, ft=3.0, Gf=0.1, verbose=True):
    mp = make_material(E, nu, fc, ft)
    eps0 = ft / E
    res = {}

    # UNITS: ft,E in MPa, Gf in N/mm, lch in mm => eps_f = Gf/(ft*lch) is a small strain (mm-scale
    # lch). This keeps softening at small strain, well BELOW the tensile-apex regime (the oracle's
    # return still apex-teleports in deep tension; the C++ kernel bails safe — kept apart here).
    # D1: nominal uniaxial-tension response PEAKS at ft (P1 alone is monotonic — no peak) then
    # softens to ~0 with wt -> 1.  (lch=50 => eps_f=6.7e-4 => full softening ~ eps_tot 0.005)
    d = drive_uniaxial_tension_damaged(mp, np.linspace(0, 0.008, 3000), Gf, lch=50.0)
    res["D1_peak"] = float(np.max(d["sig11"]))
    res["D1_peak_err"] = abs(res["D1_peak"] / ft - 1.0)
    res["D1_softens"] = bool(d["sig11"][-1] < 0.05 * ft and d["wt"][-1] > 0.9)
    # plasticity-alone effective stress keeps RISING (monotonic, no peak) — the peak is damage
    res["D1_eff_monotone"] = bool(d["sig_eff"][-1] > d["sig_eff"][np.argmax(d["sig11"])])
    # D0 (onset coincidence, PR #261 review): damage must initiate at kappa_p=1 / sig_eff=ft, NOT a
    # by-product. Directly gate kp at the first damaging step (was unverified — onset eps0*2 used to pass).
    di = np.argmax(d["wt"] > 1.0e-9)
    res["D0_kp_at_onset"] = float(d["kp"][di]) if d["wt"][di] > 1.0e-9 else -1.0
    res["D0_seff_at_onset"] = float(d["sig_eff"][di]) if d["wt"][di] > 1.0e-9 else 0.0
    res["D0_ok"] = bool(abs(res["D0_kp_at_onset"] - 1.0) < 0.05 and abs(res["D0_seff_at_onset"] / ft - 1.0) < 0.05)

    # D2 — crack-band SOFTENING-LAW lch-scaling (NOT independent objectivity). The damage softening
    # sig_nom = ft*exp(-eps_i/eps_f) with eps_f = Gf/(ft*lch) gives int sig_nom d eps_i = ft*eps_f =
    # Gf/lch BY CONSTRUCTION — so this verifies the eps_f WIRING (the DAMAGE dissipation is correctly
    # regularized to Gf), it does NOT independently prove FE size-objectivity (PR #261 review: that
    # integral is tautological w.r.t. eps_i). The honest FE-objectivity check is D3.
    gf_lch = {}
    for lch in (50.0, 100.0, 200.0):
        dd = drive_uniaxial_tension_damaged(mp, np.linspace(0, 0.008, 3000), Gf, lch)
        epsi = dd["epsi"]
        area = float(np.sum(0.5 * (dd["sig11"][1:] + dd["sig11"][:-1]) * np.diff(epsi)))   # trapz
        gf_lch[lch] = area * lch
    res["D2_gf_lch"] = gf_lch
    res["D2_max_rel_err"] = max(abs(gf_lch[l] / Gf - 1.0) for l in gf_lch)

    # D3 — HONEST FE-visible energy diagnostic (PR #261 review; REPORTED, not gated). The FE-visible
    # fracture energy per crack area is the nominal stress integrated over the PHYSICAL total strain,
    # times lch:  Wtot*lch = int sig_nom d eps_tot * lch. CDPM2 regularizes the DAMAGE softening ONLY
    # (D2), so the effective-PLASTICITY dissipation — which is per-VOLUME, not localized to the crack
    # band — is NOT lch-regularized and makes Wtot*lch lch-DEPENDENT (~30% over a 4x lch range here).
    # This is a CDPM2 damage-only-regularization characteristic, NOT a bug: it is small in realistic
    # regimes (damage softens before large plastic strain accrues) and shrinks if the post-peak
    # effective hardening is bounded. Reported honestly rather than hidden by the D2 construction;
    # regularizing the plastic dissipation too is a documented follow-on (P2c / ADR §4.3 [MAJOR]).
    wtot = {}
    for lch in (50.0, 100.0, 200.0):
        dd = drive_uniaxial_tension_damaged(mp, np.linspace(0, 0.008, 3000), Gf, lch)
        s = dd["sig11"]; et = dd["eps11"]
        Wel = 0.5 * float(s[-1]) ** 2 / E
        wtot[lch] = (float(np.sum(0.5 * (s[1:] + s[:-1]) * np.diff(et))) - Wel) * lch
    res["D3_wtot_lch"] = wtot
    res["D3_total_spread"] = (max(wtot.values()) - min(wtot.values())) / Gf       # FE-visible spread (reported)

    # PASS gate (honest): D0 onset at kappa_p=1; D1 the damage peak mechanism; D2 the crack-band
    # softening-law wiring (Gf/lch by construction — catches eps_f errors, not an independent
    # objectivity proof). The FE-visible TOTAL non-objectivity (D3) is a documented CDPM2
    # damage-only-regularization characteristic and is REPORTED, not gated.
    ok = (res["D0_ok"] and res["D1_peak_err"] < 0.02 and res["D1_eff_monotone"] and res["D1_softens"]
          and res["D2_max_rel_err"] < 0.02)
    res["PASS"] = bool(ok)
    if verbose:
        print(f"  E={E} nu={nu} fc={fc} ft={ft} Gf={Gf}  eps0={eps0:.3e}")
        print(f"  D0 onset: kappa_p={res['D0_kp_at_onset']:.4f} (=1) sig_eff/ft={res['D0_seff_at_onset']/ft:.4f}  ok={res['D0_ok']}")
        print(f"  D1 nominal peak = {res['D1_peak']:.4f} (target ft={ft}) err={res['D1_peak_err']:.2e}"
              f"  eff-monotone={res['D1_eff_monotone']}  softens-to-0={res['D1_softens']}")
        print(f"  D2 crack-band softening-law wiring (int sig d eps_i *lch == Gf BY CONSTRUCTION): "
              + "  ".join(f"lch={int(l)}:{gf_lch[l]:.4f}" for l in sorted(gf_lch)) + f"  err={res['D2_max_rel_err']:.2e}")
        print(f"  D3 [REPORTED, not gated] FE-visible TOTAL dissipation/crack-area (incl. un-regularized plastic): "
              + "  ".join(f"lch={int(l)}:{wtot[l]:.4f}" for l in sorted(wtot))
              + f"  spread={res['D3_total_spread']:.2f}*Gf  [CDPM2 damage-only regularization]")
        print(f"  => P2 GATE {'PASS' if ok else 'FAIL'}")
    return res


def run_flow_potential_gate(*a, **k):
    with _pin_adaptive():
        return _run_flow_potential_gate_impl(*a, **k)


def run_compression_drive_gate(*a, **k):
    with _pin_adaptive():
        return _run_compression_drive_gate_impl(*a, **k)


if __name__ == "__main__":
    print("=" * 74)
    print("LadrunoConcrete3D P0 oracle gate — Menetrey-Willam surface normalization")
    print("=" * 74)
    all_ok = True
    for (fc, ft) in [(30.0, 3.0), (40.0, 3.5), (50.0, 4.0), (25.0, 2.0)]:
        r = run_p0_gate(fc, ft, verbose=True)
        all_ok = all_ok and r["PASS"]
        print("-" * 74)
    print(f"P0 ALL CASES: {'PASS' if all_ok else 'FAIL'}")
    print("=" * 74)
    print("LadrunoConcrete3D P1 oracle gate — semi-implicit MW return map (perfect plasticity)")
    print("=" * 74)
    p1 = run_p1_gate(verbose=True)
    print("-" * 74)
    print(f"P1: {'PASS' if p1['PASS'] else 'FAIL'}")
    print("=" * 74)
    print("LadrunoConcrete3D P1-hardening gate — CDPM2 qh1/qh2/kappa_p/ductility (Eq.18,30-36)")
    print("=" * 74)
    h = run_hardening_gate(verbose=True)
    print("-" * 74)
    print(f"HARDENING: {'PASS' if h['PASS'] else 'FAIL'}")
    print("=" * 74)
    print("LadrunoConcrete3D P1-tangent gate — consistent tangent (spectral tensor return)")
    print("=" * 74)
    t = run_tangent_gate(verbose=True)
    print("-" * 74)
    print(f"TANGENT: {'PASS' if t['PASS'] else 'FAIL'}")
    print("=" * 74)
    print("LadrunoConcrete3D P2 gate — dual-damage (P2a: tensile wt + crack-band Gf objectivity)")
    print("=" * 74)
    p2 = run_p2_gate(verbose=True)
    print("-" * 74)
    print(f"P2: {'PASS' if p2['PASS'] else 'FAIL'}")
    print("=" * 74)
    print("LadrunoConcrete3D P2b gate — compressive damage wc + alpha_c split + crack-band Gc")
    print("=" * 74)
    p2b = run_p2b_gate(verbose=True)
    print("-" * 74)
    print(f"P2b: {'PASS' if p2b['PASS'] else 'FAIL'}")
    print("=" * 74)
    print("LadrunoConcrete3D P2c gate — unified TENSOR dual-damage split + unilateral crack-closure")
    print("=" * 74)
    p2c = run_p2c_gate(verbose=True)
    print("-" * 74)
    print(f"P2c: {'PASS' if p2c['PASS'] else 'FAIL'}")
    print("=" * 74)
    print("LadrunoConcrete3D P2d gate — single-step tensor update + damaged consistent tangent")
    print("=" * 74)
    p2d = run_p2d_gate(verbose=True)
    print("-" * 74)
    print(f"P2d: {'PASS' if p2d['PASS'] else 'FAIL'}")
    print("=" * 74)
    print("LadrunoConcrete3D P2e gate — ANALYTIC dual-projector damaged tangent (FD == numerical ref)")
    print("=" * 74)
    p2e = run_p2e_gate(verbose=True)
    print("-" * 74)
    print(f"P2e: {'PASS' if p2e['PASS'] else 'FAIL'}")
    print("=" * 74)
    print("LadrunoConcrete3D P2f gate — cyclic beta_c (Eq.50): faithful CDPM2 compressive-damage ductility")
    print("=" * 74)
    p2f = run_p2f_gate(verbose=True)
    print("-" * 74)
    print(f"P2f: {'PASS' if p2f['PASS'] else 'FAIL'}")
    print("=" * 74)
    print("LadrunoConcrete3D P2g gate — monotone (no-heal) cyclic damage + SPD unload secant tangent")
    print("=" * 74)
    p2g = run_p2g_gate(verbose=True)
    print("-" * 74)
    print(f"P2g: {'PASS' if p2g['PASS'] else 'FAIL'}")
    print("=" * 74)
    print("LadrunoConcrete3D P2h gate — compression->tension damage-coupling temper (-ctTemper modes)")
    print("=" * 74)
    p2h = run_p2h_gate(verbose=True)
    print("-" * 74)
    print(f"P2h: {'PASS' if p2h['PASS'] else 'FAIL'}")
    print("=" * 74)
    print("LadrunoConcrete3D P2i gate — multiaxial-damage apportioning (tensile drive = E*eps_tilde, Eq.37)")
    print("=" * 74)
    p2i = run_p2i_gate(verbose=True)
    print("-" * 74)
    print(f"P2i: {'PASS' if p2i['PASS'] else 'FAIL'}")
    print("=" * 74)
    print("LadrunoConcrete3D P3 Tier-2 IMPL-EX gate — explicit extrapolated stress + SPD secant tangent")
    print("=" * 74)
    p3i = run_p3_implex_gate(verbose=True)
    print("-" * 74)
    print(f"P3 IMPL-EX: {'PASS' if p3i['PASS'] else 'FAIL'}")
    print("=" * 74)
    print("LadrunoConcrete3D P3 Duvaut-Lions gate — viscoplastic -eta + closed-form 1-D overstress")
    print("=" * 74)
    p3e = run_p3_eta_gate(verbose=True)
    print("-" * 74)
    print(f"P3 ETA: {'PASS' if p3e['PASS'] else 'FAIL'}")
    print("=" * 74)
    print("LadrunoConcrete3D P5 gate — confined-fiber view (hoop-spring condensation, Mander by mechanism)")
    print("=" * 74)
    p5 = run_p5_gate(verbose=True)
    print("-" * 74)
    print(f"P5: {'PASS' if p5['PASS'] else 'FAIL'}")


# ---------------------------------------------------------------------------
# PV20 — tension->compression damage temper gate (-tcTemper proj, the nDMaterial default since WP
# concrete3d-damage-drive / PV20). Vecchio-Collins PV20 (ASDShellQ4 + LayeredShell, 4 LadrunoConcrete3D layers
# in the PlateFiber view) peaked at tau = 1.76 MPa (test 4.26) and decayed to 0.03 MPa with the steel ELASTIC:
# the concrete strut softened at ~0.2 fc. Root cause (reproduced here at the material point): literal CDPM2
# Eq.47/48 feed the compressive damage history with (i) alpha_c * ||d eps_p||, i.e. the crack-opening plastic
# strain once the strut dominates alpha_c, and (ii) alpha_c * d eps_tilde where eps_tilde carries the HARDENED
# crack stress (qh2 = 1 + Hp (kp-1) ~ 3 across a crack; xh ~ 3e-5 in tension => kp ~ 200).
# ---------------------------------------------------------------------------
PV20_MAT = dict(E=21777.77777777778, nu=0.2, fc=19.6, ft=1.4609722789977913)
PV20_DMG = dict(Gf=0.124717946916348, Gc=44.89387988173409, lch=445.0, As=2.0, eps_fc=1.912142743698654e-4)
# PV20 element strain path (gamma, eps_x, eps_y) — knots of runs/03_layered_shell/pv_panels/PV20_ladruno3d_plain.csv
PV20_KNOTS = np.array([[0.0, 0.0, 0.0], [1.0e-4, 0.0, 0.0], [1.15e-3, 2.55e-4, 3.86e-4], [2.75e-3, 5.19e-4, 8.4e-4],
                       [4.35e-3, 5.19e-4, 9.32e-4], [6.35e-3, 4.49e-4, 8.65e-4]])


def pv20_material(tc_temper):
    return make_material(PV20_MAT["E"], PV20_MAT["nu"], PV20_MAT["fc"], PV20_MAT["ft"], Df=0.85, qh0=0.3, Hp=0.01,
                         tension_law="bilinear", eps_fc=PV20_DMG["eps_fc"], flow_potential="cdpm2", max_subincr=10,
                         compression_drive="cdpm2", tc_temper=tc_temper)


def _mixed_stress_step(st, e6, free, mp, Gf, Gc, lch, As, tol=1.0e-9):
    """Damaged step with the TOTAL strain e6 prescribed except the components `free`, solved so the nominal
    stress there vanishes (FD-Jacobian Newton + backtracking). Returns (sig, state, info, e6, converged)."""
    e = np.array(e6, float)
    for _ in range(60):
        s, ns, info = damaged_step_tensor(st, e - st["eps"], mp, Gf, Gc, lch, As)
        r = s[free]
        if np.max(np.abs(r)) < tol * mp["fc"]:
            return s, ns, info, e, True
        J = np.zeros((len(free), len(free)))
        for j, k in enumerate(free):
            ep = e.copy(); ep[k] += 1.0e-8
            J[:, j] = (damaged_step_tensor(st, ep - st["eps"], mp, Gf, Gc, lch, As)[0][free] - r) / 1.0e-8
        try:
            d = np.linalg.solve(J, -r)
        except np.linalg.LinAlgError:
            d = -r / mp["E"]
        lam, n0 = 1.0, np.linalg.norm(r)
        while True:
            et = e.copy(); et[free] += lam * d
            if np.linalg.norm(damaged_step_tensor(st, et - st["eps"], mp, Gf, Gc, lch, As)[0][free]) < n0 or lam < 1e-4:
                break
            lam *= 0.5
        e = et
    return s, ns, info, e, False


def pv20_path(mp, nsteps=128, knots=PV20_KNOTS):
    """Plane-stress (sigma_33 = 0) material point driven along the PV20 element strain path. Returns per-step
    (gamma, tau, nominal compressive principal, wc, committed state BEFORE the step, realized deps6)."""
    D = PV20_DMG
    st = make_damage_state(mp)
    e = np.zeros(6)
    out = []
    for g in np.linspace(0.0, knots[-1, 0], nsteps + 1)[1:]:
        e[0], e[1], e[3] = np.interp(g, knots[:, 0], knots[:, 1]), np.interp(g, knots[:, 0], knots[:, 2]), 0.5 * g
        st0 = st
        s, st, info, e, _ = _mixed_stress_step(st, e, [2], mp, D["Gf"], D["Gc"], D["lch"], D["As"])
        c = 0.5 * (s[0] + s[1]); r = np.hypot(0.5 * (s[0] - s[1]), s[3])
        out.append((g, s[3], c - r, info["wc"], st0, e - st0["eps"]))
    return out


def pv20_crack_then_compress(mp, n_t=40, n_c=40, e1_max=1.5e-3, de2=-1.0e-4):
    """Check (1): uniaxial tension in direction 1 to full cracking (sigma_2 = sigma_3 = 0), then compression in
    direction 2 (sigma_1 = sigma_3 = 0). Returns (omega_t at the end of the tension, min nominal sigma_2)."""
    D = PV20_DMG
    st = make_damage_state(mp)
    e = np.zeros(6)
    wt = 0.0
    for k in range(1, n_t + 1):
        e[0] = e1_max * k / n_t
        _, st, info, e, _ = _mixed_stress_step(st, e, [1, 2], mp, D["Gf"], D["Gc"], D["lch"], D["As"])
        wt = info["wt"]
    smin = 0.0
    for _ in range(n_c):
        e[1] += de2
        s, st, info, e, _ = _mixed_stress_step(st, e, [0, 2], mp, D["Gf"], D["Gc"], D["lch"], D["As"])
        smin = min(smin, s[1])
    return wt, smin


def run_tc_temper_gate(verbose=True):
    """PV20 tension->compression temper gate.
      T1 crack-then-compress: after full cracking in direction 1 (omega_t > 0.99) the compressive strength in
         direction 2 is fc to 10 % with 'proj'; the literal 'none' reaches > 2 fc (tension-hardened qh2, no wc).
      T2 PV20 element strain path (plane stress): 'none' softens the strut at < 0.3 fc (the PV20 collapse);
         'proj' carries > 0.9 fc.
      T3 analytic damaged tangent == FD at a cracked-strut state with 0 < wc < 1 and a tensile principal ('proj').
      T4 'proj' == 'none' EXACTLY in uniaxial-stress and equibiaxial compression (no principal > TC_DEAD ft)."""
    fc = PV20_MAT["fc"]
    D = PV20_DMG
    res = {}
    for tc in ("none", "proj"):
        res[("T1", tc)] = pv20_crack_then_compress(pv20_material(tc))
    res["T1_ok"] = bool(res[("T1", "proj")][0] > 0.99 and abs(-res[("T1", "proj")][1] / fc - 1.0) < 0.10
                        and -res[("T1", "none")][1] > 2.0 * fc)
    for tc in ("none", "proj"):
        pp = pv20_path(pv20_material(tc))
        res[("T2", tc)] = (max(r[1] for r in pp), min(r[2] for r in pp), pp[-1][3])
    res["T2_ok"] = bool(-res[("T2", "none")][1] < 0.3 * fc and -res[("T2", "proj")][1] > 0.9 * fc)
    mp = pv20_material("proj")
    # T3 probes the analytic damaged tangent in the partially-crushed cracked-strut regime (0 < wc < 1 next to a tensile
    # principal). With the dead-point tension cutoff active the 'proj' strut never crushes on this path (it carries
    # 1.87 fc to the end of the PV20 strain history), so the regime is reached on the legacy dead-point path
    # (omega_dead = 2, i.e. disabled): the analytic tangent code under test is the same one live points use.
    mp["omega_dead"] = 2.0
    kn = np.vstack([PV20_KNOTS, [[1.4e-2, 4.49e-4, 8.65e-4]]])
    pp = pv20_path(mp, 200, kn)
    k = next(i for i, r in enumerate(pp) if 0.2 < r[3] < 0.7)
    st0, dps = pp[k][4], pp[k][5]
    Ca = damaged_tangent_analytic(st0, dps, mp, D["Gf"], D["Gc"], D["lch"], D["As"])
    Cn = damaged_consistent_tangent(st0, dps, mp, D["Gf"], D["Gc"], D["lch"], D["As"])
    res["T3_rel"] = float(np.linalg.norm(Ca - Cn) / np.linalg.norm(Cn))
    res["T3_wc"] = float(pp[k][3])
    res["T3_ok"] = bool(res["T3_rel"] < 1.0e-4)
    # T4: uniaxial-stress and equibiaxial compression through damaged_step_tensor (the tempered code path)
    dev = 0.0
    for free, bi in (([1, 2], False), ([2], True)):
        sg = {}
        for tc in ("none", "proj"):
            m4 = pv20_material(tc)
            # T4 isolates the tcTemper logic (its premise: no effective principal above TC_DEAD*ft). The lateral
            # dilatancy of the post-peak path cracks the point (omega_t past omega_dead) and the dead-point tension cutoff
            # then carries that lateral tension elastically (unbounded), which puts 'proj' legitimately to work (~1 % fc
            # difference in the tail), so the premise is kept by running T4 on the legacy dead-point path (omega_dead = 2).
            m4["omega_dead"] = 2.0
            st = make_damage_state(m4); e = np.zeros(6); v = []
            for kk in range(1, 61):
                e[0] = -6.0e-3 * kk / 60
                if bi:
                    e[1] = e[0]
                s4, st, _, e, _ = _mixed_stress_step(st, e, free, m4, D["Gf"], D["Gc"], D["lch"], D["As"])
                v.append(s4[0])
            sg[tc] = np.array(v)
        dev = max(dev, float(np.max(np.abs(sg["proj"] - sg["none"])) / fc))
    res["T4_dev"] = dev
    res["T4_ok"] = bool(dev == 0.0)
    res["PASS"] = bool(res["T1_ok"] and res["T2_ok"] and res["T3_ok"] and res["T4_ok"])
    if verbose:
        for tc in ("none", "proj"):
            print(f"  T1 {tc}: wt after cracking {res[('T1', tc)][0]:.4f}, min sigma_2 {res[('T1', tc)][1]:+.2f} MPa "
                  f"({-res[('T1', tc)][1] / fc:.2f} fc)")
        for tc in ("none", "proj"):
            t = res[("T2", tc)]
            print(f"  T2 {tc}: PV20 path tau_max {t[0]:.3f} MPa, strut min {t[1]:+.2f} MPa ({-t[1] / fc:.2f} fc), "
                  f"wc end {t[2]:.3f}")
        print(f"  T3 analytic vs FD tangent (wc={res['T3_wc']:.3f}): {res['T3_rel']:.2e}")
        print(f"  T4 proj vs none, uniaxial/equibiaxial compression: max |d sigma|/fc = {res['T4_dev']:.1e}")
        print(f"  PASS={res['PASS']}")
    return res


# ---------------------------------------------------------------------------
# apeGmsh #2621 F2 — the SUB-STEP CHAIN-RULE tangent (the oracle of the kernel's returnMapTensor tangent).
# A sub-incremented return is a composition of N one-piece maps; its algorithmic tangent is the chain rule over
# the pieces (chain_rule_tangent, from numerical per-piece partials) and must equal the FD of the map with the
# piece schedule frozen (consistent_tangent_kp). Until F2 the kernel reported the LAST piece's tangent.
# ---------------------------------------------------------------------------
def run_f2_chain_gate(verbose=True):
    """C1 chain rule (numerical per-piece partials + the recurrence) == frozen-schedule FD of sigma AND kp on
       sub-incremented returns, to 1e-5 (FD of FD): the DETERMINISTIC default (cdpm2 flow, n equal pieces) and the
       ADAPTIVE path (legacy flow, whose direct return still fails at these increments on #877's kernel; the
       cdpm2-flow direct return rarely fails there);
    C2 a direct return: the recurrence reduces to A C == the FD tangent;
    C3 the last-piece-only tangent (#877's ADAPTIVE tangent before the F2 port) misses the same FD by > 1e-3 on the
       adaptive cases (C1 discriminates). On the deterministic map it is no discriminator: where every piece but the
       last stays elastic (an overshoot split into n pieces can leave the first ones inside the surface) the chain
       IS the last piece's tangent;
    C4 the closed-form proj-weight gradients == FD of the weights (1e-6);
    C5 the damaged tangent at the tension-apex return == the FD of the damaged step (1e-6; the per-component
       driver micro-FD across the hydrostatic-axis cone was O(1) off there, apeGmsh #2621);
    C6 the relative driver-gradient step (mirror of kernel check D9, apeGmsh #2639): far-compressive and ordinary
       damage-advancing states, damaged tangent == the FD of the damaged step (1e-6 on every path; the oracle's
       FD effective tangent runs at a 1e-5 relative step, ceff_rel_step) in MPa-mm, kPa-m and Pa-m."""
    res = {}
    mp_det = make_material(30000.0, 0.2, 30.0, 3.0, Df=0.85, Hp=0.01, flow_potential="cdpm2", max_subincr=10)
    mp_ad = make_material(30000.0, 0.2, 30.0, 3.0, Df=0.85, Hp=0.01, flow_potential="legacy", max_subincr=10,
                          subincr_mode="adaptive")
    mp = mp_det
    rng = np.random.default_rng(2621)
    errs, errk, lastp, npieces = [], [], [], []
    n_by = {"det": 0, "adaptive": 0}
    tries = 0
    skipped = 0                                          # sub-incremented samples with no usable reference (bounded below)
    while (n_by["det"] < 8 or n_by["adaptive"] < 8) and tries < 8000:
        tries += 1
        d = rng.uniform(-1.0, 1.0, 6) * np.array([3e-3, 3e-3, 3e-3, 1.5e-3, 1.5e-3, 1.5e-3])
        d[:3] -= rng.uniform(0.0, 4e-3)
        kp0 = float(rng.uniform(0.0, 1.2))
        which = "det" if n_by["det"] < 8 and (tries % 2 or n_by["adaptive"] >= 8) else "adaptive"
        mp = mp_det if which == "det" else mp_ad
        fs = return_map_schedule(np.zeros(6), d, mp, kp0)
        if not fs:
            continue
        cr = chain_rule_tangent(np.zeros(6), d, mp, kp0)
        if cr is None:
            skipped += 1
            continue
        J, K, _ = cr
        r1 = consistent_tangent_kp_branch(np.zeros(6), d, mp, kp0)
        r2 = consistent_tangent_kp_branch(np.zeros(6), d, mp, kp0, rel_step=3.0e-7)
        if r1 is None or r2 is None:
            skipped += 1                                 # a leg fails even on the centre's branch: no reference
            continue
        (C, dk), (C2, _) = r1, r2
        if np.linalg.norm(C - C2) > 1.0e-5 * np.linalg.norm(C):
            skipped += 1
            continue                                     # the stencil crosses a yield/apex switch
        errs.append(float(np.linalg.norm(J - C) / np.linalg.norm(C)))
        errk.append(float(np.linalg.norm(K - dk) / max(np.linalg.norm(dk), 1e-300)))
        npieces.append((which, len(fs)))
        n_by[which] += 1
        if which == "det":
            continue
        # the pre-F2 tangent: the last piece's one-piece consistent tangent
        s, k = np.zeros(6), kp0
        for f in fs[:-1]:
            s, k, _pl, _cv = _return_map_tensor_1(s, d * f, mp, k, True)
        mpd = dict(mp); mpd["max_subincr"] = 0
        Cl = consistent_tangent(s, d * fs[-1], mpd, k)
        lastp.append(float(np.linalg.norm(Cl - C) / np.linalg.norm(C)))
    res["C1_n"], res["C1_pieces"] = len(errs), npieces
    res["C1_worst"], res["C1_worst_kp"] = (max(errs) if errs else 1.0), (max(errk) if errk else 1.0)
    res["C1_n_by_mode"] = dict(n_by)
    res["C1_skipped"] = skipped                          # bounded like the kernel check's E1: skipped <= tested
    res["C1_ok"] = bool(n_by["det"] >= 8 and n_by["adaptive"] >= 8 and res["C1_worst"] < 1.0e-5
                        and res["C1_worst_kp"] < 1.0e-5 and skipped <= len(errs))
    mp = mp_det
    d = np.array([-4.0e-4, 1.0e-4, 1.0e-4, 5.0e-5, 0.0, 0.0])
    J, K, fs = chain_rule_tangent(np.zeros(6), d, mp, 0.2)
    C, dk = consistent_tangent_kp(np.zeros(6), d, mp, 0.2)
    res["C2_rel"] = float(np.linalg.norm(J - C) / np.linalg.norm(C))
    res["C2_ok"] = bool(fs == [] and res["C2_rel"] < 1.0e-5)
    res["C3_min_last_piece"] = min(lastp) if lastp else 0.0
    res["C3_ok"] = bool(len(lastp) >= 8 and res["C3_min_last_piece"] > 1.0e-3)
    # C4 closed-form proj-weight gradients vs FD of the weights
    m4 = dict(mp); m4["ct_temper"] = "proj"; m4["tc_temper"] = "proj"
    worst_c = worst_t = 0.0
    n4 = 0
    for _ in range(60):
        sb = np.array([rng.uniform(-20, 20), m4["ft"] * rng.uniform(0.002, 0.047), rng.uniform(-5, 5),
                       rng.uniform(-0.02, 0.02), rng.uniform(-0.02, 0.02), rng.uniform(-0.5, 0.5)])
        dp = rng.uniform(-1e-4, 1e-4, 6)
        w, V = np.linalg.eigh(voigt_to_mat(sb))
        if np.min(np.diff(np.sort(w))) < 0.5:
            continue
        gs, gd = compressive_damage_weight_grad(m4, dp, w, V)
        hs_, hd_ = tensile_damage_weight_grad(m4, dp, w, V)
        fsc, fdc, fst, fdt = np.zeros(6), np.zeros(6), np.zeros(6), np.zeros(6)
        kink = False
        for k in range(6):
            h1, h2 = 1e-6 * m4["fc"], 1e-10
            a, b = sb.copy(), sb.copy(); a[k] += h1; b[k] -= h1
            wa, Va = np.linalg.eigh(voigt_to_mat(a)); wb, Vb = np.linalg.eigh(voigt_to_mat(b))
            for lim in (0.0, 1e-6 * m4["ft"], TC_DEAD * m4["ft"], TC_BAND * m4["ft"]):
                kink = kink or bool(np.any((wa - lim) * (wb - lim) <= 0.0))
            fsc[k] = (compressive_damage_weight(m4, dp, wa, Va) - compressive_damage_weight(m4, dp, wb, Vb)) / (2 * h1)
            fst[k] = (tensile_damage_weight(m4, 0.0, dp, wa, Va) - tensile_damage_weight(m4, 0.0, dp, wb, Vb)) / (2 * h1)
            c1, c2 = dp.copy(), dp.copy(); c1[k] += h2; c2[k] -= h2
            fdc[k] = (compressive_damage_weight(m4, c1, w, V) - compressive_damage_weight(m4, c2, w, V)) / (2 * h2)
            fdt[k] = (tensile_damage_weight(m4, 0.0, c1, w, V) - tensile_damage_weight(m4, 0.0, c2, w, V)) / (2 * h2)
        if kink:
            continue
        n4 += 1
        va, vf = np.r_[gs * m4["fc"], gd * 1e-4], np.r_[fsc * m4["fc"], fdc * 1e-4]
        worst_c = max(worst_c, float(np.linalg.norm(va - vf) / np.linalg.norm(vf)))
        va, vf = np.r_[hs_ * m4["fc"], hd_ * 1e-4], np.r_[fst * m4["fc"], fdt * 1e-4]
        if np.linalg.norm(vf) > 0:
            worst_t = max(worst_t, float(np.linalg.norm(va - vf) / np.linalg.norm(vf)))
    res["C4_n"], res["C4_worst_tc"], res["C4_worst_ct"] = n4, worst_c, worst_t
    res["C4_ok"] = bool(n4 >= 20 and worst_c < 1.0e-6 and worst_t < 1.0e-6)
    # C5 the tension-apex return (mirror of kernel check D7): hydrostatic tension, every damage-loading apex step;
    # damaged_tangent_analytic (driver gradients ALONG the axis at rho_bar == 0) == the FD of damaged_step_tensor.
    # Run in three unit systems (#2621 F2 review r2; s scales stresses, L lengths, Gf/Gc as s*L): MPa-mm, kPa-m and
    # Pa-m (the fork's SI default). C5_n / C5_worst are the MPa case; C5_units holds all three.
    res["C5_units"] = {}
    for tag, s, L in (("MPa-mm", 1.0, 1.0), ("kPa-m", 1.0e3, 1.0e-3), ("Pa-m", 1.0e6, 1.0e-3)):
        m5 = make_material(30000.0 * s, 0.2, 30.0 * s, 3.0 * s, Df=0.85, Hp=0.01, flow_potential="cdpm2", max_subincr=10,
                           tension_law="bilinear", compression_drive="cdpm2", eps_fc=1e-3)
        Gf5, Gc5, lch5 = 0.1 * s * L, 5.0 * s * L, 50.0 * L
        st5, errs5 = make_damage_state(m5), []
        for k in range(1, 31):
            deps = np.full(3, 6e-4 * k / 30.0)
            deps = np.r_[deps, 0.0, 0.0, 0.0] - st5["eps"]
            _, new5, info5 = damaged_step_tensor(st5, deps, m5, Gf5, Gc5, lch5)
            _, rb5, *_ = invariants(np.asarray(new5["sig_bar"], float))
            if (rb5 <= 1.0e-12 * s and new5["sig_bar"][0] > 0.0 and 0.0 < info5["wt"] < 1.0
                    and new5["et_max"] > st5["et_max"]):
                Da = damaged_tangent_analytic(st5, deps, m5, Gf5, Gc5, lch5)
                Dn = damaged_consistent_tangent(st5, deps, m5, Gf5, Gc5, lch5)
                errs5.append(float(np.linalg.norm(Da - Dn) / np.linalg.norm(Dn)))
            st5 = new5
        res["C5_units"][tag] = (len(errs5), (max(errs5) if errs5 else 1.0))
    res["C5_n"], res["C5_worst"] = res["C5_units"]["MPa-mm"]
    res["C5_ok"] = bool(all(n >= 5 and w < 1.0e-6 for n, w in res["C5_units"].values()))
    # C6 the driver-gradient step (mirror of kernel check D9, apeGmsh #2639). _dscalar_dsig stepped an ABSOLUTE 1e-6
    # in stress units: round-off dominated on far-compressive states and in Pa. Now _DRIVER_FD_REL * S. Three cdpm2-
    # flow paths (D9's: (0) oedometric compression with shear, |sig_bar| to 2.5e3 MPa; (1) compression with lateral
    # expansion and shear; (2) tension with shear), 120 steps, every step that advances an omega already > 0. On #877's
    # deterministic map most of these steps are sub-incremented in n equal pieces; damaged_consistent_tangent pins the
    # centre's n on both FD legs, so they are tested too. A step whose schedule is NOT n equal pieces (the adaptive
    # rescue) is counted in sub6 and fails the gate (the reference would not be frozen there): none occurs.
    # Reference rel_step 1e-5. The oracle's damaged tangent consumes an FD effective tangent (consistent_tangent_kp);
    # at its default 1e-6 step path 0 read ~9e-7 (9.0e-7 / 9.7e-7 / 9.6e-7 in MPa / kPa / Pa), a residual that did not
    # shrink with the REFERENCE step because it sat in that inner FD: inner step 1e-6 / 3e-6 / 1e-5 / 3e-5 reads
    # 9.0e-7 / 3.2e-7 / 1.8e-7 / 2.1e-7 on path 0 in MPa (the kernel's D9, analytic Ceff, reads 2.2e-7 there). C6 runs
    # the inner FD at 1e-5 (ceff_rel_step) and every path keeps the 1e-6 bound. With the absolute driver step path 0
    # read 5.7e-5 (MPa), 7.4e-2 (kPa) and 1.1e2 (Pa), paths 1 and 2 7.8e-4 and 6.2e-4 in Pa.
    res["C6_units"] = {}
    for tag, s, L in (("MPa-mm", 1.0, 1.0), ("kPa-m", 1.0e3, 1.0e-3), ("Pa-m", 1.0e6, 1.0e-3)):
        m6 = make_material(30000.0 * s, 0.2, 30.0 * s, 3.0 * s, Df=0.85, Hp=0.01, flow_potential="cdpm2", max_subincr=10,
                           tension_law="bilinear", compression_drive="cdpm2", eps_fc=1e-3)
        Gf6, Gc6, lch6 = 0.1 * s * L, 5.0 * s * L, 50.0 * L
        for path in range(3):
            st6, wt6, wc6, errs6, sub6 = make_damage_state(m6), 0.0, 0.0, [], 0
            for k in range(1, 121):
                t, e6 = k / 120.0, np.zeros(6)
                if path == 0:
                    e6[0], e6[3], e6[4] = -1.5e-1 * t, 0.04 * 1.5e-1 * t, 0.02 * 1.5e-1 * t
                elif path == 1:
                    e6[0], e6[1], e6[2], e6[3] = -3e-2 * t, 0.5 * 3e-2 * t, 0.4 * 3e-2 * t, 0.1 * 3e-2 * t
                else:
                    e6[0], e6[1], e6[3], e6[5] = 1.5e-3 * t, -3e-4 * t, 6e-4 * t, 2e-4 * t
                deps = e6 - st6["eps"]
                _, new6, info6 = damaged_step_tensor(st6, deps, m6, Gf6, Gc6, lch6)
                if (info6["wc"] > wc6 > 0.0) or (info6["wt"] > wt6 > 0.0):
                    fs6 = return_map_schedule(st6["sig_bar"], deps, m6, st6["kp"])
                    if fs6 is None or (fs6 and any(f != fs6[0] for f in fs6)):
                        sub6 += 1
                    else:
                        Da = damaged_tangent_analytic(st6, deps, m6, Gf6, Gc6, lch6, ceff_rel_step=1.0e-5)
                        Dn = damaged_consistent_tangent(st6, deps, m6, Gf6, Gc6, lch6, rel_step=1.0e-5)
                        errs6.append(float(np.linalg.norm(Da - Dn) / np.linalg.norm(Dn)))
                st6, wt6, wc6 = new6, info6["wt"], info6["wc"]
            res["C6_units"][(tag, path)] = (len(errs6), sub6, (max(errs6) if errs6 else 1.0))
    res["C6_ok"] = bool(all(n >= (40, 20, 100)[p] and sb == 0 and w < 1.0e-6 for (_, p), (n, sb, w) in res["C6_units"].items()))
    res["PASS"] = bool(res["C1_ok"] and res["C2_ok"] and res["C3_ok"] and res["C4_ok"] and res["C5_ok"] and res["C6_ok"])
    if verbose:
        print(f"  C1 chain rule vs frozen-schedule FD: n={res['C1_n']} (skipped {res['C1_skipped']}) pieces={npieces} worst sigma {res['C1_worst']:.2e} "
              f"kp {res['C1_worst_kp']:.2e}")
        print(f"  C2 direct return: {res['C2_rel']:.2e}   C3 last-piece tangent misses by >= {res['C3_min_last_piece']:.2e}")
        print(f"  C4 proj-weight gradients: n={n4} tc {worst_c:.2e} ct {worst_t:.2e}")
        print("  C5 tension-apex damaged tangent vs FD: "
              + ", ".join(f"{t} n={n} worst {w:.2e}" for t, (n, w) in res["C5_units"].items()))
        print("  C6 driver-gradient step, damaged tangent vs FD: "
              + ", ".join(f"{t} path {p} n={n} worst {w:.2e}" for (t, p), (n, _, w) in res["C6_units"].items())
              + f"   PASS={res['PASS']}")
    return res
