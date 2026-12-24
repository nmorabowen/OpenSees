"""Reference (oracle) for the LadrunoHS / LadrunoHSSmall double-hardening soil model.

Pure-numpy reference implementation of SRC/material/nD/LadrunoHSKernel.h:
  * Schanz, Vermeer & Bonnier (1999) Hardening Soil (HS) 4-surface model:
      - Surface 1 (f^s): Hyperbolic shear-hardening cone with Rowe (1962)
        stress-dilatancy and optional e >= e_max dilatancy cutoff.
      - Surface 2 (f^f): Ultimate failure truncation at q_tilde = M_c * (p + a).
      - Surface 3 (f^c): Circular-q elliptical volumetric cap with exact 3D associated
        flow in (p', q) space and exact constructor auto-calibration of (alpha, beta)
        from (E_oed^ref, K_0^nc).
      - Surface 4 (f^t): mean-stress tension cutoff p >= p_cut = max(p_min - a, -sigma_t) by default;
        with tension_mode = "rankine" (WP-310 G05) the principal-stress cutoff sigma_3 >= -sigma_t at the
        kernel's Lode factor, sigma_3 = p - k3(x) q, Lode-frozen radial flow (_solve_rankine_corner).
  * Dual Lode-angle formulations (-lodeShape mc | mn):
      - 'mc': Mohr-Coulomb hexagon (Schanz et al. 1999 / PLAXIS HS / FLAC PH)
        with C^infinity endpoint-preserving corner smoothing at sin(3*theta) = +-1.
      - 'mn': Panteghini & Lagioia (2014) strictly convex Matsuoka-Nakai locus
        (I1*I2/I3 = m_MN), coinciding identically with 'mc' at triaxial
        compression (theta = +pi/6) and triaxial extension (theta = -pi/6) while
        strictly circumscribing 'mc' at intermediate Lode angles (PlaneStrain).
  * Benz (2007) / Benz, Vermeer & Schwab (2009) HSsmall overlay (-smallStrain):
      - 6-component deviatoric strain-history tensor H updated via spectral
        projection in the principal frame of d(e), with exact step-integrated
        Hardin-Drnevich secant/tangent modulus G_t(gamma_hist) in [G_ur, G_0]
        and Masing's 2nd rule upon strain reversal.

Sign convention inside the kernel:
  * Compression-positive effective stress (p = tr(sigma)/3 > 0 in compression)
    and compression-positive strain (eps_v = tr(eps) > 0 in compression).
  * External OpenSees interface negates stress and strain at the wrapper boundary
    (leaving the 6x6 tangent matrix C^alg unchanged in sign).
  * Voigt order (6-component): [11, 22, 33, 12, 23, 31], with engineering shear
    strains [eps_11, eps_22, eps_33, gamma_12, gamma_23, gamma_31].

No OpenSees / openseespy dependency — numpy only.
"""
from __future__ import annotations

from dataclasses import dataclass, field
import math
from typing import Optional, Tuple

import numpy as np


# --------------------------------------------------------------------------- #
#  Voigt <-> 3x3 symmetric tensor helpers (OpenSees order: 11,22,33,12,23,31) #
# --------------------------------------------------------------------------- #
_VOIGT_I = (0, 1, 2, 0, 1, 2)
_VOIGT_J = (0, 1, 2, 1, 2, 0)
_I3 = np.eye(3, dtype=float)
_I6_M = np.array([1.0, 1.0, 1.0, 0.0, 0.0, 0.0], dtype=float)
_IDEV6 = np.diag([1.0, 1.0, 1.0, 0.5, 0.5, 0.5]) - np.outer(_I6_M, _I6_M) / 3.0


def stress_voigt_to_tensor(sig6: np.ndarray) -> np.ndarray:
    """Convert 6-component stress [s11, s22, s33, s12, s23, s31] to 3x3 matrix."""
    T = np.zeros((3, 3), dtype=float)
    for k in range(6):
        i, j = _VOIGT_I[k], _VOIGT_J[k]
        T[i, j] = sig6[k]
        T[j, i] = sig6[k]
    return T


def stress_tensor_to_voigt(T: np.ndarray) -> np.ndarray:
    """Convert symmetric 3x3 stress tensor to [s11, s22, s33, s12, s23, s31]."""
    return np.array([T[_VOIGT_I[k], _VOIGT_J[k]] for k in range(6)], dtype=float)


def strain_voigt_to_tensor(eps6: np.ndarray) -> np.ndarray:
    """Convert 6-component engineering strain [e11, e22, e33, g12, g23, g31] to 3x3 tensor."""
    T = np.zeros((3, 3), dtype=float)
    for k in range(3):
        T[k, k] = eps6[k]
    for k in range(3, 6):
        i, j = _VOIGT_I[k], _VOIGT_J[k]
        T[i, j] = 0.5 * eps6[k]
        T[j, i] = 0.5 * eps6[k]
    return T


def strain_tensor_to_voigt(T: np.ndarray) -> np.ndarray:
    """Convert symmetric 3x3 strain tensor to engineering Voigt [e11, e22, e33, g12, g23, g31]."""
    return np.array(
        [T[0, 0], T[1, 1], T[2, 2], 2.0 * T[0, 1], 2.0 * T[1, 2], 2.0 * T[2, 0]],
        dtype=float,
    )


# --------------------------------------------------------------------------- #
#  Parameters & Constructor Auto-Calibration of (alpha, beta_cap)             #
# --------------------------------------------------------------------------- #
@dataclass
class HSParams:
    E50_ref: float
    Eoed_ref: float
    Eur_ref: float
    m: float
    c: float
    phi_deg: float
    psi_deg: float
    nu_ur: float = 0.20
    p_ref: float = 100.0
    Rf: float = 0.90
    K0nc: float = -1.0          # <= 0 means auto: 1 - sin(phi)
    sigma_t: float = 0.0        # tensile strength sigma_t >= 0 (mean cut p >= -sigma_t, or sigma_3 >= -sigma_t
                                # with tension_mode = "rankine")
    OCR: float = 1.0
    pop: float = 0.0            # Pre-overburden pressure >= 0
    e0: float = 0.50
    emax: float = -1.0          # <= 0 means dilatancy cutoff inactive
    use_small_strain: bool = False
    G0_ref: float = 0.0
    gamma_07: float = 1.0e-4
    lode_shape: str = "mc"      # "mc" (Mohr-Coulomb) or "mn" (Matsuoka-Nakai)
    stiff_stress: str = "sigma3"  # "sigma3" (PLAXIS HS) or "p" (mean stress GHS)
    alpha_cap: float = -1.0     # <= 0 means auto-calibrate from (Eoed_ref, K0nc)
    beta_cap: float = -1.0      # <= 0 means auto-calibrate from (Eoed_ref, K0nc)
    p_min_ratio: float = 1.0e-3
    # WP-282 (G03): "k0nc" | "radial" | "auto_iso" (mirror of OcrPath in LadrunoHSKernel.h; the
    # material's parser resolves `-ocrPath auto` with ocr_path_default). After p_min_ratio:
    # callers build HSParams positionally.
    ocr_path: str = "k0nc"
    # (HSParams::vertical_axis, `-vertical`, has no mirror: the material resolves sigma_v and passes
    # it as sig_v, which initialize_state_with_history below takes as an argument.)
    # WP-282 (G06): mirror of HSParams::zero_step_return (the material's strength-reduction mode):
    # a zero strain increment still returns a stress outside the surfaces. False = the nil-step
    # shortcut. HSParams::user_K0nc has no mirror: the oracle has no runtime-update path.
    zero_step_return: bool = False
    # WP-310 (G10): mirror of HSParams::ss_measure (`-smallStrainMeasure`): "norm" (default, the
    # kernel's gamma = sqrt(2 e:e)) or "plaxis" (gamma_07 given in PLAXIS's gamma_s = sqrt(3/2 e:e);
    # every read is gamma_07 * _TWO_OVER_SQRT3, the property gamma07_k). The LAST field: positional
    # constructions are unchanged.
    ss_measure: str = "norm"
    # WP-310 (G11): mirror of HSParams::contractancy (`-contractancy`): "off" (default, never
    # contractant; psi in [0, phi]), "psi" (PLAXIS HS Eq. 6.12: psi in [-89, phi], sin psi_m = sin psi
    # above the 3/4 sin phi threshold for psi < 0) or "ld" (the simplified Li & Dafalias
    # contractancy below phi_cv, Benz 2007 Eqs 7.39-7.40 with the limit of PLAXIS 2026.1 Eq. 7-23 (WP-324);
    # psi >= 0). After ss_measure: positional constructions are unchanged.
    contractancy: str = "off"
    # WP-310 (G05): mirror of HSParams::tension_mode (`-tension`): "mean" (default, the cut on the mean stress
    # p >= p_cut = max(p_min - a, -sigma_t)) or "rankine" (the principal-stress cutoff sigma_3 >= -sigma_t at the
    # kernel's Lode factor, active only while -sigma_t > p_min - a; return_map_3d's Rankine block). After
    # contractancy: positional constructions are unchanged.
    tension_mode: str = "mean"

    # Derived constants populated in __post_init__
    phi: float = field(init=False)
    psi: float = field(init=False)
    sin_phi: float = field(init=False)
    cos_phi: float = field(init=False)
    sin_psi: float = field(init=False)
    sin_phicv: float = field(init=False)
    calib_flags: int = field(init=False, default=0)
    a_apex: float = field(init=False)
    p_hat_ref: float = field(init=False)
    p_min: float = field(init=False)
    M_c: float = field(init=False)
    delta_lode: float = field(init=False)
    gamma_mn: float = field(init=False)
    c0_mn: float = field(init=False)
    gamma_mc: float = field(init=False)
    th_max_mc: float = field(init=False)
    Ei_ref: float = field(init=False)
    Gur_ref: float = field(init=False)
    Kur_ref: float = field(init=False)
    M_cv: float = field(init=False, default=0.0)     # WP-310 (G11): 6 sin phi_cv / (3 - sin phi_cv)
    s_ld: float = field(init=False, default=0.0)     # WP-324: sin phi / (2 - sin phi), PLAXIS 2026.1 Eq. 7-23
    x_ld: float = field(init=False, default=3.0)     # WP-324: (3 - sin phi_cv) / (1 - sin phi_cv)
    D_min: float = field(init=False, default=1.0)    # WP-310 (G11): contractancy_admissible's minimum
    # WP-310 (G13), mirror of HSParams::phi0 / qf0: the phi = 0 branch (Undrained B / su), selected by phi_deg == 0;
    # qf0 = 2c (the failure q at Theta = 1), s = 1, q_a = qf0 / Rf, psi_m = 0, no cap (alpha = beta = 0, p_p = 0),
    # the mean tension cut p >= -sigma_t. False / 0 for every phi > 0 set.
    phi0: bool = field(init=False, default=False)
    qf0: float = field(init=False, default=0.0)

    def __post_init__(self) -> None:
        if self.E50_ref <= 0.0 or self.Eoed_ref <= 0.0 or self.Eur_ref <= 0.0:
            raise ValueError("Reference moduli E50_ref, Eoed_ref, Eur_ref must be > 0.")
        if not (0.0 <= self.m <= 1.0):
            raise ValueError("Power exponent m must be in [0, 1].")
        # WP-310 (G13), mirror of HSParams::finalize: phi = 0 is admitted (the phi0 branch); NaN is refused.
        if not (0.0 <= self.phi_deg < 89.0):
            raise ValueError("Friction angle phi_deg must be in [0, 89) deg.")
        # WP-310 (G11), mirror of HSParams::finalize: the psi range depends on the contractancy mode.
        if self.tension_mode not in ("mean", "rankine"):   # WP-310 (G05), mirror of HSParams::finalize
            raise ValueError(f"Unknown tension_mode '{self.tension_mode}' (expected 'mean' or 'rankine').")
        if self.contractancy not in ("off", "psi", "ld"):
            raise ValueError(f"Unknown contractancy '{self.contractancy}' (expected 'off', 'psi' or 'ld').")
        psi_lo = -89.0 if self.contractancy == "psi" else 0.0
        if not (psi_lo <= self.psi_deg <= self.phi_deg + 1.0e-12):
            raise ValueError(f"Dilatancy angle psi_deg must be in [{psi_lo:g}, phi_deg] "
                             f"(contractancy '{self.contractancy}').")
        if not (-1.0 < self.nu_ur < 0.495):
            raise ValueError("Poisson ratio nu_ur must be in (-1, 0.495).")
        if not (0.0 < self.Rf < 1.0):
            raise ValueError("Failure ratio Rf must be in (0, 1).")
        # WP-282 (G22), mirror of HSParams::finalize: c < 0 puts the apex on the compressive
        # side; `not (c >= 0)` refuses NaN too.
        if not (self.c >= 0.0):
            raise ValueError("Cohesion c must be >= 0.")
        # WP-310 (G10), mirror of HSParams::finalize.
        if self.ss_measure not in ("norm", "plaxis"):
            raise ValueError(f"Unknown ss_measure '{self.ss_measure}' (expected 'norm' or 'plaxis').")
        if self.ss_measure == "plaxis" and not self.use_small_strain:
            raise ValueError("ss_measure 'plaxis' needs use_small_strain.")
        # WP-310 (G13), mirror of HSParams::finalize: phi = 0 needs c > 0 and psi = 0; no cap, so a given alpha_cap /
        # beta_cap and an overconsolidation are refused; the Rankine plane and the contractant rules are refused.
        self.phi0 = (self.phi_deg == 0.0)
        if self.phi0 and (not (self.c > 0.0) or self.psi_deg != 0.0 or self.tension_mode != "mean"
                          or self.contractancy != "off" or self.OCR > 1.0 + 1.0e-12 or self.pop > 1.0e-12
                          or self.alpha_cap > 0.0 or self.beta_cap > 0.0):
            raise ValueError("phi = 0 (WP-310 G13) needs c > 0, psi = 0, tension 'mean', contractancy 'off', "
                             "OCR 1, pop 0 and no alpha_cap / beta_cap.")

        self.phi = math.radians(self.phi_deg)
        self.psi = math.radians(self.psi_deg)
        self.sin_phi = math.sin(self.phi)
        self.cos_phi = math.cos(self.phi)
        self.sin_psi = math.sin(self.psi)
        self.sin_phicv = max(
            0.0, (self.sin_phi - self.sin_psi) / (1.0 - self.sin_phi * self.sin_psi)
        )
        if self.K0nc <= 0.0:
            self.K0nc = 1.0 - self.sin_phi
        self.a_apex = self.c * (self.cos_phi / self.sin_phi) if self.sin_phi > 1e-12 else 0.0
        self.p_hat_ref = self.p_ref + self.a_apex
        self.p_min = max(1.0e-6, self.p_min_ratio * self.p_ref)

        self.M_c = 6.0 * self.sin_phi / (3.0 - self.sin_phi)
        self.delta_lode = (3.0 + self.sin_phi) / (3.0 - self.sin_phi)

        # Panteghini & Lagioia (2014) Eq. (18) exact Matsuoka-Nakai constants:
        s2 = self.sin_phi * self.sin_phi
        self.gamma_mn = (9.0 - s2) * self.sin_phi / ((3.0 + s2) ** 1.5)
        self.c0_mn = math.cos(math.acos(-self.gamma_mn) / 3.0)

        # Endpoint-preserving C^infinity Mohr-Coulomb smoothing constant:
        self.gamma_mc = 1.0 - 1.0e-7
        self.th_max_mc = math.asin(self.gamma_mc) / 3.0

        self.Ei_ref = 2.0 * self.E50_ref / (2.0 - self.Rf)
        if self.Eur_ref < 1.001 * self.Ei_ref:
            raise ValueError(
                f"Eur_ref ({self.Eur_ref}) must exceed Ei_ref = 2*E50_ref/(2-Rf) ({self.Ei_ref})."
            )
        self.Gur_ref = self.Eur_ref / (2.0 * (1.0 + self.nu_ur))
        self.Kur_ref = self.Eur_ref / (3.0 * (1.0 - 2.0 * self.nu_ur))

        self.lode_shape = self.lode_shape.lower()
        if self.lode_shape not in ("mc", "mn"):
            raise ValueError(f"Unknown lode_shape '{self.lode_shape}' (expected 'mc' or 'mn').")
        self.stiff_stress = self.stiff_stress.lower()
        if self.stiff_stress not in ("sigma3", "p"):
            raise ValueError(f"Unknown stiff_stress '{self.stiff_stress}' (expected 'sigma3' or 'p').")
        if self.ocr_path not in ("k0nc", "radial", "auto_iso"):
            raise ValueError(f"Unknown ocr_path '{self.ocr_path}' (expected 'k0nc', 'radial' or 'auto_iso').")

        if self.phi0:
            # WP-310 (G13): no cap to calibrate, no liDafalias constants, K0nc kept (auto 1, the stage-0 K0 only;
            # the K0nc < 1 refusal below is the cap's).
            self.qf0 = 2.0 * self.c
            self.alpha_cap = 0.0
            self.beta_cap = 0.0
            self.M_cv = 0.0
            self.s_ld = 0.0
            self.x_ld = 3.0
            return
        self.qf0 = 0.0

        if self.K0nc >= 1.0:
            raise ValueError("K0nc must be < 1.")
        # WP-310 (G11): the -contractancy liDafalias constants (read by mobilised_sin_psi, so before the
        # cap calibration, which evaluates the rule on the K0nc line).
        self.M_cv = 6.0 * self.sin_phicv / (3.0 - self.sin_phicv)
        self.s_ld = self.sin_phi / (2.0 - self.sin_phi)
        self.x_ld = (3.0 - self.sin_phicv) / (1.0 - self.sin_phicv)
        self.calib_flags = 0
        if self.alpha_cap <= 0.0 or self.beta_cap <= 0.0:
            alpha_cal, beta_cal = calibrate_cap_parameters(self)
            if self.alpha_cap <= 0.0:
                self.alpha_cap = alpha_cal
            if self.beta_cap <= 0.0:
                self.beta_cap = beta_cal
        # WP-310 (G11), mirror of the material's parse-time check (HSParams::contractancy_admissible,
        # kept out of finalize): refuse a set whose contractant flow makes the corner degenerate.
        if self.contractancy != "off":
            ok, self.D_min = contractancy_admissible(self)
            if not ok:
                raise ValueError(f"Contractant corner inadmissible: D_min = {self.D_min:.4g} < "
                                 f"{CONTRACT_KAPPA} (psi, alpha_cap, nu_ur).")

    @property
    def gamma07_k(self) -> float:
        """WP-310 (G10), mirror of HSParams::gamma07_k(): gamma_07 in the kernel's measure. "norm":
        gamma_07 itself (no arithmetic); "plaxis": gamma_07 * _TWO_OVER_SQRT3."""
        return self.gamma_07 * _TWO_OVER_SQRT3 if self.ss_measure == "plaxis" else self.gamma_07


# WP-310 (G10): HSParams::kTwoOverSqrt3, the double nearest 2/sqrt(3) (2.0 / math.sqrt(3.0) is one ulp
# above it): the literal, not the expression.
_TWO_OVER_SQRT3 = 1.1547005383792515

PSI_RAMP_FRAC = 0.05  # mirrors HSParams::kPsiRampFrac


# WP-310 (G11): HSParams::kContractKappa, the corner admissibility bound (sec. 2.4 of the G11 spec).
CONTRACT_KAPPA = 0.25


def _contractant_psi(p: HSParams, s: float) -> Tuple[float, float]:
    """-contractancy psi, psi < 0 (PLAXIS HS Eq. 6.12, psi_m = psi for psi <= 0): 0 below the 3/4 sin phi
    threshold, ramped in linearly over kPsiRampFrac sin phi (the C0 ramp of the dilatant rule), sin psi above.
    Mirrors HSParams::contractant_psi."""
    s_t = 0.75 * p.sin_phi
    if s < s_t:
        return 0.0, 0.0
    delta = PSI_RAMP_FRAC * p.sin_phi
    if s < s_t + delta:
        r = (s - s_t) / delta
        return p.sin_psi * r, p.sin_psi / delta
    return p.sin_psi, 0.0


def _ld_core(p: HSParams, s: float) -> Tuple[float, float]:
    """-contractancy liDafalias below phi_cv: v(s) = min(0, max(Rowe_raw(s), LD(sh))) and dv/ds, sh = max(s, s_ld),
    LD = 0.1 (6 sh / (3 - sh) - M_cv X^(1/15)), X = p_cs / p = x_ld (1 - sh) / (3 - sh) (Benz 2007, Box 7.2; the limit
    s_ld is PLAXIS 2026.1 Eq. 7-23; WP-324). Mirrors HSParams::ld_core."""
    held = s < p.s_ld
    sh = p.s_ld if held else s
    a = 3.0 - sh
    b = 1.0 - sh
    T = (p.x_ld * b / a) ** (1.0 / 15.0)
    LD = 0.1 * (6.0 * sh / a - p.M_cv * T)
    dLD = 0.0 if held else 0.1 * (18.0 / (a * a) + p.M_cv * T * (2.0 / 15.0) / (a * b))
    den = 1.0 - s * p.sin_phicv
    rowe = (s - p.sin_phicv) / den
    drowe = (1.0 - p.sin_phicv * p.sin_phicv) / (den * den)
    m, dm = (LD, dLD) if rowe < LD else (rowe, drowe)
    if m < 0.0:
        return m, dm
    return 0.0, 0.0


def _contractant_ld(p: HSParams, s: float) -> Tuple[float, float]:
    """-contractancy liDafalias, s < sin phi_cv: _ld_core above s_r = kPsiRampFrac sin phi; below it the onset
    ramp v(s_r) s / s_r (bounded slope; sin psi_m(0) = 0). Mirrors HSParams::contractant_ld."""
    s_r = PSI_RAMP_FRAC * p.sin_phi
    if s < s_r:
        v_r, _ = _ld_core(p, s_r)
        return v_r * (s / s_r), v_r / s_r
    return _ld_core(p, s)


def contractancy_admissible(p: HSParams) -> Tuple[bool, float]:
    """WP-310 (G11), mirror of HSParams::contractancy_admissible: (D_min >= kappa, D_min) over x on 21 points in
    [-1, 1] and s = sin phi j / 100 (j = 1..100) of D4 = 1 + c_gam(x, s_m) (eta_hat(s, x) / alpha^2) s_m (the
    shear+cap corner, regimes 4 and 5; eta_hat = q / p_hat at sin phi_m = s and Lode x, s_m the rule) where
    s_m < 0, and of D2 = 1 + M_c (Kur / Gur) sin psi c_gam(x, sin psi) / (3 Theta(x)) (regime 2) when sin psi < 0.
    D_min = 1 under "off"."""
    D_min = 1.0
    if p.contractancy != "off":
        a2 = p.alpha_cap * p.alpha_cap
        kap_KG = p.Kur_ref / p.Gur_ref
        for ix in range(21):
            x = (ix - 10) / 10.0
            Th, _, k3, _, Ths, _ = lode_factors_and_derivs(p, x)
            k1, _ = k1_and_deriv(p, x)
            for j in range(1, 101):
                s = p.sin_phi * (j / 100.0)
                sm, _ = mobilised_sin_psi(p, s)
                if not (sm < 0.0):
                    continue
                eta = 2.0 * s / (Ths * (1.0 - s) + 2.0 * s * k3)
                cg = 3.0 * k1 / (1.0 - sm / 3.0)
                D_min = min(D_min, 1.0 + cg * (eta / a2) * sm)
            if p.sin_psi < 0.0:
                cg = 3.0 * k1 / (1.0 - p.sin_psi / 3.0)
                D_min = min(D_min, 1.0 + p.M_c * kap_KG * p.sin_psi * cg / (3.0 * Th))
    return D_min >= CONTRACT_KAPPA, D_min


def mobilised_sin_psi(p: HSParams, s_phim: float) -> Tuple[float, float]:
    """PLAXIS HS mobilised dilatancy: (sin psi_m, d sin psi_m / d sin phi_m).

    psi_m = 0 for sin phi_m < 3/4 sin phi or psi = 0; otherwise max(Rowe, 0), ramped in
    linearly over the first 5 % of sin phi above the threshold (C0). Mirrors
    HSParams::mobilised_sin_psi in LadrunoHSKernel.h. WP-310 (G11): under contractancy "psi" with
    psi < 0 the contractant constant branch (_contractant_psi); under "ld" below phi_cv the Li & Dafalias
    branch (_contractant_ld); otherwise (and always under "off") the rule above, unchanged.
    """
    if p.contractancy != "off":
        if p.contractancy == "ld":
            if s_phim < p.sin_phicv:
                return _contractant_ld(p, s_phim)
        elif p.sin_psi < 0.0:
            return _contractant_psi(p, s_phim)
    s_t = 0.75 * p.sin_phi
    if p.sin_psi <= 0.0 or s_phim < s_t:
        return 0.0, 0.0
    den = 1.0 - s_phim * p.sin_phicv
    rowe = (s_phim - p.sin_phicv) / den
    if rowe <= 0.0:
        return 0.0, 0.0
    drowe = (1.0 - p.sin_phicv ** 2) / (den * den)
    delta = PSI_RAMP_FRAC * p.sin_phi
    if s_phim < s_t + delta:
        r = (s_phim - s_t) / delta
        return rowe * r, drowe * r + rowe / delta
    return rowe, drowe


def calibrate_cap_parameters(p: HSParams) -> Tuple[float, float]:
    """Closed-form calibration of (alpha_cap, beta_cap) from (Eoed_ref, K0nc).

    Guarantees that along virgin 1D oedometric compression (d_eps2 = d_eps3 = 0)
    on the K0nc normal-consolidation ray (hat_sig3 = K0nc * hat_sig1):
      1. Lateral stress ratio remains hat_sig3 / hat_sig1 = K0nc at all stresses, and
      2. Axial tangent stiffness satisfies d(sig1)/d(eps1) = Eoed_ref * (hat_sig1 / p_hat_ref)^m.
    """
    K0 = p.K0nc
    kp = (1.0 + 2.0 * K0) / 3.0
    kq = 1.0 - K0
    eta_K0 = kq / kp

    r_K0 = p.Rf * ((1.0 - K0) / K0) * ((1.0 - p.sin_phi) / (2.0 * p.sin_phi))
    if r_K0 >= 0.99:
        raise ValueError(
            f"K0nc = {K0} puts the K0nc path at the hyperbolic shear limit (r = {r_K0:.3f} >= 0.99)."
        )

    s_phim_K0 = (1.0 - K0) / (1.0 + K0)
    s_psim_K0, _ = mobilised_sin_psi(p, s_phim_K0)

    s_K0 = (K0 ** p.m) if p.stiff_stress == "sigma3" else (kp ** p.m)

    # Rate of plastic shear strain d(gamma^p)/d(sig1) along the virgin K0nc ray:
    d_gam_p = (1.0 - p.m) * kq * (
        2.0 / (p.Ei_ref * s_K0 * (1.0 - r_K0)) - 2.0 / (p.Eur_ref * s_K0)
    )

    Av = 1.0 / p.Eoed_ref - kp / (p.Kur_ref * s_K0) + s_psim_K0 * d_gam_p
    # PLAXIS gamma^p on the (TXC-like, k1 = 2/3) K0nc path: d(eps_q^p) = dgam (1 - sin psi_m/3)/2
    Aq = 2.0 / (3.0 * p.Eoed_ref) - kq / (3.0 * p.Gur_ref * s_K0) - 0.5 * (1.0 - s_psim_K0 / 3.0) * d_gam_p

    # Guard admissible positive cap compliances:
    floor = 1.0e-3 / p.Eoed_ref
    flags = 0
    if Av < floor:
        flags |= 2
    if Aq < floor:
        flags |= 4
    Av_eff = max(Av, floor)
    Aq_eff = max(Aq, floor)

    alpha_raw = math.sqrt(eta_K0 * Av_eff / Aq_eff)
    alpha = max(0.20, min(5.0, alpha_raw))
    if alpha != alpha_raw:
        flags |= 1
    p.calib_flags = flags
    kpp = kp * math.sqrt(1.0 + (eta_K0 / alpha) ** 2)
    beta_cap = Av_eff * (kpp ** (p.m - 1.0))
    return alpha, beta_cap


# --------------------------------------------------------------------------- #
#  Lode Shape Function Theta(x), Minor Principal Stress Factor k3(x),         #
#  and Principal Stress Difference Factor Theta_sigma(x)                      #
#  where x = sin(3 * theta_c) = 13.5 * J3 / q^3 in [-1, +1]                   #
# --------------------------------------------------------------------------- #
def lode_theta_and_deriv(p: HSParams, x: float) -> Tuple[float, float]:
    """Return (Theta(x), dTheta/dx) normalized so Theta(+1)=1 (TXC) and Theta(-1)=delta (TXE)."""
    x_clamped = max(-1.0, min(1.0, float(x)))
    if p.lode_shape == "mn":
        # Panteghini & Lagioia (2014) Eq. (17)-(19):
        arg = -p.gamma_mn * x_clamped
        psi = math.acos(arg) / 3.0
        Theta = math.cos(psi) / p.c0_mn
        denom = math.sqrt(max(1.0e-30, 1.0 - arg * arg))
        dpsi_dx = p.gamma_mn / (3.0 * denom)
        dTheta_dx = -math.sin(psi) * dpsi_dx / p.c0_mn
        return Theta, dTheta_dx
    else:
        # Endpoint-exact C^infinity Mohr-Coulomb hexagon:
        arg = p.gamma_mc * x_clamped
        th = math.asin(arg) / 3.0
        c_max = math.cos(p.th_max_mc)
        s_max = math.sin(p.th_max_mc)
        A_c = 3.0 / c_max
        B_s = p.sin_phi / s_max
        inv_denom = 1.0 / (3.0 - p.sin_phi)
        Theta = (A_c * math.cos(th) - B_s * math.sin(th)) * inv_denom
        dth_dx = p.gamma_mc / (3.0 * math.sqrt(max(1.0e-30, 1.0 - arg * arg)))
        dTheta_dx = (-A_c * math.sin(th) - B_s * math.cos(th)) * inv_denom * dth_dx
        return Theta, dTheta_dx


def lode_factors_and_derivs(
    p: HSParams, x: float
) -> Tuple[float, float, float, float, float, float]:
    """Return (Theta, dTheta_dx, k3, dk3_dx, Theta_sig, dTheta_sig_dx).

    Here:
      * hat_sig3 = p_hat - k3(x) * q  (with k3(+1) = 1/3 in TXC, k3(-1) = 2/3 in TXE)
      * q_sigma  = Theta_sig(x) * q   (with Theta_sig(+-1) = 1, and q_sigma = sig1 - sig3 for MC)
    """
    x_clamped = max(-1.0, min(1.0, float(x)))
    Theta, dTheta_dx = lode_theta_and_deriv(p, x_clamped)

    arg = p.gamma_mc * x_clamped
    th = math.asin(arg) / 3.0
    c_max = math.cos(p.th_max_mc)
    s_max = math.sin(p.th_max_mc)
    dth_dx = p.gamma_mc / (3.0 * math.sqrt(max(1.0e-30, 1.0 - arg * arg)))

    c_ratio = math.cos(th) / c_max
    dc_dx = (-math.sin(th) / c_max) * dth_dx
    s_norm = math.sin(th) / s_max
    ds_dx = (math.cos(th) / s_max) * dth_dx

    k3 = 0.5 * (c_ratio - (1.0 / 3.0) * s_norm)
    dk3_dx = 0.5 * (dc_dx - (1.0 / 3.0) * ds_dx)

    inv_alpha_phi = (3.0 - p.sin_phi) / (3.0 * (1.0 - p.sin_phi))
    Theta_sig = (Theta - p.M_c * k3) * inv_alpha_phi
    dTheta_sig_dx = (dTheta_dx - p.M_c * dk3_dx) * inv_alpha_phi
    return Theta, dTheta_dx, k3, dk3_dx, Theta_sig, dTheta_sig_dx


def k1_and_deriv(p: HSParams, x: float) -> Tuple[float, float]:
    """Major principal deviator factor s_1 = k1(x) q (k1(+1) = 2/3 TXC, k1(-1) = 1/3 TXE)."""
    x_clamped = max(-1.0, min(1.0, float(x)))
    arg = p.gamma_mc * x_clamped
    th = math.asin(arg) / 3.0
    c_max = math.cos(p.th_max_mc)
    s_max = math.sin(p.th_max_mc)
    dth_dx = p.gamma_mc / (3.0 * math.sqrt(max(1.0e-30, 1.0 - arg * arg)))
    c_ratio = math.cos(th) / c_max
    dc_dx = (-math.sin(th) / c_max) * dth_dx
    s_norm = math.sin(th) / s_max
    ds_dx = (math.cos(th) / s_max) * dth_dx
    return 0.5 * (c_ratio + (1.0 / 3.0) * s_norm), 0.5 * (dc_dx + (1.0 / 3.0) * ds_dx)


def gamma_factor(k1: float, dk1_dx: float, s_psim: float) -> Tuple[float, float, float]:
    """PLAXIS gamma^p = eps1^p - eps2^p - eps3^p (Schanz et al. 1999, Eq. 12).

    d(gamma^p) = c_gam d(eps_q^p), c_gam = 3 k1 / (1 - sin(psi_m)/3); returns
    (c_gam, d c_gam/dx, d c_gam/d sin psi_m). Mirrors gamma_factor in LadrunoHSKernel.h.
    """
    w = 1.0 - s_psim / 3.0
    return 3.0 * k1 / w, 3.0 * dk1_dx / w, k1 / (w * w)


def invariants_and_lode_grad(
    p: HSParams, sig6: np.ndarray, return_dx: bool = False
):
    """Compute (p_mean, q, x_sin3, Theta, dq_dsig6, dTheta_dsig6[, dx_dsig6]) in Voigt space.

    Note: gradient wrt Voigt stress [s11, s22, s33, s12, s23, s31] includes the
    factor of 2 on shear components so d(f)/d(sig6) . d(sig6) = df.
    """
    p_mean = (sig6[0] + sig6[1] + sig6[2]) / 3.0
    s0 = sig6[0] - p_mean
    s1 = sig6[1] - p_mean
    s2 = sig6[2] - p_mean
    s3, s4, s5 = sig6[3], sig6[4], sig6[5]

    J2 = 0.5 * (s0 * s0 + s1 * s1 + s2 * s2) + s3 * s3 + s4 * s4 + s5 * s5
    q = math.sqrt(3.0 * J2)
    if q < 1.0e-12:
        if return_dx:
            return p_mean, 0.0, 1.0, 1.0, np.zeros(6), np.zeros(6), np.zeros(6)
        return p_mean, 0.0, 1.0, 1.0, np.zeros(6), np.zeros(6)

    # Voigt gradient of q = sqrt(3*J2): dq/dsig = (3/(2*q)) * s_voigt_weight
    s_vec_w = np.array([s0, s1, s2, 2.0 * s3, 2.0 * s4, 2.0 * s5], dtype=float)
    dq_dsig = (1.5 / q) * s_vec_w

    # J3 = det(s) and its Voigt gradient dJ3/dsig = dev(s^2)
    J3 = (
        s0 * s1 * s2
        + 2.0 * s3 * s4 * s5
        - s0 * s4 * s4
        - s1 * s5 * s5
        - s2 * s3 * s3
    )
    # s^2 components:
    t00 = s0 * s0 + s3 * s3 + s5 * s5
    t11 = s3 * s3 + s1 * s1 + s4 * s4
    t22 = s5 * s5 + s4 * s4 + s2 * s2
    t01 = s0 * s3 + s3 * s1 + s5 * s4
    t12 = s3 * s5 + s1 * s4 + s4 * s2
    t20 = s5 * s0 + s4 * s3 + s2 * s5
    tr_t = (t00 + t11 + t22) / 3.0  # == (2/3) * J2
    dJ3_dsig = np.array(
        [
            t00 - tr_t,
            t11 - tr_t,
            t22 - tr_t,
            2.0 * t01,
            2.0 * t12,
            2.0 * t20,
        ],
        dtype=float,
    )

    q3 = q * q * q
    x_raw = 13.5 * J3 / q3
    x_sin3 = max(-1.0, min(1.0, x_raw))
    Theta, dTheta_dx = lode_theta_and_deriv(p, x_sin3)

    # dx/dsig = (13.5 / q^3) * dJ3/dsig - (3 * x / q) * dq/dsig
    dx_dsig = (13.5 / q3) * dJ3_dsig - (3.0 * x_sin3 / q) * dq_dsig
    dTheta_dsig = dTheta_dx * dx_dsig
    if return_dx:
        return p_mean, q, x_sin3, Theta, dq_dsig, dTheta_dsig, dx_dsig
    return p_mean, q, x_sin3, Theta, dq_dsig, dTheta_dsig


# --------------------------------------------------------------------------- #
#  Internal State                                                             #
# --------------------------------------------------------------------------- #
@dataclass
class HSState:
    sig: np.ndarray = field(default_factory=lambda: np.zeros(6, dtype=float))
    eps: np.ndarray = field(default_factory=lambda: np.zeros(6, dtype=float))
    gamma_p: float = 0.0
    p_p: float = 100.0
    void_ratio: float = 0.50
    # HSsmall deviatoric strain history state:
    e_dev: np.ndarray = field(default_factory=lambda: np.zeros((3, 3), dtype=float))
    H_hist: np.ndarray = field(default_factory=lambda: np.zeros((3, 3), dtype=float))
    gamma_hist_max: float = 0.0
    is_virgin: bool = True
    # WP-285 (G08): the deviatoric strain at the last small-strain reset (0 at the start, dev(eps)
    # at the 0 -> 1 flip and at resetSmallStrain); the extended-Masing rejoin measures from it.
    # The LAST field, so a positional construction is unchanged.
    e_dev_ref: np.ndarray = field(default_factory=lambda: np.zeros((3, 3), dtype=float))
    # WP-310 (G17): the plastic strain tensor (compression positive, Voigt 00 11 22 01 12 02, engineering shear),
    # accumulated by _plastic_strain_accumulate in return_map_3d's reconstruction. Zero in a fresh state (every
    # initialisation builds one). The LAST field.
    eps_p: np.ndarray = field(default_factory=lambda: np.zeros(6, dtype=float))

    def copy(self) -> "HSState":
        return HSState(
            sig=self.sig.copy(),
            eps=self.eps.copy(),
            gamma_p=float(self.gamma_p),
            p_p=float(self.p_p),
            void_ratio=float(self.void_ratio),
            e_dev=self.e_dev.copy(),
            H_hist=self.H_hist.copy(),
            gamma_hist_max=float(self.gamma_hist_max),
            is_virgin=bool(self.is_virgin),
            e_dev_ref=self.e_dev_ref.copy(),
            eps_p=self.eps_p.copy(),
        )


def initialize_state_from_stress(
    p: HSParams, sig0_comp: np.ndarray, ocr: float = -1.0, pop: float = -1.0
) -> HSState:
    """Initialize a consistent committed HSState from an initial compressive stress sig0_comp."""
    st = HSState(
        sig=np.array(sig0_comp, dtype=float).copy(),
        eps=np.zeros(6, dtype=float),
        void_ratio=p.e0,
    )
    p_mean, q, x_sin3, Theta, _, _ = invariants_and_lode_grad(p, st.sig)
    _, _, k3, _, Th_sig, _ = lode_factors_and_derivs(p, x_sin3)
    q_tilde = Theta * q
    p_hat = max(p.p_min, p_mean + p.a_apex)

    # Equivalent preconsolidation pressure on the circular-in-pi-plane cap passing through (p_mean, q):
    if p.phi0:
        st.p_p = 0.0   # WP-310 (G13): no cap at phi = 0, p_p = 0
    else:
        p_eq = math.sqrt(p_hat * p_hat + (q / p.alpha_cap) ** 2) - p.a_apex
        ocr_use = p.OCR if ocr <= 0.0 else ocr
        pop_use = p.pop if pop < 0.0 else pop
        st.p_p = max(p.p_min, max(p_eq * ocr_use, p_eq + pop_use))

    # Mobilized shear hardening parameter gamma_p on the initial stress state:
    if q > 1.0e-12:
        st.gamma_p = max(0.0, _phi_shear(p, p_mean, q, k3, Th_sig)[0])
    else:
        st.gamma_p = 0.0
    return st


# --------------------------------------------------------------------------- #
#  WP-282 (G03): the overconsolidated initial state of every route            #
#  (mirror of ocr_path_default / ocr_path_for_route /                         #
#   initialize_state_with_history in LadrunoHSKernel.h, operation for         #
#   operation; sigma_1 from numpy eigvalsh: exact on a diagonal input, ~1e-16 #
#   from the kernel's Jacobi otherwise)                                       #
# --------------------------------------------------------------------------- #
OC_TOL = 1.0e-12  # HSParams::overconsolidated()


def overconsolidated(p: HSParams) -> bool:
    return p.OCR > 1.0 + OC_TOL or p.pop > OC_TOL


def ocr_path_default(has_sig0: bool, sig0) -> str:
    """The parser's `-ocrPath auto`: "auto_iso" for an isotropic -sig0/-sig03, else "k0nc"."""
    s = [float(v) for v in sig0]
    iso = has_sig0 and s[0] == s[1] == s[2] and s[3] == 0.0 and s[4] == 0.0 and s[5] == 0.0
    return "auto_iso" if iso else "k0nc"


def ocr_path_for_route(ocr_path: str, stage_flip: bool) -> str:
    """auto_iso stays auto_iso at the start (the pre-WP-282 arithmetic) and is k0nc at the stage
    0 -> 1 flip."""
    if ocr_path == "auto_iso":
        return "k0nc" if stage_flip else "auto_iso"
    return ocr_path


def initialize_state_with_history(
    p: HSParams, sig0_comp: np.ndarray, path: str = None, sig_v: float = None
) -> HSState:
    """OCR/POP initial state of the start route (path None: p.ocr_path at the start).

    NC, and "auto_iso" (an isotropic -sig0/-sig03 start, WP-282 review finding 3): the primitive
    with p.OCR / p.pop, the pre-WP-282 arithmetic bit for bit. "radial": p_p = lam p_eq(current),
    lam = max(OCR, 1 + POP/sigma_1), gamma_p at the current stress. "k0nc" (PLAXIS MMM 2015 Eqs
    2.41-2.46): sigma_p = max(OCR sigma_v, sigma_v + POP), sigma_v = sig_v when given (>= 0: a
    named vertical axis, 0 included, review finding 1) else sigma_1, cap and cone through the unshifted K0nc
    pre-state (sigma_p, K0nc sigma_p, K0nc sigma_p); p_p and gamma_p are the max of the current and
    pre-state values.
    """
    s = np.array(sig0_comp, dtype=float).copy()
    if path is None:
        path = ocr_path_for_route(p.ocr_path, False)
    if not overconsolidated(p) or path == "auto_iso":
        return initialize_state_from_stress(p, s)
    sig1 = float(np.max(np.linalg.eigvalsh(stress_voigt_to_tensor(s))))
    if path == "radial" and (sig1 > p.p_min or not (p.pop > 0.0)):
        lam = p.OCR
        if p.pop > 0.0:
            lam = max(lam, 1.0 + p.pop / sig1)
        return initialize_state_from_stress(p, s, ocr=lam, pop=0.0)
    st = initialize_state_from_stress(p, s, ocr=1.0, pop=0.0)
    sv = sig_v if (sig_v is not None and sig_v >= 0.0) else max(0.0, sig1)
    sp = max(p.OCR * sv, sv + p.pop)
    pre = np.array([sp, p.K0nc * sp, p.K0nc * sp, 0.0, 0.0, 0.0])
    p_pre, q_pre, x_pre, Th_pre, _, _ = invariants_and_lode_grad(p, pre)
    _, _, k3_pre, _, Ths_pre, _ = lode_factors_and_derivs(p, x_pre)
    p_hat_pre = max(p.p_min, p_pre + p.a_apex)
    p_eq_pre = math.sqrt(p_hat_pre * p_hat_pre + (q_pre / p.alpha_cap) * (q_pre / p.alpha_cap)) - p.a_apex
    st.p_p = max(st.p_p, p_eq_pre)
    q_seed = min(q_pre, 0.95 * p.M_c * p_hat_pre / Th_pre)
    if q_seed > 1.0e-12:
        st.gamma_p = max(st.gamma_p, max(0.0, _phi_shear(p, p_pre, q_seed, k3_pre, Ths_pre)[0]))
    return st


def stage_transition_state(p: HSParams, sig: np.ndarray, eps0: np.ndarray = None) -> HSState:
    """State part of LadrunoHS::applyStageTransition (stage 0 -> 1) from the stage-0 stress `sig`:
    initialize_state_with_history on the flip's path, then (normally consolidated only) gamma_p
    capped at the failure line through the current stress.

    WP-285 (G08): with `eps0`, the committed stage-0 strain (kernel 6-vector, compression
    positive), also the flip's restore and its new line: eps = eps0, e_dev = dev(eps0) and the
    small-strain origin e_dev_ref = dev(eps0), in the kernel's arithmetic (eps_i - (eps_0 + eps_1 +
    eps_2) / 3 on the diagonal, 0.5 gamma off it). The void ratio is left to the caller. Without
    `eps0` (G03's calls) nothing changes."""
    st = initialize_state_with_history(p, sig, path=ocr_path_for_route(p.ocr_path, True))
    if eps0 is not None:
        e = np.array(eps0, dtype=float).copy()
        ev = (e[0] + e[1] + e[2]) / 3.0
        ed = np.array([[e[0] - ev, 0.5 * e[3], 0.5 * e[5]],
                       [0.5 * e[3], e[1] - ev, 0.5 * e[4]],
                       [0.5 * e[5], 0.5 * e[4], e[2] - ev]])
        st.eps = e
        st.e_dev = ed
        st.e_dev_ref = ed.copy()
    if not overconsolidated(p):
        p_n, q_n, x_n, Th_n, _, _ = invariants_and_lode_grad(p, st.sig)
        _, _, k3_n, _, Ths_n, _ = lode_factors_and_derivs(p, x_n)
        if q_n > 1.0e-12:
            p_hat_n = max(p.p_min, p_n + p.a_apex)
            # WP-310 (G13): at phi = 0 the failure line is q = qf0 / Theta
            q_cap = min(q_n, (p.qf0 / Th_n) if p.phi0 else (p.M_c * p_hat_n / Th_n))
            st.gamma_p = min(st.gamma_p, max(0.0, _phi_shear(p, p_n, q_cap, k3_n, Ths_n)[0]))
    return st


def reset_small_strain(st: HSState) -> HSState:
    """WP-282 (G19) / WP-285 (G08): LadrunoHS::resetSmallStrainHistory on a committed state, in
    place: H = 0, is_virgin, gamma_hist_max = 0 and the small-strain origin e_dev_ref = e_dev."""
    st.H_hist = np.zeros((3, 3), dtype=float)
    st.is_virgin = True
    st.gamma_hist_max = 0.0
    st.e_dev_ref = st.e_dev.copy()
    return st


# --------------------------------------------------------------------------- #
#  Constitutive Helper Functions in (p, q, x_sin3) Space                      #
# --------------------------------------------------------------------------- #
def _stiffness_scale_and_derivs(
    p: HSParams, p_mean: float, q: float, k3: float = 1.0 / 3.0
) -> Tuple[float, float, float]:
    """Return (s, ds/dp, ds/dq) for stress-dependent stiffness scaling."""
    if p.phi0:   # WP-310 (G13): s = ((c cos phi + sigma_3 sin phi) / (c cos phi + p_ref sin phi))^m = 1
        return 1.0, 0.0, 0.0
    p_hat = p_mean + p.a_apex
    if p.stiff_stress == "sigma3":
        sig3_hat = p_hat - k3 * q
        if sig3_hat <= p.p_min:
            s = (p.p_min / p.p_hat_ref) ** p.m
            return s, 0.0, 0.0
        ratio = sig3_hat / p.p_hat_ref
        s = ratio ** p.m
        ds_dsig3 = (p.m / p.p_hat_ref) * (ratio ** (p.m - 1.0)) if p.m > 0.0 else 0.0
        return s, ds_dsig3, -k3 * ds_dsig3
    else:
        if p_hat <= p.p_min:
            s = (p.p_min / p.p_hat_ref) ** p.m
            return s, 0.0, 0.0
        ratio = p_hat / p.p_hat_ref
        s = ratio ** p.m
        ds_dp = (p.m / p.p_hat_ref) * (ratio ** (p.m - 1.0)) if p.m > 0.0 else 0.0
        return s, ds_dp, 0.0


def _phi_shear(
    p: HSParams,
    p_mean: float,
    q: float,
    k3: float = 1.0 / 3.0,
    Theta_sig: float = 1.0,
    dk3_dx: float = 0.0,
    dTheta_sig_dx: float = 0.0,
    return_dx: bool = False,
):
    """Return (Phi_s, dPhi_s/dp, dPhi_s/dq[, dPhi_s/dx]) for the hyperbolic shear cone f^s."""
    p_hat = max(p.p_min, p_mean + p.a_apex)
    sig3_raw = p_hat - k3 * q
    sig3_hat = max(p.p_min, sig3_raw)
    dsig3_dp = 1.0 if sig3_raw > p.p_min else 0.0
    dsig3_dq = -k3 if sig3_raw > p.p_min else 0.0
    dsig3_dx = -dk3_dx * q if sig3_raw > p.p_min else 0.0

    q_sig = max(0.0, Theta_sig * q)
    dqsig_dq = Theta_sig if (Theta_sig * q >= 0.0) else 0.0
    dqsig_dx = dTheta_sig_dx * q if (Theta_sig * q >= 0.0) else 0.0

    kf = 2.0 * p.sin_phi / (1.0 - p.sin_phi)
    if p.phi0:   # WP-310 (G13): q_a = qf0 / Rf, independent of the stress
        qa, dqa_dp, dqa_dq, dqa_dx = p.qf0 / p.Rf, 0.0, 0.0, 0.0
    else:
        qa = (kf / p.Rf) * sig3_hat
        dqa_dp = (kf / p.Rf) * dsig3_dp
        dqa_dq = (kf / p.Rf) * dsig3_dq
        dqa_dx = (kf / p.Rf) * dsig3_dx

    r_raw = q_sig / qa
    r = min(0.9999, max(0.0, r_raw))
    if 0.0 < r_raw < 0.9999:
        dr_dp = -(q_sig / (qa * qa)) * dqa_dp
        dr_dq = (dqsig_dq / qa) - (q_sig / (qa * qa)) * dqa_dq
        dr_dx = (dqsig_dx / qa) - (q_sig / (qa * qa)) * dqa_dx
    else:
        dr_dp = 0.0
        dr_dq = 0.0
        dr_dx = 0.0

    one_m_r = 1.0 - r
    c_hyp_raw = 2.0 / (p.Ei_ref * one_m_r) - 2.0 / p.Eur_ref
    c_hyp = max(0.0, c_hyp_raw)
    dc_dr = (2.0 / (p.Ei_ref * one_m_r * one_m_r)) if c_hyp_raw > 0.0 else 0.0
    dc_dp = dc_dr * dr_dp
    dc_dq = dc_dr * dr_dq
    dc_dx = dc_dr * dr_dx

    s, ds_dp, ds_dq = _stiffness_scale_and_derivs(p, p_mean, q, k3)
    ds_dx = (-ds_dp * dk3_dx * q) if (p.stiff_stress == "sigma3" and sig3_raw > p.p_min) else 0.0

    Phi_s = c_hyp * q_sig / s
    dPhi_dp = (dc_dp * q_sig) / s - (Phi_s / s) * ds_dp
    dPhi_dq = (dc_dq * q_sig + c_hyp * dqsig_dq) / s - (Phi_s / s) * ds_dq
    if return_dx:
        dPhi_dx = (dc_dx * q_sig + c_hyp * dqsig_dx) / s - (Phi_s / s) * ds_dx
        return Phi_s, dPhi_dp, dPhi_dq, dPhi_dx
    return Phi_s, dPhi_dp, dPhi_dq


def _rowe_dilatancy(
    p: HSParams,
    p_mean: float,
    q: float,
    void_ratio: float,
    k3: float = 1.0 / 3.0,
    Theta_sig: float = 1.0,
    dk3_dx: float = 0.0,
    dTheta_sig_dx: float = 0.0,
    return_dx: bool = False,
):
    """Return (sin_psi_m, d(sin_psi_m)/dp, d(sin_psi_m)/dq[, d(sin_psi_m)/dx]) per Rowe (1962)."""
    p_hat = max(p.p_min, p_mean + p.a_apex)
    sig3_raw = p_hat - k3 * q
    sig3_hat = max(p.p_min, sig3_raw)
    dsig3_dp = 1.0 if sig3_raw > p.p_min else 0.0
    dsig3_dq = -k3 if sig3_raw > p.p_min else 0.0
    dsig3_dx = -dk3_dx * q if sig3_raw > p.p_min else 0.0

    q_sig = max(0.0, Theta_sig * q)
    dqsig_dq = Theta_sig if (Theta_sig * q >= 0.0) else 0.0
    dqsig_dx = dTheta_sig_dx * q if (Theta_sig * q >= 0.0) else 0.0

    denom_raw = 2.0 * sig3_hat + q_sig
    denom = max(p.p_min, denom_raw)
    s_phim = min(0.995, max(0.0, q_sig / denom))
    if 0.0 < q_sig / denom < 0.995 and denom_raw > p.p_min:
        inv_d2 = 1.0 / (denom * denom)
        dsphim_dp = -2.0 * q_sig * dsig3_dp * inv_d2
        dsphim_dq = (2.0 * sig3_hat * dqsig_dq - 2.0 * q_sig * dsig3_dq) * inv_d2
        dsphim_dx = (2.0 * sig3_hat * dqsig_dx - 2.0 * q_sig * dsig3_dx) * inv_d2
    else:
        dsphim_dp = 0.0
        dsphim_dq = 0.0
        dsphim_dx = 0.0

    s_psim, dspsim_dsphim = mobilised_sin_psi(p, s_phim)

    # Dilatancy cutoff when void_ratio >= emax and soil attempts to dilate (s_psim > 0):
    if p.emax > 0.0 and void_ratio >= p.emax and s_psim > 0.0:
        if return_dx:
            return 0.0, 0.0, 0.0, 0.0
        return 0.0, 0.0, 0.0

    dspsi_dp = dspsim_dsphim * dsphim_dp
    dspsi_dq = dspsim_dsphim * dsphim_dq
    dspsi_dx = dspsim_dsphim * dsphim_dx

    if return_dx:
        return s_psim, dspsi_dp, dspsi_dq, dspsi_dx
    return s_psim, dspsi_dp, dspsi_dq


def _cap_pp_and_deriv(p: HSParams, p_p_n: float, deps_v_pc: float) -> Tuple[float, float]:
    """Return (p_p_new, dp_p_new / d(deps_v_pc)) from exact integrated cap hardening law."""
    pp_hat_n = max(p.p_min, p_p_n + p.a_apex)
    if deps_v_pc <= 0.0:
        return p_p_n, 0.0

    if abs(1.0 - p.m) > 1.0e-8:
        om = 1.0 - p.m
        base_n = (pp_hat_n / p.p_hat_ref) ** om
        inc = om * deps_v_pc / (p.beta_cap * p.p_hat_ref)
        val = max(1.0e-12, base_n + inc)
        pp_hat_new = p.p_hat_ref * (val ** (1.0 / om))
        dpp_ddeps = (1.0 / p.beta_cap) * ((pp_hat_new / p.p_hat_ref) ** p.m)
        return pp_hat_new - p.a_apex, dpp_ddeps
    else:
        # m == 1 logarithmic Cam-Clay limit:
        arg = deps_v_pc / (p.beta_cap * p.p_hat_ref)
        pp_hat_new = pp_hat_n * math.exp(min(50.0, arg))
        dpp_ddeps = pp_hat_new / (p.beta_cap * p.p_hat_ref)
        return pp_hat_new - p.a_apex, dpp_ddeps


# --------------------------------------------------------------------------- #
#  Benz (2007) HSsmall Paraelastic Predictor & Exact Fourth-Order Tangent     #
# --------------------------------------------------------------------------- #
def _phi_hssmall_integral(
    G0: float, Gur: float, c_h: float, gam: float
) -> Tuple[float, float]:
    """Return (Phi(gam) = int_0^gam G_t(s) ds, G_t(gam))."""
    if G0 <= Gur or c_h <= 0.0:
        return Gur * gam, Gur
    gam_cut = (math.sqrt(G0 / Gur) - 1.0) / c_h
    if gam <= gam_cut:
        op = 1.0 + c_h * gam
        return G0 * gam / op, G0 / (op * op)
    else:
        op_c = 1.0 + c_h * gam_cut
        val = G0 * gam_cut / op_c + Gur * (gam - gam_cut)
        return val, Gur


_ISO_BLEND = 1.0e-4      # kIsoBlend
_RESET_GAP_FLOOR = 1.0e-2  # kResetGapFloor


def _axis_gamma(A, vals, w2, n2):
    """Overlay shear strain: 2 sqrt(sum_a (A_aa v_a)^2 / sum_a v_a^2), A in the increment's axes, with the blend."""
    d = np.diag(A) * vals
    return 2.0 * math.sqrt((float(d @ d) + 0.5 * w2 * float(np.sum(A * A))) / n2)


def _axis_gamma_grads(vals, vecs, w, H_hat, E_hat, deps_v, w2, n2, g0, g1, gd):
    """d(gam0, gam1, gam_dev, m)/d(eps_new), rows 0..3: dv_a = M_aa, dA_aa = 2 sum_b A_ab M_ab / (v_a - v_b)."""
    out = np.zeros((4, 6))
    kept = np.outer(w, w)
    H0 = kept * H_hat
    H1 = H0 + np.diag(vals)
    gap = vals[:, None] - vals[None, :]
    ok = np.abs(gap) > _RESET_GAP_FLOOR * np.max(np.abs(vals))
    np.fill_diagonal(ok, False)
    inv = np.where(ok, 1.0 / np.where(ok, gap, 1.0), 0.0)
    S = {0: H0, 1: H1, 2: E_hat}
    for k in range(6):
        E = np.zeros((3, 3))
        if k < 3:
            E[k, k] = 1.0
        else:
            i, j = ((0, 1), (1, 2), (0, 2))[k - 3]
            E[i, j] = E[j, i] = 0.5
        M = vecs.T @ (E - np.trace(E) / 3.0 * np.eye(3)) @ vecs
        dv = np.diag(M)
        # full rotation derivative of a tensor's components in the axes: dA = A R - R A, R_ba = M_ab / (v_a - v_b)
        R = (M * inv).T
        dH = H_hat @ R - R @ H_hat
        dH0 = kept * dH
        dA = {0: dH0, 1: dH0 + np.diag(dv), 2: E_hat @ R - R @ E_hat + M}
        dw2 = 2.0 * _ISO_BLEND**2 * deps_v if k < 3 else 0.0
        dn2 = 2.0 * float(vals @ dv) + dw2
        for q, g in ((0, g0), (1, g1), (2, gd)):
            if g <= 0.0:
                continue
            a, da = np.diag(S[q]), np.diag(dA[q])
            ds = 2.0 * float((a * vals) @ (da * vals + a * dv))
            f, df = float(np.sum(S[q] ** 2)), 2.0 * float(np.sum(S[q] * dA[q]))
            out[q, k] = (4.0 * (ds + 0.5 * (dw2 * f + w2 * df)) - g * g * dn2) / (2.0 * g * n2)
        c = np.diag(H_hat) * vals
        dc = 2.0 * c * (np.diag(dH) * vals + np.diag(H_hat) * dv)
        tot = float(c @ c)
        if tot > 0.0:
            r = float(np.sum(c[w == 0.0] ** 2)) / tot
            out[3, k] = (float(np.sum(dc[w == 0.0])) - r * float(np.sum(dc))) / tot
    return out


def _phi_m(G0, Gur, c, m, g):
    """phi, dphi/dgamma and dphi/dm of the overlay with c_h = c / m: phi(g; m) = m phi(g / m; 1)."""
    f, gt = _phi_hssmall_integral(G0, Gur, c, g / m)
    return m * f, gt, f - gt * g / m


def _hssmall_predictor(
    p: HSParams, st_n: HSState, eps_new: np.ndarray, s_n: float
) -> Tuple[float, np.ndarray, np.ndarray, float, bool, np.ndarray, np.ndarray]:
    """Evaluate Benz (2007) HSsmall shear modulus G_e, updated history
    (e_dev, H_hist, gamma_hist_max, is_virgin), 6x6 paraelastic tangent
    C_e_alg = d(sig_tr)/d(eps_new) with non-auxetic K_e = (Kur_ref/Gur_ref)*G_e,
    and 6-vector dGe/d(eps_new).
    """
    Gur = p.Gur_ref * s_n
    Kur = p.Kur_ref * s_n
    kappa_KG = p.Kur_ref / p.Gur_ref
    e_new = strain_voigt_to_tensor(eps_new)
    eps_v_new = np.trace(e_new)
    e_dev_new = e_new - (eps_v_new / 3.0) * _I3
    de_dev = e_dev_new - st_n.e_dev
    # WP-285 (G08): the deviatoric strain since the last small-strain reset; the rejoin test, its
    # gamma_hist_max and the H re-seed measure it (de_dev and the returned e_dev_new do not)
    e_rel = e_dev_new - st_n.e_dev_ref
    deps_v = float((eps_new[0] - st_n.eps[0]) + (eps_new[1] - st_n.eps[1]) + (eps_new[2] - st_n.eps[2]))

    if (not p.use_small_strain) or p.G0_ref <= p.Gur_ref:
        C_e = Kur * np.outer(_I6_M, _I6_M) + 2.0 * Gur * _IDEV6
        return Gur, e_dev_new, st_n.H_hist.copy(), st_n.gamma_hist_max, st_n.is_virgin, C_e, np.zeros(6)

    G0 = p.G0_ref * s_n
    vals, vecs = np.linalg.eigh(de_dev)
    H_hat = vecs.T @ st_n.H_hist @ vecs
    w = np.ones(3, dtype=float)
    reversed_any = False
    for a in range(3):
        if vals[a] * H_hat[a, a] < -1.0e-16:
            w[a] = 0.0
            if abs(vals[a]) > 1.0e-12 and abs(H_hat[a, a]) > 1.0e-12:
                reversed_any = True

    virgin_new = st_n.is_virgin and (not reversed_any)
    W_mat = np.sqrt(np.outer(w, w))
    H0_hat = W_mat * H_hat
    H1_hat = H0_hat + np.diag(vals)
    H0 = vecs @ H0_hat @ vecs.T
    H1 = vecs @ H1_hat @ vecs.T

    # Masing factor: 1 + (reversed share) in the step of the first partial reversal
    m_fac, m_blend = (1.0 if virgin_new else 2.0), False
    if st_n.is_virgin and reversed_any:
        c = np.diag(H_hat) * vals
        R, S = float(np.sum(c[w == 0.0] ** 2)), float(c @ c)
        m_blend = R < S
        if m_blend:
            m_fac = 1.0 + R / S

    # The measure: the diagonal in the axes of the increment (no direction: the norms)
    w2 = (_ISO_BLEND * deps_v) ** 2
    n2 = float(vals @ vals) + w2
    axes = n2 > 1.0e-40
    E_hat = vecs.T @ e_rel @ vecs
    gam_norm = math.sqrt(2.0 * float(np.sum(e_rel * e_rel)))
    if axes:
        gam0, gam1, gam_cur = (_axis_gamma(A, vals, w2, n2) for A in (H0_hat, H1_hat, E_hat))
    else:
        gam0, gam1, gam_cur = math.sqrt(2.0 * float(np.sum(H0 * H0))), math.sqrt(2.0 * float(np.sum(H1 * H1))), gam_norm
    dgam = gam1 - gam0
    gam_hist_max_new = max(st_n.gamma_hist_max, gam_norm)
    de_voigt = stress_tensor_to_voigt(de_dev)
    c1 = 0.385 / max(1.0e-12, p.gamma07_k)

    def tangent(G, dGe):
        return (kappa_KG * G * np.outer(_I6_M, _I6_M) + 2.0 * G * _IDEV6 + 2.0 * np.outer(de_voigt, dGe)
                + kappa_KG * deps_v * np.outer(_I6_M, dGe))

    split = ((not virgin_new) and st_n.gamma_hist_max > 0.0 and gam_cur > st_n.gamma_hist_max + 1.0e-12
             and dgam > 1.0e-12 and gam1 > 1.0e-14)
    d0, d1, dd, dm = _axis_gamma_grads(vals, vecs, w, H_hat, E_hat, deps_v, w2, n2, gam0, gam1, gam_cur) if axes else np.zeros((4, 6))
    if not m_blend:
        dm = np.zeros(6)
    if not split and not (abs(dgam) > 1.0e-12 and gam1 > 1.0e-14):
        # no secant left: the tangent modulus at gam0, G0 / (1 + c gam0 / m)^2 below the cut-off
        _, gt0, _ = _phi_m(G0, Gur, c1, m_fac, gam0)
        G = max(Gur, min(G0, gt0))
        dGe = np.zeros(6)
        if gam0 > 1.0e-14 and G > Gur:
            op = 1.0 + c1 * gam0 / m_fac
            dGe = -2.0 * G0 / op**3 * c1 * (d0 / m_fac - gam0 * dm / m_fac**2)
        return G, e_dev_new, H1, gam_hist_max_new, virgin_new, tangent(G, dGe), dGe

    if split:
        # Masing to gamma_hist_max, then the backbone; H is re-seeded with e_rel
        full = gam_cur - dgam >= st_n.gamma_hist_max        # the whole step lies beyond gamma_hist_max
        gam_v0, dv0 = (gam_cur - dgam, dd - d1 + d0) if full else (st_n.gamma_hist_max, np.zeros(6))
        dgam_v, ddv = gam_cur - gam_v0, dd - dv0
        gam_m1, dm1 = gam0 + max(0.0, dgam - dgam_v), (d0 if full else d1 - ddv)
        a1, b1, m1 = _phi_m(G0, Gur, c1, m_fac, gam_m1)
        a0, b0, m0 = _phi_m(G0, Gur, c1, m_fac, gam0)
        v1, h1, _ = _phi_m(G0, Gur, c1, 1.0, gam_cur)
        v0, h0, _ = _phi_m(G0, Gur, c1, 1.0, gam_v0)
        dphi = (a1 - a0) + (v1 - v0)
        ddphi = b1 * dm1 - b0 * d0 + (m1 - m0) * dm + h1 * dd - h0 * dv0
        virgin_new, H1 = True, e_rel.copy()
    else:
        a1, b1, m1 = _phi_m(G0, Gur, c1, m_fac, gam1)
        a0, b0, m0 = _phi_m(G0, Gur, c1, m_fac, gam0)
        dphi, ddphi = a1 - a0, b1 * d1 - b0 * d0 + (m1 - m0) * dm
    G = dphi / dgam
    dGe_deps = (ddphi - G * (d1 - d0)) / dgam
    if not (Gur < G < G0):
        G, dGe_deps = max(Gur, min(G0, G)), np.zeros(6)
    return G, e_dev_new, H1, gam_hist_max_new, virgin_new, tangent(G, dGe_deps), dGe_deps


# --------------------------------------------------------------------------- #
#  2D (p, q) Return-Map Solvers + Analytical Sensitivity d(p,q)/d(p_tr,q_tr,x,Ge)#
# --------------------------------------------------------------------------- #
SHEAR_ADM_TOL = 1.0e-9  # HSParams::kShearAdmTol (WP-1264)


def _solve_regime1_shear(
    p: HSParams,
    p_tr: float,
    q_tr: float,
    x_sin3: float,
    Ke: float,
    Ge: float,
    gamma_p_n: float,
    void_ratio: float,
) -> Tuple[bool, float, float, float, np.ndarray]:
    """Solve Regime 1 (Hyperbolic shear cone f^s = 0 only, dlambda_c = 0).

    Unknowns y = [p, q]. With e = (q_tr - q)/(3 Ge) and the PLAXIS plastic shear strain
    dgam = c_gam(x, sin_psi_m(p, q)) * e (see gamma_factor):
    R0(p, q) = p - p_tr - Ke * sin_psi_m(p, q, x) * dgam = 0
    R1(p, q) = Phi_s(p, q, x) - gamma_p_n - dgam = 0
    """
    Theta, _, k3, dk3_dx, Th_sig, dTh_sig_dx = lode_factors_and_derivs(p, x_sin3)
    k1, dk1_dx = k1_and_deriv(p, x_sin3)
    inv_3Ge = 1.0 / (3.0 * Ge)
    p_min_val = p.p_min - p.a_apex
    p_cur = max(1.0001 * p.p_min - p.a_apex, p_tr)
    q_max_fail = p.M_c * max(p.p_min, p_cur + p.a_apex) / Theta
    q_cur = min(q_tr, 0.98 * q_max_fail)
    c_max, _, _ = gamma_factor(k1, dk1_dx, max(0.0, p.sin_psi))

    def evaluate(p_v: float, q_v: float):
        s_psim, dspsi_dp, dspsi_dq, dspsi_dx = _rowe_dilatancy(
            p, p_v, q_v, void_ratio, k3, Th_sig, dk3_dx, dTh_sig_dx, return_dx=True
        )
        Phi_s, dPhi_dp, dPhi_dq, dPhi_dx = _phi_shear(
            p, p_v, q_v, k3, Th_sig, dk3_dx, dTh_sig_dx, return_dx=True
        )
        cg, dcg_dx, dcg_ds = gamma_factor(k1, dk1_dx, s_psim)
        e = inv_3Ge * (q_tr - q_v)
        dgam = cg * e
        dg_dp = e * dcg_ds * dspsi_dp
        dg_dq = -cg * inv_3Ge + e * dcg_ds * dspsi_dq
        dg_dx = e * (dcg_dx + dcg_ds * dspsi_dx)
        dg_dqt = cg * inv_3Ge
        R0 = p_v - p_tr - Ke * s_psim * dgam
        R1 = Phi_s - gamma_p_n - dgam
        J_y = np.array(
            [
                [1.0 - Ke * (dspsi_dp * dgam + s_psim * dg_dp), -Ke * (dspsi_dq * dgam + s_psim * dg_dq)],
                [dPhi_dp - dg_dp, dPhi_dq - dg_dq],
            ],
            dtype=float,
        )
        # d/d(p_tr, q_tr, x, Ge); Ke * dgam is independent of Ge (Ke = (Kur/Gur) Ge, e ~ 1/Ge).
        J_tr = np.array(
            [
                [-1.0, -Ke * s_psim * dg_dqt, -Ke * (dspsi_dx * dgam + s_psim * dg_dx), 0.0],
                [0.0, -dg_dqt, dPhi_dx - dg_dx, dgam / Ge],
            ],
            dtype=float,
        )
        return R0, R1, dgam, J_y, J_tr

    def finalize_sens(p_sol: float, q_sol: float):
        _, _, dgam, J_y, J_tr = evaluate(p_sol, q_sol)
        if dgam < -1.0e-12:
            return False, p_sol, q_sol, 0.0, np.zeros((2, 4))
        if (Theta * q_sol) > p.M_c * (p_sol + p.a_apex) + 1.0e-10:
            return False, p_sol, q_sol, 0.0, np.zeros((2, 4))
        sens = -np.linalg.solve(J_y, J_tr)
        return True, p_sol, q_sol, max(0.0, dgam), sens

    for _ in range(45):
        p_hat = p_cur + p.a_apex
        if p_hat <= 0.5 * p.p_min:
            break
        R0, R1, _, J_y, _ = evaluate(p_cur, q_cur)
        if max(abs(R0) / max(1.0, p.p_ref), abs(R1)) < 1.0e-13:
            ok_f, p_f, q_f, dg_f, sens_f = finalize_sens(p_cur, q_cur)
            if ok_f:
                return True, p_f, q_f, dg_f, sens_f
            break
        J00, J01, J10, J11 = J_y[0, 0], J_y[0, 1], J_y[1, 0], J_y[1, 1]
        det = J00 * J11 - J01 * J10
        if abs(det) < 1.0e-30:
            break
        dp = -(J11 * R0 - J01 * R1) / det
        dq = -(-J10 * R0 + J00 * R1) / det

        alpha_ls = 1.0
        for _ in range(12):
            p_next = p_cur + alpha_ls * dp
            q_next = max(0.0, min(q_tr, q_cur + alpha_ls * dq))
            if (p_next + p.a_apex) > 0.99 * p.p_min and (
                Theta * q_next
            ) < 1.00001 * p.M_c * max(p.p_min, p_next + p.a_apex):
                p_cur, q_cur = p_next, q_next
                break
            alpha_ls *= 0.5
        else:
            break

    # 1D bracketed Newton-bisection fallback on q in [0, q_tr]:
    n_inner = 35  # iterations of the inner p(q) solve

    def solve_p_for_q(q_val: float) -> float:
        e = inv_3Ge * (q_tr - q_val)
        p_lo = p_min_val
        p_hi = max(p_lo, p_tr + Ke * max(0.0, p.sin_psi) * c_max * e)
        p_est = max(p_lo, min(p_hi, p_tr))
        for _ in range(n_inner):
            s_psim, dspsi_dp, _ = _rowe_dilatancy(p, p_est, q_val, void_ratio, k3, Th_sig)
            cg, _, dcg_ds = gamma_factor(k1, dk1_dx, s_psim)
            r0 = p_est - p_tr - Ke * s_psim * cg * e
            if abs(r0) / max(1.0, p.p_ref) < 1.0e-14:
                break
            if r0 > 0.0:
                p_hi = min(p_hi, p_est)
            else:
                p_lo = max(p_lo, p_est)
            dr0 = 1.0 - Ke * e * dspsi_dp * (cg + s_psim * dcg_ds)
            pn = (p_est - r0 / dr0) if abs(dr0) > 1.0e-30 else 0.5 * (p_lo + p_hi)
            p_est = pn if (p_lo < pn < p_hi) else 0.5 * (p_lo + p_hi)
        return p_est

    def eval_r1_at_q(q_val: float) -> Tuple[float, float]:
        p_sol = solve_p_for_q(q_val)
        _, R1, _, _, _ = evaluate(p_sol, q_val)
        return R1, p_sol

    q_lo, q_hi = 0.0, q_tr
    p_at_tr = solve_p_for_q(q_tr)
    if Theta * q_tr > p.M_c * (p_at_tr + p.a_apex):
        ql, qh = 0.0, q_tr
        for _ in range(35):
            qm = 0.5 * (ql + qh)
            pm = solve_p_for_q(qm)
            if Theta * qm <= p.M_c * (pm + p.a_apex):
                ql = qm
            else:
                qh = qm
        q_hi = ql

    q_max = q_hi
    r1_hi, p_hi_sol = eval_r1_at_q(q_hi)
    if r1_hi < -1.0e-13:
        return False, p_cur, q_cur, 0.0, np.zeros((2, 4))
    if abs(r1_hi) < 1.0e-13:
        return finalize_sens(p_hi_sol, q_hi)

    r1_lo, _ = eval_r1_at_q(q_lo)
    if r1_lo > 1.0e-13:
        return False, p_cur, q_cur, 0.0, np.zeros((2, 4))

    q_est = 0.5 * (q_lo + q_hi)
    for _ in range(50):
        r1, p_est = eval_r1_at_q(q_est)
        if abs(r1) < 1.0e-13:
            return finalize_sens(p_est, q_est)
        if r1 > 0.0:
            q_hi, r1_hi = q_est, r1
        else:
            q_lo, r1_lo = q_est, r1
        q_sec = (
            (q_lo - r1_lo * (q_hi - q_lo) / (r1_hi - r1_lo))
            if abs(r1_hi - r1_lo) > 1.0e-30
            else 0.5 * (q_lo + q_hi)
        )
        q_est = (
            q_sec
            if (q_lo + 0.05 * (q_hi - q_lo) < q_sec < q_hi - 0.05 * (q_hi - q_lo))
            else 0.5 * (q_lo + q_hi)
        )

    # WP-1264: the bracket holds the root, but on the kink of sin psi_m 35 inner iterations do not close p(q) and
    # the loop above stalls above 1e-13. Bisection with 100 inner iterations, from the whole bracket (mirror of
    # solve_regime1_shear).
    n_inner = 100
    q_lo, q_hi = 0.0, q_max
    for _ in range(80):
        q_est = 0.5 * (q_lo + q_hi)
        r1, p_est = eval_r1_at_q(q_est)
        if abs(r1) < 1.0e-13 or q_hi - q_lo <= 1.0e-15 * q_tr:
            if abs(r1) < 1.0e-9:
                return finalize_sens(p_est, q_est)
            break
        if r1 > 0.0:
            q_hi = q_est
        else:
            q_lo = q_est
    return False, p_cur, q_cur, 0.0, np.zeros((2, 4))


def _solve_regime2_failure(
    p: HSParams,
    p_tr: float,
    q_tr: float,
    x_sin3: float,
    Ke: float,
    Ge: float,
    void_ratio: float,
) -> Tuple[bool, float, float, float, np.ndarray]:
    """Closed-form solution for Regime 2 (Ultimate failure truncation f^f = 0 only)."""
    Theta, dTheta_dx = lode_theta_and_deriv(p, x_sin3)
    k1, dk1_dx = k1_and_deriv(p, x_sin3)
    s_psi = 0.0 if (p.emax > 0.0 and void_ratio >= p.emax and p.sin_psi > 0.0) else p.sin_psi
    # q = q_tr - 3 Ge d(eps_q^p) = q_tr - g Ge dgam, g = 3 / c_gam (= 1.5 in TXC, psi = 0)
    cg, dcg_dx, _ = gamma_factor(k1, dk1_dx, s_psi)
    g = 3.0 / cg
    dg_dx = -3.0 * dcg_dx / (cg * cg)
    denom = g * Ge * Theta + p.M_c * Ke * s_psi
    # WP-310 (G11): a contractant constant psi can bring denom near 0 (high nu_ur); fail closed below
    # kappa / 2 of the non-contractant value (mirror of solve_regime2_failure).
    if p.contractancy != "off" and denom < 0.5 * CONTRACT_KAPPA * g * Ge * Theta:
        return False, p_tr, q_tr, 0.0, np.zeros((2, 4))
    dgam = (Theta * q_tr - p.M_c * (p_tr + p.a_apex)) / denom
    if dgam < -1.0e-12:
        return False, p_tr, q_tr, 0.0, np.zeros((2, 4))
    dgam = max(0.0, dgam)
    p_new = p_tr + Ke * s_psi * dgam
    q_new = max(0.0, q_tr - g * Ge * dgam)
    if (p_new + p.a_apex) <= p.p_min:
        return False, p_new, q_new, dgam, np.zeros((2, 4))

    # Exact derivatives of (p_new, q_new) wrt (p_tr, q_tr, x_sin3, Ge):
    # Note: since Ke = (Kur_ref/Gur_ref)*Ge, denom is proportional to Ge, so Ke*dgam and Ge*dgam
    # are independent of Ge (d(p_new)/dGe = 0, d(q_new)/dGe = 0)!
    ddgam_dptr = -p.M_c / denom
    ddgam_dqtr = Theta / denom
    ddgam_dx = (dTheta_dx * (q_tr - g * Ge * dgam) - dgam * Ge * Theta * dg_dx) / denom
    sens = np.array(
        [
            [
                1.0 + Ke * s_psi * ddgam_dptr,
                Ke * s_psi * ddgam_dqtr,
                Ke * s_psi * ddgam_dx,
                0.0,
            ],
            [
                -g * Ge * ddgam_dptr,
                1.0 - g * Ge * ddgam_dqtr,
                -Ge * (dg_dx * dgam + g * ddgam_dx),
                0.0,
            ],
        ],
        dtype=float,
    )
    return True, p_new, q_new, dgam, sens


def _solve_regime3_cap(
    p: HSParams,
    p_tr: float,
    q_tr: float,
    x_sin3: float,
    Ke: float,
    Ge: float,
    p_p_n: float,
) -> Tuple[bool, float, float, float, float, np.ndarray]:
    """Solve Regime 3 (Elliptical volumetric cap f^c = 0 only, dgam_p = 0)."""
    _ = x_sin3
    alpha2 = p.alpha_cap * p.alpha_cap
    p_lo = p.p_min - p.a_apex
    p_hi = p_tr
    p_cur = max(p_lo, min(p_tr, p_p_n))
    q_cur = q_tr

    p_scale = max(p.p_hat_ref, p_p_n + p.a_apex, p_tr + p.a_apex)
    scale_c = p_scale * p_scale

    for _ in range(50):
        p_hat = max(p.p_min, p_cur + p.a_apex)
        deps_v_pc = max(0.0, (p_tr - p_cur) / Ke)
        c_q = 1.0 + (3.0 * Ge / alpha2) * (deps_v_pc / p_hat)
        q_cur = q_tr / c_q
        pp_new, dpp_ddeps = _cap_pp_and_deriv(p, p_p_n, deps_v_pc)
        pp_hat = pp_new + p.a_apex

        R = (q_cur * q_cur) / alpha2 + p_hat * p_hat - pp_hat * pp_hat
        if abs(R) / scale_c < 1.0e-13 or (
            abs(p_hi - p_lo) <= 1.0e-14 * max(1.0, abs(p_cur)) and abs(R) / scale_c < 1.0e-9
        ):
            # Note: since Ke = kappa_KG * Ge, Ge * deps_v_pc = (p_tr - p_cur) / kappa_KG is independent of Ge,
            # while d(deps_v_pc)/dGe = -deps_v_pc / Ge in the cap hardening equation!
            dcq_dp = (3.0 * Ge / alpha2) * (
                -(1.0 / (Ke * p_hat)) - (deps_v_pc / (p_hat * p_hat))
            )
            dcq_dptr = (3.0 * Ge / alpha2) * (1.0 / (Ke * p_hat))

            J00 = q_cur * dcq_dp
            J01 = c_q
            J10 = 2.0 * p_hat + 2.0 * pp_hat * dpp_ddeps * (1.0 / Ke)
            J11 = 2.0 * q_cur / alpha2
            J_y = np.array([[J00, J01], [J10, J11]], dtype=float)
            J_tr = np.array(
                [
                    [q_cur * dcq_dptr, -1.0, 0.0, 0.0],
                    [
                        -2.0 * pp_hat * dpp_ddeps * (1.0 / Ke),
                        0.0,
                        0.0,
                        2.0 * pp_hat * dpp_ddeps * (deps_v_pc / Ge),
                    ],
                ],
                dtype=float,
            )
            sens = -np.linalg.solve(J_y, J_tr)
            return True, p_cur, q_cur, pp_new, deps_v_pc, sens

        if R > 0.0:
            p_hi = min(p_hi, p_cur)
        else:
            p_lo = max(p_lo, p_cur)
        dcq_dp = (3.0 * Ge / alpha2) * (
            -(1.0 / (Ke * p_hat)) - (deps_v_pc / (p_hat * p_hat))
        )
        dq_dp = -(q_cur / c_q) * dcq_dp
        dR_dp = (
            (2.0 * q_cur / alpha2) * dq_dp
            + 2.0 * p_hat
            + 2.0 * pp_hat * dpp_ddeps * (1.0 / Ke)
        )
        p_next = p_cur - R / dR_dp
        if p_next <= p_lo or p_next >= p_hi:
            p_cur = 0.5 * (p_lo + p_hi)
        else:
            p_cur = p_next

    return False, p_cur, q_cur, p_p_n, 0.0, np.zeros((2, 4))


def _corner_flow_D(p: HSParams, p_val: float, q_val: float, k3: float, Th_sig: float, k1: float,
                   void_ratio: float, failure_mode: bool) -> float:
    """WP-310 (G11), mirror of regime4_flow_D: c_gam * denom = 1 + c_gam k_cap s_psim of the corner flow at
    (p, q) (1 when s_psim >= 0 and k_cap >= 0)."""
    if failure_mode:
        s_psim = 0.0 if (p.emax > 0.0 and void_ratio >= p.emax and p.sin_psi > 0.0) else p.sin_psi
    else:
        s_psim, _, _ = _rowe_dilatancy(p, p_val, q_val, void_ratio, k3, Th_sig)
    p_hat = max(p.p_min, p_val + p.a_apex)
    k_cap = q_val / (p.alpha_cap * p.alpha_cap * p_hat)
    c_gam, _, _ = gamma_factor(k1, 0.0, s_psim)
    return 1.0 + c_gam * k_cap * s_psim


def _solve_regime4_corner(
    p: HSParams,
    p_tr: float,
    q_tr: float,
    x_sin3: float,
    Ke: float,
    Ge: float,
    gamma_p_n: float,
    p_p_n: float,
    void_ratio: float,
    failure_mode: bool = False,
    force_1d_fallback: bool = False,
) -> Tuple[bool, float, float, float, float, np.ndarray]:
    """Solve Regime 4 (Simultaneous Shear [f^s or f^f] + Cap [f^c] corner)."""
    alpha2 = p.alpha_cap * p.alpha_cap
    kappa_KG = p.Kur_ref / p.Gur_ref
    Theta_0, dTheta_dx, k3_0, dk3_dx, Theta_sig_0, dTheta_sig_dx = lode_factors_and_derivs(p, x_sin3)
    k1_0, dk1_dx = k1_and_deriv(p, x_sin3)
    c_max, _, _ = gamma_factor(k1_0, dk1_dx, max(0.0, p.sin_psi))
    p_cur = max(p.p_min - p.a_apex, min(p_tr, max(p_p_n, 0.7 * p_tr)))
    q_cur = (
        (p.M_c * max(p.p_min, p_cur + p.a_apex) / Theta_0)
        if failure_mode
        else min(q_tr, 0.8 * p.M_c * max(p.p_min, p_cur + p.a_apex) / Theta_0)
    )
    p_scale = max(p.p_hat_ref, p_p_n + p.a_apex, p_tr + p.a_apex)
    scale0 = max(1.0, p_scale) if failure_mode else 1.0
    scale1 = p_scale * p_scale

    def eval_residuals(
        p_val: float,
        q_val: float,
        p_tr_v: float,
        q_tr_v: float,
        Th_v: float,
        k3_v: float,
        Th_sig_v: float,
        k1_v: float,
        Ke_v: float,
        Ge_v: float,
    ):
        p_hat = max(p.p_min, p_val + p.a_apex)
        q_tilde = Th_v * q_val
        deps_v_p = (p_tr_v - p_val) / Ke_v
        deps_q_p = (q_tr_v - q_val) / (3.0 * Ge_v)
        if failure_mode:
            s_psim = 0.0 if (p.emax > 0.0 and void_ratio >= p.emax and p.sin_psi > 0.0) else p.sin_psi
        else:
            s_psim, _, _ = _rowe_dilatancy(p, p_val, q_val, void_ratio, k3_v, Th_sig_v)

        k_cap = q_val / (alpha2 * p_hat)
        # d(eps_q^p) = dgam / c_gam + k_cap d(eps_v^pc) (PLAXIS gamma^p, see gamma_factor);
        # s_psim >= 0, k_cap >= 0 -> denom >= 1 / c_gam > 0 (WP-310 G11: s_psim < 0 only under
        # contractancy != "off"; contractancy_admissible bounds c_gam * denom >= kappa, finalize_r4_sens below)
        c_gam, _, _ = gamma_factor(k1_v, 0.0, s_psim)
        denom = 1.0 / c_gam + k_cap * s_psim
        dgam_p = (deps_q_p - k_cap * deps_v_p) / denom
        deps_v_pc = deps_v_p + s_psim * dgam_p

        pp_new, _ = _cap_pp_and_deriv(p, p_p_n, max(0.0, deps_v_pc))
        pp_hat = pp_new + p.a_apex

        if failure_mode:
            R0 = q_tilde - p.M_c * p_hat
        else:
            Phi_s, _, _ = _phi_shear(p, p_val, q_val, k3_v, Th_sig_v)
            R0 = Phi_s - gamma_p_n - dgam_p
        R1 = (q_val * q_val) / alpha2 + p_hat * p_hat - pp_hat * pp_hat
        return R0, R1, dgam_p, deps_v_pc, pp_new

    def finalize_r4_sens(
        p_sol: float, q_sol: float, dgam_p: float, deps_v_pc: float, pp_new: float
    ):
        if dgam_p < -1.0e-10 or deps_v_pc < -1.0e-10:
            return False, p_sol, q_sol, 0.0, p_p_n, np.zeros((2, 4))
        if not failure_mode and (Theta_0 * q_sol) > p.M_c * (p_sol + p.a_apex) + 1.0e-10:
            return False, p_sol, q_sol, 0.0, p_p_n, np.zeros((2, 4))
        if p.contractancy != "off" and _corner_flow_D(p, p_sol, q_sol, k3_0, Theta_sig_0, k1_0, void_ratio,
                                                      failure_mode) < 0.5 * CONTRACT_KAPPA:
            # WP-310 (G11): the contractant corner flow is (nearly) degenerate; fail closed
            return False, p_sol, q_sol, 0.0, p_p_n, np.zeros((2, 4))
        J_y = np.zeros((2, 2), dtype=float)
        J_tr = np.zeros((2, 4), dtype=float)
        hp = max(1.0e-8, 1.0e-8 * abs(p_sol))
        hq = max(1.0e-8, 1.0e-8 * max(1.0, abs(q_sol)))
        hx = 1.0e-8
        hge = max(1.0e-6, 1.0e-8 * Ge)
        r0p, r1p, _, _, _ = eval_residuals(p_sol + hp, q_sol, p_tr, q_tr, Theta_0, k3_0, Theta_sig_0, k1_0, Ke, Ge)
        r0m, r1m, _, _, _ = eval_residuals(p_sol - hp, q_sol, p_tr, q_tr, Theta_0, k3_0, Theta_sig_0, k1_0, Ke, Ge)
        J_y[0, 0] = (r0p - r0m) / (2.0 * hp)
        J_y[1, 0] = (r1p - r1m) / (2.0 * hp)

        r0p, r1p, _, _, _ = eval_residuals(p_sol, q_sol + hq, p_tr, q_tr, Theta_0, k3_0, Theta_sig_0, k1_0, Ke, Ge)
        r0m, r1m, _, _, _ = eval_residuals(p_sol, q_sol - hq, p_tr, q_tr, Theta_0, k3_0, Theta_sig_0, k1_0, Ke, Ge)
        J_y[0, 1] = (r0p - r0m) / (2.0 * hq)
        J_y[1, 1] = (r1p - r1m) / (2.0 * hq)

        r0p, r1p, _, _, _ = eval_residuals(p_sol, q_sol, p_tr + hp, q_tr, Theta_0, k3_0, Theta_sig_0, k1_0, Ke, Ge)
        r0m, r1m, _, _, _ = eval_residuals(p_sol, q_sol, p_tr - hp, q_tr, Theta_0, k3_0, Theta_sig_0, k1_0, Ke, Ge)
        J_tr[0, 0] = (r0p - r0m) / (2.0 * hp)
        J_tr[1, 0] = (r1p - r1m) / (2.0 * hp)

        r0p, r1p, _, _, _ = eval_residuals(p_sol, q_sol, p_tr, q_tr + hq, Theta_0, k3_0, Theta_sig_0, k1_0, Ke, Ge)
        r0m, r1m, _, _, _ = eval_residuals(p_sol, q_sol, p_tr, q_tr - hq, Theta_0, k3_0, Theta_sig_0, k1_0, Ke, Ge)
        J_tr[0, 1] = (r0p - r0m) / (2.0 * hq)
        J_tr[1, 1] = (r1p - r1m) / (2.0 * hq)

        r0p, r1p, _, _, _ = eval_residuals(
            p_sol, q_sol, p_tr, q_tr,
            Theta_0 + hx * dTheta_dx, k3_0 + hx * dk3_dx, Theta_sig_0 + hx * dTheta_sig_dx, k1_0 + hx * dk1_dx,
            Ke, Ge,
        )
        r0m, r1m, _, _, _ = eval_residuals(
            p_sol, q_sol, p_tr, q_tr,
            Theta_0 - hx * dTheta_dx, k3_0 - hx * dk3_dx, Theta_sig_0 - hx * dTheta_sig_dx, k1_0 - hx * dk1_dx,
            Ke, Ge,
        )
        J_tr[0, 2] = (r0p - r0m) / (2.0 * hx)
        J_tr[1, 2] = (r1p - r1m) / (2.0 * hx)

        r0p, r1p, _, _, _ = eval_residuals(p_sol, q_sol, p_tr, q_tr, Theta_0, k3_0, Theta_sig_0, k1_0, kappa_KG * (Ge + hge), Ge + hge)
        r0m, r1m, _, _, _ = eval_residuals(p_sol, q_sol, p_tr, q_tr, Theta_0, k3_0, Theta_sig_0, k1_0, kappa_KG * (Ge - hge), Ge - hge)
        J_tr[0, 3] = (r0p - r0m) / (2.0 * hge)
        J_tr[1, 3] = (r1p - r1m) / (2.0 * hge)

        sens = -np.linalg.solve(J_y, J_tr)
        return True, p_sol, q_sol, max(0.0, dgam_p), pp_new, sens

    for _ in range(0 if force_1d_fallback else 40):
        R0, R1, dgam_p, deps_v_pc, pp_new = eval_residuals(p_cur, q_cur, p_tr, q_tr, Theta_0, k3_0, Theta_sig_0, k1_0, Ke, Ge)
        if max(abs(R0) / scale0, abs(R1) / scale1) < 1.0e-12:
            ok_f, p_f, q_f, dg_f, pp_f, sens_f = finalize_r4_sens(
                p_cur, q_cur, dgam_p, deps_v_pc, pp_new
            )
            if ok_f:
                return True, p_f, q_f, dg_f, pp_f, sens_f
            break

        hp = max(1.0e-7, 1.0e-7 * abs(p_cur))
        hq = max(1.0e-7, 1.0e-7 * max(1.0, abs(q_cur)))
        r0p, r1p, _, _, _ = eval_residuals(p_cur + hp, q_cur, p_tr, q_tr, Theta_0, k3_0, Theta_sig_0, k1_0, Ke, Ge)
        r0m, r1m, _, _, _ = eval_residuals(p_cur - hp, q_cur, p_tr, q_tr, Theta_0, k3_0, Theta_sig_0, k1_0, Ke, Ge)
        J00 = (r0p - r0m) / (2.0 * hp)
        J10 = (r1p - r1m) / (2.0 * hp)
        r0p, r1p, _, _, _ = eval_residuals(p_cur, q_cur + hq, p_tr, q_tr, Theta_0, k3_0, Theta_sig_0, k1_0, Ke, Ge)
        r0m, r1m, _, _, _ = eval_residuals(p_cur, q_cur - hq, p_tr, q_tr, Theta_0, k3_0, Theta_sig_0, k1_0, Ke, Ge)
        J01 = (r0p - r0m) / (2.0 * hq)
        J11 = (r1p - r1m) / (2.0 * hq)
        det = J00 * J11 - J01 * J10
        if abs(det) < 1.0e-30:
            break
        dp = -(J11 * R0 - J01 * R1) / det
        dq = -(-J10 * R0 + J00 * R1) / det

        alpha_ls = 1.0
        for _ in range(12):
            p_next = p_cur + alpha_ls * dp
            q_next = max(0.0, q_cur + alpha_ls * dq)
            if (p_next + p.a_apex) > 0.99 * p.p_min and (
                failure_mode or (Theta_0 * q_next) < 1.00001 * p.M_c * max(p.p_min, p_next + p.a_apex)
            ):
                p_cur, q_cur = p_next, q_next
                break
            alpha_ls *= 0.5
        else:
            break

    if failure_mode:
        p_lo = p.p_min - p.a_apex
        p_hi = p_tr + Ke * max(0.0, p.sin_psi) * (c_max * q_tr / (3.0 * Ge))
        _, r1_lo, _, _, _ = eval_residuals(
            p_lo, (p.M_c / Theta_0) * (p_lo + p.a_apex), p_tr, q_tr, Theta_0, k3_0, Theta_sig_0, k1_0, Ke, Ge
        )
        _, r1_hi, _, _, _ = eval_residuals(
            p_hi, (p.M_c / Theta_0) * (p_hi + p.a_apex), p_tr, q_tr, Theta_0, k3_0, Theta_sig_0, k1_0, Ke, Ge
        )
        if r1_lo <= 0.0 and r1_hi >= 0.0:
            p_est = 0.5 * (p_lo + p_hi)
            for _ in range(50):
                q_est = (p.M_c / Theta_0) * (p_est + p.a_apex)
                R0, R1, dgam_p, deps_v_pc, pp_new = eval_residuals(
                    p_est, q_est, p_tr, q_tr, Theta_0, k3_0, Theta_sig_0, k1_0, Ke, Ge
                )
                res_norm = max(abs(R0) / scale0, abs(R1) / scale1)
                if res_norm < 1.0e-12 or (
                    abs(p_hi - p_lo) <= 1.0e-14 * max(1.0, abs(p_est)) and res_norm < 1.0e-9
                ):
                    return finalize_r4_sens(p_est, q_est, dgam_p, deps_v_pc, pp_new)
                if R1 > 0.0:
                    p_hi = p_est
                else:
                    p_lo = p_est
                p_est = 0.5 * (p_lo + p_hi)
    else:
        def solve_q_for_p(p_val: float):
            p_hat_v = max(p.p_min, p_val + p.a_apex)
            q_hi_v = min(q_tr, (p.M_c / Theta_0) * p_hat_v)
            q_lo_v = 0.0
            r0_lo, r1_lo, dg_lo, dv_lo, pp_lo = eval_residuals(
                p_val, q_lo_v, p_tr, q_tr, Theta_0, k3_0, Theta_sig_0, k1_0, Ke, Ge
            )
            r0_hi, r1_hi, dg_hi, dv_hi, pp_hi = eval_residuals(
                p_val, q_hi_v, p_tr, q_tr, Theta_0, k3_0, Theta_sig_0, k1_0, Ke, Ge
            )
            if r0_hi <= 0.0:
                return q_hi_v, r0_hi, r1_hi, dg_hi, dv_hi, pp_hi
            if r0_lo >= 0.0:
                return q_lo_v, r0_lo, r1_lo, dg_lo, dv_lo, pp_lo
            q_m = 0.5 * (q_lo_v + q_hi_v)
            for it_q in range(60):
                r0_m, r1_m, dg_m, dv_m, pp_m = eval_residuals(
                    p_val, q_m, p_tr, q_tr, Theta_0, k3_0, Theta_sig_0, k1_0, Ke, Ge
                )
                if abs(r0_m) / scale0 < 1.0e-14 or abs(q_hi_v - q_lo_v) <= 1.0e-14 * max(1.0, q_hi_v):
                    return q_m, r0_m, r1_m, dg_m, dv_m, pp_m
                if r0_m > 0.0:
                    q_hi_v, r0_hi = q_m, r0_m
                else:
                    q_lo_v, r0_lo = q_m, r0_m
                if (it_q % 2 == 0) and abs(r0_hi - r0_lo) > 1.0e-30:
                    q_sec = q_lo_v - r0_lo * (q_hi_v - q_lo_v) / (r0_hi - r0_lo)
                    q_m = (
                        q_sec
                        if (q_lo_v + 0.05 * (q_hi_v - q_lo_v) < q_sec < q_hi_v - 0.05 * (q_hi_v - q_lo_v))
                        else 0.5 * (q_lo_v + q_hi_v)
                    )
                else:
                    q_m = 0.5 * (q_lo_v + q_hi_v)
            r0_m, r1_m, dg_m, dv_m, pp_m = eval_residuals(
                p_val, q_m, p_tr, q_tr, Theta_0, k3_0, Theta_sig_0, k1_0, Ke, Ge
            )
            return q_m, r0_m, r1_m, dg_m, dv_m, pp_m

        p_lo = p.p_min - p.a_apex
        p_hi = p_tr + Ke * max(0.0, p.sin_psi) * (c_max * q_tr / (3.0 * Ge))
        _, _, r1_lo, _, _, _ = solve_q_for_p(p_lo)
        _, _, r1_hi, _, _, _ = solve_q_for_p(p_hi)
        if r1_lo <= 0.0 and r1_hi >= 0.0:
            p_est = 0.5 * (p_lo + p_hi)
            for it_p in range(60):
                q_est, R0, R1, dgam_p, deps_v_pc, pp_new = solve_q_for_p(p_est)
                res_norm = max(abs(R0) / scale0, abs(R1) / scale1)
                if res_norm < 1.0e-12 or (
                    abs(p_hi - p_lo) <= 1.0e-14 * max(1.0, abs(p_est)) and res_norm < 1.0e-9
                ):
                    return finalize_r4_sens(p_est, q_est, dgam_p, deps_v_pc, pp_new)
                if R1 > 0.0:
                    p_hi, r1_hi = p_est, R1
                else:
                    p_lo, r1_lo = p_est, R1
                if (it_p % 2 == 0) and abs(r1_hi - r1_lo) > 1.0e-30:
                    p_sec = p_lo - r1_lo * (p_hi - p_lo) / (r1_hi - r1_lo)
                    p_est = (
                        p_sec
                        if (p_lo + 0.05 * (p_hi - p_lo) < p_sec < p_hi - 0.05 * (p_hi - p_lo))
                        else 0.5 * (p_lo + p_hi)
                    )
                else:
                    p_est = 0.5 * (p_lo + p_hi)

    return False, p_cur, q_cur, 0.0, p_p_n, np.zeros((2, 4))


# --------------------------------------------------------------------------- #
#  Full 3D Return Map & 6x6 Consistent Algorithmic Tangent                    #
# --------------------------------------------------------------------------- #
def _solve_tension_corner(
    p: HSParams, p_cut: float, p_tr: float, q_tr: float, x: float,
    Ke: float, Ge: float, gamma_p_n: float, p_p_n: float, void_ratio: float,
    lam_tol: float = 0.0, cap_hardens: bool = True,
):
    """Tension cutoff at and above the floored apex: p = p_cut, q continuous with the cone
    (WP-210 r4; at the floored apex p_cut = p_min - a since WP-285 G07).

    Mirrors LadrunoHSKernel.h solve_tension_corner. The shear-mechanism hardening is the
    PLAXIS measure dgam = c_gam(k1, sin psi_m(q)) (q_tr - q)/(3 Ge), as in regimes 1/2/4.
    Returns (ok, q, dgam, sens[2x4], mode, q_lim, p_p); ok is False when shear dilatancy alone lifts p
    above p_cut (tension inactive). mode (the kernel's mode_out, WP-285 G07 floor): 0 q = q_tr,
    1 shear root, 2 failure line at p_cut, 3 cap, 4 shear + cap, 5 failure line + cap; 2 and 5 are "fully
    detached". q_lim (the kernel's q_lim_out, WP-285 part 3): the min(q_fail, q_cap) the mode test compared
    q_tr with; every mode with q_lim == 0.0 (the stress-free c' = 0 apex point) is detached too.

    WP-1368: the cap hardens at the cut. Where it binds, q is the root on [q_cap, min(q_tr, q_fail)] of
      G(q) = <Phi_s(p_cut, q) - gamma_p_n> / c_gam + k d_v - (q_tr - q) / (3 Ge),  k = q / (alpha^2 p_hat),
      d_v = _cap_dv_inverse(P),  P = sqrt(q^2 / alpha^2 + p_hat^2),
    or q = q_fail when G(q_fail) < 0; p_p = P - a and lambda_t gains + d_v. lam_tol is the slack of the
    lambda_t test (a strain). cap_hardens False (a step that starts below the pressure floor): q = q_cap and
    p_p = p_p_n, mode 3, detached.
    """
    Theta, dTheta_dx, k3, dk3_dx, Th_sig, dTh_sig_dx = lode_factors_and_derivs(p, x)
    k1, dk1_dx = k1_and_deriv(p, x)
    sens = np.zeros((2, 4))
    alpha2 = p.alpha_cap ** 2
    p_hat = max(p.p_min, p_cut + p.a_apex)
    q_fail = p.M_c * p_hat / Theta
    pp_hat = p_p_n + p.a_apex
    q_cap = math.sqrt(max(0.0, alpha2 * (pp_hat * pp_hat - p_hat * p_hat)))
    fail_binds = q_fail <= q_cap
    q_lim = min(q_fail, q_cap)
    i3G = 1.0 / (3.0 * Ge)

    def res(q):
        Phi, _, dPq = _phi_shear(p, p_cut, q, k3, Th_sig)
        sp, _, dsq = _rowe_dilatancy(p, p_cut, q, void_ratio, k3, Th_sig)
        cg, _, dcg_ds = gamma_factor(k1, dk1_dx, sp)
        e = (q_tr - q) * i3G
        return Phi - gamma_p_n - cg * e, dPq + cg * i3G - dcg_ds * dsq * e

    q_hi = min(q_tr, q_lim)
    R_hi, _ = res(q_hi)
    if R_hi <= 0.0:
        q = q_hi
        mode = 0 if q_tr <= q_lim else (2 if fail_binds else 3)
    else:
        lo, hi, q = 0.0, q_hi, q_hi
        for _ in range(100):
            R, Rq = res(q)
            if abs(R) < 1.0e-14 or (hi - lo) <= 1.0e-15 * max(1.0, hi):
                break
            if R > 0.0:
                hi = q
            else:
                lo = q
            qn = q - R / Rq if Rq > 0.0 else 0.5 * (lo + hi)
            q = qn if lo < qn < hi else 0.5 * (lo + hi)
        mode = 1

    # WP-1368: the hardening cap (modes 3, 4, 5)
    cap_on = mode == 3 and cap_hardens
    d_v, k_cap, G_q = 0.0, 0.0, 0.0
    if cap_on:
        def cap_res(qq):
            """(G, dG/dq, d_v, k, shear active) at qq."""
            P = math.sqrt(qq * qq / alpha2 + p_hat * p_hat)
            dv = _cap_dv_inverse(p, p_p_n, P)
            k = qq / (alpha2 * p_hat)
            dP = p.beta_cap * (P / p.p_hat_ref) ** (-p.m) * qq / (alpha2 * P) if P > pp_hat else 0.0
            G = k * dv - (q_tr - qq) * i3G
            Gq = dv / (alpha2 * p_hat) + k * dP + i3G
            Phi, _, dPq = _phi_shear(p, p_cut, qq, k3, Th_sig)
            on = Phi > gamma_p_n
            if on:
                sp, _, dsq = _rowe_dilatancy(p, p_cut, qq, void_ratio, k3, Th_sig)
                cg, _, dcg_ds = gamma_factor(k1, dk1_dx, sp)
                G += (Phi - gamma_p_n) / cg
                Gq += (dPq - (Phi - gamma_p_n) * dcg_ds * dsq / cg) / cg
            return G, Gq, dv, k, on

        r_f = cap_res(q_fail) if q_fail < q_tr else None
        if r_f is not None and r_f[0] < 0.0:
            q, mode = q_fail, 5
            _, G_q, d_v, k_cap, _ = r_f
        else:
            lo, hi = q_cap, min(q_tr, q_fail)
            q = hi
            for _ in range(100):
                G, Gq, _, _, _ = cap_res(q)
                if abs(G) < 1.0e-16 or (hi - lo) <= 1.0e-15 * hi:
                    break
                if G > 0.0:
                    hi = q
                else:
                    lo = q
                qn = q - G / Gq if Gq > 0.0 else 0.5 * (lo + hi)
                q = qn if lo < qn < hi else 0.5 * (lo + hi)
            _, G_q, d_v, k_cap, on = cap_res(q)
            mode = 4 if on else 3

    if mode in (2, 5):
        s_psim = 0.0 if (p.emax > 0.0 and void_ratio >= p.emax and p.sin_psi > 0.0) else p.sin_psi
    elif mode != 0:
        s_psim = _rowe_dilatancy(p, p_cut, q, void_ratio, k3, Th_sig)[0]
    else:
        s_psim = 0.0
    cg, dcg_dx, dcg_ds = gamma_factor(k1, dk1_dx, s_psim)
    dgam = 0.0 if mode == 0 else cg * (q_tr - q) * i3G
    if cap_on:
        dgam = 0.0 if mode == 3 else cg * ((q_tr - q) * i3G - k_cap * d_v)
    if (p_cut - p_tr) / Ke - s_psim * dgam + d_v < -lam_tol:
        return False, 0.0, 0.0, sens, -1, q_lim, p_p_n
    pp_new = max(p_p_n, math.sqrt(q * q / alpha2 + p_hat * p_hat) - p.a_apex) if cap_on else p_p_n

    if mode == 0:
        sens[1, 1] = 1.0
    elif mode == 1:
        _, _, dPq, dPx = _phi_shear(p, p_cut, q, k3, Th_sig, dk3_dx, dTh_sig_dx, return_dx=True)
        _, _, dsq, dsx = _rowe_dilatancy(p, p_cut, q, void_ratio, k3, Th_sig, dk3_dx, dTh_sig_dx, return_dx=True)
        e = (q_tr - q) * i3G
        Rq = dPq + cg * i3G - dcg_ds * dsq * e
        sens[1, 1] = (cg * i3G) / Rq
        sens[1, 2] = -(dPx - (dcg_dx + dcg_ds * dsx) * e) / Rq
        sens[1, 3] = -(cg * e / Ge) / Rq
    elif mode in (2, 5):
        sens[1, 2] = -q / Theta * dTheta_dx
    elif cap_on:   # modes 3 and 4: dq/dtheta = -G_theta / G_q
        G_x = 0.0
        if mode == 4:
            Phi, _, _, dPx = _phi_shear(p, p_cut, q, k3, Th_sig, dk3_dx, dTh_sig_dx, return_dx=True)
            _, _, _, dsx = _rowe_dilatancy(p, p_cut, q, void_ratio, k3, Th_sig, dk3_dx, dTh_sig_dx, return_dx=True)
            G_x = (dPx - (Phi - gamma_p_n) * (dcg_dx + dcg_ds * dsx) / cg) / cg
        sens[1, 1] = i3G / G_q
        sens[1, 2] = -G_x / G_q
        sens[1, 3] = -((q_tr - q) * i3G / Ge) / G_q
    return True, q, dgam, sens, mode, q_lim, pp_new


def _starts_below_floor(p: HSParams, p_cut: float, p_start: float) -> bool:
    """WP-1368, mirror of starts_below_floor: the mean cut is the floored apex (c = 0) and the step's committed
    mean stress is under it (a stress-free start); the cap then stays frozen at the cut, and a load under p_min
    does not converge (with a hardening cap it would converge to a heave)."""
    return p_cut + p.a_apex <= p.p_min * (1.0 + 1.0e-9) and p_start < p_cut - 1.0e-9 * p.p_min


def _solve_phi0_q(p: HSParams, q_tr: float, x: float, Ge: float, gamma_p_n: float):
    """WP-310 (G13): mirror of solve_phi0_q, the phi = 0 return of q (p decoupled: s = 1, q_a = qf0 / Rf,
    q_f = qf0 / Theta(x), psi_m = 0). R(q) = Phi_s(q) - gamma_p_n - c_gam (q_tr - q) / (3 Ge), c_gam = 3 k1 at
    s_psim = 0; mode 0 q = q_tr, 1 the root of R on [0, min(q_tr, q_f)] (the loop of _solve_tension_corner), 2 the
    failure line q = q_f. Returns (q, dgam, sens_q[4] = dq/d(p_tr, q_tr, x, Ge), mode)."""
    Theta, dTheta_dx, k3, dk3_dx, Th_sig, dTh_sig_dx = lode_factors_and_derivs(p, x)
    k1, dk1_dx = k1_and_deriv(p, x)
    sens_q = np.zeros(4)
    q_f = p.qf0 / Theta
    i3G = 1.0 / (3.0 * Ge)
    cg, dcg_dx, _ = gamma_factor(k1, dk1_dx, 0.0)

    def res(q):
        Phi, _, dPq = _phi_shear(p, 0.0, q, k3, Th_sig)
        return Phi - gamma_p_n - cg * (q_tr - q) * i3G, dPq + cg * i3G

    q_hi = min(q_tr, q_f)
    R_hi, _ = res(q_hi)
    if R_hi <= 0.0:
        q = q_hi
        mode = 2 if q_tr > q_f else 0
    else:
        lo, hi, q = 0.0, q_hi, q_hi
        for _ in range(100):
            R, Rq = res(q)
            if abs(R) < 1.0e-14 or (hi - lo) <= 1.0e-15 * max(1.0, hi):
                break
            if R > 0.0:
                hi = q
            else:
                lo = q
            qn = q - R / Rq if Rq > 0.0 else 0.5 * (lo + hi)
            q = qn if lo < qn < hi else 0.5 * (lo + hi)
        mode = 1
    dgam = 0.0 if mode == 0 else cg * (q_tr - q) * i3G
    if mode == 0:
        sens_q[1] = 1.0
    elif mode == 1:
        _, _, dPq, dPx = _phi_shear(p, 0.0, q, k3, Th_sig, dk3_dx, dTh_sig_dx, return_dx=True)
        e = (q_tr - q) * i3G
        Rq = dPq + cg * i3G
        sens_q[1] = (cg * i3G) / Rq
        sens_q[2] = -(dPx - dcg_dx * e) / Rq
        sens_q[3] = -(cg * e / Ge) / Rq
    else:
        sens_q[2] = -q / Theta * dTheta_dx
    return q, dgam, sens_q, mode


# --------------------------------------------------------------------------- #
#  WP-310 (G05): principal-stress (Rankine) tension cutoff, -tension rankine   #
#  (mirror of rankine_active / tension_p_cut / solve_rankine_corner in         #
#  LadrunoHSKernel.h; the mode order and the brackets of the design            #
#  prototype return_rankine_v3, scratch wave-c/G05/rankine_proto.py)           #
# --------------------------------------------------------------------------- #
RK_APEX, RK_T0, RK_TS, RK_TF, RK_TC, RK_TSC, RK_TFC = 0, 1, 2, 3, 4, 5, 6
RK_NAMES = ("apex", "T0", "TS", "TF", "TC", "TSC", "TFC")
RK_TOL = 1.0e-10        # the multiplier / surface tolerance of the corner modes (prototype tol)


def rankine_active(p: HSParams) -> bool:
    """Mirror of rankine_active: the Rankine plane sigma_3 = -sigma_t cuts the admissible set above the floored
    apex only while -sigma_t > p_min - a (owner question Q5 (a)); otherwise Rankine mode is the mean mode."""
    return p.tension_mode == "rankine" and -p.sigma_t > p.p_min - p.a_apex


def tension_p_cut(p: HSParams) -> float:
    """Mirror of tension_p_cut: the mean cut of the tension block, max(p_min - a, -sigma_t); p_min - a (the floored
    apex alone) when the Rankine plane is active. WP-310 (G13): -sigma_t at phi = 0 (no apex)."""
    if p.phi0:
        return -p.sigma_t
    p_apex = p.p_min - p.a_apex
    if p.tension_mode == "rankine" and -p.sigma_t > p_apex:
        return p_apex
    return max(p_apex, -p.sigma_t)


def rankine_tol(s3c: float, q: float) -> float:
    """The sigma_3 acceptance slack of a cone return in Rankine mode: 1e-12 max(1, |s3c|, q)."""
    return 1.0e-12 * max(1.0, abs(s3c), q)


def rankine_sigma3(p: HSParams, sig6: np.ndarray) -> float:
    """The kernel's minor principal stress p - k3(x) q of a (compression positive) stress."""
    pm, q, x, _, _, _ = invariants_and_lode_grad(p, np.asarray(sig6, dtype=float))
    _, _, k3, _, _, _ = lode_factors_and_derivs(p, x)
    return pm - k3 * q


def _cap_dv_inverse(p: HSParams, p_p_n: float, pp_hat_target: float) -> float:
    """Inverse of _cap_pp_and_deriv: the d eps_v^pc >= 0 with pp_hat(d) = target (0 below the committed cap)."""
    pp_hat_n = max(p.p_min, p_p_n + p.a_apex)
    if pp_hat_target <= pp_hat_n:
        return 0.0
    if abs(1.0 - p.m) > 1.0e-8:
        om = 1.0 - p.m
        base_n = (pp_hat_n / p.p_hat_ref) ** om
        return (p.beta_cap * p.p_hat_ref / om) * ((pp_hat_target / p.p_hat_ref) ** om - base_n)
    return p.beta_cap * p.p_hat_ref * math.log(pp_hat_target / pp_hat_n)


def _rk_bisect(f, lo: float, hi: float):
    """The corner's bracketed bisection (prototype bisect_root, plus a finiteness guard): root or None."""
    flo, fhi = f(lo), f(hi)
    if not (math.isfinite(flo) and math.isfinite(fhi)):
        return None
    if flo == 0.0:
        return lo
    if fhi == 0.0:
        return hi
    if flo * fhi > 0.0:
        return None
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        fm = f(mid)
        if fm == 0.0 or (hi - lo) <= 1.0e-15 * max(1.0, abs(hi)):
            return mid
        if (fm > 0.0) == (fhi > 0.0):
            hi, fhi = mid, fm
        else:
            lo, flo = mid, fm
    return 0.5 * (lo + hi)


def _rankine_residual(p: HSParams, mode: int, s3c: float, q: float, p_tr: float, q_tr: float, k3: float,
                      Ths: float, k1: float, Ge: float, gamma_p_n: float, p_p_n: float, void_ratio: float) -> float:
    """The 1D residual R(q) of the corner modes TS, TC and TSC on the plane p(q) = s3c + k3 q (mirror of
    rankine_residual<T>). D(q) = q_tr - q - (3 k3 / kappa)(p(q) - p_tr) = 3 Ge [dgam (1/c_gam - k3 sin psi_m) +
    d_v (k3 + q / (alpha^2 p_hat))]."""
    kap = p.Kur_ref / p.Gur_ref
    alpha2 = p.alpha_cap * p.alpha_cap
    pv = s3c + k3 * q
    D = q_tr - q - (3.0 * k3 / kap) * (pv - p_tr)
    phat = max(p.p_min, pv + p.a_apex)
    if mode in (RK_TS, RK_TSC):
        Phi = _phi_shear(p, pv, q, k3, Ths)[0]
        sp = _rowe_dilatancy(p, pv, q, void_ratio, k3, Ths)[0]
        cg = gamma_factor(k1, 0.0, sp)[0]
        dv = _cap_dv_inverse(p, p_p_n, math.sqrt(q * q / alpha2 + phat * phat)) if mode == RK_TSC else 0.0
        dg = (D - 3.0 * Ge * dv * (k3 + q / (alpha2 * phat))) / (3.0 * Ge * (1.0 / cg - k3 * sp))
        return Phi - gamma_p_n - dg
    dv = D / (3.0 * Ge * (k3 + q / (alpha2 * phat)))
    pp_new = _cap_pp_and_deriv(p, p_p_n, dv)[0]
    return q * q / alpha2 + phat * phat - (pp_new + p.a_apex) ** 2


def _solve_rankine_corner(
    p: HSParams, s3c: float, p_tr: float, q_tr: float, x: float,
    Ke: float, Ge: float, gamma_p_n: float, p_p_n: float, void_ratio: float,
):
    """Lode-frozen Rankine return (mirror of solve_rankine_corner): returns (ok, mode, p, q, dgam, p_p_new, sens 2x4).

    On the plane sigma_3 = p - k3(x) q = s3c at the trial Lode angle the flows per unit multiplier are Rankine
    (-1, k3), shear (-sin psi_m, 1/c_gam) and the hardening cap (1, q / (alpha^2 p_hat)) in (d eps_v^p, d eps_q^p);
    p = p_tr - Ke d eps_v^p, q = q_tr - 3 Ge d eps_q^p. Modes in the prototype's order, the first that closes with
    every multiplier >= -RK_TOL and the other surfaces held wins: apex (q_R <= 0), T0 (Rankine alone), TS (+ shear),
    TF (+ failure line), TC (+ hardening cap), TSC (+ shear + hardening cap), TFC (+ failure + hardening cap).
    sens rows (p, q) wrt (p_tr, q_tr, x, Ge): T0 closed form, TF / TFC the x column, apex zero; TS / TC / TSC the
    implicit-function theorem on _rankine_residual by central differences (the kernel uses one Dual<5> pass)."""
    Theta, dTheta_dx, k3, dk3_dx, Ths, dThs_dx = lode_factors_and_derivs(p, x)
    k1, dk1_dx = k1_and_deriv(p, x)
    kap = p.Kur_ref / p.Gur_ref
    a = p.a_apex
    alpha2 = p.alpha_cap ** 2
    tol = RK_TOL
    s_psi_f = 0.0 if (p.emax > 0.0 and void_ratio >= p.emax and p.sin_psi > 0.0) else p.sin_psi
    sens = np.zeros((2, 4))
    cap_bar = tol * max(1.0, (p_p_n + a) ** 2)

    def p_of(q):
        return s3c + k3 * q

    def D(q):
        return q_tr - q - (3.0 * k3 / kap) * (p_of(q) - p_tr)

    def phat(q):
        return max(p.p_min, p_of(q) + a)

    def fshear(q):
        return _phi_shear(p, p_of(q), q, k3, Ths)[0] - gamma_p_n

    def fcap_committed(q):
        return q * q / alpha2 + phat(q) ** 2 - (p_p_n + a) ** 2

    def sp_at(q):
        return _rowe_dilatancy(p, p_of(q), q, void_ratio, k3, Ths)[0]

    def dg_shear(q, sp, dv=0.0):
        cg = gamma_factor(k1, dk1_dx, sp)[0]
        return (D(q) - 3.0 * Ge * dv * (k3 + q / (alpha2 * phat(q)))) / (3.0 * Ge * (1.0 / cg - k3 * sp))

    def dv_cap_at(q):
        return _cap_dv_inverse(p, p_p_n, math.sqrt(q * q / alpha2 + phat(q) ** 2))

    def ift_sens(mode, q):
        # dq/dtheta = -R_theta / R_q, theta = (p_tr, q_tr, x, Ge); x through (k3, Theta_sig, k1).
        def R(qq=q, ptr=p_tr, qtr=q_tr, kk3=k3, tths=Ths, kk1=k1, ge=Ge):
            return _rankine_residual(p, mode, s3c, qq, ptr, qtr, kk3, tths, kk1, ge, gamma_p_n, p_p_n, void_ratio)

        def cd(fun, v):
            h = 1.0e-6 * max(1.0, abs(v))
            return (fun(v + h) - fun(v - h)) / (2.0 * h)

        Rq = cd(lambda v: R(qq=v), q)
        Rp = cd(lambda v: R(ptr=v), p_tr)
        Rqt = cd(lambda v: R(qtr=v), q_tr)
        Rk3 = cd(lambda v: R(kk3=v), k3)
        Rth = cd(lambda v: R(tths=v), Ths)
        Rk1 = cd(lambda v: R(kk1=v), k1)
        Rge = cd(lambda v: R(ge=v), Ge)
        Rx = Rk3 * dk3_dx + Rth * dThs_dx + Rk1 * dk1_dx
        out = np.zeros((2, 4))
        for c_, Rt in enumerate((Rp, Rqt, Rx, Rge)):
            out[1, c_] = -Rt / Rq
            out[0, c_] = k3 * out[1, c_]
        out[0, 2] += dk3_dx * q
        return out

    s3_tr = p_tr - k3 * q_tr
    lam_R = (s3c - s3_tr) / (Ke + 3.0 * Ge * k3 * k3)
    q_R = q_tr - 3.0 * Ge * k3 * lam_R
    den_F = Theta - p.M_c * k3
    q_F = p.M_c * (a + s3c) / den_F

    # apex
    if q_R <= 0.0:
        return True, RK_APEX, s3c, 0.0, 0.0, p_p_n, sens
    # T0: Rankine alone (closed form; independent of Ge since Ke = kappa Ge). lambda_R >= 0: a trial that is
    # Rankine-admissible (the corner called after a cone return crossed the plane) has no T0 return.
    q = q_R
    if (lam_R >= -tol and fshear(q) <= tol and q <= q_F * (1.0 + 1.0e-12)
            and fcap_committed(q) <= cap_bar):
        Np = kap + 3.0 * k3 * k3
        u = s3c - s3_tr
        sens[0, 0] = 1.0 - kap / Np
        sens[0, 1] = kap * k3 / Np
        sens[1, 0] = 3.0 * k3 / Np
        sens[1, 1] = 1.0 - 3.0 * k3 * k3 / Np
        dq_dk3 = -3.0 * ((u + k3 * q_tr) * Np - 6.0 * k3 * k3 * u) / (Np * Np)
        sens[1, 2] = dq_dk3 * dk3_dx
        sens[0, 2] = (q + k3 * dq_dk3) * dk3_dx
        return True, RK_T0, p_of(q), q, 0.0, p_p_n, sens
    # TS: Rankine + shear, root in [0, min(q_R, q_F)]
    qhi = min(q_R, q_F)

    def RS(qq):
        return _rankine_residual(p, RK_TS, s3c, qq, p_tr, q_tr, k3, Ths, k1, Ge, gamma_p_n, p_p_n, void_ratio)

    if RS(qhi) > 0.0:
        q = _rk_bisect(RS, 0.0, qhi)
        if q is not None:
            sp = sp_at(q)
            dg = dg_shear(q, sp)
            lam = (p_of(q) - p_tr) / Ke - sp * dg
            if lam >= -tol and dg >= -tol and fcap_committed(q) <= cap_bar:
                return True, RK_TS, p_of(q), q, dg, p_p_n, ift_sens(RK_TS, q)
    # TF: Rankine + failure line (q, p depend on x only)
    if q_F <= q_R:
        q = q_F
        dg = dg_shear(q, s_psi_f)
        lam = (p_of(q) - p_tr) / Ke - s_psi_f * dg
        if lam >= -tol and dg >= -tol and fcap_committed(q) <= cap_bar:
            dqF_dx = -q_F * (dTheta_dx - p.M_c * dk3_dx) / den_F
            sens[1, 2] = dqF_dx
            sens[0, 2] = dk3_dx * q + k3 * dqF_dx
            return True, RK_TF, p_of(q), q, dg, p_p_n, sens
    # TC: Rankine + hardening cap, root in [0, min(q_R, q_F)]
    qhc = min(q_R, q_F)

    def RC(qq):
        return _rankine_residual(p, RK_TC, s3c, qq, p_tr, q_tr, k3, Ths, k1, Ge, gamma_p_n, p_p_n, void_ratio)

    if RC(qhc) > 0.0:
        q = _rk_bisect(RC, 0.0, qhc)
        if q is not None:
            dv = D(q) / (3.0 * Ge * (k3 + q / (alpha2 * phat(q))))
            lam = (p_of(q) - p_tr) / Ke + dv
            if lam >= -tol and dv >= -tol and fshear(q) <= tol and q <= q_F * (1.0 + 1.0e-12):
                pp_new = _cap_pp_and_deriv(p, p_p_n, dv)[0]
                return True, RK_TC, p_of(q), q, 0.0, pp_new, ift_sens(RK_TC, q)
    # TSC: Rankine + shear + hardening cap; scan (0, min(q_F, max(q_R, q_tr))] in 400 steps, bisect the first
    # sign change (the prototype's bracket)

    def RSC(qq):
        return _rankine_residual(p, RK_TSC, s3c, qq, p_tr, q_tr, k3, Ths, k1, Ge, gamma_p_n, p_p_n, void_ratio)

    Qs = min(q_F, max(q_R, q_tr))
    step = Qs / 400.0
    root = None
    prev_q = step
    prev_v = RSC(prev_q)
    for i in range(2, 401):
        qi = Qs if i == 400 else i * step
        vi = RSC(qi)
        if (prev_v <= 0.0 < vi) or (prev_v >= 0.0 > vi):
            root = _rk_bisect(RSC, prev_q, qi)
            break
        prev_q, prev_v = qi, vi
    if root is not None:
        q = root
        dv = dv_cap_at(q)
        sp = sp_at(q)
        dg = dg_shear(q, sp, dv)
        lam = (p_of(q) - p_tr) / Ke - sp * dg + dv
        if lam >= -tol and dg >= -tol and dv >= -tol and q <= q_F * (1.0 + 1.0e-12):
            pp_new = _cap_pp_and_deriv(p, p_p_n, dv)[0]
            return True, RK_TSC, p_of(q), q, dg, pp_new, ift_sens(RK_TSC, q)
    # TFC: Rankine + failure + hardening cap (a point)
    q = q_F
    dv = dv_cap_at(q)
    dg = dg_shear(q, s_psi_f, dv)
    lam = (p_of(q) - p_tr) / Ke - s_psi_f * dg + dv
    if lam >= -tol and dg >= -tol and dv >= -tol:
        pp_new = _cap_pp_and_deriv(p, p_p_n, dv)[0]
        dqF_dx = -q_F * (dTheta_dx - p.M_c * dk3_dx) / den_F
        sens[1, 2] = dqF_dx
        sens[0, 2] = dk3_dx * q + k3 * dqF_dx
        return True, RK_TFC, p_of(q), q, dg, pp_new, sens
    return False, -1, 0.0, 0.0, 0.0, p_p_n, sens


def _plastic_strain_accumulate(Ke: float, Ge: float, sig_tr: np.ndarray, sig_new: np.ndarray,
                               eps_p_n: np.ndarray) -> np.ndarray:
    """WP-310 (G17), mirror of plastic_strain_accumulate (LadrunoHSKernel.h), expression for expression:
    eps_p_n + C_e(Ke, Ge)^-1 (sig_tr - sig_new), normal pd / (3 Ke) + (d_i - pd) / (2 Ge), shear d_i / Ge."""
    d = [float(sig_tr[i]) - float(sig_new[i]) for i in range(6)]
    pd = (d[0] + d[1] + d[2]) / 3.0
    out = np.zeros(6, dtype=float)
    for i in range(3):
        out[i] = float(eps_p_n[i]) + (pd / (3.0 * Ke) + (d[i] - pd) / (2.0 * Ge))
    for i in range(3, 6):
        out[i] = float(eps_p_n[i]) + d[i] / Ge
    return out


def return_map_3d(
    p: HSParams, st_n: HSState, eps_new: np.ndarray, tension_floor: bool = True,
    rankine_mode: Optional[list] = None,
) -> Tuple[HSState, np.ndarray, str]:
    """Perform the 4-surface Hardening Soil + HSsmall return map for strain eps_new.

    tension_floor (WP-285 G07 floor, mirrors HSReturnHooks::tension_floor): True, the kernel's
    default, adds 1e-3 C_e to the tangent at a fully detached tension return (tension corner mode
    2 or 5, 3 with a frozen cap (WP-1368), and every mode with q_lim == 0.0, the stress-free c' = 0 apex point);
    False gives the consistent tangent there (the FD reference). Tangent only.

    rankine_mode (WP-310 G05, mirrors HSReturnHooks::rankine_mode): a list; with the Rankine plane
    active, a Rankine return appends its mode (RK_*) and a kept cone return appends -1. A probe only.

    Returns:
      (st_new, C_alg_6x6, regime_label)
    where regime_label is one of:
      'elastic', 'shear', 'failure', 'cap', 'shear_cap', 'failure_cap', 'tension'
    """
    st_new = st_n.copy()
    st_new.eps = np.array(eps_new, dtype=float).copy()
    deps = st_new.eps - st_n.eps
    deps_v = deps[0] + deps[1] + deps[2]

    # Void ratio update (compression-positive: deps_v > 0 decreases void ratio):
    st_new.void_ratio = st_n.void_ratio - (1.0 + st_n.void_ratio) * deps_v

    # Committed reference stress scale s_n using exact Lode minor principal stress factor k3_n:
    if float(np.dot(st_n.sig, st_n.sig)) <= 1.0e-24:
        s_n, _, _ = _stiffness_scale_and_derivs(p, 0.0, 0.0)
    else:
        p_n, q_n, x_n, _, _, _ = invariants_and_lode_grad(p, st_n.sig)
        _, _, k3_n, _, _, _ = lode_factors_and_derivs(p, x_n)
        s_n, _, _ = _stiffness_scale_and_derivs(p, p_n, q_n, k3_n)

    Ge, e_dev_new, H_new, gam_max_new, virgin_new, C_e_alg, dGe_deps = _hssmall_predictor(
        p, st_n, st_new.eps, s_n
    )
    Ke = (p.Kur_ref / p.Gur_ref) * Ge
    st_new.e_dev = e_dev_new
    st_new.H_hist = H_new
    st_new.gamma_hist_max = gam_max_new
    st_new.is_virgin = virgin_new

    deps_dev_sig = np.array(
        [
            deps[0] - deps_v / 3.0,
            deps[1] - deps_v / 3.0,
            deps[2] - deps_v / 3.0,
            0.5 * deps[3],
            0.5 * deps[4],
            0.5 * deps[5],
        ],
        dtype=float,
    )
    sig_tr = st_n.sig + Ke * deps_v * _I6_M + 2.0 * Ge * deps_dev_sig
    p_tr, q_tr, x_tr, Theta, dq_dsig_tr, _, dx_dsig_tr = invariants_and_lode_grad(
        p, sig_tr, return_dx=True
    )
    _, _, k3_tr, _, Th_sig_tr, _ = lode_factors_and_derivs(p, x_tr)

    # 1. Tension cutoff on the MEAN stress (Surface 4, p >= p_cut = max(p_min - a, -sigma_t)),
    #    mirrors the kernel: every p_tr <= p_cut trial goes through _solve_tension_corner, p = p_cut
    #    with q continuous with the cone at p_hat = max(p_min, p_cut + a), only while lambda_t >= 0
    #    (WP-210 r4 above the apex; WP-285 G07 at the floored apex p_cut = p_min - a too, where the
    #    pre-WP-285 kernel collapsed to p_cut I with a 1e-3 C_e tangent and no lambda_t test).
    #    In the corner's modes 2 and 5 (q pinned as well as p: fully detached) the tangent gets
    #    + 1e-3 C_e at the end (WP-285 G07 floor, owner decision; tangent only). WP-285 part 3 (owner
    #    decision 2026-12-10, "floor mode 0 only where q_lim = 0, the stress-free c' = 0 point"): so
    #    does every mode when the solver's q_lim is exactly 0.0 (the cap collapsed to the apex at p_cut).
    #    NOTE: this mirror's invariants return q = 0 below 1e-12 (the kernel does not), so here that
    #    mode-0 case covers q_tr < 1e-12, where the kernel is mode 3 or 4 (also floored).
    #    WP-1368: the cap hardens in the corner (modes 3 to 5), and a cone return that ends below p_cut, or that
    #    fails, goes to the same corner (the hand-over before the Rankine block); both off for a step that starts
    #    below the pressure floor (_starts_below_floor).
    #    WP-310 (G05): with the Rankine plane active (rankine_active) the mean cut is the floored apex alone
    #    (tension_p_cut); the plane is enforced after the cone regimes (the Rankine block below).
    p_apex = p.p_min - p.a_apex
    p_cut = tension_p_cut(p)
    rk = rankine_active(p)
    s3c = -p.sigma_t
    rk_pending = False
    regime = "elastic"
    p_new, q_new = p_tr, q_tr
    sens = np.array([[1.0, 0.0, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0]], dtype=float)
    solved = False
    detached = False
    cap_hardens = not _starts_below_floor(p, p_cut, float(st_n.sig[0] + st_n.sig[1] + st_n.sig[2]) / 3.0)

    def mean_corner(lam_tol):
        """(ok, q, gamma_p, p_p, sens, detached) of the mean-cut return from the committed state."""
        okt, q_t, dgam_t, sens_t, mode_t, q_lim_t, pp_t = _solve_tension_corner(
            p, p_cut, p_tr, q_tr, x_tr, Ke, Ge, st_n.gamma_p, st_n.p_p, st_n.void_ratio, lam_tol, cap_hardens
        )
        det = mode_t in (2, 5) or (mode_t == 3 and not cap_hardens) or q_lim_t == 0.0
        return okt, q_t, st_n.gamma_p + dgam_t, pp_t, sens_t, det

    if p.phi0 and p_tr <= p_cut:
        # WP-310 (G13): p = p_cut = -sigma_t, q from _solve_phi0_q (p row of sens 0); detached in its mode 2.
        q_t, dgam_t, sq, mode_t = _solve_phi0_q(p, q_tr, x_tr, Ge, st_n.gamma_p)
        p_new, q_new = p_cut, q_t
        st_new.gamma_p = st_n.gamma_p + dgam_t
        sens = np.array([[0.0, 0.0, 0.0, 0.0], sq], dtype=float)
        regime = "tension"
        solved = True
        detached = mode_t == 2
    elif p_tr <= p_cut:
        okt, q_t, gp_t, pp_t, sens_t, det_t = mean_corner(0.0)
        if okt:
            p_new, q_new, st_new.gamma_p, st_new.p_p = p_cut, q_t, gp_t, pp_t
            sens, regime, solved, detached = sens_t, "tension", True, det_t

    # 2. Evaluate trial yield functions at (p_tr, q_tr, x_tr):
    # WP-310 (G13): at phi = 0 the failure function is Theta q - qf0 and there is no cap (f_cap < 0).
    q_tilde_tr = Theta * q_tr
    p_hat_tr = p_tr + p.a_apex
    f_fail_tr = (q_tilde_tr - p.qf0) if p.phi0 else (q_tilde_tr - p.M_c * p_hat_tr)
    if f_fail_tr < 0.0:
        Phi_s_tr, _, _ = _phi_shear(p, p_tr, q_tr, k3_tr, Th_sig_tr)
        f_shear_tr = Phi_s_tr - st_n.gamma_p
    else:
        f_shear_tr = 1.0

    pp_hat_n = st_n.p_p + p.a_apex
    if p.phi0:
        f_cap_tr = -1.0
    else:
        f_cap_tr = (q_tr * q_tr) / (p.alpha_cap ** 2) + p_hat_tr * p_hat_tr - pp_hat_n * pp_hat_n

    # Nil-step shortcut, mirrors the kernel: off in the strength-reduction mode (WP-282 G06,
    # p.zero_step_return), where a committed stress outside the reduced surfaces is returned at deps = 0.
    if (not solved) and ((float(np.dot(deps, deps)) <= 1.0e-30 and not p.zero_step_return) or (
        f_shear_tr <= 1.0e-12 and f_fail_tr <= 1.0e-12 and f_cap_tr <= 1.0e-10
    )):
        # WP-310 (G05): in Rankine mode the elastic exit also needs sigma_3 >= -sigma_t; a trial inside the cone
        # and cap but below the plane goes straight to the Rankine corner (solved only skips the cone regimes).
        if not (rk and p_tr - k3_tr * q_tr < s3c - rankine_tol(s3c, q_tr)):
            st_new.sig = sig_tr
            return st_new, C_e_alg, "elastic"
        rk_pending = True
        solved = True

    # WP-310 (G13): phi = 0, a plastic trial above the cut: p = p_tr, q from _solve_phi0_q, regime shear (mode 1) or
    # failure (mode 2); mode 0 cannot occur here (the elastic exit above took it).
    if (not solved) and p.phi0:
        q_s, dgam_s, sq, mode_s = _solve_phi0_q(p, q_tr, x_tr, Ge, st_n.gamma_p)
        p_new, q_new = p_tr, q_s
        st_new.gamma_p = st_n.gamma_p + dgam_s
        sens = np.array([[1.0, 0.0, 0.0, 0.0], sq], dtype=float)
        regime = "failure" if mode_s == 2 else ("shear" if mode_s == 1 else "elastic")
        solved = True

    # 3. Koiter Active-Set Selection & Return Map in (p, q):

    # Try single-surface Shear (Regime 1) or Failure (Regime 2) first if shear is violated:
    # Note: e_max dilatancy cutoff is gated on st_n.void_ratio for C^1 Newton-Raphson smoothness.
    # WP-1264: a failure return outside the shear surface, used only when no other active set closes.
    last2 = None
    if (not solved) and (f_shear_tr > 1.0e-12 or f_fail_tr > 1.0e-12):
        ok1, p1, q1, dgam1, sens1 = _solve_regime1_shear(
            p, p_tr, q_tr, x_tr, Ke, Ge, st_n.gamma_p, st_n.void_ratio
        )
        if ok1:
            fc1 = (q1 ** 2) / (p.alpha_cap ** 2) + (p1 + p.a_apex) ** 2 - pp_hat_n ** 2
            if fc1 <= 1.0e-8:
                p_new, q_new, st_new.gamma_p, sens = p1, q1, st_n.gamma_p + dgam1, sens1
                regime = "shear"
                solved = True
        if not solved:
            ok2, p2, q2, dgam2, sens2 = _solve_regime2_failure(
                p, p_tr, q_tr, x_tr, Ke, Ge, st_n.void_ratio
            )
            if ok2:
                fc2 = (q2 ** 2) / (p.alpha_cap ** 2) + (p2 + p.a_apex) ** 2 - pp_hat_n ** 2
                # WP-1264: a failure return is admissible only inside the shear surface too.
                Phi2 = _phi_shear(p, p2, q2, k3_tr, Th_sig_tr)[0]
                shear_ok = Phi2 <= st_n.gamma_p + dgam2 + SHEAR_ADM_TOL
                if fc2 <= 1.0e-8 and shear_ok:
                    p_new, q_new, st_new.gamma_p, sens = p2, q2, st_n.gamma_p + dgam2, sens2
                    regime = "failure"
                    solved = True
                elif fc2 <= 1.0e-8:
                    last2 = (p2, q2, dgam2, sens2)

    # Try single-surface Cap (Regime 3) if not yet solved and cap is violated:
    if (not solved) and f_cap_tr > 1.0e-10:
        ok3, p3, q3, pp3, _, sens3 = _solve_regime3_cap(
            p, p_tr, q_tr, x_tr, Ke, Ge, st_n.p_p
        )
        if ok3:
            q_tilde3 = Theta * q3
            ff3 = q_tilde3 - p.M_c * (p3 + p.a_apex)
            fs3 = (_phi_shear(p, p3, q3, k3_tr, Th_sig_tr)[0] - st_n.gamma_p) if ff3 < 0.0 else 1.0
            if fs3 <= 1.0e-13 and ff3 <= 1.0e-13:
                p_new, q_new, st_new.p_p, sens = p3, q3, pp3, sens3
                regime = "cap"
                solved = True

    # Otherwise, solve Regime 4 (Simultaneous Shear + Cap Corner):
    if not solved:
        ok4, p4, q4, dgam4, pp4, sens4 = _solve_regime4_corner(
            p, p_tr, q_tr, x_tr, Ke, Ge, st_n.gamma_p, st_n.p_p, st_n.void_ratio, failure_mode=False
        )
        if ok4:
            p_new, q_new, st_new.gamma_p, st_new.p_p, sens = (
                p4,
                q4,
                st_n.gamma_p + dgam4,
                pp4,
                sens4,
            )
            regime = "shear_cap"
            solved = True
        else:
            ok4f, p4f, q4f, dgam4f, pp4f, sens4f = _solve_regime4_corner(
                p, p_tr, q_tr, x_tr, Ke, Ge, st_n.gamma_p, st_n.p_p, st_n.void_ratio, failure_mode=True
            )
            if ok4f:
                p_new, q_new, st_new.gamma_p, st_new.p_p, sens = (
                    p4f,
                    q4f,
                    st_n.gamma_p + dgam4f,
                    pp4f,
                    sens4f,
                )
                regime = "failure_cap"
                solved = True

    # WP-1368: p >= p_cut in every regime. A cone return below the cut, or a failed one, goes to the mean corner from
    # st_n; lam_tol only covers round-off at lambda_t = 0, where the two returns are the same point.
    if not rk and not p.phi0 and cap_hardens and regime != "tension" and (not solved or p_new < p_cut):
        okt, q_t, gp_t, pp_t, sens_t, det_t = mean_corner(1.0e-14 * max(p.p_ref, abs(p_tr), q_tr) / Ke)
        if okt:
            p_new, q_new, st_new.gamma_p, st_new.p_p = p_cut, q_t, gp_t, pp_t
            sens, regime, solved, detached = sens_t, "tension", True, det_t
        elif solved and p_new < p_cut - 1.0e-12 * p.p_ref:
            return st_new, C_e_alg, "refused"

    # WP-1264: the last resort, when a state has no admissible return (c = 0 or nearly so: next to the floored apex, or
    # a step that unloads the point down to the cut). As in the kernel it comes after the hand-over to the mean cut, and
    # it may not lie below the cut (p >= p_cut since WP-1368).
    if not solved and last2 is not None and (rk or p.phi0 or not cap_hardens or last2[0] >= p_cut - 1.0e-12 * p.p_ref):
        p_new, q_new, sens = last2[0], last2[1], last2[3]
        st_new.gamma_p = st_n.gamma_p + last2[2]
        regime = "failure"
        solved = True

    # WP-310 (G05): the Rankine plane sigma_3 = p - k3 q >= s3c (cone first: the cone / cap return is kept when it
    # satisfies the plane; otherwise _solve_rankine_corner from st_n, regime "tension"; refused if no mode closes).
    if rk:
        cone_ok = (solved and not rk_pending and regime != "tension"
                   and p_new - k3_tr * q_new >= s3c - rankine_tol(s3c, q_new))
        if cone_ok and rankine_mode is not None:
            rankine_mode.append(-1)
        if not cone_ok:
            okr, mode_r, p_r, q_r, dg_r, pp_r, sens_r = _solve_rankine_corner(
                p, s3c, p_tr, q_tr, x_tr, Ke, Ge, st_n.gamma_p, st_n.p_p, st_n.void_ratio
            )
            if not okr:
                return st_new, C_e_alg, "refused"
            p_new, q_new = p_r, q_r
            st_new.gamma_p = st_n.gamma_p + dg_r
            st_new.p_p = pp_r
            sens = sens_r
            regime = "tension"
            solved = True
            detached = mode_r in (RK_APEX, RK_TF, RK_TFC)
            if rankine_mode is not None:
                rankine_mode.append(mode_r)

    if not solved:
        return st_new, C_e_alg, "refused"

    # 4. Reconstruct 3D stress tensor & 6x6 Consistent Algorithmic Tangent:
    s_tr = sig_tr - p_tr * _I6_M
    if q_tr > 1.0e-12:
        scale_q = q_new / q_tr
        st_new.sig = p_new * _I6_M + scale_q * s_tr
        st_new.eps_p = _plastic_strain_accumulate(Ke, Ge, sig_tr, st_new.sig, st_n.eps_p)  # WP-310 (G17)

        dp_tr_dsig = _I6_M / 3.0
        grad_p = (
            sens[0, 0] * dp_tr_dsig
            + sens[0, 1] * dq_dsig_tr
            + sens[0, 2] * dx_dsig_tr
        )
        grad_q = (
            sens[1, 0] * dp_tr_dsig
            + sens[1, 1] * dq_dsig_tr
            + sens[1, 2] * dx_dsig_tr
        )
        I_dev_stress = np.eye(6, dtype=float) - np.outer(_I6_M, _I6_M) / 3.0
        n_s = s_tr / q_tr
        dsig_dsig_tr = (
            np.outer(_I6_M, grad_p)
            + np.outer(n_s, grad_q)
            + scale_q * (I_dev_stress - np.outer(n_s, dq_dsig_tr))
        )
        C_alg = (
            dsig_dsig_tr @ C_e_alg
            + sens[0, 3] * np.outer(_I6_M, dGe_deps)
            + sens[1, 3] * np.outer(n_s, dGe_deps)
        )
    else:
        # Isotropic trial state: radial scale -> dq/dq_tr = sens[1, 1] (keeps shear stiffness).
        scale_q = max(0.0, min(1.0, float(sens[1, 1])))
        st_new.sig = p_new * _I6_M + scale_q * s_tr
        st_new.eps_p = _plastic_strain_accumulate(Ke, Ge, sig_tr, st_new.sig, st_n.eps_p)  # WP-310 (G17)
        # WP-285 (G15, issue 1201), tangent only: at a gamma_p-virgin state (committed gamma_p
        # <= 1e-12) any q > 0 activates shear (Phi_s(p, q, 0) = q-proportional), so the one-sided
        # limit q_tr -> 0+ is the shear+cap return at s_psim = 0: 1/r_sc = 1/r_cap + A,
        # A = 3 Ge c_hyp0 Theta_sig / (s c_gam), c_hyp0 = max(0, 2/Ei - 2/Eur), c_gam = 3 k1,
        # s at (p_new, q = 0), Theta_sig and k1 at the trial Lode angle (x = +1 at q = 0).
        scale_t = scale_q
        if regime == "cap" and st_n.gamma_p <= 1.0e-12:
            s_v, _, _ = _stiffness_scale_and_derivs(p, p_new, 0.0)
            k1_v, dk1_v = k1_and_deriv(p, x_tr)
            c_gam, _, _ = gamma_factor(k1_v, dk1_v, 0.0)
            c_hyp0 = max(0.0, 2.0 / p.Ei_ref - 2.0 / p.Eur_ref)
            a_sh = 3.0 * Ge * c_hyp0 * Th_sig_tr / (s_v * c_gam)
            r_cap = float(sens[1, 1])
            scale_t = max(0.0, min(1.0, r_cap / (1.0 + a_sh * r_cap)))
        elif p.phi0 and regime == "tension" and st_n.gamma_p <= 1.0e-12:
            # WP-310 (G13, owner decision Q1(a) 2026-12-12), mirror of the kernel's phi = 0 arm, tangent only: the
            # one-sided limit along TXC of the phi = 0 tension block at a gamma_p-virgin state, dq/dq_tr = 1/(1 + A),
            # A = 3 Ge c_hyp0 Theta_sig / c_gam (s = 1), whatever mode _solve_phi0_q took (this mirror zeroes q below
            # 1e-12, mode 0; the kernel's q_tr ~ 1e-15 gave mode 1).
            k1_v, dk1_v = k1_and_deriv(p, x_tr)
            c_gam, _, _ = gamma_factor(k1_v, dk1_v, 0.0)
            c_hyp0 = max(0.0, 2.0 / p.Ei_ref - 2.0 / p.Eur_ref)
            a_sh = 3.0 * Ge * c_hyp0 * Th_sig_tr / c_gam
            scale_t = 1.0 / (1.0 + a_sh)
        dp_tr_dsig = _I6_M / 3.0
        grad_p = sens[0, 0] * dp_tr_dsig
        I_dev_stress = np.eye(6, dtype=float) - np.outer(_I6_M, _I6_M) / 3.0
        dsig_dsig_tr = np.outer(_I6_M, grad_p) + scale_t * I_dev_stress
        C_alg = dsig_dsig_tr @ C_e_alg + sens[0, 3] * np.outer(_I6_M, dGe_deps)

    if detached and tension_floor:   # WP-285 G07 floor (kernel: after both reconstruction branches)
        C_alg = C_alg + 1.0e-3 * C_e_alg

    return st_new, C_alg, regime


# --------------------------------------------------------------------------- #
#  WP-310 (G17): read-only state measures (LadrunoHS responses 23-25),        #
#  mirrors of mobilisation_measures / cap_state_measures / current_moduli     #
#  (principal stresses from numpy eigvalsh: ~1e-16 from the kernel's Jacobi)   #
# --------------------------------------------------------------------------- #
def mobilisation_measures(p: HSParams, sig: np.ndarray, void_ratio: float) -> np.ndarray:
    """[q / q_f, tau_rel, phi_m (deg), psi_m (deg)] of a stress (compression positive). WP-310 (G13): at phi = 0
    [Theta_sig q / qf0, (s_1 - s_3) / (2c), 0, 0]."""
    if p.phi0:
        _, q, x, _, _, _ = invariants_and_lode_grad(p, sig)
        _, _, _, _, Ths, _ = lode_factors_and_derivs(p, x)
        ev = np.linalg.eigvalsh(stress_voigt_to_tensor(sig))
        return np.array([(Ths * q) / p.qf0, (ev[2] - ev[0]) / (2.0 * p.c), 0.0, 0.0], dtype=float)
    if not (p.M_c > 0.0) or not (p.sin_phi > 0.0):
        return np.full(4, np.nan)
    pm, q, x, Th, _, _ = invariants_and_lode_grad(p, sig)
    _, _, k3, _, Ths, _ = lode_factors_and_derivs(p, x)
    out = np.zeros(4, dtype=float)
    out[0] = (Th * q) / (p.M_c * max(p.p_min, pm + p.a_apex))
    ev = np.linalg.eigvalsh(stress_voigt_to_tensor(sig))
    out[1] = (ev[2] - ev[0]) / (p.sin_phi * max(ev[2] + ev[0] + 2.0 * p.a_apex, 2.0 * p.p_min))
    out[2] = math.asin(min(1.0, out[1] * p.sin_phi)) * (180.0 / math.pi)
    sp, _, _ = _rowe_dilatancy(p, pm, q, void_ratio, k3, Ths)
    out[3] = math.asin(max(-1.0, min(1.0, sp))) * (180.0 / math.pi)
    return out


def cap_state_measures(p: HSParams, sig: np.ndarray, p_p: float) -> np.ndarray:
    """[p_eq, p_p, OCR_iso]: p_eq as initialize_state_from_stress, OCR_iso = p_p / max(p_eq, p_min). WP-310 (G13):
    [0, 0, 0] at phi = 0 (no cap)."""
    if p.phi0:
        return np.zeros(3, dtype=float)
    if not (p.alpha_cap > 0.0):
        return np.full(3, np.nan)
    pm, q, _, _, _, _ = invariants_and_lode_grad(p, sig)
    p_hat = max(p.p_min, pm + p.a_apex)
    p_eq = math.sqrt(p_hat * p_hat + (q / p.alpha_cap) * (q / p.alpha_cap)) - p.a_apex
    return np.array([p_eq, p_p, p_p / max(p_eq, p.p_min)], dtype=float)


def current_moduli(p: HSParams, sig_n: np.ndarray, st: HSState) -> np.ndarray:
    """[Eur, Gur, G0, G_sec, G_tan] at the committed stress sig_n (return_map_3d's s_n) and st's history."""
    if float(np.dot(sig_n, sig_n)) <= 1.0e-24:
        s, _, _ = _stiffness_scale_and_derivs(p, 0.0, 0.0)
    else:
        pn, qn, xn, _, _, _ = invariants_and_lode_grad(p, sig_n)
        _, _, k3n, _, _, _ = lode_factors_and_derivs(p, xn)
        s, _, _ = _stiffness_scale_and_derivs(p, pn, qn, k3n)
    Gur = p.Gur_ref * s
    if (not p.use_small_strain) or p.G0_ref <= p.Gur_ref:
        return np.array([p.Eur_ref * s, Gur, Gur, Gur, Gur], dtype=float)
    G0 = p.G0_ref * s
    gam = math.sqrt(max(0.0, 2.0 * float(np.sum(st.H_hist * st.H_hist))))
    m_fac = 1.0 if st.is_virgin else 2.0
    c_h = 0.385 / (m_fac * max(1.0e-12, p.gamma07_k))
    phi_val, gt = _phi_hssmall_integral(G0, Gur, c_h, gam)
    gsec = max(Gur, min(G0, phi_val / gam)) if gam > 1.0e-15 else G0
    return np.array([p.Eur_ref * s, Gur, G0, gsec, gt], dtype=float)
