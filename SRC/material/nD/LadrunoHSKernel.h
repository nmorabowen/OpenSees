/* ****************************************************************** **
**    OpenSees - Open System for Earthquake Engineering Simulation    **
**          Pacific Earthquake Engineering Research Center            **
** ****************************************************************** */

// LADRUNO-HEADER-START
// ==========================================================================
//
//   ▄█          ▄████████ ████████▄     ▄████████ ███    █▄  ███▄▄▄▄    ▄██████▄
//  ███         ███    ███ ███   ▀███   ███    ███ ███    ███ ███▀▀▀██▄ ███    ███
//  ███         ███    ███ ███    ███   ███    ███ ███    ███ ███   ███ ███    ███
//  ███         ███    ███ ███    ███  ▄███▄▄▄▄██▀ ███    ███ ███   ███ ███    ███
//  ███       ▀███████████ ███    ███ ▀▀███▀▀▀▀▀   ███    ███ ███   ███ ███    ███
//  ███         ███    ███ ███    ███ ▀███████████ ███    ███ ███   ███ ███    ███
//  ███▌    ▄   ███    ███ ███   ▄███   ███    ███ ███    ███ ███   ███ ███    ███
//  █████▄▄██   ███    █▀  ████████▀    ███    ███ ████████▀   ▀█   █▀   ▀██████▀
//  ▀                                   ███    ███
//
//  Ladruno — a research fork of OpenSees
//  Created by:  Nicolas Mora Bowen  ·  Patricio Palacios  ·  José Abell  ·  Guppi
//
// Header auto-stamped by Ladruno_scripts/stamp_headers.py (art: banner_ASCII.txt).
// Do not hand-edit between the markers; edit the script/art and re-run instead.
// ==========================================================================
// LADRUNO-HEADER-END

// Ladruno: LadrunoHSKernel.h -- OpenSees-free C++17 constitutive kernel for the
// Hardening Soil (HS, Schanz, Vermeer & Bonnier 1999) and Hardening Soil with
// Small-Strain Stiffness (HSsmall, Benz 2007) models with selectable Lode-angle
// cross-section (-lodeShape mc vs -lodeShape mn, Panteghini & Lagioia 2014).
//
// Sign convention inside the kernel (`return_map_3d_comp`):
//   Compression-positive soil mechanics:
//     p = (sig11 + sig22 + sig33) / 3 > 0 in compression,
//     eps_v = eps11 + eps22 + eps33 > 0 in compression.
//   Voigt ordering (order 6):
//     sig = [sig11, sig22, sig33, tau12, tau23, tau31]
//     eps = [eps11, eps22, eps33, gam12, gam23, gam31]  (engineering shear)
//   OpenSees continuum wrapper (`return_map_3d_opensees`) flips stress & strain
//   signs on entry/exit (`sig_ops = -sig_comp`, `eps_ops = -eps_comp`), while
//   the 6x6 tangent `d(sig_ops)/d(eps_ops) == d(sig_comp)/d(eps_comp)` is
//   invariant under simultaneous sign flip.
//
// See Ladruno_implementation/210_ladruno_hs_plan.md.
// Written: N. Mora-Bowen (Ladruno), 2026.

#ifndef LadrunoHSKernel_h
#define LadrunoHSKernel_h

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

#include "LadrunoDual.h"

namespace LadrunoHSKernel {

static constexpr double kPi = 3.141592653589793238462643383279502884;

// ---------------------------------------------------------------------------
//  Scalar-generic helpers (WP-268). The regime residuals and the functions they
//  call are templated on the scalar T (double or ladruno_dual::Dual<N>). The
//  double instantiation must be bit-identical to the pre-WP-268 code, so:
//    * hs_max / hs_min reproduce std::max / std::min EXACTLY (std::max(a, b) is
//      (a < b) ? b : a, std::min(a, b) is (b < a) ? b : a) and, for a Dual, pick
//      the active branch by value;
//    * math calls are unqualified (pow, exp, fabs): ::pow for double (the same
//      function std::pow(double, double) calls), ladruno_dual::pow by ADL;
//    * inputs are taken in a non-deduced context (hs_nd<T>::type), so T comes from
//      the output references and double arguments convert to T.
// ---------------------------------------------------------------------------
template <class T> struct hs_nd { typedef T type; };

inline double hs_max(double a, double b) { return std::max(a, b); }
inline double hs_min(double a, double b) { return std::min(a, b); }
template <class T> inline T hs_max(const T& a, const T& b) { return (a < b) ? b : a; }
template <class T> inline T hs_max(double a, const T& b) { return (a < b) ? b : T(a); }
template <class T> inline T hs_max(const T& a, double b) { return (a < b) ? T(b) : a; }
template <class T> inline T hs_min(const T& a, const T& b) { return (b < a) ? b : a; }
template <class T> inline T hs_min(double a, const T& b) { return (b < a) ? b : T(a); }
template <class T> inline T hs_min(const T& a, double b) { return (b < a) ? T(b) : a; }

enum LodeShape : int {
  LODE_MC = 0,  // Mohr-Coulomb (Schanz et al. 1999 / PLAXIS HS / FLAC PH)
  LODE_MN = 1   // Matsuoka-Nakai (Panteghini & Lagioia 2014 / numgeo)
};

enum StiffStress : int {
  STIFF_SIGMA3 = 0,  // minor principal stress sigma'_3 (PLAXIS HS default)
  STIFF_MEAN_P = 1   // mean effective stress p' (GHS / isotropic variant)
};

enum CornerSens : int {
  CORNER_SENS_FD   = 0,  // central difference of eval_regime4_residuals (shipped default)
  CORNER_SENS_DUAL = 1   // Dual<6> IFT pass on the converged residual (WP-268)
};

// Overconsolidated initial state (WP-282 G03, `-ocrPath k0nc|radial|auto`). The kernel function
// initialize_state_with_history() takes K0NC, RADIAL or AUTO_ISO; OCR_PATH_AUTO_ISO is the parser's
// resolution of `auto` for an isotropic -sig0/-sig03: at the start it is the pre-WP-282 arithmetic
// (the memory-free primitive with OCR and POP, review finding 3), at the stage 0 -> 1 flip K0NC
// (ocr_path_for_route). `auto` on any other deck resolves to K0NC.
enum OcrPath : int {
  OCR_PATH_K0NC     = 0,  // PLAXIS (MMM 2015 Eqs 2.41-2.46): sigma_p on the K0nc line
  OCR_PATH_RADIAL   = 1,  // FLAC3D-like: p_p = lam p_eq(current), no shear memory
  OCR_PATH_AUTO_ISO = 2   // isotropic -sig0/-sig03 start: max(OCR p_eq, p_eq + POP); k0nc at the flip
};

// Ladruno WP-310 (G10): the strain measure gamma_07 is given in (`-smallStrainMeasure norm|plaxis`). On a
// proportional path the kernel's shear strain is gamma = sqrt(2 e:e) (e the deviatoric strain since the last
// reversal) and PLAXIS HSsmall's is gamma_s = 3/2 eps_q = sqrt(3/2 e:e) (eps_a - eps_lat in a triaxial test).
// Since WP-323 the kernel projects the strain history on the axes of the strain increment, as Benz's listing does
// (2007, App. A): 2 against sqrt(3) times the same root (hssmall_axis_gamma). So gamma = (2/sqrt3) gamma_s on
// turning paths too, if PLAXIS follows that listing; whether it keeps the off-diagonal terms of its Eq. 7-4 is not
// published. A PLAXIS gamma_07 is the kernel's gamma_07 * 2/sqrt3 (HSParams::gamma07_k). Before WP-323 the kernel
// took the norm of the whole history and the factor held on proportional paths only. Only gamma_07 is rescaled:
// G0, the cut-off and the Masing doubling are the kernel's.
enum SmallStrainMeasure : int {
  SS_MEASURE_NORM   = 0,  // gamma_07 in the kernel's gamma = sqrt(2 e:e) (default; the pre-G10 arithmetic)
  SS_MEASURE_PLAXIS = 1   // gamma_07 in PLAXIS's gamma_s = sqrt(3/2 e:e); every read is gamma_07 * 2/sqrt3
};

// Ladruno WP-310 (G11): contractant shear dilatancy (`-contractancy off|psi|liDafalias`). OFF is the shipped rule
// (never contractant, psi in [0, phi]); PSI is PLAXIS HS Eq. 6.12's psi <= 0 branch (psi in [-89, phi]; for psi < 0,
// sin psi_m = sin psi above the 3/4 sin phi threshold, ramped in like the dilatant rule); LD is the simplified
// Li & Dafalias (2000) contractancy of HSsmall below phi_cv, psi >= 0: Benz (2007), Eqs 7.39 and 7.40, with the lower
// limit of PLAXIS 2026.1, Eq. 7-23 (WP-324, see ld_core). A parse-time constant (slot-30 bits 10-11 of the wire);
// every read is behind `contractancy != CONTRACTANCY_OFF`, so OFF adds no floating-point operation and the default is
// bit for bit the pre-G11 kernel.
enum Contractancy : int {
  CONTRACTANCY_OFF = 0,
  CONTRACTANCY_PSI = 1,
  CONTRACTANCY_LD  = 2
};

// Ladruno WP-310 (G05): the tension cutoff (`-tension mean|rankine`). MEAN is the shipped cut on the mean stress,
// p >= p_cut = max(p_min - a, -sigma_t). RANKINE is the principal-stress cutoff sigma_3 >= -sigma_t at the kernel's
// Lode factor (sigma_3 = p - k3(x) q, the minor principal stress of the cone and the stiffness law), with a
// Lode-frozen radial flow (solve_rankine_corner); it is active only while -sigma_t > p_min - a (rankine_active),
// otherwise it is the mean mode bit for bit (every c = 0 deck). A parse-time constant (slot-30 bit 12 of the wire);
// every Rankine statement is behind rankine_active(), so MEAN is bit for bit the pre-G05 kernel.
enum TensionMode : int {
  TENSION_MEAN    = 0,
  TENSION_RANKINE = 1
};

enum ActiveRegime : int {
  REGIME_REFUSED     = -1,
  REGIME_ELASTIC     = 0,
  REGIME_SHEAR       = 1,
  REGIME_FAILURE     = 2,
  REGIME_CAP         = 3,
  REGIME_SHEAR_CAP   = 4,
  REGIME_FAILURE_CAP = 5,
  REGIME_TENSION     = 6
};

struct HSParams {
  // Primary user parameters:
  double E50_ref  = 30000.0;
  double Eoed_ref = 30000.0;
  double Eur_ref  = 90000.0;
  double m        = 0.50;
  double c        = 0.0;
  double phi_deg  = 35.0;
  double psi_deg  = 5.0;
  double nu_ur    = 0.20;
  double p_ref    = 100.0;
  double Rf       = 0.90;
  double K0nc     = -1.0;     // <= 0 -> auto Jaky (1 - sin(phi))
  // Ladruno WP-282 G06: the user's -K0nc (> 0), or <= 0 = auto Jaky that follows phi; read only
  // by the material's update path (it resets K0nc to this before finalize), never by finalize().
  double user_K0nc = -1.0;
  double sigma_t  = 0.0;
  // Ladruno WP-310 (G05): the tension cutoff mode (TensionMode). A parse-time constant: sigma_t (setParameter
  // sigmat) moves the mean cut or the Rankine plane, never the mode.
  int    tension_mode = TENSION_MEAN;
  double OCR      = 1.0;
  double pop      = 0.0;
  // WP-282 (G03): how OCR/POP build the initial p_p and gamma_p (OcrPath). A parse-time
  // constant: no setParameter id changes it.
  int    ocr_path = OCR_PATH_K0NC;
  // WP-282 review (finding 1): `-vertical 2|3`, the vertical axis as a kernel stress index (1 y,
  // 2 z; 0 = not given, sigma_v = sigma_1). A parse-time constant read only by the material,
  // which hands sigma_v = sig[vertical_axis] to initialize_state_with_history (the K0nc branch);
  // no kernel function reads it.
  int    vertical_axis = 0;
  // The OC threshold of every initial-state route (applyStageTransition's test before G03).
  bool overconsolidated() const { return OCR > 1.0 + 1.0e-12 || pop > 1.0e-12; }
  double e0       = 0.50;
  double emax     = -1.0;     // <= 0 -> dilatancy cutoff disabled

  // Optional Benz (2007) HSsmall parameters:
  bool   use_small_strain = false;
  double G0_ref           = 0.0;
  double gamma_07         = 1.0e-4;
  // Ladruno WP-310 (G10): the measure gamma_07 is given in (SmallStrainMeasure). A parse-time constant
  // (slot-30 bit 9 of the wire): a runtime `gamma07` update is read in it too. Every kernel read of
  // gamma_07 goes through gamma07_k(); under NORM that returns gamma_07 itself, no arithmetic, so the
  // default is bit for bit the pre-G10 kernel.
  int    ss_measure       = SS_MEASURE_NORM;
  // The double nearest 2/sqrt(3) (error 6.7e-17; 2.0 / std::sqrt(3.0) rounds one ulp above it).
  static constexpr double kTwoOverSqrt3 = 1.1547005383792515;
  double gamma07_k() const {
    return (ss_measure == SS_MEASURE_PLAXIS) ? gamma_07 * kTwoOverSqrt3 : gamma_07;
  }

  // Ladruno WP-310 (G11): the shear-dilatancy mode (Contractancy). The corner admissibility bound kappa:
  // contractancy_admissible refuses a set whose shear+cap corner flow factor D = 1 + c_gam k_cap sin psi_m (or
  // the failure-line factor of regime 2) falls below it anywhere on its grid; the regime-2 and corner solvers
  // refuse a step below kappa / 2 at runtime (fail closed).
  int    contractancy = CONTRACTANCY_OFF;
  static constexpr double kContractKappa = 0.25;
  // Ladruno WP-1264: slack of the shear test on a failure return. A plastic shear strain (gamma_p is 0 in a virgin
  // state, so a relative slack has no meaning there); its effect on the stress is at most about 1.5 G x 1e-9.
  static constexpr double kShearAdmTol = 1.0e-9;

  // Formulation switches:
  int    lode_shape   = LODE_MC;
  int    stiff_stress = STIFF_SIGMA3;
  // Corner-regime (4/5) sensitivity matrix (WP-268): CORNER_SENS_FD = the shipped
  // central difference of eval_regime4_residuals (h = 1e-8); CORNER_SENS_DUAL = one
  // Dual<6> pass on the converged residual (implicit-function theorem, exact). Only the
  // tangent changes; the stress path is the same either way.
  int    corner_sens  = 0;
  // WP-282 G06: strength-reduction mode only. A zero strain increment still returns a committed
  // stress that violates the (reduced) surfaces. false = the shipped nil-step shortcut.
  bool   zero_step_return = false;
  // Ladruno WP-285 (G14): -substep <tol>, tol = 10^-substep_exp. 0 = off (the default map, one
  // return_map_3d_comp per call); k in 1..12 = modified-Euler substepping of the stiffness scale s
  // with local error control (return_map_3d_comp_substep). A parse-time constant (slot-30 bits 5-8
  // of the wire); nothing is derived from it.
  int    substep_exp = 0;

  // Cap parameters (<= 0 -> closed-form auto-calibration from Eoed_ref & K0nc):
  double alpha_cap      = -1.0;
  double beta_cap       = -1.0;
  double user_alpha_cap = -1.0;
  double user_beta_cap  = -1.0;
  double p_min_ratio    = 1.0e-3;

  // Derived constants populated by finalize():
  double phi        = 0.0;
  double psi        = 0.0;
  double sin_phi    = 0.0;
  double cos_phi    = 1.0;
  double sin_psi    = 0.0;
  double sin_phicv  = 0.0;
  double a_apex     = 0.0;
  double p_hat_ref  = 100.0;
  double p_min      = 0.1;
  double M_c        = 1.0;
  double delta_lode = 1.0;
  double gamma_mn   = 0.0;
  double c0_mn      = 1.0;
  double gamma_mc   = 1.0 - 1.0e-7;
  double th_max_mc  = 0.0;
  double Ei_ref     = 60000.0;
  double Gur_ref    = 37500.0;
  double Kur_ref    = 50000.0;
  // Ladruno WP-310 (G11), WP-324: the -contractancy liDafalias constants, M_cv = 6 sin phi_cv / (3 - sin phi_cv),
  // s_ld = sin phi / (2 - sin phi) (the lower limit of sin phi_m in the rule, PLAXIS 2026.1 Eq. 7-23) and x_ld =
  // (3 - sin phi_cv) / (1 - sin phi_cv). Set by finalize (before the cap calibration, which evaluates the rule on the
  // K0nc line); read only under CONTRACTANCY_LD.
  double M_cv       = 0.0;
  double s_ld       = 0.0;
  double x_ld       = 3.0;
  // Ladruno WP-310 (G13): the phi = 0 branch (Undrained B / su), selected by the input phi_deg == 0 (c > 0, psi = 0;
  // finalize refuses the rest). qf0 = 2c, the failure q at Theta = 1: f = Theta(x) q - qf0 (mc Tresca with the
  // gamma_mc smoothing, mn von Mises); s = 1 (PLAXIS's c cos(phi) form of the stiffness law at phi = 0); q_a = qf0 / Rf;
  // psi_m = 0; no cap (alpha_cap = beta_cap = 0, p_p = 0); the mean tension cut p >= -sigma_t. Read by every phi0 arm;
  // false (and qf0 = 0) for every phi > 0 set, whose arithmetic is untouched.
  bool   phi0       = false;
  double qf0        = 0.0;

  // Cap auto-calibration diagnostics, rebuilt by every finalize() (not serialized:
  // derived from the parameters). Bit set => the closed form hit a guard and the
  // auto-calibrated cap does NOT reproduce (Eoed_ref, K0nc) exactly.
  enum CalibFlag : int {
    CALIB_ALPHA_CLAMPED = 1,  // alpha_cap clipped to [0.2, 5]
    CALIB_AV_FLOORED    = 2,  // volumetric cap plastic rate floored (Eoed_ref too stiff for Eur/E50)
    CALIB_AQ_FLOORED    = 4,  // deviatoric cap plastic rate floored
    CALIB_K0_AT_LIMIT   = 8   // K0nc path at/beyond the hyperbolic shear asymptote (K0nc too low)
  };
  int calib_flags = 0;

  // Mobilised friction ratio q/qa along the K0nc path (>= 0.99 means the K0nc state is
  // at the shear asymptote, i.e. K0nc is too low for phi and Rf):
  double r_k0_raw() const {
    double kf = 2.0 * sin_phi / (1.0 - sin_phi);
    return Rf * (1.0 - K0nc) / (K0nc * kf);
  }

  // Mobilised dilatancy, PLAXIS HS flow rule (Material Models Manual, HS "flow rule"):
  //   sin(phi_m) <  3/4 sin(phi)            -> psi_m = 0
  //   sin(phi_m) >= 3/4 sin(phi), psi > 0   -> sin(psi_m) = max(Rowe, 0)
  //   psi = 0                               -> psi_m = 0
  // By default (contractancy OFF) Rowe's contractant branch (sin psi_m < 0) is NOT used: plastic
  // compaction is the cap's job, and a contractant shear flow makes the two-surface corner
  // (regime 4) flow factor 1 + c_gam k_cap s_psim approach 0 (kinematically degenerate).
  // Ladruno WP-310 (G11) makes contractancy an option: under PSI (psi < 0) contractant_psi, under
  // LD below phi_cv contractant_ld; HSParams::contractancy_admissible bounds the corner factor at
  // parse time and the solvers refuse a degenerate step. OFF is the rule below, unchanged.
  // Returns sin(psi_m); dRowe_out (if given) is d sin(psi_m) / d sin(phi_m) (0 where clipped).
  //
  // Made C0 (WP-210 round 4): PLAXIS jumps from 0 to Rowe(3/4 sin phi) at the threshold whenever
  // sin(phi_cv) < 3/4 sin(phi). With d(gamma^p) = c_gam(sin psi_m) d(eps_q^p) (gamma_factor) that
  // jump leaves the shear return without a root, and it stalls Newton for psi = phi. Rowe is
  // ramped in linearly over the first kPsiRampFrac * sin(phi) above the threshold; outside that
  // band this is the PLAXIS rule.
  static constexpr double kPsiRampFrac = 0.05;
  template <class T>
  T mobilised_sin_psi(const T& s_phim, T* dRowe_out = nullptr) const {
    if (contractancy != CONTRACTANCY_OFF) {   // Ladruno WP-310 (G11); OFF never enters
      if (contractancy == CONTRACTANCY_LD) {
        if (s_phim < sin_phicv) return contractant_ld(s_phim, dRowe_out);
      } else if (sin_psi < 0.0) {
        return contractant_psi(s_phim, dRowe_out);
      }
    }
    if (dRowe_out) *dRowe_out = T(0.0);
    double s_t = 0.75 * sin_phi;
    if (sin_psi <= 0.0 || s_phim < s_t) return T(0.0);
    T den  = 1.0 - s_phim * sin_phicv;
    T rowe = (s_phim - sin_phicv) / den;
    if (rowe <= 0.0) return T(0.0);
    T drowe = (1.0 - sin_phicv * sin_phicv) / (den * den);
    double delta = kPsiRampFrac * sin_phi;
    if (s_phim < s_t + delta) {
      T r = (s_phim - s_t) / delta;
      if (dRowe_out) *dRowe_out = drowe * r + rowe / delta;
      return rowe * r;
    }
    if (dRowe_out) *dRowe_out = drowe;
    return rowe;
  }

  // Ladruno WP-310 (G11), -contractancy psi with psi < 0 (PLAXIS HS Eq. 6.12, psi_m = psi for psi <= 0):
  // 0 below the 3/4 sin phi threshold, ramped in linearly over kPsiRampFrac sin phi (the dilatant rule's
  // C0 ramp), the constant sin psi above. Mirrored by tests/ladruno_hs_reference.py::_contractant_psi.
  template <class T>
  T contractant_psi(const T& s, T* d_out) const {
    double s_t = 0.75 * sin_phi;
    if (s < s_t) {
      if (d_out) *d_out = T(0.0);
      return T(0.0);
    }
    double delta = kPsiRampFrac * sin_phi;
    if (s < s_t + delta) {
      T r = (s - s_t) / delta;
      if (d_out) *d_out = T(sin_psi / delta);
      return sin_psi * r;
    }
    if (d_out) *d_out = T(0.0);
    return T(sin_psi);
  }

  // Ladruno WP-310 (G11), WP-324, -contractancy liDafalias below phi_cv: v(s) = min(0, max(Rowe_raw(s), LD(sh))) with
  // sh = max(s, s_ld), LD = 0.1 (M_d - M_cv X^(1/15)), M_d = 6 sh / (3 - sh), X = p_cs / p. This is Benz (2007), Box
  // 7.2, item 4 (Eqs 7.39 and 7.40; his sign is contraction positive), with the limit s_ld of PLAXIS 2026.1, Eq. 7-23.
  // X = (M_d / M_cv) (q_a / q) is p_cs / p of a drained TXC at constant sigma_3 to phi_cv; it reduces to
  // x_ld (1 - sh) / (3 - sh), which is 1 at phi_cv and > 1 below it. So LD < 0 for s_ld <= s < sin phi_cv and rises to
  // 0 at phi_cv (C0 with Rowe). Rf and K0nc are not in the rule.
  // Before WP-324 the rule was Eq. 7.18 of the PLAXIS 2015 manual with M taken at phi_cv: the inverse ratio, with Rf,
  // and eta held at its K0nc value. The 2015 equation, the 2026.1 equation (Eq. 7-19) and the 2026.1 figure
  // (Fig. 7-10) disagree with each other: guide 210_ladruno_hs_plan.md, "Contractant dilatancy".
  // The min(0, .) keeps the flow never dilatant below phi_cv; it acts only where s_ld > sin phi_cv (psi above about
  // 13 deg at phi 35). The max with Rowe is inert (where LD < 0, Rowe stays below it) and kept as a guard (owner
  // decision 2026-12-20). Called only for s >= s_r > 0.
  // Mirrored by tests/ladruno_hs_reference.py::_ld_core (same operation order).
  template <class T>
  T ld_core(const T& s, T* d_out) const {
    const bool held = (s < s_ld);
    T sh  = held ? T(s_ld) : s;
    T a   = 3.0 - sh;
    T b   = 1.0 - sh;
    T Tq  = pow(x_ld * b / a, 1.0 / 15.0);
    T LD  = 0.1 * (6.0 * sh / a - M_cv * Tq);
    T dLD = held ? T(0.0) : T(0.1 * (18.0 / (a * a) + M_cv * Tq * (2.0 / 15.0) / (a * b)));
    T den   = 1.0 - s * sin_phicv;
    T rowe  = (s - sin_phicv) / den;
    T drowe = (1.0 - sin_phicv * sin_phicv) / (den * den);
    T mv  = (rowe < LD) ? LD : rowe;
    T dmv = (rowe < LD) ? dLD : drowe;
    if (mv < 0.0) {
      if (d_out) *d_out = dmv;
      return mv;
    }
    if (d_out) *d_out = T(0.0);
    return T(0.0);
  }

  // Ladruno WP-310 (G11): ld_core above s_r = kPsiRampFrac sin phi; below it the onset ramp v(s_r) s / s_r
  // (sin psi_m(0) = 0, which the q = 0 solvers and the isotropic tangent need; the published rule keeps its plateau
  // value down to s = 0). Mirrored by tests/ladruno_hs_reference.py::_contractant_ld.
  template <class T>
  T contractant_ld(const T& s, T* d_out) const {
    double s_r = kPsiRampFrac * sin_phi;
    if (s < s_r) {
      double v_r = ld_core<double>(s_r, nullptr);
      if (d_out) *d_out = T(v_r / s_r);
      return v_r * (s / s_r);
    }
    return ld_core<T>(s, d_out);
  }

  // Ladruno WP-310 (G11): the corner admissibility check (defined after k1_and_deriv). Not in finalize:
  // finalize runs on every Gauss-point copy, at every recvSelf and every runtime update; the material
  // calls this once per parse, update, Msf and restore. D_min_out (if given) is the grid minimum.
  bool contractancy_admissible(double* D_min_out = nullptr) const;

  bool finalize() {
    calib_flags = 0;
    if (E50_ref <= 0.0 || Eoed_ref <= 0.0 || Eur_ref <= 0.0) return false;
    if (Eur_ref < E50_ref) return false;
    if (m < 0.0 || m > 1.0) return false;
    // Ladruno WP-310 (G13): phi = 0 is admitted (the phi0 branch below); written !(phi_deg >= 0) so NaN is refused
    // (it was accepted: NaN <= 0 is false). Edge-input behaviour change only; every phi > 0 set is as before.
    if (!(phi_deg >= 0.0) || phi_deg >= 89.0) return false;
    if (contractancy != CONTRACTANCY_OFF) {
      // Ladruno WP-310 (G11): PSI admits psi in [-89, phi]; LD keeps [0, phi]; any other mode is refused.
      if (contractancy != CONTRACTANCY_PSI && contractancy != CONTRACTANCY_LD) return false;
      double psi_lo = (contractancy == CONTRACTANCY_PSI) ? -89.0 : 0.0;
      if (!(psi_deg >= psi_lo) || psi_deg > phi_deg + 1.0e-12) return false;
    } else if (psi_deg < 0.0 || psi_deg > phi_deg + 1.0e-12) {
      return false;
    }
    if (nu_ur <= -0.99 || nu_ur >= 0.499) return false;
    if (p_ref <= 0.0 || Rf <= 0.0 || Rf >= 1.0) return false;
    // Ladruno WP-282 (G22): c < 0 puts the apex a = c cot(phi) on the compressive side; PLAXIS
    // asks c >= 0. Written !(c >= 0) so NaN is refused too.
    if (!(c >= 0.0)) return false;
    if (use_small_strain && (G0_ref <= 0.0 || gamma_07 <= 0.0)) return false;
    // Ladruno WP-310 (G10): a measure other than NORM / PLAXIS, or PLAXIS without the overlay.
    if (ss_measure != SS_MEASURE_NORM && ss_measure != SS_MEASURE_PLAXIS) return false;
    if (ss_measure == SS_MEASURE_PLAXIS && !use_small_strain) return false;
    if (substep_exp < 0 || substep_exp > 12) return false;   // Ladruno WP-285 (G14)
    if (tension_mode != TENSION_MEAN && tension_mode != TENSION_RANKINE) return false;   // Ladruno WP-310 (G05)
    // Ladruno WP-310 (G13): phi = 0 needs c > 0 (the only strength) and psi = 0; it has no cap, so a given
    // alphaCap / betaCap and an overconsolidation (OCR > 1, POP > 0) are refused, and the Rankine plane and the
    // contractant rules (liDafalias divides by sin phi) are refused too (owner decisions, critic recommendations).
    phi0 = (phi_deg == 0.0);
    if (phi0 && (!(c > 0.0) || psi_deg != 0.0 || tension_mode != TENSION_MEAN || contractancy != CONTRACTANCY_OFF ||
                 overconsolidated() || user_alpha_cap > 0.0 || user_beta_cap > 0.0)) {
      return false;
    }

    phi     = phi_deg * (kPi / 180.0);
    psi     = psi_deg * (kPi / 180.0);
    sin_phi = std::sin(phi);
    cos_phi = std::cos(phi);
    sin_psi = std::sin(psi);

    // Rowe (1962) critical-state friction ratio sin(phi_cv):
    double num_cv = sin_phi - sin_psi;
    double den_cv = 1.0 - sin_phi * sin_psi;
    sin_phicv = std::max(0.0, num_cv / std::max(1.0e-12, den_cv));

    // Apex shift a = c * cot(phi'):
    a_apex    = (sin_phi > 1.0e-12) ? (c * cos_phi / sin_phi) : 0.0;
    p_hat_ref = p_ref + a_apex;
    p_min     = std::max(1.0e-6, p_min_ratio * p_ref);

    if (K0nc <= 0.0) {
      K0nc = std::max(0.15, 1.0 - sin_phi);
    }

    // Triaxial compression slope M_c and extension ratio delta:
    M_c        = 6.0 * sin_phi / (3.0 - sin_phi);
    delta_lode = (3.0 + sin_phi) / (3.0 - sin_phi);

    // Panteghini & Lagioia (2014) Eq. (18) Matsuoka-Nakai constants:
    // m_MN = (9 - sin^2(phi)) / (1 - sin^2(phi)) => m_MN - 3 = 2*(3 + sin^2(phi)) / (1 - sin^2(phi)).
    double s2   = sin_phi * sin_phi;
    double d_mn = 3.0 + s2;
    gamma_mn    = (9.0 - s2) * sin_phi / (d_mn * std::sqrt(d_mn));
    gamma_mn    = std::max(0.0, std::min(1.0 - 1.0e-14, gamma_mn));
    c0_mn       = std::cos(std::acos(-gamma_mn) / 3.0);

    // Endpoint-exact C^inf Mohr-Coulomb smoothing constants:
    gamma_mc  = 1.0 - 1.0e-7;
    th_max_mc = std::asin(gamma_mc) / 3.0;

    // Elastic and hyperbolic reference moduli (Schanz, Vermeer & Bonnier 1999):
    Ei_ref  = 2.0 * E50_ref / (2.0 - Rf);
    if (Eur_ref < 1.001 * Ei_ref) return false;
    Gur_ref = Eur_ref / (2.0 * (1.0 + nu_ur));
    Kur_ref = Eur_ref / (3.0 * (1.0 - 2.0 * nu_ur));

    if (phi0) {
      // Ladruno WP-310 (G13): no cap to calibrate (alpha = beta = 0: every cap arm is skipped by phi0), no
      // liDafalias constants, K0nc kept (auto: max(0.15, 1 - 0) = 1, the stage-0 K0 only; the K0nc >= 1 refusal
      // below is the cap's and does not apply).
      qf0       = 2.0 * c;
      alpha_cap = 0.0;
      beta_cap  = 0.0;
      M_cv      = 0.0;
      s_ld      = 0.0;
      x_ld      = 3.0;
      return true;
    }
    qf0 = 0.0;

    if (K0nc >= 1.0) return false;  // eta_k0 = 0 in the calibration: the cap aspect ratio is undefined
    // Ladruno WP-310 (G11): the liDafalias constants, before the calibration (it evaluates the rule on the
    // K0nc line). Plain assignments: no other derived value reads them, so OFF is unchanged.
    M_cv = 6.0 * sin_phicv / (3.0 - sin_phicv);
    s_ld = sin_phi / (2.0 - sin_phi);
    x_ld = (3.0 - sin_phicv) / (1.0 - sin_phicv);
    if (r_k0_raw() >= 0.99) calib_flags |= CALIB_K0_AT_LIMIT;

    if (user_alpha_cap > 0.0) alpha_cap = user_alpha_cap;
    if (user_beta_cap > 0.0)  beta_cap  = user_beta_cap;
    if (alpha_cap <= 0.0 || beta_cap <= 0.0) {
      // Fail closed: the closed form needs a K0nc path strictly inside the shear cone.
      if (calib_flags & CALIB_K0_AT_LIMIT) return false;
      calibrate_cap_closed_form();
    }
    return true;
  }

  void calibrate_cap_closed_form() {
    // 1D virgin oedometer path: sig_1 + a = p_hat_ref, sig_3 + a = K0nc * p_hat_ref
    double eta_k0 = 3.0 * (1.0 - K0nc) / (1.0 + 2.0 * K0nc);
    double s_k0   = (stiff_stress == STIFF_SIGMA3)
                        ? std::pow(K0nc, m)
                        : std::pow((1.0 + 2.0 * K0nc) / 3.0, m);

    double r_k0 = std::min(0.99, r_k0_raw());

    // Mobilised dilatancy on the K0nc line (same PLAXIS rule as rowe_dilatancy()):
    double s_phim_k0 = (1.0 - K0nc) / (1.0 + K0nc);
    double s_psim_k0 = mobilised_sin_psi(s_phim_k0);

    // Elastic strain rates per unit d(sig_1):
    double deps_v_e_d1 = (1.0 + 2.0 * K0nc) / (3.0 * Kur_ref * s_k0);
    double deps_q_e_d1 = (1.0 - K0nc) / (3.0 * Gur_ref * s_k0);

    // Shear-cone plastic multiplier rate d(gamma^p) / d(sig_1) along proportional K0nc path:
    double c_hyp = 2.0 / (Ei_ref * (1.0 - r_k0)) - 2.0 / Eur_ref;
    double dgam_p_d1 = std::max(0.0, (1.0 - m) * c_hyp * (1.0 - K0nc) / s_k0);

    // PLAXIS gamma^p on the (TXC-like, k1 = 2/3) K0nc path: d(eps_q^p) = dgam (1 - sin psi_m / 3) / 2.
    double deps_q_ps_d1 = 0.5 * (1.0 - s_psim_k0 / 3.0) * dgam_p_d1;
    double deps_v_ps_d1 = -s_psim_k0 * dgam_p_d1;

    // Total 1D oedometric strain rate per unit d(sig_1) is 1 / Eoed_ref:
    double deps1_d1     = 1.0 / Eoed_ref;
    double deps_v_pc_d1 = deps1_d1 - deps_v_e_d1 - deps_v_ps_d1;
    double deps_q_pc_d1 = (2.0 / 3.0) * deps1_d1 - deps_q_e_d1 - deps_q_ps_d1;

    double floor_rate = 1.0e-3 / Eoed_ref;
    if (deps_v_pc_d1 < floor_rate) calib_flags |= CALIB_AV_FLOORED;
    if (deps_q_pc_d1 < floor_rate) calib_flags |= CALIB_AQ_FLOORED;
    double Av_eff = std::max(deps_v_pc_d1, floor_rate);
    double Aq_eff = std::max(deps_q_pc_d1, floor_rate);

    if (alpha_cap <= 0.0) {
      double a_raw = std::sqrt(eta_k0 * Av_eff / Aq_eff);
      alpha_cap = std::max(0.20, std::min(5.0, a_raw));
      if (alpha_cap != a_raw) calib_flags |= CALIB_ALPHA_CLAMPED;
    }

    if (beta_cap <= 0.0) {
      double f_k0 = std::sqrt(1.0 + (eta_k0 / alpha_cap) * (eta_k0 / alpha_cap));
      double kpp  = ((1.0 + 2.0 * K0nc) / 3.0) * f_k0;
      beta_cap    = Av_eff * std::pow(kpp, m - 1.0);
    }
  }
};

struct HSState {
  double sig[6]         = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
  double eps[6]         = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
  double gamma_p        = 0.0;
  double p_p            = 100.0;
  double void_ratio     = 0.50;
  double e_dev[3][3]    = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
  double H_hist[3][3]   = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
  bool   is_virgin      = true;
  double gamma_hist_max = 0.0;
  // Ladruno WP-285 (G08): the deviatoric strain at the last small-strain reset (0 at the start;
  // dev(eps) at the 0 -> 1 flip and at resetSmallStrain). The extended-Masing rejoin measures
  // |e_dev - e_dev_ref| and re-seeds H with it, so strain from before a reset (stage-0 gravity)
  // never re-enters the history. Zero on every path without a reset: those keep their bits.
  double e_dev_ref[3][3] = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
  // Ladruno WP-310 (G17): the plastic strain tensor (compression positive, Voigt 00 11 22 01 12 02, engineering
  // shear), d eps^p = C_e(Ke, Ge)^-1 : (sig_tr - sig_new) with each return's own moduli
  // (plastic_strain_accumulate). Zeroed by initialize_state_from_stress; read by nothing in the kernel (the
  // material's plasticStrainTensor response and its wire only), so no other bit depends on it. LAST field.
  double eps_p[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
};

// ---------------------------------------------------------------------------
//  Symmetric 3x3 Jacobi Eigensolver (for Benz 2007 HSsmall strain history)
// ---------------------------------------------------------------------------
inline void sym_eigen_3x3(const double A[3][3], double vals[3], double vecs[3][3]) {
  double D[3][3];
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      D[i][j]    = A[i][j];
      vecs[i][j] = (i == j) ? 1.0 : 0.0;
    }
  }

  for (int iter = 0; iter < 50; ++iter) {
    // Find largest off-diagonal entry:
    int p = 0, q = 1;
    double max_off = std::abs(D[0][1]);
    if (std::abs(D[0][2]) > max_off) { max_off = std::abs(D[0][2]); p = 0; q = 2; }
    if (std::abs(D[1][2]) > max_off) { max_off = std::abs(D[1][2]); p = 1; q = 2; }
    if (max_off < 1.0e-16 * (std::abs(D[0][0]) + std::abs(D[1][1]) + std::abs(D[2][2]) + 1.0e-30)) {
      break;
    }

    double app = D[p][p];
    double aqq = D[q][q];
    double apq = D[p][q];
    double tau = (aqq - app) / (2.0 * apq);
    double t   = (tau >= 0.0) ? (1.0 / (tau + std::sqrt(1.0 + tau * tau)))
                              : (-1.0 / (-tau + std::sqrt(1.0 + tau * tau)));
    double c   = 1.0 / std::sqrt(1.0 + t * t);
    double s   = t * c;

    D[p][p] = app - t * apq;
    D[q][q] = aqq + t * apq;
    D[p][q] = D[q][p] = 0.0;

    int r = 3 - p - q;
    double dpr = D[p][r];
    double dqr = D[q][r];
    D[p][r] = D[r][p] = c * dpr - s * dqr;
    D[q][r] = D[r][q] = s * dpr + c * dqr;

    for (int k = 0; k < 3; ++k) {
      double vkp = vecs[k][p];
      double vkq = vecs[k][q];
      vecs[k][p] = c * vkp - s * vkq;
      vecs[k][q] = s * vkp + c * vkq;
    }
  }

  vals[0] = D[0][0];
  vals[1] = D[1][1];
  vals[2] = D[2][2];

  // Sort eigenvalues ascending for deterministic ordering:
  for (int i = 0; i < 2; ++i) {
    for (int j = i + 1; j < 3; ++j) {
      if (vals[j] < vals[i]) {
        std::swap(vals[i], vals[j]);
        for (int k = 0; k < 3; ++k) {
          std::swap(vecs[k][i], vecs[k][j]);
        }
      }
    }
  }
}

// ---------------------------------------------------------------------------
//  Lode-Angle Shape Functions Theta(x), k3(x), Theta_sig(x) and Derivatives
// ---------------------------------------------------------------------------
inline void lode_theta_and_deriv(const HSParams& p, double x_sin3, double& Theta, double& dTheta_dx) {
  double x = std::max(-1.0, std::min(1.0, x_sin3));
  if (p.lode_shape == LODE_MN) {
    double u     = -p.gamma_mn * x;
    double phi3  = std::acos(u) / 3.0;
    Theta        = std::cos(phi3) / p.c0_mn;
    double denom = std::sqrt(std::max(1.0e-30, 1.0 - u * u));
    dTheta_dx    = -(p.gamma_mn / (3.0 * p.c0_mn)) * std::sin(phi3) / denom;
  } else {
    double u          = p.gamma_mc * x;
    double th_bar     = std::asin(u) / 3.0;
    double dth_dx     = (p.gamma_mc / 3.0) / std::sqrt(std::max(1.0e-30, 1.0 - u * u));
    double s_norm     = std::sin(th_bar) / std::sin(p.th_max_mc);
    double ds_dth     = std::cos(th_bar) / std::sin(p.th_max_mc);
    double c_ratio    = std::cos(th_bar) / std::cos(p.th_max_mc);
    double dc_dth     = -std::sin(th_bar) / std::cos(p.th_max_mc);
    double d          = p.delta_lode;
    Theta             = 0.5 * ((d + 1.0) * c_ratio - (d - 1.0) * s_norm);
    double dTheta_dth = 0.5 * ((d + 1.0) * dc_dth  - (d - 1.0) * ds_dth);
    dTheta_dx         = dTheta_dth * dth_dx;
  }
}

inline void lode_factors_and_derivs(
    const HSParams& p,
    double x_sin3,
    double& Theta,
    double& dTheta_dx,
    double& k3,
    double& dk3_dx,
    double& Theta_sig,
    double& dTheta_sig_dx) {
  lode_theta_and_deriv(p, x_sin3, Theta, dTheta_dx);
  double x       = std::max(-1.0, std::min(1.0, x_sin3));
  double u       = p.gamma_mc * x;
  double th_bar  = std::asin(u) / 3.0;
  double dth_dx  = (p.gamma_mc / 3.0) / std::sqrt(std::max(1.0e-30, 1.0 - u * u));
  double s_norm  = std::sin(th_bar) / std::sin(p.th_max_mc);
  double ds_dth  = std::cos(th_bar) / std::sin(p.th_max_mc);
  double c_ratio = std::cos(th_bar) / std::cos(p.th_max_mc);
  double dc_dth  = -std::sin(th_bar) / std::cos(p.th_max_mc);

  // Endpoint-exact C^infty minor principal stress factor:
  //   sig_3 = p - k3(x) * q, where k3(+1) = 1/3 (TXC) and k3(-1) = 2/3 (TXE)
  k3     = 0.5 * (c_ratio - (1.0 / 3.0) * s_norm);
  dk3_dx = 0.5 * (dc_dth  - (1.0 / 3.0) * ds_dth) * dth_dx;

  // Principal-stress-difference factor q_sig = Theta_sig(x) * q:
  //   For LODE_MC, Theta_sig(x) == c_ratio(x) so q_sig == sig_1 - sig_3 identically.
  //   For LODE_MN, Theta_sig(+1) = Theta_sig(-1) = 1 and q_sig = q_f(sig_3) on f^f = 0.
  double alpha_phi = 3.0 * (1.0 - p.sin_phi) / (3.0 - p.sin_phi);
  Theta_sig        = (Theta     - p.M_c * k3)     / alpha_phi;
  dTheta_sig_dx    = (dTheta_dx - p.M_c * dk3_dx) / alpha_phi;
}

// Major principal deviator factor s_1 = k1(x) * q (k1(+1) = 2/3 TXC, k1(-1) = 1/3 TXE):
// the mirror k1(x) = k3(-x) of the minor factor above, same endpoint-exact smoothing.
inline void k1_and_deriv(const HSParams& p, double x_sin3, double& k1, double& dk1_dx) {
  double x       = std::max(-1.0, std::min(1.0, x_sin3));
  double u       = p.gamma_mc * x;
  double th_bar  = std::asin(u) / 3.0;
  double dth_dx  = (p.gamma_mc / 3.0) / std::sqrt(std::max(1.0e-30, 1.0 - u * u));
  double s_norm  = std::sin(th_bar) / std::sin(p.th_max_mc);
  double ds_dth  = std::cos(th_bar) / std::sin(p.th_max_mc);
  double c_ratio = std::cos(th_bar) / std::cos(p.th_max_mc);
  double dc_dth  = -std::sin(th_bar) / std::cos(p.th_max_mc);
  k1     = 0.5 * (c_ratio + (1.0 / 3.0) * s_norm);
  dk1_dx = 0.5 * (dc_dth  + (1.0 / 3.0) * ds_dth) * dth_dx;
}

// Ladruno WP-310 (G11): corner admissibility of a contractant rule. With d(eps_q^p) = dgam / c_gam + k_cap
// d(eps_v^pc) and d(eps_v^p) = -s_psim dgam + d(eps_v^pc), the shear+cap corner (regimes 4, 5) solves through
// denom = 1 / c_gam + k_cap s_psim; D4 = c_gam denom = 1 + c_gam k_cap s_psim is 1 at s_psim = 0 and falls with a
// contractant s_psim (k_cap = q / (alpha^2 p_hat) >= 0). On the cap k_cap = eta_hat / alpha^2 with eta_hat =
// q / p_hat at sin phi_m = s and Lode x: eta_hat = 2 s / (Theta_sig (1 - s) + 2 s k3). Regime 2 solves through
// g Ge Theta + M_c Ke sin psi (g = 3 / c_gam): D2 = 1 + M_c (Kur / Gur) sin psi c_gam / (3 Theta). The grid: x in
// {-1, -0.9, .., 1}, s = sin phi j / 100 (j = 1..100); D4 where sin psi_m < 0, D2 when sin psi < 0. Refused below
// kContractKappa. OFF returns true (D_min = 1) without arithmetic. Mirrored by
// tests/ladruno_hs_reference.py::contractancy_admissible.
inline bool HSParams::contractancy_admissible(double* D_min_out) const {
  double D_min = 1.0;
  if (contractancy != CONTRACTANCY_OFF) {
    const double a2     = alpha_cap * alpha_cap;
    const double kap_KG = Kur_ref / Gur_ref;
    for (int ix = 0; ix < 21; ++ix) {
      const double x = (ix - 10) / 10.0;
      double Th = 0.0, dTh = 0.0, k3 = 0.0, dk3 = 0.0, Ths = 0.0, dThs = 0.0, k1 = 0.0, dk1 = 0.0;
      lode_factors_and_derivs(*this, x, Th, dTh, k3, dk3, Ths, dThs);
      k1_and_deriv(*this, x, k1, dk1);
      for (int j = 1; j <= 100; ++j) {
        const double s  = sin_phi * (j / 100.0);
        const double sm = mobilised_sin_psi(s);
        if (!(sm < 0.0)) continue;
        const double eta = 2.0 * s / (Ths * (1.0 - s) + 2.0 * s * k3);
        const double cg  = 3.0 * k1 / (1.0 - sm / 3.0);
        D_min = std::min(D_min, 1.0 + cg * (eta / a2) * sm);
      }
      if (sin_psi < 0.0) {
        const double cg = 3.0 * k1 / (1.0 - sin_psi / 3.0);
        D_min = std::min(D_min, 1.0 + M_c * kap_KG * sin_psi * cg / (3.0 * Th));
      }
    }
  }
  if (D_min_out) *D_min_out = D_min;
  return D_min >= kContractKappa;
}

// PLAXIS plastic shear strain (Schanz, Vermeer & Bonnier 1999, Eq. 12):
//   gamma^p = eps_1^p - eps_2^p - eps_3^p = 2 eps_1^p - eps_v^p,  eps_v^p = -sin(psi_m) gamma^p.
// With the radial deviatoric flow at the trial Lode angle, e_1^p = (3/2) k1 d(eps_q^p), so
//   d(gamma^p) = c_gam * d(eps_q^p),  c_gam = 3 k1 / (1 - sin(psi_m) / 3).
// c_gam = 2 in TXC with psi_m = 0 (the previous 2 d(eps_q^p) everywhere); 1 in TXE (psi_m = 0).
template <class T>
inline void gamma_factor(const typename hs_nd<T>::type& k1, const typename hs_nd<T>::type& dk1_dx,
                         const typename hs_nd<T>::type& s_psim,
                         T& c_gam, T& dc_dx, T& dc_dspsi) {
  T w = 1.0 - s_psim / 3.0;
  c_gam    = 3.0 * k1 / w;
  dc_dx    = 3.0 * dk1_dx / w;
  dc_dspsi = k1 / (w * w);
}

inline void invariants_and_lode_grad(
    const HSParams& p,
    const double sig[6],
    double& p_mean,
    double& q,
    double& x_sin3,
    double& Theta,
    double dq_dsig[6],
    double dTheta_dsig[6],
    double* dx_dsig_out = nullptr) {
  p_mean = (sig[0] + sig[1] + sig[2]) / 3.0;
  double s0 = sig[0] - p_mean;
  double s1 = sig[1] - p_mean;
  double s2 = sig[2] - p_mean;
  double s3 = sig[3];
  double s4 = sig[4];
  double s5 = sig[5];

  double J2 = 0.5 * (s0 * s0 + s1 * s1 + s2 * s2) + s3 * s3 + s4 * s4 + s5 * s5;
  q = std::sqrt(std::max(0.0, 3.0 * J2));
  if (q < 1.0e-12) {
    x_sin3 = 1.0;
    Theta  = 1.0;
    for (int i = 0; i < 6; ++i) {
      dq_dsig[i]     = 0.0;
      dTheta_dsig[i] = 0.0;
      if (dx_dsig_out) dx_dsig_out[i] = 0.0;
    }
    return;
  }

  double inv_2q = 1.5 / q;
  dq_dsig[0] = inv_2q * s0;
  dq_dsig[1] = inv_2q * s1;
  dq_dsig[2] = inv_2q * s2;
  dq_dsig[3] = 3.0 * s3 / q;
  dq_dsig[4] = 3.0 * s4 / q;
  dq_dsig[5] = 3.0 * s5 / q;

  double J3 = s0 * (s1 * s2 - s4 * s4)
            - s3 * (s3 * s2 - s4 * s5)
            + s5 * (s3 * s4 - s1 * s5);

  double t00  = s0 * s0 + s3 * s3 + s5 * s5;
  double t11  = s3 * s3 + s1 * s1 + s4 * s4;
  double t22  = s5 * s5 + s4 * s4 + s2 * s2;
  double t01  = s0 * s3 + s3 * s1 + s5 * s4;
  double t12  = s3 * s5 + s1 * s4 + s4 * s2;
  double t20  = s5 * s0 + s4 * s3 + s2 * s5;
  double tr_t = (t00 + t11 + t22) / 3.0;

  double dJ3_dsig[6] = {
      t00 - tr_t,
      t11 - tr_t,
      t22 - tr_t,
      2.0 * t01,
      2.0 * t12,
      2.0 * t20
  };

  double q3    = q * q * q;
  double x_raw = 13.5 * J3 / q3;
  x_sin3       = std::max(-1.0, std::min(1.0, x_raw));
  double dTheta_dx = 0.0;
  lode_theta_and_deriv(p, x_sin3, Theta, dTheta_dx);

  for (int i = 0; i < 6; ++i) {
    double dx_dsig_i = (13.5 / q3) * dJ3_dsig[i] - (3.0 * x_sin3 / q) * dq_dsig[i];
    dTheta_dsig[i]   = dTheta_dx * dx_dsig_i;
    if (dx_dsig_out) dx_dsig_out[i] = dx_dsig_i;
  }
}

// ---------------------------------------------------------------------------
//  Constitutive Helper Functions in 3D Haigh-Westergaard Space (p, q, x)
// ---------------------------------------------------------------------------
template <class T>
inline void stiffness_scale_and_derivs(
    const HSParams& p, const typename hs_nd<T>::type& p_mean, const typename hs_nd<T>::type& q,
    T& s, T& ds_dp, T& ds_dq,
    const typename hs_nd<T>::type& k3 = T(1.0 / 3.0), T* ds_dk3_out = nullptr) {
  if (p.phi0) {   // Ladruno WP-310 (G13): s = ((c cos phi + sigma_3 sin phi) / (c cos phi + p_ref sin phi))^m = 1
    s     = T(1.0);
    ds_dp = T(0.0);
    ds_dq = T(0.0);
    if (ds_dk3_out) *ds_dk3_out = T(0.0);
    return;
  }
  T p_hat = p_mean + p.a_apex;
  if (p.stiff_stress == STIFF_SIGMA3) {
    T sig3_hat = p_hat - k3 * q;
    if (sig3_hat <= p.p_min) {
      s     = T(std::pow(p.p_min / p.p_hat_ref, p.m));
      ds_dp = T(0.0);
      ds_dq = T(0.0);
      if (ds_dk3_out) *ds_dk3_out = T(0.0);
      return;
    }
    T ratio  = sig3_hat / p.p_hat_ref;
    s        = pow(ratio, p.m);
    T ds_ds3 = (p.m > 0.0) ? T((p.m / p.p_hat_ref) * pow(ratio, p.m - 1.0)) : T(0.0);
    ds_dp    = ds_ds3;
    ds_dq    = -k3 * ds_ds3;
    if (ds_dk3_out) *ds_dk3_out = -q * ds_ds3;
  } else {
    if (p_hat <= p.p_min) {
      s     = T(std::pow(p.p_min / p.p_hat_ref, p.m));
      ds_dp = T(0.0);
      ds_dq = T(0.0);
      if (ds_dk3_out) *ds_dk3_out = T(0.0);
      return;
    }
    T ratio = p_hat / p.p_hat_ref;
    s       = pow(ratio, p.m);
    ds_dp   = (p.m > 0.0) ? T((p.m / p.p_hat_ref) * pow(ratio, p.m - 1.0)) : T(0.0);
    ds_dq   = T(0.0);
    if (ds_dk3_out) *ds_dk3_out = T(0.0);
  }
}

template <class T>
inline void phi_shear(
    const HSParams& p, const typename hs_nd<T>::type& p_mean, const typename hs_nd<T>::type& q,
    T& Phi_s, T& dPhi_dp, T& dPhi_dq,
    const typename hs_nd<T>::type& k3 = T(1.0 / 3.0), const typename hs_nd<T>::type& Theta_sig = T(1.0),
    const typename hs_nd<T>::type& dk3_dx = T(0.0), const typename hs_nd<T>::type& dTheta_sig_dx = T(0.0),
    T* dPhi_dx_out = nullptr) {
  T p_hat          = hs_max(p.p_min, p_mean + p.a_apex);
  T s3_raw         = p_hat - k3 * q;
  T sig3_hat       = hs_max(p.p_min, s3_raw);
  double dsig3_dp  = (s3_raw > p.p_min && (p_mean + p.a_apex) > p.p_min) ? 1.0 : 0.0;
  T dsig3_dq       = (s3_raw > p.p_min) ? T(-k3) : T(0.0);
  T dsig3_dk3      = (s3_raw > p.p_min) ? T(-q)  : T(0.0);

  T q_sig      = Theta_sig * q;
  T dqsig_dq   = Theta_sig;
  T dqsig_dThs = q;

  double kf      = 2.0 * p.sin_phi / (1.0 - p.sin_phi);
  // Ladruno WP-310 (G13): at phi = 0 q_a = qf0 / Rf, independent of the stress
  T qa           = p.phi0 ? T(p.qf0 / p.Rf) : (kf / p.Rf) * sig3_hat;
  double dqa_ds3 = p.phi0 ? 0.0 : kf / p.Rf;

  T r_raw    = q_sig / qa;
  T r        = hs_min(0.9999, hs_max(0.0, r_raw));
  T dr_ds3   = T(0.0);
  T dr_dqsig = T(0.0);
  if (r_raw > 0.0 && r_raw < 0.9999) {
    dr_ds3   = -(q_sig / (qa * qa)) * dqa_ds3;
    dr_dqsig = 1.0 / qa;
  }

  T one_m_r   = 1.0 - r;
  T c_hyp_raw = 2.0 / (p.Ei_ref * one_m_r) - 2.0 / p.Eur_ref;
  T c_hyp     = hs_max(0.0, c_hyp_raw);
  T dc_dr     = (c_hyp_raw > 0.0) ? T(2.0 / (p.Ei_ref * one_m_r * one_m_r)) : T(0.0);

  T s = T(1.0), ds_dp = T(0.0), ds_dq = T(0.0), ds_dk3 = T(0.0);
  stiffness_scale_and_derivs<T>(p, p_mean, q, s, ds_dp, ds_dq, k3, &ds_dk3);

  Phi_s = c_hyp * q_sig / s;

  T dc_dp = dc_dr * (dr_ds3 * dsig3_dp);
  T dc_dq = dc_dr * (dr_ds3 * dsig3_dq + dr_dqsig * dqsig_dq);
  dPhi_dp = (dc_dp * q_sig) / s - (Phi_s / s) * ds_dp;
  dPhi_dq = (dc_dq * q_sig + c_hyp * dqsig_dq) / s - (Phi_s / s) * ds_dq;

  if (dPhi_dx_out) {
    T dsig3_dx   = dsig3_dk3 * dk3_dx;
    T dqsig_dx   = dqsig_dThs * dTheta_sig_dx;
    T ds_dx      = ds_dk3 * dk3_dx;
    T dc_dx      = dc_dr * (dr_ds3 * dsig3_dx + dr_dqsig * dqsig_dx);
    *dPhi_dx_out = (dc_dx * q_sig + c_hyp * dqsig_dx) / s - (Phi_s / s) * ds_dx;
  }
}

template <class T>
inline void rowe_dilatancy(
    const HSParams& p, const typename hs_nd<T>::type& p_mean, const typename hs_nd<T>::type& q,
    double void_ratio,
    T& s_psim, T& dspsim_dp, T& dspsim_dq,
    const typename hs_nd<T>::type& k3 = T(1.0 / 3.0), const typename hs_nd<T>::type& Theta_sig = T(1.0),
    const typename hs_nd<T>::type& dk3_dx = T(0.0), const typename hs_nd<T>::type& dTheta_sig_dx = T(0.0),
    T* dspsim_dx_out = nullptr) {
  T p_hat          = hs_max(p.p_min, p_mean + p.a_apex);
  T s3_raw         = p_hat - k3 * q;
  T sig3_hat       = hs_max(p.p_min, s3_raw);
  double dsig3_dp  = (s3_raw > p.p_min && (p_mean + p.a_apex) > p.p_min) ? 1.0 : 0.0;
  T dsig3_dq       = (s3_raw > p.p_min) ? T(-k3) : T(0.0);
  T dsig3_dk3      = (s3_raw > p.p_min) ? T(-q)  : T(0.0);

  T q_sig      = Theta_sig * q;
  T dqsig_dq   = Theta_sig;
  T dqsig_dThs = q;

  T denom_raw    = 2.0 * sig3_hat + q_sig;
  T denom        = hs_max(p.p_min, denom_raw);
  T sp_raw       = q_sig / denom;
  T s_phim       = hs_min(0.995, hs_max(0.0, sp_raw));
  T dsphim_ds3   = T(0.0);
  T dsphim_dqsig = T(0.0);
  if (sp_raw > 0.0 && sp_raw < 0.995 && denom_raw > p.p_min) {
    dsphim_ds3   = -2.0 * q_sig / (denom * denom);
    dsphim_dqsig =  2.0 * sig3_hat / (denom * denom);
  }

  T dspsim_dsphim = T(0.0);
  s_psim = p.mobilised_sin_psi(s_phim, &dspsim_dsphim);

  if (p.emax > 0.0 && void_ratio >= p.emax && s_psim > 0.0) {
    s_psim    = T(0.0);
    dspsim_dp = T(0.0);
    dspsim_dq = T(0.0);
    if (dspsim_dx_out) *dspsim_dx_out = T(0.0);
    return;
  }
  dspsim_dp = dspsim_dsphim * (dsphim_ds3 * dsig3_dp);
  dspsim_dq = dspsim_dsphim * (dsphim_ds3 * dsig3_dq + dsphim_dqsig * dqsig_dq);
  if (dspsim_dx_out) {
    T dsig3_dx     = dsig3_dk3 * dk3_dx;
    T dqsig_dx     = dqsig_dThs * dTheta_sig_dx;
    *dspsim_dx_out = dspsim_dsphim * (dsphim_ds3 * dsig3_dx + dsphim_dqsig * dqsig_dx);
  }
}

template <class T>
inline void cap_pp_and_deriv(
    const HSParams& p, double p_p_n, const typename hs_nd<T>::type& deps_v_pc,
    T& p_p_new, T& dpp_ddeps, bool force_active = false) {
  double pp_hat_n = std::max(p.p_min, p_p_n + p.a_apex);
  if (!force_active && deps_v_pc <= 0.0) {
    p_p_new   = T(p_p_n);
    dpp_ddeps = T(0.0);
    return;
  }
  if (std::abs(1.0 - p.m) > 1.0e-8) {
    double om     = 1.0 - p.m;
    double base_n = std::pow(pp_hat_n / p.p_hat_ref, om);
    T inc         = om * deps_v_pc / (p.beta_cap * p.p_hat_ref);
    T val         = hs_max(1.0e-12, base_n + inc);
    T pp_hat_new  = p.p_hat_ref * pow(val, 1.0 / om);
    dpp_ddeps     = (1.0 / p.beta_cap) * pow(pp_hat_new / p.p_hat_ref, p.m);
    p_p_new       = pp_hat_new - p.a_apex;
  } else {
    T arg        = deps_v_pc / (p.beta_cap * p.p_hat_ref);
    T pp_hat_new = pp_hat_n * exp(hs_min(50.0, arg));
    dpp_ddeps    = pp_hat_new / (p.beta_cap * p.p_hat_ref);
    p_p_new      = pp_hat_new - p.a_apex;
  }
}

inline void initialize_state_from_stress(
    const HSParams& p, const double sig0_comp[6], HSState& st,
    double ocr = -1.0, double pop = -1.0) {
  for (int i = 0; i < 6; ++i) {
    st.sig[i]   = sig0_comp[i];
    st.eps[i]   = 0.0;
    st.eps_p[i] = 0.0;   // Ladruno WP-310 (G17): every (re)initialisation starts the tensor at 0
  }
  st.void_ratio = p.e0;
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      st.e_dev[i][j]     = 0.0;
      st.H_hist[i][j]    = 0.0;
      st.e_dev_ref[i][j] = 0.0;   // Ladruno WP-285 (G08): the strain origin is the reset point
    }
  }
  st.is_virgin      = true;
  st.gamma_hist_max = 0.0;

  double p_mean = 0.0, q = 0.0, x_sin3 = 1.0, Theta = 1.0, dTheta_dx = 0.0;
  double k3 = 1.0 / 3.0, dk3_dx = 0.0, Theta_sig = 1.0, dTheta_sig_dx = 0.0;
  double dq_dsig[6], dTheta_dsig[6];
  invariants_and_lode_grad(p, st.sig, p_mean, q, x_sin3, Theta, dq_dsig, dTheta_dsig);
  lode_factors_and_derivs(p, x_sin3, Theta, dTheta_dx, k3, dk3_dx, Theta_sig, dTheta_sig_dx);
  double q_tilde = Theta * q;
  double p_hat   = std::max(p.p_min, p_mean + p.a_apex);

  double p_eq    = std::sqrt(p_hat * p_hat + (q / p.alpha_cap) * (q / p.alpha_cap)) - p.a_apex;
  double ocr_use = (ocr <= 0.0) ? p.OCR : ocr;
  double pop_use = (pop <  0.0) ? p.pop : pop;
  // Ladruno WP-310 (G13): no cap at phi = 0, p_p = 0 (p_eq above is 0/0 there and unused)
  st.p_p         = p.phi0 ? 0.0 : std::max(p.p_min, std::max(p_eq * ocr_use, p_eq + pop_use));

  if (q > 1.0e-12) {
    double Phi_s = 0.0, dPhi_dp = 0.0, dPhi_dq = 0.0;
    phi_shear(p, p_mean, q, Phi_s, dPhi_dp, dPhi_dq, k3, Theta_sig);
    st.gamma_p = std::max(0.0, Phi_s);
  } else {
    st.gamma_p = 0.0;
  }
}

// ---------------------------------------------------------------------------
//  WP-282 (G03): the overconsolidated initial state of every route
// ---------------------------------------------------------------------------
// The parser's resolution of `-ocrPath auto` (the default), shared with recvSelf for a database
// written before WP-282: an isotropic -sig0/-sig03 (isotropic, lab-style consolidation history)
// gets OCR_PATH_AUTO_ISO, anything else (anisotropic -sig03, stress-free) OCR_PATH_K0NC. Decided
// once on the INPUT stress, never on an evolving state, so round-off cannot switch it.
inline int ocr_path_default(bool has_sig0, const double s[6]) {
  const bool iso = has_sig0 && s[0] == s[1] && s[1] == s[2] && s[3] == 0.0 && s[4] == 0.0 && s[5] == 0.0;
  return iso ? OCR_PATH_AUTO_ISO : OCR_PATH_K0NC;
}

// The path a route applies: OCR_PATH_AUTO_ISO stays AUTO_ISO at the start (constructor /
// revertToStart: the pre-WP-282 arithmetic) and is k0nc at the stage 0 -> 1 flip, whose stage-0
// stress is a gravity (K0) state.
inline int ocr_path_for_route(int ocr_path, bool stage_flip) {
  if (ocr_path == OCR_PATH_AUTO_ISO) return stage_flip ? OCR_PATH_K0NC : OCR_PATH_AUTO_ISO;
  return ocr_path;
}

// One construction for the start (-sig0/-sig03 and stress-free) and the stage 0 -> 1 flip.
// initialize_state_from_stress above stays the memory-free primitive. `path` is K0NC, RADIAL or
// AUTO_ISO (ocr_path_for_route). With sigma_1 the major principal stress of sig_in, and sigma_v =
// sig_v when the caller knows the vertical axis (sig_v >= 0: a K0y / K0z write, WP-282 G04, or
// `-vertical`, review finding 1; a zero vertical stress is sigma_v = 0), else sigma_1:
//   normally consolidated (!p.overconsolidated()), and AUTO_ISO (an isotropic -sig0/-sig03 start,
//     review finding 3): the primitive with p.OCR / p.pop, i.e. the pre-G03 call exactly, so
//     p_p = max(p_min, max(OCR p_eq, p_eq + POP)) bit for bit (radial's lam p_eq below equals it
//     only in exact arithmetic, and only for an isotropic stress: a condensed view starts at
//     (s, s, 0), and below p_min radial takes the K0nc line);
//   RADIAL (FLAC3D-like): p_p = lam p_eq(current), lam = max(OCR, 1 + POP / sigma_1), and
//     gamma_p = Phi_s(current), no shear memory. With POP = 0 this is the pre-G03 -sig0/-sig03
//     arithmetic bit for bit. A point with sigma_1 <= p_min and POP > 0 has no stress to scale and
//     takes the K0NC branch;
//   K0NC (PLAXIS 2015 Material Models Manual Eqs 2.41-2.46): sigma_p = max(OCR sigma_v,
//     sigma_v + POP) (sigma_v = sigma_1 is wrong when K0 > 1: pass sig_v there), the pre-state
//     sigma_1 = sigma_p, sigma_2 = sigma_3 = K0nc sigma_p on the UNSHIFTED line (Eq 2.45), and
//     p_p = max(p_eq(current), p_eq(pre)), gamma_p = max(Phi_s(current), Phi_s(pre)), the pre-state
//     q capped at 0.95 M_c p_hat / Theta as the stage route did. Stress-free with POP: sigma_v = 0, so
//     sigma_p = POP, which reproduces the pre-G03 stress-free p_p bit for bit.
inline void initialize_state_with_history(
    const HSParams& p, const double sig_in[6], HSState& st, int path, double sig_v = -1.0) {
  double s[6];
  for (int i = 0; i < 6; ++i) s[i] = sig_in[i];   // the stage route passes st.sig itself
  if (!p.overconsolidated() || path == OCR_PATH_AUTO_ISO) {
    initialize_state_from_stress(p, s, st);
    return;
  }
  const double A[3][3] = {{s[0], s[3], s[5]}, {s[3], s[1], s[4]}, {s[5], s[4], s[2]}};
  double vals[3], vecs[3][3];
  sym_eigen_3x3(A, vals, vecs);   // ascending; a diagonal input returns its diagonal exactly
  const double sig1 = vals[2];

  if (path == OCR_PATH_RADIAL && (sig1 > p.p_min || !(p.pop > 0.0))) {
    double lam = p.OCR;
    if (p.pop > 0.0) lam = std::max(lam, 1.0 + p.pop / sig1);
    initialize_state_from_stress(p, s, st, lam, 0.0);
    return;
  }

  initialize_state_from_stress(p, s, st, 1.0, 0.0);   // p_p = p_eq(current), gamma_p = Phi_s(current)
  const double sv    = (sig_v >= 0.0) ? sig_v : std::max(0.0, sig1);   // review: >= (sigma_v = 0)
  const double sp    = std::max(p.OCR * sv, sv + p.pop);
  const double pre[6] = {sp, p.K0nc * sp, p.K0nc * sp, 0.0, 0.0, 0.0};
  double p_pre = 0.0, q_pre = 0.0, x_pre = 1.0, Th_pre = 1.0, dTh_dx = 0.0;
  double k3_pre = 1.0 / 3.0, dk3_dx = 0.0, Ths_pre = 1.0, dThs_dx = 0.0;
  double dq[6], dTh[6];
  invariants_and_lode_grad(p, pre, p_pre, q_pre, x_pre, Th_pre, dq, dTh);
  lode_factors_and_derivs(p, x_pre, Th_pre, dTh_dx, k3_pre, dk3_dx, Ths_pre, dThs_dx);
  const double p_hat_pre = std::max(p.p_min, p_pre + p.a_apex);
  // the primitive's p_eq expression, operation for operation:
  const double p_eq_pre =
      std::sqrt(p_hat_pre * p_hat_pre + (q_pre / p.alpha_cap) * (q_pre / p.alpha_cap)) - p.a_apex;
  st.p_p = std::max(st.p_p, p_eq_pre);
  const double q_seed = std::min(q_pre, 0.95 * p.M_c * p_hat_pre / Th_pre);
  if (q_seed > 1.0e-12) {
    double Phi_pre = 0.0, d1 = 0.0, d2 = 0.0;
    phi_shear(p, p_pre, q_seed, Phi_pre, d1, d2, k3_pre, Ths_pre);
    st.gamma_p = std::max(st.gamma_p, std::max(0.0, Phi_pre));
  }
}

// ---------------------------------------------------------------------------
//  Benz (2007) HSsmall Paraelastic Predictor & Exact Fourth-Order Tangent
// ---------------------------------------------------------------------------
template <class T>
inline void phi_hssmall_integral(
    double G0, double Gur, const typename hs_nd<T>::type& c_h, const typename hs_nd<T>::type& gam,
    T& phi_val, T& gt_val) {
  if (G0 <= Gur || c_h <= 0.0) {
    phi_val = Gur * gam;
    gt_val  = T(Gur);
    return;
  }
  T gam_cut = (std::sqrt(G0 / Gur) - 1.0) / c_h;
  if (gam <= gam_cut) {
    T op    = 1.0 + c_h * gam;
    phi_val = G0 * gam / op;
    gt_val  = G0 / (op * op);
  } else {
    T op_c  = 1.0 + c_h * gam_cut;
    phi_val = G0 * gam_cut / op_c + Gur * (gam - gam_cut);
    gt_val  = T(Gur);
  }
}

// G_sec as a function of the three strain norms the predictor uses (gam0 = |H0|,
// gam1 = |H1|, gam_dev_new = |e_dev_new - e_dev_ref|, the deviatoric strain since the last
// small-strain reset, WP-285 G08), with the branch decisions (Masing split, virgin) taken by the
// double path. Its double instantiation is the predictor's value formula; hssmall_dgsec_deps
// differentiates it (WP-268).
template <class T>
inline T hssmall_gsec_T(const HSParams& p, double G0, double Gur, bool split, const T& m_fac,
                        double gamma_hist_max, const T& gam0, const T& gam1, const T& gam_dev_new) {
  T dgam = gam1 - gam0;
  if (split) {
    T c_h_m = 0.385 / (m_fac * std::max(1.0e-12, p.gamma07_k()));
    T c_h_v = T(0.385 / std::max(1.0e-12, p.gamma07_k()));
    T gam_v0 = hs_max(gamma_hist_max, gam_dev_new - dgam);
    T dgam_v = hs_max(0.0, gam_dev_new - gam_v0);
    T dgam_m = hs_max(0.0, dgam - dgam_v);
    T gam_m1 = gam0 + dgam_m;
    T phi_m1 = T(0.0), phi_m0 = T(0.0), phi_v1 = T(0.0), phi_v0 = T(0.0), gt = T(0.0);
    phi_hssmall_integral<T>(G0, Gur, c_h_m, gam_m1,      phi_m1, gt);
    phi_hssmall_integral<T>(G0, Gur, c_h_m, gam0,        phi_m0, gt);
    phi_hssmall_integral<T>(G0, Gur, c_h_v, gam_dev_new, phi_v1, gt);
    phi_hssmall_integral<T>(G0, Gur, c_h_v, gam_v0,      phi_v0, gt);
    T dphi = (phi_m1 - phi_m0) + (phi_v1 - phi_v0);
    return hs_max(Gur, hs_min(G0, dphi / dgam));
  }
  T c_h = 0.385 / (m_fac * std::max(1.0e-12, p.gamma07_k()));
  T phi1 = T(0.0), gt1 = T(0.0), phi0 = T(0.0), gt0 = T(0.0);
  phi_hssmall_integral<T>(G0, Gur, c_h, gam1, phi1, gt1);
  phi_hssmall_integral<T>(G0, Gur, c_h, gam0, phi0, gt0);
  return hs_max(Gur, hs_min(G0, (phi1 - phi0) / dgam));
}

// The history shear strain of the small-strain overlay (WP-323): the DIAGONAL of a history tensor in the axes
// n_a of the deviatoric strain increment (eigenvalues v_a),
//     gamma = 2 sqrt( sum_a (A_aa v_a)^2 / sum_a v_a^2 ),    A_aa = n_a . A n_a,
// Benz (2007) App. A l.134-141 with the kernel's factor 2 in place of sqrt 3 (gamma07_k carries the 2/sqrt 3).
// On a proportional path A = lam e it is |lam| sqrt(2 e:e), because sum v^4 = (sum v^2)^2 / 2 for a traceless v.
// The blend term: an increment with (almost) no deviatoric part has no axes. With w = kIsoBlend |deps_v| the
// measure tends to sqrt(2 A:A), the pre-WP-323 value, for |de_dev| << w; it is inert on proportional paths.
static constexpr double kIsoBlend = 1.0e-4;
// Below this |de_dev|^2 + w^2 the increment has no direction (|de| < 1e-20, the round-off of a strain of 1e-4).
static constexpr double kNoAxes2 = 1.0e-40;
// Conditioning floor of the axes' derivative: a pair of axes closer than this fraction of the largest |v| keeps its
// value but adds no rotation term (at equal eigenvalues the axes, and the reset itself, are not differentiable).
static constexpr double kResetGapFloor = 1.0e-2;

inline double hssmall_axis_gamma(const double A[3][3], const double v[3], double w2, double n2) {
  double s = 0.0, f = 0.0;
  for (int a = 0; a < 3; ++a) {
    s += (A[a][a] * v[a]) * (A[a][a] * v[a]);
    for (int b = 0; b < 3; ++b) f += A[a][b] * A[a][b];
  }
  return 2.0 * std::sqrt((s + 0.5 * w2 * f) / n2);
}

// Exact dG_sec/deps of hssmall_predictor. gam0, gam1 and gam_dev are functions of the increment's eigenvalues v_a
// and axes n_a: with M_ab = n_a . d(de_dev) n_b (first-order perturbation of a symmetric tensor),
//   dv_a = M_aa,   dn_a = sum_b n_b M_ab / (v_a - v_b),   dA_aa = 2 sum_b A_ab M_ab / (v_a - v_b)  (A fixed),
// and e_rel moves with the strain itself: + M_aa on its diagonal. A reset direction has h_a = 0 identically.
// H_hat, E_hat: H_hist and e_rel in the increment's axes (not yet reset). G_sec from hssmall_gsec_T<Dual<6>>.
inline void hssmall_dgsec_deps(
    const HSParams& p, const HSState& st_n, const double vals[3], const double vecs[3][3], const double w[3],
    const double H_hat[3][3], const double E_hat[3][3], double deps_v, double gam0, double gam1, double gam_dev,
    double w2, double n2, double G0, double Gur, bool split, double m_fac, bool m_blend, double dGe_deps[6]) {
  typedef ladruno_dual::Dual<6> D6;
  static constexpr int IV[6] = {0, 1, 2, 0, 1, 0}, JV[6] = {0, 1, 2, 1, 2, 2};
  const double vmax = std::max(std::fabs(vals[0]), std::max(std::fabs(vals[1]), std::fabs(vals[2])));
  D6 g0(gam0), g1(gam1), gd(gam_dev), mf(m_fac);
  double fH0 = 0.0, fH1 = 0.0, fE = 0.0;   // |H0|^2, |H1|^2, |e_rel|^2 (blend term)
  for (int a = 0; a < 3; ++a)
    for (int b = 0; b < 3; ++b) {
      const double h0 = (w[a] > 0.0 && w[b] > 0.0) ? H_hat[a][b] : 0.0;
      const double h1 = h0 + ((a == b) ? vals[a] : 0.0);
      fH0 += h0 * h0; fH1 += h1 * h1; fE += E_hat[a][b] * E_hat[a][b];
    }
  for (int k = 0; k < 6; ++k) {
    double M[3][3];
    for (int a = 0; a < 3; ++a)
      for (int b = 0; b < 3; ++b)
        M[a][b] = (k < 3) ? vecs[k][a] * vecs[k][b] - ((a == b) ? 1.0 / 3.0 : 0.0)
                          : 0.5 * (vecs[IV[k]][a] * vecs[JV[k]][b] + vecs[JV[k]][a] * vecs[IV[k]][b]);
    double rR = 0.0, rS = 0.0, drR = 0.0, drS = 0.0;   // r = R / S of the first partial reversal
    double dn = 0.0, ds0 = 0.0, ds1 = 0.0, dsd = 0.0, dfH0 = 0.0, dfH1 = 0.0, dfE = 0.0;
    for (int a = 0; a < 3; ++a) {
      double rh = 0.0, re = 0.0;            // rotation parts of dH_aa and dE_aa
      for (int b = 0; b < 3; ++b) {
        if (b == a) continue;
        const double gap = vals[a] - vals[b];
        if (!(std::fabs(gap) > kResetGapFloor * vmax)) continue;
        rh += 2.0 * H_hat[a][b] * M[a][b] / gap;
        re += 2.0 * E_hat[a][b] * M[a][b] / gap;
        // |P_S H P_S|^2 changes only through a kept / reset pair
        if (w[a] > 0.0 && !(w[b] > 0.0)) {
          double t = 0.0;
          for (int c = 0; c < 3; ++c) if (w[c] > 0.0) t += H_hat[c][a] * H_hat[c][b];
          dfH0 += 4.0 * t * M[a][b] / gap;
        }
      }
      const double h0 = (w[a] > 0.0) ? H_hat[a][a] : 0.0, dh0 = (w[a] > 0.0) ? rh : 0.0;
      const double h1 = h0 + vals[a], dh1 = dh0 + M[a][a];
      const double ea = E_hat[a][a], dea = re + M[a][a];
      const double v = vals[a], dv = M[a][a];
      const double c = H_hat[a][a] * v, dc = 2.0 * c * (rh * v + H_hat[a][a] * dv);
      rS += c * c; drS += dc;
      if (!(w[a] > 0.0)) { rR += c * c; drR += dc; }
      dn  += 2.0 * v * dv;
      ds0 += 2.0 * h0 * v * (dh0 * v + h0 * dv);
      ds1 += 2.0 * h1 * v * (dh1 * v + h1 * dv);
      dsd += 2.0 * ea * v * (dea * v + ea * dv);
      dfH1 += 2.0 * (h0 * dv + v * dh0 + v * dv);   // |H1|^2 = |H0|^2 + 2 sum h0 v + sum v^2
      for (int b = 0; b < 3; ++b) dfE += 2.0 * E_hat[a][b] * M[a][b];
    }
    dfH1 += dfH0;
    const double dw2 = (k < 3) ? 2.0 * kIsoBlend * kIsoBlend * deps_v : 0.0;
    dn += dw2;
    auto dg = [&](double g, double ds, double f, double df) {   // g^2 = 4 (s + w2 f / 2) / n2
      return (g > 0.0) ? (4.0 * (ds + 0.5 * (dw2 * f + w2 * df)) - g * g * dn) / (2.0 * g * n2) : 0.0;
    };
    g0.d[k] = dg(gam0, ds0, fH0, dfH0);
    g1.d[k] = dg(gam1, ds1, fH1, dfH1);
    gd.d[k] = dg(gam_dev, dsd, fE, dfE);
    if (m_blend && rS > 0.0) mf.d[k] = (drR - (rR / rS) * drS) / rS;
  }
  D6 G(0.0);
  if (split || std::abs(gam1 - gam0) > 1.0e-12) {
    G = hssmall_gsec_T<D6>(p, G0, Gur, split, mf, st_n.gamma_hist_max, g0, g1, gd);
  } else {                                 // the predictor's tangent-modulus branch, G = gt(gam0)
    D6 phi(0.0);
    phi_hssmall_integral<D6>(G0, Gur, 0.385 / (mf * std::max(1.0e-12, p.gamma07_k())), g0, phi, G);
  }
  for (int j = 0; j < 6; ++j) dGe_deps[j] = std::isfinite(G.d[j]) ? G.d[j] : 0.0;
}

inline void build_isotropic_elastic_tangent(double Kur, double Gur, double C_e[6][6]) {
  static constexpr double I6_M[6] = {1.0, 1.0, 1.0, 0.0, 0.0, 0.0};
  static constexpr double IDEV6_DIAG[6] = {2.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0, 0.5, 0.5, 0.5};
  for (int i = 0; i < 6; ++i) {
    for (int j = 0; j < 6; ++j) {
      double id_ij = 0.0;
      if (i == j) {
        id_ij = IDEV6_DIAG[i];
      } else if (i < 3 && j < 3) {
        id_ij = -1.0 / 3.0;
      }
      C_e[i][j] = Kur * I6_M[i] * I6_M[j] + 2.0 * Gur * id_ij;
    }
  }
}

inline void hssmall_predictor(
    const HSParams& p,
    const HSState& st_n,
    const double eps_new[6],
    double s_n,
    double& G_sec,
    double e_dev_new[3][3],
    double H_new[3][3],
    bool& virgin_new,
    double C_e[6][6],
    double dGe_deps[6],
    double* gamma_hist_max_out = nullptr) {
  static constexpr double I6_M[6] = {1.0, 1.0, 1.0, 0.0, 0.0, 0.0};
  double Gur      = p.Gur_ref * s_n;
  double Kur      = p.Kur_ref * s_n;
  double kappa_KG = p.Kur_ref / p.Gur_ref;

  double eps_v_new = eps_new[0] + eps_new[1] + eps_new[2];
  double eps_v_n   = st_n.eps[0] + st_n.eps[1] + st_n.eps[2];
  double deps_v    = eps_v_new - eps_v_n;

  e_dev_new[0][0] = eps_new[0] - eps_v_new / 3.0;
  e_dev_new[1][1] = eps_new[1] - eps_v_new / 3.0;
  e_dev_new[2][2] = eps_new[2] - eps_v_new / 3.0;
  e_dev_new[0][1] = e_dev_new[1][0] = 0.5 * eps_new[3];
  e_dev_new[1][2] = e_dev_new[2][1] = 0.5 * eps_new[4];
  e_dev_new[0][2] = e_dev_new[2][0] = 0.5 * eps_new[5];

  for (int i = 0; i < 6; ++i) dGe_deps[i] = 0.0;

  if (!p.use_small_strain || p.G0_ref <= p.Gur_ref) {
    G_sec      = Gur;
    virgin_new = st_n.is_virgin;
    if (gamma_hist_max_out) *gamma_hist_max_out = st_n.gamma_hist_max;
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
        H_new[i][j] = st_n.H_hist[i][j];
    build_isotropic_elastic_tangent(Kur, Gur, C_e);
    return;
  }

  // Ladruno WP-285 (G08): e_rel = e_dev_new - e_dev_ref, the deviatoric strain since the last
  // small-strain reset (the start, the 0 -> 1 flip or resetSmallStrain). The rejoin test, its
  // gamma_hist_max and the H re-seed below measure it; de_dev, the stress update and the returned
  // e_dev_new (dev(eps)) do not. Keep the literal difference and this summation order: with
  // e_dev_ref = 0, x - 0.0 == x is the bit-identity argument of every path without a reset.
  double de_dev[3][3];
  double e_rel[3][3];
  double sum_edev_sq = 0.0;
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      de_dev[i][j] = e_dev_new[i][j] - st_n.e_dev[i][j];
      e_rel[i][j]  = e_dev_new[i][j] - st_n.e_dev_ref[i][j];
      sum_edev_sq += e_rel[i][j] * e_rel[i][j];
    }
  }
  const double gam_dev_norm = std::sqrt(std::max(0.0, 2.0 * sum_edev_sq));

  double G0 = p.G0_ref * s_n;
  double vals[3];
  double vecs[3][3];
  sym_eigen_3x3(de_dev, vals, vecs);

  // H_hat = vecs^T * H_hist * vecs, E_hat = vecs^T * e_rel * vecs:
  double H_hat[3][3] = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
  double E_hat[3][3] = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
  for (int a = 0; a < 3; ++a) {
    for (int b = 0; b < 3; ++b) {
      double sum = 0.0, sum_e = 0.0;
      for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
          sum   += vecs[i][a] * st_n.H_hist[i][j] * vecs[j][b];
          sum_e += vecs[i][a] * e_rel[i][j] * vecs[j][b];
        }
      H_hat[a][b] = sum;
      E_hat[a][b] = sum_e;
    }
  }

  double w[3] = {1.0, 1.0, 1.0};
  bool reversed_any = false;
  for (int a = 0; a < 3; ++a) {
    if (vals[a] * H_hat[a][a] < -1.0e-16) {
      w[a] = 0.0;
      if (std::abs(vals[a]) > 1.0e-12 && std::abs(H_hat[a][a]) > 1.0e-12) {
        reversed_any = true;
      }
    }
  }

  virgin_new = st_n.is_virgin && (!reversed_any);
  // Masing factor: 1 on the backbone, 2 after a reversal. In the step in which a virgin point first reverses it
  // is 1 + r, r = the reversed share of sum_a (H_aa v_a)^2: 1 for a full reversal (every proportional path),
  // and 0 with zero slope where a direction crosses the reset switch, so G_sec has no jump inside the Newton loop.
  double m_fac = virgin_new ? 1.0 : 2.0;
  bool m_blend = false;
  if (st_n.is_virgin && reversed_any) {
    double R = 0.0, S = 0.0;
    for (int a = 0; a < 3; ++a) {
      const double c = H_hat[a][a] * vals[a];
      S += c * c;
      if (!(w[a] > 0.0)) R += c * c;
    }
    m_blend = R < S;
    if (m_blend) m_fac = 1.0 + R / S;
  }
  double H0_hat[3][3], H1_hat[3][3];
  for (int a = 0; a < 3; ++a) {
    for (int b = 0; b < 3; ++b) {
      H0_hat[a][b] = std::sqrt(w[a] * w[b]) * H_hat[a][b];
      H1_hat[a][b] = H0_hat[a][b] + ((a == b) ? vals[a] : 0.0);
    }
  }

  double sum_H0_sq = 0.0;
  double sum_H1_sq = 0.0;
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      double s0 = 0.0, s1 = 0.0;
      for (int a = 0; a < 3; ++a) {
        for (int b = 0; b < 3; ++b) {
          s0 += vecs[i][a] * H0_hat[a][b] * vecs[j][b];
          s1 += vecs[i][a] * H1_hat[a][b] * vecs[j][b];
        }
      }
      H_new[i][j] = s1;
      sum_H0_sq  += s0 * s0;
      sum_H1_sq  += s1 * s1;
    }
  }

  // The measure (hssmall_axis_gamma). An increment without a direction (a nil step) keeps the norms.
  const double w2 = (kIsoBlend * deps_v) * (kIsoBlend * deps_v);
  const double n2 = vals[0] * vals[0] + vals[1] * vals[1] + vals[2] * vals[2] + w2;
  const bool axes = n2 > kNoAxes2;
  double gam0 = axes ? hssmall_axis_gamma(H0_hat, vals, w2, n2) : std::sqrt(std::max(0.0, 2.0 * sum_H0_sq));
  double gam1 = axes ? hssmall_axis_gamma(H1_hat, vals, w2, n2) : std::sqrt(std::max(0.0, 2.0 * sum_H1_sq));
  double gam_dev_new = axes ? hssmall_axis_gamma(E_hat, vals, w2, n2) : gam_dev_norm;
  double dgam = gam1 - gam0;

  // Extended Masing rule (Masing's 2nd rule): when reloading exceeds the historical
  // maximum deviatoric strain norm since the last small-strain reset (gam_dev_new =
  // |e_dev_new - e_dev_ref| > gamma_hist_max, WP-285 G08), split the step at gamma_hist_max
  // so the loop closes on Masing (m_fac=2) and rejoins the virgin backbone (m_fac=1)
  // beyond gamma_hist_max; H is re-seeded with e_rel. Before WP-285 the norm and the re-seed
  // used the total e_dev_new, so the first rejoin after a flip loaded the stage-0 strain
  // into H (quirk WP-285-hssmall-rejoin-measured-from-strain-origin):
  if (!virgin_new && st_n.gamma_hist_max > 0.0 &&
      gam_dev_new > st_n.gamma_hist_max + 1.0e-12 && dgam > 1.0e-12 && gam1 > 1.0e-14) {
    double c_h_m = 0.385 / (m_fac * std::max(1.0e-12, p.gamma07_k()));
    double c_h_v = 0.385 / std::max(1.0e-12, p.gamma07_k());

    double gam_v0 = std::max(st_n.gamma_hist_max, gam_dev_new - dgam);
    double dgam_v = std::max(0.0, gam_dev_new - gam_v0);
    double dgam_m = std::max(0.0, dgam - dgam_v);
    double gam_m1 = gam0 + dgam_m;

    double phi_m1 = 0.0, gt_m1 = Gur, phi_m0 = 0.0, gt_m0 = Gur;
    double phi_v1 = 0.0, gt_v1 = Gur, phi_v0 = 0.0, gt_v0 = Gur;
    phi_hssmall_integral(G0, Gur, c_h_m, gam_m1,      phi_m1, gt_m1);
    phi_hssmall_integral(G0, Gur, c_h_m, gam0,        phi_m0, gt_m0);
    phi_hssmall_integral(G0, Gur, c_h_v, gam_dev_new, phi_v1, gt_v1);
    phi_hssmall_integral(G0, Gur, c_h_v, gam_v0,      phi_v0, gt_v0);

    double dphi = (phi_m1 - phi_m0) + (phi_v1 - phi_v0);
    G_sec       = std::max(Gur, std::min(G0, dphi / dgam));

    hssmall_dgsec_deps(p, st_n, vals, vecs, w, H_hat, E_hat, deps_v, gam0, gam1, gam_dev_new, w2, n2, G0, Gur,
                       true, m_fac, m_blend, dGe_deps);

    virgin_new = true;
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
        H_new[i][j] = e_rel[i][j];   // WP-285 (G08): the history since the last reset
    if (gamma_hist_max_out) *gamma_hist_max_out = std::max(st_n.gamma_hist_max, gam_dev_norm);

    double de_sig[6] = {
        de_dev[0][0], de_dev[1][1], de_dev[2][2],
        de_dev[0][1], de_dev[1][2], de_dev[0][2]
    };
    double Ke_sec = kappa_KG * G_sec;
    build_isotropic_elastic_tangent(Ke_sec, G_sec, C_e);
    for (int i = 0; i < 6; ++i) {
      double dsig_tr_dGe_i = kappa_KG * deps_v * I6_M[i] + 2.0 * de_sig[i];
      for (int j = 0; j < 6; ++j) {
        C_e[i][j] += dsig_tr_dGe_i * dGe_deps[j];
      }
    }
    return;
  }

  if (gamma_hist_max_out) {
    *gamma_hist_max_out = std::max(st_n.gamma_hist_max, gam_dev_norm);
  }

  double c_h   = 0.385 / (m_fac * std::max(1.0e-12, p.gamma07_k()));

  double phi1 = 0.0, gt1 = Gur, phi0 = 0.0, gt0 = Gur;
  phi_hssmall_integral(G0, Gur, c_h, gam1, phi1, gt1);
  phi_hssmall_integral(G0, Gur, c_h, gam0, phi0, gt0);

  const bool secant = std::abs(dgam) > 1.0e-12 && gam1 > 1.0e-14;
  G_sec = std::max(Gur, std::min(G0, secant ? (phi1 - phi0) / dgam : gt0));
  if (secant || (axes && gam0 > 1.0e-14)) {
    if (axes)
      hssmall_dgsec_deps(p, st_n, vals, vecs, w, H_hat, E_hat, deps_v, gam0, gam1, gam_dev_new, w2, n2, G0, Gur,
                         false, m_fac, m_blend, dGe_deps);

    double de_sig[6] = {
        de_dev[0][0], de_dev[1][1], de_dev[2][2],
        de_dev[0][1], de_dev[1][2], de_dev[0][2]
    };
    double Ke_sec = kappa_KG * G_sec;
    build_isotropic_elastic_tangent(Ke_sec, G_sec, C_e);
    for (int i = 0; i < 6; ++i) {
      double dsig_tr_dGe_i = kappa_KG * deps_v * I6_M[i] + 2.0 * de_sig[i];
      for (int j = 0; j < 6; ++j) {
        C_e[i][j] += dsig_tr_dGe_i * dGe_deps[j];
      }
    }
  } else {
    build_isotropic_elastic_tangent(kappa_KG * G_sec, G_sec, C_e);
  }
}

// ---------------------------------------------------------------------------
//  2x2 Linear Solver Helper: sens (2x4) = - J_y^{-1} * J_tr
// ---------------------------------------------------------------------------
inline bool solve_2x4_neg(const double J_y[2][2], const double J_tr[2][4], double sens[2][4]) {
  double det = J_y[0][0] * J_y[1][1] - J_y[0][1] * J_y[1][0];
  if (std::abs(det) < 1.0e-30) return false;
  double inv_det = -1.0 / det;
  for (int col = 0; col < 4; ++col) {
    sens[0][col] = inv_det * ( J_y[1][1] * J_tr[0][col] - J_y[0][1] * J_tr[1][col]);
    sens[1][col] = inv_det * (-J_y[1][0] * J_tr[0][col] + J_y[0][0] * J_tr[1][col]);
  }
  return true;
}

// ---------------------------------------------------------------------------
//  Regime residuals templated on the scalar (WP-268)
// ---------------------------------------------------------------------------
//  Each one is the equation set its solver drives to zero, written in the local
//  unknowns y and the trial inputs z = (p_tr, q_tr, x, Ge). The Lode coordinate x
//  enters through (Theta, k3, Theta_sig, k1)(x), the elastic modulus through
//  (Ge, Ke = (Kur_ref / Gur_ref) Ge). A Dual pass seeded on (y, z) at the converged y
//  gives J_y and J_z, and sens = -J_y^{-1} J_z (implicit-function theorem). Used by
//  the dual oracle tests/ladruno_hs_dual_check.cpp for the hand sens matrices and,
//  for the corner regimes, by the optional production sens (HSParams::corner_sens).
//  The solvers below do not call them (regimes 1-3 and the tension corner keep their
//  hand-coded residuals and Jacobians); the oracle ties each one to its solver by
//  checking that it vanishes at the solver's converged y.

// Regime 1 (shear hardening), y = (p, q):
//   R0 = p - p_tr - Ke sin(psi_m) dgam,  R1 = Phi_s(p, q) - gamma_p_n - dgam,
//   dgam = c_gam(k1, sin psi_m(p, q)) (q_tr - q) / (3 Ge).
template <class T>
inline void eval_regime1_residuals(
    const HSParams& p,
    const typename hs_nd<T>::type& p_v, const typename hs_nd<T>::type& q_v,
    const typename hs_nd<T>::type& p_tr, const typename hs_nd<T>::type& q_tr,
    const typename hs_nd<T>::type& k3, const typename hs_nd<T>::type& Theta_sig,
    const typename hs_nd<T>::type& k1,
    const typename hs_nd<T>::type& Ke, const typename hs_nd<T>::type& Ge,
    double gamma_p_n, double void_ratio,
    T& R0, T& R1, T& dgam) {
  T s_psim = T(0.0), d1 = T(0.0), d2 = T(0.0);
  rowe_dilatancy<T>(p, p_v, q_v, void_ratio, s_psim, d1, d2, k3, Theta_sig);
  T Phi_s = T(0.0);
  phi_shear<T>(p, p_v, q_v, Phi_s, d1, d2, k3, Theta_sig);
  T cg = T(0.0), dc1 = T(0.0), dc2 = T(0.0);
  gamma_factor<T>(k1, T(0.0), s_psim, cg, dc1, dc2);
  T e  = (q_tr - q_v) / (3.0 * Ge);
  dgam = cg * e;
  R0   = p_v - p_tr - Ke * s_psim * dgam;
  R1   = Phi_s - gamma_p_n - dgam;
}

// Regime 2 (failure line), y = (p, q), constant sin(psi) (0 above e_max):
//   R0 = p - p_tr - Ke sin(psi) dgam,  R1 = Theta q - M_c (p + a),
//   dgam = (q_tr - q) / (g Ge),  g = 3 / c_gam(k1, sin psi).
template <class T>
inline void eval_regime2_residuals(
    const HSParams& p,
    const typename hs_nd<T>::type& p_v, const typename hs_nd<T>::type& q_v,
    const typename hs_nd<T>::type& p_tr, const typename hs_nd<T>::type& q_tr,
    const typename hs_nd<T>::type& Theta, const typename hs_nd<T>::type& k1,
    const typename hs_nd<T>::type& Ke, const typename hs_nd<T>::type& Ge,
    double void_ratio,
    T& R0, T& R1) {
  double s_psi = (p.emax > 0.0 && void_ratio >= p.emax && p.sin_psi > 0.0) ? 0.0 : p.sin_psi;
  T cg = T(0.0), dc1 = T(0.0), dc2 = T(0.0);
  gamma_factor<T>(k1, T(0.0), T(s_psi), cg, dc1, dc2);
  T g    = 3.0 / cg;
  T dgam = (q_tr - q_v) / (g * Ge);
  R0     = p_v - p_tr - Ke * s_psi * dgam;
  R1     = Theta * q_v - p.M_c * (p_v + p.a_apex);
}

// Regime 3 (associative cap), y = (p, q):
//   R0 = q - q_tr p_hat / (p_hat + c_q deps_v^pc),  R1 = q^2/alpha^2 + p_hat^2 - pp_hat^2,
//   deps_v^pc = (p_tr - p) / Ke,  c_q = 3 Ge / alpha^2,  pp from cap_pp_and_deriv.
template <class T>
inline void eval_regime3_residuals(
    const HSParams& p,
    const typename hs_nd<T>::type& p_v, const typename hs_nd<T>::type& q_v,
    const typename hs_nd<T>::type& p_tr, const typename hs_nd<T>::type& q_tr,
    const typename hs_nd<T>::type& Ke, const typename hs_nd<T>::type& Ge,
    double p_p_n,
    T& R0, T& R1, T& pp_new) {
  double alpha2 = p.alpha_cap * p.alpha_cap;
  T deps_pos    = hs_max(0.0, (p_tr - p_v) / Ke);
  T p_hat       = hs_max(p.p_min, p_v + p.a_apex);
  T dpp         = T(0.0);
  cap_pp_and_deriv<T>(p, p_p_n, deps_pos, pp_new, dpp);
  T pp_hat = pp_new + p.a_apex;
  T c_q    = (3.0 * Ge) / alpha2;
  R0       = q_v - q_tr * p_hat / (p_hat + c_q * deps_pos);
  R1       = (q_v * q_v) / alpha2 + p_hat * p_hat - pp_hat * pp_hat;
}

// Tension corner above the apex, shear-root mode, y = q (p = p_cut fixed):
//   R = Phi_s(p_cut, q) - gamma_p_n - c_gam(k1, sin psi_m(p_cut, q)) (q_tr - q) / (3 Ge).
template <class T>
inline void eval_tension_residual(
    const HSParams& p, double p_cut,
    const typename hs_nd<T>::type& q, const typename hs_nd<T>::type& q_tr,
    const typename hs_nd<T>::type& k3, const typename hs_nd<T>::type& Theta_sig,
    const typename hs_nd<T>::type& k1, const typename hs_nd<T>::type& Ge,
    double gamma_p_n, double void_ratio,
    T& R) {
  T Phi = T(0.0), d1 = T(0.0), d2 = T(0.0);
  phi_shear<T>(p, T(p_cut), q, Phi, d1, d2, k3, Theta_sig);
  T sp = T(0.0);
  rowe_dilatancy<T>(p, T(p_cut), q, void_ratio, sp, d1, d2, k3, Theta_sig);
  T cg = T(0.0), dc1 = T(0.0), dc2 = T(0.0);
  gamma_factor<T>(k1, T(0.0), sp, cg, dc1, dc2);
  R = Phi - gamma_p_n - cg * ((q_tr - q) / (3.0 * Ge));
}

// ---------------------------------------------------------------------------
//  Regime 1: Single-Surface Hyperbolic Shear Hardening (f^s = 0, q_tilde < q_f)
// ---------------------------------------------------------------------------
inline bool solve_regime1_shear(
    const HSParams& p,
    double p_tr, double q_tr,
    double Theta, double k3, double dk3_dx, double Theta_sig, double dTheta_sig_dx,
    double k1, double dk1_dx,
    double Ke, double Ge, double gamma_p_n, double void_ratio,
    double& p_out, double& q_out, double& dgam_out, double sens[2][4]) {
  // Unknowns (p, q). With e = (q_tr - q) / (3 Ge) the plastic deviatoric strain and
  // dgam = c_gam(x, sin psi_m(p, q)) * e the PLAXIS plastic shear strain increment:
  //   R0 = p - p_tr - Ke sin psi_m dgam,   R1 = Phi_s(p, q) - gamma_p_n - dgam.
  double inv_3Ge    = 1.0 / (3.0 * Ge);
  double p_min_val  = p.p_min - p.a_apex;
  double p_cur      = std::max(1.0001 * p.p_min - p.a_apex, p_tr);
  double q_max_fail = p.M_c * std::max(p.p_min, p_cur + p.a_apex) / Theta;
  double q_cur      = std::min(q_tr, 0.98 * q_max_fail);
  double c_max = 0.0, dc_tmp = 0.0, dcs_tmp = 0.0;
  gamma_factor(k1, dk1_dx, std::max(0.0, p.sin_psi), c_max, dc_tmp, dcs_tmp);

  // Residuals and their partial derivatives at (p, q):
  struct R1Eval {
    double R0, R1, dgam, s_psim;
    double J[2][2];
    double Jtr[2][4];
  };
  auto eval = [&](double p_v, double q_v, R1Eval& o) {
    double s_psim = 0.0, dspsi_dp = 0.0, dspsi_dq = 0.0, dspsi_dx = 0.0;
    rowe_dilatancy(p, p_v, q_v, void_ratio, s_psim, dspsi_dp, dspsi_dq,
                   k3, Theta_sig, dk3_dx, dTheta_sig_dx, &dspsi_dx);
    double Phi_s = 0.0, dPhi_dp = 0.0, dPhi_dq = 0.0, dPhi_dx = 0.0;
    phi_shear(p, p_v, q_v, Phi_s, dPhi_dp, dPhi_dq,
              k3, Theta_sig, dk3_dx, dTheta_sig_dx, &dPhi_dx);
    double cg = 0.0, dcg_dx = 0.0, dcg_ds = 0.0;
    gamma_factor(k1, dk1_dx, s_psim, cg, dcg_dx, dcg_ds);
    double e      = inv_3Ge * (q_tr - q_v);
    double dgam   = cg * e;
    double dg_dp  = e * dcg_ds * dspsi_dp;
    double dg_dq  = -cg * inv_3Ge + e * dcg_ds * dspsi_dq;
    double dg_dx  = e * (dcg_dx + dcg_ds * dspsi_dx);
    double dg_dqt = cg * inv_3Ge;
    o.R0 = p_v - p_tr - Ke * s_psim * dgam;
    o.R1 = Phi_s - gamma_p_n - dgam;
    o.dgam = dgam;
    o.s_psim = s_psim;
    o.J[0][0] = 1.0 - Ke * (dspsi_dp * dgam + s_psim * dg_dp);
    o.J[0][1] = -Ke * (dspsi_dq * dgam + s_psim * dg_dq);
    o.J[1][0] = dPhi_dp - dg_dp;
    o.J[1][1] = dPhi_dq - dg_dq;
    // d/d(p_tr, q_tr, x, Ge); Ke * dgam is independent of Ge (Ke = (Kur/Gur) Ge, e ~ 1/Ge).
    o.Jtr[0][0] = -1.0;
    o.Jtr[0][1] = -Ke * s_psim * dg_dqt;
    o.Jtr[0][2] = -Ke * (dspsi_dx * dgam + s_psim * dg_dx);
    o.Jtr[0][3] = 0.0;
    o.Jtr[1][0] = 0.0;
    o.Jtr[1][1] = -dg_dqt;
    o.Jtr[1][2] = dPhi_dx - dg_dx;
    o.Jtr[1][3] = dgam / Ge;
  };

  auto finalize_sens = [&](double p_sol, double q_sol) -> bool {
    R1Eval o;
    eval(p_sol, q_sol, o);
    if (o.dgam < -1.0e-12) return false;
    if ((Theta * q_sol) > p.M_c * (p_sol + p.a_apex) + 1.0e-10) return false;
    if (!solve_2x4_neg(o.J, o.Jtr, sens)) return false;
    p_out    = p_sol;
    q_out    = q_sol;
    dgam_out = std::max(0.0, o.dgam);
    return true;
  };

  for (int iter = 0; iter < 45; ++iter) {
    double p_hat = p_cur + p.a_apex;
    if (p_hat <= 0.5 * p.p_min) {
      break;
    }
    R1Eval o;
    eval(p_cur, q_cur, o);
    if (std::max(std::abs(o.R0) / std::max(1.0, p.p_ref), std::abs(o.R1)) < 1.0e-13) {
      if (finalize_sens(p_cur, q_cur)) return true;
      break;
    }
    double det = o.J[0][0] * o.J[1][1] - o.J[0][1] * o.J[1][0];
    if (std::abs(det) < 1.0e-30) break;
    double dp = -( o.J[1][1] * o.R0 - o.J[0][1] * o.R1) / det;
    double dq = -(-o.J[1][0] * o.R0 + o.J[0][0] * o.R1) / det;

    double alpha_ls = 1.0;
    bool accepted   = false;
    for (int ls = 0; ls < 12; ++ls) {
      double p_next = p_cur + alpha_ls * dp;
      double q_next = std::max(0.0, std::min(q_tr, q_cur + alpha_ls * dq));
      if ((p_next + p.a_apex) > 0.99 * p.p_min &&
          (Theta * q_next) < 1.00001 * p.M_c * std::max(p.p_min, p_next + p.a_apex)) {
        p_cur    = p_next;
        q_cur    = q_next;
        accepted = true;
        break;
      }
      alpha_ls *= 0.5;
    }
    if (!accepted) break;
  }

  // 1D bracketed Newton-bisection fallback on q in [0, q_tr]:
  int n_inner = 35;   // iterations of the inner p(q) solve
  auto solve_p_for_q = [&](double q_val) -> double {
    double e     = inv_3Ge * (q_tr - q_val);
    double p_lo  = p_min_val;
    double p_hi  = std::max(p_lo, p_tr + Ke * std::max(0.0, p.sin_psi) * c_max * e);
    double p_est = std::max(p_lo, std::min(p_hi, p_tr));
    for (int it = 0; it < n_inner; ++it) {
      double s_psim = 0.0, dspsi_dp = 0.0, dspsi_dq = 0.0;
      rowe_dilatancy(p, p_est, q_val, void_ratio, s_psim, dspsi_dp, dspsi_dq, k3, Theta_sig);
      double cg = 0.0, dcg_dx = 0.0, dcg_ds = 0.0;
      gamma_factor(k1, dk1_dx, s_psim, cg, dcg_dx, dcg_ds);
      double r0 = p_est - p_tr - Ke * s_psim * cg * e;
      if (std::abs(r0) / std::max(1.0, p.p_ref) < 1.0e-14) break;
      if (r0 > 0.0) p_hi = std::min(p_hi, p_est);
      else          p_lo = std::max(p_lo, p_est);
      double dr0 = 1.0 - Ke * e * dspsi_dp * (cg + s_psim * dcg_ds);
      double pn  = (std::abs(dr0) > 1.0e-30) ? (p_est - r0 / dr0) : 0.5 * (p_lo + p_hi);
      p_est      = (pn > p_lo && pn < p_hi) ? pn : 0.5 * (p_lo + p_hi);
    }
    return p_est;
  };

  auto eval_r1_at_q = [&](double q_val, double& p_sol) -> double {
    p_sol = solve_p_for_q(q_val);
    R1Eval o;
    eval(p_sol, q_val, o);
    return o.R1;
  };

  // Find upper bound q_hi <= q_tr such that Theta * q_hi <= M_c * (p(q_hi) + a_apex):
  double q_lo = 0.0, q_hi = q_tr, p_hi_sol = p_tr;
  double p_at_tr = solve_p_for_q(q_tr);
  if (Theta * q_tr > p.M_c * (p_at_tr + p.a_apex)) {
    double ql = 0.0, qh = q_tr;
    for (int it = 0; it < 35; ++it) {
      double qm = 0.5 * (ql + qh);
      double pm = solve_p_for_q(qm);
      if (Theta * qm <= p.M_c * (pm + p.a_apex)) ql = qm;
      else                                       qh = qm;
    }
    q_hi = ql;
  }
  const double q_max = q_hi;
  double r1_hi = eval_r1_at_q(q_hi, p_hi_sol);
  if (r1_hi < -1.0e-13) return false;
  if (std::abs(r1_hi) < 1.0e-13) return finalize_sens(p_hi_sol, q_hi);

  double p_lo_sol = p_tr;
  double r1_lo    = eval_r1_at_q(q_lo, p_lo_sol);
  if (r1_lo > 1.0e-13) return false;

  double q_est = 0.5 * (q_lo + q_hi), p_est = p_hi_sol;
  for (int it = 0; it < 50; ++it) {
    double r1 = eval_r1_at_q(q_est, p_est);
    if (std::abs(r1) < 1.0e-13) {
      return finalize_sens(p_est, q_est);
    }
    if (r1 > 0.0) { q_hi = q_est; r1_hi = r1; }
    else          { q_lo = q_est; r1_lo = r1; }
    double q_sec = (std::abs(r1_hi - r1_lo) > 1.0e-30)
                       ? (q_lo - r1_lo * (q_hi - q_lo) / (r1_hi - r1_lo))
                       : 0.5 * (q_lo + q_hi);
    q_est = (q_sec > q_lo + 0.05 * (q_hi - q_lo) && q_sec < q_hi - 0.05 * (q_hi - q_lo))
                ? q_sec
                : 0.5 * (q_lo + q_hi);
  }
  // Ladruno WP-1264: R1 changes sign over [0, q_max], so the root is there, but the loop above can close its bracket at
  // |R1| of 1e-10 to 1e-12, above the 1e-13 test: on the kink of sin psi_m (the ramp of rowe_dilatancy) the inner p(q)
  // solve falls back to bisection and 35 iterations do not close it. Solve again by bisection with 100 inner
  // iterations, from the whole bracket (the closed one was built with inexact p). |R1| < 1e-9 is accepted on a closed
  // bracket, as regimes 3 and 4 do. Only calls that returned false before WP-1264 get here; the caller then took the
  // failure return or the failure+cap corner.
  n_inner = 100;
  q_lo = 0.0;
  q_hi = q_max;
  for (int it = 0; it < 80; ++it) {
    q_est = 0.5 * (q_lo + q_hi);
    const double r1 = eval_r1_at_q(q_est, p_est);
    if (std::abs(r1) < 1.0e-13 || q_hi - q_lo <= 1.0e-15 * q_tr)
      return std::abs(r1) < 1.0e-9 && finalize_sens(p_est, q_est);
    if (r1 > 0.0) q_hi = q_est;
    else          q_lo = q_est;
  }
  return false;
}

// ---------------------------------------------------------------------------
//  Regime 2: Ultimate Failure Truncation (f^f = 0 only)
// ---------------------------------------------------------------------------
inline bool solve_regime2_failure(
    const HSParams& p,
    double p_tr, double q_tr, double Theta, double dTheta_dx,
    double k1, double dk1_dx,
    double Ke, double Ge, double void_ratio,
    double& p_out, double& q_out, double& dgam_out, double sens[2][4]) {
  double s_psi = (p.emax > 0.0 && void_ratio >= p.emax && p.sin_psi > 0.0) ? 0.0 : p.sin_psi;
  // q = q_tr - 3 Ge d(eps_q^p) = q_tr - g Ge dgam with g = 3 / c_gam (= 1.5 in TXC, psi = 0).
  double cg = 0.0, dcg_dx = 0.0, dcg_ds = 0.0;
  gamma_factor(k1, dk1_dx, s_psi, cg, dcg_dx, dcg_ds);
  double g     = 3.0 / cg;
  double dg_dx = -3.0 * dcg_dx / (cg * cg);
  double denom = g * Ge * Theta + p.M_c * Ke * s_psi;
  // Ladruno WP-310 (G11): a contractant constant psi (-contractancy psi) can bring denom near 0 (a high nu_ur,
  // Ke / Ge large); contractancy_admissible refuses D2 < kappa at parse time, and the step fails closed below
  // kappa / 2 of the non-contractant value here. Never entered under OFF.
  if (p.contractancy != CONTRACTANCY_OFF && denom < 0.5 * HSParams::kContractKappa * g * Ge * Theta) return false;
  double dgam  = (Theta * q_tr - p.M_c * (p_tr + p.a_apex)) / denom;
  if (dgam < -1.0e-12) return false;
  dgam  = std::max(0.0, dgam);
  p_out = p_tr + Ke * s_psi * dgam;
  q_out = std::max(0.0, q_tr - g * Ge * dgam);
  if ((p_out + p.a_apex) <= p.p_min) return false;
  dgam_out = dgam;

  double ddgam_dptr = -p.M_c / denom;
  double ddgam_dqtr = Theta / denom;
  double ddgam_dx   = (dTheta_dx * (q_tr - g * Ge * dgam) - dgam * Ge * Theta * dg_dx) / denom;

  // Since Ke = (Kur_ref / Gur_ref) * Ge, both Ke*dgam and Ge*dgam are independent of Ge
  // at fixed (p_tr, q_tr, Theta), so sens[0][3] = sens[1][3] = 0.0.
  sens[0][0] = 1.0 + Ke * s_psi * ddgam_dptr;
  sens[0][1] = Ke * s_psi * ddgam_dqtr;
  sens[0][2] = Ke * s_psi * ddgam_dx;
  sens[0][3] = 0.0;

  sens[1][0] = -g * Ge * ddgam_dptr;
  sens[1][1] = 1.0 - g * Ge * ddgam_dqtr;
  sens[1][2] = -Ge * (dg_dx * dgam + g * ddgam_dx);
  sens[1][3] = 0.0;
  return true;
}

// ---------------------------------------------------------------------------
//  Regime 3: Elliptical Volumetric Cap Only (f^c = 0 only, Associative)
// ---------------------------------------------------------------------------
inline bool solve_regime3_cap(
    const HSParams& p,
    double p_tr, double q_tr, double Theta, double dTheta_dx,
    double Ke, double Ge, double p_p_n,
    double& p_out, double& q_out, double& pp_out, double sens[2][4]) {
  (void)Theta;
  (void)dTheta_dx;
  double p_lo   = p.p_min - p.a_apex;
  double p_hi   = p_tr;
  double p_cur  = std::max(p_lo, std::min(p_tr, p_p_n));
  double alpha2 = p.alpha_cap * p.alpha_cap;
  double c_q    = (3.0 * Ge) / alpha2;

  double p_scale = std::max(p.p_hat_ref, std::max(p_p_n + p.a_apex, p_tr + p.a_apex));
  double scale_c = p_scale * p_scale;

  for (int iter = 0; iter < 50; ++iter) {
    double deps_v_pc = (p_tr - p_cur) / Ke;
    if (deps_v_pc < -1.0e-12) return false;
    double deps_pos = std::max(0.0, deps_v_pc);
    double p_hat    = std::max(p.p_min, p_cur + p.a_apex);

    double pp_new = p_p_n, dpp_ddeps = 0.0;
    cap_pp_and_deriv(p, p_p_n, deps_pos, pp_new, dpp_ddeps);
    double pp_hat = pp_new + p.a_apex;

    // Note: Since Ke = (Kur_ref / Gur_ref) * Ge, c_q * deps_pos = (3*Ge/(Ke*alpha^2))*(p_tr - p_cur)
    // is independent of Ge, while d(deps_pos)/dGe = -deps_pos / Ge in the cap hardening law.
    double denom_q = p_hat + c_q * deps_pos;
    double q_cur   = q_tr * p_hat / denom_q;
    double dq_dp   = q_tr * c_q * (p_tr + p.a_apex) / (Ke * denom_q * denom_q);
    double dq_dptr = -q_tr * p_hat * c_q / (Ke * denom_q * denom_q);
    double dq_dqtr = p_hat / denom_q;
    double dq_dGe  = 0.0;

    double R = (q_cur * q_cur) / alpha2 + p_hat * p_hat - pp_hat * pp_hat;
    double dR_dp = (2.0 * q_cur / alpha2) * dq_dp
                 + 2.0 * p_hat
                 + (2.0 * pp_hat / Ke) * dpp_ddeps;

    if (std::abs(R) / scale_c < 1.0e-13 ||
        (std::abs(p_hi - p_lo) <= 1.0e-14 * std::max(1.0, std::abs(p_cur)) && std::abs(R) / scale_c < 1.0e-9)) {
      double dR_dptr = (2.0 * q_cur / alpha2) * dq_dptr - (2.0 * pp_hat / Ke) * dpp_ddeps;
      double dR_dqtr = (2.0 * q_cur / alpha2) * dq_dqtr;
      double dR_dGe  = (2.0 * q_cur / alpha2) * dq_dGe
                     + (2.0 * pp_hat * deps_pos / Ge) * dpp_ddeps;

      sens[0][0] = -dR_dptr / dR_dp;
      sens[0][1] = -dR_dqtr / dR_dp;
      sens[0][2] = 0.0;
      sens[0][3] = -dR_dGe  / dR_dp;

      sens[1][0] = dq_dptr + dq_dp * sens[0][0];
      sens[1][1] = dq_dqtr + dq_dp * sens[0][1];
      sens[1][2] = 0.0;
      sens[1][3] = dq_dGe  + dq_dp * sens[0][3];

      p_out  = p_cur;
      q_out  = q_cur;
      pp_out = pp_new;
      return true;
    }

    if (R > 0.0) {
      p_hi = std::min(p_hi, p_cur);
    } else {
      p_lo = std::max(p_lo, p_cur);
    }
    if (std::abs(dR_dp) < 1.0e-30) return false;
    double p_next = p_cur - R / dR_dp;
    if (p_next <= p_lo || p_next >= p_hi) {
      p_cur = 0.5 * (p_lo + p_hi);
    } else {
      p_cur = p_next;
    }
  }
  return false;
}

// ---------------------------------------------------------------------------
//  Regime 4: Two-Surface Corner Return Map (Shear/Failure + Cap Active)
// ---------------------------------------------------------------------------
template <class T>
inline void eval_regime4_residuals(
    const HSParams& p,
    const typename hs_nd<T>::type& p_val, const typename hs_nd<T>::type& q_val,
    const typename hs_nd<T>::type& p_tr_v, const typename hs_nd<T>::type& q_tr_v,
    const typename hs_nd<T>::type& Th_v, const typename hs_nd<T>::type& k3_v,
    const typename hs_nd<T>::type& Th_sig_v, const typename hs_nd<T>::type& k1_v,
    const typename hs_nd<T>::type& Ke_v, const typename hs_nd<T>::type& Ge_v,
    double gamma_p_n, double p_p_n, double void_ratio, bool failure_mode,
    T& R0, T& R1, T& dgam_p, T& deps_v_pc, T& pp_new, bool cap_active = false) {
  double alpha2 = p.alpha_cap * p.alpha_cap;
  T p_hat       = hs_max(p.p_min, p_val + p.a_apex);
  T q_tilde     = Th_v * q_val;
  T deps_v_p    = (p_tr_v - p_val) / Ke_v;
  T deps_q_p    = (q_tr_v - q_val) / (3.0 * Ge_v);

  T s_psim = T(0.0), d1 = T(0.0), d2 = T(0.0);
  if (failure_mode) {
    s_psim = T((p.emax > 0.0 && void_ratio >= p.emax && p.sin_psi > 0.0) ? 0.0 : p.sin_psi);
  } else {
    rowe_dilatancy<T>(p, p_val, q_val, void_ratio, s_psim, d1, d2, k3_v, Th_sig_v);
  }

  T k_cap = q_val / (alpha2 * p_hat);
  // d(eps_q^p) = dgam / c_gam + k_cap d(eps_v^pc), d(eps_v^p) = -s_psim dgam + d(eps_v^pc)
  // (PLAXIS gamma^p, see gamma_factor). Under contractancy OFF s_psim >= 0 and k_cap >= 0, so the
  // shear and cap flow directions are never parallel and denom >= 1 / c_gam > 0. Ladruno WP-310
  // (G11): a contractant s_psim < 0 lowers c_gam denom = 1 + c_gam k_cap s_psim (regime4_flow_D);
  // HSParams::contractancy_admissible keeps it >= kappa on its grid and finalize_r4_sens refuses a
  // converged corner below kappa / 2.
  T c_gam = T(0.0), dc_dx_u = T(0.0), dc_ds_u = T(0.0);
  gamma_factor<T>(k1_v, T(0.0), s_psim, c_gam, dc_dx_u, dc_ds_u);
  T denom   = 1.0 / c_gam + k_cap * s_psim;
  dgam_p    = (deps_q_p - k_cap * deps_v_p) / denom;
  deps_v_pc = deps_v_p + s_psim * dgam_p;

  T dpp_ddeps = T(0.0);
  // cap_active (the dual sens pass only): the corner regimes ARE the cap-active branch;
  // finalize_r4_sens accepts a converged deps_v^pc >= -1e-10, and at a round-off negative
  // value max(0, .) would otherwise differentiate the inactive branch (WP-268 review m1)
  if (cap_active) cap_pp_and_deriv<T>(p, p_p_n, deps_v_pc, pp_new, dpp_ddeps, true);
  else            cap_pp_and_deriv<T>(p, p_p_n, hs_max(0.0, deps_v_pc), pp_new, dpp_ddeps);
  T pp_hat = pp_new + p.a_apex;

  if (failure_mode) {
    R0 = q_tilde - p.M_c * p_hat;
  } else {
    T Phi_s = T(0.0);
    phi_shear<T>(p, p_val, q_val, Phi_s, d1, d2, k3_v, Th_sig_v);
    R0 = Phi_s - gamma_p_n - dgam_p;
  }
  R1 = (q_val * q_val) / alpha2 + p_hat * p_hat - pp_hat * pp_hat;
}

// Corner-regime sens (2x4) by one Dual<6> pass on eval_regime4_residuals at the
// converged (p, q): directions 0,1 = (p, q), 2..5 = (p_tr, q_tr, x, Ge). Exact up to
// round-off; replaces the central difference of finalize_r4_sens when
// p.corner_sens == CORNER_SENS_DUAL. Touches the tangent only, never the stress.
inline bool regime4_sens_dual(
    const HSParams& p, double p_sol, double q_sol, double p_tr, double q_tr,
    double Theta, double dTheta_dx, double k3, double dk3_dx, double Theta_sig, double dTheta_sig_dx,
    double k1, double dk1_dx, double Ke, double Ge,
    double gamma_p_n, double p_p_n, double void_ratio, bool failure_mode, double sens[2][4]) {
  typedef ladruno_dual::Dual<6> D6;
  D6 pv  = D6::variable(p_sol, 0), qv = D6::variable(q_sol, 1);
  D6 ptr = D6::variable(p_tr, 2), qtr = D6::variable(q_tr, 3);
  D6 Th(Theta), k3d(k3), Thsd(Theta_sig), k1d(k1);
  Th.d[4] = dTheta_dx; k3d.d[4] = dk3_dx; Thsd.d[4] = dTheta_sig_dx; k1d.d[4] = dk1_dx;
  D6 Ged = D6::variable(Ge, 5);
  D6 Ked(Ke);
  Ked.d[5] = p.Kur_ref / p.Gur_ref;
  D6 R0, R1, dg, dv, pp;
  eval_regime4_residuals<D6>(p, pv, qv, ptr, qtr, Th, k3d, Thsd, k1d, Ked, Ged,
                             gamma_p_n, p_p_n, void_ratio, failure_mode, R0, R1, dg, dv, pp, true);
  double J_y[2][2]  = {{R0.d[0], R0.d[1]}, {R1.d[0], R1.d[1]}};
  double J_tr[2][4] = {{R0.d[2], R0.d[3], R0.d[4], R0.d[5]}, {R1.d[2], R1.d[3], R1.d[4], R1.d[5]}};
  for (int r = 0; r < 2; ++r) {
    if (!std::isfinite(J_y[r][0]) || !std::isfinite(J_y[r][1])) return false;
    for (int c = 0; c < 4; ++c)
      if (!std::isfinite(J_tr[r][c])) return false;
  }
  return solve_2x4_neg(J_y, J_tr, sens);
}

// Ladruno WP-310 (G11): the corner flow factor c_gam denom = 1 + c_gam k_cap s_psim of eval_regime4_residuals at
// (p, q) (1 when s_psim >= 0 and k_cap >= 0). Read only under contractancy != OFF (finalize_r4_sens). Mirrored by
// tests/ladruno_hs_reference.py::_corner_flow_D.
inline double regime4_flow_D(const HSParams& p, double p_val, double q_val, double k3, double Th_sig, double k1,
                             double void_ratio, bool failure_mode) {
  double s_psim = 0.0;
  if (failure_mode) {
    s_psim = (p.emax > 0.0 && void_ratio >= p.emax && p.sin_psi > 0.0) ? 0.0 : p.sin_psi;
  } else {
    double d1 = 0.0, d2 = 0.0;
    rowe_dilatancy<double>(p, p_val, q_val, void_ratio, s_psim, d1, d2, k3, Th_sig);
  }
  double p_hat = std::max(p.p_min, p_val + p.a_apex);
  double k_cap = q_val / (p.alpha_cap * p.alpha_cap * p_hat);
  double c_gam = 0.0, dc_dx = 0.0, dc_ds = 0.0;
  gamma_factor<double>(k1, 0.0, s_psim, c_gam, dc_dx, dc_ds);
  return 1.0 + c_gam * k_cap * s_psim;
}

inline bool solve_regime4_corner(
    const HSParams& p,
    double p_tr, double q_tr,
    double Theta, double dTheta_dx, double k3, double dk3_dx, double Theta_sig, double dTheta_sig_dx,
    double k1, double dk1_dx,
    double Ke, double Ge, double gamma_p_n, double p_p_n, double void_ratio,
    bool failure_mode,
    double& p_out, double& q_out, double& dgam_s_out, double& pp_out, double sens[2][4],
    bool force_1d_fallback = false) {
  double p_cur    = std::max(p.p_min - p.a_apex, std::min(p_tr, std::max(p_p_n, 0.7 * p_tr)));
  double q_cur    = failure_mode
                        ? (p.M_c * std::max(p.p_min, p_cur + p.a_apex) / Theta)
                        : std::min(q_tr, 0.8 * p.M_c * std::max(p.p_min, p_cur + p.a_apex) / Theta);
  double kappa_KG = p.Kur_ref / p.Gur_ref;
  double p_scale  = std::max(p.p_hat_ref, std::max(p_p_n + p.a_apex, p_tr + p.a_apex));
  double scale0   = failure_mode ? std::max(1.0, p_scale) : 1.0;
  double scale1   = p_scale * p_scale;
  double c_max = 0.0, dcm_dx = 0.0, dcm_ds = 0.0;
  gamma_factor(k1, dk1_dx, std::max(0.0, p.sin_psi), c_max, dcm_dx, dcm_ds);

  auto finalize_r4_sens = [&](double p_sol, double q_sol, double dgam_p, double deps_v_pc, double pp_new) -> bool {
    if (dgam_p < -1.0e-10 || deps_v_pc < -1.0e-10) return false;
    if (!failure_mode && (Theta * q_sol) > p.M_c * (p_sol + p.a_apex) + 1.0e-10) return false;
    // Ladruno WP-310 (G11): a (nearly) degenerate contractant corner flow fails closed. Never entered under OFF.
    if (p.contractancy != CONTRACTANCY_OFF &&
        regime4_flow_D(p, p_sol, q_sol, k3, Theta_sig, k1, void_ratio, failure_mode) <
            0.5 * HSParams::kContractKappa) return false;
    if (p.corner_sens == CORNER_SENS_DUAL) {
      // WP-268: exact IFT sens by one Dual<6> pass (tangent only; the stress is unchanged).
      if (!regime4_sens_dual(p, p_sol, q_sol, p_tr, q_tr, Theta, dTheta_dx, k3, dk3_dx,
                             Theta_sig, dTheta_sig_dx, k1, dk1_dx, Ke, Ge,
                             gamma_p_n, p_p_n, void_ratio, failure_mode, sens)) return false;
      p_out      = p_sol;
      q_out      = q_sol;
      dgam_s_out = std::max(0.0, dgam_p);
      pp_out     = pp_new;
      return true;
    }
    double J_y[2][2]  = {{0.0, 0.0}, {0.0, 0.0}};
    double J_tr[2][4] = {{0.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 0.0, 0.0}};
    double hp  = std::max(1.0e-8, 1.0e-8 * std::abs(p_sol));
    double hq  = std::max(1.0e-8, 1.0e-8 * std::max(1.0, std::abs(q_sol)));
    double hx  = 1.0e-8;
    double hge = std::max(1.0e-6, 1.0e-8 * Ge);
    double r0p, r1p, r0m, r1m, g_tmp, e_tmp, pp_tmp;

    eval_regime4_residuals(p, p_sol + hp, q_sol, p_tr, q_tr, Theta, k3, Theta_sig, k1, Ke, Ge, gamma_p_n, p_p_n, void_ratio, failure_mode, r0p, r1p, g_tmp, e_tmp, pp_tmp);
    eval_regime4_residuals(p, p_sol - hp, q_sol, p_tr, q_tr, Theta, k3, Theta_sig, k1, Ke, Ge, gamma_p_n, p_p_n, void_ratio, failure_mode, r0m, r1m, g_tmp, e_tmp, pp_tmp);
    J_y[0][0] = (r0p - r0m) / (2.0 * hp);
    J_y[1][0] = (r1p - r1m) / (2.0 * hp);

    eval_regime4_residuals(p, p_sol, q_sol + hq, p_tr, q_tr, Theta, k3, Theta_sig, k1, Ke, Ge, gamma_p_n, p_p_n, void_ratio, failure_mode, r0p, r1p, g_tmp, e_tmp, pp_tmp);
    eval_regime4_residuals(p, p_sol, q_sol - hq, p_tr, q_tr, Theta, k3, Theta_sig, k1, Ke, Ge, gamma_p_n, p_p_n, void_ratio, failure_mode, r0m, r1m, g_tmp, e_tmp, pp_tmp);
    J_y[0][1] = (r0p - r0m) / (2.0 * hq);
    J_y[1][1] = (r1p - r1m) / (2.0 * hq);

    eval_regime4_residuals(p, p_sol, q_sol, p_tr + hp, q_tr, Theta, k3, Theta_sig, k1, Ke, Ge, gamma_p_n, p_p_n, void_ratio, failure_mode, r0p, r1p, g_tmp, e_tmp, pp_tmp);
    eval_regime4_residuals(p, p_sol, q_sol, p_tr - hp, q_tr, Theta, k3, Theta_sig, k1, Ke, Ge, gamma_p_n, p_p_n, void_ratio, failure_mode, r0m, r1m, g_tmp, e_tmp, pp_tmp);
    J_tr[0][0] = (r0p - r0m) / (2.0 * hp);
    J_tr[1][0] = (r1p - r1m) / (2.0 * hp);

    eval_regime4_residuals(p, p_sol, q_sol, p_tr, q_tr + hq, Theta, k3, Theta_sig, k1, Ke, Ge, gamma_p_n, p_p_n, void_ratio, failure_mode, r0p, r1p, g_tmp, e_tmp, pp_tmp);
    eval_regime4_residuals(p, p_sol, q_sol, p_tr, q_tr - hq, Theta, k3, Theta_sig, k1, Ke, Ge, gamma_p_n, p_p_n, void_ratio, failure_mode, r0m, r1m, g_tmp, e_tmp, pp_tmp);
    J_tr[0][1] = (r0p - r0m) / (2.0 * hq);
    J_tr[1][1] = (r1p - r1m) / (2.0 * hq);

    eval_regime4_residuals(p, p_sol, q_sol, p_tr, q_tr, Theta + hx * dTheta_dx, k3 + hx * dk3_dx, Theta_sig + hx * dTheta_sig_dx, k1 + hx * dk1_dx, Ke, Ge, gamma_p_n, p_p_n, void_ratio, failure_mode, r0p, r1p, g_tmp, e_tmp, pp_tmp);
    eval_regime4_residuals(p, p_sol, q_sol, p_tr, q_tr, Theta - hx * dTheta_dx, k3 - hx * dk3_dx, Theta_sig - hx * dTheta_sig_dx, k1 - hx * dk1_dx, Ke, Ge, gamma_p_n, p_p_n, void_ratio, failure_mode, r0m, r1m, g_tmp, e_tmp, pp_tmp);
    J_tr[0][2] = (r0p - r0m) / (2.0 * hx);
    J_tr[1][2] = (r1p - r1m) / (2.0 * hx);

    eval_regime4_residuals(p, p_sol, q_sol, p_tr, q_tr, Theta, k3, Theta_sig, k1, kappa_KG * (Ge + hge), Ge + hge, gamma_p_n, p_p_n, void_ratio, failure_mode, r0p, r1p, g_tmp, e_tmp, pp_tmp);
    eval_regime4_residuals(p, p_sol, q_sol, p_tr, q_tr, Theta, k3, Theta_sig, k1, kappa_KG * (Ge - hge), Ge - hge, gamma_p_n, p_p_n, void_ratio, failure_mode, r0m, r1m, g_tmp, e_tmp, pp_tmp);
    J_tr[0][3] = (r0p - r0m) / (2.0 * hge);
    J_tr[1][3] = (r1p - r1m) / (2.0 * hge);

    if (!solve_2x4_neg(J_y, J_tr, sens)) return false;
    p_out      = p_sol;
    q_out      = q_sol;
    dgam_s_out = std::max(0.0, dgam_p);
    pp_out     = pp_new;
    return true;
  };

  for (int iter = 0; !force_1d_fallback && iter < 40; ++iter) {
    double R0 = 0.0, R1 = 0.0, dgam_p = 0.0, deps_v_pc = 0.0, pp_new = p_p_n;
    eval_regime4_residuals(p, p_cur, q_cur, p_tr, q_tr, Theta, k3, Theta_sig, k1, Ke, Ge,
                           gamma_p_n, p_p_n, void_ratio, failure_mode,
                           R0, R1, dgam_p, deps_v_pc, pp_new);

    if (std::max(std::abs(R0) / scale0, std::abs(R1) / scale1) < 1.0e-12) {
      if (finalize_r4_sens(p_cur, q_cur, dgam_p, deps_v_pc, pp_new)) return true;
      break;
    }

    double hp = std::max(1.0e-7, 1.0e-7 * std::abs(p_cur));
    double hq = std::max(1.0e-7, 1.0e-7 * std::max(1.0, std::abs(q_cur)));
    double r0p, r1p, r0m, r1m, g_tmp, e_tmp, pp_tmp;
    eval_regime4_residuals(p, p_cur + hp, q_cur, p_tr, q_tr, Theta, k3, Theta_sig, k1, Ke, Ge, gamma_p_n, p_p_n, void_ratio, failure_mode, r0p, r1p, g_tmp, e_tmp, pp_tmp);
    eval_regime4_residuals(p, p_cur - hp, q_cur, p_tr, q_tr, Theta, k3, Theta_sig, k1, Ke, Ge, gamma_p_n, p_p_n, void_ratio, failure_mode, r0m, r1m, g_tmp, e_tmp, pp_tmp);
    double J00 = (r0p - r0m) / (2.0 * hp);
    double J10 = (r1p - r1m) / (2.0 * hp);

    eval_regime4_residuals(p, p_cur, q_cur + hq, p_tr, q_tr, Theta, k3, Theta_sig, k1, Ke, Ge, gamma_p_n, p_p_n, void_ratio, failure_mode, r0p, r1p, g_tmp, e_tmp, pp_tmp);
    eval_regime4_residuals(p, p_cur, q_cur - hq, p_tr, q_tr, Theta, k3, Theta_sig, k1, Ke, Ge, gamma_p_n, p_p_n, void_ratio, failure_mode, r0m, r1m, g_tmp, e_tmp, pp_tmp);
    double J01 = (r0p - r0m) / (2.0 * hq);
    double J11 = (r1p - r1m) / (2.0 * hq);

    double det = J00 * J11 - J01 * J10;
    if (std::abs(det) < 1.0e-30) break;
    double dp = -( J11 * R0 - J01 * R1) / det;
    double dq = -(-J10 * R0 + J00 * R1) / det;

    double alpha_ls = 1.0;
    bool accepted   = false;
    for (int ls = 0; ls < 12; ++ls) {
      double p_next = p_cur + alpha_ls * dp;
      double q_next = std::max(0.0, q_cur + alpha_ls * dq);
      if ((p_next + p.a_apex) > 0.99 * p.p_min) {
        if (failure_mode || (Theta * q_next) < 1.00001 * p.M_c * std::max(p.p_min, p_next + p.a_apex)) {
          p_cur    = p_next;
          q_cur    = q_next;
          accepted = true;
          break;
        }
      }
      alpha_ls *= 0.5;
    }
    if (!accepted) break;
  }

  if (failure_mode) {
    // 1D bracketed root-finder along the exact failure line q(p) = (M_c / Theta) * (p + a_apex):
    double p_lo = p.p_min - p.a_apex;
    double p_hi = p_tr + Ke * std::max(0.0, p.sin_psi) * (c_max * q_tr / (3.0 * Ge));
    double R0_lo, R1_lo, dg_lo, dv_lo, pp_lo;
    double R0_hi, R1_hi, dg_hi, dv_hi, pp_hi;
    eval_regime4_residuals(p, p_lo, (p.M_c / Theta) * (p_lo + p.a_apex), p_tr, q_tr, Theta, k3, Theta_sig, k1, Ke, Ge,
                           gamma_p_n, p_p_n, void_ratio, true, R0_lo, R1_lo, dg_lo, dv_lo, pp_lo);
    eval_regime4_residuals(p, p_hi, (p.M_c / Theta) * (p_hi + p.a_apex), p_tr, q_tr, Theta, k3, Theta_sig, k1, Ke, Ge,
                           gamma_p_n, p_p_n, void_ratio, true, R0_hi, R1_hi, dg_hi, dv_hi, pp_hi);
    if (R1_lo <= 0.0 && R1_hi >= 0.0) {
      double p_est = 0.5 * (p_lo + p_hi);
      for (int it = 0; it < 50; ++it) {
        double q_est = (p.M_c / Theta) * (p_est + p.a_apex);
        double R0 = 0.0, R1 = 0.0, dgam_p = 0.0, deps_v_pc = 0.0, pp_new = p_p_n;
        eval_regime4_residuals(p, p_est, q_est, p_tr, q_tr, Theta, k3, Theta_sig, k1, Ke, Ge,
                               gamma_p_n, p_p_n, void_ratio, true, R0, R1, dgam_p, deps_v_pc, pp_new);
        double res_norm = std::max(std::abs(R0) / scale0, std::abs(R1) / scale1);
        if (res_norm < 1.0e-12 ||
            (std::abs(p_hi - p_lo) <= 1.0e-14 * std::max(1.0, std::abs(p_est)) && res_norm < 1.0e-9)) {
          return finalize_r4_sens(p_est, q_est, dgam_p, deps_v_pc, pp_new);
        }
        if (R1 > 0.0) { p_hi = p_est; R1_hi = R1; }
        else          { p_lo = p_est; R1_lo = R1; }
        p_est = 0.5 * (p_lo + p_hi);
      }
    }
  } else {
    // Nested 1D bracketed root-finder for REGIME_SHEAR_CAP (failure_mode == false):
    // For any candidate p in [p_min - a_apex, p_hi], R0(p, q) is strictly increasing in
    // q in [0, q_hi(p)] where q_hi(p) = min(q_tr, M_c * max(p_min, p + a_apex) / Theta).
    // An inner 60-step hybrid secant/bisection solver finds q*(p) uniquely, and an outer 60-step
    // hybrid secant/bisection solver solves R1(p, q*(p)) = 0 to < 1.0e-12.
    auto solve_q_for_p = [&](double p_val, double& q_sol, double& R0_out, double& R1_out,
                             double& dgam_out, double& deps_out, double& pp_out_v) {
      double p_hat_v = std::max(p.p_min, p_val + p.a_apex);
      double q_hi_v  = std::min(q_tr, (p.M_c / Theta) * p_hat_v);
      double q_lo_v  = 0.0;
      double r0_lo = 0.0, r1_lo = 0.0, dg_lo = 0.0, dv_lo = 0.0, pp_lo = p_p_n;
      eval_regime4_residuals(p, p_val, q_lo_v, p_tr, q_tr, Theta, k3, Theta_sig, k1, Ke, Ge,
                             gamma_p_n, p_p_n, void_ratio, false, r0_lo, r1_lo, dg_lo, dv_lo, pp_lo);
      double r0_hi = 0.0, r1_hi = 0.0, dg_hi = 0.0, dv_hi = 0.0, pp_hi = p_p_n;
      eval_regime4_residuals(p, p_val, q_hi_v, p_tr, q_tr, Theta, k3, Theta_sig, k1, Ke, Ge,
                             gamma_p_n, p_p_n, void_ratio, false, r0_hi, r1_hi, dg_hi, dv_hi, pp_hi);
      if (r0_hi <= 0.0) {
        q_sol    = q_hi_v;
        R0_out   = r0_hi;
        R1_out   = r1_hi;
        dgam_out = dg_hi;
        deps_out = dv_hi;
        pp_out_v = pp_hi;
        return;
      }
      if (r0_lo >= 0.0) {
        q_sol    = q_lo_v;
        R0_out   = r0_lo;
        R1_out   = r1_lo;
        dgam_out = dg_lo;
        deps_out = dv_lo;
        pp_out_v = pp_lo;
        return;
      }
      double q_m = 0.5 * (q_lo_v + q_hi_v);
      for (int it_q = 0; it_q < 60; ++it_q) {
        eval_regime4_residuals(p, p_val, q_m, p_tr, q_tr, Theta, k3, Theta_sig, k1, Ke, Ge,
                               gamma_p_n, p_p_n, void_ratio, false, R0_out, R1_out, dgam_out, deps_out, pp_out_v);
        if (std::abs(R0_out) / scale0 < 1.0e-14 || std::abs(q_hi_v - q_lo_v) <= 1.0e-14 * std::max(1.0, q_hi_v)) {
          q_sol = q_m;
          return;
        }
        if (R0_out > 0.0) { q_hi_v = q_m; r0_hi = R0_out; }
        else              { q_lo_v = q_m; r0_lo = R0_out; }
        if ((it_q % 2 == 0) && std::abs(r0_hi - r0_lo) > 1.0e-30) {
          double q_sec = q_lo_v - r0_lo * (q_hi_v - q_lo_v) / (r0_hi - r0_lo);
          q_m = (q_sec > q_lo_v + 0.05 * (q_hi_v - q_lo_v) && q_sec < q_hi_v - 0.05 * (q_hi_v - q_lo_v))
                    ? q_sec
                    : 0.5 * (q_lo_v + q_hi_v);
        } else {
          q_m = 0.5 * (q_lo_v + q_hi_v);
        }
      }
      eval_regime4_residuals(p, p_val, q_m, p_tr, q_tr, Theta, k3, Theta_sig, k1, Ke, Ge,
                             gamma_p_n, p_p_n, void_ratio, false, R0_out, R1_out, dgam_out, deps_out, pp_out_v);
      q_sol = q_m;
    };

    double p_lo = p.p_min - p.a_apex;
    double p_hi = p_tr + Ke * std::max(0.0, p.sin_psi) * (c_max * q_tr / (3.0 * Ge));
    double q_lo_s = 0.0, R0_lo = 0.0, R1_lo = 0.0, dg_lo = 0.0, dv_lo = 0.0, pp_lo = p_p_n;
    double q_hi_s = 0.0, R0_hi = 0.0, R1_hi = 0.0, dg_hi = 0.0, dv_hi = 0.0, pp_hi = p_p_n;
    solve_q_for_p(p_lo, q_lo_s, R0_lo, R1_lo, dg_lo, dv_lo, pp_lo);
    solve_q_for_p(p_hi, q_hi_s, R0_hi, R1_hi, dg_hi, dv_hi, pp_hi);
    if (R1_lo <= 0.0 && R1_hi >= 0.0) {
      double p_est = 0.5 * (p_lo + p_hi);
      for (int it_p = 0; it_p < 60; ++it_p) {
        double q_est = 0.0, R0 = 0.0, R1 = 0.0, dgam_p = 0.0, deps_v_pc = 0.0, pp_new = p_p_n;
        solve_q_for_p(p_est, q_est, R0, R1, dgam_p, deps_v_pc, pp_new);
        double res_norm = std::max(std::abs(R0) / scale0, std::abs(R1) / scale1);
        if (res_norm < 1.0e-12 ||
            (std::abs(p_hi - p_lo) <= 1.0e-14 * std::max(1.0, std::abs(p_est)) && res_norm < 1.0e-9)) {
          return finalize_r4_sens(p_est, q_est, dgam_p, deps_v_pc, pp_new);
        }
        if (R1 > 0.0) { p_hi = p_est; R1_hi = R1; }
        else          { p_lo = p_est; R1_lo = R1; }
        if ((it_p % 2 == 0) && std::abs(R1_hi - R1_lo) > 1.0e-30) {
          double p_sec = p_lo - R1_lo * (p_hi - p_lo) / (R1_hi - R1_lo);
          p_est = (p_sec > p_lo + 0.05 * (p_hi - p_lo) && p_sec < p_hi - 0.05 * (p_hi - p_lo))
                      ? p_sec
                      : 0.5 * (p_lo + p_hi);
        } else {
          p_est = 0.5 * (p_lo + p_hi);
        }
      }
    }
  }
  return false;
}

// ---------------------------------------------------------------------------
//  Tension-cutoff return (Surface 4 on the MEAN stress, p >= p_cut)
// ---------------------------------------------------------------------------
//  p is held at p_cut by the tension multiplier; q stays continuous with the cone
//  regimes: q = q_tr when (p_cut, q_tr) is inside the shear cone, the failure line
//  and the committed cap; otherwise q solves the shear residual at p = p_cut,
//  R(q) = Phi_s(p_cut, q) - gamma_p_n - c_gam (q_tr - q) / (3 Ge) = 0, or sits on the
//  failure line, or on the hardening cap (WP-1368, below). This is the single tension return, used above the
//  apex and at the floored apex p_cut = p_min - a alike (Ladruno WP-285 G07), where p_hat =
//  max(p_min, p_cut + a) = p_min keeps the disc q <= M_c p_min / Theta that the failure cone
//  admits there. Collapsing to the hydrostatic point (q = 0) instead was a stress jump of
//  ~M_c a_apex at p_tr = p_cut above the apex (WP-210 r4) and of O(q_tr) at the floored apex.
//  Returns false when the shear dilatancy alone lifts p back above p_cut
//  (lambda_t = (p_cut - p_tr)/Ke - sin(psi_m) dgamma < 0): the tension surface is then
//  not active and the ordinary regimes apply. sens rows: (p, q) wrt (p_tr, q_tr, x, Ge).
//  Ladruno WP-1368 (issue 1368): the cap hardens here as in regimes 3-5. Where it binds (q_cap < min(q_tr, q_fail)
//  and the shear surface is not violated at q_cap) q is the root on [q_cap, min(q_tr, q_fail)] of
//    G(q) = <Phi_s(p_cut, q) - gamma_p_n> / c_gam + k d_v - (q_tr - q) / (3 Ge),   k = q / (alpha^2 p_hat),
//    d_v(q) = cap_dv_inverse(P),  P = sqrt(q^2 / alpha^2 + p_hat^2),
//  the deviatoric balance q = q_tr - 3 Ge (dgam / c_gam + k d_v) with both surfaces met; G(q_cap) <= 0 and
//  G(q_tr) >= 0. G(q_fail) < 0: q = q_fail and dgam = c_gam ((q_tr - q) / (3 Ge) - k d_v). pp_out = P - a.
//  The cap's compaction enters lambda_t = (p_cut - p_tr) / Ke - sin(psi_m) dgam + d_v, so the return can be
//  active with p_tr > p_cut (the hand-over in return_map_3d_comp). A cap frozen at p_p_n gave a stress-free
//  cohesive point 1.5 kPa of its 17.5 kPa shear strength, and a stress jump at p_tr = p_cut.
//  mode_out (Ladruno WP-285, G07 floor), written only on a true return: 0 q = q_tr, 1 shear root,
//  2 failure line, 3 cap, 4 shear + cap, 5 failure line + cap. Modes 2 and 5 pin q as well as p (both
//  independent of the trial), the "fully detached" returns that get the tangent floor in return_map_3d_comp.
//  q_lim_out (Ladruno WP-285 part 3), written only on a true return: the q_lim = min(q_fail, q_cap) the mode
//  test compared q_tr with. It is exactly 0.0 when the cap has collapsed to the apex at p_cut (c' = 0
//  and p_p = p_min: the stress-free cohesionless point); return_map_3d_comp floors every mode there.
//  lam_tol: the slack of the lambda_t test (a strain), > 0 only on the hand-over, where the cone already
//  returned below the cut and lambda_t can be 0 to round-off. cap_hardens = false (a step that starts below the
//  pressure floor, starts_below_floor): the cap stays at p_p_n and q = q_cap is pinned (mode 3, floored).
template <class T>
inline T cap_dv_inverse(const HSParams& p, double p_p_n, const typename hs_nd<T>::type& pp_hat_target);

inline bool solve_tension_corner(
    const HSParams& p, double p_cut, double p_tr, double q_tr,
    double Theta, double dTheta_dx, double k3, double dk3_dx, double Theta_sig, double dTheta_sig_dx,
    double k1, double dk1_dx, double Ke, double Ge, double gamma_p_n, double p_p_n, double void_ratio,
    double& q_out, double& dgam_out, double& pp_out, double sens[2][4], int* mode_out = nullptr,
    double* q_lim_out = nullptr, double lam_tol = 0.0, bool cap_hardens = true) {
  for (int r = 0; r < 2; ++r) for (int c = 0; c < 4; ++c) sens[r][c] = 0.0;
  const double alpha2 = p.alpha_cap * p.alpha_cap;
  const double p_hat  = std::max(p.p_min, p_cut + p.a_apex);
  const double q_fail = p.M_c * p_hat / Theta;
  const double pp_hat = p_p_n + p.a_apex;
  const double q_cap  = std::sqrt(std::max(0.0, alpha2 * (pp_hat * pp_hat - p_hat * p_hat)));
  const bool fail_binds = q_fail <= q_cap;
  const double q_lim  = std::min(q_fail, q_cap);
  const double i3G    = 1.0 / (3.0 * Ge);

  // Shear-mechanism hardening increment (PLAXIS gamma^p, same measure as regimes 1/2/4):
  //   dgam(q) = c_gam(k1, sin psi_m(p_cut, q)) * (q_tr - q) / (3 Ge).
  // The tension multiplier's own volumetric strain does not harden the shear cone.
  auto shear_res = [&](double q, double& R, double& Rq) {
    double Phi = 0.0, dPp = 0.0, dPq = 0.0;
    phi_shear(p, p_cut, q, Phi, dPp, dPq, k3, Theta_sig);
    double sp = 0.0, dsp = 0.0, dsq = 0.0;
    rowe_dilatancy(p, p_cut, q, void_ratio, sp, dsp, dsq, k3, Theta_sig);
    double cg = 0.0, dcg_dx = 0.0, dcg_ds = 0.0;
    gamma_factor(k1, dk1_dx, sp, cg, dcg_dx, dcg_ds);
    double e = (q_tr - q) * i3G;
    R  = Phi - gamma_p_n - cg * e;
    Rq = dPq + cg * i3G - dcg_ds * dsq * e;
  };

  double q = 0.0;
  int mode = 0;  // 0: q = q_tr, 1: shear root, 2: failure line, 3: cap, 4: shear + cap, 5: failure line + cap
  double q_hi = std::min(q_tr, q_lim);
  double R_hi = 0.0, Rq_hi = 0.0;
  shear_res(q_hi, R_hi, Rq_hi);
  if (R_hi <= 0.0) {
    q    = q_hi;
    mode = (q_tr <= q_lim) ? 0 : (fail_binds ? 2 : 3);
  } else {
    // R(0) = -gamma_p_n - c_gam q_tr/(3 Ge) < 0 < R(q_hi): safeguarded Newton on the bracket.
    double lo = 0.0, hi = q_hi;
    q = q_hi;
    for (int it = 0; it < 100; ++it) {
      double R = 0.0, Rq = 0.0;
      shear_res(q, R, Rq);
      if (std::abs(R) < 1.0e-14 || (hi - lo) <= 1.0e-15 * std::max(1.0, hi)) break;
      if (R > 0.0) hi = q; else lo = q;
      double qn = (Rq > 0.0) ? q - R / Rq : 0.5 * (lo + hi);
      q = (qn > lo && qn < hi) ? qn : 0.5 * (lo + hi);
    }
    mode = 1;
  }

  // Ladruno WP-1368: the hardening cap (modes 3, 4, 5).
  const bool cap_on = (mode == 3) && cap_hardens;
  double d_v = 0.0, k_cap = 0.0, dkd_dq = 0.0, G_q = 0.0;
  if (cap_on) {
    bool shear_on = false;
    auto cap_terms = [&](double qq) {   // k d_v and its slope; d(d_v)/dP = beta (P / p_hat_ref)^-m
      const double P = std::sqrt(qq * qq / alpha2 + p_hat * p_hat);
      d_v    = cap_dv_inverse<double>(p, p_p_n, P);
      k_cap  = qq / (alpha2 * p_hat);
      const double dP_term = (P > pp_hat) ? p.beta_cap * std::pow(P / p.p_hat_ref, -p.m) * qq / (alpha2 * P) : 0.0;
      dkd_dq = d_v / (alpha2 * p_hat) + k_cap * dP_term;
    };
    auto cap_res = [&](double qq) {     // G(q); sets G_q and shear_on
      cap_terms(qq);
      double Phi = 0.0, dPp = 0.0, dPq = 0.0;
      phi_shear(p, p_cut, qq, Phi, dPp, dPq, k3, Theta_sig);
      double G = k_cap * d_v - (q_tr - qq) * i3G;
      G_q      = dkd_dq + i3G;
      shear_on = Phi > gamma_p_n;
      if (shear_on) {
        double sp = 0.0, dsp = 0.0, dsq = 0.0, cg = 0.0, dcg_dx = 0.0, dcg_ds = 0.0;
        rowe_dilatancy(p, p_cut, qq, void_ratio, sp, dsp, dsq, k3, Theta_sig);
        gamma_factor(k1, dk1_dx, sp, cg, dcg_dx, dcg_ds);
        G   += (Phi - gamma_p_n) / cg;
        G_q += (dPq - (Phi - gamma_p_n) * dcg_ds * dsq / cg) / cg;
      }
      return G;
    };
    if (q_fail < q_tr && cap_res(q_fail) < 0.0) {
      q    = q_fail;
      mode = 5;
    } else {
      double lo = q_cap, hi = std::min(q_tr, q_fail);
      q = hi;
      for (int it = 0; it < 100; ++it) {   // safeguarded Newton on the bracket, as above
        const double G = cap_res(q);
        if (std::abs(G) < 1.0e-16 || (hi - lo) <= 1.0e-15 * hi) break;
        if (G > 0.0) hi = q; else lo = q;
        const double qn = (G_q > 0.0) ? q - G / G_q : 0.5 * (lo + hi);
        q = (qn > lo && qn < hi) ? qn : 0.5 * (lo + hi);
      }
      cap_res(q);
      mode = shear_on ? 4 : 3;
    }
  }

  double s_psim = 0.0;
  if (mode == 2 || mode == 5) {
    s_psim = (p.emax > 0.0 && void_ratio >= p.emax && p.sin_psi > 0.0) ? 0.0 : p.sin_psi;
  } else if (mode != 0) {
    double d1 = 0.0, d2 = 0.0;
    rowe_dilatancy(p, p_cut, q, void_ratio, s_psim, d1, d2, k3, Theta_sig);
  }
  double cg = 0.0, dcg_dx = 0.0, dcg_ds = 0.0;
  gamma_factor(k1, dk1_dx, s_psim, cg, dcg_dx, dcg_ds);
  double dgam = (mode == 0) ? 0.0 : cg * (q_tr - q) * i3G;
  if (cap_on) dgam = (mode == 3) ? 0.0 : cg * ((q_tr - q) * i3G - k_cap * d_v);

  // Tension multiplier >= 0? (shear dilatancy, eps_v^p = -sin(psi_m) dgam, can lift p above
  // p_cut by itself; then the tension surface is not active and the cone regimes apply.) The cap's compaction
  // d_v pulls p down and raises it.
  double lam_t = (p_cut - p_tr) / Ke - s_psim * dgam;
  if (cap_on) lam_t += d_v;
  if (lam_t < -lam_tol) return false;

  q_out    = q;
  dgam_out = dgam;
  pp_out   = cap_on ? std::max(p_p_n, std::sqrt(q * q / alpha2 + p_hat * p_hat) - p.a_apex) : p_p_n;
  if (mode_out) *mode_out = mode;
  if (q_lim_out) *q_lim_out = q_lim;
  if (mode == 0) {
    sens[1][1] = 1.0;
  } else if (mode == 1) {
    double Phi = 0.0, dPp = 0.0, dPq = 0.0, dPx = 0.0;
    phi_shear(p, p_cut, q, Phi, dPp, dPq, k3, Theta_sig, dk3_dx, dTheta_sig_dx, &dPx);
    double sp = 0.0, dsp = 0.0, dsq = 0.0, dsx = 0.0;
    rowe_dilatancy(p, p_cut, q, void_ratio, sp, dsp, dsq, k3, Theta_sig, dk3_dx, dTheta_sig_dx, &dsx);
    double e  = (q_tr - q) * i3G;
    double Rq = dPq + cg * i3G - dcg_ds * dsq * e;
    sens[1][1] = (cg * i3G) / Rq;                          // -dR/dq_tr / R_q
    sens[1][2] = -(dPx - (dcg_dx + dcg_ds * dsx) * e) / Rq;  // -dR/dx / R_q
    sens[1][3] = -(cg * e / Ge) / Rq;                      // dR/dGe = +c_gam (q_tr - q)/(3 Ge^2)
  } else if (mode == 2 || mode == 5) {
    sens[1][2] = -q / Theta * dTheta_dx;
  } else if (cap_on) {                        // modes 3 and 4: dq/dtheta = -G_theta / G_q at the converged q
    double G_x = 0.0;
    if (mode == 4) {
      double Phi = 0.0, dPp = 0.0, dPq = 0.0, dPx = 0.0;
      phi_shear(p, p_cut, q, Phi, dPp, dPq, k3, Theta_sig, dk3_dx, dTheta_sig_dx, &dPx);
      double sp = 0.0, dsp = 0.0, dsq = 0.0, dsx = 0.0;
      rowe_dilatancy(p, p_cut, q, void_ratio, sp, dsp, dsq, k3, Theta_sig, dk3_dx, dTheta_sig_dx, &dsx);
      G_x = (dPx - (Phi - gamma_p_n) * (dcg_dx + dcg_ds * dsx) / cg) / cg;
    }
    sens[1][1] = i3G / G_q;                         // G_qtr = -1 / (3 Ge)
    sens[1][2] = -G_x / G_q;
    sens[1][3] = -(((q_tr - q) * i3G) / Ge) / G_q;    // G_Ge = +(q_tr - q) / (3 Ge^2)
  }
  return true;
}

// ---------------------------------------------------------------------------
//  Ladruno WP-310 (G13): the phi = 0 return of q (p decoupled)
// ---------------------------------------------------------------------------
//  At phi = 0 (HSParams::phi0) the shear hardening and the failure line do not depend on p (s = 1, q_a = qf0 / Rf,
//  q_f = qf0 / Theta(x)) and psi_m = 0, so p and q decouple: p = p_tr (or the mean cut -sigma_t, set by the caller)
//  and q solves, at the trial Lode angle, the scalar shear return of solve_tension_corner's mode logic
//    R(q) = Phi_s(q) - gamma_p_n - c_gam (q_tr - q) / (3 Ge),  c_gam = 3 k1 (gamma_factor at s_psim = 0),
//  R_q = dPhi_s/dq + c_gam / (3 Ge) > 0, R(0) = -gamma_p_n - c_gam q_tr / (3 Ge) < 0:
//    mode 0  q = q_tr (R(q_tr) <= 0 with q_tr <= q_f: elastic in q; reached only at the tension cut),
//    mode 1  the root of R on [0, min(q_tr, q_f)] (safeguarded Newton, solve_tension_corner's loop),
//    mode 2  q = q_f (R(q_f) <= 0 < q_tr - q_f: the failure line).
//  dgam_out = c_gam (q_tr - q) / (3 Ge) (0 in mode 0). sens_q = dq/d(p_tr, q_tr, x, Ge) (row 1 of the regime sens;
//  dq/dp_tr = 0). Mirrored by tests/ladruno_hs_reference.py::_solve_phi0_q; the dual check (rows phi0_) differentiates
//  an independent transcription. Always succeeds (true) for a finalized phi0 set.
inline bool solve_phi0_q(
    const HSParams& p, double q_tr, double Theta, double dTheta_dx, double k3, double dk3_dx, double Theta_sig,
    double dTheta_sig_dx, double k1, double dk1_dx, double Ge, double gamma_p_n,
    double& q_out, double& dgam_out, double sens_q[4], int* mode_out = nullptr) {
  for (int c = 0; c < 4; ++c) sens_q[c] = 0.0;
  const double q_f = p.qf0 / Theta;
  const double i3G = 1.0 / (3.0 * Ge);
  double cg = 0.0, dcg_dx = 0.0, dcg_ds = 0.0;
  gamma_factor(k1, dk1_dx, 0.0, cg, dcg_dx, dcg_ds);
  auto res = [&](double q, double& R, double& Rq) {
    double Phi = 0.0, dPp = 0.0, dPq = 0.0;
    phi_shear(p, 0.0, q, Phi, dPp, dPq, k3, Theta_sig);
    R  = Phi - gamma_p_n - cg * (q_tr - q) * i3G;
    Rq = dPq + cg * i3G;
  };
  double q = 0.0;
  int mode = 0;
  const double q_hi = std::min(q_tr, q_f);
  double R_hi = 0.0, Rq_hi = 0.0;
  res(q_hi, R_hi, Rq_hi);
  if (R_hi <= 0.0) {
    q    = q_hi;
    mode = (q_tr > q_f) ? 2 : 0;
  } else {
    double lo = 0.0, hi = q_hi;
    q = q_hi;
    for (int it = 0; it < 100; ++it) {
      double R = 0.0, Rq = 0.0;
      res(q, R, Rq);
      if (std::abs(R) < 1.0e-14 || (hi - lo) <= 1.0e-15 * std::max(1.0, hi)) break;
      if (R > 0.0) hi = q; else lo = q;
      double qn = (Rq > 0.0) ? q - R / Rq : 0.5 * (lo + hi);
      q = (qn > lo && qn < hi) ? qn : 0.5 * (lo + hi);
    }
    mode = 1;
  }
  q_out    = q;
  dgam_out = (mode == 0) ? 0.0 : cg * (q_tr - q) * i3G;
  if (mode_out) *mode_out = mode;
  if (mode == 0) {
    sens_q[1] = 1.0;
  } else if (mode == 1) {
    double Phi = 0.0, dPp = 0.0, dPq = 0.0, dPx = 0.0;
    phi_shear(p, 0.0, q, Phi, dPp, dPq, k3, Theta_sig, dk3_dx, dTheta_sig_dx, &dPx);
    const double e  = (q_tr - q) * i3G;
    const double Rq = dPq + cg * i3G;
    sens_q[1] = (cg * i3G) / Rq;              // -dR/dq_tr / R_q
    sens_q[2] = -(dPx - dcg_dx * e) / Rq;     // -dR/dx / R_q
    sens_q[3] = -(cg * e / Ge) / Rq;          // dR/dGe = +c_gam (q_tr - q) / (3 Ge^2)
  } else {
    sens_q[2] = -q / Theta * dTheta_dx;
  }
  return true;
}

// ---------------------------------------------------------------------------
//  Ladruno WP-310 (G05): principal-stress (Rankine) tension cutoff, -tension rankine
// ---------------------------------------------------------------------------
//  The plane sigma_3 = p - k3(x) q = s3c := -sigma_t at the TRIAL Lode angle (every kernel regime freezes it): k3 is
//  the endpoint-exact smoothed minor-stress factor of lode_factors_and_derivs, the sigma_3 of the shear cone and of the
//  stiffness law, so the admissible set is exact at the kernel's sigma_3; the exact minor eigenvalue lies below it by
//  (k3_exact - k3) q <= 8.494e-5 q (0 at x = +-1, 4.97e-5 at x = 0; owner question Q3 (a)). Flow per unit multiplier
//  in (d eps_v^p compaction +, d eps_q^p): Rankine (-1, k3) (associated in the Lode-frozen meridian plane; at TXE it
//  is PLAXIS's n3 (x) n3, as believed: the PLAXIS flow rule is not sourced, Q1 (c)), shear (-sin psi_m, 1 / c_gam),
//  hardening cap (1, q / (alpha^2 p_hat)); p = p_tr - Ke d eps_v^p, q = q_tr - 3 Ge d eps_q^p. Eliminating the Rankine
//  multiplier on the plane p(q) = s3c + k3 q leaves one scalar function of q,
//    D(q) = q_tr - q - (3 k3 / kappa)(p(q) - p_tr) = 3 Ge [dgam (1 / c_gam - k3 sin psi_m) + d_v (k3 + q / (alpha^2 p_hat))],
//  kappa = Kur_ref / Gur_ref, lambda_t = (p - p_tr) / Ke - sin psi_m dgam + d_v >= 0.
//  Active only while s3c > p_min - a (rankine_active, Q5 (a)): otherwise the plane cannot cut the admissible set
//  above the floored apex and Rankine mode is the mean mode bit for bit. Mirrored by tests/ladruno_hs_reference.py
//  (rankine_active, tension_p_cut, _rankine_residual, _solve_rankine_corner).
inline bool rankine_active(const HSParams& p) {
  return p.tension_mode == TENSION_RANKINE && -p.sigma_t > p.p_min - p.a_apex;
}

// The mean cut of the tension block (return_map_3d_comp, the -substep projection (b), the material's stage-1
// projection): max(p_min - a, -sigma_t), the pre-G05 expression operation for operation (the default arm); the
// floored apex p_min - a alone while the Rankine plane is active (the plane implies p >= s3c + k3 q > p_min - a).
// Ladruno WP-310 (G13): at phi = 0 the cut is -sigma_t (no apex: the failure line does not meet the p axis).
inline double tension_p_cut(const HSParams& p) {
  if (p.phi0) return -p.sigma_t;
  const double p_apex = p.p_min - p.a_apex;
  if (p.tension_mode == TENSION_RANKINE && -p.sigma_t > p_apex) return p_apex;
  return std::max(p_apex, -p.sigma_t);
}

// The sigma_3 acceptance slack of a cone return in Rankine mode, 1e-12 max(1, |s3c|, q).
inline double rankine_tol(double s3c, double q) {
  return 1.0e-12 * std::max(1.0, std::max(std::abs(s3c), q));
}

// The kernel's minor principal stress p - k3(x) q of a stress (compression positive).
inline double rankine_sigma3(const HSParams& p, const double sig[6]) {
  double pm = 0.0, q = 0.0, x = 1.0, Th = 1.0, dq[6], dTh[6];
  invariants_and_lode_grad(p, sig, pm, q, x, Th, dq, dTh);
  double dTh_dx = 0.0, k3 = 1.0 / 3.0, dk3 = 0.0, Ths = 1.0, dThs = 0.0;
  lode_factors_and_derivs(p, x, Th, dTh_dx, k3, dk3, Ths, dThs);
  return pm - k3 * q;
}

// The corner modes, in the order solve_rankine_corner tries them (the design prototype's validated order).
enum RankineMode : int {
  RK_APEX = 0,   // q_R <= 0: (p, q) = (s3c, 0)                                  detached
  RK_T0   = 1,   // Rankine alone (closed form)
  RK_TS   = 2,   // + shear (root in q)
  RK_TF   = 3,   // + failure line (q = q_F)                                     detached
  RK_TC   = 4,   // + hardening cap (root in q)
  RK_TSC  = 5,   // + shear + hardening cap (root in q)
  RK_TFC  = 6    // + failure line + hardening cap (q = q_F)                     detached
};
static constexpr double kRankineTol = 1.0e-10;   // multiplier / surface tolerance of the corner modes

// Inverse of cap_pp_and_deriv: the d eps_v^pc >= 0 with pp_hat(d) = target (0 at or below the committed cap).
template <class T>
inline T cap_dv_inverse(const HSParams& p, double p_p_n, const typename hs_nd<T>::type& pp_hat_target) {
  const double pp_hat_n = std::max(p.p_min, p_p_n + p.a_apex);
  if (pp_hat_target <= pp_hat_n) return T(0.0);
  if (std::abs(1.0 - p.m) > 1.0e-8) {
    const double om     = 1.0 - p.m;
    const double base_n = std::pow(pp_hat_n / p.p_hat_ref, om);
    return (p.beta_cap * p.p_hat_ref / om) * (pow(pp_hat_target / p.p_hat_ref, om) - base_n);
  }
  return p.beta_cap * p.p_hat_ref * log(pp_hat_target / pp_hat_n);
}

// The 1D residual R(q) of the corner modes TS, TC and TSC on the plane p(q) = s3c + k3 q (see above):
//   TS   Phi_s(p, q) - gamma_p_n - D / (3 Ge (1 / c_gam - k3 sin psi_m));
//   TSC  the same with D - 3 Ge d_v (k3 + q / (alpha^2 p_hat)), d_v from the cap law's inverse at
//        p_hat_p = sqrt(q^2 / alpha^2 + p_hat^2);
//   TC   q^2 / alpha^2 + p_hat^2 - (p_p(d_v) + a)^2, d_v = D / (3 Ge (k3 + q / (alpha^2 p_hat))).
// Templated (WP-268 idiom) for the Dual<5> sens pass of solve_rankine_corner; cap_active as in
// eval_regime4_residuals (the sens pass differentiates the active cap branch).
template <class T>
inline T rankine_residual(const HSParams& p, int mode, double s3c,
                          const typename hs_nd<T>::type& q, const typename hs_nd<T>::type& p_tr,
                          const typename hs_nd<T>::type& q_tr, const typename hs_nd<T>::type& k3,
                          const typename hs_nd<T>::type& Ths, const typename hs_nd<T>::type& k1,
                          const typename hs_nd<T>::type& Ge, double gamma_p_n, double p_p_n, double void_ratio,
                          bool cap_active = false) {
  const double kap    = p.Kur_ref / p.Gur_ref;
  const double alpha2 = p.alpha_cap * p.alpha_cap;
  T pv   = s3c + k3 * q;
  T D    = q_tr - q - (3.0 * k3 / kap) * (pv - p_tr);
  T phat = hs_max(p.p_min, pv + p.a_apex);
  if (mode == RK_TS || mode == RK_TSC) {
    T Phi = T(0.0), d1 = T(0.0), d2 = T(0.0);
    phi_shear<T>(p, pv, q, Phi, d1, d2, k3, Ths);
    T sp = T(0.0), e1 = T(0.0), e2 = T(0.0);
    rowe_dilatancy<T>(p, pv, q, void_ratio, sp, e1, e2, k3, Ths);
    T cg = T(0.0), dcx = T(0.0), dcs = T(0.0);
    gamma_factor<T>(k1, T(0.0), sp, cg, dcx, dcs);
    T dv = T(0.0);
    if (mode == RK_TSC) dv = cap_dv_inverse<T>(p, p_p_n, sqrt(q * q / alpha2 + phat * phat));
    T dg = (D - 3.0 * Ge * dv * (k3 + q / (alpha2 * phat))) / (3.0 * Ge * (1.0 / cg - k3 * sp));
    return Phi - gamma_p_n - dg;
  }
  T dv     = D / (3.0 * Ge * (k3 + q / (alpha2 * phat)));
  T pp_new = T(0.0), dpp = T(0.0);
  cap_pp_and_deriv<T>(p, p_p_n, dv, pp_new, dpp, cap_active);
  T pph = pp_new + p.a_apex;
  return q * q / alpha2 + phat * phat - pph * pph;
}

// sens of a root mode (TS, TC, TSC) by the implicit-function theorem on rankine_residual: one Dual<5> pass at the
// converged q, lanes (q, p_tr, q_tr, x, Ge) (x through k3, Theta_sig and k1, as regime4_sens_dual); dq/dtheta =
// -R_theta / R_q, dp/dtheta = k3 dq/dtheta (+ q dk3/dx). Returns false (sens untouched) on a non-finite or zero R_q.
inline bool rankine_sens_dual(const HSParams& p, int mode, double s3c, double q, double p_tr, double q_tr,
                              double k3, double dk3_dx, double Ths, double dThs_dx, double k1, double dk1_dx,
                              double Ge, double gamma_p_n, double p_p_n, double void_ratio, double sens[2][4]) {
  typedef ladruno_dual::Dual<5> D5;
  D5 qv  = D5::variable(q, 0), ptr = D5::variable(p_tr, 1), qtr = D5::variable(q_tr, 2);
  D5 k3d(k3), Thsd(Ths), k1d(k1);
  k3d.d[3] = dk3_dx; Thsd.d[3] = dThs_dx; k1d.d[3] = dk1_dx;
  D5 Ged = D5::variable(Ge, 4);
  D5 R = rankine_residual<D5>(p, mode, s3c, qv, ptr, qtr, k3d, Thsd, k1d, Ged, gamma_p_n, p_p_n, void_ratio, true);
  const double Rq = R.d[0];
  if (!std::isfinite(Rq) || Rq == 0.0) return false;
  double s[2][4];
  for (int c = 0; c < 4; ++c) {
    s[1][c] = -R.d[c + 1] / Rq;
    s[0][c] = k3 * s[1][c];
  }
  s[0][2] += dk3_dx * q;
  for (int r = 0; r < 2; ++r)
    for (int c = 0; c < 4; ++c)
      if (!std::isfinite(s[r][c])) return false;
  for (int r = 0; r < 2; ++r)
    for (int c = 0; c < 4; ++c) sens[r][c] = s[r][c];
  return true;
}

// The corner's bracketed bisection (the design prototype's bisect_root plus a finiteness guard): false when the
// bracket does not change sign.
template <class F>
inline bool rankine_bisect(F f, double lo, double hi, double& root) {
  double flo = f(lo), fhi = f(hi);
  if (!(std::isfinite(flo) && std::isfinite(fhi))) return false;
  if (flo == 0.0) { root = lo; return true; }
  if (fhi == 0.0) { root = hi; return true; }
  if (flo * fhi > 0.0) return false;
  for (int it = 0; it < 200; ++it) {
    const double mid = 0.5 * (lo + hi);
    const double fm  = f(mid);
    if (fm == 0.0 || (hi - lo) <= 1.0e-15 * std::max(1.0, std::abs(hi))) { root = mid; return true; }
    if ((fm > 0.0) == (fhi > 0.0)) { hi = mid; fhi = fm; } else { lo = mid; flo = fm; }
  }
  root = 0.5 * (lo + hi);
  return true;
}

// The Rankine return from the committed state (never compounded on a cone update): (p, q, d gamma_p, p_p) and sens
// rows (p, q) wrt (p_tr, q_tr, x, Ge). Modes in RankineMode order; the first that closes with every multiplier
// >= -kRankineTol and the other surfaces held (committed shear hardening and cap where they are not active) wins.
// Returns false when none closes (the material refuses the step; 0 of 30,071 prototype returns). mode_out: the mode;
// detached_out: true at apex, TF and TFC (p and q both pinned in the meridian plane: the WP-285 tension floor
// applies) and when a root mode's sens pass fails (zero sens, floored instead of a singular tangent).
inline bool solve_rankine_corner(
    const HSParams& p, double s3c, double p_tr, double q_tr,
    double Theta, double dTheta_dx, double k3, double dk3_dx, double Theta_sig, double dTheta_sig_dx,
    double k1, double dk1_dx, double Ke, double Ge, double gamma_p_n, double p_p_n, double void_ratio,
    double& p_out, double& q_out, double& dgam_out, double& pp_out, double sens[2][4],
    int* mode_out = nullptr, bool* detached_out = nullptr) {
  for (int r = 0; r < 2; ++r) for (int c = 0; c < 4; ++c) sens[r][c] = 0.0;
  const double kap     = p.Kur_ref / p.Gur_ref;
  const double a       = p.a_apex;
  const double alpha2  = p.alpha_cap * p.alpha_cap;
  const double tol     = kRankineTol;
  const double s_psi_f = (p.emax > 0.0 && void_ratio >= p.emax && p.sin_psi > 0.0) ? 0.0 : p.sin_psi;
  const double pp_hat_c = p_p_n + a;
  const double cap_bar = tol * std::max(1.0, pp_hat_c * pp_hat_c);

  auto p_of = [&](double q) { return s3c + k3 * q; };
  auto Dq   = [&](double q) { return q_tr - q - (3.0 * k3 / kap) * (p_of(q) - p_tr); };
  auto phat = [&](double q) { return std::max(p.p_min, p_of(q) + a); };
  auto fshear = [&](double q) {
    double Phi = 0.0, d1 = 0.0, d2 = 0.0;
    phi_shear(p, p_of(q), q, Phi, d1, d2, k3, Theta_sig);
    return Phi - gamma_p_n;
  };
  auto fcap_c = [&](double q) {
    const double ph = phat(q);
    return q * q / alpha2 + ph * ph - pp_hat_c * pp_hat_c;
  };
  auto sp_at = [&](double q) {
    double sp = 0.0, d1 = 0.0, d2 = 0.0;
    rowe_dilatancy(p, p_of(q), q, void_ratio, sp, d1, d2, k3, Theta_sig);
    return sp;
  };
  auto dg_shear = [&](double q, double sp, double dv) {
    double cg = 0.0, dcx = 0.0, dcs = 0.0;
    gamma_factor<double>(k1, dk1_dx, sp, cg, dcx, dcs);
    return (Dq(q) - 3.0 * Ge * dv * (k3 + q / (alpha2 * phat(q)))) / (3.0 * Ge * (1.0 / cg - k3 * sp));
  };
  auto dv_cap_at = [&](double q) {
    const double ph = phat(q);
    return cap_dv_inverse<double>(p, p_p_n, std::sqrt(q * q / alpha2 + ph * ph));
  };
  auto res = [&](int m, double q) {
    return rankine_residual<double>(p, m, s3c, q, p_tr, q_tr, k3, Theta_sig, k1, Ge, gamma_p_n, p_p_n, void_ratio);
  };

  const double s3_tr = p_tr - k3 * q_tr;
  const double lam_R = (s3c - s3_tr) / (Ke + 3.0 * Ge * k3 * k3);
  const double q_R   = q_tr - 3.0 * Ge * k3 * lam_R;
  const double den_F = Theta - p.M_c * k3;   // alpha_phi Theta_sig > 0
  const double q_F   = p.M_c * (a + s3c) / den_F;

  int mode = -1;
  double q = 0.0, dgam = 0.0, pp = p_p_n;
  if (q_R <= 0.0) {
    mode = RK_APEX;
  }
  // T0: Rankine alone (lambda_R >= 0: a Rankine-admissible trial, the corner called after a cone return crossed
  // the plane, has no T0 return)
  if (mode < 0) {
    q = q_R;
    if (lam_R >= -tol && fshear(q) <= tol && q <= q_F * (1.0 + 1.0e-12) && fcap_c(q) <= cap_bar) mode = RK_T0;
  }
  // TS: Rankine + shear, root in [0, min(q_R, q_F)]
  if (mode < 0) {
    const double qhi = std::min(q_R, q_F);
    double qr = 0.0;
    auto RS = [&](double qq) { return res(RK_TS, qq); };
    if (RS(qhi) > 0.0 && rankine_bisect(RS, 0.0, qhi, qr)) {
      const double sp  = sp_at(qr);
      const double dg  = dg_shear(qr, sp, 0.0);
      const double lam = (p_of(qr) - p_tr) / Ke - sp * dg;
      if (lam >= -tol && dg >= -tol && fcap_c(qr) <= cap_bar) { mode = RK_TS; q = qr; dgam = dg; }
    }
  }
  // TF: Rankine + failure line
  if (mode < 0 && q_F <= q_R) {
    const double dg  = dg_shear(q_F, s_psi_f, 0.0);
    const double lam = (p_of(q_F) - p_tr) / Ke - s_psi_f * dg;
    if (lam >= -tol && dg >= -tol && fcap_c(q_F) <= cap_bar) { mode = RK_TF; q = q_F; dgam = dg; }
  }
  // TC: Rankine + hardening cap, root in [0, min(q_R, q_F)]
  if (mode < 0) {
    const double qhc = std::min(q_R, q_F);
    double qr = 0.0;
    auto RC = [&](double qq) { return res(RK_TC, qq); };
    if (RC(qhc) > 0.0 && rankine_bisect(RC, 0.0, qhc, qr)) {
      const double dv  = Dq(qr) / (3.0 * Ge * (k3 + qr / (alpha2 * phat(qr))));
      const double lam = (p_of(qr) - p_tr) / Ke + dv;
      if (lam >= -tol && dv >= -tol && fshear(qr) <= tol && qr <= q_F * (1.0 + 1.0e-12)) {
        double dpp = 0.0;
        cap_pp_and_deriv<double>(p, p_p_n, dv, pp, dpp);
        mode = RK_TC; q = qr; dgam = 0.0;
      }
    }
  }
  // TSC: Rankine + shear + hardening cap: scan (0, min(q_F, max(q_R, q_tr))] in 400 steps, bisect the first sign
  // change (the prototype's bracket)
  if (mode < 0) {
    auto RSC = [&](double qq) { return res(RK_TSC, qq); };
    const double Qs   = std::min(q_F, std::max(q_R, q_tr));
    const double step = Qs / 400.0;
    double prev_q = step, prev_v = RSC(prev_q), qr = 0.0;
    bool found = false;
    for (int i = 2; i <= 400; ++i) {
      const double qi = (i == 400) ? Qs : i * step;
      const double vi = RSC(qi);
      if ((prev_v <= 0.0 && 0.0 < vi) || (prev_v >= 0.0 && 0.0 > vi)) {
        found = rankine_bisect(RSC, prev_q, qi, qr);
        break;
      }
      prev_q = qi;
      prev_v = vi;
    }
    if (found) {
      const double dv  = dv_cap_at(qr);
      const double sp  = sp_at(qr);
      const double dg  = dg_shear(qr, sp, dv);
      const double lam = (p_of(qr) - p_tr) / Ke - sp * dg + dv;
      if (lam >= -tol && dg >= -tol && dv >= -tol && qr <= q_F * (1.0 + 1.0e-12)) {
        double dpp = 0.0;
        cap_pp_and_deriv<double>(p, p_p_n, dv, pp, dpp);
        mode = RK_TSC; q = qr; dgam = dg;
      }
    }
  }
  // TFC: Rankine + failure line + hardening cap (a point)
  if (mode < 0) {
    const double dv  = dv_cap_at(q_F);
    const double dg  = dg_shear(q_F, s_psi_f, dv);
    const double lam = (p_of(q_F) - p_tr) / Ke - s_psi_f * dg + dv;
    if (lam >= -tol && dg >= -tol && dv >= -tol) {
      double dpp = 0.0;
      cap_pp_and_deriv<double>(p, p_p_n, dv, pp, dpp);
      mode = RK_TFC; q = q_F; dgam = dg;
    }
  }
  if (mode < 0) return false;

  bool detached = (mode == RK_APEX || mode == RK_TF || mode == RK_TFC);
  if (mode == RK_APEX) {
    p_out = s3c;
    q_out = 0.0;
  } else {
    p_out = p_of(q);
    q_out = q;
  }
  dgam_out = dgam;
  pp_out   = pp;
  if (mode == RK_T0) {
    const double Np     = kap + 3.0 * k3 * k3;
    const double u      = s3c - s3_tr;
    const double dq_dk3 = -3.0 * ((u + k3 * q_tr) * Np - 6.0 * k3 * k3 * u) / (Np * Np);
    sens[0][0] = 1.0 - kap / Np;
    sens[0][1] = kap * k3 / Np;
    sens[1][0] = 3.0 * k3 / Np;
    sens[1][1] = 1.0 - 3.0 * k3 * k3 / Np;
    sens[1][2] = dq_dk3 * dk3_dx;
    sens[0][2] = (q + k3 * dq_dk3) * dk3_dx;
  } else if (mode == RK_TF || mode == RK_TFC) {
    const double dqF_dx = -q_F * (dTheta_dx - p.M_c * dk3_dx) / den_F;
    sens[1][2] = dqF_dx;
    sens[0][2] = dk3_dx * q + k3 * dqF_dx;
  } else if (mode == RK_TS || mode == RK_TC || mode == RK_TSC) {
    if (!rankine_sens_dual(p, mode, s3c, q, p_tr, q_tr, k3, dk3_dx, Theta_sig, dTheta_sig_dx, k1, dk1_dx, Ge,
                           gamma_p_n, p_p_n, void_ratio, sens))
      detached = true;
  }
  if (mode_out) *mode_out = mode;
  if (detached_out) *detached_out = detached;
  return true;
}

// ---------------------------------------------------------------------------
//  Ladruno WP-285 (G14): optional hooks of return_map_3d_comp, used only by the -substep driver
//  (return_map_3d_comp_substep below).
//    s_override   replaces the stiffness scale s_n of the committed stress;
//    ds_deps_ext  d(s)/d(eps_new) of that scale (6, Voigt, engineering shear). Ge (HS: Gur_ref s;
//                 HSsmall: G_sec, with G0 and Gur both proportional to s) is homogeneous of degree 1
//                 in s and Ke is proportional to Ge, so dGe/ds = Ge / s: dGe_deps gains
//                 (Ge / s) ds/deps and C_e the trial-stress term (kappa deps_v m + 2 deps_dev) (x)
//                 that, and the existing composition then returns the exact derivative of the map
//                 with s = s(eps_new), with -cornerSens fd or dual alike.
//  Default-constructed (both null) it is the default map, bit for bit: two null tests, no other
//  arithmetic. Taken by const REFERENCE, never as trailing pointers: WP-260c2 (PR #1233) adds
//  `bool doTangent = true` to this signature, and a pointer argument converts to bool silently, so
//  a call passing a pointer would bind it to doTangent and drop the override. A struct reference
//  does not convert to bool (nor a bool to it): a misbound call fails to compile. Merged order
//  (the merge of origin/ladruno 644e10fcb into wp/285-hs-numerics): (..., C_alg, doTangent,
//  hooks), so a hooks call names doTangent first (the -substep driver passes true).
//    tension_floor  Ladruno WP-285 (G07 floor): true (the default, and the only value the material
//                 and the -substep driver use) adds the 1e-3 C_e tangent floor at a fully detached
//                 tension return; false omits it, the no-floor reference of
//                 tests/ladruno_hs_kernel_check.cpp checks 33 (iv) and 34. Tangent only either way.
//    rankine_mode  Ladruno WP-310 (G05): a testbed probe. When not null and the Rankine plane is active, the map
//                 writes the solve_rankine_corner mode of a Rankine return there (RankineMode), or -1 when a cone
//                 return was kept; nothing otherwise (an elastic return leaves it untouched). Never read.
//    floor_start  Ladruno WP-1368: true = the STEP starts below the pressure floor of a cohesionless point. The
//                 -substep driver projects such a start onto p_min before its first substep, so a substep cannot see
//                 it in its own committed state: the driver passes it on, and every substep keeps the cap frozen at
//                 the mean cut, as the step without -substep does (cap_hardens in return_map_3d_comp).
// ---------------------------------------------------------------------------
struct HSReturnHooks {
  const double* s_override  = nullptr;
  const double* ds_deps_ext = nullptr;
  bool tension_floor        = true;
  int* rankine_mode         = nullptr;
  bool floor_start          = false;
};

// ---------------------------------------------------------------------------
//  Ladruno WP-310 (G17): the plastic strain increment of one return
// ---------------------------------------------------------------------------
//  Every plastic return writes sig_new = sig_tr - C_e(Ke, Ge) : d eps^p with the predictor's own moduli
//  (sig_tr = sig_n + Ke deps_v m + 2 Ge dev(deps); HSsmall: Ge = the increment's secant), so
//    d eps^p = C_e^-1 (sig_tr - sig_new):  normal  pd / (3 Ke) + (d_i - pd) / (2 Ge),  shear  d_i / Ge,
//  d = sig_tr - sig_new, pd = (d0 + d1 + d2) / 3 (incremental, hypoelastic for m > 0; with constant moduli it sums
//  to eps - C_e^-1 (sig - sig_0) exactly). Regime independent: it reads the final stress, not a branch's
//  variables. On shear / failure returns gamma_p's increment equals d e1 - d e2 - d e3 of it, exactly on the
//  triaxial meridians and within 2.52e-4 relative off them (the smoothed k1 of gamma_factor). Writes eps_p_new
//  only.
inline void plastic_strain_accumulate(double Ke, double Ge, const double sig_tr[6], const double sig_new[6],
                                      const double eps_p_n[6], double eps_p_new[6]) {
  double d[6];
  for (int i = 0; i < 6; ++i) d[i] = sig_tr[i] - sig_new[i];
  const double pd = (d[0] + d[1] + d[2]) / 3.0;
  for (int i = 0; i < 3; ++i) eps_p_new[i] = eps_p_n[i] + (pd / (3.0 * Ke) + (d[i] - pd) / (2.0 * Ge));
  for (int i = 3; i < 6; ++i) eps_p_new[i] = eps_p_n[i] + d[i] / Ge;
}

// ---------------------------------------------------------------------------
//  Ladruno WP-1368: a step that starts below the pressure floor
// ---------------------------------------------------------------------------
//  True when the mean cut is the floored apex (p_cut + a = p_min: c = 0) and the step's committed mean stress is under
//  it (a stress-free start). There p = p_min is the stress of the floor, not of the load. A cap that hardens at the
//  cut would balance a load under p_min with a strain of the wrong sign (a heave), without a message. With the frozen
//  cap that load does not converge, which is what the point did before WP-1368. From the first accepted step on
//  p_n >= p_min and the test is false. It reads the committed state only, so the map stays continuous in the strain.
inline bool starts_below_floor(const HSParams& p, double p_cut, double p_start) {
  return p_cut + p.a_apex <= p.p_min * (1.0 + 1.0e-9) && p_start < p_cut - 1.0e-9 * p.p_min;
}

// ---------------------------------------------------------------------------
//  Master 3D Constitutive Return Map (Compression-Positive Mechanics Sign)
// ---------------------------------------------------------------------------
// Ladruno WP-260c2: doTangent = false skips C_alg (left untouched) and nothing else -- the stress, the state and the
// regime are the same bits (the tangent is formed after them and feeds none of them). LadrunoHS -implex reports the
// IMPL-EX tangent, never this one, so its trial passes false.
inline ActiveRegime return_map_3d_comp(
    const HSParams& p,
    const HSState& st_n,
    const double eps_new[6],
    HSState& st_new,
    double C_alg[6][6],
    bool doTangent = true,
    const HSReturnHooks& hooks = HSReturnHooks()) {
  static constexpr double I6_M[6] = {1.0, 1.0, 1.0, 0.0, 0.0, 0.0};

  st_new = st_n;
  double deps[6];
  double norm_deps_sq = 0.0;
  for (int i = 0; i < 6; ++i) {
    if (!std::isfinite(eps_new[i])) {
      return REGIME_REFUSED;
    }
    st_new.eps[i] = eps_new[i];
    deps[i]       = eps_new[i] - st_n.eps[i];
    norm_deps_sq += deps[i] * deps[i];
  }
  // Refuse wild trial strain increments (|deps| > 5.0 = 500% strain in a single step):
  if (norm_deps_sq > 25.0) {
    return REGIME_REFUSED;
  }
  double deps_v = deps[0] + deps[1] + deps[2];

  // Void ratio update (compression-positive: deps_v > 0 decreases void ratio):
  st_new.void_ratio = st_n.void_ratio - (1.0 + st_n.void_ratio) * deps_v;

  // Committed reference stress scale s_n using true 3D minor principal stress factor k3_n:
  double norm_sig_n = 0.0;
  for (int i = 0; i < 6; ++i) norm_sig_n += st_n.sig[i] * st_n.sig[i];
  double s_n = 1.0;
  if (norm_sig_n > 1.0e-24) {
    double p_n = 0.0, q_n = 0.0, x_n = 1.0, Th_n = 1.0, dTh_dx_n = 0.0;
    double k3_n = 1.0 / 3.0, dk3_dx_n = 0.0, Th_sig_n = 1.0, dTh_sig_dx_n = 0.0;
    double dq_dummy[6], dTh_dummy[6];
    invariants_and_lode_grad(p, st_n.sig, p_n, q_n, x_n, Th_n, dq_dummy, dTh_dummy);
    lode_factors_and_derivs(p, x_n, Th_n, dTh_dx_n, k3_n, dk3_dx_n, Th_sig_n, dTh_sig_dx_n);
    double ds_dp = 0.0, ds_dq = 0.0;
    stiffness_scale_and_derivs(p, p_n, q_n, s_n, ds_dp, ds_dq, k3_n);
  } else {
    // Exactly stress-free state: use the same law at sigma = 0 (sigma3_hat = c cot(phi),
    // floored at p_min) instead of s = 1, so the stiffness is continuous at zero stress.
    double ds_dp = 0.0, ds_dq = 0.0;
    stiffness_scale_and_derivs(p, 0.0, 0.0, s_n, ds_dp, ds_dq);
  }
  if (hooks.s_override) s_n = *hooks.s_override;   // Ladruno WP-285 (G14): -substep only

  double Ge = p.Gur_ref * s_n;
  double C_e_alg[6][6];
  double dGe_deps[6];
  hssmall_predictor(
      p, st_n, st_new.eps, s_n, Ge,
      st_new.e_dev, st_new.H_hist, st_new.is_virgin,
      C_e_alg, dGe_deps, &st_new.gamma_hist_max);
  double Ke = (p.Kur_ref / p.Gur_ref) * Ge;
  if (hooks.ds_deps_ext) {
    // Ladruno WP-285 (G14): -substep only. s = s(eps_new) (the modified-Euler mean scale of pass 2):
    // dGe/deps += (Ge / s) ds/deps, d(sig_tr)/deps += (kappa deps_v m + 2 deps_dev) (x) that.
    const double kap = p.Kur_ref / p.Gur_ref;
    const double dd[6] = {deps[0] - deps_v / 3.0, deps[1] - deps_v / 3.0, deps[2] - deps_v / 3.0,
                          0.5 * deps[3], 0.5 * deps[4], 0.5 * deps[5]};
    for (int j = 0; j < 6; ++j) {
      const double g = (Ge / s_n) * hooks.ds_deps_ext[j];
      dGe_deps[j] += g;
      for (int i = 0; i < 6; ++i) C_e_alg[i][j] += (kap * deps_v * I6_M[i] + 2.0 * dd[i]) * g;
    }
  }

  double deps_dev_sig[6] = {
      deps[0] - deps_v / 3.0,
      deps[1] - deps_v / 3.0,
      deps[2] - deps_v / 3.0,
      0.5 * deps[3],
      0.5 * deps[4],
      0.5 * deps[5]
  };
  double sig_tr[6];
  for (int i = 0; i < 6; ++i) {
    sig_tr[i] = st_n.sig[i] + Ke * deps_v * I6_M[i] + 2.0 * Ge * deps_dev_sig[i];
  }

  double p_tr = 0.0, q_tr = 0.0, x_tr = 1.0, Theta = 1.0, dTheta_dx = 0.0;
  double k3 = 1.0 / 3.0, dk3_dx = 0.0, Theta_sig = 1.0, dTheta_sig_dx = 0.0;
  double dq_dsig_tr[6], dTheta_dsig_tr[6], dx_dsig_tr[6];
  invariants_and_lode_grad(p, sig_tr, p_tr, q_tr, x_tr, Theta, dq_dsig_tr, dTheta_dsig_tr, dx_dsig_tr);
  lode_factors_and_derivs(p, x_tr, Theta, dTheta_dx, k3, dk3_dx, Theta_sig, dTheta_sig_dx);
  double k1 = 2.0 / 3.0, dk1_dx = 0.0;
  k1_and_deriv(p, x_tr, k1, dk1_dx);

  // 1. Tension cutoff on the MEAN stress (Surface 4, p >= p_cut = max(p_min - a, -sigma_t)).
  //    By default this is NOT a principal-stress Rankine cutoff (that is -tension rankine, Ladruno WP-310 G05: the
  //    Rankine block before 4.). One case: every trial with p_tr <= p_cut
  //    goes through solve_tension_corner, p = p_cut with q continuous with the cone regimes at
  //    p_hat = max(p_min, p_cut + a), and only while the tension multiplier lambda_t >= 0;
  //    otherwise the cone regimes below return it. Collapsing to q = 0 above the apex was a
  //    stress jump of ~M_c a_apex at p_tr = p_cut that stalled Newton in footing BVPs (WP-210
  //    round 4).
  //    Ladruno WP-285 (G07): this includes the FLOORED apex p_cut = p_min - a (sigma_t >= a - p_min,
  //    and the default whenever c cot phi <= p_min = pMinRatio p_ref, so every c = 0 deck). The
  //    admissible set there is the disc q <= M_c p_min / Theta, not a point. The old case (a)
  //    returned sigma = p_cut I for every such trial with a 1e-3 C_e tangent, booked the tension
  //    strain into gamma_p and never tested lambda_t: the update jumped by O(q_tr) at p_tr = p_cut
  //    for psi > 0 and Newton cycled (the T5 associated Prandtl-strip wall, quirk
  //    WP-285-hs-floored-apex-tension-skips-lambda-t). The tangent is now the consistent one of
  //    solve_tension_corner, floored as below.
  //    Ladruno WP-1368: the cap hardens at the cut, and a cone return below the cut goes to the same corner
  //    (the block before 4.). With a frozen cap the stress jumped at p_tr = p_cut (0.55 kPa on the deck of issue
  //    1368), and a cohesive point kept the strength of its last cap position.
  //    Ladruno WP-285 (G07 floor, owner decision 2026-12-10): in the corner's modes 2 (failure line at p_cut) and
  //    5 (failure line and cap), and in 3 with a frozen cap, q is pinned as well as p, so the consistent tangent
  //    annihilates the meridional plane (along an axisymmetric deviator, e.g. an oedometer, every
  //    strain). Modes 3 and 4 with the hardening cap keep a deviatoric stiffness and get no floor (WP-1368).
  //    At such a FULLY DETACHED point, at the floored apex and above it alike, the tangent
  //    gets 1e-3 * C_e (the old case-(a) floor) added to the consistent one at the end (TANGENT
  //    ONLY: stress, history and regime keep their bits; nothing when !doTangent).
  //    Ladruno WP-285 part 3 (owner decision 2026-12-10: "Floor it: floor mode 0 only where
  //    q_lim = 0, the stress-free c' = 0 point. That keeps the old apex floor as 'keep' said."):
  //    a mode-0 return whose q_lim (solve_tension_corner's own min(q_fail, q_cap)) is exactly 0.0
  //    -- the cap collapsed to the apex at p_cut, c' = 0 and p_p = p_min, q_tr == 0 -- is detached
  //    too. Its consistent tangent 2G I_dev has no bulk stiffness; the floor restores the bulk
  //    part 1e-3 K_e of the pre-G07 apex tangent (the first tangent of a stress-free cohesionless
  //    point). Mode 0 with q_lim > 0 (c' > 0, or a hardened cap) keeps its tangent bit for bit.
  //    Ladruno WP-310 (G05): p_cut = tension_p_cut(p), the same max(p_min - a, -sigma_t) by default. With
  //    -tension rankine and the plane active (rankine_active) p_cut is the floored apex p_min - a alone, this block
  //    keeps only its trials below the apex, and the plane sigma_3 = p - k3 q >= -sigma_t is enforced after the
  //    cone regimes (the Rankine block before 4.).
  const double p_cut = tension_p_cut(p);
  const bool rk = rankine_active(p);    // Ladruno WP-310 (G05)
  const double s3c = -p.sigma_t;
  bool rk_pending = false;              // an elastic trial below the Rankine plane
  ActiveRegime regime = REGIME_ELASTIC;
  double p_new = p_tr, q_new = q_tr;
  double sens[2][4] = {{1.0, 0.0, 0.0, 0.0}, {0.0, 1.0, 0.0, 0.0}};
  bool solved = false;
  bool detached = false;   // WP-285 G07 floor: tension corner mode 2 or 5 (3: frozen cap), or any mode at q_lim == 0
  // The mean-cut return, called for p_tr <= p_cut (below) and for a cone return under the cut (before 4.).
  // A step that starts below the pressure floor of a cohesionless point (starts_below_floor; under -substep the
  // driver passes it as hooks.floor_start) keeps the cap frozen.
  const double p_start = (st_n.sig[0] + st_n.sig[1] + st_n.sig[2]) / 3.0;
  const bool cap_hardens = !hooks.floor_start && !starts_below_floor(p, p_cut, p_start);
  auto take_mean_corner = [&](double lam_tol) {
    double q_t = 0.0, dgam_t = 0.0, pp_t = 0.0, sens_t[2][4], q_lim_t = -1.0;
    int mode_t = -1;
    if (!solve_tension_corner(p, p_cut, p_tr, q_tr, Theta, dTheta_dx, k3, dk3_dx, Theta_sig, dTheta_sig_dx,
                              k1, dk1_dx, Ke, Ge, st_n.gamma_p, st_n.p_p, st_n.void_ratio, q_t, dgam_t, pp_t, sens_t,
                              &mode_t, &q_lim_t, lam_tol, cap_hardens))
      return false;
    p_new = p_cut; q_new = q_t; st_new.gamma_p = st_n.gamma_p + dgam_t; st_new.p_p = pp_t;
    for (int r = 0; r < 2; ++r) for (int c = 0; c < 4; ++c) sens[r][c] = sens_t[r][c];
    regime   = REGIME_TENSION;
    solved   = true;
    detached = mode_t == 2 || mode_t == 5 || (mode_t == 3 && !cap_hardens) || q_lim_t == 0.0;
    return true;
  };
  // Ladruno WP-310 (G13): at phi = 0 the tension block is p = p_cut = -sigma_t with q from solve_phi0_q (p row of
  // sens 0); detached (the G07 floor) in its failure mode 2, where q is pinned too. Handed to step 4 like every regime.
  if (p.phi0 && p_tr <= p_cut) {
    double q_t = 0.0, dgam_t = 0.0, sq[4];
    int mode_t = 0;
    solve_phi0_q(p, q_tr, Theta, dTheta_dx, k3, dk3_dx, Theta_sig, dTheta_sig_dx, k1, dk1_dx, Ge, st_n.gamma_p,
                 q_t, dgam_t, sq, &mode_t);
    p_new = p_cut; q_new = q_t; st_new.gamma_p = st_n.gamma_p + dgam_t;
    for (int c = 0; c < 4; ++c) { sens[0][c] = 0.0; sens[1][c] = sq[c]; }
    regime   = REGIME_TENSION;
    solved   = true;
    detached = (mode_t == 2);
  } else if (p_tr <= p_cut) {
    take_mean_corner(0.0);
  }

  // 2. Evaluate trial yield functions at (p_tr, q_tr, x_tr):
  // Ladruno WP-310 (G13): at phi = 0 the failure function is Theta q - qf0 and there is no cap (f_cap < 0).
  double q_tilde_tr = Theta * q_tr;
  double p_hat_tr   = p_tr + p.a_apex;
  double f_fail_tr  = p.phi0 ? q_tilde_tr - p.qf0 : q_tilde_tr - p.M_c * p_hat_tr;
  double f_shear_tr = 1.0;
  if (f_fail_tr < 0.0) {
    double Phi_s_tr = 0.0, dPhi_dp = 0.0, dPhi_dq = 0.0;
    phi_shear(p, p_tr, q_tr, Phi_s_tr, dPhi_dp, dPhi_dq, k3, Theta_sig);
    f_shear_tr = Phi_s_tr - st_n.gamma_p;
  }

  double pp_hat_n = st_n.p_p + p.a_apex;
  double f_cap_tr = p.phi0 ? -1.0
                           : (q_tr * q_tr) / (p.alpha_cap * p.alpha_cap) + p_hat_tr * p_hat_tr - pp_hat_n * pp_hat_n;

  // Nil-step shortcut: a zero strain increment returns the committed stress as elastic, whatever
  // the trial yield functions say (the tension cutoff above runs first). WP-282 G06: off in the
  // strength-reduction mode (p.zero_step_return), where a committed stress that the reduced
  // strength made inadmissible must be returned at the next step, also at deps = 0.
  if (!solved && ((norm_deps_sq <= 1.0e-30 && !p.zero_step_return) ||
      (f_shear_tr <= 1.0e-12 && f_fail_tr <= 1.0e-12 && f_cap_tr <= 1.0e-10))) {
    // Ladruno WP-310 (G05): in Rankine mode the elastic exit also needs sigma_3 >= -sigma_t. A trial inside the
    // cone and the cap but below the plane goes straight to the Rankine block (solved = true only skips the cone
    // regimes, which would return it unchanged).
    if (!(rk && p_tr - k3 * q_tr < s3c - rankine_tol(s3c, q_tr))) {
      for (int i = 0; i < 6; ++i) {
        st_new.sig[i] = sig_tr[i];
        if (doTangent)
          for (int j = 0; j < 6; ++j) {
            C_alg[i][j] = C_e_alg[i][j];
          }
      }
      return REGIME_ELASTIC;
    }
    rk_pending = true;
    solved = true;
  }

  // Ladruno WP-310 (G13): phi = 0, a plastic trial above the cut: p = p_tr (psi_m = 0, no cap, no p dependence) and q
  // from solve_phi0_q, regime 1 (shear root) or 2 (failure line); handed to step 4 like every regime. Mode 0 cannot
  // occur here (the elastic exit above took R(q_tr) <= 0 inside the line); it would return the trial (sens = I).
  if (!solved && p.phi0) {
    double q_s = 0.0, dgam_s = 0.0, sq[4];
    int mode_s = 0;
    solve_phi0_q(p, q_tr, Theta, dTheta_dx, k3, dk3_dx, Theta_sig, dTheta_sig_dx, k1, dk1_dx, Ge, st_n.gamma_p,
                 q_s, dgam_s, sq, &mode_s);
    p_new = p_tr; q_new = q_s; st_new.gamma_p = st_n.gamma_p + dgam_s;
    for (int c = 0; c < 4; ++c) { sens[0][c] = (c == 0) ? 1.0 : 0.0; sens[1][c] = sq[c]; }
    regime = (mode_s == 2) ? REGIME_FAILURE : (mode_s == 1 ? REGIME_SHEAR : REGIME_ELASTIC);
    solved = true;
  }

  // 3. Koiter Active-Set Selection & Return Map in (p, q):
  double alpha2 = p.alpha_cap * p.alpha_cap;
  // Ladruno WP-1264: a failure return (regime 2) that fits the cap but lies outside the shear surface. It is kept and
  // used only when no other active set closes.
  bool   has_last2 = false;
  double p_l2 = 0.0, q_l2 = 0.0, dg_l2 = 0.0, sens_l2[2][4] = {{0.0}};

  // Note: e_max dilatancy cutoff is intentionally gated on the committed void ratio
  // st_n.void_ratio so that the step return map remains C^1-smooth with respect to
  // trial volumetric strain during global Newton-Raphson iterations.
  if (!solved && (f_shear_tr > 1.0e-12 || f_fail_tr > 1.0e-12)) {
    double p1 = 0.0, q1 = 0.0, dgam1 = 0.0, sens1[2][4];
    if (solve_regime1_shear(p, p_tr, q_tr, Theta, k3, dk3_dx, Theta_sig, dTheta_sig_dx,
                            k1, dk1_dx, Ke, Ge, st_n.gamma_p, st_n.void_ratio,
                            p1, q1, dgam1, sens1)) {
      double fc1 = (q1 * q1) / alpha2 + (p1 + p.a_apex) * (p1 + p.a_apex) - pp_hat_n * pp_hat_n;
      if (fc1 <= 1.0e-8) {
        p_new = p1; q_new = q1; st_new.gamma_p = st_n.gamma_p + dgam1;
        for (int r = 0; r < 2; ++r) for (int c = 0; c < 4; ++c) sens[r][c] = sens1[r][c];
        regime = REGIME_SHEAR;
        solved = true;
      }
    }
    if (!solved) {
      double p2 = 0.0, q2 = 0.0, dgam2 = 0.0, sens2[2][4];
      if (solve_regime2_failure(p, p_tr, q_tr, Theta, dTheta_dx, k1, dk1_dx, Ke, Ge, st_n.void_ratio,
                                p2, q2, dgam2, sens2)) {
        double fc2 = (q2 * q2) / alpha2 + (p2 + p.a_apex) * (p2 + p.a_apex) - pp_hat_n * pp_hat_n;
        // Ladruno WP-1264 (#1264): the failure return is admissible only inside the shear surface too,
        // Phi_s(p2, q2) <= gamma_p + dgam2. Without a cap that is the same as "regime 1 has no root", so the test was
        // missing and never showed. With the cap, psi > 0 gives p2 < p1: the regime-1 root can violate the cap while
        // (p2, q2) fits it but lies outside the shear surface. The return is then on the shear+cap corner (or on the
        // failure+cap corner or the cap). At the switch Phi_s = gamma_p the two returns coincide.
        double Phi2 = 0.0, dPhi2_dp = 0.0, dPhi2_dq = 0.0;
        phi_shear(p, p2, q2, Phi2, dPhi2_dp, dPhi2_dq, k3, Theta_sig);
        const bool shear_ok = Phi2 <= st_n.gamma_p + dgam2 + HSParams::kShearAdmTol;
        if (fc2 <= 1.0e-8 && shear_ok) {
          p_new = p2; q_new = q2; st_new.gamma_p = st_n.gamma_p + dgam2;
          for (int r = 0; r < 2; ++r) for (int c = 0; c < 4; ++c) sens[r][c] = sens2[r][c];
          regime = REGIME_FAILURE;
          solved = true;
        } else if (fc2 <= 1.0e-8) {
          has_last2 = true; p_l2 = p2; q_l2 = q2; dg_l2 = dgam2;
          for (int r = 0; r < 2; ++r) for (int c = 0; c < 4; ++c) sens_l2[r][c] = sens2[r][c];
        }
      }
    }
  }

  if (!solved && f_cap_tr > 1.0e-10) {
    double p3 = 0.0, q3 = 0.0, pp3 = 0.0, sens3[2][4];
    if (solve_regime3_cap(p, p_tr, q_tr, Theta, dTheta_dx, Ke, Ge, st_n.p_p,
                          p3, q3, pp3, sens3)) {
      double q_tilde3 = Theta * q3;
      double ff3      = q_tilde3 - p.M_c * (p3 + p.a_apex);
      double fs3      = 1.0;
      if (ff3 < 0.0) {
        double Phi3 = 0.0, d1 = 0.0, d2 = 0.0;
        phi_shear(p, p3, q3, Phi3, d1, d2, k3, Theta_sig);
        fs3 = Phi3 - st_n.gamma_p;
      }
      if (fs3 <= 1.0e-13 && ff3 <= 1.0e-13) {
        p_new = p3; q_new = q3; st_new.p_p = pp3;
        for (int r = 0; r < 2; ++r) for (int c = 0; c < 4; ++c) sens[r][c] = sens3[r][c];
        regime = REGIME_CAP;
        solved = true;
      }
    }
  }

  if (!solved) {
    double p4 = 0.0, q4 = 0.0, dgam4 = 0.0, pp4 = 0.0, sens4[2][4];
    if (solve_regime4_corner(p, p_tr, q_tr, Theta, dTheta_dx, k3, dk3_dx, Theta_sig, dTheta_sig_dx, k1, dk1_dx,
                             Ke, Ge, st_n.gamma_p, st_n.p_p, st_n.void_ratio,
                             false, p4, q4, dgam4, pp4, sens4)) {
      p_new = p4; q_new = q4; st_new.gamma_p = st_n.gamma_p + dgam4; st_new.p_p = pp4;
      for (int r = 0; r < 2; ++r) for (int c = 0; c < 4; ++c) sens[r][c] = sens4[r][c];
      regime = REGIME_SHEAR_CAP;
      solved = true;
    } else if (solve_regime4_corner(p, p_tr, q_tr, Theta, dTheta_dx, k3, dk3_dx, Theta_sig, dTheta_sig_dx, k1, dk1_dx,
                                    Ke, Ge, st_n.gamma_p, st_n.p_p, st_n.void_ratio,
                                    true, p4, q4, dgam4, pp4, sens4)) {
      p_new = p4; q_new = q4; st_new.gamma_p = st_n.gamma_p + dgam4; st_new.p_p = pp4;
      for (int r = 0; r < 2; ++r) for (int c = 0; c < 4; ++c) sens[r][c] = sens4[r][c];
      regime = REGIME_FAILURE_CAP;
      solved = true;
    }
  }

  // Ladruno WP-1368: p >= p_cut in every regime. With p_tr > p_cut the cap's compaction can still carry the return below
  // the cut (regimes 3-5; regimes 1 and 2 under a contractant psi), and at the floored apex the cone regimes can
  // have no solution at all: both go to the mean corner, from the committed state. Its lambda_t is then >= 0 up to
  // round-off (at lambda_t = 0 the corner and the cone return are the same point, so the stress is continuous in the
  // strain). A corner that refuses keeps a cone return within round-off of the cut and refuses the step otherwise.
  if (!rk && !p.phi0 && cap_hardens && regime != REGIME_TENSION && (!solved || p_new < p_cut)) {
    if (!take_mean_corner(1.0e-14 * std::max(p.p_ref, std::max(std::abs(p_tr), q_tr)) / Ke) &&
        solved && p_new < p_cut - 1.0e-12 * p.p_ref)
      return REGIME_REFUSED;
  }

  // Ladruno WP-1264: the last resort. No active set closes, and the failure return of before WP-1264 stays the answer
  // (owner decision 2026-12-23). The floor p_min on the minor stress is the cause: at the cut it makes sin psi_m of the
  // shear rule smaller than sin psi even on the failure line. The shear branch then ends at the cut, and the mean
  // corner, which flows with sin psi on that line, refuses it. This needs c = 0 or nearly so (p_ref 100 kPa: none seen
  // above c = 0.5 kPa). It happens next to the floored apex (p_hat of a few p_min) and also from ANY stress, in a step
  // that unloads the point to the cut: 0.1 % of random steps of up to 1e-3, half of them more than 10 kPa off.
  // It comes after the hand-over above, because the mean cut goes first where it has a return, also for p_tr > p_cut;
  // and it may not lie below the cut, because p >= p_cut holds in every regime since WP-1368.
  if (!solved && has_last2 && (rk || p.phi0 || !cap_hardens || p_l2 >= p_cut - 1.0e-12 * p.p_ref)) {
    p_new = p_l2; q_new = q_l2; st_new.gamma_p = st_n.gamma_p + dg_l2;
    for (int r = 0; r < 2; ++r) for (int c = 0; c < 4; ++c) sens[r][c] = sens_l2[r][c];
    regime = REGIME_FAILURE;
    solved = true;
  }

  // Ladruno WP-310 (G05): the Rankine plane sigma_3 = p - k3 q >= s3c, cone first. A cone or cap return (regimes
  // 1-5) is kept when it satisfies the plane (its Lode angle is the trial's, so k3 is); otherwise -- an elastic trial
  // below the plane, a floored-apex tension return, a refused cone, or a cone return across the plane --
  // solve_rankine_corner returns from the committed state, regime TENSION, or the step is refused. Trying the corner
  // first on trials below the plane gave spurious corner solutions on shear paths (stress jumps of 26-45 kPa in one
  // 2e-6 strain increment; the return is non-unique): quirk WP-310-hs-rankine-corner-first-is-non-unique.
  if (rk) {
    const bool cone_ok = solved && !rk_pending && regime != REGIME_TENSION &&
                         p_new - k3 * q_new >= s3c - rankine_tol(s3c, q_new);
    if (cone_ok) {
      if (hooks.rankine_mode) *hooks.rankine_mode = -1;
    } else {
      double p_r = 0.0, q_r = 0.0, dgam_r = 0.0, pp_r = 0.0, sens_r[2][4];
      int mode_r = -1;
      bool det_r = false;
      if (!solve_rankine_corner(p, s3c, p_tr, q_tr, Theta, dTheta_dx, k3, dk3_dx, Theta_sig, dTheta_sig_dx,
                                k1, dk1_dx, Ke, Ge, st_n.gamma_p, st_n.p_p, st_n.void_ratio,
                                p_r, q_r, dgam_r, pp_r, sens_r, &mode_r, &det_r)) {
        return REGIME_REFUSED;
      }
      p_new = p_r; q_new = q_r; st_new.gamma_p = st_n.gamma_p + dgam_r; st_new.p_p = pp_r;
      for (int r = 0; r < 2; ++r) for (int c = 0; c < 4; ++c) sens[r][c] = sens_r[r][c];
      regime   = REGIME_TENSION;
      solved   = true;
      detached = det_r;
      if (hooks.rankine_mode) *hooks.rankine_mode = mode_r;
    }
  }

  if (!solved) {
    return REGIME_REFUSED;
  }

  // 4. Reconstruct 3D stress tensor & 6x6 Consistent Algorithmic Tangent:
  double s_tr[6];
  for (int i = 0; i < 6; ++i) s_tr[i] = sig_tr[i] - p_tr * I6_M[i];

  if (q_tr > 1.0e-12) {
    double scale_q = q_new / q_tr;
    double n_s[6];
    for (int i = 0; i < 6; ++i) {
      st_new.sig[i] = p_new * I6_M[i] + scale_q * s_tr[i];
      n_s[i]        = s_tr[i] / q_tr;
    }
    plastic_strain_accumulate(Ke, Ge, sig_tr, st_new.sig, st_n.eps_p, st_new.eps_p);   // WP-310 (G17)
    if (!doTangent) return regime;                 // WP-260c2

    double grad_p[6], grad_q[6];
    for (int j = 0; j < 6; ++j) {
      double dp_tr_j = I6_M[j] / 3.0;
      grad_p[j] = sens[0][0] * dp_tr_j + sens[0][1] * dq_dsig_tr[j] + sens[0][2] * dx_dsig_tr[j];
      grad_q[j] = sens[1][0] * dp_tr_j + sens[1][1] * dq_dsig_tr[j] + sens[1][2] * dx_dsig_tr[j];
    }

    double dsig_dsig_tr[6][6];
    for (int i = 0; i < 6; ++i) {
      for (int j = 0; j < 6; ++j) {
        double i_dev_ij = ((i == j) ? 1.0 : 0.0) - (I6_M[i] * I6_M[j]) / 3.0;
        dsig_dsig_tr[i][j] = I6_M[i] * grad_p[j]
                           + n_s[i]  * grad_q[j]
                           + scale_q * (i_dev_ij - n_s[i] * dq_dsig_tr[j]);
      }
    }

    for (int i = 0; i < 6; ++i) {
      for (int j = 0; j < 6; ++j) {
        double sum = 0.0;
        for (int k = 0; k < 6; ++k) sum += dsig_dsig_tr[i][k] * C_e_alg[k][j];
        C_alg[i][j] = sum
                    + sens[0][3] * I6_M[i] * dGe_deps[j]
                    + sens[1][3] * n_s[i]  * dGe_deps[j];
      }
    }
  } else {
    // Isotropic trial state (q_tr ~ 0; in practice the cap regime under isotropic
    // compression). The radial map s = (q/q_tr) s_tr has the finite limit
    // q/q_tr -> dq/dq_tr = sens[1][1] (cap: p_hat / (p_hat + c_q deps_v^pc), in (0, 1]),
    // so the deviatoric block of d(sigma)/d(sigma_tr) is sens[1][1] * I_dev. Dropping it
    // (as before) gave a rank-1 volumetric tangent with ZERO shear stiffness, i.e. a
    // singular element matrix at the start of every isotropic (CIU/CID) consolidation.
    double scale_q = std::max(0.0, std::min(1.0, sens[1][1]));
    for (int i = 0; i < 6; ++i) st_new.sig[i] = p_new * I6_M[i] + scale_q * s_tr[i];
    plastic_strain_accumulate(Ke, Ge, sig_tr, st_new.sig, st_n.eps_p, st_new.eps_p);   // WP-310 (G17)
    if (!doTangent) return regime;                 // WP-260c2
    // Ladruno WP-285 (G15, issue 1201): TANGENT-ONLY scale; the stress above keeps scale_q, so
    // stress, history and regime are the same bits. sens[1][1] is the cap-only limit, right
    // while the shear surface stays inactive for small q > 0 (committed gamma_p > 0). At a
    // gamma_p-virgin state (committed gamma_p <= 1e-12, the q_tr guard's threshold; NOT
    // HSState::is_virgin, the HSsmall flag) Phi_s(p, q) - gamma_p_n = Phi_s > 0 for every q > 0,
    // so any deviatoric perturbation activates shear and the one-sided limit q_tr -> 0+ is the
    // shear+cap (regime 4) return at s_psim = 0, k_cap -> 0, dp/dq_tr -> 0. Its shear compliance
    // adds in series with the cap one:
    //   1/r_sc = 1/r_cap + A,  A = 3 Ge c_hyp0 Theta_sig / (s c_gam),
    //   c_hyp0 = max(0, 2/Ei - 2/Eur) (phi_shear's hyperbola slope at r = 0), c_gam = 3 k1
    //   (gamma_factor at s_psim = 0), s = the stiffness scale at (p_new, q = 0).
    // Theta_sig / (3 k1) depends on the Lode angle of the perturbation (1/2 TXC, 2/3 pure shear
    // MC, 1 TXE): the point is NOT differentiable, and off x = +-1 the one-sided limit is not even
    // linear (an O(1) shear-normal Lode coupling no isotropic tangent can carry). Theta_sig and
    // k1 here are at the trial Lode angle, which invariants_and_lode_grad resolves at q < 1e-12
    // to x = +1 (TXC): the limit along TXC is exact, every other direction is closer than the
    // cap-only scale (quirk WP-285-hs-isotropic-tangent-is-a-directional-limit). Computed after
    // the stress write and below WP-260c2's tangent-off return, which skips it.
    double scale_t = scale_q;
    if (regime == REGIME_CAP && st_n.gamma_p <= 1.0e-12) {
      double s_v = 1.0, ds_dp_v = 0.0, ds_dq_v = 0.0;
      stiffness_scale_and_derivs(p, p_new, 0.0, s_v, ds_dp_v, ds_dq_v);
      double c_gam = 0.0, dc_dx_v = 0.0, dc_ds_v = 0.0;
      gamma_factor<double>(k1, dk1_dx, 0.0, c_gam, dc_dx_v, dc_ds_v);
      double c_hyp0 = std::max(0.0, 2.0 / p.Ei_ref - 2.0 / p.Eur_ref);
      double a_sh = 3.0 * Ge * c_hyp0 * Theta_sig / (s_v * c_gam);
      scale_t = std::max(0.0, std::min(1.0, sens[1][1] / (1.0 + a_sh * sens[1][1])));
    } else if (p.phi0 && regime == REGIME_TENSION && st_n.gamma_p <= 1.0e-12) {
      // Ladruno WP-310 (G13, owner decision Q1(a) 2026-12-12): the same one-sided limit for the phi = 0 tension
      // block, TANGENT ONLY. There p is pinned at the cut and q comes from solve_phi0_q, whose mode at an isotropic
      // trial followed the round-off of q_tr: q_tr == 0 gave mode 0 (scale 1), q_tr ~ 1e-15 gave mode 1
      // (scale 1/(1 + A)), so the tangent of an exactly isotropic step and of one whose strain is 1 ulp off
      // differed by 1 vs 0.5517 (deck SU). At a gamma_p-virgin state any q > 0 activates shear, so the one-sided
      // limit q_tr -> 0+ along TXC is the shear return at s_psim = 0 from q = 0: dq/dq_tr = 1/(1 + A),
      // A = 3 Ge c_hyp0 Theta_sig / c_gam (s = 1 at phi = 0), whatever mode the solver took. The phi > 0 tension
      // corner has the same round-off dependence; it is left as it is (it would move default bits).
      double c_gam = 0.0, dc_dx_v = 0.0, dc_ds_v = 0.0;
      gamma_factor<double>(k1, dk1_dx, 0.0, c_gam, dc_dx_v, dc_ds_v);
      double c_hyp0 = std::max(0.0, 2.0 / p.Ei_ref - 2.0 / p.Eur_ref);
      double a_sh = 3.0 * Ge * c_hyp0 * Theta_sig / c_gam;
      scale_t = 1.0 / (1.0 + a_sh);
    }
    double grad_p[6];
    for (int j = 0; j < 6; ++j) grad_p[j] = sens[0][0] * (I6_M[j] / 3.0);
    double dsig_dsig_tr[6][6];
    for (int i = 0; i < 6; ++i) {
      for (int j = 0; j < 6; ++j) {
        double i_dev_ij = ((i == j) ? 1.0 : 0.0) - (I6_M[i] * I6_M[j]) / 3.0;
        dsig_dsig_tr[i][j] = I6_M[i] * grad_p[j] + scale_t * i_dev_ij;
      }
    }
    for (int i = 0; i < 6; ++i) {
      for (int j = 0; j < 6; ++j) {
        double sum = 0.0;
        for (int k = 0; k < 6; ++k) sum += dsig_dsig_tr[i][k] * C_e_alg[k][j];
        C_alg[i][j] = sum + sens[0][3] * I6_M[i] * dGe_deps[j];
      }
    }
  }

  // Ladruno WP-285 (G07 floor, owner decision 2026-12-10: "keep a 1e-3*C_e tangent floor at a
  // fully detached tension point ... Only the tangent changes"): C_alg = C_consistent + 1e-3 C_e at
  // a tension-corner return in mode 2 or 5, and (WP-285 part 3, owner decision 2026-12-10) in any mode
  // at q_lim == 0, the stress-free c' = 0 point (see 1.); where the consistent tangent vanishes this
  // is the pre-G07 case-(a) apex tangent bit for bit, and at the mode-0 point its bulk part
  // 1e-3 K_e is restored. Both branches above returned already when !doTangent.
  // HSReturnHooks::tension_floor = false is the no-floor reference of kernel_check checks 33 and 34 only.
  if (detached && hooks.tension_floor) {
    for (int i = 0; i < 6; ++i)
      for (int j = 0; j < 6; ++j) C_alg[i][j] += 1.0e-3 * C_e_alg[i][j];
  }

  return regime;
}

// ---------------------------------------------------------------------------
//  Ladruno WP-285 (G14): the stiffness scale s(sigma) and its gradient ds/dsigma
// ---------------------------------------------------------------------------
//  The same calls, in the same order, as return_map_3d_comp's committed-stress block, so s is
//  bitwise the kernel's s_n for the same stress (kernel_check's zero-increment and first-pass
//  identity gates assert it). grad (6, Voigt) has invariants_and_lode_grad's convention, the
//  derivative by the Voigt stress entry (dq[3] = 3 s3 / q):
//    grad = ds/dp m / 3 + ds/dq dq/dsig + ds/dk3 dk3/dx dx/dsig,
//  and 0 at the exactly stress-free state (the p_min floor, flat there).
inline double stiffness_scale_at(const HSParams& p, const double sig[6], double grad[6]) {
  static constexpr double I6_M[6] = {1.0, 1.0, 1.0, 0.0, 0.0, 0.0};
  double norm_sig = 0.0;
  for (int i = 0; i < 6; ++i) norm_sig += sig[i] * sig[i];
  double s = 1.0;
  for (int i = 0; i < 6; ++i) grad[i] = 0.0;
  if (norm_sig > 1.0e-24) {
    double p_m = 0.0, q = 0.0, x = 1.0, Th = 1.0, dTh_dx = 0.0;
    double k3 = 1.0 / 3.0, dk3_dx = 0.0, Th_sig = 1.0, dTh_sig_dx = 0.0;
    double dq[6], dTh[6], dx[6];
    invariants_and_lode_grad(p, sig, p_m, q, x, Th, dq, dTh, dx);
    lode_factors_and_derivs(p, x, Th, dTh_dx, k3, dk3_dx, Th_sig, dTh_sig_dx);
    double ds_dp = 0.0, ds_dq = 0.0, ds_dk3 = 0.0;
    stiffness_scale_and_derivs(p, p_m, q, s, ds_dp, ds_dq, k3, &ds_dk3);
    for (int i = 0; i < 6; ++i)
      grad[i] = ds_dp * I6_M[i] / 3.0 + ds_dq * dq[i] + ds_dk3 * dk3_dx * dx[i];
  } else {
    double ds_dp = 0.0, ds_dq = 0.0;
    stiffness_scale_and_derivs(p, 0.0, 0.0, s, ds_dp, ds_dq);
  }
  return s;
}

// ---------------------------------------------------------------------------
//  Ladruno WP-310 (G17): read-only state measures (LadrunoHS responses 23-25)
// ---------------------------------------------------------------------------
//  Pure functions of a stress (compression positive) and the parameters in use (after setParameter / Msf); they
//  write only `out`. tests/ladruno_hs_reference.py mirrors them and kernel_check (exit 31) tests them, so the
//  material reports the code that is checked. Guarded, not assumed: finalize refuses phi < 0 and leaves alpha_cap > 0
//  (calibrated or given) for phi > 0, so the NaN arms are unreachable today. Ladruno WP-310 (G13): phi = 0 has its own
//  arms (HSParams::phi0): q / q_f = Theta_sig q / qf0, tau_rel = (s_1 - s_3) / (2c), phi_m = psi_m = 0; capState
//  [0, 0, 0] (no cap).

//  out = [q / q_f, tau_rel, phi_m (deg), psi_m (deg)]:
//    q / q_f = Theta(x) q / (M_c max(p_min, p + a)): 1 on the kernel's failure surface, either -lodeShape;
//    tau_rel = (s_1 - s_3) / (sin phi max(s_1 + s_3 + 2a, 2 p_min)) from the exact principal stresses (sym_eigen_3x3):
//              sin phi_m / sin phi with sin phi_m = (s_1 - s_3) / (s_1 + s_3 + 2 c cot phi) (PLAXIS 2015 Eq. 6.13 per
//              the validation inventory; = PLAXIS Output's relative shear stress as recalled, not verified);
//    phi_m   = asin(min(1, tau_rel sin phi));
//    psi_m   = asin(s_psim), s_psim the dilatancy rule in force (rowe_dilatancy at this (p, q, x) and void ratio).
inline void mobilisation_measures(const HSParams& p, const double sig[6], double void_ratio, double out[4]) {
  if (p.phi0) {   // Ladruno WP-310 (G13)
    double p_m = 0.0, q = 0.0, x = 1.0, Th = 1.0, dTh_dx = 0.0;
    double k3 = 1.0 / 3.0, dk3_dx = 0.0, Th_sig = 1.0, dTh_sig_dx = 0.0;
    double dq[6], dTh[6];
    invariants_and_lode_grad(p, sig, p_m, q, x, Th, dq, dTh);
    lode_factors_and_derivs(p, x, Th, dTh_dx, k3, dk3_dx, Th_sig, dTh_sig_dx);
    out[0] = (Th_sig * q) / p.qf0;
    const double A[3][3] = {{sig[0], sig[3], sig[5]}, {sig[3], sig[1], sig[4]}, {sig[5], sig[4], sig[2]}};
    double l[3], V[3][3];
    sym_eigen_3x3(A, l, V);
    out[1] = (l[2] - l[0]) / (2.0 * p.c);
    out[2] = 0.0;
    out[3] = 0.0;
    return;
  }
  if (!(p.M_c > 0.0) || !(p.sin_phi > 0.0)) {
    for (int i = 0; i < 4; ++i) out[i] = std::numeric_limits<double>::quiet_NaN();
    return;
  }
  double p_m = 0.0, q = 0.0, x = 1.0, Th = 1.0, dTh_dx = 0.0;
  double k3 = 1.0 / 3.0, dk3_dx = 0.0, Th_sig = 1.0, dTh_sig_dx = 0.0;
  double dq[6], dTh[6];
  invariants_and_lode_grad(p, sig, p_m, q, x, Th, dq, dTh);
  lode_factors_and_derivs(p, x, Th, dTh_dx, k3, dk3_dx, Th_sig, dTh_sig_dx);
  out[0] = (Th * q) / (p.M_c * std::max(p.p_min, p_m + p.a_apex));
  const double A[3][3] = {{sig[0], sig[3], sig[5]}, {sig[3], sig[1], sig[4]}, {sig[5], sig[4], sig[2]}};
  double l[3], V[3][3];
  sym_eigen_3x3(A, l, V);   // ascending: l[2] = s_1, l[0] = s_3
  out[1] = (l[2] - l[0]) / (p.sin_phi * std::max(l[2] + l[0] + 2.0 * p.a_apex, 2.0 * p.p_min));
  out[2] = std::asin(std::min(1.0, out[1] * p.sin_phi)) * (180.0 / kPi);
  double s_psim = 0.0, d1 = 0.0, d2 = 0.0;
  rowe_dilatancy<double>(p, p_m, q, void_ratio, s_psim, d1, d2, k3, Th_sig);
  out[3] = std::asin(std::max(-1.0, std::min(1.0, s_psim))) * (180.0 / kPi);
}

//  out = [p_eq, p_p, OCR_iso]: p_eq = sqrt(p_hat^2 + (q / alpha)^2) - a, p_hat = max(p_min, p + a), operation for
//  operation as initialize_state_from_stress (f_cap = 0 <=> p_eq = p_p); OCR_iso = p_p / max(p_eq, p_min) (owner
//  question Q3: the PLAXIS-like ratio of unshifted pressures; 1 on the cap). The cap is the kernel's: circular in
//  the deviatoric plane (von Mises q) and centred at -a (PLAXIS uses q~ and no shift: a Known Difference).
inline void cap_state_measures(const HSParams& p, const double sig[6], double p_p, double out[3]) {
  if (p.phi0) {   // Ladruno WP-310 (G13): no cap
    for (int i = 0; i < 3; ++i) out[i] = 0.0;
    return;
  }
  if (!(p.alpha_cap > 0.0)) {
    for (int i = 0; i < 3; ++i) out[i] = std::numeric_limits<double>::quiet_NaN();
    return;
  }
  double p_m = 0.0, q = 0.0, x = 1.0, Th = 1.0;
  double dq[6], dTh[6];
  invariants_and_lode_grad(p, sig, p_m, q, x, Th, dq, dTh);
  const double p_hat = std::max(p.p_min, p_m + p.a_apex);
  const double p_eq  = std::sqrt(p_hat * p_hat + (q / p.alpha_cap) * (q / p.alpha_cap)) - p.a_apex;
  out[0] = p_eq;
  out[1] = p_p;
  out[2] = p_p / std::max(p_eq, p.p_min);
}

//  out = [Eur, Gur, G0, G_sec, G_tan] at the committed stress sig_n (s = stiffness_scale_at: bitwise the s_n of the
//  next step) and the history of st: Eur = Eur_ref s, Gur = Gur_ref s; HSsmall active (G0_ref > Gur_ref):
//  G0 = G0_ref s, G_sec = phi(g) / g clamped to [Gur, G0] (G0 at g ~ 0) and G_tan = phi'(g), g = sqrt(2 H:H),
//  c_h = 0.385 / (m_fac gamma07_k()), m_fac 1 virgin else 2 (Benz 2007; the zero-increment branch of the material's
//  G_sec / G_tan responses); otherwise G0 = G_sec = G_tan = Gur. Virgin backbone: G0 / (1 + 0.385 g / g07) and
//  G0 / (1 + 0.385 g / g07)^2.
inline void current_moduli(const HSParams& p, const double sig_n[6], const HSState& st, double out[5]) {
  double grad[6];
  const double s   = stiffness_scale_at(p, sig_n, grad);
  const double Gur = p.Gur_ref * s;
  out[0] = p.Eur_ref * s;
  out[1] = Gur;
  if (!p.use_small_strain || p.G0_ref <= p.Gur_ref) {
    out[2] = out[3] = out[4] = Gur;
    return;
  }
  const double G0 = p.G0_ref * s;
  double sum_H_sq = 0.0;
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) sum_H_sq += st.H_hist[i][j] * st.H_hist[i][j];
  const double gam   = std::sqrt(std::max(0.0, 2.0 * sum_H_sq));
  const double m_fac = st.is_virgin ? 1.0 : 2.0;
  const double c_h   = 0.385 / (m_fac * std::max(1.0e-12, p.gamma07_k()));
  double phi_val = 0.0, gt = 0.0;
  phi_hssmall_integral<double>(G0, Gur, c_h, gam, phi_val, gt);
  out[2] = G0;
  out[3] = (gam > 1.0e-15) ? std::max(Gur, std::min(G0, phi_val / gam)) : G0;
  out[4] = gt;
}

// ---------------------------------------------------------------------------
//  IMPL-EX elastic predictor (Oliver et al. 2008) of LadrunoHS::integrate3D
// ---------------------------------------------------------------------------
//  Moved here verbatim from LadrunoHS.cpp (WP-268) so the IMPL-EX identity gate
//  (tests/ladruno_hs_dual_check.cpp) differentiates the code the material runs.
//  The extrapolated stress the material exposes is sig_tr - dsig_p_n, with
//      sig_tr = sig_n + C_e(Ge) : (eps_new - eps_n),   Ke = (Kur_ref / Gur_ref) Ge,
//  and dsig_p_n the committed plastic correction (no time-step ratio: the
//  extrapolation is latched at the commit, so it is a constant here).
//    * C_iso   : C_e(Ge), the matrix the stress is computed with (unchanged);
//    * C_exact : d(sig_tr)/d(eps_new). For HS it equals C_iso (Ge = Gur_ref s_n
//      depends on the committed stress only). For HSsmall Ge = G_sec(eps_new), so
//      C_exact = C_iso + (kappa deps_v m + 2 deps_dev) (x) dG_sec/deps, which is the
//      predictor's own C_e. Before WP-268 the material shipped C_iso there and
//      dropped that term.
//  Ladruno WP-260c2: freezeGe (LadrunoHS -implexGe frozen, HSsmall only; G-OPT) evaluates Ge at the COMMITTED
//  strain (hssmall_predictor at a zero increment: the small-strain tangent modulus of the committed history, clamped to
//  [Gur, G0]) instead of G_sec(eps_new), so the predictor is linear in eps_new within the step and C_exact = C_iso.
inline void implex_predictor_3d_comp(
    const HSParams& p, const HSState& st_n, const double eps_new[6],
    double sig_tr[6], double C_iso[6][6], double C_exact[6][6], bool freezeGe = false) {
  double norm_sig_n = 0.0;
  for (int i = 0; i < 6; ++i) norm_sig_n += st_n.sig[i] * st_n.sig[i];
  double s_n = 1.0;
  if (norm_sig_n > 1.0e-24) {
    double p_n = 0.0, q_n = 0.0, x_n = 1.0, Th_n = 1.0, dTh_dx_n = 0.0;
    double k3_n = 1.0 / 3.0, dk3_dx_n = 0.0, Th_sig_n = 1.0, dTh_sig_dx_n = 0.0;
    double dq[6], dTh[6];
    invariants_and_lode_grad(p, st_n.sig, p_n, q_n, x_n, Th_n, dq, dTh);
    lode_factors_and_derivs(p, x_n, Th_n, dTh_dx_n, k3_n, dk3_dx_n, Th_sig_n, dTh_sig_dx_n);
    double ds1 = 0.0, ds2 = 0.0;
    stiffness_scale_and_derivs(p, p_n, q_n, s_n, ds1, ds2, k3_n);
  } else {
    double ds1 = 0.0, ds2 = 0.0;  // same zero-stress law as return_map_3d_comp
    stiffness_scale_and_derivs(p, 0.0, 0.0, s_n, ds1, ds2);
  }
  double Ge_implex = p.Gur_ref * s_n;
  bool small = false;
  if (p.use_small_strain && p.G0_ref > p.Gur_ref) {
    double e_dev_tmp[3][3], H_tmp[3][3], dGe_tmp[6];
    bool virgin_tmp = st_n.is_virgin;
    hssmall_predictor(
        p, st_n, freezeGe ? st_n.eps : eps_new, s_n, Ge_implex,
        e_dev_tmp, H_tmp, virgin_tmp, C_exact, dGe_tmp);
    small = !freezeGe;                               // WP-260c2: frozen Ge -> C_exact = C_iso below
  }
  double Ke_implex = (p.Gur_ref > 0.0)
                         ? ((p.Kur_ref / p.Gur_ref) * Ge_implex)
                         : (p.Kur_ref * s_n);
  build_isotropic_elastic_tangent(Ke_implex, Ge_implex, C_iso);
  double deps[6];
  for (int i = 0; i < 6; ++i) deps[i] = eps_new[i] - st_n.eps[i];
  for (int i = 0; i < 6; ++i) {
    double dsig_e = 0.0;
    for (int j = 0; j < 6; ++j) dsig_e += C_iso[i][j] * deps[j];
    sig_tr[i] = st_n.sig[i] + dsig_e;
  }
  if (!small) {
    for (int i = 0; i < 6; ++i)
      for (int j = 0; j < 6; ++j) C_exact[i][j] = C_iso[i][j];
  }
}

// ---------------------------------------------------------------------------
//  Ladruno WP-285 (G14): -substep, modified-Euler substepping of the stiffness scale s
// ---------------------------------------------------------------------------
//  return_map_3d_comp freezes the elastic moduli at the committed stress (Ge = Gur_ref s_n): a
//  forward-Euler predictor on s, first order in the step size (soft-clay oedometer: 4-9 % at 16
//  steps, 0.25-0.63 % at 256). This driver splits the increment into substeps [T, Tb] of the
//  linear strain path and runs the unchanged return map twice per substep, from the substep's
//  start state S:
//    pass 1  s_a = s(sig_S)                         (forward Euler: the default map from S);
//    pass 2  s_m = (s_a + s(sig_1)) / 2             (modified Euler), with ds_m/deps;
//  err = max(|sig_2 - sig_1|, |p_p2 - p_p1|, 3 Gur_ref s_m |gamma_p2 - gamma_p1|) / max(|sig_2|, p_min),
//  accepted when err <= tol = 10^-substep_exp (Sloan et al. 2001, relative error with a stress
//  floor). Every evolved variable is in the error or cannot differ between the passes: p_p (a
//  stress) enters as is, gamma_p as the q error 3 G dgamma_p of the same size (its stress-free
//  regimes, failure and failure+cap, are where a stress-only test would miss it, WP-128); the void
//  ratio, e_dev, H, is_virgin and gamma_hist_max are functions of the strain path alone
//  (hssmall_predictor reads no s), identical in both passes. Step control: q = 0.9 sqrt(tol / err)
//  clamped to [0.1, 2], dT_min = 1/4096 of the increment, no step size remembered between calls
//  (the result depends on (st_n, eps_new) only: threads, restarts and call history cannot move it).
//  Traps designed out (quirks WP-285-hs-substep-dtmin-float-compare, -apex-absorption):
//    * a substep that still fails its error test at dT_min REFUSES the call (REGIME_REFUSED, the
//      global step is cut; HSSubstepInfo::min_refused = 1); it is never force-accepted (the
//      bounded-work rule: SANISAND ModifiedEuler force-accepted there, WP-127 finding C / WP-129;
//      WP-285 review round 1, the first G14 commit did force-accept and counted it);
//    * the realized h = (T + dT_min) - T can round to just above dT_min: the minimum is compared
//      with a 1e-9 relative slack, and more than 16384 attempts refuse;
//    * a committed stress outside the tension cutoff (p < p_cut: a stress-free cohesionless start),
//      and any committed stress in the strength-reduction mode (p.zero_step_return: the reduced
//      surfaces may exclude it), is first returned with a ZERO strain increment of the default map
//      (the nil step when it is admissible), else the first small substep lands at the apex and
//      absorbs a schedule-dependent part of the strain, or fails the error test at dT_min; a
//      projection that does not reach p >= p_cut refuses. A zero increment in the
//      strength-reduction mode is that projection alone: one default call, bit for bit.
//  Returned tangent: K = 1 substep, the exact derivative of pass 2 (ds_m/deps included, the hooks
//  of return_map_3d_comp); K > 1, the forward difference (h = 1e-7 max(|deps|, 1e-4)) of the whole
//  substepped map with the accepted schedule frozen, the numerical consistent tangent of
//  Perez-Foguet, Rodriguez-Ferran & Huerta (2000); if a perturbed run is refused, the last substep's
//  tangent is kept and counted (tangent_fallback). Cost: 2K return maps, plus 12K for the tangent
//  when K > 1. Everything is local (the schedule vector is allocated only when K > 1); nothing is
//  static, so the driver is re-entrant on different instances (WP-258).
//  doTangent (WP-260c2): true in every return map the driver calls. Pass 1's C1 gives ds_m/deps and
//  pass 2's C2 is the returned tangent, and the one caller that turns the tangent off, LadrunoHS
//  -implex, never reaches the driver (-substep and -implex refuse each other at parse time and in
//  recvSelf). The calls with hooks name it explicitly, the others take the default.
struct HSSubstepInfo {
  int accepted         = 0;  // substeps accepted, K
  int rejected         = 0;  // substeps rejected (err > tol, or a pass refused)
  int min_refused      = 0;  // 1: the call refused because a substep failed its error test at dT_min
  int projected        = 0;  // 1: the committed state was returned with a zero increment first
  int tangent_fallback = 0;  // 1: a frozen-schedule re-run was refused, last-substep tangent kept
};

// One substepped integration. fixed_T (the end points Tb of an accepted schedule, last = 1) replays
// that schedule with no error control (the frozen-schedule map of the tangent); used_T receives the
// accepted end points when K > 1 (left empty when the first substep is the whole increment).
inline ActiveRegime return_map_3d_comp_substep_run(
    const HSParams& p, const HSState& st_n, const double eps_new[6],
    HSState& st_new, double C_alg[6][6], HSSubstepInfo& info,
    const std::vector<double>* fixed_T, std::vector<double>* used_T) {
  const double tol    = std::pow(10.0, -static_cast<double>(p.substep_exp));
  const double dTmin  = 1.0 / 4096.0;
  const double at_min = dTmin * (1.0 + 1.0e-9);
  const int max_attempts = 16384;

  // (a) the default map's refusal of a wild increment (|deps| > 5, or NaN), here too: the
  //     substeps of such an increment would each pass the per-call guard.
  double deps[6];
  double norm_sq = 0.0;
  for (int i = 0; i < 6; ++i) {
    deps[i] = eps_new[i] - st_n.eps[i];
    norm_sq += deps[i] * deps[i];
  }
  if (!(norm_sq <= 25.0)) return REGIME_REFUSED;

  // Strength-reduction mode (p.zero_step_return, WP-282 G06), zero increment: the return of the
  // committed stress onto the reduced surfaces is not a strain path. Substepping it repeats the
  // same zero step at every Tb (the error cannot shrink with the substep) and ends on a nil
  // substep reported ELASTIC; one default call is the answer, bit for bit.
  if (p.zero_step_return && norm_sq <= 1.0e-30) {
    info.accepted = 1;
    return return_map_3d_comp(p, st_n, eps_new, st_new, C_alg);
  }

  // (b) admissibility projection at T = 0: a zero strain increment of the default map (its tension
  //     branch runs first; in the strength-reduction mode it also returns a stress the reduced
  //     surfaces exclude, and is the nil step when the stress is admissible). Without it the
  //     first substeps absorb a schedule-dependent part of the strain at the apex (quirk
  //     WP-285-hs-substep-apex-absorption).
  //     Ladruno WP-310 (G05): with the Rankine plane active, a committed stress below it (sigma_3 < -sigma_t: a
  //     stress-free start, a runtime sigmat or c update) is projected the same way -- the zero step of the map,
  //     whose Rankine block returns it -- and the projection must reach the plane.
  HSState S = st_n;
  const double p_n   = (st_n.sig[0] + st_n.sig[1] + st_n.sig[2]) / 3.0;
  const double p_cut = tension_p_cut(p);
  const bool rk = rankine_active(p);
  const double s3c = -p.sigma_t;
  const bool rk_below = rk && rankine_sigma3(p, st_n.sig) < s3c - rankine_tol(s3c, 0.0);
  if (p_n < p_cut || rk_below || p.zero_step_return) {
    double Cz[6][6];
    if (return_map_3d_comp(p, st_n, st_n.eps, S, Cz) == REGIME_REFUSED) return REGIME_REFUSED;
    const double p_s = (S.sig[0] + S.sig[1] + S.sig[2]) / 3.0;
    // the zero step can come back unprojected (no regime solves and the nil-step shortcut keeps
    // the committed stress): refuse rather than substep from an inadmissible stress
    if (!(p_s >= p_cut - 1.0e-12 * std::max(1.0, std::abs(p_cut)))) return REGIME_REFUSED;
    if (rk) {
      double sc = 1.0;
      for (int i = 0; i < 6; ++i) sc = std::max(sc, std::abs(S.sig[i]));
      if (!(rankine_sigma3(p, S.sig) >= s3c - 1.0e-12 * sc)) return REGIME_REFUSED;
    }
    for (int i = 0; i < 6; ++i)
      if (S.sig[i] != st_n.sig[i]) info.projected = 1;
  }

  // Ladruno WP-1368: the start of the STEP, before the projection of (b); every substep gets it.
  const bool floor_start = starts_below_floor(p, p_cut, p_n);

  // (c) substeps
  double T = 0.0, dT = 1.0;
  ActiveRegime reg = REGIME_ELASTIC;
  std::size_t k = 0;
  int attempts = 0;
  while (T < 1.0) {
    if (++attempts > max_attempts) return REGIME_REFUSED;
    if (fixed_T && k >= fixed_T->size()) return REGIME_REFUSED;
    const double Tb = fixed_T ? (*fixed_T)[k] : std::min(1.0, T + dT);
    const double h  = Tb - T;
    double eb[6];
    for (int i = 0; i < 6; ++i) eb[i] = (Tb >= 1.0) ? eps_new[i] : st_n.eps[i] + Tb * deps[i];

    double g_a[6], g_1[6];
    const double s_a = stiffness_scale_at(p, S.sig, g_a);
    HSReturnHooks h1;
    h1.s_override  = &s_a;
    h1.floor_start = floor_start;
    HSState S1, S2;
    double C1[6][6], C2[6][6];
    ActiveRegime r1 = return_map_3d_comp(p, S, eb, S1, C1, true, h1);
    ActiveRegime r2 = REGIME_REFUSED;
    double s_m = s_a;
    if (r1 != REGIME_REFUSED) {
      const double s_1 = stiffness_scale_at(p, S1.sig, g_1);
      s_m = 0.5 * (s_a + s_1);
      double dsm[6];
      for (int j = 0; j < 6; ++j) {
        double acc = 0.0;
        for (int i = 0; i < 6; ++i) acc += g_1[i] * C1[i][j];
        dsm[j] = 0.5 * acc;
      }
      HSReturnHooks h2;
      h2.s_override  = &s_m;
      h2.ds_deps_ext = dsm;
      h2.floor_start = floor_start;
      r2 = return_map_3d_comp(p, S, eb, S2, C2, true, h2);
    }
    if (r1 == REGIME_REFUSED || r2 == REGIME_REFUSED) {
      if (fixed_T || h <= at_min) return REGIME_REFUSED;
      ++info.rejected;
      dT = std::max(0.25 * h, dTmin);
      continue;
    }

    double d2 = 0.0, n2 = 0.0;
    for (int i = 0; i < 6; ++i) {
      const double d = S2.sig[i] - S1.sig[i];
      d2 += d * d;
      n2 += S2.sig[i] * S2.sig[i];
    }
    double e_abs = std::sqrt(d2);
    e_abs = std::max(e_abs, std::abs(S2.p_p - S1.p_p));
    e_abs = std::max(e_abs, 3.0 * p.Gur_ref * s_m * std::abs(S2.gamma_p - S1.gamma_p));
    const double err = e_abs / std::max(std::sqrt(n2), p.p_min);
    if (!std::isfinite(err)) return REGIME_REFUSED;

    if (!fixed_T && err > tol && h <= at_min) {
      // Ladruno WP-285 review round 1: the error test failed at the minimum substep. Refuse, so the
      // global step is cut; never force-accept (the result would silently miss tol).
      info.min_refused = 1;
      return REGIME_REFUSED;
    }
    if (fixed_T || err <= tol) {
      ++info.accepted;
      S   = S2;
      T   = Tb;
      reg = r2;
      for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j) C_alg[i][j] = C2[i][j];
      if (used_T && !(k == 0 && Tb >= 1.0)) used_T->push_back(Tb);
      ++k;
      const double q = (err > 0.0) ? 0.9 * std::sqrt(tol / err) : 2.0;
      dT = std::max(dTmin, h * std::min(2.0, std::max(0.1, q)));
      if (T < 1.0) dT = std::min(dT, 1.0 - T);
    } else {
      ++info.rejected;
      dT = std::max(dTmin, h * std::max(0.1, 0.9 * std::sqrt(tol / err)));
    }
  }
  st_new = S;
  return reg;
}

// The material's entry point under -substep (LadrunoHS::integrate3D): one substepped
// integration, then the tangent (see the block comment above). used_T, if given, receives the
// accepted schedule when K > 1 (the kernel_check FD gates replay it).
inline ActiveRegime return_map_3d_comp_substep(
    const HSParams& p, const HSState& st_n, const double eps_new[6],
    HSState& st_new, double C_alg[6][6], HSSubstepInfo* info = nullptr,
    std::vector<double>* used_T = nullptr) {
  HSSubstepInfo loc;
  std::vector<double> sched_local;
  std::vector<double>& sched = used_T ? *used_T : sched_local;
  sched.clear();
  const ActiveRegime reg = return_map_3d_comp_substep_run(p, st_n, eps_new, st_new, C_alg, loc, nullptr, &sched);
  if (reg != REGIME_REFUSED && sched.size() > 1) {
    double n2 = 0.0;
    for (int i = 0; i < 6; ++i) n2 += (eps_new[i] - st_n.eps[i]) * (eps_new[i] - st_n.eps[i]);
    const double hfd = 1.0e-7 * std::max(std::sqrt(n2), 1.0e-4);
    double Cfd[6][6];
    bool ok = true;
    for (int j = 0; j < 6 && ok; ++j) {
      double ep[6];
      for (int i = 0; i < 6; ++i) ep[i] = eps_new[i];
      ep[j] += hfd;
      HSState sp;
      double Cp[6][6];
      HSSubstepInfo dummy;
      if (return_map_3d_comp_substep_run(p, st_n, ep, sp, Cp, dummy, &sched, nullptr) == REGIME_REFUSED) {
        ok = false;
        break;
      }
      for (int i = 0; i < 6; ++i) Cfd[i][j] = (sp.sig[i] - st_new.sig[i]) / hfd;
    }
    if (ok) {
      for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j) C_alg[i][j] = Cfd[i][j];
    } else {
      loc.tangent_fallback = 1;
    }
  }
  if (info) *info = loc;
  return reg;
}

}  // namespace LadrunoHSKernel

#endif  // LadrunoHSKernel_h
