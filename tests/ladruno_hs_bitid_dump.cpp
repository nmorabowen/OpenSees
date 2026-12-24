// WP-268: bit-identity dump for SRC/material/nD/LadrunoHSKernel.h.
//
// Uses ONLY the double API that existed before WP-268, so it compiles against the
// pre-WP header too. tests/test_ladruno_hs_dual_cpp.py builds it twice -- once on a
// first -I holding `git show <pre-WP-268 sha>:SRC/material/nD/LadrunoHSKernel.h`, once on
// the current header -- and requires byte-identical stdout. Every double is printed
// with %a (exact), over a sweep of parameter sets, committed states, multi-step
// committed paths and 96 direct regime-4 solves (both solvers). The 6x6
// tangent is dumped everywhere EXCEPT at HSsmall states whose strain increment resets the
// history along some but not all eigen-directions: WP-268 corrected dG_sec/deps there (a
// bug fix, so those tangents change; their stress and history are dumped and must not).
// WP-285 (G15, issue 1201) also skips the tangent of the gamma_p-virgin isotropic cap states
// with q_tr = 0 (the isotropic branch now takes the shear+cap limit there; the state columns
// are still dumped and must not move). WP-285 (G07 floor, owner decision 2026-12-10) adds
// 1e-3 C_e to the tangent of a fully detached tension return (solve_tension_corner mode 2 here:
// p and q both pinned at p_cut; since WP-285 part 3 also mode 0 at q_lim == 0, the stress-free
// c' = 0 apex point, which no dumped record reaches), so those tangents are skipped too, the state
// columns still dumped.
// WP-285 (G07) removed the collapse of the tension cutoff at the floored apex (p_cut = p_min - a,
// sigma_t >= a - p_min: every c = 0 set and every set with sigma_t = c cot phi below) to
// sigma = p_cut I: every return whose trial mean stress reaches that p_cut now goes through
// solve_tension_corner (q kept on the cone, lambda_t tested, no gamma_p booked for the tension
// strain, a consistent tangent, floored where detached), so its whole record changes on purpose.
// Such records print a bare "P g07" / "K g07" marker (an input-only test, g07_floored_apex_trial),
// and a committed path stops at its first one, since its later states inherit the change.
// WP-323 measures the HSsmall strain history in the axes of the strain increment (before: the norm of H). On
// the first step from H = 0 (every "P" record and the first step of every "K" path) both measures are the same
// number, but not the same double: those HSsmall records are printed as "S" lines (%.17g, outside the hash) and
// compared numerically by the wrapper. From the second, turning, step of a path the two rules differ on purpose:
// the path prints a bare "K wp323" and stops (an input-only test: the parameter set and the step number).
// The plain HS sets stay bit for bit.
// WP-1368 (issue 1368) lets the cap harden at the mean cut: a trial at or below p_cut whose q was held on the committed
// cap (the old corner mode 3) returns another stress and p_p on purpose. Such records print "P w1368" / "K w1368" (an
// input-only test, w1368_cap_at_cut), and a committed path stops at its first one. A trial above the cut whose return
// fell below it, or failed, now goes to the same corner; those would print "w1368h" (w1368_handed_over: every header
// gives the same answer), and this sweep has none.
// Which marker wins when two apply: "K wp323" (HSsmall path, from its second step), then "g07", then "w1368", then the
// record itself ("S" for HSsmall). So an old mode-3 trial of an HSsmall set is a "w1368" line, never an "S" record.
// Declared counts (computed with the predicates and the headers before WP-268 and before WP-323 / WP-1368, before each
// new header was run): see test_ladruno_hs_dual_cpp.py.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>

#include "LadrunoHSKernel.h"

using namespace LadrunoHSKernel;

static unsigned long long g_hash = 1469598103934665603ULL;
static bool g_numeric = false;   // WP-323: an "S" record, compared numerically and kept out of the hash
static int g_wp323_numeric = 0, g_wp323_stopped = 0;
static void put(double v) {
  if (g_numeric) {
    std::printf(" %.17g", v);
    return;
  }
  std::printf(" %a", v);
  unsigned long long u;
  std::memcpy(&u, &v, sizeof(u));
  for (int b = 0; b < 8; ++b) { g_hash ^= (u >> (8 * b)) & 0xffULL; g_hash *= 1099511628211ULL; }
}

static bool g_dump_C = true;
static int g_skipped_C = 0;

// hssmall_predictor's per-direction reset decision (the same arithmetic): true when SOME
// but not all eigen-directions of the deviatoric increment reverse against H_hist
static bool partial_reset(const HSParams& p, const HSState& st, const double eps[6]) {
  if (!p.use_small_strain || p.G0_ref <= p.Gur_ref) return false;
  double ev = eps[0] + eps[1] + eps[2], e[3][3], de[3][3];
  e[0][0] = eps[0] - ev / 3.0; e[1][1] = eps[1] - ev / 3.0; e[2][2] = eps[2] - ev / 3.0;
  e[0][1] = e[1][0] = 0.5 * eps[3]; e[1][2] = e[2][1] = 0.5 * eps[4]; e[0][2] = e[2][0] = 0.5 * eps[5];
  for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) de[i][j] = e[i][j] - st.e_dev[i][j];
  double vals[3], V[3][3];
  sym_eigen_3x3(de, vals, V);
  int kept = 0;
  for (int a = 0; a < 3; ++a) {
    double h = 0.0;
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) h += V[i][a] * st.H_hist[i][j] * V[j][a];
    if (!(vals[a] * h < -1.0e-16)) ++kept;
  }
  return kept > 0 && kept < 3;
}

// return_map_3d_comp's trial, its own arithmetic copied call for call (s_n, Ge from
// hssmall_predictor, Ke, sig_tr, invariants_and_lode_grad, lode_factors_and_derivs,
// k1_and_deriv), all of which the pre-WP-268 header has with the same signatures. Shared by the
// WP-285 G15 and G07-floor predicates below.
struct DumpTrial {
  double Ge = 0.0, Ke = 0.0, p_tr = 0.0, q_tr = 0.0, x_tr = 1.0;
  double Theta = 1.0, dTheta_dx = 0.0, k3 = 1.0 / 3.0, dk3_dx = 0.0, Ths = 1.0, dThs_dx = 0.0;
  double k1 = 2.0 / 3.0, dk1_dx = 0.0;
};
static void kernel_trial(const HSParams& p, const HSState& st_n, const double eps[6], DumpTrial& t) {
  double deps[6];
  for (int i = 0; i < 6; ++i) deps[i] = eps[i] - st_n.eps[i];
  double deps_v = deps[0] + deps[1] + deps[2];
  double norm_sig_n = 0.0;
  for (int i = 0; i < 6; ++i) norm_sig_n += st_n.sig[i] * st_n.sig[i];
  double s_n = 1.0, ds_dp = 0.0, ds_dq = 0.0;
  if (norm_sig_n > 1.0e-24) {
    double p_n = 0.0, q_n = 0.0, x_n = 1.0, Th_n = 1.0, dTh_dx_n = 0.0;
    double k3_n = 1.0 / 3.0, dk3_dx_n = 0.0, Th_sig_n = 1.0, dTh_sig_dx_n = 0.0;
    double dq_dummy[6], dTh_dummy[6];
    invariants_and_lode_grad(p, st_n.sig, p_n, q_n, x_n, Th_n, dq_dummy, dTh_dummy);
    lode_factors_and_derivs(p, x_n, Th_n, dTh_dx_n, k3_n, dk3_dx_n, Th_sig_n, dTh_sig_dx_n);
    stiffness_scale_and_derivs(p, p_n, q_n, s_n, ds_dp, ds_dq, k3_n);
  } else {
    stiffness_scale_and_derivs(p, 0.0, 0.0, s_n, ds_dp, ds_dq);
  }
  double Ge = p.Gur_ref * s_n;
  HSState tmp = st_n;
  double C_e[6][6], dGe[6], ghm = 0.0;
  hssmall_predictor(p, st_n, eps, s_n, Ge, tmp.e_dev, tmp.H_hist, tmp.is_virgin, C_e, dGe, &ghm);
  double Ke = (p.Kur_ref / p.Gur_ref) * Ge;
  static const double I6_M[6] = {1.0, 1.0, 1.0, 0.0, 0.0, 0.0};
  double dd[6] = {deps[0] - deps_v / 3.0, deps[1] - deps_v / 3.0, deps[2] - deps_v / 3.0,
                  0.5 * deps[3], 0.5 * deps[4], 0.5 * deps[5]};
  double sig_tr[6];
  for (int i = 0; i < 6; ++i) sig_tr[i] = st_n.sig[i] + Ke * deps_v * I6_M[i] + 2.0 * Ge * dd[i];
  double dq[6], dTh[6], dx[6];
  t.Ge = Ge;
  t.Ke = Ke;
  invariants_and_lode_grad(p, sig_tr, t.p_tr, t.q_tr, t.x_tr, t.Theta, dq, dTh, dx);
  lode_factors_and_derivs(p, t.x_tr, t.Theta, t.dTheta_dx, t.k3, t.dk3_dx, t.Ths, t.dThs_dx);
  k1_and_deriv(p, t.x_tr, t.k1, t.dk1_dx);
}

// WP-285 (G15): the kernel's own trigger of the tangent-only shear+cap limit scale -- regime cap,
// committed gamma_p <= 1e-12 (gamma_p-virgin; not HSState::is_virgin, the HSsmall flag) and
// q_tr <= 1e-12, with q_tr from the kernel's trial arithmetic (kernel_trial). Not an
// exact-equality proxy on the inputs.
static bool g15_gpvirgin_iso_cap(const HSParams& p, const HSState& st_n, const double eps[6], int reg) {
  if (reg != REGIME_CAP || !(st_n.gamma_p <= 1.0e-12)) return false;
  DumpTrial t;
  kernel_trial(p, st_n, eps, t);
  return !(t.q_tr > 1.0e-12);
}

// WP-285 (G07): the trigger of the removed floored-apex collapse, the kernel's own test -- p_cut =
// max(p_min - a, -sigma_t) is the floored apex p_min - a (to the kernel's 1e-12 relative slack) and
// the trial mean stress p_tr (kernel_trial) reaches it. Input-only: identical in every header.
static int g_skipped_g07 = 0;
static bool g07_floored_apex_trial(const HSParams& p, const HSState& st_n, const double eps[6]) {
  const double p_apex = p.p_min - p.a_apex;
  const double p_cut  = std::max(p_apex, -p.sigma_t);
  if (!(p_cut <= p_apex + 1.0e-12 * std::max(1.0, std::abs(p_apex)))) return false;
  DumpTrial t;
  kernel_trial(p, st_n, eps, t);
  return t.p_tr <= p_cut;
}

// solve_tension_corner's selection before the cap: R_hi = the shear residual at q_hi = min(q_tr, q_lim), copied
// verbatim (through phi_shear, rowe_dilatancy and gamma_factor, whose double calls the pre-WP-268 header has too).
struct CutSelect { double q_fail = 0.0, q_cap = 0.0, q_lim = 0.0, R_hi = 0.0; };
static CutSelect cut_select(const HSParams& p, const HSState& st_n, const DumpTrial& t, double p_cut) {
  CutSelect r;
  const double alpha2 = p.alpha_cap * p.alpha_cap;
  const double p_hat  = std::max(p.p_min, p_cut + p.a_apex);
  r.q_fail = p.M_c * p_hat / t.Theta;
  const double pp_hat = st_n.p_p + p.a_apex;
  r.q_cap  = std::sqrt(std::max(0.0, alpha2 * (pp_hat * pp_hat - p_hat * p_hat)));
  r.q_lim  = std::min(r.q_fail, r.q_cap);
  const double q_hi = std::min(t.q_tr, r.q_lim);
  const double i3G  = 1.0 / (3.0 * t.Ge);
  double Phi = 0.0, dPp = 0.0, dPq = 0.0;
  phi_shear(p, p_cut, q_hi, Phi, dPp, dPq, t.k3, t.Ths);
  double sp = 0.0, dsp = 0.0, dsq = 0.0;
  rowe_dilatancy(p, p_cut, q_hi, st_n.void_ratio, sp, dsp, dsq, t.k3, t.Ths);
  double cg = 0.0, dcg_dx = 0.0, dcg_ds = 0.0;
  gamma_factor(t.k1, t.dk1_dx, sp, cg, dcg_dx, dcg_ds);
  r.R_hi = Phi - st_n.gamma_p - cg * ((t.q_tr - q_hi) * i3G);
  return r;
}

// WP-1368: the old corner mode 3 (q pinned on the committed cap at p_cut). Input-only: identical in every header.
static int g_skipped_w1368 = 0;
static bool w1368_cap_at_cut(const HSParams& p, const HSState& st_n, const double eps[6]) {
  const double p_cut = std::max(p.p_min - p.a_apex, -p.sigma_t);
  DumpTrial t;
  kernel_trial(p, st_n, eps, t);
  if (!(t.p_tr <= p_cut)) return false;
  const CutSelect r = cut_select(p, st_n, t, p_cut);
  return r.R_hi <= 0.0 && t.q_tr > r.q_lim && !(r.q_fail <= r.q_cap);
}

// WP-1368: a trial above the cut whose cone return is below it or failed (old headers), or is a tension return (new).
static bool w1368_handed_over(const HSParams& p, const HSState& st_n, const double eps[6], int reg, const HSState& sn) {
  const double p_cut = std::max(p.p_min - p.a_apex, -p.sigma_t);
  DumpTrial t;
  kernel_trial(p, st_n, eps, t);
  return t.p_tr > p_cut && (reg == REGIME_REFUSED || reg == REGIME_TENSION ||
                            (sn.sig[0] + sn.sig[1] + sn.sig[2]) / 3.0 < p_cut);
}

// WP-285 (G07 floor): the kernel's trigger of the tangent-only 1e-3 C_e floor -- regime tension
// returned by solve_tension_corner with p_cut above the floored apex (a floored-apex trial is a
// g07 marker above, never dumped) in mode 2, i.e. R(q_hi) <= 0 with q_tr > q_lim (cut_select; the old mode 3 is
// a w1368 marker, never dumped), on the
// kernel's trial (kernel_trial). Input plus the regime: identical in every header. WP-285 part 3
// (owner decision 2026-12-10): mode 0 with q_lim == 0.0 (the stress-free c' = 0 apex point, cap
// collapsed to the apex) is floored too. Above the floored apex q_lim > 0 (p_p >= p_min, sigma_t
// >= 0), so no dumped record meets that term: the counts below did not move (measured 0 of 435
// dumped tension records before the term was added).
static int g_skipped_floor = 0;   // every detached record, also one another predicate skips
static bool floor_detached(const HSParams& p, const HSState& st_n, const double eps[6], int reg) {
  if (reg != REGIME_TENSION) return false;
  const double p_apex = p.p_min - p.a_apex;
  const double p_cut  = std::max(p_apex, -p.sigma_t);
  if (p_cut <= p_apex + 1.0e-12 * std::max(1.0, std::abs(p_apex))) return false;
  DumpTrial t;
  kernel_trial(p, st_n, eps, t);
  const CutSelect r = cut_select(p, st_n, t, p_cut);
  const bool det = r.R_hi <= 0.0 && (!(t.q_tr <= r.q_lim) || r.q_lim == 0.0);   // mode 2, or 0 at q_lim 0
  if (det) ++g_skipped_floor;
  return det;
}

static void dump_state(const char* tag, int reg, const HSState& s, const double C[6][6]) {
  std::printf("%s %d", g_numeric ? "S" : tag, reg);
  if (g_numeric) ++g_wp323_numeric;
  for (int i = 0; i < 6; ++i) put(s.sig[i]);
  put(s.gamma_p); put(s.p_p); put(s.void_ratio); put(s.gamma_hist_max);
  for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) put(s.H_hist[i][j]);
  std::printf(" %d", s.is_virgin ? 1 : 0);
  if (g_dump_C)
    for (int i = 0; i < 6; ++i) for (int j = 0; j < 6; ++j) put(C[i][j]);
  else
    ++g_skipped_C;
  std::printf("\n");
}

static HSParams make(int lode, int stiff, bool small, double c, double sigma_t, double psi) {
  HSParams p;
  p.E50_ref = 37000.0; p.Eoed_ref = 29600.0; p.Eur_ref = 90000.0; p.m = 0.50; p.c = c;
  p.phi_deg = 38.0; p.psi_deg = psi; p.K0nc = 0.38; p.lode_shape = lode; p.stiff_stress = stiff;
  p.sigma_t = sigma_t;
  if (small) {
    p.E50_ref = 30000.0; p.Eoed_ref = 30000.0; p.m = 0.55;
    p.use_small_strain = true; p.G0_ref = 112500.0; p.gamma_07 = 2.0e-4;
  }
  p.finalize();
  return p;
}

int main() {
  const double sigs[6][6] = {
      {150.0, 95.0, 65.0, 12.0, -8.0, 5.0}, {415.0, 95.0, 90.0, 12.0, -8.0, 5.0},
      {100.0, 100.0, 100.0, 0.0, 0.0, 0.0}, {100.0, 38.0, 38.0, 0.0, 0.0, 0.0},
      {60.0, 30.0, 25.0, -4.0, 3.0, 2.0},   {1.0, 1.0, 1.0, 0.0, 0.0, 0.0}};
  const double ocrs[6] = {15.0, 15.0, 1.0, 1.0, 2.0, 1.0};
  const double dirs[9][6] = {
      {1.2e-3, -4.0e-4, -5.0e-4, 3.0e-4, -1.0e-4, 1.0e-4}, {2.5e-2, -1.2e-2, -1.2e-2, 3.0e-3, -1.0e-3, 1.0e-3},
      {2.0e-3, 1.9e-3, 1.8e-3, 1.0e-4, -5.0e-5, 5.0e-5},   {1.5e-3, 0.0, 0.0, 1.0e-4, -5.0e-5, 3.0e-5},
      {2.5e-2, -9.0e-3, -9.0e-3, 3.0e-3, -1.0e-3, 1.0e-3}, {-1.3e-3, -1.0e-3, -1.1e-3, 2.0e-3, -5.0e-4, 4.0e-4},
      {2.0e-3, 2.0e-3, 2.0e-3, 0.0, 0.0, 0.0},             {-2.0e-2, -2.0e-2, -2.0e-2, 5.0e-3, -1.0e-3, 5.0e-4},
      {3.0e-4, -1.0e-4, 6.0e-4, -2.0e-4, 4.0e-4, 1.0e-4}};
  const double scales[5] = {0.05, 0.3, 1.0, 1.7, 3.0};
  int nset = 0;
  for (int lode : {LODE_MC, LODE_MN})
    for (int stiff : {STIFF_SIGMA3, STIFF_MEAN_P})
      for (int small = 0; small < 2; ++small)
        for (double c : {0.0, 5.0})
          for (int ten = 0; ten < 2; ++ten) {
            double sigma_t = 0.0;
            if (ten) sigma_t = (c > 0.0) ? 10.0 * c / std::tan(38.0 * kPi / 180.0) : 2.0;
            HSParams p = make(lode, stiff, small != 0, c, sigma_t, (lode == LODE_MC) ? 10.0 : 0.0);
            ++nset;
            std::printf("SET %d %d %d %d %g", lode, stiff, small, ten, c);
            put(p.alpha_cap); put(p.beta_cap); std::printf("\n");
            for (int s = 0; s < 6; ++s) {
              HSState st0;
              initialize_state_from_stress(p, sigs[s], st0, ocrs[s]);
              if (s == 2) st0.gamma_p = 0.05;
              for (int d = 0; d < 9; ++d)
                for (double sc : scales) {
                  double e[6];
                  for (int i = 0; i < 6; ++i) e[i] = sc * dirs[d][i];
                  if (g07_floored_apex_trial(p, st0, e)) {   // WP-285 (G07): moved on purpose
                    std::printf("P g07\n");
                    ++g_skipped_g07;
                    continue;
                  }
                  if (w1368_cap_at_cut(p, st0, e)) {   // WP-1368: moved on purpose
                    std::printf("P w1368\n");
                    ++g_skipped_w1368;
                    continue;
                  }
                  HSState sn;
                  double C[6][6];
                  int reg = return_map_3d_comp(p, st0, e, sn, C);
                  if (w1368_handed_over(p, st0, e, reg, sn)) { std::printf("P w1368h\n"); continue; }
                  const bool det = floor_detached(p, st0, e, reg);
                  g_dump_C = !partial_reset(p, st0, e) && !g15_gpvirgin_iso_cap(p, st0, e, reg) && !det;
                  g_numeric  = small != 0;
                  dump_state("P", reg, sn, C);
                  g_numeric  = false;
                }
              // a committed, non-proportional 6-step path cycling through the directions
              HSState st = st0;
              double e_acc[6] = {0, 0, 0, 0, 0, 0};
              for (int k = 0; k < 6; ++k) {
                if (small != 0 && k > 0) {   // WP-323: the history measure differs from here on
                  std::printf("K wp323\n");
                  ++g_wp323_stopped;
                  break;
                }
                const double* dd = dirs[(s + 2 * k) % 9];
                double f = (k % 2 == 0) ? 0.4 : -0.25;
                for (int i = 0; i < 6; ++i) e_acc[i] += f * dd[i];
                if (g07_floored_apex_trial(p, st, e_acc)) {   // WP-285 (G07): the rest of the path moves
                  std::printf("K g07\n");
                  ++g_skipped_g07;
                  break;
                }
                if (w1368_cap_at_cut(p, st, e_acc)) {   // WP-1368: the rest of the path moves
                  std::printf("K w1368\n");
                  ++g_skipped_w1368;
                  break;
                }
                HSState sn;
                double C[6][6];
                int reg = return_map_3d_comp(p, st, e_acc, sn, C);
                if (w1368_handed_over(p, st, e_acc, reg, sn)) { std::printf("K w1368h\n"); break; }
                const bool det = floor_detached(p, st, e_acc, reg);
                g_dump_C = !partial_reset(p, st, e_acc) && !g15_gpvirgin_iso_cap(p, st, e_acc, reg) && !det;
                g_numeric  = small != 0;
                dump_state("K", reg, sn, C);
                g_numeric  = false;
                if (reg != REGIME_REFUSED) st = sn;
              }
            }
          }
  // direct solver calls: regime-4 2D Newton and 1D fallback (failure and shear modes)
  for (int lode : {LODE_MC, LODE_MN}) {
    HSParams p = make(lode, STIFF_SIGMA3, false, 5.0, 0.0, 10.0);
    HSState st;
    const double k0[6] = {100.0, 38.0, 38.0, 0.0, 0.0, 0.0};
    initialize_state_from_stress(p, k0, st, 1.0);
    for (double x : {-0.8, -0.2, 0.35, 0.9}) {
      double Th, dTh, k3, dk3, Ths, dThs, k1, dk1;
      lode_factors_and_derivs(p, x, Th, dTh, k3, dk3, Ths, dThs);
      k1_and_deriv(p, x, k1, dk1);
      for (int fm = 0; fm < 2; ++fm)
        for (int force = 0; force < 2; ++force)
          for (double ptr : {90.0, 110.0, 140.0}) {
            double po = 0, qo = 0, dg = 0, pp = 0, sens[2][4] = {{0, 0, 0, 0}, {0, 0, 0, 0}};
            bool ok = solve_regime4_corner(p, ptr, 1.26 * ptr, Th, dTh, k3, dk3, Ths, dThs, k1, dk1,
                                           p.Kur_ref, p.Gur_ref, st.gamma_p, st.p_p, st.void_ratio,
                                           fm != 0, po, qo, dg, pp, sens, force != 0);
            std::printf("R4 %d", ok ? 1 : 0);
            put(po); put(qo); put(dg); put(pp);
            for (int r = 0; r < 2; ++r) for (int c = 0; c < 4; ++c) put(sens[r][c]);
            std::printf("\n");
          }
    }
  }
  std::printf("HASH %016llx sets=%d tangents_skipped=%d g07_skipped=%d floor_detached=%d wp323_numeric=%d "
              "wp323_stopped=%d w1368_skipped=%d\n", g_hash, nset, g_skipped_C, g_skipped_g07, g_skipped_floor,
              g_wp323_numeric, g_wp323_stopped, g_skipped_w1368);
  return 0;
}
