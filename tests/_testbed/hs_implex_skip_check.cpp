// WP-260c2: LadrunoHSKernel.h -- the IMPL-EX trial's skipped implicit tangent and the frozen-Ge predictor.
//
//  S  SKIP = SAME BITS. return_map_3d_comp(..., doTangent = false) returns the same regime and the same HSState (every
//     field, memcmp) as doTangent = true, and leaves C_alg untouched (a sentinel survives), on the bitid sweep (HS and
//     HSsmall, MC/MN, sigma3/mean-p stiffness, c, tension cutoff; seven committed states, nine directions, five scales,
//     committed multi-step paths), so the -implex trial that passes false (LadrunoHS::integrate3D) reports what it did.
//     WP-310 (G17): the state compared includes the plastic strain tensor eps_p (booked before the early return).
//     WP-310 (G05): a third tension leg, -tension rankine (sigma_t 0; active with c 5, inactive with c 0): the Rankine
//     block runs before the doTangent return too (the corner's sens are computed either way; only the tangent
//     assembly is skipped). The sweep must reach Rankine returns (regime 6 with the plane active).
//     WP-1264: the same on four dense dilatant steps whose failure return lies outside the shear surface (HS, HSsmall):
//     the test that rejects it runs before the doTangent return, so both calls end on the shear+cap corner.
//     WP-1368: the seventh state is stress-free, so the sweep also reaches the hardening cap at the mean cut.
//  P  PREDICTOR DEFAULT UNCHANGED. implex_predictor_3d_comp(..., freezeGe = false) equals the 6-argument call bit for bit.
//  F  FROZEN Ge (-implexGe frozen). With freezeGe the HSsmall predictor is LINEAR in eps_new within the step: C_exact ==
//     C_iso (bitwise), the same C_iso at every eps_new of the step (it reads the committed state only), and
//     sig_tr(eps_n + a d) - sig_n == a (sig_tr(eps_n + d) - sig_n) to round-off; for plain HS freezeGe changes nothing.
//
//   g++ -std=c++17 -O2 -ffp-contract=off -I SRC/material/nD tests/_testbed/hs_implex_skip_check.cpp -o hsskip
#include <cmath>
#include <cstdio>
#include <cstring>
#include <initializer_list>

#include "LadrunoHSKernel.h"

using namespace LadrunoHSKernel;

static long g_fail = 0, g_checks = 0;
static void check(bool ok, const char* what, int a = 0, int b = 0) {
  ++g_checks;
  if (!ok) {
    ++g_fail;
    if (g_fail < 20) std::printf("  FAIL %s (%d, %d)\n", what, a, b);
  }
}

static HSParams make(int lode, int stiff, bool small, double c, double sigma_t, double psi,
                     int tension = TENSION_MEAN) {
  HSParams p;
  p.tension_mode = tension;   // Ladruno WP-310 (G05)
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

static bool sameState(const HSState& a, const HSState& b) {
  bool ok = std::memcmp(a.sig, b.sig, sizeof a.sig) == 0 && std::memcmp(a.eps, b.eps, sizeof a.eps) == 0 &&
            std::memcmp(a.e_dev, b.e_dev, sizeof a.e_dev) == 0 && std::memcmp(a.H_hist, b.H_hist, sizeof a.H_hist) == 0;
  ok = ok && std::memcmp(&a.gamma_p, &b.gamma_p, sizeof(double)) == 0 && std::memcmp(&a.p_p, &b.p_p, sizeof(double)) == 0;
  ok = ok && std::memcmp(&a.void_ratio, &b.void_ratio, sizeof(double)) == 0;
  ok = ok && std::memcmp(&a.gamma_hist_max, &b.gamma_hist_max, sizeof(double)) == 0 && a.is_virgin == b.is_virgin;
  ok = ok && std::memcmp(a.eps_p, b.eps_p, sizeof a.eps_p) == 0;   // WP-310 (G17): booked before the doTangent return
  return ok;
}

static long g_skipRuns = 0, g_regimes[16] = {0}, g_refused = 0, g_rankine = 0, g_cut_cap = 0;
static bool g_rk_leg = false;

static void skipPair(const HSParams& p, const HSState& st, const double e[6], HSState& outTrue) {
  double C1[6][6], C0[6][6], S[6][6];
  for (int i = 0; i < 6; ++i) for (int j = 0; j < 6; ++j) C0[i][j] = S[i][j] = 777.0 + i - 3.0 * j;
  HSState a, b;
  const int r1 = return_map_3d_comp(p, st, e, a, C1);
  const int r0 = return_map_3d_comp(p, st, e, b, C0, false);
  check(r1 == r0, "S regime", r1, r0);
  check(sameState(a, b), "S state", r1, r0);
  check(std::memcmp(C0, S, sizeof C0) == 0, "S C_alg untouched", r1, r0);
  ++g_skipRuns;
  if (r1 >= 0 && r1 < 16) ++g_regimes[r1];
  if (r1 == REGIME_REFUSED) ++g_refused;
  if (g_rk_leg && r1 == REGIME_TENSION) ++g_rankine;
  if (!g_rk_leg && r1 == REGIME_TENSION && a.p_p > st.p_p) ++g_cut_cap;   // WP-1368
  outTrue = a;
}

int main() {
  const double sigs[7][6] = {
      {150.0, 95.0, 65.0, 12.0, -8.0, 5.0}, {415.0, 95.0, 90.0, 12.0, -8.0, 5.0},
      {100.0, 100.0, 100.0, 0.0, 0.0, 0.0}, {100.0, 38.0, 38.0, 0.0, 0.0, 0.0},
      {60.0, 30.0, 25.0, -4.0, 3.0, 2.0},   {1.0, 1.0, 1.0, 0.0, 0.0, 0.0},
      {0.0, 0.0, 0.0, 0.0, 0.0, 0.0}};
  const double ocrs[7] = {15.0, 15.0, 1.0, 1.0, 2.0, 1.0, 1.0};
  const double dirs[9][6] = {
      {1.2e-3, -4.0e-4, -5.0e-4, 3.0e-4, -1.0e-4, 1.0e-4}, {2.5e-2, -1.2e-2, -1.2e-2, 3.0e-3, -1.0e-3, 1.0e-3},
      {2.0e-3, 1.9e-3, 1.8e-3, 1.0e-4, -5.0e-5, 5.0e-5},   {1.5e-3, 0.0, 0.0, 1.0e-4, -5.0e-5, 3.0e-5},
      {2.5e-2, -9.0e-3, -9.0e-3, 3.0e-3, -1.0e-3, 1.0e-3}, {-1.3e-3, -1.0e-3, -1.1e-3, 2.0e-3, -5.0e-4, 4.0e-4},
      {2.0e-3, 2.0e-3, 2.0e-3, 0.0, 0.0, 0.0},             {-2.0e-2, -2.0e-2, -2.0e-2, 5.0e-3, -1.0e-3, 5.0e-4},
      {3.0e-4, -1.0e-4, 6.0e-4, -2.0e-4, 4.0e-4, 1.0e-4}};
  const double scales[5] = {0.05, 0.3, 1.0, 1.7, 3.0};
  long nPred = 0, nFrozen = 0;
  double worstLin = 0.0;
  for (int lode : {LODE_MC, LODE_MN})
    for (int stiff : {STIFF_SIGMA3, STIFF_MEAN_P})
      for (int small = 0; small < 2; ++small)
        for (double c : {0.0, 5.0})
          for (int ten = 0; ten < 3; ++ten) {
            double sigma_t = 0.0;
            if (ten == 1) sigma_t = (c > 0.0) ? 10.0 * c / std::tan(38.0 * kPi / 180.0) : 2.0;
            HSParams p = make(lode, stiff, small != 0, c, sigma_t, (lode == LODE_MC) ? 10.0 : 0.0,
                              ten == 2 ? TENSION_RANKINE : TENSION_MEAN);
            g_rk_leg = (ten == 2) && rankine_active(p);
            for (int s = 0; s < 7; ++s) {
              HSState st0;
              initialize_state_from_stress(p, sigs[s], st0, ocrs[s]);
              if (s == 2) st0.gamma_p = 0.05;
              // committed multi-step paths (so HSsmall carries a strain history into the predictor checks)
              HSState st = st0;
              double e_acc[6] = {0, 0, 0, 0, 0, 0};
              for (int k = 0; k < 8; ++k) {
                const double* dd = dirs[(s + 2 * k) % 9];
                const double f = (k % 2 == 0) ? 0.4 : -0.25;
                for (int i = 0; i < 6; ++i) e_acc[i] += f * dd[i];
                // S on every direction/scale from this committed state
                for (int d = 0; d < 9; ++d)
                  for (double sc : scales) {
                    double e[6];
                    for (int i = 0; i < 6; ++i) e[i] = st.eps[i] + sc * dirs[d][i];
                    HSState o;
                    skipPair(p, st, e, o);
                    // P: the default predictor equals the 6-argument call
                    double s6[6], ci6[6][6], ce6[6][6], s7[6], ci7[6][6], ce7[6][6];
                    implex_predictor_3d_comp(p, st, e, s6, ci6, ce6);
                    implex_predictor_3d_comp(p, st, e, s7, ci7, ce7, false);
                    check(std::memcmp(s6, s7, sizeof s6) == 0 && std::memcmp(ci6, ci7, sizeof ci6) == 0 &&
                              std::memcmp(ce6, ce7, sizeof ce6) == 0, "P default predictor", s, d);
                    ++nPred;
                    // F: frozen Ge
                    double sf[6], cif[6][6], cef[6][6];
                    implex_predictor_3d_comp(p, st, e, sf, cif, cef, true);
                    check(std::memcmp(cif, cef, sizeof cif) == 0, "F C_exact == C_iso", s, d);
                    if (!small) check(std::memcmp(sf, s6, sizeof sf) == 0 && std::memcmp(cif, ci6, sizeof cif) == 0,
                                      "F no-op for plain HS", s, d);
                    double eh[6], sh[6], cih[6][6], ceh[6][6];
                    for (int i = 0; i < 6; ++i) eh[i] = st.eps[i] + 0.5 * sc * dirs[d][i];
                    implex_predictor_3d_comp(p, st, eh, sh, cih, ceh, true);
                    check(std::memcmp(cih, cif, sizeof cih) == 0, "F C_iso independent of eps_new", s, d);
                    double mag = 1.0;
                    for (int i = 0; i < 6; ++i) mag = std::max(mag, std::fabs(sf[i] - st.sig[i]));
                    for (int i = 0; i < 6; ++i) {
                      const double lin = std::fabs((sh[i] - st.sig[i]) - 0.5 * (sf[i] - st.sig[i])) / mag;
                      worstLin = std::max(worstLin, lin);
                      check(lin <= 1.0e-12, "F linear in eps_new", s, d);
                    }
                    ++nFrozen;
                  }
                double eK[6];
                for (int i = 0; i < 6; ++i) eK[i] = e_acc[i];
                HSState sn;
                skipPair(p, st, eK, sn);
                double Cdummy[6][6];
                if (return_map_3d_comp(p, st, eK, sn, Cdummy) != REGIME_REFUSED) st = sn;
              }
            }
          }
  // WP-1264: states B, D, G, H of tests/ladruno_hs_kernel_check.cpp {phi, psi, c, E50, nu, Lode, sig(3), deps(3)}
  const double dense[4][12] = {
      {40.0, 16.0, 5.0, 30000.0, 0.20, LODE_MC, 380.0, 100.0, 100.0, 4.0e-4, -2.6e-4, -2.6e-4},
      {30.0, 30.0, 1.0, 30000.0, 0.45, LODE_MC, 230.0, 100.0, 100.0, 2.0e-4, -1.4e-4, -1.4e-4},
      {45.0, 30.0, 2.0, 60000.0, 0.20, LODE_MC, 230.0, 230.0, 60.0, 1.0e-4, 1.0e-4, -2.6e-4},
      {40.0, 30.0, 2.0, 30000.0, 0.35, LODE_MN, 230.0, 230.0, 70.0, 2.0e-4, 2.0e-4, -4.88e-4}};
  g_rk_leg = false;
  const long corner0 = g_regimes[REGIME_SHEAR_CAP];
  for (const auto& v : dense)
    for (int small = 0; small < 2; ++small) {
      HSParams p;
      p.phi_deg = v[0]; p.psi_deg = v[1]; p.c = v[2]; p.nu_ur = v[4]; p.m = 0.5; p.lode_shape = static_cast<int>(v[5]);
      p.E50_ref = p.Eoed_ref = v[3]; p.Eur_ref = 3.0 * v[3];
      if (small) { p.use_small_strain = true; p.G0_ref = 9.0 * v[3] / (2.0 * (1.0 + v[4])); p.gamma_07 = 1.0e-4; }
      check(p.finalize(), "WP-1264 finalize");
      const double sg[6] = {v[6], v[7], v[8], 0.0, 0.0, 0.0}, e[6] = {v[9], v[10], v[11], 0.0, 0.0, 0.0};
      HSState st, o;
      initialize_state_from_stress(p, sg, st, 1.0);
      skipPair(p, st, e, o);
    }
  check(g_regimes[REGIME_SHEAR_CAP] == corner0 + 8, "WP-1264: eight shear+cap returns",
        static_cast<int>(g_regimes[REGIME_SHEAR_CAP] - corner0));
  std::printf("S: %ld return maps (regimes:", g_skipRuns);
  for (int r = 0; r < 16; ++r)
    if (g_regimes[r]) std::printf(" %d:%ld", r, g_regimes[r]);
  std::printf(" refused:%ld)  P: %ld  F: %ld (worst linearity residual %.3e)  rankine: %ld  cap at the cut: %ld\n",
              g_refused, nPred, nFrozen, worstLin, g_rankine, g_cut_cap);
  // the sweep must reach the elastic, a plastic and the refused regimes
  check(g_regimes[REGIME_ELASTIC] > 0, "coverage: elastic");
  int nPlastic = 0;
  for (int r = 0; r < 16; ++r)
    if (r != REGIME_ELASTIC && r != REGIME_REFUSED && g_regimes[r] > 0) ++nPlastic;
  check(nPlastic >= 4, "coverage: >= 4 plastic regimes", nPlastic);
  check(g_rankine > 0, "coverage: Rankine returns (WP-310 G05)");
  check(g_cut_cap > 0, "coverage: the hardening cap at the mean cut (WP-1368)");
  if (g_fail == 0) {
    std::printf("HS IMPLEX SKIP CHECK: ALL PASS (%ld checks)\n", g_checks);
    return 0;
  }
  std::printf("HS IMPLEX SKIP CHECK: %ld FAIL of %ld\n", g_fail, g_checks);
  return 1;
}
