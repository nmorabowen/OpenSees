// WP-268: bit-identity dump for SRC/material/nD/LadrunoHSKernel.h.
//
// Uses ONLY the double API that existed before WP-268, so it compiles against the
// pre-WP header too. tests/test_ladruno_hs_dual_cpp.py builds it twice -- once on a
// first -I holding `git show <pre-WP-268 sha>:SRC/material/nD/LadrunoHSKernel.h`, once on
// the current header -- and requires byte-identical stdout. Every double is printed
// with %a (exact), over a sweep of parameter sets, committed states, multi-step
// committed paths and direct solver calls (both regime-4 solvers included). The 6x6
// tangent is dumped everywhere EXCEPT at HSsmall states whose strain increment resets the
// history along some but not all eigen-directions: WP-268 corrected dG_sec/deps there (a
// bug fix, so those tangents change; their stress and history are dumped and must not).

#include <cmath>
#include <cstdio>
#include <cstring>

#include "LadrunoHSKernel.h"

using namespace LadrunoHSKernel;

static unsigned long long g_hash = 1469598103934665603ULL;
static void put(double v) {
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

static void dump_state(const char* tag, int reg, const HSState& s, const double C[6][6]) {
  std::printf("%s %d", tag, reg);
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
                  HSState sn;
                  double C[6][6];
                  int reg = return_map_3d_comp(p, st0, e, sn, C);
                  g_dump_C = !partial_reset(p, st0, e);
                  dump_state("P", reg, sn, C);
                }
              // a committed, non-proportional 6-step path cycling through the directions
              HSState st = st0;
              double e_acc[6] = {0, 0, 0, 0, 0, 0};
              for (int k = 0; k < 6; ++k) {
                const double* dd = dirs[(s + 2 * k) % 9];
                double f = (k % 2 == 0) ? 0.4 : -0.25;
                for (int i = 0; i < 6; ++i) e_acc[i] += f * dd[i];
                HSState sn;
                double C[6][6];
                int reg = return_map_3d_comp(p, st, e_acc, sn, C);
                g_dump_C = !partial_reset(p, st, e_acc);
                dump_state("K", reg, sn, C);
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
  std::printf("HASH %016llx sets=%d tangents_skipped=%d\n", g_hash, nset, g_skipped_C);
  return 0;
}
