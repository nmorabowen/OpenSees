// WP-1368: random states and returns of LadrunoHSKernel.h around the mean tension cut, for the Python mirror.
//
// Each output line is one return: the parameters, the committed state, the total strain, the class, and what the kernel
// returned (regime, stress, gamma_p, p_p, eps_p, tangent, predictor tangent). tests/test_wp1368_hs_tension_cut.py runs the same input
// through tests/ladruno_hs_reference.py and compares. Numbers are hexadecimal floats, so nothing is lost in the text.
//
// Classes (read from the returned state only): 0..5 a return at the mean cut, by what moved (0 nothing, 1 shear surface,
// 2 failure line, 3 cap, 4 shear and cap, 5 failure line and cap), 10 + the same for a step whose trial is above the cut,
// 20 a step that starts below the pressure floor (c = 0), 21 any other return. The program draws until each class has its
// quota; classes 10..12 need a contractant flow rule and have none.
//
//   hs_tension_corner_dump <seed> <contractancy 0|1>
//   g++ -std=c++17 -O2 -ffp-contract=off -I SRC/material/nD tests/_testbed/hs_tension_corner_dump.cpp -o hstdump
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>

#include "LadrunoHSKernel.h"

using namespace LadrunoHSKernel;

struct Rnd {   // no std distribution: the same numbers with every standard library
  std::mt19937_64 g;
  explicit Rnd(unsigned long long s) : g(s) {}
  double u(double a, double b) { return a + (b - a) * (static_cast<double>(g() >> 11) * (1.0 / 9007199254740992.0)); }
  double lu(double a, double b) { return std::exp(u(std::log(a), std::log(b))); }
  int k(int n) { return static_cast<int>(g() % static_cast<unsigned long long>(n)); }
};

static bool draw_params(Rnd& R, bool contract, HSParams& p) {
  static const double ms[4] = {0.0, 0.5, 0.8, 1.0};
  static const double cs[5] = {0.0, 0.5, 2.0, 10.0, 50.0};
  p = HSParams();
  p.E50_ref  = R.lu(5.0e3, 5.0e4);
  p.Eoed_ref = p.E50_ref * R.u(0.8, 1.3);
  p.Eur_ref  = p.E50_ref * R.u(3.0, 5.0);
  p.m        = ms[R.k(4)];
  p.c        = cs[R.k(5)];
  p.phi_deg  = R.u(5.0, 50.0);
  p.psi_deg  = R.k(2) ? 0.0 : R.u(0.0, p.phi_deg);
  p.lode_shape = R.k(2) ? LODE_MN : LODE_MC;
  const int st = R.k(6);
  const double a = p.c / std::tan(p.phi_deg * kPi / 180.0);
  p.sigma_t = (st == 4) ? 0.3 * a : (st == 5 ? 3.0 * a : 0.0);
  const bool ss = R.k(3) == 0;
  const double g0 = R.u(1.5, 4.0), g07 = R.lu(5.0e-5, 5.0e-4);
  if (ss) {
    p.use_small_strain = true;
    p.G0_ref   = p.Eur_ref / 2.4 * g0;
    p.gamma_07 = g07;
  }
  const double psc = R.u(-8.0, 0.0);
  if (contract) {
    p.contractancy = R.k(2) ? CONTRACTANCY_PSI : CONTRACTANCY_LD;
    if (p.contractancy == CONTRACTANCY_PSI) p.psi_deg = psc;
  }
  return p.finalize() && (!contract || p.contractancy_admissible());   // the parser's check
}

static void draw_step(Rnd& R, double mag, double d[6]) {
  double n = 0.0;
  for (int i = 0; i < 6; ++i) d[i] = R.u(-1.0, 1.0) * (i < 3 ? 1.0 : 1.5);
  if (R.k(3) == 0) {   // nearly isochoric
    const double v = (d[0] + d[1] + d[2]) / 3.0 * R.u(0.7, 1.0);
    for (int i = 0; i < 3; ++i) d[i] -= v;
  }
  for (int i = 0; i < 6; ++i) n += d[i] * d[i];
  n = std::sqrt(n);
  for (int i = 0; i < 6; ++i) d[i] *= mag / n;
}

static double mean3(const double s[6]) { return (s[0] + s[1] + s[2]) / 3.0; }

static int classify(const HSParams& p, const HSState& s, const double e[6], const HSState& o, int reg) {
  const double p_cut = tension_p_cut(p);
  if (p.c == 0.0 && p.p_min - p.a_apex >= p_cut && mean3(s.sig) < p_cut * (1.0 - 1.0e-9)) return 20;
  if (reg != REGIME_TENSION) return 21;
  double tr[6], Ci[6][6], Ce[6][6];
  implex_predictor_3d_comp(p, s, e, tr, Ci, Ce);
  const bool over = mean3(tr) > p_cut;
  double pm = 0.0, q = 0.0, x = 1.0, Th = 1.0, dq[6], dTh[6];
  invariants_and_lode_grad(p, o.sig, pm, q, x, Th, dq, dTh);
  const bool cap = o.p_p > s.p_p, shear = o.gamma_p > s.gamma_p;
  const bool line = Th * q >= p.M_c * std::max(p.p_min, p_cut + p.a_apex) * (1.0 - 1.0e-9);
  const int m = cap ? (line ? 5 : (shear ? 4 : 3)) : (line && shear ? 2 : (shear ? 1 : 0));
  return over ? 10 + m : m;
}

static void put(const double* v, int n) { for (int i = 0; i < n; ++i) std::printf(" %a", v[i]); }

static void put_state(const HSState& s) {
  put(s.sig, 6); put(s.eps, 6);
  std::printf(" %a %a %a", s.gamma_p, s.p_p, s.void_ratio);
  put(&s.e_dev[0][0], 9); put(&s.H_hist[0][0], 9);
  std::printf(" %d %a", s.is_virgin ? 1 : 0, s.gamma_hist_max);
  put(&s.e_dev_ref[0][0], 9); put(s.eps_p, 6);
}

int main(int argc, char** argv) {
  const unsigned long long seed = argc > 1 ? std::strtoull(argv[1], nullptr, 10) : 1368ULL;
  const bool contract = argc > 2 && std::atoi(argv[2]) != 0;
  int want[22] = {0};
  for (int m = 0; m < 6; ++m) want[m] = 150;
  for (int m = 3; m < 6; ++m) want[10 + m] = 100;
  want[20] = 200; want[21] = 700;
  if (contract) for (int i = 0; i < 22; ++i) want[i] /= 5;
  int have[22] = {0};
  long left = 0;
  for (int i = 0; i < 22; ++i) left += want[i];
  Rnd R(seed);
  for (long tries = 0; left > 0 && tries < 4000000; ++tries) {
    HSParams p;
    if (!draw_params(R, contract, p)) continue;
    const double p0 = R.lu(0.05, 60.0);
    double sg[6] = {p0 * R.u(0.7, 1.3), p0 * R.u(0.7, 1.3), p0 * R.u(0.7, 1.3), p0 * R.u(-0.1, 0.1), 0.0, 0.0};
    if (R.k(3) == 0) for (double& v : sg) v = 0.0;
    HSState s;
    initialize_state_with_history(p, sg, s, ocr_path_for_route(p.ocr_path, false));
    if (R.k(4) == 0) s.p_p *= R.u(1.0, 3.0);
    double C[6][6], d[6], e[6];
    const int pre = R.k(6);
    for (int i = 0; i < pre; ++i) {
      draw_step(R, R.lu(1.0e-5, 3.0e-3), d);
      for (int j = 0; j < 6; ++j) e[j] = s.eps[j] + d[j];
      HSState o;
      if (return_map_3d_comp(p, s, e, o, C, false) == REGIME_REFUSED) break;
      s = o;
    }
    draw_step(R, R.lu(1.0e-5, 5.0e-3), d);
    for (int j = 0; j < 6; ++j) e[j] = s.eps[j] + d[j];
    HSState o;
    for (int i = 0; i < 6; ++i) for (int j = 0; j < 6; ++j) C[i][j] = 0.0;
    const int reg = static_cast<int>(return_map_3d_comp(p, s, e, o, C));
    const int cls = classify(p, s, e, o, reg);
    if (have[cls] >= want[cls]) continue;
    ++have[cls]; --left;
    std::printf("R %d %a %a %a %a %a %a %a %a %d %d %a %a %d", cls, p.E50_ref, p.Eoed_ref, p.Eur_ref, p.m, p.c, p.phi_deg,
                p.psi_deg, p.sigma_t, p.lode_shape == LODE_MN ? 1 : 0, p.use_small_strain ? 1 : 0, p.G0_ref, p.gamma_07,
                p.contractancy == CONTRACTANCY_OFF ? 0 : (p.contractancy == CONTRACTANCY_PSI ? 1 : 2));
    put_state(s);
    put(e, 6);
    std::printf(" %d", reg);
    put(o.sig, 6);
    std::printf(" %a %a", o.gamma_p, o.p_p);
    put(o.eps_p, 6);
    put(&C[0][0], 36);
    double tr[6], Ci[6][6], Ce[6][6];   // the predictor tangent: the mirror's is approximate in some HSsmall states
    implex_predictor_3d_comp(p, s, e, tr, Ci, Ce);
    put(&Ce[0][0], 36);
    std::printf("\n");
  }
  std::printf("CLASSES");
  for (int i = 0; i < 22; ++i) std::printf(" %d", have[i]);
  std::printf("\nMISSING %ld\n", left);
  return 0;
}
