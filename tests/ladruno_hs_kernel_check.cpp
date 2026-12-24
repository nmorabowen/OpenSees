// Standalone C++17 verification harness for SRC/material/nD/LadrunoHSKernel.h.
// Compiles with zero OpenSees dependencies:
//   g++ -O2 -std=c++17 tests/ladruno_hs_kernel_check.cpp -I SRC/material/nD -o ladruno_hs_kernel_check
// or:
//   cl /EHsc /O2 /std:c++17 tests\ladruno_hs_kernel_check.cpp /I SRC\material\nD

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <iomanip>
#include <string>
#include <vector>

#include "LadrunoHSKernel.h"

using namespace LadrunoHSKernel;

static double frob_norm_diff(const double A[6][6], const double B[6][6]) {
  double s = 0.0;
  for (int i = 0; i < 6; ++i)
    for (int j = 0; j < 6; ++j) {
      double d = A[i][j] - B[i][j];
      s += d * d;
    }
  return std::sqrt(s);
}

static double frob_norm(const double A[6][6]) {
  double s = 0.0;
  for (int i = 0; i < 6; ++i)
    for (int j = 0; j < 6; ++j)
      s += A[i][j] * A[i][j];
  return std::sqrt(s);
}

static bool check_fd_tangent(
    const HSParams& p,
    const HSState& st_base,
    const double eps_target[6],
    ActiveRegime expected_reg,
    const char* label) {
  HSState st_alg;
  double C_alg[6][6];
  ActiveRegime reg = return_map_3d_comp(p, st_base, eps_target, st_alg, C_alg);
  if (reg != expected_reg) {
    std::fprintf(stderr, "FAIL [%s]: regime=%d != expected=%d\n",
                 label, static_cast<int>(reg), static_cast<int>(expected_reg));
    return false;
  }

  const double delta = 1.0e-7;
  double C_fd[6][6];
  for (int j = 0; j < 6; ++j) {
    double ep[6], em[6];
    for (int i = 0; i < 6; ++i) {
      ep[i] = eps_target[i];
      em[i] = eps_target[i];
    }
    ep[j] += delta;
    em[j] -= delta;
    HSState sp, sm;
    double Cp[6][6], Cm[6][6];
    return_map_3d_comp(p, st_base, ep, sp, Cp);
    return_map_3d_comp(p, st_base, em, sm, Cm);
    for (int i = 0; i < 6; ++i) {
      C_fd[i][j] = (sp.sig[i] - sm.sig[i]) / (2.0 * delta);
    }
  }

  double rel_err = frob_norm_diff(C_alg, C_fd) / std::max(1.0, frob_norm(C_fd));
  if (rel_err > 1.0e-7) {
    std::fprintf(stderr, "FAIL [%s]: FD rel_err=%.3e > 1e-7\n", label, rel_err);
    return false;
  }
  return true;
}

#ifndef LADRUNO_HS_CHECK_PRE_WP268_KERNEL
// WP-282 (G03): initialize_state_with_history, the one OCR/POP initial state of every route.
// Built only against the current header (the pre-WP-268 one has no such function) and printing
// only to stderr, so the WP-268 bit-identity lane, which compares this harness's stdout across
// the two headers, is unchanged (quirk "A new check in ladruno_hs_kernel_check.cpp ...").
//   * INITHIST <id> <p_p> <gamma_p> lines (stderr): parsed by test_ladruno_hs_kernel_cpp.py and
//     compared with tests/ladruno_hs_reference.py at rel 1e-12 (that file's bar for state fields).
//     The table is mirrored there as _G03_INITHIST: keep the two in step.
//   * exit 21 (G03's slot of the WP-282 allocation): the normally consolidated path, the radial
//     path with POP = 0, and the `auto` start at an isotropic -sig0/-sig03 with any OCR / POP
//     (review finding 3), are NOT bit-identical to the memory-free primitive; or a named vertical
//     axis with zero vertical stress does not give sigma_v = 0 (review finding 1).
static bool same_init_state(const HSState& a, const HSState& b) {
  if (std::memcmp(&a.p_p, &b.p_p, sizeof(double)) != 0) return false;
  if (std::memcmp(&a.gamma_p, &b.gamma_p, sizeof(double)) != 0) return false;
  if (std::memcmp(a.sig, b.sig, sizeof(a.sig)) != 0) return false;
  return std::memcmp(&a.void_ratio, &b.void_ratio, sizeof(double)) == 0;
}

static int check_g03_initialize_with_history() {
  struct Case { int id; double c, K0nc, OCR, pop; double sig[6]; int path; };
  const Case cases[] = {
      {1, 0.0, 0.5, 1.0, 50.0, {100.0, 50.0, 50.0, 0.0, 0.0, 0.0}, OCR_PATH_K0NC},        // A
      {2, 0.0, 0.5, 1.5, 0.0, {100.0, 50.0, 50.0, 0.0, 0.0, 0.0}, OCR_PATH_K0NC},         // B
      {3, 0.0, 0.5, 1.5, 0.0, {100.0, 70.0, 70.0, 0.0, 0.0, 0.0}, OCR_PATH_K0NC},         // D
      {4, 0.0, 0.5, 1.5, 0.0, {100.0, 70.0, 70.0, 0.0, 0.0, 0.0}, OCR_PATH_RADIAL},       // D radial
      {5, 0.0, 0.5, 1.0, 50.0, {0.0, 0.0, 0.0, 0.0, 0.0, 0.0}, OCR_PATH_K0NC},            // E
      {6, 10.0, 0.4264, 2.5, 0.0, {95.0, 40.5, 40.5, 0.0, 0.0, 0.0}, OCR_PATH_K0NC},      // c 10 gravity
      {7, 0.0, -1.0, 2.5, 0.0, {100.0, 100.0, 100.0, 21.875, 0.0, 0.0}, OCR_PATH_K0NC},   // sheared: eigen
      {8, 0.0, 0.5, 1.0, 50.0, {100.0, 70.0, 70.0, 0.0, 0.0, 0.0}, OCR_PATH_RADIAL},      // radial, lam = 1.5
      {9, 0.0, -1.0, 2.5, 0.0, {100.0, 100.0, 100.0, 21.875, 0.0, 0.0}, OCR_PATH_RADIAL}, // sheared radial
      {10, 10.0, 0.4264, 1.0, 30.0, {95.0, 40.5, 40.5, 0.0, 0.0, 0.0}, OCR_PATH_RADIAL},  // c 10 radial, POP
      {11, 10.0, 0.4264, 1.0, 30.0, {0.0, 0.0, 0.0, 0.0, 0.0, 0.0}, OCR_PATH_RADIAL},     // stress-free radial
      {12, 0.0, 0.5, 1.2, 50.0, {100.0, 50.0, 50.0, 0.0, 0.0, 0.0}, OCR_PATH_K0NC},       // OCR and POP
  };
  auto host = [](double c, double K0nc, double OCR, double pop) {
    HSParams p;
    p.E50_ref = 35000.0; p.Eoed_ref = 35000.0; p.Eur_ref = 105000.0; p.m = 0.5;
    p.c = c; p.phi_deg = 42.0; p.psi_deg = 12.0; p.K0nc = K0nc; p.OCR = OCR; p.pop = pop;
    return p;
  };
  for (const Case& cs : cases) {
    HSParams p = host(cs.c, cs.K0nc, cs.OCR, cs.pop);
    if (!p.finalize()) return 21;
    HSState st;
    initialize_state_with_history(p, cs.sig, st, cs.path);
    std::cerr << std::setprecision(17) << "INITHIST " << cs.id << " " << st.p_p << " "
              << st.gamma_p << "\n";
    // Aliasing: the stage route passes the state's own stress as the input.
    HSState st_alias;
    for (int i = 0; i < 6; ++i) st_alias.sig[i] = cs.sig[i];
    initialize_state_with_history(p, st_alias.sig, st_alias, cs.path);
    if (!same_init_state(st, st_alias)) {
      std::fprintf(stderr, "FAIL [g03 alias %d]: st.sig as the input changed the result\n", cs.id);
      return 21;
    }
  }

  // Bit-identity with the memory-free primitive: every NC input on both paths, and radial with
  // POP = 0 (the pre-G03 -sig0/-sig03 arithmetic, kept by -ocrPath radial).
  const double sigs[][6] = {{100.0, 50.0, 50.0, 0.0, 0.0, 0.0},
                            {120.0, 60.0, 60.0, 0.0, 0.0, 0.0},
                            {100.0, 80.0, 120.0, 0.0, 0.0, 0.0},
                            {150.0, 95.0, 65.0, 12.0, -8.0, 5.0},
                            {100.0, 100.0, 100.0, 21.875, 0.0, 0.0},
                            {0.0, 0.0, 0.0, 0.0, 0.0, 0.0}};
  for (double c : {0.0, 10.0}) {
    for (const auto& s : sigs) {
      HSParams p_nc = host(c, 0.5, 1.0, 0.0);
      if (!p_nc.finalize()) return 21;
      for (int path : {OCR_PATH_K0NC, OCR_PATH_RADIAL}) {
        HSState a, b;
        initialize_state_with_history(p_nc, s, a, path);
        initialize_state_from_stress(p_nc, s, b);
        if (!same_init_state(a, b)) {
          std::fprintf(stderr, "FAIL [g03 NC bit-identity]: c=%g path=%d p_p %.17g vs %.17g\n", c, path,
                       a.p_p, b.p_p);
          return 21;
        }
      }
      for (double ocr : {1.5, 8.0}) {
        HSParams p_oc = host(c, 0.38, ocr, 0.0);
        if (!p_oc.finalize()) return 21;
        HSState a, b;
        initialize_state_with_history(p_oc, s, a, OCR_PATH_RADIAL);
        initialize_state_from_stress(p_oc, s, b);
        if (!same_init_state(a, b)) {
          std::fprintf(stderr, "FAIL [g03 radial bit-identity]: c=%g OCR=%g p_p %.17g vs %.17g\n", c,
                       ocr, a.p_p, b.p_p);
          return 21;
        }
      }
    }
  }

  // WP-282 review (finding 3): `-ocrPath auto` at an isotropic -sig0/-sig03 START is the pre-WP-282
  // arithmetic bit for bit, the primitive with OCR and POP, also with POP > 0, on the (s, s, 0)
  // start stress of a condensed view and below p_min; the flip takes k0nc.
  if (ocr_path_for_route(OCR_PATH_AUTO_ISO, false) != OCR_PATH_AUTO_ISO ||
      ocr_path_for_route(OCR_PATH_AUTO_ISO, true) != OCR_PATH_K0NC) {
    std::fprintf(stderr, "FAIL [g03 auto route]: ocr_path_for_route(AUTO_ISO)\n");
    return 21;
  }
  const double iso_sigs[][6] = {{73.1, 73.1, 73.1, 0.0, 0.0, 0.0},
                                {100.0, 100.0, 100.0, 0.0, 0.0, 0.0},
                                {73.1, 73.1, 0.0, 0.0, 0.0, 0.0},
                                {0.0, 0.0, 0.0, 0.0, 0.0, 0.0}};
  const double oc_pairs[][2] = {{1.0, 50.0}, {1.2, 50.0}, {1.7, 0.0}};
  for (double c : {0.0, 10.0}) {
    for (const auto& s : iso_sigs) {
      for (const auto& op : oc_pairs) {
        HSParams p_oc = host(c, 0.5, op[0], op[1]);
        if (!p_oc.finalize()) return 21;
        HSState a, b;
        initialize_state_with_history(p_oc, s, a, OCR_PATH_AUTO_ISO);
        initialize_state_from_stress(p_oc, s, b);
        if (!same_init_state(a, b)) {
          std::fprintf(stderr, "FAIL [g03 auto bit-identity]: c=%g OCR=%g POP=%g s=%g,%g,%g p_p %.17g vs %.17g\n",
                       c, op[0], op[1], s[0], s[1], s[2], a.p_p, b.p_p);
          return 21;
        }
      }
    }
  }

  // WP-282 review (finding 1): a named vertical axis with zero vertical stress is sigma_v = 0, so
  // sigma_p = max(OCR 0, 0 + POP) = 0 with POP = 0: the current state, no OC memory (before, a
  // sig_v <= 0 fell back to sigma_1 and seeded sigma_p = OCR sigma_1).
  {
    const double s[6] = {100.0, 0.0, 100.0, 0.0, 0.0, 0.0};
    HSParams p_oc = host(0.0, 0.5, 4.0, 0.0);
    if (!p_oc.finalize()) return 21;
    HSState a, b;
    initialize_state_with_history(p_oc, s, a, OCR_PATH_K0NC, 0.0);
    initialize_state_from_stress(p_oc, s, b, 1.0, 0.0);
    if (!same_init_state(a, b)) {
      std::fprintf(stderr, "FAIL [g03 sig_v = 0]: p_p %.17g vs %.17g\n", a.p_p, b.p_p);
      return 21;
    }
  }
  return 0;
}

// WP-282 (G06): HSParams::zero_step_return, the strength-reduction mode's zero-step return. Built
// only against the current header (the pre-WP-268 one has no such field) and printing only to
// stderr, like the G03 block above.
//   * the Msf update of the material (tan(phi) and c divided by F = 1.5, psi = min(psi, phi), the
//     cap alpha / beta and K0nc kept because they are > 0) applied to a state that is admissible
//     at phi 35 and outside the reduced surfaces (OCR 2, so the cap is not active);
//   * flag off (the shipped default): a zero strain increment is the nil-step shortcut, ELASTIC
//     and the stress bit for bit; else exit 22;
//   * flag on: a non-elastic regime, Theta q - M_c (p + a) <= 1e-9 (p + a) and a finite C_alg;
//     else exit 23;
//   * ZEROSTEP <regime> <sig 6> <gamma_p> <p_p> (stderr): compared with the oracle's
//     return_map_3d on the same inputs by test_ladruno_hs_kernel_cpp.py (rel 1e-12). The inputs
//     are mirrored there as _G06_ZEROSTEP: keep the two in step.
static int check_g06_zero_step() {
  HSParams p;
  p.E50_ref = 35000.0; p.Eoed_ref = 35000.0; p.Eur_ref = 105000.0; p.m = 0.5;
  p.c = 5.0; p.phi_deg = 35.0; p.psi_deg = 5.0;
  if (!p.finalize()) return 22;
  const double sig[6] = {180.0, 80.0, 100.0, 40.0, 0.0, 0.0};
  HSState st;
  initialize_state_from_stress(p, sig, st, 2.0);
  const double F = 1.5;
  HSParams pr = p;
  pr.phi_deg = std::atan(std::tan(p.phi_deg * (kPi / 180.0)) / F) * (180.0 / kPi);
  pr.c       = p.c / F;
  pr.psi_deg = std::min(p.psi_deg, pr.phi_deg);
  if (!pr.finalize()) return 22;
  if (pr.alpha_cap != p.alpha_cap || pr.beta_cap != p.beta_cap || pr.K0nc != p.K0nc) {
    std::fprintf(stderr, "FAIL [g06 frozen cap]: finalize moved alpha, beta or K0nc\n");
    return 22;
  }

  HSState out;
  double C[6][6];
  ActiveRegime reg = return_map_3d_comp(pr, st, st.eps, out, C);
  if (reg != REGIME_ELASTIC || std::memcmp(out.sig, st.sig, sizeof(st.sig)) != 0) {
    std::fprintf(stderr, "FAIL [g06 nil step]: flag off gave regime %d or moved the stress\n",
                 static_cast<int>(reg));
    return 22;
  }

  pr.zero_step_return = true;
  reg = return_map_3d_comp(pr, st, st.eps, out, C);
  double pm = 0.0, q = 0.0, x = 1.0, Th = 1.0, dq[6], dTh[6];
  invariants_and_lode_grad(pr, out.sig, pm, q, x, Th, dq, dTh);
  const double p_hat = pm + pr.a_apex;
  const double f_fail = Th * q - pr.M_c * p_hat;
  bool finite = true;
  for (int i = 0; i < 6; ++i)
    for (int j = 0; j < 6; ++j) finite = finite && std::isfinite(C[i][j]);
  if (reg == REGIME_ELASTIC || reg == REGIME_REFUSED || !(f_fail <= 1.0e-9 * p_hat) || !finite) {
    std::fprintf(stderr, "FAIL [g06 zero-step return]: regime %d f_fail %.6e p_hat %.6e finite %d\n",
                 static_cast<int>(reg), f_fail, p_hat, static_cast<int>(finite));
    return 23;
  }
  std::cerr << std::setprecision(17) << "ZEROSTEP " << static_cast<int>(reg);
  for (int i = 0; i < 6; ++i) std::cerr << " " << out.sig[i];
  std::cerr << " " << out.gamma_p << " " << out.p_p << "\n";
  return 0;
}

// WP-285 (G15, issue 1201): the isotropic cap tangent at a gamma_p-virgin isotropic state (the
// base deck, sig 100 iso, OCR 1, so the committed gamma_p is 0) under the isotropic step
// {2e-3, 2e-3, 2e-3, 0, 0, 0}: q_tr = 0, the isotropic branch, and the tangent-only shear+cap limit
// scale. Prints only to stderr (the WP-268 lane compares stdout across headers), no exit code:
//   * QTR0V <lode> <regime> <36 C_alg entries row by row> (stderr): compared with the oracle's
//     return_map_3d on the same inputs by test_ladruno_hs_kernel_cpp.py (rel 1e-7, the file's
//     tangent-entry bar). The inputs are mirrored there as _G15_QTR0V: keep the two in step.
static void check_g15_qtr0v_tangent() {
  for (int lode : {LODE_MC, LODE_MN}) {
    HSParams p;
    p.E50_ref = 37000.0; p.Eoed_ref = 29600.0; p.Eur_ref = 90000.0; p.m = 0.50; p.c = 5.0;
    p.phi_deg = 38.0; p.psi_deg = 10.0; p.K0nc = 0.38; p.lode_shape = lode;
    if (!p.finalize()) continue;
    const double sig_iso[6] = {100.0, 100.0, 100.0, 0.0, 0.0, 0.0};
    const double e_iso[6]   = {2.0e-3, 2.0e-3, 2.0e-3, 0.0, 0.0, 0.0};
    HSState st, out;
    initialize_state_from_stress(p, sig_iso, st, 1.0);
    double C[6][6];
    ActiveRegime reg = return_map_3d_comp(p, st, e_iso, out, C);
    std::cerr << std::setprecision(17) << "QTR0V " << lode << " " << static_cast<int>(reg);
    for (int i = 0; i < 6; ++i)
      for (int j = 0; j < 6; ++j) std::cerr << " " << C[i][j];
    std::cerr << "\n";
  }
}

// WP-285 (G08): the HSsmall extended-Masing rejoin measures the deviatoric strain since the last
// small-strain reset (HSState::e_dev_ref). Built only against the current header (the pre-WP-268
// one has no e_dev_ref) and printing only to stderr (the WP-268 lane compares stdout):
//   * exit 25 (G08's slots of the WP-285 allocation are 24-25): initialize_state_from_stress does
//     not zero e_dev_ref;
//   * exit 24: a staged point A (initialize_state_with_history on the flip's route, then the
//     flip's restore of LadrunoHS::applyStageTransition: eps = eps0, e_dev = e_dev_ref =
//     dev(eps0)) and its -sig03 twin B (the start route, eps = 0) at the same stress, driven by the
//     same strain increments through return_map_3d_comp, differ by more than 1e-10 relative
//     (max_k |sig_A - sig_B|_inf / max_k |sig_A|_inf; the oracle measures 0 and 4.8e-14);
//   * ORIGIN <id> <regime> <sig 6> <gamma_hist_max> <H 00 11 22 01 12 02> <is_virgin> (stderr):
//     A at the end of each path, compared with tests/ladruno_hs_reference.py by
//     test_ladruno_hs_kernel_cpp.py at rel 1e-12 (state values only). The inputs are mirrored
//     there as _G08_ORIGIN: keep the two in step.
// Paths (kernel sign, compression positive; the gamma grid g = a + (b - a) k / n, mirrored):
//   1  OCR 20, stiff p (paraelastic): gamma 0 -> 1e-4 (10) -> -1e-4 (20) -> 2e-4 (30), eps_yy fixed
//      (the T4 flip leg of tests/test_wp285_g08_hssmall_strain_origin.py);
//   2  normally consolidated: gamma 0 -> 1e-4 (10) -> -1e-4 (20) -> 1.5e-4 (25), eps_yy += 0.2 x
//      cumulative |dgamma| (the T1 compaction twin).
static int check_g08_strain_origin() {
  {
    HSParams p;
    p.E50_ref = 40000.0; p.Eoed_ref = 40000.0; p.Eur_ref = 120000.0; p.m = 0.5;
    p.c = 1.0; p.phi_deg = 35.0; p.psi_deg = 5.0;
    if (!p.finalize()) return 25;
    HSState st;
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j) st.e_dev_ref[i][j] = 1.0;
    const double sig[6] = {100.0, 50.0, 60.0, 5.0, 0.0, 0.0};
    initialize_state_from_stress(p, sig, st);
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
        if (st.e_dev_ref[i][j] != 0.0) {
          std::fprintf(stderr, "FAIL [g08 init]: e_dev_ref[%d][%d] = %.3e after initialize_state_from_stress\n",
                       i, j, st.e_dev_ref[i][j]);
          return 25;
        }
  }
  const double sig[6]  = {74.3447, 174.3447, 74.3447, 0.0, 0.0, 0.0};
  const double eps0[6] = {0.0, 1.0e-3, 0.0, 0.0, 0.0, 0.0};
  for (int id : {1, 2}) {
    HSParams p;
    p.E50_ref = 40000.0; p.Eoed_ref = 40000.0; p.Eur_ref = 120000.0; p.m = 0.5;
    p.c = 1.0; p.phi_deg = 35.0; p.psi_deg = 5.0;
    p.use_small_strain = true; p.G0_ref = 150000.0; p.gamma_07 = 2.0e-4;
    if (id == 1) { p.OCR = 20.0; p.stiff_stress = STIFF_MEAN_P; }
    if (!p.finalize()) return 24;
    HSState a, b;
    initialize_state_with_history(p, sig, a, ocr_path_for_route(OCR_PATH_K0NC, true));
    for (int i = 0; i < 6; ++i) a.eps[i] = eps0[i];
    const double ev = (eps0[0] + eps0[1] + eps0[2]) / 3.0;
    a.e_dev[0][0] = eps0[0] - ev;
    a.e_dev[1][1] = eps0[1] - ev;
    a.e_dev[2][2] = eps0[2] - ev;
    a.e_dev[0][1] = a.e_dev[1][0] = 0.5 * eps0[3];
    a.e_dev[1][2] = a.e_dev[2][1] = 0.5 * eps0[4];
    a.e_dev[0][2] = a.e_dev[2][0] = 0.5 * eps0[5];
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j) a.e_dev_ref[i][j] = a.e_dev[i][j];
    initialize_state_with_history(p, sig, b, ocr_path_for_route(ocr_path_default(true, sig), false));
    const double ga = 1.0e-4, cc = (id == 1) ? 0.0 : 0.2;
    const int n_leg[3] = {10, 20, (id == 1) ? 30 : 25};
    const double ends[4] = {0.0, ga, -ga, (id == 1) ? 2.0e-4 : 1.5e-4};
    double cum = 0.0, gp = 0.0, smax = 0.0, dmax = 0.0;
    ActiveRegime reg = REGIME_ELASTIC;
    for (int l = 0; l < 3; ++l) {
      const int n = n_leg[l];
      for (int k = 1; k <= n; ++k) {
        const double g = ends[l] + (ends[l + 1] - ends[l]) * k / n;
        cum += std::fabs(g - gp);
        gp = g;
        const double ea[6] = {0.0, eps0[1] + cc * cum, 0.0, g, 0.0, 0.0};
        const double eb[6] = {0.0, cc * cum, 0.0, g, 0.0, 0.0};
        HSState an, bn;
        double C[6][6];
        reg = return_map_3d_comp(p, a, ea, an, C);
        return_map_3d_comp(p, b, eb, bn, C);
        a = an;
        b = bn;
        for (int i = 0; i < 6; ++i) {
          smax = std::max(smax, std::fabs(a.sig[i]));
          dmax = std::max(dmax, std::fabs(a.sig[i] - b.sig[i]));
        }
      }
    }
    if (!(dmax <= 1.0e-10 * smax)) {
      std::fprintf(stderr, "FAIL [g08 twin %d]: max|sig_A - sig_B| = %.3e (rel %.3e > 1e-10)\n", id, dmax,
                   dmax / smax);
      return 24;
    }
    std::cerr << std::setprecision(17) << "ORIGIN " << id << " " << static_cast<int>(reg);
    for (int i = 0; i < 6; ++i) std::cerr << " " << a.sig[i];
    std::cerr << " " << a.gamma_hist_max << " " << a.H_hist[0][0] << " " << a.H_hist[1][1] << " "
              << a.H_hist[2][2] << " " << a.H_hist[0][1] << " " << a.H_hist[1][2] << " " << a.H_hist[0][2]
              << " " << (a.is_virgin ? 1 : 0) << "\n";
  }
  return 0;
}

// WP-285 (G14): -substep, the modified-Euler substepping of the stiffness scale with local error
// control (return_map_3d_comp_substep). Built only against the current header (the pre-WP-268 one
// has no driver) and printing only to stderr (the WP-268 lane compares stdout). Exit codes 26-29
// (the WP-285 allocation: G08 24-25, G14 26-29, G07 33). The bars of 26, 27, 28a and 29 are the G14
// spec's (fixed before any run, from its prototype g14_proto.cpp); 28b, 28c and the projection and
// wild-increment criteria were added for the critic's corrections and fixed 2026-12-10 on a
// scratch copy of the kernel, before the first run against the fork header:
//   26  K = 1: the returned tangent, the exact derivative of pass 2 with ds_m/deps, against a
//       central FD (delta 1e-7) of the one-substep map (schedule {1}), Frobenius relative <= 1e-6,
//       -cornerSens fd and dual; each case must take exactly one substep. Prototype 1.6e-10 to
//       4.0e-7; without the ds_m/deps term 7.6e-4 to 7.6e-3, so the bar discriminates. No
//       stress-free state and no |deps| < 1e-4 (the central FD truncation there is 6e-4).
//   27  K > 1: the returned forward-FD tangent against a central FD (delta 1e-7) of the map with
//       the accepted schedule frozen, Frobenius relative <= 1e-4; each case must take more than one
//       substep. Prototype 2.6e-8 to 3.1e-5 (regime 4, the error scales with the FD step); the
//       free-schedule derivative is 2.2e-3 to 1.8e-2 off and the last-substep tangent 6.5e-2 to 0.69.
//   28  identities, bit for bit (memcmp): (a) a ZERO increment gives return_map_3d_comp's stress,
//       tangent and regime (4 stresses x mc/mn x HS/HSsmall, zero_step_return off: with it on, a
//       zero step from an inadmissible stress is a real return, see (c)); (b) the
//       first pass of the first substep, return_map_3d_comp with s_override = stiffness_scale_at of
//       the committed stress, is return_map_3d_comp for nonzero increments too (the helper repeats
//       the kernel's s_n arithmetic; 16 states x 4 increments x fd/dual); (c) the strength-reduction
//       mode (check_g06_zero_step's state and reduction): a zero increment is the default map bit for
//       bit (the driver hands it over: substepping a zero step repeats it at every Tb, 13 substeps
//       and one forced on the scratch kernel, and ends on a nil substep reported ELASTIC); three
//       nonzero increments from the now inadmissible stress are projected first (projected = 1)
//       and never fail the error test at dT_min (min_refused = 0), end inside the reduced failure
//       surface (G06's bar Theta q - M_c (p + a) <= 1e-9 (p + a)) with a finite tangent. Without
//       the projection in this mode the first substep fails it at dT_min (forced = 1 on the
//       scratch kernel; since the review a refusal).
//   29  stress-free cohesionless sand (p_n = 0 < p_cut = p_min): every call projects first (zero
//       strain; p >= p_cut after it, the guard the driver refuses on), sigma_33(eps_33) on 25 points
//       in [5.8e-4, 6.4e-4] is continuous: max neighbour difference <= 2 x the mean (without the
//       projection the prototype gives about 25, a jump of 0.198 against 0.008, where K changes
//       from 89 to 95; 12 on the scratch kernel with this check's spacing); and a wild increment
//       (|deps| = 4.99, just under the default map's refusal at 5) ends, refused or finite, within 16384 attempts and 30 s wall clock (the worst case is
//       16384 attempts x 2 return maps plus 6 x 2 x 4097 frozen re-runs, about 82k maps; 30 s
//       catches a hang, not a slow machine). (e) review round 1: a substep that still fails its
//       error test at dT_min REFUSES (REGIME_REFUSED, min_refused = 1), never force-accepted (the
//       bounded-work rule; SANISAND WP-127 finding C / WP-129). Fixed before the run from the
//       pre-review kernel's counts (e86a8a3f8): the stress-free oedometer increments clay e33 = 0.12
//       (5 substeps forced) and sand e33 = 0.02 (11 forced) must refuse; clay 0.08 and sand 0.012
//       (none forced: their schedules never reach dT_min with err > tol) must be accepted with
//       min_refused = 0.
//   SUBSTEP <check> <case> <values> lines on stderr, read by test_ladruno_hs_kernel_cpp.py.
static bool g14_same_state(const HSState& a, const HSState& b) {
  return std::memcmp(a.sig, b.sig, sizeof(a.sig)) == 0 && std::memcmp(a.eps, b.eps, sizeof(a.eps)) == 0 &&
         std::memcmp(&a.gamma_p, &b.gamma_p, sizeof(double)) == 0 &&
         std::memcmp(&a.p_p, &b.p_p, sizeof(double)) == 0 &&
         std::memcmp(&a.void_ratio, &b.void_ratio, sizeof(double)) == 0 &&
         std::memcmp(a.e_dev, b.e_dev, sizeof(a.e_dev)) == 0 &&
         std::memcmp(a.H_hist, b.H_hist, sizeof(a.H_hist)) == 0 && a.is_virgin == b.is_virgin &&
         std::memcmp(&a.gamma_hist_max, &b.gamma_hist_max, sizeof(double)) == 0 &&
         std::memcmp(a.e_dev_ref, b.e_dev_ref, sizeof(a.e_dev_ref)) == 0;
}

static HSParams g14_clay(int corner, bool small) {
  HSParams p;
  p.E50_ref = 3000.0; p.Eoed_ref = 2000.0; p.Eur_ref = 12000.0; p.m = 1.0; p.c = 4.0;
  p.phi_deg = 23.0; p.psi_deg = 0.0; p.nu_ur = 0.2; p.p_ref = 100.0; p.Rf = 0.9; p.K0nc = 0.61;
  if (small) { p.use_small_strain = true; p.G0_ref = 30000.0; p.gamma_07 = 2.0e-4; }
  p.corner_sens = corner;
  p.substep_exp = 4;
  return p;
}

// central FD (delta 1e-7) of the substepped map with the schedule `sched` frozen
static void g14_central_fd(const HSParams& p, const HSState& st, const double eps[6],
                           const std::vector<double>& sched, double Cfd[6][6], bool& ok) {
  const double d = 1.0e-7;
  ok = true;
  for (int j = 0; j < 6; ++j) {
    double ep[6], em[6];
    for (int i = 0; i < 6; ++i) { ep[i] = eps[i]; em[i] = eps[i]; }
    ep[j] += d;
    em[j] -= d;
    HSState sp, sm;
    double Cp[6][6], Cm[6][6];
    HSSubstepInfo ip, im;
    if (return_map_3d_comp_substep_run(p, st, ep, sp, Cp, ip, &sched, nullptr) == REGIME_REFUSED ||
        return_map_3d_comp_substep_run(p, st, em, sm, Cm, im, &sched, nullptr) == REGIME_REFUSED) {
      ok = false;
      return;
    }
    for (int i = 0; i < 6; ++i) Cfd[i][j] = (sp.sig[i] - sm.sig[i]) / (2.0 * d);
  }
}

static int check_g14_substep() {
  std::cerr << std::setprecision(6);
  const double zero6[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
  const double s200[6]  = {200.0, 122.0, 122.0, 0.0, 0.0, 0.0};
  const double s10[6]   = {10.0, 10.0, 10.0, 0.0, 0.0, 0.0};
  const double e_k1a[6] = {3e-5, -1e-5, 2e-4, 2e-5, -1e-5, 5e-6};
  const double e_k1b[6] = {-1e-5, 0.0, -2e-5, 1e-5, 0.0, 0.0};
  const double e_k1c[6] = {1e-4, 1e-4, 1e-4, 0.0, 0.0, 0.0};
  const double e_gen[6] = {3e-3, -1e-3, 2e-2, 2e-3, -1e-3, 5e-4};
  const double e_unl[6] = {-1e-3, 0.0, -2e-3, 1e-3, 0.0, 0.0};
  const double e_oed[6] = {0.0, 0.0, 2e-2, 0.0, 0.0, 0.0};

  // ---- 26: K = 1 --------------------------------------------------------------------------
  for (int corner : {CORNER_SENS_FD, CORNER_SENS_DUAL}) {
    HSParams p = g14_clay(corner, false), ps = g14_clay(corner, true);
    if (!p.finalize() || !ps.finalize()) return 26;
    HSState k0, k0s, i10;
    initialize_state_with_history(p, s200, k0, OCR_PATH_K0NC);
    initialize_state_with_history(ps, s200, k0s, OCR_PATH_K0NC);
    initialize_state_with_history(p, s10, i10, OCR_PATH_AUTO_ISO);
    struct Case { const char* name; const HSParams* p; const HSState* st; const double* e; };
    const Case cases[] = {{"k0_200_k1a", &p, &k0, e_k1a}, {"k0_200_k1b", &p, &k0, e_k1b},
                          {"k0_200_k1c", &p, &k0, e_k1c}, {"hss_k0_200_k1b", &ps, &k0s, e_k1b},
                          {"sig10_k1a", &p, &i10, e_k1a}};
    for (const Case& c : cases) {
      HSState out;
      double C[6][6], Cfd[6][6];
      HSSubstepInfo info;
      std::vector<double> sched;
      const ActiveRegime reg = return_map_3d_comp_substep(*c.p, *c.st, c.e, out, C, &info, &sched);
      if (reg == REGIME_REFUSED || info.accepted != 1) {
        std::fprintf(stderr, "FAIL [g14 26 %s corner %d]: regime %d, K = %d (want 1)\n", c.name, corner,
                     static_cast<int>(reg), info.accepted);
        return 26;
      }
      const std::vector<double> one(1, 1.0);
      bool ok = false;
      g14_central_fd(*c.p, *c.st, c.e, one, Cfd, ok);
      const double rel = ok ? frob_norm_diff(C, Cfd) / frob_norm(Cfd) : 1.0;
      std::cerr << "SUBSTEP 26 " << c.name << " " << corner << " " << static_cast<int>(reg) << " "
                << info.accepted << " " << rel << "\n";
      if (!(rel <= 1.0e-6)) {
        std::fprintf(stderr, "FAIL [g14 26 %s corner %d]: |C - FD| / |FD| = %.3e > 1e-6\n", c.name, corner, rel);
        return 26;
      }
    }
  }

  // ---- 27: K > 1 --------------------------------------------------------------------------
  {
    HSParams p = g14_clay(CORNER_SENS_FD, false), ps = g14_clay(CORNER_SENS_FD, true);
    if (!p.finalize() || !ps.finalize()) return 27;
    HSState fr, k0, k0s, i10;
    initialize_state_with_history(p, zero6, fr, OCR_PATH_K0NC);
    initialize_state_with_history(p, s200, k0, OCR_PATH_K0NC);
    initialize_state_with_history(ps, s200, k0s, OCR_PATH_K0NC);
    initialize_state_with_history(p, s10, i10, OCR_PATH_AUTO_ISO);
    struct Case { const char* name; const HSParams* p; const HSState* st; const double* e; };
    const Case cases[] = {{"free_oed", &p, &fr, e_oed},       {"sig10_oed", &p, &i10, e_oed},
                          {"sig10_gen", &p, &i10, e_gen},     {"k0_200_unl", &p, &k0, e_unl},
                          {"k0_200_gen", &p, &k0, e_gen},     {"hss_k0_200_gen", &ps, &k0s, e_gen},
                          {"hss_k0_200_unl", &ps, &k0s, e_unl}};
    for (const Case& c : cases) {
      HSState out;
      double C[6][6], Cfd[6][6];
      HSSubstepInfo info;
      std::vector<double> sched;
      const ActiveRegime reg = return_map_3d_comp_substep(*c.p, *c.st, c.e, out, C, &info, &sched);
      if (reg == REGIME_REFUSED || info.accepted < 2 || static_cast<int>(sched.size()) != info.accepted ||
          info.tangent_fallback != 0) {
        std::fprintf(stderr, "FAIL [g14 27 %s]: regime %d, K = %d, schedule %d, fallback %d\n", c.name,
                     static_cast<int>(reg), info.accepted, static_cast<int>(sched.size()), info.tangent_fallback);
        return 27;
      }
      bool ok = false;
      g14_central_fd(*c.p, *c.st, c.e, sched, Cfd, ok);
      const double rel = ok ? frob_norm_diff(C, Cfd) / frob_norm(Cfd) : 1.0;
      std::cerr << "SUBSTEP 27 " << c.name << " " << static_cast<int>(reg) << " " << info.accepted << " "
                << info.rejected << " " << rel << "\n";
      if (!(rel <= 1.0e-4)) {
        std::fprintf(stderr, "FAIL [g14 27 %s]: |C - FD| / |FD| = %.3e > 1e-4\n", c.name, rel);
        return 27;
      }
    }
  }

  // ---- 28: identities ---------------------------------------------------------------------
  {
    const double sigs[4][6] = {{150.0, 95.0, 65.0, 12.0, -8.0, 5.0}, {100.0, 38.0, 38.0, 0.0, 0.0, 0.0},
                               {100.0, 100.0, 100.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 0.0, 0.0, 0.0, 0.0}};
    const double incs[4][6] = {{-1.0e-4, 5.0e-5, 5.0e-5, -2.0e-5, 1.0e-5, -1.0e-5},
                               {1.2e-3, -4.0e-4, -5.0e-4, 3.0e-4, -1.0e-4, 1.0e-4},
                               {2.0e-3, 1.9e-3, 1.8e-3, 1.0e-4, -5.0e-5, 5.0e-5},
                               {1.5e-3, 0.0, 0.0, 1.0e-4, -5.0e-5, 3.0e-5}};
    int n_zero = 0, n_first = 0;
    for (int lode : {LODE_MC, LODE_MN})
      for (int small : {0, 1})
        for (int corner : {CORNER_SENS_FD, CORNER_SENS_DUAL}) {
          HSParams p;
          p.E50_ref = 37000.0; p.Eoed_ref = 29600.0; p.Eur_ref = 90000.0; p.m = 0.5; p.c = 5.0;
          p.phi_deg = 38.0; p.psi_deg = 10.0; p.K0nc = 0.38; p.lode_shape = lode; p.corner_sens = corner;
          if (small) { p.use_small_strain = true; p.G0_ref = 150000.0; p.gamma_07 = 2.0e-4; }
          p.substep_exp = 4;
          if (!p.finalize()) return 28;
          for (const auto& sg : sigs) {
            HSState st;
            initialize_state_from_stress(p, sg, st, 1.5);
            if (corner == CORNER_SENS_FD) {   // (a) zero increment (no corner tangent there)
              HSState a, b;
              double Ca[6][6], Cb[6][6];
              const ActiveRegime ra = return_map_3d_comp(p, st, st.eps, a, Ca);
              HSSubstepInfo info;
              const ActiveRegime rb = return_map_3d_comp_substep(p, st, st.eps, b, Cb, &info);
              if (ra != rb || !g14_same_state(a, b) || std::memcmp(Ca, Cb, sizeof(Ca)) != 0 || info.accepted != 1) {
                std::fprintf(stderr, "FAIL [g14 28a lode %d small %d sig %g]: regime %d vs %d, K %d\n", lode, small,
                             sg[0], static_cast<int>(ra), static_cast<int>(rb), info.accepted);
                return 28;
              }
              ++n_zero;
            }
            for (const auto& de : incs) {   // (b) first pass == default map, nonzero increments
              double e[6];
              for (int i = 0; i < 6; ++i) e[i] = st.eps[i] + de[i];
              double g[6];
              const double s_a = stiffness_scale_at(p, st.sig, g);
              HSReturnHooks hk;
              hk.s_override = &s_a;
              HSState a, b;
              double Ca[6][6], Cb[6][6];
              const ActiveRegime ra = return_map_3d_comp(p, st, e, a, Ca);
              const ActiveRegime rb = return_map_3d_comp(p, st, e, b, Cb, true, hk);   // doTangent (WP-260c2), hooks
              if (ra != rb || !g14_same_state(a, b) || std::memcmp(Ca, Cb, sizeof(Ca)) != 0) {
                std::fprintf(stderr, "FAIL [g14 28b lode %d small %d corner %d sig %g]: regime %d vs %d\n", lode,
                             small, corner, sg[0], static_cast<int>(ra), static_cast<int>(rb));
                return 28;
              }
              ++n_first;
            }
          }
        }
    std::cerr << "SUBSTEP 28 identity " << n_zero << " " << n_first << "\n";
    // (c) the strength-reduction zero step, declared (check_g06_zero_step's state and reduction)
    HSParams p;
    p.E50_ref = 35000.0; p.Eoed_ref = 35000.0; p.Eur_ref = 105000.0; p.m = 0.5;
    p.c = 5.0; p.phi_deg = 35.0; p.psi_deg = 5.0;
    if (!p.finalize()) return 28;
    const double sig[6] = {180.0, 80.0, 100.0, 40.0, 0.0, 0.0};
    HSState st;
    initialize_state_from_stress(p, sig, st, 2.0);
    HSParams pr = p;
    pr.phi_deg = std::atan(std::tan(p.phi_deg * (kPi / 180.0)) / 1.5) * (180.0 / kPi);
    pr.c       = p.c / 1.5;
    pr.psi_deg = std::min(p.psi_deg, pr.phi_deg);
    pr.zero_step_return = true;
    pr.substep_exp = 4;
    if (!pr.finalize()) return 28;
    {   // zero increment: the default map, bit for bit
      HSState a, b;
      double Ca[6][6], Cb[6][6];
      HSSubstepInfo info;
      const ActiveRegime ra = return_map_3d_comp(pr, st, st.eps, a, Ca);
      const ActiveRegime rb = return_map_3d_comp_substep(pr, st, st.eps, b, Cb, &info);
      std::cerr << "SUBSTEP 28 srf_zero " << static_cast<int>(ra) << " " << static_cast<int>(rb) << " "
                << info.accepted << "\n";
      if (ra != rb || ra == REGIME_ELASTIC || !g14_same_state(a, b) || std::memcmp(Ca, Cb, sizeof(Ca)) != 0) {
        std::fprintf(stderr, "FAIL [g14 28c srf zero step]: regime %d vs %d\n", static_cast<int>(ra),
                     static_cast<int>(rb));
        return 28;
      }
    }
    for (const double* de : {e_k1a, e_k1b, e_unl}) {   // nonzero: projected first, no dT_min failure
      double e[6];
      for (int i = 0; i < 6; ++i) e[i] = st.eps[i] + de[i];
      HSState out;
      double C[6][6];
      HSSubstepInfo info;
      const ActiveRegime reg = return_map_3d_comp_substep(pr, st, e, out, C, &info);
      double pm = 0.0, q = 0.0, x = 1.0, Th = 1.0, dq[6], dTh[6];
      invariants_and_lode_grad(pr, out.sig, pm, q, x, Th, dq, dTh);
      const double p_hat = pm + pr.a_apex;
      const double f_fail = Th * q - pr.M_c * p_hat;
      bool finite = true;
      for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j) finite = finite && std::isfinite(C[i][j]);
      std::cerr << "SUBSTEP 28 srf " << static_cast<int>(reg) << " " << info.accepted << " " << info.rejected
                << " " << info.min_refused << " " << info.projected << " " << f_fail / p_hat << "\n";
      if (reg == REGIME_REFUSED || info.projected != 1 || info.min_refused != 0 || !(f_fail <= 1.0e-9 * p_hat) ||
          !finite) {
        std::fprintf(stderr, "FAIL [g14 28c srf]: regime %d projected %d min_refused %d f_fail %.6e finite %d\n",
                     static_cast<int>(reg), info.projected, info.min_refused, f_fail, static_cast<int>(finite));
        return 28;
      }
    }
  }

  // ---- 29: stress-free sand, projection, continuity; wild increments ---------------------
  {
    HSParams p;
    p.E50_ref = 30000.0; p.Eoed_ref = 30000.0; p.Eur_ref = 90000.0; p.m = 0.5; p.c = 0.0;
    p.phi_deg = 35.0; p.psi_deg = 5.0; p.substep_exp = 4;
    if (!p.finalize()) return 29;
    HSState st;
    initialize_state_with_history(p, zero6, st, OCR_PATH_K0NC);
    const double p_cut = std::max(p.p_min - p.a_apex, -p.sigma_t);
    {
      HSState out;
      double C[6][6];
      HSSubstepInfo info;
      const ActiveRegime reg = return_map_3d_comp_substep(p, st, st.eps, out, C, &info);
      const double pm = (out.sig[0] + out.sig[1] + out.sig[2]) / 3.0;
      if (reg == REGIME_REFUSED || info.projected != 1 || !(pm >= p_cut - 1.0e-12 * std::max(1.0, std::abs(p_cut)))) {
        std::fprintf(stderr, "FAIL [g14 29 projection]: regime %d projected %d p %.6e p_cut %.6e\n",
                     static_cast<int>(reg), info.projected, pm, p_cut);
        return 29;
      }
    }
    double prev = 0.0, dmax = 0.0, dsum = 0.0;
    for (int k = 0; k < 25; ++k) {
      const double e33 = 5.8e-4 + (6.4e-4 - 5.8e-4) * k / 24.0;
      const double e[6] = {0.0, 0.0, e33, 0.0, 0.0, 0.0};
      HSState out;
      double C[6][6];
      HSSubstepInfo info;
      if (return_map_3d_comp_substep(p, st, e, out, C, &info) == REGIME_REFUSED || info.projected != 1) {
        std::fprintf(stderr, "FAIL [g14 29 continuity]: point %d refused or not projected\n", k);
        return 29;
      }
      if (k > 0) {
        const double d = std::fabs(out.sig[2] - prev);
        dmax = std::max(dmax, d);
        dsum += d;
      }
      prev = out.sig[2];
    }
    const double ratio = dmax / (dsum / 24.0);
    std::cerr << "SUBSTEP 29 continuity " << ratio << " " << dmax << "\n";
    if (!(ratio <= 2.0)) {
      std::fprintf(stderr, "FAIL [g14 29 continuity]: max/mean neighbour difference %.3f > 2\n", ratio);
      return 29;
    }

    HSParams pc = g14_clay(CORNER_SENS_FD, false);
    if (!pc.finalize()) return 29;
    HSState k0;
    initialize_state_with_history(pc, s200, k0, OCR_PATH_K0NC);
    const double a = 4.99, u = 1.0 / std::sqrt(6.0);
    const double wild[3][6] = {{0.0, 0.0, a, 0.0, 0.0, 0.0}, {a * u, -a * u, a * u, a * u, -a * u, a * u},
                               {0.0, 0.0, -a, 0.0, 0.0, 0.0}};
    const auto t0 = std::chrono::steady_clock::now();
    int w = 0;
    for (const auto& de : wild) {
      for (int base = 0; base < 2; ++base) {
        const HSParams& pp = base ? p : pc;
        const HSState& s0 = base ? st : k0;
        double e[6];
        for (int i = 0; i < 6; ++i) e[i] = s0.eps[i] + de[i];
        HSState out;
        double C[6][6];
        HSSubstepInfo info;
        const ActiveRegime reg = return_map_3d_comp_substep(pp, s0, e, out, C, &info);
        bool finite = true;
        for (int i = 0; i < 6; ++i) finite = finite && std::isfinite(out.sig[i]);
        std::cerr << "SUBSTEP 29 wild " << w << " " << base << " " << static_cast<int>(reg) << " " << info.accepted
                  << " " << info.rejected << " " << info.min_refused << "\n";
        if ((reg != REGIME_REFUSED && !finite) || info.accepted + info.rejected > 16384) {
          std::fprintf(stderr, "FAIL [g14 29 wild %d %d]: regime %d finite %d attempts %d\n", w, base,
                       static_cast<int>(reg), static_cast<int>(finite), info.accepted + info.rejected);
          return 29;
        }
      }
      ++w;
    }
    const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cerr << "SUBSTEP 29 wall " << secs << "\n";
    if (!(secs <= 30.0)) {
      std::fprintf(stderr, "FAIL [g14 29 wild]: %.1f s > 30 s\n", secs);
      return 29;
    }

    // (e) review round 1: the error test failed at dT_min refuses (see the block comment)
    HSState fr_c;
    initialize_state_with_history(pc, zero6, fr_c, OCR_PATH_K0NC);
    struct DtCase { const char* name; const HSParams* p; const HSState* s0; double e33; bool refuse; };
    const DtCase dcases[] = {{"clay_0.12", &pc, &fr_c, 0.12, true}, {"clay_0.08", &pc, &fr_c, 0.08, false},
                             {"sand_0.02", &p, &st, 0.02, true},    {"sand_0.012", &p, &st, 0.012, false}};
    for (const DtCase& c : dcases) {
      double e[6];
      for (int i = 0; i < 6; ++i) e[i] = c.s0->eps[i];
      e[2] += c.e33;
      HSState out;
      double C[6][6];
      HSSubstepInfo info;
      const ActiveRegime reg = return_map_3d_comp_substep(*c.p, *c.s0, e, out, C, &info);
      std::cerr << "SUBSTEP 29 dtmin " << c.name << " " << static_cast<int>(reg) << " " << info.accepted << " "
                << info.rejected << " " << info.min_refused << "\n";
      const bool refused = (reg == REGIME_REFUSED);
      if (refused != c.refuse || info.min_refused != (c.refuse ? 1 : 0)) {
        std::fprintf(stderr, "FAIL [g14 29 dtmin %s]: regime %d min_refused %d (want %s)\n", c.name,
                     static_cast<int>(reg), info.min_refused, c.refuse ? "a refusal at dT_min" : "accepted");
        return 29;
      }
    }
  }
  return 0;
}

// WP-285 (G07 floor, owner decision 2026-12-10: "keep a 1e-3*C_e tangent floor at a fully detached
// tension point, in both apex cases. Only the tangent changes"). A tension return of
// solve_tension_corner in mode 2 (q on the failure line at p_cut) or 5 (failure line and cap) pins p
// AND q independently of the trial, so its consistent tangent annihilates the meridional plane (bulk
// and radial deviator; along an axisymmetric deviator, e.g. an oedometer, every strain): that is
// "fully detached", and return_map_3d_comp adds 1e-3 C_e (the predictor tangent, the pre-G07 apex
// floor) to it. Modes 0 (q = q_tr) and 1 (shear root) keep a deviatoric stiffness and get nothing.
// WP-1368: so do modes 3 (cap) and 4 (shear and cap), because the cap hardens at the cut. Mode 3 is
// detached only with a frozen cap (tf_frozen: a c' = 0 step that starts below the pressure floor).
// Exit 34. Bars, fixed 2026-12-10 before the first run against the floored header:
//   (i)   every tension return of the scenarios below: regime and HSState (g14_same_state) bit for bit
//         equal to the no-floor computation (HSReturnHooks::tension_floor = false);
//   (ii)  detached (mode 2/5, by the solver's selection done again here, tf_mode, tf_detached): C_alg[i][j] ==
//         C_nofloor[i][j] + 1e-3 * C_e[i][j] for all 36 entries (==, C_e from the kernel's trial
//         arithmetic copied call for call); not detached (mode 0/1/3/4): memcmp(C_alg, C_nofloor) == 0;
//   (iii) doTangent = false at a detached return leaves C_alg untouched (a sentinel survives) and gives
//         the same state;
//   (iv)  per lode shape, every mode 0..5 is exercised at least once (case b: p_cut above the floored
//         apex; 0..3 before WP-1368);
//   (v)   the WP-282 bare InitialStateAnalysis-off oedometer state with c' = 1 (30000/30000/90000 m 0.5
//         phi 35 psi 5 nu 0.2, gravity 100 kPa from the stress-free start in 10 steps, then the trial
//         at zero strain) is detached; its C_yy is printed with and without the floor;
//   (vi)  WP-285 G07 (bars fixed 2026-12-10 before the first G07 run): case (a), p_cut at the floored
//         apex p_min - a, which G07 routes through solve_tension_corner too -- the sigma_t = 10 c cot
//         phi deck (the old exit-7 states), the T5 deck (c 0.02, phi 27.47, psi 27.47 and 0: c cot phi
//         0.0385 < p_min 0.1) and c = 0 -- obeys (i) and (ii), with at least one detached return per
//         lode shape; and the same oedometer state with c' = 0 (the WP-282 deck itself) is detached.
//   (vii) WP-285 G07 floor at the stress-free c' = 0 apex point (owner decision 2026-12-10, part 3:
//         "Floor it: floor mode 0 only where q_lim = 0, the stress-free c' = 0 point"; bars fixed
//         before the first run). A mode-0 return whose q_lim (the solver's own min(q_fail, q_cap),
//         copied in tf_mode) is exactly 0.0 -- the cap collapsed to the apex at p_cut, so q_tr == 0
//         there and every q_tr > 0 is mode 3 (frozen cap) -- is detached too. Rows from the stress-free state of the
//         (v)/(vi) decks: sf_c0_zero (c' = 0, zero increment: mode 0, q_lim == 0, detached, the floor
//         form exactly), sf_c0_isoe / sf_c0_isoc (isotropic extension / compression 1e-6: detached,
//         mode 0 at q_lim 0 or mode 3, as rounding gives), sf_c1_zero / sf_c1_isoe (c' = 1: mode 0 with
//         q_lim > 0, NOT detached, memcmp-unchanged), each also obeying (i). The boundary of the rule
//         (review round 1, bars fixed before the run): the c' = 0 deck at sigma = (3/32) I (exactly
//         isotropic, below p_cut = p_min) with the cap NOT collapsed, zero increment: sf_c0_hard
//         (p_p = p_min (1 + 1e-12): 0 < q_lim < 1e-6, 2.4e-7) and sf_c0_ulp (p_p = nextafter(p_min),
//         the smallest positive q_lim of the deck: 0 < q_lim < 1e-8), both mode 0, NOT detached,
//         memcmp-unchanged: a toleranced trigger (q_lim < 1e-6 or < 1e-8) floors them and exits 34.
// stderr: "TFLOOR row <lode> <name> <mode> <qlim0> <detached> <ok> <frozen>" (qlim0: tf_mode's q_lim == 0.0;
// frozen: tf_frozen), "TFLOOR modes <lode> <n0> <n1> <n2> <n3> <n4> <n5>", "TFLOOR casea <lode> <n_tension> <n_detached>",
// "TFLOOR oedo <lode> <mode> <C_yy no floor> <C_yy> <C_e_yy>" (c' = 1), "TFLOOR oedo_c0 <lode> ..."
// (c' = 0), "TFLOOR sf <lode> <name> <mode> <qlim0> <detached> <ok> <mCm/9 no floor> <mCm/9> <mC_em/9>
// <q_lim>",
// "TFLOOR dotangent <ok>", read back by test_ladruno_hs_kernel_cpp.py.
struct TFTrial {
  double Ge = 0.0, Ke = 0.0, C_e[6][6], dGe[6], p_tr = 0.0, q_tr = 0.0, x = 1.0;
  double Theta = 1.0, dTheta_dx = 0.0, k3 = 1.0 / 3.0, dk3_dx = 0.0, Ths = 1.0, dThs_dx = 0.0;
  double k1 = 2.0 / 3.0, dk1_dx = 0.0;
};

// return_map_3d_comp's trial arithmetic, call for call (as ladruno_hs_dual_check.cpp make_trial)
static void tf_trial(const HSParams& p, const HSState& st_n, const double eps[6], TFTrial& t) {
  static const double I6_M[6] = {1.0, 1.0, 1.0, 0.0, 0.0, 0.0};
  double deps[6];
  for (int i = 0; i < 6; ++i) deps[i] = eps[i] - st_n.eps[i];
  const double deps_v = deps[0] + deps[1] + deps[2];
  double norm_sig_n = 0.0;
  for (int i = 0; i < 6; ++i) norm_sig_n += st_n.sig[i] * st_n.sig[i];
  double s_n = 1.0, ds_dp = 0.0, ds_dq = 0.0;
  if (norm_sig_n > 1.0e-24) {
    double p_n = 0.0, q_n = 0.0, x_n = 1.0, Th_n = 1.0, dTh_dx_n = 0.0;
    double k3_n = 1.0 / 3.0, dk3_dx_n = 0.0, Th_sig_n = 1.0, dTh_sig_dx_n = 0.0, dq[6], dTh[6];
    invariants_and_lode_grad(p, st_n.sig, p_n, q_n, x_n, Th_n, dq, dTh);
    lode_factors_and_derivs(p, x_n, Th_n, dTh_dx_n, k3_n, dk3_dx_n, Th_sig_n, dTh_sig_dx_n);
    stiffness_scale_and_derivs(p, p_n, q_n, s_n, ds_dp, ds_dq, k3_n);
  } else {
    stiffness_scale_and_derivs(p, 0.0, 0.0, s_n, ds_dp, ds_dq);
  }
  HSState tmp = st_n;
  double ghm = 0.0;
  t.Ge = p.Gur_ref * s_n;
  hssmall_predictor(p, st_n, eps, s_n, t.Ge, tmp.e_dev, tmp.H_hist, tmp.is_virgin, t.C_e, t.dGe, &ghm);
  t.Ke = (p.Kur_ref / p.Gur_ref) * t.Ge;
  const double dd[6] = {deps[0] - deps_v / 3.0, deps[1] - deps_v / 3.0, deps[2] - deps_v / 3.0,
                        0.5 * deps[3], 0.5 * deps[4], 0.5 * deps[5]};
  double sig_tr[6], dq[6], dTh[6], dx[6];
  for (int i = 0; i < 6; ++i) sig_tr[i] = st_n.sig[i] + t.Ke * deps_v * I6_M[i] + 2.0 * t.Ge * dd[i];
  invariants_and_lode_grad(p, sig_tr, t.p_tr, t.q_tr, t.x, t.Theta, dq, dTh, dx);
  lode_factors_and_derivs(p, t.x, t.Theta, t.dTheta_dx, t.k3, t.dk3_dx, t.Ths, t.dThs_dx);
  k1_and_deriv(p, t.x, t.k1, t.dk1_dx);
}

// WP-1368: the cap is frozen at the cut (a cohesionless step that starts below the pressure floor)
static bool tf_frozen(const HSParams& p, const HSState& st_n) {
  return starts_below_floor(p, std::max(p.p_min - p.a_apex, -p.sigma_t), (st_n.sig[0] + st_n.sig[1] + st_n.sig[2]) / 3.0);
}

// solve_tension_corner's mode selection, copied verbatim (q_lim, q_hi, the shear residual at q_hi);
// q_lim_out (WP-285 part 3) gets the q_lim the selection compared q_tr with.
// WP-1368: where the cap binds, the kernel's cap equation is solved here by bisection, so modes 3, 4 and 5
// do not come from the solver under test.
static int tf_mode(const HSParams& p, const HSState& st_n, const TFTrial& t, double* q_lim_out = nullptr) {
  const double p_cut  = std::max(p.p_min - p.a_apex, -p.sigma_t);
  const double alpha2 = p.alpha_cap * p.alpha_cap;
  const double p_hat  = std::max(p.p_min, p_cut + p.a_apex);
  const double q_fail = p.M_c * p_hat / t.Theta;
  const double pp_hat = st_n.p_p + p.a_apex;
  const double q_cap  = std::sqrt(std::max(0.0, alpha2 * (pp_hat * pp_hat - p_hat * p_hat)));
  const bool fail_binds = q_fail <= q_cap;
  const double q_lim  = std::min(q_fail, q_cap);
  if (q_lim_out) *q_lim_out = q_lim;
  const double q_hi   = std::min(t.q_tr, q_lim);
  double Phi = 0.0, dPp = 0.0, dPq = 0.0;
  phi_shear(p, p_cut, q_hi, Phi, dPp, dPq, t.k3, t.Ths);
  double sp = 0.0, dsp = 0.0, dsq = 0.0;
  rowe_dilatancy(p, p_cut, q_hi, st_n.void_ratio, sp, dsp, dsq, t.k3, t.Ths);
  double cg = 0.0, dcg_dx = 0.0, dcg_ds = 0.0;
  gamma_factor(t.k1, t.dk1_dx, sp, cg, dcg_dx, dcg_ds);
  const double R_hi = Phi - st_n.gamma_p - cg * ((t.q_tr - q_hi) * (1.0 / (3.0 * t.Ge)));
  if (R_hi > 0.0) return 1;
  if (t.q_tr <= q_lim) return 0;
  if (fail_binds) return 2;
  if (tf_frozen(p, st_n)) return 3;
  bool shear_on = false;
  auto G = [&](double q) {   // <Phi_s - gamma_p> / c_gam + k d_v - (q_tr - q) / (3 Ge)
    const double dv = cap_dv_inverse<double>(p, st_n.p_p, std::sqrt(q * q / alpha2 + p_hat * p_hat));
    double g = q * dv / (alpha2 * p_hat) - (t.q_tr - q) / (3.0 * t.Ge);
    phi_shear(p, p_cut, q, Phi, dPp, dPq, t.k3, t.Ths);
    shear_on = Phi > st_n.gamma_p;
    if (shear_on) {
      rowe_dilatancy(p, p_cut, q, st_n.void_ratio, sp, dsp, dsq, t.k3, t.Ths);
      gamma_factor(t.k1, t.dk1_dx, sp, cg, dcg_dx, dcg_ds);
      g += (Phi - st_n.gamma_p) / cg;
    }
    return g;
  };
  if (q_fail < t.q_tr && G(q_fail) < 0.0) return 5;
  double lo = q_cap, hi = std::min(t.q_tr, q_fail);
  for (int it = 0; it < 200 && hi - lo > 1.0e-15 * hi; ++it) {
    const double mid = 0.5 * (lo + hi);
    if (G(mid) > 0.0) hi = mid; else lo = mid;
  }
  G(hi);
  return shear_on ? 4 : 3;
}

// the returns that get the tangent floor (WP-285 G07 and part 3, WP-1368)
static bool tf_detached(const HSParams& p, const HSState& st_n, int m, double q_lim) {
  return m == 2 || m == 5 || (m == 3 && tf_frozen(p, st_n)) || q_lim == 0.0;
}

static int check_tension_floor() {
  const double sig_ocr[6] = {150.0, 95.0, 65.0, 12.0, -8.0, 5.0};
  const double sig_iso[6] = {100.0, 100.0, 100.0, 0.0, 0.0, 0.0};
  const double sig_lo[6]  = {1.0, 1.0, 1.0, 0.0, 0.0, 0.0};
  const double e_tc[6]    = {-1.3e-3, -1.0e-3, -1.1e-3, 2.0e-3, -5.0e-4, 4.0e-4};
  const double e_m0[6]    = {-2.0e-2, -2.0e-2, -2.0e-2, 1.0e-4, 0.0, 0.0};
  const double e_m2[6]    = {-2.0e-2, -2.0e-2, -2.0e-2, 5.0e-3, -1.0e-3, 5.0e-4};
  const double zero6[6]   = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
  bool dotangent_done = false;
  for (int lode : {LODE_MC, LODE_MN}) {
    // the kernel_check / dual_check deck (c 5, phi 38: case b) and an HSsmall twin with c 5
    HSParams p;
    p.E50_ref = 37000.0; p.Eoed_ref = 29600.0; p.Eur_ref = 90000.0; p.m = 0.5; p.c = 5.0;
    p.phi_deg = 38.0; p.psi_deg = 10.0; p.K0nc = 0.38; p.lode_shape = lode;
    HSParams ph;
    ph.E50_ref = 30000.0; ph.Eoed_ref = 30000.0; ph.Eur_ref = 90000.0; ph.m = 0.55; ph.c = 5.0;
    ph.phi_deg = 38.0; ph.psi_deg = 8.0; ph.K0nc = 0.38; ph.lode_shape = lode;
    ph.use_small_strain = true; ph.G0_ref = 112500.0; ph.gamma_07 = 2.0e-4;
    // the WP-282 bare InitialStateAnalysis-off deck with c' = 1 (c cot phi 1.43 > p_min: case b)
    HSParams po;
    po.E50_ref = 30000.0; po.Eoed_ref = 30000.0; po.Eur_ref = 90000.0; po.m = 0.5; po.c = 1.0;
    po.phi_deg = 35.0; po.psi_deg = 5.0; po.nu_ur = 0.2; po.p_ref = 100.0; po.Rf = 0.9; po.lode_shape = lode;
    if (!p.finalize() || !ph.finalize() || !po.finalize()) return 34;

    struct Row { std::string name; const HSParams* p; HSState st; double e[6]; };
    std::vector<Row> rows;
    auto add = [&](const std::string& n, const HSParams& pp, const HSState& s, const double e[6]) {
      Row r; r.name = n; r.p = &pp; r.st = s; std::memcpy(r.e, e, sizeof(r.e)); rows.push_back(r);
    };
    for (const HSParams* pp : {&p, &ph}) {
      const std::string tag = (pp == &p) ? "hs" : "hss";
      HSState st_ocr, st_iso, st_lo;
      initialize_state_from_stress(*pp, sig_ocr, st_ocr, 15.0);
      initialize_state_from_stress(*pp, sig_iso, st_iso, 1.0);
      st_iso.gamma_p = 0.05;
      initialize_state_from_stress(*pp, sig_lo, st_lo, 1.0);
      st_lo.gamma_p = 0.05;
      for (int k = 1; k <= 60; ++k) {   // the dual check's tension_corner ray, t in (0, 1.5]
        double e[6];
        for (int i = 0; i < 6; ++i) e[i] = (1.5 * k / 60.0) * e_tc[i];
        add(tag + "_ray_tc_" + std::to_string(k), *pp, st_ocr, e);
      }
      add(tag + "_m0", *pp, st_iso, e_m0);
      add(tag + "_m2", *pp, st_iso, e_m2);
      add(tag + "_m5", *pp, st_lo, e_m2);
      HSState st_z0, st_z5;   // WP-1368: a stress-free start, whose cap is close to the apex (modes 3 and 4)
      initialize_state_from_stress(*pp, zero6, st_z0, 1.0);
      st_z5 = st_z0;
      st_z5.gamma_p = 0.05;
      for (int k = 1; k <= 20; ++k) {   // the same deep extension, scaled
        double e[6], es[6];
        for (int i = 0; i < 6; ++i) { e[i] = (0.1 * k) * e_m2[i]; es[i] = (0.01 * k) * e_m2[i]; }
        add(tag + "_iso_m2_" + std::to_string(k), *pp, st_iso, e);
        add(tag + "_lo_m2_" + std::to_string(k), *pp, st_lo, e);
        add(tag + "_free_g0_" + std::to_string(k), *pp, st_z0, es);
        add(tag + "_free_g5_" + std::to_string(k), *pp, st_z5, es);
      }
    }
    // (v) gravity 100 kPa in 10 steps on the oedometer (eps_yy only, compression positive) from the
    // stress-free start, then the trial at zero strain; (vi) the same with c' = 0
    HSParams po0 = po;
    po0.c = 0.0;
    if (!po0.finalize()) return 34;
    HSState so, so0, sf1, sf0;   // sf1 / sf0: the stress-free starts, kept for (vii)
    for (const HSParams* pp : {&po, &po0}) {
      HSState& sg = (pp == &po) ? so : so0;
      initialize_state_with_history(*pp, zero6, sg, OCR_PATH_K0NC);
      ((pp == &po) ? sf1 : sf0) = sg;
      double ey = 0.0;
      for (int k = 1; k <= 10; ++k) {
        HSState sn;
        double C[6][6];
        bool conv = false;
        for (int it = 0; it < 60; ++it) {
          const double e[6] = {0.0, ey, 0.0, 0.0, 0.0, 0.0};
          if (return_map_3d_comp(*pp, sg, e, sn, C) == REGIME_REFUSED) break;
          const double R = 10.0 * k - sn.sig[1];
          if (std::abs(R) <= 1.0e-10) { conv = true; break; }
          ey += R / C[1][1];
        }
        if (!conv) {
          std::fprintf(stderr, "FAIL [tfloor oedo c %g]: gravity step %d did not converge\n", pp->c, k);
          return 34;
        }
        sg = sn;
      }
    }
    add("oedo_c1_off", po, so, zero6);
    add("oedo_c0_off", po0, so0, zero6);
    // (vii) the stress-free apex point (WP-285 part 3): c' = 0 (q_lim = 0) and c' = 1 (q_lim > 0)
    {
      const double e_isoe[6] = {-1.0e-6, -1.0e-6, -1.0e-6, 0.0, 0.0, 0.0};
      const double e_isoc[6] = {1.0e-6, 1.0e-6, 1.0e-6, 0.0, 0.0, 0.0};
      add("sf_c0_zero", po0, sf0, zero6);
      add("sf_c0_isoe", po0, sf0, e_isoe);
      add("sf_c0_isoc", po0, sf0, e_isoc);
      add("sf_c1_zero", po, sf1, zero6);
      add("sf_c1_isoe", po, sf1, e_isoe);
      // the boundary of the rule (review round 1): c' = 0, the cap above the apex by a hair, so
      // mode 0 with 0 < q_lim << 1 and no floor; sigma = (3/32) I exactly (q_tr == 0, p_tr < p_cut)
      HSState sh = sf0, su = sf0;
      for (int i = 0; i < 3; ++i) sh.sig[i] = su.sig[i] = 0.09375;
      sh.p_p = po0.p_min * (1.0 + 1.0e-12);
      su.p_p = std::nextafter(po0.p_min, 2.0 * po0.p_min);
      add("sf_c0_hard", po0, sh, zero6);
      add("sf_c0_ulp", po0, su, zero6);
    }
    // (vi) case (a): the floored apex p_cut = p_min - a
    HSParams pa = p;
    pa.sigma_t = 10.0 * pa.c / std::tan(pa.phi_deg * kPi / 180.0);
    if (!pa.finalize()) return 34;
    {
      HSState st_ocr, st_iso, st_lo;
      initialize_state_from_stress(pa, sig_ocr, st_ocr, 15.0);
      initialize_state_from_stress(pa, sig_iso, st_iso, 1.0);
      st_iso.gamma_p = 0.05;
      initialize_state_from_stress(pa, sig_lo, st_lo, 1.0);
      st_lo.gamma_p = 0.05;
      const double e_tn[6] = {-2.0e-2, -2.0e-2, -2.0e-2, 0.0, 0.0, 0.0};
      const double e_ta[6] = {-2.0e-2, -1.9e-2, -2.1e-2, 2.0e-3, -5.0e-4, 4.0e-4};
      add("a_sigt_tn", pa, st_ocr, e_tn);
      add("a_sigt_ta", pa, st_ocr, e_ta);
      for (int k = 1; k <= 60; ++k) {
        double e[6];
        for (int i = 0; i < 6; ++i) e[i] = (1.5 * k / 60.0) * e_tc[i];
        add("a_sigt_ray_tc_" + std::to_string(k), pa, st_ocr, e);
      }
      add("a_sigt_m0", pa, st_iso, e_m0);
      add("a_sigt_m2", pa, st_iso, e_m2);
      add("a_sigt_m5", pa, st_lo, e_m2);
    }
    // the T5 deck (check_g07_floored_apex's material) and c = 0, from isotropic p0 = 0.5 (pop 1000),
    // q_tr 5 and 20, p_tr swept from p0 to -0.3 kPa in 41 points
    HSParams pt[3];
    const double t5[3][2] = {{0.02, 27.47}, {0.02, 0.0}, {0.0, 27.47}};
    for (int v = 0; v < 3; ++v) {
      HSParams& q5 = pt[v];
      q5.E50_ref = 45000.0; q5.Eoed_ref = 45000.0; q5.Eur_ref = 135000.0; q5.m = 0.0; q5.c = t5[v][0];
      q5.phi_deg = 27.47; q5.psi_deg = t5[v][1]; q5.nu_ur = 0.45; q5.p_ref = 100.0; q5.Rf = 0.9;
      q5.lode_shape = lode; q5.pop = 1000.0;
      if (!q5.finalize()) return 34;
    }
    for (int v = 0; v < 3; ++v) {
      const double sig0[6] = {0.5, 0.5, 0.5, 0.0, 0.0, 0.0};
      HSState st0;
      initialize_state_from_stress(pt[v], sig0, st0);
      for (double qt : {5.0, 20.0}) {
        const double g = qt / (std::sqrt(3.0) * pt[v].Gur_ref);
        for (int k = 0; k <= 40; ++k) {
          const double ptr = 0.5 + (k / 40.0) * (-0.3 - 0.5);
          const double ev = (ptr - 0.5) / pt[v].Kur_ref;
          const double e[6] = {ev / 2 + g / 2, ev / 2 - g / 2, 0.0, 0.0, 0.0, 0.0};
          add("a_t5_" + std::to_string(v) + "_q" + std::to_string(static_cast<int>(qt)) + "_" + std::to_string(k),
              pt[v], st0, e);
        }
      }
    }

    int n_mode[6] = {0, 0, 0, 0, 0, 0};
    int n_a_ten = 0, n_a_det = 0;
    for (const Row& r : rows) {
      const bool case_a = r.name.compare(0, 2, "a_") == 0;
      HSState s_on, s_off;
      double C_on[6][6], C_off[6][6];
      HSReturnHooks nofloor;
      nofloor.tension_floor = false;
      const ActiveRegime r_on  = return_map_3d_comp(*r.p, r.st, r.e, s_on, C_on);
      const ActiveRegime r_off = return_map_3d_comp(*r.p, r.st, r.e, s_off, C_off, true, nofloor);
      if (r_on != r_off || !g14_same_state(s_on, s_off)) {
        std::fprintf(stderr, "FAIL [tfloor %s]: the floor moved the state or the regime\n", r.name.c_str());
        return 34;
      }
      const bool sf = r.name.compare(0, 3, "sf_") == 0;   // (vii)
      if (r_on != REGIME_TENSION) {
        if (sf) {
          std::fprintf(stderr, "FAIL [tfloor %s]: regime %d, not tension\n", r.name.c_str(), static_cast<int>(r_on));
          return 34;
        }
        continue;
      }
      TFTrial t;
      tf_trial(*r.p, r.st, r.e, t);
      double q_lim = -1.0;
      const int m = tf_mode(*r.p, r.st, t, &q_lim);
      const bool qlim0 = q_lim == 0.0;
      const bool det = tf_detached(*r.p, r.st, m, q_lim);
      if (case_a) {
        ++n_a_ten;
        if (det) ++n_a_det;
      } else if (r.name != "oedo_c0_off" && !sf) {
        ++n_mode[m];
      }
      bool ok = true;
      if (det) {
        for (int i = 0; i < 6; ++i)
          for (int j = 0; j < 6; ++j) ok = ok && (C_on[i][j] == C_off[i][j] + 1.0e-3 * t.C_e[i][j]);
      } else {
        ok = std::memcmp(C_on, C_off, sizeof(C_on)) == 0;
      }
      std::cerr << "TFLOOR row " << lode << " " << r.name << " " << m << " " << (qlim0 ? 1 : 0) << " "
                << (det ? 1 : 0) << " " << (ok ? 1 : 0) << " " << (tf_frozen(*r.p, r.st) ? 1 : 0) << "\n";
      if (sf) {   // (vii): bulk m^T C m / 9 without and with the floor, and of C_e (%.17g)
        double b_off = 0.0, b_on = 0.0, b_e = 0.0;
        for (int i = 0; i < 3; ++i)
          for (int j = 0; j < 3; ++j) { b_off += C_off[i][j]; b_on += C_on[i][j]; b_e += t.C_e[i][j]; }
        std::fprintf(stderr, "TFLOOR sf %d %s %d %d %d %d %.17g %.17g %.17g %.17g\n", lode, r.name.c_str(), m,
                     qlim0 ? 1 : 0, det ? 1 : 0, ok ? 1 : 0, b_off / 9.0, b_on / 9.0, b_e / 9.0, q_lim);
        // sf_c0_hard / sf_c0_ulp: mode 0 with 0 < q_lim < 1e-6 / 1e-8, not detached (the boundary)
        const bool edge = r.name == "sf_c0_hard" || r.name == "sf_c0_ulp";
        const double q_bar = (r.name == "sf_c0_ulp") ? 1.0e-8 : 1.0e-6;
        const bool c0 = !edge && r.name.compare(0, 6, "sf_c0_") == 0;
        const bool want = edge ? (m == 0 && !qlim0 && !det && q_lim > 0.0 && q_lim < q_bar)
                        : c0   ? (det && (r.name != "sf_c0_zero" || (m == 0 && qlim0)))
                               : (m == 0 && !qlim0 && !det);
        if (!want) {
          std::fprintf(stderr, "FAIL [tfloor %s]: mode %d qlim0 %d detached %d, not the declared class\n",
                       r.name.c_str(), m, qlim0 ? 1 : 0, det ? 1 : 0);
          return 34;
        }
      }
      if (r.name == "oedo_c1_off" || r.name == "oedo_c0_off")   // %.17g: the reader's 1e-6 ratio bar
        std::fprintf(stderr, "TFLOOR %s %d %d %.17g %.17g %.17g\n", r.name == "oedo_c1_off" ? "oedo" : "oedo_c0",
                     lode, m, C_off[1][1], C_on[1][1], t.C_e[1][1]);
      if (!ok) {
        std::fprintf(stderr, "FAIL [tfloor %s mode %d]: C_alg is not the declared %s\n", r.name.c_str(), m,
                     det ? "floor form C_nofloor + 1e-3 C_e" : "no-floor tangent");
        return 34;
      }
      if ((r.name == "oedo_c1_off" || r.name == "oedo_c0_off") && !det) {
        std::fprintf(stderr, "FAIL [tfloor %s]: the bare-hold state is not detached (mode %d)\n", r.name.c_str(), m);
        return 34;
      }
      if (det && !dotangent_done) {   // (iii) doTangent = false: no floor work, C_alg untouched
        double C_s[6][6], C_ref[6][6];
        for (int i = 0; i < 6; ++i)
          for (int j = 0; j < 6; ++j) C_s[i][j] = C_ref[i][j] = 7.0 + i - 0.5 * j;
        HSState s_nt;
        const ActiveRegime r_nt = return_map_3d_comp(*r.p, r.st, r.e, s_nt, C_s, false);
        const bool ok_nt = r_nt == r_on && g14_same_state(s_nt, s_on) && std::memcmp(C_s, C_ref, sizeof(C_s)) == 0;
        std::cerr << "TFLOOR dotangent " << (ok_nt ? 1 : 0) << "\n";
        if (!ok_nt) {
          std::fprintf(stderr, "FAIL [tfloor %s]: doTangent = false touched C_alg or moved the state\n",
                       r.name.c_str());
          return 34;
        }
        dotangent_done = true;
      }
    }
    std::cerr << "TFLOOR modes " << lode << " " << n_mode[0] << " " << n_mode[1] << " " << n_mode[2] << " "
              << n_mode[3] << " " << n_mode[4] << " " << n_mode[5] << "\n";
    std::cerr << "TFLOOR casea " << lode << " " << n_a_ten << " " << n_a_det << "\n";
    if (n_a_det == 0) {
      std::fprintf(stderr, "FAIL [tfloor lode %d]: no detached case-(a) tension return\n", lode);
      return 34;
    }
    for (int m = 0; m < 6; ++m)
      if (n_mode[m] == 0) {
        std::fprintf(stderr, "FAIL [tfloor lode %d]: tension mode %d not exercised\n", lode, m);
        return 34;
      }
  }
  return 0;
}

// WP-285 (G07): the tension cutoff at the floored apex. p_cut = max(p_min - a, -sigma_t) is the
// floored apex p_min - a whenever sigma_t >= a - p_min (every c = 0 deck, and the T5 deck: c 0.02,
// phi 27.47, a = 0.0385 < p_min = 0.1). Before WP-285 every p_tr <= p_cut trial there collapsed to
// sigma = p_cut I with a 1e-3 C_e tangent and no lambda_t test (kernel case (a)); the failure cone
// admits the disc q <= M_c p_min / Theta at that p, so the update jumped by O(q_tr) for psi > 0 (the
// T5 associated wall). Now every such trial goes through solve_tension_corner. Exit 33. Bars, fixed
// 2026-12-10 before the first run against the fork header:
//   (i)   the T5 f4 material, one return from isotropic p0 (pop 1000, the binary deck of
//         test_wp285_hs_tension_apex.py) along a plane-strain trial with a fixed deviator (q_tr) and
//         p_tr swept from p0 to -0.3 kPa (401 points), for default / sigmat (= c cot phi) /
//         pmin5_sigmat / psi3 / c0 / psi0 x (p0, q_tr) = (0.5, 5) (0.5, 20) (2, 10): no neighbour
//         stress change > 100x the median AND > 0.01 kPa (apex_jump_sweep.py's criterion, fixed
//         before the T5 probe) and no refusal (with psi > 0 the returns may all stay on the cone,
//         lambda_t < 0; a psi = 0 sweep must reach tension);
//   (ii)  p = p_cut at every tension return, within 1e-9 max(1, |p_cut|);
//   (iii) psi = 0: q at the first tension point >= 0.5 x q at the last cone point (the old collapse
//         returned q = 0 exactly; a continuous map moves q by about one sweep step);
//   (iv)  the FD tangent (check_fd_tangent's delta and 1e-7 bar) at a floored-apex tension return of
//         this deck with sigma_t = 10 c cot phi (the old exit-7 state; the old 1e-3 C_e tangent misses
//         by ~1). That return is on the failure line, fully detached, so the shipped tangent carries
//         the G07 floor (owner decision 2026-12-10, check 34): the FD of the stress is compared with
//         the no-floor tangent (HSReturnHooks::tension_floor = false), and the shipped one must be
//         exactly that + 1e-3 C_e (memcmp-equal to it if the return were not detached).
// stderr: "G07 sweep <lode> <variant> <p0> <q_tr> <max> <median> <n_tension>",
// "G07 fd <lode> <rel_err>" and "G07 floor <lode> <mode> <detached> <ok>", read back by
// test_ladruno_hs_kernel_cpp.py.
static int check_g07_floored_apex(const HSParams& p_base, const HSState& st_ocr, int lode) {
  const double a_t5 = 0.02 / std::tan(27.47 * kPi / 180.0);
  struct V { double c, psi, pmr, sigt; const char* name; };
  const V vars[] = {{0.02, 27.47, 1.0e-3, 0.0, "default"}, {0.02, 27.47, 1.0e-3, a_t5, "sigmat"},
                    {0.02, 27.47, 1.0e-5, a_t5, "pmin5_sigmat"}, {0.02, 3.0, 1.0e-3, 0.0, "psi3"},
                    {0.0, 27.47, 1.0e-3, 0.0, "c0"}, {0.02, 0.0, 1.0e-3, 0.0, "psi0"}};
  const double cases[3][2] = {{0.5, 5.0}, {0.5, 20.0}, {2.0, 10.0}};
  for (const V& v : vars) {
    for (const auto& cs : cases) {
      HSParams p;
      p.E50_ref = 45000.0; p.Eoed_ref = 45000.0; p.Eur_ref = 135000.0; p.m = 0.0; p.c = v.c;
      p.phi_deg = 27.47; p.psi_deg = v.psi; p.nu_ur = 0.45; p.p_ref = 100.0; p.Rf = 0.9;
      p.lode_shape = LODE_MC; p.pop = 1000.0; p.p_min_ratio = v.pmr; p.sigma_t = v.sigt;
      if (!p.finalize()) return 33;
      const double p_cut = std::max(p.p_min - p.a_apex, -p.sigma_t);
      const double p0 = cs[0], g = cs[1] / (std::sqrt(3.0) * p.Gur_ref);
      const double sig0[6] = {p0, p0, p0, 0.0, 0.0, 0.0};
      HSState st0;
      initialize_state_from_stress(p, sig0, st0);
      const int n = 401;
      std::vector<double> d;
      double prev[6] = {0, 0, 0, 0, 0, 0}, q_last_cone = -1.0, q_first_ten = -1.0;
      int n_ten = 0;
      for (int k = 0; k < n; ++k) {
        const double ptr = p0 + (static_cast<double>(k) / (n - 1)) * (-0.3 - p0);
        const double ev = (ptr - p0) / p.Kur_ref;
        const double e[6] = {ev / 2 + g / 2, ev / 2 - g / 2, 0.0, 0.0, 0.0, 0.0};
        HSState sn;
        double C[6][6];
        const ActiveRegime reg = return_map_3d_comp(p, st0, e, sn, C);
        if (reg == REGIME_REFUSED) {
          std::fprintf(stderr, "FAIL [g07 %s p0 %g q %g]: refused at p_tr %.6g\n", v.name, p0, cs[1], ptr);
          return 33;
        }
        const double pm = (sn.sig[0] + sn.sig[1] + sn.sig[2]) / 3.0;
        double dd = 0.0;
        for (int i = 0; i < 3; ++i) dd += (sn.sig[i] - pm) * (sn.sig[i] - pm);
        for (int i = 3; i < 6; ++i) dd += 2.0 * sn.sig[i] * sn.sig[i];
        const double q = std::sqrt(1.5 * dd);
        if (reg == REGIME_TENSION) {
          ++n_ten;
          if (std::abs(pm - p_cut) > 1.0e-9 * std::max(1.0, std::abs(p_cut))) {
            std::fprintf(stderr, "FAIL [g07 %s]: tension p = %.9g != p_cut %.9g\n", v.name, pm, p_cut);
            return 33;
          }
          if (q_first_ten < 0.0) q_first_ten = q;
        } else if (q_first_ten < 0.0) {
          q_last_cone = q;
        }
        if (k > 0) {
          double s2 = 0.0;
          for (int i = 0; i < 6; ++i) s2 += (sn.sig[i] - prev[i]) * (sn.sig[i] - prev[i]);
          d.push_back(std::sqrt(s2));
        }
        for (int i = 0; i < 6; ++i) prev[i] = sn.sig[i];
      }
      std::vector<double> srt = d;
      std::nth_element(srt.begin(), srt.begin() + srt.size() / 2, srt.end());
      const double med = srt[srt.size() / 2];
      const double mx = *std::max_element(d.begin(), d.end());
      std::fprintf(stderr, "G07 sweep %d %s %g %g %.6e %.6e %d\n", lode, v.name, p0, cs[1], mx, med, n_ten);
      // the trial crosses p_cut by construction (p_tr ends at -0.3 < p_cut); with psi > 0 the
      // dilatancy can keep every return on the cone (lambda_t < 0), with psi = 0 it cannot
      if (v.psi == 0.0 && n_ten == 0) {
        std::fprintf(stderr, "FAIL [g07 %s p0 %g q %g]: psi = 0 never reaches tension\n", v.name, p0, cs[1]);
        return 33;
      }
      if (mx > 100.0 * std::max(med, 1.0e-15) && mx > 0.01) {
        std::fprintf(stderr, "FAIL [g07 %s p0 %g q %g]: stress jump %.4g kPa (median %.3g)\n", v.name, p0, cs[1], mx, med);
        return 33;
      }
      if (v.psi == 0.0 && q_last_cone > 0.0 && q_first_ten < 0.5 * q_last_cone) {
        std::fprintf(stderr, "FAIL [g07 %s p0 %g q %g]: q %.4g at the first tension point vs %.4g on the cone\n",
                     v.name, p0, cs[1], q_first_ten, q_last_cone);
        return 33;
      }
    }
  }
  // (iv) the FD tangent at a floored-apex tension return (sigma_t >= c cot phi, the old exit-7 deck)
  HSParams pa = p_base;
  pa.sigma_t = 10.0 * pa.c / std::tan(pa.phi_deg * kPi / 180.0);
  if (!pa.finalize()) return 33;
  const double e_ta[6] = {-2.0e-2, -1.9e-2, -2.1e-2, 2.0e-3, -5.0e-4, 4.0e-4};
  HSReturnHooks nofloor;
  nofloor.tension_floor = false;
  HSState s_on, s_off;
  double C_on[6][6], C_off[6][6];
  const ActiveRegime r_on  = return_map_3d_comp(pa, st_ocr, e_ta, s_on, C_on);
  const ActiveRegime r_off = return_map_3d_comp(pa, st_ocr, e_ta, s_off, C_off, true, nofloor);
  if (r_on != REGIME_TENSION || r_off != REGIME_TENSION) {
    std::fprintf(stderr, "FAIL [g07_floored_apex]: regime %d / %d, not tension\n", static_cast<int>(r_on),
                 static_cast<int>(r_off));
    return 33;
  }
  const double delta = 1.0e-7;   // check_fd_tangent's
  double C_fd[6][6];
  for (int j = 0; j < 6; ++j) {
    double ep[6], em[6];
    for (int i = 0; i < 6; ++i) ep[i] = em[i] = e_ta[i];
    ep[j] += delta;
    em[j] -= delta;
    HSState sp, sm;
    double Cp[6][6], Cm[6][6];
    return_map_3d_comp(pa, st_ocr, ep, sp, Cp);
    return_map_3d_comp(pa, st_ocr, em, sm, Cm);
    for (int i = 0; i < 6; ++i) C_fd[i][j] = (sp.sig[i] - sm.sig[i]) / (2.0 * delta);
  }
  const double rel = frob_norm_diff(C_off, C_fd) / std::max(1.0, frob_norm(C_fd));
  TFTrial t;
  tf_trial(pa, st_ocr, e_ta, t);
  double q_lim = -1.0;
  const int m = tf_mode(pa, st_ocr, t, &q_lim);
  const bool det = tf_detached(pa, st_ocr, m, q_lim);   // as check 34 (vii)
  bool ok_floor = true;
  if (det) {
    for (int i = 0; i < 6; ++i)
      for (int j = 0; j < 6; ++j) ok_floor = ok_floor && (C_on[i][j] == C_off[i][j] + 1.0e-3 * t.C_e[i][j]);
  } else {
    ok_floor = std::memcmp(C_on, C_off, sizeof(C_on)) == 0;
  }
  std::fprintf(stderr, "G07 fd %d %.6e\n", lode, rel);
  std::fprintf(stderr, "G07 floor %d %d %d %d\n", lode, m, det ? 1 : 0, ok_floor ? 1 : 0);
  if (rel > 1.0e-7) {
    std::fprintf(stderr, "FAIL [g07_floored_apex]: FD rel_err=%.3e > 1e-7 (no-floor tangent)\n", rel);
    return 33;
  }
  if (!ok_floor) {
    std::fprintf(stderr, "FAIL [g07_floored_apex mode %d]: C_alg is not the declared floor form\n", m);
    return 33;
  }
  return 0;
}

// WP-310 (G10): `-smallStrainMeasure plaxis` (HSParams::ss_measure). The kernel reads gamma_07 through
// gamma07_k(): NORM returns gamma_07 itself, PLAXIS gamma_07 * kTwoOverSqrt3 (PLAXIS's gamma_s =
// sqrt(3/2 e:e) against the kernel's gamma = sqrt(2 e:e)). Built only against the current header (the
// pre-WP-268 one has no measure) and printing only to stderr (the WP-268 lane compares stdout). Exit 32
// (WP-310's G10 slot). Bars fixed before the first run (wave-c/G10/declarations_after.md):
//   (a) gamma07_k() is gamma_07 under NORM and gamma_07 * kTwoOverSqrt3 under PLAXIS, bit for bit
//       (memcmp); finalize refuses a measure other than NORM / PLAXIS, and PLAXIS without the overlay;
//   (b) hssmall_predictor at a virgin, history-free state with s_n = 1: a pure shear of kernel gamma =
//       gamma07_k() (PLAXIS gamma_s = gamma_07) gives G_sec = G0 / 1.385 within 1e-14 relative;
//   (c) the measure is a rescale: PLAXIS with gamma_07 = g and NORM with gamma_07 = g * kTwoOverSqrt3 give
//       the same regime, state and tangent bit for bit at every step of a path through virgin loading, a
//       reversal, a Masing reload, a rejoin past the historical maximum and shear yielding (mc and mn);
//       control: NORM with gamma_07 = g differs;
//   (d) check_fd_tangent (bar 1e-7) at hss_shear and hss_masing_cross (main's HSsmall states) under PLAXIS.
//   G10 K <kTwoOverSqrt3>, G10PATH <lode> <regimes> <virgin flags> and G10PAR <lode> <regime> <sig x6>
//   <gamma_p> <p_p> <gamma_hist_max> <H xx yy zz xy yz xz> <virgin> lines (stderr): the end state of (c)'s
//   PLAXIS path, compared with tests/ladruno_hs_reference.py (ss_measure="plaxis") at 1e-12 by
//   test_ladruno_hs_kernel_cpp.py.
static HSParams g10_params(int lode, int measure, double g07) {
  HSParams p;
  p.E50_ref = 30000.0; p.Eoed_ref = 30000.0; p.Eur_ref = 90000.0; p.m = 0.55; p.c = 0.0;
  p.phi_deg = 38.0; p.psi_deg = 8.0; p.K0nc = 0.38; p.lode_shape = lode;
  p.use_small_strain = true; p.G0_ref = 112500.0; p.gamma_07 = g07; p.ss_measure = measure;
  return p;
}

static int check_g10_plaxis_measure() {
  const double k = HSParams::kTwoOverSqrt3;
  std::cerr << std::setprecision(17) << "G10 K " << k << "\n";
  {   // (a)
    HSParams pn = g10_params(LODE_MC, SS_MEASURE_NORM, 2.0e-4);
    HSParams pp = g10_params(LODE_MC, SS_MEASURE_PLAXIS, 2.0e-4);
    if (!pn.finalize() || !pp.finalize()) return 32;
    const double gn = pn.gamma07_k(), gp = pp.gamma07_k(), want = pp.gamma_07 * k;
    if (std::memcmp(&gn, &pn.gamma_07, sizeof(double)) != 0 || std::memcmp(&gp, &want, sizeof(double)) != 0) {
      std::fprintf(stderr, "FAIL [g10 accessor]: norm %.17g (gamma_07 %.17g), plaxis %.17g (want %.17g)\n", gn,
                   pn.gamma_07, gp, want);
      return 32;
    }
    HSParams bad = pn;
    bad.ss_measure = 2;
    HSParams hs = pp;
    hs.use_small_strain = false;
    if (bad.finalize() || hs.finalize()) {
      std::fprintf(stderr, "FAIL [g10 finalize]: accepted measure 2 or plaxis without -smallStrain\n");
      return 32;
    }
  }
  {   // (b)
    HSParams p = g10_params(LODE_MC, SS_MEASURE_PLAXIS, 2.0e-4);
    if (!p.finalize()) return 32;
    HSState st;
    const double g = p.gamma07_k();
    const double eps[6] = {0.0, 0.0, 0.0, g, 0.0, 0.0};
    double G_sec = 0.0, e_dev_new[3][3], H_new[3][3], C_e[6][6], dGe[6];
    bool virgin_new = true;
    hssmall_predictor(p, st, eps, 1.0, G_sec, e_dev_new, H_new, virgin_new, C_e, dGe);
    const double want = p.G0_ref / 1.385;
    const double rel = std::fabs(G_sec / want - 1.0);
    std::fprintf(stderr, "G10 predictor G_sec/G0 %.17g rel %.3e virgin %d\n", G_sec / p.G0_ref, rel,
                 virgin_new ? 1 : 0);
    if (!(rel <= 1.0e-14) || !virgin_new) {
      std::fprintf(stderr, "FAIL [g10 predictor]: G_sec = %.17g, want G0 / 1.385 = %.17g (rel %.3e)\n", G_sec,
                   want, rel);
      return 32;
    }
  }
  const double sig_ocr[6] = {150.0, 95.0, 65.0, 12.0, -8.0, 5.0};
  const double path[6][6] = {
      {2.0e-4, -1.0e-4, -1.0e-4, 1.5e-4, 0.0, 0.0},          // virgin loading
      {4.0e-4, -2.0e-4, -2.0e-4, 3.0e-4, 0.0, 0.0},          // virgin, continued
      {-2.0e-4, 1.0e-4, 1.0e-4, -1.5e-4, 0.0, 0.0},         // full reversal (Masing)
      {3.2e-4, -1.4e-4, -1.5e-4, 2.5e-4, -2.0e-5, 1.0e-5},  // Masing reload, below the maximum
      {1.4e-3, -6.0e-4, -5.0e-4, 4.0e-4, -1.0e-4, 1.0e-4},  // past the maximum: split and rejoin
      {2.4e-3, -1.0e-3, -9.0e-4, 6.0e-4, -1.0e-4, 1.0e-4}}; // virgin again
  for (int lode : {LODE_MC, LODE_MN}) {   // (c)
    HSParams pp = g10_params(lode, SS_MEASURE_PLAXIS, 2.0e-4);
    HSParams pn = g10_params(lode, SS_MEASURE_NORM, 2.0e-4 * k);
    HSParams pu = g10_params(lode, SS_MEASURE_NORM, 2.0e-4);
    if (!pp.finalize() || !pn.finalize() || !pu.finalize()) return 32;
    HSState a, b, u;
    initialize_state_from_stress(pp, sig_ocr, a, 5.0);
    initialize_state_from_stress(pn, sig_ocr, b, 5.0);
    initialize_state_from_stress(pu, sig_ocr, u, 5.0);
    double dmax = 0.0;
    int reg_a = 0;
    std::string regs, virg;
    for (int s = 0; s < 6; ++s) {
      HSState an, bn, un;
      double Ca[6][6], Cb[6][6], Cu[6][6];
      reg_a = return_map_3d_comp(pp, a, path[s], an, Ca);
      const int reg_b = return_map_3d_comp(pn, b, path[s], bn, Cb);
      return_map_3d_comp(pu, u, path[s], un, Cu);
      if (reg_a != reg_b || !g14_same_state(an, bn) || std::memcmp(Ca, Cb, sizeof(Ca)) != 0) {
        std::fprintf(stderr, "FAIL [g10 rescale %s step %d]: plaxis(g) != norm(g k)\n", lode == LODE_MC ? "mc" : "mn",
                     s);
        return 32;
      }
      for (int i = 0; i < 6; ++i) dmax = std::max(dmax, std::fabs(an.sig[i] - un.sig[i]));
      regs += " " + std::to_string(reg_a);
      virg += an.is_virgin ? " 1" : " 0";
      a = an;
      b = bn;
      u = un;
    }
    std::fprintf(stderr, "G10PATH %d%s |%s control %.3e\n", lode, regs.c_str(), virg.c_str(), dmax);
    if (!(dmax > 1.0e-3)) {
      std::fprintf(stderr, "FAIL [g10 control %d]: plaxis equals the unscaled norm run (%.3e)\n", lode, dmax);
      return 32;
    }
    std::cerr << std::setprecision(17) << "G10PAR " << lode << " " << reg_a;
    for (int i = 0; i < 6; ++i) std::cerr << " " << a.sig[i];
    std::cerr << " " << a.gamma_p << " " << a.p_p << " " << a.gamma_hist_max << " " << a.H_hist[0][0] << " "
              << a.H_hist[1][1] << " " << a.H_hist[2][2] << " " << a.H_hist[0][1] << " " << a.H_hist[1][2] << " "
              << a.H_hist[0][2] << " " << (a.is_virgin ? 1 : 0) << "\n";
  }
  for (int lode : {LODE_MC, LODE_MN}) {   // (d): main's hss_shear / hss_masing_cross states, PLAXIS
    HSParams p = g10_params(lode, SS_MEASURE_PLAXIS, 2.0e-4);
    if (!p.finalize()) return 32;
    HSState st0, st1, stu;
    double C[6][6];
    initialize_state_from_stress(p, sig_ocr, st0, 5.0);
    return_map_3d_comp(p, st0, path[0], st1, C);
    if (!check_fd_tangent(p, st1, path[4], REGIME_SHEAR, "g10_plaxis_hss_shear")) return 32;
    return_map_3d_comp(p, st1, path[2], stu, C);
    if (!check_fd_tangent(p, stu, path[3], REGIME_SHEAR, "g10_plaxis_hss_masing_cross")) return 32;
  }
  std::fprintf(stderr, "G10 OK\n");
  return 0;
}

// WP-310 (G11): `-contractancy psi | liDafalias`, contractant shear dilatancy. stderr only (the WP-268 lane compares
// stdout across headers), inside the post-WP-268 block. Bars declared before the runs (scratch
// wave-c/G11/declarations_after.md).
//   exit 35: (a) HSParams::mobilised_sin_psi equals the testbed transcription g11_rule of the spec formulas at 2000 s
//            in [0, 0.995] per mode (off; psi at psi -3; liDafalias on five sets), value <= 1e-14 abs, and its hand
//            derivative equals the Dual<1> derivative of the value path <= 1e-12 rel (max 1), value bit for bit;
//            (b) OFF returns exactly 0.0 (and 0 slope) below 3/4 sin phi; PSI with psi >= 0 is OFF bit for bit
//            (value, slope, alpha_cap, beta_cap); (c) contractancy_admissible's D_min equals the grid
//            transcription g11_D <= 1e-14, and on the till-like set the psi where g11_D = kappa + 0.02 (bisection)
//            is accepted, kappa - 0.02 refused; (d) finalize: OFF refuses psi -1, PSI accepts psi -1 and refuses
//            -89.5, LD refuses psi -1, mode 3 is refused; (e) (WP-310 review round 1, declared before its run) the
//            runtime guards: on a set the grid refuses, at a constructed point where the guard's factor is 0.06
//            (0 < D < kappa / 2), solve_regime2_failure and solve_regime4_corner (failure mode) return false;
//            (f) (WP-324) liDafalias at phi 35, psi 5: psi_m = -1.830 / -1.830 / -1.830 / -1.501 / -0.728 / -0.208 deg
//            at phi_m = 5 / 10 / 20 / 25 / 28 / 30 deg, within 0.002 deg; bit for bit the same for K0nc auto, 0.5, 0.6
//            and 0.8; below 0 on all of (0, sin phi_cv) and within 1e-12 of 0 at sin phi_cv.
//   exit 36: check_fd_tangent (bar 1e-7) at contractant returns, mc and mn: psi -3 (phi 38 set) in regime 1 inside
//            and above the ramp, regime 2, regime 4 inside and above the ramp, regime 5; liDafalias on the till-like
//            set in regimes 1 and 4, on the plateau (dv/ds = 0) and on the slope between s_ld and sin phi_cv
//            (WP-324: dv/ds > 0.05 there, or a wrong dv/ds would not show). Every leg has sin psi_m < -1e-3 at the
//            solution; the regime-1/4 legs sit >= 1e-3 in s from the rule's knots (s_t, s_t + delta; s_r, s_ld, the
//            min(0, .) switch, sin phi_cv).
//            The two regime-1 legs near failure (f = 0.72 and 0.85 of q_f at OCR 15) are judged by a Richardson
//            central difference (g11_fd_richardson) at the same 1e-7: there the plain central difference at
//            h = 1e-7 carries an O(h^2) truncation of 1.1e-6 (MC) / 7.7e-7 (MN), the same on the shipped default
//            rule (psi +3 off: 1.12e-6), and 1.1e-8 at h = 1e-8; Richardson gives 1e-10. The exact gate for these
//            states is ladruno_hs_dual_check.cpp's contract_ rows (full_hand <= 1e-12).
//   G11RULE / G11VAL / G11ADM / G11GUARD / G11FD lines (stderr) report the measured values.
struct G11Rule { int mode; double sphi, spsi, scv; };

static double g11_rule(const G11Rule& r, double s) {
  const double st = 0.75 * r.sphi, d = 0.05 * r.sphi;
  if (r.mode == CONTRACTANCY_PSI && r.spsi < 0.0) {
    if (s < st) return 0.0;
    return (s < st + d) ? r.spsi * (s - st) / d : r.spsi;
  }
  if (r.mode == CONTRACTANCY_LD && s < r.scv) {
    const double M = 6.0 * r.scv / (3.0 - r.scv);
    const double sL = r.sphi / (2.0 - r.sphi);   // PLAXIS 2026.1 Eq. 7-23
    auto v = [&](double x) {   // WP-324: Benz (2007) Box 7.2 item 4 in its printed form (his sign: contraction > 0)
      const double sm = std::max(x, sL), eta = 6.0 * sm / (3.0 - sm);
      const double pcs = eta * r.scv * (1.0 - sm) / (M * sm * (1.0 - r.scv));
      const double ld = -(M * std::exp(std::log(pcs) / 15.0) - eta) / 10.0;
      const double rowe = (x - r.scv) / (1.0 - x * r.scv);
      return std::min(0.0, std::max(rowe, ld));
    };
    const double sr = 0.05 * r.sphi;
    return (s < sr) ? v(sr) * s / sr : v(s);
  }
  if (r.spsi <= 0.0 || s < st) return 0.0;
  const double rowe = (s - r.scv) / (1.0 - s * r.scv);
  if (rowe <= 0.0) return 0.0;
  return (s < st + d) ? rowe * (s - st) / d : rowe;
}

static double g11_D(const HSParams& p) {
  double D = 1.0;
  const double a2 = p.alpha_cap * p.alpha_cap, kap = p.Kur_ref / p.Gur_ref;
  for (int ix = 0; ix < 21; ++ix) {
    const double x = (ix - 10) / 10.0;
    double Th, dTh, k3, dk3, Ths, dThs, k1, dk1;
    lode_factors_and_derivs(p, x, Th, dTh, k3, dk3, Ths, dThs);
    k1_and_deriv(p, x, k1, dk1);
    for (int j = 1; j <= 100; ++j) {
      const double s = p.sin_phi * (j / 100.0);
      const double sm = p.mobilised_sin_psi(s);
      if (!(sm < 0.0)) continue;
      const double eta = 2.0 * s / (Ths * (1.0 - s) + 2.0 * s * k3);
      D = std::min(D, 1.0 + (3.0 * k1 / (1.0 - sm / 3.0)) * (eta / a2) * sm);
    }
    if (p.sin_psi < 0.0) D = std::min(D, 1.0 + p.M_c * kap * p.sin_psi * (3.0 * k1 / (1.0 - p.sin_psi / 3.0)) / (3.0 * Th));
  }
  return D;
}

// The tangent against (4 D(h/2) - D(h)) / 3, D the central difference at h = 1e-7 (check_fd_tangent's step):
// the O(h^2) truncation cancels. Returns the relative Frobenius error (check_fd_tangent's metric) or -1 on a
// regime mismatch.
static double g11_fd_richardson(const HSParams& p, const HSState& st0, const double e[6], ActiveRegime want) {
  HSState st;
  double C[6][6], F1[6][6], F2[6][6], R[6][6];
  if (return_map_3d_comp(p, st0, e, st, C) != want) return -1.0;
  for (int pass = 0; pass < 2; ++pass) {
    const double h = pass == 0 ? 1.0e-7 : 0.5e-7;
    for (int j = 0; j < 6; ++j) {
      double ep[6], em[6];
      for (int i = 0; i < 6; ++i) ep[i] = em[i] = e[i];
      ep[j] += h;
      em[j] -= h;
      HSState sp, sm;
      double Cp[6][6], Cm[6][6];
      return_map_3d_comp(p, st0, ep, sp, Cp);
      return_map_3d_comp(p, st0, em, sm, Cm);
      for (int i = 0; i < 6; ++i) (pass == 0 ? F1 : F2)[i][j] = (sp.sig[i] - sm.sig[i]) / (2.0 * h);
    }
  }
  for (int i = 0; i < 6; ++i)
    for (int j = 0; j < 6; ++j) R[i][j] = (4.0 * F2[i][j] - F1[i][j]) / 3.0;
  return frob_norm_diff(C, R) / std::max(1.0, frob_norm(R));
}

static HSParams g11_base(int lode, double psi, int mode) {
  HSParams p;
  p.E50_ref = 37000.0; p.Eoed_ref = 29600.0; p.Eur_ref = 90000.0; p.m = 0.5; p.c = 5.0;
  p.phi_deg = 38.0; p.psi_deg = psi; p.K0nc = 0.38; p.lode_shape = lode; p.contractancy = mode;
  return p;
}

static HSParams g11_till(int lode, double psi, int mode) {
  HSParams p;
  p.E50_ref = 15460.0 * 1.1 / 2.0; p.Eoed_ref = 6150.0; p.Eur_ref = 25750.0; p.m = 0.7; p.c = 6.0;
  p.phi_deg = 28.0; p.psi_deg = psi; p.nu_ur = 0.29; p.p_ref = 100.0; p.Rf = 0.9; p.K0nc = 0.8;
  p.lode_shape = lode; p.contractancy = mode;
  return p;
}

static HSParams g11_sand(double phi, double psi, int mode) {
  HSParams p;
  p.E50_ref = 20000.0; p.Eoed_ref = 20000.0; p.Eur_ref = 90000.0; p.m = 0.5; p.c = 0.0;
  p.phi_deg = phi; p.psi_deg = psi; p.contractancy = mode;
  return p;
}

static int check_g11_contractancy() {
  typedef ladruno_dual::Dual<1> D1;
  {   // (a) transcription and the hand derivative
    struct Set { const char* n; HSParams p; };
    std::vector<Set> sets = {{"off_base", g11_base(LODE_MC, 10.0, CONTRACTANCY_OFF)},
                             {"psi_m3", g11_sand(30.0, -3.0, CONTRACTANCY_PSI)},
                             {"ld_b1", g11_sand(30.0, 0.0, CONTRACTANCY_LD)},
                             {"ld_t7", g11_base(LODE_MC, 8.0, CONTRACTANCY_LD)},
                             {"ld_35_5", g11_sand(35.0, 5.0, CONTRACTANCY_LD)},
                             {"ld_42_16", g11_sand(42.0, 16.0, CONTRACTANCY_LD)},   // s_ld > sin phi_cv: min(0, .) acts
                             {"ld_till", g11_till(LODE_MC, 6.0, CONTRACTANCY_LD)}};
    for (Set& S : sets) {
      if (!S.p.finalize()) { std::fprintf(stderr, "FAIL [g11 %s]: finalize\n", S.n); return 35; }
      const G11Rule r = {S.p.contractancy, S.p.sin_phi, S.p.sin_psi, S.p.sin_phicv};
      double ev = 0.0, ed = 0.0;
      bool bit = true;
      for (int i = 0; i < 2000; ++i) {
        const double s = 0.995 * i / 1999.0;
        double d = 0.0;
        const double v = S.p.mobilised_sin_psi(s, &d);
        ev = std::max(ev, std::fabs(v - g11_rule(r, s)));
        D1 dd;
        const D1 vd = S.p.mobilised_sin_psi(D1::variable(s, 0), &dd);
        if (vd.v != v || dd.v != d) bit = false;
        ed = std::max(ed, std::fabs(d - vd.d[0]) / std::max(1.0, std::fabs(vd.d[0])));
      }
      std::cerr << std::setprecision(17) << "G11RULE " << S.n << " value_err " << ev << " deriv_err " << ed
                << " dual_bitid " << (bit ? 1 : 0) << "\n";
      if (!(ev <= 1.0e-14) || !(ed <= 1.0e-12) || !bit) {
        std::fprintf(stderr, "FAIL [g11 %s]: rule value_err %.3e deriv_err %.3e bit %d\n", S.n, ev, ed, bit ? 1 : 0);
        return 35;
      }
    }
  }
  {   // (b) OFF below the threshold, PSI with psi >= 0 == OFF
    for (int lode : {LODE_MC, LODE_MN}) {
      HSParams po = g11_base(lode, 10.0, CONTRACTANCY_OFF), pp = g11_base(lode, 10.0, CONTRACTANCY_PSI);
      if (!po.finalize() || !pp.finalize()) return 35;
      if (std::memcmp(&po.alpha_cap, &pp.alpha_cap, sizeof(double)) != 0 ||
          std::memcmp(&po.beta_cap, &pp.beta_cap, sizeof(double)) != 0) {
        std::fprintf(stderr, "FAIL [g11]: PSI with psi >= 0 moved the cap\n");
        return 35;
      }
      for (int i = 0; i < 2000; ++i) {
        const double s = 0.995 * i / 1999.0;
        double d0 = 1.0, d1 = 2.0;
        const double v0 = po.mobilised_sin_psi(s, &d0), v1 = pp.mobilised_sin_psi(s, &d1);
        if (std::memcmp(&v0, &v1, sizeof(double)) != 0 || std::memcmp(&d0, &d1, sizeof(double)) != 0 ||
            (s < 0.75 * po.sin_phi && (v0 != 0.0 || d0 != 0.0))) {
          std::fprintf(stderr, "FAIL [g11]: OFF / PSI(psi >= 0) at s = %.17g\n", s);
          return 35;
        }
      }
    }
  }
  {   // (c) the admissibility grid and its boundary
    for (int lode : {LODE_MC, LODE_MN}) {
      double Dk = 0.0;
      for (double psi : {-2.0, -4.0, -5.0}) {
        HSParams p = g11_till(lode, psi, CONTRACTANCY_PSI);
        if (!p.finalize()) return 35;
        p.contractancy_admissible(&Dk);
        const double Dt = g11_D(p);
        std::cerr << std::setprecision(17) << "G11ADM " << (lode == LODE_MC ? "mc" : "mn") << " psi " << psi
                  << " D_min " << Dk << " D_tb " << Dt << "\n";
        if (!(std::fabs(Dk - Dt) <= 1.0e-14)) return 35;
      }
      HSParams pl = g11_till(lode, 6.0, CONTRACTANCY_LD);
      if (!pl.finalize()) return 35;
      pl.contractancy_admissible(&Dk);
      if (!(std::fabs(Dk - g11_D(pl)) <= 1.0e-14)) return 35;
      for (double target : {HSParams::kContractKappa + 0.02, HSParams::kContractKappa - 0.02}) {
        double lo = -6.5, hi = -3.5;   // g11_D falls as psi falls (till set: 0.15 at -6, 0.43 at -4)
        for (int it = 0; it < 60; ++it) {
          const double mid = 0.5 * (lo + hi);
          HSParams q = g11_till(lode, mid, CONTRACTANCY_PSI);
          if (!q.finalize()) return 35;
          if (g11_D(q) > target) hi = mid; else lo = mid;
        }
        HSParams q = g11_till(lode, 0.5 * (lo + hi), CONTRACTANCY_PSI);
        if (!q.finalize()) return 35;
        const bool ok = q.contractancy_admissible(&Dk);
        std::cerr << std::setprecision(17) << "G11ADM " << (lode == LODE_MC ? "mc" : "mn") << " boundary psi "
                  << q.psi_deg << " D_min " << Dk << " accepted " << (ok ? 1 : 0) << "\n";
        if (ok != (target > HSParams::kContractKappa) || !(std::fabs(Dk - target) < 1.0e-9)) return 35;
      }
    }
  }
  {   // (d) finalize gating
    HSParams a = g11_sand(30.0, -1.0, CONTRACTANCY_OFF), b = g11_sand(30.0, -1.0, CONTRACTANCY_PSI);
    HSParams c = g11_sand(30.0, -1.0, CONTRACTANCY_LD), d = g11_sand(30.0, 5.0, 3);
    HSParams e = g11_sand(30.0, -89.5, CONTRACTANCY_PSI);
    if (a.finalize() || !b.finalize() || c.finalize() || d.finalize() || e.finalize()) {
      std::fprintf(stderr, "FAIL [g11]: finalize gating\n");
      return 35;
    }
  }
  {   // (e) WP-310 review round 1: the runtime guards behind the parse-time grid check. A -contractancy psi set that
      // contractancy_admissible refuses (D_min < kappa) is built directly (the material never runs one), psi chosen
      // by bisection on the guard's own factor so that it is 0.06 (< kappa / 2 = 0.125, > 0: a near-singular but
      // solvable step) at a constructed point, x = 0.5. r2: a trial 2 % outside the failure line, solve_regime2_failure
      // (D2 = denom / (g Ge Theta), nu 0.35); r4: a trial back-computed from a point on the failure line x the
      // hardening cap (alpha 0.5, d gamma 1e-4, the committed cap at 0.9 of the target), solve_regime4_corner in failure
      // mode (D4 = regime4_flow_D). Gate (declared before the run): the set is inadmissible, 0 < D < kappa / 2 at the
      // point, and the solver returns false (fails closed). Without the guards both solvers return a step (checked by
      // mutation, WP-310 review round 1).
    for (int lode : {LODE_MC, LODE_MN}) {
      const char* L = (lode == LODE_MC) ? "mc" : "mn";
      const double xg = 0.5;
      double Th = 0.0, dTh = 0.0, k3 = 0.0, dk3 = 0.0, Ths = 0.0, dThs = 0.0, k1 = 0.0, dk1 = 0.0;
      auto mk = [&](double psi, double nu, double alpha) {
        HSParams q = g11_sand(30.0, psi, CONTRACTANCY_PSI);
        q.c = 5.0; q.nu_ur = nu; q.lode_shape = lode;
        if (alpha > 0.0) q.user_alpha_cap = alpha;
        return q;
      };
      // r2
      auto D2_of = [&](const HSParams& q) {
        lode_factors_and_derivs(q, xg, Th, dTh, k3, dk3, Ths, dThs);
        k1_and_deriv(q, xg, k1, dk1);
        double cg = 0.0, dcx = 0.0, dcs = 0.0;
        gamma_factor(k1, dk1, q.sin_psi, cg, dcx, dcs);
        const double g = 3.0 / cg;
        return (g * Th + q.M_c * (q.Kur_ref / q.Gur_ref) * q.sin_psi) / (g * Th);
      };
      double lo = -60.0, hi = -1.0;
      for (int it = 0; it < 60; ++it) {
        const double mid = 0.5 * (lo + hi);
        HSParams q = mk(mid, 0.35, -1.0);
        if (!q.finalize()) return 35;
        if (D2_of(q) > 0.06) hi = mid; else lo = mid;
      }
      HSParams p2 = mk(0.5 * (lo + hi), 0.35, -1.0);
      if (!p2.finalize()) return 35;
      const double D2 = D2_of(p2);
      double Dm2 = 0.0;
      const bool adm2 = p2.contractancy_admissible(&Dm2);
      const double Ge = 0.6 * p2.Gur_ref, Ke = (p2.Kur_ref / p2.Gur_ref) * Ge;
      const double ptr2 = 50.0, qtr2 = 1.02 * p2.M_c * (ptr2 + p2.a_apex) / Th;
      double po = 0.0, qo = 0.0, dgo = 0.0, sens[2][4];
      const bool r2 = solve_regime2_failure(p2, ptr2, qtr2, Th, dTh, k1, dk1, Ke, Ge, 0.6, po, qo, dgo, sens);
      std::cerr << std::setprecision(17) << "G11GUARD r2 " << L << " psi " << p2.psi_deg << " D " << D2 << " D_min "
                << Dm2 << " admissible " << (adm2 ? 1 : 0) << " solved " << (r2 ? 1 : 0) << "\n";
      if (adm2 || !(D2 > 0.0 && D2 < 0.5 * HSParams::kContractKappa) || r2) {
        std::fprintf(stderr, "FAIL [g11 guard r2 %s]: admissible %d D %.3e solved %d\n", L, adm2 ? 1 : 0, D2,
                     r2 ? 1 : 0);
        return 35;
      }
      // r4 (failure + cap corner)
      struct R4 { double pc, qc, ppn, ptr, qtr, Ge, Ke; };
      auto build_r4 = [&](const HSParams& q, R4& c) {
        lode_factors_and_derivs(q, xg, Th, dTh, k3, dk3, Ths, dThs);
        k1_and_deriv(q, xg, k1, dk1);
        const double a = q.a_apex, alpha2 = q.alpha_cap * q.alpha_cap;
        c.pc = 60.0;
        c.qc = q.M_c * (c.pc + a) / Th;
        const double phat = c.pc + a;
        const double target = std::sqrt(c.qc * c.qc / alpha2 + phat * phat);
        c.ppn = 0.9 * target - a;
        const double dv = cap_dv_inverse<double>(q, c.ppn, target);
        double cg = 0.0, dcx = 0.0, dcs = 0.0;
        gamma_factor<double>(k1, 0.0, q.sin_psi, cg, dcx, dcs);
        const double dg = 1.0e-4, kcap = c.qc / (alpha2 * phat);
        c.Ge = 0.6 * q.Gur_ref;
        c.Ke = (q.Kur_ref / q.Gur_ref) * c.Ge;
        c.ptr = c.pc + c.Ke * (dv - q.sin_psi * dg);
        c.qtr = c.qc + 3.0 * c.Ge * (dg / cg + kcap * dv);
        return regime4_flow_D(q, c.pc, c.qc, k3, Ths, k1, 0.6, true);
      };
      lo = -60.0; hi = -0.5;
      for (int it = 0; it < 60; ++it) {
        const double mid = 0.5 * (lo + hi);
        HSParams q = mk(mid, 0.2, 0.5);
        if (!q.finalize()) return 35;
        R4 c;
        if (build_r4(q, c) > 0.06) hi = mid; else lo = mid;
      }
      HSParams p4 = mk(0.5 * (lo + hi), 0.2, 0.5);
      if (!p4.finalize()) return 35;
      R4 c4;
      const double D4 = build_r4(p4, c4);
      double Dm4 = 0.0;
      const bool adm4 = p4.contractancy_admissible(&Dm4);
      double pp4 = 0.0;
      const bool r4 = solve_regime4_corner(p4, c4.ptr, c4.qtr, Th, dTh, k3, dk3, Ths, dThs, k1, dk1, c4.Ke, c4.Ge, 0.0,
                                           c4.ppn, 0.6, true, po, qo, dgo, pp4, sens);
      std::cerr << std::setprecision(17) << "G11GUARD r4 " << L << " psi " << p4.psi_deg << " D " << D4 << " D_min "
                << Dm4 << " admissible " << (adm4 ? 1 : 0) << " solved " << (r4 ? 1 : 0) << "\n";
      if (adm4 || !(D4 > 0.0 && D4 < 0.5 * HSParams::kContractKappa) || r4) {
        std::fprintf(stderr, "FAIL [g11 guard r4 %s]: admissible %d D %.3e solved %d\n", L, adm4 ? 1 : 0, D4,
                     r4 ? 1 : 0);
        return 35;
      }
    }
  }
  {   // (f) WP-324: the values of the rule at phi 35, psi 5, the same for every K0nc
    const double kDeg = 3.14159265358979323846 / 180.0;
    const double at[6] = {5.0, 10.0, 20.0, 25.0, 28.0, 30.0}, want[6] = {-1.830, -1.830, -1.830, -1.501, -0.728, -0.208};
    double first[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    int n = 0;
    for (double K0 : {-1.0, 0.5, 0.6, 0.8}) {
      HSParams p = g11_sand(35.0, 5.0, CONTRACTANCY_LD);
      p.K0nc = K0;
      if (!p.finalize()) return 35;
      double v[6], top = -1.0, worst = 0.0;
      bool same = true;
      for (int i = 0; i < 6; ++i) {
        v[i] = p.mobilised_sin_psi(std::sin(at[i] * kDeg));
        if (n == 0) first[i] = v[i];
        same = same && std::memcmp(&v[i], &first[i], sizeof(double)) == 0;
        worst = std::max(worst, std::fabs(std::asin(v[i]) / kDeg - want[i]));
      }
      for (int i = 1; i < 2000; ++i) top = std::max(top, p.mobilised_sin_psi(p.sin_phicv * i / 2000.0));
      const double at_cv = p.mobilised_sin_psi(p.sin_phicv * (1.0 - 1.0e-15));
      std::cerr << std::setprecision(17) << "G11VAL " << p.K0nc << " " << p.alpha_cap << " " << p.beta_cap;
      for (double x : v) std::cerr << " " << x;
      std::cerr << " worst_deg " << worst << " same " << (same ? 1 : 0) << " max " << top << " at_cv " << at_cv << "\n";
      if (!(worst <= 2.0e-3) || !same || !(top < 0.0) || !(std::fabs(at_cv) <= 1.0e-12)) {
        std::fprintf(stderr, "FAIL [g11 values]: K0nc %.3f worst %.3e deg same %d max %.3e at phi_cv %.3e\n", p.K0nc,
                     worst, same ? 1 : 0, top, at_cv);
        return 35;
      }
      ++n;
    }
  }
  // exit 36: FD tangents at contractant returns
  const double sig_fail[6] = {415.0, 95.0, 90.0, 12.0, -8.0, 5.0};
  const double e_fl[6] = {2.5e-2, -1.2e-2, -1.2e-2, 3.0e-3, -1.0e-3, 1.0e-3};
  const double e_fc[6] = {2.5e-2, -9.0e-3, -9.0e-3, 3.0e-3, -1.0e-3, 1.0e-3};
  const double e_nf[6] = {2.0e-4, -1.0e-4, -1.1e-4, 5.0e-5, -2.0e-5, 1.0e-5};
  const double sig_lat30[6] = {100.0, 30.0, 30.0, 0.0, 0.0, 0.0};
  const double e_sc1[6] = {1.5e-3, 0.0, 0.0, 1.0e-4, -5.0e-5, 3.0e-5};
  const double e_sc2[6] = {2.0e-3, -2.0e-4, -2.0e-4, 1.0e-4, -5.0e-5, 3.0e-5};
  const double sig_ld1[6] = {120.0, 90.0, 80.0, 8.0, -5.0, 3.0};
  const double e_ld1[6] = {1.5e-3, -5.0e-4, -6.0e-4, 3.0e-4, -1.0e-4, 1.0e-4};
  const double sig_ld4[6] = {100.0, 80.0, 80.0, 0.0, 0.0, 0.0};
  const double e_ld4[6] = {1.5e-3, 1.0e-4, 0.0, 1.0e-4, -5.0e-5, 3.0e-5};
  const double sig_ld1s[6] = {180.0, 84.0, 80.0, 8.0, -5.0, 3.0};   // WP-324: s_ld < s < sin phi_cv
  const double sig_ld4s[6] = {180.0, 86.0, 84.0, 0.0, 0.0, 0.0};
  const double e_ld4s[6] = {1.5e-3, -6.0e-4, -6.0e-4, 1.0e-4, -5.0e-5, 3.0e-5};
  for (int lode : {LODE_MC, LODE_MN}) {
    const char* L = (lode == LODE_MC) ? "mc" : "mn";
    HSParams pp = g11_base(lode, -3.0, CONTRACTANCY_PSI), pt = g11_till(lode, 6.0, CONTRACTANCY_LD);
    if (!pp.finalize() || !pt.finalize()) return 36;
    auto nf = [&](double f, double sig[6]) {
      const double q = f * 6.0 * pp.sin_phi / (3.0 - pp.sin_phi) * (100.0 + pp.a_apex);
      sig[0] = 100.0 + 2.0 * q / 3.0; sig[1] = sig[2] = 100.0 - q / 3.0; sig[3] = sig[4] = sig[5] = 0.0;
    };
    double s072[6], s085[6];
    nf(0.72, s072);
    nf(0.85, s085);
    struct Leg {
      const char* n; const HSParams* p; const double* sig; double ocr; const double* e; ActiveRegime reg; bool rich;
      bool slope = false;   // WP-324: dv/ds must not vanish at the solution
    };
    const Leg legs[] = {{"psi_shear_ramp", &pp, s072, 15.0, e_nf, REGIME_SHEAR, true},
                        {"psi_shear_above", &pp, s085, 15.0, e_nf, REGIME_SHEAR, true},
                        {"psi_failure", &pp, sig_fail, 15.0, e_fl, REGIME_FAILURE, false},
                        {"psi_shear_cap_ramp", &pp, sig_lat30, 1.0, e_sc1, REGIME_SHEAR_CAP, false},
                        {"psi_shear_cap_above", &pp, sig_lat30, 1.0, e_sc2, REGIME_SHEAR_CAP, false},
                        {"psi_failure_cap", &pp, sig_fail, 1.0, e_fc, REGIME_FAILURE_CAP, false},
                        {"ld_shear", &pt, sig_ld1, 6.0, e_ld1, REGIME_SHEAR, false},
                        {"ld_shear_cap", &pt, sig_ld4, 1.0, e_ld4, REGIME_SHEAR_CAP, false},
                        {"ld_shear_slope", &pt, sig_ld1s, 6.0, e_ld1, REGIME_SHEAR, false, true},
                        {"ld_shear_cap_slope", &pt, sig_ld4s, 1.0, e_ld4s, REGIME_SHEAR_CAP, false, true}};
    for (const Leg& g : legs) {
      const HSParams& p = *g.p;
      HSState st0, st1;
      double C[6][6];
      initialize_state_from_stress(p, g.sig, st0, g.ocr);
      return_map_3d_comp(p, st0, g.e, st1, C);
      double pm, q, x, Th, dq[6], dTh[6];
      invariants_and_lode_grad(p, st1.sig, pm, q, x, Th, dq, dTh);
      double Thx, dThx, k3, dk3, Ths, dThs;
      lode_factors_and_derivs(p, x, Thx, dThx, k3, dk3, Ths, dThs);
      double sp = 0.0, d1 = 0.0, d2 = 0.0;
      rowe_dilatancy<double>(p, pm, q, st1.void_ratio, sp, d1, d2, k3, Ths);
      const double p_hat = std::max(p.p_min, pm + p.a_apex);
      const double s3 = std::max(p.p_min, p_hat - k3 * q), qs = Ths * q;
      const double s = qs / std::max(p.p_min, 2.0 * s3 + qs);
      const bool flow_const = (g.reg == REGIME_FAILURE || g.reg == REGIME_FAILURE_CAP);
      const double spsim = flow_const ? p.sin_psi : sp;
      double dk = 1.0;
      if (!flow_const) {
        std::vector<double> knots;
        if (p.contractancy == CONTRACTANCY_PSI) {
          knots = {0.75 * p.sin_phi, 0.8 * p.sin_phi};
        } else {
          knots = {0.05 * p.sin_phi, p.sin_phi / (2.0 - p.sin_phi), p.sin_phicv};
          for (int i = 1; i <= 20000; ++i) {   // the min(0, .) switch of the LD branch
            const double a = p.sin_phicv * (i - 1) / 20000.0, b = p.sin_phicv * i / 20000.0;
            if (a < 0.05 * p.sin_phi) continue;
            const double va = p.ld_core<double>(a, nullptr), vb = p.ld_core<double>(b, nullptr);
            if ((va < 0.0) != (vb < 0.0)) knots.push_back(b);
          }
        }
        for (double k : knots) dk = std::min(dk, std::fabs(s - k));
      }
      const double rich = g.rich ? g11_fd_richardson(p, st0, g.e, g.reg) : 0.0;
      double dvds = 0.0;
      p.mobilised_sin_psi(s, &dvds);
      std::cerr << std::setprecision(17) << "G11FD " << g.n << "_" << L << " " << static_cast<int>(g.reg) << " s "
                << s << " spsim " << spsim << " dknot " << dk << " fd_rich " << rich << " dvds " << dvds << "\n";
      if (g.slope && !(dvds > 0.05)) {
        std::fprintf(stderr, "FAIL [g11 %s_%s]: dv/ds %.3e, not on the slope of the rule\n", g.n, L, dvds);
        return 36;
      }
      if (!(spsim < -1.0e-3) || !(dk >= 1.0e-3)) {
        std::fprintf(stderr, "FAIL [g11 %s_%s]: not a contractant off-knot state (spsim %.3e dknot %.3e)\n", g.n, L,
                     spsim, dk);
        return 36;
      }
      if (g.rich) {
        if (!(rich >= 0.0 && rich <= 1.0e-7)) {
          std::fprintf(stderr, "FAIL [g11_%s_%s]: Richardson FD rel_err=%.3e > 1e-7\n", g.n, L, rich);
          return 36;
        }
        continue;
      }
      std::string lbl = std::string("g11_") + g.n + "_" + L;
      if (!check_fd_tangent(p, st0, g.e, g.reg, lbl.c_str())) return 36;
    }
  }
  std::fprintf(stderr, "G11 OK\n");
  return 0;
}

// WP-310 (G17): HSState::eps_p, the plastic strain tensor (compression positive, Voigt 00 11 22 01 12 02, engineering
// shear), booked by plastic_strain_accumulate in return_map_3d_comp's reconstruction from the step's own moduli,
// d eps^p = C_e(Ke, Ge)^-1 : (sig_tr - sig_new), and the read-only helpers mobilisation_measures and
// cap_state_measures. Built only against the current header (the pre-WP-268 one has no eps_p) and printing only to
// stderr (the WP-268 lane compares stdout). Exit 31 (WP-310's G17 slot). Bars fixed before the first run
// (wave-c/G17/declarations_after.md):
//   (i)   d gamma_p == e1 - e2 - e3 of the tensor increment (principal values, sorted descending) on every
//         regime-1/2 return with d gamma_p > 0 of isochoric strain-driven TXC and TXE paths (relative 1e-10: the k1
//         smoothing is exact on the meridians) and of the b = 0.5 (x = 0) path (3e-4: k1 differs from the exact
//         s_1 / q by <= 2.52e-4 off the meridians), mc and mn, m = 0.5, at least 10 returns per path;
//   (ii)  an elastic return (an unloading step after yielding, and the nil step) leaves eps_p bitwise (memcmp);
//   (iii) m = 0, c = 10: eps_p == eps - C_e^-1 (sig - sig_0) to 1e-12 absolute over a committed 20-step path that
//         visits regimes 3, 4 and 6 (asserted: the validity of the check);
//   (iv)  return_map_3d_comp_substep (substep_exp 6): (iii)'s closed form over the same path, and the TXC identity of
//         (i) with m = 0.5 (some call with K > 1 asserted);
//   (v)   doTangent = false books the same eps_p bits (memcmp) and regime as true on every call of (i)-(iii);
//   (vi)  helpers: on the regime-2 returns of drained mc TXC and TXE paths (200 axial steps of +-5e-4 from OCR 5, the
//         lateral stress held at 100 by a Newton loop on the lateral strain, as the mirror's drained step) q/q_f and
//         tau_rel within 1e-12 of 1 and psi_m within 1e-10 rad of psi (Rowe at phi_m = phi), at least 4 states per
//         path; cap_state_measures of an isotropic -OCR 2 state is [100, 200, 2] within 1e-12. (The isochoric paths of
//         (i) climb into shear+cap and never fail: checked with the mirror before this block ran.)
//   G17 <name> <lode> <n> <worst> lines (stderr), then "G17 OK"; test_ladruno_hs_kernel_cpp.py reads them back.
static double g17_dgam_principal(const double a[6], const double b[6]) {
  double d[6];
  for (int i = 0; i < 6; ++i) d[i] = b[i] - a[i];
  const double A[3][3] = {{d[0], 0.5 * d[3], 0.5 * d[5]}, {0.5 * d[3], d[1], 0.5 * d[4]},
                          {0.5 * d[5], 0.5 * d[4], d[2]}};
  double l[3], V[3][3];
  sym_eigen_3x3(A, l, V);   // ascending
  return l[2] - l[1] - l[0];
}

// max_i |eps_p - (eps - C_e^-1 (sig - sig0))| with the reference moduli (m = 0: Ke = Kur_ref, Ge = Gur_ref)
static double g17_closed_form_gap(const HSParams& p, const HSState& st, const double sig0[6]) {
  double d[6];
  for (int i = 0; i < 6; ++i) d[i] = st.sig[i] - sig0[i];
  const double pd = (d[0] + d[1] + d[2]) / 3.0;
  double worst = 0.0;
  for (int i = 0; i < 6; ++i) {
    const double el = (i < 3) ? pd / (3.0 * p.Kur_ref) + (d[i] - pd) / (2.0 * p.Gur_ref) : d[i] / p.Gur_ref;
    worst = std::max(worst, std::fabs(st.eps_p[i] - (st.eps[i] - el)));
  }
  return worst;
}

static HSParams g17_params(double m, double c, double phi, double psi, int lode) {
  HSParams p;
  p.E50_ref = 35000.0; p.Eoed_ref = 35000.0; p.Eur_ref = 105000.0; p.m = m; p.c = c;
  p.phi_deg = phi; p.psi_deg = psi; p.lode_shape = lode;
  return p;
}

// WP-310 (G13): deck SU of test_wp293_g13_phi0.py, phi = 0 (Ei = 2 E50 / (2 - Rf) = 10909.09, qf0 = 2c = 60,
// qa = qf0 / Rf, Gur = 7500, Kur = 10000). Not finalized here. HSsmall: G0ref 30000, gamma07 2e-4.
static HSParams g13_su_params(int lode, bool small = false) {
  HSParams p;
  p.E50_ref = 6000.0; p.Eoed_ref = 6000.0; p.Eur_ref = 18000.0; p.m = 1.0; p.c = 30.0;
  p.phi_deg = 0.0; p.psi_deg = 0.0; p.nu_ur = 0.2; p.Rf = 0.9; p.p_ref = 100.0; p.lode_shape = lode;
  if (small) { p.use_small_strain = true; p.G0_ref = 30000.0; p.gamma_07 = 2.0e-4; }
  return p;
}

// One committed step from st to e: (v) compares the doTangent = false call; `substep` uses the -substep driver
// (no doTangent flag there) and reports its accepted count.
static ActiveRegime g17_step(const HSParams& p, HSState& st, const double e[6], bool& skip_ok, bool substep,
                             int* accepted = nullptr) {
  HSState a;
  double C1[6][6];
  ActiveRegime r;
  if (substep) {
    HSSubstepInfo info;
    r = return_map_3d_comp_substep(p, st, e, a, C1, &info);
    if (accepted) *accepted = info.accepted;
  } else {
    HSState b;
    double C0[6][6];
    r = return_map_3d_comp(p, st, e, a, C1);
    const ActiveRegime r0 = return_map_3d_comp(p, st, e, b, C0, false);
    if (r0 != r || std::memcmp(a.eps_p, b.eps_p, sizeof a.eps_p) != 0) skip_ok = false;
  }
  if (r != REGIME_REFUSED) st = a;
  return r;
}

// One drained axisymmetric step: axial strain e_a on component 0, the lateral strains (1, 2, equal) iterated until
// sig[1] = sig[2] = sig_lat (Newton on the consistent tangent, |residual| <= 1e-11 sig_lat).
static ActiveRegime g17_drained_step(const HSParams& p, HSState& st, double e_a, double sig_lat) {
  double e_l = st.eps[1];
  for (int it = 0; it < 60; ++it) {
    const double e[6] = {e_a, e_l, e_l, 0.0, 0.0, 0.0};
    HSState a;
    double C[6][6];
    const ActiveRegime r = return_map_3d_comp(p, st, e, a, C);
    if (r == REGIME_REFUSED) return r;
    const double res = a.sig[1] - sig_lat;
    if (std::fabs(res) <= 1.0e-11 * sig_lat) {
      st = a;
      return r;
    }
    const double k = C[1][1] + C[1][2];
    if (!(std::fabs(k) > 0.0)) return REGIME_REFUSED;
    e_l -= res / k;
  }
  return REGIME_REFUSED;
}

static int check_g17_plastic_strain() {
  bool skip_ok = true;
  const double iso100[6] = {100.0, 100.0, 100.0, 0.0, 0.0, 0.0};
  std::cerr << std::setprecision(6);
  // ---- (i), (ii), (vi) mobilisation, (iv) identity ------------------------------------------------------------
  struct Leg { const char* name; double d[6]; double tol; bool sub; };
  const Leg legs[] = {{"identity_txc", {5.0e-4, -2.5e-4, -2.5e-4, 0.0, 0.0, 0.0}, 1.0e-10, false},
                      {"identity_txe", {-5.0e-4, 2.5e-4, 2.5e-4, 0.0, 0.0, 0.0}, 1.0e-10, false},
                      {"identity_x0", {5.0e-4, 0.0, -5.0e-4, 0.0, 0.0, 0.0}, 3.0e-4, false},
                      {"substep_identity", {5.0e-4, -2.5e-4, -2.5e-4, 0.0, 0.0, 0.0}, 1.0e-10, true}};
  const double psi_deg = 12.0;
  int n_fail_helper = 0, k_max = 0;
  double worst_helper = 0.0, worst_psi = 0.0;
  for (const Leg& L : legs) {
    for (int lode : {LODE_MC, LODE_MN}) {
      HSParams p = g17_params(0.5, 0.0, 42.0, psi_deg, lode);
      if (L.sub) p.substep_exp = 6;
      if (!p.finalize()) return 31;
      HSState st;
      initialize_state_from_stress(p, iso100, st, 5.0);
      int n = 0;
      double worst = 0.0;
      for (int k = 1; k <= 60; ++k) {
        double e[6];
        for (int i = 0; i < 6; ++i) e[i] = st.eps[i] + L.d[i];
        const HSState prev = st;
        int acc = 0;
        const ActiveRegime r = g17_step(p, st, e, skip_ok, L.sub, &acc);
        if (r == REGIME_REFUSED) {
          std::fprintf(stderr, "FAIL [g17 %s lode %d]: refused at step %d\n", L.name, lode, k);
          return 31;
        }
        k_max = std::max(k_max, acc);
        const double dg = st.gamma_p - prev.gamma_p;
        if ((r == REGIME_SHEAR || r == REGIME_FAILURE) && dg > 0.0) {
          worst = std::max(worst, std::fabs(dg - g17_dgam_principal(prev.eps_p, st.eps_p)) / std::max(dg, 1.0e-12));
          ++n;
        }
      }
      std::cerr << "G17 " << L.name << " " << lode << " " << n << " " << worst << "\n";
      if (n < 10 || !(worst <= L.tol)) {
        std::fprintf(stderr, "FAIL [g17 %s lode %d]: %d returns, worst %.3e > %.1e\n", L.name, lode, n, worst, L.tol);
        return 31;
      }
      if (std::strcmp(L.name, "identity_txc") == 0 && lode == LODE_MC) {   // (ii) from the yielded end state
        const HSState yielded = st;
        double e[6];
        for (int i = 0; i < 6; ++i) e[i] = st.eps[i] - 0.05 * L.d[i];
        const ActiveRegime ru = g17_step(p, st, e, skip_ok, false);
        HSState nil;
        double Cn[6][6];
        const ActiveRegime rn = return_map_3d_comp(p, yielded, yielded.eps, nil, Cn);
        const bool ok = ru == REGIME_ELASTIC && rn == REGIME_ELASTIC &&
                        std::memcmp(st.eps_p, yielded.eps_p, sizeof st.eps_p) == 0 &&
                        std::memcmp(nil.eps_p, yielded.eps_p, sizeof nil.eps_p) == 0;
        std::cerr << "G17 elastic " << lode << " " << static_cast<int>(ru) << " " << (ok ? 1 : 0) << "\n";
        if (!ok) {
          std::fprintf(stderr, "FAIL [g17 elastic]: regimes %d / %d or eps_p moved\n", static_cast<int>(ru),
                       static_cast<int>(rn));
          return 31;
        }
      }
    }
  }
  // ---- (vi) mobilisation at drained mc TXC / TXE failure -------------------------------------------------------
  int n_fail_min = 1 << 30;
  for (double sgn : {1.0, -1.0}) {
    HSParams p = g17_params(0.5, 0.0, 42.0, psi_deg, LODE_MC);
    if (!p.finalize()) return 31;
    HSState st;
    initialize_state_from_stress(p, iso100, st, 5.0);
    int n = 0;
    for (int k = 1; k <= 200; ++k) {
      const ActiveRegime r = g17_drained_step(p, st, st.eps[0] + sgn * 5.0e-4, 100.0);
      if (r == REGIME_REFUSED) {
        std::fprintf(stderr, "FAIL [g17 drained %s]: refused at step %d\n", sgn > 0 ? "txc" : "txe", k);
        return 31;
      }
      if (r != REGIME_FAILURE) continue;
      double mob[4];
      mobilisation_measures(p, st.sig, st.void_ratio, mob);
      worst_helper = std::max(worst_helper, std::max(std::fabs(mob[0] - 1.0), std::fabs(mob[1] - 1.0)));
      worst_psi = std::max(worst_psi, std::fabs(mob[3] * (kPi / 180.0) - psi_deg * (kPi / 180.0)));
      ++n;
    }
    n_fail_helper += n;
    n_fail_min = std::min(n_fail_min, n);
  }
  std::cerr << "G17 substep_k " << k_max << "\n";
  std::cerr << "G17 helpers_failure " << n_fail_helper << " " << worst_helper << " " << worst_psi << " "
            << n_fail_min << "\n";
  if (k_max < 2 || n_fail_min < 4 || !(worst_helper <= 1.0e-12) || !(worst_psi <= 1.0e-10)) {
    std::fprintf(stderr, "FAIL [g17 helpers / substep]: K max %d, %d failure states, |q/q_f - 1|, |tau - 1| %.3e, "
                 "|psi_m - psi| %.3e rad\n", k_max, n_fail_helper, worst_helper, worst_psi);
    return 31;
  }
  // ---- (iii), (iv) closed form, m = 0, c = 10 -------------------------------------------------------------------
  // WP-310 (G05): rows 2-3 run the same path with -tension rankine (the Rankine returns hand (p, q, sens) to the
  // shared reconstruction, so eps_p is booked there too): rankine_closed, rankine_substep_closed.
  for (int leg = 0; leg < 4; ++leg) {
    const int sub = leg % 2;
    const bool rk = leg >= 2;
    HSParams p = g17_params(0.0, 10.0, 30.0, 0.0, LODE_MC);
    if (rk) p.tension_mode = TENSION_RANKINE;
    if (sub) p.substep_exp = 6;
    if (!p.finalize()) return 31;
    HSState st;
    initialize_state_from_stress(p, iso100, st);
    bool seen[7] = {false, false, false, false, false, false, false};
    double worst = 0.0;
    for (int k = 1; k <= 20; ++k) {
      double d[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
      if (k <= 5) { d[0] = d[1] = d[2] = 2.0e-4; }
      else if (k <= 10) { d[0] = 4.0e-4; d[3] = 2.0e-4; }
      else { d[0] = d[1] = d[2] = -1.5e-3; }
      double e[6];
      for (int i = 0; i < 6; ++i) e[i] = st.eps[i] + d[i];
      const ActiveRegime r = g17_step(p, st, e, skip_ok, sub != 0);
      if (r == REGIME_REFUSED) {
        std::fprintf(stderr, "FAIL [g17 closed leg %d]: refused at step %d\n", leg, k);
        return 31;
      }
      seen[static_cast<int>(r)] = true;
      worst = std::max(worst, g17_closed_form_gap(p, st, iso100));
    }
    std::cerr << "G17 " << (rk ? "rankine_" : "") << (sub ? "substep_closed" : "closed") << " " << seen[3] << seen[4]
              << seen[6] << " " << worst << "\n";
    if (!seen[REGIME_CAP] || !seen[REGIME_SHEAR_CAP] || !seen[REGIME_TENSION] || !(worst <= 1.0e-12)) {
      std::fprintf(stderr, "FAIL [g17 closed leg %d]: regimes 3/4/6 seen %d%d%d, worst %.3e > 1e-12\n", leg,
                   seen[3], seen[4], seen[6], worst);
      return 31;
    }
  }
  std::cerr << "G17 skip " << (skip_ok ? 1 : 0) << "\n";
  if (!skip_ok) {
    std::fprintf(stderr, "FAIL [g17 skip]: doTangent = false booked other eps_p bits or another regime\n");
    return 31;
  }
  // ---- (vi) cap state -----------------------------------------------------------------------------------------------
  {
    HSParams p = g17_params(0.5, 0.0, 42.0, psi_deg, LODE_MC);
    if (!p.finalize()) return 31;
    HSState st;
    initialize_state_from_stress(p, iso100, st, 2.0);
    double cs[3];
    cap_state_measures(p, st.sig, st.p_p, cs);
    const double gap = std::max(std::fabs(cs[0] - 100.0), std::max(std::fabs(cs[1] - 200.0), std::fabs(cs[2] - 2.0)));
    std::cerr << std::setprecision(17) << "G17 capstate " << cs[0] << " " << cs[1] << " " << cs[2] << "\n";
    if (!(gap <= 1.0e-12)) {
      std::fprintf(stderr, "FAIL [g17 capstate]: [%.17g %.17g %.17g]\n", cs[0], cs[1], cs[2]);
      return 31;
    }
  }
  // ---- WP-310 (G13): phi = 0 rows (deck SU, g13_su_params) --------------------------------------------------------
  //   phi0_closed / phi0_substep_closed: (iii)'s closed form (s = 1 at phi = 0: constant moduli whatever m) from an
  //   isotropic 100 over 12 isochoric TXC steps (e_q 6e-3 each) then 4 isotropic extensions of 4.5e-2, a path through
  //   regimes 1, 2 and 6 (asserted), worst <= 1e-12; the -substep twin through return_map_3d_comp_substep.
  //   phi0_helpers: drained mc TXC and TXE to failure (300 axial steps of +-5e-4 to 15 %, lateral 100; owner
  //   amendment A1 2026-12-12: 200 steps reached failure on neither path): on every regime-2 return q/q_f and
  //   tau_rel within 1e-12 of 1 and phi_m = psi_m = 0 exactly, at least 4 states per path.
  //   phi0_capstate: cap_state_measures at an isotropic 100 state is [0, 0, 0] exactly (no cap at phi = 0).
  std::cerr << std::setprecision(6);
  for (int sub = 0; sub < 2; ++sub) {
    HSParams p = g13_su_params(LODE_MC);
    if (sub) p.substep_exp = 6;
    if (!p.finalize()) {
      std::fprintf(stderr, "FAIL [g17 phi0 closed]: finalize refused phi = 0\n");
      return 31;
    }
    HSState st;
    initialize_state_from_stress(p, iso100, st);
    bool seen[7] = {false, false, false, false, false, false, false};
    double worst = 0.0;
    for (int k = 1; k <= 16; ++k) {
      double d[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
      if (k <= 12) { d[0] = 6.0e-3; d[1] = d[2] = -3.0e-3; }
      else { d[0] = d[1] = d[2] = -1.5e-2; }
      double e[6];
      for (int i = 0; i < 6; ++i) e[i] = st.eps[i] + d[i];
      const ActiveRegime r = g17_step(p, st, e, skip_ok, sub != 0);
      if (r == REGIME_REFUSED) {
        std::fprintf(stderr, "FAIL [g17 phi0 closed %d]: refused at step %d\n", sub, k);
        return 31;
      }
      seen[static_cast<int>(r)] = true;
      worst = std::max(worst, g17_closed_form_gap(p, st, iso100));
    }
    std::cerr << "G17 " << (sub ? "phi0_substep_closed" : "phi0_closed") << " " << seen[1] << seen[2] << seen[6]
              << " " << worst << "\n";
    if (!seen[REGIME_SHEAR] || !seen[REGIME_FAILURE] || !seen[REGIME_TENSION] || !(worst <= 1.0e-12)) {
      std::fprintf(stderr, "FAIL [g17 phi0 closed %d]: regimes 1/2/6 seen %d%d%d, worst %.3e > 1e-12\n", sub,
                   seen[1], seen[2], seen[6], worst);
      return 31;
    }
  }
  {
    int n_min = 1 << 30, n_tot = 0;
    double worst_q = 0.0, worst_ang = 0.0;
    for (double sgn : {1.0, -1.0}) {
      HSParams p = g13_su_params(LODE_MC);
      if (!p.finalize()) return 31;
      HSState st;
      initialize_state_from_stress(p, iso100, st);
      int n = 0;
      for (int k = 1; k <= 300; ++k) {
        const ActiveRegime r = g17_drained_step(p, st, st.eps[0] + sgn * 5.0e-4, 100.0);
        if (r == REGIME_REFUSED) {
          std::fprintf(stderr, "FAIL [g17 phi0 drained %s]: refused at step %d\n", sgn > 0 ? "txc" : "txe", k);
          return 31;
        }
        if (r != REGIME_FAILURE) continue;
        double mob[4];
        mobilisation_measures(p, st.sig, st.void_ratio, mob);
        worst_q = std::max(worst_q, std::max(std::fabs(mob[0] - 1.0), std::fabs(mob[1] - 1.0)));
        if (!(mob[0] == mob[0]) || !(mob[1] == mob[1])) worst_q = 1.0e300;
        worst_ang = std::max(worst_ang, std::max(std::fabs(mob[2]), std::fabs(mob[3])));
        if (!(mob[2] == 0.0) || !(mob[3] == 0.0)) worst_ang = std::max(worst_ang, 1.0e300);
        ++n;
      }
      n_min = std::min(n_min, n);
      n_tot += n;
    }
    std::cerr << "G17 phi0_helpers " << n_tot << " " << worst_q << " " << worst_ang << " " << n_min << "\n";
    if (n_min < 4 || !(worst_q <= 1.0e-12) || !(worst_ang == 0.0)) {
      std::fprintf(stderr, "FAIL [g17 phi0 helpers]: %d failure states (min %d), |q/q_f - 1|, |tau - 1| %.3e, "
                   "angles %.3e\n", n_tot, n_min, worst_q, worst_ang);
      return 31;
    }
    HSParams p = g13_su_params(LODE_MC);
    if (!p.finalize()) return 31;
    HSState st;
    initialize_state_from_stress(p, iso100, st);
    double cs[3];
    cap_state_measures(p, st.sig, st.p_p, cs);
    std::cerr << std::setprecision(17) << "G17 phi0_capstate " << cs[0] << " " << cs[1] << " " << cs[2] << "\n";
    if (!(cs[0] == 0.0 && cs[1] == 0.0 && cs[2] == 0.0)) {
      std::fprintf(stderr, "FAIL [g17 phi0 capstate]: [%.17g %.17g %.17g]\n", cs[0], cs[1], cs[2]);
      return 31;
    }
  }
  std::fprintf(stderr, "G17 OK\n");
  return 0;
}

// WP-310 (G05): `-tension rankine` (HSParams::tension_mode, solve_rankine_corner). Exit 30 (G05's slot of the
// WP-310 allocation); stderr only (the WP-268 bit-identity lane compares stdout). Gates, fixed before the first run
// (scratch wave-c/G05/declarations_after.md):
//   (1) admissibility sweep: a fixed-seed generator (splitmix64, compiler-independent), 5 sets (c, sigma_t, lode, psi)
//       = (20,0,mc,0) (20,0,mn,0) (5,0,mc,10) (20,3,mc,5) (2,0,mn,15) plus 2 contractant sets (-contractancy psi, psi
//       -3 on (20,0,mc); liDafalias on the G11 till set), 150 random admissible states (OCR 1 or 2) x 40 increments of
//       norm 1e-5 .. 5e-3: zero REFUSED, and every return has the kernel's sigma_3 = p - k3 q >= s3c - 1e-12 max(1,
//       |s3c|, q). Every 10th increment also through the -substep driver (1e-6): no accepted return below the plane,
//       and no Rankine-only refusal. Declared "zero REFUSED" there; run 1 refused 23 of 4,200, every one the driver's
//       min-substep refusal (never force-accept, WP-285) and every one refused by the same call in mean mode too (44
//       of 4,200): a pre-existing property of the driver, reported (wave-c/G05/declarations_after.md addendum).
//   (2) mode coverage: apex, T0, TS, TF, TSC reached (sweep and rays); TC and TFC by trials back-computed from a point
//       on Rankine x the hardening cap (TC: the shear surface hardened out of reach; TFC: on the failure line too),
//       solve_rankine_corner called directly. TC was declared for the sweep and missed it (0 of 42,000; the cone-first
//       order keeps a cap return that satisfies the plane; prototype 2 of 30,071): the construction was added and
//       declared after run 1. Their sens against a central FD of the direct call (1e-7 max(1, |fd|)).
//   (3) the tangent: central FD (1e-7) at the first interior point of each mode reached (all 12 perturbed returns in
//       the same mode), ||C - C_fd|| / max(1, ||C_fd||) <= 1e-7; detached modes (apex, TF): the consistent tangent
//       (tension_floor off) against the FD, and C - C_cons == 1e-3 C_e to 1e-12. TF and TFC: d(p, q)/dx of
//       solve_rankine_corner against a central FD in x (1e-5) at 1e-7.
//   (4) continuity: 40 rays (K0 / iso starts x ext / shear / plane / cmp x 5 sets), 1500 returns each from the same
//       committed start: every ||d sigma|| <= 5 ||C_e||_F ||d eps||.
//   (5) identity: c 0, and c 20 with sigma_t 40 >= a - p_min: rankine == mean bit for bit over the sweep's states.
//   (6) skip invariant: doTangent false books the same state and regime as true in rankine mode.
//   (7) (WP-310 review round 1, declared before its run) the -substep projection of a committed stress below the
//       plane (rk_below): every call projected; the zero increment equals the default map's zero step; accepted
//       returns on or above the plane.
//   (8) (WP-310 review round 1, declared before its run) T0's multiplier test: no T0 return from a trial above the
//       plane whose T0 point passes every other T0 test (direct calls).
//   (3') (R1-4, owner 2026-12-20, declared before its run) the tangent at every interior candidate of every mode (up
//       to 40 per mode; interior = all 24 returns at +-h and +-h/2, h = 1e-7, in the mode): Richardson
//       (4 C_fd(h/2) - C_fd(h)) / 3 within 1e-7 max(1, ||C_R||) and the floor gap 1e-12 at every detached one; >= 1
//       interior candidate in apex, T0, TS, TF and TSC.
// G05 lines (stderr) are read back by tests/test_ladruno_hs_kernel_cpp.py.
struct G05Rng {
  unsigned long long s;
  explicit G05Rng(unsigned long long seed) : s(seed) {}
  unsigned long long next() {
    unsigned long long z = (s += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
  }
  double u() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
  double n() {   // Box-Muller
    const double u1 = std::max(u(), 1.0e-300), u2 = u();
    return std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * kPi * u2);
  }
};

static HSParams g05_params(double c, double sigt, int lode, double psi, int mode) {
  HSParams p;
  p.E50_ref = 30000.0; p.Eoed_ref = 30000.0; p.Eur_ref = 90000.0; p.m = 0.5; p.c = c; p.phi_deg = 30.0;
  p.psi_deg = psi; p.nu_ur = 0.2; p.p_ref = 100.0; p.Rf = 0.9; p.sigma_t = sigt; p.lode_shape = lode;
  p.tension_mode = mode;
  return p;
}

static void g05_random_state(const HSParams& p, G05Rng& r, HSState& st) {
  double s[3] = {0.0, 0.0, 0.0};
  for (int it = 0; it < 1000; ++it) {
    for (int i = 0; i < 3; ++i) s[i] = 150.0 * r.u();
    std::sort(s, s + 3, [](double a, double b) { return a > b; });
    if ((s[0] - s[2]) <= (s[0] + s[2] + 2.0 * p.a_apex) * p.sin_phi * 0.95) break;
  }
  double qw = r.n(), qx = r.n(), qy = r.n(), qz = r.n();   // a random rotation (unit quaternion)
  const double nq = std::sqrt(qw * qw + qx * qx + qy * qy + qz * qz);
  qw /= nq; qx /= nq; qy /= nq; qz /= nq;
  const double Q[3][3] = {{1 - 2 * (qy * qy + qz * qz), 2 * (qx * qy - qz * qw), 2 * (qx * qz + qy * qw)},
                          {2 * (qx * qy + qz * qw), 1 - 2 * (qx * qx + qz * qz), 2 * (qy * qz - qx * qw)},
                          {2 * (qx * qz - qy * qw), 2 * (qy * qz + qx * qw), 1 - 2 * (qx * qx + qy * qy)}};
  double T[3][3];
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) {
      T[i][j] = 0.0;
      for (int k = 0; k < 3; ++k) T[i][j] += Q[i][k] * s[k] * Q[j][k];
    }
  const double sig[6] = {T[0][0], T[1][1], T[2][2], T[0][1], T[1][2], T[0][2]};
  const double ocr = (r.u() < 2.0 / 3.0) ? 1.0 : 2.0;
  initialize_state_from_stress(p, sig, st, ocr);
}

static double g05_q(const HSParams& p, const double sig[6]) {
  double pm = 0.0, q = 0.0, x = 1.0, Th = 1.0, dq[6], dTh[6];
  invariants_and_lode_grad(p, sig, pm, q, x, Th, dq, dTh);
  return q;
}

static bool g05_plane_ok(const HSParams& p, const double sig[6]) {
  const double s3c = -p.sigma_t;
  return rankine_sigma3(p, sig) >= s3c - rankine_tol(s3c, g05_q(p, sig));
}

struct G05Cand { int set; HSState st; double e[6]; };

// one return with the mode probe
static ActiveRegime g05_ret(const HSParams& p, const HSState& st, const double e[6], HSState& out, double C[6][6],
                            int& mode, bool floor = true) {
  HSReturnHooks h;
  h.rankine_mode = &mode;
  h.tension_floor = floor;
  mode = -2;
  return return_map_3d_comp(p, st, e, out, C, true, h);
}

static double g05_fro(const double A[6][6]) {
  double s = 0.0;
  for (int i = 0; i < 6; ++i)
    for (int j = 0; j < 6; ++j) s += A[i][j] * A[i][j];
  return std::sqrt(s);
}

// (3) FD at a candidate: returns -1 when not interior, else the relative error (consistent tangent for detached
// modes; *floor_gap gets |C - C_cons - 1e-3 C_e| / ||1e-3 C_e|| there)
static double g05_fd(const HSParams& p, const G05Cand& c, int mode, bool detached, double* floor_gap) {
  HSState s0;
  double C_on[6][6], C_off[6][6];
  int m0 = -2, m1 = -2;
  g05_ret(p, c.st, c.e, s0, C_on, m0, true);
  g05_ret(p, c.st, c.e, s0, C_off, m1, false);
  if (m0 != mode || m1 != mode) return -1.0;
  const double delta = 1.0e-7;
  double C_fd[6][6];
  for (int j = 0; j < 6; ++j) {
    double ep[6], em[6];
    for (int i = 0; i < 6; ++i) ep[i] = em[i] = c.e[i];
    ep[j] += delta;
    em[j] -= delta;
    HSState sp, sm;
    double Cp[6][6], Cm[6][6];
    int mp = -2, mm = -2;
    g05_ret(p, c.st, ep, sp, Cp, mp);
    g05_ret(p, c.st, em, sm, Cm, mm);
    if (mp != mode || mm != mode) return -1.0;
    for (int i = 0; i < 6; ++i) C_fd[i][j] = (sp.sig[i] - sm.sig[i]) / (2.0 * delta);
  }
  const double (*C)[6] = detached ? C_off : C_on;
  double d[6][6];
  for (int i = 0; i < 6; ++i)
    for (int j = 0; j < 6; ++j) d[i][j] = C[i][j] - C_fd[i][j];
  if (detached && floor_gap) {
    TFTrial t;
    tf_trial(p, c.st, c.e, t);
    double g[6][6], ce[6][6];
    for (int i = 0; i < 6; ++i)
      for (int j = 0; j < 6; ++j) {
        ce[i][j] = 1.0e-3 * t.C_e[i][j];
        g[i][j] = C_on[i][j] - C_off[i][j] - ce[i][j];
      }
    *floor_gap = g05_fro(g) / g05_fro(ce);
  }
  return g05_fro(d) / std::max(1.0, g05_fro(C_fd));
}

// (3') R1-4 (owner 2026-12-20, declared before its run): FD at a candidate by Richardson. Interior when the base
// return (doTangent on and off) and all 24 perturbed returns (+-h, +-h/2 per strain component, h = 1e-7) stay in
// the mode, else returns false. C_R = (4 C_fd(h/2) - C_fd(h)) / 3; *err_R and *err_h relative to max(1, ||C_fd||)
// against the consistent tangent for detached modes; *err_h2 the plain error at h/2; *floor_gap as in g05_fd.
static bool g05_fd_rich(const HSParams& p, const G05Cand& c, int mode, bool detached, double* err_R, double* err_h,
                        double* err_h2, double* floor_gap) {
  HSState s0;
  double C_on[6][6], C_off[6][6];
  int m0 = -2, m1 = -2;
  g05_ret(p, c.st, c.e, s0, C_on, m0, true);
  g05_ret(p, c.st, c.e, s0, C_off, m1, false);
  if (m0 != mode || m1 != mode) return false;
  const double h = 1.0e-7;
  double F1[6][6], F2[6][6];
  for (int k = 0; k < 2; ++k) {
    const double delta = k == 0 ? h : 0.5 * h;
    double (*F)[6] = k == 0 ? F1 : F2;
    for (int j = 0; j < 6; ++j) {
      double ep[6], em[6];
      for (int i = 0; i < 6; ++i) ep[i] = em[i] = c.e[i];
      ep[j] += delta;
      em[j] -= delta;
      HSState sp, sm;
      double Cp[6][6], Cm[6][6];
      int mp = -2, mm = -2;
      g05_ret(p, c.st, ep, sp, Cp, mp);
      g05_ret(p, c.st, em, sm, Cm, mm);
      if (mp != mode || mm != mode) return false;
      for (int i = 0; i < 6; ++i) F[i][j] = (sp.sig[i] - sm.sig[i]) / (2.0 * delta);
    }
  }
  const double (*C)[6] = detached ? C_off : C_on;
  double R[6][6], dR[6][6], d1[6][6], d2[6][6];
  for (int i = 0; i < 6; ++i)
    for (int j = 0; j < 6; ++j) {
      R[i][j] = (4.0 * F2[i][j] - F1[i][j]) / 3.0;
      dR[i][j] = C[i][j] - R[i][j];
      d1[i][j] = C[i][j] - F1[i][j];
      d2[i][j] = C[i][j] - F2[i][j];
    }
  *err_R = g05_fro(dR) / std::max(1.0, g05_fro(R));
  *err_h = g05_fro(d1) / std::max(1.0, g05_fro(F1));
  *err_h2 = g05_fro(d2) / std::max(1.0, g05_fro(F2));
  *floor_gap = 0.0;
  if (detached) {
    TFTrial t;
    tf_trial(p, c.st, c.e, t);
    double g[6][6], ce[6][6];
    for (int i = 0; i < 6; ++i)
      for (int j = 0; j < 6; ++j) {
        ce[i][j] = 1.0e-3 * t.C_e[i][j];
        g[i][j] = C_on[i][j] - C_off[i][j] - ce[i][j];
      }
    *floor_gap = g05_fro(g) / g05_fro(ce);
  }
  return true;
}

// (2)/(3) TC, TF and TFC by direct calls: a trial back-computed from a point (p_c, q_c) on Rankine x the hardening
// cap (the prototype's construction, impl/tfc_search.py): q_c = qfrac q_F (qfrac 1: on the failure line too),
// p_c = s3c + k3 q_c, the cap through it from p_p_n = frac (target) - a, multipliers (lambda_t, d gamma, d eps_v^pc)
// and the flow vectors at Ge = 0.6 Gur_ref, Ke = kappa Ge. Returns the mode; *worst gets max |sens - fd| /
// max(1, |fd|) over the columns the mode defines (TC: p_tr, q_tr, x, Ge; TF / TFC: x), central FD of the direct call
// (h = 1e-6 max(1, |v|) for p_tr, q_tr, Ge with Ke = kappa Ge; 1e-5 for x), -1 when a perturbed call changes mode.
static int g05_direct(const HSParams& p, double x, double qfrac, double frac, double lam, double dg, double gam_n,
                      double* worst) {
  const double s3c = -p.sigma_t;
  const double kap = p.Kur_ref / p.Gur_ref;
  const double Ge0 = 0.6 * p.Gur_ref, Ke0 = kap * Ge0;
  const double a = p.a_apex, alpha2 = p.alpha_cap * p.alpha_cap;
  auto lf = [&](double xx, double* o) {   // Theta, dTheta, k3, dk3, Ths, dThs, k1, dk1
    lode_factors_and_derivs(p, xx, o[0], o[1], o[2], o[3], o[4], o[5]);
    k1_and_deriv(p, xx, o[6], o[7]);
  };
  double L[8];
  lf(x, L);
  const double qF = p.M_c * (a + s3c) / (L[0] - p.M_c * L[2]);
  const double qc = qfrac * qF;
  const double pc = s3c + L[2] * qc;
  const double phat = pc + a;
  const double target = std::sqrt(qc * qc / alpha2 + phat * phat);
  const double pp_n = frac * target - a;
  const double dv = cap_dv_inverse<double>(p, pp_n, target);
  double cg = 0.0, d1 = 0.0, d2 = 0.0;
  gamma_factor<double>(L[6], 0.0, p.sin_psi, cg, d1, d2);
  const double p_tr0 = pc - Ke0 * lam - Ke0 * p.sin_psi * dg + Ke0 * dv;
  const double q_tr0 = qc + 3.0 * Ge0 * (L[2] * lam + dg / cg + dv * qc / (alpha2 * phat));
  auto solve = [&](double ptr, double qtr, double xx, double ge, double& po, double& qo, double sens[2][4]) {
    double M[8];
    lf(xx, M);
    double dgo = 0.0, ppo = 0.0;
    int mode = -1;
    if (!solve_rankine_corner(p, s3c, ptr, qtr, M[0], M[1], M[2], M[3], M[4], M[5], M[6], M[7], kap * ge, ge, gam_n,
                              pp_n, 0.5, po, qo, dgo, ppo, sens, &mode))
      return -1;
    return mode;
  };
  double po = 0.0, qo = 0.0, sens[2][4];
  const int mode = solve(p_tr0, q_tr0, x, Ge0, po, qo, sens);
  if (worst) {
    *worst = 0.0;
    const double v0[4] = {p_tr0, q_tr0, x, Ge0};
    for (int c = 0; c < 4; ++c) {
      if (mode != RK_TC && c != 2) continue;
      const double h = (c == 2) ? 1.0e-5 : 1.0e-6 * std::max(1.0, std::fabs(v0[c]));
      double vp[4], vm[4], s2[2][4];
      for (int i = 0; i < 4; ++i) vp[i] = vm[i] = v0[i];
      vp[c] += h;
      vm[c] -= h;
      double pp_ = 0.0, qp = 0.0, pm_ = 0.0, qm = 0.0;
      const int mp = solve(vp[0], vp[1], vp[2], vp[3], pp_, qp, s2);
      const int mm = solve(vm[0], vm[1], vm[2], vm[3], pm_, qm, s2);
      if (mp != mode || mm != mode) {
        *worst = -1.0;
        return mode;
      }
      const double fq = (qp - qm) / (2.0 * h), fp = (pp_ - pm_) / (2.0 * h);
      *worst = std::max(*worst, std::max(std::fabs(sens[1][c] - fq) / std::max(1.0, std::fabs(fq)),
                                         std::fabs(sens[0][c] - fp) / std::max(1.0, std::fabs(fp))));
    }
  }
  return mode;
}

static int check_rankine_tension() {
  std::cerr << std::setprecision(6);
  std::vector<HSParams> sets;
  sets.push_back(g05_params(20.0, 0.0, LODE_MC, 0.0, TENSION_RANKINE));
  sets.push_back(g05_params(20.0, 0.0, LODE_MN, 0.0, TENSION_RANKINE));
  sets.push_back(g05_params(5.0, 0.0, LODE_MC, 10.0, TENSION_RANKINE));
  sets.push_back(g05_params(20.0, 3.0, LODE_MC, 5.0, TENSION_RANKINE));
  sets.push_back(g05_params(2.0, 0.0, LODE_MN, 15.0, TENSION_RANKINE));
  {
    HSParams q = g05_params(20.0, 0.0, LODE_MC, -3.0, TENSION_RANKINE);
    q.contractancy = CONTRACTANCY_PSI;
    sets.push_back(q);
    HSParams t = g11_till(LODE_MC, 6.0, CONTRACTANCY_LD);
    t.tension_mode = TENSION_RANKINE;
    sets.push_back(t);
  }
  const char* set_names[] = {"c20_mc", "c20_mn", "c5_mc_psi10", "c20_st3_psi5", "c2_mn_psi15", "contract_psi-3",
                             "contract_ld_till"};
  const int n_sets = static_cast<int>(sets.size());
  for (HSParams& p : sets) {
    if (!p.finalize()) {
      std::fprintf(stderr, "FAIL [g05]: finalize refused a set\n");
      return 30;
    }
    if (p.contractancy != CONTRACTANCY_OFF && !p.contractancy_admissible()) {
      std::fprintf(stderr, "FAIL [g05]: contractancy_admissible refused a contractant set\n");
      return 30;
    }
    if (!rankine_active(p)) {
      std::fprintf(stderr, "FAIL [g05]: the plane is not active on a sweep set\n");
      return 30;
    }
  }
  // ---- (1) admissibility sweep, (6) skip invariant, candidates for (3) ------------------------------------------
  G05Rng rng(20261211ULL);
  long n_ret = 0, n_ref = 0, n_viol = 0, n_sub = 0, n_sub_ref = 0, n_sub_viol = 0, n_skip = 0, n_sub_rk_only = 0;
  long modes[7] = {0, 0, 0, 0, 0, 0, 0}, n_cone = 0;
  double worst_exact = 0.0;   // max (s3c - exact sigma_3) / q over the returns (reported, ALLOW = 8.5e-5)
  std::vector<std::vector<G05Cand>> cand(7);
  std::vector<std::pair<int, HSState>> states;   // for (5)
  for (int si = 0; si < n_sets; ++si) {
    const HSParams& p = sets[si];
    long set_ret = 0, set_ref = 0;
    for (int k = 0; k < 150; ++k) {
      HSState st;
      g05_random_state(p, rng, st);
      if (si < 2) states.push_back(std::make_pair(si, st));
      for (int j = 0; j < 40; ++j) {
        double d[6], nd = 0.0;
        for (int i = 0; i < 6; ++i) {
          d[i] = rng.n() * (i >= 3 ? 0.5 : 1.0);
          nd += d[i] * d[i];
        }
        const double mag = std::pow(10.0, -5.0 + 2.7 * rng.u()) / std::sqrt(nd);
        double e[6];
        for (int i = 0; i < 6; ++i) e[i] = st.eps[i] + mag * d[i];
        HSState out, out0;
        double C[6][6], C0[6][6];
        int mode = -2;
        const ActiveRegime r = g05_ret(p, st, e, out, C, mode);
        ++n_ret; ++set_ret;
        const ActiveRegime r0 = return_map_3d_comp(p, st, e, out0, C0, false);
        if (r0 != r || (r != REGIME_REFUSED && !g14_same_state(out, out0))) ++n_skip;
        if (r == REGIME_REFUSED) {
          ++n_ref; ++set_ref;
          continue;
        }
        if (!g05_plane_ok(p, out.sig)) ++n_viol;
        if (mode >= 0) {
          ++modes[mode];
          if (cand[mode].size() < 40) {
            G05Cand c;
            c.set = si; c.st = st; std::memcpy(c.e, e, sizeof c.e);
            cand[mode].push_back(c);
          }
        } else if (mode == -1) {
          ++n_cone;
        }
        {
          double T[3][3] = {{out.sig[0], out.sig[3], out.sig[5]}, {out.sig[3], out.sig[1], out.sig[4]},
                            {out.sig[5], out.sig[4], out.sig[2]}};
          double l[3], V[3][3];
          sym_eigen_3x3(T, l, V);
          const double q = g05_q(p, out.sig);
          if (q > 1.0e-9) worst_exact = std::max(worst_exact, (-p.sigma_t - l[0]) / q);
        }
        if (j % 10 == 9) {   // the -substep driver
          HSParams ps = p;
          ps.substep_exp = 6;
          HSState os;
          double Cs[6][6];
          HSSubstepInfo info;
          const ActiveRegime rs = return_map_3d_comp_substep(ps, st, e, os, Cs, &info);
          ++n_sub;
          if (rs == REGIME_REFUSED) {
            ++n_sub_ref;
            HSParams pm = ps;
            pm.tension_mode = TENSION_MEAN;
            HSState om;
            if (return_map_3d_comp_substep(pm, st, e, om, Cs) != REGIME_REFUSED) ++n_sub_rk_only;
          } else if (!g05_plane_ok(ps, os.sig)) {
            ++n_sub_viol;
          }
        }
        if (rng.u() < 0.5) st = out;
      }
    }
    std::cerr << "G05 sweep " << set_names[si] << " " << set_ret << " " << set_ref << "\n";
  }
  std::cerr << "G05 sweep_total " << n_ret << " " << n_ref << " " << n_viol << " " << n_skip << " " << n_sub << " "
            << n_sub_ref << " " << n_sub_viol << " " << worst_exact << " " << n_sub_rk_only << "\n";
  // ---- (4) continuity rays ------------------------------------------------------------------------------------------
  const int ray_sets[5] = {0, 1, 2, 5, 6};
  const double starts[2][6] = {{40.0, 20.0, 20.0, 0.0, 0.0, 0.0}, {20.0, 20.0, 20.0, 0.0, 0.0, 0.0}};
  const double dirs[4][6] = {{-1.0, 0.2, 0.0, 0.0, 0.0, 0.0}, {-1.0, 1.0, 0.0, 0.3, 0.0, 0.0},
                             {-1.0, -0.3, 0.0, 0.0, 0.0, 0.0}, {-1.0, 0.6, 0.6, 0.2, 0.1, 0.0}};
  double worst_ray = 0.0;
  int n_ray = 0, n_ray_ref = 0;
  for (int rs : ray_sets) {
    const HSParams& p = sets[rs];
    for (const auto& s0 : starts) {
      HSState st;
      initialize_state_from_stress(p, s0, st);
      for (const auto& E : dirs) {
        double nE = 0.0;
        for (int i = 0; i < 6; ++i) nE += E[i] * E[i];
        nE = std::sqrt(nE);
        double prev[6];
        bool have = false;
        for (int k = 1; k <= 1500; ++k) {
          const double t = 3.0e-3 * k / 1500.0;
          double e[6];
          for (int i = 0; i < 6; ++i) e[i] = t * E[i];
          HSState out;
          double C[6][6];
          int mode = -2;
          if (g05_ret(p, st, e, out, C, mode) == REGIME_REFUSED) {
            ++n_ray_ref;
            have = false;
            continue;
          }
          if (mode >= 0) {
            ++modes[mode];
            if (cand[mode].size() < 40) {
              G05Cand c;
              c.set = rs; c.st = st; std::memcpy(c.e, e, sizeof c.e);
              cand[mode].push_back(c);
            }
          }
          if (have) {
            TFTrial tt;
            tf_trial(p, st, e, tt);
            double ds = 0.0;
            for (int i = 0; i < 6; ++i) ds += (out.sig[i] - prev[i]) * (out.sig[i] - prev[i]);
            const double bound = 5.0 * g05_fro(tt.C_e) * (3.0e-3 / 1500.0) * nE;
            worst_ray = std::max(worst_ray, std::sqrt(ds) / bound);
          }
          std::memcpy(prev, out.sig, sizeof prev);
          have = true;
        }
        ++n_ray;
      }
    }
  }
  std::cerr << "G05 rays " << n_ray << " " << n_ray_ref << " " << worst_ray << "\n";
  // ---- (2) TC and TFC (and TF) by direct calls ---------------------------------------------------------------------
  int n_tfc = 0, n_tc = 0, n_tf_direct = 0, n_fd_direct = 0, n_fd_tfc = 0;
  double worst_col = 0.0;
  for (double x : {-0.5, 0.0, 0.5}) {
    for (double frac : {0.3, 0.6}) {   // TFC: on the failure line (qfrac 1), committed shear hardening 0
      for (double lam : {1.0e-6, 1.0e-4}) {
        for (double dg : {0.0, 1.0e-4}) {   // dg 0: on the TFC / TF boundary (no FD); 1e-4: interior
          double w = 0.0;
          const int m = g05_direct(sets[0], x, 1.0, frac, lam, dg, 0.0, &w);
          if (m == RK_TFC) ++n_tfc;
          if (m == RK_TF) ++n_tf_direct;
          if ((m == RK_TFC || m == RK_TF) && w >= 0.0) {
            worst_col = std::max(worst_col, w);
            ++n_fd_direct;
            if (m == RK_TFC) ++n_fd_tfc;
          }
        }
      }
    }
    for (double frac : {0.6, 0.9}) {   // TC: q_c = 0.5 q_F, the shear surface hardened out of reach
      double w = 0.0;
      const int m = g05_direct(sets[0], x, 0.5, frac, 1.0e-4, 0.0, 10.0, &w);
      if (m == RK_TC) {
        ++n_tc;
        if (w >= 0.0) { worst_col = std::max(worst_col, w); ++n_fd_direct; }
      }
    }
  }
  modes[RK_TFC] += n_tfc;
  modes[RK_TC] += n_tc;
  std::cerr << "G05 modes " << modes[0] << " " << modes[1] << " " << modes[2] << " " << modes[3] << " " << modes[4]
            << " " << modes[5] << " " << modes[6] << " " << n_cone << "\n";
  std::cerr << "G05 direct " << n_tfc << " " << n_tc << " " << n_tf_direct << " " << n_fd_direct << " " << n_fd_tfc
            << " " << worst_col << "\n";
  // ---- (3) FD tangent per mode ------------------------------------------------------------------------------------
  double worst_fd = 0.0, worst_floor = 0.0;
  int fd_done[7] = {0, 0, 0, 0, 0, 0, 0};
  for (int m = 0; m < 7; ++m) {
    const bool det = (m == RK_APEX || m == RK_TF || m == RK_TFC);
    for (const G05Cand& c : cand[m]) {
      double fg = 0.0;
      const double err = g05_fd(sets[c.set], c, m, det, &fg);
      if (err < 0.0) continue;
      fd_done[m] = 1;
      worst_fd = std::max(worst_fd, err);
      if (det) worst_floor = std::max(worst_floor, fg);
      std::cerr << "G05 fd " << m << " " << set_names[c.set] << " " << err << " " << fg << "\n";
      break;
    }
  }
  // ---- (3') R1-4: Richardson FD at every interior candidate of every mode (declared before its run) -------------
  double worst_R = 0.0, worst_floor_R = 0.0;
  int n_int_R[7] = {0, 0, 0, 0, 0, 0, 0}, n_int_total = 0;
  for (int m = 0; m < 7; ++m) {
    const bool det = (m == RK_APEX || m == RK_TF || m == RK_TFC);
    double max_h = 0.0, max_R = 0.0, ratio = 0.0;
    for (const G05Cand& c : cand[m]) {
      double eR = 0.0, eh = 0.0, eh2 = 0.0, fg = 0.0;
      if (!g05_fd_rich(sets[c.set], c, m, det, &eR, &eh, &eh2, &fg)) continue;
      ++n_int_R[m]; ++n_int_total;
      max_R = std::max(max_R, eR);
      if (eh > max_h) {
        max_h = eh;
        ratio = eh >= 1.0e-12 ? eh / std::max(eh2, 1.0e-300) : 0.0;
      }
      if (det) worst_floor_R = std::max(worst_floor_R, fg);
    }
    worst_R = std::max(worst_R, max_R);
    std::cerr << "G05 fdR " << m << " " << cand[m].size() << " " << n_int_R[m] << " " << max_h << " " << max_R << " "
              << ratio << "\n";
  }
  std::cerr << "G05 fdR_worst " << worst_R << " " << worst_floor_R << " " << n_int_total << "\n";
  // ---- (5) identity -------------------------------------------------------------------------------------------------
  long n_id = 0, n_id_bad = 0;
  {
    G05Rng r2(77ULL);
    for (int v = 0; v < 4; ++v) {
      HSParams pm = g05_params(v < 2 ? 0.0 : 20.0, v < 2 ? 0.0 : 40.0, v % 2 ? LODE_MN : LODE_MC, 5.0, TENSION_MEAN);
      HSParams pr = pm;
      pr.tension_mode = TENSION_RANKINE;
      if (!pm.finalize() || !pr.finalize() || rankine_active(pr)) return 30;
      for (const auto& ps : states) {
        HSState st;
        initialize_state_from_stress(pm, ps.second.sig, st);
        for (int j = 0; j < 4; ++j) {
          double e[6];
          for (int i = 0; i < 6; ++i) e[i] = st.eps[i] + 2.0e-3 * r2.n();
          HSState a, b;
          double Ca[6][6], Cb[6][6];
          const ActiveRegime ra = return_map_3d_comp(pm, st, e, a, Ca);
          const ActiveRegime rb = return_map_3d_comp(pr, st, e, b, Cb);
          ++n_id;
          if (ra != rb || !g14_same_state(a, b) || std::memcmp(Ca, Cb, sizeof Ca) != 0) ++n_id_bad;
        }
      }
    }
  }
  std::cerr << "G05 identity " << n_id << " " << n_id_bad << "\n";
  // ---- (7) WP-310 review round 1: the -substep projection of a committed stress below the plane ----------------------
  // The sweep's states are all on or above the plane, so return_map_3d_comp_substep_run's rk_below branch was never
  // taken. Here a committed stress below the plane with p far above p_cut (only the Rankine test sends it to the
  // zero-step projection): sets c20_mc, c20_mn, c20_st3_psi5 x 3 principal triples (s3c + (35, 15, -5), (25, 5, -2),
  // (15, 15, -8), under a fixed rotation) x {the zero increment, 4 fixed increments of norm ~1e-4}, substep_exp 6.
  // Gates (declared before the run): the start is below the plane; every call reports info.projected == 1; the zero
  // increment is accepted, on or above the plane and equal (==, stress, gamma_p, p_p) to the zero step of the default
  // map (the projection followed by nil substeps); every accepted increment is on or above the plane. Refused
  // non-zero increments are counted and reported (the driver's min-substep refusal), not gated.
  long n_sp = 0, n_sp_bad = 0, n_sp_ref = 0;
  {
    const int sp_sets[3] = {0, 1, 3};
    const double tri[3][3] = {{35.0, 15.0, -5.0}, {25.0, 5.0, -2.0}, {15.0, 15.0, -8.0}};
    const double incs[4][6] = {{1.0e-4, -2.0e-5, 3.0e-5, 2.0e-5, 0.0, 1.0e-5},
                               {-1.0e-4, 5.0e-5, 0.0, 0.0, 3.0e-5, 0.0},
                               {5.0e-5, 5.0e-5, 5.0e-5, 0.0, 0.0, 0.0},
                               {-2.0e-4, 1.0e-4, 1.0e-4, 5.0e-5, -5.0e-5, 0.0}};
    double qw = 0.9, qx = 0.3, qy = -0.2, qz = 0.1;
    const double nq = std::sqrt(qw * qw + qx * qx + qy * qy + qz * qz);
    qw /= nq; qx /= nq; qy /= nq; qz /= nq;
    const double Q[3][3] = {{1 - 2 * (qy * qy + qz * qz), 2 * (qx * qy - qz * qw), 2 * (qx * qz + qy * qw)},
                            {2 * (qx * qy + qz * qw), 1 - 2 * (qx * qx + qz * qz), 2 * (qy * qz - qx * qw)},
                            {2 * (qx * qz - qy * qw), 2 * (qy * qz + qx * qw), 1 - 2 * (qx * qx + qy * qy)}};
    for (int si : sp_sets) {
      HSParams ps = sets[si];
      ps.substep_exp = 6;
      const double s3c = -ps.sigma_t;
      for (const auto& tr : tri) {
        const double s[3] = {s3c + tr[0], s3c + tr[1], s3c + tr[2]};
        double T[3][3];
        for (int i = 0; i < 3; ++i)
          for (int j = 0; j < 3; ++j) {
            T[i][j] = 0.0;
            for (int k = 0; k < 3; ++k) T[i][j] += Q[i][k] * s[k] * Q[j][k];
          }
        const double sig[6] = {T[0][0], T[1][1], T[2][2], T[0][1], T[1][2], T[0][2]};
        HSState st;
        initialize_state_from_stress(ps, sig, st);
        const bool below = rankine_sigma3(ps, st.sig) < s3c - rankine_tol(s3c, 0.0);
        const double pn = (st.sig[0] + st.sig[1] + st.sig[2]) / 3.0;
        bool row_ok = below && pn > tension_p_cut(ps);
        // the zero increment
        {
          HSSubstepInfo info;
          HSState os, oz;
          double Cs[6][6], Cz[6][6];
          const ActiveRegime rs = return_map_3d_comp_substep(ps, st, st.eps, os, Cs, &info);
          const ActiveRegime rz = return_map_3d_comp(ps, st, st.eps, oz, Cz);
          ++n_sp;
          bool same = rs != REGIME_REFUSED && rz != REGIME_REFUSED && os.gamma_p == oz.gamma_p && os.p_p == oz.p_p;
          for (int i = 0; i < 6; ++i) same = same && os.sig[i] == oz.sig[i];
          const bool ok0 = info.projected == 1 && same && g05_plane_ok(ps, os.sig);
          if (!ok0) row_ok = false;
          std::cerr << "G05 subproj " << set_names[si] << " zero " << (below ? 1 : 0) << " " << info.projected << " "
                    << (rs == REGIME_REFUSED ? 1 : 0) << " " << (same ? 1 : 0) << " "
                    << (rs != REGIME_REFUSED && g05_plane_ok(ps, os.sig) ? 1 : 0) << "\n";
        }
        for (const auto& d : incs) {
          double e[6];
          for (int i = 0; i < 6; ++i) e[i] = st.eps[i] + d[i];
          HSSubstepInfo info;
          HSState os;
          double Cs[6][6];
          const ActiveRegime rs = return_map_3d_comp_substep(ps, st, e, os, Cs, &info);
          ++n_sp;
          if (rs == REGIME_REFUSED) ++n_sp_ref;
          if (info.projected != 1 || (rs != REGIME_REFUSED && !g05_plane_ok(ps, os.sig))) row_ok = false;
        }
        if (!row_ok) ++n_sp_bad;
      }
    }
  }
  std::cerr << "G05 subproj_total " << n_sp << " " << n_sp_bad << " " << n_sp_ref << "\n";
  // ---- (8) WP-310 review round 1: T0's multiplier test (lambda_R >= -tol) ---------------------------------------------
  // return_map_3d_comp calls the corner with a trial above the plane only after a cone return crossed it, which no
  // sweep set produces, so the test was never decisive. Direct calls (sets c20_mc, c20_mn; x = -0.5, 0, 0.5; Ge =
  // 0.6 Gur_ref, Ke = kappa Ge): a trial (p_tr, q_tr) = (30, 20) above the plane (lambda_R < 0) whose T0 point passes
  // every other T0 test (the shear surface at committed gamma_p 1, q_R <= q_F, inside the committed cap at p_p 500;
  // asserted). Gate (declared before the run): solve_rankine_corner never returns T0 there.
  int n_t0g = 0, n_t0g_bad = 0;
  for (int si : {0, 1}) {
    const HSParams& p = sets[si];
    const double s3c = -p.sigma_t, kap = p.Kur_ref / p.Gur_ref;
    const double Ge = 0.6 * p.Gur_ref, Ke = kap * Ge, gpn = 1.0, ppn = 500.0;
    for (double x : {-0.5, 0.0, 0.5}) {
      double Th, dTh, k3, dk3, Ths, dThs, k1, dk1;
      lode_factors_and_derivs(p, x, Th, dTh, k3, dk3, Ths, dThs);
      k1_and_deriv(p, x, k1, dk1);
      const double ptr = 30.0, qtr = 20.0;
      const double lamR = (s3c - (ptr - k3 * qtr)) / (Ke + 3.0 * Ge * k3 * k3);
      const double qR = qtr - 3.0 * Ge * k3 * lamR, pR = s3c + k3 * qR;
      const double qF = p.M_c * (p.a_apex + s3c) / (Th - p.M_c * k3);
      double Phi = 0.0, d1 = 0.0, d2 = 0.0;
      phi_shear(p, pR, qR, Phi, d1, d2, k3, Ths);
      const double ph = std::max(p.p_min, pR + p.a_apex), pph = ppn + p.a_apex;
      const bool t0_rest = Phi - gpn <= 0.0 && qR <= qF && qR * qR / (p.alpha_cap * p.alpha_cap) + ph * ph <= pph * pph;
      double po = 0.0, qo = 0.0, dgo = 0.0, ppo = 0.0, sens[2][4];
      int mode = -1;
      const bool ok_s = solve_rankine_corner(p, s3c, ptr, qtr, Th, dTh, k3, dk3, Ths, dThs, k1, dk1, Ke, Ge, gpn, ppn,
                                             0.5, po, qo, dgo, ppo, sens, &mode);
      ++n_t0g;
      const bool good = lamR < 0.0 && t0_rest && !(ok_s && mode == RK_T0);
      if (!good) ++n_t0g_bad;
      std::cerr << "G05 t0guard " << set_names[si] << " " << x << " " << lamR << " " << (t0_rest ? 1 : 0) << " "
                << (ok_s ? mode : -1) << "\n";
    }
  }
  std::cerr << "G05 fd_worst " << worst_fd << " " << worst_floor << " " << fd_done[0] << fd_done[1] << fd_done[2]
            << fd_done[3] << fd_done[4] << fd_done[5] << fd_done[6] << "\n";
  bool ok = true;
  if (n_ref != 0 || n_viol != 0 || n_sub_rk_only != 0 || n_sub_viol != 0) {
    std::fprintf(stderr, "FAIL [g05 sweep]: %ld refused, %ld below the plane, substep %ld refused (%ld Rankine-only) "
                 "%ld below\n", n_ref, n_viol, n_sub_ref, n_sub_rk_only, n_sub_viol);
    ok = false;
  }
  if (n_skip != 0) {
    std::fprintf(stderr, "FAIL [g05 skip]: %ld returns differ with doTangent false\n", n_skip);
    ok = false;
  }
  for (int m = 0; m < 7; ++m)
    if (modes[m] < 1) {
      std::fprintf(stderr, "FAIL [g05 coverage]: mode %d never reached\n", m);
      ok = false;
    }
  if (n_tc < 1 || n_tfc < 1 || n_fd_tfc < 1 || n_fd_direct - n_fd_tfc < 1) {
    std::fprintf(stderr, "FAIL [g05 direct]: TC %d, TFC %d constructed, %d FD-checked (%d TFC)\n", n_tc, n_tfc,
                 n_fd_direct, n_fd_tfc);
    ok = false;
  }
  for (int m = 0; m < 6; ++m)
    if (modes[m] >= 1 && m != RK_TC && m != RK_TFC && !fd_done[m]) {
      std::fprintf(stderr, "FAIL [g05 fd]: no interior point of mode %d\n", m);
      ok = false;
    }
  if (!(worst_fd <= 1.0e-7) || !(worst_floor <= 1.0e-12) || !(worst_col <= 1.0e-7)) {
    std::fprintf(stderr, "FAIL [g05 fd]: worst %.3e, floor %.3e, x column %.3e\n", worst_fd, worst_floor, worst_col);
    ok = false;
  }
  if (!(worst_R <= 1.0e-7) || !(worst_floor_R <= 1.0e-12) || n_int_R[RK_APEX] < 1 || n_int_R[RK_T0] < 1 ||
      n_int_R[RK_TS] < 1 || n_int_R[RK_TF] < 1 || n_int_R[RK_TSC] < 1) {
    std::fprintf(stderr, "FAIL [g05 fdR]: worst Richardson %.3e, floor %.3e, interior apex %d T0 %d TS %d TF %d TSC %d\n",
                 worst_R, worst_floor_R, n_int_R[RK_APEX], n_int_R[RK_T0], n_int_R[RK_TS], n_int_R[RK_TF],
                 n_int_R[RK_TSC]);
    ok = false;
  }
  if (!(worst_ray <= 1.0) || n_ray_ref != 0) {
    std::fprintf(stderr, "FAIL [g05 rays]: worst ||dsig|| / bound %.3e, %d refused\n", worst_ray, n_ray_ref);
    ok = false;
  }
  if (n_id_bad != 0) {
    std::fprintf(stderr, "FAIL [g05 identity]: %ld of %ld returns differ\n", n_id_bad, n_id);
    ok = false;
  }
  if (n_sp != 45 || n_sp_bad != 0) {   // WP-310 review round 1, (7)
    std::fprintf(stderr, "FAIL [g05 subproj]: %ld of 9 starts fail (%ld calls)\n", n_sp_bad, n_sp);
    ok = false;
  }
  if (n_t0g != 6 || n_t0g_bad != 0) {   // WP-310 review round 1, (8)
    std::fprintf(stderr, "FAIL [g05 t0guard]: %d of %d direct calls\n", n_t0g_bad, n_t0g);
    ok = false;
  }
  if (!ok) return 30;
  std::fprintf(stderr, "G05 OK\n");
  return 0;
}

// WP-1264 (#1264): a failure return (regime 2) is accepted only inside the shear surface. Before it, dense dilatant
// soil whose shear root violates the cap got a stress outside the shear surface instead of the shear+cap corner.
// Exit 64; stderr only (the WP-268 bit-identity lane compares stdout). Bars fixed before the first run.
//   (a) four frozen steps B, D, G, H (g64 below): regime 4; p, q, p_p to 1e-8 and dgamma_p to 1e-6 relative of values
//       from a separate model in 40-digit arithmetic (PLAXIS Material Models 2026.1, Eqs 6-6 to 6-18, with the fork's
//       ramp of sin psi_m; only alpha_cap and beta_cap are the kernel's). Before WP-1264: regime 2, q 13 to 16 % high.
//   (b) the same steps, HS and HSsmall: Phi_s(p, q) - gamma_p <= 1.1e-9.
//   (c) the same steps, HS / HSsmall, mc / mn, corner_sens FD / DUAL: C_alg against a central difference (h 2e-9),
//       max |C - D| / max |D| < 1e-5 (a guard: the tangent of the wrong return passes too).
//   (d) 16 paths with rotating axes (eps_yy and gamma_xy given, sigma_xx and sigma_zz held), 300 steps to 4 %: every
//       path completes; up to 8 returns per path where the old rule took the outside point (g64_rejected): at least 60,
//       40 of them plain HS; regime not 2, (b) and (c) hold (at least half are inside one regime for the difference).
//   (e) the switch Phi_s = gamma_p: states built on it from gamma_p > 0 and from gamma_p = 0, OCR 1 and 5, moved by 0,
//       +-1e-12, +-1e-9, +-1e-8: never refused, and never a point outside the shear surface.
//   (f) psi = 0 walks: the new test never rejects (that is why psi = 0 results do not move), with at least 1000 failure
//       returns; phi = 0 walks: no cap and no corner return, never refused.
//   (g) the last resort: steps without an admissible return keep the failure return bit for bit (owner decision
//       2026-12-23): two beside the floored apex, one from 50 kPa down to the cut (p 7.68 kPa; in 1000 steps 0.1).
//   (h) eight steps (g64_stalled) where the root search of regime 1 stalled above its 1e-13 test on the kink of
//       sin psi_m and the solver gave up on a bracketed root: regime 1; p and q to 1e-8, dgamma_p to 1e-6 relative of
//       the model of (a). Before, the caller fell through to the failure return or the failure+cap corner, 6 to 240 %
//       off in sigma_1 (which steps stall depends on the compiler's round-off).
//   (i) the slack: the states of (e) with gamma_p > 0, their failure return moved outside the shear surface by 1e-8 to
//       1e-5 and the committed cap put halfway between it and the shear return (which then violates the cap); 200
//       states, 25 for each set and OCR. Regime never 2, never refused, and (b) holds. A slack of 1e-7 fails.
// WP1264 lines (stderr), read back by tests/test_wp1264_hs_dense_cap_return.py:
//   "froz <id> <small> <C++ numbers>" and "rej <lode> <E50> <c> <phi> <psi> <nu> <C++ numbers>", numbers = committed
//   sig(6) eps(6) gamma_p p_p void_ratio, eps_new(6), regime, sig(6) gamma_p p_p, C(36).
struct G64 { const char* id; double phi, psi, c, E50, nu; int lode; double sig[3], de[3], p, q, dg, pp; };
static const G64 g64[4] = {
    {"B", 40.0, 16.0, 5.0, 30000.0, 0.20, LODE_MC, {380.0, 100.0, 100.0}, {4.0e-4, -2.6e-4, -2.6e-4},
     194.1353876242, 282.6882911749, 8.801068814151e-4, 202.8477481163},
    {"D", 30.0, 30.0, 1.0, 30000.0, 0.45, LODE_MC, {230.0, 100.0, 100.0}, {2.0e-4, -1.4e-4, -1.4e-4},
     144.3219227431, 132.4466740629, 4.198407803741e-4, 161.2929515876},
    {"G", 45.0, 30.0, 2.0, 60000.0, 0.20, LODE_MC, {230.0, 230.0, 60.0}, {1.0e-4, 1.0e-4, -2.6e-4},
     174.3330685741, 172.0888326745, 2.551606111513e-4, 177.6606070512},
    {"H", 40.0, 30.0, 2.0, 30000.0, 0.35, LODE_MN, {230.0, 230.0, 70.0}, {2.0e-4, 2.0e-4, -4.88e-4},
     178.9856168527, 163.0115594535, 4.778768949150e-4, 181.8925625985}};

// phi, psi, c, E50, nu, Lode shape, sig(3), OCR, deps(3), p, q, dgamma_p
static const double g64_stalled[8][16] = {
    {45.0, 45.0, 2.0, 30000.0, 0.3, LODE_MC, 390.0, 110.0, 110.0, 1.5, -6.0e-5, -1.67e-3, -1.67e-3,
     138.02713332313, 213.11801412162, 4.23225957315e-3},
    {42.0, 42.0, 1.0, 45000.0, 0.45, LODE_MN, 300.0, 300.0, 160.0, 1.5, 1.77e-3, 1.77e-3, -5.85e-3,
     222.25032828849, 200.53382246349, 5.48837809438e-3},
    {35.0, 26.0, 2.0, 45000.0, 0.45, LODE_MN, 820.0, 390.0, 390.0, 2.0, 2.47e-3, -2.24e-3, -2.24e-3,
     435.04949063014, 472.79958798657, 6.59912289115e-3},
    {45.0, 45.0, 5.0, 30000.0, 0.45, LODE_MC, 120.0, 30.0, 30.0, 3.0, 1.0e-4, -9.7e-4, -9.7e-4,
     39.322487675803, 68.497304922083, 2.80025725777e-3},
    {35.0, 35.0, 1.0, 20000.0, 0.45, LODE_MC, 420.0, 210.0, 210.0, 1.5, 1.9e-3, -2.21e-3, -2.21e-3,
     153.38012013606, 163.32506819676, 7.2155197586e-3},
    {40.0, 30.0, 5.0, 20000.0, 0.45, LODE_MN, 250.0, 70.0, 70.0, 3.0, 4.61e-3, -3.47e-3, -3.47e-3,
     212.99728885291, 293.20516932593, 7.40512404736e-3},
    {42.0, 42.0, 10.0, 30000.0, 0.45, LODE_MC, 320.0, 180.0, 180.0, 2.0, 3.53e-3, -2.95e-3, -2.95e-3,
     150.78396942301, 203.05254651728, 8.33295372236e-3},
    {30.0, 23.0, 5.0, 45000.0, 0.45, LODE_MN, 530.0, 530.0, 350.0, 2.0, 1.46e-3, 1.46e-3, -3.79e-3,
     176.50593190216, 127.05956400908, 3.87898996554e-3}};

static HSParams g64_params(double phi, double psi, double c, double E50, double nu, int lode, double g07 = 0.0) {
  HSParams p;
  p.E50_ref = E50; p.Eoed_ref = E50; p.Eur_ref = 3.0 * E50; p.m = 0.5; p.c = c; p.phi_deg = phi; p.psi_deg = psi;
  p.nu_ur = nu; p.lode_shape = lode;
  if (g07 > 0.0) {   // HSsmall, G0 = 3 Gur
    p.use_small_strain = true; p.G0_ref = 9.0 * E50 / (2.0 * (1.0 + nu)); p.gamma_07 = g07;
  }
  return p;
}

// Phi_s(p, q) - gamma_p of a returned state, with the kernel's phi_shear
static double g64_outside(const HSParams& p, const HSState& s, double* p_out = nullptr, double* q_out = nullptr) {
  double pm = 0.0, q = 0.0, x = 1.0, Th = 1.0, dTh = 0.0, k3 = 0.0, dk3 = 0.0, Ts = 1.0, dTs = 0.0, dq[6], dT[6];
  invariants_and_lode_grad(p, s.sig, pm, q, x, Th, dq, dT);
  lode_factors_and_derivs(p, x, Th, dTh, k3, dk3, Ts, dTs);
  double Phi = 0.0, d1 = 0.0, d2 = 0.0;
  phi_shear(p, pm, q, Phi, d1, d2, k3, Ts);
  if (p_out) *p_out = pm;
  if (q_out) *q_out = q;
  return Phi - s.gamma_p;
}

// the regime-2 return of a trial and how far it lies outside the shear surface; false when it has none
static bool g64_failure(const HSParams& p, const HSState& st, const TFTrial& t, double& p2, double& q2, double& dg2,
                        double& out) {
  double sens[2][4], Phi = 0.0, d1 = 0.0, d2 = 0.0;
  if (!solve_regime2_failure(p, t.p_tr, t.q_tr, t.Theta, t.dTheta_dx, t.k1, t.dk1_dx, t.Ke, t.Ge, st.void_ratio,
                             p2, q2, dg2, sens)) return false;
  phi_shear(p, p2, q2, Phi, d1, d2, t.k3, t.Ths);
  out = Phi - st.gamma_p - dg2;
  return true;
}

static double g64_cap(const HSParams& p, const HSState& st, double pm, double q) {
  const double a = pm + p.a_apex, b = st.p_p + p.a_apex;
  return q * q / (p.alpha_cap * p.alpha_cap) + a * a - b * b;
}

// true where the rule before WP-1264 took a failure return outside the shear surface
static bool g64_rejected(const HSParams& p, const HSState& st, const double e[6]) {
  TFTrial t;
  tf_trial(p, st, e, t);
  double p1 = 0.0, q1 = 0.0, dg = 0.0, s1[2][4], out = 0.0;
  if (solve_regime1_shear(p, t.p_tr, t.q_tr, t.Theta, t.k3, t.dk3_dx, t.Ths, t.dThs_dx, t.k1, t.dk1_dx, t.Ke, t.Ge,
                          st.gamma_p, st.void_ratio, p1, q1, dg, s1) && g64_cap(p, st, p1, q1) <= 1.0e-8) return false;
  if (!g64_failure(p, st, t, p1, q1, dg, out)) return false;
  return g64_cap(p, st, p1, q1) <= 1.0e-8 && out > 1.0e-9;
}

// max |C - D| / max |D| against a central difference; -1 when a perturbed return changes regime
static double g64_fd(const HSParams& p, const HSState& st, const double e[6], ActiveRegime reg, const double C[6][6]) {
  double er = 0.0, mx = 0.0, X[6][6];
  for (int j = 0; j < 6; ++j) {
    double ea[6], eb[6];
    for (int i = 0; i < 6; ++i) ea[i] = eb[i] = e[i];
    ea[j] += 2.0e-9; eb[j] -= 2.0e-9;
    HSState a, b;
    if (return_map_3d_comp(p, st, ea, a, X) != reg || return_map_3d_comp(p, st, eb, b, X) != reg) return -1.0;
    for (int i = 0; i < 6; ++i) {
      const double d = (a.sig[i] - b.sig[i]) / (ea[j] - eb[j]);
      mx = std::max(mx, std::fabs(d));
      er = std::max(er, std::fabs(d - C[i][j]));
    }
  }
  return er / mx;
}

static void g64_print(const HSState& s, const double e[6], int reg, const HSState& o, const double C[6][6]) {
  for (double v : s.sig) std::fprintf(stderr, " %.17g", v);
  for (double v : s.eps) std::fprintf(stderr, " %.17g", v);
  std::fprintf(stderr, " %.17g %.17g %.17g", s.gamma_p, s.p_p, s.void_ratio);
  for (int i = 0; i < 6; ++i) std::fprintf(stderr, " %.17g", e[i]);
  std::fprintf(stderr, " %d", reg);
  for (double v : o.sig) std::fprintf(stderr, " %.17g", v);
  std::fprintf(stderr, " %.17g %.17g", o.gamma_p, o.p_p);
  for (int i = 0; i < 6; ++i) for (int j = 0; j < 6; ++j) std::fprintf(stderr, " %.17g", C[i][j]);
  std::fprintf(stderr, "\n");
}

static int check_wp1264_failure_return() {
  double C[6][6];
  // (a) (b) (c)
  for (const G64& g : g64)
    for (int k = 0; k < 8; ++k) {   // bit 0 HSsmall, bit 1 the other lode shape, bit 2 corner_sens DUAL
      HSParams p = g64_params(g.phi, g.psi, g.c, g.E50, g.nu, (k & 2) ? (LODE_MC + LODE_MN - g.lode) : g.lode,
                              (k & 1) ? 1.0e-4 : 0.0);
      p.corner_sens = (k & 4) ? 1 : 0;
      if (!p.finalize()) return 64;
      const double s0[6] = {g.sig[0], g.sig[1], g.sig[2], 0.0, 0.0, 0.0}, e[6] = {g.de[0], g.de[1], g.de[2], 0., 0., 0.};
      HSState st, o;
      initialize_state_from_stress(p, s0, st, 1.0);
      const ActiveRegime reg = return_map_3d_comp(p, st, e, o, C);
      double pm = 0.0, q = 0.0;
      const double out = g64_outside(p, o, &pm, &q);
      const double fd = reg >= 0 ? g64_fd(p, st, e, reg, C) : -1.0;
      bool ok = reg == REGIME_SHEAR_CAP && out <= 1.1e-9 && fd >= 0.0 && fd < 1.0e-5;
      if (k == 0) {
        const double ep = std::fabs(pm / g.p - 1.0), eq = std::fabs(q / g.q - 1.0), epp = std::fabs(o.p_p / g.pp - 1.0);
        const double eg = std::fabs((o.gamma_p - st.gamma_p) / g.dg - 1.0);
        std::fprintf(stderr, "WP1264 value %s regime %d rel p %.1e q %.1e p_p %.1e dgamma %.1e\n", g.id, reg, ep, eq,
                     epp, eg);
        ok = ok && ep < 1.0e-8 && eq < 1.0e-8 && epp < 1.0e-8 && eg < 1.0e-6;
      }
      if (k < 2) {
        std::fprintf(stderr, "WP1264 froz %s %d", g.id, k & 1);
        g64_print(st, e, reg, o, C);
      }
      if (!ok) {
        std::fprintf(stderr, "FAIL [wp1264 state %s, leg %d]: regime %d, Phi_s - gamma_p %.2e, FD %.1e\n", g.id, k, reg,
                     out, fd);
        return 64;
      }
    }
  // (d)
  const double set[4][4] = {{42.0, 12.0, 1.0, 45000.0}, {40.0, 16.0, 5.0, 30000.0}, {45.0, 30.0, 2.0, 60000.0},
                            {35.0, 26.25, 3.0, 30000.0}};
  int n_rej = 0, n_hs = 0, n_fd = 0;
  double worst_fd = 0.0;
  for (int d = 0; d < 16; ++d) {
    const double* v = set[d % 4];
    const int lode = (d / 4) % 2 ? LODE_MN : LODE_MC;
    HSParams p = g64_params(v[0], v[1], v[2], v[3], 0.2, lode, d >= 8 ? 1.5e-4 : 0.0);
    if (!p.finalize()) return 64;
    HSParams pd = p;
    pd.corner_sens = 1;
    const double s0[6] = {100.0, 110.0, 100.0, 0.0, 0.0, 0.0}, shear = (d % 2) ? 0.4 : -0.25;
    HSState st, o;
    initialize_state_from_stress(p, s0, st, 1.0);
    double e[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0}, inc[2] = {0.0, 0.0};
    int n = 0, k = 1;
    for (; k <= 300; ++k) {
      const double e0[2] = {e[0], e[2]};
      e[0] += inc[0]; e[2] += inc[1];   // the last lateral increments as the first guess
      e[1] = 0.04 * k / 300.0;
      e[3] = 0.04 * shear * std::sin(2.5 * k / 300.0);
      ActiveRegime reg = REGIME_REFUSED;
      bool conv = false;
      for (int it = 0; it < 40 && !conv; ++it) {
        reg = return_map_3d_comp(p, st, e, o, C);
        if (reg == REGIME_REFUSED) break;
        const double r0 = o.sig[0] - s0[0], r2 = o.sig[2] - s0[2];
        if (std::max(std::fabs(r0), std::fabs(r2)) < 1.0e-5) { conv = true; break; }
        const double det = C[0][0] * C[2][2] - C[0][2] * C[2][0];
        e[0] -= (C[2][2] * r0 - C[0][2] * r2) / det;
        e[2] -= (C[0][0] * r2 - C[2][0] * r0) / det;
      }
      if (!conv) break;
      if (n < 8 && g64_rejected(p, st, e)) {
        ++n; ++n_rej;
        n_hs += d < 8;
        const double out = g64_outside(p, o);
        bool ok = reg != REGIME_FAILURE && out <= 1.1e-9;
        for (const HSParams* q : {&p, &pd}) {
          HSState od;
          double Cd[6][6];
          const double fd = return_map_3d_comp(*q, st, e, od, Cd) == reg ? g64_fd(*q, st, e, reg, Cd) : 1.0;
          if (fd < 0.0) continue;
          ++n_fd;
          worst_fd = std::max(worst_fd, fd);
          ok = ok && fd < 1.0e-5;
        }
        if (d < 8) {
          std::fprintf(stderr, "WP1264 rej %d %.17g %.17g %.17g %.17g %.17g", lode, v[3], v[2], v[0], v[1], 0.2);
          g64_print(st, e, reg, o, C);
        }
        if (!ok) {
          std::fprintf(stderr, "FAIL [wp1264 path %d, step %d]: regime %d, Phi_s - gamma_p %.2e, FD %.1e\n", d, k, reg,
                       out, worst_fd);
          return 64;
        }
      }
      inc[0] = e[0] - e0[0]; inc[1] = e[2] - e0[1];
      st = o;
    }
    if (k <= 300) {
      std::fprintf(stderr, "FAIL [wp1264 path %d]: stops at step %d\n", d, k);
      return 64;
    }
  }
  std::fprintf(stderr, "WP1264 paths rejected %d hs %d fd %d worst_fd %.1e\n", n_rej, n_hs, n_fd, worst_fd);
  if (n_rej < 60 || n_hs < 40 || n_fd < n_rej) return 64;   // two differences per state: half of 2 n_rej
  // (e)
  G05Rng r(1264);
  const double off[7] = {0.0, 1.0e-12, -1.0e-12, 1.0e-9, -1.0e-9, 1.0e-8, -1.0e-8};
  int built[2] = {0, 0}, n_out = 0, n_ref = 0, n_slack = 0, n_slack_bad = 0;
  for (int b = 0; b < 16; ++b) {   // 4 sets x OCR 1 / 5 x gamma_p > 0 / = 0, ten states each
    const double* v = set[b < 8 ? b % 4 : b % 2];   // gamma_p = 0: 42/12 and 40/16, stiffer (4 E50), steps < 10 %
    const double ocr = (b / 4) % 2 ? 5.0 : 1.0;
    const bool virgin = b >= 8;
    int got = 0, slack = 0;
    for (int tries = 0; tries < 4000 && (got < 10 || (!virgin && slack < 25)); ++tries) {
      HSParams p = g64_params(v[0], v[1], v[2], virgin ? 4.0 * v[3] : v[3], 0.2, tries % 2 ? LODE_MN : LODE_MC);
      if (!p.finalize()) return 64;
      HSState st;
      if (virgin) {
        const double p0 = 5.0 + 25.0 * r.u(), si[6] = {p0, p0, p0, 0.0, 0.0, 0.0};
        initialize_state_from_stress(p, si, st, ocr);
      } else {
        HSState t;
        g05_random_state(p, r, t);
        initialize_state_from_stress(p, t.sig, st, ocr);
      }
      double dir[6], tr = 0.0, nn = 0.0;
      for (double& x : dir) x = r.n();
      for (int i = 0; i < 3; ++i) tr += dir[i] / 3.0;
      for (int i = 0; i < 3; ++i) dir[i] -= tr;
      for (double x : dir) nn += x * x;
      const double vol = virgin ? -0.06 * r.u() : 0.8 * (r.u() - 0.7);
      for (int i = 0; i < 6; ++i) dir[i] = dir[i] / std::sqrt(nn) + (i < 3 ? vol : 0.0);
      // R(A) = Phi_s(p2, q2) - gamma_p - dgam2 of the failure return for the strain A dir
      auto res = [&](double A, bool& ok) {
        double e[6], p2 = 0.0, q2 = 0.0, dg = 0.0, out = 0.0;
        for (int i = 0; i < 6; ++i) e[i] = A * dir[i];
        TFTrial t;
        tf_trial(p, st, e, t);
        ok = t.p_tr > tension_p_cut(p) + 0.5 && g64_failure(p, st, t, p2, q2, dg, out);
        return out;
      };
      bool ok = false;
      double A = 2.0e-4 * std::pow(20.0, r.u()), slope = 0.0;
      const double g_n = st.gamma_p;
      if (virgin) {   // the amplitude where R = 0, by bisection
        double lo = 0.0, hi = 0.0;
        for (double a = 1.0e-4; a < 0.1; a *= 1.3) {
          const double x = res(a, ok);
          if (ok && x > 0.0) lo = a;
          if (ok && x <= 0.0 && lo > 0.0) { hi = a; break; }
        }
        if (hi == 0.0) continue;
        for (int i = 0; i < 80; ++i) {
          const double m = 0.5 * (lo + hi);
          (res(m, ok) > 0.0 ? lo : hi) = m;
        }
        A = hi;
        slope = (res(A * (1.0 + 1.0e-6), ok) - res(A * (1.0 - 1.0e-6), ok)) / (2.0e-6 * A);
        if (!ok || slope == 0.0) continue;
      } else {        // the committed gamma_p that puts the failure return on the shear surface
        const double x = res(A, ok);
        if (!ok || x < 1.0e-8) continue;   // gamma_p must stay at or above Phi_s of the committed stress
        st.gamma_p = g_n + x;
      }
      const bool more = got < 10;
      if (more) { ++got; ++built[virgin]; }
      const double g0 = st.gamma_p;
      for (double dl : off) {
        if (!more) break;
        double e[6];
        const double a = virgin ? A + dl / slope : A;
        if (!virgin) st.gamma_p = g0 - dl;
        for (int i = 0; i < 6; ++i) e[i] = a * dir[i];
        HSState o;
        const ActiveRegime reg = return_map_3d_comp(p, st, e, o, C);
        n_ref += reg == REGIME_REFUSED;
        n_out += (reg == REGIME_FAILURE || reg == REGIME_FAILURE_CAP) && g64_outside(p, o) > 1.1e-9;
      }
      if (virgin) continue;
      double e[6];                                 // (i)
      for (int i = 0; i < 6; ++i) e[i] = A * dir[i];
      st.gamma_p = g0;
      for (double dl : {1.0e-8, 1.0e-7, 1.0e-6, 1.0e-5}) {
        if (slack == 25) break;
        HSState s = st, o;
        s.gamma_p = g0 - dl;
        TFTrial t;
        tf_trial(p, s, e, t);
        double p1 = 0.0, q1 = 0.0, d1 = 0.0, s1[2][4], p2 = 0.0, q2 = 0.0, d2 = 0.0, out = 0.0, pn = 0.0, qn = 0.0;
        if (g64_outside(p, s, &pn, &qn) > 0.0 || !g64_failure(p, s, t, p2, q2, d2, out) ||
            !solve_regime1_shear(p, t.p_tr, t.q_tr, t.Theta, t.k3, t.dk3_dx, t.Ths, t.dThs_dx, t.k1, t.dk1_dx, t.Ke,
                                 t.Ge, s.gamma_p, s.void_ratio, p1, q1, d1, s1)) continue;
        const double f1 = g64_cap(p, s, p1, q1), f2 = g64_cap(p, s, p2, q2), pp = s.p_p + p.a_apex;
        s.p_p = std::sqrt(pp * pp + 0.5 * (f1 + f2)) - p.a_apex;
        if (g64_cap(p, s, pn, qn) > 0.0 || g64_cap(p, s, p1, q1) < 1.0e-7 || g64_cap(p, s, p2, q2) > -1.0e-7) continue;
        ++slack; ++n_slack;
        const ActiveRegime reg = return_map_3d_comp(p, s, e, o, C);
        n_slack_bad += reg == REGIME_REFUSED || reg == REGIME_FAILURE || g64_outside(p, o) > 1.1e-9;
      }
    }
  }
  std::fprintf(stderr, "WP1264 switch states %d virgin %d refused %d outside %d\n", built[0], built[1], n_ref, n_out);
  if (built[0] != 80 || built[1] != 80 || n_ref != 0 || n_out != 0) return 64;
  std::fprintf(stderr, "WP1264 slack states %d bad %d\n", n_slack, n_slack_bad);
  if (n_slack != 200 || n_slack_bad != 0) return 64;
  // (f)
  int nr[8] = {0, 0, 0, 0, 0, 0, 0, 0}, n_rj = 0, n_phi0 = 0, n_bad = 0;
  for (int w = 0; w < 200; ++w) {
    const bool phi0 = w >= 100;
    HSParams p = g64_params(phi0 ? 0.0 : 25.0 + 20.0 * r.u(), 0.0, phi0 ? 10.0 + 90.0 * r.u() : 20.0 * r.u(),
                            15000.0 + 30000.0 * r.u(), 0.2, w % 2 ? LODE_MN : LODE_MC, w % 3 ? 0.0 : 2.0e-4);
    if (!p.finalize()) return 64;
    const double p0 = 40.0 + 200.0 * r.u(), s0[6] = {p0, 0.8 * p0, 0.8 * p0, 0.0, 0.0, 0.0};
    HSState st, o;
    initialize_state_from_stress(p, s0, st, 1.0);
    double e[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0}, de[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    for (int k = 0; k < 200; ++k) {
      if (k % 40 == 0) {
        double tr = 0.0;
        for (double& x : de) x = 4.0e-4 * (r.u() - 0.5);
        for (int i = 0; i < 3; ++i) tr += de[i] / 3.0;
        for (int i = 0; i < 3; ++i) de[i] -= 0.8 * tr;
      }
      for (int i = 0; i < 6; ++i) e[i] += de[i];
      const ActiveRegime reg = return_map_3d_comp(p, st, e, o, C);
      if (phi0) {
        ++n_phi0;
        n_bad += reg == REGIME_REFUSED || reg == REGIME_CAP || reg == REGIME_SHEAR_CAP || reg == REGIME_FAILURE_CAP;
      } else if (reg != REGIME_REFUSED) {
        ++nr[reg];
        if (reg != REGIME_ELASTIC && reg != REGIME_TENSION) n_rj += g64_rejected(p, st, e);
      }
      if (reg == REGIME_REFUSED) break;
      st = o;
    }
  }
  std::fprintf(stderr, "WP1264 walks psi0 failure %d rejected %d phi0 %d bad %d\n", nr[REGIME_FAILURE], n_rj, n_phi0,
               n_bad);
  if (nr[REGIME_FAILURE] < 1000 || n_rj != 0 || n_bad != 0) return 64;
  // (g)
  const double lr[3][11] = {{45.0, 23.0, 45000.0, 0.30, 1.0, 0.6, 0.6, 0.4, 0.0, 0.0, -6.0e-5},
                            {42.0, 21.0, 45000.0, 0.45, 5.0, 2.1, 1.0, 1.0, 1.6e-4, -2.1e-4, -2.1e-4},
                            {42.0, 21.0, 45000.0, 0.45, 1.0, 50.0, 50.0, 50.0, -1.8e-4, 4.0e-5, -2.0e-5}};
  for (const auto& v : lr) {
    HSParams p = g64_params(v[0], v[1], 0.0, v[2], v[3], LODE_MC);
    if (!p.finalize()) return 64;
    const double s0[6] = {v[5], v[6], v[7], 0.0, 0.0, 0.0}, e[6] = {v[8], v[9], v[10], 0.0, 0.0, 0.0};
    HSState st, o;
    initialize_state_from_stress(p, s0, st, v[4]);
    const ActiveRegime reg = return_map_3d_comp(p, st, e, o, C);
    TFTrial t;
    tf_trial(p, st, e, t);
    double p2 = 0.0, q2 = 0.0, dg = 0.0, out = 0.0, pm = 0.0, q = 0.0;
    const bool has = g64_failure(p, st, t, p2, q2, dg, out);
    g64_outside(p, o, &pm, &q);
    std::fprintf(stderr, "WP1264 last regime %d p %.6f q %.6f Phi_s - gamma_p %.2e\n", reg, pm, q, out);
    if (reg != REGIME_FAILURE || !has || !(out > 1.0e-6) || o.gamma_p != st.gamma_p + dg ||
        std::fabs(pm / p2 - 1.0) > 1.0e-12 || std::fabs(q / q2 - 1.0) > 1.0e-12) return 64;
  }
  // (h)
  int n_h = 0;
  for (const auto& v : g64_stalled) {
    HSParams p = g64_params(v[0], v[1], v[2], v[3], v[4], static_cast<int>(v[5]));
    if (!p.finalize()) return 64;
    const double s0[6] = {v[6], v[7], v[8], 0.0, 0.0, 0.0}, e[6] = {v[10], v[11], v[12], 0.0, 0.0, 0.0};
    HSState st, o;
    initialize_state_from_stress(p, s0, st, v[9]);
    const ActiveRegime reg = return_map_3d_comp(p, st, e, o, C);
    double pm = 0.0, q = 0.0;
    g64_outside(p, o, &pm, &q);
    const double err = std::max(std::fabs(pm / v[13] - 1.0), std::fabs(q / v[14] - 1.0));
    const double eg = std::fabs((o.gamma_p - st.gamma_p) / v[15] - 1.0);
    std::fprintf(stderr, "WP1264 stalled regime %d rel p, q %.1e dgamma %.1e\n", reg, err, eg);
    n_h += reg == REGIME_SHEAR && err < 1.0e-8 && eg < 1.0e-6;
  }
  if (n_h != 8) return 64;
  std::fprintf(stderr, "WP1264 OK\n");
  return 0;
}

// WP-1368 (issue 1368): the hardening cap at the mean tension cut. Before it the cap stayed at the committed p_p in
// solve_tension_corner, so the stress jumped when the trial crossed p_cut, a stress-free cohesive point kept the
// strength of its last cap position, and cone returns below the cut were accepted. Exit 68; stderr only. Marks, fixed
// before the first run (kPa unless said):
//   jump   phi 20, c 10, psi 0, E 30000/30000/90000, start 2 kPa isotropic, shear 1e-3, volumetric extension swept
//          through the cut and the largest step bisected to 1e-15 of strain: jump < 1e-9 (0.5506 before, MC).
//   shear  phi 25, psi 0, E 20000/20000/60000, stress-free start, simple shear 3 % in 1 and 100 steps, volumetric
//          strain 0, -1e-3 and +1e-12: shear stress 17.547 / 4.5315 / 40.611 for c 20 / 5 / 50 within 0.1 % (a separate
//          integration of the flow rules; 1.48 / 0.74 / 2.34 before).
//   cut    100,000 random returns with c 0.5 to 50, in kPa and again with all stresses times 1000: p >= p_cut - 1e-12
//          p_ref in every accepted return.
//   fd     the consistent tangent in modes 3, 4, 5, each with the trial below the cut and above it (the hand-over):
//          60 states per group, Richardson central differences, |C - C_fd| / (2 Ge) < 1e-6. Left out: states whose
//          difference points change mode, and MC states at |x| > 0.99 (the rounded corner of the shape).
//   surf   the same states: the cap equation to 1e-10, |Phi_s - gamma_p| < 1e-10 in mode 4, q on the failure line to
//          1e-12 in mode 5, the deviatoric balance to 1e-10 max(p_ref, q_tr) in modes 3 and 4, and lambda_t >= 0 to
//          round-off, all from the returned state.
//   floor  C with the tangent floor is C without + 1e-3 C_e in mode 5 and the same bits in modes 3 and 4.
//   c0     c 0, phi 35, psi 5, stress-free: a vertical stress of 0.05 (under p_min = 0.1) does not converge, 0.15 gives
//          a strain of 7.2242e-5 to 1e-4. With -substep 1e-3 the 0.05 step must not converge either (the driver
//          projects the start onto p_min), and a ramp of 400 steps to 20 stops or equals the ramp without it.
//   refused  (2026-12-24) psi < 0 with -contractancy psi: two steps whose cone return ends 4.4 and 2.0 below the cut and
//          whose corner has no solution are refused, also at 0.99 and 1.01 of the strain. The first is a return to the
//          shear surface, the second a failure return outside the shear surface, which WP-1264 may keep only at or above
//          the cut. Before WP-1368 five of the six were accepted.
struct W68Case { HSParams p; HSState s; double e[6]; };

static HSParams w68_params(double E50, double Eoed, double Eur, double c, double phi, double psi, int lode = LODE_MC) {
  HSParams p;
  p.E50_ref = E50; p.Eoed_ref = Eoed; p.Eur_ref = Eur; p.m = 0.5; p.c = c; p.phi_deg = phi; p.psi_deg = psi;
  p.lode_shape = lode;
  return p;
}
static double w68_mean(const double s[6]) { return (s[0] + s[1] + s[2]) / 3.0; }
static double w68_dist(const double a[6], const double b[6]) {
  double r = 0.0;
  for (int i = 0; i < 6; ++i) r += (a[i] - b[i]) * (a[i] - b[i]);
  return std::sqrt(r);
}
static void w68_dir(G05Rng& R, double mag, double d[6]) {
  double n = 0.0;
  for (int i = 0; i < 6; ++i) d[i] = (2.0 * R.u() - 1.0) * (i < 3 ? 1.0 : 1.5);
  if (R.next() % 3 == 0) {   // nearly isochoric
    const double v = (d[0] + d[1] + d[2]) / 3.0 * (0.7 + 0.3 * R.u());
    for (int i = 0; i < 3; ++i) d[i] -= v;
  }
  for (int i = 0; i < 6; ++i) n += d[i] * d[i];
  n = std::sqrt(n);
  for (int i = 0; i < 6; ++i) d[i] *= mag / n;
}
static double w68_lu(G05Rng& R, double a, double b) { return std::exp(std::log(a) + (std::log(b) - std::log(a)) * R.u()); }

// a random parameter set, committed state (0 to 5 steps from an isotropic-ish or stress-free start) and step
static bool w68_draw(G05Rng& R, double U, bool small, W68Case& c) {
  static const double ms[4] = {0.0, 0.5, 0.8, 1.0}, cs[4] = {0.5, 2.0, 10.0, 50.0};
  HSParams p;
  p.p_ref = 100.0 * U;
  p.E50_ref = w68_lu(R, 5.0e3, 5.0e4) * U;
  p.Eoed_ref = p.E50_ref * (0.8 + 0.5 * R.u());
  p.Eur_ref = p.E50_ref * (3.0 + 2.0 * R.u());
  p.m = ms[R.next() % 4];
  p.c = cs[R.next() % 4] * U;
  p.phi_deg = 5.0 + 43.0 * R.u();
  p.psi_deg = (R.next() % 2) ? 0.0 : 0.6 * p.phi_deg * R.u();
  p.lode_shape = (R.next() % 2) ? LODE_MN : LODE_MC;
  const int st = static_cast<int>(R.next() % 6);
  const double a = p.c / std::tan(p.phi_deg * kPi / 180.0);
  p.sigma_t = (st == 4) ? 0.3 * a : (st == 5 ? 3.0 * a : 0.0);
  const double g0 = 1.5 + 2.5 * R.u(), g07 = w68_lu(R, 5.0e-5, 5.0e-4);
  if (small && R.next() % 3 == 0) { p.use_small_strain = true; p.G0_ref = p.Eur_ref / 2.4 * g0; p.gamma_07 = g07; }
  if (!p.finalize()) return false;
  const double p0 = w68_lu(R, 0.05, 60.0) * U;
  double sg[6];
  for (int i = 0; i < 6; ++i) sg[i] = i < 3 ? p0 * (0.7 + 0.6 * R.u()) : (i == 3 ? p0 * (0.2 * R.u() - 0.1) : 0.0);
  if (R.next() % 3 == 0) for (double& v : sg) v = 0.0;
  c.p = p;
  initialize_state_with_history(p, sg, c.s, ocr_path_for_route(p.ocr_path, false));
  const int pre = static_cast<int>(R.next() % 6);
  double d[6], C[6][6];
  for (int i = 0; i < pre; ++i) {
    w68_dir(R, w68_lu(R, 1.0e-5, 3.0e-3), d);
    double e[6];
    for (int j = 0; j < 6; ++j) e[j] = c.s.eps[j] + d[j];
    HSState o;
    if (return_map_3d_comp(p, c.s, e, o, C, false) == REGIME_REFUSED) break;
    c.s = o;
  }
  w68_dir(R, w68_lu(R, 1.0e-5, 5.0e-3), d);
  for (int j = 0; j < 6; ++j) c.e[j] = c.s.eps[j] + d[j];
  return true;
}

// one-dimensional compression to the vertical stress L, from s; the number of iterations, or -1
static int w68_oedo(const HSParams& p, const HSState& s, double L, HSState& o) {
  double e = s.eps[1], C[6][6];
  for (int it = 0; it <= 40; ++it) {
    double en[6];
    std::memcpy(en, s.eps, sizeof(en));
    en[1] = e;
    const ActiveRegime r = p.substep_exp > 0 ? return_map_3d_comp_substep(p, s, en, o, C)
                                             : return_map_3d_comp(p, s, en, o, C);
    if (r == REGIME_REFUSED) return -1;
    const double R = L - o.sig[1];
    if (std::fabs(R) < 1.0e-9 * std::max(1.0, L)) return it;
    if (!(std::fabs(C[1][1]) > 1.0e-12)) return -1;
    e += R / C[1][1];
  }
  return -1;
}

static int check_wp1368_tension_cut() {
  bool ok = true;
  auto fail = [&](const char* what) { std::fprintf(stderr, "FAIL [wp1368 %s]\n", what); ok = false; };
  const double zero6[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
  double C[6][6];

  // jump
  for (int lode : {LODE_MC, LODE_MN}) {
    HSParams p = w68_params(30000.0, 30000.0, 90000.0, 10.0, 20.0, 0.0, lode);
    if (!p.finalize()) return 68;
    const double s2[6] = {2.0, 2.0, 2.0, 0.0, 0.0, 0.0};
    HSState st;
    initialize_state_with_history(p, s2, st, OCR_PATH_K0NC);
    const double g = 1.0e-3, evm = 5.0e-4;
    auto at = [&](double ev, HSState& o) {
      const double e[6] = {-(ev / 2 + g / 2), -(ev / 2 - g / 2), 0.0, 0.0, 0.0, 0.0};
      return static_cast<int>(return_map_3d_comp(p, st, e, o, C));
    };
    const int N = 400;
    double big = 0.0;
    int k = 0;
    HSState a, b;
    at(0.0, a);
    for (int i = 0; i < N; ++i) {
      at((i + 1) * evm / N, b);
      const double x = w68_dist(a.sig, b.sig);
      if (x > big) { big = x; k = i; }
      a = b;
    }
    double lo = k * evm / N, hi = (k + 1) * evm / N;
    while (hi - lo > 1.0e-15) {
      const double mid = 0.5 * (lo + hi);
      HSState l, c, h;
      at(lo, l); at(mid, c); at(hi, h);
      if (w68_dist(l.sig, c.sig) > w68_dist(c.sig, h.sig)) hi = mid; else lo = mid;
    }
    HSState l, h;
    const int rl = at(lo, l), rh = at(hi, h), re = at(evm, b);
    const double jump = w68_dist(l.sig, h.sig);
    std::fprintf(stderr, "WP1368 jump %d %.6e %.6e %d %d %d\n", lode, big, jump, rl, rh, re);
    if (!(jump < 1.0e-9) || re != REGIME_TENSION) fail("jump");
  }

  // shear
  const double want[3][2] = {{20.0, 17.547}, {5.0, 4.5315}, {50.0, 40.611}};
  for (const auto& w : want) {
    HSParams p = w68_params(20000.0, 20000.0, 60000.0, w[0], 25.0, 0.0);
    if (!p.finalize()) return 68;
    for (double ev : {0.0, -1.0e-3, 1.0e-12}) {
      for (int n : {1, 100}) {
        HSState s, o;
        initialize_state_with_history(p, zero6, s, OCR_PATH_K0NC);
        bool refused = false;
        for (int i = 0; i < n && !refused; ++i) {
          double e[6];
          for (int j = 0; j < 6; ++j) e[j] = s.eps[j] + (j < 3 ? ev / n / 3.0 : (j == 3 ? 0.03 / n : 0.0));
          refused = return_map_3d_comp(p, s, e, o, C) == REGIME_REFUSED;
          s = o;
        }
        std::fprintf(stderr, "WP1368 shear %g %g %d %.6f %.3e\n", w[0], ev, n, s.sig[3], w68_mean(s.sig));
        if (refused || !(std::fabs(s.sig[3] / w[1] - 1.0) <= 1.0e-3)) fail("shear");
      }
    }
  }

  // cut
  for (double U : {1.0, 1000.0}) {
    G05Rng R(1368ULL);
    long n = 0, refused = 0, over = 0, below = 0;
    double worst = -1.0e300;
    while (n < 100000) {
      W68Case c;
      if (!w68_draw(R, U, true, c)) continue;
      ++n;
      HSState o;
      const ActiveRegime r = return_map_3d_comp(c.p, c.s, c.e, o, C, false);
      if (r == REGIME_REFUSED) { ++refused; continue; }
      const double p_cut = tension_p_cut(c.p), gap = (p_cut - w68_mean(o.sig)) / c.p.p_ref;
      worst = std::max(worst, gap);
      if (gap > 1.0e-12) ++below;
      if (r == REGIME_TENSION) {
        TFTrial t;
        tf_trial(c.p, c.s, c.e, t);
        if (t.p_tr > p_cut) ++over;
      }
    }
    std::fprintf(stderr, "WP1368 cut %g %ld %ld %ld %ld %.3e\n", U, n, refused, over, below, worst);
    if (below != 0 || over == 0) fail("cut");
  }

  // fd, surf, floor
  {
    G05Rng R(13680ULL);
    int have[2][3] = {{0, 0, 0}, {0, 0, 0}}, skipped = 0;
    double fd[2][3] = {{0, 0, 0}, {0, 0, 0}};
    double w_cap = 0.0, w_shear = 0.0, w_fail = 0.0, w_bal = 0.0, w_lam = 0.0;
    bool floor_ok = true;
    const int want_n = 60;
    HSReturnHooks nofloor;
    nofloor.tension_floor = false;
    for (long tries = 0; tries < 400000; ++tries) {
      bool full = true;
      for (int h = 0; h < 2; ++h) for (int m = 0; m < 3; ++m) full = full && have[h][m] >= want_n;
      if (full) break;
      W68Case c;
      if (!w68_draw(R, 1.0, false, c)) continue;
      const double p_cut = tension_p_cut(c.p);
      TFTrial t;
      tf_trial(c.p, c.s, c.e, t);
      {   // the volumetric strain moves the trial close to the cut, on either side (plain HS: Ke is of the committed state)
        const double off = (R.next() % 2 ? 0.2 : -0.2) * w68_lu(R, 1.0e-3, 1.0) * std::max(t.q_tr, 0.1);
        for (int i = 0; i < 3; ++i) c.e[i] += (p_cut + off - t.p_tr) / t.Ke / 3.0;
        tf_trial(c.p, c.s, c.e, t);
      }
      HSState o;
      double C_off[6][6];
      if (return_map_3d_comp(c.p, c.s, c.e, o, C_off, true, nofloor) != REGIME_TENSION) continue;
      double q_lim = 0.0;
      const int m = tf_mode(c.p, c.s, t, &q_lim);
      const int h = t.p_tr > p_cut ? 1 : 0;
      if (m < 3 || have[h][m - 3] >= want_n) continue;
      if (c.p.lode_shape == LODE_MC && std::fabs(t.x) > 0.99) continue;
      double nd = 0.0;
      for (int i = 0; i < 6; ++i) nd += (c.e[i] - c.s.eps[i]) * (c.e[i] - c.s.eps[i]);
      const double h0 = 1.0e-5 * std::sqrt(nd);
      double D[2][6][6];
      bool smooth = true;
      for (int lev = 0; lev < 2 && smooth; ++lev) {
        const double hh = lev == 0 ? h0 : 0.5 * h0;
        for (int j = 0; j < 6 && smooth; ++j) {
          double e2[2][6], X[6][6];
          HSState q2[2];
          for (int sgn = 0; sgn < 2 && smooth; ++sgn) {
            std::memcpy(e2[sgn], c.e, sizeof(c.e));
            e2[sgn][j] += sgn == 0 ? hh : -hh;
            TFTrial u;
            tf_trial(c.p, c.s, e2[sgn], u);
            smooth = return_map_3d_comp(c.p, c.s, e2[sgn], q2[sgn], X, false) == REGIME_TENSION &&
                     tf_mode(c.p, c.s, u) == m;
          }
          for (int i = 0; i < 6; ++i) D[lev][i][j] = (q2[0].sig[i] - q2[1].sig[i]) / (2.0 * hh);
        }
      }
      if (!smooth) { ++skipped; continue; }
      ++have[h][m - 3];
      double err = 0.0;
      for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j)
          err = std::max(err, std::fabs(C_off[i][j] - (4.0 * D[1][i][j] - D[0][i][j]) / 3.0) / (2.0 * t.Ge));
      fd[h][m - 3] = std::max(fd[h][m - 3], err);
      // surf
      const HSParams& p = c.p;
      const double alpha2 = p.alpha_cap * p.alpha_cap, p_hat = std::max(p.p_min, p_cut + p.a_apex);
      double pm = 0.0, q = 0.0, x = 1.0, Th = 1.0, dq[6], dTh[6];
      invariants_and_lode_grad(p, o.sig, pm, q, x, Th, dq, dTh);
      const double P2 = (o.p_p + p.a_apex) * (o.p_p + p.a_apex);
      w_cap = std::max(w_cap, std::fabs(q * q / alpha2 + p_hat * p_hat - P2) / P2);
      double Phi = 0.0, d1 = 0.0, d2 = 0.0, sp = p.sin_psi, cg = 0.0, d3 = 0.0, d4 = 0.0;
      if (m == 4) {
        phi_shear(p, p_cut, q, Phi, d1, d2, t.k3, t.Ths);
        w_shear = std::max(w_shear, std::fabs(Phi - o.gamma_p));
      }
      if (m == 5) w_fail = std::max(w_fail, std::fabs(q * t.Theta / (p.M_c * p_hat) - 1.0));
      else rowe_dilatancy(p, p_cut, q, c.s.void_ratio, sp, d1, d2, t.k3, t.Ths);
      gamma_factor(t.k1, t.dk1_dx, sp, cg, d3, d4);
      const double dgam = o.gamma_p - c.s.gamma_p;
      const double dv = cap_dv_inverse<double>(p, c.s.p_p, o.p_p + p.a_apex);
      const double sc = std::max(p.p_ref, std::max(std::fabs(t.p_tr), t.q_tr));
      if (m != 5)
        w_bal = std::max(w_bal, std::fabs(t.q_tr - q - 3.0 * t.Ge * (dgam / cg + q * dv / (alpha2 * p_hat))) / sc);
      w_lam = std::max(w_lam, -((p_cut - t.p_tr) / t.Ke - sp * dgam + dv) * t.Ke / sc);
      // floor
      HSState o2;
      double C_on[6][6];
      return_map_3d_comp(p, c.s, c.e, o2, C_on);
      for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j)
          floor_ok = floor_ok && C_on[i][j] == (m == 5 ? C_off[i][j] + 1.0e-3 * t.C_e[i][j] : C_off[i][j]);
    }
    for (int h = 0; h < 2; ++h)
      for (int m = 0; m < 3; ++m) {
        std::fprintf(stderr, "WP1368 fd %d %d %d %.3e\n", m + 3, h, have[h][m], fd[h][m]);
        if (have[h][m] < 50 || !(fd[h][m] < 1.0e-6)) fail("fd");
      }
    std::fprintf(stderr, "WP1368 surf %.3e %.3e %.3e %.3e %.3e %d %d\n", w_cap, w_shear, w_fail, w_bal, w_lam,
                 floor_ok ? 1 : 0, skipped);
    if (!(w_cap < 1.0e-10) || !(w_shear < 1.0e-10) || !(w_fail < 1.0e-12) || !(w_bal < 1.0e-10) || !(w_lam <= 2.0e-14))
      fail("surf");
    if (!floor_ok) fail("floor");
  }

  // c0
  {
    double ramp[2] = {-1.0, -1.0};
    for (int k = 0; k < 2; ++k) {
      HSParams p = w68_params(30000.0, 30000.0, 90000.0, 0.0, 35.0, 5.0);
      p.substep_exp = k == 0 ? 0 : 3;
      if (!p.finalize()) return 68;
      HSState s0, o;
      initialize_state_with_history(p, zero6, s0, OCR_PATH_K0NC);
      const int it05 = w68_oedo(p, s0, 0.05, o), it15 = w68_oedo(p, s0, 0.15, o);
      const double e15 = o.eps[1];
      HSState s = s0;
      int stop = 0;
      for (int i = 1; i <= 400; ++i) {
        if (w68_oedo(p, s, 20.0 * i / 400.0, o) < 0) { stop = i; break; }
        s = o;
      }
      if (stop == 0) ramp[k] = s.eps[1];
      std::fprintf(stderr, "WP1368 c0 %d %d %d %.6e %d %.6e\n", p.substep_exp, it05, it15, e15, stop, ramp[k]);
      if (it05 >= 0) fail("c0 0.05 kPa");
      if (k == 0 && (it15 < 0 || !(std::fabs(e15 / 7.2242e-5 - 1.0) <= 1.0e-4))) fail("c0 0.15 kPa");
    }
    if (ramp[1] >= 0.0 && !(std::fabs(ramp[1] - ramp[0]) <= 1.0e-3 * std::fabs(ramp[0]))) fail("c0 ramp");
  }

  // refused
  {
    struct Row { double c, phi, m, sg[3], e[3]; };
    const Row rows[2] = {{5.0, 28.0, 0.5, {74.0, 60.0, 60.0}, {-1.79e-3, 8.5e-4, -4.9e-4}},
                         {1.0, 24.0, 0.9, {99.0, 60.0, 76.0}, {3.9e-4, -2.44e-3, 1.0e-5}}};
    for (int k = 0; k < 2; ++k) {
      const Row& w = rows[k];
      HSParams p = w68_params(20000.0, 20000.0, 60000.0, w.c, w.phi, -8.0);
      p.m = w.m; p.nu_ur = 0.3; p.contractancy = CONTRACTANCY_PSI;
      if (!p.finalize() || !p.contractancy_admissible()) return 68;
      const double sg[6] = {w.sg[0], w.sg[1], w.sg[2], 0.0, 0.0, 0.0};
      HSState s, o;
      initialize_state_from_stress(p, sg, s);
      int refused = 0;
      for (double f : {0.99, 1.0, 1.01}) {
        const double e[6] = {f * w.e[0], f * w.e[1], f * w.e[2], 0.0, 0.0, 0.0};
        refused += return_map_3d_comp(p, s, e, o, C) == REGIME_REFUSED ? 1 : 0;
      }
      std::fprintf(stderr, "WP1368 refused %d %d\n", k, refused);
      if (refused != 3) fail("refused");
    }
  }
  if (ok) std::fprintf(stderr, "WP1368 OK\n");
  return ok ? 0 : 68;
}

// WP-310 (G13): phi = 0 (Undrained B / su). Exits 38 (finalize, refusals, closed forms) and 37 (FD tangents), G13's
// slots of the WP-310 allocation; stderr only (the WP-268 bit-identity lane compares stdout). Written against the
// existing API (phi = 0 detected by finalize, qf0 = 2c computed here), so it compiles on the pre-G13 header and
// fails there at (38a). Gates fixed before the first run (scratch wave-c/G13/declarations_after.md). Deck SU
// (g13_su_params): Ei = 10909.09, qf0 = 60, qa = qf0 / Rf, 3 Gur = 22500, Eur = 18000.
//   (38a) finalize accepts phi = 0 for mc, mn, HSsmall, and with K0nc 0.6, sigma_t 5, OCR 1, pop 0 given; derived
//         sin phi = M_c = a = 0, alpha_cap = beta_cap = 0 (no cap), K0nc auto = 1, Gur 7500, Kur 10000 (1e-12); it
//         refuses c 0, psi 2, user alphaCap 1, user betaCap 1e-4, OCR 2, pop 50, tension rankine, contractancy psi
//         (psi -3) and liDafalias, NaN and -1 phi.
//   (38b) isochoric TXC from an isotropic 200 in binary steps h = 2^-12 to 10 % (410 steps), mc and mn: p within
//         1e-12 p of 200; below the failure strain e_f = qf0/(3 Gur) + qf0/(Ei (1 - Rf)) - qf0/Eur the step is
//         regime 1 and q equals the closed form e = q/(3 Gur) + q/(Ei (1 - q/qa)) - q/Eur within 1e-10 qf0; above
//         it regime 2 and q = qf0 within 1e-12 qf0; mc and mn within 1e-12 qf0 of each other (Theta(+1) = 1).
//   (38c) p / q decoupling: from the 40th step state, a step with the same deviatoric increment plus a volumetric
//         one (+1e-3, -5e-3): p == p_n + Kur dv within 1e-12 p and q equals the isochoric step's within 1e-12 q.
//   (38d) failure off TXC: a large x = 0 (simple-shear-like) and TXE step from 200: regime 2 with Theta q = qf0
//         (1e-12): mc q = qf0 cos(th_max) at x = 0, mn q = qf0; TXE q = qf0 for both.
//   (38e) phi = 1e-6 deg against phi = 0 (the spec's continuity row; finalize must accept it): Phi_s at (200, 30,
//         TXC) and the failure q at p = 200 within 1e-6 relative.
//   (37)  FD tangents at the harness bar (central h = 1e-7, rel Frobenius 1e-7, as check_fd_tangent): elastic
//         unloading HS and HSsmall; shear at x = +1, 0, -1 for mc and mn; failure at x = 0 (mc, mn) and TXC; tension
//         with q elastic (mode 0), q on a shear root (mode 1); tension with q on failure (mode 2, detached): FD
//         against the no-floor tangent, and floor - no-floor == 1e-3 C_e within 1e-12 max|C_e|.
//         Owner amendment A2(a) 2026-12-12: on the rows at or near the meridians (shear_txc mc, shear_txe mc and mn,
//         tension_q1 mc) the central FD is truncation-bound (the gamma_mc Lode smoothing curves hard as |x| -> 1:
//         err(1e-7) ~ 1e-6, falling as h^2). There the exact gate is the dual chain at the same state at 1e-12
//         (ladruno_hs_dual_check.cpp PHI0 phi0_shear_txc_mc, phi0_shear_txe_{mc,mn}, phi0_tension_q1_mc), and the FD
//         is an h^2-signature check only: err(1e-7) / err(5e-8) >= 3.5 and err(1e-7) <= 1e-3. The other 18 rows
//         keep err(1e-7) <= 1e-7.
//         Owner decision Q1(a) 2026-12-12: the G13 ISO rows, the tangent at an isotropic gamma_p-virgin tension trial
//         (exactly isotropic, one component 1 ulp off, 1e-17 off) is the one-sided limit (C_e - Ke m m^T) / (1 + A)
//         in every case (1e-12), whatever mode solve_phi0_q takes (the comment at the rows). Review round 1: the
//         G13 ISONV rows, the same trials from a committed gamma_p of 1e-3, keep scale 1 (the arm's gamma_p gate).
//   G13 <row> ... lines (stderr), then "G13 OK"; test_ladruno_hs_kernel_cpp.py reads them back.
static double g13_q_closed(double e, double G3, double Ei, double Eur, double qa, double qf0) {
  double lo = 0.0, hi = qf0;
  for (int it = 0; it < 400; ++it) {
    const double q = 0.5 * (lo + hi);
    const double g = q / G3 + q / (Ei * (1.0 - q / qa)) - q / Eur - e;
    if (g > 0.0) hi = q; else lo = q;
    if (hi - lo <= 0.0) break;
  }
  return 0.5 * (lo + hi);
}

static void g13_pq(const double s[6], double& p_m, double& q) {
  p_m = (s[0] + s[1] + s[2]) / 3.0;
  const double a = s[0] - p_m, b = s[1] - p_m, c = s[2] - p_m;
  q = std::sqrt(1.5 * (a * a + b * b + c * c) + 3.0 * (s[3] * s[3] + s[4] * s[4] + s[5] * s[5]));
}

// FD of return_map_3d_comp from st at e (central h, 1e-7 by default) against its C_alg with hooks hk; returns the rel
// Frobenius gap
static double g13_fd(const HSParams& p, const HSState& st, const double e[6], const HSReturnHooks& hk, int& reg,
                     double C[6][6], double h = 1.0e-7) {
  HSState a;
  reg = static_cast<int>(return_map_3d_comp(p, st, e, a, C, true, hk));
  double Cfd[6][6];
  for (int j = 0; j < 6; ++j) {
    double ep[6], em[6];
    for (int i = 0; i < 6; ++i) ep[i] = em[i] = e[i];
    ep[j] += h;
    em[j] -= h;
    HSState sp, sm;
    double Cp[6][6], Cm[6][6];
    return_map_3d_comp(p, st, ep, sp, Cp);
    return_map_3d_comp(p, st, em, sm, Cm);
    for (int i = 0; i < 6; ++i) Cfd[i][j] = (sp.sig[i] - sm.sig[i]) / (2.0 * h);
  }
  return frob_norm_diff(C, Cfd) / std::max(1.0, frob_norm(Cfd));
}

static int check_g13_phi0() {
  std::cerr << std::setprecision(6);
  const double iso200[6] = {200.0, 200.0, 200.0, 0.0, 0.0, 0.0};
  const double iso100[6] = {100.0, 100.0, 100.0, 0.0, 0.0, 0.0};
  // ---- (38a) finalize -----------------------------------------------------------------------------------------------
  {
    bool ok = true;
    for (int v = 0; v < 4; ++v) {
      HSParams p = g13_su_params(v == 1 ? LODE_MN : LODE_MC, v == 2);
      if (v == 3) { p.user_K0nc = 0.6; p.K0nc = 0.6; p.sigma_t = 5.0; p.OCR = 1.0; p.pop = 0.0; }
      const bool acc = p.finalize();
      const bool der = acc && p.sin_phi == 0.0 && p.M_c == 0.0 && p.a_apex == 0.0 && p.alpha_cap == 0.0 &&
                       p.beta_cap == 0.0 && std::fabs(p.Gur_ref - 7500.0) <= 1.0e-12 * 7500.0 &&
                       std::fabs(p.Kur_ref - 10000.0) <= 1.0e-12 * 10000.0 &&
                       (v == 3 ? p.K0nc == 0.6 : p.K0nc == 1.0);
      std::cerr << "G13 accept " << v << " " << acc << " " << der << "\n";
      ok = ok && acc && der;
    }
    struct Bad { const char* name; int what; };
    const Bad bad[] = {{"c0", 0}, {"psi2", 1}, {"alphacap", 2}, {"betacap", 3}, {"ocr2", 4}, {"pop50", 5},
                       {"rankine", 6}, {"contract_psi", 7}, {"contract_ld", 8}, {"phi_nan", 9}, {"phi_neg", 10}};
    for (const Bad& b : bad) {
      HSParams p = g13_su_params(LODE_MC);
      switch (b.what) {
        case 0: p.c = 0.0; break;
        case 1: p.psi_deg = 2.0; break;
        case 2: p.user_alpha_cap = 1.0; break;
        case 3: p.user_beta_cap = 1.0e-4; break;
        case 4: p.OCR = 2.0; break;
        case 5: p.pop = 50.0; break;
        case 6: p.tension_mode = TENSION_RANKINE; break;
        case 7: p.contractancy = CONTRACTANCY_PSI; p.psi_deg = -3.0; break;
        case 8: p.contractancy = CONTRACTANCY_LD; break;
        case 9: p.phi_deg = std::numeric_limits<double>::quiet_NaN(); break;
        default: p.phi_deg = -1.0; break;
      }
      const bool acc = p.finalize();
      std::cerr << "G13 refuse " << b.name << " " << (acc ? 0 : 1) << "\n";
      ok = ok && !acc;
    }
    if (!ok) {
      std::fprintf(stderr, "FAIL [g13 finalize]: phi = 0 acceptance / derived values / refusals\n");
      return 38;
    }
  }
  HSParams pm[2] = {g13_su_params(LODE_MC), g13_su_params(LODE_MN)};
  for (HSParams& p : pm) if (!p.finalize()) return 38;
  const double qf0 = 2.0 * pm[0].c, qa = qf0 / pm[0].Rf, G3 = 3.0 * pm[0].Gur_ref;
  const double Ei = pm[0].Ei_ref, Eur = pm[0].Eur_ref, Kur = pm[0].Kur_ref;
  const double e_f = qf0 / G3 + qf0 / (Ei * (1.0 - pm[0].Rf)) - qf0 / Eur;
  // ---- (38b) isochoric TXC closed form ------------------------------------------------------------------------------
  HSState st40[2];
  {
    const double h = 1.0 / 4096.0;
    double worst_cf = 0.0, worst_fail = 0.0, worst_p = 0.0, worst_mm = 0.0;
    int n_sh = 0, n_fl = 0, n_bad = 0;
    HSState st[2];
    for (int l = 0; l < 2; ++l) initialize_state_from_stress(pm[l], iso200, st[l]);
    for (int k = 1; k <= 410; ++k) {
      const double e = k * h;
      const double eps[6] = {e, -0.5 * e, -0.5 * e, 0.0, 0.0, 0.0};
      double qk[2];
      for (int l = 0; l < 2; ++l) {
        HSState a;
        double C[6][6];
        const ActiveRegime r = return_map_3d_comp(pm[l], st[l], eps, a, C);
        double pmn = 0.0, q = 0.0;
        g13_pq(a.sig, pmn, q);
        qk[l] = q;
        worst_p = std::max(worst_p, std::fabs(pmn - 200.0) / 200.0);
        if (e < e_f) {
          if (r != REGIME_SHEAR) ++n_bad;
          worst_cf = std::max(worst_cf, std::fabs(q - g13_q_closed(e, G3, Ei, Eur, qa, qf0)) / qf0);
          ++n_sh;
        } else {
          if (r != REGIME_FAILURE) ++n_bad;
          worst_fail = std::max(worst_fail, std::fabs(q - qf0) / qf0);
          ++n_fl;
        }
        st[l] = a;
        if (k == 40) st40[l] = a;
      }
      worst_mm = std::max(worst_mm, std::fabs(qk[0] - qk[1]) / qf0);
    }
    std::cerr << "G13 isochoric " << n_sh << " " << n_fl << " " << n_bad << " " << worst_cf << " " << worst_fail
              << " " << worst_p << " " << worst_mm << "\n";
    if (n_bad != 0 || n_sh < 400 || n_fl < 300 || !(worst_cf <= 1.0e-10) || !(worst_fail <= 1.0e-12) ||
        !(worst_p <= 1.0e-12) || !(worst_mm <= 1.0e-12)) {
      std::fprintf(stderr, "FAIL [g13 isochoric]: regimes off %d, closed form %.3e, failure %.3e, p %.3e, mc-mn %.3e\n",
                   n_bad, worst_cf, worst_fail, worst_p, worst_mm);
      return 38;
    }
  }
  // ---- (38c) p / q decoupling ---------------------------------------------------------------------------------------
  {
    double worst_p = 0.0, worst_q = 0.0;
    const double h = 1.0 / 4096.0;
    for (int l = 0; l < 2; ++l) {
      const HSState& s0 = st40[l];
      double p0 = 0.0, q0 = 0.0;
      g13_pq(s0.sig, p0, q0);
      const double e_iso[6] = {s0.eps[0] + h, s0.eps[1] - 0.5 * h, s0.eps[2] - 0.5 * h, 0.0, 0.0, 0.0};
      HSState a;
      double C[6][6];
      return_map_3d_comp(pm[l], s0, e_iso, a, C);
      double pi_ = 0.0, qi = 0.0;
      g13_pq(a.sig, pi_, qi);
      for (double dv : {1.0e-3, -5.0e-3}) {
        double e[6];
        for (int i = 0; i < 6; ++i) e[i] = e_iso[i] + (i < 3 ? dv / 3.0 : 0.0);
        HSState b;
        return_map_3d_comp(pm[l], s0, e, b, C);
        double pb = 0.0, qb = 0.0;
        g13_pq(b.sig, pb, qb);
        worst_p = std::max(worst_p, std::fabs(pb - (p0 + Kur * dv)) / std::fabs(p0 + Kur * dv));
        worst_q = std::max(worst_q, std::fabs(qb - qi) / qi);
      }
    }
    std::cerr << "G13 decouple " << worst_p << " " << worst_q << "\n";
    if (!(worst_p <= 1.0e-12) || !(worst_q <= 1.0e-12)) {
      std::fprintf(stderr, "FAIL [g13 decouple]: p %.3e, q %.3e\n", worst_p, worst_q);
      return 38;
    }
  }
  // ---- (38d) failure off TXC ------------------------------------------------------------------------------------------
  {
    double worst = 0.0;
    int n_bad = 0;
    const double th_max = pm[0].th_max_mc;
    for (int l = 0; l < 2; ++l) {
      HSState s0;
      initialize_state_from_stress(pm[l], iso200, s0);
      const double e_x0[6] = {0.08, 0.0, -0.08, 0.0, 0.0, 0.0};
      const double e_txe[6] = {-0.16, 0.08, 0.08, 0.0, 0.0, 0.0};
      HSState a, b;
      double C[6][6];
      if (return_map_3d_comp(pm[l], s0, e_x0, a, C) != REGIME_FAILURE) ++n_bad;
      if (return_map_3d_comp(pm[l], s0, e_txe, b, C) != REGIME_FAILURE) ++n_bad;
      double pa = 0.0, qa_ = 0.0, pb = 0.0, qb = 0.0;
      g13_pq(a.sig, pa, qa_);
      g13_pq(b.sig, pb, qb);
      const double want_x0 = (l == 0) ? qf0 * std::cos(th_max) : qf0;
      worst = std::max(worst, std::max(std::fabs(qa_ - want_x0), std::fabs(qb - qf0)) / qf0);
    }
    std::cerr << "G13 failure_lode " << n_bad << " " << worst << "\n";
    if (n_bad != 0 || !(worst <= 1.0e-12)) {
      std::fprintf(stderr, "FAIL [g13 failure lode]: %d regimes off, worst %.3e\n", n_bad, worst);
      return 38;
    }
  }
  // ---- (38e) phi = 1e-6 deg against phi = 0 -------------------------------------------------------------------------
  {
    HSParams ps = g13_su_params(LODE_MC);
    ps.phi_deg = 1.0e-6;
    const bool acc = ps.finalize();
    double gap_phi = 1.0e300, gap_qf = 1.0e300;
    if (acc) {
      double Th = 0.0, dTh = 0.0, k3 = 0.0, dk3 = 0.0, Ths = 0.0, dThs = 0.0;
      double P0 = 0.0, P1 = 0.0, d1 = 0.0, d2 = 0.0;
      lode_factors_and_derivs(pm[0], 1.0, Th, dTh, k3, dk3, Ths, dThs);
      phi_shear(pm[0], 200.0, 30.0, P0, d1, d2, k3, Ths);
      lode_factors_and_derivs(ps, 1.0, Th, dTh, k3, dk3, Ths, dThs);
      phi_shear(ps, 200.0, 30.0, P1, d1, d2, k3, Ths);
      gap_phi = std::fabs(P1 - P0) / std::fabs(P0);
      gap_qf = std::fabs(ps.M_c * (200.0 + ps.a_apex) / Th - qf0) / qf0;
    }
    std::cerr << "G13 small_phi " << acc << " " << gap_phi << " " << gap_qf << "\n";
    if (!acc || !(gap_phi <= 1.0e-6) || !(gap_qf <= 1.0e-6)) {
      std::fprintf(stderr, "FAIL [g13 small phi]: accepted %d, Phi_s %.3e, q_f %.3e\n", acc ? 1 : 0, gap_phi, gap_qf);
      return 38;
    }
  }
  // ---- (37) FD tangents ---------------------------------------------------------------------------------------------
  {
    HSReturnHooks dflt, nofloor;
    nofloor.tension_floor = false;
    double worst = 0.0;
    bool ok = true;
    auto fd_row = [&](const char* name, int lode, const HSParams& p, const HSState& s0, const double e[6],
                      int want) {
      int reg = -9;
      double C[6][6];
      const HSReturnHooks& hk = (want == REGIME_TENSION + 10) ? nofloor : dflt;
      const double err = g13_fd(p, s0, e, hk, reg, C);
      const int want_reg = (want >= 10) ? want - 10 : want;
      // owner amendment A2(a): the rows at or near the meridians, gated exactly by the dual chain
      const std::string nm(name);
      const bool h2 = (nm == "shear_txc" && lode == LODE_MC) || nm == "shear_txe" ||
                      (nm == "tension_q1" && lode == LODE_MC);
      if (h2) {
        int reg2 = -9;
        double C2[6][6];
        const double err2 = g13_fd(p, s0, e, hk, reg2, C2, 5.0e-8);
        const double ratio = err / err2;
        std::cerr << "G13 FD " << name << " " << lode << " " << reg << " " << err << " h2 " << err2 << " " << ratio
                  << "\n";
        if (reg != want_reg || reg2 != want_reg || !(err <= 1.0e-3) || !(ratio >= 3.5)) {
          std::fprintf(stderr, "FAIL [g13 fd h2 %s lode %d]: regime %d (want %d), rel %.3e, ratio %.3f\n", name, lode,
                       reg, want_reg, err, ratio);
          ok = false;
        }
        return;
      }
      std::cerr << "G13 FD " << name << " " << lode << " " << reg << " " << err << "\n";
      if (reg != want_reg || !(err <= 1.0e-7)) {
        std::fprintf(stderr, "FAIL [g13 fd %s lode %d]: regime %d (want %d), rel %.3e\n", name, lode, reg, want_reg,
                     err);
        ok = false;
      }
      worst = std::max(worst, err);
    };
    for (int l = 0; l < 2; ++l) {
      const HSParams& p = pm[l];
      const int lode = p.lode_shape;
      HSState s200;
      initialize_state_from_stress(p, iso200, s200);
      const double e_txc[6] = {1.0e-3, -5.0e-4, -5.0e-4, 0.0, 0.0, 0.0};
      const double e_x0[6] = {1.0e-3, 0.0, -1.0e-3, 0.0, 0.0, 0.0};
      const double e_txe[6] = {-1.0e-3, 5.0e-4, 5.0e-4, 0.0, 0.0, 0.0};
      const double e_mix[6] = {1.0e-3, -2.0e-4, -6.0e-4, 3.0e-4, -2.0e-4, 1.0e-4};
      fd_row("shear_txc", lode, p, s200, e_txc, REGIME_SHEAR);
      fd_row("shear_x0", lode, p, s200, e_x0, REGIME_SHEAR);
      fd_row("shear_txe", lode, p, s200, e_txe, REGIME_SHEAR);
      fd_row("shear_mix", lode, p, s200, e_mix, REGIME_SHEAR);
      const double f_x0[6] = {0.08, 0.0, -0.08, 0.0, 0.0, 0.0};
      const double f_mix[6] = {0.12, -0.02, -0.08, 0.04, -0.02, 0.01};
      fd_row("failure_x0", lode, p, s200, f_x0, REGIME_FAILURE);
      fd_row("failure_mix", lode, p, s200, f_mix, REGIME_FAILURE);
      // elastic unloading from a sheared state
      HSState a;
      double C[6][6];
      return_map_3d_comp(p, s200, e_mix, a, C);
      double e_un[6];
      for (int i = 0; i < 6; ++i) e_un[i] = a.eps[i] - 0.3 * e_mix[i];
      fd_row("elastic_hs", lode, p, a, e_un, REGIME_ELASTIC);
      HSParams ps = g13_su_params(lode, true);
      if (!ps.finalize()) return 37;
      HSState ss0, sa;
      initialize_state_from_stress(ps, iso200, ss0);
      return_map_3d_comp(ps, ss0, e_mix, sa, C);
      fd_row("elastic_hss", lode, ps, sa, e_un, REGIME_ELASTIC);
      // tension from a sheared isotropic-100 state (q ~ 30): mode 0 (deviatoric unloading), 1 (shear root), 2 (failure)
      HSState s100, t0;
      initialize_state_from_stress(p, iso100, s100);
      const double e_load[6] = {2.0e-3, -1.0e-3, -1.0e-3, 0.0, 0.0, 0.0};
      return_map_3d_comp(p, s100, e_load, t0, C);
      const double ev = -4.0e-3;
      const double t_q0[6] = {t0.eps[0] + ev - 1.0e-4, t0.eps[1] + ev + 5.0e-5, t0.eps[2] + ev + 5.0e-5,
                              0.0, 0.0, 0.0};
      const double t_q1[6] = {t0.eps[0] + ev + 6.0e-4, t0.eps[1] + ev - 3.0e-4, t0.eps[2] + ev - 3.0e-4,
                              1.0e-4, 0.0, 0.0};
      const double t_q2[6] = {t0.eps[0] + ev + 0.12, t0.eps[1] + ev - 0.06, t0.eps[2] + ev - 0.06,
                              0.02, 0.0, 0.0};
      fd_row("tension_q0", lode, p, t0, t_q0, REGIME_TENSION);
      fd_row("tension_q1", lode, p, t0, t_q1, REGIME_TENSION);
      fd_row("tension_q2_nofloor", lode, p, t0, t_q2, REGIME_TENSION + 10);
      // the floor: shipped - no-floor == 1e-3 C_e exactly (to 1e-12 max|C_e|)
      HSState fa, fb;
      double Cf[6][6], Cn[6][6], Ce[6][6];
      return_map_3d_comp(p, t0, t_q2, fa, Cf, true, dflt);
      return_map_3d_comp(p, t0, t_q2, fb, Cn, true, nofloor);
      build_isotropic_elastic_tangent(p.Kur_ref, p.Gur_ref, Ce);
      double gap = 0.0, cmax = 0.0;
      for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j) {
          gap = std::max(gap, std::fabs((Cf[i][j] - Cn[i][j]) - 1.0e-3 * Ce[i][j]));
          cmax = std::max(cmax, std::fabs(Ce[i][j]));
        }
      const bool same_sig = std::memcmp(fa.sig, fb.sig, sizeof fa.sig) == 0;
      std::cerr << "G13 FLOOR " << lode << " " << gap / cmax << " " << same_sig << "\n";
      if (!(gap <= 1.0e-12 * cmax) || !same_sig) {
        std::fprintf(stderr, "FAIL [g13 floor lode %d]: gap %.3e, stress bits %d\n", lode, gap / cmax, same_sig);
        ok = false;
      }
    }
    // (37, owner decision Q1(a) 2026-12-12) the tangent at an isotropic gamma_p-virgin tension trial is the one-sided
    // limit along TXC, C_lim = (C_e - Ke m m^T) / (1 + A), A = 3 Ge c_hyp0 Theta_sig(+1) / c_gam(+1), whatever mode
    // solve_phi0_q takes. The committed state sig_n = -110 - fl(Ke dv) (a = 2^-8, dv = -3a exact) makes the exact
    // trial -110 I with no rounding anywhere, so q_tr == 0.0 (mode 0) on any IEEE platform; iso_ulp has one component
    // 1 ulp off (q_tr and mode printed: round-off decides); iso_dev = -a (1, 1, 1) + 1e-17 (1, -1/2, -1/2) has
    // 0 < q_tr <= 1e-12 (mode 1). Gates: regime 6; the ulp and dev tangents equal the exact one within 1e-12
    // max|C_exact|; all three equal C_lim within 1e-12 max|C_lim|; the stress within 1e-12 of p_cut I.
    //   G13 ISO <row> <lode> <regime> <mode> <q_tr> <rel_vs_exact> <rel_vs_limit> <stress_gap>
    //   G13 ISOC <lode> <sig_n> <36 entries of the exact tangent>   (the oracle comparison in the pytest wrapper)
    static const double I6_M[6] = {1.0, 1.0, 1.0, 0.0, 0.0, 0.0};
    for (int l = 0; l < 2; ++l) {
      const HSParams& p = pm[l];
      const int lode = p.lode_shape;
      const double a = 1.0 / 256.0, b = std::nextafter(a, 1.0);
      const double Ge = p.Gur_ref * 1.0;   // s = 1 at phi = 0
      const double Ke = (p.Kur_ref / p.Gur_ref) * Ge;
      const double dv = (-a + -a) + -a;
      const double sn = -110.0 - Ke * dv;
      const double sig_n[6] = {sn, sn, sn, 0.0, 0.0, 0.0};
      HSState s0;
      initialize_state_from_stress(p, sig_n, s0);
      double Th1 = 0.0, dTh1 = 0.0, k31 = 0.0, dk31 = 0.0, Ths1 = 0.0, dThs1 = 0.0, k11 = 0.0, dk11 = 0.0;
      double cg1 = 0.0, dcg1 = 0.0, dcs1 = 0.0;
      lode_factors_and_derivs(p, 1.0, Th1, dTh1, k31, dk31, Ths1, dThs1);
      k1_and_deriv(p, 1.0, k11, dk11);
      gamma_factor(k11, dk11, 0.0, cg1, dcg1, dcs1);
      const double A = 3.0 * Ge * (2.0 / p.Ei_ref - 2.0 / p.Eur_ref) * Ths1 / cg1;
      double Ce[6][6], Clim[6][6], lmax = 0.0;
      build_isotropic_elastic_tangent(Ke, Ge, Ce);
      for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j) {
          Clim[i][j] = (Ce[i][j] - ((i < 3 && j < 3) ? Ke : 0.0)) / (1.0 + A);
          lmax = std::max(lmax, std::fabs(Clim[i][j]));
        }
      const double p_cut = -p.sigma_t;
      const double rows_e[3][6] = {{-a, -a, -a, 0.0, 0.0, 0.0},
                                   {-b, -a, -a, 0.0, 0.0, 0.0},
                                   {-a + 1.0e-17, -a - 0.5e-17, -a - 0.5e-17, 0.0, 0.0, 0.0}};
      const char* rows_n[3] = {"iso_exact", "iso_ulp", "iso_dev"};
      // the trial as the kernel forms it from the committed state sc, and the mode solve_phi0_q takes there
      auto trial_mode = [&](const HSState& sc, const double* e, double& q_tr) -> int {
        double de[6];
        for (int i = 0; i < 6; ++i) de[i] = e[i] - sc.eps[i];
        const double dvv = de[0] + de[1] + de[2];
        const double dd[6] = {de[0] - dvv / 3.0, de[1] - dvv / 3.0, de[2] - dvv / 3.0,
                              0.5 * de[3], 0.5 * de[4], 0.5 * de[5]};
        double st[6];
        for (int i = 0; i < 6; ++i) st[i] = sc.sig[i] + Ke * dvv * I6_M[i] + 2.0 * Ge * dd[i];
        double p_tr = 0.0, x = 1.0, Th = 1.0, dq[6], dTh[6], dx[6];
        q_tr = 0.0;
        invariants_and_lode_grad(p, st, p_tr, q_tr, x, Th, dq, dTh, dx);
        double dThdx = 0.0, k3 = 0.0, dk3 = 0.0, Ths = 0.0, dThs = 0.0, k1 = 0.0, dk1 = 0.0;
        lode_factors_and_derivs(p, x, Th, dThdx, k3, dk3, Ths, dThs);
        k1_and_deriv(p, x, k1, dk1);
        double q = 0.0, dg = 0.0, sq[4];
        int mode = -1;
        solve_phi0_q(p, q_tr, Th, dThdx, k3, dk3, Ths, dThs, k1, dk1, Ge, sc.gamma_p, q, dg, sq, &mode);
        return mode;
      };
      double C_ex[6][6], emax = 0.0;
      bool row_ok = s0.gamma_p <= 1.0e-12;
      for (int r = 0; r < 3; ++r) {
        const double* e = rows_e[r];
        HSState sa;
        double C[6][6];
        const int reg = static_cast<int>(return_map_3d_comp(p, s0, e, sa, C));
        double q_tr = 0.0;
        const int mode = trial_mode(s0, e, q_tr);
        if (r == 0) {
          std::memcpy(C_ex, C, sizeof C_ex);
          for (int i = 0; i < 6; ++i)
            for (int j = 0; j < 6; ++j) emax = std::max(emax, std::fabs(C_ex[i][j]));
        }
        double gap_ex = 0.0, gap_lim = 0.0, gap_sig = 0.0;
        for (int i = 0; i < 6; ++i) {
          gap_sig = std::max(gap_sig, std::fabs(sa.sig[i] - p_cut * I6_M[i]));
          for (int j = 0; j < 6; ++j) {
            gap_ex = std::max(gap_ex, std::fabs(C[i][j] - C_ex[i][j]));
            gap_lim = std::max(gap_lim, std::fabs(C[i][j] - Clim[i][j]));
          }
        }
        const double rel_ex = gap_ex / emax, rel_lim = gap_lim / lmax;
        std::cerr << std::setprecision(6) << "G13 ISO " << rows_n[r] << " " << lode << " " << reg << " " << mode << " "
                  << q_tr << " " << rel_ex << " " << rel_lim << " " << gap_sig << "\n";
        bool built = true;   // the construction itself (not a round-off-dependent physics gate)
        if (r == 0) built = (q_tr == 0.0 && mode == 0);
        if (r == 2) built = (q_tr > 0.0 && q_tr <= 1.0e-12 && mode == 1);
        const bool good = built && reg == REGIME_TENSION && rel_ex <= 1.0e-12 && rel_lim <= 1.0e-12 &&
                          gap_sig <= 1.0e-12;
        if (!good) {
          std::fprintf(stderr, "FAIL [g13 iso %s lode %d]: regime %d mode %d q_tr %.3e built %d rel_exact %.3e "
                       "rel_limit %.3e stress %.3e\n", rows_n[r], lode, reg, mode, q_tr, built ? 1 : 0, rel_ex,
                       rel_lim, gap_sig);
          row_ok = false;
        }
      }
      std::cerr << std::setprecision(17) << "G13 ISOC " << lode << " " << sn;
      for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j) std::cerr << " " << C_ex[i][j];
      std::cerr << std::setprecision(6) << "\n";
      if (!row_ok) {
        std::fprintf(stderr, "FAIL [g13 iso lode %d]: virgin gamma_p %.3e or a gate above\n", lode, s0.gamma_p);
        ok = false;
      }
      // (37, review round 1 of G13) the gamma_p gate of the Q1(a) arm: the same three trials from a committed state
      // with gamma_p = 1e-3 (a point that sheared and unloaded to isotropic). Every q_tr <= 1e-12 leaves Phi_s far
      // below gamma_p, so q is elastic (mode 0) and the deviatoric scale is exactly 1: C_1 = C_e - Ke m m^T (p row 0
      // at the cut). Gates: regime 6, mode 0 on all three; the construction (exact q_tr == 0, dev 0 < q_tr <= 1e-12);
      // C within 1e-12 max|C_1| of C_1; C off the virgin limit C_lim by more than 1e-2 max|C_lim| (deleting the
      // arm's gamma_p test gives C_lim here); the stress within 1e-12 of p_cut I.
      //   G13 ISONV <row> <lode> <regime> <mode> <q_tr> <rel_vs_scale1> <rel_vs_virgin_limit> <stress_gap>
      //   G13 ISOCNV <lode> <sig_n> <gamma_p> <36 entries of the exact row's tangent>   (the oracle comparison)
      HSState s1 = s0;
      s1.gamma_p = 1.0e-3;
      double C1[6][6], c1max = 0.0, C_nv[6][6];
      for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j) {
          C1[i][j] = Ce[i][j] - ((i < 3 && j < 3) ? Ke : 0.0);
          c1max = std::max(c1max, std::fabs(C1[i][j]));
        }
      bool nv_ok = true;
      for (int r = 0; r < 3; ++r) {
        const double* e = rows_e[r];
        HSState sa;
        double C[6][6];
        const int reg = static_cast<int>(return_map_3d_comp(p, s1, e, sa, C));
        double q_tr = 0.0;
        const int mode = trial_mode(s1, e, q_tr);
        if (r == 0) std::memcpy(C_nv, C, sizeof C_nv);
        double gap_1 = 0.0, gap_lim = 0.0, gap_sig = 0.0;
        for (int i = 0; i < 6; ++i) {
          gap_sig = std::max(gap_sig, std::fabs(sa.sig[i] - p_cut * I6_M[i]));
          for (int j = 0; j < 6; ++j) {
            gap_1 = std::max(gap_1, std::fabs(C[i][j] - C1[i][j]));
            gap_lim = std::max(gap_lim, std::fabs(C[i][j] - Clim[i][j]));
          }
        }
        const double rel_1 = gap_1 / c1max, rel_lim = gap_lim / lmax;
        std::cerr << std::setprecision(6) << "G13 ISONV " << rows_n[r] << " " << lode << " " << reg << " " << mode
                  << " " << q_tr << " " << rel_1 << " " << rel_lim << " " << gap_sig << "\n";
        bool built = true;
        if (r == 0) built = (q_tr == 0.0);
        if (r == 2) built = (q_tr > 0.0 && q_tr <= 1.0e-12);
        const bool good = built && reg == REGIME_TENSION && mode == 0 && rel_1 <= 1.0e-12 && rel_lim > 1.0e-2 &&
                          gap_sig <= 1.0e-12;
        if (!good) {
          std::fprintf(stderr, "FAIL [g13 isonv %s lode %d]: regime %d mode %d q_tr %.3e built %d rel_scale1 %.3e "
                       "rel_virgin_limit %.3e stress %.3e\n", rows_n[r], lode, reg, mode, q_tr, built ? 1 : 0, rel_1,
                       rel_lim, gap_sig);
          nv_ok = false;
        }
      }
      std::cerr << std::setprecision(17) << "G13 ISOCNV " << lode << " " << sn << " " << s1.gamma_p;
      for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j) std::cerr << " " << C_nv[i][j];
      std::cerr << std::setprecision(6) << "\n";
      if (!nv_ok) ok = false;
    }
    std::cerr << "G13 fd_worst " << worst << "\n";
    if (!ok) return 37;
  }
  std::fprintf(stderr, "G13 OK\n");
  return 0;
}
#endif

int main() {
  for (int lode : {LODE_MC, LODE_MN}) {
    HSParams p;
    p.E50_ref    = 37000.0;
    p.Eoed_ref   = 29600.0;
    p.Eur_ref    = 90000.0;
    p.m          = 0.50;
    p.c          = 5.0;
    p.phi_deg    = 38.0;
    p.psi_deg    = 10.0;
    p.K0nc       = 0.38;
    p.lode_shape = lode;
    if (!p.finalize()) return 1;
#ifndef LADRUNO_HS_CHECK_PRE_WP268_KERNEL
    {
      // WP-282 (G22): finalize refuses c < 0 (the apex a = c cot(phi) would sit on the
      // compressive side). Exit code 20 (G22's slot of the WP-282 allocation). Prints nothing
      // to stdout. Not built when the WP-268 bit-identity lane (test_ladruno_hs_dual_cpp.py)
      // compiles this harness against the pre-WP-268 header, which accepts c < 0: that lane
      // compares the double path's stdout of the old and new builds and needs both to exit 0.
      HSParams pn = p;
      pn.c = -1.0;
      if (pn.finalize()) {
        std::fprintf(stderr, "FAIL [%s]: finalize accepted c = -1\n", lode == LODE_MC ? "mc" : "mn");
        return 20;
      }
    }
#endif

    HSState st_ocr, st_fail, st_iso, st_k0, st_fail_cap;
    const double sig_ocr[6]  = {150.0, 95.0, 65.0, 12.0, -8.0, 5.0};
    const double sig_fail[6] = {415.0, 95.0, 90.0, 12.0, -8.0, 5.0};
    const double sig_iso[6]  = {100.0, 100.0, 100.0, 0.0, 0.0, 0.0};
    const double sig_k0[6]   = {100.0, 38.0, 38.0, 0.0, 0.0, 0.0};
    initialize_state_from_stress(p, sig_ocr,  st_ocr,  15.0);
    initialize_state_from_stress(p, sig_fail, st_fail, 15.0);
    initialize_state_from_stress(p, sig_iso,  st_iso,  1.0);
    st_iso.gamma_p = 0.05;
    initialize_state_from_stress(p, sig_k0,   st_k0,   1.0);
    initialize_state_from_stress(p, sig_fail, st_fail_cap, 1.0);

    const double e_el[6]   = {-1.0e-4, 5.0e-5, 5.0e-5, -2.0e-5, 1.0e-5, -1.0e-5};
    const double e_sh[6]   = {1.2e-3, -4.0e-4, -5.0e-4, 3.0e-4, -1.0e-4, 1.0e-4};
    const double e_fl[6]   = {2.5e-2, -1.2e-2, -1.2e-2, 3.0e-3, -1.0e-3, 1.0e-3};
    const double e_cp[6]   = {2.0e-3, 1.9e-3, 1.8e-3, 1.0e-4, -5.0e-5, 5.0e-5};
    const double e_sc[6]   = {1.5e-3, 0.0, 0.0, 1.0e-4, -5.0e-5, 3.0e-5};
    const double e_fc[6]   = {2.5e-2, -9.0e-3, -9.0e-3, 3.0e-3, -1.0e-3, 1.0e-3};

    if (!check_fd_tangent(p, st_ocr,      e_el, REGIME_ELASTIC,     "elastic"))     return 2;
    if (!check_fd_tangent(p, st_ocr,      e_sh, REGIME_SHEAR,       "shear"))       return 3;
    if (!check_fd_tangent(p, st_fail,     e_fl, REGIME_FAILURE,     "failure"))     return 4;
    if (!check_fd_tangent(p, st_iso,      e_cp, REGIME_CAP,         "cap"))         return 5;
    if (!check_fd_tangent(p, st_k0,       e_sc, REGIME_SHEAR_CAP,   "shear_cap"))   return 6;
    if (!check_fd_tangent(p, st_fail_cap, e_fc, REGIME_FAILURE_CAP, "failure_cap")) return 10;
    // Purely isotropic cap loading (q_tr = 0): used to return a tangent with zero shear
    // stiffness; FD perturbs the shear strains, so a missing deviatoric block fails here.
    const double e_iso[6]  = {2.0e-3, 2.0e-3, 2.0e-3, 0.0, 0.0, 0.0};
    if (!check_fd_tangent(p, st_iso,      e_iso, REGIME_CAP,        "cap_isotropic")) return 17;

#ifndef LADRUNO_HS_CHECK_PRE_WP268_KERNEL
    // WP-285 (G07): the tension cutoff at the floored apex (p_cut = p_min - a: sigma_t >= a - p_min,
    // or c cot phi <= p_min, i.e. every c = 0 deck) goes through solve_tension_corner like the case
    // above the apex. It replaces the pre-WP-285 apex block (exit 7), which pinned sigma = p_cut I
    // for a deep isotropic trial. stderr only (the WP-268 bit-identity lane compares stdout). Exit 33.
    {
      const int rc_g07 = check_g07_floored_apex(p, st_ocr, lode);
      if (rc_g07 != 0) return rc_g07;
    }
#endif

    // Tension cutoff ABOVE the apex (default sigma_t = 0 with c > 0): p = p_cut, q kept
    // on the cone (WP-210 round 4). (i) consistent tangent in the shear-root mode;
    // (ii) no stress jump along a strain path that crosses p_tr = p_cut -- the old apex
    // collapse jumped q from ~M_c a_apex to 0 there and stalled Newton in footing BVPs.
    {
      const double e_tc[6] = {-1.3e-3, -1.0e-3, -1.1e-3, 2.0e-3, -5.0e-4, 4.0e-4};
      HSState s_t;
      double C_t[6][6];
      if (return_map_3d_comp(p, st_ocr, e_tc, s_t, C_t) != REGIME_TENSION) {
        std::fprintf(stderr, "FAIL [tension_corner]: e_tc is not in the tension regime\n");
        return 18;
      }
      const double pt = (s_t.sig[0] + s_t.sig[1] + s_t.sig[2]) / 3.0;
      const double p_cut = std::max(p.p_min - p.a_apex, -p.sigma_t);
      if (std::abs(pt - p_cut) > 1.0e-10 || !(s_t.gamma_p > st_ocr.gamma_p)) {
        std::fprintf(stderr, "FAIL [tension_corner]: p=%.6g (p_cut %.6g)\n", pt, p_cut);
        return 18;
      }
      if (!check_fd_tangent(p, st_ocr, e_tc, REGIME_TENSION, "tension_corner")) return 18;

      const int N = 4000;
      double s_prev[6] = {0, 0, 0, 0, 0, 0}, max_jump = 0.0, sum_jump = 0.0;
      int n_ten = 0;
      for (int k = 0; k <= N; ++k) {
        const double t = 1.5 * k / N;
        double e[6];
        for (int i = 0; i < 6; ++i) e[i] = t * e_tc[i];
        HSState s_k;
        double C_k[6][6];
        if (return_map_3d_comp(p, st_ocr, e, s_k, C_k) == REGIME_TENSION) ++n_ten;
        if (k > 0) {
          double d = 0.0;
          for (int i = 0; i < 6; ++i) d += (s_k.sig[i] - s_prev[i]) * (s_k.sig[i] - s_prev[i]);
          d = std::sqrt(d);
          max_jump = std::max(max_jump, d);
          sum_jump += d;
        }
        for (int i = 0; i < 6; ++i) s_prev[i] = s_k.sig[i];
      }
      const double mean_jump = sum_jump / N;
      if (n_ten == 0 || n_ten == N + 1 || max_jump > 20.0 * mean_jump) {
        std::fprintf(stderr, "FAIL [tension_continuity]: max |dsig| %.3e vs mean %.3e (%d tension pts)\n",
                     max_jump, mean_jump, n_ten);
        return 19;
      }
    }

    // 3D cap normality check at general Lode angle (theta != +/- pi/6):
    {
      HSState st_cap;
      double C_cap[6][6];
      ActiveRegime reg_cap = return_map_3d_comp(p, st_iso, e_cp, st_cap, C_cap);
      if (reg_cap != REGIME_CAP) return 13;
      double p_n = 0.0, q_n = 0.0, x_n = 1.0, Th_n = 1.0, dTh_dx_n = 0.0;
      double k3_n = 1.0 / 3.0, dk3_dx_n = 0.0, Th_sig_n = 1.0, dTh_sig_dx_n = 0.0;
      double dq_n[6], dTh_n[6], ds_dp = 0.0, ds_dq = 0.0, s_n = 1.0;
      invariants_and_lode_grad(p, st_iso.sig, p_n, q_n, x_n, Th_n, dq_n, dTh_n);
      lode_factors_and_derivs(p, x_n, Th_n, dTh_dx_n, k3_n, dk3_dx_n, Th_sig_n, dTh_sig_dx_n);
      stiffness_scale_and_derivs(p, p_n, q_n, s_n, ds_dp, ds_dq, k3_n);
      double Ke = p.Kur_ref * s_n;
      double Ge = p.Gur_ref * s_n;
      double dsig[6];
      for (int i = 0; i < 6; ++i) dsig[i] = st_cap.sig[i] - st_iso.sig[i];
      double dp = (dsig[0] + dsig[1] + dsig[2]) / 3.0;
      double deps_e[6] = {
          dp / (3.0 * Ke) + (dsig[0] - dp) / (2.0 * Ge),
          dp / (3.0 * Ke) + (dsig[1] - dp) / (2.0 * Ge),
          dp / (3.0 * Ke) + (dsig[2] - dp) / (2.0 * Ge),
          dsig[3] / Ge,
          dsig[4] / Ge,
          dsig[5] / Ge
      };
      double deps_p[6];
      for (int i = 0; i < 6; ++i) deps_p[i] = e_cp[i] - deps_e[i];
      double p_c = 0.0, q_c = 0.0, x_c = 1.0, Th_c = 1.0;
      double dq_c[6], dTh_c[6];
      invariants_and_lode_grad(p, st_cap.sig, p_c, q_c, x_c, Th_c, dq_c, dTh_c);
      double p_hat_c = p_c + p.a_apex;
      double grad_fc[6];
      for (int i = 0; i < 6; ++i) {
        double m_i = (i < 3) ? (1.0 / 3.0) : 0.0;
        grad_fc[i] = 2.0 * p_hat_c * m_i + (2.0 * q_c / (p.alpha_cap * p.alpha_cap)) * dq_c[i];
      }
      static const double w_t[6] = {1.0, 1.0, 1.0, 0.5, 0.5, 0.5};
      double dot = 0.0, np2 = 0.0, ng2 = 0.0;
      for (int i = 0; i < 6; ++i) {
        dot += w_t[i] * deps_p[i] * grad_fc[i];
        np2 += w_t[i] * deps_p[i] * deps_p[i];
        ng2 += w_t[i] * grad_fc[i] * grad_fc[i];
      }
      double cos_ang = dot / std::sqrt(np2 * ng2);
      if (std::abs(1.0 - cos_ang) > 1.0e-13) {
        std::fprintf(stderr, "FAIL [cap_normality]: 1 - cos_ang = %.3e\n", 1.0 - cos_ang);
        return 14;
      }
    }

    // HSsmall elastoplastic tangent check:
    HSParams p_hss = p;
    p_hss.E50_ref          = 30000.0;
    p_hss.Eoed_ref         = 30000.0;
    p_hss.Eur_ref          = 90000.0;
    p_hss.m                = 0.55;
    p_hss.c                = 0.0;
    p_hss.phi_deg          = 38.0;
    p_hss.psi_deg          = 8.0;
    p_hss.use_small_strain = true;
    p_hss.G0_ref           = 112500.0;
    p_hss.gamma_07         = 2.0e-4;
    p_hss.alpha_cap        = -1.0;
    p_hss.beta_cap         = -1.0;
    if (!p_hss.finalize()) return 8;

    HSState st_hss0, st_hss1, st_hss_unl, st_hss_iso;
    double C_tmp[6][6];
    initialize_state_from_stress(p_hss, sig_ocr, st_hss0, 5.0);
    const double e_pre[6]  = {2.0e-4, -1.0e-4, -1.0e-4, 1.5e-4, 0.0, 0.0};
    const double e_next[6] = {1.4e-3, -6.0e-4, -5.0e-4, 4.0e-4, -1.0e-4, 1.0e-4};
    return_map_3d_comp(p_hss, st_hss0, e_pre, st_hss1, C_tmp);
    if (!check_fd_tangent(p_hss, st_hss1, e_next, REGIME_SHEAR, "hss_shear")) return 9;

    const double e_unl[6]   = {-2.0e-4, 1.0e-4, 1.0e-4, -1.5e-4, 0.0, 0.0};
    const double e_cross[6] = {3.2e-4, -1.4e-4, -1.5e-4, 2.5e-4, -2.0e-5, 1.0e-5};
    return_map_3d_comp(p_hss, st_hss1, e_unl, st_hss_unl, C_tmp);
    if (!check_fd_tangent(p_hss, st_hss_unl, e_cross, REGIME_SHEAR, "hss_masing_cross")) return 11;

    initialize_state_from_stress(p_hss, sig_iso, st_hss_iso, 1.0);
    st_hss_iso.gamma_p = 0.05;
    if (!check_fd_tangent(p_hss, st_hss_iso, e_cp, REGIME_CAP, "hss_cap")) return 12;

    // Verify 1D fallback for failure_mode == false (REGIME_SHEAR_CAP) in solve_regime4_corner:
    {
      double Th_f = 1.0, dTh_f = 0.0, k3_f = 1.0 / 3.0, dk3_f = 0.0, Ths_f = 1.0, dThs_f = 0.0;
      lode_factors_and_derivs(p, 0.35, Th_f, dTh_f, k3_f, dk3_f, Ths_f, dThs_f);
      double k1_f = 2.0 / 3.0, dk1_f = 0.0;
      k1_and_deriv(p, 0.35, k1_f, dk1_f);
      double p_2d = 0.0, q_2d = 0.0, dg_2d = 0.0, pp_2d = 0.0, sens_2d[2][4];
      double p_1d = 0.0, q_1d = 0.0, dg_1d = 0.0, pp_1d = 0.0, sens_1d[2][4];
      bool ok2d = solve_regime4_corner(
          p, 110.0, 138.5, Th_f, dTh_f, k3_f, dk3_f, Ths_f, dThs_f, k1_f, dk1_f,
          p.Kur_ref, p.Gur_ref, st_k0.gamma_p, st_k0.p_p, st_k0.void_ratio,
          false, p_2d, q_2d, dg_2d, pp_2d, sens_2d, false);
      bool ok1d = solve_regime4_corner(
          p, 110.0, 138.5, Th_f, dTh_f, k3_f, dk3_f, Ths_f, dThs_f, k1_f, dk1_f,
          p.Kur_ref, p.Gur_ref, st_k0.gamma_p, st_k0.p_p, st_k0.void_ratio,
          false, p_1d, q_1d, dg_1d, pp_1d, sens_1d, true);
      if (!ok2d || !ok1d || std::abs(p_2d - p_1d) > 1.0e-10 || std::abs(q_2d - q_1d) > 1.0e-10) {
        std::fprintf(stderr, "FAIL [regime4_1d_fallback]: p_2d=%.12f p_1d=%.12f q_2d=%.12f q_1d=%.12f\n",
                     p_2d, p_1d, q_2d, q_1d);
        return 15;
      }

      // High-confinement / small-p_ref ULP scaling check for solve_regime4_corner:
      HSParams p_hi = p;
      p_hi.p_ref     = 0.1;
      p_hi.alpha_cap = -1.0;
      p_hi.beta_cap  = -1.0;
      if (!p_hi.finalize()) return 16;
      double p_hi2d = 0.0, q_hi2d = 0.0, dg_hi2d = 0.0, pp_hi2d = 0.0, sens_hi2d[2][4];
      double p_hi1d = 0.0, q_hi1d = 0.0, dg_hi1d = 0.0, pp_hi1d = 0.0, sens_hi1d[2][4];
      bool ok_hi2d = solve_regime4_corner(
          p_hi, 65000.0, 30000.0, Th_f, dTh_f, k3_f, dk3_f, Ths_f, dThs_f, k1_f, dk1_f,
          p_hi.Kur_ref, p_hi.Gur_ref, 1.0e-5, 50000.0, 0.65,
          false, p_hi2d, q_hi2d, dg_hi2d, pp_hi2d, sens_hi2d, false);
      bool ok_hi1d = solve_regime4_corner(
          p_hi, 65000.0, 30000.0, Th_f, dTh_f, k3_f, dk3_f, Ths_f, dThs_f, k1_f, dk1_f,
          p_hi.Kur_ref, p_hi.Gur_ref, 1.0e-5, 50000.0, 0.65,
          false, p_hi1d, q_hi1d, dg_hi1d, pp_hi1d, sens_hi1d, true);
      if (!ok_hi2d || !ok_hi1d ||
          std::abs(p_hi2d - p_hi1d) / p_hi2d > 1.0e-11 ||
          std::abs(q_hi2d - q_hi1d) / q_hi2d > 1.0e-11) {
        std::fprintf(stderr, "FAIL [regime4_hi_ulp]: ok2d=%d ok1d=%d p_2d=%.12f p_1d=%.12f\n",
                     static_cast<int>(ok_hi2d), static_cast<int>(ok_hi1d), p_hi2d, p_hi1d);
        return 17;
      }
    }

    // Emit machine-precision comparison row for Python parity test:
    HSState st_out;
    double C_out[6][6];
    ActiveRegime reg_out = return_map_3d_comp(p, st_k0, e_sc, st_out, C_out);
    std::cout << std::setprecision(17)
              << "PARITY " << lode << " " << static_cast<int>(reg_out) << " "
              << p.alpha_cap << " " << p.beta_cap << " "
              << st_out.sig[0] << " " << st_out.sig[1] << " " << st_out.sig[2] << " "
              << st_out.sig[3] << " " << st_out.sig[4] << " " << st_out.sig[5] << " "
              << st_out.gamma_p << " " << st_out.p_p << " "
              << C_out[0][0] << " " << C_out[0][1] << " " << C_out[3][3] << "\n";
  }
#ifndef LADRUNO_HS_CHECK_PRE_WP268_KERNEL
  {
    const int rc_g03 = check_g03_initialize_with_history();   // WP-282 (G03), stderr only
    if (rc_g03 != 0) return rc_g03;
    const int rc_g06 = check_g06_zero_step();                 // WP-282 (G06), stderr only
    if (rc_g06 != 0) return rc_g06;
    check_g15_qtr0v_tangent();                                 // WP-285 (G15), stderr only
    const int rc_g08 = check_g08_strain_origin();              // WP-285 (G08), stderr only
    if (rc_g08 != 0) return rc_g08;
    const int rc_g14 = check_g14_substep();                    // WP-285 (G14), stderr only
    if (rc_g14 != 0) return rc_g14;
    const int rc_tf = check_tension_floor();                   // WP-285 (G07 floor), stderr only
    if (rc_tf != 0) return rc_tf;
    const int rc_g10 = check_g10_plaxis_measure();             // WP-310 (G10), stderr only
    if (rc_g10 != 0) return rc_g10;
    const int rc_g11 = check_g11_contractancy();               // WP-310 (G11), stderr only
    if (rc_g11 != 0) return rc_g11;
    const int rc_g17 = check_g17_plastic_strain();             // WP-310 (G17), stderr only
    if (rc_g17 != 0) return rc_g17;
    const int rc_g05 = check_rankine_tension();                // WP-310 (G05), stderr only
    if (rc_g05 != 0) return rc_g05;
    const int rc_1264 = check_wp1264_failure_return();         // WP-1264, stderr only
    if (rc_1264 != 0) return rc_1264;
    const int rc_1368 = check_wp1368_tension_cut();            // WP-1368, stderr only
    if (rc_1368 != 0) return rc_1368;
    const int rc_g13 = check_g13_phi0();                       // WP-310 (G13), stderr only
    if (rc_g13 != 0) return rc_g13;
  }
#endif
  std::cout << "LADRUNO_HS_KERNEL_OK\n";
  return 0;
}
