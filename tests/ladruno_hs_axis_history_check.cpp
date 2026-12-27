// WP-323: the HSsmall strain history is measured in the axes of the strain increment.
//
//   g++ -O2 -std=c++17 -ffp-contract=off -I SRC/material/nD tests/ladruno_hs_axis_history_check.cpp
//   ./a.exe <check>          (tests/test_wp323_hssmall_axis_history_cpp.py runs it and holds the bars)
//
// The kernel used the norm of the whole history tensor before WP-323, so a strain in one direction counted in full
// against shear in every other direction. The checks:
//   loops    small shear loops after an oedometric strain ev: constant and growing amplitude against Masing's closed form
//   listing  first shear leg after ev against the published rule (numbers from Benz 2007, App. A)
//   energy   closed strain cycles in random directions: no cycle may give energy back
//   jumps    G_sec as a function of the direction of the increment: no jump
//   equal    G_sec does not depend on the mesh axes, except where two principal values of the increment are equal
//   tangent  dG_sec/deps and C_alg against Richardson central differences, random states and increments
//   partial  dG_sec/deps in the step of the first partial reversal of a virgin point
//   small    C_alg for increments of 1e-10 to 1e-7
//   noise    a volumetric step with round-off in its deviatoric part
//   first    the first step from H = 0 against the closed form
//   dump     random states for the Python mirror (tests/ladruno_hs_reference.py)
//
// loops, listing, energy, jumps, equal, noise and first call hssmall_predictor alone (stiffness scale 1, no yield surface);
// tangent and small run return_map_3d_comp. Voigt order 11 22 33 12 23 13, engineering shear, compression positive;
// E50 = Eoed = 30 MPa, Eur = 90 MPa, G0 = 112.5 MPa = 3 Gur, gamma07 = 1e-4. Every line is "NAME key=value ...".

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <random>
#include <string>
#include <vector>

#include "LadrunoHSKernel.h"

using namespace LadrunoHSKernel;

static const double kG0 = 112500.0, kG07 = 1.0e-4;

struct Inc {
  double v[6];
};

static HSParams make(double m, double c) {
  HSParams p;
  p.E50_ref = 30000.0; p.Eoed_ref = 30000.0; p.Eur_ref = 90000.0; p.m = m; p.c = c; p.phi_deg = 35.0; p.psi_deg = 5.0;
  p.nu_ur = 0.2; p.use_small_strain = true; p.G0_ref = kG0; p.gamma_07 = kG07;
  if (!p.finalize()) {
    std::puts("finalize refused");
    std::exit(1);
  }
  return p;
}

// The overlay on its own: G_sec from hssmall_predictor at s_n = 1, stress and work from it.
struct Overlay {
  HSParams p = make(0.0, 5.0);
  HSState st;
  double G = 0.0, work = 0.0;

  void step(const Inc& d) {
    double e[6], ed[3][3], H[3][3], C[6][6], dg[6], ghm = 0.0;
    for (int i = 0; i < 6; ++i) e[i] = st.eps[i] + d.v[i];
    bool virgin = true;
    hssmall_predictor(p, st, e, 1.0, G, ed, H, virgin, C, dg, &ghm);
    const double K = p.Kur_ref / p.Gur_ref * G, ev = d.v[0] + d.v[1] + d.v[2];
    for (int i = 0; i < 6; ++i) {
      const double ds = (i < 3) ? K * ev + 2.0 * G * (d.v[i] - ev / 3.0) : G * d.v[i];
      work += (st.sig[i] + 0.5 * ds) * d.v[i];
      st.sig[i] += ds;
      st.eps[i] = e[i];
    }
    std::memcpy(st.e_dev, ed, sizeof(ed));
    std::memcpy(st.H_hist, H, sizeof(H));
    st.is_virgin      = virgin;
    st.gamma_hist_max = ghm;
  }
  void go(const Inc& total, int n) {
    Inc d;
    for (int i = 0; i < 6; ++i) d.v[i] = total.v[i] / n;
    for (int k = 0; k < n; ++k) step(d);
  }
  void oedometer(double ev, int n) {
    if (ev > 0.0) go(Inc{{0.0, ev, 0.0, 0.0, 0.0, 0.0}}, n);
  }
  void shear(double g, int n) { go(Inc{{0.0, 0.0, 0.0, g, 0.0, 0.0}}, n); }
  double tau() const { return st.sig[3]; }
};

// ---- loops: constant amplitude +-1e-5 (third loop) and 24 legs of growing amplitude 1e-5 .. 1.25e-4; Masing's rule gives
// the secant of a leg of half-width a as G0 / (1 + 0.385 a / gamma07), whatever the strain before
static void loops() {
  for (double ev : {0.0, 1.0e-4, 3.0e-4, 1.0e-3, 5.0e-3}) {
    const int n = 40;
    const double a = 1.0e-5;
    Overlay q;
    q.oedometer(ev, 50);
    q.shear(a, n);
    double g_loop = 0.0;
    for (int k = 0; k < 3; ++k) {
      const double top = q.tau();
      q.shear(-2.0 * a, 2 * n);
      g_loop = (top - q.tau()) / (2.0 * a) / kG0;
      q.shear(2.0 * a, 2 * n);
    }
    Overlay r;
    r.oedometer(ev, 50);
    double x = a, worst = 0.0;
    int leg = 0;
    r.shear(x, n);
    for (int k = 2; k <= 24; ++k) {
      const double y = ((k % 2) ? 1.0 : -1.0) * a * (1.0 + 0.5 * (k - 1)), t0 = r.tau();
      r.shear(y - x, n);
      const double g = (r.tau() - t0) / (y - x) / kG0, exact = 1.0 / (1.0 + 0.385 * 0.5 * std::fabs(y - x) / kG07);
      if (std::fabs(g - exact) > std::fabs(worst)) {
        worst = g - exact;
        leg   = k;
      }
      x = y;
    }
    std::printf("LOOPS ev=%g G_loop=%.6f worst_growing=%.6f leg=%d\n", ev, g_loop, worst, leg);
  }
}

// ---- listing: secants of the first shear leg after ev
static void listing() {
  for (double ev : {1.0e-4, 3.0e-4, 1.0e-3}) {
    Overlay q;
    q.oedometer(ev, 50);
    const double t0 = q.tau(), to[3] = {1.0e-5, 1.0e-4, 1.0e-3};
    double g[3], at = 0.0;
    for (int k = 0; k < 3; ++k) {
      q.shear(to[k] - at, 100);
      at   = to[k];
      g[k] = (q.tau() - t0) / at / kG0;
    }
    std::printf("LISTING ev=%g G_1e-5=%.5f G_1e-4=%.5f G_1e-3=%.5f\n", ev, g[0], g[1], g[2]);
  }
}

static Inc deviatoric(const double a[5]) { return Inc{{a[0], a[1], -a[0] - a[1], a[2], a[3], a[4]}}; }

// ---- energy: polygons with 3 or 4 random corners (components up to 2 gamma07), 40 steps per side; the work of the sixth
// round, in units of G0 gamma07^2 (rounds one to five let the history settle)
static void energy() {
  for (double ev : {0.0, 1.0e-3})
    for (int nv : {3, 4}) {
      std::mt19937 gen(12345 + nv);
      std::uniform_real_distribution<double> U(-2.0e-4, 2.0e-4);
      int negative = 0;
      double lowest = 1.0e300;
      for (int k = 0; k < 4000; ++k) {
        double c[4][5], at[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
        for (int i = 0; i < nv; ++i) for (int j = 0; j < 5; ++j) c[i][j] = U(gen);
        Overlay q;
        q.oedometer(ev, 100);
        auto to = [&](const double* t) {
          double d[5];
          for (int j = 0; j < 5; ++j) {
            d[j]  = t[j] - at[j];
            at[j] = t[j];
          }
          q.go(deviatoric(d), 40);
        };
        to(c[0]);
        double w0 = 0.0;
        for (int round = 0; round < 6; ++round) {
          if (round == 5) w0 = q.work;
          for (int i = 1; i <= nv; ++i) to(c[i % nv]);
        }
        const double w = (q.work - w0) / (kG0 * kG07 * kG07);
        lowest = std::min(lowest, w);
        if (w < -1.0e-9) ++negative;
      }
      std::printf("ENERGY ev=%g corners=%d cycles=4000 negative=%d lowest=%.6e\n", ev, nv, negative, lowest);
    }
}

// ---- jumps: |de| = 1e-6 along a great circle of directions; a change of G_sec above 0.02 G0 between neighbours is a jump
// if it stays after 20 bisections
static int jumps_on_circle(const Overlay& q, const Inc& a, const Inc& b, double& largest) {
  auto G = [&](double t) {
    Inc d;
    for (int j = 0; j < 6; ++j) d.v[j] = 1.0e-6 * (std::cos(t) * a.v[j] + std::sin(t) * b.v[j]);
    Overlay r = q;
    r.step(d);
    return r.G / kG0;
  };
  const int M = 6283;
  int n = 0;
  double g0 = G(0.0);
  for (int i = 1; i <= M; ++i) {
    double l = 2.0 * kPi * (i - 1) / M, r = 2.0 * kPi * i / M;
    const double g1 = G(r);
    if (std::fabs(g1 - g0) > 0.02) {
      double gl = g0, gr = g1;
      for (int k = 0; k < 20; ++k) {
        const double m = 0.5 * (l + r), gm = G(m);
        if (std::fabs(gm - gl) > std::fabs(gr - gm)) {
          r  = m;
          gr = gm;
        } else {
          l  = m;
          gl = gm;
        }
      }
      if (std::fabs(gr - gl) > 0.02) {
        ++n;
        largest = std::max(largest, std::fabs(gr - gl));
      }
    }
    g0 = g1;
  }
  return n;
}

static void jumps() {
  for (int plane = 0; plane < 2; ++plane) {
    std::mt19937 gen(7);
    std::uniform_real_distribution<double> U(-3.0e-4, 3.0e-4);
    std::normal_distribution<double> N;
    auto shape = [&](const double x[5]) { return plane ? Inc{{x[0], x[1], 0.0, x[2], 0.0, 0.0}} : deviatoric(x); };
    int states = 0, total = 0;
    double largest = 0.0;
    for (int k = 0; k < 500; ++k) {
      Overlay q;
      for (int leg = 0; leg < 4; ++leg) {
        double x[5];
        for (double& y : x) y = U(gen);
        q.go(shape(x), 20);
      }
      Inc d[2];
      for (Inc& e : d) {
        double x[5], n2 = 0.0;
        for (double& y : x) y = N(gen);
        e = shape(x);
        for (double y : e.v) n2 += y * y;
        for (double& y : e.v) y /= std::sqrt(n2);
      }
      const int n = jumps_on_circle(q, d[0], d[1], largest);
      states += (n > 0) ? 1 : 0;
      total  += n;
    }
    std::printf("JUMPS set=%s states=500 with_jump=%d jumps=%d largest=%.4f\n", plane ? "plane" : "3d", states, total, largest);
  }
}

// ---- equal: the same state and increment in a turned frame (principal values of the increment at least 1 % apart); then a
// uniform vertical increment after a lateral strain, with 1e-10 of it in 32 other directions. In 3D its two horizontal
// principal values are equal: no axes are defined, the perturbation chooses them, and G_sec changes with it.
static Inc turned(const Inc& d, const double R[3][3], bool engineering) {
  static const int I[6] = {0, 1, 2, 0, 1, 0}, J[6] = {0, 1, 2, 1, 2, 2};
  const double f = engineering ? 0.5 : 1.0;
  double t[3][3];
  Inc out{};
  for (int k = 0; k < 6; ++k) t[I[k]][J[k]] = t[J[k]][I[k]] = (k < 3) ? d.v[k] : f * d.v[k];
  for (int k = 0; k < 6; ++k) {
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) out.v[k] += R[I[k]][i] * t[i][j] * R[J[k]][j];
    if (k >= 3) out.v[k] /= f;
  }
  return out;
}

static void equal() {
  std::mt19937 gen(17);
  std::uniform_real_distribution<double> U(-3.0e-4, 3.0e-4);
  std::normal_distribution<double> N;
  auto turn = [](double (&t)[3][3], const double R[3][3]) {
    double x[3][3] = {};
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j)
      for (int k = 0; k < 3; ++k) for (int l = 0; l < 3; ++l) x[i][j] += R[i][k] * t[k][l] * R[j][l];
    std::memcpy(t, x, sizeof(x));
  };
  double worst = 0.0;
  int n = 0;
  while (n < 2000) {
    Overlay q;
    for (int leg = 0; leg < 4; ++leg) {
      double x[5];
      for (double& y : x) y = U(gen);
      q.go(deviatoric(x), 20);
    }
    Inc d;
    for (double& y : d.v) y = 1.0e-6 * N(gen);
    const double ev = (d.v[0] + d.v[1] + d.v[2]) / 3.0;
    double e[3][3] = {{d.v[0] - ev, 0.5 * d.v[3], 0.5 * d.v[5]}, {0.5 * d.v[3], d.v[1] - ev, 0.5 * d.v[4]},
                      {0.5 * d.v[5], 0.5 * d.v[4], d.v[2] - ev}}, v[3], V[3][3], R[3][3], Q[3][3];
    sym_eigen_3x3(e, v, V);
    const double big = std::max({std::fabs(v[0]), std::fabs(v[1]), std::fabs(v[2])});
    if (std::min({std::fabs(v[0] - v[1]), std::fabs(v[1] - v[2]), std::fabs(v[0] - v[2])}) < 0.01 * big) continue;
    ++n;
    for (auto& row : Q) for (double& y : row) y = N(gen);       // the axes of a random symmetric tensor turn the frame
    for (int i = 0; i < 3; ++i) for (int j = 0; j < i; ++j) Q[i][j] = Q[j][i];
    sym_eigen_3x3(Q, v, R);
    Overlay t = q;
    Inc eps;
    std::copy(q.st.eps, q.st.eps + 6, eps.v);
    eps = turned(eps, R, true);
    std::copy(eps.v, eps.v + 6, t.st.eps);
    turn(t.st.e_dev, R);
    turn(t.st.H_hist, R);
    turn(t.st.e_dev_ref, R);
    q.step(d);
    t.step(turned(d, R, true));
    worst = std::max(worst, std::fabs(t.G / q.G - 1.0));
  }
  std::printf("EQUAL case=frame states=%d worst=%.3e\n", n, worst);
  for (int plane = 0; plane < 2; ++plane) {
    double lo = 1.0e300, hi = 0.0;
    for (int k = 0; k < 32; ++k) {
      const double a = 2.0 * kPi * k / 32, x = 1.0e-16 * std::cos(a), y = 1.0e-16 * std::sin(a);
      Overlay q;
      q.go(Inc{{3.0e-4, 0.0, 0.0, 0.0, 0.0, 0.0}}, 20);
      q.step(plane ? Inc{{x, 1.0e-6, 0.0, y, 0.0, 0.0}} : Inc{{x, 1.0e-6, -x, 0.0, 0.0, y}});
      lo = std::min(lo, q.G / kG0);
      hi = std::max(hi, q.G / kG0);
    }
    std::printf("EQUAL case=%s low=%.6f spread=%.6f\n", plane ? "plane" : "3d", lo, hi - lo);
  }
}

// ---- tangents
struct Spread {
  std::vector<double> v;
  double at(double q) {
    if (v.empty()) return -1.0;
    std::sort(v.begin(), v.end());
    return v[std::min(v.size() - 1, static_cast<size_t>(q * v.size()))];
  }
};

static double overlay_G(const HSParams& p, const HSState& st, const double e[6], double dg[6]) {
  double G, ed[3][3], H[3][3], C[6][6], ghm = 0.0;
  bool virgin = true;
  hssmall_predictor(p, st, e, 1.0, G, ed, H, virgin, C, dg, &ghm);
  return G;
}

// dG_sec/deps against (4 D(h/2) - D(h)) / 3 at h and h/2; the two must agree, or the state sits on a switch and is set
// aside. Relative to the largest entry, not less than 1e-3 G / |de| (smaller slopes do not matter in de (x) dG).
static bool dg_error(const HSParams& p, const HSState& st, const double e[6], double size, double& err) {
  double dg[6], tmp[6], a[6], b[6];
  const double G = overlay_G(p, st, e, dg), h = 1.0e-3 * size;
  double scale = 1.0e-3 * G / size, differ = 0.0, r1[6], r2[6];
  auto D = [&](int j, double hh) {
    std::copy(e, e + 6, a);
    std::copy(e, e + 6, b);
    a[j] += hh;
    b[j] -= hh;
    return (overlay_G(p, st, a, tmp) - overlay_G(p, st, b, tmp)) / (2.0 * hh);
  };
  for (int j = 0; j < 6; ++j) {
    const double d1 = D(j, h), d2 = D(j, 0.5 * h), d3 = D(j, 0.25 * h);
    r1[j] = (4.0 * d2 - d1) / 3.0;
    r2[j] = (4.0 * d3 - d2) / 3.0;
    scale = std::max(scale, std::fabs(r2[j]));
  }
  err = 0.0;
  for (int j = 0; j < 6; ++j) {
    differ = std::max(differ, std::fabs(r1[j] - r2[j]) / scale);
    err    = std::max(err, std::fabs(r2[j] - dg[j]) / scale);
  }
  return differ <= 1.0e-5;
}

static void tangent() {
  const HSParams p = make(0.5, 5.0);
  std::mt19937 gen(3);
  std::uniform_real_distribution<double> U(-1.0, 1.0);
  Spread eg, ec;
  int n = 0, aside_g = 0, aside_c = 0;
  for (int k = 0; k < 4000; ++k) {
    const double s0[6] = {60 + 30 * U(gen), 100 + 40 * U(gen), 60 + 30 * U(gen), 5 * U(gen), 5 * U(gen), 5 * U(gen)};
    HSState st;
    initialize_state_from_stress(p, s0, st, 1.0 + 2 * (k % 3), 0.0);
    double C[6][6];
    bool ok = true;
    for (int leg = 0; leg < 3 && ok; ++leg) {
      double d[6], e[6];
      for (double& x : d) x = 2.0e-4 * U(gen);
      for (int i = 0; i < 5 && ok; ++i) {
        for (int j = 0; j < 6; ++j) e[j] = st.eps[j] + d[j] / 5;
        HSState t;
        ok = return_map_3d_comp(p, st, e, t, C) != REGIME_REFUSED;
        if (ok) st = t;
      }
    }
    if (!ok) continue;
    ++n;
    const double size = std::pow(10.0, -6.0 + 1.25 * (U(gen) + 1.0));
    double e[6], err = 0.0;
    for (int j = 0; j < 6; ++j) e[j] = st.eps[j] + size * U(gen);
    if (dg_error(p, st, e, size, err)) eg.v.push_back(err); else ++aside_g;
    HSState t;
    const int reg = return_map_3d_comp(p, st, e, t, C);
    if (reg == REGIME_REFUSED) continue;
    double cm = 0.0, differ = 0.0, worst = 0.0;
    for (auto& row : C) for (double x : row) cm = std::max(cm, std::fabs(x));
    const double h = 1.0e-3 * size;
    for (int j = 0; j < 6 && differ < 1.0; ++j) {
      double S[3][6];
      for (int q = 0; q < 3; ++q) {
        const double hh = h / (1 << q);
        double a[6], b[6], X[6][6];
        std::copy(e, e + 6, a);
        std::copy(e, e + 6, b);
        a[j] += hh;
        b[j] -= hh;
        HSState ta, tb;
        if (return_map_3d_comp(p, st, a, ta, X) != reg || return_map_3d_comp(p, st, b, tb, X) != reg) differ = 1.0;
        for (int i = 0; i < 6; ++i) S[q][i] = (ta.sig[i] - tb.sig[i]) / (2.0 * hh);
      }
      for (int i = 0; i < 6; ++i) {
        const double a1 = (4.0 * S[1][i] - S[0][i]) / 3.0, a2 = (4.0 * S[2][i] - S[1][i]) / 3.0;
        differ = std::max(differ, std::fabs(a1 - a2) / cm);
        worst  = std::max(worst, std::fabs(a2 - C[i][j]) / cm);
      }
    }
    if (differ > 1.0e-6) ++aside_c; else ec.v.push_back(worst);
  }
  std::printf("TANGENT what=dG states=%d aside=%d p99=%.3e worst=%.3e\n", n, aside_g, eg.at(0.99), eg.at(1.0));
  std::printf("TANGENT what=C states=%d aside=%d p99=%.3e worst=%.3e\n", n, aside_c, ec.at(0.99), ec.at(1.0));
}

// number of axes of the increment whose history is reversed (the predictor's test)
static int reversed_axes(const HSState& st, const double e[6]) {
  static const int I[6] = {0, 1, 2, 0, 1, 0}, J[6] = {0, 1, 2, 1, 2, 2};
  const double ev = e[0] - st.eps[0] + e[1] - st.eps[1] + e[2] - st.eps[2];
  double de[3][3], v[3], V[3][3];
  for (int k = 0; k < 6; ++k) {
    const double x = e[k] - st.eps[k];
    de[I[k]][J[k]] = de[J[k]][I[k]] = (k < 3) ? x - ev / 3.0 : 0.5 * x;
  }
  sym_eigen_3x3(de, v, V);
  int n = 0;
  for (int a = 0; a < 3; ++a) {
    double h = 0.0;
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) h += V[i][a] * st.H_hist[i][j] * V[j][a];
    n += (h * v[a] < -1.0e-16) ? 1 : 0;
  }
  return n;
}

static void partial() {
  const HSParams p = make(0.5, 5.0);
  std::mt19937 gen(9);
  std::uniform_real_distribution<double> U(-1.0, 1.0);
  Spread eg;
  int n = 0, aside = 0;
  while (n < 4000) {
    const double s0[6] = {80.0, 100.0, 80.0, 0.0, 0.0, 0.0};
    HSState st;
    initialize_state_from_stress(p, s0, st, 4.0, 0.0);
    double C[6][6], d[6], e[6];
    for (double& x : d) x = 2.0e-4 * U(gen);
    bool ok = true;
    for (int i = 0; i < 5 && ok; ++i) {
      for (int j = 0; j < 6; ++j) e[j] = st.eps[j] + d[j] / 5;
      HSState t;
      ok = return_map_3d_comp(p, st, e, t, C) != REGIME_REFUSED;
      if (ok) st = t;
    }
    if (!ok || !st.is_virgin) continue;
    const double size = std::pow(10.0, -6.0 + 1.25 * (U(gen) + 1.0));
    for (int j = 0; j < 6; ++j) e[j] = st.eps[j] + size * U(gen);
    const int r = reversed_axes(st, e);
    if (r == 0 || r == 3) continue;
    ++n;
    double err = 0.0;
    if (dg_error(p, st, e, size, err)) eg.v.push_back(err); else ++aside;
  }
  std::printf("PARTIAL states=%d aside=%d p99=%.3e worst=%.3e\n", n, aside, eg.at(0.99), eg.at(1.0));
}

// ---- small: K0 state, oedometric strain 1e-3 to 1e-2, two shear loops, then a shear step of 1e-10 to 1e-7 with 1e-4 to 1
// of it in the other components
static void small() {
  const HSParams p = make(0.5, 40.0);
  std::mt19937 gen(5);
  std::uniform_real_distribution<double> U(-1.0, 1.0);
  Spread ec;
  int aside = 0;
  for (int k = 0; k < 2000; ++k) {
    HSState st;
    const double s0[6] = {p.K0nc * 100.0, 100.0, p.K0nc * 100.0, 0.0, 0.0, 0.0};
    initialize_state_with_history(p, s0, st, ocr_path_for_route(p.ocr_path, true));
    double C[6][6];
    auto add = [&](double y, double s) {
      double e[6];
      std::copy(st.eps, st.eps + 6, e);
      e[1] += y;
      e[3] += s;
      HSState t;
      return_map_3d_comp(p, st, e, t, C);
      st = t;
    };
    const double ev = std::pow(10.0, -3.0 + 0.5 * (U(gen) + 1.0));
    for (int i = 0; i < 20; ++i) add(ev / 20, 0.0);
    for (int s : {1, -2, 2, -1}) for (int i = 0; i < 5; ++i) add(0.0, s * 2.0e-5 / 5);
    const double size = std::pow(10.0, -10.0 + 1.5 * (U(gen) + 1.0)), other = std::pow(10.0, -4.0 + 2.0 * (U(gen) + 1.0));
    double e[6], dmin = 1.0e9;
    for (int j = 0; j < 6; ++j) {
      const double d = size * ((j == 3) ? 1.0 : other * U(gen));
      dmin = std::min(dmin, std::fabs(d));
      e[j] = st.eps[j] + d;
    }
    HSState t;
    const int reg = return_map_3d_comp(p, st, e, t, C);
    double cm = 0.0, differ = 0.0, worst = 0.0;
    for (auto& row : C) for (double x : row) cm = std::max(cm, std::fabs(x));
    const double h = 1.0e-2 * std::max(dmin, 0.03 * size);
    for (int j = 0; j < 6; ++j) {
      double S[2][6];
      for (int q = 0; q < 2; ++q) {
        const double hh = h / (1 << q);
        double a[6], b[6], X[6][6];
        std::copy(e, e + 6, a);
        std::copy(e, e + 6, b);
        a[j] += hh;
        b[j] -= hh;
        HSState ta, tb;
        if (return_map_3d_comp(p, st, a, ta, X) != reg || return_map_3d_comp(p, st, b, tb, X) != reg) differ = 1.0;
        for (int i = 0; i < 6; ++i) S[q][i] = (ta.sig[i] - tb.sig[i]) / (2.0 * hh);
      }
      for (int i = 0; i < 6; ++i) {
        differ = std::max(differ, std::fabs(S[0][i] - S[1][i]) / cm);
        worst  = std::max(worst, std::fabs((4.0 * S[1][i] - S[0][i]) / 3.0 - C[i][j]) / cm);
      }
    }
    // the difference quotient itself carries the round-off of the stress, about 1e-14 * 150 kPa / h
    if (differ > 1.0e-3 + 1.5e-11 / h / cm) ++aside; else ec.v.push_back(worst);
  }
  std::printf("SMALL states=2000 aside=%d p99=%.3e worst=%.3e\n", aside, ec.at(0.99), ec.at(1.0));
}

// ---- noise: after an oedometric strain and shear loops, a volumetric step of 1e-5 with a random deviatoric part r * 1e-5
static void noise() {
  for (double ev : {1.0e-4, 1.0e-3}) {   // 1e-3 leaves the norm of the history past the cut-off (Gur), 1e-4 does not
    Overlay q;
    q.oedometer(ev, 50);
    for (int s : {1, -2, 2, -2, 2}) q.shear(s * 1.0e-5, 40 * std::abs(s));
    std::mt19937 gen(11);
    std::normal_distribution<double> N;
    for (double r : {1.0e-16, 1.0e-12, 1.0e-9}) {
      double lo = 1.0e300, hi = 0.0;
      for (int k = 0; k < 40; ++k) {
        double x[5];
        for (double& y : x) y = N(gen);
        Inc d = deviatoric(x);
        double n2 = 0.0;
        for (int j = 0; j < 6; ++j) n2 += ((j < 3) ? 1.0 : 0.5) * d.v[j] * d.v[j];
        for (int j = 0; j < 6; ++j) d.v[j] = d.v[j] * r * 1.0e-5 / std::sqrt(n2) + ((j < 3) ? 1.0e-5 / 3.0 : 0.0);
        Overlay t = q;
        t.step(d);
        lo = std::min(lo, t.G / kG0);
        hi = std::max(hi, t.G / kG0);
      }
      std::printf("NOISE ev=%g r=%g low=%.6f spread=%.3e\n", ev, r, lo, hi - lo);
    }
  }
}

static void first() {
  const double c = 0.385 / kG07, cut = (std::sqrt(3.0) - 1.0) / c;
  for (const Inc& u : {Inc{{0, 0, 0, 1, 0, 0}}, Inc{{-1, 2, -1, 0, 0, 0}}, Inc{{0.3, 1.1, -0.2, 0.7, -0.4, 0.9}}})
    for (double g : {1.0e-6, 1.0e-4, 1.0e-3}) {
      Overlay q;
      Inc d;
      for (int j = 0; j < 6; ++j) d.v[j] = g * u.v[j];
      q.step(d);
      double s = 0.0;
      for (auto& row : q.st.e_dev) for (double x : row) s += 2.0 * x * x;
      const double gam = std::sqrt(s);
      const double exact = (gam <= cut) ? 1.0 / (1.0 + c * gam) : (cut / (1.0 + c * cut) + (gam - cut) / 3.0) / gam;
      std::printf("FIRST gamma=%.6e err=%.3e\n", gam, std::fabs(q.G / kG0 / exact - 1.0));
    }
}

// ---- dump: random states (not reached by a path) and increments of 1e-6 to 5e-4. Smaller increments compare the round-off
// of e_dev - e_dev_n, not the two codes.
// eps_n(6) e_dev_n(9) H_n(9) e_dev_ref(9) virgin gamma_hist_max | eps(6) | G H(9) virgin gamma_hist_max dG(6)
static void dump() {
  static const int I[6] = {0, 1, 2, 0, 1, 0}, J[6] = {0, 1, 2, 1, 2, 2};
  const HSParams p = make(0.5, 5.0);
  std::mt19937 gen(21);
  std::uniform_real_distribution<double> U(-1.0, 1.0);
  auto put = [](const double* x, int n) {
    for (int i = 0; i < n; ++i) std::printf(" %.17g", x[i]);
  };
  for (int k = 0; k < 2000; ++k) {
    HSState st;
    for (double& x : st.eps) x = 1.0e-3 * U(gen);
    const double ev = (st.eps[0] + st.eps[1] + st.eps[2]) / 3.0;
    double tr = 0.0;
    for (int i = 0; i < 6; ++i) {
      const double mag = std::pow(10.0, U(gen)), h = 1.0e-4 * U(gen) * mag, r = 2.0e-4 * U(gen);
      st.e_dev[I[i]][J[i]] = st.e_dev[J[i]][I[i]] = (i < 3) ? st.eps[i] - ev : 0.5 * st.eps[i];
      st.H_hist[I[i]][J[i]] = st.H_hist[J[i]][I[i]] = h;
      st.e_dev_ref[I[i]][J[i]] = st.e_dev_ref[J[i]][I[i]] = st.e_dev[I[i]][J[i]] - r;
      if (i < 3) tr += h;
    }
    for (int i = 0; i < 3; ++i) st.H_hist[i][i] -= tr / 3.0;
    st.is_virgin      = (k % 2) != 0;
    st.gamma_hist_max = 3.0e-4 * (1.0 + U(gen));
    const double size = std::pow(10.0, -6.0 + 1.35 * (U(gen) + 1.0));   // 1e-6 to 5e-4
    double e[6], G, ed[3][3], H[3][3], C[6][6], dg[6], ghm = 0.0;
    for (int i = 0; i < 6; ++i) e[i] = st.eps[i] + size * U(gen);
    bool virgin = true;
    hssmall_predictor(p, st, e, 1.0, G, ed, H, virgin, C, dg, &ghm);
    std::printf("STATE");
    put(st.eps, 6); put(&st.e_dev[0][0], 9); put(&st.H_hist[0][0], 9); put(&st.e_dev_ref[0][0], 9);
    std::printf(" %d", st.is_virgin ? 1 : 0);
    put(&st.gamma_hist_max, 1); put(e, 6); put(&G, 1); put(&H[0][0], 9);
    std::printf(" %d", virgin ? 1 : 0);
    put(&ghm, 1); put(dg, 6);
    std::printf("\n");
  }
}

int main(int argc, char** argv) {
  const std::string what = (argc > 1) ? argv[1] : "";
  if (what == "loops") loops();
  else if (what == "listing") listing();
  else if (what == "energy") energy();
  else if (what == "jumps") jumps();
  else if (what == "equal") equal();
  else if (what == "tangent") tangent();
  else if (what == "partial") partial();
  else if (what == "small") small();
  else if (what == "noise") noise();
  else if (what == "first") first();
  else if (what == "dump") dump();
  else {
    std::puts("usage: loops | listing | energy | jumps | equal | tangent | partial | small | noise | first | dump");
    return 2;
  }
  std::printf("DONE %s\n", what.c_str());
  return 0;
}
