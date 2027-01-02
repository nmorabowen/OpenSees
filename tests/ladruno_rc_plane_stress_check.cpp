// WP-1776: the plane form of LadrunoRCConcrete (LadrunoRCPlaneStressKernel.h) against the 3D law (LadrunoRCKernel.h).
//
// The reference is the 3D law evaluated at the strain across that makes the effective stress across zero, with its own
// history: no search, so a fault of the search cannot hide in it. Today's search is a second reference, for curves that do
// not end at zero stress. Prints one line per check, "ok " or "FAIL ", and exits with the number of failures.
// Run by tests/test_wp1776_rc_plane_form_cpp.py, which also plants faults in the headers.
#include "LadrunoRCPlaneStressKernel.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <string>
#include <vector>
using namespace ladruno_rc_ps;
namespace K = ladruno_rc_kernel;

static int failures = 0;
static void check(bool ok, const char* name, double value, double limit, const std::string& at = "")
{ printf("%s %s: %.2e (limit %.0e)%s%s\n", ok ? "ok" : "FAIL", name, value, limit, at.empty() ? "" : "  at ", at.c_str()); failures += !ok; }
struct Worst { double v = 0; std::string at; void add(double x, const std::string& w) { if (!(x <= v)) { v = x; at = w; } } };
struct Rnd { unsigned long long s; explicit Rnd(unsigned long long k) : s(k * 2654435761ULL + 88172645463325252ULL) { for (int i = 0; i < 9; ++i) u(); }
  double u() { s ^= s << 13; s ^= s >> 7; s ^= s << 17; return (s >> 11) * (1.0 / 9007199254740992.0); }
  double pm() { return 2 * u() - 1; } int k(int n) { return int(u() * n); } };

// ------------------------------------------------------------------------------------------------ random laws
static std::string opts;
enum End { TO_ONE_PERCENT, TO_ZERO };
// unit: stresses in MPa / unit (1 N-mm, 1e-3 kN-m, 1e-6 N-m). mm: also the options that hold only in MPa and mm.
static bool finite(const K::Backbone& b) { for (int i = 0; i < b.n; ++i) if (!std::isfinite(b.q[i])) return false; return true; }
static K::Params draw(Rnd& r, End end, double unit, bool mm)
{
  K::Params P = K::Params();
  P.Kc = 2.0 / 3; P.betaFloor = 0.1; P.betaC = 170; P.crackedNu = -1; P.crackGate = 0; P.shearRetFactor = 0.4; P.aggSize = 16; P.betaSrMin = 0.01;
  P.degKappa = 0.5; P.degSlipRef = 0.01; P.degMin = 0.1; P.implexAlpha = 1; P.tensStiffC = 200; P.tensStiffAlpha = 1; P.lchRef = 1;
  P.implexErrTol = 0.05; P.implexTimeRedLim = 0.01;
  char b[200]; opts.clear();
  auto say = [&](const char* f, double x) { snprintf(b, sizeof b, f, x); opts += b; };
  P.E = 20000 + 20000 * r.u(); P.nu = r.k(6) == 0 ? 0.0 : 0.45 * r.u();
  const double fc = 15 + 60 * r.u(), ft = fc * (0.04 + 0.12 * r.u()), E = P.E;
  double Ce[5], Cs[5], Cd[5], Te[4], Ts[4], Td[4];
  Cs[0] = 0.4 * fc; Ce[0] = Cs[0] / E; Cd[0] = 0; Cs[1] = 0.8 * fc; Ce[1] = Cs[1] / E * (1.1 + 0.6 * r.u());
  Cs[2] = fc; Ce[2] = fmax(Ce[1] + 1e-4, fc / E * (1.3 + 1.2 * r.u()));
  Ce[3] = Ce[2] + 2e-3 + 4e-3 * r.u(); Cs[3] = fc * (0.1 + 0.8 * r.u()); Ce[4] = Ce[3] + 5e-3; Cs[4] = Cs[3] * (0.05 + 0.95 * r.u());
  for (int i = 1; i < 5; ++i) Cd[i] = (1 - Cs[i] / (E * Ce[i])) * r.u();
  Te[0] = ft / E; Ts[0] = ft; Td[0] = 0;
  Te[1] = Te[0] * (2 + 4 * r.u()); Ts[1] = ft * (r.k(3) == 0 ? (mm ? 1.0 : 0.95) : 0.3 + 0.5 * r.u());         // a plateau now and then; not with mm = false, where
                                                                                             // round-off would decide which end of it is the peak
  Te[2] = Te[1] * (2 + 3 * r.u()); Ts[2] = Ts[1] * (0.2 + 0.5 * r.u()); Te[3] = Te[2] * (2 + 3 * r.u()); Ts[3] = end == TO_ZERO ? 0 : 0.01 * ft;
  const int dm = r.k(3);
  for (int i = 1; i < 4; ++i) { const double m = 1 - Ts[i] / (E * Te[i]); Td[i] = dm == 0 ? 0.0 : dm == 1 ? m : m * r.u(); }
  if (r.k(2)) { P.betaOn = true; P.betaC = 60 + 300 * r.u(); P.betaFloor = 0.05 + 0.3 * r.u(); say(" -betaC %.0f", P.betaC); if (r.k(2)) P.lublinerTCReduced = true; }
  P.Kc = 0.55 + 0.4 * r.u();
  const int ts = r.k(4);
  if (ts == 1 || ts == 2) { P.tensStiffMode = ts; P.tensStiffC = 50 + 500 * r.u(); P.tensStiffAlpha = 0.3 + r.u(); P.crackGate = 1; say(ts == 1 ? " -tensStiff vc %.0f" : " -tensStiff cm %.0f", P.tensStiffC); }
  if (r.k(4) == 0) { P.crackGate = 0; say(" -crackGate strain", 0); }
  if (r.k(3) == 0) { P.crackedNu = r.k(2) ? 0.0 : 0.49 * r.u(); say(" -crackedNu %.2f", P.crackedNu); }
  if (r.k(3) == 0) { P.crackStrain = ft / E * (0.5 + 3 * r.u()); say(" -crackStrain %.1e", P.crackStrain); }
  const int il = mm ? r.k(7) : 0;
  if (il) {
    P.interlockOn = true; P.crackSpacing = r.k(2) ? 30 + 300 * r.u() : 0; P.lch = 100; P.aggSize = 5 + 30 * r.u(); P.betaSrMin = r.k(3) == 0 ? 0.0 : 0.1 * r.u();
    if (il >= 2 && il <= 4) P.interlockCyclic = true;
    if (il == 3) { P.xcrackOn = true; P.degSlipRef = r.k(3) == 0 ? 0.0 : 1e-3 + 1e-2 * r.u(); P.degKappa = r.u(); P.degMin = 0.3 * r.u(); }
    if (il == 4) { P.shearRetMode = 1 + r.k(2); P.shearRetFactor = 0.05 + 0.9 * r.u(); }
    if (il == 5) P.shearRetMode = 3;
    if (il == 6) { P.crackShearLaw = 1; P.crackGate = 1; if (!(P.crackSpacing > 0)) P.crackSpacing = 120; }
    say(" crack shear %.0f", il);
  }
  if (il != 6 && r.k(2)) { P.implex = true; P.implexAlpha = r.k(3) == 0 ? 0.5 + r.u() : 1.0; say(" -implex %.2f", P.implexAlpha); }
  const int tm = r.k(3); P.tangentMode = tm == 1 ? 1 : tm == 2 ? 3 : 0; say(" tangent %.0f", P.tangentMode);
  const double scale = 1.0 / unit;
  P.E *= scale; for (double& x : Cs) x *= scale; for (double& x : Ts) x *= scale;
  K::buildBackbone(P.hc, P.E, Ce, Cs, Cd, 5); K::buildBackbone(P.ht, P.E, Te, Ts, Td, 4);
  K::setupParams(P);
  if (r.k(3) == 0) { const double L = 0.5 + 2 * r.u(); K::regularize(P.ht, L, 1.0, P.E); K::regularize(P.hc, L, 1.0, P.E); say(" length %.2f", L); }
  return P;
}
// A plateau at the strength and a last damage of 1 can give buildBackbone an infinite effective stress. Data::set refuses it.
static long infinite = 0;
static K::Params law(Rnd& r, End end, double unit, bool mm)
{ for (;;) { const K::Params P = draw(r, end, unit, mm); if (finite(P.ht) && finite(P.hc)) return P; ++infinite; Data D; if (!D.set(P)) { check(false, "a curve with an infinite effective stress was accepted", 0, 0); return P; } } }

// ------------------------------------------------------------------------------------------------ strain paths
struct E3 { double v[3]; };
static const char* const KIND[] = { "crush-open-crush", "open-crush-open", "equal biaxial", "pure shear", "rotating", "jumps", "hold and retrace", "crushed both ways" };
enum { KINDS = 8 };
static E3 turned(double a, double b, double th)
{ const double c = cos(th), s = sin(th); return E3{ { a * c * c + b * s * s, a * s * s + b * c * c, 2 * (a - b) * c * s } }; }
static double tri(double x, const std::vector<double>& v)
{ const double q = x * (v.size() - 1); int i = int(q); if (i >= int(v.size()) - 1) i = int(v.size()) - 2; return v[i] + (q - i) * (v[i + 1] - v[i]); }
static std::vector<E3> path(int kind, Rnd& r, int n, double top)
{
  std::vector<E3> p; const double th = r.k(3) == 0 ? 0.0 : 3.14159265358979 * r.u(), A = top * (0.3 + r.u()), side = 0.3 * r.pm();
  for (int k = 1; k <= n; ++k) { const double x = double(k) / n, h = fmin(1.0, 2 * x); E3 e;
    switch (kind) {
      case 0: { const double a = A * tri(x, { 0, -1, 0.8, -1.6 }); e = turned(a, -side * a, th); break; }
      case 1: { const double a = A * tri(x, { 0, 0.6, -1.3, 1.0, 0 }); e = turned(a, -side * a, th); break; }
      case 2: { const double a = A * tri(x, { 0, 0.3, -0.8, 0.5, -1.2 }); e = E3{ { a, a, 0 } }; break; }
      case 3: e = E3{ { 0, 0, A * tri(x, { 0, 1, -1, 1.5 }) } }; break;
      case 4: e = turned(0.5 * A * fmin(1.0, 3 * x), -0.7 * A * x, th + 4 * x); break;
      case 5: e = E3{ { A * r.pm(), A * r.pm(), 2 * A * r.pm() } }; break;
      case 6: { static const double s[5] = { 1, 1, 0.5, 1, -0.6 }; const int q = (k - 1) / 4 % 5; e = turned(-A * h * s[q], 0.5 * A * h * s[(q + 2) % 5], th); break; }
      default: e = turned(-A * h, -A * tri(x, { 0, 1, -0.6, 0.9 }), th); }
    p.push_back(e); }
  return p;
}

// ------------------------------------------------------------------------------------------------ the 3D law
static const int ID[3] = { 0, 1, 3 };
struct Solid {       // the PlaneStress view of today, or (root) the 3D law at the strain across that makes S_33 zero
  K::Params P; K::RCHist n, t; double e[6], s[6], D[6][6], err = 0; bool root = true;
  explicit Solid(const K::Params& p) : P(p) { K::histZero(n); K::histZero(t); for (double& x : e) x = 0; for (double& x : s) x = 0; }
  void condense() { const double d = D[2][2]; if (fabs(d) < 1e-300) return; double c[6], r[6]; for (int i = 0; i < 6; ++i) { c[i] = D[i][2]; r[i] = D[2][i]; }
                    for (int i = 0; i < 6; ++i) for (int j = 0; j < 6; ++j) D[i][j] -= c[i] * r[j] / d; }
  bool trial(const double x[3], double f, bool tangent)
  {
    e[0] = x[0]; e[1] = x[1]; e[3] = x[2]; e[4] = e[5] = 0; bool ok = true;
    if (!root) ok = K::condenseSigma33(P, e, n, s, D, t, P.implex, f);
    else for (int k = 0; k < 2; ++k) {
      const double nu = (P.crackedNu >= 0 && (k ? t : n).nuCracked > 0.5) ? P.crackedNu : P.nu, a = nu * P.E / ((1 + nu) * (1 - 2 * nu)), b = a + P.E / (1 + nu);
      e[2] = n.strain[2] - (n.stress_eff[2] + a * (e[0] - n.strain[0] + e[1] - n.strain[1])) / b;
      K::returnMap3DMode(P, k ? P.tangentMode : 0, e, n, s, D, t, k && tangent, 0, P.implex, f);
      if (P.crackedNu < 0 && !tangent) break;
    }
    if (tangent || !root) condense();
    return ok;
  }
  void commit()
  {
    if (P.implex) { const double a = t.dt_bar, b = t.dc_bar; K::returnMap3D(P, e, n, s, D, t, false, 0, false, 1.0); err = fmax(fabs(a - t.dt_bar), fabs(b - t.dc_bar));
                    t.xt_old = n.xt; t.xc_old = n.xc; t.eps1_old = n.eps1; }
    n = t;
  }
};
static double gap(const double a[3], const double s[6], double unit) { double m = 0; for (int i = 0; i < 3; ++i) { const double d = fabs(a[i] - s[ID[i]]) / unit; if (!(d <= m)) m = d; } return m; }
static double top(const K::Params& P, Rnd& r) { return 8 * P.ftPeak / P.E + (r.k(2) ? 4e-3 : 5e-4); }

// 1, 2. random laws: stress of trials and commits, history, error of -implex, tangents
static void randomLaws(End end, int count, int from, bool search)
{
  Worst st, cm, hi, er, across, sec, dual, sh; long n = 0, ties = 0; double refused = 0;
  for (int q = from; q < from + count; ++q) {
    Rnd r(q + 1); const int kind = q % KINDS; const K::Params P = law(r, end, 1.0, true); const double ft = P.ftPeak, x0 = ft / P.E;
    Data D; if (const char* why = D.set(P)) { check(false, why, 0, 0); return; } D.sharpSecant = false;
    State p; Solid v(P); v.root = !search; double s[3], C[9]; char w[600];
    int step = 0; std::vector<E3> been;
    auto before = [&](const double* e) { for (const E3& z : been) if (fmax(fabs(z.v[0] - e[0]), fmax(fabs(z.v[1] - e[1]), fabs(z.v[2] - e[2]))) < 1e-7 * x0) return true; return false; };
    for (const E3& x : path(kind, r, 100, top(P, r))) { ++step; const double f = P.implexAlpha * (0.2 + 1.5 * r.u());
      for (int t = 0; t < 2; ++t) { double e[3]; for (int i = 0; i < 3; ++i) e[i] = t ? x.v[i] : x.v[i] + 0.3 * (x.v[i] - p.n.eps[i]);
        refused += Law::trial(D, p, e, f, s, C); refused += !v.trial(e, f, true); ++n;
        snprintf(w, sizeof w, "law %d, %s, step %d |%s", q, KIND[kind], step, opts.c_str());
        st.add(gap(s, v.s, ft), w); if (!search) across.add(fabs(v.s[2]) / ft, w);
        Bare<double> b; bare<double>(D, p.n, e, 0, P.implex, f, b);
        if (fmin(fabs(b.S1), fabs(b.S2)) < 1e-7 * ft || b.r < 1e-7 * ft || before(e)) { ++ties; continue; }  // no derivative where a stress changes sign,
        if (!P.implex && fmin(fabs(b.loc[0] - p.n.xt), fabs(b.loc[1] - p.n.xc)) < 1e-9 * x0) { ++ties; continue; }              // nor between loading and unloading
        double d = 0; for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) { const double y = fabs(C[3 * i + j] - v.D[ID[i]][ID[j]]) / P.E; if (!(y <= d)) d = y; }
        (P.tangentMode == 3 ? dual : sec).add(d, w); }
      been.push_back(x);
      double err; refused += Law::commit(D, p, s, &err); v.commit(); cm.add(gap(s, v.s, ft), w); er.add(std::isfinite(v.n.dt_bar) ? fabs(err - v.err) : 0.0, w);
      for (int i = 0; i < 3; ++i) hi.add(fabs(p.n.seff[i] - v.n.stress_eff[ID[i]]) / ft, w);
      hi.add(fmax(fabs(p.n.xt - v.n.xt), fabs(p.n.xc - v.n.xc)) / x0, w); hi.add(fabs(p.n.tsScale - v.n.tsScale), w); hi.add(fabs(p.n.tsEmax - v.n.tsEmax) / x0, w);
      hi.add(fabs(p.n.nuCr - v.n.nuCracked) + fabs(p.n.cracked - v.n.cracked) + fabs(p.n.cracked2 - v.n.cracked2), w);
      hi.add(fmax(fabs(p.n.nx - v.n.crackC), fabs(p.n.ny - v.n.crackS)), w); hi.add(fabs(p.n.tau - v.n.tauCr) / ft, w); hi.add(fabs(p.n.slip - v.n.slipCum) / x0, w);
      if (D.needE1) hi.add(fabs(p.n.e1 - v.n.eps1) / x0, w);
      if (P.interlockOn) { sh.add(fabs(p.n.betaSr - v.n.betaSr), w); hi.add(fabs(p.n.wmax - v.n.wmax) / (x0 * D.sth), w); }
      if (std::isfinite(v.n.dt_bar)) hi.add(fmax(fabs(p.n.dt - v.n.dt_bar), fabs(p.n.dc - v.n.dc_bar)), w); } }
  const std::string head = std::string(search ? "today's search, " : "3D law at the root, ") + (end == TO_ZERO ? "curves that end at zero, " : "");
  // At the far end of a curve that ends at zero the law divides 1e-12 by a difference of two strains: 1e-5 ft is its round-off.
  const double tol = search ? 1e-6 : end == TO_ZERO ? 1e-4 : 1e-8, tolC = end == TO_ZERO ? 1e-3 : 1e-5;
  printf("%d laws, %ld trials, %ld left out of the tangents\n", count, n, ties);
  check(refused == 0, (head + "refused").c_str(), refused, 0);
  check(st.v < tol, (head + "stress of a trial / ft").c_str(), st.v, tol, st.at);
  check(cm.v < tol, (head + "stress of a commit / ft").c_str(), cm.v, tol, cm.at);
  check(hi.v < 10 * tol, (head + "history").c_str(), hi.v, 10 * tol, hi.at);
  check(er.v < tol, (head + "error of -implex").c_str(), er.v, tol, er.at);
  check(sec.v < tolC, (head + "secant / E").c_str(), sec.v, tolC, sec.at);
  check(dual.v < tolC, (head + "tangent of the dual numbers / E").c_str(), dual.v, tolC, dual.at);
  if (search) return;
  check(sh.v < tolC, (head + "crack shear carried").c_str(), sh.v, tolC, sh.at);
  check(across.v < 1e-9, (head + "stress across left by the 3D law / ft").c_str(), across.v, 1e-9, across.at);
}

// 3. a crack opened past the end of a curve that ends at zero, for many (E, ft): the curve is as a script writes it
static void endOfTheCurve()
{
  Worst past;
  for (int E = 25000; E <= 35000; E += 500) for (int f = 20; f <= 40; ++f) {
    const double ft = f / 10.0; Rnd r(1); K::Params P = law(r, TO_ZERO, 1.0, false); P.E = E; P.nu = 0.2; P.implex = false; P.tensStiffMode = 0; P.crackedNu = -1; P.tangentMode = 0;
    double Te[] = { ft / E, 3 * ft / E, 1.5e-3, 6e-3 }, Ts[] = { ft, ft, ft / 3, 0 }, Z[5] = { 0 }, Ce[] = { 12. / E, 1.1e-3, 2e-3, 6e-3, 1e-2 }, Cs[] = { 12, 25, 30, 6, 3 };
    K::buildBackbone(P.hc, P.E, Ce, Cs, Z, 5); K::buildBackbone(P.ht, P.E, Te, Ts, Z, 4); K::setupParams(P);
    Data D; D.set(P); State p; double s[3]; char w[80]; snprintf(w, sizeof w, "E %d, ft %.1f", E, ft);
    for (int k = 1; k <= 90; ++k) { const double e[3] = { 1e-4 * k, -2e-5 * k, 0 }; Law::trial(D, p, e, 1, s); if (e[0] > 6.05e-3) past.add(fabs(s[0]) / ft, w); Law::commit(D, p, s); } }
  check(past.v < 1e-6, "stress past the end of a curve that ends at zero / ft", past.v, 1e-6, past.at);
}

// 4. units: the same law and path in MPa, kPa and Pa; the plane form, and the 3D law of today with its search
static void units()
{
  for (int u = 0; u < 2; ++u) { const double unit = u ? 1e-6 : 1e-3; Worst a, b;
    for (int q = 0; q < 96; ++q) { Rnd r(q + 7001), r2(q + 7001); const K::Params P = law(r, TO_ONE_PERCENT, 1.0, false), Q = law(r2, TO_ONE_PERCENT, unit, false); const double ft = P.ftPeak;
      Data D, F; D.set(P); F.set(Q); State p, k; Solid v(P), z(Q); v.root = z.root = false; double s[3], t[3], m[6]; char w[500];
      // equal strains under -implex: a stress across of -1e-12 (the floor YTOL, in any unit) leaves the 3D law a damage of its own in compression
      const bool solid = !(q % KINDS == 2 && P.implex);
      const double A = top(P, r); int step = 0;
      for (const E3& x : path(q % KINDS, r, 80, A)) { snprintf(w, sizeof w, "law %d, %s, step %d |%s", q, KIND[q % KINDS], ++step, opts.c_str());
        Law::trial(D, p, x.v, 1, s); Law::trial(F, k, x.v, 1, t); for (double& y : t) y *= unit; for (int i = 0; i < 3; ++i) a.add(fabs(s[i] - t[i]) / ft, w);
        v.trial(x.v, 1, false); z.trial(x.v, 1, false); for (int i = 0; i < 6; ++i) m[i] = z.s[i] * unit; for (int i = 0; i < 3; ++i) s[i] = v.s[ID[i]]; if (solid) b.add(gap(s, m, ft), w);
        Law::commit(D, p, s); Law::commit(F, k, t); v.commit(); z.commit(); } }
    const std::string name = u ? "Pa against MPa, " : "kPa against MPa, ";
    check(a.v < 1e-9, (name + "plane form / ft").c_str(), a.v, 1e-9, a.at);
    check(b.v < 1e-6, (name + "3D law with its search / ft").c_str(), b.v, 1e-6, b.at); }
}

// 5. the tangent of the dual numbers against differences; the secant with the exact rotation is that tangent under -implex
static void tangents()
{
  Worst fd, sh, out; long n = 0, kinks = 0, m = 0;
  for (int q = 0; q < 960; ++q) { Rnd r(q + 31); K::Params P = law(r, TO_ONE_PERCENT, 1.0, true); P.tangentMode = 3; P.betaSrMin = 0; const double ft = P.ftPeak;
    Data D, E; D.set(P); E.set(P); E.P.tangentMode = 1; E.sharpSecant = true; State p; double s[3], C[9], c[9]; char w[500]; int step = 0;
    for (const E3& x : path(q % KINDS, r, 60, top(P, r))) { ++step; Law::trial(D, p, x.v, 1, s, C); snprintf(w, sizeof w, "law %d, %s, step %d |%s", q, KIND[q % KINDS], step, opts.c_str());
      Bare<double> b; bare<double>(D, p.n, x.v, 0, P.implex, 1, b); const bool tie = fmin(fabs(b.S1), fabs(b.S2)) < 1e-6 * ft || b.r < 1e-4 * ft;
      if (!tie && P.implex && !P.tensStiffMode && !P.interlockOn) { State z = p; double y[3]; Law::trial(E, z, x.v, 1, y, c); ++m; for (int i = 0; i < 9; ++i) sh.add(fabs(C[i] - c[i]) / P.E, w); }
      if (step % 3 == 0 && !tie) { const double h = 1e-9; double worst = 0, bend = 0;
        for (int j = 0; j < 3; ++j) { double ep[3], em[3], a[3], d[3]; for (int i = 0; i < 3; ++i) ep[i] = em[i] = x.v[i]; ep[j] += h; em[j] -= h; State z = p; Law::trial(D, z, ep, 1, a); z = p; Law::trial(D, z, em, 1, d);
          for (int i = 0; i < 3; ++i) { bend = fmax(bend, fabs(a[i] - 2 * s[i] + d[i]) / (h * P.E)); worst = fmax(worst, fabs((a[i] - d[i]) / (2 * h) - C[3 * i + j]) / P.E); } }
        if (bend < 2e-4) { ++n; fd.add(worst, w); } else ++kinks; }
      if (step % 7 == 0 && !tie && !P.implex && !P.interlockOn) {      // an outside driving strain: the two extra columns
        Drive g; g.x[0] = p.n.xt * 1.05 + 1e-5; g.x[1] = p.n.xc * 1.02 + 1e-5; State z = p; double y[3]; Law::trial(D, z, x.v, 1, y, c, &g); const double h = 1e-9; out.add((fabs(z.t.xt - g.x[0]) + fabs(z.t.xc - g.x[1])) / D.xtPeak, w);
        for (int j = 0; j < 2; ++j) { Drive gp = g, gm = g; gp.x[j] += h; gm.x[j] -= h; double a[3], d[3]; z = p; Law::trial(D, z, x.v, 1, a, 0, &gp); z = p; Law::trial(D, z, x.v, 1, d, 0, &gm);
          for (int i = 0; i < 3; ++i) if (fabs(a[i] - 2 * y[i] + d[i]) < 2e-4 * h * P.E) out.add(fabs((a[i] - d[i]) / (2 * h) - g.dsdx[2 * i + j]) / P.E, w); } }
      Law::commit(D, p, s); } }
  printf("%ld points against differences, %ld at a kink left out; %ld points of the secant with the exact rotation\n", n, kinks, m);
  check(fd.v < 1e-3 && n > 3000, "tangent of the dual numbers against differences / E", fd.v, 1e-3, fd.at);
  check(sh.v < 1e-9 && m > 1000, "secant with the exact rotation against the dual numbers, -implex / E", sh.v, 1e-9, sh.at);
  check(out.v < 1e-3, "an outside driving strain sets the damage, and its derivatives / E", out.v, 1e-3, out.at);
}

// 6. refusal, revert, commit, a copied state
static bool same(const Hist& a, const Hist& b) { return memcmp(&a, &b, sizeof a) == 0; }
static void states()
{
  double bad = 0, stress = 0, moved = 0, copies = 0, hold = 0; const double inf = HUGE_VAL;
  for (int q = 0; q < 200; ++q) { Rnd r(q + 501); const K::Params P = law(r, r.k(2) ? TO_ZERO : TO_ONE_PERCENT, 1.0, true); Data D; D.set(P); State p; double s[3], C[9], last[3] = { 0, 0, 0 }; int step = 0;
    const bool wear = P.xcrackOn && P.degSlipRef > 0;              // it acts one step later, so a second commit at the same strain moves the stress
    for (const E3& x : path(q % KINDS, r, 40, top(P, r))) { ++step; Law::trial(D, p, x.v, 1, s, C);
      if (step % 4 == 0) { const Hist was = p.n; const double v[] = { NAN, inf, -inf, 1.1 * EMAX, -1.1 * EMAX }; double e[3] = { x.v[0], x.v[1], x.v[2] }; e[r.k(3)] = v[r.k(5)];
        bad += Law::trial(D, p, e, 1, s, C) != REFUSED; for (int i = 0; i < 3; ++i) { stress += s[i] != last[i]; s[i] = 7e77; } for (double c : C) bad += !std::isfinite(c);
        bad += Law::commit(D, p, s) != REFUSED; bad += !same(was, p.n); for (int i = 0; i < 3; ++i) stress += s[i] != last[i];
        if (r.k(2)) { Law::revert(p); State z = p; for (double& y : s) y = 7e77; bad += Law::commit(D, z, s) != OK; for (int i = 0; i < 3; ++i) { stress += !(fabs(s[i] - last[i]) <= 1e-8 * P.ftPeak) && !wear; moved += !(fabs(z.n.eps[i] - was.eps[i]) == 0); } }
        bad += Law::trial(D, p, x.v, 1, s, C) != OK; }
      if (step % 5 == 0) { State z; memcpy((void*)&z, (const void*)&p, sizeof z); double a[3], b[3]; State y = p; const double e[3] = { 1.1 * x.v[0], x.v[1] + 1e-5, 0.9 * x.v[2] }; Law::commit(D, z, a); Law::commit(D, y, b); Law::trial(D, z, e, 1, a); Law::trial(D, y, e, 1, b); for (int i = 0; i < 3; ++i) copies += a[i] != b[i]; }
      for (double& y : s) y = 7e77;
      bad += Law::commit(D, p, s) != OK; for (int i = 0; i < 3; ++i) { stress += s[i] != p.n.sig[i] || fabs(s[i]) > 1e6; last[i] = s[i]; }
      if (!P.implex && !wear) { State z = p; double a[3]; Law::trial(D, z, p.n.eps, 1, a); for (int i = 0; i < 3; ++i) hold = fmax(hold, fabs(a[i] - last[i]) / P.ftPeak); } } }
  check(bad == 0, "a refused trial, and the commit after it, refuse and keep the committed state", bad, 0);
  check(stress == 0, "every commit writes the committed stress", stress, 0);
  check(moved == 0, "a commit after a revert stays at the committed strain", moved, 0);
  check(copies == 0, "a copied state goes on bit for bit", copies, 0);
  check(hold < 1e-9, "a held strain keeps its stress / ft", hold, 1e-9);
  double odd = 0; for (int q = 0; q < 3000; ++q) { Rnd r(q + 90001); const K::Params P = law(r, r.k(2) ? TO_ZERO : TO_ONE_PERCENT, q % 3 == 0 ? 1.0 : q % 3 == 1 ? 1e-3 : 1e-6, q % 3 == 0); Data D; D.set(P); State p; double s[3], C[9];
    for (int k = 0; k < 8; ++k) { double e[3]; const double a = pow(10.0, -12 + 22 * r.u()); for (double& x : e) x = a * r.pm(); if (k == 2) e[1] = e[0]; if (k == 3) e[2] = 0; odd += Law::trial(D, p, e, 1, s, C); for (double x : s) odd += !std::isfinite(x); for (double x : C) odd += !std::isfinite(x); Law::commit(D, p, s); for (double x : s) odd += !std::isfinite(x); } }
  check(odd == 0, "strains from 1e-12 to 1e10 in three units: not finite or refused", odd, 0);
  { Rnd r(3); K::Params P = law(r, TO_ONE_PERCENT, 1.0, false); P.addonPlane = 1; Data D; check(D.set(P) != 0, "-addonPlane spatial has no plane form", 0, 0); }
}

// 7. what the option changes in the 3D kernel: the product of the tangent, and where the search of a PlateFiber point starts
static void solidKernel()
{
  Worst tan; double bits = 0, tension = 0; long n = 0;
  for (int q = 0; q < 300; ++q) { Rnd r(q + 41001); K::Params P = law(r, TO_ONE_PERCENT, 1.0, true); P.tangentMode = q % 2; K::Params Q = P; Q.nativePS = true; const double A = top(P, r); K::RCHist h, t, u; K::histZero(h); char w[500]; int step = 0;
    for (const E3& x : path(q % KINDS, r, 60, A)) { ++step; double e[6] = { x.v[0], x.v[1], 0.4 * A * r.pm(), x.v[2], A * r.pm(), A * r.pm() }, s[6], y[6], D[6][6], F[6][6];
      K::returnMap3DMode(P, P.tangentMode, e, h, s, D, t, true, 0, false, 1.0); K::returnMap3DMode(Q, P.tangentMode, e, h, y, F, u, true, 0, false, 1.0); ++n;
      snprintf(w, sizeof w, "law %d, step %d |%s", q, step, opts.c_str()); bits += memcmp(s, y, sizeof s) != 0;
      double d = 0; for (int i = 0; i < 6; ++i) for (int j = 0; j < 6; ++j) { const double g = fabs(D[i][j] - F[i][j]) / P.E; if (!(g <= d)) d = g; } tan.add(d, w); h = t; } }
  check(bits == 0 && n == 18000, "3D law, stress with the option and without: not the same bits", bits, 0);
  check(tan.v < 1e-12, "3D law, tangent with the option against without / E", tan.v, 1e-12, tan.at);

  // without shear across, the start is the answer: one pass, the plane form, and the same bits from whatever the last trial left
  Worst st; double passes = 0, moved = 0; n = 0;
  for (int q = 0; q < 300; ++q) { Rnd r(q + 42001); K::Params P = law(r, TO_ONE_PERCENT, 1.0, true); P.nativePS = true; P.tangentMode = 0; const double ft = P.ftPeak; Data D; D.set(P); State p; Solid v(P); v.root = false; char w[500]; int step = 0;
    for (const E3& x : path(q % KINDS, r, 60, top(P, r))) { ++step; const double f = P.implex ? P.implexAlpha : 1.0; double s[3], e[6] = { x.v[0], x.v[1], v.e[2] + 1e-3 * r.pm(), x.v[2], 0, 0 }, y[6], T[6][6]; K::RCHist o; int it = 0;
      Law::trial(D, p, x.v, f, s); v.trial(x.v, f, false); K::condenseSigma33(P, e, v.n, y, T, o, P.implex, f, 1.0e-10, 25, &it);
      snprintf(w, sizeof w, "law %d, %s, step %d |%s", q, KIND[q % KINDS], step, opts.c_str()); moved += memcmp(y, v.s, sizeof y) != 0; st.add(gap(s, y, ft), w);
      if (o.nuCracked == v.n.nuCracked) { ++n; passes += it != 1; }          // the Poisson ratio of the step is not known before
      Law::commit(D, p, s); v.commit(); } }
  check(moved == 0, "search with the option: the answer depends on the last trial", moved, 0);
  check(passes == 0 && n > 15000, "search with the option, no shear across: more than one pass", passes, 0);
  check(st.v < 1e-8, "search with the option, no shear across, against the plane form / ft", st.v, 1e-8, st.at);

  // A point that is only compressed in its plane. A search that ends at a rest above the tensile limit gives it a tensile threshold.
  // Today's search does so when it starts next to the root, as in an element: counted, and not checked (quirk WP-1776, absolute limit).
  long today = 0, past = 0, laws = 0;
  for (int q = 0; q < 400; ++q) { Rnd r(q + 43001); K::Params P = law(r, TO_ONE_PERCENT, 1.0, false); P.implex = false; P.crackedNu = -1; P.tangentMode = 0; K::Params Q = P; Q.nativePS = true; Data D; D.set(P); State p; Solid v(P), z(Q); z.root = false; double s[3], worst = 0; ++laws;
    for (int k = 1; k <= 60; ++k) { const double a = -2.5 * P.ht.x[1] * 10 * k / 60, x[3] = { a, 0.5 * a, 0.0 }; Law::trial(D, p, x, 1, s); Law::commit(D, p, s); v.trial(x, 1, false); z.e[2] = v.e[2] + 6e-14; z.trial(x, 1, false); z.commit();
      double e[6] = { x[0], x[1], v.e[2] + 6e-14, 0, 0, 0 }, y[6], T[6][6]; K::RCHist o; K::condenseSigma33(P, e, v.n, y, T, o, false, 1); worst = fmax(worst, o.xt); v.commit(); }
    today += worst > 0; past += worst > D.xtPeak; tension += p.n.xt > 0 || z.n.xt > 0; }
  printf("pure compression, %ld laws in MPa, the search started 6e-14 off the root: without the option a tensile threshold in %ld, past the peak of the curve in %ld\n", laws, today, past);
  check(tension == 0, "pure compression: a tensile threshold in the plane form, or in the search with the option", tension, 0);
}

int main(int argc, char** argv)
{
  const int n = argc > 1 ? atoi(argv[1]) : 1;     // how many times the usual number of random laws
  randomLaws(TO_ONE_PERCENT, 480 * n, 0, false);
  randomLaws(TO_ZERO, 480 * n, 100000, false);
  randomLaws(TO_ONE_PERCENT, 120 * n, 200000, true);
  endOfTheCurve(); units(); tangents(); states(); solidKernel();
  printf("%ld curves with an infinite effective stress, refused\n", infinite);
  printf("plane form of LadrunoRCConcrete: %s (Data %zu bytes, State %zu bytes)\n", failures ? "FAIL" : "PASS", sizeof(Data), sizeof(State));
  return failures;
}
