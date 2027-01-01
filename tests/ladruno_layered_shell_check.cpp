// The sums of section LadrunoLayeredShell (#1765) and the two doors of the concrete kernel for a later regularization.
// Header only: no OpenSees, no library. Compiled by tests/test_ladruno_layered_shell.py; exits non-zero on a failure.
//
//   fold      the sums taken once per step are the sums over the layers, to round-off, at any strain of the step
//   tangent   the 8 x 8 matrix is dR/dE: Dual<8> through the same loops over points and bars
//   outside   the point's own driving strains, handed in, give the same bits; others are followed; a law for the width of a
//             crack counts for a crack in that direction and for no other

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <random>
#include <vector>

#include <LadrunoASDConcretePSKernel.h>
#include <LadrunoDual.h>
#include <LadrunoLayerKernel.h>

namespace PS = LadrunoASDConcretePSKernel;
namespace LL = LadrunoLayers;
typedef ladruno_dual::Dual<8> Dual8;

static int bad = 0;
static void gate(const char* name, double x, double limit)
{
  const bool ok = x <= limit;
  printf("%s %s %.2e (limit %.0e)\n", ok ? "ok" : "FAIL", name, x, limit);
  bad += !ok;
}

static const double E = 3.0e7, FT = 3.0e3, H = 0.2;

// strain and nominal stress, and the damage d: q = y / (1 - d)
static std::vector<PS::LawPoint> points(const std::vector<std::vector<double>>& p)
{
  std::vector<PS::LawPoint> r;
  for (const auto& a : p) { PS::LawPoint q; q.x = a[0]; q.y = a[1]; q.q = a[1] / (1.0 - a[2]); r.push_back(q); }
  return r;
}
static PS::Law law(const std::vector<PS::LawPoint>& p)
{
  PS::Law l;
  l.p = p.data(); l.n = static_cast<int>(p.size()); l.xtol = 1.0e-12; l.ytol = 1.0e-6;
  return l;
}

// tension softens to a tenth at `wide` strain: a narrow crack band is a long tail
static std::vector<PS::LawPoint> tension(double wide) { return points({ { 0, 0, 0 }, { 1e-4, FT, 0 }, { wide, 0.1 * FT, 0.9 } }); }
static const std::vector<PS::LawPoint> HT = tension(2e-3),
  HC = points({ { 0, 0, 0 }, { 5e-4, 15e3, 0 }, { 2e-3, 30e3, 0 }, { 1e-2, 6e3, 0.8 } });
static double nx[8], ny[8];

static PS::Params params()
{
  PS::Params P;
  P.ht = law(HT); P.hc = law(HC);
  P.set(E, 0.2, 2.0 / 3.0, 10.0, 0.0, 0.0, 45.0 * std::acos(-1.0) / 180.0);
  P.nt.n = P.nc.n = 8; P.nt.nx = P.nc.nx = nx; P.nt.ny = P.nc.ny = ny;
  P.setTiny();
  return P;
}

struct Point {
  PS::State st; PS::Secant K; double pt[9], pc[9];
  Point() { std::fill(pt, pt + 9, 0.0); std::fill(pc, pc + 9, 0.0); }
  void step(const PS::Params& P, const double* e, const PS::Outside* out = nullptr, PS::Implicit* give = nullptr)
  {
    PS::Implicit im;
    PS::implicitLaw(P, st, pt, pc, e, 1.0, im, out);
    PS::commit(P, st, pt, pc, e, im);
    if (give) *give = im;
  }
};
static bool same(const Point& a, const Point& b)
{
  const double* x = reinterpret_cast<const double*>(&a.st); const double* y = reinterpret_cast<const double*>(&b.st);
  return std::memcmp(x, y, sizeof(PS::State)) == 0 && std::memcmp(a.pt, b.pt, sizeof(a.pt)) == 0 && std::memcmp(a.pc, b.pc, sizeof(a.pc)) == 0;
}

struct Place { double z, w; };
struct Bar { double z, w, m[3]; int axis; };
static const double ES = 2.0e8;

// the layers one by one, as LayeredShell sums them
template <class T> static void walk(const std::vector<Point>& p, const std::vector<Place>& at, const std::vector<Bar>& bars, const T* e, LL::Resultants<T>& R)
{
  R.zero();
  for (std::size_t i = 0; i < p.size(); ++i) { T x[3], s[3]; LL::strainAt(e, at[i].z, x); PS::trialStress(p[i].st, p[i].K, x, s); R.add(s, at[i].w, at[i].z); }
  for (const Bar& b : bars) { T x[3]; LL::strainAt(e, b.z, x); const T s = ES * (b.m[0] * x[0] + b.m[1] * x[1] + b.m[2] * x[2]); R.addBar(s, b.w, b.z, b.axis, b.m); }
}

static void sums()
{
  const PS::Params P = params();
  std::mt19937 rng(7); std::uniform_real_distribution<double> U(-1, 1);
  double worst = 0, tangent = 0; int cracked = 0, seen = 0;
  for (int c = 0; c < 200; ++c) {
    std::vector<Point> p(4); std::vector<Place> at; std::vector<Bar> bars;
    for (int i = 0; i < 4; ++i) at.push_back({ H * (-0.45 + 0.3 * i + 0.05 * U(rng)), 0.03 + 0.02 * U(rng) });
    bars.push_back({ 0.08, 1e-3, { 1, 0, 0 }, 0 }); bars.push_back({ -0.07, 2e-3, { 0, 1, 0 }, 1 });
    const double a = U(rng); bars.push_back({ 0.05, 1e-3, { std::cos(a) * std::cos(a), std::sin(a) * std::sin(a), std::cos(a) * std::sin(a) }, -1 });
    double e[8], dir[8]; for (int i = 0; i < 8; ++i) dir[i] = (i < 3 ? 2e-3 : i < 6 ? 2e-2 : 1e-3) * U(rng);
    for (int n = 1; n <= 6; ++n) {
      for (int i = 0; i < 8; ++i) e[i] = n / 6.0 * dir[i] + 0.1 * dir[i] * U(rng);
      for (int i = 0; i < 4; ++i) { double x[3]; LL::strainAt(e, at[i].z, x); p[i].step(P, x); }
    }
    LL::Fold f; f.R0.zero(); f.K.zero(); std::copy(e, e + 6, f.En);
    for (int i = 0; i < 4; ++i) { PS::explicitSecant(P, p[i].st, 0.7, p[i].K); f.R0.add(p[i].K.s0, at[i].w, at[i].z); f.K.add(p[i].K.C, at[i].w, at[i].z); cracked += p[i].K.dt > 0.1; ++seen; }
    for (int i = 0; i < 8; ++i) e[i] += 0.3 * dir[i] * U(rng);
    LL::Resultants<double> R, S; walk(p, at, bars, e, R); f.eval(e, S);
    LL::Moduli K = f.K;
    for (const Bar& b : bars) { double x[3]; LL::strainAt(e, b.z, x); S.addBar(ES * (b.m[0] * x[0] + b.m[1] * x[1] + b.m[2] * x[2]), b.w, b.z, b.axis, b.m); K.addBar(ES, b.w, b.z, b.axis, b.m); }
    for (int i = 0; i < 3; ++i) worst = std::max(worst, std::max(std::fabs(R.N[i] - S.N[i]) / (FT * H), std::fabs(R.M[i] - S.M[i]) / (FT * H * H)));
    const double gs = 1.0e6; double k[64]; K.expand(gs, k);
    Dual8 x[8], r[8]; for (int i = 0; i < 8; ++i) x[i] = Dual8::variable(e[i], i);
    LL::Resultants<Dual8> D; walk(p, at, bars, x, D);
    for (int i = 0; i < 3; ++i) { r[i] = D.N[i]; r[i + 3] = D.M[i]; }
    r[6] = gs * x[6]; r[7] = gs * x[7];
    for (int i = 0; i < 8; ++i) for (int j = 0; j < 8; ++j) {
      const double unit = E * H * (i >= 3 && i < 6 ? H : 1.0) * (j >= 3 && j < 6 ? H : 1.0);
      tangent = std::max(tangent, std::fabs(k[i + 8 * j] - r[i].d[j]) / unit);
    }
  }
  gate("fold", worst, 1e-12);
  gate("tangent", tangent, 1e-13);
  gate("no cracked points in the sums", cracked * 4 > seen ? 0 : 1, 0);
}

// uniaxial strain e along the axis at `deg`, as in-plane strains xx yy xy
static void along(double deg, double e, double* x)
{
  const double a = deg * std::acos(-1.0) / 180.0, c = std::cos(a), s = std::sin(a);
  x[0] = e * c * c; x[1] = e * s * s; x[2] = 2 * e * c * s;
}

static void outside()
{
  const PS::Params P = params();
  std::mt19937 rng(11); std::uniform_real_distribution<double> U(-1, 1);
  int differ = 0, laws = 0;
  std::vector<PS::Law> own(9, P.ht), ownC(9, P.hc);
  for (int c = 0; c < 200; ++c) {
    Point a, b, d; double dir[3] = { 2e-3 * U(rng), 2e-3 * U(rng), 2e-3 * U(rng) };
    for (int n = 1; n <= 8; ++n) {
      double e[3]; for (int i = 0; i < 3; ++i) e[i] = dir[i] * std::sin(0.6 * n) + 2e-4 * U(rng);
      PS::Implicit own1, im; a.step(P, e, nullptr, &own1);
      const double drive[2] = { own1.xtTrial, own1.xcTrial }; PS::Outside o; o.drive = drive;
      b.step(P, e, &o, &im); differ += !same(a, b) || std::memcmp(own1.stress, im.stress, sizeof(im.stress)) != 0;
      PS::Outside l; l.lawT = own.data(); l.lawC = ownC.data();
      d.step(P, e, &l, &im); laws += !same(a, d) || std::memcmp(own1.stress, im.stress, sizeof(im.stress)) != 0;
      PS::Secant k1, k2; PS::explicitSecant(P, a.st, 0.5, k1); PS::explicitSecant(P, d.st, 0.5, k2, &own[2], &ownC[2]);
      laws += std::memcmp(&k1, &k2, sizeof(k1)) != 0;
    }
  }
  gate("own driving strain handed in, steps that differ", differ, 0);
  gate("own laws handed in, steps that differ", laws, 0);

  // a small strain of the point, a large driving strain from outside: the damage of the law there, in one step
  double e[3]; along(0, 5e-5, e);
  const double drive[2] = { 1e-3, 0.0 }; PS::Outside o; o.drive = drive;
  Point a, b; PS::Implicit ia, ib; a.step(P, e, nullptr, &ia); b.step(P, e, &o, &ib);
  const PS::Law::Value at = P.ht.at(1e-3);   // in a virgin point the damage is the loss of the secant: 1 - stress / (E strain)
  gate("no crack at its own strain", ia.dt, 1e-8);
  gate("the damage of the strain from outside", std::fabs(ib.dt - (1.0 - at.q * (1.0 - at.d) / (E * at.x))), 1e-11);
  gate("and the strain is kept", std::fabs(b.st.xt - 1e-3), 0);

  // a longer tail for cracks across the axis x only
  const std::vector<PS::LawPoint> tail = tension(8e-3);
  std::vector<PS::Law> by(9, P.ht); by[1] = law(tail);
  PS::Outside w; w.lawT = by.data();
  double stress[2][2];
  for (int q = 0; q < 2; ++q) for (int r = 0; r < 2; ++r) {
    Point p; PS::Implicit im; double x[3];
    for (int n = 1; n <= 10; ++n) { along(q ? 90 : 0, n * 1e-4, x); p.step(P, x, r ? &w : nullptr, &im); }
    stress[q][r] = im.stress[q];
  }
  gate("a wider crack across x holds more", stress[0][1] > 1.2 * stress[0][0] ? 0 : 1, 0);
  gate("and one across y does not feel it", std::fabs(stress[1][1] - stress[1][0]), 0);
}

int main()
{
  PS::Normals::fill(4, nx, ny);
  sums();
  outside();
  printf(bad ? "LAYERED SHELL CHECK: FAIL\n" : "LAYERED SHELL CHECK: PASS\n");
  return bad ? 1 : 0;
}
