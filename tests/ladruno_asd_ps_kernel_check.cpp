// WP-260s: LadrunoASDConcretePSKernel.h against the law it replaces.
//
// The reference is the production code, not a port: the real ASDConcrete3DMaterial.cpp under the real
// PlaneStressMaterial.cpp (what getCopy("PlaneStress") returns today), linked here with the real Vector and Matrix.
// A second reference, `Tight`, is the same 3D law with the out-of-plane stress iterated to round-off. The wrapper stops
// at an absolute 1e-8, so the distance between the two references is the wrapper's own error.
//
// Every history is strain-driven. A step has one to three trials at different strains (and, with the default clock,
// different time steps), then a commit. Compared: the stress and the tangent at every trial, the stress after the
// commit, the damages, and the strains of all crack planes both can reach.
//
// Some states have no unique answer: round-off decides the sign of a zero principal stress, the axes of two equal ones,
// or whether -shearRetention acts. They are run on purpose and listed apart, next to what the wrapper differs from
// itself when all strains change by 1e-13.
//
// The material around the kernel, LadrunoASDConcretePS, runs beside it in every history and has to give the same bits.
// Its copies, transfer, reverts, parameters, outputs, options and first trials from threads are checked after that.
//
//   ladruno_asd_ps_kernel_check                 the comparison; exits non-zero on a failure
//   ladruno_asd_ps_kernel_check --time N        microseconds per point and step for N points
//
// Compiled by tests/test_wp260s_asd_ps_kernel_cpp.py.

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <memory>
#include <mutex>
#include <random>
#include <string>
#include <thread>
#include <tuple>
#include <vector>

#include <Channel.h>
#include <DummyStream.h>
#include <FEM_ObjectBroker.h>
#include <ID.h>
#include <Information.h>
#include <LadrunoMaterialStatus.h>
#include <Matrix.h>
#include <NDMaterial.h>
#include <Parameter.h>
#include <Response.h>
#include <Vector.h>
#include <elementAPI.h>

#define private public   // reads the crack-plane strains and the damages; no private function is called
#define protected public
#include <ASDConcrete3DMaterial.h>
#include <LadrunoASDConcretePS.h>
#include <PlaneStressMaterial.h>
#undef private
#undef protected

#include <LadrunoASDConcretePSKernel.h>

namespace PS = LadrunoASDConcretePSKernel;

// ---------------------------------------------------------------------------------------------
// Stubs: the interpreter, the globals, and a 3x3 linear solver under LAPACK's name.
// ---------------------------------------------------------------------------------------------
static DummyStream dserr;
OPS_Stream* opserrPtr = &dserr;
double ops_Dt = 0.0;
thread_local Element* ops_TheActiveElement = 0;
bool ops_InitialStateAnalysis = false;
thread_local int ladruno_tlInRegion = 0;
thread_local long long ladruno_tlInnerStep = 0;   // WP-1677: read by PlaneStressMaterial
thread_local long long ladruno_tlLoopId = 0;
void ladruno_outputLock(void) {}
void ladruno_outputUnlock(void) {}
void ladrunoSanisandResetImplexGlobals(void) {}
void ladrunoConcrete3dResetWarningBudget(void) {}
void ladrunoManzariDafaliasResetStage(void) {}
void ladrunoAsdConcrete3DResetStorage(void);   // in ASDConcrete3DMaterial.cpp

extern "C" {
int OPS_GetNumRemainingInputArgs(void) { return 0; }
int OPS_ResetCurrentInputArg(int) { return 0; }
int OPS_GetIntInput(int*, int*) { return -1; }
int OPS_GetDoubleInput(int*, double*) { return -1; }
const char* OPS_GetString(void) { return ""; }
const char* OPS_GetStringFromAll(char*, int) { return ""; }
int OPS_SetIntOutput(int*, int*, bool) { return 0; }
int OPS_SetDoubleOutput(int*, double*, bool) { return 0; }

static int solveN(int* N, int* NRHS, double* A, int* LDA, int* piv, double* B, int* LDB, int* info)
{
  const int n = *N, lda = *LDA, ldb = *LDB;
  *info = 0;
  for (int k = 0; k < n; ++k) {
    int p = k;
    for (int i = k + 1; i < n; ++i)
      if (std::fabs(A[i + k * lda]) > std::fabs(A[p + k * lda])) p = i;
    piv[k] = p + 1;
    if (A[p + k * lda] == 0.0) { *info = k + 1; return 0; }
    if (p != k) {
      for (int j = 0; j < n; ++j) std::swap(A[k + j * lda], A[p + j * lda]);
      for (int j = 0; j < *NRHS; ++j) std::swap(B[k + j * ldb], B[p + j * ldb]);
    }
    for (int i = k + 1; i < n; ++i) {
      const double f = A[i + k * lda] /= A[k + k * lda];
      for (int j = k + 1; j < n; ++j) A[i + j * lda] -= f * A[k + j * lda];
      for (int j = 0; j < *NRHS; ++j) B[i + j * ldb] -= f * B[k + j * ldb];
    }
  }
  for (int j = 0; j < *NRHS; ++j)
    for (int i = n - 1; i >= 0; --i) {
      double s = B[i + j * ldb];
      for (int k = i + 1; k < n; ++k) s -= A[i + k * lda] * B[k + j * ldb];
      B[i + j * ldb] = s / A[i + i * lda];
    }
  return 0;
}
#ifdef _WIN32
int DGESV(int* n, int* m, double* a, int* la, int* p, double* b, int* lb, int* i) { return solveN(n, m, a, la, p, b, lb, i); }
int DGETRF(int*, int*, double*, int*, int*, int* info) { *info = -99; return 0; }
int DGETRI(int*, double*, int*, int*, double*, int*, int* info) { *info = -99; return 0; }
#else
int dgesv_(int* n, int* m, double* a, int* la, int* p, double* b, int* lb, int* i) { return solveN(n, m, a, la, p, b, lb, i); }
int dgetrf_(int*, int*, double*, int*, int*, int* info) { *info = -99; return 0; }
int dgetri_(int*, double*, int*, int*, double*, int*, int* info) { *info = -99; return 0; }
#endif
}

// ---------------------------------------------------------------------------------------------
// The material: laws of the WP-260 wall deck (d6a), N and mm.
// ---------------------------------------------------------------------------------------------
static const double E0 = 28356.2, FT = 3.64;
static const std::vector<double> TE = { 0.0, 0.00011553, 0.00019255, 0.00439755, 0.0216028, 0.216028 };
static const std::vector<double> TS = { 0.0, 3.276, 3.64, 0.728, 0.00364, 0.00364 };
static const std::vector<double> TD = { 0.0, 0.0, 0.259259, 0.992231, 0.999992, 0.999999 };
static const std::vector<double> CE = { 0.0, 0.000641834, 0.000903853, 0.00116587, 0.00142789, 0.00168991, 0.00195193,
                                        0.00221394, 0.00247596, 0.00273798, 0.003, 0.28206, 0.28262 };
static const std::vector<double> CS = { 0.0, 18.2, 24.0932, 28.0248, 30.8124, 32.8264, 34.2723, 35.278, 35.9297,
                                        36.2886, 36.4, 7.28, 7.28 };
static const std::vector<double> CD = { 0.0, 0.0, 0.0, 0.0, 0.0283541, 0.109709, 0.184949, 0.252924, 0.314092,
                                        0.369252, 0.419201, 0.998847, 0.998849 };

struct Cfg {
  double nu = 0.2, eta = 0.0, Kc = 2.0 / 3.0, alpha = 1.0, cdf = 0.0, smooth = 45.0;
  double lchRef = 6.37755 / 150.0;   // lch is 1 here (no active element): the ratio of the wall with 150 mm shells
  int nct = 4, ncc = 4;
  bool clockStep = true;
  double sr0 = 0.0, sreps0 = 1.0e-3;
};

using ASD = ASDConcrete3DMaterial;

static ASD* makeASD(const Cfg& c, bool native = false, bool control = false, double softer = 1.0, int more = 0)
{
  std::vector<double> te(TE), ts(TS), td(TD);
  for (std::size_t i = 3; i < ts.size(); ++i) ts[i] *= softer;   // another concrete: other stresses after the peak
  for (int i = 0; i < more; ++i) {                               // and more points, at the end
    te.push_back(te.back() + 0.1);
    ts.push_back(ts.back());
    td.push_back(td.back());
  }
  ASD::HardeningLaw ht(1, ASD::HardeningLawType::Tension, E0, te, ts, td);
  ASD::HardeningLaw hc(1, ASD::HardeningLawType::Compression, E0, CE, CS, CD);
  ASD* m = new ASD(1, E0, c.nu, 0.0, c.eta, c.Kc, true, control, 0.05, 0.01, c.alpha, false, true, c.lchRef, ht, hc, c.cdf,
                   c.nct, c.ncc, c.smooth);
  m->setImplexClockStep(c.clockStep);
  m->setShearRetention(c.sr0, c.sreps0);
  m->setNativePlaneStress(native);
  return m;
}

// ---------------------------------------------------------------------------------------------
// Reference 1: the wrapper. Reference 2: the 3D law, out-of-plane stress iterated to round-off.
// ---------------------------------------------------------------------------------------------
struct Wrapper {
  PlaneStressMaterial ps;
  explicit Wrapper(const Cfg& c) : ps(1, *std::unique_ptr<ASD>(makeASD(c))) {}
  ASD& law() { return *static_cast<ASD*>(ps.theMaterial); }
  void trial(const double e[3])
  {
    static Vector v(3);
    v(0) = e[0]; v(1) = e[1]; v(2) = e[2];
    ps.setTrialStrain(v);
  }
  void stress(double s[3]) { const Vector& v = ps.getStress(); for (int i = 0; i < 3; ++i) s[i] = v(i); }
  void tangent(double C[9])
  {
    const Matrix& m = ps.getTangent();
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) C[3 * i + j] = m(i, j);
  }
  void commit() { ps.commitState(); }
};

struct Tight {
  std::unique_ptr<ASD> m;
  double o[3] = { 0.0, 0.0, 0.0 };
  explicit Tight(const Cfg& c) : m(makeASD(c)) {}
  ASD& law() { return *m; }
  static void in(double M[3][3], const Matrix& C) {
    static const int O[3] = { 2, 4, 5 };
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) M[i][j] = C(O[i], O[j]);
  }
  static void solve3(double M[3][3], double* b, int nrhs)
  {
    double A[9];
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) A[i + 3 * j] = M[i][j];
    int n = 3, piv[3], info;
    solveN(&n, &nrhs, A, &n, piv, b, &n, &info);
  }
  void trial(const double e[3])
  {
    static Vector v(6);
    for (int it = 0; it < 6; ++it) {
      v(0) = e[0]; v(1) = e[1]; v(2) = o[0]; v(3) = e[2]; v(4) = o[1]; v(5) = o[2];
      m->setTrialStrain(v);
      if (it == 5) break;
      const Vector& s = m->getStress();
      double r[3] = { s(2), s(4), s(5) }, M[3][3];
      in(M, m->getTangent());
      solve3(M, r, 1);
      for (int i = 0; i < 3; ++i) o[i] -= r[i];
    }
  }
  void stress(double s[3]) { const Vector& v = m->getStress(); s[0] = v(0); s[1] = v(1); s[2] = v(3); }
  void tangent(double C[9])
  {
    static const int I[3] = { 0, 1, 3 }, O[3] = { 2, 4, 5 };
    const Matrix& T = m->getTangent();
    double M[3][3], B[9];
    in(M, T);
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) B[i + 3 * j] = T(O[i], I[j]);
    solve3(M, B, 3);
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j) {
        double c = T(I[i], I[j]);
        for (int k = 0; k < 3; ++k) c -= T(I[i], O[k]) * B[k + 3 * j];
        C[3 * i + j] = c;
      }
  }
  void commit() { m->commitState(); }
};

// ---------------------------------------------------------------------------------------------
// The kernel, with the clock of the material around it.
// ---------------------------------------------------------------------------------------------
struct Shared {   // one per hardening law and crack-plane count: shared by all points
  std::vector<PS::LawPoint> t, c;
  std::vector<double> nx[2], ny[2];
  PS::Params P;
  double alpha = 1.0;
  bool clockStep = true;

  static PS::Law view(const ASD::HardeningLaw& h, std::vector<PS::LawPoint>& pts)
  {
    pts.clear();
    for (const auto& p : h.points()) pts.push_back(PS::LawPoint{ p.x, p.y, p.q });
    PS::Law l;
    l.p = pts.data(); l.n = static_cast<int>(pts.size()); l.xtol = h.strainTolerance(); l.ytol = h.stressTolerance();
    return l;
  }
  explicit Shared(const Cfg& c)
  {
    ASD::HardeningLaw ht(1, ASD::HardeningLawType::Tension, E0, TE, TS, TD);
    ASD::HardeningLaw hc(1, ASD::HardeningLawType::Compression, E0, CE, CS, CD);
    const double fcft = std::max(5.0, hc.computeMaxStress() / ht.computeMaxStress());
    ht.regularize(1.0, c.lchRef);   // lch = 1: no active element here
    hc.regularize(1.0, c.lchRef);
    P.set(E0, c.nu, c.Kc, fcft, c.cdf, c.eta, c.smooth * 3.14159265358979323846 / 180.0);
    P.ht = view(ht, t);
    P.hc = view(hc, this->c);
    P.setTiny();
    P.sr0 = c.sr0;
    P.sreps0 = c.sreps0;
    const int n90[2] = { c.nct, c.ncc };
    PS::Normals* N[2] = { &P.nt, &P.nc };
    for (int k = 0; k < 2; ++k)
      if (n90[k] > 0) {
        nx[k].resize(2 * n90[k]);
        ny[k].resize(2 * n90[k]);
        PS::Normals::fill(n90[k], nx[k].data(), ny[k].data());
        N[k]->n = 2 * n90[k];
        N[k]->nx = nx[k].data();
        N[k]->ny = ny[k].data();
      }
    alpha = c.alpha;
    clockStep = c.clockStep;
  }
};

struct Kernel {
  const Shared* sh;
  PS::State st;
  PS::Secant K;
  double factor = -1.0e300;       // of K
  double eps[3] = { 0.0, 0.0, 0.0 }, sig[3] = { 0.0, 0.0, 0.0 };
  double dtime = 0.0, dtimeCommit = 0.0;
  bool commitDone = false;
  PS::Implicit last;
  double planes[2][11];           // up to n90 = 5

  explicit Kernel(const Shared& s) : sh(&s) { std::memset(planes, 0, sizeof planes); }

  void trial(const double e[3])
  {
    dtime = ops_Dt;
    if (!commitDone) dtimeCommit = dtime;
    double f = 1.0;
    if (sh->clockStep) f = ladrunoAtCommittedState() ? 0.0 : sh->alpha;
    else if (dtimeCommit > 0.0) f = dtime / dtimeCommit * sh->alpha;
    if (f != factor) {
      PS::explicitSecant(sh->P, st, f, K);
      factor = f;
    }
    for (int i = 0; i < 3; ++i) eps[i] = e[i];
    PS::trialStress(st, K, eps, sig);
  }
  void stress(double s[3]) const { for (int i = 0; i < 3; ++i) s[i] = sig[i]; }
  void tangent(double C[9]) const { for (int i = 0; i < 9; ++i) C[i] = K.C[i]; }
  void commit()
  {
    PS::implicitLaw(sh->P, st, planes[0], planes[1], eps, dtime, last);
    PS::commit(sh->P, st, planes[0], planes[1], eps, last);
    for (int i = 0; i < 3; ++i) sig[i] = last.stress[i];
    dtimeCommit = dtime;
    commitDone = true;
    factor = -1.0e300;            // K.C stays: after a commit the wrapper reports the tangent of the last trial
  }
};

// ---------------------------------------------------------------------------------------------
// The material around the kernel, as ASDConcrete3D::getCopy("PlaneStress") makes it with -nativePlaneStress.
// ---------------------------------------------------------------------------------------------
struct Native {
  std::unique_ptr<NDMaterial> m;
  explicit Native(const Cfg& c) : m(std::unique_ptr<ASD>(makeASD(c, true))->getCopy("PlaneStress")) {}
  LadrunoASDConcretePS& law() { return *static_cast<LadrunoASDConcretePS*>(m.get()); }
  void trial(const double e[3])
  {
    static Vector v(3);
    v(0) = e[0]; v(1) = e[1]; v(2) = e[2];
    m->setTrialStrain(v);
  }
  void stress(double s[3]) { const Vector& v = m->getStress(); for (int i = 0; i < 3; ++i) s[i] = v(i); }
  void tangent(double C[9])
  {
    const Matrix& t = m->getTangent();
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) C[3 * i + j] = t(i, j);
  }
  void commit() { m->commitState(); }
};

// ---------------------------------------------------------------------------------------------
// Comparison
// ---------------------------------------------------------------------------------------------
struct Worst {
  double s = 0.0, C = 0.0, sc = 0.0, d = 0.0, pl = 0.0;   // trial stress, tangent, committed stress, damage, plane strain
  long n = 0, over = 0;                                   // commits, and how many were outside the limits
};
static const double LIM_S = 1.0e-6, LIM_C = 1.0e-6;       // in ft and in E

// -shearRetention acts where dt_bar > 0. In a direction without tensile damage dt_bar is 0 up to round-off, of either
// sign, so there the sign of a round-off error decides whether the term exists. Such evaluations are counted apart: the
// term changes the stress and the tangent, not the state, so the rest of the history is still compared.
static bool retentionSwitch(const Cfg& c, double dt, double dc) { return c.sr0 > 0.0 && std::fabs(dt) < 1.0e-12 && dc > 1.0e-12; }

struct Family {
  std::string name;
  Worst sw, tsw;                                          // evaluations at the retention switch
  Worst low, high;                                        // damage below 0.99, and the rest
  Worst tlow, thigh;                                      // the same against Tight
  long cases = 0, special = 0;                            // cases that met a state with no unique answer
  double tilt = 0.0;                                      // largest coupling of the plane with yz, xz in the 3D split
  double native = 0.0;                                    // the material against the kernel: the same arithmetic, so 0
  double selfS = 0.0, selfC = 0.0, selfSc = 0.0;          // the wrapper against itself with all strains times 1 + 1e-13
};

static double maxdiff(const double* a, const double* b, int n)
{
  double m = 0.0;
  for (int i = 0; i < n; ++i) {
    const double d = std::fabs(a[i] - b[i]);
    if (!(d <= m)) m = d;   // a NaN stays
  }
  return m;
}

template <class R> static double planeDiff(R& ref, const Kernel& k, const Cfg& c)
{
  double m = 0.0;
  const int n90[2] = { c.nct, c.ncc };
  const ASD::CrackPlanes* sv[2] = { &ref.law().svt_commit, &ref.law().svc_commit };
  for (int q = 0; q < 2; ++q) {
    m = std::max(m, std::fabs(sv[q]->getEquivalentStrainAtNormal(0) - k.planes[q][0]));
    const int N = 2 * n90[q];
    const int first = 1 + N * (n90[q] - 1);   // the in-plane normals: j = n90
    for (int i = 0; i < N; ++i)
      m = std::max(m, std::fabs(sv[q]->getEquivalentStrainAtNormal(first + i) - k.planes[q][1 + i]));
  }
  return m;
}

template <class R> static void compareTrial(R& ref, const Kernel& k, const Cfg& c, Worst& lo, Worst& hi, Worst& sw)
{
  double a[9], b[9];
  Worst& w = retentionSwitch(c, k.K.dt, k.K.dc) ? sw : (std::max(k.K.dt, k.K.dc) < 0.99 ? lo : hi);
  ref.stress(a); k.stress(b);
  w.s = std::max(w.s, maxdiff(a, b, 3) / FT);
  ref.tangent(a); k.tangent(b);
  w.C = std::max(w.C, maxdiff(a, b, 9) / E0);
}
template <class R> static bool compareCommit(R& ref, const Kernel& k, const Cfg& c, Worst& lo, Worst& hi, Worst& sw)
{
  double a[9], b[9];
  Worst& w = retentionSwitch(c, k.last.dt, k.last.dc) || retentionSwitch(c, k.K.dt, k.K.dc)
                 ? sw : (std::max(k.last.dt, k.last.dc) < 0.99 ? lo : hi);
  ref.stress(a); k.stress(b);
  const double ds = maxdiff(a, b, 3) / FT;
  const double dd = std::max(std::fabs(ref.law().dt_bar - k.last.dt), std::fabs(ref.law().dc_bar - k.last.dc));
  ref.tangent(a); k.tangent(b);   // the one of the last trial, in both
  const double dC = maxdiff(a, b, 9) / E0;
  w.sc = std::max(w.sc, ds);
  w.C = std::max(w.C, dC);
  w.d = std::max(w.d, dd);
  w.pl = std::max(w.pl, planeDiff(ref, k, c));
  ++w.n;
  const bool bad = !(ds <= LIM_S && dC <= LIM_C);
  if (bad) ++w.over;
  return bad;
}

static double nativeDiff(Native& n, const Kernel& k, bool committed)
{
  double a[9], b[9];
  n.stress(a); k.stress(b);
  double m = maxdiff(a, b, 3);
  n.tangent(a); k.tangent(b);
  m = std::max(m, maxdiff(a, b, 9));
  if (committed) {
    const LadrunoASDConcretePS& p = n.law();
    const double* planes = p.big.empty() ? p.small : p.big.data();
    const int nT = 1 + k.sh->P.nt.n, nC = 1 + k.sh->P.nc.n;
    m = std::max(m, maxdiff(planes, k.planes[0], nT));
    m = std::max(m, maxdiff(planes + nT, k.planes[1], nC));
    m = std::max(m, std::max(std::fabs(p.dtBar - k.last.dt), std::fabs(p.dcBar - k.last.dc)));
  }
  return m;
}

typedef std::vector<std::vector<double>> Path;   // committed strains

// One case. rng: trials that are not the committed strain, and time steps.
static void runCase(Family& F, const Cfg& c, const Path& path, std::mt19937_64& rng, double noise)
{
  std::uniform_real_distribution<double> U(-1.0, 1.0), T(0.5, 2.0);
  Shared sh(c);
  Kernel k(sh);
  Wrapper w(c), w2(c);
  Native nat(c);
  Tight t(c);
  bool special = false;
  ++F.cases;
  for (const auto& e : path) {
    const int ntr = 1 + static_cast<int>(rng() % 3);
    for (int q = 0; q < ntr; ++q) {
      double x[3] = { e[0], e[1], e[2] };
      if (q + 1 < ntr) for (int i = 0; i < 3; ++i) x[i] += noise * U(rng);
      ops_Dt = c.clockStep && c.eta == 0.0 ? 1.0 : T(rng);
      ladrunoSetTimeStands(c.clockStep && q == 0 && ntr == 3);   // an evaluation where no time passes: factor 0
      k.trial(x); w.trial(x); t.trial(x); nat.trial(x);
      F.native = std::max(F.native, nativeDiff(nat, k, false));
      const double y[3] = { x[0] * (1.0 + 1.0e-13), x[1] * (1.0 + 1.0e-13), x[2] * (1.0 + 1.0e-13) };
      w2.trial(y);
      double a[9], b[9];
      w.stress(a); w2.stress(b);
      F.selfS = std::max(F.selfS, maxdiff(a, b, 3) / FT);
      w.tangent(a); w2.tangent(b);
      F.selfC = std::max(F.selfC, maxdiff(a, b, 9) / E0);
      compareTrial(w, k, c, F.low, F.high, F.sw);
      compareTrial(t, k, c, F.tlow, F.thigh, F.tsw);
    }
    ladrunoSetTimeStands(false);
    k.commit(); w.commit(); t.commit(); w2.commit(); nat.commit();
    F.native = std::max(F.native, nativeDiff(nat, k, true));
    {
      double a[3], b[3];
      w.stress(a); w2.stress(b);
      F.selfSc = std::max(F.selfSc, maxdiff(a, b, 3) / FT);
    }
    compareCommit(w, k, c, F.low, F.high, F.sw);
    compareCommit(t, k, c, F.tlow, F.thigh, F.tsw);
    for (int i : { 0, 1, 2, 3 })
      for (int j : { 4, 5 })
        F.tilt = std::max(F.tilt, std::max(std::fabs(w.law().PT_commit(i, j)), std::fabs(w.law().PT_commit(j, i))));
    for (int i : { 0, 1, 3 })
      F.tilt = std::max(F.tilt, std::max(std::fabs(w.law().PT_commit(i, 2)), std::fabs(w.law().PT_commit(2, i))));
    // does the implicit state have a unique split?
    const double* s = k.last.seff;
    const double r = std::hypot(0.5 * (s[0] - s[1]), s[2]), m = 0.5 * (s[0] + s[1]), big = std::fabs(m) + r;
    if (big > 0.0 && (std::min(std::fabs(m + r), std::fabs(m - r)) < 1.0e-9 * big || r < 1.0e-9 * big)) special = true;
  }
  if (special) ++F.special;
}

static void print(const Family& F)
{
  std::printf("%-46s %5ld cases, %5ld special\n", F.name.c_str(), F.cases, F.special);
  const struct { const char* n; const Worst* w; } rows[6] = {
    { "wrapper, damage < 0.99", &F.low }, { "wrapper, damage >= 0.99", &F.high }, { "wrapper, retention switch", &F.sw },
    { "tight,   damage < 0.99", &F.tlow }, { "tight,   damage >= 0.99", &F.thigh }, { "tight,   retention switch", &F.tsw } };
  for (const auto& r : rows)
    if (r.w->n > 0 || r.w->s > 0.0)
      std::printf("   %-26s %7ld commits, %5ld over | ds/ft %.1e  dC/E %.1e | commit ds/ft %.1e  damage %.1e  planes %.1e\n",
                  r.n, r.w->n, r.w->over, r.w->s, r.w->C, r.w->sc, r.w->d, r.w->pl);
  std::printf("   wrapper against itself, strains times 1 + 1e-13:   ds/ft %.1e  dC/E %.1e | commit ds/ft %.1e | tilt %.1e\n",
              F.selfS, F.selfC, F.selfSc, F.tilt);
  if (F.native != 0.0) std::printf("   LadrunoASDConcretePS differs from the kernel by %.1e\n", F.native);
}

// ---------------------------------------------------------------------------------------------
// Histories
// ---------------------------------------------------------------------------------------------
static Path randomPath(std::mt19937_64& g, int steps, int turn, double size)
{
  std::normal_distribution<double> N;
  std::uniform_real_distribution<double> U(0.2, 2.0);
  double e[3] = { 0, 0, 0 }, d[3] = { 0, 0, 0 };
  Path p;
  for (int k = 0; k < steps; ++k) {
    if (k % turn == 0) for (double& x : d) x = N(g);
    const double a = size * U(g);
    for (int i = 0; i < 3; ++i) e[i] += a * d[i];
    p.push_back({ e[0], e[1], e[2] });
  }
  return p;
}
// Cycles of growing amplitude along one strain direction, tension peak pt, compression peak pc (per cycle).
static Path cyclicPath(const double dir[3], int cycles, int per, double pt, double pc, const double off[3])
{
  Path p;
  for (int c = 1; c <= cycles; ++c) {
    const double peaks[3] = { pt * c, -pc * c, 0.0 };
    double from = 0.0;
    for (double to : peaks) {
      for (int k = 1; k <= per; ++k) {
        const double a = from + (to - from) * k / per;
        p.push_back({ a * dir[0] + off[0], a * dir[1] + off[1], a * dir[2] + off[2] });
      }
      from = to;
    }
  }
  return p;
}
// Strain of a uniaxial elastic stress state of axial strain a, axis at `deg` from x.
static std::vector<double> uniaxial(double a, double deg, double nu)
{
  const double t = deg * 3.14159265358979323846 / 180.0, c = std::cos(t), s = std::sin(t);
  return { a * (c * c - nu * s * s), a * (s * s - nu * c * c), 2.0 * a * (1.0 + nu) * c * s };
}

static Cfg randomCfg(std::mt19937_64& g)
{
  std::uniform_real_distribution<double> U(0.0, 1.0);
  Cfg c;
  c.nu = 0.3 * U(g);
  c.alpha = 0.5 + 0.5 * U(g);
  c.nct = static_cast<int>(g() % 6);
  c.ncc = static_cast<int>(g() % 6);
  c.smooth = 5.0 + 60.0 * U(g);
  c.Kc = 0.55 + 0.4 * U(g);
  c.clockStep = g() % 2 == 0;
  if (g() % 2) c.cdf = U(g);
  if (g() % 2) c.eta = 0.5 * U(g);
  if (g() % 2) c.sr0 = 0.6 * U(g);
  c.lchRef = std::exp(std::log(0.03) + U(g) * std::log(6.0 / 0.03));
  return c;
}

// Against the wrapper the limits are LIM_S and LIM_C; its own tolerance is 1e-8. Against the 3D law iterated to round-off
// they are 1e-10. Evaluations at the retention switch are not judged.
static bool within(const Family& F)
{
  bool ok = F.native == 0.0;
  for (const Worst* w : { &F.low, &F.high }) ok = ok && w->over == 0 && w->s <= LIM_S && w->C <= LIM_C;
  for (const Worst* w : { &F.tlow, &F.thigh })
    ok = ok && w->over == 0 && w->s <= 1.0e-10 && w->sc <= 1.0e-10 && w->C <= 1.0e-10 && w->d <= 1.0e-10;
  return ok;
}

// ---------------------------------------------------------------------------------------------
// The material: copies, transfer, reverts, parameters, outputs, options, threads
// ---------------------------------------------------------------------------------------------
struct Pipe : public Channel {   // what is sent is received in the same order
  std::vector<ID> ids;
  std::vector<Vector> vecs;
  std::size_t ri = 0, rv = 0;
  char* addToProgram(void) { return 0; }
  int setUpConnection(void) { return 0; }
  int setNextAddress(const ChannelAddress&) { return 0; }
  ChannelAddress* getLastSendersAddress(void) { return 0; }
  int sendObj(int, MovableObject&, ChannelAddress*) { return -1; }
  int recvObj(int, MovableObject&, FEM_ObjectBroker&, ChannelAddress*) { return -1; }
  int sendMsg(int, int, const Message&, ChannelAddress*) { return -1; }
  int recvMsg(int, int, Message&, ChannelAddress*) { return -1; }
  int sendMatrix(int, int, const Matrix&, ChannelAddress*) { return -1; }
  int recvMatrix(int, int, Matrix&, ChannelAddress*) { return -1; }
  int sendVector(int, int, const Vector& v, ChannelAddress*) { vecs.push_back(v); return 0; }
  int recvVector(int, int, Vector& v, ChannelAddress*) { if (rv >= vecs.size()) return -1; v = vecs[rv++]; return 0; }
  int sendID(int, int, const ID& v, ChannelAddress*) { ids.push_back(v); return 0; }
  int recvID(int, int, ID& v, ChannelAddress*) { if (ri >= ids.size()) return -1; v = ids[ri++]; return 0; }
};

static int verdict(const char* name, bool ok, double value)
{
  std::printf("%s material: %s (%.1e)\n", ok ? "ok" : "FAIL", name, value);
  std::fflush(stdout);   // a crash later on must not hide it
  return ok ? 0 : 1;
}

static void push(NDMaterial& m, const std::vector<double>& e, double dt = 1.0)
{
  static thread_local Vector v(3);
  for (int i = 0; i < 3; ++i) v(i) = e[i];
  ops_Dt = dt;
  m.setTrialStrain(v);
}

// Largest difference in strain, stress [ft] and tangent [E] of two plane-stress materials.
static double gap(NDMaterial& a, NDMaterial& b, bool tangent = true, bool strain = true)
{
  const Vector sa(a.getStress()), sb(b.getStress()), ea(a.getStrain()), eb(b.getStrain());
  double m = 0.0;
  for (int i = 0; i < 3; ++i) m = std::max(m, std::max(std::fabs(sa(i) - sb(i)) / FT, strain ? std::fabs(ea(i) - eb(i)) : 0.0));
  if (tangent) {
    const Matrix ca(a.getTangent()), cb(b.getTangent());
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) m = std::max(m, std::fabs(ca(i, j) - cb(i, j)) / E0);
  }
  return m;
}

static bool ask(NDMaterial& m, std::vector<const char*> argv, Vector& out)
{
  DummyStream s;
  std::unique_ptr<Response> r(m.setResponse(argv.data(), static_cast<int>(argv.size()), s));
  if (!r || r->getResponse() < 0) return false;
  out = *r->getInformation().theVector;
  return true;
}

static double answerGap(NDMaterial& a, NDMaterial& b, const std::vector<const char*>& argv)
{
  Vector x, y;
  if (!ask(a, argv, x) || !ask(b, argv, y) || x.Size() != y.Size() || x.Size() == 0) return 1.0e300;
  double m = 0.0;
  for (int i = 0; i < x.Size(); ++i) m = std::max(m, std::fabs(x(i) - y(i)) / std::max(1.0, std::fabs(x(i))));
  return m;
}

static void setParam(NDMaterial& m, const char* name, double x)
{
  Parameter p(1, 0, 0, 0);
  m.setParameter(&name, 1, p);
  p.update(x);
}

static int materialChecks()
{
  int bad = 0;
  std::mt19937_64 g(260020);
  std::uniform_real_distribution<double> U(0.0, 1.0);
  typedef std::unique_ptr<NDMaterial> Mat;
  const auto native = [](const Cfg& c, bool control = false) {
    return Mat(std::unique_ptr<ASD>(makeASD(c, true, control))->getCopy("PlaneStress"));
  };
  const auto wrapper = [](const Cfg& c, bool control = false) {
    return Mat(std::unique_ptr<ASD>(makeASD(c, false, control))->getCopy("PlaneStress"));
  };

  // A copy, a copy of the copy asked by type, and a transferred point, all made in mid history, go on as the original.
  double worst = 0.0, late = 0.0;
  bool sent = true;
  FEM_ObjectBroker broker;
  for (int i = 0; i < 120; ++i) {
    const Cfg c = randomCfg(g);
    const Path p = randomPath(g, 30, 6, 6.0e-5);
    Mat m = native(c);
    const std::size_t cut = g() % 20;
    const bool afterCommit = i % 2 == 0;
    for (std::size_t k = 0; k <= cut; ++k) {
      push(*m, p[k], 0.5 + U(g));
      if (k < cut || afterCommit) m->commitState();
    }
    Pipe pipe;
    Mat a(m->getCopy()), b(a->getCopy(i % 3 ? "PlaneStress" : "PlaneStress2D")), r(new LadrunoASDConcretePS());
    sent = sent && m->sendSelf(0, pipe) == 0 && r->recvSelf(0, pipe, broker) == 0 && pipe.ri == pipe.ids.size() && pipe.rv == pipe.vecs.size();
    for (Mat* q : { &a, &b, &r }) worst = std::max(worst, gap(*m, **q));
    for (std::size_t k = cut + (afterCommit ? 1 : 0); k < p.size(); ++k) {
      const double dt = 0.5 + U(g);
      for (Mat* q : { &m, &a, &b, &r }) {
        push(**q, p[k], dt);
        if (q != &m) worst = std::max(worst, gap(*m, **q));
      }
      for (Mat* q : { &m, &a, &b, &r }) {
        (*q)->commitState();
        if (q != &m) late = std::max(late, gap(*m, **q));
      }
    }
  }
  bad += verdict("copy, copy by type and transfer in mid history", sent && worst == 0.0 && late == 0.0, std::max(worst, late));

  double discarded = 0.0;
  // Reverts. After revertToStart a point repeats its history; after revertToLastCommit the trial leaves no trace.
  worst = 0.0;
  for (int i = 0; i < 60; ++i) {
    Cfg c = randomCfg(g);
    c.sr0 = 0.0;
    const Path p = randomPath(g, 20, 6, 6.0e-5), far = randomPath(g, 20, 3, 3.0e-4);
    Mat a = native(c), b = native(c), w = wrapper(c);
    for (const auto& e : far) { push(*b, e); b->commitState(); }
    b->revertToStart();
    for (std::size_t k = 0; k < p.size(); ++k) {
      push(*b, far[k], 2.0);
      push(*w, far[k], 2.0);
      if (k > 0) {
        b->revertToLastCommit();
        w->revertToLastCommit();
        // stress and tangent are still those of the discarded trial, as in the wrapper; the strain is the committed one
        // (the wrapper returns the discarded one)
        discarded = std::max(discarded, gap(*w, *b, true, false));
        for (int q = 0; q < 3; ++q) worst = std::max(worst, std::fabs(b->getStrain()(q) - p[k - 1][q]));
      }
      push(*a, p[k]); push(*b, p[k]); push(*w, p[k]);
      worst = std::max(worst, gap(*a, *b));
      a->commitState(); b->commitState(); w->commitState();
      worst = std::max(worst, gap(*a, *b));
    }
  }
  bad += verdict("revertToStart and revertToLastCommit", worst == 0.0, worst);
  bad += verdict("stress and tangent after revertToLastCommit, against the wrapper", discarded < 1.0e-6, discarded);

  // Against the wrapper: E, v and the time increments changed by parameters, two commits in a row, -implexControl.
  double wp = 0.0, wc = 0.0;
  long flags = 0, onlyWrapper = 0, onlyNative = 0;
  for (int i = 0; i < 80; ++i) {
    Cfg c = randomCfg(g);
    c.sr0 = 0.0;
    const Path p = randomPath(g, 30, 8, 4.0e-5);
    Mat a = native(c), b = wrapper(c), x = native(c, true), y = wrapper(c, true);
    for (std::size_t k = 0; k < p.size(); ++k) {
      if (k == 8) for (Mat* q : { &a, &b }) setParam(**q, "E", 0.8 * E0);
      if (k == 12) for (Mat* q : { &a, &b }) setParam(**q, "v", 0.11);
      const double dt = 0.5 + U(g);
      if (k == 16) for (Mat* q : { &a, &b }) setParam(**q, "dTime", dt);
      if (k > 20) for (Mat* q : { &a, &b }) setParam(**q, "dTimeCommit", 0.7);
      push(*a, p[k], dt); push(*b, p[k], dt);
      if (k > 9 && k % 7 == 0) for (Mat* q : { &a, &b }) (*q)->commitState();
      wp = std::max(wp, gap(*a, *b));
      a->commitState(); b->commitState();
      wp = std::max(wp, gap(*a, *b));
      static Vector v(3);
      for (int j = 0; j < 3; ++j) v(j) = p[k][j];
      ops_Dt = dt;
      const int fx = x->setTrialStrain(v), fy = y->setTrialStrain(v);
      flags += fx < 0;
      onlyWrapper += fy < 0 && fx >= 0;   // it asks at every iterate of its out-of-plane loop, not only at the last
      onlyNative += fx < 0 && fy >= 0;
      if (fx == 0 && fy == 0) wc = std::max(wc, gap(*x, *y));
      if (fy < 0) break;   // the wrapper stops iterating here
      x->commitState(); y->commitState();
      wc = std::max(wc, gap(*x, *y));
    }
  }
  bad += verdict("parameters and repeated commits, against the wrapper", wp < 1.0e-6, wp);
  std::printf("   -implexControl: %ld refusals; %ld more by the wrapper alone, %ld by the material alone\n", flags, onlyWrapper,
              onlyNative);
  bad += verdict("-implexControl, against the wrapper", wc < 1.0e-6 && flags > 5 && onlyNative == 0, wc);

  // Outputs against the wrapper, after a commit; and the refusals.
  worst = 0.0;
  const std::vector<std::vector<const char*>> asks = {
    { "Ce" }, { "Cs" }, { "Cq" }, { "Te" }, { "Ts" }, { "Tq" }, { "damage" }, { "equivalentPlasticStrain" },
    { "equivalentTotalStrain" }, { "cw" }, { "crackPattern" }, { "crushPattern" }, { "implexError" }, { "time" },
    { "crackInfo", "1", "0", "0" }, { "crushInfo", "0.3", "-1", "0" }, { "crackInfo", "0", "0", "1" },
    { "crackStrain", "-lchRef", "2.5" }, { "crushStrain", "-lchRef", "2.5" }, { "stress" }, { "strain" } };
  std::vector<double> each(asks.size(), 0.0);
  bool refused = true;
  for (int i = 0; i < 80; ++i) {
    const Cfg c = i % 2 ? randomCfg(g) : Cfg();
    if (c.sr0 != 0.0) continue;
    const Path p = randomPath(g, 25, 8, 6.0e-5);
    Mat a = native(c), b = wrapper(c);
    for (const auto& e : p) {
      push(*a, e); push(*b, e);
      a->commitState(); b->commitState();
    }
    for (std::size_t q = 0; q < asks.size(); ++q) if (q != 10 && q != 11) each[q] = std::max(each[q], answerGap(*b, *a, asks[q]));
    // crackPattern, crushPattern: up to three directions of 3 components. The first is the same one. The others may be
    // planes inclined to the shell in the 3D law, which only ever get smoothed values: here they are planes that exist.
    for (int q : { 10, 11 }) {
      Vector y, z;
      if (!ask(*b, asks[q], y) || !ask(*a, asks[q], z) || y.Size() != 9 || z.Size() != 9) { each[q] = 1.0e300; continue; }
      for (int k = 0; k < 3; ++k) each[q] = std::max(each[q], std::fabs(y(k) - z(k)));
      for (int k = 3; k < 9; k += 3) if (std::hypot(z(k), z(k + 1)) > 0.0) each[q] = std::max(each[q], std::fabs(z(k + 2)));
    }
    Vector x;
    if (c.nct > 0) refused = refused && !ask(*a, { "damage", "-avg" }, x) && !ask(*a, { "cw", "-avg" }, x);
    if (c.nct == 0) each[9] = std::max(each[9], answerGap(*b, *a, { "cw", "-avg" }));   // one tension plane
    refused = refused && !ask(*a, { "" }, x);
    if (c.nct == 0 && c.ncc == 0) each[6] = std::max(each[6], answerGap(*b, *a, { "damage", "-avg" }));
    if (c.nct > 1) refused = refused && !ask(*a, { "crackInfo", "1", "0", "1" }, x);
    refused = refused && std::unique_ptr<NDMaterial>(a->getCopy("PlateFiber")) == nullptr;
  }
  for (std::size_t q = 0; q < asks.size(); ++q) {
    if (each[q] > 1.0e-6) std::printf("   %s differs from the wrapper by %.1e\n", asks[q][0], each[q]);
    worst = std::max(worst, each[q]);
  }
  bad += verdict("outputs against the wrapper", worst < 1.0e-6, worst);
  bad += verdict("outputs that need unreachable planes are refused", refused, 0.0);

  // A restored point keeps its own laws, also where another concrete has taken its tag in the meantime. The original is
  // gone by then: a live point would lend its model.
  {
    const Path p = randomPath(g, 30, 6, 6.0e-5);
    const auto rest = [&p](NDMaterial& m) {
      std::vector<double> out;
      for (std::size_t k = 15; k < p.size(); ++k) {
        push(m, p[k]);
        m.commitState();
        for (int j = 0; j < 3; ++j) out.push_back(m.getStress()(j) / FT);
      }
      return out;
    };
    Pipe pipe;
    std::vector<double> want, got;
    {
      Mat m = native(Cfg());
      for (std::size_t k = 0; k < 15; ++k) { push(*m, p[k]); m->commitState(); }
      m->sendSelf(0, pipe);
      want = rest(*m);
    }
    ladrunoAsdConcrete3DResetStorage();   // wipe
    {
      std::unique_ptr<ASD> other(makeASD(Cfg(), true, false, 0.5));
      LadrunoASDConcretePS r;
      const bool ok = r.recvSelf(0, pipe, broker) == 0;
      got = rest(r);
      Mat o(other->getCopy("PlaneStress"));
      for (std::size_t k = 0; k < 15; ++k) { push(*o, p[k]); o->commitState(); }
      const std::vector<double> differs = rest(*o);
      worst = ok ? maxdiff(want.data(), got.data(), static_cast<int>(want.size())) : 1.0e300;
      const double apart = maxdiff(want.data(), differs.data(), static_cast<int>(want.size()));
      bad += verdict("a restored point where another law holds its tag", worst == 0.0 && apart > 1.0e-3, worst);
    }
    ladrunoAsdConcrete3DResetStorage();
  }

  // What a point sends is its own: the same record where another concrete, with more points, holds its tag. Any shorter
  // record is refused, and so is one with a wrong number of points.
  {
    const auto record = [&](bool other) {
      ladrunoAsdConcrete3DResetStorage();
      std::unique_ptr<ASD> o(other ? makeASD(Cfg(), true, false, 0.5, 40) : 0);
      Mat m = native(Cfg());
      push(*m, { 1.0e-4, 0.0, 0.0 });
      m->commitState();
      Pipe pipe;
      m->sendSelf(0, pipe);
      return pipe;
    };
    const Pipe a = record(false), b = record(true);
    worst = a.vecs[0].Size() == b.vecs[0].Size() ? 0.0 : 1.0e300;
    for (int i = 0; worst < 1.0 && i < a.vecs[0].Size(); ++i) worst = std::max(worst, std::fabs(a.vecs[0](i) - b.vecs[0](i)));
    bad += verdict("the record of a point where another law holds its tag", worst == 0.0, worst);
    int taken = 0;
    const int full = a.vecs[0].Size();
    const auto offer = [&](const Vector& v) {
      Pipe q;
      q.ids.push_back(a.ids[0]);
      q.ids[0](5) = v.Size();
      q.vecs.push_back(v);
      LadrunoASDConcretePS r;
      return r.recvSelf(0, q, broker) == 0;
    };
    for (int n = 1; n < full; ++n) {
      Vector v(n);
      for (int i = 0; i < n; ++i) v(i) = a.vecs[0](i);
      taken += offer(v);
    }
    const int first = full - 10 - 4 * static_cast<int>(CE.size()) - 10 - 4 * static_cast<int>(TE.size());   // of the tension law
    for (double points : { -1.0, 0.0, 1.0, 1.0e9, std::nan("") }) {
      Vector v(a.vecs[0]);
      v(first + 2) = points;
      taken += offer(v);
    }
    bad += verdict("records that are cut or have a wrong number of points are refused", taken == 0 && offer(a.vecs[0]), taken);
    ladrunoAsdConcrete3DResetStorage();
  }

  // Equal points, another stress tolerance (it is set before steep segments are cut): not the same law.
  {
    const auto steep = [](double y) {
      const std::vector<double> x = { 0.0, 1.0e-4, 1.01e-4, 5.0e-4, 5.0e-3 }, d = { 0.0, 0.0, 0.0, 0.5, 0.99 };
      const std::vector<double> t = { 0.0, 1.0e-4 * E0, 1.0e-4 * E0 + y, 1.5, 0.1 };
      ASD::HardeningLaw ht(1, ASD::HardeningLawType::Tension, E0, x, t, d), hc(1, ASD::HardeningLawType::Compression, E0, CE, CS, CD);
      ASD m(1, E0, 0.2, 0.0, 0.0, 2.0 / 3.0, true, false, 0.05, 0.01, 1.0, false, false, 1.0, ht, hc, 0.0, 4, 4, 45.0);
      m.setNativePlaneStress(true);
      return Mat(m.getCopy("PlaneStress"));
    };
    const Mat a = steep(0.05), b = steep(0.10);
    Pipe pa, pb;
    a->sendSelf(0, pa); b->sendSelf(0, pb);
    const Vector &x = pa.vecs[0], &y = pb.vecs[0];
    int apart = 0, at = -1;
    for (int i = 0; i < x.Size() && x.Size() == y.Size(); ++i) if (x(i) != y(i)) { ++apart; at = i; }
    bad += verdict("laws that differ in the stress tolerance only are kept apart", apart == 1 && std::fabs(y(at) / 1.0e-7 - 1.0) < 1.0e-6, apart);
    ladrunoAsdConcrete3DResetStorage();   // or the wrappers below get the steep law: same tag (#1575)
  }

  // A value that is no number does not reach the law; a 3D point that has been strained gives no plane-stress copy.
  {
    Mat a = native(Cfg()), b = native(Cfg());
    for (const char* name : { "E", "v" }) for (double x : { std::nan(""), HUGE_VAL }) setParam(*a, name, x);
    push(*a, { 1.0e-4, 0.0, 0.0 }); push(*b, { 1.0e-4, 0.0, 0.0 });
    std::unique_ptr<ASD> m(makeASD(Cfg(), true));
    Vector e(6);
    e(0) = 1.0e-5;
    const bool virgin = Mat(m->getCopy("PlaneStress")) != nullptr;
    m->setTrialStrain(e);
    bad += verdict("E or v that is no number, and a copy of a strained 3D point, are refused", gap(*a, *b) == 0.0 && virgin
                   && Mat(m->getCopy("PlaneStress")) == nullptr, gap(*a, *b));
  }

  // A second principal stress around the limit below which its sign does not count: the committed stress and the
  // equivalent strains are still those of the wrapper.
  worst = 0.0;
  for (double s1 : { 0.0, 0.5 * FT, 1.4 * FT, -20.0, -60.0 }) for (double r : { 0.0, 0.05, 0.5, 0.95, 1.05, 20.0 }) for (int sg = -1; sg < 2; sg += 2) {
    const double s2 = sg * r * 1.0e-6 * FT, nu = Cfg().nu;
    Mat a = native(Cfg()), b = wrapper(Cfg());
    for (Mat* q : { &a, &b }) {
      push(**q, { (s1 - nu * s2) / E0, (s2 - nu * s1) / E0, 0.0 });
      (*q)->commitState();
    }
    Vector x, y;
    ask(*a, { "equivalentTotalStrain" }, x); ask(*b, { "equivalentTotalStrain" }, y);
    worst = std::max(worst, std::max(gap(*a, *b, false), std::max(std::fabs(x(0) - y(0)), std::fabs(x(1) - y(1))) * E0 / FT));
  }
  bad += verdict("stress and strains of a commit with a principal stress next to zero, against the wrapper", worst < 1.0e-11, worst);

  // The same over whole paths, because a crack strain on the wrong plane shows only steps later.
  worst = 0.0;
  {
    std::mt19937 g(5);
    auto U = [&](double lo, double hi) { return lo + (hi - lo) * std::uniform_real_distribution<double>(0.0, 1.0)(g); };
    const double nu = Cfg().nu;
    for (int r = 0; r < 240; ++r) {
      Mat a = native(Cfg()), b = wrapper(Cfg());
      const double th = r % 3 ? U(0.0, 1.5) : 0.0, c = std::cos(th), s = std::sin(th), top = r % 2 ? U(0.1, 0.9) : -U(1.0, 4.0);
      for (int k = 1; k <= 12; ++k) {
        const double s1 = (r % 4 < 2 ? top * k / 12.0 : top * (6 - k) / 6.0) * FT + 1.0e-6 * FT * U(-1.5, 1.5), s2 = 1.0e-6 * FT * U(-1.5, 1.5);
        const double e1 = (s1 - nu * s2) / E0, e2 = (s2 - nu * s1) / E0;
        for (Mat* q : { &a, &b }) {
          push(**q, { e1 * c * c + e2 * s * s, e1 * s * s + e2 * c * c, 2.0 * (e1 - e2) * s * c });
          (*q)->commitState();
        }
        Vector x, y;
        ask(*a, { "equivalentTotalStrain" }, x); ask(*b, { "equivalentTotalStrain" }, y);
        worst = std::max(worst, std::max(std::fabs(x(0) - y(0)), std::fabs(x(1) - y(1))) * E0 / FT);
      }
    }
  }
  bad += verdict("equivalent strains along paths next to zero, against the wrapper", worst < 1.0e-8, worst);

  // States with a principal stress of zero, in axes turned by deg. off: the stress [ft] left there instead of 0. The path is
  // kept as strains. "expected" is the stiffness across at rest, from the damage stored for the crack planes of the two axes.
  static const char* const STATE[6] = { "tension", "compression", "compression along a crack", "compression, crack at 45 degrees",
                                        "tension along a crushed direction", "none, cracked" };
  typedef std::vector<std::array<double, 3>> Strains;
  struct Stiff { double across, along, shear, rest, expected, drift; };
  const auto zeroState = [](const Cfg& cfg, int state, double deg, double off, Strains& path) {
    Shared sh(cfg);
    Kernel k(sh);
    ops_Dt = 1.0;
    path.clear();
    const double h = 1.0e-5, scale[3] = { (1.0 - cfg.nu * cfg.nu) / E0, (1.0 - cfg.nu * cfg.nu) / E0, 2.0 * (1.0 + cfg.nu) / E0 };
    double e[3] = { 0.0, 0.0, 0.0 }, c = 1.0, s = 0.0;
    const auto turn = [&](double d) { c = std::cos(d * 3.14159265358979323846 / 180.0); s = std::sin(d * 3.14159265358979323846 / 180.0); };
    // 0 along, 1 across, 2 shear: adds a strain of that kind, gives a stress of that kind
    const auto add = [&](int q, double x) {
      const double u[3][3] = { { c * c, s * s, 2.0 * s * c }, { s * s, c * c, -2.0 * s * c }, { -s * c, s * c, c * c - s * s } };
      for (int i = 0; i < 3; ++i) e[i] += x * u[q][i];
    };
    const auto stress = [&](int q) {
      k.trial(e);
      return q == 0 ? k.sig[0] * c * c + k.sig[1] * s * s + 2.0 * k.sig[2] * s * c
           : q == 1 ? k.sig[0] * s * s + k.sig[1] * c * c - 2.0 * k.sig[2] * s * c
                    : (k.sig[1] - k.sig[0]) * s * c + k.sig[2] * (c * c - s * s);
    };
    const auto slope = [&](int q) { const double r = stress(q); add(q, h); const double y = stress(q); add(q, -h); return (y - r) / h; };
    const auto release = [&](bool all) {   // no shear, no stress across, and none along either
      for (int n = 0; n < 25; ++n)
        for (int q = all ? 0 : 1; q < 3; ++q) { const double E = slope(q); add(q, ((q == 1 || all) && q != 2 ? off * FT : 0.0) / E - stress(q) / E); }
      stress(0);
    };
    const auto commit = [&]() { path.push_back({ e[0], e[1], e[2] }); k.commit(); };
    if (state >= 2) {             // first a crack across, or at 45 degrees, or a crushing across
      turn(deg + (state == 3 ? 45.0 : 90.0));
      for (int n = 1; n <= 12; ++n) { add(0, state == 4 ? -2.5e-4 : 3.0e-5); release(false); commit(); }
    }
    turn(deg);
    for (int n = 1; n <= 12; ++n) { if (state != 5) add(0, state == 0 || state == 4 ? 2.0e-5 : -2.5e-4); release(state == 5); commit(); }
    release(state == 5);
    Stiff r;
    r.across = slope(1) * scale[1]; r.along = slope(0) * scale[0]; r.shear = slope(2) * scale[2];
    for (int n = 0; n < 2; ++n) { release(state == 5); k.commit(); }
    release(state == 5);
    r.rest = slope(1) * scale[1];
    const int along = 1, across = 1 + sh.P.nt.n / 2;   // slots of the planes at deg = 0
    const bool pull = state == 0 || state == 4;
    r.expected = 1.0 - 0.5 * (sh.P.ht.at(k.planes[0][pull ? along : across]).d + sh.P.hc.at(k.planes[1][pull ? across : along]).d);
    // half of the load, kept constant: how much the strain still moves [ft / E] after some steps
    const double load[3] = { 0.5 * stress(0), off * FT, 0.0 };
    for (int n = 0; n < 8; ++n) {
      const double was[3] = { e[0], e[1], e[2] };
      for (int m = 0; m < 25; ++m)
        for (int q = 0; q < 3; ++q) { const double E = slope(q); add(q, (load[q] - stress(q)) / E); }
      stress(0);
      k.commit();
      r.drift = maxdiff(e, was, 3) * E0 / FT;
    }
    return r;
  };
  Strains path;

  // The stiffness is the same at every angle of the axes and with a round-off of either sign.
  double turned = 0.0, half = 0.0, drift = 0.0;
  for (double keep : { 0.0, 0.25 }) for (int state = 0; state < 6; ++state) {
    Cfg cfg;
    cfg.sr0 = keep;
    const Stiff a = zeroState(cfg, state, 0.0, 0.0, path);
    double w = 0.0, d = a.drift;
    for (int deg = 0; deg <= 90; deg += 5) for (double off : { 0.0, 1.0e-10, -1.0e-10 }) {
      const Stiff b = zeroState(cfg, state, deg, off, path);
      d = std::max(d, b.drift);
      w = std::max(w, std::max(std::fabs(a.shear - b.shear), std::max(std::fabs(a.across - b.across), std::fabs(a.along - b.along))));
    }
    std::printf("   stress: %-34s across %.4f E', along %.4f E', shear %.4f G; at rest across %.4f, expected %.4f; turned %.1e; constant load %.1e\n",
                STATE[state], a.across, a.along, a.shear, a.rest, a.expected, w, d);
    turned = std::max(turned, w);
    drift = std::max(drift, d);
    if (keep == 0.0 && state < 5) half = std::max(half, std::fabs(a.rest - a.expected));
  }
  bad += verdict("stiffness with a stress of zero, axes turned by 0 to 90 degrees", turned < 1.0e-7, turned);
  bad += verdict("strain at a constant load with a stress of zero", drift < 1.0e-6, drift);
  bad += verdict("stiffness across a uniaxial stress, half of it from each damage", half < 1.0e-9, half);

  // At rest, that is with the same strain again and again, the extrapolation has nothing to add: the stress of the step is the
  // committed one, up to the stress next to zero itself, and the step has no more error than the wrapper. That is not always 0:
  // with a small tension across a compression the 3D law adds tensile strain at every commit, also at the same strain.
  double jump = 0.0, error = 0.0, most = 0.0;
  for (double keep : { 0.0, 0.25 }) for (int state = 0; state < 6; ++state) {
    double w[2] = { 0.0, 0.0 };
    for (int r = 0; r < 50; ++r) {
      static const double OFF[5] = { 0.0, 1.0e-10, -1.0e-10, 3.0e-7, -3.0e-7 };
      Cfg c;
      c.sr0 = keep;
      zeroState(c, state, 10.0 * (r / 5), OFF[r % 5], path);
      Mat m[2] = { native(c), wrapper(c) };
      double dif[2] = { 0.0, 0.0 }, err[2];
      for (int k = 0; k < 2; ++k) {
        for (const auto& e : path) { push(*m[k], { e[0], e[1], e[2] }); m[k]->commitState(); }
        const std::vector<double> e = { path.back()[0], path.back()[1], path.back()[2] };
        for (int n = 0; n < 5; ++n) { push(*m[k], e); m[k]->commitState(); }
        const Vector was(m[k]->getStress());
        push(*m[k], e);
        for (int q = 0; q < 3; ++q) dif[k] = std::max(dif[k], std::fabs(m[k]->getStress()(q) - was(q)) / FT);
        m[k]->commitState();
        Vector x;
        ask(*m[k], { "implexError" }, x);
        err[k] = x(0);
      }
      w[0] = std::max(w[0], dif[0]);
      w[1] = std::max(w[1], err[0] - err[1]);
      most = std::max(most, err[1]);
    }
    if (w[0] > 1.0e-6 || w[1] > 1.0e-9) std::printf("   at rest: %s, -shearRetention %.2f, stress %.1e ft, error %.1e\n", STATE[state], keep, w[0], w[1]);
    jump = std::max(jump, w[0]);
    error = std::max(error, w[1]);
  }
  bad += verdict("at rest the step adds no stress", jump < 1.0e-6, jump);
  std::printf("   at rest: largest error of the wrapper %.1e\n", most);
  bad += verdict("at rest the step has no more error than the wrapper", error < 1.0e-9, error);

  // The options outlive nothing: with the last point gone the registry holds no live model.
  {
    Mat keep = native(Cfg());
    push(*keep, { 1.0e-5, 0.0, 0.0 });
    const auto* before = static_cast<LadrunoASDConcretePS*>(keep.get())->model.get();
    Mat other = native(Cfg());
    push(*other, { 1.0e-5, 0.0, 0.0 });
    bad += verdict("points with equal options share one model", static_cast<LadrunoASDConcretePS*>(other.get())->model.get() == before, 0.0);
  }

  // First trials from several threads (each point then asks for its regularized laws), against a serial run.
  {
    const std::size_t n = 4000;
    std::vector<Mat> a(n), b(n);
    std::vector<std::vector<double>> e(n);
    std::normal_distribution<double> N;
    for (std::size_t i = 0; i < n; ++i) {
      Cfg c;
      c.lchRef *= 1.0 + 0.01 * (i % 50);
      a[i] = native(c);
      b[i] = native(c);
      e[i] = { 2.0e-4 * N(g), 2.0e-4 * N(g), 4.0e-4 * N(g) };
    }
    ops_Dt = 1.0;
    const auto run = [&e, n](std::vector<Mat>& m, std::size_t from, std::size_t by) {
      Vector v(3);
      for (int k = 1; k <= 6; ++k)
        for (std::size_t i = from; i < n; i += by) {
          for (int j = 0; j < 3; ++j) v(j) = e[i][j] * k / 6;
          m[i]->setTrialStrain(v);
          m[i]->commitState();
        }
    };
    run(a, 0, 1);
    std::vector<std::thread> t;
    for (std::size_t q = 0; q < 8; ++q) t.emplace_back([&run, &b, q]() { ladruno_tlInRegion = 1; run(b, q, 8); });
    for (auto& x : t) x.join();
    worst = 0.0;
    for (std::size_t i = 0; i < n; ++i) worst = std::max(worst, gap(*a[i], *b[i]));
    bad += verdict("eight threads against one", worst == 0.0, worst);
  }
  return bad;
}

// WP-1677: the out-of-plane strains that PlaneStressMaterial starts from in the trials of an element's own solver.
// A linear law whose stress across the plane is soft, so that the strain there moves far with those in the plane. It
// refuses strains above 0.1, and then gives its elastic tangent, as LadrunoConcrete3D does.
struct RefusingLaw : public NDMaterial {
  Vector e, s;
  Matrix soft, elastic;
  bool refused = false;
  int calls = 0;
  RefusingLaw() : NDMaterial(1, 0), e(6), s(6), soft(6, 6), elastic(6, 6) {
    for (int i = 0; i < 6; ++i)
      for (int j = 0; j < 6; ++j) soft(i, j) = elastic(i, j) = i < 3 && j < 3 ? (i == j ? 1.0 : 0.25) : (i == j ? 0.4 : 0.0);
    soft(2, 2) = 0.02;
  }
  int setTrialStrain(const Vector& v) {
    ++calls;
    refused = false;
    for (int i = 0; i < 6; ++i) refused = refused || std::fabs(v(i)) > 0.1;
    if (refused) return -1;
    e = v;
    s.addMatrixVector(0.0, soft, e, 1.0);
    return 0;
  }
  const Vector& getStrain() { return e; }
  const Vector& getStress() { return s; }
  const Matrix& getTangent() { return refused ? elastic : soft; }
  const Matrix& getInitialTangent() { return elastic; }
  int commitState() { return 0; }
  int revertToLastCommit() { return 0; }
  int revertToStart() { return 0; }
  NDMaterial* getCopy() { return new RefusingLaw(); }
  NDMaterial* getCopy(const char*) { return new RefusingLaw(); }
  const char* getType() const { return "ThreeDimensional"; }
  int getOrder() const { return 6; }
  int sendSelf(int, Channel&) { return -1; }
  int recvSelf(int, Channel&, FEM_ObjectBroker&) { return -1; }
  void Print(OPS_Stream&, int) {}
};

static int outOfPlaneStart()
{
  int bad = 0;
  RefusingLaw law;
  PlaneStressMaterial m(2, law);
  const auto trial = [&m](double x, double y, double g) {
    Vector v(3);
    v(0) = x, v(1) = y, v(2) = g;
    return m.setTrialStrain(v);
  };
  RefusingLaw& inside = *static_cast<RefusingLaw*>(m.theMaterial);
  trial(1.0e-3, 0.0, 0.0);   // the update of the element, outside of its solver
  ladruno_tlInnerStep = 1;
  inside.calls = 0;
  const bool taken = trial(1.0e-3, 5.0e-4, 2.0e-4) == 0;
  bad += verdict("one evaluation where the tangent is the secant", taken && inside.calls == 1, inside.calls);
  const Vector s = m.getStress();
  const double across = m.Tstrain22;
  ladruno_tlInnerStep = 2;
  const bool refused = trial(2.0e-2, 0.0, 0.0) < 0;
  const bool again = trial(1.0e-3, 5.0e-4, 2.0e-4) == 0;   // the solver threw that one away: the same step
  double d = std::fabs(m.Tstrain22 - across);
  for (int i = 0; i < 3; ++i) d = std::max(d, std::fabs(m.getStress()(i) - s(i)));
  bad += verdict("back from a strain that the law refused", refused && again && d < 1.0e-15, d);

  // a wrapper (MinMax) keeps the first trial of step 3 from the layer. The second starts from where the layer is, and
  // not from what step 2 kept; the third from where the second started
  trial(1.2e-3, 5.0e-4, 2.0e-4);
  const double start = m.Tstrain22;
  ladruno_tlInnerStep = 3;
  double off = 0.0;
  for (double x : { 1.5e-3, 1.3e-3 }) {
    trial(x, 5.0e-4, 2.0e-4);
    off = std::max(off, std::fabs(m.kept[0] - start));
  }
  bad += verdict("a trial that did not reach the layer", off == 0.0, off);
  ladruno_tlInnerStep = 0;

  // the concrete of test_ladrunoRCConcrete_meshobj, which keeps no strength. A trial of the solver that went far off,
  // two cuts of it, then the one before it again
  long long step = 10;
  const double E = 30000.0;
  ASD::HardeningLaw ht(1, ASD::HardeningLawType::Tension, E, { 0.0, 1.0e-4, 1.0e-3, 4.0e-3 }, { 0.0, 3.0, 0.5, 0.0 }, { 0.0, 0.0, 0.9, 0.999 });
  ASD::HardeningLaw hc(1, ASD::HardeningLawType::Compression, E, { 0.0, 7.0e-4, 2.0e-3, 1.0e-2 }, { 0.0, 24.0, 30.0, 5.0 }, { 0.0, 0.0, 0.25, 1.0 - 5.0 / 45.0 });
  double apart = 0.0;
  for (double side : { 0.0, 1.0 }) {   // in one direction, and with strains beside it
    std::unique_ptr<NDMaterial> c(ASD(1, E, 0.2, 0.0, 0.0, 2.0 / 3.0, false, false, 0.05, 0.01, 1.0, false, true, 2.0, ht, hc, 0.0, 4, 4, 45.0).getCopy("PlaneStress"));
    auto at = [&](double x) {
      Vector v(c->getOrder());
      v(0) = x;
      v(1) = -0.1 * side * x;
      v(2) = 0.3 * side * x;
      c->setTrialStrain(v);
      return Vector(c->getStress());
    };
    for (int k = 1; k <= 40; ++k) {
      const double x = 2.5e-5 * k;
      at(x);
      ladruno_tlInnerStep = ++step;
      const Vector before = at(1.01 * x);
      for (double far = 1.0; far < 1.0e11; far *= 10.0)
        for (double sign : { 1.0, -1.0 }) {
          ladruno_tlInnerStep = ++step;
          for (double cut : { 1.0, 0.1, 0.01 })
            at(cut * sign * far);
          Vector after = at(1.01 * x);
          after.addVector(1.0, before, -1.0);
          apart = std::max(apart, after.Norm() / before.Norm());
        }
      ladruno_tlInnerStep = 0;
      at(x);
      c->commitState();
    }
  }
  bad += verdict("back from a trial that went far off", apart < 1.0e-12, apart);

  // beyond the end of the tension law, in MPa and in GPa. There the stress across the layer is below the tolerance of
  // the wrapper at any strain, so the first trial of a step needs the prediction, and a cut, which starts from a
  // strain that belongs to another trial, a second evaluation. Reference: a copy that goes to the same strain outside
  // of the solver, several times
  double worst[2] = { 0.0, 0.0 };
  for (int run = 0; run < 4; ++run) {
    const double unit = run < 2 ? 1.0 : 1.0e-3;
    const bool cut = run % 2;
    ASD::HardeningLaw t(1, ASD::HardeningLawType::Tension, unit * E, { 0.0, 1.0e-4, 1.0e-3, 4.0e-3 }, { 0.0, 3.0 * unit, 0.5 * unit, 0.0 }, { 0.0, 0.0, 0.9, 0.999 });
    ASD::HardeningLaw p(1, ASD::HardeningLawType::Compression, unit * E, { 0.0, 7.0e-4, 2.0e-3, 1.0e-2 }, { 0.0, 24.0 * unit, 30.0 * unit, 5.0 * unit }, { 0.0, 0.0, 0.25, 1.0 - 5.0 / 45.0 });
    std::unique_ptr<NDMaterial> c(ASD(1, unit * E, 0.2, 0.0, 0.0, 2.0 / 3.0, false, false, 0.05, 0.01, 1.0, false, false, 1.0, t, p, 0.0, 4, 4, 45.0).getCopy("PlaneStress"));
    const auto at = [](NDMaterial& m, double x, double y) {
      Vector v(m.getOrder());
      v(0) = x;
      v(1) = y;
      v(2) = 0.3 * y;
      m.setTrialStrain(v);
      return Vector(m.getStress());
    };
    for (int k = 1; k <= 60; ++k) {
      const double x = 2.0e-4 * k, y = k % 2 ? 1.0e-3 : -3.0e-4;   // the second crack opens and closes
      at(*c, x, y);
      ladruno_tlInnerStep = ++step;
      if (cut) at(*c, 3.0 * x, -2.0 * y);
      Vector s = at(*c, 1.1 * x, 0.5 * y);
      ladruno_tlInnerStep = 0;
      std::unique_ptr<NDMaterial> d(c->getCopy());
      for (int i = 0; i < 6; ++i) at(*d, 1.1 * x, 0.5 * y);
      s.addVector(1.0, d->getStress(), -1.0);
      worst[cut] = std::max(worst[cut], s.Norm() / unit);
      at(*c, x, y);
      c->commitState();
    }
  }
  bad += verdict("a first trial where no strength is left", worst[0] < 1.0e-9, worst[0]);
  bad += verdict("a cut where no strength is left", worst[1] < 1.0e-9, worst[1]);

  // the exact tangent in kN and mm, where the tolerance of the wrapper is 3e-6 of the tension strength: three steps at one
  // strain have to come closer than that
  double near = 0.0;
  int paths = 0;
  {
    std::mt19937_64 g(1677);
    std::uniform_real_distribution<double> U(-1.0, 1.0);
    const double unit = 1.0e-3, ft = 3.0 * unit;
    ASD::HardeningLaw t(1, ASD::HardeningLawType::Tension, unit * E, { 0.0, 1.0e-4, 2.0e-3 }, { 0.0, ft, 0.1 * ft }, { 0.0, 0.0, 0.9 });
    ASD::HardeningLaw p(1, ASD::HardeningLawType::Compression, unit * E, { 0.0, 7.0e-4, 2.0e-3, 1.0e-2 }, { 0.0, 24.0 * unit, 30.0 * unit, 5.0 * unit }, { 0.0, 0.0, 0.25, 0.889 });
    for (int path = 0; path < 200; ++path) {
      std::unique_ptr<NDMaterial> c(ASD(1, unit * E, 0.2, 0.0, 0.0, 2.0 / 3.0, false, false, 0.05, 0.01, 1.0, true, false, 1.0, t, p, 0.0, 4, 4, 45.0).getCopy("PlaneStress"));
      Vector v(3), w(3);
      for (int i = 0; i < 3; ++i) v(i) = 1.0e-3 * U(g);
      std::unique_ptr<NDMaterial> d(c->getCopy());
      for (int i = 0; i < 60; ++i) d->setTrialStrain(v);
      const Vector right = d->getStress();
      d->setTrialStrain(v);
      w = d->getStress();
      w.addVector(1.0, right, -1.0);
      if (w.Norm() > 1.0e-10 * ft) continue;   // the layer alone has no answer
      ++paths;
      w = v;
      w *= 0.9;
      c->setTrialStrain(w);
      for (int i = 0; i < 3; ++i) {
        ladruno_tlInnerStep = ++step;
        c->setTrialStrain(v);
      }
      ladruno_tlInnerStep = 0;
      w = c->getStress();
      w.addVector(1.0, right, -1.0);
      near = std::max(near, w.Norm() / ft);
    }
  }
  // over 338 random seeds this gives 2e-10 to 1.2e-7; an early end at 1e-8 instead of 1e-12 gives 2.0e-7 to 7.7e-6
  bad += verdict("trials at one strain close on it", paths > 150 && near < 1.5e-7, near);

  // the exact tangent, and a cut whose loop runs away from the start of the step: once more from the end of the last trial.
  // Without that 6 of the 2000 paths end with a wrong stress, up to 1.4 times the tension strength (2e8 times in other samples)
  double away = 0.0;
  paths = 0;
  {
    std::mt19937_64 g(7);
    std::uniform_real_distribution<double> U(-1.0, 1.0);
    ASD::HardeningLaw t(1, ASD::HardeningLawType::Tension, E, { 0.0, 1.0e-4, 2.0e-3 }, { 0.0, 3.0, 0.3 }, { 0.0, 0.0, 0.9 });
    ASD::HardeningLaw p(1, ASD::HardeningLawType::Compression, E, { 0.0, 7.0e-4, 2.0e-3, 1.0e-2 }, { 0.0, 24.0, 30.0, 5.0 }, { 0.0, 0.0, 0.25, 0.889 });
    for (int path = 0; path < 2000; ++path) {
      std::unique_ptr<NDMaterial> c(ASD(1, E, 0.2, 0.0, 0.0, 2.0 / 3.0, false, false, 0.05, 0.01, 1.0, true, false, 1.0, t, p, 0.0, 4, 4, 45.0).getCopy("PlaneStress"));
      Vector a(3), v(3), w(3);
      for (int i = 0; i < 3; ++i) a(i) = U(g), v(i) = U(g);
      c->setTrialStrain(a);
      ladruno_tlInnerStep = ++step;
      for (double cut : { 2.0, 1.0, 1.0 }) {
        w = a;
        w.addVector(1.0, v, cut);
        c->setTrialStrain(w);
      }
      ladruno_tlInnerStep = 0;
      const Vector got = c->getStress();
      for (int i = 0; i < 60; ++i) c->setTrialStrain(w);
      const Vector right = c->getStress();
      c->setTrialStrain(w);
      w = c->getStress();
      w.addVector(1.0, right, -1.0);
      if (w.Norm() > 1.0e-10 * 3.0) continue;   // the layer alone has no answer
      ++paths;
      w = got;
      w.addVector(1.0, right, -1.0);
      away = std::max(away, w.Norm() / 3.0);
    }
  }
  bad += verdict("a cut whose loop runs away from the start of the step", paths > 1500 && away < 1.0e-3, away);
  return bad;
}

static int compareAll()
{
  int bad = 0;
  std::mt19937_64 g(260019);
  std::uniform_real_distribution<double> U(0.0, 1.0);
  std::normal_distribution<double> N;
  std::vector<Family> generic(6), special(5);

  generic[0].name = "random, deck options";
  for (int i = 0; i < 400; ++i) runCase(generic[0], Cfg(), randomPath(g, 40, 10, 2.0e-5), g, 2.0e-5);
  generic[1].name = "random, large steps, deck options";
  for (int i = 0; i < 300; ++i) runCase(generic[1], Cfg(), randomPath(g, 40, 8, 1.5e-4), g, 1.0e-4);
  generic[2].name = "random, random options, both clocks";
  for (int i = 0; i < 600; ++i) runCase(generic[2], randomCfg(g), randomPath(g, 40, 10, 4.0e-5), g, 2.0e-5);
  generic[3].name = "cyclic, random direction, deck options";
  for (int i = 0; i < 200; ++i) {
    double d[3] = { N(g), N(g), N(g) };
    const double off[3] = { 1.0e-6 * N(g), 1.0e-6 * N(g), 1.0e-6 * N(g) };
    runCase(generic[3], Cfg(), cyclicPath(d, 4, 8, 1.0e-4, 3.0e-4, off), g, 1.0e-5);
  }
  generic[4].name = "cyclic, random direction, random options";
  for (int i = 0; i < 200; ++i) {
    double d[3] = { N(g), N(g), N(g) };
    const double off[3] = { 1.0e-6 * N(g), 1.0e-6 * N(g), 1.0e-6 * N(g) };
    runCase(generic[4], randomCfg(g), cyclicPath(d, 4, 8, 1.0e-4, 3.0e-4, off), g, 1.0e-5);
  }
  generic[5].name = "uniaxial strain axis, then shear cycles";
  for (int i = 0; i < 200; ++i) {
    Path p;
    const double a = 90.0 * U(g), amp = (i % 2 ? 1.0 : -4.0) * (1.0 + U(g)) * 1.0e-4;
    for (int k = 1; k <= 10; ++k) p.push_back(uniaxial(amp * k / 10 * 1.01 + 1.0e-7, a, 0.17));
    const std::vector<double> e = p.back();
    for (int k = 1; k <= 24; ++k) {
      const double s = 3.0e-4 * std::sin(0.4 * k) * (1.0 + 0.1 * k);
      p.push_back({ e[0] + 0.1 * s, e[1] - 0.05 * s, e[2] + s });
    }
    runCase(generic[5], Cfg(), p, g, 1.0e-5);
  }

  // States with no unique answer.
  special[0].name = "S1 uniaxial tension, axis 0 / 90 / any";
  special[1].name = "S2 uniaxial compression, axis 0 / 90 / any";
  special[2].name = "S3 cracked in x, then uniaxial compression in y";
  special[3].name = "S4 equal biaxial tension, then random";
  special[4].name = "S5 equal biaxial compression, then random";
  for (int i = 0; i < 120; ++i) {
    const double a = i % 3 == 0 ? 0.0 : (i % 3 == 1 ? 90.0 : 90.0 * U(g));
    Path p;
    for (int k = 1; k <= 30; ++k) p.push_back(uniaxial(4.0e-4 * k / 30, a, 0.2));
    runCase(special[0], Cfg(), p, g, 0.0);
    p.clear();
    for (int k = 1; k <= 30; ++k) p.push_back(uniaxial(-2.5e-3 * k / 30, a, 0.2));
    runCase(special[1], Cfg(), p, g, 0.0);
    p.clear();
    for (int k = 1; k <= 10; ++k) p.push_back(uniaxial(3.0e-4 * k / 10, 0.0, 0.2));
    // the plastic strain of the crack is unknown here: bring the effective stress to (0, -s) with the kernel's own state
    {
      Shared sh((Cfg()));
      Kernel q(sh);
      ops_Dt = 1.0;
      for (const auto& e : p) { q.trial(e.data()); q.commit(); }
      for (int k = 1; k <= 12; ++k) {
        const double ds[2] = { -q.st.seff[0], -1.0 * k - q.st.seff[1] };
        const std::vector<double> e = { q.st.eps[0] + (ds[0] - 0.2 * ds[1]) / E0, q.st.eps[1] + (ds[1] - 0.2 * ds[0]) / E0,
                                        q.st.eps[2] };
        q.trial(e.data()); q.commit();
        p.push_back(e);
      }
    }
    runCase(special[2], Cfg(), p, g, 0.0);
    for (int sg = 0; sg < 2; ++sg) {
      p.clear();
      const double m = sg ? -1.2e-3 : 2.5e-4;
      for (int k = 1; k <= 6; ++k) p.push_back({ m * k / 6, m * k / 6, 0.0 });
      const double d[3] = { N(g), N(g), N(g) };
      for (int k = 1; k <= 12; ++k) p.push_back({ m + 2.0e-5 * k * d[0], m + 2.0e-5 * k * d[1], 2.0e-5 * k * d[2] });
      runCase(special[3 + sg], Cfg(), p, g, 0.0);
    }
  }

  std::printf("Limits for damage below 0.99: stress %.0e ft, tangent %.0e E\n\n", LIM_S, LIM_C);
  for (const Family& F : generic) {
    print(F);
    const bool ok = within(F);
    std::printf("%s %s\n\n", ok ? "ok" : "FAIL", F.name.c_str());
    if (!ok) ++bad;
  }
  // S1 to S3 have a principal stress of 0. The kernel gives it the Heaviside value 1/2, the 3D law the one of its
  // round-off, so the tangents differ. The committed stress is unique, and so is the trial stress while the strains stay
  // on the uniaxial line (S1, S2). In S3 they leave it.
  std::printf("States with no unique answer. S1 to S3: the committed stress is gated, in S1 and S2 the trial stress too.\n\n");
  for (std::size_t i = 0; i < special.size(); ++i) {
    const Family& F = special[i];
    print(F);
    if (i > 2) continue;
    const bool ok = F.native == 0.0 && (i == 2 || F.low.s <= LIM_S) && F.low.sc <= LIM_S && F.special == F.cases;
    std::printf("%s %s\n\n", ok ? "ok" : "FAIL", F.name.c_str());
    if (!ok) ++bad;
  }
  std::printf("\n");
  bad += materialChecks();
  bad += outOfPlaneStart();
  std::printf("\nWP-260S KERNEL CHECK: %s\n", bad ? "FAIL" : "PASS");
  return bad ? 1 : 0;
}

// ---------------------------------------------------------------------------------------------
// Timing: n points in a push past cracking, 3 trials (each followed by the getters) and one commit per step.
// ---------------------------------------------------------------------------------------------
template <class P> static double timeRun(std::vector<std::unique_ptr<P>>& pts, const std::vector<std::vector<double>>& amp,
                                         int steps, double out[4], double& sum)
{
  typedef std::chrono::steady_clock clk;
  double tt = 0.0, tg = 0.0, tc = 0.0;
  const std::size_t n = pts.size();
  double s[3], C[9];
  for (int k = 1; k <= steps; ++k) {
    for (int q = 0; q < 3; ++q) {
      const double f = (k - 1 + 0.5 * q) / steps;   // 0, 1/2, 1 of the step
      const auto a = clk::now();
      for (std::size_t i = 0; i < n; ++i) {
        const double e[3] = { f * amp[i][0], f * amp[i][1], f * amp[i][2] };
        pts[i]->trial(e);
      }
      const auto b = clk::now();
      for (std::size_t i = 0; i < n; ++i) {
        pts[i]->stress(s);
        pts[i]->tangent(C);
        sum += s[0] + C[0];
      }
      const auto c = clk::now();
      tt += std::chrono::duration<double>(b - a).count();
      tg += std::chrono::duration<double>(c - b).count();
    }
    const auto a = clk::now();
    for (std::size_t i = 0; i < n; ++i) pts[i]->commit();
    tc += std::chrono::duration<double>(clk::now() - a).count();
  }
  const double u = 1.0e6 / (static_cast<double>(n) * steps);
  out[0] = tt * u; out[1] = tg * u; out[2] = tc * u; out[3] = (tt + tc) * u;
  return out[3];
}

static int timing(std::size_t n, int steps, int reps)
{
  std::mt19937_64 g(7);
  std::normal_distribution<double> N;
  std::vector<std::vector<double>> amp(n);
  for (auto& a : amp) a = { 1.6e-4 * N(g), 1.6e-4 * N(g), 3.2e-4 * N(g) };   // about 2/3 cracked, as in the wall
  ops_Dt = 1.0;
  const Cfg c;
  Shared sh(c);
  double sum = 0.0;
  std::printf("%zu points, %d steps; microseconds per point and step\n", n, steps);
  for (int r = 0; r < reps; ++r) {
    double o[4];
    {
      std::vector<std::unique_ptr<Wrapper>> w(n);
      for (auto& p : w) p.reset(new Wrapper(c));
      timeRun(w, amp, steps, o, sum);
      long cracked = 0;
      for (auto& p : w) if (p->law().dt_bar > 0.0) ++cracked;
      std::printf("wrapper  3 trials %.3f  getters %.3f  commit %.3f  | law %.3f | cracked %.0f %%\n", o[0], o[1], o[2], o[3],
                  100.0 * cracked / n);
    }
    {
      std::vector<std::unique_ptr<Native>> w(n);
      for (auto& p : w) p.reset(new Native(c));
      timeRun(w, amp, steps, o, sum);
      std::printf("native   3 trials %.3f  getters %.3f  commit %.3f  | law %.3f | %zu bytes per point\n", o[0], o[1], o[2], o[3],
                  sizeof(LadrunoASDConcretePS));
    }
    {
      std::vector<std::unique_ptr<Kernel>> w(n);
      for (auto& p : w) p.reset(new Kernel(sh));
      timeRun(w, amp, steps, o, sum);
      std::printf("kernel   3 trials %.3f  getters %.3f  commit %.3f  | law %.3f | %zu bytes per point\n", o[0], o[1], o[2], o[3],
                  sizeof(Kernel));
    }
  }
  std::printf("(%g)\n", sum);
  return 0;
}

int main(int argc, char** argv)
{
  if (argc > 1 && std::strcmp(argv[1], "--time") == 0)
    return timing(argc > 2 ? std::strtoul(argv[2], 0, 10) : 10000, argc > 3 ? std::atoi(argv[3]) : 17,
                  argc > 4 ? std::atoi(argv[4]) : 3);
  return compareAll();
}
