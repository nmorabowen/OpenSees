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

static ASD* makeASD(const Cfg& c, bool native = false, bool control = false, double softer = 1.0)
{
  std::vector<double> ts(TS);
  for (std::size_t i = 3; i < ts.size(); ++i) ts[i] *= softer;   // another concrete: other stresses after the peak
  ASD::HardeningLaw ht(1, ASD::HardeningLawType::Tension, E0, TE, ts, TD);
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

  // A uniaxial stress, in axes turned by an angle: the stiffness across it is the same at every angle. It is the mean of
  // the ones for a small tension and a small compression.
  worst = 0.0;
  for (int sg = 0; sg < 2; ++sg) {
    double first = 0.0, dt = 0.0, dc = 0.0;
    for (int deg = 0; deg <= 90; deg += 5) {
      Shared sh((Cfg()));
      Kernel k(sh);
      ops_Dt = 1.0;
      const double t = deg * 3.14159265358979323846 / 180.0, c = std::cos(t), s = std::sin(t);
      double across = 0.0;
      const auto at = [&](double along, double y) {   // strains along and across; returns the stress across
        const double e[3] = { along * c * c + y * s * s, along * s * s + y * c * c, 2.0 * (along - y) * s * c };
        k.trial(e);
        return k.sig[0] * s * s + k.sig[1] * c * c - 2.0 * k.sig[2] * s * c;
      };
      double E2 = 0.0;
      const int steps = 12;
      for (int i = 1; i <= steps + 1; ++i) {
        const double along = (sg ? -2.5e-4 : 2.0e-5) * std::min(i, steps);
        const double h = 1.0e-5, r = at(along, across);
        E2 = (at(along, across + h) - r) / h;
        for (int it = 0; it < 3; ++it) across -= at(along, across) / E2;
        at(along, across);
        if (i <= steps) k.commit();
      }
      if (deg == 0) { first = E2; dt = k.K.dt; dc = k.K.dc; }
      worst = std::max(worst, std::fabs(E2 - first) / E0);
    }
    const double mean = 1.0 - 0.5 * (dt + dc);
    std::printf("   across a uniaxial %s, damage %.3f / %.3f: %.4f E' at every angle, mean of the two signs %.4f\n",
                sg ? "compression" : "tension", dt, dc, first / (E0 / (1.0 - 0.04)), mean);
    worst = std::max(worst, std::fabs(first / (E0 / (1.0 - 0.04)) - mean));
  }
  bad += verdict("stiffness across a uniaxial stress, axes turned by 0 to 90 degrees", worst < 1.0e-9, worst);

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
