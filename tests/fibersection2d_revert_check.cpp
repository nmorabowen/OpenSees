// WP-300: FiberSection2d / FiberSection2dThermal rebuild the section state on a revert.
//
// revertToLastCommit() and revertToStart() rebuild the stress resultant s and the tangent ks from
// the reverted fibres. Before WP-300 both classes ASSIGNED each fibre's force to s inside the fibre
// loop (`sData[0] = fs0;`) instead of summing it, so after a revert s held the LAST fibre's
// contribution only. Every caller in the tree hid it: Domain::revertToLastCommit() ends in
// update(), and ForceBeamColumn2d/3d call setTrialSectionDeformation() right after the revert.
//
// This program calls the real classes directly and reads s and ks straight after the revert,
// with no setTrialSectionDeformation() in between. The oracle is a hand sum over the fibres, not
// the class's own setTrial. Each fibre has its own modulus E and initial stress sig0 (the probe
// material below), so every fibre contributes a different force and revertToStart() has a
// non-zero resultant to rebuild. Prints `ok <check>` / `FAIL <check>`; exits non-zero on a FAIL.
//
// Compiled with g++ by tests/test_wp300_fibersection2d_revert_cpp.py, which also builds the
// pre-WP-300 source as a mutant and requires this program to FAIL on it.

#include <cmath>
#include <cstdio>
#include <cstring>

#include <DummyStream.h>
#include <FiberSection2d.h>
#include <FiberSection2dThermal.h>
#include <Information.h>
#include <Matrix.h>
#include <UniaxialFiber2d.h>
#include <UniaxialMaterial.h>
#include <Vector.h>
#include <elementAPI.h>

// ---------------------------------------------------------------------------------------------
// Stubs: the interpreter, LAPACK and the fork's thread symbols. Nothing here calls them; the
// OPS_* parsers in the linked sources are never run.
// ---------------------------------------------------------------------------------------------
class SectionRepres;
static DummyStream dserr;
OPS_Stream *opserrPtr = &dserr;
thread_local int ladruno_tlInRegion = 0;
thread_local long long ladruno_tlLoopId = 0;
void ladruno_outputLock(void) {}
void ladruno_outputUnlock(void) {}
void ladrunoAsdConcrete1DResetStorage(void) {}
SectionRepres *OPS_getSectionRepres(int) { return 0; }
Domain *OPS_GetDomain(void) { return 0; }

extern "C" {
int OPS_GetNumRemainingInputArgs(void) { return 0; }
int OPS_GetIntInput(int *, int *) { return -1; }
int OPS_GetDoubleInput(int *, double *) { return -1; }
const char *OPS_GetString(void) { return ""; }
int OPS_SetIntOutput(int *, int *, bool) { return 0; }
int OPS_SetDoubleOutput(int *, double *, bool) { return 0; }
int OPS_SetString(const char *) { return 0; }
int OPS_SetStringList(std::vector<const char *> &) { return 0; }
// LAPACK, under the names and return type Matrix.cpp declares on each platform (`#ifdef _WIN32`
// there): upper case on Windows, lower case with a trailing underscore elsewhere (Zone-A is
// Ubuntu). Matrix::Solve / Invert are never reached by this check.
#ifdef _WIN32
int DGESV(int *, int *, double *, int *, int *, double *, int *, int *info) { *info = -99; return 0; }
int DGETRF(int *, int *, double *, int *, int *, int *info) { *info = -99; return 0; }
int DGETRI(int *, double *, int *, int *, double *, int *, int *info) { *info = -99; return 0; }
#else
int dgesv_(int *, int *, double *, int *, int *, double *, int *, int *info) { *info = -99; return 0; }
int dgetrf_(int *, int *, double *, int *, int *, int *info) { *info = -99; return 0; }
int dgetri_(int *, double *, int *, int *, double *, int *, int *info) { *info = -99; return 0; }
#endif
}

// ---------------------------------------------------------------------------------------------
// Probe material: sigma = E * eps + sig0, tangent E, with a trial and a committed strain.
// ---------------------------------------------------------------------------------------------
class RevertProbe : public UniaxialMaterial
{
 public:
  RevertProbe(int tag, double E_, double s0_)
    : UniaxialMaterial(tag, 0), E(E_), sig0(s0_), eps(0.0), epsC(0.0) {}
  int setTrialStrain(double strain, double = 0.0) { eps = strain; return 0; }
  double getStrain(void) { return eps; }
  double getStress(void) { return E * eps + sig0; }
  double getTangent(void) { return E; }
  double getInitialTangent(void) { return E; }
  int commitState(void) { epsC = eps; return 0; }
  int revertToLastCommit(void) { eps = epsC; return 0; }
  int revertToStart(void) { eps = 0.0; epsC = 0.0; return 0; }
  UniaxialMaterial *getCopy(void)
  {
    RevertProbe *c = new RevertProbe(this->getTag(), E, sig0);
    c->eps = eps;
    c->epsC = epsC;
    return c;
  }
  int sendSelf(int, Channel &) { return 0; }
  int recvSelf(int, Channel &, FEM_ObjectBroker &) { return 0; }
  void Print(OPS_Stream &, int = 0) {}
  // FiberSection2dThermal asks for these; with no temperature load the probe has no elongation.
  int getVariable(const char *variable, Information &info)
  {
    if (strcmp(variable, "ThermalElongation") == 0) { info.theDouble = 0.0; return 0; }
    return -1;
  }

 private:
  double E, sig0, eps, epsC;
};

// ---------------------------------------------------------------------------------------------
// The section under test: 4 fibres, each with its own y, A, E and sig0.
// ---------------------------------------------------------------------------------------------
static const int NF = 4;
static const double Y[NF] = {-0.30, -0.10, 0.15, 0.40};   // yBar != 0
static const double A[NF] = {0.020, 0.030, 0.025, 0.015};
static const double E[NF] = {200.0, 30.0, 150.0, 45.0};
static const double S0[NF] = {0.50, -0.20, 0.30, -0.40};

static double yBar()
{
  double Q = 0.0, At = 0.0;
  for (int i = 0; i < NF; i++) { Q += Y[i] * A[i]; At += A[i]; }
  return Q / At;
}

// The fibre strain FiberSection2d uses: eps = e0 - (y - yBar) * kappa.
static double fibreStrain(int i, const double e[2]) { return e[0] - (Y[i] - yBar()) * e[1]; }

// Oracle: s = sum(sigma_i A_i, -y_i sigma_i A_i), ks = sum of E_i A_i [1 -y; -y y^2].
static void oracle(const double e[2], double s[2], double k[4])
{
  s[0] = s[1] = 0.0;
  k[0] = k[1] = k[2] = k[3] = 0.0;
  for (int i = 0; i < NF; i++) {
    const double y = Y[i] - yBar();
    const double sig = E[i] * fibreStrain(i, e) + S0[i];
    s[0] += sig * A[i];
    s[1] += -y * sig * A[i];
    k[0] += E[i] * A[i];
    k[1] += -y * E[i] * A[i];
    k[3] += y * y * E[i] * A[i];
  }
  k[2] = k[1];
}

// What the pre-WP-300 loop left in s: the last fibre's force only.
static void lastFibreOnly(const double e[2], double s[2])
{
  const int i = NF - 1;
  const double y = Y[i] - yBar();
  const double sig = E[i] * fibreStrain(i, e) + S0[i];
  s[0] = sig * A[i];
  s[1] = -y * sig * A[i];
}

static int nFail = 0;

static void check(const char *sec, const char *what, bool ok, const char *detail = "")
{
  if (ok)
    std::printf("ok %s/%s\n", sec, what);
  else {
    std::printf("FAIL %s/%s %s\n", sec, what, detail);
    nFail++;
  }
}

static bool close(double a, double b)
{
  return std::fabs(a - b) <= 1e-12 * (1.0 + std::fabs(a) + std::fabs(b));
}

static bool sameS(const Vector &s, const double ref[2]) { return close(s(0), ref[0]) && close(s(1), ref[1]); }

static bool sameK(const Matrix &k, const double ref[4])
{
  return close(k(0, 0), ref[0]) && close(k(1, 0), ref[1]) && close(k(0, 1), ref[2]) &&
         close(k(1, 1), ref[3]);
}

static void detailS(char *buf, size_t n, const Vector &s, const double ref[2])
{
  std::snprintf(buf, n, "got (%.15g, %.15g) want (%.15g, %.15g)", s(0), s(1), ref[0], ref[1]);
}

// One section class, as a SectionForceDeformation built from fibres.
static void runCase(const char *sec, SectionForceDeformation &theSec)
{
  char buf[256];
  const double e1[2] = {1.0e-3, 2.0e-3};    // committed
  const double e2[2] = {-4.0e-3, 5.0e-3};   // trial, then reverted
  const double e0[2] = {0.0, 0.0};          // the start state (sig0 only)

  double s1[2], k1[4], s2[2], k2[4], sStart[2], kStart[4], sLast[2];
  oracle(e1, s1, k1);
  oracle(e2, s2, k2);
  oracle(e0, sStart, kStart);

  // Non-vacuity: the committed state differs from the trial state, and from the pre-WP-300
  // last-fibre-only value, so an assignment in the loop cannot pass by accident.
  lastFibreOnly(e1, sLast);
  check(sec, "VACUOUS unless the committed s differs from the last fibre's force",
        !close(s1[0], sLast[0]) && !close(s1[1], sLast[1]));
  lastFibreOnly(e0, sLast);
  check(sec, "VACUOUS unless the start s differs from the last fibre's force",
        !close(sStart[0], sLast[0]) && !close(sStart[1], sLast[1]));
  check(sec, "VACUOUS unless the trial s differs from the committed s",
        !close(s1[0], s2[0]) && !close(s1[1], s2[1]));

  Vector v(2);
  v(0) = e1[0]; v(1) = e1[1];
  theSec.setTrialSectionDeformation(v);
  detailS(buf, sizeof buf, theSec.getStressResultant(), s1);
  check(sec, "setTrial sums the fibres (oracle)", sameS(theSec.getStressResultant(), s1), buf);
  check(sec, "setTrial tangent (oracle)", sameK(theSec.getSectionTangent(), k1));
  theSec.commitState();

  v(0) = e2[0]; v(1) = e2[1];
  theSec.setTrialSectionDeformation(v);
  check(sec, "a new trial moves s", sameS(theSec.getStressResultant(), s2));

  // The regression: read s and ks straight after the revert, no setTrial in between.
  theSec.revertToLastCommit();
  detailS(buf, sizeof buf, theSec.getStressResultant(), s1);
  check(sec, "revertToLastCommit rebuilds the committed resultant",
        sameS(theSec.getStressResultant(), s1), buf);
  check(sec, "revertToLastCommit rebuilds the committed tangent",
        sameK(theSec.getSectionTangent(), k1));

  // A second revert with no trial in between is idempotent.
  theSec.revertToLastCommit();
  check(sec, "a second revertToLastCommit keeps the resultant", sameS(theSec.getStressResultant(), s1));

  v(0) = e2[0]; v(1) = e2[1];
  theSec.setTrialSectionDeformation(v);
  theSec.revertToStart();
  detailS(buf, sizeof buf, theSec.getStressResultant(), sStart);
  check(sec, "revertToStart rebuilds the start resultant",
        sameS(theSec.getStressResultant(), sStart), buf);
  check(sec, "revertToStart rebuilds the start tangent", sameK(theSec.getSectionTangent(), kStart));
}

int main()
{
  RevertProbe *mats[NF];
  Fiber *fibers[NF];
  for (int i = 0; i < NF; i++) {
    mats[i] = new RevertProbe(i + 1, E[i], S0[i]);
    fibers[i] = new UniaxialFiber2d(i + 1, *mats[i], A[i], Y[i]);
  }

  {
    FiberSection2d sec(1, NF, fibers);
    runCase("FiberSection2d", sec);
  }
  {
    FiberSection2dThermal sec(2, NF, fibers);
    runCase("FiberSection2dThermal", sec);
  }

  for (int i = 0; i < NF; i++) {
    delete fibers[i];
    delete mats[i];
  }

  if (nFail == 0)
    std::printf("WP-300 REVERT GATE: PASS\n");
  else
    std::printf("WP-300 REVERT GATE: %d FAIL\n", nFail);
  return nFail == 0 ? 0 : 1;
}
