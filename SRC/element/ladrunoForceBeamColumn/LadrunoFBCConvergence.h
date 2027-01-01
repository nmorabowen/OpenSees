// Ladruno WP-299: element-state convergence test and failure diagnostic shared by
// LadrunoForceBeamColumn2d and LadrunoForceBeamColumn3d.
//
// 1. Unit-free energy test (-relTol). The nested force-based iteration accepts on
//    |dW| < tol, dW = dv . kv . dv. That is an absolute ENERGY: 1e-12 is sensible in
//    kN-m and a million times stricter in N-mm, where elements stall at dW ~ 1 N mm
//    on a 1e5 N mm problem. With -relTol the test becomes
//        |dW| <= relTol * W_ref  (or |dW| < absFloor, default 0 = off),
//    W_ref = sum_k |q_k| (|v_k| + |v_s,k|), the characteristic work of the element:
//    basic forces q times the target basic deformation v and the integrated section
//    deformations v_s. dW and W_ref are both energies, so the ratio is unit-free;
//    dW / W_ref ~ (dv / v)^2. W_ref, not dW0: a softening section makes dW0 huge
//    (1e28-1e46 seen) and a ratio to it would accept garbage.
//
// 2. Failure diagnostic. When the iteration fails, say which section went wrong and
//    why: the scaled minimum eigenvalue of every section tangent,
//        lambda_min( S sym(K_s) S ),  S = diag(1 / sqrt(K_s0,ii)),
//    is 1 for an elastic section, ~0 on a flat plateau (flexibility not invertible)
//    and < 0 for a softening one. Unit-free. Rate-limited per element.
#ifndef LadrunoFBCConvergence_h
#define LadrunoFBCConvergence_h

#include <Matrix.h>
#include <Vector.h>
#include <ID.h>
#include <SectionForceDeformation.h>
#include <OPS_Globals.h>
#include <cmath>

namespace lfbcConv {

// Failure causes (eleResponse convDiag reports the code).
enum Cause {
  CAUSE_NONE = 0,
  CAUSE_STALL = 1,           // tolerance not reached, sections well conditioned
  CAUSE_INCOMPATIBLE = 2,    // energy test met, section deformations incompatible (plateau)
  CAUSE_FLAT = 3,            // a section tangent ~singular: flexibility not invertible
  CAUSE_SOFTENING = 4,       // a section tangent indefinite (negative stiffness)
  CAUSE_SET_TRIAL = 5,       // a section refused the trial deformation
  CAUSE_ELEMENT_FLEX = 6,    // the element flexibility could not be inverted
  CAUSE_NONFINITE = 7        // a section tangent is NaN/Inf
};

// |lambda_min| below this (scaled by the initial tangent) counts as flat.
static const double flatTol = 1.0e-8;

// Characteristic work W_ref = sum_k |q_k| (|v_k| + |v_s,k|).
inline double
charWork(const Vector &q, const Vector &vTarget, const Vector &vSec)
{
  double w = 0.0;
  for (int k = 0; k < q.Size(); k++)
    w += fabs(q(k)) * (fabs(vTarget(k)) + fabs(vSec(k)));
  return w;
}

// The energy test. relTol <= 0: the legacy absolute test |dW| < tol, bit-identical.
inline bool
energyConverged(double dW, double tol, double relTol, double absFloor, double wRef)
{
  if (relTol <= 0.0)
    return fabs(dW) < tol;
  return fabs(dW) <= relTol * wRef || fabs(dW) < absFloor;
}

// Smallest eigenvalue of S sym(K) S, S = diag(1/sqrt(|K0_ii|)) (cyclic Jacobi, n
// small). Returns false if K is not finite or n is out of range.
inline bool
scaledMinEig(const Matrix &K, const Matrix &K0, double &lamMin, int &negDiag)
{
  const int n = K.noRows();
  negDiag = -1;
  if (n < 1 || n > 12 || K.noCols() != n)
    return false;
  double A[12][12];
  double s[12];
  for (int i = 0; i < n; i++) {
    double d0 = (K0.noRows() == n) ? fabs(K0(i, i)) : 0.0;
    if (!(d0 > 0.0) || !std::isfinite(d0))
      d0 = fabs(K(i, i));
    s[i] = (d0 > 0.0 && std::isfinite(d0)) ? 1.0 / sqrt(d0) : 1.0;
    if (K(i, i) < 0.0 && negDiag < 0)
      negDiag = i;
  }
  for (int i = 0; i < n; i++)
    for (int j = 0; j < n; j++) {
      double a = 0.5 * (K(i, j) + K(j, i));
      if (!std::isfinite(a))
        return false;
      A[i][j] = s[i] * a * s[j];
    }
  for (int sweep = 0; sweep < 50; sweep++) {
    double off = 0.0;
    for (int p = 0; p < n; p++)
      for (int q = p + 1; q < n; q++)
        off += A[p][q] * A[p][q];
    if (off < 1.0e-30)
      break;
    for (int p = 0; p < n; p++)
      for (int q = p + 1; q < n; q++) {
        if (fabs(A[p][q]) < 1.0e-300)
          continue;
        double theta = (A[q][q] - A[p][p]) / (2.0 * A[p][q]);
        double t = (theta >= 0.0 ? 1.0 : -1.0) / (fabs(theta) + sqrt(theta * theta + 1.0));
        double c = 1.0 / sqrt(t * t + 1.0), sn = t * c;
        for (int k = 0; k < n; k++) {
          double akp = A[k][p], akq = A[k][q];
          A[k][p] = c * akp - sn * akq;
          A[k][q] = sn * akp + c * akq;
        }
        for (int k = 0; k < n; k++) {
          double apk = A[p][k], aqk = A[q][k];
          A[p][k] = c * apk - sn * aqk;
          A[q][k] = sn * apk + c * aqk;
        }
      }
  }
  lamMin = A[0][0];
  for (int i = 1; i < n; i++)
    if (A[i][i] < lamMin)
      lamMin = A[i][i];
  return true;
}

inline const char *
responseName(int code)
{
  switch (code) {
  case SECTION_RESPONSE_P:  return "EA";
  case SECTION_RESPONSE_MZ: return "EIz";
  case SECTION_RESPONSE_MY: return "EIy";
  case SECTION_RESPONSE_VY: return "GAy";
  case SECTION_RESPONSE_VZ: return "GAz";
  case SECTION_RESPONSE_T:  return "GJ";
  default:                  return "k";
  }
}

// What the element knew when it gave up.
struct Report {
  int cause = CAUSE_NONE;
  int ip = -1;              // section (integration point, 1-based in the message)
  double lamMin = 1.0;      // scaled min eigenvalue at ip
  int negDiag = -1;         // first negative diagonal term of K_s at ip
  double dW = 0.0, dW0 = 0.0, wRef = 0.0, compatErr = 0.0;
  bool energyOk = false;    // the last iterate met the energy test
};

// Survey the sections as they are now (the failed iterate) and classify.
inline void
surveySections(SectionForceDeformation **sections, int numSections, Report &r)
{
  double worst = 1.0e300;
  int worstIp = -1, worstNeg = -1;
  bool nonFinite = false;
  for (int i = 0; i < numSections; i++) {
    double lam = 0.0;
    int neg = -1;
    const Matrix &K = sections[i]->getSectionTangent();
    Matrix Kc(K);
    const Matrix &K0 = sections[i]->getInitialTangent();
    if (!scaledMinEig(Kc, K0, lam, neg)) {
      if (Kc.noRows() >= 1 && Kc.noRows() <= 12) {
        nonFinite = true;
        worstIp = i;
        break;
      }
      continue;
    }
    if (lam < worst) {
      worst = lam;
      worstIp = i;
      worstNeg = neg;
    }
  }
  if (nonFinite) {
    r.cause = CAUSE_NONFINITE;
    r.ip = worstIp;
    return;
  }
  // A section that refused its trial deformation is named as such; the eigenvalue
  // is reported only if it is also the worst section.
  if (r.cause == CAUSE_SET_TRIAL) {
    if (r.ip == worstIp) {
      r.lamMin = worst;
      r.negDiag = worstNeg;
    }
    return;
  }
  if (worstIp >= 0) {
    r.ip = worstIp;
    r.lamMin = worst;
    r.negDiag = worstNeg;
  }
  // Element flexibility singular: a softening/flat section is the more useful name.
  if (worstIp >= 0 && worst < -flatTol)
    r.cause = CAUSE_SOFTENING;
  else if (worstIp >= 0 && fabs(worst) <= flatTol)
    r.cause = CAUSE_FLAT;
  else if (r.cause == CAUSE_ELEMENT_FLEX)
    return;
  else if (r.energyOk)
    r.cause = CAUSE_INCOMPATIBLE;
  else
    r.cause = CAUSE_STALL;
}

// Per-element thinning: report failures 1, 2, 3, then 10, 100, 1000, ...
inline bool
shouldReport(int count)
{
  if (count <= 3)
    return true;
  while (count % 10 == 0)
    count /= 10;
  return count == 1;
}

inline void
printReport(const char *cls, int tag, int failCount, double tol, double relTol,
            const Report &r, SectionForceDeformation **sections)
{
  opserr << "WARNING - " << cls << "::update - failed to get compatible element forces & deformations for element: "
         << tag << " (dW: " << r.dW << ", dW0: " << r.dW0;
  if (relTol > 0.0)
    opserr << ", |dW|/W: " << ((r.wRef > 0.0) ? fabs(r.dW) / r.wRef : 0.0) << ", relTol: " << relTol;
  else
    opserr << ", tol: " << tol;
  opserr << ", compatibility error: " << r.compatErr << ")\n";

  opserr << "  likely cause: ";
  const int ip1 = r.ip + 1;
  switch (r.cause) {
  case CAUSE_SOFTENING:
    opserr << "section softening at IP " << ip1 << " (negative tangent";
    if (r.negDiag >= 0 && sections != 0)
      opserr << ", " << responseName(sections[r.ip]->getType()(r.negDiag)) << " < 0";
    opserr << "): flexibility indefinite, a force-based element cannot follow it under element force control";
    break;
  case CAUSE_FLAT:
    opserr << "section tangent ~singular at IP " << ip1 << " (flat plateau): flexibility not invertible";
    break;
  case CAUSE_INCOMPATIBLE:
    opserr << "energy test met but section deformations incompatible with the element (plateau)";
    break;
  case CAUSE_SET_TRIAL:
    opserr << "section at IP " << ip1 << " refused the trial deformation";
    break;
  case CAUSE_ELEMENT_FLEX:
    opserr << "element flexibility not invertible";
    break;
  case CAUSE_NONFINITE:
    opserr << "section tangent at IP " << ip1 << " is not finite";
    break;
  default:
    opserr << "tolerance not reached (stall)";
    if (relTol <= 0.0)
      opserr << "; tol is an absolute energy (unit-dependent): consider -relTol";
    break;
  }
  if (r.ip >= 0 && r.cause != CAUSE_NONFINITE)
    opserr << "; IP " << ip1 << " lambda_min(K_s)/K_s0 = " << r.lamMin;
  if (failCount > 3)
    opserr << " [failure #" << failCount << " of this element; repeats thinned to 10, 100, ...]";
  opserr << "\n";
}

} // namespace lfbcConv

#endif
