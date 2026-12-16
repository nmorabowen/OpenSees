// LADRUNO-HEADER-START
// ==========================================================================
//
//   ▄█          ▄████████ ████████▄     ▄████████ ███    █▄  ███▄▄▄▄    ▄██████▄
//  ███         ███    ███ ███   ▀███   ███    ███ ███    ███ ███▀▀▀██▄ ███    ███
//  ███         ███    ███ ███    ███   ███    ███ ███    ███ ███   ███ ███    ███
//  ███         ███    ███ ███    ███  ▄███▄▄▄▄██▀ ███    ███ ███   ███ ███    ███
//  ███       ▀███████████ ███    ███ ▀▀███▀▀▀▀▀   ███    ███ ███   ███ ███    ███
//  ███         ███    ███ ███    ███ ▀███████████ ███    ███ ███   ███ ███    ███
//  ███▌    ▄   ███    ███ ███   ▄███   ███    ███ ███    ███ ███   ███ ███    ███
//  █████▄▄██   ███    █▀  ████████▀    ███    ███ ████████▀   ▀█   █▀   ▀██████▀
//  ▀                                   ███    ███
//
//  Ladruno — a research fork of OpenSees
//  Created by:  Nicolas Mora Bowen  ·  Patricio Palacios  ·  José Abell  ·  Guppi
//
// Header auto-stamped by Ladruno_scripts/stamp_headers.py (art: banner_ASCII.txt).
// Do not hand-edit between the markers; edit the script/art and re-run instead.
// ==========================================================================
// LADRUNO-HEADER-END

// LadrunoAEMExplicitCFL.h — header-only, thread-safe explicit CFL helper for
// Domain-native Mode-A AEM interface elements (LadrunoAEMInterface2D / 3D,
// ADR 310 D1).
//
// Computes a rigorous conservative explicit central-difference critical time
// step from the local interface stiffness (Ki_ and K_) and the two connected
// block nodes' diagonal mass matrices divided by each node's total active
// stiffness-element degree (element eigenvalue inequality, ADR 310 D1):
//   1. Count every active stiffness-contributing Element incident on node k
//      (all active elements referencing node k except zero-stiffness
//      ELE_TAG_LadrunoRigidBody).
//   2. Form the positive-mass similarity-scaled symmetric matrix
//      A_{ab} = 0.5*(K_{ia,ib} + K_{ib,ia}) / sqrt(m_{ia} * m_{ib})
//      (dimensionally exact [s^-2] across translational and rotational DOFs).
//   3. Solve for lambda_max(A) via cyclic Jacobi rotations (exact to ~1e-13
//      for p <= 12; zero LAPACK link dependency, zero static mutable state).
//   4. Take max(lambda_init, lambda_tang) and apply the exact central-difference
//      Rayleigh damping reduction dt = (2/w_max) * (sqrt(1 + xi^2) - xi).

#ifndef LadrunoAEMExplicitCFL_h
#define LadrunoAEMExplicitCFL_h

#include <Domain.h>
#include <Element.h>
#include <ElementIter.h>
#include <ID.h>
#include <Matrix.h>
#include <Node.h>
#include <Vector.h>
#include <classTags.h>

#include <algorithm>
#include <cmath>

namespace LadrunoAEMExplicitCFL {

inline void countStiffnessDegrees(
    Domain* theDomain, int nodeTag0, int nodeTag1, int& deg0, int& deg1)
{
  deg0 = 0;
  deg1 = 0;
  if (theDomain == nullptr) {
    deg0 = 1;
    deg1 = 1;
    return;
  }
  ElementIter& eles = theDomain->getElements();
  Element* e = nullptr;
  while ((e = eles()) != nullptr) {
    if (!e->isActive()) {
      continue;
    }
    if (e->getClassTag() == ELE_TAG_LadrunoRigidBody) {
      continue;
    }
    const ID& ext = e->getExternalNodes();
    const int nExt = ext.Size();
    bool hit0 = false;
    bool hit1 = false;
    for (int i = 0; i < nExt; ++i) {
      const int nt = ext(i);
      if (nt == nodeTag0) {
        hit0 = true;
      }
      if (nt == nodeTag1) {
        hit1 = true;
      }
      if (hit0 && hit1) {
        break;
      }
    }
    if (hit0) {
      ++deg0;
    }
    if (hit1) {
      ++deg1;
    }
  }
  if (deg0 <= 0) {
    deg0 = 1;
  }
  if (deg1 <= 0) {
    deg1 = 1;
  }
}

// Maximum eigenvalue of the positive-mass subblock of symmetrized K with
// diagonal mass mdiag (size n <= 12). Returns <= 0 if no positive mass or
// no positive eigenvalue exists.
inline double maxGenEigenvalueDiagM(const Matrix& K, const double* mdiag, int n)
{
  if (K.noRows() != n || K.noCols() != n || n <= 0 || n > 12) {
    return -1.0;
  }

  int active[12];
  double invSqrtM[12];
  int p = 0;
  for (int i = 0; i < n; ++i) {
    if (mdiag[i] > 0.0 && std::isfinite(mdiag[i])) {
      active[p] = i;
      invSqrtM[p] = 1.0 / std::sqrt(mdiag[i]);
      ++p;
    }
  }
  if (p == 0) {
    return -1.0;
  }

  double A[12][12];
  double diagScale = 0.0;
  for (int a = 0; a < p; ++a) {
    const int ia = active[a];
    for (int b = 0; b < p; ++b) {
      const int ib = active[b];
      const double kab = 0.5 * (K(ia, ib) + K(ib, ia));
      if (!std::isfinite(kab)) {
        return -1.0;
      }
      A[a][b] = kab * invSqrtM[a] * invSqrtM[b];
    }
    const double d = std::fabs(A[a][a]);
    if (d > diagScale) {
      diagScale = d;
    }
  }
  if (diagScale <= 0.0) {
    return -1.0;
  }

  // Cyclic Jacobi eigenvalue solver for small symmetric matrix A (p <= 12).
  const double tol = 1.0e-13 * diagScale;
  for (int sweep = 0; sweep < 50; ++sweep) {
    double maxOff = 0.0;
    for (int a = 0; a < p; ++a) {
      for (int b = a + 1; b < p; ++b) {
        const double apq = A[a][b];
        const double absApq = std::fabs(apq);
        if (absApq > maxOff) {
          maxOff = absApq;
        }
        if (absApq <= tol) {
          continue;
        }
        const double diff = A[b][b] - A[a][a];
        double t = 0.0;
        if (std::fabs(diff) <= 1.0e-30 * absApq) {
          t = (apq >= 0.0) ? 1.0 : -1.0;
        } else {
          const double tau = diff / (2.0 * apq);
          t = (tau >= 0.0)
                  ? (1.0 / (tau + std::sqrt(1.0 + tau * tau)))
                  : (-1.0 / (-tau + std::sqrt(1.0 + tau * tau)));
        }
        const double c = 1.0 / std::sqrt(1.0 + t * t);
        const double s = t * c;
        const double tauRot = s / (1.0 + c);

        A[a][a] -= t * apq;
        A[b][b] += t * apq;
        A[a][b] = 0.0;
        A[b][a] = 0.0;

        for (int k = 0; k < p; ++k) {
          if (k == a || k == b) {
            continue;
          }
          const double aka = A[k][a];
          const double akb = A[k][b];
          const double nka = aka - s * (akb + tauRot * aka);
          const double nkb = akb + s * (aka - tauRot * akb);
          A[k][a] = nka;
          A[a][k] = nka;
          A[k][b] = nkb;
          A[b][k] = nkb;
        }
      }
    }
    if (maxOff <= tol) {
      break;
    }
  }

  double lamMax = A[0][0];
  for (int a = 1; a < p; ++a) {
    if (A[a][a] > lamMax) {
      lamMax = A[a][a];
    }
  }
  return (lamMax > 0.0 && std::isfinite(lamMax)) ? lamMax : -1.0;
}

// Compute conservative explicit central-difference critical time step for a
// 2-node AEM interface element (ndofNode = 3 for 2D, 6 for 3D).
// Caller note: countStiffnessDegrees iterates theDomain->getElements() live
// (so deactivateElements takes effect immediately and Domain::hasDomainChangedFlag
// is never mutated). CriticalTimeStep and LadrunoMassScaling snapshot the element
// list before calling getExplicitCriticalTimeStep() so the shared Domain iterator
// is never clobbered mid-loop.
inline double computeInterfaceCriticalTimeStep(
    Domain* theDomain,
    Node* node0,
    Node* node1,
    int ndofNode,
    const Matrix& Ki,
    const Matrix& Kt,
    const Vector& rayleighFactors)
{
  if (theDomain == nullptr || node0 == nullptr || node1 == nullptr) {
    return -1.0;
  }
  if (ndofNode != 3 && ndofNode != 6) {
    return -1.0;
  }

  int deg0 = 1;
  int deg1 = 1;
  countStiffnessDegrees(theDomain, node0->getTag(), node1->getTag(), deg0, deg1);

  const Matrix& M0 = node0->getMass();
  const Matrix& M1 = node1->getMass();
  if (M0.noRows() < ndofNode || M1.noRows() < ndofNode) {
    return -1.0;
  }

  double mdiag[12];
  const double invDeg0 = 1.0 / static_cast<double>(deg0);
  const double invDeg1 = 1.0 / static_cast<double>(deg1);
  bool anyPositive = false;
  for (int i = 0; i < ndofNode; ++i) {
    const double m0i = M0(i, i) * invDeg0;
    const double m1i = M1(i, i) * invDeg1;
    mdiag[i] = (m0i > 0.0 && std::isfinite(m0i)) ? m0i : 0.0;
    mdiag[ndofNode + i] = (m1i > 0.0 && std::isfinite(m1i)) ? m1i : 0.0;
    if (mdiag[i] > 0.0 || mdiag[ndofNode + i] > 0.0) {
      anyPositive = true;
    }
  }
  if (!anyPositive) {
    return -1.0;
  }

  const int n = 2 * ndofNode;
  const double lamInit = maxGenEigenvalueDiagM(Ki, mdiag, n);
  const double lamTang = maxGenEigenvalueDiagM(Kt, mdiag, n);
  const double lamMax = std::max(lamInit, lamTang);
  if (!(lamMax > 0.0) || !std::isfinite(lamMax)) {
    return -1.0;
  }

  const double wMax = std::sqrt(lamMax);
  double alphaM = 0.0;
  double betaK = 0.0;
  if (rayleighFactors.Size() >= 4) {
    alphaM = std::max(0.0, rayleighFactors(0));
    betaK = std::max(0.0, rayleighFactors(1) + rayleighFactors(2) + rayleighFactors(3));
  }
  const double xi = 0.5 * (alphaM / wMax + betaK * wMax);
  const double dt = (2.0 / wMax) * (std::sqrt(1.0 + xi * xi) - xi);
  return (dt > 0.0 && std::isfinite(dt)) ? dt : -1.0;
}

}  // namespace LadrunoAEMExplicitCFL

#endif  // LadrunoAEMExplicitCFL_h
