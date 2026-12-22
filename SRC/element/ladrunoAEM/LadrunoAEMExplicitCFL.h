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
#include <unordered_map>
#include <vector>

namespace LadrunoAEMExplicitCFL {

struct InterfaceCFLBounds {
  double undampedDt = -1.0;
  double dampedDt = -1.0;
};

// Per-node active stiffness-element counts and lumped element-carried mass
// gathered once per CFL pass (ADR 310 D1 / Round 19 P1 / Round 20 P1).
struct NodeMassDegreeInfo {
  int degStiff = 0;  // all active non-RigidBody elements touching node
  int degAem = 0;    // active LadrunoAEMInterface2D/3D touching node
  double elemMass[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
};

inline bool isAemInterfaceClassTag(int classTag)
{
  return classTag == ELE_TAG_LadrunoAEMInterface2D ||
         classTag == ELE_TAG_LadrunoAEMInterface3D;
}

// Scatter an element's lumped diagonal mass onto nodes that also host an
// active Mode-A AEM interface. Returns true if any positive mass was scattered
// onto a shared AEM node.
inline bool scatterElementMassToAemNodes(
    Element* e,
    const double* mdiag,
    int n,
    std::unordered_map<int, NodeMassDegreeInfo>& infoByNode)
{
  if (e == nullptr || mdiag == nullptr || n <= 0) {
    return false;
  }
  Node** nds = e->getNodePtrs();
  const int numNodes = e->getNumExternalNodes();
  if (nds == nullptr || numNodes <= 0) {
    return false;
  }
  int totalNdf = 0;
  for (int a = 0; a < numNodes; ++a) {
    if (nds[a] == nullptr) {
      return false;
    }
    totalNdf += nds[a]->getNumberDOF();
  }
  if (totalNdf != n) {
    return false;
  }

  bool touchedAem = false;
  int pos = 0;
  for (int a = 0; a < numNodes; ++a) {
    Node* nd = nds[a];
    const int ndf = nd->getNumberDOF();
    const auto it = infoByNode.find(nd->getTag());
    if (it != infoByNode.end() && it->second.degAem > 0) {
      const int dMax = (ndf < 6) ? ndf : 6;
      for (int d = 0; d < dMax; ++d) {
        const double md = mdiag[pos + d];
        if (md > 0.0 && std::isfinite(md)) {
          it->second.elemMass[d] += md;
          touchedAem = true;
        }
      }
    }
    pos += ndf;
  }
  return touchedAem;
}

// Build per-node active stiffness-element degree and element-carried mass map
// in O(N_elem) (Round 19 P1 + Round 20 P1).
// LumpFn signature: void(Element* e, const Matrix& M, double* mdiag)
template <typename LumpFn>
inline void buildNodeMassDegreeMap(
    const std::vector<Element*>& elemList,
    std::unordered_map<int, NodeMassDegreeInfo>& infoByNode,
    LumpFn&& lumpFn)
{
  infoByNode.clear();
  infoByNode.reserve(elemList.size() + 1);
  for (size_t ei = 0; ei < elemList.size(); ++ei) {
    Element* e = elemList[ei];
    if (e == nullptr || !e->isActive()) {
      continue;
    }
    const int ct = e->getClassTag();
    if (ct == ELE_TAG_LadrunoRigidBody) {
      continue;
    }
    const bool isAem = isAemInterfaceClassTag(ct);
    const ID& ext = e->getExternalNodes();
    const int nExt = ext.Size();
    for (int i = 0; i < nExt; ++i) {
      const int nt = ext(i);
      bool dup = false;
      for (int j = 0; j < i; ++j) {
        if (ext(j) == nt) {
          dup = true;
          break;
        }
      }
      if (!dup) {
        NodeMassDegreeInfo& info = infoByNode[nt];
        ++info.degStiff;
        if (isAem) {
          ++info.degAem;
        }
      }
    }
  }

  // Second pass (sparse): gather lumped element mass ONLY for active non-AEM
  // elements that share at least one node with an active AEM interface.
  // Pure-AEM models execute zero getMass() calls here.
  std::vector<double> mdiagBuf;
  for (size_t ei = 0; ei < elemList.size(); ++ei) {
    Element* e = elemList[ei];
    if (e == nullptr || !e->isActive()) {
      continue;
    }
    const int ct = e->getClassTag();
    if (ct == ELE_TAG_LadrunoRigidBody || isAemInterfaceClassTag(ct)) {
      continue;
    }
    const ID& ext = e->getExternalNodes();
    const int nExt = ext.Size();
    bool sharesAemNode = false;
    for (int i = 0; i < nExt; ++i) {
      const auto it = infoByNode.find(ext(i));
      if (it != infoByNode.end() && it->second.degAem > 0) {
        sharesAemNode = true;
        break;
      }
    }
    if (!sharesAemNode) {
      continue;
    }
    const Matrix& M = e->getMass();
    const int n = M.noRows();
    if (n <= 0 || M.noCols() != n) {
      continue;
    }
    mdiagBuf.resize(static_cast<size_t>(n));
    lumpFn(e, M, mdiagBuf.data());
    scatterElementMassToAemNodes(e, mdiagBuf.data(), n, infoByNode);
  }
}

// Conservation-of-mass-budget scaling for a non-AEM element's lumped diagonal
// mass on any node shared with active AEM interfaces (Round 20 P1):
//   non-AEM share = (degStiff - degAem) / degStiff
//   each AEM interface share = 1 / degStiff of (M_node + M_elem)
// Summing across all elements touching the node gives:
//   ((degStiff - degAem)/degStiff)*M_elem + (degAem/degStiff)*(M_node + M_elem)
//   = M_elem + (degAem/degStiff)*M_node <= M_tot (never double-spent).
inline void scaleNonAemElementMassOnSharedNodes(
    Element* e,
    double* mdiag,
    int n,
    const std::unordered_map<int, NodeMassDegreeInfo>& infoByNode)
{
  if (e == nullptr || mdiag == nullptr || n <= 0) {
    return;
  }
  Node** nds = e->getNodePtrs();
  const int numNodes = e->getNumExternalNodes();
  if (nds == nullptr || numNodes <= 0) {
    return;
  }
  int totalNdf = 0;
  for (int a = 0; a < numNodes; ++a) {
    if (nds[a] == nullptr) {
      return;
    }
    totalNdf += nds[a]->getNumberDOF();
  }
  if (totalNdf != n) {
    return;
  }

  int pos = 0;
  for (int a = 0; a < numNodes; ++a) {
    Node* nd = nds[a];
    const int ndf = nd->getNumberDOF();
    const auto it = infoByNode.find(nd->getTag());
    if (it != infoByNode.end() && it->second.degAem > 0 &&
        it->second.degStiff > it->second.degAem) {
      const double scale =
          static_cast<double>(it->second.degStiff - it->second.degAem) /
          static_cast<double>(it->second.degStiff);
      for (int d = 0; d < ndf; ++d) {
        mdiag[pos + d] *= scale;
      }
    }
    pos += ndf;
  }
}

// Conservative scaling factor for a self-reporting non-AEM element (e.g. a
// bipenalty coupling) that itself contributes positive mass onto a node shared
// with active AEM interfaces. Returns 1.0 when the element contributes no
// mass to any shared AEM node.
inline double selfReportMassScaleOnSharedNodes(
    Element* e,
    const std::unordered_map<int, NodeMassDegreeInfo>& infoByNode)
{
  if (e == nullptr) {
    return 1.0;
  }
  const ID& ext = e->getExternalNodes();
  const int nExt = ext.Size();
  bool sharesAem = false;
  for (int i = 0; i < nExt; ++i) {
    const auto it = infoByNode.find(ext(i));
    if (it != infoByNode.end() && it->second.degAem > 0 &&
        it->second.degStiff > it->second.degAem) {
      sharesAem = true;
      break;
    }
  }
  if (!sharesAem) {
    return 1.0;
  }
  const Matrix& M = e->getMass();
  const int n = M.noRows();
  if (n <= 0 || M.noCols() != n) {
    return 1.0;
  }
  Node** nds = e->getNodePtrs();
  const int numNodes = e->getNumExternalNodes();
  if (nds == nullptr || numNodes <= 0) {
    return 1.0;
  }
  int totalNdf = 0;
  for (int a = 0; a < numNodes; ++a) {
    if (nds[a] == nullptr) {
      return 1.0;
    }
    totalNdf += nds[a]->getNumberDOF();
  }
  if (totalNdf != n) {
    return 1.0;
  }

  double minScale = 1.0;
  int pos = 0;
  for (int a = 0; a < numNodes; ++a) {
    Node* nd = nds[a];
    const int ndf = nd->getNumberDOF();
    const auto it = infoByNode.find(nd->getTag());
    if (it != infoByNode.end() && it->second.degAem > 0 &&
        it->second.degStiff > it->second.degAem) {
      bool hasMassHere = false;
      for (int d = 0; d < ndf; ++d) {
        if (M(pos + d, pos + d) > 0.0) {
          hasMassHere = true;
          break;
        }
      }
      if (hasMassHere) {
        const double s =
            static_cast<double>(it->second.degStiff - it->second.degAem) /
            static_cast<double>(it->second.degStiff);
        if (s < minScale) {
          minScale = s;
        }
      }
    }
    pos += ndf;
  }
  return std::sqrt(minScale);
}

inline void countStiffnessDegreesAndElemMass(
    Domain* theDomain,
    int nodeTag0,
    int nodeTag1,
    int ndofNode,
    int& deg0,
    int& deg1,
    double elemMass0[6],
    double elemMass1[6])
{
  deg0 = 0;
  deg1 = 0;
  for (int d = 0; d < 6; ++d) {
    elemMass0[d] = 0.0;
    elemMass1[d] = 0.0;
  }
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
    const int ct = e->getClassTag();
    if (ct == ELE_TAG_LadrunoRigidBody) {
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
    if ((hit0 || hit1) && !isAemInterfaceClassTag(ct)) {
      const Matrix& M = e->getMass();
      const int n = M.noRows();
      Node** nds = e->getNodePtrs();
      const int numNodes = e->getNumExternalNodes();
      if (n > 0 && M.noCols() == n && nds != nullptr && numNodes > 0) {
        int totalNdf = 0;
        bool ok = true;
        for (int a = 0; a < numNodes; ++a) {
          if (nds[a] == nullptr) {
            ok = false;
            break;
          }
          totalNdf += nds[a]->getNumberDOF();
        }
        if (ok && totalNdf == n) {
          int pos = 0;
          for (int a = 0; a < numNodes; ++a) {
            Node* nd = nds[a];
            const int ndf = nd->getNumberDOF();
            const int nt = nd->getTag();
            const int dMax = (ndf < ndofNode) ? ndf : ndofNode;
            if (nt == nodeTag0) {
              for (int d = 0; d < dMax; ++d) {
                const double md = M(pos + d, pos + d);
                if (md > 0.0 && std::isfinite(md)) {
                  elemMass0[d] += md;
                }
              }
            }
            if (nt == nodeTag1) {
              for (int d = 0; d < dMax; ++d) {
                const double md = M(pos + d, pos + d);
                if (md > 0.0 && std::isfinite(md)) {
                  elemMass1[d] += md;
                }
              }
            }
            pos += ndf;
          }
        }
      }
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

// Compute conservative undamped and Rayleigh-damped explicit central-difference
// critical time steps for a 2-node AEM interface element (ndofNode = 3 for 2D,
// 6 for 3D) given precomputed active stiffness-element degrees deg0, deg1 and
// element-carried lumped masses elemMass0, elemMass1 (Round 20 P1).
inline InterfaceCFLBounds computeInterfaceCriticalTimeStepFromDegrees(
    Node* node0,
    Node* node1,
    int ndofNode,
    int deg0,
    int deg1,
    const double* elemMass0,
    const double* elemMass1,
    const Matrix& Ki,
    const Matrix& Kt,
    const Vector& rayleighFactors)
{
  InterfaceCFLBounds out;
  if (node0 == nullptr || node1 == nullptr) {
    return out;
  }
  if (ndofNode != 3 && ndofNode != 6) {
    return out;
  }

  const Matrix& M0 = node0->getMass();
  const Matrix& M1 = node1->getMass();
  const bool haveM0 = (M0.noRows() >= ndofNode && M0.noCols() >= ndofNode);
  const bool haveM1 = (M1.noRows() >= ndofNode && M1.noCols() >= ndofNode);

  const int d0 = (deg0 > 0) ? deg0 : 1;
  const int d1 = (deg1 > 0) ? deg1 : 1;
  double mdiag[12];
  const double invDeg0 = 1.0 / static_cast<double>(d0);
  const double invDeg1 = 1.0 / static_cast<double>(d1);
  bool anyPositive = false;
  for (int i = 0; i < ndofNode; ++i) {
    const double mn0 = (haveM0 && M0(i, i) > 0.0 && std::isfinite(M0(i, i))) ? M0(i, i) : 0.0;
    const double mn1 = (haveM1 && M1(i, i) > 0.0 && std::isfinite(M1(i, i))) ? M1(i, i) : 0.0;
    const double me0 = (elemMass0 != nullptr && elemMass0[i] > 0.0 && std::isfinite(elemMass0[i])) ? elemMass0[i] : 0.0;
    const double me1 = (elemMass1 != nullptr && elemMass1[i] > 0.0 && std::isfinite(elemMass1[i])) ? elemMass1[i] : 0.0;
    const double m0i = (mn0 + me0) * invDeg0;
    const double m1i = (mn1 + me1) * invDeg1;
    mdiag[i] = (m0i > 0.0 && std::isfinite(m0i)) ? m0i : 0.0;
    mdiag[ndofNode + i] = (m1i > 0.0 && std::isfinite(m1i)) ? m1i : 0.0;
    if (mdiag[i] > 0.0 || mdiag[ndofNode + i] > 0.0) {
      anyPositive = true;
    }
  }
  if (!anyPositive) {
    return out;
  }

  const int n = 2 * ndofNode;
  const double lamInit = maxGenEigenvalueDiagM(Ki, mdiag, n);
  const double lamTang = maxGenEigenvalueDiagM(Kt, mdiag, n);
  const double lamMax = std::max(lamInit, lamTang);
  if (!(lamMax > 0.0) || !std::isfinite(lamMax)) {
    return out;
  }

  const double wMax = std::sqrt(lamMax);
  const double undampedDt = 2.0 / wMax;
  double alphaM = 0.0;
  double betaK = 0.0;
  if (rayleighFactors.Size() >= 4) {
    alphaM = std::max(0.0, rayleighFactors(0));
    betaK = std::max(0.0, rayleighFactors(1) + rayleighFactors(2) + rayleighFactors(3));
  }
  const double xi = 0.5 * (alphaM / wMax + betaK * wMax);
  const double dampedDt = undampedDt * (std::sqrt(1.0 + xi * xi) - xi);
  if (undampedDt > 0.0 && std::isfinite(undampedDt)) {
    out.undampedDt = undampedDt;
  }
  if (dampedDt > 0.0 && std::isfinite(dampedDt)) {
    out.dampedDt = dampedDt;
  }
  return out;
}

// O(1) pass-level entry point using a prebuilt node->(degree, elemMass) map
// (Round 19 P1 + Round 20 P1).
inline InterfaceCFLBounds computeInterfaceCriticalTimeStepWithMap(
    const std::unordered_map<int, NodeMassDegreeInfo>& infoByNode,
    Node* node0,
    Node* node1,
    int ndofNode,
    const Matrix& Ki,
    const Matrix& Kt,
    const Vector& rayleighFactors)
{
  if (node0 == nullptr || node1 == nullptr) {
    return InterfaceCFLBounds();
  }
  int deg0 = 1;
  int deg1 = 1;
  const double* em0 = nullptr;
  const double* em1 = nullptr;
  const auto it0 = infoByNode.find(node0->getTag());
  if (it0 != infoByNode.end()) {
    if (it0->second.degStiff > 0) deg0 = it0->second.degStiff;
    em0 = it0->second.elemMass;
  }
  const auto it1 = infoByNode.find(node1->getTag());
  if (it1 != infoByNode.end()) {
    if (it1->second.degStiff > 0) deg1 = it1->second.degStiff;
    em1 = it1->second.elemMass;
  }
  return computeInterfaceCriticalTimeStepFromDegrees(
      node0, node1, ndofNode, deg0, deg1, em0, em1, Ki, Kt, rayleighFactors);
}

// Standalone one-off entry point (used by getExplicitCriticalTimeStep() and
// eleResponse(..., "dtcr")). Performs a live O(N_elem) walk so deactivateElements
// takes effect immediately without mutating Domain::hasDomainChangedFlag, and
// includes element-carried diagonal mass on shared nodes (Round 20 P1).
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
  int deg0 = 1;
  int deg1 = 1;
  double elemMass0[6];
  double elemMass1[6];
  countStiffnessDegreesAndElemMass(
      theDomain, node0->getTag(), node1->getTag(), ndofNode,
      deg0, deg1, elemMass0, elemMass1);
  return computeInterfaceCriticalTimeStepFromDegrees(
             node0, node1, ndofNode, deg0, deg1, elemMass0, elemMass1,
             Ki, Kt, rayleighFactors)
      .dampedDt;
}

}  // namespace LadrunoAEMExplicitCFL

#endif  // LadrunoAEMExplicitCFL_h
