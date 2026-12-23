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
#include <MP_Constraint.h>
#include <MP_ConstraintIter.h>
#include <Matrix.h>
#include <Node.h>
#include <OPS_Globals.h>
#include <SP_Constraint.h>
#include <SP_ConstraintIter.h>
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

// Per-node active stiffness-element counts, lumped element-carried mass, and
// rigid-body slave ownership gathered once per CFL / SMS pass (ADR 310 D1 /
// Round 19 P1 / Round 20 P1 / Round 21 R21-1, R21-2, R21-5).
struct NodeMassDegreeInfo {
  int degStiff = 0;  // all active non-RigidBody elements touching node
  int degAem = 0;    // active LadrunoAEMInterface2D/3D touching node
  int degWithMass[6] = {0, 0, 0, 0, 0, 0};  // non-RigidBody elems with m_elem(d) > 0
  double elemMass[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
  bool isRigidBodySlave = false;  // external slave of an active LadrunoRigidBody
  int rigidBodyTag = -1;
};

inline bool isAemInterfaceClassTag(int classTag)
{
  return classTag == ELE_TAG_LadrunoAEMInterface2D ||
         classTag == ELE_TAG_LadrunoAEMInterface3D;
}

// Scatter a non-AEM element's lumped diagonal mass onto all of its external
// nodes (both shared AEM nodes and far nodes, Round 21 R21-1) so every node
// knows its total element-carried mass and how many active stiffness elements
// carry positive mass on each DOF.
inline bool scatterElementMassToNodeMap(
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

  bool anyPositive = false;
  int pos = 0;
  for (int a = 0; a < numNodes; ++a) {
    Node* nd = nds[a];
    const int ndf = nd->getNumberDOF();
    const auto it = infoByNode.find(nd->getTag());
    if (it != infoByNode.end()) {
      const int dMax = (ndf < 6) ? ndf : 6;
      for (int d = 0; d < dMax; ++d) {
        const double md = mdiag[pos + d];
        if (md > 0.0 && std::isfinite(md)) {
          it->second.elemMass[d] += md;
          ++it->second.degWithMass[d];
          anyPositive = true;
        }
      }
    }
    pos += ndf;
  }
  return anyPositive;
}

// Build per-node active stiffness-element degree, element-carried mass, and
// LadrunoRigidBody slave-ownership map in O(N_elem) (Round 19-21).
// Pure-AEM models execute zero getMass() calls here.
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
    const ID& ext = e->getExternalNodes();
    const int nExt = ext.Size();
    if (ct == ELE_TAG_LadrunoRigidBody) {
      for (int i = 0; i < nExt; ++i) {
        NodeMassDegreeInfo& info = infoByNode[ext(i)];
        info.isRigidBodySlave = true;
        if (info.rigidBodyTag < 0) {
          info.rigidBodyTag = e->getTag();
        }
      }
      continue;
    }
    const bool isAem = isAemInterfaceClassTag(ct);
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

  // Second pass: gather lumped element mass for every active non-AEM,
  // non-RigidBody element (zero getMass() calls on pure-AEM models).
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
    const Matrix& M = e->getMass();
    const int n = M.noRows();
    if (n <= 0 || M.noCols() != n) {
      continue;
    }
    mdiagBuf.resize(static_cast<size_t>(n));
    lumpFn(e, M, mdiagBuf.data());
    scatterElementMassToNodeMap(e, mdiagBuf.data(), n, infoByNode);
  }
}

// Round 21 R21-5: detect an active Mode-A AEM interface whose node is a slave
// of an active slave-mode LadrunoRigidBody (which moves mass onto a private
// internal CoM node and zeros the slave's nodal mass).
inline bool findRigidBodySlaveAemConflict(
    const std::unordered_map<int, NodeMassDegreeInfo>& infoByNode,
    int& outNodeTag,
    int& outBodyTag)
{
  outNodeTag = -1;
  outBodyTag = -1;
  for (const auto& kv : infoByNode) {
    if (kv.second.degAem > 0 && kv.second.isRigidBodySlave) {
      if (outNodeTag < 0 || kv.first < outNodeTag) {
        outNodeTag = kv.first;
        outBodyTag = kv.second.rigidBodyTag;
      }
    }
  }
  return outNodeTag >= 0;
}

inline bool findDomainRigidBodySlaveAemConflict(
    Domain* theDomain,
    int& outNodeTag,
    int& outBodyTag)
{
  outNodeTag = -1;
  outBodyTag = -1;
  if (theDomain == nullptr) {
    return false;
  }
  std::unordered_map<int, int> rbSlaveToBody;
  std::vector<Element*> aemElems;
  ElementIter& eles = theDomain->getElements();
  Element* e = nullptr;
  while ((e = eles()) != nullptr) {
    if (!e->isActive()) {
      continue;
    }
    const int ct = e->getClassTag();
    if (ct == ELE_TAG_LadrunoRigidBody) {
      const ID& ext = e->getExternalNodes();
      for (int i = 0; i < ext.Size(); ++i) {
        rbSlaveToBody.emplace(ext(i), e->getTag());
      }
    } else if (isAemInterfaceClassTag(ct)) {
      aemElems.push_back(e);
    }
  }
  if (rbSlaveToBody.empty() || aemElems.empty()) {
    return false;
  }
  for (Element* ae : aemElems) {
    const ID& ext = ae->getExternalNodes();
    for (int i = 0; i < ext.Size(); ++i) {
      const int nt = ext(i);
      const auto it = rbSlaveToBody.find(nt);
      if (it != rbSlaveToBody.end()) {
        if (outNodeTag < 0 || nt < outNodeTag) {
          outNodeTag = nt;
          outBodyTag = it->second;
        }
      }
    }
  }
  return outNodeTag >= 0;
}

// Build O(N_SP) per-node bitmask of SP-constrained (fixed/prescribed) DOFs so
// zero-mass fixed far nodes (e.g. ground end of a massless truss tied to an
// AEM block node, Round 21 R21-1) do not condense out the element stiffness in
// the per-element generalized eigensolve.
inline void buildFixedDofMaskMap(
    Domain* theDomain,
    std::unordered_map<int, unsigned int>& fixedMaskByNode)
{
  fixedMaskByNode.clear();
  if (theDomain == nullptr) {
    return;
  }
  SP_ConstraintIter& sps = theDomain->getSPs();
  SP_Constraint* sp = nullptr;
  while ((sp = sps()) != nullptr) {
    const int dof = sp->getDOF_Number();
    if (dof >= 0 && dof < 32) {
      fixedMaskByNode[sp->getNodeTag()] |= (1u << static_cast<unsigned int>(dof));
    }
  }
}

// Round 23 R23-1: detect an active stiffness element in an AEM model that
// touches a zero-mass DOF constrained as an MP slave (equalDOF, rigidLink,
// rigidDiaphragm, etc.). Dropping a zero-mass DOF holds it still, whereas an
// MP slave moves with its retained master and loads the master's unbudgeted
// inertia. Refuse loudly until master-DOF mass/degree transfer is implemented.
inline bool findZeroMassMpSlaveConflict(
    Domain* theDomain,
    const std::unordered_map<int, NodeMassDegreeInfo>& infoByNode,
    int& outNodeTag,
    int& outDof,
    int& outMasterTag)
{
  outNodeTag = -1;
  outDof = -1;
  outMasterTag = -1;
  if (theDomain == nullptr) {
    return false;
  }
  MP_ConstraintIter& mps = theDomain->getMPs();
  MP_Constraint* mp = nullptr;
  while ((mp = mps()) != nullptr) {
    const int slaveTag = mp->getNodeConstrained();
    const auto it = infoByNode.find(slaveTag);
    if (it == infoByNode.end() || it->second.degStiff <= 0) {
      continue;
    }
    Node* nd = theDomain->getNode(slaveTag);
    if (nd == nullptr) {
      continue;
    }
    const int ndf = nd->getNumberDOF();
    const Matrix& Mnode = nd->getMass();
    const bool haveMnode = (Mnode.noRows() >= ndf && Mnode.noCols() >= ndf);
    const ID& cdofs = mp->getConstrainedDOFs();
    for (int k = 0; k < cdofs.Size(); ++k) {
      const int d = cdofs(k);
      if (d < 0 || d >= ndf) {
        continue;
      }
      const double mn =
          (haveMnode && Mnode(d, d) > 0.0 && std::isfinite(Mnode(d, d)))
              ? Mnode(d, d)
              : 0.0;
      const double me =
          (d < 6 && it->second.elemMass[d] > 0.0 && std::isfinite(it->second.elemMass[d]))
              ? it->second.elemMass[d]
              : 0.0;
      if (!(mn + me > 0.0)) {
        if (outNodeTag < 0 || slaveTag < outNodeTag ||
            (slaveTag == outNodeTag && d < outDof)) {
          outNodeTag = slaveTag;
          outDof = d;
          outMasterTag = mp->getNodeRetained();
        }
      }
    }
  }
  return outNodeTag >= 0;
}

// Fill local DOF drop mask (length n, 1 = drop, 0 = keep) for a non-AEM
// element in a domain containing Mode-A AEM interfaces (Round 21 R21-1 +
// Round 22 R22-1 + Round 23 R23-1):
//   1. Any DOF whose budgeted diagonal mass is zero / non-positive / non-finite
//      is dropped instead of statically condensed. For any PSD element
//      stiffness K, the kept principal subblock never under-estimates the
//      condensed stiffness (K_mm >= K_mm - K_m0 K_00^+ K_0m), so dropping
//      zero-mass DOFs is safe for free DOFs and fixed/prescribed DOFs (fix,
//      load-pattern sp). It is NOT safe for MP-constrained slave DOFs
//      (equalDOF, rigidLink, rigidDiaphragm), which move with their master
//      rather than staying still; those are refused up front by
//      findZeroMassMpSlaveConflict (R23-1).
//   2. Any SP-fixed DOF in fixedMaskByNode is also dropped (handling fixed
//      DOFs that do carry mass).
// Returns true iff at least one local DOF is marked for dropping.
inline bool fillElementDropDofMask(
    Element* e,
    const double* mdiag,
    int n,
    const std::unordered_map<int, unsigned int>& fixedMaskByNode,
    std::vector<unsigned char>& outMask)
{
  if (e == nullptr || mdiag == nullptr || n <= 0) {
    return false;
  }
  outMask.assign(static_cast<size_t>(n), 0);
  bool anyDropped = false;
  for (int i = 0; i < n; ++i) {
    if (!(mdiag[i] > 0.0) || !std::isfinite(mdiag[i])) {
      outMask[static_cast<size_t>(i)] = 1;
      anyDropped = true;
    }
  }
  if (!fixedMaskByNode.empty()) {
    Node** nds = e->getNodePtrs();
    const int numNodes = e->getNumExternalNodes();
    if (nds != nullptr && numNodes > 0) {
      int totalNdf = 0;
      bool validLayout = true;
      for (int a = 0; a < numNodes; ++a) {
        if (nds[a] == nullptr) {
          validLayout = false;
          break;
        }
        totalNdf += nds[a]->getNumberDOF();
      }
      if (validLayout && totalNdf == n) {
        int pos = 0;
        for (int a = 0; a < numNodes; ++a) {
          Node* nd = nds[a];
          const int ndf = nd->getNumberDOF();
          const auto it = fixedMaskByNode.find(nd->getTag());
          if (it != fixedMaskByNode.end()) {
            const unsigned int mask = it->second;
            for (int d = 0; d < ndf; ++d) {
              if (d < 32 && ((mask & (1u << static_cast<unsigned int>(d))) != 0u)) {
                outMask[static_cast<size_t>(pos + d)] = 1;
                anyDropped = true;
              }
            }
          }
          pos += ndf;
        }
      }
    }
  }
  return anyDropped;
}

// Exact conservation-of-mass-budget allocation for a non-AEM element's lumped
// diagonal mass in a domain containing Mode-A AEM interfaces (Round 20 P1 +
// Round 21 R21-1 & R21-2):
//   - On any (node, dof) touched by an AEM interface OR by any massless
//     stiffness element (degAem > 0 || degWithMass[d] < degStiff):
//       m_tilde(e, n, d) = (M_node(n, d) + M_elem(n, d)) / degStiff(n)
//     (exact same share every AEM interface receives; sums to M_node + M_elem
//      identically and gives every stiffness element positive mass whenever
//      total mass > 0, invariant to node_share in [0, 1]).
//   - On any FE-only (node, dof) where every incident stiffness element carries
//     positive own mass (degAem == 0 && degWithMass[d] >= degStiff):
//       m_tilde(e, n, d) = m_elem(e, n, d) + M_node(n, d) / degStiff(n)
//     (sums to M_node + M_elem identically and leaves graded FE meshes with
//      zero nodal mass bit-identical to pure-FE CFL / SMS).
inline void budgetNonAemElementMass(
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
    if (it != infoByNode.end() && it->second.degStiff > 0) {
      const NodeMassDegreeInfo& info = it->second;
      const double invDeg = 1.0 / static_cast<double>(info.degStiff);
      const Matrix& Mnode = nd->getMass();
      const bool haveMnode = (Mnode.noRows() >= ndf && Mnode.noCols() >= ndf);
      for (int d = 0; d < ndf; ++d) {
        const double mn =
            (haveMnode && Mnode(d, d) > 0.0 && std::isfinite(Mnode(d, d)))
                ? Mnode(d, d)
                : 0.0;
        if (d < 6 && (info.degAem > 0 || info.degWithMass[d] < info.degStiff)) {
          mdiag[pos + d] = (mn + info.elemMass[d]) * invDeg;
        } else {
          const double me = (mdiag[pos + d] > 0.0 && std::isfinite(mdiag[pos + d]))
                                ? mdiag[pos + d]
                                : 0.0;
          mdiag[pos + d] = me + mn * invDeg;
        }
      }
    }
    pos += ndf;
  }
}

// Conservative scaling factor for a self-reporting non-AEM element (e.g. a
// bipenalty coupling) that itself contributes positive mass onto a node where
// mass is shared with active AEM interfaces or massless elements (Round 21
// R21-1: uniform share gives each element 1/degStiff of total mass >= m_e/degStiff,
// so scaling selfDt by sqrt(1/degStiff) is unconditionally conservative).
inline double selfReportMassScaleOnSharedNodes(
    Element* e,
    const std::unordered_map<int, NodeMassDegreeInfo>& infoByNode)
{
  if (e == nullptr) {
    return 1.0;
  }
  const ID& ext = e->getExternalNodes();
  const int nExt = ext.Size();
  bool sharesPooledNode = false;
  for (int i = 0; i < nExt; ++i) {
    const auto it = infoByNode.find(ext(i));
    if (it != infoByNode.end() && it->second.degStiff > 1 && it->second.degAem > 0) {
      sharesPooledNode = true;
      break;
    }
  }
  if (!sharesPooledNode) {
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
    if (it != infoByNode.end() && it->second.degStiff > 1 && it->second.degAem > 0) {
      bool hasMassHere = false;
      for (int d = 0; d < ndf; ++d) {
        if (M(pos + d, pos + d) > 0.0) {
          hasMassHere = true;
          break;
        }
      }
      if (hasMassHere) {
        const double s = 1.0 / static_cast<double>(it->second.degStiff);
        if (s < minScale) {
          minScale = s;
        }
      }
    }
    pos += ndf;
  }
  return std::sqrt(minScale);
}

inline bool countStiffnessDegreesAndElemMass(
    Domain* theDomain,
    int nodeTag0,
    int nodeTag1,
    int ndofNode,
    int& deg0,
    int& deg1,
    double elemMass0[6],
    double elemMass1[6],
    int& conflictNodeTag,
    int& conflictBodyTag)
{
  deg0 = 0;
  deg1 = 0;
  conflictNodeTag = -1;
  conflictBodyTag = -1;
  for (int d = 0; d < 6; ++d) {
    elemMass0[d] = 0.0;
    elemMass1[d] = 0.0;
  }
  if (theDomain == nullptr) {
    deg0 = 1;
    deg1 = 1;
    return true;
  }
  ElementIter& eles = theDomain->getElements();
  Element* e = nullptr;
  while ((e = eles()) != nullptr) {
    if (!e->isActive()) {
      continue;
    }
    const int ct = e->getClassTag();
    const ID& ext = e->getExternalNodes();
    const int nExt = ext.Size();
    if (ct == ELE_TAG_LadrunoRigidBody) {
      for (int i = 0; i < nExt; ++i) {
        const int nt = ext(i);
        if (nt == nodeTag0 || nt == nodeTag1) {
          conflictNodeTag = nt;
          conflictBodyTag = e->getTag();
          return false;
        }
      }
      continue;
    }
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
  return true;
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
  int conflictNode = -1;
  int conflictBody = -1;
  if (!countStiffnessDegreesAndElemMass(
          theDomain, node0->getTag(), node1->getTag(), ndofNode,
          deg0, deg1, elemMass0, elemMass1, conflictNode, conflictBody)) {
    opserr << "ERROR LadrunoAEMExplicitCFL: active Mode-A AEM interface node "
           << conflictNode << " is a slave of LadrunoRigidBody #" << conflictBody
           << ". Slave-mode LadrunoRigidBody moves block mass to an internal CoM node "
              "and is unsupported with Mode-A AEM interfaces; put mass directly on the "
              "block node (or wait for S1-2a -blockNode mode).\n";
    return -1.0;
  }
  return computeInterfaceCriticalTimeStepFromDegrees(
             node0, node1, ndofNode, deg0, deg1, elemMass0, elemMass1,
             Ki, Kt, rayleighFactors)
      .dampedDt;
}

}  // namespace LadrunoAEMExplicitCFL

#endif  // LadrunoAEMExplicitCFL_h
