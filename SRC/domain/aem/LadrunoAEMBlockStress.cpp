/* ****************************************************************** **
**    OpenSees - Open System for Earthquake Engineering Simulation    **
**          Pacific Earthquake Engineering Research Center            **
** ****************************************************************** */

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

// Ladruno (ADR-310 P4b): Domain-owned post-commit block-stress pass for
// Mode-A AEM faces with `-principal`.

#include "LadrunoAEMBlockStress.h"

#include <Domain.h>
#include <EQ_Constraint.h>
#include <EQ_ConstraintIter.h>
#include <Element.h>
#include <ElementIter.h>
#include <ID.h>
#include <MP_Constraint.h>
#include <MP_ConstraintIter.h>
#include <OPS_Globals.h>
#include <SP_Constraint.h>
#include <SP_ConstraintIter.h>
#include <classTags.h>

#include <LadrunoAEMInterface2D.h>
#include <LadrunoAEMInterface3D.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <unordered_map>

namespace {

// Relative tolerance for the geometric "looks closed" sums:
//   |sum(A * n)| <= kClosedGeomTol * sum(A)
//   max_{a,b} |sum(A * n_a * r_b) - V * delta_{ab}| <= kClosedGeomTol * V
constexpr double kClosedGeomTol = 1.0e-6;

// Relative tolerance for typed block volumes (agreement between faces, closed
// below/above, open below), loose enough that six significant digits pass.
constexpr double kTypedVolTol = 1.0e-5;

std::string fmtVol(double v)
{
  char buf[64];
  std::snprintf(buf, sizeof(buf), "%.10g", v);
  return std::string(buf);
}

}  // namespace

namespace {

// A block is usable for a 2D face tangent t0 iff the projection of t0 onto the
// held-direction subspace has norm <= 1e-6.
inline bool isBlockUsable2D(uint8_t heldMask, const double t0[2])
{
  double proj2 = 0.0;
  if ((heldMask & 1U) != 0U) proj2 += t0[0] * t0[0];
  if ((heldMask & 2U) != 0U) proj2 += t0[1] * t0[1];
  return !(proj2 > 1.0e-12);
}

// A block is usable for 3D tensor component (a, b) along tangents (ta, tb) iff
// there is no unit direction e in the held-direction subspace with both
// |ta . e| > 1e-6 and |tb . e| > 1e-6 — equivalently, not both projections of
// ta and tb onto the held-direction subspace exceed 1e-6 in norm.
inline bool isBlockUsable3DComponent(uint8_t heldMask, const double ta[3], const double tb[3])
{
  double pa2 = 0.0;
  double pb2 = 0.0;
  for (int d = 0; d < 3; ++d) {
    if ((heldMask & (1U << d)) != 0U) {
      pa2 += ta[d] * ta[d];
      pb2 += tb[d] * tb[d];
    }
  }
  return !(pa2 > 1.0e-12 && pb2 > 1.0e-12);
}

}  // namespace

LadrunoAEMBlockStress::LadrunoAEMBlockStress()
  : dirty_(true),
    hasPrincipal_(false),
    lastEleGen_(-1),
    lastGeoTag_(-1),
    notedGfII_(false),
    notedTau0_(false),
    notedNoUsable_(false),
    notedOpenVol_(false),
    notedClosedLargeVol_(false)
{
}

LadrunoAEMBlockStress::~LadrunoAEMBlockStress()
{
}

int
LadrunoAEMBlockStress::rebuild(Domain* domain, int eleGen, int geoTag)
{
  blocks2D_.clear();
  faces2D_.clear();
  nonAem2D_.clear();
  blocks3D_.clear();
  faces3D_.clear();
  nonAem3D_.clear();
  hasPrincipal_ = false;

  if (domain == nullptr) {
    dirty_ = false;
    lastEleGen_ = eleGen;
    lastGeoTag_ = geoTag;
    return 0;
  }

  // Pass 1: collect all AEM faces and check if any has -principal.
  std::vector<LadrunoAEMInterface2D*> raw2D;
  std::vector<LadrunoAEMInterface3D*> raw3D;
  bool anyPrincipal2D = false;
  bool anyPrincipal3D = false;

  ElementIter& eleIter = domain->getElements();
  Element* elePtr = nullptr;
  while ((elePtr = eleIter()) != nullptr) {
    const int ctag = elePtr->getClassTag();
    if (ctag == ELE_TAG_LadrunoAEMInterface2D) {
      LadrunoAEMInterface2D* e2 = static_cast<LadrunoAEMInterface2D*>(elePtr);
      raw2D.push_back(e2);
      if (e2->principal()) {
        anyPrincipal2D = true;
      }
    } else if (ctag == ELE_TAG_LadrunoAEMInterface3D) {
      LadrunoAEMInterface3D* e3 = static_cast<LadrunoAEMInterface3D*>(elePtr);
      raw3D.push_back(e3);
      if (e3->principal()) {
        anyPrincipal3D = true;
      }
    }
  }

  if (!anyPrincipal2D && !anyPrincipal3D) {
    hasPrincipal_ = false;
    dirty_ = false;
    lastEleGen_ = eleGen;
    lastGeoTag_ = geoTag;
    return 0;
  }

  hasPrincipal_ = true;

  std::unordered_map<int, int> nodeToBlock2D;
  std::unordered_map<int, int> nodeToBlock3D;

  auto getOrAddBlock = [](std::vector<BlockEntry>& blocks,
                          std::unordered_map<int, int>& map,
                          int nodeTag) -> int {
    auto it = map.find(nodeTag);
    if (it != map.end()) {
      return it->second;
    }
    const int idx = static_cast<int>(blocks.size());
    BlockEntry b;
    b.nodeTag = nodeTag;
    blocks.push_back(b);
    map.emplace(nodeTag, idx);
    return idx;
  };

  auto recordVolume = [](BlockEntry& blk, double vol, int eleTag) {
    if (!blk.hasVol) {
      blk.hasVol = true;
      blk.volume = vol;
      blk.firstEleTag = eleTag;
      blk.minVol = vol;
      blk.maxVol = vol;
      blk.minEleTag = eleTag;
      blk.maxEleTag = eleTag;
      return;
    }
    if (vol < blk.minVol) {
      blk.minVol = vol;
      blk.minEleTag = eleTag;
    }
    if (vol > blk.maxVol) {
      blk.maxVol = vol;
      blk.maxEleTag = eleTag;
    }
  };

  auto checkVolumeAgreement = [&](const std::vector<BlockEntry>& blocks) -> int {
    for (const BlockEntry& blk : blocks) {
      if (!blk.hasVol) continue;
      if ((blk.maxVol - blk.minVol) > kTypedVolTol * blk.maxVol) {
        opserr << "ERROR LadrunoAEM (-principal): block node " << blk.nodeTag
               << " has conflicting volumes (" << fmtVol(blk.minVol).c_str()
               << " on element " << blk.minEleTag << " vs " << fmtVol(blk.maxVol).c_str()
               << " on element " << blk.maxEleTag << ")\n";
        return -1;
      }
    }
    return 0;
  };

  // Build 2D block and face lists + check volume agreement (min vs max).
  if (anyPrincipal2D) {
    faces2D_.reserve(raw2D.size());
    for (LadrunoAEMInterface2D* e2 : raw2D) {
      if (!e2->isValid()) continue;
      const ID& nodes = e2->getExternalNodes();
      if (nodes.Size() < 2) continue;
      const int bi = getOrAddBlock(blocks2D_, nodeToBlock2D, nodes(0));
      const int bj = getOrAddBlock(blocks2D_, nodeToBlock2D, nodes(1));
      Face2DEntry fe;
      fe.ele = e2;
      fe.blockI = bi;
      fe.blockJ = bj;
      fe.principal = e2->principal();
      faces2D_.push_back(fe);
      if (fe.principal) {
        recordVolume(blocks2D_[static_cast<size_t>(bi)], e2->volI(), e2->getTag());
        recordVolume(blocks2D_[static_cast<size_t>(bj)], e2->volJ(), e2->getTag());
      }
    }
    if (checkVolumeAgreement(blocks2D_) < 0) {
      dirty_ = true;
      return -1;
    }

    // Geometric volume check (2D: V_geom = sum(A * h / 2)), checked once per
    // block at the first commit that sees it, before nodes/elements commit.
    // "looks closed" = |sum(A*n)| <= kClosedGeomTol*sum(A) and
    // sum(A*n (x) r) = V_geom*I (kClosedGeomTol = 1e-6, V_geom > 0).
    // Typed volume comparisons use kTypedVolTol = 1e-5:
    //   - looks closed & typed < V_geom*(1 - kTypedVolTol): refuse
    //   - looks closed & typed > V_geom*(1 + kTypedVolTol): one-time NOTE per model
    //   - not closed   & typed < V_geom*(1 - kTypedVolTol): one-time NOTE per model
    const size_t nb = blocks2D_.size();
    std::vector<double> sumA(nb, 0.0);
    std::vector<double> sumAnx(nb, 0.0);
    std::vector<double> sumAny(nb, 0.0);
    std::vector<double> sumNR(nb * 4, 0.0);  // [nx*rx, nx*ry, ny*rx, ny*ry]
    std::vector<double> sumV(nb, 0.0);
    for (const Face2DEntry& fe : faces2D_) {
      if (!fe.ele->isActive()) continue;
      double area = 0.0;
      double nOutI[2] = {0.0, 0.0};
      double rI[2] = {0.0, 0.0};
      double rJ[2] = {0.0, 0.0};
      if (!fe.ele->faceVolumeGeometry(area, nOutI, rI, rJ)) continue;
      const size_t bi = static_cast<size_t>(fe.blockI);
      const size_t bj = static_cast<size_t>(fe.blockJ);
      const double hI = rI[0] * nOutI[0] + rI[1] * nOutI[1];
      const double hJ = -(rJ[0] * nOutI[0] + rJ[1] * nOutI[1]);

      sumA[bi] += area;
      sumAnx[bi] += area * nOutI[0];
      sumAny[bi] += area * nOutI[1];
      sumNR[bi * 4 + 0] += area * nOutI[0] * rI[0];
      sumNR[bi * 4 + 1] += area * nOutI[0] * rI[1];
      sumNR[bi * 4 + 2] += area * nOutI[1] * rI[0];
      sumNR[bi * 4 + 3] += area * nOutI[1] * rI[1];
      sumV[bi] += 0.5 * area * hI;

      sumA[bj] += area;
      sumAnx[bj] -= area * nOutI[0];
      sumAny[bj] -= area * nOutI[1];
      sumNR[bj * 4 + 0] -= area * nOutI[0] * rJ[0];
      sumNR[bj * 4 + 1] -= area * nOutI[0] * rJ[1];
      sumNR[bj * 4 + 2] -= area * nOutI[1] * rJ[0];
      sumNR[bj * 4 + 3] -= area * nOutI[1] * rJ[1];
      sumV[bj] += 0.5 * area * hJ;
    }

    std::vector<uint8_t> alreadyChecked2D(nb, 0);
    for (const Face2DEntry& fe : faces2D_) {
      if (fe.ele->volumeSeenI()) alreadyChecked2D[static_cast<size_t>(fe.blockI)] = 1;
      if (fe.ele->volumeSeenJ()) alreadyChecked2D[static_cast<size_t>(fe.blockJ)] = 1;
    }
    int nOpenSmall = 0;
    int firstOpenNode = 0;
    int firstOpenEle = 0;
    double firstOpenTyped = 0.0;
    double firstOpenGeom = 0.0;
    int nClosedLarge = 0;
    int firstLargeNode = 0;
    int firstLargeEle = 0;
    double firstLargeTyped = 0.0;
    double firstLargeGeom = 0.0;
    for (size_t b = 0; b < nb; ++b) {
      if (!blocks2D_[b].hasVol || !(sumA[b] > 0.0)) continue;
      if (alreadyChecked2D[b] != 0U) continue;
      const double vTyped = blocks2D_[b].volume;
      const double vGeom = sumV[b];
      const double nRes = std::hypot(sumAnx[b], sumAny[b]);
      bool looksClosed = (vGeom > 0.0) && (nRes <= kClosedGeomTol * sumA[b]);
      if (looksClosed) {
        const double* M = &sumNR[b * 4];
        const double mErr = std::max(
            std::max(std::fabs(M[0] - vGeom), std::fabs(M[3] - vGeom)),
            std::max(std::fabs(M[1]), std::fabs(M[2])));
        if (mErr > kClosedGeomTol * vGeom) {
          looksClosed = false;
        }
      }
      if (looksClosed) {
        if (vTyped < vGeom * (1.0 - kTypedVolTol)) {
          opserr << "ERROR LadrunoAEM (-principal): closed 2D block node "
                 << blocks2D_[b].nodeTag << " (element " << blocks2D_[b].firstEleTag
                 << ") has typed volume " << fmtVol(vTyped).c_str()
                 << " below face-enclosed volume " << fmtVol(vGeom).c_str()
                 << " (in 2D the volume is area x thickness)\n";
          dirty_ = true;
          return -1;
        } else if (vTyped > vGeom * (1.0 + kTypedVolTol)) {
          if (nClosedLarge == 0) {
            firstLargeNode = blocks2D_[b].nodeTag;
            firstLargeEle = blocks2D_[b].firstEleTag;
            firstLargeTyped = vTyped;
            firstLargeGeom = vGeom;
          }
          ++nClosedLarge;
        }
      } else if (vGeom > 0.0 && vTyped < vGeom * (1.0 - kTypedVolTol)) {
        if (nOpenSmall == 0) {
          firstOpenNode = blocks2D_[b].nodeTag;
          firstOpenEle = blocks2D_[b].firstEleTag;
          firstOpenTyped = vTyped;
          firstOpenGeom = vGeom;
        }
        ++nOpenSmall;
      }
    }
    if (nClosedLarge > 0 && !notedClosedLargeVol_) {
      opserr << "NOTE LadrunoAEM (-principal): " << nClosedLarge
             << " closed 2D block(s) have typed volume above face-enclosed volume (first: node "
             << firstLargeNode << ", element " << firstLargeEle
             << ", typed=" << fmtVol(firstLargeTyped).c_str() << ", enclosed=" << fmtVol(firstLargeGeom).c_str()
             << "; in 2D the volume is area x thickness)\n";
      notedClosedLargeVol_ = true;
    }
    if (nOpenSmall > 0 && !notedOpenVol_) {
      opserr << "NOTE LadrunoAEM (-principal): " << nOpenSmall
             << " open 2D block(s) have typed volume below face-enclosed sum (first: node "
             << firstOpenNode << ", element " << firstOpenEle
             << ", typed=" << fmtVol(firstOpenTyped).c_str() << ", sum=" << fmtVol(firstOpenGeom).c_str() << ")\n";
      notedOpenVol_ = true;
    }
  }

  // Build 3D block and face lists + check volume agreement (min vs max).
  if (anyPrincipal3D) {
    faces3D_.reserve(raw3D.size());
    for (LadrunoAEMInterface3D* e3 : raw3D) {
      if (!e3->isValid()) continue;
      const ID& nodes = e3->getExternalNodes();
      if (nodes.Size() < 2) continue;
      const int bi = getOrAddBlock(blocks3D_, nodeToBlock3D, nodes(0));
      const int bj = getOrAddBlock(blocks3D_, nodeToBlock3D, nodes(1));
      Face3DEntry fe;
      fe.ele = e3;
      fe.blockI = bi;
      fe.blockJ = bj;
      fe.principal = e3->principal();
      faces3D_.push_back(fe);
      if (fe.principal) {
        recordVolume(blocks3D_[static_cast<size_t>(bi)], e3->volI(), e3->getTag());
        recordVolume(blocks3D_[static_cast<size_t>(bj)], e3->volJ(), e3->getTag());
      }
    }
    if (checkVolumeAgreement(blocks3D_) < 0) {
      dirty_ = true;
      return -1;
    }

    // Geometric volume check (3D: V_geom = sum(A * h / 3)), checked once per
    // block at the first commit that sees it, before nodes/elements commit.
    // "looks closed" = |sum(A*n)| <= kClosedGeomTol*sum(A) and
    // sum(A*n (x) r) = V_geom*I (kClosedGeomTol = 1e-6, V_geom > 0).
    // Typed volume comparisons use kTypedVolTol = 1e-5:
    //   - looks closed & typed < V_geom*(1 - kTypedVolTol): refuse
    //   - looks closed & typed > V_geom*(1 + kTypedVolTol): one-time NOTE per model
    //   - not closed   & typed < V_geom*(1 - kTypedVolTol): one-time NOTE per model
    const size_t nb = blocks3D_.size();
    std::vector<double> sumA(nb, 0.0);
    std::vector<double> sumAnx(nb, 0.0);
    std::vector<double> sumAny(nb, 0.0);
    std::vector<double> sumAnz(nb, 0.0);
    std::vector<double> sumNR(nb * 9, 0.0);  // row-major 3x3: n_a * r_b
    std::vector<double> sumV(nb, 0.0);
    for (const Face3DEntry& fe : faces3D_) {
      if (!fe.ele->isActive()) continue;
      double area = 0.0;
      double nOutI[3] = {0.0, 0.0, 0.0};
      double rI[3] = {0.0, 0.0, 0.0};
      double rJ[3] = {0.0, 0.0, 0.0};
      if (!fe.ele->faceVolumeGeometry(area, nOutI, rI, rJ)) continue;
      const size_t bi = static_cast<size_t>(fe.blockI);
      const size_t bj = static_cast<size_t>(fe.blockJ);
      const double hI = rI[0] * nOutI[0] + rI[1] * nOutI[1] + rI[2] * nOutI[2];
      const double hJ = -(rJ[0] * nOutI[0] + rJ[1] * nOutI[1] + rJ[2] * nOutI[2]);

      sumA[bi] += area;
      sumAnx[bi] += area * nOutI[0];
      sumAny[bi] += area * nOutI[1];
      sumAnz[bi] += area * nOutI[2];
      for (int a = 0; a < 3; ++a) {
        for (int c = 0; c < 3; ++c) {
          sumNR[bi * 9 + static_cast<size_t>(3 * a + c)] += area * nOutI[a] * rI[c];
        }
      }
      sumV[bi] += (area * hI) / 3.0;

      sumA[bj] += area;
      sumAnx[bj] -= area * nOutI[0];
      sumAny[bj] -= area * nOutI[1];
      sumAnz[bj] -= area * nOutI[2];
      for (int a = 0; a < 3; ++a) {
        for (int c = 0; c < 3; ++c) {
          sumNR[bj * 9 + static_cast<size_t>(3 * a + c)] -= area * nOutI[a] * rJ[c];
        }
      }
      sumV[bj] += (area * hJ) / 3.0;
    }

    std::vector<uint8_t> alreadyChecked3D(nb, 0);
    for (const Face3DEntry& fe : faces3D_) {
      if (fe.ele->volumeSeenI()) alreadyChecked3D[static_cast<size_t>(fe.blockI)] = 1;
      if (fe.ele->volumeSeenJ()) alreadyChecked3D[static_cast<size_t>(fe.blockJ)] = 1;
    }
    int nOpenSmall = 0;
    int firstOpenNode = 0;
    int firstOpenEle = 0;
    double firstOpenTyped = 0.0;
    double firstOpenGeom = 0.0;
    int nClosedLarge = 0;
    int firstLargeNode = 0;
    int firstLargeEle = 0;
    double firstLargeTyped = 0.0;
    double firstLargeGeom = 0.0;
    for (size_t b = 0; b < nb; ++b) {
      if (!blocks3D_[b].hasVol || !(sumA[b] > 0.0)) continue;
      if (alreadyChecked3D[b] != 0U) continue;
      const double vTyped = blocks3D_[b].volume;
      const double vGeom = sumV[b];
      const double nRes = std::sqrt(
          sumAnx[b] * sumAnx[b] + sumAny[b] * sumAny[b] + sumAnz[b] * sumAnz[b]);
      bool looksClosed = (vGeom > 0.0) && (nRes <= kClosedGeomTol * sumA[b]);
      if (looksClosed) {
        const double* M = &sumNR[b * 9];
        double mErr = 0.0;
        for (int a = 0; a < 3; ++a) {
          for (int c = 0; c < 3; ++c) {
            const double target = (a == c) ? vGeom : 0.0;
            const double diff = std::fabs(M[3 * a + c] - target);
            if (diff > mErr) mErr = diff;
          }
        }
        if (mErr > kClosedGeomTol * vGeom) {
          looksClosed = false;
        }
      }
      if (looksClosed) {
        if (vTyped < vGeom * (1.0 - kTypedVolTol)) {
          opserr << "ERROR LadrunoAEM (-principal): closed 3D block node "
                 << blocks3D_[b].nodeTag << " (element " << blocks3D_[b].firstEleTag
                 << ") has typed volume " << fmtVol(vTyped).c_str()
                 << " below face-enclosed volume " << fmtVol(vGeom).c_str() << "\n";
          dirty_ = true;
          return -1;
        } else if (vTyped > vGeom * (1.0 + kTypedVolTol)) {
          if (nClosedLarge == 0) {
            firstLargeNode = blocks3D_[b].nodeTag;
            firstLargeEle = blocks3D_[b].firstEleTag;
            firstLargeTyped = vTyped;
            firstLargeGeom = vGeom;
          }
          ++nClosedLarge;
        }
      } else if (vGeom > 0.0 && vTyped < vGeom * (1.0 - kTypedVolTol)) {
        if (nOpenSmall == 0) {
          firstOpenNode = blocks3D_[b].nodeTag;
          firstOpenEle = blocks3D_[b].firstEleTag;
          firstOpenTyped = vTyped;
          firstOpenGeom = vGeom;
        }
        ++nOpenSmall;
      }
    }
    if (nClosedLarge > 0 && !notedClosedLargeVol_) {
      opserr << "NOTE LadrunoAEM (-principal): " << nClosedLarge
             << " closed 3D block(s) have typed volume above face-enclosed volume (first: node "
             << firstLargeNode << ", element " << firstLargeEle
             << ", typed=" << fmtVol(firstLargeTyped).c_str() << ", enclosed=" << fmtVol(firstLargeGeom).c_str() << ")\n";
      notedClosedLargeVol_ = true;
    }
    if (nOpenSmall > 0 && !notedOpenVol_) {
      opserr << "NOTE LadrunoAEM (-principal): " << nOpenSmall
             << " open 3D block(s) have typed volume below face-enclosed sum (first: node "
             << firstOpenNode << ", element " << firstOpenEle
             << ", typed=" << fmtVol(firstOpenTyped).c_str() << ", sum=" << fmtVol(firstOpenGeom).c_str() << ")\n";
      notedOpenVol_ = true;
    }
  }

  // Pass 2: collect static held translational DOFs from SP (Domain + LoadPatterns),
  // MP (both constrained and retained sides), and EQ (both constrained and retained).
  auto markDof = [&](int nodeTag, int dof) {
    if (dof < 0) return;
    if (dof < 2 && !nodeToBlock2D.empty()) {
      auto it = nodeToBlock2D.find(nodeTag);
      if (it != nodeToBlock2D.end()) {
        blocks2D_[static_cast<size_t>(it->second)].staticHeldMask |=
            static_cast<uint8_t>(1U << dof);
      }
    }
    if (dof < 3 && !nodeToBlock3D.empty()) {
      auto it = nodeToBlock3D.find(nodeTag);
      if (it != nodeToBlock3D.end()) {
        blocks3D_[static_cast<size_t>(it->second)].staticHeldMask |=
            static_cast<uint8_t>(1U << dof);
      }
    }
  };

  {
    SP_ConstraintIter& spIter = domain->getDomainAndLoadPatternSPs();
    SP_Constraint* sp = nullptr;
    while ((sp = spIter()) != nullptr) {
      markDof(sp->getNodeTag(), sp->getDOF_Number());
    }
  }
  {
    MP_ConstraintIter& mpIter = domain->getMPs();
    MP_Constraint* mp = nullptr;
    while ((mp = mpIter()) != nullptr) {
      const int cNode = mp->getNodeConstrained();
      const int rNode = mp->getNodeRetained();
      const ID& cDOFs = mp->getConstrainedDOFs();
      const ID& rDOFs = mp->getRetainedDOFs();
      for (int i = 0; i < cDOFs.Size(); ++i) {
        markDof(cNode, cDOFs(i));
      }
      for (int i = 0; i < rDOFs.Size(); ++i) {
        markDof(rNode, rDOFs(i));
      }
    }
  }
  {
    EQ_ConstraintIter& eqIter = domain->getEQs();
    EQ_Constraint* eq = nullptr;
    while ((eq = eqIter()) != nullptr) {
      markDof(eq->getNodeConstrained(), eq->getConstrainedDOFs());
      const ID& rNodes = eq->getNodeRetained();
      const ID& rDOFs = eq->getRetainedDOFs();
      const int n = std::min(rNodes.Size(), rDOFs.Size());
      for (int i = 0; i < n; ++i) {
        markDof(rNodes(i), rDOFs(i));
      }
    }
  }

  // Pass 3: collect non-AEM elements with >= 2 external nodes touching any block.
  // Their isActive() flag is queried on every commit so ladrunoActivate off/on
  // takes effect immediately without rebuilding.
  {
    ElementIter& eleIter2 = domain->getElements();
    Element* ep = nullptr;
    while ((ep = eleIter2()) != nullptr) {
      const int ctag = ep->getClassTag();
      if (ctag == ELE_TAG_LadrunoAEMInterface2D || ctag == ELE_TAG_LadrunoAEMInterface3D) {
        continue;
      }
      if (ep->getNumExternalNodes() < 2) {
        continue;
      }
      const ID& ext = ep->getExternalNodes();
      if (!nodeToBlock2D.empty()) {
        std::vector<int> touched;
        for (int i = 0; i < ext.Size(); ++i) {
          auto it = nodeToBlock2D.find(ext(i));
          if (it != nodeToBlock2D.end()) {
            touched.push_back(it->second);
          }
        }
        if (!touched.empty()) {
          nonAem2D_.push_back(NonAemTouch{ep, std::move(touched)});
        }
      }
      if (!nodeToBlock3D.empty()) {
        std::vector<int> touched;
        for (int i = 0; i < ext.Size(); ++i) {
          auto it = nodeToBlock3D.find(ext(i));
          if (it != nodeToBlock3D.end()) {
            touched.push_back(it->second);
          }
        }
        if (!touched.empty()) {
          nonAem3D_.push_back(NonAemTouch{ep, std::move(touched)});
        }
      }
    }
  }

  // Mark every face touching a block with a typed volume only after the full
  // rebuild succeeds (a refused rebuild sets no mark).
  for (const Face2DEntry& fe : faces2D_) {
    if (blocks2D_[static_cast<size_t>(fe.blockI)].hasVol) {
      fe.ele->markVolumeSeenI();
    }
    if (blocks2D_[static_cast<size_t>(fe.blockJ)].hasVol) {
      fe.ele->markVolumeSeenJ();
    }
  }
  for (const Face3DEntry& fe : faces3D_) {
    if (blocks3D_[static_cast<size_t>(fe.blockI)].hasVol) {
      fe.ele->markVolumeSeenI();
    }
    if (blocks3D_[static_cast<size_t>(fe.blockJ)].hasVol) {
      fe.ele->markVolumeSeenJ();
    }
  }
  dirty_ = false;
  lastEleGen_ = eleGen;
  lastGeoTag_ = geoTag;
  return 0;
}

int
LadrunoAEMBlockStress::postCommitSlow(Domain* domain)
{
  (void)domain;
  if (!hasPrincipal_) {
    return 0;
  }

  int nGfIINote = 0;
  int nTau0Note = 0;
  int nNoUsableWhole = 0;

  // --- 2D pass ---
  if (!faces2D_.empty()) {
    const size_t nb = blocks2D_.size();
    std::vector<uint8_t> liveHeld(nb, 0);
    for (size_t b = 0; b < nb; ++b) {
      liveHeld[b] = blocks2D_[b].staticHeldMask;
    }
    for (const NonAemTouch& touch : nonAem2D_) {
      if (touch.ele != nullptr && touch.ele->isActive()) {
        for (int b : touch.blockIndices) {
          liveHeld[static_cast<size_t>(b)] |= 0x3U;
        }
      }
    }

    std::vector<double> stress(nb * 4, 0.0);
    for (const Face2DEntry& fe : faces2D_) {
      if (!fe.ele->isValid() || !fe.ele->isActive()) continue;
      fe.ele->addBlockStress(
          &stress[static_cast<size_t>(fe.blockI) * 4],
          &stress[static_cast<size_t>(fe.blockJ) * 4]);
    }
    for (size_t b = 0; b < nb; ++b) {
      if (blocks2D_[b].hasVol && blocks2D_[b].volume > 0.0) {
        const double invV = 1.0 / blocks2D_[b].volume;
        for (int k = 0; k < 4; ++k) {
          stress[b * 4 + k] *= invV;
        }
      }
    }

    for (const Face2DEntry& fe : faces2D_) {
      if (!fe.principal || !fe.ele->isValid()) continue;
      const LadrunoAEMKernel2D::Interface2DData& idata = fe.ele->ifaceData();
      const double* t0 = idata.t0;
      const size_t bi = static_cast<size_t>(fe.blockI);
      const size_t bj = static_cast<size_t>(fe.blockJ);

      double sumS2 = 0.0;
      int cnt = 0;
      if (blocks2D_[bi].hasVol && isBlockUsable2D(liveHeld[bi], t0)) {
        const double* S = &stress[bi * 4];
        sumS2 += t0[0] * (S[0] * t0[0] + S[1] * t0[1]) +
                 t0[1] * (S[2] * t0[0] + S[3] * t0[1]);
        ++cnt;
      }
      if (blocks2D_[bj].hasVol && isBlockUsable2D(liveHeld[bj], t0)) {
        const double* S = &stress[bj * 4];
        sumS2 += t0[0] * (S[0] * t0[0] + S[1] * t0[1]) +
                 t0[1] * (S[2] * t0[0] + S[3] * t0[1]);
        ++cnt;
      }
      fe.ele->setSigma2((cnt > 0) ? (sumS2 / static_cast<double>(cnt)) : 0.0);

      if (!fe.ele->isActive()) continue;
      if (cnt == 0 && fe.ele->isWhole()) {
        ++nNoUsableWhole;
      }
      if (!notedGfII_ || !notedTau0_) {
        const LadrunoAEMKernel2D::MatrixMat2D& m = fe.ele->matParams();
        const double effGfII = (m.GfII > 0.0) ? m.GfII : m.Gf;
        if (!notedGfII_ && effGfII <= m.Gf * (1.0 + 1.0e-12)) {
          ++nGfIINote;
        }
        if (!notedTau0_ && m.tau0 < std::sqrt(1.0 + m.mu * m.mu) * m.ft) {
          ++nTau0Note;
        }
      }
    }
  }

  // --- 3D pass ---
  if (!faces3D_.empty()) {
    const size_t nb = blocks3D_.size();
    std::vector<uint8_t> liveHeld(nb, 0);
    for (size_t b = 0; b < nb; ++b) {
      liveHeld[b] = blocks3D_[b].staticHeldMask;
    }
    for (const NonAemTouch& touch : nonAem3D_) {
      if (touch.ele != nullptr && touch.ele->isActive()) {
        for (int b : touch.blockIndices) {
          liveHeld[static_cast<size_t>(b)] |= 0x7U;
        }
      }
    }

    std::vector<double> stress(nb * 9, 0.0);
    for (const Face3DEntry& fe : faces3D_) {
      if (!fe.ele->isValid() || !fe.ele->isActive()) continue;
      fe.ele->addBlockStress(
          &stress[static_cast<size_t>(fe.blockI) * 9],
          &stress[static_cast<size_t>(fe.blockJ) * 9]);
    }
    for (size_t b = 0; b < nb; ++b) {
      if (blocks3D_[b].hasVol && blocks3D_[b].volume > 0.0) {
        const double invV = 1.0 / blocks3D_[b].volume;
        for (int k = 0; k < 9; ++k) {
          stress[b * 9 + k] *= invV;
        }
      }
    }

    auto projSym = [](const double S[9], const double a[3], const double b[3]) -> double {
      double s1 = 0.0;
      double s2 = 0.0;
      for (int r = 0; r < 3; ++r) {
        for (int c = 0; c < 3; ++c) {
          s1 += a[r] * S[3 * r + c] * b[c];
          s2 += b[r] * S[3 * r + c] * a[c];
        }
      }
      return 0.5 * (s1 + s2);
    };

    for (const Face3DEntry& fe : faces3D_) {
      if (!fe.principal || !fe.ele->isValid()) continue;
      const LadrunoAEMKernel3D::Interface3DData& idata = fe.ele->ifaceData();
      const double t1[3] = {idata.R0[1], idata.R0[4], idata.R0[7]};
      const double t2[3] = {idata.R0[2], idata.R0[5], idata.R0[8]};
      const size_t bi = static_cast<size_t>(fe.blockI);
      const size_t bj = static_cast<size_t>(fe.blockJ);

      double s11 = 0.0, s22 = 0.0, s12 = 0.0;
      int c11 = 0, c22 = 0, c12 = 0;

      const size_t bIdx[2] = {bi, bj};
      for (int side = 0; side < 2; ++side) {
        const size_t b = bIdx[side];
        if (!blocks3D_[b].hasVol) continue;
        const double* S = &stress[b * 9];
        const uint8_t h = liveHeld[b];
        if (isBlockUsable3DComponent(h, t1, t1)) {
          s11 += projSym(S, t1, t1);
          ++c11;
        }
        if (isBlockUsable3DComponent(h, t2, t2)) {
          s22 += projSym(S, t2, t2);
          ++c22;
        }
        if (isBlockUsable3DComponent(h, t1, t2)) {
          s12 += projSym(S, t1, t2);
          ++c12;
        }
      }

      const double outS2[3] = {
          (c11 > 0) ? (s11 / static_cast<double>(c11)) : 0.0,
          (c22 > 0) ? (s22 / static_cast<double>(c22)) : 0.0,
          (c12 > 0) ? (s12 / static_cast<double>(c12)) : 0.0};
      fe.ele->setSigma2(outS2);

      if (!fe.ele->isActive()) continue;
      if (c11 == 0 && c22 == 0 && c12 == 0 && fe.ele->isWhole()) {
        ++nNoUsableWhole;
      }
      if (!notedGfII_ || !notedTau0_) {
        const LadrunoAEMKernel3D::MatrixMat3D& m = fe.ele->matParams();
        const double effGfII = (m.GfII > 0.0) ? m.GfII : m.Gf;
        if (!notedGfII_ && effGfII <= m.Gf * (1.0 + 1.0e-12)) {
          ++nGfIINote;
        }
        if (!notedTau0_ && m.tau0 < std::sqrt(1.0 + m.mu * m.mu) * m.ft) {
          ++nTau0Note;
        }
      }
    }
  }

  // One-time per-model notes (at first commit; reset by wipe).
  if (!notedGfII_) {
    if (nGfIINote > 0) {
      opserr << "NOTE LadrunoAEM (-principal): " << nGfIINote
             << " face(s) have G_fII <= G_f (default); aligned blocks can slide early without "
                "a higher -gfII\n";
    }
    notedGfII_ = true;
  }
  if (!notedTau0_) {
    if (nTau0Note > 0) {
      opserr << "NOTE LadrunoAEM (-principal): " << nTau0Note
             << " face(s) have tau0 < sqrt(1 + mu^2) * ft; shear criterion may govern before "
                "principal tension reaches ft\n";
    }
    notedTau0_ = true;
  }
  if (!notedNoUsable_ && nNoUsableWhole > 0) {
    opserr << "NOTE LadrunoAEM (-principal): " << nNoUsableWhole
           << " whole face(s) have no usable neighbour block; sigma2 is set to 0 on those faces\n";
    notedNoUsable_ = true;
  }

  return 0;
}
