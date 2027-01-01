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

// Ladruno: Mode-A 3D SE(3) Applied Element Method (AEM) interface element.

#include "LadrunoAEMInterface3D.h"
#include "LadrunoAEMExplicitCFL.h"

#include <Channel.h>
#include <Domain.h>
#include <ElementResponse.h>
#include <ElementalLoad.h>
#include <FEM_ObjectBroker.h>
#include <Information.h>
#include <LadrunoThreads.h>
#include <Node.h>
#include <OPS_Globals.h>
#include <classTags.h>

#include <cmath>
#include <cstring>

LadrunoAEMInterface3D::LadrunoAEMInterface3D(
    int tag,
    int iNode,
    int jNode,
    const double faceCenter[3],
    const double n0[3],
    const double t1[3],
    double width1,
    double width2,
    int n1,
    int n2,
    const LadrunoAEMKernel3D::MatrixMat3D& mat,
    double overrideLength,
    bool includeKg,
    bool symmetrizeK,
    bool cutRebarOnMatrixSep,
    const std::vector<RebarInput3D>& rebars,
    bool gridShear,
    double volI,
    double volJ)
  : Element(tag, ELE_TAG_LadrunoAEMInterface3D),
    connectedExternalNodes_(2),
    width1_(width1),
    width2_(width2),
    n1_(n1),
    n2_(n2),
    mat_(mat),
    overrideLength_(overrideLength),
    includeKg_(includeKg),
    symmetrizeK_(symmetrizeK),
    cutRebarOnMatrixSep_(cutRebarOnMatrixSep),
    gridShear_(gridShear),
    volI_(volI),
    volJ_(volJ),
    rebars_(rebars),
    iface_(),
    valid_(false),
    hasPendingState_(false),
    pendingSeparated_(false),
    pendingSpringStates_(),
    pendingRebarStates_(),
    K_(12, 12),
    Ki_(12, 12),
    M0_(12, 12),
    P_(12),
    Pinc_(12)
{
  connectedExternalNodes_(0) = iNode;
  connectedExternalNodes_(1) = jNode;
  theNodes_[0] = nullptr;
  theNodes_[1] = nullptr;
  for (int k = 0; k < 3; ++k) {
    faceCenter_[k] = faceCenter[k];
    n0_[k] = n0[k];
    t1_[k] = t1[k];
    alphaCommit_[0][k] = 0.0;
    alphaCommit_[1][k] = 0.0;
    alphaTrial_[0][k] = 0.0;
    alphaTrial_[1][k] = 0.0;
    pendingAlphaCommit_[0][k] = 0.0;
    pendingAlphaCommit_[1][k] = 0.0;
    pendingSigma2_[k] = 0.0;
  }
  qCommit_[0] = LadrunoAEMKernel3D::versorIdentity();
  qCommit_[1] = LadrunoAEMKernel3D::versorIdentity();
  qTrial_[0] = LadrunoAEMKernel3D::versorIdentity();
  qTrial_[1] = LadrunoAEMKernel3D::versorIdentity();
  pendingQCommit_[0] = LadrunoAEMKernel3D::versorIdentity();
  pendingQCommit_[1] = LadrunoAEMKernel3D::versorIdentity();
  K_.Zero();
  Ki_.Zero();
  M0_.Zero();
  P_.Zero();
  Pinc_.Zero();
}

LadrunoAEMInterface3D::LadrunoAEMInterface3D()
  : Element(0, ELE_TAG_LadrunoAEMInterface3D),
    connectedExternalNodes_(2),
    width1_(0.0),
    width2_(0.0),
    n1_(0),
    n2_(0),
    mat_(),
    overrideLength_(0.0),
    includeKg_(true),
    symmetrizeK_(false),
    cutRebarOnMatrixSep_(true),
    gridShear_(false),
    volI_(0.0),
    volJ_(0.0),
    rebars_(),
    iface_(),
    valid_(false),
    hasPendingState_(false),
    pendingSeparated_(false),
    pendingSpringStates_(),
    pendingRebarStates_(),
    K_(12, 12),
    Ki_(12, 12),
    M0_(12, 12),
    P_(12),
    Pinc_(12)
{
  connectedExternalNodes_(0) = 0;
  connectedExternalNodes_(1) = 0;
  theNodes_[0] = nullptr;
  theNodes_[1] = nullptr;
  for (int k = 0; k < 3; ++k) {
    faceCenter_[k] = 0.0;
    n0_[k] = (k == 0) ? 1.0 : 0.0;
    t1_[k] = (k == 1) ? 1.0 : 0.0;
    alphaCommit_[0][k] = 0.0;
    alphaCommit_[1][k] = 0.0;
    alphaTrial_[0][k] = 0.0;
    alphaTrial_[1][k] = 0.0;
    pendingAlphaCommit_[0][k] = 0.0;
    pendingAlphaCommit_[1][k] = 0.0;
    pendingSigma2_[k] = 0.0;
  }
  qCommit_[0] = LadrunoAEMKernel3D::versorIdentity();
  qCommit_[1] = LadrunoAEMKernel3D::versorIdentity();
  qTrial_[0] = LadrunoAEMKernel3D::versorIdentity();
  qTrial_[1] = LadrunoAEMKernel3D::versorIdentity();
  pendingQCommit_[0] = LadrunoAEMKernel3D::versorIdentity();
  pendingQCommit_[1] = LadrunoAEMKernel3D::versorIdentity();
  K_.Zero();
  Ki_.Zero();
  M0_.Zero();
  P_.Zero();
  Pinc_.Zero();
}

LadrunoAEMInterface3D::~LadrunoAEMInterface3D()
{
}

int
LadrunoAEMInterface3D::getNumExternalNodes(void) const
{
  return 2;
}

const ID&
LadrunoAEMInterface3D::getExternalNodes(void)
{
  return connectedExternalNodes_;
}

Node**
LadrunoAEMInterface3D::getNodePtrs(void)
{
  return theNodes_;
}

int
LadrunoAEMInterface3D::getNumDOF(void)
{
  return 12;
}

void
LadrunoAEMInterface3D::buildInterfaceFromDomain(Domain* theDomain)
{
  valid_ = false;
  Ki_.Zero();
  K_.Zero();
  P_.Zero();
  Pinc_.Zero();

  if (theDomain == nullptr) {
    theNodes_[0] = nullptr;
    theNodes_[1] = nullptr;
    return;
  }

  theNodes_[0] = theDomain->getNode(connectedExternalNodes_(0));
  theNodes_[1] = theDomain->getNode(connectedExternalNodes_(1));
  if (theNodes_[0] == nullptr || theNodes_[1] == nullptr) {
    opserr << "WARNING LadrunoAEMInterface3D " << this->getTag()
           << ": node " << connectedExternalNodes_(0) << " or "
           << connectedExternalNodes_(1) << " not found in domain\n";
    return;
  }

  const Vector& crdsI = theNodes_[0]->getCrds();
  const Vector& crdsJ = theNodes_[1]->getCrds();
  if (crdsI.Size() != 3 || crdsJ.Size() != 3) {
    opserr << "WARNING LadrunoAEMInterface3D " << this->getTag()
           << ": nodes must have ndm == 3 (got " << crdsI.Size() << ", " << crdsJ.Size() << ")\n";
    return;
  }

  const int ndfI = theNodes_[0]->getNumberDOF();
  const int ndfJ = theNodes_[1]->getNumberDOF();
  if (ndfI != 6 || ndfJ != 6) {
    opserr << "WARNING LadrunoAEMInterface3D " << this->getTag()
           << ": nodes must have ndf == 6 (got " << ndfI << ", " << ndfJ << ")\n";
    return;
  }

  const double ci[3] = {crdsI(0), crdsI(1), crdsI(2)};
  const double cj[3] = {crdsJ(0), crdsJ(1), crdsJ(2)};

  iface_ = LadrunoAEMKernel3D::makeRectFaceInterface3D(
      ci, cj, faceCenter_, n0_, t1_, width1_, width2_, n1_, n2_, mat_, overrideLength_, gridShear_);
  iface_.cut_rebar_on_matrix_sep = cutRebarOnMatrixSep_;

  if (iface_.springs.empty() || !(iface_.effectiveLength > 1.0e-12)) {
    opserr << "WARNING LadrunoAEMInterface3D " << this->getTag()
           << ": degenerate 3D face basis or spring grid\n";
    return;
  }

  if (mat_.kind == LadrunoAEMKernel3D::MAT3D_CONCRETE && mat_.Gf > 0.0) {
    const double shearCf = iface_.springs.empty() ? (gridShear_ ? 2.0 : 1.0) : iface_.springs[0].shear_cf;
    const double Gs = mat_.G * shearCf;
    double lMax = 0.0;
    std::string guardReason;
    if (!LadrunoAEM::checkP4aSnapBackGuard(
            iface_.effectiveLength, mat_.E, Gs, mat_.ft, mat_.tau0, mat_.Gf, mat_.GfII,
            &lMax, &guardReason, false, 1.0, mat_.principal, mat_.mu)) {
      opserr << "WARNING LadrunoAEMInterface3D " << this->getTag()
             << ": " << guardReason.c_str() << "\n";
      return;
    }
  } else if (mat_.kind == LadrunoAEMKernel3D::MAT3D_GF_TENSILE) {
    double lMax = 0.0;
    if (!LadrunoAEMKernel3D::checkSnapBackGuard(
            iface_.effectiveLength, mat_.E, mat_.ft, mat_.Gf, &lMax)) {
      opserr << "WARNING LadrunoAEMInterface3D " << this->getTag()
             << ": snap-back violation (L=" << iface_.effectiveLength
             << " >= 2*E*G_f/ft^2=" << lMax << "); refine block size\n";
      return;
    }
  }

  for (size_t r = 0; r < rebars_.size(); ++r) {
    const RebarInput3D& rb = rebars_[r];
    if (!LadrunoAEMKernel3D::addRebarSpring3D(
            iface_, ci, cj, rb.pt, rb.area, rb.axis, rb.mat)) {
      opserr << "WARNING LadrunoAEMInterface3D " << this->getTag()
             << ": invalid 3D rebar spring #" << static_cast<int>(r) << "\n";
      return;
    }
  }

  // Compute initial elastic tangent Ki_ once at zero displacement / identity orientation.
  LadrunoAEMKernel3D::Interface3DData elasticIface = iface_;
  elasticIface.mat.kind = LadrunoAEMKernel3D::MAT3D_ELASTIC;
  elasticIface.separated = false;
  const double zero3[3] = {0.0, 0.0, 0.0};
  const LadrunoAEMKernel3D::Versor qId = LadrunoAEMKernel3D::versorIdentity();
  double fTmp[12];
  double kTmp[144];
  LadrunoAEMKernel3D::interfaceResidualAndTangent3D(
      elasticIface, zero3, qId, zero3, qId, fTmp, kTmp, false, symmetrizeK_, true);
  for (int r = 0; r < 12; ++r) {
    for (int c = 0; c < 12; ++c) {
      Ki_(r, c) = kTmp[r * 12 + c];
    }
  }

  // Apply restored state if recvSelf ran before setDomain, else initialize from nodes.
  if (hasPendingState_) {
    iface_.separated = pendingSeparated_;
    iface_.apart = pendingApart_;
    iface_.sigma2[0] = pendingSigma2_[0];
    iface_.sigma2[1] = pendingSigma2_[1];
    iface_.sigma2[2] = pendingSigma2_[2];
    if (pendingSpringStates_.size() == iface_.springs.size()) {
      for (size_t s = 0; s < iface_.springs.size(); ++s) {
        iface_.springs[s].state = pendingSpringStates_[s];
        iface_.springs[s].trial = pendingSpringStates_[s];
      }
    }
    if (iface_.apart) {
      for (size_t s = 0; s < iface_.springs.size(); ++s) {
        iface_.springs[s].state.sig_c = 0.0;
        iface_.springs[s].state.tau1_c = 0.0;
        iface_.springs[s].state.tau2_c = 0.0;
        iface_.springs[s].trial.sig_c = 0.0;
        iface_.springs[s].trial.tau1_c = 0.0;
        iface_.springs[s].trial.tau2_c = 0.0;
      }
    }
    if (pendingRebarStates_.size() == iface_.rebars.size()) {
      for (size_t r = 0; r < iface_.rebars.size(); ++r) {
        iface_.rebars[r].state = pendingRebarStates_[r];
        iface_.rebars[r].trial = pendingRebarStates_[r];
      }
    }
    qCommit_[0] = pendingQCommit_[0];
    qCommit_[1] = pendingQCommit_[1];
    qTrial_[0] = qCommit_[0];
    qTrial_[1] = qCommit_[1];
    for (int k = 0; k < 3; ++k) {
      alphaCommit_[0][k] = pendingAlphaCommit_[0][k];
      alphaCommit_[1][k] = pendingAlphaCommit_[1][k];
      alphaTrial_[0][k] = alphaCommit_[0][k];
      alphaTrial_[1][k] = alphaCommit_[1][k];
    }
    hasPendingState_ = false;
    pendingApart_ = false;
    pendingSpringStates_.clear();
    pendingRebarStates_.clear();
  } else {
    // R3-8: Additive nodal rotation DOFs cannot reconstruct a path-dependent SO(3)
    // versor if the node was already rotated along a non-commuting sequence.
    // Fail closed if a fresh element is attached to an already-rotated node.
    const Vector& dispI = theNodes_[0]->getTrialDisp();
    const Vector& dispJ = theNodes_[1]->getTrialDisp();
    const double rotNormI = std::sqrt(
        dispI(3) * dispI(3) + dispI(4) * dispI(4) + dispI(5) * dispI(5));
    const double rotNormJ = std::sqrt(
        dispJ(3) * dispJ(3) + dispJ(4) * dispJ(4) + dispJ(5) * dispJ(5));
    if (rotNormI > 1.0e-12 || rotNormJ > 1.0e-12) {
      opserr << "ERROR LadrunoAEMInterface3D " << this->getTag()
             << ": cannot attach fresh 3D SE(3) interface mid-analysis to already-rotated "
                "node(s) (|rotI|=" << rotNormI << ", |rotJ|=" << rotNormJ
             << "); additive nodal rotation DOFs are path-dependent on SO(3)\n";
      return;
    }
    for (int k = 0; k < 3; ++k) {
      alphaCommit_[0][k] = 0.0;
      alphaCommit_[1][k] = 0.0;
      alphaTrial_[0][k] = 0.0;
      alphaTrial_[1][k] = 0.0;
    }
    qCommit_[0] = LadrunoAEMKernel3D::versorIdentity();
    qCommit_[1] = LadrunoAEMKernel3D::versorIdentity();
    qTrial_[0] = qCommit_[0];
    qTrial_[1] = qCommit_[1];
  }

  valid_ = true;
  this->update();
  this->syncActingRayleighFactors();
}

void
LadrunoAEMInterface3D::setDomain(Domain* theDomain)
{
  if (theDomain == nullptr) {
    theNodes_[0] = nullptr;
    theNodes_[1] = nullptr;
    valid_ = false;
    this->DomainComponent::setDomain(nullptr);
    return;
  }

  const bool sameDomain = (theDomain == this->getDomain());
  this->DomainComponent::setDomain(theDomain);

  if (sameDomain && valid_) {
    theNodes_[0] = theDomain->getNode(connectedExternalNodes_(0));
    theNodes_[1] = theDomain->getNode(connectedExternalNodes_(1));
    return;
  }

  this->buildInterfaceFromDomain(theDomain);
}

bool
LadrunoAEMInterface3D::allMatrixSpringsCut(void) const
{
  if (iface_.apart || iface_.separated) {
    return true;
  }
  if (!valid_ || iface_.springs.empty()) {
    return false;
  }
  for (size_t s = 0; s < iface_.springs.size(); ++s) {
    if (!iface_.springs[s].state.cut) {
      return false;
    }
  }
  return true;
}

void
LadrunoAEMInterface3D::syncActingRayleighFactors(void)
{
  double actAM = userAlphaM_;
  double actBK = userBetaK_;
  double actBK0 = userBetaK0_;
  double actBKc = userBetaKc_;
  if (iface_.apart) {
    actAM = 0.0;
    actBK = 0.0;
    actBK0 = 0.0;
    actBKc = 0.0;
  } else if (this->allMatrixSpringsCut()) {
    actBK0 = 0.0;
  }
  if (actAM == alphaM && actBK == betaK && actBK0 == betaK0 && actBKc == betaKc &&
      ((actBKc != 0.0) == (Kc != nullptr))) {
    return;
  }
  this->Element::setRayleighDampingFactors(actAM, actBK, actBK0, actBKc);
}

int
LadrunoAEMInterface3D::setRayleighDampingFactors(
    double am, double bk, double bk0, double bkc)
{
  userAlphaM_ = am;
  userBetaK_ = bk;
  userBetaK0_ = bk0;
  userBetaKc_ = bkc;

  double actAM = am;
  double actBK = bk;
  double actBK0 = bk0;
  double actBKc = bkc;
  if (iface_.apart) {
    actAM = 0.0;
    actBK = 0.0;
    actBK0 = 0.0;
    actBKc = 0.0;
  } else if (this->allMatrixSpringsCut()) {
    actBK0 = 0.0;
  }
  return this->Element::setRayleighDampingFactors(actAM, actBK, actBK0, actBKc);
}

int
LadrunoAEMInterface3D::commitState(void)
{
  int retVal = this->Element::commitState();
  if (retVal != 0) {
    return retVal;
  }

  if (!valid_) {
    opserr << "ERROR LadrunoAEMInterface3D " << this->getTag()
           << "::commitState - element is not validly initialized\n";
    return -1;
  }
  qCommit_[0] = qTrial_[0];
  qCommit_[1] = qTrial_[1];
  for (int k = 0; k < 3; ++k) {
    alphaCommit_[0][k] = alphaTrial_[0][k];
    alphaCommit_[1][k] = alphaTrial_[1][k];
  }
  const Vector& dispI = theNodes_[0]->getDisp();
  const Vector& dispJ = theNodes_[1]->getDisp();
  const double ui[3] = {
      (dispI.Size() >= 3) ? dispI(0) : 0.0,
      (dispI.Size() >= 3) ? dispI(1) : 0.0,
      (dispI.Size() >= 3) ? dispI(2) : 0.0};
  const double uj[3] = {
      (dispJ.Size() >= 3) ? dispJ(0) : 0.0,
      (dispJ.Size() >= 3) ? dispJ(1) : 0.0,
      (dispJ.Size() >= 3) ? dispJ(2) : 0.0};
  const bool needUpdate = LadrunoAEMKernel3D::commitInterfaceModeA3D(
      iface_, ui, qCommit_[0], uj, qCommit_[1]);
  if (needUpdate) {
    this->update();
    if (Kc != nullptr) {
      bool anyMatrixForce = false;
      for (size_t s = 0; s < iface_.springs.size(); ++s) {
        const LadrunoAEMKernel3D::Spring3DState& tr = iface_.springs[s].trial;
        if (tr.sig_c != 0.0 || tr.tau1_c != 0.0 || tr.tau2_c != 0.0) {
          anyMatrixForce = true;
          break;
        }
      }
      if (!anyMatrixForce) {
        *Kc = K_;
      }
    }
  }
  this->syncActingRayleighFactors();
  return 0;
}

int
LadrunoAEMInterface3D::revertToLastCommit(void)
{
  qTrial_[0] = qCommit_[0];
  qTrial_[1] = qCommit_[1];
  for (int k = 0; k < 3; ++k) {
    alphaTrial_[0][k] = alphaCommit_[0][k];
    alphaTrial_[1][k] = alphaCommit_[1][k];
  }
  LadrunoAEMKernel3D::revertInterfaceTrial3D(iface_);
  return this->update();
}

int
LadrunoAEMInterface3D::revertToStart(void)
{
  int retVal = this->Element::revertToStart();
  if (retVal != 0) {
    return retVal;
  }
  qCommit_[0] = LadrunoAEMKernel3D::versorIdentity();
  qCommit_[1] = LadrunoAEMKernel3D::versorIdentity();
  qTrial_[0] = qCommit_[0];
  qTrial_[1] = qCommit_[1];
  for (int k = 0; k < 3; ++k) {
    alphaCommit_[0][k] = 0.0;
    alphaCommit_[1][k] = 0.0;
    alphaTrial_[0][k] = 0.0;
    alphaTrial_[1][k] = 0.0;
  }
  LadrunoAEMKernel3D::revertInterfaceToStart3D(iface_);
  const int retUpdate = this->update();
  this->syncActingRayleighFactors();
  if (retUpdate == 0 && Kc != nullptr) {
    *Kc = K_;
  }
  return retUpdate;
}

int
LadrunoAEMInterface3D::update(void)
{
  if (!valid_ || theNodes_[0] == nullptr || theNodes_[1] == nullptr) {
    K_.Zero();
    P_.Zero();
    opserr << "ERROR LadrunoAEMInterface3D " << this->getTag()
           << "::update - element is not validly initialized (see prior setDomain error)\n";
    return -1;
  }

  const Vector& dispI = theNodes_[0]->getTrialDisp();
  const Vector& dispJ = theNodes_[1]->getTrialDisp();
  if (dispI.Size() != 6 || dispJ.Size() != 6) {
    return -1;
  }
  for (int k = 0; k < 6; ++k) {
    if (!std::isfinite(dispI(k)) || !std::isfinite(dispJ(k))) {
      opserr << "ERROR LadrunoAEMInterface3D " << this->getTag()
             << "::update - non-finite nodal displacement at DOF " << k << "\n";
      return -1;
    }
  }

  // Incremental spatial spins since last trial evaluation (matches CorotCrdTransf3d).
  double dThI[3];
  double dThJ[3];
  for (int k = 0; k < 3; ++k) {
    dThI[k] = dispI(k + 3) - alphaTrial_[0][k];
    dThJ[k] = dispJ(k + 3) - alphaTrial_[1][k];
    alphaTrial_[0][k] = dispI(k + 3);
    alphaTrial_[1][k] = dispJ(k + 3);
  }

  if (LadrunoAEMKernel3D::dot3(dThI, dThI) > 0.0) {
    qTrial_[0] = LadrunoAEMKernel3D::versorNormalize(
        LadrunoAEMKernel3D::versorMul(
            LadrunoAEMKernel3D::versorFromVec(dThI), qTrial_[0]));
  }
  if (LadrunoAEMKernel3D::dot3(dThJ, dThJ) > 0.0) {
    qTrial_[1] = LadrunoAEMKernel3D::versorNormalize(
        LadrunoAEMKernel3D::versorMul(
            LadrunoAEMKernel3D::versorFromVec(dThJ), qTrial_[1]));
  }

  const double ui[3] = {dispI(0), dispI(1), dispI(2)};
  const double uj[3] = {dispJ(0), dispJ(1), dispJ(2)};

  double fOut[12];
  double kOut[144];
  LadrunoAEMKernel3D::interfaceResidualAndTangent3D(
      iface_,
      ui,
      qTrial_[0],
      uj,
      qTrial_[1],
      fOut,
      kOut,
      includeKg_,
      symmetrizeK_,
      true);

  for (int r = 0; r < 12; ++r) {
    if (!std::isfinite(fOut[r])) {
      opserr << "ERROR LadrunoAEMInterface3D " << this->getTag()
             << "::update - non-finite resisting force\n";
      return -1;
    }
    P_(r) = fOut[r];
    for (int c = 0; c < 12; ++c) {
      if (!std::isfinite(kOut[r * 12 + c])) {
        opserr << "ERROR LadrunoAEMInterface3D " << this->getTag()
               << "::update - non-finite tangent stiffness\n";
        return -1;
      }
      K_(r, c) = kOut[r * 12 + c];
    }
  }
  return 0;
}

const Matrix&
LadrunoAEMInterface3D::getTangentStiff(void)
{
  return K_;
}

const Matrix&
LadrunoAEMInterface3D::getInitialStiff(void)
{
  return Ki_;
}

const Matrix&
LadrunoAEMInterface3D::getMass(void)
{
  return M0_;
}

double
LadrunoAEMInterface3D::getExplicitCriticalTimeStep(void)
{
  if (!valid_ || !this->isActive() || iface_.apart) {
    return -1.0;
  }
  return LadrunoAEMExplicitCFL::computeInterfaceCriticalTimeStep(
      this->getDomain(),
      theNodes_[0],
      theNodes_[1],
      6,
      Ki_,
      K_,
      this->getRayleighDampingFactors());
}

LadrunoAEMExplicitCFL::InterfaceCFLBounds
LadrunoAEMInterface3D::computeExplicitCriticalTimeStepWithDegreeMap(
    const std::unordered_map<int, LadrunoAEMExplicitCFL::NodeMassDegreeInfo>& infoByNode)
{
  if (!valid_ || !this->isActive() || iface_.apart) {
    return LadrunoAEMExplicitCFL::InterfaceCFLBounds();
  }
  return LadrunoAEMExplicitCFL::computeInterfaceCriticalTimeStepWithMap(
      infoByNode,
      theNodes_[0],
      theNodes_[1],
      6,
      Ki_,
      K_,
      this->getRayleighDampingFactors());
}

void
LadrunoAEMInterface3D::zeroLoad(void)
{
}

int
LadrunoAEMInterface3D::addLoad(ElementalLoad* /*theLoad*/, double /*loadFactor*/)
{
  opserr << "LadrunoAEMInterface3D::addLoad - elemental loads not supported on interface element "
         << this->getTag() << "\n";
  return -1;
}

int
LadrunoAEMInterface3D::addInertiaLoadToUnbalance(const Vector& /*accel*/)
{
  return 0;
}

const Vector&
LadrunoAEMInterface3D::getResistingForce(void)
{
  return P_;
}

const Vector&
LadrunoAEMInterface3D::getResistingForceIncInertia(void)
{
  Vector res = P_;
  if (alphaM != 0.0 || betaK != 0.0 || betaK0 != 0.0 || betaKc != 0.0) {
    Vector damp = this->getRayleighDampingForces();
    res += damp;
  }
  Pinc_ = res;
  return Pinc_;
}

double
LadrunoAEMInterface3D::computeMaxCrackWidth(void) const
{
  if (!valid_ || theNodes_[0] == nullptr || theNodes_[1] == nullptr) {
    return 0.0;
  }

  const Vector& dispI = theNodes_[0]->getTrialDisp();
  const Vector& dispJ = theNodes_[1]->getTrialDisp();
  if (dispI.Size() != 6 || dispJ.Size() != 6) {
    return 0.0;
  }

  double Ri[9];
  double Rj[9];
  LadrunoAEMKernel3D::matrixFromVersor(qTrial_[0], Ri);
  LadrunoAEMKernel3D::matrixFromVersor(qTrial_[1], Rj);

  double Rij[9];
  LadrunoAEMKernel3D::mat3TMul(Ri, Rj, Rij);
  double thetaIj[3];
  LadrunoAEMKernel3D::logSO3(Rij, thetaIj);
  const double halfTheta[3] = {
      0.5 * thetaIj[0], 0.5 * thetaIj[1], 0.5 * thetaIj[2]};
  double Rhalf[9];
  LadrunoAEMKernel3D::expSO3(halfTheta, Rhalf);
  double Rmid[9];
  LadrunoAEMKernel3D::mat3Mul(Ri, Rhalf, Rmid);
  double Qmid[9];
  LadrunoAEMKernel3D::mat3Mul(Rmid, iface_.R0, Qmid);

  const double nMid[3] = {Qmid[0], Qmid[3], Qmid[6]};
  const double du[3] = {
      dispJ(0) - dispI(0), dispJ(1) - dispI(1), dispJ(2) - dispI(2)};

  double maxCrack = 0.0;
  for (size_t s = 0; s < iface_.springs.size(); ++s) {
    const LadrunoAEMKernel3D::Spring3D& sp = iface_.springs[s];
    if (mat_.kind == LadrunoAEMKernel3D::MAT3D_ELASTIC) {
      continue;
    }
    if (!sp.trial.cracked && !sp.trial.cut && !iface_.separated) {
      continue;
    }
    double r1[3];
    double r2[3];
    LadrunoAEMKernel3D::mat3Vec(Ri, sp.r1_0, r1);
    LadrunoAEMKernel3D::mat3Vec(Rj, sp.r2_0, r2);
    const double dp[3] = {
        du[0] + (r2[0] - sp.r2_0[0]) - (r1[0] - sp.r1_0[0]),
        du[1] + (r2[1] - sp.r2_0[1]) - (r1[1] - sp.r1_0[1]),
        du[2] + (r2[2] - sp.r2_0[2]) - (r1[2] - sp.r1_0[2])};
    const double dn = LadrunoAEMKernel3D::dot3(nMid, dp);
    const double dnCr = (mat_.E > 0.0) ? (mat_.ft * sp.length / mat_.E) : 0.0;
    const double wOpen = dn - dnCr;
    if (wOpen > maxCrack) {
      maxCrack = wOpen;
    }
  }
  return maxCrack;
}

double
LadrunoAEMInterface3D::committedDamage(void) const
{
  if (!valid_) return 0.0;
  return LadrunoAEMKernel3D::interfaceDamageRatio3D(iface_);
}

double
LadrunoAEMInterface3D::committedCrackWidth(void) const
{
  if (!valid_ || theNodes_[0] == nullptr || theNodes_[1] == nullptr) return 0.0;
  const Vector& dispI = theNodes_[0]->getDisp();
  const Vector& dispJ = theNodes_[1]->getDisp();
  if (dispI.Size() < 3 || dispJ.Size() < 3) return 0.0;
  const double ui[3] = {dispI(0), dispI(1), dispI(2)};
  const double uj[3] = {dispJ(0), dispJ(1), dispJ(2)};
  return LadrunoAEMKernel3D::computeInterfaceCrackWidth3D(
      iface_, ui, qCommit_[0], uj, qCommit_[1]);
}

void
LadrunoAEMInterface3D::committedResultantForce(double fMid[6]) const
{
  for (int k = 0; k < 6; ++k) fMid[k] = 0.0;
  if (!valid_ || theNodes_[0] == nullptr || theNodes_[1] == nullptr) return;
  const Vector& dispI = theNodes_[0]->getDisp();
  const Vector& dispJ = theNodes_[1]->getDisp();
  if (dispI.Size() < 3 || dispJ.Size() < 3) return;
  const double ui[3] = {dispI(0), dispI(1), dispI(2)};
  const double uj[3] = {dispJ(0), dispJ(1), dispJ(2)};
  LadrunoAEMKernel3D::computeInterfaceResultantForce3D(
      iface_, ui, qCommit_[0], uj, qCommit_[1], fMid);
}

uint8_t
LadrunoAEMInterface3D::committedStateCode(void) const
{
  if (!valid_) return 0;
  return LadrunoAEMKernel3D::computeInterfaceStateCode3D(iface_, true);
}

void
LadrunoAEMInterface3D::committedRebarStates(
    std::vector<LadrunoAEMKernel3D::RebarDiag3D>& out) const
{
  out.clear();
  if (!valid_ || theNodes_[0] == nullptr || theNodes_[1] == nullptr) {
    out.resize(iface_.rebars.size());
    return;
  }
  const Vector& dispI = theNodes_[0]->getDisp();
  const Vector& dispJ = theNodes_[1]->getDisp();
  if (dispI.Size() < 3 || dispJ.Size() < 3) {
    out.resize(iface_.rebars.size());
    return;
  }
  const double ui[3] = {dispI(0), dispI(1), dispI(2)};
  const double uj[3] = {dispJ(0), dispJ(1), dispJ(2)};
  LadrunoAEMKernel3D::computeRebarStates3D(
      iface_, ui, qCommit_[0], uj, qCommit_[1], out);
}

bool
LadrunoAEMInterface3D::isWhole(void) const
{
  if (!valid_ || iface_.separated) {
    return false;
  }
  for (size_t s = 0; s < iface_.springs.size(); ++s) {
    const LadrunoAEMKernel3D::Spring3DState& st = iface_.springs[s].state;
    if (st.cracked || st.cut) {
      return false;
    }
  }
  return true;
}

void
LadrunoAEMInterface3D::addBlockStress(double Si[9], double Sj[9]) const
{
  if (!valid_) {
    return;
  }
  LadrunoAEMKernel3D::addBlockStress3D<true>(
      iface_, qCommit_[0], qCommit_[1], Si, Sj);
}

bool
LadrunoAEMInterface3D::faceVolumeGeometry(
    double& area, double nOutI[3], double rI[3], double rJ[3]) const
{
  if (!valid_ || theNodes_[0] == nullptr || theNodes_[1] == nullptr ||
      iface_.springs.empty()) {
    return false;
  }
  const Vector& crdsI = theNodes_[0]->getCrds();
  const Vector& crdsJ = theNodes_[1]->getCrds();
  if (crdsI.Size() < 3 || crdsJ.Size() < 3) {
    return false;
  }
  area = width1_ * width2_;
  const double nFace[3] = {iface_.R0[0], iface_.R0[3], iface_.R0[6]};
  const double dCent[3] = {
      crdsJ(0) - crdsI(0), crdsJ(1) - crdsI(1), crdsJ(2) - crdsI(2)};
  const double sign =
      (LadrunoAEMKernel3D::dot3(dCent, nFace) >= 0.0) ? 1.0 : -1.0;
  nOutI[0] = sign * nFace[0];
  nOutI[1] = sign * nFace[1];
  nOutI[2] = sign * nFace[2];
  rI[0] = faceCenter_[0] - crdsI(0);
  rI[1] = faceCenter_[1] - crdsI(1);
  rI[2] = faceCenter_[2] - crdsI(2);
  rJ[0] = faceCenter_[0] - crdsJ(0);
  rJ[1] = faceCenter_[1] - crdsJ(1);
  rJ[2] = faceCenter_[2] - crdsJ(2);
  return true;
}

int
LadrunoAEMInterface3D::sendSelf(int commitTag, Channel& theChannel)
{
  constexpr int kFormatVersion = 5;  // #1469/#1467/#1477: user Rayleigh factors + Kc + apart (stateFlag=3)
  const int dbTag = this->getDbTag();
  const int nSprings = n1_ * n2_;
  const int nRebars = static_cast<int>(rebars_.size());
  const int baseStateFlag =
      (valid_ && static_cast<int>(iface_.springs.size()) == nSprings &&
       static_cast<int>(iface_.rebars.size()) == nRebars)
          ? (iface_.apart ? 3 : (iface_.separated ? 2 : 1))
          : 0;
  const bool hasKc = (!iface_.apart && userBetaKc_ != 0.0 && Kc != nullptr &&
                      Kc->noRows() == 12 && Kc->noCols() == 12);
  const bool hasCompact = (mat_.compact_eps != 0.0 || mat_.compact_ratio != 1.0);
  const int stateFlag = baseStateFlag | (hasKc ? 4 : 0) | (hasCompact ? 8 : 0);

  ID idata(14);
  idata(0) = this->getTag();
  idata(1) = connectedExternalNodes_(0);
  idata(2) = connectedExternalNodes_(1);
  idata(3) = n1_;
  idata(4) = n2_;
  idata(5) = mat_.kind;
  idata(6) = includeKg_ ? 1 : 0;
  idata(7) = symmetrizeK_ ? 1 : 0;
  idata(8) = stateFlag;
  idata(9) = cutRebarOnMatrixSep_ ? 1 : 0;
  idata(10) = nRebars;
  idata(11) = gridShear_ ? 1 : 0;
  idata(12) = mat_.principal ? 1 : 0;
  idata(13) = kFormatVersion;

  if (theChannel.sendID(dbTag, commitTag, idata) < 0) {
    opserr << "LadrunoAEMInterface3D::sendSelf - failed to send ID\n";
    return -1;
  }

  // Pack all floating-point parameters and committed state into ONE Vector
  // so FileDatastore (which keys by (dbTag, commitTag, size)) can never clobber
  // same-sized sub-vectors (e.g., when nSprings == nRebars or == 3).
  const int payloadSize =
      34 + nRebars * 15 +
      ((baseStateFlag > 0) ? (17 + nSprings * 17 + nRebars * 9) : 0) +
      (hasKc ? 144 : 0) + (hasCompact ? 2 : 0);
  Vector payload(payloadSize);
  int idx = 0;

  payload(idx++) = faceCenter_[0];
  payload(idx++) = faceCenter_[1];
  payload(idx++) = faceCenter_[2];
  payload(idx++) = n0_[0];
  payload(idx++) = n0_[1];
  payload(idx++) = n0_[2];
  payload(idx++) = t1_[0];
  payload(idx++) = t1_[1];
  payload(idx++) = t1_[2];
  payload(idx++) = width1_;
  payload(idx++) = width2_;
  payload(idx++) = overrideLength_;
  payload(idx++) = mat_.E;
  payload(idx++) = mat_.G;
  payload(idx++) = mat_.ft;
  payload(idx++) = mat_.Gf;
  payload(idx++) = mat_.GfII;
  payload(idx++) = mat_.resShearMin;
  payload(idx++) = mat_.sepJump;
  payload(idx++) = mat_.fc;
  payload(idx++) = mat_.eps_c0;
  payload(idx++) = mat_.eps_cu;
  payload(idx++) = mat_.tau0;
  payload(idx++) = mat_.mu;
  payload(idx++) = mat_.res_shear_factor;
  payload(idx++) = mat_.eps_sep;
  payload(idx++) = mat_.tension_softening_eps;
  payload(idx++) = mat_.w_sep;
  payload(idx++) = volI_;
  payload(idx++) = volJ_;
  payload(idx++) = userAlphaM_;
  payload(idx++) = userBetaK_;
  payload(idx++) = userBetaK0_;
  payload(idx++) = userBetaKc_;

  for (int r = 0; r < nRebars; ++r) {
    const RebarInput3D& rb = rebars_[static_cast<size_t>(r)];
    payload(idx++) = rb.pt[0];
    payload(idx++) = rb.pt[1];
    payload(idx++) = rb.pt[2];
    payload(idx++) = rb.area;
    payload(idx++) = rb.axis[0];
    payload(idx++) = rb.axis[1];
    payload(idx++) = rb.axis[2];
    payload(idx++) = rb.mat.Es;
    payload(idx++) = rb.mat.Gs;
    payload(idx++) = rb.mat.fy;
    payload(idx++) = rb.mat.fu;
    payload(idx++) = rb.mat.hardening;
    payload(idx++) = rb.mat.eps_u;
    payload(idx++) = rb.mat.shear_weight;
    payload(idx++) = rb.mat.softening_factor;
  }

  if (baseStateFlag > 0) {
    payload(idx++) = qCommit_[0].w;
    payload(idx++) = qCommit_[0].x;
    payload(idx++) = qCommit_[0].y;
    payload(idx++) = qCommit_[0].z;
    payload(idx++) = qCommit_[1].w;
    payload(idx++) = qCommit_[1].x;
    payload(idx++) = qCommit_[1].y;
    payload(idx++) = qCommit_[1].z;
    payload(idx++) = alphaCommit_[0][0];
    payload(idx++) = alphaCommit_[0][1];
    payload(idx++) = alphaCommit_[0][2];
    payload(idx++) = alphaCommit_[1][0];
    payload(idx++) = alphaCommit_[1][1];
    payload(idx++) = alphaCommit_[1][2];
    payload(idx++) = iface_.sigma2[0];
    payload(idx++) = iface_.sigma2[1];
    payload(idx++) = iface_.sigma2[2];

    for (int s = 0; s < nSprings; ++s) {
      const LadrunoAEMKernel3D::Spring3DState& st =
          iface_.springs[static_cast<size_t>(s)].state;
      payload(idx++) = st.w_max;
      payload(idx++) = st.eps_max_t;
      payload(idx++) = st.eps_max_c;
      payload(idx++) = st.eps_p_c;
      payload(idx++) = st.eps_cut_c;
      payload(idx++) = st.gam_p1;
      payload(idx++) = st.gam_p2;
      payload(idx++) = st.sig_c;
      payload(idx++) = st.tau1_c;
      payload(idx++) = st.tau2_c;
      payload(idx++) = st.cracked ? 1.0 : 0.0;
      payload(idx++) = st.cut ? 1.0 : 0.0;
      payload(idx++) = st.z;
      payload(idx++) = st.x;
      payload(idx++) = st.k11;
      payload(idx++) = st.k22;
      payload(idx++) = st.k12;
    }

    for (int r = 0; r < nRebars; ++r) {
      const LadrunoAEMKernel3D::RebarSpring3DState& st =
          iface_.rebars[static_cast<size_t>(r)].state;
      payload(idx++) = st.cut ? 1.0 : 0.0;
      payload(idx++) = st.eps_p;
      payload(idx++) = st.alpha_back;
      payload(idx++) = st.sig_c;
      payload(idx++) = st.tau1_c;
      payload(idx++) = st.tau2_c;
      payload(idx++) = st.soften_rem;
      payload(idx++) = st.eps_cut;
      payload(idx++) = st.eps_max_cut;
    }
  }

  if (hasKc) {
    for (int r = 0; r < 12; ++r) {
      for (int c = 0; c < 12; ++c) {
        payload(idx++) = (*Kc)(r, c);
      }
    }
  }
  if (hasCompact) {
    payload(idx++) = mat_.compact_eps;
    payload(idx++) = mat_.compact_ratio;
  }

  if (theChannel.sendVector(dbTag, commitTag, payload) < 0) {
    opserr << "LadrunoAEMInterface3D::sendSelf - failed to send payload\n";
    return -1;
  }

  return 0;
}

int
LadrunoAEMInterface3D::recvSelf(
    int commitTag, Channel& theChannel, FEM_ObjectBroker& /*theBroker*/)
{
  constexpr int kFormatVersion = 5;
  const int dbTag = this->getDbTag();

  ID idata(14);
  if (theChannel.recvID(dbTag, commitTag, idata) < 0) {
    opserr << "ERROR LadrunoAEMInterface3D::recvSelf - failed to receive ID (size 14); "
              "database may have been saved by an incompatible earlier build\n";
    return -1;
  }

  if (idata(13) != kFormatVersion) {
    opserr << "ERROR LadrunoAEMInterface3D::recvSelf - unsupported serialization version "
           << idata(13) << " (expected " << kFormatVersion
           << "); database saved by an earlier or incompatible build cannot be restored\n";
    return -1;
  }

  this->setTag(idata(0));
  connectedExternalNodes_(0) = idata(1);
  connectedExternalNodes_(1) = idata(2);
  n1_ = idata(3);
  n2_ = idata(4);
  mat_.kind = idata(5);
  includeKg_ = (idata(6) != 0);
  symmetrizeK_ = (idata(7) != 0);
  const int rawStateFlag = idata(8);
  cutRebarOnMatrixSep_ = (idata(9) != 0);
  const int nRebars = idata(10);
  gridShear_ = (idata(11) != 0);
  mat_.principal = (idata(12) != 0);

  if (mat_.principal && ladruno_parallelBuild()) {
    opserr << "ERROR LadrunoAEMInterface3D::recvSelf - -principal is refused in "
              "OpenSeesSP / OpenSeesMP: a block on a partition boundary would miss faces\n";
    return -1;
  }

  if (n1_ < 0 || n2_ < 0 || nRebars < 0) {
    opserr << "LadrunoAEMInterface3D::recvSelf - negative spring/rebar count\n";
    return -1;
  }

  if ((rawStateFlag & ~15) != 0) {
    opserr << "ERROR LadrunoAEMInterface3D::recvSelf - invalid stateFlag (" << rawStateFlag << ")\n";
    return -1;
  }
  const int baseStateFlag = rawStateFlag & 3;
  const bool hasKc = ((rawStateFlag & 4) != 0);
  const bool hasCompact = ((rawStateFlag & 8) != 0);
  const bool isApartFlag = (baseStateFlag == 3);

  const int nSprings = n1_ * n2_;
  const bool hasState = (baseStateFlag > 0 && nSprings > 0);
  const int payloadSize =
      34 + nRebars * 15 + (hasState ? (17 + nSprings * 17 + nRebars * 9) : 0) +
      (hasKc ? 144 : 0) + (hasCompact ? 2 : 0);
  Vector payload(payloadSize);
  if (theChannel.recvVector(dbTag, commitTag, payload) < 0) {
    opserr << "ERROR LadrunoAEMInterface3D::recvSelf - failed to receive payload (size "
           << payloadSize << "); database may be from an incompatible earlier build\n";
    return -1;
  }

  int idx = 0;
  faceCenter_[0] = payload(idx++);
  faceCenter_[1] = payload(idx++);
  faceCenter_[2] = payload(idx++);
  n0_[0] = payload(idx++);
  n0_[1] = payload(idx++);
  n0_[2] = payload(idx++);
  t1_[0] = payload(idx++);
  t1_[1] = payload(idx++);
  t1_[2] = payload(idx++);
  width1_ = payload(idx++);
  width2_ = payload(idx++);
  overrideLength_ = payload(idx++);
  mat_.E = payload(idx++);
  mat_.G = payload(idx++);
  mat_.ft = payload(idx++);
  mat_.Gf = payload(idx++);
  mat_.GfII = payload(idx++);
  mat_.resShearMin = payload(idx++);
  mat_.sepJump = payload(idx++);
  mat_.fc = payload(idx++);
  mat_.eps_c0 = payload(idx++);
  mat_.eps_cu = payload(idx++);
  mat_.tau0 = payload(idx++);
  mat_.mu = payload(idx++);
  mat_.res_shear_factor = payload(idx++);
  mat_.eps_sep = payload(idx++);
  mat_.tension_softening_eps = payload(idx++);
  mat_.w_sep = payload(idx++);
  volI_ = payload(idx++);
  volJ_ = payload(idx++);
  const double rAlphaM = payload(idx++);
  const double rBetaK = payload(idx++);
  const double rBetaK0 = payload(idx++);
  const double rBetaKc = payload(idx++);

  if (!std::isfinite(mat_.GfII) || mat_.GfII < 0.0) {
    opserr << "ERROR LadrunoAEMInterface3D::recvSelf - invalid GfII value (" << mat_.GfII << ")\n";
    return -1;
  }
  if (mat_.principal &&
      (!std::isfinite(volI_) || !std::isfinite(volJ_) || !(volI_ > 0.0) || !(volJ_ > 0.0))) {
    opserr << "ERROR LadrunoAEMInterface3D::recvSelf - invalid -principal block volumes ("
           << volI_ << ", " << volJ_ << ")\n";
    return -1;
  }
  if (!std::isfinite(rAlphaM) || !std::isfinite(rBetaK) ||
      !std::isfinite(rBetaK0) || !std::isfinite(rBetaKc)) {
    opserr << "ERROR LadrunoAEMInterface3D::recvSelf - non-finite Rayleigh damping factors\n";
    return -1;
  }
  if ((!isApartFlag && rBetaKc != 0.0) != hasKc) {
    opserr << "ERROR LadrunoAEMInterface3D::recvSelf - inconsistent betaKc (" << rBetaKc
           << "), apart (" << (isApartFlag ? 1 : 0) << ") and Kc presence flag ("
           << (hasKc ? 1 : 0) << ")\n";
    return -1;
  }

  rebars_.clear();
  if (nRebars > 0) {
    rebars_.resize(static_cast<size_t>(nRebars));
    for (int r = 0; r < nRebars; ++r) {
      RebarInput3D& rb = rebars_[static_cast<size_t>(r)];
      rb.pt[0] = payload(idx++);
      rb.pt[1] = payload(idx++);
      rb.pt[2] = payload(idx++);
      rb.area = payload(idx++);
      rb.axis[0] = payload(idx++);
      rb.axis[1] = payload(idx++);
      rb.axis[2] = payload(idx++);
      rb.mat.Es = payload(idx++);
      rb.mat.Gs = payload(idx++);
      rb.mat.fy = payload(idx++);
      rb.mat.fu = payload(idx++);
      rb.mat.hardening = payload(idx++);
      rb.mat.eps_u = payload(idx++);
      rb.mat.shear_weight = payload(idx++);
      rb.mat.softening_factor = payload(idx++);
    }
  }

  hasPendingState_ = false;
  pendingSeparated_ = false;
  pendingApart_ = false;
  pendingSigma2_[0] = 0.0;
  pendingSigma2_[1] = 0.0;
  pendingSigma2_[2] = 0.0;
  pendingSpringStates_.clear();
  pendingRebarStates_.clear();

  if (hasState) {
    const double qw0 = payload(idx++);
    const double qx0 = payload(idx++);
    const double qy0 = payload(idx++);
    const double qz0 = payload(idx++);
    const double qw1 = payload(idx++);
    const double qx1 = payload(idx++);
    const double qy1 = payload(idx++);
    const double qz1 = payload(idx++);
    pendingQCommit_[0] = LadrunoAEMKernel3D::versorNormalize(
        LadrunoAEMKernel3D::Versor{qw0, qx0, qy0, qz0});
    pendingQCommit_[1] = LadrunoAEMKernel3D::versorNormalize(
        LadrunoAEMKernel3D::Versor{qw1, qx1, qy1, qz1});
    pendingAlphaCommit_[0][0] = payload(idx++);
    pendingAlphaCommit_[0][1] = payload(idx++);
    pendingAlphaCommit_[0][2] = payload(idx++);
    pendingAlphaCommit_[1][0] = payload(idx++);
    pendingAlphaCommit_[1][1] = payload(idx++);
    pendingAlphaCommit_[1][2] = payload(idx++);
    pendingSigma2_[0] = payload(idx++);
    pendingSigma2_[1] = payload(idx++);
    pendingSigma2_[2] = payload(idx++);

    pendingSpringStates_.resize(static_cast<size_t>(nSprings));
    for (int s = 0; s < nSprings; ++s) {
      LadrunoAEMKernel3D::Spring3DState& st =
          pendingSpringStates_[static_cast<size_t>(s)];
      st.w_max = payload(idx++);
      st.eps_max_t = payload(idx++);
      st.eps_max_c = payload(idx++);
      st.eps_p_c = payload(idx++);
      st.eps_cut_c = payload(idx++);
      st.gam_p1 = payload(idx++);
      st.gam_p2 = payload(idx++);
      st.sig_c = payload(idx++);
      st.tau1_c = payload(idx++);
      st.tau2_c = payload(idx++);
      st.cracked = (payload(idx++) != 0.0);
      st.cut = (payload(idx++) != 0.0);
      st.z = payload(idx++);
      st.x = payload(idx++);
      st.k11 = payload(idx++);
      st.k22 = payload(idx++);
      st.k12 = payload(idx++);
    }

    if (nRebars > 0) {
      pendingRebarStates_.resize(static_cast<size_t>(nRebars));
      for (int r = 0; r < nRebars; ++r) {
        LadrunoAEMKernel3D::RebarSpring3DState& st =
            pendingRebarStates_[static_cast<size_t>(r)];
        st.cut = (payload(idx++) != 0.0);
        st.eps_p = payload(idx++);
        st.alpha_back = payload(idx++);
        st.sig_c = payload(idx++);
        st.tau1_c = payload(idx++);
        st.tau2_c = payload(idx++);
        st.soften_rem = payload(idx++);
        st.eps_cut = payload(idx++);
        st.eps_max_cut = payload(idx++);
      }
    }

    hasPendingState_ = true;
    pendingSeparated_ = (baseStateFlag >= 2);
    pendingApart_ = isApartFlag;
  }

  Matrix kcTmp(12, 12);
  if (hasKc) {
    for (int r = 0; r < 12; ++r) {
      for (int c = 0; c < 12; ++c) {
        const double v = payload(idx++);
        if (!std::isfinite(v)) {
          opserr << "ERROR LadrunoAEMInterface3D::recvSelf - non-finite Kc entry\n";
          return -1;
        }
        kcTmp(r, c) = v;
      }
    }
  }
  if (hasCompact) {
    double rCompactEps = payload(idx++);
    const double rCompactRatio = payload(idx++);
    std::string compactReason;
    const bool isConcrete = (mat_.kind == LadrunoAEMKernel3D::MAT3D_CONCRETE);
    if (!LadrunoAEM::checkCompaction(
            isConcrete, mat_.eps_cu, rCompactEps, rCompactRatio, true, &compactReason)) {
      opserr << "ERROR LadrunoAEMInterface3D::recvSelf - " << compactReason.c_str() << "\n";
      return -1;
    }
    mat_.compact_eps = rCompactEps;
    mat_.compact_ratio = rCompactRatio;
  } else {
    mat_.compact_eps = 0.0;
    mat_.compact_ratio = 1.0;
  }

  // Restore user Rayleigh factors and compute acting factors directly without
  // calling setRayleighDampingFactors (which would call getTangentStiff() before
  // setDomain() on a cold restore). Element::setRayleighDampingFactors preserves
  // an existing *Kc when index == -1 self-heals on the first damping evaluation.
  userAlphaM_ = rAlphaM;
  userBetaK_ = rBetaK;
  userBetaK0_ = rBetaK0;
  userBetaKc_ = rBetaKc;
  bool allCut = isApartFlag || (baseStateFlag >= 2);
  if (!allCut && hasState && !pendingSpringStates_.empty()) {
    allCut = true;
    for (size_t s = 0; s < pendingSpringStates_.size(); ++s) {
      if (!pendingSpringStates_[s].cut) {
        allCut = false;
        break;
      }
    }
  }
  if (isApartFlag) {
    alphaM = 0.0;
    betaK = 0.0;
    betaK0 = 0.0;
    betaKc = 0.0;
  } else {
    alphaM = rAlphaM;
    betaK = rBetaK;
    betaK0 = allCut ? 0.0 : rBetaK0;
    betaKc = rBetaKc;
  }
  if (hasKc) {
    if (Kc == nullptr || Kc->noRows() != 12 || Kc->noCols() != 12) {
      delete Kc;
      Kc = new Matrix(12, 12);
    }
    *Kc = kcTmp;
  } else if (Kc != nullptr) {
    delete Kc;
    Kc = nullptr;
  }

  if (this->getDomain() != nullptr) {
    this->buildInterfaceFromDomain(this->getDomain());
  } else {
    valid_ = false;
    Ki_.Zero();
    K_.Zero();
    P_.Zero();
    Pinc_.Zero();
  }

  return 0;
}

void
LadrunoAEMInterface3D::Print(OPS_Stream& s, int flag)
{
  if (flag == OPS_PRINT_CURRENTSTATE || flag == 0) {
    s << "LadrunoAEMInterface3D, tag: " << this->getTag() << "\n";
    s << "  Connected Nodes: " << connectedExternalNodes_(0) << " "
      << connectedExternalNodes_(1) << "\n";
    s << "  Face center: (" << faceCenter_[0] << ", " << faceCenter_[1]
      << ", " << faceCenter_[2] << "), size=" << width1_ << " x " << width2_
      << ", grid=" << n1_ << " x " << n2_ << "\n";
    s << "  Separated: " << (iface_.separated ? 1 : 0)
      << ", apart: " << (iface_.apart ? 1 : 0)
      << ", damage: " << LadrunoAEMKernel3D::interfaceDamageRatio3D(iface_) << "\n";
    if (mat_.principal) {
      s << "  Principal: on, volI=" << volI_ << ", volJ=" << volJ_
        << ", sigma2=(" << iface_.sigma2[0] << ", " << iface_.sigma2[1]
        << ", " << iface_.sigma2[2] << ")\n";
    }
    s << "  Resisting Force: " << P_;
  }
}

Response*
LadrunoAEMInterface3D::setResponse(const char** argv, int argc, OPS_Stream& output)
{
  Response* theResponse = nullptr;
  if (argc < 1) {
    return nullptr;
  }

  output.tag("ElementOutput");
  output.attr("eleType", this->getClassType());
  output.attr("eleTag", this->getTag());
  output.attr("node1", connectedExternalNodes_(0));
  output.attr("node2", connectedExternalNodes_(1));

  if (std::strcmp(argv[0], "force") == 0 || std::strcmp(argv[0], "forces") == 0) {
    output.tag("ResponseType", "Fx_i");
    output.tag("ResponseType", "Fy_i");
    output.tag("ResponseType", "Fz_i");
    output.tag("ResponseType", "Mx_i");
    output.tag("ResponseType", "My_i");
    output.tag("ResponseType", "Mz_i");
    output.tag("ResponseType", "Fx_j");
    output.tag("ResponseType", "Fy_j");
    output.tag("ResponseType", "Fz_j");
    output.tag("ResponseType", "Mx_j");
    output.tag("ResponseType", "My_j");
    output.tag("ResponseType", "Mz_j");
    theResponse = new ElementResponse(this, 1, Vector(12));
  } else if (std::strcmp(argv[0], "damage") == 0) {
    output.tag("ResponseType", "damageRatio");
    theResponse = new ElementResponse(this, 2, Vector(1));
  } else if (std::strcmp(argv[0], "separated") == 0) {
    output.tag("ResponseType", "separated");
    theResponse = new ElementResponse(this, 3, Vector(1));
  } else if (std::strcmp(argv[0], "crackWidth") == 0) {
    output.tag("ResponseType", "crackWidth");
    theResponse = new ElementResponse(this, 4, Vector(1));
  } else if (std::strcmp(argv[0], "rotation") == 0) {
    output.tag("ResponseType", "thx_i");
    output.tag("ResponseType", "thy_i");
    output.tag("ResponseType", "thz_i");
    output.tag("ResponseType", "thx_j");
    output.tag("ResponseType", "thy_j");
    output.tag("ResponseType", "thz_j");
    theResponse = new ElementResponse(this, 5, Vector(6));
  } else if (std::strcmp(argv[0], "dtcr") == 0 ||
             std::strcmp(argv[0], "dtCritical") == 0) {
    output.tag("ResponseType", "dtCritical");
    theResponse = new ElementResponse(this, 6, Vector(1));
  } else if (mat_.principal && std::strcmp(argv[0], "sigma2") == 0) {
    output.tag("ResponseType", "S11");
    output.tag("ResponseType", "S22");
    output.tag("ResponseType", "S12");
    theResponse = new ElementResponse(this, 7, Vector(3));
  }

  output.endTag();
  if (theResponse == nullptr) {
    return this->Element::setResponse(argv, argc, output);
  }
  return theResponse;
}

int
LadrunoAEMInterface3D::getResponse(int responseID, Information& eleInformation)
{
  if (responseID == 1) {
    return eleInformation.setVector(P_);
  }
  if (responseID == 2) {
    Vector v(1);
    v(0) = valid_ ? LadrunoAEMKernel3D::interfaceDamageRatio3D(iface_) : 0.0;
    return eleInformation.setVector(v);
  }
  if (responseID == 3) {
    Vector v(1);
    v(0) = (valid_ && iface_.separated) ? 1.0 : 0.0;
    return eleInformation.setVector(v);
  }
  if (responseID == 4) {
    Vector v(1);
    v(0) = this->computeMaxCrackWidth();
    return eleInformation.setVector(v);
  }
  if (responseID == 5) {
    double thI[3], thJ[3];
    LadrunoAEMKernel3D::vecFromVersor(qTrial_[0], thI);
    LadrunoAEMKernel3D::vecFromVersor(qTrial_[1], thJ);
    Vector v(6);
    v(0) = thI[0];
    v(1) = thI[1];
    v(2) = thI[2];
    v(3) = thJ[0];
    v(4) = thJ[1];
    v(5) = thJ[2];
    return eleInformation.setVector(v);
  }
  if (responseID == 6) {
    Vector v(1);
    const double dt = this->getExplicitCriticalTimeStep();
    v(0) = (dt > 0.0) ? dt : 0.0;
    return eleInformation.setVector(v);
  }
  if (responseID == 7) {
    Vector v(3);
    v(0) = iface_.sigma2[0];
    v(1) = iface_.sigma2[1];
    v(2) = iface_.sigma2[2];
    return eleInformation.setVector(v);
  }
  return this->Element::getResponse(responseID, eleInformation);
}
