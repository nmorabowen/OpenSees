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

// Ladruno: Mode-A 2D Applied Element Method (AEM) interface element.

#include "LadrunoAEMInterface2D.h"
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

LadrunoAEMInterface2D::LadrunoAEMInterface2D(
    int tag,
    int iNode,
    int jNode,
    const double p0[2],
    const double p1[2],
    double thickness,
    int nSprings,
    const LadrunoAEMKernel2D::MatrixMat2D& mat,
    bool shearLocking,
    bool corotational,
    bool includeKg,
    bool cutRebarOnMatrixSep,
    const std::vector<RebarInput>& rebars,
    bool gridShear,
    double volI,
    double volJ)
  : Element(tag, ELE_TAG_LadrunoAEMInterface2D),
    connectedExternalNodes_(2),
    thickness_(thickness),
    nSprings_(nSprings),
    mat_(mat),
    shearLocking_(shearLocking),
    gridShear_(gridShear),
    volI_(volI),
    volJ_(volJ),
    corotational_(corotational),
    includeKg_(includeKg),
    cutRebarOnMatrixSep_(cutRebarOnMatrixSep),
    rebars_(rebars),
    iface_(),
    valid_(false),
    hasPendingState_(false),
    pendingSeparated_(false),
    pendingApart_(false),
    pendingSigma2_(0.0),
    pendingMatStates_(),
    pendingRebarStates_(),
    userAlphaM_(0.0),
    userBetaK_(0.0),
    userBetaK0_(0.0),
    userBetaKc_(0.0),
    K_(6, 6),
    Ki_(6, 6),
    M0_(6, 6),
    P_(6),
    Pinc_(6)
{
  connectedExternalNodes_(0) = iNode;
  connectedExternalNodes_(1) = jNode;
  theNodes_[0] = nullptr;
  theNodes_[1] = nullptr;
  p0_[0] = p0[0];
  p0_[1] = p0[1];
  p1_[0] = p1[0];
  p1_[1] = p1[1];
  K_.Zero();
  Ki_.Zero();
  M0_.Zero();
  P_.Zero();
  Pinc_.Zero();
}

LadrunoAEMInterface2D::LadrunoAEMInterface2D()
  : Element(0, ELE_TAG_LadrunoAEMInterface2D),
    connectedExternalNodes_(2),
    thickness_(0.0),
    nSprings_(0),
    mat_(),
    shearLocking_(false),
    gridShear_(false),
    volI_(0.0),
    volJ_(0.0),
    corotational_(true),
    includeKg_(true),
    cutRebarOnMatrixSep_(true),
    rebars_(),
    iface_(),
    valid_(false),
    hasPendingState_(false),
    pendingSeparated_(false),
    pendingApart_(false),
    pendingSigma2_(0.0),
    pendingMatStates_(),
    pendingRebarStates_(),
    userAlphaM_(0.0),
    userBetaK_(0.0),
    userBetaK0_(0.0),
    userBetaKc_(0.0),
    K_(6, 6),
    Ki_(6, 6),
    M0_(6, 6),
    P_(6),
    Pinc_(6)
{
  connectedExternalNodes_(0) = 0;
  connectedExternalNodes_(1) = 0;
  theNodes_[0] = nullptr;
  theNodes_[1] = nullptr;
  p0_[0] = 0.0;
  p0_[1] = 0.0;
  p1_[0] = 0.0;
  p1_[1] = 0.0;
  K_.Zero();
  Ki_.Zero();
  M0_.Zero();
  P_.Zero();
  Pinc_.Zero();
}

LadrunoAEMInterface2D::~LadrunoAEMInterface2D()
{
}

int
LadrunoAEMInterface2D::getNumExternalNodes(void) const
{
  return 2;
}

const ID&
LadrunoAEMInterface2D::getExternalNodes(void)
{
  return connectedExternalNodes_;
}

Node**
LadrunoAEMInterface2D::getNodePtrs(void)
{
  return theNodes_;
}

int
LadrunoAEMInterface2D::getNumDOF(void)
{
  return 6;
}

void
LadrunoAEMInterface2D::buildInterfaceFromDomain(Domain* theDomain)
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
    opserr << "WARNING LadrunoAEMInterface2D " << this->getTag()
           << ": node " << connectedExternalNodes_(0) << " or "
           << connectedExternalNodes_(1) << " not found in domain\n";
    return;
  }

  const Vector& crdsI = theNodes_[0]->getCrds();
  const Vector& crdsJ = theNodes_[1]->getCrds();
  if (crdsI.Size() != 2 || crdsJ.Size() != 2) {
    opserr << "WARNING LadrunoAEMInterface2D " << this->getTag()
           << ": nodes must have ndm == 2 (got " << crdsI.Size() << ", " << crdsJ.Size() << ")\n";
    return;
  }

  const int ndfI = theNodes_[0]->getNumberDOF();
  const int ndfJ = theNodes_[1]->getNumberDOF();
  if (ndfI != 3 || ndfJ != 3) {
    opserr << "WARNING LadrunoAEMInterface2D " << this->getTag()
           << ": nodes must have ndf == 3 (got " << ndfI << ", " << ndfJ << ")\n";
    return;
  }

  const double faceLen = std::hypot(p1_[0] - p0_[0], p1_[1] - p0_[1]);
  if (!(faceLen > 1.0e-12) || !(thickness_ > 0.0) || nSprings_ < 1) {
    opserr << "WARNING LadrunoAEMInterface2D " << this->getTag()
           << ": degenerate interface geometry (faceLen=" << faceLen
           << ", thickness=" << thickness_ << ", nSprings=" << nSprings_ << ")\n";
    return;
  }

  if (shearLocking_ && gridShear_) {
    opserr << "WARNING LadrunoAEMInterface2D " << this->getTag()
           << ": -gridShear cannot be combined with -shearLocking\n";
    return;
  }

  const double ci[2] = {crdsI(0), crdsI(1)};
  const double cj[2] = {crdsJ(0), crdsJ(1)};

  iface_ = LadrunoAEMKernel2D::makeInterface2D(
      0,
      1,
      ci,
      cj,
      p0_,
      p1_,
      thickness_,
      nSprings_,
      mat_,
      shearLocking_,
      cutRebarOnMatrixSep_,
      gridShear_);

  if (mat_.kind == LadrunoAEMKernel2D::MAT_CONCRETE && mat_.Gf > 0.0) {
    const double shearCf = iface_.springs.empty() ? (gridShear_ ? 2.0 : 1.0) : iface_.springs[0].shear_cf;
    const double Gs = mat_.G * shearCf;
    double lMax = 0.0;
    std::string guardReason;
    if (!LadrunoAEM::checkP4aSnapBackGuard(
            iface_.L, mat_.E, Gs, mat_.ft, mat_.tau0, mat_.Gf, mat_.GfII, &lMax, &guardReason,
            shearLocking_, shearCf, mat_.principal, mat_.mu)) {
      opserr << "WARNING LadrunoAEMInterface2D " << this->getTag()
             << ": " << guardReason.c_str() << "\n";
      return;
    }
  } else if (mat_.kind == LadrunoAEMKernel2D::MAT_GF_ONLY && mat_.Gf > 0.0) {
    double lMax = 0.0;
    if (!LadrunoAEMKernel2D::checkSnapBackGuard2D(
            iface_.L, mat_.E, mat_.ft, mat_.Gf, &lMax)) {
      opserr << "WARNING LadrunoAEMInterface2D " << this->getTag()
             << ": snap-back violation (L=" << iface_.L
             << " >= 2*E*G_f/ft^2=" << lMax
             << "); refine block size or increase -gf\n";
      return;
    }
  }

  for (size_t r = 0; r < rebars_.size(); ++r) {
    const RebarInput& rb = rebars_[r];
    LadrunoAEMKernel2D::addRebarSpring2D(
        iface_, ci, cj, rb.pt, rb.area, rb.axis, rb.mat);
  }

  // Compute initial elastic tangent Ki_ once on a clean elastic copy at zero displacement.
  LadrunoAEMKernel2D::Interface2DData elasticIface = iface_;
  elasticIface.mat.kind = LadrunoAEMKernel2D::MAT_ELASTIC;
  elasticIface.separated = false;
  const double zero3[3] = {0.0, 0.0, 0.0};
  double fTmp[6];
  double kTmp[36];
  LadrunoAEMKernel2D::interfaceResidualAndTangent(
      elasticIface, zero3, zero3, fTmp, kTmp, false, corotational_);
  for (int r = 0; r < 6; ++r) {
    for (int c = 0; c < 6; ++c) {
      Ki_(r, c) = kTmp[r * 6 + c];
    }
  }

  // Apply pending serialized committed state if recvSelf ran before setDomain.
  if (hasPendingState_) {
    iface_.separated = pendingSeparated_;
    iface_.apart = pendingApart_;
    iface_.sigma2 = pendingSigma2_;
    if (pendingMatStates_.size() == iface_.springs.size()) {
      for (size_t s = 0; s < iface_.springs.size(); ++s) {
        iface_.springs[s].state = pendingMatStates_[s];
        iface_.springs[s].trial = pendingMatStates_[s];
      }
    }
    if (iface_.apart) {
      for (size_t s = 0; s < iface_.springs.size(); ++s) {
        iface_.springs[s].state.sig_c = 0.0;
        iface_.springs[s].state.tau_c = 0.0;
        iface_.springs[s].trial.sig_c = 0.0;
        iface_.springs[s].trial.tau_c = 0.0;
      }
    }
    if (mat_.principal && pendingSpringK_.size() == iface_.springs.size()) {
      iface_.springK = pendingSpringK_;
      iface_.springKTrial = pendingSpringK_;
    }
    if (pendingRebarStates_.size() == iface_.rebars.size()) {
      for (size_t r = 0; r < iface_.rebars.size(); ++r) {
        iface_.rebars[r].state = pendingRebarStates_[r];
        iface_.rebars[r].trial = pendingRebarStates_[r];
      }
    }
    hasPendingState_ = false;
    pendingApart_ = false;
    pendingMatStates_.clear();
    pendingSpringK_.clear();
    pendingRebarStates_.clear();
  }

  valid_ = true;
  this->update();
  this->syncActingRayleighFactors();
}

void
LadrunoAEMInterface2D::setDomain(Domain* theDomain)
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
LadrunoAEMInterface2D::allMatrixSpringsCut(void) const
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
LadrunoAEMInterface2D::syncActingRayleighFactors(void)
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
LadrunoAEMInterface2D::setRayleighDampingFactors(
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
LadrunoAEMInterface2D::commitState(void)
{
  int retVal = this->Element::commitState();
  if (retVal != 0) {
    return retVal;
  }

  if (valid_ && theNodes_[0] != nullptr && theNodes_[1] != nullptr) {
    const Vector& dispI = theNodes_[0]->getDisp();
    const Vector& dispJ = theNodes_[1]->getDisp();
    const double qi[3] = {
        (dispI.Size() >= 3) ? dispI(0) : 0.0,
        (dispI.Size() >= 3) ? dispI(1) : 0.0,
        (dispI.Size() >= 3) ? dispI(2) : 0.0};
    const double qj[3] = {
        (dispJ.Size() >= 3) ? dispJ(0) : 0.0,
        (dispJ.Size() >= 3) ? dispJ(1) : 0.0,
        (dispJ.Size() >= 3) ? dispJ(2) : 0.0};
    const bool needUpdate = LadrunoAEMKernel2D::commitInterfaceModeA2D(
        iface_, qi, qj, corotational_);
    if (needUpdate) {
      // Re-evaluate after separation or transition to permanent apart so P_/K_
      // reflect the post-cut or zero apart response in the same commit.
      this->update();
      if (Kc != nullptr) {
        bool anyMatrixForce = false;
        for (size_t s = 0; s < iface_.springs.size(); ++s) {
          const LadrunoAEMKernel2D::MatrixSpringState& tr = iface_.springs[s].trial;
          if (tr.sig_c != 0.0 || tr.tau_c != 0.0) {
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
  }
  return 0;
}

int
LadrunoAEMInterface2D::revertToLastCommit(void)
{
  LadrunoAEMKernel2D::revertInterfaceTrial(iface_);
  return this->update();
}

int
LadrunoAEMInterface2D::revertToStart(void)
{
  int retVal = this->Element::revertToStart();
  if (retVal != 0) {
    return retVal;
  }
  LadrunoAEMKernel2D::revertInterfaceToStart(iface_);
  const int retUpdate = this->update();
  this->syncActingRayleighFactors();
  if (retUpdate == 0 && Kc != nullptr) {
    *Kc = K_;
  }
  return retUpdate;
}

int
LadrunoAEMInterface2D::update(void)
{
  if (!valid_ || theNodes_[0] == nullptr || theNodes_[1] == nullptr) {
    K_.Zero();
    P_.Zero();
    return 0;
  }

  const Vector& dispI = theNodes_[0]->getTrialDisp();
  const Vector& dispJ = theNodes_[1]->getTrialDisp();
  if (dispI.Size() != 3 || dispJ.Size() != 3) {
    return -1;
  }

  const double qi[3] = {dispI(0), dispI(1), dispI(2)};
  const double qj[3] = {dispJ(0), dispJ(1), dispJ(2)};

  double fOut[6];
  double kOut[36];
  // Mode A passes compressionContactAfterCut = true so crushed/separated faces
  // retain local compression-only resistance against block interpenetration.
  LadrunoAEMKernel2D::interfaceResidualAndTangent(
      iface_, qi, qj, fOut, kOut, includeKg_, corotational_, true);

  for (int r = 0; r < 6; ++r) {
    P_(r) = fOut[r];
    for (int c = 0; c < 6; ++c) {
      K_(r, c) = kOut[r * 6 + c];
    }
  }
  return 0;
}

const Matrix&
LadrunoAEMInterface2D::getTangentStiff(void)
{
  return K_;
}

const Matrix&
LadrunoAEMInterface2D::getInitialStiff(void)
{
  return Ki_;
}

const Matrix&
LadrunoAEMInterface2D::getMass(void)
{
  return M0_;
}

double
LadrunoAEMInterface2D::getExplicitCriticalTimeStep(void)
{
  if (!valid_ || !this->isActive() || iface_.apart) {
    return -1.0;
  }
  return LadrunoAEMExplicitCFL::computeInterfaceCriticalTimeStep(
      this->getDomain(),
      theNodes_[0],
      theNodes_[1],
      3,
      Ki_,
      K_,
      this->getRayleighDampingFactors());
}

LadrunoAEMExplicitCFL::InterfaceCFLBounds
LadrunoAEMInterface2D::computeExplicitCriticalTimeStepWithDegreeMap(
    const std::unordered_map<int, LadrunoAEMExplicitCFL::NodeMassDegreeInfo>& infoByNode)
{
  if (!valid_ || !this->isActive() || iface_.apart) {
    return LadrunoAEMExplicitCFL::InterfaceCFLBounds();
  }
  return LadrunoAEMExplicitCFL::computeInterfaceCriticalTimeStepWithMap(
      infoByNode,
      theNodes_[0],
      theNodes_[1],
      3,
      Ki_,
      K_,
      this->getRayleighDampingFactors());
}

void
LadrunoAEMInterface2D::zeroLoad(void)
{
  // Zero-mass spring interface carries no elemental body loads.
}

int
LadrunoAEMInterface2D::addLoad(ElementalLoad* /*theLoad*/, double /*loadFactor*/)
{
  opserr << "LadrunoAEMInterface2D::addLoad - elemental loads not supported on interface element "
         << this->getTag() << "\n";
  return -1;
}

int
LadrunoAEMInterface2D::addInertiaLoadToUnbalance(const Vector& /*accel*/)
{
  // Mass lives on the rigid-block Nodes; element mass is identically zero.
  return 0;
}

const Vector&
LadrunoAEMInterface2D::getResistingForce(void)
{
  return P_;
}

const Vector&
LadrunoAEMInterface2D::getResistingForceIncInertia(void)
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
LadrunoAEMInterface2D::computeMaxCrackWidth(void) const
{
  if (!valid_ || theNodes_[0] == nullptr || theNodes_[1] == nullptr) {
    return 0.0;
  }

  const Vector& dispI = theNodes_[0]->getTrialDisp();
  const Vector& dispJ = theNodes_[1]->getTrialDisp();
  if (dispI.Size() < 3 || dispJ.Size() < 3) {
    return 0.0;
  }

  const double uix = dispI(0), uiy = dispI(1), thi = dispI(2);
  const double ujx = dispJ(0), ujy = dispJ(1), thj = dispJ(2);
  const double dux = ujx - uix;
  const double duy = ujy - uiy;

  double ci = 1.0, si = 0.0, cj = 1.0, sj = 0.0, cb = 1.0, sb = 0.0;
  if (corotational_) {
    ci = std::cos(thi);
    si = std::sin(thi);
    cj = std::cos(thj);
    sj = std::sin(thj);
    const double thBar = 0.5 * (thi + thj);
    cb = std::cos(thBar);
    sb = std::sin(thBar);
  }

  const double ncx = cb * iface_.n0[0] - sb * iface_.n0[1];
  const double ncy = sb * iface_.n0[0] + cb * iface_.n0[1];

  double maxOpen = 0.0;
  for (size_t s = 0; s < iface_.springs.size(); ++s) {
    const LadrunoAEMKernel2D::MatrixSpring2D& sp = iface_.springs[s];
    double dpx = 0.0;
    double dpy = 0.0;
    if (corotational_) {
      const double r1x = ci * sp.r1_0[0] - si * sp.r1_0[1];
      const double r1y = si * sp.r1_0[0] + ci * sp.r1_0[1];
      const double r2x = cj * sp.r2_0[0] - sj * sp.r2_0[1];
      const double r2y = sj * sp.r2_0[0] + cj * sp.r2_0[1];
      dpx = dux + (r2x - sp.r2_0[0]) - (r1x - sp.r1_0[0]);
      dpy = duy + (r2y - sp.r2_0[1]) - (r1y - sp.r1_0[1]);
    } else {
      dpx = dux - sp.r2_0[1] * thj + sp.r1_0[1] * thi;
      dpy = duy + sp.r2_0[0] * thj - sp.r1_0[0] * thi;
    }
    const double dun = ncx * dpx + ncy * dpy;
    if (dun > maxOpen) {
      maxOpen = dun;
    }
  }
  return maxOpen;
}

double
LadrunoAEMInterface2D::committedDamage(void) const
{
  if (!valid_) return 0.0;
  return LadrunoAEMKernel2D::interfaceDamageRatio(iface_);
}

double
LadrunoAEMInterface2D::committedCrackWidth(void) const
{
  if (!valid_ || theNodes_[0] == nullptr || theNodes_[1] == nullptr) return 0.0;
  const Vector& dispI = theNodes_[0]->getDisp();
  const Vector& dispJ = theNodes_[1]->getDisp();
  if (dispI.Size() < 3 || dispJ.Size() < 3) return 0.0;
  const double qi[3] = {dispI(0), dispI(1), dispI(2)};
  const double qj[3] = {dispJ(0), dispJ(1), dispJ(2)};
  return LadrunoAEMKernel2D::computeInterfaceCrackWidth(iface_, qi, qj, corotational_);
}

void
LadrunoAEMInterface2D::committedResultantForce(double fMid[3]) const
{
  fMid[0] = 0.0;
  fMid[1] = 0.0;
  fMid[2] = 0.0;
  if (!valid_ || theNodes_[0] == nullptr || theNodes_[1] == nullptr) return;
  const Vector& dispI = theNodes_[0]->getDisp();
  const Vector& dispJ = theNodes_[1]->getDisp();
  if (dispI.Size() < 3 || dispJ.Size() < 3) return;
  const double qi[3] = {dispI(0), dispI(1), dispI(2)};
  const double qj[3] = {dispJ(0), dispJ(1), dispJ(2)};
  LadrunoAEMKernel2D::computeInterfaceResultantForce(iface_, qi, qj, fMid, corotational_);
}

uint8_t
LadrunoAEMInterface2D::committedStateCode(void) const
{
  if (!valid_) return 0;
  return LadrunoAEMKernel2D::computeInterfaceStateCode(iface_, true);
}

void
LadrunoAEMInterface2D::committedRebarStates(
    std::vector<LadrunoAEMKernel2D::RebarDiag2D>& out) const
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
  const double qi[3] = {dispI(0), dispI(1), dispI(2)};
  const double qj[3] = {dispJ(0), dispJ(1), dispJ(2)};
  LadrunoAEMKernel2D::computeRebarStates(iface_, qi, qj, out, corotational_);
}

bool
LadrunoAEMInterface2D::isWhole(void) const
{
  if (!valid_ || iface_.separated) {
    return false;
  }
  for (size_t s = 0; s < iface_.springs.size(); ++s) {
    const LadrunoAEMKernel2D::MatrixSpringState& st = iface_.springs[s].state;
    if (st.cracked || st.cut) {
      return false;
    }
  }
  return true;
}

void
LadrunoAEMInterface2D::addBlockStress(double Si[4], double Sj[4]) const
{
  if (!valid_ || theNodes_[0] == nullptr || theNodes_[1] == nullptr) {
    return;
  }
  const Vector& dispI = theNodes_[0]->getDisp();
  const Vector& dispJ = theNodes_[1]->getDisp();
  if (dispI.Size() < 3 || dispJ.Size() < 3) {
    return;
  }
  LadrunoAEMKernel2D::addBlockStress2D<true>(
      iface_, dispI(2), dispJ(2), corotational_, Si, Sj);
}

bool
LadrunoAEMInterface2D::faceVolumeGeometry(
    double& area, double nOutI[2], double rI[2], double rJ[2]) const
{
  if (!valid_ || theNodes_[0] == nullptr || theNodes_[1] == nullptr ||
      iface_.springs.empty()) {
    return false;
  }
  const Vector& crdsI = theNodes_[0]->getCrds();
  const Vector& crdsJ = theNodes_[1]->getCrds();
  if (crdsI.Size() < 2 || crdsJ.Size() < 2) {
    return false;
  }
  area = iface_.b * thickness_;
  nOutI[0] = iface_.n0[0];
  nOutI[1] = iface_.n0[1];
  const double mx = 0.5 * (p0_[0] + p1_[0]);
  const double my = 0.5 * (p0_[1] + p1_[1]);
  rI[0] = mx - crdsI(0);
  rI[1] = my - crdsI(1);
  rJ[0] = mx - crdsJ(0);
  rJ[1] = my - crdsJ(1);
  return true;
}

int
LadrunoAEMInterface2D::sendSelf(int commitTag, Channel& theChannel)
{
  constexpr int kFormatVersion = 5;  // #1469/#1467/#1477: user Rayleigh factors + Kc + apart (stateFlag=3)
  const int dbTag = this->getDbTag();
  const int nRebars = static_cast<int>(rebars_.size());
  const int baseStateFlag =
      (valid_ && static_cast<int>(iface_.springs.size()) == nSprings_ &&
       static_cast<int>(iface_.rebars.size()) == nRebars)
          ? (iface_.apart ? 3 : (iface_.separated ? 2 : 1))
          : 0;
  const bool hasKc = (!iface_.apart && userBetaKc_ != 0.0 && Kc != nullptr &&
                      Kc->noRows() == 6 && Kc->noCols() == 6);
  const bool hasCompact = (mat_.compact_eps != 0.0 || mat_.compact_ratio != 1.0);
  const int stateFlag = baseStateFlag | (hasKc ? 4 : 0) | (hasCompact ? 8 : 0);

  ID idata(14);
  idata(0) = this->getTag();
  idata(1) = connectedExternalNodes_(0);
  idata(2) = connectedExternalNodes_(1);
  idata(3) = nSprings_;
  idata(4) = mat_.kind;
  idata(5) = shearLocking_ ? 1 : 0;
  idata(6) = corotational_ ? 1 : 0;
  idata(7) = includeKg_ ? 1 : 0;
  idata(8) = cutRebarOnMatrixSep_ ? 1 : 0;
  idata(9) = nRebars;
  idata(10) = stateFlag;
  idata(11) = gridShear_ ? 1 : 0;
  idata(12) = mat_.principal ? 1 : 0;
  idata(13) = kFormatVersion;

  if (theChannel.sendID(dbTag, commitTag, idata) < 0) {
    opserr << "LadrunoAEMInterface2D::sendSelf - failed to send ID\n";
    return -1;
  }

  // Pack all floating-point parameters and committed state into ONE Vector
  // so FileDatastore (which keys by (dbTag, commitTag, size)) can never clobber
  // same-sized sub-vectors (e.g., nSprings=8, nRebars=7 -> both size 56).
  const int payloadSize =
      26 + nRebars * 13 +
      ((baseStateFlag > 0) ? (1 + nSprings_ * 12 + nRebars * 8) : 0) +
      (hasKc ? 36 : 0) + (hasCompact ? 2 : 0);
  Vector payload(payloadSize);
  int idx = 0;

  payload(idx++) = p0_[0];
  payload(idx++) = p0_[1];
  payload(idx++) = p1_[0];
  payload(idx++) = p1_[1];
  payload(idx++) = thickness_;
  payload(idx++) = mat_.E;
  payload(idx++) = mat_.G;
  payload(idx++) = mat_.ft;
  payload(idx++) = mat_.fc;
  payload(idx++) = mat_.eps_c0;
  payload(idx++) = mat_.eps_cu;
  payload(idx++) = mat_.tau0;
  payload(idx++) = mat_.mu;
  payload(idx++) = mat_.res_shear_factor;
  payload(idx++) = mat_.eps_sep;
  payload(idx++) = mat_.min_stiff_factor;
  payload(idx++) = mat_.tension_softening_eps;
  payload(idx++) = mat_.Gf;
  payload(idx++) = mat_.GfII;
  payload(idx++) = mat_.w_sep;
  payload(idx++) = volI_;
  payload(idx++) = volJ_;
  payload(idx++) = userAlphaM_;
  payload(idx++) = userBetaK_;
  payload(idx++) = userBetaK0_;
  payload(idx++) = userBetaKc_;

  for (int r = 0; r < nRebars; ++r) {
    const RebarInput& rb = rebars_[static_cast<size_t>(r)];
    payload(idx++) = rb.pt[0];
    payload(idx++) = rb.pt[1];
    payload(idx++) = rb.area;
    payload(idx++) = rb.axis[0];
    payload(idx++) = rb.axis[1];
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
    payload(idx++) = iface_.sigma2;
    for (int s = 0; s < nSprings_; ++s) {
      const LadrunoAEMKernel2D::MatrixSpringState& st =
          iface_.springs[static_cast<size_t>(s)].state;
      payload(idx++) = st.cracked ? 1.0 : 0.0;
      payload(idx++) = st.cut ? 1.0 : 0.0;
      payload(idx++) = st.eps_max_t;
      payload(idx++) = st.eps_max_c;
      payload(idx++) = st.eps_p_c;
      payload(idx++) = st.eps_cut_c;
      payload(idx++) = st.gam_p;
      payload(idx++) = st.sig_c;
      payload(idx++) = st.tau_c;
      payload(idx++) = st.z;
      payload(idx++) = st.x;
      payload(idx++) = (mat_.principal && static_cast<size_t>(s) < iface_.springK.size())
                           ? iface_.springK[static_cast<size_t>(s)]
                           : 0.0;
    }

    for (int r = 0; r < nRebars; ++r) {
      const LadrunoAEMKernel2D::RebarSpringState& st =
          iface_.rebars[static_cast<size_t>(r)].state;
      payload(idx++) = st.cut ? 1.0 : 0.0;
      payload(idx++) = st.eps_p;
      payload(idx++) = st.alpha_back;
      payload(idx++) = st.sig_c;
      payload(idx++) = st.tau_c;
      payload(idx++) = st.soften_rem;
      payload(idx++) = st.eps_cut;
      payload(idx++) = st.eps_max_cut;
    }
  }

  if (hasKc) {
    for (int r = 0; r < 6; ++r) {
      for (int c = 0; c < 6; ++c) {
        payload(idx++) = (*Kc)(r, c);
      }
    }
  }
  if (hasCompact) {
    payload(idx++) = mat_.compact_eps;
    payload(idx++) = mat_.compact_ratio;
  }

  if (theChannel.sendVector(dbTag, commitTag, payload) < 0) {
    opserr << "LadrunoAEMInterface2D::sendSelf - failed to send payload\n";
    return -1;
  }

  return 0;
}

int
LadrunoAEMInterface2D::recvSelf(
    int commitTag, Channel& theChannel, FEM_ObjectBroker& /*theBroker*/)
{
  constexpr int kFormatVersion = 5;
  const int dbTag = this->getDbTag();

  ID idata(14);
  if (theChannel.recvID(dbTag, commitTag, idata) < 0) {
    opserr << "ERROR LadrunoAEMInterface2D::recvSelf - failed to receive ID (size 14); "
              "database may have been saved by an incompatible earlier build\n";
    return -1;
  }

  if (idata(13) != kFormatVersion) {
    opserr << "ERROR LadrunoAEMInterface2D::recvSelf - unsupported serialization version "
           << idata(13) << " (expected " << kFormatVersion
           << "); database saved by an earlier or incompatible build cannot be restored\n";
    return -1;
  }

  this->setTag(idata(0));
  connectedExternalNodes_(0) = idata(1);
  connectedExternalNodes_(1) = idata(2);
  nSprings_ = idata(3);
  mat_.kind = idata(4);
  shearLocking_ = (idata(5) != 0);
  corotational_ = (idata(6) != 0);
  includeKg_ = (idata(7) != 0);
  cutRebarOnMatrixSep_ = (idata(8) != 0);
  const int nRebars = idata(9);
  const int rawStateFlag = idata(10);
  gridShear_ = (idata(11) != 0);
  mat_.principal = (idata(12) != 0);

  if (mat_.principal && ladruno_parallelBuild()) {
    opserr << "ERROR LadrunoAEMInterface2D::recvSelf - -principal is refused in "
              "OpenSeesSP / OpenSeesMP: a block on a partition boundary would miss faces\n";
    return -1;
  }

  if (shearLocking_ && gridShear_) {
    opserr << "LadrunoAEMInterface2D::recvSelf - contradictory shearLocking and gridShear flags\n";
    return -1;
  }

  if (nSprings_ < 0 || nRebars < 0) {
    opserr << "LadrunoAEMInterface2D::recvSelf - negative spring/rebar count\n";
    return -1;
  }

  if ((rawStateFlag & ~15) != 0) {
    opserr << "ERROR LadrunoAEMInterface2D::recvSelf - invalid stateFlag (" << rawStateFlag << ")\n";
    return -1;
  }
  const int baseStateFlag = rawStateFlag & 3;
  const bool isApartFlag = (baseStateFlag == 3);
  const bool hasKc = ((rawStateFlag & 4) != 0);
  const bool hasCompact = ((rawStateFlag & 8) != 0);

  const bool hasState = (baseStateFlag > 0 && nSprings_ > 0);
  const int payloadSize =
      26 + nRebars * 13 + (hasState ? (1 + nSprings_ * 12 + nRebars * 8) : 0) +
      (hasKc ? 36 : 0) + (hasCompact ? 2 : 0);
  Vector payload(payloadSize);
  if (theChannel.recvVector(dbTag, commitTag, payload) < 0) {
    opserr << "ERROR LadrunoAEMInterface2D::recvSelf - failed to receive payload (size "
           << payloadSize << "); database may be from an incompatible earlier build\n";
    return -1;
  }

  int idx = 0;
  p0_[0] = payload(idx++);
  p0_[1] = payload(idx++);
  p1_[0] = payload(idx++);
  p1_[1] = payload(idx++);
  thickness_ = payload(idx++);
  mat_.E = payload(idx++);
  mat_.G = payload(idx++);
  mat_.ft = payload(idx++);
  mat_.fc = payload(idx++);
  mat_.eps_c0 = payload(idx++);
  mat_.eps_cu = payload(idx++);
  mat_.tau0 = payload(idx++);
  mat_.mu = payload(idx++);
  mat_.res_shear_factor = payload(idx++);
  mat_.eps_sep = payload(idx++);
  mat_.min_stiff_factor = payload(idx++);
  mat_.tension_softening_eps = payload(idx++);
  mat_.Gf = payload(idx++);
  mat_.GfII = payload(idx++);
  mat_.w_sep = payload(idx++);
  volI_ = payload(idx++);
  volJ_ = payload(idx++);
  const double rAlphaM = payload(idx++);
  const double rBetaK = payload(idx++);
  const double rBetaK0 = payload(idx++);
  const double rBetaKc = payload(idx++);

  if (!std::isfinite(mat_.GfII) || mat_.GfII < 0.0) {
    opserr << "ERROR LadrunoAEMInterface2D::recvSelf - invalid GfII value (" << mat_.GfII << ")\n";
    return -1;
  }
  if (mat_.principal &&
      (!std::isfinite(volI_) || !std::isfinite(volJ_) || !(volI_ > 0.0) || !(volJ_ > 0.0))) {
    opserr << "ERROR LadrunoAEMInterface2D::recvSelf - invalid -principal block volumes ("
           << volI_ << ", " << volJ_ << ")\n";
    return -1;
  }
  if (!std::isfinite(rAlphaM) || !std::isfinite(rBetaK) ||
      !std::isfinite(rBetaK0) || !std::isfinite(rBetaKc)) {
    opserr << "ERROR LadrunoAEMInterface2D::recvSelf - non-finite Rayleigh damping factors\n";
    return -1;
  }
  const bool expectKc = (!isApartFlag && rBetaKc != 0.0);
  if (expectKc != hasKc) {
    opserr << "ERROR LadrunoAEMInterface2D::recvSelf - inconsistent betaKc (" << rBetaKc
           << ") and Kc presence flag (" << (hasKc ? 1 : 0) << ")\n";
    return -1;
  }

  rebars_.clear();
  if (nRebars > 0) {
    rebars_.resize(static_cast<size_t>(nRebars));
    for (int r = 0; r < nRebars; ++r) {
      RebarInput& rb = rebars_[static_cast<size_t>(r)];
      rb.pt[0] = payload(idx++);
      rb.pt[1] = payload(idx++);
      rb.area = payload(idx++);
      rb.axis[0] = payload(idx++);
      rb.axis[1] = payload(idx++);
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
  pendingSigma2_ = 0.0;
  pendingMatStates_.clear();
  pendingSpringK_.clear();
  pendingRebarStates_.clear();

  if (hasState) {
    pendingSigma2_ = payload(idx++);
    pendingMatStates_.resize(static_cast<size_t>(nSprings_));
    pendingSpringK_.assign(static_cast<size_t>(nSprings_), 0.0);
    for (int s = 0; s < nSprings_; ++s) {
      LadrunoAEMKernel2D::MatrixSpringState& st =
          pendingMatStates_[static_cast<size_t>(s)];
      st.cracked = (payload(idx++) != 0.0);
      st.cut = (payload(idx++) != 0.0);
      st.eps_max_t = payload(idx++);
      st.eps_max_c = payload(idx++);
      st.eps_p_c = payload(idx++);
      st.eps_cut_c = payload(idx++);
      st.gam_p = payload(idx++);
      st.sig_c = payload(idx++);
      st.tau_c = payload(idx++);
      st.z = payload(idx++);
      st.x = payload(idx++);
      pendingSpringK_[static_cast<size_t>(s)] = payload(idx++);
    }

    if (nRebars > 0) {
      pendingRebarStates_.resize(static_cast<size_t>(nRebars));
      for (int r = 0; r < nRebars; ++r) {
        LadrunoAEMKernel2D::RebarSpringState& st =
            pendingRebarStates_[static_cast<size_t>(r)];
        st.cut = (payload(idx++) != 0.0);
        st.eps_p = payload(idx++);
        st.alpha_back = payload(idx++);
        st.sig_c = payload(idx++);
        st.tau_c = payload(idx++);
        st.soften_rem = payload(idx++);
        st.eps_cut = payload(idx++);
        st.eps_max_cut = payload(idx++);
      }
    }

    hasPendingState_ = true;
    pendingSeparated_ = (baseStateFlag >= 2);
    pendingApart_ = isApartFlag;
  }

  Matrix kcTmp(6, 6);
  if (hasKc) {
    for (int r = 0; r < 6; ++r) {
      for (int c = 0; c < 6; ++c) {
        const double v = payload(idx++);
        if (!std::isfinite(v)) {
          opserr << "ERROR LadrunoAEMInterface2D::recvSelf - non-finite Kc entry\n";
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
    const bool isConcrete = (mat_.kind == LadrunoAEMKernel2D::MAT_CONCRETE);
    if (!LadrunoAEM::checkCompaction(
            isConcrete, mat_.eps_cu, rCompactEps, rCompactRatio, true, &compactReason)) {
      opserr << "ERROR LadrunoAEMInterface2D::recvSelf - " << compactReason.c_str() << "\n";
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
  if (!allCut && hasState && !pendingMatStates_.empty()) {
    allCut = true;
    for (size_t s = 0; s < pendingMatStates_.size(); ++s) {
      if (!pendingMatStates_[s].cut) {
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
    if (Kc == nullptr || Kc->noRows() != 6 || Kc->noCols() != 6) {
      delete Kc;
      Kc = new Matrix(6, 6);
    }
    *Kc = kcTmp;
  } else if (Kc != nullptr) {
    delete Kc;
    Kc = nullptr;
  }

  // Rebuild interface caches immediately when restoring into a live domain.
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
LadrunoAEMInterface2D::Print(OPS_Stream& s, int flag)
{
  if (flag == OPS_PRINT_CURRENTSTATE || flag == 0) {
    s << "LadrunoAEMInterface2D, tag: " << this->getTag() << "\n";
    s << "  Connected Nodes: " << connectedExternalNodes_(0) << " "
      << connectedExternalNodes_(1) << "\n";
    s << "  Face: (" << p0_[0] << ", " << p0_[1] << ") -> ("
      << p1_[0] << ", " << p1_[1] << "), t=" << thickness_
      << ", nSprings=" << nSprings_
      << ", nRebars=" << static_cast<int>(rebars_.size()) << "\n";
    s << "  Separated: " << (iface_.separated ? 1 : 0)
      << ", apart: " << (iface_.apart ? 1 : 0)
      << ", damage: " << LadrunoAEMKernel2D::interfaceDamageRatio(iface_) << "\n";
    if (mat_.principal) {
      s << "  Principal: on, volI=" << volI_ << ", volJ=" << volJ_
        << ", sigma2=" << iface_.sigma2 << "\n";
    }
    s << "  Resisting Force: " << P_;
  }
}

Response*
LadrunoAEMInterface2D::setResponse(const char** argv, int argc, OPS_Stream& output)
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
    output.tag("ResponseType", "Mz_i");
    output.tag("ResponseType", "Fx_j");
    output.tag("ResponseType", "Fy_j");
    output.tag("ResponseType", "Mz_j");
    theResponse = new ElementResponse(this, 1, Vector(6));
  } else if (std::strcmp(argv[0], "damage") == 0) {
    output.tag("ResponseType", "damageRatio");
    theResponse = new ElementResponse(this, 2, Vector(1));
  } else if (std::strcmp(argv[0], "separated") == 0) {
    output.tag("ResponseType", "separated");
    theResponse = new ElementResponse(this, 3, Vector(1));
  } else if (std::strcmp(argv[0], "crackWidth") == 0) {
    output.tag("ResponseType", "crackWidth");
    theResponse = new ElementResponse(this, 4, Vector(1));
  } else if (std::strcmp(argv[0], "dtcr") == 0 ||
             std::strcmp(argv[0], "dtCritical") == 0) {
    output.tag("ResponseType", "dtCritical");
    theResponse = new ElementResponse(this, 5, Vector(1));
  } else if (mat_.principal && std::strcmp(argv[0], "sigma2") == 0) {
    output.tag("ResponseType", "sigma2");
    theResponse = new ElementResponse(this, 6, Vector(1));
  }

  output.endTag();
  if (theResponse == nullptr) {
    return this->Element::setResponse(argv, argc, output);
  }
  return theResponse;
}

int
LadrunoAEMInterface2D::getResponse(int responseID, Information& eleInformation)
{
  switch (responseID) {
    case 1:
      return eleInformation.setVector(P_);
    case 2: {
      Vector v(1);
      v(0) = LadrunoAEMKernel2D::interfaceDamageRatio(iface_);
      return eleInformation.setVector(v);
    }
    case 3: {
      Vector v(1);
      v(0) = iface_.separated ? 1.0 : 0.0;
      return eleInformation.setVector(v);
    }
    case 4: {
      Vector v(1);
      v(0) = this->computeMaxCrackWidth();
      return eleInformation.setVector(v);
    }
    case 5: {
      Vector v(1);
      const double dt = this->getExplicitCriticalTimeStep();
      v(0) = (dt > 0.0) ? dt : 0.0;
      return eleInformation.setVector(v);
    }
    case 6: {
      Vector v(1);
      v(0) = iface_.sigma2;
      return eleInformation.setVector(v);
    }
    default:
      return this->Element::getResponse(responseID, eleInformation);
  }
}
