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
//
// Connects two 2D 3-DOF rigid-block centroid nodes [ux_i, uy_i, rz_i, ux_j, uy_j, rz_j]
// across a shared straight interface segment [p0, p1] discretized into nSprings
// normal/shear matrix spring pairs plus optional reinforcement bar springs.
//
// Mass lives on the rigid-block Nodes; this element contributes zero mass of its own
// and delegates constitutive/kinematic evaluation to LadrunoAEMKernel2D.h.

#ifndef LadrunoAEMInterface2D_h
#define LadrunoAEMInterface2D_h

#include <Element.h>
#include <ID.h>
#include <Matrix.h>
#include <Vector.h>
#include <vector>
#include <unordered_map>

#include "LadrunoAEMExplicitCFL.h"
#include "LadrunoAEMKernel2D.h"

class Node;
class Domain;
class Channel;
class FEM_ObjectBroker;
class Response;
class Information;
class ElementalLoad;

class LadrunoAEMInterface2D : public Element
{
 public:
  struct RebarInput {
    double pt[2] = {0.0, 0.0};
    double area = 0.0;
    double axis[2] = {1.0, 0.0};
    LadrunoAEMKernel2D::RebarMat2D mat;
  };

  LadrunoAEMInterface2D(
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
      bool gridShear = false,
      double volI = 0.0,
      double volJ = 0.0);
  LadrunoAEMInterface2D();
  ~LadrunoAEMInterface2D();

  const char* getClassType(void) const { return "LadrunoAEMInterface2D"; }

  // domain & connectivity
  int getNumExternalNodes(void) const;
  const ID& getExternalNodes(void);
  Node** getNodePtrs(void);
  int getNumDOF(void);
  void setDomain(Domain* theDomain);

  // state management
  int commitState(void);
  int revertToLastCommit(void);
  int revertToStart(void);
  int update(void);
  int setRayleighDampingFactors(
      double alphaM, double betaK, double betaK0, double betaKc) override;
  void onActivate(void) override {}
  void onDeactivate(void) override {}

  // stiffness, mass & residual
  const Matrix& getTangentStiff(void);
  const Matrix& getInitialStiff(void);
  const Matrix& getMass(void);
  double getExplicitCriticalTimeStep(void) override;
  LadrunoAEMExplicitCFL::InterfaceCFLBounds
  computeExplicitCriticalTimeStepWithDegreeMap(
      const std::unordered_map<int, LadrunoAEMExplicitCFL::NodeMassDegreeInfo>& infoByNode);

  void zeroLoad(void);
  int addLoad(ElementalLoad* theLoad, double loadFactor);
  int addInertiaLoadToUnbalance(const Vector& accel);

  const Vector& getResistingForce(void);
  const Vector& getResistingForceIncInertia(void);

  // serialization
  int sendSelf(int commitTag, Channel& theChannel);
  int recvSelf(int commitTag, Channel& theChannel, FEM_ObjectBroker& theBroker);

  // output & recorders
  void Print(OPS_Stream& s, int flag = 0);
  Response* setResponse(const char** argv, int argc, OPS_Stream& output);
  int getResponse(int responseID, Information& eleInformation);

  // read-only diagnostics for Domain-native Contract 2 minor-4 LadrunoRecorder
  const LadrunoAEMKernel2D::Interface2DData& ifaceData(void) const { return iface_; }
  const double* p0(void) const { return p0_; }
  const double* p1(void) const { return p1_; }
  double thickness(void) const { return thickness_; }
  int nSprings(void) const { return nSprings_; }
  bool corotational(void) const { return corotational_; }
  bool gridShear(void) const { return gridShear_; }
  bool principal(void) const { return mat_.principal; }
  double volI(void) const { return volI_; }
  double volJ(void) const { return volJ_; }
  bool volumeSeenI(void) const { return volumeSeenI_; }
  bool volumeSeenJ(void) const { return volumeSeenJ_; }
  void markVolumeSeenI(void) { volumeSeenI_ = true; }
  void markVolumeSeenJ(void) { volumeSeenJ_ = true; }
  const LadrunoAEMKernel2D::MatrixMat2D& matParams(void) const { return mat_; }
  double sigma2(void) const { return iface_.sigma2; }
  void setSigma2(double s2) { iface_.sigma2 = s2; }
  bool isWhole(void) const;
  void addBlockStress(double Si[4], double Sj[4]) const;
  bool faceVolumeGeometry(
      double& area, double nOutI[2], double rI[2], double rJ[2]) const;
  const std::vector<RebarInput>& rebarInputs(void) const { return rebars_; }
  bool isValid(void) const { return valid_; }
  double committedDamage(void) const;
  bool committedSeparated(void) const { return iface_.separated; }
  double committedCrackWidth(void) const;
  void committedResultantForce(double fMid[3]) const;
  uint8_t committedStateCode(void) const;
  void committedRebarStates(std::vector<LadrunoAEMKernel2D::RebarDiag2D>& out) const;

 private:
  void buildInterfaceFromDomain(Domain* theDomain);
  double computeMaxCrackWidth(void) const;
  bool allMatrixSpringsCut(void) const;
  void syncActingRayleighFactors(void);

  ID connectedExternalNodes_;
  Node* theNodes_[2];

  // construction inputs (serialized in sendSelf / recvSelf)
  double p0_[2];
  double p1_[2];
  double thickness_;
  int nSprings_;
  LadrunoAEMKernel2D::MatrixMat2D mat_;
  bool shearLocking_;
  bool gridShear_;
  double volI_;
  double volJ_;
  bool volumeSeenI_ = false;
  bool volumeSeenJ_ = false;
  bool corotational_;
  bool includeKg_;
  bool cutRebarOnMatrixSep_;
  std::vector<RebarInput> rebars_;

  // kernel state
  LadrunoAEMKernel2D::Interface2DData iface_;
  bool valid_;

  // user-supplied Rayleigh factors (saved in sendSelf; restored on reset;
  // base Element holds the currently acting factors per #1467/#1469/#1477)
  double userAlphaM_ = 0.0;
  double userBetaK_ = 0.0;
  double userBetaK0_ = 0.0;
  double userBetaKc_ = 0.0;

  // pending restored state when recvSelf runs before setDomain
  bool hasPendingState_;
  bool pendingSeparated_;
  bool pendingApart_ = false;
  double pendingSigma2_;
  std::vector<LadrunoAEMKernel2D::MatrixSpringState> pendingMatStates_;
  std::vector<double> pendingSpringK_;
  std::vector<LadrunoAEMKernel2D::RebarSpringState> pendingRebarStates_;

  // per-instance matrices & force vectors (6 DOF, no shared statics)
  Matrix K_;
  Matrix Ki_;
  Matrix M0_;
  Vector P_;
  Vector Pinc_;
};

#endif  // LadrunoAEMInterface2D_h
