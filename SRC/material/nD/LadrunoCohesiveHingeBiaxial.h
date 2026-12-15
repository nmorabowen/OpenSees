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

// Ladruno: COUPLED biaxial cohesive moment-rotation law for the
// LadrunoDispBeamColumn3d Tier-2 embedded hinge (ADR 34). An NDMaterial of
// ORDER 2: strain = the rotation-jump vector [[theta]] = [alpha_z, alpha_y],
// stress = the cohesive moment vector [M_z, M_y], tangent = the 2x2 dM/dalpha.
// A discrete cohesive law with an Mz-My INTERACTION SURFACE (ellipse) carrying a
// fracture energy per bending axis (Gf_z, Gf_y) directly — no characteristic
// length. The coupled generalization of the scalar LadrunoCohesiveHinge (33003):
// it reduces EXACTLY to that scalar law on each pure bending axis.
//
// Formulation (mixed-mode rigid-softening + isotropic secant damage):
//   per-axis penalty Kpen_i = penaltyRatio*Mc_i^2/(2 Gf_i) (floored at Mc_i^2/2Gf_i),
//   activation jump alpha0_i = Mc_i/Kpen_i, normalized jump e_i = alpha_i/alpha0_i.
//   ELLIPTICAL norm r = sqrt(e_z^2 + e_y^2): r<=1 -> CLOSED (M_i = Kpen_i alpha_i,
//   onset ellipse sqrt((Mz/Mcz)^2+(My/Mcy)^2)=1); r>1 -> damage. History r_max.
//   Mode mix w_z = e_z^2/r^2, w_y = e_y^2/r^2; S = w_z Mc_z^2/Kpen_z + w_y Mc_y^2/Kpen_y
//   (peak-scale, LINEAR -> exact pure-axis reduction). Fracture energy by Benzeggagh-Kenane:
//   Gf_mix = Gf_z + (Gf_y - Gf_z) w_y^eta (eta=1 -> linear; eta!=1 makes D mix-dependent and
//   the 2x2 tangent's off-radial mode-mix term live). Effective 1D law T_eff(r) (T_eff*dr = M*dalpha):
//   pre-peak T_eff = S r; softening calibrated to int T_eff dr = Gf_mix
//     EXP    T_eff = S exp(-A(r-1)),  A = S/(Gf_mix - S/2)
//     LINEAR T_eff = S(1-(r-1)/r_f),  r_f = 2(Gf_mix - S/2)/S
//   Isotropic secant damage D = 1 - T_eff(r)/(S r) while LOADING; M_i = (1-D) Kpen_i alpha_i.
//   D is the internal variable (WP-217, ADR 34 2026-10-29): with (r_max, w) the state at its
//   last growth, loading is D_law(alpha) >= D(r_max, w); otherwise D is frozen (elastic-secant,
//   conservative, exact diagonal tangent). eta = 1: D = D(r) and this is r >= r_max.
//   Reduces to LadrunoCohesiveHinge(Mc_i, Gf_i) on each pure axis (peak, shape, Gf).
//
// classTag ND_TAG_LadrunoCohesiveHingeBiaxial = 33004 (Ladruno private ND band).
// See Ladruno_implementation/34_ladruno_cohesive_hinge_biaxial_adr.md.
// Written: N. Mora-Bowen (Ladruno), 2026.

#ifndef LadrunoCohesiveHingeBiaxial_h
#define LadrunoCohesiveHingeBiaxial_h

#include <NDMaterial.h>
#include <Vector.h>
#include <Matrix.h>
#include <LadrunoImplexClock.h>
#include <LadrunoStateSlots.h>   // ladrunoSnapshot (WP-302b)

class LadrunoCohesiveHingeBiaxial : public NDMaterial
{
 public:
  enum SofteningShape { EXP = 0, LINEAR = 1 };

  LadrunoCohesiveHingeBiaxial(int tag, double Mcz, double Gfz, double Mcy, double Gfy,
                              int shape = EXP, double penaltyRatio = 1000.0,
                              double bkEta = 1.0, double P0 = 0.0,
                              double alphaPM = 0.5, bool implex = false,
                              double P0t = 0.0, double Pbal = 0.0, double muBal = 1.0);
  LadrunoCohesiveHingeBiaxial();
  ~LadrunoCohesiveHingeBiaxial();

  const char* getClassType(void) const { return "LadrunoCohesiveHingeBiaxial"; }

  int setTrialStrain(const Vector& v);
  int setTrialStrain(const Vector& v, const Vector& r);
  const Vector& getStress(void)        { return Tstress; }
  const Vector& getStrain(void)        { return Tstrain; }
  const Matrix& getTangent(void)       { return Ttangent; }
  const Matrix& getInitialTangent(void);

  void setAxialForce(double P)   { P_axial = P; }
  double getAxialForce(void) const { return P_axial; }
  double getPMMultiplier(void) const;
  double getPMDerivative(void) const;
  void setPM(double p0, double apm) { P0 = p0; alphaPM = apm; P0t = 0.0; Pbal = 0.0; }
  void setPMBal(double p0c, double p0t, double pbal, double mubal) {
    P0 = p0c; P0t = p0t; Pbal = pbal; muBal = mubal;
  }
  bool hasPM(void) const         { return P0 > 0.0; }
  bool isImplex(void) const      { return implex; }
  void setImplex(bool flag)      { implex = flag; }
  void setImplexClock(int m)     { implexClock.mode = m; }   // WP-217: LadrunoImplexClock::STEP | PSEUDO
  int  getImplexClock(void) const { return implexClock.mode; }
  double getImplexError(void) const;

  int commitState(void);
  int revertToLastCommit(void);
  int revertToStart(void);

  NDMaterial* getCopy(void);
  NDMaterial* getCopy(const char* type);
  const char* getType(void) const  { return "BeamHingeBiaxial"; }
  int getOrder(void) const         { return 2; }

  int sendSelf(int commitTag, Channel& theChannel);
  int recvSelf(int commitTag, Channel& theChannel, FEM_ObjectBroker& theBroker);

  void Print(OPS_Stream& s, int flag = 0);

  Response* setResponse(const char** argv, int argc, OPS_Stream& s);
  int getResponse(int responseID, Information& matInfo);

  int setParameter(const char** argv, int argc, Parameter& param);
  int updateParameter(int parameterID, Information& info);

  double getEnergy(void) { return Twork; }   // path work int M . dalpha

  bool ladrunoThreadSafeUpdate(void) const { return true; }
  bool ladrunoThreadSafeForm(void) const   { return true; }

 private:
  void computeDerived(void);   // per-axis Kpen/alpha0 from (Mc_i, Gf_i), enforce the floor
  // effective 1D law at the current mix (w_z,w_y) and history r_max:
  //   returns S, Gf_mix, T_eff(r_max), dT_eff/dr(r_max)
  void effectiveLaw(double wz, double wy, double rMax,
                    double& S, double& Teff, double& dTeff) const;
  // D = 1 - T_eff(rr)/(S rr) at mix (wz, wy), clamped to [0,1]
  double damageAt(double wz, double wy, double rr) const;

  // material parameters
  double Mcz, Gfz, Mcy, Gfy;
  int    shape;
  double penaltyRatio;
  double bkEta;            // Benzeggagh-Kenane mode-mix exponent (1 = linear Gf interpolation)
  double P0;               // axial compressive capacity for P-M interaction (<=0 disables)
  double alphaPM;          // parabolic P-M interaction coefficient
  double P0t;              // tensile axial capacity for -pmBal (>0 enables 4-parameter RC balance law)
  double Pbal;             // compressive balance axial load for -pmBal (0 < Pbal < P0)
  double muBal;            // balance moment ratio M_bal / M_0 for -pmBal
  bool   implex;           // Oliver et al. (2008) IMPL-EX integration flag

  // transient axial force supplied by parent beam element
  double P_axial;

  // derived (rebuilt by computeDerived, never serialized)
  double Kpenz, Kpeny;     // per-axis near-rigid penalties
  double a0z, a0y;         // per-axis activation jumps Mc_i/Kpen_i
  Matrix Kinit;            // diag(Kpenz, Kpeny) — closed-hinge initial tangent

  // committed history
  double CrMax;            // r at the last damage growth (eta = 1: max r ever seen)
  double CrMax_old;        // previous step committed max r (for IMPL-EX extrapolation)
  Vector Cstrain;          // committed jump (work anchor)
  Vector Cstress;          // committed moment (work anchor)
  double Cwork;            // committed path work int M . dalpha
  double dtime_n_commit;
  int    implexCommittedSteps;
  double Cwz, Cwy;         // WP-217: mode mix at the last damage growth; D_c = D(CrMax, Cwz, Cwy)
  LadrunoImplexClock implexClock;   // WP-217: per-step frozen extrapolation factor

  // trial state
  Vector Tstrain;          // [alpha_z, alpha_y]
  Vector Tstress;          // [M_z, M_y]
  Matrix Ttangent;         // 2x2 dM/dalpha
  double TrMax;
  double Twork;
  double Twz, Twy;         // trial mix of the damage state
  double TD;               // trial (implicit) damage

  // ladrunoSnapshot (WP-302b): the committed history, the trial state a commit
  // leaves (the moment, the tangent, the trial damage) and the IMPL-EX clock
  struct SnapSaved {
    double P_axial;
    double CrMax, CrMax_old, Cstrain[2], Cstress[2], Cwork, dtime_n_commit, Cwz, Cwy;
    int    implexCommittedSteps;
    LadrunoImplexClock implexClock;
    double Tstrain[2], Tstress[2], Ttangent[2][2], TrMax, Twork, Twz, Twy, TD;
  };
  LadrunoStateSlots<SnapSaved>* snap;   // null until a snapshot is taken (WP-302b)
};

#endif
