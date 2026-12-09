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

// Ladruno: LadrunoHS -- Hardening Soil (Schanz, Vermeer & Bonnier 1999) and
// Hardening Soil with Small-Strain Stiffness (HSsmall, Benz 2007) nDMaterial
// with selectable Lode-angle cross-section (-lodeShape mc vs -lodeShape mn,
// Panteghini & Lagioia 2014).
//
// One self-contained class drives all dimensional views (ThreeDimensional,
// PlaneStrain, AxiSymmetric, PlaneStress, PlateFiber) via a `dim_` mode.
// Backed by the OpenSees-free C++17 constitutive kernel LadrunoHSKernel.h.
//
// See Ladruno_implementation/210_ladruno_hs_plan.md. classTag 33029.
// Written: N. Mora-Bowen (Ladruno), 2026.

#ifndef LadrunoHS_h
#define LadrunoHS_h

#include <NDMaterial.h>
#include <Matrix.h>
#include <Vector.h>
#include <LadrunoHSKernel.h>

class LadrunoHS : public NDMaterial {
 public:
  enum {
    DIM_3D = 0,          // {00,11,22,01,12,02}      order 6
    DIM_PSTRAIN,         // {00,11,01}  (eps22=0)    order 3
    DIM_AXISYM,          // {00,11,22,01}            order 4
    DIM_PLATEFIBER,      // {00,11,01,12,20} sig22=0 order 5
    DIM_PSTRESS          // {00,11,01}  sig22=0      order 3
  };

  LadrunoHS();
  LadrunoHS(int tag,
            const LadrunoHSKernel::HSParams& params,
            double rho = 0.0,
            int dimMode = DIM_3D,
            int stage = 1,
            bool implex = false,
            bool hasSig0 = false,
            const double sig0Comp[6] = nullptr,
            int implexOpts = 0);   // Ladruno WP-260c2: IMPLEX_COMMIT | IMPLEX_FREEZE_GE (needs implex)
  enum { IMPLEX_COMMIT = 1, IMPLEX_FREEZE_GE = 2 };
  ~LadrunoHS() override;

  const char* getClassType(void) const override { return "LadrunoHS"; }

  int setTrialStrain(const Vector& v) override;
  int setTrialStrain(const Vector& v, const Vector& r) override;
  int setTrialStrainIncr(const Vector& v) override;
  int setTrialStrainIncr(const Vector& v, const Vector& r) override;

  const Matrix& getTangent(void) override;
  const Matrix& getInitialTangent(void) override;
  const Vector& getStress(void) override;
  const Vector& getStrain(void) override;
  double getStressZZ(void) override;

  int commitState(void) override;
  int revertToLastCommit(void) override;
  int revertToStart(void) override;

  NDMaterial* getCopy(void) override;
  NDMaterial* getCopy(const char* type) override;
  const char* getType(void) const override;
  int getOrder(void) const override { return ncomp_; }

  double getRho(void) override { return rho_; }

  // Ladruno WP-232k (MPM soil particles, tests/mpm_soil_interface.md D4): the MPM host
  // refuses -sig0/-sig03 at particles (D6) and admits a symmetric system only under
  // -implex without small strain (D15, amended by WP-268: implexTangentIsSymmetric below).
  bool usesImplex(void) const { return implex_; }
  // WP-268: under -implex the tangent is the exact derivative of the extrapolated map. For
  // HS it is C_e(Gur s_n), symmetric; for HSsmall (G0_ref > Gur_ref) it is C_e(G_sec) +
  // (kappa deps_v m + 2 deps_dev) (x) dG_sec/deps, UNSYMMETRIC (the MPM host reads this,
  // LadrunoMPMSoil.cpp unsymmetricSoil, D15).
  // WP-260c2: -implexGe frozen makes the HSsmall IMPL-EX tangent C_e(Ge frozen), symmetric.
  bool implexTangentIsSymmetric(void) const {
    return implex_ && (implexFreezeGe_ || !(params_.use_small_strain && params_.G0_ref > params_.Gur_ref));
  }
  // Ladruno WP-260c2 (Contract #1b, on the existing API): the IMPL-EX error of the last commit,
  // |dsig_p_trial - dsig_p_n| / max(|sig_impl|, p_ref * 1e-6): the extrapolated plastic correction the step ran on vs
  // the implicit one it committed, relative to the implicit stress. 0 without -implex.
  double getImplexError(void) const { return implexError_; }
  int implexOptsWord(void) const {           // WP-260c2: the IMPLEX_* bits this instance runs with
    return (implexCommit_ ? IMPLEX_COMMIT : 0) | (implexFreezeGe_ ? IMPLEX_FREEZE_GE : 0);
  }
  bool hasInitialStress(void) const { return has_sig0_; }

  int sendSelf(int commitTag, Channel& theChannel) override;
  int recvSelf(int commitTag, Channel& theChannel, FEM_ObjectBroker& theBroker) override;
  void Print(OPS_Stream& s, int flag = 0) override;

  int setParameter(const char** argv, int argc, Parameter& param) override;
  int updateParameter(int parameterID, Information& info) override;

  // Ladruno WP-258: re-entrant on DIFFERENT instances for every option (HS,
  // -smallStrain, -implex, -sigmat, -sig0/-sig03; every dimension mode). The
  // kernel (LadrunoHSKernel.h) is pure -- stack arrays and a const HSParams& --
  // the return buffers are per instance, IMPL-EX state is per instance, nothing
  // on these paths writes opserr or throws, and the tag-stage registry is read
  // through an atomic generation (written only on the main thread). Audit:
  // Ladruno_implementation/258_thread_safe_soil_materials.md section 2.3.
  bool ladrunoThreadSafeUpdate(void) const override { return true; }
  bool ladrunoThreadSafeForm(void) const override { return true; }

  Response* setResponse(const char** argv, int argc, OPS_Stream& s) override;
  int getResponse(int responseID, Information& matInfo) override;

 private:
  void setupDim(void);
  void syncStageFromRegistry(void);
  void applyStageTransition(int newStage);
  int  integrate3D(const double epsComp[6]);
  int  integrateImplexCommit(void);   // WP-260c2 -implexCommit: the deferred implicit return map, at commitState
  void condenseTangent(double D[6][6]) const;
  void buildInitialTangent6x6(double Kt[6][6]) const;

  LadrunoHSKernel::HSParams params_;
  double rho_;
  int    dim_;
  int    ncomp_;
  int    vmap_[6];
  bool   condense_;
  int    stage_;       // 0 = elastic gravity stage; 1 = elastoplastic HS/HSsmall
  bool   implex_;      // Oliver et al. (2008) IMPL-EX explicit-implicit scheme
  bool   has_sig0_;
  double sig0_comp_[6];

  // Committed state & trial state (compression-positive inside kernel):
  LadrunoHSKernel::HSState st_n_;
  LadrunoHSKernel::HSState st_trial_;
  LadrunoHSKernel::ActiveRegime regime_n_;
  LadrunoHSKernel::ActiveRegime regime_trial_;
  double dsig_p_n_[6];        // committed plastic stress correction for IMPL-EX
  double dsig_p_trial_[6];    // trial plastic stress correction for IMPL-EX
  double sig_impl_trial_[6];  // implicit return-map trial stress for IMPL-EX commit
  double cEps22_comp_;        // committed out-of-plane compressive strain in condensed modes
  double Dtan_[6][6];         // 6x6 trial algorithmic tangent
  double Dtan_n_[6][6];       // 6x6 committed algorithmic tangent
  double d22Slope_;           // sigma_33 condensation Newton slope (WP-268: pre-IMPL-EX-fix Dtan_[2][2])
  bool   refused_;            // WP-99 commit-refusal latch when setTrialStrain fails
  // Ladruno WP-260c2. -implexCommit (G-OPT): an IMPL-EX trial evaluates the predictor only and the implicit return map
  // runs once, at commitState, at the converged strain (a refused return refuses the commit). -implexGe frozen (G-OPT,
  // HSsmall): the predictor's Ge is the committed one (implex_predictor_3d_comp freezeGe), so a step is linear.
  bool   implexCommit_;
  bool   implexFreezeGe_;
  bool   implexPending_;      // the last trial deferred its implicit return map
  double sig_tr_trial_[6];    // the last deferred trial's IMPL-EX predictor stress
  double implexError_;        // getImplexError()
  bool   registered_in_tag_map_;  // tracks ref-counted registration in ladrunoHSTagStageMap()
  unsigned long long stageGenSeen_;  // Ladruno WP-258: registry generation at this instance's last sync

  // Element-facing return buffers (sized to ncomp_):
  Vector stressOut_;
  Vector strainOut_;
  Matrix tangentOut_;
  Matrix initTangentOut_;
};

void* OPS_LadrunoHS(void);
void* OPS_LadrunoHSSmall(void);

#endif  // LadrunoHS_h
