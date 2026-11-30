/* ****************************************************************** **
**    OpenSees - Open System for Earthquake Engineering Simulation    **
**          Pacific Earthquake Engineering Research Center            **
**                                                                    **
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

// Authors: Nicolas Mora Bowen, Guppi (Ladruño)
// Created: 06/2026
//
// Description: SolidTransformationCorot — the COROTATIONAL geometry method
// (v2). Large rigid-body ROTATION + large displacement, but SMALL material
// strain. It strips the element rigid rotation R so the constitutive core sees
// only small strain in a co-rotating frame, then rotates the core force /
// stiffness back to global and adds the geometric (load-) stiffness implied by
// the configuration-dependence of R. It REUSES the full small-strain material
// library (setTrialStrain) — no finite-strain material is involved.
//
//   getStrainMeasure() == SmallStrain   (like linear; the element runs its
//                                        normal std/bbar/uri/ssp B-matrix path
//                                        on the de-rotated displacement)
//
// THEORY (see Ladruno_implementation/10_solid_corotational_adr.md and the two
// independent derivations folded into it). For a continuum element with
// TRANSLATIONAL DOFs only:
//
//   * Rotation R = polar(H), Procrustes best fit, from the nodal cloud:
//         H = Σ_a (x_a − x_c)(X_a − X_c)ᵀ ,   R = H S⁻¹ ,  S = (HᵀH)^½.
//     Chosen over polar-of-volume-averaged-F because H needs only nodal
//     coordinates — exactly what the seam update() is handed — whereas F̄ would
//     need shape-function gradients the wrapper never receives.
//
//   * Deformational (corotated) displacement, fed to the small-strain core:
//         u_d,a = Rᵀ (x_a − x_c) − (X_a − X_c).
//     Under any rigid body motion x_a = Q X_a + c the polar gives R = Q exactly,
//     so u_d ≡ 0 ⇒ ε = 0 ⇒ σ = 0 ⇒ f = 0. The rigid-rotation / zero-stress gate
//     is therefore an ALGEBRAIC IDENTITY (its only failure mode is a non-exact
//     R — so the polar iteration converges to ~machine precision). No EICR
//     rigid-body projector is needed: centroid-centering removes the 3 rigid
//     translations and the Rᵀ pull-back removes the 3 rigid rotations.
//
//   * Spin map Γ = ∂θ/∂u (3 × 3·numNodes), the SPATIAL rotation sensitivity
//     (δR = spin(Γ δu) R), used for the geometric stiffness. Compute the body
//     spin first, then push to spatial:
//         ω_body = (tr(S) I − S)⁻¹ · 2 · axial( skew( Rᵀ δH ) ),  δH = e_k ⊗ X_b⁰,
//         Γ_{:,col} = R · ω_body.
//     (Verified against the U=I limit AND a Γ-vs-finite-difference gate — the
//     R· push to the spatial frame is essential; omitting it puts the geometric
//     terms in the wrong frame.)
//
//   * Internal force (EXACT gradient of the corotated energy):
//         f_global,b = R f_d,b − (1/n) R Σ_a f_d,a − Γ_{:,b}ᵀ m ,
//         m = Σ_a (x_a−x_c) × (R f_d,a).
//     The −(1/n)RΣf_d centroid back-reaction vanishes for the self-equilibrated
//     internal force (Σ Bᵀσ = 0). Only the INTERNAL force is globalized this way;
//     a fixed-direction external dead load (gravity/self-weight) is a GLOBAL-frame
//     quantity and must NOT be rotated by R — the element keeps it out of fCore and
//     adds it back after globalize (see LadrunoBrick "// Ladruno (COROT-1)").
//
//   * Tangent (v2.0): K = R̄ k_d R̄ᵀ + K_geo , R̄ = blockdiag(R), and the
//     geometric term assembled symmetrically as G1 + G1ᵀ with G1[3b+i,c] =
//     −[spin(R f_d,b) Γ]_{i,c} (G1ᵀ is the first part of the lever-arm term
//     −Γᵀ ∂m/∂u). The pieces v2.0 DEFERS (WP-269 measured each one against a
//     Dual<3n> oracle, tests/ladruno_corot_dual_check.cpp leg D):
//       (a) the polar-Hessian   ∂Γ/∂u · m  (curvature of the rotation map);
//       (b) the material-frame coupling  R k_d (∂Rᵀ/∂u) x⁰  (the k_d-bearing
//           part of ∂f_d/∂u through u_d = Rᵀx⁰ − X⁰), and its transpose
//           partner −Γᵀ(x⁰ × R k_d R̄ᵀ ·) through m;
//       (c) the ROTATIONAL LEVER Γᵀ W Γ, W = Σ_a spin(x_a⁰) spin(R f_d,a): the
//           rest of −Γᵀ ∂m/∂u. The pre-WP-269 note here said "the G2 lever-arm
//           term equals G1ᵀ at equilibrium"; it does not — W is the element's
//           total-stress virial, so (c) scales with the STRESS, not the strain
//           (an undrained u-p element under p ≈ q carries it at ~1e-4 strain;
//           quirk WP-269-corot-v2-drops-rotational-lever, issue #1186).
//     WP-269 ships all of them, OPT-IN (-corotTangent consistent →
//     METHOD_COROT_CONSISTENT): globalizeStiff then returns d f_global/d x by
//     Dual<3n> through the templated frame/force algebra of LadrunoCorotKernel.h.
//     The default stays v2.0. (a) and (b) are O(strain·force)/O(∂Γ·force); (c) is
//     O(stress) on the rotational modes. Because the RESIDUAL is the exact
//     gradient, Newton converges to the correct equilibrium when it converges —
//     only the rate is affected, and (c) can make the error map expand.
//     SCOPE OF "EXACT" (consistent): the element STATIC tangent (K_uu, and
//     LadrunoUP's u-p block −G(Q) with its p-row partner G(Q)ᵀ). In a transient
//     LadrunoUP run the effective Newton matrix is exact only when nothing else
//     is inexact:
//       - Newmark γ ≠ β scales the p-row rate block by γ/(βΔt) against the
//         incremental residual's 1/Δt (#1180): the flag removes the #1186
//         expanding mode but Newton stays linear at 1 − β/γ (measured 26–27
//         iterations per step either way on a bending u-p column);
//       - Rayleigh βK: the damping force R̄CR̄ᵀ·v has no frame derivative in any
//         tangent (pre-WP-269), so Newton is linear with Rayleigh on (8 vs 9);
//       - -fluidBody: the seepage drive Rᵀ·b has no ∂R term (no effect seen).
//
// STATELESS. R is a pure function of the current nodal positions (continuum
// nodes carry no rotational DOFs, so there is no committed triad to advance —
// unlike CorotCrdTransf3d). commitState/revert*/serialization therefore need no
// corot-specific state; the base no-ops suffice and the element rebuilds the
// method from its id alone.
//
// KINEMATIC HARDENING UNDER ROTATION (why corot does NOT share the §14.11 LogStrain
// limit). The material is fed the deformational displacement u_d = Rᵀ x_rel − X_rel,
// expressed in the REFERENCE frame, and the strain B·u_d uses reference-config shape
// gradients — so the small-strain material, AND its backstress α, live in a fixed
// reference frame across all commits (the element's R changes, the material's frame
// does not). Unlike the LogStrain path (bᵉ_tr = f_Δ bᵉ_n f_Δᵀ co-rotates s into the
// current frame while α stays fixed ⇒ mismatch), corot never co-rotates the material
// stress, so kinematic hardening stays frame-consistent. Validated by
// tests/test_ladrunoBrick_corot.py::test_corot_kinematic_hardening_objectivity.

#ifndef SolidTransformationCorot_h
#define SolidTransformationCorot_h

#include <SolidTransformation.h>

class SolidTransformationCorot : public SolidTransformation
{
 public:
  // consistentTangent (WP-269, opt-in): globalizeStiff returns the FULL
  // consistent corot tangent (Dual<3n>), not the v2.0 dominant-term one.
  explicit SolidTransformationCorot(bool consistentTangent = false);
  virtual ~SolidTransformationCorot();

  int getMethodID() const
  { return consistent_ ? METHOD_COROT_CONSISTENT : METHOD_COROT; }   // Ladruno (WP-269)
  const char *getName() const
  { return consistent_ ? "corot-consistent" : "corot"; }
  bool consistentTangent() const { return consistent_; }
  // Ladruno (WP-274): the runtime switch (`setParameter ... corotTangent`). Only
  // globalizeStiff reads it; the frame and the force do not depend on it.
  void setConsistentTangent(bool on) { consistent_ = on; }
  SolidTransformation *getCopy() const;

  StrainMeasure getStrainMeasure() const { return StrainMeasure::SmallStrain; }

  int update(int numNodes, const Matrix &refCrds, const Matrix &curCrds);

  int localizeDisp(const Vector &uGlobal, Vector &uCore) const;

  int globalizeForce(const Vector &fCore, Vector &fGlobal) const;
  int globalizeStiff(const Matrix &kCore, const Vector &fCore,
                     Matrix &kGlobal) const;

  bool frameTimeVarying() const { return true; }
  void getCurrentFrame(Matrix &R) const;

 private:
  // -- maximum nodes supported. Consumers: LadrunoBrick (8-node hex) and
  //    BezierTet10 (10-node quadratic tet). Guarded in update(). All corot
  //    logic runs on the runtime numNodes/ndof; MAX_NODES only sizes the
  //    fixed scratch arrays (Xrel/xrel, Gamma, the Rf buffer in
  //    globalizeForce), so raising it is allocation-only — no logic change
  //    and the existing 8-node consumer is unaffected.  // Ladruno (Tet10 corot)
  enum { MAX_NODES = 10, NDF = 3, MAX_DOF = MAX_NODES * NDF };

  int numNodes;                 // set by update(); 0 until first update()
  double Rmat[9];               // current rotation R (row-major 3x3)
  double xrel[MAX_NODES][3];    // current centred coords x_a − x_c
  double Xrel[MAX_NODES][3];    // reference centred coords X_a − X_c
  double Gamma[3][MAX_DOF];     // spin map ∂θ/∂u (3 × 3·numNodes)
  bool   consistent_;           // WP-269: ship the dual-derived consistent tangent
  bool   frameValid_;           // WP-269: last update() built a valid frame
};

#endif
