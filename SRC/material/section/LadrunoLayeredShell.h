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

// A layered shell section of our own, strict, with its concrete in one block (#1765, prototype).
//
//   section LadrunoLayeredShell $tag $nLayers $mat1 $h1 ... $matn $hn
//   section LadrunoLayeredShell $tag $nLayers $mat $h
//
// The line of LayeredShell with another name. Three differences: one or two layers are allowed, extra words at the end are
// refused, and the concrete layers share one clock, so their time step (dTime) is one. It takes only layers whose law is written for zero stress across the layer, so it
// has no search for the strain across:
//
//   concrete   nDMaterial PlateFromPlaneStress over ASDConcrete3D -implex -nativePlaneStress
//   bars       nDMaterial PlateRebar over any uniaxial material
//   elastic    nDMaterial PlateFromPlaneStress over ElasticIsotropic
//
// Any other layer is refused when the section is made, by a message that says what to use. LayeredShell takes all of them.
//
// How it is built
//   - The state of all concrete points is one block of numbers, owned by the section. The kernel (LadrunoASDConcretePSKernel.h)
//     runs over it in a loop. Under IMPL-EX the stress of a point is affine inside a step, so the concrete is summed once per
//     step (Fold). The sum belongs to one extrapolation factor: to the ratio of the time steps, or with -implexClock step to
//     "the step stands" or not. Another factor makes another sum. With -implexControl every trial also runs the implicit law.
//   - Bars are called directly. Their adapters (PlateRebar) stay the owners.
//   - What does not change is shared by the copies of a section (Plan, Initial), and by all points of a law (the Model).
//   - Outputs, records and parameters of a concrete layer go through the real material: window() fills one from the block.
//
// Rules for stored answers (A to E of the design record)
//   A  An answer is kept until a door of this section is used. drop() forgets it, and every door calls it. A parameter that
//      reached a layer calls updateParameter here too. Answers of bars are kept only if all of them promise that nothing else
//      moves them (Material::ladrunoResponseStored).
//   B  The initial tangent is made from the virgin layers, and made again only when a parameter reaches one of them.
//   C  After a revert or a restore the section shows the committed strain and answers at once: before it does, it gives the
//      layers that strain, with no time in the step.
//   D  A strain that is not finite reaches no layer: LADRUNO_MATERIAL_REFUSED, forces and tangent that are not numbers until
//      there is a finite strain or a revert, and a commit that is refused. Any other code is the one of the layer that gave it.
//   E  No scratch is shared between objects or threads.

#ifndef LadrunoLayeredShell_h
#define LadrunoLayeredShell_h

#include <memory>
#include <string>
#include <vector>

#include <LadrunoASDConcretePS.h>
#include <LadrunoLayerKernel.h>
#include <Matrix.h>
#include <SectionForceDeformation.h>
#include <Vector.h>

class NDMaterial;
class UniaxialMaterial;

class LadrunoLayeredShell : public SectionForceDeformation
{
 public:
  LadrunoLayeredShell();
  // Empty if the section can take this layer; else what is wrong and what to use.
  static std::string refusal(NDMaterial& layer);
  // The same for a layer of a new section. Its concrete must be virgin and have the clock of the first one, which is kept in `first`.
  static std::string refusalOfNew(NDMaterial& layer, NDMaterial*& first);
  // Copies the layers, which must all pass refusal().
  LadrunoLayeredShell(int tag, const std::vector<double>& thickness, const std::vector<NDMaterial*>& layers);
  ~LadrunoLayeredShell();

  const char* getClassType(void) const { return "LadrunoLayeredShell"; }
  SectionForceDeformation* getCopy(void);
  int getOrder(void) const { return 8; }
  const ID& getType(void);
  double getRho(void) { return rhoArea; }

  bool ladrunoThreadSafeUpdate(void) const { return threadUpdate; }
  bool ladrunoThreadSafeForm(void) const { return threadForm; }
  bool ladrunoResponseStored(void) const { return stored; }

  int setTrialSectionDeformation(const Vector& strain);
  const Vector& getSectionDeformation(void) { return strain; }
  const Vector& getStressResultant(void);
  const Matrix& getSectionTangent(void);
  const Matrix& getInitialTangent(void);

  int commitState(void);
  int revertToLastCommit(void);
  int revertToStart(void);

  Response* setResponse(const char** argv, int argc, OPS_Stream& s);
  int getResponse(int responseID, Information& info);
  int setParameter(const char** argv, int argc, Parameter& param);
  int updateParameter(int parameterID, Information& info);

  void Print(OPS_Stream& s, int flag);
  int sendSelf(int commitTag, Channel& theChannel);
  int recvSelf(int commitTag, Channel& theChannel, FEM_ObjectBroker& theBroker);

  NDMaterial* window(int layer);   // the material of a layer, with its state of now: to read, not to strain

 private:
  typedef LadrunoASDConcretePS::Model Model;
  struct Plan;
  struct Initial {
    double k[64];
    Matrix m;
    Initial() : m(k, 8, 8) {}
    Initial(const Initial&) = delete;
    Initial& operator=(const Initial&) = delete;
  };
  // One concrete point. Behind it in the block: the crack-plane strains, tension and then compression.
  struct Point {
    LadrunoASDConcretePSKernel::State st;    // committed
    LadrunoASDConcretePSKernel::Secant K;    // the law of the last trial; after a commit with the damages of the commit
    double sig[3];                           // the stress of the last commit
    double error;                            // IMPL-EX
  };
  struct Clock {                             // one for all points: they are strained together
    double dtime = 0.0, dtimeCommit = 0.0, dtime0 = 0.0;
    double lch = 1.0;
    bool user = false, committed = false, regularized = false;
  };

  LadrunoLayeredShell(const LadrunoLayeredShell& other);
  LadrunoLayeredShell& operator=(const LadrunoLayeredShell&) = delete;

  Point& point(int i);
  double* planes(int i);
  void clear(void);
  void adopt(const std::vector<double>& thickness);   // from `layer`: the plan, the block, the bars
  void take(int i, const LadrunoASDConcretePS& law);
  void readLayers(void);                              // what a parameter of a layer can change
  void startPoint(int i);
  void sumPointModuli(void);
  void makeInitial(void);
  void drop(void) { okR = okK = false; }
  void regularize(void);
  int trial(bool stands);
  void settle(void) { if (pending) this->giveCommitted(); }
  void giveCommitted(void);
  void fold(double ratio, bool held);
  bool layerParameter(int k, const char** argv, int argc, Parameter& param, int& number);

  // read and written in every trial
  double E[8], R[8];
  bool okR = false, okK = false;
  bool stored = true;            // every bar answers from stored values
  bool lost = false;             // rule D: the last strain was not finite
  bool foldValid = false, foldHeld = false;
  bool pending = false;          // rule C
  bool atCommit = true;          // the concrete answers are those of a commit
  double foldRatio = 0.0;
  LadrunoLayers::Resultants<double> con;      // concrete and elastic layers, at the strain E
  LadrunoLayers::Fold sum;
  std::shared_ptr<const Plan> plan;
  std::vector<UniaxialMaterial*> bar;
  Clock clock;
  double K[64];
  // once per step
  double Ec[8];                  // committed strain
  std::vector<double> block;
  std::vector<std::shared_ptr<const Model> > model;   // by concrete point
  // seldom
  std::shared_ptr<const Initial> initial;
  bool threadUpdate = false, threadForm = false;
  double rhoArea = 0.0;
  LadrunoLayers::Moduli elastic;
  std::vector<double> rho;                            // by concrete point
  std::vector<NDMaterial*> layer;                     // by layer: the owners of bars and elastic laws; of concrete, a window
                                                      // once somebody asked for it
  Vector strain, force;                               // views of E, R, K
  Matrix tangent;
};

#endif
