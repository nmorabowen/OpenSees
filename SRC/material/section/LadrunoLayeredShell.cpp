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

// See LadrunoLayeredShell.h.

#include <LadrunoLayeredShell.h>

#include <cmath>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <type_traits>

#include <Channel.h>
#include <Element.h>
#include <FEM_ObjectBroker.h>
#include <ID.h>
#include <Information.h>
#include <LadrunoMaterialStatus.h>
#include <LadrunoPlateLayer.h>
#include <LadrunoThreads.h>
#include <MaterialResponse.h>
#include <OPS_Globals.h>
#include <Parameter.h>
#include <PlateFromPlaneStressMaterial.h>
#include <UniaxialMaterial.h>
#include <classTags.h>
#include <elementAPI.h>

namespace PS = LadrunoASDConcretePSKernel;
namespace LL = LadrunoLayers;
typedef LadrunoASDConcretePS Law;
typedef LadrunoPlateLayer::Inside Inside;

static const double NO_STEP_BEFORE = std::numeric_limits<double>::infinity();   // the ratio when the last step took no time

// What the copies of a section share. Lists by kind, so that a loop has one kind of work.
struct LadrunoLayeredShell::Plan {
  enum Kind { CONCRETE, BAR, ELASTIC };
  struct Place { int layer; double z, w; };
  struct Bar : Place { double m[3]; int axis; };   // axis: 0 or 1 if the bar lies along it, else -1
  std::vector<double> t, z, w, shear;              // by layer
  std::vector<int> kind, index, tag;               // by layer; index counts within the kind
  std::vector<Place> concrete, elastic;
  std::vector<Bar> bars;
  std::vector<std::size_t> at;                     // by concrete point: where it starts in the block
  std::size_t size = 0;
  double h = 0.0, shearArea = 0.0;
  bool byRatio = false, byClock = false, control = false;   // what the laws of the concrete ask of a step
};

static Inside inside(NDMaterial* m)
{
  LadrunoPlateLayer* a = dynamic_cast<LadrunoPlateLayer*>(m);
  return a ? a->ladrunoInside() : Inside();
}

static bool isElastic(const Inside& in) { return in.plane && in.plane->getClassTag() == ND_TAG_ElasticIsotropicPlaneStress2d; }

// Rule D: what the section returns. A refusal goes before every other code of a layer, and the first of those before the later ones.
static void note(int& code, int c)
{
  if (c == LADRUNO_MATERIAL_REFUSED || code == 0) code = c;
}

static const char ONE_CLOCK[] = "the concrete layers of this section have one clock";

std::string LadrunoLayeredShell::refusal(NDMaterial& layer)
{
  const auto named = [](NDMaterial& m) { return strcmp(m.getClassType(), "UnknownMovableObject") != 0; };
  const std::string other = " Any other material: section LayeredShell.";
  const Inside in = inside(&layer);
  if (in.bar || isElastic(in) || dynamic_cast<Law*>(in.plane)) return "";
  if (in.plane)
    return "its plane stress comes from "
         + (named(*in.plane) ? std::string(in.plane->getClassType()) : "the plane-stress view of material " + std::to_string(in.plane->getTag()))
         + ", which is not one of the laws that this section knows. Concrete: give nDMaterial ASDConcrete3D the options "
           "-implex -nativePlaneStress. Elastic: nDMaterial ElasticIsotropic under PlateFromPlaneStress." + other;
  return std::string(named(layer) ? layer.getClassType() : "this")
       + " is not a layer made for zero stress across it. Concrete: nDMaterial PlateFromPlaneStress over ASDConcrete3D "
         "-implex -nativePlaneStress. Bars: nDMaterial PlateRebar. Elastic: PlateFromPlaneStress over ElasticIsotropic." + other;
}

std::string LadrunoLayeredShell::refusalOfNew(NDMaterial& layer, NDMaterial*& first)
{
  const std::string why = refusal(layer);
  const Law* law = why.empty() ? dynamic_cast<Law*>(inside(&layer).plane) : 0;
  if (law == 0) return why;
  if (law->commitDone || law->regularized)   // its stress would belong to a strain that the section does not know
    return "it has been strained already (NDTest). Define the material again, or make the section before the test.";
  if (first == 0) first = &layer;
  const Law& a = static_cast<const Law&>(*inside(first).plane);
  if (a.dtimeUser != law->dtimeUser || a.dtime != law->dtime || a.dtimeCommit != law->dtimeCommit || a.dtime0 != law->dtime0)
    return std::string("its time step is not that of the concrete before it, but ") + ONE_CLOCK + ". Give dTime to all of them.";
  return "";
}

// ---------------------------------------------------------------------------------------------
// The command
// ---------------------------------------------------------------------------------------------
void* OPS_LadrunoLayeredShell()
{
  const auto wrong = [](const char* what) -> void* {
    opserr << "WARNING section LadrunoLayeredShell: " << what
           << "\n  want: section LadrunoLayeredShell tag nLayers mat1 h1 ... matn hn, or tag nLayers mat h\n";
    return 0;
  };
  int id[2], one = 1, two = 2;
  if (OPS_GetNumRemainingInputArgs() < 4) return wrong("arguments are missing");
  if (OPS_GetIntInput(&two, id) < 0) return wrong("the tag and the number of layers are integers");
  const int n = id[1], given = OPS_GetNumRemainingInputArgs();
  if (n < 1) return wrong("it needs one layer or more");
  const bool same = given == 2;
  if (!same && given != 2 * n) return wrong("one material and one thickness for each layer");

  std::vector<NDMaterial*> mat(n);
  std::vector<double> t(n);
  NDMaterial* concrete = 0;
  double total = 0.0;
  for (int k = 0; k < n; ++k) {
    if (k > 0 && same) { mat[k] = mat[0]; t[k] = t[0]; continue; }
    int tag;
    double h;
    if (OPS_GetIntInput(&one, &tag) < 0 || OPS_GetDoubleInput(&one, &h) < 0) return wrong("a layer is a material tag and a thickness");
    t[k] = same ? h / n : h;
    mat[k] = OPS_getNDMaterial(tag);
    std::string why;
    if (mat[k] == 0) why = "there is no nDMaterial with this tag.";
    else if (!(t[k] >= 0.0) || !std::isfinite(t[k])) why = "its thickness is not a number from zero up.";
    else why = LadrunoLayeredShell::refusalOfNew(*mat[k], concrete);
    total += t[k];
    if (!why.empty()) {
      opserr << "WARNING section LadrunoLayeredShell " << id[0] << ": layer " << k + 1 << ", material " << tag << ": " << why.c_str() << "\n";
      return 0;
    }
  }
  if (!(total > 0.0)) return wrong("all its layers have no thickness");
  return new LadrunoLayeredShell(id[0], t, mat);
}

// ---------------------------------------------------------------------------------------------
// Life cycle
// ---------------------------------------------------------------------------------------------
LadrunoLayeredShell::LadrunoLayeredShell()
  : SectionForceDeformation(0, SEC_TAG_LadrunoLayeredShell), strain(E, 8), force(R, 8), tangent(K, 8, 8)
{
  std::fill(E, E + 8, 0.0);
  std::fill(Ec, Ec + 8, 0.0);
  this->adopt(std::vector<double>());
  this->makeInitial();
}

LadrunoLayeredShell::LadrunoLayeredShell(int tag, const std::vector<double>& thickness, const std::vector<NDMaterial*>& layers)
  : SectionForceDeformation(tag, SEC_TAG_LadrunoLayeredShell), strain(E, 8), force(R, 8), tangent(K, 8, 8)
{
  std::fill(E, E + 8, 0.0);
  std::fill(Ec, Ec + 8, 0.0);
  for (NDMaterial* m : layers) layer.push_back(m->getCopy("PlateFiber"));
  this->adopt(thickness);
  this->makeInitial();
  for (const Plan::Place& p : plan->concrete) {   // the block has them now
    delete layer[p.layer];
    layer[p.layer] = 0;
  }
}

LadrunoLayeredShell::LadrunoLayeredShell(const LadrunoLayeredShell& o)
  : SectionForceDeformation(o.getTag(), SEC_TAG_LadrunoLayeredShell),
    stored(o.stored), lost(o.lost), foldValid(o.foldValid), foldHeld(o.foldHeld), pending(o.pending), atCommit(o.atCommit), foldRatio(o.foldRatio),
    con(o.con), sum(o.sum), plan(o.plan), clock(o.clock), block(o.block), model(o.model), initial(o.initial),
    threadUpdate(o.threadUpdate), threadForm(o.threadForm), rhoArea(o.rhoArea), elastic(o.elastic), rho(o.rho),
    layer(o.layer.size(), 0), strain(E, 8), force(R, 8), tangent(K, 8, 8)
{
  std::copy(o.E, o.E + 8, E);
  std::copy(o.Ec, o.Ec + 8, Ec);
  for (std::size_t k = 0; k < layer.size(); ++k)
    if (plan->kind[k] != Plan::CONCRETE) layer[k] = o.layer[k]->getCopy();
  for (const Plan::Bar& b : plan->bars) bar.push_back(inside(layer[b.layer]).bar);
}

LadrunoLayeredShell::~LadrunoLayeredShell() { this->clear(); }

void LadrunoLayeredShell::clear(void)
{
  for (NDMaterial* m : layer) delete m;
  layer.clear();
  bar.clear();
}

SectionForceDeformation* LadrunoLayeredShell::getCopy(void) { return new LadrunoLayeredShell(*this); }

LadrunoLayeredShell::Point& LadrunoLayeredShell::point(int i) { return *reinterpret_cast<Point*>(&block[plan->at[i]]); }

double* LadrunoLayeredShell::planes(int i) { return &block[plan->at[i]] + sizeof(Point) / sizeof(double); }

void LadrunoLayeredShell::adopt(const std::vector<double>& thickness)
{
  static_assert(std::is_trivially_copyable<Point>::value && sizeof(Point) % sizeof(double) == 0 && alignof(Point) <= alignof(double),
                "a point is plain numbers: the block is a list of them");
  std::shared_ptr<Plan> p = std::make_shared<Plan>();
  const int n = static_cast<int>(thickness.size());
  p->t = thickness;
  for (double t : thickness) p->h += t;
  double loc = 0.0;
  model.clear();
  rho.clear();
  bar.clear();
  for (int k = 0; k < n; ++k) {
    // the expressions of LayeredShell
    loc += thickness[k];
    const double sg = loc * (1.0 / p->h) - 1.0, wg = 2.0 * thickness[k] / p->h;
    loc += thickness[k];
    Plan::Bar b;
    b.layer = k;
    b.z = (0.5 * p->h) * sg;
    b.w = (0.5 * p->h) * wg;
    const Inside in = inside(layer[k]);
    p->z.push_back(b.z);
    p->w.push_back(b.w);
    p->tag.push_back(layer[k]->getTag());
    p->shear.push_back(in.shear);
    p->shearArea += in.shear * b.w;
    if (in.bar) {
      std::copy(in.m, in.m + 3, b.m);
      b.axis = b.m[0] == 1.0 ? 0 : b.m[1] == 1.0 ? 1 : -1;
      p->kind.push_back(Plan::BAR);
      p->index.push_back(static_cast<int>(p->bars.size()));
      p->bars.push_back(b);
      bar.push_back(in.bar);
    }
    else if (isElastic(in)) {
      p->kind.push_back(Plan::ELASTIC);
      p->index.push_back(static_cast<int>(p->elastic.size()));
      p->elastic.push_back(b);
    }
    else {
      const Law& law = static_cast<const Law&>(*in.plane);
      const Law::Options& o = *law.model->opt;
      p->kind.push_back(Plan::CONCRETE);
      p->index.push_back(static_cast<int>(p->concrete.size()));
      p->concrete.push_back(b);
      p->at.push_back(p->size);
      p->size += sizeof(Point) / sizeof(double) + law.model->nT + law.model->nC;
      (o.clockStep ? p->byClock : p->byRatio) = true;
      p->control = p->control || o.control;
      model.push_back(law.model);
      rho.push_back(law.rho);
    }
  }
  plan = p;
  block.assign(p->size, 0.0);
  for (std::size_t i = 0; i < p->concrete.size(); ++i)
    this->take(static_cast<int>(i), static_cast<const Law&>(*inside(layer[p->concrete[i].layer]).plane));
  this->readLayers();
  this->sumPointModuli();
  con.zero();
  drop();
  foldValid = lost = false;
  atCommit = true;
}

void LadrunoLayeredShell::take(int i, const Law& law)
{
  Point& p = point(i);
  p.st = law.st;
  p.K = law.K;
  p.K.dt = law.dtBar;
  p.K.dc = law.dcBar;
  std::copy(law.sig, law.sig + 3, p.sig);
  p.error = law.implexError;
  const double* from = law.planes(true);
  std::copy(from, from + law.model->nT + law.model->nC, planes(i));
  clock.dtime = law.dtime;
  clock.dtimeCommit = law.dtimeCommit;
  clock.dtime0 = law.dtime0;
  clock.lch = law.lch;
  clock.user = law.dtimeUser;
  clock.committed = law.commitDone;
  clock.regularized = law.regularized;
}

// Everything that is kept here but belongs to a layer that takes its own parameters.
void LadrunoLayeredShell::readLayers(void)
{
  elastic.zero();
  rhoArea = 0.0;
  for (const Plan::Place& p : plan->elastic) {
    const Matrix& C = inside(layer[p.layer]).plane->getInitialTangent();
    double c[9];
    for (int i = 0; i < 9; ++i) c[i] = C(i / 3, i % 3);
    elastic.add(c, p.w, p.z);
    rhoArea += layer[p.layer]->getRho() * p.w;
  }
  for (std::size_t i = 0; i < plan->concrete.size(); ++i) rhoArea += rho[i] * plan->concrete[i].w;
  stored = threadUpdate = threadForm = true;
  for (std::size_t i = 0; i < bar.size(); ++i) {
    rhoArea += bar[i]->getRho() * plan->bars[i].w;
    stored = stored && bar[i]->ladrunoResponseStored();
    threadUpdate = threadUpdate && bar[i]->ladrunoThreadSafeUpdate();
    threadForm = threadForm && bar[i]->ladrunoThreadSafeForm();
  }
  threadForm = threadForm && threadUpdate;
}

void LadrunoLayeredShell::startPoint(int i)
{
  const PS::Params& P = model[i]->P;
  Point& p = point(i);
  std::fill(&block[plan->at[i]], planes(i) + model[i]->nT + model[i]->nC, 0.0);
  p.st = PS::State();
  const double C[9] = { P.c11, P.c12, 0.0, P.c12, P.c11, 0.0, 0.0, 0.0, P.c33 };
  std::copy(C, C + 9, p.K.C);
}

// The tangent before the first fold: that of the points as they are.
void LadrunoLayeredShell::sumPointModuli(void)
{
  sum.K = elastic;
  for (std::size_t i = 0; i < plan->concrete.size(); ++i)
    sum.K.add(point(static_cast<int>(i)).K.C, plan->concrete[i].w, plan->concrete[i].z);
}

// Rule B. The laws of bars answer getInitialTangent() from their parameters, strained or not, so a bar is asked itself whenever this
// is made. Only gaps and dampers (GNG, Ratchet, CoulombDamper) answer with a state.
void LadrunoLayeredShell::makeInitial(void)
{
  LL::Moduli m = elastic;
  for (std::size_t i = 0; i < model.size(); ++i) {
    const PS::Params& P = model[i]->P;
    const double C[9] = { P.c11, P.c12, 0.0, P.c12, P.c11, 0.0, 0.0, 0.0, P.c33 };
    m.add(C, plan->concrete[i].w, plan->concrete[i].z);
  }
  for (std::size_t i = 0; i < bar.size(); ++i) {
    const Plan::Bar& b = plan->bars[i];
    m.addBar(bar[i]->getInitialTangent(), b.w, b.z, b.axis, b.m);
  }
  std::shared_ptr<Initial> k = std::make_shared<Initial>();
  m.expand(plan->shearArea, k->k);
  initial = k;
}

const ID& LadrunoLayeredShell::getType(void)
{
  static thread_local ID code(8);
  const int c[8] = { SECTION_RESPONSE_FXX, SECTION_RESPONSE_FYY, SECTION_RESPONSE_FXY, SECTION_RESPONSE_MXX,
                     SECTION_RESPONSE_MYY, SECTION_RESPONSE_MXY, SECTION_RESPONSE_VXZ, SECTION_RESPONSE_VYZ };
  for (int i = 0; i < 8; ++i) code(i) = c[i];
  return code;
}

// ---------------------------------------------------------------------------------------------
// State
// ---------------------------------------------------------------------------------------------
// As LadrunoASDConcretePS::regularize: in the first trial, when the element that holds the section is known.
void LadrunoLayeredShell::regularize(void)
{
  if (ops_TheActiveElement) clock.lch = ops_TheActiveElement->getCharacteristicLength();
  clock.regularized = true;
  for (std::shared_ptr<const Model>& m : model)
    if (m->opt->autoReg) m = Model::get(m->opt, m->E, m->v, clock.lch);
  foldValid = false;
}

void LadrunoLayeredShell::fold(double ratio, bool held)
{
  sum.R0.zero();
  sum.K = elastic;
  for (std::size_t i = 0; i < model.size(); ++i) {
    const Law::Options& o = *model[i]->opt;
    const double alpha = o.d[Law::Options::ALPHA];
    const double f = o.clockStep ? (held ? 0.0 : alpha) : ratio == NO_STEP_BEFORE ? 1.0 : ratio * alpha;
    Point& p = point(static_cast<int>(i));
    PS::explicitSecant(model[i]->P, p.st, f, p.K);
    sum.R0.add(p.K.s0, plan->concrete[i].w, plan->concrete[i].z);
    sum.K.add(p.K.C, plan->concrete[i].w, plan->concrete[i].z);
  }
  std::copy(Ec, Ec + 6, sum.En);
  if (!plan->elastic.empty()) elastic.apply(Ec, sum.R0);
  foldRatio = ratio;
  foldHeld = held;
  foldValid = true;
}

// Gives the strain E to all layers. stands: no time passes, and the step is not asked for its error.
int LadrunoLayeredShell::trial(bool stands)
{
  const double ratio = !plan->byRatio ? 0.0 : stands ? 0.0 : clock.dtimeCommit > 0.0 ? clock.dtime / clock.dtimeCommit : NO_STEP_BEFORE;
  const bool held = plan->byClock && (stands || ladrunoAtCommittedState());
  if (!foldValid || ratio != foldRatio || held != foldHeld) this->fold(ratio, held);
  sum.eval(E, con);
  atCommit = false;

  int code = 0;
  if (plan->control && !stands)
    for (std::size_t i = 0; i < model.size(); ++i) {
      const Law::Options& o = *model[i]->opt;
      if (!o.control) continue;
      Point& p = point(static_cast<int>(i));
      double e[3];
      LL::strainAt(E, plan->concrete[i].z, e);
      const double* planesT = planes(static_cast<int>(i));
      PS::Implicit im;
      PS::implicitLaw(model[i]->P, p.st, planesT, planesT + model[i]->nT, e, clock.dtime, im);
      p.error = std::max(std::fabs(p.K.dt - im.dtNext), std::fabs(p.K.dc - im.dcNext));
      if (p.error > o.d[Law::Options::TOL] && clock.dtime >= o.d[Law::Options::TLIM] * clock.dtime0) note(code, Law::ERROR_TOO_LARGE);
    }
  for (std::size_t i = 0; i < bar.size(); ++i) {
    const Plan::Bar& b = plan->bars[i];
    double e;
    if (b.axis >= 0) e = E[b.axis] - b.z * E[b.axis + 3];
    else {
      double s[3];
      LL::strainAt(E, b.z, s);
      e = b.m[0] * s[0] + b.m[1] * s[1] + b.m[2] * s[2];
    }
    note(code, bar[i]->setTrialStrain(e));
  }
  return code;
}

// Rule C. No time passes here. A bar with a clock reads that from ops_Dt or the step scope, as in the update of the domain after a
// revert. Both belong to the process, so they are left alone in a loop over threads: there an element gives its strain first.
void LadrunoLayeredShell::giveCommitted(void)
{
  pending = false;
  drop();
  if (bar.empty() || ladruno_inThreadedRegion()) {
    this->trial(true);
    return;
  }
  const LadrunoStepScope held(LADRUNO_STEP_HELD);
  const double dt = ops_Dt;
  ops_Dt = 0.0;
  this->trial(true);
  ops_Dt = dt;
}

int LadrunoLayeredShell::setTrialSectionDeformation(const Vector& v)
{
  for (int i = 0; i < 8; ++i)
    if (!std::isfinite(v(i))) {
      lost = true;
      return LADRUNO_MATERIAL_REFUSED;
    }
  drop();
  lost = pending = false;
  for (int i = 0; i < 8; ++i) E[i] = v(i);
  if (!clock.regularized) this->regularize();
  if (!clock.user) {
    clock.dtime = ops_Dt;
    if (!clock.committed) clock.dtime0 = clock.dtimeCommit = clock.dtime;
  }
  return this->trial(false);
}

// Rule D: there is no answer to a strain that is not finite. Some elements drop the code of the section, so the answer says it too.
static const double NO_ANSWER = std::numeric_limits<double>::quiet_NaN();

const Vector& LadrunoLayeredShell::getStressResultant(void)
{
  if (lost) {
    std::fill(R, R + 8, NO_ANSWER);
    drop();
    return force;
  }
  settle();
  if (okR && stored) return force;
  LL::Resultants<double> r = con;
  for (std::size_t i = 0; i < bar.size(); ++i) {
    const Plan::Bar& b = plan->bars[i];
    r.addBar(bar[i]->getStress(), b.w, b.z, b.axis, b.m);
  }
  for (int i = 0; i < 3; ++i) { R[i] = r.N[i]; R[i + 3] = r.M[i]; }
  R[6] = plan->shearArea * E[6];
  R[7] = plan->shearArea * E[7];
  okR = true;
  return force;
}

const Matrix& LadrunoLayeredShell::getSectionTangent(void)
{
  if (lost) {
    std::fill(K, K + 64, NO_ANSWER);
    drop();
    return tangent;
  }
  settle();
  if (okK && stored) return tangent;
  LL::Moduli m = sum.K;   // after a commit still that of the last trial, as the law has it
  for (std::size_t i = 0; i < bar.size(); ++i) {
    const Plan::Bar& b = plan->bars[i];
    m.addBar(bar[i]->getTangent(), b.w, b.z, b.axis, b.m);
  }
  m.expand(plan->shearArea, K);
  okK = true;
  return tangent;
}

const Matrix& LadrunoLayeredShell::getInitialTangent(void) { return initial->m; }

int LadrunoLayeredShell::commitState(void)
{
  if (lost) {   // no layer has this strain
    ladrunoNoteCommitRefusal();
    return LADRUNO_MATERIAL_REFUSED;
  }
  settle();
  drop();
  con.zero();
  for (std::size_t i = 0; i < model.size(); ++i) {
    const PS::Params& P = model[i]->P;
    const Plan::Place& at = plan->concrete[i];
    Point& p = point(static_cast<int>(i));
    double* planesT = planes(static_cast<int>(i));
    double* planesC = planesT + model[i]->nT;
    double e[3];
    LL::strainAt(E, at.z, e);
    PS::Implicit im;
    PS::implicitLaw(P, p.st, planesT, planesC, e, clock.dtime, im);
    p.error = std::max(std::fabs(p.K.dt - im.dtNext), std::fabs(p.K.dc - im.dcNext));
    ASDConcrete3DMaterial::ladrunoAddImplexError(p.error);
    PS::commit(P, p.st, planesT, planesC, e, im);
    std::copy(im.stress, im.stress + 3, p.sig);
    p.K.dt = im.dt;
    p.K.dc = im.dc;
    con.add(im.stress, at.w, at.z);
  }
  if (!plan->elastic.empty()) elastic.apply(E, con);
  int code = 0;
  for (UniaxialMaterial* b : bar) note(code, b->commitState());
  std::copy(E, E + 8, Ec);
  foldValid = false;
  atCommit = true;
  clock.dtimeCommit = clock.dtime;
  clock.committed = true;
  return code;
}

int LadrunoLayeredShell::revertToLastCommit(void)
{
  drop();
  lost = false;
  int code = 0;
  for (UniaxialMaterial* b : bar) note(code, b->revertToLastCommit());
  std::copy(Ec, Ec + 8, E);
  clock.dtime = clock.dtimeCommit;
  pending = clock.regularized;   // before the first strain there is nothing to go back to
  return code;
}

int LadrunoLayeredShell::revertToStart(void)
{
  drop();
  int code = 0;
  for (UniaxialMaterial* b : bar) note(code, b->revertToStart());
  std::fill(E, E + 8, 0.0);
  std::fill(Ec, Ec + 8, 0.0);
  for (std::size_t i = 0; i < model.size(); ++i) this->startPoint(static_cast<int>(i));
  this->sumPointModuli();
  con.zero();
  clock.dtime = clock.dtimeCommit = clock.dtime0 = 0.0;
  clock.user = clock.committed = false;
  foldValid = pending = lost = false;
  atCommit = true;
  return code;
}

// ---------------------------------------------------------------------------------------------
// Outputs: those of LayeredShell
// ---------------------------------------------------------------------------------------------
NDMaterial* LadrunoLayeredShell::window(int k)
{
  settle();
  if (plan->kind[k] == Plan::CONCRETE) {
    const int i = plan->index[k];
    const Law::Options& o = *model[i]->opt;
    if (layer[k] == 0) {
      Law law;
      law.setTag(o.tag);
      law.setModel(model[i]);
      law.allocatePlanes();
      layer[k] = new PlateFromPlaneStressMaterial(plan->tag[k], law, plan->shear[k]);
    }
    Law& law = static_cast<Law&>(*inside(layer[k]).plane);
    const Point& p = point(i);
    law.setModel(model[i]);
    law.st = p.st;
    law.K = p.K;
    law.dtBar = p.K.dt;
    law.dcBar = p.K.dc;
    LL::strainAt(E, plan->z[k], law.eps);
    if (atCommit) std::copy(p.sig, p.sig + 3, law.sig);
    else PS::trialStress(p.st, p.K, law.eps, law.sig);
    law.implexError = p.error;
    std::copy(planes(i), planes(i) + model[i]->nT + model[i]->nC, law.planes(true));
    law.rho = rho[i];
    law.dtime = clock.dtime;
    law.dtimeCommit = clock.dtimeCommit;
    law.dtime0 = clock.dtime0;
    law.lch = clock.lch;
    law.dtimeUser = clock.user;
    law.commitDone = clock.committed;
    law.regularized = clock.regularized;
  }
  const Inside in = inside(layer[k]);
  Vector& e = *in.strain;
  for (int i = 0; i < 3; ++i) e(i) = E[i] - plan->z[k] * E[i + 3];
  e(3) = E[7];
  e(4) = E[6];
  if (plan->kind[k] == Plan::ELASTIC) {
    static thread_local Vector plane(3);
    for (int i = 0; i < 3; ++i) plane(i) = e(i);
    in.plane->setTrialStrain(plane);
  }
  return layer[k];
}

namespace {

// The answer of a layer. The layer is brought up to date first: the loops of the section do not keep it so.
class LayerResponse : public Response
{
 public:
  LayerResponse(LadrunoLayeredShell* s, int layer, Response* r) : section(s), k(layer), of(r) {}
  ~LayerResponse() { delete of; }
  int getResponse(void) { section->window(k); return of->getResponse(); }
  int getResponseSensitivity(int gradNumber) { return of->getResponseSensitivity(gradNumber); }
  Information& getInformation(void) { return of->getInformation(); }
  void Print(OPS_Stream& s, int flag) { of->Print(s, flag); }
  void Print(ofstream& s, int flag) { of->Print(s, flag); }

 private:
  LadrunoLayeredShell* section;
  int k;
  Response* of;
};

} // namespace

Response* LadrunoLayeredShell::setResponse(const char** argv, int argc, OPS_Stream& output)
{
  if (argc < 1) return 0;
  const char* q = argv[0];
  if (strcmp(q, "fiber") == 0 || strcmp(q, "Fiber") == 0) {
    if (argc < 3) {
      opserr << "LadrunoLayeredShell::setResponse() - want: fiber number response\n";
      return 0;
    }
    const int k = atoi(argv[1]) - 1;
    if (k >= 0 && k < static_cast<int>(layer.size())) {
      output.tag("FiberOutput");
      output.attr("number", k + 1);
      output.attr("zLoc", plan->z[k]);
      output.attr("thickness", plan->w[k]);
      Response* r = this->window(k)->setResponse(&argv[2], argc - 2, output);
      output.endTag();
      if (r != 0) return new LayerResponse(this, k, r);
    }
  }
  else if (strcmp(q, "sectionFailed") == 0 || strcmp(q, "hasSectionFailed") == 0 || strcmp(q, "hasFailed") == 0)
    return new MaterialResponse(this, 777, 0);
  else if (strcmp(q, "answersStored") == 0)
    return new MaterialResponse(this, 308, 0);
  return SectionForceDeformation::setResponse(argv, argc, output);
}

int LadrunoLayeredShell::getResponse(int responseID, Information& info)
{
  if (responseID == 777) {   // failed if every layer has: only a bar can
    bool all = bar.size() == layer.size();
    for (const Plan::Bar& b : plan->bars) all = all && layer[b.layer]->hasFailed();
    return info.setInt(all ? 1 : 0);
  }
  if (responseID == 308) return info.setInt(stored ? 1 : 0);
  return SectionForceDeformation::getResponse(responseID, info);
}

// ---------------------------------------------------------------------------------------------
// Parameters. Bars and elastic laws take theirs themselves, and the section adds itself behind them (rule A). Of the concrete it
// takes them: number = 10000 (layer + 1) + the number of the law, or the number alone for all concrete layers; 9999: a layer
// changed by itself.
// ---------------------------------------------------------------------------------------------
namespace { enum { LAYER_CHANGED = 9999, BY_LAYER = 10000 }; }

bool LadrunoLayeredShell::layerParameter(int k, const char** argv, int argc, Parameter& param, int& number)
{
  if (plan->kind[k] != Plan::CONCRETE) {
    if (layer[k]->setParameter(argv, argc, param) != 0) return false;
    if (number == 0) number = LAYER_CHANGED;
    return true;
  }
  const int id = argc > 0 ? Law::parameterNumber(argv[0]) : -1;
  if (id < 0)   // the error of IMPL-EX, one for the process; any other name is refused without making a window
    return argc > 0 && strstr(argv[0], "mplexError") != 0 && this->window(k)->setParameter(argv, argc, param) == 0;
  const int i = plan->index[k];
  param.setValue(id == 1000 ? model[i]->E : id == 1001 ? model[i]->v : id == 1002 ? rho[i] : id == 2000 ? clock.dtime
                 : id == 2001 ? clock.dtimeCommit : clock.dtime0);
  number = id;
  return true;
}

int LadrunoLayeredShell::setParameter(const char** argv, int argc, Parameter& param)
{
  if (argc < 1) return -1;
  int number = 0;
  if (argc > 1 && (strcmp(argv[0], "fiber") == 0 || strcmp(argv[0], "Fiber") == 0)) {
    const int k = argc > 2 ? atoi(argv[1]) - 1 : -1;
    ++argv;
    --argc;
    if (k >= 0 && k < static_cast<int>(layer.size())) {
      ++argv;
      --argc;
      if (!this->layerParameter(k, argv, argc, param, number)) return -1;
      if (number >= 2000 && number < LAYER_CHANGED && model.size() > 1) {
        opserr << "WARNING section LadrunoLayeredShell " << this->getTag() << ": " << ONE_CLOCK << "; give the parameter " << argv[0]
               << " to all of them, without the number of a layer\n";
        return -1;
      }
      if (number > 0) param.addObject(number == LAYER_CHANGED ? number : BY_LAYER * (k + 1) + number, this);
      return 0;
    }
  }
  bool taken = false;
  for (int k = 0; k < static_cast<int>(layer.size()); ++k) taken = this->layerParameter(k, argv, argc, param, number) || taken;
  if (number > 0) param.addObject(number, this);
  return taken ? 0 : -1;
}

int LadrunoLayeredShell::updateParameter(int parameterID, Information& info)
{
  const int only = parameterID / BY_LAYER - 1, id = parameterID % BY_LAYER;
  const double x = info.theDouble;
  if ((id == 1000 || id == 1001) && !std::isfinite(x)) {
    opserr << "LadrunoLayeredShell " << this->getTag() << " Error: parameter " << (id == 1000 ? "E" : "v") << " = " << x << "\n";
    return -1;
  }
  drop();
  switch (id) {
  case 1000: case 1001: case 1002:
    for (std::size_t i = 0; i < model.size(); ++i) {
      if (only >= 0 && plan->concrete[i].layer != only) continue;
      std::shared_ptr<const Model>& m = model[i];
      if (id == 1002) rho[i] = x;
      else m = Model::get(m->opt, id == 1000 ? x : m->E, id == 1001 ? x : m->v, m->lch);
    }
    break;
  case 2000: clock.dtime = x; clock.user = true; break;
  case 2001: clock.dtimeCommit = x; clock.user = true; break;
  case 2002: clock.dtime0 = x; clock.user = true; break;
  case LAYER_CHANGED: break;
  default: return -1;
  }
  this->readLayers();
  foldValid = false;
  if (id == 1000 || id == 1001 || id == LAYER_CHANGED) this->makeInitial();
  if (!plan->elastic.empty()) {   // an elastic layer answers with its new moduli at once; the concrete with the next strain
    LL::Resultants<double> r;
    r.zero();
    this->sumPointModuli();
    for (std::size_t i = 0; i < model.size(); ++i) {
      const Point& p = point(static_cast<int>(i));
      double e[3], s[3];
      LL::strainAt(E, plan->concrete[i].z, e);
      if (atCommit) std::copy(p.sig, p.sig + 3, s);
      else PS::trialStress(p.st, p.K, e, s);
      r.add(s, plan->concrete[i].w, plan->concrete[i].z);
    }
    elastic.apply(E, r);
    con = r;
  }
  return 0;
}

// ---------------------------------------------------------------------------------------------
// Print and transfer
// ---------------------------------------------------------------------------------------------
void LadrunoLayeredShell::Print(OPS_Stream& s, int flag)
{
  const int n = static_cast<int>(layer.size());
  if (flag == OPS_PRINT_PRINTMODEL_JSON) {
    s << "\t\t\t{\"name\": \"" << this->getTag() << "\", \"type\": \"LadrunoLayeredShell\", \"totalThickness\": " << plan->h
      << ", \"fibers\": [\n";
    for (int k = 0; k < n; ++k)
      s << "\t\t\t\t{\"layer\": " << k + 1 << ", \"thickness\": " << plan->t[k] << ", \"material\": \"" << plan->tag[k]
        << (k + 1 < n ? "\"},\n" : "\"}\n");
    s << "\t\t\t]}";
    return;
  }
  if (flag != OPS_PRINT_PRINTMODEL_SECTION && flag != OPS_PRINT_PRINTMODEL_MATERIAL) return;
  static const char* const name[3] = { "concrete", "bar", "elastic" };
  s << "LadrunoLayeredShell Section tag: " << this->getTag() << "\nTotal thickness h = " << plan->h << endln;
  for (int k = 0; k < n; ++k)
    s << "Layer " << k + 1 << ", thickness h = " << plan->t[k] << ", " << name[plan->kind[k]] << ", material " << plan->tag[k] << endln;
}

// The layers send themselves, the concrete through its window. So every layer keeps one format, and the number of its record.
namespace { enum { VERSION = 1, NID = 4 }; }

int LadrunoLayeredShell::sendSelf(int commitTag, Channel& theChannel)
{
  const int n = static_cast<int>(layer.size()), db = this->getDbTag();
  static thread_local ID id(NID);
  id(0) = this->getTag();
  id(1) = VERSION;
  id(2) = n;
  id(3) = clock.regularized ? 1 : 0;
  Vector data(3 * n + 8 + 64);
  const Matrix& k0 = this->getInitialTangent();
  for (int i = 0; i < 8; ++i) data(3 * n + i) = Ec[i];
  for (int i = 0; i < 64; ++i) data(3 * n + 8 + i) = k0(i % 8, i / 8);
  for (int k = 0; k < n; ++k) {
    NDMaterial* m = this->window(k);
    if (m->getDbTag() == 0) m->setDbTag(theChannel.getDbTag());
    data(3 * k) = plan->t[k];
    data(3 * k + 1) = m->getClassTag();
    data(3 * k + 2) = m->getDbTag();
  }
  if (theChannel.sendID(db, commitTag, id) < 0 || theChannel.sendVector(db, commitTag, data) < 0) {
    opserr << "LadrunoLayeredShell::sendSelf() - failed to send the section\n";
    return -1;
  }
  for (int k = 0; k < n; ++k)
    if (layer[k]->sendSelf(commitTag, theChannel) < 0) {
      opserr << "LadrunoLayeredShell::sendSelf() - failed to send layer " << k + 1 << "\n";
      return -1;
    }
  return 0;
}

int LadrunoLayeredShell::recvSelf(int commitTag, Channel& theChannel, FEM_ObjectBroker& theBroker)
{
  const int db = this->getDbTag();
  static thread_local ID id(NID);
  if (theChannel.recvID(db, commitTag, id) < 0 || id(1) != VERSION || id(2) < 1) {
    opserr << "LadrunoLayeredShell::recvSelf() - this is not a record of this class and version\n";
    return -1;
  }
  const int n = id(2);
  Vector data(3 * n + 8 + 64);
  if (theChannel.recvVector(db, commitTag, data) < 0) {
    opserr << "LadrunoLayeredShell::recvSelf() - failed to receive the section\n";
    return -1;
  }
  this->setTag(id(0));
  if (static_cast<int>(layer.size()) != n) {
    this->clear();
    layer.assign(n, 0);
  }
  std::vector<double> t(n);
  for (int k = 0; k < n; ++k) {
    // a layer of the same class is kept: a parameter or an output may point to it
    const int classTag = static_cast<int>(data(3 * k + 1));
    t[k] = data(3 * k);
    if (layer[k] == 0 || layer[k]->getClassTag() != classTag) {
      delete layer[k];
      layer[k] = theBroker.getNewNDMaterial(classTag);
    }
    if (layer[k] != 0) layer[k]->setDbTag(static_cast<int>(data(3 * k + 2)));
    if (layer[k] == 0 || layer[k]->recvSelf(commitTag, theChannel, theBroker) < 0 || !refusal(*layer[k]).empty()) {
      opserr << "LadrunoLayeredShell::recvSelf() - failed to receive layer " << k + 1 << "\n";
      this->clear();
      this->adopt(std::vector<double>());
      return -1;
    }
  }
  this->adopt(t);
  for (int i = 0; i < 8; ++i) E[i] = Ec[i] = data(3 * n + i);
  std::shared_ptr<Initial> k0 = std::make_shared<Initial>();
  for (int i = 0; i < 64; ++i) k0->k[i] = data(3 * n + 8 + i);
  initial = k0;
  clock.regularized = id(3) != 0;
  pending = clock.regularized;
  return 0;
}
