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

// WP-260s: see LadrunoASDConcretePS.h.

#include <LadrunoASDConcretePS.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <initializer_list>
#include <iterator>
#include <map>
#include <mutex>
#include <tuple>
#include <utility>

#include <Channel.h>
#include <Element.h>
#include <FEM_ObjectBroker.h>
#include <ID.h>
#include <Information.h>
#include <LadrunoMaterialStatus.h>
#include <MaterialResponse.h>
#include <OPS_Globals.h>
#include <Parameter.h>
#include <classTags.h>
#include <elementAPI.h>

namespace PS = LadrunoASDConcretePSKernel;
typedef ASDConcrete3DMaterial ASD;

static const int EC_IMPLEX_ERROR_CONTROL = -10;   // the code of the 3D law

// ---------------------------------------------------------------------------------------------
// Shared data
// ---------------------------------------------------------------------------------------------
struct LadrunoASDConcretePS::Options {
  int tag = 0;
  // the numbers of the 3D material, in wire order
  enum { E0, V0, ETA, KC, TOL, TLIM, ALPHA, LCHREF, SMOOTH, CDF, SR0, SREPS0, FCFT, ND };
  double d[ND] = {};
  int nct = 0, ncc = 0;
  bool control = false, clockStep = false, autoReg = false;
  // Before regularization. They never go through the storage of the 3D law, which keeps one law per tag for the whole
  // process: after a restore that can be another concrete's.
  ASD::HardeningLaw ht, hc;
  ASD::CrackPlanes pt, pc;           // the planes of the 3D law, for the outputs

  bool same(const Options& o) const
  {
    const auto law = [](const ASD::HardeningLaw& a, const ASD::HardeningLaw& b) {
      if (a.points().size() != b.points().size() || a.strainTolerance() != b.strainTolerance()
          || a.stressTolerance() != b.stressTolerance()) return false;
      for (std::size_t i = 0; i < a.points().size(); ++i) {
        const auto& p = a.points()[i];
        const auto& q = b.points()[i];
        if (p.x != q.x || p.y != q.y || p.d != q.d || p.q != q.q) return false;
      }
      return true;
    };
    return tag == o.tag && std::equal(d, d + ND, o.d) && nct == o.nct && ncc == o.ncc && control == o.control
        && clockStep == o.clockStep && autoReg == o.autoReg && law(ht, o.ht) && law(hc, o.hc);
  }
};

struct LadrunoASDConcretePS::Model {
  std::shared_ptr<const Options> opt;
  double E = 0.0, v = 0.0, lch = 0.0;   // lch = 0: the laws as given
  ASD::HardeningLaw ht, hc;
  std::vector<PS::LawPoint> lawT, lawC;
  std::vector<double> normal[4];
  PS::Params P;
  int nT = 1, nC = 1;                   // crack-plane strains per law

  Model() = default;
  Model(const Model&) = delete;         // P points into the vectors
  Model& operator=(const Model&) = delete;

  // The one model for these options, elastic constants and characteristic length. Thread safe: the first trial of a
  // point, which finds its characteristic length, can run in a threaded element loop.
  static std::shared_ptr<const Model> get(const std::shared_ptr<const Options>& o, double E, double v, double lch);
  static std::shared_ptr<const Model> make(const std::shared_ptr<const Options>& o, double E, double v, double lch);
};

namespace {

// The shared data in use. The registry does not keep them alive: they go with their last point, so nothing outlives a
// wipe, and options are shared only if all their numbers are equal.
struct Registry {
  typedef LadrunoASDConcretePS::Options Options;
  typedef LadrunoASDConcretePS::Model Model;
  std::mutex mutex;
  std::multimap<int, std::weak_ptr<const Options>> options;   // by material tag
  // By options, E, v, characteristic length. An entry whose model is gone is replaced or swept, never read.
  std::map<std::tuple<const Options*, double, double, double>, std::weak_ptr<const Model>> models;
  std::size_t sweepOptionsAt = 256, sweepModelsAt = 256;

  // ladruno-lint: wipe-ok holds weak references only: the last point of a model takes its data with it
  static Registry& instance()
  {
    static Registry r;   // touched under its mutex only
    return r;
  }
};

// Drops the entries whose data is gone, each time the map has doubled.
template <class M> void sweep(M& map, std::size_t& at)
{
  if (map.size() <= at) return;
  for (auto it = map.begin(); it != map.end();)
    it = it->second.expired() ? map.erase(it) : std::next(it);
  at = 2 * map.size() + 256;
}

PS::Law view(const ASD::HardeningLaw& h, std::vector<PS::LawPoint>& pts)
{
  pts.clear();
  for (const auto& p : h.points())
    pts.push_back(PS::LawPoint{ p.x, p.y, p.q });
  PS::Law l;
  l.p = pts.data();
  l.n = static_cast<int>(pts.size());
  l.xtol = h.strainTolerance();
  l.ytol = h.stressTolerance();
  return l;
}

void normals(int n90, std::vector<double>& nx, std::vector<double>& ny, PS::Normals& N)
{
  if (n90 < 1) return;
  nx.resize(PS::Normals::count(n90));
  ny.resize(PS::Normals::count(n90));
  PS::Normals::fill(n90, nx.data(), ny.data());
  N.n = PS::Normals::count(n90);
  N.nx = nx.data();
  N.ny = ny.data();
}

} // namespace

std::shared_ptr<const LadrunoASDConcretePS::Model>
LadrunoASDConcretePS::Model::make(const std::shared_ptr<const Options>& o, double E, double v, double lch)
{
  std::shared_ptr<Model> m = std::make_shared<Model>();
  m->opt = o;
  m->E = E;
  m->v = v;
  m->lch = lch;
  m->ht = o->ht;
  m->hc = o->hc;
  if (lch > 0.0) {
    m->ht.regularize(lch, o->d[Options::LCHREF], false);
    m->hc.regularize(lch, o->d[Options::LCHREF], false);
  }
  PS::Params& P = m->P;
  P.set(E, v, o->d[Options::KC], o->d[Options::FCFT], o->d[Options::CDF], o->d[Options::ETA], o->d[Options::SMOOTH]);
  P.ht = view(m->ht, m->lawT);
  P.hc = view(m->hc, m->lawC);
  P.setTiny();
  P.sr0 = o->d[Options::SR0];
  P.sreps0 = o->d[Options::SREPS0];
  normals(o->nct, m->normal[0], m->normal[1], P.nt);
  normals(o->ncc, m->normal[2], m->normal[3], P.nc);
  m->nT = PS::Normals::planes(o->nct);
  m->nC = PS::Normals::planes(o->ncc);
  return m;
}

// The options already in use that equal o, or o itself.
static std::shared_ptr<const LadrunoASDConcretePS::Options> shareOptions(LadrunoASDConcretePS::Options&& o)
{
  Registry& r = Registry::instance();
  std::lock_guard<std::mutex> guard(r.mutex);
  const auto range = r.options.equal_range(o.tag);
  for (auto it = range.first; it != range.second;) {
    const std::shared_ptr<const LadrunoASDConcretePS::Options> p = it->second.lock();
    if (p && p->same(o)) return p;
    it = p ? std::next(it) : r.options.erase(it);
  }
  const int tag = o.tag;
  const auto p = std::make_shared<const LadrunoASDConcretePS::Options>(std::move(o));
  r.options.emplace(tag, p);
  sweep(r.options, r.sweepOptionsAt);
  return p;
}

std::shared_ptr<const LadrunoASDConcretePS::Model>
LadrunoASDConcretePS::Model::get(const std::shared_ptr<const Options>& o, double E, double v, double lch)
{
  Registry& r = Registry::instance();
  std::lock_guard<std::mutex> guard(r.mutex);
  std::weak_ptr<const Model>& slot = r.models[std::make_tuple(o.get(), E, v, lch)];
  std::shared_ptr<const Model> m = slot.lock();
  if (m) return m;
  m = make(o, E, v, lch);
  slot = m;
  sweep(r.models, r.sweepModelsAt);
  return m;
}

// ---------------------------------------------------------------------------------------------
// Life cycle
// ---------------------------------------------------------------------------------------------
LadrunoASDConcretePS::LadrunoASDConcretePS()
  : NDMaterial(0, ND_TAG_LadrunoASDConcretePS)
{
  std::fill(small, small + kInline, 0.0);
}

LadrunoASDConcretePS* LadrunoASDConcretePS::create(ASDConcrete3DMaterial& a)
{
  if (!a.implex) {
    opserr << "ASDConcrete3D " << a.getTag() << " Error: '-nativePlaneStress' needs '-implex'.\n";
    return 0;
  }
  if (a.commit_done || a.regularization_done) {   // the second: a trial strain, which may have regularized the laws
    opserr << "ASDConcrete3D " << a.getTag() << " Error: '-nativePlaneStress' cannot take a plane-stress copy of a point "
              "that has already been strained.\n";
    return 0;
  }
  Options o;
  o.tag = a.getTag();
  o.d[Options::E0] = a.E;
  o.d[Options::V0] = a.v;
  o.d[Options::ETA] = a.eta;
  o.d[Options::KC] = a.Kc;
  o.d[Options::TOL] = a.implex_error_tolerance;
  o.d[Options::TLIM] = a.implex_time_redution_limit;
  o.d[Options::ALPHA] = a.implex_alpha;
  o.d[Options::LCHREF] = a.lch_ref;
  o.d[Options::SMOOTH] = a.smoothing_angle;
  o.d[Options::CDF] = a.cdf;
  o.d[Options::SR0] = a.shear_retention;
  o.d[Options::SREPS0] = a.shear_retention_eps0;
  o.nct = a.nct;
  o.ncc = a.ncc;
  o.control = a.implex_control;
  o.clockStep = a.implex_clock_step;
  o.autoReg = a.auto_regularize;
  o.ht = a.ht;
  o.hc = a.hc;
  // The 3D constructor's expression, from the laws: a restored 3D material has the default ratio (#1414).
  const double ftmax = o.ht.computeMaxStress();
  o.d[Options::FCFT] = ftmax > 0.0 ? std::max(5.0, o.hc.computeMaxStress() / ftmax) : 1.0;
  o.pt = ASD::CrackPlanes(o.nct);
  o.pc = ASD::CrackPlanes(o.ncc);

  LadrunoASDConcretePS* p = new LadrunoASDConcretePS();
  p->setTag(a.getTag());
  p->setModel(Model::get(shareOptions(std::move(o)), a.E, a.v, 0.0));
  p->allocatePlanes();
  p->setElastic();
  p->rho = a.rho;
  p->dtime = a.dtime_n;
  p->dtimeCommit = a.dtime_n_commit;
  p->dtime0 = a.dtime_0;
  p->dtimeUser = a.dtime_is_user_defined;
  return p;
}

void LadrunoASDConcretePS::setModel(const std::shared_ptr<const Model>& m)
{
  model = m;
  secantValid = false;
}

void LadrunoASDConcretePS::allocatePlanes()
{
  std::fill(small, small + kInline, 0.0);
  const int n = model->nT + model->nC;
  if (n > kInline)
    big.assign(n, 0.0);
  else
    big.clear();
}

void LadrunoASDConcretePS::setElastic()
{
  const PS::Params& P = model->P;
  K = PS::Secant();
  const double C[9] = { P.c11, P.c12, 0.0, P.c12, P.c11, 0.0, 0.0, 0.0, P.c33 };
  std::copy(C, C + 9, K.C);
  std::fill(K.s0, K.s0 + 3, 0.0);
  secantValid = false;
}

double* LadrunoASDConcretePS::planes(bool tension)
{
  return (big.empty() ? small : big.data()) + (tension ? 0 : model->nT);
}

const double* LadrunoASDConcretePS::planes(bool tension) const
{
  return (big.empty() ? small : big.data()) + (tension ? 0 : model->nT);
}

NDMaterial* LadrunoASDConcretePS::getCopy(void) { return new LadrunoASDConcretePS(*this); }

NDMaterial* LadrunoASDConcretePS::getCopy(const char* code)
{
  if (strcmp(code, "PlaneStress") == 0 || strcmp(code, "PlaneStress2D") == 0)
    return this->getCopy();
  opserr << "LadrunoASDConcretePS::getCopy - this is the plane-stress view of ASDConcrete3D " << this->getTag()
         << "; it has no '" << code << "' view.\n";
  return 0;
}

void LadrunoASDConcretePS::Print(OPS_Stream& s, int flag)
{
  s << "LadrunoASDConcretePS (native plane stress of ASDConcrete3D), tag: " << this->getTag() << "\n";
}

// ---------------------------------------------------------------------------------------------
// State
// ---------------------------------------------------------------------------------------------
void LadrunoASDConcretePS::regularize()
{
  if (ops_TheActiveElement)
    lch = ops_TheActiveElement->getCharacteristicLength();
  regularized = true;
  if (model->opt->autoReg)
    setModel(Model::get(model->opt, model->E, model->v, lch));
}

int LadrunoASDConcretePS::setTrialStrain(const Vector& v)
{
  if (!regularized)
    regularize();
  if (!dtimeUser) {
    dtime = ops_Dt;
    if (!commitDone) {
      dtime0 = dtime;
      dtimeCommit = dtime;
    }
  }
  for (int i = 0; i < 3; ++i)
    eps[i] = v(i);

  const Options& o = *model->opt;
  double f = 1.0;
  if (o.clockStep)
    f = ladrunoAtCommittedState() ? 0.0 : o.d[Options::ALPHA];
  else if (dtimeCommit > 0.0)
    f = dtime / dtimeCommit * o.d[Options::ALPHA];
  if (!secantValid || f != factor) {
    PS::explicitSecant(model->P, st, f, K);
    factor = f;
    secantValid = true;
  }
  PS::trialStress(st, K, eps, sig);
  dtBar = K.dt;
  dcBar = K.dc;

  if (o.control) {
    PS::Implicit im;
    PS::implicitLaw(model->P, st, planes(true), planes(false), eps, dtime, im);
    implexError = std::max(std::fabs(dtBar - im.dtNext), std::fabs(dcBar - im.dcNext));
    if (implexError > o.d[Options::TOL] && dtime >= o.d[Options::TLIM] * dtime0)
      return EC_IMPLEX_ERROR_CONTROL;
  }
  return 0;
}

int LadrunoASDConcretePS::setTrialStrain(const Vector& v, const Vector&) { return this->setTrialStrain(v); }

int LadrunoASDConcretePS::setTrialStrainIncr(const Vector& v)
{
  static thread_local Vector e(3);
  for (int i = 0; i < 3; ++i)
    e(i) = eps[i] + v(i);
  return this->setTrialStrain(e);
}

int LadrunoASDConcretePS::setTrialStrainIncr(const Vector& v, const Vector&) { return this->setTrialStrainIncr(v); }

const Vector& LadrunoASDConcretePS::getStrain(void)
{
  static thread_local Vector e(3);
  for (int i = 0; i < 3; ++i)
    e(i) = eps[i];
  return e;
}

const Vector& LadrunoASDConcretePS::getStress(void)
{
  static thread_local Vector s(3);
  for (int i = 0; i < 3; ++i)
    s(i) = sig[i];
  return s;
}

const Matrix& LadrunoASDConcretePS::getTangent(void)
{
  static thread_local Matrix C(3, 3);
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
      C(i, j) = K.C[3 * i + j];
  return C;
}

const Matrix& LadrunoASDConcretePS::getInitialTangent(void)
{
  static thread_local Matrix C(3, 3);
  const PS::Params& P = model->P;
  C.Zero();
  C(0, 0) = C(1, 1) = P.c11;
  C(0, 1) = C(1, 0) = P.c12;
  C(2, 2) = P.c33;
  return C;
}

int LadrunoASDConcretePS::commitState(void)
{
  PS::Implicit im;
  PS::implicitLaw(model->P, st, planes(true), planes(false), eps, dtime, im);
  implexError = std::max(std::fabs(dtBar - im.dtNext), std::fabs(dcBar - im.dcNext));
  ASD::ladrunoAddImplexError(implexError);
  PS::commit(model->P, st, planes(true), planes(false), eps, im);
  for (int i = 0; i < 3; ++i)
    sig[i] = im.stress[i];
  dtBar = im.dt;
  dcBar = im.dc;
  secantValid = false;
  dtimeCommit = dtime;
  commitDone = true;
  return 0;
}

int LadrunoASDConcretePS::revertToLastCommit(void)
{
  // As in the 3D law, the stress and the tangent are those of the last trial until the next one: the domain evaluates
  // the reverted state right after.
  for (int i = 0; i < 3; ++i)
    eps[i] = st.eps[i];
  dtime = dtimeCommit;
  return 0;
}

int LadrunoASDConcretePS::revertToStart(void)
{
  st = PS::State();
  allocatePlanes();
  setElastic();
  for (int i = 0; i < 3; ++i)
    eps[i] = sig[i] = 0.0;
  dtime = dtimeCommit = dtime0 = 0.0;
  dtBar = dcBar = 0.0;
  implexError = 0.0;
  dtimeUser = false;
  commitDone = false;
  return 0;
}

// ---------------------------------------------------------------------------------------------
// Transfer
// ---------------------------------------------------------------------------------------------
// The state as one list, so that sending and receiving cannot drift apart.
template <class F> static void visitState(PS::State& s, PS::Secant& K, F&& f)
{
  for (int i = 0; i < 3; ++i) f(s.eps[i]);
  for (int i = 0; i < 3; ++i) f(s.seff[i]);
  f(s.a0); f(s.a1); f(s.ha); f(s.hb); f(s.R);
  f(s.xt); f(s.xtOld); f(s.xc); f(s.xcOld); f(s.keep);
  for (int i = 0; i < 2; ++i) f(s.srn[i]);
  for (int i = 0; i < 2; ++i) f(s.crn[i]);
  f(s.xtMax); f(s.xcMax);
  for (int i = 0; i < 3; ++i) f(K.s0[i]);
  for (int i = 0; i < 9; ++i) f(K.C[i]);
  f(K.dt); f(K.dc);
}

namespace {
enum { F_CONTROL = 1, F_CLOCK = 2, F_AUTOREG = 4, F_REGULARIZED = 8, F_DTIME = 16, F_COMMIT = 32, F_SECANT = 64, F_ALL = 127 };
const int NID = 6;
}

int LadrunoASDConcretePS::sendSelf(int commitTag, Channel& theChannel)
{
  const Options& o = *model->opt;
  std::vector<double> w;
  const auto put = [&w](double x) { w.push_back(x); };
  for (double x : o.d) put(x);
  put(model->E); put(model->v); put(model->lch);
  put(rho); put(lch); put(dtime); put(dtimeCommit); put(dtime0); put(dtBar); put(dcBar); put(implexError); put(factor);
  for (int i = 0; i < 3; ++i) put(eps[i]);
  for (int i = 0; i < 3; ++i) put(sig[i]);
  visitState(st, K, [&put](double& x) { put(x); });
  const double* p = planes(true);
  for (int i = 0; i < model->nT + model->nC; ++i) put(p[i]);
  ASD::HardeningLaw ht(o.ht), hc(o.hc);
  Vector laws(ht.serializationDataSize(false) + hc.serializationDataSize(false));
  int pos = 0;
  ht.serialize(laws, pos, false);
  hc.serialize(laws, pos, false);
  for (int i = 0; i < laws.Size(); ++i) put(laws(i));

  static thread_local ID id(NID);
  id(0) = this->getTag();
  id(1) = (o.control ? F_CONTROL : 0) | (o.clockStep ? F_CLOCK : 0) | (o.autoReg ? F_AUTOREG : 0)
        | (regularized ? F_REGULARIZED : 0) | (dtimeUser ? F_DTIME : 0) | (commitDone ? F_COMMIT : 0)
        | (secantValid ? F_SECANT : 0);
  id(2) = o.nct;
  id(3) = o.ncc;
  id(4) = o.tag;
  id(5) = static_cast<int>(w.size());
  if (theChannel.sendID(this->getDbTag(), commitTag, id) < 0) {
    opserr << "LadrunoASDConcretePS::sendSelf() - failed to send the ID\n";
    return -1;
  }
  Vector data(w.data(), static_cast<int>(w.size()));
  if (theChannel.sendVector(this->getDbTag(), commitTag, data) < 0) {
    opserr << "LadrunoASDConcretePS::sendSelf() - failed to send the Vector\n";
    return -1;
  }
  return 0;
}

int LadrunoASDConcretePS::recvSelf(int commitTag, Channel& theChannel, FEM_ObjectBroker& theBroker)
{
  static thread_local ID id(NID);
  if (theChannel.recvID(this->getDbTag(), commitTag, id) < 0) {
    opserr << "LadrunoASDConcretePS::recvSelf() - failed to receive the ID\n";
    return -1;
  }
  const int flags = id(1), nT = PS::Normals::planes(id(2)), nC = PS::Normals::planes(id(3));
  int nState = 0;
  visitState(st, K, [&nState](double&) { ++nState; });
  const int nFixed = Options::ND + 12 + 6 + nState + nT + nC;
  if ((flags & ~F_ALL) != 0 || id(2) < 0 || id(3) < 0 || id(5) <= nFixed) {
    opserr << "LadrunoASDConcretePS::recvSelf() - this is not a record of this class and version\n";
    return -1;
  }
  Vector data(id(5));
  if (theChannel.recvVector(this->getDbTag(), commitTag, data) < 0) {
    opserr << "LadrunoASDConcretePS::recvSelf() - failed to receive the Vector\n";
    return -1;
  }
  this->setTag(id(0));
  int n = 0;
  const auto get = [&data, &n]() { return data(n++); };
  Options o;
  for (double& x : o.d) x = get();
  const double E = get(), v = get(), modelLch = get();
  rho = get(); lch = get(); dtime = get(); dtimeCommit = get(); dtime0 = get(); dtBar = get(); dcBar = get();
  implexError = get(); factor = get();
  for (int i = 0; i < 3; ++i) eps[i] = get();
  for (int i = 0; i < 3; ++i) sig[i] = get();
  visitState(st, K, [&get](double& x) { x = get(); });
  std::vector<double> p(nT + nC);
  for (double& x : p) x = get();
  for (ASD::HardeningLaw* h : { &o.ht, &o.hc }) {
    const int left = data.Size() - n, head = ASD::HardeningLaw().serializationDataSize(false);
    const double points = left >= head ? data(n + 2) : 0.0;   // the third number of a law; it can be NaN
    if (!(points >= 2.0 && points <= (left - head) / 4)) {
      opserr << "LadrunoASDConcretePS::recvSelf() - the record holds no complete hardening laws\n";
      return -1;
    }
    h->deserialize(data, n, false);
  }
  if (n != data.Size() || !o.ht.isValid() || !o.hc.isValid()) {
    opserr << "LadrunoASDConcretePS::recvSelf() - this is not a record of this class and version\n";
    return -1;
  }
  o.nct = id(2);
  o.ncc = id(3);
  o.tag = id(4);
  o.control = (flags & F_CONTROL) != 0;
  o.clockStep = (flags & F_CLOCK) != 0;
  o.autoReg = (flags & F_AUTOREG) != 0;
  o.pt = ASD::CrackPlanes(o.nct);
  o.pc = ASD::CrackPlanes(o.ncc);
  setModel(Model::get(shareOptions(std::move(o)), E, v, modelLch));
  allocatePlanes();
  std::copy(p.begin(), p.end(), planes(true));
  regularized = (flags & F_REGULARIZED) != 0;
  dtimeUser = (flags & F_DTIME) != 0;
  commitDone = (flags & F_COMMIT) != 0;
  secantValid = (flags & F_SECANT) != 0;
  return 0;
}

// ---------------------------------------------------------------------------------------------
// Parameters: the names and numbers of the 3D law
// ---------------------------------------------------------------------------------------------
int LadrunoASDConcretePS::setParameter(const char** argv, int argc, Parameter& param)
{
  if (argc < 1) return -1;
  const struct { const char* name; int id; double value; } table[] = {
    { "E", 1000, model->E }, { "v", 1001, model->v }, { "rho", 1002, rho },
    { "dTime", 2000, dtime }, { "dTimeCommit", 2001, dtimeCommit }, { "dTimeInitial", 2002, dtime0 } };
  for (const auto& t : table)
    if (strcmp(argv[0], t.name) == 0) {
      param.setValue(t.value);
      return param.addObject(t.id, this);
    }
  const bool worst = strcmp(argv[0], "implexError") == 0 || strcmp(argv[0], "ImplexError") == 0;
  if (worst || strcmp(argv[0], "avgImplexError") == 0 || strcmp(argv[0], "AvgImplexError") == 0) {
    param.setValue(ASD::ladrunoImplexError(!worst));
    return param.addObject(worst ? 3000 : 3001, this);
  }
  return -1;
}

int LadrunoASDConcretePS::updateParameter(int parameterID, Information& info)
{
  const double x = info.theDouble;
  if ((parameterID == 1000 || parameterID == 1001) && !std::isfinite(x)) {   // they are keys of the registry
    opserr << "ASDConcrete3D " << this->getTag() << " Error: parameter " << (parameterID == 1000 ? "E" : "v") << " = " << x << "\n";
    return -1;
  }
  switch (parameterID) {
  case 1000: setModel(Model::get(model->opt, x, model->v, model->lch)); return 0;
  case 1001: setModel(Model::get(model->opt, model->E, x, model->lch)); return 0;
  case 1002: rho = x; return 0;
  case 2000: dtime = x; dtimeUser = true; return 0;
  case 2001: dtimeCommit = x; dtimeUser = true; return 0;
  case 2002: dtime0 = x; dtimeUser = true; return 0;
  case 3000: ASD::ladrunoSetImplexError(false, x); return 0;
  case 3001: ASD::ladrunoSetImplexError(true, x); return 0;
  default: return -1;
  }
}

// ---------------------------------------------------------------------------------------------
// Outputs: the names and numbers of the 3D law
// ---------------------------------------------------------------------------------------------
void LadrunoASDConcretePS::strainMeasure(double& xt, double& xc) const
{
  // The closest plane always takes the full strain, so the maximum over the reachable planes is the one over all planes.
  const double* t = planes(true);
  const double* c = planes(false);
  xt = xc = 0.0;
  for (int i = 0; i < model->nT; ++i) xt = std::max(xt, t[i]);
  for (int i = 0; i < model->nC; ++i) xc = std::max(xc, c[i]);
}

double LadrunoASDConcretePS::opening(bool tension) const
{
  const ASD::HardeningLaw& h = tension ? model->ht : model->hc;
  if (!h.hasStrainSoftening()) return 0.0;
  double xt, xc;
  strainMeasure(xt, xc);
  return std::max((tension ? xt : xc) - h.strainAtOnsetOfCrack(), 0.0) * lch;
}

int LadrunoASDConcretePS::reachable(bool tension, std::size_t plane) const
{
  // The 3D law numbers z first, then rings of N = 2 n90 normals; the ring in the plane is number n90.
  const int n90 = tension ? model->opt->nct : model->opt->ncc;
  if (plane == 0) return 0;
  const int N = 2 * n90, first = 1 + N * (n90 - 1), i = static_cast<int>(plane) - first;
  return i >= 0 && i < N ? 1 + i : -1;
}

ASDConcrete3DMaterial::CrackPlanes LadrunoASDConcretePS::crackPlanes(bool tension) const
{
  ASD::CrackPlanes c(tension ? model->opt->pt : model->opt->pc);
  const double* p = planes(tension);
  for (std::size_t i = 0; i < c.count(); ++i) {
    const int k = reachable(tension, i);
    if (k >= 0) c.setEquivalentStrainAtNormal(i, p[k]);
  }
  return c;
}

bool LadrunoASDConcretePS::output(int id, Vector& r) const
{
  const bool tension = id >= 1100 && id < 1200;
  switch (id) {
  case 1000: case 1001: case 1002: case 1100: case 1101: case 1102: {
    const auto& pts = (tension ? model->ht : model->hc).points();
    r.resize(static_cast<int>(pts.size()));
    for (std::size_t i = 0; i < pts.size(); ++i)
      r(static_cast<int>(i)) = id % 100 == 0 ? pts[i].x : (id % 100 == 1 ? pts[i].y : pts[i].q);
    return true;
  }
  case 2001: case 2003: case 2005: {
    double xt, xc;
    strainMeasure(xt, xc);
    r.resize(2);
    r(0) = xt;
    r(1) = xc;
    if (id != 2005) {
      const ASD::HardeningLawPoint t = model->ht.evaluateAt(xt), c = model->hc.evaluateAt(xc);
      r(0) = id == 2001 ? t.crackingDamage() : t.plasticStrain(model->E);
      r(1) = id == 2001 ? c.crackingDamage() : c.plasticStrain(model->E);
    }
    return true;
  }
  case 2007:
    r.resize(1);
    r(0) = opening(true);
    return true;
  case 2008: case 2009: {
    const bool t = id == 2008;
    const ASD::HardeningLaw& h = t ? model->ht : model->hc;
    r.resize(9);
    r.Zero();
    if (!h.hasStrainSoftening()) return true;
    const double e0 = h.strainAtOnsetOfCrack();
    const ASD::CrackPlanes c = crackPlanes(t);
    if (c.count() > 1) {
      int pos = 0;
      for (int i : c.getMax3Normals(model->opt->d[Options::SMOOTH])) {
        const double w = std::max(c.getEquivalentStrainAtNormal(i) - e0, 0.0) * lch;
        const ASD::Vector3& N = c.getNormal(i);
        r(pos++) = N.x * w;
        r(pos++) = N.y * w;
        r(pos++) = N.z * w;
      }
    }
    else {
      const double w = std::max((t ? st.xtMax : st.xcMax) - e0, 0.0) * lch;
      r(0) = (t ? st.srn[0] : st.crn[0]) * w;
      r(1) = (t ? st.srn[1] : st.crn[1]) * w;
    }
    return true;
  }
  case 3000:
    r.resize(1);
    r(0) = implexError;
    return true;
  case 4000:
    r.resize(3);
    r(0) = dtime;
    r(1) = dtimeCommit;
    r(2) = dtime0;
    return true;
  default:
    return false;
  }
}

Response* LadrunoASDConcretePS::setResponse(const char** argv, int argc, OPS_Stream& s)
{
  if (argc < 1) return 0;
  const auto make = [&s, this](int id, const Vector& v, std::initializer_list<const char*> labels) -> Response* {
    s.tag("NdMaterialOutput");
    s.attr("matType", this->getClassType());
    s.attr("matTag", this->getTag());
    for (const char* l : labels) s.tag("ResponseType", l);
    Response* r = new MaterialResponse(this, id, v);
    s.endTag();
    return r;
  };
  const struct { const char* a; const char* b; const char* c; int id; bool avg; std::initializer_list<const char*> labels; } table[] = {
    { "Ce", "", "", 1000, false, {} }, { "Cs", "", "", 1001, false, {} }, { "Cq", "", "", 1002, false, {} },
    { "Te", "", "", 1100, false, {} }, { "Ts", "", "", 1101, false, {} }, { "Tq", "", "", 1102, false, {} },
    { "damage", "Damage", "", 2001, true, { "d+", "d-" } },
    { "equivalentPlasticStrain", "EquivalentPlasticStrain", "", 2003, true, { "PLE+", "PLE-" } },
    { "equivalentTotalStrain", "EquivalentTotalStrain", "", 2005, true, { "TE+", "TE-" } },
    { "cw", "crackWidth", "CrackWidth", 2007, true, { "cw" } },
    { "crackPattern", "CrackPattern", "", 2008, false, { "C1x", "C1y", "C1z", "C2x", "C2y", "C2z", "C3x", "C3y", "C3z" } },
    { "crushPattern", "CrushPattern", "", 2009, false, { "C1x", "C1y", "C1z", "C2x", "C2y", "C2z", "C3x", "C3y", "C3z" } },
    { "implexError", "ImplexError", "", 3000, false, { "Error" } },
    { "time", "Time", "", 4000, false, { "dTime", "dTimeCommit", "dTimeInitial" } } };
  const char* q = argv[0];
  if (*q == '\0') return 0;   // it would match an empty alias
  for (const auto& t : table) {
    if (strcmp(q, t.a) != 0 && strcmp(q, t.b) != 0 && strcmp(q, t.c) != 0) continue;
    const std::size_t planes = std::max(model->opt->pt.count(), t.id == 2007 ? 0 : model->opt->pc.count());   // cw: tension
    if (t.avg && argc > 1 && strcmp(argv[1], "-avg") == 0 && planes > 1) {
      opserr << "ASDConcrete3D " << this->getTag() << " Error: '" << q << " -avg' averages over all the crack planes of the "
                "3D law; with '-nativePlaneStress' only the ones that plane stress can reach exist. Use '" << q << "'.\n";
      return 0;
    }
    Vector r;
    output(t.id, r);
    return make(t.id, r, t.labels);
  }

  const bool crack = strcmp(q, "crackInfo") == 0 || strcmp(q, "CrackInfo") == 0;
  if ((crack || strcmp(q, "crushInfo") == 0 || strcmp(q, "CrushInfo") == 0) && argc > 3) {
    char* end[3];
    const ASD::Vector3 N(std::strtod(argv[1], &end[0]), std::strtod(argv[2], &end[1]), std::strtod(argv[3], &end[2]));
    if (end[0] != argv[1] && end[1] != argv[2] && end[2] != argv[3]) {
      const std::size_t i = (crack ? model->opt->pt : model->opt->pc).getClosestNormal(N);
      const int k = reachable(crack, i);
      if (k < 0) {
        opserr << "ASDConcrete3D " << this->getTag() << " Error: '" << q << "': the crack plane closest to this normal is "
                  "inclined to the shell; with '-nativePlaneStress' it does not exist.\n";
        return 0;
      }
      Vector r(2);
      r(0) = static_cast<double>(i);
      r(1) = planes(crack)[k];
      return make(crack ? 2010 : 2011, r, {});
    }
  }
  const bool cs = strcmp(q, "crackStrain") == 0 || strcmp(q, "CrackStrain") == 0;
  if ((cs || strcmp(q, "crushStrain") == 0 || strcmp(q, "CrushStrain") == 0) && argc > 2 && strcmp(argv[1], "-lchRef") == 0) {
    char* end;
    const double ref = std::strtod(argv[2], &end);
    if (end != argv[2]) {
      Vector r(2);
      r(0) = opening(cs) / ref;
      r(1) = ref;
      return cs ? make(2012, r, { "CS+", "LchRef" }) : make(2013, r, { "CS-", "LchRef" });
    }
  }
  return NDMaterial::setResponse(argv, argc, s);
}

int LadrunoASDConcretePS::getResponse(int responseID, Information& info)
{
  if (responseID >= 2010 && responseID <= 2013) {
    if (info.theVector == 0 || info.theVector->Size() != 2) return -1;
    Vector& r = *info.theVector;
    if (responseID <= 2011) {
      const int k = reachable(responseID == 2010, static_cast<std::size_t>(r(0)));
      if (k < 0) return -1;
      r(1) = planes(responseID == 2010)[k];
    }
    else
      r(0) = opening(responseID == 2012) / r(1);
    return 0;
  }
  Vector r;
  if (this->output(responseID, r))
    return info.setVector(r);
  return NDMaterial::getResponse(responseID, info);
}
