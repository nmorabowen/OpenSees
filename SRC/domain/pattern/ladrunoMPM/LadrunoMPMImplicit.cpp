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

// Authors: Nicolas Mora Bowen, Guppi (Ladruno)
// Created: 11/2026
//
// LadrunoMPMImplicit — mode A of the MPM host (WP-232f, ADR 232 §5.3 / §5.4,
// frozen interface tests/mpm_implicit_interface.md): particles as
// LadrunoMPMPoint elements, active support nodes as Domain nodes, the user's
// Transient / Static analysis solving each step.
//
// ONE STEP (interface §3): supports at the committed positions; the active set
// (m_a > c_m max m_p; exclude or ghost, D2.3); node diff (retire / create, a
// retired tag never reused, W5); P2G onto the nodes (disp 0, projected v, a,
// committed); elements created or re-pointed in place; the grid conditions as
// this pattern's SP_Constraints; Domain::domainChange() from C++,
// unconditionally (W1, W4); analyzeStep(dt) (W10) or StaticAnalysis::analyze(1,
// false) (W16); the batched G2P in the last particle element's commitState
// (W11, amendment 1). A step that fails before any commit is cut and retried
// with nothing to undo; one that fails after a commit began aborts (W17).

#include "LadrunoMPMPattern.h"
#include "LadrunoMPMFaceLoad.h"   // #1669: tiedBoxNodes

#include <Domain.h>
#include <Node.h>
#include <NodeIter.h>
#include <Element.h>
#include <ElementIter.h>
#include <SP_Constraint.h>
#include <SP_ConstraintIter.h>
#include <NDMaterial.h>
#include <Vector.h>
#include <Matrix.h>
#include <ID.h>
#include <classTags.h>
#include <OPS_Globals.h>
#include <OPS_Stream.h>
#include <LadrunoMaterialStatus.h>
#include <LadrunoSANISAND.h>         // WP-232k (S6): the class-wide stage flag at restore
#include <LadrunoJ2.h>               // #1510: an exact copy for the debug hooks
#include <DruckerPrager.h>           // WP-320: the stage flag of a particle with a gap
#include <StaticAnalysis.h>
#include <DirectIntegrationAnalysis.h>
#include <VariableTimeStepDirectIntegrationAnalysis.h>
#include <PFEMAnalysis.h>
#include <TransientIntegrator.h>
#include <StaticIntegrator.h>
#include <LoadControl.h>
#include <DisplacementControl.h>   // WP-232n: the followed node (§4.2)
#include <ConstraintHandler.h>
#include <LinearSOE.h>
#include <profiler/ProfilerMacros.h>

#include <algorithm>
#include <climits>
#include <cmath>
#include <map>
#include <optional>
#include <set>

// WP-232g (M0b): sequential profiler phases inside one function whose locals outlive the
// phase, so a braced OPS_PROFILE_SCOPE cannot hold them. MPM_PHASE_BEGIN opens a scope
// held in a std::optional, MPM_PHASE_END closes it; every phase ends before the next
// begins, so the profiler's cursor nests them as siblings. Same gate as OPS_PROFILE_SCOPE
// (ProfilerMacros.h: the name is passed only when the profiler is enabled), and nothing
// at all under OPS_PROFILE_DISABLE. An early return closes an open phase through the
// optional's destructor.
#ifndef OPS_PROFILE_DISABLE
#define MPM_PHASE_BEGIN(var, name)                                                       \
  std::optional<::ops_profiler::ScopedTimerOpt> var;                                     \
  var.emplace(::ops_profiler::theProfiler().enabled() ? (name) : nullptr)
#define MPM_PHASE_NEXT(var, name)                                                        \
  do { var.reset();                                                                      \
       var.emplace(::ops_profiler::theProfiler().enabled() ? (name) : nullptr); } while (0)
#define MPM_PHASE_END(var) var.reset()
#else
#define MPM_PHASE_BEGIN(var, name) ((void)0)
#define MPM_PHASE_NEXT(var, name) ((void)0)
#define MPM_PHASE_END(var) ((void)0)
#endif

// ---------------------------------------------------------------------------
//  LadrunoMPMPointHost
// ---------------------------------------------------------------------------
const double *
LadrunoMPMPattern::mpmBodyForce(int p)
{
  const int nd = eng.ndm();
  if ((int)bfBuf.size() < 3) bfBuf.assign(3, 0.0);
  const double mp = eng.P.m[p];
  for (int a = 0; a < nd; a++) {
    double f = mp * eng.par.gravity[a];
    if ((int)pforce.size() >= nd * (p + 1)) f += pforce[nd * p + a];
    bfBuf[a] = lambda * f;
    // WP-232i B11: the particle body force per unit mass, NOT scaled by the load factor
    if ((int)eng.bodyForce.size() >= nd * (p + 1)) bfBuf[a] += mp * eng.bodyForce[nd * p + a];
    // #1639: the base acceleration, last and not through Params::bodyAcc: lambda (m g + pforce) in another order
    // changes the last bits of every model
    if (!baseRows.empty()) bfBuf[a] -= mp * eng.par.baseAcc[a];
  }
  return bfBuf.data();
}

bool
LadrunoMPMPattern::mpmTrialAdmissible(int p, const double *x)
{
  const int nd = eng.ndm();
  for (int d = 0; d < nd; d++)
    if (!ladruno_mpm::admissibleAxis(eng.grid, eng.par.basis, d, x[d], eng.P.lp[nd * p + d]))
      return false;
  return true;
}

// The batched G2P (interface D1.9, ADR §5.3 amendment 1): the N-th particle
// commit of this Domain::commit runs G2P for every particle — unless a commit
// refusal is pending (a read that does not clear: Domain::commit acts on it
// right after the element loop), in which case nothing moves (W17).
void
LadrunoMPMPattern::mpmParticleCommitted(int p)
{
  // WP-232k (D13): Domain::commit walks the elements serially; the first particle whose
  // material commit raised the WP-99 count above the attempt's baseline is the refuser.
  if (firstRefuserA < 0 && ladrunoPendingCommitRefusals() > refusalBase) firstRefuserA = p;
  committedCount++;
  if (committedCount != armedCount) return;
  if (ladrunoPendingCommitRefusals() > 0) {
    g2pSkipped = true;
    return;
  }
  OPS_PROFILE_SCOPE("mpm.a.g2p");   // WP-232g (M0b): the batched G2P of every particle
  const bool qs = (theMode == MODE_QUASISTATIC);
  for (LadrunoMPMPoint *e : eles)
    if (e != 0) e->g2p(eng.P, eng.par.flip, qs);
  g2pRan = true;
  nG2P++;
}

void
LadrunoMPMPattern::mpmElementGone(int p)
{
  if (p < 0 || p >= (int)eles.size()) return;
  eles[p] = 0;
  if (p < (int)matOwnedByEle.size() && matOwnedByEle[p]) {
    if (p < (int)mats.size()) mats[p] = 0;      // deleted with its element
    matOwnedByEle[p] = 0;
  }
}

double
LadrunoMPMPattern::mpmGhostSpring(int p)
{
  if (ghostGamma < 0.0 || p < 0 || p >= (int)mats.size() || mats[p] == 0) return 0.0;
  const double h = eng.grid.h;
  // M_p0: the largest normal diagonal of the INITIAL tangent (slice 1's normalModulus)
  const Matrix &D = mats[p]->getInitialTangent();
  const int nNormal = (D.noRows() == 6) ? 3 : 2;
  double M = 0.0;
  for (int i = 0; i < nNormal; i++) M = std::max(M, D(i, i));
  return ghostGamma * M * eng.P.V[p] / (h * h);
}

// ---------------------------------------------------------------------------
//  Settings and queries
// ---------------------------------------------------------------------------
int
LadrunoMPMPattern::setMode(Mode m, std::string &err)
{
  if (m == theMode) return 0;
  if (stepped || !eles.empty() || elementsRestored) {      // #1510: restored elements hold the materials
    err = "the mode is fixed at the first step of an epoch; `mpm reset` first";
    return -1;
  }
  theMode = m;
  return 0;
}

int
LadrunoMPMPattern::setAntiLocking(int on, std::string &err)
{
  if ((on ? 1 : 0) == eng.par.antiLocking) return 0;
  // C6: only an accepted step fixes it -- elements a debug hook (tangentCheck, affineCheck)
  // created are re-pointed, corners included, at every step
  if (stepped) {
    err = "the anti-locking setting is fixed at the first step of an epoch; `mpm reset` first";
    return -1;
  }
  eng.par.antiLocking = on ? 1 : 0;
  return 0;
}

// ---------------------------------------------------------------------------
//  WP-320 (#1339, 320_mpm_opening_memory.md): `mpm opening off|closed`
// ---------------------------------------------------------------------------
bool
LadrunoMPMPattern::isDruckerPragerTag(int ct)
{
  return ct == ND_TAG_DruckerPrager3D || ct == ND_TAG_DruckerPragerPlaneStrain;
}

// Sections 2 and 4. ElasticIsotropic and LadrunoJ2 have no cut-off: admitted by class tag, never asked.
std::string
LadrunoMPMPattern::openingRefusal(NDMaterial *m)
{
  const int ct = m->getClassTag();
  if (isSoilTag(ct))
    return std::string(isHSTag(ct) ? "LadrunoHS " : "LadrunoSANISAND ") + std::to_string(m->getTag()) +
           ": its tension cut-off does not remember the opening (WP-320 covers DruckerPrager only):"
           " refused with `mpm opening closed`";
  if (!isDruckerPragerTag(ct)) return "";
  const char *why = m->ladrunoOpeningRefusal();
  if (why == 0) return "";
  return "DruckerPrager " + std::to_string(m->getTag()) + ": `mpm opening closed` needs the tension cut-off"
         " at the apex of the cone; this material has " + why;
}

bool
LadrunoMPMPattern::anyDruckerPrager(void) const
{
  for (NDMaterial *m : mats)
    if (m != 0 && isDruckerPragerTag(m->getClassTag())) return true;
  return false;
}

int
LadrunoMPMPattern::setOpening(int on, std::string &err)
{
  const int want = on ? 1 : 0;
  if (want == eng.par.opening) return 0;
  if (stepped) {
    err = "the opening switch is fixed at the first step of an epoch; `mpm reset` first";
    return -1;
  }
  if (elementsRestored && relinkElements(err) < 0) return -1;     // the materials are with the elements
  if (want)                                                        // every particle first, then the switch
    for (NDMaterial *m : mats)
      if (m != 0) {
        err = openingRefusal(m);
        if (!err.empty()) return -1;
      }
  for (NDMaterial *m : mats)
    if (m != 0 && isDruckerPragerTag(m->getClassTag())) m->setLadrunoOpening(want);
  eng.par.opening = want;
  pencilDt = -1.0;                 // route S's cached pencil reads the gaps
  return 0;
}

std::string
LadrunoMPMPattern::openingGuard(void) const
{
  if (!eng.par.opening) return "";
  for (NDMaterial *m : mats)
    if (m != 0) {
      const std::string why = openingRefusal(m);
      if (!why.empty()) return why;
    }
  // `mpm stage` never gets here (openingStageRefusal); a `materialState` parameter goes straight to the materials
  int tag = 0, stage = 0, nOpen = 0;
  for (int p = 0; p < (int)mats.size(); p++) {
    NDMaterial *m = mats[p];
    if (m == 0 || !isDruckerPragerTag(m->getClassTag()) || (nOpen > 0 && m->getTag() != tag)) continue;
    const int s = static_cast<const DruckerPrager *>(m)->ladrunoStage();
    if (s >= 2 || !(particleOpening(p) > 0.0)) continue;
    if (nOpen++ == 0) { tag = m->getTag(); stage = s; }
  }
  if (nOpen > 0)
    return "DruckerPrager " + std::to_string(tag) + " is in the elastic stage " + std::to_string(stage) +
           " with " + std::to_string(nOpen) + (nOpen == 1 ? " open particle" : " open particles") +
           " (`mpm opening closed`): it would build pressure while the gap is open. Put the stage back (`mpm stage " +
           std::to_string(tag) + " 2`) or `mpm reset`";
  return "";
}

std::string
LadrunoMPMPattern::openingStageRefusal(int matTag, int stage) const
{
  if (!eng.par.opening || stage >= 2) return "";
  int nOpen = 0;
  for (int p = 0; p < (int)mats.size(); p++)
    if (mats[p] != 0 && mats[p]->getTag() == matTag && isDruckerPragerTag(mats[p]->getClassTag()) &&
        particleOpening(p) > 0.0)
      nOpen++;
  if (nOpen == 0) return "";
  return "stage " + std::to_string(stage) + " is refused for DruckerPrager " + std::to_string(matTag) + ": it has " +
         std::to_string(nOpen) + (nOpen == 1 ? " open particle" : " open particles") +
         " (`mpm opening closed`), and an elastic stage would build pressure while the gap is open. Keep stage 2"
         " until the gaps are closed, or `mpm reset`; nothing was changed";
}

double
LadrunoMPMPattern::particleOpening(int p) const
{
  if (!eng.par.opening || p < 0) return 0.0;
  if (p < (int)restoredGap.size()) return restoredGap[p];          // restored, not handed over yet
  if (p >= (int)mats.size() || mats[p] == 0) return 0.0;
  double o[3];
  return (mats[p]->getLadrunoOpening(o) == 0) ? o[0] : 0.0;
}

// Section 7: DruckerPrager's own record carries neither the switch nor the gap, so the host sets both, and the
// committed total strain, which is the particle's accumulated strain bit for bit.
int
LadrunoMPMPattern::restoreOpenings(std::string &err)
{
  if (eng.par.opening) {
    const int N = eng.P.size(), nv = eng.nv();
    if ((int)restoredGap.size() != N || (int)mats.size() != N) {
      err = "restore: internal: " + std::to_string(restoredGap.size()) + " gaps and " +
            std::to_string(mats.size()) + " materials for " + std::to_string(N) + " particles";
      return -1;
    }
    Vector e(nv);
    for (int p = 0; p < N; p++) {
      if (mats[p] == 0 || !isDruckerPragerTag(mats[p]->getClassTag())) continue;
      for (int k = 0; k < nv; k++) e(k) = eng.P.eps[nv * p + k];
      if (mats[p]->setLadrunoOpening(1) != 0 || mats[p]->restoreLadrunoOpening(restoredGap[p], e) != 0) {
        err = "restore: particle id " + std::to_string((long long)eng.P.id[p]) + " does not take back its gap";
        return -1;
      }
    }
  }
  restoredGap.clear();
  return 0;
}

double
LadrunoMPMPattern::modeAMassCutoff(void) const
{
  // D2.3 amendment (232f, 2026-11-14): mode A 5e-2 with `renormalize` (the study on #1083);
  // mode F keeps 1e-10. `mpm massCutoff` sets both.
  return masscutUser ? eng.par.masscut : 5.0e-2;
}

// `mpm rayleigh <alphaM> <betaK>`: stored for elements made later AND applied to the live
// ones at once (review item 9: it used to be applied only when the elements were created).
void
LadrunoMPMPattern::setRayleighMPM(double am, double bk)
{
  rayAlphaM = am;
  rayBetaK = bk;
  for (LadrunoMPMPoint *e : eles)
    if (e != 0) e->setRayleigh(am, bk);
}

int
LadrunoMPMPattern::setTagBases(int nb, int eb, std::string &err)
{
  if (!eles.empty() || !liveTag.empty()) {
    err = "tag bases are fixed once grid nodes or particle elements exist";
    return -1;
  }
  if (nb < 1 || eb < 1) {
    err = "tag bases must be >= 1";
    return -1;
  }
  nodeBase = nextNodeTag = nb;
  eleBase = eb;
  basesSet = true;
  tagBaseUser = true;                    // WP-1435: a setting; mode F and matrix-free do not read it
  return 0;
}

bool
LadrunoMPMPattern::isGridNode(int tag) const
{
  return liveTags.count(tag) != 0;      // review item 10: O(1), not a scan per Domain node
}

long long
LadrunoMPMPattern::infoCounter(const std::string &w, bool &ok) const
{
  ok = true;
  if (w == "g2p") return nG2P;
  if (w == "acceptedSteps") return nAccepted;
  if (w == "retries") return nRetries;
  if (w == "domainChanges") return nDomainChanges;
  if (w == "connectivityChanges") return nConnChanges;
  if (w == "gridNodes") return useMatrixFree ? (long)mfLastActiveNodes : (long)liveTag.size();
  if (w == "mode") return (long)theMode;
  if (w == "opening") return (long)eng.par.opening;                // WP-320
  if (w == "matrixFree") return useMatrixFree ? 1 : 0;
  if (w == "tangent") return tangentFull ? 1 : 0;                  // WP-318: 1 full, 0 reduced
  if (w == "mfNewtonIters") return mfNewtonTotal;
  if (w == "mfKrylovIters") return mfKrylovTotal;
  if (w == "mfResEvals") return mfResEvalsTotal;
  if (w == "mfMatVecs") return mfMatVecsTotal;
  if (w == "mfFdFallbacks") return mfFdFallbackTotal;
  if (w == "mfNonMonotone") return mfNonMonotoneTotal;
  if (w == "mfWallP2GUs") return mfWallP2GUs;
  if (w == "mfWallResUs") return mfWallResUs;
  if (w == "mfWallMatVecUs") return mfWallMatVecUs;
  if (w == "mfCoarseBuilds") return mfCoarseBuildsTotal;          // WP-1483
  if (w == "mfCoarseFallbacks") return mfCoarseFallbackTotal;
  if (w == "mfCoarseDofs") return mfCoarseDofs;
  if (w == "mfWallCoarseUs") return mfWallCoarseUs;
  if (w == "failDump") return LadrunoMPMPoint::diagnose ? 1 : 0;   // WP-249: the process-wide switch
  ok = false;
  return 0;
}

void
LadrunoMPMPattern::gridNodeTags(std::vector<double> &out) const
{
  out.clear();
  for (const auto &kv : liveTag) out.push_back((double)kv.second);
  std::sort(out.begin(), out.end());
}

int
LadrunoMPMPattern::addGridVel(const std::string &name, const double *lo, const double *hi,
                              const double *v, unsigned freeMask, double start, int track,
                              std::string &err, int translate, const double *profile)
{
  const int nd = eng.ndm();
  for (const GridVel &g : gridVels)
    if (g.name == name) { err = "a gridvel named '" + name + "' exists"; return -1; }
  if (track >= nd) { err = "track axis out of range"; return -1; }
  if (translate >= nd) { err = "translate axis out of range"; return -1; }
  if (track >= 0 && translate >= 0) { err = "track and translate exclude each other"; return -1; }
  if (profile != 0) {
    // WP-232k (D17): the trapezoid needs t1 >= t0 + 2 Tr, Tr >= 0; it replaces `start`
    if (start > -1e299) { err = "profile replaces start (the condition is present from t = 0)"; return -1; }
    if (!(profile[1] >= 0.0) || !(profile[2] >= profile[0] + 2.0 * profile[1])) {
      err = "profile <t0> <Tr> <t1> needs Tr >= 0 and t1 >= t0 + 2 Tr";
      return -1;
    }
  }
  GridVel g;
  g.translate = translate;
  if (profile != 0) {
    g.profiled = true;
    g.pT0 = profile[0];
    g.pTr = profile[1];
    g.pT1 = profile[2];
  }
  g.name = name;
  for (int d = 0; d < 3; d++) {
    g.lo[d] = (d < nd) ? lo[d] : 0.0;
    g.hi[d] = (d < nd) ? hi[d] : 0.0;
    g.v[d] = (d < nd) ? v[d] : 0.0;
  }
  g.freeMask = freeMask;
  g.start = start;
  g.track = track;
  // WP-306 (#1128): a moving box needs a start time. The absent start is the sentinel -1e300,
  // so displacementFactor would be ~1e300 and the box would leave the grid -- or, `track` with
  // v < 0, cover every node below `hi` -- prescribing nothing it says. Refused before push_back,
  // so nothing is registered and the same name can be issued again (both modes, both engines).
  if (g.startless()) {
    err = "translate/track needs `start <t0>` or `profile <t0> <Tr> <t1>`: without them the box"
          " moves by v x 1e300 and prescribes nothing (#1128)";
    return -1;
  }
  if (LADRUNO_MUTATE_MPM != ladruno_mpm::MUT_A_SKIP) {
    err = emptyGridVel(g);               // WP-1435 (R4)
    if (!err.empty()) return -1;
  }
  g.force.assign(nd, 0.0);
  gridVels.push_back(g);
  return 0;
}

int
LadrunoMPMPattern::addGridVelAffine(const std::string &name, const double *lo, const double *hi,
                                    const double *L, const double *ref, std::string &err)
{
  const int nd = eng.ndm();
  const double zero[3] = {0.0, 0.0, 0.0};
  if (addGridVel(name, lo, hi, zero, 0u, -1e300, -1, err) < 0) return -1;
  GridVel &g = gridVels.back();
  g.affine = true;
  for (int k = 0; k < nd * nd; k++) g.L[k] = L[k];
  for (int d = 0; d < nd; d++) g.ref[d] = (ref != 0) ? ref[d] : 0.0;
  return 0;
}

int
LadrunoMPMPattern::setGridVelAffine(const std::string &name, const double *L, std::string &err)
{
  const int nd = eng.ndm();
  for (GridVel &g : gridVels)
    if (g.name == name) {
      if (!g.affine) { err = "gridvel '" + name + "' is not affine"; return -1; }
      for (int k = 0; k < nd * nd; k++) g.L[k] = L[k];
      return 0;
    }
  err = "no gridvel named '" + name + "'";
  return -1;
}

void
LadrunoMPMPattern::mpmTrialRefused(int p)
{
  if (firstTrialRefuserA < 0) firstTrialRefuserA = p;
}

int
LadrunoMPMPattern::condForce(const std::string &name, std::vector<double> &out, std::string &err)
{
  if (theMode == MODE_EXPLICIT) {   // WP-232k (D18): mode F prescribes, it does not sum
    err = "condForce is mode A's (the explicit engine does not sum the gridvel's force)";
    return -1;
  }
  for (const GridVel &g : gridVels)
    if (g.name == name) { out = g.force; return 0; }
  err = "no gridvel named '" + name + "'";
  return -1;
}

int
LadrunoMPMPattern::addPointForce(int body, const double *lo, const double *hi, const double *f,
                                 std::string &err)
{
  if (stepped) { err = "pforce is an initial condition: before the first step (`mpm reset` first)"; return -1; }
  err = noSuchBody(body);                // WP-1435 (R5)
  if (!err.empty()) return -1;
  const int nd = eng.ndm(), N = eng.P.size();
  std::vector<int> held;
  for (int p = 0; p < N; p++) {
    if (eng.P.body[p] != body) continue;
    bool in = true;
    for (int d = 0; d < nd; d++) in = in && eng.P.x[nd * p + d] >= lo[d] && eng.P.x[nd * p + d] <= hi[d];
    if (in) held.push_back(p);
  }
  if (held.empty()) {                    // WP-1435 (R1): the box is read here, once, so nothing moves into it
    err = "the " + boxText(lo, hi, nd) + " holds the centre of no particle of body " + std::to_string(body) +
          ", so the force would load nothing";
    return -1;
  }
  if ((int)pforce.size() != nd * N) pforce.resize(nd * N, 0.0);
  for (int p : held)
    for (int d = 0; d < nd; d++) pforce[nd * p + d] += f[d];
  return (int)held.size();
}

// ---------------------------------------------------------------------------
//  Admission (interface §4)
// ---------------------------------------------------------------------------
// WP-1435 (R2): both mode-A drivers come here. The matrix-free one had its own shorter list and
// ignored what the list lacked. It integrates by itself, so it reads less of the user's analysis:
// of the objects, only a Newmark's (gamma, beta).
int
LadrunoMPMPattern::admitAnalysis(unsigned drv, const LadrunoMPMAnalysisRefs &A, std::string &err)
{
  const bool assembled = (drv & (DRV_A | DRV_AQ)) != 0u;
  if (!assembled) {
    // WP-232n (tests/mpm_seam_interface.md §4.2, wall 2): the matrix-free step moves no FE node. The
    // check at the end of this function is narrower: the assembled step admits a free FE DOF. A seam
    // row is settingsAdmission's
    std::string which;
    if (this->domainHasFreeDOF(which)) {
      err = "matrixFree implicit mode has no FE-MPM seam (free FE DOF: " + which +
            "); use default direct mode A for coupled FE-MPM.";
      return -1;
    }
    TransientIntegrator *ti = (A.ta != 0 && A.ta->getIntegrator() != 0) ? A.ta->getIntegrator() : A.ti;
    if (theMode == MODE_IMPLICIT && ti != 0 && ti->getClassTag() != INTEGRATOR_TAGS_Newmark) {
      err = "transient integrator class tag " + std::to_string(ti->getClassTag()) +
            " is not supported in matrix-free mode (only Newmark is; use the assembled mode A for HHT"
            " / GeneralizedAlpha)";
      return -1;
    }
  } else if (!A.bridged) {
    err = "this engine has no analysis bridge for mode A";
    return -1;
  }
  if (assembled && theMode == MODE_IMPLICIT) {
    if (A.ta == 0) {
      err = "mode implicit needs a transient analysis: build `analysis Transient` (Newmark, HHT or"
            " GeneralizedAlpha) first";
      return -1;
    }
    if (dynamic_cast<VariableTimeStepDirectIntegrationAnalysis *>(A.ta) != 0) {
      err = "VariableTransient is refused in mode A: the driver owns the step size (ADR 232 §5.1)";
      return -1;
    }
    if (dynamic_cast<PFEMAnalysis *>(A.ta) != 0) {
      err = "a PFEM analysis is refused in mode A";
      return -1;
    }
    TransientIntegrator *ti = A.ta->getIntegrator();
    if (ti == 0) { err = "the transient analysis has no integrator"; return -1; }
    const int tag = ti->getClassTag();
    if (tag == INTEGRATOR_TAGS_LadrunoHHT || tag == INTEGRATOR_TAGS_LadrunoGeneralizedAlpha) {
      err = std::string(tag == INTEGRATOR_TAGS_LadrunoHHT ? "LadrunoHHT (33013)" : "LadrunoGeneralizedAlpha (33014)") +
            " stays refused in mode A until a test admits it (ADR 232 §5.3)";
      return -1;
    }
    if (tag != INTEGRATOR_TAGS_Newmark && tag != INTEGRATOR_TAGS_HHT &&
        tag != INTEGRATOR_TAGS_GeneralizedAlpha) {
      err = "transient integrator class tag " + std::to_string(tag) + " is refused in mode A: only"
            " Newmark, HHT and GeneralizedAlpha re-seed from the committed nodal state in"
            " domainChanged() (ADR 232 §5.3, W1)";
      return -1;
    }
  } else if (assembled) {
    if (A.sa == 0) {
      err = "mode quasiStatic needs a static analysis: build `analysis Static` with `integrator"
            " LoadControl` first";
      return -1;
    }
    const int tag = (A.si != 0) ? A.si->getClassTag() : -1;
    if (tag == INTEGRATOR_TAGS_DisplacementControl) {
      // WP-232n (tests/mpm_seam_interface.md §4.2, N-K5): an FE node may be driven; never a grid
      // node, and never with a gridvel that moves (the Domain time is the solved load factor)
      const int dcNode = static_cast<DisplacementControl *>(A.si)->ladrunoGetNode();
      if (this->isGridNode(dcNode)) {
        err = "DisplacementControl on grid node " + std::to_string(dcNode) + " is refused: never on a"
              " grid node (ADR 232 §5.3); drive an FE node";
        return -1;
      }
      for (const GridVel &g : gridVels) {
        bool moves = g.start > -1e299 || g.track >= 0 || g.translate >= 0 || g.profiled || g.affine;
        for (int d = 0; d < eng.ndm(); d++)
          if (!(g.freeMask & (1u << d)) && g.v[d] != 0.0) moves = true;
        if (moves) {
          err = "DisplacementControl with gridvel '" + g.name + "' is refused: under DisplacementControl"
                " the Domain time is the solved load factor, so a velocity-prescribed grid condition has"
                " no Δt";
          return -1;
        }
      }
    } else if (tag == INTEGRATOR_TAGS_ArcLength || tag == INTEGRATOR_TAGS_ArcLength1 ||
        tag == INTEGRATOR_TAGS_LadrunoArcLength) {
      err = "arc-length is out of scope in mode A (ADR 232 §5.3)";
      return -1;
    }
    if (tag != INTEGRATOR_TAGS_LoadControl && tag != INTEGRATOR_TAGS_DisplacementControl) {
      err = "static integrator class tag " + std::to_string(tag) + " is refused in mode A: it admits"
            " LoadControl and, on an FE node, DisplacementControl (ADR 232 §5.3, 232n N-K5)";
      return -1;
    }
  }
  // a prescribed (non-zero) velocity needs a handler that enforces it
  bool nonHomog = false;
  for (const GridVel &g : gridVels)
    for (int d = 0; d < eng.ndm(); d++)
      if (!(g.freeMask & (1u << d)) && (g.v[d] != 0.0 || g.affine)) nonHomog = true;   // WP-232k: affine
  if (assembled && nonHomog && A.handler != 0 && A.handler->getClassTag() == HANDLER_TAG_PlainHandler) {
    err = "a prescribed-velocity gridvel needs `constraints Transformation`, `Auto`, `Penalty` or `Lagrange`:"
          " the Plain handler assumes every constraint homogeneous (PlainHandler.cpp:92)";
    return -1;
  }
  for (LadrunoMPMPoint *e : eles)
    if (e != 0 && e->refusedRayleigh()) {
      err = "betaK0 / betaKc Rayleigh damping is refused on particle elements: they name a stiffness"
            " of an earlier support (ADR 232 §6 amendment 232f); use `mpm rayleigh <alphaM> <betaK>`";
      return -1;
    }
  // WP-232n (tests/mpm_seam_interface.md §4.2): a tie row with a two-phase body, a non-default
  // empty-node treatment, a plate or a traction. Before the settings table, which refuses a two-phase
  // body in mode quasiStatic with words of its own
  if (assembled) {
    const std::string why = seamAdmission(A);
    if (!why.empty()) { err = why; return -1; }
  }
  err = settingsAdmission(drv);          // WP-1435 (LadrunoMPMAdmission.cpp)
  if (!err.empty()) return -1;
  // WP-232k (D10): no particle may take SANISAND's lazy flip without Elastic2Plastic
  {
    const std::string why = stageGuard();
    if (!why.empty()) { err = why; return -1; }
  }
  // WP-320 (section 2): setParameter can move a material out of the admitted parameters
  {
    const std::string why = openingGuard();
    if (!why.empty()) { err = why; return -1; }
  }
  // WP-232l (tests/mpm_twophase_interface.md P7): two-phase bodies and plates
  {
    const std::string why = twoPhaseAdmission(A);
    if (!why.empty()) { err = why; return -1; }
  }
  // WP-232j (K3, amendment 5): the F-bar tangent is unsymmetric even for elastic
  // materials (J10); a symmetric-storage system would solve a different matrix.
  // WP-232k (D15): so are SANISAND's and HS's unless -implex freezes an isotropic
  // elastic operator (LadrunoHS::implexTangentIsSymmetric; ladrunoImplexFreezeTangent).
  // WP-268: HSsmall's -implex tangent carries dG_sec/deps and is unsymmetric: refused too.
  // #1509: and DruckerPrager's with rhoBar different from rho. So the first message below can offer
  // `mpm tangent reduced` without a condition: it is reached only when no particle's tangent is unsymmetric.
  const std::string unsymSoil = unsymmetricSoil();
  // WP-232l (P7 (1)): a two-phase body's [K, -Q; 0, H] with Q^T in the damping is unsymmetric
  const bool twoPh = anyTwoPhase();
  // WP-320 (3.6): the closing tangent of a DruckerPrager point has the term - (g_n / v^2) (Cm e) (x) 1
  const bool openDP = eng.par.opening && anyDruckerPrager();
  // WP-318 (section 2.6): so is the exact tangent of the hypo kinematics, whatever the material
  const bool older = eng.par.antiLocking || !unsymSoil.empty() || twoPh || openDP;
  const bool exactHypo = tangentFull && eng.par.smallKin == 0;
  if (assembled && (older || exactHypo) && A.soe != 0) {
    const int t = A.soe->getClassTag();
    // C3: every symmetric-storage SOE class (classTags.h), and the two whose symmetry is a
    // matType option (PARDISO -matType / -sym, MUMPS -matrixType 1|2), read by the bridges
    const bool solverSym = (t == LinSOE_TAGS_PARDISOGenLinSOE || t == LinSOE_TAGS_MumpsSOE ||
                            t == LinSOE_TAGS_MumpsParallelSOE) && A.pardisoMatType > 0;
    const bool sym = t == LinSOE_TAGS_BandSPDLinSOE || t == LinSOE_TAGS_ProfileSPDLinSOE ||
                     t == LinSOE_TAGS_SymSparseLinSOE || t == LinSOE_TAGS_ProfileSPDLinSOEGather ||
                     t == LinSOE_TAGS_DistributedBandSPDLinSOE ||
                     t == LinSOE_TAGS_DistributedProfileSPDLinSOE ||
                     t == LinSOE_TAGS_SProfileSPDLinSOE || solverSym;
    if (sym && !older) {        // WP-318: `mpm tangent reduced` lifts this reason only, so it comes last
      err = "`mpm tangent full` (the default) under `mpm kinematics hypo` makes the particle tangent"
            " unsymmetric in general: the symmetric-storage system (class tag " + std::to_string(t) +
            (solverSym ? ", a symmetric matrix type" : "") +
            ") is refused; use an unsymmetric one: UmfPack, SparseGEN, FullGeneral or"
            " `system Pardiso` (matType 0), or `mpm tangent reduced` (the matrix used before WP-318; the"
            " converged answer is the same for the same accepted steps, see `mpm info dtHistory`)";
      return -1;
    }
    if (sym) {
      err = std::string(openDP ? "`mpm opening closed` (the closing step of DruckerPrager)"
                      : twoPh ? "a two-phase body ([K, -Q; 0, H] with Q^T in the damping, ADR-71 §3.2)"
                              : (eng.par.antiLocking ? "`mpm antiLocking fbar`" : unsymSoil.c_str())) +
            " makes the particle tangent unsymmetric in general: the"
            " symmetric-storage system (class tag " + std::to_string(t) +
            (solverSym ? ", a symmetric matrix type" : "") +
            ") is refused; use an unsymmetric one: UmfPack, SparseGEN, FullGeneral or"
            " `system Pardiso` (matType 0)";
      return -1;
    }
  }
  // WP-232n (§4.2, N-K5): free FE DOFs are admitted in mode A, checked per step (N-K4, §4.3),
  // on the single-phase step path. The general path (a two-phase body, a plate) has no seam and
  // keeps the phase-1 refusal. A traction is on the single-phase path since #1614; it stays refused
  // here because no test holds the seam with a traction.
  std::string which;
  if ((anyTwoPhase() || anyPlate() || !tractions.empty()) && this->domainHasFreeDOF(which)) {
    err = "the Domain has a free FE DOF (" + which + "); the FE-MPM seam (232n) runs on the"
          " single-phase path only, and no test holds it with a traction: a two-phase body, a plate or a"
          " traction with free FE DOFs is refused";
    return -1;
  }
  return 0;
}

// ---------------------------------------------------------------------------
//  Lifecycle of the grid nodes, elements and SPs
// ---------------------------------------------------------------------------
void
LadrunoMPMPattern::removeHostSPs(void)
{
  for (int t : hostSPTags) {
    SP_Constraint *sp = this->removeSP_Constraint(t);
    delete sp;
  }
  hostSPTags.clear();
  lastSpec.clear();
}

void
LadrunoMPMPattern::retireNode(long ext)
{
  auto it = liveTag.find(ext);
  if (it == liveTag.end()) return;
  Domain *dom = this->getDomain();
  if (dom != 0) {
    Node *n = dom->removeNode(it->second);
    delete n;
  }
  liveTags.erase(it->second);
  liveTag.erase(it);
}

// Mode A torn down: SPs, elements (materials back to the host), grid nodes.
// `mpm reset` and the destructor (`remove loadPattern`). Under `wipe` the
// Domain's containers are already empty: every lookup misses and nothing is
// touched twice.
void
LadrunoMPMPattern::teardownModeA(void)
{
  Domain *dom = this->getDomain();
  removeHostSPs();
  const int nOld = (int)eles.size();
  for (int p = 0; p < (int)eles.size(); p++) {
    LadrunoMPMPoint *e = eles[p];
    if (e == 0) continue;
    if (dom != 0 && dom->getElement(e->getTag()) == e) dom->removeElement(e->getTag());
    if (p < (int)mats.size()) mats[p] = e->releaseMaterial();
    matOwnedByEle[p] = 0;
    e->setLink(std::shared_ptr<LadrunoMPMHostLink>());
    delete e;
  }
  eles.clear();
  std::vector<long> exts;
  for (const auto &kv : liveTag) exts.push_back(kv.first);
  for (long x : exts) retireNode(x);
  retirePlates();                         // WP-232l (P10)
  tractionLoads.clear();
  // WP-249 (#1106 item 2): the process-wide failDump switch never outlives the host's mode-A
  // state (`mpm reset`, `remove loadPattern`, `wipe` all come here); analyzeImplicit re-asserts
  // it from this host's own setting
  LadrunoMPMPoint::diagnose = false;
  seamTeardown(true);                     // WP-232n: the tie elements, rows un-born (§1.2)
  if (nOld > 0) eleBase += nOld;          // a removed element's tag is not reused either
  if (seamEleNext > eleBase) eleBase = seamEleNext;   // WP-232n: nor a seam tag (§2.10, W5)
  if (dom != 0) dom->domainChange();
}

// #1512. The analysis (StaticAnalysis, DirectIntegrationAnalysis) keeps the Domain's stamp and rebuilds its
// DOF_Groups and FE_Elements when that number differs. A restore makes every node and element anew and sets the
// stamp back to the saved number. One step after the save the analysis holds saved + 1; the first step after the
// restore raises the Domain to saved + 1 again, the analysis sees no change, and it writes to nodes that were
// deleted. So the number is compared here, and raised once more when it says "no change" after one. It never says
// so in a run without a restore, whose stamps are the same as before.
void
LadrunoMPMPattern::freshDomainStamp(int analysisStamp)
{
  Domain *dom = this->getDomain();
  const bool changed = dom->getDomainChangeFlag() || restoredSinceStep;
  restoredSinceStep = false;
  if (dom->hasDomainChanged() == analysisStamp && changed) dom->domainChange();
}

// ---------------------------------------------------------------------------
//  #1510: a debug hook on a matrix-free host
// ---------------------------------------------------------------------------
namespace {
// The trial state included: a hook sets trial strains, and revertToLastCommit does not bring the trial stress back in
// every material (DruckerPrager), where `mpm particleData sigZZ` and `mpm stage` would read it. getCopy() copies
// the state of every admitted material but LadrunoJ2, which gives a virgin one; its members hold no pointer.
NDMaterial *exactCopy(NDMaterial *m)
{
  if (m->getClassTag() == ND_TAG_LadrunoJ2) return new LadrunoJ2(*static_cast<const LadrunoJ2 *>(m));
  return m->getCopy();
}
}  // namespace

LadrunoMPMPattern::HookVisit::HookVisit(LadrunoMPMPattern &host)
  : h(host), active(host.theMode != MODE_EXPLICIT && host.useMatrixFree && host.eles.empty())
{
  if (!active) return;
  stamp = h.getDomain()->hasDomainChanged();
  matOwnedByEle = h.matOwnedByEle;
  gridVels = h.gridVels;
  alPend = h.alPend;
  piC = h.piC;
  pendPiPerp = h.pendPiPerp;
  pendPiC = h.pendPiC;
  seamTallyRec = h.seamTallyRec;
  tractionLoads = h.tractionLoads;
  basesSet = h.basesSet;
  pendValid = h.pendValid;
  pendFirst = h.pendFirst;
  seamRefusedFlag = h.seamRefusedFlag;
  diagnose = LadrunoMPMPoint::diagnose;
  nodeBase = h.nodeBase;
  nextNodeTag = h.nextNodeTag;
  eleBase = h.eleBase;
  seamEleNext = h.seamEleNext;
  seamFreeInside = h.seamFreeInside;
  seamSupportChanged = h.seamSupportChanged;
  nDomainChanges = h.nDomainChanges;
  nConnChanges = h.nConnChanges;
  nSeamRefusals = h.nSeamRefusals;
  stepT0 = h.stepT0;
  own.swap(h.mats);
  copied = (int)own.size() == h.eng.P.size();
  h.mats.assign(own.size(), (NDMaterial *)0);
  for (size_t p = 0; p < own.size() && copied; p++) {
    if (own[p] != 0) h.mats[p] = exactCopy(own[p]);
    copied = h.mats[p] != 0;
  }
}

bool
LadrunoMPMPattern::HookVisit::ready(std::string &err) const
{
  if (active && !copied) err = "the particle materials are not available, or one cannot be copied";
  return !active || copied;
}

LadrunoMPMPattern::HookVisit::~HookVisit()
{
  if (!active) return;
  Domain *dom = h.getDomain();
  h.teardownModeA();                        // the copies come back from the elements
  for (NDMaterial *m : h.mats) delete m;
  h.mats.swap(own);
  h.matOwnedByEle.swap(matOwnedByEle);
  h.gridVels.swap(gridVels);
  h.alPend.swap(alPend);
  h.piC.swap(piC);
  h.pendPiPerp.swap(pendPiPerp);
  h.pendPiC.swap(pendPiC);
  h.seamTallyRec.swap(seamTallyRec);
  h.tractionLoads.swap(tractionLoads);
  h.basesSet = basesSet;
  h.pendValid = pendValid;
  h.pendFirst = pendFirst;
  h.seamRefusedFlag = seamRefusedFlag;
  LadrunoMPMPoint::diagnose = diagnose;
  h.nodeBase = nodeBase;
  h.nextNodeTag = nextNodeTag;              // no one saw the tags of the hook's nodes and elements
  h.eleBase = eleBase;
  h.seamEleNext = seamEleNext;
  h.seamFreeInside = seamFreeInside;
  h.seamSupportChanged = seamSupportChanged;
  h.nDomainChanges = nDomainChanges;
  h.nConnChanges = nConnChanges;
  h.nSeamRefusals = nSeamRefusals;
  h.stepT0 = stepT0;
  // The Domain is the one it was, so its stamp is too: a restore without `wipe` then still reaches the live objects
  // and keeps the recorders and Parameters. Not when the analysis linked itself to the hook's nodes: it must look again.
  if (putStampBack) {
    dom->hasDomainChanged();
    dom->setDomainChangeStamp(stamp);
  }
}

int
LadrunoMPMPattern::createElements(std::string &err)
{
  Domain *dom = this->getDomain();
  const int N = eng.P.size();
  if (!basesSet) {
    int maxE = 0, maxN = 0;
    ElementIter &ei = dom->getElements();
    Element *e;
    while ((e = ei()) != 0) maxE = std::max(maxE, e->getTag());
    NodeIter &ni = dom->getNodes();
    Node *n;
    while ((n = ni()) != 0) maxN = std::max(maxN, n->getTag());
    eleBase = maxE + 1;
    nodeBase = nextNodeTag = std::max(nextNodeTag, maxN + 1);
    basesSet = true;
  }
  if ((long)eleBase + N > INT_MAX) { err = "particle element tags would overflow int"; return -1; }
  eles.assign(N, (LadrunoMPMPoint *)0);
  matOwnedByEle.assign(N, 0);
  for (int p = 0; p < N; p++) {
    if (mats[p] == 0) { err = "internal: particle " + std::to_string(p) + " has no material"; return -1; }
    LadrunoMPMPoint *e = new LadrunoMPMPoint(eleBase + p, p, this->getTag(), eng.ndm(), mats[p]);
    matOwnedByEle[p] = 1;              // the element owns it now; mats[p] stays a view
    e->setLink(link);
    eles[p] = e;
  }
  return 0;
}

// After a database restore: the elements are in the Domain, the host is new.
int
LadrunoMPMPattern::relinkElements(std::string &err)
{
  Domain *dom = this->getDomain();
  const int N = eng.P.size();
  eles.assign(N, (LadrunoMPMPoint *)0);
  matOwnedByEle.assign(N, 0);
  mats.assign(N, (NDMaterial *)0);
  for (int p = 0; p < N; p++) {
    LadrunoMPMPoint *e = dynamic_cast<LadrunoMPMPoint *>(dom->getElement(eleBase + p));
    if (e == 0 || e->particle() != p || e->hostTag() != this->getTag()) {
      err = "restore: particle element " + std::to_string(eleBase + p) + " is missing or not this"
            " host's (the Domain was changed after the restore)";
      return -1;
    }
    e->setLink(link);
    eles[p] = e;
    mats[p] = e->material();
    matOwnedByEle[p] = 1;
  }
  if (seamRelink(err) < 0) return -1;     // WP-232n (§5.2)
  // review item 3: a version 2 / 3 pack carries no stage record; with soil particles the run
  // would continue on a wrong class-wide SANISAND flag and lose AMEND A1's HS stages. Refused
  // every time (elementsRestored stays set, so the next call checks again).
  if (restoredPackVersion != 0 && restoredPackVersion < 4 && anySoil()) {
    err = "restore: the restart pack is version " + std::to_string(restoredPackVersion) +
          " (no stage record) and the particles carry LadrunoSANISAND / LadrunoHS: refused (a"
          " soil restart needs version 4)";
    return -1;
  }
  if (restoreOpenings(err) < 0) return -1;            // WP-320 (section 7)
  elementsRestored = false;
  return 0;
}

// #1457 repaired the sign of DruckerPrager's kinematic hardening. On `ladruno` it came with version 11, so
// an older pack brings back stresses that went the wrong way, and the run cannot go on from them. Called
// in recvSelfBody (mode F, matrix-free), and in assembled mode A where the restored state is used: the first step,
// `mpm debug assemble`, a new save. `mpm reset` clears the version first, so it says nothing.
void
LadrunoMPMPattern::warnOldBackStress(void) const
{
  if (restoredPackVersion == 0 || restoredPackVersion >= 11) return;
  int n = 0, tag = 0;
  for (NDMaterial *m : mats)
    if (m != 0 && isDruckerPragerTag(m->getClassTag()) &&
        static_cast<const DruckerPrager *>(m)->ladrunoKinematicModulus() != 0.0 && n++ == 0)
      tag = m->getTag();
  if (n == 0) return;
  opserr << "WARNING mpm restart pack -- version " << restoredPackVersion << " is older than 11 and carries "
         << n << " DruckerPrager particle(s) with kinematic hardening (H not 0, theta < 1; material " << tag
         << "): the build that wrote it moved their back stress the wrong way (#1457). Where they have"
            " yielded, this run goes on from a wrong state, and its result is neither the old one nor the"
            " right one: run it again from the start\n";
}

// ---------------------------------------------------------------------------
//  WP-232k (tests/mpm_soil_interface.md D17): the gridvel's time functions, shared by
//  mode A (prepareStep) and mode F (buildPrescribed). Without `profile` they are the
//  232f semantics bit for bit: absent before `start`, velocity v, `track` moving the
//  lower bound by v max(t - start, 0). With `profile t0 Tr t1` the condition is present
//  from t = 0 with velocity v phi(t), phi the trapezoid (0 before t0, a linear ramp over
//  Tr, 1, a linear ramp down ending at t1, 0 after); the box moves by v Phi(t), Phi = the
//  integral of phi, and a step [t, t + h] prescribes the exact mean v (Phi(t+h) - Phi(t))/h.
// ---------------------------------------------------------------------------
namespace {
double profilePhi(double t0, double tr, double t1, double t)
{
  if (t <= t0 || t >= t1) return 0.0;
  if (tr > 0.0 && t < t0 + tr) return (t - t0) / tr;
  if (tr > 0.0 && t > t1 - tr) return (t1 - t) / tr;
  return 1.0;
}
double profileIntegral(double t0, double tr, double t1, double t)
{
  const double full = (t1 - t0) - tr;                 // the integral over [t0, t1]
  if (t <= t0) return 0.0;
  if (t >= t1) return full;
  if (tr > 0.0 && t < t0 + tr) return 0.5 * (t - t0) * (t - t0) / tr;
  if (tr > 0.0 && t > t1 - tr) return full - 0.5 * (t1 - t) * (t1 - t) / tr;
  return 0.5 * tr + (t - t0 - tr);
}
}  // namespace

bool
LadrunoMPMPattern::GridVel::presentAt(double t) const
{
  if (profiled) return true;
  return !(t < start - 1e-12 * std::max(1.0, std::fabs(start)));
}

// WP-306 (#1128): `track` or `translate` with neither `profile` nor `start` (the absent start is
// cmdGridVel's sentinel -1e300), on an axis that actually moves: the axis component is prescribed
// (not `free`) and non-zero. A box whose moving component is 0 or free never moves (0 x 1e300 =
// 0), so it was exact before and stays accepted. An affine box ignores start (its v is
// L (x - ref)), so it is never startless. Mutant GVSTARTLESS (code 11) makes it false, so both
// refusals go quiet.
bool
LadrunoMPMPattern::GridVel::startless() const
{
  if (LADRUNO_MUTATE_MPM == ladruno_mpm::MUT_GV_STARTLESS) return false;   // WP-306 (#1128) H5
  const int axis = (track >= 0) ? track : translate;
  if (axis < 0 || axis > 2 || profiled || affine || start > -1e299) return false;
  return !(freeMask & (1u << axis)) && v[axis] != 0.0;
}

// WP-1435 (R4)
bool
LadrunoMPMPattern::GridVel::timed() const
{
  return start > -1e299 || track >= 0 || translate >= 0 || profiled;
}

// WP-306 (#1128): only a restored record can hold a startless gridvel (addGridVel refuses one),
// i.e. a pack written before WP-306. `mpm analyze` refuses it with this message, naming it.
std::string
LadrunoMPMPattern::startlessGridVel(void) const
{
  for (const GridVel &g : gridVels)
    if (g.startless())
      return "gridvel '" + g.name + "' has " + (g.track >= 0 ? "track" : "translate") +
             " without `start` or `profile` (a restart pack written before WP-306): the box would"
             " move by v x 1e300 and prescribe nothing (#1128); re-issue the model with"
             " `start <t0>` or `profile <t0> <Tr> <t1>`";
  return std::string();
}

double
LadrunoMPMPattern::GridVel::displacementFactor(double t) const
{
  if (profiled) return profileIntegral(pT0, pTr, pT1, t);
  return std::max(t - start, 0.0);
}

double
LadrunoMPMPattern::GridVel::stepFactor(double t, double h) const
{
  if (!profiled) return 1.0;
  if (!(h > 0.0)) return profilePhi(pT0, pTr, pT1, t);
  return (profileIntegral(pT0, pTr, pT1, t + h) - profileIntegral(pT0, pTr, pT1, t)) / h;
}

double
LadrunoMPMPattern::GridVel::valueAt(int a, const double *c, int nd, double fac) const
{
  if (affine) {                                     // WP-232k (S1)
    double s = 0.0;
    for (int b = 0; b < nd; b++) s += L[a * nd + b] * (c[b] - ref[b]);
    return s;
  }
  return profiled ? v[a] * fac : v[a];
}

void
LadrunoMPMPattern::GridVel::boxAt(double t, double lo_[3], double hi_[3]) const
{
  for (int d = 0; d < 3; d++) { lo_[d] = lo[d]; hi_[d] = hi[d]; }
  if (track >= 0) lo_[track] += v[track] * displacementFactor(t);
  if (translate >= 0) {
    const double s = v[translate] * displacementFactor(t);
    lo_[translate] += s;
    hi_[translate] += s;
  }
}

int
LadrunoMPMPattern::prepareStep(double hStep, std::string &err)
{
  // WP-232l (tests/mpm_twophase_interface.md P4, P9, P10): a two-phase epoch and a plate take the
  // general path. A traction is nodal forces only and stays here, with the F-bar (#1614)
  if (anyTwoPhase() || anyPlate()) return prepareStepUP(hStep, err);
  Domain *dom = this->getDomain();
  ladruno_mpm::Particles &P = eng.P;
  const ladruno_mpm::Grid &G = eng.grid;
  const int N = P.size(), nd = eng.ndm();
  const double t = dom->getCurrentTime();

  // WP-232g (M0b): the host's preparation, split into phases (profiler scopes only).
  OPS_PROFILE_SCOPE("mpm.a.prepare");
  MPM_PHASE_BEGIN(ph, "mpm.a.support");      // supports, nodal mass, active set
  // ---- supports at the committed positions --------------------------------------
  std::vector<long> supStart(1, 0), node;
  std::vector<double> Sv, dSv;
  // WP-232i (tests/mpm_bspline_interface.md B8): on a B-spline grid the support is
  // folded (the ghosts behind a `fix` face are images, never Domain nodes): Sv, dSv
  // then hold the unsigned weight W and grad W, Sc, dSc the per-component S' and
  // grad S' (nd, nd x nd per entry); oddP[p] marks a particle with a sign -1, which
  // takes the per-component path in its element. GIMP and linear: unchanged.
  const bool bspl = ladruno_mpm::isBSpline(eng.par.basis);
  std::vector<double> Sc, dSc;
  std::vector<char> oddP(N, 0);
  for (int p = 0; p < N; p++) {
    if (bspl) {
      oddP[p] = ladruno_mpm::foldedSupport(G, eng.par.basis, eng.fc, &P.x[nd * p], &P.lp[nd * p],
                                           node, Sv, dSv, Sc, dSc) ? 1 : 0;
    } else {
      ladruno_mpm::particleSupport(G, eng.par.basis, &P.x[nd * p], &P.lp[nd * p], node, Sv, dSv);
    }
    supStart.push_back((long)node.size());
  }
  // WP-318 (section 3): node I is active when 2^k Sum_p S_Ip > c_m, coded as the sum of S_Ip m_max
  // against c_m m_max (cutoffParticleMass)
  std::map<long, double> mass;        // ordered: deterministic node creation
  double mmax = 0.0;
  for (int p = 0; p < N; p++) mmax = std::max(mmax, P.m[p]);
  for (int p = 0; p < N; p++) {
    const double mc = ladruno_mpm::cutoffParticleMass(P.m[p], mmax);
    for (long k = supStart[p]; k < supStart[p + 1]; k++) mass[node[k]] += Sv[k] * mc;
  }
  const double mcut = modeAMassCutoff() * mmax;
  std::map<long, double> heavy;       // mutant MCUTLOCAL only: the heaviest particle in reach
  if (LADRUNO_MUTATE_MPM == ladruno_mpm::MUT_MCUTLOCAL)
    for (int p = 0; p < N; p++)
      for (long k = supStart[p]; k < supStart[p + 1]; k++)
        heavy[node[k]] = std::max(heavy[node[k]], P.m[p]);
  const bool ghost = ghostGamma >= 0.0;
  std::vector<char> keep(node.size(), 0), inact(node.size(), 0);
  std::set<long> want;
  for (int p = 0; p < N; p++) {
    int nk = 0;
    for (long k = supStart[p]; k < supStart[p + 1]; k++) {
      // critic A1: a face-layer node of a `fix` face is tested with the mass of the body
      // plus its reflections (x 2^k); GIMP and linear unchanged
      const double mc = (LADRUNO_MUTATE_MPM == ladruno_mpm::MUT_MCUTLOCAL)
                            ? modeAMassCutoff() * heavy[node[k]] : mcut;
      const bool act = ladruno_mpm::imageCutoffMass(G, eng.par.basis, eng.fc, node[k],
                                                    mass[node[k]]) > mc;
      if (act || ghost) {
        keep[k] = 1;
        inact[k] = act ? 0 : 1;
        want.insert(node[k]);
        nk++;
      }
    }
    if (nk == 0) {
      err = "particle " + std::to_string((long long)P.id[p]) + " has no active support node (the"
            " summed weights are below the cutoff everywhere); refused (W15: a zero-DOF element)";
      return -1;
    }
    // `mpm emptyNodes renormalize` (WP-232f round 2, proposed amendment to D2.3): the
    // excluded nodes are dropped AND the kept S, ∇S are renormalised to a partition
    // of unity -- S' = S / ΣS, ∇S' = (∇S − S' Σ∇S) / ΣS over the kept nodes -- so an
    // excluded node is absent, not held at zero increment (no anchoring of the surface).
    if (ghostGamma == EMPTY_RENORMALIZE) {
      double sum = 0.0, gsum[3] = {0.0, 0.0, 0.0};
      for (long k = supStart[p]; k < supStart[p + 1]; k++)
        if (keep[k]) {
          sum += Sv[k];
          for (int a = 0; a < nd; a++) gsum[a] += dSv[nd * k + a];
        }
      if (sum > 0.0)
        for (long k = supStart[p]; k < supStart[p + 1]; k++)
          if (keep[k]) {
            Sv[k] /= sum;
            for (int a = 0; a < nd; a++) dSv[nd * k + a] = (dSv[nd * k + a] - Sv[k] * gsum[a]) / sum;
            if (bspl)            // B9: every component scaled alike, by the unsigned sums
              for (int c = 0; c < nd; c++) {
                double &sc = Sc[nd * k + c];
                sc /= sum;
                for (int a = 0; a < nd; a++)
                  dSc[(nd * k + c) * nd + a] = (dSc[(nd * k + c) * nd + a] - sc * gsum[a]) / sum;
              }
          }
    }
  }

  // WP-232n (tests/mpm_seam_interface.md §3 steps 2-3): the seam supports and the N-K4
  // checks, before any grid node is retired, so a refusal changes nothing
  MPM_PHASE_NEXT(ph, "mpm.a.seam");
  if (seamSupports(mass, mmax, err) < 0) return -1;

  MPM_PHASE_NEXT(ph, "mpm.a.sp");            // WP-232g: the grid conditions' spec
  {
    const std::string why = gridvelGhostConflict(t);   // AMEND A5: a moving box, checked each step
    if (!why.empty()) { err = why; return -1; }
  }
  // ---- the grid conditions, in lattice terms ------------------------------------------
  std::map<std::pair<long, int>, std::pair<double, bool>> spec;   // (ext,dof) -> (valueR, constant)
  std::vector<std::vector<long>> gvExt(gridVels.size());
  const double tol = 1e-9 * G.h;
  for (long x : want) {
    int ijk[3];
    G.extIJK(x, ijk);
    for (int f = 0; f < 2 * nd; f++) {
      const int d = f / 2;
      const bool on = (f % 2 == 0) ? ijk[d] <= 0 : ijk[d] >= G.n[d];
      if (!on || eng.fc.fixMask[f] == 0u) continue;
      for (int a = 0; a < nd; a++)
        if (eng.fc.fixMask[f] & (1u << a)) spec[std::make_pair(x, a)] = std::make_pair(0.0, true);
    }
  }
  for (size_t gi = 0; gi < gridVels.size(); gi++) {
    const GridVel &gv = gridVels[gi];
    if (!gv.presentAt(t)) continue;                 // absent before start (not with a profile)
    double lo[3], hi[3];
    gv.boxAt(t, lo, hi);                            // WP-232k (D17): track / translate
    const double fac = gv.stepFactor(t, hStep);     // WP-232k (D17): 1 without a profile
    int r0[3] = {0, 0, 0}, r1[3] = {0, 0, 0};       // #1669: the nodes of the box on a tied axis
    for (int d = 0; d < nd; d++)
      if (G.isTied(d)) ladruno_mpm::tiedBoxNodes(G, d, lo[d], hi[d], tol, r0[d], r1[d]);
    for (long x : want) {
      int ijk[3];
      G.extIJK(x, ijk);
      bool in = true;
      for (int d = 0; d < nd; d++) {
        if (G.isTied(d)) {
          in = in && G.inRing(d, ijk[d], r0[d], r1[d]);
          continue;
        }
        const double c = G.x0[d] + ijk[d] * G.h;
        in = in && c >= lo[d] - tol && c <= hi[d] + tol;
      }
      if (!in) continue;
      gvExt[gi].push_back(x);
      for (int a = 0; a < nd; a++) {
        if (gv.freeMask & (1u << a)) continue;
        double cx[3] = {0, 0, 0};
        for (int d = 0; d < nd; d++) cx[d] = G.x0[d] + ijk[d] * G.h;
        const double val = gv.valueAt(a, cx, nd, fac);
        auto key = std::make_pair(x, a);
        auto it = spec.find(key);
        if (it != spec.end() && it->second.first != val) {
          err = "gridvel '" + gv.name + "' and another condition prescribe different values on one"
                " node component (a malformed case)";
          return -1;
        }
        spec[key] = std::make_pair(val, val == 0.0);
      }
    }
  }
  std::vector<SpecRow> newSpec;
  for (const auto &kv : spec)
    newSpec.push_back(SpecRow{kv.first.first, kv.first.second, kv.second.first, kv.second.second});

  MPM_PHASE_NEXT(ph, "mpm.a.churn");         // WP-232g: grid-node retire / create
  // ---- the node diff -------------------------------------------------------------------
  bool nodeSetChanged = (reseedMode == 1);
  if (!nodeSetChanged) {
    if (want.size() != liveTag.size()) nodeSetChanged = true;
    else
      for (long x : want)
        if (liveTag.find(x) == liveTag.end()) { nodeSetChanged = true; break; }
  }
  const bool specChanged = nodeSetChanged || hostSPsStale() || !(newSpec == lastSpec);
  // From here on the grid state is being changed: a failure is -2 (the driver aborts and
  // `mpm reset` is required -- review item 8), never "nothing changed".
  MPM_PHASE_NEXT(ph, "mpm.a.sp");            // WP-232g
  if (specChanged) removeHostSPs();
  MPM_PHASE_NEXT(ph, "mpm.a.churn");         // WP-232g
  if (nodeSetChanged) {
    std::vector<long> drop;
    for (const auto &kv : liveTag)
      if (reseedMode == 1 || want.count(kv.first) == 0) drop.push_back(kv.first);
    for (long x : drop) retireNode(x);
    if (!basesSet) {
      int maxN = 0, maxE = 0;
      NodeIter &ni = dom->getNodes();
      Node *n;
      while ((n = ni()) != 0) maxN = std::max(maxN, n->getTag());
      ElementIter &ei = dom->getElements();
      Element *e;
      while ((e = ei()) != 0) maxE = std::max(maxE, e->getTag());
      nodeBase = nextNodeTag = maxN + 1;
      eleBase = maxE + 1;
      basesSet = true;
    }
    for (long x : want) {
      if (liveTag.count(x)) continue;
      if (nextNodeTag == INT_MAX) { err = "grid node tags would overflow int (W5: never reused)"; return -2; }
      int ijk[3];
      G.extIJK(x, ijk);
      const double c0 = G.x0[0] + ijk[0] * G.h, c1 = G.x0[1] + ijk[1] * G.h;
      Node *n = (nd == 2) ? new Node(nextNodeTag, 2, c0, c1)
                          : new Node(nextNodeTag, 3, c0, c1, G.x0[2] + ijk[2] * G.h);
      if (!dom->addNode(n)) {
        delete n;
        err = "could not add grid node " + std::to_string(nextNodeTag) + " (a tag in use? see `mpm tagBase`)";
        return -2;
      }
      liveTags.insert(nextNodeTag);
      liveTag[x] = nextNodeTag++;
    }
  }

  MPM_PHASE_NEXT(ph, "mpm.a.p2g");           // WP-232g
  // ---- P2G onto the Domain nodes (interface §3 step 3) -------------------------------
  const bool qs = (theMode == MODE_QUASISTATIC);
  std::map<long, std::vector<double>> mv;     // m, m v (nd), m a (nd)
  for (long x : want) mv[x].assign(1 + 2 * nd, 0.0);
  for (int p = 0; p < N; p++)
    for (long k = supStart[p]; k < supStart[p + 1]; k++) {
      if (!keep[k]) continue;
      std::vector<double> &r = mv[node[k]];
      const double w = Sv[k] * P.m[p];
      r[0] += w;
      if (!qs)
        for (int a = 0; a < nd; a++) {
          const double wa = bspl ? Sc[nd * k + a] * P.m[p] : w;   // B8: momentum reflected
          r[1 + a] += wa * P.v[nd * p + a];
          r[1 + nd + a] += wa * P.a[nd * p + a];
        }
    }
  // The NODE's committed v, a take the grid conditions (review item 2): a fixed component
  // v = a = 0, a prescribed-velocity component v = v_d (transient) and a = 0. The analysis
  // never writes a constrained DOF's committed v / a back (DOF_Group::setNodeVel skips
  // loc < 0), so Newmark's start, Rayleigh and Penalty / Lagrange would see the raw
  // projection otherwise. The ELEMENT's vH, aH (the FLIP reference) stay the unconditioned
  // projection -- mode F's v_n = p / m: a velocity a condition imposes at the step start is
  // then part of the FLIP increment, so a body driven from rest picks it up (with the
  // conditioned value as reference, FLIP would never see the jump).
  for (auto &kv : mv) {
    std::vector<double> &r = kv.second;
    for (int a = 0; a < nd; a++) {          // r becomes [m, v, a], unconditioned
      r[1 + a] = (r[0] > 0.0) ? r[1 + a] / r[0] : 0.0;
      r[1 + nd + a] = (r[0] > 0.0) ? r[1 + nd + a] / r[0] : 0.0;
    }
  }
  // WP-232i (B6, found by G8): on a B-spline grid a face-layer node lies on the
  // symmetry plane of its `fix` face, so the components that face fixes project
  // to exactly 0 (body + reflection), not to the one-sided value.
  if (bspl)
    for (auto &kv : mv) {
      int ijk[3];
      G.extIJK(kv.first, ijk);
      for (int d = 0; d < nd; d++) {
        unsigned m = 0u;
        if (ijk[d] == 0) m |= eng.fc.fixMask[2 * d];
        if (ijk[d] == G.n[d]) m |= eng.fc.fixMask[2 * d + 1];
        for (int a = 0; a < nd; a++)
          if (m & (1u << a)) { kv.second[1 + a] = 0.0; kv.second[1 + nd + a] = 0.0; }
      }
    }
  Vector zero(nd), vel(nd), acc(nd);
  for (auto &kv : mv) {
    Node *n = dom->getNode(liveTag[kv.first]);
    if (n == 0) { err = "internal: grid node missing"; return -2; }
    const std::vector<double> &r = kv.second;
    for (int a = 0; a < nd; a++) {
      vel(a) = r[1 + a];
      acc(a) = r[1 + nd + a];
      auto it = spec.find(std::make_pair(kv.first, a));
      if (it != spec.end()) {
        vel(a) = qs ? 0.0 : it->second.first;
        acc(a) = 0.0;
      }
    }
    n->setTrialDisp(zero);
    n->setTrialVel(vel);
    n->setTrialAccel(acc);
    n->commitState();
  }

  MPM_PHASE_NEXT(ph, "mpm.a.repoint");       // WP-232g
  // ---- elements: created, or re-pointed in place ------------------------------------------
  if (eles.empty() && createElements(err) < 0) return -2;
  bool connChanged = false;
  alPend.assign(eng.par.antiLocking ? N : 0, 0);
  for (int p = 0; p < N; p++) {
    int nk = 0;
    for (long k = supStart[p]; k < supStart[p + 1]; k++) nk += keep[k];
    ID tags(nk);
    std::vector<double> S(nk), dS(nd * nk), vH(nd * nk), aH(nd * nk);
    std::vector<double> Spc, dSpc;          // WP-232i B8: per component, odd folds only
    if (bspl && oddP[p]) { Spc.resize(nd * nk); dSpc.resize(nd * nd * nk); }
    std::vector<char> ina(nk);
    int j = 0;
    for (long k = supStart[p]; k < supStart[p + 1]; k++) {
      if (!keep[k]) continue;
      tags(j) = liveTag[node[k]];
      S[j] = Sv[k];
      ina[j] = inact[k];
      if (!Spc.empty()) {
        for (int c = 0; c < nd; c++) {
          Spc[nd * j + c] = Sc[nd * k + c];
          for (int a = 0; a < nd; a++) dSpc[(nd * j + c) * nd + a] = dSc[(nd * k + c) * nd + a];
        }
      }
      const std::vector<double> &r = mv[node[k]];
      for (int a = 0; a < nd; a++) {
        dS[nd * j + a] = dSv[nd * k + a];
        vH[nd * j + a] = r[1 + a];          // the unconditioned projection (FLIP reference)
        aH[nd * j + a] = r[1 + nd + a];
      }
      j++;
    }
    LadrunoMPMPoint *e = eles[p];
    if (e == 0) {
      err = "particle element " + std::to_string(p) + " is gone (removed by hand?)";
      return -2;
    }
    if (!e->connectivityEquals(tags)) connChanged = true;
    // WP-232j (J11): the slots of the particle's cell corners in its kept support; a
    // corner dropped by the cutoff (renormalize / exclude) or inactive (ghost) makes
    // the particle a fallback (J5).
    int cs[8];
    int nc = 0;
    if (eng.par.antiLocking) {
      long ce[8];
      double gN[8][3];
      nc = ladruno_mpm::cellCorners(G, &P.x[nd * p], ce, gN);
      bool all = true;
      for (int kc = 0; kc < nc; kc++) {
        cs[kc] = -1;
        int jj = 0;
        for (long k = supStart[p]; k < supStart[p + 1]; k++) {
          if (!keep[k]) continue;
          if (node[k] == ce[kc] && !inact[k]) { cs[kc] = jj; break; }
          jj++;
        }
        if (cs[kc] < 0) all = false;
      }
      alPend[p] = all ? 1 : 2;
    }
    if (e->repoint(tags, S, dS, ina, vH, aH, Spc, dSpc, nc ? cs : 0, nc, G.h) < 0) {
      err = "re-pointing failed";
      return -2;
    }
  }
  // review item 8: whether an element is in the Domain is decided per element, so a
  // partial add earlier never strands the rest
  for (int p = 0; p < N; p++) {
    eles[p]->setTangentFull(tangentFull);      // WP-318: every step, also after a restore
    if (eles[p]->getDomain() != 0) continue;
    eles[p]->setRayleigh(rayAlphaM, rayBetaK);
    if (!dom->addElement(eles[p])) {
      err = "could not add particle element " + std::to_string(eles[p]->getTag()) +
            " (a tag in use? see `mpm tagBase`)";
      return -2;
    }
    connChanged = true;
  }
  // WP-232n (§3 step 7): the seam elements re-pointed, a row born this step created (auto K
  // read after the particle elements were re-pointed) and added; a seam connectivity change
  // counts in connChanged
  MPM_PHASE_NEXT(ph, "mpm.a.seam");
  if (seamRepoint(connChanged, err) < 0) return -2;
  if (connChanged) nConnChanges++;

  MPM_PHASE_NEXT(ph, "mpm.a.sp");            // WP-232g: SP_Constraints rebuilt
  // ---- the grid conditions as this pattern's SPs ----------------------------------------
  if (specChanged) {
    for (const SpecRow &r : newSpec) {
      SP_Constraint *sp = new SP_Constraint(liveTag[r.ext], r.dof, r.value, r.constant);
      if (!this->addSP_Constraint(sp)) {
        delete sp;
        err = "could not add a grid-condition SP";
        return -2;
      }
      hostSPTags.push_back(sp->getTag());
    }
    lastSpec = newSpec;
  }
  for (size_t gi = 0; gi < gridVels.size(); gi++) {
    gridVels[gi].nodes.clear();
    for (long x : gvExt[gi]) gridVels[gi].nodes.push_back(liveTag[x]);
  }
  assembleTractions(want, nd);               // P10b (#1614)

  MPM_PHASE_NEXT(ph, "mpm.a.domainChange");  // WP-232g: the raise itself
  // ---- Domain::domainChange() from C++, unconditionally (W1, W4) -------------------------
  if (!(reseedMode == 2 && !nodeSetChanged && !connChanged && !specChanged)) {
    dom->domainChange();
    nDomainChanges++;
  }
  MPM_PHASE_END(ph);
  return 0;
}

// `mpm debug tangentCheck <scale> <eps>` (WP-232f footing diagnosis): every particle element
// is armed at the committed state (a prepareStep with no analysis), given the trial nodal
// displacement scale * sin(1.7 j + 0.3) on its DOFs, and its getTangentStiff compared with a
// central difference of getResistingForce. Out: [max rel, mean rel, index of the max, ||K|| of
// it, count]; rel = ||K - K_FD||_F / max(||K||_F, ||K_FD||_F). Nothing is committed: trial
// displacements and materials are reverted, and the next `mpm analyze` prepares its own step.
// WP-320 (section 8): rel was divided by ||K|| alone and was 0 for K = 0. Three values follow, with
// K_e the element's initial stiffness: [5] the elements whose trial point enters the opening or is
// open (only under `mpm opening closed`; their tangent is a declared floor, so [0] to [3] leave them
// out, while [4] counts every element), [6] the largest ||K_FD|| / ||K_e|| over them, [7] the smallest
// ||K|| / ||K_e|| over the others. WP-318: the matrix is the one of `mpm tangent`, and a two-phase
// particle is checked (and counted) too, on its displacement block with the pressures held.
int
LadrunoMPMPattern::debugTangentCheck(double scale, double eps, std::vector<double> &out,
                                     std::string &err, int alOverride)
{
  if (alOverride == 1 && !eng.par.antiLocking) {
    err = "-antiLocking fbar needs the deck's `mpm antiLocking fbar` (the corners are set per step)";
    return -1;
  }
  if (theMode == MODE_EXPLICIT) { err = "tangentCheck needs mode implicit or quasiStatic"; return -1; }
  if (elementsRestored && relinkElements(err) < 0) return -1;
  HookVisit visit(*this);                                  // #1510
  if (!visit.ready(err)) return -1;
  armedWindow = true;
  const int prc = prepareStep(0.0, err);
  if (prc < 0) {
    armedWindow = false;
    if (prc == -2 && !visit.lent()) aborted = true;
    return -1;
  }
  inStep = true;
  stepT0 = this->getDomain()->getCurrentTime();
  double worst = 0.0, sum = 0.0, normW = 0.0;
  int worstP = -1, count = 0, nOpen = 0;
  double openFD = 0.0, stiffMin = -1.0;
  for (int p = 0; p < (int)eles.size(); p++) {
    if (eles[p] == 0) continue;
    LadrunoMPMPoint::TangentCheck tc;
    if (alOverride == 0) eles[p]->setAntiLockingSuppressed(true);     // WP-232j L2
    const int trc = eles[p]->tangentCheck(scale, eps, tc);
    if (alOverride == 0) eles[p]->setAntiLockingSuppressed(false);
    if (trc < 0) continue;
    count++;
    if (tc.open) {                    // WP-320
      nOpen++;
      if (tc.normKe > 0.0) openFD = std::max(openFD, tc.normKFD / tc.normKe);
      continue;
    }
    if (tc.normKe > 0.0) {
      const double q = tc.normK / tc.normKe;
      if (stiffMin < 0.0 || q < stiffMin) stiffMin = q;
    }
    sum += tc.rel;
    if (tc.rel > worst) { worst = tc.rel; worstP = p; normW = tc.normK; }
  }
  inStep = false;
  armedWindow = false;              // review item 1: no plain `analyze` may run them
  const int nRel = count - nOpen;
  out = {worst, nRel > 0 ? sum / nRel : 0.0, (double)worstP, normW, (double)count,
         (double)nOpen, openFD, std::max(stiffMin, 0.0)};
  return 0;
}

// `mpm debug affineCheck <A: ndm x ndm, row-major> <b: ndm>` (WP-232j, L1). Mode F: the
// engine's header-level check. Mode A: every particle element armed at the committed state
// (as tangentCheck), every live grid node given the trial displacement A X + b, every element
// updated once. Out: [max_p |dFbar - dF|_max / |dF - I|_max over averaged particles, max_p
// |deps|_max over them, #averaged, #fallback, #refused]. Nothing is committed.
int
LadrunoMPMPattern::debugAffineCheck(const double *A, const double *b, std::vector<double> &out,
                                    std::string &err)
{
  if (eng.grid.tied != 0u) {                    // #1669: the nodes at both ends of a linear velocity are one
    err = "a linear velocity is not the same at both ends of a tie";
    return -1;
  }
  if (theMode == MODE_EXPLICIT) {               // C2: the production helper of advance()
    std::vector<double> o;
    engineAffineCheck(A, b, o);
    out = {o[0], o[1], o[2], 0.0, o[3], o[4]};
    return 0;
  }
  if (elementsRestored && relinkElements(err) < 0) return -1;
  HookVisit visit(*this);                                  // #1510
  if (!visit.ready(err)) return -1;
  armedWindow = true;
  const int prc = prepareStep(0.0, err);
  if (prc < 0) {
    armedWindow = false;
    if (prc == -2 && !visit.lent()) aborted = true;
    return -1;
  }
  inStep = true;
  Domain *dom = this->getDomain();
  const int nd = eng.ndm();
  Vector u(nd), zero(nd);
  for (const auto &kv : liveTag) {
    Node *n = dom->getNode(kv.second);
    if (n == 0) continue;
    const Vector &X = n->getCrds();
    for (int a = 0; a < nd; a++) {
      double s = b[a];
      for (int c = 0; c < nd; c++) s += A[nd * a + c] * X(c);
      u(a) = s;
    }
    n->setTrialDisp(u);
  }
  double worst = 0.0, depsMax = 0.0, spur = 0.0;
  int nAvg = 0, nFb = 0, nBad = 0;
  for (LadrunoMPMPoint *e : eles) {
    if (e == 0) continue;
    if (e->update() < 0) { nBad++; continue; }
    const int path = e->antiLockingPath();
    if (path == 2) { nFb++; continue; }
    if (path != 1) continue;
    double rel = 0.0, dm = 0.0;
    e->antiLockingTrial(rel, dm);
    worst = std::max(worst, rel);
    depsMax = std::max(depsMax, dm);
    spur = std::max(spur, e->trialStressChange());
    nAvg++;
  }
  for (const auto &kv : liveTag) {
    Node *n = dom->getNode(kv.second);
    if (n != 0) n->setTrialDisp(zero);
  }
  for (LadrunoMPMPoint *e : eles)
    if (e != 0) e->revertToLastCommit();
  inStep = false;
  armedWindow = false;
  out = {worst, depsMax, (double)nAvg, (double)nFb, (double)nBad, spur};
  return 0;
}

int
LadrunoMPMPattern::setFailDump(const std::string &path, int k)
{
  if (path == "off") {
    failDumpPath.clear();
    LadrunoMPMPoint::diagnose = false;
    return 0;
  }
  if (path.empty() || k < 1) return -1;
  failDumpPath = path;
  failDumpK = k;
  LadrunoMPMPoint::diagnose = true;
  return 0;
}

// The failure diagnosis (the 232f method): the elements still hold the LAST Newton iterate
// (a failed analyze reverts the nodes and materials, not the elements' caches). Nodal residual
// = Sum_e P_e (resisting force minus body force) over free DOFs; a particle's score is the
// largest residual norm among its support nodes. One line per particle:
//   t attempt id x.. score sig.. tangentRatio apex(<1e-2) path(0/1/2) detFc/detF
void
LadrunoMPMPattern::writeFailDump(double t, int attempt)
{
  Domain *dom = this->getDomain();
  const int nd = eng.ndm(), nv = eng.nv();
  std::set<std::pair<int, int>> fixed;
  for (const SpecRow &r : lastSpec) {
    auto it = liveTag.find(r.ext);
    if (it != liveTag.end()) fixed.insert(std::make_pair(it->second, r.dof));
  }
  std::map<int, std::vector<double>> res;
  for (LadrunoMPMPoint *e : eles) {
    if (e == 0 || e->lastResidual() == 0) continue;
    const ID &c = e->getExternalNodes();
    const Vector &Pv = *e->lastResidual();
    if (Pv.Size() != nd * c.Size()) continue;
    for (int k = 0; k < c.Size(); k++) {
      std::vector<double> &r = res[c(k)];
      r.resize(nd, 0.0);
      for (int a = 0; a < nd; a++) r[a] += Pv(nd * k + a);
    }
  }
  std::map<int, double> nodeNorm;
  for (auto &kv : res) {
    double s = 0.0;
    for (int a = 0; a < nd; a++)
      if (!fixed.count(std::make_pair(kv.first, a))) s += kv.second[a] * kv.second[a];
    nodeNorm[kv.first] = std::sqrt(s);
  }
  std::vector<std::pair<double, int>> score;
  for (int p = 0; p < (int)eles.size(); p++) {
    if (eles[p] == 0) continue;
    const ID &c = eles[p]->getExternalNodes();
    double m = 0.0;
    for (int k = 0; k < c.Size(); k++) m = std::max(m, nodeNorm[c(k)]);
    score.push_back(std::make_pair(m, p));
  }
  std::sort(score.begin(), score.end(), [](const std::pair<double, int> &a, const std::pair<double, int> &b) {
    return a.first > b.first || (a.first == b.first && a.second < b.second);
  });
  FILE *f = std::fopen(failDumpPath.c_str(), "a");
  if (f == 0) {
    opserr << "WARNING mpm debug failDump -- cannot open " << failDumpPath.c_str() << "\n";
    return;
  }
  const int n = std::min((int)score.size(), failDumpK);
  for (int r = 0; r < n; r++) {
    const int p = score[r].second;
    LadrunoMPMPoint *e = eles[p];
    std::fprintf(f, "%.12g %d %lld", t, attempt, (long long)eng.P.id[p]);
    for (int a = 0; a < nd; a++) std::fprintf(f, " %.9g", eng.P.x[nd * p + a]);
    std::fprintf(f, " %.6e", score[r].first);
    const double *s = e->trialStress();
    for (int k = 0; k < nv; k++) std::fprintf(f, " %.6e", s[k]);
    const double tr = e->diagTangentRatio();
    std::fprintf(f, " %.6e %d %d %.9g\n", tr, tr < 1e-2 ? 1 : 0, e->antiLockingPath(),
                 e->diagVolumeRatio());
  }
  std::fclose(f);
  (void)dom;
}

void
LadrunoMPMPattern::updateCondForces(void)
{
  const int nd = eng.ndm();
  for (GridVel &gv : gridVels) {
    gv.force.assign(nd, 0.0);
    if (gv.nodes.empty()) continue;
    std::set<int> in(gv.nodes.begin(), gv.nodes.end());
    for (LadrunoMPMPoint *e : eles) {
      if (e == 0) continue;
      const ID &c = e->getExternalNodes();
      for (int k = 0; k < c.Size(); k++)
        if (in.count(c(k))) {
          const double *f = e->internalForceAt(k);
          for (int a = 0; a < nd; a++) gv.force[a] += f[a];
        }
    }
  }
}

// ---------------------------------------------------------------------------
//  `mpm analyze` in mode A (interface §3)
// ---------------------------------------------------------------------------
int
LadrunoMPMPattern::analyzeImplicit(int nSteps, double dt, const LadrunoMPMAnalysisRefs &A)
{
  Domain *dom = this->getDomain();
  if (dom == 0) { opserr << "ERROR mpm analyze -- the MPM host is not in a Domain\n"; return -1; }
  if (!(dt > 0.0) || nSteps < 0) { opserr << "ERROR mpm analyze -- need nSteps >= 0 and dt > 0\n"; return -1; }
  const int N = eng.P.size(), nd = eng.ndm();
  if (N == 0) { opserr << "ERROR mpm analyze -- no particles\n"; return -1; }
  if (aborted) {
    opserr << "ERROR mpm analyze -- an earlier run was aborted by a material refusal at commit"
              " (ADR 232 W17); `mpm reset` first.\n";
    return -1;
  }
  std::string err;
  if (elementsRestored && relinkElements(err) < 0) {
    opserr << "ERROR mpm analyze -- " << err.c_str() << "\n";
    return -1;
  }
  if (restoredSinceStep && !hostSendsMaterials()) { warnOldBackStress(); warnFbarWasOff(); }
  if ((int)mats.size() != N) {
    opserr << "ERROR mpm analyze -- internal: " << (int)mats.size() << " particle materials for "
           << N << " particles; refused\n";
    return -1;
  }
  const unsigned drv = driverNow();
  if (admitAnalysis(drv, A, err) < 0) {
    opserr << "ERROR mpm analyze -- " << err.c_str() << "\n";
    return -1;
  }
  {
    const std::string why = bsplineFaceConflict();   // WP-232i B5, B10
    if (!why.empty()) {
      opserr << "ERROR mpm analyze -- " << why.c_str() << "\n";
      return -1;
    }
  }
  if (!eng.bodyForce.empty() && (int)eng.bodyForce.size() != nd * N) {   // WP-232i B11
    opserr << "ERROR mpm analyze -- the particle body force holds " << (int)eng.bodyForce.size()
           << " values for " << N << " particles (ndm per particle): set it again\n";
    return -1;
  }
  warnSettings(drv);                                   // WP-1435: every refusal above has passed
  if ((int)pforce.size() != nd * N) pforce.resize(nd * N, 0.0);
  LadrunoMPMPoint::diagnose = !failDumpPath.empty();   // WP-249 (#1106 item 2): this host's switch
  if (!stepped) {
    snapshot = eng.P;
    haveSnapshot = true;
  }
  dtLog.clear();

  LoadControl *lc = 0;
  double ud = 0.0, umin = 0.0, umax = 0.0, ulast = 0.0;
  // WP-232n (§4.2, §10 item 2): under DisplacementControl the driver runs nSteps of the user's
  // own increment, never sets it, and never cuts a failed step
  const bool dispCtrl = theMode == MODE_QUASISTATIC && A.si != 0 &&
                        A.si->getClassTag() == INTEGRATOR_TAGS_DisplacementControl;
  if (theMode == MODE_QUASISTATIC && !dispCtrl) {
    lc = static_cast<LoadControl *>(A.si);           // class tag checked by admitAnalysis
    lc->ladrunoGetIncrement(ud, umin, umax, ulast);
    if (ud != dt || umin != dt || umax != dt)
      opserr << "mpm analyze (quasiStatic): the LoadControl increment is dt = " << dt
             << " for this call (the user's " << ud << " [" << umin << ", " << umax
             << "] is put back afterwards; interface §3, freeze decision 5)\n";
  }

  int rc = 0;
  if (writer != 0 && writer->isConfigured() &&
      (!writer->stageOpen() || writer->stageEpoch() != epoch)) {
    if (openOutputStage(err) < 0 || writeOutputNow(err) < 0) {
      opserr << "ERROR mpm analyze -- particle output: " << err.c_str() << "\n";
      rc = -1;
    } else {
      writer->flush();
    }
  }

  const double tStart = dom->getCurrentTime();
  const double tEnd = tStart + nSteps * dt;
  double cur = dt;
  int done = 0, cuts = 0;
  bool wasCut = false;
  while (rc == 0) {
    const double t = dom->getCurrentTime();
    double h;
    if (!wasCut) {
      if (done >= nSteps) break;
      h = dt;
    } else {
      const double remaining = tEnd - t;
      if (remaining <= 1e-9 * cur) break;
      h = (remaining < cur * (1.0 - 1e-9)) ? remaining : cur;
    }
    // WP-232g (M0b): the wall of one step (prepare, attempts, cuts, output), opened after
    // the loop's exit tests so the last pass of the loop adds no empty call.
    OPS_PROFILE_SCOPE("mpm.a.step");
    int attempt = 0;
    for (;;) {
      attempt++;
      armedWindow = true;
      // WP-1435 (R4, R7, R8): stepAdmission changes nothing; prepareStep may (-2)
      const int prc = (stepAdmission(dom->getCurrentTime(), h, drv, err) < 0) ? -1 : prepareStep(h, err);
      if (prc < 0) {
        if (prc == -1 && seamRefusedFlag) nSeamRefusals++;   // WP-232n (§4.3, §6.1 idx 5)
        if (prc == -2) {
          aborted = true;
          opserr << "ERROR mpm analyze -- " << err.c_str() << ". The grid state was already being"
                    " changed: the run is aborted until `mpm reset` (particles keep the last"
                    " accepted step)\n";
        } else {
          opserr << "ERROR mpm analyze -- " << err.c_str() << "; step refused, nothing changed\n";
        }
        rc = -1;
        break;
      }
      freshDomainStamp(theMode == MODE_IMPLICIT ? A.ta->ladrunoDomainStamp()
                                                : A.sa->ladrunoDomainStamp());   // #1512
      stepT0 = dom->getCurrentTime();
      loadLost = false;                                // #1614 (applyLoad)
      failNow = (failStep > 0 && failStep == epochSteps + 1 && attempt <= failAttempts)
                ? (failAfterTrial ? 2 : 1) : 0;
      if (failNow)
        opserr << "mpm debug failAttempt: attempt " << attempt << " of step " << failStep
               << " is made to fail before commit\n";
      armedCount = N;
      committedCount = 0;
      refusalBase = ladrunoPendingCommitRefusals();   // WP-232k (D13)
      firstRefuserA = -1;
      firstTrialRefuserA = -1;                         // WP-232k (D14)
      g2pRan = g2pSkipped = false;
      inStep = true;
      int res;
      if (theMode == MODE_IMPLICIT) {
        res = A.ta->analyzeStep(h);
      } else {
        if (lc != 0) lc->ladrunoSetIncrement(h, h, h, -1.0);
        res = A.sa->analyze(1, false);
      }
      inStep = false;
      failNow = 0;
      if (res >= 0 && g2pRan) break;                                // accepted
      if (res >= 0 || committedCount > 0) {
        aborted = true;
        if (g2pSkipped)
          opserr << "ERROR mpm analyze -- a particle material REFUSED this commit (ADR 232 W17;"
                    " first refusing: " << refuserText(firstRefuserA).c_str() << "): the"
                    " run is aborted with the particles unmoved, until `mpm reset`\n";
        else
          opserr << "ERROR mpm analyze -- the step failed after its commit began (" << res
                 << "); the particle state is not consistent: the run is aborted until `mpm reset`\n";
        rc = -1;
        break;
      }
      if (loadLost) {                  // #1614: applyLoad has said why, and a smaller step would lose the load too
        rc = -1;
        break;
      }
      // failed before any commit: nothing to undo — cut and retry
      if (firstTrialRefuserA >= 0)                                  // WP-232k (D14)
        opserr << "mpm analyze -- a particle material refused the trial strain at t = " << stepT0
               << " (first: " << refuserText(firstTrialRefuserA).c_str() << ")\n";
      if (!failDumpPath.empty()) writeFailDump(stepT0, attempt);   // WP-232j diagnosis
      if (dispCtrl) {                                               // WP-232n: no cut
        opserr << "ERROR mpm analyze -- the step at t = " << stepT0 << " failed under"
                  " DisplacementControl, which is never cut (232n N-K5): the particles keep the last"
                  " accepted step; re-issue the integrator with a smaller increment\n";
        rc = -1;
        break;
      }
      nRetries++;
      if (++cuts > maxCutCount) {
        opserr << "ERROR mpm analyze -- the step at t = " << stepT0 << " failed after " << maxCutCount
               << " cut(s); the particles keep the last accepted step\n";
        rc = -1;
        break;
      }
      cur /= cutFactor;
      wasCut = true;
      const double remaining = tEnd - dom->getCurrentTime();
      h = (remaining < cur * (1.0 - 1e-9)) ? remaining : cur;
      // other programs read this line: from "-- the step failed" on, the matrix-free loop (analyzeMatrixFree) prints
      // the same words
      opserr << "mpm analyze -- the step failed before commit at t = " << stepT0
             << "; retried with dt = " << h << " (cut " << cuts << " of " << maxCutCount << ")\n";
    }
    if (rc != 0) break;
    stepped = true;
    advanceBase(stepT0, dom->getCurrentTime());                // #1639
    tieStepCheck();                                            // #1669
    noStepSinceRestore = false;               // #1578
    if (eng.par.antiLocking) eng.countAntiLocking(alPend);     // WP-232j (F1)
    done++;
    nAccepted++;
    epochSteps++;
    dtLog.push_back(h);
    updateCondForces();
    seamRecord();                             // WP-232n (§3 step 12)
    twoPhaseAfterStep();                      // WP-232l: p = q + pi at the new positions
    if (writeAfterStep(err) < 0) {
      opserr << "ERROR mpm analyze -- particle output: " << err.c_str() << "\n";
      rc = -1;
    }
  }
  if (writer != 0 && writer->stageOpen() && stepsSinceOutput > 0) {
    if (writeOutputNow(err) < 0) {
      opserr << "ERROR mpm analyze -- particle output: " << err.c_str() << "\n";
      rc = -1;
    }
  }
  if (writer != 0) writer->flush();
  if (lc != 0) lc->ladrunoSetIncrement(ud, umin, umax, ulast);   // review item 11
  armedWindow = false;                     // review item 1
  dom->flushRecorders();                                          // W16
  return rc;
}

int
LadrunoMPMPattern::writeAfterStep(std::string &err)
{
  if (writer == 0 || !writer->stageOpen()) return 0;
  Domain *dom = this->getDomain();
  stepsSinceOutput++;
  const ladruno_mpm_io::WriterConfig &cfg = writer->config();
  const double t = dom->getCurrentTime();
  bool due;
  if (cfg.dtOut > 0.0) {
    if (nextOutputTime - t > cfg.dtOut * (1.0 + 1e-12)) nextOutputTime = t;
    due = t >= nextOutputTime - 1e-12 * std::max(1.0, std::fabs(nextOutputTime));
  } else {
    due = stepsSinceOutput >= cfg.every;
  }
  if (due && writeOutputNow(err) < 0) return -1;
  writer->flushIfDue();
  return 0;
}

// ---------------------------------------------------------------------------
//  Restart (interface §6): the host's state as one Vector of doubles
// ---------------------------------------------------------------------------
namespace {
struct Packer {
  std::vector<double> d;
  void put(double x) { d.push_back(x); }
  void puts(const std::string &s) { put((double)s.size()); for (char c : s) put((double)(unsigned char)c); }
  template <class T> void putv(const std::vector<T> &v) { put((double)v.size()); for (const T &x : v) put((double)x); }
};
struct Unpacker {
  const Vector &v;
  int i = 0;
  bool bad = false;
  explicit Unpacker(const Vector &x) : v(x) {}
  double get() { if (i >= v.Size()) { bad = true; return 0.0; } return v(i++); }
  int count() { const int n = (int)get(); if (n >= 0 && n <= v.Size() - i) return n; bad = true; return 0; }   // #1505
  std::string gets() { const int n = count(); std::string s; for (int k = 0; k < n && !bad; k++) s.push_back((char)(int)get()); return s; }
  template <class T> void getv(std::vector<T> &out) { const int n = count(); out.resize(n); for (int k = 0; k < n && !bad; k++) out[k] = (T)get(); }
};

void putParticles(Packer &k, const ladruno_mpm::Particles &P)
{
  k.put(P.ndm); k.put(P.nv);
  k.putv(P.id); k.putv(P.body); k.putv(P.mat); k.putv(P.flags);
  k.putv(P.m); k.putv(P.V0); k.putv(P.lp); k.putv(P.x); k.putv(P.v); k.putv(P.V);
  k.putv(P.F); k.putv(P.R); k.putv(P.eps); k.putv(P.sigHat); k.putv(P.sig); k.putv(P.sig0); k.putv(P.a);
}

void getParticles(Unpacker &u, ladruno_mpm::Particles &P)
{
  P.ndm = (int)u.get(); P.nv = (int)u.get();
  u.getv(P.id); u.getv(P.body); u.getv(P.mat); u.getv(P.flags);
  u.getv(P.m); u.getv(P.V0); u.getv(P.lp); u.getv(P.x); u.getv(P.v); u.getv(P.V);
  u.getv(P.F); u.getv(P.R); u.getv(P.eps); u.getv(P.sigHat); u.getv(P.sig); u.getv(P.sig0); u.getv(P.a);
}
}  // namespace

// WP-232i: 2, + the particle body force. WP-232j (J13): 3, + the anti-locking setting;
// a version-2 pack restores with anti-locking off. WP-232k: 4, + each gridvel's
// `translate` / `profile` (D17) and the SANISAND stage the last walk gave (D10); a
// version-3 pack restores them as absent / 0. WP-232l (P13): 5, + the particles' p, pd, pdd,
// the two-phase bodies, kinematics, alpha_p, pfix, plates (with their nodes) and tractions; a
// pack below 5 restores them as absent and is refused with a two-phase body. WP-301 (D2, D3;
// Round-1 Q3): 6, + the `mpm contact` rows, the 15 tallies of `mpm debug contact` (index 0 is the
// row count) and the anti-locking path flags and counts, and mode F's own restart (its materials
// travel in the host's sendSelf, LadrunoMPMPattern.cpp). A pack below 6 restores with no rows,
// zero tallies and no anti-locking record; a pack below 6 that names mode F is refused as corrupt
// (no build before WP-301 could write one). WP-303 (#1299): 7, + WP-298's matrix-free solver: the
// `useMatrixFree` flag, every MFConfig field and the matrix-free counters; a matrix-free host also
// sends its particle materials after the payload, as mode F does (LadrunoMPMPattern::sendSelf). A
// pack below 7 restores on the assembled (direct) solver with the default MFConfig, and a mode-A
// one says so with a WARNING (no build before WP-303 could save a matrix-free run: it has no
// particle elements, and sendSelf refused a mode-A save without them). WP-232n
// (tests/mpm_seam_interface.md §5): 8, + the seam rows (definitions, and per born tie its
// element tag, K, s, lambda, t_conv, g_conv), the seam tag counter and the N-K4 refusal count. A
// pack below 8 restores with no rows; rows need 8. WP-320 (#1339): 9, + the
// `mpm opening` switch and, when it is on, one gap per particle; an older pack restores with the
// switch off and no gap. WP-318: 10, + `mpm tangent` (1 full, 0 reduced). A pack below 10 restores
// mode A as `reduced`, the matrix it ran with, with a WARNING; mode F, `kinematics small` and a
// matrix-free host with `-jvp fd`, which never use the setting, as the default. WP-319 (A3.9, A4.5):
// 11, + the contact tallies 16 to 21, in index order. A pack below 11 restores them as zeros and, if it
// brings a contact row, says once that the run goes on with another contact normal than the one that
// wrote it; a DruckerPrager with kinematic hardening brings back stresses of the wrong sign (#1457,
// warnOldBackStress). #1639: 12, + the rows of `mpm baseAcceleration` (axis, factor, start, whether a step was
// accepted with the row, class and db tag of its series) and the velocity of the base; the series send
// themselves after the host's own (LadrunoMPMPattern::sendSelf). An older pack restores with no rows and the
// base at rest; rows need 12. #1669: 13, + the tied axes of `mpm tie` as one number, bit d = axis d. An older pack
// restores with free sides; a tie needs 13. Each block is read in the order of its version: 7, the seam rows, the
// opening, the tangent, the tallies, the base, the tie.
const int MPM_PACK_VERSION = 13;

namespace {
bool packVersionKnown(int v) { return v >= 1 && v <= MPM_PACK_VERSION; }

// WP-318: the reason a version is refused, printed once per refusal
void packVersionRefused(int v)
{
  opserr << "ERROR mpm restart pack -- version " << v << " is not a version this build knows: refused"
            " (known: 1 to " << MPM_PACK_VERSION << ")\n";
}
}  // namespace

// #1614: until then a traction took assembled mode A past the F-bar, without a word. A pack written so has the
// setting, a traction, accepted steps, and no particle that ever got its F-bar path. A pack below 6 has no such
// flags, so nothing can be said about it; nor about a run that had used the F-bar before the traction came (earlier
// steps, also before an `mpm reset`, or a debug hook). Called where the restored state is first used: `mpm analyze`
// and `mpm debug assemble`
void
LadrunoMPMPattern::warnFbarWasOff(void) const
{
  if (restoredPackVersion < 6 || !eng.par.antiLocking || !stepped || tractions.empty() || !eng.alFlag.empty()) return;
  opserr << "WARNING mpm restart pack -- it was written with `mpm antiLocking fbar` and a traction by a build that"
            " left the F-bar off in every step with a traction (#1614). From here on it is on, so the state and the"
            " steps that follow do not belong together: run it again from the start\n";
}

int
LadrunoMPMPattern::setPackVersion(int v)
{
  if (!packVersionKnown(v)) {
    packVersionRefused(v);
    return -1;
  }
  if (v < 5 && anyTwoPhase()) {                     // WP-232l (P13)
    opserr << "WARNING mpm debug packVersion " << v << " -- refused with two-phase particles: the"
              " restart pack needs version 5 (the pore pressures)\n";
    return -1;
  }
  // AMEND A4 (232k): packs 2 and 3 carry no stage record; with soil particles a restore would
  // run on a wrong class-wide SANISAND flag
  if (v < 4 && anySoil()) {
    opserr << "WARNING mpm debug packVersion " << v << " -- refused with soil particles: the"
              " restart pack needs version 4 (the stage record)\n";
    return -1;
  }
  if (v < 8 && !seamRows.empty()) {                 // WP-232n (§5.3)
    opserr << "WARNING mpm debug packVersion " << v << " -- refused with seam rows: the restart pack"
              " needs version 8 (the seam rows)\n";
    return -1;
  }
  if (v < 12 && baseMoves()) {                      // #1639
    opserr << "WARNING mpm debug packVersion " << v << " -- refused with `mpm baseAcceleration`: the restart pack"
              " needs version 12 (its rows and the velocity of the base)\n";
    return -1;
  }
  if (v < 13 && eng.grid.tied != 0u) {              // #1669
    opserr << "WARNING mpm debug packVersion " << v << " -- refused with `mpm tie`: the restart pack needs version 13"
              " (the tied sides)\n";
    return -1;
  }
  packVersionOut = (v == MPM_PACK_VERSION) ? 0 : v;
  return 0;
}

int
LadrunoMPMPattern::packState(Vector &out)
{
  Packer k;
  const ladruno_mpm::Grid &G = eng.grid;
  int ver = packVersionOut ? packVersionOut : MPM_PACK_VERSION;         // WP-232j (L8 hook)
  packVersionOut = 0;                                                   // C6: one save only
  // WP-320 (section 7): the gaps exist only from version 9 on; checked first, so that the reason is named
  if (ver < 9 && eng.par.opening) {
    opserr << "WARNING mpm restart pack -- version " << ver << " was requested, but `mpm opening closed`"
              " needs version 9 (the gaps): writing version "
           << MPM_PACK_VERSION << "\n";
    ver = MPM_PACK_VERSION;
  }
  // review item 3: `debug packVersion 2|3` checks soil when it is set; soil added after it
  // would still write a pack with no stage record. Checked again here: the current layout.
  if (ver < 4 && anySoil()) {
    opserr << "WARNING mpm restart pack -- version " << ver << " was requested, but soil particles"
              " need version 4 (the stage record): writing version " << MPM_PACK_VERSION << "\n";
    ver = MPM_PACK_VERSION;
  }
  if (ver < 5 && anyTwoPhase()) ver = MPM_PACK_VERSION;   // WP-232l (P13)
  // WP-249 (#1103 item 2): a version-1 pack (ladruno-v20261116) has no body force and knew no
  // B-spline basis; either is written in the current layout instead. (Like 2 and 3, a v1 pack
  // drops the anti-locking flag and the v4 gridvel fields: a debug hook for old layouts.)
  if (ver == 1 && (!eng.bodyForce.empty() || ladruno_mpm::isBSpline(eng.par.basis))) {
    opserr << "WARNING mpm restart pack -- version 1 was requested, but a particle body force or a"
              " B-spline basis needs version 2: writing version " << MPM_PACK_VERSION << "\n";
    ver = MPM_PACK_VERSION;
  }
  // WP-301 (D3): mode F's restart, and any contact row, exist only from version 6 on
  if (ver < 6 && (theMode == MODE_EXPLICIT || !eng.contact.empty())) {
    opserr << "WARNING mpm restart pack -- version " << ver << " was requested, but "
           << (theMode == MODE_EXPLICIT ? "mode F" : "a contact row") << " needs version 6"
              " (mode F's restart, the contact rows and tallies): writing version "
           << MPM_PACK_VERSION << "\n";
    ver = MPM_PACK_VERSION;
  }
  // WP-303 (#1299): a matrix-free host's solver record exists only from version 7 on
  if (ver < 7 && useMatrixFree) {
    opserr << "WARNING mpm restart pack -- version " << ver << " was requested, but the matrix-free"
              " solver needs version 7 (its flag and configuration): writing version "
           << MPM_PACK_VERSION << "\n";
    ver = MPM_PACK_VERSION;
  }
  // WP-232n (§5.3): seam rows exist only from version 8 on
  if (ver < 8 && !seamRows.empty()) {
    opserr << "WARNING mpm restart pack -- version " << ver << " was requested, but seam rows need"
              " version 8: writing version " << MPM_PACK_VERSION << "\n";
    ver = MPM_PACK_VERSION;               // not 8, which would drop `mpm tangent` (WP-318)
  }
  if (ver < 12 && baseMoves()) {          // #1639: a model that no longer shakes looks right
    opserr << "WARNING mpm restart pack -- version " << ver << " was requested, but `mpm baseAcceleration` needs"
              " version 12 (its rows and the velocity of the base): writing version " << MPM_PACK_VERSION << "\n";
    ver = MPM_PACK_VERSION;
  }
  if (ver < 13 && G.tied != 0u) {         // #1669: free sides look right too
    opserr << "WARNING mpm restart pack -- version " << ver << " was requested, but `mpm tie` needs version 13 (the"
              " tied sides): writing version " << MPM_PACK_VERSION << "\n";
    ver = MPM_PACK_VERSION;
  }
  k.put(ver);
  k.put(G.ndm);
  for (int d = 0; d < 3; d++) k.put(G.x0[d]);
  k.put(G.h);
  for (int d = 0; d < 3; d++) k.put(G.n[d]);
  k.put(eng.par.basis); k.put(eng.par.flip); k.put(eng.par.damping); k.put(eng.par.masscut);
  k.put(eng.par.safety);
  for (int d = 0; d < 3; d++) k.put(eng.par.gravity[d]);
  for (int f = 0; f < 6; f++) { k.put(eng.fc.fixMask[f]); k.put(eng.fc.wallMu[f]); }
  k.put(theMode); k.put(masscutUser); k.put(ghostGamma); k.put(cutFactor); k.put(maxCutCount);
  k.put(rayAlphaM); k.put(rayBetaK);
  k.put(stepped); k.put(haveSnapshot); k.put(epoch); k.put(aborted); k.put((double)nextLatticeId);
  k.put(thickness); k.put(thicknessFixed); k.put(lambda);
  k.put(nodeBase); k.put(nextNodeTag); k.put(eleBase); k.put(basesSet); k.put(eles.empty() ? 0 : 1);
  k.put(nG2P); k.put(nAccepted); k.put(nRetries); k.put(nDomainChanges); k.put(nConnChanges);
  k.put(epochSteps);
  putParticles(k, eng.P);
  putParticles(k, snapshot);
  k.putv(elastic);
  k.putv(pforce);
  k.put((double)liveTag.size());
  for (const auto &kv : liveTag) { k.put((double)kv.first); k.put(kv.second); }
  k.put((double)gridVels.size());
  for (const GridVel &g : gridVels) {
    k.puts(g.name);
    for (int d = 0; d < 3; d++) { k.put(g.lo[d]); k.put(g.hi[d]); k.put(g.v[d]); }
    k.put(g.freeMask); k.put(g.start); k.put(g.track);
    k.putv(g.nodes); k.putv(g.force);
  }
  k.put((double)bodyNames.size());
  for (const auto &kv : bodyNames) { k.put(kv.first); k.puts(kv.second); }
  k.puts(unitL); k.puts(unitF); k.puts(unitT); k.puts(unitSystem); k.put(unitsFromFile);
  if (ver >= 2) k.putv(eng.bodyForce);             // WP-232i (B11); WP-249: none in version 1
  if (ver >= 3) k.put(eng.par.antiLocking);        // WP-232j (J13)
  if (ver >= 4) {                                   // WP-232k (D17, D10)
    for (const GridVel &g : gridVels) {
      k.put(g.translate); k.put(g.profiled ? 1 : 0); k.put(g.pT0); k.put(g.pTr); k.put(g.pT1);
      k.put(g.affine ? 1 : 0);
      for (int i = 0; i < 9; i++) k.put(g.L[i]);
      for (int d = 0; d < 3; d++) k.put(g.ref[d]);
    }
    k.put(sanisandStage);
    // review item 1: AMEND A1's per-tag HS stage, for a complete state record. WP-301: reachable
    // since mode F saves before its first step (D5); a body added after such a restore is still
    // checked against these stages by admitMaterial (AMEND A1), so the record must come back.
    k.put((double)hsWalked.size());
    for (const auto &kv : hsWalked) { k.put(kv.first); k.put(kv.second); }
  }
  if (ver >= 5) {                                   // WP-232l (P13)
    k.putv(eng.P.pw); k.putv(eng.P.pwd); k.putv(eng.P.pwdd);
    k.putv(snapshot.pw); k.putv(snapshot.pwd); k.putv(snapshot.pwdd);
    k.put(eng.par.smallKin); k.put(eng.par.pBlend); k.put(eng.par.pCut);
    k.put(piInitApplied ? 1 : 0); k.put(piPerpMax);                   // A' (ruling f69e450dd)
    k.putv(piC);                                                       // the q + pi invariant (ruling on 89718fdad)
    for (int f = 0; f < 6; f++) {
      k.put(eng.fc.pfixOn[f] ? 1 : 0); k.put(eng.fc.pfixVal[f]);
      k.put(eng.fc.plateOn[f] ? 1 : 0); k.put(eng.fc.plateF[f]); k.put(plateTag[f]);
    }
    k.put((double)twoPhase.size());
    for (const auto &kv : twoPhase) {
      const ladruno_mpm::TwoPhaseProps &t = kv.second;
      k.put(kv.first); k.put(t.Kf); k.put(t.n); k.put(t.rhoF);
      for (int d = 0; d < 3; d++) k.put(t.kbar[d]);
      k.put(t.alpha); k.put(t.Ks); k.put(t.stabMode); k.put(t.stabValue);
      k.put(t.fluidBodyGiven ? 1 : 0);
      for (int d = 0; d < 3; d++) k.put(t.fluidBody[d]);
    }
    k.put((double)tractions.size());
    for (const Traction &t : tractions) {
      k.puts(t.name); k.put(t.face);
      for (int d = 0; d < 3; d++) { k.put(t.lo[d]); k.put(t.hi[d]); k.put(t.t[d]); }
    }
  }
  if (ver >= 6) {                                   // WP-301 (D2; Round-1 Q3)
    // index 0 of `mpm debug contact`, then the rows in map order (A < B, the key)
    k.put((double)eng.contact.size());
    for (const auto &row : eng.contact) {
      k.put(row.first.first); k.put(row.first.second); k.put(row.second);
    }
    // indices 1-15, in contactQuery's order (LadrunoMPMCore.h); 16-21 are version 11's block
    const ladruno_mpm::Engine::ContactTally &c = eng.ctLast;
    k.put(c.accepted);
    k.put((double)c.nPair); k.put((double)c.nApproach); k.put((double)c.nStick);
    k.put((double)c.nZeroNormal); k.put((double)c.nRefused);
    k.put(c.Jn); k.put(c.Jt); k.put(c.W);
    k.put((double)eng.ctSteps); k.put(eng.ctJnCum); k.put(eng.ctJtCum); k.put(eng.ctWCum);
    k.put((double)c.nApproach2); k.put((double)c.nGapOpen);
    // the anti-locking path of the last accepted step and the epoch's counts (WP-232j F1)
    k.putv(eng.alFlag);
    k.put((double)eng.alAveraged); k.put((double)eng.alFallback);
  }
  if (ver >= 7) {                                   // WP-303 (#1299): WP-298's solver record
    // mfCfg verbatim, for a complete record. Seven of its fields are NOT what a step uses:
    // analyzeMatrixFree overwrites useOpenMP, quasiStatic, newmarkGamma/Beta (unless
    // newmarkExplicit), rayAlphaM, ghostGamma and massCutoff in cfgRun from the host's own fields
    // (packed above) and the user's integrator. A restore mismatch there is fixed on the host's
    // fields, never on these copies (NeDo's review of #1305).
    const ladruno_mpm::MFConfig &c = mfCfg;
    k.put(useMatrixFree ? 1 : 0);
    k.put(c.quasiStatic ? 1 : 0); k.put(c.newmarkGamma); k.put(c.newmarkBeta);
    k.put(c.newmarkExplicit ? 1 : 0); k.put(c.rayAlphaM); k.put(c.ghostGamma); k.put(c.massCutoff);
    k.put(c.tol); k.put(c.absTol); k.put(c.maxNewton); k.put(c.gmresRestart); k.put(c.maxRestarts);
    k.put(c.linTol); k.put(c.useExactTangent ? (c.tangentPinned ? 2 : 1) : 0);
    k.put(c.twoLevel ? 2 : (c.useBlockJacobi ? 1 : 0));   // 2: the WP-1483 trailer below; an older build reads node blocks
    k.put(c.useOpenMP ? 1 : 0); k.put(c.runTaylorTest ? 1 : 0);
    // the epoch's counters (`mpm info mf*`, `gridNodes`), so a restored run reports what the
    // uninterrupted one does
    k.put((double)mfNewtonTotal); k.put((double)mfKrylovTotal); k.put((double)mfResEvalsTotal);
    k.put((double)mfMatVecsTotal); k.put((double)mfFdFallbackTotal); k.put((double)mfNonMonotoneTotal);
    k.put((double)mfWallP2GUs); k.put((double)mfWallResUs); k.put((double)mfWallMatVecUs);
    k.put((double)mfLastActiveNodes);
  }
  if (ver >= 8) {                                   // WP-232n (§5.2): the seam rows
    k.put((double)seamRows.size());
    for (const auto &r : seamRows) {
      k.puts(r->name);
      k.put(r->kind);
      k.put((double)r->ties.size());
      for (const SeamTie &t : r->ties) k.put(t.fe);
      k.put((double)r->tiedMask);
      k.put(r->kAuto ? 1 : 0); k.put(r->alpha); k.put(r->kUser); k.put(r->enforce);
      k.put(r->born ? 1 : 0);
      if (r->kind == 0 && r->born)
        for (const SeamTie &t : r->ties) {
          const LadrunoMPMSeamTieState &st = t.st;
          k.put(t.eleTag); k.put(st.K); k.put(st.kResolved ? 1 : 0);
          for (int d = 0; d < 3; d++) k.put(st.s[d]);
          for (int d = 0; d < 3; d++) k.put(st.lam[d]);
          for (int d = 0; d < 3; d++) k.put(st.tConv[d]);
          for (int d = 0; d < 3; d++) k.put(st.gConv[d]);
        }
    }
    k.put(seamEleNext); k.put((double)nSeamRefusals);
  }
  if (ver >= 9) {                                   // WP-320 (section 7): the switch, then the gaps
    k.put(eng.par.opening);
    if (eng.par.opening)
      for (int p = 0; p < eng.P.size(); p++) k.put(this->particleOpening(p));
  }
  if (ver >= 10) k.put(tangentFull ? 1 : 0);        // WP-318 (section 6)
  if (ver >= 11) {                                  // WP-319 (A3.9, A4.5): 16-21 of `mpm debug contact`
    const ladruno_mpm::Engine::ContactTally &c = eng.ctLast;
    k.put(c.Ed); k.put(eng.ctEdCum);
    k.put((double)c.nFbGradient); k.put((double)c.nFbCentroid); k.put((double)eng.ctFallbackCum);
    k.put((double)c.nHeldFlat);
  }
  if (ver >= 12) {                                  // #1639: `mpm baseAcceleration`
    k.put((double)baseRows.size());
    for (const BaseRow &r : baseRows) {
      k.put(r.axis); k.put(r.factor); k.put(r.t0); k.put(r.entered ? 1 : 0);
      k.put(r.ts->getClassTag()); k.put(r.ts->getDbTag());
    }
    for (double q : baseVel) k.put(q);
  }
  if (ver >= 13) k.put((double)G.tied);             // #1669: `mpm tie`, the last versioned block
  // WP-1483: written only with `-precond twoLevel`, and always the LAST record, after those of any later
  // version: a reader that does not know it (an older build) stops before it and runs on node blocks.
  if (ver >= 7 && mfCfg.twoLevel) {
    k.put(mfCfg.coarseIncrements ? 1 : 0); k.put(mfCfg.coarseAfter);
    k.put((double)eng.mfPrev.size());
    for (const ladruno_mpm::Engine::MFIncrement &q : eng.mfPrev) { k.putv(q.ext); k.putv(q.u); }
    k.put((double)mfCoarseBuildsTotal); k.put((double)mfCoarseFallbackTotal); k.put(mfCoarseDofs);
    k.put((double)mfWallCoarseUs);
  }
  out.resize((int)k.d.size());
  for (int i = 0; i < (int)k.d.size(); i++) out(i) = k.d[i];
  return 0;
}

// WP-301 round 5: what unpackState would refuse from the version and the mode alone, checked
// before recvSelf touches the live host. theMode is payload index 29 for every version (the
// fields before it have no version branch: ver, ndm, x0[3], h, n[3], basis, flip, damping,
// masscut, safety, gravity[3], 6 x (fixMask, wallMu)).
int
LadrunoMPMPattern::peekPack(const Vector &in) const
{
  if (in.Size() < 30) return -1;
  const int ver = (int)in(0);
  if (!packVersionKnown(ver)) { packVersionRefused(ver); return -1; }
  if (ver < 6 && (int)in(29) == (int)MODE_EXPLICIT) {        // WP-301 (D3)
    opserr << "ERROR mpm restart pack -- version " << ver << " names mode F (explicit), but no build"
              " before version 6 could write a mode-F pack: refused as corrupt\n";
    return -1;
  }
  return 0;
}

int
LadrunoMPMPattern::unpackState(const Vector &in)
{
  Unpacker u(in);
  const int ver = (int)u.get();
  // WP-232j (J13): 2 restores as off. WP-249 (#1103 item 2): 1 (ladruno-v20261116) restores with
  // no body force -- its layout is version 2's without it (elements: hdr(8) 0 reads as ndm)
  if (!packVersionKnown(ver)) { packVersionRefused(ver); return -1; }
  int ndm = (int)u.get();
  double x0[3], h;
  int n[3];
  for (int d = 0; d < 3; d++) x0[d] = u.get();
  h = u.get();
  for (int d = 0; d < 3; d++) n[d] = (int)u.get();
  std::string err;
  eng.clearParticles();
  const unsigned tieHad = eng.grid.tied;            // #1669: of a live host; setGrid clears it for every version
  if (!eng.setGrid(ndm, x0, h, n, err)) return -1;
  {
    const int b = (int)u.get();
    if (b < (int)ladruno_mpm::BASIS_GIMP || b > (int)ladruno_mpm::BASIS_BSPLINE3) return -1;
    eng.par.basis = (ladruno_mpm::Basis)b;
  }
  eng.par.flip = u.get(); eng.par.damping = u.get(); eng.par.masscut = u.get(); eng.par.safety = u.get();
  for (int d = 0; d < 3; d++) eng.par.gravity[d] = u.get();
  for (int f = 0; f < 6; f++) { eng.fc.fixMask[f] = (unsigned)u.get(); eng.fc.wallMu[f] = u.get(); }
  theMode = (Mode)(int)u.get(); masscutUser = u.get() != 0.0; ghostGamma = u.get();
  if (ver < 6 && theMode == MODE_EXPLICIT) {        // WP-301 (D3)
    opserr << "ERROR mpm restart pack -- version " << ver << " names mode F (explicit), but no build"
              " before version 6 could write a mode-F pack: refused as corrupt\n";
    return -1;
  }
  cutFactor = u.get(); maxCutCount = (int)u.get(); rayAlphaM = u.get(); rayBetaK = u.get();
  stepped = u.get() != 0.0; haveSnapshot = u.get() != 0.0; epoch = (int)u.get();
  aborted = u.get() != 0.0; nextLatticeId = (int64_t)u.get();
  thickness = u.get(); thicknessFixed = u.get() != 0.0; lambda = u.get();
  nodeBase = (int)u.get(); nextNodeTag = (int)u.get(); eleBase = (int)u.get(); basesSet = u.get() != 0.0;
  elementsRestored = u.get() != 0.0;
  nG2P = (long)u.get(); nAccepted = (long)u.get(); nRetries = (long)u.get();
  nDomainChanges = (long)u.get(); nConnChanges = (long)u.get(); epochSteps = (long)u.get();
  ladruno_mpm::Particles P;
  getParticles(u, P);
  eng.setParticles(P);
  getParticles(u, snapshot);
  u.getv(elastic);
  u.getv(pforce);
  liveTag.clear();
  liveTags.clear();
  const int nl = (int)u.get();
  for (int i = 0; i < nl && !u.bad; i++) {
    const long x = (long)u.get();
    liveTag[x] = (int)u.get();
    liveTags.insert(liveTag[x]);
  }
  // #1639: a restore can reach a live host that has rows. They go for every version, and those of the pack come with
  // the block of version 12
  const std::string baseHad = baseAxes();
  clearBaseAcceleration();
  baseRowsIn.clear();
  for (double &q : baseVel) q = 0.0;
  gridVels.clear();
  const int ng = (int)u.get();
  for (int i = 0; i < ng && !u.bad; i++) {
    GridVel g;
    g.name = u.gets();
    for (int d = 0; d < 3; d++) { g.lo[d] = u.get(); g.hi[d] = u.get(); g.v[d] = u.get(); }
    g.freeMask = (unsigned)u.get(); g.start = u.get(); g.track = (int)u.get();
    u.getv(g.nodes); u.getv(g.force);
    gridVels.push_back(g);
  }
  bodyNames.clear();
  const int nb = (int)u.get();
  for (int i = 0; i < nb && !u.bad; i++) { const int id = (int)u.get(); bodyNames[id] = u.gets(); }
  unitL = u.gets(); unitF = u.gets(); unitT = u.gets(); unitSystem = u.gets();
  unitsFromFile = u.get() != 0.0;
  if (ver >= 2) u.getv(eng.bodyForce);
  else eng.bodyForce.clear();
  eng.par.antiLocking = (ver >= 3) ? ((int)u.get() != 0 ? 1 : 0) : 0;
  sanisandStage = 0;
  hsWalked.clear();
  if (ver >= 4) {                                   // WP-232k (D17, D10)
    for (GridVel &g : gridVels) {
      g.translate = (int)u.get(); g.profiled = u.get() != 0.0;
      g.pT0 = u.get(); g.pTr = u.get(); g.pT1 = u.get();
      g.affine = u.get() != 0.0;
      for (int i = 0; i < 9; i++) g.L[i] = u.get();
      for (int d = 0; d < 3; d++) g.ref[d] = u.get();
    }
    sanisandStage = (int)u.get();
    const int nh = (int)u.get();                    // review item 1: AMEND A1's HS stages
    for (int i = 0; i < nh && !u.bad; i++) {
      const int tag = (int)u.get();
      hsWalked[tag] = (int)u.get();
    }
  }
  // WP-232l (P13): a pack below 5 has no pore pressures: they restore as 0 and no body is
  // two-phase, so nothing can run on a wrong state
  twoPhase.clear();
  tractions.clear();
  tractionLoads.clear();
  eng.par.smallKin = 0;
  eng.par.pBlend = 1.0;
  piInitApplied = false;
  piPerpMax = 0.0;
  piC.clear();
  pendValid = pendFirst = false;
  pendPiPerp.clear();
  pendPiC.clear();
  eng.par.pCut = 5.0e-2;
  for (int f = 0; f < 6; f++) {
    eng.fc.pfixOn[f] = false; eng.fc.pfixVal[f] = 0.0;
    eng.fc.plateOn[f] = false; eng.fc.plateF[f] = 0.0; plateTag[f] = 0;
  }
  {
    const size_t N = eng.P.id.size(), Ns = snapshot.id.size();
    eng.P.pw.assign(N, 0.0); eng.P.pwd.assign(N, 0.0); eng.P.pwdd.assign(N, 0.0);
    snapshot.pw.assign(Ns, 0.0); snapshot.pwd.assign(Ns, 0.0); snapshot.pwdd.assign(Ns, 0.0);
  }
  if (ver >= 5) {
    u.getv(eng.P.pw); u.getv(eng.P.pwd); u.getv(eng.P.pwdd);
    u.getv(snapshot.pw); u.getv(snapshot.pwd); u.getv(snapshot.pwdd);
    eng.par.smallKin = (int)u.get();
    eng.par.pBlend = u.get();
    eng.par.pCut = u.get();
    piInitApplied = u.get() != 0.0;                                   // A': a restart never re-applies
    piPerpMax = u.get();
    u.getv(piC);                                                      // pi_c: p - pi_c is q
    for (int f = 0; f < 6; f++) {
      eng.fc.pfixOn[f] = u.get() != 0.0; eng.fc.pfixVal[f] = u.get();
      eng.fc.plateOn[f] = u.get() != 0.0; eng.fc.plateF[f] = u.get(); plateTag[f] = (int)u.get();
    }
    const int nt = (int)u.get();
    for (int i = 0; i < nt && !u.bad; i++) {
      ladruno_mpm::TwoPhaseProps t;
      const int body = (int)u.get();
      t.Kf = u.get(); t.n = u.get(); t.rhoF = u.get();
      for (int d = 0; d < 3; d++) t.kbar[d] = u.get();
      t.alpha = u.get(); t.Ks = u.get(); t.stabMode = (int)u.get(); t.stabValue = u.get();
      t.fluidBodyGiven = u.get() != 0.0;
      for (int d = 0; d < 3; d++) t.fluidBody[d] = u.get();
      twoPhase[body] = t;
    }
    const int nr = (int)u.get();
    for (int i = 0; i < nr && !u.bad; i++) {
      Traction t;
      t.name = u.gets();
      t.face = (int)u.get();
      for (int d = 0; d < 3; d++) { t.lo[d] = u.get(); t.hi[d] = u.get(); t.t[d] = u.get(); }
      tractions.push_back(t);
    }
  }
  // WP-301 (D2, D3; Round-1 Q3): a pack below 6 restores with no rows, zero tallies, contact
  // record off and no anti-locking record. Cleared here for every version, so a restore without
  // `wipe` never keeps the live host's rows.
  eng.contact.clear();
  eng.contactResetTallies();
  eng.contactRecord = false;
  heldFrictionSaid = false;                        // WP-319 (A4.5): a restored run says it once again
  eng.alFlag.clear();
  eng.alAveraged = eng.alFallback = 0;
  int nc = 0;                                      // the pack's contact rows
  if (ver >= 6) {
    nc = (int)u.get();
    if (nc < 0) return -1;
    // WP-301 round 5: read into a local map, moved in only when every row is valid
    std::map<std::pair<int, int>, double> rows;
    for (int i = 0; i < nc && !u.bad; i++) {
      const int A = (int)u.get(), B = (int)u.get();
      const double mu = u.get();
      const std::pair<int, int> key(A, B);
      if (!(A < B) || !(mu >= 0.0) || !std::isfinite(mu) || rows.count(key) != 0) {
        opserr << "ERROR mpm restart pack -- contact row " << i << " (" << A << ", " << B << ", mu "
               << mu << ") is not a valid row: refused as corrupt\n";
        return -1;
      }
      rows[key] = mu;
    }
    if (u.bad) return -1;
    eng.contact.swap(rows);
    ladruno_mpm::Engine::ContactTally &c = eng.ctLast;
    c.accepted = (int)u.get();
    c.nPair = (long)u.get(); c.nApproach = (long)u.get(); c.nStick = (long)u.get();
    c.nZeroNormal = (long)u.get(); c.nRefused = (long)u.get();
    c.Jn = u.get(); c.Jt = u.get(); c.W = u.get();
    eng.ctSteps = (long)u.get(); eng.ctJnCum = u.get(); eng.ctJtCum = u.get(); eng.ctWCum = u.get();
    c.nApproach2 = (long)u.get(); c.nGapOpen = (long)u.get();
    if (LADRUNO_MUTATE_MPM == ladruno_mpm::MUT_R_NOTALLY) eng.contactResetTallies();   // G1m (ii)
    if (LADRUNO_MUTATE_MPM == ladruno_mpm::MUT_R_NOROWS) eng.contact.clear();          // G1m (iii)
    u.getv(eng.alFlag);
    eng.alAveraged = (long)u.get();
    eng.alFallback = (long)u.get();
  }
  // WP-303 (#1299): a pack below 7 has no solver record: the assembled (direct) solver and the
  // default MFConfig, set for every version so a restore without `wipe` never keeps the live
  // host's. Mode A says so (the ruling on #1299: never silently).
  useMatrixFree = false;
  mfCfg = ladruno_mpm::MFConfig();
  mfNewtonTotal = mfKrylovTotal = mfResEvalsTotal = 0;
  mfMatVecsTotal = mfFdFallbackTotal = mfNonMonotoneTotal = 0;
  mfWallP2GUs = mfWallResUs = mfWallMatVecUs = 0;
  mfLastActiveNodes = 0;
  clearCoarseRecord();                              // WP-1483
  if (ver >= 7) {
    ladruno_mpm::MFConfig c;
    const bool on = u.get() != 0.0;
    c.quasiStatic = u.get() != 0.0; c.newmarkGamma = u.get(); c.newmarkBeta = u.get();
    c.newmarkExplicit = u.get() != 0.0; c.rayAlphaM = u.get(); c.ghostGamma = u.get();
    c.massCutoff = u.get();
    c.tol = u.get(); c.absTol = u.get(); c.maxNewton = (int)u.get(); c.gmresRestart = (int)u.get();
    c.maxRestarts = (int)u.get();
    c.linTol = u.get();
    const double jvp = u.get();                     // WP-1478: 0 fd, 1 tangent, 2 `-jvp tangent` given
    c.useExactTangent = jvp != 0.0; c.tangentPinned = jvp == 2.0;
    const double prec = u.get();                    // WP-1483: 0 diag, 1 block, 2 twoLevel
    c.useBlockJacobi = prec != 0.0; c.twoLevel = prec == 2.0;
    c.useOpenMP = u.get() != 0.0; c.runTaylorTest = u.get() != 0.0;
    mfNewtonTotal = (long)u.get(); mfKrylovTotal = (long)u.get(); mfResEvalsTotal = (long)u.get();
    mfMatVecsTotal = (long)u.get(); mfFdFallbackTotal = (long)u.get(); mfNonMonotoneTotal = (long)u.get();
    mfWallP2GUs = (long long)u.get(); mfWallResUs = (long long)u.get(); mfWallMatVecUs = (long long)u.get();
    mfLastActiveNodes = (int)u.get();
    // the flag is restored in mode F too: `mpm solver matrixFree` (or `mode implicit -matrixFree`
    // then `mode explicit`) leaves it set and dormant on a mode-F host, which saves it (review of
    // #1305, finding 1). Its materials travel in the host's record either way.
    useMatrixFree = on;
    mfCfg = c;
  } else if (theMode != MODE_EXPLICIT) {
    opserr << "WARNING mpm restart pack -- version " << ver << " carries no solver record (pack"
              " version 7, WP-303): mode A restores on the assembled (direct) solver with the"
              " default matrix-free configuration\n";
  }
  // WP-232n (§5.3): a pack below 8 restores with no seam rows; cleared for every version, so a
  // restore without `wipe` never keeps the live host's rows. Read into locals, moved in only
  // when every row is valid.
  seamClearRows();
  if (ver >= 8) {
    const int nRows = (int)u.get();
    if (nRows < 0) return -1;
    std::vector<std::unique_ptr<SeamRow>> rows;
    std::set<std::string> names;
    std::set<int> fes;
    for (int i = 0; i < nRows && !u.bad; i++) {
      std::unique_ptr<SeamRow> r(new SeamRow());
      r->name = u.gets();
      r->kind = (int)u.get();
      const int nn = u.count();
      if (nn < 1 || r->name.empty() || (r->kind != 0 && r->kind != 1) || names.count(r->name) != 0) {
        opserr << "ERROR mpm restart pack -- seam row " << i << " is not a valid row: refused as corrupt\n";
        return -1;
      }
      names.insert(r->name);
      r->ties.resize(nn);
      for (int j = 0; j < nn && !u.bad; j++) {
        r->ties[j].fe = (int)u.get();
        if (!fes.insert(r->ties[j].fe).second) {
          opserr << "ERROR mpm restart pack -- seam row '" << r->name.c_str() << "' repeats FE node "
                 << r->ties[j].fe << ": refused as corrupt\n";
          return -1;
        }
      }
      r->tiedMask = (unsigned)u.get();
      r->kAuto = u.get() != 0.0; r->alpha = u.get(); r->kUser = u.get(); r->enforce = (int)u.get();
      r->born = u.get() != 0.0;
      for (SeamTie &t : r->ties) t.st.enforce = r->enforce;
      if (r->kind == 0 && r->born)
        for (SeamTie &t : r->ties) {
          LadrunoMPMSeamTieState &st = t.st;
          t.eleTag = (int)u.get(); st.K = u.get(); st.kResolved = u.get() != 0.0;
          for (int d = 0; d < 3; d++) st.s[d] = u.get();
          for (int d = 0; d < 3; d++) st.lam[d] = u.get();
          for (int d = 0; d < 3; d++) st.tConv[d] = u.get();
          for (int d = 0; d < 3; d++) st.gConv[d] = u.get();
        }
      rows.push_back(std::move(r));
    }
    const int nextTag = (int)u.get();
    const long nRef = (long)u.get();
    if (u.bad) return -1;
    seamRows.swap(rows);
    seamEleNext = nextTag;
    nSeamRefusals = nRef;
  }
  // WP-320 (section 7): a pack below 9 has no gaps: the switch restores off, for every version set
  // here so a restore without `wipe` never keeps the live host's. The gaps wait in restoredGap until
  // the materials are there (restoreOpenings).
  eng.par.opening = 0;
  restoredGap.clear();
  if (ver >= 9) {
    const int on = (int)u.get();
    if (on != 0 && on != 1) return -1;
    if (on)
      for (int p = 0; p < eng.P.size() && !u.bad; p++) {
        const double g = u.get();
        if (!(g >= 0.0) || !std::isfinite(g)) {
          opserr << "ERROR mpm restart pack -- the gap of particle " << p << " (" << g
                 << ") is not a volume strain >= 0: refused as corrupt\n";
          return -1;
        }
        restoredGap.push_back(g);
      }
    if (!u.bad) eng.par.opening = on;
  }
  // WP-318 (section 6): a pack older than 10 was saved by a build whose only matrix is `reduced`, so
  // mode A under `kinematics hypo` goes on with it and says so. Mode F, `kinematics small` and a
  // matrix-free host with `-jvp fd`, which builds no matrix, never use the setting and get the default
  // (Amendment 4, P3): a later `mpm reset` and `mpm kinematics hypo` would otherwise run on `reduced`
  // without a word, and `mpm analyze` would name a setting that the user never gave. In mode A only the
  // cut-off's part is said then, where it applies (Amendment 3, F4). Set for every version, so a restore
  // without `wipe` never keeps the live host's.
  if (ver >= 10) {
    tangentFull = u.get() != 0.0;
  } else {
    tangentFull = TANGENT_FULL_DEFAULT;
    if (theMode != MODE_EXPLICIT && !u.bad) {
      const bool used = eng.par.smallKin == 0 && !(useMatrixFree && !mfCfg.useExactTangent);
      if (used) tangentFull = false;
      bool equal = true;
      for (double m : eng.P.m) if (m != eng.P.m[0]) equal = false;
      const std::string cut = equal ? "" : "the mass cut-off now compares weights, not masses, so the"
                                           " active grid nodes may differ";
      if (used)
        opserr << "WARNING mpm restart pack -- version " << ver << " carries no tangent setting (pack"
                  " version 10, WP-318): mode A restores with 'mpm tangent reduced', the matrix it"
                  " ran with"
               << (equal ? "" : "; ") << cut.c_str() << "\n";
      else if (!equal)
        opserr << "WARNING mpm restart pack -- version " << ver << " is older than version 10"
                  " (WP-318): " << cut.c_str() << "\n";
    }
  }
  // WP-319 (A3.9, A4.5): a pack below 11 leaves the zeros of contactResetTallies above
  if (ver >= 11) {
    ladruno_mpm::Engine::ContactTally &c = eng.ctLast;
    c.Ed = u.get(); eng.ctEdCum = u.get();
    c.nFbGradient = (long)u.get(); c.nFbCentroid = (long)u.get();
    eng.ctFallbackCum = (long long)u.get();
    c.nHeldFlat = (long)u.get();                   // A4.5
    if (LADRUNO_MUTATE_MPM == ladruno_mpm::MUT_R_NOTALLY) eng.contactResetTallies();   // G1m (ii)
  }
  if (ver >= 12) {                                  // #1639: the series follow the pack (recvSelfBody)
    const int nr = u.count();
    std::set<int> axes;
    for (int i = 0; i < nr && !u.bad; i++) {
      BaseRowIn q;
      q.row.axis = (int)u.get(); q.row.factor = u.get(); q.row.t0 = u.get(); q.row.entered = u.get() != 0.0;
      q.seriesClass = (int)u.get(); q.seriesDb = (int)u.get();
      if (q.row.axis < 0 || q.row.axis >= ndm || !axes.insert(q.row.axis).second || !std::isfinite(q.row.factor) ||
          !std::isfinite(q.row.t0)) {
        opserr << "ERROR mpm restart pack -- row " << i << " of `mpm baseAcceleration` (axis " << q.row.axis
               << ", factor " << q.row.factor << ", start " << q.row.t0 << ") is not a valid row: refused as corrupt\n";
        return -1;
      }
      baseRowsIn.push_back(std::move(q));
    }
    for (double &q : baseVel) q = u.get();
  }
  if (ver >= 13) {                                  // #1669
    const double m = u.get();
    bool good = m >= 0.0 && m < (double)(1u << ndm) && m == std::floor(m);
    for (int d = 0; d < ndm && good; d++)
      if (((unsigned)m >> d) & 1u) good = n[d] == 1 || n[d] >= 4;
    if (!u.bad && !good) {
      opserr << "ERROR mpm restart pack -- the tied axes (" << m << ") do not fit this grid: refused as corrupt\n";
      return -1;
    }
    if (!u.bad) eng.grid.tied = (unsigned)m;
  }
  if (mfCfg.twoLevel) {                             // WP-1483: the last record of the pack (packState)
    mfCfg.coarseIncrements = u.get() != 0.0;
    mfCfg.coarseAfter = (int)u.get();
    const int nq = (int)u.get();
    if (nq < 0 || nq > 3) return -1;
    for (int i = 0; i < nq && !u.bad; i++) {
      ladruno_mpm::Engine::MFIncrement q;
      u.getv(q.ext); u.getv(q.u);
      if (q.u.size() != q.ext.size() * (size_t)ndm) return -1;
      eng.mfPrev.push_back(q);
    }
    mfCoarseBuildsTotal = (long)u.get(); mfCoarseFallbackTotal = (long)u.get(); mfCoarseDofs = (int)u.get();
    mfWallCoarseUs = (long long)u.get();
  }
  if (u.bad || u.i != in.Size()) {                  // #1505: every version is read to its last number, and no further
    opserr << "ERROR mpm restart pack -- version " << ver << ", " << in.Size() << " numbers: "
           << (u.bad ? "it ends early" : "it has numbers left over") << " (" << u.i << " read): refused as corrupt\n";
    return -1;
  }
  if (ver < 11 && nc > 0)                          // A4.5: another contact law from here on
    opserr << "WARNING mpm restart pack -- version " << ver << " is older than 11 and carries " << nc
           << " contact row(s): the run goes on with the closest-point contact normal (WP-319), not"
              " with the normal of the run that wrote the pack; the contact tallies 16 to 21 start"
              " at 0\n";
  if (!baseHad.empty() && baseRowsIn.empty())      // #1639: a model that no longer shakes looks right
    opserr << "WARNING mpm restart pack -- the saved model has no `mpm baseAcceleration`: the rows on "
           << baseHad.c_str() << " are removed; give them again\n";
  if (tieHad != 0u && eng.grid.tied == 0u)         // #1669: the run would go on with free sides, and look right
    opserr << "WARNING mpm restart pack -- the saved model has no mpm tie: the tie on " << tieAxes(tieHad).c_str()
           << " is removed; give it again after mpm reset\n";
  for (int f = 0; f < 6; f++) if (plateTag[f] != 0) liveTags.insert(plateTag[f]);
  // review item 3: a pack older than 4 has no stage record; relinkElements refuses it if the
  // restored particle materials are soil (they are reachable only after the relink)
  restoredPackVersion = ver;
  // WP-232k (S6): the restored particle materials carry their flipped state (LadrunoSANISAND
  // restores mFlipSeen, LadrunoSANISAND.cpp:2659-2667), but SANISAND's class-wide flag is a
  // process static that `wipe` zeroed: re-assert it, so the restored run continues bit for bit
  // (a walk would re-run Elastic2Plastic on a mid-stage-1 state). Review item 2: only for a
  // pack that read cleanly.
  if (sanisandStage != 0) LadrunoSANISAND::ladrunoRestoreStageFlag(sanisandStage);
  // the per-step SPs are rebuilt by the next step; in mode A the materials live in the
  // restored elements (relinked at the next `mpm analyze`), in mode F they follow this pack in
  // the host's own record (LadrunoMPMPattern::recvSelf, WP-301 D1).
  // #1539: a live host (no `wipe`, no step since the save) still has the SPs of its last step in the
  // pattern, so hostSPTags keeps their tags: cleared, it left them there for the rest of the run, beside
  // the new ones. They are not deleted here, because the analysis the user kept may point at them
  // until its next look at the Domain. Without lastSpec they are stale: the next step removes them
  // before it raises the Domain's stamp, and so do `mpm reset` and the destructor.
  lastSpec.clear();
  eles.clear();
  matOwnedByEle.clear();
  mats.assign(eng.P.size(), (NDMaterial *)0);
  return 0;
}
