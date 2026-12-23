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

// Ladruno WP-192 -- see LadrunoThreadedAssembly.h for the strategy.

#include <LadrunoThreadedAssembly.h>
#include <LadrunoFastScatter.h>   // Ladruno WP-260f2 (Contract #4)
#include <LadrunoThreads.h>
#include <AnalysisModel.h>
#include <LinearSOE.h>
#include <Integrator.h>
#include <FE_Element.h>
#include <FE_EleIter.h>
#include <Domain.h>
#include <Node.h>
#include <NodeIter.h>
#include <Element.h>
#include <Matrix.h>
#include <Vector.h>
#include <ID.h>
#include <OPS_Globals.h>
#include <profiler/Profiler.h>
#include <profiler/ProfilerMacros.h>   // Ladruno WP-260a: coarse compute/scatter split
#include <vector>
#include <string.h>

namespace {

// One parallel compute pass over a segment fes[0, n).
struct LadrunoFECtx {
  FE_Element **fes;
  Integrator *integ;
  int kind;
  Element *active;                        // the master's ops_TheActiveElement
  std::vector<std::vector<double> > *slots;
  std::vector<int> *dims;
};

int
ladrunoFEBody(int k, void *c)
{
  LadrunoFECtx *ctx = (LadrunoFECtx *)c;
  // The serial tangent/residual loops never touch ops_TheActiveElement, so a
  // material reading it there sees whatever Domain::update left behind; give
  // every worker that same value (it is thread_local, WP-107).
  ops_TheActiveElement = ctx->active;
  FE_Element *fe = ctx->fes[k];
  std::vector<double> &slot = (*ctx->slots)[k];
  if (ctx->kind == LADRUNO_FE_TANGENT) {
    const Matrix &K = fe->getTangent(ctx->integ);
    const int nr = K.noRows(), nc = K.noCols();
    slot.resize((size_t)nr * (size_t)nc);
    for (int j = 0; j < nc; j++)
      for (int i = 0; i < nr; i++)
        slot[(size_t)j * nr + i] = K(i, j);      // column-major, as Matrix
    (*ctx->dims)[2 * k] = nr;
    (*ctx->dims)[2 * k + 1] = nc;
  } else {
    const Vector &R = fe->getResidual(ctx->integ);
    const int n = R.Size();
    slot.resize((size_t)n);
    for (int i = 0; i < n; i++)
      slot[i] = R(i);
    (*ctx->dims)[2 * k] = n;
    (*ctx->dims)[2 * k + 1] = 1;
  }
  return 0;
}

// The announcement latch: once per (FE count, safe count, threads, owners, kind).
struct LadrunoFEAnnounce {
  int nFE, nSafe, nThreads, nOwners;
  LadrunoFEAnnounce() : nFE(-1), nSafe(-1), nThreads(-1), nOwners(-1) {}
};
LadrunoFEAnnounce ladrunoFEAnnounced[2];

} // namespace

bool
ladrunoThreadedFELoop(AnalysisModel *theModel, LinearSOE *theSOE,
                      Integrator *theIntegrator, int kind,
                      int failCode, const char *who, int &result)
{
  const char *why = 0;
  const int nThreads = ladruno_loopThreads(&why);
  if (nThreads <= 1)
    return false;                  // Domain::update already announced why
  if (!ladruno_loopEnabled(kind == LADRUNO_FE_TANGENT ? LADRUNO_LOOP_TANGENT : LADRUNO_LOOP_RESIDUAL))
    return false;                  // WP-192 diagnostic mask (LADRUNO_THREADS_LOOPS)
  if (theModel == 0 || theSOE == 0)
    return false;
  if (ops_profiler::theProfiler().deep())
    return false;                  // H6, announced by Domain::update

  // H3 / R20-1: snapshot the shared mutable FE cursor and decide thread safety
  // BEFORE requesting the threaded scatter plan. If nFE < 2 or nSafe < 2, we
  // decline without touching the single-entry LadrunoFastScatterPlan cache so
  // the serial fallback's nOwners=1 plan is never evicted and rebuilt twice per
  // assembly.
  std::vector<FE_Element *> fes;
  {
    FE_EleIter &it = theModel->getFEs();
    FE_Element *fe;
    while ((fe = it()) != 0)
      fes.push_back(fe);
  }
  const int nFE = (int)fes.size();
  if (nFE < 2)
    return false;

  // Per-FE opt-in. ladrunoThreadSafeFE() also allocates the element's Rayleigh
  // pool slot (serially), so it is evaluated here, before any thread starts.
  std::vector<char> safe(nFE, 0);
  int nSafe = 0;
  int firstUnsafe = -1;
  for (int i = 0; i < nFE; i++) {
    if (fes[i]->ladrunoThreadSafeFE()) {
      safe[i] = 1;
      nSafe++;
    } else if (firstUnsafe < 0)
      firstUnsafe = i;
  }
  if (nSafe < 2)
    return false;

  // Ladruno WP-260f2 / WP-260f3 (Contract #4, R20-1): request the threaded
  // bucket scatter plan only once committed to running the threaded loop.
  const LadrunoFastScatterPlan *scatterPlan =
      (kind == LADRUNO_FE_TANGENT) ? ladrunoGetFastScatterPlan(theModel, theSOE, nThreads) : nullptr;
  if (scatterPlan != nullptr && scatterPlan->fes != fes)
    scatterPlan = nullptr;
  const bool parallelScatter =
      (kind == LADRUNO_FE_TANGENT && scatterPlan != nullptr && scatterPlan->nOwners >= 2);

  // H4: Node's trial-state getters allocate lazily on first touch.
  Domain *theDomain = theModel->getDomainPtr();
  if (theDomain != 0) {
    NodeIter &nIt = theDomain->getNodes();
    Node *nd;
    while ((nd = nIt()) != 0) {
      nd->getTrialDisp();
      nd->getTrialVel();
      nd->getTrialAccel();
    }
  }

  const int announcedOwners = parallelScatter ? scatterPlan->nOwners : 1;
  LadrunoFEAnnounce &a = ladrunoFEAnnounced[kind == LADRUNO_FE_TANGENT ? 0 : 1];
  if (a.nFE != nFE || a.nSafe != nSafe || a.nThreads != nThreads || a.nOwners != announcedOwners) {
    a.nFE = nFE; a.nSafe = nSafe; a.nThreads = nThreads; a.nOwners = announcedOwners;
    opserr << "ladrunoThreads: element " << (kind == LADRUNO_FE_TANGENT ? "tangent" : "residual")
           << " loop threaded on " << nThreads << " threads: " << nSafe << " of " << nFE
           << " FE_Elements computed in parallel, "
           << (parallelScatter ? "scattered in parallel by row owner (bit-identical)"
                               : "scattered in serial order");
    if (firstUnsafe >= 0) {
      Element *e = fes[firstUnsafe]->getElement();
      opserr << "; " << (nFE - nSafe) << " run serially in place (first: FE "
             << fes[firstUnsafe]->getTag();
      if (e != 0)
        opserr << ", element " << e->getTag() << " classTag " << e->getClassTag();
      else
        opserr << ", a constraint FE";
      opserr << ")";
    }
    opserr << "\n";
  }

  // Chunk: large enough to amortise the fork/join, small enough to keep the
  // slot buffer L3-resident. R18-2 in-fork sweep {768, 512, 256} at 4T and 12T
  // showed C = 256 wins across DP 20x20x10, DP 16x16x8, and HS 8x8x5 under
  // parallel scatter while cutting slot RAM 3x (10.5 MiB vs 31.5 MiB on DP20).
  // R20-B: scale above 12T as max(256, 20 * nThreads) so ladruno_parallelFor's
  // dynamic(4) schedule keeps at least 5 blocks/thread for load balancing at
  // 32T/64T (measured through 12T, where 20 * nThreads <= 240 keeps C = 256).
  const int C = parallelScatter
      ? ((nThreads * 20 > 256) ? nThreads * 20 : 256)
      : ((nThreads * 64 < 512) ? 512 : nThreads * 64);
  static std::vector<std::vector<double> > slots;   // master-owned; reused
  static std::vector<const double *> slotPtrs;      // master-owned; reused
  static std::vector<int> dims;
  if ((int)slots.size() < C)
    slots.resize(C);
  if ((int)slotPtrs.size() < C)
    slotPtrs.resize(C);
  if ((int)dims.size() < 2 * C)
    dims.resize(2 * C);

  Element *active = ops_TheActiveElement;
  result = 0;
  int i = 0;
  while (i < nFE) {
    if (!safe[i]) {
      FE_Element *fe = fes[i];
      if (kind == LADRUNO_FE_TANGENT) {
        const Matrix &K = fe->getTangent(theIntegrator);
        int addRes = 0;
        const int mapNr = (scatterPlan != nullptr)
            ? scatterPlan->stencilNr(static_cast<std::size_t>(i)) : 0;
        if (mapNr > 0 && K.noRows() == mapNr && K.noCols() == mapNr) {
          const double *mPtr = &const_cast<Matrix &>(K)(0, 0);
          addRes = ladrunoScatterElementSerial(*scatterPlan, static_cast<std::size_t>(i),
                                               mPtr, mapNr, theSOE, 1.0);
        } else {
          addRes = theSOE->addA(K, fe->getID());
        }
        if (addRes < 0) {
          opserr << who << " failed in addA for ID " << fe->getID();
          result = failCode;
        }
      } else {
        const Vector &R = fe->getResidual(theIntegrator);
        if (theSOE->addB(R, fe->getID()) < 0) {
          opserr << who << " failed in addB for ID " << fe->getID();
          result = failCode;
        }
      }
      i++;
      continue;
    }
    int j = i;
    while (j < nFE && safe[j] && j - i < C)
      j++;
    const int chunkCount = j - i;

    LadrunoFECtx ctx;
    ctx.fes = const_cast<FE_Element **>(&fes[i]);
    ctx.integ = theIntegrator;
    ctx.kind = kind;
    ctx.active = active;
    ctx.slots = &slots;
    ctx.dims = &dims;
    // Ladruno WP-260a: coarse split between parallel element compute and scatter
    // (rule H6 at :115 untouched).
    { OPS_PROFILE_SCOPE(kind == LADRUNO_FE_TANGENT ? "fe.tan.compute" : "fe.res.compute");
      ladruno_parallelFor(chunkCount, nThreads, 4, &ladrunoFEBody, &ctx, 0);
    }

    // Ladruno WP-260f3: row-owned parallel bucket scatter (bit-identical to
    // serial element order) when supported by the SOE and enabled, otherwise
    // ordered serial scatter.
    { OPS_PROFILE_SCOPE(kind == LADRUNO_FE_TANGENT ? "fe.tan.scatter" : "fe.res.scatter");
    bool scatteredParallel = false;
    if (parallelScatter) {
      for (int k = 0; k < chunkCount; k++)
        slotPtrs[k] = slots[k].data();
      scatteredParallel = ladrunoScatterChunkParallel(
          *scatterPlan, i, chunkCount, slotPtrs.data(), dims.data(), theSOE);
    }
    if (!scatteredParallel) {
      for (int k = 0; k < chunkCount; k++) {
        const int feIdx = i + k;
        FE_Element *fe = fes[feIdx];
        double *data = slots[k].data();
        if (kind == LADRUNO_FE_TANGENT) {
          const int nr = dims[2 * k], nc = dims[2 * k + 1];
          int addRes = 0;
          const int mapNr = (scatterPlan != nullptr)
              ? scatterPlan->stencilNr(static_cast<std::size_t>(feIdx)) : 0;
          if (mapNr > 0 && nr == mapNr && nc == mapNr) {
            addRes = ladrunoScatterElementSerial(*scatterPlan, static_cast<std::size_t>(feIdx),
                                                 data, mapNr, theSOE, 1.0);
          } else {
            Matrix K(data, nr, nc);
            addRes = theSOE->addA(K, fe->getID());
          }
          if (addRes < 0) {
            opserr << who << " failed in addA for ID " << fe->getID();
            result = failCode;
          }
        } else {
          Vector R(data, dims[2 * k]);
          if (theSOE->addB(R, fe->getID()) < 0) {
            opserr << who << " failed in addB for ID " << fe->getID();
            result = failCode;
          }
        }
      }
    }
    }
    i = j;
  }
  ops_TheActiveElement = active;
  return true;
}
