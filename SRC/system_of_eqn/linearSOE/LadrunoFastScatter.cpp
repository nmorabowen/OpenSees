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

// Ladruno WP-260f2 / WP-260f3 (Contract #4, ADR-260 §4.5): LadrunoFastScatter.

#include <LadrunoFastScatter.h>
#include <profiler/ProfilerMacros.h>
#include <LadrunoThreads.h>
#include <LinearSOE.h>
#include <AnalysisModel.h>
#include <FE_Element.h>
#include <FE_EleIter.h>
#include <ID.h>

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <unordered_map>
#include <vector>

#if defined(_MSC_VER)
#  define LADRUNO_RESTRICT __restrict
#else
#  define LADRUNO_RESTRICT __restrict__
#endif

namespace {

struct FastScatterConfig {
  bool   enabled;
  bool   parallelEnabled;
  bool   forceCollision;
  bool   stats;
  size_t maxPoolBytes;
  FastScatterConfig() {
    const char *e = std::getenv("LADRUNO_FAST_SCATTER");
    enabled = !(e != nullptr && e[0] == '0' && e[1] == '\0');
    const char *pe = std::getenv("LADRUNO_PARALLEL_SCATTER");
    parallelEnabled = !(pe != nullptr && pe[0] == '0' && pe[1] == '\0');
    const char *fc = std::getenv("LADRUNO_FAST_SCATTER_FORCE_COLLISION");
    forceCollision = (fc != nullptr && fc[0] == '1' && fc[1] == '\0');
    const char *st = std::getenv("LADRUNO_FAST_SCATTER_STATS");
    stats = (st != nullptr && st[0] == '1' && st[1] == '\0');
    // Default 400 MB cap (R19-1 / R20-3: scaled 1.5625x from WP-260f2's 256 MB).
    // Worst-case new/old plan ratio is (6*nr^2 + 8*nOwners) / (4*nr^2), so 400 MB
    // covers every deck that fit under 256 MB for nr >= 24 up to 12T (<= 1.542x),
    // while smaller-nr decks (e.g. nr=12 frames 1.667x, nr=6 trusses 2.167x at 12T)
    // or higher thread counts (nr=24 at 32T 1.611x) near the old 256 MB ceiling
    // can exceed 400 MB and fall back to addA; 0 = unlimited.
    size_t mb = 400;
    const char *cap = std::getenv("LADRUNO_FAST_SCATTER_MAX_MB");
    if (cap != nullptr && cap[0] != '\0') {
      char *endp = nullptr;
      unsigned long long v = std::strtoull(cap, &endp, 10);
      if (endp != cap)
        mb = static_cast<size_t>(v);
    }
    maxPoolBytes = mb * (size_t(1024) * size_t(1024));
  }
};

FastScatterConfig g_fastScatterCfg;
LadrunoFastScatterPlan g_fastScatterPlan;
bool g_destroyHookRegistered = false;

void
ladrunoFastScatterOnSOEDestroy(const LinearSOE *deadSOE)
{
  if (g_fastScatterPlan.soe == deadSOE) {
    g_fastScatterPlan.clear();
    if (g_fastScatterCfg.stats) {
      std::fprintf(stderr, "fastScatter: cleared capBytes=%zu\n",
                   g_fastScatterPlan.capacityBytes());
    }
  }
}

static inline uint64_t
hashStencilID(const ID &id, int nr, bool forceCollision)
{
  if (forceCollision)
    return 0x12345678ULL;
  uint64_t h = 1469598103934665603ULL;
  h ^= static_cast<uint64_t>(static_cast<uint32_t>(nr));
  h *= 1099511628211ULL;
  for (int i = 0; i < nr; ++i) {
    h ^= static_cast<uint64_t>(static_cast<uint32_t>(id(i)));
    h *= 1099511628211ULL;
  }
  return h;
}

struct FillBucketStencilCtx {
  const LinearSOE                *soe;
  int                             soeSize;
  bool                            halfStore;
  int                             nOwners;
  const int                      *ownerOfRow;
  const std::vector<int>         *uniqueNr;
  const std::vector<size_t>      *uniqueIdOff;
  const std::vector<int>         *uniqueIds;
  std::vector<uint8_t>           *stencilFlags;
  std::vector<LadrunoBucketRange> *bucketRanges;
  std::vector<int32_t>           *bucketK;
  std::vector<uint16_t>          *bucketP;
};

int
fillBucketStencilBody(int uIdx, void *c)
{
  FillBucketStencilCtx *ctx = static_cast<FillBucketStencilCtx *>(c);
  const size_t u = static_cast<size_t>(uIdx);
  const int nr = (*ctx->uniqueNr)[u];
  const int *ids = &(*ctx->uniqueIds)[(*ctx->uniqueIdOff)[u]];
  const LinearSOE *soe = ctx->soe;
  const int soeSize = ctx->soeSize;
  const bool halfStore = ctx->halfStore;
  const int nOwners = ctx->nOwners;
  const int *ownerOfRow = ctx->ownerOfRow;
  const bool isUnique = ((*ctx->stencilFlags)[u] & LADRUNO_STENCIL_IS_UNIQUE) != 0;

  LadrunoBucketRange *ranges =
      &(*ctx->bucketRanges)[u * static_cast<size_t>(nOwners)];
  int32_t  *bk = ctx->bucketK->data();
  uint16_t *bp = ctx->bucketP->data();

  uint32_t stackCur[64];
  std::vector<uint32_t> heapCur;
  uint32_t *cur = stackCur;
  if (nOwners > 64) {
    heapCur.resize(static_cast<size_t>(nOwners));
    cur = heapCur.data();
  }
  for (int ow = 0; ow < nOwners; ++ow)
    cur[ow] = ranges[ow].begin;

  bool hasMissing = false;
  if (nOwners == 1 || !isUnique) {
    // At nOwners == 1 (1T serial integrators / kill switch), getTangent() leaves
    // K hot in L1d while A[] is L3-sized, so walking i-outer / j-inner keeps BOTH
    // colA (during locateEntry) and A[] (during scatter) row-contiguous in L1/L2
    // (R19-2) and is trivially bit-identical regardless of duplicate DOF IDs.
    // At nOwners > 1 with duplicate DOF IDs (!isUnique, R17-1), i-outer / j-inner
    // preserves exact stock V0 add order within each row-owner bucket.
    for (int i = 0; i < nr; ++i) {
      const int row = ids[i];
      if (row < 0 || row >= soeSize)
        continue;
      const int ow = (nOwners == 1) ? 0 : ownerOfRow[row];
      for (int j = 0; j < nr; ++j) {
        const int col = ids[j];
        if (col < 0 || col >= soeSize)
          continue;
        if (halfStore && col < row)
          continue;
        const int32_t k = soe->locateEntry(row, col);
        if (k >= 0) {
          const uint32_t pos = cur[ow]++;
          bk[pos] = k;
          bp[pos] = static_cast<uint16_t>(j * nr + i);
        } else if (k == -2) {
          hasMissing = true;
        }
      }
    }
  } else {
    // R17-1 parallel V1 layout (nOwners > 1, all in-range DOF IDs distinct):
    // Step 1: call locateEntry in i-outer / j-inner order into a tiny thread-local
    // L1d-resident buffer so colA[rowStart..rowEnd] stays hot in L1 cache.
    thread_local std::vector<int32_t> tlLocalK;
    const size_t n2 = static_cast<size_t>(nr) * static_cast<size_t>(nr);
    if (tlLocalK.size() < n2)
      tlLocalK.resize(n2);
    int32_t *lk = tlLocalK.data();

    uint8_t rowValid[256];
    int     rowOwner[256];
    for (int i = 0; i < nr; ++i) {
      const int r = ids[i];
      if (r >= 0 && r < soeSize) {
        rowValid[i] = 1;
        rowOwner[i] = ownerOfRow[r];
      } else {
        rowValid[i] = 0;
        rowOwner[i] = 0;
      }
    }

    for (int i = 0; i < nr; ++i) {
      if (!rowValid[i])
        continue;
      const int row = ids[i];
      int32_t *lkr = lk + static_cast<size_t>(i) * static_cast<size_t>(nr);
      for (int j = 0; j < nr; ++j) {
        if (!rowValid[j]) {
          lkr[j] = -1;
          continue;
        }
        const int col = ids[j];
        if (halfStore && col < row) {
          lkr[j] = -1;
          continue;
        }
        const int32_t k = soe->locateEntry(row, col);
        lkr[j] = k;
        if (k == -2)
          hasMissing = true;
      }
    }

    // Step 2: pack L1d-hot localK into owner buckets in V1 storage order (j-outer, i-inner)
    // so the parallel scatter reads each chunk slot sequentially with zero stride jumps.
    for (int j = 0; j < nr; ++j) {
      if (!rowValid[j])
        continue;
      const uint16_t jBase = static_cast<uint16_t>(j * nr);
      for (int i = 0; i < nr; ++i) {
        if (!rowValid[i])
          continue;
        const int32_t k = lk[static_cast<size_t>(i) * static_cast<size_t>(nr) + static_cast<size_t>(j)];
        if (k >= 0) {
          const uint32_t pos = cur[rowOwner[i]]++;
          bk[pos] = k;
          bp[pos] = static_cast<uint16_t>(jBase + static_cast<uint16_t>(i));
        }
      }
    }
  }

  for (int ow = 0; ow < nOwners; ++ow)
    ranges[ow].end = cur[ow];
  if (hasMissing)
    (*ctx->stencilFlags)[u] |= LADRUNO_STENCIL_HAS_MISSING;
  return 0;
}

struct ScatterOwnerChunkCtx {
  double                   *A;
  const int32_t            *bucketK;
  const uint16_t           *bucketP;
  const LadrunoBucketRange *bucketRanges;
  const int32_t            *feStencil;
  const double *const      *slotPtrs;
  int                       nOwners;
  int                       count;
};

int
scatterOwnerChunkBody(int ow, void *c)
{
  const ScatterOwnerChunkCtx *ctx = static_cast<const ScatterOwnerChunkCtx *>(c);
  double * LADRUNO_RESTRICT A = ctx->A;
  const int32_t * LADRUNO_RESTRICT bk = ctx->bucketK;
  const uint16_t * LADRUNO_RESTRICT bp = ctx->bucketP;
  const LadrunoBucketRange *ranges = ctx->bucketRanges;
  const int32_t *feSten = ctx->feStencil;
  const double *const *slotPtrs = ctx->slotPtrs;
  const size_t nOwners = static_cast<size_t>(ctx->nOwners);
  const size_t owSz = static_cast<size_t>(ow);
  const int count = ctx->count;

  for (int k = 0; k < count; ++k) {
    const LadrunoBucketRange r =
        ranges[static_cast<size_t>(feSten[k]) * nOwners + owSz];
    if (r.begin == r.end)
      continue;
    const double * LADRUNO_RESTRICT m = slotPtrs[k];
    for (uint32_t idx = r.begin; idx < r.end; ++idx)
      A[bk[idx]] += m[bp[idx]];
  }
  return 0;
}

} // namespace

bool
ladrunoFastScatterEnabled(void)
{
  return g_fastScatterCfg.enabled;
}

bool
ladrunoParallelScatterEnabled(void)
{
  return g_fastScatterCfg.parallelEnabled;
}

const LadrunoFastScatterPlan *
ladrunoGetFastScatterPlan(AnalysisModel *theModel, LinearSOE *theSOE, int nOwners)
{
  if (!g_fastScatterCfg.enabled || theModel == nullptr || theSOE == nullptr)
    return nullptr;
  if (!theSOE->supportsMappedScatter())
    return nullptr;
  const uint64_t gen = theSOE->patternGeneration();
  if (gen == 0)
    return nullptr;
  const int soeSize = theSOE->getNumEqn();
  if (soeSize <= 0)
    return nullptr;
  int nnz = 0;
  bool halfStore = false;
  if (theSOE->getScatterValuesPtr(nnz, halfStore) == nullptr)
    return nullptr;

  int effectiveOwners = nOwners;
  if (effectiveOwners < 1 || !g_fastScatterCfg.parallelEnabled ||
      !theSOE->supportsParallelScatter()) {
    effectiveOwners = 1;
  }

  if (!g_destroyHookRegistered) {
    LinearSOE::registerDestroyHook(&ladrunoFastScatterOnSOEDestroy);
    g_destroyHookRegistered = true;
  }

  LadrunoFastScatterPlan &plan = g_fastScatterPlan;
  if (plan.soe == theSOE && plan.model == theModel &&
      plan.generation == gen && plan.nOwners == effectiveOwners) {
    return plan.capped ? nullptr : &plan;
  }

  OPS_PROFILE_SCOPE("fastScatter.build");
  const auto t0 = g_fastScatterCfg.stats ? std::chrono::steady_clock::now()
                                         : std::chrono::steady_clock::time_point{};

  // Keep vector capacities across step-to-step rebuilds (R11-1); full heap
  // release happens only on SOE destroy/wipe (clear()) and cap fallback.
  plan.reset();
  plan.soe = theSOE;
  plan.model = theModel;
  plan.generation = gen;
  plan.nOwners = effectiveOwners;

  // Snapshot FE_Elements in exact AnalysisModel::getFEs() order.
  {
    FE_EleIter &it = theModel->getFEs();
    FE_Element *fe = nullptr;
    while ((fe = it()) != nullptr)
      plan.fes.push_back(fe);
  }
  const size_t nFE = plan.fes.size();
  plan.feStencilIdx.assign(nFE, -1);
  if (nFE == 0)
    return &plan;

  // General ID hash-consing with FULL nr + element-wise content compare (R7-3).
  std::vector<size_t>   uniqueIdOff;
  std::vector<int>      uniqueIds;
  std::vector<uint32_t> uniqueFeCount;
  std::vector<uint16_t> uniqueInRange;
  std::unordered_map<uint64_t, std::vector<int> > hashBuckets;
  hashBuckets.reserve(nFE / 2 + 16);
  uniqueIdOff.reserve(nFE / 2 + 16);
  uniqueFeCount.reserve(nFE / 2 + 16);
  uniqueInRange.reserve(nFE / 2 + 16);
  plan.uniqueNr.reserve(nFE / 2 + 16);

  size_t runningMinActive = 0;
  const bool forceCol = g_fastScatterCfg.forceCollision;
  const size_t maxBytes = g_fastScatterCfg.maxPoolBytes;

  for (size_t idx = 0; idx < nFE; ++idx) {
    const ID &id = plan.fes[idx]->getID();
    const int nr = id.Size();
    // uint16_t bucketP stores j*nr + i (max 255*255 - 1 = 65024 <= 65535).
    // Any FE with nr == 0 or nr > 255 falls back cleanly to SOE::addA.
    if (nr <= 0 || nr > 255) {
      plan.feStencilIdx[idx] = -1;
      continue;
    }
    const uint64_t h = hashStencilID(id, nr, forceCol);
    std::vector<int> &hb = hashBuckets[h];
    int match = -1;
    for (size_t bi = 0; bi < hb.size(); ++bi) {
      const int u = hb[bi];
      const size_t us = static_cast<size_t>(u);
      if (plan.uniqueNr[us] != nr)
        continue;
      const int *cand = &uniqueIds[uniqueIdOff[us]];
      bool same = true;
      for (int k = 0; k < nr; ++k) {
        if (cand[k] != id(k)) {
          same = false;
          break;
        }
      }
      if (same) {
        match = u;
        break;
      }
    }
    if (match >= 0) {
      plan.feStencilIdx[idx] = match;
      uniqueFeCount[static_cast<size_t>(match)]++;
    } else {
      const int u = static_cast<int>(plan.uniqueNr.size());
      plan.uniqueNr.push_back(nr);
      uniqueIdOff.push_back(uniqueIds.size());
      uniqueFeCount.push_back(1);
      int inRange = 0;
      for (int k = 0; k < nr; ++k) {
        const int v = id(k);
        uniqueIds.push_back(v);
        if (v >= 0 && v < soeSize)
          ++inRange;
      }
      uniqueInRange.push_back(static_cast<uint16_t>(inRange));
      hb.push_back(u);
      plan.feStencilIdx[idx] = u;

      const size_t m = static_cast<size_t>(inRange);
      runningMinActive += halfStore ? (m * (m + 1) / 2) : (m * m);
      if (maxBytes > 0) {
        const size_t minEstBytes =
            plan.uniqueNr.size() * static_cast<size_t>(effectiveOwners) * sizeof(LadrunoBucketRange)
          + runningMinActive * (sizeof(int32_t) + sizeof(uint16_t));
        if (minEstBytes > maxBytes) {
          const int nUniqueSoFar = static_cast<int>(plan.uniqueNr.size());
          plan.releaseStorage();
          plan.capped = true;
          if (g_fastScatterCfg.stats) {
            const double ms = std::chrono::duration<double, std::milli>(
                std::chrono::steady_clock::now() - t0).count();
            std::fprintf(stderr,
                "fastScatter: nFE=%zu nUnique>=%d nOwners=%d bucketBytes>=%zu buildMs=%.3f capped=1 capBytes=%zu\n",
                nFE, nUniqueSoFar, effectiveOwners, minEstBytes, ms,
                plan.capacityBytes());
          }
          return nullptr;
        }
      }
    }
  }

  const int nUnique = static_cast<int>(plan.uniqueNr.size());
  if (nUnique == 0)
    return &plan;

  plan.stencilFlags.assign(static_cast<size_t>(nUnique), 0);

  // Fast path for nOwners == 1 && !halfStore: no IS_UNIQUE sort, no row histogram,
  // and exact bucket capacity is inRange * inRange (R19-2: zero 1T build overhead).
  const size_t nBuckets = static_cast<size_t>(nUnique) * static_cast<size_t>(effectiveOwners);
  std::vector<uint32_t> bucketCap(nBuckets, 0);
  std::vector<int> ownerOfRow;
  uint64_t totalActiveCap = 0;
  int tmp[256];

  if (effectiveOwners == 1 && !halfStore) {
    for (int u = 0; u < nUnique; ++u) {
      const uint32_t m = static_cast<uint32_t>(uniqueInRange[static_cast<size_t>(u)]);
      const uint32_t c = m * m;
      bucketCap[static_cast<size_t>(u)] = c;
      totalActiveCap += c;
    }
  } else {
    // Pass 1 (O(m log m) per unique stencil): check IS_UNIQUE and build exact
    // per-row contribution histogram weighted by FE multiplicity (for nOwners > 1).
    std::vector<uint64_t> rowContribs;
    if (effectiveOwners > 1)
      rowContribs.assign(static_cast<size_t>(soeSize), 0);

    for (int u = 0; u < nUnique; ++u) {
      const size_t us = static_cast<size_t>(u);
      const int nr = plan.uniqueNr[us];
      const int *ids = &uniqueIds[uniqueIdOff[us]];
      int m = 0;
      for (int i = 0; i < nr; ++i) {
        const int v = ids[i];
        if (v >= 0 && v < soeSize)
          tmp[m++] = v;
      }
      if (m > 1)
        std::sort(tmp, tmp + m);
      if (effectiveOwners > 1) {
        bool isUnique = true;
        for (int q = 1; q < m; ++q) {
          if (tmp[q] == tmp[q - 1]) {
            isUnique = false;
            break;
          }
        }
        if (isUnique)
          plan.stencilFlags[us] = LADRUNO_STENCIL_IS_UNIQUE;

        if (m > 0) {
          const uint64_t w = static_cast<uint64_t>(uniqueFeCount[us]);
          int firstEq = 0;
          for (int q = 0; q < m; ++q) {
            if (q > 0 && tmp[q] != tmp[q - 1])
              firstEq = q;
            const uint64_t c = halfStore ? static_cast<uint64_t>(m - firstEq)
                                         : static_cast<uint64_t>(m);
            rowContribs[static_cast<size_t>(tmp[q])] += w * c;
          }
        }
      } else if (m > 0) {
        // effectiveOwners == 1 && halfStore: compute exact bucketCap directly in Pass 1.
        uint32_t cSum = 0;
        int firstEq = 0;
        for (int q = 0; q < m; ++q) {
          if (q > 0 && tmp[q] != tmp[q - 1])
            firstEq = q;
          cSum += static_cast<uint32_t>(m - firstEq);
        }
        bucketCap[us] = cSum;
        totalActiveCap += cSum;
      }
    }

    // Partition rows [0, soeSize) into effectiveOwners contiguous balanced ranges.
    if (effectiveOwners > 1) {
      uint64_t totalContribs = 0;
      for (int r = 0; r < soeSize; ++r)
        totalContribs += rowContribs[static_cast<size_t>(r)];
      ownerOfRow.assign(static_cast<size_t>(soeSize), 0);
      if (totalContribs > 0) {
        uint64_t acc = 0;
        int ow = 0;
        for (int r = 0; r < soeSize; ++r) {
          while (ow + 1 < effectiveOwners &&
                 acc * static_cast<uint64_t>(effectiveOwners) >=
                 totalContribs * static_cast<uint64_t>(ow + 1)) {
            ++ow;
          }
          ownerOfRow[static_cast<size_t>(r)] = ow;
          acc += rowContribs[static_cast<size_t>(r)];
        }
      }

      // Pass 2: exact per-(u, owner) bucket capacities -> prefix-sum bucketRanges.
      for (int u = 0; u < nUnique; ++u) {
        const size_t us = static_cast<size_t>(u);
        const int nr = plan.uniqueNr[us];
        const int *ids = &uniqueIds[uniqueIdOff[us]];
        int m = 0;
        for (int i = 0; i < nr; ++i) {
          const int v = ids[i];
          if (v >= 0 && v < soeSize)
            tmp[m++] = v;
        }
        if (m == 0)
          continue;
        if (halfStore && m > 1)
          std::sort(tmp, tmp + m);
        uint32_t *uCap = &bucketCap[us * static_cast<size_t>(effectiveOwners)];
        int firstEq = 0;
        for (int q = 0; q < m; ++q) {
          if (halfStore && q > 0 && tmp[q] != tmp[q - 1])
            firstEq = q;
          const uint32_t c = halfStore ? static_cast<uint32_t>(m - firstEq)
                                       : static_cast<uint32_t>(m);
          const int ow = ownerOfRow[static_cast<size_t>(tmp[q])];
          uCap[ow] += c;
          totalActiveCap += c;
        }
      }
    }
  }

  const size_t exactBucketBytes =
      nBuckets * sizeof(LadrunoBucketRange)
    + static_cast<size_t>(totalActiveCap) * (sizeof(int32_t) + sizeof(uint16_t));
  if (totalActiveCap > static_cast<uint64_t>(std::numeric_limits<uint32_t>::max()) ||
      (maxBytes > 0 && exactBucketBytes > maxBytes)) {
    plan.releaseStorage();
    plan.capped = true;
    if (g_fastScatterCfg.stats) {
      const double ms = std::chrono::duration<double, std::milli>(
          std::chrono::steady_clock::now() - t0).count();
      std::fprintf(stderr,
          "fastScatter: nFE=%zu nUnique=%d nOwners=%d bucketBytes=%zu buildMs=%.3f capped=1 capBytes=%zu\n",
          nFE, nUnique, effectiveOwners, exactBucketBytes, ms,
          plan.capacityBytes());
    }
    return nullptr;
  }

  plan.bucketRanges.resize(nBuckets);
  uint32_t off = 0;
  for (size_t b = 0; b < nBuckets; ++b) {
    plan.bucketRanges[b].begin = off;
    plan.bucketRanges[b].end   = off;
    off += bucketCap[b];
  }
  plan.bucketK.resize(static_cast<size_t>(totalActiveCap));
  plan.bucketP.resize(static_cast<size_t>(totalActiveCap));

  // Pass 3: parallel single-pass locateEntry fill directly into owner buckets.
  {
    FillBucketStencilCtx ctx;
    ctx.soe          = theSOE;
    ctx.soeSize      = soeSize;
    ctx.halfStore    = halfStore;
    ctx.nOwners      = effectiveOwners;
    ctx.ownerOfRow   = ownerOfRow.empty() ? nullptr : ownerOfRow.data();
    ctx.uniqueNr     = &plan.uniqueNr;
    ctx.uniqueIdOff  = &uniqueIdOff;
    ctx.uniqueIds    = &uniqueIds;
    ctx.stencilFlags = &plan.stencilFlags;
    ctx.bucketRanges = &plan.bucketRanges;
    ctx.bucketK      = &plan.bucketK;
    ctx.bucketP      = &plan.bucketP;

    const int buildThreads = ladruno_loopThreads(nullptr);
    if (buildThreads > 1 && nUnique >= 64) {
      ladruno_parallelFor(nUnique, buildThreads, 4, &fillBucketStencilBody, &ctx, 0);
    } else {
      for (int u = 0; u < nUnique; ++u)
        fillBucketStencilBody(u, &ctx);
    }
  }

  for (int u = 0; u < nUnique; ++u) {
    if (plan.stencilFlags[static_cast<size_t>(u)] & LADRUNO_STENCIL_HAS_MISSING) {
      plan.anyMissing = true;
      break;
    }
  }

  if (g_fastScatterCfg.stats) {
    const double ms = std::chrono::duration<double, std::milli>(
        std::chrono::steady_clock::now() - t0).count();
    std::fprintf(stderr,
        "fastScatter: nFE=%zu nUnique=%d nOwners=%d activeEntries=%llu bucketBytes=%zu buildMs=%.3f capped=0 capBytes=%zu\n",
        nFE, nUnique, effectiveOwners,
        static_cast<unsigned long long>(totalActiveCap),
        plan.bucketBytes(), ms, plan.capacityBytes());
  }

  return &plan;
}

int
ladrunoScatterElementSerial(const LadrunoFastScatterPlan &plan,
                            std::size_t feIdx,
                            const double *mColMajor,
                            int nr,
                            LinearSOE *theSOE,
                            double fact)
{
  if (fact == 0.0 || nr <= 0)
    return 0;
  if (mColMajor == nullptr || theSOE == nullptr)
    return -1;
  const int32_t u = plan.feStencilIdx[feIdx];
  if (u < 0 || plan.uniqueNr[static_cast<size_t>(u)] != nr)
    return -1;

  OPS_PROFILE_SCOPE_DEEP("soe.addA");

  if (theSOE->needsSymmetryCheck())
    theSOE->scatterCheckSymmetry(mColMajor, nr);
  if (plan.stencilFlags[static_cast<size_t>(u)] & LADRUNO_STENCIL_HAS_MISSING)
    theSOE->scatterReportMissing();

  int nnz = 0;
  bool halfStore = false;
  double * LADRUNO_RESTRICT A = theSOE->getScatterValuesPtr(nnz, halfStore);
  if (A == nullptr)
    return -1;

  const int32_t * LADRUNO_RESTRICT bk = plan.bucketK.data();
  const uint16_t * LADRUNO_RESTRICT bp = plan.bucketP.data();
  const double * LADRUNO_RESTRICT m = mColMajor;
  const int nOwners = plan.nOwners;
  const LadrunoBucketRange *ranges =
      &plan.bucketRanges[static_cast<size_t>(u) * static_cast<size_t>(nOwners)];

  if (fact == 1.0) {
    for (int ow = 0; ow < nOwners; ++ow) {
      const uint32_t beg = ranges[ow].begin;
      const uint32_t end = ranges[ow].end;
      for (uint32_t idx = beg; idx < end; ++idx)
        A[bk[idx]] += m[bp[idx]];
    }
  } else {
    for (int ow = 0; ow < nOwners; ++ow) {
      const uint32_t beg = ranges[ow].begin;
      const uint32_t end = ranges[ow].end;
      for (uint32_t idx = beg; idx < end; ++idx)
        A[bk[idx]] += fact * m[bp[idx]];
    }
  }
  return 0;
}

bool
ladrunoScatterChunkParallel(const LadrunoFastScatterPlan &plan,
                            int feStart,
                            int count,
                            const double *const *slotPtrs,
                            const int *dims,
                            LinearSOE *theSOE)
{
  if (plan.nOwners < 2 || count <= 0 || theSOE == nullptr ||
      slotPtrs == nullptr || dims == nullptr) {
    return false;
  }
  int nnz = 0;
  bool halfStore = false;
  double *A = theSOE->getScatterValuesPtr(nnz, halfStore);
  if (A == nullptr)
    return false;

  const int32_t *feSten = plan.feStencilIdx.data() + feStart;
  const int *uNr = plan.uniqueNr.data();
  for (int k = 0; k < count; ++k) {
    const int32_t u = feSten[k];
    if (u < 0 || dims[2 * k] != uNr[u] || dims[2 * k + 1] != uNr[u])
      return false;
  }

  // R18-4: sample symGuard on the master thread in exact element order before
  // any parallel CSR adds, matching stock addA's first-offender latch.
  if (theSOE->needsSymmetryCheck()) {
    for (int k = 0; k < count; ++k) {
      if (!theSOE->needsSymmetryCheck())
        break;
      theSOE->scatterCheckSymmetry(slotPtrs[k], dims[2 * k]);
    }
  }

  // R18-4: missing-slot warn-once check via per-stencil flag set at build.
  if (plan.anyMissing) {
    const uint8_t *flags = plan.stencilFlags.data();
    for (int k = 0; k < count; ++k) {
      if (flags[feSten[k]] & LADRUNO_STENCIL_HAS_MISSING) {
        theSOE->scatterReportMissing();
        break;
      }
    }
  }

  ScatterOwnerChunkCtx sctx;
  sctx.A            = A;
  sctx.bucketK      = plan.bucketK.data();
  sctx.bucketP      = plan.bucketP.data();
  sctx.bucketRanges = plan.bucketRanges.data();
  sctx.feStencil    = feSten;
  sctx.slotPtrs     = slotPtrs;
  sctx.nOwners      = plan.nOwners;
  sctx.count        = count;

  ladruno_parallelStatic(plan.nOwners, &scatterOwnerChunkBody, &sctx);
  return true;
}
