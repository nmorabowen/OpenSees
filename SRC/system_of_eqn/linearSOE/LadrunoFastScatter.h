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
//
// Builds a single-map row-owned bucket scatter plan keyed on
// (const LinearSOE*, const AnalysisModel*, uint64_t globalPatternGen, int nOwners),
// with general ID-stencil hash-consing (full nr + element-wise compare, R7-3),
// parallel locateEntry fill across ladrunoThreads, destructor invalidation
// (R7-1), LADRUNO_FAST_SCATTER=0 and LADRUNO_PARALLEL_SCATTER=0 kill switches,
// and bit-identical serial + row-owned parallel scatter (R17-1 / R18-1).

#ifndef LadrunoFastScatter_h
#define LadrunoFastScatter_h

#include <cstddef>
#include <cstdint>
#include <vector>

class AnalysisModel;
class FE_Element;
class LinearSOE;

struct LadrunoBucketRange {
  uint32_t begin;
  uint32_t end;
};

enum : uint8_t {
  // All in-range DOF IDs in this stencil are distinct -> every active CSR slot
  // k >= 0 is distinct -> V1 storage-order (j-outer, i-inner) layout is bit-identical.
  LADRUNO_STENCIL_IS_UNIQUE   = 1u << 0,
  // At least one in-range (row, col) had locateEntry == -2 (missing CSR slot).
  LADRUNO_STENCIL_HAS_MISSING = 1u << 1
};

struct LadrunoFastScatterPlan {
  const LinearSOE     *soe        = nullptr;
  const AnalysisModel *model      = nullptr;
  uint64_t             generation = 0;
  int                  nOwners    = 0;     // 1 = serial bucket map, >1 = row-owned parallel
  bool                 capped     = false; // true if buckets exceeded LADRUNO_FAST_SCATTER_MAX_MB
  bool                 anyMissing = false; // true if any stencil has LADRUNO_STENCIL_HAS_MISSING

  std::vector<FE_Element *>       fes;           // exact AnalysisModel::getFEs() order
  std::vector<int32_t>            feStencilIdx;  // per-FE unique stencil index (-1 => addA fallback)
  std::vector<int>                uniqueNr;      // nr = id.Size() per unique stencil (1..255)
  std::vector<uint8_t>            stencilFlags;  // per unique stencil bitmask
  std::vector<LadrunoBucketRange> bucketRanges;  // [u * nOwners + ow] half-open range into bucketK/P
  std::vector<int32_t>            bucketK;       // 0-based CSR offset k >= 0 (4 B/active entry)
  std::vector<uint16_t>           bucketP;       // column-major element offset j*nr + i (2 B/active entry)

  inline int stencilNr(std::size_t feIdx) const {
    const int32_t u = feStencilIdx[feIdx];
    return (u >= 0) ? uniqueNr[static_cast<std::size_t>(u)] : 0;
  }

  std::size_t bucketBytes(void) const {
    return bucketRanges.size() * sizeof(LadrunoBucketRange)
         + bucketK.size() * sizeof(int32_t)
         + bucketP.size() * sizeof(uint16_t);
  }

  std::size_t capacityBytes(void) const {
    return fes.capacity() * sizeof(FE_Element *)
         + feStencilIdx.capacity() * sizeof(int32_t)
         + uniqueNr.capacity() * sizeof(int)
         + stencilFlags.capacity() * sizeof(uint8_t)
         + bucketRanges.capacity() * sizeof(LadrunoBucketRange)
         + bucketK.capacity() * sizeof(int32_t)
         + bucketP.capacity() * sizeof(uint16_t);
  }

  // Reset sizes/metadata while KEEPING vector capacities so every-step Mode-A
  // rebuilds reuse already-faulted pages without OS page-fault churn (R11-1).
  void reset(void) {
    soe = nullptr;
    model = nullptr;
    generation = 0;
    nOwners = 0;
    capped = false;
    anyMissing = false;
    fes.clear();
    feStencilIdx.clear();
    uniqueNr.clear();
    stencilFlags.clear();
    bucketRanges.clear();
    bucketK.clear();
    bucketP.clear();
  }

  // Release all heap buffers (swap with empty vectors guarantees capacity == 0, R10-2).
  void releaseStorage(void) {
    std::vector<FE_Element *>().swap(fes);
    std::vector<int32_t>().swap(feStencilIdx);
    std::vector<int>().swap(uniqueNr);
    std::vector<uint8_t>().swap(stencilFlags);
    std::vector<LadrunoBucketRange>().swap(bucketRanges);
    std::vector<int32_t>().swap(bucketK);
    std::vector<uint16_t>().swap(bucketP);
  }

  // Full clear + heap release (used by SOE destroy hook / wipe, R10-2).
  void clear(void) {
    soe = nullptr;
    model = nullptr;
    generation = 0;
    nOwners = 0;
    capped = false;
    anyMissing = false;
    releaseStorage();
  }
};

// Returns true unless LADRUNO_FAST_SCATTER=0 was set before initialization.
bool ladrunoFastScatterEnabled(void);

// Returns true unless LADRUNO_PARALLEL_SCATTER=0 was set before initialization.
bool ladrunoParallelScatterEnabled(void);

// Returns a valid cached (or freshly built) scatter plan for (model, soe, nOwners),
// or nullptr if disabled, unsupported by the SOE, not yet sized, or over the memory cap.
// If LADRUNO_PARALLEL_SCATTER=0 or !soe->supportsParallelScatter(), nOwners is clamped to 1.
const LadrunoFastScatterPlan *
ladrunoGetFastScatterPlan(AnalysisModel *theModel, LinearSOE *theSOE, int nOwners = 1);

// Serial bucket scatter for a single FE (used by 1T integrators, unsafe elements,
// and LADRUNO_PARALLEL_SCATTER=0). Returns 0 on success, -1 on invalid pointer.
int ladrunoScatterElementSerial(const LadrunoFastScatterPlan &plan,
                                std::size_t feIdx,
                                const double *mColMajor,
                                int nr,
                                LinearSOE *theSOE,
                                double fact = 1.0);

// Row-owned parallel bucket scatter for a contiguous chunk of safe FEs
// [feStart, feStart + count). Runs symGuard and missing-entry reporting on the
// master thread in exact element order before launching ladruno_parallelStatic.
// Returns true if the whole chunk was scattered in parallel, or false if any FE
// in the chunk requires per-element fallback (caller then scatters serially).
bool ladrunoScatterChunkParallel(const LadrunoFastScatterPlan &plan,
                                 int feStart,
                                 int count,
                                 const double *const *slotPtrs,
                                 const int *dims,
                                 LinearSOE *theSOE);

#endif
