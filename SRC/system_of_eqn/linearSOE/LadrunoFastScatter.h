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

// Ladruno WP-260f2 (Contract #4, ADR-260 §4.5): LadrunoFastScatter.
//
// Caches per-FE_Element offset tables (map[i * nr + j] = soe->locateEntry(id(i), id(j)))
// keyed on (const LinearSOE*, const AnalysisModel*, uint64_t globalPatternGen),
// with general ID-stencil hash-consing (full nr + element-wise compare, R7-3),
// parallel locateEntry fill across ladrunoThreads, destructor invalidation
// (R7-1), and LADRUNO_FAST_SCATTER=0 kill switch (R7-2).

#ifndef LadrunoFastScatter_h
#define LadrunoFastScatter_h

#include <cstddef>
#include <cstdint>
#include <vector>

class AnalysisModel;
class FE_Element;
class LinearSOE;

struct LadrunoFastScatterPlan {
  const LinearSOE     *soe        = nullptr;
  const AnalysisModel *model      = nullptr;
  uint64_t             generation = 0;
  bool                 capped     = false; // true if mapPool exceeded LADRUNO_FAST_SCATTER_MAX_MB

  std::vector<FE_Element *> fes;           // exact AnalysisModel::getFEs() order
  std::vector<int32_t>      feStencilIdx;  // per-FE index into unique tables (-1 if nr==0)
  std::vector<int>          uniqueNr;      // nr = id.Size() per unique stencil
  std::vector<std::size_t>  uniqueMapOff;  // offset in mapPool per unique stencil
  std::vector<int32_t>      mapPool;       // flat row-major map[i*nr + j] tables

  inline const int32_t *mapFor(std::size_t feIdx, int &nrOut) const {
    const int32_t u = feStencilIdx[feIdx];
    if (u < 0) {
      nrOut = 0;
      return nullptr;
    }
    nrOut = uniqueNr[static_cast<std::size_t>(u)];
    return &mapPool[uniqueMapOff[static_cast<std::size_t>(u)]];
  }

  std::size_t capacityBytes(void) const {
    return fes.capacity() * sizeof(FE_Element *)
         + feStencilIdx.capacity() * sizeof(int32_t)
         + uniqueNr.capacity() * sizeof(int)
         + uniqueMapOff.capacity() * sizeof(std::size_t)
         + mapPool.capacity() * sizeof(int32_t);
  }

  // Reset sizes/metadata while KEEPING vector capacities so every-step Mode-A
  // rebuilds reuse already-faulted pages without OS page-fault churn (R11-1).
  void reset(void) {
    soe = nullptr;
    model = nullptr;
    generation = 0;
    capped = false;
    fes.clear();
    feStencilIdx.clear();
    uniqueNr.clear();
    uniqueMapOff.clear();
    mapPool.clear();
  }

  // Release all heap buffers (swap with empty vectors guarantees capacity == 0, R10-2).
  void releaseStorage(void) {
    std::vector<FE_Element *>().swap(fes);
    std::vector<int32_t>().swap(feStencilIdx);
    std::vector<int>().swap(uniqueNr);
    std::vector<std::size_t>().swap(uniqueMapOff);
    std::vector<int32_t>().swap(mapPool);
  }

  // Full clear + heap release (used by SOE destroy hook / wipe, R10-2).
  void clear(void) {
    soe = nullptr;
    model = nullptr;
    generation = 0;
    capped = false;
    releaseStorage();
  }
};

// Returns true unless LADRUNO_FAST_SCATTER=0 was set before initialization.
bool ladrunoFastScatterEnabled(void);

// Returns a valid cached (or freshly built) scatter plan for (model, soe),
// or nullptr if disabled, unsupported by the SOE, or not yet sized.
const LadrunoFastScatterPlan *
ladrunoGetFastScatterPlan(AnalysisModel *theModel, const LinearSOE *theSOE);

#endif
