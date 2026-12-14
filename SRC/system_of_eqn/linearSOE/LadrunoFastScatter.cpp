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

#include <LadrunoFastScatter.h>
#include <profiler/ProfilerMacros.h>
#include <LadrunoThreads.h>
#include <LinearSOE.h>
#include <AnalysisModel.h>
#include <FE_Element.h>
#include <FE_EleIter.h>
#include <ID.h>

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <unordered_map>
#include <vector>

namespace {

struct FastScatterConfig {
  bool   enabled;
  bool   forceCollision;
  bool   stats;
  size_t maxPoolBytes;
  FastScatterConfig() {
    const char *e = std::getenv("LADRUNO_FAST_SCATTER");
    enabled = !(e != nullptr && e[0] == '0' && e[1] == '\0');
    const char *fc = std::getenv("LADRUNO_FAST_SCATTER_FORCE_COLLISION");
    forceCollision = (fc != nullptr && fc[0] == '1' && fc[1] == '\0');
    const char *st = std::getenv("LADRUNO_FAST_SCATTER_STATS");
    stats = (st != nullptr && st[0] == '1' && st[1] == '\0');
    // Default 256 MB cap protects huge unstructured meshes (R9-1); 0 = unlimited.
    size_t mb = 256;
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

struct FillStencilCtx {
  const LinearSOE          *soe;
  const std::vector<int>   *uniqueNr;
  const std::vector<size_t> *uniqueIdOff;
  const std::vector<int>   *uniqueIds;
  const std::vector<size_t> *uniqueMapOff;
  std::vector<int32_t>     *mapPool;
};

int
fillStencilBody(int uIdx, void *c)
{
  FillStencilCtx *ctx = static_cast<FillStencilCtx *>(c);
  const size_t u = static_cast<size_t>(uIdx);
  const int nr = (*ctx->uniqueNr)[u];
  const int *ids = &(*ctx->uniqueIds)[(*ctx->uniqueIdOff)[u]];
  int32_t *mp = &(*ctx->mapPool)[(*ctx->uniqueMapOff)[u]];
  const LinearSOE *soe = ctx->soe;
  for (int i = 0; i < nr; ++i) {
    const int row = ids[i];
    int32_t *mpr = mp + static_cast<size_t>(i) * static_cast<size_t>(nr);
    for (int j = 0; j < nr; ++j)
      mpr[j] = soe->locateEntry(row, ids[j]);
  }
  return 0;
}

} // namespace

bool
ladrunoFastScatterEnabled(void)
{
  return g_fastScatterCfg.enabled;
}

const LadrunoFastScatterPlan *
ladrunoGetFastScatterPlan(AnalysisModel *theModel, const LinearSOE *theSOE)
{
  if (!g_fastScatterCfg.enabled || theModel == nullptr || theSOE == nullptr)
    return nullptr;
  if (!theSOE->supportsMappedScatter())
    return nullptr;
  const uint64_t gen = theSOE->patternGeneration();
  if (gen == 0)
    return nullptr;

  if (!g_destroyHookRegistered) {
    LinearSOE::registerDestroyHook(&ladrunoFastScatterOnSOEDestroy);
    g_destroyHookRegistered = true;
  }

  LadrunoFastScatterPlan &plan = g_fastScatterPlan;
  if (plan.soe == theSOE && plan.model == theModel && plan.generation == gen)
    return plan.capped ? nullptr : &plan;

  OPS_PROFILE_SCOPE("fastScatter.build");
  const auto t0 = g_fastScatterCfg.stats ? std::chrono::steady_clock::now()
                                         : std::chrono::steady_clock::time_point{};

  // Keep vector capacities across step-to-step rebuilds (R11-1); full heap
  // release happens only on SOE destroy/wipe (clear()) and cap fallback.
  plan.reset();
  plan.soe = theSOE;
  plan.model = theModel;
  plan.generation = gen;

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
  std::vector<size_t> uniqueIdOff;
  std::vector<int>    uniqueIds;
  std::unordered_map<uint64_t, std::vector<int> > buckets;
  buckets.reserve(nFE / 2 + 16);
  uniqueIdOff.reserve(nFE / 2 + 16);
  plan.uniqueNr.reserve(nFE / 2 + 16);
  plan.uniqueMapOff.reserve(nFE / 2 + 16);

  size_t totalMapEntries = 0;
  const bool forceCol = g_fastScatterCfg.forceCollision;
  const size_t maxBytes = g_fastScatterCfg.maxPoolBytes;

  for (size_t idx = 0; idx < nFE; ++idx) {
    const ID &id = plan.fes[idx]->getID();
    const int nr = id.Size();
    if (nr <= 0) {
      plan.feStencilIdx[idx] = -1;
      continue;
    }
    const uint64_t h = hashStencilID(id, nr, forceCol);
    std::vector<int> &bucket = buckets[h];
    int match = -1;
    for (size_t bi = 0; bi < bucket.size(); ++bi) {
      const int u = bucket[bi];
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
    } else {
      const int u = static_cast<int>(plan.uniqueNr.size());
      plan.uniqueNr.push_back(nr);
      uniqueIdOff.push_back(uniqueIds.size());
      for (int k = 0; k < nr; ++k)
        uniqueIds.push_back(id(k));
      plan.uniqueMapOff.push_back(totalMapEntries);
      totalMapEntries += static_cast<size_t>(nr) * static_cast<size_t>(nr);
      bucket.push_back(u);
      plan.feStencilIdx[idx] = u;
      if (maxBytes > 0 && totalMapEntries * sizeof(int32_t) > maxBytes) {
        // Exceeded LADRUNO_FAST_SCATTER_MAX_MB (R9-1 / R10-2): swap out all heap
        // buffers (capacity == 0) and cache capped=true for this (soe, model, gen)
        // so subsequent calls fall back to addA in O(1) with zero retained RAM.
        const int nUniqueSoFar = static_cast<int>(plan.uniqueNr.size());
        plan.releaseStorage();
        plan.capped = true;
        if (g_fastScatterCfg.stats) {
          const double ms = std::chrono::duration<double, std::milli>(
              std::chrono::steady_clock::now() - t0).count();
          std::fprintf(stderr,
              "fastScatter: nFE=%zu nUnique>=%d mapPoolBytes>=%zu buildMs=%.3f capped=1 capBytes=%zu\n",
              nFE, nUniqueSoFar, totalMapEntries * sizeof(int32_t), ms,
              plan.capacityBytes());
        }
        return nullptr;
      }
    }
  }

  plan.mapPool.resize(totalMapEntries);
  const int nUnique = static_cast<int>(plan.uniqueNr.size());
  if (nUnique > 0) {
    FillStencilCtx ctx;
    ctx.soe          = theSOE;
    ctx.uniqueNr     = &plan.uniqueNr;
    ctx.uniqueIdOff  = &uniqueIdOff;
    ctx.uniqueIds    = &uniqueIds;
    ctx.uniqueMapOff = &plan.uniqueMapOff;
    ctx.mapPool      = &plan.mapPool;

    const int nThreads = ladruno_loopThreads(nullptr);
    if (nThreads > 1 && nUnique >= 64) {
      ladruno_parallelFor(nUnique, nThreads, 4, &fillStencilBody, &ctx, 0);
    } else {
      for (int u = 0; u < nUnique; ++u)
        fillStencilBody(u, &ctx);
    }
  }

  if (g_fastScatterCfg.stats) {
    const double ms = std::chrono::duration<double, std::milli>(
        std::chrono::steady_clock::now() - t0).count();
    std::fprintf(stderr,
        "fastScatter: nFE=%zu nUnique=%d mapPoolBytes=%zu buildMs=%.3f capped=0 capBytes=%zu\n",
        nFE, nUnique, totalMapEntries * sizeof(int32_t), ms,
        plan.capacityBytes());
  }

  return &plan;
}
