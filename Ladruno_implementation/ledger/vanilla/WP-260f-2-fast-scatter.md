---
wp: WP-260f
title: "WP-260f2: Contract #4 LadrunoFastScatter and ADR-74 dense AnalysisModel graphs -- vanilla rows"
date: 2026-12-14
files: ["`SRC/system_of_eqn/linearSOE/LinearSOE.h`", "`SRC/system_of_eqn/linearSOE/LinearSOE.cpp`", "`SRC/system_of_eqn/linearSOE/LinearSOESolver.h`", "`SRC/system_of_eqn/linearSOE/CMakeLists.txt`", "`SRC/system_of_eqn/linearSOE/pardiso/PARDISOGenLinSOE.h`", "`SRC/system_of_eqn/linearSOE/pardiso/PARDISOGenLinSOE.cpp`", "`SRC/analysis/integrator/TransientIntegrator.cpp`", "`SRC/analysis/integrator/IncrementalIntegrator.cpp`", "`SRC/analysis/model/AnalysisModel.cpp`"]
---
| `SRC/system_of_eqn/linearSOE/LinearSOE.h` | Added Contract #4 hooks: incremental NVI `virtual setSize(Graph&)`, protected `doSetSize(Graph&)`, global atomic `patternGeneration()`, `supportsMappedScatter()`, `locateEntry()`, `addAMapped()`, and `registerDestroyHook()` (R7-B1, R7-1). | WP-260f2 (draft) |
| `SRC/system_of_eqn/linearSOE/LinearSOE.cpp` | Implemented `LinearSOE::setSize` wrapper with global `std::atomic<uint64_t>` generation counter, `~LinearSOE()` destroy hook notification, and default `doSetSize`/`addAMapped` stubs. | WP-260f2 (draft) |
| `SRC/system_of_eqn/linearSOE/LinearSOESolver.h` | Added Contract #4 `virtual void setRelativeTolerance(double) {}` hook. | WP-260f2 (draft) |
| `SRC/system_of_eqn/linearSOE/CMakeLists.txt` | Registered `LadrunoFastScatter.{h,cpp}` in `OPS_SysOfEqn`. | WP-260f2 (draft) |
| `SRC/system_of_eqn/linearSOE/pardiso/PARDISOGenLinSOE.h` | Marked `setSize(Graph&) final`, moved implementation to `doSetSize`, declared `supportsMappedScatter()`, `locateEntry()`, `addAMapped()`, and `getSparseA()`. | WP-260f2 (draft) |
| `SRC/system_of_eqn/linearSOE/pardiso/PARDISOGenLinSOE.cpp` | Replaced $O(\text{nnz}\cdot\text{deg})$ insertion sort in `doSetSize` with copy + `std::sort` (R7-B2), implemented `locateEntry`, `addAMapped` (exact `addA` FP order + `symGuard` + `missWarned`, R7-5), and `getSparseA`. | WP-260f2 (draft) |
| `SRC/analysis/integrator/TransientIntegrator.cpp` | Wired `ladrunoGetFastScatterPlan` + `addAMapped` into serial `formTangent` fallback with `LADRUNO_FAST_SCATTER=0` kill switch (R7-2). | WP-260f2 (draft) |
| `SRC/analysis/integrator/IncrementalIntegrator.cpp` | Wired `ladrunoGetFastScatterPlan` + `addAMapped` into serial `formTangent` fallback with `LADRUNO_FAST_SCATTER=0` kill switch (R7-2). | WP-260f2 (draft) |
| `SRC/analysis/model/AnalysisModel.cpp` | Hosted `getDOFGraph()` and `getDOFGroupGraph()` on ADR-74 dense `ArrayOfTaggedObjects` (with `MapOfTaggedObjects` fallback), general stencil hash-consing via `Graph::addEdgeFast` with exact `R8-1` self-pair replay, `LADRUNO_BULK_GRAPH=0` kill switch, and `LADRUNO_DUMP_GRAPH` audit hook. | WP-260f2 (draft) |
