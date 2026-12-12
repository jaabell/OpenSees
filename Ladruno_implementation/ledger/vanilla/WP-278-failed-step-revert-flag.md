---
wp: WP-278
title: "WP-278 the failed-step revert flag -- 3 vanilla row(s)"
date: 2026-12-04
files: ["`SRC/analysis/analysis/StaticAnalysis.cpp`", "`SRC/analysis/analysis/DirectIntegrationAnalysis.cpp`", "`SRC/analysis/analysis/VariableTimeStepDirectIntegrationAnalysis.cpp`"]
table: "main"
---
| `SRC/analysis/analysis/StaticAnalysis.cpp` | `// Ladruno WP-278`: each of the five `the_Domain->revertToLastCommit()` calls in `analyze()` (all on a failure branch: the AnalysisModel, the Integrator's newStep, the Algorithm, the sensitivity algorithm under `_RELIABILITY`, the Integrator's commit) runs inside a `LadrunoFailedStepRevertScope` (fork header `LadrunoMaterialStatus.h`, `+#include`), an RAII flag that tells a material the revert undoes a FAILED step. LadrunoSANISAND's default tangent re-opens its safe first step only then; drivers that revert by design (LadrunoStaggeredDriver, MPM implicit/two-phase, contact) do not set it. No numerical effect on any other material. | WP-278 [#1216](https://github.com/nmorabowen/OpenSees/pull/1216) |
| `SRC/analysis/analysis/DirectIntegrationAnalysis.cpp` | `// Ladruno WP-278`: the same scope around the five failure-branch reverts of `analyzeStep()` (AnalysisModel, newStep, Algorithm, `_RELIABILITY` sensitivities, commit). | WP-278 [#1216](https://github.com/nmorabowen/OpenSees/pull/1216) |
| `SRC/analysis/analysis/VariableTimeStepDirectIntegrationAnalysis.cpp` | `// Ladruno WP-278`: the same scope around its three failure reverts (AnalysisModel, `_RELIABILITY` sensitivities, and the failed-step revert before the time step is cut). | WP-278 [#1216](https://github.com/nmorabowen/OpenSees/pull/1216) |
