---
wp: WP-278
title: "MSVC C1001 on ASDPlasticMaterial3D: two inline functions in one header with same-named function-local statics"
date: 2026-12-04
status: "fixed"
---
### MSVC 19.44 crashes (C1001, access violation in cl.exe) compiling `OPS_AllASDPlasticMaterial3Ds.cpp` once `LadrunoMaterialStatus.h` has two inline functions whose function-local statics share a name
- **Bites:**
  - **Which builds:** every Windows build of `ladruno` from #1216 (WP-278) until this fix.
  - **What fails:** `build.bat` stops in `OPS_Material` with `fatal error C1001: Internal compiler error`, each time at a different line inside Eigen (`CwiseBinaryOp.h`, `BinaryFunctors.h`). The stack shows `InvokeCompilerPassW` or `CloseTypeServerPDB`, and the Application log records a `cl.exe` crash.
  - **Not transient:** it repeats at `ninja -j 1` on the object alone, unlike the transient C1001 in `BUILD_GOTCHAS`.
  - **Why nobody saw it:** Linux CI (Zone-A, GCC) never compiles with MSVC.
- **Why:**
  - **The two statics:** WP-278 added `ladrunoFailedStepRevertDepth()` with `static std::atomic<int> nDepth(0);`. `ladrunoProbeScopeDepth()` in the same header already had `static thread_local int nDepth = 0;`. That is legal C++.
  - **Bisected on the nmb box, 2026-12-04, by the WP-232m orchestrator:**
    - the old header compiles;
    - the WP-253 block alone compiles;
    - adding the WP-278 block crashes;
    - renaming the WP-278 static to `nFailedRevertDepth`, with no other change, compiles.
  - **What triggers it:** likely the pair of same-named statics (thread_local and atomic) inside the very large, template-heavy ASDPlastic unit.
- **Workaround/status:** **fixed** by the rename, with a comment at the site. Give function-local statics unique names across a header's inline functions. The rule is not enforced by `ci/check_quirk_patterns.py`: a reliable detector needs a C++ parse.
