---
title: WP-298 — Matrix-free Newton-Krylov implicit MPM
project: Ladruno
tags:
  - mpm
  - implicit
  - matrix-free
  - performance
  - wp-298
---

# WP-298 — Matrix-free Newton–Krylov implicit MPM

Standalone work package (`wp/298-mpm-matrix-free-implicit`, provisional ID until the owner opens the WP-298 issue/PR; authored by Gemini, overseen by Claude). Default implicit MPM (`Mode A` via `LadrunoMPMPoint`) is untouched.

In Mode A, every implicit step runs `Domain::domainChange()`, assembles dense particle tangent matrices ($81\times 81$ for 3D `bspline2`, $192\times 192$ for 3D `bspline3`), and factors a 3D sparse matrix. HDF5 profiling (`ops.profiler`) measured `formTangent` at **81%–87%** of 3D Mode-A wall time (`domainChanged` is 8%–11%; `linearSolve` is 0.6%–3.2%). WP-298 adds an opt-in, single-phase, **matrix-free Newton–Krylov implicit MPM** solver (`Engine::advanceMatrixFree` in `LadrunoMPMMatrixFree.h`) that solves the exact Mode-A weak-form residual to hard engineering tolerance ($\le 10^{-8}$) with zero particle tangent assembly and zero sparse storage, threaded bit-identically via WP-253's `ladrunoThreads` contract.

---

## 1. Relation to WP-260 and Fork ADRs

WP-298 is a standalone work package outside the WP-260 solver-acceleration program (#1156), but touches overlapping solver and MPM infrastructure:

1. **Reconciliation with ADR-260 §6 (`260_ladruno_solver_acceleration_adr.md`, PR #1226):**
   - **§6.4 (Unpreconditioned JFNK, rejected):** WP-298 is **preconditioned** ($O(P)$ P2G elastic $d\times d$ nodal block-Jacobi / diagonal scaling eliminates the $10^4\times$–$10^6\times$ B-spline cut-cell stiffness spread) and uses a **$O(P\cdot n_s)$ consistent-to-first-order tangent $J\cdot v$** (cached spatial $D_c$, spatial hypo geometric stress, rank-1/rank-$d^2$ F-bar tangent), keeping finite-difference JVP only as an automatic stagnation/line-search fallback.
   - **§6.9 (Learned iterative solvers, rejected):** WP-298 uses **zero ML**, enforces a **hard residual tolerance** ($\le 10^{-8}$), requires no scalar potential (supports non-associated `DruckerPrager`, `LadrunoHS`, `LadrunoSANISAND`), and introduces zero external runtime dependencies (pure C++17). Neither §6.4 nor §6.9 applies.
2. **Dependencies on merged WPs:**
   - **WP-253 (#1147, merged):** WP-298 reuses the fork's single threading knob (`ladrunoThreads`, `ladruno_loopThreads`, `ladruno_parallelFor`, `QuietSpan`) and material thread-safety allowlist (`Material::ladrunoThreadSafeUpdate() && ladrunoThreadSafeForm()` → `Engine::matThreaded`), inheriting the WP-253 0-ULP bit-identity guarantee across thread counts.
   - **WP-260f (#1232, merged):** WP-260f threads Mode A's `LadrunoMPMPoint` element update, residual, and tangent loops under `ladrunoThreads`. All multi-threaded baselines in §5 run Mode A with `ladrunoThreads(NT)` + MKL `NT` so the comparison is against the threaded Mode-A baseline.
3. **Shared files with WP-260 packages (merge coordination):**
   - `SRC/domain/pattern/ladrunoMPM/LadrunoMPMCore.h`
   - `SRC/domain/pattern/ladrunoMPM/LadrunoMPMPattern.cpp`
   - `SRC/analysis/integrator/Newmark.h`

---

## 2. Targets, Owned Files & Contracts Touched

| # | Target | Verification Gate |
|---|---|---|
| T1 | Mode-A physics parity (2D & 3D, transient & quasi-static, `Linear` TimeSeries + `pforce`, Newmark $(\gamma,\beta)$, `ghost` springs using `P.V[p]`, `fbar` anti-locking, staged `LadrunoHS` & `LadrunoSANISAND`, `condForce`) | `tests/test_ladruno_mpm_matrixfree.py`: displacement-normalized $du = \|(\mathbf{x}_{\text{MF}}-\mathbf{x}_0)-(\mathbf{x}_A-\mathbf{x}_0)\|/\|\mathbf{x}_A-\mathbf{x}_0\| \le 10^{-8}$ |
| T2 | Material trial-statelessness audit (`setTrialStrain(e1) -> (e2) -> (e1)` without revert) across all 5 MPM-admitted materials in 2D & 3D | `mpm debug trialStateless`: `relStressDiff = 0.00e+00`, `relTanDiff = 0.00e+00` (10/10 cases) |
| T3 | Tangent consistency characterization (`tangentMatVec` vs residual) | `tests/mpm_matrixfree_core_check.cpp --taylor` (`T1`–`T5`): exact for `smallKin` (`3.4e-14`), first-order $O(\|F_{\text{rel}}-I\|)$ for finite-step `hypo` (`bspline2` + odd-fold particles) |
| T4 | WP-253 bit-identical threading across `ladrunoThreads` (`1, 4, 8, 16, 24`) with serial commit and deterministic lowest-index trial refusal | `test_r28_threaded_bit_identical_and_loop_structure` (`0 ULP` across all 8 particle fields, loop-structure guard `mpm debug threads`) + `test_r28_threaded_trial_refusal_lowest_index` (`1T == 8T`) |
| T5 | Fail-closed refusals and mutation gate | Refuses FE-coupled models, two-phase u-p, plates, tractions, `rayleigh betaK != 0`, non-Newmark integrators (`HHT`/`GeneralizedAlpha`), and `gridvel`/`fix` conflicts; `MUT_ZERO` & `MUT_SCALE` caught red |

### Owned Files
- **New:** `SRC/domain/pattern/ladrunoMPM/LadrunoMPMMatrixFree.h`, `tests/mpm_matrixfree_core_check.cpp`, `tests/test_ladruno_mpm_matrixfree.py`, `Ladruno_implementation/298_mpm_matrix_free_implicit.md`, `Ladruno_implementation/ledger/{implementations,vanilla}/WP-298-mpm-matrix-free-implicit.md`.
- **Modified (fork MPM host):** `SRC/domain/pattern/ladrunoMPM/{LadrunoMPMCore.h,LadrunoMPMPattern.h,LadrunoMPMPattern.cpp,LadrunoMPMImplicit.cpp,OPS_LadrunoMPM.cpp,CMakeLists.txt}`.
- **Modified (vanilla, 1 file):** `SRC/analysis/integrator/Newmark.h` — inline `void ladrunoGetParams(double &g, double &b) const` getter (mirrors `LoadControl::ladrunoGetIncrement` from WP-232f) so matrix-free mode adopts the user's Newmark $(\gamma, \beta)$ without silent fallback.

### User Interface (`mpm` subcommands)
- `mpm mode implicit|quasiStatic -matrixFree`
- `mpm solver direct|matrixFree [-tol r] [-maxIter n] [-krylov m] [-restarts r] [-newmark g b] [-jvp tangent|fd] [-precond block|diag]`
- `mpm info matrixFree|mfNewtonIters|mfKrylovIters|mfResEvals|mfMatVecs|mfFdFallbacks|mfNonMonotone|mfWallP2GUs|mfWallResUs|mfWallMatVecUs`
- `mpm debug trialStateless <p> <scale>`

---

## 3. Architecture & Determinism

`Engine::advanceMatrixFree` executes each step on the frozen step-start active grid without touching `Domain` or `LinearSOE`:

1. **Step-start P2G & deterministic transpose:** Computes supports (`foldedSupportOddOnly` / `particleSupport`), active-node filter (`gridIsAct` / `gridToLoc` read-only flat arrays), optional empty-node renormalization, compact CSR support arrays (with `pSc`/`pdSc` allocated and populated **only for odd-fold boundary particles** via `pOddOff[p]`, eliminating >92% of B-spline odd-fold scratch traffic, and `pGhostK` allocated only when `ghostOn`), and a once-per-step node-centric transpose `(supNodePtr, supNodeEnt, supNodeP)` (plus `(corNodePtr, corNodeIdx)` for `fbar`) in strictly ascending particle order. When `ladrunoThreads > 1`, support construction, active filtering, CSR fill, `D0` push, and node-centric P2G gather (`mNode`, `ghostNode`, `vHat`, `aHat`, `fExt`, `diagK`, `blockK0`) all run via `Engine::forBlocks` (`ladruno_parallelFor`) with zero data races and exact serial summation order.
2. **Stateless residual `evalResidual`:** Computes particle kinematics, admissibility, `setTrialStrain`, stress push, and pulls back a 9-double spatial flux `P_flux = vol * (sg - pbar*I) * Fi^T` per particle; then runs `gatherNodalForce` over active nodes in ascending particle order. Under `matThreaded`, trial refusals use an atomic minimum particle index (`minFailP`) + ascending block scan → `Engine::lastMatFail` → `adapter->trialFail`, guaranteeing the lowest failing particle index is reported identically at every thread count. Non-allowlisted materials (`ElasticIsotropicPlaneStrain2D`, `LadrunoJ2`) automatically run the split path (serial materials inside `QuietSpan`, threaded transfer and `tangentMatVec`).
3. **Consistent-to-first-order tangent matvec `tangentMatVec`:** Caches pushed spatial $D_c$ once per Newton iteration (`buildLinearization`) and computes $J\cdot v$ on flat arrays only (zero `NDMaterial` calls!) via $O(P\cdot n_s)$ gather–multiply–scatter (`B^T D_c B` + spatial hypo geometric stress $\operatorname{tr}(L)\sigma - \sigma L^T + \Omega\sigma - \sigma\Omega$ + F-bar tangent + ghost + inertia), sharing `gatherNodalForce` for 0-ULP bit-identity across thread counts. Stagnation (`rCur > 0.35 * rPrev` twice) or line-search failure automatically falls back to FD-JVP for that Newton step.
4. **Clean final trial & serial commit:** After convergence ($\|\mathbf{g}\| \le \text{tol}\cdot\max(r_0, \|\mathbf{f}_{\text{ext}}\|_2, 10^{-12})$), runs one final clean `evalResidual(u_sol, g, saveTrial=true)` so committed material states never reflect a Krylov perturbation, then commits particle materials **serially** (WP-253 / WP-260f rule), followed by Mode-A-identical G2P and `condForce` export.

---

## 4. Verification Gates (Passed)

- **Static gates:** `python ci/check_quirk_patterns.py` → `0 finding(s)`; `python ci/check_ledger_fragments.py` → `OK (1344 fragments, 0 errors, 0 warns)`.
- **Full 5-target Windows build (`Ladruno_scripts\build.bat`, MSVC 19.44 Release at `ee0ed13d2`):** `OpenSees.exe`, `OpenSeesSP.exe`, `OpenSeesMP.exe`, `opensees.pyd`, and `openseesmp.pyd` all built and verified cleanly in `dist\`.
- **Linux `g++ 11.4` build (`esmeralda`, `build/Release/OpenSeesPy.so` with threaded MKL PARDISO at `ee0ed13d2`):** Full host wiring (`LadrunoMPMMatrixFree.h`, `LadrunoMPMPattern.cpp`, `LadrunoMPMImplicit.cpp`, `OPS_LadrunoMPM.cpp`, `Newmark.h`) compiles, links, and passes **11/11** WP-298 runtime tests (`tests/test_ladruno_mpm_matrixfree.py` incl. 3D DP parity) + **ASan+UBSan** (4T, zero errors/UB) on Linux; every 3D WP-298 SHA-256 hash on Linux `g++ 11.4` (`661ae93b5b76`, `9d832e6d5baa`, `b75b709e3c52`) is **0-ULP bit-identical** to Windows MSVC 19.44 and to pre-B1 `8457e8160`.
- **Matrix-free OpenSeesPy suite (`tests/test_ladruno_mpm_matrixfree.py`):** `10 passed, 0 failed`:
  - 2D parity (`du`): Elastic Transient `2.81e-11`, Elastic QS `5.48e-12`, `Linear` Ramp + `Newmark(0.6)` + Ghost `3.00e-13`, DP Footing+`fbar` `2.92e-11`, Staged `LadrunoHS` `7.45e-11`, Staged `LadrunoSANISAND` `4.83e-11`.
  - Material trial-statelessness audit: 10/10 (`ElasticIsotropic`, `DruckerPrager`, `LadrunoJ2`, `LadrunoHS`, `LadrunoSANISAND` in 2D & 3D) returned `0.00e+00` / `0.00e+00`.
  - Bit-identity & loop-structure guard (`1, 4, 8` threads): `0 ULP` diff across all 8 particle fields (`x, v, V, F, R, epsHat, sigHat, sig`) on 3D `ElasticIsotropic` (`[n,n]`), 3D `DruckerPrager` (`[n,n]`), 2D `DruckerPrager+fbar` (`[n,n]`), 2D `ElasticIsotropic` (`[n,1]`), and 2D `LadrunoJ2` (`[n,1]`).
  - Two-particle trial refusal (`mpm debug failTrial` on particles `250` and `17`): identical error message naming `particle id 17` at 1T and 8T.
- **Full MPM + Mode-A + Tcl regression at HEAD (`dist\bin`, 8 suites):** `164 passed, 9 skipped (Zone-B LADRUNO_MPM_GATES=1), 1 xfailed, 0 failed` (`test_ladruno_mpm_matrixfree.py`, `test_ladruno_mpm_implicit_gates.py`, `test_ladruno_mpm_implicit_engine.py`, `test_ladruno_mpm_antilocking_switch.py`, `test_ladruno_mpm_soil_admission.py`, `test_ladruno_mpm_bspline_basis.py`, `test_ladruno_mpm_wp253_threads.py`, `test_ladruno_mpm_wp258_soil_threads.py` — including all 10 Tcl `OpenSees.exe` tests).
- **Mutation gate (`tests/mpm_matrixfree_core_check.cpp`):** `MUT_ZERO` and `MUT_SCALE` both fail red.
- **Taylor test (`--taylor`, `bspline2` + 4–42 odd-fold boundary particles, $\varepsilon = 10^{-2}\dots 10^{-6}$):**
  - `T1` (`smallKin=1`, Elastic): machine-exact (`relErr = 3.40e-14`).
  - `T2`/`T3` (Large-Rot `hypo`, `25.2°`/`24.7°`, `fbar=0/1`): slope `1.000`, `relErr = 4.63e-3` / `8.06e-3`.
  - `T4`/`T5` (Plastic Non-Assoc DP `hypo`, `1.20°`/`1.36°`, `fbar=0/1`): slope `2.001`/`2.625` down to `1e-4`, flooring at `7.02e-6` / `5.61e-4` (slope ~1).

---

## 5. Evidence Tables (Homogeneous-CPU `esmeralda` Medians — Matched Accuracy)

**Provenance:** Commit `ee0ed13d2` (including odd-only `pSc`/`pdSc` P2G optimization; Mode-A baseline identical to `8457e8160`), binary `~/wp298_bench/OpenSees/build/Release/OpenSeesPy.so` (Linux `g++ 11.4` Release + threaded Intel MKL PARDISO, mtime `2026-12-12 11:44:18`), host **`esmeralda`** (homogeneous AMD Ryzen 9 5900X, 12 physical cores / 24T, `OMP_PROC_BIND=close OMP_PLACES=cores`, median of 3 runs; Slurm controller was offline so runs executed directly on low-load homogeneous cores with physical-core pinning — every triplet spread across all 16 rows is **0.2%–5.0%** for Mode A and **0.3%–2.4%** for WP-298, well below the 10% hygiene cap).

**Matched-accuracy protocol (R4-2):** For every case, the Mode-A `NormUnbalance` tolerance is set to the **loosest tolerance achieving displacement-normalized error $du \le 10^{-6}$ against a tight Mode-A `1e-6` reference**:
- 3D `DruckerPrager` (`12×12×6`, `16×16×8`, `20×20×10`): `tol = 1e-1` → `du = 1.4e-9–2.9e-8` (vs tight `1e-6` ref).
- 3D `LadrunoHS` (`8×8×5`, `dt=0.025` & `dt=0.05` `NewtonLineSearch`): `tol = 1e-4` → `du = 2.2e-8–5.3e-8` (whereas `1e-2` only reached `du = 6.5e-5` and `1e-3` reached `1.25e-6–1.80e-6`).
- Both Mode A (**WP-260f** threaded `LadrunoMPMPoint` update/residual/tangent + threaded MKL `Pardiso`) and **WP-298** (`ladrunoThreads(NT)`, relative `tol = 1e-8`) run at the same `NT`, and every row reports `NR/step` and `du` vs the tight `1e-6` reference for **both** modes.

### 5.1 3D Transient Scaling — Mode A (WP-260f + Pardiso) vs. WP-298 (`bspline2`, Steady-State s/step)

| 3D Case (Matched `tol`) | Particles / DOFs | `NT` | Mode A med `[r1, r2, r3]` (spr, `NR/st`, `du`) | **WP-298 med `[r1, r2, r3]` (spr, `NR/st`, `du`, P2G/RES/MV)** | **Speedup** | WP-298 Hash (`x‖sig`) |
|---|---:|---:|---:|---:|---:|---|
| `DP 12×12×6` (`dt=0.02`, 3 ss, `tol=1e-1`) | 6,912 / 4,056 | `1` | `2.695 s/st` `[2.665,2.799,2.695]` (`5.0%`, `3.00`, `2.9e-8`) | **`0.147 s/st`** `[0.148,0.145,0.147]` (`1.9%`, `3.00`, `1.7e-9`, `0.021/0.053/0.064`) | **`18.4×`** | `661ae93b5b76` |
| | | `4` | `1.903 s/st` `[1.901,1.903,1.914]` (`0.7%`, `3.00`, `2.9e-8`) | **`0.046 s/st`** `[0.046,0.046,0.046]` (`0.4%`, `3.00`, `1.7e-9`, `0.010/0.014/0.017`) | **`41.3×`** | `661ae93b5b76` *(0 ULP)* |
| | | `8` | `1.817 s/st` `[1.809,1.817,1.822]` (`0.7%`, `3.00`, `2.9e-8`) | **`0.034 s/st`** `[0.034,0.034,0.034]` (`0.8%`, `3.00`, `1.7e-9`, `0.009/0.008/0.012`) | **`53.4×`** | `661ae93b5b76` *(0 ULP)* |
| | | `12` | `1.822 s/st` `[1.810,1.832,1.822]` (`1.2%`, `3.00`, `2.9e-8`) | **`0.028 s/st`** `[0.028,0.028,0.028]` (`0.8%`, `3.00`, `1.7e-9`, `0.008/0.006/0.008`) | **`65.9×`** | `661ae93b5b76` *(0 ULP)* |
| `DP 16×16×8` (`dt=0.02`, 2 ss, `tol=1e-1`) | 16,384 / 8,670 | `1` | `7.511 s/st` `[7.477,7.539,7.511]` (`0.8%`, `3.50`, `1.4e-9`) | **`0.423 s/st`** `[0.423,0.423,0.420]` (`0.7%`, `3.50`, `2.9e-10`, `0.057/0.155/0.187`) | **`17.8×`** | `9d832e6d5baa` |
| | | `8` | `5.132 s/st` `[5.132,5.152,5.131]` (`0.4%`, `3.50`, `1.4e-9`) | **`0.095 s/st`** `[0.094,0.096,0.095]` (`1.7%`, `3.50`, `2.9e-10`, `0.024/0.026/0.032`) | **`54.0×`** | `9d832e6d5baa` *(0 ULP)* |
| | | `12` | `5.123 s/st` `[5.123,5.118,5.138]` (`0.4%`, `3.50`, `1.4e-9`) | **`0.080 s/st`** `[0.080,0.080,0.079]` (`1.2%`, `3.50`, `2.9e-10`, `0.022/0.021/0.023`) | **`64.3×`** | `9d832e6d5baa` *(0 ULP)* |
| `DP 20×20×10` (`dt=0.02`, 2 ss, `tol=1e-1`) | **32,000 / 15,876** | `1` | `15.349 s/st` `[15.464,15.349,15.322]` (`0.9%`, `3.50`, `4.9e-9`) | **`0.906 s/st`** `[0.911,0.889,0.906]` (`2.4%`, `3.50`, `5.9e-10`, `0.109/0.317/0.434`) | **`16.9×`** | `b75b709e3c52` |
| | | `8` | `10.711 s/st` `[10.848,10.688,10.711]` (`1.5%`, `3.50`, `4.9e-9`) | **`0.201 s/st`** `[0.202,0.201,0.199]` (`1.1%`, `3.50`, `5.9e-10`, `0.048/0.053/0.073`) | **`53.2×`** | `b75b709e3c52` *(0 ULP)* |
| | | `12` | `10.266 s/st` `[10.257,10.266,10.340]` (`0.8%`, `3.50`, `4.9e-9`) | **`0.170 s/st`** `[0.172,0.170,0.169]` (`1.8%`, `3.50`, `5.9e-10`, `0.043/0.045/0.054`) | **`60.6×`** | `b75b709e3c52` *(0 ULP)* |
| `LadrunoHS 8×8×5` (`dt=0.025`, 3 ss, `tol=1e-4`) | 2,560 / 1,701 | `1` | `1.473 s/st` `[1.467,1.473,1.473]` (`0.4%`, `5.00`, `5.3e-8`) | **`0.135 s/st`** `[0.135,0.136,0.135]` (`0.8%`, `5.00`, `2.4e-9`, `0.007/0.068/0.056`) | **`10.9×`** | `ba84243287b2` |
| | | `8` | `0.850 s/st` `[0.850,0.850,0.862]` (`1.4%`, `5.00`, `5.3e-8`) | **`0.028 s/st`** `[0.028,0.028,0.028]` (`0.4%`, `5.00`, `2.4e-9`, `0.003/0.010/0.010`) | **`30.7×`** | `ba84243287b2` *(0 ULP)* |
| | | `12` | `0.866 s/st` `[0.866,0.866,0.865]` (`0.2%`, `5.00`, `5.3e-8`) | **`0.022 s/st`** `[0.022,0.022,0.022]` (`0.3%`, `5.00`, `2.4e-9`, `0.003/0.007/0.008`) | **`39.5×`** | `ba84243287b2` *(0 ULP)* |

*Note on odd-only `pSc`/`pdSc` optimization (`ee0ed13d2`):* Compacting odd-fold B-spline storage cut 8T/12T `P2G` by **`1.80×–1.93×`** (`20×20×10` 12T: `0.082 → 0.043 s`) and improved `RES` cache locality (`0.460 → 0.317 s` at 1T), lifting 12T 3D DP speedups from `45.8×–47.3×` (`8457e8160`) to **`60.6×–65.9×`** (`ee0ed13d2`) with exact 0-ULP hash identity.

*Note on local `nmb` `16×16×8` 8T check (R4-1c):* An earlier unpinned shared-workstation run showed `16×16×8` Mode A slower at 8T than 1T. A dedicated P-core-pinned (`0xFFFF`) diagnostic on `nmb` (`MKL=1` vs `MKL=8`) confirmed zero MKL oversubscription and clean monotonic Mode-A scaling (`10.672 s/st` at `1T/MKL=1`, `10.295 s/st` at `1T/MKL=8`, `7.408 s/st` at `8T/MKL=1`, `7.398 s/st` at `8T/MKL=8`), matching `esmeralda` (`7.511 → 5.132 s/st`, `1.46×`). The earlier inversion was concurrent shared-workstation interference plus hybrid P/E-core placement.

### 5.2 Robustness Comparison (`LadrunoHS` `8×8×5`, `dt = 0.05 s`, 2 Steps — Both Line-Searched, Matched `tol = 1e-4`)
With undamped `algorithm("Newton")`, Mode A 2-cycled (`Norm = 88.66`) on `LadrunoHS`'s yield-cap corner at `dt = 0.05 s` and cut the step (for both `smallKin=0` and `smallKin=1`). Pairing Mode A with `algorithm("NewtonLineSearch", "-tol", 0.8)` at matched `tol = 1e-4` removes the cut completely, giving a clean like-for-like comparison on `esmeralda` (median of 3 runs, 0 cuts in both):

| `NT` | Mode A (`NewtonLineSearch -tol 0.8`, `tol=1e-4`, `NR=6.00/st`, `du=2.2e-8`) | **WP-298 (Armijo backtracking, `NR=5.50/st`, `du=4.7e-9`)** | **Speedup** | WP-298 Hash |
|---:|---:|---:|---:|---|
| `1` | `3.502 s` `[3.511,3.502,3.500]` (`spr 0.3%`, 0 cuts) | **`0.358 s`** `[0.360,0.358,0.357]` (`spr 0.6%`, 0 cuts) | **`9.8×`** | `dbcd1b75203f` |
| `8` | `2.012 s` `[2.012,2.018,2.011]` (`spr 0.4%`, 0 cuts) | **`0.076 s`** `[0.076,0.075,0.076]` (`spr 0.5%`, 0 cuts) | **`26.6×`** | `dbcd1b75203f` *(0 ULP)* |
| `12` | `1.995 s` `[1.984,1.995,1.995]` (`spr 0.5%`, 0 cuts) | **`0.060 s`** `[0.060,0.060,0.060]` (`spr 0.3%`, 0 cuts) | **`33.2×`** | `dbcd1b75203f` *(0 ULP)* |

### 5.3 3D Quasi-Static Footing (Zero Inertia, 1T, 0 Cuts — Shared Workstation, Provisional)
`mode quasiStatic -matrixFree` (1 geostatic + 3 steps `dz = -0.004 m`, `bspline2` DP, local `nmb` 1T):
- `6×6×4` (1,152 p): Pardiso `0.574 s/st` vs WP-298 `0.075 s/st` (**`7.7×`**), `kry/NR = 22.2`, `du = 2.18e-08`.
- `8×8×5` (2,560 p): Pardiso `1.457 s/st` vs WP-298 `0.178 s/st` (**`8.2×`**), `kry/NR = 28.1`, `du = 1.73e-08`.
- `10×10×6` (4,800 p): Pardiso `2.860 s/st` vs WP-298 `0.327 s/st` (**`8.8×`**), `kry/NR = 28.5`, `du = 4.85e-08`.

### 5.4 Residual-Loop Thread Scaling (`0-ULP` Bit-Identical)
- `esmeralda` OpenSeesPy (`ee0ed13d2`, `1 → 4 → 8 → 12` physical cores, Table 5.1): `RES` scales **`7.0×`–`9.7×`** (`DP 12×12×6`: `0.053 → 0.006 s`, `DP 20×20×10`: `0.317 → 0.045 s`, `LadrunoHS 8×8×5`: `0.068 → 0.007 s`); `MV` scales **`7.0×`–`8.1×`**; `P2G`/`RES`/`MV` are balanced at 12T (`25% / 26% / 32%` on `20×20×10`).
- Standalone 24-thread `esmeralda` (`g++ -O3 -fopenmp -ffp-contract=off`, `20×20×10` = 32,000 p, toy DP): `bspline2` `RES` `3.396s → 0.933s (4T) → 0.483s (8T) → 0.381s (24T, 8.9×)`; `bspline3` `RES` `4.307s → 1.162s (4T) → 0.679s (8T) → 0.467s (24T, 9.2×)`.

---

## 6. Known Limits

1. **Single-phase, uncoupled MPM only:** Coupled FE–MPM (`domainHasFreeDOF`), two-phase u-p, plates, tractions, `rayleigh betaK != 0`, and non-Newmark transient integrators (`HHT`/`GeneralizedAlpha`) are explicitly refused and remain on Mode A / Route S.
2. **Material threading allowlist (WP-253 / WP-260f §9):** `ElasticIsotropicPlaneStrain2D` (2D elastic) and `LadrunoJ2` do not answer `ladrunoThreadSafeForm()`, so their `evalResidual` material calls stay serial while transfer and `tangentMatVec` thread (`mpm debug threads == [NT, 1]`).
3. **Slender / very large quasi-static 3D grids:** Nodal block-Jacobi / diagonal preconditioning handles compact 3D quasi-static soil blocks well (`kry/NR ≈ 22–29` up to 5k particles), but Krylov counts grow as $O(N_x)$ on slender bending or `20×20×10+` quasi-static grids without a coarse solver.

---

## 7. Pre-Upstream Checklist (R4-4)

- [x] **Homogeneous `esmeralda` headline table (R4-1d / R4-2):** Completed at `ee0ed13d2` on AMD Ryzen 9 5900X (`OMP_PROC_BIND=close OMP_PLACES=cores`), matched-accuracy (`du ≤ 1e-6` vs tight `1e-6` ref) on every row, all 16 WP-298 triplet spreads `0.3%–2.4%` (Mode A `0.2%–5.0%`, all ≤ 10%).
- [x] **Local 5-target Windows build (`Ladruno_scripts\build.bat`, serialized per WP-260 plan §0):** All 5 targets (`OpenSees.exe`, `OpenSeesSP.exe`, `OpenSeesMP.exe`, `opensees.pyd`, `openseesmp.pyd`) built cleanly at `ee0ed13d2`.
- [x] **Linux `g++` build of OpenSees with WP-298 host wiring + `Newmark.h`:** `build/Release/OpenSeesPy.so` built cleanly with `g++ 11.4` + threaded MKL PARDISO on `esmeralda`, passing **11/11** WP-298 runtime tests + ASan+UBSan (4T) with 0-ULP cross-OS SHA-256 identity.
- [x] **Mode-A + WP-253 + WP-258 + Tcl regression suites at HEAD (`dist\bin`):** `164 passed, 9 skipped (LADRUNO_MPM_GATES=1), 1 xfailed, 0 failed` across all 8 MPM suites (including all 10 Tcl tests).
- [x] **Static & naming gates:** `check_quirk_patterns.py` (`0` findings), `check_ledger_fragments.py` (`0` errors, `0` warns), fork-facing naming check passes with zero legacy/research-label hits in WP-298 fork files.
- [x] **Out-of-scope Mode-A tangent finding separated:** Removed from WP-298 Known Limits and handed to the owner as a standalone one-line proposal (*Separate follow-up proposal for coupled FE–MPM Mode A: factor `LadrunoMPMPoint::getTangentStiff`'s $O(n_s^2)$ `B^T D B` assembly, which accounts for 81%–87% of 3D Mode-A wall time*).
- [ ] **Owner action (not agent-run):** Open WP-298 issue/PR from `wp/298-mpm-matrix-free-implicit` against `ladruno` (reserving WP-298) and confirm Zone-A CI green.
