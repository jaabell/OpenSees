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

1. **Step-start P2G & deterministic transpose:** Computes supports (`foldedSupport` / `particleSupport`), active-node filter (`gridIsAct` / `gridToLoc` read-only flat arrays), optional empty-node renormalization, compact CSR support arrays, and a once-per-step node-centric transpose `(supNodePtr, supNodeEnt, supNodeP)` (plus `(corNodePtr, corNodeIdx)` for `fbar`) in strictly ascending particle order. When `ladrunoThreads > 1`, support construction, active filtering, CSR fill, `D0` push, and node-centric P2G gather (`mNode`, `ghostNode`, `vHat`, `aHat`, `fExt`, `diagK`, `blockK0`) all run via `Engine::forBlocks` (`ladruno_parallelFor`) with zero data races (TSan-clean) and exact serial summation order.
2. **Stateless residual `evalResidual`:** Computes particle kinematics, admissibility, `setTrialStrain`, stress push, and pulls back a 9-double spatial flux `P_flux = vol * (sg - pbar*I) * Fi^T` per particle; then runs `gatherNodalForce` over active nodes in ascending particle order. Under `matThreaded`, trial refusals use an atomic minimum particle index (`minFailP`) + ascending block scan → `Engine::lastMatFail` → `adapter->trialFail`, guaranteeing the lowest failing particle index is reported identically at every thread count. Non-allowlisted materials (`ElasticIsotropicPlaneStrain2D`, `LadrunoJ2`) automatically run the split path (serial materials inside `QuietSpan`, threaded transfer and `tangentMatVec`).
3. **Consistent-to-first-order tangent matvec `tangentMatVec`:** Caches pushed spatial $D_c$ once per Newton iteration (`buildLinearization`) and computes $J\cdot v$ on flat arrays only (zero `NDMaterial` calls!) via $O(P\cdot n_s)$ gather–multiply–scatter (`B^T D_c B` + spatial hypo geometric stress $\operatorname{tr}(L)\sigma - \sigma L^T + \Omega\sigma - \sigma\Omega$ + F-bar tangent + ghost + inertia), sharing `gatherNodalForce` for 0-ULP bit-identity across thread counts. Stagnation (`rCur > 0.35 * rPrev` twice) or line-search failure automatically falls back to FD-JVP for that Newton step.
4. **Clean final trial & serial commit:** After convergence ($\|\mathbf{g}\| \le \text{tol}\cdot\max(r_0, \|\mathbf{f}_{\text{ext}}\|_2, 10^{-12})$), runs one final clean `evalResidual(u_sol, g, saveTrial=true)` so committed material states never reflect a Krylov perturbation, then commits particle materials **serially** (WP-253 / WP-260f rule), followed by Mode-A-identical G2P and `condForce` export.

---

## 4. Verification Gates (Passed)

- **Static gates:** `python ci/check_quirk_patterns.py` → `0 finding(s)`; `python ci/check_ledger_fragments.py` → `OK (1344 fragments, 0 errors, 0 warns)`.
- **Matrix-free OpenSeesPy suite (`tests/test_ladruno_mpm_matrixfree.py`):** `10 passed, 0 failed` (`0.94 s`):
  - 2D parity (`du`): Elastic Transient `2.81e-11`, Elastic QS `5.48e-12`, `Linear` Ramp + `Newmark(0.6)` + Ghost `3.00e-13`, DP Footing+`fbar` `2.92e-11`, Staged `LadrunoHS` `7.45e-11`, Staged `LadrunoSANISAND` `4.83e-11`.
  - Material trial-statelessness audit: 10/10 (`ElasticIsotropic`, `DruckerPrager`, `LadrunoJ2`, `LadrunoHS`, `LadrunoSANISAND` in 2D & 3D) returned `0.00e+00` / `0.00e+00`.
  - Bit-identity & loop-structure guard (`1, 4, 8` threads): `0 ULP` diff across all 8 particle fields (`x, v, V, F, R, epsHat, sigHat, sig`) on 3D `ElasticIsotropic` (`[n,n]`), 3D `DruckerPrager` (`[n,n]`), 2D `DruckerPrager+fbar` (`[n,n]`), 2D `ElasticIsotropic` (`[n,1]`), and 2D `LadrunoJ2` (`[n,1]`).
  - Two-particle trial refusal (`mpm debug failTrial` on particles `250` and `17`): identical error message naming `particle id 17` at 1T and 8T.
- **WP-253 / WP-258 / Mode-A regression:** `43 passed, 10 skipped (Tcl-only), 0 failed` (`test_ladruno_mpm_wp253_threads.py`, `test_ladruno_mpm_wp258_soil_threads.py`, `test_ladruno_mpm_implicit_gates.py`).
- **Mutation gate (`tests/mpm_matrixfree_core_check.cpp`):** `MUT_ZERO` and `MUT_SCALE` both fail red.
- **Taylor test (`--taylor`, `bspline2` + 4–42 odd-fold boundary particles, $\varepsilon = 10^{-2}\dots 10^{-6}$):**
  - `T1` (`smallKin=1`, Elastic): machine-exact (`relErr = 3.40e-14`).
  - `T2`/`T3` (Large-Rot `hypo`, `25.2°`/`24.7°`, `fbar=0/1`): slope `1.000`, `relErr = 4.63e-3` / `8.06e-3`.
  - `T4`/`T5` (Plastic Non-Assoc DP `hypo`, `1.20°`/`1.36°`, `fbar=0/1`): slope `2.001`/`2.625` down to `1e-4`, flooring at `7.02e-6` / `5.61e-4` (slope ~1).

---

## 5. Evidence Tables (Local Quiet `nmb` Host — Provisional Workstation Medians)

**Provenance:** Commit `59e2a92e0`, binary `dist/bin/opensees.pyd` (MSVC 19.44 Release, mtime `2026-12-12 01:59:31`), local `nmb` workstation (Intel i7-13700KF: 8 P-cores/16T + 8 E-cores, Windows 11, idle host during measurement, median of 3 repeats). Mode A runs with `ladrunoThreads(NT)` (**WP-260f** threaded `LadrunoMPMPoint` update/residual/tangent) + `Pardiso` (`MKL_NUM_THREADS=NT`) at matched Newton tolerance (`NormUnbalance 2e-2` for DP, `1e-2` for HS); WP-298 runs with `ladrunoThreads(NT)` at relative `tol = 1e-8`. Note: unpinned 1T runs on Intel's hybrid P/E-core scheduler show occasional E-core placement (all 3 raw run times are shown in brackets; clean owner-window / `esmeralda` Slurm exclusive runs should be taken before publishing final paper numbers).

### 5.1 3D Transient Scaling — Mode A (WP-260f + Pardiso) vs. WP-298 (`bspline2`, Steady-State s/step)

| 3D Case | Particles / DOFs | `NT` | Mode A WP-260f + Pardiso med `[r1, r2, r3]` | **WP-298 med `[r1, r2, r3]` (P2G / RES / MV)** | **Speedup (med)** | **`du` / `ds`** | WP-298 Hash (`x‖sig`) |
|---|---:|---:|---:|---:|---:|---:|---|
| `DP 12×12×6` (`dt=0.02`, 3 ss) | 6,912 / 4,056 | `1` | `4.136 s/st` `[4.136, 4.136, 4.141]` | **`0.163 s/st`** `[0.166, 0.163, 0.162]` (`0.032/0.048/0.072`) | **`25.4×`** | `3.76e-09` / `6.07e-09` | `661ae93b5b76` |
| | | `8` | `3.073 s/st` `[2.771, 3.073, 3.282]` | **`0.068 s/st`** `[0.068, 0.069, 0.067]` (`0.024/0.014/0.019`) | **`45.5×`** | `3.76e-09` / `6.07e-09` | `661ae93b5b76` *(0 ULP)* |
| `DP 16×16×8` (`dt=0.02`, 2 ss) | 16,384 / 8,670 | `1` | `11.052 s/st` `[10.743, 11.052, 23.888]` | `0.994 s/st` `[0.945, 0.994, 1.221]` (`0.172/0.261/0.501`) | `11.1×`* | `1.41e-09` / `3.99e-09` | `9d832e6d5baa` |
| | | `8` | `13.539 s/st` `[13.469, 13.539, 14.082]` | **`0.256 s/st`** `[0.246, 0.256, 0.266]` (`0.076/0.049/0.081`) | **`53.0×`** | `1.41e-09` / `3.99e-09` | `9d832e6d5baa` *(0 ULP)* |
| `DP 20×20×10` (`dt=0.02`, 2 ss) | **32,000 / 15,876** | `1` | `57.786 s/st` `[57.786, 52.974, 62.584]` | `2.172 s/st` `[2.172, 2.279, 2.152]` (`0.392/0.564/1.101`) | **`26.6×`** | `6.45e-10` / `2.41e-09` | `b75b709e3c52` |
| | | `8` | `34.025 s/st` `[39.024, 34.025, 23.220]` | **`0.310 s/st`** `[0.321, 0.310, 0.305]` (`0.124/0.053/0.063`) | **`109.7×`** (`74.9×` vs min A) | `6.45e-10` / `2.41e-09` | `b75b709e3c52` *(0 ULP)* |
| `LadrunoHS 8×8×5` (`dt=0.025`, 3 ss) | 2,560 / 1,701 | `1` | `2.155 s/st` (0 cuts) | **`0.149 s/st`** (0 cuts) | **`14.5×`** | `6.48e-05`† | `a8c460dfab71` |
| | | `8` | `1.704 s/st` (0 cuts) | **`0.053 s/st`** (0 cuts) | **`31.9×`** | `6.48e-05`† | `a8c460dfab71` *(0 ULP)* |

*\*1T `16×16×8` MF landed on an E-core (`0.994 s` vs `0.430 s` on P-core). †`du = 6.48e-05` reflects Mode A's relaxed `1e-2` matched tolerance; vs tight Mode A `1e-6`, WP-298 achieves `du = 9.69e-10`, `ds = 2.17e-09`.*

### 5.2 Robustness Comparison (`LadrunoHS` `8×8×5`, `dt = 0.05 s`, 2 Steps — Both Line-Searched)
With undamped `algorithm("Newton")`, Mode A 2-cycled (`Norm = 88.66`) on `LadrunoHS`'s yield-cap corner at `dt = 0.05 s` and cut the step (for both `smallKin=0` and `smallKin=1`). Pairing Mode A with `algorithm("NewtonLineSearch", "-tol", 0.8)` removes the cut completely, giving a clean like-for-like comparison (median of 3 runs, 0 cuts in both):

| `NT` | Mode A (`NewtonLineSearch -tol 0.8`, WP-260f + MKL) | **WP-298 (Armijo backtracking)** | **Speedup** | `du` / `ds` (vs `1e-2` Mode A) | WP-298 Hash |
|---:|---:|---:|---:|---:|---|
| `1` | `5.196 s` (0 cuts) | **`0.401 s`** (0 cuts) | **`13.0×`** | `8.63e-05` / `1.85e-05` | `1fa62e1ae616` |
| `8` | `4.199 s` (0 cuts) | **`0.258 s`** (0 cuts) | **`16.3×`** | `8.63e-05` / `1.85e-05` | `1fa62e1ae616` *(0 ULP)* |

### 5.3 3D Quasi-Static Footing (Zero Inertia, 1T, 0 Cuts)
`mode quasiStatic -matrixFree` (1 geostatic + 3 steps `dz = -0.004 m`, `bspline2` DP):
- `6×6×4` (1,152 p): Pardiso `0.574 s/st` vs WP-298 `0.075 s/st` (**`7.7×`**), `kry/NR = 22.2`, `du = 2.18e-08`.
- `8×8×5` (2,560 p): Pardiso `1.457 s/st` vs WP-298 `0.178 s/st` (**`8.2×`**), `kry/NR = 28.1`, `du = 1.73e-08`.
- `10×10×6` (4,800 p): Pardiso `2.860 s/st` vs WP-298 `0.327 s/st` (**`8.8×`**), `kry/NR = 28.5`, `du = 4.85e-08`.

### 5.4 Residual-Loop Thread Scaling (`0-ULP` Bit-Identical)
- Real OpenSeesPy (`0a6c51119`, `1 → 4 → 8 → 16 → 24` threads): `RES` scales **`7.34×`** (`16×16×8` DP), **`7.95×`** (`20×20×10` DP), and **`11.84×`** (`12×12×6` `LadrunoHS`) at 24T; `MV` scales **`8.11×`–`8.90×`**.
- Standalone 24-core `esmeralda` (`g++ -O3 -fopenmp -ffp-contract=off`, `20×20×10` = 32,000 p, toy DP): `bspline2` `RES` `3.396s → 0.933s (4T) → 0.483s (8T) → 0.381s (24T, 8.9×)`; `bspline3` `RES` `4.307s → 1.162s (4T) → 0.679s (8T) → 0.467s (24T, 9.2×)`.

---

## 6. Known Limits & Out-of-Scope Findings

1. **Single-phase, uncoupled MPM only:** Coupled FE–MPM (`domainHasFreeDOF`), two-phase u-p, plates, tractions, `rayleigh betaK != 0`, and non-Newmark transient integrators (`HHT`/`GeneralizedAlpha`) are explicitly refused and remain on Mode A / Route S.
2. **Material threading allowlist (WP-253 / WP-260f §9):** `ElasticIsotropicPlaneStrain2D` (2D elastic) and `LadrunoJ2` do not answer `ladrunoThreadSafeForm()`, so their `evalResidual` material calls stay serial while transfer and `tangentMatVec` thread (`mpm debug threads == [NT, 1]`).
3. **Remaining P2G memory-traffic floor:** For `bspline2`/`bspline3` on 32k+ particles, `rawSc`/`rawdSc` and `pSc`/`pdSc` are allocated for all particles even though odd-fold boundary particles (`pOdd[p] == 1`) are < 5% of a 3D volume; storing `pSc`/`pdSc` only for odd-fold particles would cut P2G allocation and page-fault traffic by ~3× in a follow-up.
4. **Slender / very large quasi-static 3D grids:** Nodal block-Jacobi / diagonal preconditioning handles compact 3D quasi-static soil blocks well (`kry/NR ≈ 22–29` up to 5k particles), but Krylov counts grow as $O(N_x)$ on slender bending or `20×20×10+` quasi-static grids without a coarse solver.
5. **Out-of-scope Mode-A finding (for coupled FE–MPM):** HDF5 profiling showed Mode A spends 81%–87% of 3D wall time in `LadrunoMPMPoint::getTangentStiff` ($O(n_s^2)$ `B^T D B` assembly) and WP-260f's threaded Mode A still scatters `81×81` element matrices serially; factoring `B^T D B` in `LadrunoMPMPoint` is a separate follow-up outside WP-298 that would benefit coupled FE–MPM users.
