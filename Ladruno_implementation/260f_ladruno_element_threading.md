# WP-260f — LadrunoBrick, LadrunoMPMPoint and the Model-C fibre path on the threaded element loops

Program: WP-260 solver acceleration (#1156). Branch `wp/260f-element-threading`, draft PR #1232.
Follows the WP-192 / WP-258 / WP-259 method: audit the call graphs first (Element.h items 1–5),
make every shared mutable buffer per thread (ADR-192 §4: `static thread_local`, bit-identical
serially), put every worker-reachable print under `LadrunoOutputGuard`, then answer
`ladrunoThreadSafeUpdate()` / `ladrunoThreadSafeForm()` truthfully, deferring to the held
materials. No constitutive or numerical change anywhere (the SAS-ME step-size controller is
WP-260h's, untouched).

Speed is **not** claimed here (owner decision D8: this host is not quiet). Every claim below is
about results (bit-identical, announced, refused where it must be); timings belong to the
owner window.

## 1. Targets

| # | Target | Gate |
|---|---|---|
| T1 | LadrunoBrick (33002) answers Update/Form truthfully; no class-static or function-static scratch on any worker path | §2 audit; determinism gate (§6) on std / bbar / uri (viscous, stiffness, physical) / ssp / eas; mutation (§6.2) |
| T2 | LadrunoSANISAND answers Form truthfully on IntScheme 129 (SAS-ME) | §3 audit; `d1a`, `brick_sas` |
| T3 | LadrunoMPMPoint (33026) opts in under the mode-F material condition | §4 audit; `d4`, `d4dp`, `d4fail` |
| T4 | LadrunoNDFiberSection3d, LadrunoMCFTStrip, LadrunoUniaxialFiber, LadrunoMCFTSteel answer truthfully so LadrunoForceBeamColumn3d can thread | §5 audit; `d5` |
| T5 | d1a's 0.90x at 8 threads explained (code reading + untimed experiments) | §7 |

## 2. LadrunoBrick (`SRC/element/ladrunoBrick/LadrunoBrick.{h,cpp}`)

### 2.1 Shared mutable state on the worker paths (item 1)

Paths audited: `update()` (linear core: std, bbar, uri, ssp, eas via `formEAStrue`),
`getTangentStiff`, `getInitialStiff`, `getMass`, `getDamp` (Element's Rayleigh pool is per
thread since WP-192), `getResistingForce`, `getResistingForceIncInertia`, `commitState`
(including the uri-viscous `viscousHourglassIncrement` and the EAS alpha commit).

| Buffer | Before | After |
|---|---|---|
| class statics `stiff(24,24)`, `resid(24)`, `mass(24,24)`, `xl[3][8]` | `static` (one per process) | `static thread_local` (h + cpp) |
| file-scope `B(6,3)` | `static` | `static thread_local` |
| function-scope scratch (`shp`, `shpC`, `shpBar`, `Shape`, `dvol`, `gaussPoint`, `Bbar`, `BJ`, `BK`, `BJtran(D)`, `dd`, `stiffJK`, `residJ`, `strain`, `bodyForce`, `zeroF`, `ulj`, `g`, `G0`, `Lfac`, `cmat`, `Bdev`, `jdetGP`, `gpNat`, `dNdX`/`un`/`u1`, `shp0`/`shpRef`/`shpTmp`/`shpBF`) | `static` | `static thread_local` — 114 declarations in all |
| the trial-strain refusal budget (`ladrunoBrickReportTrialStrainFailure`) | `static int` read-check-increment | `std::atomic<int>` exact claim (WP-259 pattern): k < 10 prints, k + 1 == 10 prints the suppression line, saturating |

Left plain `static` on purpose (main thread only): `sendSelf`, `recvSelf`, `displaySelf`,
`setResponse`/`getResponse` buffers.

`xl` is safe as `thread_local` because every reader calls `computeBasis()` (which fills it from
the element's own nodes) earlier in the same method on the same thread. Per-instance (no change
needed): `Ki`, the `LadrunoMassCache`, the `bvCd`/`bvRho` cache, `alpha`/`alphaCommit`,
`hgDissipated`, `uPrevCommit`. Already safe: `shp3d` (thread_local since WP-192),
`SolidTransformationLinear` (stateless), `LadrunoShell::cacheKi`, `LADRUNO_MUTATE_TANGENT`
(a compile-time knob). Materials with `-autoRegularization` call
`ops_TheActiveElement->getCharacteristicLength()` → `computeVolume`, whose `shp` is now
thread_local, and `ops_TheActiveElement` is thread_local (WP-107).

### 2.2 Node writes (item 2), prints (item 4), throws (item 5)

No node writes on any path. Prints: the degenerate-Jacobian print in `buildEAStrue`, six
`formEAStrue` prints, the commit-time base-failure print, and the trial-strain reporter now
take `LadrunoOutputGuard` (no-op outside a region). Nothing throws.

### 2.3 The answer

`ladrunoThreadSafeUpdate()`: true only when the geometry is `SolidTransformation::METHOD_LINEAR`,
there is no Tier-A damage probe (`damageResponse`) and no hourglass shadow (`hgShadow`), no
`Damping` object at any Gauss point, and every Gauss-point material answers Update.
`ladrunoThreadSafeForm()`: the update answer and every material answers Form. Commit defaults to
Form (Element.h).

Refused, with the reason:

* `-geom corot` / `finite` / `hypo`: `SolidTransformationCorot` prints from its update without a
  guard (out of scope here: one-line finding in §9); the finite and hypo paths were not audited.
* `Damping`: not audited (the stdBrick precedent refuses it too).
* the C3a damage probe and its shadow materials (ssp / uri-stiffness with a material that has a
  `damage` channel): the probe calls the material's `getResponse` and the shadow copies set
  `ops_TheActiveElement`, neither audited for concurrency.

## 3. LadrunoSANISAND, IntScheme 129 (SAS-ME)

The brief's premise that LadrunoSANISAND did not answer Form was stale:
`ManzariDafalias::ladrunoThreadSafeForm()` (WP-258) returns the virtual
`ladrunoThreadSafeUpdate()`, so LadrunoSANISAND already answered Form = Update (true for
IntScheme 1, 2 and the 129-allowed set) by inheritance. WP-260f spells the override
(`LadrunoSANISAND::ladrunoThreadSafeForm`, same answer) so a change to the vanilla base cannot
silently widen or narrow it.

Re-audit of the 129 path (`LadrunoSANISANDSasME.cpp`, `LadrunoSANISANDKernel.h`): no mutable
static; the getters return per-instance state (`mCep`, `mCep_Consistent`) or the wrappers'
thread_local buffers (WP-258); the refusal print is guarded. Commit's implex ledger is per
thread since WP-258.

One regression found: WP-272's IntScheme-1 kernel glue (`LadrunoSANISANDKernelGlue.h`,
reached through `LadrunoSANISAND::integrate` → `integrateME` on the plastic stage, an admitted
scheme) printed its clamp / substep-cap warnings from workers without a guard, behind a
check-then-increment budget. WP-260f fixed it independently of WP-279, which landed the same fix
first (ea1135cb2: one `fetch_add` claim, print under `LadrunoOutputGuard`); on the merge WP-279's
version was kept and WP-260f's dropped, so the fork has one guard idiom.

**WP-279's lazy dual (merged into this branch at `ec0b6b700`) against the Form answer.** The
lazy dual adds only per-instance state (`mLadrunoDualPending`, `mLadrunoDualStrategy`, the three
read flags, the ~1.1 kB `mLadrunoDualRec`, the `mLadrunoDualStats` census). The deferred tangent
is computed inside the wrappers' `getTangent` (`ladrunoDualEnsure`), which writes only that
instance's members; `replayME` touches only locals; `ladrunoDualEnsure` / `Accept` /
`BeginUpdate` / `Drop` / `ladrunoCPPMDualCompute` print nothing, keep no static and do not throw;
the strategy's environment variable is read at construction (main thread). The adaptive
strategy keys on this instance's own read flags, whose call sequence is the same at every
thread count. Nothing shared is written, so the Form answer stays true (the gate's d1a and
brick_sas, both TanType-0 SAS-ME, and WP-279's own tests re-run on the merged build: §8.6).

## 4. LadrunoMPMPoint (`SRC/element/ladrunoMPMPoint/LadrunoMPMPoint.{h,cpp}`)

`LadrunoMPMCore.h` (`Engine::matThreaded`) states the material condition mode F uses: every
particle material answers Update **and** Form. Mode A's point uses the same one.

| Item | Finding | Change |
|---|---|---|
| 1 scratch | five size pools (`scratchK/M/KF/MF/C`, shared by every point) and `e3`/`e6` in `computeTrial` | pools are `static thread_local ScratchPool` (frees its matrices at thread exit); `e3`/`e6` thread_local. Everything else written is per instance |
| 2 shared state | reads the host (`mpmParticles`, `mpmTrialAdmissible`, `mpmInStep`, `mpmFailThisAttempt`, `mpmSmallKinematics`): read-only. Two callbacks WRITE host state: `mpmBodyForce` fills the pattern's one `bfBuf`; `mpmTrialRefused` keeps the first refusing particle | both called under `HostWriteLock` (a mutex taken only inside a threaded region). The values depend only on the particle, so results do not change |
| 3 material | | answer requires `mat->ladrunoThreadSafeUpdate() && mat->ladrunoThreadSafeForm()` |
| 4 prints | the not-in-step error (warn budget 3) and the trial-refused print | exact atomic budget; both under `LadrunoOutputGuard` |
| 5 throws | none | — |

**What this reaches.** The profiled d4 is 2D `ElasticIsotropic`, whose PlaneStrain copy
(`ElasticIsotropicPlaneStrain2D`) answers Update but **not** Form (class-wide `D` / `sigma`,
the Element.h example); the point reads `getStress()` inside `update()`, so it refuses, and
d4 as profiled stays serial (the gate asserts the refusal line). 3D `ElasticIsotropic`
(`ElasticIsotropicThreeDimensional`) and 2D `DruckerPrager` answer both and thread. Opening
the 2D elastic case needs a Form audit of `ElasticIsotropicPlaneStrain2D` (vanilla, not owned
here: one-line finding in §9).

Refused: a two-phase epoch (`ndfN != ndm` or `tpOn`: the host's `mpmFluidDrive` scratch and
the u-p Rayleigh tail were not audited) and a point with no host. **Commit is refused**
(`ladrunoThreadSafeCommit() { return false; }`): `commitState()` calls
`mpmParticleCommitted`, whose N-th call runs the batched G2P over every particle and whose
counter is a plain int — serial by construction.

Known gap: with several refusing particles in one threaded update, the host's
"first refusing particle" diagnostic names the first to take the lock, not the lowest index
(the host keeps first-come; the fix — keep the minimum — is in `LadrunoMPMImplicit.cpp`,
not owned here). The step's outcome (refused, cut, retried) is the same.

## 5. The Model-C fibre path

LadrunoForceBeamColumn3d already asks each section for Update and Form (and refuses element
loads, unknown transformations and integrations). Before WP-260f no Ladruno fibre answered, so
`d5` ran serial.

| Class | Finding | Change / answer |
|---|---|---|
| `LadrunoNDFiberSection3d` | `static Vector eps(3)` in `setTrialSectionDeformation` and `sweep`; `static kInit[36]`/`ki` in `getInitialTangent`; the parabolic-band refusal print in `checkGeometry` | thread_local; print guarded. Answers Update/Form when every fibre material does. The stock `NDFiberSection3d` bodies it overrides (state determination, initial tangent, reverts) are never reached by an instance; the flexibility getters use the per-instance `fDefault` and `Matrix::Invert` (per-thread work area inside a region, WP-192) |
| `LadrunoMCFTStrip` | state in members; `LadrunoMCFTKernel.h` is pure; two prints in `setTrialStrain` | prints guarded; answers true |
| `LadrunoUniaxialFiber` | `static Vector v3, v2` in `setTrialStrainIncr`; one print; dowel kernel pure | thread_local, print guarded; answers its uniaxial material's Update / Form |
| `LadrunoMCFTSteel` | five per-instance doubles, pure `steelStress` | answers true |

Stock `NDFiberSection3d.{h,cpp}`: the quirk lint (thread-static / thread-class-static) pulls an
opting class's bases into its scan, so the stock function-scope statics and the class-static
`code` are flagged. They get comment-only waivers (the bodies are overridden; `code` is written
only by constructors with constant values). Vanilla ledger fragment WP-260f.

## 6. Gates

### 6.1 Determinism (`tests/test_wp260f_element_threads.py`)

Smoke versions of the D1 decks with `system BandGeneral` and `MKL_NUM_THREADS=1` in every child
(threaded PARDISO is not reproducible across MKL thread counts, and a small dense `dgesv` takes
MKL's multithreaded path at top level but its sequential path inside a region — quirk
`WP-260f-mkl-dgesv-serial-vs-region`, reproduced on LadrunoForceBeamColumn3d `-monolithic` with
stock FiberSection3d + Hysteretic; the gate isolates the element loops), plus a LadrunoBrick formulation
sweep, a crush that refuses steps (the brick's reporter budget saturates at 10 + 1 lines), an
MPM step that fails and is retried (`mpm debug failAttempt`), and `-geom corot`, which must
refuse and say so. 1 vs 2 / 4 / 8 threads, bit for bit: every node displacement (or particle
x, v, sigma) and load factor / time after every step, every return code, every element's
output, the counted prints; and the WP-192 announce lines.

Results: §8.

### 6.2 Mutation (working tree, built and run, never committed)

The ADR-259 §5.2 model: `LadrunoBrick::stiff` back to a plain class static (h + cpp), build,
run the gate, record, revert, rebuild. Results: §8.

### 6.3 Race stress

`Ladruno_scripts/wp260f_race_stress.py --repeats 10 --threads 8`. Results: §8.

## 7. d1a's 0.90x at 8 threads — hypothesis with evidence (no timed claim)

**Observation** (committed Linux profile, `results/full_111375db7_linux/trees.json`, medians of
3): d1a[L] step 69.85 s at 1 thread, 77.84 s at 8; d1a[S] 19.4 → 21.8 s. The extra time is
entirely inside the SAS-ME material scopes: `sanisand.sasME.substeps` 65.38 → 73.09 s,
`stages` +4.79 s, `stageArithmetic` +0.86 s over 50.97 M calls (≈ +17 ns per call),
`stateDependent` +0.90 s (≈ +17.6 ns), `alphaCheck` +0.46 s over 23.2 M (≈ +20 ns), `drift`
+0.49 s (≈ +21 ns). Call counts match (L substeps within 0.01 %, from threaded PARDISO's
non-reproducible iterates). The linear solve got faster (0.062 → 0.024 s).

**What it is not.** The element loops in that run were SERIAL (LadrunoBrick did not opt in),
so no OpenMP region opens in the element update; the SAS-ME path makes no MKL/LAPACK call (own
`luSolve`). Other decks whose element loops are also serial show no slowdown (d1b update
18.02 → 17.79 s, d5 3.42 → 3.43 s), so it is not a generic frequency or spin effect.

**Hypothesis: the profiler's per-scope CPU clock costs O(threads in the process).** SAS-ME has
≈ 200 M coarse `OPS_PROFILE_SCOPE`s per L run (coarse, so active in `-perStep` mode, not only
deep). Every `ScopedTimer` constructor and destructor calls `PerfClock::cpu_ns()`, which on
Linux is `getrusage(RUSAGE_SELF)`: the kernel sums CPU time over every thread of the process
(`thread_group_cputime` / `accumulate_thread_rusage` walk the thread list under the sighand
lock). At `OMP_NUM_THREADS = MKL_NUM_THREADS = 8` the first parallel region (in d1a, the first
PARDISO solve) starts the OpenMP pool's 7 worker threads, which then live for the rest of the
run (they are the pool's, not PARDISO's: §8.4 sees the same 11 threads with BandGeneral), so every one of the ≈ 400 M `getrusage` calls
walks 8 threads instead of 1. A near-constant addend per scope (17–21 ns, whatever the scope's
own work) is what that predicts, and a proportional slowdown is not what the numbers show.
`1t_deep ≈ 1t_coarse` fits too: both pay the same coarse SAS-ME scopes.

**Consequences.**
* Production d1a (profiler off) at 8 threads is predicted NOT to be slower; the 0.90 is a
  measurement artifact.
* Once d1a's elements thread (this WP), 8 workers would call `getrusage` concurrently and
  contend on the sighand lock: a coarse-profiled d1a measurement would be distorted further.
  The owner window should time d1a with the profiler off, or after a PerfClock fix.
* The fix is outside this WP's files: `PerfClock::cpu_ns()` should read a per-thread clock
  (`clock_gettime(CLOCK_THREAD_CPUTIME_ID)`, O(1)), or hot coarse scopes should be demoted to
  DEEP (a profiler-policy decision; not done here). Windows' `GetProcessTimes` may have the same
  shape.

Untimed check run here: §8.

## 8. Results (Windows, nmb; binary `a3c2d3bf5`, `ladrunoBuild` = HEAD on OpenSees.exe and opensees.pyd)

Raw outputs are committed under `Ladruno_files/testbed/perf/wp260f/` (its README says which file
is the original run and which was regenerated on `3d8cac4ae` because the original kept only a
summary line).

### 8.1 Determinism gate

`py -3.12 -m pytest -v tests/test_wp260f_element_threads.py`: **18 / 18 passed** (test file at
`94a7fa756`, no SRC change after `a3c2d3bf5`). Raw: `perf/wp260f/gate_a3c2d3bf5.txt`
(result lines); full log on `3d8cac4ae`: `perf/wp260f/gate_3d8cac4ae.log`. Decks: d1a, d1b, d3c, d4 (refuses, serial, says
so), d4_3d, d4dp, d4fail, d5, brick_{std, bbar, uri, urik, urip, ssp, eas, sas}, crush (steps
refused; LadrunoBrick's reporter printed exactly 10 + 1 lines at every thread count), corot
(refuses, serial, says so). Every threaded deck announced `element update loop THREADED on n
threads (N elements)` and the listed tangent / residual lines with N of N FE_Elements; none
printed `PARTLY threaded`.

### 8.2 Race stress

`Ladruno_scripts/wp260f_race_stress.py --repeats 10 --threads 8`: d1a, d1b, d3c, d4_3d, d4dp,
d4fail, d5, brick_eas, brick_urik, brick_sas, crush — **0 mismatches in 110 runs** against the
1-thread digest (binary `a3c2d3bf5`). Raw: `perf/wp260f/race_stress_a3c2d3bf5.json` holds the
first 9 decks (its `d4` is the 2D refused deck); the console output of the 3 decks added after
(d4_3d, d4dp, brick_sas, 0 / 30) was not kept. Regenerated on `3d8cac4ae`, all 11 decks:
`perf/wp260f/race_stress_3d8cac4ae.{json,log}`, 0 / 110.

### 8.3 Mutation (working tree, built and run, reverted, never committed)

Mutant: `LadrunoBrick::stiff` back to a plain class static (`LadrunoBrick.h:293`,
`LadrunoBrick.cpp:86`), on top of `3d8cac4ae`, built with `build.bat`. Gate:
**10 of 18 red** — every deck whose LadrunoBrick tangent runs in the threaded tangent loop
(brick_std, bbar, eas, ssp, urik, urip, sas, crush, d1a, d1b). Green, as they must be: the
two explicit LadrunoBrick decks (brick_uri, d3c: lumped / SMS mass, no per-step stiffness
through `stiff`), the refused corot and 2D d4 decks, and the non-brick decks (d4_3d, d4dp,
d4fail, d5). Reverted (`git checkout`), rebuilt: `ladrunoBuild` = `3d8cac4ae` on both
binaries. Raw: `perf/wp260f/mutation_stiff_static_diffstat.txt` (the mutant's diff stat) and
`perf/wp260f/mutation_stiff_static_gate.txt` (pytest result lines: which 10 failed); the failure
tracebacks were not kept.

### 8.5 Final runs on `3d8cac4ae` (after the revert rebuild)

* determinism gate 18 / 18 (`perf/wp260f/gate_3d8cac4ae.log`); race stress 0 / 110
  (`perf/wp260f/race_stress_3d8cac4ae.{json,log}`);
* neighbouring thread gates `test_wp192_threaded_element_loops.py`,
  `test_wp258_soil_threads.py`, `test_wp259_concrete_threads.py`: 51 passed;
* regressions for the touched classes (`test_ladrunoBrick_*`, `test_brick_inertia_skip`,
  `test_wp195_brick_tangent_cache`, `test_ladrunoMCFTStrip*`, `test_ladrunoNDFiberSection3d*`,
  `test_ladrunoUniaxialFiber_dowel`, `test_ladruno_mpm_implicit_{engine,gates}`,
  `test_ladruno_mpm_wp258_soil_threads`, `test_ladruno_sanisand*` incl. the kernel C++ check,
  `test_wp278_*`): 765 passed, 13 skipped, 3 xfailed;
* static gates of fork-checklist §1 and `ci/check_quirk_patterns.py`: clean.

### 8.4 d1a: untimed thread count (Windows, `threadcount.py`, Toolhelp snapshot)

Process OS threads after `import opensees`: 4. After an analysis: 4 at
`OMP_NUM_THREADS = MKL_NUM_THREADS = 1`, **11** at 8, with `system Pardiso` and equally with
`system BandGeneral` (the LadrunoBrick element loops now thread). The 7 extra threads are the
OpenMP pool's workers, started by the first parallel region of either kind, and they stay
alive for the rest of the run. This is the premise of §7's hypothesis (every later `getrusage` walks the larger thread
list on Linux); the per-call cost itself is code reading, not measured here. Raw (regenerated on
`3d8cac4ae`, script `Ladruno_scripts/wp260f_threadcount.py`):
`perf/wp260f/d1a_thread_snapshot_3d8cac4ae.txt`.

### 8.6 After merging origin/ladruno (WP-279 lazy dual), binary `8441d035b`

Merge `ec0b6b700` (one conflict, `LadrunoSANISANDKernelGlue.h`: WP-279's guard kept, §3). Full
5-target build, `ladrunoBuild` = `8441d035b` on both binaries. Determinism gate 18 / 18
(`perf/wp260f/gate_8441d035b.log`); race stress 0 / 110
(`perf/wp260f/race_stress_8441d035b.{json,log}`); WP-279's tests including its thread gate
`test_wp279_sanisand_lazy_dual_threads.py`, plus the SANISAND kernel C++ check, 53 / 53
(`perf/wp260f/wp279_tests_8441d035b.log`); `ci/check_quirk_patterns.py` 0 findings.

## 9. Out of scope, found on the way

* `PerfClock::cpu_ns()` = `getrusage(RUSAGE_SELF)` per scope, O(threads) (§7).
* `SolidTransformationCorot` prints from update without `LadrunoOutputGuard` (why corot refuses).
* `LadrunoMPMPattern::mpmTrialRefused` keeps the first caller, not the lowest index (§4).
* Domain's commit loop has no announce line (the update / tangent / residual loops do).
* `ElasticIsotropicPlaneStrain2D` answers Update but not Form (class-wide `D` / `sigma`), so the
  profiled 2D-elastic d4 cannot thread its MPM points (§4).
* MKL `dgesv` differs between top level and a threaded region (quirk fragment): N-thread vs
  1-thread results of dense-solving elements (LadrunoForceBeamColumn3d `-monolithic`) differ in
  the last bits unless MKL is pinned to one thread.
