---
title: "WP-232 — A general MPM driver for OpenSees: architecture, contracts, apeGmsh integration, and the first slice"
project: Ladruno
status: draft — NO code. Supersedes the unmerged ADR-98 draft. Four adversarial reviews folded (§14.1–§14.4)
priority: high
owner: nmora
wp: "WP-232 (provisional — confirmed when the MPM program issue claims it)"
amends: 86_geomechanics_libraries_and_mpm_scoping_report
tags:
  - adr
  - mpm
  - material-point-method
  - large-deformation
  - apegmsh
  - driver
aliases:
  - WP-232
  - MPM general driver
updated: 2026-11-13
---

# WP-232 — A general MPM driver for OpenSees

> **Lineage.** This document supersedes the ADR-98 MPM scoping draft, which was never merged
> (rescued as commit `a1c0b4a14` on `origin/rescue/adr98-mpm-scoping`); the number 98 has since
> been taken on `ladruno` by the membrane load-distribution ADR. It keeps that draft's library
> survey, licence map and settled ideas, and replaces its architecture contest, which two
> adversarial reviews dismantled (§14.1, §14.2). A third review rewrote this document's apeGmsh
> half and its footing gate (§14.3).
>
> **Number.** WP-232 is the next number above every WP in use on 2026-11-13 (highest: 231, from
> branches, PR titles and ledger fragments). It is provisional until the MPM `program` issue
> claims it in its title, as #1024 did with "(WP-211…)". That is practice, not rule:
> `Ladruno_internal/ISSUES.md` describes program issues but says nothing about reserving numbers.
>
> **Goal, set by the owner.** A **general MPM driver** for OpenSees — any material the driver admits,
> any problem class (runout, flows, impact, penetration, quasi-static large deformation). The
> TIMs shallow footing is one test in the suite, not the purpose.
>
> **Amends ADR-86 D2.** D2 reads "A **and** B": the MPM lane built in-tree, *and* driven from the
> FEM initiation lane through the sequential handoff (`86_…report.md:500-501`). This document keeps
> A and moves B — the FE → MPM handoff — from the v1 driver to phase 9 (§9), because the
> state-transfer primitive it needs has not landed (§1). The owner approved this on 2026-11-13
> (§10, D7), and ADR-86 D2 carries the amendment note.
>
> **Discipline.** The three documents before this one each shipped a claim refuted by something the
> fork already said about itself (an implementation log, an integrator's cached state, a
> regularization report, an ADR's own limits section). This document's first draft shipped five
> more (§14.3): two contradicted apeGmsh's own current ADRs, one inverted ADR-79's own sentence, one
> misread the precedent's header comment, and one cited an apeGmsh ADR number that means something
> else. The rule is therefore stricter: every reused artifact is cited next to its own scope or
> limits, **quoted, not recalled** (§4); fork claims are checked on `origin/ladruno` @ `aa6229bf9`,
> apeGmsh claims on apeGmsh `origin/main` @ `cf2e06593`; every ADR number cited was opened on the
> branch it is cited from. Under ADR-87, an unmeasured claim is a claim, and says so.

---

## 0. Decision summary

| Question | Answer |
|---|---|
| **Architecture** | MPM is a **driver**: an `mpm …` command family that owns the step loop — one row of `LadrunoCommandTable.h`, feeding all three interpreter engines. The precedent is the fork's `LadrunoStaggeredAnalyze`, a command that decomposes `analyzeStep` (§5.1). Two solve modes. |
| **Explicit mode** | **F — a native engine**: engine-owned grid arrays with active-node indexing, lumped mass with a cutoff, MUSL, PIC/FLIP. No OpenSees integrator, SOE or handler, so no per-step rebuild and no integrator-state problem (W1). The engine object is **hosted as a `LoadPattern` subclass**, after ADR-73's `LadrunoPorousOverlay`: `wipe` deletes it, the `parameter … pattern` target reaches it, and no `FE_Element` is ever built for it (W15). It runs G2P itself before calling `Domain::commit`, so it needs **no Domain hook** (§5.2). |
| **Implicit and quasi-static mode** | **A — particle-as-element**, connectivity re-pointed and `Domain::domainChange()` raised **unconditionally every step** — Kratos and Berkeley both rebuild every step. Transient integrators are restricted by class tag to Newmark, HHT and Generalized-α, whose own `domainChanged()` re-reads committed disp, vel and accel — **no new integrator hook**. Quasi-static calls `StaticAnalysis::analyze(1, false)`, because `StaticAnalysis` has no `analyzeStep` (W16, §5.3). |
| **Deferred / rejected** | C (sparse cell kernels) deferred as an optimization, only if M0b's numbers demand it. Rejected: B (dense grid), C′ (handler adapters), D (vendor Berkeley), E (co-simulation only), a zero-node Domain element as the explicit host (W15), and a Domain hook for mode F's commit (§5.5). |
| **Particle and material contract** | Each particle carries its own F, rotation and strain feed; a **new incremental entry** to the hypo kernel (its numerics reused, its entry point not); an **admitted-material table** with loud refusal for the rest — v1 admits `ElasticIsotropic`, `LadrunoJ2` and the post-`31322a47a` `DruckerPrager`. The engine zeroes `ops_TheActiveElement` around particle updates, and v1 offers no regularization at particles (§6). |
| **apeGmsh** | Rewritten against apeGmsh's current architecture (its ADRs 0112, 0116, 0121, 0122, 0131). **Particle results are a new group inside `.ladruno`** — an additive change: `FORMAT_MINOR_VERSION` 1 → 2, `FORMAT_VERSION` stays 1, so today's apeGmsh keeps opening the files — read by apeGmsh's `.ladruno` readers in Python and TypeScript and drawn as a three.js points layer in apeGmshViewer — not a new results file, and not the frozen Qt viewers. The particle set is a field-by-field contract tied to apeGmsh's emit (charter P4: the bridge owns tags). All of it under a new apeGmsh ADR that the maintainer accepts. Bridge primitives only after the fork slice merges **and** a fork release is pinned in apeGmsh's `FORK_PIN` (§7). |
| **Seeding** | **Lattice first**: n particles per grid cell per axis, kept where they fall inside a body — positive volumes, uniform particles per cell, GIMP half-lengths by construction. Gauss-point seeding later, with positive-weight rules only: apeGmsh's tetrahedron rule has a negative weight (§7.4). |
| **Instant Meshes** | Studied at the owner's request: a BSD-3-style field-aligned **surface** remesher with a batch mode and point-cloud input. Useful later for MPM → FE remeshing; not for seeding or the grid. Adopt only if it beats Gmsh's own discrete-surface remeshing on the same surfaces, passes a closure check, and comes through a binding whose licence is verified (§7.5). |
| **First slice** | Explicit, 2D plane strain and 3D, serial; linear + GIMP; MUSL + PIC/FLIP; three admitted materials; one stage path (`DruckerPrager` `materialState`); gravity ramp, grid planes, frictional wall, quiet K0 start, local damping for quasi-static checks, a critical-Δt check; particle output into `.ladruno` — **with the apeGmsh ADR, lattice seeding, the readers and the points layer in the same slice** (§9). |
| **Differentiator, at honest strength** | No surveyed open-source MPM code ships a cyclic-liquefaction sand model in its own library; PM4Sand / SANISAND / PDMY at material points was not found in the published record. NorSand at particles already exists (Berkeley ships it), so `LadrunoNORSAND` serves as a matched-material cross-code oracle, not a differentiator. |

---

## 1. Goal and non-goals

**Goal.** A general MPM capability in the fork: one driver, explicit and implicit, any admitted
material, general loads and boundaries, several bodies, optional two-phase particles, and a
first-class front and back end in apeGmsh. FE and MPM in one model is a later phase (§9).

**Non-goals for v1** (each is a later phase, §9):

- **Regularization for softening soils.** No soil model in the fork consumes a length (W9), and the
  only soil length-scale work in existence (the TIMs SANISAND band scaling, unpushed) fails several
  of its own pre-registered gates. ADR-90's report found that rate regularization gives no band
  width in quasi-statics. Softening soils are open research, not a v1 feature.
- **An explicit FE–MPM seam.** v1 couples MPM only to rigid or prescribed-motion bodies expressed as
  grid conditions, and explicit mode **refuses a Domain with free FE DOFs**. A deformable FE–MPM
  seam comes later, implicit first (§9).
- **Parallel.** Serial in v1; the engine threads its own particle loop only for materials on the
  WP-107 allowlist, which today contains no soil model (W14).
- **FE → MPM handoff.** It needs a material state-transfer primitive (`getHistory` / `setHistory`).
  That primitive exists only as a draft: an uncommitted ADR in the owner's main checkout
  (`88_ladruno_state_transfer_adaptivity_adr.md`, 2026-09-02 — its number is taken on `ladruno` by
  the merged H5DRM higher-order-elements work, #778 / #800), and phases M1b and M6 of ADR-86 §6.3.
  Nothing has landed.
- **Arc-length on a reset grid.** Unprecedented in either reference code; quasi-static uses load
  control and rigid-body displacement control.
- **Fluids.** A dam-break validation needs a fluid law the fork does not obviously have; it is
  listed only if one is admitted.
- **Staged live runs from apeGmsh.** apeGmsh's live path runs flat (unstaged) models only (its ADR
  0121, ruling 2), so a staged K0 → plastic MPM run is deck-only.
- **Database restart of particle state.** Refused while particles exist; it arrives with the restart
  test in phase 1.

  > **Amendment (WP-301, 2026-12-14) to this non-goal.** No longer a non-goal in either mode. Mode A
  > restarts since 232f (interface `tests/mpm_implicit_interface.md` §6); mode F restarts since
  > WP-301 (#1221, PR #1298), with the `mpm contact` rows and tallies in the pack: see §5.2's
  > amendment and `tests/mpm_interface.md` §6.9.

---

## 2. The field — twelve codes, and the licence map

Licences verified from each repository's own licence file, the GitHub licence API, or Crossref.
**Source** = may be read and reused with attribution. **Papers** = ideas from publications and
documentation only; never open the source while writing code.

| Code | Licence | May use | What it teaches this driver |
|---|---|---|---|
| Kratos MPMApplication (CIMNE) | BSD-4 (advertising clause) | source, **fork only** | MPM inside a general FE framework; P2G + reset inside the scheme's predictor, G2P in `FinalizeSolutionStep`; implicit rebuilds the DOF set every step; explicit keeps **no** DOF set; PQMPM (explicit only); mixed u-p; partitioned FE–MPM coupling by penalty / Lagrange |
| geomechanics/mpm (Berkeley) | MIT | source | explicit USF/USL/MUSL, implicit Newmark, semi-implicit two-phase; GIMP, B-spline, LME; B-bar particles; frictional multi-material contact; MPI with load balancing; **ships NorSand** |
| CB-Geo mpm | MIT | source | USF / USL / MUSL as interchangeable scheme classes; dormant since 2024-11 |
| Uintah | MIT | source | structured patches + AMR as the route to scale |
| Taichi MLS-MPM | Apache-2.0 | source | APIC / MLS transfers, sparse grids, particle sorting |
| Karamelo | GPL-2 (no "or later") | papers | TLMPM |
| NairnMPM | none found (all rights reserved) | papers | multimaterial contact, imperfect interfaces, FMPM / XPIC |
| Anura3D | LGPL-3 | papers | double-point two-phase; MPM-MIXED / UL-FEM |
| AMPLE | GPL-3 | papers | implicit quasi-static MPM; the self-weight column |
| GeoTaichi | GPL-3 | papers | MPM–DEM coupling |
| Matter | GPL-3 | papers | finite-strain granular rheologies, μ(I) |
| Sparse framework (arXiv 2605.28525) | not stated | idea | active-node indexing; 1–2 orders of magnitude on sparse problems |

**Tools on the apeGmsh side.** apeGmsh itself is GPL-3. Instant Meshes (Jakob, Tarini, Panozzo,
Sorkine-Hornung) and QuadriFlow (Huang et al.) carry BSD-3-style licence texts in their
`LICENSE.txt` files (the GitHub licence API reports NOASSERTION for both). The Python binding
`pynanoinstantmeshes` has **no licence file**: the GitHub API returns none, and PyPI shows
`license: None` with only the classifier "BSD License". By this section's own standard its licence
is unverified.

**Consequences.** Kratos code may enter the fork with the acknowledgement its BSD-4 requires, but
**never apeGmsh** (the advertising clause is GPL-incompatible). GPL-2-only code (Karamelo, as its
licence reads) is incompatible with GPL-3 and enters neither. BSD-3 and MIT material may enter both.
Papers-only for GPL / LGPL code in the fork is policy: the fork's `COPYRIGHT` file never mentions
the GPL, so barring GPL / LGPL source is an inference from its University of California
non-commercial terms, not a sentence it contains. This is an engineer's reading, not legal advice.

---

## 3. Settled — what every serious code agrees on

Adopted as constraints, not re-litigated.

- **S1** Particles own all history; the grid owns none and is reset every step.
- **S2** Solve over active nodes only — implicit codes rebuild the system every step; explicit codes
  keep no global system at all.
- **S3** Implicit MPM is Newton on grid increments with particles frozen at step-start positions,
  G2P at convergence (Guilkey–Weiss kinematics); quasi-static is the implicit loop minus inertia
  (Kratos `MPMQuasiStaticSolver`, Berkeley's `quasi_static_` flag).
- **S4** Linear hat functions are not production grade (cell crossing); GIMP and/or B-spline is the
  minimum.
- **S5** Near-incompressibility needs a remedy (Kratos mixed u-p; Berkeley B-bar particles).
- **S6** Locate particles neighbour-first, bins as fallback, or by index arithmetic on a structured grid.
- **S7** Body-to-body contact is a multi-velocity field with Coulomb friction.

---

## 4. The fork — assets and walls, each with its own scope

Verified on `origin/ladruno` @ `aa6229bf9` (2026-11-13). Every reused artifact is listed with the
limit that bounds its reuse, in its own words where it has them.

| Asset | Reused for | Its own scope / limit |
|---|---|---|
| `LadrunoHypoKernel.h` — `polar3`, Hughes–Winget increment, `pushStress6`, `pushTangent6` | the objective large-strain update at particles | **Entry point needs adding:** `hypoIncrement(nNodes, dNdX, un, u1, …)` builds F from reference gradients and committed / trial **nodal** displacements (`:43`, `:166-176`); a reset grid has neither. The third review reads the existing algebra as G = (F₁ − Fₙ)·F_mid⁻¹ (`:166-200`), so an entry on (Fₙ, F₁) is a refactor of it; the oracle decides. The `-geom hypo` lane is **3D-only** (`OPS_LadrunoUP.cpp:511-514`) and refuses B-bar (ADR-79). Its gated material evidence is PDMY and Drucker–Prager (ADR-79 §8–9) |
| `LadrunoUPKernel.h` — `addQ/addH/addS/addHtilde/addFseep` over `(N, dN, dv)` | two-phase particles | equal-order stabilized u-p inflates the first undrained settlement **1.71×** in TIMs' C0-up runs (stabilization off: 0.94, but an early checkerboard of 1.35 p₀) |
| `Newmark` / `HHT` / `GeneralizedAlpha` `domainChanged()` | re-seeding the implicit integrator after a per-step rebuild | each re-reads committed disp, vel and accel per DOF group (`Newmark.cpp:398-414`, `HHT.cpp:329-345`, `GeneralizedAlpha.cpp:337-353`) — but only when the domain stamp moved (`DirectIntegrationAnalysis.cpp:207-217`). `LadrunoHHT` (33013) and `LadrunoGeneralizedAlpha` (33014) are subclasses with their own tags and inherit it (no override in their files). **Ill-defined** for CentralDifferenceLadruno (a re-seed forces a starter step, `firstStep = true` at `:362`, `:523`), the SMS integrators, LadrunoDynamicRelaxation and the multi-step methods (TRBDF2, Houbolt, …) |
| `LadrunoStaggeredAnalyze` (`SRC/domain/pattern/ladrunoPorousOverlay/LadrunoStaggeredDriver.{h,cpp}`) | the driver pattern: a command that composes the user's analysis | its header's own scope: it "**decomposes** `analyzeStep`" and "omits analyzeStep's `_RELIABILITY` sensitivity pass and the numSubLevels dt subdivision" (`.h:44-48`). It is **transient-only** — an active static analysis is a hard error (`OpenSeesCommands.cpp:4083-4092`). Its Newmark / HHT / Generalized-α whitelist exists because it repeats the same step through `revertToLastStep` + `newStep` (`.cpp:152-172`), detected by `getClassTag()`; it says nothing about re-seeding. One row of `LadrunoCommandTable.h` (`:101`) |
| `LadrunoPorousOverlay` (ADR-73) | the host for the explicit engine | a `LoadPattern` subclass. `Domain::applyLoad` calls every pattern's `applyLoad` (`Domain.cpp:2148`); `wipe` deletes every pattern (`Domain::clearAll`, `:1114`); the `parameter … loadPattern <tag>` target reaches a pattern's `setParameter` in Python (`OpenSeesParameterCommands.cpp:156-176`) and in classic Tcl through its generic branch (`TclParameterCommands.cpp:235`, `:248`) — classic Tcl's `pattern` keyword means only `pattern <tag> lambda` (`:134-135`), so the spelling is `loadPattern`. `Domain::commit` drives the overlay by its class tag (`:2386-2389`), a dispatch the MPM host does not need. `revertToLastCommit` and `revertToStart` reach a pattern only as a re-`applyLoad` (`:2458`, `:2503`) |
| WP-99 commit-refusal counter | detecting a particle material's refusal at commit | a process-global atomic (`LadrunoMaterialStatus.h:162-165`), read and cleared only inside `Domain::commit`, after the element loop and before recorders (`Domain.cpp:2343-2345`); nothing resets it at the start of a commit. A refusal is seen after sibling points have committed, so it cannot be undone: `Domain::commit` calls the state "INCONSISTENT" and aborts the analysis (W17). Only `LadrunoConcrete3D`, `LadrunoHS` and `LadrunoSANISAND` declare one |
| `Domain::commit` order | where G2P must sit | nodes → elements → refusal check → contact → overlay → committed time → recorders (`Domain.cpp:2294-2423`); element `commitState()` return codes are dropped |
| The `nDMaterial` library | particle constitutive updates | admitted by table, not wholesale (§6); stage switches reach materials only through Domain elements (W12) |
| `LadrunoRecorder` and the `.ladruno` format | particle output (Contract 2) | the fork owns the format versions: `FORMAT_VERSION = 1` (`LadrunoRecorder.cpp:989`) and `FORMAT_MINOR_VERSION = 1` for additive changes (`:990-994`); `INFO/PROVENANCE` (`:1033`). apeGmsh treats a major bump as breaking and opens only `FORMAT_VERSION` 1 (its `schema/_versions.py:73-90`). A new model stage opens when the topology fingerprint of tags **and object addresses** changes, on a user `domainChange` command, or on a static↔transient flip (`:664-694`) — not on a C++ `Domain::domainChange()` that leaves the fingerprint alone. Mode-A re-pointing keeps the same objects, so element output would keep stale connectivity; per-step node churn would write one model stage per step. Particle output is therefore its own group |
| `LadrunoHS` (WP-210, from 2026-10-24) | a later particle material | young: fix rounds ran to 2026-11-09 (#1069) |
| `LadrunoNORSAND` (WP-144, draft PR #896) | the matched-material cross-code track with Berkeley | not merged; Berkeley's NorSand formulation must be aligned on an element test first |
| TIMs C0-up (`tims-workbench`, 2026-11-08) | Terzaghi and Mandel closed forms for two-phase checks | LadrunoUP Q4 passes Mandel (peak 1.0754 vs 1.0757) |

| # | Wall | Consequence for this driver | Evidence |
|---|---|---|---|
| W1 | Transient integrators cache U, U̇, Ü and re-read the Nodes only in `domainChanged()` | node writes between steps are discarded — so explicit mode does not use an OpenSees integrator, and implicit mode rebuilds every step | `Newmark.cpp:206-208`, `:398-414`; `CentralDifferenceLadruno.cpp:360`, `:518` |
| W2 | One `ConstraintHandler` per model; the contact handler is Plain-only | handler-emitted MPM adapters (C′) inherit the Plain-only restriction | `LadrunoContactHandler.h:22-29` |
| W3 | A `DOF_Group` for every Domain node | empty-support grid nodes are singular unless excluded or ghost-regularized | `PlainHandler.cpp:123-132` |
| W4 | Stock recorders cache `Node*` / `Element*`; `Domain` never calls `Recorder::domainChanged()`. `LadrunoRecorder` opens a new stage only on a topology-fingerprint change, a user `domainChange` command or a static↔transient flip | stock recorders must not watch grid entities; no recorder follows an element whose nodes change in place; the engine raises `Domain::domainChange()` from C++, never through the user command, or `recorder ladruno` opens a stage per step | `Domain.cpp` calls `record / restart / flush` only; `LadrunoRecorder.cpp:664-694` |
| W5 | `removeElement` / `removeNode` clean nothing (loads, SP/MP, recorder pointers) | gravity is a particle body force through P2G by design; never reuse a retired tag | `Domain.cpp:1198-1241`; `OpenSeesMiscCommands.cpp:269-275` |
| W6 | `PartitionedDomain::repartition()` is a stub, and its subdomain `domainChange()` loop is dead code | no parallel MPM without new infrastructure; an upstream bug | `PartitionedDomain.cpp:1147-1156` |
| W7 | PFEM `BackgroundMesh` | precedent that the Domain tolerates churn — not reusable code, and not proof that recorders or constraints survive it | ADR-86 §5.1 |
| W8 | The hypo kernel's entry is reference-configuration and 3D-only | a new incremental entry and a plane-strain embedding are new code, each with an oracle | see the asset row above |
| W9 | Materials get an element length only by reading the thread-local global `ops_TheActiveElement`, which the `Element` constructor, `Domain::addElement` and the element-update loops all write | once any element has existed the global is non-null, and after `wipe` it can dangle; consumers are concrete, J2-damage and steel (`LadrunoJ2.cpp:353-354` dereferences it when non-null); **no soil model** reads it. A host that is not an element must set it to 0 on every worker thread around particle updates | `Element.cpp:61`, `:131`; `Domain.cpp:493`, `:2534`, `:2776-2819`; quirk `LEGACY-ops-theactiveelement-is-a-mutable-global` |
| W10 | `DirectIntegrationAnalysis::analyze` sub-steps internally when `numSubLevels != 0` | wrapping `analyze()` gives several commits with no grid reset between them; the driver calls `analyzeStep(dt)` itself | `DirectIntegrationAnalysis.cpp:176-177`, `:280`, `:293` |
| W11 | Recorders run inside `Domain::commit`, last; element `commitState()` return codes are dropped | G2P must precede recorders, and a G2P inside `commitState()` cannot fail the step | `Domain.cpp:2294-2423` |
| W12 | `updateMaterialStage` and `parameter … material` reach materials only via `Domain::getElements()`; `MaterialStageParameter` stops at the first element that answers | mode-A particles are elements and are reached; mode-F particles only through the host's `parameter … pattern` target; `updateMaterialStage` stays blind to mode F — and none of the v1 materials answers it (`DruckerPrager.cpp:1063-1064` returns −1; its switch is `materialState`, `:1045`) | `MaterialStageParameter.cpp:60-81`; `MatParameter.cpp` (element walk) |
| W13 | LadrunoRecorder's `GLOBAL_GP_COORDS` is a mesh-bound layout | a particle dataset is a new output, on both sides | `LadrunoRecorder.cpp` (review §14.2 F13) |
| W14 | The WP-107 thread allowlist contains no soil model. **Lifted by WP-258 (#1153, 2026-11-25)**: `DruckerPrager` (3D, PlaneStrain), `ManzariDafalias` / `LadrunoSANISAND` (IntScheme 1, 2, 129; with or without `-implex`) and `LadrunoHS` / HSSmall answer `ladrunoThreadSafeUpdate` and `ladrunoThreadSafeForm`, so mode F threads their particle material calls. Still serial: ManzariDafalias IntScheme 45 and 0/3–9, the RO family, NorSand, PDMY, PM4Sand | before WP-258, `ManzariDafalias` refused unconditionally (`:1235`) and `LadrunoSANISAND` delegated (`:2758`); the refusal's cause was `opserr` from a worker under openseespy (`258_thread_safe_soil_materials.md` §2.4) | allowlist on `origin/ladruno` |
| W15 | `FE_Element` exits the process on an element with no DOFs, and `PlainHandler` builds an `FE_Element` for every Domain element, active or not | no zero-node element may sit in a Domain: the first analysis set up there kills the process. The explicit host is a `LoadPattern`, never an element | `FE_Element.cpp:126-129`; `PlainHandler.cpp:291-327` (other handlers unverified) |
| W16 | `StaticAnalysis` exposes only `analyze(numSteps, flush)` — no `analyzeStep`, `getModel` or `checkDomainChange` — and has no sub-levels | quasi-static mode calls `analyze(1, false)` and flushes recorders itself | `StaticAnalysis.h:66`; `StaticAnalysis.cpp:128-236` |
| W17 | A material's commit refusal cannot be undone: `Domain::commit` sees it after sibling points committed and aborts the analysis ("INCONSISTENT … aborted") | a refusal at particles aborts the run in both modes — no retry; no v1 material declares one (only `LadrunoConcrete3D`, `LadrunoHS`, `LadrunoSANISAND` do) | `Domain.cpp:2343-2355`; `LadrunoMaterialStatus.h:162-165` |

> **Amendment (232f, 2026-11-14) to W4:** mode A also adds and retires grid nodes every step, which
> changes `LadrunoRecorder`'s topology fingerprint: `recorder ladruno` would open a stage per step.
> Mode-A output is `mpm output` only, and no recorder may watch grid nodes or particle elements
> (their tags start above the user's and churn).

---

## 5. Architecture — the MPM driver

### 5.1 A command family, not an analysis type

`mpm grid …`, `mpm body …`, `mpm particles -file …`, `mpm analyze …` — one `LADRUNO_COMMAND` row in
`SRC/interpreter/LadrunoCommandTable.h`, which registers it in the three engines (classic Tcl, DL
Tcl, Python); `ci/check_ladruno_commands.py` fails a command registered anywhere else. Two of the
three run in shipped binaries — classic Tcl (`OpenSees.exe`) and Python (`opensees.pyd`); the DL Tcl
engine is compiled but never instantiated (`TclInterpreter.cpp` is commented out,
`SRC/tcl/CMakeLists.txt:94`). Classic Tcl holds its analysis in different engine state from the
`cmds` singleton (the table's header comment), so mode A's `mpm analyze` needs two bridges to the
user's analysis, as `LadrunoStaggeredAnalyze` has (phase 1); mode F has no analysis and needs none.
v1 refuses `mpm` in OpenSeesSP and OpenSeesMP.

- **Mode A, transient:** composes the user's `Transient` analysis through `DirectIntegrationAnalysis`'s
  public `analyzeStep`, `checkDomainChange` and `getModel` (`DirectIntegrationAnalysis.h:71`, `:87`,
  `:92`). `VariableTransient` derives from `DirectIntegrationAnalysis`; it is detected by
  `dynamic_cast` and refused.
- **Mode A, quasi-static:** `StaticAnalysis::analyze(1, false)`, then the driver flushes recorders
  itself (W16). Static integrators hold no nodal vectors, so W1 does not arise.
- **Mode F:** creates no Analysis object and drives its own loop (§5.2).

Outside `mpm analyze` the host pattern's `applyLoad` is inert, so a later FE `analyze` in the same
Domain is unaffected by it.

### 5.2 Explicit mode — the native engine (F)

Engine-owned grid arrays with active-node indexing; lumped mass with a mass cutoff; MUSL stress
update; PIC/FLIP blend.

**The host.** The engine object is a `LoadPattern` subclass (provisional name `LadrunoMPMPattern`;
a class tag from the pattern band, ledgered), after ADR-73's `LadrunoPorousOverlay`. Without any
Domain edit, that gives:

- `wipe` deletes it with the other patterns (`Domain.cpp:1114`), and `remove loadPattern` removes it;
- the `parameter … loadPattern <tag>` target reaches its `setParameter` in both shipped engines,
  and it forwards to its particles' materials (W12);
- its own `TimeSeries` drives gravity ramps and prescribed grid motion.

What it does not give: `reset` / `revertToStart` reach a pattern only as a re-`applyLoad` (`:2503`),
so particles return to their initial state only through `mpm reset` — tested, and documented as
such. Two alternatives were rejected: a zero-node Domain element, proposed by the third review
(W15: it kills the process at the first analysis set up in that Domain), and a hook in
`Domain::commit` beside the contact engine, from this document's first draft (unnecessary — the
engine orders G2P before `Domain::commit` itself — and an unadmitted vanilla edit).

**Each step, in order.** Everything a particle carries is trial until step 7.

1. **Stability.** Δt must not exceed the engine's critical-Δt estimate — cell size over the largest
   particle wave speed (from each admitted material's current tangent) plus particle speed — times a
   safety factor; otherwise the step is refused. `mpm criticalTimeStep` reports the estimate.
2. **Loads and time.** `Domain::applyLoad(t + Δt)` sets the domain time and `ops_Dt`
   (`Domain.cpp:2170`) and calls the host's `applyLoad`, which reads its own time-series factor.
   Domain load patterns and `fix` / `sp` never reach the engine's grid (they act on Domain nodes and
   elements only); grid conditions are the engine's own (`mpm fix …`, planes, the frictional wall).
3. **Grid reset and P2G:** mass, momentum, external and internal force over active nodes only; nodes
   below the mass cutoff are dropped from the update.
4. **Grid momentum update** and grid conditions.
5. **Particle update (MUSL):** particle velocity from the updated grid (PIC/FLIP); a second
   projection of particle momentum; grid velocities; ΔF and rotation through the new kernel entry
   (§6), with shape functions evaluated at the step-start positions; `ops_TheActiveElement = 0` on
   every worker thread (W9); the constitutive update. The particle loop threads only for allowlisted
   materials (W14) and must give the same result at any thread count.
6. **Commit particle materials.** A declared refusal cannot be undone once sibling points have
   committed (W17): if `ladrunoPendingCommitRefusals() > 0`, the engine aborts the run, as
   `Domain::commit` does — before any particle moves. No v1 material declares one.
7. **G2P kinematics:** position, velocity, F and volume take their trial values. A failed step
   leaves them untouched.
8. **`Domain::commit()`:** commits FE nodes and elements (none free in v1), sets the committed time
   and commit tag, and runs recorders — after step 7, so positions and stresses come from the same
   step (W11).
9. **Profiler rows:** the `OPS_PROFILE_SCOPE("step")` bracket and the `OPS_PROFILE_STEP` row are
   replicated (they live in `analyzeStep`, `DirectIntegrationAnalysis.cpp:194`, `:273`), so the
   profiler viewers see MPM steps.

At the end of `mpm analyze`: `Domain::flushRecorders()` (it lives in `analyze()`, not in `commit`).

**v1 refuses:** a Domain with free FE DOFs, a non-admitted material, database save or restore
while particles exist, and `mpm` in OpenSeesSP / OpenSeesMP.

> **Amendment (WP-301, 2026-12-14) — mode F saves and restores.** The database refusal is lifted in
> mode F (#1221, PR #1298; design `301_mpm_modef_restart_design.md`, rulings in the WP-301 brief).
> Mode F's particle materials live in the host (`mats`), not in Domain elements, so the host's
> `sendSelf` sends them itself after its payload: `hdr(7)` = N, an `ID(2N)` of (classTag, dbTag)
> under the payload's dbTag, then each material on its own kept dbTag (D1). The pack is version 6
> in both modes: + the contact rows, the 15 tallies of `mpm debug contact` and the anti-locking
> flags and counts (D2, Round-1 Q3). A pack below 6 restores with no rows and zero tallies; a pack
> below 6 naming mode F is refused as corrupt, and a request for an older version from a mode-F
> host or one with a row writes 6 with a WARNING (D3). The particle writer is not restored in
> either mode: re-issue `mpm output` (D4). Mode F saves before its first step too; mode A still
> refuses that, its materials being in the elements made at the first step (D5). SANISAND's
> class-wide stage flag is re-asserted after the materials are received, because
> `ManzariDafalias::recvSelf` overwrites it. Not packed: the last step's contact dumps and route
> S's grid pressure (outputs of one step), and Parameters (`parameter … loadPattern <tag> …` is
> re-issued after a restore, as for any OpenSees object). OpenSeesSP / MP stay refused.

> **Amendment (WP-303, 2026-12-15) — the matrix-free solver restarts.** WP-298's matrix-free
> mode-A driver never creates particle elements, so its materials live in the host and a save was
> refused; once allowed, a restore would have resumed on the assembled solver (#1299). The pack is
> version 7 in both modes: + `useMatrixFree`, every `MFConfig` field and the matrix-free counters,
> and a matrix-free host sends its materials after the payload as mode F does (D1). A pack below 7
> restores on the assembled solver with a WARNING (the owner's ruling on #1299: never silently).

### 5.3 Implicit and quasi-static mode — particle-as-element (A)

Each particle is an element (`LadrunoMPMPoint`, provisional name) with one integration point, one
`NDMaterial` copy, and as nodes the support of the cell it occupies. Every step:

1. **Re-point connectivity** without remove / re-add: the element refetches its `Node*` itself, and
   on `domainChanged()` the handler rebuilds every `FE_Element` from `getExternalNodes()`.
2. **Raise `Domain::domainChange()` unconditionally.** `analyzeStep` runs `domainChanged()` only
   when the stamp moved (`DirectIntegrationAnalysis.cpp:207-217`), so on a step in which no particle
   changes cell the projected grid state would otherwise be ignored — W1 itself.
3. Let the analysis rebuild, which re-seeds the integrator through its own `domainChanged()`.

**Integrators.** Newmark, HHT and Generalized-α, detected by `getClassTag()` as the staggered driver
does. The justification is their own: each `domainChanged()` re-reads committed disp, vel and accel
(§4). The precedent's reason — a clean retry through `revertToLastStep` + `newStep` — also holds.
`LadrunoHHT` and `LadrunoGeneralizedAlpha` inherit the same re-seed but stay refused until a test
admits them; everything else is refused loudly.

**Element obligations.**
- G2P sits in `commitState()` (the Kratos `FinalizeSolutionStep` pattern), which runs before
  recorders and only on an accepted step. Because `Domain::commit` drops its return code (W11), it
  must not fail. A step that fails before commit (Newton divergence) is cut and retried by the
  driver with no G2P to undo; a material refusal at commit aborts the analysis (W17).
- Raise `Domain::domainChange()` from C++, never through the user `domainChange` command, which
  would open a `recorder ladruno` stage every step (W4).
- The element does not opt into the WP-192 threaded commit path (`ladrunoThreadSafeForm`).
- Particle output is the particle group (§7.3), never the element / GP layout (W4, W13).

**Quasi-static.** `StaticAnalysis::analyze(1, false)` (W16) under load control or displacement
control on a rigid body or FE node, never on a grid node; arc-length is out of scope. Empty-support
nodes are excluded or ghost-regularized — the choice is measured at M0b.

> **Amendment (232f, 2026-11-14) — G2P batched at the last particle commit.** G2P still runs inside
> `commitState()`, but once per step: each particle element commits its material and counts in;
> the N-th particle commit of that `Domain::commit` runs G2P for every particle, unless
> `ladrunoPendingCommitRefusals() > 0` (a read that does not clear). A refusal then leaves every
> particle unmoved, as in mode F, and `Domain::commit` aborts (W17). A per-element G2P would move
> the siblings committed before the refusing one. (`tests/mpm_implicit_interface.md` D1.9.)
>
> **Amendment (232f, 2026-11-14) — grid conditions are host-owned SPs.** Mode-A grid conditions
> (`mpm fix`, `mpm gridvel`) are `SP_Constraint`s owned by the host pattern and rebuilt every step;
> a prescribed velocity sets the value Δu = v·Δt through `applyConstraint(t − t₀)`. A
> non-homogeneous one needs a non-Plain handler: `PlainHandler` assumes homogeneous
> (`PlainHandler.cpp:92`), so `mpm analyze` refuses it there.
>
> **Amendment (232f, 2026-11-14) — quasi-static admits `LoadControl` only in phase 1.** There is no
> FE–MPM seam (free FE DOFs stay refused), so no displacement-control node is admissible; every
> `DisplacementControl` and every arc-length variant is refused. A failed quasi-static step is cut
> through `LoadControl::setDeltaLambda`; the driver also sets Δλ = Δt on every step.

> **Amendment (232f, 2026-11-14) — empty support: `renormalize`, cutoff 5e-2 (amends interface
> D2.3).** Mode A drops every support node with m_a <= 5e-2 max m_p (mode F keeps 1e-10) and
> renormalises the kept shape functions to a partition of unity (S' = S / sum S, grad S' =
> (grad S - S' sum grad S) / sum S), so a dropped node is absent, not held at zero increment.
> `exclude` and `ghost <gamma>` stay switchable for M0b. The study (r1, PR #1083): at the old
> default 1e-6 every treatment diverges in quasi-static Newton (nodes held by one particle's GIMP
> tail carry about 1e-8 of the strongest node's stiffness); `exclude` anchors free surfaces (the
> cantilever tip -0.22 m at 5e-2 against -2.372); `ghost` changes nothing below the cutoff;
> `renormalize` 5e-2 converges on the cantilever (-2.3748) and the footing (110 / 110 steps).

### 5.4 The step order, summarized

1. Mode A transient: the driver calls `analyzeStep(dt)` directly (no sub-levels, W10) and owns any
   step-size cutting. Mode A quasi-static: `StaticAnalysis::analyze(1, false)` (it has no
   sub-levels). Mode F: its own loop (§5.2).
2. P2G and the grid reset happen before the step; mode A raises `Domain::domainChange()`
   unconditionally (§5.3).
3. G2P happens before recorders: in each particle element's `commitState()` (mode A), or before the
   engine calls `Domain::commit()` (mode F). No Domain hook in either mode.
4. G2P runs once per accepted step. Mode A retries only steps that failed before commit, so there
   is nothing to undo; a refusal at commit aborts the run in both modes (W17).

> **Amendment (232f, 2026-11-14):** in mode A, item 3's G2P is batched at the last particle
> element's `commitState()` (§5.3), so item 4's abort leaves the particles unmoved in both modes.

### 5.5 What was not chosen

| Candidate | Status | Reason |
|---|---|---|
| C — sparse cell kernels, materialized on demand | **deferred** (M0b, 232g: still deferred) | its advantage is explicit throughput, which F now owns; M0b found the per-step rebuild of A is ≤ 19 % of a step and about one Newton iteration, flat in N (amendment below) |
| B — dense fixed grid | rejected | full-box factorization; 1–2 orders of magnitude of waste on sparse problems |
| C′ — handler-emitted adapters | rejected on cost | a full `domainChanged()` per re-emit and the Plain-only restriction (W2) |
| D — vendor Berkeley's engine | rejected as the implementation | stateless-material contract, its own solve loop, no MSVC path, permanent drift; kept as a cross-code oracle |
| E — co-simulation only | excluded | ADR-86 D2 chose an in-tree lane |
| A zero-node Domain element as the explicit host (§14.3 M6) | rejected | W15: the first analysis set up in that Domain exits the process |
| A `Domain::commit` hook for mode F (first draft) | rejected | unnecessary — the engine orders G2P before `Domain::commit` — and an unadmitted vanilla edit |

> **Amendment (232g, 2026-11-16) — M0b result: C stays deferred.**
>
> **How it was measured.**
> - WP-232g (PR #1089) measured against the decision table pre-registered in
>   `.claude/skills/ladruno-mpm/references/wp-briefs.md` ("232g", commit `26099cf43`); no
>   threshold was moved.
> - One build, `9db5803f6`. Numbers and method: [[232g_mpm_m0b_measurements]].
> - The orchestrator applied the table; a Fable critic at max confirmed every row, from the raw
>   profiler data. It asked for document corrections, which are made.
>
> **M1 — whether C is ever needed.**
> - **Setup.** On the default (PARDISO, `renormalize` 5e-2), 3D, 10³–10⁵ particle-elements, QS
>   and transient, elastic and DP.
> - **Share of a step.** One mode-A rebuild (host preparation, `domainChanged()`, and the
>   symbolic analysis it triggers) is **f ≤ 0.19** of a step at every N, falling with N.
> - **Against one Newton iteration.** One rebuild costs **R = 1.13 / 1.26 / 1.20** Newton
>   iterations at 10³ / 10⁴ / 10⁵ (worst: QS elastic). It is flat in N: the worst log-log slope
>   per rebuild cycle is 0.030.
> - **What it is made of.** Symbolic analysis is 8 % of a rebuild at 10⁵. Building and numbering
>   the DOF graph is 65–75 %. The full rebuild runs whether or not the connectivity changed.
> - **The rows.**
>   - C-closed fails only on R ≤ 1, and at 10⁴ in all four cases, with no cut or failed step.
>   - C-cheaper-first and C-needed fail on their f thresholds (> 0.25, > 0.5).
>   - So the outcome is **C-deferred**, the table's "anything else" row: C stays deferred.
> - **Robustness.** The row holds however the failed 10⁵ QS DP runs and the cut steps are
>   treated.
> - **Conditions it rests on.**
>   - Every timed step took k ≥ 4 Newton iterations; a workload converging in 3 would put f above
>     0.25.
>   - It is measured with today's formTangent (#1096). Halving it would put f near 0.27 at 10⁴
>     (arithmetic, not a measurement).
>   - Either would move the row to C-cheaper-first, never to C-needed: the rebuild's cost is graph
>     and numbering work that a targeted rebuild removes without C.
> - **Revisit at phase 11, and after #1096 lands.**
>
> **M1-t — the empty-node default.** The `renormalize` default stands: `ghost` is never ≥ 25 %
> cheaper per step.
>
> **M2 — mode F baselines.**
> - Mode F's elastic step is 91 % non-material at 10⁵ on one thread, and threads change nothing →
>   #1097.
> - The SANISAND/DP cost ratio recorded for phase 5 is 341 (222–477) at a strain increment of
>   2.6e-4, and 647 (462–920) at 9.4e-4. SANISAND's cost per call grows with the increment.
>
> **M3 — memory.**
> - At the pre-registered instant (after the first step), mode A is 17.8 / 20.3 kB per
>   particle-element (elastic / DP), in the "between 8 and 32 kB" row → recorded, revisit at
>   phase 11.
> - **For the owner:** that instant is the model's minimum. As supports grow to 27 nodes, the
>   `FE_Element`s allocate their own 81 × 81 tangents, and the same runs reach 37.6–39.4 kB at
>   late steps. Read there, the outcome would be "> 32 kB", with the removable item at about
>   46 %, short of the 50 % escape.
> - Removing that item needs no C (#1098). **Owner's decision (2026-11-16): the letter stands;**
>   the late-step reading does not count.
>
> **M4 — the 232f data owed.**
> - `renormalize` never converges through the cantilever ramp at cutoff 1e-6 or 1e-10, at any
>   resolution. The 5e-2 default therefore stands, by default rather than by agreement: the tips
>   differ by up to 8.7 % at the early common steps.
> - formTangent is 67–82 % of a Newton iteration at 10⁵ → #1096 (232f review item 15).
>
> **Also found.** A mode-A access violation on a step-cut retry at 10⁵ (#1095).

---

## 6. The particle kinematics and material contract

**Particle state:** x, V, m, v, a (implicit), F, R, the accumulated strain feed, σ, GIMP
half-lengths, one owned `NDMaterial` copy, a stable particle id, body id, material tag, flags.

**Kinematics.** A new incremental entry to the hypo kernel takes the particle-carried Fₙ and the
step's ΔF, and returns the strain increment and rotation in the kernel's unrotated frame. It reuses
`polar3`, the Hughes–Winget midpoint and `pushStress6`; it gets its own numpy oracle before any C++.
The plane-strain embedding is new work (the shipped lane is 3D-only).

**Admitted materials.** An explicit table; everything not in it is refused loudly. Cells marked
"232c" are filled and tested in that WP.

| Material | Type strings | Hypo use | Stage path | Process statics | WP-107 threads | Length consumer | v1 |
|---|---|---|---|---|---|---|---|
| `ElasticIsotropic` | ThreeDimensional, PlaneStrain | yes | none | 232c | allowlisted (3D, PlaneStrain2D) | no | **admitted** |
| `LadrunoJ2` | 232c | yes | none | 232c | not allowlisted → serial | only under `-autoRegularization` (`LadrunoJ2.cpp:352-356`), which the driver refuses at particles; with the global at 0 it falls back to its reference length | **admitted** |
| `DruckerPrager` (UW, post-`31322a47a`) | ThreeDimensional, PlaneStrain (`DruckerPrager3D`, `DruckerPragerPlaneStrain`) | gated in the `-geom hypo` lane (ADR-79 §8–9) | `materialState` (`DruckerPrager.cpp:1045`, response 5); `updateMaterialStage` returns −1 (`:1063-1064`) | 232c | allowlisted (WP-258) | no | **admitted** |
| `J2Plasticity` | — | — | none | yes (`J2Plasticity.h:137-139`) | not allowlisted | no | not in v1 (`LadrunoJ2` covers J2) |
| concrete and steel length consumers | — | — | — | — | — | yes, through the global | not in v1 |
| `LadrunoSANISAND` (IntScheme 1/2/129, `-implex`) | ThreeDimensional, PlaneStrain | gated in 232k (S1) | `mpm stage` walk, ids 1 and 5, `Elastic2Plastic` reset at every particle | class-wide `mElastFlag` (`ManzariDafalias.h:557`), guarded at `mpm analyze`, re-asserted on restart | allowlisted for IntScheme 1/2/129 and `-implex` (WP-258) | no | **admitted (232k)**; mode F only on B-spline bases (K0) |
| `LadrunoHS` / `HSSmall` | ThreeDimensional, PlaneStrain | gated in 232k (S1) | `mpm stage` walk, ids 1 and 13 | per-tag stage registry (`LadrunoHS.cpp:54-73`), shared by FE and MPM instances of a tag | allowlisted (WP-258) | no | **admitted (232k)**; `-sig0`/`-sig03` refused |
| NorSand, PDMY, PM4Sand | — | — | — | — | not allowlisted | no | later phase; NorSand after #896 |

**Parameters and stages.** Mode A: particles are elements, so the stock element walks
(`updateMaterialStage`, `parameter … material`) reach them (W12). Mode F:
`parameter <t> loadPattern <mpmTag> …` reaches the host, which forwards to its particles' materials;
`updateMaterialStage` does not reach mode F, and the manual says so. v1's one stage path is
`DruckerPrager` `materialState` through `parameter` + `updateParameter`. `MaterialStageParameter`
stops at the first element that answers, which relies on process-static stage flags; the table's
"process statics" column records which materials that bites.

**Length.** v1 offers no regularization at particles. The engine zeroes `ops_TheActiveElement`
(W9), and the only admitted consumer (`LadrunoJ2`) then uses its reference length. `NDMaterial` has
no length API; a length channel is later work, and before any length is declared for MPM, the band
width is measured as a function of basis and particles per cell — cell size is not assumed to be the
right length.

> **Amendment (232f, 2026-11-14) — Rayleigh at particle elements.** `alphaM` and `betaK` (current
> tangent) are admitted. `betaK0` and `betaKc` are refused at `mpm analyze`: the initial and the
> committed stiffness belong to an earlier support, which re-pointing replaces every step.

> **Amendment (232l, 2026-11-19) — the table's two-phase column.**
> - **Skeleton materials:** every admitted material in the table may be the skeleton of a
>   two-phase body (`mpm twoPhase <body> …`, LadrunoUP's flags). The gates use ElasticIsotropic
>   and DruckerPrager. SANISAND and HS are admitted but unrun as two-phase skeletons (R row 5;
>   #1125).
> - **Refused:** porous materials (PDMY, PIMY, FluidSolidPorous) are refused at particles.
> - **Kinematics and statics:** hypo use as in the table (`mpm kinematics small` is optional).
>   There are no new process statics.
> - **Threads:** serial; no threaded two-phase path.
> - **Stage walks:** these reach two-phase particles unchanged (232k). Route S also refreshes its
>   cached drained pencil after each one.

---

## 7. apeGmsh integration

Checked on apeGmsh `origin/main` @ `cf2e06593` (2026-11-13). The first draft of this section was
written against a pre-October apeGmsh and was refuted by its current ADRs (§14.3 B1, B2, M7–M10);
this is the rewrite.

### 7.1 Division of labour, and the apeGmsh rules that bind it

apeGmsh owns geometry, seeding, transport, results reading and viewing; the fork owns the mechanics
and the results format. This is the licence-clean split (§2), and it matches ADR-60a's standing
decision that apeGmsh is a **seeder, not a runtime remesher**. The apeGmsh rules this work must
follow:

- **ADR 0112 D1 — "The files are the model."** Anything apeGmsh produces for a run belongs to its
  emitted files, not to a side channel.
- **ADR 0122 (Accepted 2026-10-15) and ADR 0131 (Accepted 2026-11-03).** `.ladruno` is the canonical
  results format; apeGmsh reads one results format; no new native results file, and no new writer
  for native `results.h5`. ADR 0122 supersedes ADR 0113 for the results zone.
- **ADR 0112 D8 and ADR 0116.** The Qt / VTK viewers are frozen to bug fixes and in sunset; new
  interactive 3D views are three.js inside apeGmshViewer (TypeScript / Electron).
- **ADR 0121 D4 (proposed; direction ruled 2026-10-11) — the freeze is a lock.** A registry grows
  only through an ADR whose status is Accepted, cited by the new census entry; `scripts/land_pr.py`
  refuses a diff that sets any ADR's status to Accepted, so an agent cannot accept its own exception.
- **Charter P4 — the bridge owns tag allocation;** users never type tags.
- **Live runs are flat only** (ADR 0121, ruling 2): staged runs are deck-only.
- **Fork consumption.** A fork-only command is consumed only after its fork PR has merged into
  `ladruno`, and apeGmsh's `live-fork` lane tests the tagged fork release named in `FORK_PIN` (today
  `ladruno-v20261103`; its four keys are bumped together). Fork-only primitives carry the
  `ladruno_fork` marker and a row in `docs/concepts/backend-capabilities.md`; capability probes
  return `None` when inconclusive.
- **apeGmsh's own program board** (#1203) carries its slices; the fork's board (#937) carries the
  fork's.

### 7.2 Contract 1 — the particle set (apeGmsh → fork)

At 10⁵–10⁶ particles, per-particle commands are not an option: the set travels as HDF5, read by
`mpm particles -file {…}` (the path brace-quoted in emitted Tcl, per apeGmsh's emitted-deck rules).

| Field | Shape / type | Rule |
|---|---|---|
| format version, provenance | attributes | versioned; provenance names the apeGmsh commit and the session |
| units | attributes | declared, never implied |
| `ndm`, plane-strain thickness | attributes | thickness is required when `ndm` = 2 |
| grid | origin, cell size, extents | the engine's grid and the viewer's; the seeding is checked against it |
| particle id | int64 [N] | stable and unique, never reused within a run |
| position | float64 [N, ndm] | |
| volume | float64 [N] | positive; zero or negative is refused |
| mass or density | float64 [N] | exactly one of the two, declared |
| GIMP half-lengths | float64 [N, ndm] | from the seeding cell; GIMP is the v1 basis and volume alone does not define the particle domain |
| initial velocity | float64 [N, ndm] | zero by default |
| initial stress | float64 [N, 6] (4 in plane strain) | Voigt order and sign convention stated |
| body id | int32 [N] | |
| material | int32 [N] | a **tag resolved at emit** from the body's material label (charter P4) — the emitter writes this column, or the whole file |
| flags | uint32 [N] | |

**Placement.** Either a new FEMData stream inside `model.h5` — then apeGmsh's `compose-streams`
rule and its zone, corpus and app-target bumps apply — or a sidecar recorded as an explicit
exception to ADR 0112 D1. The apeGmsh ADR decides (§7.4); this contract does not. Datasets are
chunked and compressed.

### 7.3 Contract 2 — particle results (fork → apeGmsh)

A **new particle group inside `.ladruno`**, written by `LadrunoRecorder` or by an MPM writer that
shares its file. It is an **additive** change: `FORMAT_MINOR_VERSION` goes from 1 to 2 and
`FORMAT_VERSION` stays 1 (`LadrunoRecorder.cpp:989-994`). A major bump would be wrong: apeGmsh
treats one as a breaking layout change and its readers refuse anything outside `FORMAT_VERSION` 1
(`schema/_versions.py:73-90`, `_ladruno.py:633-637`, `ladruno.ts:56`), so every new file would stop
opening. With the minor bump, today's readers keep opening the files and ignore the new group until
232d teaches them to read it. The change also needs a fork format-document PR and the fork's own
format tooling updated (`Ladruno_scripts/ladruno_recorder_tests/ladruno_format.py`, which requires
`FORMAT_VERSION == 1`, and `make_synthetic.py`). apeGmsh reads the group in
`src/apeGmsh/results/readers/_ladruno.py` and in `apeGmshViewer/src/reader/` (the `ladruno*.ts`
readers, which already read `FORMAT_MINOR_VERSION`).

- **Per output:** time and step; the particle id list (particles may be removed or added; ids are
  never reused); positions (float64); velocities; stress; named state variables; volumes or GIMP
  half-lengths if they evolve. Grid metadata once per stage.
- **Cadence: never every step.** 10⁶ particles × about 20 doubles is about 160 MB per output, and
  explicit runs take 10⁴–10⁶ steps. Output every N steps or every Δt_out, with field selection;
  chunked, compressed datasets.
- **Mode A** writes this group too, not the element / GP layout (W4, W13).

### 7.4 The apeGmsh work packages

1. **An apeGmsh ADR**, numbered from apeGmsh's decisions directory on `origin/main` at the time of
   writing (the highest today is 0133), for the particle-set stream and a particle-cloud result
   ontology. **The maintainer accepts it**; an agent cannot (ADR 0121 D4). It gates 232a.
2. **Seeding — lattice first.** n particles per grid cell per axis, kept where the point lies inside
   a body (Gmsh's inside test, or the body's own mesh): positive volumes, uniform particles per cell,
   GIMP half-lengths of cell / (2n) by construction. Gauss-point seeding comes later and needs new
   rules. apeGmsh's `fem/_quadrature.py` states its own scope — "Minimal Gauss quadrature rules",
   sufficient for HRZ mass lumping, where "the absolute scale of the quadrature weights cancels" —
   and its tetrahedron rule is Keast's 11-point rule with a **negative centroid weight**
   (−0.013155…), which would make a negative-volume, negative-mass particle in every tet. So
   Gauss-point seeding needs positive-weight rules (triangle 1 / 3 / 4 points, tetrahedron 1 / 4;
   pyramids refused — `_shape_functions.py` has none, nor wedge15 / 18), a per-family "supported for
   seeding" table with loud refusal, a signed-Jacobian check (`compute_jacobian_dets` returns
   `abs(det)`, `_shape_functions.py:903`), and a particles-per-cell uniformity report against the
   declared grid.
3. **Readers:** the `.ladruno` particle group in Python (`_ladruno.py`) and TypeScript
   (`apeGmshViewer/src/reader/`).
4. **Viewer:** a three.js `THREE.Points` layer in apeGmshViewer with per-output position buffers,
   coloured by stress or state, after the node layer (`apeGmshViewer/src/renderer/nodes.ts`,
   `makeNodePoints`), with apeGmsh's visual check. Not the Qt viewers, which are frozen; ADR 0087's
   "dots" are Qt chrome glyphs whose own row says they are never used for any other point cloud.
   This is TypeScript feature work, not pattern-following.
5. **Bridge primitives** for `mpm` — only after 232c merges **and** a fork release containing `mpm`
   is cut and `FORK_PIN` is bumped; the `ladruno_fork` marker; the capability-map row; probes that
   return `None` when inconclusive; staged runs deck-only.
6. **Later:** the FE → MPM handoff (§1) and MPM → FE remeshing (§7.5).

### 7.5 Instant Meshes — studied at the owner's request (2026-11-13)

**What it is.** A field-aligned remesher (Jakob, Tarini, Panozzo, Sorkine-Hornung, *Instant
field-aligned meshes*, ACM TOG 34(6), 2015) that turns a surface into an isotropic, quad- or
triangle-dominant surface mesh, fast and robustly. The original, `wjakob/instant-meshes`
(BSD-3-style `LICENSE.txt`; last pushed 2022-01-03), has an interactive GUI **and a batch mode**
(`-o, --output`, `src/main.cpp:150`), and it accepts **point clouds** as input (`main.cpp:148`, with
`--knn`). The Python binding `pynanoinstantmeshes` takes a triangle mesh only, in float32 — a
precision problem for engineering coordinates unless they are shifted to a local origin. Its single
release (0.0.3, 2025-01-03) ships wheels for Windows, Linux and macOS arm64 (cp312 is abi3), and its
licence is unverified (§2). QuadriFlow (Huang et al. 2018) is a more robust quadrangulation built on
the same fields.

**Where it would help:** MPM → FE, turning a deformed body back into an FE model — boundary
particles extracted from the volumetric cloud (the real missing step: the cloud is volumetric, so
its surface must be found first) → a surface from them, or Instant Meshes' own point-cloud mode →
a remeshed surface → a Gmsh volume mesh → an FE model. Also the deformed-boundary remeshing a
RITSS loop needs (Hu & Randolph 1998).

**Where it would not:** seeding (a volume problem) and the MPM grid (structured arithmetic).

**Gate before adopting:** compare it with Gmsh's own discrete-surface remeshing
(`classifySurfaces` / `createGeometry`) on the same deformed surfaces; check that the output is
closed and manifold before any volume mesh (Instant Meshes guarantees neither); adopt it only if it
wins on robustness or quality, and only through a binding with a verified licence or the original's
batch executable.

**Not to be confused with** TencentARC's *InstantMesh* (2024, Apache-2.0), a generative model that
produces a 3D mesh from a single image — irrelevant to engineering geometry.

---

## 8. Verification and tests — a general suite

Slice column: **S1** = slice 1; **P*n*** = phase *n* of §9.

| Kind | Test | What it checks | Slice |
|---|---|---|---|
| Verification | 1D vibrating bar | transfers; PIC vs FLIP dissipation | S1 |
| | elastic column under self-weight — closed-form vertical Cauchy stress σ = ρ₀g(l₀ − Y) (Charlton et al. 2017; AMPLE) | large deformation; explicit with local damping in S1, implicit quasi-static in P1; convergence per basis | S1, P1 |
| | method of manufactured solutions (Wallstedt & Guilkey 2008; Kamojjala et al. 2015) | spatial convergence order per basis | P3 |
| | cell-crossing meter | the stress jump, as a number | S1 |
| | no-cell-crossing re-seed: a mode-A step in which no particle changes cell equals the re-seeded result | the unconditional `domainChange()` | P1 |
| | plate with a hole — state the hole-diameter / width ratio (Howland's factor depends on it; 3.0 is the infinite-plate limit) | 2D accuracy | P1 |
| | rigid-body translation and rotation of a stressed body | objectivity of the new kernel entry; zero spurious stress | S1 |
| | two-body elastic impact (Sulsky et al. 1994) | momentum and energy | S1 |
| | explicit energy ledger | conservation, FLIP vs PIC | S1 |
| | block on a frictional incline | the frictional-wall condition | S1 |
| | large-deflection cantilever against FE | the implicit mode | P1 |
| | quiet start under K0 | staged initial stress | S1 |
| | small-mass stability | the mass cutoff | S1 |
| | critical Δt: stable just below the estimate; refused above it | the CFL check | S1 |
| | failed-step retry (mode A): a step that fails before commit is cut and retried, and G2P runs once | retry without a double G2P | P1 |
| | refusal at commit aborts the run cleanly, particles unmoved — with the first refusing material | W17 | P5 |
| | recorder synchrony | positions and stresses from the same step | S1 |
| | lifecycle: `wipe`, `reset` with and without `mpm reset`, `remove loadPattern` | the host's lifecycle | S1 |
| | refusals: each non-admitted material, a non-whitelisted integrator, free FE DOFs, `VariableTransient`, database save with particles, `mpm` in OpenSeesSP / MP | loud refusal, never a wrong answer | S1, P1 |
| | engine parity: classic Tcl and Python give the same particle output (DL Tcl is registered but runs in no shipped binary) | registration; the `loadPattern` stage path | S1 |
| | thread-count determinism (allowlisted materials) | the threaded particle loop | S1 |
| | contract round trips: a fixture file each way, read by the other side | both contracts | S1 |
| | particle-id stability across outputs, with removal | Contract 2 | S1 |
| | seeding guard: zero or negative volume refused | Contract 1 | S1 |
| | restart of particle state (database) | serialization | P1 |
| | Terzaghi + Mandel on particles (+ TIMs' first-settlement diagnostic) | two-phase | P6 |
| Validation | granular column collapse (Lube et al. 2004, 2005) | runout against experiment | S1 |
| | dam break (Martin & Moyce 1952) | only if a fluid law is admitted | — |
| Applications | shallow footing — gated on the **non-associated** mild-cone (φ_ps = 27.47°) plane-strain Prandtl–Reissner control, exact q₀·N_q (138.9 kPa). The FE reference is a monotone sequence, not a converged value: H8 B-bar with the post-`31322a47a` `DruckerPrager` gives 1.0020 / 0.9517 / 0.9260 of exact at 4 / 8 / 16 elements across B, the finest rung softening after its peak (ADR-79 `:560-562`, `:588-590`). The MPM gate is a tolerance band around exact, fixed at that phase's kickoff from a resolution study (cells across B, particles per cell) — never one FE number. ADR-95's gate (#722: 1.0842 / 0.9938 / 0.9513 at h₀ = 1.0 / 0.5 / 0.25) is a different gate and is not this one. The associated leg is not a gate: it never plateaus (ADR-79 `:564-566`) | the TIMs geometry | P1 |
| | tailings flow liquefaction → runout (NorSand) | the flow-slide case | P5 |
| | cross-code against Berkeley and Kratos; NorSand matched-material track once WP-144 lands | Tier-2 screens, never gates | — |

> **Amendment (232f, 2026-11-15) — the footing gate is redesigned, not met (owner's decision).**
> Phase 1 lands with the footing recorded as a strict-xfail miss
> (`tests/test_ladruno_mpm_implicit_gates.py::test_footing_gate`, PR #1083). The band
> [0.90, 1.10] x 138.9 kPa is not reachable at the finest resolution by the fork's own FE on the
> same domain: H8 B-bar 122.53 kPa (0.882x) and standard (locked) H8 154.68 kPa (1.114x) at
> 16 cells across B (`tests/data/mpm/implicit/fe_footing.json`). With non-associated flow the
> collapse load is mesh dependent (ADR-79), so a band around the exact value is not a valid
> acceptance test. MPM r1 gives 188.6 kPa (1.36x), inside the locked-FE range at that
> resolution; r2 and r3 stop on Newton divergence at Drucker-Prager apex particles, recorded in
> the same test. The band stays in the record unchanged and was never widened. The redesigned
> gate is owed before any phase that takes up the footing again (phase 4, anti-locking, at the
> latest). It must be fixed at that phase's kickoff, before any MPM number, and be one that the
> fork's own discretisations reach on the same domain at the same resolutions.

> **Amendment (232i, 2026-11-16) — phase 3: the B-spline basis and the MMS orders.**
>
> - **Basis.** `mpm grid … -basis bspline2 | bspline3` gives node-centred uniform B-splines of
>   degree 2 and 3 on the same vertex lattice and ghost layer. One ghost layer holds both degrees.
>   A B-spline grid needs at least 2 cells per axis. The design is
>   `tests/mpm_bspline_interface.md` (B1–B12).
> - **Boundary.** On a `fix` face of a B-spline grid the ghost nodes are images: each is slaved
>   to its mirror node, odd for a fixed component and even for a free one. This is the method of
>   images, reduced exactly in both modes (mode F folds mass, momentum and forces; mode A folds
>   per component inside `LadrunoMPMPoint`). There is no MP constraint, because `PlainHandler`
>   ignores a −1 factor. Two consequences:
>   - A face-layer node's fixed components project to zero.
>   - The active-node cutoff tests a face-layer node's mass × 2^k, k = the number of `fix`
>     faces through it. This was found by the ready-flip critic; it made a half model differ from
>     its full symmetric model by 3–53 % at the default cutoffs.
>
>   `wall` faces keep A5's zeroed ghosts and are first order there. A face with both `fix` and
>   `wall` is refused, and so is a `gridvel` that reaches a `fix` ghost. GIMP and linear are
>   unchanged bit for bit.
> - **Contracts.**
>   - Contract 1 is unchanged: loading a particle-set file into a B-spline grid is refused.
>     Contract 1 v2 is nmorabowen/apeGmsh#3013.
>   - Contract 2's C2-GRID now admits `gimp | linear | bspline2 | bspline3`, without a minor
>     bump. A reader older than the amendment refuses the new value by name.
> - **New commands.** `mpm particleBodyForce` (per unit mass, not scaled by the load factor,
>   cleared by `mpm reset`) and `mpm particleVelocity`, both one flat list in storage order. The
>   mode-A restart pack goes to version 2, and a version-1 database is refused (#1103).
> - **The P3 row, the method of manufactured solutions.**
>   - Gates pre-registered at kickoff (`wp-briefs.md` "232i"), measured on build `4673949fe`.
>     Quadratic orders: 2.015 (explicit, small amplitude), 1.828 (explicit, large amplitude,
>     679,048 cell crossings at 1/h = 128) and 2.005 (mode A quasi-static). Cubic: 2.018 / 2.017
>     / 2.475.
>   - Reported: GIMP 2.09 / 1.87; linear 2.10 / 0.42.
>   - Disclosed: at large amplitude the quadratic's peak-displacement error (T/4) converges at
>     about 1.24, the cubic's at about 1.79, which is quadrature error under cell crossing. The
>     quadratic's local order also falls to 1.69 at the finest rung.
>   - At 20 % compression of the self-weight column the cubic meets the frozen 0.03 tolerance at
>     every resolution; the quadratic does not.
>   - In mode A, quadratic 3D supports take about 82 kB per particle-element, because each
>     `FE_Element` owns a 27-node tangent (#1098).
>   - The results are `Ladruno_implementation/232i_mpm_bspline_mms.md`.
> - **For phase 4 and later.** Large-deformation work should prefer `bspline3`, or accept the
>   quadratic's reduced peak-error order.

> **Amendment (232j kickoff, 2026-11-17) — the footing gate, redesigned before any phase-4 MPM
> number.** This settles the gate the 232f amendment left owed. It was fixed at 232j's kickoff
> (`wp-briefs.md` "232j", row L4), before any anti-locking run.
>
> - **The reference is the fork's FE on the same domain at the same resolution, not the closed
>   form.** The 232f-V record (`tests/data/mpm/implicit/fe_footing.json`, build `f37e2ff19`)
>   holds LadrunoBrick B-bar on the case's domain, staging and rough footing. Its q_max is 141.43 /
>   130.66 / 122.53 kPa at 4 / 8 / 16 cells across B. The gate: at each of r1, r2 and r3, the
>   MPM q_max with anti-locking on lies within ±10 % of the FE B-bar q_max at that resolution.
>   Each run must reach s = 0.2 m. Both MPM and FE may use the same solution ladder, defined in
>   the brief.
> - **Why it is reachable and why it discriminates.** The FE B-bar reaches it by construction:
>   it is the discretisation the band is centred on, at every rung. Locking falls outside it at
>   every rung. Standard (locked) H8 on the same domain sits at 1.549 / 1.371 / 1.262 × the FE
>   B-bar value, and the MPM with no anti-locking sits at 1.33 × at r1 (188.6 kPa, 232f).
> - **The closed form stays as context.** q₀·N_q = 138.9 kPa and its old band, [0.90, 1.10] ×
>   exact, are retired as a gate, unwidened. With non-associated flow the collapse load depends
>   on the mesh (ADR-79), so no fixed band around exact is a valid acceptance test. Each run
>   still reports q/exact, so the record keeps the old band's verdict. The strict xfail
>   `test_footing_gate` is replaced by the L4 test in 232j's PR.
> - **A closed-form anti-locking gate stands beside it (L3).** It is the rough strip footing on a
>   weightless von Mises (`LadrunoJ2`) soil: associated, isochoric flow, Prandtl
>   q_u = (2 + π) k. FE converges to this limit, so a fixed band around exact is valid here. That
>   band is admitted only if the fork's FE B-bar on the same domain lands inside it at the finest
>   rung, measured before any MPM number. Otherwise the row falls back to L4's FE-relative form.

> **Amendment (232j, 2026-11-17) — phase 4: anti-locking in rate form.**
>
> - **Scheme.** `mpm antiLocking off | fbar` sets it, default `off`, fixed per epoch. With it
>   off, every answer is bit for bit unchanged.
>   - Kinematics: a cell-centre F-bar on each step's increment,
>     ΔF̄ = (det ΔF_c / det ΔF)^{1/d} ΔF. ΔF_c is the Q1 field of the particle's background cell,
>     taken at the cell centre. In plane strain, d = 2. The total F is never averaged.
>   - Force: the work-conjugate B-bar force,
>     f_a = w̄ [σ̄ g_a + p̄_d (ĝ_a − g_a)], with p̄_d = tr_d σ̄ / d, in both modes.
>   - Mode A's tangent is consistent and unsymmetric, so mode A refuses every symmetric-storage
>     system, including PARDISO and MUMPS with a symmetric matrix type.
>   - One rule covers `gimp`, `linear`, `bspline2` and `bspline3`. The cell's corners always lie
>     inside the particle's own support, so mode A's element and memory are unchanged.
>   - The design is `tests/mpm_antilocking_interface.md` (J1–J13, §11–§12). The results are in
>     `232j_mpm_antilocking.md`.
> - **Review.** The Fable critic returned AMEND. Its C1 finding: the first force, w̄σ̄·g_a, was
>   not conjugate to the F-bar rate, so explicit FLIP gained energy (KE 503 → 1.3e4). The
>   conjugate force fixes it. Gate L9, an energy row, was pre-registered before any number on
>   the fix. The `/code-review high` follow-ups are #1106.
> - **Gates** (`wp-briefs.md` "232j"), warrant build `4df5764b7`, run on esmeralda with GCC:
>   - L1, L2, L6, L7 and L9 pass. L2 includes the critic's added rows. L6: the MPM suite gives
>     503 passed and 0 failed. L7: on 556.4, off 630.19. L9: 18 rows, on/off KE ratio
>     0.86–1.22.
>   - L5: G2 p = 2.021, G4 p = 1.947.
>   - L3 is admitted: the FE B-bar q_lim at 16 cells across B is 0.9926×. The MPM gives r3
>     q_lim = 500.77 kPa, inside [498.73, 555.29]. L3 cannot discriminate at r3, because the
>     locked FE gives 1.067×. Locking still shows at r1 and r2 and through L7.
>   - L4, the redesigned footing: r1 gives 129.23 kPa and r2 gives 120.52 kPa, both pass.
>     **r3 is a pre-registered miss.** It stops at s = 0.094 m on the halving floor, although its
>     q_max of 115.64 kPa is inside the band. The diagnosis is Newton stagnation of
>     non-associated Drucker–Prager at 16 cells across B: the fork's FE B-bar needs 887 failed
>     attempts on the same ladder. The anti-locking tangent agrees with finite differences at
>     plastic states, and the worst-residual particles are not at the apex. The test is a
>     strict xfail. Band, ladder and floor are unchanged. **The owner accepted the miss**
>     (2026-11-17). The shared FE/MPM stagnation is tracked in #1107.
> - **Use.** Turn it on for nearly incompressible or isochoric-plastic soils in mode A and in
>   mode F. It is opt-in until the owner flips the default.

> **Amendment (232k kickoff, 2026-11-17) — phase 5's scope and its first gate, fixed before any
> soil-model MPM number.** The brief is `wp-briefs.md` "232k" (decisions K1–K9, gates K0 and
> S1–S10).
>
> - **Scope.** `LadrunoSANISAND` (with its SAS-ME scheme and ADR-92 IMPL-EX) and `LadrunoHS`
>   (with HSSmall). **NorSand is deferred until `LadrunoNORSAND` (WP-144, draft #896) lands on
>   `ladruno`**; it is not on the branch at kickoff. With it go the NorSand matched-material track
>   against Berkeley and the §8 tailings flow-slide row. PM4Sand and PDMY stay out.
> - **The SANISAND cell-crossing meter (§11) is gate K0 and runs first.** A laterally confined
>   column is staged under gravity, flipped to stage 1, and then translated rigidly down its
>   frictionless walls by a tracking `gridvel` floor, through at least four cells. Its exact
>   stress stays static: σ_yy by equilibrium, σ_xx and σ_zz from the fork's FE column on the same
>   domain. The meter is the RMS stress error after the translation, normalised by ρ g l0. The same
>   case runs with ElasticIsotropic, DruckerPrager, SANISAND and HS. **SANISAND is admitted for the
>   rest of the phase only if its meter is at most twice DruckerPrager's** (or at most 0.01), in
>   both modes and on `gimp` and `bspline2`. A miss stops SANISAND at that row and goes to the
>   owner. This is the "earn their place" test the risk register asks for.
> - **The geostatic state comes from staging only.** Interface Q2 stays: a soil particle takes no
>   initial-stress offset. Stage 0 under gravity, then the flip, which must reach every particle
>   identically in both modes, including SANISAND's `Elastic2Plastic` reset (today mode A's
>   `updateMaterialStage` stops at the first element that answers).
> - **No floor decisions.** ADR-93's low-confinement floors stay the owner's. Gated cases keep
>   their confinement; free-surface cases are reported with floor, clamp and refusal counts.
> - **Refusals abort (W17).** The §8 P5 refusal row is tested here with a real refusing material
>   and a deterministic trigger. A refusal in a gated case is a miss.
> - **Serial (W14).** Neither material is thread-safe; soil particles run on one thread.
> - **Runs** on esmeralda, budgeted from M0b's SANISAND/DP cost ratio (341 at 2.6e-4, 647 at
>   9.4e-4); 232k records the strain increment particles actually see.

> **Amendment (232k, 2026-11-18) — phase 5: soil models at particles.** The decisions, rulings
> and gate table are in `wp-briefs.md` "232k"; the interface is `tests/mpm_soil_interface.md`
> (D1–D23 with D19a/D21a); the results are in `232k_mpm_soil_models.md`.
>
> - **Admitted.**
>   - `LadrunoSANISAND`: IntScheme 1, 2 and 129, and `-implex`.
>   - `LadrunoHS` / `HSSmall`: including `-implex`, `-smallStrain` and `-sigmat`.
>   - Both: ThreeDimensional and PlaneStrain; serial (W14); no initial-stress offset (Q2
>     stays), and HS `-sig0`/`-sig03` are refused.
>   - **SANISAND in mode F is admitted only on B-spline bases.** `mpm analyze` refuses it on
>     `gimp`/`linear`, citing K0 (the owner's decision, 2026-11-18). Mode A admits every basis;
>     that rests on quasi-static runs only.
>   - **NorSand is deferred until #896 lands.**
> - **Staging.** One host walk: `mpm stage <tag> <s>`, plus the `parameter … loadPattern` route
>   and mode A's `updateMaterialStage`.
>   - SANISAND and HS accept s ∈ {0, 1}; DruckerPrager accepts 0/1/2, where 2 is plastic.
>   - Every particle gets SANISAND's `Elastic2Plastic` reset.
>   - A guard refuses `mpm analyze` when SANISAND's class-wide flag moved outside the walk.
>   - A soil particle added after a non-zero walk is refused.
>   - Restart re-asserts the flag (pack v4; packs below 4 are refused with soil particles).
> - **Refusals.** A trial refusal fails the step (mode F) or cuts it (mode A). A commit refusal
>   (the `-implex` companion cap) aborts the run (W17), naming the particle, material and tag.
>   Symmetric-storage systems are refused with a soil tangent unless `-implex` is on.
> - **Grid conditions.** `gridvel … affine` / `setAffine` and `profile … translate` are added.
>   Mode F now applies `gridvel` and refuses `pforce` and `condForce`: it had silently ignored
>   them in every release (#1109). A moving box is checked against the `fix`-face ghost layer
>   every step.
> - **K0, the SANISAND cell-crossing meter (§11).**
>   - The case: a staged column translated rigidly through five cells.
>   - Floor fix (D19a, D21a): a carrier block, and in mode F an accelerated frame with local
>     damping off during the drift.
>   - Uncapped mode-F legs hit the pressure floor and were not admitted (D23); the capped
>     re-run is the measurement.
>   - A = m(SANISAND)/m(DP):
>     - mode A: 0.992 (gimp), 1.058 (bspline2);
>     - mode F capped: 0.664 (bspline2), 1.656 (bspline3), and **7.95 (gimp), a miss**.
>   - The gimp miss: α moved in 70 of 160 particles. The diagnosis (GIMP's two-row mode at
>     ppc 2, excited by explicit crossing noise) does not separate plasticity from
>     p-dependent elastic instability.
>   - **The critic's C1:** none of the admitted K0 legs moved α, so K0 measured SANISAND's
>     hypoelastic response only.
> - **K0p, the plastic meter (pre-registered after C1, before any K0p number).**
>   - A stage-1 pre-shear (ν → 0.05, g × 1.3) puts every particle on the yield surface:
>     α moved at 160 of 160.
>   - A_p: mode A 0.948 (gimp), 0.180 (bspline2); mode F 1.001 (bspline2), 0.672 (bspline3).
>     All pass, with Δα during the translation up to 0.50.
>   - So the B-spline restriction holds with plasticity engaged. In mode F the twins meter
>     about as high as the translated legs, so the K0p mode-F meter is set mostly by the
>     pre-shear's dynamic state.
> - **S rows.**
>   - **S1:** HS 12/12 at ≤ 1.2e-11; SANISAND 22/24. **Owner-accepted misses:**
>     - the 3D mode-A legs (mode A's 1.3e-12 strain round-off, amplified by ModifiedEuler
>       substepping);
>     - the IntScheme-2 shear legs (outside the FE Gauss-point envelope; the Gauss points
>       themselves split onto different return-map branches). The plane-strain mode-A leg
>       holds on Windows (0.94) and misses on Linux only (Zone-A, from step 22): accepted under
>       the same ruling, a strict xfail on Linux.
>   - **S1 option legs pass**, including the `-implex` boundary-value leg (σ RMS 0.0186 ρgl0
>     against 0.02). Under `-implex`, particle stress output shows the trial (equilibrated)
>     stress, not the committed one (quirk).
>   - **S2: an owner-accepted miss for both materials** (the surcharge carrier, #1110).
>   - **S3:**
>     - HS r1 0.977/0.973/0.960 and r2 0.969/0.968/0.907 of FE B-bar: pass.
>     - HS r3 is reported: it collapses past s ≈ 0.75h, a `track` footing artifact (#1112),
>       which also bears on #1107.
>     - **SANISAND is reported only.** No FE deck reaches s = 0.05 B, including the TIMs
>       option set, and MPM r1 stalls at the same depth as the FE (0.0220 against 0.0215 m).
>   - **S4–S7, S10:** pass. S4's same-state comparison ran the fallback branch.
>   - **S8:** 615 passed, 0 failed; 232j's L4 r1 reproduces bit for bit on GCC.
>   - **S9:** mutation gate ZERO 0.500, SCALE 0.398; the soil oracle's red is demonstrated.
>   - **Soil set:** 160 passed, 10 recorded xfails, 0 failed.
> - **Cost.** At the strain increments particles actually see (1e-8 to 1e-7 per step),
>   SANISAND costs 3–4× DruckerPrager per particle-step (esmeralda wall-time ratio about 2.1).
>   M0b's 341–647 was per plastic call at increments three orders larger.
> - **Column collapse (reported).** Under the original staging, SANISAND and HS stood because of
>   their materials (ManzariDafalias raises M_c at the stage switch; HS's c = 10 kPa holds a 2 m cut);
>   the harness now stages behind a gate. Runout (L∞ − L₀)/a: DP 3.49, SANISAND 0.81 when the 2 h
>   cap stopped it, still flowing, HS 0.0008 (stands, correctly). Both flowing columns dilate at
>   the free surface (Σ V_p +23 % DP, +33 % SANISAND, with 215 pressure-floor hits).
> - **Found along the way:**
>   - #1109: mode F ignored `gridvel`.
>   - #1110: no particle surcharge carrier.
>   - #1111: `eleLoad` silently accepts an unknown `-type`; 232f's FE cantilever "ramp" was a
>     sudden load.
>   - #1112: the `track` footing artifact.
> - **Review of record (ADR-87 D4):** the Fable critic (AMEND; every finding fixed or ruled)
>   and `/code-review high`.

> **Amendment (232l kickoff, 2026-11-18) — phase 6's scope, its two routes and its gates, fixed
> before any two-phase MPM number.** The brief is `wp-briefs.md` "232l" (decisions U1–U12, gates
> T0–T12).
>
> - **Scope.** Saturated Biot u-p at single-point particles: ADR-71's zones I and II, one set of
>   particles carrying the skeleton and the pore fluid. Unsaturated (ADR-86 D1, Track U),
>   double-point particles and full Biot u-U (zone III) are out. Anura3D's double-point work stays
>   papers-only (§2).
> - **The two routes the §9 item names are both built and compared, one per mode.**
>   - **Route E, mode A: stabilized equal-order, monolithic.** Grid nodes under a two-phase body
>     carry a pressure DOF. Each particle adds Q, H, S and H̃ through the pure helpers of
>     `LadrunoUPKernel.h` at its own (N, ∇N, V_p), with LadrunoUP's block placement and sign
>     convention. With linear shapes and particles at the Gauss points, it must reproduce
>     LadrunoUP Q4 / H8 exactly (gate T1). This is why route E reuses the kernel rather than
>     writing a new one.
>   - **Route S, mode F: semi-implicit.** Explicit MUSL for the skeleton, an implicit pressure
>     solve on the active grid every step. Round 1 picks the scheme, with a written argument:
>     either ADR-73's fixed-stress rate form, which the fork ships and has measured, moved onto the
>     grid, or the fractional step of Berkeley geomechanics/mpm (MIT, source may be read). The
>     chosen scheme gets a numpy oracle before any C++, as every new numeric has (§11).
>   - Each route is gated on its own. The "versus" is reported: the TIMs first-settlement
>     diagnostic, the checkerboard index, the cost per step and the time-step limit of each, so
>     that the owner can choose the default afterwards.
> - **The pressure lives on the particles.** Mode A resets the grid every step (W1), and so does
>   mode F. Each particle therefore carries its pore pressure p (and ṗ for Newmark), projected to
>   the grid and read back each step. Round 1 picks the projection and the update (incremental or
>   total) against the oracle. The projection's own diffusion is measured and reported.
> - **Consolidation is transient.** Mode A's quasi-static path admits `LoadControl` only, and a
>   static solve sees no S or Qᵀ rate terms, so it cannot consolidate. Two-phase mode A therefore
>   runs Newmark, as LadrunoUP does (`LadrunoUP.cpp:1450-1503`). A two-phase body under a static
>   analysis is refused loudly.
> - **References** are the closed forms (Terzaghi, Mandel, hydrostatics) and the fork's own
>   LadrunoUP on the same grid, time step and integrator. They are never MPM. Mandel has no test
>   in the tree today (ADR-86 O1), so 232l writes its closed form and its FE reference.
> - **Serial.** Two-phase particles run on one thread in phase 6.
> - **No contract change** beyond the additive pore-pressure field that `232a_mpm_contracts.md:636`
>   reserves. The gates read p through `mpm` queries, and any apeGmsh reader work goes to T.

> **Amendment (232l, 2026-11-19) — phase 6: two-phase particles.** The decisions, rulings and
> gates are in `wp-briefs.md` "232l"; the design is `tests/mpm_twophase_interface.md` (P1–P13,
> §7a–§7c); the results are in `232l_mpm_two_phase.md`; the final build is `cd503bdbb`.
>
> - **Shipped.** Saturated Biot u-p at single-point particles, in both modes.
>   - **Route E (mode A).** Grid nodes carry ndf = ndm + 1 in a two-phase epoch. Each particle
>     assembles LadrunoUP's blocks through `LadrunoUPKernel.h`, under Newmark only. T1 shows
>     identity with LadrunoUP Q4/H8 when particles sit at the Gauss points (≤ 1.1e-15).
>   - **Route S (mode F).** IMEX: an explicit skeleton, with the strain from the grid velocity v₁
>     for two-phase particles (USL; the owner's consistency fix), and an implicit pressure
>     [S* + Δt H + Δt² QᵀM⁻¹Q] p by Jacobi-PCG.
>     - u weights are renormalised over the u-active nodes; light nodes below
>       max(massCutoff, pressureCutoff) are dropped.
>     - The run-time limit is s·Δt_d (the drained pencil), with s ≤ 0.5 by default and ≤ 0.7 warned.
>     - Δt_d is cached per epoch and refreshed on a cell change, a stage walk, a parameter update,
>       or after 100 steps.
>   - **Shared.**
>     - The particle pressure carrier P5a: FLIP on a consistent L2 projection, with a probe-guarded
>       singularity refusal.
>     - p-activity by the two-phase mass against `pressureCutoff`.
>     - Per-component B-spline images.
>     - `mpm pfix`, the rigid `mpm plate`, and `mpm traction`.
>     - The q + π invariant, for fix 2's affine image on impervious B-spline faces under gravity.
>     - The additive `PORE_PRESSURE` output field, and restart pack v5 (mode A).
> - **Gates (final, `cd503bdbb`).**
>   - T0 (oracle) ≤ 8.1e-12.
>   - T2p Terzaghi on the particle-carried p, ≤ 0.0057 against 0.02.
>   - T3 Mandel, peaks 1.081–1.086 against ≥ 1.039.
>   - T4p hydrostatics ≤ 1.0e-4 against 0.01.
>   - T5 CB_lap 0.134 (E) and 0.137 (S) against ≤ 0.3.
>   - T6 route S Terzaghi and Mandel, 8/8.
>   - T13 translation patch 8/8 (≤ 1.0e-13).
>   - T8–T10 and T12 pass. T10: 24/24 single-phase legs bit for bit.
>   - T11: IDENT turns the two-phase oracle 14/14 red; ZERO/SCALE 0.500/0.398.
>   - The MPM suite: 526 passed, 0 failed.
> - **Owner decisions** (all dated in `wp-briefs.md`):
>   - Fix the particle-pressure carrier under new gates T2p/T4p after route E's first miss.
>   - The fix-2 patch check gates the field, not the particle-carried value; the motion residual
>     (6.0e-6) is recorded.
>   - Route S's consistency fix, after the Mandel instability (ρ 1.00093 → 0.999999998).
>   - **T7 is a recorded miss:** USL's stable step is 0.7× (gimp) / 0.8× (bspline2) the drained
>     pencil, not 0.9×. Hence the 0.5 cap.
> - **The route comparison** (reported; the default route is the owner's choice).
>   - Both routes track LadrunoUP's first settlement within 5 %.
>   - On a stiff fluid, the default `-stab auto 0.25` inflates it to about 2× the closed form in
>     every route, LadrunoUP included. That is the TIMs effect, and it is an FE property, not an
>     MPM one.
>   - Cost per simulated second on T2's column: route S 29 / 83 ms and route E 30 / 103 ms
>     (gimp / bspline2), against LadrunoUP's 3.2.
>   - At the default cap, route S admits 0.707× the undrained pencil on the gated soil, so the
>     semi-implicit route buys little step size on compressible-fluid decks.
> - **Review of record (ADR-87 D4).**
>   - A mid-WP Fable audit of the carrier found four contradictions.
>   - The ready-flip Fable critic and `/code-review high` BLOCKED `d77caf8fd`: route S could not
>     translate a two-phase body, because the orchestrator's §7c rule dropped light nodes without
>     renormalising. The B-spline plate image was also not translation-consistent. Both were fixed
>     and are gated by T13.
> - **Limits and follow-ups.**
>   - #1124: no fix-2 term in route S, refused (A7).
>   - #1125: no drainage switch at particles; R row 5 not run.
>   - #1126: a pressure-shape transient at the start of a mode-A translation.
>   - #1127: the USL limit as a bound.
>   - Porosity is constant; serial only.

**Mutation gate (ADR-87 D2)**, through the fork's existing mechanism: a new family `MPM` in the
`LADRUNO_MUTATE_FAMILY` list (`CMakeLists.txt`, a vanilla-ledgered line), in the options of
`.github/workflows/ladruno_mutation.yml` and in `Ladruno_scripts/mutation_gate.py`; the mutant is
built with `Ladruno_scripts/mutation_build.bat` (the orchestrator launches it) or the CI lane. The
engine defines what each mode sabotages:

- `ZERO` — the P2G internal force; the vibrating bar catches it;
- `SCALE` — the G2P position increment; the self-weight column or a large-amplitude bar catches it
  (a small-amplitude bar can stay green).

Ordering hazards — G2P after `Domain::commit`, and a conditional `domainChange()` in mode A — are
not expressible as these modes. Their regression tests (recorder synchrony; the no-cell-crossing
re-seed) guard them. The `ops_TheActiveElement = 0` guard stays a rule without a test in v1: no
admitted material observes it (`LadrunoJ2` reads the global only under `-autoRegularization`,
which the driver refuses); its test arrives with the first admitted length consumer.

---

> **Amendment (232m kickoff, 2026-12-04): phase 7's scope, its algorithm and its gates, fixed
> before any contact MPM number.** The brief is `wp-briefs.md` "232m" (decisions K1–K10, gates
> C0–C11).
>
> - **Scope.** Body-to-body frictional contact (§3 S7) in mode F only, 2D plane strain and 3D, with
>   every shape function the engine ships. Mode A keeps its refusal; implicit contact is decided
>   with phase 8's seam. Route S (two-phase) refuses contact, as it refuses walls. Rigid bodies stay
>   grid conditions (`wall`, `gridvel`).
> - **Opt-in, bit-identical when off.** `mpm contact <bodyA> <bodyB> -mu <μ>`, one row per pair. A
>   body named in a row gets its own nodal field. Every other body shares the common field, as
>   today. With no row the existing single-field path runs unchanged, serial and threaded.
> - **The algorithm** is the multi-velocity grid of Bardenhagen, Brackbill & Sulsky (2000) and
>   Huang et al. (2011), as revised by the Round-1 rulings (`wp-briefs.md` "232m"):
>   - Each field runs its own P2G, image folds, grid update and conditions.
>   - At a node shared by two contacting fields: the centre-of-mass velocity, the approach test
>     (v_b − v_cm)·n_b > 0, then the normal relative velocity is removed and the tangential part is
>     reduced in the impulse form that `mpm wall` already uses: red = min(μ|Δv_n|, |Δv_t|).
>   - The correction is an equal and opposite momentum exchange, applied after the conditions on
>     the grid update and again (no-penetration only) on the second projection.
>   - The normal is the larger of the two bodies' mass gradients, G = Σ m_p ∇S_ip, signed, with
>     their difference only on an exact tie (K4′). It is symmetric under a swap of labels. The
>     difference normal first proposed tilted 18° at a sliding block's corners and cut the incline
>     slide by 43 % in the prototype, so it was replaced before any engine number.
>   - The node's conditions are re-applied after the correction (K3a), and local damping acts on
>     the net, post-contact force (K3′).
> - **Known limits in v1, stated now.**
>   - Contact uses the velocity criterion only, with no gap check, so it switches on about one
>     cell early. The early-contact distance is reported, and a displacement criterion is a
>     follow-up.
>   - A node where three or more contacting fields carry mass is refused loudly, and the step fails.
>     So is a node where a contact field meets a field it has no `mpm contact` row with (K6a), since
>     those bodies would otherwise pass through each other silently.
> - **Threads.** Per-field arrays are field-major. The WP-253 gather is filtered by field and keeps
>   ascending particle order, so 1/2/4/8 threads stay bit-identical to 1 thread by construction.
> - **References** are closed forms (the incline slide 0.97678 m, Hertz), the numpy oracle written
>   from `tests/mpm_contact_interface.md` alone, and the fork's FE contact on the same geometry,
>   never MPM. The oracle match (C0) and off-path bit-identity (C1) are the first contact numbers.
> - **No contract change.** Body ids already exist in Contracts 1 and 2. Contact impulses and
>   dissipated work are read through `mpm debug contact`. There is no restart with contact in v1:
>   mode F refuses `database` save (§5.2) and mode A refuses contact, so the restart pack is
>   unchanged. Mode-F restart with contact is a follow-up.

> **Amendment (232m, 2026-12-14): the contact step as built, and its known limits.** PR #1220.
> The spec is `tests/mpm_contact_interface.md`, frozen at `9534c9769` and amended twice before
> the code that uses each amendment. The engine is `LadrunoMPMContact.h`.
>
> - **As built, beyond the kickoff text.**
>   - *The gap check is in v1* (spec Amendment 1, K5′, `44f6b5933`). The velocity criterion alone
>     engaged pair nodes 0.6–1.5 h early in C5 and 2.3–3.0 h along C3's 45° line, so a pair node
>     is corrected only if it approaches **and** the particle extents meet: with
>     l_p = Σ|n_a|·lp_pa, d = min_B(x·n − l_p) − max_A(x·n + l_p) ≤ 0 at t_n, over the node's
>     entries and its slaved ghosts' (reflected about the face). The second projection reuses the
>     gap verdict and tests approach afresh. The kickoff limit "no gap check, about one cell
>     early" no longer holds.
>   - *Fixed components leave the normal* (Amendment 2, K4″, `60b8a0ef7`). On a `fix` symmetry
>     plane the K4′ normal lay almost in the plane and v_rn ≈ 0, so the plane's nodes were never
>     corrected (0.14 h overlap); the held components are now zeroed in both gradients first.
>   - Mode A, route S and the WP-298 matrix-free driver all refuse a row at `mpm analyze`.
> - **Gates.** C0, C1 (T10 bit for bit on Windows), C2, C4, C5, C6–C11 pass on their registered
>   bands. Two rulings were made after a miss, before the reruns that used them:
>   - *C3:* the registered clause "contact's restitution exceeds single-field's" **missed**
>     (contact e 0.886 / 0.899 against single-field 0.944 / 0.929 at R/8, R/16). The diagnosis is
>     that its premise was wrong. Frictionless elastic discs rebound with e < 1 because vibration
>     stays trapped, and single-field MPM's shared field cushions the impact over about 2 h, so it
>     is no reference for e. Replacement gates: separation without bonding, e converging
>     (|e16 − e8| ≤ 0.5 |e8 − e4|), and an energy guard of ±0.05 set after the +2.7 % at R/16 was
>     seen. They pass, and the miss stands as reported.
>   - *C5, K-C5s:* the a/16 equilibrium (band 0.02, unchanged) is read once the run is
>     quasi-static (|ΔP/Pt| < 0.002 over a 1000-step block and |v_cm,y| < 1e-3 m/s, cap
>     3 × steps). The earlier P 0.938 was read while the cylinder still sank at 0.0136 m/s; settled,
>     P is 0.989.
> - **Known limits in v1.**
>   - Restitution and the end energy grow with refinement under contact
>     (E_end/E0 0.949 / 1.009 / 1.027 at R/4, R/8, R/16): #1224.
>   - K6 / K6a stand: three contacting fields at a node, or two unjoined ones, refuse the step.
>   - Explicit only; implicit contact is phase 8's seam. No restart with contact.
>   - Cost: ×1.06–×1.22 per particle-step against the single-field path (C11, esmeralda).
>   - The early-contact distance (R row, 3.03 h at R/4) was measured before K5′ and is superseded;
>     it was not re-measured with the gap check.

## 9. The first slice and the phase order

**Slice 1 — the fork and apeGmsh together, contract first.**

- **Gate before contract-bound code (232a):** the apeGmsh ADR accepted by its maintainer; both
  contracts as field-by-field schemas with both repos' checklists ticked; a fixture file each way.
  The engine's numerics start earlier, on 232b's frozen interface; only the particle-set reader and
  the `.ladruno` writer wait for 232a.
- **Fork:** explicit mode only, hosted as a `LoadPattern`; 2D plane strain and 3D; serial (threads
  only for allowlisted materials); linear + GIMP; MUSL with PIC/FLIP; `ElasticIsotropic`,
  `LadrunoJ2` and `DruckerPrager` through the new kernel entry; the `materialState` stage path
  through `parameter … pattern`; gravity ramp through the host's time series, grid planes, a
  frictional wall, quiet K0 start; local non-viscous damping (the FLAC form) for quasi-static
  checks; the critical-Δt estimate and refusal; `mpm` as one `LadrunoCommandTable.h` row, refused in
  OpenSeesSP / MP; particle output as a `.ladruno` group with the `FORMAT_MINOR_VERSION` bump and
  its format document.
- **apeGmsh:** lattice seeding writing the particle set; the `.ladruno` particle readers (Python,
  TypeScript); the three.js points layer. Bridge primitives follow once 232c has merged and a fork
  release is pinned.
- **Tests:** the S1 rows of §8 and the mutation gate.

**Then, in order:**

1. implicit dynamic and quasi-static through A (unconditional rebuild, integrator whitelist) — the
   cantilever, the non-associated mild-cone footing, retry with kinematics restored, the
   no-cell-crossing re-seed test, recorder synchrony, restart;
2. **M0b measurements:** the per-step `domainChanged()` cost against one Newton iteration at
   10³–10⁵ particle-elements (PARDISO and UmfPack, with the empty-node treatment); explicit
   throughput across materials (elastic → Drucker–Prager → SANISAND, builds pinned); memory per
   particle-element — deciding whether C is ever needed;
3. B-spline basis and the manufactured-solution orders;
4. anti-locking in rate form;
5. soil models (SANISAND, HS, NorSand), with the SANISAND cell-crossing meter first;
6. two-phase particles (Terzaghi + Mandel; stabilized equal-order versus a semi-implicit route);
7. multi-body frictional contact;
8. the FE–MPM seam, implicit first;
9. the FE → MPM handoff (needs the state-transfer primitive, §1);
10. MPM → FE remeshing (Instant Meshes against Gmsh, §7.5);
11. parallel.

Model and effort per work package: [[_wp232_orchestration_plan]]. The operating skill — boot,
dispatch briefs, worker rules, fork checklist — is `.claude/skills/ladruno-mpm/` (`/ladruno-mpm <wp>`).

---

## 10. Decisions requested

- **D1** Baseline F (explicit, hosted as a `LoadPattern`) + A (implicit and quasi-static); C deferred.
- **D2** v1 scope: no explicit FE–MPM seam (free FE DOFs refused), no soil regularization, serial.
- **D3** Contract-first co-design under a new apeGmsh ADR that its maintainer accepts: particle
  results as a `.ladruno` group, the particle set tied to the emit, lattice seeding first.
- **D4** Open the MPM `program` issue claiming WP-232 onward, with a row on the fork board (#937) and
  a link on apeGmsh's (#1203).
- **D5** Instant Meshes as a later apeGmsh evaluation, gated against Gmsh's own remeshing and on a
  verified binding licence.
- **D6** The orchestrator session (see the plan).
- **D7** Amend ADR-86 D2: the FE → MPM handoff (D2's "and B") moves from the v1 driver to phase 9.
  **Approved by the owner, 2026-11-13.**

---

## 11. Risks

- **The value proposition.** Sordo, Rathje & Kumar had PM4Sand at the FEM end and deliberately used
  Mohr–Coulomb with softening for the MPM runout, citing MPM's stress inaccuracy; and in FE, the
  TIMs SANISAND footings are 2.4–4× too strong against Siddiquee. Cyclic sand models at particles
  must earn their place: the SANISAND cell-crossing meter runs first in the soil phase.
- **New numerics.** The incremental kernel entry and the plane-strain embedding each need an oracle
  before C++.
- **The host.** A `LoadPattern` host has one precedent (ADR-73). `reset` reaches it only as a
  re-`applyLoad`, so `mpm reset` exists and is tested; the stage path must be spelled
  `loadPattern` (classic Tcl's `pattern` keyword means only `pattern <tag> lambda`).
- **Stage routing.** `updateMaterialStage` does not reach mode F; soil models staged in mode F use
  `parameter … pattern`.
- **Empty-support nodes** in mode A; decided by measurement.
- **Sequencing across repos.** A fork release and a `FORK_PIN` bump sit between 232c and 232e, and
  the apeGmsh ADR needs its maintainer's acceptance before 232a can close.
- **Output volume.** Particle output at full cadence is untenable (§7.3).
- **Numbering.** WP-232 is provisional. ADR numbers have now collided three times in this lineage:
  98 (the membrane ADR), 88 (the merged H5DRM work against the uncommitted state-transfer draft), and
  apeGmsh 0103 (the SANISAND deck contract, which the state-transfer draft names as its sibling).
- **The recurring failure mode.** Nine claims across this lineage were refuted by facts already on
  record — four before this document, five in its first draft. The mitigation is §4's rule, now
  extended to apeGmsh `origin/main` and to every ADR number cited.

---

## 12. References

**Libraries:** Kratos MPMApplication · geomechanics/mpm · CB-Geo mpm · Uintah · Karamelo · NairnMPM
· Anura3D · AMPLE · Taichi · GeoTaichi · Matter (URLs and verification in the predecessor draft's §2,
`origin/rescue/adr98-mpm-scoping`) · Instant Meshes `github.com/wjakob/instant-meshes` ·
QuadriFlow `github.com/hjwdzh/QuadriFlow` · `pypi.org/project/pynanoinstantmeshes`.

**Method:** Sulsky, Chen & Schreyer (1994) CMAME 118 · Bardenhagen, Brackbill & Sulsky (2000) CMAME
187 · Guilkey & Weiss (2003) IJNME 57 · Bardenhagen & Kober (2004) CMES 5(6) · Steffen, Kirby &
Berzins (2008) IJNME 76 · Wallstedt & Guilkey (2008) J. Comput. Phys. 227 · Sadeghirad, Brannon &
Burghardt (2011) IJNME 86 · Kamojjala et al. (2015) Eng. Comput. 31 · Jakob, Tarini, Panozzo &
Sorkine-Hornung (2015) ACM TOG 34(6) · Charlton, Coombs & Augarde (2017) Comput. Struct. 190 ·
Huang et al. (2018) Comput. Graph. Forum 37(5) · Coombs & Augarde (2020) Adv. Eng. Softw. 139 ·
Giridharan, Gowda, Stolle & Moormann (2020) Soils Found. 60(4):989–1000 · Wilson, Wüchner & Fernando
(2021) IJNME 122 · Tjung & Soga, arXiv:2111.13584 · Sordo, Rathje & Kumar, arXiv:2412.08040 · Lube
et al. (2004) JFM 508; (2005) PRE 72 · Martin & Moyce (1952) Phil. Trans. R. Soc. A 244 · Hu &
Randolph (1998) IJNAMG 22.

**Fork:** [[86_geomechanics_libraries_and_mpm_scoping_report]] · [[87_ladruno_depth_with_width_adr]]
· [[79_ladruno_geom_hypo_adr]] · [[90_ladruno_regularization_tims_report]] ·
[[95_prandtl_reissner_quadratic_root_cause]] · [[71_ladruno_up_family_adr]] ·
[[73_ladruno_porous_overlay_adr]] · [[107_ladruno_openmp_element_loop]] ·
[[52_ladruno_integrator_strengthening_adr]] · [[60a_pfem_crosspollination_amendment]] ·
[[39_ladruno_contact_domain_adr]] · the uncommitted state-transfer draft
`88_ladruno_state_transfer_adaptivity_adr.md` (owner's main checkout, 2026-09-02; not the merged
ADR-88).

**apeGmsh** (`origin/main` @ `cf2e06593`): ADRs 0112 (the files are the model; the read-only app),
0116 (render technologies), 0121 (charter v2), 0122 (`.ladruno` the canonical results format), 0131
(all in `.ladruno`); `architecture/charter.md` P4; `FORK_PIN`; `docs/concepts/backend-capabilities.md`.

---

## 13. Implementation log

*No code is authored under WP-232 itself; the code WPs log here as they land.*

- **2026-11-13** — the owner's go. Orchestrated from the authoring session (Opus 5.5) at the
  owner's choice; fork merges delegated to the orchestrator; apeGmsh PRs and merges go through
  apeGmsh's T coordinator session. 232a and 232b launched in parallel.
- **2026-11-13** — the owner approved D7: ADR-86 D2's FE → MPM handoff moves to phase 9 (amendment
  note added to ADR-86 D2).
- **2026-11-14** — 232f (phase 1, mode A): interface frozen (`tests/mpm_implicit_interface.md`
  @ `41b0d68d9`); its five proposed amendments accepted and written in as "Amendment (232f,
  2026-11-14)" notes at §5.3, §5.4, §6 and W4.
- **2026-11-14** — 232f: the empty-node study decided D2.3 — `renormalize` at cutoff 5e-2 is the
  mode-A default (amendment note at §5.3).
- **2026-11-15** — 232f landed (PR #1083). Gates met: cantilever QS and transient, the plate,
  the column, the bar, retry, re-seed, recorder synchrony, restart, the refusals. Recorded misses
  (strict xfails): the cantilever's error trend across resolutions, and the footing. The owner
  chose to land and redesign the footing gate (amendment note after the §8 table). The
  owner waived the out-of-family verdict (ADR-87 D4) as for 232c; the Fable critic and
  `/code-review high` are the review of record (both answers recorded on #1083).
- **2026-11-16** — 232g (phase 2, M0b): measured from one build (`9db5803f6`, 235 runs, 230 ok).
  The pre-registered table gives **C-deferred**: C stays deferred, revisited at phase 11 and after
  #1096 (amendment note at §5.5). The defaults stand (`renormalize` 5e-2). Issues filed: #1095
  (cut-retry crash), #1096 (tangent B-build), #1097 (F transfer loops), #1098 (FE_Element's own
  tangent). Owner decisions (2026-11-16): M3 stands by the letter (the late-step reading does
  not count; #1098 removes it); the out-of-family verdict (ADR-87 D4) is waived as for 232c and
  232f, with the Fable critic and `/code-review medium` as the review of record.
- **2026-11-16** — 232i (phase 3, #1099): `bspline2` and `bspline3`, images on `fix` faces, the
  per-particle body force, and the MMS orders (amendment after the §8 table). Every
  pre-registered gate passes on `4673949fe`. The ZERO mutant scores 0.506 against a 0.46 floor;
  SCALE scores 0.391 against 0.38, a margin that rests on the quarter-period oracle. The Fable
  critic returned AMEND (the face-node cutoff defect, fixed before the final run), and
  `/code-review high` follow-ups are #1103.
  Contract 2 is amended; Contract 1 v2 is with T (nmorabowen/apeGmsh#3013).
  ADR-87 D4: the owner's kickoff instruction for 232i named the other-family critic at ready-flip,
  followed by landing. The Fable critic and `/code-review high` are therefore the review of
  record, as for 232c, 232f and 232g.
- **2026-11-17** — 232j (phase 4, #1105): anti-locking in rate form. It is a cell-centre F-bar
  on the increment with a conjugate B-bar force, in both modes, opt-in (amendment after the §8
  table).
  - The footing gate was redesigned at kickoff to be FE-relative per rung.
  - Every gate passes except L4 r3, a pre-registered miss with its diagnosis.
  - The warrant ran on esmeralda (the owner's instruction).
  - Review of record: the Fable critic (AMEND, applied) and `/code-review high` (#1106).
- **2026-11-17** — 232k (phase 5, soil models) kicked off: SANISAND and HS; NorSand deferred
  until #896 lands. The SANISAND cell-crossing meter is gate K0 and runs first (amendment
  "232k kickoff", after the §8 table).
- **2026-11-18** — 232k closed (amendment "232k, 2026-11-18", after the kickoff amendment):
  SANISAND and HS admitted at particles; SANISAND mode F only on B-spline bases (the K0 gimp
  miss, owner's decision); the K0p plastic meter passes on every admitted leg; S1 (3D mode A,
  IntScheme-2 shear) and S2 are owner-accepted misses; S3 SANISAND reported only. Found #1109–#1112.
- **2026-11-18** — #1108 merged as cfe478254 (head 65708be90). Zone-A at ffec57a09 was red on two
  tests: a scheme-3 admission test spent ManzariDafalias' once-per-process warning latch (now in a
  child process), and the IntScheme-2 plane-strain mode-A shear leg missed on Linux only (owner-
  accepted under the IntScheme-2 ruling).
  - **Release note** (shipped: 232i + 232j in `ladruno-v20261118` at 3e738308c, 232k in
    `ladruno-v20261118b` at cfe478254):
    - `mpm grid … -basis bspline2 | bspline3`: quadratic and cubic B-spline bases, with images
      behind `fix` faces; `mpm particleBodyForce`, `mpm particleVelocity` (232i, #1099).
    - `mpm antiLocking off | fbar`: the cell-centre F-bar on the step increment, modes F and A;
      symmetric systems refused with `fbar`; mode-A restart pack 3 (232j, #1105).
    - Soil particles: `LadrunoSANISAND` (IntScheme 1, 2, 129; `-implex`) and `LadrunoHS` /
      `-smallStrain`, serial; `mpm stage <matTag> <s>`; `mpm gridvel … affine | translate |
      profile`; SANISAND in mode F only on B-spline bases; mode-A restart pack 4 (232k, #1108).
    - Behaviour changes: mode F now applies `gridvel` in both projections and refuses `pforce`,
      both of which it used to accept and ignore (#1109); restart packs older than 4 are refused
      when the model has soil particles.
- **2026-11-18** — 232l (phase 6, two-phase particles) kicked off: saturated Biot u-p at
  single-point particles; route E (stabilized equal-order, monolithic, mode A) and route S
  (semi-implicit, mode F), each gated on its own, compared in a reported row (amendment
  "232l kickoff", after the 232k amendment).
- **2026-11-19** — 232l closed (amendment "232l, 2026-11-19", after the kickoff amendment): routes
  E and S shipped; T2p/T4p after the owner's carrier decision; T7 a recorded miss with the 0.5 cap;
  the review of record blocked `d77caf8fd` (route-S translation), fixed and gated by T13 on
  `cd503bdbb`. Follow-ups #1124–#1127. #1116 merged as ae3e57ad6 (head 45bffc7d0) after test-only
  Linux fixes (T0 record tolerance rel 1e-10; T10 bit for bit on the Windows baseline, rel 1e-8 on GCC).
- **2026-11-22** — WP-244 (#1136, the fix for #1112; not a §9 phase). The rough rigid footing of
  232f, 232j L3/L4 and 232k S3 lost the soil before each node row joined (q collapsed from s/h ≈ 0.75
  to 1). `translate` is not the fix: these boxes are unbounded above, so it selects the same rows as
  `track`. The fix starts the footing box's lower bound at −h/2, still `track y`. There is no C++
  change and no command changes meaning. Runs that end before s = h/2 are bit-identical.
  - HS S3 now runs to s = 2h at r2 and r3 with no step drop above 4 % (55 % and 92 % before).
  - Records changed: S3 HS r3, L3 r3, L4 r2 and L4 r3, accepted by the owner on 2026-11-22. Every
    band is unchanged.
  - #1107's MPM half: on 232j's own build configuration (apt MKL, which reproduces its record bit for
    bit), the L4 r3 stop moves from s/h 0.75 to 1.02, then the DP stagnation stops it. L4 r3 stays
    a miss; its record and `L4_R3_MISS` now describe the stop at t = 74.
  - Review of record: the Fable critic (AMEND, applied). Results: `244_mpm_footing_track.md`.
- **2026-11-23** — WP-249 (#1143, MPM hardening before phase 7; not a §9 phase). #1095 not
  reproduced (6 runs at N = 1e5, 8 threads, on `c45af1407`, the crashing `9db5803f6`, and a
  debug-symbols build under a crash catcher on r2's cut path; one of these hit its 2 h timeout); no defect found on the cut path.
  #1095 stays open with a deterministic guard test that has no mutation evidence (owner,
  2026-11-23). #1110 narrowed: `mpm traction` is a grid-face, GIMP-only load; on S2 it gives
  0.108 (HS) and 0.033 (SANISAND) against 0.03, with no gated number changed. Done: #1103 item 2
  (restart pack v1) and #1106 items 2, 4, 5. Results: `249_mpm_hardening.md`.
- **2026-11-24** — WP-253 (#1147, MPM performance and #1097; not a §9 phase). Mode F's transfer
  loops thread on `ladrunoThreads`, bit-identical to 1 thread (node-centric gather); materials
  that are not Form-safe keep their serial calls. 3D `gimp` elastic 10⁵: S(8) = 5.00 (target 4.0).
  Miss for the owner: 2D DruckerPrager S(8) 1.27–1.31 against 1.4 (serial material, 61–65 % of
  the step). #1096/#1098 do not dominate; no #1095 crash. Regression check `mpm_bench/regress.py`.
  Results: `253_mpm_performance.md`.
- **2026-11-25** — WP-258 (#1153, thread-safe soil materials; not a §9 phase). W14 lifted:
  DruckerPrager, ManzariDafalias / LadrunoSANISAND (IntScheme 1, 2, 129, `-implex`) and
  LadrunoHS / HSSmall join the WP-107 allowlist (Update and Form), so mode F threads their
  particle material calls. Every threaded result is bit-identical to 1 thread, FE and mode F,
  at 2/4/8 threads, including shuffled orders. The WP-107 ManzariDafalias worker segfault was
  `opserr` → `PythonStream` → CPython from a thread with no Python thread state (fixed in
  `PythonStream.h`). Absorbs WP-239 (#1129). Results: `258_thread_safe_soil_materials.md`.
- **2026-12-14** — WP-301 (#1221, PR #1298; not a §9 phase). Mode F's database restart, with the
  contact rows and tallies: pack v6, the host sends its particle materials, D3's refusal and
  upgrade, a save before the first step. Amendments at §1 and §5.2; spec `tests/mpm_interface.md`
  §6.9; gates `tests/test_ladruno_mpm_modef_restart.py`; mutants `RSTFRESH`, `RSTNOTALLY`,
  `RSTNOROWS` (MPM codes 7-9).

---

## 14. Review logs

### 14.1 First review — 2026-09-25, Fable, of the ADR-98 draft. Not clean: one blocker, five majors.

The blocker was W1: OpenSees integrators discard nodal state written between steps, so the draft's
"orchestrate through the Nodes, works with any integrator" was false. The majors: Kratos-explicit has
no DOF set; a "shared grid" FE–MPM coupling is incoherent for deformable bodies; the differentiator
was overstated; WP-107 threads no soil model; the materialize/retire design omitted node churn and
recorder lifetimes. All verified by the author before acceptance; full table in the predecessor's §15.

### 14.2 Second review — 2026-11-13, Fable, of the general-driver brief. Not clean: two blockers, eight majors.

| # | Finding | Disposition here |
|---|---|---|
| F1 | **Blocker:** the hypo kernel's entry needs reference gradients and nodal displacements; a reset grid has neither; the lane is 3D-only | W8; §6 new incremental entry + oracle; plane strain is new work |
| F2 | **Blocker:** "regularization via `getCharacteristicLength`" — the channel is a global, no soil model reads it, the TIMs band scaling fails its own gates | W9; §1 non-goal; §6 no regularization at particles in v1 (W9's wording corrected in §14.3, M5) |
| F3 | the precedent is the fork's staggered driver, not `PFEMAnalysis`; registration is per interpreter | §5.1 command family (its scope and registration corrected in §14.3, M1 and m1) |
| F4 | the step order was wrong in four places (domain change, sub-stepping and retry, recorder timing, explicit commit/loads/Δt) | §5.2, §5.4 (completed in §14.3, M3 and M4) |
| F5 | the new integrator hook is unnecessary for Newmark/HHT/GA and ill-defined for the rest | §5.3 whitelist; hook dropped |
| F6 | "any NDMaterial" breaks on stage routing, process statics and the allowlist | §6 admitted-material table; W12, W14 (mechanism and stage path in §14.3, M6) |
| F7 | explicit FE + MPM coexistence unspecified | §1 non-goal for v1; free FE DOFs refused (§14.3, M4) |
| F8 | the 1108–1152 kPa footing anchor is a mesh-specific B-bar number on an ill-posed problem | §8 footing gated on the **non-associated** mild-cone control — the first fold mislabelled it "associated" (corrected in §14.3, B3) |
| F9 | the test suite was not a general-driver suite | §8 (gaps closed in §14.3, m8 and m9) |
| F10 | the A/F/C scores no longer meant anything | §0 baseline F + A; §9 M0b redefined |
| F11 | solve modes under-specified | §5.3 (quasi-static corrected in §14.3, M2) |
| F12 | brief §4 verified, with corrections (HS is young; the band work failed gates) | §4 asset rows |
| F13 | the GP layout is not a moving-particle format | W13; §7.3 (the apeGmsh side rewritten in §14.3, B1 and B2) |

**Author's verification before acceptance:** F1 (`LadrunoHypoKernel.h:43, :166-176`;
`OPS_LadrunoUP.cpp:512`), F2 (`Element.cpp:49-61`; consumer list; zero soil hits), F3
(`LadrunoStaggeredDriver.{h,cpp}`), F4 (`analyzeSubLevel` at
`DirectIntegrationAnalysis.cpp:177/280/293`; recorder order in `Domain::commit`), F5
(`firstStep = true` at `CentralDifferenceLadruno.cpp:362/523`), F6 (allowlist on `origin/ladruno`),
F8 (ADR-79 `:541`, `:581`, `:595-598`). All confirmed — and F8's label was still inverted in the
fold, which the third review caught.

### 14.3 Third review — 2026-11-13, Fable, of this document's first draft. Not clean: three blockers, ten majors, twelve minors.

Reviewed on fork `origin/ladruno` @ `aa6229bf9` and apeGmsh `origin/main` @ `7630ee636`; the
author re-verified on apeGmsh `cf2e06593`. The review's verdict: the fork-side architecture largely
survives; the apeGmsh half was written against a pre-October apeGmsh and had to be redone; the
footing gate had to be relabelled; opening the draft PR and the program issue is fine.

| # | Finding | Author's check | Disposition |
|---|---|---|---|
| B1 | **Blocker:** Contract 2 as a separate file contradicts apeGmsh ADRs 0122 / 0131 — `.ladruno` is the one results format | confirmed: both Accepted; `LadrunoRecorder.cpp:989` owns `FORMAT_VERSION` | §7.3: a particle group inside `.ladruno` |
| B2 | **Blocker:** the viewer targeted the frozen Qt viewers through ADR 0087, a chrome design system | confirmed: ADR 0112 D8, ADR 0116; `nodes.ts` `makeNodePoints` | §7.4(4): a three.js points layer under the new apeGmsh ADR; plan 232d re-scoped |
| B3 | **Blocker:** the footing gate was labelled "associated"; the numbers are the non-associated control, drifting 7.4 % | confirmed: ADR-79 `:560-566`, `:588-590`; ADR-95 `:41` | §8 relabelled; tolerance band at kickoff; build named; ADR-95's numbers separated; §14.2 F8 corrected |
| M1 | the staggered driver whitelists for clean retry, not re-seeding; it is transient-only | confirmed: `LadrunoStaggeredDriver.h:44-48`, `.cpp:152-172`; `OpenSeesCommands.cpp:4083-4092` | §4 quotes its scope; §5.3 justifies the whitelist on its own evidence |
| M2 | `StaticAnalysis` has no `analyzeStep` | confirmed: `StaticAnalysis.h:66`; no sub-levels in `StaticAnalysis.cpp` | W16; §5.1 `analyze(1, false)` + own flush; `VariableTransient` refused |
| M3 | "if they change the domain" re-creates W1 | confirmed: `DirectIntegrationAnalysis.cpp:207-217` | §5.3 unconditional `domainChange()`; test and mutant |
| M4 | the explicit step list was incomplete and partly wrong | confirmed: `Domain.cpp:2148`, `:2170`, `:2343-2345`; `DirectIntegrationAnalysis.cpp:184-186`, `:194`, `:273` | §5.2 ordered list; free FE DOFs refused; critical Δt; no Domain hook |
| M5 | W9's "no active element in explicit mode" is false | confirmed: `Element.cpp:131`; `Domain.cpp:493`; `LadrunoJ2.cpp:353-354`; `J2Plasticity.h:137-139` | W9 reworded; the engine zeroes the global per thread; v1 J2 is `LadrunoJ2` |
| M6 | "registers as a parameter target" had no mechanism; the v1 stage path was misnamed | confirmed: the element walks; `DruckerPrager.cpp:1045`, `:1063-1064` | **fix partly declined:** the proposed zero-node Domain element would exit the process at the first analysis (W15, `FE_Element.cpp:126-129`, found while verifying); the host is a `LoadPattern` instead; stage path `materialState` via `parameter … pattern` |
| M7 | `_quadrature.py` is not a seeding library; Keast's centroid weight is negative | confirmed: −0.013155… at the centroid; `_shape_functions.py:903` | §7.4(2): lattice first; positive-weight rules for Gauss-point seeding |
| M8 | the contracts were not specified enough to design before code | accepted | §7.2 field table; §7.3 cadence and precision |
| M9 | apeGmsh's protocol and sequencing were under-specified | confirmed: `FORK_PIN` `ladruno-v20261103`; ADR 0121 D4 — **proposed, direction ruled 2026-10-11**, not ratified as the review implied | §7.1 rules; the plan adds the release, the pin bump, the apeGmsh ADR gate and #1203 |
| M10 | apeGmsh ADR 0103 is the SANISAND deck contract, not a transfer bundle | confirmed | removed; the citation came from the uncommitted state-transfer draft, whose sibling pointer is stale |
| m1 | registration is one `LadrunoCommandTable.h` row feeding three engines | confirmed: `:101`; `tests/test_ladruno_command_registry.py` | §5.1 |
| m2 | caveats for mode-A re-pointing | confirmed: `Domain.cpp:2294-2423` | §5.3 element obligations |
| m3 | `LadrunoRecorder` keys on a topology fingerprint, not the stamp | confirmed: `LadrunoRecorder.cpp:664-694` | W4; the recorder quirk and plan rule 4 corrected |
| m4 | the integrator quirk partly duplicates WP-215's | confirmed | cross-referenced; WP-215's dangling "ADR 98" pointer fixed |
| m5 | the length quirk overlaps two LEGACY entries | confirmed | turned into a follow-up on `LEGACY-ops-theactiveelement-is-a-mutable-global` |
| m6 | sub-stepping only when `numSubLevels != 0` | confirmed: `:176` | W10 and the quirk |
| m7 | Instant Meshes: batch mode, point clouds, binding licence, float32, closure | confirmed: `main.cpp:148-150`; licence API null for the binding | §2, §7.5 |
| m8 | the explicit self-weight column needs damping | accepted | slice 1 adds local damping; the implicit column is P1 |
| m9 | §8 lacked general-driver tests | accepted | §8 rows added |
| m10 | WP-232 moves ADR-86 D2's "and B" without saying so | confirmed: `86_…report.md:500-501` | the lineage note; D7 |
| m11 | the `Agent` tool takes an effort parameter | confirmed in this session's tool schema | plan §0 corrected |
| m12 | nits: number reservation, the `COPYRIGHT` inference, the goal sentence | accepted | front matter, §2, §1 |

**Found by the author while verifying:** W15 (above); and a third number collision — on `ladruno`,
ADR-88 is the H5DRM higher-order-elements work (#778 / #800), while the state-transfer draft the
first version cited as "ADR-88" (and "ADR-88 D5") is uncommitted in the owner's main checkout. It is
now cited by file name. The review did not re-verify arXiv 2605.28525 or Sordo et al.; they come
from the predecessor's survey.

### 14.4 Fourth review — 2026-11-13, Fable, of #1074 @ `bc8b8f11c` (ADR, plan, skill). Not clean: two blockers, six majors, nine minors.

Read on fork `origin/ladruno` @ `0103c1017` and apeGmsh `origin/main` @ `963d8ac9d`. The verdict:
the architecture and the declined M6 fix survive (W15 confirmed; the `LoadPattern` host sound for
`wipe`, `applyLoad` and reset); #1074 can merge once findings 1–8 are fixed in the text. Every
finding was checked by the author before acceptance.

| # | Finding | Author's check | Disposition |
|---|---|---|---|
| 1 | **Blocker:** the "`-DLADRUNO_MUTATE_MPM=<n>`" mutation gate does not exist — the mechanism is a closed family list with ZERO / SCALE / IDENT modes; two of the five mutants could not go red | confirmed: `CMakeLists.txt:243-268`; `ladruno_mutation.yml` options; `Ladruno_scripts/mutation_gate.py`, `mutation_build.bat` | §8: a new `MPM` family through the existing mechanism; ZERO and SCALE defined; ordering hazards guarded by regression tests |
| 2 | **Blocker:** "`FORMAT_VERSION` 1 → 2" would make every new `.ladruno` unreadable by current apeGmsh | confirmed: `LadrunoRecorder.cpp:989-994` has `FORMAT_MINOR_VERSION`; apeGmsh `_versions.py:73-90`, `_ladruno.py:633-637`, `ladruno.ts:56`; fork `ladruno_format.py` | §7.3, §0, §9: a minor bump (1 → 2), the major stays 1; the running 232a worker corrected before it froze the contract |
| 3 | classic Tcl's `parameter … pattern` means only `pattern <tag> lambda` | confirmed: `TclParameterCommands.cpp:134-135`; the generic branch matches `loadPattern` (`:235`, `:248`) | spelled `loadPattern` everywhere |
| 4 | "three interpreter engines": the DL Tcl engine runs in no shipped binary | confirmed: `SRC/tcl/CMakeLists.txt:94` (`TclInterpreter.cpp` commented out); `build.bat:156` | §5.1, §8: registered in three, run in two |
| 5 | "Zone-A green" is unreachable as briefed: CI runs `pytest -m zone_a` on Ubuntu without h5py | confirmed: `ladruno.yml:287`; its pip line installs no h5py | fork checklist: the `zone_a` marker, h5py added to the CI install, the GCC / Linux build, and the other gates (`check_duplicate_defs.py`, ruff F811, `stamp_headers.py --check`) |
| 6 | "revert the particles' trial states and fail the step" is impossible: a refusal is seen after siblings committed, and `Domain::commit` aborts | confirmed: `Domain.cpp:2343-2355`; only `LadrunoConcrete3D`, `LadrunoHS` and `LadrunoSANISAND` declare refusals | W17; §5.2 step 6, §5.3, §5.4: a refusal aborts the run; mode A retries only pre-commit failures; the refusal test moves to P5 |
| 7 | the stale-length test and its mutant cannot go red: `LadrunoJ2` reads the global only under `-autoRegularization`, which the driver refuses | confirmed: `LadrunoJ2.cpp:352-356`; `dmgRegOn` private (`LadrunoJ2.h:128`) | test and mutant dropped; the guard stays a rule until the first admitted length consumer |
| 8 | the merge delegation contradicts AGENTS.md ("The owner merges; agents do not") and the plan's own rule 2 | confirmed | AGENTS.md carries the scoped exception (a program issue records the owner's delegation); the skill map and plan rule 2 aligned |
| m | the D4 verdict and handoff pack missing from the warrant; 232c's start vs §9's gate; the plan's front matter still naming a Fable orchestrator; "never edits `SRC/`" vs "takes it on the third round"; 232b's Voigt conventions; `mpm` in OpenSeesSP / MP and the object broker; "both analysis bridges" in slice 1; W4's other stage triggers; `LadrunoDamage.h` listed as a length reader | all confirmed (`87_…adr.md:146-153`; `LadrunoRecorder.cpp:664-694`; no `ops_TheActiveElement` in `LadrunoDamage.h`) | each fixed in the ADR, plan, skill or the LEGACY follow-up; 232b sent the convention (`tests/hypo_reference.py:15`) while running |
