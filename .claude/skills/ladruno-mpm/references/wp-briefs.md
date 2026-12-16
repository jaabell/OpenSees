# Dispatch briefs — one per work package

The orchestrator copies a brief, fills in the `<…>` fields, and dispatches it with the roster's
`model` and `effort` and `isolation: "worktree"`. Briefs for apeGmsh work (232d, 232e, R's pin
bump) are handed to apeGmsh's T coordinator instead (SKILL.md, "apeGmsh — only through its T
coordinator"). Until WP-232 merges, the skill, the ADR and the
plan exist only on `origin/wp/232-mpm-general-driver`: workers read them with
`git show <ref>:<path>`, where `<ref>` is that branch or, after the merge, `origin/ladruno`.

Every brief starts with the same header:

```text
You are a worker on the Ladruno MPM program (WP-232). Read, in order, from <ref>:
  .claude/skills/ladruno-mpm/SKILL.md            (the "Worker rules" section — binding)
  .claude/skills/ladruno-mpm/references/architecture.md
  .claude/skills/ladruno-mpm/references/fork-checklist.md   (fork WPs)
  Ladruno_implementation/232_ladruno_mpm_general_driver_adr.md  (§ named below)
Program issue: #<program>. Your PR: #<pr or "open it on your first push">.
Last handoff's Next: <paste>.
```

---

## 232a — the contracts and the apeGmsh ADR (opus · high)

```text
<header>  ADR sections: §7 (all), §4 rows "LadrunoRecorder and the .ladruno format", W13.
Goal: the two contracts as field-by-field schemas, fixture files each way, and the apeGmsh ADR
that admits them — so 232c (fork writer) and 232d (apeGmsh readers) can build in parallel.

Fork half — branch wp/232a-mpm-contracts from origin/ladruno:
  1. Ladruno_implementation/232a_mpm_contracts.md — Contract 1 (particle set) and Contract 2
     (the .ladruno particle group — an additive change: FORMAT_MINOR_VERSION 1 → 2,
     FORMAT_VERSION stays 1, because apeGmsh refuses any other major): every field with name, dtype, shape,
     units, required/optional, default, validation rule; versioning; id rules (stable, never
     reused, removal and addition); output cadence and field selection; precision (float64
     positions); chunking and compression; grid metadata. Read the format docs first:
     Ladruno_implementation/03_ladruno_recorder.md, 164_ladruno_recorder_write_path.md,
     165_ladruno_recorder_stage_semantics.md.
  2. tests/mpm_contract_fixtures.py (python3.12, h5py + numpy) writing two tiny fixtures:
     tests/data/mpm/particle_set_v1.h5 and tests/data/mpm/particles_v1m2.ladruno (a minimal
     .ladruno shell with INFO/FORMAT_VERSION = 1, FORMAT_MINOR_VERSION = 2 and the particle
     group; a few particles, a few outputs, one removal). Cover the fork's own format tooling:
     Ladruno_scripts/ladruno_recorder_tests/ladruno_format.py and make_synthetic.py.
  3. tests/test_mpm_contracts.py — a schema validator that accepts both fixtures and refuses
     each malformed variant (missing field, negative volume, reused id, wrong dtype).

apeGmsh half — a DRAFT ONLY, in the fork branch. You cannot write in the apeGmsh checkout; the
orchestrator hands the draft to apeGmsh's T coordinator, which lands it:
  4. Ladruno_implementation/232a_apegmsh_adr_draft.md — an apeGmsh ADR in apeGmsh's own format
     (read, read-only, from apeGmsh origin/main: .claude/skills/apegmsh-adr-docs/SKILL.md and two
     recent ADRs under architecture/decisions/), Status: Proposed, its number left as <next>.
     It decides: the particle-set placement (a FEMData stream in model.h5 with the
     compose-streams obligations, or a sidecar as an explicit exception to ADR 0112 D1); that
     results are the .ladruno particle group (ADRs 0122, 0131); the particle-cloud result
     ontology; the three.js points layer (ADRs 0112 D8, 0116); emit-time tag resolution
     (charter P4); deck-only staged runs (ADR 0121). Only apeGmsh's maintainer may accept it.

Done when: both schemas complete; fixtures generated and validated (pytest green); the apeGmsh ADR
draft complete; ledger gate clean. Report per the Worker rules.
```

## 232b — the numpy oracle (opus · high)

```text
<header>  ADR sections: §3, §5.2, §6, §8. Branch wp/232b-mpm-oracle from origin/ladruno.
Goal: an independent reference implementation of the explicit MPM step and of the incremental
hypo-kernel entry, and a frozen interface the C++ worker codes against.
Independence: read NOTHING under SRC/. Use the ADR, the literature, and numpy (python3.12).
Conventions: the hypo kernel's Voigt order {00, 11, 22, 01, 12, 20}, engineering shear in strain —
from tests/hypo_reference.py (test-side, allowed) and ADR-79 §3.

Push FIRST (the interface freeze — 232c waits on it):
  1. tests/mpm_interface.md — particle state layout; grid indexing; GIMP weights and gradients
     (1D/2D/3D); P2G and G2P formulas; the MUSL order (ADR §5.2 steps 3–7); the PIC/FLIP blend;
     the mass cutoff; local non-viscous damping; the critical-Δt estimate; the incremental kernel
     entry signature (Fn, F1) → (Δε in the unrotated frame, R1, J1); sign and Voigt conventions.
  2. tests/mpm_cases.txt — machine-readable cases with expected numbers (inputs, step count,
     tolerances), and tests/hypo_incremental_cases.txt for the kernel entry.
Then:
  3. tests/mpm_reference.py and tests/hypo_incremental_reference.py — the oracles.
  4. tests/test_mpm_reference.py — the oracle checked against closed forms: 1D vibrating bar
     (frequency; PIC vs FLIP dissipation), elastic self-weight column with local damping
     (σ = ρ0·g·(l0 − Y), Charlton et al. 2017), rigid translation and rotation of a stressed body
     (zero spurious stress), two-body elastic impact (momentum, energy), block on a frictional
     incline, critical Δt (stable just below the estimate), the cell-crossing meter (a number).

Done when: the interface and cases are pushed and the orchestrator has declared them frozen;
`python3.12 -m pytest tests/test_mpm_reference.py` green; every case reproducible from the
cases files alone. Report per the Worker rules.
```

## 232c — fork slice 1 (opus · high; never the agent that wrote 232b)

```text
<header>  ADR sections: §4, §5.1, §5.2, §5.4, §6, §8 (S1 rows), §9.
Branch wp/232c-mpm-explicit-slice from origin/ladruno (after 232b's freeze; rebase after 232b
merges). Read tests/mpm_interface.md and tests/mpm_cases.txt from 232b's branch; never
tests/mpm_reference.py.
Goal: slice 1 of the fork — the explicit engine, hosted as a LoadPattern, end to end from a
Contract-1 file to a .ladruno particle group, in all three interpreter engines.

Build (see fork-checklist.md for every registration and gate):
  - SRC/domain/pattern/ladrunoMPM/ — the host (LadrunoMPMPattern), the engine (grid, active
    nodes, GIMP, P2G/G2P, MUSL, PIC/FLIP, mass cutoff, local damping, critical Δt, grid planes,
    frictional wall), the particle store and its Contract-1 reader; wired like
    ladrunoPorousOverlay (its CMakeLists.txt and the add_subdirectory line).
  - The incremental entry in SRC/element/solidTransformation/LadrunoHypoKernel.h, plus
    tests/hypo_incremental_kernel_check.cpp against tests/hypo_incremental_cases.txt (the
    g++ header-check pattern of tests/hypo_kernel_check.cpp).
  - The `mpm` command: one LadrunoCommandTable.h row; no analysis bridge in slice 1 (mode F has no
    analysis); refused in OpenSeesSP / MP.
  - The .ladruno particle group writer (FORMAT_MINOR_VERSION 2; FORMAT_VERSION stays 1), matching
    232a's fixture layout, with ladruno_format.py and make_synthetic.py updated.
  - The stage path: `parameter <t> loadPattern <mpmTag> …` (classic Tcl's `pattern` keyword is
    only `pattern <tag> lambda`).
  - Admitted materials and loud refusals (architecture.md, "Materials"); a commit refusal aborts
    the run (W17).
  - Tests: tests/test_ladruno_mpm_*.py for every S1 row of ADR §8, marked zone_a, run in classic Tcl
    and Python; h5py added to Zone-A's pip line if a test needs it; code that builds with GCC.
  - The mutation gate: the MPM family through the existing mechanism (fork-checklist.md, "Tests").
  - Warrant package: manifest row (feature_class: loadpattern), implementations fragment,
    vanilla fragment for every upstream file touched, quirks learned, banner line, header
    stamps, the guide Ladruno_implementation/232_ladruno_mpm_guide.md, and the ADR-87 D4 handoff
    pack for the owner's out-of-family verdict.
Batch edits; ask the orchestrator for each build (all five targets) and each mutant build.

Done when: every S1 test green against 232b's cases in classic Tcl and Python; the MPM family's
ZERO and SCALE mutants red; all ci/ gates clean; Zone-A green on a dispatched run; ladrunoBuild
matches your head on both the exe and the pyd. Report per the Worker rules.
```

## 232d — apeGmsh seeding, readers and the points layer (opus · high; sonnet · medium for seeding plumbing)

```text
<header, apeGmsh repo>  ADR sections: §7. Starts only after the owner accepted the apeGmsh ADR.
Work in nmorabowen/apeGmsh from origin/main under its own rules; load its skills first:
`apegmsh` (usage), `apegmsh-viewer-results`, `apegmsh-viewers-change`,
`apegmsh-viewers-visual-check`, and `apegmsh-adr-docs` if you touch docs.
Build against 232a's fixtures (tests/data/mpm/ in the fork), not against a fork build.
  1. Lattice seeding: n particles per cell per axis inside each body (Gmsh inside test or the
     body's mesh); positive volumes; GIMP half-lengths cell/(2n); a particles-per-cell
     uniformity report; plane-strain thickness. Write Contract 1 at emit, with material tags
     resolved from labels by the emitter. No Gauss-point seeding in this WP.
  2. The .ladruno particle reader in src/apeGmsh/results/readers/_ladruno.py and a TypeScript
     reader beside apeGmshViewer/src/reader/ladruno*.ts.
  3. A THREE.Points layer with per-output position buffers, coloured by stress or state, after
     apeGmshViewer/src/renderer/nodes.ts (makeNodePoints); the visual check with evidence.

Done when: the fixture .ladruno loads and animates in apeGmshViewer; seeding writes a valid
Contract-1 file and its uniformity report; apeGmsh CI green; the visual check posted; the card on
board #1203 updated. Report per the Worker rules.
```

## R — the fork release and the pin (the owner, with the orchestrator)

Not a worker brief. After 232c merges: follow the release recipe in `Ladruno_scripts/README.md`
(build and verify, then tag; the workflow makes the release; publish the installer). Then an
apeGmsh PR bumps `FORK_PIN` — `tag`, `sha`, `repo` and `asset`, all four together — and apeGmsh's
`live-fork` lane must go green on the new pin.

## 232e — the apeGmsh bridge (sonnet · medium)

```text
<header, apeGmsh repo>  ADR sections: §7.1, §7.4(5). Starts only after R.
Load `apegmsh-bridge-feature` and follow its checklist: typed primitives for the `mpm`
commands; the `ladruno_fork` marker on every test; a row in
docs/concepts/backend-capabilities.md; capability probes that return None when inconclusive;
staged MPM runs deck-only (live runs are flat only); the particle file path brace-quoted in
emitted Tcl; the emitter writes Contract 1's material column (charter P4).

Done when: apeGmsh CI and the live-fork lane green on the pinned release; a deck emitted by
apeGmsh runs a slice-1 case end to end and its .ladruno opens in apeGmshViewer. Report per the
Worker rules.
```

## 232f and later

Each phase of ADR §9 is started with `/ladruno-mpm 232f` (and so on). The orchestrator writes its
brief at kickoff, appends it here in the same PR, and re-decides model and effort; phase 1
(implicit through mode A) also follows `.claude/skills/ladruno-new-element/SKILL.md` for the
particle element.

## 232f — phase 1: implicit dynamic and quasi-static through mode A

Kickoff 2026-11-14 (orchestrator, Opus 5.5). Branch `wp/232f-mpm-implicit-mode-a`, one draft PR
for the WP. Two workers, run as the 232b / 232c pair was: the verification worker never reads the
mode-A C++, and the C++ worker never reads the verification worker's reference scripts — only its
cases file.

**Model and effort, re-decided at kickoff.** C++ worker: opus · high (the roster's fork C++ row;
the WP is new element and driver numerics, not a re-plumb). Verification worker: opus · high, a
different agent (the roster's oracle row: its references are the WP's warrant). Ready-flip critic:
fable · high (the authors are Opus). `/code-review high`. No out-of-family verdict is pre-booked:
232c's was waived by the owner (#1075, 2026-11-14); ask the owner at ready-flip.

**Pre-registered gates** (fixed here, before any mode-A number exists; a band is never widened
after a run — a miss is reported as a miss, with its diagnosis):

| Row (ADR §8, P1) | Gate |
|---|---|
| large-deflection cantilever, quasi-static (gravity ramp) | tip deflection within 5 % of the reference at the finest of three resolutions; error non-increasing across them |
| large-deflection cantilever, transient (Newmark) | first-peak tip deflection and first period within 5 % of the transient reference |
| non-associated mild-cone footing (φ_ps = 27.47°, plane strain, exact q₀·N_q = 138.9 kPa) | the peak / plateau at the finest of three resolutions (cells across B × particles per cell) within [0.90, 1.10] × 138.9 kPa; all three reported. FE's own monotone sequence 1.0020 / 0.9517 / 0.9260 (ADR-79) is context, not the gate **Outcome (2026-11-15):** unreachable at r3 even by the fork's FE (B-bar 0.882x, locked 1.114x); recorded as a strict xfail, and the owner chose to redesign the gate before phase 4 (ADR 232, amendment after the §8 table). **Redesigned at 232j kickoff (2026-11-17): row L4 of "232j".** |
| elastic column under self-weight, implicit quasi-static | the slice-1 small-compression case's closed form σ = ρ₀g(l₀ − Y) at its frozen tolerance (`tests/mpm_cases.txt`, Amendment 4; the 20 % case stays an XFAIL — quirk `WP-232b-ugimp-fixed-domains-…`) |
| plate with a hole, stated d/W | peak σ_θθ / σ_net within 5 % of Howland's factor at that d/W |
| 1D vibrating bar, implicit (Newmark average acceleration, small Δt) | frequency within 1 % of closed form — the transient re-seed (W1) leg |
| failed-step retry | a step that fails before commit is cut and retried; G2P count = accepted steps; final kinematics equal (rel 1e-12) to a run that used the cut Δt from the start |
| no-cell-crossing re-seed | a step in which no particle changes cell equals the re-seeded reference (rel 1e-12); a debug switch that skips the unconditional `domainChange()` on such a step gives a measurably different (wrong) answer |
| recorder synchrony | particle-group positions and stresses of every output come from the same accepted step |
| restart (database) | save at step n, restore, continue to N: particle state equal (rel 1e-10) to the uninterrupted run, in both shipped engines |
| refusals | non-whitelisted integrator, `LadrunoHHT`, `LadrunoGeneralizedAlpha`, `VariableTransient`, arc-length, displacement control on a grid node — each loud, none a wrong answer |

### 232f-V — verification references (opus · high; never reads the mode-A C++)

```text
<header>  ADR sections: §5.3, §5.4, §8 (the P1 rows), §9 phase 1. Your PR: #<pr>.
Branch: work detached on origin/wp/232f-mpm-implicit-mode-a; commit; `git pull --rebase origin
wp/232f-mpm-implicit-mode-a`; `git push origin HEAD:wp/232f-mpm-implicit-mode-a`. Another worker
pushes C++ to the same branch; you touch only the files below.
Independence: read nothing under SRC/domain/pattern/ladrunoMPM/ and no new mode-A element source.
You MAY read and run the fork's FE elements and the shipped explicit `mpm` engine (its guide:
Ladruno_implementation/232_ladruno_mpm_guide.md) — they are different code paths.
Goal: the expected numbers that gate 232f, each from a reference that is not self-referential
(closed form, an independent numpy solve, or cross-code / a different fork code path), with the
model-form gap between reference and MPM stated.
Deliver:
  1. tests/mpm_implicit_cases.txt — machine-readable, in the style of tests/mpm_cases.txt: per
     case the geometry, material, loading, grid (h, cells, basis), particles per cell, step count
     and Δt, the observable and the expected value, and the pre-registered tolerance copied from
     the gate table in .claude/skills/ladruno-mpm/references/wp-briefs.md ("232f"). Never widen
     a band; if one is physically unreachable, say why in your report — the orchestrator decides.
     Cases: cantilever QS and transient (three resolutions), the mild-cone footing (three
     resolutions; rough rigid footing as a prescribed-velocity grid condition — not a
     DisplacementControl integrator on a grid node, which ADR §5.3 forbids), the self-weight
     column (implicit QS leg of the slice-1 small-compression case), plate with a hole (state
     d/W; the particle set written as a Contract-1 file via tests/mpm_contracts.py), and the 1D
     vibrating bar under Newmark average acceleration.
  2. tests/mpm_implicit_reference.py — the scripts that produced every expected number: e.g. an
     elastica / beam ODE solve in numpy for the cantilever plus a fork FE run (2D plane strain or
     a 3D slab; say which element and why its kinematics are comparable to the hypo kernel at
     these strains), Prandtl–Reissner N_q for the footing with the ADR-79 FE sequence as context,
     Howland's factor at your d/W (cite the table you used), the bar's closed-form frequency.
  3. tests/test_mpm_implicit_reference.py — checks the references themselves (closed forms
     reproduced, ODE converged, FE run converged in its own mesh) — never against MPM.
Every FE number names the build hash (`ladrunoBuild`), the deck, the output path and the date.
python3.12; ruff F811 clean; the fork-checklist gates before every push.
Done when: the cases file covers every row above with a reference and a tolerance; your reference
test is green; reproducible from the cases file alone. Report per the Worker rules.
```

### 232f-C — mode A in C++ (opus · high; a different agent from 232f-V)

```text
<header>  ADR sections: §4 (assets, W1–W17), §5.1, §5.3, §5.4, §6, §8 (P1 rows), §9 phase 1.
Also follow .claude/skills/ladruno-new-element/SKILL.md for the particle element. Your PR: #<pr>.
Branch: as 232f-V (detached on origin/wp/232f-mpm-implicit-mode-a, rebase, push HEAD to it).
Read tests/mpm_implicit_cases.txt when it lands; never tests/mpm_implicit_reference.py.

ROUND 1 — stop and report after it (the interface freeze; the orchestrator reviews it):
  tests/mpm_implicit_interface.md, at most ~3 pages, deciding with code anchors quoted:
  - the particle element (provisional LadrunoMPMPoint): state, nodes = the support of its cell
    (GIMP support spans neighbours), in-place re-pointing and how it refetches Node*;
    getResistingForce / getTangentStiff with the hypo-kernel entry (frozen positions, F_trial
    from grid increments, the geometric term), mass model (one, per the element guide), Rayleigh;
  - grid nodes as Domain nodes: lifetime, tag scheme (never reuse a retired tag, W5), and the
    empty-support treatment for phase 1 (excluded or ghost-regularized: pick one, keep it
    switchable for M0b, and say what it changes in the answer);
  - the per-step sequence: P2G of committed disp (zero), vel, accel onto Domain nodes; the
    unconditional C++ Domain::domainChange() (never the user command, W4); analyzeStep(dt)
    (W10) / StaticAnalysis::analyze(1,false) + flushRecorders (W16); G2P in commitState (W11,
    must not fail); the driver's cut-and-retry with nothing to undo; W17 abort;
  - integrator whitelist by getClassTag (Newmark, HHT, GeneralizedAlpha); VariableTransient by
    dynamic_cast; LadrunoHHT / LadrunoGeneralizedAlpha refused; two bridges for classic Tcl and
    Python as LadrunoStaggeredAnalyze has;
  - the command surface added to `mpm` (mode selection, prescribed-velocity grid conditions with
    a reaction observable for the footing, `mpm analyze` in mode A, any `info` counters the tests
    need — e.g. a G2P count — and the debug switch for the re-seed test);
  - restart: what the element and the host serialize, broker entries, and lifting the slice-1
    database refusal in mode A only;
  - mutation: the MPM family's ZERO / SCALE hooks reaching the mode-A internal force and G2P.

ROUND 2 — on the orchestrator's "frozen":
  Implement, batching edits; ask the orchestrator for each build (all five targets) and each
  mutant build — never start build.bat yourself. Tests tests/test_ladruno_mpm_implicit_*.py
  (zone_a), classic Tcl and Python, reading tests/mpm_implicit_cases.txt; GCC-clean code.
  Registrations per fork-checklist.md and the element guide (classTag, broker, both element
  dispatch sites if the element is user-creatable, manifest row feature_class element, ledger
  fragments WP-232-mpm-implicit-mode-a.md, vanilla rows + `// Ladruno` markers, banner, stamps).
  Update the guide Ladruno_implementation/232_ladruno_mpm_guide.md with mode A.
Done when: every row of the 232f gate table green (or a reported miss with diagnosis, never a
widened band); MPM ZERO and SCALE mutants red on a mode-A oracle; ci/ gates clean; Zone-A green on
a dispatched run; ladrunoBuild matches your head on the exe and the pyd. Report per the Worker
rules.
```

## 232g — phase 2: the M0b measurements

Kickoff 2026-11-15 (orchestrator, Opus 5.5 — the program's orchestrator session). The roster's
"max when declaring M0b" is met by a Fable critic pass at max that checks the application of the
table below before the ADR amendment is written. Branch `wp/232g-mpm-m0b-measurements`, one draft
PR for the WP, one worker. Done when the four measurements are recorded and the mode-C decision is
written into the ADR as an amendment.

**Model and effort, re-decided at kickoff.** Worker: opus · medium. The roster's harness row is
sonnet · medium, but this harness must design 3D mode-A models that converge at 10⁵ particles and
add profiler scopes in `SRC/` (one vanilla file); the rules it serves are fixed here, so medium.
Ready-flip critic: fable · high (the author is Opus), briefed with the data and the pre-registered
table, not with the orchestrator's reading. `/code-review medium`. No out-of-family verdict is
pre-booked (measurement and instrumentation, no new numerics); ask the owner at ready-flip.

**Pinned conditions** (every number carries them): one build, its `ladrunoBuild` printed by the
harness from the binary it runs; machine i7-13700KF (8 P + 8 E cores), 64 GB; Python 3.12;
`MKL_NUM_THREADS` and `OMP_NUM_THREADS` stated per run (implicit: 8; explicit: 1, plus one row at
the default); no build or other heavy job on the machine during a timed run (the orchestrator
launches them); median of 3 repeats with the spread; warm-up steps excluded and stated.

**Definitions.**
- *Rebuild* t_rb: everything a mode-A step spends because the Domain changed — the host's
  preparation (P2G, grid-node churn, re-pointing, SP rebuild, the `domainChange()` raise), the
  analysis's `domainChanged()` (handler, numberer, `setSize` and graph), and every `soe.symbolic`
  that the structure change triggers. Symbolic analysis counts as rebuild: a fixed-structure scheme
  (mode C) would reuse it.
- *Newton iteration* t_it: formTangent + linearSolve numeric (factor + solve) + formUnbalance +
  update + convTest, per iteration, without the symbolic phase.
- R = t_rb / t_it; k = Newton iterations per accepted step; f = t_rb / (wall time of the step).

**Pre-registered decisions** (fixed here, before any M0b number exists; a threshold is never moved
after a run — an outcome that fits no row is reported as such and goes to the owner):

| # | Measurement | Decides | Rule |
|---|---|---|---|
| M1 | t_rb, t_it, R, k, f at N = 10³, 10⁴, 10⁵ particle-elements, 3D; quasi-static (LoadControl) and transient (Newmark); elastic and Drucker–Prager; PARDISO and UmfPack; each empty-node treatment | **whether mode C is ever needed** | Read on the default (PARDISO, `renormalize` 5e-2) at every N, taking the worst of QS / transient and elastic / DP. **C-closed:** f ≤ 0.25 and R ≤ 1 at every N, and R does not grow with N (log-log slope of R against N ≤ 0.1) → C moves from deferred to rejected for implicit, reopened only by a new measurement in phase 11 (parallel). **C-cheaper-first:** f > 0.25, but the largest rebuild sub-phase is avoidable without C (numbering, `setSize` / graph or symbolic analysis on a step whose connectivity did not change — `mpm info connectivityChanges` — or host bookkeeping) → C is not needed; a targeted rebuild optimisation is filed as its own issue. **C-needed:** f > 0.5 at N = 10⁵ and symbolic analysis of a changed graph is ≥ 50 % of t_rb → C is scheduled and the owner places it in §9. **C-deferred:** anything else → C stays deferred, the numbers are recorded, revisit at phase 11. UmfPack decides nothing alone: if it falls in a worse row than PARDISO, the guide recommends PARDISO for mode A. |
| M1-t | the three empty-node treatments (`renormalize` 5e-2 default, `exclude`, `ghost`), same models | whether the default treatment changes | `exclude` anchors free surfaces (232f study): cost only, never a candidate. `ghost` replaces the default only if its answer is within 0.5 % of `renormalize`'s (the case's tip or settlement observable) **and** it is ≥ 25 % cheaper per step at every N → proposed as an amendment for the owner. Otherwise the default stands. |
| M2 | explicit (mode F) throughput in particle-steps per second at N = 10³, 10⁴, 10⁵, 3D, `ElasticIsotropic` → `DruckerPrager` → `LadrunoJ2`, threads 1 (and the default for elastic); the material update's share of the step | baselines; **cannot reopen C** (F owns explicit, ADR §5.5) | SANISAND is not admitted at particles in v1 (`LadrunoMPMPattern.cpp:375-382`), so its row is *projected*: its per-call cost from a non-MPM single-point driver, composed with F's measured non-material cost per particle. The composition is validated on DP, measured both ways: if the DP projection misses the DP measurement by > 25 %, the SANISAND row is reported as unreliable. If F's non-material share exceeds 70 % for elastic at 10⁵ on one thread, a performance issue on F's transfer loops is filed. The SANISAND / DP cost ratio is recorded for phase 5. |
| M3 | memory per particle-element: the slope of private bytes against N (10⁴ → 10⁵) after the first step, mode A and mode F, elastic and DP, with what holds it (element, material copy, `FE_Element` and its matrices, grid share) | the memory side of C | Mode A ≤ 8 kB per particle-element → no memory case for C. > 32 kB → a memory case for C at 10⁶ particles (> 32 GB) — unless one storage item that is ≥ 50 % of it is removable without C (per-element dense matrices that a shared scratch would replace), which is then filed as its own issue instead. Between → recorded, revisit at phase 11. |
| M4 | the 232f data owed: Newton iterations per step on the cantilever QS case (`tests/mpm_implicit_cases.txt`, r1–r3); the tip deflection at `massCutoff` 1e-6 and 1e-10 against 5e-2, under `renormalize` (a divergence and its step are data); formTangent's share of t_it | whether 5e-2 biases the answer; the declined 232f review item 15 | Data, not a gate. If `renormalize` converges at 1e-6 or 1e-10 at all three resolutions and its tip differs from 5e-2's by more than the 232f gate tolerance (5 %), the default is biased → an issue for the owner; otherwise the default stands. If formTangent is > 30 % of t_it at 10⁵, item 15 (the tangent B-build cleanup) is filed as an issue. |

**Then** the orchestrator applies the table, a Fable critic at max checks the application, and the
ADR gets "Amendment (232g, <date>) — M0b result" at §5.5 and an implementation-log line.

```text
<header>  ADR sections: §5.3 (and its 232f amendments), §5.5, §8 (mutation note), §9 phase 2.
Your PR: #<pr>. Branch: work detached on origin/wp/232g-mpm-m0b-measurements; commit; `git pull
--rebase origin wp/232g-mpm-m0b-measurements`; `git push origin HEAD:wp/232g-mpm-m0b-measurements`.
Read the "232g" section of .claude/skills/ladruno-mpm/references/wp-briefs.md first: its
definitions and pre-registered table bind you. You never apply the table: you produce the numbers
and the orchestrator decides.
Goal: a harness that produces every number in that table, reproducibly, from one build.

ROUND 1 (stop and report after it; the orchestrator builds, then reviews a 10^3 smoke run):
  1. Instrumentation, profiler scopes only. No behaviour change: OPS_PROFILE_SCOPE is a no-op
     when the profiler is off; quote SRC/utility/profiler/ProfilerMacros.h:77 in the PR.
     - SRC/analysis/analysis/StaticAnalysis.cpp: a "domainChanged" scope around the call in
       analyze() and dc.* scopes inside domainChanged(), mirroring DirectIntegrationAnalysis.cpp
       (:212, :433-461). A vanilla file: `// Ladruno WP-232g` markers and a row in
       Ladruno_implementation/ledger/vanilla/WP-232g-mpm-m0b-measurements.md.
     - SRC/domain/pattern/ladrunoMPM/LadrunoMPMImplicit.cpp: "mpm.a.prepare" with children for
       P2G, grid-node churn, re-pointing and the SP rebuild; "mpm.a.g2p" in the batched G2P.
     - Mode F (LadrunoMPMPattern.cpp:653-714) has "mpm.advance": add "mpm.f.material" around
       the particle material update so M2's share is measured, not inferred (if that loop is
       threaded, say how you measured the share instead). Check that the profiler's per-thread
       trees neither double-count nor drop threaded scopes.
  2. Ladruno_scripts/mpm_m0b/: the harness (python3.12, opensees.pyd, following
     tests/ladruno_mpm_implicit_harness.py's conventions): m1_rebuild.py, m2_explicit.py,
     m3_memory.py, m4_cantilever.py and run_all.py, each writing JSON under
     Ladruno_scripts/mpm_m0b/results/ with ladrunoBuild, the pinned conditions, the model
     parameters, raw per-step profiler totals, and the derived quantities exactly as the brief
     defines them. Memory through ctypes GetProcessMemoryInfo (psutil is not installed; h5py
     is). Every run in a fresh process.
     Models: 3D cases that converge at 10^3-10^5 particle-elements and cross cells during the
     timed steps (report connectivityChanges per step), e.g. a soft block under a gravity ramp
     or a 3D extrusion of the 232f cantilever, plus a DP variant that yields. M2: a 3D granular
     column collapse (DP yields) and its elastic and J2 twins. The SANISAND per-call driver is
     the same driver for ElasticIsotropic, DP and SANISAND (the composition is validated on DP).
     State every choice and its reason in a README.
  3. `--smoke` runs N = 10^3 with one repeat in under 2 minutes per script. You cannot run it
     before the orchestrator's build.
  Report: worktree path and head sha; files; the cases and why; anything in the table you think
  cannot be measured as defined (say why, and propose the closest measurable quantity: the
  orchestrator decides).

ROUND 2 (after the build and the smoke review): fix what the smoke showed. The orchestrator
launches the full runs (WMI, logged) and gives you the results directory. You write
Ladruno_implementation/232g_mpm_m0b_measurements.md: method, pinned conditions, one table per
measurement with every number, the sub-phase breakdown of t_rb, the scaling fits, and an
"Applying the pre-registered table" section stating which row each measurement falls in,
labelled as your proposal (the orchestrator's application is the decision).
Never start build.bat or a full run yourself. Ledger: an implementations fragment for the
harness (status shipped, no class tags), the vanilla fragment, a quirk entry for anything
learned. python3.12; ruff F811 clean; the fork-checklist gates before every push. Report per the
Worker rules.
```

## 232i — phase 3: the B-spline basis and the manufactured-solution orders

Kickoff 2026-11-16 (orchestrator, Opus 5.5 — the program's orchestrator session, per #1075).
Branch `wp/232i-mpm-bspline-mms`, one draft PR for the WP, one C++ worker. Base `ladruno` at
`6ee968060` (release `ladruno-v20261116`). ADR §8 row "method of manufactured solutions — spatial
convergence order per basis" (P3) and §9 phase 3. Done when the gate table below is green (or a
reported miss with its diagnosis, never a widened band), the warrant package is in the PR, and the
ADR carries "Amendment (232i, <date>)" recording the basis, its boundary treatment and the
contract decision.

**Model and effort, re-decided at kickoff.** C++ worker: opus · high (the roster's fork C++ row: a
new basis in both modes, a boundary treatment, a per-particle body-force path, and its MMS
harness). No separate verification worker: a manufactured solution is its own oracle (a wrong
body force or a wrong reading of the kernel shows up as an order collapse, not as agreement), and
the MMS derivation is checked by an independent finite-difference residual test (below). Ready-flip
critic: fable · high (the author is Opus), briefed with the diff, this section and the ADR rows —
not with the orchestrator's reading. `/code-review high`. No out-of-family verdict is pre-booked
(232c's and 232f's were waived); ask the owner at ready-flip.

**Decisions fixed at kickoff** (the worker may object in its Round-1 report; the orchestrator
decides):

- **K1 — degrees.** Quadratic (`bspline2`) is required; cubic (`bspline3`) is in scope only if it
  falls out of the same code path (a degree parameter; `AxisSupport` already holds 4 nodes per
  axis). Cubic never delays the quadratic gate.
- **K2 — Contract 1 is not changed in 232i.** Its §1.7 makes any new allowed `BASIS` value a
  `FORMAT_VERSION` bump, which is apeGmsh work through T. A B-spline grid is chosen on the deck
  only (`mpm grid … -basis bspline2`); `mpm particles -file` into a B-spline grid is refused loudly
  (the file's `GRID/BASIS` differs from the deck's). Contract 1 v2 is filed as a follow-up for T.
- **K3 — Contract 2** (the `.ladruno` particle group writes `GRID/BASIS`): the orchestrator asks T
  at kickoff whether apeGmsh's merged particle reader refuses an unknown `BASIS` value. The worker
  implements whichever the orchestrator relays before Round 2 (write the new value and amend
  `232a_mpm_contracts.md` §2, or hold the value behind a contract amendment T schedules).
  **Answered by T, 2026-11-16 (apeGmsh main `df1869079`):** write the new value and amend
  Contract 2 §2 in this PR, listing the exact allowed values. Until apeGmsh releases a reader
  that takes the merged contract text, the TypeScript viewer refuses `"bspline2"` by name
  (`ladrunoParticles.ts` `readGrid`, C2-GRID). The Python reader passes the value through and
  nothing reads it. Neither shows wrong values. Holding the value back would make the file lie
  about its grid. Contract 1 v2, the reader change and the bridge's `-basis` value are
  nmorabowen/apeGmsh#3013.
- **K4 — the boundary treatment is the Round-1 decision.** Today a face's `fix`/`wall` zeroes the
  face nodes and the ghost layer alike (interface A5). That keeps linear reproduction for GIMP
  (its support near a face never reaches the ghost layer), but not for a uniform quadratic
  B-spline, whose support does: zeroed ghosts leave an O(h) boundary layer. Candidates: mirrored
  ghost values (odd for a fixed component, even for a free one), a boundary-modified
  (open-knot / clamped) basis at the grid-box faces (Steffen, Kirby & Berzins 2008; Gan et al.
  2018), or the A5 zeroing kept and its order loss reported. The choice must work in mode F and in
  mode A (where a mirrored ghost is an MP constraint with factor −1 under the user's handler — say
  whether that is admissible, or why a modified basis avoids it). Literature only: no GPL / LGPL /
  unlicensed source (Worker rule 5).

**Pre-registered gates** (fixed here, before any B-spline number exists; a band is never widened
after a run — a miss is reported as a miss, with its diagnosis).

The manufactured solution, after Wallstedt & Guilkey (2008): unit square (unit cube for the 3D
row), `u_i(X, t) = A sin(2π X_i) sin(c π t)` for each axis i, rollers on every face (the normal
component fixed; F stays diagonal, so there is no rotation, no shear stress and no shear
traction), `ElasticIsotropic` through the hypo kernel. The body force is
`b = a − (1/ρ₀) ∇_X · P` with the stress the kernel actually integrates (quote the kernel's strain
measure and the stress it returns from the interface documents before deriving; for a coaxial
stretch the Hughes–Winget increments sum to the logarithmic strain up to O(Δt²)). Error
`e = RMS_p |u_p − u(X_p, t_end)| / A` over all particles at `t_end` = one period. Order `p` =
least-squares slope of `log e` against `log h` over the three finest rungs. Ladder
`1/h = 8, 16, 32, 64` (add 128 if a run costs under 10 min); two particles per cell per axis (a
3×3 leg reported). Explicit Δt fixed across the ladder at ≤ 0.1 × the finest rung's critical Δt;
**validity check:** halving Δt at the finest rung changes `e` by < 5 % — if not, Δt is reduced
until it holds (a validity condition on the evidence, not a band). FLIP with α = 1 for the gated
legs (PIC reported).

| Row | Gate |
|---|---|
| G1 basis properties, each new basis, 2D and 3D | at ≥ 10⁴ random admissible positions, including every position within 2h of each face, after the K4 treatment: `S ≥ 0`; partition of unity `\|Σ S − 1\| ≤ 1e-13`; `\|Σ ∇S\| ≤ 1e-11 / h`; linear reproduction `\|Σ S xᵢ − x_p\| ≤ 1e-12 h` and `\|Σ xᵢ ⊗ ∇S − I\| ≤ 1e-11`; the 1D cardinal values in the interior (quadratic: `S(0) = 3/4`, `S(±h/2) = 1/2` and `1/8`; cubic: `S(0) = 2/3`, `S(±h) = 1/6`) to 1e-14; C¹ continuity across knots by a finite-difference sweep of `dS` (max jump ≤ 1e-8 / h). In the g++ core check and through `mpm debug shape`. |
| G2 MMS, mode F, 2D plane strain, small amplitude (max \|F_ii − 1\| = 1e-3) | `bspline2`: p ≥ 1.8 and `e` non-increasing along the whole ladder |
| G3 MMS, mode F, 2D plane strain, large amplitude (max \|F_ii − 1\| = 0.1; particles cross cells at the finest rungs — report crossings per rung) | `bspline2`: p ≥ 1.5 and `e` non-increasing |
| G4 MMS, mode A, quasi-static, 2D, small amplitude (`u(X, λ) = λ A sin(2π X_i)`, λ ramped in ≥ 4 load steps, body force updated per step) | `bspline2`: p ≥ 1.8 and `e` non-increasing |
| G5 cubic, if delivered (K1) | G2–G4 at the same thresholds for `bspline3` |
| G6 mutation | the MPM family's ZERO and SCALE mutants each turn G2 (or G3) red |
| G7 contracts and refusals | `-basis bspline2` round-trips through `mpm info summary`, the `.ladruno` output (per K3) and the database restart in mode A; `mpm particles -file` into a B-spline grid refused (K2); an inadmissible particle refused as today |
| G1-K4 (added at the freeze, before any number) | folded `S′` within 2h of each `fix` face at the G1 tolerances: odd component `Σ S′ (x_ι − x_face)_n = (x_p − x_face)_n`; even component `Σ S′ = 1` and `Σ S′ x_t = x_{p,t}`; `S′ ≥ 0` |
| G8 images (added at the freeze) | mode F, `bspline2`: a body symmetric about an interior grid plane, run on the full grid, against its half on a grid whose face is that plane with a roller (`fix`, images): particle positions and stresses equal to rel 1e-10 after ≥ 100 steps, at small and large amplitude |
| R1 reported, not gated | G2 and G3 for `gimp` and `linear` (literature expectation: GIMP near 2 at small amplitude; linear erratic once particles cross cells) — a GIMP small-amplitude order below 1.5 is filed as an issue against shipped code; PIC legs; the 3×3 leg; the 3D small-amplitude MMS at `1/h = 4, 8, 16`; mode A transient (Newmark average acceleration) MMS; the slice-1 self-weight column at both compressions (the 20 % case is the uGIMP XFAIL) per basis at three resolutions; the cell-crossing meter (S1 row) per basis, as a number |

**Freeze (2026-11-16, orchestrator, on `tests/mpm_bspline_interface.md` @ `b25586c8b`).**
Frozen as B1–B12 with the following conditions:
- K4 = mirrored ghosts by images on `fix` faces of B-spline grids (B5). `wall` stays A5 and is
  first order there, documented.
- Amendments 1 (`mpm info basis`), 2 (G1-K4 above) and 4 (cubic in both modes) are accepted.
- Amendment 3: the gate keeps `e` at one period. `e(T/4)` and `max_t e(t)` are reported, not
  gated.
- **F1 — K3 per T:** write `bspline2` and `bspline3`. Amend C2-GRID in `232a_mpm_contracts.md` §2
  to list exactly `gimp | linear | bspline2 | bspline3`, with no minor bump, and say that a reader
  older than the amendment refuses the value by name (the safe outcome). Split `check_grid`'s value
  set per contract. G7's `.ladruno` leg is a round trip.
- **F2 — memory:** raising `MAX_DOF` must not grow per-element storage for `gimp`, `linear` or
  `bspline2`. Size by the actual support, or keep cubic on its own pool. Report bytes per
  particle-element at 10⁴ (the M0b M3 method) before and after: growth over 5 % for GIMP is a
  defect.
- **F3 — unchanged answers:** B8's per-component path must reproduce GIMP and linear bit for bit.
  The whole existing MPM suite (slice 1, the 232f gates, contracts, lifecycle, the g++ core check)
  passes unchanged, with the counts in the report.
- **F4 — G8**, the images-against-full-domain equality, is required.

**Critic round (2026-11-16, Fable · high, verdict AMEND at `da23a1fed`; each finding verified
in-tree by the orchestrator).** These are added before the final warrant run. No band changes.
- **A1 (major, a defect).** A face-layer node of a `fix` face is its own image, so its mass is
  one-sided. The active-node cutoff (`LadrunoMPMImplicit.cpp:554-561`; `LadrunoMPMCore.h:683-685`
  and `:749-752`) then drops in the half model a node the full model keeps. The critic's probe:
  3-14 % stress difference in 2D and 9.6 % in a 3D octant at mode A's default cutoff; up to 53 %
  in mode F at `massCutoff 0.05`. Fix: on B-spline grids the cutoff tests the face-layer node's
  mass times 2^k, where k is the number of `fix` faces through the node. **G8 gains two legs:**
  G8-A (mode A, Newmark, default `renormalize` 5e-2) and G8-F-cut (mode F at `massCutoff 0.05`),
  each with a body reaching a free surface near the face. The equality bar is unchanged:
  rel 1e-10.
- **A2 (major, the mutation margin).** On the Zone-A rungs SCALE survives the one-period MMS
  tests, so the family's SCALE score (floor 0.38, `mutation_gate.py:134`) has one test of margin.
  Added a Zone-A mutation oracle, which is not an accuracy gate: the quarter-period peak error
  `e(T/4) ≤ 0.05` (5 % of the amplitude) for `bspline2` G2 at 1/h = 32. Re-measure the MPM
  family's ZERO and SCALE scores with `mutation_gate.py` against their floors.
- **A3 (minor).** `verdict()` fails when a gate row lacks its criterion or has `p = None`
  (evidence void, never a pass). The results test recomputes `p` and monotonicity from `e` and
  `h`, fails when G2-G4 are missing, and checks that the rows' `ladrunoBuild` is one build. Local
  orders are reported per row. The guide describes a face that fixes only tangential components as
  an antisymmetry plane (odd tangential, even normal image).

```text
<header>  ADR sections: §4 (walls W1–W17), §5.2, §5.3 (and its 232f amendments), §5.4, §6, §8
(the P3 row, the mutation note), §9 phase 3. Your PR: #<pr>.
Branch: work detached on origin/wp/232i-mpm-bspline-mms; commit; `git pull --rebase origin
wp/232i-mpm-bspline-mms`; `git push origin HEAD:wp/232i-mpm-bspline-mms`.
Read the "232i" section of .claude/skills/ladruno-mpm/references/wp-briefs.md first: its
decisions K1–K4 and its gate table bind you. Never widen a band.
Independence: as in 232c, read tests/mpm_interface.md, tests/mpm_implicit_interface.md and the
cases files; never tests/mpm_reference.py or tests/mpm_implicit_reference.py.

ROUND 1 — stop and report after it (the orchestrator freezes it):
  tests/mpm_bspline_interface.md, at most ~3 pages, deciding with code anchors quoted:
  - the basis: the 1D functions and derivatives per degree, the support rule (which nodes, from
    which cell), admissibility, how it plugs into Basis / axisSupport / particleSupport
    (LadrunoMPMCore.h:74-238) and every site that switches on the basis today (grep it: the
    command parser, the LadrunoMPMIO.cpp BASIS read and write, LadrunoMPMImplicit.cpp support and
    serialization, LadrunoMPMPattern.cpp summary and output);
  - K4: the boundary treatment, with the reason, what it does to `fix` and `wall` faces and to
    free ghost nodes, in mode F and in mode A, and what it changes for GIMP and linear (nothing,
    or say why);
  - mode A: the particle element's node set under the new support (3 or 4 nodes per axis),
    re-pointing, and any size assumption (27 / 64 nodes) in LadrunoMPMImplicit.cpp;
  - the MMS body-force path: a generic per-particle body force (no MMS formula in C++), settable
    from Python each step as one flat list, honoured by P2G in mode F and by the particle element
    in mode A; its lifecycle under `reset` / `wipe` / restart; Tcl may lack it (say so in the
    guide). Also the per-particle initial velocity the MMS needs;
  - the kernel facts the MMS rests on, quoted from the interface documents: the strain measure
    the hypo kernel accumulates, the stress it returns (Cauchy or Kirchhoff), and the
    plane-strain embedding;
  - K2 and K3 as the orchestrator relays them; the `mpm grid` syntax.

ROUND 2 — on the orchestrator's "frozen":
  Implement, batching edits; ask the orchestrator for each build (all five targets) and each
  mutant build — never start build.bat yourself.
  - tests/mpm_mms.py: the manufactured fields, accelerations and body force (numpy; sympy is not
    installed — derive by hand, show the derivation in the docstring).
    tests/test_mpm_mms_reference.py checks the derivation independently: a centred
    finite-difference evaluation of ρ₀ a − ∇_X · P − ρ₀ b at random (X, t) is ≤ 1e-6 relative,
    never against MPM.
  - tests/test_ladruno_mpm_bspline_*.py (zone_a), Python, reading a cases file
    tests/mpm_bspline_cases.txt that holds each row's parameters and its gate copied from the
    table; a classic Tcl test for G1 and G7 (both shipped engines). Gated legs run in Zone-A only
    if they fit its time budget (say what each costs); the full ladder is the warrant run, which
    the orchestrator launches, with results JSON committed under tests/data/mpm/bspline/ carrying
    ladrunoBuild, Δt, crossings per rung, e per rung and p.
  - The g++ core check (tests/mpm_engine_check.cpp, tests/test_mpm_engine_core_cpp.py) extended
    for G1.
  Registrations per fork-checklist.md: the ledger fragments WP-232i-mpm-bspline-mms.md
  (implementations; vanilla rows + `// Ladruno` markers for any upstream file), a banner line,
  the guide (Ladruno_implementation/232_ladruno_mpm_guide.md: the basis, its boundary treatment,
  the body-force command, what Tcl lacks), stamps. Draft the ADR amendment text in your report;
  the orchestrator writes it.
Done when: every gated row green (or a reported miss with diagnosis), R1 reported in
Ladruno_implementation/232i_mpm_bspline_mms.md (method, tables per row, the orders, the
crossings), ci/ gates clean, ladrunoBuild matching your head on the exe and the pyd. Report per
the Worker rules.
```

## 232j — phase 4: anti-locking in rate form

Kickoff 2026-11-17 (orchestrator, Opus 5.5, started by the program orchestrator per #1075).
Branch `wp/232j-mpm-antilocking`, one draft PR for the WP. Base `ladruno` at `1d2a692ba` (232i
#1099 merged as `0b26fdb12`; release `ladruno-v20261116` predates 232i). ADR §9 phase 4. The
footing gate owed by the 232f amendment is redesigned first. The ADR carries it as
"Amendment (232j kickoff, 2026-11-17)", written with this section and before any phase-4 MPM
number. Done when the gate table below is green (or each miss is reported with its diagnosis, never
a widened band), the warrant package is in the PR, and the ADR carries "Amendment (232j, <date>)"
recording the scheme, its modes and bases, and its default.

Read before dispatch: #1103 (232i review follow-ups), #1095 (mode-A crash in a step-cut retry, a
hazard for the footing ladder), #1096 (the tangent rebuilds B nen² times), #1097, #1098 (mode-A
memory, 27-node supports), #1090. None is in scope unless the anti-locking rewrites the same code,
and none may regress.

**Model and effort, re-decided at kickoff.**
- C++ worker: opus · high (the roster's fork C++ row). The work is new kinematics in both modes, a
  consistent mode-A tangent and possibly a new element coupling.
- Verification worker 232j-V: opus · high, a different agent (the roster's oracle row). It
  produces L3's FE references and never reads the anti-locking C++.
- Ready-flip critic: fable · high, from the other family. Its review plus `/code-review high` is
  the review of record (ADR-87 D4, as for 232c, 232f, 232g and 232i). No owner verdict is
  pre-booked.

**Decisions fixed at kickoff** (the C++ worker may object in its Round-1 report; the orchestrator
decides):

- **K1 — the scheme is the Round-1 decision.** Two candidates, plus any other the worker finds:
  - the cell-averaged volumetric increment, an F-bar in rate form (de Souza Neto et al. 1996;
    for implicit MPM, Coombs, Charlton, Cortis & Augarde 2018);
  - a projection of the volumetric increment to the grid and back, of reduced degree for
    B-splines (B-bar / F-bar projection; Hughes 1980; Moutsanidis et al. 2020).

  The criteria:
  - L1 exactness on homogeneous fields;
  - all four bases (`gimp`, `linear`, `bspline2`, `bspline3`);
  - the same scheme in mode F and mode A;
  - a consistent mode-A tangent;
  - the locality and memory cost in mode A (K4);
  - behaviour when particles change cell between steps.

  Use the literature only: no GPL, LGPL or unlicensed source (Worker rule 5). Verify every
  citation before it enters the repo.
- **K2 — rate form.** The modification acts on the step's increment: ΔF in mode A, the velocity
  gradient or ΔF in mode F. It never acts on the total F. The hypo kernel's incremental entry
  (Fₙ, ΔF → strain increment and rotation, ADR §6) is kept. In plane strain the volumetric
  correction acts in-plane (d = 2), and the out-of-plane ΔF_zz stays 1.
- **K3 — opt-in, default off.** It is a deck-level setting; the syntax is decided in Round 1. With
  it off, every answer is bit for bit today's. Flipping the default is the owner's later call.
- **K4 — mode-A coupling.** If the scheme makes a particle's internal force depend on other
  particles' supports, Round 1 decides the element structure: either an enlarged particle-element
  node set or one element per cell. It quotes the node and DOF counts, the `FE_Element` pool limit
  (`MAX_NUM_DOF` = 64, #1098) and the bytes per particle-element it implies.
- **K5 — contracts are unchanged** unless Round 1 shows the output must record the setting. That
  change goes to T, never into apeGmsh from here.
- **K6 — the footing ladder (L4, L3).** MPM and FE get the same solution controls, per accepted
  step: KrylovNewton (NormUnbalance 1e-6, 40), NewtonLineSearch (1e-6, 60), then KrylovNewton
  (1e-5, 80), which counts as "relaxed"; on failure, halve the step. This is the ladder
  `tests/mpm_implicit_reference.py::fe_footing` used. Failed attempts and relaxed steps are
  reported per run. The C++ worker maps the ladder onto `mpm analyze` in mode A (its cut-and-retry,
  or per-step algorithm switching in the harness) and says how.

**Pre-registered gates** (fixed here, before any phase-4 MPM number exists; a band is never
widened after a run — a miss is reported as a miss, with its diagnosis). "On" means anti-locking
on, "off" means off.

| Row | Gate |
|---|---|
| L1 kinematics (both modes, every basis, on) | (a) An affine grid velocity field, deviatoric and volumetric, gives every particle a modified increment equal to the unmodified one, rel 1e-12. (b) The S1 rigid-body rotation of a stressed body shows zero spurious stress at its frozen tolerance. (c) In plane strain, ΔF_zz = 1 exactly. Checked in the g++ core check where the scheme is header-level, and through the engines. |
| L2 mode-A tangent (on) | Element tangent against a centred finite difference (FD converged over ε 1e-8..1e-10, as 232f measured). Elastic undeformed: ‖K − K_FD‖/‖K‖ ≤ 1e-5. Elastic at 0.2 % strain: at most 2× the off value at the same state. |
| L3 von Mises strip footing, closed form (mode A, QS, `gimp`, ppc 2 per axis) | The domain, grid, staging and rough `gridvel` footing of `footing_mildcone_r1..r3` (4 / 8 / 16 cells across B). Weightless soil, no surcharge. Material: `LadrunoJ2`, perfectly plastic, E = 1.0e5 kPa, ν = 0.3, σ_y = 100√3 kPa (k = 100 kPa). Push 2 mm per step to s = 0.1 m. The observable is q_lim, the mean footing pressure over s ∈ [0.03, 0.05] m. **Gate:** at r3, q_lim / ((2 + π) k) ∈ [0.97, 1.08], with (2 + π) k = 514.16 kPa. **Admission:** the band holds only if 232j-V's FE (LadrunoBrick B-bar, same domain, staging and ladder) lands inside it at 16 across B, measured before any MPM number. If it does not, the row's gate becomes L4's form: MPM within ±10 % of that FE value at each rung. The FE std (locked) legs are reported. If they sit inside the band at r3, the row is recorded as non-discriminating at r3. |
| L4 non-associated mild-cone footing, redesigned (mode A, QS, `gimp`, ppc 2) | `footing_mildcone_r1..r3` unchanged except for anti-locking on and K6's ladder. **Gate:** at each of r1, r2 and r3, q_max is within ±10 % of the FE B-bar q_max on the same domain at that resolution (`fe_footing.json`, build `f37e2ff19`): 141.43, 130.66, 122.53 kPa. The bands are [127.29, 155.58], [117.60, 143.73], [110.28, 134.78]. Each run must reach s = 0.2 m. A stop is a miss. Reported: q/exact (the retired [0.90, 1.10] × 138.907 band's verdict), the plateau, s at q_max, failed attempts and relaxed steps. **Outcome (2026-11-17, build `4df5764b7`):** r1 129.23 and r2 120.52 pass; r3 is a miss, stopping at s = 0.094 m with q_max 115.64 inside its band. It is Newton stagnation of non-associated DP, which the FE shows too. The owner accepted the miss; the cause is tracked in #1107. |
| L5 orders kept (on) | MMS G2 (mode F, small amplitude) and G4 (mode A, QS), `bspline2`, the 232i ladder and definitions: p ≥ 1.8 and e non-increasing. |
| L6 unchanged answers (off) | The whole existing MPM suite passes unchanged (report the counts). Off reproduces 232i's warrant figures bit for bit on the rows re-run. Per-particle-element memory with off grows ≤ 5 % for `gimp` (10⁴, the M0b M3 method). With on, it is reported. |
| L7 mutation | The MPM family's ZERO and SCALE scores (`mutation_gate.py`) at or above their floors, 0.46 and 0.38. Plus a Zone-A **switch oracle**: a small locking-sensitive case, such as L3 at r1 if it fits Zone-A's time, where on is within L3's admitted gate and off is outside it. The oracle goes red if the averaging is the identity. |
| L8 surfaces | The setting round-trips through `mpm info summary` and the mode-A database restart (the pack version bumps; a v2 database restores with off). Classic Tcl and Python give the same answer on one L1 case. Unsupported combinations (by basis, mode or face) are refused loudly. |
| R reported, not gated | Off against on for L3, L4 and L5. The L4 sequence trend. `bspline3` footing legs where the cost allows. L3 at r1 in mode F with local damping, on against off. The 232i self-weight column at 20 % compression per basis, on. The granular-column runout, on against off. Wall time per step, on against off. |

`test_footing_gate` (the 232f strict xfail on the old band) is replaced by the L4 test. The old
band's verdict stays in the results record and is never re-gated.

**Freeze (2026-11-17, orchestrator, on `tests/mpm_antilocking_interface.md` @ `ba201819e`).**
Frozen as J1–J13, before any phase-4 MPM number, with these conditions:
- **K1 = J1:** a cell-centre F-bar on the step increment, one rule for all four bases and both
  modes. The quadrature weight is the carried volume, J9. The critic is asked to check that
  choice against de Souza Neto's actual-J weight.
- **Amendments 1–5 are accepted.**
  - L1(a) covers particles whose support is not truncated; the truncated result is reported.
  - L8 round-trips through `mpm info antiLocking`.
  - **L7's switch oracle at r1** uses L3's fallback form. On must lie within ±10 % of the FE
    B-bar q_lim at r1 (570.10 kPa; band [513.09, 627.11]). Off must lie outside it. The reason:
    L3's closed-form band is an r3 gate, and the FE B-bar itself sits at 1.109× at r1.
  - The citation is corrected.
  - Mode A refuses `fbar` with symmetric-storage SOEs, PARDISO's symmetric mode included.
- **Q1, the halving floor:** the FE stops when a sub-step falls below 1e-6 m of footing
  displacement (`fe_footing`'s `dsc < 1e-6`). That is h < 5e-4 in the cases' pseudo-time
  (v = 0.002 per unit). Put it in the `ladder` key, and count halvings.
- **Q2:** cases default to on unless they say `antilocking off`. Accepted. Every off leg is
  explicit.
- **Q3:** the setting is fixed per epoch, like `mpm mode`. Accepted.
- **Q4:** measure the switch oracle's Zone-A cost in Round 2. If both legs together exceed
  ~3 min, propose a smaller case before any number.
- **F1 — the fallback fraction is reported.** J5's fallback is the identity wherever a cell has
  an inactive corner. Every L3 and L4 run reports the number of averaged and fallback
  particle-steps, and the fallback share inside the footing's plastic zone (x ≤ 3B, y ≥ −2B).
  A miss with a large fallback share there is diagnosed as that, never re-tuned.
- **F2 — L3's MPM legs at r2 and r3 wait for its admission.** The admission is the FE B-bar
  at 16 across B, which the orchestrator's FE run records. Until then, no L3 run at r2 or r3.


**Critic round (2026-11-17, Fable · high, verdict AMEND at `d09ee3ee6`; each finding verified
in-tree by the orchestrator).** The warrant run on `d09ee3ee6` was stopped after L4 r2. That build
gave:
- L5: G2 p = 2.040 and G4 p ≈ 2.0, both non-increasing.
- L3 at r1, reported: q_lim 550.0 = 1.070×.
- L4 r1: q_max 127.39, inside [127.29, 155.58] by 0.08 %.
- L4 r2: **stopped** at t = 74.5 on the halving floor, with q_max 119.06 before the stop. That is
  a miss under "a stop is a miss".
- L4 r3 was not run.

These numbers are context for the corrected code, not its warrant. No band changes.

- **C1 (major, a defect, reproduced by the orchestrator).** In mode F, `fbar` does not conserve
  energy.
  - The probe: a soft free block (E = 2e5, ν = 0.45, gravity, FLIP α = 1). KE_max is 503 with
    `fbar` off and 1.33e4 with it on, still growing. The same happens at 0.05 dt_crit and with
    ppc 3. With v0 = 1 m/s, particles leave the grid.
  - It stays stable when the block is stiff or confined.
  - The cause: J1–J9 drive the stress with ℓ̄ = ℓ + βI_d, β = (1/d)(tr ℓ_c − tr ℓ). But the force
    w̄σ̄·g_a is not work-conjugate to ℓ̄, so the scheme has no energy balance.
  - **Decision: the force becomes the conjugate one, in both modes** (one scheme, K1):
    f_a = w̄ [σ̄ g_a + p̄_d (ĝ_a − g_a)], with p̄_d = (1/d) Σ_{i<d} σ̄_ii, and ĝ_a = ∇N_a(x_c)·ΔF_c⁻¹
    on the cell's corners and 0 elsewhere. Then Σ_a f_a·v_a = w̄ σ̄ : ℓ̄ exactly. This is the
    B-bar force (Hughes 1980), carried in rate form beside the F-bar kinematics.
  - J9 and J10 are re-derived for it, and the L2 FD check re-verifies the tangent.
  - If the conjugate form cannot pass L9 in mode F, `fbar` is refused in mode F. That refusal is
    recorded as a miss, with the ADR amendment saying so; mode A keeps `fbar` if its L9 leg passes.
- **C2 (major).** Mode F's L1 did not run the production path: `affineCheck` re-assembled ΔF and
  ΔF_c itself. The fix: one shared helper that both `Engine::advance` and `affineCheck` call, or a
  mode-F affine run through `advance` itself.
- **C3 (major).** The symmetric-storage refusal has gaps. It misses SProfileSPD and the
  distributed SPD SOEs, and it misses `system Mumps -matrixType 1|2`, which needs a matType
  getter. The refusal message must not recommend Mumps without its unsymmetric type.
- **C4 (minor).** J5's fallback almost never fires: 0 in every warrant record. The guide's
  "free surface's outer cells" text is corrected to what the code does. F1 is still reported.
- **C5 (minor, L2 strengthened, thresholds unchanged).** New rows:
  - ν = 0.3 and 0.45;
  - 3D;
  - `bspline2` with a `fix`-face image (the B8 path);
  - strained states at 1 % and 5 %, at the same bars: ≤ 1e-5 undeformed, ≤ 2× off when
    strained.
- **C6 (minor).**
  - `judge` "out" must fail on NaN.
  - `debug packVersion` must not be sticky.
  - L1b rotates a pre-stressed body, as the gate says.
  - A mode-A debug hook must not block a later `mpm antiLocking` before the first step.
- **New gate L9 — energy (pre-registered here, before any number on the conjugate form).**
  The critic's probe: 2D free block 1 × 1.5 m on `fix ymin xy`, h = 0.25, ppc 2, ρ = 1800,
  ElasticIsotropic E = 2e5, gravity. The bases are `gimp`, `linear` and `bspline2`, with
  ν = 0.3 and 0.45.
  - **Mode F, FLIP α = 1, dt = 0.15 dt_crit, 4000 steps:** KE_max(on) ≤ 1.5 × KE_max(off), and
    no particle leaves the grid. The variant with v0 = 1 m/s runs at 0.05 dt_crit for 9000 steps
    under the same bar.
  - **Mode A, Newmark average acceleration, 400 steps of the off run's stable Δt:**
    KE_max(on) ≤ 1.5 × KE_max(off).
  - **The S1 explicit energy-ledger case, with `fbar` on:** its frozen tolerance holds.
- **The L4 r2 stop:** diagnose it on the conjugate build (which particles, which material state,
  why the ladder fails where the FE ladder survived), never by changing a band or the ladder.

### 232j-V — verification references for L3 (opus · high; never reads the anti-locking C++)

```text
<header>  ADR sections: §8 (the footing row and its 232f and 232j-kickoff amendments), §9
phase 4. Your PR: #<pr>.
Branch: work detached on origin/wp/232j-mpm-antilocking; commit; `git pull --rebase origin
wp/232j-mpm-antilocking`; `git push origin HEAD:wp/232j-mpm-antilocking`. Another worker pushes
C++ to the same branch. You touch only tests/mpm_implicit_reference.py (a new leg),
tests/test_mpm_implicit_reference.py, tests/data/mpm/implicit/fe_footing_j2.json and a new cases
block in tests/mpm_antilocking_cases.txt (create it; the C++ worker reads it).
Independence: read nothing the C++ worker adds under SRC/domain/pattern/ladrunoMPM/. You may read
and run the fork's FE elements.
Binary: <pyd path>, built by the orchestrator; print ops.ladrunoBuild() into every record.
Goal: L3's FE references, before any MPM number exists.
  1. A leg `leg_footing_j2` beside `leg_footing`, reusing `fe_footing`'s slab, staging, rough
     footing and ladder. Material: LadrunoJ2, perfectly plastic. Quote its factory line
     (SRC/material/nD/LadrunoJ2.cpp:54) and derive K and G from E = 1.0e5, nu = 0.3; s0 = 100
     sqrt(3). No surcharge, weightless. Push to s = 0.1 m at 2 mm per step. Legs: B-bar and std at
     4 / 8 / 16 across B.
     Output per leg: q(s), q_max, q_lim = the mean of q over s in [0.03, 0.05] m, failed attempts,
     relaxed steps and wall time.
  2. The closed form (2 + pi) k = 514.16 kPa. Cite it, and state why the result does not depend
     on roughness for a weightless Tresca/von Mises strip (Prandtl vs Hill), and the plane-strain
     relation k = sigma_y / sqrt(3) for von Mises.
  3. Report the admission verdict for L3: is the B-bar q_lim at 16 across B inside
     [0.97, 1.08] x 514.16? Is std inside? Never adjust the band.
  4. Write the cases block for footing_j2_r1..r3 in the style of tests/mpm_implicit_cases.txt,
     with the gate copied from the "232j" table and the FE values as `ref` lines.
  5. tests/test_mpm_implicit_reference.py checks the closed form and the FE record's shape. It
     never checks against MPM.
Long FE runs: tell the orchestrator the command and it launches them. Do not run anything over
10 min yourself.
python3.12; ruff F811 clean; the fork-checklist gates before every push. Report per the Worker
rules.
```

### 232j-C — anti-locking in C++ (opus · high; a different agent from 232j-V)

```text
<header>  ADR sections: §4 (walls W1–W17), §5.2, §5.3 and its 232f amendments, §5.4, §6, §8 (the
footing row and its amendments, including 232j kickoff; the mutation note), §9 phase 4. Your PR:
#<pr>.
Branch: work detached on origin/wp/232j-mpm-antilocking; commit; `git pull --rebase origin
wp/232j-mpm-antilocking`; `git push origin HEAD:wp/232j-mpm-antilocking`.
Read the "232j" section of .claude/skills/ladruno-mpm/references/wp-briefs.md first: K1–K6 and
the gate table bind you. Never widen a band.
Independence: as before, read tests/mpm_interface.md, tests/mpm_implicit_interface.md,
tests/mpm_bspline_interface.md and the cases files. Never read tests/mpm_reference.py or
tests/mpm_implicit_reference.py.
Context: issues #1095, #1096, #1098 and #1103 touch code you will change. Do not fix them unless
your change rewrites that code; never regress them.

ROUND 1 — stop and report after it (the orchestrator freezes it):
  tests/mpm_antilocking_interface.md, at most ~3 pages, deciding with code anchors quoted:
  - K1: the scheme. Give its equations in rate form for each basis, and the averaging domain
    (cell, patch or grid projection) and its weights. Show why L1(a) holds exactly. Say what
    happens when a particle changes cell or a cell holds one particle, and how an empty or
    one-particle cell is handled.
  - Mode F: where in the step it enters (after the grid update, before the material call), and
    its cost.
  - Mode A (K4): the dependence of a particle's internal force on other DOFs, and the element
    structure that carries it (enlarged node set or per-cell element). Give the node and DOF
    counts per basis in 2D and 3D against MAX_NUM_DOF, the bytes per particle-element (the M0b M3
    method), the consistent tangent including the geometric term, re-pointing, the empty-node
    treatment, cut-and-retry with nothing to undo, and the restart pack.
  - K3: the syntax, the default and the refusals.
  - K6: how the footing ladder maps onto mode A.
  - K5: whether the output must record the setting.
  - The harness: the cases file tests/mpm_antilocking_cases.txt (232j-V adds the L3 block; you
    add L1, L2, L4, L5 and L7), and the test files.

ROUND 2 — on the orchestrator's "frozen":
  Implement, batching edits. Ask the orchestrator for each build (all five targets) and each
  mutant build; never start build.bat yourself.
  Tests tests/test_ladruno_mpm_antilocking_*.py (zone_a, within its time budget; say what each
  costs). The full L3 and L4 ladders and the L5 ladders are the warrant run, which the
  orchestrator launches. Results JSON go under tests/data/mpm/antilocking/ and carry
  ladrunoBuild, the ladder counts and per-rung values. Replace test_footing_gate with the L4
  test, and keep the old band as a reported value.
  Classic Tcl for L1 and L8. The g++ core check extended for L1 where it applies.
  Registrations per fork-checklist.md: the ledger fragments WP-232j-mpm-antilocking.md
  (implementations; vanilla rows and `// Ladruno` markers for any upstream file), a banner line,
  the guide (Ladruno_implementation/232_ladruno_mpm_guide.md: the setting, its scheme, its
  limits, when to use it), stamps.
  Draft the ADR amendment text in your report; the orchestrator writes it.
Done when: every gated row is green (or a reported miss with diagnosis); the reported rows are in
Ladruno_implementation/232j_mpm_antilocking.md (method, tables, off against on); the ci/ gates
are clean; ladrunoBuild matches your head on the exe and the pyd. Report per the Worker rules.
```

## 232k — phase 5: soil models at particles, the SANISAND cell-crossing meter first

Kickoff 2026-11-17 (orchestrator, Opus 5.5, started by the program orchestrator per #1075).
Branch `wp/232k-mpm-soil-models`, one draft PR for the WP. Base `ladruno` at `3e738308c` (232j
#1105 merged; 232i and 232j are not in a release, the last being `ladruno-v20261116`). ADR §9
phase 5. The ADR carries "Amendment (232k kickoff, 2026-11-17)", written with this section and
before any soil-model MPM number. Done when the gate table below is green (or each miss is
reported with its diagnosis, never a widened band), the warrant package is in the PR, and the ADR
carries "Amendment (232k, <date>)" with the admission-table rows filled.

**Facts checked at kickoff** (source-verified on `3e738308c`; the workers re-quote, never recall):
- **NorSand is not on `ladruno`** (`grep -ril norsand SRC/` is empty). `LadrunoNORSAND` is the
  draft #896 (WP-144). 232k does not pull it in. NorSand, its matched-material Berkeley track and
  the §8 tailings flow-slide row are **deferred until #896 lands** (amendment).
- **Scope:** `LadrunoSANISAND` (33019; `getCopy` gives 33020 3D / 33021 PlaneStrain, order 6 / 3;
  integration schemes 1 ModifiedEuler (deck default), 2 BackwardEuler_CPPM, 129 SAS-ME, and
  ADR-92 IMPL-EX opt-in) and `LadrunoHS` (33029; one class, `dim_` modes; `-smallStrain` /
  `LadrunoHSSmall`; `-implex`; `-sigmat`). PM4Sand and PDMY stay out.
- **Threads (W14):** `ManzariDafalias::ladrunoThreadSafeUpdate` returns false (`:1235-1269`), the
  SANISAND subclass delegates (`LadrunoSANISAND.cpp:2741-2758`), and `LadrunoHS` inherits
  `Material::ladrunoThreadSafeUpdate()` = false. Soil particles are serial.
- **Refusals (W17):** both declare commit refusals (SANISAND: `cpp:4623-4695`, `:4884-4926`; HS:
  `cpp:690-745`, `:832-834`). A refusal at particles aborts the run. The §8 P5 row (refusal at
  commit aborts cleanly, with the first refusing material) moves here, per review row 6.
- **Initial stress:** SANISAND has none (`initialize()` zeroes σ, `ManzariDafalias.cpp:1044-1047`);
  HS has `-sig0` / `-sig03` (uniform per tag). MPM interface Q2 refuses an initial stress on a
  non-elastic particle material (`LadrunoMPMPattern.cpp:442-447`, `:505-507`, `:531-534`,
  `:968-976`): the offset is added outside the material and would bypass its yield check.
- **Stages:** SANISAND's stage is a class-wide static `mElastFlag` (`ManzariDafalias.h:557`); id 1
  ("updateMaterialStage", `theInt`) and id 5 ("materialState", `theDouble`). The flip's
  `Elastic2Plastic()` (the p < 3·Pmin reset, `:5789-5794`) runs only on instances that
  `updateParameter` reaches; the others flip lazily through `ladrunoRunStageFlipOnce`, which does
  not call it (`LadrunoSANISAND.cpp:3390-3405`, `:5054`). HS keeps a mutex-guarded tag→stage map
  and seeds p_p, γ_p from the committed stress at 0→1 (`LadrunoHS.cpp:54-73`, `:517-577`).
  Mode F's `parameter … loadPattern` reaches every particle material
  (`LadrunoMPMPattern.cpp:347-364`); mode A's `updateMaterialStage` stops at the first element that
  answers (`MaterialStageParameter.cpp:79-81`). **The two modes therefore flip SANISAND
  differently today.**
- **Low p:** SANISAND `-Pmin` (default 1e-3 P_atm), `-Presidual` (0), `-pRe` (0, off), and the
  SAS-ME tension cutoff (WP-152, off). SAS-ME refuses a committed start with p + p_r ≤ 0
  (`LadrunoSANISANDSasME.cpp:72-75`). HS: p_min = max(1e-6, 1e-3 p_ref), `-sigmat`; it refuses
  |Δε|² > 25. ADR-93's floors are "available, not adopted; the owner decides".
- **Cost:** M0b (232g) SANISAND/DP plastic cost ratio **341 (222–477) at a strain increment of
  2.56e-4, 647 (462–920) at 9.44e-4**: 0.61 ms and 1.16 ms per plastic call. The increment a
  particle actually sees was not measurable while SANISAND was not admitted; 232k measures it.

**Model and effort, re-decided at kickoff.**
- C++ worker 232k-C: opus · high (the roster's fork C++ row). Admission, staging in both modes,
  the refusal path, the harness and the meter's MPM leg.
- Verification worker 232k-V: opus · high, a different agent. The FE references on the same
  domains and the one-point drivers. It never reads the MPM soil C++.
- Ready-flip critic: fable · high, from the other family, plus `/code-review high`: the review of
  record (ADR-87 D4, as for 232c, 232f, 232g, 232i and 232j). No owner verdict is pre-booked.
- Runs: esmeralda (the owner's instruction). A fresh `git clone --depth 1 --branch
  wp/232k-mpm-soil-models` into `~/ladruno_build_test/OpenSees_232k`; never touch
  `~/ladruno_build_test/OpenSees`. Soil runs are serial processes, run side by side (at most 20 at
  once on its 24 cores). The orchestrator launches every build and every long run.

**Decisions fixed at kickoff** (a worker may object in its Round-1 report; the orchestrator
decides):

- **K1 — admission.** Both materials join `admitMaterial`'s table for `ThreeDimensional` and
  `PlaneStrain`, in both modes, with every option that reads no element length (none does).
  Options with a mode-specific hazard are decided in Round 1 and either admitted with a test or
  refused loudly: SANISAND schemes 1, 2, 129; IMPL-EX on both (its time source `ops_Dt` at
  particles); HS `-implex`, `-sig0`/`-sig03` (K3). The §6 table's columns (type strings, hypo use,
  stage path, process statics, threads, length consumer) are filled for both rows.
- **K2 — serial.** Soil particles run serial (W14). A requested thread count above 1 with a soil
  particle is honoured as 1 with one warning, or refused: Round 1 picks, and says which the
  existing non-allowlisted materials already get.
- **K3 — geostatic state by staging only.** Q2 stays: no initial-stress offset on soil particles.
  The geostatic path is stage 0 (elastic) under the gravity ramp, then the flip to stage 1. HS's
  own `-sig0`/`-sig03` (inside the material, so inside its yield check) is admitted only if Round 1
  shows it is uniform-state-correct at particles; it is never the geostatic route.
- **K4 — one stage flip, identical in both modes.** Every soil particle in mode A and mode F
  reaches the same post-flip state as an FE Gauss point with the same committed stress, including
  SANISAND's `Elastic2Plastic` reset. Round 1 decides the mechanism (for example, mode A forwarding
  the stage to every particle element, or one `mpm`-level stage walk that both modes share) and
  quotes why `MaterialStageParameter`'s first-answer stop and the lazy flip cannot leave a particle
  un-reset. SANISAND's stage flag is process-static: an FE SANISAND and an MPM SANISAND in one
  process share it; the table's "process statics" column says so and the manual warns.
- **K5 — no floor decisions.** No default changes to `-Pmin`, `-Presidual`, `-pRe`, the SAS-ME
  cutoff or HS's p_min: those are the owner's (ADR-93). Gated cases keep their confinement (a
  surcharge or a confined domain) so that no gate depends on a floor choice. Free-surface cases are
  reported, with counts of particle-steps at the floor, clamps and refusals.
- **K6 — refusals abort.** A refusal in a gated case is a miss. The refusal test uses a real
  refusing material with a deterministic trigger (Round 1 picks: HS's |Δε|² > 25, or a SAS-ME start
  at p + p_r ≤ 0), in both modes: the run aborts, the particles are unmoved, the message names the
  material and its tag, and a later `mpm analyze` is refused as after `injectRefusal`.
- **K7 — mode A tangent.** SANISAND's and HS's tangents are unsymmetric unless IMPL-EX makes them
  symmetric. Mode A refuses symmetric-storage systems with a soil particle unless Round 1 shows
  the tangent is symmetric for the chosen options (reuse 232j's refusal list, its C3).
- **K8 — contracts unchanged** unless Round 1 shows the particle output must carry material
  internal variables (SANISAND's α, e, fabric; HS's hardening). Such a change goes to T, never
  into apeGmsh from here; the gates do not need it (the harness reads them through `mpm` queries).
- **K9 — the footing ladder and `fbar`.** Footing rows use 232j's K6 ladder (KrylovNewton
  1e-6/40 → NewtonLineSearch 1e-6/60 → KrylovNewton 1e-5/80 relaxed → halving, floor 5e-4 in
  pseudo-time) for MPM and FE alike, `mpm antiLocking fbar` on (FE reference B-bar), off reported.

**Pre-registered gates** (fixed here, before any soil-model MPM number; a band is never widened
after a run, a miss is reported as a miss with its diagnosis). References are the fork's own FE on
the same domain, a one-point FE driver, or closed form — never MPM, and never ADR-79's
1108–1152 kPa anchor. SANISAND deck: the fork's `_build_confined` parameters
(`tests/test_ladruno_sanisand.py:590`, kPa), scheme 1 with `-maxSubsteps` as the deck uses it.
HS deck: the oedometer/footing deck of `tests/test_ladruno_hs_material.py`. Both are quoted, with
their lines, in the cases file.

| Row | Gate |
|---|---|
| **K0 SANISAND cell-crossing meter — runs FIRST** (both modes; `gimp` and `bspline2`) | **Case:** the laterally confined column (2D plane strain, one cell wide, `fix xmin x`, `fix xmax x`), l0 = 10 m, h = 0.5, ppc 2, ρ = 2000, gravity. Stage 0 gravity ramp → flip → stage-1 hold → **translation**: the floor is a `gridvel` box under the column with v = (free, −v) and `track y` (`tests/mpm_implicit_interface.md:157`), so the stressed column slides down its frictionless walls through at least 4 cells while its exact stress stays static. Mode A QS (`LoadControl`, h/8 per step) and mode F (local damping as the S1 column; v small enough that inertia is at most 1 % of ρ g l0 — Round 1 states v and checks it). **Reference:** σ_yy = −ρ g (l0 − Y) exactly (equilibrium); σ_xx and σ_zz from 232k-V's FE column on the same domain, staging and material (no translation), at the particle's initial depth Y. **Meter:** m = RMS over particles of ‖σ_p − σ_ref(Y_p)‖ / (ρ g l0), over the in-plane components and σ_zz, after the full translation. Each material (ElasticIsotropic, DruckerPrager, LadrunoSANISAND, LadrunoHS) runs the identical case, plus a no-translation twin (v = 0). **Gate (admission of SANISAND for everything after K0):** in each mode and basis, A = m(SANISAND) / m(DP) ≤ 2, or m(SANISAND) ≤ 0.01. **Reported:** the twins, the crossing counts per particle, A for elastic and HS, and SANISAND's spurious state drift (Δe and ‖Δα‖ across the translation, against the twin). **A miss stops SANISAND** at this row: the orchestrator raises it to the owner before any further SANISAND MPM run. HS continues. |
| S1 one-point identity (mode A QS, and mode F where homogeneous) | A homogeneous block under a prescribed affine grid motion (every particle sees the same ΔF): drained triaxial compression, oedometer, and a 3-cycle isochoric shear, each from the stage flip. Reference: 232k-V's one-point FE driver on the same strain path. Where a fork FE element drives the same hypo kernel entry (`-geom hypo`, ADR-79), particle σ and internal state match to rel 1e-8; otherwise small strain at ‖ε‖ ≤ 5e-4, rel 2e-3 (Round 1 says which, quoting the kernel entry). Both materials, 3D and plane strain. |
| S2 K0 column against FE (mode A QS; `gimp`, `bspline2`) | K0's column without translation, then a surcharge equal to ρ g l0 on the top row (the surcharge mechanism of `footing_mildcone`). Gate: σ_yy against closed form within 0.03 of ρ g l0 (the S1 self-weight bar), and σ_xx RMS against 232k-V's FE column on the same domain within 0.02 of ρ g l0, at the end of stage 0, after the flip, and after the surcharge. Both materials. |
| S3 strip footing against FE (mode A QS, `gimp`, ppc 2, K9) | The 232j L4 domain and rough `gridvel` footing at r1 / r2 (4 / 8 cells across B) with a 20 kPa surcharge (K5's confinement), stage 0 gravity → flip → push to s = 0.05 B. Observables q(s) at s/B = 0.01, 0.02, 0.05. Gate: each within ±10 % of 232k-V's FE B-bar on the same domain, staging and ladder at that rung; each run reaches s = 0.05 B (a stop is a miss). HS at r1 and r2; SANISAND at r1 and r2 if K0 passes. r3 is reported only, and only if Round 1's cost estimate puts it under 12 h on esmeralda; the orchestrator decides at the freeze, before any number. |
| S4 stage parity (both modes) | After the flip on the S2 column (stage-0 state identical by construction), every particle's committed σ and internal state are bit for bit equal between mode A and mode F built on the same state, and equal to the FE Gauss point with the same committed stress, including particles with p < 3·Pmin (SANISAND's reset). |
| S5 refusal (both modes; the §8 P5 row) | K6's deterministic refusal, per material: the run aborts, the particles are unmoved (positions, F and σ bit for bit at the last accepted step), the message names material and tag, and a later `mpm analyze` is refused. Classic Tcl and Python both. |
| S6 restart (mode A) | The database round trip with SANISAND and HS particles mid-stage-1: the continued run equals the uninterrupted one bit for bit. |
| S7 refusals and options | Loud refusal for: symmetric-storage SOEs with an unsymmetric soil tangent (K7); each option Round 1 refuses; a soil particle with an initial-stress offset (Q2). K2's thread rule tested. `mpm info` reports the material, scheme and stage. |
| S8 unchanged answers | The whole existing MPM suite passes unchanged (counts reported); the 232j warrant figures re-run on L1 and L4 r1 bit for bit. |
| S9 mutation | The MPM family's ZERO and SCALE scores at or above 0.46 and 0.38. Plus a Zone-A soil oracle: S1's triaxial at small size, which goes red if the stage flip or the material update is skipped at particles. |
| S10 engines | Classic Tcl and Python give the same S1 triaxial answer. |
| R reported, not gated | The cost per particle-step of SANISAND and HS at particles, with the strain increment particles actually see (closes M0b's 222–920 range). The granular-column collapse (Lube) with SANISAND and HS in mode F: runout against DP, floor and clamp counts, refusals. The S3 legs with `fbar` off. HSSmall's S1 cyclic shear. |

**Order.** Round 1 (both workers, in parallel) → the orchestrator's freeze → 232k-C implements
K1–K4 and the meter harness → **the K0 meter runs before any other soil MPM case** → K0's verdict
(a miss goes to the owner) → S1–S10 → the warrant run on one build.

**Freeze (2026-11-17, orchestrator, on `tests/mpm_soil_interface.md` @ `766cc1450` and 232k-V's
Round-1 report).** Frozen as D1–D23, before any soil-model MPM number. The orchestrator verified the
objections in-tree: `track` moves only the lower bound (`LadrunoMPMImplicit.cpp:661`); mode F never
reads `gridVels` (its only uses are the B-spline ghost check and a clear, `LadrunoMPMPattern.cpp:669`,
`:873`); a mode-F trial refusal reverts and fails the step (`LadrunoMPMCore.h:990-995`). Rulings:

- **Units and case (D19).** kN, t, m, s, kPa: ρ = 2.0 t/m³ (the kickoff's "2000" is kg/m³),
  g = 9.81, ρ g l0 = 196.2 kPa. The K0 column is **two cells wide** (B-spline grids need 2 cells
  per axis); the problem stays 1D. No `fix ymin`; the floor is the D17 `profile … translate`
  gridvel; translation D = 2.5 m (5 cells). Accepted as amendments to the K0 row; no band changes.
- **D17 accepted:** `mpm gridvel … profile <t0> <T_r> <t1> translate <axis>`; `start`/`track`
  unchanged.
- **D18 accepted, and it is a defect fix:** mode F applies `gridvel` (both projections) and refuses
  `pforce` loudly. Filed as an issue for the released binaries; the fix lands here, with D18's test.
- **D20/D21 accepted** as the K0 timelines. The mode-F inertia ratio (|dP_y/dt| / W over 100 steps)
  is gated at ≤ 1 % at the measurement; its maximum is reported. The meter is read after the
  ramp-down and settle (D21: local damping is not Galilean invariant).
- **D23 accepted** as the pre-registered K5 contingency: a gated K0 run with any floor or clamp
  particle-step is not admitted, and the row re-runs with a bonded elastic cap (one cell, 20 kPa),
  with its FE reference.
- **K0 references:** 232k-V's FE column on the same domain for all four materials (its Round 1
  shows it equals K0 = ν/(1−ν) for SANISAND's stage 0 and K0nc for HS; DP is staged with
  `materialState` 0 first). One source for every leg.
- **D7–D11 (K4) accepted:** one host walk, three routes (`mpm stage`, `parameter … loadPattern`
  registering the host, mode A's `updateMaterialStage` handing the host the registration), and the
  D10 guard refusing `mpm analyze` on a stage mismatch.
- **S4 corrected (a fact, not a band):** SANISAND's reset fires at tr σ < 3·Pmin, i.e. **p < Pmin**
  (`ManzariDafalias.cpp:5789`), not p < 3·Pmin as the kickoff text said. The S2 column never reaches
  it (top p ≈ 1.6 kPa). S4 adds a **low-g twin** of the S2 column, g chosen so that at least one
  particle row sits at p < Pmin at the flip; the test asserts ≥ 1 reset particle in both modes. Its
  reference is the one-point FE driver flipped by a route that reaches that point (direct
  `updateParameter`), so `Elastic2Plastic` runs there too.
- **S5 amended (D12–D14):** the W17 abort leg is SANISAND `-implex -maxSubsteps 1` on one stage-1
  shear step, both modes, after the one-point FE confirms the trigger fires. HS has no reachable
  commit refusal at particles: its leg is the trial refusal (γ = 6 simple shear), which must fail
  the step loudly, name material and tag, keep the last accepted step, and **not** abort.
- **S1 tolerance under substepping (pre-registered now):** triaxial and oedometer at rel 1e-8
  against `LadrunoBrick -geom hypo -formulation std`. The 3-cycle shear is at rel 1e-8 up to the first step
  at which the MPM and FE substep counts differ (reported); from that step on it is at rel 1e-3
  (10 × the deck's ModifiedEuler TolE 1e-4).
- **S3 SANISAND: the FE deck is unreachable as kicked off.** 232k-V: with the deck's defaults
  (scheme 1, `-maxSubsteps 0`, TolE 1e-4) the FE B-bar r1 cannot take its first push step on the
  K9 ladder (15 failed attempts to the floor). Settled before any MPM number by a bounded FE probe
  (each leg ≤ 2 h on esmeralda), in this fixed order; **the first variant whose FE B-bar reaches
  s = 0.05 B at r1 and r2 on the K9 ladder becomes the S3 SANISAND deck**, for MPM and FE alike:
  1. scheme 1 with `-maxSubsteps 1000` (#792's cap);
  2. scheme 129 (SAS-ME) with its defaults;
  3. scheme 2 with `-cppmOnFail refuse` (WP-130);
  4. scheme 1 with `-implex -maxSubsteps 1000` (ADR-92).
  If none reaches, S3 SANISAND becomes reported only, with 232k-V's diagnosis, and the orchestrator
  raises it to the program orchestrator before any S3 SANISAND MPM run. K0, S1 and S2 keep the
  deck defaults.
- **S3 rungs:** HS r1 and r2 gated, r3 run and reported. SANISAND r1 gated; r2 gated if its FE
  reaches (MPM cost 8–15 h, accepted, run side by side); r3 not run (30–60 h).
- **Costs (§7) accepted** as upper bounds; the R row measures the real increments.
- **232k-V's FE flips:** `updateMaterialStage` reaches one element's points; the rest flip lazily
  without `Elastic2Plastic`. That is inert on the gated FE domains (η = 0.86 < M_c, p ≫ Pmin), and
  232k-V records it in each FE JSON.

**Ruling (2026-11-17, before any S1 MPM number) — the S1 switch point.** 232k-V found that the
FE reference cannot itself hold rel 1e-8 on SANISAND (scheme 1): the 8 Gauss points of one
homogeneous LadrunoBrick see the same F to round-off, yet part at the third plastic step (step
13, 3D triaxial) by up to 1.1e-4, one step BEFORE their substep counts first differ (step 14). So
the freeze's substep-count switch fires late. **Rule:** for every S1 leg, 1e-8 holds up to the
first step at which the FE's own Gauss-point spread exceeds 1e-8 (recorded per leg in
`s1_onepoint.json` `fe_self_consistency`, build `fc82c1a41`); from that step on, rel 1e-3. HS never
parts (2.5e-13) and stays at 1e-8 throughout. The MPM substep counts are still reported.

**Ruling (2026-11-17, before any S3 MPM number) — variant v0, the TIMs model-of-record option set.**
At the owner's pointer, the TIMs workbench's standard SANISAND FEA strip
(`tims-workbench/Tries/2d-model/model/strip.py`, presets `kimura_v856_dm04_fp` /
`kimura_v751_dm04_fp`, build `7ab1f32ad`, LadrunoQuad B-bar at B/8) reaches s/B 0.18 with zero
material refusals. Its integrator options are the ones the TIMs lane found necessary
(`07 — Handoff, Where the SANISAND Wall Stands.md`): plain SAS-ME walls near s/B 0.051, and only
the R1 trio plus separation reaches. The probe order therefore gains **v0, ahead of v1–v4**: our
deck's 18 constants (unchanged, as K0/S1/S2) with TIMs' option set: `IntScheme 129, TanType 0,
JacoType 1, TolF 1e-7, TolR 1e-4, -Presidual 0.0 -honorTolR 0 -flipAlphaIn init -Pmin 0.0101
-maxSubsteps 2000 -sasHFloor 1.0 -sasReseatHyst 1 -sasSoftCap 0.5 -sasTensionCutoff 0.5 1.0`
(`strip.py:1722-1773`, as that driver emits it; TIMs' notes record an owner preference for
`0.1 1.0`, unresolved there). The winner rule is unchanged (first in order to reach s = 0.05 B at
r1 and r2 on the K9 ladder). Under S3's 20 kPa surcharge the separation cutoff should be inert:
each record reports its separation count, and a non-zero count is reported, not tuned. TIMs' own
q(s) on its own geometry is context only, never a gate (different B, box, footing model).

**Ruling (2026-11-18) — D19a, D21a, D23 counting; K0 mode A.** The orchestrator's first mode-F
legs (elastic and DP only, no soil model) exposed a defect in the frozen D19 floor: each node row
leaving the moving `gridvel` set released the bottom row's reaction at once (σ_yy error −0.64 ρgl0
at Y = 0.125, column drop −2.522 against D = 2.5; mode A had no support at all under the 5e-2
cutoff). 232k-C ruled out (b) (0.5 s and 2.0 s settles give identical meters) and (d) (drop now
D + compression, reference untouched). **Accepted as a defect fix, not tuning**, because it was
made before any SANISAND or HS mode-F number and leaves the gate rule unchanged:
- **D19a:** an elastic carrier block (body 2, y ∈ [−1.5, 0], excluded from the meter) under the
  column; grid origin (0, −5), 2 × 31 cells. Mode A prescribes the block rows 2–4 cells below the
  soil with the D17 gridvel.
- **D21a:** mode F carries the column in an accelerated frame instead: the block floats on an
  upward body force equal to the whole weight, and every particle takes −v·φ′(t). Local damping is
  0 during the translation (it is not Galilean invariant) and 0.8 elsewhere. The inertia max now
  equals the ramp prediction, 0.0051.
- **D23 counting:** floor and clamp events count from the flip on. Stage 0 of both soil models is
  pressure-independent, so its "floor" samples are not the plastic floor D23 guards; they are
  reported apart. No gated leg has a post-flip floor event, so D23 is not triggered.
- **K0, mode A: pass on both bases** (build `b94c9d75d`, records at `cbbb87a89`). A = m(SANISAND)/m(DP)
  = 0.01429 / 0.01441 = **0.992** (gimp) and 0.00273 / 0.00258 = **1.058** (bspline2). SANISAND
  drift: Δe ≤ 1.1e-4, ‖Δα‖ = 0. Owed in the results document: why the bspline2 twins (v = 0) carry
  a larger meter than the translated legs. Mode F is pending on esmeralda; the K0 verdict waits
  for it.

**Ruling (2026-11-18, before any S4 number) — S4's same-state leg.** S4 is two checks: (i) the
low-g column, per particle, against the flip rule's map, in each mode; (ii) the S1 block driven on
the same affine oedometric stage-0 path in mode A and mode F, then `mpm stage`, at two rows of
`s4_lowg.json` (row 0 with p < Pmin, so the reset runs, and row 39). In (ii), both modes are within
rel 1e-8 of the FE record before and after the flip. Between the modes: if the pre-flip states are
bitwise equal, the post-flip σ and `state` must be bitwise equal; if they differ by round-off
(mode A builds ΔF from displacements, mode F from velocities × dt), the post-flip difference must
be at most 10 × the pre-flip difference (floor 1e-15 relative). Which branch ran is reported.

**K0 mode F, uncapped (2026-11-18, build `b94c9d75d`, esmeralda) — D23 triggered, not admitted.**
Every translated soil leg recorded post-flip floor events, while every twin recorded none:
SANISAND 8 (gimp) and 2 (bspline2) particle-steps, HS 8 and 16. By D23 (pre-registered) these runs
are **not admitted**, and the mode-F row re-runs with the bonded elastic cap (one cell, 20 kPa;
reference `k0_column_capped.json`), all five legs, both bases, so that A compares like with like.
The uncapped meters are kept as reported values (meter / twin): SANISAND 0.1513 / 0.0148 (gimp),
0.0205 / 0.0055 (bspline2); HS 0.0191 / 0.0142, 0.0173 / 0.0222; DP 0.0179 / 0.0152, 0.0070 / 0.0066.
On them, A would be 8.5 (gimp) and 2.9 (bspline2). They are recorded as a finding: cell crossing in
explicit MPM drives free-surface soil particles to the pressure floor, which the motionless twin never
reaches. Mode A had no post-flip floor event, and its pass stands.

**Rulings (2026-11-18) — S5 trigger, S2 HS, S8.**
- **S5 HS trigger γ = 6 → 10: accepted.** It is the input that provokes the refusal, not a band:
  the de-rotated increment at γ = 6 gives |Δε|² = 20.7 < 25, so it never tripped HS's check.
- **S2 HS after the surcharge: a pre-registered miss on both bases.** With the registered surcharge
  mechanism (`footing_mildcone`'s body force on the top particle row), the max σ_yy error is
  0.27 (gimp) and 0.58 (bspline2) of ρgl0 against 0.03, at the end of stage 0 and after the flip
  both pass. Diagnosis (232k-C, `s2_mpm_hs_diagnosis.json`, build `7b00fcf13`): the error is local
  to the loaded top cell; every row below it is within 0.013. It is the load carrier, not the
  material: a concentrated body force on one particle row is spread over the basis support, not a
  traction. Reported, not gated: an elastic cap with its weight cancelled gives 0.021 / 0.30, and
  a cap of the soil material 0.058 / 0.069. **Proposal S2a (switch to the cap) is declined as a
  gate change**, because it was proposed after the numbers. The SANISAND S2 leg runs with the same
  registered mechanism, and the cap variants are reported beside it. The miss goes to the program
  orchestrator before ready; the owner decides misses.
- **S8 bit for bit:** the 232j records were made with GCC on esmeralda, so the bit-for-bit re-run
  is done there. The MSVC re-run (L4 r1: up to 3.4e-8 relative, 89 against 88 failed attempts,
  same q_max to 7 digits) is reported as the compiler difference it is. The suite counts (615
  passed, 16 skipped, 6 xfailed, 0 failed) stand.

**K0 verdict (2026-11-18, capped mode F, build `15b109ad8`, esmeralda): SANISAND MISSES in mode F
on `gimp`; passes everywhere else.** (meter / twin; A = m(SANISAND) / m(DP))

| | mode A (uncapped, admitted) | mode F capped |
|---|---|---|
| gimp | 0.01429 / 0.01441 → A **0.992** pass | SANISAND 0.18557 (13 post-flip floor events), DP 0.02335 → A **7.95, miss** |
| bspline2 | 0.00273 / 0.00258 → A **1.058** pass | SANISAND 0.01616, DP 0.02434 → A **0.664** pass (no floor events) |

Capped elastic 0.0335 / 0.0285, HS 0.0182 / 0.0206 (A_HS 0.78 / 0.85), dp_mildcone 0.0277 /
0.0311. The gimp mode-F error is not at the free surface: it lies at Y ≈ 4.6–9.9 m, up to 0.39
ρgl0, in a cell-pair pattern. D23 has no second re-run, so the capped run is the row's measurement.
**By the pre-registered rule, SANISAND stops at K0** and the miss goes to the owner. Before the
owner decides, the K0 row is diagnosed (re-runs of this one case only; no other SANISAND MPM
case runs). HS continues.

**K0 miss — diagnosis (2026-11-18, 232k-C, build `7b00fcf13`, harness `dfb117de5`; reproduces
0.18557 exactly).** Conclusion (ii), a numerical interaction, not a code defect.
- The column is clean at the end of the post-flip hold. The undamped translation (D21a) injects
  ±5–15 kPa of explicit-GIMP crossing noise. From t ≈ 9 s, the two particle rows that share a
  cell split: p 66 / 66 → 27 / 104 kPa (Y 5.625 / 5.875), 47 / 47 → 2 / 96 (Y 7.125 / 7.375).
  This is GIMP's alternating, grid-invisible two-row stress mode at ppc 2. SANISAND's
  p-dependent stiffness and plastic flow lock it in; the settle does not undo it. Floor events
  (p clamped at 0.101 kPa) occur in the translation, at initial Y 9.12, 7.62, 9.87, 8.62.
- Probes (this case only): dt halved 0.1117 (not a time-step effect); SANISAND kept in stage 0
  0.0335, equal to elastic (the plastic stage is the amplifier); bspline2 0.0162 (noise ±3–5 kPa,
  no split); damping kept on during the translation is invalid as a probe (it stops the column).
  Engine paths checked: the particle stress equals the material stress exactly; the stage walk's
  refresh runs once, before the translation.
- Open point for the owner: whether D21a's undamped translation is itself a measurement choice
  here. No valid damped-translation probe exists, because FLAC damping brakes rigid motion.

**Owner decisions (2026-11-18, asked directly in the 232k session; also sent through the program
orchestrator).**
1. **K0 miss: SANISAND is admitted in mode A on every basis, and in mode F on B-spline bases
   only.** SANISAND in mode F on `gimp` or `linear` is refused loudly, and the message cites K0.
   S1–S6 continue for SANISAND under this rule (mode-F legs on `bspline2`). HS is admitted
   everywhere (capped mode-F A_HS 0.78 / 0.85). The K0 gimp mode-F record stays as the evidence.
2. **S2 miss: recorded as a strict-xfail miss with its diagnosis**; the carrier is #1110. The
   SANISAND S2 leg runs with the same registered mechanism and is recorded the same way if it
   misses.

**Rulings (2026-11-18, SANISAND rows on build `7c932089c`).**
- **S4 low-g, g 0.5 → 0.25: accepted.** The freeze fixed the requirement (at least one reset
  particle at the flip), not g. At g = 0.5, mode A's gimp column put both top-cell rows at p =
  0.159 kPa, above Pmin, so no particle reset. S4 (ii) took the fallback branch: row 0 pre-flip
  2.2e-16, post-flip 0 (both at −Pmin·I); row 39 3.4e-12 before and after. Not widened.
- **S1 SANISAND 3D mode A (triaxial 3.2e-6, oedometer 1.06e-8 at step 12): a pre-registered
  miss.** Step 12 lies before the FE's own switch step (13). Diagnosis (232k-C): mode A's
  particle strain carries 1.3e-12 of round-off from the constrained-displacement path, against
  7e-17 in mode F. ModifiedEuler's adaptive substep sizes amplify it about 10⁶× while the substep
  counts are equal (5 and 4). Mode F holds 3.4e-10 at the same step, and the other 22 of 24 legs
  pass. Both legs are recorded as strict xfails; the miss goes to the owner at ready-flip. The
  band does not change.
- **S9:** the MPM mutation gate is dispatched on CI (`ladruno_mutation.yml`, family MPM, run
  44318604262, head `42bbefac6`).

**Ready-flip critic (2026-11-18, Fable · high, at `926d27153`): AMEND.** Each finding the
orchestrator relied on was verified in-tree:
- **C1, verified (orchestrator).** In both mode-A K0 records, SANISAND's back-stress never moves
  across the translation (max |Δα| = 0.0 over 160 particles; α_yy = 0.5700358 everywhere). The
  stage-0 state sits on the cone axis, and an oedometric perturbation keeps it there. The same
  holds in the passing capped mode-F bspline2 record (0 of 160 moved). **The admitted K0 passes
  therefore measure SANISAND's pressure-dependent hypoelastic response under crossing, not its
  plasticity.** In the failing capped mode-F gimp record, α moved in 70 of 160 particles (max
  0.58) and e by up to −0.0041. Plastic flow was engaged there, but which came first, the
  plasticity or a p-dependent elastic instability, is not separated (C2).
- **A2, verified by reading:** `mpm stage` passes any s, and SANISAND's `Elastic2Plastic` runs
  only on s = 1.
- Others (A1, A3–A5, B1–B4, C3, D) are accepted as listed in the critic's report and are fixed
  in the AMEND round.

**New gate K0p — the plastic cell-crossing meter (pre-registered 2026-11-18, before any K0p
number).** It closes C1.
- **Case:** K0's capped column (D19a/D21a/D23 cap). After the flip and the hold, a stage-1
  pre-shear: SANISAND's `poissonRatio` is set to 0.05 (the TIMs ν trick, through the stage/parameter
  route) and gravity is raised by 30 % (mode A: 10 steps; mode F: a 1 s ramp and a 0.5 s settle).
  Then K0's hold, translation and settle are unchanged.
- **DP leg:** the same staging, with K and G for ν = 0.05 at the same E, through DP's
  `bulkModulus` / `shearModulus` parameters.
- **References:** 232k-V's FE column with the identical staging, for both materials.
- **Validity (checked before the meter is read):** at least 50 % of SANISAND particles must have
  α moved by the pre-shear (against the post-flip state); otherwise the leg is not admitted and
  goes back to the orchestrator before any meter is read. Reported, not gated: Δα and Δe during
  the translation, against the twin.
- **Gate:** A_p = m(SANISAND, K0p) / m(DP, K0p) ≤ 2, or m(SANISAND, K0p) ≤ 0.01, on every
  admitted combination (mode A gimp, mode A bspline2, mode F bspline2, mode F bspline3). Post-flip
  floor events make a leg not admitted, with no further re-run, and it is reported as a miss.
  **A miss goes to the owner** and may reopen the K0 admission decision.
- **bspline3** also runs K0 capped mode F (C3), because it is admitted for SANISAND in mode F.

**DP elastic matching, dated (B-row note):** the gated DP leg uses SANISAND's stage-0 K and G
(ruled 2026-11-17, before any MPM number, so the ratio compares like elasticity). In every record
the matched DP's meter is at or below `dp_mildcone`'s, so the choice does not flatter SANISAND.

**Rulings (2026-11-18, before any option-leg MPM number) — B3's option legs.** 232k-V's references
are `s1_onepoint_options.json` (36 legs, `d935310b0`, build `b94c9d75d`).
- **SANISAND `-implex` (run with `-maxSubsteps 1000`, which it requires):** with every DOF
  prescribed, it commits exactly the scheme-1 state, bit for bit on all 6 legs, because IMPL-EX
  changes only the trial stress the global Newton sees. The one-point leg is therefore kept only
  as an equality check: at particles it must equal the scheme-1 record bit for bit. The option is
  admitted only with a boundary-value leg: the K0p column in mode A on gimp with `-implex`,
  against 232k-V's FE capped column with `-implex` on the same staging, gated at σ RMS ≤ 0.02 ρgl0
  (S2's bar). It cannot simply be refused, because S5's abort leg uses it.
- **HS `-sigmat`:** triaxial, oedometer and shear never go tensile, so 232k-V's added `tension`
  path (lateral stretch, p held at +5 kPa by the cutoff) is the gated leg.
- **SANISAND IntScheme 2, shear legs:** the FE reference's own Gauss points part by 1.4e-2 (3D,
  from step 61) and 5.2e-2 (plane strain, from step 21). After the S1 switch step, the leg passes
  when every MPM value lies inside the FE's Gauss-point envelope [min, max] widened by 1e-3
  relative. Before the switch, 1e-8 still applies. Its triaxial and oedometer legs keep the plain
  S1 rule.
- **K0p tolerance (232k-C):** mode A NormDispIncr 1e-8 in the K0p pre-shear and after it, for
  every leg (DP included), because SANISAND's residual stalls at 6.2e-10. Accepted before any K0p
  number. K0 keeps 1e-10.

**Rulings (2026-11-18, option legs on build `f235a001f`).**
- **SANISAND `-implex` equality: compared at the material's committed response.** The FE record
  stores the material's committed stress, so the like-for-like particle quantity is the particle
  material's committed `stress` and its 26-entry state. Those equal the scheme-1 run bit for bit,
  every step, on all 12 legs and both modes. This reads the ruling; it does not widen it. The
  particle's own `sigHat` keeps the stress returned at the trial call, which under `-implex` is the
  extrapolated stress the step was equilibrated with (as an FE element's internal force uses).
  That is consistent with IMPL-EX, but particle stress output then differs from the material's
  committed stress, by 0.035–0.233 relative from the first plastic step. It is recorded as a quirk
  fragment and a guide note: which stress particle output shows under `-implex`. No C++ change.
  The `-implex` boundary-value leg passes: σ RMS 0.01862 ρgl0 against 0.02, with α moved at
  160/160.
- **SANISAND IntScheme 2 shear, the post-switch envelope: a pre-registered miss.** The legs are
  outside the FE Gauss-point envelope (an over-wide GP 1 ± spread) at 26/110 (ps F), 26/70 (3D A)
  and 9/70 (3D F) post-switch steps, worst 1.71×; ps A is inside. Before the switch every leg holds
  1e-11. Diagnosis (232k-C): from the switch step the 8 Gauss points take different CPPM branches,
  and a particle with its own round-off takes its own. Eight points sample the branch set; they
  do not bound it. Recorded as a strict xfail with `s1_options_diagnosis.json`; the miss goes to
  the owner at ready-flip.

### 232k-V — FE references (opus · high; never reads the MPM soil C++)

```text
<header>  ADR sections: §6 (the materials table), §8 (the cell-crossing meter row, the footing row
and its 232f / 232j amendments), §9 phase 5, §11 (the value proposition), and the amendment
"232k kickoff". Your PR: #<pr>.
Branch: work detached on origin/wp/232k-mpm-soil-models; commit; `git pull --rebase origin
wp/232k-mpm-soil-models`; `git push origin HEAD:wp/232k-mpm-soil-models`. Another worker pushes
C++ to the same branch. You touch only tests/mpm_soil_reference.py, tests/test_mpm_soil_reference.py,
tests/data/mpm/soil/*.json and the reference blocks of tests/mpm_soil_cases.txt (create it; the
C++ worker reads it and adds the MPM blocks).
Independence: read nothing under SRC/domain/pattern/ladrunoMPM/. You may read and run the fork's
FE elements and materials, and tests/mpm_implicit_reference.py's fe_footing (you extend it).
Read the "232k" section of .claude/skills/ladruno-mpm/references/wp-briefs.md first: the facts,
K1–K9 and the gate table bind you. Never widen a band.
Binary: <pyd path>, built by the orchestrator; print ops.ladrunoBuild() into every record.

ROUND 1 — report before running anything long (compactly, plus a plan):
  - the two decks, quoted with file:line (SANISAND `_build_confined`, HS oedometer/footing), in
    the units the MPM cases use; the stage sequence each deck uses (command, id, theInt/theDouble);
  - for S1: whether a fork FE element drives the same hypo kernel entry as the particles
    (`-geom hypo`, ADR-79): quote it, or say small strain applies;
  - the FE column (K0, S2) and footing (S3) models: element, B-bar, mesh = the MPM grid, staging,
    ladder; and a cost estimate per run (use the M0b ratio, 341 / 647 against DP, and your own
    timing of one stage-1 FE step);
  - anything in the gate table you consider unreachable by the FE itself (as 232f's footing was),
    with the number that shows it — before any MPM number exists.
ROUND 2 — on the orchestrator's "frozen":
  1. K0 references: the FE column σ_xx(Y), σ_zz(Y) for each material, at the end of stage 0, after
     the flip and after the hold; JSON with the build hash.
  2. S1 one-point drivers: triaxial, oedometer, 3-cycle isochoric shear, both materials, 3D and
     plane strain; the strain paths written so the MPM harness can impose the same ΔF.
  3. S2 FE column with surcharge; S3 FE B-bar footing r1 / r2 (r3 if the freeze says so) with the
     K9 ladder, q(s) at s/B 0.01 / 0.02 / 0.05, failed attempts, relaxed steps, wall time.
  4. tests/test_mpm_soil_reference.py: shape and closed-form checks; never against MPM.
Long FE runs: give the orchestrator the command; it launches them on esmeralda. Nothing over
10 min yourself. python3.12; ruff F811 clean; the fork-checklist gates before every push. Report
per the Worker rules.
```

### 232k-C — soil particles in C++ (opus · high; a different agent from 232k-V)

```text
<header>  ADR sections: §4 (W1–W17, especially W9, W12, W14, W17), §5.2 step 6, §5.3 and its
amendments, §6, §8 (the meter row, the P5 refusal row), §9 phase 5, §11, and the amendments
"232j" and "232k kickoff". Your PR: #<pr>.
Branch: work detached on origin/wp/232k-mpm-soil-models; commit; `git pull --rebase origin
wp/232k-mpm-soil-models`; `git push origin HEAD:wp/232k-mpm-soil-models`.
Read the "232k" section of .claude/skills/ladruno-mpm/references/wp-briefs.md first: the facts,
K1–K9 and the gate table bind you. Never widen a band.
Independence: read tests/mpm_interface.md, tests/mpm_implicit_interface.md,
tests/mpm_bspline_interface.md, tests/mpm_antilocking_interface.md and the cases files. Never read
tests/mpm_reference.py, tests/mpm_implicit_reference.py or tests/mpm_soil_reference.py.
Context: #1095, #1096, #1098, #1103, #1106 and #1107 touch code near yours. Do not fix them unless
your change rewrites that code; never regress them.

ROUND 1 — stop and report after it (the orchestrator freezes it):
  tests/mpm_soil_interface.md, at most ~3 pages, deciding with code anchors quoted:
  - K1: the admission rows for both materials; each option admitted (with its test) or refused
    (with its message); IMPL-EX's `ops_Dt` at particles in each mode.
  - K2: the thread rule, and what non-allowlisted materials get today.
  - K3: whether HS `-sig0`/`-sig03` is admitted, and why.
  - K4: the stage-flip mechanism for both modes; why no particle can miss SANISAND's
    Elastic2Plastic reset or HS's 0→1 seeding; the process-static warning.
  - K6: the deterministic refusal trigger per material, and the abort path you exercise.
  - K7: the SOE refusal list.
  - K8: whether the output must change.
  - The K0 meter: v and the step for each mode, the inertia check (at most 1 % of ρ g l0 in mode
    F), the domain height that allows at least 4 cells of translation, the run cost per material
    from the M0b ratio, and how the harness queries particle σ and SANISAND's e and α.
  - The cases file tests/mpm_soil_cases.txt (232k-V adds the reference blocks; you add the MPM
    blocks) and the test files, with each one's Zone-A cost.
ROUND 2 — on the orchestrator's "frozen":
  Implement K1–K4 and the meter harness first, batching edits; ask the orchestrator for each
  build (all five targets) and each mutant build; never start build.bat yourself. The K0 meter is
  the first soil MPM number: report it and stop for the orchestrator's verdict. Then S1–S10.
  Tests tests/test_ladruno_mpm_soil_*.py (zone_a within its time budget). The full K0, S2 and S3
  runs are the warrant run, which the orchestrator launches on esmeralda. Results JSON under
  tests/data/mpm/soil/ carry ladrunoBuild, the counts and per-row values.
  Classic Tcl for S5 and S10. Registrations per fork-checklist.md: the ledger fragments
  WP-232k-mpm-soil-models.md (implementations; vanilla rows and `// Ladruno` markers for any
  upstream file), a banner line, the guide (Ladruno_implementation/232_ladruno_mpm_guide.md: the
  soil rows, staging, the floors as the owner's, cost, serial), stamps.
  Draft the ADR amendment text in your report; the orchestrator writes it.
Done when: every gated row is green (or a reported miss with diagnosis); the reported rows are in
Ladruno_implementation/232k_mpm_soil_models.md; the ci/ gates are clean; ladrunoBuild matches your
head on the exe and the pyd. Report per the Worker rules.
```

## 232l — phase 6: two-phase particles, stabilized equal-order (mode A) against semi-implicit (mode F)

Kickoff 2026-11-18 (orchestrator, Opus 5.5, from the owner's `/ladruno-mpm 232l`). Branch
`wp/232l-mpm-two-phase`, one draft PR for the WP. Base `ladruno` at `cfe478254` (232k #1108
merged; the last release is `ladruno-v20261118`, 232i + 232j). ADR §9 phase 6 and §8's row
"Terzaghi + Mandel on particles (+ TIMs' first-settlement diagnostic)". The ADR carries
"Amendment (232l kickoff, 2026-11-18)", written with this section and before any two-phase MPM
number. Done when the gate table below is green (or each miss is reported with its diagnosis,
never a widened band), the warrant package is in the PR, and the ADR carries "Amendment (232l,
<date>)" with the route comparison and the §6 table's two-phase column filled.

**Facts checked at kickoff** (source-verified on `cfe478254`; the workers re-quote, never recall):
- **The kernel is reusable at a point.** `SRC/element/ladrunoUP/LadrunoUPKernel.h` is pure (no
  OpenSees dependency, `:31-38`). `addQ` (`:87`, Q = ∫Bᵀ α m N_p dV), `addH` (`:104`), `addS`
  (`:120`), `addHtilde` (`:136`, into the damp p-p slot, S* = S + H̃), `addFseep` (`:153`) take
  (N, ∇N, dv) and accumulate into caller-zeroed buffers. Two catches: `stabAlphaAuto(h, K, G, α₀)`
  = α₀h²/(K + 4G/3) (`:175-178`) needs a length h, which a particle lacks (FE uses the longest
  element edge, `LadrunoUPShapes.h:67`); `dofMap` (`:203-216`) assumes p last on each node. The
  overlay already calls the kernel outside an element (`LadrunoPorousOverlay.cpp:642`, `:658-671`).
- **LadrunoUP's blocks** (ELE 33017; ndf = ndm + 1 for equal order, `OPS_LadrunoUP.cpp:195-199`;
  the nodal DOF is p itself, ṗ from the velocity slot, `LadrunoUP.cpp:1681`, `:1704-1705`):
  tangent [K, −Q; 0, H] (`:1360-1408`); damp [C_Ray, 0; Qᵀ, S+H̃] (`:1450-1503`); mass [M, 0; 0, 0]
  (`:1505-1521`); resisting force [∫Bᵀσ′ − Qp − body; Hp − f_seep] (`:1523-1526`). Sign: σ = σ′ −
  α m p, tension-positive σ, compression-positive p (`:2235-2236`). Unsymmetric: ProfileSPD
  silently drops a block (quirk `LEGACY-symmetric-storage-solvers-silently-drop-one-u-p`). Defaults:
  α 1, Ks −1 (incompressible grains), `-stab auto` α₀ 0.25, `-dynSeepage` off.
- **Mode A cannot carry p today.** Grid nodes are built with ndf = ndm as a literal
  (`LadrunoMPMImplicit.cpp:885-886`); `LadrunoMPMPoint::getNumDOF` returns `nen * ndm`
  (`LadrunoMPMPoint.h:188`; the header says every grid node has ndf = ndm, `:32`). Mode A admits
  Newmark, HHT and GeneralizedAlpha (`LadrunoMPMImplicit.cpp:403-416`) and, quasi-static,
  `LoadControl` only (`:433-437`); symmetric storage is refused with an unsymmetric tangent
  (`:469-490`).
- **Mode F has no scalar field.** `Particles` (`LadrunoMPMCore.h:531-548`) carry id, body, mat,
  flags, m, V0, lp, x, v, V, F, R, eps, sigHat, sig, sig0, a. Grid arrays `gm, gp, gfi, gfe, gv1,
  ga, gvs` are sized nN or nd·nN (`:1141`, `:1179-1183`). `advance()` at `:785`: P2G `:797`, grid
  update `:873`, MUSL `:903`, commit `:1016`, G2P `:1026`. There is no linear solve in the engine.
- **The overlay is the fork's semi-implicit precedent** (ADR-73; `LadrunoPorousOverlay`, pattern
  tag 33022, `classTags.h:649`). Its own p vector on FE nodes, its own CSR H, S*, L and a
  Jacobi-preconditioned CG (`LadrunoPorousOverlay.cpp:887-982`). Fixed-stress rate form, solid
  first: (S* + L + Δt H) p = (S* + L) p₀ + L Δp_ref − Qᵀ Δu + Δt f_seep (`.h:41-55`), with
  L = α²/K_dr by default (`.cpp:602-629`). `-fluidUpdate explicit` is its explicit lane. It meshes
  T3, Q4 and H8 cells only (`.cpp:229-231`), so it cannot be pointed at particles as it stands.
- **No porous material is admitted** at particles (`admitMaterial`, `LadrunoMPMPattern.cpp:409-504`);
  PDMY, PIMY and FluidSolidPorous fall to the generic refusal (`:431-438`).
- **Contract 2** has no pore-pressure field (`LadrunoMPMIO.cpp:50-64`); `232a_mpm_contracts.md:636`
  reserves "a pore pressure in phase 6" as additive.
- **References in the tree.** Terzaghi: `tests/test_ladruno_up_element_analytic.py`
  (`terzaghi_series` `:89`, `terzaghi_U` `:98`; Q4 1×10, `-stab off`, dt 0.02; p gates 0.15 / 0.02
  / 0.01 / 0.005 at Tv 0.05 / 0.1 / 0.2 / 0.5, `:252-255`; |ΔU| < 0.02 at Tv 0.1–0.5, `:259-263`).
  The checkerboard index: `tests/test_ladruno_up_element_equiv.py` B4 (`:332-345`, `:441-455`;
  CB_lap(off) ≥ 0.5, CB_lap(auto 0.25) ≤ 0.3, ratio ≥ 3). **Mandel is not in `tests/`**: ADR 232
  `:181` cites the TIMs C0-up result (peak 1.0754 against 1.0757) from outside the tree, and ADR-86
  O1 proposes the oracle. The 1.71× first settlement appears only at ADR 232 `:171`.
- **Quirks that bind u-p runs:** honest-p LadrunoUP under central difference is unstable (no p
  mass); `-body` is an acceleration in LadrunoUP; the contact handler guards ndf 3 on every node;
  a staged non-zero pressure SP added mid-analysis converges to a wrong state under Transformation.

**Model and effort, re-decided at kickoff.**
- C++ worker 232l-C: opus · high. Both routes, sequentially (route E first): the grid pressure DOF
  in mode A, the particle u-p element, the particle pressure state and its projection, route S in
  the mode-F engine, the refusals, restart, the harness.
- Verification worker 232l-V: opus · high, a different agent. The numpy oracle (particle u-p
  assembly, the pressure projection, one route-S step), the closed forms (Terzaghi, Mandel,
  hydrostatics) and the FE LadrunoUP references on the same grids. It never reads the MPM C++.
- Ready-flip critic: fable · high, plus `/code-review high`: the review of record (ADR-87 D4).
- Runs: esmeralda for anything over 10 min. A fresh `git clone --depth 1 --branch
  wp/232l-mpm-two-phase` into `~/ladruno_build_test/OpenSees_232l`; never touch
  `~/ladruno_build_test/OpenSees`; never overwrite a loaded `.so` in place. The orchestrator
  launches every build and every long run, and deletes the clone and run folders after the merge.

**Decisions fixed at kickoff** (a worker may object in its Round-1 report; the orchestrator
decides):

- **U1 — scope.** Saturated Biot u-p, single-point particles, zones I/II. Out: unsaturated,
  double-point, u-U, porous materials (PDMY, PIMY, FluidSolidPorous stay refused). The skeleton
  material is any admitted effective-stress material (§6 table); the gates use ElasticIsotropic
  and DruckerPrager, the soils are reported (R).
- **U2 — route E, the grid pressure DOF (mode A).** Grid nodes under a two-phase body carry
  ndf = ndm + 1, p last (LadrunoUP's `dofMap`). Round 1 decides how nodes reached only by
  single-phase particles are handled (uniform ndm + 1 with the stray p fixed, or mixed ndf) and
  quotes what the numberer, the handler, `renormalize` empty support and the B-spline image
  ghosts do with a p component. A p-row with no two-phase support must never reach the solver
  singular: it is fixed or absent.
- **U3 — route E, the particle element.** The particle calls `addQ`, `addH`, `addS`, `addHtilde`
  and `addFseep` with its own N, ∇N and V_p, and places the blocks as `LadrunoUP.cpp:1360-1526`
  does. The stabilization length is the grid spacing h, on every basis; α₀ and `-stab off|auto|α`
  as LadrunoUP parses them. `-dynSeepage` stays off (its quirk). Kf, n, ρ_f, k (or k_H with γ_w),
  α and Ks are per two-phase body, with LadrunoUP's flag names and defaults. Porosity is constant
  in phase 6 (gates are small strain); Round 1 says what a J-update would need.
- **U4 — the pressure lives on the particles.** The grid is reset every step in both modes, so
  each particle carries p (and ṗ in mode A, for Newmark's re-seed in `domainChanged()`, W1). Round 1
  picks the projection to the grid (volume- or mass-weighted, or a local least-squares) and the
  update back (incremental, FLIP-like, or total, PIC-like), both checked against the oracle. The
  projection's diffusion is measured on a no-motion column (reported, R).
- **U5 — integrators.** Two-phase mode A runs Newmark (HHT and GeneralizedAlpha only if a test
  admits them), like LadrunoUP. A two-phase body under a static analysis is refused loudly (no
  rate terms, so no consolidation). Central difference and every mode-A explicit path are refused
  with a two-phase body (the honest-p quirk).
- **U6 — route S (mode F).** An explicit MUSL skeleton step and an implicit pressure solve on the
  active grid each step. Round 1 picks, with a written argument quoting its sources:
  (a) ADR-73's fixed-stress rate form moved onto the grid (the overlay's scheme and its CG, which
  the fork has measured), or (b) the fractional step of Berkeley geomechanics/mpm (MIT; source may
  be read and cited). Round 1 states the scheme's time-step limit (the drained skeleton wave
  speed, not the undrained one, is the point of a semi-implicit route) and how the engine solves
  the pressure system (an engine-owned CG on the active nodes, as the overlay has, or an OpenSees
  SOE). The overlay itself is not reused as an object: it meshes FE cells only.
- **U7 — pressure boundary conditions.** Drained (p = 0) and prescribed-p faces as grid
  conditions on the p component, host-owned SPs in mode A (232f), engine-applied in mode F.
  Impervious is natural. On B-spline `fix` faces, the p ghost is an image: odd for a drained face,
  even for an impervious one (232i's method). Free-surface drainage at a particle boundary that is
  not a grid face is out of phase 6 (reported if met); every gated case puts its drained faces on
  grid lines.
- **U8 — loads.** Gated cases load through grid conditions or a carrier body, never the
  `footing_mildcone` body force on one particle row, which #1110 showed is not a traction. Round 1
  picks Terzaghi's top load and Mandel's rigid frictionless plate (a stiff impervious carrier
  block, or a host-owned tie of the top nodes' vertical DOF), and 232l-V's FE reference uses the
  same mechanism.
- **U9 — refusals.** Loud refusal for: a two-phase body with a symmetric-storage SOE (both
  routes are unsymmetric unless Round 1 shows otherwise); a static analysis (U5); central
  difference in mode A; a porous material at a particle; `mpm antiLocking fbar` with a two-phase
  body unless Round 1 shows the composition with a test (LadrunoUP's own answer is `-formulation
  bbar`); an initial-stress offset on a two-phase particle (Q2); a two-phase body with threads
  above 1 (serial, honoured as 1 with one warning or refused, as 232k's K2 rule does).
- **U10 — staging.** A two-phase body starts from zero excess pressure in the gated cases (no
  gravity). Hydrostatic initialization (p = γ_w (H − Y)) with gravity is gate T4. Soil stage flips
  on a two-phase body use 232k's `mpm stage` walk unchanged.
- **U11 — contracts.** Contract 2 gains the additive `PORE_PRESSURE` field that
  `232a_mpm_contracts.md:636` reserves, only if Round 1 quotes that it is additive with no format
  bump the readers would reject. Otherwise it goes to T. apeGmsh reader work is queued with T, not
  done here. The gates read p through `mpm` queries.
- **U12 — restart.** The database pack carries p (and ṗ) and the body's fluid constants; a pack
  version bump; older packs are refused with a two-phase body.

**Pre-registered gates** (fixed here, before any two-phase MPM number; a band is never widened
after a run, a miss is reported as a miss with its diagnosis). References are closed forms and
the fork's own LadrunoUP on the same grid, time step and integrator — never MPM. "FE error" below
means LadrunoUP's own error against the closed form on that grid, Δt and Newmark pair; MPM may not
be worse than twice it, nor worse than the fixed floor. Both quantities are reported.

| Row | Gate |
|---|---|
| **T0 oracle match — runs FIRST** | 232l-V's numpy oracle, from `tests/mpm_twophase_interface.md` alone: (i) one particle's u-p blocks and residual; (ii) the pressure projection and update (U4) over 3 steps with motion; (iii) 10 route-S steps on a 4×4 grid. The C++ matches each to rel 1e-9. No other two-phase MPM case runs before T0 passes. |
| **T1 FE identity (route E, mode A)** | Linear basis, particles at the 2×2 (2D) / 2×2×2 (3D) Gauss points with V_p = the Gauss weight × detJ, small strain (`-geom` off at both sides), ElasticIsotropic and DruckerPrager, `-stab off` and `auto`, h = grid spacing = element edge. From a common non-zero state (u, p, ṗ prescribed), the assembled tangent and residual (`printA` / `printB`) equal LadrunoUP Q4 / H8 on the same mesh to rel 1e-12 in the Frobenius / 2-norm; the first Newmark step's u and p equal it to rel 1e-10. |
| T2 Terzaghi, route E (mode A; `gimp`, `bspline2`) | 232l-V's column (the `test_ladruno_up_element_analytic.py` parameters, quoted; a B-spline grid is 2 cells wide), drained top on a grid line, impervious base, step or short-ramp load (U8), Newmark γ 0.6 / β 0.3025 as the FE test uses. Observables at Tv 0.1, 0.2, 0.5: max_z \|p − p_exact\| / p₀ and \|U − U_exact\|. **Gate:** each ≤ max(2 × FE error, 0.02). Tv 0.05 reported (the step transient, as the FE test treats it). `linear` reported. |
| T3 Mandel, route E (mode A; `gimp`, `bspline2`) | Plane strain, rigid frictionless plate (U8), lateral drainage on grid lines; parameters chosen by 232l-V so the closed-form Mandel–Cryer peak is ≥ 1.05 p₀. Observables: p(0, t)/p₀ at five times 232l-V fixes in Round 1 (the peak among them). **Gate:** each ≤ max(2 × FE error, 0.02) against the closed form, and the MPM peak ≥ 1 + ½ (closed-form peak − 1). |
| T4 hydrostatics + effective self-weight (mode A; `gimp`, `bspline2`) | A saturated column under gravity, drained top at p = 0, run to steady state. **Gate:** p within 0.01 γ_w H of γ_w (H − Y), σ′_yy within 0.03 ρ′ g H of closed form (the S1 self-weight bar), at every particle. |
| T5 checkerboard (mode A, route E; and mode F, route S) | ADR-71's B4 footing (`test_ladruno_up_element_equiv.py:332-345`) on particles at the B4 grid, ppc 2, `gimp`. **Gate:** CB_lap ≤ 0.3 for route E `-stab auto` 0.25 and for route S; route E `-stab off` ≥ 0.5 (the test must see a checkerboard). The FE's own CB values are reported beside. |
| T6 Terzaghi and Mandel, route S (mode F; `bspline2`; `gimp` reported) | T2's and T3's cases with a load ramp of at least 20 undrained wave transits (Round 1 states it), no damping during consolidation, read at the same Tv. Reference: the closed forms, and the FE error of LadrunoUP under Newmark with the same ramp. **Gate:** as T2 and T3. |
| T7 time step (route S) | The scheme's stated Δt limit (U6): stable at 0.9 × the limit for 2000 steps on T6's column, unstable or refused at 1.5 ×. The undrained CFL that a fully explicit scheme would need is reported beside it. |
| T8 refusals and options | Every U9 refusal, loud, in both modes where it applies; U2's stray-p rule tested; `mpm info` reports the body's route, fluid constants and stabilization. |
| T9 restart (mode A) | The database round trip with two-phase particles mid-consolidation: the continued run equals the uninterrupted one bit for bit. |
| T10 unchanged answers | The whole existing MPM suite passes unchanged (counts reported), and a single-phase body in a model with no two-phase body is bit for bit 232k's answer (L1 and the S1 triaxial). |
| T11 mutation | The MPM family's ZERO and SCALE scores at or above 232k's 0.500 and 0.398. Plus a Zone-A two-phase oracle (T1 at one cell) that goes red if Q or the p projection is skipped. |
| T12 engines | Classic Tcl and Python give the same T2 answer at small size. |
| R reported, not gated | **The route comparison:** the TIMs first-settlement ratio u(0⁺)/u_undrained for route E at α₀ ∈ {off, 0.1, 0.25} and for route S (TIMs' C0-up FE: 1.71 with stabilization, 0.94 without but a 1.35 p₀ checkerboard); CB index; cost per step and Δt of each route against LadrunoUP. The projection's diffusion on a no-motion column (U4). A two-phase cell-crossing meter: T4's column translated through four cells (232k's K0 machinery), p error against hydrostatic. SANISAND and HS undrained one-point cyclic shear at a two-phase particle against LadrunoUP's one element. |

**Order.** Round 1 (both workers, in parallel) → the orchestrator's freeze → 232l-V's oracle and
232l-C's route E → **T0 (i, ii) and T1 are the first two-phase MPM numbers** → T2–T5, T8–T12 on
route E → route S with T0 (iii) first → T6, T7 → the warrant run on one build.

**Freeze (2026-11-18, orchestrator, on `tests/mpm_twophase_interface.md` @ `6401e5ff9`), before
any two-phase MPM number.** P1–P13 are frozen as written. Verified in-tree before freezing:
`FE_Element::setID` returns −3 on a DOF-count mismatch (`FE_Element.cpp:352-358`), so P4's uniform
ndf + 1 with zero p rows is required, not optional; Newmark re-seeds the committed accel of every
DOF (`Newmark.cpp:396-416`); ADR-73's §12 P0 item 3 records the rate form as "CD-unstable at any
Δt" and the L = 0 lane at exactly 1.000× the undrained pencil (`73_…adr.md:1078-1082`); the
contracts doc reserves the field as additive (`232a_mpm_contracts.md:636`); `MPM_PACK_VERSION = 4`
(`LadrunoMPMImplicit.cpp:1533`); mode A has only the hypo path (`LadrunoMPMPoint.h:44-49`). The
orchestrator re-derived route S's step 3 from LadrunoUP's blocks (momentum with p^{n+1} implicit,
Qᵀv₁ + S*(p − p̂)/Δt + H p = f_seep): it is exact and the operator is SPD. Rulings:

- **A1 accepted:** particles carry p, ṗ and p̈ (Newmark's re-seed reads all three). U4 reads so.
- **A2 accepted:** `mpm kinematics small | hypo`, default `hypo`, fixed per epoch. T10 adds: with
  `hypo` (the default), single-phase answers stay bit for bit. T0 and T1 run under `small`; T2–T7
  run under `hypo` (the shipped default), and `small` is reported beside T2 at one basis.
- **A3 accepted:** route S is the fractional step's structure (predictor → pressure → correction)
  on ADR-71's single-velocity u-p equations, an IMEX scheme. Berkeley's two-velocity scheme is cited,
  not ported. Its drained Δt limit is a claim, which T7 measures.
- **A4 accepted, with one change:** each new fold (P9's per-component map, P10's affine plate image)
  gets its patch check (drained elastic block under the plate: uniform σ′_yy, u_y = U at every face
  node, rel 1e-10) before any T3/T6 number. A failing patch check is a **defect to fix first**; only
  if it cannot be fixed in this WP do that basis's Mandel legs become a **reported miss with the
  diagnosis, raised to the program orchestrator** (the owner decides misses). They are never quietly
  demoted.
- **A5 accepted:** mode F has no Rayleigh, so route S's T5 leg runs B4 undamped. That is a stated
  difference from the FE reference, and the CB_lap ≤ 0.3 gate is unchanged.
- **A6 accepted:** T7's yardstick is the discrete drained pencil (`mpm criticalTimeStep
  drainedPencil`): stable at 0.9× for 2000 steps, unstable or refused at 1.5×. The undrained pencil
  is reported beside it.
- **Plate (P10) as Terzaghi's and Mandel's load: accepted.** 232l-V's FE references tie the top
  nodes' u_y with `equalDOF` and load the retained node. T2's 1D column under the plate is
  Terzaghi's uniform load.
- **`mpm pressureBlend` default 1 (incremental):** accepted; α_p = 0 is reported in the U4 row only.
- **232l-V's Round-1 numbers** (the FE errors that set the T2/T3/T6 bands, Mandel's parameters and
  times, and any FE-unreachable row) are ruled here when they arrive, before any MPM number on those
  rows. T0 and T1 do not depend on them.

**Rulings on 232l-V's Round 1 (2026-11-18, records @ `3a39b08f9`, build `b751dcbfe`), before any
two-phase MPM number.** The orchestrator read the T3, T4 and T6 records; each number below is
quoted from them.
- **T2 bands: every band is the 0.02 floor.** The FE errors at the GIMP points are at most 0.0102
  (p, Tv 0.1, `-stab auto`) and 0.0055 (U), so max(2 × FE, 0.02) = 0.02 throughout. The plate
  (equalDOF) gives the same FE answer as nodal forces to the last digit, and 1×10 equals 2×10. Tv 0.05
  (FE 0.11) is reported.
- **T3: the step load is replaced by a 5 s linear ramp, for T3 and T6 alike (case amendment; the
  band rule is unchanged).** Under a step the strip rings and the FE itself misses p(0, t) by
  0.05–1.13 p₀ up to the peak, so the row was unreachable by its own reference. The ramp is 52
  lateral undrained transits. Case: Terzaghi's soil with ν 0.1 (ν 0.2 peaks at only 1.059), half
  strip a = 10, b = 4, 10 × 4 cells. Closed-form peak under the ramp: **1.0781 p₀ at tv 0.078**.
  Times: tv 0.04, 0.078, 0.12, 0.2, 0.4. FE error ≤ 0.008, so the bands are 0.02, and the peak gate
  is MPM peak ≥ 1 + ½ (1.0781 − 1) = **1.039 p₀**. The step-load Mandel is reported.
- **Mandel's closed form:** the Cheng–Detournay / Abousleiman series, with tan αₙ = (1 − ν)/(ν_u − ν)
  αₙ, checked against an independent Laplace-domain solution inverted numerically (agreement 2.4e-11
  p₀). The papers' equation numbers are unverified (not opened), and the record says so. The Laplace
  check is the warrant.
- **T4: h = H/20, band unchanged at 0.03 (case amendment).** At h = H/10 the FE's σ′ is constant
  per element, and its error at the GIMP points is ρ′g h/4 = 0.025 ρ′gH, against a bar of 0.03.
  That bar would then test the FE's discretization, not the MPM. The 2 × FE rule would have widened
  it to 0.05, so the case is refined instead: at H/20 the FE gives 0.0125 (GIMP points) and 0.0144
  (Gauss points). h = H/10 is reported. p is exact in the FE at both (≤ 1.5e-8).
- **T5:** the FE gives CB_lap 0.603 (off) and 0.126 (auto 0.25), equal to the shipped B4 test. The
  gate is unchanged.
- **T6: the FE reference runs at route S's own Δt; ramp 5 s for Terzaghi too.** γ = 0.6 damps the
  slow modes per step, so the FE error depends on Δt: Terzaghi 0.003 → 0.011, Mandel peak 0.003 →
  0.019 as Δt goes 0.05 → 0.001. The band is max(2 × FE error at the MPM run's Δt, 0.02), named per
  leg. The interface's 2 s ramp leaves 0.0175 at Tv 0.1 (dt 0.002), too close to the floor, so the
  ramp is 5 s (amends P10's 20-transit note; still ≥ 20 transits).
- **The oracle's five questions go to 232l-C** as an addendum §7a to the interface, which it answers
  before T0 runs: the (i) dump's format and its DOF and support-node order; whether K is from the
  trial state; the GIMP weights after `renormalize`; M⁻¹'s fixed-component rule in route S; the
  first-step re-seed values. The oracle is written from §1 and §7a, never from the C++.
- **Two route-S points §1/§7a left open (ruled 2026-11-18, before T0 (iii) ran; binding on the
  C++ and the oracle alike).** (1) In mode F a node is **p-active iff it is mass-active (above the
  mode-F cutoff) and some two-phase particle has S^p > 0 there**. A sub-cutoff node, such as a ghost
  row with a weight of about 1e-7, is outside the pressure system, and its p does not enter G2P.
  This is the mode-F analogue of mode A's `renormalize` drop. (2) Under `kinematics small` in
  mode F, Δε = sym(Δt Σ_a v**_a ⊗ ∇S_a), with v** the conditioned second-projection velocity (the
  one MUSL builds L from). V stays V₀, σ′ is the material's at ε_n + Δε, and x moves with v₁.
- **Re-ruling of point (1) (2026-11-18, before T0 (iii) is gated).** 232l-V measured that the
  literal rule admits the T0 (iii) ghost row (m_a = 1.3e-8 to 2.6e-8 m_p, above mode F's 1e-10). Those
  rows are ill-conditioned (p = +44 000 kPa at step 3 against about 20), and including them moves
  particle p by 1.2e-3, v by 3.6e-3 and σ′ by 5.2e-3 after 10 steps. A quantity no CG reproduces to
  1e-9 is not gateable. **New rule, one for both modes:** in route S a node is **p-active iff
  m_a > c_m · m_max**, where c_m is mode A's cutoff (default 5e-2, set by `mpm massCutoff`, the
  test of `LadrunoMPMImplicit.cpp:741-753`), and S^p > 0 there. Each two-phase particle's S^p,
  ∇S^p are **renormalised over its p-active nodes** with `renormalize`'s formula
  (`:764-788`; B9 for B-spline images). A dropped node is therefore absent from the pressure
  system, the projection and G2P, and is never treated as drained. The u side is unchanged: mode
  F's 1e-10 cutoff, Q_(a,i),b = α V ∂_iS_a S^p_b with the renormalised S^p. The light-node
  correction then scales as the existing σ′ force does. This is mode A's P4 rule (S^p rescaled by
  the same sums) carried to mode F. Not a band change: T0 (iii) is gated at rel 1e-9 under it, and
  the oracle runs with `pcut` = c_m.
- **The pressure cutoff is its own knob (2026-11-18, 232l-V's flag on §7a Q4 @ `5307d4757`).**
  `mpm massCutoff` sets the u-side cutoffs (1e-10 in mode F, 5e-2 in mode A) and no longer
  touches route S's p cutoff. A mode-F deck that passed `massCutoff` would otherwise drag the p
  cutoff to 1e-10 and readmit the ill-conditioned rows. The p cutoff is `mpm pressureCutoff <c>`,
  default 5e-2, reported by `mpm info twoPhase`; T8 tests that `massCutoff` leaves it unchanged.
  In mode A the p rows already follow `renormalize` (P4), so there is no separate knob there.
- **R's first-settlement comparison runs on two decks (2026-11-18, before any MPM number; reported
  row, no gate moves).** 232l-V's LadrunoUP ratios (`r_first_settlement_fe.json`, b751dcbfe): on T2's
  soil (K_f/n ≈ E_oed) the storage block outweighs H̃, and the ratio is 1.01–1.05 for α₀ off–0.25 at
  dt 1e-3–0.2. On a stiff fluid (K_f = 2.2e6, s0 = 1.81e-5 m, dt 1e-3) it is 2.06 off, 16.7 at
  α₀ 0.1 and 25.8 at 0.25: TIMs' regime, magnified. The route comparison therefore reports both
  decks, so it can see the defect it exists to compare. Both are on the quasi-static deck (ρ = 2e-6;
  on T2's ρ = 2, u(0⁺) is undefined while the compression wave transits), each MPM leg against the
  FE leg at the same dt and stabilization.

**Route E on build `fd81cbdd3` (records `25cc9b69e`, diagnostic `13024db9f`).** Pass: A4 patch checks
(≤ 1.6e-12), T3 Mandel 4/4 (≤ 0.0117 against 0.02; peaks 1.079–1.085 against 1.039), T5 (CB_lap
0.095 auto, 0.621 off), T9 bit for bit, T12 to 1e-12, T8 except the stray-p rule, and T2's settlement
(≤ 0.006). **Misses, on the particle-carried pore pressure:**
- **T2:** 0.089–0.111 p₀ at Tv 0.1 (0.028–0.036 at Tv 0.5) against 0.02.
- **T4:** 0.029 (gimp) and 0.055 (bspline2) against 0.01.

Diagnostic (reported, never gated): the grid field read at the particle points meets every T2 band
at Tv 0.1–0.5 (0.0008–0.0066; gimp at or better than LadrunoUP's 0.008–0.0095), and T4 gimp's field
is exact to 1e-4. The miss is the particle-minus-field residual, which the incremental update never
reconciles with the pinned drained-face nodes. Projected to the grid, it is 70–75 % visible over all
nodes and 4–8 % over the free nodes in T2. In T4 it is also visible on free nodes (0.019 projected),
so it enters the solve every step: a scheme defect, not an output artifact.

**Defect fixes ruled by the orchestrator (no band or reference moves):**
- **Fix 2:** a B-spline impervious face with a normal fluid drive takes an affine even p image,
  ∂p/∂n = ρ_f b_f·n (zero flux). P9's plain even image imposed ∂p/∂n = 0, which is wrong under
  gravity.
- **Fix 3:** mode A's p-activity follows the route-S rule (`3d3699a50`): two-phase nodal mass
  > c_m·m_max, with S^p renormalised over the p-active nodes. The T8 stray-p row (p = −6.7e3 at a
  1e-8 tail) becomes a pass.

**Owner decision (2026-11-18, asked directly in this session): fix the carrier in this WP under a
new gate; the `fd81cbdd3` misses stay on record as the evidence.** Pre-registered here, before any
carrier design or number:
- **T2p:** on every T2 leg (gimp, bspline2; `-stab off` and `auto 0.25`), the particle-carried p
  error ≤ 0.02 p₀ at Tv 0.1, 0.2 and 0.5 (T2's band, on T2's observable). The grid field at the
  particle points also stays ≤ 0.02, and U ≤ 0.02. Tv 0.05 is reported.
- **T4p:** particle-carried p within 0.01 γ_w H of γ_w (H − Y), and σ′_yy within 0.03 ρ′gH, at
  every particle, gimp and bspline2, h = H/20.
- **Residual, reported:** max |p_p − Σ S^p_a p_a| per row, beside the T2p and T4p numbers.
- **Guards on the fix** (each must hold, or it is a miss):
  - P5's own invariant: a motionless, sealed, k̄ = 0 column keeps p bit for bit.
  - T0 (ii) at rel 1e-9 against 232l-V's oracle, re-derived from the amended interface text, never
    from the C++.
  - T1, T3, T5 and T9 re-run and still pass.
  - T10: single-phase answers bit for bit.
- **Process:**
  1. 232l-C writes the carrier as an amendment P5a to `tests/mpm_twophase_interface.md`: the
     scheme, its argument, and why the residual cannot survive at a pinned or prescribed node.
  2. The orchestrator freezes P5a.
  3. 232l-V updates the oracle from the text.
  4. 232l-C implements P5a with fixes 2 and 3, for one build.

**Freeze of P5a (2026-11-18, interface §7b @ `cc60193c9`), before any carrier code or T2p/T4p
number.**
- **P5a is frozen:** FLIP increments on a consistent L2 projection, M_ab = Σ V_p S^p_pa S^p_pb,
  solved for p, ṗ and p̈. The orchestrator checked the argument. With M nonsingular,
  M⁻¹ Pᵀ V P = I, so the particle field projects exactly onto the new grid field after each
  increment, at pinned nodes included. P5's lumped projection could not do that, and that is the
  measured cause.
- **Fixes 2 and 3** (P9 and P4 amendments in §7b) are frozen as ruled.
- **Added, a singularity guard (binding):** §7b's SPD condition ("particles span each p-active
  node's shape functions, ppc ≥ 2") is a claim that particle motion can break, for example a thinned
  cell or a folded B-spline face. A singular M under Jacobi-PCG returns a non-unique answer without
  failing, which no oracle can match. So:
  - The solve refuses the step loudly (rule named, nothing changed) when PCG does not reach 1e-14,
    or when any PCG curvature dᵀMd falls to 1e-14 · (the largest diagonal entry) · dᵀd or below.
  - T8 gains a deliberately rank-deficient case: bspline2 with one particle per cell in a p-active
    region. It must be refused, not solved.
  - The oracle solves M densely (`numpy.linalg.solve`, and it checks M's smallest eigenvalue), so
    T0's rel 1e-9 also checks that PCG converged to the unique answer.
- **Oracle and references:** 232l-V re-derives T0 (ii) and (iii) from §1, §7a and §7b, and
  regenerates `t1_fe.json`, whose FE nodal state is the projection, now consistent. T0 (i) is
  unchanged. The T1 bands are unchanged.

**P5a on build `7b7cdc9cf` (records `9a6315ee0`), and two rulings (2026-11-18, before any T2p/T4p
number).**
- **Pass:**
  - T0 (i, ii): 4.6e-14 / 7.4e-13.
  - T1: 12/12, A ≤ 5.0e-16, p ≤ 1.2e-13.
  - The sealed column, bit for bit.
  - T9, T12, T8 stray-p and the other T8 refusals.
  - T3 gimp: ≤ 0.0118; peaks 1.086 and 1.083.
  - T10: 24 single-phase legs bit for bit. The baseline is `cfe478254`, the WP's base, because the
    `fd81cbdd3` binary was replaced. Accepted: it is the stricter baseline.
- **T3 bspline2 refused at step 1: an implementation bug, fixed.** The code tested mass only, but
  ruling `3d3699a50` also requires S^p > 0. A ghost column on a drained-only face kept its u mass,
  became p-active with an empty row, and the zero-diagonal guard refused it, correctly. Every
  bspline2 case with a drained face hit the same bug.
- **T8 rank-deficient case solved, not refused: the frozen guard (a) had a gap, now amended.** With
  M singular and Pᵀ V x always in M's range, CG stays in the range: it converges with positive
  curvature to a non-unique answer. **Amendment:** each projection also runs one probe PCG on a fixed
  deterministic right-hand side, b_k = sin(1.7 k + 0.3) over the p-active rows in storage order,
  with the same tolerance (1e-14), the same iteration cap and the same curvature test. A probe that
  fails refuses the step loudly, naming the rule, with nothing changed. A nonsingular M passes the
  probe, so no answer changes. The probe's cost is reported in the cost row.
- **Renormalisation beside a folded face (ruled 2026-11-18 on `399ea34c2`, before its build).**
  S^p is renormalised only when a node with S^p > 0 is dropped by the cutoff. A kept node whose p
  weight was folded onto its mirror (a ghost behind a drained-only B-spline face) is retained, and its
  unsigned weight W counts in the sum. Two reasons:
  - The fold is the boundary condition. An odd image makes the folded weights deliberately not sum
    to one, so renormalising across it would undo p = 0 on the face.
  - It matches mode A's B9 rule, which renormalises by the unsigned sums over the kept support,
    ghosts included.
  GIMP and linear are unchanged under either reading.
- **Re-run order after the build:** T3 bspline2, the fix-2 patch check, T8 rank-deficient, T5, a
  re-check of T0/T1/sealed/T10 (cheap), then T2p and T4p.

**Build `d06695367` (records `9b90c3536`): T3 bspline2 passes, and the fix-2 patch check misses.**
- **T3 bspline2:** ≤ 0.0118 against 0.02; peaks 1.082 and 1.080. T3 is now 4/4.
- **Fix-2 patch check:** base particle 1.0e-3 γ_w H against 1e-10. The grid field is exact to 2e-15
  (near-rigid probe), so the miss is on the particle carrier.

**Ruling (2026-11-18), a design gap between P5a and fix 2, before any T2p/T4p number.** Fix 2
writes the field as Σ S^p c + π. An initial p = 0 with π ≠ 0 at the first projection violates the
strongly imposed zero-flux condition, so 0 is not in the admissible space. Its invisible part −π_⊥
then stays on the particles under FLIP. §7b's claim that "the invisible residual is zero when the
initial field is zero" is false once π ≠ 0.
- **The fix (A′, narrower than 232l-C's option A):** at the first projection at which π ≠ 0, add to
  each two-phase particle's p only π's own invisible part,
  π_⊥ = π − P M⁻¹ Pᵀ V π (over the same p-active set, M and S^p).
  - This projects the initial condition onto the admissible space. The user's own invisible content
    is untouched, so the sealed-column invariant still holds.
  - ṗ and p̈ are unchanged, because π's rate is neglected (§7b).
  - Later changes of π need nothing more: G2P already adds Δπ in full, so the residual stays as it
    was.
  - A drive that ramps from zero never triggers it.
  - The restart pack records that A′ has been applied, so a restart does not apply it twice.
  - `mpm info twoPhase` reports max |π_⊥| applied.
- **Option A is declined:** re-expressing the whole field would erase user content the sealed-column
  guard protects.
- **Option C is declined:** it moves a gate.
- **The patch gate stays at 1e-10.**
- **Harness correction accepted:** the "field at the particles" readout must include π. The earlier
  bspline2 diagnostic numbers that omitted it are annotated, not rewritten.

**Build `89718fdad` (records `802e86c3f`): the fix-2 patch check misses again.** The base particle
is at 1.2e-3 γ_w H against 1e-10. A′ itself works without motion: near-rigid column 1.9e-11 at the
base, field exact to 1.4e-15, max |π_⊥| = 0.0578 kPa. The miss is motion. π at a particle depends on
its position, and G2P adds only π's change from the load factor, never its change from the
particle's own motion. So A′'s premise ("G2P already adds Δπ in full") fails under motion.

**Ruling (2026-11-18): one invariant, frozen, which every carrier rule must satisfy.** Each
two-phase particle carries the coefficient-space part q_p, and p_p ≡ q_p + π(x_p, drive),
evaluated at the particle's current position and drive wherever p is used (output, queries, the
projection's right side).
- q is the FLIP-carried state, with P5a in plain space. Projection: c = M⁻¹ Pᵀ V q. G2P:
  q_p += Σ S^p (c_new − ĉ).
- At initialisation, q = p_init − (P M⁻¹ Pᵀ V π(0))_p. That is A′ in this form: the user's own
  invisible content is kept.
- 232l-C's per-particle π_c bookkeeping is accepted as one implementation of this invariant
  (p − π_c = q). Either form must hold the invariant exactly under motion, and π_c (or q) joins the
  restart pack.
- ṗ and p̈ still neglect π's rate (§7b).
- Where π = 0 nothing changes: GIMP, T0, T1, the sealed column and T10 are unaffected.
- The patch gate stays at 1e-10.
- **Re-brief rule:** this is the second fix round on the fix-2 patch check. If a third round
  misses it, the orchestrator re-briefs a fresh worker at max effort (skill rule), with the
  alternative design on the table: no p fold on impervious faces (zero flux as the natural
  condition), which removes π entirely.

**Rulings before the `3fe8a445c` build (2026-11-18), on 232l-C's two caveats.**
- **The fix-2 patch check runs to steady state; the gate stays at 1e-10 and E stays at 1e4.** The
  §7b deck (200 steps of 1 s) ends in a transient. With π = 0, the base particle is still at
  2.2e-9 γ_w H at step 200, decaying ×0.974 per step, so the check could not measure the boundary
  condition it exists to test.
  - New stopping rule, fixed before the run: step until the step-to-step change of max |p_p| is
    ≤ 1e-13 γ_w H, capped at 2000 steps. Reaching the cap is a miss.
  - E = 1e4 stays, because motion is what broke A′. A stiffer skeleton would hide it.
  - Reported beside: the π = 0 twin and the E = 1e6 and rigid controls.
- **The per-step self-check is the bookkeeping identity:** |p_p − π(x_p, drive) − q_p| ≤ 1e-12 γ_w H
  after every step, with q the FLIP-carried state, or p − π_c with π_c = π(x_p) checked as well.
  The part of q that the moved supports cannot represent is the motion residual, not a bookkeeping
  error. It is reported per step, beside the rigid control (expected about 1e-15).
- **No-p-fold design:** kept in reserve. 232l-C argues that it meets the same motion residual and
  enforces zero flux only weakly.

**Build `0fc5a3f13` (records `af2a0ff7d`): the fix-2 patch check misses a third time, but the
invariant holds.** At steady state (step 128) the base is 1.24e-3 γ_w H against 1e-10. The q + π
bookkeeping holds (≤ 4.6e-14; π_c = π exactly). Controls: π = 0 twin 2.2e-9, E 1e6 5.7e-8, rigid
5.7e-11. **The cause is an implementation contradicting frozen text, verified by the orchestrator in
`LadrunoMPMTwoPhase.cpp:456-477`.** The u-side `renormalize` pass rescales every component of
each kept entry, the p component (`c = nd`) and fix 2's affine coefficients included. The fix-3
rule (P4 amended, and the folded-face ruling `d06695367`) renormalises S^p only when a p-active
node is dropped by the p rule. After settlement, the y = 10.5 ghost row's u weight (0.0133) falls
below the cutoff. The p weights are then divided by 0.98660, and linear reproduction at the
drained face is lost (dp/dy = −0.957 γ_w).
- **Fix (implementation, frozen text unchanged):**
  - The u-side pass rescales only the u components.
  - The p weights and `aff` follow the fix-3 p rule alone.
  - Fix 3 runs on the raw weights.
  - Re-check T10.
- **The fresh-worker rule, applied by its intent rather than its letter (a recorded deviation).**
  The three misses were three distinct defects, each diagnosed precisely and verified in-tree. The
  reserve design (no p fold on impervious faces) keeps the odd image at the drained face, so it
  meets this same defect. So 232l-C applies this fix, and **a fresh critic from the other family
  (Fable · high) audits the whole carrier against §7b and every 232l ruling now**, in parallel and
  read-only. Any remaining contradiction then surfaces in one pass rather than one build at a time.
  The audit is not the ready-flip review of record, which still runs.

**The Fable carrier audit (2026-11-18, code @ `af2a0ff7d`, read-only).** Four findings beyond the
known u-side rescale, all still present at `58727204e`. Findings 1 and 2 were verified in-tree by the
orchestrator. All four are implementation or text defects, ruled as fixes, with no band or reference
moving:
1. **Dangling `else` (`LadrunoMPMCore.h:620-625`).** Fix 2's affine `if` was inserted between the
   u-fold `add(…mir…)` and its `else add(…i…)`. On a face with a u condition and `pfix` (T2's
   `plate ymax` + `pfix ymax`), the ghost's W goes to the mirror and to the ghost: ΣW = 1.03125, and
   the plate's motion interpolates as 0.97 U. **T2p on bspline2 run on any build before the fix is
   void (not a measurement).** Fix: restore the if/else pairing. Add a unit check that ΣW = 1 to
   1e-14 at every particle beside a `plate` + `pfix` face.
2. **A′ and π_c mutate state before the step is accepted (`LadrunoMPMTwoPhase.cpp:695-703`).**
   Later refusals, a Newton failure and the debug hooks (`particleBlocks`, `assemble`) can follow,
   so A′ can apply twice or be skipped. `particlePressure`/`porePressure` after a dump can also
   leave the flag set. Fix: compute A′'s π_⊥ and the new π_c at the projection, but commit them
   (P.pw, π_c, the applied flag, max |π_⊥|) only when the step is accepted, i.e. in the after-step
   path. The debug hooks must leave all of them unchanged. Setting p by command clears the applied
   flag (A′ re-arms for the new field). Tests: dump → analyze → reset → analyze gives one π_⊥;
   a refused first step leaves the flag unset.
3. **π at the first projection used λ = 1, not the series value.** §7a Q2 ("1 before the first
   step") conflicts with A′'s "π = 0 at the first projection" for a ramp. **Text amendment:** π is
   always evaluated at the drive of the step being taken, i.e. the series value the step's
   `applyLoad` uses, including at the first projection; §7a Q2 is superseded for π. A test: a
   ramped bspline2 gravity deck reports max |π_⊥| = 0.
4. **`massCutoff` limits mode-A p-activity** (p-active ⊆ the u-kept set). **Text amendment:** with
   a two-phase body, mode A refuses `massCutoff` > `pressureCutoff` loudly, naming the rule. The
   "never moved by `massCutoff`" sentence is scoped to route S (mode F). With massCutoff ≤
   pressureCutoff, the subset is automatic, because two-phase mass ≤ total mass. The T8 refusal is
   tested.

**Build `58727204e` (records `ea536a822`), and the owner's decision on the fix-2 patch check
(2026-11-18, asked directly in this session, after the numbers).** The renormalisation fix works:
the grid coefficients equal γ_w(H − Y) to 2.4e-14, and the field at every particle (π included) is
exact to 2.35e-14, where it was off by 1.24e-3 before. The base particle's carried p misses 1e-10
by 6.0e-6 γ_w H. That is P5a's motion residual: the part of q that the supports, moved by the
0.044 m settlement, cannot represent. The frozen P5a text keeps it deliberately, because of the
sealed-column invariant, and reports it without gating it.
- **Owner decision: the patch check gates what it exists to test, which is fix 2's boundary
  condition.** The gates are the grid coefficients and the field at the particles, at 1e-10, and
  both pass on `58727204e`. The particle-carried value (6.0e-6) is recorded beside them as the motion
  residual, and remains gated by T4p at 0.01 γ_w H. This is recorded as a ruling made after the
  numbers, with this reasoning.
- **Item 3 confirmed (orchestrator):** A′ uses π at the epoch's initial drive λ(t₀), since the initial
  condition is stated at t₀, so a ramp from 0 gives max |π_⊥| = 0. Every later projection and
  after-step update uses the drive of the step being taken.

**Route S batch (`21916618f`), amendment A7 accepted (2026-11-18, before any route-S number).**
Route S refuses loudly an impervious B-spline face with a normal fluid drive (fix 2's affine term).
Carrying π and the q + π invariant into mode F is a follow-up issue, opened at landing. No gated
route-S case has that configuration: T0 (iii) and T5 are gimp, and T6 and T7 have no gravity. A
two-phase B-spline column under gravity in mode F is therefore unavailable in this WP; the guide
says so. 232l-V re-checked the T0 (iii) oracle against every later ruling (`bc118a60e`): only the
renormalisation's form changed, by ≤ 9.7e-16.

**Route S on build `4b74bd335` (records `66ce9aa25`, `86bacad2d`).**
- **T0 (iii): pass,** 1.1e-11 against 1e-9.
- **T7:**
  - Drained pencil: bspline2 0.017748, gimp 0.013458.
  - Undrained pencil: 0.012550 and 0.009516.
  - The estimator h/c_d, 0.013416, refuses 0.9 × the pencil on bspline2: `mpm safety` is capped at 1,
    and the pencil is 1.32 × the estimator.
  - gimp is stable at 0.9 × its pencil (1.27 × undrained), and bspline2 at the estimator limit
    (1.07 × undrained).
  - **Owner decision (2026-11-18, asked directly): allow measuring it.** Route S gets a pencil-based
    run-time limit (documented, warned), and the leg is measured as written.
- **T6 Terzaghi: pass on all four legs,** worst p 0.0037, U 0.0016, against 0.02.
- **T6 Mandel: misses on both bases.**
  - bspline2 gated: off 0.039 and 6.55 at tv 0.2 and 0.4; peak 1.32.
  - gimp reported: wrong from tv 0.04.
  - **bspline2 diagnosis:** an x-velocity oscillation grows at the top-right corner, where the plate
    face meets the drained traction-free face, doubling about every 5 s at Δt 0.005, which is
    **0.30 × the drained pencil**.
  - Δt 0.0025 decays, flip 0.98 decays, and the single-phase twin is bounded. So the drained-pencil
    limit claimed in U6/A6 does not hold for this configuration.
  - **gimp hypothesis:** light ghost u nodes past the drained face stay active under mode F's 1e-10
    cutoff, and their pressure correction Δt M⁻¹ Q p grows like 1/δ. This bears directly on the
    orchestrator's ruling at `3d3699a50` ("do NOT also drop the correction on light u components"),
    which overrode 232l-V's original proposal and is now under suspicion.
- **Ruling: diagnose before any design change.** No band moves, and no Δt is chosen to pass:
  1. **The linearised one-step amplification** of route S on the Mandel bspline2 deck at Δt 0.005,
     with central differences of `advanceUP` on the full particle state through the existing
     setters. Report the spectral radius, the unstable mode's localisation (which nodes, u or p,
     which particles), and the same at Δt 0.0025, plus a single-phase control.
  2. **The light-node test on gimp Mandel:** the same run with route S's u-side correction
     restricted to nodes above c_m·m_max. Use the existing `mpm massCutoff` in mode F as a probe if
     it does exactly that; otherwise say what it does instead.
  3. **Write it up for the owner:** a miss on T6 Mandel (gated, bspline2) is the owner's decision.
     The orchestrator brings the diagnosis with the options.
  The T7 pencil-limit change and any fix that follows go into one batch, after the diagnosis.

**T6 Mandel diagnosis (records `8dcead316`, build `4b74bd335`, no code change), and decisions
(2026-11-18/19).**
- **bspline2: a linear instability of route S.** ρ = 1.00093 per step at Δt 0.005 (0.30 × the drained
  pencil); 1.0000067 at 0.0025; the single-phase twin is at 0.9999997. The mode is the x-velocity of
  the particle column beside the drained free face. The plate is not involved, and no node falls
  below 5e-2.
  - Mechanism (232l-C, a hypothesis that fits every control): the skeleton strain uses MUSL's
    re-projected particle velocity v**, while the fluid balance uses the grid velocity v₁. The
    difference is O(Δt) null-space content, so part of the undrained coupling acts explicitly, with
    a lag.
- **gimp: the light-node correction. The orchestrator's ruling at `3d3699a50` was wrong** ("do not
  drop the correction on light u components"). gimp is linearly stable (ρ = 0.999997). With light u
  nodes dropped (`mpm massCutoff 5e-2` in mode F), gimp Mandel passes both stabs: 0.0139/0.0214 and
  0.0150/0.0227, peaks 1.0945 and 1.0925.
- **Owner decision (asked directly): the consistency fix.** Route S computes the skeleton strain from
  the grid velocity v₁, the velocity the fluid balance sees (USL for the skeleton in two-phase
  bodies). That is the assumption the IMEX argument makes. Bands are unchanged. If T6 Mandel still
  misses, it returns to the owner as a miss.
- **The orchestrator corrects its own ruling:** in route S, a u node with mass ≤ c_m · m_max
  (pressureCutoff's c_m, default 5e-2) is dropped whole for two-phase bodies: no momentum, force or
  correction. This matches the `massCutoff` probe. The single-phase mode-F path keeps 1e-10 (T10).
- **T7:** the pencil-based run-time limit, decided earlier, goes into the same batch.
- **Order:**
  1. 232l-C writes the amended text (§7c).
  2. 232l-V re-derives T0 (iii) from it.
  3. One build.
  4. T0 (iii), T7, T6 (all legs), T5 route S, T10 and the route-E zone_a set.

**Route S after the consistency fix (build `5d64922a4`, records `f3082784a`, `70ac724cb`).**
- **Pass:**
  - T0 (iii): 8.1e-12.
  - **T6 all eight legs:**
    - Terzaghi bspline2: ≤ 0.0037 against 0.02.
    - Mandel bspline2: ≤ 0.0166 against 0.0214/0.0227, peaks 1.089 and 1.087.
    - gimp reported: also passes.
  - Mandel ρ: 0.999999998, where it was 1.00093.
  - T5 route S: CB_lap 0.137.
  - T10: 24/24 bit for bit.
  - Two-phase files: 65/65, re-run by the orchestrator.
- **T7 misses on both bases.** USL's skeleton limit is below the grid pencil: gimp is stable to 0.7×,
  bspline2 to 0.8×, and K_f = 1 gives the same thresholds. The per-step pencil costs 76–80 % of a
  Mandel step.
- **Owner decision (2026-11-19, asked directly): record the miss and cap at 0.5.**
  - T7 is recorded as a strict-xfail miss, with the scan as its diagnosis. The gate text is not
    rewritten.
  - The route-S run-time limit is dt ≤ s·Δt_d, with s ≤ 0.5 by default. A user may raise s up to
    0.7, the measured gimp bound, with a once-per-epoch warning naming T7's scan. Above 0.7 the step
    is refused.
  - Δt_d is computed once per epoch and refreshed when the particle-to-cell connectivity changes, not
    every step. The cost goes in the R row.
  - Each route-S records file carries `ladrunoBuild`; the Mandel amplification record lacked it and
    is restamped.

**Ready-flip review of record on `d77caf8fd` (2026-11-19): Fable critic BLOCK + `/code-review high`,
8 findings.** The warrant run had passed (509 passed, 0 failed; T10 24/24; IDENT 14/14 red).
- **Blocker, verified by the orchestrator: route S cannot translate a two-phase body.** §7c (1),
  the orchestrator's ruling, drops u nodes below c_u whole without renormalising the kept weights.
  Particles still interpolate v, a and L over every entry, so the partition of unity breaks.
  - A free gimp block at v = (1, 0) gives mean v_x 0.29 and σ′ 172 kPa after 200 steps.
  - bspline2 reverses to −0.42.
  - pressureCutoff 1e-10, and route E, are exact.
  - Every route-S gate deck was confined and stationary, so none could see it.
  - **Ruling (the orchestrator corrects §7c (1)):** route S renormalises S and ∇S (each component,
    B9's unsigned sums) over the u-active nodes of each particle, with mode A's `renormalize`
    formula. A dropped node is absent, never held at zero. c_u stays max(massCutoff,
    pressureCutoff). The owner's consistency fix (strain from v₁) is unchanged.
  - New gate **T13, translation patch** (pre-registered here): a free two-phase block in rigid
    translation keeps v, σ′ and p to rel 1e-10 for 200 steps. Both routes, gimp and bspline2,
    with and without a `plate` face.
  - T0 (iii), T6 (all eight legs), T5 and T7 re-run; 232l-V re-derives T0 (iii).
- **Major (critic, to verify first): the B-spline plate image is not translation-consistent**
  (`LadrunoMPMCore.h:645`) in either mode; T13's plate legs cover it.
- **Major: the gates are not asserted.** Pytest files are required for T0 (iii), T2p, T3, T4p, T5,
  T6, T13, the fix-2 patch check and T10: zone_a short forms, zone_b full forms reading the bands
  from the cases file. `mutation_gate.py`'s MPM paths are to include the two-phase oracle and
  identity files and a route-S zone_a test.
- **Minor, all fixed in the same round:**
  - MAX_DOF 256 → room for 65 entries × 4.
  - The cached Δt_d also refreshes on any stage walk or parameter update, and at least every 100
    steps; the guide states this.
  - T7's reproducibility: a repo-relative scan script, with a debug-only `mpm debug routeSLimit
    off` so the scan can measure above the cap; the T7 xfail runs through it.
  - Every route-S record stamped.
  - The contracts doc §2.6 edit.
  - The guide's undrained-limit sentence corrected: at the default cap, route S admits 0.707 × the
    undrained pencil on the gated soil.
- **Docs:** the orchestrator writes the ADR amendment "232l" and the §6 two-phase column; the
  results document gets the route-S R rows.

**T11 on the final head (CI run 44555570302, `fa4087122`, per-mode selection), and the owner's
decision (2026-11-19).**
- **Combined suite:** ZERO 51/103 = 0.495, SCALE 36/103 = 0.350. The CI floors pass.
- **The four established files reproduce 232k exactly:** ZERO 44/88 = 0.500, SCALE 35/88 = 0.398.
- **The two-phase gates file kills ZERO 7/15 and SCALE 1/15.** T13 checked v, σ′ and p but not x, so
  a sabotaged position update survived.
- **Owner decision: strengthen and judge.** T11 is judged on the established suite (pass; 232k's
  numbers reproduced). T13 is strengthened to also check positions against X + v₀ t at rel 1e-10.
  That is a stricter test, not a band change. The CI lane is re-run, and the gates file's kill rates
  are reported beside T11.

### 232l-V — oracle and FE references (opus · high; never reads the MPM two-phase C++)

```text
<header>  ADR sections: §4 (rows LadrunoUPKernel, LadrunoPorousOverlay, TIMs C0-up), §8 (the P6
row), §9 phase 6, §11, and the amendment "232l kickoff". ADR-71 §3 and §6, ADR-73 §1 and its §12
log. Your PR: #<pr>.
Branch: work detached on origin/wp/232l-mpm-two-phase; commit; `git pull --rebase origin
wp/232l-mpm-two-phase`; `git push origin HEAD:wp/232l-mpm-two-phase`. Another worker pushes C++
to the same branch. You touch only tests/mpm_twophase_reference.py,
tests/test_mpm_twophase_reference.py, tests/data/mpm/twophase/*.json and the reference blocks of
tests/mpm_twophase_cases.txt (create it; the C++ worker adds the MPM blocks).
Independence: read nothing under SRC/domain/pattern/ladrunoMPM/ or SRC/element/ladrunoMPMPoint/.
Your oracle is written from tests/mpm_twophase_interface.md (232l-C writes it in Round 1) and the
papers, never from the MPM C++. You may read and run LadrunoUP, its kernel and its tests, and the
overlay. Read the "232l" section of .claude/skills/ladruno-mpm/references/wp-briefs.md first: the
facts, U1–U12 and the gate table bind you. Never widen a band.
Binary: <pyd path>, built by the orchestrator; print ops.ladrunoBuild() into every record.

ROUND 1 — report before running anything long (compactly, plus a plan):
  - Terzaghi: the case you take from tests/test_ladruno_up_element_analytic.py, quoted with lines,
    in kN, t, m, s; its FE error at Tv 0.1 / 0.2 / 0.5 on the grids T2 uses (gimp: 1 cell wide;
    bspline2: 2 cells wide), so the max(2 × FE, 0.02) bands are known before any MPM number.
  - Mandel: the closed form you implement (cite the paper and equation numbers), parameters with
    a Mandel–Cryer peak ≥ 1.05 p₀, the five times, the plate mechanism you can build in LadrunoUP
    (it must be one the MPM can build too: U8), and the FE error at those times.
  - T4: the hydrostatic column and its FE steady state; T5: B4 on the MPM grid and its FE CB values.
  - The oracle's scope (T0 i–iii) and what it needs from tests/mpm_twophase_interface.md.
  - For T6: whether LadrunoUP under Newmark with T6's ramp reaches the T2 bands; if not, say so
    with the number, before any MPM number.
  - Anything in the gate table you find unreachable by the FE itself, with the number.
ROUND 2 — on the orchestrator's "frozen":
  1. The numpy oracle (T0 i–iii) and its self-checks (one-element consolidation ODE against
     closed form; block symmetry pattern; Q against LadrunoUP's printA on one element).
  2. Closed forms: Terzaghi (reuse terzaghi_series / terzaghi_U by import), Mandel, hydrostatics.
  3. FE references: T1's LadrunoUP Q4/H8 tangent, residual and first step from the common state;
     T2–T6 records with the FE error per observable; T5's CB values; the first-settlement ratio
     for LadrunoUP at α₀ ∈ {off, 0.1, 0.25}.
  4. tests/test_mpm_twophase_reference.py: shape and closed-form checks; never against MPM.
Long FE runs: give the orchestrator the command; it launches them on esmeralda. Nothing over
10 min yourself. python3.12; ruff F811 clean; the fork-checklist gates before every push. Report
per the Worker rules.
```

### 232l-C — two-phase particles in C++ (opus · high; a different agent from 232l-V)

```text
<header>  ADR sections: §4 (W1–W17, especially W1, W9, W14, W15, W17; the LadrunoUPKernel and
LadrunoPorousOverlay rows), §5.2, §5.3 and their amendments, §6, §8 (the P6 row), §9 phase 6,
§11, and the amendments "232i", "232j", "232k" and "232l kickoff". ADR-71 §3 and §6; ADR-73.
Your PR: #<pr>.
Branch: work detached on origin/wp/232l-mpm-two-phase; commit; `git pull --rebase origin
wp/232l-mpm-two-phase`; `git push origin HEAD:wp/232l-mpm-two-phase`.
Read the "232l" section of .claude/skills/ladruno-mpm/references/wp-briefs.md first: the facts,
U1–U12 and the gate table bind you. Never widen a band.
Independence: read tests/mpm_interface.md, tests/mpm_implicit_interface.md,
tests/mpm_bspline_interface.md, tests/mpm_antilocking_interface.md, tests/mpm_soil_interface.md
and the cases files. Never read tests/mpm_reference.py, tests/mpm_implicit_reference.py,
tests/mpm_soil_reference.py or tests/mpm_twophase_reference.py.
Licences: Berkeley geomechanics/mpm (MIT) and Kratos (BSD-4, fork only) may be read and cited;
never Anura3D, Karamelo, AMPLE, GeoTaichi, Matter or NairnMPM.
Context: #1109–#1112 touch code near yours. Do not fix them unless your change rewrites that
code; never regress them.

ROUND 1 — stop and report after it (the orchestrator freezes it):
  tests/mpm_twophase_interface.md, at most ~4 pages, deciding with code anchors quoted:
  - U2: the grid pressure DOF in mode A — node creation (LadrunoMPMImplicit.cpp:885-886), the
    particle element's DOF count (LadrunoMPMPoint.h:188), stray p rows, numberer, handler,
    renormalize, B-spline image ghosts for p, SP grid conditions on p.
  - U3: the particle u-p element — which kernel helpers, the block placement against
    LadrunoUP.cpp:1360-1526, h, the body's fluid constants and their grammar.
  - U4: the particle pressure state, the projection and the update, in both modes; what
    domainChanged() re-seeds for p and ṗ under Newmark (W1).
  - U5, U9: the integrator rule and every refusal with its message.
  - U6: route S — (a) or (b), the argument, the equations, the Δt limit, the pressure solver,
    where it sits in advance() (LadrunoMPMCore.h:785-1030), and what it reuses from the overlay.
  - U7, U8: pressure conditions; Terzaghi's load and Mandel's plate mechanism.
  - U11, U12: the output field (quote 232a_mpm_contracts.md:636) and the restart pack.
  - Enough of the formulation (symbols, signs, the state per particle, each step's order) for
    232l-V's oracle to be written from this file alone (T0 i–iii).
  - The cases file tests/mpm_twophase_cases.txt layout and the test files, with each one's
    Zone-A cost; a cost estimate for T2–T7 per leg.
ROUND 2 — on the orchestrator's "frozen":
  Route E first: U2–U5, U7–U9 and the harness; batch edits; ask the orchestrator for each build
  (all five targets) and each mutant build; never start build.bat yourself. T0 (i, ii) and T1 are
  the first two-phase MPM numbers: report them and stop for the orchestrator. Then T2–T5, T8–T12.
  Then route S (U6): T0 (iii) first, then T6, T7. Tests tests/test_ladruno_mpm_twophase_*.py
  (zone_a within its time budget). Long runs are the warrant run, which the orchestrator launches
  on esmeralda. Results JSON under tests/data/mpm/twophase/ carry ladrunoBuild, the counts and
  per-row values.
  Registrations per fork-checklist.md: the ledger fragments WP-232l-mpm-two-phase.md
  (implementations; vanilla rows and `// Ladruno` markers for any upstream file; a quirk for each
  gotcha met), a banner line, the guide (Ladruno_implementation/232_ladruno_mpm_guide.md: the
  two-phase rows, the routes, the integrator rule, the pressure conditions, serial), stamps.
  Draft the ADR amendment text in your report; the orchestrator writes it.
Done when: every gated row is green (or a reported miss with diagnosis); the reported rows are in
Ladruno_implementation/232l_mpm_two_phase.md; the ci/ gates are clean; ladrunoBuild matches your
head on the exe and the pyd. Report per the Worker rules.
```

## 232m — phase 7: multi-body frictional contact (multi-velocity grid, mode F)

Kickoff 2026-12-04 (orchestrator, Opus 5.5, on the owner's "take over and begin"). Branch
`wp/232m-mpm-contact`, one draft PR for the WP. Base: `ladruno` @ `0e34e092a`, the merge of #1153 (WP-258).
WP-253 (#1147, merged `9f258e3d9`) threaded mode F, and WP-258 opts the soil materials into the
threaded material path. ADR §9 phase 7, §3 S7 ("Body-to-body contact is a multi-velocity field
with Coulomb friction") and §8's "two-body elastic impact" row. The ADR carries "Amendment (232m
kickoff, 2026-12-04)", written with this section and before any contact MPM number.

**Done when:**
- the gate table below is green, or each miss is reported with its diagnosis, never a widened band;
- the warrant package is in the PR;
- `regress.py` has run at the ready-flip, with no un-explained regression on the no-contact rows;
- the ADR carries "Amendment (232m, <date>)", with the algorithm as built and its known limits.

**Facts checked at kickoff** (source-verified on `origin/ladruno` @ `ed26e6b81`; workers re-quote, never recall):

*Bodies.* Particles already carry a body id: `Particles::body` (`LadrunoMPMCore.h:811`), set by
`addParticle` (`:1012`). Only set-up and loads use it today: `shiftBody` (`:1111-1116`),
`setBodyStress/Velocity` (`LadrunoMPMPattern.cpp:708-797`), `addPointForce`
(`LadrunoMPMImplicit.cpp:359-367`) and `twoPhase`, keyed by body (`LadrunoMPMPattern.h:414`).

*One nodal field.*
- `gm, gp, gfi, gfe, gv1, ga, gvs` (`Core.h:1545`).
- P2G (`:1209-1245`), in this order: mass; momentum S·m·v; external force S·m·(b+bf); internal force −V·s, plus the anti-locking corner term (`:1238-1243`).
- Image folds (`:1249-1262`).
- Grid update `v1 = vn + dt·f/gm`, with local damping, then `applyConditions(i, v1, true)` (`:1276-1287`).
- Second projection `gvs` with `applyConditions(…, false)` (`:1337-1354`).

*The wall is the contact law's precedent.*
- `FaceConditions::wallMu` (`Core.h:409-418`).
- `applyConditions` (`:1711-1759`) runs walls, then fix, then gridvel.
- Wall: if vn = sgn·v_d < 0, then vt = v − vn·n, red = min(μ|vn|, |vt|), v = vt − red·vt/|vt| (`:1742-1743`). The second projection keeps no-penetration only (`:1734-1736`).
- Spec: `tests/mpm_interface.md:292-310`, Bardenhagen, Brackbill & Sulsky 2000, "Coulomb's law in impulse form".
- Incline cases: `incline_slide_2d` (μ 0.3, closed form 0.97678 m) and `incline_stick_2d` (μ 0.7) (`tests/mpm_cases.txt:631-669`).

*Impact today is single-field.* `impact_discs_2d` (`tests/mpm_cases.txt:608-629`) runs on the one
field, so the discs stick (no-slip) while they share nodes. It checks momentum, rebound sign and
energy ≤ 1.01.

*Threads (WP-253), the frozen interface.*
- `advance` goes to `advanceThreaded` when `nThreads > 1 && parFor` (`Core.h:1172`).
- "Every result is bit-identical to the serial Engine::advance at every thread count, by construction" (`LadrunoMPMThreads.h:31-32`).
- Grid sums are a node-centric gather in ascending (particle, entry) order over a deterministic transpose (`:35-42`, `transposeThreaded` `:253-385`, `massNode` / `forceNode` `:431-471`).
- Grid-node loops are per node (`:43`, `applyConditions` at `:597`, `:677`).
- The materials gate is at `LadrunoMPMPattern.cpp:1011-1031`; route S stays serial (`:1005-1010`).
- The fork checklist requires a thread case for any new transfer-loop term, and `regress.py` for every WP from 232m on (`references/fork-checklist.md:100-112`).

*Mode A.*
- Grid nodes are Domain nodes made per step from an ordered `want` set (`LadrunoMPMImplicit.cpp:898-913`).
- `mpm wall` is refused there: "mode F only (multi-body contact is phase 7)" (`:456-460`).
- W2: one ConstraintHandler per model, and the contact handler is Plain-only (ADR:186).

*FE contact.* `SRC/domain/contact/LadrunoFrictionKernel.h` is header-only Coulomb/Tresca, but in
penalty/traction form, not impulse form. The contact ADRs 39/41/48/57 never mention MPM.

*Output.* Body ids are in Contract 1 and Contract 2's BODIES registry
(`232a_mpm_contracts.md:185-208`, `:390-402`). There is no nodal or contact-force output.

*Licences.* Berkeley's geomechanics/mpm (MIT) has frictional multi-material contact and may be
read. NairnMPM is all rights reserved: papers only. The others are GPL or LGPL: never open them.

**Model and effort.**
- **C++ worker 232m-C: opus · high.** The per-body nodal fields, the contact step, the commands, refusals, restart, threads and the harness.
- **Verification worker 232m-V: opus · high, a different agent.** It extends the numpy oracle `tests/mpm_reference.py` with the multi-velocity step from `tests/mpm_contact_interface.md` alone, and sets up the closed forms and the FE references. It never reads the MPM C++.
- **Ready-flip critic: fable · high, plus `/code-review high`.** This is the review of record.
- **Runs:** esmeralda for anything over 10 minutes, with `--exclude=node1,node2,node12,node13` and a fresh clone under `~/ladruno_build_test/OpenSees_232m`. The orchestrator launches every build and every long run.

**Decisions fixed at kickoff.** A worker may object in its Round-1 report; the orchestrator rules
before any contact number.

- **K1 — scope.** Mode F (explicit) only; 2D plane strain and 3D; `linear`, `gimp`, `bspline2`.
  - Mode A keeps its refusal, now naming phase 8 (the seam, implicit first) as where implicit contact is decided.
  - Route S (two-phase) refuses contact, as it refuses walls.
  - Rigid bodies stay grid conditions (`wall`, `gridvel`). Deformable rigid-like bodies are ordinary bodies with stiff material.
- **K2 — opt-in, and bit-identity when off.**
  - New command `mpm contact <bodyA> <bodyB> -mu <μ>`, one row per body pair.
  - With no `mpm contact` row the engine runs the existing single-field path, bit for bit: same storage, same loops, same threaded gather.
  - A body in at least one contact row gets its own nodal field. Every other body shares the common field, as today.
- **K3 — the multi-velocity step** (Bardenhagen et al. 2000; Huang, Zhang, Sze, Zhou 2011). Every field runs its own P2G (mass, momentum, external and internal force, anti-locking term), its own image folds and its own grid update. At a node where two contacting fields both have mass above the cutoff:
  - v_cm = (Σ p_b)/(Σ m_b);
  - the pair is approaching if (v_b − v_cm)·n_b > 0;
  - the normal relative velocity is removed, and the tangential part is reduced in the wall's impulse form, red = min(μ|Δv_n|, |Δv_t|).
  - The correction is applied as equal and opposite momentum changes, so the pair's momentum is conserved exactly. It runs after `applyConditions` on the grid update, then on the second projection (no-penetration only there, as the wall).
  - Particles read their own body's field in G2P.
- **K4 — the normal.** The normalized difference of the two bodies' mass gradients at the node, n_A = (∇m_A − ∇m_B)/|·| and n_B = −n_A. This is symmetric, so swapping the labels changes nothing. A node where both gradients vanish takes no contact correction and is counted in `mpm debug contact`.
- **K5 — the criterion.** v1 uses the velocity criterion only (approaching). There is no gap or displacement check, so contact switches on about one cell early. This limit is stated in the ADR, and a gap check (Nairn's displacement criterion) is a follow-up issue, not this WP.
- **K6 — at most two contacting fields per node in v1.** A node where three or more contacting fields carry mass is refused loudly at that step. The refusal names the node, the bodies and the step, and the step is rolled back as a failed step. A pair with no `mpm contact` row that shares a node shares the common field, as today.
- **K7 — threads.**
  - Per-field arrays are laid out field-major: field f occupies [f·nN, (f+1)·nN).
  - The gather filters the existing transpose by the particle's field, so each field's sum keeps ascending particle order.
  - The contact correction is a per-node loop.
  - 1/2/4/8 threads are bit-identical to 1 thread, by construction.
  - With no contact, the path is unchanged: the same code, not a field count of 1.
- **K8 — conditions and images.** Each field passes through the same image folds, mass cutoff, `fix`, `wall` and `gridvel`, per field. `wall` and `gridvel` act on every field.
- **K9 — energy.** `mpm debug contact` reports, per step:
  - the number of active contact nodes and refused nodes;
  - the normal and tangential impulse totals;
  - the dissipated work Σ ½ Δm|Δv|².
  The energy balance gate uses that last figure.
- **K10 — output and restart.**
  - No Contract 2 change in v1: the body id already exists, and contact forces stay in `mpm debug contact`.
  - The restart pack carries the contact rows. `MPM_PACK_VERSION` goes up by one, and an older pack loads with no contact rows.

**Pre-registered gates.** These are fixed here, before any contact MPM number. A band is never
widened after a run; a miss is reported as a miss, with its diagnosis. References are closed forms,
the oracle, or the fork's own FE contact on the same geometry, never MPM.

| Row | Gate |
|---|---|
| **C0 oracle match — runs FIRST** | 232m-V's numpy oracle, from `tests/mpm_contact_interface.md` alone: (i) one grid update with two fields at a 2×2 patch (normals, v_cm, approach test, impulse); (ii) 10 steps of two blocks closing on a 6×6 grid, μ 0 and μ 0.3. The C++ matches each to rel 1e-12. No other contact number runs before C0 passes. |
| C1 off is bit-identical | No `mpm contact` row: the whole existing MPM suite passes with unchanged counts; T10's 24 single-phase cases match `t10_baseline_cfe478254.json` bit for bit; 1/2/4/8-thread digests are unchanged. |
| C2 momentum and symmetry | Two-disc impact (`impact_discs_2d` geometry) with contact μ 0: total momentum is conserved to rel 1e-13 every step; swapping the body labels gives the same particle states to rel 1e-13. |
| C3 separation | The same impact with contact on: the discs separate (their centres' relative velocity changes sign), and no particle of one disc lies inside the other's particle cloud by more than 0.5 h at any step. The restitution coefficient is reported at h = R/8 and R/16, and so is the single-field run's (C1). Contact's restitution must exceed the single-field one's, so the test sees the difference. |
| C4 frictional sliding, deformable | A stiff elastic block on an elastic slab inclined by gravity rotation (as the incline cases), μ 0.3, 2D, gimp: the slide distance at the incline case's end time is within 0.03 of the closed form 0.97678 m. μ 0.7: stick, slide ≤ 0.01 m. Both bands are relative to the slide length. |
| C5 Hertz | A 2D elastic cylinder pressed on an elastic half-space (plane strain), quasi-static via local damping. The contact half-width and peak pressure are within 0.10 of Hertz at h = R/16, and the error falls from h = R/8 to R/16 (convergence). |
| C6 3D | A cube dropped on a block, μ 0.3: momentum exact (rel 1e-13), no interpenetration beyond 0.5 h at any step, measured as in C3, and threads bit-identical. |
| C7 threads | 1/2/4/8 threads bit-identical to 1 thread on C2, C4 and C6, including the shuffled-particle case. A Zone-A thread case is added (fork checklist). |
| C8 refusals | Mode A, route S, an unknown body, a body paired with itself, μ < 0, and K6's third field at a node: each loud, with its own message. |
| C9 restart | The database round trip mid-slide (C4): the continued run equals the uninterrupted one bit for bit. The old-pack load is tested. |
| C10 mutation | Three mutants turn C0 red: no approach test, normal sign flipped, friction dropped. The MPM family's ZERO and SCALE scores stay at or above the recorded values. |
| C11 regression timing | `regress.py` against the WP-253 baseline: no-contact rows within noise. The contact overhead per particle-step is reported for C4 and C6 at 1 and 8 threads. |
| R reported, not gated | The early-contact distance (K5) on C3. The energy dissipated against K9's tally. The FE contact reference for C5 (LadrunoContact on the same geometry), if 232m-V sets it up in Round 1. |

**Order.**
1. Round 1, both workers in parallel:
   - 232m-C writes `tests/mpm_contact_interface.md`: commands, storage, the step in equations, the refusals.
   - 232m-V proposes the C4 and C5 parameters and reference values, and the oracle plan.
2. The orchestrator's freeze.
3. 232m-V's oracle and 232m-C's engine. **C0 and C1 are the first contact numbers.**
4. C2–C10.
5. The warrant run on one build, then C11.

**Round-1 rulings (orchestrator, 2026-12-04).** These were ruled before the freeze and before any contact number from the engine, and they supersede the decisions and gates above where they differ. Each was verified in the source or re-run by the orchestrator before it was ruled.

*From 232m-C (`tests/mpm_contact_interface.md` @ `5cde5fcdd`, its §12):*
- **Q1 (accepted): `bspline3` is admitted.** The ADR's phase-3 amendment admits it (ADR `:695`), so K1's shape list reads `linear`, `gimp`, `bspline2`, `bspline3`. C7's thread cases add a `bspline3` run of C2.
- **Q2 (accepted, as K6a): a silent pass-through is refused.**
  - **The rule:** a node is refused loudly where a contact field carries mass above the cutoff together with any field it has no `mpm contact` row with. That other field can be the common field 0, or another contact field with no row between them.
  - **On refusal:** the message names the node, the bodies and the step, and the step fails as under K6.
  - **C8 adds** both cases.
- **Q3 (accepted, as K3a): the conditions win.** After the contact correction, each field's conditions (`fix`, `wall`, `gridvel`) are applied again. This happens on the grid update and on the second projection. C2's fixtures have no conditions near the contact, so its momentum gate stays exact. C6 measures momentum on a free block, with no conditioned base.
- **Q4 (accepted): the K9 dissipated work** is W = ½ m_r (v_rn² + red(2|v_rt| − red)), with m_r the pair's reduced mass. This replaces ½Δm|Δv|². The figure stays reported (R row), not gated.
- **Q5 (accepted, with a change): there is no restart with contact in v1.**
  - **Why:** mode F refuses `database` save (`LadrunoMPMPattern.cpp:383-390`, ADR §5.2), and mode A refuses contact (K1). So contact rows can never be in a restart pack.
  - **K10:** there is no pack change and `MPM_PACK_VERSION` is unchanged.
  - **C9 is replaced by C9′:** the existing mode-A restart tests pass unchanged (part of C1), and an `mpm contact` row in a mode-A model is refused at its first `mpm analyze`.
  - **Follow-up:** mode-F restart with contact is a follow-up issue.
- **Q6 (accepted, a fixed convention): the mass gradient.** G_i = Σ_p m_p ∇S_ip(x_p), at t_n. At the body's boundary nodes it points out of the body, from the particles toward the node. The normal of K4′ (below) is built from these G. The approach test (v_A − v_cm)·n_A > 0 is unchanged and strict.

*From 232m-V (its scratch numpy prototype was written from the brief only; the orchestrator re-ran C4 at μ 0.3 and reproduced both numbers):*
- **K4′ (accepted, replaces K4): the larger-gradient normal.**
  - n_A = G_A/|G_A| if |G_A| > |G_B|, or −G_B/|G_B| if |G_B| > |G_A|; n_B = −n_A.
  - On an exact tie, n_A = (G_A − G_B)/|G_A − G_B|. A label swap therefore changes nothing, and C2's swap gate still holds.
  - If the chosen vector is zero, the node takes no correction and is counted.
  - **Why:** with the difference normal, the normal at the block's end nodes on the C4 incline tilts by 18°. The approach test then strips the sliding velocity at the leading corner. The slide was 0.55605 m against 0.97678 (−43 %); with K4′ it is 0.97635 (−0.04 %). The orchestrator re-ran both.
- **K3′ (accepted): damping acts on the net force.** Local non-viscous damping is applied to each field's net force *after* the contact correction, f_net = m(v1_c − v_n)/dt. It is never applied per field before contact, which left a pressure ring and a drifting load in 232m-V's Hertz runs. With damping 0 (C2, C3, C4, C6) this changes nothing.
- **C4 (accepted, set-up fixed).** The `incline_slide_2d` deck as it stands (h 0.1, 50×10 cells, block [0.5,1.5]×[0.4,0.8], dt 2e-4, 5000 steps, series linear 0.2, gravity (5, −8.660)), plus:
  - an elastic slab, body 2, at [0,5]×[0,0.4];
  - both bodies E 1e7, ν 0.3, ρ 1000, ppc 2, `gimp`, damping 0;
  - `fix ymin xy`, `fix xmin x`, `fix xmax x`.
  The gate measures `com_disp_x 1`, with the band unchanged. The closed form holds for the deformable block by the centre-of-mass theorem (tan 30° > μ at every load level). The slab-top drift is reported, not subtracted.
- **C5 (redesigned before any engine number; the band is unchanged).** As first written, C5 could not be met: the bonded single-field control, with no contact at all, misses Hertz at a/R = 0.25. A lattice-seeded disc steps by h/2, which at R/16 equals the Hertz gap at the contact edge, and top-row particle σ_yy cannot carry the pressure. The new C5:
  - **Geometry and seeding:** the cylinder is seeded conformally (explicit particle rings). The target is a/R = 0.2. The resolutions are h = a/8 and a/16 (R/40, R/80), on a half model (`fix xmin x`) with a 2R × 2R half-space and ≤ 1.5e5 particles.
  - **Loading:** P is the cylinder's weight under gravity, on a geostatic half-space with local damping (K3′).
  - **Pressure:** read from the per-node normal impulses in `mpm debug contact`, Δp_n/(dt·h). A semi-ellipse fit gives a and p0, which are compared with Johnson §4.3 (eqs 4.43, 4.45) at the measured P.
  - **Gates:** a and p0 within 0.10 at h = a/16, and the error falls from a/8 to a/16. Equilibrium: ΣΔp_n/dt within 0.02 of P.
  - **Reported:** the bonded single-field control (with identical materials, frictionless and bonded contact coincide, Dundurs β = 0).
  - **Where it runs:** C5 runs on esmeralda.
- **R row:** 232m-V builds the FE reference for C5 from documented commands only (quad plane strain, `contactSurface` / `contact … -outward`, adapting `tests/test_adr85_contact2d_t4_hertz.py`) after C0.
- **C0:** it covers `gimp` and `linear` away from faces, as the 232b oracle does. `bspline2`/`bspline3`, anti-locking and image folds are covered by C1/C2/C7 against the engine's own serial path, not by the oracle.

**Freeze condition.** 232m-C revises `tests/mpm_contact_interface.md` to carry every ruling above. The revision must also fix each item 232m-V needs for rel 1e-12:
- G at t_n;
- the normal and its zero test, and the v_cm expression;
- the strict approach test;
- the pair ordering (A is the lower field index, Δp_B = −Δp_A, v_B −= Δp/m_B);
- the friction rule at |v_t| = 0;
- the order: damping, then conditions, contact and the re-applied conditions;
- the corrected v1 feeding both the acceleration and the second projection;
- the second projection reusing n with a fresh v_cm;
- m_ref global;
- the K9 formulas;
- a node-dump format for C0.

The orchestrator checks the revision against this list, and the spec is then frozen.

**Rulings after the freeze (orchestrator; each before the code or the rerun that uses it).** They
supersede the decisions and gates above where they differ. The ADR's "Amendment (232m, 2026-12-14)"
carries the as-built algorithm.

- **K5′ (spec Amendment 1, `44f6b5933`), replacing K5:** the extent gap check is in v1. A pair node is
  corrected only if it approaches and d = s_B − s_A ≤ 0 at t_n. The velocity criterion alone engaged
  0.6–1.5 h early in C5. A 16th tally `nGapOpen`; `d` is the pair record's last column.
- **K4″ (spec Amendment 2, `60b8a0ef7`):** the components a `fix` holds at the node are zeroed in
  both gradients before the normal is formed.
- **C3 (2026-12-04, `318832c94`): the registered clause "contact's restitution exceeds single-field's"
  MISSED, and the miss is reported.** Contact e is 0.886 / 0.899 against single-field 0.944 / 0.929 at
  R/8, R/16. Its premise was wrong: single-field MPM is no reference for e. Replacement gates, all
  passing: separation without bonding at R/8 and R/16; e converging,
  |e16 − e8| ≤ 0.5 |e8 − e4|; and an energy guard of ±0.05 at R/8 and R/16, set after the +2.7 % was
  seen. The energy growth is #1224. Accepting the miss is the owner's call at the ready-flip.
- **C5, K-C5s (2026-12-05, `0016efe94`):** the band is unchanged. It is read only once the run is
  quasi-static: |ΔP/Pt| < 0.002 over a 1000-step block and the cylinder's |v_cm,y| < 1e-3 m/s, capped
  at 3 × steps. An unsettled run fails. This was ruled after the unsettled P 0.938.
- **C11 on esmeralda (owner, 2026-12-05):** a new esmeralda baseline from the pre-contact merge base.
  esmeralda's build has no PARDISO, so its mode-A row runs on UmfPack (`LADRUNO_MPM_BENCH_SOLVER_A`).

## WP-244 — the footing box keeps the soil (fix #1112; not a §9 phase)

Draft #1136, branch `wp/244-mpm-footing-track`. Pre-registered 2026-11-20, before any footing
number on the fix was read.

**The defect and the fix under test.** Every footing box is `box <x0> 0.0 <B/2> 1.0e9 … track y`.
Its upper bound is 1e9, so `translate y` (232k D17) selects the same rows as `track y`; switching
modes is not a fix. The fix under test is a **half-cell lead**: `lo_y = −h/2` instead of 0, still
`track y`. No C++ change; `track` and `translate` keep their meaning. Before s = h/2 the selected
node set is identical, so every run that ends before s = h/2 is bit-identical (S3 r1 / r2, L4 r1,
L3 r1 / r2). Prescribed nodes are always active ones: the gridvel loop walks `want`
(`LadrunoMPMImplicit.cpp:826`), which holds only nodes above the mass cutoff (`:754-768`).

| Row | Setting | Gate |
|---|---|---|
| P1 rigid-translation patch (the 232l T13 lesson) | Mode A QS, `gimp`, ppc 2, h = 0.25, a stress-free elastic block x ∈ [0, 2], y ∈ [−2, 0] (E = 1e5 kPa, ν = 0.3), no gravity, no `fix`; the footing box spans the block's full width (x ∈ [−h, 2 + h]) and carries it down at Δs = h/10 per step to s = 2.5 h. Run at lead 0 and lead 0.5. | Each lead, every step: max abs(σ_ij) over the particles ≤ 1e-8 E Δs/h; abs(condForce_y) ≤ 1e-8 E Δs/h × 2 m; every particle's displacement equals s within 1e-9 h. Both leads reported. |
| F1 the artifact window (HS S3, `s3_run`) | The 232k S3 HS deck, r2 and r3, to s = 2h (0.5 m and 0.25 m). Lead 0.5, beside lead 0 (the reproduction). | Lead 0.5 reaches s = 2h, and no accepted step drops q by more than 5 % of the running maximum after s = 0.01 m. Lead 0 is reported (expected to fail: #1112). |
| F2 the existing gates on the fix | 232j L4 r1–r3 (`mpm_antilocking_warrant.py`), 232k S3 HS r1 / r2 (+ r3 reported), 232j L3 r1 (r2, r3 as recorded), 232f `footing_mildcone_r1..r3` (reported, as before). | Each gate unchanged, its band unchanged. Records ending before s = h/2 must be bit-identical. A record that changes is reported for the owner's acceptance, never re-banded. |
| F3 #1107's MPM half | L4 r3 with the fix, to s = 0.2 m (s/h = 1.6); L4 r2 extended to s = 0.4 m (s/h = 1.6). | Reported: whether L4 r3 now reaches s = 0.2 m, its q_max against the [110.28, 134.78] band, the failed attempts and halvings, and where the failures cluster in s/h. |
| F4 SANISAND S3 | The 232k SANISAND probe deck(s) at r1 / r2 with the fix. | Reported only, as in 232k. |

## WP-301 — mode-F restart, with the `mpm contact` rows (232m follow-up; issue #1221)

Kickoff 2026-12-14 (orchestrator, Opus 5.5, started by the 232m orchestrator on the owner's go).
Branch `wp/301-mpm-modef-restart`, one draft PR. Base: `ladruno` @ `d5f9d0046`, the merge of #1220
(232m). Scoping: #1221 comment 7431675709 (§1–4). The owner ruled D1–D5 on 2026-12-14
(#1221 comment 7706298072), all as the scoping recommends, on the condition that the WP brings
no new debt. **D1–D5 are not reopened.** A worker's objection to one goes in its report and to the
owner, never into the code.

**Done when:**
- G1–G5 below pass on one build (all five targets, `ladrunoBuild` checked on the exe and the pyd);
  a miss is reported with its diagnosis, never a widened band;
- the paperwork is in the PR: ADR-232 "Amendment (WP-301, <date>)" to §5.2 (`:287`) and the §1
  non-goal (`:103`); a restart section in `tests/mpm_interface.md` (the scoping's "§6"; the
  file's §6 is the explicit step today, so the worker adds §6.9 "Restart" or a new numbered
  section and says which); `tests/mpm_contact_interface.md` §9 marked superseded for mode F (the
  mode-A refusal stays); the guide; an implementations fragment and a quirk fragment
  ("mode-F materials live in the host, not in Domain elements: a mode-F save sends them itself");
- the warrant package (fork checklist), including `regress.py` at the ready-flip;
- Zone-A green on a dispatched run at the head, then the ready-flip review.

**Facts checked at kickoff** (orchestrator, on `origin/ladruno` @ `d5f9d0046`; the scoping cited
`8f3a83341` and several lines moved. Workers re-quote, never recall):

- *The refusal.* `LadrunoMPMPattern::sendSelf` (`LadrunoMPMPattern.cpp:431-478`) returns −1 in
  `MODE_EXPLICIT` (`:434-439`), and in mode A while `eles.empty() && eng.P.size() > 0` (`:440-445`,
  the before-the-first-step refusal, which stays for mode A). `recvSelf` (`:480-512`) ends in
  `closeOutput()` (`:511`, "the writer is not restored: re-issue `mpm output`"). The pattern's
  header is `ID hdr(8)`, payload under a second dbTag `hostPayloadDbTag` (the FileDatastore clobber
  quirk), then the time series.
- *The pack.* `MPM_PACK_VERSION = 5` (`LadrunoMPMImplicit.cpp:1571`); `setPackVersion` (`:1573-1591`)
  refuses <5 with two-phase and <4 with soil; `packState` (`:1594-1693`) upgrades with a WARNING
  (`:1600-1615`) — D3's pattern; `unpackState` (`:1696-`) accepts 1–5. The comment at `:1658-1660`
  ("Not reachable … mode F has no restart path") becomes reachable in this WP: fix it.
- *Mode-F materials.* `std::vector<NDMaterial *> mats; // one owned copy per particle`
  (`LadrunoMPMPattern.h:330`). Mode A carries them in elements: `LadrunoMPMPoint::sendSelf`
  (`LadrunoMPMPoint.cpp:1506-1553`: classTag in `hdr(5)`, then `mat->sendSelf` at `:1547`) and
  `recvSelf` (`:1555-`); after a restore `relinkElements` (`LadrunoMPMImplicit.cpp:629-`) rebuilds
  `mats[p]`. D1 is this code without the element.
- *Contact state* (`LadrunoMPMCore.h:984-1016`): rows `std::map<std::pair<int,int>,double> contact`
  (`:986`); `ContactTally ctLast` (`:994`, `accepted = −1` when no contact step this epoch), `ctSteps`,
  `ctJnCum, ctJtCum, ctWCum` (`:996`); `contactRecord` and the two dumps (`:998-999`, not packed,
  restore as off by D2); `contactResetTallies` (`:1000-1008`); `contactQuery` the 16 values
  (`:1010-1016`, index 15 `nGapOpen`). The mode-A refusal of a row (C9′) is at
  `LadrunoMPMImplicit.cpp:471-473`, and WP-298's matrix-free driver refuses a row at
  `LadrunoMPMPattern.cpp:1436-1439`; both stay.
- *The lifecycle refusal.* `tests/test_ladruno_mpm_lifecycle.py:543-544`
  (`database File mpm_db`; `expectError database-save { save 1 }`) — G5 turns it into an admission.
- *Mode A's restart tests* (G4, unchanged): `test_ladruno_mpm_implicit_engine.py:184-205+`
  (`restart_bar`, `restart_footing`: wipe/restore Python and Tcl, same-process Tcl, fresh-process
  Python; their band is rel 1e-10, which stays theirs: G1's band for mode F is bit-identity);
  `test_ladruno_mpm_antilocking_kinematics.py`, `test_ladruno_mpm_bspline_basis.py`,
  `test_ladruno_mpm_soil_restart.py`, `test_ladruno_mpm_twophase_refusals.py`,
  `test_ladruno_mpm_wp249_hardening.py` (re-find each restart test by name; the scoping's lines
  are at `8f3a83341`), and the restart guard in `test_ladruno_mpm_contact_gates.py:41`.
- *LadrunoJ2* has `sendSelf`/`recvSelf` (`SRC/material/nD/LadrunoJ2.cpp:526-575`), never exercised
  by an MPM restart until G3.

**Model and effort.**
- **C++ and test worker 301-C: opus · high.** The mode-F branch of `sendSelf`/`recvSelf`, pack v6,
  the rows and tallies, the mode-F relink of `mats`, D3's refusals and upgrades, the tests, the
  paperwork drafts.
- **No oracle worker.** Every gate is self-referential by design (continued vs uninterrupted) or a
  refusal, so there is no independent reference to build. The gates' teeth come from G1's mutants.
- **Ready-flip critic: fable · high, plus `/code-review high`.** The review of record.
- **Runs:** the desktop for everything; esmeralda only if a G1 8-thread run cannot run here
  (`--exclude=node1,node2,node12,node13`, `--mem=50G` with `--exclusive`). The orchestrator
  launches every build and every long run.

**The decisions (owner, 2026-12-14), as the worker implements them.**
- **D1, materials.** Mode F's `sendSelf` sends, after the pattern's header and payload, one ID
  header per particle (classTag, dbTag) and then `mats[p]->sendSelf`. Every material gets its own
  dbTag from `theChannel.getDbTag()`, kept on the material (`setDbTag`) so a second save reuses it.
  `recvSelf` builds each with `theBroker.getNewNDMaterial(classTag)`, sets its dbTag and calls
  `recvSelf`, then puts it in `mats[p]` in particle order. A particle with no material (the
  `elastic` path) sends a classTag of −1 and nothing else. The header grows (`hdr(7)` or a longer
  ID) to say how many materials follow; an older header still reads as mode A.
- **D2, pack v6.** `MPM_PACK_VERSION = 6` adds, after v5's fields: the row count, then
  `[A B μ]` per row in map order; then all 16 values of `contactQuery`'s state (the `ctLast`
  fields, `ctSteps`, the three cumulative sums), written so `mpm debug contact` after a restore
  returns the uninterrupted run's 16 values bit for bit. `contactRecord` and the dumps are not
  packed and restore as off and empty.
- **D3, older packs.** v1–v5 restore as today, with no rows and `contactResetTallies()`. A v≤5 pack
  whose `theMode` is F is refused as corrupt (loud, names the version and the mode). `mpm debug
  packVersion <6` in mode F, or with a contact row, is upgraded to v6 with a WARNING at save, as at
  `Implicit.cpp:1600-1615`.
- **D4, output.** Unchanged: the writer is closed at restore and the deck re-issues `mpm output`.
  Document it in the interface section and the guide for both modes. #1297 is out of scope.
- **D5, when.** Mode F saves between `mpm analyze` calls once particles exist, including before
  the first step. Mode A keeps its before-the-first-step refusal; the difference is documented,
  not copied.

**Pre-registered gates.** Fixed here, before any mode-F restart number. "Bit for bit" means every
compared double is equal (`==`, or equal hex digests of the raw bytes), never a relative band.
The compared state, in every G1–G3 run: every particle array the host exposes (positions,
velocities, accelerations if kept, stress, strain, deformation gradient, volume, mass, body,
pore pressures for two-phase), `mpm particleResponse` for every response the particle's material
answers, the load factor and pseudo-time, the counters, and the 16 `mpm debug contact` values.
The worker lists the observables in its Round-1 report; the orchestrator freezes the list.

| Row | Gate |
|---|---|
| **G1 bit-identity** | N steps straight against N/2, save, `wipe`, restore, N/2 more: the compared state equal bit for bit after the N/2 continued steps (and at the restore point itself). Thread counts: serial, and 1/2/4/8 threads, each saved and restored at the same count; plus save at 1 thread and restore at 8. All three shapes of `implicit_engine.py`'s restart tests: wipe/restore in one Python process, same-process Tcl, fresh-process Python (and a second OpenSees.exe for Tcl). The deck is an elastic + DP two-body mode-F model on `gimp`, with gravity and a `wall`, ≥ 200 particles. |
| G1m mutants (warrant) | Three mutants, behind a debug switch or a compile-time hook the worker proposes, each turn G1 red: (i) the restored materials are fresh copies (no `recvSelf`), (ii) the tallies are not unpacked, (iii) the rows are not unpacked. A mutant that leaves G1 green is a miss of the gate, not of the mutant. |
| **G2 contact mid-slide** | 232m's C4 deck (`incline_slide_2d` + slab, μ 0.3, gimp), saved at a step where `nApproach > 0` and sliding pair nodes exist (stated in the test, checked from the tallies before the save), restored, run to the C4 end time: G1's identity, serial and at 8 threads, and the final `com_disp_x 1` equal to the uninterrupted run's. |
| **G3 materials** | One mode-F restart per admitted material, G1's identity at serial and 4 threads: ElasticIsotropic, LadrunoJ2 (first MPM restart coverage), DruckerPrager, HS, SANISAND on `bspline2` (mid-stage-1, the class-wide flag re-asserted), and a route-S two-phase body (serial only, as route S runs). Each saves after its material has left the elastic range where the material has one (a yielded particle exists, from its response). |
| **G4 packs** | Every mode-A restart test above passes unchanged (no edits to their files except G5's lifecycle line). A v6 mode-A pack with no rows equals a v5 pack's state plus empty rows and zero tallies (compare the restored states). A v5 pack restores with no rows and zero tallies. D3's refusal: a hand-made v5 pack with `theMode` F is refused, loudly. D3's upgrade: `mpm debug packVersion 5` in mode F, and in mode A with a row, writes v6 with the WARNING. |
| **G5 refusals and admissions** | `test_ladruno_mpm_lifecycle.py`'s `database-save` refusal becomes an admission test (mode F saves, before and after the first step, D5). Mode A's before-the-first-step refusal still holds. C9′ holds: a row in mode A is refused at the first `mpm analyze`, and by the matrix-free driver. |
| R reported, not gated | Save and restore wall time and the FileDatastore file count and bytes, at the C4 deck size and at one ~10⁵-particle mode-F deck. `regress.py` at the ready-flip (the step is untouched, so no row should move). |

**Order.**
1. Round 1, 301-C: the design note in the PR (where the per-particle headers go, the header layout,
   the dbTag scheme, how `recvSelf` rebuilds `mats` and anything else the host derives from them,
   the threaded path's state if any, the SANISAND/HS stage handling in mode F) and the observable
   list. Quote the code for each claim. No engine numbers yet.
2. The orchestrator's freeze of the design note and the observable list.
3. The code and G1–G5; one build of all five targets, launched by the orchestrator.
4. The paperwork, the warrant run on one build, `regress.py`, Zone-A, the ready-flip review.

**Round-1 rulings (orchestrator, 2026-12-14, on the design note `e7fd78636`, before any number).**
Each was checked in the source by the orchestrator; they supersede the text above where they differ.

- **Q1 (accepted): the header.** `ID(8)` stays; `hdr(7)` carries N, the number of materials (0 reads
  as mode A, so every older header is unchanged). One `ID(2N)` of (classTag, dbTag) under
  `hostPayloadDbTag`, then each `mats[p]->sendSelf` on its own kept dbTag. `recvSelf` cross-checks
  `hdr(7)` against the mode and the particle count. The SANISAND class-wide flag is re-asserted
  from `sanisandStage` **after** the material loop (`ManzariDafalias::recvSelf` sets `mElastFlag`
  from the record, `ManzariDafalias.cpp:884`). Restore without `wipe` deletes the host's own
  materials and detaches their parameters first.
- **Q2 (accepted): where material-derived observables are compared.** `DruckerPrager::recvSelf`
  and `LadrunoJ2::recvSelf` restore the committed history but not their stress/tangent output
  buffers (`LadrunoJ2.cpp:608-610`; DP's record carries `mEpsilon*`, not `mSigma`). So at the
  restore point G1 compares the host-held items only; the material-derived ones (`mpm
  particleResponse` for every response, `particleData sigZZ`) are compared after **every**
  continued step, bit for bit. G1's band is unchanged: the end-of-run comparison covers the full
  list. Not fixing the two vanilla `sendSelf`s is deliberate (it would change their record size,
  which FileDatastore keys on); it goes in the quirk fragment.
- **Q3 (accepted): v6 also packs the anti-locking state** `alFlag`, `alAveraged`, `alFallback`,
  after the tallies; mode A gains it too. This is today's debt, not new; the owner's "no new debt"
  condition and D2's intent (what `mpm debug`/`mpm info` shows comes back) cover it. Recorded for
  the owner at the ready-flip.
- **Q4 (ruled): route S's `lastGridP` is not packed.** It is cleared and rebuilt every route-S step
  (`LadrunoMPMPattern.cpp:1261-1265`), last-step output like the contact dumps; `mpm info
  gridPressure` is compared after continued steps only.
- **Q5 (accepted, with one addition):** G3 runs the two Python shapes; LadrunoJ2 also runs the
  same-process Tcl shape (its first coverage). G1 and G2 keep every shape.
- **Q6 (accepted): G1m** as compile-time mutant codes 7–9 on 232m's mechanism, three pyd-only mutant
  builds launched by the orchestrator. Mutant (i) is "`recvSelf`, then `revertToStart()`".
- **Q7 (accepted): two gated rows added to G1's file**, both bit for bit against the uninterrupted
  run: restore without `wipe`, and `mpm reset` after a restore (then the same N steps as a fresh
  epoch).
- **Q8 (accepted):** the 8-thread rows are the desktop's evidence, reported in the PR; Zone-A runs
  what its runner has (WP-253's 2/4-thread guards stay).
- **Q9:** mode A's pack drops the matrix-free solver setting (`useMatrixFree`, `mfCfg`). Out of
  scope; a separate issue, opened by the orchestrator.

The observable list of note §7 is frozen with Q2 and Q4 applied. Round 3 next: code and tests in
one batch, then one five-target build.

## WP-306 — MPM hardening: three silent wrong answers (#1109, #1128, #1301; not a §9 phase)

Kickoff 2026-12-15, started by the MPM orchestrator on the owner's order of 2026-12-15 (this WP,
then a fork release, then the phase-8 brief). Branch `wp/306-mpm-hardening` from `origin/ladruno`
@ `d86043714` (after `aa663a4cc`). One draft PR. **The standard:** each command either does what
it says or refuses with a clear message. Nothing silent. No numerics change anywhere: every
existing MPM gate stays bit-identical, no band moves.

**Decisions, with the reason for each** (checked in the source on `d86043714`):

- **#1109 (mode F ignores `gridvel`, `pforce`): already fixed, close with links.** WP-232k (#1108,
  merged 2026-11-18) did what the issue's "Fix" says. Mode F builds `eng.presc` each step
  (`buildPrescribed`, `LadrunoMPMSoil.cpp:416-500`) and every mode-F path applies it through
  `Engine::applyConditions` (`LadrunoMPMCore.h:1844-1849`), which the serial core, the threaded
  core (`LadrunoMPMThreads.h:597,677`), the contact core (`LadrunoMPMContact.h:429-811`) and route S
  (`LadrunoMPMRouteS.h:253-542`) all call. `mpm analyze` refuses a non-zero `pforce` in mode F
  (`LadrunoMPMPattern.cpp:1279-1286`) and `condForce` refuses in mode F
  (`LadrunoMPMImplicit.cpp:358-361`). Pinned by `tests/test_ladruno_mpm_soil_gridvel.py`
  (`test_modef_gridvel_moves_block_exactly`, `test_modef_refuses_pforce`). No code here, so no
  test that fails on today's `ladruno` and no mutant: gate H1 re-runs the existing pins.
- **#1128 (`translate`/`track` without `start` or `profile` prescribes nothing): refuse
  (option a).** The missing `start` is stored as −1e300, so `displacementFactor` is ~1e300 and the
  box leaves the grid (or, `track` with v < 0, covers every node below `hi`). Option (b), a
  missing start read as 0, would give the form a meaning apeGmsh already refuses (#3067); (a)
  matches it and is one predicate. `GridVel::startless()` = (`track` or `translate`) and no
  `profile` and no `start`; `addGridVel` refuses it (both modes, both engines), and `mpm analyze`
  refuses a restored record that has it (a pack written before this WP), naming the gridvel.
- **#1301 (a mode-A restore without `wipe` after a step rebuilds the Domain and drops its
  Parameters): WARN, no re-registration.** Re-creating the Parameters is a design decision
  (`Parameter::sendSelf` is a no-op, so nothing of them is in the database) and not this WP's.
  Refusal would forbid a restore whose particle state is already bit-identical to `wipe` +
  restore (`test_g4_mode_a_restore_without_wipe_after_steps`). The warning goes where the loss
  happens, generic rather than MPM-only: `Domain::recvSelf`'s rebuild branch, before `clearAll()`,
  on a datastore channel, prints one WARNING naming every Parameter tag and the recorder count it
  is about to delete, and saying to re-issue them (a soil stage switch is a Parameter). A `wipe` +
  restore has no Parameters left, so it stays quiet; the live path never reaches the branch.
  Nothing numeric changes, which is what the NeDo program asked of #1301.

**Mutants** (family MPM, by hand — `mutation_gate.py` finds no tests, #1300): **GVSTARTLESS**
(code 11) makes `GridVel::startless()` false; **RSTSILENT** (code 12) skips the `Domain::recvSelf`
warning. Each must turn its own gates red.

**Pre-registered gates** (fixed here, before any code). Tests in
`tests/test_ladruno_mpm_hardening.py` unless named.

| Row | Gate |
|---|---|
| **H1 #1109 pins** | `test_ladruno_mpm_soil_gridvel.py` passes unchanged on this branch's build. |
| **H2 #1128 refusal** | Mode F and mode A, `translate y` and `track y`, each without `start` or `profile`: `mpm gridvel` raises and names the missing `start`/`profile`; no gridvel is registered (a second `gridvel` of the same name is accepted). Python, and the four cases in one classic-Tcl deck (`catch` returns 1). Fails on `d86043714` (accepted). |
| H2c controls | Accepted as today: `translate` + `profile`, `track` + `start 0.0`, a fixed box (no `track`, `translate`) without `start`. |
| **H3 #1128 old record** | A mode-F save with `track y start 1234.5678`, the stored start patched to −1e300 in the datastore files (the pre-WP-306 form), restored after `wipe`: `mpm analyze` refuses and names the gridvel. Fails on `d86043714` (accepted). |
| **H4 #1301 warning** | The `restart_bar` mode-A case with a Parameter (`parameter 7001`) and a recorder, saved, stepped, restored without `wipe`: the output carries one `WARNING` naming 7001 and the recorder; `updateParameter 7001` then errors. Fails on `d86043714` (no warning). |
| H4c controls | `wipe` + restore of the same save: no such WARNING. The continuation equals the uninterrupted run bit for bit (the G4 row's identity, rerun here with the Parameter present). |
| **H5 mutants** | GVSTARTLESS turns H2 and H3 red; RSTSILENT turns H4 red. Floors recorded in the PR. |
| **H6 no regression** | The MPM suites (`tests/test_ladruno_mpm*.py`) pass as on `ladruno`, the known #1310 capture flake excepted (rerun with `-s`); the WP-253 timing check reported (the step is untouched). |
