---
title: "ADR-296 — Element activation that keeps the sparsity (ladrunoActivate), voxel-hex formulation choice, staged eigen"
project: Ladruno
status: implemented in WP-296 (draft PR #1286), gates green on the worktree build
priority: high
owner: nmora
date: 2026-12-11
wp: WP-296
related: ["apeBambu docs/PRINT_PHYSICS_PROGRAM.md §3.C (C1, C2, C3)", "ADR-75 (Pardiso symbolic once per pattern)", "WP-168 (LadrunoCommandTable)", "StagedStrain / InitDefGrad"]
tags:
  - adr
  - analysis
  - staged-construction
  - element
---

# ADR-296 — Element activation that keeps the sparsity

Phase 0 of workstream C of the print-physics program (apeBambu
`docs/PRINT_PHYSICS_PROGRAM.md` §3.C). Three items:

- **C1** element activation that keeps equation numbering and sparsity, so
  `system Pardiso` reuses its symbolic factorisation across print stages
  (also: staged construction in structural work);
- **C2** which hex formulation to use for voxel models of PLA (stdBrick locks
  in bending);
- **C3** a staged eigen recipe (first modes of the partial print per stage).

## 1. What

**C1.** One fork command, `ladrunoActivate`, wired in all three interpreters
(openseespy / openseesmp, DL Tcl, classic `OpenSees.exe`) through
`SRC/interpreter/LadrunoCommandTable.h`:

```
ladrunoActivate on|off <eleTag> ...           switch elements; returns the number changed
ladrunoActivate on|off -range <first> <last>   inclusive tag range (missing tags are skipped)
ladrunoActivate status <eleTag>                1 active, 0 inactive, -1 no such element
ladrunoActivate inactive                       number of inactive elements in the domain
ladrunoActivate orphans                        number of orphan nodes currently stamped
ladrunoActivate stamp on|off                   orphan-DOF stamp (default on); see D3
```

An inactive element contributes **nothing** to the tangent (K, Ki, C, M, Kg),
the resisting force, inertia, damping or body force. It keeps its
`FE_Element`, its DOF_Groups and its place in the graph, so the equation
numbering and the sparsity pattern never change: no `domainChanged`, no
`setSize`, no new PARDISO phase 11.

**C2.** A voxel cantilever study (§5) picks the formulation for voxel models,
and the 1/9 Bride model is rerun with it.

**C3.** `Ladruno_files/testbed/print_staged_eigen/staged_eigen.py` (Zone B, a
script, no C++): first modes of the partial print at each stage on one Pardiso
factorisation pattern.

**Not in scope** (follow-ups, §7): strain-free birth for accumulated
(incremental) staged construction; skipping `update`/`commit` of inactive
elements; masking inactive elements in recorders; parallel (OpenSeesMP)
partitioned domains; heat conduction with the same activation (C5).

## 2. Why

A voxel print model is built once (all layers) and then analysed at each
stage with the elements above the current layer switched off. Rebuilding the
model per stage costs the model build and, with PARDISO, a fresh METIS ordering
and symbolic factorisation every stage (the symbolic phase is a large share of
a 0.3–0.7 M DOF solve). With activation the pattern is fixed, and the stage
costs one numeric factorisation. The same need exists in staged construction
of buildings and excavations.

## 3. What already exists (surveyed at `ae9090726`)

Upstream (José Abell) has most of the mechanism, unreachable:

- `Element::activate()/deactivate()/isActive()` and the flag
  `is_this_element_active` (`SRC/element/Element.{h,cpp}`); virtual
  `onActivate()/onDeactivate()` whose default prints a one-time "not
  implemented" notice.
- `FE_Element` already gates every assembly entry on `myEle->isActive()`:
  `addKtToTang`, `addCtoTang`, `addMtoTang`, `addKiToTang`, `addKgToTang`,
  `addKpToTang`, `addRtoResidual`, all the `addK*/M*ForceTo*` inertia and
  damping paths, and `updateElement`. The fork's threaded assembly (WP-192)
  goes through `FE_Element::getTangent/getResidual`, so it inherits the gate.
- `Domain::activateElements/deactivateElements(const ID&)`.
- Classic-Tcl procs `elementActivate` / `elementDeactivate` in
  `SRC/tcl/commands.cpp` — **declared and defined but never registered** with
  `Tcl_CreateCommand`, so no interpreter can reach any of it. openseespy has
  no binding at all.

What is missing: a command, the singular system from orphan nodes (D3), and a
measured statement that the factorisation is reused.

## 4. Decisions

**D1 — Reuse the upstream flag; no new flag.** `ladrunoActivate` calls
`Element::activate()/deactivate()`. No new member on `Element`, no change to
the `FE_Element` gates.

**D2 — No domain change.** The command never calls `Domain::domainChange()`.
Numbering, graph, `LinearSOE::setSize` and PARDISO's symbolic phase are
untouched. What *does* still trigger a domain change between stages is the
user's: `fix`/`sp`/`equalDOF`, `eleLoad` (Domain::addElementalLoad calls
`domainChange()`), a load pattern carrying SPs, `wipeAnalysis`, new nodes or
elements. A plain pattern of nodal loads, `remove loadPattern` without SPs,
`reset` and `loadConst` do not (verified in `Domain.cpp`). Recorded as a quirk.

**D3 — Orphan DOFs get a diagonal-only stamp.** A node whose every attached
element is inactive has an all-zero row: the system is singular (PARDISO
SPD fails or perturbs pivots silently). Options:

| Option | Keeps sparsity | Exact vs fresh model | Verdict |
|---|---|---|---|
| fix them (`fix`/SP) | no: SP change = domainChange + renumber | yes | rejected (defeats C1) |
| soft inactive element (ε·K_e, ANSYS EKILL style) | yes | no: O(ε) coupling into active DOFs | rejected for the 1e-10 gate |
| **diagonal stamp k_ii on orphan DOFs only** | yes (diagonal is always in the graph) | **yes**: no off-diagonal term, orphan DOFs decouple exactly | **chosen** |

The stamp value is the inactive element's own initial-stiffness diagonal at
that DOF (`getInitialStiff()(i,i)`, cached once when `ladrunoActivate` runs),
so it has the model's scale and pivots like a real row. Exactly one inactive
element stamps each orphan node: the first one met in domain element order.
The stamp goes into `addKtToTang` and `addKiToTang` of the owning inactive
`FE_Element` (so static, transient and eigen K see it) and nowhere else: no
mass, no resisting force. Consequences, all deliberate:

- an orphan DOF's equation reads `k u = P`; with no load on it, `u` stays where
  it was (0 for a never-born node);
- eigen: orphan DOFs have stiffness and no mass, i.e. infinite frequency — not
  returned by shift-invert Arpack. A user nodal `mass` on an orphan node would
  create a spurious mode ω² = k/m; recorded as a quirk;
- `ladrunoActivate stamp off` restores upstream behaviour (no stamp), for users
  who constrain orphans themselves.

Orphan bookkeeping is recomputed on every `ladrunoActivate on|off` call:
O(elements × nodes-per-element), negligible next to a factorisation.

**D4 — State semantics: per-stage total analyses are exact; births are not
strain-free.** `Domain::update/commit` still visit inactive elements (upstream
behaviour, unchanged). For linear elastic material this only costs time. A
newborn element in an *accumulated* staged run sees whatever displacement its
nodes already have (the layer below sagged), i.e. it is born strained. The
print program's mechanics (wobble per stage under the nozzle load, per-stage
modes) are per-stage total analyses: `reset` then analyse the stage. That is
what the C1 gate tests. Strain-free birth for accumulated nonlinear staging
is a follow-up (§7).

**D5 — Element hooks.** `LadrunoBrick` overrides `onActivate/onDeactivate` as
no-ops (it holds no state that activation must refresh), so the upstream
notice does not print for it. Vanilla elements (`stdBrick` …) are not touched:
they print the upstream one-time notice, which is harmless.

**D6b — Reactions skip inactive elements.** `Domain::calculateNodalReactions`
(upstream) added every element's resisting force to `nodeReaction`, inactive
or not, so an inactive element touching a support put its body force into the
reaction. It now skips `!isActive()` elements (`// Ladruno WP-296`). Before
WP-296 no interpreter could deactivate an element, so no existing result
changes. Found while writing gate G6.

**D6 — Recorders are not masked.** An inactive element still answers
`eleResponse` from the current node displacements. Post-processing masks with
`ladrunoActivate status` (apeGmsh's stage slider, B4, will carry the mask).

## 5. C2 — formulation for voxel hexes (study)

Setup (`Ladruno_files/testbed/print_voxel/voxel_cantilever.py`): box cantilever
L × B × H, B = H = 4 mm, clamped at x = 0, tip shear P = 1 N at x = L as
consistent nodal forces of a uniform traction; cubic hexes (voxels), `n`
elements through depth and width (1–4). PLA E = 3500 MPa, ν = 0.35. Reference:
Timoshenko δ = PL³/(3EI) + PL/(κGA), κ = 10(1+ν)/(12+11ν) (rectangle), plus a
3D reference with LadrunoBrick20 at n = 4 (the clamped root restrains Poisson
contraction, which beam theory does not see).

### 5.1 Cantilever — δ / δ_Timoshenko (engine `1ea74e7e1`)

| L/H = 10 | n = 1 | n = 2 | n = 3 | n = 4 |
|---|---|---|---|---|
| `stdBrick` (= `LadrunoBrick -formulation std`) | 0.614 | 0.850 | 0.921 | 0.949 |
| `bbar` | 1.243 | 0.971 | 0.978 | 0.982 |
| **`eas`** | **0.981** | **0.982** | **0.985** | **0.987** |
| `uri` (default stiffness hourglass) | 0.749 | 0.886 | 0.938 | 0.959 |
| `ssp` | 0.988 | 0.982 | 0.985 | 0.987 |
| H20 3D reference (n = 4) | | | | 0.989 |

At L/H = 5: eas 0.957 / 0.961 / 0.969 / 0.974, ssp 0.969 / 0.963 / 0.970 /
0.974, stdBrick 0.604 / 0.833 / 0.905 / 0.935, H20 reference 0.978.

**Decision: `LadrunoBrick -formulation eas` for voxel models.** It is within
1.3–1.9 % of Timoshenko at L/H = 10 for every n (the program's "within 2 %"
gate) and within ~1 % of the 3D H20 answer at any n, including one voxel
through a neck. `ssp` is as accurate on undistorted voxels and ~15–25 %
cheaper per solve; `eas` stays the default because it does not depend on
hourglass control and holds on distorted (octree, smoothed) hexes. `stdBrick`,
`std` and `uri` (default hourglass) lock in bending; `bbar` is too soft at
n = 1 (1.24). Pinned in CI by `tests/test_wp296_voxel_cantilever.py`.

### 5.2 1/9 Bride rerun (copy of `fe_voxel.py`, 1 N along x on the top 3 mm)

| voxel | element | top compliance mm/N | waist σ_zz p99 / max MPa per N | legs p99 | waist / legs |
|---|---|---|---|---|---|
| 1.5 mm | stdBrick | 5.48 | 4.86 / 6.94 | 2.27 | 2.14 |
| 1.5 mm | **eas** | **5.95** | **5.57** / 7.45 | 2.39 | 2.33 |
| 1.0 mm | stdBrick | 6.32 | 7.37 / 8.78 | 2.93 | 2.52 |
| 1.0 mm | **eas** | **6.65** | **8.15** / 9.55 | 3.07 | 2.66 |
| 0.75 mm | stdBrick | 7.41 | 6.67 / 13.51 | 2.85 | 2.34 |
| 0.75 mm | **eas** | **7.71** | **7.01** / 13.88 | 2.89 | 2.43 |

The stdBrick rows reproduce apeBambu `SUPPORT_ORIENTATION_SCOPE.md` §2.9
(5.5 / 6.3 / 7.4 mm/N; waist p99 4.9 / 7.4 / 6.7). `ssp` is within 1–3 % of
`eas` throughout. Reading:

- Locking made the stdBrick model 8 % (1.5 mm), 5 % (1.0 mm) and 4 % (0.75 mm)
  too stiff at the top, and under-read the waist p99 by 13 %, 10 % and 5 %.
- The top compliance still rises with resolution under `eas` (5.95 → 6.65 →
  7.71 mm/N), so that rise is mostly geometry (thin features captured at finer
  voxels), not locking. It needs the adaptive (octree) mesh of phase 4 to settle.
- Waist p99 under `eas`: 5.6 → 8.2 → 7.0 MPa per N — about 7–8 MPa/N; the
  ranking (waist first, 2.3–2.7× the legs) is unchanged. The band maximum keeps
  growing (stair-step corners); use the p99.
- Solve times of these runs were taken while a fork build ran on the same
  machine and are not reported.

## 6. Gates

| Gate | What | Where |
|---|---|---|
| G1 | staged run (one model, `ladrunoActivate` per stage, `reset` + analyse) equals the same stage built as a fresh model: max abs nodal displacement difference ≤ 1e-10 × max |u|, stdBrick and LadrunoBrick-eas, static | `tests/test_wp296_element_activation.py` |
| G2 | the symbolic factorisation is reused: profiler `soe.symbolic` calls = 1 over N stages on the staged model, N over N fresh models | same |
| G3 | without the stamp an orphan node makes the system fail or perturb; with it the stage solves and orphan DOFs stay at 0 | same |
| G4 | staged eigen: first modes per stage equal fresh-model modes to 1e-8 relative | same |
| G5 | classic `OpenSees.exe` answers the same deck (parity) | `tests/tcl/` deck driven from the pytest |
| G6 | inactive elements contribute no mass / body force: gravity on a half-active column equals gravity on the fresh half column | same as G1 |

## 7. Risks / open questions

> [!question]
> Strain-free birth for accumulated staged runs: subtract the nodal
> displacement at activation inside the element (needs per-element storage)
> or route through `StagedStrain` (auto-capturing small-strain wrapper)?
> Owner's call before structural staged-construction use.

> [!question]
> Skip `update()`/`commit()` of inactive elements in `Domain`? Saves time on
> early print stages (most elements inactive) and stops inactive nonlinear
> materials from accumulating history, but changes vanilla `Domain` loops.

- OpenSeesMP partitioned domains: the command acts on the local domain only;
  not supported in this WP (no parallel test).
- A user who calls `fix` between stages forces a renumber; the reuse is lost
  but results stay right.

## Implementation log

**2026-12-11 — WP-296, PR #1286, branch `wp/296-element-activation`.** Worktree build
`9be6a1d55` (all 5 targets, Windows, MSVC 19.50, MKL PARDISO).

Code: `SRC/domain/domain/LadrunoActivation.{h,cpp}` (command core + orphan registry),
`FE_Element::addKtToTang/addKiToTang` (stamp for inactive elements),
`Domain::calculateNodalReactions` (skip inactive, D6b), the `LadrunoCommandTable.h`
row with its DL (`OPS_LadrunoActivate`) and classic (`ladrunoActivate`) bridges,
no-op `LadrunoBrick::onActivate/onDeactivate`.

Gates (`tests/test_wp296_element_activation.py`, 3×2×6 voxel print with a ledge from
layer 4, gravity body force + a 1 N nozzle load on the current top, PARDISO SPD):

| Gate | Result |
|---|---|
| G1 staged == fresh | max rel. diff per stage ≤ 1.8e-14 (stdBrick), ≤ 1.4e-14 (eas); orphan DOFs exactly 0.0 |
| G2 symbolic reuse | profiler `soe.symbolic` calls: **1** staged over 6 stages vs **6** fresh |
| G3 orphans | stamp off + ProfileSPD → `analyze` fails; stamp on → solves. Stamp off + PARDISO does NOT fail: it perturbs 36–171 pivots per stage and warns (the silent-wrong-answer case D3 avoids) |
| G4 eigen | 3 modes per stage equal fresh models to 1e-8 rel. |
| G5 classic Tcl | `OpenSees.exe` returns the same changed/orphan/status counts and tip displacement (1e-10) |
| G6 body force | bed reaction = active weight only (1e-10), incl. an inactive element on the bed |

Counter: orphan nodes per stage 57 / 48 / 39 / 24 / 12 / 0.

Regression (local, Windows, worktree `9be6a1d55`): `pytest -m zone_a` → 6025 passed, 15 failed, 300 skipped, 36 xfailed (53 min). The 15 are bit-identity / digest pins (MPM two-phase T10, SANISAND CPPM, PDMY03/PDMY substep, 260c2 IMPL-EX refusal, WP-270 mortar digest, WP-291 HS); the same tests fail on the pre-WP-296 engine `0d9991371` (17 there), so they are platform pins (Linux CI digests), not WP-296. Zone-A on CI is the gate of record.

**C3 on the 1/9 Bride (1.5 mm voxels, 101 k DOF, eas, 15 mm stages):** 12 stages in
53 s, **one** PARDISO symbolic phase. First mode of the partial print falls from
~1.9 kHz (15 mm) to 85 Hz (45 mm), 35 Hz (90 mm), 22 Hz (135 mm) and 14.4 Hz for the
finished figure (f2 15.3 Hz, f3 45.6 Hz).
First run without island handling returned 0 Hz modes at 7 of 12 stages: a partial
print holds regions not yet face-connected to the bed (skirt hem, arms), which in the
real print stand on supports. `staged_eigen.py` now keeps them inactive per stage and
reports their size (up to 1,384 voxels ≈ 4.7 cm³ at the 60 mm stage) — a support-demand
measure in its own right.

Surprises: upstream's activation existed in full but was unreachable (procs never
registered); reactions leaked inactive elements' forces (D6b); the profiler's
per-scope `calls` attribute is enough to gate factorisation reuse, no solver counter
needed.
