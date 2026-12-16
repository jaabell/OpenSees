---
title: "AEM HDF5 Contracts — Contract 1 Reconciliation & Contract 2 Minor 4 (Widened)"
project: Ladruno
status: "draft — revised for Round 13 (X1, Q1(a), X2, X3); no C++"
owner: nmora
author: gemini
date: 2026-12-15
related:
  - "[[ladruno_schema_v1]] (the .ladruno v1 layout this extends)"
  - "[[232a_mpm_contracts]] (structural template for Contract 1 / Contract 2 + SWMR CSR crash rule)"
  - "[[69_ladruno_energy_recorder_channels_adr]] (canonical energy balance sign conventions)"
  - "apeGmsh architecture/decisions/0142-aem-blocks-and-interfaces.md (Amendment — 2026-12-15, Slice 5)"
  - "vault reports/plan_2026-12-15_aem_fem_growth_roadmap.md (Owner decisions — 2026-12-15)"
  - "vault reports/review_claude_2026-12-15_aem_round13.md (Round 13 X1–X3 & Owner Q1(a))"
tags: [aem, contract, hdf5, ladruno-format, schema, minor-4]
---

# AEM HDF5 Contracts — Contract 1 Reconciliation & Contract 2 Minor 4 (Widened)

Executable-grade specification for the widened **Contract 2 minor 4** (`.ladruno`, `FORMAT_VERSION = 1`, `FORMAT_MINOR_VERSION = 4`) and the companion **Contract 1** (`<deck stem>.aem.h5`, `FORMAT_VERSION = 1`) reconciliation, incorporating the owner's 2026-12-15 roadmap decisions and Round 13 Q1(a) ruling before any minor-4 C++ or reader code is written.

| | Contract 1 — AEM block-interface model | Contract 2 — AEM + FE results (minor 4) |
|---|---|---|
| Direction | `apeGmsh` / builder → fork | fork (`LadrunoRecorder`) → `apeGmsh` / `apeGmshViewer` |
| File | `<deck stem>.aem.h5`, `FORMAT = "ladruno-aem-model"`, `FORMAT_VERSION = 1` | `.ladruno`, `FORMAT_VERSION = 1`, `FORMAT_MINOR_VERSION = 4` |
| Writer | `apeGmsh` / Python builders | **`LadrunoRecorder` exclusively** (Domain-native Mode A & mixed FE+AEM). Mode F's `AEMWriter` stays frozen at minor `3`. |
| Executable spec | `tests/aem_contracts.py::validate_aem_model` | `Ladruno_scripts/ladruno_recorder_tests/ladruno_format.py::validate` (`_validate_aem`, `_validate_element_active`, `_validate_conversions`) |
| Companion ADR | `apeGmsh` ADR 0142 D1, D2, and Amendment 2026-12-15 (A2) | `apeGmsh` ADR 0142 D3, D4, D6, and Amendment 2026-12-15 (A1–A6) |

---

## 0. Architectural Decisions, Ownership, and Common Conventions

### 0.1 Domain-native home, Mode F freeze at minor `3`, and `LadrunoRecorder` ownership (Owner Decisions #1 & Round 13 Q1(a))

- **Long-term home is Domain-native:** blocks are OpenSees Domain `Node`s, interfaces and contact are `Element`s, and the OpenSees `Analysis` owns every DOF.
- **Mode F (`LadrunoAEMPattern`, `LadrunoAEMPattern3D`, `LadrunoAEMIO::AEMWriter`) stays at Contract 2 minor `3`.** It keeps writing exactly what it writes today, with only two narrow, non-feature changes:
  1. reading reconciled Contract 1 files (`<i4` IDs/pairs and `SET_ID`) in `LadrunoAEMIO::readAEMModel2D`;
  2. fixing the R4-9 `removedEnergy_` bug in `LadrunoAEMPattern` and `LadrunoAEMPattern3D` (§2.9A).
- Mode F gets **no** minor-4 output writer, no hybrid/conversion/FDEM features, and Mode F `sendSelf`/`recvSelf` stays deferred (Owner Decision #3).
- **Contract 2 minor `4` is written exclusively by `LadrunoRecorder`**, for Domain-native (Mode A) and mixed FE+AEM runs. Parity compares Mode F minor `3` with Mode A minor `4` through the readers.

### 0.2 Single-writer ownership rule (Owner Decision #2)

- **At most one SWMR writer owns any `.ladruno` file and any `MODEL_STAGE[k]` within it.** `LadrunoAEMIO::AEMWriter` and `LadrunoRecorder` MUST NEVER open or append to the same `.ladruno` file.
- **Pure Mode-F runs:** `LadrunoAEMIO::AEMWriter` writes a pure-AEM minor-3 file (`EMPTY_PARTITION = 1`, empty `MODEL/NODES`, empty `MODEL/ELEMENTS`).
- **Domain-native (Mode A) and mixed FE+AEM runs (minor `4`, Stage 1+, Stage 2+):** **`LadrunoRecorder` is the sole writer.** It emits the unified `MODEL_STAGE[k]` carrying `MODEL/NODES`, `MODEL/ELEMENTS` (FE elements only; `LadrunoAEMInterface2D/3D` live in `MODEL/AEM_INTERFACES`), `MODEL/AEM_*`, `RESULTS/ON_NODES`, `RESULTS/ON_ELEMENTS` (including `ACTIVE` when FE elements exist), `RESULTS/ON_AEM_*`, `RESULTS/ON_DOMAIN/energyBalance`, and (Stage 2) `RESULTS/ON_DOMAIN/CONVERSIONS`.

### 0.3 Common HDF5 conventions (matching `ladruno_schema_v1.md` and `232a_mpm_contracts.md` §0)

- **Exact little-endian dtypes:** `<i4`, `<i8`, `<u1`, `<u4`, `<f8`. Validators refuse mismatched dtypes; no silent casts.
- **Attribute encodings:** readers accept scalar or 1-element 1-D arrays (`h5::attribute::write`), and fixed-length `NULLTERM` or variable-length UTF-8 strings. Empty strings are **absent** in fork-written files (`SRC/recorder/Ladruno_Hdf5.h:258-279`).
- **Browser-safe integers:** all `int64` CSR offsets stay in `[0, 2^53 - 1]`. All node, block, element, interface, and rebar IDs live in signed `int32` (`[0, 2^31 - 1]`, except `-1` sentinel for rigid ground in `ON_AEM_CONTACTS/PAIR_IDS`).
- **Filters (`C1-FILTER`, `C2-AEM-FILTER`):** only `shuffle` (2), `deflate`/gzip (1), and `fletcher32` (3) — what both `h5wasm` and the fork's runtime-loaded HDF5 read. Dense boolean `ACTIVE` masks **require** `shuffle` + `deflate` (§2.4, §2.5; Round 13 X2).
- **SWMR crash safety (`ladruno_schema_v1.md` §7b.2):** writers use latest HDF5 format (`H5Pset_libver_bounds(LATEST, LATEST)`), 1-step chunks on 2D/3D per-step payload slabs, and always flush payload datasets before appending `STEP`/`TIME` (and CSR `OFFSETS`).

---

## 1. Contract 1 Reconciliation (`<deck stem>.aem.h5`, `FORMAT_VERSION = 1`)

Neither `ladruno` nor `apeGmsh main` has shipped Contract 1 yet (`applied_element_method` has not merged into `ladruno`; ADR 0142 Slice 6 has not merged into `apeGmsh main`). Contract 1 is therefore reconciled in place at `FORMAT_VERSION = 1` so its ID space and provenance attributes match Contract 2 minor 4 and `MODEL/NODES/ID` (`<i4`) from day one.

### 1.1 Root attributes & `PROVENANCE`

| Attribute | Type | Req. | Rule | Change vs prototype |
|---|---|---|---|---|
| `FORMAT` | string | yes | `== "ladruno-aem-model"` (`C1-FMT`) | unchanged |
| `FORMAT_VERSION` | int32 | yes | `== 1` (`C1-VER`, `C1-DTYPE`) | unchanged |
| `GENERATOR` | string | yes | non-empty, e.g. `"apeGmsh"` (`C1-GEN`) | unchanged |
| `SET_ID` | string | yes | canonical 36-char lowercase uuid4 (`C1-SETID`); copied verbatim to Contract 2 `MODEL/AEM_BLOCKS@SOURCE_SET_ID` by `LadrunoRecorder -aemModel` | replaces `MODEL_ID` (aligns with ADR 0142 D1/D6 & MPM 232a) |
| `UNIT_LENGTH`, `UNIT_FORCE`, `UNIT_TIME` | string | yes | non-empty unit symbols of one consistent system (`C1-UNIT`) | unchanged |
| `UNIT_SYSTEM` | string | no | apeGmsh unit-system id when known, e.g. `"N_m_s"`, `"kN_m_s"`; absent when unset (`C1-UNIT`) | added (matches MPM 232a §1.1) |
| `NDM` | int32 | yes | `2` or `3` (`C1-NDM`) | unchanged |
| `NUM_BLOCKS` | int64 | yes | `nb >= 1` (`C1-N`, `C1-DTYPE`) | unchanged |
| `NUM_INTERFACES` | int64 | yes | `ni >= 0` (`C1-N`, `C1-DTYPE`) | unchanged |
| `PLANE_STRAIN_THICKNESS` | float64 | iff `NDM = 2` | finite `> 0`; absent when `NDM = 3` (`C1-THK`) | unchanged |

Optional group `/PROVENANCE` (attributes only, lowercase names, matching `232a_mpm_contracts.md` §1.5): required attributes `apegmsh_version`, `apegmsh_commit`, `session_id` when `GENERATOR == "apeGmsh"` (`C1-PROV`); optional `fem_hash`, `model_hash`.

### 1.2 Reconciled datasets in `/BLOCKS` and `/INTERFACES`

Only the ID/index dtypes change; all physical datasets (`CENTROID`, `MASS`, `INERTIA`, `THICKNESS`, `FIXED_DOFS`, `CONTACT_PROPS`, `VERTICES`, `FACE_SEGMENTS`, `NUM_SPRINGS`, `MAT_KIND`, `MAT_PARAMS` 14-col, `FLAGS`, `REBARS/GEOM`, `REBARS/MAT_PARAMS`) remain unchanged.

| Dataset | Dtype | Shape | Req. | Semantics & rule |
|---|---|---|---|---|
| `BLOCKS/ID` | **`<i4`** | `(nb,)` | yes | **Domain `Node` tag** of each block, strictly increasing, `0 <= id <= 2^31 - 1` (`C1-ID`, `C1-DTYPE`). Shared ID space with `MODEL/NODES/ID`. |
| `BLOCKS/VERTEX_OFFSETS` | `<i8` | `(nb + 1,)` | yes | CSR offsets into `BLOCKS/VERTICES`, `>= 3` verts/block (`C1-VERTS`). |
| `INTERFACES/ID` | **`<i4`** | `(ni,)` | no | Optional Domain `Element` tag per interface, strictly increasing, `>= 0` (`C1-IFACE`). Defaults to `0 .. ni-1` when absent. |
| `INTERFACES/BLOCK_PAIRS` | **`<i4`** | `(ni, 2)` | yes | **0-based positional indices** `[bi, bj]` into `BLOCKS` (`0 <= b < nb`, `bi != bj`; `C1-IFACE`, `C1-DTYPE`). Block node tags are `BLOCKS/ID[bi]`, `BLOCKS/ID[bj]`. |
| `INTERFACES/REBARS/IFACE_IDX` | **`<i4`** | `(nr,)` | iff `REBARS` present | 0-based positional index into `INTERFACES` (`0 <= idx < ni`; `C1-REBAR`, `C1-DTYPE`). |

---

## 2. Contract 2 Minor 4 (`.ladruno`, `FORMAT_VERSION = 1`, `FORMAT_MINOR_VERSION = 4`)

### 2.1 Versioning and minor-3 / minor-1 compatibility

- `INFO/FORMAT_VERSION` stays `1` (`<i4`). `INFO/FORMAT_MINOR_VERSION` becomes `4` (`<i4`, `FORMAT_MINOR_VERSION_AEM_V4 = 4`).
- **Cumulative feature flag (`C2-AEM-MINOR`):**
  - Any `.ladruno` carrying AEM groups needs `FORMAT_MINOR_VERSION >= 3`.
  - Any `.ladruno` carrying any minor-4-only artifact (`ON_AEM_BLOCKS/ACTIVE`, `ON_AEM_INTERFACES/{CRACK_WIDTH,FORCE,STATE_CODE}`, `MODEL/AEM_REBARS`, `RESULTS/ON_AEM_REBARS`, `RESULTS/ON_AEM_CONTACTS`, `RESULTS/ON_ELEMENTS/ACTIVE`, or `RESULTS/ON_DOMAIN/CONVERSIONS`) MUST declare `FORMAT_MINOR_VERSION >= 4`.
  - Mode-F minor-3 files remain valid and readable without modification.
  - **`LadrunoRecorder` minor stamping (`LadrunoRecorder.cpp:1317`):** writes `FORMAT_MINOR_VERSION = 4` when `-active` is requested, `-aemModel` is supplied, or the Domain contains any `LadrunoAEMInterface2D` (`33027`) / `LadrunoAEMInterface3D` (`33028`) element. Ordinary FE-only runs without `-active` keep `FORMAT_MINOR_VERSION = 1` and stay byte-identical. If a later stage on a minor-1 file introduces AEM elements during a layout-step reopen, `LadrunoRecorder` rewrites `INFO/FORMAT_MINOR_VERSION` in place to `4` before re-arming SWMR.

### 2.2 Shared `int32` Domain node-tag identity & mixed-stage deduplication

- **Minor `3` vs minor `>= 4` ID dtypes (`C2-AEM-ID`):**
  - Minor `3` (Mode F): `MODEL/AEM_BLOCKS/ID`, `MODEL/AEM_INTERFACES/ID`, `MODEL/AEM_INTERFACES/BLOCK_PAIRS` are `<i8` in `[0, 2^53 - 1]`.
  - Minor `>= 4` (`LadrunoRecorder`, Domain-native Mode A & mixed): all three MUST be **`<i4`** (`int32`):
    - `MODEL/AEM_BLOCKS/ID`: `<i4` `(nb,)`, strictly increasing, `0 <= id <= 2^31 - 1` — **the block's Domain `Node` tag** (by construction).
    - `MODEL/AEM_INTERFACES/ID`: `<i4` `(ni,)`, strictly increasing, `0 <= id <= 2^31 - 1` — **the interface's Domain `Element` tag** (by construction).
    - `MODEL/AEM_INTERFACES/BLOCK_PAIRS`: `<i4` `(ni, 2)` — **0-based positional indices `[bi, bj]` into `MODEL/AEM_BLOCKS`** (`0 <= bi, bj < nb`, `bi != bj`), pinned explicitly in the contract (closing Round 8 A4). Block node tags are `MODEL/AEM_BLOCKS/ID[bi]` and `MODEL/AEM_BLOCKS/ID[bj]`.
  - `MODEL/AEM_BLOCKS/VERTEX_OFFSETS` stays `<i8` `(nb + 1,)`.
- **Shared node-tag invariant (`C2-AEM-NODETAG`):** on every minor-4 stage with non-empty `MODEL/NODES/ID` (`EMPTY_PARTITION` absent or `0` — i.e. every `LadrunoRecorder` Mode-A and mixed FE+AEM stage), every tag in `MODEL/AEM_BLOCKS/ID` MUST appear in `MODEL/NODES/ID`. Readers and viewers identify rigid-block centroid nodes by membership in `MODEL/AEM_BLOCKS/ID` so a Domain-native block is drawn once as a rigid block and never double-drawn as an orphan FE point.
- **No duplicate interface elements in `MODEL/ELEMENTS`:** `LadrunoRecorder` routes `LadrunoAEMInterface2D` (`33027`) and `LadrunoAEMInterface3D` (`33028`) elements exclusively into `MODEL/AEM_INTERFACES` (and excludes them from `MODEL/ELEMENTS` so viewers never draw redundant 2-node FE line segments over AEM blocks/interfaces). On a pure Mode-A stage, `MODEL/NODES` holds the block centroid nodes (`EMPTY_PARTITION` absent) and `MODEL/ELEMENTS` is empty; on a mixed FE+AEM stage, `MODEL/ELEMENTS` holds the FE elements.

### 2.3 `MODEL/AEM_BLOCKS` geometry, mass, and attributes (minor `>= 4`)

| Attribute | Type | Req. | Rule |
|---|---|---|---|
| `UNIT_LENGTH` | string | yes | non-empty (`C2-AEM-UNIT`); copied from `-aemModel` Contract 1, or `"m"` default |
| `UNIT_FORCE` | string | yes | non-empty (`C2-AEM-UNIT`); copied from `-aemModel` Contract 1, or `"N"` default |
| `UNIT_TIME` | string | yes | non-empty (`C2-AEM-UNIT`); copied from `-aemModel` Contract 1, or `"s"` default |
| `UNIT_SYSTEM` | string | no | non-empty when present, absent when unset (`C2-AEM-UNIT`) |
| `GEOMETRY_SOURCE` | string | yes | `"contract1"` or `"synthesized"` (`C2-AEM-GEOM`; Round 14 Y2). In 3D (`SPATIAL_DIM = 3`), MUST be `"contract1"` (recorder refuses 3D without `-aemModel`). Readers surface a notice when `"synthesized"`. |
| `SOURCE_SET_ID` | string | no | canonical 36-char lowercase uuid4 when present (`C2-AEM-SRC`); copied verbatim from Contract 1 root `SET_ID` when `-aemModel <path.aem.h5>` is supplied, absent otherwise |

- **Block geometry source in `LadrunoRecorder` (Round 14 Y2):**
  - **With `-aemModel <path.aem.h5>` (2D and 3D):** reads reconciled Contract 1 via `LadrunoAEMIO`, matches every Domain AEM block node tag against `BLOCKS/ID` (`<i4`), stamps `GEOMETRY_SOURCE = "contract1"`, and emits exact `LOCAL_VERTICES`, `VERTEX_OFFSETS`, 2D `THICKNESS`, `UNIT_*`, optional `UNIT_SYSTEM`, and `SOURCE_SET_ID`. Refuses if a Domain AEM block node tag is missing from the sidecar.
  - **Without `-aemModel`:**
    - **3D (`SPATIAL_DIM = 3`):** **refused loudly** by `LadrunoRecorder` (avoids fabricating an axis-aligned box for a rotated or non-box 3D polyhedron).
    - **2D (`SPATIAL_DIM = 2`):** `LadrunoRecorder` collects the sorted unique `int32` node tags referenced by all `LadrunoAEMInterface2D` elements in the stage, takes `CENTROID0` from `Node::getCrds()`, `THICKNESS` from incident `LadrunoAEMInterface2D` elements, synthesizes a deterministic convex local polygon around `CENTROID0` from the incident interface face endpoints (clamped to a positive minimum half-extent if degenerate), and stamps `GEOMETRY_SOURCE = "synthesized"`. Readers surface a notice whenever `GEOMETRY_SOURCE == "synthesized"`.
- **Mass and inertia (`C2-AEM-MODEL`):** `MASS` and `INERTIA` come from `Node::getMass()` (`M(0,0)` and `M(2,2)` in 2D; `M(0,0)` and `M(3,3), M(4,4), M(5,5)` in 3D) — or from `-aemModel` when nodal mass is unset. For minor `>= 4`: `KIND == "transient"` requires `MASS > 0` and `INERTIA > 0`; `KIND == "static"` allows finite `MASS >= 0` and `INERTIA >= 0` (static Mode A pushover runs without nodal mass yield `KE == 0`). Minor `3` keeps `> 0` unconditionally.

### 2.4 `RESULTS/ON_AEM_BLOCKS` — minor-4 additions

On minor-4 stages written by `LadrunoRecorder`:
- `STEP <i4 (T,)>`, `TIME <f8 (T,)>`, `DISPLACEMENT <f8 (T, nb, ndof)>` (2D `[ux, uy, rz]` from `Node::getTrialDisp()`; 3D `[ux, uy, uz, rx, ry, rz]` with `[rx, ry, rz] = Log(R)` from the **lowest-tag active incident `LadrunoAEMInterface3D`** committed versor `qCommit_` per Round 14 Y1 — all active incident copies are verified to agree to round-off (`1 - |dot(q_a, q_b)| <= 1e-10`), and when no active incident interface remains the block is written with `ACTIVE == 0` and its last committed rotation; lasting Stage-1 home is one Element owning each block node's SO(3) state per ADR 58 / `LadrunoRigidBody` P2), `VELOCITY <f8 (T, nb, ndof)>` (from `Node::getTrialVel()`), `ACTIVE_CONTACTS <i4 (T,)>` (`0` until Stage 1 Domain contact lands).
- Legacy minor-3 `ENERGY` and `ENERGY_BALANCE` datasets are **optional** on minor-4 stages (Mode F minor 3 keeps writing them; `LadrunoRecorder` minor 4 writes canonical `RESULTS/ON_DOMAIN/energyBalance`, §2.9B).
- **Required minor-4 `ACTIVE` mask:**

| Dataset | Dtype | Shape | Chunk & Filters | Req. | Rule & semantics |
|---|---|---|---|---|---|
| `ACTIVE` | `<u1` | `(T, nb)` | chunk `(1, nb)`, **`shuffle + deflate` REQUIRED** (`level >= 1`) when `nb > 0` (Round 13 X2) | yes (minor `>= 4`) | Values strictly in `{0, 1}` (`C2-AEM-ACTIVE`, `C2-AEM-FILTER`). `1` = active, `0` = deactivated or unborn pre-allocated block (Stage 2). **Physical separation (`SEPARATED == 1`) ≠ deactivation (`ACTIVE == 0`):** detached falling debris stays `ACTIVE == 1`. In Mode A (where `Node` has no `isActive()`), a block is `1` by default and flips to `0` when all its incident AEM elements have `!Element::isActive()` (or, in Stage 1/2, from its block inertia element's `isActive()`). Inactive blocks are hidden by viewers and excluded from contour bounds and `is_debris`. |

### 2.5 `RESULTS/ON_ELEMENTS/ACTIVE` — FE element activity mask (required for FE/mixed stages, minor `>= 4`)

Implements the owner's **"topology superset + masks"** rule on the FE side. Deactivating an FE element (`Element::deactivate()`, `Domain::deactivateElements()`) does not change `MODEL/ELEMENTS` or the recorder's topology fingerprint (`LadrunoRecorder.cpp:748-755`), so it stays inside the open `MODEL_STAGE[k]` and flips `ON_ELEMENTS/ACTIVE/DATA` from `1` to `0`.

```
MODEL_STAGE[<k>]/RESULTS/ON_ELEMENTS/ACTIVE/
  @PARTITION_REDUCTION = "NONE"
  ID    <i4  (nElem,)         strictly increasing FE element tags = exact set of MODEL/ELEMENTS tags
  STEP  <i4  (T,)             strictly increasing analysis step IDs
  TIME  <f8  (T,)             finite simulation times
  DATA  <u1  (T, nElem)       chunk (1, nElem), shuffle+deflate REQUIRED (level >= 1),
                              values strictly in {0, 1} (1 = active, 0 = deactivated / converted)
```

- **Presence & compression rules (`C2-ELEM-ACTIVE`, `C2-AEM-FILTER`):**
  - **Stages with empty `MODEL/ELEMENTS` (`EMPTY_PARTITION = 1` or pure Mode-A stage with no FE elements):** `RESULTS/ON_ELEMENTS/ACTIVE` MUST be **absent**.
  - **FE-only and mixed FE+AEM stages (`MODEL/ELEMENTS` non-empty):** required whenever any FE element deactivates or converts during the stage; optional on FE-only stages with no deactivation (absence means all FE elements in `MODEL/ELEMENTS` are active at every step).
  - **Mandatory compression (Round 13 X2):** `RESULTS/ON_ELEMENTS/ACTIVE/DATA` MUST carry both `shuffle` (filter id `2`) and `deflate` (filter id `1`) whenever `nElem > 0` so large mostly-constant masks compress cleanly (e.g. 500k elements × 2k steps compresses from ~1 GB raw to a few MB).
  - **`LadrunoRecorder` writer behavior:** `recorder ladruno ... -active` (and automatically any mixed FE+AEM stage with non-empty `MODEL/ELEMENTS`) sets `INFO/FORMAT_MINOR_VERSION = 4` and emits `RESULTS/ON_ELEMENTS/ACTIVE` by polling `ele->isActive() ? 1 : 0` at every recorded step. FE-only runs without `-active` keep `FORMAT_MINOR_VERSION = 1` and stay byte-identical.
- **Compatibility with existing `.ladruno` tooling:**
  - `ladruno_format.py::_streaming_results` (`:513-527`) discovers any group under `ON_ELEMENTS` carrying `{DATA, STEP, TIME}`, so `ON_ELEMENTS/ACTIVE` participates in the §7b.2 SWMR `committed_steps(stage)` crash rule automatically.
  - `ON_ELEMENTS/ACTIVE` has **no `COLUMN_MAP`** (paralleling `ON_ELEMENTS/LOCAL_AXES`). `_validate_element_results` skips `rname == "ACTIVE"` (and any non-group child); `_validate_element_active` validates every `C2-ELEM-ACTIVE` invariant. `apeGmshViewer`'s Gauss/layer bucket indexers (`ladrunoElements.ts`, `ladrunoLayers.ts`) skip `ACTIVE` alongside `LOCAL_AXES`.

### 2.6 `RESULTS/ON_AEM_INTERFACES` — minor-4 diagnostics

All minor-3 datasets (`STEP`, `TIME`, `DAMAGE`, `SEPARATED`) remain required. On minor `>= 4` stages carrying `ON_AEM_INTERFACES`, the following three datasets are required (`C2-AEM-IFACE-DIAG`, `C2-AEM-STATE`):

| Dataset | Dtype | Shape | Attrs | Semantics & rule |
|---|---|---|---|---|
| `CRACK_WIDTH` | `<f8` | `(T, ni)` | — | Finite, `>= 0.0` (units `UNIT_LENGTH`). Equal to `0.0` if the interface is deactivated (`!ele->isActive()`) or either incident block has `ACTIVE == 0`; otherwise `max_{s in matrix springs} max(0.0, dun_s)`, computed by a shared helper in `LadrunoAEMKernel{2D,3D}.h` (identical to Mode-A `crackWidth`). |
| `FORCE` | `<f8` | `(T, ni, 3)` (2D) / `(T, ni, 6)` (3D) | `COMPONENTS`: `"N,V,M"` (2D) / `"N,V1,V2,T,M1,M2"` (3D) | Finite. Resultant of all active matrix + rebar springs on the interface expressed in the current deformed mid-plane frame `(n_c, t_c)` (2D) / `(n_c, t1_c, t2_c)` (3D), acting **from block `bi` onto block `bj`** (`N > 0` tension, `N < 0` compression; moments about the deformed interface midpoint). Units: `UNIT_FORCE` and `UNIT_FORCE * UNIT_LENGTH`. Identically `0.0` when `SEPARATED == 1` or inactive. |
| `STATE_CODE` | `<u1` | `(T, ni)` | `STATE_LABELS` *(opt.)*: `"0:intact,1:cracked,2:cut,3:crushed,4:separated"` | Values strictly in `{0, 1, 2, 3, 4}`. Deterministic highest-severity precedence `4 > 3 > 2 > 1 > 0`: `4` = `iface.separated`; `3` = not separated and any matrix spring crushed in compression (`(cut && eps_cut_c < 0)` or `(kind == MAT_CONCRETE && eps_max_c <= -eps_cu)`); `2` = not 4/3 and any matrix spring `cut`; `1` = not 4/3/2 and any matrix spring `cracked`; `0` = intact. **Hard invariant (`C2-AEM-STATE`):** `(STATE_CODE == 4) == (SEPARATED == 1)` at every `(t, i)`. |

### 2.7 `MODEL/AEM_REBARS` and `RESULTS/ON_AEM_REBARS` (optional paired group, minor `>= 4`)

- **Pairing (`C2-AEM-PAIR`):** `MODEL/AEM_REBARS` and `RESULTS/ON_AEM_REBARS` MUST appear together and only when `MODEL/AEM_INTERFACES` is present. Present iff `nr >= 1`; absent when the model has `nr == 0` rebar springs.
- **`MODEL/AEM_REBARS` (static, `nr >= 1`, `C2-AEM-REBAR`):**

| Dataset | Dtype | Shape | Rule & semantics |
|---|---|---|---|
| `ID` | `<i4` | `(nr,)` | Strictly increasing, `0 <= id <= 2^31 - 1` |
| `IFACE_INDEX` | `<i4` | `(nr,)` | 0-based positional index into `MODEL/AEM_INTERFACES`, `0 <= idx < ni` |
| `ANCHOR0` | `<f8` | `(nr, ndm)` | Finite initial world coordinates of rebar piercing point on the interface face (`UNIT_LENGTH`) |
| `AXIS0` | `<f8` | `(nr, ndm)` | Finite initial unit bar axis vector (`|‖axis‖ - 1| <= 1e-5`) |
| `AREA` | `<f8` | `(nr,)` | Finite `> 0.0` cross-sectional bar area (`UNIT_LENGTH^2`) |

- **`RESULTS/ON_AEM_REBARS` (per-step, `T` outputs matching `ON_AEM_BLOCKS`, `@PARTITION_REDUCTION = "NONE"`, `C2-AEM-REBAR`):**

| Dataset | Dtype | Shape | Rule & semantics |
|---|---|---|---|
| `STEP` | `<i4` | `(T,)` | Strictly increasing, equal to `ON_AEM_BLOCKS/STEP` |
| `TIME` | `<f8` | `(T,)` | Finite, equal to `ON_AEM_BLOCKS/TIME` |
| `STRAIN` | `<f8` | `(T, nr)` | Finite current axial engineering strain (dimensionless; `0.0` if ruptured or interface inactive) |
| `STRESS` | `<f8` | `(T, nr)` | Finite current axial stress, tension positive (`UNIT_FORCE / UNIT_LENGTH^2`; `0.0` if ruptured or interface inactive) |
| `STATE_CODE` | `<u1` | `(T, nr)` | Values strictly in `{0, 1, 2}`: `0` = elastic, `1` = yielded (`!cut && (|eps_p| > 0 || |sig_c| >= fy*(1 - 1e-9))`), `2` = ruptured (`cut == true`) |

### 2.8 `RESULTS/ON_AEM_CONTACTS` (ragged CSR, optional in minor `>= 4`)

Optional in minor `>= 4`: absent on Mode-A stages without Domain contact; populated by `LadrunoRecorder` once Stage 1 Domain-hosted block contact lands. Schema, validator, and reader ship in Slice 5. When present on a stage with 0 active contacts across all `T` steps, `OFFSETS` is `(T + 1,)` all zeros and `POINTS`/`FORCE`/`PAIR_IDS` have axis-0 length `0`.

- Group attribute: `PARTITION_REDUCTION = "NONE"`.

| Dataset | Dtype | Shape | Attrs | Rule & semantics (`C2-AEM-CONTACTS`) |
|---|---|---|---|---|
| `STEP` | `<i4` | `(T,)` | — | Strictly increasing, equal to `ON_AEM_BLOCKS/STEP` |
| `TIME` | `<f8` | `(T,)` | — | Finite, equal to `ON_AEM_BLOCKS/TIME` |
| `OFFSETS` | `<i8` | `(T + 1,)` | — | CSR prefix sums: `OFFSETS[0] == 0`, non-decreasing, `OFFSETS[T] == C`, and `OFFSETS[k+1] - OFFSETS[k] == ON_AEM_BLOCKS/ACTIVE_CONTACTS[k]` for every output `k` |
| `POINTS` | `<f8` | `(C, ndm)` | — | Finite world coordinates of each active contact point (`UNIT_LENGTH`) |
| `FORCE` | `<f8` | `(C, ndm)` | `COMPONENTS`: `"Fx,Fy"` (2D) / `"Fx,Fy,Fz"` (3D) | Finite world contact force vector $\mathbf{f}_n + \mathbf{f}_t$ (`UNIT_FORCE`) acting **on block `PAIR_IDS[c, 0]`** from `PAIR_IDS[c, 1]` (or from rigid ground when `PAIR_IDS[c, 1] == -1`) |
| `PAIR_IDS` | `<i4` | `(C, 2)` | — | `[blockTagA, blockTagB]` in the shared `int32` Domain node-tag space: `col 0` in `MODEL/AEM_BLOCKS/ID`, `col 1` in `MODEL/AEM_BLOCKS/ID ∪ {-1}` (`-1` = rigid ground plane), `col 0 != col 1` |

- **SWMR write order & crash rule:** mirror MPM `ON_PARTICLES` (`232a_mpm_contracts.md` §2.5): append `POINTS`, `FORCE`, `PAIR_IDS`, execute `H5Fflush`, then append `OFFSETS[t+1]`, `STEP[t]`, `TIME[t]`. On a killed file, committed outputs `T'` are capped by `min(len(STEP), len(TIME), len(OFFSETS) - 1)` AND the largest `k <= T'` with `OFFSETS[k] <= min(len(POINTS), len(FORCE), len(PAIR_IDS))`.

### 2.9 Mode-F `removedEnergy_` bug fix (R4-9) and canonical `RESULTS/ON_DOMAIN/energyBalance`

#### A. Mode-F `removedEnergy_` bug fix (closes R4-9 remainder without double-counting; Mode F stays at minor `3`)

Because `internalEnergy_` is accumulated as incremental internal work $\int f_{\text{int}} \cdot dq$, the work that loaded an interface before it is cut already sits inside `internalEnergy_`. Simply adding a cut interface's elastic energy $U_i$ to `removedEnergy_` without subtracting it from `internalEnergy_` would double-count $U_i$ and break energy closure. Instead:

1. **Block removal (`removeBlock(bid)`):** before zeroing block velocity, book instantaneous block kinetic energy into `removedEnergy_`:
   - 2D: $K_b = \tfrac{1}{2}\bigl(m_b(v_x^2 + v_y^2) + I_z \omega_z^2\bigr)$;
   - 3D: $K_b = \tfrac{1}{2}\bigl(m_b \|\mathbf{v}_b\|^2 + \boldsymbol{\omega}_{\text{body}}^T \mathbf{J}_0 \boldsymbol{\omega}_{\text{body}}\bigr)$;
   - `removedEnergy_ += K_b;`.
2. **Interface removal (`removeInterface(iid)`, and each active incident interface cut by `removeBlock(bid)`):** compute the instantaneous recoverable elastic strain energy $U_i \ge 0$ stored in the interface's active (uncut) springs via a shared helper `interfaceElasticEnergy(iface)` in `LadrunoAEMKernel{2D,3D}.h`:
   - For each uncut matrix spring $s$ with area $A_s$, length $L_s$, committed stresses $(\sigma_s, \tau_s)$ (or $(\sigma_s, \tau_{1s}, \tau_{2s})$ in 3D):
     - Normal term: $\tfrac{1}{2} A_s L_s \sigma_s^2 / E$ if uncracked or $\sigma_s \le 0$; if cracked in tension ($\sigma_s > 0$) with secant unloading to the origin, $\tfrac{1}{2} A_s L_s \sigma_s \varepsilon_{n,s}$ (where $\varepsilon_{n,s} = \max(0, \Delta u_{n,s}/L_s)$ from current pose, falling back to $\sigma_s^2 / E$ if unavailable).
     - Shear term: $\tfrac{1}{2} A_s L_s \|\boldsymbol{\tau}_s\|^2 / G_{\text{eff},s}$, with $G_{\text{eff},s} = G \cdot c_f$ if uncracked else $\text{res\_shear\_factor} \cdot G \cdot c_f$ (0 if $G_{\text{eff},s} \le 0$).
   - For each uncut rebar spring $r$: $\tfrac{1}{2} A_r L_r \bigl(\sigma_r^2 / E_s + \|\boldsymbol{\tau}_r\|^2 / (G_s \cdot \text{shear\_weight})\bigr)$ (shear term 0 if $G_s \cdot \text{shear\_weight} \le 0$).
   - Reclassify $U_i$ cleanly out of active internal work into removed energy:
     ```cpp
     internalEnergy_ -= U_i;
     removedEnergy_  += U_i;
     ```
3. **Exact invariance & mandatory round-off continuity test (Round 13 X3):** at the removal instant $t_r^- \to t_r^+$, $\Delta(\text{KE} + \text{removed\_energy}) = 0$ and $\Delta(\text{IE} + \text{removed\_energy}) = 0$. The fork PR MUST include a test proving that across both `removeInterface` and `removeBlock` (2D and 3D), `RES` is **continuous to round-off** ($|\text{RES}(t_r^+) - \text{RES}(t_r^-)| \le 10^{-12} \cdot E_{\text{ref}}$), not merely bounded.

#### B. Canonical `RESULTS/ON_DOMAIN/energyBalance` (minor `>= 4`, `C2-AEM-ENERGY`)

Written by `LadrunoRecorder`'s existing `EnergyBalanceSource` + `StreamingSink` (`SRC/recorder/Ladruno_DomainResults.cpp:96-107`, `ladruno_schema_v1.md` §7.3). **Required on `KIND == "transient"` minor-4 AEM stages** (automatically armed by `LadrunoRecorder` on transient AEM stages even if `-G energy` was not explicitly passed); **optional on `KIND == "static"` stages** (written if `-G energy` is requested).

```
MODEL_STAGE[<k>]/RESULTS/ON_DOMAIN/energyBalance/
  @DISPLAY_NAME        = "Energy Balance"
  @COMPONENTS          = "KE,IE,DW,ULW,RES,ERR[,contact_work,removed_energy,initial_ke,conversion_loss]"
  @DIMENSION           = "F*L"
  @PARTITION_REDUCTION = "NONE"
  ID    <i4  (1, 1)           [[0]]  (synthetic domain id 0)
  STEP  <i4  (T,)             equal to ON_AEM_BLOCKS/STEP
  TIME  <f8  (T,)             equal to ON_AEM_BLOCKS/TIME
  DATA  <f8  (T, 1, nComp)    finite, nComp == len(COMPONENTS.split(","))
```

- **Column definitions and closure identity (resolves Round 7 N1 and Round 13 X3):**
  - `KE`: kinetic energy of active bodies ($\ge 0$).
  - `IE`: active internal (+ contact, when present) work.
  - `DW`: cumulative damping work.
  - `ULW`: cumulative external/load work (+ initial kinetic energy when `initial_ke` is present).
  - `contact_work` *(optional attribution split)*: cumulative contact work already inside `IE` (NOT subtracted a second time in `RES`).
  - `removed_energy` *(optional)*: cumulative removed kinetic + elastic strain energy.
  - `initial_ke` *(optional attribution split)*: initial kinetic energy $K_0$ already inside `ULW`.
  - `conversion_loss` *(reserved, optional until Stage 2; `0.0` when absent)*: signed cumulative conversion energy discrepancy (`F*L`), with **positive = mechanical energy removed by the conversion** ($\Delta E_{\text{conv}} = E_{\text{mech, before}} - E_{\text{mech, after}} > 0$ when conversion removes energy from the active domain; negative if conversion injects energy).
  - `RES`:
    $$\text{RES} = \text{ULW} - \bigl(\text{KE} + \text{IE} + \text{DW} + \text{removed\_energy} + \text{conversion\_loss}\bigr).$$
    Because `conversion_loss > 0` represents mechanical energy removed by conversion, subtracting it alongside `removed_energy` keeps `RES` strictly the **unexplained remainder**.
  - `ERR`:
    $$\text{ERR} = \begin{cases} 100.0 \cdot \text{RES} / E_{\text{ref}}, & E_{\text{ref}} > 0 \\ 0.0, & E_{\text{ref}} = 0 \end{cases}, \quad E_{\text{ref}}(t) = \max_{\tau \le t}\bigl(|\text{KE}| + |\text{IE}| + |\text{DW}| + |\text{ULW}| + |\text{removed\_energy}| + |\text{conversion\_loss}|\bigr).$$

### 2.10 Reserved Stage-2 Seams (optional, absent/empty until Stage 2)

1. **`RESULTS/ON_DOMAIN/CONVERSIONS` (CSR conversion event log, `C2-CONV`):**
   - Absent (or `E == 0`) in Mode A Stage 1; populated in Stage 2 (`FE→AEM`, Owner Decision #5).
   - Group attribute: `PARTITION_REDUCTION = "NONE"`.
   - Does **not** carry a `DATA` dataset, so `ladruno_format.py::_streaming_results` skips it cleanly while `_validate_conversions` validates it whenever present.

| Dataset | Dtype | Shape | Rule & semantics (`C2-CONV`) |
|---|---|---|---|
| `EVENT_STEP` | `<i4` | `(E,)` | Non-decreasing analysis step ID of each conversion event |
| `EVENT_TIME` | `<f8` | `(E,)` | Finite simulation time of each event |
| `DIRECTION` | `<u1` | `(E,)` | Values in `{0}` (`0 = FE_TO_AEM`; `1` reserved if rigid-debris freeze ever logs an event) |
| `FE_OFFSETS` | `<i8` | `(E + 1,)` | CSR offsets (`0 .. nFE`) into `FE_ELEMENT_IDS` |
| `FE_ELEMENT_IDS` | `<i4` | `(nFE,)` | `int32` FE element tags deactivated by each event (each tag in `MODEL/ELEMENTS`) |
| `BLOCK_OFFSETS` | `<i8` | `(E + 1,)` | CSR offsets (`0 .. nBlk`) into `BLOCK_IDS` |
| `BLOCK_IDS` | `<i4` | `(nBlk,)` | `int32` Domain node tags of AEM blocks activated by each event (each tag in `MODEL/AEM_BLOCKS/ID`) |
| `IFACE_OFFSETS` | `<i8` | `(E + 1,)` | CSR offsets (`0 .. nIfc`) into `IFACE_IDS` |
| `IFACE_IDS` | `<i4` | `(nIfc,)` | `int32` Domain element tags of AEM interfaces activated by each event (each tag in `MODEL/AEM_INTERFACES/ID`) |
| `ENERGY_DELTA` | `<f8` | `(E,)` | Finite signed `F*L` per-event energy discrepancy $\Delta E_{\text{conv}, e} = E_{\text{mech, before}} - E_{\text{mech, after}}$ (**positive = mechanical energy removed by the conversion**); cumulative sum matches `ON_DOMAIN/energyBalance` column `conversion_loss` |

2. **`conversion_loss` column** in `RESULTS/ON_DOMAIN/energyBalance` (§2.9B).
3. **Single-writer mixed-stage ownership rule** (§0.2): `LadrunoRecorder` owns all minor-4 (Domain-native Mode A and mixed FE+AEM) stages.

---

## 3. Rule-Code Index (Executable Validator Coverage)

Every rule code below must be enforced by `tests/aem_contracts.py` / `ladruno_format.py` and exercised by at least one malformed-fixture test in `tests/test_aem_contracts.py`:

| Code | Scope | Enforces |
|---|---|---|
| `C1-SETID` | Contract 1 root | `SET_ID` is a canonical 36-char lowercase uuid4 |
| `C1-PROV` | Contract 1 `/PROVENANCE` | When `GENERATOR == "apeGmsh"`, `apegmsh_version`, `apegmsh_commit`, `session_id` are non-empty strings |
| `C1-ID` | Contract 1 `BLOCKS/ID` | 1-D `<i4`, strictly increasing, `0 <= id <= 2^31 - 1` |
| `C1-IFACE` | Contract 1 `INTERFACES/*` | `BLOCK_PAIRS` `<i4 (ni, 2)` in `[0, nb)` with `bi != bj`; optional `ID` `<i4 (ni,)` strictly increasing `>= 0` |
| `C1-REBAR` | Contract 1 `INTERFACES/REBARS` | `IFACE_IDX` `<i4 (nr,)` in `[0, ni)`, valid `GEOM`/`MAT_PARAMS` |
| `C2-AEM-MINOR` | Contract 2 `INFO` | Minor `>= 3` for any AEM group; minor `>= 4` if any minor-4 dataset/group (`ACTIVE`, `CRACK_WIDTH`, `FORCE`, `STATE_CODE`, `AEM_REBARS`, `ON_AEM_CONTACTS`, `ON_ELEMENTS/ACTIVE`, `ON_DOMAIN/CONVERSIONS`) is present |
| `C2-AEM-PAIR` | Contract 2 stage | `AEM_BLOCKS ↔ ON_AEM_BLOCKS`, `AEM_INTERFACES ↔ ON_AEM_INTERFACES` (needs blocks), `AEM_REBARS ↔ ON_AEM_REBARS` (needs interfaces) |
| `C2-AEM-ID` | Contract 2 `MODEL/AEM_*` | Minor 3: `<i8`; minor `>= 4`: `<i4` strictly increasing in `[0, 2^31 - 1]` for `ID`, `<i4` in `[0, nb)` with `bi != bj` for `BLOCK_PAIRS` |
| `C2-AEM-NODETAG` | Contract 2 minor `>= 4` | When `MODEL/NODES/ID` is non-empty, every ID in `MODEL/AEM_BLOCKS/ID` appears in `MODEL/NODES/ID` |
| `C2-AEM-UNIT` | Contract 2 `MODEL/AEM_BLOCKS` | Minor `>= 4`: `UNIT_LENGTH`, `UNIT_FORCE`, `UNIT_TIME` non-empty; optional `UNIT_SYSTEM` non-empty when present |
| `C2-AEM-GEOM` | Contract 2 `MODEL/AEM_BLOCKS` | Minor `>= 4`: `GEOMETRY_SOURCE` in `{"contract1", "synthesized"}` (and MUST be `"contract1"` when `SPATIAL_DIM = 3`, Round 14 Y2) |
| `C2-AEM-SRC` | Contract 2 `MODEL/AEM_BLOCKS` | Optional `SOURCE_SET_ID` is canonical lowercase uuid4 |
| `C2-AEM-ACTIVE` | Contract 2 `ON_AEM_BLOCKS` | Minor `>= 4`: `ACTIVE` `<u1 (T, nb)` values in `{0, 1}`, **must use `shuffle` + `deflate` when `nb > 0`** (X2) |
| `C2-AEM-IFACE-DIAG` | Contract 2 `ON_AEM_INTERFACES` | Minor `>= 4`: `CRACK_WIDTH` `<f8 (T, ni) >= 0`, `FORCE` `<f8 (T, ni, 3|6)` with exact `COMPONENTS`, `STATE_CODE` `<u1 (T, ni)` in `0..4` |
| `C2-AEM-STATE` | Contract 2 `ON_AEM_INTERFACES` | Minor `>= 4`: `(STATE_CODE == 4) == (SEPARATED == 1)` at every `(t, i)` |
| `C2-AEM-REBAR` | Contract 2 `*AEM_REBARS` | Shapes, dtypes, `IFACE_INDEX in [0, ni)`, unit `AXIS0`, `AREA > 0`, `STATE_CODE in {0,1,2}`, matching `STEP`/`TIME` |
| `C2-AEM-CONTACTS` | Contract 2 `ON_AEM_CONTACTS` | CSR `OFFSETS` `<i8 (T+1,)` with `diff == ACTIVE_CONTACTS`, finite `POINTS`/`FORCE` (`COMPONENTS`), `PAIR_IDS <i4 (C, 2)` in `AEM_BLOCKS/ID` (or `-1` ground for col 1) |
| `C2-AEM-ENERGY` | Contract 2 `ON_DOMAIN/energyBalance` | Minor `>= 4` `KIND == "transient"` AEM stage (and whenever present): canonical `StreamingSink` layout, `ID=[[0]]`, `COMPONENTS` starting with `KE,IE,DW,ULW,RES,ERR`, finite `DATA` |
| `C2-ELEM-ACTIVE` | Contract 2 `ON_ELEMENTS/ACTIVE` | Minor `>= 4`, forbidden when `MODEL/ELEMENTS` is empty, `ID` `<i4` bijection with `MODEL/ELEMENTS`, `DATA` `<u1 (T, nElem)` in `{0, 1}` **with `shuffle` + `deflate` required when `nElem > 0`** (X2), valid `STEP`/`TIME` |
| `C2-CONV` | Contract 2 `ON_DOMAIN/CONVERSIONS` | Minor `>= 4`, valid CSR offsets, `DIRECTION in {0}`, all referenced FE/block/interface tags exist in `MODEL/*`, finite `ENERGY_DELTA` |
| `C2-AEM-FILTER` | All Contract 2 AEM/minor-4 datasets | Only `shuffle`, `deflate`, `fletcher32` |

---

## 4. Fork PR Implementation Scope (After Design Review)

- **Branch & base:** `applied_element_method` worktree → PR targeting `ladruno`.
- **Centre of the PR — Domain-native `LadrunoRecorder` minor-4 writer:**
  1. `Ladruno_implementation/aem_contracts_v1_minor4.md` (this spec);
  2. `Ladruno_scripts/ladruno_recorder_tests/ladruno_format.py` (`FORMAT_MINOR_VERSION_AEM_V4 = 4`, `_validate_aem` minor-4 rules, `_validate_element_active`, `_validate_conversions`, `shuffle+deflate` check on `ACTIVE` masks, `_streaming_results` compatibility);
  3. `tests/aem_contracts.py` + `tests/test_aem_contracts.py` (Contract 1 `<i4`/`SET_ID` reconciliation + minor-4 synthetic writer + malformed-fixture test for every rule code in §3);
  4. `SRC/element/ladrunoAEM/LadrunoAEMKernel{2D,3D}.h` + read-only diagnostic accessors on `LadrunoAEMInterface{2D,3D}.{h,cpp}` (shared `computeInterfaceCrackWidth`, `computeInterfaceResultantForce`, `computeInterfaceStateCode`, `interfaceElasticEnergy`, rebar state helpers, and read-only accessors for `LadrunoRecorder`);
  5. `SRC/recorder/Ladruno_AEMResults.{h,cpp}` (new fork-authored module) + `SRC/recorder/LadrunoRecorder.{h,cpp}` + `SRC/recorder/CMakeLists.txt`:
     - dynamic `FORMAT_MINOR_VERSION` (`4` when `-active`, `-aemModel`, or Mode-A AEM elements are present; `1` unchanged for ordinary FE-only runs);
     - `LadrunoRecorder` emits `MODEL/AEM_BLOCKS` (`ID` = Domain `Node` tag `<i4`, `-aemModel` exact geometry or deterministic fallback), `MODEL/AEM_INTERFACES` (`ID` = Domain `Element` tag `<i4`, excluded from `MODEL/ELEMENTS`), optional `MODEL/AEM_REBARS`, `RESULTS/ON_AEM_BLOCKS` (with `shuffle+deflate` `ACTIVE`), `RESULTS/ON_AEM_INTERFACES` (`DAMAGE`, `SEPARATED`, `CRACK_WIDTH`, `FORCE`, `STATE_CODE`), optional `RESULTS/ON_AEM_REBARS`, `RESULTS/ON_ELEMENTS/ACTIVE` (`shuffle+deflate`, `-active` opt-in & mixed FE+AEM stages), and canonical `RESULTS/ON_DOMAIN/energyBalance` via existing `EnergyBalanceSource`/`StreamingSink`;
     - live C++ end-to-end tests: (a) 2D & 3D Mode A static and transient runs recorded by `LadrunoRecorder` → `validate_aem_results()` clean; (b) mixed FE + Mode A stage with `deactivateElements` → `ON_ELEMENTS/ACTIVE` + `ON_AEM_BLOCKS` + `C2-AEM-NODETAG` verified; (c) Mode A minor 4 vs Mode F minor 3 parity check on elastic + cracking benchmark.
- **Mode F minimal scope (stays frozen at minor `3`):**
  6. `SRC/domain/pattern/ladrunoAEM/LadrunoAEMIO.cpp` (`readAEMModel2D` only: read reconciled Contract 1 `<i4` `BLOCKS/ID`, `<i4` `BLOCK_PAIRS`, `<i4` `REBARS/IFACE_IDX`, `SET_ID`, optional `UNIT_SYSTEM`; **`AEMWriter` remains untouched at minor `3`**);
  7. `SRC/domain/pattern/ladrunoAEM/LadrunoAEMPattern{,3D}.cpp` (R4-9 `removedEnergy_` bug fix only: reclassify cut-interface elastic strain energy $U_i$ from `internalEnergy_` to `removedEnergy_` via `interfaceElasticEnergy`, verified by a round-off `RES`-continuity test across `removeInterface` and `removeBlock` in 2D and 3D).
- **Explicitly out of scope (untouched):**
  - `C:/Users/nmb/Documents/Github/OpenSees` (owner's working tree);
  - `LadrunoSnapshot.h` / `LadrunoStateSlots.h` (parallel Claude snapshot-port session);
  - `LadrunoAEMIO::AEMWriter` (frozen at minor `3` per Round 13 Q1(a));
  - Mode F `sendSelf`/`recvSelf` (deferred per Owner Decision #3);
  - Stage 1 Domain contact Element, Stage 1 RBE2 hybrid deck, Stage 2 `CONVERSIONS` population (future slices).
