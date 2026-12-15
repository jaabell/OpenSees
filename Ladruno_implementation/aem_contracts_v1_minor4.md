---
title: "AEM HDF5 Contracts — Contract 1 Reconciliation & Contract 2 Minor 4 (Widened)"
project: Ladruno
status: "draft — design for review; no C++"
owner: nmora
author: gemini
date: 2026-12-15
related:
  - "[[ladruno_schema_v1]] (the .ladruno v1 layout this extends)"
  - "[[232a_mpm_contracts]] (structural template for Contract 1 / Contract 2 + SWMR CSR crash rule)"
  - "[[69_ladruno_energy_recorder_channels_adr]] (canonical energy balance sign conventions)"
  - "apeGmsh architecture/decisions/0142-aem-blocks-and-interfaces.md (Amendment — 2026-12-15, Slice 5)"
  - "vault reports/plan_2026-12-15_aem_fem_growth_roadmap.md (Owner decisions — 2026-12-15)"
tags: [aem, contract, hdf5, ladruno-format, schema, minor-4]
---

# AEM HDF5 Contracts — Contract 1 Reconciliation & Contract 2 Minor 4 (Widened)

Executable-grade specification for the widened **Contract 2 minor 4** (`.ladruno`, `FORMAT_VERSION = 1`, `FORMAT_MINOR_VERSION = 4`) and the companion **Contract 1** (`<deck stem>.aem.h5`, `FORMAT_VERSION = 1`) reconciliation, implementing the owner's 2026-12-15 roadmap decisions before any minor-4 C++ or reader code is written.

| | Contract 1 — AEM block-interface model | Contract 2 — AEM + FE results (minor 4) |
|---|---|---|
| Direction | `apeGmsh` / builder → fork | fork → `apeGmsh` / `apeGmshViewer` |
| File | `<deck stem>.aem.h5`, `FORMAT = "ladruno-aem-model"`, `FORMAT_VERSION = 1` | `.ladruno`, `FORMAT_VERSION = 1`, `FORMAT_MINOR_VERSION = 4` |
| Executable spec | `tests/aem_contracts.py::validate_aem_model` | `Ladruno_scripts/ladruno_recorder_tests/ladruno_format.py::validate` (`_validate_aem`, `_validate_element_active`, `_validate_conversions`) |
| Companion ADR | `apeGmsh` ADR 0142 D1, D2, and Amendment 2026-12-15 (A2) | `apeGmsh` ADR 0142 D3, D4, D6, and Amendment 2026-12-15 (A1–A6) |

---

## 0. Architectural Decisions, Ownership, and Common Conventions

### 0.1 Domain-native home and Mode F freeze boundary (Owner Decision #1)

- **Long-term home is Domain-native:** blocks are OpenSees Domain `Node`s, interfaces and contact are `Element`s, and the OpenSees `Analysis` owns every DOF.
- **Mode F (`LadrunoAEMPattern`, `LadrunoAEMPattern3D`) is frozen** as the oracle and fast path for pure-AEM collapse runs. Mode F receives **no** hybrid, adaptive-conversion, or FDEM features. The only Mode F edits allowed under minor 4 are contract-conformance updates:
  1. preserving declared `int32` Domain node-tag block IDs through `loadModelFile`, `addBlock`/`addBoxBlock`, and `AEMWriter`;
  2. emitting the minor-4 diagnostics (`ACTIVE`, `CRACK_WIDTH`, `FORCE`, `STATE_CODE`, rebars, contacts, `SOURCE_SET_ID`/units, `ON_DOMAIN/energyBalance`);
  3. completing `removedEnergy_` (R4-9 remainder, §2.9).
- Mode F `sendSelf`/`recvSelf` stays deferred (Owner Decision #3).

### 0.2 Single-writer ownership rule (Owner Decision #2 — reserved for Stage 1/2)

- **At most one SWMR writer owns any `.ladruno` file and any `MODEL_STAGE[k]` within it.** `LadrunoAEMIO::AEMWriter` and `LadrunoRecorder` MUST NEVER open or append to the same `.ladruno` file.
- **Pure Mode-F runs:** `LadrunoAEMIO::AEMWriter` writes a pure-AEM minor-4 file (`EMPTY_PARTITION = 1`, empty `MODEL/NODES`, empty `MODEL/ELEMENTS`).
- **Mixed FE+AEM stages (Stage 1+ and Stage 2+):** **`LadrunoRecorder` is the sole writer.** It emits the unified `MODEL_STAGE[k]` carrying `MODEL/NODES`, `MODEL/ELEMENTS`, `MODEL/AEM_*`, `RESULTS/ON_NODES`, `RESULTS/ON_ELEMENTS` (including `ACTIVE`), `RESULTS/ON_AEM_*`, `RESULTS/ON_DOMAIN/energyBalance`, and (Stage 2) `RESULTS/ON_DOMAIN/CONVERSIONS`.

### 0.3 Common HDF5 conventions (matching `ladruno_schema_v1.md` and `232a_mpm_contracts.md` §0)

- **Exact little-endian dtypes:** `<i4`, `<i8`, `<u1`, `<u4`, `<f8`. Validators refuse mismatched dtypes; no silent casts.
- **Attribute encodings:** readers accept scalar or 1-element 1-D arrays (`h5::attribute::write`), and fixed-length `NULLTERM` or variable-length UTF-8 strings. Empty strings are **absent** in fork-written files (`SRC/recorder/Ladruno_Hdf5.h:258-279`).
- **Browser-safe integers:** all `int64` CSR offsets stay in `[0, 2^53 - 1]`. All node, block, element, interface, and rebar IDs live in signed `int32` (`[0, 2^31 - 1]`, except `-1` sentinel for rigid ground in `ON_AEM_CONTACTS/PAIR_IDS`).
- **Filters (`C1-FILTER`, `C2-AEM-FILTER`):** only `shuffle` (2), `deflate`/gzip (1), and `fletcher32` (3) — what both `h5wasm` and the fork's runtime-loaded HDF5 read.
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
| `SET_ID` | string | yes | canonical 36-char lowercase uuid4 (`C1-SETID`); copied verbatim to Contract 2 `MODEL/AEM_BLOCKS@SOURCE_SET_ID` | replaces `MODEL_ID` (aligns with ADR 0142 D1/D6 & MPM 232a) |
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

### 2.1 Versioning, minor-3 compatibility, and `C2-EMPTY` refinement

- `INFO/FORMAT_VERSION` stays `1` (`<i4`). `INFO/FORMAT_MINOR_VERSION` becomes `4` (`<i4`, `FORMAT_MINOR_VERSION_AEM_V4 = 4`).
- **Cumulative feature flag (`C2-AEM-MINOR`):**
  - Any `.ladruno` carrying AEM groups needs `FORMAT_MINOR_VERSION >= 3`.
  - Any `.ladruno` carrying any minor-4-only artifact (`ON_AEM_BLOCKS/ACTIVE`, `ON_AEM_INTERFACES/{CRACK_WIDTH,FORCE,STATE_CODE}`, `MODEL/AEM_REBARS`, `RESULTS/ON_AEM_REBARS`, `RESULTS/ON_AEM_CONTACTS`, `RESULTS/ON_ELEMENTS/ACTIVE`, or `RESULTS/ON_DOMAIN/CONVERSIONS`) MUST declare `FORMAT_MINOR_VERSION >= 4`.
  - Existing minor-3 files remain valid and readable without modification.
  - Existing FE-only `LadrunoRecorder` files (without `-active` and without AEM) remain byte-identical at `FORMAT_MINOR_VERSION = 1`.
- **`C2-EMPTY` refinement for pure-AEM minor-4 stages:** on a pure Mode-F stage (`EMPTY_PARTITION = 1`, `MODEL/NODES/ID` shape `(0, 1)` `<i4`, empty `MODEL/ELEMENTS`), `RESULTS/ON_NODES`, `RESULTS/ON_ELEMENTS`, and `RESULTS/ON_REGIONS` MUST be empty, while `RESULTS/ON_DOMAIN` carries `energyBalance` (and, when reserved/populated, `CONVERSIONS`).

### 2.2 Shared `int32` Domain node-tag identity & mixed-stage deduplication

- **Minor `3` vs minor `>= 4` ID dtypes (`C2-AEM-ID`):**
  - Minor `3`: `MODEL/AEM_BLOCKS/ID`, `MODEL/AEM_INTERFACES/ID`, `MODEL/AEM_INTERFACES/BLOCK_PAIRS` are `<i8` in `[0, 2^53 - 1]`.
  - Minor `>= 4`: all three MUST be **`<i4`** (`int32`):
    - `MODEL/AEM_BLOCKS/ID`: `<i4` `(nb,)`, strictly increasing, `0 <= id <= 2^31 - 1` — **the block's Domain `Node` tag**.
    - `MODEL/AEM_INTERFACES/ID`: `<i4` `(ni,)`, strictly increasing, `0 <= id <= 2^31 - 1` — **the interface's Domain `Element` tag** (or interface ID in Mode F).
    - `MODEL/AEM_INTERFACES/BLOCK_PAIRS`: `<i4` `(ni, 2)` — **0-based positional indices `[bi, bj]` into `MODEL/AEM_BLOCKS`** (`0 <= bi, bj < nb`, `bi != bj`), pinned explicitly in the contract (closing Round 8 A4). Block node tags are `MODEL/AEM_BLOCKS/ID[bi]` and `MODEL/AEM_BLOCKS/ID[bj]`.
  - `MODEL/AEM_BLOCKS/VERTEX_OFFSETS` stays `<i8` `(nb + 1,)`.
- **Mixed-stage node-tag invariant (`C2-AEM-NODETAG`):** whenever a minor-4 stage has non-empty `MODEL/NODES/ID` (`EMPTY_PARTITION` absent or `0`), every tag in `MODEL/AEM_BLOCKS/ID` MUST appear in `MODEL/NODES/ID`. Readers and viewers identify rigid-block centroid nodes by membership in `MODEL/AEM_BLOCKS/ID` so a Domain-native block is drawn once as a rigid block and never double-drawn as an orphan FE point.
- **Mode F conformance:** `LadrunoAEMPattern` and `LadrunoAEMPattern3D` keep dense `0..nb-1` internal vectors for speed while storing each block's declared `int32` node tag in `BlockProxy{2D,3D}::bid` (with a `tagToPos_` lookup map for `fixBlock` / `removeBlock` / `getBlockData` / `addInterface`), and emit `blocks_[i].bid` as `<i4` into `MODEL/AEM_BLOCKS/ID`. Sequential `0, 1, 2, ...` tags remain valid so all existing Mode F decks and tests stay intact.

### 2.3 `MODEL/AEM_BLOCKS` attributes (minor `>= 4`)

| Attribute | Type | Req. | Rule |
|---|---|---|---|
| `UNIT_LENGTH` | string | yes | non-empty (`C2-AEM-UNIT`); copied from Contract 1 or `"m"` default in programmatic Mode F |
| `UNIT_FORCE` | string | yes | non-empty (`C2-AEM-UNIT`); copied from Contract 1 or `"N"` default in programmatic Mode F |
| `UNIT_TIME` | string | yes | non-empty (`C2-AEM-UNIT`); copied from Contract 1 or `"s"` default in programmatic Mode F |
| `UNIT_SYSTEM` | string | no | non-empty when present, absent when unset (`C2-AEM-UNIT`) |
| `SOURCE_SET_ID` | string | no | canonical 36-char lowercase uuid4 when present (`C2-AEM-SRC`); copied verbatim from Contract 1 root `SET_ID` whenever loaded via `aem model -file`, absent otherwise |

### 2.4 `RESULTS/ON_AEM_BLOCKS` — minor-4 additions

All minor-3 datasets (`STEP <i4 (T,)`, `TIME <f8 (T,)`, `DISPLACEMENT <f8 (T, nb, ndof)`, `VELOCITY <f8 (T, nb, ndof)`, `ENERGY <f8 (T, 4)`, optional `ENERGY_BALANCE <f8 (T, 4)`, `ACTIVE_CONTACTS <i4 (T,)`) remain present on Mode-F stages (with `ENERGY_BALANCE[:, 1]` updated to carry complete `removedEnergy_`, §2.9). Minor 4 adds:

| Dataset | Dtype | Shape | Chunk | Req. | Rule & semantics |
|---|---|---|---|---|---|
| `ACTIVE` | `<u1` | `(T, nb)` | `(1, nb)` | yes (minor `>= 4`) | Values strictly in `{0, 1}` (`C2-AEM-ACTIVE`). `1` = active, `0` = removed (`aem removeBlock`) or unborn pre-allocated block (Stage 2). Inactive blocks are hidden by viewers and excluded from contour bounds and `is_debris`. |

### 2.5 `RESULTS/ON_ELEMENTS/ACTIVE` — FE element activity mask (required for FE/mixed stages, minor `>= 4`)

Implements the owner's **"topology superset + masks"** rule on the FE side. Deactivating an FE element (`Element::deactivate()`, `Domain::deactivateElements()`) does not change `MODEL/ELEMENTS` or the recorder's topology fingerprint (`LadrunoRecorder.cpp:748-755`), so it stays inside the open `MODEL_STAGE[k]` and flips `ON_ELEMENTS/ACTIVE/DATA` from `1` to `0`.

```
MODEL_STAGE[<k>]/RESULTS/ON_ELEMENTS/ACTIVE/
  @PARTITION_REDUCTION = "NONE"
  ID    <i4  (nElem,)         strictly increasing FE element tags = exact set of MODEL/ELEMENTS tags
  STEP  <i4  (T,)             strictly increasing analysis step IDs
  TIME  <f8  (T,)             finite simulation times
  DATA  <u1  (T, nElem)       values strictly in {0, 1} (1 = active, 0 = deactivated / converted)
```

- **Presence rules (`C2-ELEM-ACTIVE`):**
  - **Pure-AEM stages (`EMPTY_PARTITION = 1`, empty `MODEL/ELEMENTS`):** `RESULTS/ON_ELEMENTS/ACTIVE` MUST be **absent**.
  - **FE-only and mixed FE+AEM stages:** required whenever any FE element deactivates or converts during the stage; optional on FE-only stages with no deactivation (absence means all elements in `MODEL/ELEMENTS` are active at every step).
  - **`LadrunoRecorder` writer behavior:** `recorder ladruno ... -active` (and automatically any mixed FE+AEM stage in Stage 1+) sets `INFO/FORMAT_MINOR_VERSION = 4` and emits `RESULTS/ON_ELEMENTS/ACTIVE` by polling `ele->isActive() ? 1 : 0` at every recorded step. FE-only runs without `-active` keep `FORMAT_MINOR_VERSION = 1` and stay byte-identical.
- **Compatibility with existing `.ladruno` tooling:**
  - `ladruno_format.py::_streaming_results` (`:513-527`) discovers any group under `ON_ELEMENTS` carrying `{DATA, STEP, TIME}`, so `ON_ELEMENTS/ACTIVE` participates in the §7b.2 SWMR `committed_steps(stage)` crash rule automatically.
  - `ON_ELEMENTS/ACTIVE` has **no `COLUMN_MAP`** (paralleling `ON_ELEMENTS/LOCAL_AXES`). `_validate_element_results` skips `rname == "ACTIVE"` (and any non-group child); `_validate_element_active` validates every `C2-ELEM-ACTIVE` invariant. `apeGmshViewer`'s Gauss/layer bucket indexers (`ladrunoElements.ts`, `ladrunoLayers.ts`) skip `ACTIVE` alongside `LOCAL_AXES`.

### 2.6 `RESULTS/ON_AEM_INTERFACES` — minor-4 diagnostics

All minor-3 datasets (`STEP`, `TIME`, `DAMAGE`, `SEPARATED`) remain required. On minor `>= 4` stages carrying `ON_AEM_INTERFACES`, the following three datasets are required (`C2-AEM-IFACE-DIAG`, `C2-AEM-STATE`):

| Dataset | Dtype | Shape | Attrs | Semantics & rule |
|---|---|---|---|---|
| `CRACK_WIDTH` | `<f8` | `(T, ni)` | — | Finite, `>= 0.0` (units `UNIT_LENGTH`). Equal to `0.0` if either incident block `(bi, bj)` has `ACTIVE == 0`; otherwise `max_{s in matrix springs} max(0.0, dun_s)`, computed by a shared helper in `LadrunoAEMKernel{2D,3D}.h` so Mode A (`crackWidth`) and Mode F match identically. |
| `FORCE` | `<f8` | `(T, ni, 3)` (2D) / `(T, ni, 6)` (3D) | `COMPONENTS`: `"N,V,M"` (2D) / `"N,V1,V2,T,M1,M2"` (3D) | Finite. Resultant of all active matrix + rebar springs on the interface expressed in the current deformed mid-plane frame `(n_c, t_c)` (2D) / `(n_c, t1_c, t2_c)` (3D), acting **from block `bi` onto block `bj`** (`N > 0` tension, `N < 0` compression; moments about the deformed interface midpoint). Units: `UNIT_FORCE` and `UNIT_FORCE * UNIT_LENGTH`. Identically `0.0` when `SEPARATED == 1` or either incident block is inactive. |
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
| `STRAIN` | `<f8` | `(T, nr)` | Finite current axial engineering strain (dimensionless; `0.0` if ruptured or incident block inactive) |
| `STRESS` | `<f8` | `(T, nr)` | Finite current axial stress, tension positive (`UNIT_FORCE / UNIT_LENGTH^2`; `0.0` if ruptured or incident block inactive) |
| `STATE_CODE` | `<u1` | `(T, nr)` | Values strictly in `{0, 1, 2}`: `0` = elastic, `1` = yielded (`!cut && (|eps_p| > 0 || |sig_c| >= fy*(1 - 1e-9))`), `2` = ruptured (`cut == true`) |

### 2.8 `RESULTS/ON_AEM_CONTACTS` (ragged CSR, optional in minor `>= 4`)

Present on Mode-F minor-4 stages and Domain-native Stage-1+ contact stages; optional (may be absent) on Mode-A stages with no contact solver. When present on a stage with 0 active contacts across all `T` steps, `OFFSETS` is `(T + 1,)` all zeros and `POINTS`/`FORCE`/`PAIR_IDS` have axis-0 length `0`.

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

### 2.9 Complete `removedEnergy_` and canonical `RESULTS/ON_DOMAIN/energyBalance`

#### A. Complete `removedEnergy_` accounting (closes R4-9 remainder without double-counting)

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
3. **Exact invariance across removal:** at the removal instant $t_r^- \to t_r^+$, $\Delta(\text{KE} + \text{removed\_energy}) = (-K_b) + K_b = 0$ and $\Delta(\text{IE} + \text{removed\_energy}) = (-U_i) + U_i = 0$. Therefore `RES` exhibits **zero spurious jump** on `removeBlock` or `removeInterface`, while `removed_energy` reports the full $K_b + U_i$ removed from the active system and `IE` reflects the surviving structure's internal work.

#### B. Canonical `RESULTS/ON_DOMAIN/energyBalance` (required on minor `>= 4` AEM stages, `C2-AEM-ENERGY`)

Written using `LadrunoRecorder`'s exact `StreamingSink` layout (`SRC/recorder/Ladruno_DomainResults.cpp:96-107`, `ladruno_schema_v1.md` §7.3) so `apeGmsh`'s `Results.energy()` and `results.plot.energy` read AEM and mixed FE+AEM runs natively with zero special-casing:

```
MODEL_STAGE[<k>]/RESULTS/ON_DOMAIN/energyBalance/
  @DISPLAY_NAME        = "Energy Balance"
  @COMPONENTS          = "KE,IE,DW,ULW,RES,ERR,contact_work,removed_energy,initial_ke"
                         (+ optional ",conversion_loss" in Stage 2)
  @DIMENSION           = "F*L"
  @PARTITION_REDUCTION = "NONE"
  ID    <i4  (1, 1)           [[0]]  (synthetic domain id 0)
  STEP  <i4  (T,)             equal to ON_AEM_BLOCKS/STEP
  TIME  <f8  (T,)             equal to ON_AEM_BLOCKS/TIME
  DATA  <f8  (T, 1, nComp)    finite, nComp == len(COMPONENTS.split(","))
```

- **Column definitions and closure identity (resolves Round 7 N1):**
  - `KE`: kinetic energy of active bodies ($\ge 0$).
  - `IE`: active internal + contact work (`internalEnergy_ + contactWork_`).
  - `DW`: cumulative damping work (`dampingWork_`).
  - `ULW`: cumulative external/gravity work plus initial kinetic energy (`gravityWork_ + initialKE_`).
  - `contact_work`: cumulative contact work (`contactWork_`; attribution split already inside `IE`, **not** subtracted a second time in `RES`).
  - `removed_energy`: cumulative removed kinetic + elastic strain energy (`removedEnergy_`).
  - `initial_ke`: initial kinetic energy $K_0$ (attribution split already inside `ULW`).
  - `conversion_loss` *(reserved, optional until Stage 2; `0.0` when absent)*: signed cumulative conversion energy discrepancy (`F*L`, positive when conversion removes energy from the active domain).
  - `RES`:
    $$\text{RES} = \text{ULW} - \bigl(\text{KE} + \text{IE} + \text{DW} + \text{removed\_energy} + \text{conversion\_loss}\bigr).$$
  - `ERR`:
    $$\text{ERR} = \begin{cases} 100.0 \cdot \text{RES} / E_{\text{ref}}, & E_{\text{ref}} > 0 \\ 0.0, & E_{\text{ref}} = 0 \end{cases}, \quad E_{\text{ref}}(t) = \max_{\tau \le t}\bigl(|\text{KE}| + |\text{IE}| + |\text{DW}| + |\text{ULW}| + |\text{removed\_energy}| + |\text{conversion\_loss}|\bigr).$$

### 2.10 Reserved Stage-2 Seams (optional, absent/empty until Stage 2)

1. **`RESULTS/ON_DOMAIN/CONVERSIONS` (CSR conversion event log, `C2-CONV`):**
   - Absent (or `E == 0`) in Mode F and Stage 1; populated in Stage 2 (`FE→AEM`, Owner Decision #5).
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
| `ENERGY_DELTA` | `<f8` | `(E,)` | Finite signed `F*L` energy discrepancy $\Delta E_{\text{conv}, e}$ booked at event $e$; cumulative sum matches `ON_DOMAIN/energyBalance` column `conversion_loss` |

2. **`conversion_loss` column** in `RESULTS/ON_DOMAIN/energyBalance` (§2.9B).
3. **Single-writer mixed-stage ownership rule** (§0.2): `LadrunoRecorder` owns mixed FE+AEM stages.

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
| `C2-AEM-NODETAG` | Contract 2 mixed stage | When `MODEL/NODES/ID` is non-empty, every ID in `MODEL/AEM_BLOCKS/ID` appears in `MODEL/NODES/ID` |
| `C2-AEM-UNIT` | Contract 2 `MODEL/AEM_BLOCKS` | Minor `>= 4`: `UNIT_LENGTH`, `UNIT_FORCE`, `UNIT_TIME` non-empty; optional `UNIT_SYSTEM` non-empty when present |
| `C2-AEM-SRC` | Contract 2 `MODEL/AEM_BLOCKS` | Optional `SOURCE_SET_ID` is canonical lowercase uuid4 |
| `C2-AEM-ACTIVE` | Contract 2 `ON_AEM_BLOCKS` | Minor `>= 4`: `ACTIVE` `<u1 (T, nb)` values in `{0, 1}` |
| `C2-AEM-IFACE-DIAG` | Contract 2 `ON_AEM_INTERFACES` | Minor `>= 4`: `CRACK_WIDTH` `<f8 (T, ni) >= 0`, `FORCE` `<f8 (T, ni, 3|6)` with exact `COMPONENTS`, `STATE_CODE` `<u1 (T, ni)` in `0..4` |
| `C2-AEM-STATE` | Contract 2 `ON_AEM_INTERFACES` | Minor `>= 4`: `(STATE_CODE == 4) == (SEPARATED == 1)` at every `(t, i)` |
| `C2-AEM-REBAR` | Contract 2 `*AEM_REBARS` | Shapes, dtypes, `IFACE_INDEX in [0, ni)`, unit `AXIS0`, `AREA > 0`, `STATE_CODE in {0,1,2}`, matching `STEP`/`TIME` |
| `C2-AEM-CONTACTS` | Contract 2 `ON_AEM_CONTACTS` | CSR `OFFSETS` `<i8 (T+1,)` with `diff == ACTIVE_CONTACTS`, finite `POINTS`/`FORCE` (`COMPONENTS`), `PAIR_IDS <i4 (C, 2)` in `AEM_BLOCKS/ID` (or `-1` ground for col 1) |
| `C2-AEM-ENERGY` | Contract 2 `ON_DOMAIN/energyBalance` | Minor `>= 4` AEM stage: canonical `StreamingSink` layout, `ID=[[0]]`, `COMPONENTS` starting with `KE,IE,DW,ULW,RES,ERR` + AEM terms, finite `DATA` |
| `C2-ELEM-ACTIVE` | Contract 2 `ON_ELEMENTS/ACTIVE` | Minor `>= 4`, forbidden when `EMPTY_PARTITION = 1`, `ID` `<i4` bijection with `MODEL/ELEMENTS`, `DATA` `<u1 (T, nElem)` in `{0, 1}`, valid `STEP`/`TIME` |
| `C2-CONV` | Contract 2 `ON_DOMAIN/CONVERSIONS` | Minor `>= 4`, valid CSR offsets, `DIRECTION in {0}`, all referenced FE/block/interface tags exist in `MODEL/*`, finite `ENERGY_DELTA` |
| `C2-AEM-FILTER` | All Contract 2 AEM/minor-4 datasets | Only `shuffle`, `deflate`, `fletcher32` |

---

## 4. Fork PR Implementation Scope (After Design Review)

- **Branch & base:** `applied_element_method` worktree → PR targeting `ladruno`.
- **Files in scope:**
  1. `Ladruno_implementation/aem_contracts_v1_minor4.md` (this spec);
  2. `Ladruno_scripts/ladruno_recorder_tests/ladruno_format.py` (`FORMAT_MINOR_VERSION_AEM_V4 = 4`, `_validate_aem` minor-4 rules, `_validate_element_active`, `_validate_conversions`, `_streaming_results` compatibility);
  3. `tests/aem_contracts.py` + `tests/test_aem_contracts.py` (Contract 1 `<i4` / `SET_ID` reconciliation + minor-4 writer helper + malformed-fixture test for every rule code in §3);
  4. `SRC/element/ladrunoAEM/LadrunoAEMKernel{2D,3D}.h` (shared `computeInterfaceCrackWidth`, `computeInterfaceResultantForce`, `computeInterfaceStateCode`, `interfaceElasticEnergy`, and rebar state query helpers — Mode A and Mode F share one implementation);
  5. `SRC/domain/aem/LadrunoAEMContact{2D,3D}Kernel.h` (optional contact-record capture buffer `(point, force, pairPos)` during `computeForces`, zero overhead when null);
  6. `SRC/domain/pattern/ladrunoAEM/LadrunoAEMPattern{,3D}.{h,cpp}` & `LadrunoAEMIO.{h,cpp}` (Mode-F contract conformance only: preserve declared `int32` node-tag `bid`, complete `removedEnergy_` via `interfaceElasticEnergy`, emit minor-4 datasets & `ON_DOMAIN/energyBalance` & `SOURCE_SET_ID`/units);
  7. `SRC/recorder/LadrunoRecorder.{h,cpp}` + `SRC/recorder/Ladruno_ElementResults.{h,cpp}` (add `-active` opt-in writing `RESULTS/ON_ELEMENTS/ACTIVE` from `Element::isActive()` and stamping `FORMAT_MINOR_VERSION = 4` when active, leaving non-`-active` FE runs byte-identical at minor 1) + end-to-end pytest verifying `deactivateElements` → `ON_ELEMENTS/ACTIVE` → `ladruno_format.validate()` clean.
- **Explicitly out of scope (untouched):**
  - `C:/Users/nmb/Documents/Github/OpenSees` (owner's working tree);
  - `LadrunoSnapshot.h` / `LadrunoStateSlots.h` (parallel Claude snapshot-port session);
  - Mode F `sendSelf`/`recvSelf` (deferred per Owner Decision #3);
  - Stage 1 contact Element, Stage 1 RBE2 hybrid deck, Stage 2 `CONVERSIONS` population (future slices).
