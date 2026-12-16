---
title: "WP-232a — MPM contracts: the particle set (Contract 1) and the .ladruno particle group (Contract 2)"
project: Ladruno
status: "draft — schema for review; no C++"
owner: nmora
wp: "WP-232a (program WP-232, issue #1075, PR #1077)"
related:
  - "[[232_ladruno_mpm_general_driver_adr]] (§7.2, §7.3, §4 'LadrunoRecorder and the .ladruno format', W13)"
  - "[[ladruno_schema_v1]] (the .ladruno layout this extends)"
  - "[[03_ladruno_recorder]] · [[164_ladruno_recorder_write_path]] · [[165_ladruno_recorder_stage_semantics]]"
  - "[[232a_apegmsh_adr_draft]] (the apeGmsh side; placement of Contract 1)"
  - "tests/mpm_interface.md on wp/232b-mpm-oracle (the engine's state layout and Voigt order)"
tags: [mpm, contract, hdf5, ladruno-format, schema, wp-232a]
updated: 2026-11-13
---

# WP-232a — MPM contracts

Two HDF5 contracts between apeGmsh and the fork, written so that the fork's C++ writer and reader
(232c) and apeGmsh's Python and TypeScript readers (232d) can each be built from this page alone.

| | Contract 1 — particle set | Contract 2 — particle results |
|---|---|---|
| Direction | apeGmsh → fork | fork → apeGmsh |
| File | a standalone HDF5 file, `<deck stem>.particles.h5`, written beside the deck that names it (apeGmsh ADR 0134 draft, D1) | a group inside a `.ladruno` file: `FORMAT_VERSION = 1`, `FORMAT_MINOR_VERSION = 2` |
| Read by | `mpm particles -file {path}` (232c) | `_ladruno.py`, `apeGmshViewer/src/reader/ladruno*.ts` (232d) |
| Owner of the layout | the fork (this page and its validator) | the fork (as all of `.ladruno`, schema §7b.1, apeGmsh ADR 0122 D4) |
| Executable spec | `tests/mpm_contracts.py::validate_particle_set` | `Ladruno_scripts/ladruno_recorder_tests/ladruno_format.py::validate` (its `_validate_particles`); `tests/mpm_contracts.py::validate_particle_results` calls it |
| Fixtures | `tests/data/mpm/particle_set_v1.h5` | `tests/data/mpm/particles_v1m2.ladruno` (all particles), `tests/data/mpm/particles_mixed_v1m2.ladruno` (an FE stage, then a particle stage) |

`tests/mpm_contract_fixtures.py` writes the fixtures and `tests/test_mpm_contracts.py` checks them.
That test also refuses at least one malformed variant for **every rule code on this page**: it
reads the codes from this file and fails on a code with no case. Where this page and the validator
disagree, the validator is a bug; fix both in one PR.

**Ownership.** The fork owns both layouts. The fork's reader admits or refuses a particle set, and a
producer other than apeGmsh (a user's own script) must be able to write one. apeGmsh is the
canonical producer of Contract 1 and the canonical consumer of Contract 2. It changes either one only
through a fork PR, as for the rest of `.ladruno` (ADR 0122 D4). The owner has not confirmed this yet
(Q1).

---

## 0. Conventions common to both contracts

- **Exact dtypes.** Every dataset has exactly the dtype listed, little-endian (`<i4`, `<i8`, `<u4`,
  `<f8`, `<f4`). A reader refuses any other dtype; it never casts silently.
- **Integer attributes are int32** unless a table says int64 (only Contract 1's `NUM_PARTICLES`).
- **Attribute encodings.** A reader accepts a scalar attribute stored either with a scalar dataspace
  or with a 1-D dataspace of length 1. It accepts a string attribute either fixed-length or
  variable-length, ASCII or UTF-8. Python writers (h5py) produce scalar dataspaces and
  variable-length strings. The fork's C++ wrapper (`SRC/recorder/Ladruno_Hdf5.h`,
  `h5::attribute::writei/writed/writes`) produces 1-element arrays and fixed-length `NULLTERM`
  strings of exactly the string's length (`:82`). The Contract-1 fixture uses the first encoding and
  the Contract-2 fixture the second, so each reader is built against what its producer really
  writes.
- **Empty strings are absent.** The fork's string writer returns without writing when the string is
  empty, and the vector writers skip an empty vector (`Ladruno_Hdf5.h:258-279`). So in a fork-written
  file, an attribute whose value is `""` is **absent**. Every string attribute below whose value can
  be empty says "absent ≡ `""`". See the quirk
  `WP-232a-the-ladruno-hdf5-attribute-writer-skips-empty-strings`, which also lists the dataset
  writers 232c must add.
- **Integers that a browser reads.** `int64` values stay within ±(2⁵³ − 1). h5wasm's
  `BigInt64Array` then converts to `Number` exactly, and the viewer already refuses an unsafe
  integer (`ladruno.ts`, "is not a safe integer").
- **Storage.** Writers chunk every per-particle dataset along axis 0, aiming for about 1 MiB per
  chunk (the WP-164 rule). They compress it with shuffle + deflate, level 1 by default. Readers must
  not depend on the chunk shape and must also accept contiguous datasets. Only the `shuffle`,
  `deflate` (gzip) and `fletcher32` filters are allowed, because h5wasm and the fork's runtime-loaded
  HDF5 both read them. Nothing else is guaranteed: no szip, lzf, blosc, zfp or scale-offset
  (C1-FILTER, C2-FILTER).
- **Units.** Neither file converts units. Both carry the producer's declared consistent system
  (`UNIT_LENGTH`, `UNIT_FORCE`, `UNIT_TIME`). Mass is in `F·T²/L`, density in `F·T²/L⁴`, stress in
  `F/L²`. The fork copies the units from Contract 1 into Contract 2.
- **Plane strain.** For `ndm = 2`, every volume and mass is per the declared thickness `t`
  (`PLANE_STRAIN_THICKNESS`): `VOLUME` is area × t, in `L³`, so `mass = density × VOLUME` holds in
  both dimensions.
- **The grid box** is `[ORIGIN, ORIGIN + NUM_CELLS·CELL_SIZE]` per axis, closed, with a tolerance of
  10⁻⁹ times the largest extent. Contract 1 requires each particle and its GIMP domain `x ± l` to lie
  in it (C1-POS). Contract 2 requires every output position to lie in it (C2-POS).

### 0.1 Stress and strain: the index map

Cauchy stress is **tension positive** and in the global axes. The Voigt order is the hypo kernel's,
and 232b's engine carries the same order (`tests/mpm_interface.md` §1, `nv = 6` in 3D and `nv = 3` in
plane strain). Stress carries the tensor shear; strain carries the **engineering** shear (γ = 2ε),
as the engine's `eps_hat` does.

| Index | 3D stress | 3D strain | Plane-strain stress | Plane-strain strain |
|---|---|---|---|---|
| 0 | σ₁₁ = σxx | ε₁₁ | σ₁₁ = σxx | ε₁₁ |
| 1 | σ₂₂ = σyy | ε₂₂ | σ₂₂ = σyy | ε₂₂ |
| 2 | σ₃₃ = σzz | ε₃₃ | σ₁₂ = σxy | γ₁₂ = 2ε₁₂ |
| 3 | σ₁₂ = σxy | γ₁₂ = 2ε₁₂ | — | — |
| 4 | σ₂₃ = σyz | γ₂₃ | — | — |
| 5 | σ₁₃ = σzx | γ₁₃ | — | — |

The labels write `13` for the zx component, as the fork's element stress labels do. It is the same
component as 232b's `zx` (σ₁₃ = σ₃₁).

In plane strain, **σ₃₃ is a separate, optional dataset** (`STRESS33`), not a fourth Voigt
component. The engine does not carry it (232b §1). It is the material's business:

- **Contract 1** may carry it, so that a K0 initial state is complete. The v1 engine refuses a
  nonzero σ₃₃ on a particle whose material is not elastic, until 232c's initial-stress mechanism
  supports it (232b Q2).
- **Contract 2** writes it only for a material that exposes it. No v1 material does, so v1 files do
  not have it.
- In 3D, σ₃₃ is in `STRESS` and `STRESS33` must not appear (C1-STRESS33; in Contract 2 it is a C2-CAT
  error).

---

## 1. Contract 1 — the particle set (apeGmsh → fork)

One HDF5 file, with `FORMAT = "ladruno-mpm-particles"` and `FORMAT_VERSION = 1`. All paths below
are from the file root `/`. `mpm particles` refuses a file that breaks any rule, and its message
names the rule's code; 232c's refusal text should carry the code. A missing required attribute,
group or dataset anywhere in Contract 1 is C1-REQ.

**Placement and path resolution.**

- **Who writes it.** apeGmsh's deck emitter writes the file **next to the deck it emits**, as
  `<deck stem>.particles.h5`, in the same call that writes the deck, whenever the model declares MPM
  bodies. Emitting `runs/case1.tcl` writes `runs/case1.particles.h5`.
- **How the deck names it.** Each deck emitter generates the `mpm particles -file …` line for its
  own target. The line anchors the path to the deck's own folder:
  - Tcl: `mpm particles -file [file join [file dirname [info script]] {case1.particles.h5}]`
  - Python: `os.path.join(os.path.dirname(os.path.abspath(__file__)), "case1.particles.h5")`
- **How the fork opens it.** Exactly as given. A relative path resolves from the process's working
  directory, as for any other file argument; the deck's anchoring is what makes it work from
  anywhere. The engine records the absolute path it opened (232c).
- **The `-file` line is not a `command()` row.** It stays out of apeGmsh's `/opensees/commands` and
  `model_hash`. A replay reproduces the particle content under a **new `SET_ID`**, not a
  byte-identical file.
- **Its stem is the deck's, and should be the model's.** apeGmsh's viewer pairs by stem only (the
  owner's ruling on apeGmsh#2976, 2026-11-14). The set pairs with its model `<stem>.h5` only when the
  deck stem equals the model stem. A set at another stem opens without a model.
- **Overwrites.** The emitter replaces an existing `<deck stem>.particles.h5` only when that file is
  a Contract-1 file written by an apeGmsh emit: `FORMAT = "ladruno-mpm-particles"` and
  `GENERATOR = "apeGmsh"`. Any other file refuses the emit, and a refused set means no deck is
  written either.
- **Serial only.** The fork refuses `mpm` in OpenSeesSP and OpenSeesMP, so apeGmsh refuses MPM on a
  partitioned or per-rank emit. There is one writer.
- **No live path.** MPM is deck-only.

All of this is apeGmsh ADR 0134 (draft) D1.

### 1.1 Root attributes

| Name | Type | Req. | Default | Rule |
|---|---|---|---|---|
| `FORMAT` | string | yes | — | `== "ladruno-mpm-particles"` (C1-FMT) |
| `FORMAT_VERSION` | int32 | yes | — | `== 1`; every other value is refused (C1-VER) |
| `GENERATOR` | string | yes | — | non-empty, e.g. `"apeGmsh"` (C1-GEN) |
| `SET_ID` | string | yes | — | a uuid4 in canonical 36-character lowercase form, minted when the file is written; the fork copies it into Contract 2 (C1-SETID) |
| `CREATED_UTC` | string | no | absent | ISO 8601, `YYYY-MM-DDThh:mm:ssZ`; informative only |
| `NDM` | int32 | yes | — | `2` or `3` (C1-NDM) |
| `NUM_PARTICLES` | **int64** | yes | — | `N ≥ 1`, equal to the length of every `PARTICLES/*` dataset (C1-N) |
| `PLANE_STRAIN_THICKNESS` | float64 | iff `NDM = 2` | — | finite and `> 0`, in `L`; must be absent when `NDM = 3` (C1-THK) |
| `UNIT_LENGTH`, `UNIT_FORCE`, `UNIT_TIME` | string | yes | — | non-empty unit symbols of one consistent system, e.g. `m`, `kN`, `s` (C1-UNIT) |
| `UNIT_SYSTEM` | string | no | absent | apeGmsh's unit-system id when it has one (`kN_m_s`, `tf_m_s`, `kgf_m_s`, `N_mm_s`, `N_m_s`, `kip_in_s`, `dyne_cm_s`; `apeGmshViewer/src/state/units.ts`); informative |
| `MASS_SOURCE` | string | yes | — | `"mass"` or `"density"`: which one of `PARTICLES/MASS` and `PARTICLES/DENSITY` is present (C1-MASS) |
| `STRESS_SIGN` | string | yes | — | `== "tension-positive"` (C1-SIGN) |
| `VOIGT_ORDER` | string | yes | — | `== "11,22,33,12,23,13"` when `NDM = 3`, `== "11,22,12"` when `NDM = 2` (§0.1) (C1-VOIGT) |

The integer attributes must have the widths listed (C1-DTYPE). `STRESS_SIGN` and `VOIGT_ORDER`
each admit one value. They are in the file so that a producer states the convention it used, and a
reader refuses a file written to another convention instead of reading it wrongly.

### 1.2 `GRID` — the background grid (attributes on the group `/GRID`)

| Name | Type | Shape | Req. | Rule |
|---|---|---|---|---|
| `ORIGIN` | float64 | `[NDM]` | yes | finite; the grid's minimum corner, in `L` (C1-GRID) |
| `CELL_SIZE` | float64 | `[NDM]` | yes | finite and `> 0` on each axis, in `L` (C1-GRID) |
| `NUM_CELLS` | int32 | `[NDM]` | yes | `≥ 1` on each axis (C1-GRID) |
| `BASIS` | string | scalar | yes | `"gimp"` or `"linear"` (C1-BASIS) |

Nodes sit at `ORIGIN + i·CELL_SIZE`, for `i = 0 … NUM_CELLS` on each axis. The file allows a
different cell size per axis. 232b's v1 engine has one cell size `h` for all axes (its §2), so 232c
refuses a set whose `CELL_SIZE` components differ, and a grid that differs from the deck's
`mpm grid`. Both are engine refusals, not file rules.

### 1.3 `BODIES` — names for the body ids (datasets in `/BODIES`)

| Name | Type | Shape | Req. | Rule |
|---|---|---|---|---|
| `ID` | int32 | `[B]` | yes | unique and `≥ 0` (C1-BODY) |
| `NAME` | string | `[B]` | yes | unique and non-empty: the body's label in apeGmsh (C1-BODY) |

`B ≥ 1`. Every `PARTICLES/BODY_ID` value is one of `BODIES/ID` (C1-BODYREF). The names reach
Contract 2 unchanged, so the viewer can name bodies without apeGmsh (apeGmsh ADR 0112 D2c).

### 1.4 `PARTICLES` — one row per particle (datasets in `/PARTICLES`)

| Name | Type | Shape | Units | Req. | Default | Rule |
|---|---|---|---|---|---|---|
| `ID` | int64 | `[N]` | — | yes | — | strictly increasing (so unique), `0 ≤ id ≤ 2⁵³ − 1` (C1-ID) |
| `POSITION` | float64 | `[N, NDM]` | `L` | yes | — | inside the grid box together with its GIMP domain (§0) (C1-POS) |
| `VOLUME` | float64 | `[N]` | `L³` | yes | — | `> 0`; zero or negative is refused (C1-VOL) |
| `MASS` | float64 | `[N]` | `F·T²/L` | iff `MASS_SOURCE = "mass"` | — | `> 0` (C1-MASS) |
| `DENSITY` | float64 | `[N]` | `F·T²/L⁴` | iff `MASS_SOURCE = "density"` | — | `> 0`; the fork computes `mass = DENSITY × VOLUME` once, at load (C1-MASS) |
| `GIMP_HALF_LENGTH` | float64 | `[N, NDM]` | `L` | yes | — | `0 < l ≤ CELL_SIZE/2` on each axis; the engine ignores it when `BASIS = "linear"` (C1-GIMP) |
| `VELOCITY` | float64 | `[N, NDM]` | `L/T` | no | `0` | — |
| `STRESS` | float64 | `[N, 6]` (3D), `[N, 3]` (2D) | `F/L²` | no | `0` | the §0.1 index map (C1-SHAPE) |
| `STRESS33` | float64 | `[N]` | `F/L²` | no; 2D only | `0` | σ₃₃ in plane strain (§0.1); absent in 3D (C1-STRESS33) |
| `BODY_ID` | int32 | `[N]` | — | yes | — | in `BODIES/ID` (C1-BODYREF) |
| `MATERIAL_TAG` | int32 | `[N]` | — | yes | — | `> 0`; a tag **resolved at emit** from the body's material label (charter P4). The fork refuses a tag that names no `nDMaterial` defined before `mpm particles`, or one outside the admitted-material table (232c) (C1-MAT) |
| `FLAGS` | uint32 | `[N]` | — | no | `0` | v1 defines no bit, so every value must be 0. The fork refuses a set bit rather than ignore it (C1-FLAGS) |

- Every dataset has length `N = NUM_PARTICLES` on axis 0 (C1-N), and exactly the dtype and second
  dimension listed (C1-DTYPE, C1-SHAPE). Every float value is finite (C1-FINITE).
- **No other dataset** may sit in `PARTICLES` (C1-UNKNOWN). An unknown per-particle field could
  carry meaning, so a reader refuses it instead of dropping it. A new field needs a
  `FORMAT_VERSION` bump.
- **For lattice seeding**, the GIMP domain fills the particle's volume: `VOLUME = ∏(2·l)` in 3D and
  `t·∏(2·l)` in 2D. This is not a rule, because Gauss-point seeding (later) breaks it. The
  validator reports a mismatch as a warning only.

### 1.5 `PROVENANCE` (group, attributes only)

Producer-written attributes with lowercase names. Readers ignore the ones they do not know.

| Name | Type | Req. | Meaning |
|---|---|---|---|
| `apegmsh_version` | string | when `GENERATOR = "apeGmsh"` | the apeGmsh version that wrote the file |
| `apegmsh_commit` | string | when `GENERATOR = "apeGmsh"` | 40 lowercase hex characters, or `"unknown"` |
| `session_id` | string | when `GENERATOR = "apeGmsh"` | the emitting session's uuid4 |
| `fem_hash`, `model_hash` | string | no | the session's lineage hashes, when it has them |

C1-PROV checks the three required attributes. apeGmsh's emitter takes these values from the
session's in-memory lineage at emit, because `model.h5` may not be on disk yet. They record where
the set came from; they do not pair it with a model, which is done by stem (§1).

### 1.6 `SEEDING` (optional group, attributes only)

| Name | Type | Shape | Meaning |
|---|---|---|---|
| `METHOD` | string | scalar | `"lattice"`, `"gauss"` or `"custom"` |
| `PARTICLES_PER_CELL` | int32 | `[NDM]` | `n` per axis, for `"lattice"` |

This group is informative. The uniformity report is the producer's (232d).

### 1.7 Versioning

`FORMAT_VERSION = 1`, an integer the fork owns. It is not one of apeGmsh's semver zone keys (ADRs
0023 and 0113 do not govern it), and the apeGmsh ADR draft names that exception. A reader refuses
every other version. Any new field, any changed meaning, and any new allowed value of an existing
attribute bumps the version. Contract 1 has no minor version, because the fork's reader refuses
unknown fields, so no addition is silently safe.

---

## 2. Contract 2 — the particle group in `.ladruno` (fork → apeGmsh)

The particle group is an **additive** change to schema v1. `INFO/FORMAT_VERSION` stays **1** and
`INFO/FORMAT_MINOR_VERSION` goes from 1 to **2**. Everything in `ladruno_schema_v1.md` holds
unchanged. Minor 2 adds `MODEL/PARTICLES` and `RESULTS/ON_PARTICLES` to a `MODEL_STAGE`.

### 2.1 The version rule: the minor is a feature flag

- **No major bump.** Schema §9 keeps `FORMAT_VERSION` for additive changes, and §3.4 is the
  precedent: CSR connectivity was added without a version bump, because old readers skip groups they
  do not know. apeGmsh treats a `FORMAT_VERSION` bump as a breaking change and opens only `(1,)`
  (`results/schema/_versions.py:73-90`, `_ladruno.py:633-637`,
  `apeGmshViewer/src/reader/ladruno.ts:56`). A major bump would therefore make every new `.ladruno`
  unreadable by today's apeGmsh.
- **The minor is used here as a feature flag.** Old readers skip the particle groups anyway, as
  §3.4's CSR groups are skipped, so safety does not need the minor. It is set so that a reader can
  tell from one attribute read whether to look for particles. Schema §9 reserves the minor for
  revisions a v1 reader still parses. `FORMAT_MINOR_VERSION = 2` means "minor 1 (schema §2a:
  per-stage `KIND`, stage barriers), plus this section". Minors are cumulative. The fork writes
  both attributes (`LadrunoRecorder.cpp:989-994`), and the viewer already reads the minor
  (`ladruno.ts:172`, `:342`).
- **A file that holds a particle group writes minor `≥ 2`** (C2-MINOR). Whether the recorder also
  writes 2 on FE-only files is 232c's choice. The recommendation is no: FE-only output then stays
  byte-identical, and the two fork checks that assert minor `== 1`
  (`Ladruno_scripts/ladruno_recorder_tests/stage_kind_check.py:99`,
  `tests/test_ladruno_recorder_stage_semantics.py:183`) keep holding. If 232c writes 2 everywhere, it
  relaxes both to `>= 1` in the same PR.
- **What an older reader does**, by scope. A particle-only stage is written as the recorder's empty
  stage (§2.3).
  - **A file with at least one FE stage** opens in today's apeGmsh Python reader and ignores the
    particle groups. So does any file opened with `model_h5=`. The fixture
    `particles_mixed_v1m2.ladruno` is that case.
  - **An all-particle file** is **refused** by today's Python reader. `LadrunoReader.fem()` skips
    every `EMPTY_PARTITION` stage, and `Results.from_ladruno` then raises "carries no MODEL group …
    Pass model_h5=". The fixture `particles_v1m2.ladruno` is that case.
  - **Today's TypeScript reader** does not read `EMPTY_PARTITION`. It throws a whole-file layout
    error on any stage `KIND` outside its `KIND_MAP`, so a particle stage's `KIND` is pinned (§2.3).
    With the pin, it opens both kinds of file and shows no particles.

  This is acceptable until apeGmsh's reader slice (M2) reads particles. A reader that wants particles
  checks `FORMAT_MINOR_VERSION >= 2` and then looks for the groups.
- **apeGmsh** keeps `LADRUNO_SUPPORTED_FORMAT_VERSIONS = (1,)` (232d). Its own `.ladruno` writers
  (`_ladruno_writer.py`, the MPCO converter) keep minor 1, since they never write particles.
- **The fork's executable spec**, `Ladruno_scripts/ladruno_recorder_tests/ladruno_format.py`:
  - stays `FORMAT_VERSION = 1` and gains `FORMAT_MINOR_VERSION_PARTICLES = 2`;
  - its `validate()` runs this section's checks on every stage that has a particle group
    (`_validate_particles`);
  - its reader gains `particle_stages()` and `particle_output()`.

  `make_synthetic.write_particle_group` is the reference writer, with the C++ encodings.
  `make_synthetic.build(path, particles=True)` covers the case where FE results and particles share
  one file (the base synthetic file writes minor 1). `test_ladruno_harness.py` checks both.

### 2.2 `INFO` in a file with particles

As schema §2, with these values:

- `FORMAT_VERSION = 1` and `FORMAT_MINOR_VERSION = 2`; `5` since WP-309, when the particle stage
  carries global series (§2.5a).
- `SPATIAL_DIM = 2 | 3` (C2-NDM), equal to the particle set's `NDM`, and to the nodes' dimension when
  the file also holds FE output.
- `PARTITIONED = 0`. The v1 driver is serial, so a file with particles that is one part of a
  partitioned set is refused (C2-PART).

`STORED_PRECISION` keeps its schema-§2 meaning for `ON_NODES` / `ON_ELEMENTS`. A particle field's
precision is the dtype of its own dataset (§2.6).

**HDF5 format.** The fork's particle writer creates the file in the **latest HDF5 file format**
(libver bounds `LATEST`, superblock 3, extensible-array chunk indexes), because it writes in SWMR
mode (§2.5). Readers therefore need **HDF5 ≥ 1.10** (h5py built against 1.10 or later).

### 2.3 The `MODEL_STAGE` that holds particles

- `MODEL_STAGE[<id>]` follows schema §2a for its id and its `STEP` / `TIME` / `KIND` attributes.
- **`KIND` is pinned.** It is `"transient"` for explicit runs (mode F) and implicit-dynamic runs
  (mode A), and `"static"` for quasi-static runs (mode A). It is never empty and never any other
  value: absent, `""`, `"eigen"` or anything else is C2-KIND. Today's apeGmsh TypeScript reader
  throws a whole-file layout error on any other `KIND` (§2.1). **`KIND` and `MODE` agree**
  (C2-MODEKIND):

  | `MODE` | `KIND` |
  |---|---|
  | `explicit` (mode F) | `transient` |
  | `implicit` (mode A) | `transient` |
  | `quasi-static` (mode A) | `static` |

  Mode F has no running `Analysis` object. A writer that shares `LadrunoRecorder`'s stage logic must
  therefore set `KIND` itself (232c), and must not leave the recorder's provisional `"static"` on an
  explicit stage.
- **`PARTICLE_EPOCH`** (int32, required on a particle stage): 0 at the start of a run, incremented
  by each `mpm reset`, and never decreasing in stage order (C2-EPOCH). The id rules of §2.7 apply
  within an epoch.
- **A particle-only stage is LadrunoRecorder's empty stage** (C2-EMPTY). When the run has no FE
  nodes, the writer produces exactly what the recorder writes for an empty stage
  (`LadrunoRecorder.cpp`, `writeModel` at about 1099-1118 and the WP-165 MP-8 branch of
  `writeModelNodes` at about 1189-1227), and then adds the particle groups:
  - the stage attribute `EMPTY_PARTITION = 1`;
  - `MODEL/NODES/ID` as int32 `[0 × 1]` and `MODEL/NODES/COORDINATES` as float64 `[0 × ndm]`;
  - an empty `MODEL/ELEMENTS`;
  - empty `RESULTS/ON_NODES`, `ON_ELEMENTS`, `ON_DOMAIN` and `ON_REGIONS`; at minor `>= 5`,
    `ON_DOMAIN` holds the stage's global series instead (§2.5a).

  Today's apeGmsh readers skip such a stage as empty. A stage that has FE nodes must not set
  `EMPTY_PARTITION`.
- **When a new stage opens:** at a user `domainChange` barrier (schema §2a, rule 2), at a grid change
  (§2.4 is per stage), and after `mpm reset` (a new epoch). Removing or adding a particle **never**
  opens a stage; the per-output id lists record it (§2.5).
- `MODEL/PARTICLES` and `RESULTS/ON_PARTICLES` are both present or both absent in a stage (C2-PAIR).
  A stage has at most one particle group in minor 2.

### 2.4 `MODEL_STAGE[<id>]/MODEL/PARTICLES` — per-stage particle metadata

**Attributes**

| Name | Type | Req. | Rule |
|---|---|---|---|
| `SOURCE_SET_ID` | string | when a Contract-1 file was loaded | `SET_ID` of the Contract-1 file the particles came from; with several files, the first one's. It is absent when no file was loaded (C2-SRC) |
| `SOURCE_SET_IDS` | string | no | a JSON array of every loaded `SET_ID`, when there is more than one (C2-SRC) |
| `PATTERN_TAG` | int32 | yes | the host pattern's tag (`LadrunoMPMPattern`); `-1` in mode A, which has no host pattern (C2-PATTERN) |
| `MODE` | string | yes | `"explicit"`, `"implicit"` or `"quasi-static"` (C2-MODE) |
| `PLANE_STRAIN_THICKNESS` | float64 | iff `SPATIAL_DIM = 2` | copied from Contract 1 (C2-THK) |
| `UNIT_LENGTH`, `UNIT_FORCE`, `UNIT_TIME` | string | yes | copied from Contract 1 (C2-UNIT) |
| `UNIT_SYSTEM` | string | no | copied when Contract 1 has it |

**`GRID`** is a subgroup with the same four attributes as Contract 1 §1.2 (`ORIGIN`, `CELL_SIZE`,
`NUM_CELLS`, `BASIS`), constant for the stage (C2-GRID).

> **Amendment (232i, 2026-11-16) — C2-GRID `BASIS`.** In Contract 2, `GRID/BASIS` is exactly one
> of `"gimp" | "linear" | "bspline2" | "bspline3"` (the quadratic and cubic node-centred uniform
> B-splines of `tests/mpm_bspline_interface.md` B1). There is **no** `FORMAT_MINOR_VERSION` bump:
> a reader older than this amendment refuses the new value by name, which is the safe outcome
> (apeGmsh's TypeScript viewer does, `ladrunoParticles.ts` `readGrid`; its Python reader passes the
> value through; follow-up nmorabowen/apeGmsh#3013). Contract 1 is unchanged: its `BASIS` stays
> `"gimp" | "linear"` (C1-BASIS), so a particle set cannot be loaded into a B-spline grid (the
> deck's basis differs from the set's; K2). The fork checker holds the two value sets apart
> (`ladruno_format.py`: `C1_BASES`, `C2_BASES`).

**`BODIES`** is a subgroup with `ID` (int32 `[B]`) and `NAME` (string `[B]`), copied from Contract 1
(C2-BODY). In a fork-written file `NAME` is a fixed-length string dataset. Readers accept fixed or
variable length.

**The registry** is a set of datasets directly in `MODEL/PARTICLES`, with one row for every particle
that appears in any output of the stage:

| Name | Type | Shape | Units | Rule |
|---|---|---|---|---|
| `ID` | int64 | `[M]` | — | strictly increasing (C2-REG) |
| `BODY_ID` | int32 | `[M]` | — | in `BODIES/ID` (C2-REG) |
| `MATERIAL_TAG` | int32 | `[M]` | — | `> 0` (C2-REG) |
| `MASS` | float64 | `[M]` | `F·T²/L` | finite and `> 0`; constant per particle (MPM conserves mass), so it is stored once here and not per output (C2-REG) |

The registry is extensible on axis 0, and a particle added during the stage is appended to it. Added
particles take ids above every id used in the epoch (§2.7), so appending keeps `ID` sorted.

### 2.5 `MODEL_STAGE[<id>]/RESULTS/ON_PARTICLES` — the outputs

One output is the state of the live particles after one step. Outputs are **ragged**: their particle
count can change through removal or addition. They are therefore concatenated along one axis with an
offset table, the CSR form schema §3.4 already uses for connectivity, instead of schema §7.0's fixed
`[T × nIds × nComp]`.

**Attribute:** `PARTITION_REDUCTION = "NONE"` (schema §7.1; serial only in minor 2) (C2-RED).

**Index datasets** (directly in `ON_PARTICLES`; `T` outputs, `S = OFFSETS[T]` rows in all):

| Name | Type | Shape | Rule |
|---|---|---|---|
| `STEP` | int32 | `[T]` | the Domain commit tag at the output; strictly increasing (C2-AXES) |
| `TIME` | float64 | `[T]` | the Domain time at the output; finite (C2-AXES). It need **not** increase: `loadConst -time 0` and `setTime` may restart time inside a stage, as on `ON_NODES`. Readers key outputs by index or `STEP`, never by `TIME` |
| `OFFSETS` | int64 | `[T + 1]` | `OFFSETS[0] = 0`, never decreasing, `OFFSETS[T] = S` (C2-OFF) |
| `ID` | int64 | `[S]` | output `k`'s particle ids are `ID[OFFSETS[k] : OFFSETS[k+1]]`, strictly increasing within an output, each one in the registry (C2-ID) |

`T ≥ 1` (C2-AXES). All four index datasets are extensible (`maxshape = None` on axis 0).

**Field groups.** Each recorded field is a subgroup, `ON_PARTICLES/<FIELD>/`:

| Item | Type | Rule |
|---|---|---|
| attr `DISPLAY_NAME` | string | non-empty |
| attr `COMPONENTS` | string | comma-separated labels, none empty or repeated; their count is `nComp` and equals the `DATA` column count (C2-COMP) |
| attr `DIMENSION` | string | absent ≡ `""` (dimensionless) |
| attr `DESCRIPTION` | string | absent ≡ `""` |
| attr `TYPE` | int32 | `0` (Generic, `ResultType` in `Ladruno_Types.h`) |
| attr `DATA_TYPE` | int32 | `0` Scalar, `1` Vectorial, `2` Tensorial (`ResultDataType`) |
| attr `PARTITION_REDUCTION` | string | `"NONE"` |
| dataset `DATA` | float64 or float32 | 2-D `[S, nComp]`; row `r` belongs to particle `ID[r]` (C2-DATA) |

- A missing `DISPLAY_NAME`, `COMPONENTS`, `TYPE`, `DATA_TYPE` or `PARTITION_REDUCTION` is C2-ATTR.
- The field set is fixed for a stage, so every field's `DATA` has exactly `S` rows.
- `POSITION` is required (C2-POS), and every other field is optional.
- Field names match `^[A-Z][A-Z0-9_]*$`, or `^STATE_[A-Za-z0-9_]+$` for material state (C2-NAME).
- Every subgroup of `ON_PARTICLES` is a field. No dataset other than the four index datasets sits
  there (C2-UNKNOWN).

**Append order, and the reader's rule after a crash.** For each output the writer appends, in this
order, each step being an extend and then a write:

1. every field's `DATA` rows;
2. the `ID` rows;
3. `STEP` and `TIME`;
4. last, `OFFSETS[T+1]`, which commits the output.

**The writer's guarantees (232c, PR #1081).**

- **SWMR from the end of the stage layout to close.** The writer lays a stage out in full (groups,
  attributes, the registry, the empty result datasets and `OFFSETS[0]`), flushes it, and then
  arms HDF5 SWMR writing (`H5Fstart_swmr_write`). Until the file is closed it only appends to the
  open datasets; no object or attribute is created. A new stage closes the file, reopens it, lays
  the stage out and arms SWMR again. SWMR is what makes a chunk-index update crash-safe: without it,
  a kill inside the flush that splits a dataset's chunk index (a v1 B-tree) can leave a parent node
  pointing past the stored end of the file, and the committed outputs that the split moved become
  unreadable ("addr overflow"; 1 kill in 137 on the pre-SWMR writer). If SWMR cannot be armed, the
  output is refused, never written without it. **The layout itself is written without SWMR**: at
  the start of the run, and at each `mpm reset`, where the writer closes the file, reopens it
  read-write and lays the new stage out. A kill in that window is reader rule step 3.
- **A write barrier before the commit.** After steps 1–3 the writer flushes the file, and only then
  appends the output's `OFFSETS` entry (step 4), and flushes again. HDF5 does not reach the disk in
  API order across datasets (SWMR orders each dataset's own writes, not `OFFSETS` against `DATA`):
  an eviction could put a later write (the `OFFSETS` entry) on disk before an earlier one (the
  output's `ID` / `DATA` chunks). The barrier rules that out, so **an entry the crash rule counts
  always has its rows on disk**. (Measured before the barrier: kills at 0.5 s and 1.5 s left a
  counted output whose ids were the fill value.)
- **The registry is written once per stage.** `MODEL/PARTICLES` (attributes, `GRID`, `BODIES` and
  the four registry datasets) is written in full when the stage opens, before output 0, and is
  never appended mid-stage in v1: the v1 engine fixes the particle set before its first step, and a
  new particle set means a new stage (`mpm reset`, a new `PARTICLE_EPOCH`).
- **Forward design, not v1:** when a later phase adds particles during a stage (inflow, a second
  load), their registry rows are appended before step 1 of the output that first holds them.

A closed file satisfies every rule above, and the validator checks closed files only: it requires
`OFFSETS[T] = len(ID)` and refuses anything else (C2-OFF).

**The reader rule: opening a particle file.**

**Only the last stage may be torn, and only by a kill inside its layout.** A kill while a stage
is laid out (the first stage, or an `mpm reset`) can leave that stage unreadable. Such a file
opens by step 3 (flags 0x01), or by a plain open (step 1): sec2 writes WRITE_ACCESS into the
superblock lazily, so a file killed inside a layout can still carry flags 0x00. That stage
holds no committed output; skip it. Every earlier stage must read: one that does not is
corruption. A file that needs step 2 (flags 0x05) was killed with SWMR armed, after its last
layout completed: there every stage, the last included, must read. The writer guarantees this
by presizing the root's links (WP-232h, #1085; below).

1. **Open read-only.** A clean close clears the file's consistency flags, and a plain read-only
   open works. While the run is live, a reader with HDF5 file locking on (h5py's default) is
   refused ("unable to lock file"; `ladruno_format.WriterBusyError`): the writer holds a guard
   lock for the file's life. Retry after the run, or read the live file with locking off
   through SWMR (`h5py.File(path, "r", swmr=True, locking=False)`, as the monitor does).
2. **Else open in SWMR-read mode.** A run killed while SWMR was armed leaves the flags at
   WRITE_ACCESS | SWMR_WRITE (0x05): a plain open fails with "file is already open for write" (or
   with "truncated file" when the file is shorter than its stored end-of-allocation, which is
   checked first). Open with **SWMR-read** (h5py: `h5py.File(path, "r", swmr=True)`). Never run
   `h5clear` first: the end-of-allocation stored in the file lags the data, and only an SWMR-read
   open skips that check. After a kill no writer is live, and the SWMR-read open needs no
   `HDF5_USE_FILE_LOCKING=FALSE` (measured on Windows, h5py 3.16 / HDF5 2.0.0); a reader tailing a
   *live* run is a different case (the monitor's note, `08_analysis_monitor.md`).
3. **Both refuse: recover a copy.** If the SWMR-read open also refuses ("file is not already open
   for SWMR writing") and the flags are WRITE_ACCESS only (0x01), the run was killed while a stage
   was being laid out (between a reset's read-write reopen and `H5Fstart_swmr_write`, or before
   the first stage armed SWMR). A read-write open of a version-3 file always writes WRITE_ACCESS
   (HDF5 1.14.6 `H5Fint.c:2164-2179`; the flag is set whenever the driver has a lock method,
   `H5Fint.c:1977-1979`, and sec2 has one), and an SWMR-read open accepts only 0x05 or 0x00
   (`H5Fint.c:2196-2208`), so nothing opens the file as it is. Recover a **copy**, never the
   original: set the flags to 0x00, set the stored end-of-allocation (superblock offset 28) to
   max(stored EOA, file size), pad the copy with zeros up to the stored EOA if the file is
   shorter, re-checksum the superblock (lookup3 over bytes 0–43, stored at 44), and open the copy
   plainly. Every earlier stage reads; the stage being laid out holds no committed output, and
   may not open at all ("torn while laid out"). Only the last stage may be torn this way: an
   earlier stage that will not open is corruption. Measured: 21 of 400 kills with a reset every
   100 steps; 21 of 21 recovered every earlier stage, and in 2 the stage being laid out did not
   open.

After step 1 or step 3 a reader applies the crash rule below to every particle stage, and treats
a LAST stage that does not open, or whose `MODEL/PARTICLES` registry is torn (crash rule step 0),
as holding no output; after step 2, or after step 3 on a copy of a 0x05 file, it refuses such a
stage. A stage that opens and holds neither `MODEL/PARTICLES` nor `RESULTS/ON_PARTICLES` is not a
particle stage (C2-PAIR): the FE stage of a mixed file (§4) is skipped, never reported as torn.
Reference: `tests/mpm_contracts.py::particle_stage_report` (on a file opened by any step;
`recover_particle_file` applies it after step 3).

A reader that cannot open in SWMR-read mode (e.g. h5wasm) may apply step 3's repair to a copy of
any file that step 1 refuses, flags 0x05 included; the committed outputs and rows are identical
(measured on 49 files killed in SWMR mode, and 11 with flags 0x00, against the SWMR-read path).
The crash rule still applies after.

Reference: `tests/mpm_contracts.py::open_particle_file` (steps 1–2; step 3 raises
`StageLayoutKilledError`), which `committed_outputs(path)` uses, and
`recover_particle_file(src, dst)` (step 3).

**Since WP-233 (#1082) this open rule applies to every `.ladruno`** (schema §7b.2), because
`recorder ladruno` writes under SWMR too. Its reference implementation is
`ladruno_format.open_ladruno` / `repair_copy`, and the helpers above delegate to them. Two
findings from the recorder's exhaustive replay apply to this writer as well, and WP-232h
(#1085) ported both fixes:
- **the root's links are presized.** The root gains a `MODEL_STAGE` link at each `mpm reset`,
  in a layout written without SWMR. Unsized, it goes dense after 8 links or grows a
  continuation chunk, and a kill in that layout's flush can leave the root unreadable, and
  with it every earlier stage; no step of this rule recovers it. The writer presizes the
  root (`Ladruno_Hdf5.h::plist::presizeLinks`: links compact for good, a header sized for
  1024 stages, a warning when a file reaches that many), so adding a stage is one in-place
  write of the root's header. Exhaustive replay of the reset window
  (`Ladruno_scripts/mpm_crash_tests/hdf5_crash_replay.py --outputs 240 --resets 10`, 24
  stages, every kill point): before the fix (`--no-presize`) 634 of 9,376 kill points lost
  the root, and with it every earlier stage ("addr overflow" on `/`, under the lazy 0x00
  flags a plain open reads); after it, 0 of 9,249 (the stage being laid out torn at 1,863,
  every earlier stage exact);
- **a locking reader is refused, never breaks the writer.** HDF5 file locking is off for the
  particle file, and the writer holds the recorder's guard lock (`Ladruno_GuardLock.h`:
  Windows `LockFileEx` on byte 2^62, POSIX `flock(LOCK_EX)`) from right after `H5Fcreate`
  until after the final close. With HDF5's own locking, a reader's shared lock broke the
  SWMR writer: `H5Fstart_swmr_write` refused (Linux, EAGAIN), and on Windows the writes
  themselves failed. A reset's read-write reopen also retries for 60 s, for a reader with
  locking off that holds the file at that instant
  (`tests/test_ladruno_mpm_contracts_io.py::test_a_live_reader_does_not_disturb_the_writer`).

A file left by a crash can hold a partial output beyond the last committed one. The case that
matters is a kill **after `OFFSETS` is extended for output `k` but before its value is written**.
The new last entry then holds the HDF5 fill value 0, while that output's `DATA`, `ID`, `STEP` and
`TIME` are already written. (This is the 232c writer's order, `LadrunoMPMIO.cpp` on PR #1078.) Read
literally, `OFFSETS` would then decrease and a strict reader would refuse the whole stage. Instead, a
reader computes the committed outputs like this:

0. **A stage torn while opening.** If the four registry datasets of `MODEL/PARTICLES` (`ID`,
   `BODY_ID`, `MATERIAL_TAG`, `MASS`) differ in length, the stage was torn while it opened. It holds
   no committed output: skip it.
1. Read `OFFSETS` (length `c`), and the lengths of `STEP`, `TIME`, `ID` and every field's `DATA`. If
   `c = 0`, nothing is committed. If `OFFSETS[0] ≠ 0`, refuse the stage.
2. **A torn last entry.** If `c ≥ 2` and `OFFSETS[c−1] < OFFSETS[c−2]`, the last entry is a torn
   extension (the fill value). Drop it, and with it the in-flight output it would have committed.
   Every output before it is kept.
3. **Corruption.** If `OFFSETS` still decreases anywhere (that is, before what was the last entry),
   refuse the stage.
4. `T' = min(len(STEP), len(TIME), len(OFFSETS) − 1)`, using the `OFFSETS` left after step 2.
5. While `T' > 0` and `OFFSETS[T']` exceeds `len(ID)` or any field's `len(DATA)`, lower `T'` by one.
6. Outputs `0 … T'−1` are committed and readable. Rows beyond `OFFSETS[T']` are ignored.

The reference implementation is `tests/mpm_contracts.py::committed_outputs`. The fixture
`tests/data/mpm/particles_torn_v1m2.ladruno` is the all-particle fixture with a torn fourth output,
`OFFSETS = [0, 12, 24, 35, 0]`: it reads 3 committed outputs.

- **Only the last entry can be torn.** `OFFSETS` is written last, and the writer flushes after every
  output by default, so an earlier entry is complete on disk once a later output has begun.
- **Every output so far empty.** When all offsets are 0, a torn entry equals its predecessor. It is
  then not detected at step 2 and reads as one more empty output. That is harmless, because the
  output's `STEP` and `TIME` were written before `OFFSETS` was extended.

**Reading output `k` of field `F`** (Python; the TypeScript reader does the same with hyperslabs):

```python
a, b = OFFSETS[k], OFFSETS[k + 1]
ids  = ON_PARTICLES["ID"][a:b]                     # sorted
vals = ON_PARTICLES[F]["DATA"][a:b]                # [b - a, nComp]
row  = np.searchsorted(PARTICLES["ID"][...], ids)  # registry rows: body, material, mass
```

A field's full history for one particle is a gather over outputs. A dense `[T, M, nComp]` view, with
NaN where a particle is absent, is a reader convenience, not the stored layout.

### 2.5a `RESULTS/ON_DOMAIN` — global series of the particle stage (minor 5, WP-309)

> **Amendment (WP-309, PR #1335, 2026-12-16).** At `FORMAT_MINOR_VERSION >= 5` a particle stage's
> `RESULTS/ON_DOMAIN` holds global series, one row per particle output. Below 5 it stays empty
> (C2-EMPTY unchanged). Design and gates: `309_mpm_output_gaps.md`.

- **Layout: the recorder's `ON_DOMAIN` group** (schema §7.0 / §7.1, the layout of AEM minor 4's
  `ON_DOMAIN/energyBalance`). Each series `<name>/` has the attrs `DISPLAY_NAME`, `COMPONENTS`,
  `DIMENSION` (absent ≡ `""`), `DESCRIPTION` (absent ≡ `""`), `TYPE = 0`, `DATA_TYPE` and
  `PARTITION_REDUCTION = "NONE"`; `ID` int32 `[1 × 1] = [[0]]`; `DATA` float64
  `[T × 1 × nComp]`; `STEP` int32 `[T]` and `TIME` float64 `[T]`, equal to `ON_PARTICLES`'s.
- **The catalogue**, each one equal to an engine query at the output:

  | Series | `COMPONENTS` | `DIMENSION` | `DATA_TYPE` | Present | Equals |
  |---|---|---|---|---|---|
  | `kineticEnergy` | `KE` | `F*L` | 0 | always | `mpm info summary`[ndm+2] |
  | `momentum` | `Px,Py[,Pz]` | `F*t` | 1 | always | `mpm info summary`[1…ndm] |
  | `maxSpeed` | `vmax` | `L/t` | 0 | always | `mpm info summary`[ndm+1] |
  | `gridvelForce` | `<name>.Fx,<name>.Fy[,<name>.Fz]` per gridvel | `F` | 1 | mode A with gridvels when the stage opens | `mpm condForce <name>` |
  | `contactCounts` | `nRows,accepted,nPair,nApproach,nStick,nZeroNormal,nRefused,nSteps,nApproach2,nGapOpen` | absent | 0 | mode F with contact rows when the stage opens | `mpm debug contact` [0–6, 10, 14, 15] |
  | `contactImpulse` | `Jn,Jt,JnCum,JtCum` | `F*t` | 0 | with `contactCounts` | `mpm debug contact` [7, 8, 11, 12] |
  | `contactWork` | `W,WCum` | `F*L` | 0 | with `contactCounts` | `mpm debug contact` [9, 13] |

  A gridvel name that is empty, repeated, or holds a comma or a space is labelled
  `gridvel<i>` (in `mpm gridvel` order).
- **Append order and crash rule.** The series rows are appended first in an output, with the
  field `DATA` rows (§2.5 step 1), so the write barrier and the `OFFSETS` commit cover them. A
  reader takes the first `T'` rows of each series; rows beyond `T'` belong to the torn output.
  Crash-rule step 4 also bounds `T'` by each series' `DATA`, `STEP` and `TIME` length (never
  lower in a file the fork wrote; reference `tests/mpm_contracts.py::committed_outputs`, step 4b,
  and the kill tests in `tests/test_ladruno_mpm_contracts_io.py`).
- **Fixed per stage.** The series are chosen when the stage opens. A contact row or gridvel
  added later is not recorded until the next stage, and `mpm output` warns once.
- **C2-GLOB** (`ladruno_format._validate_particle_globals`): the three summary series are
  required; the contact series come together; in a particle-only stage every `ON_DOMAIN` member
  is in the catalogue; attrs, dtypes, shapes, `ID = [[0]]`, finite `DATA`, and `STEP` / `TIME`
  equal to `ON_PARTICLES`'s.
- **Older readers** key on minor `>= 2`, read `ON_PARTICLES`, and skip `ON_DOMAIN` (the stage is
  still `EMPTY_PARTITION = 1`). apeGmshViewer main opened a minor-5 file this way on 2026-12-16.

### 2.6 The field catalogue

The names below are reserved. When one of these fields is written, its `COMPONENTS` must be exactly
as listed (C2-CAT). All values are in the global axes, except `STRAIN` (below). `POSITION` is always
float64 (C2-DTYPE). Every other field is float64 unless the user asks for float32 output, a lossy
opt-in like `-precision f32` on the recorder (C2-DTYPE).

| Field | `COMPONENTS` (ndm = 2) | `COMPONENTS` (ndm = 3) | `DIMENSION` | `DATA_TYPE` | Meaning |
|---|---|---|---|---|---|
| `POSITION` | `x,y` | `x,y,z` | `L` | 1 | current position (required); inside the grid box (§0) (C2-POS) |
| `VELOCITY` | `Vx,Vy` | `Vx,Vy,Vz` | `L/t` | 1 | particle velocity after G2P |
| `ACCELERATION` | `Ax,Ay` | `Ax,Ay,Az` | `L/t^2` | 1 | mode A only |
| `STRESS` | `sigma11,sigma22,sigma12` | `sigma11,sigma22,sigma33,sigma12,sigma23,sigma13` | `F/L^2` | 2 | Cauchy stress, tension positive, in the §0.1 order |
| `STRESS33` | `sigma33` | — (refused in 3D, C2-CAT) | `F/L^2` | 0 | σ₃₃ in plane strain, only from a material that exposes it (none in v1) |
| `STRAIN` | `eps11,eps22,gamma12` | `eps11,eps22,eps33,gamma12,gamma23,gamma13` | absent (`""`) | 2 | reserved: the accumulated unrotated strain feed, 232b's `eps_hat` (material frame, engineering shear) |
| `VOLUME` | `V` | `V` | `L^3` | 0 | current volume, `J·V₀` (2D: area × t) |
| `GIMP_HALF_LENGTH` | `lx,ly` | `lx,ly,lz` | `L` | 1 | current half-lengths, when they evolve |
| `DEFORMATION_GRADIENT` | `F11,F12,F21,F22` | `F11,F12,F13,F21,F22,F23,F31,F32,F33` | absent (`""`) | 2 | row-major; in 2D `F33 = 1` is not stored |
| `PORE_PRESSURE` | `p` | `p` | `F/L^2` | 0 | WP-232l: excess pore pressure of a two-phase particle, compression positive (0 for a single-phase particle); additive, no version bump. A two-phase particle's `STRESS` is the effective stress σ′ |
| `STATE_<token>` | the material's response labels | same | as the material says | 0 | a material state variable (below) |

- **Values are finite** in every field except `STATE_*` (C2-FINITE).
- **`STATE_<token>`**: `<token>` is the material response token the user names in `mpm output`
  (232c's guide lists the admitted ones, e.g. an equivalent plastic strain). A particle whose
  material does not answer the token gets `NaN` in every component; this is the only place `NaN` is
  allowed. New tokens need no version bump.
- **A new reserved field** (e.g. a pore pressure in phase 6) is additive: a new optional group with
  its own name. A minor-2 reader that does not know it skips it rather than refusing it. The
  validator refuses only malformed groups.

### 2.7 Particle ids — stable, never reused within an epoch

- A particle keeps the id it had in Contract 1 for the whole epoch, in every stage and every output.
- **Removal** means its id is absent from every later output of the epoch, in this stage and in later
  stages of the same epoch. It never reappears (C2-REUSE), and its registry row stays in the stage
  where it lived. **Removal is forward design:** the v1 engine never removes a particle. It refuses
  a step in which a particle leaves the grid. The rule is in place for the phases that delete
  particles (erosion, outflow).
- **Addition** (inflow, or a second `mpm particles` load) gives each new particle an id above every id
  the epoch has used, appended to the registry. 232c refuses a second Contract-1 file whose ids meet
  any id the epoch has used.
- **`mpm reset`** returns the particles to their loaded state and starts a new epoch: the writer
  opens a new stage with `PARTICLE_EPOCH` one higher. The loaded ids are legal again, and the
  validator restarts its id sets when the epoch changes.

### 2.8 Output cadence and field selection (what the writer does; the command is 232c's)

- **Never every step by default.** 10⁶ particles × about 20 doubles is about 160 MB per output.
  `mpm output` selects outputs every `N` steps or every `Δt_out` of time, and selects the fields.
  `POSITION` is always written.
- **First and last outputs.** At the first `mpm analyze` of a stage, the writer outputs the state
  before the first step, so the viewer has the initial configuration. At the end of every
  `mpm analyze`, it outputs the last step if the cadence skipped it, so the final state is never
  lost.
- **Synchrony.** An output is written from `Domain::commit`'s recorder pass or after it, so positions
  and stresses come from the same step (ADR §5.2 step 8, W11).
- **Flush.** On the recorder's wall-clock cadence (`-flush`, WP-164), and at stage end and close.
- **Chunks.** For `ID` and each `DATA`: about `2²⁰ / (nComp · itemsize)` rows per chunk, with shuffle +
  deflate at the `-compress` level (default 1). For `STEP`, `TIME` and `OFFSETS`: 1024 entries per
  chunk.
- **What the fork's writer does instead** (232c, PR #1078). It departs from the chunk guidance
  above, for crash safety:
  - `ID` and every `DATA` use **one chunk per output**, capped at 16 MiB;
  - `STEP`, `TIME` and `OFFSETS` are **uncompressed**.

  Both layouts are conformant. Readers must not depend on the chunk shape or the filters, beyond §0's
  list of allowed filters.

### 2.9 Executable spec and where this goes when 232c lands

- `ladruno_format.validate(path)` checks every `C2-…` rule above on each stage with a particle group
  (`_validate_particles`), together with every schema-v1 invariant of the rest of the file.
  `tests/mpm_contracts.py::validate_particle_results(path)` is a thin wrapper that also requires the
  file to have a particle group. apeGmsh SHOULD import `ladruno_format`, as for v1 (schema §9).
- **Moving §2 into `ladruno_schema_v1.md` is deferred.** The plan is a new §7.5 `ON_PARTICLES`, a
  §2 line for minor 2, and a §9 versioning line. Until the move, this page is the only copy, so the
  two documents cannot drift. Until then, `ladruno_schema_v1.md` points here.

---

## 3. Round trip between the contracts

The fixtures are one model seen from both sides. `particles_v1m2.ladruno` is what the fork would write
after loading `particle_set_v1.h5`; `tests/test_mpm_contracts.py` checks the mapping below.
`particles_mixed_v1m2.ladruno` carries the same particle stage after an FE stage.

| Contract 1 | becomes in Contract 2 |
|---|---|
| `SET_ID` | `MODEL/PARTICLES@SOURCE_SET_ID` |
| `NDM`, `PLANE_STRAIN_THICKNESS`, `UNIT_*` | `INFO/SPATIAL_DIM`, `MODEL/PARTICLES@PLANE_STRAIN_THICKNESS`, `@UNIT_*` |
| `GRID@*` | `MODEL/PARTICLES/GRID@*` |
| `BODIES/{ID, NAME}` | `MODEL/PARTICLES/BODIES/{ID, NAME}` |
| `PARTICLES/{ID, BODY_ID, MATERIAL_TAG}` | the registry, same rows |
| `PARTICLES/MASS`, or `DENSITY × VOLUME` | registry `MASS` |
| `PARTICLES/POSITION`, `VOLUME`, `VELOCITY`, `STRESS` | output 0's `POSITION`, `VOLUME`, `VELOCITY`, `STRESS` |
| `PARTICLES/STRESS33` | the material's initial σ₃₃; in Contract 2 only if the material exposes it |

## 4. Fixtures

`python3.12 tests/mpm_contract_fixtures.py` rewrites both files.

- **The model:** 2D plane strain, `t = 1 m`, `kN_m_s`. The grid is 4 × 4 cells of 0.5 m, with GIMP.
  There are two bodies, seeded on a 2 × 2 lattice per cell:
  - `soil`: 8 particles, material tag 2, `ρ = 2.0`, a K0 initial stress. Its σ₃₃ is in `STRESS33`.
  - `block`: 4 particles, material tag 1, `ρ = 7.85`.
- **The fixture tests the file, not the engine.** The v1 engine would refuse the soil's nonzero σ₃₃
  unless tag 2 is elastic (§0.1).
- **Contract 2** is one transient stage: the recorder's empty stage plus the particle groups, with
  `PARTICLE_EPOCH 0` and outputs at steps 0, 10 and 20. Particle 11 is removed after output 1; this
  is valid in the file even though the v1 engine never removes a particle.
- **The mixed fixture**, `particles_mixed_v1m2.ladruno`, holds two stages:
  - `MODEL_STAGE[0]`: `make_synthetic`'s static FE stage, with its nodes, elements and results;
  - `MODEL_STAGE[1]`: the particle stage above.

  This is the case where today's readers open the file and ignore the particles (§2.1).
- **Fields:** `POSITION`, `VELOCITY`, `STRESS`, `STRAIN`, `VOLUME`, `DEFORMATION_GRADIENT` (no
  `DIMENSION`, as the fork writes it) and `STATE_eqPlasticStrain`. The last is `NaN` for the block's
  elastic particles. The token `eqPlasticStrain` is illustrative; 232c's guide names the real ones.

## 5. Open questions

- **Q1 — ownership of Contract 1.** Proposed: the fork owns it, because its reader admits or refuses,
  and apeGmsh changes it through a fork PR. The alternative is apeGmsh owning it as one of its zones,
  which would bring apeGmsh's zone rules (a semver key in `/meta`, its int32 policy) to a file the
  fork parses.
- **Q2 — minor 2 on FE-only files.** Recommended: no (§2.1). This is 232c's call.
- **Q3 — int64 ids.** The ADR fixes int64. The viewer converts them with a safe-integer check, and
  the rule `id ≤ 2⁵³ − 1` keeps that conversion exact. apeGmsh's int32 policy for its ADR-0112 zones
  does not apply to either file, since neither is a `model.h5` zone. That holds only if the apeGmsh
  ADR draft's D1 is accepted.

## 6. Change log

- **2026-11-13, first draft (PR #1077).** Both contracts, the fixtures, the validators and the apeGmsh
  ADR draft. During the draft, the orchestrator ruled that Contract 2 does not bump `FORMAT_VERSION`:
  it is minor 2.
- **2026-11-13, review rulings applied:**
  - plane-strain `STRESS` is `[11, 22, 12]`, with σ₃₃ as the optional `STRESS33`, and the index map is
    stated (§0.1);
  - `STRAIN` is reserved;
  - a particle-only stage is the recorder's empty stage (C2-EMPTY);
  - `PARTICLE_EPOCH` is added, and `mpm reset` starts a new epoch (C2-EPOCH);
  - removal is marked as forward design;
  - `TIME` is only required to be finite;
  - `PATTERN_TAG` has its own code, and `MODE` must agree with `KIND`;
  - C2-COMP is emitted;
  - the grid-box rule, the append order and the crash rule are stated;
  - integer attributes are int32 unless stated;
  - `SOURCE_SET_ID` is optional;
  - fixture strings are `NULLTERM`, and the base synthetic file writes minor 1;
  - every rule code has a refusal case.
- **2026-11-13, apeGmsh review of ADR 0134 (PR #2976, `changes`) applied:**
  - the older-reader claim is scoped (§2.1);
  - a particle stage's `KIND` is pinned, and an absent or empty `KIND` is C2-KIND;
  - a second fixture, `particles_mixed_v1m2.ladruno`, is added;
  - the placement is one rule: beside the emitted deck as `<deck stem>.particles.h5`, deck-only
    (§1);
  - seeding runs in apeGmsh's emitter, from FEMData (ADR 0134 draft D2).
- **2026-11-13, second apeGmsh review of ADR 0134 (`changes`) applied:**
  - the particle file has an overwrite rule of its own (Contract-1 provenance), and a refused set
    means no deck;
  - MPM emits are serial only;
  - the `-file` line is per deck target and not a `command()` row, so a replay gets a new `SET_ID`;
  - both emitters anchor the path to the deck's folder, and the fork opens the path as given (§1).
- **2026-11-14, the owner's answer on apeGmsh#2976 ("Yes, same stem"):** pairing is by stem only.
  The provenance hashes come from the in-memory lineage at emit and do not pair (§1, §1.5).
- **2026-11-14, contract follow-up (after #1077 merged), for apeGmsh's M2 reader review (apeGmsh
  PR #2985):**
  - §2.5's crash rule handles a torn last `OFFSETS` entry (the fill value 0), in numbered steps, with
    the reference `committed_outputs` and the torn fixture;
  - §2.8 notes the fork writer's chunk layout;
  - the move into the schema document is deferred, with a pointer there.
- **2026-11-14, 232c crash safety (PR #1081):** §2.5 states the writer's guarantees (a flush
  barrier before each `OFFSETS` entry; the registry written once per stage; SWMR from the end of
  the stage layout to close) and the reader rule (plain open, else SWMR-read; never `h5clear`);
  the crash rule gains step 0 (a stage torn while opening); §2.2 notes the latest HDF5 format
  (readers need HDF5 ≥ 1.10). Then the stage-layout window: the layout is written without SWMR,
  and reader rule step 3 recovers a copy of a file killed inside it.
- **2026-11-15, WP-232h (#1085, PR #1088):** §2.5 states that only the last stage may be torn,
  by a kill inside its layout, after a plain open as well as after step 3, never after the
  SWMR-read open (`mpm_contracts.particle_stage_report`);
  that a live run refuses a locking reader; and the two writer fixes ported from WP-233 (a
  presized root, HDF5 locking off with the guard lock), with the reset-window replay.
- **2026-12-16, WP-309 (PR #1335):** §2.5a, the particle stage's `ON_DOMAIN` global series,
  `FORMAT_MINOR_VERSION = 5`; C2-EMPTY admits them at minor `>= 5`; rule C2-GLOB.
- **Gate before code.** The owner must ratify apeGmsh ADR 0134 (`232a_apegmsh_adr_draft.md`, through
  apeGmsh's T coordinator and maintainer) before 232c's particle-set reader and `.ladruno` writer,
  and before 232d, start (ADR §9, "Gate before code (232a)").
