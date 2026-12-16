---
title: "WP-309 — MPM .ladruno output gaps: global histories in the particle stage, units warning"
program: "#1075 (MPM)"
status: "implemented — gates G1–G5 pass (build ea26a6f84); review round 1 applied"
---

# WP-309 — the gaps the validation campaign found in `mpm output`

The validation campaign (WP-308, PR #1329) opened its `.ladruno` particle files in apeGmshViewer
and listed four gaps (Habitat `ladruno_mpm/Plan/validation/VIEWER.md`). This note checks each
one against the fork's code and Contract 2 (`232a_mpm_contracts.md` §2) before anything is
written. Only one of them needs new fork code.

## 1. What each gap really is

**Units: the format has them, and the decks never declared them.** Contract 2 §2.4 already
carries `UNIT_LENGTH`, `UNIT_FORCE`, `UNIT_TIME` and the optional `UNIT_SYSTEM` on
`MODEL/PARTICLES`, and the writer writes them (`LadrunoMPMIO.cpp`, `ParticleWriter::openStage`, the `UNIT_*` writes). They come from a
loaded Contract-1 set or from `mpm units <L> <F> <T> [-system <id>]` (`OPS_LadrunoMPM.cpp`, `sub == "units"`,
`LadrunoMPMPattern::setUnits`). With neither, the pattern's defaults are the literal
`"unspecified"` (`LadrunoMPMPattern.cpp:309`, `:326`), and that is what the viewer shows. Every
WP-308 file (V1, V5, V6) holds `UNIT_LENGTH = "unspecified"`: the decks seed particles with
`mpm particle` / `mpm body` and never call `mpm units`. There is also no `recorder ladruno` unit
code to reuse: the recorder writes no unit attribute at all. An FE `.ladruno` gets its units
from apeGmsh, which stamps `INFO/PROVENANCE@units` after the run (schema §7b.1). The fix is
therefore one line per deck (`mpm units m N s -system N_m_s`, or whatever system the deck uses),
plus a warning, so a missing declaration is never silent again:
- **`mpm output` warns once per stage** when the units are still `"unspecified"`, and names the
  command that fixes it.

**Body id: the format has it, and the viewer does not use it.** Contract 2 §2.4 stores
`MODEL/PARTICLES/BODY_ID` per registry row and `BODIES/{ID,NAME}`. The V5 file holds both bodies
(`body1`, `body2`). Colour and filter by body is viewer work (apeGmsh, through its T
coordinator). No fork change.

**Global histories: missing from the file.** This is the fork's gap, and §2 below closes it.

**`STATE_<token>` fields: refused by `mpm output -fields`.** WP-232p (#1333, concrete at MPM
particles) plans to add them, since damage is its first consumer. WP-309 leaves it to #1333 and
says so there.

## 2. The design: `ON_DOMAIN` global series in the particle stage (minor 5)

**Where.** In the particle stage, `MODEL_STAGE[<id>]/RESULTS/ON_DOMAIN/<series>`. The particle
writer already creates `ON_DOMAIN` empty (C2-EMPTY). `ON_PARTICLES` cannot hold the series,
because every subgroup of it is a particle field (C2-UNKNOWN), and an old reader would try to
read one as a field.

**Layout: the recorder's, not a new one.** Each series is a schema §7.0 / §7.1 result group, as
the AEM minor-4 `ON_DOMAIN/energyBalance` is (`ladruno_format._validate_aem_domain_energy`):
- attrs `DISPLAY_NAME`, `COMPONENTS`, `DIMENSION`, `DESCRIPTION`, `TYPE = 0`, `DATA_TYPE`,
  `PARTITION_REDUCTION = "NONE"` (`h5::group::createResultGroup`);
- `ID` int32 `[1 × 1] = [[0]]`, the synthetic domain id;
- `DATA` float64 `[T × 1 × nComp]`, extensible, unfiltered (`h5::dataset::createTimeSeries3dOpen`
  with deflate 0; a slab is a few doubles);
- `STEP` int32 `[T]`, `TIME` float64 `[T]`, equal element by element to `ON_PARTICLES/STEP` and
  `TIME`.

The writer reuses `Ladruno_Hdf5.h`'s result-group and time-series helpers; it adds none.

**When.** One row per particle output, at the same step as the particle rows (the same
`writeOutput`). Inside the output's append order (232a §2.5) the series rows go first, with the
field `DATA` rows, so the write barrier and the `OFFSETS` commit cover them: an output the crash
rule counts has its series rows on disk. The crash rule gains one line: a reader takes the first
`T'` rows of each series, and `T'` is also bounded by each series' length (never lower in a file
the fork wrote; `mpm_contracts.committed_outputs` step 4b, checked by the kill tests). Outputs follow
`-every` / `-dt`, so a dense curve needs a dense cadence (V3 already writes `-every 1`).

**What.** Only what the engine already computes, read without changing it:

| Series | `COMPONENTS` | `DIMENSION` | `DATA_TYPE` | Present when | Equals |
|---|---|---|---|---|---|
| `kineticEnergy` | `KE` | `F*L` | 0 | always | `mpm info summary`[ndm+2] |
| `momentum` | `Px,Py` / `Px,Py,Pz` | `F*t` | 1 | always | `mpm info summary`[1 … ndm] |
| `maxSpeed` | `vmax` | `L/t` | 0 | always | `mpm info summary`[ndm+1] |
| `gridvelForce` | `<name>.Fx,<name>.Fy[,<name>.Fz]` per gridvel | `F` | 1 | mode A, at least one `mpm gridvel` when the stage opens | `mpm condForce <name>` |
| `contactCounts` | `nRows,accepted,nPair,nApproach,nStick,nZeroNormal,nRefused,nSteps,nApproach2,nGapOpen` | `""` | 0 | mode F, at least one `mpm contact` row when the stage opens | `mpm debug contact` [0–6, 10, 14, 15] |
| `contactImpulse` | `Jn,Jt,JnCum,JtCum` | `F*t` | 0 | as `contactCounts` | `mpm debug contact` [7, 8, 11, 12] |
| `contactWork` | `W,WCum` | `F*L` | 0 | as `contactCounts` | `mpm debug contact` [9, 13] |

- The contact tallies are split by dimension, so the viewer can convert units per group.
- `gridvelForce` is 0 before the first accepted step, as `mpm condForce` is. A gridvel name that
  would break `COMPONENTS` (empty, repeated, or holding a comma or a space) is labelled `gridvel<i>` instead, with a
  warning.
- **Not available, so not written:** strain energy, external work and damping work (the engine
  sums none of them), and fixed-face reactions in mode F (`mpm fix` does not sum its force;
  `condForce` is mode A's, `LadrunoMPMImplicit.cpp:356-361`).

**Versioning.** `INFO/FORMAT_MINOR_VERSION = 5` on a file whose particle stage carries
`ON_DOMAIN` series. The minor stays a cumulative feature flag (232a §2.1): 5 is minor 4 plus
this section, and a reader that wants the series checks `>= 5` and looks for the groups. The
writer always writes the three `always` series, so every new `mpm output` file is minor 5.
- **Old files:** a minor-2 particle stage keeps its rule: `ON_DOMAIN` is empty (C2-EMPTY).
- **Old readers:** they key on `>= 2` and read `ON_PARTICLES`. They skip a particle-only stage as
  FE (it is still `EMPTY_PARTITION = 1`), and they ignore `ON_DOMAIN` there.
- **The validator:** at minor `>= 5`, C2-EMPTY admits in a particle stage's `ON_DOMAIN` only the
  catalogue above, and a new rule, C2-GLOB, checks each series' attributes, shapes, dtypes and
  finiteness, `ID = [[0]]`, and `STEP` / `TIME` equal to `ON_PARTICLES`.

## 3. Pre-registered gates (fixed before code; never widened)

| Gate | What | Pass |
|---|---|---|
| **G1 round trip** | A 2D mode-F two-body contact deck and a 2D mode-A gridvel deck, `-every 1`, one `mpm analyze 1 dt` per output. After each step, the queries in the table's last column are captured. | Every series row `k` is **bit-equal** to the query at output `k` (and output 0 to the queries before the first step); series `STEP` / `TIME` equal `ON_PARTICLES`'s. Each of the seven series is checked. |
| **G2 old-file read** | The three committed minor-2 fixtures (`tests/data/mpm/particles_{v1m2,mixed_v1m2,torn_v1m2}.ladruno`); a new minor-5 file. | The fixtures validate with the new validator and read through `tests/mpm_contracts.py` (`committed_outputs`, `particle_output`) exactly as before. The minor-5 file reads through the same unchanged reader paths, with the same `ON_PARTICLES` content as a run written without the series could hold. apeGmsh's viewer opening a minor-5 file is the viewer session's evidence, not this gate. |
| **G3 bit-identical** | Each G1 deck run twice, with and without `mpm output`. | `particleData x v sig` and `mpm info summary` byte-equal at every step. |
| **G4 mutants** | One per series: a copy of the G1 file with one element of that series' `DATA` moved by one ulp, and one with the group removed. One per C2-GLOB rule: a malformed copy. | G1's check fails on every value mutant and every group-removed mutant; the validator also refuses a removed required series (`kineticEnergy`, `momentum`, `maxSpeed`) or a partial contact set, and every C2-GLOB mutant, with its rule code. |
| **G5 units** | A deck with no `mpm units`; the same deck with `mpm units m N s -system N_m_s`. | The first prints the warning once per stage; the second writes `UNIT_SYSTEM = "N_m_s"` and no warning. |

*Amended before any run (2026-12-16):* G4 first said the validator refuses every
group-removed mutant. It cannot for `gridvelForce` or a whole contact set, whose presence
depends on the deck (gridvels, contact rows), not on anything in the file; G1's check catches
those removals instead.

G4's mutants are file-level, not source-level: the box shares one MSVC with other WPs, and a
rebuild per source mutant would cost seven full builds. A file mutant shows that G1 and the
validator can fail on each series, which is what a mutant is for here.

## 4. Coordination

- **Field names and layout:** with the apeGmsh viewer session (`viewer-mpm-gaps`), before code.
  Reader changes go through apeGmsh's T coordinator.
- **`STATE_` fields:** on #1333.
- **Decks:** the WP-308 decks gain `mpm units` (the validation session's change).

## 5. Review round 1 (Fable critic, 2026-12-16)

No blocking finding. Applied:
- **The matrix-free path opened its stage with no output 0 and never after `mpm reset`**
  (pre-existing, WP-298), so post-reset outputs landed in the epoch-0 stage. It now uses the
  condition the mode-F and mode-A paths use (`test_matrix_free_opens_output0_and_a_stage_per_epoch`).
- **The crash rule's series line** is executable: `committed_outputs` step 4b, and the kill tests
  check every series holds the counted outputs.
- **A contact row or gridvel added after the stage opened** was silently absent; `mpm output`
  now warns once per stage.
- **`writeOutput`** checks every size before its first append.
- **Tests:** a mutant for every C2-GLOB rule, two gridvels and the label fallback, G2 compares
  the committed positions byte for byte.
- **Docs:** 232a §2.2 / §2.3 point to §2.5a; stale citations here.

Not applied, with reasons:
- `nZeroNormal` and `nRefused` are 0 in every row of the G1 contact deck, so a swap of those two
  columns is not caught by G1. The index map is one line, read against interface §7, and a deck
  that triggers both would be a contact test of its own.
- `Ladruno_scripts/mpm_crash_tests/hdf5_crash_replay.py` still models a minor-2 stage with an
  empty `ON_DOMAIN`. The kill tests cover the real writer; updating the replay model is a
  follow-up.
- The validator does not tie the presence of `gridvelForce` or the contact series to
  `MODEL/PARTICLES@MODE`: mode decides only whether they *may* appear, not whether they must.
