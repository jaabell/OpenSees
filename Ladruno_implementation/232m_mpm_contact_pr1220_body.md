# WP-232m — MPM multi-body frictional contact (multi-velocity grid, mode F)

Program #1075, phase 7 (ADR 232 §9; §3 S7). Branch `wp/232m-mpm-contact`, cut from `ladruno` at
`0e34e092a`, last merged with `ladruno` at `0cbbe640a` (WP-298) in `f7b45b4c5`.

## Scope

- `mpm contact <A> <B> -mu <μ>` / `mpm contact -clear`: frictional rows between bodies.
- With at least one row, `Engine::advance` dispatches to the multi-velocity step
  (`SRC/domain/pattern/ladrunoMPM/LadrunoMPMContact.h`). With none, the existing serial and
  threaded steps run unchanged, bit for bit.
- Mode F (explicit) only. 2D plane strain and 3D. Bases `linear`, `gimp`, `bspline2`, `bspline3`.
- `mpm debug contact [rows | nodes | grid | record on|off]`: 16 tallies, the pair-node dump
  (`13 + 9·nd` per record) and the field-node dump (`3 + 5·nd`).
- The contact spec is `tests/mpm_contact_interface.md`. It was frozen at `9534c9769`, then
  amended twice: Amendment 1 at `44f6b5933` and Amendment 2 at `60b8a0ef7`.
- 232m-V's numpy oracle implements that spec, and never reads the C++.

## Decisions (brief K1–K10, as amended)

| | Decision |
|---|---|
| K1 | Mode F only. Mode A, route S and WP-298's matrix-free driver refuse a row at the first `mpm analyze`: implicit contact is phase 8's seam. |
| K2 | Opt-in. With no row, the existing path runs bit for bit. A body named in a row gets its own field; every other body shares the common field. |
| K3 | Per-field P2G, folds and grid update. At a pair node, the Coulomb correction is applied in impulse form on the reduced mass. It conserves momentum and is symmetric under a label swap. |
| K3′ | Local damping acts on each field's net force after contact. |
| K3a | The conditions (`fix`, `wall`, `gridvel`) are applied again after the correction, in both projections. |
| K4′ | The normal is the larger mass gradient, out of A into B. An exact tie uses the normalized difference; a zero vector takes no correction and is counted. |
| K4″ (Am. 2) | The components a `fix` holds at the node are zeroed in both gradients before the normal is formed. |
| K5′ (Am. 1) | A node is corrected only if it approaches (strict) **and** the particle extents meet: `d = s_B − s_A ≤ 0` at `t_n`. The second projection reuses that gap verdict. |
| K6 / K6a | A node with three or more active fields, or two active fields with no row between them, is refused. The message names the node, the bodies and the step; nothing changes. |
| K7 | One gather over the node-to-entry transpose, filtered by field. Pair lists, tallies and dumps are serial, so 1, 2, 4 and 8 threads give the same bits. |
| K8 | Every field runs the same image folds, mass cutoff and conditions. |
| K9 | Tallies: Jn, Jt, and W = ½ m_r (v_rn² + red (2t − red)) (Q4). W is reported, not gated. |
| K10 | No Contract 2 change. No restart with contact (Q5): mode F refuses a save, and mode A refuses a row. `MPM_PACK_VERSION` stays 5. |

**Round-1 rulings** (`a5eaf5834`): Q1 `bspline3` admitted; Q2 K6a; Q3 K3a; Q4 the W formula;
Q5 C9 replaced by C9′; Q6 the mass-gradient convention; K4′ and K3′ as listed; C4's set-up fixed;
C5 redesigned before any engine number.

**Amendment 1 (K5′, extent gap test).**
- **Why:** pair nodes engaged 0.6–1.5 h before the surfaces met in C5, and 2.3–3.0 h early along C3's 45° line.
- **Formula:** l_p = Σ|n_a|·lp_pa; d = min over B of (x·n − l_p) minus max over A of (x·n + l_p).
- **Images:** ghost entries are reflected about the face. **Tally:** a 16th value, `nGapOpen`. **Dump:** `d` is the last column of the pair record.

**Amendment 2 (K4″).** On a `fix xmin x` symmetry plane, the K4′ normal was almost horizontal
and `v_rn ≈ 0`, so the plane's nodes were never corrected; the bodies overlapped there by 0.14 h.

**Gate rulings after a miss** (orchestrator's, each frozen before the rerun that uses it; recorded in the brief and the ADR's "Amendment (232m, 2026-12-14)"):
- **C3** (2026-12-04, `318832c94`): the registered clause "contact's restitution exceeds single-field's" **missed** (contact e 0.886 / 0.899, single-field 0.944 / 0.929 at R/8, R/16); its premise was wrong (single-field MPM is no reference for e). The strict xfail is replaced by: Separation with no bonding
  (v_rel changes sign, no correction in the last 10 % of steps, the extents end apart); e converges,
  |e16 − e8| ≤ 0.5 |e8 − e4|; and an energy **guard** |E_end/E0 − 1| ≤ 0.05. Separation and the
  guard are gated at R/8 and R/16; R/4 is reported. The guard was set
  after the oracle's +2.7 % was seen, and is labelled so. The energy growth itself is #1224.
- **C5, K-C5s** (2026-12-05, `0016efe94`): after `steps`, the run continues in 1000-step blocks until
  |ΔP/Pt| < 0.002 over a block **and** the cylinder's mass-weighted |v_cm,y| < 1e-3 m/s, capped at
  3 × steps; an unsettled run fails. The P 0.938 that had missed the band was a run read while the
  cylinder was still sinking at 0.0136 m/s.

## Gates (pre-registered; bands never widened)

| Row | Gate | Result |
|---|---|---|
| C0 | Oracle match, rel 1e-12: the 2×2 patch and two blocks closing on a 6×6 grid, μ 0 and 0.3 | Pass. 232m-V refilled the oracle for K5′ and K4″ |
| C1 | Off is bit-identical: the MPM suite, T10's 24 single-phase cases bit for bit on Windows, 1/2/4/8 threads | MPM suite green in Zone-A 49217064916 (merge head `f7b45b4c5`; T10 within rel 1e-8 on GCC). Windows (MSVC, nmb, build `be7ab88e3`, exe and module stamps verified): T10's 24 cases **bit for bit** against `cfe478254`; the contact test files 86/86 |
| C2 | Two-disc impact, μ 0: momentum rel 1e-13 every step; label swap rel 1e-13 | Pass |
| C3 | Registered: separation; interpenetration ≤ 0.5 h; contact e > single-field e. Replacement (after the miss): separation without bonding; e converges; energy guard | **Registered restitution clause: MISS** (above). Separation, interpenetration and the replacement gates pass, 6/6 (esmeralda job 12519): e 0.775 / 0.886 / 0.899 at R/4, R/8, R/16 (\|e16 − e8\| 0.013 ≤ 0.056); E_end/E0 1.009 / 1.027 at R/8, R/16 (guard ±0.05; R/4's 0.949 is reported, not gated); last corrections at steps 2622 and 2684 of 3000 (R/16 clears the last 10 % by 16 steps) |
| C4 | Frictional slide on a deformable slab: μ 0.3 within 0.03 of 0.97678 m; μ 0.7 slide ≤ 0.01 m | Pass |
| C5 | Hertz: a and p0 within 0.10 at a/16, converging from a/8; equilibrium within 0.02 of P, settled (K-C5s, ruled after the miss; band unchanged) | Pass (esmeralda job 12532, `2b845a566`; `LadrunoMPMContact.h` unchanged since, and the WP-298 merge adds only the matrix-free path). a/8: P 0.992, a 1.030, p0 0.957, settled at 9375. a/16: P **0.989**, a 1.010, p0 0.990, settled at 32 750 (cap 56 250). Bonded control, reported: P 2.30, a 1.41, p0 1.59 |
| C6 | 3D cube on a free block, μ 0.3: momentum rel 1e-13, interpenetration ≤ 0.5 h, threads | Pass |
| C7 | 1/2/4/8 threads bit-identical: C2, C4, C6, shuffled particles, `bspline3` C2 | Pass |
| C8 | Refusals: mode A, route S, matrix-free, unknown body, self-pair, μ < 0, K6, both K6a cases | Pass. "Body has no particle" cannot be reached from the command set; it stays as a guard |
| C9′ | The mode-A restart tests unchanged; a row is refused at mode A's (and matrix-free's) first `mpm analyze` | Pass |
| C10 | Three mutants turn C0 red; MPM ZERO/SCALE not lowered | Pass (esmeralda job 12516, mutants built from `2b845a566`, C0 baseline 56/56): NOAPPROACH 16/56, NORMALFLIP 28/56, NOFRICTION 24/56; C0 has 28 engine-vs-oracle tests, so 12 (NOAPPROACH) and 4 (NOFRICTION) engine tests survive, and none for NORMALFLIP. No C0 case has a non-approaching node with the gap closed. Floors ratcheted to 0.28 / 0.49 / 0.42 |
| C11 | `regress.py`: no row slower than max(10 %, 2 × spread); contact overhead per particle-step, reported | Pass (esmeralda job 16373, node14, one job; baseline `87ede8fac`, check `2b845a566`): +2.1 %, −1.5 %, +0.4 %, +0.8 %, A row −4.1 %. Overhead ×1.22 / ×1.20 (C4, 1 / 8 threads), ×1.11 / ×1.06 (C6) |
| R | K5 distance, W against KE, FE Hertz reference | **Superseded, not re-measured with K5′.** Measured before the gap check, on `32b1d5cd3`: K5 3.03 h at R/4; W_cum/KE0 0.31 / 0.55 / 0.94 at R/4, R/8, R/16. FE reference in `c94085ddc` |

**C11 moved to esmeralda** (owner, 2026-12-05). The committed `baseline_nmb.json` stays nmb's;
the esmeralda baseline is new: `Ladruno_scripts/mpm_bench/esmeralda/baseline_esmeralda.json`.
esmeralda's build has no PARDISO, so its mode-A row runs on UmfPack
(`LADRUNO_MPM_BENCH_SOLVER_A`); the baseline records `solver_A`, and `regress.py` refuses
to compare across solvers.

## Changes made while merging and running the gates

- **Merge with WP-298** (`f7b45b4c5`): `analyzeMatrixFree` skips `admitAnalysis`, so a contact
  row under `mode implicit -matrixFree` would have run and been ignored. It now gives the
  mode-F-only refusal. `test_matrix_free_refuses_a_row` is the orchestrator's, not 232m-C's.
- **`--exclusive` with `--mem-per-cpu`** (`b09e396e0`): the job then asks for 32 × 2G = 64G on
  58 GB nodes and never starts (C11 waited 8 days). `wp253_bench.sbatch` fixed, quirk-lint rule
  `sbatch-exclusive-mem`, ledger quirk.

## Open items

- **#1224**: e and E grow with refinement under contact (C3's energy reaches +2.7 % at R/16).
- **#1221**: the follow-up; scoping is posted and waits on the owner's D1–D5.
- Ledger quirks: `WP-232m-esmeralda-compute-nodes-lack-login-node-libs` (guide §10) and
  `WP-232m-esmeralda-exclusive-with-mem-per-cpu-never-starts`.

## Files

- **Engine:** `SRC/domain/pattern/ladrunoMPM/LadrunoMPMContact.h` (new); `LadrunoMPMCore.h`,
  `LadrunoMPMPattern.cpp`, `OPS_LadrunoMPM.cpp`, `LadrunoMPMImplicit.cpp`,
  `LadrunoMPMTwoPhase.cpp`, `CMakeLists.txt` in the same directory; `SRC/Ladruno_mutation.h`.
- **Vanilla rows:** `CMakeLists.txt`, `SRC/interpreter/OpenSeesOutputCommands.cpp`,
  `SRC/tcl/commands.cpp`, plus the banner regeneration in `tclMain.cpp` and `PythonModule.cpp`.
- **Tests:** `tests/mpm_contact_interface.md`; `tests/test_ladruno_mpm_contact_engine.py`,
  `tests/test_ladruno_mpm_contact_gates.py` (232m-C); the oracle, C0, C3, C4, C5 and FE-reference
  files (232m-V).
- **Tooling:** `Ladruno_scripts/mutation_gate.py`; `Ladruno_scripts/mpm_bench/{models.py,regress.py,esmeralda/}`;
  `ci/check_quirk_patterns.py` + `ci/test_quirk_sbatch_exclusive_mem.py`.
- **Docs and ledger:** `Ladruno_implementation/232_ladruno_mpm_guide.md`; the ledger fragments
  (implementations, vanilla, two quirks); `Ladruno_internal/02_esmeralda_linux_build_guide.md` §10.

🤖 Generated with [Claude Code](https://claude.com/claude-code)
