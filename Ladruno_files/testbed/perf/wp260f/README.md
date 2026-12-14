# WP-260f raw evidence (review-protocol §0 rule 1)

Windows, nmb, not quiet; nothing here is a timing claim (the `seconds` columns are operator wall clock).

| File | What | Binary (`ladrunoBuild`) | Provenance |
|---|---|---|---|
| `gate_a3c2d3bf5.txt` | determinism gate, `pytest -v` result lines (grep of PASSED/FAILED), 18 / 18 | `a3c2d3bf5` | original run, kept |
| `race_stress_a3c2d3bf5.json` | race stress, 9 decks x 10 at 8 threads, 0 mismatches. Its `d4` is the 2D refused (serial) deck; the three decks added after (d4_3d, d4dp, brick_sas, 0 / 30) were printed to the console only and that output was **not kept** | `a3c2d3bf5` | original run, kept |
| `mutation_stiff_static_diffstat.txt` | the mutant's `git diff --stat` (LadrunoBrick.h:293, LadrunoBrick.cpp:86: `stiff` a plain static) as the build log recorded it | mutant on `3d8cac4ae` | original build log head |
| `mutation_stiff_static_gate.txt` | gate on the mutant, `pytest -v` result lines (grep): 10 failed, 8 passed. The full failure tracebacks were **not kept** | mutant | original run, kept |
| `gate_3d8cac4ae.log` | determinism gate, full `pytest -v` output, 18 / 18 | `3d8cac4ae` | **regenerated** for this commit (the original final run kept only its summary line, `18 passed`) |
| `race_stress_3d8cac4ae.json`, `.log` | race stress, 11 decks x 10 at 8 threads, 0 / 110 | `3d8cac4ae` | **regenerated** for this commit (the original final run kept only `TOTAL mismatches: 0`) |
| `d1a_thread_snapshot_3d8cac4ae.txt` | process OS threads at OMP = MKL = 1 vs 8 (Pardiso and BandGeneral: the OpenMP pool) (`Ladruno_scripts/wp260f_threadcount.py`) | `3d8cac4ae` | **regenerated** (the original run was console only; same numbers: 4 vs 11) |

| `gate_8441d035b.log` | determinism gate after merging origin/ladruno (WP-279 lazy dual), full `pytest -v`, 18 / 18 | `8441d035b` | original run |
| `race_stress_8441d035b.json`, `.log` | race stress after the merge, 11 decks x 10 at 8 threads, 0 / 110 | `8441d035b` | original run |
| `wp279_tests_8441d035b.log` | WP-279's own tests on the merged build: `test_wp279_sanisand_lazy_dual_threads.py`, `test_wp279_sanisand_lazy_dual.py`, `test_wp279_sanisand_lazy_dual_cpp.py`, `test_ladruno_sanisand_kernel_cpp.py`, full `pytest -v`, 53 / 53 | `8441d035b` | original run |

The `3d8cac4ae` files predate the merge of origin/ladruno at `ec0b6b700`; the `8441d035b` files
are the current build (5-target `build.bat`, `ladrunoBuild` = `8441d035b` on OpenSees.exe and
opensees.pyd). Later commits that touch no SRC file leave that binary the code at HEAD.

The d1a thread snapshot (4 vs 11 threads) shows the same 11 with `system BandGeneral`: the extra
threads are the OpenMP pool's workers, not PARDISO-specific.

## Timing and the serial-cost fix (2026-12-11)

Timed on one exclusive cluster node, the same CPU as the #1158 baseline table, with no other load (external load ≤ 0.16% during every run). Harness: `run_profiles.py` from #1158 at `d9828b215` (`--full`, 3 reps, median, `--max-load 10.0`), plus a profiler-off runner for d1a. Paths in the records are replaced by `<campaign>` / `<cluster-build-root>` / `<job-tmp>`.

| Job | Before → after | What it showed |
|---|---|---|
| 15274 (`timing/job15274_summary.md`) | `32851315c` → `50d9314d9` | 2.2–2.6× at 8T on d1a and d1b, 1.00× on d5 (4 elements). **A serial cost: d1b 0.95–0.96× at 1T.** The phase trees put it in the brick's `elem.tangent` (+61%) and `elem.residual` (+25%). |
| 15304 (`timing/job15304_summary.md`) | `85479c9fa` → `d4f845ecc` | After fix 1, d1b is 1.00–1.01× at 1T. d1a with the profiler off is still 0.987×, located in `brick.inertia` (+73%). |
| 15307 (`timing/job15307_*`) | `85479c9fa` → `8de09c23a` | **After fix 2, every 1T row is ≥ 0.99×** (d1a profiler-off 1.00×). At 8T: d1a 2.18× / 2.28× (S / L), 7.05× / 6.48× with the profiler off; d1b 2.33× / 2.66×; d5 1.00×. |

- **The cause:** 260f made the brick's scratch `thread_local`. Every use of a dynamically initialised `thread_local` goes through its init guard and a TLS lookup. The B-bar assembly's J×K loop and the inertia loop used that scratch on every pass.
- **The fix:** `d4f845ecc` covers `formResidAndTangent` and `computeBbar`; `8de09c23a` covers `formInertiaTerms`. It also aliased `res` in `getResistingForceIncInertia`; the `rayleigh` lint rule (#562) forbids a reference there, so the next commit restores that function's original lines. The timed binary is `8de09c23a`. For d1a the difference is two accesses per call (Newmark, no Rayleigh damping), so the timing is unaffected. Plain arrays move to the stack, since they are written in full before they are read. The `Matrix`/`Vector` scratch is reached through references bound once per call.
- `85479c9fa` is this branch's merge base after the `ladruno` merge, so the gain is 260f's alone.

| File | What | Binary |
|---|---|---|
| `bitcheck_8de09c23a.txt`, `bitcheck.py` | Every node displacement and element force, hashed as `float.hex`, on d1a, d1b and d3c (smoke size) at 1T and 4T: `8de09c23a` vs `fceb7a04c` (pre-fix). 6 / 6 identical. | `8de09c23a`, `fceb7a04c` |
| `tests_8de09c23a.log` | `test_wp260f_element_threads`, every `test_ladrunoBrick_*`, `test_wp192`, `test_wp107`, and the WP-253/258/259 thread suites: 315 passed. `PYTHONPATH=dist\bin` is set, so the subprocess tests import this build. | `8de09c23a` |
| `race_stress_8de09c23a.log` | race stress, 8 threads × 10 repeats, 0 mismatches | `8de09c23a` |
