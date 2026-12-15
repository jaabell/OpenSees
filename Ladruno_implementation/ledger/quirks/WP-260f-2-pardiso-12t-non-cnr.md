---
wp: WP-260f
title: "Default multi-threaded MKL PARDISO (without -deterministic) is non-CNR across runs on 3D DP"
date: 2026-12-14
---
### Default multi-threaded MKL PARDISO (without `-deterministic`) is non-CNR across runs on 3D DP (WP-260f2 / R7-D)

- **Symptom.** On `esmeralda` at `12T` with default `system Pardiso` (no `-deterministic`), back-to-back identical 3D `DruckerPrager` Mode-A runs produced distinct particle-state SHA-256 hashes (`0bbaddc626f9` vs `646149ef02ab` on `12×12×6`, and threaded vs `no_tan` on `12×12×6`–`20×20×10`), while `LadrunoHS` remained identical (`56c5dc657a8b`).
- **Why.** Intel oneMKL PARDISO's default parallel factorization/solve (`iparm[34]`/`mkl_cbwr` off) uses non-deterministic thread reduction order; small rounding differences in `dx` can cross a Drucker-Prager return-map yield boundary.
- **Workaround.** Every 0-ULP multi-threaded PARDISO gate MUST use `system("Pardiso", "-deterministic")` (WP-132 CNR mode) together with exact CSR `A[]` `memcmp`, reserving default `system("Pardiso")` for apples-to-apples timing comparisons against un-CNR baselines.
