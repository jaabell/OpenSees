---
wp: WP-272
title: "A g++ gate that links SRC/matrix/Matrix.cpp needs LAPACK under BOTH spellings: DGESV on Windows, dgesv_ elsewhere"
date: 2026-11-29
status: "fixed-by WP-272"
---
### A standalone g++ check links on MinGW and fails on Zone-A (Ubuntu) with `undefined reference to dgetrf_ / dgetri_ / dgesv_`
- **Bites:** a kernel check that compiles the real `SRC/matrix/Matrix.cpp` (or vanilla
  code that calls LAPACK, e.g. ManzariDafalias' `ladrunoInvertLocal`) and provides
  test-local LAPACK stand-ins under the Windows names only.
- **Why:** `Matrix.cpp:362-392` and `ManzariDafalias.cpp`'s `ladrunoInvertLocal`
  declare `DGESV`/`DGETRF`/`DGETRI` under `#ifdef _WIN32` and the Fortran
  `dgesv_`/`dgetrf_`/`dgetri_` otherwise. MinGW defines `_WIN32`, so a gate built
  and passed on the dev box never referenced the lowercase names (WP-272:
  `tests/test_ladruno_sanisand_kernel_cpp.py`, Zone-A run 46312226551, 10 errors).
- **Fix:** define the stand-ins under both spellings (`#ifndef _WIN32` block in
  `tests/ladruno_sanisand_kernel_check.cpp`); no LAPACK is linked on either platform,
  so the check is identical on both.
