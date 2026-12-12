---
wp: WP-272
title: "ManzariDafalias.cpp #defines fmax/fmin as std::max/std::min on Windows: a transcription must make the same choice"
date: 2026-11-29
status: "open"
---
### A bit-identical transcription of `ManzariDafalias::ModifiedEuler` differs on Windows only: `fmax` there is `std::max`
- **Bites:** anyone extracting or porting the ManzariDafalias integrators
  (`ModifiedEuler`'s step-size controller: `dT = fmax(q*dT, dT_min)`,
  `q = fmax(0.8*sqrt(TolE/err), 0.5)`, `dT = fmin(dT, 1 - T)`) and calling C99
  `fmax`/`fmin`. On Linux the vanilla file calls C99 `fmax`; on Windows it does not.
- **Why:** `SRC/material/nD/UWmaterials/ManzariDafalias.cpp:36-40`:
  `#if defined(_WIN32) || defined(_WIN64)` / `#define fmax std::max` /
  `#define fmin std::min`. `std::max(a, b)` is `(a < b) ? b : a`: it returns the
  FIRST operand when either is NaN (C99 `fmax` returns the other one) and on a
  tie (the sign of zero). On a NaN error estimate the two controllers diverge
  (`dT` becomes NaN under `std::max`, `dT_min` under C99).
- **Workaround/status (WP-272):** `LadrunoSANISANDKernel.h` spells them `kmax` /
  `kmin` with the same `#if`, so the kernel matches the vanilla code on each
  platform; the g++ bit-identity check compiles the vanilla `#if` block verbatim
  (MinGW defines `_WIN32`, so it exercises the Windows branch, which is what the
  MSVC production build runs).
