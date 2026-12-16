---
wp: WP-260f
title: "Small dense solves differ in the last bit between a serial run and a threaded element loop (MKL dgesv)"
date: 2026-12-08
---
### A threaded element loop is not bit-identical to 1 thread although no element races — MKL's dgesv takes a different path inside the region (WP-260f)

- **Symptom.** LadrunoForceBeamColumn3d `-monolithic` (WP-255's ~36-unknown block Newton,
  `Matrix::Solve` → MKL `dgesv`) gave load factors that differ from the 1-thread run in the
  last bit at 2 / 4 / 8 threads (all threaded runs equal to each other). Reproduced with stock
  `FiberSection3d` + `Hysteretic`, so no fibre class is involved; the non-monolithic element is
  bit-identical. `LADRUNO_THREADS_LOOPS=1` (update loop only) reproduces it, 2 / 4 / 8 do not.
- **Why.** In the serial run the element's solve runs at top level, where MKL (default thread
  count) may take its multithreaded LU path; inside a WP-192 region it runs MKL's sequential
  path. Same matrix, different summation order. With `MKL_NUM_THREADS=1` the serial and threaded
  runs are bit-identical.
- **Workaround / status.** Determinism gates of threaded element loops pin MKL to one thread
  (`tests/test_wp260f_element_threads.py`). A production run with MKL threads > 1 and an element
  that solves dense systems of this size is reproducible at a fixed thread count, but its 1-thread
  and N-thread results may differ in the last bits. Not changed (MKL / `Matrix.cpp` policy).
