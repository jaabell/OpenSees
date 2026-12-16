---
wp: WP-282
title: "tests/ladruno_hs_kernel_check.cpp is also compiled against the pre-WP-268 LadrunoHSKernel.h by the WP-268 bit-identity lane"
pr: "#1237"
date: 2026-12-09
status: "open (rule; first instance handled in WP-282 G22)"
---
### A new check in `ladruno_hs_kernel_check.cpp` fails `test_double_path_bit_identical_to_pre_wp268`
- **Symptom:** WP-282 (G22) added a finalize check to `tests/ladruno_hs_kernel_check.cpp` (a c = -1
  copy must fail finalize, exit 20). `test_ladruno_hs_kernel_cpp.py` passed, but
  `test_ladruno_hs_dual_cpp.py::test_double_path_bit_identical_to_pre_wp268[ladruno_hs_kernel_check.cpp]`
  failed: its `old.exe` exited 20 (`FAIL [mc]: finalize accepted c = -1`).
- **Why:** the WP-268 lane compiles `ladruno_hs_kernel_check.cpp` (and `ladruno_hs_bitid_dump.cpp`)
  twice, against `git show abdcf1026:SRC/material/nD/LadrunoHSKernel.h` and against the current
  header, and requires both to exit 0 with byte-identical stdout. Any check that tests behaviour the
  old header does not have fails the old build at run time; a check that uses a new field or function
  (an `HSParams` flag, a new kernel primitive) fails it at compile time.
- **Fix used (G22):** guard the new block with `#ifndef LADRUNO_HS_CHECK_PRE_WP268_KERNEL`; the lane's
  old build passes `-DLADRUNO_HS_CHECK_PRE_WP268_KERNEL` (`_build_run(..., defines=...)`). The block
  must print nothing to stdout, so the lane's comparison is unchanged; the normal build (and the new
  build of the lane) still runs it. Break-the-gate: with the kernel's `c >= 0` check removed, both
  `test_ladruno_hs_kernel_cpp.py` and the lane's new build fail with exit 20.
- **Rule:** every later admissibility or feature check in `ladruno_hs_kernel_check.cpp` (WP-282 G03
  exit 21, G06 exits 22-23) goes inside the same `#ifndef` and writes only to stderr; the stdout of
  the double path stays the lane's comparison.
