---
wp: WP-272
title: "ManzariDafalias JacoType (0 FD / 1 analytic) is INERT: the live CPPM Newton never reads it, and NewtonSol's analytic Jacobian is 2-31 % off the exact Newton step off the triaxial axis"
date: 2026-11-29
status: "open"
---
### `JacoType 0` (finite-difference local Jacobian) changes nothing on `ManzariDafalias` / `LadrunoSANISAND`, and the Jacobian the CPPM really uses is wrong off the triaxial axis
- **Bites:** a deck (or a work-package brief) that sets `JacoType 0` to get an FD
  local Jacobian for `IntScheme 2`, or reads the local-Newton behaviour as that of
  `GetJacobian` (`JacoType 1`). Neither runs.
- **Why (verified on `abdcf1026`, `UWmaterials/ManzariDafalias.cpp`):** `mJacoType`
  is read ONLY in `NewtonIter` (`switch (mJacoType)`, `:3434`, choosing
  `GetJacobian` or `GetFDMJacobian`), and `NewtonIter` has NO caller;
  `BackwardEuler_CPPM` calls `NewtonIter2`, which converges `NewtonRes` with steps
  from `NewtonSol`'s own hand-condensed analytic Jacobian. `GetJacobian`,
  `GetFDMJacobian`, `GetResidual` and `NewtonIter3` are dead code too. `NewtonSol`'s
  Jacobian also drops the void-ratio terms, uses `fabs((alpha - alpha_in):n)` and
  zeroes `dGamma` when that dot is below 1e-10 (`:3786-3793`).
- **Measured (WP-272, `tests/test_ladruno_sanisand_kernel_cpp.py::test_cppm_report`,
  `NewtonSol`'s step vs the exact `-J^-1 R` with J by `Dual<19>`, at a mid-way
  iterate):** exact to 1e-12 on a drained triaxial path (axisymmetric), but 2-31 %
  off (median 14 %) on random 3D increments and 2-4 % on undrained cyclic shear,
  where the local Newton then needs up to 17 iterations. The CPPM's TanType-2
  tangent (+CSigma) is 1e-4 off the FD of a tightly converged return on the
  triaxial path but up to 10 % off on cyclic shear; the implicit-function tangent at
  the root is <= 8e-6 off on all of them.
- **Workaround/status (WP-272):** `-dualTangent on` with `IntScheme 2` hands out the
  implicit-function tangent at the converged root (tighten `TolR`: at the default
  1e-7 the executed return stops short of the root and neither tangent is within
  ~4e-3 of its FD). Replacing NewtonSol's Jacobian inside the local Newton needs
  `BackwardEuler_CPPM` / `NewtonIter2` / `NewtonSol` extracted (vanilla code; not
  done in WP-272).
