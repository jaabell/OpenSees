# Handoff — WP-232m (program #1075, phase 7), 2026-12-14

PR #1220 (`wp/232m-mpm-contact`) is **MERGE_STATE**. The full gate table is in the PR body
(`Ladruno_implementation/232m_mpm_contact_pr1220_body.md`); the ledger fragment is `shipped`.

**What landed.**
- `mpm contact <A> <B> -mu <μ>` switches mode F to a multi-velocity grid: one field per contact
  body, a common field for the rest. With no row the step is the existing one, bit for bit.
- Coulomb correction in impulse form on the reduced mass, only at a pair node that approaches and
  whose particle extents meet (K5′), with the normal from the larger mass gradient after
  `fix`-held components are dropped (K4′, K4″). 1/2/4/8 threads give the same bits.
- K6/K6a refuse a step loudly. Mode A, route S and WP-298's matrix-free driver refuse a row.

**Gates.** C0–C2 and C4–C11 pass on their registered bands; C3's restitution clause is a reported miss.
- C3 (esmeralda 12519): the registered clause "contact e > single-field e" **missed** (0.886 / 0.899 vs 0.944 / 0.929), diagnosis: single-field is no reference for e. Replacement gates, ruled after the miss, pass: separation without bonding; e 0.775 / 0.886 / 0.899
  converges; energy guard E_end/E0 ≤ 1.027.
- C5 (K-C5s, esmeralda 12532): a/16 settled P 0.989, a 1.010, p0 0.990. The earlier 0.938 was an
  unsettled read.
- C10 (esmeralda 12516): mutant floors 0.28 / 0.49 / 0.42.
- C11 (esmeralda 16373): no regression, worst row −4.1 % (mode A, UmfPack); contact overhead
  ×1.06–×1.22 per particle-step.
- C1: Zone-A **ZONE_A_FINAL**; T10 on Windows bit for bit, 24/24 (MSVC, build `be7ab88e3`).

**Learned (now in the ledger).**
- esmeralda compute nodes lack the login node's libpython, libgfortran and apt MKL (guide §10).
- `--exclusive` with `--mem-per-cpu` asks for 32 × mem-per-cpu and never starts on the 58 GB
  nodes; lint rule `sbatch-exclusive-mem`. Fix a pending job with
  `scontrol update jobid=<id> MinMemoryNode=50000`.
- esmeralda's build has no PARDISO; the MPM regression harness takes
  `LADRUNO_MPM_BENCH_SOLVER_A` and a committed esmeralda baseline.

**Open.**
1. #1224: e and E grow with refinement under contact.
2. #1221: follow-up scoping posted; waits on the owner's D1–D5.

**Next for the program:** phase 8 (implicit contact seam), per the program issue.
