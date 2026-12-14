---
wp: WP-232m
title: "An esmeralda job that asks for --exclusive with --mem-per-cpu never starts: exclusive takes all 32 CPUs, so it asks for 64 GB on 58 GB nodes"
pr: "#1220"
date: 2026-12-14
---
### An esmeralda job that asks for --exclusive with --mem-per-cpu never starts: exclusive takes all 32 CPUs, so it asks for 64 GB on 58 GB nodes
- **Bites:** WP-232m's C11 (job 12543) and the WP-253 bench (job 10272). `--cpus-per-task=24 --exclusive --mem-per-cpu=2G` reads as 24 × 2G = 48G, and the bench header said so. But `--exclusive` hands the job every CPU on the node (32 with hyperthreads), and the memory request scales with the allocated CPUs: 32 × 2G = 64G, against 58 000 MB nodes. Slurm keeps the job `PENDING (Resources)`, plans it onto `plnd` nodes and keeps re-estimating its start, while nodes in `new` sit idle. `sbatch --test-only` still gives a start time, and pinning the job to an idle node does not help. C11 waited 8 days and the bench three weeks before anyone looked.
- **Rule:** with `--exclusive`, ask for memory per node: `--mem=50G` on the sbatch, and `--mem=0` on an `srun` inside the allocation. Never `--mem-per-cpu`.
- **Workaround/status:** a pending job is fixed in place with `scontrol update jobid=<id> MinMemoryNode=50000`. Job 12543 started on node3 within seconds. `Ladruno_scripts/mpm_bench/esmeralda/wp253_bench.sbatch` is fixed. The quirk-lint rule `sbatch-exclusive-mem` (`ci/test_quirk_sbatch_exclusive_mem.py`) fails any `*.sbatch` / `*.sh` that pairs the two flags in its `#SBATCH` lines or on one `sbatch`/`srun` command, comments included, because a usage line in a header gets copied. *2026-12-14.*
