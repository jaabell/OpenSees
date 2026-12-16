"""Self-test for quirk-lint rule `sbatch-exclusive-mem` (WP-232m) in ci/check_quirk_patterns.py.

One file per rule (WP-162). Run: pytest -q ci/test_quirk_sbatch_exclusive_mem.py
"""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _quirk_testkit as kit  # noqa: E402
import check_quirk_patterns as cq  # noqa: E402


def _run(tmp_path, body, name="Ladruno_scripts/x/job.sbatch"):
    root = kit.tree(tmp_path, {name: body})
    return cq.check_sbatch_exclusive_mem(root, kit.rel(root))


# the WP-253 bench header before WP-232m: C11 job 12543 and bench 10272 pended on Resources for weeks
OLD_BENCH = """#!/bin/bash
#   sbatch --exclude=node1,node2,node12,node13 --mem-per-cpu=2G --exclusive \\
#          Ladruno_scripts/mpm_bench/esmeralda/wp253_bench.sbatch <CLONE> <PYD> <EXE> <OUT> [SET]
#SBATCH --cpus-per-task=24
#SBATCH --exclusive
#SBATCH --mem-per-cpu=2G   # 24 x 2G = 48G < the 58 GB nodes
run() {
  srun --exclude=node1,node2,node12,node13 --mem-per-cpu=${SLURM_MEM_PER_CPU:-2048}M --exclusive \\
       --cpus-per-task=24 python3.12 bench.py
}
"""


def test_flags_the_old_bench_three_times(tmp_path):
    out = _run(tmp_path, OLD_BENCH)
    lines = sorted(int(f.split(":")[1]) for f in out)
    assert lines == [2, 6, 8], out                  # usage comment, #SBATCH pair, srun
    assert all(f.startswith("sbatch-exclusive-mem Ladruno_scripts/x/job.sbatch:") for f in out), out


@pytest.mark.parametrize("body", [
    "#SBATCH --exclusive\n#SBATCH --mem=50G\n",                          # per-node request
    "#SBATCH --cpus-per-task=8\n#SBATCH --mem-per-cpu=2G\n",              # not exclusive
    "srun --exclusive --mem=0 --cpus-per-task=24 python x.py\n",
    "echo --exclusive --mem-per-cpu\n",                                  # not an sbatch/srun command
])
def test_passes_safe_requests(tmp_path, body):
    assert _run(tmp_path, body) == []


def test_reads_shell_scripts_too(tmp_path):
    out = _run(tmp_path, "sbatch --exclusive --mem-per-cpu=2G job.sbatch\n", name="tools/submit.sh")
    assert len(out) == 1 and out[0].startswith("sbatch-exclusive-mem tools/submit.sh:1"), out


def test_skips_build_trees(tmp_path):
    assert _run(tmp_path, OLD_BENCH, name="build/Release/job.sbatch") == []


def test_the_tree_is_clean():
    root = Path(__file__).resolve().parent.parent
    assert cq.check_sbatch_exclusive_mem(root, kit.rel(root)) == []
