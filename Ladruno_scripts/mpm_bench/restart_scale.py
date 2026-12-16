"""WP-301 (the brief's R row): mode-F database restart at ~10^5 particles. REPORTED, NOT GATED.

Measures, on WP-253's mode-F column (`models.column_commands`, `--mat dp` by default):
  * `save` wall time and the FileDatastore footprint it leaves (file count, bytes, the three
    largest files);
  * `restore` wall time in the same process (wipe + model + database + restore, shape 1) and in a
    fresh process (shape 2, the time of the `restore` call alone);
  * that the restored run steps on (one `mpm analyze` step after each restore) and that the
    particle count, positions and velocities agree with the saved run (sha256 of `particleData
    x` and `v` at the save and after each restore; not the stress: DruckerPrager's getStress
    reads the trial stress, which its recvSelf does not set before the next step).

    python3.12 Ladruno_scripts/mpm_bench/restart_scale.py                    # 2D, N ~ 1e5, dp
    python3.12 Ladruno_scripts/mpm_bench/restart_scale.py --dim 3 --N 100000 --mat elastic

`--pyd` defaults to `dist/bin` of this checkout (the opensees module); the database goes to a
temporary directory that is removed afterwards unless `--keep`. Prints one JSON line `RESTART ...`
and the same numbers as a small table. No build or other load should run while it times.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import struct
import subprocess
import sys
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))


def _digest(v):
    v = list(v) if isinstance(v, (list, tuple)) else [v]
    packed = struct.pack(f"<{len(v)}d", *v)
    return f"{len(v)}:{hashlib.sha256(packed).hexdigest()[:24]}"


def _xv(ops):
    return _digest(list(ops.mpm("particleData", "x")) + list(ops.mpm("particleData", "v")))


def _footprint(td):
    files = [p for p in Path(td).iterdir() if p.is_file()]
    big = sorted(files, key=lambda p: p.stat().st_size, reverse=True)[:3]
    return {"files": len(files), "bytes": sum(p.stat().st_size for p in files),
            "largest": [[p.name, p.stat().st_size] for p in big]}


def _import_ops(pyd_dir):
    sys.path.insert(0, str(pyd_dir))
    os.environ.setdefault("LADRUNO_OPENSEES_QUIET", "1")
    import opensees as ops
    return ops


def child_restore(args):
    """Shape 2: a fresh process restores the database and steps once."""
    ops = _import_ops(args.pyd)
    ops.model("basic", "-ndm", args.dim, "-ndf", args.dim)
    ops.database("File", args.db)
    t0 = time.perf_counter()
    ops.restore(args.tag)
    t_restore = time.perf_counter() - t0
    out = {"restore_s": t_restore, "n": int(ops.mpm("info", "numParticles")),
           "xv": _xv(ops)}
    dt = args.dt_factor * float(ops.mpm("criticalTimeStep"))
    t0 = time.perf_counter()
    ops.mpm("analyze", 1, dt)
    out["step_s"] = time.perf_counter() - t0
    print("CHILD " + json.dumps(out), flush=True)
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--dim", type=int, default=2, choices=(2, 3))
    ap.add_argument("--N", type=int, default=100000, help="nominal particle count")
    ap.add_argument("--mat", default="dp", choices=("elastic", "dp", "sanisand"))
    ap.add_argument("--basis", default="gimp")
    ap.add_argument("--steps", type=int, default=5, help="steps before the save")
    ap.add_argument("--pyd", default=str(REPO / "dist" / "bin"))
    ap.add_argument("--keep", action="store_true", help="keep the database directory")
    ap.add_argument("--child-restore", action="store_true", help=argparse.SUPPRESS)
    ap.add_argument("--db", help=argparse.SUPPRESS)
    ap.add_argument("--tag", type=int, default=0, help=argparse.SUPPRESS)
    ap.add_argument("--dt-factor", type=float, default=0.25, help=argparse.SUPPRESS)
    args = ap.parse_args(argv)
    if args.child_restore:
        return child_restore(args)

    import models as Mo
    ops = _import_ops(args.pyd)
    cmds, _meta = Mo.column_commands(args.dim, args.N, args.mat, args.basis)
    for c, a in cmds:
        getattr(ops, c)(*a)
    if args.mat in Mo.STAGED:
        ops.mpm("stage", Mo.MAT_TAG, 1)
    dt_factor = Mo.DT_FACTOR
    n = int(ops.mpm("info", "numParticles"))
    t0 = time.perf_counter()
    for _ in range(args.steps):
        ops.mpm("analyze", 1, dt_factor * float(ops.mpm("criticalTimeStep")))
    t_steps = time.perf_counter() - t0
    tag = args.steps
    rec = {"build": str(ops.ladrunoBuild()) if hasattr(ops, "ladrunoBuild") else "?",
           "dim": args.dim, "mat": args.mat, "basis": args.basis, "N": n,
           "steps_before_save": args.steps, "step_s": t_steps / max(args.steps, 1)}
    xv = _xv(ops)

    td = tempfile.mkdtemp(prefix="mpm_restart_scale_")
    try:
        db = os.path.join(td, "db")
        ops.database("File", db)
        t0 = time.perf_counter()
        ops.save(tag)
        rec["save_s"] = time.perf_counter() - t0
        ops.wipe()                         # closes the datastore's files before they are counted
        rec["footprint"] = _footprint(td)

        # shape 1: the same process
        t0 = time.perf_counter()
        ops.model("basic", "-ndm", args.dim, "-ndf", args.dim)
        ops.database("File", db)
        t1 = time.perf_counter()
        ops.restore(tag)
        t2 = time.perf_counter()
        rec["restore1_s"] = t2 - t1
        rec["restore1_with_setup_s"] = t2 - t0
        ok1 = (int(ops.mpm("info", "numParticles")) == n
               and _xv(ops) == xv)
        ops.mpm("analyze", 1, dt_factor * float(ops.mpm("criticalTimeStep")))
        rec["restore1_matches"] = ok1
        ops.wipe()

        # shape 2: a fresh process
        cmd = [sys.executable, str(Path(__file__).resolve()), "--child-restore", "--pyd", args.pyd,
               "--db", db, "--tag", str(tag), "--dim", str(args.dim),
               "--dt-factor", str(dt_factor)]
        t0 = time.perf_counter()
        r = subprocess.run(cmd, capture_output=True, text=True, stdin=subprocess.DEVNULL,
                           check=False)
        rec["restore2_process_s"] = time.perf_counter() - t0
        line = next((ln for ln in r.stdout.splitlines() if ln.startswith("CHILD ")), None)
        if r.returncode != 0 or line is None:
            rec["restore2_error"] = (r.stdout + r.stderr)[-2000:]
        else:
            c = json.loads(line[len("CHILD "):])
            rec["restore2_s"] = c["restore_s"]
            rec["restore2_matches"] = c["n"] == n and c["xv"] == xv
    finally:
        if args.keep:
            rec["db_dir"] = td
        else:
            shutil.rmtree(td, ignore_errors=True)

    print("RESTART " + json.dumps(rec), flush=True)
    fp = rec["footprint"]
    print(f"N {n}  dim {args.dim}  mat {args.mat}  build {rec['build']}")
    print(f"save      {rec['save_s']:.3f} s   files {fp['files']}   bytes {fp['bytes']:,}")
    print(f"restore 1 {rec['restore1_s']:.3f} s   (same process)   matches {rec['restore1_matches']}")
    if "restore2_s" in rec:
        print(f"restore 2 {rec['restore2_s']:.3f} s   (fresh process)  matches {rec['restore2_matches']}")
    else:
        print("restore 2 FAILED:\n" + rec["restore2_error"])
    print(f"one step  {rec['step_s']:.3f} s")
    return 0 if rec.get("restore1_matches") and rec.get("restore2_matches") else 1


if __name__ == "__main__":
    sys.exit(main())
