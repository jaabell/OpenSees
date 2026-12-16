"""Regenerate the 2D Mode-F portal collapse golden trajectory snapshot.

Writes ``tests/golden/aem2d_portal_collapse.npz`` together with a build-metadata
sidecar ``tests/golden/aem2d_portal_collapse.json`` recording platform, compiler
and CMake build flags (since 23,861 explicit velocity-Verlet steps compared at
1e-10 depend on FMA / MSVC / AVX2 contraction settings).

Usage:
    LADRUNO_OPENSEES_QUIET=1 python aem_prototypes/regenerate_golden_2d.py
"""
from __future__ import annotations

import json
import os
import platform
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
DIST_BIN = REPO_ROOT / "dist" / "bin"
if str(DIST_BIN) not in sys.path:
    sys.path.insert(0, str(DIST_BIN))

os.environ.setdefault("LADRUNO_OPENSEES_QUIET", "1")
import opensees as ops  # noqa: E402


def _read_build_metadata() -> dict[str, str]:
    meta: dict[str, str] = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "platform": platform.platform(),
        "python": platform.python_version(),
    }
    try:
        sha = subprocess.check_output(
            ["git", "rev-parse", "--short", "HEAD"],
            cwd=REPO_ROOT,
            text=True,
        ).strip()
        dirty = subprocess.check_output(
            ["git", "status", "--porcelain", "--untracked-files=no"],
            cwd=REPO_ROOT,
            text=True,
        ).strip()
        meta["git_commit"] = f"{sha}-dirty" if dirty else sha
    except Exception:
        meta["git_commit"] = "unknown"

    cmake_cache = REPO_ROOT / "build" / "build" / "Release" / "CMakeCache.txt"
    if cmake_cache.exists():
        wanted = (
            "CMAKE_CXX_COMPILER:FILEPATH=",
            "CMAKE_CXX_COMPILER_ID:STRING=",
            "CMAKE_CXX_COMPILER_VERSION:STRING=",
            "CMAKE_CXX_FLAGS:STRING=",
            "CMAKE_CXX_FLAGS_RELEASE:STRING=",
            "CMAKE_GENERATOR:INTERNAL=",
        )
        for line in cmake_cache.read_text(encoding="utf-8", errors="ignore").splitlines():
            for prefix in wanted:
                if line.startswith(prefix):
                    key = prefix.split(":", 1)[0]
                    meta[key] = line.split("=", 1)[1].strip()
    cmake_files = REPO_ROOT / "build" / "build" / "Release" / "CMakeFiles"
    if cmake_files.exists():
        for comp_file in sorted(cmake_files.glob("*/CMakeCXXCompiler.cmake")):
            for line in comp_file.read_text(encoding="utf-8", errors="ignore").splitlines():
                if line.startswith('set(CMAKE_CXX_COMPILER_ID "'):
                    meta["CMAKE_CXX_COMPILER_ID"] = line.split('"')[1]
                elif line.startswith('set(CMAKE_CXX_COMPILER_VERSION "'):
                    meta["CMAKE_CXX_COMPILER_VERSION"] = line.split('"')[1]
            break
    return meta


def regenerate() -> tuple[Path, Path]:
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)

    b_size = 0.4
    T = 0.3
    rho = 2400.0
    ops.aem(
        "init", 1,
        "-nf", 2.0e-3, "-sf", 5.0e-4,
        "-ground", 0.0, 20.0e9, 0.6, 6.0,
        "-visc", 0.15, "-stiffDamp", 2.0e-5, "-massDamp", 0.0,
        "-gravity", 0.0, -9.81,
    )

    occupied = sorted(
        set(
            [(0, iy) for iy in range(6)]
            + [(5, iy) for iy in range(6)]
            + [(ix, 5) for ix in range(11)]
            + [(10, 4)]
        )
    )
    c2b = {}
    for bid, (ix, iy) in enumerate(occupied):
        xa, xb = ix * b_size, (ix + 1) * b_size
        ya, yb = iy * b_size, (iy + 1) * b_size
        blk_rho = rho * 8.0 if iy == 5 else rho
        ops.aem(
            "block", bid, T, blk_rho,
            "-verts", 4, xa, ya, xb, ya, xb, yb, xa, yb,
            "-E", 20.0e9, "-G", 8.3e9, "-mu", 0.6, "-reboundN", 6.0,
        )
        c2b[(ix, iy)] = bid

    ops.aem("fix", c2b[(0, 0)], 1, 1, 1)
    ops.aem("fix", c2b[(5, 0)], 1, 1, 1)

    A_bar = 1.0e-4
    cover = 0.05
    conc_args = ["-concrete", 1.2e6, 25.0e6, 0.002, 0.005, 1.8e6, 0.65, 0.2, 0.04, 0.0015]
    rebar_tail = [200.0e9, 77.0e9, 350.0e6, 420.0e6, 0.005, 0.035, 0.25, 0.2]

    for (ix, iy), bi in sorted(c2b.items()):
        if (ix + 1, iy) in c2b:
            bj = c2b[(ix + 1, iy)]
            xf, ya, yb = (ix + 1) * b_size, iy * b_size, (iy + 1) * b_size
            ops.aem(
                "interface", bi, bj, xf, ya, xf, yb, 6,
                "-E", 20.0e9, "-G", 8.3e9, *conc_args,
                "-rebar", xf, ya + cover, A_bar, 1.0, 0.0, *rebar_tail,
                "-rebar", xf, yb - cover, A_bar, 1.0, 0.0, *rebar_tail,
            )
        if (ix, iy + 1) in c2b:
            bj = c2b[(ix, iy + 1)]
            yf, xa, xb = (iy + 1) * b_size, ix * b_size, (ix + 1) * b_size
            ops.aem(
                "interface", bi, bj, xa, yf, xb, yf, 6,
                "-E", 20.0e9, "-G", 8.3e9, *conc_args,
                "-rebar", xa + cover, yf, A_bar, 0.0, 1.0, *rebar_tail,
                "-rebar", xb - cover, yf, A_bar, 0.0, 1.0, *rebar_tail,
            )

    dt_crit = ops.aem("criticalTimeStep")
    dt = min(0.50 * dt_crit, 5.0e-5)
    total_steps = int(round(1.15 / dt))
    checkpoints = np.array(
        [total_steps // 4, total_steps // 2, (3 * total_steps) // 4, total_steps],
        dtype=np.int64,
    )

    disps = []
    vels = []
    times = []
    num_sep = []
    peak_con = []
    done = 0
    for cp in checkpoints:
        rc = ops.aem("analyze", int(cp - done), dt)
        if rc != 0:
            raise RuntimeError(f"aem analyze failed at step {cp} with rc={rc}")
        done = int(cp)
        times.append(float(ops.aem("info", "time")))
        disps.append(np.asarray(ops.aem("blockData", "disp"), dtype=np.float64))
        vels.append(np.asarray(ops.aem("blockData", "vel"), dtype=np.float64))
        num_sep.append(int(ops.aem("info", "numSeparated")))
        peak_con.append(int(ops.aem("info", "peakContacts")))

    out_npz = REPO_ROOT / "tests" / "golden" / "aem2d_portal_collapse.npz"
    out_meta = REPO_ROOT / "tests" / "golden" / "aem2d_portal_collapse.json"
    out_npz.parent.mkdir(parents=True, exist_ok=True)

    # Capture git_commit BEFORE writing .npz so a clean tree is not flagged -dirty
    meta = _read_build_metadata()

    np.savez_compressed(
        out_npz,
        dt=np.float64(dt),
        checkpoints=checkpoints,
        times=np.array(times, dtype=np.float64),
        disps=np.stack(disps, axis=0),
        vels=np.stack(vels, axis=0),
        num_separated=np.array(num_sep, dtype=np.int64),
        peak_contacts=np.array(peak_con, dtype=np.int64),
    )

    meta["dt"] = f"{dt:.16e}"
    meta["total_steps"] = str(total_steps)
    meta["checkpoints"] = ",".join(str(int(x)) for x in checkpoints)
    meta["note"] = (
        f"{total_steps:,} explicit velocity-Verlet steps compared at 1e-10 depend on "
        "FMA/AVX2 contraction and compiler version. Re-run "
        "aem_prototypes/regenerate_golden_2d.py if toolchain flags change."
    )
    out_meta.write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
    return out_npz, out_meta


if __name__ == "__main__":
    npz_p, meta_p = regenerate()
    print(f"Wrote {npz_p} and {meta_p}")
