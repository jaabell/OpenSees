"""WP-298: the matrix-free implicit MPM core, checked WITHOUT building OpenSees
(the tests/test_mpm_engine_core_cpp.py idiom).

tests/mpm_matrixfree_core_check.cpp includes only the ladrunoMPM headers
(LadrunoMPMCore.h + LadrunoMPMMatrixFree.h) and the hypo kernel, and runs:

* the 9 standalone gates (2D geostatic QS for linear / GIMP / bspline2 / bspline3,
  2D transient bspline2, 2D non-associated DP footing with and without F-bar,
  3D DP footing bspline2 and bspline3), and
* the R2-5 Taylor test of `tangentMatVec` (T1-T5, eps = 1e-2 ... 1e-6).

The Taylor rows are a regression guard on the tangent's consistency, not a proof of
exactness: T1 (smallKin) is exact to round-off; T2-T5 (finite-step hypo, F-bar,
plastic DP) are consistent to first order only, with the relative error levels
recorded in the WP-298 design doc (298_mpm_matrix_free_implicit.md, T3 gate).

Built serially (no -fopenmp): threading and bit-identity are covered by the
OpenSeesPy tests in test_ladruno_mpm_matrixfree.py. This file is deliberately NOT
named test_ladruno_mpm_*: the mutation gate's MPM suite must hold only tests that
run the mutated binary, and this one compiles its own unmutated copy of the core.
"""
import os
import re
import shutil
import subprocess
import tempfile

import pytest
from _cxx import cxx_runtime_flags  # WP-199: static GCC runtime on Windows

pytestmark = pytest.mark.zone_a

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.normpath(os.path.join(_HERE, ".."))
_CORE_DIR = os.path.join(_ROOT, "SRC", "domain", "pattern", "ladrunoMPM")
_KERNEL_DIR = os.path.join(_ROOT, "SRC", "element", "solidTransformation")

# Largest accepted relErr at eps = 1e-6, per Taylor row. Measured at c8bee089b
# (MinGW g++ and Linux g++ 11.4): T1 3.5e-10, T2 4.6e-3, T3 8.1e-3, T4 7.0e-6,
# T5 5.6e-4. The bounds leave headroom for compiler round-off, and fail if the
# tangent loses an order of magnitude of consistency.
_TAYLOR_BOUND = {"T1": 1e-8, "T2": 2e-2, "T3": 2e-2, "T4": 1e-4, "T5": 5e-3}


@pytest.fixture(scope="module")
def mf_exe():
    gpp = shutil.which("g++") or shutil.which("c++") or shutil.which("clang++")
    if gpp is None:
        pytest.skip("no C++ compiler available")
    with tempfile.TemporaryDirectory() as td:
        exe = os.path.join(td, "mf_check.exe")
        cmd = [gpp, "-O2", "-std=c++17", "-Wall", "-Wextra", "-I", _CORE_DIR, "-I", _KERNEL_DIR,
               os.path.join(_HERE, "mpm_matrixfree_core_check.cpp"), "-o", exe,
               *cxx_runtime_flags()]
        cc = subprocess.run(cmd, stdin=subprocess.DEVNULL, capture_output=True, text=True,
                            encoding="utf-8", errors="replace")
        assert cc.returncode == 0, "compile failed:\n" + cc.stderr
        yield exe


def _run(exe, *args):
    rr = subprocess.run([exe, *args], stdin=subprocess.DEVNULL, capture_output=True, text=True,
                        encoding="utf-8", errors="replace", timeout=600)
    return rr.returncode, rr.stdout + rr.stderr


@pytest.mark.t1
def test_cpp_matrixfree_core_gates(mf_exe):
    rc, out = _run(mf_exe)
    assert rc == 0, out
    passed = re.findall(r"^\[PASS\]", out, flags=re.M)
    assert len(passed) == 9, f"expected 9 [PASS] gates, got {len(passed)}\n{out}"


@pytest.mark.t1
def test_cpp_matrixfree_tangent_taylor(mf_exe):
    rc, out = _run(mf_exe, "--taylor")
    assert rc == 0, out
    blocks = re.split(r"^\[TAYLOR\] ", out, flags=re.M)[1:]
    assert len(blocks) == 5, f"expected 5 Taylor rows (T1-T5), got {len(blocks)}\n{out}"
    for block in blocks:
        label = block.split(":", 1)[0].strip()
        rows = re.findall(r"^\s+([0-9.]+e[-+]\d+)\s+\|\s+([0-9.]+e[-+]\d+)\s+\|\s+([0-9.]+e[-+]\d+)",
                          block, flags=re.M)
        assert len(rows) == 5, f"{label}: expected 5 eps rows\n{block}"
        rel_last = float(rows[-1][2])
        assert rel_last <= _TAYLOR_BOUND[label], (
            f"{label}: relErr {rel_last:.3e} at eps=1e-6 exceeds {_TAYLOR_BOUND[label]:.1e}\n{block}")
