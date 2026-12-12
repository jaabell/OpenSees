"""WP-271 (D-UPDDM): the LadrunoUP DDM parameter pass, checked WITHOUT building
OpenSees.

Compiles tests/ladruno_up_ddm_check.cpp (pure: it includes only
SRC/element/ladrunoUP/LadrunoUPSensKernel.h -> LadrunoUPKernel.h,
LadrunoUPHypoKernel.h, LadrunoUPShapes.h, and through them
SRC/element/solidTransformation/LadrunoHypoKernel.h and
SRC/material/nD/LadrunoDual.h), runs it and asserts every gate it prints:

  A1 bit-identity of the double path: the WP-271-templated kernels (addQ, addH,
     addS, addFseep, oneOverQbar; hypo porosity, kozenyCarmanScale, gpPoroPerm,
     addQcur, addForceUHypo) against a verbatim copy of the pre-WP code;
  A2 the value part of every Dual<1> block == the element's double block, bit
     for bit (linear lanes and hypo);
  B  linear lanes (T3, Q4, Q4 bbar, H8, H8 bbar, BT6 TH, BTET10 TH): per-block
     DDM == central FD of the blocks rebuilt from the raw inputs, every element
     parameter, <= 1e-7; closed forms dS/dn and dQ/dalpha;
  C  hypo (H8): the per-GP pass == central FD of WP-266's elementResidual<double>,
     part by part, on 4 states (incl. Kozeny-Carman, compacted, static), <= 1e-7;
  D  break-the-gate: 1/Qbar frozen, the Kozeny-Carman n0 normalisation frozen,
     n0 frozen in n(J), and the dropped damp sensitivity each fail by > 1e-3;
  E  the seed map.

Skipped if no C++ compiler is present.
"""
import os
import re
import shutil
import subprocess
import tempfile

import pytest

from _cxx import cxx_runtime_flags  # WP-199: static GCC runtime on Windows

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.normpath(os.path.join(_HERE, ".."))
_INC = [os.path.join(_ROOT, "SRC", "element", "ladrunoUP"),
        os.path.join(_ROOT, "SRC", "element", "solidTransformation"),
        os.path.join(_ROOT, "SRC", "material", "nD")]
_LINEAR = ("T3", "Q4", "Q4 bbar", "H8", "H8 bbar", "BT6 TH", "BTET10 TH")
_HYPO = ("large KC transient", "compacted KC transient", "no-KC static", "small KC transient")


@pytest.fixture(scope="module")
def run_check():
    gpp = shutil.which("g++") or shutil.which("c++") or shutil.which("clang++")
    if gpp is None:
        pytest.skip("no C++ compiler available")
    src = os.path.join(_HERE, "ladruno_up_ddm_check.cpp")
    with tempfile.TemporaryDirectory() as td:
        exe = os.path.join(td, "upddm.exe")
        # -ffp-contract=off is LOAD-BEARING for the A2 value-part gates.
        cmd = [gpp, "-O2", "-std=c++17", "-ffp-contract=off", "-Wall", "-Wextra"]
        for d in _INC:
            cmd += ["-I", d]
        cc = subprocess.run(cmd + [src, "-o", exe, *cxx_runtime_flags()],
                            stdin=subprocess.DEVNULL, capture_output=True, text=True,
                            encoding="utf-8", errors="replace", timeout=900)
        assert cc.returncode == 0, f"g++ failed:\n{cc.stderr}"
        rr = subprocess.run([exe], stdin=subprocess.DEVNULL, capture_output=True, text=True,
                            encoding="utf-8", errors="replace", timeout=600)
    return rr.returncode, rr.stdout + rr.stderr


@pytest.mark.zone_a
@pytest.mark.t1
def test_cpp_up_ddm_all_gates(run_check):
    rc, out = run_check
    fails = [ln for ln in out.splitlines() if ln.startswith("FAIL")]
    assert rc == 0 and "RESULT: PASS" in out and not fails, "\n".join(fails) + "\n\n" + out
    m = re.search(r"\[checks\] (\d+) gates", out)
    assert m and int(m.group(1)) >= 148, out


@pytest.mark.zone_a
@pytest.mark.t1
def test_cpp_up_ddm_bit_identity(run_check):
    _, out = run_check
    a1 = [ln for ln in out.splitlines() if ln.startswith("ok  : A1")]
    a2 = [ln for ln in out.splitlines() if ln.startswith("ok  : A2")]
    assert len(a1) == 10, out
    assert len(a2) == len(_LINEAR) + len(_HYPO), out


@pytest.mark.zone_a
@pytest.mark.t1
def test_cpp_up_ddm_every_lane_and_parameter(run_check):
    _, out = run_check
    for g in _LINEAR:
        names = ["xPerm", "yPerm", "perm", "biotAlpha", "poro", "Kf", "Ks"]
        if g.startswith(("H8", "BTET10")):
            names.append("zPerm")
        for nm in names:
            m = re.search(r"ok  : B  \[%s\] d\{Q,H,S,f_seep\}/d %s\s.*worst (\S+)"
                          % (re.escape(g), nm), out)
            assert m and float(m.group(1)) <= 1e-7, f"{g} {nm}:\n{out}"
    for st in _HYPO:
        for nm in ["xPerm", "yPerm", "zPerm", "perm", "biotAlpha", "poro", "Kf", "Ks"]:
            m = re.search(r"ok  : C  \[hypo %s\] d\{r_u,Hp,f_seep,cpl,S dp\}/d %s\s.*worst (\S+)"
                          % (re.escape(st), nm), out)
            assert m and float(m.group(1)) <= 1e-7, f"hypo {st} {nm}:\n{out}"


@pytest.mark.zone_a
@pytest.mark.t1
def test_cpp_up_ddm_break_the_gate(run_check):
    _, out = run_check
    lines = out.splitlines()
    for tag, need in (("D1", 3 * len(_LINEAR)), ("D4", len(_LINEAR)), ("D3", 3), ("D2", 3)):
        got = [ln for ln in lines if ln.startswith("ok  : " + tag)]
        assert len(got) == need, f"{tag}: {len(got)} of {need}\n{out}"
