"""Pytest gate for the standalone C++17 header-only kernel SRC/material/nD/LadrunoHSKernel.h.

Compiles tests/ladruno_hs_kernel_check.cpp with zero OpenSees dependencies and
verifies:
  1. All 6x6 central-FD tangent checks pass (< 1e-7) in C++17 across all regimes
     for both -lodeShape mc and -lodeShape mn (including HSsmall).
  2. Stress, internal state, cap auto-calibration, and tangent entries match
     the Python reference oracle (tests/ladruno_hs_reference.py) to <= 1e-12.
  3. WP-282 (G03): the INITHIST lines (stderr) of initialize_state_with_history match the
     oracle's mirror to <= 1e-12 (the harness itself exits 21 if the NC or radial path is not
     bit-identical to the memory-free primitive).
  4. WP-282 (G06): the ZEROSTEP line (stderr), the strength-reduction mode's zero-step return
     (HSParams::zero_step_return), matches the oracle's return_map_3d to <= 1e-12 (the harness
     exits 22 if the flag-off nil step is not the bit-identical shortcut, 23 if the flag-on
     return is elastic, outside the reduced failure surface or has a non-finite tangent).
  5. WP-285 (G15): the QTR0V lines (stderr), the q_tr = 0 isotropic cap tangent at a
     gamma_p-virgin state (the shear+cap limit scale, issue 1201), match the oracle's mirror to
     <= 1e-7 per entry (the bar for tangent entries).
  6. WP-285 (G08): the ORIGIN lines (stderr), a flipped HSsmall point's end state after a
     post-flip reversal and rejoin (the Masing rejoin measured from the last small-strain reset,
     HSState::e_dev_ref), match the oracle to <= 1e-12 (the harness exits 24 if the flipped point
     and its -sig03 twin differ, 25 if initialize_state_from_stress keeps a stale e_dev_ref).
  7. WP-285 (G14): the SUBSTEP lines (stderr) of the -substep driver: the K = 1 analytic and K > 1
     frozen-schedule FD tangents against central FD, the zero-increment and first-pass identities
     with the default map, the strength-reduction and stress-free projections, continuity and
     the wild-increment bound (the harness exits 26-29).
  8. WP-285 (G07 floor, owner decision): the TFLOOR lines (stderr) of the tension-tangent floor at a
     fully detached tension return (tension corner modes 2 and 3, and since WP-285 part 3 mode 0 at
     q_lim == 0, the stress-free c' = 0 apex point): state and regime bit for bit with the no-floor
     computation, C_alg == C_nofloor + 1e-3 C_e there and untouched elsewhere, nothing done when
     doTangent is false (the harness exits 34).
  9. WP-285 (G07): the G07 lines (stderr) of the floored-apex tension check: continuity sweeps of
     p_tr across p_cut = p_min - c cot phi for six variants x three (p0, q_tr) cases, and the FD
     tangent at a floored-apex tension return against the no-floor tangent plus the floor form there
     (the harness exits 33; it replaces the pre-WP-285 apex block, exit 7, which pinned
     sigma = p_cut I).
"""

from __future__ import annotations

import math
import os
import shutil
import subprocess
from _cxx import cxx_runtime_flags  # WP-199: static GCC runtime on Windows
from pathlib import Path

import numpy as np
import pytest

import ladruno_hs_reference as hs

REPO_ROOT = Path(__file__).resolve().parents[1]
KERNEL_H = REPO_ROOT / "SRC" / "material" / "nD" / "LadrunoHSKernel.h"
CHECK_CPP = REPO_ROOT / "tests" / "ladruno_hs_kernel_check.cpp"


def _compile_and_run_cpp_check(tmp_path: Path) -> tuple[str, str]:
    """Return (stdout, stderr) of the harness. WP-282: feature checks print to stderr only (the
    WP-268 bit-identity lane compares this harness's stdout across two kernel headers)."""
    exe_path = tmp_path / ("ladruno_hs_kernel_check.exe" if os.name == "nt" else "ladruno_hs_kernel_check")
    inc_dir = str(KERNEL_H.parent)

    gxx = shutil.which("g++") or shutil.which("clang++")
    if gxx:
        cmd = [gxx, "-O2", "-std=c++17", str(CHECK_CPP), f"-I{inc_dir}", "-o", str(exe_path), *cxx_runtime_flags()]
        res = subprocess.run(cmd, capture_output=True, text=True, check=False)
        if res.returncode == 0 and exe_path.exists():
            run_res = subprocess.run([str(exe_path)], capture_output=True, text=True, check=True)
            return run_res.stdout, run_res.stderr

    if os.name == "nt":
        setup_bat = REPO_ROOT / "Ladruno_scripts" / "setup_env.bat"
        cl_cmd = (
            f'call "{setup_bat}" >nul 2>&1 && '
            f'cl /nologo /EHsc /O2 /std:c++17 "{CHECK_CPP}" /I"{inc_dir}" /Fe:"{exe_path}"'
        )
        res = subprocess.run(["cmd.exe", "/d", "/s", "/c", cl_cmd], cwd=str(tmp_path), capture_output=True, text=True, check=False)
        if res.returncode == 0 and exe_path.exists():
            run_res = subprocess.run([str(exe_path)], capture_output=True, text=True, check=True)
            return run_res.stdout, run_res.stderr
        pytest.fail(f"Failed to compile C++17 kernel check:\nSTDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}")

    pytest.skip("No C++17 compiler (g++, clang++, or MSVC cl) found")
    return "", ""


def test_cpp17_kernel_standalone_fd_and_python_parity(tmp_path: Path) -> None:
    assert KERNEL_H.exists(), f"Missing {KERNEL_H}"
    assert CHECK_CPP.exists(), f"Missing {CHECK_CPP}"

    stdout, stderr = _compile_and_run_cpp_check(tmp_path)
    assert "LADRUNO_HS_KERNEL_OK" in stdout
    _check_g03_inithist(stderr)

    parity_lines = [ln.strip() for ln in stdout.splitlines() if ln.strip().startswith("PARITY ")]
    assert len(parity_lines) == 2

    for ln in parity_lines:
        parts = ln.split()
        lode_int = int(parts[1])
        lode_str = "mc" if lode_int == 0 else "mn"
        vals = [float(x) for x in parts[3:]]

        p_py = hs.HSParams(
            37000.0, 29600.0, 90000.0, 0.50, 5.0, 38.0, 10.0, K0nc=0.38, lode_shape=lode_str
        )
        st_k0 = hs.initialize_state_from_stress(
            p_py, np.array([100.0, 38.0, 38.0, 0.0, 0.0, 0.0]), ocr=1.0
        )
        e_sc = np.array([1.5e-3, 0.0, 0.0, 1.0e-4, -5.0e-5, 3.0e-5])
        st_out, C_out, reg_out = hs.return_map_3d(p_py, st_k0, e_sc)
        assert reg_out == "shear_cap"

        ref_vals = [
            p_py.alpha_cap,
            p_py.beta_cap,
            st_out.sig[0],
            st_out.sig[1],
            st_out.sig[2],
            st_out.sig[3],
            st_out.sig[4],
            st_out.sig[5],
            st_out.gamma_p,
            st_out.p_p,
            C_out[0, 0],
            C_out[0, 1],
            C_out[3, 3],
        ]
        for k, (v_cpp, v_py) in enumerate(zip(vals, ref_vals)):
            rel = abs(v_cpp - v_py) / max(1.0, abs(v_py))
            tol = 1.0e-12 if k < 10 else 1.0e-7
            assert rel < tol, f"lode={lode_str} field={k}: cpp={v_cpp} vs py={v_py} (rel={rel:.2e})"


# WP-282 (G03): mirror of the INITHIST table in tests/ladruno_hs_kernel_check.cpp
# (check_g03_initialize_with_history): id -> (c, K0nc, OCR, pop, sig6, path). HOST otherwise
# (E50 = Eoed = 35000, Eur = 105000, m 0.5, phi 42, psi 12).
_G03_INITHIST = {
    1: (0.0, 0.5, 1.0, 50.0, [100.0, 50.0, 50.0, 0.0, 0.0, 0.0], "k0nc"),
    2: (0.0, 0.5, 1.5, 0.0, [100.0, 50.0, 50.0, 0.0, 0.0, 0.0], "k0nc"),
    3: (0.0, 0.5, 1.5, 0.0, [100.0, 70.0, 70.0, 0.0, 0.0, 0.0], "k0nc"),
    4: (0.0, 0.5, 1.5, 0.0, [100.0, 70.0, 70.0, 0.0, 0.0, 0.0], "radial"),
    5: (0.0, 0.5, 1.0, 50.0, [0.0, 0.0, 0.0, 0.0, 0.0, 0.0], "k0nc"),
    6: (10.0, 0.4264, 2.5, 0.0, [95.0, 40.5, 40.5, 0.0, 0.0, 0.0], "k0nc"),
    7: (0.0, -1.0, 2.5, 0.0, [100.0, 100.0, 100.0, 21.875, 0.0, 0.0], "k0nc"),
    8: (0.0, 0.5, 1.0, 50.0, [100.0, 70.0, 70.0, 0.0, 0.0, 0.0], "radial"),
    9: (0.0, -1.0, 2.5, 0.0, [100.0, 100.0, 100.0, 21.875, 0.0, 0.0], "radial"),
    10: (10.0, 0.4264, 1.0, 30.0, [95.0, 40.5, 40.5, 0.0, 0.0, 0.0], "radial"),
    11: (10.0, 0.4264, 1.0, 30.0, [0.0, 0.0, 0.0, 0.0, 0.0, 0.0], "radial"),
    12: (0.0, 0.5, 1.2, 50.0, [100.0, 50.0, 50.0, 0.0, 0.0, 0.0], "k0nc"),
}


def _check_g03_inithist(stderr: str) -> None:
    rows = [ln.split() for ln in stderr.splitlines() if ln.startswith("INITHIST ")]
    assert sorted(int(r[1]) for r in rows) == sorted(_G03_INITHIST), rows
    for r in rows:
        c, k0nc, ocr, pop, sig, path = _G03_INITHIST[int(r[1])]
        p_py = hs.HSParams(35000.0, 35000.0, 105000.0, 0.5, c, 42.0, 12.0, K0nc=k0nc, OCR=ocr, pop=pop)
        st = hs.initialize_state_with_history(p_py, np.array(sig), path=path)
        for k, (v_cpp, v_py) in enumerate(zip((float(r[2]), float(r[3])), (st.p_p, st.gamma_p))):
            rel = abs(v_cpp - v_py) / max(1.0, abs(v_py))
            assert rel < 1.0e-12, f"INITHIST {r[1]} field={k}: cpp={v_cpp} vs py={v_py} (rel={rel:.2e})"


# WP-282 (G06): mirror of check_g06_zero_step in tests/ladruno_hs_kernel_check.cpp: the Hostun
# stiffness with c 5, phi 35, psi 5; the state initialize_state_from_stress(sig, OCR); the Msf
# update by F with the cap and K0nc kept; a zero strain increment with zero_step_return on.
_G06_ZEROSTEP = dict(sig=[180.0, 80.0, 100.0, 40.0, 0.0, 0.0], ocr=2.0, F=1.5)


def test_cpp17_kernel_zero_step_return_matches_oracle(tmp_path: Path) -> None:
    """WP-282 (G06): the strength-reduction mode returns a committed stress the reduced strength
    made inadmissible at a ZERO strain increment, in the kernel as in the oracle (<= 1e-12, this
    file's parity bar for state fields). With the flag off, both keep the nil-step shortcut (the
    harness exits 22 otherwise; the oracle leg is asserted here)."""
    _, stderr = _compile_and_run_cpp_check(tmp_path)
    rows = [ln.split() for ln in stderr.splitlines() if ln.startswith("ZEROSTEP ")]
    assert len(rows) == 1, stderr
    reg_cpp = int(rows[0][1])
    vals = [float(v) for v in rows[0][2:]]
    assert len(vals) == 8

    case = _G06_ZEROSTEP
    p = hs.HSParams(35000.0, 35000.0, 105000.0, 0.5, 5.0, 35.0, 5.0)
    st = hs.initialize_state_from_stress(p, np.array(case["sig"]), ocr=case["ocr"])
    F = case["F"]
    phi_r = math.degrees(math.atan(math.tan(math.radians(35.0)) / F))
    pr = hs.HSParams(35000.0, 35000.0, 105000.0, 0.5, 5.0 / F, phi_r, min(5.0, phi_r), K0nc=p.K0nc,
                     alpha_cap=p.alpha_cap, beta_cap=p.beta_cap)
    out, _, reg = hs.return_map_3d(pr, st, st.eps.copy())
    assert reg == "elastic" and np.array_equal(out.sig, st.sig)          # flag off: the shortcut
    pr.zero_step_return = True
    out, _, reg = hs.return_map_3d(pr, st, st.eps.copy())
    codes = {"elastic": 0, "shear": 1, "failure": 2, "cap": 3, "shear_cap": 4, "failure_cap": 5,
             "tension": 6}
    assert reg != "elastic" and codes[reg] == reg_cpp, (reg, reg_cpp)
    ref = list(out.sig) + [out.gamma_p, out.p_p]
    for k, (v_cpp, v_py) in enumerate(zip(vals, ref)):
        rel = abs(v_cpp - v_py) / max(1.0, abs(v_py))
        assert rel < 1.0e-12, f"ZEROSTEP field={k}: cpp={v_cpp} vs py={v_py} (rel={rel:.2e})"


# WP-285 (G15): mirror of check_g15_qtr0v_tangent in tests/ladruno_hs_kernel_check.cpp: the base
# deck (E50 37000, Eoed 29600, Eur 90000, m 0.5, c 5, phi 38, psi 10, K0nc 0.38), a gamma_p-virgin
# isotropic state (sig 100 iso, OCR 1) and an isotropic cap step (q_tr = 0).
_G15_QTR0V = dict(sig=[100.0, 100.0, 100.0, 0.0, 0.0, 0.0], ocr=1.0,
                  eps=[2.0e-3, 2.0e-3, 2.0e-3, 0.0, 0.0, 0.0])


def test_cpp17_kernel_g15_qtr0v_tangent_matches_oracle(tmp_path: Path) -> None:
    """WP-285 (G15, issue 1201): the q_tr = 0 isotropic cap tangent at a gamma_p-virgin state takes
    the shear+cap limit scale in the kernel as in the oracle (36 entries, rel 1e-7: this file's
    bar for tangent entries, as the PARITY line's C entries). The oracle mirrors the formula
    (tests/ladruno_hs_reference.py, isotropic branch); before the kernel fix the kernel's cap-only
    deviatoric block is 0.753 / 0.631 = 1.19 x the oracle's."""
    _, stderr = _compile_and_run_cpp_check(tmp_path)
    rows = [ln.split() for ln in stderr.splitlines() if ln.startswith("QTR0V ")]
    assert sorted(int(r[1]) for r in rows) == [0, 1], stderr
    case = _G15_QTR0V
    for r in rows:
        lode_str = "mc" if int(r[1]) == 0 else "mn"
        assert int(r[2]) == 3, f"QTR0V {lode_str}: regime {r[2]}, want 3 (cap)"
        vals = [float(v) for v in r[3:]]
        assert len(vals) == 36
        p_py = hs.HSParams(37000.0, 29600.0, 90000.0, 0.50, 5.0, 38.0, 10.0, K0nc=0.38,
                           lode_shape=lode_str)
        st = hs.initialize_state_from_stress(p_py, np.array(case["sig"]), ocr=case["ocr"])
        assert st.gamma_p <= 1.0e-12
        out, C_py, reg = hs.return_map_3d(p_py, st, np.array(case["eps"]))
        assert reg == "cap"
        for k, (v_cpp, v_py) in enumerate(zip(vals, C_py.reshape(-1))):
            rel = abs(v_cpp - v_py) / max(1.0, abs(v_py))
            assert rel < 1.0e-7, (f"QTR0V {lode_str} C[{k // 6}][{k % 6}]: cpp={v_cpp} vs py={v_py} "
                                  f"(rel={rel:.2e})")


# WP-285 (G08): mirror of check_g08_strain_origin in tests/ladruno_hs_kernel_check.cpp: the G08
# column set (E50 = Eoed = 40000, Eur 120000, m 0.5, c 1, phi 35, psi 5; HSsmall G0_ref 150000,
# gamma_07 2e-4), the stage-0 K0 stress and strain of a flipped point, id -> (OCR, stiff_stress,
# compaction C, gamma legs (n, end)).
_G08_SIG = [74.3447, 174.3447, 74.3447, 0.0, 0.0, 0.0]
_G08_EPS0 = [0.0, 1.0e-3, 0.0, 0.0, 0.0, 0.0]
_G08_ORIGIN = {
    1: (20.0, "p", 0.0, ((10, 1.0e-4), (20, -1.0e-4), (30, 2.0e-4))),
    2: (1.0, "sigma3", 0.2, ((10, 1.0e-4), (20, -1.0e-4), (25, 1.5e-4))),
}


def _g08_origin_oracle(ocr, stiff, cc, legs):
    """The harness's staged point A on the oracle: initialize_state_with_history on the flip's
    route, then applyStageTransition's restore (eps = eps0, e_dev = e_dev_ref = dev(eps0), the
    kernel's arithmetic), then return_map_3d along the same gamma grid (a + (b - a) k / n)."""
    p = hs.HSParams(40000.0, 40000.0, 120000.0, 0.5, 1.0, 35.0, 5.0, OCR=ocr, stiff_stress=stiff,
                    use_small_strain=True, G0_ref=150000.0, gamma_07=2.0e-4)
    st = hs.initialize_state_with_history(p, np.array(_G08_SIG), path=hs.ocr_path_for_route("k0nc", True))
    e = np.array(_G08_EPS0)
    ev = (e[0] + e[1] + e[2]) / 3.0
    st.eps = e.copy()
    st.e_dev = np.array([[e[0] - ev, 0.5 * e[3], 0.5 * e[5]], [0.5 * e[3], e[1] - ev, 0.5 * e[4]],
                         [0.5 * e[5], 0.5 * e[4], e[2] - ev]])
    st.e_dev_ref = st.e_dev.copy()
    a, cum, gp, reg = 0.0, 0.0, 0.0, "elastic"
    for n, b in legs:
        for k in range(1, n + 1):
            g = a + (b - a) * k / n
            cum += abs(g - gp)
            gp = g
            st, _, reg = hs.return_map_3d(p, st, np.array([0.0, e[1] + cc * cum, 0.0, g, 0.0, 0.0]))
        a = b
    return st, reg


def test_cpp17_kernel_g08_strain_origin_matches_oracle(tmp_path: Path) -> None:
    """WP-285 (G08): the HSsmall extended-Masing rejoin measures |e_dev - e_dev_ref| from the last
    small-strain reset, in the kernel as in the oracle. The harness itself exits 24 if a flipped
    point and its -sig03 twin differ (> 1e-10 relative) and 25 if initialize_state_from_stress keeps
    a stale e_dev_ref. Here the ORIGIN lines (stderr: A's end state after a flip with stage-0
    strain and a post-flip reversal and rejoin) match the oracle.

    Tolerances, fixed 2026-12-10 before the first run (state values only, no tangent entries):
    rel < 1e-12, this file's parity bar for state fields; the denominator is max(1, |v|) for
    stresses (kPa, the file's convention) and max(gamma_07, |v|) for the strain-like gamma_hist_max
    and H, so a strain of order 1e-4 is not compared against a floor of 1 (which would pass
    vacuously); regime and is_virgin exactly."""
    _, stderr = _compile_and_run_cpp_check(tmp_path)
    rows = [ln.split() for ln in stderr.splitlines() if ln.startswith("ORIGIN ")]
    assert sorted(int(r[1]) for r in rows) == sorted(_G08_ORIGIN), stderr
    codes = {"elastic": 0, "shear": 1, "failure": 2, "cap": 3, "shear_cap": 4, "failure_cap": 5,
             "tension": 6}
    for r in rows:
        ocr, stiff, cc, legs = _G08_ORIGIN[int(r[1])]
        st, reg = _g08_origin_oracle(ocr, stiff, cc, legs)
        assert codes[reg] == int(r[2]), (r[1], reg, r[2])
        vals = [float(v) for v in r[3:16]]
        assert len(vals) == 13 and len(r) == 17, r
        H = st.H_hist
        ref = list(st.sig) + [st.gamma_hist_max, H[0, 0], H[1, 1], H[2, 2], H[0, 1], H[1, 2], H[0, 2]]
        for k, (v_cpp, v_py) in enumerate(zip(vals, ref)):
            scale = 1.0 if k < 6 else 2.0e-4
            rel = abs(v_cpp - v_py) / max(scale, abs(v_py))
            assert rel < 1.0e-12, f"ORIGIN {r[1]} field={k}: cpp={v_cpp} vs py={v_py} (rel={rel:.2e})"
        assert int(r[16]) == (1 if st.is_virgin else 0), (r[1], r[16], st.is_virgin)


def test_cpp17_kernel_g14_substep_driver(tmp_path: Path) -> None:
    """WP-285 (G14): return_map_3d_comp_substep, the -substep driver (modified Euler on the stiffness
    scale with local error control). The harness exits 26-29 on a failed gate (see the comment
    block above check_g14_substep in ladruno_hs_kernel_check.cpp, where the bars are fixed with
    their reasons); here the SUBSTEP lines (stderr) are read back, so a block that stopped printing
    or a case that ran on the wrong branch fails too:
      26  ten K = 1 cases (5 x fd/dual), one substep each, |C - FD| / |FD| <= 1e-6;
      27  seven K > 1 cases, more than one substep each, <= 1e-4 against the frozen-schedule FD;
      28  16 zero-increment and 128 first-pass identities; the strength-reduction zero step is the
          default map (same regime, not elastic), its three nonzero increments are projected and
          never fail the error test at dT_min;
      29  continuity ratio <= 2; six wild increments, each within 16384 attempts, 30 s in all;
          (review round 1) four stress-free oedometer increments: clay 0.12 and sand 0.02 fail the
          error test at dT_min and must REFUSE (min_refused 1; the pre-review kernel force-accepted
          5 and 11 substeps there), clay 0.08 and sand 0.012 must be accepted (min_refused 0).
    The bars are the harness's (fixed 2026-12-10 before the first run against the fork header;
    the dtmin rows before the review run)."""
    _, stderr = _compile_and_run_cpp_check(tmp_path)
    rows = [ln.split() for ln in stderr.splitlines() if ln.startswith("SUBSTEP ")]
    by = {}
    for r in rows:
        by.setdefault(r[1], []).append(r[2:])
    k1 = by.get("26", [])
    assert len(k1) == 10, stderr
    for name, corner, reg, K, rel in k1:
        assert int(K) == 1 and int(reg) >= 0 and float(rel) <= 1.0e-6, (name, corner, reg, K, rel)
    kn = by.get("27", [])
    assert len(kn) == 7, stderr
    for name, reg, K, rej, rel in kn:
        assert int(K) > 1 and float(rel) <= 1.0e-4, (name, reg, K, rej, rel)
    r28 = by.get("28", [])
    assert ["identity", "16", "128"] in r28, r28
    zero = [r for r in r28 if r[0] == "srf_zero"]
    assert len(zero) == 1 and zero[0][1] == zero[0][2] != "0" and zero[0][3] == "1", zero
    srf = [r for r in r28 if r[0] == "srf"]
    assert len(srf) == 3, r28
    for _, reg, K, rej, min_ref, proj, f_rel in srf:
        assert int(min_ref) == 0 and int(proj) == 1 and float(f_rel) <= 1.0e-9, (reg, K, rej, min_ref, proj, f_rel)
    r29 = by.get("29", [])
    cont = [r for r in r29 if r[0] == "continuity"]
    assert len(cont) == 1 and float(cont[0][1]) <= 2.0, r29
    wild = [r for r in r29 if r[0] == "wild"]
    assert len(wild) == 6, r29
    for _, w, base, reg, K, rej, min_ref in wild:
        assert int(K) + int(rej) <= 16384, (w, base, reg, K, rej, min_ref)
    wall = [r for r in r29 if r[0] == "wall"]
    assert len(wall) == 1 and float(wall[0][1]) <= 30.0, r29
    dtmin = {r[1]: r[2:] for r in r29 if r[0] == "dtmin"}
    assert sorted(dtmin) == ["clay_0.08", "clay_0.12", "sand_0.012", "sand_0.02"], r29
    for name, (reg, K, rej, min_ref) in dtmin.items():
        refuse = name in ("clay_0.12", "sand_0.02")
        assert (int(reg) == -1) == refuse and int(min_ref) == int(refuse), (name, reg, K, rej, min_ref)


def test_cpp17_kernel_tension_floor(tmp_path: Path) -> None:
    """WP-285 (G07 floor, owner decision 2026-12-10: "keep a 1e-3*C_e tangent floor at a fully
    detached tension point, in both apex cases. Only the tangent changes"). The harness exits 34 on
    a failed gate (the block comment above check_tension_floor in ladruno_hs_kernel_check.cpp); here
    the TFLOOR lines (stderr) are read back, so a block that stopped printing fails too. Bars, fixed
    2026-12-10 before the first run against the floored header:
      row   every tension return of the scenarios (MC and MN, HS and HSsmall, case b) has ok = 1 (state
            and regime == the no-floor computation; C_alg == C_nofloor + 1e-3 C_e entry for entry
            where detached, memcmp-equal elsewhere), and detached exactly when the mode is 2 or 3;
      modes per lode shape every tension mode 0..3 is exercised;
      oedo  the WP-282 bare InitialStateAnalysis-off oedometer state with c' = 1 is detached, its
            no-floor C_yy is singular (<= 1e-6 C_e_yy; round-off: this check prints 3.2e-11 kPa MC
            and 4.0e-14 MN, the G07 report's probe of the binary measured 1.2e-11) and its C_yy is
            the floor, 1e-3 C_e_yy to 1e-6 relative; since WP-285 G07 the same for c' = 0 (oedo_c0:
            at most 2.1e-12 kPa in magnitude here without a floor, 4.1e-13 in the G07 report's
            unfloored first attempt);
      casea (WP-285 G07, fixed before the G07 run) the floored-apex decks (sigma_t = 10 c cot phi,
            T5, c = 0) have tension returns, at least one detached per lode shape, every one ok;
      dotangent  doTangent = false at a detached return leaves C_alg untouched;
      sf    (WP-285 G07 floor at the stress-free c' = 0 apex point, owner decision 2026-12-10, part 3:
            "Floor it: floor mode 0 only where q_lim = 0, the stress-free c' = 0 point"; bars fixed
            before the first run) a mode-0 return whose q_lim (the solver's own min(q_fail, q_cap),
            copied in tf_mode) is exactly 0.0 is detached too: the cap has collapsed to the apex at
            p_cut, q_tr == 0 there and every q_tr > 0 is mode 3. Five rows per lode shape from the
            stress-free start of the oedo decks: sf_c0_zero (zero increment: mode 0, qlim0 1),
            sf_c0_isoe / sf_c0_isoc (isotropic 1e-6) detached and ok, their bulk m^T C m / 9 the
            floor's, 1e-3 m^T C_e m / 9 to 1e-6 relative (the oedo bar): the pre-G07 apex tangent's bulk
            part restored; sf_c1_zero / sf_c1_isoe (c' = 1: mode 0 with q_lim > 0) NOT detached,
            memcmp-unchanged, bulk <= 1e-6 of the floor's (the unfloored 2 G I_dev kept). Every row:
            detached exactly when the mode is 2 or 3, or 0 with qlim0 1. The boundary of the rule
            (review round 1, bars fixed before the run; the last field of an sf line is q_lim):
            sf_c0_hard / sf_c0_ulp, the c' = 0 deck at sigma = (3/32) I with p_p = p_min (1 + 1e-12)
            / nextafter(p_min) (the cap not collapsed), zero increment: mode 0, 0 < q_lim < 1e-6 /
            1e-8, NOT detached, memcmp-unchanged, bulk <= 1e-6 of the floor's. A toleranced trigger
            (q_lim < 1e-6: both rows; < 1e-8: sf_c0_ulp) floors them, and the harness exits 34.
    Before the floor (the hook declared, no floor) the harness exits 34 at the first detached row
    (hs_m2, MC). Before part 3 (header of 14c6fa0cc) it exits 34 at sf_c0_zero (C_alg not the floor
    form: the mode-0 tangent 2 G I_dev with zero bulk)."""
    _, stderr = _compile_and_run_cpp_check(tmp_path)
    rows = [ln.split() for ln in stderr.splitlines() if ln.startswith("TFLOOR ")]
    body = [r[2:] for r in rows if r[1] == "row"]
    assert len(body) >= 40, stderr
    for lode, name, mode, qlim0, det, ok in body:
        assert ok == "1", (lode, name, mode, qlim0, det)
        floored = mode in ("2", "3") or (mode == "0" and qlim0 == "1")
        assert det == ("1" if floored else "0"), (lode, name, mode, qlim0, det)
    sf = [r[2:] for r in rows if r[1] == "sf"]
    assert sorted((r[0], r[1]) for r in sf) == sorted(
        (lode, n) for lode in ("0", "1")
        for n in ("sf_c0_zero", "sf_c0_isoe", "sf_c0_isoc", "sf_c1_zero", "sf_c1_isoe",
                  "sf_c0_hard", "sf_c0_ulp")), rows
    for lode, name, mode, qlim0, det, ok, b_off, b_on, b_e, q_lim in sf:
        b_off, b_on, b_e, q_lim = float(b_off), float(b_on), float(b_e), float(q_lim)
        assert ok == "1", (lode, name, mode, qlim0, det)
        if name in ("sf_c0_hard", "sf_c0_ulp"):   # mode 0 with a small positive q_lim: no floor
            assert (mode, qlim0, det) == ("0", "0", "0"), (lode, name, mode, qlim0, det)
            assert 0.0 < q_lim < (1.0e-8 if name == "sf_c0_ulp" else 1.0e-6), (lode, name, q_lim)
            assert abs(b_on) <= 1.0e-6 * 1.0e-3 * b_e, (lode, name, b_on, b_e)
        elif name.startswith("sf_c0_"):
            assert det == "1", (lode, name, mode, qlim0)
            if name == "sf_c0_zero":
                assert mode == "0" and qlim0 == "1", (lode, name, mode, qlim0)
            assert abs(b_on / (1.0e-3 * b_e) - 1.0) <= 1.0e-6, (lode, name, b_off, b_on, b_e)
        else:
            assert (mode, qlim0, det) == ("0", "0", "0"), (lode, name, mode, qlim0, det)
            assert abs(b_on) <= 1.0e-6 * 1.0e-3 * b_e, (lode, name, b_on, b_e)
    modes = {r[2]: [int(v) for v in r[3:7]] for r in rows if r[1] == "modes"}
    assert sorted(modes) == ["0", "1"], modes   # LODE_MC, LODE_MN
    for lode, counts in modes.items():
        assert all(n > 0 for n in counts), (lode, counts)
    casea = {r[2]: (int(r[3]), int(r[4])) for r in rows if r[1] == "casea"}
    assert sorted(casea) == ["0", "1"], rows
    for lode, (n_ten, n_det) in casea.items():
        assert n_ten > 0 and n_det > 0, (lode, n_ten, n_det)
    oedo = [r[2:] for r in rows if r[1] in ("oedo", "oedo_c0")]
    assert len(oedo) == 4, rows
    for lode, mode, c_off, c_on, c_e in oedo:
        c_off, c_on, c_e = float(c_off), float(c_on), float(c_e)
        assert mode in ("2", "3"), (lode, mode)
        assert abs(c_off) <= 1.0e-6 * c_e, (lode, c_off, c_e)
        assert abs(c_on / (1.0e-3 * c_e) - 1.0) <= 1.0e-6, (lode, c_on, c_e)
    assert [r[2] for r in rows if r[1] == "dotangent"] == ["1"], rows


def test_cpp17_kernel_g07_floored_apex(tmp_path: Path) -> None:
    """WP-285 (G07): the tension cutoff at the floored apex p_cut = p_min - c cot phi goes through
    solve_tension_corner. The harness exits 33 on a failed gate (see the comment block above
    check_g07_floored_apex in ladruno_hs_kernel_check.cpp); here the G07 lines (stderr) are read
    back, so a block that stopped printing fails too. Bars, fixed 2026-12-10 before the first run:
      sweep  per lode shape 6 variants x 3 (p0, q_tr) cases, 401 returns each from isotropic p0 with
             p_tr swept to -0.3 kPa: no neighbour stress change > 100x the median AND > 0.01 kPa
             (apex_jump_sweep.py's criterion, fixed before the T5 probe); psi = 0 reaches tension;
      fd     the 6x6 tangent at a floored-apex tension return against central FD, <= 1e-7 (the
             harness's FD bar for every regime). That return is on the failure line, fully detached,
             so (G07 floor, owner decision 2026-12-10, declared before the G07 run) the FD is compared
             with the no-floor tangent and the shipped one must be exactly that + 1e-3 C_e (floor).
    Before the fix the harness exits 33 at the first sweep (2.921 kPa against a median of 1.2e-4)
    and the FD error at the floored apex is 156.6 (the 1e-3 C_e floor against an exact map)."""
    _, stderr = _compile_and_run_cpp_check(tmp_path)
    rows = [ln.split() for ln in stderr.splitlines() if ln.startswith("G07 ")]
    sweeps = [r for r in rows if r[1] == "sweep"]
    fds = [r for r in rows if r[1] == "fd"]
    floors = [r for r in rows if r[1] == "floor"]
    assert len(sweeps) == 36 and len(fds) == 2 and len(floors) == 2, stderr
    for _, _, lode, name, p0, q, mx, med, n_ten in sweeps:
        mx, med = float(mx), float(med)
        assert not (mx > 100.0 * max(med, 1.0e-15) and mx > 0.01), (lode, name, p0, q, mx, med)
        if name == "psi0":
            assert int(n_ten) > 0, (lode, name, p0, q, n_ten)
    for _, _, lode, rel in fds:
        assert float(rel) <= 1.0e-7, (lode, rel)
    for _, _, lode, mode, det, ok in floors:
        assert det == "1" and mode in ("2", "3") and ok == "1", (lode, mode, det, ok)

