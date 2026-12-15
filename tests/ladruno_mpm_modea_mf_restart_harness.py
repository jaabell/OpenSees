"""WP-303 (issue #1299): the mode-A restart gates of the matrix-free solver, as functions of an
opensees module, so pytest runs them in-process and G-SCATTER runs them in child processes with
different environments (LADRUNO_FAST_SCATTER / LADRUNO_BULK_GRAPH are read once per process).

Every observable is the hex of its raw float64 bytes: "equal" means bit for bit.

  gmf(ops, td)        G-MF: a WP-298 matrix-free mode-A footing with a non-default solver
                      configuration, saved at K of N; restored with `wipe`, in place right after
                      the save, and in place after m more steps; each continued to N.
  gold(ops, td)       G-OLD: an assembled mode-A run saved as pack v6 and v7; a matrix-free host
                      asked for v6 (writes v7 with a WARNING).
  existing(ops, td)   the pre-WP-303 mode-A restore gates (restart_bar, restart_footing: wipe +
                      restore, and restore without `wipe` after steps), on the system named by
                      LADRUNO_MPM_SYSTEM.

`python ladruno_mpm_modea_mf_restart_harness.py <workdir> <gate>...` prints `MFR <json>`.
"""
from __future__ import annotations

import json
import os
import struct
import sys
from pathlib import Path

TESTS = Path(__file__).resolve().parent
if str(TESTS) not in sys.path:
    sys.path.insert(0, str(TESTS))

FIELDS = ("x", "v", "a", "F", "V", "sig", "sigHat", "epsHat")
MF_INFO = ("g2p", "acceptedSteps", "retries", "matrixFree", "gridNodes", "mfNewtonIters",
           "mfKrylovIters", "mfResEvals", "mfMatVecs", "mfFdFallbacks", "mfNonMonotone")
# `mpm solver matrixFree` with every option away from its default, so a restore onto the
# default MFConfig changes the iteration (and the counters) even where it may not change x
MF_SOLVER = ("solver", "matrixFree", "-tol", 1.0e-11, "-maxIter", 30, "-krylov", 30,
             "-restarts", 6, "-newmark", 0.6, 0.3025, "-precond", "diag")
GMF_K, GMF_N, GMF_M, GMF_DT = 3, 7, 2, 0.02


def _lst(v):
    return [float(x) for x in v] if isinstance(v, (list, tuple)) else [float(v)]


def _hex(v):
    v = _lst(v)
    return struct.pack("<%dd" % len(v), *v).hex()


def _cap():
    import ladruno_mpm_harness as H1
    return H1._StderrCapture()


def _system():
    return os.environ.get("LADRUNO_MPM_SYSTEM", "UmfPack")


# --------------------------------------------------------------------------- #
#  G-MF                                                                        #
# --------------------------------------------------------------------------- #
STRAY = 232901


def stray_node(ops):
    """WP-301's idiom (test_ladruno_mpm_modef_restart.py): a fixed node far from the grid stamps a
    Domain change, so a restore without `wipe` reaches the LIVE host (Domain::recvSelf's
    unchanged-geometry branch) instead of rebuilding it (critic finding 3 on #1305)."""
    ops.node(STRAY, 1.0e3, 1.0e3)
    ops.fix(STRAY, 1, 1)


def mf_footing(ops, assembled=False):
    """WP-298's 2D non-associated DruckerPrager footing (test_ladruno_mpm_matrixfree.py), driven
    by the matrix-free solver: plastic history in the particle materials, a moving gridvel and its
    condForce, F-bar. `assembled`: the same footing on mode A's assembled solver (G-X)."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    E, nu = 1.0e7, 0.3
    K = E / (3.0 * (1.0 - 2.0 * nu))
    G = E / (2.0 * (1.0 + nu))
    ops.nDMaterial("DruckerPrager", 1, K, G, 2.0e4, 0.25, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1900.0)
    ops.mpm("grid", 1, "-origin", 0.0, 0.0, "-h", 0.25, "-cells", 10, 6, "-basis", "bspline2")
    ops.mpm("body", 1, "box", 0.0, 0.0, 2.5, 1.5, "-ppc", 2, "-mat", 1, "-rho", 1900.0)
    ops.mpm("fix", "xmin", "x")
    ops.mpm("fix", "xmax", "x")
    ops.mpm("fix", "ymin", "xy")
    ops.mpm("gravity", 0.0, -9.81)
    ops.mpm("massCutoff", 1.0e-6)
    ops.mpm("antiLocking", "fbar")
    ops.mpm("gridvel", "foot", "box", 0.75, 1.49, 1.75, 1.51, "v", 0.0, -0.25)
    if assembled:
        ops.mpm("mode", "implicit")
        footing_analysis(ops)
    else:
        ops.mpm("mode", "implicit", "-matrixFree")
        ops.mpm(*MF_SOLVER)


def footing_analysis(ops):
    ops.system(_system()); ops.numberer("RCM"); ops.constraints("Transformation")
    ops.test("NormUnbalance", 1.0e-8, 30); ops.algorithm("Newton")
    ops.integrator("Newmark", 0.5, 0.25); ops.analysis("Transient")


def mf_obs(ops):
    o = {f: _hex(ops.mpm("particleData", f)) for f in FIELDS}
    o["state"] = _hex(ops.mpm("particleResponse", "state"))
    for w in MF_INFO:
        o["info " + w] = int(ops.mpm("info", w))
    o["condForce foot"] = _hex(ops.mpm("condForce", "foot"))
    o["mfConfig"] = _lst(ops.mpm("debug", "matrixFreeConfig"))
    o["time"] = _hex(ops.getTime())
    return o


def _steps(ops, n):
    for _ in range(n):
        ops.mpm("analyze", 1, GMF_DT)


def gmf(ops, td, threads=1):
    """G-MF, at `threads` (ladrunoThreads, a process setting the pack does not carry: the
    uninterrupted run and every restored one run at the same count). Returns {role: observables at N} plus each restore's config and probe right after
    the restore. Roles: ref (0 -> N), wipe (save at K, wipe + restore, K -> N), inplace (save at
    K, restore in place at once), after (save at K, m more steps, restore in place, K -> N): these
    three rebuild the Domain (a host-only Domain never stamps a change: restoreProbe [1, 0]).
    live: `after` with a stray fixed node, so the restore reaches the live matrix-free host and
    releases its own materials (restoreProbe [1, P])."""
    out = {"saved_config": None, "after_restore": {}, "threads": int(ops.ladrunoThreads(threads))}
    for role in ("ref", "wipe", "inplace", "after", "live"):
        mf_footing(ops)
        if role == "live":
            stray_node(ops)
        if role == "ref":
            _steps(ops, GMF_N)
            out["ref"] = mf_obs(ops)
            continue
        _steps(ops, GMF_K)
        db = str(Path(td) / ("gmf_" + role))
        ops.database("File", db)
        saved_cfg = _lst(ops.mpm("debug", "matrixFreeConfig"))
        out["saved_config"] = out["saved_config"] or saved_cfg
        assert saved_cfg == out["saved_config"]
        saved_obs = mf_obs(ops)
        ops.save(GMF_K)
        if role == "wipe":
            ops.wipe()
            ops.model("basic", "-ndm", 2, "-ndf", 2)
            ops.database("File", db)
            ops.restore(GMF_K)
        else:
            if role in ("after", "live"):
                _steps(ops, GMF_M)
            ops.restore(GMF_K)
        out["after_restore"][role] = {
            "matrixFree": int(ops.mpm("info", "matrixFree")),
            "mfConfig": _lst(ops.mpm("debug", "matrixFreeConfig")),
            "probe": _lst(ops.mpm("debug", "restoreProbe")),
            "equals_saved": mf_obs(ops) == saved_obs,
        }
        # a restore on the wrong solver (the #1299 bug, mutant RSTNOMF) refuses to step: recorded,
        # so the gate fails on its assertions, not on a fixture error
        try:
            _steps(ops, GMF_N - GMF_K)
            out[role] = mf_obs(ops)
        except Exception as exc:
            out[role] = {"continuation failed": str(exc)}
    ops.wipe()
    ops.ladrunoThreads(1)
    return out


# --------------------------------------------------------------------------- #
#  G-X: restores in place ACROSS solvers (NeDo's review of #1305, item 3)      #
# --------------------------------------------------------------------------- #
def _x_obs(ops):
    o = {f: _hex(ops.mpm("particleData", f)) for f in FIELDS}
    o["state"] = _hex(ops.mpm("particleResponse", "state"))
    o["condForce foot"] = _hex(ops.mpm("condForce", "foot"))
    o["matrixFree"] = int(ops.mpm("info", "matrixFree"))
    o["mfConfig"] = _lst(ops.mpm("debug", "matrixFreeConfig"))
    o["time"] = _hex(ops.getTime())
    return o


def gx(ops, td):
    """(a) a live ASSEMBLED host that has stepped (it holds particle elements) restored in place
    from a v7 matrix-free pack; (b) a live MATRIX-FREE host restored in place from a v7 assembled
    pack. Each continues to N against the uninterrupted run of the pack's own solver; (a) must
    hold no particle element after the restore and save again cleanly."""
    out = {}
    for arm, src_assembled in (("a", False), ("b", True)):
        db = str(Path(td) / ("gx_" + arm))
        mf_footing(ops, assembled=src_assembled)          # the pack's own run: the reference
        _steps(ops, GMF_K)
        ops.database("File", db)
        ops.save(GMF_K)
        _steps(ops, GMF_N - GMF_K)
        ref = _x_obs(ops)
        mf_footing(ops, assembled=not src_assembled)      # the live host of the other solver
        _steps(ops, GMF_K + GMF_M)
        live_eles = len(ops.getEleTags())
        ops.database("File", db)
        ops.restore(GMF_K)
        r = {"live_eles": live_eles, "probe": _lst(ops.mpm("debug", "restoreProbe")),
             "eles_after_restore": len(ops.getEleTags()),
             "matrixFree_after_restore": int(ops.mpm("info", "matrixFree"))}
        if src_assembled:          # the matrix-free host never built an analysis: the user does
            footing_analysis(ops)
        _steps(ops, GMF_N - GMF_K)
        r["got"], r["ref"] = _x_obs(ops), ref
        r["eles_at_N"] = len(ops.getEleTags())
        with _cap() as cap:
            ops.database("File", db + "_again")
            try:
                ops.save(GMF_N)
                r["save_again"] = True
            except Exception:
                r["save_again"] = False
        r["save_text"] = cap.text[-600:]
        out[arm] = r
    ops.wipe()
    return out


# --------------------------------------------------------------------------- #
#  G-OLD                                                                       #
# --------------------------------------------------------------------------- #
def _assembled(ops):
    """WP-301's G4 mode-A model (test_ladruno_mpm_modef_restart.py::_mode_a), on the system
    LADRUNO_MPM_SYSTEM names."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.nDMaterial("ElasticIsotropic", 1, 1.0e3, 0.3)
    ops.mpm("grid", 1, "-origin", 0.0, 0.0, "-h", 0.5, "-cells", 6, 4, "-basis", "gimp")
    ops.mpm("mode", "quasiStatic")
    ops.mpm("body", 1, "box", 0.0, 0.0, 1.0, 1.0, "-ppc", 2, "-mat", 1, "-rho", 1.0)
    ops.mpm("fix", "ymin", "xy")
    ops.mpm("gravity", 0.0, -1.0)
    ops.timeSeries("Path", 7, "-time", 0.0, 1.0, 1.0e9, "-values", 0.0, 1.0, 1.0)
    ops.mpm("timeSeries", 7)
    _assembled_analysis(ops)


def _assembled_analysis(ops):
    ops.constraints("Plain"); ops.numberer("RCM"); ops.system(_system())
    ops.test("NormDispIncr", 1.0e-10, 25); ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.25); ops.analysis("Static")


def _a_obs(ops):
    o = {f: _hex(ops.mpm("particleData", f)) for f in ("x", "v", "sig", "F")}
    o["matrixFree"] = int(ops.mpm("info", "matrixFree"))
    o["mfConfig"] = _lst(ops.mpm("debug", "matrixFreeConfig"))
    return o


def _restore(ops, db, tag):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.database("File", db)
    ops.restore(tag)


def gold(ops, td):
    """G-OLD. (a) an assembled mode-A run saved as v7 (tag 1) and v6 (tag 2): both restore on the
    assembled solver, only v6 warns, and both continue alike. (b) a matrix-free host asked for v6
    writes v7 with a WARNING and restores matrix-free."""
    out = {}
    db = str(Path(td) / "gold_a")
    _assembled(ops)
    ops.mpm("analyze", 2, 0.25)
    ops.database("File", db)
    ops.save(1)                                   # v7, the current layout
    ops.mpm("debug", "packVersion", 6)
    ops.save(2)                                   # v6
    for tag in (1, 2):
        with _cap() as cap:
            _restore(ops, db, tag)
        r = {"warn": "carries no solver record" in cap.text, "text": cap.text[-600:]}
        r["restored"] = _a_obs(ops)
        _assembled_analysis(ops)
        ops.mpm("analyze", 2, 0.25)
        r["continued"] = _a_obs(ops)
        out["a%d" % tag] = r
    db = str(Path(td) / "gold_b")
    mf_footing(ops)
    _steps(ops, 2)
    cfg = _lst(ops.mpm("debug", "matrixFreeConfig"))
    ops.mpm("debug", "packVersion", 6)
    ops.database("File", db)
    with _cap() as cap:
        ops.save(1)
    b = {"save_warn": "the matrix-free solver needs version 7" in cap.text,
         "save_text": cap.text[-600:], "config": cfg}
    with _cap() as cap:
        _restore(ops, db, 1)
    b["restore_warn"] = "carries no solver record" in cap.text
    b["matrixFree"] = int(ops.mpm("info", "matrixFree"))
    b["mfConfig"] = _lst(ops.mpm("debug", "matrixFreeConfig"))
    out["b"] = b
    ops.wipe()
    return out


# --------------------------------------------------------------------------- #
#  The pre-WP-303 mode-A restore gates, for G-SCATTER                          #
# --------------------------------------------------------------------------- #
def existing(ops, td):
    """restart_bar and restart_footing (tests/mpm_implicit_cases.txt): the uninterrupted run, the
    wipe + restore run (ladruno_mpm_implicit_harness.run_python), and WP-301's restore without
    `wipe` after m more steps (test_ladruno_mpm_modef_restart.py::_MODEA_NOWIPE_CHILD)."""
    import ladruno_mpm_implicit_harness as H
    out = {}
    for name, m in (("restart_bar", 3), ("restart_footing", 5)):
        c = H.case_by_name(name)
        K, N, dt = c["restart"], H.num_steps(c), H.schedule_of(c)[0][0]
        res = {}
        for role in ("ref", "wipe", "nowipe"):
            ops.wipe()
            for n, a in H.model_commands(c):
                getattr(ops, n)(*H._py_args(a))
            for n, a in H.analysis_commands(c):
                getattr(ops, n)(*H._py_args(a))
            if role == "ref":
                for _ in range(N):
                    ops.mpm("analyze", 1, dt)
            else:
                for _ in range(K):
                    ops.mpm("analyze", 1, dt)
                db = str(Path(td) / ("ex_%s_%s" % (name, role)))
                ops.database("File", db)
                ops.save(K)
                if role == "wipe":
                    ops.wipe()
                    ops.model("basic", "-ndm", c["ndm"], "-ndf", c["ndm"])
                    ops.database("File", db)
                    ops.restore(K)
                    for n, a in H.analysis_commands(c):
                        getattr(ops, n)(*H._py_args(a))
                else:
                    for _ in range(m):
                        ops.mpm("analyze", 1, dt)
                    ops.restore(K)
                for _ in range(K, N):
                    ops.mpm("analyze", 1, dt)
            o = {f: _hex(ops.mpm("particleData", f)) for f in H.FIELDS_END}
            for w in ("g2p", "acceptedSteps", "retries", "domainChanges", "connectivityChanges"):
                o["info " + w] = int(ops.mpm("info", w))
            o["time"] = _hex(ops.getTime())
            res[role] = o
        out[name] = res
    ops.wipe()
    return out


def gf(ops, td):
    """G-F (critic finding 1 on #1305): a mode-F host with `mpm solver matrixFree` set (dormant:
    mode F never runs it) saves, restores after `wipe` with the flag and config, and continues bit
    for bit against the uninterrupted explicit run."""
    def build():
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 2)
        ops.nDMaterial("ElasticIsotropic", 1, 1.0e3, 0.3)
        ops.mpm("grid", 1, "-origin", 0.0, 0.0, "-h", 0.5, "-cells", 6, 4, "-basis", "gimp")
        ops.mpm("body", 1, "box", 0.0, 0.0, 1.0, 1.0, "-ppc", 2, "-mat", 1, "-rho", 1.0)
        ops.mpm("fix", "ymin", "xy")
        ops.mpm("gravity", 0.0, -1.0)
        ops.mpm("mode", "explicit")
        ops.mpm(*MF_SOLVER)

    def obs():
        return {f: _hex(ops.mpm("particleData", f)) for f in ("x", "v", "sig", "F")}

    out = {}
    build()
    ops.mpm("analyze", 10, 1.0e-3)
    out["ref"] = obs()
    build()
    out["mode"] = int(ops.mpm("info", "mode"))
    ops.mpm("analyze", 5, 1.0e-3)
    cfg = _lst(ops.mpm("debug", "matrixFreeConfig"))
    db = str(Path(td) / "gf")
    ops.database("File", db)
    ops.save(5)
    try:
        _restore(ops, db, 5)
        out["restored"] = True
        out["mfConfig"] = _lst(ops.mpm("debug", "matrixFreeConfig"))
        out["config"] = cfg
        ops.mpm("analyze", 5, 1.0e-3)
        out["got"] = obs()
    except Exception as exc:
        out["restored"] = False
        out["error"] = str(exc)
    ops.wipe()
    return out


GATES = {"gmf": gmf, "gold": gold, "existing": existing, "gx": gx, "gf": gf}


def main(argv):
    from _testbed import ops
    td, names = argv[0], argv[1:]
    res = {"build": str(ops.ladrunoBuild()), "system": _system()}
    for n in names:
        res[n] = GATES[n](ops, td)
    print("MFR " + json.dumps(res), flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
