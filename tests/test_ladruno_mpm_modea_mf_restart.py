"""WP-303 (issue #1299): the mode-A database restart of WP-298's matrix-free solver.

Pack v7 carries `useMatrixFree`, every MFConfig field and the matrix-free counters; a matrix-free
host sends its particle materials after the payload, as mode F does (it has no particle
elements). Gates, pre-registered on PR #1305 before the code:

* G-MF -- a matrix-free footing saved at K of N, restored with `wipe`, in place at once, and in
  place after m more steps: each continues bit for bit against the uninterrupted run, reports the
  matrix-free solver active after the restore, and has the saved MFConfig, element for element.
* G-OLD -- an assembled mode-A pack v6 restores on the assembled solver with the WARNING and
  continues like a v7 save of the same state; a matrix-free host asked for v6 writes v7 with a
  WARNING and restores matrix-free.
* G-SCATTER -- G-MF, G-OLD and the pre-WP-303 mode-A restore gates on `system Pardiso`, once with
  `LADRUNO_FAST_SCATTER=0 LADRUNO_BULK_GRAPH=0` and once with the defaults: bit-equal, and the
  fast-scatter plan provably built in the default process. Pardiso only (Zone-A's Ubuntu runner
  has no MKL): skipped there.
* G-MUT -- the RSTNOMF mutant (family MPM, code 10) turns G-MF red (run by hand, issue #1300).
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import pytest

TESTS = Path(__file__).resolve().parent
sys.path.insert(0, str(TESTS))
import ladruno_mpm_modea_mf_restart_harness as M  # noqa: E402

pytestmark = pytest.mark.zone_a


def _ops():
    try:
        from _testbed import ops
    except Exception as exc:  # pragma: no cover - environment
        pytest.skip(f"opensees module not importable: {exc}")
    if not hasattr(ops, "mpm"):
        pytest.skip("this opensees build has no `mpm` command")
    return ops


_HW = []


def _hw():
    if not _HW:
        ops = _ops()
        _HW.append(int(ops.ladrunoThreads(1024)))
        ops.ladrunoThreads(1)
    return _HW[0]


# NeDo's review (item 2): ladrunoThreads is a process setting the pack does not carry, so G-MF is
# bit for bit at one thread count before and after the save: run at 1 and at 4, each against the
# uninterrupted run at the same count.
@pytest.fixture(scope="module", params=[1, 4], ids=["t1", "t4"])
def gmf(request, tmp_path_factory):
    if request.param > _hw():
        pytest.skip(f"{request.param} threads asked, the machine has {_hw()}")
    r = M.gmf(_ops(), str(tmp_path_factory.mktemp("gmf")), threads=request.param)
    assert r["threads"] == request.param
    return r


@pytest.fixture(scope="module")
def gx(tmp_path_factory):
    return M.gx(_ops(), str(tmp_path_factory.mktemp("gx")))


@pytest.fixture(scope="module")
def gold(tmp_path_factory):
    return M.gold(_ops(), str(tmp_path_factory.mktemp("gold")))


def test_gmf_reference_is_matrix_free(gmf):
    """Preconditions: the uninterrupted run is the matrix-free solver with the non-default config,
    iterated (Newton and Krylov counters > 0), and plastic (the footing yields)."""
    ref = gmf["ref"]
    assert ref["info matrixFree"] == 1
    assert ref["mfConfig"] == gmf["saved_config"]
    assert ref["mfConfig"][:1] == [1.0] and ref["mfConfig"][8] == 1.0e-11
    assert ref["mfConfig"][11] == 30 and ref["mfConfig"][12] == 6 and ref["mfConfig"][15] == 0.0
    assert ref["mfConfig"][2:5] == [0.6, 0.3025, 1.0]
    assert ref["info mfNewtonIters"] > 0 and ref["info mfKrylovIters"] > 0
    assert ref["info acceptedSteps"] == M.GMF_N


ROLES = ["wipe", "inplace", "after", "live"]


@pytest.mark.parametrize("role", ROLES)
def test_gmf_restore_continues_bit_for_bit(gmf, role):
    """G-MF: every observable at N -- particle fields, material state, the condForce, the time,
    the matrix-free counters and the config -- equals the uninterrupted run's, bit for bit."""
    for key, val in gmf["ref"].items():
        assert gmf[role][key] == val, (role, key)


@pytest.mark.parametrize("role", ROLES)
def test_gmf_restore_reports_matrix_free_and_its_config(gmf, role):
    """G-MF: right after the restore, before any step, the matrix-free solver is active and the
    MFConfig is the saved one element for element (not only the results); the restored state is
    the saved state."""
    r = gmf["after_restore"][role]
    assert r["matrixFree"] == 1, r
    assert r["mfConfig"] == gmf["saved_config"], r
    assert r["equals_saved"], r


def test_gmf_live_arm_reaches_the_live_host(gmf):
    """G-MF `live` (critic finding 3): the restore reached the live matrix-free host and released
    its own materials ([1, P]); the other in-place arms rebuild the Domain ([1, 0])."""
    probe = gmf["after_restore"]["live"]["probe"]
    assert probe[0] == 1.0 and probe[1] > 0, probe
    for role in ("inplace", "after"):
        assert gmf["after_restore"][role]["probe"] == [1.0, 0.0], role


@pytest.fixture(scope="module")
def gf(tmp_path_factory):
    return M.gf(_ops(), str(tmp_path_factory.mktemp("gf")))


def test_gf_mode_f_host_with_dormant_matrix_free_flag_restores(gf):
    """G-F (critic finding 1): a mode-F host with the matrix-free flag set (dormant) saves and
    restores, keeps the flag and config, and continues bit for bit."""
    assert gf["mode"] == 0
    assert gf["restored"], gf.get("error")
    assert gf["mfConfig"] == gf["config"] and gf["mfConfig"][0] == 1.0
    assert gf["got"] == gf["ref"]


def test_gx_a_assembled_host_restored_from_matrix_free_pack(gx):
    """G-X (a), NeDo's review item 3: a live assembled host that has stepped (it holds particle
    elements) restored in place from a v7 matrix-free pack: no particle element after the
    restore or at N, the matrix-free solver active, bit for bit against the matrix-free run, and
    the next save goes through."""
    a = gx["a"]
    assert a["live_eles"] > 0, "VACUOUS: the live assembled host held no particle element"
    assert a["eles_after_restore"] == 0 and a["eles_at_N"] == 0, a
    assert a["matrixFree_after_restore"] == 1
    assert a["got"] == a["ref"]
    assert a["save_again"], a["save_text"]
    assert "holds particle elements" not in a["save_text"], a["save_text"]


def test_gx_b_matrix_free_host_restored_from_assembled_pack(gx):
    """G-X (b): a live matrix-free host restored in place from a v7 assembled pack: the particle
    elements come back with the Domain, the run continues on the assembled solver bit for bit
    against the assembled run, and saves again."""
    b = gx["b"]
    assert b["live_eles"] == 0
    assert b["eles_after_restore"] > 0 and b["eles_at_N"] > 0, b
    assert b["matrixFree_after_restore"] == 0 and b["got"]["matrixFree"] == 0
    assert b["got"] == b["ref"]
    assert b["save_again"], b["save_text"]


def test_gold_v6_assembled_warns_and_matches_v7(gold):
    """G-OLD (a): the v6 pack restores on the assembled solver with the WARNING, the v7 one with
    none, and both continue alike, bit for bit."""
    a7, a6 = gold["a1"], gold["a2"]
    assert a6["warn"], a6["text"]
    assert not a7["warn"], a7["text"]
    for r in (a6, a7):
        assert r["restored"]["matrixFree"] == 0
        assert r["continued"]["matrixFree"] == 0
    assert a6["restored"] == a7["restored"]
    assert a6["continued"] == a7["continued"]


def test_gold_mf_host_v6_request_writes_v7(gold):
    """G-OLD (b): a matrix-free host asked for v6 writes v7 with a WARNING; it restores
    matrix-free with its config and no old-pack WARNING."""
    b = gold["b"]
    assert b["save_warn"], b["save_text"]
    assert not b["restore_warn"]
    assert b["matrixFree"] == 1
    assert b["mfConfig"] == b["config"]


# --------------------------------------------------------------------------- #
#  G-SCATTER                                                                   #
# --------------------------------------------------------------------------- #
def _has_pardiso():
    ops = _ops()
    ops.wipe()
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    try:
        ops.system("Pardiso")
        return True
    except Exception:
        return False
    finally:
        ops.wipe()


def _child(tmp, env_extra):
    from _testbed.subprocess_run import run_python_script
    script = ("import sys; sys.path.insert(0, %r); import ladruno_mpm_modea_mf_restart_harness as M;"
              " M.main(sys.argv[1:])" % str(TESTS))
    saved = {k: os.environ.get(k) for k in env_extra}
    os.environ.update(env_extra)
    try:
        rc, out = run_python_script(script, cwd=str(tmp), timeout=1800, merge_stderr=True,
                                    argv=(str(tmp), "gmf", "gold", "existing", "gx", "gf"))
    finally:
        for k, v in saved.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v
    line = next((ln for ln in out.splitlines() if ln.startswith("MFR ")), None)
    assert rc == 0 and line is not None, out[-3000:]
    return json.loads(line[len("MFR "):]), out


def _strip_text(r):
    """The captured stderr tails carry the stats lines of one process only: not observables."""
    for k in ("a1", "a2"):
        r["gold"][k].pop("text", None)
    r["gold"]["b"].pop("save_text", None)
    for arm in ("a", "b"):
        r["gx"][arm].pop("save_text", None)
    return r


def test_gscatter_fast_scatter_and_bulk_graph_change_no_bit(tmp_path):
    """G-SCATTER: the mode-A restore gates on Pardiso, with the fast scatter and the bulk graph
    off and on (each a fresh process: the switches are read once), give the same bits; each
    process's restores equal its own uninterrupted runs; the default process built the plan."""
    _ops()
    if not _has_pardiso():
        pytest.skip("Pardiso needs MKL (Zone-A's Ubuntu runner has none, BUILD_GOTCHAS 4c)")
    base = {"LADRUNO_MPM_SYSTEM": "Pardiso", "LADRUNO_FAST_SCATTER_STATS": "1"}
    (tmp_path / "off").mkdir()
    (tmp_path / "on").mkdir()
    off, off_text = _child(tmp_path / "off", dict(base, LADRUNO_FAST_SCATTER="0",
                                                  LADRUNO_BULK_GRAPH="0"))
    on, on_text = _child(tmp_path / "on", dict(base, LADRUNO_FAST_SCATTER="1",
                                               LADRUNO_BULK_GRAPH="1"))
    assert off["system"] == on["system"] == "Pardiso"
    assert "fastScatter: nFE=" in on_text, "VACUOUS: the default process never built a plan"
    assert "fastScatter: nFE=" not in off_text, "the kill switch did not hold"
    for r in (off, on):
        for name, res in r["existing"].items():
            for role in ("wipe", "nowipe"):
                assert res[role] == res["ref"], (name, role)
        for role in ROLES:
            assert r["gmf"][role] == r["gmf"]["ref"], role
        for arm in ("a", "b"):
            assert r["gx"][arm]["got"] == r["gx"][arm]["ref"], arm
    assert _strip_text(off) == _strip_text(on)
