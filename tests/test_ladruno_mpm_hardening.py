"""WP-306 (program #1075): MPM hardening -- two silent wrong answers made loud. The pre-registered
gates are the WP-306 section of .claude/skills/ladruno-mpm/references/wp-briefs.md; #1109 (H1)
needs no code and is pinned by tests/test_ladruno_mpm_soil_gridvel.py.

* H2 / H2c (#1128) -- `mpm gridvel ... translate|track <axis>` with neither `start` nor `profile`
  stored the absent start (-1e300), so the box moved by v x 1e300 and prescribed nothing. It is
  refused now, in mode F and mode A, from Python and from classic Tcl, and nothing is registered
  (the same name is accepted next). The controls -- `translate` + `profile`, `track` + `start`, a
  fixed box with no `start` -- are accepted as before.
* H3 (#1128) -- a restart pack written before WP-306 can still hold such a gridvel: a mode-F save
  whose stored start is patched to -1e300 restores, and `mpm analyze` refuses it, naming it.
* H4 / H4c (#1301) -- a mode-A restore without `wipe` after steps rebuilds the Domain
  (Domain::recvSelf's clearAll), which deletes the user's Parameters and recorders. It now
  prints one WARNING naming every Parameter tag and the recorder count; `wipe` + restore stays
  quiet; and the continuation still equals the uninterrupted run bit for bit.

Mutants (family MPM, run by hand, #1300): GVSTARTLESS (11) turns H2 and H3 red, RSTSILENT (12)
turns H4 red.
"""
from __future__ import annotations

import json
import os
import re
import struct
import subprocess
import sys
from pathlib import Path

import pytest

TESTS = Path(__file__).resolve().parent
REPO = TESTS.parent
sys.path.insert(0, str(TESTS))

pytestmark = pytest.mark.zone_a

MODES = ["F", "A"]
KINDS = ["translate", "track"]


def _ops():
    try:
        from _testbed import ops
    except Exception as exc:  # pragma: no cover - environment
        pytest.skip(f"opensees module not importable: {exc}")
    if not hasattr(ops, "mpm"):
        pytest.skip("this opensees build has no `mpm` command")
    return ops


def _l(v):
    return [float(x) for x in (v if isinstance(v, (list, tuple)) else [v])]


def _block(ops, mode):
    """The 232k block (test_ladruno_mpm_soil_gridvel.py) in mode F or mode A."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.nDMaterial("ElasticIsotropic", 1, 100.0, 0.3)
    ops.mpm("grid", 232, "-origin", 0.0, -2.0, "-h", 0.5, "-cells", 4, 8)
    if mode == "A":
        ops.mpm("mode", "quasiStatic")
    ops.mpm("body", 1, "box", 0.5, 0.5, 1.5, 1.5, "-ppc", 2, "-mat", 1, "-rho", 1.0)


BOX = ["box", -1.0, -3.0, 3.0, 3.0, "v", 0.0, -0.1]


# --------------------------------------------------------------------------- #
#  H2 / H2c: the refusal at `mpm gridvel`                                     #
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize("kind", KINDS)
@pytest.mark.parametrize("mode", MODES)
def test_h2_startless_gridvel_refused(mode, kind, capfd):
    """H2: `translate y` / `track y` with neither `start` nor `profile` raises and names both;
    nothing is registered, so the same name with a `start` is accepted next."""
    ops = _ops()
    _block(ops, mode)
    capfd.readouterr()
    with pytest.raises(Exception):
        ops.mpm("gridvel", "g", *BOX, kind, "y")
    err = capfd.readouterr().err
    assert "start" in err and "profile" in err and "#1128" in err, err
    ops.mpm("gridvel", "g", *BOX, "start", 0.0, kind, "y")      # no 'a gridvel named g exists'
    ops.wipe()


@pytest.mark.parametrize("mode", MODES)
def test_h2c_controls_accepted(mode):
    """H2c: `translate` + `profile`, `track` + `start 0.0` and a fixed box with no `start` (no
    `track`, no `translate`) are accepted as before; so is a `track` box with no `start` whose
    moving component is 0 (`track x`, v_x = 0) or free (`track y`, `v 0.0 free`): it never
    moves (0 x 1e300 = 0), so it was exact before the refusal and is not startless."""
    ops = _ops()
    _block(ops, mode)
    ops.mpm("gridvel", "tp", *BOX, "profile", 0.1, 0.2, 1.0, "translate", "y")
    ops.mpm("gridvel", "ts", *BOX, "start", 0.0, "track", "y")
    ops.mpm("gridvel", "fx", *BOX)
    ops.mpm("gridvel", "zx", *BOX, "track", "x")                     # v_x = 0: never moves
    ops.mpm("gridvel", "fy", "box", -1.0, -3.0, 3.0, 3.0, "v", 0.0, "free", "track", "y")
    ops.wipe()


def test_h2_explicit_sentinel_start_refused(capfd):
    """H2: an explicit `start -1e300` (the absent-start sentinel) is refused at `mpm gridvel`,
    with the name left free; an explicit finite start such as -1e298 stays accepted."""
    ops = _ops()
    _block(ops, "F")
    capfd.readouterr()
    with pytest.raises(Exception):
        ops.mpm("gridvel", "g", *BOX, "start", -1.0e300, "track", "y")
    err = capfd.readouterr().err
    assert "finite time" in err, err
    ops.mpm("gridvel", "g", *BOX, "start", -1.0e298, "track", "y")
    ops.wipe()


def _tcl_exe():
    exe = os.environ.get("LADRUNO_TCL_EXE")
    if exe:
        return exe if Path(exe).exists() else None
    cand = REPO / "dist" / "bin" / ("OpenSees.exe" if os.name == "nt" else "OpenSees")
    return str(cand) if cand.exists() else None


_H2_DECK = r"""
foreach mode {F A} {
  foreach kind {translate track} {
    wipe
    model basic -ndm 2 -ndf 2
    nDMaterial ElasticIsotropic 1 100.0 0.3
    mpm grid 232 -origin 0.0 -2.0 -h 0.5 -cells 4 8
    if {$mode == "A"} { mpm mode quasiStatic }
    mpm body 1 box 0.5 0.5 1.5 1.5 -ppc 2 -mat 1 -rho 1.0
    set rc1 [catch {mpm gridvel g box -1.0 -3.0 3.0 3.0 v 0.0 -0.1 $kind y} m1]
    set rc2 [catch {mpm gridvel g box -1.0 -3.0 3.0 3.0 v 0.0 -0.1 start 0.0 $kind y} m2]
    puts "H2TCL $mode $kind $rc1 $rc2"
    flush stdout
  }
}
wipe
puts "DECK-DONE"
flush stdout
"""


def test_h2_tcl_startless_gridvel_refused(tmp_path):
    """H2, classic Tcl: the four cases in one deck through OpenSees.exe -- each startless
    `gridvel` is caught (catch returns 1), the same name with a `start` is accepted (0)."""
    exe = _tcl_exe()
    if exe is None:
        pytest.skip("no OpenSees.exe (dist/bin or LADRUNO_TCL_EXE)")
    deck = tmp_path / "h2.tcl"
    deck.write_text(_H2_DECK, encoding="utf-8")
    env = dict(os.environ, LADRUNO_OPENSEES_QUIET="1")
    proc = subprocess.run([exe, str(deck)], capture_output=True, text=True, timeout=600, env=env,
                          cwd=str(tmp_path), stdin=subprocess.DEVNULL, check=False)
    out = proc.stdout + "\n" + proc.stderr
    assert "DECK-DONE" in out, out[-4000:]
    rows = {tuple(ln.split()[1:3]): tuple(ln.split()[3:5])
            for ln in out.splitlines() if ln.startswith("H2TCL ")}
    assert set(rows) == {(m, k) for m in MODES for k in KINDS}, out[-4000:]
    for key, rc in rows.items():
        assert rc == ("1", "0"), (key, rc, out[-4000:])
    assert out.count("#1128") >= 4, out[-4000:]


# --------------------------------------------------------------------------- #
#  H3: a restored pre-WP-306 record                                           #
# --------------------------------------------------------------------------- #

START = 1234.5678          # a unique double: finds the gridvel's start in the .VECs. files


def _db_files(db):
    d = Path(db)
    return [f for f in d.parent.glob(d.name + "*") if f.is_file()]


def _restore_f(ops, db):
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.database("File", db)
    ops.restore(1)


def test_h3_restored_startless_gridvel_refused_at_analyze(tmp_path, capfd):
    """H3: a mode-F save (before the first step, WP-301 D5) with `track y start 1234.5678`; the
    unpatched pack restores and steps (control). The stored start is then patched to -1e300 --
    the form a pack written before WP-306 holds -- and restored after `wipe`: `mpm analyze`
    refuses and names the gridvel."""
    ops = _ops()
    db = str(tmp_path / "db")
    _block(ops, "F")
    ops.mpm("gridvel", "lid", "box", -1.0, 2.6, 3.0, 1.0e9, "v", 0.0, -0.1, "start", START,
            "track", "y")
    ops.database("File", db)
    ops.save(1)
    ops.wipe()                                         # the datastore closes its files
    _restore_f(ops, db)                                # control: the record as saved runs
    ops.mpm("analyze", 1, 0.01)
    ops.wipe()
    needle = struct.pack("<d", START)
    hits = []
    for f in _db_files(db):
        b = f.read_bytes()
        at = b.find(needle)
        while at >= 0:
            hits.append((f, at))
            at = b.find(needle, at + 1)
    assert len(hits) == 1, f"the gridvel start must be found exactly once, found {hits}"
    f, at = hits[0]
    b = bytearray(f.read_bytes())
    b[at:at + 8] = struct.pack("<d", -1.0e300)         # cmdGridVel's absent-start sentinel
    f.write_bytes(bytes(b))
    _restore_f(ops, db)
    capfd.readouterr()
    with pytest.raises(Exception):
        ops.mpm("analyze", 1, 0.01)
    err = capfd.readouterr().err
    assert "ERROR mpm analyze" in err and "gridvel 'lid'" in err and "#1128" in err, err
    ops.wipe()


# --------------------------------------------------------------------------- #
#  H4 / H4c: the rebuild warning (#1301)                                      #
# --------------------------------------------------------------------------- #

# The G4 child of tests/test_ladruno_mpm_modef_restart.py (test_g4_mode_a_restore_without_wipe_
# after_steps), with a Parameter (7001, blank) and a recorder issued in every role before the
# first step, and per-role markers around each restore so the WARNING is attributed to its role.
# The recorder records a node tag no grid node takes (time only): it caches no grid-node pointer.
_H4_CHILD = r"""
import json, os, sys
sys.path.insert(0, {tests!r})
import ladruno_mpm_implicit_harness as H
from _testbed import ops
c = H.case_by_name({name!r})
K, N, dt, L = c["restart"], H.num_steps(c), H.schedule_of(c)[0][0], H._as_list
def run(cmds):
    for n, a in cmds:
        getattr(ops, n)(*H._py_args(a))
def step(a, b):
    for _ in range(a, b):
        ops.mpm("analyze", 1, dt)
def obs():
    o = {{f: L(ops.mpm("particleData", f)) for f in H.FIELDS_END}}
    for w in ("g2p", "acceptedSteps", "retries", "domainChanges", "connectivityChanges"):
        o["info " + w] = int(ops.mpm("info", w))
    o["info dtHistory"] = L(ops.mpm("info", "dtHistory"))
    o["info materials"] = L(ops.mpm("info", "materials"))
    o["state"] = L(ops.mpm("particleResponse", "state"))
    o["patterns"] = list(ops.getPatterns())
    o["time"] = ops.getTime()
    o["loadFactor"] = [ops.getLoadFactor(t) for t in ops.getPatterns()]
    o["nodes"] = list(ops.getNodeTags())
    o["elements"] = list(ops.getEleTags())
    o["fixed"] = sorted(ops.getFixedNodes())
    return o
def update7001():
    try:
        ops.updateParameter(7001, 1.0)
        return "ok"
    except Exception:
        return "raised"
out = {{"update": {{}}}}
for role in ("ref", "wipe", "nowipe"):
    ops.wipe()
    run(H.model_commands(c)); run(H.analysis_commands(c))
    ops.parameter(7001)
    ops.recorder("Node", "-file", os.path.join({td!r}, role + "_rec.out"), "-time",
                 "-node", 2000000000, "-dof", 1, "disp")
    if role == "ref":
        step(0, N)
    else:
        step(0, K)
        db = os.path.join({td!r}, role)
        ops.database("File", db)
        ops.save(K)
        if role == "wipe":
            ops.wipe(); ops.model("basic", "-ndm", c["ndm"], "-ndf", c["ndm"])
            ops.database("File", db)
            print("H4-RESTORE-BEGIN wipe", flush=True)
            ops.restore(K)
            print("H4-RESTORE-END wipe", flush=True)
            run(H.analysis_commands(c))
        else:
            step(K, K + {m})                 # mode-A steps re-seed the elements: a Domain change
            print("H4-RESTORE-BEGIN nowipe", flush=True)
            ops.restore(K)
            print("H4-RESTORE-END nowipe", flush=True)
            out["probe"] = L(ops.mpm("debug", "restoreProbe"))
            out["paramTags"] = [int(t) for t in L(ops.getParamTags())]
        step(K, N)
    out[role] = obs()
    out["update"][role] = update7001()
print("H4 " + json.dumps(out), flush=True)
"""

_WARN = "WARNING Domain::recvSelf"


def _h4_run(tmp_path, name="restart_bar", m=3):
    _ops()
    from _testbed.subprocess_run import run_python_script
    rc, out = run_python_script(_H4_CHILD.format(tests=str(TESTS), td=str(tmp_path), name=name,
                                                 m=m),
                                cwd=str(tmp_path), timeout=900, merge_stderr=True)
    line = next((ln for ln in out.splitlines() if ln.startswith("H4 ")), None)
    assert rc == 0 and line is not None, out[-3000:]
    return out, json.loads(line[len("H4 "):])


def _window(out, role):
    a = out.index("H4-RESTORE-BEGIN " + role)
    b = out.index("H4-RESTORE-END " + role)
    return out[a:b]


@pytest.fixture(scope="module")
def h4(tmp_path_factory):
    return _h4_run(tmp_path_factory.mktemp("h4"))


def test_h4_restore_without_wipe_warns(h4):
    """H4: the no-`wipe` restore after steps rebuilds the Domain (restoreProbe [1, 0]) and prints
    one WARNING naming Parameter 7001 and the recorder it deletes; `updateParameter 7001`
    afterwards errors (it succeeds on the uninterrupted run)."""
    out, r = h4
    assert r["probe"] == [1.0, 0.0], r["probe"]
    assert out.count(_WARN) == 1, out[-3000:]
    win = _window(out, "nowipe")
    assert _WARN in win, win[-3000:]
    warn = next(ln for ln in win.splitlines() if _WARN in ln)
    assert re.search(r"\(tags[^)]*\b7001\b", warn), warn
    mrec = re.search(r"(\d+) recorder\(s\)", warn)
    assert mrec is not None and int(mrec.group(1)) >= 1, warn
    assert 7001 not in r["paramTags"], r["paramTags"]
    assert r["update"]["ref"] == "ok", r["update"]
    assert r["update"]["nowipe"] == "raised", r["update"]


def test_h4c_wipe_restore_quiet_and_bit_identical(h4):
    """H4c: `wipe` + restore of the same save prints no such WARNING, and both continuations
    equal the uninterrupted run bit for bit with the Parameter and recorder present (the G4
    row's identity)."""
    out, r = h4
    assert _WARN not in _window(out, "wipe"), _window(out, "wipe")[-3000:]
    for key in r["ref"]:
        assert r["wipe"][key] == r["ref"][key], ("wipe", key)
        assert r["nowipe"][key] == r["ref"][key], ("nowipe", key)
