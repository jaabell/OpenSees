"""WP-301: the mode-F restart harness (tests/test_ladruno_mpm_modef_restart.py).

A *plan* is a JSON-able deck: the set-up commands, the step size rule, the save step K and the
end step N, the thread counts, and what to observe. Every run happens in a child process (a
Python child, or a classic-Tcl `OpenSees.exe`), so the thread count, SANISAND's class-wide flag
and every other process-global start clean, and the parent only compares.

Roles (the restart shapes of Ladruno_implementation/301_mpm_modef_restart_design.md section 7):

* ``ref``     -- uninterrupted: K steps, observe the host, N - K steps observing every step;
* ``one``     -- one process: K steps, save, wipe, restore, observe, continue (shapes 1 and 3);
* ``save`` + ``restore`` -- two processes (shapes 2 and 4);
* ``nowipe``  -- K steps, save, N - K steps, `restore` WITHOUT `wipe`, observe, continue (Q7);
* ``reset``   -- K steps, save, wipe, restore, `mpm reset` + `setTime 0`, then N steps as a
  fresh epoch (Q7).

The observables are the frozen list of the design note section 7 with Round-1 Q2 and Q4 applied:
at the restore point the host-held items only (``host``); after every continued step the host
items plus the material-derived ones (``all``: `particleData sigZZ`, `particleResponse <tok>`,
route S's `info gridPressure`), or the material-derived ones alone (``material``, for G2's 2500
continued steps) with ``all`` at the last step. Each observable is reduced to its length and a
digest of its raw float64 bytes (Python: sha256; Tcl: crc32 + adler32 of `binary format d*`),
so "equal" means bit for bit, -0.0 differs from 0.0 and NaN never passes. Each engine is compared
with itself, never Tcl with Python.
"""
from __future__ import annotations

import json
import os
import struct
import subprocess
import tempfile
from pathlib import Path

TESTS = Path(__file__).resolve().parent
REPO = TESTS.parent

HOST = 232

# 1. `mpm particleData <f>`, every field the host exposes (OPS_LadrunoMPM.cpp particleField +
# antiLocking); sigZZ is material-derived (steps only, Q2)
PFIELDS = ("id", "body", "mat", "m", "V0", "V", "x", "v", "a", "lp", "F", "R", "sig", "sigHat",
           "epsHat", "sig0", "p", "pd", "pdd", "antiLocking")
# 4. the counters (`mpm info <w>`, ints)
INFO_INT = ("numParticles", "epoch", "basis", "antiLocking", "mode", "g2p", "acceptedSteps",
            "retries", "domainChanges", "connectivityChanges", "gridNodes", "matrixFree")
# 2. the union of the admitted materials' setResponse tokens (one spelling per alias); a token
# is observed when at least one particle answers it (`particleResponse -size`)
RESPONSE_TOKENS = tuple(dict.fromkeys((
    "stress", "strain", "tangent", "Damage", "TempAndElong",                      # NDMaterial
    "state", "ladrunoBranch", "ladrunoTangent",                                     # DruckerPrager
    "backStress", "plasticStrain", "equivalentPlasticStrain", "damage", "failed", "Y",   # LadrunoJ2
    "internal", "plasticShearStrain", "preconsolidationPressure", "voidRatio",    # LadrunoHS
    "regime", "activeSurface", "capParams", "G_sec", "G_tan", "smallStrainModulus",
    "tangentMode", "implexError", "K0nc", "updateRefusals", "strengthReduction",
    "substepStats", "implexClock",
    "alpha", "fabric", "alpha_in", "estrains", "pstrains", "substeps",             # SANISAND
    "avgImplexError", "implexDetail", "implexRefusals", "psi", "yieldDistance",
    "implexGuards", "cppmOptions", "sasOptions", "commitStats", "sasStats", "dualTangent",
    "consistentTangent", "continuumTangent", "elasticTangent", "dualTangentStats",
    "tangentEP")))


def plan(name, setup, dt, K, N, *, ndm=2, threads=None, threads_after="same", staged=(),
         per_step="all", two_phase=(), route_s=False, gridvels=(), pre=()):
    """A plan. `setup`: [(cmd, [args])], a list arg is a Tcl list / flattened in Python.
    `dt`: a float, ("crit", f) = f x `mpm criticalTimeStep` at each step's start, or
    ("pencil", f) = f x `mpm criticalTimeStep drainedPencil`. `staged`: [(k, [(cmd, args)])],
    run after step k (k < K: part of the saved state; never after K). `pre`: [(label, [mpm
    args])], read raw at step K (the preconditions)."""
    assert all(k < K for k, _ in staged), "a staged command after the save is not supported"
    return {"name": name, "ndm": ndm, "setup": [[c, list(a)] for c, a in setup],
            "dt": list(dt) if isinstance(dt, tuple) else dt, "K": K, "N": N,
            "threads": threads,
            "threads_after": threads if threads_after == "same" else threads_after,
            "staged": [[k, [[c, list(a)] for c, a in cmds]] for k, cmds in staged],
            "per_step": per_step, "two_phase": list(two_phase), "route_s": route_s,
            "gridvels": list(gridvels), "pre": [[lab, list(a)] for lab, a in pre]}


# --------------------------------------------------------------------------- #
#  The Python child                                                            #
# --------------------------------------------------------------------------- #
_CHILD = r'''
import hashlib, json, struct, sys
sys.path.insert(0, sys.argv[1])
from _testbed import ops
cfg = json.loads(sys.argv[2])
P, role, db = cfg["plan"], cfg["role"], cfg.get("db")
HOST = %(host)d
PFIELDS = %(pfields)r
INFO_INT = %(info_int)r
TOKENS = %(tokens)r
RAW = ("particleData x", "particleData v", "particleData sig", "particleData body",
       "particleData m", "debug contact")


def flat(a):
    out = []
    for x in a:
        if isinstance(x, list):
            out.extend(x)
        else:
            out.append(x)
    return out


def lst(v):
    if v is None:
        return []
    if isinstance(v, (list, tuple)):
        return [float(x) for x in v]
    return [float(v)]


def dig(v):
    b = struct.pack("<%%dd" %% len(v), *v)
    return "%%d:%%s" %% (len(v), hashlib.sha256(b).hexdigest()[:32])


def q(*a):
    try:
        return lst(ops.mpm(*a))
    except Exception as exc:          # an observable that errors is itself observed
        return [float("nan"), float(len(str(exc)))]


def run_cmds(cmds):
    for c, a in cmds:
        getattr(ops, c)(*flat(a))


def threads(n):
    if n is not None:
        ops.ladrunoThreads(int(n))


def dt_now():
    d = P["dt"]
    if isinstance(d, list):
        if d[0] == "crit":
            return d[1] * lst(ops.mpm("criticalTimeStep"))[0]
        return d[1] * lst(ops.mpm("criticalTimeStep", "drainedPencil"))[0]
    return float(d)


tok_cache = []


def tokens():
    if not tok_cache:
        keep = []
        for t in TOKENS:
            try:
                s = lst(ops.mpm("particleResponse", "-size", t))
            except Exception:
                continue
            if any(z > 0 for z in s):
                keep.append(t)
        tok_cache.append(keep)
    return tok_cache[0]


def observe(kind, raw=False):
    o = {}
    if kind in ("host", "all"):
        for f in PFIELDS:
            o["particleData " + f] = q("particleData", f)
        o["getLoadFactor"] = [float(ops.getLoadFactor(HOST))]
        o["getTime"] = [float(ops.getTime())]
        o["info time"] = q("info", "time")
        for w in INFO_INT:
            o["info " + w] = q("info", w)
        o["info antiLockingCounts"] = q("info", "antiLockingCounts")
        o["debug aborted"] = q("debug", "aborted")
        o["info dtHistory"] = q("info", "dtHistory")
        o["info materials"] = q("info", "materials")
        o["info summary"] = q("info", "summary")
        o["criticalTimeStep"] = q("criticalTimeStep")
        o["debug contact"] = q("debug", "contact")
        o["debug contact rows"] = q("debug", "contact", "rows")
        o["debug contact nodes"] = q("debug", "contact", "nodes")
        o["debug contact grid"] = q("debug", "contact", "grid")
        for b in P["two_phase"]:
            o["info twoPhase %%d" %% b] = q("info", "twoPhase", b)
        if P["route_s"]:
            o["criticalTimeStep drainedPencil"] = q("criticalTimeStep", "drainedPencil")
        for g in P["gridvels"]:
            o["condForce " + g] = q("condForce", g)
    if kind in ("all", "material"):
        o["particleData sigZZ"] = q("particleData", "sigZZ")
        for t in tokens():
            o["particleResponse " + t] = q("particleResponse", t)
        if P["route_s"]:
            o["info gridPressure"] = q("info", "gridPressure")
    out = {k: dig(v) for k, v in o.items()}
    if raw:
        out["_raw"] = {k: struct.pack("<%%dd" %% len(o[k]), *o[k]).hex() for k in RAW if k in o}
    return out


res = {"build": ops.ladrunoBuild(), "obs": {}, "pre": {}, "thr": None, "err": ""}
staged = {k: c for k, c in P["staged"]}


def step_to(k0, k1, observe_from=None):
    for k in range(k0, k1):
        ops.mpm("analyze", 1, dt_now())
        if k + 1 in staged:
            run_cmds(staged[k + 1])
        if res["thr"] is None and P["threads"] is not None and observe_from is not None:
            res["thr"] = lst(ops.mpm("debug", "threads"))
        if observe_from is not None and k + 1 > observe_from:
            last = k + 1 == P["N"]
            kind = "all" if (P["per_step"] == "all" or last) else "material"
            res["obs"]["step%%d" %% (k + 1)] = observe(kind, raw=last)


def save():
    ops.database("File", db)
    ops.save(P["K"] if P["K"] > 0 else 1)


def restore(wipe=True):
    # Round 4 (the ready-flip critic): without `wipe` the restore must REUSE the datastore
    # save() opened. A second `database File` makes a new FileDatastore, a new channel tag,
    # and Domain::recvSelf then rebuilds the host instead of reaching the live one.
    if wipe:
        ops.wipe()
        ops.model("basic", "-ndm", P["ndm"], "-ndf", P["ndm"])
        ops.database("File", db)
    ops.restore(P["K"] if P["K"] > 0 else 1)
    # [recvSelf calls on the host object now in the Domain, own materials it released]
    res["probe"] = q("debug", "restoreProbe")


K, N = P["K"], P["N"]
if role in ("ref", "one", "save", "nowipe", "reset"):
    run_cmds(P["setup"])
    if 0 in staged:
        run_cmds(staged[0])
    threads(P["threads"])
    step_to(0, K)
    for lab, a in P["pre"]:
        res["pre"][lab] = q(*a)
if role == "ref":
    res["obs"]["restore"] = observe("host")
    threads(P["threads_after"])
    step_to(K, N, observe_from=K)
elif role == "one":
    save()
    restore()
    threads(P["threads_after"])
    res["obs"]["restore"] = observe("host")
    step_to(K, N, observe_from=K)
elif role == "save":
    save()
elif role == "restore":
    restore()
    threads(P["threads_after"])
    res["obs"]["restore"] = observe("host")
    step_to(K, N, observe_from=K)
elif role == "nowipe":
    # Domain::recvSelf rebuilds everything while its change stamp is 0 (Domain.cpp, the
    # `currentGeoTag == 0 || lastChannel != ...` test), and a Domain holding only the host
    # never stamps a change (addLoadPattern marks one only for a pattern with SPs). A fully
    # fixed stray node (mode F refuses a free FE DOF, D2) stamps it, so the same-channel
    # restore takes the unchanged-geometry branch and reaches the LIVE host, as it would in
    # a model that also holds an FE mesh.
    ops.node(HOST * 1000 + 1, *([1.0e3] * P["ndm"]))
    ops.fix(HOST * 1000 + 1, *([1] * P["ndm"]))
    save()
    threads(P["threads_after"])
    step_to(K, N)                   # the live host moves on, then is restored in place
    restore(wipe=False)
    res["obs"]["restore"] = observe("host")
    step_to(K, N, observe_from=K)
elif role == "reset":
    save()
    restore()
    ops.mpm("reset")
    ops.setTime(0.0)                # the Domain clock is the user's, as after any `mpm reset`
    threads(P["threads"])
    step_to(0, K)
    for lab, a in P["pre"]:
        res["pre"][lab] = q(*a)
    res["obs"]["restore"] = observe("host")
    threads(P["threads_after"])
    step_to(K, N, observe_from=K)
ops.ladrunoThreads(1)
print("RESULT " + json.dumps(res))
''' % {"host": HOST, "pfields": PFIELDS, "info_int": INFO_INT, "tokens": RESPONSE_TOKENS}


def run_python(p, role, db=None, timeout=3600):
    """Run one role of plan `p` in a fresh Python child; returns its RESULT dict."""
    from _testbed.subprocess_run import run_python_script
    cfg = {"plan": p, "role": role, "db": db}
    code, out = run_python_script(_CHILD, argv=[str(TESTS), json.dumps(cfg)], timeout=timeout)
    res = [ln for ln in out.splitlines() if ln.startswith("RESULT ")]
    if code != 0 or not res:
        raise RuntimeError(f"{p['name']} {role}: the child failed (rc={code}):\n" + out[-4000:])
    r = json.loads(res[-1][len("RESULT "):])
    r["out"] = out
    return r


def python_shape(p, shape):
    """shape 'one' (one process) or 'two' (save here, restore in a fresh process)."""
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as td:
        db = str(Path(td) / "mpmdb")
        if shape == "one":
            return run_python(p, "one", db)
        s = run_python(p, "save", db)
        r = run_python(p, "restore", db)
        r["pre"] = s["pre"]
        return r


# --------------------------------------------------------------------------- #
#  Classic Tcl                                                                 #
# --------------------------------------------------------------------------- #
def _tcl_arg(a):
    if isinstance(a, list):
        return "{" + " ".join(_tcl_arg(x) for x in a) + "}"
    if isinstance(a, float):
        return repr(a)
    return str(a)


def _tcl_cmds(cmds, indent=""):
    return [indent + c + " " + " ".join(_tcl_arg(x) for x in a) for c, a in cmds]


_TCL_PROCS = r'''
set HOST %(host)d
set PFIELDS {%(pfields)s}
set INFO_INT {%(info_int)s}
set TOKENS {%(tokens)s}
set HAVE_ZLIB [llength [info commands zlib]]
proc ck {v} {
  global HAVE_ZLIB
  set n [llength $v]
  set b [binary format d* $v]
  if {$HAVE_ZLIB} { return "$n:[zlib crc32 $b]:[zlib adler32 $b]" }
  binary scan $b w* ws
  set s 0; set i 1
  foreach w $ws { set s [expr {($s + $w * $i) & 0xFFFFFFFFFFFFFFFF}]; incr i }
  return "$n:$s"
}
proc q {args} {
  if {[catch {set r [mpm {*}$args]} m]} { return "ERR" }
  return [ck $r]
}
proc emit {label key val} { puts "OBS $label [string map {{ } |} $key] $val" }
proc tokens {} {
  global TOKENS TOK
  if {[info exists TOK]} { return $TOK }
  set TOK {}
  foreach t $TOKENS {
    if {[catch {mpm particleResponse -size $t} s]} { continue }
    foreach z $s { if {$z > 0} { lappend TOK $t; break } }
  }
  return $TOK
}
proc observe {label kind} {
  global PFIELDS INFO_INT HOST TWO_PHASE ROUTE_S GRIDVELS
  if {$kind eq "host" || $kind eq "all"} {
    foreach f $PFIELDS { emit $label "particleData $f" [q particleData $f] }
    emit $label getLoadFactor [ck [getLoadFactor $HOST]]
    emit $label getTime [ck [getTime]]
    emit $label "info time" [q info time]
    foreach w $INFO_INT { emit $label "info $w" [q info $w] }
    emit $label "info antiLockingCounts" [q info antiLockingCounts]
    emit $label "debug aborted" [q debug aborted]
    emit $label "info dtHistory" [q info dtHistory]
    emit $label "info materials" [q info materials]
    emit $label "info summary" [q info summary]
    emit $label criticalTimeStep [q criticalTimeStep]
    emit $label "debug contact" [q debug contact]
    emit $label "debug contact rows" [q debug contact rows]
    emit $label "debug contact nodes" [q debug contact nodes]
    emit $label "debug contact grid" [q debug contact grid]
    foreach b $TWO_PHASE { emit $label "info twoPhase $b" [q info twoPhase $b] }
    if {$ROUTE_S} { emit $label "criticalTimeStep drainedPencil" [q criticalTimeStep drainedPencil] }
    foreach g $GRIDVELS { emit $label "condForce $g" [q condForce $g] }
  }
  if {$kind eq "all" || $kind eq "material"} {
    emit $label "particleData sigZZ" [q particleData sigZZ]
    foreach t [tokens] { emit $label "particleResponse $t" [q particleResponse $t] }
    if {$ROUTE_S} { emit $label "info gridPressure" [q info gridPressure] }
  }
}
''' % {"host": HOST, "pfields": " ".join(PFIELDS), "info_int": " ".join(INFO_INT),
       "tokens": " ".join(RESPONSE_TOKENS)}


def _tcl_dt(p):
    d = p["dt"]
    if isinstance(d, list):
        if d[0] == "crit":
            return "[expr {%r * [mpm criticalTimeStep]}]" % d[1]
        return "[expr {%r * [mpm criticalTimeStep drainedPencil]}]" % d[1]
    return repr(float(d))


def tcl_deck(p, role, db=None):
    """role: ref | one | save | restore (the Tcl shapes 3 and 4 and their reference)."""
    K, N = p["K"], p["N"]
    tag = K if K > 0 else 1
    dbs = "{%s}" % str(db).replace("\\", "/") if db else ""
    L = [_TCL_PROCS,
         "set TWO_PHASE {%s}" % " ".join(str(b) for b in p["two_phase"]),
         "set ROUTE_S %d" % (1 if p["route_s"] else 0),
         "set GRIDVELS {%s}" % " ".join(p["gridvels"])]
    staged = {k: c for k, c in p["staged"]}
    dt = _tcl_dt(p)

    def steps(k0, k1, observe_from=None):
        out = []
        for k in range(k0, k1):           # unrolled: a staged command or an observation per step
            out.append("mpm analyze 1 %s" % dt)
            if k + 1 in staged:
                out += _tcl_cmds(staged[k + 1])
            if observe_from is not None and k + 1 > observe_from:
                last = k + 1 == N
                kind = "all" if (p["per_step"] == "all" or last) else "material"
                out.append("observe step%d %s" % (k + 1, kind))
        return out

    def thr(n):
        return ["ladrunoThreads %d" % int(n)] if n is not None else []

    def pre():
        return ["puts \"PRE %s [mpm %s]\"" % (lab, " ".join(_tcl_arg(x) for x in a))
                for lab, a in p["pre"]]

    if role in ("ref", "one", "save"):
        L += _tcl_cmds(p["setup"])
        if 0 in staged:
            L += _tcl_cmds(staged[0])
        L += thr(p["threads"])
        L += steps(0, K)
        L += pre()
    if role == "ref":
        L.append("observe restore host")
        L += thr(p["threads_after"])
        L += steps(K, N, observe_from=K)
    elif role in ("one", "save"):
        L += ["database File %s" % dbs, "save %d" % tag]
    if role in ("one", "restore"):
        if role == "one":
            L.append("wipe")
        L += ["model basic -ndm %d -ndf %d" % (p["ndm"], p["ndm"]),
              "database File %s" % dbs, "restore %d" % tag]
        L += thr(p["threads_after"])
        L.append("observe restore host")
        L += steps(K, N, observe_from=K)
    L.append("ladrunoThreads 1")
    L.append("puts \"DECK-DONE\"")
    return "\n".join(L) + "\n"


def tcl_exe():
    exe = os.environ.get("LADRUNO_TCL_EXE")
    if exe:
        return exe if Path(exe).exists() else None
    cand = REPO / "dist" / "bin" / ("OpenSees.exe" if os.name == "nt" else "OpenSees")
    return str(cand) if cand.exists() else None


def _run_deck(text, exe, cwd, name, timeout=3600):
    deck = Path(cwd) / (name + ".tcl")
    deck.write_text(text, encoding="utf-8")
    env = dict(os.environ, LADRUNO_OPENSEES_QUIET="1")
    proc = subprocess.run([exe, str(deck)], capture_output=True, text=True, timeout=timeout,
                          env=env, cwd=cwd, stdin=subprocess.DEVNULL)
    out = proc.stdout + "\n" + proc.stderr
    if "DECK-DONE" not in out:
        raise RuntimeError(f"Tcl deck {name} did not finish (rc={proc.returncode}):\n" + out[-4000:])
    return out


def _parse_tcl(out):
    r = {"obs": {}, "pre": {}, "out": out}
    for ln in out.splitlines():
        if ln.startswith("OBS "):
            _, label, key, val = ln.split(" ", 3)
            r["obs"].setdefault(label, {})[key.replace("|", " ")] = val.strip()
        elif ln.startswith("PRE "):
            parts = ln.split()
            r["pre"][parts[1]] = [float(x) for x in parts[2:]]
    return r


def run_tcl(p, role, exe, timeout=3600):
    """role: ref | one | two."""
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as td:
        db = Path(td) / "mpmdb"
        if role == "two":
            s = _parse_tcl(_run_deck(tcl_deck(p, "save", db), exe, td, p["name"] + "_save", timeout))
            r = _parse_tcl(_run_deck(tcl_deck(p, "restore", db), exe, td, p["name"] + "_restore",
                                     timeout))
            r["pre"] = s["pre"]
            return r
        return _parse_tcl(_run_deck(tcl_deck(p, role, db), exe, td, p["name"] + "_" + role,
                                    timeout))


# --------------------------------------------------------------------------- #
#  Comparison                                                                  #
# --------------------------------------------------------------------------- #
def _first_diff(a_hex, b_hex):
    a = struct.unpack("<%dd" % (len(a_hex) // 16), bytes.fromhex(a_hex))
    b = struct.unpack("<%dd" % (len(b_hex) // 16), bytes.fromhex(b_hex))
    for i, (u, v) in enumerate(zip(a, b)):
        if struct.pack("<d", u) != struct.pack("<d", v):
            return f"first difference at index {i}: {u!r} vs {v!r}"
    return f"lengths {len(a)} vs {len(b)}"


def compare(ref, got, exclude=()):
    """Every observation label of `ref` must be in `got` with every key equal (bit for bit).
    Returns a list of mismatch strings, in step order (the restore point first)."""
    def order(lab):
        return -1 if lab == "restore" else int(lab[4:])
    bad = []
    for lab in sorted(ref["obs"], key=order):
        a, b = ref["obs"][lab], got["obs"].get(lab)
        if b is None:
            bad.append(f"{lab}: missing from the restored run")
            continue
        for key in a:
            if key == "_raw" or key in exclude:
                continue
            if a[key] != b.get(key):
                why = ""
                ra, rb = a.get("_raw", {}), b.get("_raw", {})
                if key in ra and key in rb:
                    why = " (" + _first_diff(ra[key], rb[key]) + ")"
                bad.append(f"{lab}: {key} differs{why}")
        if bad:
            break                         # the first observation that differs is the diagnosis
    return bad


def raw_floats(r, label, key):
    h = r["obs"][label]["_raw"][key]
    return list(struct.unpack("<%dd" % (len(h) // 16), bytes.fromhex(h)))
