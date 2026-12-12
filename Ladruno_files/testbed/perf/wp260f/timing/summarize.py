"""Summarize a WP-260 timing job: median of reps per (build, deck, size, mode), and G = before/after.

Usage: python summarize.py <results/timing_<job>> [pkg:before:after ...]
(default pairs: 260f 32851315c->50d9314d9 and 260c2 8f3a83341->bd08094f5, job 15274)
Reads table_<sha>.manifest.json (run_profiles.py; time = steady_wall_s) and off_<sha>/manifest_off.json
(time_off.py; time = wall_s). Prints a Markdown table; ok=False records and missing loads are flagged.
"""
import json, statistics as st, sys
from pathlib import Path

PAIRS = [tuple(x.split(":")) for x in sys.argv[2:]] or [("260f", "32851315c", "50d9314d9"), ("260c2", "8f3a83341", "bd08094f5")]
R = Path(sys.argv[1])
cells, notes = {}, []
for f in sorted(R.glob("table_*.manifest.json")) + sorted(R.glob("off_*/manifest_off.json")):
    sha = (f.name if f.name.startswith("table_") else f.parent.name).split("_")[1].split(".")[0][:9]
    for r in json.load(open(f))["records"]:
        if not r.get("ok"):
            notes.append(f"NOT OK: {sha} {r.get('run_id') or (r['deck'], r['size'], r['mode'], r['rep'])}")
            continue
        t = r.get("steady_wall_s", r.get("wall_s"))
        c = cells.setdefault((sha, r["deck"], r["size"], r["mode"]), {"t": [], "load": [], "thr": set()})
        c["t"].append(t)
        c["load"].append(r.get("cpu_load_during_ext_pct"))
        c["thr"].add(str(r.get("threaded", r.get("threads"))))

def med(k):
    c = cells.get(k)
    return (st.median(c["t"]), c) if c else (None, None)

print("| pkg | deck | size | mode | before s (n) | after s (n) | G = before/after | spread b/a | max ext load % | threaded (after) |")
print("|---|---|---|---|---|---|---|---|---|---|")
for pkg, b, a in PAIRS:
    keys = sorted({k[1:] for k in cells if k[0] == a})
    for deck, size, mode in keys:
        tb, cb = med((b, deck, size, mode)); ta, ca = med((a, deck, size, mode))
        if tb is None or ta is None:
            notes.append(f"UNPAIRED: {pkg} {deck} {size} {mode}"); continue
        sp = lambda c: (max(c["t"]) - min(c["t"])) / st.median(c["t"]) * 100
        lo = [x for x in cb["load"] + ca["load"] if x is not None]
        miss = len(cb["load"] + ca["load"]) - len(lo)
        print(f"| {pkg} | {deck} | {size} | {mode} | {tb:.3f} ({len(cb['t'])}) | {ta:.3f} ({len(ca['t'])}) | "
              f"{tb/ta:.2f}x | {sp(cb):.1f}% / {sp(ca):.1f}% | {max(lo) if lo else 'n/a'}{' (+%d missing)' % miss if miss else ''} | "
              f"{', '.join(sorted(ca['thr']))} |")
for n in notes:
    print("-", n)
