"""-implexGe frozen accuracy envelope: the WP-260c2 HS footing deck (stdBrick, gravity at stage 0, a KrylovNewton
footing push), HSsmall implicit vs -implex vs -implex -implexGe frozen. Reports the footing load factor per step and
the max |u| difference relative to max |u| of the implicit run.
Usage: py -3.12 frozen_envelope.py <worktree>/tests   (needs dist/bin/opensees.pyd built)."""
import json, os, sys
sys.path.insert(0, sys.argv[1])
import test_wp260c2_lazy_tangent as t
base = ["LadrunoHS", 35000.0, 35000.0, 105000.0, 0.5, 10.0, 38.0, 8.0, "-nu", 0.2, "-pref", 100.0, "-Rf", 0.9,
        "-OCR", 1.5, "-stage", 0, "-smallStrain", 1.0e5, 1.0e-4]
runs = {"implicit": base, "implex": base + ["-implex"], "frozen": base + ["-implex", "-implexGe", "frozen"],
        "frozenCommit": base + ["-implex", "-implexGe", "frozen", "-implexCommit"]}
res = {k: t._hs_fe(v) for k, v in runs.items()}
def u(r):
    return [[float.fromhex(x) for x in s[2]] for s in r["steps"]]
def q(r):
    return [float.fromhex(s[1]) for s in r["steps"]]
ui = u(res["implicit"])
umax = max(abs(x) for s in ui for x in s)
for k in runs:
    uk = u(res[k])
    du = max(abs(a - b) for sa, sb in zip(ui, uk) for a, b in zip(sa, sb)) / umax
    print("%-13s rcs %s steps %s  q %s  max|du|/max|u| vs implicit %.3e" % (k, res[k]["rcs"], [s[0] for s in res[k]["steps"]],
          ["%.4g" % x for x in q(res[k])], du))
print("frozenCommit == frozen:", res["frozen"] == res["frozenCommit"])
