"""Bit-identity check of two opensees.pyd builds on the WP-260 harness decks.

Per (deck, threads): build the deck, run its nsteps, then hash every node's displacement and every
element's resisting force as float.hex. Equal hashes = bit-identical results.
Usage: python bitcheck.py <harness dir> <pydA dir> <pydB dir> [decks]
"""
import hashlib, json, os, subprocess, sys
from pathlib import Path


def child(harness, pyd_dir, deck, size, threads):
    os.add_dll_directory(pyd_dir)
    sys.path.insert(0, pyd_dir)
    sys.path.insert(0, harness)
    import decks
    import opensees as ops
    build = str(ops.ladrunoBuild()).strip()
    ops.ladrunoThreads(int(threads))
    cfg = decks.DECKS[deck](ops, size=size, h5drm_path=None)
    k = cfg["nsteps"] + 1
    rc = ops.analyze(k, cfg["dt"]) if cfg["kind"] == "Transient" else ops.analyze(k)
    h = hashlib.sha256()
    for n in sorted(ops.getNodeTags()):
        h.update(("n%d:" % n + ",".join(float(v).hex() for v in ops.nodeDisp(n))).encode())
    for e in sorted(ops.getEleTags()):
        h.update(("e%d:" % e + ",".join(float(v).hex() for v in ops.eleResponse(e, "forces"))).encode())
    print(json.dumps({"build": build[:9], "rc": rc, "hash": h.hexdigest()[:16],
                      "nodes": len(ops.getNodeTags()), "eles": len(ops.getEleTags())}))


def main():
    if sys.argv[1] == "--child":
        return child(*sys.argv[2:7])
    harness, a, b = sys.argv[1:4]
    deck_list = (sys.argv[4] if len(sys.argv) > 4 else
                 "d1a_brick_sanisand,d1b_brick_concrete3d,d3c_explicit_sms_cons").split(",")
    bad = 0
    for deck in deck_list:
        for threads in ("1", "4"):
            res = []
            for pyd in (a, b):
                env = dict(os.environ, OMP_NUM_THREADS=threads, MKL_NUM_THREADS=threads,
                           LADRUNO_OPENSEES_QUIET="1")
                cp = subprocess.run([sys.executable, __file__, "--child", harness, pyd, deck, "smoke", threads],
                                    env=env, capture_output=True, text=True)
                line = [l for l in cp.stdout.splitlines() if l.startswith("{")]
                res.append(json.loads(line[-1]) if line else {"err": cp.stderr[-400:]})
            same = all("hash" in r for r in res) and res[0]["hash"] == res[1]["hash"] and res[0]["rc"] == 0
            bad += not same
            print(f"{deck:28s} {threads}T  {'IDENTICAL' if same else 'DIFFERENT'}  {res[0]}  {res[1]}")
    print("ALL_IDENTICAL" if not bad else f"MISMATCHES {bad}")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main() or 0)
