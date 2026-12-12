"""WP-260f race stress: repeat the element-threading determinism decks at 8 threads.

A data race shows as a digest that differs on SOME runs. One pass of the pytest gate
(tests/test_wp260f_element_threads.py) runs each thread count once; this script runs
selected decks R times at the top thread count and checks every run against the 1-thread
digest (state after every step, every step's return code and time / load factor, every
element's output, and the counted prints). Same method as Ladruno_scripts/wp259_race_stress.py.
Nothing here is timed: the seconds column is wall clock for the operator, not a claim.

    set PYTHONPATH=<worktree>\\dist\\bin
    python3.12 Ladruno_scripts/wp260f_race_stress.py --repeats 10 --threads 8 [--out stress.json]
"""
import argparse
import hashlib
import json
import os
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
TESTS = ROOT / "tests"
sys.path.insert(0, str(TESTS))
os.environ.setdefault("LADRUNO_OPENSEES_QUIET", "1")

import test_wp260f_element_threads as FE                  # noqa: E402

CASES = ["d1a", "d1b", "d3c", "d4_3d", "d4dp", "d4fail", "d5", "brick_eas", "brick_urik", "brick_sas",
         "crush"]


def digest(deck, n):
    r, text = FE.run_deck(deck, n)
    return hashlib.sha256(json.dumps(FE.digest_of(r, text), sort_keys=True).encode()).hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repeats", type=int, default=10)
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--cases", default=",".join(CASES))
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    rows, bad = [], 0
    for deck in a.cases.split(","):
        t0 = time.time()
        ref = digest(deck, 1)
        mism = sum(digest(deck, a.threads) != ref for _ in range(a.repeats))
        bad += mism
        rows.append({"case": deck, "threads": a.threads, "repeats": a.repeats,
                     "mismatches": mism, "seconds": round(time.time() - t0, 1)})
        print(json.dumps(rows[-1]), flush=True)
    if a.out:
        Path(a.out).write_text(json.dumps({"rows": rows, "mismatches": bad}, indent=1))
    print("TOTAL mismatches:", bad)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
