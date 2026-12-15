---
wp: WP-1302
title: "A test that waits on a child process must bound every wait: Zone-A has no per-test timeout"
date: 2026-12-14
---
### A test that waits on a child process hangs Zone-A for 100 minutes unless every wait is bounded

- **Bites:** any test that spawns a child and then waits on it (`p.stdout.readline()`,
  `p.wait()`, `p.communicate()`, or an h5py read of a file the child was killed in the middle
  of writing). Zone-A run 49415147368 (Linux): `test_a_killed_run_leaves_a_readable_file[0.8]`
  printed nothing for 77 minutes until the job's 100-minute `timeout-minutes` ended it
  **cancelled**, not failed. The eight sibling parameters passed in about 1 s each on the
  previous head, so the hang was intermittent, and nobody could tell whether the child never
  printed `CHILD START` or the post-kill read blocked: stderr went to `DEVNULL`.
- **Why:** pytest has no per-test timeout, `pytest-timeout` is not installed in CI, and a
  blocked thread cannot be killed (h5py holds a global lock, so even a failed-by-thread read
  would stall every later test). One stuck parameter therefore costs the whole job and
  leaves no named failure.
- **Fix/status:** fixed by WP-1302 (#1302). `tests/_killrun.py` holds the bounded waits;
  use it for every new test that kills or waits on a child:
  - `wait_for_line(p, needle, stderr_path)`: one stdout line in a reader thread, 60 s
    deadline; on expiry the child is killed and the test FAILS with the child's stderr tail.
  - `kill_and_reap(p, stderr_path=)`: `kill()` then `wait(timeout=30)`.
  - `probe_read(code, ...)`: the post-kill open of the file runs first in a subprocess under
    `timeout=60`; a read that blocks fails there, then the test reads in-process unchanged.
  - Give the child `stderr=<file in tmp_path>`, never `DEVNULL`, and quote its tail in the
    failure; give `communicate()` a `timeout=`.
  Do not reach for `pytest-timeout` or `@pytest.mark.timeout`: CI does not install it.
