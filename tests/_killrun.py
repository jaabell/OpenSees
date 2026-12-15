"""Bounded waits for tests that kill a child process (WP-1302, #1302).

Zone-A has no per-test timeout and ``pytest-timeout`` is not installed, so a test
that waits on a child with no deadline can hold the job for its whole 100 minutes
and end it cancelled instead of failed (run 49415147368, one parameter, 77 min).
Every wait on a child goes through here: the wait is bounded, the child's stderr
(a file, never DEVNULL) is quoted in the failure, and a timeout FAILS the test.
"""
from __future__ import annotations

import os
import subprocess
import sys
import threading
from pathlib import Path

import pytest

HANDSHAKE_S = 60.0     # the child must print its marker line within this
REAP_S = 30.0          # a killed child must be gone within this
REFERENCE_S = 600.0    # a completed reference run of the same deck
PROBE_S = 60.0         # a post-kill read of the file must finish within this


def stderr_tail(path, n=3000):
    """The last `n` characters of the child's stderr file ('' if there is none)."""
    try:
        return Path(path).read_text(errors="replace")[-n:]
    except OSError:
        return ""


def wait_for_line(p, needle, stderr_path, timeout=HANDSHAKE_S, what="child handshake"):
    """Read ONE line of `p.stdout` within `timeout` s and require `needle` in it.

    A reader thread reads the line, so a child that neither prints nor exits cannot
    block the test; it consumes exactly one line, so a later ``p.communicate()`` still
    sees the rest. On a timeout, an EOF or a wrong line the child is killed and the
    test fails with the child's stderr tail."""
    box = []
    t = threading.Thread(target=lambda: box.append(p.stdout.readline()), daemon=True)
    t.start()
    t.join(timeout)
    if t.is_alive():
        why = f"{what}: no line from the child in {timeout:.0f} s (expected {needle!r})"
    else:
        line = box[0] if box else ""
        if needle in line:
            return line
        why = f"{what}: expected {needle!r}, the child printed {line!r} (exit {p.poll()})"
    kill_and_reap(p)
    t.join(5.0)
    pytest.fail(f"{why}\n--- child stderr tail ---\n{stderr_tail(stderr_path)}", pytrace=False)


def kill_and_reap(p, timeout=REAP_S, stderr_path=None):
    """Kill the child and wait for it, bounded; fail (not hang) if it will not die."""
    p.kill()
    try:
        p.wait(timeout=timeout)
    except subprocess.TimeoutExpired:
        extra = f"\n--- child stderr tail ---\n{stderr_tail(stderr_path)}" if stderr_path else ""
        pytest.fail(f"the killed child (pid {p.pid}) was still alive {timeout:.0f} s after kill{extra}",
                    pytrace=False)
    finally:
        if p.stdout is not None:
            p.stdout.close()


def probe_read(code, *args, paths=(), timeout=PROBE_S, what="post-kill read"):
    """Run `code` (a ``python -c`` program, its arguments in ``sys.argv[1:]``) in a
    subprocess under a deadline. Use it before the in-process read of a file a killed
    run left behind: a read that blocks forever then fails here, after `timeout` s,
    instead of hanging pytest (a thread cannot be killed, and h5py holds a global lock).
    The code should do the same open the test does; its assertions stay in the test."""
    env = dict(os.environ)
    env.pop("HDF5_USE_FILE_LOCKING", None)
    env["PYTHONPATH"] = os.pathsep.join([str(x) for x in paths] + [env.get("PYTHONPATH", "")])
    try:
        r = subprocess.run([sys.executable, "-c", code, *[str(a) for a in args]], env=env,
                           stdin=subprocess.DEVNULL, capture_output=True, text=True,
                           timeout=timeout)
    except subprocess.TimeoutExpired as e:
        err = e.stderr.decode(errors="replace") if isinstance(e.stderr, bytes) else (e.stderr or "")
        pytest.fail(f"{what}: blocked for more than {timeout:.0f} s\n"
                    f"--- probe stderr tail ---\n{err[-3000:]}", pytrace=False)
    if r.returncode != 0:
        pytest.fail(f"{what}: the reader failed (exit {r.returncode})\n"
                    f"--- probe stderr tail ---\n{r.stderr[-3000:]}", pytrace=False)
    return r.stdout
