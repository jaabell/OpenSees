---
wp: WP-260f
title: "A profiler scope's CPU clock costs O(threads): getrusage(RUSAGE_SELF) per scope"
date: 2026-12-08
---
### A hot profiled material looks slower at 8 threads even with its element loop serial — the per-scope CPU clock walks every thread (WP-260f)

- **Symptom.** WP-260 d1a (LadrunoBrick + LadrunoSANISAND SAS-ME) profiled 0.90x at 8 threads
  on Linux while its element loops were still SERIAL; all the extra time sat inside the SAS-ME
  scopes as a near-constant 17–21 ns per scope call (≈ 200 M coarse scopes per L run). Decks
  with fewer, coarser scopes (d1b, d5) showed no change.
- **Why (hypothesis, code reading).** `ScopedTimer` reads `PerfClock::cpu_ns()` at entry and
  exit; on Linux that is `getrusage(RUSAGE_SELF)`, which sums over every thread of the process
  under the sighand lock. With `OMP_NUM_THREADS = MKL_NUM_THREADS = 8` the first parallel region
  (in d1a the first PARDISO solve) leaves the OpenMP pool's 7 workers alive for the rest of
  the run, so every scope pays a walk of 8 threads. Threaded element
  loops would add lock contention on top. Not timed here (D8).
- **Workaround / status.** Time hot-material decks with the profiler off, or read a per-thread
  clock (`clock_gettime(CLOCK_THREAD_CPUTIME_ID)`) in `PerfClock`, or keep per-call scopes in
  the DEEP tier. Open; `260f_ladruno_element_threading.md` §7.
