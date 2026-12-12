---
wp: WP-273
title: "A memcmp bit-identity gate fails on NaN results of the same expression compiled twice"
pr: "#1206"
date: 2026-11-29
status: "open"
---
### Two copies of the same Dual operator disagree on random inputs, and every mismatch is NaN against NaN

- **Bites:** a bit-identity harness that compares doubles with `memcmp` and feeds inf/NaN
  operands. x86 SSE returns the payload (and sign) of whichever NaN operand comes first, and the
  compiler may commute `a*b` or `a+b` (allowed: the value is the same), so two compilations of
  one expression can return different NaN bit patterns. Seen in `tests/ladruno_dual_perf_check.cpp`
  leg P: 22 mismatches in 693,000 results, all NaN against NaN, on `*=` (WP-273 left it alone)
  and `sin` (WP-273 changed only how its result is constructed, not one operation it performs).
- **Rule:** compare double by double, and count two NaNs as equal whatever their bits
  (`sameBits` in that check). Everything finite, including ±0 and subnormals, stays bit for bit.
