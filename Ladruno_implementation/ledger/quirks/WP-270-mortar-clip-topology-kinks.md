---
wp: WP-270
title: "Mortar clip topology: a vertex crossing an edge is C1, a matched (edge-on-edge) state is a kink, and a non-affine pair's residual jumps"
pr: "#1188"
date: 2026-11-29
status: "open (#1197)"
---
### Mortar clip topology: a vertex crossing an edge is C1, a matched (edge-on-edge) state is a kink, and a non-affine pair's residual JUMPS

- **Bites:** anyone who does one of these:
  - differentiates `LadrunoMortarKernel::integratePair`: the WP-270 dual linearization, an FD tangent like the WP-158 oracle patch, or an FD oracle;
  - reads Newton stalls on a sliding mortar interface.
  
  The Sutherland-Hodgman clip changes topology in three cases:
  - a slave corner crosses a master edge line, or a master corner crosses a slave edge line;
  - two clip vertices coincide (`dedupe`);
  - a fan sub-triangle degenerates.
- **What happens** (`tests/ladruno_mortar_dual_check.cpp` KINK/KJUMP legs and the WP-270 out-of-family review's probes):
  - **A single vertex crossing an edge line is C1.** The clipped tip has area O(δ²), so the one-sided slopes agree (8e-12) and the dual matches both.
  - **A matched state is a genuine kink.** Here slave and master edges coincide, as in a conforming mesh. The one-sided slopes differ by 0.86 % of ‖K‖. The dual returns the branch the value selects: `sE >= 0` counts an on-edge vertex as inside, and `dedupe` keeps the later vertex. Per direction that is within 2.6e-5 of one side, not exactly either.
  - **A non-affine pair's residual itself jumps across a vertex event.** Non-affine means any non-parallelogram quad: its inverse isomap is not affine, so the degree-2 rule is not exact on the fan. The fan centroid is the MEAN of the clip vertices, and a vertex appears or disappears.
    - The jump is constant as δ → 0. The 7.5e-5 in the check's KJUMP leg is one typical value, not a bound.
    - Mean jump over the review's sweeps: 1.5e-5 to 8.5e-5 for quad-quad (distortion 0.05 to 0.25), and 2.8e-5 to 5.2e-5 for mixed tri/quad.
    - The maximum is 1.4e-4 to 1.6e-3.
    - An affine (tri-tri) pair is continuous (4e-13).
- **Consequence: Newton stalls for EVERY tangent.** On the binary (`9ffc945a5`), 4 of 13 bisected crossings stall Newton for both the penalty Gram and `-geomtan`. They stall at a NormDispIncr floor of 2.7e-5 to 5.3e-5, inside a window 1e-6 to 1e-4 wide in the drag force.
  - No tangent, consistent or not, gives quadratic Newton through such an event.
  - A residual jump of ~1e-4·‖R‖ sets a floor for the tolerances while a pair sits on it.
  - An identical-curves gate between two tangents (`tests/test_wp270_mortar_newton_deck.py`, 1e-8) holds on its deck, measured at 8e-13. On another mesh whose path crosses such an event it could flake at the 5e-7 level, so tie such a gate to the solve tolerance and check that no step stalled.
- **Workaround/status:**
  - Oracle states stay at least 4 FD steps from every event (`kinkDistance`), and the events are reported separately.
  - A fan reference that does not jump would remove the residual jump. Candidates are the polygon's area centroid, which is continuous, or a fixed per-pair point. Either changes the shipped quadrature and every mortar/tie byte-identity, so it is out of WP-270: **issue #1197**.
