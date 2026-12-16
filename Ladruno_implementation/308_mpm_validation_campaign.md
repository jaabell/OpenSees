---
title: "WP-308 — MPM validation campaign: published benchmarks, one per problem class"
project: Ladruno
status: step 2 run 2026-12-16 on build f7da6145f; results in §8
owner: nmora
wp: WP-308
program: "#1075 (MPM general driver)"
tags: [mpm, validation, benchmarks]
updated: 2026-12-16
---

# WP-308 — MPM validation campaign

## 0. The question and the rules

**The question, from the owner (2026-12-16):** which classes of MPM problem from the literature can
the fork solve today, and how well? The program already has *verification* — MMS orders, numpy
oracles, mutants, bit-for-bit restarts. What it lacks is the reproduction of classic published
cases. This campaign supplies it, one benchmark per class, and says for each class whether it is
ready for real use, close, or blocked, and by what.

**Rules.**
- A test and docs campaign. No MPM C++ changes. A defect found becomes its own issue for the
  `MPM` orchestrator (#1075), never a fix here.
- Every metric and band below is fixed **before any run** and is never widened. A miss is reported
  with its diagnosis, as in 232f–232m.
- No workaround that fakes the physics. Where a feature is missing, the benchmark is recorded as
  blocked with its issue.
- Runs on the next fork release binary, or on an `origin/ladruno` build with `ladrunoBuild`
  recorded in every result file. Heavy runs one at a time on this box (phase 8 and WP-306 also build
  here).
- **Where things live (owner's ruling, 2026-12-16).** This report and any test code that belongs in
  the fork stay here. The models — one folder per benchmark with its deck or script, the metric and
  band, small figures (< 1 MB) and the notes on what was learned — live in the MPM Habitat,
  `C:\Users\nmb\Documents\gitAPE\ladruno_mpm\Plan\validation\` (`V1-column-collapse` …
  `V6-wave`, and `step1-notes.md`). Raw outputs go to the Seafile companion
  `nmb\gitAPE Companion\ladruno-mpm-companion\validation`, papers to `…\references`. The results
  are §8 of this file.

**Grading.** Each benchmark reports **hit** (inside the registered band), **miss** (outside, with
diagnosis), or **blocked** (the physics cannot be expressed today). "Reported" rows carry no band
and never count as a hit.

**Source discipline.** A reference value is quoted from the source next to its figure or equation.
Where this brief could not read the primary paper, it says so and names the secondary source it
quotes; the value is confirmed against the primary paper (or the brief is amended, before any run)
at approval. Neither Zotero nor the Seafile library `Libros\Estructuras\Nonlinear\` holds any of
these papers (searched 2026-12-16).

## 1. Summary

| # | Class | Benchmark | Mode · features | Today |
|---|---|---|---|---|
| V1 | Granular column collapse / runout | Lube, Huppert, Sparks & Freundt (2005), quasi-2D columns: runout vs aspect ratio | F · plane strain · `bspline2` · `DruckerPrager` (ψ = 0) · walls · gate staging of 232k | **runnable** |
| V2 | Slope collapse / landslide | Undrained (φ = 0) slope under gravity increase: collapse factor vs the fork's FE and published limit-analysis bounds; runout reported | A (onset) + F (runout) · `LadrunoJ2` · `fbar` | **onset runnable**; frictional slope **blocked** by #1327; realistic runout needs softening (ADR-232 §1 non-goal) |
| V3 | Rigid footing / penetration | Prandtl (1920) strip on von Mises soil, shallow; deep penetration reported | A QS · `gimp` · `LadrunoJ2` · `fbar` · `gridvel … track` (WP-244) | **runnable**; DP leg reported only (#1107); SANISAND excluded (TIMs over-strength) |
| V4 | Consolidation | Terzaghi (1943) 1D and Mandel (1953) on two-phase particles — reuse of 232l T2p/T3/T6 | A (route E) and F (route S) · `twoPhase` · `plate` | **runnable** (already gated; re-run on the campaign binary) |
| V5 | Multi-body frictional contact | Elastic block on a **geometrically** inclined deformable slab (staircase surface), slip and stick, closed form | F · `mpm contact` · `gimp` | **runnable** (new case; 232m's C4 tilts gravity, not the slab) |
| V6 | Wave propagation | 1D P pulse in a constrained column, d'Alembert; reflection at the truncated base | F · `bspline2` · FLIP | **runnable** for travel and amplitude; **absorbing base blocked** by #1326 — an expected miss |

Gaps named by the owner that no benchmark here exercises, kept on record: FE–MPM coupling (phase 8,
in flight); MPI (ADR-232 §9 item 11; mode F and A are serial or threaded only, `mpm` is refused in
OpenSeesSP/MP); surface tractions as a particle carrier (#1110 — `mpm traction` is a grid-face,
GIMP-only load).

## 2. V1 — granular column collapse

**Source.** Lube, G., Huppert, H.E., Sparks, R.S.J. & Freundt, A. (2005), *Collapses of
two-dimensional granular columns*, Phys. Rev. E 72, 041301 (doi 10.1103/PhysRevE.72.041301). The
quasi-2D scalings, as quoted by Staron & Hinch (2005; arXiv physics/0501022, p. 3, citing Lube et
al. as their ref. 11): (R − R₀)/R₀ ≈ 1.2 a for a < 2.3, ≈ 1.9 a^{2/3} for a > 2.3, with a = H₀/R₀ the
initial aspect ratio and R₀ the column's initial half-length. *Primary paper not read; confirm
the coefficients, the regime boundary and the final-height law against PRE 72 041301 at approval.*
This is the ADR-232 §8 validation row ("granular column collapse (Lube et al. 2004, 2005) — runout
against experiment").

**Model.** Plane strain, symmetry on `xmin` (half column, R₀ = 1 m), mode F, `bspline2`, h = R₀/8,
ppc 2 per axis. `DruckerPrager` matched to Mohr–Coulomb at φ = 30° (plane-strain inner fit, stated in
the script), c = 0 + a tension cut-off as the material allows, **ψ = 0** (non-associated, `rho_bar` 0).
Rough base (no-slip `fix ymin xy`, as 232k found the μ 0.4 wall lets a base particle leave the grid,
A7). 232k's gate staging (gravity and a smooth lateral gate, stage 0 damped, flip, release, undamped).
Aspect ratios a ∈ {0.5, 1, 2, 3, 6}.

*Why ψ = 0, and the volume guard.* A dilating continuum spreads further for a reason the experiment
does not have, so the flow rule is non-associated with no dilatancy. **Correction (2026-12-16, after
approval, before any run; no band changed):** step 1 of this brief said 232k's 23 % volume gain
(records `collapse/collapse_dp.json`: Σ V_p 2.454 of 2.0, det F up to 4.77) came from associated
flow. It did not: 232k's gated DP deck is already `rho_bar 0` (`tests/mpm_soil_cases.txt`, "DP GATED
leg"). With no plastic dilatancy, that volume gain has another source — candidates are particles
separating at the free surface and DruckerPrager's apex/tension return (ADR-95 found vanilla DP's
tension branch dead) — and V1 must find out which. The ±5 % guard therefore stands as registered,
and it may well fail: a guard failure is reported as a miss with its diagnosis, and a code defect,
if that is what it is, goes to the `MPM` orchestrator as an issue.

**Pre-registered metrics.**
| Metric | Band | Status |
|---|---|---|
| (R∞ − R₀)/R₀ at each a, front from the outermost particle edge (x + lp) | hit if within ±15 % of the Lube law for that a; "close" within ±30 %; miss beyond | gated, per a |
| Validity: Σ V_p at the end | within ±5 % of the initial volume, else the leg is **invalid** (counts as a miss, not excluded) | gated |
| H∞/R₀ against a | reported against the Lube final-height law once confirmed from the primary | reported |
| Resolution: h = R₀/8 vs R₀/16 at a = 2 | change in runout reported | reported |
| φ sensitivity: φ = 25°, 35° at a = 2 | reported (Lube's runout is nearly material-independent; a continuum's is not) | reported |

**Today.** Runnable. Risk recorded in advance: a Mohr–Coulomb continuum carries a φ-dependent
runout, while Lube's laws hold across materials; a miss at large a is a possible model-class result,
not a code defect, and will be diagnosed as such only with the φ sweep in hand.

## 3. V2 — slope collapse and runout

**Why this design.** A landslide runout benchmark that is fair to an experiment or a field case
needs strain softening (Selborne, Yerro/Soga-type cases), and softening at particles is an ADR-232
§1 non-goal: no regularization exists, and the TIMs band scaling fails its own gates. The usual
alternative, a frictional slope's factor of safety by strength reduction, is **blocked**: the MPM
driver has no strength-reduction path (#1327, filed for this brief). What the fork can do honestly
today is the undrained (φ = 0) slope, where gravity increase and strength reduction give the same
collapse factor, then the post-failure runout, reported without a reference.

**Source.** Griffiths, D.V. & Lane, P.A. (1999), *Slope stability analysis by finite elements*,
Géotechnique 49(3):387–403 (the FE collapse-factor method; undrained examples against Taylor's
charts). Taylor, D.W. (1937), *Stability of earth slopes*, J. Boston Soc. Civil Eng. 24(3) (stability
number N_s = γH/c_u). *Neither read for this brief; the slope geometry (angle β, depth factor D) and
the published N_s are pinned from Griffiths & Lane at approval, before any run.* The primary
reference is the fork's own FE on the same geometry, as the footing gates were redesigned to be
(232f amendment, 232j L4).

**Model.** Plane strain slope of height H, angle β (from the source), base at depth D·H on `fix
ymin xy`, lateral `fix x`. `LadrunoJ2` perfectly plastic, σ_y = √3 c_u, E/c_u = 1000, ν = 0.3 (as L3).
Mode A quasi-static, `gimp`, `fbar`, gravity ramped by `mpm timeSeries` with the K6 solution ladder;
the collapse factor λ_c = the largest gravity factor accepted before the ladder stops ("a stop is
collapse" here, by registration, because the reference FE is run the same way). Resolutions: 8 / 16 /
32 cells across H. FE reference: `LadrunoQuad` (or B-bar Q4) plane strain, same domain, material,
ramp and ladder, one element per MPM cell.

**Pre-registered metrics.**
| Metric | Band | Status |
|---|---|---|
| N_s,MPM = λ_c γH/c_u against N_s,FE at each rung | within ±10 % of the FE at every rung | gated |
| N_s,MPM at the finest rung against the published value | reported, with the FE's own distance | reported |
| Failure mechanism: band of equivalent plastic strain at λ_c | figure beside the FE's | reported |
| Runout: from λ_c, switch to mode F (`DruckerPrager` stage path not needed; J2 kept), 5 s undamped; toe advance and crest drop | reported, no reference (no softening; perfectly plastic J2) | reported |

**Today.** Onset runnable. Frictional slope blocked (#1327). Realistic landslide runout blocked by
the softening non-goal (no issue exists for it as a feature, by design: ADR-232 §1). If mode A cannot
carry the state into mode F mid-run, the runout row restarts from the λ_c particle state through the
restart pack, or is recorded as not run — never re-seeded from an undeformed slope.

## 4. V3 — rigid strip footing and penetration

**Source.** Prandtl (1920) for a weightless Tresca/von Mises half-space: q_lim = (2 + π) k. The
fork already gates this shallow case (232j L3: r3, 16 cells across B, q_lim/514.16 ∈ [0.97, 1.08],
passing at 0.974 per `244_mpm_footing_track.md` before and after WP-244). This campaign re-runs it on
the campaign binary and extends it into penetration, where MPM differs from FE.

**Model.** L3 verbatim: mode A QS, `gimp`, ppc 2, `LadrunoJ2` perfectly plastic, E 1.0e5 kPa, ν 0.3,
k 100 kPa, rough `gridvel` footing with WP-244's box (`lo_y = −h/2`, `track y`), r1–r3.
Deep leg: the r2 and r3 decks pushed to s/B = 1.0 (L3 stops at 0.1 m), reported.

**Pre-registered metrics.**
| Metric | Band | Status |
|---|---|---|
| q_lim/514.16 at r3, mean over s ∈ [0.03, 0.05] m | [0.97, 1.08] — L3's band, unchanged | gated (re-run) |
| q(s)/((2+π)k) for s/B up to 1.0, r2 and r3 | reported, beside the deep-penetration factor from the literature (Hu & Randolph 1998, IJNAMG 22 — value pinned from the paper at approval) | reported |
| Non-associated DP footing (232j L4 deck) | reported only: #1107 (Newton stagnation, FE and MPM alike) | reported |

**Excluded.** SANISAND footings: in FE the TIMs SANISAND footings are 2.4–4× too strong against
Siddiquee (ADR-232 §11), and 232k S3 has no FE that reaches s = 0.1 m. Running them here would grade
the material, not MPM.

**Today.** Shallow runnable and already gated. Deep penetration is new: the risk is the footing
condition beyond s = 2h, where WP-244 verified it.

## 5. V4 — consolidation

**Source.** Terzaghi (1943) 1D consolidation; Mandel (1953) plane-strain consolidation with the
Mandel–Cryer non-monotonic centre pressure. Both closed forms are already coded in the 232l oracle
(`tests/mpm_twophase_reference.py`).

**Reuse.** 232l's gates, unchanged, on the campaign binary: T2p Terzaghi route E (band 0.02), T3
Mandel route E (bands per t_v; peak ≥ 1.039), T6 Terzaghi and Mandel route S (0.02; peak ≥ 1.039).
The campaign adds one figure per case (p(z,t) isochrones; Mandel centre p/p₀ against t_v).

**Pre-registered metrics.** 232l's bands verbatim. A run outside them on the campaign binary is a
regression and becomes an issue for `MPM`.

**Today.** Runnable. Recorded caveats from 232l: no drainage switch mid-run (#1125); route S refuses
an impervious B-spline face's affine p image under gravity (#1124); a 1.8–2.0 % γ_wH transient in
rigid translation (#1126); the route-S Δt limit (T7, #1127). The surface load is a rigid `plate`,
not a traction (#1110).

## 6. V5 — frictional contact between bodies

**Source.** The closed form for a block on an inclined plane, with gravity ramped over T_r:
d(t) = a (T_r²/6 + T_r(t − T_r)/2 + (t − T_r)²/2), a = g(sin θ − μ cos θ) for μ < tan θ, stick
otherwise — Newton's law for a rigid block, the standard MPM contact check (ADR-232 §8, "block on a
frictional incline"), coded in the fork's `incline_slide_2d` case (0.97678 m at θ 30°, μ 0.3, g 10,
T_r 0.2 s, t 1 s; `tests/mpm_cases.txt`). Being a closed form, it validates the contact law, not a
material; the published MPM precedent for a geometrically inclined plane is pinned at approval
(candidate: the MPM frictional-contact literature that reports this test, e.g. Bardenhagen et al.
2000/2001 — not read for this brief).

**What is new.** 232m's C4 places the slab along the grid and **rotates gravity**. The canonical
difficulty of MPM contact is a surface that is *not* grid-aligned: the contact normal comes from a
staircase of cells, and the mass-gradient normal tilts at the block's corners (232m-V measured an 18°
tilt and a −43 % slide with the difference normal before K4′). V5 rotates the **geometry**: an
elastic slab and block seeded as rotated boxes through `mpm particle` (or a Contract-1 set), gravity
vertical, `mpm contact 1 2 -mu μ`.

**Model.** 2D, mode F, `gimp`, h as C4 (0.1 m), ppc 2. Slab and block elastic as C4. θ = 30°;
μ ∈ {0.3 (slip), 0.7 (stick)}. Plus θ = 20°, μ 0.3 (slip, a different staircase).

**Pre-registered metrics.**
| Metric | Band | Status |
|---|---|---|
| Slide distance at t = 1 s, μ 0.3, θ 30° | within 0.03 (relative) of 0.97678 m — C4's band | gated |
| Slide at μ 0.7, θ 30° | ≤ 0.01 m (stick) — C4's band | gated |
| Slide at θ 20°, μ 0.3, against its closed form | within 0.03 relative | gated |
| Interpenetration, normal gap at the end | ≤ 0.5 h (C3's band) | gated |
| Resolution h/2 at θ 30°, μ 0.3 | reported | reported |

**Today.** Runnable. Recorded caveat: #1224, contact's total energy grows with refinement.

## 7. V6 — wave propagation

**Source.** d'Alembert's solution for a 1D P wave in a laterally constrained column,
c_p = √(M/ρ), M = E(1 − ν)/((1 + ν)(1 − 2ν)); the reflection coefficient at a truncated base: −1
in velocity at a fixed face, 0 at an ideal Lysmer & Kuhlemeyer (1969, J. Eng. Mech. Div. 95(EM4))
viscous boundary at normal incidence.

**Model.** Plane strain column 2 cells wide, `fix xmin x`, `fix xmax x` (constrained), length
L = 100 m, ρ 2000 kg/m³, E 1.0e8 Pa, ν 0.25 → M 1.2e8 Pa, c_p 244.9 m/s. No gravity. Mode F,
`bspline2`, FLIP 0.99 (PIC 0 reported), h 1 m (and 0.5 m reported). A right-going Gaussian velocity
pulse of width 20 h seeded through `mpm particle … -v -s`, with the consistent stress
σ_yy = −ρ c_p v_y (a travelling wave, not a standing one). Stations at L/4, L/2, 3L/4; the base at
y = 0 is `fix ymin y` — the only option today.

**Pre-registered metrics.**
| Metric | Band | Status |
|---|---|---|
| Arrival time of the pulse peak at the L/2 and 3L/4 stations | within ±1 % of the d'Alembert time | gated |
| Peak velocity retained at 3L/4 | ≥ 0.95 of the seeded peak (FLIP 0.99) | gated |
| Pulse shape at 3L/4: L2 error against the translated pulse | ≤ 0.10 | gated |
| Reflected peak at L/4 after the base, over the incident peak | **≤ 0.05 is the target of an absorbing base.** Today the base is `fix`, so the expected value is ≈ 1.0 — an **expected miss**, recorded against #1326 | gated (expected miss) |
| PIC (alpha 0): amplitude retained | reported (shows PIC dissipation) | reported |

**Today.** Travel, amplitude and shape are runnable. Absorption is blocked by #1326 (filed for this
brief). A 2D Lamb problem was considered and left out: without an absorbing boundary its domain must
be large enough to hold every reflection out of the window, which tests the box size, not the method.

## 8. Results

**Run.** 2026-12-16, every leg on one build of this branch: `ladrunoBuild` =
`f7da6145f65314ef9b871f76812027491839ddd1`, which is `ladruno` eb972efdf plus docs-only commits, so
the engine is `origin/ladruno`'s. Runs were serial, one heavy job at a time. The bands are the ones
registered in §2–§7, none widened. Each benchmark's script, results JSON, figure, viewer still and
learning notes live in the MPM Habitat, `gitAPE\ladruno_mpm\Plan\validation\V<n>-…\README.md`.
The particle files (`.ladruno`, opened in apeGmshViewer as in `Plan\validation\VIEWER.md`) are in
the Seafile companion `ladruno-mpm-companion\validation\V<n>\`.

### 8.1 Verdict per class

The fork can already reproduce three of the six classes:
- **consolidation** (V4);
- **shallow bearing capacity** (V3);
- **onset of an undrained slope collapse** (V2).

These agree with closed forms, or with the fork's own FE, to within a few percent. The other three
are each held back by one engine behaviour, each filed:
- **granular flow** (V1, #1339, the column dilates);
- **contact on a surface not aligned with the grid** (V5, #1330);
- **waves at the registered resolution** (V6, numerical dispersion at 5 cells per pulse width; it
  passes at 10).

| # | Class | Registered grade | Verdict | What it needs |
|---|---|---|---|---|
| V1 | Granular column collapse / runout | **miss** at a = 0.5, 1, 2, 3, 6 (volume guard: Σ V_p +9 % … +32 %) | **blocked** | #1339 (the flow dilates, bulk included); #1340 (KE of a FLIP deposit at rest) |
| V2 | Slope collapse (undrained) | **hit**: N_s within ±1.2 % of the FE at 8/16/32 cells | **ready** for onset; runout **blocked** | runout: #1343 (no mode A → F handoff); frictional slope #1327; realistic runout needs softening (ADR-232 §1) |
| V3 | Rigid footing, shallow | **hit**: q_lim/((2+π)k) = 0.974 at r3, band [0.97, 1.08] | **ready** (shallow); deep reported | a pinned deep-penetration reference (Hu & Randolph 1998 not pinned) |
| V4 | Consolidation (Terzaghi, Mandel) | **hit**: 16/16 legs pass their 232l bands, both bases, routes E and S | **ready** | — (caveats #1124–#1127, #1110 stand) |
| V5 | Frictional contact on an inclined slab | **miss**: θ 30° μ 0.3 slides 0.017 m against 0.977 m; θ 20° misses; stick passes | **blocked** off-grid; grid-aligned works (control within 0.1 %) | #1330 (staircase normals arrest the block, even at μ 0) |
| V6 | Wave propagation | **miss** at the registered h = 1 m (arrival +3.1 %, shape L2 0.20); peak 0.954 hits; reflection misses as expected | **close**: h = 0.5 m passes every travel gate; second-order in h | ≥ 10 cells per pulse width; absorbing base #1326 |

### 8.2 Per benchmark

**V1 — miss (blocked by #1339).** Every column gains volume while it collapses: 1.094, 1.098, 1.140,
1.211, 1.324 of V₀ at a = 0.5, 1, 2, 3, 6. Because the ±5 % guard fails, no runout is graded. The gain
is made in the first ~2 s after release and then stays. About half of it sits in a few stretched toe
particles at the base (J up to 8), and the other half is spread through the bulk, from +3.3 % at
a = 0.5 to +15.6 % at a = 6. DruckerPrager here already returns with ρ̄ = 0 (ψ 0), so the dilation is
not the flow rule. Its source is untraced and is filed for MPM as #1339.

Measured on the particles with J < 1.5 only, the front lands on Lube's law at a ≤ 1 (0.99 and 1.01
of it) and within 25 % above that. This is a diagnostic, not a grade. φ moves the runout the right
way: 4.88, 4.33 and 3.11 at φ 25°, 30° and 35°, at a = 2.

Under pure FLIP, the particles on the no-slip base keep the velocity they arrived with, so the
deposit's KE never reaches zero (#1340). At a = 2, halving h to R₀/16 cuts the gain from +14.0 % to +8.9 %
and the runout from 4.33 to 3.85, so part of the dilation is resolution. The first attempt at that
leg died with exit 132 (illegal instruction) and no hardware event. Its one re-run completed, so it
is not filed.

**V2 — onset hit; runout not run.** The registered case is β 45°, D 1.5, c_u 50 kPa, γ 20 kN/m³,
H 10 m:

| cells across H | N_s FE | N_s MPM | MPM vs FE |
|---|---|---|---|
| 8 | 5.570 | 5.615 | +0.8 % |
| 16 | 5.528 | 5.552 | +0.4 % |
| 32 | 5.506 | 5.441 | −1.2 % |

At λ_c, σ_xy reaches c_u along a deep band under the toe. The published N_s was never pinned to a
page: Taylor's chart reads near 5.5 for this case, but that reading is not used as a reference.

The MPM ladder works much harder than the FE's: 2575 failed attempts at r16 against 58. The runout
row is recorded as not run, as the brief requires. `mpm mode explicit` is refused after the first
step of an epoch, and `mpm reset` would re-seed the undeformed slope. Filed as #1343.

**V3 — hit.** q_lim/((2+π)k), averaged over s 0.03–0.05 m: r1 1.082, r2 1.013, **r3 0.974**. The
registered window sits on the rising branch. The r3 curve then levels at 1.022 and, after a cell
crossing at s ≈ 0.065 m, at 1.09, so a plateau reading straddles the band's upper edge. The window is
232j L3's and stays. The deep r2 run climbs in one step per cell crossed, to 1.72 at s = B. It stays
reported, because the deep reference was never pinned.

**V4 — hit.** All four 232l cases (T2p, T3, T6 Terzaghi, T6 Mandel) pass at gimp and bspline2, with
stabilization off and auto. That is 12 gated legs and 4 reported, all on the campaign build. At T_v
0.05 the pressure at the impervious base reads 1.023 p₀, which is gone by T_v 0.10, and the gate
passes.

**V5 — miss (blocked by #1330).**

| leg | slide at 1 s | closed form |
|---|---|---|
| θ 30°, μ 0.3 (registered) | 0.0170 m | 0.9768 m |
| θ 20°, μ 0.3 | 0.0008 m | 0.2445 m |
| μ 0 | 0.0426 m | 2.0333 m |
| h/2 | 0.0253 m | 0.9768 m |
| μ 0.7 stick | passes (0.0023 m ≤ 0.01) | — |
| control: grid-aligned slab, tilted gravity | 0.9782 m | 0.9768 m |

No leg penetrated. The block arrests on the staircase surface at every friction value, including
μ 0. The contact normals, taken from the mass gradient, point up the steps, so each step face acts
as a wall. Filed as #1330. The control on the grid-aligned slab slides within 0.1 % of the closed
form.

**V6 — miss at the registered resolution; passes at h/2.**

| h | arrival L/4, L/2, 3L/4 | peak at 3L/4 | shape L2 at 3L/4 |
|---|---|---|---|
| 1 m (FLIP 0.99, registered) | +3.27 / +3.10 / +2.68 % (band ±1 %) | 0.954 (≥ 0.95, hit) | 0.196 (≤ 0.10, miss) |
| 0.5 m | +0.82 / +0.93 / +0.76 % | 0.990 | 0.069 |
| 0.25 m | +0.41 / +0.15 / +0.19 % | 0.997 | 0.047 |

The arrival error falls as h², the signature of the basis's dispersion at 5 cells across the 5 m
pulse. At h = 0.5 m, every travel gate passes. The reflection off the fixed base is 0.88–1.00 of the
incident peak, the expected miss against #1326. PIC at h = 1 keeps 0.52 of the peak.

### 8.3 Published references: pinned or not

| Benchmark | Reference used | Pinned |
|---|---|---|
| V1 | Lube et al. (2005) law, 1.2a / 1.9a^(2/3), as quoted in the brief | law quoted, primary not read |
| V2 | the fork's FE (gated); Taylor (1937) / Griffiths & Lane (1999) N_s | FE yes; published N_s **not pinned** |
| V3 | Prandtl (2+π)k, closed form; Hu & Randolph (1998) deep | Prandtl yes; Hu & Randolph **not pinned** |
| V4 | Terzaghi, Mandel series (232l oracles) | yes |
| V5 | rigid-block closed form g(sinθ − μ cosθ)t²/2 | yes |
| V6 | d'Alembert translation | yes |

### 8.4 Issues opened by the campaign

#1326 (absorbing boundary), #1327 (strength reduction), #1330 (contact on a staircase slope), #1332
(LadrunoBrick `brickW` does not ramp), #1339 (column collapse dilates), #1340 (pure-FLIP KE at
rest), #1343 (no mode A → F handoff). The viewer gaps found on the way (particle pick and history,
colour by body) are closed on an apeGmsh branch (ADR 0134 Amendment 5, not yet on main). The global
histories (q(s), contact tallies, KE) reach the `.ladruno` with #1335.
