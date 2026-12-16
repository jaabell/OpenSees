---
title: "WP-308 — MPM validation campaign: published benchmarks, one per problem class"
project: Ladruno
status: brief — step 1, pre-registered, NO runs. Waits for the owner's approval of the list.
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

*Not run. Step 2 starts after the owner approves this list.*
