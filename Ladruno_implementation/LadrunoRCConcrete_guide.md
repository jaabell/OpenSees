---
title: "Ladruno nonlinear layer-shell RC — implementation guide (theory · architecture · usage · quirks)"
project: Ladruno
type: reference / user + developer guide
status: shipped — Phase 1 / 2a / 2b.1 / 2b.2a / 2b.2b / 2b.2c.1-4a + IMPL-EX (4a) + Phase 3 (3a tension stiffening + 3b crack-band lch regularization + 3b-struct mesh-objectivity gate) + Phase 4b (finite-strain view LadrunoRCFiniteStrain, classTag 33018); cyclic material physics + regularization + finite-strain view COMPLETE. Remaining: quantitative Tran–Wallace experiment match, inclined/notched-panel structural objectivity (staged Zone-B), Phase 5 (LadrunoSolidShell through-thickness host). MERGED PRs #155 #192 #239 #245 #246 #253 #263 #266 #273 #277 #281 #282
classTag: 33015 (small-strain views) · 33018 (LadrunoRCFiniteStrain, finite-strain view)
material: "nDMaterial LadrunoRCConcrete — 3D / PlaneStress / PlateFiber views · nDMaterial LadrunoRCFiniteStrain — finite-strain (Hencky) view"
related:
  - "[[19_ladruno_rc_shell_adr]]"
  - "[[rc_shell_phase3plus_handout]]"
  - "[[LadrunoConcrete3D_user_guide]]"
  - "[[Ladruno_materials_guide]]"
  - "[[LadrunoRebarBuckling_guide]]"
  - "[[LogStrain_guide]]"
  - "[[LEDGER_quirks]]"
tags:
  - material
  - rc-shell
  - mcft
  - plane-stress
  - compression-softening
  - aggregate-interlock
  - crack-band
  - finite-strain
  - architecture
  - reference
---

# Ladruno nonlinear layer-shell RC — implementation guide

> [!abstract] What this stack is, in one paragraph
> The **nonlinear layer-shell RC** capability lets OpenSees model cracking, softening,
> cyclically-degrading reinforced-concrete **walls, slabs, shells and membrane panels** with
> **zero element or section edits** — the missing physics is delivered as a *material*. At its
> core is `nDMaterial LadrunoRCConcrete` (classTag **33015**): a plastic-damage concrete that
> keeps `ASDConcrete3D`'s verified spine (spectral effective-stress split, dual tension/compression
> damage, Lubliner–Lee–Fenves biaxial envelope, Bažant–Oh crack-band regularization) and adds the
> **physics `ASDConcrete3D` lacks** for RC — MCFT **compression (transverse-tension) softening**,
> a **degrading aggregate-interlock** shear-transfer law (monotonic bound → cyclic friction-slip →
> X-cracking + wear → retention curves), **tension stiffening**, **IMPL-EX** robustness, and a
> consistent tangent that honours the new couplings. It ships as **one multi-dim class** offering
> `ThreeDimensional` / `PlaneStress` / `PlateFiber` views, so the same material that runs on a 3D
> brick drops into a `LayeredShell` under `ASDShellQ4`. A **finite-strain companion**
> `LadrunoRCFiniteStrain` (classTag **33018**) lifts the same kernel to large strain for
> `LadrunoBrick -geom finite`. **Every added layer is a flag, default OFF** — with all flags off the
> material is trajectory-faithful to `ASDConcrete3D`.

This document is the **complete implementation reference** for the stack, in four parts:

- **Part I — Theory** — the constitutive gap and every physics layer, with equations.
- **Part II — Architecture** — how it is built: the header-only kernel, the "one kernel, many
  views" class map, the element/section seam, the finite-strain companion, state &
  serialization, registration, and the test harness.
- **Part III — Usage** — command grammar, worked examples, the cyclic explicit solver recipe,
  recording, units.
- **Part IV — Quirks** — the consolidated gotchas (the canonical copies live in [[LEDGER_quirks]]).

For the full decision log (D1–D6), the seam analysis, and the phased plan, see the source ADR
[[19_ladruno_rc_shell_adr]]. For the spine it clones, see [[LadrunoConcrete3D_user_guide]]. For
the forward plan (Phase 5 + remaining gates), see [[rc_shell_phase3plus_handout]].

---

## Contents

**Part I — Theory**
- [[#1 The constitutive gap|1. The constitutive gap]]
- [[#2 The inherited plastic-damage spine|2. The inherited plastic-damage spine]]
- [[#3 MCFT compression softening (`-beta`)|3. MCFT compression softening]]
- [[#4 Aggregate-interlock shear transfer|4. Aggregate-interlock shear transfer]]
- [[#5 Tension stiffening (`-tensStiff`)|5. Tension stiffening]]
- [[#6 Crack-band regularization (`-autoRegularization`)|6. Crack-band regularization]]
- [[#7 IMPL-EX robustness (`-implex`)|7. IMPL-EX robustness]]
- [[#8 The finite-strain (Hencky) lift|8. The finite-strain lift]]
- [[#9 Objectivity — the §14.11 split|9. Objectivity — the §14.11 split]]

**Part II — Architecture**
- [[#10 Material, not element — the keystone seam|10. Material, not element]]
- [[#11 One kernel, many views — the class map|11. One kernel, many views]]
- [[#12 The shell path and the σ33 condensation|12. The shell path]]
- [[#13 The finite-strain companion (`LadrunoRCFiniteStrain`)|13. The finite-strain companion]]
- [[#14 State, serialization and the IMPL-EX runtime|14. State & serialization]]
- [[#15 Registration and dispatch|15. Registration & dispatch]]
- [[#16 The verification harness|16. The verification harness]]

**Part III — Usage**
- [[#17 Command grammar|17. Command grammar]]
- [[#18 Worked examples|18. Worked examples]]
- [[#19 The cyclic quasi-static explicit recipe|19. The cyclic explicit recipe]]
- [[#20 State recording|20. State recording]]
- [[#21 Units|21. Units]]

**Part IV — Quirks**
- [[#22 Consolidated quirks|22. Consolidated quirks]]

**Appendices**
- [[#A. Phase and PR history + V&V matrix|A. Phase/PR history + V&V matrix]]
- [[#B. References|B. References]]

---
---

# Part I — Theory

## 1. The constitutive gap

The deficiency that makes OpenSees **over-predict squat-wall capacity** and **miss cyclic
pinching** is **constitutive, not elemental**. For an in-plane-loaded wall the structural shear
`V` lives in the **membrane** block (`γxy`/`τxy`), so it is governed by the plane-stress
*constitutive* law — not by transverse shear and not by element technology. Two physics are
missing from `ASDConcrete3D`:

1. **No compression softening from transverse cracking.** `ASDConcrete3D`'s compressive measure
   uses only the negative effective-stress principals; its biaxial Lubliner envelope is **not** the
   cracked-strut softening that MCFT captures. A diagonal compression strut that is simultaneously
   cracked transversely should lose strength — `ASDConcrete3D` does not model that, so it
   over-predicts strut capacity.
2. **No crack-plane shear-transfer / retention term.** A pure rotating-crack damage model is
   *coaxial* — it has no independent crack-plane shear stiffness, so it cannot carry (or *bound*)
   cracked shear, and it structurally cannot produce cyclic **pinching** (which needs a crack that
   opens/closes and slides during the cycle).

These gaps are closed by adding **four RC physics layers** (Part I §3–§6) on top of the cloned
spine (§2), each a flag that is **OFF by default** so the baseline is byte-faithful.

> [!tip] The headline use case
> **Squat / shear-controlled RC walls.** The MCFT `β` softening + the aggregate-interlock cap
> directly correct the over-predicted diagonal-strut capacity; the cyclic friction-slip + X-crack
> wear give the pinching and cyclic strength decay a rotating-coaxial model cannot. Slabs/shells in
> bending, 2D membrane panels, and 3D continuum RC are the other targets (Part III §18).

## 2. The inherited plastic-damage spine

The base law is `ASDConcrete3D`'s plastic-damage spine, cloned **verbatim** into the header-only
`LadrunoRCKernel.h` (see [[LadrunoConcrete3D_user_guide]] for the full theory):

- **Spectral effective-stress split** `σ̃ = σ̃⁺ + σ̃⁻` into tensile / compressive cones via the
  eigenprojectors `PT`/`PC` of `σ̃`.
- **Dual damage** `dt` (tension) and `dc` (compression), each driven by its own equivalent-strain
  measure on a **tabulated backbone** (`-Te/-Ts/-Td`, `-Ce/-Cs/-Cd`).
- **Lubliner–Lee–Fenves biaxial envelope** (`fb = 1.16 fc`, `Kc`, `γ = 3(1−Kc)/(2Kc−1)`) raising the
  effective-compressive measure in the tension–compression quadrant.
- **Crack-band (Bažant–Oh) `lch` regularization** so dissipated energy is mesh-objective (§6).
- **Crack-closure** spectral reassembly (per-step recompose = unilateral closure) and an optional
  IMPL-EX path (§7).

The assembled nominal stress is `σ = (1 − dt̄)·ST + (1 − dc̄)·SC` (with the MCFT `β` factor inserted
on the compressive cone, §3). Backbones are point lists (strain `e`, stress `s`, optional damage
`d`), exactly the `ASDConcrete3D` `HardeningLaw` format:

```
-Ce e0 e1 e2 …   -Cs s0 s1 s2 …   [-Cd d0 d1 d2 …]     # compression (>=2 points)
-Te e0 e1 e2 …   -Ts s0 s1 s2 …   [-Td d0 d1 d2 …]     # tension (>=2 points)
```

`-Ce`/`-Cs` and `-Te`/`-Ts` are **required and equal length** (≥2); `-Cd`/`-Td` are optional (pad to
zero ⇒ pure plastic, no damage). The peak of `-Ts` is `ft`; the peak of `-Cs` is `fc'`.

> [!important] Two spine-cloning gotchas (Quirk §22.1)
> (1) The equivalent-strain measure needs the `/E` division — a `β`-ratio test cannot catch its
> omission; only an **absolute-stress** test can. (2) The effective-stress backbone `q` is
> **E-consistent by construction** (`buildBackbone` mirrors the `ASDConcrete3D` `HardeningLaw`
> constructor + `adjust()`), **not** `q = y/(1−d)` on raw points.

One deliberate departure from the clone (WP-246): the trial equivalent measure is shifted by the
committed overshoot of the surface, so re-solving a committed strain returns the committed stress
(Quirk §22.4a).

## 3. MCFT compression softening (`-beta`)

The Modified Compression Field Theory (Vecchio & Collins 1986) softens the compressive **strength**
by the transverse cracking strain:

$$\beta = \frac{1}{0.8 + C\,\varepsilon_1} \le 1, \qquad \frac{\partial\beta}{\partial\varepsilon_1} = -C\,\beta^2, \qquad C = 170\ \text{(default, }\texttt{-betaC}\text{)}$$

where `ε1` is the average principal **tensile** (cracking) strain transverse to the strut, and the
realised compressive peak becomes `|σc| = β·fc'`. The assembled stress with `β` is
`σ = (1 − dt̄)·ST + β·(1 − dc̄)·SC` (Derivation B), and the consistent tangent carries the `−C β²`
cross-term.

> [!note] The coefficient `C` (`-betaC`, Ladruno C2, 2026-09-26)
> `C = 170` is `0.34/ε0` with a hard-wired `ε0 = 0.002`. Vecchio–Collins 1986 write the factor as
> `1/(0.8 + 0.34 ε1/|ε'c|)`, i.e. `C = 0.34/|ε'c|` of the actual concrete: 189 for PV20
> (`ε'c = 1.8e-3`), 155 for PV19 (2.2e-3), 179 for PV27 (1.9e-3). `-betaC $C` sets it; the default 170
> is bit-identical to the pre-C2 kernel. PV panels (validation repo, `03_layered_shell/pv_panels`,
> `mcft` flags + `-crackedNu 0`): `C = 170` → PV20 / PV19 / PV27 peak 4.62 / 4.08 / 6.41 MPa;
> `C = 0.34/ε'c` → 4.53 / 4.15 / 6.30 MPa (test 4.26 / 3.95 / 6.35; MCFT hand solution for PV20 4.55).

> [!important] β scales the STRENGTH axis — the blocking correctness gate (ADR D4)
> `β` must scale the **stress/strength axis** (the effective-compressive backbone value `q` fed into
> `dc`), **never** the *strain abscissa* fed to the equivalent-strain measure. Scaling the abscissa
> merely slides the lookup along a fixed non-linear curve, giving a realised peak `hc(β·xc) ≠ β·fc'`.
> Proven **three ways** (numpy oracle, standalone g++, end-to-end OpenSees): hold confined
> compression, sweep `ε1`, assert realised `|σc| = β(ε1)·fc'` exactly. **SFI-MVLEM = FSAM ≠ MCFT** —
> do not mistake the FSAM material for an MCFT oracle.

> [!note] Avoiding double-count with the Lubliner envelope — `-lublinerReduced`
> The Lubliner envelope already raises the effective-stress measure in the tension–compression
> quadrant where struts live. Stacking `β` on top double-penalises that quadrant. `-lublinerReduced`
> reduces the t–c interaction so transverse tension is counted **once**; `β` and `Kc` are meant to
> be calibrated **jointly** against a tension–compression panel battery (Kupfer + Vecchio–Collins).

## 4. Aggregate-interlock shear transfer

The crack-plane shear-transfer capability is built in four cumulative sub-laws; each is a flag, and
each lives **inside** the previous block (`-xcrack` ⇒ `-cyclic` ⇒ `-interlock`).

### 4.1 Monotonic shear bound — `-interlock` (Phase 2a)

The material freezes the in-plane crack **normal** `(c,s)` at the first crossing of `crackStrain`,
and thereafter **clips** the smeared (damage-reduced) crack-plane shear `τ_sm = m_σ·σ_ip` to the MCFT
crack-shear limit:

$$v_{ci,\max} = \frac{0.18\sqrt{f_c'}}{0.31 + 24w/(a_g+16)}, \qquad w = \langle\varepsilon_n\rangle\, s_\theta$$

`w` = crack width (Macauley of the strain normal to the **frozen** crack × spacing `s_θ`), `a_g` =
aggregate size (`-agg`, default 16). This is a **bound on the existing shear**, *not* a replacement
with bare-elastic `G·γ` (the bare-elastic-then-cap form was **rejected** in a 59-agent review for a
cracking-instant discontinuity + tangent inconsistency). Below the cap the stress is unchanged
(continuous). The consistent tangent below the cap is the baseline; at the cap it is the exact
rank-1 removal `Dtan -= (1−betaSrMin)·m_ε⊗(m_σ·Dtan)`, exact because `m_σ·m_ε = (c²+s²)² = 1`.

> [!tip] Interlock engages only under NON-proportional loading (Quirk §22.3)
> Under *proportional* shear the crack forms on the principal plane, so `g_nt = 0` and interlock is
> inert. It activates when the loading path rotates the principal directions away from the frozen
> crack — i.e. in real panels / non-radial paths.

### 4.2 Cyclic friction-slip — `-cyclic` (Phase 2b.1)

`-cyclic` promotes the crack-plane shear to an **independent incremental friction-slip state**:

$$\tau_{cr} = \mathrm{clamp}\bigl(\tau_{cr}^{c} + G_{\text{slip}}\,(\gamma_{nt} - \gamma_{nt}^{c}),\; \pm v_{ci,\max}(w)\bigr), \quad G = \frac{E}{2(1+\nu)}$$

with the slip origin frozen at crack capture (seeded to `clip(τ_sm)` for stress continuity). The
crack width `w` is now **reversible** (current opening, not the monotone max) so crack closure raises
the cap (capacity recovery). State = two committed scalars `{τcr, γcr}`. It diverges deliberately
from FSAM in three respects: the cap is MCFT `v_ci,max(w)` not Coulomb `μ·f_n`; the default slip
stiffness is the full elastic `G` not `0.4·Ec`; an open crack still transfers shear up to the
width-degraded cap rather than collapsing to zero.

> [!note] Pinching is a PANEL effect (Quirk §22.4)
> At a material point with a fixed crack and constant normal strain the loop is *fat*; a pinched
> waist needs the crack to open/close during the cycle (principal rotation), which only happens in a
> meshed wall. The material gives the **ingredients** (reversal re-capping, friction unload at
> stiffness `G`, capacity recovery on closure); the waist emerges at the structural scale.

### 4.3 Second crack (X-cracking) + cyclic wear — `-xcrack` (Phase 2b.2b)

`-xcrack` adds an orthogonal crack 2 (normal `(−s,c)`) that freezes when the strain normal to *that*
plane reaches `crackStrain`. The interlock cap then uses the **governing (most-open) crack's
opening** `v_ci,max(⟨max(εn1, εn2)⟩·s_θ)` — so the **reverse** shear direction is also capped (a
single crack only capped one direction). There is **one** friction state and **one** governing cap —
no double-count (the design-workflow's two-state SUM provably double-counted ≈2·v_ci,max).

Cyclic wear is an irreversible Archard-style knockdown driven by the **cumulative crack sliding
distance** `slipCum` (not peak slip, which saturates in cycle 1 at constant amplitude):

$$k_n = \max\bigl(\text{degMin},\; 1 - \text{degKappa}\cdot\mathrm{clamp}(\text{slipCum}/\text{degSlipRef}, 0, 1)\bigr), \qquad v_{ci,\max} \leftarrow k_n\, v_{ci,\max}$$

Driven by the **committed** `slipCum` ⇒ tangent-neutral. Verified caps `2.90 → 2.50 → 2.10` over
three cycles. Knobs: `-degKappa` (0.5), `-degSlipRef` (0.01), `-degMin` (0.1).

### 4.4 Crack-shear retention curve — `-shearRetention` (Phase 2b.2c.1)

The cyclic crack-plane **slip stiffness** `G_slip` in the friction predictor is selectable. The
`v_ci,max(w)` **cap is unchanged** in every mode; all modes reduce to `mcft`.

| `-shearRetention <mode>` | `G_slip` | meaning |
|---|---|---|
| `mcft` (default) | `G = E/2(1+ν)` | full elastic slip stiffness — the shipped DSFM-with-slip law |
| `const` | `μ·G` | classic constant retention (Rots/Červenka); `μ = -shearRetFactor` ∈ (0,1], default 0.4 |
| `dsfm` | `G·(0.31/denom)` | DSFM width-degraded (`denom = 0.31 + 24w/(a_g+16)`); `→ G` at `w=0` |
| `rots` | — | rotating-coaxial: the fixed-crack shear is skipped ⇒ identical to `-interlock` OFF |

`const`/`dsfm` imply `-interlock -cyclic`; `rots` implies `-interlock`. Omitting it (or `mcft`) is
2b.2b byte-identical. Because `const`/`dsfm` parametrize the *slip* stiffness, they bite only on the
`-cyclic` path; on the 2a monotone-clip path they are inert (same `v_ci,max` plateau).

## 5. Tension stiffening (`-tensStiff`)

Between cracks, bonded reinforcement carries part of the tension, so the **average** concrete tensile
stress stays **above** the bare fracture-energy softening curve. Phase 3a adds this as an opt-in
**stress floor** on the live in-plane principal tensile axis `p1`:

$$\sigma_{ts}(\varepsilon_1)=\begin{cases}\dfrac{f_t}{1+\sqrt{c\,\varepsilon_1}} & \texttt{vc}\ \text{(MCFT / Bentz)}\\[2ex]\dfrac{\alpha\,f_t}{1+\sqrt{500\,\varepsilon_1}} & \texttt{cm}\ \text{(Collins–Mitchell)}\end{cases}$$

with `f_t` the tension-backbone peak and `ε1` the **composite** (reinforced) membrane principal
tensile strain. **Default `c = 200` since Ladruno C2 (2026-09-26)** — the Vecchio–Collins 1986 MCFT
constant (`f1 = ft/(1+√(200 ε1))`), which is what reproduces the MCFT Table 2 PV20 response; it was
500 (Collins–Mitchell 1991, identical to `cm`) before. Pass `-tensStiffC 500` for the pre-C2 `vc` curve.
`ε1` is the *same* `ε1` the MCFT `β` uses (perfect-bond compatibility), so it needs no
separate steel layer's strain. The floor injects `Δ = σ_ts(ε1) − n^T σ n` along `p1` (rank-1, only
when `Δ>0`); it is active **only post-crack** (`ε1 ≥ ε_cr`). Equibiaxial (degenerate `p1`) floors
**both** in-plane normals. `vc` with `c=500` ≡ `cm` with `α=1`.

### 5.1 Cracked-state Poisson ratio (`-crackedNu`, Ladruno C2)

The spine is an isotropic effective-stress model: the predictor is `σ̃ = σ̃_n + C0(E,ν):Δε`. With
`ν` kept after cracking, the strut effective stress carries the Poisson term of the transverse
tensile strain, `σ̃2 ∝ ε2 + ν ε1` (ε1 ≈ 2–4e-3 in a shear panel), so the strut is unloaded by the
crack opening. The MCFT/DSFM convention is `ν = 0` once cracked. `-crackedNu $ν_c` switches the
elastic operator (predictor **and** every tangent built on it, and the `-cyclic` slip modulus
`G = E/2(1+ν)`) to `ν_c` the first time the in-plane principal tensile strain reaches the cracking
strain `ε_cr` (`-crackStrain`, default `ft/E`). The switch is an **irreversible latch**
(`nuCracked`, serialized, a recorder response) and is stress-continuous (the effective stress is
incremental); the step that cracks uses `ν_c` for its whole increment. Off by default
(bit-identical). `getInitialTangent` keeps the elastic `ν`; in the condensed views it is the
σ33 = 0 Schur complement (WP-241; before, the raw C0 block, λ + 2μ in plane). With the default
`-crackGate strain` the latch also fires on Poisson expansion in compression (§5.2).

PV panels, `mcft` flags (`-beta -lublinerReduced -tensStiff vc -tensStiffC 200`), elastic `ν = 0.2`:

| `C` / `ν` after cracking | PV20 | PV19 | PV27 |
|---|---|---|---|
| 170, `ν` = 0.2 kept (pre-C2) | 4.25 (−0.2 %) | 3.71 (−6.0 %) | 5.93 (−6.6 %) |
| 170, `-crackedNu 0` | 4.62 (+8.3 %) | 4.08 (+3.3 %) | 6.41 (+0.9 %) |
| `0.34/ε'c`, `-crackedNu 0` | 4.53 (+6.4 %) | 4.15 (+5.0 %) | 6.30 (−0.9 %) |
| test / MCFT hand | 4.26 / 4.55 | 3.95 / 4.16 | 6.35 / 6.61 |

`-crackedNu 0` reproduces the global `ν = 0` run to 0.1 % (4.615 vs 4.616 MPa) while keeping the
elastic `ν` before cracking. With `C = 0.34/ε'c` the PV20 internal variables at the MCFT peak
(γ = 8.06e-3) are θ = 36.1° (Table 2: 36.3°), |fc2|/f'c = 0.46 (0.45), fsx = 310 (305), fsy = 297 (297)
MPa. PV20's +6 % is the MCFT's own over-prediction of this panel (+7 % hand solution), not a fit
residual; the PV20 match with `ν` kept was a cancellation.

> [!warning] Monotonic-scope (v1) (Quirk §22.13)
> `σ_ts` is a function of the **live** `ε1` (no `ε1max` memory). Because `σ_ts` *decreases* with `ε1`,
> on **unloading** the floor **re-inflates** — correct on the monotone loading branch (slab /
> distributed-reinforcement pushover) but **not** a hysteretic cyclic-tension model. **Use
> `-tensStiff` for monotonic / pushover analyses.** Combined with `-interlock`, TS uses the *live*
> `p1` while interlock uses the *frozen* crack normal — validated for **proportional (non-rotating)**
> loading; an `ε1max`-envelope + secant-unload + frozen-plane TS is the documented cyclic upgrade.

### 5.2 Spatial add-on plane and the damage crack gate (`-addonPlane`, `-crackGate`, Ladruno WP-241)

**`-addonPlane {membrane|spatial}`.** The add-ons (β, the tension-stiffening floor, the cracked-ν
latch) read the principal tensile strain `ε1` and its direction `p1`. `membrane` (default) reads
the x–y block `{εxx, εyy, γxy}`, as every release before WP-241 did (the shell and plane views).
`spatial` reads the full 3×3 strain tensor: `ε1 = λmax`, `p1` a 3D unit vector, and the dual
`dε1/dε = Voigt(p1 ⊗ p1)` (engineering shear). A repeated top eigenvalue (multiplicity `m`, e.g.
`ε22 = ε33` in a laterally symmetric fibre) uses the average over the `m` eigenvectors; the TS
floor then pins each of the `m` normals (`meas · inj = 1` for every `m`). For an x–y state whose
largest principal lies in x–y, `spatial` reproduces `membrane` to round-off; under a 90° swap of
the shear plane (γxy ↔ γxz) `spatial` is exactly invariant and `membrane` is not (the x–z shear
gets no add-on at all). It is the plane the beam-fibre view (a later WP of program #1131) uses, where the
section shear sits in γxy **and** γxz. The fixed-crack interlock is an x–y object (2D normal,
scalar slip), so `-addonPlane spatial` refuses `-interlock/-cyclic/-xcrack/-shearRetention`.

**`-crackGate {strain|damage}`.** What opens the cracked-ν latch and the TS floor. `strain`
(the membrane default) is `ε1 ≥ ε_cr`. `ε1` is the **total** principal strain, so Poisson
expansion opens it in plain compression: a plane-stress point in uniaxial compression reaches
`ν|εyy| = ε_cr` at ≈ 0.42 f'c, latches `-crackedNu`, and the step diverged (WP-241 probe; quirk
"cracked-ν latch fires in plain compression"). `damage` (the spatial default) requires tensile
damage: the tensile threshold `xt` past the peak of the tension backbone (latch: the committed
`xt`, so it lags the crack by one step; floor: the trial `xt`, and `ε1 ≥ ε_cr` too). The
Lubliner tensile measure is zero without a tensile principal stress, so compression alone never
opens it. In a beam every compressed fibre is laterally condensed, so the strain gate would be
the common case there, not an edge case. β is not gated (MCFT reads `ε1` regardless).

Under tension–compression the damage gate opens **below** `ft` (Lubliner), where the bare
principal stress `q` is already under `σ_ts(ε1)`. The full floor there would be a stress jump
(0.5 MPa in a compression + shear fibre; a laterally balanced view then has no root). So with
`damage` the floor is `s·σ_ts(ε1)`, `s = min(1, q_on/σ_ts(ε1_on))` taken on the step the floor
first opens (δ = 0 there, so the onset is continuous) and frozen at commit (history `tsScale`).
The floor stays shut while `q ≤ 0`. A crack that opens at the backbone peak has `s = 1` (uniaxial
tension: identical to `strain`). `strain` is unchanged (`s = 1` always).

Both defaults reproduce the pre-WP-241 material. Wire: RC schema v7, RCF schema v3.

## 6. Crack-band regularization (`-autoRegularization`)

The softening backbones are authored as stress–strain curves, so without regularization the
dissipated energy depends on element size (mesh-dependent softening). Phase 3b adds the Bažant–Oh
**crack-band** scaling (a faithful clone of `ASDConcrete3D`'s `-autoRegularization`): the post-peak
branch is rescaled so the **specific** fracture energy `g_reg = G_f0 · (lch_ref / lch)`, hence the
**physical** dissipated energy `g_reg · lch` is **mesh-objective**.

- `lch_ref` is the length the backbone was authored at; `lch` is the element's
  `getCharacteristicLength()` (EAS-aware on `ASDShellQ4`), latched **once** at the first
  `setTrialStrain` — unless an explicit `-lch $l` is supplied (which then also feeds the interlock
  `s_θ`). Each Gauss-point/layer copy regularizes with **its own** `lch`.
- The rescale runs the same iterative scaling + `adjust()` re-enforcement (E-cap, monotone plastic
  strain, non-decreasing damage) as the reference, so steep backbones stay physically consistent.
  `lch == lch_ref` is an exact no-op.

> [!warning] No silent fallback (ADR D5) (Quirk §22.10)
> If `-autoRegularization` is on but no `lch` resolves (no active element *and* no `-lch`), the
> material **refuses to run** (a `FATAL` + a failed `setTrialStrain`, emitted once) rather than
> silently regularizing with a wrong length. The failure does **not** latch, so an algorithm
> step-retry cannot silently proceed un-regularized.

The **structural** mesh-objectivity is proven by the 3b-struct Bažant-bar gate (a row of `ASDShellQ4`
at three meshes dissipates a mesh-objective total energy; the un-regularized control halves and
snap-back-diverges). The residual: a single scalar `lch` mis-regularizes inclined (~45°) struts by up
to √2, and through-thickness bending-crack energy is not size-objective on the director shell — the
inclined/notched-panel gate and the solid-shell carry those.

## 7. IMPL-EX robustness (`-implex`)

Softening plastic-damage produces an **indefinite consistent tangent** on the softening branch, so a
vanilla Newton solve of a cyclic RC wall stalls. IMPL-EX (Oliver et al. 2008) is the escape: each
step the damage thresholds `xt, xc` and the MCFT `β` are **frozen** by an explicit extrapolation of
the committed history,

$$x_{\text{ext}} = x_n + t_f\,(x_n - x_{n-1}), \qquad t_f = \frac{\Delta t_{n+1}}{\Delta t_n}\,\alpha,$$

so the returned tangent is the **secant** `W_B·C0` with no softening-rate / no `β` cross-term — it
removes the dominant indefinite contribution and lets Newton converge. The **true implicit**
thresholds are recomputed at commit to advance the state and measure the IMPL-EX error
(`implexError` response).

> [!important] What is and isn't frozen (honest scope)
> The **damage** (the softening source) is frozen — the robustness that matters. The spectral
> **projectors** PT/PC are **not** frozen (recomputed from the live stress each call), consistent with
> the material's fixed-projector-secant philosophy. IMPL-EX is **exact on proportional paths**
> (error ~1e-12) and lags `O(Δt)` at rate changes.

> [!warning] Static analysis: the time factor is guarded (Quirk §22.7)
> In a static analysis the "time" is the load factor, whose increment is erratic (and resets at
> `loadConst`), so the raw `Δt_{n+1}/Δt_n` would detonate the extrapolation. The material guards `t_f`
> (falls back to `α`, clamps to `2α`) — supply roughly uniform load steps.

`-implex` is **default OFF** ⇒ fully-implicit, bit-identical. For a *meshed cyclic wall* `-implex`
helps but does not fully cure the reversals — the robust cyclic tool is quasi-static explicit
(Part III §19).

## 8. The finite-strain (Hencky) lift

For large-strain runs (`LadrunoBrick -geom finite`, the future solid-shell) the same physics is
available through `LadrunoRCFiniteStrain` (classTag **33018**, architecture in §13), via the Hencky
(logarithmic-strain) seam (de Souza Neto, Perić & Owen 2008, Box 14.3):

$$\mathbf B=\mathbf F\mathbf F^{\mathsf T},\quad \boldsymbol\varepsilon^e=\tfrac12\ln\mathbf B,\quad (\boldsymbol\tau,\mathsf D)=\texttt{returnMap3D}(\boldsymbol\varepsilon^e),\quad \boldsymbol\sigma=\boldsymbol\tau/J,\quad \mathsf c=\tfrac{1}{2J}[\mathsf D:\mathsf L:\mathsf B]$$

The **same** `LadrunoRCKernel` return map runs verbatim, so every RC flag + IMPL-EX behave
identically — only the strain measure differs. Because the RC spine carries **no tensorial plastic
strain**, the elastic left Cauchy–Green is simply the **total** `B = F Fᵀ` recomputed each step (no
`bᵉ` to track) — the multiplicative split is trivial. This is what makes the lift clean (and is why a
native subclass beats the generic `LogStrain` wrapper — §13).

## 9. Objectivity — the §14.11 split

The constitutive frame-indifference identity `σ(QEQᵀ) = Q σ(E) Qᵀ` splits in two:

- **Isotropic spine — objective.** Scalar `dt`/`dc` and the spectral split are frame-indifferent.
  Verified at the small-strain material point (rotated 30°/90°/127° over a cracked/cyclic/X-cracked
  history) **and** for the finite view (`σ(QF) = Q σ(F) Qᵀ` at two rotations).
- **Directional state — bounded by dSNPO §14.11.** The stored crack **normal** and the
  interlock/friction direction are *directional internal variables* in a fixed frame. The supported
  objective large-rotation route is the corotational **element** (`ASDShellQ4 -corotational`), which
  feeds the material the *de-rotated* strain `QᵀEQ` — objective by construction. The finite-strain
  *material* view (`setTrialF`) does **not** co-rotate the stored crack frame, so a *cracked* point is
  not frame-indifferent under large rotation (a documented xfail; the RC analog of
  `LadrunoJ2Finite`'s backstress co-rotation would flip it — deferred).

**Rule of thumb:** large-rotation **cyclic** walls → corotational element + small-strain
`LadrunoRCConcrete`. Monotonic / isotropic-damage-dominated large-strain solids → `LadrunoRCFiniteStrain`.

---
---

# Part II — Architecture

## 10. Material, not element — the keystone seam

`ASDShellQ4` (AGQ6-I membrane + 4-DOF EAS + MITC4 transverse shear + Hughes–Brezzi drilling + optional
corotational) already equals the LS-DYNA `ELFORM=16` fully-integrated assumed-strain shell;
`LayeredShellFiberSection` already does standard director-stack integration. Rebuilding either re-treads
solved element technology for **zero new physics**. So the keystone decision (ADR D1/D2): **keep the
element and section at the frontier, deliver the missing physics as a material** that drops into the
5-component `PlateFiber` layer view the section already requests.

```
element ASDShellQ4 (unmodified)                       # 8-comp generalized strain E = [exx eyy gxy | kxx kyy kxy | gxz gyz]
   └─ section LayeredShell (unmodified)               # per layer: plane state e(z) = e_m − z·κ
        └─ getCopy("PlateFiber")  →  LadrunoRCConcrete (PlateFiber view, order 5)
```

The element computes `E`, the section forms each layer's `PlateFiber` strain, and `LadrunoRCConcrete`
answers on that seam — **untouched element, untouched section** (ADR adversarial finding: a
`LayeredShellFiberSection` subclass that does not override `getCopy()` is *sliced* to vanilla on the
per-GP clone at `ASDShellQ4.cpp:740`, so v1 needs zero section edit).

## 11. One kernel, many views — the class map

Physics lives in the **header-only, OpenSees-free** `LadrunoRCKernel.h` (namespace
`ladruno_rc_kernel`), numpy-oracle-testable and g++-buildable **before any OpenSees link** — cloned
from the proven `LadrunoJ2Kernel.h`. The OpenSees-facing classes are thin wrappers over it.

| Class | classTag | base | role |
|---|---|---|---|
| `LadrunoRCConcrete` | **33015** | `NDMaterial` | the small-strain material — **one** class, four `getType()` views (`3D` / `PlaneStress` / `PlateFiber` / `BeamFiber`, WP-243) selected by `dim`/`vmap` |
| `LadrunoRCFiniteStrain` | **33018** | `FiniteStrainNDMaterial` | the finite-strain (Hencky) view — `ThreeDimensional`-only, driven by `setTrialF(F)` (§13) |

Kernel contents (all `inline`, plain doubles):

- `struct Params` — material constants + the two `HardeningLaw` backbones (`ht`, `hc`) + every flag.
- `struct RCHist` — the committed/trial history (the **entire** path-dependent state): effective
  stress, total strain, damage thresholds `xt/xc`, the frozen crack frame `{cracked, crackC, crackS,
  wmax}`, the cyclic friction `{tauCr, gammaCr}`, the X-crack/wear `{cracked2, slipCum}`, and the
  IMPL-EX `{xt_old, xc_old, eps1_old}`.
- `returnMap3D(P, eps6, in, …) → (sig6, Dtan6, out)` — the **pure** constitutive update (no global
  state; deterministic given the committed history `in`). Uses an *incremental* elastic predictor
  `SEFF = in.stress_eff + C0:(eps − in.strain)`, so the committed strain in `RCHist` is the de-facto
  committed reference.
- `buildBackbone` / `setupParams` — the E-consistent `HardeningLaw` constructor + `adjust()`.
- `regularize` / `fractureEnergy` / `adjustBackbone` — the Bažant–Oh crack-band scaling (§6).
- `elasticTangent`, `lublinerCriterion`, `computePjj`, the spectral helpers.

> [!note] Why one class, many views (the `LadrunoJ2` / `ASDConcrete3D` pattern)
> The in-plane return map is shared **byte-for-byte** between the `PlaneStress` and `PlateFiber`
> views; the `3D` view is the reduce-to-`ASDConcrete3D` baseline. A single `LadrunoRCConcrete` with a
> `dim` mode + `vmap` index map avoids three sibling classes and three drift surfaces.

## 12. The shell path and the σ33 condensation

| `getType()` | order | components | host / role |
|---|---|---|---|
| `ThreeDimensional` (`3D`) | 6 | `{σxx σyy σzz τxy τyz τzx}` | 3D continuum (`LadrunoBrick`/`stdBrick`); reduce-to-`ASDConcrete3D` baseline |
| `PlaneStress` | 3 | `{σxx σyy τxy}` | 2D continuum / membrane quad; the clean MCFT oracle target — **not** a shell host |
| `PlateFiber` | 5 | `{σxx σyy τxy τyz τzx}` | **the shell path** — rides `LayeredShellFiberSection getCopy("PlateFiber")` |
| `BeamFiber` | 3 | `{σxx τxy τxz}` | **the beam path** (WP-243, §12.1) — rides `NDFiberSection2d/3d getCopy("BeamFiber")`; lateral block balanced against the ties |

The `PlaneStress`/`PlateFiber` views enforce `σ33 = 0` with a **guarded** nested scalar Newton on
`ε33`. This is the one place cloning the stock `PlateFiberMaterial` would be a bug (Quirk §22.14): on
the softening branch `dd22 → (1−d)E → 0`, so the bare `1/dd22` step explodes and the stock loop
**silently returns 0 when unconverged**. The RC view guards the step and **propagates a
non-convergence code** instead.

> [!important] State purity under the σ33 Newton (Quirk §22.15)
> The condensation re-calls the in-plane update ~25× per converged point. All crack/slip state
> therefore depends **only** on the membrane strains and is written only to the *output* history —
> idempotent across the inner re-calls — so the Newton cannot corrupt the committed crack frame.

### 12.1 The BeamFiber view (Ladruno WP-243)

A beam fibre imposes `(εxx, γxy, γxz)`. The lateral block `(εyy, εzz, γyz)` is solved so that the
concrete balances smeared transverse ties of its own direction (`driveBeamFiber` in the kernel):

$$
r = \big(\sigma_{yy} + \rho_y f_s(\varepsilon_{yy}),\;\; \sigma_{zz} + \rho_z f_s(\varepsilon_{zz}),\;\; \tau_{yz}\big) = 0,
\qquad
D^{c}_{RR} = D_{RR} - D_{RL}\,(D_{LL} + T)^{-1} D_{LR},\;\; T = \mathrm{diag}(\rho_y E_{t,y},\, \rho_z E_{t,z},\, 0).
$$

- **Ties.** `-ties ρy ρz fyt Es [-tieHardening b]`: a bilinear kinematic-hardening bar per direction,
  with its committed plastic strain in the material state (wire v8). `ρ = 0` in a direction leaves
  that lateral normal stress free; with no ties the fibre is the uniaxial-stress fibre with two
  shears. Ties are a property of the **material**, so a section that mixes core and cover fibres
  uses two materials (ties on the core one only).
- **Root selection.** The Newton starts from the **committed** lateral strain with a backtracking
  line search on `|r|`. Where `ρ fyt < f_cr` (every specimen of the program's lab set) the lateral
  residual folds at cracking and has more than one root; starting from the committed state follows
  the branch the fibre is on, the rule of the rotating-MCFT strip reference. The g++ gate checks it
  against nested bracketing bisection from the same committed state (B3).
- **Root scan when Newton stalls (WP-247).** Past the tension peak, `σyy` softens faster than light
  ties stiffen (`ρ fyt < f_cr`), so `r_y(εyy)` is not monotone. On the crack-onset step a full Newton
  step from the uncracked side can land on the falling branch and cycle there, although a root sits
  next to the committed strain. Without the scan the view refused that trial. A force-based column
  of the lab set (Sezen–Moehle 2CLD12) then stopped at 0.22 % drift, on the step where its first
  core fibre cracked in shear. When Newton fails, the driver now applies Model C's rule:
  - It samples the committed lateral normal plus geometric offsets `±[1e-8, 1e-1]`, along y and
    then z.
  - It takes the **increasing** sign change of that direction's residual nearest the committed
    value and bisects it.
  - At every sample, the other two lateral unknowns are balanced by a 2×2 Newton.

  The result is accepted on the same balance test as a stalled Newton, so a bracket around a jump
  still refuses. Every state that Newton reaches is kept. The scan runs only on the steps where
  Newton fails, and its cost is capped:
  - It walks outward from the committed value and stops at the first bracket.
  - The 2×2 inner solve takes at most 12 iterations and 4 halvings per sample. Each sample starts it
    from the previous sample's solution, and from the committed state only if that fails.
  - The whole scan has a budget of 3000 return maps. Past it, the trial refuses as before.
  - The 2×2 inner solve stops as soon as its line search finds no descent (a flat direction, such as
    `σzz` of a cover fibre cracked in z). Before, it ran to its cap at every such sample.
- **Lateral Newton cost (WP-247).** The material's default tangent is the damaged secant `W_B C0`,
  stiffer than the true slope on a softening branch, so plain Newton on the lateral balance contracted
  by a constant factor of about 0.6 and needed about 30 iterations. Two changes:
  - A **Broyden update** corrects the lateral Jacobian after each accepted step with the residual
    change it produced; a step that fails the line search resets it to the fresh tangent. A
    converging fibre now takes about 4 iterations.
  - A Newton whose best residual has not halved in 8 iterations is left for the root scan, instead
    of running all 50.

  The balance tests and the tangent returned to the section (condensed from the material's own
  `Dtan6` and `J`) are unchanged, so converged states agree with plain Newton to the balance
  tolerance, not bit for bit. On the gate paths, a fibre call costs about 5 return maps instead of 30,
  and a stalling cover fibre about 200 instead of about 1060.

  The g++ gate `rc_rootscan_gpp.cpp` covers it on that fibre:
  - R1: the scan runs on the crack-onset step only.
  - R2: every step matches nested bisection to 2e-16.
  - R3: γxz with ties in z gives the same fibre.
  - R4: a long cracking ramp converges throughout.
- **No lateral root, `-lateralNoRoot` (WP-247, opt-in).** After a shear failure, a cover fibre
  (no ties) can lose its lateral root altogether. On a shear reversal at small `εxx`, `σyy` stays
  negative up to the box's end, so no strain balances it. The default, `refuse`, refuses the trial,
  as before. `-lateralNoRoot modelC` applies Model C's rule, which never refuses a strip:
  - It bisects `r_y` over the nearest increasing y-bracket. With no bracket, it bisects over Model C's
    full range `[−0.004, 0.15]`.
  - It keeps the end point: the jump, or the end of the range when `σyy` has one sign throughout.
  - `εzz` and `γyz` are still balanced, to `1e-4` × the stress scale. Model C's strip is a membrane with
    no zz or yz equation, and a cracked fibre's `σyz` can be flat, so a residual of a few `1e-6` MPa that
    the inner solve cannot remove does not refuse the strip.
  - `r_y` is left unbalanced, a small stress on a nearly dead strip.

  This is a modelling choice: the fibre carries a lateral stress the ties do not balance. Use it to
  reproduce Model C. A force-based column of the lab set (Sezen–Moehle 3CLH18) stopped on its first
  unloading after the shear failure without it. The response `lateralRoot` reports how the last trial
  was found: 0 Newton, 1 root scan, 2 `modelC`. When the accepted state sits on a flat branch, the
  condensed tangent adds `1e-6 E` to the lateral block. Gate R6 replays a shear reversal on a cover
  fibre: `refuse` stops at step 129 of 180, and `modelC` converges on every step at Model C's rule
  written out, leaving `|σyy| < 0.03 MPa`. Gate R7 replays a cover fibre of the lab 2CLD12 column from
  its real committed history, dumped where the column stopped at step 1257: cracked, closed in
  compression, with a flat `σyz`. `refuse` refuses it; `modelC` accepts it with `3.5e-7` MPa left in
  `(σzz, σyz)`. Without the `1e-4` tolerance, `modelC` refused it too.
- **Lateral box (WP-247).** The lateral unknowns stay in Model C's bracket: `εyy, εzz ∈ [−0.01, 0.15]`,
  `γyz ∈ ±0.15`. Newton's iterates and the scan's samples are projected into it. A cover fibre that is
  fully cracked in y has a nearly flat `σyy`. Without the box, a near-singular Jacobian sent Newton to
  `εyy ≈ 3e4` with a small residual, and the fibre never left that state. This was a high-axial-load
  column (2CHD12), which then refused 250 steps later. Gate R5 replays a tension–crush–unload path:
  every lateral strain stays below 1e-5. With the box removed, the same gate fails with `εyy = 3.3e4`.
- **Add-ons.** The view sets `-addonPlane spatial` on its copy (the fibre's shear sits in γxy and
  γxz) and resolves an **unset** `-crackGate` to `damage`. An explicit `-crackGate strain` is kept:
  in a fibre it opens the latch from Poisson expansion at ~0.5 f′c, `σyy` is pinned above zero and
  no lateral balance exists, so the trial is refused (gate B6 and the Zone-A test show it). The x–y
  interlock family has no meaning here and is switched off with a warning. (The stock fibre section
  calls `exit()` on a null copy, so the view adapts and says so instead of refusing the copy.)
- **Non-convergence refuses.** An unmet lateral balance returns `LADRUNO_MATERIAL_REFUSED` and
  prints a rate-limited warning. Stock `BeamFiberMaterial` returns 0 there; never wrap this material
  in it.
- **Cyclic loading: no `-tensStiff`.** The TS floor is monotonic (§5, Quirk §22.13): it re-inflates
  on unloading, and under cyclic shear the lateral balance then loses its root on the first unload
  and the view refuses. With MCFT β and ties only, three ±4e-3 shear cycles under axial compression
  converge at every step (Zone-A). The `ε1max`-envelope TS is the cyclic upgrade.
- **Tangent.** The condensation is exact given the kernel's 3D tangent. In the softening regime that
  tangent is itself approximate (the `W_B` secant, §22), ~10 % off its FD on a cracked shear state;
  the condensed tangent inherits that and does not add to it (gate B4).
- **IMPL-EX** works unchanged: the lateral solve runs on the explicit response and its secant, and
  the commit re-integrates implicitly at the converged full strain (as the σ33 views do).
- **Recorders** (BeamFiber view; zeros elsewhere): `lateralStrain` `(εyy, εzz, γyz)`, `tieStress`
  `(f_s,y, f_s,z)`, `lateralIterations`, `crackCheck` (1 when the cap below binds).
- **Crack check** (`-crackCheck sum $smx $smt`, off by default). Model C's crack equilibrium (VC86,
  the `sum` form its calibration chose) caps the principal tension `q = n1·σ·n1` (after the TS
  floor):

  $$
  q \le v_{ci,\max}\tan\theta + \sum_{i=y,z} \rho_i \langle f_{yt} - f_{s,i}\rangle\, \frac{n_{1i}^2}{n_{1y}^2 + n_{1z}^2},
  \qquad v_{ci,\max} = \frac{0.18\sqrt{f'_c}}{0.31 + 24 w/(a_g + 16)}
  $$

  with `sinθ = |n1x|` (θ = strut angle from the fibre axis, clipped to [1e-3, π/2 − 1e-3]),
  `w = ε1 / (sinθ/smx + cosθ/smt)` and `a_g` from `-agg` (SI: MPa, mm). In the x–y plane this is
  the rcbf-0 oracle's formula term for term (gate B8, 1e-14); the tie weights make it invariant
  under γxy ↔ γxz (B10). It is applied, like the oracle, whenever `ε1 > 0`. When it binds the
  stress is pushed down along `n1` (the TS floor's rank-1 injection, reversed), and since it uses
  the trial tie stress it is part of the lateral root problem. Tangent: `∂cap/∂ε` by central
  differences (ties included), the `n1` rotation term omitted as in the TS floor. On a TS shear
  ramp under axial compression it binds on most of the ramp and lowers the end shear by ~20 %
  (B9, Zone-A). Inert in the other views; `LadrunoRCFiniteStrain` refuses it.

Not in this view yet: the section with a shear-strain profile and the steel adapter (later WPs of
program #1131).

## 13. The finite-strain companion (`LadrunoRCFiniteStrain`)

`LadrunoRCFiniteStrain` (classTag **33018**) is a **native `FiniteStrainNDMaterial` subclass**, not a
use of the generic `nDMaterial LogStrain` wrapper. It is driven by `setTrialF(F)` from an element
(`LadrunoBrick -geom finite`), and implements the Hencky seam of §8 by reusing the RC kernel's
`returnMap3D` verbatim + `LogStrainKernel.h` for the kinematics (`hencky_voigt`, `assemble_material`,
`spatial_tangent_full`).

> [!important] Why native, NOT the `LogStrain` wrapper (Quirk §22.12)
> `LogStrainNDMaterial` commits the elastic left Cauchy–Green by recovering `εᵉ = C₀⁻¹:τ` through the
> inner's **initial** tangent — exact **only for a non-degrading (plasticity) inner** (its own
> comment: *"v1 assumes a linear-elastic inner law"*). The RC spine is a **damage** law
> (`τ = (1−d)·Dᵉ:εᵉ`), so that recovery is shrunk by `(1−d)` and the committed `bᵉ` drifts as damage
> grows. The native view sidesteps it: the RC kernel carries **no tensorial plastic strain**, so the
> elastic left Cauchy–Green is the **total** `B = F Fᵀ` recomputed each step — no `bᵉ` to track, and
> **no committed finite state beyond the same `RCHist`** as the small-strain class. Simpler than
> `LadrunoJ2Finite` (no `bᵉ`, no co-rotation channel-B).

The command grammar is **identical** to `LadrunoRCConcrete` (Part III §17) minus any dimensional-view
choice. The objectivity split (§9) applies: isotropic spine objective, directional crack state xfail.

## 14. State, serialization and the IMPL-EX runtime

**Committed state.** The entire path-dependence is the `RCHist` struct (§11) plus the regularization
latch `{regularizationDone, regLch}` and the IMPL-EX runtime `{dtime_n, dtime_n_commit, dtime_0,
commitDone, implexError}`. The finite view adds **nothing** to this (its committed elastic reference
is `RCHist.strain` = the committed Hencky strain).

**The commit cycle.** `commitState` (for `-implex`) re-integrates *implicitly* at the converged
strain (the trial held the explicit/extrapolated response), measures `implexError = max|dt_ex −
dt_im|`, rolls `n → n−1` (`xt_old ← xt`, etc.), then `histN = histTr`. `revertToLastCommit` restores
`histTr = histN`; `revertToStart` zeros the history and resets the elastic tangent.

**Serialization** (`sendSelf`/`recvSelf`) carries a **hard-checked schema version** that rejects
mismatched wire vectors. The two classes have independent schemas:

| material | schema | wire size | versions |
|---|---|---|---|
| `LadrunoRCConcrete` (33015) | `RC_SCHEMA_VERSION = 5` | `RC_DATA` (params + 2 backbones + RCHist + cEps33) | v1 base · v2 IMPL-EX (242→262) · v3 shearRetFactor · v4 tension stiffening · v5 regularization |
| `LadrunoRCFiniteStrain` (33018) | `RCF_SCHEMA_VERSION = 1` | `RCF_DATA = 269` (params + 2 backbones + RCHist; no `dim`/`cEps33`) | v1 |

> [!important] Serialization discipline (Quirks §22.5, §22.16)
> (1) `crackShear`/`tauCr` **read trial state** (a ~1e-8 Penalty residual × stiff `G` ⇒ ~5e-4 drift
> from the committed value), so a bit-exact `save`/`restore` test must compare the **committed**
> fields and drop `crackShear`. (2) Any new committed field bumps the schema version and must be
> written **and** read (the `RC_DATA` arithmetic must balance) — add a **non-default-value**
> round-trip test, since a dropped wire slot reverts to the ctor default and a default-valued
> round-trip can't catch it. (3) `recvSelf` must **not** call `setupParams` — the cached `ftPeak`
> (tension stiffening) is serialized, not recomputed.

## 15. Registration and dispatch

An `nDMaterial` is wired into **four** sites (fewer than an element — the modern
`OpenSeesNDMaterialCommands` registry serves **both** Tcl and Python). To add or move a material,
mirror an existing sibling across all four:

1. `SRC/classTags.h` — the `#define ND_TAG_… <tag>` (the **single source** for tag-collision
   avoidance; the same number is recorded in `LEDGER_implementations.md` and `testbed/manifest.yaml`).
2. `SRC/actor/objectBroker/FEM_ObjectBrokerAllClasses.cpp` — the `#include` + the `case ND_TAG_…:`
   returning `new …()` (for `recvSelf` reconstruction).
3. `SRC/interpreter/OpenSeesNDMaterialCommands.cpp` — the `extern void* OPS_…();` + the
   `nDMaterialsMap.insert({"Name", &OPS_…})` (the parser dispatch).
4. `SRC/material/nD/CMakeLists.txt` — the `.cpp` and `.h` in the source list (a new `.cpp` requires a
   CMake **re-configure**, not just ninja).

Every fork-authored file also carries the **LADRUNO header stamp** (`Ladruno_scripts/stamp_headers.py`
— add the new file to its `GLOBS`) and every shipped feature gets a **splash-banner** line
(`Ladruno_scripts/banner_features.txt` → `patch_banner.py`). The build-control ledgers
(`LEDGER_implementations`, `LEDGER_quirks`, `LEDGER_vanilla_files`) and the `testbed/manifest.yaml`
row (the CI G9 gate keys off it) are updated **in the same PR**.

## 16. The verification harness

Each phase ships a layered gate set, designed so that a wrong number cannot pass silently:

- **numpy oracle** — `tests/_testbed/rc_shell_ref.py` reimplements the kernel in numpy; the C++ is
  matched step-by-step. Tension-stiffening/regularization add `run_T1`/`run_R1` oracles.
- **standalone g++** — `tests/_testbed/rc_{tensstiff,reg}_gpp.cpp` build *the kernel header alone*
  (no OpenSees) and FD-check the tangent. **Key insight:** a converged static stress is the residual
  *root* ⇒ tangent-independent, so **no OpenSees Zone-A test can catch a wrong tangent** — the only
  tangent gate is the standalone g++ (wired into CI by `tests/test_ladrunoRCConcrete_{tensstiff,reg}_cpp.py`,
  compile+run, skip if no g++).
- **Zone-A pytest** (`tests/test_ladrunoRCConcrete_{material,shell,implex,objectivity,reg,meshobj}.py`,
  `tests/test_ladrunoRCFiniteStrain.py`) — material-point + shell-element, runs in CI on Ubuntu.
- **Zone-B pytest** (`tests/test_ladrunoRCConcrete_wall.py`) — gmsh-meshed wall, quasi-static
  explicit, runs nightly.

The two-zone contract (`tests/conftest.py`): a test is `@zone_a` (upstreamable, no gmsh) or `@zone_b`
(needs gmsh, auto-skipped where absent). The full V&V matrix is Appendix A.

---
---

# Part III — Usage

## 17. Command grammar

```tcl
nDMaterial LadrunoRCConcrete $tag $E $nu \
    -Ce <e…> -Cs <s…> [-Cd <d…>] \
    -Te <e…> -Ts <s…> [-Td <d…>] \
    [-Kc $Kc] [-betaFloor $f] [-rho $rho] \
    [-beta] [-lublinerReduced] \
    [-secant | -numericalTangent | -dualTangent] \
    [-interlock [-agg $ag] [-crackStrain $ec] [-crackSpacing $sθ] [-lch $l] [-betaSrMin $m]] \
    [-cyclic] \
    [-xcrack [-degKappa $k] [-degSlipRef $sr] [-degMin $dm]] \
    [-shearRetention {mcft|const|dsfm|rots}] [-shearRetFactor $μ] \
    [-implex [-implexAlpha $a] [-implexControl $errTol $timeRedLim]] \
    [-tensStiff {vc|cm} [-tensStiffC $c] [-tensStiffAlpha $a]] \
    [-betaC $C] [-crackedNu $nu_c] \
    [-addonPlane {membrane|spatial}] [-crackGate {strain|damage}] \
    [-ties $rhoY $rhoZ $fyt $Es] [-tieHardening $b] [-crackCheck sum $smx $smt] [-lateralNoRoot {refuse|modelC}] \
    [-autoRegularization $lch_ref]

# identical grammar (minus the view choice); ThreeDimensional-only, for -geom finite:
nDMaterial LadrunoRCFiniteStrain $tag $E $nu  <same backbones + flags as above>
```

| Token | Meaning | Default |
|---|---|---|
| `$E $nu` | Young's modulus, Poisson's ratio | — (required) |
| `-Ce/-Cs/-Cd` | compression backbone strain / stress / damage (≥2; `Ce`,`Cs` equal length) | — (`Ce`,`Cs` required) |
| `-Te/-Ts/-Td` | tension backbone strain / stress / damage (≥2) | — (`Te`,`Ts` required) |
| `-Kc` | Lee–Fenves biaxial shape (`fb/fc` driver) | 2/3 |
| `-betaFloor` | floor on the MCFT `β` factor | 0.1 |
| `-rho` | mass density (also the element mass for explicit, §19) | 0.0 |
| `-beta` / `-lublinerReduced` | enable MCFT compression softening (§3) / reduce the Lubliner t–c interaction | OFF / OFF |
| `-secant` / `-numericalTangent` | secant / forward-difference tangent | algorithmic |
| `-dualTangent` | exact algorithmic tangent: d(sigma)/d(eps) of the executed return map by one `Dual<6>` pass (WP-263). **Recommended (decision D2, 2026-11-29), not the default, in implicit and IMPL-EX analyses.** Like-for-like (2x2 RC panel, 60 steps, `-noeas`, same curves), total Newton iterations dual vs default: implicit 144 vs 1166; `-implex -implexAlpha 0` 166 vs 586; `-implex` with sp + LoadControl 174 vs 655 (3.5-8x fewer). For IMPL-EX runs prefer LoadControl (sp) or `-implexAlpha 0`: under DisplacementControl the pseudo-time clock (`ops_Dt` = the iterate's dlambda) moves the extrapolation with every Newton iterate, which confounds any tangent. Valid under `-implex`: it differentiates the extrapolated map, and after the commit the material keeps that explicit-pass tangent. With the default tangent the commit leaves the IMPLICIT tangent (indefinite on softening, and not condensed in PlaneStress/PlateFiber), which DisplacementControl's predictor then reads; that is pre-WP behaviour, kept for bit-identity. The sigma_33 condensation iterates on the secant slope and takes the dual at the root, so the stress path is the default's. On a capped interlock crack it keeps the default's `-betaSrMin` shear floor (the exact capped tangent is singular and breaks ASDShellQ4's EAS update); `-betaSrMin 0` gives the exact map. Not exact at an equal tensile principal pair (a kink) or in the BeamFiber `-crackCheck sum` cap (its own FD term, n1 rotation omitted). Cost about 3.7x per call, about 5.8x per trial in the condensed views | algorithmic (secant W_B C0 + cross-terms) |
| `-interlock` | enable aggregate-interlock shear bound (§4.1) | OFF |
| `-agg` / `-crackStrain` / `-crackSpacing` / `-lch` / `-betaSrMin` | `a_g` / crack-freeze strain / spacing `s_θ` / explicit `lch` / residual shear floor | 16 / 0 / 0 / auto / 0.01 |
| `-cyclic` | enable cyclic friction-slip (⇒ `-interlock`, §4.2) | OFF |
| `-xcrack` | enable 2nd crack + cumulative-slip wear (⇒ `-cyclic`, §4.3) | OFF |
| `-degKappa` / `-degSlipRef` / `-degMin` | Archard wear: max knockdown / slip reference / floor | 0.5 / 0.01 / 0.1 |
| `-shearRetention` / `-shearRetFactor` | crack-shear slip-stiffness mode (§4.4) / `const`-mode `μ` | mcft / 0.4 |
| `-implex` / `-implexAlpha` / `-implexControl` | enable IMPL-EX (§7) / extrapolation multiplier / advisory `$errTol $timeRedLim` | OFF / 1.0 / off |
| `-tensStiff` / `-tensStiffC` / `-tensStiffAlpha` | tension stiffening `vc`|`cm` (§5) / `vc` coeff `c>0` (ignored in `cm`) / `cm` scale | OFF / **200** (500 before C2) / 1.0 |
| `-betaC` | MCFT softening coefficient `C` in `β = 1/(0.8 + C ε1)` (§3); V&C 1986: `0.34/|ε'c|` | 170 |
| `-crackedNu` | Poisson ratio of the elastic operator once `ε1 ≥ ε_cr` (irreversible latch, §5.1); must be in [0, 0.5) | off (elastic `ν` kept) |
| `-addonPlane` | where β / TS / cracked-ν read `ε1`: x–y block or full 3×3 strain (§5.2); `spatial` refuses the interlock family | membrane |
| `-crackGate` | what opens the cracked-ν latch and the TS floor: `ε1 ≥ ε_cr`, or tensile damage started (§5.2) | strain (membrane), damage (spatial and the BeamFiber view) |
| `-ties` | smeared ties of the **BeamFiber view** (§12.1): ratio per lateral direction (fibre y, z), yield stress, modulus. Inert in the other views; `LadrunoRCFiniteStrain` refuses it | none (free lateral) |
| `-tieHardening` | bilinear kinematic hardening ratio of the ties, `Et = b Es` past yield, `0 ≤ b < 1` (§12.1) | 0 |
| `-crackCheck` | Model C crack check of the **BeamFiber view** (§12.1): `sum $smx $smt` caps the principal tension at `v_ci,max tanθ + ρ(fyt − f_s)`; `smx`, `smt` crack-spacing parameters (mm, > 0). Inert in the other views; `LadrunoRCFiniteStrain` refuses it | none |
| `-lateralNoRoot` | What the **BeamFiber view** does when the lateral balance has no root (§12.1, WP-247): `refuse` the trial, or `modelC`, keeping Model C's bisection end point with `r_y` unbalanced. Inert in the other views; `LadrunoRCFiniteStrain` refuses it | `refuse` |
| `-autoRegularization` | enable Bažant–Oh crack-band at reference length `$lch_ref` (§6) | OFF |

> [!important] Flag implication chain + defaults-off
> `-xcrack` ⇒ `-cyclic` ⇒ `-interlock` (each law lives inside the previous block); `const`/`dsfm`
> retention ⇒ `-interlock -cyclic`; `rots` ⇒ `-interlock`. **All flags OFF ⇒ trajectory-faithful to
> `ASDConcrete3D`** (the reduce-to-baseline gate). Units must be consistent — the `v_ci,max =
> 0.18√fc'/…` MCFT form is calibrated in **SI (MPa, mm)** (Quirk §22.2).

## 18. Worked examples

### 18.1 Cyclic RC shell wall — OpenSeesPy

```python
import openseespy.opensees as ops

E, nu, Kc = 30000.0, 0.2, 2.0/3.0          # MPa
CE = [0.0, 0.0007, 0.0020, 0.0100];  CS = [0.0, 24.0, 30.0, 5.0]
CD = [0.0, 0.0,    0.25,   1.0-5.0/45.0]
TE = [0.0, 0.0001, 0.0010];          TS = [0.0, 3.0, 0.5]
TD = [0.0, 0.0,    1.0-0.5/5.0]

ops.model("basic", "-ndm", 3, "-ndf", 6)
# … nodes …
ops.nDMaterial("LadrunoRCConcrete", 1, E, nu,
               "-Ce", *CE, "-Cs", *CS, "-Cd", *CD,
               "-Te", *TE, "-Ts", *TS, "-Td", *TD, "-Kc", Kc,
               "-beta", "-lublinerReduced",          # MCFT compression softening
               "-interlock", "-agg", 16.0,           # aggregate-interlock bound
               "-cyclic", "-xcrack",                 # cyclic friction-slip + X-crack wear
               "-autoRegularization", 50.0)          # mesh-objective softening (lch_ref = 50 mm)

H, nlay = 0.1, 4                                       # layered shell: 4 layers
layers = []
for _ in range(nlay):
    layers += [1, H/nlay]
ops.section("LayeredShell", 1, nlay, *layers)
ops.element("ASDShellQ4", 1, 1, 2, 3, 4, 1)           # add -corotational for large rotation
```

### 18.2 Membrane panel (PlaneStress view) — Tcl

```tcl
nDMaterial LadrunoRCConcrete 1 30000.0 0.2 \
    -Ce 0.0 0.0007 0.0020 0.0100  -Cs 0.0 24.0 30.0 5.0 \
    -Te 0.0 0.0001 0.0010         -Ts 0.0 3.0 0.5 \
    -beta -interlock -agg 16.0
# consumed by a 2D continuum element via its PlaneStress view
```

### 18.3 Finite-strain RC solid (`-geom finite`)

```tcl
nDMaterial LadrunoRCFiniteStrain 1 30000.0 0.2 \
    -Ce 0.0 0.0007 0.0020 0.0100 -Cs 0.0 24.0 30.0 5.0 \
    -Te 0.0 0.0001 0.0010 -Ts 0.0 3.0 0.5 -beta
element LadrunoBrick 1 1 2 3 4 5 6 7 8 1 -formulation std -geom finite
```

### 18.4 Plain baseline (all flags off ⇒ ≈ `ASDConcrete3D`)

```tcl
nDMaterial LadrunoRCConcrete 1 30000.0 0.2 \
    -Ce 0.0 0.0007 0.0020 0.0100 -Cs 0.0 24.0 30.0 5.0 -Cd 0.0 0.0 0.25 0.889 \
    -Te 0.0 0.0001 0.0010 -Ts 0.0 3.0 0.5 -Td 0.0 0.0 0.9
# trajectory-faithful to ASDConcrete3D (the reduce-to-baseline gate)
```

## 19. The cyclic quasi-static explicit recipe

A **cyclic** softening RC wall will **not** converge under implicit Newton (the plastic-damage
consistent tangent goes indefinite on the softening branch; `-implex` helps but does not fully cure a
meshed cyclic wall). The monotonic solvers (`LadrunoArcLength`, `LadrunoIndirectControl`,
`LadrunoDynamicRelaxation`, `robust_drive`) trace **one** equilibrium path through a limit point — a
load reversal is not one monotonic path, so they don't do cyclic. The right tool is **quasi-static
explicit** (`CentralDifferenceLadruno`): it forms no stiffness tangent, so the indefinite-tangent
stall simply doesn't exist and the reversals integrate through.

```python
import math, openseespy.opensees as ops
# build the meshed wall: ASDShellQ4 + LayeredShell(LadrunoRCConcrete … -beta -interlock -cyclic
#   -xcrack -rho 2.4e-9); fix the base; lock z + all rotations (planar membrane).
E, rho, h = 30000.0, 2.4e-9, 500.0                     # MPa, tonne/mm^3, element size mm
dt = 0.2 * h / math.sqrt(E / rho)                      # manual wave-speed bound (frac 0.1-0.2)
ops.constraints("Transformation"); ops.numberer("RCM")
ops.system("Diagonal"); ops.algorithm("Linear")       # trivial M^-1, exactly ONE solve/step
ops.integrator("CentralDifferenceLadruno", "-cflAbort", "-lump", "diagonal")
ops.analysis("Transient")
for _ in range(total_steps):                           # seg_time = steps_per_seg*dt MUST be >> T_struct
    ops.analyze(1, dt)                                 # (quasi-static: keep KE << strain energy)
```

> [!warning] Explicit gotchas (Quirks §22.6) — each is a real trap
> - **Element mass, not nodal:** give the material `-rho`; `ops.mass(...)` alone leaves the `dt_cr`
>   eigensolve with no element mass.
> - **`ASDShellQ4` reports no `dt_cr`** (`criticalTimeStep()` → −1); blind use gives `dt = 0.2·(−1) <
>   0` → instant blow-up. Use the manual `dt ≈ frac·h/√(E/ρ)`.
> - **No `equalDOF`/rigid ties** — the CD stability bound ignores constraints, so a rigid top via
>   `equalDOF` makes the bound a lie. Prescribe the rigid-top drift by the **same `sp` on every top
>   node**.
> - **Mass-proportional damping only** — stiffness-proportional (`betaK`) Rayleigh collapses `dt_cr`.

Validated in `tests/test_ladrunoRCConcrete_wall.py` (a 4×3 squat wall completes the full ±drift
schedule; the cyclic interlock degradation is load-bearing at panel scale — −28% energy, −11% peak vs
the monotone bound).

## 20. State recording

Through the element's `material` response (`eleResponse(ele, "material", gp, "<name>")` or
`recorder … material <gp> <name>`), or the section/shell `stresses` resultants:

| Response name(s) | Returns |
|---|---|
| `stress` / `strain` / `tangent` | current stress, strain, tangent of the active view (finite view: Cauchy σ, Hencky εᵉ) |
| `damage` | `(dt, dc)` tension/compression damage scalars |
| `beta` / `compressionSoftening` | the MCFT softening factor `β` |
| `eps1` / `transverseTensileStrain` | the principal transverse tensile strain `ε1` |
| `betaShear` / `shearRetention` | shear-retention / cap-utilization factor |
| `crackState` / `crackNormal` | crack-1 frozen normal + state |
| `crackShear` | crack-plane shear `τcr` + cap (reads the **trial** history — exclude from bit-exact round-trips) |
| `xcrackState` | crack-2 state + cumulative slip `slipCum` |
| `implexError` | the last IMPL-EX extrapolation error |
| `nuCracked` / `crackedNu` | the `-crackedNu` latch (0/1) |

## 21. Units

There is no built-in unit system; **be consistent**. The one hard constraint: the MCFT crack-shear
limit `v_ci,max = 0.18√fc'/(0.31 + 24w/(a_g+16))` is **calibrated in SI (MPa, mm)** — the `√fc'` and
the `24w/(a_g+16)` term are not dimensionless, so `fc'`, `a_g`, `crackSpacing`, and the implied crack
width must be supplied in a matching MPa/mm system (Quirk §22.2). The examples use MPa, mm,
tonne/mm³, N (the apeGmsh/STKO convention).

---
---

# Part IV — Quirks

> The canonical, dated copies live in [[LEDGER_quirks]]; this is the RC-stack-relevant subset,
> grouped. Each maps to a `### ` heading there.

## 22. Consolidated quirks

**Spine / constitutive**
1. **`/E` measure + E-consistent backbone `q`.** Cloning the `ASDConcrete3D` spine has two
   silent-but-fatal requirements: the equivalent-strain measure needs the `/E` division (a β-ratio
   test can't catch its omission — only an absolute-stress test), and `q` is E-consistent via
   `buildBackbone`/`adjust()`, not `q = y/(1−d)` on raw points.
2. **`v_ci,max` is SI-unit-bound** (MPa, mm) — supply `fc'`/`a_g`/spacing in a matching system.
3. **Interlock engages only NON-proportionally** — under proportional shear the crack sits on the
   principal plane (`g_nt = 0`) and the bound/friction is inert.
4. **Pinching is a PANEL phenomenon** — a fixed-crack material point at constant normal strain gives a
   *fat* loop; the pinched waist needs principal rotation in a meshed wall.
4a. **The cloned return was not idempotent (WP-246).** The return scales the tensile and compressive
   cones by different factors, so a mixed-sign committed effective stress sat outside its own tensile
   surface: re-entry at the committed strain re-advanced `xt` (holds relaxed the stress, a ramp
   depended on its step count). The kernel now takes the committed overshoot off the trial measure
   (upstream `ASDConcrete3D` still drifts). Gate: re-solve a committed strain from its committed
   state (`rc_beamfiber_gpp.cpp` B11/B12); a one-pass oracle that mirrors the algorithm cannot catch it.

**Tension stiffening / regularization (Phase 3)**
5. **TS equibiaxial self-consistency coefficient is 0.5, not 1** — the naive rank-1 `(0.5,0.5)` floor
   reaches only halfway; use distinct inject/measure normals (`ts_inj=(1,1,0)`, `ts_meas=(0.5,0.5,0)`).
   A pure-uniaxial gate can't catch it — an **equibiaxial** test is required.
6. **TS pinning tangent must span all 6 columns** of the floored rows (the floor pins `nᵀσn`
   independent of bare stress ⇒ removes its `eps_zz` column too — FD-caught).
7. **TS is monotonic-scope** — the live-`ε1` floor re-inflates on unload; use for pushover. TS+interlock
   (live-`p1` vs frozen-crack) is validated proportional-only.
8. **`regularize()` must re-apply `adjust()` after scaling** — omitting it lets post-peak plastic strain
   go non-monotone (q/damage off ~6% on steep backbones), **invisible to every energy gate**.
9. **`getCopy` must PROPAGATE the regularization latch** (else a copy of a used instance double-scales);
   a **loud-fail must NOT latch** (else a step-retry silently proceeds un-regularized).
10. **Structural Bažant-bar recipe** — localize via a thinner **section** (not a weaker material, so the
    band factor cancels); the un-regularized **fine** mesh snap-back-diverges, so the mesh-dependence
    negative control uses the **coarser** meshes.

**Finite strain (Phase 4b)**
11. **A KINEMATIC-hardening material wrapped in `LogStrain` is NOT objective under large rotation** —
    the backstress doesn't co-rotate (the §14.11 boundary; the RC crack frame is the analog).
12. **The generic `LogStrain` wrapper is UNSOUND for a damage inner** — it recovers `bᵉ` via the
    inner's *initial* tangent, which a stiffness-degrading inner shrinks by `(1−d)`. Lift damage
    materials with a **native `FiniteStrainNDMaterial` subclass** (the RC kernel has no tensorial
    plastic strain ⇒ `B = F Fᵀ` total, no `bᵉ` to track).

**Shell / condensation**
13. *(see §5 / Quirk 7 above for the TS-unload note.)*
14. **Don't clone the stock `PlateFiberMaterial`** for the `σ33=0` Newton — on softening `dd22→0` the
    bare `1/dd22` explodes and the stock loop **silently returns 0** when unconverged; guard the step
    and propagate a non-convergence code.
15. **σ33-condensation state purity** — the inner update is re-called ~25×/point, so all crack/slip
    state must depend only on the membrane strains and write only to the output history (idempotent).
16. **`crackShear` reads trial state** — it drifts ~5e-4 from the committed value; drop it from
    bit-exact serialization round-trips and compare the committed crack fields.

**Solver / explicit (cyclic walls)**
17. **`timeSeries Path` returns 0 beyond its last node** — float-accumulated pseudo-time overshoots and
    collapses the prescribed strain; pad a hold node (or use `-useLast`).
18. **Cyclic softening shell walls wall on implicit Newton past first crack** — the consistent tangent
    goes indefinite; the cyclic tool is quasi-static **explicit** (`CentralDifferenceLadruno`).
19. **`ASDShellQ4` has no per-element `dt_cr`** (`criticalTimeStep()` = −1) → manual `dt ≈ 0.2·h/√(E/ρ)`;
    element mass via material `-rho`; no `equalDOF`; mass-proportional damping only.
20. **Prescribing ALL of a node's DOFs via `sp` under the `Transformation` handler ⇒ 0 free equations ⇒
    the process terminates** (segfault). Use `Penalty` (or `Lagrange`) for fully-prescribed
    homogeneous-strain / finite probes.

**Build / CI**
21. **Build against the main checkout** (the build tree lives there, not in the worktree): copy changed
    files in, **bump their mtime** (Copy-Item preserves the old mtime ⇒ ninja skips the recompile),
    `build.bat OpenSeesPy` via the PowerShell tool. If the main checkout is staler than `ladruno`,
    surgically edit *its* registration files rather than overwriting with worktree versions (which
    reference sibling classes the staler checkout lacks).
22. **A fork PR that sits goes DIRTY** (ladruno auto-merges hourly): merge `ladruno` in and **backfill
    any manifest row a sibling PR left behind** (the G9 gate fails on the inherited gap). Base fork PRs
    on `ladruno`, and after a squash-merge **re-branch** for the next phase (don't stack).

---
---

# Appendices

## A. Phase and PR history + V&V matrix

| Phase | Ships | Pins | Tests | PRs |
|---|---|---|---|---|
| **1** | the spine + MCFT `β` | `β` on the strength axis (`|σc|=β·fc'` exact); reduce-to-`ASDConcrete3D` byte-match; biaxial β ratio | numpy + g++ + `…_material.py` | #155 #192 |
| **2a** | `-interlock` bound | `v_ci,max` cap vs closed-form; off-axis crack; ON/OFF ablation; g++ FD on cap + tangent | material battery | #239 |
| **2b.1** | `-cyclic` friction-slip | reversal re-caps; unload stiffness `G`; closure cap recovery; C++≡oracle | material battery | #245 |
| **2b.2a** | shell integration | end-to-end `ASDShellQ4`+`LayeredShell`: tension cracks; cyclic `Nxy` caps both signs; round-trip | `…_shell.py` | #246 |
| **2b.2b** | `-xcrack` + wear | governing cap; cumulative-slip decay; C++≡oracle with wear | material + shell | #253 |
| **2b.2c.1** | `-shearRetention` | `const`/`dsfm`/`rots` modes vs closed-form; all reduce to `mcft` | material + oracle | (2c.1) |
| **2b.2c.2** | objectivity gate | `σ(QEQᵀ)=Qσ(E)Qᵀ` over cracked/cyclic/X-cracked, 30°/90°/127° | `…_objectivity.py` | (2c.2) |
| **2b.2c.3** | crack-closure verify | per-step recompose = unilateral closure; compress-past-peak recovers | material | (2c.3) |
| **2b.2c.4a** | meshed-wall explicit | quasi-static explicit completes ±drift; degradation load-bearing (−28% E, −11% peak) | `…_wall.py` (Zone-B) | #266 |
| **4a** | `-implex` | off-identical; tracks implicit; error on rate change; SPD secant; save/restore | `…_implex.py` | #263 |
| **3a** | `-tensStiff` | post-crack `σ_xx==σ_ts(ε1)`; equibiaxial both normals; PlateFiber `Nxx==σ_ts·h`; FD (g++) | numpy T1 + g++ + `…_tensstiff.py` | #273 |
| **3b** | `-autoRegularization` | `g_reg·lch` mesh-objective; no-op at `lch=lch_ref`; steep-damage monotone (g++) | numpy R1 + g++ + `…_reg.py` | #277 |
| **3b-struct** | structural objectivity | Bažant `ASDShellQ4` bar: energy mesh-objective with reg, halves without (negative control) | `…_meshobj.py` | #281 |
| **WP-263** | `-dualTangent` (recommended by D2, not the default) | dual = FD of the exact map at <= 2.8e-10 over 11 state classes; on an equal tensile principal pair (a kink) the FD converges to it at first order (3.35e-7 at h = 1e-10); stress and history bit-identical to the default, the sigma_33 condensation included (64000 random plane-stress trials); element `K` = FD with it, not without; IMPL-EX explicit-pass tangent = FD (ndTest); like-for-like Newton totals 144/1166, 166/586, 174/655 | `…_dual_cpp.py` (g++) + `…_dual.py` + `tests/_testbed/rc_newton_count.py` | #1181 |
| **4b** | finite-strain view | `σ==(small-strain RC at ½lnB)/J`; elastic `K==FD`; isotropic objectivity ×2; det F guard | `test_ladrunoRCFiniteStrain.py` | #282 |

> [!note] The load-bearing gate is β-on-the-strength-axis
> Proven three independent ways (numpy oracle, standalone g++ build of `LadrunoRCKernel.h`, end-to-end
> OpenSees). The forbidden abscissa-insertion **misses** the closed-form peak — the tripwire
> separating a correct MCFT from a knob that merely slides the lookup.

**Remaining (forward plan, [[rc_shell_phase3plus_handout]]):** the inclined/notched-panel structural
objectivity gate (staged Zone-B); the quantitative **Tran–Wallace RW-A20-P10** experiment calibration
(specimen geometry + reinforcement layout + digitized loops); **Phase 5 `LadrunoSolidShell`** (classTag
33020) — the through-thickness `σ33` host for punching/bearing (genuine state-dependent EAS-on-`E33`,
ANS/MITC, multi-layer Lobatto; it wanted the Phase-4b 3D material view first, now in place).

## B. References

**Theory**
- Vecchio & Collins (1986), *The Modified Compression-Field Theory…* — the `β` compression-softening
  law and `v_ci,max` crack-shear limit.
- Vecchio (2000), *Disturbed Stress Field Model* (DSFM) — the rotating + slip variant.
- Lubliner, Oliver, Oller & Oñate (1989); Lee & Fenves (1998) — the biaxial plastic-damage envelope.
- Bažant & Oh (1983) — crack-band regularization.
- Bentz (2000); Collins & Mitchell (1991) — tension-stiffening averaged-tension curves.
- Oliver, Huespe & Cante (2008) — IMPL-EX.
- de Souza Neto, Perić & Owen (2008), *Computational Methods for Plasticity* — §9.4 (plane-stress
  condensation hazard), Box 14.3 (Hencky MATISU), §14.11 (large-rotation objectivity boundary).

**Within this repo**
- [[19_ladruno_rc_shell_adr]] — the source ADR: decisions D1–D6, the seam analysis, the full risk
  register, the phased plan.
- [[rc_shell_phase3plus_handout]] — the forward plan (Phase 5 + remaining gates): goal/build/reuse/
  acceptance/gotchas/effort per item.
- [[LadrunoConcrete3D_user_guide]] — the `ASDConcrete3D` spine this material clones.
- [[Ladruno_materials_guide]] — the materials catalog.
- [[LadrunoRebarBuckling_guide]] — the discrete boundary-rebar layer partner.
- [[LogStrain_guide]] — the generic Hencky wrapper (which RC does **not** use — §13).
- [[LEDGER_quirks]] — the canonical, dated quirk register.
- Source: `SRC/material/nD/LadrunoRCKernel.h` (header-only kernel), `LadrunoRCConcrete.{h,cpp}`
  (small-strain views, classTag **33015**), `LadrunoRCFiniteStrain.{h,cpp}` (finite view, classTag
  **33018**, reuses the kernel + `LogStrainKernel.h`). Oracle: `tests/_testbed/rc_shell_ref.py`.
