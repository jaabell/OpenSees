---
title: LadrunoSANISAND — implementation guide for apeGmsh
project: Ladruno
status: ready to implement — the fork dependency is MERGED (PR #767, #768)
priority: medium
adr: ADR 86
tags:
  - apegmsh
  - emitter
  - material
  - sanisand
  - manzari-dafalias
  - soil
---

# LadrunoSANISAND — implementation guide for apeGmsh

**What we are asking for:** `nDMaterial LadrunoSANISAND` as a first-class material in the
`apeSees(fem)` bridge, emitted to both the Tcl and openseespy backends.

Most of this note is not about the emitter, though. It is about **three deck-construction rules
that any Manzari-family emitter must follow** — one of which silently changes the material's
bounding surface, and one of which can make the sand behave elastically for an entire analysis
while reporting success. Those apply to `ManzariDafalias` too, and apeGmsh has almost certainly
been emitting decks that hit at least the first.

Background: [[86_ladruno_sanisand_adr]] (spec), [[86_ladruno_sanisand_tims_report]] (findings, in
consumer language).

---

## 1. The material

A thin subclass of `ManzariDafalias` whose only difference is that the two low-stress constants
`m_Presidual` and `m_Pmin` — hardcoded upstream, not settable, not on the wire — become optional
deck arguments, carried across the wire, and echoed at construction. Defaults `0.0` and
`1.0e-3 * P_atm`.

```tcl
nDMaterial LadrunoSANISAND $tag $G0 $nu $e_init $Mc $c $lambda_c $e0 $ksi $P_atm $m \
    $h0 $ch $nb $A0 $nd $z_max $cz $Rho \
    <$IntScheme $TanType $JacoType $TolF $TolR> \
    <-Presidual $pr> <-Pmin $pmin> <-honorTolR 0|1> <-maxSubsteps $n>
```

The **first 18 positional arguments and the 5 positional optionals occupy the same slots as
`ManzariDafalias`**, so if apeGmsh already emits Manzari, this is the same parameter object with a
different command name plus the flags. Class tags 33019 / 33020 / 33021 (base / 3D / PlaneStrain).

> [!warning] One positional DEFAULT differs, as of ADR-86b: **`TanType`**
> `OPS_ManzariDafaliasMaterial` defaults `TanType = 0`, which is the **ELASTIC** tangent
> (`ManzariDafalias3D::getTangent()` returns `mCe`), so a deck that emits only the 18 positional
> parameters runs `algorithm Newton` as de-facto **modified Newton**. `LadrunoSANISAND` now defaults
> it to **2** (the consistent elastoplastic tangent). Vanilla is deliberately unchanged — its golden
> files depend on 0, so the two parsers now disagree on this one slot on purpose.
>
> **Emit `TanType` explicitly anyway.** An emitter that names all five positionals is immune to this
> and to any future default move, and the material echoes the tangent it will run at construction.
> **`TanType 2` REQUIRES an unsymmetric system.** `mCep_Consistent` is unsymmetric under a
> non-associated flow rule, so emit `system FullGeneral`, `UmfPack`, or
> `Pardiso -matrixType 0` — a symmetric solver would be factorising a different matrix than the
> tangent describes. There is **no runtime guard** for this and there will not be: the material
> cannot see the SOE. It is an emitter rule.
>
> It changes the **iteration path only** — the substepped stress update is untouched — so it is free
> accuracy-wise. Two measurements, and they are different claims: the answer moved 0.52 % at a
> matched-settlement checkpoint on the WP-A2 footing deck against a ~7x wall-time saving (a
> *comparison across a whole configuration change*), and on a single-element free-DOF drained
> triaxial pushed through 40 accumulated `LoadControl` steps the two tangents converge to the
> **same** answer to within 4.5e-3 relative in displacement (7.0e-4 in stress) — MEASURED, not the
> two-orders-tighter-than-tolerance figure an earlier draft of this gate assumed. Over 40 steps of
> SANISAND's path-dependent fabric/backstress evolution the answer discrepancy tracks the deck's own
> `1e-3`-relative `NormUnbalance` tolerance (roughly 4-5x it, not a small fraction of it), so the
> gate's floor is set at `10x` that tolerance rather than as an independent constant
> (`tests/test_ladruno_sanisand_integrator.py::test_tantype_does_not_change_the_converged_answer`).
> The second measurement is the one that warrants moving a default.

> [!warning] The tangent default moved again, as of WP-278 (owner, 2026-12-01 and 2026-12-03): **the dual tangent, with a safe first step**
> A deck that does not name `-dualTangent` now runs mode 2, "default", wherever the dual can act --
> `IntScheme` 1 or 2, `TanType 2`, no `-implex`, and not `IntScheme 2` under `-cppmTangent vanilla`.
> Mode 2 is the dual tangent (the exact derivative of the executed ModifiedEuler substep chain on
> IntScheme 1, the implicit-function tangent at the CPPM root on IntScheme 2, capped at 3 ||Ce||,
> above which it is the continuum `mCep`), except in the safe step, where it hands out what
> `-dualTangent off` hands out: the safe step covers each point's first real plastic step after the
> flip, and the retry after any failed analysis step (Static, DirectIntegration, VariableTimeStep,
> `mpm analyze`). A point with no stage-0 commit never takes it -- that includes elements added
> after the flip (staged construction), whose first plastic step runs on the dual. Elsewhere the default is
> quietly off (no refusal). The construction echo names the mode
> (`-dualTangent default (dual with a safe first step) (WP-278 ...)`). It is unsymmetric, as
> TanType 2 was: the unsymmetric-system rule above is unchanged.
>
> Why: on the SFIM model (9,248 SANISAND elements) a run on `mCep_Consistent` reached a DIFFERENT
> load path, -29 % settlement at step 20 against a 1e-8 reference (#1215, cause not proven); the
> dual and TanType 1 agreed with it. On the three standard decks of
> `tests/_testbed/sanisand_newton_count.py` (old default vs dual, total Newton iterations, failed
> steps in brackets): cube_mono 4040 (4) vs 334 (0); cube_cyc 2183 (2) vs 346 (0); footing 325 (1)
> vs 109 (0). The safe step exists because an explicit `-dualTangent on` failed the first push after
> the flip on a staged footing, where `off` ran (Windows build; on that knife-edge deck which tangent
> passes which step differs by platform). The safe step guarantees step 1 only: later steps may
> still fail on some platforms, and a retry of a failed step runs on `off`'s tangent (a failed step
> re-opens the safe step), so a script that retries a failed step once gets that.
>
> **Cost.** One dual pass costs about 6x a plain ModifiedEuler call: 2-4x the wall time on small
> decks, where the linear solver does not dominate, and pure cost wherever nobody reads the tangent
> (explicit analyses, MPM mode F, `ModifiedNewton -initial`, `algorithm Linear`,
> `ladrunoSANISANDReplay`). Emit `-dualTangent off` for those.
>
> **Emit nothing to get the default.** An explicit `-dualTangent on` is WP-272's full dual, with no
> safe step: on the staged strip footing it can fail the first push step after the flip (it did on
> the Windows build).
>
> **Emit `-dualTangent off` to reproduce a pre-WP-278 run bit for bit.** It is accepted on every
> deck since `4d13ee2d6` (owner, 2026-12-01): where the dual cannot act (IntScheme other than 1 or
> 2, TanType 0 or 1, `-implex`) it is a reported no-op, never a WARNING, so an emitter may write
> it unconditionally. An explicit `-dualTangent on` on such a deck is refused.
>
> **Caveats for apeGmsh today.** apeGmsh cannot emit `-dualTangent` yet: decks it writes get the
> default. Engines older than `4d13ee2d6` refuse `-dualTangent off` on decks outside the dual's
> envelope (IntScheme 129 and the others above), and engines older than WP-272 refuse the flag on
> every deck, so an emitter that writes it must know the engine it targets.
>
> The default is decided when the `nDMaterial` command is parsed: a later runtime IntScheme or
> TanType change keeps the mode (use `setParameter ... dualTangent`). A database restore applies
> the saved mode, and prints it once when it differs from the deck's echo.

Registered in **both** interpreters, so both emitters work with no further wiring.

### Argument-ordering rule the parser enforces

Positional optionals must come **before** any `-flag`. A positional after a flag is a **hard parse
error**, by design:

```tcl
# OK
... $Rho 1 0 1 1e-7 1e-7 -Presidual 0.0 -Pmin 0.101
# OK  (flags only, positionals defaulted)
... $Rho -Presidual 0.0 -Pmin 0.101
# ERROR — positional after a flag
... $Rho -Presidual 0.0 1 0 1 1e-7 1e-7
```

This matters for an emitter that assembles arguments from a dict or a dataclass: **emit the
positional block first, then the flags.** Do not let key ordering decide it.

### Always emit both flags explicitly, even for defaults

Two reasons, and the second is the one that bites:

- The material echoes what it is running at construction, so an explicit deck makes the log
  self-documenting.
- **The `-Pmin` default is `1.0e-3 * P_atm`, ten times vanilla `ManzariDafalias`'s `1.0e-4 *
  P_atm`.** Any A/B comparison between the two materials that does not pin `-Pmin` in *both* legs
  is moving two variables, not one.

### `-honorTolR`

Accepts **`0` or `1`** as of ADR-86 PR-3, which wires the base flag seam PR-2 opened.
(Until PR-3 it accepted only `0`, and `-honorTolR 1` was a hard parse error rather than a silent
no-op. If you are reading an older copy of this guide, that is why.)

`0` keeps vanilla behaviour: `ModifiedEuler` runs its hardcoded substep tolerance `TolE = 1e-4`
and ignores the deck TolR. `1` makes it honour the deck TolR instead.

**Emit `0` unless you have a reason.** Two cautions if you emit `1`:

- It is read at **exactly one site**, inside `ModifiedEuler`, so it does nothing on any IntScheme
  that does not route there -- 2, 3, 4, 5, 6, 7, 8, 9 and 45 (45 already honours TolR anyway).
  The material warns at construction when you ask for it on one of those.
- The parser default is `TolR = 1e-7`, so `-honorTolR 1` on a default deck tightens the substep
  tolerance by 1000x. Measured on our confine-first deck: the answer moves 2.641e-04 at
  `TolR = 1e-6`, and is bit-identical at `TolR = 1e-4` (both operands of the seam are then the
  same double). Emit an explicit TolR if you emit the flag.

### `-maxSubsteps` (ADR-86b)

A **substep-COUNT cap** on `ManzariDafalias::ModifiedEuler`. Default **`0` = uncapped**, which is
vanilla, so an emitter that omits the flag changes nothing at all.

Vanilla bounds the adaptive substep only from *below* (`dT_min = 1e-6`), never by a count, so one
Gauss-point update can legally cost ~10^6 return maps. On a softening boundary-value problem it
does: ADR-90 GATE U measured single `analyze(1)` calls of **11 to 34 minutes** on a strip footing,
with the stepping controller using **0 of its 80** subdivisions — the integrator never *failed*, it
merely did not terminate in useful time, so nothing upstream could react.

With a positive cap, an update that exceeds it **returns failure** rather than force-accepting: it
stops at `T < 1`, leaves the **committed** state untouched, and returns a refusal so the element can
fail the step and the analysis' own step-cut / subdivision logic gets its chance. One throttled
`opserr` line per process (budget 10) names the material tag, `T` and `dT`.

> [!warning] PRECONDITION — do not emit a cap without also emitting the right element
> **A cap is only safe under an element that PROPAGATES a material refusal**, and only at the TRIAL. Corrected by WP-99 (F7) — this box used to say "today `LadrunoBrick` only" and named `QuadUP` among the discarders; both were wrong, audited at source on `9c2f964ea`. **Forward any nonzero code (examples):** `LadrunoBrick20`, `LadrunoQuad`/`CST`/`LST`, `LadrunoUP`, `BezierTet10`/`Tri6`, `FourNodeQuad`, `TenNodeTetrahedron`, and **every vanilla u-p element with its own `update()`** — `FourNodeQuadUP` (`:419`), `BBarFourNodeQuadUP` (`:369`), `Nine_Four_Node_QuadUP` (`:572`), `Twenty_Eight_Node_BrickUP` (`:983`). **Forward only the sentinel `LADRUNO_MATERIAL_REFUSED`:** `LadrunoBrick`, the only one (ADR-33/34). **Discard it (examples):** `Brick` (= `stdBrick`; `Brick.cpp:1069` → `return 0` at `:1073`), `BbarBrick`, `BrickUP`, `BBarBrickUP`, `SSPquad`/`SSPquadUP`, `SSPbrick`/`SSPbrickUP`, `FourNodeTetrahedron`, `EnhancedQuad`, `NineNodeMixedQuad`, `LadrunoSolidShell`. **These are EXAMPLES, not the roster** — the full audited table (52 elements) is **Element refusal roster** in `LEDGER_quirks.md` (52 elements: 26 forward, 1 sentinel-only, 25 discard). Under a discarding element a capped update returns early at `T < 1` and the element assembles a **partially-integrated** stress / `alpha` / `fabric` and a partial `aCep_Consistent` as if converged. That is strictly **worse** than the un-capped force-accept it replaces, which at least always drove `T` to 1. **On those elements a capped run is INVALID, not merely un-cut.** At **commit** time no element propagates anything at all (`Domain::commit()` drops the return); under `-implex` the material latches instead (WP-99).
>
> The material cannot see which element holds it, so **nothing checks this at run time**. It is an
> emitter rule. The construction `Print()` record states it; the `opserr` line when the cap fires
> states it; neither can enforce it.

- **Only emit it on IntScheme 0 or 1.** Like `-honorTolR`, the seam is read at exactly one site,
  inside `ModifiedEuler`. The material warns at construction if you ask for it anywhere else.
  (IntScheme 7 is *called* `INT_MAXSTR_MFE` and does **not** route there — `MaxStrainInc` has no
  case for it and falls through to `ForwardEuler`. Read the switch, not the name.)
- **Emit `LadrunoBrick`** if you emit the cap — see the precondition above.
- `eleResponse <ele> material <gp> substeps` returns `[substeps_taken, cap_hit]` for the last update
  at that integration point, so a driver can size the cap from a measurement instead of a guess.

---

## 2. Three deck rules — these apply to `ManzariDafalias` as well

### 2.1 Do not shear during the elastic stage

**What goes wrong:** if the stress ratio `eta = q/p` is already above `M_c` at the moment the deck
calls `updateMaterialStage ... -stage 1`, `Elastic2Plastic` **silently raises `M_c`** to
accommodate it — measured on our own test deck at **1.3309 -> 1.99878, a 50 % inflation, once per
Gauss point.** From then on the material runs against a bounding surface that is not the one that
was calibrated, and nothing in the output says so.

**Rule:** reach the target stress state under stage 0 with a path that keeps `eta` well under
`M_c`, then flip, then apply the deviatoric history.

Ordinary `K0` gravity is safe — at `K0 = 0.5`, `eta = 0.75` against `M_c = 1.331`. What is not safe
is applying a deviatoric *strain* ramp during stage 0, which is exactly what a naive
single-element calibration deck does.

**Recommended emitted ordering:**

1. stage 0, isotropic or `K0` consolidation to the target confinement, run to equilibrium
2. `updateMaterialStage -material <tag> -stage 1`
   — **process-wide, not per material:** `mElastFlag` is a `static` on `ManzariDafalias`
   (`ManzariDafalias.cpp:59`), so one stage switch through ANY SANISAND tag (command or
   `parameter`) flips every SANISAND instance in the process at once. A deck cannot hold one
   layer elastic while another is plastic; stage every SANISAND material together (PM-01 §17.4
   declares this; TIMs 2026-09-07 no-ask 4).
3. the deviatoric / cyclic history

Our own test decks were rebuilt around exactly this ordering, and it produces **zero** inflation
events where the previous ordering produced 8 per leg.

### 2.2 `updateMaterialStage` must be explicit, per tag, at every stage boundary

`mElastFlag` is a **`static`** member of `ManzariDafalias`, so constructing *any* material of the
family resets the stage flag for *every* instance in the process.

Consequences for an emitter:

- Never rely on stage state surviving a later material construction.
- If materials are created lazily, or in a different order than the stage calls, the flag can be
  clobbered after it was set.
- Emit `updateMaterialStage -material <tag> -stage <n>` **explicitly for each tag**, at each
  boundary — not once for the model.

This is an upstream property of the whole UW soil family (`CycLiqCP`, `SAniSandMS`,
`BoundingCamClay`, `DruckerPragerThermal` all share it), not something the fork can fix in one
material.

### 2.3 A proportional strain ramp with `p_residual = 0` never yields

**What goes wrong:** every *elastic* step re-sets the back-stress ratio to `s/(p + p_r)`. On a
perfectly proportional strain path the stress path is exactly radial, so with `p_r = 0` that ratio
is constant along the ray — the yield surface is welded to the stress and the yield function stays
negative **forever**. Zero plastic strain, on every integration scheme, with the analysis
converging and reporting success throughout.

**Where an emitter hits this:** single-element calibration or verification decks — staged gravity,
then a single proportional strain ramp. That is a very natural thing for a mesh tool to generate.

**Mitigation:** the ordering in §2.1 fixes it too. Confining hydrostatically first leaves
`alpha = 0` at the flip, so the material yields normally. If apeGmsh ships single-element
verification decks for this family, they should confine first.

Note this is a property of *proportional* decks, not of `p_r = 0`. `NTUASand02` ships `p_r = 0`
with identical code and is used for staged foundation work, where the stress direction changes
constantly and the freeze never occurs.

---

## 3. Two things that affect apeGmsh regardless of whether you adopt the new material

### 3.1 Golden-file regression tests on `IntScheme 45` will move

PR-2 repaired a void-ratio interpolant in `ManzariDafalias`'s substepping loops. Measured:

| scheme | shift |
|---|---|
| `IntScheme 1` (ModifiedEuler, the default) | 2.8e-6 relative |
| `IntScheme 3` (RungeKutta4) | none |
| **`IntScheme 45`** (RungeKutta45) | **6.33e-3 — about 0.6 %** |

If apeGmsh holds golden files produced by RK45 Manzari decks, they need regenerating. This is a
correction, not a regression.

### 3.2 Vanilla `ManzariDafalias` MP decks are not equivalent to their serial twins

`ManzariDafalias`'s wire format has **no slot for `m_Presidual`**, and the broker path leaves it at
zero. So an `OpenSeesMP` worker — or any model restored from a `FileDatastore` — runs at
`p_r = 0` while the serial process beside it runs at 1.01 kPa. Measured: a restored vanilla
material changes its stress **5.5 %** the instant it is restored.

`LadrunoSANISAND` carries the constant on the wire and does not have this problem. **If apeGmsh
emits MP or database-restore workflows for this material family, prefer the new class.**

---

## 4. Suggested shape in the bridge

A typed primitive mirroring the existing Manzari one, plus the two constants:

```python
LadrunoSANISAND(
    tag, G0, nu, e_init, Mc, c, lambda_c, e0, ksi, P_atm, m,
    h0, ch, nb, A0, nd, z_max, cz, rho,
    int_scheme=1, tan_type=0, jaco_type=1, tol_f=1e-7, tol_r=1e-7,
    p_residual=0.0,          # emitted as -Presidual, always
    p_min=None,              # None -> 1e-3 * P_atm; emitted as -Pmin, always
)
```

Emission order: `tag`, the 18 positional doubles, the 5 positional optionals, then the flags.

Reference parameter set (Gorini's, calibrated, used throughout our verification):

```
G0 264.32   nu 0.3129   e_init 0.6944   Mc 1.33090   c 0.71    lambda_c 0.027
e0 0.83     ksi 0.45    P_atm 101.0     m 0.005      h0 1.3    ch 0.968
nb 3.5      A0 0.05     nd 5.75         z_max 12.5   cz 1100.0 Rho 2.0
```

---

## 5. What we are NOT asking for

- No changes to `g.loads`, `g.constraints`, `g.masses` or the FEMData broker — this is a material,
  it lands in the material registry like any other.
- No new ndf handling. `LadrunoSANISAND3D` (33020) and `LadrunoSANISANDPlaneStrain` (33021) are
  requested through the ordinary `getCopy("ThreeDimensional")` / `"PlaneStrain"` type strings, the
  same as vanilla Manzari.
- No parallel-specific wiring. The class is registered in the object broker, so MP and database
  restore work through the normal path.

---

---

## 6. Convergence-test guidance (ADR-86b, from ADR-90 GATE U) — measured, not advisory

**Do not emit `NormDispIncr` for a SANISAND deck.** On this material it is not merely tight, it is
**unreachable**, and it is **not mesh-neutral** — the second of which is disqualifying inside a
mesh-convergence study.

**Why unreachable.** The default integration scheme is a *substepped* `ModifiedEuler` return with a
hardcoded substep tolerance `TolE = 1e-4` (exactly what `-honorTolR` above exists to expose). The
stress a Gauss point returns is therefore only a **piecewise-smooth** function of the strain
increment; the assembled residual inherits that, and Newton stops converging quadratically and
stalls. Measured on a strip-footing leg (h0 = 0.5, 390 hexes), over 47 failed convergence attempts,
the residual displacement norm **stalls at a median of 6.6e-7 m** (min 3.4e-8, max 1.3e-4). The run
nominally set to `NormDispIncr 1e-8` was in fact carried by the relaxed third rung of its algorithm
ladder on 18 of its 26 steps — 65 of every 125 state-determination passes spent failing two rungs
that could not succeed. A study in that state is measuring its own convergence test.

**Why not mesh-neutral.** The displacement norm runs over the **free DOFs**, and there are 3.6x more
of them at `h0 = 0.25` than at `h0 = 1.0`, so the same nominal number is a different physical
requirement on every mesh of a refinement sequence.

**Emit `NormUnbalance`, scaled to a deck-intrinsic force** — the model's own weight `gamma*V`, or
the applied load. That is what the fork's own R3 collapse gate actually uses
(`tests/test_r3_prandtl_collapse_gate.py`: `tol = 1.0e-5 * want`), despite "NormDispIncr per the R3
gate" appearing in more than one downstream brief. A force tolerance scaled by `gamma*V` is
identical on all three meshes by construction.

Measured on one deck at a fixed wall budget, same binary:

| test / tolerance | reach `s/B` | steps | subdivisions | relaxed rung |
|---|---|---|---|---|
| `NormDispIncr 1e-8` m (TanType 0) | 0.00106 | 26 | 1 | 18/26 |
| `NormUnbalance 1e-6 · gamma·V` (TanType 2) | 0.00218 | 31 | 0 | 11/31 |
| `NormUnbalance 1e-5 · gamma·V` (TanType 2) | 0.00442 | 37 | 0 | — |

and the answer moved by a **median of 0.3–0.75 %** at matched settlement between all three: the
looser setting buys reach, not error.

**There is no runtime warning for this, deliberately.** It is a deck rule, and a material cannot see
what convergence test the deck installed.

### 6.1 With the dual tangent (the TanType 2 default since WP-278): keep TolE within 10× the tolerance

The dual tangent (`-dualTangent`, WP-272) is the exact derivative of the substep chain that ran. It
does not see how that chain changes with the strain, so near the substep floor it can send Newton
across a seam and straight back. **Rule: once the global displacement tolerance goes below about
1e-5, emit `-honorTolR 1` with an explicit TolR no larger than 10× that tolerance** (TolR 1e-5 for
`NormDispIncr 1e-6`). Leave TolE at 1e-4 otherwise: a tighter TolE costs the dual on every
material-dominated deck, because it replays every substep.

Measured on SFIM (9,248 SSPbrickUP points, `NormDispIncr 1e-6`, 200 push steps):

| Tangent, TolE | Push iterations | Stalled steps |
|---|---|---|
| dual, 1e-4 (default) | 630 | 15 |
| dual, 1e-5 | 582 | 0 |
| TanType 1, 1e-4 or 1e-5 | 582 | 0 |

The settlement moved by less than 1e-3 of its peak, and the material update cost was unchanged.
On the small decks (`tests/_testbed/sanisand_newton_count.py`), the dual's iteration count barely
moves with TolE, but its cost does: the footing costs +30 % at TolE 1e-5 and 3.6× at 1e-6, at
110 iterations each time. Do not tighten TolE for TanType 1 on cyclic decks: at TolE 1e-5 it
stops at cube_cyc's first reversal, which it survives at 1e-4. Source: research note 09 §9.6–9.7
(dual-numbers-opensees), issue #1174.

---

## 7. `-Presidual` on a deep push — the decision the consumer owes (ADR-86 D5a tripwire)

**Nothing changed in the code.** The fork default stays **`-Presidual 0.0`** (a cohesionless sand
has no cohesion), and ADR-86b does not move it. This section exists so the choice is made
consciously rather than by drift.

At `-Presidual 0` the low-`p` floor is `-Pmin` alone, `1e-3 * P_atm = 0.101` kPa. On a **dense**
(`e_init = 0.60`, `psi = -0.22`) sand the dilating soil under a footing edge drives a shallow Gauss
point onto that floor and the material logs

```
WARNING ManzariDafalias::ModifiedEuler() - material tag 1: mean stress p = 0.100973 is below
the floor m_Pmin + m_Presidual = 0.101; CLAMPING the stress to p = 0.101 (deviator preserved).
The result at this integration point is set by the clamp, not by the model.
```

**Measured onset: `s/B ≈ 0.0153`, on the coarsest mesh (`h0 = 1.0`) and the dense density only.**
The loose (`e_init = 0.6944`) legs and both finer meshes fired **zero** clamps over the same and
deeper settlements — so it is a dense-dilatant / coarse-element / large-settlement effect, not a
property of the deck. It sits past every number ADR-90 GATE U reported. A **faster** deck reaches it
next, which is precisely what the ADR-86b substep cap and `TanType` default are for.

Three legitimate answers; **pick one and disclose it**, do not leave it implicit:

1. **A declared non-zero `-Presidual`.** It restores a numerical regulariser as well as an apparent
   cohesion, and shifts `M^b` at low `p`. Tripwire: `p_residual` also bounds the `D_factor`
   dilatancy sigmoid **from below** (`86_ladruno_sanisand_pr3_tripwire_memo.md` measures vanilla's
   1.01 kPa holding it at 0.4278 against 4.83e-4 at `p_r = 0`, a factor of 886), so this is not a
   one-parameter move.
2. **A small surcharge** on the free surface, keeping the shallow points confined. Changes the
   boundary-value problem, not the material — usually the honest choice for a footing study.
3. **An explicitly accepted clamp**, with the event count reported alongside the result.

**It is silent in Python.** The message goes to `opserr`. Capture and COUNT it —
`ops.logFile(path, '-noEcho')`, run, redirect away, then read the file — rather than hoping a human
sees the console. The gravity state is no warning at all: the shallowest Gauss point sat at
1.56–6.25 kPa, 15–60x the floor, on every mesh, before the push ever started.

## 8. IMPL-EX tokens (ADR 92)

None of this family exists in `nd.py` today — the `LadrunoSANISAND` dataclass has no `implex`
field at all yet (grepping `nd.py` for `implex` returns zero hits). This section is a spelling
and default reference for when it is added; semantics live in `LadrunoSANISAND_implex_guide.md`,
and the full adoption note for the newest member (`-implexFactor`) is
`ladruno_apegmsh_adoption_guide_2026-09-08.md`.

**Ordering:** every token below is a `-flag`, so the ordering rule in §1 above applies unchanged
— all 18 positionals and the 5-argument tail must precede every one of them. Among themselves the
parser does not care what order they appear in (verified against
`SRC/material/nD/LadrunoSANISAND.cpp`), but `-implex*` options other than `-implex` itself are
refused if `-implex` is not present somewhere on the line.

| token | default | one line |
|---|---|---|
| `-implex` | off | turns on the extrapolated stress path; every other `-implex*` token is refused without it |
| `-implexControl $tol $reductionLimit` | off (`tol=0.1`, `reductionLimit=0.01` if given bare) | refuses a step whose extrapolation error exceeds `$tol`; required by `-implexFactor control\|controlIter` |
| `-implexAlpha $a` | `1.0` | scales the extrapolated plastic-strain increment (`1.0` = standard IMPL-EX, `0.0` = elastic predictor) |
| `-implexDt pseudo\|strain\|user <$dt>` | `pseudo` | source for `dt_{n+1}` in the clock ratio `f` |
| `-implexFloor implicit\|accept\|refuse` | `implicit` | what a Gauss point commits when `-implexControl` hits the reduction floor with nothing left to cut (ADR-92 P2-1) |
| `-implexGuard on\|off` | `on` | forces `f = 0` on a step whose committed predecessor showed a loading reversal or `Kp <= 0` (ADR-92 P2-2) |
| `-implexTrialGuard on\|off` | `on` | on a trial past `-implexControl`'s tolerance (floor not reached), retries at `f = 0` before refusing (ADR-92 P2-6) |
| `-reversalTol $tol` / `-reversalRel $rel` | `tol=1e-10`, `rel=0.05` | magnitude guard on the loading-reversal `alpha_in` reset (ADR-92 P2-5/P2-5b) |
| `-flipAlphaIn init\|vanilla` | **`init`** (since WP-112; was `vanilla`) | at the elastic-to-plastic stage flip, whether `alpha_in := alpha` is forced at every point (`init`) or left to vanilla's sign test (`vanilla`, ADR-92 P2-7); see "WP-112" below. NOT an `-implex` option: it is live with `-implex` off |
| `-implexFlipAbsorb on\|off` | `off` | under `-implex`, whether the flip's first plastic trial also runs a zero-increment companion return to absorb the drift-correction jump (ADR-92 P2-7c) |
| `-implexFactor fixed\|control\|controlIter` | `fixed` | how `f` is chosen: `fixed` = the clock ratio (gate-passed, byte-identical to pre-P2-9); `control` = first-trial closed-form minimiser, **REFUTED** by the fork's R3 gate; `controlIter` = per-trial recompute, **passes** R3 at a wall-time/Newton-churn cost, not shipped as default (ADR-92 P2-9). Requires `-implexControl`. See §12 of the implex guide and the 2026-09-08 adoption note above. |

### P2-9 (`-implexFactor`) — the one new token since this guide was last touched

Adding `implex_factor` to the emitter is not a one-field change: `LadrunoSANISAND` in `nd.py` has
no `implex` or `implex_control` field to validate against yet, so those two land first (or
alongside). Once they exist, `implex_factor: Literal["fixed", "control", "controlIter"] | None =
None` follows the same pattern as every other flag in this file — `None` omits the token (fork
default `fixed`, byte-identical), and both control values require `implex_control` to be set,
mirroring the fork's own construction-time refusal (`LadrunoSANISAND.cpp:1982-1989`). Do not
default an apeGmsh convenience wrapper to `control` — it is measured worse than `fixed` on the R3
gate (depth 0.052 vs the 0.076 bar, overlay 11.1% vs the 2% bar,
`_adr92_p2_9_r3_results.md`) — and treat `controlIter` as an opt-in for the TIMs campaign, not a
general recommendation, since its own Esmeralda dense-refuse arm is still owed.

### WP-112 (TIMs F14) — `-flipAlphaIn` now defaults to `init`; when to pass `vanilla`

**The new default.** A deck that emits no `-flipAlphaIn` token now runs `init`: at
`updateMaterialStage 1` every Gauss point sets `alpha_in := alpha`, so the first plastic step is
the same on every machine and every MKL thread count. Under the old default (`vanilla`) the TIMs
self-weight strip's first push step read 1.511 / 1.824 / 1.824 / 1.489 kPa at 1 / 2 / 4 / 8
threads, because vanilla's loading-reversal test reads the sign of `alpha - alpha_in`, which the
elastic stage's `LoadControl(0)` holds leave at round-off (implex guide §11, "`alpha_in` at the
stage flip"). This applies with `-implex` off as much as on — the token is not an IMPL-EX option.

**What the emitter should do.** Model the field as `flip_alpha_in: Literal["init", "vanilla"] |
None = None`, with `None` omitting the token (fork default `init`) — the same rule as every other
flag in this section. **Emit `vanilla` only when the deck must reproduce real
`nDMaterial ManzariDafalias`**: an A/B against a vanilla deck, a golden file generated on
vanilla `ManzariDafalias` or on a fork build older than WP-112, or an upstream-bound comparison.
A deck that passes `vanilla` and holds in the elastic stage will print
`... -flipAlphaIn vanilla and ||alpha - alpha_in|| = ... is at round-off ...` (once per Gauss
point, 10 per process); that line is the fork telling you the first plastic step of that run is
decided by round-off. **Golden files on `LadrunoSANISAND` with no token move** where the flip
decided anything (the implicit Esmeralda R3 twin did not move, to the digit; the IMPL-EX dense
arm's wall moved 0.01689 → 0.01754): regenerate them, or pin `vanilla` in the fixture that
produced them. apeGmsh adopts this as `LadrunoSANISAND.flip_alpha_in` in apeGmsh#1158.

## 9. The elastoplastic tangent was wrong before WP-110 (F15) — what that means for apeGmsh decks

`ManzariDafalias::GetElastoPlasticTangent` — shared by `ManzariDafalias` and `LadrunoSANISAND` —
had two Voigt-convention errors (a 2x error on the shear rows, and a denominator ~7.6 % too large),
and `IntScheme 1` never computed a `TanType 1` tangent at all (it handed the element a stale Ce).
Fixed in PR #847; the engine tangent now matches a finite-difference derivative of its own stress
update to 0.5 % at plastic shear states (`tests/test_manzari_ep_tangent_gate.py`).

Which decks were affected, by the tangent they asked for:

| deck | tangent before the fix |
|---|---|
| `TanType 0` (vanilla default) | Ce — unaffected |
| `TanType 1`, `IntScheme 1` or `0` | stale Ce — modified Newton in disguise |
| `TanType 1`, `IntScheme 2` | built from the wrong formula |
| `TanType 2`, `IntScheme 1` (the `LadrunoSANISAND` default pair) | chained from the wrong formula |
| `TanType 2`, `IntScheme 2` | the CPPM's own Jacobian — unaffected, EXCEPT on steps where the CPPM fell back to `ModifiedEuler` (see `LEDGER_quirks`) |

**What the fix does NOT change: the stress update.** The tangent only steers Newton. Under a
FORCE-residual test (`NormUnbalance`) the converged answer is the same to within the tolerance, so
results computed with `TanType 1/2` before the fix used a wrong tangent but are not wrong answers
for that reason alone. What does move: iteration counts, which steps converge, and — under
`NormDispIncr` / `EnergyIncr`, which accept on `dU = K^-1 R` — the accepted point, within the
test tolerance. **apeGmsh note:** golden files or convergence statistics (iterations, cut steps,
wall time) recorded with `TanType 1/2` before #847 will move and should be re-baselined, not
treated as regressions. Emit `TanType` explicitly, as §1 already asks.

Measured on the fork's own single-element drained triaxial (IntScheme 1, TanType 2, 40
`LoadControl` steps, build dee04dbe3): Newton iterations **283 → 103** (7.1 → 2.6 per step), and
the TanType 0-vs-2 answer gap quoted in §1 shrinks from 4.5e-3 to 1.6e-3 (displacement) and
7.0e-4 to 3.4e-4 (stress) — same tolerance, same floor.

## Log

- 2026-08-27 — Written after PR #767 and PR #768 merged.
- 2026-09-05 — ADR-86b: `-maxSubsteps`, the `TanType` default move (0 → 2), section 6
  (convergence-test guidance) and section 7 (the `-Presidual` decision). All four come from
  ADR-90 GATE U (`_adr90_tau0_qu_band.md`).
- 2026-09-07 — Section 8: full `-implex*` token family (ADR 92 P1/P2/P2-9), added after PR #822
  merged (`179da6ffb`). No prior IMPL-EX coverage existed in this file; `nd.py` still declares no
  `implex` field on `LadrunoSANISAND` as of this writing.
- 2026-09-18 — WP-112 (TIMs F14): `-flipAlphaIn` default `vanilla` → `init`; section 8's table
  row and the "WP-112" subsection (the new default, and when to pass `vanilla`).
- 2026-09-18 — Section 9: WP-110 (F15) elastoplastic-tangent fix, PR #847 — which decks used a
  wrong tangent, and why converged answers under `NormUnbalance` are unaffected.
- 2026-12-10 — Section 6.1: with the dual tangent, TolE stays within 10× a tolerance tighter than
  about 1e-5 (SFIM and small-deck measurement, issue #1174).
