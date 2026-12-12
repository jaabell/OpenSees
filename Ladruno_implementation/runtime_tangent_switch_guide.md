---
title: Runtime tangent switch — exact first, robust fallback (WP-274)
project: Ladruno
tags:
  - guide
  - dual-numbers
---

# Runtime tangent switch (WP-274)

Change the tangent of a material, an element or a contact **while the analysis runs**, with no
model rebuild. The converged answer does not move: Newton drives the residual to zero, the
residual does not depend on the tangent, and every dual WP proved its value path equal to the
double path bit for bit. Only the iteration path changes (one exception, below: an RC material
built `-secant`/`-numericalTangent` in a condensed view).

## The switches

Value `1` is the exact tangent, `0` the robust one. Anything else is refused, except `2` on
LadrunoSANISAND (WP-278): its default mode, the dual with a safe step (each point's first real
plastic step after a stage flip, and the retry after any failed step; `tangentMode` reads
`[1, 2]`). Under DDM sensitivities `2` is refused like `0`. The recipe below
reads the points on mode 2 first and puts them back to 2 whenever it switches to exact.

| Object | Token | `1` | `0` |
|---|---|---|---|
| LadrunoSANISAND | `dualTangent` | `-dualTangent on` (`2`: the parser default since WP-278, the same with a safe first step) | TanType 2 (`mCep_Consistent`) |
| LadrunoRCConcrete | `dualTangent` | tangentMode 3 | the constructor's mode (default, `-secant`, `-numericalTangent`) |
| LadrunoHS | `cornerSens` | `-cornerSens dual` | `fd` |
| LadrunoBrick, BezierTet10, LadrunoUP (`-geom corot`) | `corotTangent` | consistent | v2.0 |
| any of them | `exactTangent` | the object's own switch | the object's own switch |
| mortar or NTS-segment contact | `contactTangent $tag exact` | `-geomtan` | `gram` (mortar) / `frozen` (NTS) |

```tcl
setParameter -val 0 -eleRange 1 5000 exactTangent    ;# everything in scope -> robust
setParameter -val 1 -ele 12 13 corotTangent          ;# element-level
setParameter -val 1 dualTangent                      ;# no selector: every element
setParameter -val 1 material 2 dualTangent           ;# no selector, Gauss point 2 of every element
contactTangent 1 robust                              ;# mortar: gram; NTS: frozen
contactTangent 1                                     ;# readback: 1 exact, 0 robust
eleResponse 7 material 1 tangentMode                 ;# material readback
eleResponse 7 tangentMode                            ;# element: 1, 0, or -1 (not corot)
```

openseespy: `ops.setParameter('-val', 0, '-ele', 12, 'corotTangent')`;
`ops.contactTangent(1, 'exact')` or `ops.contactTangent(1, 1)`; a Gauss-point number after
`material` must be a string (`'material', '2', 'dualTangent'`: the trailing words are read as
strings).

**Only `setParameter` (and `contactTangent`) switch.** The four tokens are refused on the
`parameter` / `addToParameter` route: `updateParameter` would bypass the DDM check and discard
refusals (#1204).

**Refusals fail the command** (Tcl error, Python exception) and name the reason: a SANISAND
that cannot run `-dualTangent` (IntScheme not 1 or 2, TanType not 2, `-implex`), `corotTangent`
without `-geom corot`, a contact `-tie`, a 2D pair, an NTS `-smoothNormal` contact, a token no
element in the selection has, `-ele` with no tag (vanilla would select every element), an `-ele`
tag that is not in the domain, a switch to robust under DDM (below). A refused selection or a
DDM refusal switches nothing; an object's own refusal leaves that object unchanged but objects
earlier in the selection already switched. The umbrella skips objects where it has nothing to
switch.

This strictness is **WP-274 scope only**: it applies to the four switch tokens. Any other
`setParameter` name behaves exactly as in vanilla (a refused update still returns OK; without a
selector the DL engines drop the name and classic Tcl does nothing). The general fix is #1204's
follow-up.

**When it acts:** at the next tangent formation (elements, contacts) or the next material update
(materials: the tangent formed before the next update is the previous mode's tangent of the
current state). Safe after a failed `analyze`: OpenSees reverts to the last commit, and the gate-4
rollback check shows (fail → switch → retry) bit-identical to (switch → run) on every deck.

**LadrunoRCConcrete in a condensed view** (PlaneStress, PlateFiber): the σ₃₃ condensation
iterates on mode 0's d22 under mode 3 (`LadrunoRCKernel.h`, WP-263 M1). Built in mode 0 the
switch keeps the stress path bit-identical; built `-secant` or `-numericalTangent`, the switch
moves it at the condensation tolerance.

**Persistence:** the runtime value survives `database` save/restore on every object.
LadrunoRCConcrete's wire went from schema 9 to 10 (the robust mode it returns to): an RC database
written by a pre-WP-274 build does not restore (it fails closed, by name).

**Contact readback:** `contactTangent $tag` reads the contact record. A contact declared
`-smoothNormal -geomtan` at parse time reads 1, but its adapters suppress the faceted block (the
handler warns once); a runtime switch to geomtan on it is refused.

**OpenSeesMP** (`OpenSeesMP.exe`, `openseesmp.pyd`): every rank runs the script on its own
Domain, and the switch acts on that rank's objects. Refusals are **per rank**: the same command
fails only on the rank whose selection is refused (an element that lives on another rank, a token
none of the rank's objects has); the engine reduces nothing. So give each rank its OWN targets.
`analyze`'s return code and iteration counts are identical on every rank under Mumps (every rank
gets the same summed B and solution X), and the recipe reduces each decision across the ranks
(`getNP` / `send` / `recv` / `Bcast`, Tcl `send` / `recv`): a failed step falls back on every
rank or on none, a switch refused on any rank raises on every rank, and a step that fails on
SOME ranks only raises everywhere (their committed states already differ). Not covered: a
material refusing INSIDE `analyze` (LADRUNO_MATERIAL_REFUSED) on one rank can desynchronize the
ranks within the solve before the recipe sees a code. Gates: `tests/test_wp274_mp.py`
(`tests/_testbed/wp274_mp_check.py`, `tests/_testbed/wp274_mp_deck.tcl`).

**OpenSeesSP is not supported** (owner, 2026-11-30: the fork runs MP): the four tokens and
`contactTangent` are refused by name there ("not supported under OpenSeesSP; use OpenSees or
OpenSeesMP"). Check deck: `tests/_testbed/wp274_sp_deck.tcl`.

## The recipe: exact first, robust fallback

```python
import sys; sys.path.insert(0, r"<fork>/Ladruno_scripts")
from tangent_fallback import analyze_with_tangent_fallback
targets = [("all", "exactTangent"), ("contact", 1)]
n_fb = analyze_with_tangent_fallback(200, None, targets)          # static: analyze 1
n_fb = analyze_with_tangent_fallback(500, 0.01, targets, maxRetry=2, cutback=2)   # transient
```

```tcl
source <fork>/Ladruno_scripts/tangent_fallback.tcl
set nfb [analyze_with_tangent_fallback 200 {} {{all exactTangent} {contact 1}}]
```

Per step: `analyze 1` on the exact tangent. On failure: switch the targets to robust and retry,
up to `maxRetry` times. Retry r runs what is LEFT of the step in `cutback**r` equal sub-steps when
`cutback` is given, one `analyze` at a time: converged sub-steps stay committed, so the next
retry covers only the remainder and the step ends exactly on the grid. Then the targets switch
back to exact. Returns the number of fallbacks. A step that fails every retry raises
`TangentFallbackError` (Tcl: an error); `committed` (and the message) says how much of the step
is committed, i.e. where the model now is. Targets: `("ele", tags, token)` (a non-empty list),
`("range", lo, hi, token)`, `("all", token)`, `("contact", tag)`. A static `cutback` needs
`set_increment(scale)`: the helper cannot read the integrator's load increment, so it asks the
script to scale it (`scale` = the sub-step's fraction of the nominal increment, 1.0 after).

A refused switch (any target) raises `TangentFallbackError(refused=True)` with no retry; the
recipe switches the targets back to exact first, so no target is left half-switched mid-run.
A refusal of the very FIRST switch (before step 1) is reported the same way, but targets listed
before the refusing one keep the mode they were switched to: fix the target list.

Robust first (`robust=1, exact=0`) is supported but not recommended: research 06 and 07 measured
the exact tangent cheaper overall in almost every deck.

**What is demonstrated.** The reverse direction (robust fails, exact rescues) is: the LadrunoUP
bending column at maxit 5. The recommended direction (exact fails, robust rescues) has **no
demonstrated rescue yet**: on the SANISAND cyclic cube at strict tolerances the robust run fails
first (`tests/test_wp274_tangent_fallback.py::test_exact_fails_robust_passes_demo` skips with
the measured step counts). The recipe is still the right shape for it; a deck that shows it is
open (candidate: the WP-270 mortar clip-event stall, #1197).

## DDM sensitivities

A DDM solve uses the converged tangent. A step that commits on the robust tangent has wrong
sensitivities, and `analyze` commits inside, so the recipe cannot restore exact first. The engine
therefore REFUSES every switch to robust (owner decision D-B, 2026-11-30: refuse, not warn) when
the domain is DDM-capable:

- an integrator's SensitivityKey is set (`sensitivityAlgorithm`), or
- an integrator exists AND the domain holds a `parameter` (`computeGradients` can run DDM without
  the key; remove the parameter to switch).

A switch to exact is allowed. Under DDM the recipe cannot fall back: a failed step raises
`TangentFallbackError(refused=True)` with no retry.

Gaps: objects that are robust when DDM starts (built robust, which is every default, or switched
before) run DDM on that tangent, as they always could. The DL interpreter keeps a static
integrator after a switch to a transient analysis (and the reverse), so a finished DDM stage can
keep refusing switches until `wipe` / `wipeAnalysis`.

## Not here

An engine-level automatic mode (owner decision D-C: after the recipe has been used on real
models); the general refusal fix for `setParameter` / `updateParameter` / `parameter` (#1204).
