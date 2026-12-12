# WP-274 (proposed) — runtime tangent switch: exact first, robust fallback

Status: **design, waiting on owner approval** (2026-11-30). Base: `ladruno` at `cab1118c0`.
Parallel work, not part of this WP: WP-273 dual performance (PR #1206) and the LadrunoUP dual scoping session.

## 1. Goal

Let an analysis change the tangent of a material, element or contact **while it runs**, with no rebuild of the model. This enables two script patterns:

- **Exact first, robust fallback** (recommended): every step runs on the exact dual tangent. If `analyze` fails, the script switches the affected objects to the robust tangent, retries the step, and switches back to exact.
- **Robust first, exact on failure:** supported, but not recommended. It pays the slow convergence on every step until one fails, and the measurements say the exact tangent is cheaper overall in almost every deck measured (research 06 and 07).

**Why switching is safe.** Newton converges to the zero of the residual, and the residual does not depend on the tangent; the tangent only sets the path. The value path of the dual equals the double path bit for bit, as every dual WP proved. So switching cannot change a converged answer beyond the convergence tolerance. The one known exception, an element whose internal state is updated with the tangent (ASDShellQ4's EAS, quirk WP-196), is not among the objects in scope.

## 2. What exists today

| Object | Option today | Where the flag lives | Runtime access today |
|---|---|---|---|
| LadrunoSANISAND | `-dualTangent on\|off` (parser) | `mLadrunoDualTangent`; setter `setLadrunoDualTangent(on, verbose)`; wire slot `LWIRE_DUAL` | `setParameter` exists (implexDt, stressCorrection, …); **no `dualTangent` token** |
| LadrunoRCConcrete | `-secant \| -numericalTangent \| -dualTangent` | `tanMode` (3 = dual), set at construction | **no `setParameter`** |
| LadrunoHS | `-cornerSens fd\|dual` | `corner_sens` (wire field 77) | `setParameter` exists (material forwarding); **no `cornerSens` token** |
| LadrunoBrick / BezierTet10 / LadrunoUP (corot) | `-corotTangent consistent\|v2` | method id `METHOD_COROT_CONSISTENT = 4` versus `METHOD_COROT = 1`; only `globalizeStiff` differs (`SolidTransformation.h:103-115`) | element `setParameter` exists; **no `corotTangent` token** |
| Mortar contact | `contact … -mortar -geomtan` | `m->geomTan`; choke point `LadrunoContactDomain::setMortarGeomTangent(tag, on)` (`LadrunoContactDomain.cpp:581`), which already handles `on = false` | **not reachable**: contacts are not `parameter` targets |

**The key enabler:** the vanilla command `setParameter -val v -ele <tags> <name>` already reaches every material of an element through `forwardToMaterials` (e.g. `LadrunoBrick.cpp:4457`). So the material flags need only a new token in each material's `setParameter`/`updateParameter`, with no new command.

## 3. Proposed API

### 3.1 Tokens

| Object | Token (proposal) | Values |
|---|---|---|
| LadrunoSANISAND | `dualTangent` | 1 exact / 0 the constructor's TanType |
| LadrunoRCConcrete | `dualTangent` | 1 dual / 0 the constructor's fallback (secant, or numerical if built so) |
| LadrunoHS | `cornerSens` | 1 dual / 0 fd |
| LadrunoBrick, BezierTet10, LadrunoUP | `corotTangent` | 1 consistent / 0 v2.0; refused unless `-geom corot` |
| Mortar contact | new command `contactTangent $tag geomtan\|gram` (Tcl + `ops.contactTangent`), through `setMortarGeomTangent` | — |

Tcl usage (openseespy is the same through `ops.setParameter`):

```tcl
setParameter -val 0 -eleRange 1 5000 dualTangent      ;# all SANISAND/RC points of those elements -> robust
setParameter -val 0 -ele 12 13 corotTangent          ;# element-level
contactTangent 1 gram
```

**Owner decision D-A:** keep per-feature tokens, or add one umbrella token, e.g. `exactTangent` (1 exact / 0 robust), that every object in scope interprets. The umbrella makes the fallback recipe one line; per-feature tokens stay explicit. Recommendation: **both**. The umbrella is a thin alias that forwards to the per-feature switch.

### 3.2 Semantics

- **When it takes effect:** at the next tangent formation. It is safe at any point: after a failed `analyze` (OpenSees has reverted to the last commit) or between steps.
- **Refusals:** the same validations as the parser, failing loudly with the token named. Examples: SANISAND `dualTangent` under IntScheme 129 or with `-implex`; `corotTangent` without `-geom corot`; RC `dualTangent` on a material built `-secant` with no dual support compiled in. The refusal goes through the material's return code. Note #1204: `OPS_Parameter` ignores `addComponent` failures. `setParameter` takes a different code path (`OPS_setParameter`, `OpenSeesParameterCommands.cpp:574`), so verify that it propagates a refusal. If not, fix it inside this WP, because a refused switch must not look accepted.
- **Persistence:** the runtime value must survive `sendSelf`/`recvSelf`. SANISAND (`LWIRE_DUAL`), corot (the method id) and mortar (v6 slot) already carry it. RC needs its `tanMode` on the wire; check before assuming.
- **Reporting:** each object answers a response with its current mode, e.g. `eleResponse $e material 1 tangentMode`, so a script or test can read it back.
- **DDM interplay (important):** a DDM sensitivity solve uses the converged tangent, and is exact only if that tangent is consistent. While a robust (non-consistent) tangent is active under `sensitivityAlgorithm` / `computeSensitivities`, the sensitivities of that step are wrong. Proposal: warn once per process when a switch to robust happens with sensitivities active, and document that the recipe must restore exact before the step commits. **Owner decision D-B:** warn, or refuse.

### 3.3 The fallback recipe

The deliverable is a documented recipe plus a small helper, not an engine-level automatic mode.

- Tcl proc and Python function: `analyze_with_tangent_fallback(nsteps, dt, targets, robust=0, exact=1, maxRetry=1, cutback=None)`.
  - Per step: `analyze 1`. On failure: switch the targets to robust, retry. If `cutback` is given, retry with substeps.
  - On success, switch back to exact. It counts the fallbacks and returns them.
- Lives in the fork's guide plus a tested helper file (`Ladruno_scripts/` or `tests/_testbed/`).

**Owner decision D-C (phase 2, not in this WP):** an engine-level automatic mode. One option is an algorithm wrapper `algorithm LadrunoTangentFallback Newton …` that flips a domain-wide flag on a failed solve. That touches the solution-algorithm layer (vanilla interfaces), so it should wait until the script recipe has shown value on real models.

## 4. Gates

1. **Toggle no-op:** off → on → off between two steps, with no step in between, leaves the run bit-identical to never toggling, for every object.
2. **Start equivalence:** a run built with the option on equals a run built off and switched on before step 1, bit for bit.
3. **Mid-run switch:** switching at step k gives the same converged response as a pure run, within the solver tolerance. Curves are compared like-for-like.
4. **Fallback demo:** decks where the exact tangent fails a step and the robust one passes, and the reverse. Candidates: the harness decks of research 07 (SANISAND cube_cyc at strict TolR fails near step 48 in several modes), the corot brick decks, the mortar clip-event stall (WP-270 m1, #1197). Report fallbacks, total iterations and wall time against pure exact and pure robust.
5. **Persistence:** a database round trip carries the runtime value, for every object, with a vacuity guard (exact and robust tangents differ at the saved state).
6. **Refusals:** each refusal is named and leaves the mode unchanged. Also check that the `setParameter` command surfaces it (see #1204).
7. **DDM:** the warning (or refusal, per D-B) fires when robust is active with sensitivities.
8. **Default paths:** byte-identical when no switch is used. Existing baselines: SANISAND WP-127/129/130, corot and mortar digests, Concrete3D replays.

## 5. Scope and size

**Files:**
- `LadrunoSANISAND.cpp`, `LadrunoRCConcrete.{h,cpp}` (new `setParameter`/`updateParameter`, wire check), `LadrunoHS.cpp`;
- `LadrunoBrick.cpp`, `BezierTet10.cpp`, `LadrunoUP.cpp`, plus a small toggle in `SolidTransformationCorot`, or swapping the method id with care for serialization;
- `LadrunoContactDomain`, plus a new command in the interpreter (`OpenSeesOutputCommands.cpp` is vanilla and already fork-touched: `// Ladruno` marker and a vanilla fragment);
- the helper, the guide section and tests.

**Size:** one WP, medium; comparable to WP-270's plumbing, without new numerics.

**Out of scope:**
- new tangents;
- the performance work (WP-273);
- the engine-level automatic mode (D-C);
- making any dual tangent the default (a separate owner decision).

## 6. Risks

- **Switching state that is not the tangent.** HS's `d22Slope_` feeds the σ₃₃ condensation Newton; SANISAND's dual pass sets `mLadrunoDualValid` and `mLadrunoDualCapped`. Check that a switch never leaves a stale flag. The next `integrate()` recomputes them, but a tangent requested before the next update must not read a stale one.
- **Parameter plumbing traps:**
  - `Parameter` objects keep component lists, so a second `setParameter` on the same name must not double-register;
  - LadrunoUP's `paramMask_` from WP-271 must not be confused with a switch token;
  - the integer value travels as a double.
- **Thread safety (WP-258):** a mode flag is per-object state. No static or shared state may be added.
- **Element-level corot switch:** the method id is serialised. Swapping it mid-run must not break `recvSelf`, the UP sanitizer or `isCorot()` callers. WP-269's review confirmed that every consumer uses `isCorot()`.

## 7. Owner decisions

- **D-A:** per-feature tokens only, or per-feature plus an umbrella `exactTangent`?
- **D-B:** robust tangent with sensitivities active: warn or refuse?
- **D-C:** engine-level automatic fallback, now or after the recipe has been used on real models? Recommendation: after.
- **Scope:** include NTS-segment `-geomtan` (ADR-39 B3) in `contactTangent`, or mortar only?

## 8. As built (worker, 2026-11-30)

Owner decisions applied: D-A both (per-feature tokens + `exactTangent`), D-B REFUSE (revised from "warn" on 2026-11-30 after review 08 §5), D-C later, NTS segment `-geomtan` in scope (scope correction of 2026-11-30).

- **§3.1 tokens:** as proposed. SANISAND id 27401, RC id 1 (new `setParameter`/`updateParameter`), HS id 14, elements 27411 (switch) / 27412 (refuse by name). Corot: a one-line inline `SolidTransformationCorot::setConsistentTangent` (the method id follows the flag, the frame state is kept); no transformation rebuild. LadrunoUP rebuilds `QrotBlk_` at the current frame for the new mode.
- **§3.2 refusals:** `OPS_setParameter` did NOT propagate a refusal (it discarded every `updateParameter` result through `ElementStateParameter::setDomain`), and the classic-Tcl `setParameter` is a separate implementation with the same hole. For the WP-274 tokens only (owner, 2026-11-30), both now fail on a refusal and on a token no element claims, and a token without a selector reaches every element (`SRC/interpreter/LadrunoTangentSwitch.h`). Every other name keeps the vanilla path verbatim; the general fix is #1204's follow-up (strict everywhere, "not recognised" silent vs "recognised but refused" an error, plus an escape). Switching to 0 is always accepted; the umbrella skips objects where it has nothing to switch.
- **§3.2 persistence:** SANISAND (`LWIRE_DUAL`), HS (wire field 77), corot (method id), mortar (v6 slot), NTS (`consistentNormal` slot) already carried the runtime value. RC carried `tanMode` but not the robust mode to return to: `RC_SCHEMA_VERSION` 9 -> 10 adds `tanModeRobust`.
- **§3.2 stale state:** no flag is reset by the runtime switch (SANISAND's `setLadrunoDualTangent` resets would break the toggle no-op); see quirk `WP-274-runtime-switch-and-mode-dependent-caches`.
- **§3.2 DDM:** objects cannot know sensitivities are on (quirk `WP-274-objects-cannot-see-the-ddm-key`); the commands refuse a switch to robust while they are (D-B = refuse), switching to exact stays allowed, and the recipe raises `TangentFallbackError(refused=True)` instead of falling back. `sensitivityAlgorithm` is not hooked (a model already robust then runs DDM on it, as before).
- **Gate 4 rollback check (review 08 §5):** `test_failed_step_rollback_leaks_no_trial_state`: step k taken as (forced fail → switch → retry) and as (switch → run) is bit-identical in the committed state and the object probes (SANISAND stress/state/dual flags, RC crack state/damage/stress per GP, HS regime, mortar penetration, NTS contact force, corot element tangent); the attempt counters (SANISAND substep census, dual attempt counters) grow by design.
- **Contacts:** `contactTangent $tag [geomtan|exact|1|gram|frozen|robust|0]` writes the record and the live adapters (quirk `WP-274-contact-adapters-hold-their-own-flags`). `exactTangent` cannot reach contacts (adapters are not domain elements); the recipe takes `("contact", tag)` targets.
- **§3.3 recipe:** `Ladruno_scripts/tangent_fallback.{py,tcl}`; guide `Ladruno_implementation/runtime_tangent_switch_guide.md`.
- **Not touched** (WP-273 #1206): `LadrunoDual.h`, the corot / mortar / SANISAND kernels and glue, `LadrunoContactFE.cpp`. `LadrunoContactFE.h` gains four inline accessors/setters only.
- **Out-of-family review of #1207 ("merge after fixes", 2026-11-30):** M1/M2 cut-back sub-steps one `analyze` at a time, remainder-only retries, `committed` in the error, mock + engine tests; M3a the four tokens refused on the `parameter`/`addToParameter` route; M3b "integrator + a domain parameter" counts as DDM-capable (the `computeGradients` route); M4 no demonstrated exact-fails/robust-rescues deck, said plainly in the guide; M5 OpenSeesSP: tokens via the vanilla `ElementStateParameter` transport (refusals not surfaced), `contactTangent` refused, deck `tests/_testbed/wp274_sp_deck.tcl`; m1 `material k token` without a selector in DL; m2 empty/missing `-ele` refused; m3 partial switch undone on a refused fallback, structured Tcl errors; m4 RC condensed-view stress-path note; m5 schema 10 note + exact→robust round trip; m6 classic-Tcl transient D-B deck; numeric `contactTangent`.
- **Scope change (owner, 2026-11-30): OpenSeesSP unsupported, OpenSeesMP supported.** SP: the tokens and `contactTangent` are refused by name (the M5 ElementStateParameter routing removed). MP: the switch is per rank, refusals are per rank (the engine reduces nothing), `analyze`'s code and iteration counts are identical across ranks under Mumps, and the recipe (Python + Tcl) reduces every decision across ranks with send/recv/Bcast. `tests/test_wp274_mp.py` runs both with `mpiexec -n 2` (passes on `047cab670`).
