---
wp: WP-274
title: "A material or element cannot tell that DDM sensitivities are on: the SensitivityKey lives on the integrator"
pr: "#1207"
date: 2026-11-30
status: "open"
---
### A per-object "refuse a robust tangent under DDM" cannot be written inside the object

- **Bites:** anyone who wants an object to react to `sensitivityAlgorithm` (a refusal, a warning,
  a different tangent while sensitivities are computed).
- **Why:** `sensitivityAlgorithm` sets `Integrator::SensitivityKey` (`activateSensitivityKey()`);
  no `DomainComponent` holds a pointer to the integrator. `activateParameter(id)` reaches only the
  parameter's OWN target, but the DDM solve `K du/dθ = -∂R/∂θ` uses the converged tangent of EVERY
  object, so an object that is not a parameter target is still in the sensitivity — and never told.
  And the key is not even necessary: `computeGradients` runs DDM on an integrator whose key was
  never set.
- **What WP-274 does (D-B = REFUSE, owner 2026-11-30, revised from "warn" after review 08 §5):**
  the commands decide (`setParameter` DL and classic Tcl for the WP-274 tokens, `contactTangent`):
  `ladruno_tangent_switch::refuseRobustUnderDDM` refuses any switch to robust (value 0), by name
  and before any object is touched, when the domain is DDM-capable:
  - an integrator's SensitivityKey is set (`OPS_GetStaticIntegrator()` /
    `OPS_GetTransientIntegrator()`, `activateSensitivity()`), or
  - an integrator exists AND `Domain::getNumParameters() > 0` (review of #1207, M3b: the
    `computeGradients` route). Conservative: a `parameter` kept for `updateParameter` only also
    blocks the switch; the refusal says to remove it.

  A switch to exact is allowed. The fallback recipe then cannot fall back: a failed step raises
  `TangentFallbackError(refused=True)`.
- **The `parameter` route is closed** (review of #1207, M3a): `parameter` / `addToParameter` +
  `updateParameter` would switch with no DDM check and discard refusals. The four tokens are
  refused at registration: DL `OPS_Parameter` / `OPS_addToParameter`
  (`refuseParameterRoute`), classic Tcl `TclParameterCommands.cpp`.
- **The gaps, by design:** a model whose objects are robust when DDM starts (built robust —
  every default is the robust tangent — or switched before) runs DDM on the robust tangent, as it
  always could; `sensitivityAlgorithm` / `computeGradients` are not hooked (refusing them for any
  robust object would refuse every existing DDM deck built with defaults, and a switched object is
  indistinguishable from a default one). The DL interpreter keeps the previous integrator after an
  analysis-type change (`OpenSeesCommands.cpp`, the static integrator survives `analysis
  Transient`), so a finished DDM stage can keep refusing until `wipe` / `wipeAnalysis`.
