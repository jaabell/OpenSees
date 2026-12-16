---
wp: WP-296
title: "Element activation: upstream's elementActivate/elementDeactivate were never registered; an inactive element is still updated and committed, so a newborn element is not strain-free"
pr: "#1286"
date: 2026-12-11
status: "documented (ADR-296 D4; strain-free birth is an open question)"
---
### An element switched on mid-analysis is born strained (and inactive nonlinear elements accumulate history)
- **Bites:** accumulated (incremental) staged construction with `ladrunoActivate`: a layer
  switched on after the layer below has deformed sees that deformation as strain at birth;
  an inactive element with a path-dependent material keeps updating and committing its
  material from the node displacements while it is off.
- **Why:** upstream's activation (José Abell: `Element::activate/deactivate`, the
  `FE_Element` `isActive()` gates, `Domain::activateElements`) only removes the element from
  ASSEMBLY. `Domain::update` and `Domain::commit` still visit every element. The upstream
  classic-Tcl procs `elementActivate` / `elementDeactivate` (`SRC/tcl/commands.cpp`) are
  defined and declared but never passed to `Tcl_CreateCommand`, so before WP-296 no
  interpreter could switch an element at all; openseespy had no binding.
- **Do:** for linear stage-by-stage questions (wobble under the nozzle, modes of the partial
  print) run each stage as a total analysis: `ladrunoActivate on ...`, `reset`, `analyze`
  (exact against a fresh model: WP-296 gate G1). For accumulated nonlinear staging, give the
  newborn region a `StagedStrain` / `InitDefGrad` material or wait for the strain-free-birth
  follow-up (ADR-296 §7). Mask inactive elements in post-processing with
  `ladrunoActivate status <tag>`: recorders still report them.
- **Also:** a nodal `mass` on an orphan node (all its elements inactive) gives a spurious mode
  w^2 = k_stamp / m; explicit integrators see a zero-mass orphan DOF. Keep nodal masses off
  unborn nodes; explicit dynamics with orphans is not supported.
