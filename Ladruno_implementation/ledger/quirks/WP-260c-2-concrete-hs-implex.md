---
wp: WP-260c
title: "A lazy material tangent must survive commitState, and cannot serve a view that reads its own tangent"
date: 2026-12-08
---
### A lazy (on-demand) material tangent: DisplacementControl asks for it AFTER commitState, condensed views read it INSIDE the trial

Found making `LadrunoConcrete3D`'s tangent lazy (WP-260c2). Four traps for any material that defers its tangent
to `getTangent()` (Contract #1a), and one for any material that defers work to `commitState()`:

#### The cache must outlive commitState

`DisplacementControl::newStep` (and every integrator that forms the tangent at the step start) calls `formTangent`
right after `Domain::commit()`, BEFORE any new trial. A tangent cache that reads the committed state (or is dropped at
commit) then returns the next step's tangent from the wrong data. Keep the cache self-contained by value (a copy of
everything the tangent reads, including the pre-commit "committed" state the trial integrated from) and reset it only
on a new trial or a revert. `revertToLastCommit`/`revertToStart` set the elastic tangent eagerly, so they validate it.

#### A view that reads its own tangent in the trial stays eager

The plane-stress / plate-fibre σ22 = 0 Newton (`setTrialStrain`) reads `Dtan6[2][2]` between kernel calls, and the
confined beam fibre's lateral Newton reads the condensed tangent: deferring it there buys nothing and changes the
iteration. Lazy only where the trial never reads the tangent.

#### A trial-time refusal on the tangent forbids a lazy tangent

`LadrunoHS::integrate3D` refuses the trial when any tangent entry is non-finite. `NDMaterial::getTangent()` has no
refusal channel (it returns a `Matrix&`), so a lazy HS tangent would move that refusal nowhere — not G-BYTE without an
`NDMaterial.h` change. Check a material for `isfinite(Dtan...)` before making its tangent lazy.

#### Classic `OpenSees.exe` writes Tcl `puts` to stderr

A harness that parses `ndTest` output from `OpenSees.exe` must read `stdout + stderr`; stdout is empty.

#### A commit-time refusal aborts the analysis: never move a trial refusal to commitState

`Domain::commit()` (`SRC/domain/domain/Domain.cpp`, the WP-99 `ladrunoPendingCommitRefusals()` block) does not cut
the step when a material declares a commit refusal: nodes and the sibling integration points have already committed,
so it reports the commit INCONSISTENT and returns -1, and the analysis aborts. "The material reverts and the committed
state stays clean" holds for that material only. WP-260c2 first deferred the IMPL-EX implicit return map to
`commitState` (`-implexCommit`, and #1231's "refuse a failed companion return at commit"); both turned a recoverable
trial refusal (the integrator cuts the step) into an abort, and both were dropped (owner, 2026-12-09). A refusal that
must stay recoverable belongs in `setTrialStrain`.
