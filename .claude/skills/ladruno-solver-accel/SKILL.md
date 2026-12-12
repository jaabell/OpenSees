---
name: ladruno-solver-accel
description: >
  Run and implement the Ladruno Solver & Wave Acceleration program (WP-260): profile-first
  speedups across implicit and explicit nonlinear mechanics, material return mapping, global
  SOE assembly and solve (PARDISO / MUMPS), explicit wave engines, and modern integrators. Use
  when the user runs "/ladruno-solver-accel <wp>" (260-w0, 260a, 260b, 260c1, 260d, 260e…) or asks
  to start, continue, orchestrate, review, benchmark or unblock a WP-260 work package; and before
  touching the profiler harness (Ladruno_scripts/wp260_profiles/), a D1 deck, factor reuse,
  `Linear -factorOnce`, PARDISO iparm settings, explicit-wave integrators, or the plan §0.5 pick
  rule. Holds the roles, the roster, the orchestrator loop, the worker rules and the stop rules.
---

# `/ladruno-solver-accel <wp>` — run one WP-260 work package

**Authority:** the ADR
[`260_ladruno_solver_acceleration_adr.md`](../../../Ladruno_implementation/260_ladruno_solver_acceleration_adr.md)
and the plan
[`_wp260_orchestration_plan.md`](../../../Ladruno_implementation/_wp260_orchestration_plan.md).
This skill is the operating layer. When the skill and the ADR disagree, the ADR wins; fix the
skill in the same PR. When the ADR and a prior measured ADR (67, 68, 75, 77) disagree, the prior
ADR wins until the owner decides otherwise (ADR §2.3).

**Roles (owner decision, 2026-12-04; ADR §7 revision).**
- **Orchestrator:** the Claude session that runs `/ladruno-solver-accel <wp>`. It plans,
  dispatches, verifies, reviews in-family and records. It does not edit a worker's files while
  that worker runs.
- **Worker:** a Claude agent dispatched with a brief from
  [references/wp-briefs.md](references/wp-briefs.md). It implements one WP in its own worktree
  under the worker rules below.
- **Critic:** Gemini / Antigravity, out of family, at ready-flip. It loads
  `.agents/skills/ladruno-solver-accel-critic/SKILL.md` and reviews against
  [references/review-protocol.md](references/review-protocol.md). It never pushes to a WP branch.
- **Owner:** picks packages, opens measurement windows, decides D-items, merges.

**Where things live.**
- **Live state: GitHub only.** Program issue #1156, pinned board #937, each WP's draft PR and
  its `### Handoff` comments.
- **Focus desk:** the gitAPE Habitat `Documents/gitAPE/ladruno-solver-accel/` (remote
  `git-ape:nmorabowen/ladruno-solver-accel.git`): plan notes, per-WP research, measurement
  scratch, host-load logs, review drafts and every prompt sent to an agent. Never fork code and
  never live state.
- **Host details stay off GitHub.** Process names, command lines and load breakdowns of the
  measurement host go to the Habitat's `measurements/`, not to a PR comment.

Quirks: "`HHTGeneralizedExplicit`) add `C` to the LHS tangent", "PARDISO `iparm[27]=1` requires `float*` buffers", "`TRBDF2` uses different effective-stiffness weights on its two legs", "An MKL symbol newer than esmeralda's oneMKL 2024.2 compiles on Windows and breaks the Linux PARDISO build", "Threaded MKL PARDISO is NOT byte-reproducible run-to-run", "A held-load augmentation loop that re-enters `Domain::commit()` SILENTLY corrupts the recorder stream".

---

## Roster — set `model` and `effort` on every Agent call

| Role | `model` · `effort` | WPs |
|---|---|---|
| Orchestrator (this session's own setting) | the session's model · high; max when adjudicating a critic report or a pick | all |
| Fork C++ worker (solver, SOE, integrators, elements) | opus · high | 260a, 260c1, 260d, 260e, picked packages |
| Profiler and harness worker (Python, decks, summarizer) | sonnet · medium | 260-w0 follow-ups, measurement scripts |
| In-family review | the orchestrator itself, at every `### Review request` | every WP |
| Out-of-family critic | Gemini / Antigravity, prompt written by the orchestrator, relayed by the owner | every WP, at ready-flip |
| Read-only sweeps | the `Explore` agent, "very thorough" | any |

This skill is the instruction that authorizes `effort` (the Agent tool sets it only when
instructions ask). If the Agent tool does not expose `effort`, write "effort: harness default" in
the handoff.

## Orchestrator loop

### 1. Boot (at most 8 tool calls)
1. Read board #937 and program issue #1156 (`gh issue view 1156 --repo nmorabowen/OpenSees --comments`).
2. Find the WP's PR (`gh pr list --repo nmorabowen/OpenSees --search "WP-260 in:title"`) and read
   its last `### Handoff`.
3. Read the Habitat's `APE/attention.md` (top rung first).
4. **Is the WP picked?** Only `260-w0` and the packages the owner picked from its ranking may
   start (plan §0.5: phase share ≥ 10 %, projected whole-run gain ≥ 1.10×, top 2–3 at a time).
   No pick link on #1156 → stop.
5. **Is it blocked?** Check the WP's **Blocked by** line in
   [references/wp-briefs.md](references/wp-briefs.md). An open PR (#1147/#1153/#1154) or an
   owner decision → post a handoff and stop.

### 2. Dispatch
1. `git fetch origin ladruno`; cut the worktree and branch:
   `git worktree add .claude/worktrees/wp260<x> -b wp/260<x>-<slug> origin/ladruno`.
   A WP that already has a branch continues on it (for `260-w0`: `wp/260w0-phase0-profiles`).
2. Open a **draft PR** on day one (`--base ladruno`, label `in-flight`), if none exists.
3. Spawn the worker with the brief copied from `wp-briefs.md`, the roster's `model` and `effort`,
   the worktree path, and the worker rules below. Save the brief as sent in the Habitat's
   `prompts/<yyyy-mm-dd>-<agent>-<topic>.md`.
4. Never two `build.bat` runs at once on this host. Never a timed run while anything else runs.

### 3. Verify and review (in-family)
When the worker posts a `### Review request`:
1. Review **at the requested SHA**; a later push needs a new request.
2. Re-run the claims from a clean `git archive <sha>`: the tests, one mutation, and any
   byte-for-byte reproduction (`cmp`). Check every evidence-table row
   ([review-protocol.md](references/review-protocol.md) §0–§3).
3. Reproduce one headline claim independently (one MD5 pair or one interleaved timing).
4. Draft the review in the Habitat's `reviews/<pr>-<sha9>-claude.md`; post it on the PR as one
   comment with numbered findings (`important` / `nit`) and a verdict (`ready`,
   `changes needed`, `stop — ADR amendment needed`). Post only on the owner's go-ahead.

### 4. Critic at ready-flip (out-of-family)
1. When the in-family verdict is `ready`, write the critic prompt (PR, head SHA, what to attack)
   in the Habitat's `prompts/`; the owner relays it to Gemini.
2. Gemini posts `### Critic review — 260<x> — <sha> — Gemini` on the PR. Every finding gets an
   answer by number (`fixed in <sha>` / `declined: <rationale>`) before ready-flip.
3. A family-level PR (owner decision D7) also gets the owner-run ADR-87 D4 review:
   `Ladruno_implementation/reviews/handoff_260<x>.md`, verdict in
   `Ladruno_implementation/reviews/adr260<x>_verdict.md`.

### 5. Record and merge
1. Post a `### Handoff` on the PR (`Ladruno_internal/ISSUES.md` §3) and refresh the WP's row on
   board #937: read-then-write, LF endings, other agents' rows left alone; delete the row when the
   PR merges.
2. Flip to ready only when the warrant package is green, Zone-A is green, the in-family verdict
   is `ready` and the critic's findings are answered.
3. **The owner merges** (`--merge` for WP PRs, squash for small fixes; never `--auto` or
   `--admin`), unless the owner delegates merges for WP-260 on #1156. After a merge, check
   `gh api repos/nmorabowen/OpenSees/compare/ladruno...<merge-sha> --jq .status` is `identical`
   or `behind`.
4. Post the measured whole-run gain on the D1 decks to #1156 so the menu is re-ranked before the
   next pick (plan §0.5 rule 5).

## Worker rules

### Implement (disjoint WPs)
- Copy the WP's brief from [references/wp-briefs.md](references/wp-briefs.md); edit only its
  **Owned Files**. Anything else needs an amendment the owner accepts on #1156 first.
- Live de-duplication: never re-implement `WP-253` (#1147), `WP-258` (#1153) or `WP-259` (#1154),
  and never edit a file they edit while they are open (ADR §2.2).
- Mark every upstream edit with `// Ladruno ...`; write per-WP ledger fragments under
  `Ladruno_implementation/ledger/{implementations,vanilla,quirks}/WP-260<x>-<slug>.md` (never edit
  `LEDGER_*.md`).
- New fork classes or commands: complete every registration in
  [references/fork-checklist.md](references/fork-checklist.md).

### Build and verify (one build at a time on this host)
1. **Static gates first:** the exact list in [fork-checklist.md §1](references/fork-checklist.md),
   the same commands `ladruno.yml` runs on drafts. Do not glob `ci/check_*.py`: some need
   arguments.
2. **MKL edits** (`SRC/system_of_eqn/linearSOE/pardiso/`, `_PARDISO` / `_LADRUNO_MKL_FEAST`
   blocks, `mkl_rci.h`): every routine, macro and `iparm` value must exist in oneMKL 2024.2.2
   (esmeralda). Prove it with `ci/check_mkl_compat.py` (fork-checklist §1b); a local 2025.1 build
   is not evidence.
3. **5-target build:**
   `cmd.exe /c "cd /d <worktree> && call Ladruno_scripts\setup_env.bat && Ladruno_scripts\build.bat"`.
   Confirm `ladrunoBuild` matches the commit SHA on both `dist\bin\OpenSees.exe` and
   `dist\bin\opensees.pyd`.
4. **ADR-68 gates and profiler numbers:** targeted `G-BYTE` / `G-EQUIV` / `G-OPT` tests
   (`pytest -m zone_a`); anything inside the WP-132 `-deterministic` block re-proves CNR bit
   identity. Profile before and after against `origin/ladruno` on the D1 decks the WP was picked
   on (1-thread `-deep` for phase shares, production threads for wall time, 3 interleaved runs,
   median). Report the phase speedup `s` and the whole-run gain; never claim an unmeasured
   speedup.
5. **Timed runs need a quiet host:** the `--max-load 10.0` pre-flight and per-record gates are
   owner decision D8; never raise them. A pre-flight abort stops the run; report it and wait for
   the owner.

### Hand back
Post a `### Review request — 260<x> — <sha>` with its evidence table
([review-protocol.md](references/review-protocol.md) §1). A claim without an artifact counts as
not made.

## Stop rules
Stop and post a `### Handoff` when:
- a gate or benchmark reveals a contract conflict that needs an ADR update;
- the WP would reopen something a prior ADR closed (ADR §2.3);
- an owner decision (a `D`-item on #1156 or `human-gate`) is reached, including a measurement window;
- a WP is ready for the critic or for the owner's merge.
