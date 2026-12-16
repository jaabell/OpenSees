#!/usr/bin/env python3
"""Quirk-pattern gate (WP-115). Dependency-free.

Turns LEDGER_quirks entries that name a greppable pattern into checks, so a
known trap fails CI instead of relying on someone re-reading the ledger.
rayleigh/wipe scan only fork-authored sources (files carrying the
LADRUNO-HEADER-START stamp); vanilla code is out of scope (vanilla-footprint rule).

Rules are named by SLUG (WP-162), registered once in RULES at the bottom of this
file; the old L-numbers are accepted by --only as deprecated aliases for one
release. A new rule takes a new slug, never "the next free number": two PRs
both took L9 once, and their self-tests merged silently into one file.

The scanner is a small C++ tokenizer, not a line grep: comments, string
literals and `#if 0` blocks are blanked first; functions are found by brace
matching (so inline class methods and indented headers resolve correctly);
statements are split on `;` (so multi-line statements and one-line `if (...)`
bodies are seen whole).

  rayleigh  L1 The Rayleigh force (getRayleighDampingForces(), or a variable
                bound to it) is accumulated into a buffer that is not a
                function-local vector SEEDED BEFORE the first Rayleigh call in
                that function. betaK Rayleigh re-enters getTangentStiff(),
                which may refill a shared buffer and silently drop inertia and
                -Q; a snapshot taken after the call is too late.
                LEDGER_quirks: "MUST snapshot the shared static `resid`" (#562).
                Non-local = class/file static, member, `this->X`, a pointer
                target (`*p`, `p->`), or a local REFERENCE alias (`Vector &r`).
                Also catches `P = P + R`.
                Waive one statement (comment anywhere in its line span, or on
                the line above it):
                    // ladruno-lint: rayleigh-ok <reason>

  wipe      L2 A process-wide singleton (`static X &instance(...)`) whose state
                is not reset on `wipe`. Reset = `X::instance().reset*(...)`
                called directly in a wipe hook -- Domain::clearAll,
                PartitionedDomain::clearAll, or a free OPS_clearAll* function --
                or in a FREE function that a wipe hook calls.
                LEDGER_quirks: "`wipe()` does NOT recreate the Domain".
                Waive at the declaration (same line or up to two lines above):
                    // ladruno-lint: wipe-ok <reason>

  commit    L4 A fork element's `commitState()` that neither chains to
                `Element::commitState()` (or to a parent's `X::commitState()`)
                nor overrides `setRayleighDampingFactors`. The base commit is
                the ONLY place Kc -- the committed stiffness behind betaKc
                Rayleigh damping -- is refreshed; skipping it freezes Kc at the
                initial stiffness, so betaKc silently behaves like betaK0
                (LadrunoIMKBeam, fixed WP-118 #853). A class that overrides
                setRayleighDampingFactors never allocates Kc and is exempt.
                Waive at the function header (or the line above it):
                    // ladruno-lint: commit-ok <reason>

  double-load  L5 An element's `getResistingForceIncInertia()` that calls
                `getResistingForce()` -- which already subtracts the element
                load vector -- and then subtracts the SAME vector again. That
                vector holds the UniformExcitation inertia load -M*R*a_g, so
                ground motion was applied twice (vanilla ElasticBeam2d and
                ElasticTimoshenkoBeam2d/3d, fixed WP-119 #854). Unlike L1/L2/L4
                this scans EVERY element file, vanilla included: the incident
                was in vanilla code, and a rule scoped to fork files could not
                have caught it. Waive the second subtraction (its line or the
                line above):
                    // ladruno-lint: double-ok <reason>

  ground-sign  L6 The sign of the ground-motion inertia load. An element's
                `addInertiaLoadToUnbalance()` accumulates +-M*R*a_g into its load
                vector, and `getResistingForce()` (else IncInertia) adds or
                subtracts that vector; the residual must GAIN +M*R*a_g, so the
                two signs must multiply to +1 (the convention: Q += -M*R*a_g,
                P -= Q). BezierTri6/BezierTet10 wrote +M*R*a_g and subtracted it,
                shaking the mesh the wrong way (fixed WP-117 #852). Scans every
                element file, vanilla included (like L5); an element whose
                signs cannot be read (a variable factor, an unusual form) is
                skipped, never guessed. Waive the accumulation statement:
                    // ladruno-lint: sign-ok <reason>

  sequence  L7 Arithmetic (+ - *) combining TWO or more calls to element accessors
                that return references into element storage -- getResistingForce*,
                getRayleighDampingForces, get*Force*, getTangentStiff,
                getInitialStiff, getMass, getDamp -- in ONE statement. C++ leaves the
                call order unspecified and each call may overwrite the storage an
                earlier reference points at (the plane elements return the same P
                from both residual accessors; LadrunoBrick's GRFII refills the resid
                getResistingForce returns). Vanilla Element::getResponse
                `inertialForce` was exactly `GRFII() - damping() - resisting()`:
                EXACTLY 0.0 on GCC, right on MSVC (WP-124 C15, a2004e0a7). Scans
                every SRC file, vanilla included. Fix: copy the first result into an
                owned Vector, then apply the others in separate statements. Calls
                that are separate function ARGUMENTS (a top-level comma between
                them) are not flagged. Waive the statement (its lines or the line
                above):
                    // ladruno-lint: sequence-ok <reason>

  dead-decl  L9 A declaration that is the WHOLE unbraced body of an if / else / for /
                while and SHADOWS a parameter or local declared earlier in the same
                function (`Vector r(6); if (p > small) Vector r = dev / p;`). The new
                variable dies at the `;`, so the outer one keeps its old value. (An
                unshadowed one is left alone: vanilla Domain::initialize declares
                `Matrix initM(ele->getInitialStiff())` as a loop body on purpose.) Vanilla ManzariDafalias::ForwardEuler
                (IntScheme 5) had exactly this: its `r` stayed zero and every (n:r)
                term of the plastic multiplier vanished (WP-158; upstream has it
                too). Scans every SRC file, vanilla included. Waive the statement
                (its lines or the line above):
                    // ladruno-lint: decl-ok <reason>

  pointers  L3 Every `Quirks: "..."` pointer in .claude/skills/*/SKILL.md (and
                .agents/skills/*/SKILL.md, WP-260) must
                still match text in LEDGER_quirks.md.

  ci-coverage  L8 A `zone_a` test file that BRANCHES on the platform
                (`sys.platform`, `os.name`, `platform.system()` compared to a
                platform name, or `sys.platform.startswith(...)`) must say where
                its platform-specific part actually runs. PR CI (Zone-A) is
                Ubuntu, so a win32-only skip is silently never run there; the
                self-hosted Windows nightly was cancelled on every scheduled run
                2026-06-20..09-27 with zero runners registered, so 9 such files
                had NO CI for three months (WP-143, found by WP-136).
                A ternary (`"x.exe" if os.name == "nt" else "x"`) only selects a
                value and is ignored. Declare, anywhere in the file:
                    # ci-coverage: <kind> <reason>
                kind = local-only (the platform leg runs only on a developer's
                machine), partial (runs everywhere, a stricter leg only on one
                platform), portable (the branch changes nothing tested),
                nightly-windows or pr-windows (a CI job that BUILDS and runs it).
                An annotation on a file with no platform branch is stale.
                `--list-waivers` prints every annotation: the local-only list is
                the gap inventory.

  revert    L10 A fork-stamped integrator that defines newStep() or update(),
                owns Vector* members, and inherits IncrementalIntegrator's
                NO-OP revertToLastStep() (no class on its chain up to the
                integrator base declares one). On a failed step the analysis
                reverts the Domain and calls revertToLastStep(); the no-op
                leaves the integrator's own march state advanced, so the retry
                starts from state that was never committed
                (LadrunoDynamicRelaxation, fixed WP-153 #899).
                LEDGER_quirks: "inherits a NO-OP". Waive at the class
                declaration in the header (its line or the two above):
                    // ladruno-lint: revert-ok <reason>

  unknown-token  (no alias; WP-167) A fork parser that lets an unknown token
                through: a comment saying unknown tokens/options are ignored or
                skipped, or an option ladder (two or more string compares) that
                is the LAST statement of a token loop and has no final `else`, so
                an unmatched token falls off the ladder without a word.
                LadrunoRCConcrete did exactly this ("unknown tokens are ignored
                (forward-compat)") and silently dropped apeGmsh's -crackedNu and
                -betaC. Fork parsers fail closed: declare the accepted options
                (SRC/material/LadrunoOptSpec.h) and refuse any other token,
                naming it. Parsers that predate the rule are listed in
                UNKNOWN_TOKEN_LEGACY, a ratchet that only shrinks. Waive (the
                statement's lines or the line above):
                    // ladruno-lint: unknown-ok <reason>

  floating-runner  (no alias; WP-225) A fork workflow
                (`.github/workflows/ladruno*.yml`) that names a floating runner
                image (`ubuntu-latest`, `windows-latest`, `macos-latest`). The
                label moves without a commit: on 2026-11-06 `ubuntu-latest`
                became ubuntu-26.04 with GCC 15.2 and Zone A failed 16
                bit-exact and baseline tests that no PR had touched
                (#1063), while the job pinned to ubuntu-24.04 passed in the
                same run. Pin the image (`ubuntu-24.04`); move it in its own
                PR that re-baselines. Comments are ignored; no waiver.

  sbatch-exclusive-mem  (no alias; WP-232m) A Slurm script (`*.sbatch`,
                `*.sh`) that asks for `--exclusive` together with
                `--mem-per-cpu`, in its `#SBATCH` lines or on one `sbatch` /
                `srun` command (backslash continuations joined, comments
                included: the usage line in a header gets copied). Exclusive
                gives the job every CPU of the node, so the request is
                all-CPUs x mem-per-cpu: on esmeralda 32 x 2G = 64G against
                58 GB nodes, and the job pends on `Resources` forever with
                idle nodes in sight (C11 job 12543 waited 8 days; the WP-253
                bench 10272 three weeks). Ask per node: `--mem=50G` (sbatch)
                or `--mem=0` (srun inside the allocation). No waiver.

  gxx-static  (no alias; WP-199) A test (`tests/**/*.py`) that looks up a GCC-style
                compiler (`shutil.which("g++")`, `"c++"` or `"clang++"`) to
                build a standalone harness, but neither uses
                `cxx_runtime_flags()` (tests/_cxx.py) nor passes `-static`. On
                Windows such an exe resolves libstdc++-6.dll through PATH; with
                Git for Windows' mingw64/bin ahead of the compiler's bin it runs
                against Git's older libstdc++ and segfaults (0xC0000005) in
                `std::ifstream` construction -- it looked like UB in the CPML
                kernel (#1101). Append `*cxx_runtime_flags()` to the compile
                command. Comments and docstrings are ignored; no waiver.

  imposed-motion-domain-add  (no alias) The `imposedMotion` command
                (classic Tcl `TclCommand_addImposedMotionSP`, interpreter
                `OPS_ImposedMotionSP`) adding its SP straight to the pattern
                (`thePattern->addSP_Constraint(theSP)`). The `pattern` command
                adds the pattern to the domain BEFORE its body runs, so
                Domain::addLoadPattern sees no SPs and flags no domainChange();
                LoadPattern::addSP_Constraint flags nothing either, so a
                pattern staged after `analyze` left the dof free and the node
                never followed the ground motion. Add through
                `Domain::addSP_Constraint(sp, patternTag)`. No waiver.

  thread-static  (no alias; WP-239) A function-scope `static` in a MATERIAL
                class that opts into the WP-107/WP-192 threaded element loops
                (a `ladrunoThreadSafeUpdate`/`ladrunoThreadSafeForm` definition
                in its .h/.cpp whose body is anything but `return false;`). A
                plain function-scope static is one object for every instance on
                every thread: ASDSteel1D's implicit-correction Newton history
                (`static std::array<Vector,10> U_iterative`) let two points
                committing on different threads pick each other's iterate, and
                the shell sections' `static bool initialized` latch filled only
                the first thread's `thread_local` ID. Make it `thread_local`,
                per-instance or stack-backed. Exempt: `const`/`constexpr`,
                `thread_local`, `std::atomic`/`std::mutex`/`std::once_flag`, and
                functions that never run on a worker (OPS_* parsers,
                send/recvSelf, set/getResponse, Print, set/updateParameter,
                getCopy, *Sensitivity*, constructors, destructors, instance).
                Class-scope static members are `thread-class-static`'s. Waive
                (the statement's lines or the line above):
                    // ladruno-lint: thread-ok <reason>

  thread-class-static  (no alias; WP-258) A CLASS-scope static data member
                (`static Vector stress;` in a class body) in a material
                header whose class opts into the threaded loops, the same
                opt-in test as thread-static. The OpenSees idiom of returning a
                reference to a class-static buffer from getStress/getTangent
                makes two instances on two threads fill one buffer:
                DruckerPragerPlaneStrain's strain/stress/tangent and the
                ManzariDafalias 3D/PlaneStrain wrappers' mSigma_M/mTangent.
                Make it `static thread_local` (bit-identical serially) or a
                member. Exempt: const/constexpr/inline, thread_local,
                std::atomic/mutex/once_flag. A class-wide flag written only on
                the main thread (ManzariDafalias::mElastFlag) or a buffer that is
                constant after construction is waived with a reason:
                    // ladruno-lint: thread-class-ok <reason>

  tcl-integrator-install  (no alias; WP-171 follow-up) A branch of the
                classic-Tcl `integrator` command (`ladrunoSpecifyIntegratorImpl`
                in SRC/tcl/commands.cpp) that assigns theStatic/Transient-
                Integrator but never calls `ladrunoSetIntegratorIfAny`. Stock
                TRBDF2, TRBDF3, Houbolt, BackwardEuler and GimmeMCK did this:
                switched after `analysis Transient`, the command returned TCL_OK
                and the analysis kept integrating with the OLD integrator. The
                install must stay per branch: `setIntegrator` deletes the
                integrator it holds, so a second install of the same pointer is
                a use-after-free. No waiver.

A waiver needs a reason of at least 12 characters, and a waiver that no longer
suppresses anything is itself a finding (stale).

Usage:
    python ci/check_quirk_patterns.py                    # all rules, exit 1 on any finding
    python ci/check_quirk_patterns.py --only rayleigh,wipe
    python ci/check_quirk_patterns.py --only L1          # deprecated alias, warns (one release)
    python ci/check_quirk_patterns.py --root DIR         # scan another tree (e.g. a git archive)
    python ci/check_quirk_patterns.py --list-waivers
    python ci/check_quirk_patterns.py --rules-table      # the ci/README.md rule table
"""
import argparse
import os
import ast
import re
import sys
from pathlib import Path

STAMP = "LADRUNO-HEADER-START"
MIN_REASON = 12
SUFFIXES = (".cpp", ".h", ".hpp", ".cc", ".cxx")

WAIVER = re.compile(r"//\s*ladruno-lint:\s*(rayleigh-ok|wipe-ok|commit-ok|double-ok|sign-ok|sequence-ok|decl-ok|revert-ok|unknown-ok|thread-ok|thread-class-ok)\b(.*)$")
RAYLEIGH = re.compile(r"(?:\bthis\s*->\s*)?\bgetRayleighDampingForces\s*\(\s*\)")
SINGLETON = re.compile(r"\bstatic\s+([A-Za-z_]\w*)\s*&\s*instance\s*\(")
RESET_CALL = re.compile(r"\b([A-Za-z_]\w*)::instance\s*\(\s*\)\s*(?:\.|->)\s*reset\w*\s*\(")
CONTROL = {"if", "for", "while", "switch", "catch", "return", "sizeof", "else", "do", "new", "delete"}
SCOPE_KW = re.compile(r"\b(namespace|class|struct|union|enum)\b")
HOOKS_QUALIFIED = {"Domain::clearAll", "PartitionedDomain::clearAll"}
HOOK_FREE = re.compile(r"^OPS_clearAll\w*$")


# --------------------------------------------------------------------------
# source cleaning: blank comments, string/char literals and `#if 0` blocks,
# keeping every newline so line numbers survive.
# --------------------------------------------------------------------------
def clean(text):
    out, i, n = [], 0, len(text)
    while i < n:
        c = text[i]
        nxt = text[i + 1] if i + 1 < n else ""
        if c == "/" and nxt == "/":
            j = text.find("\n", i)
            j = n if j < 0 else j
            out.append(" " * (j - i))
            i = j
        elif c == "/" and nxt == "*":
            j = text.find("*/", i + 2)
            j = n if j < 0 else j + 2
            out.append("".join(ch if ch == "\n" else " " for ch in text[i:j]))
            i = j
        elif c in "\"'":
            j = i + 1
            while j < n and text[j] != c and text[j] != "\n":
                j += 2 if text[j] == "\\" else 1
            j = min(j + 1, n)
            out.append(c + " " * max(0, j - i - 2) + (c if j - i >= 2 else ""))
            i = j
        else:
            out.append(c)
            i += 1
    lines = "".join(out).split("\n")
    # blank `#if 0 ... #endif` (nesting-aware), and every other preprocessor line
    depth, res = 0, []
    for ln in lines:
        s = ln.strip()
        if depth:
            if re.match(r"#\s*if", s):
                depth += 1
            elif re.match(r"#\s*endif", s):
                depth -= 1
            res.append("")
            continue
        if re.match(r"#\s*if\s+0\b", s):
            depth = 1
            res.append("")
            continue
        res.append("" if s.startswith("#") else ln)
    return res


def _balanced_end(s, open_idx):
    depth = 0
    for k in range(open_idx, len(s)):
        if s[k] == "(":
            depth += 1
        elif s[k] == ")":
            depth -= 1
            if depth == 0:
                return k
    return -1


FUNC_NAME = re.compile(r"([~A-Za-z_][\w:~]*)\s*\(")


def _function_name(header):
    """Qualified name if `header` (text before a `{`) is a function definition."""
    h = " ".join(header.split())
    if not h or "=" in h.split("(")[0] or SCOPE_KW.search(h.split("(")[0]):
        return None
    for m in FUNC_NAME.finditer(h):
        name = m.group(1)
        if name.split("::")[-1] in CONTROL:
            return None
        end = _balanced_end(h, m.end() - 1)
        if end < 0:
            return None
        rest = h[end + 1:].strip()
        # allow qualifiers, and a constructor initializer list after ':'
        if re.fullmatch(r"(?:const|override|final|noexcept|volatile|&|\s)*", rest) or \
                re.match(r"(?:const|noexcept|\s)*:(?!:)", rest):
            return name
        return None
    return None


class Func:
    __slots__ = ("name", "start", "open", "end")

    def __init__(self, name, start, open_, end):
        self.name, self.start, self.open, self.end = name, start, open_, end


def functions(cl):
    """All function definitions in cleaned lines, by brace matching.
    Returns Func(name=qualified name, start=header line, open=line of '{', end)."""
    found, stack, header, header_line = [], [], [], None
    for li, line in enumerate(cl):
        for ch in line:
            if ch == "{":
                htxt = "".join(header)
                name = _function_name(htxt)
                if name is not None and not any(kind == "func" for kind, *_ in stack):
                    scopes = [nm for kind, nm, *_ in stack if kind == "type" and nm]
                    if scopes and "::" not in name:
                        name = "::".join(scopes + [name])
                    stack.append(("func", name, header_line if header_line is not None else li, li))
                else:
                    m = SCOPE_KW.search(htxt)
                    tname = None
                    if m and m.group(1) in ("class", "struct", "union"):
                        mm = re.search(r"\b(?:class|struct|union)\s+(?:\w+\s+)*?([A-Za-z_]\w*)\s*(?::[^{]*)?$",
                                       " ".join(htxt.split()))
                        tname = mm.group(1) if mm else None
                    stack.append(("type" if m else "block", tname, li, li))
                header, header_line = [], None
            elif ch == "}":
                if stack:
                    kind, nm, hl, ol = stack.pop()
                    if kind == "func":
                        found.append(Func(nm, hl, ol, li))
                header, header_line = [], None
            elif ch == ";":
                header, header_line = [], None
            else:
                if not ch.isspace() and header_line is None:
                    header_line = li
                header.append(ch)
        header.append(" ")
    return found


def statements(cl, f):
    """(text, first_line, last_line) for each `;`-terminated statement in function
    f's body, with block braces as boundaries."""
    out, buf, first, paren = [], [], None, 0
    for li in range(f.open, f.end + 1):
        line = cl[li]
        start = line.index("{") + 1 if li == f.open else 0
        for ch in line[start:]:
            if ch == "(":
                paren += 1
            elif ch == ")":
                paren = max(0, paren - 1)
            if ch in ";{}" and not (ch == ";" and paren > 0):   # `for (a; b; c)` is one header
                if ch == ";" and buf:
                    out.append(("".join(buf).strip(), first, li))
                elif ch == "{" and buf:
                    out.append(("".join(buf).strip() + " {", first, li))
                buf, first, paren = [], None, 0
            else:
                if first is None and not ch.isspace():
                    first = li
                buf.append(ch)
        buf.append(" ")
    return [(t, a, b) for t, a, b in out if t]


def strip_prefix(stmt):
    """Drop leading `if (...)`, `else`, `for (...)`, `while (...)` so a one-line
    body is analysed as the statement it is."""
    s = stmt.strip()
    while True:
        m = re.match(r"(?:else\b\s*)?(?:if|for|while)\s*\(", s)
        if m:
            end = _balanced_end(s, m.end() - 1)
            if end < 0:
                return s
            s = s[end + 1:].strip()
            continue
        if re.match(r"else\b", s):
            s = s[4:].strip()
            continue
        return s


# --------------------------------------------------------------------------
# file iteration
# --------------------------------------------------------------------------
def _sources(root, stamped_only, needles=None):
    """(path, raw_lines, cleaned_lines). `needles`: skip files containing none of them
    (cheap prefilter before the character-level clean)."""
    for p in sorted((root / "SRC").rglob("*")):
        if p.suffix not in SUFFIXES or not p.is_file():
            continue
        try:
            text = p.read_text(encoding="utf-8", errors="replace")
        except OSError:
            continue
        if stamped_only and STAMP not in text:
            continue
        if needles and not any(n in text for n in needles):
            continue
        yield p, text.splitlines(), clean(text)


def waiver_at(raw, idx, kind, above):
    """(line_index, reason) of a `kind` waiver on raw[idx] or up to `above` lines before."""
    for j in range(idx, max(-1, idx - above - 1), -1):
        m = WAIVER.search(raw[j])
        if m and m.group(1) == kind:
            return j, m.group(2).strip()
    return None, ""


# --------------------------------------------------------------------------
# L1
# --------------------------------------------------------------------------
TARGET = r"(?P<target>\(\s*\*\s*\w+\s*\)|\*\s*\w+|this\s*->\s*\w+|\w+\s*->\s*\w+|\w+)"
ACC_PLUS = re.compile(r"^" + TARGET + r"\s*\+=\s*(?P<rhs>.+)$", re.S)
ACC_ADDV = re.compile(r"^" + TARGET + r"\s*(?:\.|->)\s*addVector\s*\((?P<rhs>.+)$", re.S)
ACC_SELF = re.compile(r"^(?P<target>\w+)\s*=\s*(?P<rhs>.+)$", re.S)
BIND_ASSIGN = re.compile(r"(?:\b(?:const\s+)?(?:Vector|auto)\s*&?\s*)?\b(\w+)\s*(?<![+\-*/<>!=])=(?!=)\s*" + RAYLEIGH.pattern)
BIND_CTOR = re.compile(r"\b(?:const\s+)?(?:Vector|auto)\s+(\w+)\s*\(\s*" + RAYLEIGH.pattern + r"\s*\)")
LOCAL_DECL = r"\b(?:static\s+)?(?:const\s+)?Vector\s+{name}\s*(?P<init>[\(=\{{]|$)"
REF_DECL = r"\b(?:static\s+)?(?:const\s+)?Vector\s*&\s*{name}\b"


def _analyze_rayleigh(cl, f):
    """Yield (stmt_first_line, message) for L1 findings in function f."""
    stmts = statements(cl, f)
    ray_idx = [k for k, (s, *_) in enumerate(stmts) if RAYLEIGH.search(s)]
    if not ray_idx:
        return
    first_ray = ray_idx[0]
    bound = set()
    for k, (stmt, line, last) in enumerate(stmts):
        span = (line, last)
        body = strip_prefix(stmt)
        for rx in (BIND_ASSIGN, BIND_CTOR):
            m = rx.search(body)
            if m:
                bound.add(m.group(1))

        def carries_rayleigh(rhs):
            return bool(RAYLEIGH.search(rhs)) or any(re.search(r"\b" + re.escape(b) + r"\b", rhs) for b in bound)

        m = ACC_PLUS.match(body) or ACC_ADDV.match(body)
        target = None
        if m and carries_rayleigh(m.group("rhs")):
            target = m.group("target")
        else:
            s = ACC_SELF.match(body)
            if s and s.group("target") not in bound and carries_rayleigh(s.group("rhs")) and \
                    re.search(r"\b" + re.escape(s.group("target")) + r"\b", s.group("rhs")):
                target = s.group("target")             # P = P + R
        if target is None:
            continue
        t = " ".join(target.split())
        if "*" in t or "->" in t:
            yield span, (f"accumulates Rayleigh forces into '{t}' (member/pointer target) in {f.name}; "
                         "snapshot into a function-local vector first")
            continue
        name = t
        prior = "\n".join(s for s, *_ in stmts[:k])
        if re.search(REF_DECL.format(name=re.escape(name)), prior):
            yield span, (f"'{name}' is a local REFERENCE (an alias, not a snapshot) in {f.name}; "
                         "declare a function-local Vector instead")
            continue
        decl_k = next((j for j, (s, *_) in enumerate(stmts[:k])
                       if re.search(LOCAL_DECL.format(name=re.escape(name)), s)), None)
        if decl_k is None:
            yield span, (f"'{name}' is not declared in {f.name}; snapshot into a function-local "
                         "vector before the first getRayleighDampingForces() call")
            continue
        dm = re.search(LOCAL_DECL.format(name=re.escape(name)), stmts[decl_k][0])
        seeded_at = decl_k if dm.group("init") == "=" else None
        if seeded_at is None:
            seeded_at = next((j for j in range(decl_k + 1, k + 1)
                              if re.search(r"\b" + re.escape(name) + r"\b", stmts[j][0])), None)
        if seeded_at is None or seeded_at >= first_ray:
            yield span, (f"local '{name}' in {f.name} is seeded AFTER the first getRayleighDampingForces() "
                         "call; the re-entry has already happened -- seed the snapshot before it")


def check_rayleigh(root, rel, used_waivers=None):
    findings = []
    used = set() if used_waivers is None else used_waivers
    for path, raw, cl in _sources(root, stamped_only=True, needles=("getRayleighDampingForces",)):
        for f in functions(cl):
            for (line, last), msg in _analyze_rayleigh(cl, f):
                # waiver: anywhere in the statement's line span, or on the line above it
                wl, reason = waiver_at(raw, last, "rayleigh-ok", above=last - line + 1)
                if wl is not None:
                    used.add((str(path), wl))
                    if len(reason) >= MIN_REASON:
                        continue
                    msg = "rayleigh-ok waiver reason too short"
                findings.append(f"L1 {rel(path)}:{line + 1}: {msg}")
    return findings


# --------------------------------------------------------------------------
# L2
# --------------------------------------------------------------------------
def _enclosing(funcs, li):
    best = None
    for f in funcs:
        if f.open <= li <= f.end and (best is None or f.open >= best.open):
            best = f
    return best


def check_wipe(root, rel, used_waivers=None):
    findings = []
    used = set() if used_waivers is None else used_waivers
    resets, hook_text = {}, []
    for _, _, cl in _sources(root, stamped_only=False, needles=("::instance", "clearAll")):
        funcs = functions(cl)
        for f in funcs:
            short = f.name.split("::")[-1]
            if f.name in HOOKS_QUALIFIED or ("::" not in f.name and HOOK_FREE.match(short)):
                hook_text.append("\n".join(cl[f.open:f.end + 1]))
        for li, line in enumerate(cl):
            for m in RESET_CALL.finditer(line):
                f = _enclosing(funcs, li)
                resets.setdefault(m.group(1), []).append(f.name if f else "")
    hooks = "\n".join(hook_text)

    def wired(cls):
        for fname in resets.get(cls, []):
            short = fname.split("::")[-1]
            if fname in HOOKS_QUALIFIED or ("::" not in fname and HOOK_FREE.match(short)):
                return True
            if fname and "::" not in fname and re.search(r"(?<![\w:.>])" + re.escape(fname) + r"\s*\(", hooks):
                return True
        return False

    for path, raw, cl in _sources(root, stamped_only=True, needles=("instance",)):
        for li, line in enumerate(cl):
            m = SINGLETON.search(line)
            if not m:
                continue
            cls = m.group(1)
            wl, reason = waiver_at(raw, li, "wipe-ok", above=2)
            if wl is not None:
                used.add((str(path), wl))
                if len(reason) >= MIN_REASON:
                    continue
                findings.append(f"L2 {rel(path)}:{li + 1}: wipe-ok waiver reason too short for '{cls}'")
                continue
            if not wired(cls):
                findings.append(
                    f"L2 {rel(path)}:{li + 1}: singleton '{cls}' is not reset on wipe; call "
                    f"{cls}::instance().reset...() from Domain::clearAll or an OPS_clearAll* hook "
                    "(directly, or via a free function the hook calls), or waive with "
                    "'// ladruno-lint: wipe-ok <reason>'")
    return findings


# --------------------------------------------------------------------------
# L4
# --------------------------------------------------------------------------
CHAINS_TO_BASE = re.compile(r"\b\w+\s*::\s*commitState\s*\(")


def _header_declares(path, cls, method):
    """True if the header next to `path` declares `method` (i.e. the class overrides it)."""
    for suffix in (".h", ".hpp"):
        h = path.with_suffix(suffix)
        if h.exists():
            text = "\n".join(clean(h.read_text(encoding="utf-8", errors="replace")))
            if re.search(r"\b" + re.escape(method) + r"\s*\(", text):
                return True
    return False


CLASS_BASE = re.compile(r"\bclass\s+(\w+)\s*(?:final\s*)?:\s*(?:public|protected|private)?\s*(?:virtual\s+)?(\w+)")


def _class_bases(root):
    """{class: first base} from every header under SRC (materials/sections also have a
    commitState(); only Element subclasses own a Kc)."""
    bases = {}
    for h in (root / "SRC").rglob("*.h"):
        try:
            text = h.read_text(encoding="utf-8", errors="replace")
        except OSError:
            continue
        if "class" not in text:
            continue
        for m in CLASS_BASE.finditer(text):
            bases.setdefault(m.group(1), m.group(2))
    return bases


def _is_element(cls, bases):
    seen = set()
    while cls in bases and cls not in seen:
        seen.add(cls)
        cls = bases[cls]
        if cls == "Element":
            return True
    return False


def check_commitstate(root, rel, used_waivers=None):
    findings = []
    used = set() if used_waivers is None else used_waivers
    bases = None
    for path, raw, cl in _sources(root, stamped_only=True, needles=("::commitState",)):
        funcs = functions(cl)
        names = {f.name for f in funcs}
        for f in funcs:
            if "::" not in f.name or f.name.rsplit("::", 1)[1] != "commitState":
                continue
            cls = f.name.rsplit("::", 1)[0]
            if bases is None:
                bases = _class_bases(root)
            if not _is_element(cls.split("::")[-1], bases):
                continue                                   # materials/sections/transforms own no Kc
            body = "\n".join(cl[f.open:f.end + 1])
            if CHAINS_TO_BASE.search(body):
                continue                                   # Element:: or a parent's commitState
            if f"{cls}::setRayleighDampingFactors" in names or \
                    _header_declares(path, cls, "setRayleighDampingFactors"):
                continue                                   # never allocates Kc
            wl, reason = waiver_at(raw, f.open, "commit-ok", above=f.open - f.start + 1)
            if wl is not None:
                used.add((str(path), wl))
                if len(reason) >= MIN_REASON:
                    continue
                findings.append(f"L4 {rel(path)}:{f.start + 1}: commit-ok waiver reason too short for {f.name}")
                continue
            findings.append(
                f"L4 {rel(path)}:{f.start + 1}: {f.name} does not call Element::commitState() -- Kc (betaKc "
                "Rayleigh damping) is never refreshed, so betaKc behaves like betaK0; chain to the base "
                "first, or waive with '// ladruno-lint: commit-ok <reason>'")
    return findings


# --------------------------------------------------------------------------
# L5
# --------------------------------------------------------------------------
SUBTRACT = re.compile(
    r"\b\w+\s*(?:\.|->)\s*addVector\s*\(\s*1\.0\s*,\s*\*?\s*(\w+)\s*,\s*-\s*1\.0\s*\)"   # X.addVector(1.0, V, -1.0)
    r"|\b\w+\s*-=\s*\*?\s*(\w+)\s*$")                                                     # X -= V  /  X -= *V
CALLS_RF = re.compile(r"\bgetResistingForce\s*\(\s*\)")


def _subtracted(stmts):
    """{vector name: [(first_line, last_line)]} for each load-vector subtraction statement."""
    out = {}
    for s, a, b in stmts:
        m = SUBTRACT.search(strip_prefix(s))
        if m:
            out.setdefault(m.group(1) or m.group(2), []).append((a, b))
    return out


def check_double_load(root, rel, used_waivers=None):
    findings = []
    used = set() if used_waivers is None else used_waivers
    for p in sorted((root / "SRC" / "element").rglob("*")):
        if p.suffix not in SUFFIXES or not p.is_file():
            continue
        try:
            text = p.read_text(encoding="utf-8", errors="replace")
        except OSError:
            continue
        if "getResistingForceIncInertia" not in text or not CALLS_RF.search(text):
            continue
        raw, cl = text.splitlines(), clean(text)
        funcs = {f.name: f for f in functions(cl) if "::" in f.name}
        for name, rfi in funcs.items():
            cls, meth = name.rsplit("::", 1)
            if meth != "getResistingForceIncInertia":
                continue
            rf = funcs.get(f"{cls}::getResistingForce")
            if rf is None:
                continue
            rfi_stmts = statements(cl, rfi)
            if not any(CALLS_RF.search(s) for s, _, _ in rfi_stmts):
                continue                                   # rebuilds the residual itself (LadrunoBrick shape)
            in_rf = _subtracted(statements(cl, rf))
            for vec, spans in _subtracted(rfi_stmts).items():
                if vec not in in_rf:
                    continue
                for a, b in spans:
                    wl, reason = waiver_at(raw, b, "double-ok", above=b - a + 1)
                    if wl is not None:
                        used.add((str(p), wl))
                        if len(reason) >= MIN_REASON:
                            continue
                        findings.append(f"L5 {rel(p)}:{a + 1}: double-ok waiver reason too short")
                        continue
                    findings.append(
                        f"L5 {rel(p)}:{a + 1}: {name} calls getResistingForce() -- which already subtracts "
                        f"'{vec}' -- and subtracts '{vec}' again; the UniformExcitation inertia load is counted "
                        "twice. Drop the second subtraction, or waive with '// ladruno-lint: double-ok <reason>'")
    return findings


# --------------------------------------------------------------------------
# L6
# --------------------------------------------------------------------------
def _split_args(s):
    """Top-level comma split of an argument list (no surrounding parens)."""
    out, depth, cur = [], 0, []
    for ch in s:
        if ch in "([":
            depth += 1
        elif ch in ")]":
            depth -= 1
        if ch == "," and depth == 0:
            out.append("".join(cur).strip())
            cur = []
        else:
            cur.append(ch)
    out.append("".join(cur).strip())
    return out


def _sign_of(expr):
    """Sign of a scale factor: +1 / -1 for a numeric literal (`1.0`, `-1.0`), -1 for any
    explicitly negated expression (`-fact`), None when it cannot be decided (`fact`)."""
    e = expr.strip()
    neg = e.startswith("-")
    body = e.lstrip("-+ ").strip()
    if re.fullmatch(r"\(?\s*[\d.]+(?:[eE][-+]?\d+)?\s*\)?", body):
        return -1 if neg else 1
    return -1 if neg else None


VEC = r"(\(\s*\*\s*\w+\s*\)|\*\s*\w+|\w+\s*->|\w+)"


def _vec_name(v):
    return re.sub(r"[()*\s]|->", "", v)


def _accumulations(stmts):
    """[(vector, sign, first, last)] of load-vector accumulations in addInertiaLoadToUnbalance."""
    out = []
    for s, a, b in stmts:
        s1 = strip_prefix(s)
        m = re.match(r"^" + VEC + r"\s*(?:\.|)\s*(addMatrixVector|addVector)\s*\((.*)\)\s*$", s1, re.S)
        if m:
            args = _split_args(m.group(3))
            if len(args) == (4 if m.group(2) == "addMatrixVector" else 3):
                sg = _sign_of(args[-1])
                if sg is not None:
                    out.append((_vec_name(m.group(1)), sg, a, b))
            continue
        m = re.match(r"^" + VEC + r"\s*(?:\([^=]*\))?\s*([-+])=\s*(.+)$", s1, re.S)
        if m:
            rhs_neg = m.group(3).strip().startswith("-")
            sg = (1 if m.group(2) == "+" else -1) * (-1 if rhs_neg else 1)
            out.append((_vec_name(m.group(1)), sg, a, b))
    return out


def _application_sign(stmts, vec):
    """How `vec` enters the residual: -1 subtracted, +1 added, None if not found."""
    for s, _, _ in stmts:
        s1 = strip_prefix(s)
        m = re.search(r"(?:\.|->)\s*addVector\s*\(\s*([^,]+),\s*\*?\s*" + re.escape(vec) + r"\s*,\s*([^)]+)\)", s1)
        if m and _sign_of(m.group(2)) is not None:
            return _sign_of(m.group(2))
        m = re.search(r"\w\s*([-+])=\s*\*?\s*" + re.escape(vec) + r"\s*$", s1)
        if m:
            return -1 if m.group(1) == "-" else 1
    return None


def check_ground_sign(root, rel, used_waivers=None, stamped_only=False):
    findings = []
    used = set() if used_waivers is None else used_waivers
    element_dir = (root / "SRC" / "element").resolve()
    for path, raw, cl in _sources(root, stamped_only=stamped_only, needles=("addInertiaLoadToUnbalance",)):
        if element_dir not in path.resolve().parents:
            continue
        funcs = {f.name: f for f in functions(cl) if "::" in f.name}
        for name, f in funcs.items():
            cls, meth = name.rsplit("::", 1)
            if meth != "addInertiaLoadToUnbalance":
                continue
            accs = _accumulations(statements(cl, f))
            if not accs:
                continue
            for vec in sorted({v for v, *_ in accs}):
                applied = None
                for m2 in ("getResistingForce", "getResistingForceIncInertia"):
                    g = funcs.get(f"{cls}::{m2}")
                    if g is not None:
                        applied = _application_sign(statements(cl, g), vec)
                        if applied is not None:
                            break
                if applied is None:
                    continue                               # cannot tell how the vector is used
                for v, sg, a, b in accs:
                    if v != vec or sg * applied > 0:
                        continue
                    wl, reason = waiver_at(raw, b, "sign-ok", above=b - a + 1)
                    if wl is not None:
                        used.add((str(path), wl))
                        if len(reason) >= MIN_REASON:
                            continue
                        findings.append(f"L6 {rel(path)}:{a + 1}: sign-ok waiver reason too short")
                        continue
                    how = "subtracts" if applied < 0 else "adds"
                    findings.append(
                        f"L6 {rel(path)}:{a + 1}: {name} accumulates {'+' if sg > 0 else '-'}M*R*a_g into "
                        f"'{vec}', and the residual {how} '{vec}' -- the ground-motion inertia load has the "
                        "wrong sign (the residual must gain +M*R*a_g). Use Q += -M*R*a_g with P -= Q, or "
                        "waive with '// ladruno-lint: sign-ok <reason>'")
    return findings


# --------------------------------------------------------------------------
# L7
# --------------------------------------------------------------------------
ACCESSOR = re.compile(
    r"(?:\b\w+\s*(?:->|\.)\s*|\b\w+\s*::\s*)?"
    r"\b(getResistingForce\w*|getRayleighDampingForces|get\w*Force\w*|getTangentStiff|getInitialStiff"
    r"|getMass|getDamp)\s*\(")
ACC_NEEDLES = ("getResistingForce", "getRayleighDampingForces", "Force", "getTangentStiff",
               "getInitialStiff", "getMass", "getDamp")


def _accessor_calls(s):
    """[(start, end)] spans of accessor calls in statement s (end = index after the ')')."""
    out = []
    for m in ACCESSOR.finditer(s):
        end = _balanced_end(s, m.end() - 1)
        if end < 0:
            continue
        if out and m.start() < out[-1][1]:
            continue                                  # nested inside a previous call's arguments
        out.append((m.start(), end + 1))
    return out


def _arith_between(text):
    """True if `text` (between two calls) joins them arithmetically: an operator + - * and no
    comma at its own paren level (separate function arguments are not arithmetic)."""
    t = re.sub(r"->", "", text)
    depth, lowest, comma_at_lowest = 0, 0, False
    for ch in t:                                      # the level both calls sit at is the lowest reached
        if ch == "(":
            depth += 1
        elif ch == ")":
            depth -= 1
            if depth < lowest:
                lowest, comma_at_lowest = depth, False
        elif ch == "," and depth == lowest:
            comma_at_lowest = True
    if comma_at_lowest:
        return False
    return re.search(r"[+\-*]", t) is not None


def check_sequence(root, rel, used_waivers=None):
    findings = []
    used = set() if used_waivers is None else used_waivers
    for path, raw, cl in _sources(root, stamped_only=False, needles=ACC_NEEDLES):
        for f in functions(cl):
            for stmt, a, b in statements(cl, f):
                calls = _accessor_calls(stmt)
                if len(calls) < 2:
                    continue
                if not any(_arith_between(stmt[calls[k][1]:calls[k + 1][0]]) for k in range(len(calls) - 1)):
                    continue
                wl, reason = waiver_at(raw, b, "sequence-ok", above=b - a + 1)
                if wl is not None:
                    used.add((str(path), wl))
                    if len(reason) >= MIN_REASON:
                        continue
                    findings.append(f"L7 {rel(path)}:{a + 1}: sequence-ok waiver reason too short")
                    continue
                names = ", ".join(ACCESSOR.search(stmt[s:e]).group(1) + "()" for s, e in calls)
                findings.append(
                    f"L7 {rel(path)}:{a + 1}: {f.name} combines {names} arithmetically in ONE statement -- "
                    "the call order is unspecified and each may overwrite the storage an earlier reference "
                    "points at (inertialForce was exactly 0.0 on GCC, WP-124 C15). Copy the first into an "
                    "owned Vector/Matrix and apply the rest in separate statements, or waive with "
                    "'// ladruno-lint: sequence-ok <reason>'")
    return findings


# --------------------------------------------------------------------------
# L9
# --------------------------------------------------------------------------
DEAD_DECL = re.compile(
    r"(?:(?:const|static|unsigned|signed|long|short|volatile)\s+)*"
    r"(?P<type>[A-Za-z_][\w:]*)(?:\s*<[^;]*>)?(?:\s+|\s*[*&]+\s*)(?P<name>[A-Za-z_]\w*)\s*(?:=|\(|\{|\[|$)", re.S)
NOT_A_TYPE = {"return", "delete", "throw", "goto", "case", "new", "else", "do", "typedef", "using",
              "break", "continue", "sizeof", "co_return", "co_yield", "if", "for", "while", "switch"}


def _declared_before(cl, f, line, name):
    """True if `name` is declared (a parameter or a local) in function f before `line`."""
    text = " ".join(cl[f.start:line])      # up to, not including, the statement's first line
    pat = re.compile(r"(?P<t>[A-Za-z_][\w:]*(?:\s*<[^;{}]*>)?)\s*[*&]*\s+[*&]*\b" + re.escape(name)
                     + r"\s*[=({\[;,)]")
    return any(mm.group("t") not in NOT_A_TYPE for mm in pat.finditer(text))


def check_dead_decl(root, rel, used_waivers=None):
    findings = []
    used = set() if used_waivers is None else used_waivers
    for path, raw, cl in _sources(root, stamped_only=False):
        for f in functions(cl):
            for stmt, a, b in statements(cl, f):
                body = strip_prefix(stmt)
                if body == stmt or body.endswith("{"):    # not under a control prefix, or a braced block
                    continue
                m = DEAD_DECL.match(body)
                if not m or m.group("type") in NOT_A_TYPE:
                    continue
                if not _declared_before(cl, f, a, m.group("name")):
                    continue            # nothing shadowed (vanilla Domain::initialize forms Ki this way)
                wl, reason = waiver_at(raw, b, "decl-ok", above=b - a + 1)
                if wl is not None:
                    used.add((str(path), wl))
                    if len(reason) >= MIN_REASON:
                        continue
                    findings.append(f"L9 {rel(path)}:{a + 1}: decl-ok waiver reason too short")
                    continue
                findings.append(
                    f"L9 {rel(path)}:{a + 1}: {f.name} re-declares '{m.group('name')}' as the whole unbraced "
                    "body of an if/else/for/while -- the new variable dies at the ';' and the outer "
                    f"'{m.group('name')}' is never assigned (ManzariDafalias::ForwardEuler's 'Vector r', WP-158). "
                    "Assign instead of declaring, or waive with '// ladruno-lint: decl-ok <reason>'")
    return findings


def check_stale_waivers(root, rel, used):
    findings = []
    for path, raw, _ in _sources(root, stamped_only=True, needles=("ladruno-lint",)):
        for li, line in enumerate(raw):
            m = WAIVER.search(line)
            if m and (str(path), li) not in used:
                findings.append(f"W  {rel(path)}:{li + 1}: stale {m.group(1)} waiver -- it no longer "
                                "suppresses anything; delete it")
    return findings


# --------------------------------------------------------------------------
# L3
# --------------------------------------------------------------------------
def _quirks_text(root, ledger):
    """The quirks ledger's text. Since WP-161 the entries are per-WP fragments
    (Ladruno_implementation/ledger/quirks/*.md) and LEDGER_quirks.md is a stub, so
    a pointer must match a fragment; before the split, the single file."""
    frags = sorted((root / "Ladruno_implementation" / "ledger" / "quirks").glob("*.md"))
    if frags:
        return "\n".join(p.read_text(encoding="utf-8", errors="replace") for p in frags)
    return ledger.read_text(encoding="utf-8", errors="replace")


def check_pointers(root, rel):
    findings = []
    ledger = root / "Ladruno_implementation" / "LEDGER_quirks.md"
    # WP-260: Gemini/Antigravity task guides live in .agents/skills/ (tracked; the
    # rest of .agents/ is ignored) and get the same pointer check as .claude/skills/.
    guides = (sorted((root / ".claude" / "skills").glob("*/SKILL.md"))
              + sorted((root / ".agents" / "skills").glob("*/SKILL.md")))
    if not guides:
        return findings
    if not ledger.exists():
        return [f"L3 {rel(ledger)}: ledger not found"]
    flat = re.sub(r"\s+", " ", _quirks_text(root, ledger))
    quote = re.compile(r'\s*(?:,|and)?\s*"([^"]+)"')
    for guide in guides:
        text = re.sub(r"\s+", " ", guide.read_text(encoding="utf-8", errors="replace"))
        for m in re.finditer(r"Quirks:", text):
            pos = m.end()
            while True:
                q = quote.match(text, pos)
                if not q:
                    break
                if q.group(1) not in flat:
                    findings.append(f'L3 {rel(guide)}: pointer not found in LEDGER_quirks.md: "{q.group(1)}"')
                pos = q.end()
    return findings


# --------------------------------------------------------------------------
# L10
# --------------------------------------------------------------------------
INTEGRATOR_BASES = ("IncrementalIntegrator", "TransientIntegrator", "StaticIntegrator")
OWN_VECTOR = re.compile(r"\bVector\s*\*\s*\w+\s*[;,=]")
DECLARES_REVERT = re.compile(r"\brevertToLastStep\s*\(")


def _class_headers(root):
    """{class: header path} for every class declared in a header under SRC."""
    out = {}
    for h in (root / "SRC").rglob("*.h"):
        try:
            text = h.read_text(encoding="utf-8", errors="replace")
        except OSError:
            continue
        for m in CLASS_BASE.finditer(text):
            out.setdefault(m.group(1), h)
    return out


REACTION_OVERRIDE = re.compile(r"\baddResistingForceToNodalReaction\s*\(")
REACTION_OPT_OUT = re.compile(r"\bladrunoThreadSafeReaction\s*\(")


def check_reaction_scatter(root, rel):
    """A class that overrides Element::addResistingForceToNodalReaction must also override
    ladrunoThreadSafeReaction() (to false): the threaded reaction loop computes the forces of
    form-safe elements in parallel and scatters them with the BASE rule, so an override that
    does not opt out is silently skipped whenever ladrunoThreads > 1."""
    findings = []
    for h in sorted((root / "SRC").rglob("*.h")):
        if h.name in ("Element.h", "Subdomain.h"):
            continue                       # the base itself; Subdomain never takes the threaded path
        try:
            text = "\n".join(clean(h.read_text(encoding="utf-8", errors="replace")))
        except OSError:
            continue
        m = REACTION_OVERRIDE.search(text)
        if m and not REACTION_OPT_OUT.search(text):
            line = text.count("\n", 0, m.start()) + 1
            findings.append(
                f"reaction-scatter {rel(h)}:{line}: overrides addResistingForceToNodalReaction but not "
                "ladrunoThreadSafeReaction() -- the threaded reaction loop would scatter this element "
                "with the base rule; add `bool ladrunoThreadSafeReaction(void) const { return false; }`")
    return findings


def _clean_text(path):
    return "\n".join(clean(path.read_text(encoding="utf-8", errors="replace")))


def check_revert(root, rel, used_waivers=None):
    findings = []
    used = set() if used_waivers is None else used_waivers
    bases = headers = None
    for path, raw, cl in _sources(root, stamped_only=True, needles=("::newStep", "::update")):
        classes = sorted({f.name.rsplit("::", 1)[0].split("::")[-1] for f in functions(cl)
                          if "::" in f.name and f.name.rsplit("::", 1)[1] in ("newStep", "update")})
        for cls in classes:
            if bases is None:
                bases, headers = _class_bases(root), _class_headers(root)
            chain, c, seen = [], cls, set()
            while c in bases and c not in seen and c not in INTEGRATOR_BASES:
                seen.add(c)
                chain.append(c)
                c = bases[c]
            if c not in INTEGRATOR_BASES:
                continue                                   # not an integrator
            hpath = headers.get(cls)
            if hpath is None or not OWN_VECTOR.search(_clean_text(hpath)):
                continue                                   # no state of its own
            if any(k in headers and DECLARES_REVERT.search(_clean_text(headers[k])) for k in chain):
                continue                                   # it, or a parent, overrides
            hraw = hpath.read_text(encoding="utf-8", errors="replace").splitlines()
            decl = next((i for i, l in enumerate(hraw)
                         if re.search(r"\bclass\s+" + re.escape(cls) + r"\b\s*(?:final\s*)?:", l)), 0)
            wl, reason = waiver_at(hraw, decl, "revert-ok", above=2)
            if wl is not None:
                used.add((str(hpath), wl))
                if len(reason) >= MIN_REASON:
                    continue
                findings.append(f"L10 {rel(hpath)}:{decl + 1}: revert-ok waiver reason too short for {cls}")
                continue
            findings.append(
                f"L10 {rel(hpath)}:{decl + 1}: {cls} advances its own state in newStep()/update() but "
                "inherits IncrementalIntegrator's no-op revertToLastStep() -- a step retried after a "
                "failure marches from state that was never committed; override it, or waive with "
                "'// ladruno-lint: revert-ok <reason>'")
    return findings


# --------------------------------------------------------------------------
# L8
# --------------------------------------------------------------------------
ZONE_A = re.compile(r"\bmark\.zone_a\b")
CI_COVERAGE = re.compile(r"#\s*ci-coverage:\s*(\S+)(.*)$")
COVERAGE_KINDS = ("local-only", "partial", "portable", "nightly-windows", "pr-windows")
PLATFORM_NAMES = {"win32", "windows", "nt", "win", "linux", "darwin", "posix", "cygwin"}


def _is_platform_expr(n):
    """sys.platform, os.name, or platform.system()."""
    if isinstance(n, ast.Attribute) and isinstance(n.value, ast.Name):
        return (n.value.id, n.attr) in {("sys", "platform"), ("os", "name")}
    if isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute) and isinstance(n.func.value, ast.Name):
        return (n.func.value.id, n.func.attr) == ("platform", "system")
    return False


def platform_branches(tree):
    """Line numbers where a test file branches on the platform. A test inside a
    ternary's condition only selects a value (an exe name) and is not counted."""
    in_ifexp = {id(n) for x in ast.walk(tree) if isinstance(x, ast.IfExp) for n in ast.walk(x.test)}
    lines = []
    for node in ast.walk(tree):
        if id(node) in in_ifexp:
            continue
        if isinstance(node, ast.Compare):
            sides = [node.left] + node.comparators
            if any(_is_platform_expr(s) for s in sides) and any(
                    isinstance(s, ast.Constant) and isinstance(s.value, str)
                    and s.value.lower() in PLATFORM_NAMES for s in sides):
                lines.append(node.lineno)
        elif (isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute)
              and node.func.attr == "startswith" and _is_platform_expr(node.func.value)):
            lines.append(node.lineno)
    return sorted(set(lines))


def _test_files(root):
    tests = root / "tests"
    return sorted(tests.rglob("*.py")) if tests.is_dir() else []


def check_ci_coverage(root, rel):
    findings = []
    for path in _test_files(root):
        src = path.read_text(encoding="utf-8", errors="replace")
        if not ZONE_A.search(src):
            continue
        notes = [(li, m) for li, line in enumerate(src.splitlines())
                 for m in [CI_COVERAGE.search(line)] if m]
        try:
            branches = platform_branches(ast.parse(src))
        except SyntaxError as e:
            findings.append(f"L8 {rel(path)}:{e.lineno}: cannot parse ({e.msg}) -- L8 cannot check it")
            continue
        for li, m in notes:
            if m.group(1) not in COVERAGE_KINDS:
                findings.append(f"L8 {rel(path)}:{li + 1}: ci-coverage kind '{m.group(1)}' is not one of "
                                f"{', '.join(COVERAGE_KINDS)}")
            elif len(m.group(2).strip()) < MIN_REASON:
                findings.append(f"L8 {rel(path)}:{li + 1}: ci-coverage reason too short")
        if branches and not notes:
            findings.append(
                f"L8 {rel(path)}:{branches[0]}: zone_a test branches on the platform (line(s) "
                f"{', '.join(map(str, branches))}) but does not say where that part runs -- PR CI is "
                "Ubuntu only. Add '# ci-coverage: <kind> <reason>' (kinds: "
                f"{', '.join(COVERAGE_KINDS)})")
        elif notes and not branches:
            for li, _ in notes:
                findings.append(f"W  {rel(path)}:{li + 1}: stale ci-coverage -- the file no longer branches "
                                "on the platform; delete it")
    return findings


def list_waivers(root, rel):
    for path, raw, _ in _sources(root, stamped_only=True):
        for li, line in enumerate(raw):
            m = WAIVER.search(line)
            if m:
                print(f"{rel(path)}:{li + 1}: {m.group(1)} {m.group(2).strip()}")
    for path in _test_files(root):
        for li, line in enumerate(path.read_text(encoding="utf-8", errors="replace").splitlines()):
            m = CI_COVERAGE.search(line)
            if m:
                print(f"{rel(path)}:{li + 1}: ci-coverage {m.group(1)} {m.group(2).strip()}")


def platform_test_files(root):
    """The test files whose platform branch changes what is TESTED: every
    collectable `test_*.py` (ANY tier, not just zone_a) that branches on the
    platform the way L8 detects it, minus those whose annotations are all
    `portable`. This is the set the local Windows-gates command runs (WP-179,
    BUILD_GOTCHAS section 4c), so a new
    win32-only test is picked up the moment it lands, with no list to maintain.
    Not zone_a-only on purpose: an unmarked or zone_b test with a win32 leg is
    run by NO CI job at all (Zone-A runs `-m zone_a`), which is a wider gap than
    the one L8 polices."""
    out = []
    for path in _test_files(root):
        if not path.name.startswith("test_"):
            continue                  # helpers (wp151_reseat_tools.py, conftest.py) are not collected
        src = path.read_text(encoding="utf-8", errors="replace")
        try:
            if not platform_branches(ast.parse(src)):
                continue
        except SyntaxError:
            out.append(path)          # unparseable: let pytest report it, never drop it
            continue
        kinds = {m.group(1) for m in map(CI_COVERAGE.search, src.splitlines()) if m}
        if kinds and kinds <= {"portable"}:
            continue
        out.append(path)
    return out


# --------------------------------------------------------------------------
# unknown-token (WP-167)
# --------------------------------------------------------------------------
# A comment that says unrecognised tokens are let through on purpose.
IGNORE_COMMENT = re.compile(
    r"\b(?:unknown|unrecogni[sz]ed|unsupported|unexpected)\s+"
    r"(?:tokens?|options?|flags?|args?|arguments?|keywords?|switch(?:es)?)\b"
    r"[^.;]{0,25}?\b(?:silently\s+)?(?:ignored|skipped)\b"
    r"|\b(?:ignor\w*|skip\w*)\s+(?:the\s+|any\s+|all\s+)?(?:unknown|unrecogni[sz]ed)\s+"
    r"(?:tokens?|options?|flags?|args?|arguments?|keywords?)\b",
    re.I)
TOKEN_LOOP = re.compile(r"\bOPS_GetString\w*\s*\(|\bOPS_GetNumRemainingInputArgs\s*\(|\bargv\s*\[")
STRING_TEST = re.compile(r"\b(?:strcmp|strcasecmp|_stricmp|stricmp|strncmp)\s*\(|==\s*\"|\.compare\s*\(")
# Fork parsers that still let an unknown token through, recorded when the rule landed
# (WP-167): {file: the number of findings it had then}. A RATCHET: an entry may only be
# removed or its count lowered, by converting the parser to the fail-closed policy
# (SRC/material/LadrunoOptSpec.h); ci/test_quirk_unknown_token.py pins it to these four
# paths and counts. A file with MORE findings than its count reports them all (a new
# silent ladder in a legacy file is not exempt); FEWER is a finding too ("lower the
# count"), so the list cannot go stale.
UNKNOWN_TOKEN_LEGACY = {
    "SRC/recorder/EnergyBalanceRecorder.cpp": 1,                          # recorder ladder, no final else
    "SRC/recorder/LadrunoMonitorRecorder.cpp": 2,                         # ladder + "ignored (forward-compatible)"
}


def _comments(text):
    """(line_index, comment_text) for every // and /* */ comment, strings skipped."""
    out, i, n, line = [], 0, len(text), 0
    while i < n:
        c = text[i]
        nxt = text[i + 1] if i + 1 < n else ""
        if c == "\n":
            line += 1
            i += 1
        elif c == "/" and nxt == "/":
            j = text.find("\n", i)
            j = n if j < 0 else j
            out.append((line, text[i + 2:j]))
            i = j
        elif c == "/" and nxt == "*":
            j = text.find("*/", i + 2)
            j = n if j < 0 else j + 2
            for k, part in enumerate(text[i + 2:j].split("\n")):
                out.append((line + k, part))
            line += text.count("\n", i, j)
            i = j
        elif c in "\"'":
            j = i + 1
            while j < n and text[j] != c and text[j] != "\n":
                j += 2 if text[j] == "\\" else 1
            i = min(j + 1, n)
        else:
            i += 1
    return out


class _Unparsed(Exception):
    pass


def _ws(s, i):
    while i < len(s) and s[i].isspace():
        i += 1
    return i


def _word(s, i):
    m = re.compile(r"[A-Za-z_]\w*").match(s, i)
    return (m.group(0), m.end()) if m else (None, i)


def _close(s, i, o, c):
    """Index just past the bracket matching s[i] == o."""
    depth = 0
    for k in range(i, len(s)):
        if s[k] == o:
            depth += 1
        elif s[k] == c:
            depth -= 1
            if depth == 0:
                return k + 1
    raise _Unparsed()


def _stmt(s, i):
    """(end, chain) of the statement starting at s[i]; chain = (has_else, conds) for an if-chain."""
    i = _ws(s, i)
    if i >= len(s):
        raise _Unparsed()
    if s[i] == "{":
        return _close(s, i, "{", "}"), None
    w, k = _word(s, i)
    if w == "if":
        conds = []
        while True:
            p = _ws(s, k)
            if p >= len(s) or s[p] != "(":
                raise _Unparsed()
            q = _close(s, p, "(", ")")
            conds.append(s[p:q])
            end, _ = _stmt(s, q)
            w2, k2 = _word(s, _ws(s, end))
            if w2 != "else":
                return end, (False, conds)
            w3, k3 = _word(s, _ws(s, k2))
            if w3 == "if":
                k = k3
                continue
            end, _ = _stmt(s, k2)
            return end, (True, conds)
    if w in ("for", "while", "switch"):
        p = _ws(s, k)
        if p >= len(s) or s[p] != "(":
            raise _Unparsed()
        return _stmt(s, _close(s, p, "(", ")"))[0], None
    if w == "do":
        end, _ = _stmt(s, k)
        w2, k2 = _word(s, _ws(s, end))
        if w2 != "while":
            raise _Unparsed()
        p = _ws(s, k2)
        end = _close(s, p, "(", ")")
        p = _ws(s, end)
        return (p + 1 if p < len(s) and s[p] == ";" else end), None
    if w == "try":
        end, _ = _stmt(s, k)
        while True:
            w2, k2 = _word(s, _ws(s, end))
            if w2 != "catch":
                return end, None
            p = _ws(s, k2)
            end = _stmt(s, _close(s, p, "(", ")"))[0]
    depth = 0
    for p in range(i, len(s)):
        ch = s[p]
        if ch in "([{":
            depth += 1
        elif ch in ")]}":
            depth -= 1
            if depth < 0:
                raise _Unparsed()
        elif ch == ";" and depth == 0:
            return p + 1, None
    raise _Unparsed()


def _silent_ladders(cl):
    """Line spans (first, last) of option ladders that are the LAST statement of a token
    loop and have no final `else`: an unmatched token falls off the end of the ladder and
    the loop moves on without a word."""
    text = "\n".join(cl)
    out = []
    for m in re.finditer(r"\b(?:while|for)\s*\(", text):
        try:
            hdr_end = _close(text, m.end() - 1, "(", ")")
            b = _ws(text, hdr_end)
            if b >= len(text) or text[b] != "{":
                continue
            b_end = _close(text, b, "{", "}")
            body = text[b + 1:b_end - 1]
            if not TOKEN_LOOP.search(text[m.start():b_end]):
                continue
            i, last = _ws(body, 0), None
            while i < len(body):
                end, chain = _stmt(body, i)
                last = (i, end, chain)
                i = _ws(body, end)
        except _Unparsed:
            continue
        if last is None or last[2] is None:
            continue
        has_else, conds = last[2]
        if has_else or sum(1 for c in conds if STRING_TEST.search(c)) < 2:
            continue
        first = text.count("\n", 0, b + 1 + last[0])
        out.append((first, text.count("\n", 0, b + 1 + last[1])))
    return out


def check_unknown_token(root, rel, used_waivers=None):
    findings = []
    used = set() if used_waivers is None else used_waivers
    seen_legacy = {}
    for path, raw, cl in _sources(root, stamped_only=True):
        r = rel(path)
        hits = []
        for li, body in _comments("\n".join(raw)):
            if IGNORE_COMMENT.search(body) and "ladruno-lint" not in body:
                hits.append((li, li, "a comment says unknown tokens are let through"))
        for a, b in _silent_ladders(cl):
            hits.append((a, b, "an option ladder ends its token loop with no final `else`, so an "
                               "unknown token is skipped without a word"))
        if r in UNKNOWN_TOKEN_LEGACY:
            seen_legacy[r] = len(hits)
            if len(hits) <= UNKNOWN_TOKEN_LEGACY[r]:
                continue                       # at or below its pinned count (too few: below)
        for a, b, what in hits:
            wl, reason = waiver_at(raw, b, "unknown-ok", above=b - a + 1)
            if wl is not None:
                used.add((str(path), wl))
                if len(reason) >= MIN_REASON:
                    continue
                findings.append(f"unknown-token {r}:{a + 1}: unknown-ok waiver reason too short")
                continue
            findings.append(
                f"unknown-token {r}:{a + 1}: {what}. Fork parsers fail closed (WP-167): declare the "
                "accepted options (SRC/material/LadrunoOptSpec.h) and refuse any other token, naming "
                "it; or waive with '// ladruno-lint: unknown-ok <reason>'")
    for r, pinned in sorted(UNKNOWN_TOKEN_LEGACY.items()):
        have = seen_legacy.get(r, 0)
        if have >= pinned:
            continue
        if r not in seen_legacy and not (root / "SRC" / "classTags.h").exists():
            continue                          # a partial scan root (the self-tests' tmp trees)
        what = ("delete the entry" if have == 0 else f"lower its count to {have}")
        findings.append(f"unknown-token {r}: UNKNOWN_TOKEN_LEGACY pins {pinned} finding(s), the file "
                        f"now has {have}; {what} (the list only shrinks)")
    return findings


FLOATING_RUNNER = re.compile(r"\b(?:ubuntu|windows|macos)-latest\b")


def check_floating_runner(root, rel):
    """floating-runner (WP-225): a fork workflow that names a `*-latest` runner image."""
    findings = []
    wf = root / ".github" / "workflows"
    for path in sorted(wf.glob("ladruno*.yml")) + sorted(wf.glob("ladruno*.yaml")) if wf.is_dir() else []:
        for li, line in enumerate(path.read_text(encoding="utf-8", errors="replace").splitlines()):
            code = line.split("#", 1)[0]
            m = FLOATING_RUNNER.search(code)
            if m:
                findings.append(f"floating-runner {rel(path)}:{li + 1}: '{m.group(0)}' is a floating image "
                                "(it moved to ubuntu-26.04 / GCC 15 on 2026-11-06 and broke bit-exact "
                                "baselines); pin it, e.g. ubuntu-24.04")
    return findings


SLURM_SKIP_DIRS = {".git", "build", "dist", "external", "node_modules", "__pycache__"}


def _slurm_scripts(root):
    """Tracked-tree Slurm scripts: `*.sbatch` and `*.sh`, build and vendored trees pruned."""
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames[:] = [d for d in dirnames if d not in SLURM_SKIP_DIRS and not d.startswith(".")]
        for fn in filenames:
            if fn.endswith((".sbatch", ".sh")):
                yield Path(dirpath) / fn


def check_sbatch_exclusive_mem(root, rel):
    """sbatch-exclusive-mem (WP-232m): `--exclusive` with `--mem-per-cpu` in one Slurm request."""
    findings = []
    for path in sorted(_slurm_scripts(root)):
        raw = path.read_text(encoding="utf-8", errors="replace").splitlines()
        directives = [(i, ln) for i, ln in enumerate(raw) if ln.lstrip().startswith("#SBATCH")]
        excl = [i for i, ln in directives if "--exclusive" in ln.split("#", 2)[1]]
        mem = [i for i, ln in directives if "--mem-per-cpu" in ln.split("#", 2)[1]]
        if excl and mem:
            findings.append(f"sbatch-exclusive-mem {rel(path)}:{mem[0] + 1}: #SBATCH --mem-per-cpu with "
                            "--exclusive asks for every CPU x mem-per-cpu (32 x 2G = 64G > esmeralda's "
                            "58 GB nodes): the job never starts; use --mem=<per node>")
        i = 0
        while i < len(raw):                      # logical lines: join trailing-backslash continuations
            first, text = i, raw[i]
            while text.rstrip().endswith("\\") and i + 1 < len(raw):
                i += 1
                text = text.rstrip()[:-1] + " " + raw[i].lstrip("# \t")
            i += 1
            if text.lstrip().startswith("#SBATCH"):
                continue
            if re.search(r"\b(?:sbatch|srun)\b", text) and "--exclusive" in text and "--mem-per-cpu" in text:
                findings.append(f"sbatch-exclusive-mem {rel(path)}:{first + 1}: an sbatch/srun command "
                                "with --exclusive and --mem-per-cpu asks for every CPU x mem-per-cpu: "
                                "use --mem=<per node> (sbatch) or --mem=0 (srun in the allocation)")
    return findings


GXX_NAMES = {"g++", "c++", "clang++"}
GXX_HELPER = "cxx_runtime_flags"


def _gxx_lookups(tree):
    """Line numbers of `which("g++")` / `shutil.which("c++")` / ... calls."""
    out = []
    for n in ast.walk(tree):
        if isinstance(n, ast.Call) and n.args and isinstance(n.args[0], ast.Constant)                 and n.args[0].value in GXX_NAMES:
            f = n.func
            name = f.attr if isinstance(f, ast.Attribute) else getattr(f, "id", None)
            if name == "which":
                out.append(n.lineno)
    return sorted(out)


def _gxx_static_ok(tree):
    """True if the file uses the helper or passes `-static` anywhere in code."""
    for n in ast.walk(tree):
        if isinstance(n, ast.Name) and n.id == GXX_HELPER:
            return True
        if isinstance(n, ast.Attribute) and n.attr == GXX_HELPER:
            return True
        if isinstance(n, ast.Constant) and n.value == "-static":
            return True
    return False


def check_gxx_static(root, rel):
    """gxx-static (WP-199): a g++ harness test that does not link the GCC runtime statically on Windows."""
    findings = []
    for path in _test_files(root):
        if path.name == "_cxx.py":
            continue
        src = path.read_text(encoding="utf-8", errors="replace")
        if "which" not in src:
            continue
        try:
            tree = ast.parse(src)
        except SyntaxError as e:
            findings.append(f"gxx-static {rel(path)}:{e.lineno}: cannot parse ({e.msg})")
            continue
        lookups = _gxx_lookups(tree)
        if lookups and not _gxx_static_ok(tree):
            findings.append(
                f"gxx-static {rel(path)}:{lookups[0]}: compiles a g++ harness without the static GCC "
                "runtime -- on Windows the exe can load Git for Windows' older libstdc++-6.dll and "
                "segfault (0xC0000005). Append '*cxx_runtime_flags()' (from _cxx import "
                "cxx_runtime_flags) to the compile command")
    return findings

# --------------------------------------------------------------------------
# thread-static (WP-239)
# --------------------------------------------------------------------------
THREAD_OPTIN = re.compile(r"(?:^|::)ladrunoThreadSafe(?:Update|Form)$")
THREAD_SKIP = re.compile(r"(?:^|::)(?:OPS_\w*|sendSelf|recvSelf|setResponse|getResponse|Print|setParameter|"
                         r"updateParameter|activateParameter|getCopy|instance|\w*Sensitivity\w*|~\w+)$")
THREAD_STATIC = re.compile(r"^static\b(?!\s+(?:const|constexpr)\b)(?!\s+std::(?:atomic|mutex|once_flag)\b)")


IMPOSED_MOTION_SITES = (
    ("SRC/modelbuilder/tcl/TclModelBuilder.cpp", "TclCommand_addImposedMotionSP"),
    ("SRC/interpreter/OpenSeesPatternCommands.cpp", "OPS_ImposedMotionSP"),
)
PATTERN_DIRECT_SP = re.compile(r"\b\w+\s*->\s*addSP_Constraint\s*\(\s*\w+\s*\)")


def check_imposed_motion_domain_add(root, rel):
    """imposed-motion-domain-add: `imposedMotion` must add its ImposedMotionSP through
    `Domain::addSP_Constraint(sp, patternTag)`, which calls domainChange(). The one-argument
    `thePattern->addSP_Constraint(theSP)` flags nothing, and the pattern is already in the domain
    when its body runs, so after an `analyze` the constraint handler never re-ran and the dof
    stayed free."""
    findings = []
    for f, fn in IMPOSED_MOTION_SITES:
        path = root / f
        if not path.is_file():
            continue
        text = "\n".join(clean(path.read_text(encoding="utf-8", errors="replace")))
        body_open = None
        for m in re.finditer(r"\b" + fn + r"\s*\(", text):   # the definition, not a declaration
            close = _balanced_end(text, m.end() - 1)
            rest = text[close + 1:].lstrip() if close >= 0 else ""
            if rest.startswith("{"):
                body_open = len(text) - len(rest)
                break
        if body_open is None:
            findings.append(f"imposed-motion-domain-add {rel(path)}: `{fn}` definition not found; "
                            "update the rule if the function was renamed")
            continue
        depth, body_close = 0, len(text)
        for k in range(body_open, len(text)):      # brace match (`_balanced_end` is parens only)
            depth += {"{": 1, "}": -1}.get(text[k], 0)
            if depth == 0:
                body_close = k
                break
        for d in PATTERN_DIRECT_SP.finditer(text, body_open, body_close):
            line = text.count("\n", 0, d.start()) + 1
            findings.append(
                f"imposed-motion-domain-add {rel(path)}:{line}: `{fn}` adds its SP to the pattern "
                "directly; use Domain::addSP_Constraint(sp, patternTag) so domainChange() is "
                "flagged (else a pattern staged after `analyze` is never enforced)")
    return findings


def _opts_into_threads(cl):
    """True when cleaned lines define a ladrunoThreadSafeUpdate/Form whose body is not just `return false;`."""
    for f in functions(cl):
        if THREAD_OPTIN.search(f.name):
            body = [strip_prefix(t) for t, *_ in statements(cl, f)]
            if body != ["return false"]:
                return True
    return False


# Framework bases: a material that opts in does not make NDMaterial & co. threaded code.
THREAD_FRAMEWORK = {"NDMaterial", "UniaxialMaterial", "SectionForceDeformation", "Material",
                    "TaggedObject", "MovableObject", "PlaneStressMaterial", "PlateFiberMaterial"}
CLASS_DECL = re.compile(r"\bclass\s+([A-Za-z_]\w*)\s*(?:final\s*)?:\s*(?:public|protected|private)\s+([A-Za-z_]\w*)")


_THREAD_FILES_CACHE = {}


def _thread_material_files(root):
    """Files whose code runs on a worker for a material that opts into the threaded loops (WP-258).

    The opt-in is inherited, so the files that SPELL `ladrunoThreadSafe*` are not enough: the
    ManzariDafalias 3D / PlaneStrain wrappers inherit the base's answer, and DruckerPrager's
    plastic_integrator lives in a base whose leaves opt in. Taken: the opting classes (an opt-in
    DEFINITION whose body is not `return false`), their descendants (unless a descendant defines a
    `return false` opt-in), their bases up to the framework classes, and every file under
    SRC/material that defines a method of one of those classes."""
    key = str(root)
    if key in _THREAD_FILES_CACHE:
        return _THREAD_FILES_CACHE[key]
    mat = root / "SRC" / "material"
    decl, parent, optin, refuse, raws = {}, {}, set(), set(), {}
    for path in sorted(mat.rglob("*")):
        if path.suffix not in SUFFIXES or not path.is_file():
            continue
        try:
            raw = path.read_text(encoding="utf-8", errors="replace")
        except OSError:
            continue
        raws[path] = raw
        if path.suffix in (".h", ".hpp") and "class" in raw:
            for m in CLASS_DECL.finditer(" ".join(raw.split())):
                decl.setdefault(m.group(1), path)
                parent.setdefault(m.group(1), m.group(2))
        if "ladrunoThreadSafe" in raw:
            cl = clean(raw)
            for f in functions(cl):
                if THREAD_OPTIN.search(f.name) and "::" in f.name:
                    body = [strip_prefix(t) for t, *_ in statements(cl, f)]
                    (refuse if body == ["return false"] else optin).add(f.name.split("::")[-2])
    optin -= refuse
    cls = set(optin)
    changed = True
    while changed:                                # descendants
        changed = False
        for c, b in parent.items():
            if b in cls and c not in cls and c not in refuse:
                cls.add(c)
                changed = True
    for c in list(optin):                         # bases, up to the framework
        b = parent.get(c)
        while b and b not in THREAD_FRAMEWORK and b not in cls:
            cls.add(b)
            b = parent.get(b)
    files = {decl[c] for c in cls if c in decl}
    if cls:
        # a DEFINITION: at column 0, after optional return-type tokens (a qualified call or a
        # mention inside a body is indented, so another class's file is not pulled in)
        meth = re.compile(r"^(?:[A-Za-z_][\w:<>,*&]*[ \t]+)*(?:" + "|".join(sorted(map(re.escape, cls)))
                          + r")[ \t]*::[ \t]*~?[A-Za-z_]\w*[ \t]*\(", re.M)
        for path, raw in raws.items():
            if path.suffix not in (".h", ".hpp") and meth.search(raw):
                files.add(path)
    _THREAD_FILES_CACHE[key] = files
    return files


def check_thread_static(root, rel, used_waivers=None):
    findings = []
    used = set() if used_waivers is None else used_waivers
    stems = {p.with_suffix("") for p in _thread_material_files(root)}
    for stem in sorted(stems):
        for path in (stem.with_suffix(sfx) for sfx in sorted(SUFFIXES)):
            if not path.is_file():
                continue
            text = path.read_text(encoding="utf-8", errors="replace")
            raw, cl = text.splitlines(), clean(text)
            for f in functions(cl):
                parts = f.name.split("::")
                if THREAD_SKIP.search(f.name) or (len(parts) >= 2 and parts[-1] == parts[-2]):
                    continue
                for stmt, a, b in statements(cl, f):
                    body = strip_prefix(stmt)
                    if not THREAD_STATIC.match(body) or re.search(r"\bthread_local\b", body):
                        continue
                    wl, reason = waiver_at(raw, b, "thread-ok", above=b - a + 1)
                    if wl is not None:
                        used.add((str(path), wl))
                        if len(reason) >= MIN_REASON:
                            continue
                        findings.append(f"thread-static {rel(path)}:{a + 1}: thread-ok waiver reason too short")
                        continue
                    decl = " ".join(body.split())[:70]
                    findings.append(
                        f"thread-static {rel(path)}:{a + 1}: {f.name} has a plain function-scope static "
                        f"('{decl}') in a material that opts into the threaded element loops -- one object "
                        "for every instance on every thread (ASDSteel1D U_iterative, WP-239). Make it "
                        "thread_local, per-instance or stack-backed, or waive with "
                        "'// ladruno-lint: thread-ok <reason>'")
    return findings


# --------------------------------------------------------------------------
# thread-class-static (WP-258)
# --------------------------------------------------------------------------
THREAD_CLASS_STATIC = re.compile(
    r"^\s*static\s+(?!(?:const|constexpr|thread_local|inline)\b)(?!std::(?:atomic|mutex|once_flag)\b)"
    r"[A-Za-z_][^;(){}=]*?[\s*&](?P<name>[A-Za-z_]\w*)\s*(?:\[[^\]]*\])?\s*;")


def check_thread_class_static(root, rel, used_waivers=None):
    findings = []
    used = set() if used_waivers is None else used_waivers
    stems = {p.with_suffix("") for p in _thread_material_files(root)}
    for stem in sorted(stems):
        for path in (stem.with_suffix(sfx) for sfx in (".h", ".hpp")):
            if not path.is_file():
                continue
            text = path.read_text(encoding="utf-8", errors="replace")
            raw, cl = text.splitlines(), clean(text)
            in_func = set()
            for f in functions(cl):
                in_func.update(range(f.open, f.end + 1))
            for li, line in enumerate(cl):
                if li in in_func:
                    continue
                m = THREAD_CLASS_STATIC.match(line)
                if not m or re.search(r"\bthread_local\b", line):
                    continue
                wl, reason = waiver_at(raw, li, "thread-class-ok", above=1)
                if wl is not None:
                    used.add((str(path), wl))
                    if len(reason) >= MIN_REASON:
                        continue
                    findings.append(f"thread-class-static {rel(path)}:{li + 1}: thread-class-ok waiver "
                                    "reason too short")
                    continue
                findings.append(
                    f"thread-class-static {rel(path)}:{li + 1}: class-scope static '{m.group('name')}' "
                    "in a material that opts into the threaded loops -- one buffer for every instance "
                    "on every thread (DruckerPragerPlaneStrain::stress, WP-258). Make it "
                    "'static thread_local' or a member, or waive with "
                    "'// ladruno-lint: thread-class-ok <reason>'")
    return findings


TCL_INTEGRATOR_FILE = "SRC/tcl/commands.cpp"
TCL_INTEGRATOR_IMPL = re.compile(r"^ladrunoSpecifyIntegratorImpl\s*\(", re.M)
TCL_INTEGRATOR_BRANCH = re.compile(r"\bif\s*\(\s*\(?\s*strcmp\s*\(\s*argv\s*\[\s*1\s*\]")
TCL_INTEGRATOR_ASSIGN = re.compile(r"\bthe(Static|Transient)Integrator\s*=(?!=)(?!\s*0\s*;)")
TCL_INTEGRATOR_NAME = re.compile(r'strcmp\s*\(\s*argv\s*\[\s*1\s*\]\s*,\s*"([^"]+)"')


def check_tcl_integrator_install(root, rel):
    """tcl-integrator-install (WP-171 follow-up): every `argv[1]` branch of the classic-Tcl
    `integrator` command that builds an integrator must hand it to an existing analysis through
    `ladrunoSetIntegratorIfAny`. Stock TRBDF2/TRBDF3/Houbolt/BackwardEuler/GimmeMCK did not:
    switched after `analysis Transient`, the command returned TCL_OK and the analysis kept the
    old integrator. A double install is no fix -- `setIntegrator` deletes the integrator it
    holds -- so the install stays per branch and this rule checks each one."""
    path = root / TCL_INTEGRATOR_FILE
    if not path.is_file():
        return []
    raw_text = path.read_text(encoding="utf-8", errors="replace")
    raw = raw_text.split("\n")
    cl = clean(raw_text)
    text = "\n".join(cl)
    m = TCL_INTEGRATOR_IMPL.search(text)
    if not m:
        return [f"tcl-integrator-install {rel(path)}: `ladrunoSpecifyIntegratorImpl` not found; "
                "update the rule if the function was renamed"]
    body_open = text.index("{", m.end())
    depth, body_close = 0, len(text)
    for k in range(body_open, len(text)):          # brace match (`_balanced_end` is parens only)
        depth += {"{": 1, "}": -1}.get(text[k], 0)
        if depth == 0:
            body_close = k
            break
    starts = [body_open + b.start() for b in TCL_INTEGRATOR_BRANCH.finditer(text[body_open:body_close])]
    findings = []
    for k, st in enumerate(starts):
        seg = text[st:starts[k + 1] if k + 1 < len(starts) else body_close]
        if TCL_INTEGRATOR_ASSIGN.search(seg) and "ladrunoSetIntegratorIfAny" not in seg:
            line = text.count("\n", 0, st) + 1
            nm = TCL_INTEGRATOR_NAME.search(raw[line - 1])
            findings.append(
                f"tcl-integrator-install {rel(path)}:{line}: branch "
                f"'{nm.group(1) if nm else '?'}' builds an integrator but never calls "
                "ladrunoSetIntegratorIfAny, so switching to it on a live analysis is a silent no-op")
    return findings


# --------------------------------------------------------------------------
# the rule registry (WP-162). One entry per rule, named by slug. `alias` is the
# pre-WP-162 L-number, accepted by --only for one release.
# --------------------------------------------------------------------------
class Rule:
    __slots__ = ("slug", "alias", "check", "waiver", "scope", "what")

    def __init__(self, slug, alias, check, waiver, scope, what):
        self.slug, self.alias, self.check, self.waiver = slug, alias, check, waiver
        self.scope, self.what = scope, what


_RULE_LIST = [
    Rule("rayleigh", "L1", check_rayleigh, "rayleigh-ok", "fork-stamped",
         "Rayleigh forces accumulated into a buffer that is not a function-local vector seeded "
         "before the first `getRayleighDampingForces()` call (#562)"),
    Rule("wipe", "L2", check_wipe, "wipe-ok", "fork-stamped",
         "a process-wide singleton whose state is not reset on `wipe`"),
    Rule("pointers", "L3", check_pointers, None, "task guides",
         'a `Quirks: "..."` pointer in `.claude/skills/*/SKILL.md` or `.agents/skills/*/SKILL.md` that no longer matches the quirks ledger (WP-115, WP-260)'),
    Rule("commit", "L4", check_commitstate, "commit-ok", "fork-stamped",
         "an Element subclass's `commitState()` that does not chain to `Element::commitState()`, "
         "so betaKc's Kc is never refreshed (WP-118)"),
    Rule("double-load", "L5", check_double_load, "double-ok", "all element files",
         "an element that subtracts its load vector in both `getResistingForce()` and the "
         "`getResistingForceIncInertia()` that calls it (WP-119)"),
    Rule("ground-sign", "L6", check_ground_sign, "sign-ok", "all element files",
         "the ground-motion inertia load reaching the residual with the wrong sign; unreadable signs "
         "are skipped (WP-117)"),
    Rule("sequence", "L7", check_sequence, "sequence-ok", "all SRC files",
         "arithmetic combining two element-accessor calls in one statement: unspecified call order "
         "over shared storage (WP-124 C15, WP-140)"),
    Rule("ci-coverage", "L8", check_ci_coverage, None, "zone_a tests",
         "a `zone_a` test that branches on the platform without `# ci-coverage: <kind> <reason>` (WP-143)"),
    Rule("dead-decl", "L9", check_dead_decl, "decl-ok", "all SRC files",
         "a declaration as the whole unbraced body of an if/else/for/while that shadows an outer "
         "variable, `ManzariDafalias::ForwardEuler`'s `Vector r` (WP-158)"),
    Rule("revert", "L10", check_revert, "revert-ok", "fork-stamped",
         "a fork integrator with its own `Vector*` march state that inherits the no-op "
         "`revertToLastStep()` (WP-153, #899)"),
    # rules added after WP-162 have no L-number alias (alias=None)
    Rule("unknown-token", None, check_unknown_token, "unknown-ok", "fork-stamped",
         "a fork parser that lets an unknown token through: a \"unknown tokens are ignored\" "
         "comment, or an option ladder ending its token loop with no final `else` (WP-167)"),
    Rule("floating-runner", None, check_floating_runner, None, "fork workflows",
         "a `ladruno*.yml` workflow that names a floating runner image (`ubuntu-latest`): it moved to "
         "26.04 / GCC 15 and broke bit-exact baselines (WP-225)"),
    Rule("sbatch-exclusive-mem", None, check_sbatch_exclusive_mem, None, "Slurm scripts",
         "a `*.sbatch` / `*.sh` that asks for `--exclusive` with `--mem-per-cpu`: every CPU x "
         "mem-per-cpu exceeds the node and the job pends forever (WP-232m)"),
    Rule("gxx-static", None, check_gxx_static, None, "tests",
         "a test that builds a g++ harness without `cxx_runtime_flags()` / `-static`: on Windows the "
         "exe loads Git for Windows' older libstdc++-6.dll and segfaults (WP-199, #1101)"),
    Rule("imposed-motion-domain-add", None, check_imposed_motion_domain_add, None, "imposedMotion commands",
         "`imposedMotion` adding its SP straight to the pattern instead of through "
         "`Domain::addSP_Constraint(sp, patternTag)`: no domainChange(), so a pattern staged after "
         "`analyze` was never enforced"),
    Rule("thread-static", None, check_thread_static, "thread-ok", "threaded materials",
         "a plain function-scope `static` in a material that opts into the WP-107/WP-192 threaded "
         "element loops: one object shared by every instance on every thread (WP-239)"),
    Rule("thread-class-static", None, check_thread_class_static, "thread-class-ok", "threaded materials",
         "a class-scope static data member in a material that opts into the threaded loops: the "
         "getStress/getTangent class-static return buffer, shared by every thread (WP-258)"),
    Rule("reaction-scatter", None, check_reaction_scatter, None, "element headers",
         "an element that overrides `addResistingForceToNodalReaction` without "
         "`ladrunoThreadSafeReaction() == false`: the threaded reaction loop would skip its override"),
    Rule("tcl-integrator-install", None, check_tcl_integrator_install, None, "classic-Tcl integrator",
         "a classic-Tcl `integrator` branch that builds an integrator without `ladrunoSetIntegratorIfAny`: "
         "switching to it on a live analysis was a silent no-op (WP-171 follow-up)"),
]
RULES = {r.slug: r for r in _RULE_LIST}
ALIASES = {r.alias: r.slug for r in _RULE_LIST if r.alias}
# import-time uniqueness: a dict literal would silently keep the LAST of two equal keys
assert len(RULES) == len(_RULE_LIST), "duplicate rule slug in _RULE_LIST"
assert len(ALIASES) == sum(1 for r in _RULE_LIST if r.alias), "duplicate rule alias in _RULE_LIST"
assert len({r.check for r in _RULE_LIST}) == len(_RULE_LIST), "one check function registered twice"
assert len({r.waiver for r in _RULE_LIST if r.waiver}) == sum(1 for r in _RULE_LIST if r.waiver), \
    "duplicate waiver token"
assert {r.waiver for r in _RULE_LIST if r.waiver} == set(re.search(r"\(([^()]*)\)", WAIVER.pattern).group(1).split("|")), \
    "WAIVER regex and RULES disagree on the waiver tokens"
assert all(re.fullmatch(r"[a-z][a-z0-9]*(?:-[a-z0-9]+)*", r.slug) for r in _RULE_LIST), "slugs are kebab-case"


def resolve_only(spec):
    """--only value -> (ordered slugs, deprecation notes). Raises ValueError on an unknown name."""
    slugs, notes = [], []
    for tok in (t.strip() for t in spec.split(",")):
        if not tok:
            continue
        if tok.lower() in RULES:
            slug = tok.lower()
        elif tok.upper() in ALIASES:
            slug = ALIASES[tok.upper()]
            notes.append(f"check_quirk_patterns: '{tok}' is a deprecated alias; use '{slug}' "
                         "(L-numbers are accepted for one release after WP-162)")
        else:
            raise ValueError(f"unknown rule '{tok}' (rules: {', '.join(RULES)}; "
                             f"deprecated aliases: {', '.join(ALIASES)})")
        if slug not in slugs:
            slugs.append(slug)
    return slugs, notes


def run_rule(rule, root, rel, used):
    """A rule's findings, labelled with its slug (the check functions still emit the alias)."""
    out = rule.check(root, rel, used) if rule.waiver else rule.check(root, rel)
    if not rule.alias:
        return out
    pre = rule.alias + " "
    return [rule.slug + " " + f[len(pre):] if f.startswith(pre) else f for f in out]


def rules_table():
    """The ci/README.md rule table, generated from RULES (test_quirk_rules.py keeps them equal)."""
    lines = ["| Rule | Alias (deprecated) | Waiver | Scope | Catches |", "|---|---|---|---|---|"]
    for r in _RULE_LIST:
        waiver = f"`// ladruno-lint: {r.waiver} <reason>`" if r.waiver else \
            ("`# ci-coverage: <kind> <reason>`" if r.slug == "ci-coverage" else "—")
        lines.append(f"| `{r.slug}` | {r.alias or '—'} | {waiver} | {r.scope} | {r.what} |")
    return "\n".join(lines)


def main(argv=None):
    ap = argparse.ArgumentParser(description="Quirk-pattern gate (WP-115; rule slugs WP-162).")
    ap.add_argument("--root", type=Path, default=Path(__file__).resolve().parent.parent)
    ap.add_argument("--only", default=",".join(RULES),
                    help="comma list of rule slugs (" + ", ".join(RULES) + "); L-numbers are deprecated aliases")
    ap.add_argument("--list-waivers", action="store_true")
    ap.add_argument("--list-platform-tests", action="store_true",
                    help="print the zone_a test files with a non-portable platform branch, one per line, "
                         "relative to tests/ (the Windows-gates test set, WP-179; BUILD_GOTCHAS section 4c)")
    ap.add_argument("--rules-table", action="store_true", help="print the markdown rule table for ci/README.md")
    args = ap.parse_args(argv)
    root = args.root.resolve()

    def rel(p):
        try:
            return p.resolve().relative_to(root).as_posix()
        except ValueError:
            return str(p)

    if args.rules_table:
        print(rules_table())
        return 0
    if args.list_waivers:
        list_waivers(root, rel)
        return 0
    if args.list_platform_tests:
        for path in platform_test_files(root):
            print(path.resolve().relative_to(root / "tests").as_posix())
        return 0
    try:
        wanted, notes = resolve_only(args.only)
    except ValueError as e:
        print(f"check_quirk_patterns: {e}", file=sys.stderr)
        return 2
    for n in notes:
        print(n, file=sys.stderr)
    used = set()
    findings = []
    for slug in wanted:
        findings += run_rule(RULES[slug], root, rel, used)
    if {r.slug for r in _RULE_LIST if r.waiver} <= set(wanted):   # stale detection needs every waiver consumer
        findings += check_stale_waivers(root, rel, used)
    for f in findings:
        print(f)
    print(f"check_quirk_patterns: {len(findings)} finding(s) [{','.join(wanted)}]")
    return 1 if findings else 0


if __name__ == "__main__":
    sys.exit(main())
