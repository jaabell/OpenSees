# MPM multi-body frictional contact, mode F — the interface (WP-232m)

**Status:** round 1, revision 2 — the freeze candidate, carrying the orchestrator's Round-1 rulings
(`wp-briefs.md` "232m", block "Round-1 rulings", `a5eaf5834`). Frozen when the orchestrator says so
on the PR (#1220). After the freeze a change is an amendment logged at the end of this file, never a
silent edit.

**Authority:** `Ladruno_implementation/232_ladruno_mpm_general_driver_adr.md` §3 S7 and "Amendment
(232m kickoff, 2026-12-04)" as revised by the rulings; the brief `.claude/skills/ladruno-mpm/
references/wp-briefs.md` "232m" (K1–K10 as amended: K3′, K3a, K4′, K6a; gates C0–C11 with C9′).
Where this file is more precise it **decides**; where it seems to contradict the ADR, the ADR wins
and this file is wrong.

**Who reads it.** The oracle worker (232m-V) implements §3–§7 in numpy from this file and the
single-field interfaces it cites (`tests/mpm_interface.md`, `tests/mpm_bspline_interface.md`,
`tests/mpm_antilocking_interface.md`, `tests/mpm_soil_interface.md`), never from `SRC/`. The C++
worker (232m-C) codes against it. Source anchors `File:line` are on `origin/ladruno` @ `0e34e092a`
(the WP's base; `SRC/` and `tests/` are unchanged on `wp/232m-mpm-contact`); they are for the C++
worker and the critic, and the oracle needs none of them. `Core.h` is
`SRC/domain/pattern/ladrunoMPM/LadrunoMPMCore.h`; `Threads.h`, `Pattern.cpp`, `Implicit.cpp`,
`TwoPhase.cpp` and `OPS.cpp` (`OPS_LadrunoMPM.cpp`) are the files of that directory.
Written without reading `tests/mpm_reference.py`.

**Oracle scope (ruling on C0).** C0 covers `gimp` and `linear`, away from faces, with no
anti-locking, as the 232b oracle does. `bspline2`/`bspline3`, anti-locking and image folds are
specified here for the engine (§4.2, §4.3) and are checked by C1/C2/C7 against the engine's own
serial path, not by the oracle.

---

## 1. Scope and conventions

- **Everything in `tests/mpm_interface.md` §1 holds** (units, tension positive, row-major, Voigt,
  0-based, `t_{n+1} = t_n + Δt` accumulated). Node ids are the public ids of its §2 (Amendment 5),
  which are the engine indices (`Core.h:220-223`).
- **Mode F only** (K1). 2D plane strain and 3D. Bases: `gimp`, `linear`, `bspline2`, `bspline3`
  (K1 as amended by Q1; `Core.h:83`, `:99-106`).
- **Route S refuses contact** (as it refuses `mpm wall`, `TwoPhase.cpp:1146-1148`); **mode A
  refuses it** at its first `mpm analyze` (as it refuses `mpm wall`, `Implicit.cpp:456-460`). §2.3.
- **Off is the existing path.** With no contact row the engine runs `Engine::advance` exactly as
  today (`Core.h:1170-1435`, threaded `Threads.h:399-829`): same storage, same loops (K2, K7).
  Everything below applies only when at least one row exists.
- **Bodies.** A particle's body id is `Particles::body` (`Core.h:811`), set once by `addParticle`
  (`Core.h:1012`). A body is **known** when at least one particle carries its id. (The host's name
  registry `bodyNames`, `Pattern.h:343`, is not the test: `mpm twoPhase` names a body before any
  particle exists, `TwoPhase.cpp:113-114`.)
- **No restart with contact in v1** (K10 as ruled on Q5): §9.

## 2. Commands

### 2.1 `mpm contact`

```
mpm contact <bodyA> <bodyB> -mu <mu>     one row for the unordered pair {A, B}
mpm contact -clear                       remove every row
```

- A row is stored canonically as `(min(A,B), max(A,B), μ)`. A second row for the same unordered
  pair **replaces** the first one's μ, as `mpm wall` replaces a face's μ (`OPS.cpp:350`).
- Rows are configuration: they may be given or cleared at any time, including between `mpm
  analyze` calls; the next step uses the rows present when it starts. `mpm reset` keeps them (it
  keeps walls and fixes too); it zeroes the cumulative tallies of §7.
- Returns 0. Rows are read back with `mpm debug contact rows` (§7).

### 2.2 Refusals at the command (each `WARNING mpm …` through `fail()`, `OPS.cpp:119-123`; nothing stored)

| Case | Message |
|---|---|
| missing arguments, or no `-mu` | `contact <bodyA> <bodyB> -mu <mu> \| -clear` |
| an unknown option | `contact -- unknown option '<opt>'` |
| a body no particle carries (§1) | `contact -- body <b> is unknown: no particle carries it (seed, add or load the body first)` |
| A = B | `contact -- body <b> is paired with itself: a contact row joins two different bodies` |
| μ < 0, NaN or ±inf | `contact -- -mu must be a finite number >= 0` |

### 2.3 Refusals at `mpm analyze` (each `ERROR mpm analyze -- …`, nothing changed)

| Case | Where | Message |
|---|---|---|
| mode A (`implicit`, `quasiStatic`) with a row (C9′) | `admitAnalysis`, beside the wall refusal (`Implicit.cpp:456-460`; printed at `:1330-1333`) | `` `mpm contact` is mode F only: implicit contact is decided with phase 8's seam (ADR 232 §9; 232m K1) `` |
| the wall refusal itself (K1: "now naming phase 8") | `Implicit.cpp:458` | `` `mpm wall` is mode F only: implicit contact is decided with phase 8's seam (ADR 232 §9) `` |
| route S (`routeSOn()`, `TwoPhase.cpp:1129-1135`) with a row | `routeSAdmission`, beside its wall refusal (`TwoPhase.cpp:1146-1148`) | `` `mpm contact` is refused with a two-phase body, a plate, pfix or a traction in route S (the u-p step carries one velocity field) `` |
| a row whose body has no particle at the step start | the mode-F prologue, before the step loop (`Pattern.cpp:952-1032`) | `contact row (<A>, <B>): body <b> has no particle` |

The step-time refusals of K6 and K6a are §6.

## 3. Fields and storage

### 3.1 Field assignment (K2)

At the start of every step: let `C` be the set of bodies named in at least one row, sorted
ascending, `C = {c_1 < c_2 < … < c_K}`. There are `NF = K + 1` fields:

- **field 0, the common field:** every particle whose body is not in `C`. It may be empty.
- **field k (1 ≤ k ≤ K):** the particles of body `c_k`. Fields 1…K are the **contact fields**.

`field(p)` is the particle's field. Two fields `f ≠ g` are **joined** iff both are contact fields
and a row `{c_f, c_g}` exists; `μ_fg` is that row's μ. Field 0 is never joined.

### 3.2 Layout (K7)

`nN = grid.numNodes()` (`Core.h:191-196`), `nd = ndm`. Every nodal array is **field-major**:

| Array | Index of (field f, node i, component a) |
|---|---|
| scalar (mass `m`, flags) | `f·nN + i` |
| vector (`p`, `fint`, `fext`, `v1`, `a`, `v*`, mass gradient `G`) | `f·nd·nN + nd·i + a` |

Inside one field the layout is today's (`nd·i + a`, e.g. `Core.h:1228`), so field f's block is a
single-field grid. The per-field arrays are the existing seven (`gm, gp, gfi, gfe, gv1, ga, gvs`,
`Core.h:1545`) plus `G`, and the per-node flags (`gact`, `gslave`) per field.

**Shared by all fields, not per field:** the particle arrays; the supports at the step-start
positions (`supStart, supNode, supS, supdS`, `Core.h:1542-1543`), built once
(`buildSupports`, `Core.h:1609-1626`); the threaded node→entry transpose (`Threads.h:253-385`),
filtered per field (§8); the grid conditions (`fc`, `presc`); the reference mass `m_ref`; the
classification and the normal of §4.5–§4.6. Memory: about `NF` times today's grid arrays, plus `G`.

### 3.3 The mass cutoff (per field; `m_ref` global)

```
m_ref       = max_p m_p              over ALL particles of the engine, every field  (Core.h:1591-1596)
active(f,i) ⇔ m_{f,i} > 0  and  imageCutoffMass(i, m_{f,i}) > c_m · m_ref        (Core.h:1269, :492-503)
```

`m_ref` is one number for the engine, never per field. `imageCutoffMass` is `m` on GIMP and linear
grids and `m·2^k` on a B-spline grid's face-layer node of `k` folding faces
(`tests/mpm_bspline_interface.md:186-187`). Each field tests its own mass. A node inactive in field
f has `v1_f = a_f = v*_f = 0` there (`tests/mpm_interface.md` §6.4), whatever the other fields do.

## 4. One explicit step with contact

Steps 1, 2, 6 and 7 of `tests/mpm_interface.md` §6 are unchanged: admissibility and Δt_c (§6.1;
contact does not change Δt_c), the load factor (§6.2), the commit and refusal (§6.7), the swap
(§6.8). Steps 3–5 become §4.1–§4.12 below, **in this order**. All shape functions and gradients are
evaluated at the step-start positions `x^n` (time `t_n`). `S_ip`, `∇S_ip` are the engine's support
entries; `∇S_ip` is the derivative **with respect to the particle position**, `∂S_i(x)/∂x` at
`x = x_p^n` (`tests/mpm_interface.md:113-115`; `Core.h:112-113`, `:146`, `:300-306`).

### 4.1 Supports

Once, for all particles, at `x^n`, exactly as today (`tests/mpm_interface.md` §4).

### 4.2 Per-field P2G (each term)

For every field f, over the particles p with `field(p) = f`, in ascending storage index p (§5):

```
m_{f,i}     += S_ip m_p
p_{f,i}     += S_ip m_p v_p^n
fext_{f,i}  += S_ip m_p (λ_{n+1} g + b_p)          b_p the particle body force, 0 if none   (Core.h:1229)
fint_{f,i}  −= V_p^n ( σ_p^n ∇S_ip − [avg_p] p̄_p ∇S_ip )                                    (Core.h:1230-1235)
G_{f,i}     += m_p ∇S_ip                                                     (the mass gradient, Q6)
```

and, for an averaged particle (anti-locking `fbar` on, `avg_p`), right after p's support entries,
its corner term into **its own field**:

```
fint_{f,c} −= V_p^n p̄_p ĝ_c       for each corner c of p's cell, ĝ_c = ±1/(2h) (2D), ±1/(4h) (3D) per axis   (Core.h:1238-1244)
p̄_p = (1/d) Σ_{a<d} σ_p,aa
```

`σ ∇S` is `(σ·∇S)_a = Σ_c σ_ac ∂S/∂x_c` (`tests/mpm_interface.md` §6.3). The anti-locking force is
`tests/mpm_antilocking_interface.md` C1 (`:217-229`) with `ĝ = ∇N(x_c)` at the step start
(`Core.h:1214-1216`).

**Anti-locking path per field.** `avg_p` is decided once per step from **the particle's own field**:
`avg_p` iff anti-locking is on and every corner `c` of p's cell is `active(field(p), c)` (§3.3, on
the P2G mass before folds), else the fallback (path 2). This is today's rule (`Core.h:1193-1206`)
with `m_{field(p)}` in place of the summed mass.

**The mass gradient `G` (Q6, a fixed convention).** `G_{f,i} = Σ_{p∈f} m_p ∇S_ip(x_p^n)`, at `t_n`,
with the same `∇S_ip` the internal force uses; it is formed once per step and never recomputed.
Because `∇S_ip` is taken with respect to the particle, `G_{f,i}` at a boundary node of body f points
**out of** body f, from its particles toward the node. Check (1D, linear hat, node i at x = 0,
body f's mass at x_p = −h/2): `∂S_i/∂x` at `−h/2` is `+1/h`, so `G > 0`, pointing from the mass
toward +x, out of the body.

### 4.3 Image folds, per field (B-spline grids with a `fix` face only; not in the oracle)

Each field folds as today's single field (`tests/mpm_bspline_interface.md` B6, `:80-85`;
`Core.h:1247-1262`, `:1657-1704`), on its own touched nodes:

- The slaved ghosts of field f are the touched ghosts of field f with an image (`imageOfNode`,
  `Core.h:466-486`). They fold **in field f's first-touch order**: ascending by the lowest support
  entry (over field f's particles, in §4.1's flattened entry order) that reaches them. An image
  not touched by field f joins field f's touched set.
- `m_{f,ι} += m_{f,g}`; `p, fint, fext` of field f: `x_{f,ι} += R_g x_{f,g}` with
  `R_g = Π diag(s_a)`, `s_a = −1` for a component the crossed face fixes (`Core.h:1674-1679`).
- **`G` folds with the geometric reflection:** `G_{f,ι} += P_g G_{f,g}`, `P_g = diag(q_a)`,
  `q_a = −1` on every axis along which the ghost was mirrored, `+1` otherwise (mass is even about
  the face, so its gradient's normal component is odd, whatever the face fixes).
- Then today's face-layer zeroing of `p, fint, fext` per field (`zeroFaceOdd`, `Core.h:1682-1697`),
  and for `G`: on the face layer of every `fix` face, the component along the face's axis is set
  to 0 (the body plus its reflection has a zero normal mass gradient on the symmetry plane).

GIMP and linear grids have no images: nothing of this runs (`Core.h:1660`, `:1684`).

### 4.4 Per-field trial update and conditions (K3′: no damping here)

For every field f and every non-slaved node i touched by f (`Core.h:1264-1288` without its damping
line):

```
inactive(f,i)  →  v1_{f,i} = a_{f,i} = 0, done (the node takes no further part in §4.5–§4.9)
vn_{f,i}       = p_{f,i} / m_{f,i}
v1_{f,i,a}     = vn_{f,i,a} + Δt (fint_{f,i,a} + fext_{f,i,a}) / m_{f,i}       undamped
apply the full condition operator to v1_{f,i}             (tests/mpm_interface.md §7; Core.h:1715-1759)
```

The condition operator is node-based and the same for every field (K8): every `wall` (with
friction), then every `fix`, then the mode-F `gridvel` prescription (`Core.h:1725-1758`;
`tests/mpm_soil_interface.md` D18, `:166-172`).

### 4.5 Node classification: K6 and K6a

Over every node i that is not slaved (the slave set is geometric: a ghost with an image is slaved in
every field that touches it), let `A(i) = { f : active(f, i) }`, ascending.

| `A(i)` | Class | Action |
|---|---|---|
| empty, or one field | free | nothing |
| `{f, g}`, f < g, joined | **pair**, A = f, B = g | §4.6–§4.8 with `μ = μ_fg` |
| `{f, g}` not joined (one of them is a contact field: `{0, k}`, or two contact fields with no row) | refused, **K6a** | the step is refused (§6) |
| three or more fields | refused, **K6** | the step is refused (§6) |

The classification is made once per step after §4.4, from §3.3's activity, and reused unchanged by
§4.11 (the masses do not change between them). **Every node is classified before any correction is
applied**; if any node is refused, no correction is applied and the step is refused (§6).

**Pair ordering:** A is always the **lower field index**, B the higher. The impulse `Δp` is
computed for A; B receives `−Δp`.

### 4.6 The normal (K4′)

> **Amended (Amendment 2, K4″):** at a pair node, the components of `G_A` and `G_B` that a
> `fix` holds at the node are zeroed before the normal below is formed (A2.1).

At a pair node, from §4.2's `G` (at `t_n`, after §4.3's folds):

```
NA = sqrt( Σ_a G_{A,i,a}² ),   NB = sqrt( Σ_a G_{B,i,a}² )            (§5 order; compared as these doubles)
if NA > NB:   n_a = G_{A,i,a} / NA
elif NB > NA: n_a = −G_{B,i,a} / NB
else (NA == NB, an exact tie):
              d_a = G_{A,i,a} − G_{B,i,a};  ND = sqrt( Σ_a d_a² )
              if ND > 0: n_a = d_a / ND
              else:      zero normal
n_A = n,  n_B = −n
```

- **Zero normal:** only the tie branch can produce one (`NA > NB` implies `NA > 0`). A zero-normal
  pair node takes **no correction in either projection** and is counted (§7). `!(ND > 0)` also
  catches an underflowed norm.
- Each component is a division by the norm, not a product with its reciprocal.
- `n` is the unit normal **out of A, into B** (Q6: `G_A` points out of A; `−G_B` points into B).
- **Swap.** Swapping the bodies' labels swaps the roles of `G_A` and `G_B` and gives `−n` bit for
  bit (the comparison, the negation and the difference are exact), so the corrected velocities of
  §4.7 are unchanged under a swap (C2).

### 4.7 The contact correction on the grid update (K3, in impulse form)

> **Amended (Amendment 1, K5′):** the gap `d` of A1.1 is computed after §4.6, and a node that
> approaches is corrected only if `d ≤ 0` (A1.2); otherwise it is flag 4, gap open.

At a pair node with a non-zero normal, with `v_A = v1_{A,i}`, `v_B = v1_{B,i}` after §4.4 (undamped,
conditioned) and `m_A = m_{A,i}`, `m_B = m_{B,i}`:

```
v_r,a  = v_A,a − v_B,a                                    relative velocity
v_rn   = Σ_a v_r,a n_a                                    (§5 order)
if not (v_rn > 0):   not approaching (strict): no correction
w_a    = v_r,a − v_rn n_a                                 tangential relative velocity
t      = sqrt( Σ_a w_a² )                                 |v_rt|
red    = (t > 0) ? min(μ·v_rn, t) : 0
c      = (t > 0) ? red / t : 0                            friction rule at |v_t| = 0: no tangential term
m_r    = (m_A · m_B) / (m_A + m_B)                        reduced mass
Δp_a   = −m_r · ( v_rn·n_a + c·w_a )                      impulse on A; B receives −Δp
v_A,a ← v_A,a + Δp_a / m_A
v_B,a ← v_B,a − Δp_a / m_B
```

**The v_cm form, and why this is it.** K3 writes the step with
`v_cm,a = (m_A v_A,a + m_B v_B,a) / (m_A + m_B)` (`Σp_b/Σm_b`, the momenta after the trial update
and the conditions). Since `v_A − v_cm = (m_B/m) v_r` and `v_B − v_cm = −(m_A/m) v_r`
(`m = m_A + m_B`):

- the approach test `(v_A − v_cm)·n_A > 0` (strict) is `v_rn > 0`; B's test `(v_B − v_cm)·n_B > 0`
  is the same;
- the normal velocity relative to `v_cm` is removed: afterwards `(v_A − v_B)·n = 0`;
- A's tangential velocity relative to `v_cm`, `Δv_t = (m_B/m) w`, is reduced by
  `min(μ|Δv_n|, |Δv_t|) = (m_B/m)·red` — the wall's impulse form (`tests/mpm_interface.md:292-305`;
  Bardenhagen, Brackbill & Sulsky 2000) with the wall's `v_n`, `v_t` taken relative to `v_cm`;
  `μ·m_r·v_rn/Δt` bounds the friction force at the node;
- `Δp_B = −Δp_A`: the pair's momentum is conserved (exactly in exact arithmetic);
- stick, `μ·v_rn ≥ t` (including `t = 0`), sends both fields to `v_cm`.

**The arithmetic above is normative** (the oracle follows it, not a `v_cm`-first form, which
cancels when `v_A ≈ v_cm`). `v_cm` itself is computed only for the dump of §7, by the expression
above.

### 4.8 Conditions again (K3a)

At every pair node where §4.7 corrected, the full condition operator of §4.4 is applied again to
**both** fields' `v1`. The conditions win: a correction cannot leave a fixed component, a wall's
penetration or a prescribed component behind (`tests/mpm_interface.md:307-310`, "a fixed component
wins"). The operator is idempotent, so applying it at other nodes would change nothing.

### 4.9 Damping on the net force (K3′), conditions, FLIP increments, slaves

For every field f and every active non-slaved node i touched by f, in this order:

```
if α_D > 0:                                                    (α_D = 0: this block is skipped)
    fnet_a = m_{f,i} ( v1_{f,i,a} − vn_{f,i,a} ) / Δt          the field's net post-contact force
    fnet_a ← fnet_a − α_D |fnet_a| sign(vn_{f,i,a})            sign(0) = 0
    v1_{f,i,a} = vn_{f,i,a} + Δt fnet_a / m_{f,i}
    apply the full condition operator to v1_{f,i}              (the conditions win over damping too)
a_{f,i,a} = ( v1_{f,i,a} − vn_{f,i,a} ) / Δt                   vn as in §4.4, the same number
```

- Damping acts on each field's net force **after** the contact correction and never on a field's
  force before it (K3′). It runs at every active node of every field, pair node or not, so the
  contact path has one rule. With `α_D = 0` (C0, C2, C3, C4, C6) nothing of it runs.
- Damping is not followed by a second contact pass: at a damped pair node the two fields may leave
  with a small `v_rn ≠ 0` (quasi-static use only, C5).
- **The corrected `v1` feeds both** the FLIP increment `a` here and, through G2P's particle
  velocities, the second projection (§4.10–§4.11).
- Then every field's slaves: `active(f,g) = active(f,ι)`, `v1_{f,g} = R_g v1_{f,ι}`,
  `a_{f,g} = R_g a_{f,ι}` (`Core.h:1289-1293`).

### 4.10 G2P from the particle's own field, and step-end admissibility

Today's step 5 (`tests/mpm_interface.md` §6.6; `Core.h:1295-1315`) with every grid value read from
**field(p)**:

```
v_p^{n+1} = α_F ( v_p^n + Δt Σ_i S_ip a_{field(p),i} ) + (1 − α_F) Σ_i S_ip v1_{field(p),i}
x_p^{n+1} = x_p^n + Δt Σ_i S_ip v1_{field(p),i}
```

Then Amendment 7's check on every trial centre, unchanged (`Core.h:1316-1334`).

### 4.11 The second projection, per field, with no-penetration contact

> **Amended (Amendment 1, K5′):** only pair nodes whose first-pass gap verdict is closed
> (`d ≤ 0`, A1.3) are eligible below; `d` is not recomputed.

```
p*_{f,i}   = Σ_{p∈f} S_ip m_p v_p^{n+1}              ascending p, per field
fold the slaves of field f (R_g, §4.3 order)
v*_{f,i}   = p*_{f,i} / m_{f,i}  if active(f,i), else 0
apply the second-projection condition operator to v*_{f,i}     (walls' no-penetration part, fix, gridvel; Core.h:1734-1736)
```

Then at every pair node with a non-zero normal, **reusing §4.6's `n`** (from `G` at `t_n`) and the
classification of §4.5, with a **fresh** relative velocity (equivalently a fresh `v_cm`) from the
conditioned `v*_A`, `v*_B` and the same masses:

```
v_r,a = v*_A,a − v*_B,a;   v_rn = Σ_a v_r,a n_a
if v_rn > 0:   Δp_a = −m_r · v_rn · n_a;   v*_A,a ← v*_A,a + Δp_a/m_A;   v*_B,a ← v*_B,a − Δp_a/m_B
```

No friction (the wall's second-projection rule, `tests/mpm_interface.md:307-310`: friction acts once
per step), no damping. Then the second-projection operator again at the corrected nodes (K3a), then
every field's slaves `v*_{f,g} = R_g v*_{f,ι}` (`Core.h:1355`). Nothing of this changes momentum:
the second projection only shapes `L` (`tests/mpm_interface.md` Amendment 5, F2).

### 4.12 Kinematics and the material, from the particle's own field

Today's step 5 tail (`Core.h:1356-1414`) with `v* = v*_{field(p)}`:
`L_p = Σ_i v*_{field(p),i} ⊗ ∇S_ip`; for an averaged particle the corner increment `ΔF_c` uses
`v*_{field(p)}` at its corners (`stepIncrement`, `Core.h:1499-1525`); the kernel, the material,
the push and the refusals are unchanged. Then steps 6 and 7 unchanged (`Core.h:1418-1434`).

## 5. Floating-point order (C0 asks rel 1e-12)

| Quantity | Order |
|---|---|
| `m_f, p_f, fext_f, fint_f, G_f` at a node | the particles of field f in ascending storage index p; within p, its support entry, then (averaged) its corner term (`Core.h:1223-1244`) |
| folds | per field, slaves in field f's first-touch order (§4.3); `image += sign·slave` |
| `σ·∇S`, `v_r·n`, `NA²`, `NB²`, `ND²`, `t²`, `L` | sum over the component index ascending, from 0.0 |
| `v1` trial | `vn + Δt·(fint + fext)/m`, with `fint + fext` summed first |
| `m_r` | `(m_A * m_B) / (m_A + m_B)` |
| `Δp_a` | `−m_r * (v_rn * n_a + c * w_a)`; projection 2: `−m_r * v_rn * n_a` |
| `fnet_a` | `m * (v1_a − vn_a) / Δt` |
| `p*_f` | as `p_f` |
| §7 sums | per-node values summed in ascending public node id, from 0.0 |

The oracle may vectorize, provided each sum keeps this order where a cancellation is possible (the
contact node sums, `v_rn` near 0). The C++ keeps it everywhere (§8).

## 6. K6 and K6a: the refusal and the rollback

- **When.** At §4.5, before any correction, any particle update or any material call.
- **Engine message** (`err`), naming the **lowest** refused node id:
  - K6, three or more fields: `contact: grid node <id> carries the mass of <k> fields (<labels>);
    v1 admits at most two contacting fields per node (232m K6); step refused, nothing changed`
  - K6a, two fields not joined: `contact: grid node <id> carries the mass of two fields with no
    \`mpm contact\` row between them (<labels>): they would pass through each other (232m K6a); add
    a row; step refused, nothing changed`
  - `<labels>`: the active fields in field order, a contact field as `body <c_f>`, the common field
    as `common (bodies <b…>)` with the distinct body ids, ascending, of its particles that have a
    support entry at the node or at a ghost slaved to it.
- **Host line** (`Pattern.cpp:1214-1223`): `ERROR mpm analyze -- step failed at t = <t_{n+1}>:
  <err> (step <k> of this mpm analyze); particles keep their committed state`, `k` the 1-based index
  of the step in the current `mpm analyze` call. The step suffix is added for K6 and K6a refusals
  only; the other failure lines keep their text.
- **Rollback.** The engine resets the grid and returns −1 with every particle array untouched and
  no material called, as Amendment 7's refusal does (`Core.h:1328-1333`). The host takes today's
  failed-step path: `Domain::revertToLastCommit()`, the message, the loop ends
  (`Pattern.cpp:1214-1223`). Mode F has no retry: `mpm analyze` returns −1 with the state of the
  last accepted step.
- **Tallies** of a refused step (§7): `accepted = 0`, `nRefused` = the number of refused nodes,
  every other per-step count and sum 0, no dump records; the cumulative sums unchanged.
- C8 tests both cases.

## 7. `mpm debug contact` (K9) and the C0 dump

```
mpm debug contact                 -> 16 doubles (below; index 15 by Amendment 1, A1.6)
mpm debug contact rows            -> [A B μ]* in ascending (A, B)
mpm debug contact record on|off   -> 0; on: keep the dumps of every step attempt (default off)
mpm debug contact nodes           -> the pair-node dump of the last attempt (empty when off)
mpm debug contact grid            -> the field-node dump of the last attempt (empty when off)
```

**The 15 values** (the last mode-F step attempt of the epoch, then cumulative; Amendment 1 adds
index 15, `nGapOpen`, A1.6):

| # | Name | Definition |
|---|---|---|
| 0 | `nRows` | rows now |
| 1 | `accepted` | 1 the last attempt was accepted; 0 it failed (K6/K6a, A7, a kernel or material refusal); −1 no contact step attempted in this epoch |
| 2 | `nPair` | pair nodes (§4.5) |
| 3 | `nApproach` | pair nodes corrected in §4.7 (non-zero normal, `v_rn > 0`) |
| 4 | `nStick` | of those, `μ·v_rn ≥ t` (includes `t = 0`) |
| 5 | `nZeroNormal` | pair nodes with a zero normal (§4.6) |
| 6 | `nRefused` | nodes refused at §4.5 (K6 and K6a) |
| 7 | `Jn` | `Σ m_r·v_rn` over the §4.7 corrections (N·s) |
| 8 | `Jt` | `Σ m_r·red` over the §4.7 corrections (N·s) |
| 9 | `W` | `Σ ½ m_r ( v_rn² + red·(2t − red) )` over the §4.7 corrections (J) |
| 10 | `nSteps` | accepted contact steps in this epoch |
| 11–13 | `JnCum`, `JtCum`, `WCum` | 7–9 summed over the accepted contact steps of this epoch, in step order |
| 14 | `nApproach2` | pair nodes corrected in the second projection (§4.11) |

- **K9 formulas (Q4).** Per corrected node, the normal impulse is `m_r·v_rn`, the tangential
  impulse `m_r·red`, and `W_i = ½ m_r (v_rn² + red (2t − red))`, the kinetic energy the correction
  removes from the grid: `v_cm` is unchanged, `KE = ½ m |v_cm|² + ½ m_r |v_r|²`, and afterwards
  `|v_r'| = t − red`, so `ΔKE = ½ m_r (|v_r|² − (t − red)²)`, written without the cancellation.
  The second projection does not change momentum and is not counted; damping (§4.9) is not
  counted. `W` is reported (R row), not gated.
- `accepted`, the counts and the sums are of the **attempt**; only an accepted step adds to 10–13.
  `mpm reset` zeroes 1–14 (`accepted = −1`); `mpm contact -clear` does not.
- Unknown sub-queries keep today's `debug -- unknown query` message (`OPS.cpp:745`).
  `mpm debug activeNodes` and `mpm debug affineCheck` are unchanged (single-field hooks).

**The pair-node dump** (`nodes`; C0 (i) and C5's pressure), one record per pair node, ascending
public id, length `12 + 9·nd` (`13 + 9·nd` with Amendment 1's `d` appended, A1.7):

```
id, fA, fB, bodyA, bodyB, flag, mA, mB,
GA[nd], GB[nd], n[nd],                      §4.2–§4.6 (n = 0 for a zero normal)
vA0[nd], vB0[nd], vcm[nd],                  §4.4's conditioned v1, before §4.7; vcm by §4.7's expression
v_rn, t, red, dp[nd],                       §4.7 (0 where not computed, below)
vA1[nd], vB1[nd],                           after §4.7 and §4.8, before §4.9
dW                                          the node's term of W
```

`fA < fB` field indices, `bodyA`, `bodyB` their bodies. `flag`: 0 zero normal, 1 not approaching,
2 sliding (`red < t`), 3 stick. Not computed, hence 0: `v_rn, t, red, dp, dW` for flag 0;
`t, red, dp, dW` for flag 1 (which carries `n` and `v_rn`). For flags 0 and 1, `vA1 = vA0`,
`vB1 = vB0`.

**The field-node dump** (`grid`), one record per (field, node) with `active(f, i)`, field-major:
fields ascending, then public id ascending; slaved ghosts excluded; length `2 + 1 + 5·nd`:

```
f, id, m, G[nd], p[nd], v1[nd], a[nd], vs[nd]
```

`m, G, p` after §4.3's folds; `v1`, `a` the final values of §4.9; `vs` the final `v*` of §4.11.
With these two dumps the oracle can diff one grid update per node and per field.

## 8. Threads (K7)

- `Engine::advance` dispatches to the contact step when a row exists, before today's thread
  dispatch (`Core.h:1170-1172`): serial or threaded contact step; the off path is untouched.
- **Gather.** The threaded contact step reuses `buildSupportsThreaded` and `transposeThreaded`
  (`Threads.h:204-385`). Field f's sum at node i walks the node's entry list `tEntry[tPtr[t] ..)` in
  ascending entry order (`Threads.h:431-471`) and **skips entries whose particle is not in f**. Each
  field's sum is therefore the serial per-field scatter's sum, in the same order (§5).
- **Fold order.** Field f's slaves, ordered by their first entry of field f (`Threads.h:527-549`
  does it with the first entry of all particles; per field it is the first entry of a field-f particle).
- **Per-node loops** (§4.4–§4.9, §4.11's divisions, conditions and corrections) are independent per
  node: no node reads another node's values in the same loop.
- **Reductions.** The counts are integers; the lowest refused node id is a min; `Jn`, `Jt`, `W`
  are summed serially over the pair nodes sorted by id (the contact interface, small); the dumps are
  written in sorted order. So 1/2/4/8 threads are bit-identical to 1 thread, tallies and dumps included.
- The materials, the commit and the rest of the step are today's threaded path (`Threads.h:684-829`).
- The serial fallback (`Threads.h:387-397`) calls `advance` with one thread: it reaches the serial
  contact step.

## 9. Restart (K10 as ruled on Q5; C9′)

> **Superseded for mode F by WP-301 (2026-12-14).** Mode F saves and restores, and pack version 6
> carries the rows and the 16 values of `mpm debug contact` (index 0 is the row count; the dumps
> are not packed): `tests/mpm_interface.md` §6.9. The first two bullets below are history; C9′
> (mode A refuses a row at its first `mpm analyze`) and K10 stand.

- **No restart with contact in v1.** Mode F refuses a database save (`Pattern.cpp:380-391`, "the
  explicit engine has no restart path"), and mode A refuses a contact row at its first `mpm analyze`
  (§2.3). Contact rows therefore never reach a restart pack.
- **No pack change:** `MPM_PACK_VERSION` stays 5 (`Implicit.cpp:1556`); `packState` / `unpackState`
  are untouched. Rows and tallies are not packed.
- **C9′:** the existing mode-A restart tests pass unchanged (part of C1), and an `mpm contact` row
  in a mode-A model is refused at its first `mpm analyze` with §2.3's message.
- **No Contract 2 change** (K10): body ids already reach the file; contact output is `mpm debug
  contact` only.
- Mode-F restart with contact is a follow-up issue.

## 10. Case-file keys and observables (for `tests/mpm_contact_cases.txt`, 232m-V)

The `tests/mpm_cases.txt` format (its header, `:1-56`), plus:

| Key / observable | Meaning |
|---|---|
| `contact <A> <B> <μ>` | a row (§2.1) |
| `expect contact_last eq <16 values>` (Amendment 1) | `mpm debug contact` after the last step |
| `expect contact_nodes eq nodes tol …`, then `cnode <record>` lines | the pair-node dump of the last step (§7) |
| `expect contact_grid eq grid tol …`, then `cgrid <record>` lines | the field-node dump of the last step (§7) |
| `expect contact_refused_node eq <id>` with `refused_step` | the K6 / K6a refusal (§6) |
| `momentum <body>`, `KE <body>` | as `tests/mpm_interface.md` §10, restricted to a body |

## 11. Sources

- Bardenhagen, S.G., Brackbill, J.U., Sulsky, D. (2000). The material-point method for granular
  materials. *CMAME* 187, 529–541. — multi-velocity contact, Coulomb friction in impulse form (§4.7),
  as already cited for the wall (`tests/mpm_interface.md:292-305`, `:444-445`).
- Huang et al. (2011), multi-velocity contact for MPM, as cited by the 232m brief (K3). The
  bibliographic record is to be verified by 232m-V from the paper before the guide cites it; this
  file uses nothing from it beyond K3's statement.
- The normal's sign (§4.2, §4.6) follows from the engine's gradient convention (Q6); the
  larger-gradient choice is K4′, ruled from 232m-V's C4 prototype (`wp-briefs.md` "232m",
  Round-1 rulings).

## 12. Round-1 points and their rulings (`a5eaf5834`)

| Point | Ruling | Where here |
|---|---|---|
| Q1 `bspline3` | admitted | §1 |
| Q2 two fields not joined | accepted as K6a: refused | §4.5, §6 |
| Q3 conditions after the correction | accepted as K3a, both projections | §4.8, §4.9, §4.11 |
| Q4 dissipation formula | accepted | §7 |
| Q5 restart | no restart with contact, no pack change, C9′ | §9 |
| Q6 the sign of `G` | a fixed convention | §4.2 |
| 232m-V: the normal | K4′ replaces K4: the larger-gradient normal | §4.6 |
| 232m-V: damping | K3′: on the net post-contact force | §4.4, §4.9 |

## Amendments

### Amendment 1 — K5′, the extent gap test (owner ruling, 2026-12-04)

**Why.** With the velocity criterion alone (K5), pair nodes engage before the surfaces meet:
0.6–1.5 h in C5 (a/8: a/a_H 1.631, p0/p0_H 0.607) and 2.3–3.0 h along C3's 45° line (contact
restitution below single-field, `W_cum` growing with refinement). 232m-V's numpy prototype of the
extent test, rerun by the orchestrator at a/8: a/a_H 1.185, p0/p0_H 0.777, P/P_t 1.032; C4 holds
(slide ratio 1.0012, stick 3.57e-4 m). K5′ replaces K5: a pair node is corrected only when it
approaches **and** the two bodies' particle extents along `n` meet or overlap.

**A1.1 The gap at a pair node** (new §4.6a, after §4.6's `n`, before §4.7's approach test). At every
pair node `i` with a non-zero normal:

```
l_p  = Σ_a |n_a| · lp_{p,a}                                   p's half-extent along n
s_A  = max over e ∈ E_A(i) of ( Σ_a x̂_{e,a} n_a + l_{p(e)} )   A's farthest extent toward B
s_B  = min over e ∈ E_B(i) of ( Σ_a x̂_{e,a} n_a − l_{p(e)} )   B's nearest extent toward A
d    = s_B − s_A                                               d ≤ 0: the extents meet or overlap
```

- `x_p`, `lp_p` (the particle half-lengths, `lp_{p,a}` per axis) are the particle state at `t_n`,
  the same instant as `G` and the supports (§4.1). **Non-predictive:** no `Δt·v_rn` term.
- `E_f(i)`, the **entries of field f at node i**: every support entry (§4.1) at node `i` of a
  particle of field f with `S_ip > 0`, with `x̂_e = x_p^n`; and, when `i` is the image of slaved
  ghosts (§4.3), every entry with `S > 0` of a field-f particle at each ghost `g` slaved to `i`,
  with `x_p^n` **reflected** about the face plane(s) the ghost crossed: `x̂_{e,a} = 2 c_a − x_{p,a}`
  on each axis `a` along which `g` was mirrored (`c_a` that face's coordinate: the grid's lower
  bound `x0_a` or upper bound `x0_a + n_a h`, the planes `imageOfNode` reflects node indices about,
  `Core.h:472-492`), `x_{p,a}` otherwise. `lp` is not reflected. GIMP and linear grids have no images: `E_f(i)` is the node's own
  entries (the oracle's scope).
- `E_A(i)` and `E_B(i)` are not empty: `active(f, i)` needs `m_{f,i} > 0`, hence an entry with
  `S > 0` at `i` or at a ghost slaved to it.
- **Folds.** `s_A` and `s_B` are a max and a min, not sums: the ghost entries above join the image's
  extremum directly; nothing is added or signed. Max and min do not depend on the order of the
  entries.

**A1.2 The decision** (§4.7's first line becomes):

```
if not (v_rn > 0):   flag 1, not approaching (strict, unchanged): no correction
elif d > 0:          flag 4, gap open: no correction
else:                the §4.7 correction (flag 2 sliding, flag 3 stick), then §4.8
```

`d` is computed at every pair node with a non-zero normal (flags 1–4); a zero normal (flag 0) takes
no gap test and no correction, as before. `d` is compared as the double `s_B − s_A`; `d == 0` is
closed. The classification (§4.5, K6 and K6a) is unchanged: it does not look at `d`.

**A1.3 The second projection** (§4.11) **reuses the gap verdict** of A1.2 per node and does not
recompute `d`: a pair node is eligible for the no-penetration correction iff its normal is non-zero
**and** its `d ≤ 0` from A1.1. The approach test there stays fresh, as frozen (`v_rn > 0` from the
conditioned `v*`). A flag-4 node therefore takes no correction in either projection; a flag-1 node
with `d ≤ 0` can still be corrected in the second projection, as before the amendment.

**A1.4 The order in the step** (§4): §4.1–§4.5 unchanged → §4.6 the normal → **A1.1 the gap** →
§4.7 with A1.2's decision → §4.8 → §4.9 → §4.10 → §4.11 with A1.3 → §4.12.

**A1.5 Floating-point order** (§5, new rows). `l_p`: `Σ_a |n_a| * lp_{p,a}`, axes ascending, from
0.0. `x̂·n`: axes ascending, from 0.0; then `(x̂·n) + l_p` for A, `(x̂·n) − l_p` for B. The
reflection: `2.0 * c_a − x_{p,a}`. The extrema are order-independent, so 1/2/4/8 threads stay
bit-identical (§8): each pair node reads its own and its slaved ghosts' entry lists from the
transpose, filtered by field, read-only.

**A1.6 Tallies** (§7): **16 values**. New index 15:

| # | Name | Definition |
|---|---|---|
| 15 | `nGapOpen` | pair nodes rejected by the gap test in §4.7: non-zero normal, `v_rn > 0`, `d > 0` (flag 4) |

`nApproach` (3) keeps counting the corrected nodes only (flags 2 and 3), so a flag-4 node is in
`nGapOpen`, not in `nApproach`. `Jn`, `Jt`, `W` are unchanged (corrected nodes only). `mpm reset`
zeroes 1–15 (`accepted = −1`). A refused step (§6) has `nGapOpen = 0`. §10's
`expect contact_last eq <15 values>` becomes `<16 values>`.

**A1.7 The pair-node dump** (§7, `nodes`): one column `d` **appended at the end** of each record,
after `dW`; length `13 + 9·nd` (the frozen record is `12 + 9·nd`: 8 scalars, `GA, GB, n, vA0, vB0,
vcm` (6 nd), `v_rn, t, red` (3), `dp` (nd), `vA1, vB1` (2 nd), `dW` (1)). `d` is 0 for flag 0.
Flag 4 is dumped as flag 1 is: `n`, `v_rn` and `d` computed; `t, red, dp, dW` 0; `vA1 = vA0`,
`vB1 = vB0`. The field-node dump (`grid`) is unchanged.

### Amendment 2 — K4″, fixed components leave the normal (owner ruling, 2026-12-04)

**Why** (232m-V's C5 diagnosis). At a pair node on a `fix xmin x` symmetry plane the mass gradient
has no mirror mass to cancel its x part, so K4′ gives an almost horizontal normal,
`n = (−0.999, −0.041)`. Both fields have `ux` fixed there, so `v_rn ≈ 0`: the node is never
corrected, and the bodies overlap at the plane by 0.14 h.

**A2.1 The rule** (new first step of §4.6, after §4.5 and §4.3's folds). At every pair node `i`, for
every component `a` that the `fix` conditions hold at `i`, set

```
G'_{A,i,a} = 0,   G'_{B,i,a} = 0;        every other component: G' = G
```

and form §4.6's normal (`NA`, `NB`, the tie, the zero test) from `G'_A`, `G'_B` in place of
`G_A`, `G_B`.

- **"Held by `fix` at `i`"** is exactly the `fix` part of §4.4's condition operator: component `a`
  is held when some face `F` has node `i` on its layer (`ijk_d ≤ 0` for the lower face of axis `d`,
  `ijk_d ≥ n_d` for the upper; `Core.h` `applyConditions`) and `F`'s `fix` mask contains `a`. The
  operator is node-based and the same for every field (K8), so a component held at `i` is held in
  both fields.
- `wall` and `gridvel` do not zero anything.
- **Zero result:** if `G'` gives a zero normal (both zeroed vectors equal, the tie branch with
  `ND = 0`), §4.6's zero-normal path applies unchanged: flag 0, no correction in either
  projection, counted in `nZeroNormal`.
- **Everything downstream uses this `n`:** the gap of A1.1 (`l_p`, `x̂·n`), §4.7, §4.8, the second
  projection (§4.11 reuses `n`), and the swap argument (zeroing the same components of both
  vectors keeps it bit-exact).
- **`G` itself is unchanged:** P2G, §4.3's folds (and their face-layer zeroing on B-spline grids)
  and the field-node dump keep the raw `G`.
- **Scope:** every basis, since `fix` acts on GIMP and linear grids too. A pair node away from
  every fixed face is unchanged, so C0's cases away from faces are unchanged.

**A2.2 The dump** (§7). The pair record's `GA`, `GB` stay the raw `G_{A,i}`, `G_{B,i}` (after §4.3);
`n` is the normal formed from `G'`. The record length is unchanged (`13 + 9·nd`).

**A2.3 Floating-point order.** The zeroing assigns `0.0`; nothing else changes in §5.
