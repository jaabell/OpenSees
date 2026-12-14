# WP-301 — mode-F database restart, with the `mpm contact` rows: Round-1 design note

Worker 301-C, 2026-12-14. Branch `wp/301-mpm-modef-restart` @ `b4024539a` (base `ladruno` @
`d5f9d0046`). Every file:line below is quoted from this branch. The owner's D1–D5 (#1221) and the
gates G1–G5, G1m and R (`wp-briefs.md`, "## WP-301") are taken as frozen; nothing here reopens
them. Questions for the orchestrator are numbered Q1… at the end. No engine code, no numbers.

## 1. The header and the dbTag scheme (D1)

**Today.** `LadrunoMPMPattern::sendSelf` (`LadrunoMPMPattern.cpp:432`) refuses mode F at
`:434-439` ("database save is refused in mode F (ADR 232 §5.2): the explicit engine has no
restart path") and mode A before its first step at `:440-445` (`if (eles.empty() &&
eng.P.size() > 0)`). The header is `static ID hdr(8);` (`:460`) with `hdr(6) = 232;` as a magic
and `hdr(7) = 0;` (`:468`), unused. The payload goes under a second dbTag: `if (hostPayloadDbTag
== 0) hostPayloadDbTag = theChannel.getDbTag();` (`:450`), after the LEGACY quirk
(`ledger/quirks/LEGACY-filedatastore-silently-clobbers-same-type.md:7-8`: "`FileDatastore` files
entries per (type, size) and keys by (dbTag, commitTag) within that file — same type + same size
+ same tags = same slot"). The time series follows with its own dbTag, kept by `setDbTag`.

**Decision — the header stays `ID(8)`; `hdr(7)` becomes the material count N.**
- Mode F writes `hdr(7) = N = mats.size()` (= `eng.P.size()`); mode A keeps writing 0. Every
  header written before WP-301 has `hdr(7) = 0` (`:468`), so an old header reads as "no materials
  follow", which is mode A. The size stays 8, so an old record is found where it always was
  (FileDatastore names the file by size: `FileDatastore.cpp:241-244`, `".IDs." <size>.<commitTag>`).
- After the payload Vector and before the time series, mode F sends **one** ID of length 2N, the
  per-particle headers `[classTag_p, dbTag_p]` in particle order, **under `hostPayloadDbTag`**.
  That tag holds only the payload *Vector*; an ID under it is another type, so it lives in
  another file (`.IDs.` vs `.Vects.`, `FileDatastore.cpp:241-244`; MySQL keeps `IDs` and
  `Vectors` in separate tables, `MySqlDatastore.cpp:327`, `:470`) and cannot clobber the payload.
  It can never meet the pattern's own `ID(8)` either, which lives under `this->getDbTag()`. This
  avoids a third dbTag that the 8-slot header has no room to carry (Q1).
- Then each material: `mats[p]->sendSelf(commitTag, theChannel)` in particle order. Its dbTag is
  the material's own, drawn once with `theChannel.getDbTag()` and kept with `setDbTag`, so a
  second save reuses it — `LadrunoMPMPoint::sendSelf` does exactly this (`LadrunoMPMPoint.cpp:
  1513-1517`: `int matDbTag = mat->getDbTag(); if (matDbTag == 0) { matDbTag =
  theChannel.getDbTag(); if (matDbTag != 0) mat->setDbTag(matDbTag); }`). One dbTag per material
  means N same-size Vectors of one class share a file but never a key.
- A null `mats[p]` sends `classTag = -1, dbTag = 0` and nothing else (D1). In mode F the normal
  paths never leave one null — `addParticle` and `seedBody` always `mats.push_back(copy);`
  (`:732`, `:764`) — the null comes only from mode A's hand-removed element
  (`LadrunoMPMImplicit.cpp:157`, `mats[p] = 0; // deleted with its element`) carried into a later
  epoch. The branch is defensive, as D1 asks.

**Order inside `recvSelf`** (`:482-512` today): `ID(8)` → payload → `unpackState` →
**[mode F] the 2N headers and the N materials** → time series → `closeOutput()` (`:511`). The
materials come after `unpackState` because N comes from the restored particle count and the mode
from the payload; the cross-checks are: `hdr(7) == eng.P.size()` when the payload says mode F,
`hdr(7) == 0` otherwise; either mismatch refuses the restore as corrupt.

## 2. How `recvSelf` rebuilds `mats`, and everything the host derives from them

**Rebuild.** For each p: `classTag == -1` → `mats[p] = 0`; else `theBroker.getNewNDMaterial
(classTag)`, `setDbTag(dbTag)`, `recvSelf(commitTag, theChannel, theBroker)`, `mats[p] =` it —
`LadrunoMPMPoint::recvSelf` without the element (`LadrunoMPMPoint.cpp:1585-1597`). Every admitted
class is in the broker: `FEM_ObjectBrokerAllClasses.cpp:2426` (ElasticIsotropicPlaneStrain2d),
`:2456` (LadrunoJ2), `:2482` (LadrunoHS), `:2588` (DruckerPragerPlaneStrain), `:2618-2624`
(LadrunoSANISAND and its 3D / PlaneStrain wrappers); the pattern itself is `:2816`.
`matOwnedByEle` stays empty (`unpackState` clears it, `Implicit.cpp:1849`), so the destructor owns
them: `if (p >= matOwnedByEle.size() || !matOwnedByEle[p]) delete mats[p];` (`Pattern.cpp:348-349`).

Today `unpackState` ends with `mats.assign(eng.P.size(), (NDMaterial *)0);` (`Implicit.cpp:1850`)
— right for mode A, whose `relinkElements` fills them (`:629-650`, `mats[p] = e->material();`
at `:645`). Mode F fills them in `recvSelf` right after.

**Every use of `mats` (grep `\bmats\b` over `SRC/domain/pattern/ladrunoMPM/`), and what a restored
host must re-derive:**

| Derived from `mats` | Where | After a mode-F restore |
|---|---|---|
| The `Mats` adapter | `Mats(std::vector<NDMaterial *> &m) : mats(m)` (`Pattern.cpp:83`), `adapter = new Mats(mats);` (`:313`, `:330`) | Holds a reference to the member vector: sees the new pointers, nothing to do. Its `failTrial` / `failCommit` / `injected` are debug hooks, not restored. |
| `matThreaded`, thread split | `safe = mats[p] != 0 && ...ladrunoThreadSafeUpdate() && ...Form()` (`:1096-1097`), `eng.matThreaded = safe;` (`:1104`) | Recomputed at every `mpm analyze`; nothing stored. |
| `elastic[p]` | `elastic.push_back(isEl ? 1 : 0);` (`:733`, `:765`) | Packed (`k.putv(elastic);`, `Implicit.cpp:1634`). |
| SANISAND class-wide flag | `static char unsigned mElastFlag;` (`ManzariDafalias.h:557`); `unpackState` re-asserts it: `if (sanisandStage != 0) LadrunoSANISAND::ladrunoRestoreStageFlag(sanisandStage);` (`Implicit.cpp:1843`) | **Ordering hazard.** `ManzariDafalias::recvSelf` writes the class flag: `mElastFlag = (int)data(25);` (`ManzariDafalias.cpp:884`). In mode A the elements (and their materials) are received before the load patterns, so the pattern's re-assert comes last. In mode F the materials arrive *after* `unpackState`, so each SANISAND `recvSelf` would overwrite the re-assert. **The mode-F branch repeats the same re-assert after the material loop** (same condition, so mode A is untouched). |
| HS per-tag stage | `hsWalked` packed v4 (`Implicit.cpp:1661-1662`) | `LadrunoHS::recvSelf` writes its own registry: `ladrunoHSTagStageMap()[this->getTag()] = stage_;` (`LadrunoHS.cpp:1867`). Order-free. |
| Stage walk, guard, soil queries | `stageWalk` (`Soil.cpp:145`), `stageGuard` (`:233`), `anySoil` (`:258`), `unsymmetricSoil` (`:291`), `soilStageRequest` (`:111`) | Computed on demand from `mats`. The walk's Parameters are transient (`std::map<int, std::unique_ptr<Parameter>> P;`, `Soil.cpp:183`); `stageRegs` holds ids only. Nothing to do. |
| User `parameter … loadPattern` bindings | `paramRefs.push_back(...)` (`Pattern.cpp:548`, `:570`) | After `wipe` the Parameters are gone; `Parameter::sendSelf` is a no-op (`Parameter.cpp:265-270`), so the deck re-issues `parameter` after a restore, as in mode A. For a restore *without* `wipe` see §2a. |
| Two-phase / route S | `mats[p]->getInitialTangent()` per body (`TwoPhase.cpp:282-283`); `routeSConstants` each analyze | Recomputed per `mpm analyze`. `twoPhase`, `piC`, `pw…` packed v5. The drained-pencil cache (`pencilDt`, `pencilCell`, `pencilAge`) is a step-size guard only (`Pattern.cpp:1175-1190`), never a state input; the restored host starts with `pencilDt = -1` and recomputes it. |
| `criticalTimeStep`, ghost spring | `normalModulus` → `getInitialTangent()` (`Pattern.cpp:140`), `mpmGhostSpring` (`Implicit.cpp:165-168`) | From the restored parameters; a good check that they came back. |
| Admission of new particles | `admitMaterial` → `OPS_getNDMaterial(matTag)` (`Pattern.cpp:611`) | Only before the first step (`stepped` is packed). A deck that adds particles after a D5 restore must define the material again — documented. |

**Threaded per-thread material copies:** none. `grep getCopy` over the directory finds only
`admitMaterial`'s `proto->getCopy(...)` (`Pattern.cpp:617`) and the host's own refusing
`getCopy` (`:529-531`). WP-253's threaded calls run on the particle's own instance
(`setTrialStrainThreaded`: `NDMaterial *mat = mats[p];`, `Pattern.cpp:227`).

### 2a. Restore without `wipe`

`Domain::recvSelf` has a second branch, taken when the geometry tag is unchanged (`} else {`,
`Domain.cpp:4455`), which calls `recvSelf` **on the live host**:
`theLP->recvSelf(commitTag, theChannel, theBroker)` (`:4512-4518`). In mode F the host then owns N
materials that `mats.assign(…, 0)` (`Implicit.cpp:1850`) would leak, and `paramRefs` point into
them. The mode-F `recvSelf` therefore first runs `detachParameters()` and deletes the materials it
owns, as the destructor does (`Pattern.cpp:334-351`). The `v < 6` branch of `unpackState` also
clears `eng.contact` and calls `eng.contactResetTallies()`, so a live host never keeps old rows
(D3: v1–v5 "restore with no rows"). A test covers it (Q7).

**Round 4 (the ready-flip critic).** Two conditions decide the branch, and the first test met
neither: `Domain::recvSelf` rebuilds when `currentGeoTag == 0 || lastChannel !=
theChannel.getTag() || domainData(0) != currentGeoTag` (`Domain.cpp:4094`). A second `database
File` makes a new FileDatastore and so a new channel tag; and a Domain holding only the host
never stamps a change (`addLoadPattern` calls `domainChange()` only for a pattern with SPs), so
`currentGeoTag` stays 0. The Q7 row now reuses the datastore the save opened and adds one fully
fixed stray node (stamps a change; mode F refuses a free FE DOF), and asserts `mpm debug
restoreProbe` = [1, N]: one `recvSelf` on the object the deck built, which released its own N
materials. The numbers alone could not catch a missing `releaseOwnMaterials` (the old materials
just leak); the probe's second entry can.

**A failed restore.** Every `return -1` after `mats.assign(nMat, 0)` first calls
`releaseOwnMaterials()`, which now also clears a block of nulls, so `mats.size() != P.size()`
and `mpm analyze`'s size guard refuses; `criticalTimeStep` gained the same guard
(`materialsComplete()`). A particle record with classTag −1 is refused as corrupt in mode F (a
mode-F particle always holds a material). G5 row: delete the DruckerPrager records'
FileDatastore file (`.VECs.45.<tag>`) between save and restore; `restore` errors and both
queries refuse, with the host live (stray node) or rebuilt (`wipe`).

**Round 5 (`/code-review high`).** Two defects of the live path.
(1) *A refused restore must leave the host untouched, or refusing.* `unpackState` assigned the
particles, the grid and `theMode` before it refused a version-below-6 pack naming mode F, and its
contact-row check returned after the particles were overwritten and the rows cleared; on a live
mode-A host (`releaseOwnMaterials` deletes nothing: element-owned) the host then read as mode F
with mode-A particles, and the size guard let `mpm analyze` run. Now `recvSelf` receives the
payload and runs `peekPack` (version; `theMode` at payload index 29 for every version) before it
touches anything; the contact rows go into a local map, moved in only when all are valid; and
any failure after the first write marks the host restore-refused (`recvSelf` wraps
`recvSelfBody`): `mpm analyze`, `mpm reset` and `criticalTimeStep` refuse until a restore
succeeds. A full validate-then-write of the pack would duplicate `unpackState`; the flag is the
smallest change that guarantees no step reads a mixed state. G5 row: a v6 mode-A pack whose row
is patched to (2, 1) in the payload file, restored without `wipe` (no step between save and
restore: a mode-A step re-seeds elements, a Domain change, and the host would be rebuilt).
(2) *Parameters.* `releaseOwnMaterials` ran `detachParameters`, which `clean()`ed every
Parameter in `paramRefs`, the soil-stage ones included, though those point at the host, which
survives; the Parameter stayed in the Domain under its tag, so `updateParameter` reached nothing
and re-issuing the tag was refused as a duplicate, and a staged deck silently stayed in stage 0.
Now a `ParamRef` records whether it is host-bound and, if not, its argv:
`detachMaterialParameters` cleans only the material-bound ones and sets them aside, and
`rebindParameters` registers them with the restored materials at the end of a clean restore (a
WARNING names a tag no restored material answers). G3 row: a staged HS / SANISAND deck switches
stage past the save, is restored in place, switches again through the same `updateParameter`,
and equals the uninterrupted run.

## 3. Pack v6 (D2) and the older packs (D3)

**Now.** `const int MPM_PACK_VERSION = 5;` (`Implicit.cpp:1571`). `setPackVersion` accepts
`v != 1 && v != 2 && v != 3 && v != 4 && v != MPM_PACK_VERSION` → −1 (`:1576`); `unpackState`
refuses `ver != MPM_PACK_VERSION && ver != 4 && ver != 3 && ver != 2 && ver != 1` (`:1701`). With
the constant at 6 both lists gain an explicit `5`, and the knob's usage text
(`OPS_LadrunoMPM.cpp:775`, `"debug packVersion 1|2|3|4|5"`) gains `|6`. No existing test asserts
that text (grep over `tests/*.py`).

**The contact state** (`LadrunoMPMCore.h:984-1016`): `std::map<std::pair<int, int>, double>
contact;` (`:986`); `struct ContactTally { int accepted = -1; long nPair, nApproach, nStick,
nZeroNormal, nRefused, nApproach2; long nGapOpen; double Jn, Jt, W; }` (`:988-993`);
`ContactTally ctLast; long ctSteps = 0; double ctJnCum, ctJtCum, ctWCum;` (`:994-996`);
`ctRefused`, `contactRecord` and the two dumps (`:997-999`); `contactQuery` (`:1010-1016`):

```
o = {(double)contact.size(), (double)ctLast.accepted, (double)ctLast.nPair,
     (double)ctLast.nApproach, (double)ctLast.nStick, (double)ctLast.nZeroNormal,
     (double)ctLast.nRefused, ctLast.Jn, ctLast.Jt, ctLast.W, (double)ctSteps, ctJnCum, ctJtCum,
     ctWCum, (double)ctLast.nApproach2, (double)ctLast.nGapOpen};
```

**v6 field order**, appended after v5's last field (the tractions, `Implicit.cpp:1684-1687`),
so the 16 values come back in `contactQuery`'s own index order:

```
if (ver >= 6) {
  put(contact.size())                                   // index 0
  for each row in map order: put(A); put(B); put(mu)    // A < B, the map key
  put(ctLast.accepted)                                  // 1
  put(ctLast.nPair); put(ctLast.nApproach); put(ctLast.nStick);          // 2, 3, 4
  put(ctLast.nZeroNormal); put(ctLast.nRefused);                         // 5, 6
  put(ctLast.Jn); put(ctLast.Jt); put(ctLast.W);                         // 7, 8, 9
  put(ctSteps); put(ctJnCum); put(ctJtCum); put(ctWCum);                 // 10-13
  put(ctLast.nApproach2); put(ctLast.nGapOpen);                          // 14, 15
}
```

Every `long` is a count far below 2⁵³ and goes through a `double` exactly, as the existing counters
do (`k.put(nG2P); …`, `:1630-1631`); the doubles go through FileDatastore's binary write
(`res->open(fileName, ios::in | ios::out | ios::binary)`, `FileDatastore.cpp:1198`) bit for bit.
`unpackState` (v6) rebuilds `eng.contact`, refusing a row with `A >= B`, a repeated key or a
negative μ as corrupt, and sets the 15 tally fields; `ctRefused = false`, `contactRecord =
false`, dumps cleared (D2: "restore as off"). Index 0 is not stored twice: it is the row count.

**D3 refusal** in `unpackState`, right after `theMode` is read (`:1719`): `if (ver < 6 &&
theMode == MODE_EXPLICIT)` → print "restart pack version <v> with mode F: no build before WP-301
wrote a mode-F pack — refused as corrupt" and return −1. Reachable only by a hand-made pack: every
pre-WP-301 build refused the save (`Pattern.cpp:434-439`).

**D3 upgrade** in `packState`, beside the existing ones (`Implicit.cpp:1600-1615`, the
`"WARNING mpm restart pack -- version … was requested, but …: writing version " <<
MPM_PACK_VERSION` pattern): `if (ver < 6 && (theMode == MODE_EXPLICIT || !eng.contact.empty()))`
→ the WARNING naming which (mode F / a contact row), and `ver = MPM_PACK_VERSION`. The knob itself
stays accepted at set time (D3 rejected refusing it).

**v1–v5** (D3): the `else` of the v6 block does `eng.contact.clear(); eng.contactResetTallies();
eng.contactRecord = false;`.

**Comment fix.** `Implicit.cpp:1658-1660` ("Not reachable as a refusal today: mode A saves only
after the first step and no body is admitted after it; mode F has no restart path.") becomes
reachable under D5 (a mode-F save before the first step, then a body admitted after the restore,
with `hsWalked` non-empty only if `mpm stage` ran first, which `admitMaterial` already refuses for
the walked tag: `Pattern.cpp:666-686`). The comment is rewritten to say so.

**Engine state that v5 does not pack and D2 does not name** — the anti-locking path per particle
and its counts, `std::vector<unsigned char> alFlag; long alAveraged = 0, alFallback = 0;`
(`LadrunoMPMCore.h:975-976`), exposed as `mpm particleData antiLocking`
(`OPS_LadrunoMPM.cpp:913-917`) and `mpm info antiLockingCounts` (`:1369-1372`). They are lost by
every restart today, mode A included; a deck without `mpm antiLocking fbar` never sees it. See Q3.

## 4. D5 — a mode-F save before the first step

`packState` already writes everything the pre-step host holds: `stepped`, `haveSnapshot`,
`epoch`, `nextLatticeId`, `thicknessFixed`, `lambda` (`Implicit.cpp:1627-1628`), the particles and the (empty)
snapshot (`putParticles(k, eng.P); putParticles(k, snapshot);`, `:1632-1633`), `elastic`, the
body names, units, body force, stage records, two-phase constants. Before the first step
`stepped = haveSnapshot = false` and `snapshot` is a default `Particles` (`ndm = 0, nv = 0`,
`LadrunoMPMCore.h:835-836`), which `putParticles` / `getParticles` round-trip as empty
(`Implicit.cpp:1548-1562`). The materials exist from seeding (`:732`, `:764`), so the mode-F branch
sends them. After the restore, the first `mpm analyze` takes the snapshot exactly as the
uninterrupted run does: `if (!stepped) { snapshot = eng.P; haveSnapshot = true; }`
(`Pattern.cpp:1054-1057`). Rows given before the save are in v6. So a pre-step restore steps as
the uninterrupted run, and G5's admission test checks it by stepping both. Mode A's pre-step
refusal (`:440-445`) stays.

## 5. `mpm reset` after a mode-F restore

`LadrunoMPMPattern::reset` (`Pattern.cpp:1709-1770`) needs no packed material snapshot: it zeroes
the epoch counters, `eng.alFlag`, `eng.contactResetTallies()` ("the rows stay, the tallies are per
epoch", `:1733`), the stage records, the π state, then
`for (NDMaterial *m : mats) if (m != 0) m->revertToStart();` (`:1748-1749`), `lambda = 1.0`, and
`eng.setParticles(snapshot)` (`:1763`) from the packed snapshot. The restored materials carry
their parameters (each `recvSelf` restores them), so `revertToStart` returns them to the state
`admitMaterial` gave. One test row covers it: restore, `mpm reset`, M steps, against the
uninterrupted run's `mpm reset`, M steps (Q7).

## 6. The threaded engine holds no state between steps

- The host arms threads per `mpm analyze` and disarms them on every exit: `struct EngineThreads
  { … ~EngineThreads() { e.nThreads = 1; e.parFor = nullptr; e.matThreaded = false; … } }`
  (`Pattern.cpp:1064-1071`); `eng.nThreads = nThr; … eng.matThreaded = safe;
  adapter->prepareParallel(eng.P.size());` (`:1101-1105`), which reassigns the adapter's
  per-particle `pw` and `refused` (`:195-199`).
- Each advance rebuilds its scratch: `lastMatFail = -1;` (`LadrunoMPMThreads.h:402`),
  `buildSupportsThreaded();` (`:416`), `transposeThreaded();` (`:424`); the engine's own comment
  lists those arrays as step scratch ("supports at the step-start positions … grid arrays, dense,
  reset through the touched list … trial particle arrays", `LadrunoMPMCore.h:1617-1628`). The
  contact step re-derives its fields from the rows "at the start of every step" (`std::vector<int>
  cBody(1, 0); … for (const auto &r : contact)`, `LadrunoMPMContact.h:122-136`) and resets
  `ctLast` at entry (`:104-109`).
- What the threaded path leaves behind is diagnostic: `lastXferThreads`, `lastMatThreads`
  (`mpm debug threads`, `OPS_LadrunoMPM.cpp:705-710`). They report the thread count, so they are
  **not** in the observable list (save at 1, restore at 8 changes them by design).
- The thread count is not packed; `ladrunoThreads n` is set by the deck after the restore.

## 7. Test plan and the observable list

**Files.**
- New `tests/test_ladruno_mpm_modef_restart.py` (`pytestmark = pytest.mark.zone_a`): G1, G2, G3,
  G4's new rows, G5's new rows, and the Q7 rows. A small helper module
  `tests/ladruno_mpm_modef_restart_harness.py` holds the G1 deck (Python command list + the same
  deck as Tcl text), the observable collector, the three restart shapes and the hex compare.
- `tests/test_ladruno_mpm_lifecycle.py`: G5's lines only — `expectError database-save { save 1 }`
  (`:544`) becomes an admitted save; the `PASS` count (`:566`) and
  `assert "database save is refused" in out` (`:567`) follow.
- `tests/test_ladruno_mpm_contact_gates.py:40-41`: docstring only ("`database restore` builds a
  new host with no rows" stops being true in mode F).
- No edit to any mode-A restart test (G4): `test_ladruno_mpm_implicit_engine.py:183-210`,
  `test_ladruno_mpm_antilocking_kinematics.py:260`, `test_ladruno_mpm_bspline_basis.py:276`,
  `test_ladruno_mpm_soil_restart.py:63`, `:109`, `test_ladruno_mpm_twophase_refusals.py:203`, `:300`,
  `test_ladruno_mpm_wp249_hardening.py:262`, `:280`. Two of them ask for an old version and rely on
  the upgrade to "the current layout" (`soil_restart.py:109`, "writes v4"; `wp249:280`); they
  assert the restored state, never the version number, so v6 passes them unchanged.

**The G1 deck** (2D plane strain, `gimp`, one `mpm` host): grid h = 0.1 over 24 × 12 cells; body
1, DruckerPrager (low cohesion so the impact yields it), box 0.6–1.8 × 0.0–0.5, ppc 2 → 240
particles; body 2, ElasticIsotropic, box 1.0–1.4 × 0.6–1.0, ppc 2 → 64 particles, thrown down
onto body 1; `mpm contact 1 2 -mu 0.3`; gravity through a ramped `mpm timeSeries` (so the load
factor moves); `mpm fix xmin x`, `mpm fix xmax x`, `mpm wall ymin 0.3`; `flip 1.0`. 304 particles.
N = 200 steps at 0.25 dt_crit, save at 100. The exact numbers are fixed in Round 3 so that the
**preconditions**, asserted in the test before any comparison (a failed precondition fails the
test, never skips it), hold at the save: a DP particle has yielded (`particleResponse state`,
index 4 `norm_ep` > 0, `DruckerPrager.cpp:466-470`), and contact is live (`mpm debug contact`:
`nPair > 0`, `ctSteps > 0`, `Jn != 0`). Without them G1m (i)–(iii) could not go red.

**Shapes**, as `test_ladruno_mpm_implicit_engine.py` and its harness do them:
1. Python, one process: N/2 steps, `database File`, `save`, `wipe`, `model basic`, `database
   File`, `restore`, `ladrunoThreads k`, N/2 steps (`ladruno_mpm_implicit_harness.py:536-545`).
2. Python, fresh process: save here, restore and continue in `subprocess.run([sys.executable,
   "-c", script])` (`:979-1000`).
3. Tcl, same `OpenSees.exe`: save, `wipe`, restore, continue (`tcl_deck(..., "inproc")`,
   `:670-684`).
4. Tcl, two `OpenSees.exe`: a save deck and a restore deck (`:714-727`).
The restore decks define no material (the broker builds them), as the mode-A decks do
(`:633-638`).

**Threads**: serial (no `ladrunoThreads` call), then `ladrunoThreads 1|2|4|8`, each saved and
restored at the same count, plus save at 1 and restore at 8. The uninterrupted reference runs at
the same count (bit-identity across counts is WP-253's own gate). `ladrunoThreads` caps at the
hardware (`hw = int(ops.ladrunoThreads(1024))`, `test_ladruno_mpm_wp253_threads.py:93`): the
desktop runs all counts; a smaller Zone-A runner runs what it has (Q8).

**"Bit for bit".** Python: each observable as a list of floats, compared as raw bytes
(`struct.pack('<%dd' % n, *v)` equal), which also tells −0.0 from 0.0 and never lets NaN pass;
on a mismatch the test prints the first differing index and both values. Tcl: the deck prints
`binary encode hex [binary format d* $list]` per observable (the classic-Tcl bridge publishes
full-precision double objects, `OPS_LadrunoMPM.cpp:858-864`; the `%35.20f` fixed-point trap,
quirk `WP-232-tcl-double-output-fixed-point.md`, never touches the bytes), and the test compares
the hex strings of the restored run with the uninterrupted one. Each engine is compared with
itself, never Tcl with Python.

**The observable list** (for the orchestrator to freeze). Compared at the restore point (right
after `restore`, before any step) **and** after the last continued step, except where marked
"steps only" (Q2):

1. `mpm particleData <f>` for every field the host exposes (`particleField`,
   `OPS_LadrunoMPM.cpp:525-543`, plus `:908-917`): `id body mat m V0 V x v a lp F R sig sigHat
   epsHat sig0 p pd pdd antiLocking`, and `sigZZ` (from the material: steps only, Q2).
2. `mpm particleResponse <tok>` (steps only, Q2) for every token in the union of the admitted
   materials' `setResponse` lists that at least one particle answers (probed with `-size`, which
   gives −1 for a particle that does not answer, `Soil.cpp:350-353`): NDMaterial `stress strain
   tangent Damage TempAndElong`; DruckerPrager `state ladrunoBranch ladrunoTangent`; LadrunoJ2
   `backStress plasticStrain equivalentPlasticStrain damage failed Y`; LadrunoHS `state internal
   plasticShearStrain preconsolidationPressure voidRatio regime activeSurface capParams G_sec G_tan
   smallStrainModulus tangentMode implexError K0nc updateRefusals strengthReduction substepStats
   implexClock`; ManzariDafalias / LadrunoSANISAND `state alpha fabric alpha_in estrains pstrains
   substeps implexError avgImplexError implexDetail implexRefusals psi yieldDistance implexGuards
   substepStats cppmOptions sasOptions commitStats sasStats dualTangent consistentTangent
   continuumTangent elasticTangent tangentMode dualTangentStats tangentEP`. One spelling per alias.
3. Load factor and pseudo-time: `getLoadFactor <tag>`, `getTime`, `mpm info time`.
4. Counters: `mpm info numParticles epoch basis antiLocking antiLockingCounts mode g2p
   acceptedSteps retries domainChanges connectivityChanges gridNodes matrixFree`, `mpm debug
   aborted`, `mpm info dtHistory`, `mpm info materials` (it carries SANISAND's class-wide flag,
   `Soil.cpp:387`). Most are mode-A counters that mode F never moves; they are listed because
   they are packed and cheap.
5. `mpm debug contact` (the 16 values) and `mpm debug contact rows`; `mpm debug contact nodes` and
   `grid` must be empty after the restore (D2).
6. Derived, as cross-checks: `mpm info summary`, `mpm criticalTimeStep` (from the restored
   materials' initial tangents); route S adds `mpm info twoPhase <body>`, `mpm criticalTimeStep
   drainedPencil` and `mpm info gridPressure` (steps only: `lastGridP`, the last step's grid
   pressure, `Pattern.h:443`, is not packed — Q4); a gridvel adds `mpm condForce <name>`.

Not compared: `mpm debug threads` (§6), the particle writer (D4), and warn-once flags.

**G2.** 232m's deck `c4_incline_slide_2d` (`tests/mpm_contact_cases.txt:596-621`) through the C4
driver's own set-up (`test_ladruno_mpm_contact_c4.py:39-50`, `T0._harness_case`, `T0._ordered`),
saved at step 2500 of 5000 after asserting `nApproach > 0` and a sliding pair node from
`mpm debug contact` (indices 3 and 2 − 4 > 0, i.e. pairs that do not stick); G1's identity serial
and at 8 threads, plus `com_disp_x` equal (as bytes) to the uninterrupted run's.

**G3.** One deck per material, G1's identity at serial and at 4 threads (route S serial only),
saved after the precondition "a particle has left the elastic range" read from the material's own
response: ElasticIsotropic (no elastic range to leave: saved mid-motion), LadrunoJ2
(`equivalentPlasticStrain` > 0), DruckerPrager (`state[4]` > 0), LadrunoHS (`plasticShearStrain`
> 0), LadrunoSANISAND on `bspline2` saved mid-stage-1 (after `mpm stage <tag> 1` and steps; the
class flag is 1 after the restore, `mpm info materials`), and a route-S two-phase body. G3 runs
the two Python shapes (Q5).

**G4 new rows.** (a) v6 mode-A pack with no rows vs a v5 one (`mpm debug packVersion 5` before the
second save, two commit tags of one database): both restores give the same state, empty rows and
`[0, -1, 0, …]` tallies. (b) A v5 pack restores with no rows and zero tallies. (c) D3's refusal: a
mode-A v5 save is patched to mode F by the test — the payload's `theMode` double is found by
searching the `.Vects.` file for the 8 bytes of a unique `h` and overwriting the double 24 slots
after it (`unpackState`'s order, `Implicit.cpp:1698-1719`: ver, ndm, x0×3, h, n×3, basis, flip, damping, masscut,
safety, gravity×3, fc×12, theMode) — then `restore` must fail with the version and the mode in its
message. (d) D3's upgrades: `mpm debug packVersion 5` in mode F, and in mode A with a row given
after its first step, each write v6 with the WARNING (captured from stderr) and restore the rows.

**G5 new rows.** Mode F saves before and after its first step and continues bit for bit (D5);
mode A's pre-step refusal still prints; C9′: a row in mode A is refused at the first `mpm analyze`
(`Implicit.cpp:471-475`) and by the matrix-free driver (`Pattern.cpp:1436-1439`), both re-run.

**G1m mutants.** The fork's compile-time family: `LADRUNO_MUTATE_MPM` (`LadrunoMPMCore.h:63-70`),
codes in `SRC/Ladruno_mutation.h:129-138`, static_asserted in `Pattern.cpp:68-75`, names mapped in
the root `CMakeLists.txt:244-276` (232m added 4–6 there). Three new MPM-only codes:

| Code | Name | Hook |
|---|---|---|
| 7 | `RSTFRESH` | mode-F `recvSelf`: after `mats[p]->recvSelf(...)`, `mats[p]->revertToStart()` — a fresh copy with the right parameters and no history (Q6) |
| 8 | `RSTNOTALLY` | v6 `unpackState`: the 15 tally fields are read, then `contactResetTallies()` |
| 9 | `RSTNOROWS` | v6 `unpackState`: the rows are read, then `eng.contact.clear()` |

Each must turn G1 red; `mutation_gate.py`'s MPM entry gets `paths_by_mode` for the three modes on
the new test file and a measured floor. The mutant build has no `OpenSees.exe`
(`mutation_gate.py:154-156`), so the mutants are scored on the two Python shapes.

## 8. Paperwork

- ADR-232: "Amendment (WP-301, 2026-12-xx)" to §5.2 (`232_ladruno_mpm_general_driver_adr.md:
  287-288`, "**v1 refuses:** … database save or restore while particles exist") and to the §1
  non-goal (`:103-104`, "Database restart of particle state. Refused while particles exist").
- `tests/mpm_interface.md`: a new **§6.9 "Between steps: database save and restore (WP-301)"**,
  after §6.8 (`:280`), because §6 is the mode-F step and a restart is what survives between two
  of them: the header, the material block, pack v6, D3, D4 (re-issue `mpm output`, both modes),
  D5 and the mode-A difference, the stage-flag ordering. `tests/mpm_implicit_interface.md` §6
  (`:166`) gets a one-line pointer for D4.
- `tests/mpm_contact_interface.md` §9 (`:505-516`): marked superseded for mode F (rows and the 16
  tallies are in v6); the mode-A refusal (C9′) stays.
- The guide `232_ladruno_mpm_guide.md`: the refusal list (`:128`), the Restart paragraph (`:263`),
  the `packVersion` row (`:389`, now `1|2|3|4|5|6`), the contact note (`:623`); D4 for both modes.
- Ledger: `ledger/implementations/WP-301-mpm-modef-restart.md` (status, PR 1298, no new class tag);
  `ledger/quirks/WP-301-mpm-modef-restart.md` with two `###` entries: "mode-F materials live in the
  host, not in Domain elements: a mode-F save sends them itself", and "a SANISAND `recvSelf`
  overwrites the class-wide stage flag (`ManzariDafalias.cpp:884`): restore it after the
  materials"; `ledger/vanilla/WP-301-…md` for the root `CMakeLists.txt` mutation-mode line.
- Banner: one line in `Ladruno_scripts/banner_features.txt` if the orchestrator wants the feature
  named there (the 232m contact line may simply gain "restart").

## 9. Size

C++ about 250–350 lines: the mode-F branch of `sendSelf` / `recvSelf` with the in-place cleanup
(~120), pack v6 with D3's refusal and upgrade and the v<6 clear (~80), the three mutant hooks and
their codes (~30), the comment fix and the knob text. Tests about 600–800 lines (the harness
module ~250, the test file ~450). Paperwork ~200 lines. One five-target build; three MPM mutant
builds (pyd only) for G1m. Runtime: G1's matrix is 4 shapes × 6 thread settings on a 304-particle,
200-step deck — seconds each; G2 is two 5000-step C4 runs per thread setting.

## 10. Questions for the orchestrator

- **Q1 (header).** Per-particle headers as one `ID(2N)` under `hostPayloadDbTag` (type-distinct
  from the payload Vector, so no clobber), `hdr(7) = N`, `ID(8)` kept. The alternative — a third
  dbTag — needs a 9th header slot, and a 9-slot ID lives in another FileDatastore file, so old
  databases would need a fallback read. Confirm (1a).
- **Q2 (the restore point).** Two vanilla/fork materials do not restore their output buffers:
  `DruckerPrager::recvSelf` sets the `_n` history but never `mSigma` (`DruckerPrager.cpp:1187-
  1253`; `DruckerPragerPlaneStrain::getStress` returns `mSigma`, `DruckerPragerPlaneStrain.cpp:
  112-118`) and resets `mCep = mCe;` (`:1251`); `LadrunoJ2::recvSelf` zeroes them, `for (int i =
  0; i < 6; i++) { strain6[i] = 0.0; stress6[i] = 0.0; }` (`LadrunoJ2.cpp:608`), and rebuilds an
  elastic tangent (`:610`). So right after a restore `particleResponse stress|tangent|ladrunoBranch
  |ladrunoTangent` and `particleData sigZZ` differ from the uninterrupted run, while the host's own
  `sig`, `sigHat` and every state the next step reads are exact (the step feeds the total strain
  and reads the committed history). Mode A has the same property and compares only after
  continued steps (`PROTOCOL_FIELDS = ("x", "v", "F", "sig")`, `ladruno_mpm_implicit_harness.py:
  808`). **Proposal:** at the restore point compare the host-held items (1 without `sigZZ`, 3, 4,
  5); compare the material-derived items (2, `sigZZ`) after every continued step. Fixing the two
  `sendSelf`s instead changes their wire size, which breaks reading older databases of those
  materials (FileDatastore finds a record by size), and touches a vanilla file; that is beyond
  D1. Your ruling freezes the list.
- **Q3 (anti-locking).** `alFlag`, `alAveraged`, `alFallback` are host state that v5 and D2's v6
  both drop (§3). Append them to v6 after the tallies (one vector and two counts; mode A gains it
  too), or leave them out, exclude `particleData antiLocking` and `info antiLockingCounts` from
  the list, and file an issue? I recommend appending: it is the owner's "no new debt" condition,
  and it adds no decision beyond D2's "everything `mpm debug …` shows comes back". Owner's call if
  you read it as widening D2.
- **Q4 (route S grid pressure).** `lastGridP` (`mpm info gridPressure`) is last-step output, not
  packed. Steps-only in the list, as proposed, or pack it in v6 like `ctLast`?
- **Q5 (G3 shapes).** G3 on the two Python shapes, the Tcl shapes in G1 and G2 only?
- **Q6 (G1m).** Compile-time codes 7–9 (three pyd-only mutant builds you launch), reusing 232m's
  path. Mutant (i) read as "`recvSelf`, then `revertToStart()`": a broker-new material with no
  `recvSelf` has no parameters at all and would fail by crashing, not by the lost history the gate
  is after. Confirm both.
- **Q7 (extra rows).** Add, as gated rows inside G1's file: restore without `wipe` (§2a) and
  `mpm reset` after a restore (§5)? Both are cheap and exercise code this WP writes.
- **Q8 (Zone-A threads).** The 8-thread rows run on the desktop (24 threads); on a 4-core Zone-A
  runner `ladrunoThreads 8` gives 4. Report the desktop run in the PR, and let Zone-A run what it
  has?
- **Q9 (observation for the owner, not this WP).** Mode A's pack drops the matrix-free solver
  setting (`useMatrixFree`, `mfCfg`, `Pattern.h:380-381`; neither is in `packState`), so a WP-298
  run restores on the assembled solver. A separate issue?
