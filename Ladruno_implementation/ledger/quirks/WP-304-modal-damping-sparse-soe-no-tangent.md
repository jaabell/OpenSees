---
wp: WP-304
title: "modalDamping on a sparse system leaves the modal C term out of the Newton tangent"
pr: "#1311"
date: 2026-12-15
status: "documented (warned since WP-304)"
---
### `modalDamping` with UmfPack / Mumps / Pardiso: extra Newton iterations, modal C missing from the tangent
- **Bites:** a transient run with `modalDamping` (not `modalDampingQ`) on any sparse system.
- **Why:** the modal damping matrix is dense (`M phi phi' M`), so it reaches the tangent only
  through `LinearSOE::addColA`, which only BandGeneral, BandSPD, ProfileSPD and FullGeneral
  override. The others return -1. The modal damping *forces* still go into the residual, so the
  converged answer is right; Newton just lacks a term of relative size about zeta and may take
  an extra iteration or two. Before WP-304 this was silent; now one warning per analysis says so.
- **Do:** nothing, usually: the cost is small. Use `modalDampingQ` to state the omission and drop
  the warning, or a band/profile system when the tangent must be exact. Do not densify the sparse
  pattern or add a Woodbury solve to carry the term (rejected in review: an exact rank-M update
  costs M extra solves per refactor to recover an O(zeta) tangent term).
