---
wp: WP-260f
title: "Stock AnalysisModel::getDOFGraph counts self-pairs from repeated equations in Graph::numEdge"
date: 2026-12-14
---
### Stock `AnalysisModel::getDOFGraph` counts self-pairs from repeated equations in `Graph::numEdge` (WP-260f2 / R8-1)

- **Symptom.** Under `constraints Transformation` (e.g. `equalDOF`, `rigidDiaphragm`, embedded ties), an element's `ID` can list the same retained equation number `e` at two distinct local positions `i < j`. Stock `Graph::addEdgeFast(e, e)` calls `Vertex::addEdge(e)`, which returns `0` for self-edges (`Vertex.cpp:105`), causing `Graph::addEdgeFast` to take the "added" branch and execute `numEdge++` on **every** repeated-equation occurrence (`Graph.cpp:259`).
- **Why it matters.** `Graph::getNumEdge()` is consumed by `MetisNumberer`, `MetisWrapper`, `GmshRecorder`, and `SparsePython` SOEs (which size `nnz` buffers from `2 * numEdge`). Deduplicating identical element stencils without replaying each duplicate stencil's self-pair `addEdgeFast(e, e)` calls would silently change `numEdge` on Transformation decks.
- **Handling.** `AnalysisModel::getDOFGraph()` and `getDOFGroupGraph()` insert all edges through `Graph::addEdgeFast` (never bare `Vertex::addEdge`) and record each unique stencil's self-pair tags, replaying only those self-pair calls on duplicate stencils so `numEdge` stays byte-identical to stock (verified by `test_r7_b3c_r7_4_r8_1_graph_and_numberer_memcmp_transformation`).
