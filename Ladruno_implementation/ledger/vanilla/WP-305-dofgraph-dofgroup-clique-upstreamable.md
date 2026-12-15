---
wp: WP-305
title: "AnalysisModel::getDOFGraph couples each DOF_Group's own equations"
pr: "#PRNUM"
date: 2026-12-15
table: "upstreamable"
files: ["`SRC/analysis/model/AnalysisModel.cpp`"]
---
| `SRC/analysis/model/AnalysisModel.cpp` | `// Ladruno WP-305`: `getDOFGraph()` now also adds an edge between every pair of equations of the same DOF_Group (`ladrunoAddDOFGroupCliques`, after the FE edges, in BOTH the stock path and the WP-260f2 bulk path, so the `LADRUNO_BULK_GRAPH=0/1` graphs stay byte-identical to each other). The graph used to come from FE IDs only, while `TransientIntegrator::formTangent` assembles each DOF_Group's full ndf x ndf block (nodal mass, Rayleigh `alphaM*M`). A node that no FE couples across all its equations, typically a `rigidDiaphragm` master under `constraints Penalty` or `Lagrange` whose `fix 0 0 1 1 1 0` DOFs stay equations, had no pattern slot for the off-diagonals of that block: PARDISO and UmfPack printed "DISCARDED" once per SOE on the first transient tangent, and the other sparse SOEs dropped the entries silently. With a diagonal `mass` those entries are exact zeros, so earlier results are unchanged; a node mass with off-diagonal terms was truncated. A node any element touches is already a full clique, so its edges are not changed; the new edges appear only on element-free nodes, and the sparsity pattern grows by a few entries per such node. **Upstream OpenSees/OpenSees master builds the DOF graph the same way, so vanilla has the same gap and the stock-path half ports as is** (`Graph::addEdgeFast` is upstream). Test: `tests/test_wp305_dofgroup_graph_clique.py`. | #PRNUM |
