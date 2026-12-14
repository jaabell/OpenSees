/* ****************************************************************** **
**    OpenSees - Open System for Earthquake Engineering Simulation    **
**          Pacific Earthquake Engineering Research Center            **
** ****************************************************************** */

// LADRUNO-HEADER-START
// ==========================================================================
//
//   ▄█          ▄████████ ████████▄     ▄████████ ███    █▄  ███▄▄▄▄    ▄██████▄
//  ███         ███    ███ ███   ▀███   ███    ███ ███    ███ ███▀▀▀██▄ ███    ███
//  ███         ███    ███ ███    ███   ███    ███ ███    ███ ███   ███ ███    ███
//  ███         ███    ███ ███    ███  ▄███▄▄▄▄██▀ ███    ███ ███   ███ ███    ███
//  ███       ▀███████████ ███    ███ ▀▀███▀▀▀▀▀   ███    ███ ███   ███ ███    ███
//  ███         ███    ███ ███    ███ ▀███████████ ███    ███ ███   ███ ███    ███
//  ███▌    ▄   ███    ███ ███   ▄███   ███    ███ ███    ███ ███   ███ ███    ███
//  █████▄▄██   ███    █▀  ████████▀    ███    ███ ████████▀   ▀█   █▀   ▀██████▀
//  ▀                                   ███    ███
//
//  Ladruno — a research fork of OpenSees
//  Created by:  Nicolas Mora Bowen  ·  Patricio Palacios  ·  José Abell  ·  Guppi
//
// Header auto-stamped by Ladruno_scripts/stamp_headers.py (art: banner_ASCII.txt).
// Do not hand-edit between the markers; edit the script/art and re-run instead.
// ==========================================================================
// LADRUNO-HEADER-END

// Ladruno: WP-232m -- mode F's multi-velocity contact step (tests/mpm_contact_interface.md, frozen
// at 9534c9769). Included by LadrunoMPMCore.h only; OpenSees-free like the rest of the core.
//
// Engine::advance hands the step here when at least one `mpm contact` row exists; with no row the
// existing serial / threaded step runs untouched (K2: off is the existing code path, not one field).
//
// THE LAYOUT (§3): NF = K + 1 fields, field 0 the common field, fields 1..K the bodies named in
// rows, ascending. Every per-field nodal array is field-major (scalar f nN + i, vector
// nd (f nN + i) + a), dense, and ZERO outside a step (the step zeroes what it touched).
//
// ONE CODE PATH FOR 1 AND N THREADS (§8): every grid accumulation is a node-centric gather over the
// node -> entry transpose (transposeSerial with one thread, transposeThreaded with several; both
// list a node's entries in ascending entry order, the serial scatter's order), filtered by the
// entry's particle field. Grid-node loops are per node; the order-dependent pieces (each field's
// slave fold order, the pair list, the refusal scan, the tallies, the dumps) are serial and sorted.
// So 1 / 2 / 4 / 8 threads give the same bits, tallies and dumps included.

#ifndef LadrunoMPMContact_h
#define LadrunoMPMContact_h

#include <climits>
#include <map>
#include <utility>

namespace ladruno_mpm {

// The geometric mirror signs of a slaved ghost (§4.3): q_a = -1 on every axis along which
// imageOfNode mirrors the node, +1 otherwise (imageOfNode's own test). The mass gradient G folds
// with these, whatever the face fixes.
inline void contactImageAxes(const Grid &g, const FaceConditions &fc, long ext, double q[3])
{
  q[0] = q[1] = q[2] = 1.0;
  int ijk[3];
  g.extIJK(ext, ijk);
  for (int d = 0; d < g.ndm; d++)
    if ((ijk[d] < 0 && fc.fixMask[2 * d] != 0u) || (ijk[d] > g.n[d] && fc.fixMask[2 * d + 1] != 0u))
      q[d] = -1.0;
}

// The serial node -> entry transpose: touched in first-touch order (the serial P2G's), pOf,
// tSlot, and tEntry[tPtr[t] ..) the entries of node touched[t] in ascending entry order --
// what transposeThreaded builds, with one block.
inline void Engine::transposeSerial()
{
  const int N = P.size();
  const long total = supStart[N];
  const long nN = grid.numNodes();
  if ((long)tSlot.size() != nN) tSlot.assign((size_t)nN, 0);
  pOf.resize((size_t)total);
  touched.clear();
  for (int p = 0; p < N; p++)
    for (long k = supStart[p]; k < supStart[p + 1]; k++) {
      pOf[k] = p;
      const long i = supNode[k];
      if (!gmark[i]) {
        gmark[i] = 1;
        tSlot[i] = (int)touched.size();
        touched.push_back(i);
      }
    }
  const long nT = (long)touched.size();
  nTouchedP2G = (int)nT;
  tPtr.assign((size_t)nT + 1, 0);
  for (long k = 0; k < total; k++) tPtr[tSlot[supNode[k]] + 1]++;
  for (long t = 0; t < nT; t++) tPtr[t + 1] += tPtr[t];
  tHist.assign(tPtr.begin(), tPtr.begin() + nT);      // the write cursors
  tEntry.resize((size_t)total);
  for (long k = 0; k < total; k++) tEntry[tHist[tSlot[supNode[k]]]++] = (int)k;
}

inline int Engine::advanceContact(double dt, double lambda, MaterialPoints &mats, std::string &err)
{
  const int N = P.size(), nd = grid.ndm, nvv = nv();
  const bool thr = nThreads > 1 && parFor != nullptr;
  lastXferThreads = thr ? nThreads : 1;
  lastMatThreads = (thr && matThreaded) ? nThreads : 1;
  lastMatFail = -1;
  // §7: the tallies and the dumps are of this attempt
  ctLast = ContactTally();
  ctLast.accepted = 0;
  ctRefused = false;
  contactNodesDump.clear();
  contactGridDump.clear();
  if (N == 0) {
    ctLast.accepted = 1;
    ctSteps++;
    return 0;
  }
  if (!bodyForce.empty() && (long)bodyForce.size() != (long)nd * N) {
    err = "the particle body force holds " + std::to_string((long long)bodyForce.size()) +
          " values for " + std::to_string(N) + " particles (ndm per particle): set it again;"
          " step refused, nothing changed";
    return -1;
  }

  // ---- §3.1: the fields ------------------------------------------------------------
  std::vector<int> cBody(1, 0);                        // field f >= 1 -> its body; [0] unused
  for (const auto &r : contact) {
    cBody.push_back(r.first.first);
    cBody.push_back(r.first.second);
  }
  std::sort(cBody.begin() + 1, cBody.end());
  cBody.erase(std::unique(cBody.begin() + 1, cBody.end()), cBody.end());
  const int NF = (int)cBody.size();
  std::map<int, int> fob;
  for (int f = 1; f < NF; f++) fob[cBody[f]] = f;
  std::vector<double> muF((size_t)NF * NF, -1.0);      // < 0: not joined
  for (const auto &r : contact) {
    const int fa = fob[r.first.first], fb = fob[r.first.second];
    muF[(size_t)fa * NF + fb] = muF[(size_t)fb * NF + fa] = r.second;
  }

  // 1 thread: the loop body on [0, n); several: forBlocks (block count blocksFor(n) = nbOf(n))
  auto nbOf = [&](long n) -> int { return thr ? blocksFor(n) : 1; };
  auto pfor = [&](long n, const auto &body) {
    if (n <= 0) return;
    if (thr) forBlocks(n, blocksFor(n), body);
    else body(0L, n, 0);
  };
  const int nbP = nbOf(N);

  PhaseRun ph(phaseHook);             // profiler phases (timing only)
  QuietSpan quiet(*this);             // the split path's sleeping workers (timing only)
  ph.go(PH_SUPPORT);
  cField.resize((size_t)N);
  pfor(N, [&](long lo, long hi, int) {
    for (long p = lo; p < hi; p++) {
      const auto it = fob.find(P.body[p]);
      cField[p] = (it == fob.end()) ? 0 : it->second;
    }
  });
  if (thr) buildSupportsThreaded();
  else buildSupports();
  if (supStart[N] >= (long)INT_MAX) {  // the transpose indexes entries with int
    err = "contact: the particle supports hold " + std::to_string((long long)supStart[N]) +
          " entries, beyond the contact step's int-indexed transpose; step refused, nothing changed";
    ph.stop();
    return -1;
  }

  // ---- §4.2: per-field P2G, a gather filtered by field ---------------------------------
  ph.go(PH_TRANSPOSE);
  if (thr) transposeThreaded();
  else transposeSerial();
  ph.go(PH_P2G);
  const long nT = nTouchedP2G;
  const long nN = grid.numNodes();
  const size_t nS = (size_t)NF * (size_t)nN, nV = nS * (size_t)nd;
  if (cm.size() != nS) { cm.assign(nS, 0.0); cact.assign(nS, 0); }
  if (cp.size() != nV) {
    cp.assign(nV, 0.0); cfi.assign(nV, 0.0); cfe.assign(nV, 0.0); cG.assign(nV, 0.0);
    cv1.assign(nV, 0.0); ca.assign(nV, 0.0); cvs.assign(nV, 0.0);
  }
  auto SI = [&](int f, long i) -> size_t { return (size_t)f * (size_t)nN + (size_t)i; };
  auto VI = [&](int f, long i) -> size_t { return ((size_t)f * (size_t)nN + (size_t)i) * (size_t)nd; };
  // zero every field at every node of this step and release the shared marks: the arrays are
  // zero outside a step again (§3.2), and the grid is as clearGrid leaves it
  auto cleanup = [&]() {
    const long nA = (long)touched.size();
    pfor(nA, [&](long lo, long hi, int) {
      for (long t = lo; t < hi; t++) {
        const long i = touched[t];
        for (int f = 0; f < NF; f++) {
          const size_t s = SI(f, i), v = s * (size_t)nd;
          cm[s] = 0.0;
          cact[s] = 0;
          for (int a = 0; a < nd; a++)
            cp[v + a] = cfi[v + a] = cfe[v + a] = cG[v + a] = cv1[v + a] = ca[v + a] =
            cvs[v + a] = 0.0;
        }
        gmark[i] = 0;
        gslave[i] = 0;
        if (thr) tMark.a[i].store(0, std::memory_order_relaxed);
      }
    });
    touched.clear();
    slave.clear(); slaveImg.clear(); slaveSg.clear();
    nTouchedP2G = 0;
  };

  const double mref = thr ? massRefThreaded() : massRef();    // m_ref: global, every field (§3.3)
  double b[3];
  for (int d = 0; d < 3; d++) b[d] = lambda * par.gravity[d];
  const bool al = par.antiLocking != 0;
  // pass A: the mass and the mass gradient G (Q6), per field
  pfor(nT, [&](long lo, long hi, int) {
    for (long t = lo; t < hi; t++) {
      const long i = touched[t];
      for (int e = tPtr[t]; e < tPtr[t + 1]; e++) {
        const long k = tEntry[e];
        const int p = pOf[k], f = cField[p];
        const double mp = P.m[p];
        cm[SI(f, i)] += supS[k] * mp;
        const double *g = &supdS[nd * k];
        double *G = &cG[VI(f, i)];
        for (int a = 0; a < nd; a++) G[a] += mp * g[a];
      }
    }
  });
  // the anti-locking path from the particle's OWN field mass at its corners (§4.2), its pbar,
  // and where its corners sit among its support entries
  if (al) {
    const double mcut0 = par.masscut * mref;
    talFlag.resize((size_t)N);
    pbarP.resize((size_t)N);
    cornerOfEntry.resize((size_t)supStart[N]);
    blkFirst.assign((size_t)nbP, -1);
    pfor(N, [&](long lo, long hi, int bl) {
      for (long p = lo; p < hi; p++) {
        const int f = cField[p];
        long ce[8];
        double gN[8][3];
        const int nc = cellCorners(grid, &P.x[nd * p], ce, gN);
        unsigned char fl = 1;
        for (int k = 0; k < nc; k++) {
          const double m = cm[SI(f, ce[k])];
          if (!(m > 0.0 && imageCutoffMass(grid, par.basis, fc, ce[k], m) > mcut0)) {
            fl = 2;
            break;
          }
        }
        talFlag[p] = fl;
        for (long k = supStart[p]; k < supStart[p + 1]; k++) cornerOfEntry[k] = -1;
        if (fl != 1) continue;
        double sg[3][3];
        voigtToTensor(&P.sig[nvv * p], sg);
        double pbar = 0.0;
        for (int a = 0; a < nd; a++) pbar += sg[a][a];
        pbar /= nd;
        pbarP[p] = pbar;
        for (int c = 0; c < nc; c++) {
          long k = supStart[p];
          while (k < supStart[p + 1] && supNode[k] != ce[c]) k++;
          if (k == supStart[p + 1]) {                  // J3 broken: the gather cannot place it
            if (blkFirst[bl] < 0) blkFirst[bl] = (int)p;
            break;
          }
          cornerOfEntry[k] = (signed char)c;
        }
      }
    });
    for (int bl = 0; bl < nbP; bl++)
      if (blkFirst[bl] >= 0) {
        err = "contact: a cell corner of particle " + std::to_string((long long)P.id[blkFirst[bl]]) +
              " lies outside its support (J3), which the contact gather cannot place; step"
              " refused, nothing changed";
        ph.stop();
        cleanup();
        return -1;
      }
  }
  // pass B: momentum, external and internal force (with the corner term), per field, in the
  // serial per-entry expressions (Core.h's P2G, Threads.h's forceNode)
  pfor(nT, [&](long lo, long hi, int) {
    for (long t = lo; t < hi; t++) {
      const long i = touched[t];
      for (int e = tPtr[t]; e < tPtr[t + 1]; e++) {
        const long k = tEntry[e];
        const int p = pOf[k];
        const size_t v = VI(cField[p], i);
        const double mp = P.m[p], Vp = P.V[p];
        const double *bfp = bodyForce.empty() ? nullptr : &bodyForce[nd * p];
        double sg[3][3];
        voigtToTensor(&P.sig[nvv * p], sg);
        const bool avg = al && talFlag[p] == 1;
        const double pbar = avg ? pbarP[p] : 0.0;
        const double S = supS[k];
        const double *g = &supdS[nd * k];
        for (int a = 0; a < nd; a++) {
          cp[v + a]  += S * mp * P.v[nd * p + a];
          cfe[v + a] += S * mp * (bfp ? b[a] + bfp[a] : b[a]);
          if (LADRUNO_MUTATE_MPM != MUT_ZERO) {
            double s = 0.0;
            for (int c = 0; c < nd; c++) s += sg[a][c] * g[c];
            if (avg) s -= pbar * g[a];
            cfi[v + a] -= Vp * s;
          }
        }
        if (avg && LADRUNO_MUTATE_MPM != MUT_ZERO && cornerOfEntry[k] >= 0) {
          const int c = cornerOfEntry[k];
          const double ac = (nd == 3) ? 0.25 / grid.h : 0.5 / grid.h;   // cellCorners' gN
          for (int a = 0; a < nd; a++) {
            const double gNa = ((c >> a) & 1) ? ac : -ac;
            cfi[v + a] -= Vp * pbar * gNa;
          }
        }
      }
    }
  });

  // ---- §4.3: image folds, per field (B-spline grids with a `fix` face) -------------------
  std::vector<long>   slaveT;          // union slave s -> its touched slot
  std::vector<double> slaveQ;          // union slave s -> the geometric mirror signs (G)
  std::vector<int>    fsPtr((size_t)NF + 1, 0);
  std::vector<int>    fsIdx;           // field f's slaves, fsIdx[fsPtr[f] ..), in its first-touch order
  if (isBSpline(par.basis)) {
    tImg.resize((size_t)nT);
    tSg.resize((size_t)3 * nT);
    pfor(nT, [&](long lo, long hi, int) {
      for (long t = lo; t < hi; t++) {
        long img = -1;
        tImg[t] = imageOfNode(grid, par.basis, fc, touched[t], img, &tSg[3 * t]) ? img : -1;
      }
    });
    // the union slave list in the serial first-touch order; an untouched image joins `touched`
    std::vector<std::pair<int, long>> order;
    for (long t = 0; t < nT; t++)
      if (tImg[t] >= 0) order.push_back(std::make_pair(tEntry[tPtr[t]], t));
    std::sort(order.begin(), order.end());
    for (size_t q = 0; q < order.size(); q++) {
      const long t = order[q].second, i = touched[t], img = tImg[t];
      gslave[i] = 1;
      slave.push_back(i);
      slaveImg.push_back(img);
      slaveT.push_back(t);
      for (int d = 0; d < 3; d++) slaveSg.push_back(tSg[3 * t + d]);
      double q3[3];
      contactImageAxes(grid, fc, i, q3);
      for (int d = 0; d < 3; d++) slaveQ.push_back(q3[d]);
      if (!gmark[img]) { gmark[img] = 1; touched.push_back(img); }
    }
    // field f's slaves: the union slaves field f touches, by their first field-f entry
    const size_t nSl = slave.size();
    std::vector<int> firstE(nSl * (size_t)NF, -1);
    for (size_t s = 0; s < nSl; s++) {
      const long t = slaveT[s];
      for (int e = tPtr[t]; e < tPtr[t + 1]; e++) {
        const int k = tEntry[e], f = cField[pOf[k]];
        if (firstE[s * NF + f] < 0) firstE[s * NF + f] = k;
      }
    }
    std::vector<std::pair<int, int>> fo;
    for (int f = 0; f < NF; f++) {
      fo.clear();
      for (size_t s = 0; s < nSl; s++)
        if (firstE[s * NF + f] >= 0) fo.push_back(std::make_pair(firstE[s * NF + f], (int)s));
      std::sort(fo.begin(), fo.end());
      for (const auto &x : fo) fsIdx.push_back(x.second);
      fsPtr[f + 1] = (int)fsIdx.size();
    }
    // the folds: mass +, momentum and forces with R, G with the geometric signs
    for (int f = 0; f < NF; f++)
      for (int q = fsPtr[f]; q < fsPtr[f + 1]; q++) {
        const size_t s = (size_t)fsIdx[q];
        const size_t vg = VI(f, slave[s]), vi = VI(f, slaveImg[s]);
        cm[SI(f, slaveImg[s])] += cm[SI(f, slave[s])];
        for (int a = 0; a < nd; a++) {
          cp[vi + a]  += slaveSg[3 * s + a] * cp[vg + a];
          cfi[vi + a] += slaveSg[3 * s + a] * cfi[vg + a];
          cfe[vi + a] += slaveSg[3 * s + a] * cfe[vg + a];
          cG[vi + a]  += slaveQ[3 * s + a] * cG[vg + a];
        }
      }
    // zeroFaceOdd per field; G's face-axis component zeroed on a `fix` face's layer
    const long nA0 = (long)touched.size();
    pfor(nA0, [&](long lo, long hi, int) {
      for (long t = lo; t < hi; t++) {
        const long i = touched[t];
        int ijk[3];
        grid.extIJK(i, ijk);
        for (int d = 0; d < nd; d++) {
          unsigned m = 0u;
          if (ijk[d] == 0) m |= fc.fixMask[2 * d];
          if (ijk[d] == grid.n[d]) m |= fc.fixMask[2 * d + 1];
          if (m == 0u) continue;
          for (int f = 0; f < NF; f++) {
            const size_t v = VI(f, i);
            cG[v + d] = 0.0;
            for (int a = 0; a < nd; a++)
              if (m & (1u << a)) cp[v + a] = cfi[v + a] = cfe[v + a] = 0.0;
          }
        }
      }
    });
  }
  const long nAll = (long)touched.size();

  // ---- §4.4: per-field trial update (undamped) and the full conditions -----------------
  ph.go(PH_GRID);
  const double mcut = par.masscut * mref;
  std::vector<int> nodeNA((size_t)nAll, 0), nodeFA((size_t)nAll, -1), nodeFB((size_t)nAll, -1);
  pfor(nAll, [&](long lo, long hi, int) {
    for (long t = lo; t < hi; t++) {
      const long i = touched[t];
      if (gslave[i]) continue;          // set from the image below
      int na = 0, f0 = -1, f1 = -1;
      for (int f = 0; f < NF; f++) {
        const size_t s = SI(f, i), v = s * (size_t)nd;
        const double m = cm[s];
        const bool act = m > 0.0 && imageCutoffMass(grid, par.basis, fc, i, m) > mcut;
        cact[s] = act ? 1 : 0;
        if (!act) {
          for (int a = 0; a < nd; a++) cv1[v + a] = ca[v + a] = 0.0;
          continue;
        }
        double v1[3];
        for (int a = 0; a < nd; a++) {
          const double vn = cp[v + a] / m;
          ca[v + a] = vn;               // vn, until §4.9 turns it into the FLIP increment
          const double fsum = cfi[v + a] + cfe[v + a];
          v1[a] = vn + dt * fsum / m;
        }
        applyConditions(i, v1, true);
        for (int a = 0; a < nd; a++) cv1[v + a] = v1[a];
        na++;
        if (f0 < 0) f0 = f;
        else if (f1 < 0) f1 = f;
      }
      nodeNA[t] = na;
      nodeFA[t] = f0;
      nodeFB[t] = f1;
    }
  });

  // ---- §4.5: classification, every node before any correction (K6, K6a) ------------------
  std::vector<std::pair<long, long>> cand;      // (node id, slot) of the nodes with >= 2 fields
  for (long t = 0; t < nAll; t++)
    if (nodeNA[t] >= 2) cand.push_back(std::make_pair(touched[t], t));
  std::sort(cand.begin(), cand.end());
  std::vector<long> pairT;
  long nRef = 0, refT = -1;
  for (const auto &c : cand) {
    const long t = c.second;
    const bool ok = nodeNA[t] == 2 && muF[(size_t)nodeFA[t] * NF + nodeFB[t]] >= 0.0;
    if (ok) pairT.push_back(t);
    else {
      if (refT < 0) refT = t;
      nRef++;
    }
  }
  if (nRef > 0) {
    const long i = touched[refT];
    std::string labels;
    for (int f = 0; f < NF; f++) {
      if (!cact[SI(f, i)]) continue;
      if (!labels.empty()) labels += ", ";
      if (f > 0) {
        labels += "body " + std::to_string(cBody[f]);
        continue;
      }
      // the common field: the distinct bodies of its particles with an entry at the node or
      // at a ghost slaved to it
      std::vector<int> bs;
      auto collect = [&](long t) {
        if (t < 0 || t >= nT) return;
        for (int e = tPtr[t]; e < tPtr[t + 1]; e++) {
          const int p = pOf[tEntry[e]];
          if (cField[p] == 0) bs.push_back(P.body[p]);
        }
      };
      collect(refT);
      for (size_t s = 0; s < slave.size(); s++)
        if (slaveImg[s] == i) collect(slaveT[s]);
      std::sort(bs.begin(), bs.end());
      bs.erase(std::unique(bs.begin(), bs.end()), bs.end());
      labels += "common (bodies";
      for (int bb : bs) labels += " " + std::to_string(bb);
      labels += ")";
    }
    const std::string id = std::to_string((long long)grid.publicId(i));
    if (nodeNA[refT] >= 3)
      err = "contact: grid node " + id + " carries the mass of " + std::to_string(nodeNA[refT]) +
            " fields (" + labels + "); v1 admits at most two contacting fields per node (232m K6);"
            " step refused, nothing changed";
    else
      err = "contact: grid node " + id + " carries the mass of two fields with no `mpm contact`"
            " row between them (" + labels + "): they would pass through each other (232m K6a);"
            " add a row; step refused, nothing changed";
    ctLast.nRefused = nRef;
    ctRefused = true;
    ph.stop();
    cleanup();
    return -1;
  }

  // ---- §4.6-§4.8: the normal, the impulse, the conditions again (per pair node) ----------
  const long nPair = (long)pairT.size();
  const int RL = 13 + 9 * nd;                    // a pair record (§7; d appended, Amendment 1 A1.7)
  // Amendment 1 (K5'): the slaves of each image, so a pair node's extents see its ghosts' entries
  std::vector<std::pair<long, int>> imgSl;
  for (size_t s = 0; s < slave.size(); s++) imgSl.push_back(std::make_pair(slaveImg[s], (int)s));
  std::sort(imgSl.begin(), imgSl.end());
  // A1.1: over the entries (S > 0) at touched slot ts of fields fA / fB, A's farthest extent
  // x.n + l_p (max) and B's nearest x.n - l_p (min); x reflected about c2/2 on the axes `mir`
  auto extentAt = [&](long ts, int fA, int fB, const double *n, const int *mir, const double *c2,
                      double &eA, double &eB) {
    if (ts < 0 || ts >= nT) return;              // an image no entry touched directly
    for (int e = tPtr[ts]; e < tPtr[ts + 1]; e++) {
      const int k = tEntry[e];
      if (!(supS[k] > 0.0)) continue;
      const int p = pOf[k], f = cField[p];
      if (f != fA && f != fB) continue;
      double xn = 0.0, l = 0.0;
      for (int a = 0; a < nd; a++) {
        const double xa = mir[a] ? c2[a] - P.x[nd * p + a] : P.x[nd * p + a];
        xn += xa * n[a];
      }
      for (int a = 0; a < nd; a++) l += std::fabs(n[a]) * P.lp[nd * p + a];
      if (f == fA) eA = std::max(eA, xn + l);
      else eB = std::min(eB, xn - l);
    }
  };
  std::vector<double> rec((size_t)nPair * RL, 0.0), pairN((size_t)nPair * nd, 0.0),
      pairMr((size_t)nPair, 0.0);
  pfor(nPair, [&](long lo, long hi, int) {
    for (long q = lo; q < hi; q++) {
      const long t = pairT[q], i = touched[t];
      const int fA = nodeFA[t], fB = nodeFB[t];
      const double mu = muF[(size_t)fA * NF + fB];
      const double mA = cm[SI(fA, i)], mB = cm[SI(fB, i)];
      const double *GA = &cG[VI(fA, i)], *GB = &cG[VI(fB, i)];
      double *vA = &cv1[VI(fA, i)], *vB = &cv1[VI(fB, i)];
      double *r = &rec[(size_t)q * RL];
      double *n = &pairN[(size_t)q * nd];
      // Amendment 2 (K4''): the components a `fix` holds at the node (the fix part of
      // applyConditions, the same in every field) leave both gradients before the normal
      unsigned held = 0u;
      {
        int ijk[3];
        grid.extIJK(i, ijk);
        for (int d = 0; d < nd; d++) {
          if (ijk[d] <= 0) held |= fc.fixMask[2 * d];
          if (ijk[d] >= grid.n[d]) held |= fc.fixMask[2 * d + 1];
        }
      }
      double gA[3], gB[3];
      for (int a = 0; a < nd; a++) {
        gA[a] = (held & (1u << a)) ? 0.0 : GA[a];
        gB[a] = (held & (1u << a)) ? 0.0 : GB[a];
      }
      // K4': the larger mass gradient gives the normal, out of A into B
      double sA = 0.0, sB = 0.0;
      for (int a = 0; a < nd; a++) sA += gA[a] * gA[a];
      for (int a = 0; a < nd; a++) sB += gB[a] * gB[a];
      const double NA = std::sqrt(sA), NB = std::sqrt(sB);
      bool zeroN = false;
      if (NA > NB) {
        for (int a = 0; a < nd; a++) n[a] = gA[a] / NA;
      } else if (NB > NA) {
        for (int a = 0; a < nd; a++) n[a] = -gB[a] / NB;
      } else {
        double dd[3], sD = 0.0;
        for (int a = 0; a < nd; a++) dd[a] = gA[a] - gB[a];
        for (int a = 0; a < nd; a++) sD += dd[a] * dd[a];
        const double ND = std::sqrt(sD);
        if (ND > 0.0) for (int a = 0; a < nd; a++) n[a] = dd[a] / ND;
        else zeroN = true;
      }
      if (LADRUNO_MUTATE_MPM == MUT_C_NORMALFLIP && !zeroN)
        for (int a = 0; a < nd; a++) n[a] = -n[a];
      // the record's head and the state before the correction
      r[0] = (double)grid.publicId(i);
      r[1] = fA;
      r[2] = fB;
      r[3] = cBody[fA];
      r[4] = cBody[fB];
      r[6] = mA;
      r[7] = mB;
      double *rGA = r + 8, *rGB = rGA + nd, *rn = rGB + nd, *rvA0 = rn + nd, *rvB0 = rvA0 + nd,
             *rvcm = rvB0 + nd, *rsc = rvcm + nd, *rdp = rsc + 3, *rvA1 = rdp + nd,
             *rvB1 = rvA1 + nd, *rdW = rvB1 + nd, *rd = rdW + 1;
      for (int a = 0; a < nd; a++) {
        rGA[a] = GA[a];
        rGB[a] = GB[a];
        rn[a] = zeroN ? 0.0 : n[a];
        rvA0[a] = vA[a];
        rvB0[a] = vB[a];
        rvcm[a] = (mA * vA[a] + mB * vB[a]) / (mA + mB);
      }
      int flag = 0;
      if (!zeroN) {
        double vr[3], vrn = 0.0;
        for (int a = 0; a < nd; a++) vr[a] = vA[a] - vB[a];
        for (int a = 0; a < nd; a++) vrn += vr[a] * n[a];
        rsc[0] = vrn;
        flag = 1;
        // Amendment 1 (K5', A1.1): the extent gap d = s_B - s_A along n, at t_n, over the node's
        // own entries and those of the ghosts slaved to it (reflected about the crossed face)
        double eA = -std::numeric_limits<double>::infinity();
        double eB = std::numeric_limits<double>::infinity();
        {
          const int noMir[3] = {0, 0, 0};
          const double noC[3] = {0.0, 0.0, 0.0};
          extentAt(t, fA, fB, n, noMir, noC, eA, eB);
          auto it = std::lower_bound(imgSl.begin(), imgSl.end(), std::make_pair(i, -1));
          for (; it != imgSl.end() && it->first == i; ++it) {
            const size_t s = (size_t)it->second;
            int ijk[3], mir[3] = {0, 0, 0};
            double c2[3] = {0.0, 0.0, 0.0};
            grid.extIJK(slave[s], ijk);
            for (int a = 0; a < nd; a++) {
              if (!(slaveQ[3 * s + a] < 0.0)) continue;
              mir[a] = 1;
              c2[a] = 2.0 * (ijk[a] < 0 ? grid.x0[a] : grid.x0[a] + grid.n[a] * grid.h);
            }
            extentAt(slaveT[s], fA, fB, n, mir, c2, eA, eB);
          }
        }
        const double dgap = eB - eA;
        rd[0] = dgap;
        const bool approach = vrn > 0.0 || LADRUNO_MUTATE_MPM == MUT_C_NOAPPROACH;
        if (approach && dgap > 0.0) flag = 4;          // A1.2: gap open, no correction
        else if (approach) {
          double w[3], s2 = 0.0;
          for (int a = 0; a < nd; a++) w[a] = vr[a] - vrn * n[a];
          for (int a = 0; a < nd; a++) s2 += w[a] * w[a];
          const double tt = std::sqrt(s2);
          double red = (tt > 0.0) ? std::min(mu * vrn, tt) : 0.0;
          if (LADRUNO_MUTATE_MPM == MUT_C_NOFRICTION) red = 0.0;
          const double c = (tt > 0.0) ? red / tt : 0.0;
          const double mr = (mA * mB) / (mA + mB);
          for (int a = 0; a < nd; a++) {
            const double dp = -mr * (vrn * n[a] + c * w[a]);
            rdp[a] = dp;
            vA[a] += dp / mA;
            vB[a] -= dp / mB;
          }
          applyConditions(i, vA, true);                // K3a
          applyConditions(i, vB, true);
          flag = (red < tt) ? 2 : 3;
          rsc[1] = tt;
          rsc[2] = red;
          rdW[0] = 0.5 * mr * (vrn * vrn + red * (2.0 * tt - red));
          pairMr[q] = mr;
        }
      }
      r[5] = flag;
      for (int a = 0; a < nd; a++) {
        rvA1[a] = vA[a];
        rvB1[a] = vB[a];
      }
    }
  });
  // the tallies (§7), serially in ascending node id
  ctLast.nPair = nPair;
  for (long q = 0; q < nPair; q++) {
    const double *r = &rec[(size_t)q * RL];
    const int flag = (int)r[5];
    if (flag == 0) { ctLast.nZeroNormal++; continue; }
    if (flag == 1) continue;
    if (flag == 4) { ctLast.nGapOpen++; continue; }   // Amendment 1 (A1.6)
    const double *rsc = r + 8 + 6 * nd;
    ctLast.nApproach++;
    if (flag == 3) ctLast.nStick++;
    ctLast.Jn += pairMr[q] * rsc[0];
    ctLast.Jt += pairMr[q] * rsc[2];
    ctLast.W += r[RL - 2];                   // dW (d is the last column)
  }
  if (contactRecord) contactNodesDump = rec;

  // ---- §4.9: damping on the net force (K3'), conditions, FLIP increments, slaves ---------
  pfor(nAll, [&](long lo, long hi, int) {
    for (long t = lo; t < hi; t++) {
      const long i = touched[t];
      if (gslave[i]) continue;
      for (int f = 0; f < NF; f++) {
        const size_t s = SI(f, i), v = s * (size_t)nd;
        if (!cact[s]) continue;
        const double m = cm[s];
        double *v1 = &cv1[v], *aa = &ca[v];     // aa holds vn here
        if (par.damping > 0.0) {
          for (int a = 0; a < nd; a++) {
            const double vn = aa[a];
            double fnet = m * (v1[a] - vn) / dt;
            const double sg = (vn > 0.0) ? 1.0 : ((vn < 0.0) ? -1.0 : 0.0);
            fnet -= par.damping * std::fabs(fnet) * sg;
            v1[a] = vn + dt * fnet / m;
          }
          applyConditions(i, v1, true);
        }
        for (int a = 0; a < nd; a++) aa[a] = (v1[a] - aa[a]) / dt;
      }
    }
  });
  for (int f = 0; f < NF; f++)
    for (int q = fsPtr[f]; q < fsPtr[f + 1]; q++) {
      const size_t s = (size_t)fsIdx[q];
      const size_t vg = VI(f, slave[s]), vi = VI(f, slaveImg[s]);
      cact[SI(f, slave[s])] = cact[SI(f, slaveImg[s])];
      for (int a = 0; a < nd; a++) {
        cv1[vg + a] = slaveSg[3 * s + a] * cv1[vi + a];
        ca[vg + a] = slaveSg[3 * s + a] * ca[vi + a];
      }
    }

  // ---- §4.10: G2P from the particle's own field, and A7 -----------------------------------
  ph.go(PH_G2P);
  tx.resize(P.x.size());
  tv.resize(P.v.size());
  blkFirst.assign((size_t)nbP, -1);
  pfor(N, [&](long lo, long hi, int bl) {
    int worst = -1;
    for (int p = (int)lo; p < (int)hi; p++) {
      const size_t base = VI(cField[p], 0);
      double sa[3] = {0, 0, 0}, sv[3] = {0, 0, 0};
      for (long k = supStart[p]; k < supStart[p + 1]; k++) {
        const size_t v = base + (size_t)nd * (size_t)supNode[k];
        for (int a = 0; a < nd; a++) {
          sa[a] += supS[k] * ca[v + a];
          sv[a] += supS[k] * cv1[v + a];
        }
      }
      for (int a = 0; a < nd; a++) {
        const double vp = P.v[nd * p + a];
        tv[nd * p + a] = par.flip * (vp + dt * sa[a]) + (1.0 - par.flip) * sv[a];
        double dx = dt * sv[a];
        if (LADRUNO_MUTATE_MPM == MUT_SCALE) dx *= MUT_SCALE_FACTOR;
        tx[nd * p + a] = P.x[nd * p + a] + dx;
      }
      for (int a = 0; a < nd; a++)
        if (!admissibleAxis(grid, par.basis, a, tx[nd * p + a], P.lp[nd * p + a])) {
          if (worst < 0 || P.id[p] < P.id[worst]) worst = p;
          break;
        }
    }
    blkFirst[bl] = worst;
  });
  {
    int worst = -1;
    for (int bl = 0; bl < nbP; bl++)
      if (blkFirst[bl] >= 0 && (worst < 0 || P.id[blkFirst[bl]] < P.id[worst])) worst = blkFirst[bl];
    if (worst >= 0) {
      err = "the step would carry particle " + std::to_string((long long)P.id[worst]) +
            " out of the grid (interface A7); step refused, nothing changed";
      ph.stop();
      cleanup();
      return -1;
    }
  }

  // ---- §4.11: the second projection, per field, with no-penetration contact --------------
  ph.go(PH_PROJECT2);
  pfor(nT, [&](long lo, long hi, int) {
    for (long t = lo; t < hi; t++) {
      const long i = touched[t];
      for (int e = tPtr[t]; e < tPtr[t + 1]; e++) {
        const long k = tEntry[e];
        const int p = pOf[k];
        const size_t v = VI(cField[p], i);
        for (int a = 0; a < nd; a++) cvs[v + a] += supS[k] * P.m[p] * tv[nd * p + a];
      }
    }
  });
  for (int f = 0; f < NF; f++)
    for (int q = fsPtr[f]; q < fsPtr[f + 1]; q++) {
      const size_t s = (size_t)fsIdx[q];
      const size_t vg = VI(f, slave[s]), vi = VI(f, slaveImg[s]);
      for (int a = 0; a < nd; a++) cvs[vi + a] += slaveSg[3 * s + a] * cvs[vg + a];
    }
  pfor(nAll, [&](long lo, long hi, int) {
    for (long t = lo; t < hi; t++) {
      const long i = touched[t];
      if (gslave[i]) continue;
      for (int f = 0; f < NF; f++) {
        const size_t s = SI(f, i), v = s * (size_t)nd;
        double vs[3] = {0, 0, 0};
        if (cact[s]) {
          for (int a = 0; a < nd; a++) vs[a] = cvs[v + a] / cm[s];
          applyConditions(i, vs, false);
        }
        for (int a = 0; a < nd; a++) cvs[v + a] = vs[a];
      }
    }
  });
  std::vector<unsigned char> hit2((size_t)nPair, 0);
  pfor(nPair, [&](long lo, long hi, int) {
    for (long q = lo; q < hi; q++) {
      if (rec[(size_t)q * RL + 5] == 0.0) continue;    // a zero normal: no correction
      if (rec[(size_t)q * RL + RL - 1] > 0.0) continue; // A1.3: the first pass's gap verdict
      const long t = pairT[q], i = touched[t];
      const int fA = nodeFA[t], fB = nodeFB[t];
      const double mA = cm[SI(fA, i)], mB = cm[SI(fB, i)];
      const double *n = &pairN[(size_t)q * nd];
      double *vA = &cvs[VI(fA, i)], *vB = &cvs[VI(fB, i)];
      double vrn = 0.0;
      for (int a = 0; a < nd; a++) vrn += (vA[a] - vB[a]) * n[a];
      if (!(vrn > 0.0) && LADRUNO_MUTATE_MPM != MUT_C_NOAPPROACH) continue;
      const double mr = (mA * mB) / (mA + mB);
      for (int a = 0; a < nd; a++) {
        const double dp = -mr * vrn * n[a];
        vA[a] += dp / mA;
        vB[a] -= dp / mB;
      }
      applyConditions(i, vA, false);                   // K3a
      applyConditions(i, vB, false);
      hit2[q] = 1;
    }
  });
  for (long q = 0; q < nPair; q++) ctLast.nApproach2 += hit2[q];
  for (int f = 0; f < NF; f++)
    for (int q = fsPtr[f]; q < fsPtr[f + 1]; q++) {
      const size_t s = (size_t)fsIdx[q];
      const size_t vg = VI(f, slave[s]), vi = VI(f, slaveImg[s]);
      for (int a = 0; a < nd; a++) cvs[vg + a] = slaveSg[3 * s + a] * cvs[vi + a];
    }
  if (contactRecord) {                // §7's field-node dump: fields ascending, then node id
    std::vector<long> ord;
    for (long t = 0; t < nAll; t++)
      if (!gslave[touched[t]]) ord.push_back(touched[t]);
    std::sort(ord.begin(), ord.end());
    for (int f = 0; f < NF; f++)
      for (long i : ord) {
        const size_t s = SI(f, i), v = s * (size_t)nd;
        if (!cact[s]) continue;
        contactGridDump.push_back(f);
        contactGridDump.push_back((double)grid.publicId(i));
        contactGridDump.push_back(cm[s]);
        for (int a = 0; a < nd; a++) contactGridDump.push_back(cG[v + a]);
        for (int a = 0; a < nd; a++) contactGridDump.push_back(cp[v + a]);
        for (int a = 0; a < nd; a++) contactGridDump.push_back(cv1[v + a]);
        for (int a = 0; a < nd; a++) contactGridDump.push_back(ca[v + a]);
        for (int a = 0; a < nd; a++) contactGridDump.push_back(cvs[v + a]);
      }
  }

  // ---- §4.12: kinematics and the material, from the particle's own field ------------------
  ph.go(PH_UPDATE);
  const int nn = nd * nd;
  tF.resize(P.F.size()); tR.resize(P.R.size()); tV.resize(N);
  teps.resize(P.eps.size()); tsh.resize(P.sigHat.size()); tsig.resize(P.sig.size());
  upStatus.resize((size_t)N);
  auto kinematics = [&](int p) -> unsigned char {
    const double *Fn = &P.F[nn * p];
    double dF[9], dFu[9], F1[9];
    if (stepIncrementAt(p, &cvs[VI(cField[p], 0)], dt, al ? talFlag[p] : 0, dF, dFu) != 0)
      return 1;
    for (int a = 0; a < nd; a++)
      for (int c = 0; c < nd; c++) {
        double s = 0.0;
        for (int e = 0; e < nd; e++) s += dF[nd * a + e] * Fn[nd * e + c];
        F1[nd * a + c] = s;
      }
    double deps[6], R1[9], J1 = 0.0;
    int st;
    if (par.smallKin) {
      st = smallIncrement(nd, dF, deps, R1) ? 0 : -1;
      J1 = 1.0;
    } else {
      st = (nd == 3) ? ladruno_hypo::hypoIncrementFromF(Fn, F1, deps, R1, &J1)
                     : ladruno_hypo::hypoIncrementFromFPlaneStrain(Fn, F1, deps, R1, &J1);
    }
    if (st != 0) return 2;
    for (int k = 0; k < nvv; k++) teps[nvv * p + k] = P.eps[nvv * p + k] + deps[k];
    for (int k = 0; k < nn; k++) { tF[nn * p + k] = F1[k]; tR[nn * p + k] = R1[k]; }
    tV[p] = J1 * P.V0[p];
    return 0;
  };
  auto push = [&](int p) {
    if (par.smallKin) for (int k = 0; k < nvv; k++) tsig[nvv * p + k] = tsh[nvv * p + k];
    else if (nd == 3) ladruno_hypo::pushStress6(&tR[nn * p], &tsh[nvv * p], &tsig[nvv * p]);
    else ladruno_hypo::pushStressPlaneStrain(&tR[nn * p], &tsh[nvv * p], &tsig[nvv * p]);
  };
  auto failText = [&](int p, int kind) {
    const std::string id = std::to_string((long long)P.id[p]);
    if (kind == 1)
      return "the anti-locking increment of particle " + id +
             " refused: det(dF) <= 0 or det(dF_cell) <= 0 (inverted or collapsed)";
    if (kind == 2)
      return "the kinematic update of particle " + id +
             " refused: det(F_mid) <= 0 or det(F) <= 0 (inverted or collapsed)";
    return "the material of particle " + id + " failed to integrate the trial strain";
  };
  const bool matPar = thr && matThreaded;
  if (matPar) {
    blkFirst.assign((size_t)nbP, -1);
    pfor(N, [&](long lo, long hi, int bl) {
      int first = -1;
      for (int p = (int)lo; p < (int)hi; p++) {
        unsigned char st = kinematics(p);
        if (st == 0) {
          double sm[6];
          if (mats.setTrialStrain(p, &teps[nvv * p], sm) < 0) st = 3;
          else {
            for (int k = 0; k < nvv; k++) tsh[nvv * p + k] = P.sig0[nvv * p + k] + sm[k];
            push(p);
          }
        }
        upStatus[p] = st;
        if (st != 0 && first < 0) first = p;
      }
      blkFirst[bl] = first;
    });
    mats.afterParallel();
    int pf = -1;
    for (int bl = 0; bl < nbP && pf < 0; bl++) pf = blkFirst[bl];
    if (pf >= 0) {
      const int kind = upStatus[pf];
      err = failText(pf, kind);
      if (kind == 3) lastMatFail = pf;
      for (int q = 0; q < N; q++)
        if (q < pf || (q == pf && kind == 3) ||
            (q > pf && (upStatus[q] == 0 || upStatus[q] == 3)))
          mats.revertToLastCommit(q);
      ph.stop();
      cleanup();
      return -1;
    }
  } else {
    // kinematics (parallel when threaded), the material calls serially in particle order (the
    // serial call sequence, stopping at the first failing particle), then the push
    if (thr) quiet.begin();
    pfor(N, [&](long lo, long hi, int) {
      for (int p = (int)lo; p < (int)hi; p++) upStatus[p] = kinematics(p);
    });
    for (int p = 0; p < N; p++) {
      if (upStatus[p] != 0) {
        err = failText(p, upStatus[p]);
        revertAll(mats, p);
        ph.stop();
        cleanup();
        return -1;
      }
      double sm[6];
      if (mats.setTrialStrain(p, &teps[nvv * p], sm) < 0) {
        err = failText(p, 3);
        revertAll(mats, p + 1);
        ph.stop();
        cleanup();
        return -1;
      }
      for (int k = 0; k < nvv; k++) tsh[nvv * p + k] = P.sig0[nvv * p + k] + sm[k];
    }
    quiet.end();
    pfor(N, [&](long lo, long hi, int) {
      for (int p = (int)lo; p < (int)hi; p++) push(p);
    });
  }
  ph.stop();                          // the grid reset is the advance's own time
  if (thr && !matThreaded) quiet.begin();
  cleanup();

  // ---- step 6: commit the particle materials; a refusal aborts (W17) -----
  ph.go(PH_COMMIT);
  mats.clearRefusals();
  if (matPar) {
    pfor(N, [&](long lo, long hi, int) {
      for (int p = (int)lo; p < (int)hi; p++) mats.commitState(p);
    });
    mats.afterParallel();
  } else {
    for (int p = 0; p < N; p++) mats.commitState(p);
  }
  quiet.end();
  const int nRefC = mats.pendingRefusals();
  ph.stop();
  if (nRefC > 0) {
    err = std::to_string(nRefC) + " particle material point(s) REFUSED this commit; sibling "
          "points have already committed, so the run is aborted (ADR 232 W17)";
    return -2;
  }

  // ---- step 7: G2P kinematics take their trial values ---------------------
  P.x.swap(tx); P.v.swap(tv); P.F.swap(tF); P.R.swap(tR); P.V.swap(tV);
  P.eps.swap(teps); P.sigHat.swap(tsh); P.sig.swap(tsig);
  if (par.antiLocking) countAntiLocking(talFlag);
  ctLast.accepted = 1;
  ctSteps++;
  ctJnCum += ctLast.Jn;
  ctJtCum += ctLast.Jt;
  ctWCum += ctLast.W;
  return 0;
}

} // namespace ladruno_mpm

#endif
