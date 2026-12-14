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

// LadrunoAEMContact2DKernel.h — header-only, OpenSees-free 2D open-universe rigid-block
// collision & recontact engine for AEM.
//
// Mirrors ContactEngine2D in aem_prototypes/aem2d_oracle.py:
//   - Broad phase: uniform spatial hash over current-config block AABBs
//   - Narrow phase: Corner-to-Ground (ELS §6.2.3) + exact 2D SAT & Sutherland-Hodgman
//     2-point manifold (fixed per-slot stiffness kn/2, ks/2 -> C0 continuous across 1<->2 pts)
//   - Normal law: ELS §6.4 / Walton-Braun bilinear hysteretic unloading (r = 1/sqrt(n))
//   - Tangential law: Coulomb stick-slip with persistent per-slot friction history
//   - Non-explosive separation handoff: face-pair-scoped crush offset (markPairJustSeparated)
//
// No OpenSees types — raw double[] + STL + <cmath> only.

#ifndef LadrunoAEMContact2DKernel_h
#define LadrunoAEMContact2DKernel_h

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace LadrunoAEMContact2DKernel {

struct BlockProxy2D {
    int bid = 0;
    double centroid0[2] = {0.0, 0.0};
    std::vector<double> localVerts;  // flat CCW [x0,y0, x1,y1, ...] relative to centroid0
    double thickness = 1.0;
    double area = 1.0;
    double mass = 1.0;
    double iz = 1.0;
    double E_contact = 25.0e9;
    double G_contact = 10.0e9;
    double mu_contact = 0.5;
    double rebound_n = 4.0;
};

struct ContactSlotState {
    double delta_max = 0.0;
    double ft_prev = 0.0;
    bool active_last = false;
};

struct ContactParams2D {
    double nf = 1.0e-2;
    double sf = 2.0e-3;
    bool hasGround = false;
    double groundY = 0.0;
    double groundE = 30.0e9;
    double groundMu = 0.6;
    double groundReboundN = 4.0;
    double viscRatio = 0.0;
};

inline uint64_t packPairKey(int a, int b)
{
    uint32_t lo = static_cast<uint32_t>(a < b ? a : b);
    uint32_t hi = static_cast<uint32_t>(a < b ? b : a);
    return (static_cast<uint64_t>(lo) << 32) | static_cast<uint64_t>(hi);
}

// Pack (src[20b], corner[8b], dst+1[20b], edge[8b]) into uint64_t (supports up to 1M blocks).
inline uint64_t packSlotKey(int src, int corner, int dst, int edge)
{
    uint64_t s = static_cast<uint64_t>(src & 0xFFFFF);
    uint64_t k = static_cast<uint64_t>(corner & 0xFF);
    uint64_t d = static_cast<uint64_t>((dst + 1) & 0xFFFFF);
    uint64_t e = static_cast<uint64_t>(edge & 0xFF);
    return (s << 36) | (k << 28) | (d << 8) | e;
}

inline uint64_t packCellKey(int ix, int iy)
{
    uint64_t ux = static_cast<uint64_t>(static_cast<uint32_t>(ix));
    uint64_t uy = static_cast<uint64_t>(static_cast<uint32_t>(iy));
    return (ux << 32) | uy;
}

class ContactEngine2D {
public:
    ContactParams2D params;
    double cellSize = 1.0;
    std::unordered_map<uint64_t, ContactSlotState> slots;
    std::unordered_set<uint64_t> justSeparatedPairs;
    struct CrushOffsetState2D {
        double offset = 0.0;
        // Unit contact normal (min(ia,ib) -> max(ia,ib)) in min(ia,ib) body frame.
        // Invariant to SAT ref/inc flips and rigid-body rotation (R5-1), while
        // preventing an unrelated face pair (>60 deg normal change) from inheriting
        // a stale crush offset (R4-5).
        double nLocalA[2] = {1.0, 0.0};
    };
    std::unordered_map<uint64_t, CrushOffsetState2D> pairCrushOffset;

    // Returns false if block count (> 0xFFFFE) or any polygon vertex count (> 255)
    // exceeds packSlotKey bit packing limits.
    bool configure(const std::vector<BlockProxy2D>& blocks, const ContactParams2D& p)
    {
        params = p;
        slots.clear();
        justSeparatedPairs.clear();
        pairCrushOffset.clear();
        if (blocks.size() > 0xFFFFEULL) {
            return false;
        }
        for (size_t i = 0; i < blocks.size(); ++i) {
            if (blocks[i].localVerts.size() / 2 > 255U) {
                return false;
            }
        }
        if (blocks.empty()) {
            cellSize = 1.0;
            return true;
        }
        std::vector<double> diags(blocks.size());
        for (size_t i = 0; i < blocks.size(); ++i) {
            diags[i] = std::sqrt(2.0 * blocks[i].area);
        }
        std::sort(diags.begin(), diags.end());
        double med = diags[diags.size() / 2];
        cellSize = std::max(1.25 * med, 1.0e-6);
        return true;
    }

    void reset()
    {
        slots.clear();
        justSeparatedPairs.clear();
        pairCrushOffset.clear();
    }

    // Notify contact engine when a bonded pair transitions to separated so any
    // pre-existing crushed concrete overlap does not inject artificial elastic
    // explosion energy on the first post-separation contact step.
    void markPairJustSeparated(uint64_t pkey) { justSeparatedPairs.insert(pkey); }

    // Evaluate open-universe rigid-block contact forces.
    // q[3*nb], v[3*nb]: block [ux, uy, th] and velocities.
    // bondedPairs: set of packPairKey(bi, bj) for interfaces with separated == false.
    // fConOut[3*nb]: output contact forces (zeroed on entry).
    // Returns number of active contact points.
    // Optional blockActive[nb] mask (if non-null, inactive blocks with 0 are skipped).
    int computeForces(
        const std::vector<BlockProxy2D>& blocks,
        const double* q,
        const double* v,
        double dt,
        const std::unordered_set<uint64_t>& bondedPairs,
        double* fConOut,
        bool commit = true,
        const uint8_t* blockActive = nullptr)
    {
        const int nb = static_cast<int>(blocks.size());
        for (int i = 0; i < 3 * nb; ++i) fConOut[i] = 0.0;
        if (nb == 0) return 0;

        auto isActive = [&](int idx) -> bool {
            return (blockActive == nullptr) || (blockActive[idx] != 0);
        };

        // Precompute current world vertices and AABBs
        std::vector<std::vector<double>> vertsAll(static_cast<size_t>(nb));
        std::vector<double> aabbs(static_cast<size_t>(4 * nb));  // [xmin, ymin, xmax, ymax]

        for (int i = 0; i < nb; ++i) {
            const BlockProxy2D& b = blocks[static_cast<size_t>(i)];
            const int nv = static_cast<int>(b.localVerts.size() / 2);
            std::vector<double>& vw = vertsAll[static_cast<size_t>(i)];
            vw.resize(static_cast<size_t>(2 * nv));

            const double cx = b.centroid0[0] + q[3 * i + 0];
            const double cy = b.centroid0[1] + q[3 * i + 1];
            const double th = q[3 * i + 2];
            const double c = std::cos(th);
            const double s = std::sin(th);

            double xmin = 1.0e300, ymin = 1.0e300, xmax = -1.0e300, ymax = -1.0e300;
            for (int k = 0; k < nv; ++k) {
                double lx = b.localVerts[2 * k];
                double ly = b.localVerts[2 * k + 1];
                double wx = cx + c * lx - s * ly;
                double wy = cy + s * lx + c * ly;
                vw[2 * k] = wx;
                vw[2 * k + 1] = wy;
                if (wx < xmin) xmin = wx;
                if (wx > xmax) xmax = wx;
                if (wy < ymin) ymin = wy;
                if (wy > ymax) ymax = wy;
            }
            aabbs[4 * i + 0] = xmin;
            aabbs[4 * i + 1] = ymin;
            aabbs[4 * i + 2] = xmax;
            aabbs[4 * i + 3] = ymax;
        }

        int nActive = 0;
        std::unordered_set<uint64_t> touchedSlots;

        auto evalNormalHyst = [&](double delta, double deltaDot, double kn, double nReb,
                                  double cCritSlot, ContactSlotState& slot, bool doCommit) -> double {
            ContactSlotState local = slot;
            if (delta <= 0.0) {
                local.delta_max = 0.0;
                local.ft_prev = 0.0;
                local.active_last = false;
                if (doCommit) slot = local;
                return 0.0;
            }
            double fnEl = 0.0;
            if (delta >= local.delta_max) {
                local.delta_max = delta;
                fnEl = kn * delta;
            } else {
                fnEl = kn * (nReb * delta - (nReb - 1.0) * local.delta_max);
                if (fnEl < 0.0) fnEl = 0.0;
            }
            double fn = fnEl;
            if (params.viscRatio > 0.0 && fnEl > 0.0) {
                fn = fnEl + params.viscRatio * cCritSlot * deltaDot;
                if (fn < 0.0) fn = 0.0;
            }
            local.active_last = true;
            if (doCommit) slot = local;
            return fn;
        };

        // --- 1. Corner-to-Ground (ELS §6.2.3) ---
        if (params.hasGround) {
            const double gy = params.groundY;
            for (int i = 0; i < nb; ++i) {
                if (!isActive(i)) continue;
                if (aabbs[4 * i + 1] >= gy) continue;
                const BlockProxy2D& b = blocks[static_cast<size_t>(i)];
                const std::vector<double>& vw = vertsAll[static_cast<size_t>(i)];
                const int nv = static_cast<int>(vw.size() / 2);

                const double cix = b.centroid0[0] + q[3 * i + 0];
                const double ciy = b.centroid0[1] + q[3 * i + 1];
                const double vix = v[3 * i + 0];
                const double viy = v[3 * i + 1];
                const double wi = v[3 * i + 2];

                const double Emin = std::min(b.E_contact, params.groundE);
                const double Gmin = std::min(b.G_contact, params.groundE / 2.4);
                const double kn = Emin * params.nf * b.thickness;
                const double ks = Gmin * params.sf * b.thickness;
                const double mu = std::min(b.mu_contact, params.groundMu);
                const double nReb = std::max(b.rebound_n, params.groundReboundN);

                for (int k = 0; k < nv; ++k) {
                    double px = vw[2 * k];
                    double py = vw[2 * k + 1];
                    double delta = gy - py;
                    uint64_t key = packSlotKey(i, k, -1, 0);
                    if (delta <= 0.0) {
                        if (commit) {
                            auto it = slots.find(key);
                            if (it != slots.end()) {
                                it->second.delta_max = 0.0;
                                it->second.ft_prev = 0.0;
                                it->second.active_last = false;
                            }
                        }
                        continue;
                    }
                    touchedSlots.insert(key);
                    ContactSlotState scratchSlot;
                    ContactSlotState* slotPtr = nullptr;
                    if (commit) {
                        slotPtr = &slots[key];
                    } else {
                        auto it = slots.find(key);
                        if (it != slots.end()) scratchSlot = it->second;
                        slotPtr = &scratchSlot;
                    }

                    double rx = px - cix;
                    double ry = py - ciy;
                    double vpx = vix - wi * ry;
                    double vpy = viy + wi * rx;
                    double deltaDot = -vpy;

                    const double cCritGround = 2.0 * std::sqrt(kn * b.mass);
                    double fn = evalNormalHyst(delta, deltaDot, kn, nReb, cCritGround, *slotPtr, commit);
                    if (fn <= 0.0) continue;
                    ++nActive;

                    double ftTrial = slotPtr->ft_prev - ks * (vpx * dt);
                    double ftCap = mu * fn;
                    double ft = (std::fabs(ftTrial) <= ftCap) ? ftTrial : std::copysign(ftCap, ftTrial);
                    if (commit) slotPtr->ft_prev = ft;

                    // n_g = (0, 1), t_g = (1, 0)
                    fConOut[3 * i + 0] += ft;
                    fConOut[3 * i + 1] += fn;
                    fConOut[3 * i + 2] += rx * fn - ry * ft;
                }
            }
        }

        // --- 2. Broad-phase spatial hash ---
        const double invH = 1.0 / cellSize;
        std::unordered_map<uint64_t, std::vector<int>> grid;
        grid.reserve(static_cast<size_t>(nb * 2));
        for (int i = 0; i < nb; ++i) {
            if (!isActive(i)) continue;
            int ix0 = static_cast<int>(std::floor(aabbs[4 * i + 0] * invH));
            int iy0 = static_cast<int>(std::floor(aabbs[4 * i + 1] * invH));
            int ix1 = static_cast<int>(std::floor(aabbs[4 * i + 2] * invH));
            int iy1 = static_cast<int>(std::floor(aabbs[4 * i + 3] * invH));
            for (int ix = ix0; ix <= ix1; ++ix) {
                for (int iy = iy0; iy <= iy1; ++iy) {
                    grid[packCellKey(ix, iy)].push_back(i);
                }
            }
        }

        std::vector<uint64_t> candPairs;
        for (const auto& kv : grid) {
            const std::vector<int>& cell = kv.second;
            const size_t m = cell.size();
            if (m < 2) continue;
            for (size_t aIdx = 0; aIdx < m; ++aIdx) {
                int ia = cell[aIdx];
                for (size_t bIdx = aIdx + 1; bIdx < m; ++bIdx) {
                    int ib = cell[bIdx];
                    uint64_t pkey = packPairKey(ia, ib);
                    if (bondedPairs.count(pkey)) continue;
                    if (aabbs[4 * ia + 2] >= aabbs[4 * ib + 0] &&
                        aabbs[4 * ib + 2] >= aabbs[4 * ia + 0] &&
                        aabbs[4 * ia + 3] >= aabbs[4 * ib + 1] &&
                        aabbs[4 * ib + 3] >= aabbs[4 * ia + 1]) {
                        candPairs.push_back(pkey);
                    }
                }
            }
        }
        std::sort(candPairs.begin(), candPairs.end());
        candPairs.erase(std::unique(candPairs.begin(), candPairs.end()), candPairs.end());

        // --- 3. Narrow phase: exact 2D SAT + Sutherland-Hodgman 2-point manifold ---
        // Unlike naive strict point-in-polygon (sd < 0), SAT + incident-edge clipping
        // handles equal-height face-to-face sliding impacts (where corners lie on
        // sd == 0 of top/bottom edges) and crossed-edge overlaps with zero pass-through.
        auto computeNormals = [](const std::vector<double>& verts,
                                 std::vector<double>& enx,
                                 std::vector<double>& eny) {
            const int nv = static_cast<int>(verts.size() / 2);
            enx.resize(static_cast<size_t>(nv));
            eny.resize(static_cast<size_t>(nv));
            for (int e = 0; e < nv; ++e) {
                const int en = (e + 1) % nv;
                const double dx = verts[2 * en] - verts[2 * e];
                const double dy = verts[2 * en + 1] - verts[2 * e + 1];
                double el = std::hypot(dx, dy);
                if (el < 1.0e-12) el = 1.0e-12;
                enx[static_cast<size_t>(e)] = dy / el;
                eny[static_cast<size_t>(e)] = -dx / el;
            }
        };

        auto findMinSepAxis = [](const std::vector<double>& vRef,
                                 const std::vector<double>& enRefX,
                                 const std::vector<double>& enRefY,
                                 const std::vector<double>& vInc,
                                 int& bestEdgeOut,
                                 double& bestSepOut) -> bool {
            const int nRef = static_cast<int>(vRef.size() / 2);
            const int nInc = static_cast<int>(vInc.size() / 2);
            bestEdgeOut = -1;
            bestSepOut = -1.0e300;
            for (int e = 0; e < nRef; ++e) {
                const double rx = vRef[2 * e];
                const double ry = vRef[2 * e + 1];
                const double nx = enRefX[static_cast<size_t>(e)];
                const double ny = enRefY[static_cast<size_t>(e)];
                double minProj = 1.0e300;
                for (int k = 0; k < nInc; ++k) {
                    const double proj = (vInc[2 * k] - rx) * nx + (vInc[2 * k + 1] - ry) * ny;
                    if (proj < minProj) minProj = proj;
                }
                if (minProj >= 0.0) {
                    return false;  // Separating axis found -> no overlap
                }
                if (minProj > bestSepOut) {
                    bestSepOut = minProj;
                    bestEdgeOut = e;
                }
            }
            return (bestEdgeOut >= 0);
        };

        auto clipSegmentAgainstPlane = [](double p0[2], int& id0,
                                          double p1[2], int& id1,
                                          double nx, double ny, double offset) -> int {
            // Keep points satisfying (p . n) >= offset.
            const double d0 = p0[0] * nx + p0[1] * ny - offset;
            const double d1 = p1[0] * nx + p1[1] * ny - offset;
            double outPts[2][2];
            int outIds[2];
            int nOut = 0;
            if (d0 >= 0.0) {
                outPts[nOut][0] = p0[0]; outPts[nOut][1] = p0[1];
                outIds[nOut] = id0;
                ++nOut;
            }
            if (d1 >= 0.0) {
                outPts[nOut][0] = p1[0]; outPts[nOut][1] = p1[1];
                outIds[nOut] = id1;
                ++nOut;
            }
            if ((d0 < 0.0 && d1 > 0.0) || (d0 > 0.0 && d1 < 0.0)) {
                const double alpha = d0 / (d0 - d1);
                outPts[nOut][0] = p0[0] + alpha * (p1[0] - p0[0]);
                outPts[nOut][1] = p0[1] + alpha * (p1[1] - p0[1]);
                outIds[nOut] = (d0 < 0.0) ? id0 : id1;
                ++nOut;
            }
            if (nOut >= 1) {
                p0[0] = outPts[0][0]; p0[1] = outPts[0][1]; id0 = outIds[0];
            }
            if (nOut >= 2) {
                p1[0] = outPts[1][0]; p1[1] = outPts[1][1]; id1 = outIds[1];
            }
            return nOut;
        };

        std::vector<double> enAx, enAy, enBx, enBy;
        std::unordered_set<uint64_t> activeOverlapPairs;
        for (uint64_t pkey : candPairs) {
            const int ia = static_cast<int>(pkey >> 32);
            const int ib = static_cast<int>(pkey & 0xFFFFFFFFULL);
            const std::vector<double>& vA = vertsAll[static_cast<size_t>(ia)];
            const std::vector<double>& vB = vertsAll[static_cast<size_t>(ib)];

            computeNormals(vA, enAx, enAy);
            computeNormals(vB, enBx, enBy);

            int edgeA = -1, edgeB = -1;
            double sepA = -1.0e300, sepB = -1.0e300;
            if (!findMinSepAxis(vA, enAx, enAy, vB, edgeA, sepA)) continue;
            if (!findMinSepAxis(vB, enBx, enBy, vA, edgeB, sepB)) continue;

            // Choose reference polygon with smaller penetration (sep closer to 0).
            const bool bIsRef = (sepB > sepA + 1.0e-12);
            const int ref = bIsRef ? ib : ia;
            const int inc = bIsRef ? ia : ib;
            const int refEdge = bIsRef ? edgeB : edgeA;
            const std::vector<double>& vRef = bIsRef ? vB : vA;
            const std::vector<double>& vInc = bIsRef ? vA : vB;
            const std::vector<double>& enRefX = bIsRef ? enBx : enAx;
            const std::vector<double>& enRefY = bIsRef ? enBy : enAy;
            const std::vector<double>& enIncX = bIsRef ? enAx : enBx;
            const std::vector<double>& enIncY = bIsRef ? enAy : enBy;

            const int nRef = static_cast<int>(vRef.size() / 2);
            const int nInc = static_cast<int>(vInc.size() / 2);
            const double nx = enRefX[static_cast<size_t>(refEdge)];
            const double ny = enRefY[static_cast<size_t>(refEdge)];
            const double tx = -ny;
            const double ty = nx;

            const int refNext = (refEdge + 1) % nRef;
            const double r1x = vRef[2 * refEdge];
            const double r1y = vRef[2 * refEdge + 1];
            const double r2x = vRef[2 * refNext];
            const double r2y = vRef[2 * refNext + 1];

            // Select most anti-parallel incident edge on inc
            int incEdge = 0;
            double minDot = 1.0e300;
            for (int e = 0; e < nInc; ++e) {
                const double dp = enIncX[static_cast<size_t>(e)] * nx +
                                  enIncY[static_cast<size_t>(e)] * ny;
                if (dp < minDot) {
                    minDot = dp;
                    incEdge = e;
                }
            }
            const int incNext = (incEdge + 1) % nInc;
            double cp0[2] = {vInc[2 * incEdge], vInc[2 * incEdge + 1]};
            double cp1[2] = {vInc[2 * incNext], vInc[2 * incNext + 1]};
            int cid0 = incEdge;
            int cid1 = incNext;

            // Clip incident edge against the two side planes of refEdge
            const double sideOff1 = r1x * tx + r1y * ty;
            int nClip = clipSegmentAgainstPlane(cp0, cid0, cp1, cid1, tx, ty, sideOff1);
            if (nClip < 2) continue;
            const double sideOff2 = -(r2x * tx + r2y * ty);
            nClip = clipSegmentAgainstPlane(cp0, cid0, cp1, cid1, -tx, -ty, sideOff2);
            if (nClip < 1) continue;

            // Keep clipped endpoints penetrating behind reference face (sd < 0)
            const double refOff = r1x * nx + r1y * ny;
            double manPts[2][2];
            double manPen[2];
            int manIds[2];
            int nMan = 0;
            const double candPts[2][2] = {{cp0[0], cp0[1]}, {cp1[0], cp1[1]}};
            const int candIds[2] = {cid0, cid1};
            for (int ci = 0; ci < nClip; ++ci) {
                const double sd = candPts[ci][0] * nx + candPts[ci][1] * ny - refOff;
                if (sd < 0.0) {
                    if (nMan == 1 &&
                        std::hypot(candPts[ci][0] - manPts[0][0], candPts[ci][1] - manPts[0][1]) < 1.0e-9) {
                        if (-sd > manPen[0]) manPen[0] = -sd;
                        continue;
                    }
                    manPts[nMan][0] = candPts[ci][0];
                    manPts[nMan][1] = candPts[ci][1];
                    manPen[nMan] = -sd;
                    manIds[nMan] = candIds[ci];
                    ++nMan;
                }
            }
            if (nMan == 0) continue;

            activeOverlapPairs.insert(pkey);
            // Key crush offset by canonical block pair + body-frame normal of min(ia,ib)
            // so SAT ref<->inc flips (e.g. 1e-4 rad tilt, R5-1) and rigid-body rotations
            // preserve the offset without injecting energy, while an unrelated face pair
            // (>60 deg normal change, R4-5) does not inherit it.
            const int aIdx = (ia < ib) ? ia : ib;
            const double sgnAB = (ref == aIdx) ? 1.0 : -1.0;
            const double nABx = sgnAB * nx;
            const double nABy = sgnAB * ny;
            const double ca = std::cos(q[3 * aIdx + 2]);
            const double sa = std::sin(q[3 * aIdx + 2]);
            const double nLocX = ca * nABx + sa * nABy;
            const double nLocY = -sa * nABx + ca * nABy;

            double maxPen = manPen[0];
            for (int mp = 1; mp < nMan; ++mp) {
                if (manPen[mp] > maxPen) maxPen = manPen[mp];
            }
            double crushOffset = 0.0;
            if (justSeparatedPairs.count(pkey)) {
                crushOffset = maxPen;
                if (commit) {
                    if (maxPen > 1.0e-12) {
                        pairCrushOffset[pkey] = {maxPen, {nLocX, nLocY}};
                    }
                    justSeparatedPairs.erase(pkey);
                }
            } else {
                auto itOff = pairCrushOffset.find(pkey);
                if (itOff != pairCrushOffset.end()) {
                    const double align = nLocX * itOff->second.nLocalA[0] +
                                         nLocY * itOff->second.nLocalA[1];
                    if (align > 0.5) {
                        if (maxPen < itOff->second.offset) {
                            crushOffset = maxPen;
                            if (commit) {
                                if (maxPen > 1.0e-12) {
                                    itOff->second.offset = maxPen;
                                } else {
                                    pairCrushOffset.erase(itOff);
                                }
                            }
                        } else {
                            crushOffset = itOff->second.offset;
                        }
                    } else {
                        // Misaligned normal (>60 deg): ignore crush offset for this face
                        // (R4-5) without erasing the entry (N2) — erased only on full separation.
                        crushOffset = 0.0;
                    }
                }
            }

            const BlockProxy2D& bInc = blocks[static_cast<size_t>(inc)];
            const BlockProxy2D& bRef = blocks[static_cast<size_t>(ref)];
            const double cix = bInc.centroid0[0] + q[3 * inc + 0];
            const double ciy = bInc.centroid0[1] + q[3 * inc + 1];
            const double crx = bRef.centroid0[0] + q[3 * ref + 0];
            const double cry = bRef.centroid0[1] + q[3 * ref + 1];

            const double vix = v[3 * inc + 0], viy = v[3 * inc + 1], wi = v[3 * inc + 2];
            const double vrx = v[3 * ref + 0], vry = v[3 * ref + 1], wr = v[3 * ref + 2];

            const double Emin = std::min(bInc.E_contact, bRef.E_contact);
            const double Gmin = std::min(bInc.G_contact, bRef.G_contact);
            const double Tmin = std::min(bInc.thickness, bRef.thickness);
            // Fixed per-slot stiffness (kn_face / 2) guarantees C0 force continuity
            // and exact conservative potential U = sum 0.5*kn_slot*max(0,delta)^2
            // as the 2nd corner crosses sd = 0 (eliminates R4-2 1/nMan jump).
            // Flat 2-point face-on-face contact recovers total stiffness kn_face
            // and total critical damping c_face = 2*sqrt(kn_face*mEff) (N4).
            const double knFace = Emin * params.nf * Tmin;
            const double kn = 0.5 * knFace;
            const double ks = 0.5 * Gmin * params.sf * Tmin;
            const double mu = std::min(bInc.mu_contact, bRef.mu_contact);
            const double nReb = std::max(bInc.rebound_n, bRef.rebound_n);
            const double mEff = (bInc.mass * bRef.mass) / (bInc.mass + bRef.mass);
            const double cCritSlot = 0.5 * 2.0 * std::sqrt(knFace * mEff);

            for (int mp = 0; mp < nMan; ++mp) {
                const double px = manPts[mp][0];
                const double py = manPts[mp][1];
                const double delta = manPen[mp] - crushOffset;
                if (delta <= 0.0) continue;
                const uint64_t key = packSlotKey(inc, manIds[mp], ref, refEdge);
                touchedSlots.insert(key);

                ContactSlotState scratchSlot;
                ContactSlotState* slotPtr = nullptr;
                if (commit) {
                    slotPtr = &slots[key];
                } else {
                    auto it = slots.find(key);
                    if (it != slots.end()) scratchSlot = it->second;
                    slotPtr = &scratchSlot;
                }

                const double rix = px - cix, riy = py - ciy;
                const double rrx = px - crx, rry = py - cry;
                const double vRelX = (vix - wi * riy) - (vrx - wr * rry);
                const double vRelY = (viy + wi * rix) - (vry + wr * rrx);
                const double deltaDot = -(vRelX * nx + vRelY * ny);

                const double fn = evalNormalHyst(delta, deltaDot, kn, nReb, cCritSlot, *slotPtr, commit);
                if (fn <= 0.0) continue;
                ++nActive;

                const double vt = vRelX * tx + vRelY * ty;
                const double ftTrial = slotPtr->ft_prev - ks * (vt * dt);
                const double ftCap = mu * fn;
                const double ft = (std::fabs(ftTrial) <= ftCap) ? ftTrial : std::copysign(ftCap, ftTrial);
                if (commit) slotPtr->ft_prev = ft;

                const double fwx = fn * nx + ft * tx;
                const double fwy = fn * ny + ft * ty;

                fConOut[3 * inc + 0] += fwx;
                fConOut[3 * inc + 1] += fwy;
                fConOut[3 * inc + 2] += rix * fwy - riy * fwx;

                fConOut[3 * ref + 0] -= fwx;
                fConOut[3 * ref + 1] -= fwy;
                fConOut[3 * ref + 2] -= rrx * fwy - rry * fwx;
            }
        }

        if (commit) {
            for (auto it = slots.begin(); it != slots.end(); ) {
                if (!touchedSlots.count(it->first)) {
                    it = slots.erase(it);
                } else {
                    ++it;
                }
            }
            for (auto it = justSeparatedPairs.begin(); it != justSeparatedPairs.end(); ) {
                if (!activeOverlapPairs.count(*it)) {
                    it = justSeparatedPairs.erase(it);
                } else {
                    ++it;
                }
            }
            for (auto it = pairCrushOffset.begin(); it != pairCrushOffset.end(); ) {
                if (!activeOverlapPairs.count(it->first)) {
                    it = pairCrushOffset.erase(it);
                } else {
                    ++it;
                }
            }
        }

        return nActive;
    }
};

}  // namespace LadrunoAEMContact2DKernel

#endif  // LadrunoAEMContact2DKernel_h
