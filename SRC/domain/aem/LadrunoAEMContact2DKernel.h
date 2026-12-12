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
//   - Narrow phase: Corner-to-Ground (ELS §6.2.3) + convex Corner-to-Edge (2D ELS §6.2.1)
//   - Normal law: ELS §6.4 / Walton-Braun bilinear hysteretic unloading (r = 1/sqrt(n))
//   - Tangential law: Coulomb stick-slip with persistent per-slot friction history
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

    // Returns false if block count (> 0xFFFFE) or any polygon vertex count (> 255)
    // exceeds packSlotKey bit packing limits.
    bool configure(const std::vector<BlockProxy2D>& blocks, const ContactParams2D& p)
    {
        params = p;
        slots.clear();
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

    void reset() { slots.clear(); }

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
                                  double mEff, ContactSlotState& slot, bool doCommit) -> double {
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
                double cCrit = 2.0 * std::sqrt(kn * mEff);
                fn = fnEl + params.viscRatio * cCrit * deltaDot;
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

                    double fn = evalNormalHyst(delta, deltaDot, kn, nReb, b.mass, *slotPtr, commit);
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

        std::unordered_set<uint64_t> candPairs;
        for (const auto& kv : grid) {
            const std::vector<int>& cell = kv.second;
            const size_t m = cell.size();
            if (m < 2) continue;
            for (size_t aIdx = 0; aIdx < m; ++aIdx) {
                int ia = cell[aIdx];
                for (size_t bIdx = aIdx + 1; bIdx < m; ++bIdx) {
                    int ib = cell[bIdx];
                    uint64_t pkey = packPairKey(ia, ib);
                    if (bondedPairs.count(pkey) || candPairs.count(pkey)) continue;
                    if (aabbs[4 * ia + 2] >= aabbs[4 * ib + 0] &&
                        aabbs[4 * ib + 2] >= aabbs[4 * ia + 0] &&
                        aabbs[4 * ia + 3] >= aabbs[4 * ib + 1] &&
                        aabbs[4 * ib + 3] >= aabbs[4 * ia + 1]) {
                        candPairs.insert(pkey);
                    }
                }
            }
        }

        // --- 3. Narrow phase: convex Corner-of-src vs Edges-of-dst ---
        for (uint64_t pkey : candPairs) {
            int ia = static_cast<int>(pkey >> 32);
            int ib = static_cast<int>(pkey & 0xFFFFFFFFULL);
            const int dirs[2][2] = {{ia, ib}, {ib, ia}};

            for (int d = 0; d < 2; ++d) {
                int src = dirs[d][0];
                int dst = dirs[d][1];
                const BlockProxy2D& bSrc = blocks[static_cast<size_t>(src)];
                const BlockProxy2D& bDst = blocks[static_cast<size_t>(dst)];
                const std::vector<double>& vs = vertsAll[static_cast<size_t>(src)];
                const std::vector<double>& vd = vertsAll[static_cast<size_t>(dst)];
                const int nvs = static_cast<int>(vs.size() / 2);
                const int nvd = static_cast<int>(vd.size() / 2);

                // Outward unit normals of dst CCW edges
                double enx[16], eny[16];  // stack fast path for polygons <= 16 verts
                std::vector<double> enxDyn, enyDyn;
                double* pEnx = enx;
                double* pEny = eny;
                if (nvd > 16) {
                    enxDyn.resize(static_cast<size_t>(nvd));
                    enyDyn.resize(static_cast<size_t>(nvd));
                    pEnx = enxDyn.data();
                    pEny = enyDyn.data();
                }
                for (int e = 0; e < nvd; ++e) {
                    int en = (e + 1) % nvd;
                    double dx = vd[2 * en] - vd[2 * e];
                    double dy = vd[2 * en + 1] - vd[2 * e + 1];
                    double el = std::hypot(dx, dy);
                    if (el < 1.0e-12) el = 1.0e-12;
                    pEnx[e] = dy / el;
                    pEny[e] = -dx / el;
                }

                const double csx = bSrc.centroid0[0] + q[3 * src + 0];
                const double csy = bSrc.centroid0[1] + q[3 * src + 1];
                const double cdx = bDst.centroid0[0] + q[3 * dst + 0];
                const double cdy = bDst.centroid0[1] + q[3 * dst + 1];

                const double vsx = v[3 * src + 0], vsy = v[3 * src + 1], ws = v[3 * src + 2];
                const double vdx = v[3 * dst + 0], vdy = v[3 * dst + 1], wd = v[3 * dst + 2];

                const double Emin = std::min(bSrc.E_contact, bDst.E_contact);
                const double Gmin = std::min(bSrc.G_contact, bDst.G_contact);
                const double Tmin = std::min(bSrc.thickness, bDst.thickness);
                const double kn = Emin * params.nf * Tmin;
                const double ks = Gmin * params.sf * Tmin;
                const double mu = std::min(bSrc.mu_contact, bDst.mu_contact);
                const double nReb = std::max(bSrc.rebound_n, bDst.rebound_n);
                const double mEff = (bSrc.mass * bDst.mass) / (bSrc.mass + bDst.mass);

                for (int k = 0; k < nvs; ++k) {
                    double px = vs[2 * k];
                    double py = vs[2 * k + 1];

                    bool inside = true;
                    int bestEdge = -1;
                    double maxSd = -1.0e300;
                    for (int e = 0; e < nvd; ++e) {
                        double sd = (px - vd[2 * e]) * pEnx[e] + (py - vd[2 * e + 1]) * pEny[e];
                        if (sd >= 0.0) {
                            inside = false;
                            break;
                        }
                        if (sd > maxSd) {
                            maxSd = sd;
                            bestEdge = e;
                        }
                    }
                    if (!inside || bestEdge < 0) continue;

                    double delta = -maxSd;
                    double nx = pEnx[bestEdge];
                    double ny = pEny[bestEdge];
                    double tx = -ny;
                    double ty = nx;

                    uint64_t key = packSlotKey(src, k, dst, bestEdge);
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

                    double rsx = px - csx, rsy = py - csy;
                    double rdx = px - cdx, rdy = py - cdy;
                    double vRelX = (vsx - ws * rsy) - (vdx - wd * rdy);
                    double vRelY = (vsy + ws * rsx) - (vdy + wd * rdx);
                    double deltaDot = -(vRelX * nx + vRelY * ny);

                    double fn = evalNormalHyst(delta, deltaDot, kn, nReb, mEff, *slotPtr, commit);
                    if (fn <= 0.0) continue;
                    ++nActive;

                    double vt = vRelX * tx + vRelY * ty;
                    double ftTrial = slotPtr->ft_prev - ks * (vt * dt);
                    double ftCap = mu * fn;
                    double ft = (std::fabs(ftTrial) <= ftCap) ? ftTrial : std::copysign(ftCap, ftTrial);
                    if (commit) slotPtr->ft_prev = ft;

                    double fwx = fn * nx + ft * tx;
                    double fwy = fn * ny + ft * ty;

                    fConOut[3 * src + 0] += fwx;
                    fConOut[3 * src + 1] += fwy;
                    fConOut[3 * src + 2] += rsx * fwy - rsy * fwx;

                    fConOut[3 * dst + 0] -= fwx;
                    fConOut[3 * dst + 1] -= fwy;
                    fConOut[3 * dst + 2] -= rdx * fwy - rdy * fwx;
                }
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
        }

        return nActive;
    }
};

}  // namespace LadrunoAEMContact2DKernel

#endif  // LadrunoAEMContact2DKernel_h
