// WP-270 (D-MORTAR, dual-number program #1174): LadrunoMortarKernel templated on the scalar,
// linearizePair by dual numbers, and the consistent normal-contact tangent pairNormalTangent.
//
// Build (the pytest wrapper tests/test_ladruno_mortar_dual_cpp.py does this):
//   g++ -O2 -std=c++17 -ffp-contract=off -I SRC/domain/contact -I SRC/material/nD
//       tests/ladruno_mortar_dual_check.cpp -o lmd.exe  [-static on Windows]
//
// Legs (one line per item on stdout; the wrapper parses them):
//   BITS   integratePair / facetNormal (T = double) == the VERBATIM pre-WP code (namespace
//          old_mk below, origin/ladruno abdcf1026 :83-518) bit for bit, 2400 random pairs:
//          tri3/quad4/tri6/quad8 in every combination, rule orders 2/4/6, warped, flipped,
//          invalid-midside (-2), disjoint (-1).
//   PROJ   projectFullT<double> == LP::projectFull bit for bit (the transcription cannot drift).
//   DVAL   value(integratePairT<Dual>) == integratePair<double> bit for bit (same states).
//   LIN    linearizePair's dD, dM, dg, darea, dn, dxi_s, dxi_m, dn_gp, dgN vs a 4th-order
//          central FD of the double quantities, on the oracle states.
//   ORACLE pairNormalTangent (dual) vs a 4th-order central FD of the pair's normal residual
//          (the LadrunoContactFE.cpp C2.2 force, mirrored below) at the frozen λ / active set;
//          GRAM = the shipped penalty-Gram tangent's distance from it (what it drops).
//   MUT    break-the-gate: the tangent without dn / without p·dD,p·dM / without da, and the Gram
//          itself, vs the same FD: each must miss.
//   KINK   states ON a clip-topology event: the dual vs the forward and backward one-sided FD,
//          and the one-sided jump; KJUMP the residual jump across an event (non-affine pair).
//
// -DMORTAR_DUMP_ONLY builds only the DUMP leg against whatever LadrunoMortarKernel.h comes
// first on the include path, so the pre-WP header (git show origin/ladruno:<path> into a dir
// passed as the first -I) and this one print the same %a lines: `diff` them.

#include <cstdio>
#include <cstring>
#include <cmath>
#include <cstdlib>
#include "LadrunoMortarKernel.h"

#ifndef MORTAR_DUMP_ONLY
// ===================================================================================
// The pre-WP kernel, VERBATIM (generated: sed -n 83,518p of the origin/ladruno abdcf1026
// header, namespace renamed). Do not edit: it is the BITS reference.
// ===================================================================================
namespace old_mk {   // VERBATIM: origin/ladruno abdcf1026 SRC/domain/contact/LadrunoMortarKernel.h:83-518

namespace LP = LadrunoContactProjection;   // shipped projection (projectFull, shape, ...)

// limits: a facet has ≤8 nodes (serendipity, ADR-78) but its CORNER polygon has ≤4; the
// clip runs on corner polygons, so a convex tri/quad ∩ tri/quad clip still has ≤8
// vertices and ≤8 fan sub-triangles; the GP rule has ≤12 points per sub-triangle
// (degree-6 Dunavant for quadratic pairs, ADR-78 D4).
static const int MAXN  = 8;    // max facet nodes (serendipity quad8)
static const int MAXV  = 8;    // max clip-polygon vertices
static const int MAXGP = 12;   // max Gauss points per sub-triangle

// corner count of a facet: tri3/quad4 are all corners; tri6/quad8 are corners-first.
inline int ncorner(int nps) { return (nps <= 4) ? nps : nps / 2; }

// ------------------------------------------------------------------ result of one pair
struct PairResult {
    int    status;     // 0 accumulated, -1 empty/degenerate overlap (skip),
                       // -2 INVALID quadratic facet geometry (caller must hard-error)
    int    ngp;        // number of Gauss points integrated (0 ⇒ no contribution)
    double area;       // ∫ dΓ over the overlap (slave-surface measure)
    double gapL1;      // ∫ |g_N| dΓ over the overlap (the ADR-78 sign-free gap guard)
    double D[MAXN][MAXN]; // slave–slave mortar  D_IJ   (rows/cols = slave nodes)
    double M[MAXN][MAXN]; // slave–master mortar M_IK   (rows = slave, cols = master nodes)
    double g[MAXN];    // weighted gap g̃_I           (one per slave node)
};

// =============================================================== small 2D helpers
inline double signedArea2(const double P[][2], int n) {
    double a = 0.0;
    for (int i = 0; i < n; i++) { int j = (i + 1) % n; a += P[i][0]*P[j][1] - P[j][0]*P[i][1]; }
    return 0.5 * a;
}

// reverse the winding of an n-vertex polygon in place (to enforce CCW).
inline void reverse2(double P[][2], int n) {
    for (int i = 0, j = n - 1; i < j; i++, j--) {
        double tx = P[i][0], ty = P[i][1];
        P[i][0] = P[j][0]; P[i][1] = P[j][1];
        P[j][0] = tx;      P[j][1] = ty;
    }
}
inline void ensureCCW(double P[][2], int n) { if (signedArea2(P, n) < 0.0) reverse2(P, n); }

// convexity test for a CCW polygon: every consecutive turn must be a (weak) left turn.
// The mortar path REQUIRES convex projected facets — Sutherland-Hodgman needs a convex
// CLIP polygon, and a non-convex SUBJECT would be silently integrated over its convex
// hull (wrong area) / truncate the clip buffer (diverging from the oracle). A flat,
// convex tri/quad facet always projects to a convex polygon; a concave/bow-tie or
// strongly-warped facet does not ⇒ the caller REFUSES the pair (gate, ADR-41 C1 review).
inline bool isConvex2(const double P[][2], int n, double tol = 1e-12) {
    if (n < 3) return false;
    double scale = 0.0;                          // edge-length scale for a relative tol
    for (int i = 0; i < n; i++) {
        int j = (i + 1) % n;
        double ex = P[j][0]-P[i][0], ey = P[j][1]-P[i][1];
        double e = std::sqrt(ex*ex + ey*ey);
        if (e > scale) scale = e;
    }
    if (scale < 1e-300) return false;
    for (int i = 0; i < n; i++) {
        int j = (i + 1) % n, k = (i + 2) % n;
        double ax = P[j][0]-P[i][0], ay = P[j][1]-P[i][1];
        double bx = P[k][0]-P[j][0], by = P[k][1]-P[j][1];
        if (ax*by - ay*bx < -tol * scale * scale) return false;   // a right turn ⇒ concave
    }
    return true;
}

// intersection of segment S->E with the infinite line A->B (Sutherland-Hodgman edge).
inline void iline(const double S[2], const double E[2], const double A[2],
                  const double B[2], double out[2]) {
    double d1x = E[0]-S[0], d1y = E[1]-S[1];
    double d2x = B[0]-A[0], d2y = B[1]-A[1];
    double den = d1x*d2y - d1y*d2x;
    if (std::fabs(den) < 1e-300) { out[0] = S[0]; out[1] = S[1]; return; }
    double t = ((A[0]-S[0])*d2y - (A[1]-S[1])*d2x) / den;
    out[0] = S[0] + t*d1x;  out[1] = S[1] + t*d1y;
}

// Sutherland-Hodgman: subject ∩ clip, both CCW, CLIP CONVEX (tri/quad ⇒ convex). Writes
// the (convex) intersection into out[][2], returns its vertex count (≤ ns+nc, ≤ MAXV).
inline int clipPolygon(const double subj[][2], int ns, const double clip[][2], int nc,
                       double out[][2]) {
    double buf[2][MAXV + 4][2];
    int cur = 0, n = ns;
    for (int i = 0; i < ns; i++) { buf[cur][i][0] = subj[i][0]; buf[cur][i][1] = subj[i][1]; }
    for (int e = 0; e < nc; e++) {
        const double *A = clip[e];
        const double *B = clip[(e + 1) % nc];
        double ex = B[0]-A[0], ey = B[1]-A[1];
        int nxt = 1 - cur, m = 0;
        if (n == 0) { cur = nxt; break; }
        const double *S = buf[cur][n - 1];
        double sS = ex*(S[1]-A[1]) - ey*(S[0]-A[0]);   // >0 ⇒ inside (left of A->B)
        for (int i = 0; i < n && m < MAXV + 3; i++) {
            const double *E = buf[cur][i];
            double sE = ex*(E[1]-A[1]) - ey*(E[0]-A[0]);
            if (sE >= 0.0) {
                if (sS < 0.0) { iline(S, E, A, B, buf[nxt][m]); m++; }
                buf[nxt][m][0] = E[0]; buf[nxt][m][1] = E[1]; m++;
            } else if (sS >= 0.0) {
                iline(S, E, A, B, buf[nxt][m]); m++;
            }
            S = E; sS = sE;
        }
        cur = nxt; n = m;
    }
    if (n > MAXV) n = MAXV;
    for (int i = 0; i < n; i++) { out[i][0] = buf[cur][i][0]; out[i][1] = buf[cur][i][1]; }
    return n;
}

// merge near-coincident consecutive vertices; returns the surviving count.
inline int dedupe(double P[][2], int n, double tol = 1e-12) {
    double tmp[MAXV][2]; int m = 0;
    for (int i = 0; i < n; i++) {
        int j = (i + 1) % n;
        double dx = P[i][0]-P[j][0], dy = P[i][1]-P[j][1];
        if (std::sqrt(dx*dx + dy*dy) > tol) { tmp[m][0] = P[i][0]; tmp[m][1] = P[i][1]; m++; }
    }
    for (int i = 0; i < m; i++) { P[i][0] = tmp[i][0]; P[i][1] = tmp[i][1]; }
    return m;
}

// =============================================================== facet geometry
// unit normal of a (flat) facet, oriented so n·refDir > 0. quad: cross of the diagonals.
inline bool facetNormal(int nps, const double X[4][3], const double refDir[3], double n[3]) {
    double a[3], b[3], raw[3];
    if (nps == 3) {
        for (int d = 0; d < 3; d++) { a[d] = X[1][d]-X[0][d]; b[d] = X[2][d]-X[0][d]; }
    } else {
        for (int d = 0; d < 3; d++) { a[d] = X[2][d]-X[0][d]; b[d] = X[3][d]-X[1][d]; }
    }
    LP::cross3(a, b, raw);
    double j = LP::norm3(raw);
    if (j < 1e-300) return false;
    for (int d = 0; d < 3; d++) n[d] = raw[d] / j;
    if (LP::dot3(n, refDir) < 0.0) for (int d = 0; d < 3; d++) n[d] = -n[d];
    return true;
}

// auxiliary plane from the MASTER facet: origin x0=centroid, normal n0, orthonormal axes.
inline bool auxPlane(int nps, const double X[4][3], const double refDir[3],
                     double x0[3], double n0[3], double e1[3], double e2[3]) {
    for (int d = 0; d < 3; d++) {
        x0[d] = 0.0;
        for (int i = 0; i < nps; i++) x0[d] += X[i][d];
        x0[d] /= nps;
    }
    if (!facetNormal(nps, X, refDir, n0)) return false;
    double t[3];
    for (int d = 0; d < 3; d++) t[d] = X[1][d] - X[0][d];
    double tn = LP::dot3(t, n0);
    for (int d = 0; d < 3; d++) e1[d] = t[d] - tn * n0[d];
    double e1n = LP::norm3(e1);
    if (e1n < 1e-300) return false;
    for (int d = 0; d < 3; d++) e1[d] /= e1n;
    LP::cross3(n0, e1, e2);
    return true;
}

inline void to2d(const double X[3], const double x0[3], const double e1[3],
                 const double e2[3], double uv[2]) {
    double d[3] = { X[0]-x0[0], X[1]-x0[1], X[2]-x0[2] };
    uv[0] = LP::dot3(d, e1);  uv[1] = LP::dot3(d, e2);
}

// recover ξ_s s.t. Σ N_I(ξ_s)·UV_I = q  (UV = slave nodes in aux 2D). tri-3: affine;
// quad: bounded inverse-bilinear Newton (same pattern as LadrunoContactProjection).
// Returns TRUE on convergence (residual < tolR / non-degenerate affine map); FALSE lets
// the caller SKIP that GP instead of integrating a wrong root (ADR-41 C1 review). With
// the convex-facet guard in integratePair this cannot fail in C1, but the de-risk flag
// mirrors LadrunoContactProjection::project — no silent last-iterate.
inline bool inverseIsomap2D(int nps, const double UV[4][2], const double q[2],
                            double &xi, double &eta, double tolR = 1e-13, int maxIt = 20) {
    if (nps == 3) {
        double a00 = UV[1][0]-UV[0][0], a01 = UV[2][0]-UV[0][0];
        double a10 = UV[1][1]-UV[0][1], a11 = UV[2][1]-UV[0][1];
        double det = a00*a11 - a01*a10;
        double scale = std::sqrt((a00*a00+a10*a10)*(a01*a01+a11*a11));
        if (std::fabs(det) < 1e-14 * (scale + 1e-300)) { xi = eta = 0.0; return false; }
        double rx = q[0]-UV[0][0], ry = q[1]-UV[0][1];
        xi  = ( a11*rx - a01*ry) / det;
        eta = (-a10*rx + a00*ry) / det;
        return true;
    }
    xi = 0.0; eta = 0.0;
    double N[4], dNxi[4], dNeta[4];
    bool conv = false;
    for (int it = 0; it < maxIt; it++) {
        LP::shape(4, xi, eta, N, dNxi, dNeta);
        double rx = -q[0], ry = -q[1], j00 = 0, j01 = 0, j10 = 0, j11 = 0;
        for (int i = 0; i < 4; i++) {
            rx += N[i]*UV[i][0];  ry += N[i]*UV[i][1];
            j00 += dNxi[i]*UV[i][0];  j01 += dNeta[i]*UV[i][0];
            j10 += dNxi[i]*UV[i][1];  j11 += dNeta[i]*UV[i][1];
        }
        if (std::sqrt(rx*rx + ry*ry) < tolR) { conv = true; break; }
        double det = j00*j11 - j01*j10;
        if (std::fabs(det) < 1e-300) break;
        double dxi  = ( j11*rx - j01*ry) / det;
        double deta = (-j10*rx + j00*ry) / det;
        xi  -= dxi;
        eta -= deta;
        // contact-review fix (2026-07, the PR-1 project() pattern): the absolute tolR
        // (1e-13) operates on a LENGTH-unit residual (aux-plane UV ~ facet size h) whose
        // noise floor is ~eps·h — for facet edges ≳2000 length units it was UNREACHABLE,
        // the caller silently SKIPped the GP, and mortar contact / `-mortar` ties quietly
        // lost most of their integration (378/400 GPs dead at h=5e4). The parametric step
        // is scale-free (parent coords are O(1)); step-converged returns the identical
        // (ξ,η) as residual-converged one iteration later for the affine-dominated maps
        // the convex-facet guard admits.
        if (std::fabs(dxi) + std::fabs(deta) < 1e-10) { conv = true; break; }
    }
    return conv;
}

// =============================================================== full (serendipity) basis
// ADR-78: evaluate the FULL facet basis at parent (ξ,η) — tri3/quad4 delegate to LP::shape
// (byte-identical values on the linear path); tri6/quad8 are the standard serendipity
// functions, corners-first. N must hold MAXN entries. Derivatives are NOT provided — all
// geometry (tangents/normals/isomaps) runs on the corner polygon by design (ADR-78 D1).
inline void shapeFull(int nps, double xi, double eta, double N[MAXN]) {
    if (nps <= 4) {
        double dNxi[4], dNeta[4];
        LP::shape(nps, xi, eta, N, dNxi, dNeta);
        for (int i = nps; i < MAXN; i++) N[i] = 0.0;
        return;
    }
    if (nps == 8) {
        const double xs[4] = {-1.0, 1.0, 1.0, -1.0};
        const double es[4] = {-1.0, -1.0, 1.0, 1.0};
        for (int i = 0; i < 4; i++)
            N[i] = 0.25 * (1 + xi*xs[i]) * (1 + eta*es[i]) * (xi*xs[i] + eta*es[i] - 1);
        N[4] = 0.5 * (1 - xi*xi) * (1 - eta);    // mid 0-1
        N[5] = 0.5 * (1 + xi) * (1 - eta*eta);   // mid 1-2
        N[6] = 0.5 * (1 - xi*xi) * (1 + eta);    // mid 2-3
        N[7] = 0.5 * (1 - xi) * (1 - eta*eta);   // mid 3-0
        return;
    }
    // tri6: area coords λ0=1-ξ-η, λ1=ξ, λ2=η; corners λ(2λ-1), mids 4λaλb.
    double l0 = 1 - xi - eta, l1 = xi, l2 = eta;
    N[0] = l0 * (2*l0 - 1);  N[1] = l1 * (2*l1 - 1);  N[2] = l2 * (2*l2 - 1);
    N[3] = 4*l0*l1;          N[4] = 4*l1*l2;          N[5] = 4*l2*l0;
    N[6] = 0.0;              N[7] = 0.0;
}

// ADR-78 D1 guard: a quadratic facet is admissible ONLY when every midside node sits at
// its edge midpoint (3D distance ≤ tol · max corner-edge length — this catches a midside
// lifted off its straight edge, i.e. a genuinely curved EDGE). It deliberately does NOT
// check corner coplanarity: the serendipity map reduces identically to the corner
// (bilinear) map for midpoint midsides EVEN WITH warped corners (adversarial review
// 2026-08-04, verified numerically to ~1e-15 over random non-planar corner sets), so a
// warped quad8 degrades exactly like the shipped warped quad4 — the documented ~0.7%
// constant-J area bias (ADR-41 C1 scope note), no new wrongness. Linear facets are
// trivially valid. A violation must surface as status -2 (hard error at the caller),
// never a silent skip.
inline bool validQuadraticFacet(int nps, const double X[MAXN][3], double tol = 1e-6) {
    int npc = ncorner(nps);
    if (npc == nps) return true;
    double scale = 0.0;
    for (int a = 0; a < npc; a++) {
        int b = (a + 1) % npc;
        double e[3] = { X[b][0]-X[a][0], X[b][1]-X[a][1], X[b][2]-X[a][2] };
        double L = LP::norm3(e);
        if (L > scale) scale = L;
    }
    if (scale < 1e-300) return false;
    for (int k = 0; k < npc; k++) {                     // midside k lies on edge (k, k+1)
        int a = k, b = (k + 1) % npc;
        double d[3] = { X[npc+k][0] - 0.5*(X[a][0]+X[b][0]),
                        X[npc+k][1] - 0.5*(X[a][1]+X[b][1]),
                        X[npc+k][2] - 0.5*(X[a][2]+X[b][2]) };
        if (LP::norm3(d) > tol * scale) return false;
    }
    return true;
}

// barycentric triangle Gauss rule, weights SUM TO 1 (area applied separately). order<=2
// ⇒ 3-pt (degree 2); order<=4 ⇒ the 6-pt degree-4 rule; else the 12-pt degree-6
// Dunavant rule (ADR-78 D4 — serendipity N·φ products reach degree 6). Returns the count.
inline int triQuadrature(int order, double bary[MAXGP][3], double w[MAXGP]) {
    if (order <= 2) {
        const double b[3][3] = {{2./3,1./6,1./6},{1./6,2./3,1./6},{1./6,1./6,2./3}};
        for (int i = 0; i < 3; i++) { for (int k = 0; k < 3; k++) bary[i][k] = b[i][k]; w[i] = 1./3; }
        return 3;
    }
    if (order <= 4) {
        const double a1 = 0.445948490915965, b1 = 0.108103018168070, w1 = 0.223381589678011;
        const double a2 = 0.091576213509771, b2 = 0.816847572980459, w2 = 0.109951743655322;
        const double b[6][3] = {{b1,a1,a1},{a1,b1,a1},{a1,a1,b1},{b2,a2,a2},{a2,b2,a2},{a2,a2,b2}};
        const double ww[6]   = {w1,w1,w1,w2,w2,w2};
        for (int i = 0; i < 6; i++) { for (int k = 0; k < 3; k++) bary[i][k] = b[i][k]; w[i] = ww[i]; }
        return 6;
    }
    // Dunavant degree-6, 12 points, weights sum to 1 (oracle-verified exact to p+q≤6).
    const double p1 = 0.501426509658179, q1 = 0.249286745170910, w1 = 0.116786275726379;
    const double p2 = 0.873821971016996, q2 = 0.063089014491502, w2 = 0.050844906370207;
    const double p3 = 0.053145049844817, q3 = 0.310352451033784;
    const double r3 = 1.0 - p3 - q3,     w3 = 0.082851075618374;
    const double b[12][3] = {
        {p1,q1,q1},{q1,p1,q1},{q1,q1,p1},
        {p2,q2,q2},{q2,p2,q2},{q2,q2,p2},
        {p3,q3,r3},{p3,r3,q3},{q3,p3,r3},{q3,r3,p3},{r3,p3,q3},{r3,q3,p3}};
    const double ww[12] = {w1,w1,w1,w2,w2,w2,w3,w3,w3,w3,w3,w3};
    for (int i = 0; i < 12; i++) { for (int k = 0; k < 3; k++) bary[i][k] = b[i][k]; w[i] = ww[i]; }
    return 12;
}

// =============================================================== the mortar pair
// Integrate ONE slave/master facet pair (the ADR-39 broad phase supplies the pairing).
// Accumulates D, M, g̃, area, gapL1 into `out` (zeroed here). Returns 0 if a contribution
// was added, -1 if the overlap is empty / a sliver / degenerate (caller simply skips it),
// -2 if a QUADRATIC facet violates the midside-at-midpoint guard (ADR-78 D1 — the caller
// MUST hard-error with a named message; silently skipping -2 would drop the bond).
//
// ADR-78: quadratic (tri6/quad8, corners-first) facets are admitted; all geometry below
// runs on the CORNER polygon (counts ncs/ncm) and only the basis evaluation (shapeFull)
// sees the full node set — exact in scope because the guard pins midsides to midpoints.
inline int integratePair(int nps_s, const double Xs[MAXN][3],
                         int nps_m, const double Xm[MAXN][3],
                         const double refDir[3], PairResult &out, int order = 2) {
    out.status = -1; out.ngp = 0; out.area = 0.0; out.gapL1 = 0.0;
    for (int i = 0; i < MAXN; i++) { out.g[i] = 0.0;
        for (int j = 0; j < MAXN; j++) { out.D[i][j] = 0.0; out.M[i][j] = 0.0; } }

    if (!validQuadraticFacet(nps_s, Xs) || !validQuadraticFacet(nps_m, Xm)) {
        out.status = -2;
        return -2;                                      // invalid quadratic geometry
    }
    const int ncs = ncorner(nps_s), ncm = ncorner(nps_m);

    double x0[3], n0[3], e1[3], e2[3], n_s[3];
    if (!auxPlane(ncm, Xm, refDir, x0, n0, e1, e2)) return -1;
    if (!facetNormal(ncs, Xs, refDir, n_s)) return -1;
    double cos_t = std::fabs(LP::dot3(n_s, n0));
    if (cos_t < 1e-12) return -1;                       // slave ⟂ aux plane: ill-posed

    // slave CORNERS in aux 2D — NODE order (for the GP back-map) and a CCW copy (clip subj)
    double UVs[4][2], subj[4][2], clip[4][2];
    for (int i = 0; i < ncs; i++) { to2d(Xs[i], x0, e1, e2, UVs[i]);
        subj[i][0] = UVs[i][0]; subj[i][1] = UVs[i][1]; }
    for (int i = 0; i < ncm; i++) to2d(Xm[i], x0, e1, e2, clip[i]);
    ensureCCW(subj, ncs);
    ensureCCW(clip, ncm);
    // C1 scope = flat, CONVEX facets (corner polygons). A concave/bow-tie or strongly-
    // warped facet projects to a non-convex polygon ⇒ Sutherland-Hodgman would silently
    // integrate the slave over its convex hull and truncate the clip buffer (diverging
    // from the oracle). REFUSE the pair rather than return a wrong area (ADR-41 C1 review).
    if (!isConvex2(subj, ncs) || !isConvex2(clip, ncm)) return -1;

    double poly[MAXV][2];
    int np = clipPolygon(subj, ncs, clip, ncm, poly);
    np = dedupe(poly, np);
    if (np < 3) return -1;

    double A_s = std::fabs(signedArea2(subj, ncs));
    double A_m = std::fabs(signedArea2(clip, ncm));
    double A_min = (A_s < A_m) ? A_s : A_m;
    double A_poly = std::fabs(signedArea2(poly, np));
    if (A_poly < 1e-12 * A_min) return -1;              // sliver guard

    double cen[2] = {0.0, 0.0};
    for (int i = 0; i < np; i++) { cen[0] += poly[i][0]; cen[1] += poly[i][1]; }
    cen[0] /= np; cen[1] /= np;

    double bary[MAXGP][3], w[MAXGP];
    int ngpr = triQuadrature(order, bary, w);

    // fan from the centroid → sub-triangles; Gauss each
    for (int s = 0; s < np; s++) {
        const double *V1 = poly[s];
        const double *V2 = poly[(s + 1) % np];
        double triP[3][2] = { {cen[0],cen[1]}, {V1[0],V1[1]}, {V2[0],V2[1]} };
        double A_aux = std::fabs(signedArea2(triP, 3));
        if (A_aux < 1e-12 * A_min) continue;
        double A_phys = A_aux / cos_t;                  // aux-plane area → slave-surface area
        for (int gp = 0; gp < ngpr; gp++) {
            double q[2] = {
                bary[gp][0]*triP[0][0] + bary[gp][1]*triP[1][0] + bary[gp][2]*triP[2][0],
                bary[gp][0]*triP[0][1] + bary[gp][1]*triP[1][1] + bary[gp][2]*triP[2][1] };
            double xi_s, eta_s;
            if (!inverseIsomap2D(ncs, UVs, q, xi_s, eta_s)) continue;    // back-map failed
            double Ns[MAXN];
            shapeFull(nps_s, xi_s, eta_s, Ns);          // full slave basis at the mapped GP
            double x_s[3] = {0,0,0};
            for (int i = 0; i < nps_s; i++) for (int d = 0; d < 3; d++) x_s[d] += Ns[i]*Xs[i][d];

            LP::Projection p;
            int st = LP::projectFull(ncm, Xm, x_s, refDir, p);
            if (st < 0) continue;                        // no valid projection: skip GP
            // master basis at the projection: linear masters use p.phi verbatim (the
            // shipped path, byte-identical); quadratic masters evaluate the serendipity
            // basis at the SAME corner-map (ξ,η) — exact under the midside guard.
            double phi[MAXN];
            if (nps_m <= 4) { for (int k = 0; k < 4; k++) phi[k] = p.phi[k]; }
            else            shapeFull(nps_m, p.xi, p.eta, phi);
            double x_m[3] = {0,0,0};
            for (int k = 0; k < nps_m; k++) for (int d = 0; d < 3; d++) x_m[d] += phi[k]*Xm[k][d];
            double dx[3] = { x_s[0]-x_m[0], x_s[1]-x_m[1], x_s[2]-x_m[2] };
            double gN = LP::dot3(p.n, dx);

            double wJ = w[gp] * A_phys;
            out.area += wJ;
            out.gapL1 += wJ * std::fabs(gN);
            for (int i = 0; i < nps_s; i++) {
                out.g[i] += wJ * Ns[i] * gN;
                for (int j = 0; j < nps_s; j++) out.D[i][j] += wJ * Ns[i] * Ns[j];
                for (int k = 0; k < nps_m; k++) out.M[i][k] += wJ * Ns[i] * phi[k];
            }
            out.ngp++;
        }
    }
    out.status = (out.ngp > 0) ? 0 : -1;
    return out.status;
}

// =============================================================== linearization (C2)
// STUB — the ALM tangent K_c needs ∂{D,M,g̃}/∂(nodal coords) and ∂{n,ξ}. ADR-41 C1 is
// geometry + the patch test only; C2 assembles K_c and consumes these derivatives (the
// oracle FD-checks them — proto_c1_mortar.py T7). Left unimplemented on purpose so C1
// stays purely additive; do NOT wire a half-derivative here (the staleness trap).
struct PairLinearization {
    // dD[i][j][a][d], dM[i][k][a][d], dn[d][a][e], dxi[a][e]: derivatives w.r.t. the
    // a-th node's d-th coordinate. Sizes settle in C2; placeholder flag for now.
    int implemented;   // 0 = not yet (C2)
};
inline int linearizePair(int /*nps_s*/, const double /*Xs*/[4][3],
                         int /*nps_m*/, const double /*Xm*/[4][3],
                         const double /*refDir*/[3], PairLinearization &lin) {
    lin.implemented = 0;
    return -1;          // ADR-41 C2
}

} // namespace old_mk
#endif

namespace MK = LadrunoMortarKernel;
namespace LPj = LadrunoContactProjection;

// ------------------------------------------------------------------ deterministic random
struct Rng {
    unsigned long long s;
    explicit Rng(unsigned long long seed) : s(seed) {}
    double u() {                                   // uniform [0,1)
        s = s * 6364136223846793005ULL + 1442695040888963407ULL;
        return (double)(s >> 11) * (1.0 / 9007199254740992.0);
    }
    double r(double a, double b) { return a + (b - a) * u(); }
    int i(int n) { return (int)(u() * n) % n; }
};

static void rotMat(const double ax[3], double ang, double R[3][3]) {
    double n = std::sqrt(ax[0]*ax[0] + ax[1]*ax[1] + ax[2]*ax[2]);
    double k[3] = { ax[0]/n, ax[1]/n, ax[2]/n };
    double c = std::cos(ang), s = std::sin(ang), v = 1.0 - c;
    R[0][0] = c + k[0]*k[0]*v;      R[0][1] = k[0]*k[1]*v - k[2]*s; R[0][2] = k[0]*k[2]*v + k[1]*s;
    R[1][0] = k[1]*k[0]*v + k[2]*s; R[1][1] = c + k[1]*k[1]*v;      R[1][2] = k[1]*k[2]*v - k[0]*s;
    R[2][0] = k[2]*k[0]*v - k[1]*s; R[2][1] = k[2]*k[1]*v + k[0]*s; R[2][2] = c + k[2]*k[2]*v;
}
static void apply(const double R[3][3], const double t[3], double x[3]) {
    double y[3];
    for (int i = 0; i < 3; i++) y[i] = R[i][0]*x[0] + R[i][1]*x[1] + R[i][2]*x[2] + t[i];
    for (int i = 0; i < 3; i++) x[i] = y[i];
}

// a random facet in the z=0 plane: convex tri / quad corners, midsides (6/8) at the edge midpoints.
static void randFacet(Rng &g, int nps, double X[MK::MAXN][3], double size, double jit) {
    int nc = MK::ncorner(nps);
    for (int a = 0; a < MK::MAXN; a++) X[a][0] = X[a][1] = X[a][2] = 0.0;
    if (nc == 4) {
        const double c[4][2] = {{-0.5,-0.5},{0.5,-0.5},{0.5,0.5},{-0.5,0.5}};
        for (int a = 0; a < 4; a++) { X[a][0] = size*(c[a][0] + g.r(-jit, jit));
                                      X[a][1] = size*(c[a][1] + g.r(-jit, jit)); }
    } else {
        const double c[3][2] = {{-0.5,-0.4},{0.55,-0.45},{0.0,0.6}};
        for (int a = 0; a < 3; a++) { X[a][0] = size*(c[a][0] + g.r(-jit, jit));
                                      X[a][1] = size*(c[a][1] + g.r(-jit, jit)); }
    }
    for (int k = 0; k < nps - nc; k++) {
        int a = k, b = (k + 1) % nc;
        for (int d = 0; d < 3; d++) X[nc + k][d] = 0.5 * (X[a][d] + X[b][d]);
    }
}

// one random pair (the DUMP/BITS/DVAL population). Returns the GP order.
static int randPair(Rng &g, int &ns, int &nm, double Xs[MK::MAXN][3], double Xm[MK::MAXN][3],
                    double ref[3]) {
    const int kinds[4] = {3, 4, 6, 8};
    ns = kinds[g.i(4)]; nm = kinds[g.i(4)];
    randFacet(g, nm, Xm, 1.0, 0.12);
    randFacet(g, ns, Xs, g.r(0.5, 1.4), 0.12);
    // slave: in-plane spin, offset, tilt, gap
    double Rz[3][3], zax[3] = {0, 0, 1}, t0[3] = {g.r(-0.7, 0.7), g.r(-0.7, 0.7), g.r(-0.05, 0.05)};
    rotMat(zax, g.r(0.0, 6.28), Rz);
    double tax[3] = {g.r(-1, 1), g.r(-1, 1), 0.0}, Rt[3][3], z0[3] = {0, 0, 0};
    if (std::fabs(tax[0]) + std::fabs(tax[1]) < 1e-3) tax[0] = 1.0;
    rotMat(tax, g.r(-0.35, 0.35), Rt);
    for (int a = 0; a < ns; a++) { apply(Rz, z0, Xs[a]); apply(Rt, t0, Xs[a]); }
    if (g.u() < 0.25) {                            // warp one corner off the plane
        int nc = MK::ncorner(nm);
        Xm[g.i(nc)][2] += g.r(-0.08, 0.08);
    }
    if ((ns == 6 || ns == 8) && g.u() < 0.08) Xs[ns - 1][2] += 0.05;   // invalid midside ⇒ -2
    if (g.u() < 0.05) for (int a = 0; a < ns; a++) Xs[a][0] += 3.0;      // disjoint ⇒ -1
    // global rigid motion; refDir = the motion of +z (sometimes flipped / perturbed)
    double ax[3] = {g.r(-1, 1), g.r(-1, 1), g.r(-1, 1)}, R[3][3];
    if (std::fabs(ax[0]) + std::fabs(ax[1]) + std::fabs(ax[2]) < 1e-3) ax[2] = 1.0;
    rotMat(ax, g.r(0.0, 6.28), R);
    double tr[3] = {g.r(-5, 5), g.r(-5, 5), g.r(-5, 5)};
    for (int a = 0; a < ns; a++) apply(R, tr, Xs[a]);
    for (int a = 0; a < nm; a++) apply(R, tr, Xm[a]);
    double rz[3] = {g.r(-0.2, 0.2), g.r(-0.2, 0.2), 1.0}, o[3] = {0, 0, 0};
    apply(R, o, rz);
    double sg = (g.u() < 0.3) ? -1.0 : 1.0;
    for (int d = 0; d < 3; d++) ref[d] = sg * rz[d];
    const int ords[3] = {2, 4, 6};
    return ords[g.i(3)];
}

[[maybe_unused]] static void dumpPair(int idx, int ns, int nm, const double Xs[MK::MAXN][3],
                     const double Xm[MK::MAXN][3], const double ref[3], int order) {
    MK::PairResult pr;
    int st = MK::integratePair(ns, Xs, nm, Xm, ref, pr, order);
    std::printf("DUMP %d %d %d %d %d %d %a %a", idx, ns, nm, order, st, pr.ngp, pr.area, pr.gapL1);
    for (int i = 0; i < MK::MAXN; i++) {
        std::printf(" %a", pr.g[i]);
        for (int j = 0; j < MK::MAXN; j++) std::printf(" %a %a", pr.D[i][j], pr.M[i][j]);
    }
    double n[3] = {0, 0, 0};
    bool ok = MK::facetNormal(MK::ncorner(nm), Xm, ref, n);
    std::printf(" %d %a %a %a\n", ok ? 1 : 0, n[0], n[1], n[2]);
}

#ifdef MORTAR_DUMP_ONLY
int main() {
    Rng g(270);
    for (int k = 0; k < 2400; k++) {
        int ns, nm; double Xs[MK::MAXN][3], Xm[MK::MAXN][3], ref[3];
        int order = randPair(g, ns, nm, Xs, Xm, ref);
        dumpPair(k, ns, nm, Xs, Xm, ref, order);
    }
    return 0;
}
#else

typedef MK::detail::DualC DualC;

static bool sameBits(double a, double b) { return std::memcmp(&a, &b, sizeof(double)) == 0; }

static bool samePair(const MK::PairResult &a, const old_mk::PairResult &b) {
    if (a.status != b.status || a.ngp != b.ngp) return false;
    if (!sameBits(a.area, b.area) || !sameBits(a.gapL1, b.gapL1)) return false;
    for (int i = 0; i < MK::MAXN; i++) {
        if (!sameBits(a.g[i], b.g[i])) return false;
        for (int j = 0; j < MK::MAXN; j++)
            if (!sameBits(a.D[i][j], b.D[i][j]) || !sameBits(a.M[i][j], b.M[i][j])) return false;
    }
    return true;
}

// ------------------------------------------------------------------ BITS / DVAL / PROJ
static void legBits() {
    Rng g(270);
    int nBits = 0, okBits = 0, nVal = 0, okVal = 0, hist[3] = {0, 0, 0};
    for (int k = 0; k < 2400; k++) {
        int ns, nm; double Xs[MK::MAXN][3], Xm[MK::MAXN][3], ref[3];
        int order = randPair(g, ns, nm, Xs, Xm, ref);
        MK::PairResult a; old_mk::PairResult b;
        int sa = MK::integratePair(ns, Xs, nm, Xm, ref, a, order);
        int sb = old_mk::integratePair(ns, Xs, nm, Xm, ref, b, order);
        double na[3] = {0, 0, 0}, nb[3] = {0, 0, 0};
        bool fa = MK::facetNormal(MK::ncorner(nm), Xm, ref, na);
        bool fb = old_mk::facetNormal(MK::ncorner(nm), Xm, ref, nb);
        bool ok = (sa == sb) && samePair(a, b) && fa == fb;
        for (int d = 0; d < 3; d++) ok = ok && sameBits(na[d], nb[d]);
        nBits++; okBits += ok ? 1 : 0;
        hist[sa == 0 ? 0 : (sa == -1 ? 1 : 2)]++;
        // DVAL: the dual run's value part (one chunk; the seeds do not change any value)
        DualC XsD[MK::MAXN][3], XmD[MK::MAXN][3];
        MK::detail::seedPair(ns, Xs, nm, Xm, 0, XsD, XmD);
        static MK::PairResultT<DualC> r;
        int sd = MK::integratePairT<DualC>(ns, XsD, nm, XmD, ref, r, order, 0);
        bool okv = (sd == sa) && r.ngp == a.ngp && sameBits(r.area.v, a.area) &&
                   sameBits(r.gapL1.v, a.gapL1);
        for (int i = 0; i < MK::MAXN; i++) {
            okv = okv && sameBits(r.g[i].v, a.g[i]);
            for (int j = 0; j < MK::MAXN; j++)
                okv = okv && sameBits(r.D[i][j].v, a.D[i][j]) && sameBits(r.M[i][j].v, a.M[i][j]);
        }
        nVal++; okVal += okv ? 1 : 0;
        if (!ok)  std::printf("BITSFAIL %d %d %d %d\n", k, ns, nm, order);
        if (!okv) std::printf("DVALFAIL %d %d %d %d\n", k, ns, nm, order);
    }
    std::printf("BITS %d %d status0 %d status-1 %d status-2 %d\n", nBits, okBits, hist[0], hist[1], hist[2]);
    std::printf("DVAL %d %d\n", nVal, okVal);
    // PROJ: random facets (warped quads too) and random points, in and out of bounds
    int nP = 0, okP = 0, nOut = 0, nFail = 0;
    for (int k = 0; k < 4000; k++) {
        int nps = (g.u() < 0.5) ? 3 : 4;
        double X[MK::MAXN][3];
        randFacet(g, nps, X, g.r(0.2, 3.0), 0.15);
        if (nps == 4 && g.u() < 0.5) X[g.i(4)][2] += g.r(-0.3, 0.3);
        double xs[3] = {g.r(-1.2, 1.2), g.r(-1.2, 1.2), g.r(-0.5, 0.5)};
        double ref[3] = {g.r(-0.3, 0.3), g.r(-0.3, 0.3), (g.u() < 0.5) ? 1.0 : -1.0};
        LPj::Projection p;
        int s1 = LPj::projectFull(nps, X, xs, ref, p);
        MK::ProjectionT<double> q;
        int s2 = MK::projectFullT<double>(nps, X, xs, ref, q);
        bool ok = (s1 == s2) && (p.status == q.status);
        if (ok && s1 >= 0) {
            ok = sameBits(p.xi, q.xi) && sameBits(p.eta, q.eta);
            for (int d = 0; d < 3; d++) ok = ok && sameBits(p.n[d], q.n[d]);
            for (int i = 0; i < 4; i++) ok = ok && sameBits(p.phi[i], q.phi[i]);
        }
        nP++; okP += ok ? 1 : 0; nOut += (s1 == 1); nFail += (s1 < 0);
    }
    std::printf("PROJ %d %d out %d fail %d\n", nP, okP, nOut, nFail);
}

// ------------------------------------------------------------------ the oracle states
struct Case {
    char name[32];
    int ns, nm;
    double Xs[MK::MAXN][3], Xm[MK::MAXN][3];
    double ref[3];
    double lam[4];        // frozen ALM multipliers λ_I
    double epsN;
    int law;              // 0 the shipped clamp, 1 the ADR-159 smoothed onset (band S = epsN·g0)
    double g0;
};

static void initCase(Case &c, const char *nm, int ns, int nmn) {
    std::memset(&c, 0, sizeof(c));
    std::snprintf(c.name, sizeof(c.name), "%s", nm);
    c.ns = ns; c.nm = nmn; c.ref[2] = 1.0; c.epsN = 1.0e3; c.law = 0; c.g0 = 0.0;
}

// rigid-rotate a whole case (positions and refDir) — every oracle state is non axis-aligned.
static void rotateCase(Case &c, const double ax[3], double ang, const double t[3]) {
    double R[3][3], o[3] = {0, 0, 0};
    rotMat(ax, ang, R);
    for (int a = 0; a < c.ns; a++) apply(R, t, c.Xs[a]);
    for (int a = 0; a < c.nm; a++) apply(R, t, c.Xm[a]);
    apply(R, o, c.ref);
}

static void setQuad(double X[MK::MAXN][3], const double P[4][3]) {
    for (int a = 0; a < 4; a++) for (int d = 0; d < 3; d++) X[a][d] = P[a][d];
}
static void setTri(double X[MK::MAXN][3], const double P[3][3]) {
    for (int a = 0; a < 3; a++) for (int d = 0; d < 3; d++) X[a][d] = P[a][d];
}
// tilt a facet about the x-axis through its centroid by `ang` and lower it by dz
static void tiltLower(double X[MK::MAXN][3], int n, double ang, double dz, double spin) {
    double c[3] = {0, 0, 0};
    for (int a = 0; a < n; a++) for (int d = 0; d < 3; d++) c[d] += X[a][d] / n;
    double Rz[3][3], Rx[3][3], z[3] = {0, 0, 1}, x[3] = {1, 0.3, 0}, o[3] = {0, 0, 0};
    rotMat(z, spin, Rz); rotMat(x, ang, Rx);
    for (int a = 0; a < n; a++) {
        double y[3] = { X[a][0]-c[0], X[a][1]-c[1], X[a][2]-c[2] };
        apply(Rz, o, y); apply(Rx, o, y);
        for (int d = 0; d < 3; d++) X[a][d] = c[d] + y[d];
        X[a][2] -= dz;
    }
}

static int buildCases(Case *cs, bool kinks) {
    int n = 0;
    const double ax1[3] = {0.3, -0.8, 0.5}, ax2[3] = {-0.6, 0.2, 0.7}, ax3[3] = {0.9, 0.4, -0.2};
    const double t1[3] = {1.2, -0.4, 2.0}, t2[3] = {-3.0, 0.5, 0.25}, t3[3] = {0.1, 0.2, -1.0};
    if (!kinks) {
        {   // a trapezoid slave quad (non-affine map), inclined 6°, spun, partial overlap, penalty
            Case &c = cs[n++]; initCase(c, "inclined_quad", 4, 4);
            const double M[4][3] = {{0,0,0},{1,0,0},{1,1,0},{0,1,0}};
            const double S[4][3] = {{0.22,0.15,0},{1.18,0.08,0},{1.05,0.93,0},{0.31,0.88,0}};
            setQuad(c.Xm, M); setQuad(c.Xs, S);
            tiltLower(c.Xs, 4, 0.105, 0.004, 0.21);
            rotateCase(c, ax1, 0.7, t1);
        }
        {   // a tri slave on a distorted master quad
            Case &c = cs[n++]; initCase(c, "inclined_tri_quad", 3, 4);
            const double M[4][3] = {{0,0,0},{1.1,-0.05,0},{0.95,1.02,0},{-0.07,0.9,0}};
            const double S[3][3] = {{0.18,0.12,0},{1.21,0.33,0},{0.41,1.17,0}};
            setQuad(c.Xm, M); setTri(c.Xs, S);
            tiltLower(c.Xs, 3, -0.14, 0.003, 0.4);
            rotateCase(c, ax2, 1.9, t2);
        }
        {   // curved: facets of two cylinders (axis y) of radii 1.0 / 1.003, non-matching
            // angular subdivisions — planar quads, mutually inclined (the faceted-curve pair)
            Case &c = cs[n++]; initCase(c, "curved_cyl_quad", 4, 4);
            double Rm = 1.0, Rs = 0.997, a0 = 0.10, a1 = 0.42, b0 = 0.23, b1 = 0.61;
            const double M[4][3] = {{Rm*std::sin(a0),0.0,Rm*std::cos(a0)},{Rm*std::sin(a1),0.0,Rm*std::cos(a1)},
                                    {Rm*std::sin(a1),0.8,Rm*std::cos(a1)},{Rm*std::sin(a0),0.8,Rm*std::cos(a0)}};
            const double S[4][3] = {{Rs*std::sin(b0),0.13,Rs*std::cos(b0)},{Rs*std::sin(b1),0.13,Rs*std::cos(b1)},
                                    {Rs*std::sin(b1),1.02,Rs*std::cos(b1)},{Rs*std::sin(b0),1.02,Rs*std::cos(b0)}};
            setQuad(c.Xm, M); setQuad(c.Xs, S);
            c.ref[0] = std::sin(0.3); c.ref[1] = 0.0; c.ref[2] = std::cos(0.3);  // outward of the master
            rotateCase(c, ax3, 0.5, t3);
        }
        {   // curved: a sphere-cap tri slave over a cylinder quad master (doubly curved vs curved)
            Case &c = cs[n++]; initCase(c, "curved_sphere_tri", 3, 4);
            double Rm = 1.0, Rs = 0.996;
            const double M[4][3] = {{Rm*std::sin(-0.15),-0.3,Rm*std::cos(-0.15)},{Rm*std::sin(0.35),-0.3,Rm*std::cos(0.35)},
                                    {Rm*std::sin(0.35),0.4,Rm*std::cos(0.35)},{Rm*std::sin(-0.15),0.4,Rm*std::cos(-0.15)}};
            setQuad(c.Xm, M);
            const double th[3] = {-0.05, 0.30, 0.12}, ph[3] = {-0.20, -0.12, 0.28};
            for (int a = 0; a < 3; a++) {
                c.Xs[a][0] = Rs * std::sin(th[a]) * std::cos(ph[a]);
                c.Xs[a][1] = Rs * std::sin(ph[a]);
                c.Xs[a][2] = Rs * std::cos(th[a]) * std::cos(ph[a]);
            }
            c.ref[0] = std::sin(0.1); c.ref[2] = std::cos(0.1);
            rotateCase(c, ax1, -1.1, t2);
        }
        {   // a square slave half off the master corner: the clip mixes both facets' vertices
            Case &c = cs[n++]; initCase(c, "partial_quad_quad", 4, 4);
            const double M[4][3] = {{0,0,0},{1,0,0},{1,1,0},{0,1,0}};
            const double S[4][3] = {{0.55,0.38,0},{1.52,0.41,0},{1.49,1.37,0},{0.57,1.33,0}};
            setQuad(c.Xm, M); setQuad(c.Xs, S);
            tiltLower(c.Xs, 4, 0.05, 0.002, 0.07);
            rotateCase(c, ax2, 0.3, t1);
        }
        {   // tri on tri, partial
            Case &c = cs[n++]; initCase(c, "partial_tri_tri", 3, 3);
            const double M[3][3] = {{0,0,0},{1.2,0.1,0},{0.3,1.1,0}};
            const double S[3][3] = {{0.5,-0.2,0},{1.3,0.7,0},{-0.1,0.6,0}};
            setTri(c.Xm, M); setTri(c.Xs, S);
            tiltLower(c.Xs, 3, 0.09, 0.003, 0.0);
            rotateCase(c, ax3, 2.4, t2);
        }
        {   // ALM: the multipliers carry the pressure, the gap is tiny ⇒ the geometric terms
            // (∝ p) dominate what the Gram drops
            Case &c = cs[n++]; initCase(c, "alm_inclined_quad", 4, 4);
            Case &b = cs[0];
            std::memcpy(c.Xs, b.Xs, sizeof(c.Xs)); std::memcpy(c.Xm, b.Xm, sizeof(c.Xm));
            std::memcpy(c.ref, b.ref, sizeof(c.ref));
            for (int I = 0; I < 4; I++) c.lam[I] = -30.0 - 7.0 * I;
        }
        {   // mixed active set: two nodes pulled open by a positive multiplier
            Case &c = cs[n++]; initCase(c, "mixed_active_quad", 4, 4);
            Case &b = cs[4];
            std::memcpy(c.Xs, b.Xs, sizeof(c.Xs)); std::memcpy(c.Xm, b.Xm, sizeof(c.Xm));
            std::memcpy(c.ref, b.ref, sizeof(c.ref));
            c.lam[0] = -20.0; c.lam[1] = +50.0; c.lam[2] = -5.0; c.lam[3] = +50.0;
        }
        {   // the ADR-159 smoothed onset, inside the band (c = P'(x) in (0,1))
            Case &c = cs[n++]; initCase(c, "smooth_law_quad", 4, 4);
            Case &b = cs[0];
            std::memcpy(c.Xs, b.Xs, sizeof(c.Xs)); std::memcpy(c.Xm, b.Xm, sizeof(c.Xm));
            std::memcpy(c.ref, b.ref, sizeof(c.ref));
            c.law = 1; c.g0 = 0.02;
        }
        {   // a warped (non-planar) master quad: reported separately (WARP), see the header
            Case &c = cs[n++]; initCase(c, "warped_master_quad", 4, 4);
            const double M[4][3] = {{0,0,0},{1,0,0.03},{1,1,-0.02},{0,1,0.04}};
            const double S[4][3] = {{0.2,0.15,0},{1.15,0.12,0},{1.05,0.9,0},{0.3,0.95,0}};
            setQuad(c.Xm, M); setQuad(c.Xs, S);
            tiltLower(c.Xs, 4, 0.04, 0.006, 0.1);
            rotateCase(c, ax1, 0.9, t3);
        }
    } else {
        {   // a slave corner EXACTLY on a master edge line (x = 1): vertex birth/death
            Case &c = cs[n++]; initCase(c, "kink_vertex_on_edge", 3, 3);
            const double M[3][3] = {{0,0,0},{1,0,0},{0,1,0}};
            const double S[3][3] = {{0.2,0.1,-0.002},{0.5,0.5,-0.002},{0.1,0.6,-0.002}};
            setTri(c.Xm, M); setTri(c.Xs, S);   // S[1] on the hypotenuse x + y = 1
        }
        {   // matched coincident footprint: slave and master edges coincide (every edge is a kink)
            Case &c = cs[n++]; initCase(c, "kink_matched_quad", 4, 4);
            const double M[4][3] = {{0,0,0},{1,0,0},{1,1,0},{0,1,0}};
            const double S[4][3] = {{0,0,-0.002},{1,0,-0.002},{1,1,-0.002},{0,1,-0.002}};
            setQuad(c.Xm, M); setQuad(c.Xs, S);
        }
    }
    return n;
}

// ------------------------------------------------------------------ the FE residual, mirrored
// LadrunoContactFE.cpp (C2.2, getResidual mode == MORTAR): a_I = Σ_J D_IJ; pr = λ_I + εN·g̃_I/a_I;
// p_I = pr if pr < 0 else 0 (the KKT clamp; act[] freezes the branch at the base state), or
// p_I = −P(−pr) under -smoothN; R^s_K = −(D·p)_K n, R^m_L = +(Mᵀ·p)_L n, n = facetNormal(master).
static void smoothLaw(double pr, double S, double &P, double &dP) {
    double x = -pr;
    if (x <= -S) { P = 0.0; dP = 0.0; return; }
    if (x >= S)  { P = x;   dP = 1.0; return; }
    double t = (x + S) / (2.0 * S);
    P = (x + S) * (x + S) / (4.0 * S);
    dP = t;
}

static int residual(const Case &c, const double Xs[MK::MAXN][3], const double Xm[MK::MAXN][3],
                    const int act[4], double R[24], double p[4] = 0, double cc[4] = 0) {
    MK::PairResult pr;
    for (int i = 0; i < 24; i++) R[i] = 0.0;
    if (MK::integratePair(c.ns, Xs, c.nm, Xm, c.ref, pr) != 0) return -1;
    double n[3];
    if (!MK::facetNormal(c.nm, Xm, c.ref, n)) return -1;
    double pp[4] = {0, 0, 0, 0}, ci[4] = {0, 0, 0, 0};
    for (int I = 0; I < c.ns; I++) {
        double a = 0.0;
        for (int J = 0; J < c.ns; J++) a += pr.D[I][J];
        if (a <= 1e-300) continue;
        double prI = c.lam[I] + c.epsN * (pr.g[I] / a);
        if (c.law == 1) {
            double P, dP; smoothLaw(prI, c.epsN * c.g0, P, dP);
            pp[I] = -P; ci[I] = dP;
        } else {
            bool on = (act != 0) ? (act[I] != 0) : (prI < 0.0);
            pp[I] = on ? prI : 0.0; ci[I] = on ? 1.0 : 0.0;
        }
    }
    for (int K = 0; K < c.ns; K++) {
        double Dp = 0.0;
        for (int I = 0; I < c.ns; I++) Dp += pr.D[K][I] * pp[I];
        for (int d = 0; d < 3; d++) R[3 * K + d] = -Dp * n[d];
    }
    for (int L = 0; L < c.nm; L++) {
        double Mp = 0.0;
        for (int I = 0; I < c.ns; I++) Mp += pr.M[I][L] * pp[I];
        for (int d = 0; d < 3; d++) R[3 * (c.ns + L) + d] = Mp * n[d];
    }
    if (p != 0)  for (int I = 0; I < 4; I++) p[I] = pp[I];
    if (cc != 0) for (int I = 0; I < 4; I++) cc[I] = ci[I];
    return 0;
}

// perturb direction k = 3a+e by h
static void perturb(const Case &c, int k, double h, double Xs[MK::MAXN][3], double Xm[MK::MAXN][3]) {
    std::memcpy(Xs, c.Xs, sizeof(double) * MK::MAXN * 3);
    std::memcpy(Xm, c.Xm, sizeof(double) * MK::MAXN * 3);
    int a = k / 3, e = k % 3;
    if (a < c.ns) Xs[a][e] += h; else Xm[a - c.ns][e] += h;
}

// K_fd = −∂R/∂x by 4th-order central differences (sided = +1/−1: 2nd-order one-sided)
static void fdTangent(const Case &c, const int act[4], double h, int sided, double K[24][24]) {
    int nd = 3 * (c.ns + c.nm);
    for (int i = 0; i < 24; i++) for (int j = 0; j < 24; j++) K[i][j] = 0.0;
    double Xs[MK::MAXN][3], Xm[MK::MAXN][3], R0[24], Rp[24], Rm[24], Rp2[24], Rm2[24];
    residual(c, c.Xs, c.Xm, act, R0);
    for (int k = 0; k < nd; k++) {
        if (sided == 0) {
            perturb(c, k,  h, Xs, Xm);     residual(c, Xs, Xm, act, Rp);
            perturb(c, k, -h, Xs, Xm);     residual(c, Xs, Xm, act, Rm);
            perturb(c, k,  2 * h, Xs, Xm); residual(c, Xs, Xm, act, Rp2);
            perturb(c, k, -2 * h, Xs, Xm); residual(c, Xs, Xm, act, Rm2);
            for (int i = 0; i < nd; i++)
                K[i][k] = -(8.0 * (Rp[i] - Rm[i]) - (Rp2[i] - Rm2[i])) / (12.0 * h);
        } else {
            double s = (double)sided;
            perturb(c, k, s * h, Xs, Xm);     residual(c, Xs, Xm, act, Rp);
            perturb(c, k, s * 2 * h, Xs, Xm); residual(c, Xs, Xm, act, Rp2);
            for (int i = 0; i < nd; i++)
                K[i][k] = -s * (-3.0 * R0[i] + 4.0 * Rp[i] - Rp2[i]) / (2.0 * h);
        }
    }
}

static double maxAbs(const double K[24][24], int nd) {
    double m = 0.0;
    for (int i = 0; i < nd; i++) for (int j = 0; j < nd; j++) m = std::fmax(m, std::fabs(K[i][j]));
    return m;
}
static double relErr(const double A[24][24], const double B[24][24], int nd) {
    double m = 0.0;
    for (int i = 0; i < nd; i++) for (int j = 0; j < nd; j++) m = std::fmax(m, std::fabs(A[i][j] - B[i][j]));
    return m / std::fmax(maxAbs(B, nd), 1e-300);
}
static double asym(const double K[24][24], int nd) {
    double m = 0.0;
    for (int i = 0; i < nd; i++) for (int j = 0; j < nd; j++) m = std::fmax(m, std::fabs(K[i][j] - K[j][i]));
    return m / std::fmax(maxAbs(K, nd), 1e-300);
}

// the shipped penalty Gram (LadrunoContactFE::addMortarTang C2.2): εN·B̃ᵀ diag(c/a) B̃ ⊗ n⊗n
static void gramTangent(const Case &c, const double cc[4], double K[24][24]) {
    MK::PairResult pr;
    MK::integratePair(c.ns, c.Xs, c.nm, c.Xm, c.ref, pr);
    double n[3]; MK::facetNormal(c.nm, c.Xm, c.ref, n);
    for (int i = 0; i < 24; i++) for (int j = 0; j < 24; j++) K[i][j] = 0.0;
    double W[4] = {0, 0, 0, 0};
    for (int I = 0; I < c.ns; I++) {
        double a = 0.0;
        for (int J = 0; J < c.ns; J++) a += pr.D[I][J];
        if (a > 1e-300) W[I] = cc[I] / a;
    }
    int nN = c.ns + c.nm;
    for (int A = 0; A < nN; A++)
        for (int B = 0; B < nN; B++) {
            double Ks = 0.0;
            for (int I = 0; I < c.ns; I++) {
                double bIA = (A < c.ns) ? pr.D[I][A] : -pr.M[I][A - c.ns];
                double bIB = (B < c.ns) ? pr.D[I][B] : -pr.M[I][B - c.ns];
                Ks += bIA * W[I] * bIB;
            }
            Ks *= c.epsN;
            for (int dA = 0; dA < 3; dA++)
                for (int dB = 0; dB < 3; dB++) K[3 * A + dA][3 * B + dB] += Ks * n[dA] * n[dB];
        }
}

// the clip-topology distance (aux 2D): min |distance| of a corner to the other facet's edge
// lines — the oracle keeps it ≫ 2h so the FD stencil never crosses a kink.
static double kinkDistance(const Case &c) {
    double x0[3], n0[3], e1[3], e2[3] = {0, 0, 0};
    int ncs = MK::ncorner(c.ns), ncm = MK::ncorner(c.nm);
    MK::auxPlane(ncm, c.Xm, c.ref, x0, n0, e1, e2);
    double us[4][2], um[4][2];
    for (int i = 0; i < ncs; i++) MK::to2d(c.Xs[i], x0, e1, e2, us[i]);
    for (int i = 0; i < ncm; i++) MK::to2d(c.Xm[i], x0, e1, e2, um[i]);
    double best = 1e300;
    for (int pass = 0; pass < 2; pass++) {
        const double (*P)[2] = pass ? um : us; int np = pass ? ncm : ncs;
        const double (*E)[2] = pass ? us : um; int ne = pass ? ncs : ncm;
        for (int i = 0; i < np; i++)
            for (int e = 0; e < ne; e++) {
                const double *A = E[e], *B = E[(e + 1) % ne];
                double ex = B[0]-A[0], ey = B[1]-A[1], L = std::sqrt(ex*ex + ey*ey);
                double dd = std::fabs(ex*(P[i][1]-A[1]) - ey*(P[i][0]-A[0])) / L;
                best = std::fmin(best, dd);
            }
    }
    return best;
}


// ------------------------------------------------------------------ LIN: linearizePair vs FD
static MK::PairLinearization gLin;
static MK::GPTrace<double> gTr[5];

struct LinVals {
    int st, ngp; double D[MK::MAXN][MK::MAXN], M[MK::MAXN][MK::MAXN], g[MK::MAXN], area, n[3];
    double xiS[MK::MAXGPPAIR][2], xiM[MK::MAXGPPAIR][2], gpN[MK::MAXGPPAIR][3], gN[MK::MAXGPPAIR];
};
static void linVals(const Case &c, const double Xs[MK::MAXN][3], const double Xm[MK::MAXN][3],
                    LinVals &v, MK::GPTrace<double> &tr) {
    MK::PairResult pr;
    v.st = MK::integratePairT<double>(c.ns, Xs, c.nm, Xm, c.ref, pr, 2, &tr);
    v.ngp = pr.ngp; v.area = pr.area;
    std::memcpy(v.D, pr.D, sizeof(v.D)); std::memcpy(v.M, pr.M, sizeof(v.M));
    std::memcpy(v.g, pr.g, sizeof(v.g));
    MK::facetNormal(MK::ncorner(c.nm), Xm, c.ref, v.n);
    for (int t = 0; t < tr.n; t++) {
        for (int e = 0; e < 2; e++) { v.xiS[t][e] = tr.xiS[t][e]; v.xiM[t][e] = tr.xiM[t][e]; }
        for (int e = 0; e < 3; e++) v.gpN[t][e] = tr.nrm[t][e];
        v.gN[t] = tr.gN[t];
    }
}

// fd2: a 2nd-order central FD (h small) instead of the 4th-order one; the quadratic-facet case
// needs it, because a 4th-order step large enough to beat round-off moves a midside node off its
// edge midpoint and the ADR-78 guard returns -2.
static void legLin(const Case &c, double h, bool fd2 = false) {
    MK::linearizePair(c.ns, c.Xs, c.nm, c.Xm, c.ref, gLin);
    static LinVals vp, vm, vp2, vm2;
    double e[9] = {0}, s[9] = {0};    // max |dual − fd|, max |fd| per group
    bool topo = true;
    int nd = gLin.ndir;
    for (int k = 0; k < nd; k++) {
        double Xs[MK::MAXN][3], Xm[MK::MAXN][3];
        perturb(c, k,  h, Xs, Xm);     linVals(c, Xs, Xm, vp,  gTr[1]);
        perturb(c, k, -h, Xs, Xm);     linVals(c, Xs, Xm, vm,  gTr[2]);
        if (!fd2) {
            perturb(c, k,  2 * h, Xs, Xm); linVals(c, Xs, Xm, vp2, gTr[3]);
            perturb(c, k, -2 * h, Xs, Xm); linVals(c, Xs, Xm, vm2, gTr[4]);
        } else { vp2 = vp; vm2 = vm; }
        topo = topo && vp.ngp == gLin.ngp && vm.ngp == gLin.ngp && vp2.ngp == gLin.ngp && vm2.ngp == gLin.ngp
                    && vp.st == 0 && vm.st == 0;
#define FD4(f) (fd2 ? (vp.f - vm.f) / (2.0 * h) : (8.0 * (vp.f - vm.f) - (vp2.f - vm2.f)) / (12.0 * h))
#define ACC(gi, dual, f) { double fd = FD4(f); e[gi] = std::fmax(e[gi], std::fabs((dual) - fd)); \
                           s[gi] = std::fmax(s[gi], std::fabs(fd)); }
        for (int i = 0; i < c.ns; i++) {
            ACC(2, gLin.dg[i][k], g[i]);
            for (int j = 0; j < c.ns; j++) ACC(0, gLin.dD[i][j][k], D[i][j]);
            for (int j = 0; j < c.nm; j++) ACC(1, gLin.dM[i][j][k], M[i][j]);
        }
        ACC(3, gLin.dArea[k], area);
        for (int d = 0; d < 3; d++) ACC(4, gLin.dn[d][k], n[d]);
        for (int t = 0; t < gLin.ngp; t++) {
            for (int q = 0; q < 2; q++) { ACC(5, gLin.dXiS[t][q][k], xiS[t][q]);
                                          ACC(6, gLin.dXiM[t][q][k], xiM[t][q]); }
            for (int d = 0; d < 3; d++) ACC(7, gLin.dGpN[t][d][k], gpN[t][d]);
            ACC(8, gLin.dGN[t][k], gN[t]);
        }
#undef ACC
#undef FD4
    }
    std::printf("LIN %s ngp %d topo %d chunks %d", c.name, gLin.ngp, topo ? 1 : 0,
                (gLin.ndir + MK::LIN_CHUNK - 1) / MK::LIN_CHUNK);
    const char *nm[9] = {"dD", "dM", "dg", "dA", "dn", "dxiS", "dxiM", "dnGP", "dgN"};
    // D, M, g, area, gN: relative to the group's largest FD entry. The parent coordinates and
    // the unit normals are O(1): their error is absolute (a GP whose ξ_s is constant — the clip is
    // the whole slave facet — has an all-zero derivative that a relative measure would make noise).
    for (int i = 0; i < 9; i++)
        std::printf(" %s %.3e", nm[i], e[i] / std::fmax(s[i], (i >= 4 && i <= 7) ? 1.0 : 1e-300));
    std::printf("\n");
}

// ------------------------------------------------------------------ ORACLE / MUT
static void legOracle(const Case &c, double h, bool warped) {
    int nd = 3 * (c.ns + c.nm);
    double R0[24], p[4], cc[4];
    int act[4] = {0, 0, 0, 0};
    residual(c, c.Xs, c.Xm, 0, R0, p, cc);
    for (int I = 0; I < 4; I++) act[I] = (cc[I] != 0.0) ? 1 : 0;
    double Kd[24][24], Kfd[24][24], Kg[24][24], Km[24][24];
    double Xs4[4][3], Xm4[4][3];
    for (int a = 0; a < 4; a++) for (int d = 0; d < 3; d++) { Xs4[a][d] = c.Xs[a][d]; Xm4[a][d] = c.Xm[a][d]; }
    int st = MK::pairNormalTangent(c.ns, Xs4, c.nm, Xm4, c.ref, p, cc, c.epsN, Kd);
    fdTangent(c, act, h, 0, Kfd);
    gramTangent(c, cc, Kg);
    double pmax = 0.0; int nact = 0;
    for (int I = 0; I < c.ns; I++) { pmax = std::fmax(pmax, std::fabs(p[I])); nact += act[I]; }
    std::printf("%s %s st %d nact %d pmax %.3e kinkdist %.3e err %.3e gram_drop %.3e gram_err %.3e asym %.3e\n",
                warped ? "WARP" : "ORACLE", c.name, st, nact, pmax, kinkDistance(c),
                relErr(Kd, Kfd, nd), relErr(Kg, Kd, nd), relErr(Kg, Kfd, nd), asym(Kd, nd));
    if (warped) return;
    const int drops[3] = {MK::DROP_DN, MK::DROP_DDM, MK::DROP_DA};
    const char *dn[3] = {"no_dn", "no_dDdM", "no_da"};
    for (int m = 0; m < 3; m++) {
        MK::pairNormalTangent(c.ns, Xs4, c.nm, Xm4, c.ref, p, cc, c.epsN, Km, 2, drops[m]);
        std::printf("MUT %s %s %.3e\n", c.name, dn[m], relErr(Km, Kfd, nd));
    }
    std::printf("MUT %s gram %.3e\n", c.name, relErr(Kg, Kfd, nd));
}

// ------------------------------------------------------------------ KINK / KJUMP
static void legKink(const Case &c) {
    int nd = 3 * (c.ns + c.nm);
    double R0[24], p[4], cc[4];
    int act[4] = {0, 0, 0, 0};
    residual(c, c.Xs, c.Xm, 0, R0, p, cc);
    for (int I = 0; I < 4; I++) act[I] = (cc[I] != 0.0) ? 1 : 0;
    double Kd[24][24], Kf[24][24], Kb[24][24];
    double Xs4[4][3], Xm4[4][3];
    for (int a = 0; a < 4; a++) for (int d = 0; d < 3; d++) { Xs4[a][d] = c.Xs[a][d]; Xm4[a][d] = c.Xm[a][d]; }
    MK::pairNormalTangent(c.ns, Xs4, c.nm, Xm4, c.ref, p, cc, c.epsN, Kd);
    fdTangent(c, act, 1e-6, +1, Kf);
    fdTangent(c, act, 1e-6, -1, Kb);
    // per direction (column): does the dual match ONE of the two sides?
    double sc = std::fmax(maxAbs(Kf, nd), maxAbs(Kb, nd)), side = 0.0;
    for (int j = 0; j < nd; j++) {
        double ef = 0.0, eb = 0.0;
        for (int i = 0; i < nd; i++) { ef = std::fmax(ef, std::fabs(Kd[i][j] - Kf[i][j]));
                                       eb = std::fmax(eb, std::fabs(Kd[i][j] - Kb[i][j])); }
        side = std::fmax(side, std::fmin(ef, eb) / sc);
    }
    std::printf("KINK %s kinkdist %.3e err_fwd %.3e err_bwd %.3e jump %.3e one_side %.3e\n", c.name,
                kinkDistance(c), relErr(Kd, Kf, nd), relErr(Kd, Kb, nd), relErr(Kf, Kb, nd), side);
}

// residual jump across a vertex event: slave corner 1 moved across the master edge x = 1 by ±δ.
static void legKJump(const char *name, bool affine) {
    Case c; initCase(c, name, affine ? 3 : 4, affine ? 3 : 4);
    if (affine) {
        const double M[3][3] = {{0,0,0},{1.3,0,0},{0,1.3,0}};
        const double S[3][3] = {{0.2,0.1,-0.002},{1.0,0.2,-0.002},{0.15,0.9,-0.002}};
        setTri(c.Xm, M); setTri(c.Xs, S);
        // master edge 1-2 is x + y = 1.3: slave corner 1 sits at x + y = 1.2; move it to the line
        c.Xs[1][0] = 1.1;
    } else {
        const double M[4][3] = {{0,0,0},{1,0,0},{1,1,0},{0,1,0}};
        const double S[4][3] = {{0.25,0.2,-0.002},{1.0,0.12,-0.002},{0.93,0.85,-0.002},{0.3,0.9,-0.002}};
        setQuad(c.Xm, M); setQuad(c.Xs, S);   // slave corner 1 ON x = 1 (a trapezoid: non-affine)
    }
    double Xs[MK::MAXN][3], Xm[MK::MAXN][3], Rp[24], Rm[24];
    int nd = 3 * (c.ns + c.nm);
    double scale = 0.0;
    const double dl[3] = {1e-7, 1e-8, 1e-9};
    for (int q = 0; q < 3; q++) {
        perturb(c, 3 * 1 + 0, +dl[q], Xs, Xm); residual(c, Xs, Xm, 0, Rp);
        perturb(c, 3 * 1 + 0, -dl[q], Xs, Xm); residual(c, Xs, Xm, 0, Rm);
        double j = 0.0;
        for (int i = 0; i < nd; i++) { j = std::fmax(j, std::fabs(Rp[i] - Rm[i]));
                                       scale = std::fmax(scale, std::fabs(Rp[i])); }
        std::printf("KJUMP %s delta %.0e jump %.3e\n", name, dl[q], j / std::fmax(scale, 1e-300));
    }
}

int main() {
    legBits();
    static Case cs[16];
    int n = buildCases(cs, false);
    for (int i = 0; i < n; i++) {
        bool warped = (std::strncmp(cs[i].name, "warped", 6) == 0);
        legOracle(cs[i], 5e-4, warped);
        legLin(cs[i], 5e-4);
    }
    {   // quad8-quad8 (ADR-78 serendipity, 48 directions = two Dual<24> chunks): LIN only, the
        // contact FE (and pairNormalTangent) is linear-facet only
        static Case q; initCase(q, "quad8_quad8", 8, 8);
        const double M[4][3] = {{0,0,0},{1.1,-0.05,0},{0.95,1.02,0},{-0.07,0.9,0}};
        const double S[4][3] = {{0.22,0.15,0},{1.18,0.08,0},{1.05,0.93,0},{0.31,0.88,0}};
        setQuad(q.Xm, M); setQuad(q.Xs, S);
        tiltLower(q.Xs, 4, 0.08, 0.003, 0.15);
        for (int k = 0; k < 4; k++)
            for (int d = 0; d < 3; d++) {
                q.Xm[4 + k][d] = 0.5 * (q.Xm[k][d] + q.Xm[(k + 1) % 4][d]);
                q.Xs[4 + k][d] = 0.5 * (q.Xs[k][d] + q.Xs[(k + 1) % 4][d]);
            }
        const double ax[3] = {0.2, 0.7, -0.4}, tq[3] = {0.5, -1.0, 0.3};
        rotateCase(q, ax, 1.3, tq);
        legLin(q, 1e-7, true);
    }
    int nk = buildCases(cs, true);
    for (int i = 0; i < nk; i++) legKink(cs[i]);
    legKJump("affine_tri_tri", true);
    legKJump("nonaffine_quad", false);
    std::printf("DONE\n");
    return 0;
}
#endif
