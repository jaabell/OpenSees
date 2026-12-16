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

// Authors: Nicolas Mora Bowen, Guppi (Ladruño)
// Created: 12/2026  (WP-279, dual-number program #1174)
//
// LadrunoSANISANDKernelTypes -- the plain-data types of the SANISAND kernel
// (LadrunoSANISANDKernel.h), split out so LadrunoSANISAND.h can hold them as
// members without parsing the kernel's templates in every file that includes it:
//
//   * Params      the material constants and seams, as the kernel reads them
//                 (moved verbatim from LadrunoSANISANDKernel.h, WP-272);
//   * DualRecord  WP-279: everything a DEFERRED dual tangent needs. Under the lazy
//                 dual (LadrunoSANISAND::integrate()) an update runs in double and
//                 records this; the first tangent read replays the update in
//                 Dual<6> from it (IntScheme 1) or evaluates the implicit-function
//                 tangent at the recorded root (IntScheme 2). It is self-contained:
//                 nothing in it points into the material, so a commit or a revert
//                 between the update and the read cannot move what the replay sees
//                 (and there is one in every LoadControl step: its first tangent is
//                 read after the commit, before any update).
//
// Plain C++, no dependency.

#ifndef LadrunoSANISANDKernelTypes_h
#define LadrunoSANISANDKernelTypes_h

namespace ladruno_sanisand_kernel {

// Material constants and the seams of the vanilla class, as plain data.
struct Params {
    double G0, nu, e_init, Mc, c, lambda_c, e0, ksi, P_atm, m, h0, ch, nb, A0, nd, z_max, cz;
    double Pmin, Presidual, PreElastic;     // m_Pmin, m_Presidual, m_PreElastic
    double TolF, TolR;                      // mTolF, mTolR
    bool   honorTolRInME;                   // mHonorTolRInME
    bool   useCurrentVoidRatioInG;          // mUseCurrentVoidRatioInG
    bool   stressCorrectionInUse;           // mStressCorrectionInUse
    int    elastFlag;                       // mElastFlag (the class-wide stage)
    int    maxSubstepsInME;                 // mMaxSubstepsInME (0 = uncapped)
    // dual-only switches (inert at T = double):
    //   iftIntersection  false (DEFAULT): the derivative of the secant iterate the
    //                    integrator actually uses as the elastic ratio -- the
    //                    derivative of the executed map; true: the implicit-function
    //                    derivative of the exact root f(a) = 0 instead (WP-262 rule 4).
    //                    Measured (WP-272 P2): the executed-iterate derivative matches a
    //                    finite difference of the map, the root's does not (quirk
    //                    WP-272-dual-differentiates-the-executed-iterate);
    //   freezeStepSize   false (DEFAULT): the substep-size controller differentiated
    //                    (dT is a smooth function of the strain between rejections);
    //                    true: frozen. Exists to MEASURE the controller's share.
    bool   iftIntersection;
    bool   freezeStepSize;
    Params() : G0(0), nu(0), e_init(0), Mc(0), c(0), lambda_c(0), e0(0), ksi(0), P_atm(0), m(0),
               h0(0), ch(0), nb(0), A0(0), nd(0), z_max(0), cz(0), Pmin(0), Presidual(0),
               PreElastic(0), TolF(1e-7), TolR(1e-7), honorTolRInME(false),
               useCurrentVoidRatioInG(false), stressCorrectionInUse(true), elastFlag(1),
               maxSubstepsInME(0), iftIntersection(false), freezeStepSize(false) {}
};

// Ladruno WP-279: the inputs of one update, recorded at the end of its double pass.
//
// IntScheme 1 (the ModifiedEuler kernel, Glue::integrateME) reads
//   * P, the committed state (cur*), alpha_in AFTER integrate()'s reversal test and
//     BEFORE the ADR-92 P2-5 guard (which may put mAlpha_in back once integrate()
//     has returned), the trial strain, and the moduli mG, mK, which the kernel
//     READS and never writes (ManzariDafalias::commitState recomputes them, so
//     they are recorded, not read back);
//   * the value before the update of the two outputs some path leaves untouched:
//     the fabric (the pn < p_residual reset path) and dGamma (that path, and a
//     substep whose two Delta stages both see temp4 ~ 0). Every other output is
//     written before it is read, on every path.
//   S, A, Z, Ee, DG are the double pass's result: the replay's value lanes must
//   reproduce them bit for bit (the `replay mismatches` census slot).
// IntScheme 2 (BackwardEuler_CPPM): the implicit-function tangent at the root reads
//   P, the committed state, alpha_in, the trial strain, mK, mG and the root
//   x = [S, A, Z, DG].
// Ce (row-major) is the elastic operator the update left in mCe: the conditioning cap's
// reference (IntScheme 2 reads it from here; IntScheme 1's replay recomputes it and must
// reproduce it bit for bit, part of the mismatch check).
struct DualRecord {
    Params P;
    double curS[6], curE[6], curEe[6], curA[6], curZ[6];   // mSigma_n, mEpsilon_n, mEpsilonE_n, mAlpha_n, mFabric_n
    double ain[6];                                         // mAlpha_in as the update used it
    double eps[6];                                         // mEpsilon, the trial strain
    double G, K;                                           // mG, mK as the update read them
    double preZ[6], preDG;                                 // IntScheme 1: mFabric, mDGamma before the update
    double S[6], A[6], Z[6], Ee[6], DG;                    // the result (IntScheme 2: S, A, Z, DG = the root)
    double Ce[36];                                         // mCe after the update, row-major (the cap)
    DualRecord() : G(0.0), K(0.0), preDG(0.0), DG(0.0)
    {
        for (int i = 0; i < 6; i++)
            curS[i] = curE[i] = curEe[i] = curA[i] = curZ[i] = ain[i] = eps[i] = preZ[i]
                    = S[i] = A[i] = Z[i] = Ee[i] = 0.0;
        for (int i = 0; i < 36; i++)
            Ce[i] = 0.0;
    }
};

} // namespace ladruno_sanisand_kernel

#endif
