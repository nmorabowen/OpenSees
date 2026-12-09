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
// Created: 11/2026  (WP-272, dual-number program #1174, D-SAN)
//
// LadrunoSANISANDKernelGlue -- the host adapter between a ManzariDafalias-
// shaped object (members named as in ManzariDafalias.h) and the pure kernel
// LadrunoSANISANDKernel.h. ONE function, Glue<H>::integrateME<T>, replaces
// ManzariDafalias::integrate() on its IntScheme-1 plastic path:
//
//   * the per-update resets and the alpha_in loading-reversal test, verbatim;
//   * explicit_integrator -> ModifiedEuler through the kernel, on copies of the
//     members (in/out exactly where vanilla's references are in/out: the
//     vanilla integrator leaves some outputs untouched on some paths, so every
//     output array starts from the member's current value);
//   * the WP-130 ME -> BackwardEuler_CPPM fallback, verbatim (it calls the
//     host's own BackwardEuler_CPPM).
//
// It is a class template over the host so the SAME code runs in the binary
// (H = LadrunoSANISAND, which befriends Glue<LadrunoSANISAND>) and in the g++
// bit-identity check (H = the check's verbatim vanilla transcription), which
// is how the check covers the glue and not only the kernel.
//
// T = double: the production path, bit-identical to ManzariDafalias::integrate.
// T = Dual<6>: the same update with the trial strain seeded; dSigdEps (row-
// major 6x6, internal compression-positive Voigt, engineering shear) receives
// d sigma / d eps, the algorithmic tangent of the executed map.

#ifndef LadrunoSANISANDKernelGlue_h
#define LadrunoSANISANDKernelGlue_h

#include <Vector.h>
#include <Matrix.h>
#include <OPS_Globals.h>
#include <LadrunoThreads.h>   // Ladruno WP-260f: LadrunoOutputGuard
#include <atomic>
#include <limits>
#include <LadrunoSANISANDKernel.h>

namespace ladruno_sanisand_kernel {

template <class H>
struct Glue {

    static Params params(const H& h)
    {
        Params P;
        P.G0 = h.m_G0; P.nu = h.m_nu; P.e_init = h.m_e_init; P.Mc = h.m_Mc; P.c = h.m_c;
        P.lambda_c = h.m_lambda_c; P.e0 = h.m_e0; P.ksi = h.m_ksi; P.P_atm = h.m_P_atm;
        P.m = h.m_m; P.h0 = h.m_h0; P.ch = h.m_ch; P.nb = h.m_nb; P.A0 = h.m_A0;
        P.nd = h.m_nd; P.z_max = h.m_z_max; P.cz = h.m_cz;
        P.Pmin = h.m_Pmin; P.Presidual = h.m_Presidual; P.PreElastic = h.m_PreElastic;
        P.TolF = h.mTolF; P.TolR = h.mTolR;
        P.honorTolRInME = h.mHonorTolRInME;
        P.useCurrentVoidRatioInG = h.mUseCurrentVoidRatioInG;
        P.stressCorrectionInUse = h.mStressCorrectionInUse;
        P.elastFlag = (int)H::mElastFlag;
        P.maxSubstepsInME = h.mMaxSubstepsInME;
        return P;
    }

    static void traceThunk(void *s, double T, double dT, double err, int code, bool atMin)
    {
        static_cast<H *>(s)->ladrunoTraceSubstep(T, dT, err, code, atMin);
    }

    // Ladruno WP-260f: an EXACT claim on a 10-line budget (the WP-259 pattern):
    // returns the slot k in [0, 10) this event may print in, or -1 when the
    // budget is spent. Serially it is the old check-then-increment sequence;
    // under the threaded element loops (this kernel runs inside setTrialStrain on
    // a worker) exactly 10 events print and none overshoots. The print itself
    // takes LadrunoOutputGuard (opserr is one shared stream, Element.h item 4).
    static int claimWarnSlot(std::atomic<int> &budget)
    {
        int k = budget.load(std::memory_order_relaxed);
        do {
            if (k >= 10)
                return -1;
        } while (!budget.compare_exchange_weak(k, k + 1, std::memory_order_relaxed));
        return k;
    }

    // ManzariDafalias::ModifiedEuler's two warnings, same text, same
    // PROCESS-WIDE budget of 10 (a separate counter from vanilla's, which no
    // longer runs on this path: a process running both vanilla ManzariDafalias
    // and LadrunoSANISAND can print up to 10 of each, 20 lines).
    static void warnClampThunk(void *s, double p)
    {
        H &h = *static_cast<H *>(s);
        static std::atomic<int> ladrunoClampWarnCount(0);
        const int slot = claimWarnSlot(ladrunoClampWarnCount);   // Ladruno WP-260f
        if (slot >= 0) {
            LadrunoOutputGuard ladrunoOut;                       // Ladruno WP-260f
            opserr << "WARNING ManzariDafalias::ModifiedEuler() - material tag "
                   << h.getTag() << ": mean stress p = " << p
                   << " is below the floor m_Pmin + m_Presidual = " << h.m_Pmin + h.m_Presidual
                   << "; CLAMPING the stress to p = " << h.m_Pmin
                   << " (deviator preserved). The result at this integration point is set "
                   << "by the clamp, not by the model." << endln;
            if (slot + 1 == 10)                                  // Ladruno WP-260f
                opserr << "WARNING ManzariDafalias: further ModifiedEuler() low-p clamp "
                       << "warnings suppressed (budget 10 per process)." << endln;
        }
    }

    static void warnCapThunk(void *s, double T, double dT, double dT_min)
    {
        H &h = *static_cast<H *>(s);
        static std::atomic<int> ladrunoSubstepCapWarnCount(0);
        const int slot = claimWarnSlot(ladrunoSubstepCapWarnCount);   // Ladruno WP-260f
        if (slot >= 0) {
            LadrunoOutputGuard ladrunoOut;                            // Ladruno WP-260f
            opserr << "WARNING ManzariDafalias::ModifiedEuler() - material tag "
                   << h.getTag() << ": substep cap " << h.mMaxSubstepsInME
                   << " reached at T = " << T << ", dT = " << dT
                   << " (dT_min = " << dT_min << "); the strain increment is NOT"
                   << " integrated and the trial state is left PARTIAL at T < 1."
                   << " The committed state is unchanged, so a cut step loses"
                   << " nothing -- but only an element that FORWARDS"
                   << " setTrialStrain's return code cuts the step. E.g."
                   << " LadrunoBrick (sentinel-filtered), LadrunoBrick20,"
                   << " LadrunoQuad/CST/LST, BezierTet10/Tri6 and the"
                   << " vanilla u-p family (FourNodeQuadUP,"
                   << " BBarFourNodeQuadUP, Nine_Four_Node_QuadUP,"
                   << " Twenty_Eight_Node_BrickUP) DO; Brick (= stdBrick),"
                   << " BbarBrick, BrickUP, BBarBrickUP, SSPquad/SSPquadUP,"
                   << " SSPbrick/SSPbrickUP and LadrunoSolidShell DISCARD"
                   << " it and THIS RUN IS INVALID. Examples, not the whole"
                   << " roster: the full audited table is in"
                   << " LEDGER_quirks.md, 'element refusal roster'. At"
                   << " COMMIT time no element acts on it at all --"
                   << " Domain::commit() drops the return."
                   << endln;
            if (slot + 1 == 10)                                       // Ladruno WP-260f
                opserr << "WARNING ManzariDafalias: further ModifiedEuler() substep-cap"
                       << " warnings suppressed (budget 10 per process)." << endln;
        }
    }

    template <class T> static V6<T> load(const Vector &v)
    {
        V6<T> a;
        for (int i = 0; i < 6; i++) a[i] = T(v(i));
        return a;
    }
    template <class T> static void store(const V6<T> &a, Vector &v)
    {
        for (int i = 0; i < 6; i++) v(i) = value(a[i]);
    }
    static M6<double> loadM(const Matrix &m)
    {
        M6<double> a;
        for (int j = 0; j < 6; j++)
            for (int i = 0; i < 6; i++) a(i, j) = m(i, j);
        return a;
    }
    static void storeM(const M6<double> &a, Matrix &m)
    {
        for (int j = 0; j < 6; j++)
            for (int i = 0; i < 6; i++) m(i, j) = a(i, j);
    }

    // The IntScheme-1 plastic-stage integrate(). The caller has checked
    // mElastFlag != 0 and mScheme == 1 (ModifiedEuler). Returns true when the
    // kernel's state stands (no ME -> CPPM fallback ran); dSigdEps is filled
    // only for a dual T and only then.
    template <class T>
    static bool integrateME(H &h, double *dSigdEps, long *diag = 0, const Params *override_ = 0)
    {
        static_assert((int)KS_UPDATES == (int)H::LMS_UPDATES && (int)KS_ME_CALLS == (int)H::LMS_ME_CALLS &&
                      (int)KS_PN_RESETS == (int)H::LMS_PN_RESETS && (int)KS_LAST_CAP == (int)H::LMS_LAST_CAP &&
                      (int)KS_COUNT == (int)H::LMS_LAST_CAP + 1,
                      "LadrunoSANISANDKernel KS_* must mirror ManzariDafalias LMS_* (WP-127 census columns)");
        // --- ManzariDafalias::integrate(): the per-update resets, verbatim ---
        h.mSubstepsTakenInME = 0;
        h.mSubstepCapHitInME = false;
        h.mLadrunoMEStats[H::LMS_UPDATES] += 1.0;
        h.mLadrunoMEEnteredThisUpdate = false;
        h.mLadrunoLastPath = -1;
        h.mLadrunoLastElasticRatio = std::numeric_limits<double>::quiet_NaN();
        h.mLadrunoCPPMRefused = false;
        h.mLadrunoSas.refused = false;

        // --- the alpha_in loading-reversal test (a value latch) ---
        {
            V6<double> ain;
            chooseAlphaIn(loadM(h.mCe), load<double>(h.mEpsilon), load<double>(h.mEpsilon_n),
                          load<double>(h.mAlpha_n), load<double>(h.mAlpha_in_n), ain);
            store(ain, h.mAlpha_in);
        }

        // --- explicit_integrator(mSigma_n, mEpsilon_n, mEpsilonE_n, mAlpha_n,
        //     mFabric_n, mAlpha_in, mEpsilon, mEpsilonE, mSigma, mAlpha, mFabric,
        //     mDGamma, mVoidRatio, mG, mK, mCe, mCep, mCep_Consistent) ---
        const Params P = override_ ? *override_ : params(h);
        Ctx X;
        if (diag) { X.corrIters = diag; X.secantIters = diag + 1; }
        X.stats = h.mLadrunoMEStats;
        X.enteredThisUpdate = &h.mLadrunoMEEnteredThisUpdate;
        X.substepsTaken = &h.mSubstepsTakenInME;
        X.capHit = &h.mSubstepCapHitInME;
        X.useElasticTan = &h.mUseElasticTan;
        X.lastPath = &h.mLadrunoLastPath;
        X.lastElasticRatio = &h.mLadrunoLastElasticRatio;
        X.self = &h;
        X.trace = &traceThunk;
        X.warnClamp = &warnClampThunk;
        X.warnCap = &warnCapThunk;

        const V6<T> curS = load<T>(h.mSigma_n), curE = load<T>(h.mEpsilon_n), curEe = load<T>(h.mEpsilonE_n);
        const V6<T> curA = load<T>(h.mAlpha_n), curZ = load<T>(h.mFabric_n), ain = load<T>(h.mAlpha_in);
        V6<T> next = load<T>(h.mEpsilon);
        if constexpr (is_dual<T>::value) {
            for (int j = 0; j < 6; j++) next[j] = T::variable(h.mEpsilon(j), j);
        }
        V6<T> nEe = load<T>(h.mEpsilonE), nS = load<T>(h.mSigma), nA = load<T>(h.mAlpha), nZ = load<T>(h.mFabric);
        T dG = T(h.mDGamma), vr = T(h.mVoidRatio), G = T(h.mG), K = T(h.mK);
        M6<double> aC = loadM(h.mCe), aCep = loadM(h.mCep), aCepC = loadM(h.mCep_Consistent);

        explicitIntegrateME(P, X, curS, curE, curEe, curA, curZ, ain, next,
                            nEe, nS, nA, nZ, dG, vr, G, K, aC, aCep, aCepC);

        store(nEe, h.mEpsilonE); store(nS, h.mSigma); store(nA, h.mAlpha); store(nZ, h.mFabric);
        h.mDGamma = value(dG); h.mVoidRatio = value(vr); h.mG = value(G); h.mK = value(K);
        storeM(aC, h.mCe); storeM(aCep, h.mCep); storeM(aCepC, h.mCep_Consistent);

        if constexpr (is_dual<T>::value) {
            if (dSigdEps != 0)
                for (int i = 0; i < 6; i++)
                    for (int j = 0; j < 6; j++)
                        dSigdEps[i*6 + j] = nS[i].d[j];
        } else {
            (void)dSigdEps;
        }

        // --- Ladruno WP-130 (TIMs F18(d) = F10b(b)): the per-point fallback,
        //     verbatim from ManzariDafalias::integrate() ---
        if (h.mLadrunoMEFallback != 0 && h.mSubstepCapHitInME) {
            h.mLadrunoMEStats[H::LMS_ME_FALLBACKS] += 1.0;
            h.mLadrunoMEStats[H::LMS_CPPM_CALLS] += 1.0;
            h.mLadrunoInMEFallback = true;
            int rc = h.BackwardEuler_CPPM(h.mSigma_n, h.mEpsilon_n, h.mEpsilonE_n, h.mAlpha_n, h.mFabric_n,
                h.mAlpha_in, h.mEpsilon, h.mEpsilonE, h.mSigma, h.mAlpha, h.mFabric, h.mDGamma, h.mVoidRatio,
                h.mG, h.mK, h.mCe, h.mCep, h.mCep_Consistent);
            h.mLadrunoInMEFallback = false;
            if (rc == 1 && !h.mLadrunoCPPMRefused) {
                h.mSubstepCapHitInME = false;
                h.mLadrunoMEStats[H::LMS_ME_FALLBACK_OK] += 1.0;
                h.mLadrunoMEStats[H::LMS_LAST_CAP] = 2.0;
            } else {
                h.mLadrunoCPPMRefused = true;
                h.mLadrunoMEStats[H::LMS_LAST_CPPM_REFUSED] = 1.0;
            }
            return false;
        }
        return true;
    }
};

} // namespace ladruno_sanisand_kernel

#endif
