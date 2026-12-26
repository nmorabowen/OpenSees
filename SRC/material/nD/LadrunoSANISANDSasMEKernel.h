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
// Created: 12/2026  (WP-286, dual-number program #1174: the SAS-ME dual tangent)
//
// LadrunoSANISANDSasMEKernel -- the SAS-ME update (IntScheme 129,
// LadrunoSANISANDSasME.cpp, ManzariDafalias::ladrunoSasIntegrate and the
// helpers it calls) written ONCE MORE, as a template over the scalar, so that
// `-dualTangent on` can hand TanType 2 the derivative of the update that ran.
//
// WHY A TRANSCRIPTION AND NOT A TEMPLATED PRODUCTION PATH. The production
// update stays the double member code of LadrunoSANISANDSasME.cpp, untouched:
// `-dualTangent off` (and the default, which is off on IntScheme 129) is then
// bit-identical by construction, not by a proof. The dual runs only AFTER an
// accepted update, as a REPLAY of it from its record (LadrunoSANISAND::
// ladrunoSasDualCompute): the same inputs, the trial strain seeded in Dual<6>,
// and every branch -- the elastic / intersection / unload-reload path, each
// substep's accept or reject and its reason, each alpha_in re-seat and held
// re-seat, the H floor, the soft cap, the drift correction's consistent or
// normal step and its iteration count, the alpha projection, the step-size
// clamps -- decided on value(), i.e. on the very bits the double update saw.
// The replay's value lanes are then compared BIT FOR BIT with the state the
// double update stored (S, alpha, z, eps_e, alpha_in, dGamma, e); a mismatch
// means the transcription left the executed path, and the material hands out
// its continuum tangent instead (counted: dualTangentStats replayMismatch).
//
// WHAT THE DERIVATIVE IS. d sigma / d eps of the executed map, with the trial
// strain as the only seed: the closed-form elastic predictor, the Pegasus
// intersection (the derivative of the iterate it returned, as on IntScheme 1:
// quirk WP-272-dual-differentiates-the-executed-iterate), every substep of the
// chain INCLUDING the rejected ones (their error feeds the step-size
// controller, and the accepted sizes are a smooth function of the strain
// between two changes of the accept/reject pattern), the drift correction, and
// alpha_in := alpha at a re-seat (the re-seat point moves with the strain; the
// DECISION to re-seat is frozen). The discrete decisions are what makes it a
// piecewise-smooth map; where none changes, this is its exact derivative.
// `freezeStepSize` (Params) drops the controller's share, to measure it.
//
// Rules of the transcription (each one is a bit; do not tidy):
//   * every operation of LadrunoSANISANDSasME.cpp is repeated in its order and
//     grouping (a*b*c left to right, += / -= / *= as separate statements);
//   * the model functions come from LadrunoSANISANDKernel.h, whose double
//     instantiations are the vanilla ones bit for bit (WP-272) and whose stack
//     helpers SasME.cpp mirrors (WP-231): stateDependent == ladrunoSasStateDep,
//     normalToYield == ladrunoSasNormal, getF == ladrunoSasF, elasticModuli ==
//     GetElasticModuli, stiffness/compliance + mv == stiff36/compl36 + mul36;
//   * no census, no trace, no warning: the double update already counted them.

#ifndef LadrunoSANISANDSasMEKernel_h
#define LadrunoSANISANDSasMEKernel_h

#include <cfloat>
#include <climits>
#include <cmath>
#include <cstring>
#include <limits>
#include <vector>
#include <LadrunoSANISANDKernel.h>

namespace ladruno_sanisand_kernel {

// SasParams: LadrunoSANISANDKernelTypes.h (the record carries one).

// One SAS-ME update's outcome, in T.
template <class T>
struct SasResult {
    int   code;          // 0 = accepted, else the refusal code (RC_* of SasME.cpp)
    int   path;          // mLadrunoLastPath: 0 elastic, 2 intersection, 3 on-surface, 4 unload-reload, 7 refused at entry
    bool  lastPlastic;
    V6<T> S, A, Z, Ee, ain;
    T     lamSum, vr;
    long  substeps;      // the substep count (the double update's mSubstepsTakenInME)
};

template <class T>
struct SasKernel {
    // SasME.cpp's constants and codes, same values
    static constexpr double kDTmin = 1.0e-6;
    static constexpr int kDriftIter = 20;
    enum { RC_START_F = 1, RC_START_ALPHA = 2, RC_START_OTHER = 3, RC_DTMIN = 4,
           RC_NONPOS_H = 5, RC_LOWP = 6, RC_DRIFT = 7, RC_ALPHA = 8, RC_CAP = 9 };
    enum { ST_ELASTIC = 0, ST_PLASTIC = 1, ST_NONPOS_H = -1, ST_TENSION = -2 };
    enum { TR_ACCEPT = 0, TR_REJ_ERR = 1, TR_REJ_LOWP1 = 4, TR_REJ_LOWP2 = 5,
           TR_REJ_NONPOS_H = 8, TR_REJ_DRIFT = 9, TR_REJ_ALPHA = 10, TR_REJ_REVERSAL = 13 };

    const Params&    P;
    const SasParams& O;
    long substeps;
    // diagnostics for the g++ oracle only (0 in production; nothing reads them):
    // the decision record of the update -- substep outcomes, re-seats, H-floor
    // hits, drift steps -- so a finite difference can tell when a perturbation
    // changed a decision (the map is only piecewise smooth)
    std::vector<int>* events;
    void ev(int code) const { if (events) events->push_back(code); }
    enum { EV_ACCEPT = 100, EV_REJECT = 200, EV_RESEAT_START = 301, EV_RESEAT1 = 302,
           EV_RESEAT2 = 303, EV_RESEAT_END = 304, EV_HFLOOR = 400, EV_SOFTCAP = 401,
           EV_DRIFT_CONS = 500, EV_DRIFT_NORMAL = 501, EV_PROJECT = 600, EV_PATH = 700 };
    SasKernel(const Params& p, const SasParams& o) : P(p), O(o), substeps(0), events(0) {}

    static bool fin6(const V6<T>& v)
    {
        for (int i = 0; i < 6; i++)
            if (!std::isfinite(value(v[i])))
                return false;
        return true;
    }
    static double vinf() { return std::numeric_limits<double>::infinity(); }

    T F(const V6<T>& S, const V6<T>& A) const { return getF(P, S, A); }
    T pOf(const V6<T>& S) const { return one3 * trace(S) + P.Presidual; }
    void moduli(const V6<T>& S, const T& e, T& K, T& G) const { elasticModuli(P, S, e, K, G); }

    // ladrunoSasBracketH
    T bracketH(const V6<T>& a, const V6<T>& ain, const V6<T>& n, const T& h, const T& b0) const
    {
        if (O.alphaInMode == 2)
            return h;
        V6<T> t;
        for (int i = 0; i < 6; i++)
            t[i] = a[i] - ain[i];
        const T x = ddContr(t, n);
        if (O.hFloor > 0.0) {
            const double eps = O.hFloor * root23 * P.m;
            if (x > eps)
                return b0 / x;
            ev(EV_HFLOOR);
            return b0 / eps;
        }
        if (x < kSmall)
            return T(1.0e10);
        return h;
    }

    // ladrunoSasSoftCapH
    T softCapH(const T& h, const T& bn, const T& p, const T& X) const
    {
        const double kappa = O.softCap;
        if (!(kappa > 0.0) || !(bn < 0.0) || !(X > 0.0) || !(p > 0.0))
            return h;
        const T hCap = (1.0 - kappa) * X / (two3 * p * (-bn));
        if (h > hCap) { ev(EV_SOFTCAP); return hCap; }
        return h;
    }

    double reseatDelta() const
    {
        const double c = O.reseatHyst;
        return (c > 0.0) ? c * root23 * P.m : 0.0;
    }

    // ladrunoSasAlphaRatio
    T alphaRatio(const V6<T>& a, const V6<T>& s, const T& e) const
    {
        const T na = normContr(a);
        if (!(na > 1.0e-14))
            return (na == 0.0 || std::isfinite(value(na))) ? T(0.0) : T(vinf());
        V6<T> u = a;
        vdiv(u, na);
        const T c3 = lodeAngle(u);
        T p = one3 * trace(s) + P.Presidual;
        if (p < kSmall) p = T(kSmall);
        const T psi = getPSI(P, e, p);
        const T aB = gfun(c3, P.c) * P.Mc * exp(-1.0 * P.nb * psi) - P.m;
        if (!(aB > 0.0))
            return T(vinf());
        return sqrt(1.5) * na / aB;
    }

    // ladrunoSasProject
    void project(V6<T>& S, V6<T>& A, V6<T>& Ee, const T& e) const
    {
        const T r = alphaRatio(A, S, e);
        if (!(r > 1.0) || !std::isfinite(value(r)))
            return;
        T K, G;
        moduli(S, e, K, G);
        const T p = one3 * trace(S) + P.Presidual;
        V6<T> dA, dS;
        for (int i = 0; i < 6; i++) {
            dA[i] = A[i] * (1.0 / r - 1.0);
            A[i] += dA[i];
            dS[i] = dA[i] * p;
            S[i] += dS[i];
        }
        const V6<T> de = mv(compliance(K, G), dS);
        for (int i = 0; i < 6; i++)
            Ee[i] += de[i];
    }

    // ladrunoSasElastic: the exact elastic increment along a straight strain path
    void elastic(const V6<T>& S, const V6<T>& dEps, const T& e0, const T& e1, V6<T>& dS) const
    {
        if (P.useCurrentVoidRatioInG) {
            const int nsub = 64;
            V6<T> Sx = S, dE = dEps, d1, d2, S1;
            vdiv(dE, (double)nsub);
            T K, G;
            for (int k = 0; k < nsub; k++) {
                const T ea = e0 + (e1 - e0) * (double)k / nsub;
                const T eb = e0 + (e1 - e0) * (double)(k + 1) / nsub;
                moduli(Sx, ea, K, G);
                d1 = mv(stiffness(K, G), dE);
                for (int i = 0; i < 6; i++) { S1[i] = Sx[i]; S1[i] += d1[i]; }
                moduli(S1, eb, K, G);
                d2 = mv(stiffness(K, G), dE);
                for (int i = 0; i < 6; i++) {
                    d1[i] += d2[i];
                    d1[i] *= 0.5;
                    Sx[i] += d1[i];
                }
            }
            for (int i = 0; i < 6; i++)
                dS[i] = Sx[i] - S[i];
            return;
        }
        T K0, G0;
        moduli(S, e0, K0, G0);
        const T x0 = one3 * trace(S) + P.PreElastic;
        const T xe0 = (x0 <= P.Pmin) ? T(P.Pmin) : x0;
        const T g = G0 / sqrt(xe0);
        const T c = K0 / G0;
        const T dv = trace(dEps);
        const double spm = std::sqrt(P.Pmin);
        T t = T(0.0), x = x0, I = T(0.0);
        for (int seg = 0; seg < 4 && t < 1.0; seg++) {
            const T rest = 1.0 - t;
            if (x > P.Pmin || (x == P.Pmin && dv > 0.0)) {
                const T u0 = sqrt(x);
                T dt = rest;
                if (dv < 0.0) {
                    const T tHit = 2.0 * (spm - u0) / (c * g * dv);
                    if (tHit < rest)
                        dt = tHit;
                }
                const T u1 = u0 + 0.5 * c * g * dt * dv;
                I += g * 0.5 * (u0 + u1) * dt;
                x = (dt < rest) ? T(P.Pmin) : u1 * u1;
                if (dt < rest && dv < 0.0)
                    x = T(P.Pmin - 1.0e-300);
                t += dt;
            } else {
                const T kf = c * g * spm;
                T dt = rest;
                if (dv > 0.0) {
                    const T tHit = (P.Pmin - x) / (kf * dv);
                    if (tHit < rest)
                        dt = tHit;
                }
                I += g * spm * dt;
                x = (dt < rest) ? T(P.Pmin) : x + kf * dv * dt;
                t += dt;
            }
        }
        V6<T> dd = devPart(dEps);
        dd[3] *= 0.5;
        dd[4] *= 0.5;
        dd[5] *= 0.5;
        for (int i = 0; i < 6; i++) {
            dS[i] = dd[i] * (2.0 * I);
            dS[i] += kI1[i] * (x - x0);
        }
    }

    T fAt(const V6<T>& S, const V6<T>& A, const V6<T>& dEps, const T& e0, const T& a) const
    {
        V6<T> dE, dSe, St;
        for (int i = 0; i < 6; i++) dE[i] = dEps[i] * a;
        elastic(S, dE, e0, e0, dSe);
        for (int i = 0; i < 6; i++) { St[i] = S[i]; St[i] += dSe[i]; }
        return F(St, A);
    }

    // ladrunoSasIntersect (Pegasus); the lanes are kept through the iterations
    T intersect(const V6<T>& S, const V6<T>& A, const V6<T>& dEps, const T& e0, double lo, double hi) const
    {
        T f0 = fAt(S, A, dEps, e0, T(lo)), f1 = fAt(S, A, dEps, e0, T(hi));
        if (!(f0 < 0.0 && f1 > 0.0))
            return T(-1.0);
        T a0 = T(lo), a1 = T(hi), a = T(hi);
        for (int it = 0; it < 60; it++) {
            a = a1 - f1 * (a1 - a0) / (f1 - f0);
            if (!(a > a0 && a < a1))
                a = 0.5 * (a0 + a1);
            const T f = fAt(S, A, dEps, e0, a);
            if (fabs(value(f)) < P.TolF)
                return a;
            if (value(f) * value(f1) < 0.0) {
                a0 = a1; f0 = f1;
            } else {
                f0 = f0 * f1 / (f1 + f);
            }
            a1 = a; f1 = f;
            if (fabs(value(a1) - value(a0)) < 1.0e-15)
                return a;
        }
        return a;
    }

    // ladrunoSasStage
    int stage(const V6<T>& s, const V6<T>& a, const V6<T>& z, const T& e, const V6<T>& ain,
              const T& dv, const V6<T>& ddev, V6<T>& ds, V6<T>& da, V6<T>& dz, V6<T>& dep, T& lam) const
    {
        const T p = one3 * trace(s) + P.Presidual;
        if (!(p > 0.0))
            return ST_TENSION;
        StateDep<T> sd;
        stateDependent(P, s, a, z, e, ain, sd);
        T K, G;
        moduli(s, e, K, G);
        T h = bracketH(a, ain, sd.n, sd.h, sd.b0);
        const V6<T>& n = sd.n;
        const V6<T> nn = singleDot(n, n);
        const V6<T> nnn = singleDot(n, nn);
        const T trn3 = trace(nnn);
        const T qv = ddContr(n, a) + root23 * P.m;
        if (O.softCap > 0.0) {
            const T X = 2.0 * G * (sd.B - sd.C * trn3) - K * sd.D * qv;
            h = softCapH(h, ddContr(sd.b, n), p, X);
        }
        const T Kp = two3 * p * h * ddContr(sd.b, n);
        const T H  = Kp + 2.0 * G * (sd.B - sd.C * trn3) - K * sd.D * qv;
        const T N  = 2.0 * G * ddMixed(n, ddev) - K * dv * qv;
        for (int i = 0; i < 6; i++) {
            T c = ddev[i];
            if (i > 2)
                c *= 0.5;
            ds[i] = c * (2.0 * G);
            ds[i] += kI1[i] * (K * dv);
        }
        if (!(N > 0.0)) {
            for (int i = 0; i < 6; i++)
                da[i] = dz[i] = dep[i] = T(0.0);
            lam = T(0.0);
            return ST_ELASTIC;
        }
        if (!(H > kSmall) || !std::isfinite(value(H)))
            return ST_NONPOS_H;
        lam = N / H;
        const T fz = (-1.0 * lam * P.cz * macauley(-1.0 * sd.D));
        for (int i = 0; i < 6; i++) {
            T cr = n[i] * sd.B;
            T t2 = T(kI1[i] * (-one3));
            t2 += nn[i];
            t2 *= sd.C;
            cr -= t2;
            cr *= (2.0 * G);
            cr += kI1[i] * (K * sd.D);
            cr *= lam;
            ds[i] -= cr;
            da[i] = sd.b[i] * (lam * two3 * h);
            dz[i] = n[i] * P.z_max;
            dz[i] += z[i];
            dz[i] *= fz;
            T r = sd.R[i];
            if (i > 2)
                r *= 2.0;
            dep[i] = r * lam;
        }
        return ST_PLASTIC;
    }

    // ladrunoSasDrift
    bool drift(V6<T>& S, V6<T>& A, V6<T>& Z, V6<T>& Ee, const T& e, const V6<T>& ain, bool bothSides) const
    {
        for (int it = 0; it <= kDriftIter; it++) {
            const T f = F(S, A);
            if (!std::isfinite(value(f)))
                return false;
            if ((bothSides ? fabs(value(f)) : value(f)) <= P.TolF)
                return true;
            if (it == kDriftIter)
                return false;
            const T p = one3 * trace(S) + P.Presidual;
            if (!(p > 0.0))
                return false;
            StateDep<T> sd;
            stateDependent(P, S, A, Z, e, ain, sd);
            T K, G;
            moduli(S, e, K, G);
            T h = bracketH(A, ain, sd.n, sd.h, sd.b0);
            const M6<T> M = stiffness(K, G);
            V6<T> Q, Rc;
            const T qs = (-one3 * (ddContr(sd.n, A) + root23 * P.m));
            for (int i = 0; i < 6; i++) {
                Q[i] = kI1[i] * qs;
                Q[i] += sd.n[i];
                Rc[i] = sd.R[i];
            }
            Rc[3] *= 2.0;
            Rc[4] *= 2.0;
            Rc[5] *= 2.0;
            const V6<T> dSp = mv(M, Rc);
            if (O.softCap > 0.0)
                h = softCapH(h, ddContr(sd.b, sd.n), p, ddContr(Q, dSp));
            const T fz = (-1.0 * P.cz * macauley(-1.0 * sd.D));
            V6<T> aBar, zBar;
            for (int i = 0; i < 6; i++) {
                aBar[i] = sd.b[i] * (two3 * h);
                zBar[i] = sd.n[i] * P.z_max;
                zBar[i] += Z[i];
                zBar[i] *= fz;
            }
            bool moved = false;
            const T den = ddContr(Q, dSp) + p * ddContr(sd.n, aBar);
            if (den > kSmall && std::isfinite(value(den))) {
                const T lam = f / den;
                V6<T> S1, A1;
                for (int i = 0; i < 6; i++) {
                    S1[i] = S[i];
                    S1[i] -= dSp[i] * lam;
                    A1[i] = A[i];
                    A1[i] += aBar[i] * lam;
                }
                const T f1 = F(S1, A1);
                if (std::isfinite(value(f1)) && fabs(value(f1)) < fabs(value(f)) && one3 * trace(S1) + P.Presidual > 0.0) {
                    for (int i = 0; i < 6; i++) {
                        S[i] = S1[i];
                        A[i] = A1[i];
                        Z[i] += zBar[i] * lam;
                        Ee[i] -= Rc[i] * lam;
                    }
                    moved = true;
                    ev(EV_DRIFT_CONS);
                }
            }
            if (!moved) {
                const T qq = ddContr(Q, Q);
                if (!(qq > 0.0))
                    return false;
                const T lam = f / qq;
                V6<T> S1, t;
                for (int i = 0; i < 6; i++) {
                    t[i] = Q[i] * lam;
                    S1[i] = S[i];
                    S1[i] -= t[i];
                }
                const T f1 = F(S1, A);
                if (!(std::isfinite(value(f1)) && fabs(value(f1)) < fabs(value(f)) && one3 * trace(S1) + P.Presidual > 0.0))
                    return false;
                ev(EV_DRIFT_NORMAL);
                S = S1;
                const V6<T> de = mv(compliance(K, G), t);
                for (int i = 0; i < 6; i++)
                    Ee[i] -= de[i];
            }
        }
        return false;
    }

    // the step-size controller's factor; freezeStepSize keeps its value, drops its lanes
    T ctl(const T& q) const
    {
        if constexpr (is_dual<T>::value) {
            if (P.freezeStepSize)
                return T(value(q));
        }
        return q;
    }

    // ladrunoSasSubsteps
    int substepLoop(V6<T>& S, V6<T>& Ee, V6<T>& A, V6<T>& Z, V6<T>& ain,
                    const V6<T>& curStrain, const V6<T>& nextStrain, T& lamSum, bool& lastPlastic)
    {
        const bool paperRule = (O.alphaInMode == 0);
        const double TolE   = P.TolR;
        const double sigRef = (O.errFloor < 0.0) ? P.P_atm / 101.0 : O.errFloor;
        const double kappa  = O.alphaBoundTol;
        const double dRev   = reseatDelta();

        V6<T> dStrain;
        for (int i = 0; i < 6; i++) {
            dStrain[i] = nextStrain[i];
            dStrain[i] -= curStrain[i];
        }
        const T trD = trace(dStrain);
        const V6<T> devD = devPart(dStrain);

        V6<T> ds1, da1, dz1, dep1, ds2, da2, dz2, dep2;
        V6<T> S1, A1, Z1, nS, nA, nZ, nEe, tmp, ddev, ain1, ain2, tmpN, ainEnd;
        T Tt = T(0.0), dT = T(1.0);
        bool lastRejected = false;
        lamSum = T(0.0);
        lastPlastic = false;

        while (Tt < 1.0) {
            if (substeps < INT_MAX)
                ++substeps;
            const bool atMin = (dT <= kDTmin);
            if (P.maxSubstepsInME > 0 && substeps > P.maxSubstepsInME)
                return RC_CAP;

            for (int i = 0; i < 6; i++) { tmp[i] = dStrain[i] * Tt; tmp[i] += curStrain[i]; }
            const T e0 = P.e_init - (1 + P.e_init) * trace(tmp);
            for (int i = 0; i < 6; i++) { tmp[i] = dStrain[i] * (Tt + dT); tmp[i] += curStrain[i]; }
            const T e1 = P.e_init - (1 + P.e_init) * trace(tmp);
            const T dv = dT * trD;
            for (int i = 0; i < 6; i++)
                ddev[i] = devD[i] * dT;

            T lam1 = T(0.0), lam2 = T(0.0);
            int k1, k2 = ST_ELASTIC;
            bool reseat1 = false, reseat2 = false;
            const bool onSurface = (fabs(value(F(S, A))) <= P.TolF);
            ain1 = ain;
            if (paperRule && onSurface) {
                tmpN = normalToYield(P, S, A);
                for (int i = 0; i < 6; i++) tmp[i] = A[i] - ain[i];
                const T x1 = ddContr(tmp, tmpN);
                if (x1 < -dRev) { ain1 = A; reseat1 = true; ev(EV_RESEAT1); }
            }
            k1 = stage(S, A, Z, e0, ain1, dv, ddev, ds1, da1, dz1, dep1, lam1);
            if (k1 == ST_NONPOS_H)
                return RC_NONPOS_H;
            int rej = 0;
            if (k1 == ST_TENSION) {
                rej = TR_REJ_LOWP1;
            } else {
                for (int i = 0; i < 6; i++) {
                    S1[i] = S[i]; S1[i] += ds1[i];
                    A1[i] = A[i]; A1[i] += da1[i];
                    Z1[i] = Z[i]; Z1[i] += dz1[i];
                }
                if (!(one3 * trace(S1) + P.Presidual > 0.0)) {
                    rej = TR_REJ_LOWP1;
                } else {
                    ain2 = ain1;
                    if (paperRule && k1 == ST_PLASTIC) {
                        tmpN = normalToYield(P, S1, A1);
                        for (int i = 0; i < 6; i++) tmp[i] = A1[i] - ain1[i];
                        if (ddContr(tmp, tmpN) < -dRev) {
                            if (atMin) { ain2 = A1; reseat2 = true; ev(EV_RESEAT2); }
                            else rej = TR_REJ_REVERSAL;
                        }
                    }
                    if (rej == 0)
                        k2 = stage(S1, A1, Z1, e1, ain2, dv, ddev, ds2, da2, dz2, dep2, lam2);
                    if (k2 == ST_TENSION)
                        rej = TR_REJ_LOWP2;
                    else if (k2 == ST_NONPOS_H)
                        rej = TR_REJ_NONPOS_H;
                }
            }
            T err = T(std::numeric_limits<double>::quiet_NaN());
            if (rej == 0) {
                for (int i = 0; i < 6; i++) {
                    nS[i] = ds1[i]; nS[i] += ds2[i]; nS[i] *= 0.5; nS[i] += S[i];
                    nA[i] = da1[i]; nA[i] += da2[i]; nA[i] *= 0.5; nA[i] += A[i];
                    nZ[i] = dz1[i]; nZ[i] += dz2[i]; nZ[i] *= 0.5; nZ[i] += Z[i];
                }
                if (!(one3 * trace(nS) + P.Presidual > 0.0))
                    rej = TR_REJ_LOWP2;
                else {
                    for (int i = 0; i < 6; i++) tmp[i] = ds2[i] - ds1[i];
                    err = normContr(tmp) / fmax(2.0 * normContr(S), sigRef);
                    if (O.errorVars == 0) {
                        for (int i = 0; i < 6; i++) tmp[i] = da2[i] - da1[i];
                        err = fmax(err, normContr(tmp) / fmax(2.0 * normContr(A), 1.0));
                        for (int i = 0; i < 6; i++) tmp[i] = dz2[i] - dz1[i];
                        err = fmax(err, normContr(tmp) / fmax(2.0 * normContr(Z), 1.0));
                    }
                    if (!std::isfinite(value(err)) || !fin6(nS) || !fin6(nA) || !fin6(nZ))
                        err = T(vinf());
                    err = fmax(err, DBL_EPSILON);
                    if (err > TolE)
                        rej = TR_REJ_ERR;
                }
            }

            ainEnd = reseat2 ? ain2 : (reseat1 ? ain1 : ain);
            if (rej == 0) {
                for (int i = 0; i < 6; i++) {
                    nEe[i] = dStrain[i] * dT; nEe[i] += Ee[i];
                    tmp[i] = dep1[i]; tmp[i] += dep2[i]; tmp[i] *= 0.5; nEe[i] -= tmp[i];
                }
                const bool anyElastic = (k1 == ST_ELASTIC || k2 == ST_ELASTIC);
                const bool anyPlastic = (k1 == ST_PLASTIC || k2 == ST_PLASTIC);
                const bool bothSides = anyPlastic && !anyElastic && onSurface;
                if (!drift(nS, nA, nZ, nEe, e1, ainEnd, bothSides)) {
                    rej = TR_REJ_DRIFT;
                } else {
                    const T ratio = alphaRatio(nA, nS, e1);
                    const T ratioFixed = alphaRatio(A, nS, e1);
                    if (!(ratio <= 1.0 + kappa) && !(ratio <= ratioFixed)) {
                        if (O.alphaProject != 0 && std::isfinite(value(ratio))) {
                            project(nS, nA, nEe, e1);
                            ev(EV_PROJECT);
                            rej = -1;
                        } else {
                            rej = TR_REJ_ALPHA;
                        }
                    }
                }
            }

            if (rej > 0) {
                T q = T(0.5);
                int rc = RC_DTMIN;
                switch (rej) {
                case TR_REJ_ERR:      q = fmax(0.9 * sqrt(TolE / err), 0.1); rc = RC_DTMIN; break;
                case TR_REJ_LOWP1:
                case TR_REJ_LOWP2:    q = T(0.1); rc = RC_LOWP; break;
                case TR_REJ_NONPOS_H: q = T(0.5); rc = RC_NONPOS_H; break;
                case TR_REJ_DRIFT:    q = T(0.5); rc = RC_DRIFT; break;
                case TR_REJ_ALPHA:    q = T(0.5); rc = RC_ALPHA; break;
                case TR_REJ_REVERSAL: q = T(0.5); rc = RC_DTMIN; break;
                }
                if (!std::isfinite(value(q))) q = T(0.1);
                ev(EV_REJECT + rej);
                if (atMin)
                    return rc;
                dT = fmax(ctl(q) * dT, kDTmin);
                lastRejected = true;
                continue;
            }

            ev(EV_ACCEPT + (k1 == ST_PLASTIC ? 1 : 0) + (k2 == ST_PLASTIC ? 2 : 0));
            S = nS; A = nA; Z = nZ; Ee = nEe;
            lamSum += 0.5 * (lam1 + lam2);
            lastPlastic = (k2 == ST_PLASTIC);
            if (reseat1 || reseat2)
                ain = ainEnd;
            if (paperRule && fabs(value(F(S, A))) <= P.TolF) {
                tmpN = normalToYield(P, S, A);
                for (int i = 0; i < 6; i++) tmp[i] = A[i] - ain[i];
                const T xEnd = ddContr(tmp, tmpN);
                if (xEnd < -dRev) {
                    ain = A;
                    ev(EV_RESEAT_END);
                }
            }
            Tt += dT;
            T q = fmin(fmax(0.9 * sqrt(TolE / err), 0.1), 1.1);
            if (lastRejected)
                q = fmin(q, 1.0);
            lastRejected = false;
            dT = fmax(ctl(q) * dT, kDTmin);
            dT = fmin(dT, 1.0 - Tt);
        }
        return 0;
    }

    // ladrunoSasIntegrate, from the committed state to `next`, for a NORMAL
    // (not separated) point: the tension cutoff's separated branch and its entry
    // are not replayed (an update that ends separated hands out its own tangent).
    // ain0: alpha_in as the update starts from it (mAlpha_in_n under the paper rule,
    // integrate()'s latch otherwise).
    void integrate(const V6<T>& curS, const V6<T>& curA, const V6<T>& curZ, const V6<T>& curEe,
                   const V6<T>& ain0, const V6<T>& curStrain, const V6<T>& nextStrain, SasResult<T>& out)
    {
        substeps = 0;
        V6<T> dStrain;
        for (int i = 0; i < 6; i++)
            dStrain[i] = nextStrain[i] - curStrain[i];
        const T eN = P.e_init - (1 + P.e_init) * trace(curStrain);
        out.vr = P.e_init - (1 + P.e_init) * trace(nextStrain);
        out.code = 0;
        out.path = -1;
        out.substeps = 0;
        out.lastPlastic = false;
        out.lamSum = T(0.0);

        V6<T>& S = out.S; V6<T>& A = out.A; V6<T>& Z = out.Z; V6<T>& Ee = out.Ee; V6<T>& ain = out.ain;
        S = curS; A = curA; Z = curZ; Ee = curEe; ain = ain0;
        const bool paperRule = (O.alphaInMode == 0);

        // 0. entry
        {
            const T p0 = one3 * trace(S) + P.Presidual;
            T ta = trace(A), tz = trace(Z);
            {   // a small stored trace is taken out, not refused: the same rule as LadrunoSANISANDSasME.cpp
                const double tol = fmin(1.0e-3, fmax(1.0e-6, 10.0 * P.TolR));
                const double nA = fmax(value(normContr(A)), P.m), nZ = fmax(value(normContr(Z)), P.m);
                const bool overA = fabs(value(ta)) > 1.0e-6 * nA, overZ = fabs(value(tz)) > 1.0e-6 * nZ;
                if ((overA || overZ) && fin6(A) && fin6(Z)
                    && fabs(value(ta)) <= tol * nA && fabs(value(tz)) <= tol * nZ) {
                    for (int i = 0; i < 3; i++) {
                        if (overA) A[i] -= one3 * ta;
                        if (overZ) Z[i] -= one3 * tz;
                    }
                    ta = trace(A);
                    tz = trace(Z);
                }
            }
            if (!fin6(S) || !fin6(A) || !fin6(Z) || !fin6(ain) || !(p0 > 0.0)
                || fabs(value(ta)) > 1.0e-6 * fmax(value(normContr(A)), P.m)
                || fabs(value(tz)) > 1.0e-6 * fmax(value(normContr(Z)), P.m)) {
                out.code = RC_START_OTHER;
            }
            else if (F(S, A) > P.TolF)
                out.code = RC_START_F;
            else {
                const T r0 = alphaRatio(A, S, eN);
                if (!(r0 <= 1.0 + O.alphaEntryTol)) {
                    if (O.alphaProject != 0 && std::isfinite(value(r0)))
                        project(S, A, Ee, eN);
                    else
                        out.code = RC_START_ALPHA;
                }
            }
        }
        if (out.code != 0) {
            out.path = 7;
            return;
        }

        // 1. elastic predictor / intersection
        T a = T(0.0);
        {
            V6<T> dSe, St;
            elastic(S, dStrain, eN, out.vr, dSe);
            for (int i = 0; i < 6; i++) { St[i] = S[i]; St[i] += dSe[i]; }
            const T ft = F(St, A);
            const T pt = one3 * trace(St) + P.Presidual;
            if (!(pt < P.Presidual) && ft <= P.TolF) {
                S = St;
                for (int i = 0; i < 6; i++)
                    Ee[i] += dStrain[i];
                out.path = 0;
                ev(EV_PATH);
                out.substeps = substeps;
                return;
            }
            const T f0 = F(S, A);
            const V6<T> nY = normalToYield(P, S, A);
            if (paperRule) {
                const T pS = one3 * trace(S) + P.Presidual;
                if (f0 >= -1.0e-8 * root23 * P.m * value(pS)) {
                    V6<T> t0;
                    for (int i = 0; i < 6; i++) t0[i] = A[i] - ain[i];
                    const T x0 = ddContr(t0, nY);
                    if (x0 < -reseatDelta()) {
                        ain = A;
                        ev(EV_RESEAT_START);
                    }
                }
            }
            V6<T> Q;
            const T qs = (-one3 * (ddContr(nY, A) + root23 * P.m));
            for (int i = 0; i < 6; i++) {
                Q[i] = kI1[i] * qs;
                Q[i] += nY[i];
            }
            const T qn = normContr(Q), nd = normContr(dSe);
            if (f0 < -P.TolF) {
                a = intersect(S, A, dStrain, eN, 0.0, 1.0);
                if (a < 0.0) a = T(0.0);
                out.path = 2;
            } else if (value(ddContr(Q, dSe)) / ((value(qn) == 0 ? 1.0 : value(qn)) * (value(nd) == 0 ? 1.0 : value(nd)))
                       > (-std::sqrt(P.TolF))) {
                a = T(0.0);
                out.path = 3;
            } else {
                a = T(-1.0);
                const int ns = 64;
                V6<T> dE, St2, dS2;
                double prevA = -1.0;
                bool inside = false;
                for (int k = 1; k <= ns; k++) {
                    const double ak = (double)k / ns;
                    for (int i = 0; i < 6; i++) dE[i] = dStrain[i] * ak;
                    elastic(S, dE, eN, eN, dS2);
                    for (int i = 0; i < 6; i++) { St2[i] = S[i]; St2[i] += dS2[i]; }
                    const T fk = F(St2, A);
                    if (!inside) {
                        if (fk < -P.TolF) inside = true;
                    } else if (fk > 0.0) {
                        a = intersect(S, A, dStrain, eN, prevA, ak);
                        break;
                    }
                    prevA = ak;
                }
                if (a < 0.0) a = T(0.0);
                out.path = 4;
            }
            if (a > 0.0) {
                V6<T> dEa, dSa;
                for (int i = 0; i < 6; i++) dEa[i] = dStrain[i] * a;
                const T ea = eN - (1 + P.e_init) * trace(dEa);
                elastic(S, dEa, eN, ea, dSa);
                for (int i = 0; i < 6; i++) {
                    S[i] += dSa[i];
                    Ee[i] += dEa[i];
                }
            }
        }
        ev(EV_PATH + out.path);
        // 2. the plastic portion
        V6<T> curP;
        for (int i = 0; i < 6; i++) {
            curP[i] = dStrain[i] * a;
            curP[i] += curStrain[i];
        }
        out.code = substepLoop(S, Ee, A, Z, ain, curP, nextStrain, out.lamSum, out.lastPlastic);
        out.substeps = substeps;
    }
};

// The replay entry point (LadrunoSANISAND::ladrunoSasDualCompute): one recorded
// accepted SAS-ME update, again, in Dual<6> with the trial strain seeded.
// D (row-major 6x6, internal compression-positive Voigt, engineering shear)
// receives d sigma / d eps. Returns 0 when the value lanes reproduce the recorded
// end state bit for bit; 1 when they do not (the transcription left the executed
// path: D is not the tangent of what ran); 2 when the replay itself refused.
// *path receives the replay's path (0 = the elastic predictor).
inline int sasReplayTangent(const DualRecord& r, const SasParams& O, double* D, int* path)
{
    typedef ladruno_dual::Dual<6> T;
    V6<T> curS, curA, curZ, curEe, ain0, curE, next;
    for (int i = 0; i < 6; i++) {
        curS[i] = T(r.curS[i]); curA[i] = T(r.curA[i]); curZ[i] = T(r.curZ[i]);
        curEe[i] = T(r.curEe[i]); ain0[i] = T(r.ain[i]); curE[i] = T(r.curE[i]);
        next[i] = T::variable(r.eps[i], i);
    }
    SasKernel<T> k(r.P, O);
    SasResult<T> out;
    k.integrate(curS, curA, curZ, curEe, ain0, curE, next, out);
    if (path) *path = out.path;
    for (int i = 0; i < 6; i++)
        for (int j = 0; j < 6; j++)
            D[i*6 + j] = out.S[i].d[j];
    if (out.code != 0)
        return 2;
    auto same = [](double a, double b) { return std::memcmp(&a, &b, sizeof(double)) == 0; };
    bool ok = same(value(out.lamSum), r.DG) && same(value(out.vr), r.vr);
    for (int i = 0; i < 6; i++)
        ok = ok && same(value(out.S[i]), r.S[i]) && same(value(out.A[i]), r.A[i])
                && same(value(out.Z[i]), r.Z[i]) && same(value(out.Ee[i]), r.Ee[i])
                && same(value(out.ain[i]), r.ainEnd[i]);
    return ok ? 0 : 1;
}

} // namespace ladruno_sanisand_kernel

#endif
