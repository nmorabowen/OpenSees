// WP-316 (#1410): random sweep of the sigma_33 = 0 condensation of LadrunoRCConcrete under TRANSVERSE SHEAR
// (the PlateFiber view, 5 retained strains), header-only, OpenSees-free. Written for WP-314 (PR #1411) and
// moved here when WP-316's fix was kept; rc_condense_gpp.cpp has the targeted cases.
//
// Random material options x 16 random strain steps, committed history threaded step to step. ts is the
// size of the transverse shear increments relative to the in-plane ones, mag scales the step. Per trial:
//   * the secant loop alone (loop(), the whole condensation before WP-316);
//   * the production condensation (condenseSigma33 = loop + bracket) in modes 0 and 3.
// One CELL line per (family, ts, mag):
//   loopFail  trials the loop alone gives up on
//   fail      trials production refuses; notJump: of those, how many are NOT a jump of sigma_33 (an
//             independent plain bisection down to adjacent doubles finds a root)
//   moved     loop-converged trials where production differs from the loop in any bit (eps_33, stress,
//             tangent, history, count), or refused trials that do not hand back the committed eps_33
//   mode      trials where mode 3 differs from mode 0 in the outcome, eps_33, stress or history
//   resid     bracketed trials whose final |sigma_33| is above the tolerance (its stress floor is 1e-4 E)
//   evMean/evMax  bracket evaluations; span: largest |eps_33 root - committed|
//   far       bracketed roots FARTHER from the committed eps_33 than the root the loop reaches with
//             5000 iterations; other: bracketed roots that differ from it at all
//   fd/fdOk/fdWorst  condensed dual tangent vs a central FD of the condensed map at bracketed roots
//
//   g++ -O2 -std=c++17 -ffp-contract=off -I SRC/material/nD tests/_testbed/rc_condense_sweep.cpp -o sweep
//   sweep <configurations> <5000-iteration comparison 0|1> [cell 0..19, default all]
#include "LadrunoRCKernel.h"
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>

using namespace ladruno_rc_kernel;

static const int PF[5] = {0, 1, 3, 4, 5};
static const double TOL = 1.0e-10;

static void base(Params& P)
{
    P.E = 30000.0; P.nu = 0.2; P.Kc = 2.0 / 3.0;
    P.cdf = 0.0; P.eta = 0.0; P.betaFloor = 0.1;
    P.betaOn = false; P.lublinerTCReduced = false; P.tangentMode = 0;
    P.interlockOn = false; P.interlockCyclic = false; P.shearRetMode = 0; P.shearRetFactor = 0.4;
    P.aggSize = 16.0; P.crackStrain = 0.0; P.crackSpacing = 100.0; P.lch = 0.0; P.betaSrMin = 0.01;
    P.xcrackOn = false; P.degKappa = 0.5; P.degSlipRef = 0.01; P.degMin = 0.1;
    P.implex = false; P.implexAlpha = 1.0; P.implexControl = false;
    P.implexErrTol = 0.05; P.implexTimeRedLim = 0.01;
    P.tensStiffMode = 0; P.tensStiffC = 200.0; P.tensStiffAlpha = 1.0; P.ftPeak = 0.0;
    P.autoReg = false; P.lchRef = 1.0;
    P.betaC = 170.0; P.crackedNu = -1.0; P.addonPlane = 0; P.crackGate = 0;
    P.tieRhoY = 0.0; P.tieRhoZ = 0.0; P.tieFy = 0.0; P.tieEs = 0.0; P.tieB = 0.0;
    P.crackCheck = 0; P.ccSmx = 0.0; P.ccSmt = 0.0; P.lateralNoRoot = 0;
    double Ce[4] = {0.0, 0.0007, 0.0020, 0.0100}, Cs[4] = {0.0, 24.0, 30.0, 5.0}, Cd[4] = {0.0, 0.0, 0.25, 1.0 - 5.0 / 45.0};
    double Te[4] = {0.0, 0.0001, 0.0010, 0.0040}, Ts[4] = {0.0, 3.0, 0.5, 0.05}, Td[4] = {0.0, 0.0, 1.0 - 0.5 / 5.0, 0.99};
    buildBackbone(P.hc, P.E, Ce, Cs, Cd, 4);
    buildBackbone(P.ht, P.E, Te, Ts, Td, 4);
}

// the condensation before WP-316, written out (the reference and the mutant)
static bool loop(const Params& P, double e[6], const RCHist& in, double s[6], double D[6][6], RCHist& out,
                 bool dox, int maxIt, int* iters)
{
    const int mode = (P.tangentMode == 3) ? 0 : P.tangentMode;
    double prev = 1.0e300;
    for (int it = 0; it < maxIt; ++it) {
        returnMap3DMode(P, mode, e, in, s, D, out, true, 0, dox, 1.0);
        double m = 0.0; for (int i = 0; i < 6; ++i) m += s[i] * s[i];
        m = sqrt(m);
        const double a = fabs(s[2]);
        if (a <= TOL * (m > 1.0 ? m : 1.0)) { *iters = it + 1; return true; }
        const double d = D[2][2];
        const double step = (fabs(d) < 1.0e-14 * P.E) ? (s[2] > 0.0 ? 1.0 : -1.0) * 1.0e-6 : s[2] / d;
        e[2] -= ((a > prev) ? 0.5 : 1.0) * step;
        prev = a;
    }
    *iters = maxIt;
    return false;
}

struct Res { bool ok; int it; double e[6], s[6], D[6][6]; RCHist h; };

static void put(double E[6], const double e5[5], double x)
{
    E[2] = x;
    for (int a = 0; a < 5; ++a) E[PF[a]] = e5[a];
}
static bool bits(const void* a, const void* b, size_t n) { return std::memcmp(a, b, n) == 0; }
static bool sameState(const Res& a, const Res& b, bool tangent)
{
    return bits(a.e, b.e, sizeof(a.e)) && bits(a.s, b.s, sizeof(a.s)) && bits(&a.h, &b.h, sizeof(a.h))
           && (!tangent || bits(a.D, b.D, sizeof(a.D)));
}
static bool within(const Params& P, const double s[6], double tol)
{
    double m = 0.0; for (int i = 0; i < 6; ++i) m += s[i] * s[i];
    return fabs(s[2]) <= tol * fmax(sqrt(m), fmax(1.0, 1.0e-4 * P.E));
}
// true when the sign change of sigma_33 NEAREST to the committed eps_33 (found by a uniform march of
// 1e-6) is a jump: a plain bisection ends on two adjacent doubles with no root between them.
// Production must refuse such a trial, as the loop does.
static bool isJump(const Params& P, const double e5[5], const RCHist& in, double x0, bool dox)
{
    double E[6], s[6], D[6][6]; RCHist o;
    auto f = [&](double x) { put(E, e5, x); returnMap3DMode(P, 0, E, in, s, D, o, false, 0, dox, 1.0); return s[2]; };
    double a = x0, fa = f(a), b = a;
    const double st = fa > 0.0 ? -1.0e-6 : 1.0e-6;
    for (long k = 1;; ++k) {
        b = x0 + k * st;
        if (k > 100000) return false;
        const double fb = f(b);
        if ((fb > 0.0) != (fa > 0.0)) break;
        a = b; fa = fb;
    }
    for (int k = 0; k < 400; ++k) {
        const double m = 0.5 * (a + b);
        if (m == a || m == b) return true;
        const double fm = f(m);
        if (within(P, s, TOL)) return false;
        if ((fm > 0.0) == (fa > 0.0)) a = m; else b = m;
    }
    return false;
}
// the condensed map at the oracle's tolerance, started from the committed eps_33
static bool condMap(const Params& P, const double e5[5], const RCHist& in, bool dox, double s5[5], double C[5][5])
{
    double E[6], s[6], D[6][6]; RCHist o; put(E, e5, in.strain[2]);
    if (!condenseSigma33(P, E, in, s, D, o, dox, 1.0, 1.0e-13, 25, 0)) return false;
    for (int a = 0; a < 5; ++a) {
        s5[a] = s[PF[a]];
        for (int b = 0; b < 5; ++b) C[a][b] = D[PF[a]][PF[b]] - D[PF[a]][2] * D[2][PF[b]] / D[2][2];
    }
    return true;
}

static void cell(int fam, double ts, double mag, int ncfg, bool slow)
{
    std::mt19937_64 rng(777); std::uniform_real_distribution<double> U(-1.0, 1.0);
    auto coin = [&](double p) { return (U(rng) + 1.0) * 0.5 < p; };
    long n = 0, loopFail = 0, fail = 0, notJump = 0, moved = 0, mode = 0, resid = 0, resc = 0, ev = 0, evMax = 0;
    long far = 0, other = 0, nfd = 0, fdOk = 0;
    double span = 0.0, fdWorst = 0.0;
    for (int t = 0; t < ncfg; ++t) {
        Params P; base(P);
        const bool b1 = coin(0.6), b2 = coin(0.5), b3 = coin(0.3), b4 = coin(0.5), b5 = coin(0.6), b6 = coin(0.3);
        P.betaOn = b1; P.lublinerTCReduced = b1 && b2; P.tensStiffMode = b3 ? 1 : 0;
        if (b4 && fam != 1) { P.interlockOn = true; P.interlockCyclic = b5; }
        P.implex = b6;
        if (fam == 1) { P.addonPlane = 1; P.crackGate = 1; }
        setupParams(P);
        Params P0 = P, P3 = P; P0.tangentMode = 0; P3.tangentMode = 3;
        RCHist h; std::memset(&h, 0, sizeof(h)); histZero(h);
        double e[5] = {0, 0, 0, 0, 0}, d[5] = {0, 0, 0, 0, 0};
        for (int s = 1; s <= 16; ++s) {
            if (s % 4 == 1) for (int a = 0; a < 5; ++a) d[a] = U(rng) * (a > 2 ? ts : 1.0);
            const double m = mag * 2.0e-4 * (0.3 + U(rng) + 1.0);
            for (int a = 0; a < 5; ++a) e[a] += m * d[a];
            const double x0 = h.strain[2];
            Res L, A, B; std::memset(&L, 0, sizeof(L)); std::memset(&A, 0, sizeof(A)); std::memset(&B, 0, sizeof(B));
            put(L.e, e, x0); put(A.e, e, x0); put(B.e, e, x0);
            L.ok = loop(P0, L.e, h, L.s, L.D, L.h, P.implex, 25, &L.it);
            A.ok = condenseSigma33(P0, A.e, h, A.s, A.D, A.h, P.implex, 1.0, TOL, 25, &A.it);
            B.ok = condenseSigma33(P3, B.e, h, B.s, B.D, B.h, P.implex, 1.0, TOL, 25, &B.it);
            ++n;
            if (!L.ok) ++loopFail;
            if (L.ok ? !(A.ok && A.it == L.it && sameState(A, L, true)) : (!A.ok && A.e[2] != x0)) ++moved;
            if (A.ok != B.ok || A.it != B.it || !sameState(A, B, false)) ++mode;
            if (!A.ok) { ++fail; if (!isJump(P0, e, h, x0, P.implex)) ++notJump; break; }
            if (!L.ok) {
                ++resc; ev += A.it - 25; if (A.it - 25 > evMax) evMax = A.it - 25;
                if (!within(P0, A.s, TOL) || !within(P0, B.s, TOL)) ++resid;
                const double dx = fabs(A.e[2] - x0); if (dx > span) span = dx;
                if (slow) {
                    Res S; put(S.e, e, x0);
                    if (loop(P0, S.e, h, S.s, S.D, S.h, P.implex, 5000, &S.it)) {
                        const double dS = fabs(S.e[2] - x0), sc = 1.0e-6 * (dS > 1.0e-4 ? dS : 1.0e-4);
                        if (fabs(S.e[2] - A.e[2]) > sc) { ++other; if (dx > dS + sc) ++far; }
                    }
                }
                if (resc % 7 == 0 && nfd < 400) {
                    Params Px = P3; Px.betaSrMin = 0.0;   // the exact map (the capped-crack floor is deliberate)
                    double s5[5], C[5][5], sp[5], sm[5], X[5][5], num = 0.0, den = 0.0;
                    bool g = condMap(Px, e, h, P.implex, s5, C);
                    for (int b = 0; b < 5 && g; ++b) {
                        double ep[5], em[5];
                        for (int a = 0; a < 5; ++a) ep[a] = em[a] = e[a];
                        ep[b] += 1.0e-8; em[b] -= 1.0e-8;
                        g = condMap(P0, ep, h, P.implex, sp, X) && condMap(P0, em, h, P.implex, sm, X);
                        for (int a = 0; a < 5 && g; ++a) {
                            const double fd = (sp[a] - sm[a]) / 2.0e-8, q = C[a][b] - fd;
                            num += q * q; den += C[a][b] * C[a][b];
                        }
                    }
                    if (g) {
                        const double err = sqrt(num) / (sqrt(den) + 1.0e-300);
                        ++nfd; if (err <= 1.0e-5) ++fdOk; if (err > fdWorst) fdWorst = err;
                    }
                }
            }
            if (P.implex) {                       // LadrunoRCConcrete::commitState under IMPL-EX
                RCHist oi; std::memset(&oi, 0, sizeof(oi)); double sg[6], Dd[6][6];
                returnMap3DMode(P0, 0, A.e, h, sg, Dd, oi, false, 0, false, 1.0);
                oi.xt_old = h.xt; oi.xc_old = h.xc; oi.eps1_old = h.eps1; h = oi;
            } else h = A.h;
        }
    }
    printf("CELL fam %d ts %.2f mag %.1f trials %ld loopFail %ld fail %ld notJump %ld moved %ld mode %ld resid %ld "
           "evMean %.2f evMax %ld span %.3e far %ld other %ld fd %ld fdOk %ld fdWorst %.3e\n",
           fam, ts, mag, n, loopFail, fail, notJump, moved, mode, resid, resc ? (double)ev / resc : 0.0, evMax, span,
           far, other, nfd, fdOk, fdWorst);
    fflush(stdout);
}

int main(int argc, char** argv)
{
    const int ncfg = argc > 1 ? atoi(argv[1]) : 400;
    const bool slow = argc > 2 && atoi(argv[2]) != 0;    // the 5000-iteration comparison (far / other)
    const int only = argc > 3 ? atoi(argv[3]) : -1;      // one cell, so that a caller can run them side by side
    const double T[5] = {0.0, 0.05, 0.1, 0.3, 1.0};
    for (int c = 0; c < 20; ++c)
        if (only < 0 || only == c) cell(c / 10, T[c % 5], (c / 5) % 2 ? 3.0 : 1.0, ncfg, slow);
    return 0;
}
