// Ladruno WP-326: standalone gate of -betaPastPeak hold and -crackOpening net in LadrunoRCKernel.h. Plane stress through condenseSigma33, the path the
// PlaneStress view takes.
//   H1  a strut in uniform cracking: up to the step that passes the peak of the crushing curve the stress is the one without the
//       option bit for bit, so the largest stress is the same up to that step; past it beta keeps the value of the peak.
//   H2  oracle on random walks: beta recomputed here from e1 and the committed threshold, and the held value never changes.
//   H3  the held value does not depend on the step size.
//   H4  dual tangent against central differences, before, on and after the step that passes the peak.
//   H5  no jump: the largest stress change in one step falls with the step.
//   H6  concrete that never reaches the peak is untouched bit for bit, and so is concrete that passes it before it has cracked
//       enough for the formula to give less than 1 (else it would stay stronger than undamaged concrete).
//   H7  that path by itself: pressed past the peak, let go, then cracked and pressed along the crack.
//   N1  net opening, with -crackShearLaw vc: bit for bit the total opening until a strut is shorter than the peak strain.
//   N2  the width it reports is the largest net opening of crack 1 (oracle), and the limit is never lower than with the total one.
//   N3  dual tangent of vc with the net opening against central differences.
#include "LadrunoRCKernel.h"
#include <cstdio>
#include <random>
using namespace ladruno_rc_kernel;

static int fails = 0;
static void check(bool ok, const char* what) { if (!ok) { ++fails; printf("  FAIL %s\n", what); } }
static const double XP = 2.0e-3;      // abscissa of the peak of the crushing curve below

static Params material(int hold, int ts = 0, int vc = 0, int net = 0)
{
    Params P;
    P.E = 30000.0; P.nu = 0.2; P.Kc = 2.0 / 3.0; P.betaFloor = 0.1; P.cdf = 0.0; P.eta = 0.0;
    P.betaOn = P.lublinerTCReduced = true; P.betaC = 170.0; P.tangentMode = 0; P.betaPastPeak = hold;
    P.interlockOn = vc == 1; P.interlockCyclic = P.xcrackOn = false; P.crackShearLaw = vc; P.crackOpening = net;
    P.degKappa = 0.5; P.degSlipRef = 0.01; P.degMin = 0.1; P.shearRetMode = 0; P.shearRetFactor = 0.4;
    P.aggSize = 19.0; P.crackStrain = 0.0; P.crackSpacing = 150.0; P.lch = 0.0; P.betaSrMin = 0.0;
    P.implex = false; P.implexAlpha = 1.0; P.implexControl = false; P.implexErrTol = 0.05; P.implexTimeRedLim = 0.01;
    P.tensStiffMode = ts; P.tensStiffC = 200.0; P.tensStiffAlpha = 1.0; P.autoReg = false; P.lchRef = 1.0;
    P.crackedNu = 0.0; P.crackGate = 1;
    const double te[] = {0.0, 0.67e-4, 5.0e-4, 4.0e-3}, tss[] = {0.0, 2.01, 0.4, 0.01}, td[] = {0.0, 0.0, 0.95, 0.9995};
    const double ce[] = {0.0, 7.0e-4, XP, 1.0e-2}, cs[] = {0.0, 20.0, 30.0, 5.0}, cd[] = {0.0, 0.0, 0.25, 1.0 - 5.0 / 45.0};
    buildBackbone(P.ht, P.E, te, tss, td, 4); buildBackbone(P.hc, P.E, ce, cs, cd, 4);
    setupParams(P);
    return P;
}

struct Point {
    Params P; RCHist h, o; double e[6], s[6], D[6][6];
    explicit Point(const Params& q) : P(q) { histZero(h); o = h; for (int i = 0; i < 6; ++i) e[i] = s[i] = 0.0; }
    bool go(double x, double y, double g) { e[0] = x; e[1] = y; e[3] = g; e[4] = e[5] = 0.0; e[2] = h.strain[2];
        const bool ok = condenseSigma33(P, e, h, s, D, o, false, 1.0); if (ok) h = o; return ok; }
};
static double e1of(const double* e) { const double r = hypot(0.5 * (e[0] - e[1]), 0.5 * e[3]); return fmax(0.0, 0.5 * (e[0] + e[1]) + r); }
static double formula(double e1) { return fmin(1.0, fmax(0.1, 1.0 / (0.8 + 170.0 * e1))); }

int main()
{
    // H1
    {
        Point A(material(1)), B(material(0)); double pa = 0.0, pb = 0.0, atPeak = 0.0; bool same = true, ok = true, kept = true; int past = 0;
        for (int i = 1; i <= 4000; ++i) {
            const double y = -8.0e-3 * i / 4000, x = 1.5 * -y;                      // tension across the strut grows with the shortening
            ok = A.go(x, y, 0.0) && B.go(x, y, 0.0) && ok;
            if (!(B.h.xc > XP)) { for (int a = 0; a < 6; ++a) same = same && A.s[a] == B.s[a]; atPeak = B.h.beta; }
            else { ++past; kept = kept && fabs(A.h.beta - atPeak) < 2.0e-3 && A.h.beta >= B.h.beta; }
            pa = fmax(pa, -A.s[1]); pb = fmax(pb, -B.s[1]);
        }
        printf("H1 peak %.6f with, %.6f without; beta at the peak %.4f, at the end %.4f with and %.4f without\n", pa, pb, atPeak, A.h.beta, B.h.beta);
        check(ok && same && fabs(pa / pb - 1.0) < 1.0e-4 && past > 1000 && kept && B.h.beta < 0.6 * atPeak, "H1");
    }
    // H2, H4, H6
    std::mt19937 g(326); std::uniform_real_distribution<double> u(-1.0, 1.0);
    double w2 = 0.0, w4[3] = {0, 0, 0}; int n = 0, held = 0, uncracked = 0, nt[3] = {0, 0, 0}, never = 0, refused = 0; bool frozen = true, untouched = true;
    for (int walk = 0; walk < 800; ++walk) {
        const int ts = walk % 2; Point A(material(1, ts)), B(material(0, ts)); double x = 0.0, y = 0.0, gm = 0.0, hold = 0.0;
        for (int leg = 0; leg < 5; ++leg) {
            const double big = (walk % 5 == 4) ? 6.0e-4 : 5.0e-3, X = big * (0.2 + u(g)), Y = big * (u(g) - 0.4), G = 1.5 * big * u(g), x0 = x, y0 = y, g0 = gm; const int N = 50;
            for (int i = 1; i <= N; ++i) {
                x = x0 + (X - x0) * i / N; y = y0 + (Y - y0) * i / N; gm = g0 + (G - g0) * i / N;
                const RCHist before = A.h;
                if (!A.go(x, y, gm) || !B.go(x, y, gm)) { ++refused; leg = 9; break; }
                const double live = formula(e1of(A.e)), a = (A.h.xc > XP) ? (XP - before.xc) / (A.h.xc - before.xc) : 0.0;
                const bool passes = before.xc <= XP && A.h.xc > XP;
                if (passes) { hold = formula(before.eps1 + a * (e1of(A.e) - before.eps1)); if (hold == 1.0) { hold = 0.0; ++uncracked; } }
                else if (hold > 0.0 && A.h.betaHold != before.betaHold) frozen = false;
                w2 = fmax(w2, fabs(A.h.beta - fmax(live, hold))); ++n; if (hold > live) ++held;
                if (hold == 0.0) { ++never; for (int k = 0; k < 6; ++k) untouched = untouched && A.s[k] == B.s[k]; }
                const int kind = passes ? 1 : (hold > 0.0 ? 2 : 0);
                if (passes || i % 10 == 3) {
                    Params Q = A.P; Q.tangentMode = 3; double e[6], sv[6], sp[6], sm[6], Dd[6][6], Dx[6][6]; RCHist q;
                    for (int k = 0; k < 6; ++k) e[k] = A.e[k];
                    e[0] += 3.0e-6; e[2] -= 4.0e-6; e[3] += 5.0e-6;
                    const RCHist& from = passes ? before : A.h;
                    returnMap3D(Q, e, from, sv, Dd, q, true); double num = 0.0, den = 0.0; bool kink = false;
                    for (int k = 0; k < 6; ++k) { double err[2];
                        for (int lev = 0; lev < 2; ++lev) { const double d = lev ? 2.5e-10 : 5.0e-10; double ep[6], em[6]; for (int m = 0; m < 6; ++m) ep[m] = em[m] = e[m]; ep[k] += d; em[k] -= d;
                            returnMap3D(A.P, ep, from, sp, Dx, q, false); returnMap3D(A.P, em, from, sm, Dx, q, false); err[lev] = 0.0;
                            for (int m = 0; m < 6; ++m) { err[lev] = fmax(err[lev], fabs((sp[m] - sm[m]) / (2 * d) - Dd[m][k])); if (fabs(sp[m] - 2 * sv[m] + sm[m]) / d > 1.0) kink = true; } }
                        num = fmax(num, fmin(err[0], err[1])); for (int m = 0; m < 6; ++m) den = fmax(den, fabs(Dd[m][k])); }
                    if (!kink) { w4[kind] = fmax(w4[kind], num / den); ++nt[kind]; }
                }
            }
        }
    }
    printf("H2 %d states, %d held, worst beta against the oracle %.1e | H4 tangents before, on, after the peak: %d %d %d, worst %.1e %.1e %.1e | H6 %d states without a held value, %d walks passed the peak uncracked | %d refused\n",
           n, held, w2, nt[0], nt[1], nt[2], w4[0], w4[1], w4[2], never, uncracked, refused);
    check(w2 < 1.0e-12 && held > 5000 && frozen, "H2"); check(untouched && never > 10000 && uncracked > 20, "H6"); check(refused == 0, "a walk was refused");
    check(nt[0] > 500 && nt[1] > 100 && nt[2] > 500 && w4[0] < 1.0e-4 && w4[1] < 1.0e-4 && w4[2] < 1.0e-4, "H4");

    // H3, H5: crush while the crack opens, close, reverse the shear, crush again
    const double path[][3] = { {0,0,0}, {3.0e-3,-2.5e-3,1.0e-3}, {9.0e-3,-4.0e-3,6.0e-3}, {1.0e-3,-3.0e-3,0}, {4.0e-3,-1.0e-3,-9.0e-3}, {0,-6.0e-3,-2.0e-3} };
    double hv[3], big[3];
    for (int lev = 0; lev < 3; ++lev) {
        const int N = lev == 0 ? 50 : lev == 1 ? 1000 : 8000; Point A(material(1)); double pr[3] = {0, 0, 0}; big[lev] = 0.0;
        for (int k = 1; k < 6; ++k) for (int i = 1; i <= N; ++i) { double q[3]; for (int m = 0; m < 3; ++m) q[m] = path[k-1][m] + (path[k][m] - path[k-1][m]) * i / N;
            if (!A.go(q[0], q[1], q[2])) { check(false, "H5 refused"); break; }
            big[lev] = fmax(big[lev], hypot(hypot(A.s[0] - pr[0], A.s[1] - pr[1]), A.s[3] - pr[2])); pr[0] = A.s[0]; pr[1] = A.s[1]; pr[2] = A.s[3]; }
        hv[lev] = A.h.betaHold;
    }
    printf("H3 held beta with 50, 1000, 8000 steps a leg: %.5f %.5f %.5f | H5 largest change in one step %.3f %.4f %.4f MPa\n", hv[0], hv[1], hv[2], big[0], big[1], big[2]);
    check(hv[2] > 0.0 && fabs(hv[0] / hv[2] - 1.0) < 1.0e-2 && fabs(hv[1] / hv[2] - 1.0) < 1.0e-4, "H3"); check(big[2] < 0.2 * big[1], "H5");

    // H7
    {
        Point A(material(1)), B(material(0)); bool same = true, ok = true; double top = 0.0;
        const double q[][2] = { {0, 0}, {0.2e-3, -4.0e-3}, {0.0, -1.0e-3}, {1.0e-2, -1.0e-3}, {1.0e-2, -6.0e-3} };
        for (int k = 1; k < 5; ++k) for (int i = 1; i <= 400; ++i) {
            const double x = q[k-1][0] + (q[k][0] - q[k-1][0]) * i / 400, y = q[k-1][1] + (q[k][1] - q[k-1][1]) * i / 400;
            ok = A.go(x, y, 0.0) && B.go(x, y, 0.0) && ok; for (int m = 0; m < 6; ++m) same = same && A.s[m] == B.s[m]; if (k == 4) top = fmax(top, -A.s[1]); }
        printf("H7 crushed first, cracked after: state %g, beta %.3f, strength along the crack %.2f MPa\n", A.h.betaHold, A.h.beta, top);
        check(ok && same && A.h.betaHold == -1.0 && A.h.beta < 0.5, "H7");
    }
    // N1 to N3
    {
        double wo = 0.0, wt = 0.0; int before = 0, after = 0, seen = 0, tan = 0, weaker = 0, lifted = 0; bool same = true;
        for (int walk = 0; walk < 300; ++walk) {
            Point A(material(1, walk % 2, 1, 1)), B(material(1, walk % 2, 1, 0)); double x = 0.0, y = 0.0, gm = 0.0, wmax = 0.0; bool crushed = false;
            for (int leg = 0; leg < 5; ++leg) {
                const double X = 5.0e-3 * (0.2 + u(g)), Y = 5.0e-3 * (u(g) - 0.4), G = 7.5e-3 * u(g), x0 = x, y0 = y, g0 = gm; const int N = 50;
                for (int i = 1; i <= N; ++i) {
                    x = x0 + (X - x0) * i / N; y = y0 + (Y - y0) * i / N; gm = g0 + (G - g0) * i / N;
                    const RCHist from = A.h; if (!A.go(x, y, gm) || !B.go(x, y, gm)) { check(false, "N refused"); leg = 9; break; }
                    const double k = e1of(A.e) - x - y; crushed = crushed || k > XP;
                    if (!crushed) { ++before; for (int m = 0; m < 6; ++m) same = same && A.s[m] == B.s[m]; }
                    else ++after;
                    if (A.h.cracked > 0.5) {
                        const double c = A.h.crackC, s = A.h.crackS, en = x*c*c + y*s*s + gm*c*s;      // cracked Poisson ratio 0: the opening is the strain
                        wmax = fmax(wmax, 150.0 * fmax(0.0, fmax(0.0, en) - fmax(0.0, k - XP)));
                        ++seen; wo = fmax(wo, fabs(A.h.wmax - wmax));
                    }
                    if (i % 10 == 3) {
                        Params Q = A.P; Q.tangentMode = 3; double e[6], sv[6], sp[6], sm[6], Dd[6][6], Dx[6][6]; RCHist q;
                        for (int m = 0; m < 6; ++m) e[m] = A.e[m]; e[0] += 3.0e-6; e[2] -= 4.0e-6; e[3] += 5.0e-6;
                        returnMap3D(Q, e, A.h, sv, Dd, q, true); double num = 0.0, den = 0.0; bool kink = false;
                        for (int n1 = 0; n1 < 6; ++n1) { double err[2];
                            for (int lev = 0; lev < 2; ++lev) { const double d = lev ? 2.5e-10 : 5.0e-10; double ep[6], em[6]; for (int m = 0; m < 6; ++m) ep[m] = em[m] = e[m]; ep[n1] += d; em[n1] -= d;
                                returnMap3D(A.P, ep, A.h, sp, Dx, q, false); returnMap3D(A.P, em, A.h, sm, Dx, q, false); err[lev] = 0.0;
                                for (int m = 0; m < 6; ++m) { err[lev] = fmax(err[lev], fabs((sp[m] - sm[m]) / (2 * d) - Dd[m][n1])); if (fabs(sp[m] - 2 * sv[m] + sm[m]) / d > 1.0) kink = true; } }
                            num = fmax(num, fmin(err[0], err[1])); for (int m = 0; m < 6; ++m) den = fmax(den, fabs(Dd[m][n1])); }
                        if (!kink) { wt = fmax(wt, num / den); ++tan; }
                        // the same strain step from the same state with both openings: the net one keeps at least as much shear
                        Params R = A.P; R.crackOpening = 0; returnMap3D(A.P, e, A.h, sp, Dx, q, false); const double bn = q.betaSr; returnMap3D(R, e, A.h, sm, Dx, q, false);
                        if (bn < q.betaSr - 1.0e-12) ++weaker; if (bn > q.betaSr + 1.0e-6) ++lifted;
                    }
                }
            }
        }
        printf("N1 %d states before crushing | N2 %d after, width against the oracle in %d states %.1e mm, limit lower %d times, higher %d times | N3 %d tangents, worst %.1e\n", before, after, seen, wo, weaker, lifted, tan, wt);
        check(same && before > 5000 && after > 20000, "N1"); check(seen > 20000 && wo < 1.0e-9 && weaker == 0 && lifted > 100, "N2"); check(tan > 3000 && wt < 1.0e-4, "N3");
    }
    printf(fails ? "GATE FAIL\n" : "GATE PASS\n");
    return fails ? 1 : 0;
}
