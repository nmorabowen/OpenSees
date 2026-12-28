// Ladruno WP-326: standalone gate of -betaPastPeak hold in LadrunoRCKernel.h. Plane stress through condenseSigma33, the path the PlaneStress
// view takes.
//   H1  a strut in uniform cracking: up to the step that passes the peak of the crushing curve the stress is the one without the
//       option bit for bit, so the largest stress is the same up to that step; past it beta keeps the value of the peak.
//   H2  oracle on random walks, membrane and spatial add-on plane: beta recomputed here from e1 and the committed threshold, and the
//       held value never changes.
//   H3  the held value does not depend on the step size, if the step that passes the peak starts on the surface.
//   H4  dual tangent against central differences, before, on and after the step that passes the peak. States at a corner are left out
//       and counted.
//   H5  no jump: the largest stress change in one step falls with the step.
//   H6  concrete that never reaches the peak is untouched bit for bit, and so is concrete that passes it before it has cracked
//       enough for the formula to give less than 1 (else it would stay stronger than undamaged concrete).
//   H7  that path by itself: pressed past the peak, let go, then cracked and pressed along the crack.
//   H8  second oracle: a point that holds a value answers as the same material without the option and with -betaFloor at that value.
//       Stress and tangent bit for bit, in tangent modes 0 to 3, implicit and in the explicit pass of IMPL-EX, on both planes.
//   H9  IMPL-EX: in the explicit pass beta does not depend on the trial strain, also on the step that passes the peak, and the
//       explicit stress closes on the implicit one as the step falls.
//   H10 the switch at 0.8 + C e1 = 1, pinned as it is: just below nothing is held, just above a value near 1.
//   H11 a step that starts inside the surface (reloading): the held value closes on that of small steps.
#include "LadrunoRCKernel.h"
#include <cstdio>
#include <random>
using namespace ladruno_rc_kernel;

static int fails = 0;
static void check(bool ok, const char* what) { if (!ok) { ++fails; printf("  FAIL %s\n", what); } }
static const double XP = 2.0e-3;      // abscissa of the peak of the crushing curve below

static Params material(int hold, int ts = 0, int spatial = 0)
{
    Params P;
    P.E = 30000.0; P.nu = 0.2; P.Kc = 2.0 / 3.0; P.betaFloor = 0.1; P.cdf = 0.0; P.eta = 0.0;
    P.betaOn = P.lublinerTCReduced = true; P.betaC = 170.0; P.tangentMode = 0; P.betaPastPeak = hold;
    P.interlockOn = P.interlockCyclic = P.xcrackOn = false; P.addonPlane = spatial;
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
static double e1at(const double* e, int spatial) { return spatial ? fmax(e1of(e), e[2]) : e1of(e); }      // no shear out of the plane here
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
    double w2 = 0.0, w4[3] = {0, 0, 0}; int n = 0, held = 0, uncracked = 0, nt[3] = {0, 0, 0}, never = 0, refused = 0, corner = 0, twins = 0, unlike = 0, heldOut = 0, both = 0; bool frozen = true, untouched = true;
    for (int walk = 0; walk < 800; ++walk) {
        const int ts = walk % 2, sp3 = (walk / 2) % 2; Point A(material(1, ts, sp3)), B(material(0, ts, sp3)); double x = 0.0, y = 0.0, gm = 0.0, hold = 0.0;
        for (int leg = 0; leg < 5; ++leg) {
            const double big = (walk % 5 == 4) ? 6.0e-4 : 5.0e-3, X = big * (0.2 + u(g)), Y = big * (u(g) - 0.4), G = 1.5 * big * u(g), x0 = x, y0 = y, g0 = gm; const int N = 50;
            for (int i = 1; i <= N; ++i) {
                x = x0 + (X - x0) * i / N; y = y0 + (Y - y0) * i / N; gm = g0 + (G - g0) * i / N;
                const RCHist before = A.h;
                const bool okA = A.go(x, y, gm), okB = B.go(x, y, gm); refused += okA != okB; both += !okA && !okB; if (!okA || !okB) { leg = 9; break; }
                const double live = formula(e1at(A.e, sp3)), a = (A.h.xc > XP) ? (XP - before.xc) / (A.h.xc - before.xc) : 0.0;
                const bool passes = before.xc <= XP && A.h.xc > XP;
                if (passes) { hold = formula(before.eps1 + a * (e1at(A.e, sp3) - before.eps1)); if (hold == 1.0) { hold = 0.0; ++uncracked; } }
                else if (hold > 0.0 && A.h.betaHold != before.betaHold) frozen = false;
                w2 = fmax(w2, fabs(A.h.beta - fmax(live, hold))); ++n; if (hold > live) { ++held; heldOut += sp3; }
                if (A.h.betaHold > 0.0 && i % 5 == 2) {                       // H8
                    double e[6], s1[6], s2[6], D1[6][6], D2[6][6]; RCHist q1, q2;
                    for (int k = 0; k < 6; ++k) e[k] = A.e[k];
                    e[0] += 4.0e-5; e[1] -= 3.0e-5; e[2] += 1.0e-5; e[3] += 5.0e-5;
                    RCHist from = A.h; from.xt_old = before.xt; from.xc_old = before.xc; from.eps1_old = before.eps1;
                    for (int mode = 0; mode < 4; ++mode) for (int ex = 0; ex < 2; ++ex) {
                        Params Q = A.P, R = A.P; Q.tangentMode = R.tangentMode = mode; Q.implex = R.implex = ex == 1; R.betaPastPeak = 0; R.betaFloor = A.h.betaHold;
                        returnMap3D(Q, e, from, s1, D1, q1, true, 0, ex == 1, 1.0); returnMap3D(R, e, from, s2, D2, q2, true, 0, ex == 1, 1.0);
                        bool like = q1.beta == q2.beta; ++twins;
                        for (int k = 0; k < 6; ++k) { like = like && s1[k] == s2[k]; for (int m = 0; m < 6; ++m) like = like && D1[k][m] == D2[k][m]; }
                        if (!like) ++unlike;
                    }
                }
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
                    if (!kink) { w4[kind] = fmax(w4[kind], num / den); ++nt[kind]; } else ++corner;
                }
            }
        }
    }
    printf("H2 %d states, %d held (%d of them on the spatial plane), worst beta against the oracle %.1e | H4 tangents before, on, after the peak: %d %d %d, worst %.1e %.1e %.1e, %d corners left out | H6 %d states without a held value, %d walks passed the peak uncracked | %d walks refused at the same step with and without the option (tension stiffening on the spatial plane), %d with one only\n",
           n, held, heldOut, w2, nt[0], nt[1], nt[2], w4[0], w4[1], w4[2], corner, never, uncracked, both, refused);
    printf("H8 %d twins with the floor at the held value, %d differ\n", twins, unlike);
    check(w2 < 1.0e-12 && held > 5000 && heldOut > 2000 && frozen, "H2"); check(twins > 20000 && unlike == 0, "H8"); check(10 * corner < nt[0] + nt[1] + nt[2], "H4 leaves out too much"); check(untouched && never > 10000 && uncracked > 20, "H6"); check(refused == 0 && both < 40, "a walk was refused");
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
    // H9: the path of H3, committed as LadrunoRCConcrete::commitState does it (implicit pass, then n becomes n-1)
    {
        double gap[2] = {0.0, 0.0}; int trials = 0, moved = 0, passing = 0; bool ok = true;
        for (int lev = 0; lev < 2; ++lev) {
            const int N = lev ? 5000 : 250; Params P = material(1); P.implex = true; RCHist h, o; histZero(h); double pe[3] = {0, 0, 0};
            for (int k = 1; k < 6; ++k) for (int i = 1; i <= N; ++i) {
                double q[3], e[6] = {0, 0, 0, 0, 0, 0}, sx[6], si[6], D[6][6]; for (int m = 0; m < 3; ++m) q[m] = path[k-1][m] + (path[k][m] - path[k-1][m]) * i / N;
                e[0] = q[0]; e[1] = q[1]; e[2] = h.strain[2]; e[3] = q[2]; ok = condenseSigma33(P, e, h, sx, D, o, true, 1.0) && ok; const double b0 = o.beta;
                const bool passes = h.betaHold == 0.0 && o.betaHold != 0.0;
                if (passes || i % 25 == 0) for (int m = 0; m < 3; ++m) {
                    double z[6] = {pe[0], pe[1], h.strain[2], pe[2], 0, 0}, s[6]; RCHist w; z[m == 2 ? 3 : m] += 2.0 * (q[m] - pe[m]) + 1.0e-4;
                    returnMap3D(P, z, h, s, D, w, false, 0, true, 1.0); ++trials; passing += passes; moved += w.beta != b0;
                }
                e[2] = h.strain[2]; ok = condenseSigma33(P, e, h, si, D, o, false, 1.0) && ok;
                for (int m = 0; m < 4; ++m) gap[lev] = fmax(gap[lev], fabs(sx[m] - si[m]));
                o.xt_old = h.xt; o.xc_old = h.xc; o.eps1_old = h.eps1; h = o; for (int m = 0; m < 3; ++m) pe[m] = q[m];
            }
        }
        printf("H9 explicit pass: beta moved with the trial strain in %d of %d trials, %d of them on the step that passes the peak | largest gap to the implicit stress %.4f and %.4f MPa with 250 and 5000 steps a leg\n", moved, trials, passing, gap[0], gap[1]);
        check(ok && moved == 0 && trials > 1000 && passing > 0 && gap[1] < 0.2 * gap[0] && gap[1] < 0.05, "H9");
    }
    // H10: C = 170, so the limit is e1 = 0.2 / 170 = 1.1765e-3
    {
        double v[2]; for (int m = 0; m < 2; ++m) { Point A(material(1)); const double x = m ? 1.180e-3 : 1.173e-3; bool ok = true;
            for (int i = 1; i <= 100; ++i) ok = A.go(x * i / 100, 0.0, 0.0) && ok;
            for (int i = 1; i <= 1000; ++i) ok = A.go(x, -4.0e-3 * i / 1000, 0.0) && ok; v[m] = A.h.betaHold; check(ok, "H10 refused"); }
        printf("H10 e1 at the peak 1.173e-3: state %g; 1.180e-3: held %.4f\n", v[0], v[1]); check(v[0] == -1.0 && v[1] > 0.99 && v[1] < 1.0, "H10");
    }
    // H11
    {
        double v[3]; const int S[3] = {10, 200, 20000};
        for (int m = 0; m < 3; ++m) { Point A(material(1)); bool ok = true;
            for (int i = 1; i <= 200; ++i) ok = A.go(2.0e-3 * i / 200, -1.5e-3 * i / 200, 0.0) && ok;
            for (int i = 1; i <= 200; ++i) ok = A.go(2.0e-3, -1.5e-3 * (200 - i) / 200, 0.0) && ok;
            for (int i = 1; i <= S[m]; ++i) ok = A.go(2.0e-3 + 6.0e-3 * i / S[m], -4.0e-3 * i / S[m], 0.0) && ok;
            v[m] = A.h.betaHold; check(ok, "H11 refused"); }
        printf("H11 reloading from inside, held with 10, 200, 20000 steps: %.4f %.4f %.4f\n", v[0], v[1], v[2]);
        check(v[2] > 0.0 && fabs(v[0] / v[2] - 1.0) < 0.05 && fabs(v[1] / v[2] - 1.0) < 2.0e-3, "H11");
    }
    printf(fails ? "GATE FAIL\n" : "GATE PASS\n");
    return fails ? 1 : 0;
}
