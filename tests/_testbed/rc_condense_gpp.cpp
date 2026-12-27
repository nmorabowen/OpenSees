// Ladruno WP-316 (#1410): standalone gate of condenseSigma33 (LadrunoRCKernel.h) under transverse
// shear, the PlateFiber case. The production call must
//   C1  return, bit for bit, what the 25-step secant loop alone returned wherever that converged;
//   C2  converge every trial of the membrane add-on plane, including those the loop alone refused;
//   C3  report, for a dual material at a rescued root, the tangent of the condensed map (against FD);
//   C4  refuse a spatial trial only where sigma_33 jumps through zero (an independent bisection from
//       the committed eps33 says which), and hand eps33 back at the committed value;
//   C5  close a bracket on a flat, fully cracked branch to round-off (tol 1e-13);
//   C6  refuse a trial whose stress norm overflows;
//   C7  solve in Pa, on a fully cracked point (zero residual tension), what it solves in MPa.
// loopOnly() is the algorithm before WP-316, written out: it is also the mutant (it must refuse).
#include "LadrunoRCKernel.h"
#include <cstdio>
#include <cstring>
#include <random>
using namespace ladruno_rc_kernel;

static int fails = 0;
static void check(bool ok, const char* what) { if (!ok) { ++fails; printf("  FAIL %s\n", what); } }

static bool loopOnly(const Params& P, double e[6], const RCHist& in, double s[6], double D[6][6], RCHist& out)
{
    const int mode = (P.tangentMode == 3) ? 0 : P.tangentMode;
    double prev = 1.0e300;
    for (int it = 0; it < 25; it++) {
        returnMap3DMode(P, mode, e, in, s, D, out, true, 0, P.implex, 1.0);
        double m = 0.0; for (int i = 0; i < 6; i++) m += s[i]*s[i];
        m = sqrt(m);
        const double a = fabs(s[2]);
        if (a <= 1.0e-10 * (m > 1.0 ? m : 1.0)) {
            if (P.tangentMode == 3) returnMap3DMode(P, 3, e, in, s, D, out, true, 0, P.implex, 1.0);
            return true;
        }
        const double d = D[2][2];
        const double step = (fabs(d) < 1.0e-14 * P.E) ? (s[2] > 0.0 ? 1.0 : -1.0) * 1.0e-6 : s[2] / d;
        e[2] -= ((a > prev) ? 0.5 : 1.0) * step;
        prev = a;
    }
    return false;
}

// Independent of the production code: is there a CONTINUOUS root from the committed eps33 in the
// direction that unloads sigma_33? 1 yes, 0 the sign change is a jump (or there is none).
static int continuousRoot(const Params& P, const RCHist& in, const double e[6])
{
    auto f = [&](double z) { double x[6], s[6], D[6][6]; RCHist o; memcpy(x, e, sizeof x); x[2] = z;
                             returnMap3D(P, x, in, s, D, o, false); return s[2]; };
    double lo = in.strain[2], fl = f(lo), hi = lo, fh = fl, st = 1.0e-9;
    for (int k = 0; k < 32 && fl * fh > 0.0; ++k, st *= 2.0) { hi = lo - (fl > 0.0 ? st : -st); fh = f(hi); }
    if (!(fl * fh < 0.0)) return 0;
    for (int k = 0; k < 200; ++k) {
        const double m = 0.5 * (lo + hi); if (m == lo || m == hi) break;
        const double fm = f(m);
        if (fm * fl <= 0.0) { hi = m; fh = fm; } else { lo = m; fl = fm; }
    }
    return fabs(fl - fh) < 1.0e-6;
}

static Params material(int cfg, int mode)
{
    Params P;
    P.E = 30000.0; P.nu = 0.2; P.Kc = 2.0 / 3.0; P.betaFloor = 0.1; P.cdf = 0.0; P.eta = 0.0;
    P.betaOn = P.lublinerTCReduced = false; P.tangentMode = mode;
    P.interlockOn = P.interlockCyclic = P.xcrackOn = false;
    P.degKappa = 0.5; P.degSlipRef = 0.01; P.degMin = 0.1; P.shearRetMode = 0; P.shearRetFactor = 0.4;
    P.aggSize = 16.0; P.crackStrain = 0.0; P.crackSpacing = 0.0; P.lch = 0.0; P.betaSrMin = 0.01;
    P.implex = false; P.implexAlpha = 1.0; P.implexControl = false; P.implexErrTol = 0.05; P.implexTimeRedLim = 0.01;
    P.tensStiffMode = 0; P.tensStiffC = 200.0; P.tensStiffAlpha = 1.0; P.autoReg = false; P.lchRef = 1.0;
    const double te[] = {0.0, 1.0e-4, 1.0e-3}, ts[] = {0.0, 3.0, 0.5}, td[] = {0.0, 0.0, 0.9};
    const double ce[] = {0.0, 7.0e-4, 2.0e-3, 1.0e-2}, cs[] = {0.0, 24.0, 30.0, 5.0},
                 cd[] = {0.0, 0.0, 0.25, 1.0 - 5.0 / 45.0};
    buildBackbone(P.ht, P.E, te, ts, td, 3); buildBackbone(P.hc, P.E, ce, cs, cd, 4);
    setupParams(P);
    if (cfg >= 1) { P.betaOn = true; P.lublinerTCReduced = true; P.tensStiffMode = 1; P.crackGate = 1; }
    if (cfg == 2) { P.interlockOn = true; P.interlockCyclic = true; P.crackSpacing = 200.0; }
    if (cfg == 3) P.addonPlane = 1;
    return P;
}

int main()
{
    const char* name[4] = {"spine", "mcft", "mcft+interlock", "mcft spatial"};
    int jumps = 0, wrong = 0, wrongLoop = 0, dirty = 0, fdN = 0, fdRefused = 0; double fdWorst = 0.0;
    for (int cfg = 0; cfg < 4; cfg++) for (double sh : {0.0, 0.05, 0.1, 0.3, 1.0}) for (int mode : {0, 3}) {
        const Params P = material(cfg, mode);
        std::mt19937 g(1410); std::uniform_real_distribution<double> u(-1.0, 1.0);
        int n = 0, refLoop = 0, ref = 0, differ = 0, worst = 0;
        for (int path = 0; path < 60; path++) {
            RCHist h; histZero(h);
            double e[6] = {0}, d[6] = {0};
            for (int k = 0; k < 32; k++) {
                if (k % 8 == 0) for (int a = 0; a < 6; a++) d[a] = 2.4e-4 * u(g) * (a > 3 ? sh : 1.0);
                for (int a : {0, 1, 3, 4, 5}) e[a] += d[a];
                double ea[6], eb[6], sa[6], sb[6], Da[6][6], Db[6][6]; RCHist oa, ob; int it = 0;
                memcpy(ea, e, sizeof e); ea[2] = h.strain[2]; memcpy(eb, ea, sizeof ea);
                const bool ka = loopOnly(P, ea, h, sa, Da, oa);
                const bool kb = condenseSigma33(P, eb, h, sb, Db, ob, P.implex, 1.0, 1.0e-10, 25, &it);
                n++;
                if (it > worst) worst = it;
                if (ka) { if (!kb || memcmp(ea, eb, sizeof ea) || memcmp(sa, sb, sizeof sa) || memcmp(Da, Db, sizeof Da)
                              || oa.xt != ob.xt || oa.xc != ob.xc || oa.tsScale != ob.tsScale) differ++; }
                else {
                    refLoop++;
                    if (kb && mode == 3 && fdN < 400) {           // C3: condensed dual tangent vs FD
                        for (int j : {0, 1, 3, 4, 5}) {
                            double fd[2][6];
                            for (int q = 0; q < 2; q++) {
                                const double dl = q ? 5.0e-9 : 1.0e-8; double sp[2][6];
                                bool ok = true;
                                for (int z = 0; z < 2; z++) {
                                    double x[6], D[6][6]; RCHist o; memcpy(x, eb, sizeof x); x[j] += z ? -dl : dl;
                                    x[2] = eb[2]; ok = condenseSigma33(P, x, h, sp[z], D, o, P.implex, 1.0, 1.0e-12, 60) && ok;
                                }
                                for (int i = 0; i < 6; i++) fd[q][i] = ok ? (sp[0][i] - sp[1][i]) / (2.0 * dl) : 1.0e300 * (q + 1);
                            }
                            if (fd[0][0] >= 1.0e300 || fd[1][0] >= 1.0e300) { fdRefused++; continue; }
                            double gap = 0.0, err = 0.0;
                            for (int i : {0, 1, 3, 4, 5}) {
                                const double c = Db[i][j] - Db[i][2] * Db[2][j] / Db[2][2];
                                gap = fmax(gap, fabs(fd[0][i] - fd[1][i])); err = fmax(err, fabs(c - fd[1][i]));
                            }
                            if (gap < 1.0e-5 * P.E) { fdN++; fdWorst = fmax(fdWorst, err / P.E); }   // skip kinks
                        }
                    }
                }
                double eref[6]; memcpy(eref, e, sizeof e); eref[2] = h.strain[2];
                if (cfg == 3 && !ka) wrongLoop += continuousRoot(P, h, eref);
                if (!kb) { ref++; wrong += continuousRoot(P, h, eref); if (eb[2] != h.strain[2]) dirty++; break; }
                h = ob;
            }
        }
        printf("  %-15s mode %d shear %.2f: trials %5d, refused by the loop alone %4d, now %2d, differ %d, max evals %d\n",
               name[cfg], mode, sh, n, refLoop, ref, differ, worst);
        check(differ == 0, "C1 a trial the loop converges changed");
        if (cfg < 3) check(ref == 0, "C2 a membrane trial is still refused");
        if (cfg < 3 && sh >= 0.3) check(refLoop > 0, "C2 the loop alone (mutant) refuses nothing: the sweep tests nothing");
        if (cfg == 3) jumps += ref;
    }
    printf("C1/C2 sweep done\nC3 dual tangent vs FD: %d columns, worst %.2e E, %d refused\n", fdN, fdWorst, fdRefused);
    check(fdN > 100 && fdWorst < 1.0e-4 && fdRefused == 0, "C3");
    printf("C4 spatial trials refused: %d, with a continuous root %d (the loop alone: %d), eps33 not restored %d\n", jumps, wrong, wrongLoop, dirty);
    check(jumps > 0 && wrong == 0 && dirty == 0, "C4");
    check(wrongLoop > 100, "C4 the loop alone (mutant) refuses no solvable spatial trial: the check tests nothing");
    {
        int n = 0, bad = 0, worst = 0; std::mt19937 g(3); std::uniform_real_distribution<double> u(0.0, 1.0);
        Params P = material(0, 0);
        const double te[] = {0.0, 1.0e-4, 1.0e-3}, ts[] = {0.0, 3.0, 0.0}, td[] = {0.0, 0.0, 0.999999};
        buildBackbone(P.ht, P.E, te, ts, td, 3); setupParams(P);
        for (int t = 0; t < 6000; t++) {
            RCHist h, o; histZero(h); double e[6] = {0}, s[6], D[6][6], x[6];
            const double m = pow(10.0, -3.5 + 2.0 * u(g));
            e[0] = -m * u(g); e[1] = -m * u(g); e[2] = -m * u(g); e[5] = m * (u(g) - 0.5);
            for (int k = 1; k <= 4; k++) { for (int i = 0; i < 6; i++) x[i] = e[i] * k / 4; returnMap3D(P, x, h, s, D, o); h = o; }
            memcpy(x, e, sizeof x);
            if (t % 2) { x[2] += 3.0e-2 * u(g); returnMap3D(P, x, h, s, D, o); h.xt = o.xt; memcpy(x, e, sizeof x); }  // flat tail
            x[0] -= 1.0e-3 * u(g); x[5] += 1.0e-3 * (u(g) - 0.5);
            double y[6]; memcpy(y, x, sizeof y); int it = 0; n++;
            if (!condenseSigma33Bracket(P, y, h, s, D, o, false, 1.0, 1.0e-13, 0, &it)) bad += continuousRoot(P, h, x);
            if (it > worst) worst = it;
        }
        printf("C5 flat tail, tol 1e-13: %d brackets, %d solvable ones refused (round-off), max evals %d\n", n, bad, worst);
        check(bad < n / 200, "C5");
    }
    {
        int bad = 0, n = 0;
        for (double lg = 140.0; lg < 308.0; lg += 0.5) for (int q = 0; q < 8; q++) {
            const Params P = material(q & 1, 0); RCHist h, o; histZero(h); const double M = pow(10.0, lg) * (q & 2 ? -1.0 : 1.0);
            double e[6] = {M, M / 3.0, 0.0, 0.0, 0.0, q & 4 ? fabs(M) / 5.0 : 0.0}, s[6], D[6][6], m = 0.0; n++;
            const bool ok = condenseSigma33(P, e, h, s, D, o, false, 1.0);
            for (int i = 0; i < 6; i++) m = fmax(m, fabs(s[i]));
            if (ok && !(fabs(s[2]) <= 1.0e-9 * m)) bad++;
        }
        printf("C6 overflow: %d trials, %d accepted with a nonzero sigma_33\n", n, bad);
        check(bad == 0, "C6");
    }
    for (double su : {1.0, 1.0e6}) {                                // MPa, Pa
        Params P = material(0, 0); P.E *= su;
        const double te[] = {0.0, 1.0e-4, 1.0e-3}, ts[] = {0.0, 3.0*su, 0.0}, td[] = {0.0, 0.0, 1.0};
        const double ce[] = {0.0, 7.0e-4, 2.0e-3, 1.0e-2}, cs[] = {0.0, 24.0*su, 30.0*su, 5.0*su},
                     cd[] = {0.0, 0.0, 0.25, 1.0 - 5.0 / 45.0};
        buildBackbone(P.ht, P.E, te, ts, td, 3); buildBackbone(P.hc, P.E, ce, cs, cd, 4); setupParams(P);
        std::mt19937 g(9); std::uniform_real_distribution<double> u(-1.0, 1.0); int refused = 0;
        for (int path = 0; path < 300; path++) {
            RCHist h; histZero(h); double a[6] = {0}, b[6]; bool ok = true;
            for (int c = 0; c < 5 && ok; c++) {
                for (int i = 0; i < 6; i++) b[i] = c < 4 ? (i < 2 ? 5.0e-4 : 8.0e-4) * u(g) : 0.0;
                for (int k = 1; k <= 30 && ok; k++) {
                    double e[6], s[6], D[6][6]; RCHist o;
                    for (int i = 0; i < 6; i++) e[i] = a[i] + (b[i] - a[i]) * k / 30;
                    e[2] = h.strain[2]; ok = condenseSigma33(P, e, h, s, D, o, false, 1.0); h = o;
                }
                memcpy(a, b, sizeof a);
            }
            refused += !ok;
        }
        printf("C7 cyclic paths in %s: 300, refused %d\n", su > 1.0 ? "Pa" : "MPa", refused);
        check(refused == 0, "C7");
    }
    printf(fails ? "GPP CONDENSE GATE: FAIL (%d)\n" : "GPP CONDENSE GATE: PASS\n", fails);
    return fails ? 1 : 0;
}
