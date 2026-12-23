// Ladruno WP-316: standalone gate of the tension-stiffening onset scale (crackGate = damage, membrane
// plane) of LadrunoRCKernel.h. s = min(1, q_on / sigma_ts(e1_on)) is frozen for the rest of the run,
// so it must be the value AT the crack, whatever the step or the path. The oracle never reads the
// kernel's own onset code: it runs the map with tension stiffening off, bisects the fraction of the
// strain increment at which the threshold passes the backbone peak and e1 passes crackStrain, and
// forms q / sigma_ts there.
//   O1  random non-proportional steps from committed states (with and without compressive plasticity,
//       with transverse shear): tsScale is the oracle's; a step that ends at the onset injects nothing.
//   O2  the state where the tensile damage factor used to be applied to the compressive part too: the
//       bare stress along p1 is compressive, so the floor stays shut.
//   O3  axial compression held, then shear in one step or in many: same tsScale. A backbone that yields
//       before its peak keeps the step dependence of the damage integration itself (below 0.04).
//   O4  -implex: before the floor has opened the explicit pass returns the bare stress, continuous to
//       zero on unloading, and the implicit commit freezes the tsScale of the implicit material.
//   O6  -dualTangent on the step that opens the floor against central differences of the map.
//   O5  a point cracked earlier with the floor shut (q <= 0): the end-of-step q opens it.
#include "LadrunoRCKernel.h"
#include <cstdio>
#include <cstring>
#include <random>
using namespace ladruno_rc_kernel;

static int fails = 0;
static void check(bool ok, const char* what) { if (!ok) { ++fails; printf("  FAIL %s\n", what); } }

static Params material(int bb)
{
    Params P;
    P.E = 30000.0; P.nu = 0.2; P.Kc = 2.0 / 3.0; P.betaFloor = 0.1; P.cdf = 0.0; P.eta = 0.0;
    P.betaOn = P.lublinerTCReduced = false; P.tangentMode = 0;
    P.interlockOn = P.interlockCyclic = P.xcrackOn = false;
    P.degKappa = 0.5; P.degSlipRef = 0.01; P.degMin = 0.1; P.shearRetMode = 0; P.shearRetFactor = 0.4;
    P.aggSize = 16.0; P.crackStrain = 0.0; P.crackSpacing = 0.0; P.lch = 0.0; P.betaSrMin = 0.01;
    P.implex = false; P.implexAlpha = 1.0; P.implexControl = false; P.implexErrTol = 0.05; P.implexTimeRedLim = 0.01;
    P.tensStiffMode = 1; P.tensStiffC = 200.0; P.tensStiffAlpha = 1.0; P.autoReg = false; P.lchRef = 1.0;
    P.crackGate = 1;
    const double te0[] = {0.0, 1.0e-4, 1.0e-3}, ts0[] = {0.0, 3.0, 0.5}, td0[] = {0.0, 0.0, 0.9};
    const double te1[] = {0.0, 0.9e-4, 1.5e-4, 1.0e-3}, ts1[] = {0.0, 2.7, 3.0, 0.5}, td1[] = {0.0, 0.0, 0.0, 0.9};
    const double ce[] = {0.0, 7.0e-4, 2.0e-3, 1.0e-2}, cs[] = {0.0, 24.0, 30.0, 5.0},
                 cd[] = {0.0, 0.0, 0.25, 1.0 - 5.0 / 45.0};
    if (bb) buildBackbone(P.ht, P.E, te1, ts1, td1, 4); else buildBackbone(P.ht, P.E, te0, ts0, td0, 3);
    buildBackbone(P.hc, P.E, ce, cs, cd, 4);
    setupParams(P);
    return P;
}

struct Bare { double q, sts, e1, xt; bool open; };

static Bare bareAt(const Params& P, const RCHist& in, const double e[6])
{
    Params B = P; B.tensStiffMode = 0; B.implex = false;
    double s[6], D[6][6]; RCHist o;
    returnMap3D(B, e, in, s, D, o, false);
    double p[2]; int dg = 0; Bare r;
    r.e1 = eps1FromMembrane(e[0], e[1], e[3], p, &dg);
    r.q = dg ? 0.5 * (s[0] + s[1]) : p[0]*p[0]*s[0] + p[1]*p[1]*s[1] + 2.0*p[0]*p[1]*s[3];
    double ds = 0.0; r.sts = tensStiff(r.e1, P.tensStiffMode, P.ftPeak, P.tensStiffC, P.tensStiffAlpha, &ds);
    r.xt = o.xt; r.open = o.xt > backbonePeakAbscissa(P.ht) && r.e1 >= P.crackStrain;
    return r;
}

// the oracle scale of the step in -> e (which must end open), and the fraction of the onset
static double oracle(const Params& P, const RCHist& in, const double e[6], double* frac)
{
    double lo = 0.0, hi = 1.0, x[6]; Bare b = bareAt(P, in, e);
    for (int k = 0; k < 60; ++k) {
        const double m = 0.5 * (lo + hi);
        for (int i = 0; i < 6; ++i) x[i] = in.strain[i] + m * (e[i] - in.strain[i]);
        const Bare bm = bareAt(P, in, x);
        if (bm.open) { hi = m; b = bm; } else lo = m;
    }
    *frac = hi;
    return b.q > 0.0 ? fmin(1.0, b.q / b.sts) : -1.0;
}

int main()
{
    // O1
    std::mt19937 g(316); std::uniform_real_distribution<double> u(-1.0, 1.0);
    int n = 0, part = 0, cp = 0, comp = 0, shut = 0; double worst = 0.0, jump = 0.0;
    for (int c = 0; c < 4; ++c) for (int t = 0; t < 4000; ++t) {
        Params P = material(c & 1); if (c & 2) { P.betaOn = true; P.lublinerTCReduced = true; }
        RCHist h; histZero(h); double e[6] = {0}, s[6], D[6][6]; RCHist o;
        const bool pre = (t % 2 == 1);                                   // compressive history, floor shut
        if (pre) { const double m = 2.0e-3 * (0.2 + 0.8 * fabs(u(g))); e[0] = -m * fabs(u(g)); e[1] = -m; e[2] = -0.25 * (e[0] + e[1]);
                   for (int k = 1; k <= 5; ++k) { double x[6]; for (int i = 0; i < 6; ++i) x[i] = e[i] * k / 5.0;
                                                  returnMap3D(P, x, h, s, D, o); h = o; } }
        if (h.tsScale >= 0.0 || bareAt(P, h, e).open) continue;
        for (int i = 0; i < 6; ++i) e[i] += 4.0e-4 * u(g) * (i == 4 || i == 5 ? (t % 3) : 1.0);
        if (!bareAt(P, h, e).open) continue;
        double a; const double ref = oracle(P, h, e, &a);
        returnMap3D(P, e, h, s, D, o);
        const double got = o.tsScale;
        ++n; if (a < 0.98) ++part; if (h.xc > 7.0e-4) ++cp; if (o.dc_bar > 0.0) ++comp; if (ref < 0.0) ++shut;
        if ((got < 0.0) != (ref < 0.0)) { if (fmax(got, ref) > 1.0e-6) worst = 1.0; }
        else worst = fmax(worst, fabs(got - ref));
        // a step that ends just past the onset: the floor adds nothing
        double x[6], sb[6]; RCHist ob; Params B = P; B.tensStiffMode = 0;
        for (int i = 0; i < 6; ++i) x[i] = h.strain[i] + a * (1.0 + 1.0e-10) * (e[i] - h.strain[i]);
        returnMap3D(P, x, h, s, D, o); returnMap3D(B, x, h, sb, D, ob);
        for (int i = 0; i < 6; ++i) jump = fmax(jump, fabs(s[i] - sb[i]));
    }
    printf("O1 oracle: %d steps (%d open inside the step, %d after compressive plasticity, %d with compressive damage, %d shut), worst |ds| %.2e, stress jump at the onset %.2e MPa\n",
           n, part, cp, comp, shut, worst, jump);
    check(n > 2000 && part > 1000 && cp > 200 && shut > 20, "O1 the sweep covers nothing");
    check(worst < 1.0e-6, "O1 tsScale is not the value at the onset");
    check(jump < 1.0e-5, "O1 the floor opens with a stress jump");

    // O2
    {
        Params P = material(1); RCHist h, o; histZero(h);
        const double e[6] = {1.000001e-4, -4.0e-4, 0.75e-4, 0.0, 0.0, 5.0e-4}; double s[6], D[6][6];
        const Bare b = bareAt(P, h, e); returnMap3D(P, e, h, s, D, o);
        printf("O2 compressive part along p1: bare q %.4f MPa, returned %.4f MPa, tsScale %.4f\n", b.q, s[0], o.tsScale);
        check(b.q < -1.0 && s[0] == b.q && o.tsScale < 0.0, "O2");
    }

    // O3
    double spread[2] = {0.0, 0.0};
    for (int bb = 0; bb < 2; ++bb) for (double ax : {0.1, 0.2, 0.3, 0.4}) {
        Params P = material(bb); P.betaOn = true; P.lublinerTCReduced = true; double sc[4]; int k = 0;
        const double sy = -ax * 30.0, e0[6] = {-0.2 * sy / P.E, sy / P.E, -0.2 * sy / P.E, 0, 0, 0};
        for (int m : {1, 4, 40, 1000}) {
            RCHist h, o; histZero(h); double s[6], D[6][6], x[6];
            returnMap3D(P, e0, h, s, D, o); h = o;
            for (int j = 1; j <= m; ++j) { memcpy(x, e0, sizeof x); x[3] = 1.2e-3 * j / m; returnMap3D(P, x, h, s, D, o); h = o; }
            sc[k++] = h.tsScale;
        }
        printf("O3 backbone %d, %.1f fc held then shear: tsScale in 1/4/40/1000 steps %.4f %.4f %.4f %.4f\n", bb, ax, sc[0], sc[1], sc[2], sc[3]);
        for (int j = 0; j < 3; ++j) spread[bb] = fmax(spread[bb], fabs(sc[j] - sc[3]));
    }
    check(spread[0] < 1.0e-3 && spread[1] < 0.04, "O3 the scale depends on the step size under held axial load");

    // O4
    {
        Params P = material(0), I = P; I.implex = true; Params B = I; B.tensStiffMode = 0;
        double worstB = 0.0, last = 0.0, small = 0.0, ds = 0.0; int opened = 0;
        for (double first : {0.6e-4, 0.7e-4, 0.95e-4}) {
            RCHist h, o; histZero(h); double s[6], sb[6], D[6][6];
            auto uni = [](double x, double e[6]) { for (int i = 0; i < 6; ++i) e[i] = 0.0; e[0] = x; e[1] = e[2] = -0.2 * x; };
            double e[6]; uni(first, e);
            returnMap3D(I, e, h, s, D, o, true, 0, false, 1.0); o.xt_old = h.xt; o.xc_old = h.xc; o.eps1_old = h.eps1; h = o;
            for (double x = 1.4e-4; x > 1.0e-16; x *= 0.7) {              // explicit trials, loading to unloading
                uni(x, e); RCHist ob; returnMap3D(I, e, h, s, D, o, true, 0, true, 1.0); returnMap3D(B, e, h, sb, D, ob, true, 0, true, 1.0);
                for (int i = 0; i < 6; ++i) worstB = fmax(worstB, fabs(s[i] - sb[i]));
                last = s[0]; if (x < 1.0e-10) small = fmax(small, fabs(s[0]));
            }
            RCHist hi = h, hp = h;                                        // commits: explicit trial, then implicit
            for (int k = 1; k <= 6; ++k) {
                uni(first + 0.4e-4 * k, e);
                returnMap3D(I, e, hi, s, D, o, true, 0, true, 1.0);
                returnMap3D(I, e, hi, s, D, o, true, 0, false, 1.0); o.xt_old = hi.xt; o.xc_old = hi.xc; o.eps1_old = hi.eps1; hi = o;
                returnMap3D(P, e, hp, s, D, o); hp = o;
            }
            if (hi.tsScale > 0.0) ++opened;
            ds = fmax(ds, fabs(hi.tsScale - hp.tsScale));
        }
        printf("O4 implex: explicit pass vs bare %.2e MPa, stress below 1e-10 strain %.2e MPa (last %.1e), committed tsScale vs implicit %.2e\n", worstB, small, last, ds);
        check(worstB < 1.0e-14 && small < 1.0e-5, "O4 the explicit pass is not the bare stress before the floor opens");
        check(opened == 3 && ds == 0.0, "O4 the commit freezes another tsScale");
    }

    // O5
    {
        Params P = material(1); RCHist h, o; histZero(h); double s[6], D[6][6];
        const double e1[6] = {1.05e-4, -4.0e-4, 0.75e-4, 0.0, 0.0, 5.0e-4};
        returnMap3D(P, e1, h, s, D, o); h = o;
        check(h.tsScale < 0.0 && h.xt > backbonePeakAbscissa(P.ht) && h.eps1 > P.crackStrain, "O5 set-up: cracked and shut");
        double e[6]; memcpy(e, e1, sizeof e); e[0] = 3.0e-4; e[1] = -3.0e-4;
        const Bare b = bareAt(P, h, e); returnMap3D(P, e, h, s, D, o);
        printf("O5 cracked earlier, floor shut: q %.4f, sigma_ts %.4f, tsScale %.4f\n", b.q, b.sts, o.tsScale);
        check(b.q > 0.0 && fabs(o.tsScale - fmin(1.0, b.q / b.sts)) < 1.0e-12, "O5");
    }
    // O6
    {
        int cols = 0; double err = 0.0; std::mt19937 r(61);
        for (int t = 0; t < 1500; ++t) {
            Params P = material(t & 1); P.tangentMode = 3; P.betaOn = true; P.lublinerTCReduced = true;
            RCHist h, o; histZero(h); double e[6], s[6], D[6][6];
            const double N = -12.0 * fabs(u(r)); double e0[6] = {-0.2 * N / P.E, N / P.E, -0.2 * N / P.E, 0, 0, 0};
            returnMap3D(P, e0, h, s, D, o); h = o;
            if (h.tsScale >= 0.0) continue;
            for (int i = 0; i < 6; ++i) e[i] = e0[i] + 4.0e-4 * u(r) * (i > 3 ? 0.3 : 1.0);
            returnMap3D(P, e, h, s, D, o);
            if (o.tsScale <= 0.0 || o.tsScale >= 1.0) continue;
            for (int j = 0; j < 6; ++j) {
                double f[2][6];
                for (int q = 0; q < 2; ++q) {
                    const double dl = q ? 2.0e-9 : 4.0e-9; double x[6], sp[6], sm[6], X[6][6]; RCHist od;
                    memcpy(x, e, sizeof x); x[j] = e[j] + dl; returnMap3D(P, x, h, sp, X, od, false);
                    x[j] = e[j] - dl; returnMap3D(P, x, h, sm, X, od, false);
                    for (int i = 0; i < 6; ++i) f[q][i] = (sp[i] - sm[i]) / (2.0 * dl);
                }
                double gap = 0.0, m = 0.0;
                for (int i = 0; i < 6; ++i) { gap = fmax(gap, fabs(f[0][i] - f[1][i])); m = fmax(m, fabs(D[i][j] - f[1][i])); }
                if (gap < 2.0e-5 * P.E) { ++cols; err = fmax(err, m / P.E); }
            }
        }
        printf("O6 dual tangent on the opening step vs FD: %d columns, worst %.2e E\n", cols, err);
        check(cols > 1000 && err < 1.0e-4, "O6");
    }
    printf(fails ? "GPP ONSET GATE: FAIL (%d)\n" : "GPP ONSET GATE: PASS\n", fails);
    return fails ? 1 : 0;
}
