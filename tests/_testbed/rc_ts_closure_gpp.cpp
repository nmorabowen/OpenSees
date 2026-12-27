// Ladruno WP-321: standalone gate of the closing branch of the tension-stiffening floor (crackGate = damage,
// membrane plane) of LadrunoRCKernel.h.
//   C1  cyclic strain paths that open, close and reverse cracks: the largest stress change in one step falls in
//       proportion to the step. The strain gate keeps the old floor and must still show its jump (control).
//   C2  opening never turned back, no contact pressure along p1: sigma along p1 is s sigma_ts(e1), as before WP-321,
//       and tsEmax follows e1.
//   C3  a closing crack in contact: sigma along p1 = bare stress + s sigma_ts(tsEmax) (e1 - eps_cr)/(tsEmax - eps_cr).
//   C4  dual tangent against central differences on the closing branch, in contact and not.
//   C5  opening-closing cycles of a uniaxial strain do work >= 0.
//   C6  shear reversed at equal normal strains, where the principal direction turns by 90 deg: the stress is the same on
//       both sides and at the crossing itself, because both principal directions carry their floor.
#include "LadrunoRCKernel.h"
#include <cstdio>
#include <random>
using namespace ladruno_rc_kernel;

static int fails = 0;
static void check(bool ok, const char* what) { if (!ok) { ++fails; printf("  FAIL %s\n", what); } }

static Params material(int gate)
{
    Params P;
    P.E = 30000.0; P.nu = 0.2; P.Kc = 2.0 / 3.0; P.betaFloor = 0.1; P.cdf = 0.0; P.eta = 0.0;
    P.betaOn = P.lublinerTCReduced = true; P.tangentMode = 0;
    P.interlockOn = P.interlockCyclic = P.xcrackOn = false;
    P.degKappa = 0.5; P.degSlipRef = 0.01; P.degMin = 0.1; P.shearRetMode = 0; P.shearRetFactor = 0.4;
    P.aggSize = 16.0; P.crackStrain = 0.0; P.crackSpacing = 0.0; P.lch = 0.0; P.betaSrMin = 0.01;
    P.implex = false; P.implexAlpha = 1.0; P.implexControl = false; P.implexErrTol = 0.05; P.implexTimeRedLim = 0.01;
    P.tensStiffMode = 1; P.tensStiffC = 200.0; P.tensStiffAlpha = 1.0; P.autoReg = false; P.lchRef = 1.0;
    P.crackedNu = 0.0; P.crackGate = gate;
    const double te[] = {0.0, 0.67e-4, 5.0e-4, 4.0e-3}, ts[] = {0.0, 2.01, 0.4, 0.01}, td[] = {0.0, 0.0, 0.95, 0.9995};   // about 0.1 plastic
    const double ce[] = {0.0, 7.0e-4, 2.0e-3, 1.0e-2}, cs[] = {0.0, 20.0, 30.0, 5.0}, cd[] = {0.0, 0.0, 0.25, 1.0 - 5.0 / 45.0};
    buildBackbone(P.ht, P.E, te, ts, td, 4); buildBackbone(P.hc, P.E, ce, cs, cd, 4);
    setupParams(P);
    return P;
}

static double alongP1(const double e[6], const double s[6], double* e1)
{
    double p[2]; int dg = 0;
    *e1 = eps1FromMembrane(e[0], e[1], e[3], p, &dg);
    return dg ? 0.5 * (s[0] + s[1]) : p[0]*p[0]*s[0] + p[1]*p[1]*s[1] + 2.0*p[0]*p[1]*s[3];
}

// largest |change of (sx, sy, txy)| in one step over a piecewise linear strain path, n steps per leg
static double largestStep(const Params& P, const double (*pt)[3], int np, int n)
{
    RCHist h, o; histZero(h);
    double e[6] = {0}, s[6], D[6][6], prev[3] = {0, 0, 0}, big = 0.0;
    for (int k = 1; k < np; ++k) for (int i = 1; i <= n; ++i) {
        const double x = double(i) / n;
        e[0] = pt[k-1][0] + x*(pt[k][0] - pt[k-1][0]); e[1] = pt[k-1][1] + x*(pt[k][1] - pt[k-1][1]); e[3] = pt[k-1][2] + x*(pt[k][2] - pt[k-1][2]);
        returnMap3D(P, e, h, s, D, o, false); h = o;
        const double now[3] = { s[0], s[1], s[3] }; double d = 0.0;
        for (int a = 0; a < 3; ++a) { d += (now[a]-prev[a])*(now[a]-prev[a]); prev[a] = now[a]; }
        big = fmax(big, sqrt(d));
    }
    return big;
}

int main()
{
    const Params P = material(1), Old = material(0);

    // C1
    const double open[][3] = { {0,0,0}, {3e-3,-2e-4,0}, {-2e-4,-2e-4,0}, {4e-3,-2e-4,0}, {-1e-4,0,0} };
    const double shear[][3] = { {0,0,0}, {1.5e-3,-2e-4,3e-3}, {0,-2e-4,0}, {1.5e-3,-2e-4,-3e-3}, {0,-2e-4,0}, {2e-3,-2e-4,4e-3}, {0,-2e-4,0} };
    const double ratchet[][3] = { {0,0,0}, {1e-3,5e-4,2e-3}, {5e-4,2e-4,-2e-3}, {1.5e-3,8e-4,3e-3}, {-1e-4,-1e-4,-1e-4}, {1e-3,1e-3,0} };   // ends at equal strains
    const double equal[][3] = { {0,0,0}, {1e-3,1e-3,3e-3}, {8e-4,8e-4,-3e-3}, {1.2e-3,1.2e-3,4e-3}, {1e-4,1e-4,-1e-3} };         // crosses them
    const struct { const char* name; const double (*p)[3]; int n; } paths[] = { {"normal", open, 5}, {"shear", shear, 7}, {"ratchet", ratchet, 6}, {"equal", equal, 5} };
    for (const auto& q : paths) {
        const double a = largestStep(P, q.p, q.n, 2000), b = largestStep(P, q.p, q.n, 16000), c = largestStep(Old, q.p, q.n, 16000);
        printf("C1 %-8s largest step %.4f MPa at 2000 steps per leg, %.4f at 16000 | strain gate %.3f\n", q.name, a, b, c);
        check(b < a / 5.0, "C1: the largest stress step must shrink with the strain step");
        if (q.p == open) check(c > 2.0, "C1 control: the strain gate must still show the closing jump");
    }

    // C2, C3, C4 on random cracked states
    std::mt19937 g(321); std::uniform_real_distribution<double> u(-1.0, 1.0);
    int n2 = 0, n3 = 0, n4 = 0, n4c = 0, n4b = 0; double w2 = 0.0, w3 = 0.0, w4 = 0.0;
    for (int trial = 0; trial < 4000; ++trial) {
        const double dir[3] = { 0.6 + 0.4*u(g), 0.4*u(g), 0.8*u(g) }, top = 1.0e-3 * (2.0 + 1.8*u(g));
        RCHist h, o; histZero(h); double e[6] = {0}, s[6], D[6][6], b[6], e1 = 0.0;
        Params B = P; B.tensStiffMode = 0;
        for (int i = 1; i <= 200; ++i) {
            for (int a = 0; a < 3; ++a) e[a == 2 ? 3 : a] = dir[a] * top * i / 200;
            returnMap3D(B, e, h, b, D, o, false); const double q = alongP1(e, b, &e1);
            returnMap3D(P, e, h, s, D, o, false); h = o;
            if (h.tsScale > 0.0 && q >= 0.0 && e1 >= P.crackStrain) {
                double ds = 0.0; const double want = fmax(q, h.tsScale * tensStiff(e1, 1, P.ftPeak, 200.0, 1.0, &ds));
                w2 = fmax(w2, fabs(alongP1(e, s, &e1) - want)); if (h.tsEmax != e1) w2 = 1.0e9; ++n2;
            }
        }
        if (!(h.tsScale > 0.0)) continue;
        // close it part of the way along a slightly different direction
        const double x = 0.5 + 0.5*u(g);
        for (int a = 0; a < 3; ++a) e[a == 2 ? 3 : a] = dir[a] * top * x + 2.0e-5 * u(g);
        returnMap3D(B, e, h, b, D, o, false); const double q = alongP1(e, b, &e1);
        returnMap3D(P, e, h, s, D, o, false);
        if (e1 > P.crackStrain && e1 < h.tsEmax && q < 0.0) {
            double ds = 0.0; const double r = (e1 - P.crackStrain) / (h.tsEmax - P.crackStrain);
            w3 = fmax(w3, fabs(alongP1(e, s, &e1) - (q + r * h.tsScale * tensStiff(h.tsEmax, 1, P.ftPeak, 200.0, 1.0, &ds)))); ++n3;
        }
        if (e1 > P.crackStrain + 1.0e-6 && e1 < h.tsEmax - 1.0e-6 && fabs(q) > 1.0e-2) {
            Params Q = P; Q.tangentMode = 3; double Dd[6][6], sp[6], sm[6];
            returnMap3D(Q, e, h, s, Dd, o, true); double num = 0.0, den = 0.0; bool kink = false;
            for (int c = 0; c < 6; ++c) {
                double err[2];
                for (int lev = 0; lev < 2; ++lev) {
                    const double d = lev ? 2.5e-10 : 5.0e-10; double ep[6], em[6]; for (int a = 0; a < 6; ++a) ep[a] = em[a] = e[a];
                    ep[c] += d; em[c] -= d; returnMap3D(P, ep, h, sp, D, o, false); returnMap3D(P, em, h, sm, D, o, false);
                    err[lev] = 0.0; for (int a = 0; a < 6; ++a) err[lev] = fmax(err[lev], fabs((sp[a]-sm[a])/(2*d) - Dd[a][c]));
                    returnMap3D(P, e, h, s, D, o, false);
                    for (int a = 0; a < 6; ++a) if (fabs(sp[a] - 2.0*s[a] + sm[a]) / d > 1.0) kink = true;                  // a corner of the map inside the stencil
                }
                num = fmax(num, fmin(err[0], err[1])); for (int a = 0; a < 6; ++a) den = fmax(den, fabs(Dd[a][c]));
            }
            if (!kink) { w4 = fmax(w4, num / den); ++n4; if (q < 0.0) ++n4c; if (e[0] + e[1] - e1 > P.crackStrain) ++n4b; }
        }
    }
    printf("C2 %d opening states, worst %.1e MPa | C3 %d closing states in contact, worst %.1e MPa | C4 %d tangents (%d in contact, %d with both floors), worst relative error %.1e\n", n2, w2, n3, w3, n4, n4c, n4b, w4);
    check(n2 > 100000 && w2 < 1.0e-9, "C2"); check(n3 > 100 && w3 < 1.0e-9, "C3"); check(n4 > 500 && n4c > 50 && n4b > 50 && w4 < 1.0e-4, "C4");

    // C5: work of ten opening-closing cycles of growing amplitude, per cycle
    { RCHist h, o; histZero(h); double e[6] = {0}, s[6], D[6][6], so = 0.0, xo = 0.0, wmin = 1.0e9;
      for (int k = 1; k <= 10; ++k) { double w = 0.0; const double top = (k > 5 ? 2.0e-3 : 4.0e-4 * k);
        for (int i = 1; i <= 4000; ++i) { const double t = double(i) / 4000, x = top * (t < 0.5 ? 2*t : 2 - 2*t); e[0] = x; returnMap3D(P, e, h, s, D, o, false); h = o; w += 0.5*(s[0]+so)*(x-xo); so = s[0]; xo = x; }
        wmin = fmin(wmin, w); }
      printf("C5 least work of a cycle %.3e MPa\n", wmin); check(wmin > -1.0e-9, "C5"); }

    { double w = 0.0, old = 0.0; int n = 0;
      for (int trial = 0; trial < 500; ++trial) { const double a = 1.0e-3 * (0.9 + 0.7*u(g)), b = a * (0.75 + 0.2*u(g)), c = 4.0e-3 * (0.6 + 0.4*u(g));
        for (int gate = 1; gate >= 0; --gate) { const Params& Q = gate ? P : Old; RCHist h, o; histZero(h); double e[6] = {0}, s[3][6], D[6][6];
          for (int i = 1; i <= 100; ++i) { e[0] = e[1] = a*i/100; e[3] = c*i/100; returnMap3D(Q, e, h, s[0], D, o, false); h = o; }
          for (int i = 1; i <= 100; ++i) { e[0] = e[1] = a + (b-a)*i/100; e[3] = c*(1 - i/100.0) + 1.0e-7; returnMap3D(Q, e, h, s[0], D, o, false); h = o; }
          for (int k = 0; k < 3; ++k) { e[3] = 1.0e-10 * (1 - k); returnMap3D(Q, e, h, s[k], D, o, false); }
          double d = 0.0; for (int k = 1; k < 3; ++k) for (int j = 0; j < 6; ++j) d = fmax(d, fabs(s[k][j] - s[0][j]));
          if (gate) { if (h.tsScale > 0.0) { w = fmax(w, d); ++n; } } else old = fmax(old, d); } }
      printf("C6 %d reversals at equal normal strains, largest step %.1e MPa | strain gate %.2f\n", n, w, old); check(n > 400 && w < 1.0e-3 && old > 2.0, "C6"); }

    printf("GPP TS CLOSURE GATE: %s\n", fails ? "FAIL" : "PASS"); return fails != 0;
}
