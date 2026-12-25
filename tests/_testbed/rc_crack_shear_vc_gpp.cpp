// Ladruno WP-322: standalone gate of -crackShearLaw vc in LadrunoRCKernel.h. Plane stress through condenseSigma33 (the path the
// PlaneStress view takes). Every state of a walk with the law is compared with the same history run without the interlock: the law
// changes only the reported stress, so both walks carry the same damage and strain history.
//   V1  oracle: the shear on the frozen axes, recomputed from the stress without the law, the strain and Eq. 28 written out here.
//   V2  plane stress: the principal stresses stay between those without the law; below the limit the stress is the same bit for bit.
//   V3  dual tangent against central differences, tension stiffening on and off.
//   V4  a rotated strain path gives the rotated stress.
//   V5  the largest stress change in one step falls with the step, through capture, second crack, closure and reversal; also
//       when the concrete was crushed before it cracked, with the cracked Poisson ratio given or not, and when -crackStrain
//       holds the crack back. There the law must not add a jump to the smooth stress without it.
//   V6  plain compression fixes no crack axes; the axes appear when tension damage starts.
//   V7  Eq. 28 at three points worked by hand.
#include "LadrunoRCKernel.h"
#include <cstdio>
#include <random>
using namespace ladruno_rc_kernel;

static int fails = 0;
static void check(bool ok, const char* what) { if (!ok) { ++fails; printf("  FAIL %s\n", what); } }

static Params material(int law, int ts, double nuCracked = 0.0, double late = 0.0)
{
    Params P;
    P.E = 30000.0; P.nu = 0.2; P.Kc = 2.0 / 3.0; P.betaFloor = 0.1; P.cdf = 0.0; P.eta = 0.0;
    P.betaOn = P.lublinerTCReduced = true; P.betaC = 170.0; P.tangentMode = 0;
    P.interlockOn = law == 1; P.crackShearLaw = law; P.interlockCyclic = P.xcrackOn = false;
    P.degKappa = 0.5; P.degSlipRef = 0.01; P.degMin = 0.1; P.shearRetMode = 0; P.shearRetFactor = 0.4;
    P.aggSize = 19.0; P.crackStrain = late; P.crackSpacing = 150.0; P.lch = 0.0; P.betaSrMin = 0.0;
    P.implex = false; P.implexAlpha = 1.0; P.implexControl = false; P.implexErrTol = 0.05; P.implexTimeRedLim = 0.01;
    P.tensStiffMode = ts; P.tensStiffC = 200.0; P.tensStiffAlpha = 1.0; P.autoReg = false; P.lchRef = 1.0;
    P.crackedNu = nuCracked; P.crackGate = 1;
    const double te[] = {0.0, 0.67e-4, 5.0e-4, 4.0e-3}, tss[] = {0.0, 2.01, 0.4, 0.01}, td[] = {0.0, 0.0, 0.95, 0.9995};
    const double ce[] = {0.0, 7.0e-4, 2.0e-3, 1.0e-2}, cs[] = {0.0, 20.0, 30.0, 5.0}, cd[] = {0.0, 0.0, 0.25, 1.0 - 5.0 / 45.0};
    buildBackbone(P.ht, P.E, te, tss, td, 4); buildBackbone(P.hc, P.E, ce, cs, cd, 4);
    setupParams(P);
    return P;
}

struct Point {
    Params P; RCHist h, o; double e[6], s[6], D[6][6];
    explicit Point(const Params& q) : P(q) { histZero(h); o = h; for (int i = 0; i < 6; ++i) e[i] = s[i] = 0.0; }
    bool trial(double x, double y, double g) { e[0] = x; e[1] = y; e[3] = g; e[4] = e[5] = 0.0; e[2] = h.strain[2]; return condenseSigma33(P, e, h, s, D, o, false, 1.0); }
    bool go(double x, double y, double g) { const bool ok = trial(x, y, g); if (ok) h = o; return ok; }
};
static void principal(const double* s, double& a, double& b) { const double m = 0.5*(s[0]+s[1]), r = hypot(0.5*(s[0]-s[1]), s[3]); a = m + r; b = m - r; }

// tension curve of material(), stress only, and Eq. 28, both written out again
static double tension(double e) { static const double x[] = {0.0, 0.67e-4, 5.0e-4, 4.0e-3}, y[] = {0.0, 2.01, 0.4, 0.01};
    for (int k = 0; k < 3; ++k) { if (e < x[k+1]) return y[k] + (y[k+1]-y[k])*(e-x[k])/(x[k+1]-x[k]); }
    return y[3]; }
static double eq28(double w, double f) { const double vm = sqrt(30.0) / (0.31 + 24.0*w/35.0); if (f < 0.0) f = 0.0; if (f > vm) f = vm; return 0.18*vm + 1.64*f - 0.82*f*f/vm; }

int main()
{
    std::mt19937 g(322); std::uniform_real_distribution<double> u(-1.0, 1.0);

    // V1, V2, V3
    int n = 0, capped = 0, second = 0, nt = 0, below = 0, refused = 0; double w1 = 0.0, w2 = 0.0, w3 = 0.0, most = 1.0;
    for (int trial = 0; trial < 600; ++trial) {
        const int ts = trial % 2; Point A(material(1, ts)), B(material(0, ts)), C(material(0, 0));
        double open1 = 0.0, open2 = 0.0, cap1 = 0.0, cap2 = 0.0, x = 0.0, y = 0.0, gm = 0.0;
        for (int leg = 0; leg < 5; ++leg) {
            const double big = leg ? 3.0e-3 : 6.0e-4, X = big*(0.35 + 0.65*u(g)), Y = big*(0.15 + 0.65*u(g)), G = 1.6*big*u(g); const int N = 60;
            const double x0 = x, y0 = y, g0 = gm;
            for (int i = 1; i <= N; ++i) {
                x = x0 + (X-x0)*i/N; y = y0 + (Y-y0)*i/N; gm = g0 + (G-g0)*i/N;
                const RCHist before = A.h;
                if (!B.go(x, y, gm) || !C.go(x, y, gm) || !A.go(x, y, gm)) { ++refused; leg = 9; break; }
                if (A.h.cracked < 0.5) { for (int a = 0; a < 6; ++a) if (A.s[a] != B.s[a]) w1 = 1.0e9; continue; }
                const double c = A.h.crackC, s = A.h.crackS;                                // cracked Poisson ratio 0: opening = total strain
                const double t0 = c*s*(B.s[1]-B.s[0]) + (c*c-s*s)*B.s[3], t1 = c*s*(A.s[1]-A.s[0]) + (c*c-s*s)*A.s[3];
                const double f1 = -(c*c*C.s[0] + s*s*C.s[1] + 2*c*s*C.s[3]), f2 = -(s*s*C.s[0] + c*c*C.s[1] - 2*c*s*C.s[3]);   // before tension stiffening
                const double o1 = c*c*x + s*s*y + c*s*gm, o2 = s*s*x + c*c*y - c*s*gm;
                if (before.cracked < 0.5) { const double* z = before.strain; cap1 = fmax(0.0, c*c*z[0] + s*s*z[1] + c*s*z[3] - 0.67e-4); cap2 = fmax(0.0, s*s*z[0] + c*c*z[1] - c*s*z[3] - 0.67e-4); }
                open1 = fmax(open1, o1); open2 = fmax(open2, o2);
                const double g1 = open1 - cap1, g2 = open2 - cap2;                              // opening since the crack formed
                const double d1 = g1 > 0.67e-4 ? fmin(1.0, (2.01 - tension(g1))/2.0) : 0.0, d2 = g2 > 0.67e-4 ? fmin(1.0, (2.01 - tension(g2))/2.0) : 0.0;
                const double cut = fmax(d1*fmax(0.0, fabs(t0) - eq28(150.0*fmax(o1, 0.0), f1)), d2*fmax(0.0, fabs(t0) - eq28(150.0*fmax(o2, 0.0), f2)));
                const double want = t0 > 0.0 ? t0 - cut : t0 + cut;
                w1 = fmax(w1, fabs(t1 - want)); ++n;
                double a1, a2, b1, b2; principal(A.s, a1, a2); principal(B.s, b1, b2); w2 = fmax(w2, fmax(a1 - b1, b2 - a2));
                if (cut > 1.0e-6) { ++capped; if (d2*fmax(0.0, fabs(t0) - eq28(150.0*fmax(o2, 0.0), f2)) == cut) ++second; most = fmin(most, fabs(t1/t0)); }
                else if (cut == 0.0) { ++below; for (int a = 0; a < 6; ++a) if (A.s[a] != B.s[a]) w2 = 1.0e9; }
                if (i % 12 == 5 && cut > 1.0e-3) {        // V3: next to the committed state, on the 3-D map. sigma_33 is moved off zero, where the map has a corner
                    Params Q = A.P; Q.tangentMode = 3; double e[6], sv[6], sp[6], sm[6], Dd[6][6], Dx[6][6]; RCHist q;
                    for (int a = 0; a < 6; ++a) { e[a] = A.e[a]; }
                    e[0] += 3.0e-6; e[2] -= 4.0e-6; e[3] += 5.0e-6;
                    returnMap3D(Q, e, A.h, sv, Dd, q, true); double num = 0.0, den = 0.0; bool kink = false;
                    for (int k = 0; k < 6; ++k) { double err[2];
                        for (int lev = 0; lev < 2; ++lev) { const double d = lev ? 2.5e-10 : 5.0e-10; double ep[6], em[6]; for (int a = 0; a < 6; ++a) ep[a] = em[a] = e[a]; ep[k] += d; em[k] -= d;
                            returnMap3D(A.P, ep, A.h, sp, Dx, q, false); returnMap3D(A.P, em, A.h, sm, Dx, q, false); err[lev] = 0.0;
                            for (int a = 0; a < 6; ++a) { err[lev] = fmax(err[lev], fabs((sp[a]-sm[a])/(2*d) - Dd[a][k])); if (fabs(sp[a]-2*sv[a]+sm[a])/d > 1.0) kink = true; } }
                        num = fmax(num, fmin(err[0], err[1])); for (int a = 0; a < 6; ++a) den = fmax(den, fabs(Dd[a][k])); }
                    if (!kink) { w3 = fmax(w3, num/den); ++nt; }
                }
            }
        }
    }
    printf("V1 %d cracked states, %d capped (%d by the second crack), shear kept at least %.2f, worst against the oracle %.1e MPa | V2 worst excess %.1e MPa, %d states below the limit | V3 %d tangents, worst %.1e | %d walks refused\n", n, capped, second, most, w1, w2, below, nt, w3, refused);
    check(n > 80000 && capped > 5000 && second > 500 && w1 < 1.0e-7, "V1"); check(w2 < 1.0e-9 && below > 10000, "V2"); check(nt > 500 && w3 < 1.0e-4, "V3"); check(refused == 0, "a walk was refused");

    // V4, V5
    const double path[][3] = { {0,0,0}, {4e-4,-1e-4,2e-4}, {1.2e-3,-4e-4,2.5e-3}, {1.0e-3,-3e-4,-2.0e-3}, {1.0e-4,-3e-4,0}, {1.5e-3,2e-4,3.0e-3}, {8e-4,1.0e-3,-3.0e-3} };
    for (int ts = 0; ts < 2; ++ts) {
        double big[2] = {0, 0}, rot = 0.0; const double a = 0.6, c = cos(a), s = sin(a);
        for (int lev = 0; lev < 2; ++lev) { const int N = lev ? 8000 : 1000; Point A(material(1, ts)), R(material(1, ts)); double pr[3] = {0, 0, 0};
            for (int k = 1; k < 7; ++k) for (int i = 1; i <= N; ++i) { double q[3]; for (int m = 0; m < 3; ++m) q[m] = path[k-1][m] + (path[k][m]-path[k-1][m])*i/N;
                if (!A.go(q[0], q[1], q[2])) { check(false, "V5 refused"); break; } double d = hypot(hypot(A.s[0]-pr[0], A.s[1]-pr[1]), A.s[3]-pr[2]); big[lev] = fmax(big[lev], d); pr[0] = A.s[0]; pr[1] = A.s[1]; pr[2] = A.s[3];
                if (!lev) { R.go(c*c*q[0]+s*s*q[1]-c*s*q[2], s*s*q[0]+c*c*q[1]+c*s*q[2], 2*c*s*(q[0]-q[1])+(c*c-s*s)*q[2]);
                    rot = fmax(rot, fabs(R.s[0] - (c*c*A.s[0]+s*s*A.s[1]-2*c*s*A.s[3]))); rot = fmax(rot, fabs(R.s[3] - (c*s*(A.s[0]-A.s[1])+(c*c-s*s)*A.s[3]))); } } }
        printf("V4 ts %d worst rotation error %.1e MPa | V5 largest step %.4f MPa at 1000 steps per leg, %.4f at 8000\n", ts, rot, big[0], big[1]);
        check(rot < 1.0e-7, "V4"); check(big[1] < big[0] / 5.0, "V5");
    }

    // V5, crushed first: largest change per step of (stress with the law - stress without), and of the stress without it
    { const double crush[][3] = { {0,0,0}, {5e-4,-5e-3,0}, {5e-4,-5e-3,6e-3}, {2e-3,-2e-3,-4e-3} }, held[][3] = { {0,0,0}, {0,-3e-3,0}, {0,-3e-3,6e-3}, {1e-3,-1e-3,-5e-3} }, open[][3] = { {0,0,0}, {-3e-4,-4e-3,0}, {1.5e-3,-3e-3,5e-3}, {0,0,0} };
      for (int run = 0; run < 12; ++run) { const double nuc = run & 1 ? 0.0 : -1.0, late = run & 2 ? 4.0e-4 : 0.0; const double (*p)[3] = run < 4 ? crush : run < 8 ? held : open; double big[2] = {0, 0}; int cap = 0;
        for (int lev = 0; lev < 2; ++lev) { const int N = lev ? 16000 : 2000; Point A(material(1, 0, nuc, late)), B(material(0, 0, nuc, late)); double pr[3] = {0, 0, 0};
          for (int k = 1; k < 4; ++k) for (int i = 1; i <= N; ++i) { double q[3]; for (int m = 0; m < 3; ++m) q[m] = p[k-1][m] + (p[k][m]-p[k-1][m])*i/N;
              if (!A.go(q[0], q[1], q[2]) || !B.go(q[0], q[1], q[2])) { check(false, "V5 refused"); break; }
              const double d[3] = { A.s[0]-B.s[0], A.s[1]-B.s[1], A.s[3]-B.s[3] }; big[lev] = fmax(big[lev], hypot(hypot(d[0]-pr[0], d[1]-pr[1]), d[2]-pr[2])); for (int m = 0; m < 3; ++m) pr[m] = d[m]; if (d[2] != 0.0) ++cap; } }
        printf("V5 crushed first, case %d: largest step the law adds %.4f MPa at 2000 steps per leg, %.4f at 16000\n", run, big[0], big[1]);
        check(cap > 1000 && big[1] < big[0] / 4.0, "V5 crushed first"); } }

    // V6
    { Point A(material(1, 0)); for (int i = 1; i <= 200; ++i) A.go(0.2 * 1.6e-3 * i / 200, -1.6e-3 * i / 200, 0.0); const bool none = A.h.cracked < 0.5;
      const double ex = A.h.strain[0]; for (int i = 1; i <= 200; ++i) A.go(ex + 8.0e-4 * i / 200, -1.6e-3, 0.0);
      printf("V6 axes after compression %s, after tension %s\n", none ? "none" : "FIXED", A.h.cracked > 0.5 ? "fixed" : "NONE"); check(none && A.h.cracked > 0.5, "V6"); }

    // V7: fc 30, a 19: v_m(w = 0) = 17.6686, v_m(0.35) = 9.9588; f = 0, 2 and 40 MPa
    { const Params P = material(1, 0); const double a = crackShearLimit(P, 0.0, 0.0), b = crackShearLimit(P, 2.0, 0.35), c = crackShearLimit(P, 40.0, 0.35);
      printf("V7 %.4f %.4f %.4f MPa\n", a, b, c); check(fabs(a - 3.1804) < 1e-3 && fabs(b - 4.7432) < 1e-3 && fabs(c - 9.9588) < 1e-3, "V7"); }

    printf("GPP CRACK SHEAR GATE: %s\n", fails ? "FAIL" : "PASS"); return fails != 0;
}
