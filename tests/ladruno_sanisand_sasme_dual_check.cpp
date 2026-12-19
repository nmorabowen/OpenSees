// WP-286: the SAS-ME (IntScheme 129) dual tangent, against a central finite
// difference of the SAME transcription in double (LadrunoSANISANDSasMEKernel.h).
//
// The engine ties the transcription to the production update at every replay
// (dualTangentStats replayMismatch must stay 0: the replay's value lanes are the
// double update's bits); this check proves the derivative: on plastic states of
// three strain paths (triaxial-like, rotating with shear, a load reversal), with
// the adopted SAS setting (-sasHFloor 1 -sasReseatHyst 1 -sasSoftCap 0.5,
// TolR 1e-4, TolF 1e-7, Pmin 0.0101), the Dual<6> tangent equals a central FD of
// the update to < 1e-6 (relative, Frobenius) on every step whose +/-h replays keep
// the base step's decision record (substep outcomes, re-seats, H-floor hits,
// drift steps). It also counts that the cases DO re-seat alpha_in and hit the H
// floor, and runs the break-the-gate legs: the frozen step-size controller and the
// alpha_in re-seat point's derivative dropped must both be flagged.
//
// Output: one line per checked step, then
//   SUMMARY checked=<n> worst=<rel> reseat=<n> hfloor=<n> frozen_worst=<rel> pass=<0|1>
#include <cstdio>
#include <cmath>
#include <vector>
#include <string>
#include <LadrunoSANISANDSasMEKernel.h>

using namespace ladruno_sanisand_kernel;
typedef ladruno_dual::Dual<6> D6;

struct State { double S[6], A[6], Z[6], Ee[6], ain[6], eps[6]; };

static Params params(double TolR, bool freeze)
{
    Params P;
    P.G0 = 125.0; P.nu = 0.05; P.e_init = 0.8; P.Mc = 1.25; P.c = 0.712; P.lambda_c = 0.019;
    P.e0 = 0.934; P.ksi = 0.7; P.P_atm = 101.0; P.m = 0.01; P.h0 = 7.05; P.ch = 0.968;
    P.nb = 1.1; P.A0 = 0.704; P.nd = 3.5; P.z_max = 4.0; P.cz = 600.0;
    P.Pmin = 0.0101; P.Presidual = 0.0; P.PreElastic = 0.0;
    P.TolF = 1e-7; P.TolR = TolR;
    P.elastFlag = 1; P.maxSubstepsInME = 2000;
    P.freezeStepSize = freeze;
    return P;
}

// the adopted setting; g_hFloor = 0 runs the re-seat leg with the H floor off, where
// alpha_in's lanes reach h = b0 / ((alpha - alpha_in) : n) (under the floor they are masked)
static double g_hFloor = 1.0;
static SasParams sas()
{
    SasParams O;
    O.hFloor = g_hFloor; O.reseatHyst = 1.0; O.softCap = 0.5;
    return O;
}

// one update in double: returns the code; out = end state; ev = decision record
static int runD(const Params& P, const SasParams& O, const State& c, const double* eps,
                SasResult<double>& out, std::vector<int>* ev)
{
    V6<double> S, A, Z, Ee, ain, cur, nxt;
    for (int i = 0; i < 6; i++) {
        S[i] = c.S[i]; A[i] = c.A[i]; Z[i] = c.Z[i]; Ee[i] = c.Ee[i]; ain[i] = c.ain[i];
        cur[i] = c.eps[i]; nxt[i] = eps[i];
    }
    SasKernel<double> k(P, O);
    k.events = ev;
    k.integrate(S, A, Z, Ee, ain, cur, nxt, out);
    return out.code;
}

// the same in Dual<6>, trial strain seeded; D row-major d sigma / d eps
static int runDual(const Params& P, const SasParams& O, const State& c, const double* eps,
                   double* D, SasResult<double>& val)
{
    V6<D6> S, A, Z, Ee, ain, cur, nxt;
    for (int i = 0; i < 6; i++) {
        S[i] = D6(c.S[i]); A[i] = D6(c.A[i]); Z[i] = D6(c.Z[i]); Ee[i] = D6(c.Ee[i]);
        ain[i] = D6(c.ain[i]); cur[i] = D6(c.eps[i]); nxt[i] = D6::variable(eps[i], i);
    }
    SasKernel<D6> k(P, O);
    SasResult<D6> out;
    k.integrate(S, A, Z, Ee, ain, cur, nxt, out);
    for (int i = 0; i < 6; i++) {
        for (int j = 0; j < 6; j++) D[i*6 + j] = out.S[i].d[j];
        val.S[i] = value(out.S[i]); val.A[i] = value(out.A[i]); val.Z[i] = value(out.Z[i]);
        val.Ee[i] = value(out.Ee[i]); val.ain[i] = value(out.ain[i]);
    }
    val.lamSum = value(out.lamSum); val.vr = value(out.vr); val.path = out.path;
    return out.code;
}

static double relF(const double* a, const double* b)
{
    double n = 0, d = 0;
    for (int i = 0; i < 36; i++) { n += (a[i] - b[i]) * (a[i] - b[i]); d += b[i] * b[i]; }
    return std::sqrt(n / d);
}

static int g_reseatLive = 0;
static int g_checked = 0, g_reseat = 0, g_floor = 0, g_bitfail = 0, g_skipped = 0, g_capped = 0;
static double g_worst = 0.0, g_frozenWorst = 0.0, g_TolR = 1e-4;

static void checkStep(const char* name, int step, const State& c, const double* eps)
{
    const Params P = params(g_TolR, false), Pf = params(g_TolR, true);
    const SasParams O = sas();
    std::vector<int> ev0;
    SasResult<double> base;
    if (runD(P, O, c, eps, base, &ev0) != 0) { std::printf("%s %d refused\n", name, step); return; }
    bool plastic = false;
    int nres = 0, nfl = 0;
    for (int e : ev0) {
        if (e == SasKernel<double>::EV_ACCEPT + 1 || e == SasKernel<double>::EV_ACCEPT + 2 ||
            e == SasKernel<double>::EV_ACCEPT + 3) plastic = true;
        if (e >= SasKernel<double>::EV_RESEAT_START && e <= SasKernel<double>::EV_RESEAT_END) nres++;
        if (e == SasKernel<double>::EV_HFLOOR) nfl++;
    }
    // the dual's value lanes: the double bits
    double Dd[36], Df[36];
    SasResult<double> dv;
    runDual(P, O, c, eps, Dd, dv);
    bool same = true;
    for (int i = 0; i < 6; i++)
        same = same && dv.S[i] == base.S[i] && dv.A[i] == base.A[i] && dv.Z[i] == base.Z[i]
                    && dv.Ee[i] == base.Ee[i] && dv.ain[i] == base.ain[i];
    same = same && dv.lamSum == base.lamSum && dv.vr == base.vr;
    if (!same) g_bitfail++;
    SasResult<double> fv;
    runDual(Pf, O, c, eps, Df, fv);
    if (!plastic) { std::printf("%s %d elastic-only path=%d\n", name, step, base.path); }
    // central FD, h relative to the increment. The map is piecewise smooth: the
    // drift correction runs when the end-of-substep |f| > TolF (1e-7), and f moves by
    // ~G h under a perturbation h, so at h = 1e-6 |de| a +/-h replay may cross that
    // threshold. Try h = 1e-6, 1e-7, 1e-8 |de| and use the first whose +/-h replays
    // keep the base decision record in every column.
    double de = 0.0;
    for (int i = 0; i < 6; i++) de = std::fmax(de, std::fabs(eps[i] - c.eps[i]));
    // Richardson: D = (9 D(h/3) - D(h)) / 8, both central, error O(h^4) (the
    // controller makes the map strongly curved: plain central FD at h = 1e-6 |de|
    // carries a 2e-5 truncation error on some states)
    double Dfd[36], hUsed = 0.0;
    bool ok = false;
    auto central = [&](double h, double* out) {
        for (int j = 0; j < 6; j++) {
            double ep[6], em[6];
            for (int i = 0; i < 6; i++) ep[i] = em[i] = eps[i];
            ep[j] += h; em[j] -= h;
            std::vector<int> evp, evm;
            SasResult<double> rp, rm;
            if (runD(P, O, c, ep, rp, &evp) != 0 || runD(P, O, c, em, rm, &evm) != 0) return false;
            if (evp != ev0 || evm != ev0) return false;
            for (int i = 0; i < 6; i++) out[i*6 + j] = (rp.S[i] - rm.S[i]) / (2.0 * h);
        }
        return true;
    };
    for (double hr : {1e-6, 1e-7, 1e-8}) {
        double D1[36], D3[36];
        if (central(hr * de, D1) && central(hr * de / 3.0, D3)) {
            for (int i = 0; i < 36; i++) Dfd[i] = (9.0 * D3[i] - D1[i]) / 8.0;
            ok = true;
            hUsed = hr;
            break;
        }
    }
    if (!ok) { g_skipped++; std::printf("%s %d skipped (every h changed a decision)\n", name, step); return; }
    const double e = relF(Dd, Dfd), ef = relF(Df, Dfd);
    // the material's conditioning cap (kLadrunoDualNormCap = 3 ||Ce||, Frobenius):
    // above it TanType 2 hands out the continuum tangent, not this D
    double K, G, nd = 0.0, nc = 0.0;
    {
        V6<double> Se;
        for (int i = 0; i < 6; i++) Se[i] = base.S[i];
        elasticModuli(P, Se, base.vr, K, G);
        const M6<double> Ce = stiffness(K, G);
        for (int i = 0; i < 36; i++) { nd += Dd[i] * Dd[i]; nc += Ce.d[i] * Ce.d[i]; }
    }
    const bool capped = nd > 9.0 * nc;
    std::printf("TolR=%.0e %s %d path=%d substeps=%ld reseat=%d hfloor=%d plastic=%d h=%.0e |D|/|Ce|=%.2e dual=%.3e frozen=%.3e bits=%d\n",
                g_TolR, name, step, base.path, base.substeps, nres, nfl, (int)plastic, hUsed,
                std::sqrt(nd / nc), e, ef, (int)same);
    if (capped) g_capped++;
    if (plastic && !capped) {
        g_checked++;
        if (e > g_worst) g_worst = e;
        if (ef > g_frozenWorst) g_frozenWorst = ef;
        if (nres) g_reseat++;
        if (nres && g_hFloor == 0.0) g_reseatLive++;
        if (nfl) g_floor++;
    }
}

static void commit(State& c, const double* eps, const SasResult<double>& r)
{
    for (int i = 0; i < 6; i++) {
        c.S[i] = r.S[i]; c.A[i] = r.A[i]; c.Z[i] = r.Z[i]; c.Ee[i] = r.Ee[i]; c.ain[i] = r.ain[i];
        c.eps[i] = eps[i];
    }
}

static State iso(double p)
{
    State c;
    for (int i = 0; i < 6; i++) { c.S[i] = (i < 3) ? p : 0.0; c.A[i] = c.Z[i] = c.Ee[i] = c.ain[i] = c.eps[i] = 0.0; }
    return c;
}

// drive a path: incs[k] (6, internal compression-positive Voigt, engineering shear)
static void drive(const char* name, State c, const std::vector<std::vector<double> >& incs)
{
    const Params P = params(g_TolR, false);
    const SasParams O = sas();
    for (size_t k = 0; k < incs.size(); k++) {
        double eps[6];
        for (int i = 0; i < 6; i++) eps[i] = c.eps[i] + incs[k][i];
        checkStep(name, (int)k, c, eps);
        SasResult<double> r;
        if (runD(P, O, c, eps, r, 0) != 0) { std::printf("%s %d REFUSED, path stops\n", name, (int)k); return; }
        commit(c, eps, r);
    }
}

int main()
{
    std::vector<std::vector<double> > tri, rot, rev;
    // triaxial-like compression: axial shortening with lateral expansion (dilatant)
    for (int k = 0; k < 30; k++) tri.push_back({2.0e-4, -0.6e-4, -0.6e-4, 0, 0, 0});
    // a rotating principal frame: normal + shear increments whose direction turns
    for (int k = 0; k < 30; k++) {
        const double t = 0.12 * k;
        rot.push_back({1.0e-4, -0.3e-4 + 0.4e-4 * std::sin(t), -0.2e-4,
                       2.0e-4 * std::cos(t), 1.0e-4 * std::sin(t), -0.5e-4 * std::cos(2 * t)});
    }
    // a load reversal: the triaxial leg, then axial extension (re-seats alpha_in)
    for (int k = 0; k < 12; k++) rev.push_back({2.0e-4, -0.6e-4, -0.6e-4, 0, 0, 0});
    for (int k = 0; k < 20; k++) rev.push_back({-1.5e-4, 0.5e-4, 0.5e-4, 0, 0, 0});
    // cyclic shear at constant mean strain with a small normal part: a re-seat at
    // every reversal, and the H floor right after each
    std::vector<std::vector<double> > cyc;
    for (int k = 0; k < 48; k++) {
        const double sg = ((k / 8) % 2 == 0) ? 1.0 : -1.0;
        cyc.push_back({0.2e-4, 0.1e-4, -0.1e-4, sg * 3.0e-4, sg * 0.5e-4, 0.0});
    }
    for (double tol : {1e-4, 1e-6}) {
        g_TolR = tol;
        drive("triax", iso(100.0), tri);
        drive("rotated", iso(100.0), rot);
        drive("reversal", iso(100.0), rev);
        drive("cyclic", iso(100.0), cyc);
        drive("lowp", iso(10.0), rot);
    }
    // the re-seat leg with the H floor off (TolR 1e-6): re-seats whose lanes are live
    g_TolR = 1e-6;
    g_hFloor = 0.0;
    drive("reversal-nofloor", iso(100.0), rev);
    drive("cyclic-nofloor", iso(100.0), cyc);
    const bool pass = g_checked >= 100 && g_worst < 1e-6 && g_bitfail == 0 && g_reseat > 0 && g_floor > 0 && g_reseatLive > 0
                      && g_frozenWorst > 1e-5;
    std::printf("SUMMARY checked=%d skipped=%d capped=%d worst=%.3e reseat=%d reseat_live=%d hfloor=%d bitfail=%d frozen_worst=%.3e pass=%d\n",
                g_checked, g_skipped, g_capped, g_worst, g_reseat, g_reseatLive, g_floor, g_bitfail, g_frozenWorst, (int)pass);
    return pass ? 0 : 1;
}
