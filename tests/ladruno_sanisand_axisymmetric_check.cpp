// #1506: LadrunoSANISANDAxiSymmetric against LadrunoSANISAND3D on the same strain path.
//
// Both views run one 3D model, so on a path with zero z-theta and r-theta shear every number
// must be the same BITS: return code, stress, tangent (its 4x4 block), initial tangent, state.
// The path has rr != tt and a nonzero rz shear, a stage flip, plastic loading, a reversal, cut
// steps, and a getCopy() and a wire round trip in the middle. Driven by
// tests/test_wp1506_sanisand_axisymmetric.py, which also runs it on sabotaged sources.

// the interpreter and LAPACK stubs, the datastore-like channel and the small helpers
// (resp, tang, sig, same, stage, check) are the WP-278 program's
#define main ladruno_wp278_window_main
#include "ladruno_sanisand_dual_window_check.cpp"
#undef main

#include <LadrunoSANISANDAxiSymmetric.h>

namespace axi {

struct Lane {
    const char *name;
    int scheme, tanType, dual;   // dual: 0 off, 1 on, 2 the default (safe first step)
    bool implex;
    int cap;                     // -maxSubsteps
    double pr, pRe;              // -Presidual, -pRe
};

static NDMaterial *make(const Lane &c, const char *type)
{
    LadrunoSANISAND proto(7, 264.32, 0.3129, 0.6944, 1.3309, 0.71, 0.027, 0.83, 0.45, 101.0, 0.005,
                          1.3, 0.968, 3.5, 0.05, 5.75, 12.5, 1100.0, 2.0, c.scheme, c.tanType, 1,
                          1e-7, 1e-7, c.pr, 0.0101, 0, c.cap, 1.0e-10, 0.05, 0, c.pRe);
    LadrunoImplexOptions ix;
    ix.enabled = c.implex;
    proto.setLadrunoImplexOptions(ix, false);
    proto.setLadrunoDualTangent(c.dual, false);
    return proto.getCopy(type);
}

// [rr, zz, tt, g_rz] at step k: 5 elastic, then 40 out, 40 back, 20 out
static const int N_EL = 5, N_ALL = 105;
static void path(int k, double e[4])
{
    const double el = (k < N_EL ? k : N_EL);
    e[0] = -1.8e-4 * el; e[1] = -2.6e-4 * el; e[2] = -2.1e-4 * el; e[3] = 0.4e-4 * el;
    double s = 0.0;
    for (int i = N_EL + 1; i <= k; i++) s += (i > N_EL + 40 && i <= N_EL + 80) ? -1.0 : 1.0;
    e[0] += 0.7e-4 * s; e[1] += -1.5e-4 * s; e[2] += 0.2e-4 * s; e[3] += 0.9e-4 * s;
}
static Vector v4(const double e[4]) { Vector v(4); for (int i = 0; i < 4; i++) v(i) = e[i]; return v; }
static Vector v6(const double e[4]) { Vector v(6); for (int i = 0; i < 4; i++) v(i) = e[i]; return v; }

static Row block(const Matrix &t) { Row r; for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) r.push_back(t(i, j)); return r; }
static Row full(const Matrix &t) { Row r; for (int i = 0; i < t.noRows(); i++) for (int j = 0; j < t.noCols(); j++) r.push_back(t(i, j)); return r; }
static Row head(const Row &a, size_t n) { return Row(a.begin(), a.begin() + (a.size() < n ? a.size() : n)); }

static NDMaterial *wire(NDMaterial *m, bool isAxi)
{
    MemChannel ch;
    FEM_ObjectBroker *nobroker = 0;
    NDMaterial *r = isAxi ? (NDMaterial *)new LadrunoSANISANDAxiSymmetric() : (NDMaterial *)new LadrunoSANISAND3D();
    const int s = m->sendSelf(1, ch), g = r->recvSelf(1, ch, *nobroker);
    if (isAxi) check(s == 0 && g == 0, "sendSelf and recvSelf return 0");
    delete m;
    return r;
}

static void run(const Lane &c)
{
    snprintf(label, sizeof(label), "%s", c.name);
    ops_Dt = 0.1;
    NDMaterial *a = make(c, "AxiSymmetric"), *b = make(c, "ThreeDimensional");
    check(a != 0 && strcmp(a->getType(), "AxiSymmetric") == 0 && a->getOrder() == 4 &&
          a->getClassTag() == ND_TAG_LadrunoSANISANDAxiSymmetric &&
          strcmp(a->getClassType(), "LadrunoSANISANDAxiSymmetric") == 0, "type, order 4, class tag and name");
    { NDMaterial *t = make(c, "AxiSymmetric2D"); check(t != 0 && t->getOrder() == 4, "the AxiSymmetric2D alias"); delete t; }

    stage(a, 0); stage(b, 0);
    bool rcOk = true, sOk = true, zero = true, tOk = true, iOk = true, stOk = true, eOk = true;
    double asym = 0.0, tmax = 0.0, hoop = 0.0;
    int refused = 0;
    for (int k = 1; k <= N_ALL; k++) {
        double e[4];
        path(k, e);
        if (k == N_EL + 1) { stage(a, 1); stage(b, 1); }
        if (k == 25) {                                   // the element's own copies: getCopy(void)
            NDMaterial *na = a->getCopy(), *nb = b->getCopy();
            check(na->getClassTag() == a->getClassTag() && na->getOrder() == 4, "getCopy() keeps the class");
            delete a; delete b; a = na; b = nb;
        }
        if (k == 60) {
            a = wire(a, true); b = wire(b, false);
            check(a->getClassTag() == ND_TAG_LadrunoSANISANDAxiSymmetric && a->getOrder() == 4,
                  "the restored object keeps its own class tag");
        }
        if (k % 9 == 0) {                                // a step that was cut
            double w[4];
            path(k, w);
            w[1] -= 6.0e-4; w[2] += 2.0e-4;
            const int r1 = a->setTrialStrain(v4(w)), r2 = b->setTrialStrain(v6(w));
            rcOk = rcOk && r1 == r2;
            a->revertToLastCommit(); b->revertToLastCommit();
        }
        const int ra = a->setTrialStrain(v4(e)), rb = b->setTrialStrain(v6(e));
        rcOk = rcOk && ra == rb;
        if (ra < 0) refused++;
        const Row sa = sig(a), sb = sig(b);
        sOk = sOk && same(sa, head(sb, 4));
        zero = zero && sb[4] == 0.0 && sb[5] == 0.0;
        const Row ea(1, a->getStrain()(2));
        eOk = eOk && ea[0] == e[2] && a->getStrain().Size() == 4 && a->getStrain()(3) == e[3];
        const Row ta = full(a->getTangent()), tb = block(b->getTangent());
        tOk = tOk && same(ta, tb);
        iOk = iOk && same(full(a->getInitialTangent()), block(b->getInitialTangent()));
        for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) {
            tmax = std::max(tmax, fabs(ta[4*i + j]));
            asym = std::max(asym, fabs(ta[4*i + j] - ta[4*j + i]));
        }
        hoop = std::max(hoop, fabs(sa[2] - sa[0]));
        if (ra < 0) { a->revertToLastCommit(); b->revertToLastCommit(); }
        else { a->commitState(); b->commitState(); }
        stOk = stOk && same(resp(a, "state"), resp(b, "state")) && resp(a, "state").size() == 26;
    }
    check(rcOk, "the return code is the 3D one's");
    check(sOk, "the stress is the 3D one's, bit for bit");
    check(zero, "the 3D twin's z-theta and r-theta stresses are exactly zero");
    check(eOk, "getStrain gives back the strain, hoop and shear in place");
    check(tOk, "the tangent is the 3D one's 4x4 block, bit for bit");
    check(iOk, "the initial tangent is the 3D one's 4x4 block, bit for bit");
    check(stOk, "the state is the 3D one's, bit for bit");
    check(hoop > 5.0, "VACUOUS unless the hoop and radial stresses differ");
    check(c.cap == 0 ? refused == 0 : refused > 0, "refusals: some with the cap, none without");
    if (c.dual == 1) check(asym > 0.02 * tmax, "VACUOUS unless the tangent is unsymmetric");
    delete a; delete b;
}

// the exact tangent against differences of the stress: catches a wrong order or a transposed
// tangent without the 3D twin
static void difference(const Lane &c)
{
    snprintf(label, sizeof(label), "fd_%s", c.name);
    NDMaterial *a = make(c, "AxiSymmetric");
    stage(a, 0);
    double e[4];
    for (int k = 1; k <= 30; k++) {
        if (k == N_EL + 1) stage(a, 1);
        path(k, e);
        a->setTrialStrain(v4(e)); a->commitState();
    }
    path(31, e);
    a->setTrialStrain(v4(e));
    const Row t = full(a->getTangent());
    double worst = 0.0, big = 0.0;
    const double h = 1.0e-9;
    for (int j = 0; j < 4; j++) {
        double p[4], m[4];
        for (int i = 0; i < 4; i++) p[i] = m[i] = e[i];
        p[j] += h; m[j] -= h;
        a->setTrialStrain(v4(p)); const Row sp = sig(a);
        a->setTrialStrain(v4(m)); const Row sm = sig(a);
        for (int i = 0; i < 4; i++) {
            worst = std::max(worst, fabs((sp[i] - sm[i]) / (2.0 * h) - t[4*i + j]));
            big = std::max(big, fabs(t[4*i + j]));
        }
    }
    printf("info fd_%s worst/largest %.3e\n", c.name, worst / big);
    check(worst <= 1.0e-4 * big, "the exact tangent is the derivative of the stress");
    delete a;
}

// no rr/tt difference in, none out; no shear in, none out (what a point near the axis needs).
// SAS-ME only: ModifiedEuler (IntScheme 1) does not keep it on this path, in the 3D view either,
// with the same bits (measured: 0.03 kPa after 6 plastic steps, 31 kPa on 780 after the reversal).
static void equalRadialAndHoop(const Lane &c)
{
    snprintf(label, sizeof(label), "axis_%s", c.name);
    NDMaterial *a = make(c, "AxiSymmetric");
    stage(a, 0);
    double worst = 0.0, big = 0.0, shear = 0.0;
    for (int k = 1; k <= 60; k++) {
        if (k == N_EL + 1) stage(a, 1);
        double e[4];
        path(k, e);
        e[2] = e[0]; e[3] = 0.0;
        a->setTrialStrain(v4(e)); a->commitState();
        const Row s = sig(a);
        worst = std::max(worst, fabs(s[0] - s[2]));
        shear = std::max(shear, fabs(s[3]));
        big = std::max(big, fabs(s[1]));
    }
    check(big > 10.0, "VACUOUS unless the point is loaded");
    check(worst <= 1.0e-10 * big, "equal radial and hoop strain give equal radial and hoop stress");
    check(shear == 0.0, "no rz shear strain gives no rz shear stress");
    delete a;
}

}  // namespace axi

int main()
{
    using namespace axi;
    const Lane lanes[] = {
        // name        scheme tan dual implex cap  pr   pRe
        {"me_default",  1,    2,  2, false, 0,  0.0, 0.0},
        {"me_exact",    1,    2,  1, false, 0,  0.0, 0.0},
        {"me_cep",      1,    1,  0, false, 0,  0.0, 0.0},
        {"me_ce",       1,    0,  0, false, 0,  0.0, 0.0},
        {"me_floors",   1,    2,  1, false, 0,  1.01, 2.0},
        {"cppm",        2,    2,  0, false, 0,  0.0, 0.0},
        {"sasme",       129,  2,  1, false, 0,  0.0, 0.0},
        {"implex",      1,    2,  0, true,  0,  0.0, 0.0},
        {"me_capped",   1,    2,  0, false, 2,  0.0, 0.0},
    };
    const int n = (int)(sizeof(lanes) / sizeof(lanes[0]));
    for (int i = 0; i < n; i++) run(lanes[i]);
    difference(lanes[1]);
    difference(lanes[6]);
    equalRadialAndHoop(lanes[6]);
    printf("failures %d\n", failures);
    return failures ? 1 : 0;
}
