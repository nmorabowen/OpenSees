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

// Ladruno WP-216: `responseSpectrumPerMode` — per-mode response-spectrum
// resultants for every requested mode and direction in one call (ADR 214).
// See Ladruno_implementation/214_ladruno_rsa_per_mode_output_adr.md.
//
//   responseSpectrumPerMode (-ts $tag | -Tn $T.. -Sa $Sa.. | -fn $f.. -Sa $Sa..)
//       -dir $d1 <$d2 ..> <-scale $s> <-modes $m1 $m2 ..>
//       <-reactions <-about $x $y <$z>>>
//       <-reactionSet $name $node.. <-about ..>> ...
//       <-eleGroup $name -ele $ele.. <-cut $node..> <-about ..>> ...
//       <-inertia $name $node.. <-about ..>> ...
//       <-linear <-linearTol $tol> <-linearCheck ($m1 $m2 .. | all)>> <-oneSided>
//
// Per mode k and direction d the amplitude is the one responseSpectrumAnalysis
// -mode k -increment imposes (ADR 213 D3b Sa-period override included):
//     u_k,d = phi_k s_k Gamma_k,d Sa(T*) / lambda_k   about the committed state
// Instead of updating the whole domain and sweeping every element for the
// reactions, the command updates ONLY the elements a requested quantity needs
// (the ones attached to a supported node, and the named element groups), on
// only their nodes, and returns
//     reactions        sum of the reactions of every SP-constrained node,
//                      on its SP-constrained DOFs only
//     reaction:<name>  the same over a named set of supported nodes
//     ele:<name>       sum of the resisting forces (eleForce) of the group's
//                      elements at its cut nodes (all nodes without -cut)
//     inertia:<name>   sum of the modal inertia forces M phi s Gamma Sa
// each by component (Fx Fy Fz Mx My Mz in 3D, Fx Fy Mz in 2D), flat
// [dir][mode][component]. -about adds r x F about the point to the moments of
// the group it follows. The domain is left at its committed state.
//
// Ladruno #1621 (ADR 214 D11): a force F of mode k is the ODD part of the
// response about the committed state c,
//     dF = ( F(c + u_k,d) - F(c - u_k,d) ) / 2
// A mode has no sign, so its force has to change sign with it. The one-sided
// increment F(c + u) - F(c) also holds the even terms, e.g. the dP x dDelta of
// geomTransf PDelta members, which no signed combination can use. The odd part
// keeps every first-order term (P0 x dDelta, dP x Delta0). Cubic and higher odd
// terms stay: a Corotational or yielding member still does not scale. A member
// with another stiffness each way from c (committed past yield, a no-tension
// spring at zero force) gives the mean of the two. It takes two element passes
// per (direction, mode). -oneSided returns F(c + u) - F(c), one pass, the
// quantity of -mode k -increment.
//
// Ladruno WP-223 (ADR 214 D10): -linear evaluates each mode ONCE, at the
// direction of largest |Gamma_k,d|, and scales the element-based outputs to
// the other directions by Gamma_k,d / Gamma_k,ref (exact zeros where
// Gamma_k,d = 0): the passes of one direction, whatever their number. That is
// valid only if the touched elements respond linearly about
// the committed state, so the command checks it: for the -linearCheck modes
// (default the first mode with a non-zero amplitude) it also evaluates the
// mode at -1/2 of the reference amplitude, and refuses the call when -2 x
// that response differs from the reference response by more than
// -linearTol (default 1e-6) of the summed magnitude of that output
// component's terms (floored at 1e-6 of the terms of the total forces, the
// round-off floor over a preload). On the odd part this catches the cubic terms
// (corotational, yielding under the mode) but not a kink at c, whose odd part
// does scale. So the even part E(u) = (F(c + u) + F(c - u))/2 - F(c) is checked
// too, against 4 E(u/2): equal for the quadratic P-Delta term, which passes, and
// off by E(u) for a kink (#1621). With -oneSided only the first check runs, as
// before; it sees even terms and kinks too. Inertias are exact either way.

#include <ResponseSpectrumAnalysis.h>
#include <LadrunoRitzKernel.h>
#include <AnalysisModel.h>
#include <Domain.h>
#include <DomainModalProperties.h>
#include <Element.h>
#include <ElementIter.h>
#include <Node.h>
#include <SP_Constraint.h>
#include <SP_ConstraintIter.h>
#include <TimeSeries.h>
#include <Matrix.h>
#include <Vector.h>
#include <ID.h>
#include <elementAPI.h>
#include <algorithm>
#include <cmath>
#include <cctype>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <map>
#include <set>
#include <string>
#include <vector>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

namespace {

const char* const CMD = "responseSpectrumPerMode";

// read a run of numbers; stops (without consuming) at the first non-number
// (the responseSpectrumAnalysis list idiom: a failed read may consume)
int readOne(int* v) { int one = 1; return OPS_GetIntInput(&one, v); }
int readOne(double* v) { int one = 1; return OPS_GetDoubleInput(&one, v); }

void parseOne(const char* s, char** end, int* v) { *v = (int)strtol(s, end, 10); }
void parseOne(const char* s, char** end, double* v) { *v = strtod(s, end); }

// a whole list as ONE argument (classic Tcl `-Tn $list` unexpanded, as
// responseSpectrumAnalysis accepts): whitespace-separated numbers, all or none
template <class T>
bool parseListString(const std::string& text, std::vector<T>& out)
{
    std::vector<T> got;
    const char* p = text.c_str();
    while (true) {
        while (std::isspace((unsigned char)*p)) ++p;
        if (*p == 0) break;
        char* end = 0;
        T v;
        parseOne(p, &end, &v);
        if (end == p || (*end != 0 && !std::isspace((unsigned char)*end)))
            return false;
        got.push_back(v);
        p = end;
    }
    if (got.empty()) return false;
    out.insert(out.end(), got.begin(), got.end());
    return true;
}

template <class T>
void readList(std::vector<T>& out)
{
    const size_t start = out.size();
    while (OPS_GetNumRemainingInputArgs() > 0) {
        const int before = OPS_GetNumRemainingInputArgs();
        T v;
        if (readOne(&v) < 0) {
            if (OPS_GetNumRemainingInputArgs() < before)
                OPS_ResetCurrentInputArg(-1);
            break;
        }
        out.push_back(v);
    }
    // nothing read: try the next argument as one list string
    if (out.size() == start && OPS_GetNumRemainingInputArgs() > 0) {
        // OPS_GetString, not OPS_GetStringFromAll: no buffer to truncate a
        // long node list (a number never gets here, readOne took it)
        const char* s = OPS_GetString();
        if (s == 0 || !parseListString(std::string(s), out))
            OPS_ResetCurrentInputArg(-1);
    }
}

struct Group {
    std::string key;                 // output key, e.g. "ele:pier1"
    std::vector<int> nodes;          // reactionSet / inertia / eleGroup -cut
    std::vector<int> eles;           // eleGroup
    bool hasCut = false;
    bool about = false;
    double p[3] = {0.0, 0.0, 0.0};
};

// add the nodal force block f (size ndfNode) of node nd to the resultant r
// (ncomp components), with the moment of f about p when `about`
void addBlock(double* r, int ncomp, const double* f, int ndfNode, Node* nd,
              const Group& g)
{
    const int nd3 = (ncomp == 6 && ndfNode == 4) ? 3 : ndfNode; // 3D U-P: skip p
    const int n = std::min(nd3, ncomp);
    for (int i = 0; i < n; ++i)
        r[i] += f[i];
    if (!g.about) return;
    const Vector& x = nd->getCrds();
    if (ncomp == 6) {
        const double rx = x(0) - g.p[0];
        const double ry = (x.Size() > 1 ? x(1) : 0.0) - g.p[1];
        const double rz = (x.Size() > 2 ? x(2) : 0.0) - g.p[2];
        const double fx = n > 0 ? f[0] : 0.0, fy = n > 1 ? f[1] : 0.0, fz = n > 2 ? f[2] : 0.0;
        r[3] += ry * fz - rz * fy;
        r[4] += rz * fx - rx * fz;
        r[5] += rx * fy - ry * fx;
    }
    else if (ncomp == 3) {
        const double rx = x(0) - g.p[0];
        const double ry = (x.Size() > 1 ? x(1) : 0.0) - g.p[1];
        const double fx = n > 0 ? f[0] : 0.0, fy = n > 1 ? f[1] : 0.0;
        r[2] += rx * fy - ry * fx;
    }
}

// the term magnitude of addBlock (WP-223 -linear check scale): f holds
// absolute values, the moment of each product term counts in absolute value
void addBlockAbs(double* r, int ncomp, const double* f, int ndfNode, Node* nd,
                 const Group& g)
{
    const int nd3 = (ncomp == 6 && ndfNode == 4) ? 3 : ndfNode;
    const int n = std::min(nd3, ncomp);
    for (int i = 0; i < n; ++i)
        r[i] += f[i];
    if (!g.about) return;
    const Vector& x = nd->getCrds();
    const double rx = std::fabs(x(0) - g.p[0]);
    const double ry = std::fabs((x.Size() > 1 ? x(1) : 0.0) - g.p[1]);
    if (ncomp == 6) {
        const double rz = std::fabs((x.Size() > 2 ? x(2) : 0.0) - g.p[2]);
        const double fx = n > 0 ? f[0] : 0.0, fy = n > 1 ? f[1] : 0.0, fz = n > 2 ? f[2] : 0.0;
        r[3] += ry * fz + rz * fy;
        r[4] += rz * fx + rx * fz;
        r[5] += rx * fy + ry * fx;
    }
    else if (ncomp == 3) {
        const double fx = n > 0 ? f[0] : 0.0, fy = n > 1 ? f[1] : 0.0;
        r[2] += rx * fy + ry * fx;
    }
}

// one node block of a touched element: element force offset + node
struct Contrib {
    int ele;      // index into the touched-element list
    int off;      // offset of the node block in the element force vector
    int ndf;      // node DOFs
    Node* node;
};

} // namespace

int
OPS_LadrunoResponseSpectrumPerMode(void)
{
    AnalysisModel** modelPtr = OPS_GetAnalysisModel();
    AnalysisModel* theModel = modelPtr ? *modelPtr : 0;
    if (theModel == 0 || theModel->getDomainPtr() == 0) {
        opserr << CMD << ": no AnalysisModel - define an analysis and run eigen and modalProperties first\n";
        return -1;
    }
    Domain* domain = theModel->getDomainPtr();
    if (!domain->ladrunoThreadedUpdateAllowed()) {
        opserr << CMD << ": a partitioned (OpenSeesSP) domain is not supported\n";
        return -1;
    }
    DomainModalProperties mp;
    if (domain->getModalProperties(mp) < 0) {
        opserr << CMD << ": eigen and modalProperties have not been called\n";
        return -1;
    }
    const int ncomp = mp.totalMass().Size();       // 3 (2D) or 6 (3D)

    // ---- parse ---------------------------------------------------------
    TimeSeries* ts = 0;
    std::vector<double> Tn, Sa;
    bool useFn = false;
    double scale = 1.0;
    std::vector<int> dirs, modes;
    bool haveModes = false;
    std::deque<Group> reactionSets, eleGroups, inertias;
    bool total = false;
    Group totalGroup;
    totalGroup.key = "reactions";
    Group* last = 0;
    std::set<std::string> keys;
    char tok[256];
    bool linear = false;                  // WP-223
    double linTol = 1.0e-6;
    std::vector<int> linCheck;
    bool linCheckAll = false, haveLinCheck = false, haveLinTol = false;
    bool oneSided = false;                // #1621: F(c + u) - F(c), not the odd part

    while (OPS_GetNumRemainingInputArgs() > 0) {
        const char* opt = OPS_GetStringFromAll(tok, sizeof(tok));
        if (opt == 0) {
            opserr << CMD << ": unreadable argument\n";
            return -1;
        }
        const std::string o(opt);
        if (o == "-ts") {
            int tag;
            int one = 1;
            if (OPS_GetNumRemainingInputArgs() < 1 || OPS_GetIntInput(&one, &tag) < 0) {
                opserr << CMD << ": -ts requires a timeSeries tag\n";
                return -1;
            }
            ts = OPS_getTimeSeries(tag);
            if (ts == 0) {
                opserr << CMD << ": timeSeries " << tag << " not found\n";
                return -1;
            }
        }
        else if (o == "-Tn" || o == "-fn") {
            Tn.clear();
            readList(Tn);
            useFn = (o == "-fn");
        }
        else if (o == "-Sa") {
            Sa.clear();
            readList(Sa);
        }
        else if (o == "-scale") {
            int one = 1;
            if (OPS_GetNumRemainingInputArgs() < 1 || OPS_GetDoubleInput(&one, &scale) < 0) {
                opserr << CMD << ": -scale requires a value\n";
                return -1;
            }
        }
        else if (o == "-dir") {
            readList(dirs);
        }
        else if (o == "-modes") {
            readList(modes);
            haveModes = true;
        }
        else if (o == "-reactions") {
            total = true;
            last = &totalGroup;
        }
        else if (o == "-reactionSet" || o == "-inertia" || o == "-eleGroup") {
            const char* name = OPS_GetNumRemainingInputArgs() > 0 ? OPS_GetStringFromAll(tok, sizeof(tok)) : 0;
            if (name == 0 || name[0] == '\0' || name[0] == '-') {
                opserr << CMD << ": " << o.c_str() << " requires a name\n";
                return -1;
            }
            Group g;
            std::deque<Group>* dst;
            if (o == "-reactionSet") { g.key = std::string("reaction:") + name; dst = &reactionSets; }
            else if (o == "-inertia") { g.key = std::string("inertia:") + name; dst = &inertias; }
            else { g.key = std::string("ele:") + name; dst = &eleGroups; }
            if (!keys.insert(g.key).second) {
                opserr << CMD << ": duplicate group " << g.key.c_str() << "\n";
                return -1;
            }
            if (o == "-eleGroup") {
                const char* e = OPS_GetNumRemainingInputArgs() > 0 ? OPS_GetStringFromAll(tok, sizeof(tok)) : 0;
                if (e == 0 || strcmp(e, "-ele") != 0) {
                    opserr << CMD << ": -eleGroup " << name << " requires -ele $tag ..\n";
                    return -1;
                }
                readList(g.eles);
                if (OPS_GetNumRemainingInputArgs() > 0) {
                    const char* c = OPS_GetStringFromAll(tok, sizeof(tok));
                    if (c != 0 && strcmp(c, "-cut") == 0) {
                        g.hasCut = true;
                        readList(g.nodes);
                        if (g.nodes.empty()) {
                            opserr << CMD << ": -eleGroup " << name << " -cut lists no node\n";
                            return -1;
                        }
                    }
                    else
                        OPS_ResetCurrentInputArg(-1);
                }
                if (g.eles.empty()) {
                    opserr << CMD << ": -eleGroup " << name << " lists no element\n";
                    return -1;
                }
            }
            else {
                readList(g.nodes);
                if (g.nodes.empty()) {
                    opserr << CMD << ": " << o.c_str() << " " << name << " lists no node\n";
                    return -1;
                }
            }
            dst->push_back(g);
            last = &dst->back();
        }
        else if (o == "-about") {
            if (last == 0) {
                opserr << CMD << ": -about must follow -reactions, -reactionSet, -eleGroup or -inertia\n";
                return -1;
            }
            std::vector<double> p;
            readList(p);
            const int ndm = OPS_GetNDM();
            if ((int)p.size() != ndm) {
                opserr << CMD << ": -about takes " << ndm << " coordinates (got " << (int)p.size() << ")\n";
                return -1;
            }
            last->about = true;
            for (int i = 0; i < ndm && i < 3; ++i) last->p[i] = p[i];
        }
        else if (o == "-linear") {
            linear = true;
        }
        else if (o == "-oneSided") {
            oneSided = true;
        }
        else if (o == "-linearTol") {
            int one = 1;
            if (OPS_GetNumRemainingInputArgs() < 1 || OPS_GetDoubleInput(&one, &linTol) < 0
                || !(linTol > 0.0)) {
                opserr << CMD << ": -linearTol requires a positive value\n";
                return -1;
            }
            haveLinTol = true;
        }
        else if (o == "-linearCheck") {
            haveLinCheck = true;
            const char* all = OPS_GetNumRemainingInputArgs() > 0 ? OPS_GetStringFromAll(tok, sizeof(tok)) : 0;
            if (all != 0 && strcmp(all, "all") == 0)
                linCheckAll = true;
            else {
                if (all != 0) OPS_ResetCurrentInputArg(-1);
                readList(linCheck);
                if (linCheck.empty()) {
                    opserr << CMD << ": -linearCheck requires mode numbers or 'all'\n";
                    return -1;
                }
            }
        }
        else {
            opserr << CMD << ": unknown option '" << opt << "'\n";
            return -1;
        }
    }

    // ---- validate --------------------------------------------------------
    if (ts == 0 && (Tn.empty() || Sa.empty())) {
        opserr << CMD << ": give the spectrum as -ts $tag or as -Tn (or -fn) and -Sa lists\n";
        return -1;
    }
    if (ts != 0 && (!Tn.empty() || !Sa.empty())) {
        opserr << CMD << ": -ts and -Tn/-Sa are mutually exclusive\n";
        return -1;
    }
    if (ts == 0) {
        if (useFn)
            for (double& v : Tn) if (v != 0.0) v = 1.0 / v;
        if (Tn.size() != Sa.size()) {
            opserr << CMD << ": -Tn and -Sa have different lengths (" << (int)Tn.size()
                   << " != " << (int)Sa.size() << ")\n";
            return -1;
        }
        for (size_t i = 0; i < Tn.size(); ++i) {
            if (Tn[i] < 0.0 || (i > 0 && Tn[i] <= Tn[i - 1])) {
                opserr << CMD << ": -Tn values must be non-negative and increasing\n";
                return -1;
            }
            if (Sa[i] < 0.0) {
                opserr << CMD << ": -Sa values must be non-negative\n";
                return -1;
            }
        }
    }
    if (dirs.empty()) {
        opserr << CMD << ": -dir $d .. is required\n";
        return -1;
    }
    for (size_t i = 0; i < dirs.size(); ++i) {
        if (dirs[i] < 1 || dirs[i] > ncomp) {
            opserr << CMD << ": direction " << dirs[i] << " out of range 1-" << ncomp << "\n";
            return -1;
        }
        for (size_t j = 0; j < i; ++j)
            if (dirs[j] == dirs[i]) {
                opserr << CMD << ": direction " << dirs[i] << " given twice\n";
                return -1;
            }
    }
    if (!total && reactionSets.empty() && eleGroups.empty() && inertias.empty()) {
        opserr << CMD << ": nothing requested (-reactions, -reactionSet, -eleGroup or -inertia)\n";
        return -1;
    }

    if ((haveLinTol || haveLinCheck) && !linear) {
        opserr << CMD << ": -linearTol and -linearCheck require -linear\n";
        return -1;
    }

    // the stock consistency check: modalProperties of THIS mode set
    ResponseSpectrumAnalysis rsa0(theModel, ts, Tn, Sa, dirs[0], scale);
    if (rsa0.check() < 0)
        return -1;
    // the WP-212 mass guard of -mode k -increment, per direction: no free or
    // no participating mass is refused (stock would answer all zeros)
    for (int d : dirs) {
        ResponseSpectrumAnalysis rsaD(theModel, ts, Tn, Sa, d, scale);
        if (rsaD.checkMass(mp) < 0)
            return -1;
    }
    const int numEigen = domain->getEigenvalues().Size();
    if (!haveModes)
        for (int k = 1; k <= numEigen; ++k) modes.push_back(k);
    if (modes.empty()) {
        opserr << CMD << ": -modes lists no mode\n";
        return -1;
    }
    {
        std::set<int> seen;
        for (int k : modes) {
            if (k < 1 || k > numEigen) {
                opserr << CMD << ": mode " << k << " out of range 1-" << numEigen << "\n";
                return -1;
            }
            if (!seen.insert(k).second) {
                opserr << CMD << ": mode " << k << " given twice\n";
                return -1;
            }
            if (!(mp.eigenvalues()(k - 1) > 0.0)) {
                opserr << CMD << ": mode " << k << " has a non-positive eigenvalue ("
                       << mp.eigenvalues()(k - 1) << "); select modes with -modes\n";
                return -1;
            }
        }
    }

    // -linear self-check modes, as flags on `modes` (WP-223)
    std::vector<char> isCheck(modes.size(), 0);
    for (int m : linCheck) {
        auto it = std::find(modes.begin(), modes.end(), m);
        if (it == modes.end()) {
            opserr << CMD << ": -linearCheck mode " << m << " is not among the computed modes\n";
            return -1;
        }
        isCheck[it - modes.begin()] = 1;
    }
    if (linCheckAll) std::fill(isCheck.begin(), isCheck.end(), 1);

    // ---- supported nodes and the elements a quantity needs ------------------
    std::map<int, int> supIdx;            // node tag -> index into sup
    std::vector<Node*> sup;
    std::vector<char> supMask;            // [sup][6]: DOF carries an SP
    {
        SP_ConstraintIter& sps = domain->getDomainAndLoadPatternSPs();
        SP_Constraint* sp;
        while ((sp = sps()) != 0) {
            const int nt = sp->getNodeTag();
            Node* nd = domain->getNode(nt);
            if (nd == 0) continue;
            auto it = supIdx.find(nt);
            int s;
            if (it == supIdx.end()) {
                s = (int)sup.size();
                supIdx[nt] = s;
                sup.push_back(nd);
                supMask.resize(supMask.size() + 6, 0);
            }
            else
                s = it->second;
            const int dof = sp->getDOF_Number();
            if (dof >= 0 && dof < 6) supMask[s * 6 + dof] = 1;
        }
    }
    for (const Group& g : reactionSets)
        for (int nt : g.nodes) {
            if (domain->getNode(nt) == 0) {
                opserr << CMD << ": " << g.key.c_str() << ": node " << nt << " does not exist\n";
                return -1;
            }
            if (!supIdx.count(nt)) {
                opserr << CMD << ": " << g.key.c_str() << ": node " << nt << " has no SP constraint (not a supported node)\n";
                return -1;
            }
        }
    for (const Group& g : inertias)
        for (int nt : g.nodes)
            if (domain->getNode(nt) == 0) {
                opserr << CMD << ": " << g.key.c_str() << ": node " << nt << " does not exist\n";
                return -1;
            }
    const bool needReactions = total || !reactionSets.empty();

    std::vector<Element*> touched;
    std::map<int, int> touchedIdx;        // element tag -> index into touched
    std::vector<Contrib> supContrib;      // element blocks at supported nodes
    std::vector<int> supOf;               // supContrib -> sup index
    auto touch = [&](Element* e) -> int {
        auto it = touchedIdx.find(e->getTag());
        if (it != touchedIdx.end()) return it->second;
        const int idx = (int)touched.size();
        touched.push_back(e);
        touchedIdx[e->getTag()] = idx;
        return idx;
    };
    if (needReactions && !sup.empty()) {
        // one pass over the element connectivity (no state determination)
        ElementIter& it = domain->getElements();
        Element* e;
        while ((e = it()) != 0) {
            if (e->isSubdomain()) {
                opserr << CMD << ": a subdomain element is not supported\n";
                return -1;
            }
            const int nn = e->getNumExternalNodes();
            Node** np = e->getNodePtrs();
            int off = 0, idx = -1;
            for (int a = 0; a < nn; ++a) {
                const int nd = np[a]->getNumberDOF();
                auto s = supIdx.find(np[a]->getTag());
                if (s != supIdx.end()) {
                    if (idx < 0) idx = touch(e);
                    supContrib.push_back(Contrib{idx, off, nd, np[a]});
                    supOf.push_back(s->second);
                }
                off += nd;
            }
        }
    }
    std::vector<std::vector<Contrib>> eleContrib(eleGroups.size());
    for (size_t gi = 0; gi < eleGroups.size(); ++gi) {
        const Group& g = eleGroups[gi];
        std::set<int> cut(g.nodes.begin(), g.nodes.end()), cutHit;
        std::set<int> seen;
        for (int et : g.eles) {
            Element* e = domain->getElement(et);
            if (e == 0) {
                opserr << CMD << ": " << g.key.c_str() << ": element " << et << " does not exist\n";
                return -1;
            }
            if (!seen.insert(et).second) {
                opserr << CMD << ": " << g.key.c_str() << ": element " << et << " given twice\n";
                return -1;
            }
            const int idx = touch(e);
            const int nn = e->getNumExternalNodes();
            Node** np = e->getNodePtrs();
            int off = 0;
            for (int a = 0; a < nn; ++a) {
                const int nd = np[a]->getNumberDOF();
                if (!g.hasCut || cut.count(np[a]->getTag())) {
                    eleContrib[gi].push_back(Contrib{idx, off, nd, np[a]});
                    cutHit.insert(np[a]->getTag());
                }
                off += nd;
            }
        }
        if (g.hasCut)
            for (int nt : g.nodes)
                if (!cutHit.count(nt)) {
                    opserr << CMD << ": " << g.key.c_str() << ": cut node " << nt
                           << " is on no element of the group\n";
                    return -1;
                }
    }

    // nodes whose trial displacement the touched elements read
    std::vector<Node*> tNodes;
    {
        std::set<int> seen;
        for (Element* e : touched) {
            const int nn = e->getNumExternalNodes();
            Node** np = e->getNodePtrs();
            for (int a = 0; a < nn; ++a)
                if (seen.insert(np[a]->getTag()).second) tNodes.push_back(np[a]);
        }
    }
    std::vector<std::vector<Node*>> inNodes(inertias.size());
    for (size_t gi = 0; gi < inertias.size(); ++gi)
        for (int nt : inertias[gi].nodes) inNodes[gi].push_back(domain->getNode(nt));

    // ---- per-mode scalars (the solveMode expressions, ADR 213 D3b) ----------
    const int nm = (int)modes.size(), ndir = (int)dirs.size();
    const std::vector<double> saOver = LadrunoModeKinds::saPeriods(domain);
    const std::vector<int> kinds = LadrunoModeKinds::get(domain);
    std::vector<double> period(nm), saPeriod(nm), omega(nm), term(nm), kind(nm);
    std::vector<double> SaV(ndir * nm), gamma(ndir * nm);
    {
        std::vector<double> groupT;
        std::vector<int> groupTerm;
        int nterm = 0;
        for (int a = 0; a < nm; ++a) {
            const int k = modes[a] - 1;
            const double lambda = mp.eigenvalues()(k);
            const double w = std::sqrt(lambda);
            const double freq = w / 2.0 / M_PI;
            period[a] = 1.0 / freq;
            const double over = (k < (int)saOver.size()) ? saOver[k] : 0.0;
            saPeriod[a] = over > 0.0 ? over : period[a];
            omega[a] = over > 0.0 ? 2.0 * M_PI / over : w;
            kind[a] = (k < (int)kinds.size()) ? kinds[k] : 0;
            int t = -1;
            if (over > 0.0)
                for (size_t q = 0; q < groupT.size(); ++q)
                    if (groupT[q] == over) { t = groupTerm[q]; break; }
            if (t < 0) {
                t = ++nterm;
                if (over > 0.0) { groupT.push_back(over); groupTerm.push_back(t); }
            }
            term[a] = t;
            for (int d = 0; d < ndir; ++d) {
                SaV[d * nm + a] = rsa0.getSa(saPeriod[a]);
                gamma[d * nm + a] = mp.modalParticipationFactors()(k, dirs[d] - 1);
            }
        }
    }

    // ---- start from the committed state (as -increment does per mode) -------
    if (theModel->revertDomainToLastCommit() < 0) {
        opserr << CMD << ": revertDomainToLastCommit failed\n";
        return -1;
    }
    // Every output is wDiff x (value of Ft - value of Fb): Ft at c + u and Fb at
    // c - u, halved (#1621), or with -oneSided at c for the whole call (the
    // revert above updated the whole domain once).
    const double wDiff = oneSided ? 1.0 : 0.5;
    std::vector<Vector> Ft(touched.size()), Fb(touched.size());
    std::vector<double> Rb(sup.size() * 6, 0.0), Rt(sup.size() * 6, 0.0);
    std::vector<std::vector<double>> Gb(eleGroups.size(), std::vector<double>(ncomp, 0.0));
    auto sumSupports = [&](const std::vector<Vector>& F, std::vector<double>& R) {
        std::fill(R.begin(), R.end(), 0.0);
        for (size_t c = 0; c < supContrib.size(); ++c) {
            const Contrib& b = supContrib[c];
            for (int i = 0; i < b.ndf && i < 6; ++i)
                R[supOf[c] * 6 + i] += F[b.ele](b.off + i);
        }
    };
    auto sumBase = [&]() {
        sumSupports(Fb, Rb);
        for (size_t gi = 0; gi < eleGroups.size(); ++gi) {
            std::fill(Gb[gi].begin(), Gb[gi].end(), 0.0);
            for (const Contrib& b : eleContrib[gi])
                addBlock(Gb[gi].data(), ncomp, &Fb[b.ele](b.off), b.ndf, b.node, eleGroups[gi]);
        }
    };
    if (oneSided) {
        for (size_t i = 0; i < touched.size(); ++i)
            Fb[i] = touched[i]->getResistingForce();
        sumBase();
    }
    // the -linear check of the even part needs F(c), and F(c + u) + F(c - u) of
    // the reference pass
    const bool checkEven = linear && !oneSided;
    std::vector<Vector> Fc(checkEven ? touched.size() : 0), Fsum(Fc.size());
    for (size_t i = 0; i < Fc.size(); ++i)
        Fc[i] = touched[i]->getResistingForce();

    // ---- outputs, flat [dir][mode][comp] -----------------------------------
    const size_t blk = (size_t)ndir * nm * ncomp;
    std::vector<double> outTotal(total ? blk : 0);
    std::vector<std::vector<double>> outSet(reactionSets.size(), std::vector<double>(blk, 0.0));
    std::vector<std::vector<double>> outEle(eleGroups.size(), std::vector<double>(blk, 0.0));
    std::vector<std::vector<double>> outIn(inertias.size(), std::vector<double>(blk, 0.0));
    std::vector<double> fblk(6), ablk(6), mvec(6);
    int rc = 0;

    // the element-based outputs of one pass, in this order:
    // [reactions][reactionSet ..][eleGroup ..], each ncomp long
    const int nOut = (total ? 1 : 0) + (int)reactionSets.size() + (int)eleGroups.size();
    std::vector<double*> dst(nOut);
    auto dstAt = [&](size_t o) {
        int j = 0;
        if (total) dst[j++] = &outTotal[o];
        for (size_t gi = 0; gi < reactionSets.size(); ++gi) dst[j++] = &outSet[gi][o];
        for (size_t gi = 0; gi < eleGroups.size(); ++gi) dst[j++] = &outEle[gi][o];
    };

    // the element forces F at committed + u of mode a, participation factor MPF
    auto trialPass = [&](int a, double MPF, std::vector<Vector>& F) -> int {
        const int k = modes[a] - 1;
        const double lambda = mp.eigenvalues()(k);
        const double mga = SaV[a];                  // the same in every direction
        const double Vscale = mp.eigenVectorScaleFactors()(k);

        // the -increment sequence on the touched objects only: revert and
        // update at the committed state (Domain::revertToLastCommit), then
        // trial = committed + u_k (solveMode) and update (updateDomain).
        // Elements that condense internal DOFs incrementally (ASDShellQ4)
        // depend on the previous trial, so the first update is not skipped.
        for (Node* nd : tNodes) nd->revertToLastCommit();
        for (size_t i = 0; i < touched.size(); ++i) {
            touched[i]->revertToLastCommit();
            if (touched[i]->update() < 0) {
                opserr << CMD << ": element " << touched[i]->getTag() << " failed in update at mode "
                       << modes[a] << "\n";
                return -1;
            }
        }
        for (Node* nd : tNodes) {
            if (nd->getNumEigenvectors() <= k) continue;
            const Matrix& ev = nd->getEigenvectors();
            const int nndf = ev.noRows();
            const Vector& uc = nd->getDisp();
            for (int i = 0; i < std::min(nndf, ncomp); ++i) {
                if (ncomp == 6 && nndf == 4 && i == 3) continue;
                const double V = ev(i, k) * Vscale;
                double u = V * MPF * mga / lambda;
                u = uc(i) + 1.0 * u;
                nd->setTrialDisp(u, i);
            }
        }
        for (size_t i = 0; i < touched.size(); ++i) {
            if (touched[i]->update() < 0) {
                opserr << CMD << ": element " << touched[i]->getTag() << " failed in update at mode "
                       << modes[a] << "\n";
                return -1;
            }
            F[i] = touched[i]->getResistingForce();
        }
        return 0;
    };

    // the element-based outputs of mode a at participation factor MPF,
    // accumulated into the zeroed blocks dst[]
    auto elemPass = [&](int a, double MPF) -> int {
        if (trialPass(a, MPF, Ft) < 0) return -1;
        if (!oneSided) {
            if (trialPass(a, -MPF, Fb) < 0) return -1;
            sumBase();
        }

        int j = 0;
        if (needReactions) {
            sumSupports(Ft, Rt);
            auto addNode = [&](double* r, int s, const Group& g) {
                const int nd = std::min(sup[s]->getNumberDOF(), 6);
                // a reaction exists only on an SP-constrained DOF; at a free
                // DOF the element sum is the mode's out-of-balance force
                for (int i = 0; i < nd; ++i)
                    fblk[i] = supMask[s * 6 + i] ? wDiff * (Rt[s * 6 + i] - Rb[s * 6 + i]) : 0.0;
                addBlock(r, ncomp, fblk.data(), nd, sup[s], g);
            };
            if (total) {
                for (size_t s = 0; s < sup.size(); ++s) addNode(dst[j], (int)s, totalGroup);
                ++j;
            }
            for (size_t gi = 0; gi < reactionSets.size(); ++gi, ++j)
                for (int nt : reactionSets[gi].nodes)
                    addNode(dst[j], supIdx[nt], reactionSets[gi]);
        }
        for (size_t gi = 0; gi < eleGroups.size(); ++gi, ++j) {
            double* r = dst[j];
            for (const Contrib& b : eleContrib[gi])
                addBlock(r, ncomp, &Ft[b.ele](b.off), b.ndf, b.node, eleGroups[gi]);
            for (int i = 0; i < ncomp; ++i) r[i] = wDiff * (r[i] - Gb[gi][i]);
        }
        return 0;
    };

    // modal inertia M (phi s Gamma Sa) = lambda M u_k (no element work)
    auto inertiaPass = [&](int d, int a) {
        const int k = modes[a] - 1;
        const double mga = SaV[d * nm + a];
        const double Vscale = mp.eigenVectorScaleFactors()(k);
        const double MPF = gamma[d * nm + a];
        const size_t o = ((size_t)d * nm + a) * ncomp;
        for (size_t gi = 0; gi < inertias.size(); ++gi) {
            double* r = &outIn[gi][o];
            for (Node* nd : inNodes[gi]) {
                if (nd->getNumEigenvectors() <= k) continue;
                const Matrix& ev = nd->getEigenvectors();
                const int nndf = std::min(ev.noRows(), 6);
                const Matrix& M = nd->getMass();
                for (int i = 0; i < nndf; ++i) {
                    const bool p = (ncomp == 6 && ev.noRows() == 4 && i == 3) || i >= ncomp;
                    ablk[i] = p ? 0.0 : ev(i, k) * Vscale * MPF * mga;
                }
                for (int i = 0; i < nndf; ++i) {
                    double s = 0.0;
                    for (int j = 0; j < nndf; ++j) s += M(i, j) * ablk[j];
                    mvec[i] = s;
                }
                addBlock(r, ncomp, mvec.data(), nndf, nd, inertias[gi]);
            }
        }
    };

    // -linear self-check record (WP-223)
    double linErr = 0.0;
    std::vector<double> linModes;

    if (!linear) {
        // exact: every (direction, mode) at its own amplitude
        for (int d = 0; d < ndir && rc == 0; ++d) {
            for (int a = 0; a < nm && rc == 0; ++a) {
                dstAt(((size_t)d * nm + a) * ncomp);
                rc = elemPass(a, gamma[d * nm + a]);
                if (rc) break;
                inertiaPass(d, a);
            }
        }
    }
    else {
        // WP-223: each mode once, at the direction of largest |Gamma|,
        // scaled to the others by Gamma_d / Gamma_ref
        std::vector<double> chk((size_t)nOut * ncomp);
        // summed term magnitudes, per output component (tSum) and per support DOF
        // (tSup): the odd part, the total force, the even part E(u), and
        // 4 E(u/2) - E(u)
        enum { ODD, TOT, EVEN, GAP, NTERM };
        std::vector<double> tSum[NTERM], tSup[NTERM];
        for (int t = 0; t < NTERM; ++t) {
            tSum[t].resize(chk.size());
            tSup[t].resize(sup.size() * 6);
        }
        std::vector<double*> refs(nOut);
        auto refDir = [&](int a) {
            int dRef = -1;
            double gmax = 0.0;
            for (int d = 0; d < ndir; ++d)
                if (std::fabs(gamma[d * nm + a]) > gmax) { gmax = std::fabs(gamma[d * nm + a]); dRef = d; }
            return dRef;
        };
        // the self-check of mode a: the response at -1/2 the reference amplitude,
        // x -2, against the reference outputs, per output component, relative
        // to the summed magnitude of its terms (a resultant that cancels by
        // equilibrium is round-off of its terms, not of itself), floored at
        // 1e-6 of the terms of the total (committed + increment) forces, the
        // round-off floor of an increment over a preloaded state. The even part
        // is compared term by term, so two members that yielded in opposite
        // senses do not cancel, and its scale includes itself: a component with
        // no odd part (the shortening of a leaning column) is judged by E. Its
        // floor is 1e-5: three states, weighted up to 4, carry more round-off
        auto termOf = [&](int t, const Contrib& b, int i) -> double {
            const int q = b.off + i;
            const double ft = Ft[b.ele](q), fb = Fb[b.ele](q);
            if (t == ODD) return wDiff * std::fabs(ft - fb);
            if (t == TOT) return std::fabs(ft);
            if (!checkEven) return 0.0;
            const double fs = Fsum[b.ele](q), fc = Fc[b.ele](q);
            return t == EVEN ? std::fabs(0.5 * fs - fc)
                             : std::fabs(2.0 * (ft + fb) - 0.5 * fs - 3.0 * fc);
        };
        auto checkMode = [&](int a, int dRef) -> int {
            std::fill(chk.begin(), chk.end(), 0.0);
            for (int j = 0; j < nOut; ++j) dst[j] = &chk[(size_t)j * ncomp];
            if (elemPass(a, -0.5 * gamma[dRef * nm + a]) < 0) return -1;
            linModes.push_back(modes[a]);
            // term magnitudes of the check pass (Ft is its force)
            for (int t = 0; t < NTERM; ++t) {
                std::vector<double>& S = tSum[t];
                std::vector<double>& A = tSup[t];
                std::fill(S.begin(), S.end(), 0.0);
                int j = 0;
                if (needReactions) {
                    std::fill(A.begin(), A.end(), 0.0);
                    for (size_t c = 0; c < supContrib.size(); ++c) {
                        const Contrib& b = supContrib[c];
                        for (int i = 0; i < b.ndf && i < 6; ++i)
                            A[supOf[c] * 6 + i] += termOf(t, b, i);
                    }
                    auto absNode = [&](int jj, int s, const Group& g) {
                        const int nd = std::min(sup[s]->getNumberDOF(), 6);
                        for (int i = 0; i < nd; ++i) fblk[i] = supMask[s * 6 + i] ? A[s * 6 + i] : 0.0;
                        addBlockAbs(&S[(size_t)jj * ncomp], ncomp, fblk.data(), nd, sup[s], g);
                    };
                    if (total) {
                        for (size_t s = 0; s < sup.size(); ++s) absNode(j, (int)s, totalGroup);
                        ++j;
                    }
                    for (size_t gi = 0; gi < reactionSets.size(); ++gi, ++j)
                        for (int nt : reactionSets[gi].nodes) absNode(j, supIdx[nt], reactionSets[gi]);
                }
                for (size_t gi = 0; gi < eleGroups.size(); ++gi, ++j)
                    for (const Contrib& b : eleContrib[gi]) {
                        for (int i = 0; i < b.ndf && i < 6; ++i) fblk[i] = termOf(t, b, i);
                        addBlockAbs(&S[(size_t)j * ncomp], ncomp, fblk.data(), std::min(b.ndf, 6), b.node, eleGroups[gi]);
                    }
            }
            dstAt(((size_t)dRef * nm + a) * ncomp);
            for (int j = 0; j < nOut; ++j) {
                const double* ref = dst[j];
                const double* c = &chk[(size_t)j * ncomp];
                for (int i = 0; i < ncomp; ++i) {
                    const size_t q = (size_t)j * ncomp + i;
                    const double scl = std::max(2.0 * tSum[ODD][q], 1.0e-6 * tSum[TOT][q]);
                    if (scl == 0.0) continue;
                    const double odd = std::fabs(-2.0 * c[i] - ref[i]) / scl;
                    const double even = tSum[GAP][q]
                        / std::max(std::max(scl, tSum[EVEN][q]), 1.0e-5 * tSum[TOT][q]);
                    const double err = std::max(odd, even);
                    linErr = std::max(linErr, err);
                    if (err > linTol) {
                        const int g = j - (total ? 1 : 0);
                        const std::string& key = g < 0 ? totalGroup.key
                            : g < (int)reactionSets.size() ? reactionSets[g].key
                            : eleGroups[g - reactionSets.size()].key;
                        opserr << CMD << " -linear: the response does not scale with the mode's amplitude"
                               << " (mode " << modes[a] << ", " << key.c_str() << " component " << i + 1 << "): ";
                        if (odd > linTol)
                            opserr << "the response at -1/2 the amplitude, x -2, differs from it by ";
                        else
                            opserr << "the two signs of the mode do not meet the same stiffness"
                                   << " (e.g. a member committed past yield or at the edge of a gap), by ";
                        opserr << err << " of the component's terms, over -linearTol " << linTol
                               << ". Drop -linear (the exact per-direction loop) or raise -linearTol\n";
                        return -1;
                    }
                }
            }
            return 0;
        };
        const bool defaultCheck = linCheck.empty() && !linCheckAll;
        int firstLive = -1;
        for (int a = 0; a < nm && rc == 0; ++a) {
            for (int d = 0; d < ndir; ++d) inertiaPass(d, a);
            const int dRef = refDir(a);
            if (dRef < 0) continue;                      // no amplitude: exact zeros
            if (firstLive < 0) firstLive = a;
            const size_t oRef = ((size_t)dRef * nm + a) * ncomp;
            dstAt(oRef);
            rc = elemPass(a, gamma[dRef * nm + a]);
            if (rc) break;
            if (checkEven && (isCheck[a] || a == firstLive))
                for (size_t i = 0; i < touched.size(); ++i) {
                    Fsum[i] = Ft[i];
                    Fsum[i] += Fb[i];
                }
            refs = dst;
            for (int d = 0; d < ndir; ++d) {
                if (d == dRef) continue;
                const double ratio = gamma[d * nm + a] / gamma[dRef * nm + a];
                dstAt(((size_t)d * nm + a) * ncomp);
                for (int j = 0; j < nOut; ++j)
                    for (int i = 0; i < ncomp; ++i)
                        dst[j][i] = ratio == 0.0 ? 0.0 : ratio * refs[j][i];
            }
            if (nOut > 0 && (isCheck[a] || (defaultCheck && a == firstLive)))
                rc = checkMode(a, dRef);
        }
        // the named check modes had no amplitude: check the first that has one
        if (rc == 0 && nOut > 0 && linModes.empty() && firstLive >= 0)
            rc = checkMode(firstLive, refDir(firstLive));
    }

    // ---- leave the touched objects at the committed state -------------------
    for (Node* nd : tNodes) nd->revertToLastCommit();
    for (Element* e : touched) {
        e->revertToLastCommit();
        e->update();
    }
    if (rc) return rc;

    // ---- publish --------------------------------------------------------------
    std::map<const char*, std::vector<double>> data;
    // the map orders its keys by address, so the names sit in one buffer that
    // never reallocates: the key order is the same in every call (#1621)
    std::vector<char> names;
    {
        size_t len = 0;
        for (const auto* gs : {&reactionSets, &eleGroups, &inertias})
            for (const Group& g : *gs) len += g.key.size() + 1;
        names.reserve(len);
    }
    data["shape"] = {(double)ndir, (double)nm, (double)ncomp};
    for (int dd : dirs) data["dirs"].push_back(dd);
    for (int k : modes) data["modes"].push_back(k);
    data["period"] = period;
    data["saPeriod"] = saPeriod;
    data["omega"] = omega;
    data["term"] = term;
    data["kind"] = kind;
    data["Sa"] = SaV;
    data["gamma"] = gamma;
    data["numSupports"] = {(double)sup.size()};
    data["numUpdated"] = {(double)touched.size()};
    if (total) data["reactions"] = outTotal;
    if (linear) {                                  // WP-223
        data["linearCheckModes"] = linModes;
        data["linearCheckError"] = {linErr};
        data["linearTol"] = {linTol};
    }
    auto put = [&](const Group& g, std::vector<double>& v) {
        const size_t at = names.size();
        names.insert(names.end(), g.key.c_str(), g.key.c_str() + g.key.size() + 1);
        data[names.data() + at] = v;
    };
    for (size_t gi = 0; gi < reactionSets.size(); ++gi) put(reactionSets[gi], outSet[gi]);
    for (size_t gi = 0; gi < eleGroups.size(); ++gi) put(eleGroups[gi], outEle[gi]);
    for (size_t gi = 0; gi < inertias.size(); ++gi) put(inertias[gi], outIn[gi]);
    if (OPS_SetDoubleDictListOutput(data) < 0) {
        opserr << CMD << ": failed to set the output\n";
        return -1;
    }
    return 0;
}
