/* ****************************************************************** **
**    OpenSees - Open System for Earthquake Engineering Simulation    **
**          Pacific Earthquake Engineering Research Center            **
** ****************************************************************** */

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

// Ladruno: WP-232m -- mode F's multi-velocity contact step (tests/mpm_contact_interface.md, frozen
// at 9534c9769). Included by LadrunoMPMCore.h only; OpenSees-free like the rest of the core.
// WP-319 (#1330): the normal and the gap of its Amendment 3 (A3.x below): the line between the
// closest points of the two bodies' particle centres at the node. The older rule (K4'' with K5')
// stays as the mutant OLDNORMAL. Amendments 4 and 5 (A4.x, A5.x): a node of a `fix` face whose
// bodies are apart along the held components gets no normal (flag 5); without that rule: the mutant
// HELDNOISE.
//
// Engine::advance hands the step here when at least one `mpm contact` row exists; with no row the
// existing serial / threaded step runs untouched (K2: off is the existing code path, not one field).
//
// THE LAYOUT (§3): NF = K + 1 fields, field 0 the common field, fields 1..K the bodies named in
// rows, ascending. Every per-field nodal array is field-major (scalar f nN + i, vector
// nd (f nN + i) + a), dense, and ZERO outside a step (the step zeroes what it touched).
//
// ONE CODE PATH FOR 1 AND N THREADS (§8): every grid accumulation is a node-centric gather over the
// node -> entry transpose (transposeSerial with one thread, transposeThreaded with several; both
// list a node's entries in ascending entry order, the serial scatter's order), filtered by the
// entry's particle field. Grid-node loops are per node; the order-dependent pieces (each field's
// slave fold order, the pair list, the refusal scan, the tallies, the dumps) are serial and sorted.
// So 1 / 2 / 4 / 8 threads give the same bits, tallies and dumps included.

#ifndef LadrunoMPMContact_h
#define LadrunoMPMContact_h

#include <climits>
#include <limits>
#include <map>
#include <utility>

namespace ladruno_mpm {

// The geometric mirror signs of a slaved ghost (§4.3): q_a = -1 on every axis along which
// imageOfNode mirrors the node, +1 otherwise (imageOfNode's own test). The mass gradient G folds
// with these, whatever the face fixes.
inline void contactImageAxes(const Grid &g, const FaceConditions &fc, long ext, double q[3])
{
  q[0] = q[1] = q[2] = 1.0;
  int ijk[3];
  g.extIJK(ext, ijk);
  for (int d = 0; d < g.ndm; d++)
    if ((ijk[d] < 0 && fc.fixMask[2 * d] != 0u) || (ijk[d] > g.n[d] && fc.fixMask[2 * d + 1] != 0u))
      q[d] = -1.0;
}

// ---- WP-319: Amendment 3's normal and gap, for one pair node -----------------------------
// A body's points are its entries' particle centres relative to the node (A3.2), ND doubles
// each, contiguous. Nothing here allocates. The start, the support points and their ties use the
// points alone, so the result does not depend on the order of the entries, and swapping A and B
// negates it bit for bit.
template <int ND> struct ContactHulls {
  static double dot(const double *a, const double *b)
  {
    double s = 0.0;
    for (int d = 0; d < ND; d++) s += a[d] * b[d];
    return s;
  }
  static void cross(const double *a, const double *b, double *c)
  {
    c[0] = a[1] * b[2] - a[2] * b[1];
    c[1] = a[2] * b[0] - a[0] * b[2];
    c[2] = a[0] * b[1] - a[1] * b[0];
  }
  static bool lexLess(const double *a, const double *b)
  {
    for (int d = 0; d < ND; d++) {
      if (a[d] < b[d]) return true;
      if (a[d] > b[d]) return false;
    }
    return false;
  }
  static const double *lexmin(const double *z, int n)
  {
    const double *m = z;
    for (int e = 1; e < n; e++)
      if (lexLess(z + ND * e, m)) m = z + ND * e;
    return m;
  }
  // A3.3's sup(P, y, s): the largest s (y . z); equal products go to the lexmin of their points
  static const double *sup(const double *z, int n, const double *y, double s)
  {
    const double *m = z;
    double best = s * dot(y, z);
    for (int e = 1; e < n; e++) {
      const double *ze = z + ND * e;
      const double v = s * dot(y, ze);
      if (v > best || (v == best && lexLess(ze, m))) {
        best = v;
        m = ze;
      }
    }
    return m;
  }

  // A3.3's nearest(P): the point y of conv(P_0 .. P_{k-1}), k <= ND + 1, nearest the origin and
  // the points C that carry it. True when the origin is strictly inside a full simplex.
  static bool nearest(const double P[4][3], int k, double y[3], double C[4][3], int &nC)
  {
    double best = std::numeric_limits<double>::infinity();
    int c[3] = {0, -1, -1};
    for (int d = 0; d < ND; d++) y[d] = P[0][d];
    auto offer = [&](const double *v, int i, int j, int l) {
      const double q = dot(v, v);
      if (!(q < best)) return;                   // the first of equals stays
      best = q;
      for (int d = 0; d < ND; d++) y[d] = v[d];
      c[0] = i; c[1] = j; c[2] = l;
    };
    for (int i = 0; i < k; i++) offer(P[i], i, -1, -1);
    for (int i = 0; i < k; i++)
      for (int j = i + 1; j < k; j++) {
        double e[3], v[3];
        for (int d = 0; d < ND; d++) e[d] = P[j][d] - P[i][d];
        const double ee = dot(e, e);
        if (!(ee > 0.0)) continue;
        const double t = -dot(P[i], e) / ee;
        if (!(t > 0.0 && t < 1.0)) continue;
        for (int d = 0; d < ND; d++) v[d] = P[i][d] + t * e[d];
        offer(v, i, j, -1);
      }
    bool inside = false;
    if constexpr (ND == 3) {
      for (int i = 0; i < k; i++)
        for (int j = i + 1; j < k; j++)
          for (int l = j + 1; l < k; l++) {
            double e1[3], e2[3], o[3], m[3], x[3], v[3];
            for (int d = 0; d < 3; d++) {
              e1[d] = P[j][d] - P[i][d];
              e2[d] = P[l][d] - P[i][d];
              o[d] = -P[i][d];
            }
            cross(e1, e2, m);
            const double mm = dot(m, m);
            if (!(mm > (1e-12 * 1e-12) * dot(e1, e1) * dot(e2, e2))) continue;
            cross(o, e2, x);
            const double l1 = dot(x, m) / mm;
            cross(e1, o, x);
            const double l2 = dot(x, m) / mm;
            if (!(l1 > 0.0 && l2 > 0.0 && 1.0 - l1 - l2 > 0.0)) continue;
            const double f = dot(m, P[i]) / mm;
            for (int d = 0; d < 3; d++) v[d] = f * m[d];
            offer(v, i, j, l);
          }
      if (k == 4) {
        double E[3][3], o[3], x[3];
        for (int j = 0; j < 3; j++)
          for (int d = 0; d < 3; d++) E[j][d] = P[j + 1][d] - P[0][d];
        for (int d = 0; d < 3; d++) o[d] = -P[0][d];
        const double size = std::sqrt(dot(E[0], E[0]) * dot(E[1], E[1]) * dot(E[2], E[2]));
        cross(E[1], E[2], x);
        const double D = dot(E[0], x);
        if (std::fabs(D) > 1e-12 * size) {
          const double l1 = dot(o, x) / D;
          cross(o, E[2], x);
          const double l2 = dot(E[0], x) / D;
          cross(E[1], o, x);
          const double l3 = dot(E[0], x) / D;
          inside = l1 > 0.0 && l2 > 0.0 && l3 > 0.0 && 1.0 - l1 - l2 - l3 > 0.0;
        }
      }
    } else if (k == 3) {
      auto det = [](const double *a, const double *b) { return a[0] * b[1] - a[1] * b[0]; };
      double E1[2], E2[2], o[2];
      for (int d = 0; d < 2; d++) {
        E1[d] = P[1][d] - P[0][d];
        E2[d] = P[2][d] - P[0][d];
        o[d] = -P[0][d];
      }
      const double size = std::sqrt(dot(E1, E1) * dot(E2, E2));
      const double D = det(E1, E2);
      if (std::fabs(D) > 1e-12 * size) {
        const double l1 = det(o, E2) / D, l2 = det(E1, o) / D;
        inside = l1 > 0.0 && l2 > 0.0 && 1.0 - l1 - l2 > 0.0;
      }
    }
    nC = 0;
    for (int q = 0; q < 3 && c[q] >= 0; q++) {
      for (int d = 0; d < ND; d++) C[nC][d] = P[c[q]][d];
      nC++;
    }
    return inside;
  }

  // A3.3 (Gilbert, Johnson & Keerthi 1988): y, the shortest vector from A's hull to B's. False:
  // OVERLAP (touching, overlapping or not decided). The !(.. > ..) tests let a NaN leave the loop.
  static bool closest(const double *zA, int nA, const double *zB, int nB, double h, double y[3])
  {
    double W[4][3], W1[4][3], y1[3];
    int nW = 1;
    {
      const double *a = lexmin(zA, nA), *b = lexmin(zB, nB);
      for (int d = 0; d < ND; d++) W[0][d] = y[d] = b[d] - a[d];
    }
    const double touch = (1e-12 * h) * (1e-12 * h);
    for (int it = 0; it < 64; it++) {
      const double q = dot(y, y);
      if (!(q > touch)) return false;
      const double *a = sup(zA, nA, y, 1.0), *b = sup(zB, nB, y, -1.0);
      double *w = W[nW];                         // W holds at most ND points here
      for (int d = 0; d < ND; d++) w[d] = b[d] - a[d];
      for (int i = 0; i < nW; i++) {
        bool same = true;
        for (int d = 0; d < ND; d++) same = same && W[i][d] == w[d];
        if (same) return true;
      }
      if (q - dot(y, w) <= 1e-14 * q) return true;
      int n1 = 0;
      if (nearest(W, nW + 1, y1, W1, n1)) return false;
      if (!(dot(y1, y1) < q)) return true;       // no progress left in double precision
      for (int d = 0; d < ND; d++) y[d] = y1[d];
      nW = n1;
      for (int i = 0; i < nW; i++)
        for (int d = 0; d < ND; d++) W[i][d] = W1[i][d];
    }
    return false;                                // the limit of 64
  }

  // A3.6: the particle's half-extent along the unit vector u
  static double halfExtent(const double *lp, double V0, const double *u)
  {
    bool positive = true, equal = true;
    for (int d = 0; d < ND; d++) {
      positive = positive && lp[d] > 0.0;
      equal = equal && lp[d] == lp[0];
    }
    if (!positive) return ND == 3 ? 0.5 * std::cbrt(V0) : 0.5 * std::sqrt(V0);
    if (equal) return lp[0];
    double s = 0.0;
    for (int d = 0; d < ND; d++) {
      const double t = u[d] * lp[d];
      s += t * t;
    }
    return std::sqrt(s);
  }
};

// Where a pair node's normal came from (A3.3 to A3.5). HELDFLAT: it needs none, because the `fix`
// already keeps the bodies apart there (A5.2, A4.3: flag 5)
enum ContactNormalFrom {
  CNORMAL_NONE = 0, CNORMAL_CLOSEST = 1, CNORMAL_GRADIENT = 2, CNORMAL_CENTROID = 3, CNORMAL_HELDFLAT = 4
};

// A5.2, the held-flat test: with every particle moved towards the other body by half of its OWN
// half-extent, are the two bodies still apart as seen along the components in `held`? Then no
// motion the `fix` allows closes them. A coarse particle behind a face of fine ones cannot decide
// for them: its centre is behind the face by at least its own half-extent. False with nothing held,
// true with everything held. zA, zB: the bodies' points at the node; eA, eB their entries, pOf the
// entry -> particle map; w: room for ND (nA + nB) doubles. The order of the operations is A5.3's.
template <int ND>
inline bool contactHeldFlat(double h, const Particles &P, const std::vector<int> &pOf, const double *zA,
                            const int *eA, int nA, const double *zB, const int *eB, int nB,
                            unsigned held, double *w)
{
  typedef ContactHulls<ND> K;
  int nHeld = 0, ax = 0;
  for (int a = 0; a < ND; a++)
    if (held & (1u << a)) {
      nHeld++;
      ax = a;
    }
  if (nHeld == 0) return false;
  if (nHeld == ND) return true;
  if (nA == 0 || nB == 0) return false;          // cannot happen at a pair node (A3.2)
  double e[3] = {0.0, 0.0, 0.0};                 // the direction the test looks along
  auto half = [&](int k) {                       // half of the own half-extent of entry k's particle
    const int p = pOf[k];
    return 0.5 * K::halfExtent(&P.lp[ND * p], P.V0[p], e);
  };
  const double inf = std::numeric_limits<double>::infinity();
  if (nHeld == 1) {
    e[ax] = 1.0;
    double loA = inf, hiA = -inf, loB = inf, hiB = -inf;
    for (int i = 0; i < nA; i++) {
      const double z = zA[ND * i + ax], r = half(eA[i]);
      loA = std::min(loA, z - r);
      hiA = std::max(hiA, z + r);
    }
    for (int i = 0; i < nB; i++) {
      const double z = zB[ND * i + ax], r = half(eB[i]);
      loB = std::min(loB, z - r);
      hiB = std::max(hiB, z + r);
    }
    return loB > hiA || loA > hiB;               // B above A, or A above B
  }
  // two of three: A3.3's search in the plane of the held components, both together
  double *wA = w, *wB = w + ND * nA, y[3];
  for (int i = 0; i < nA; i++)
    for (int a = 0; a < ND; a++) wA[ND * i + a] = (held & (1u << a)) ? zA[ND * i + a] : 0.0;
  for (int i = 0; i < nB; i++)
    for (int a = 0; a < ND; a++) wB[ND * i + a] = (held & (1u << a)) ? zB[ND * i + a] : 0.0;
  if (!K::closest(wA, nA, wB, nB, h, y)) return false;
  const double q = std::sqrt(K::dot(y, y));
  for (int a = 0; a < ND; a++) e[a] = y[a] / q;  // out of A into B: one inequality is enough
  double hiA = -inf, loB = inf;
  for (int i = 0; i < nA; i++) hiA = std::max(hiA, K::dot(wA + ND * i, e) + half(eA[i]));
  for (int i = 0; i < nB; i++) loB = std::min(loB, K::dot(wB + ND * i, e) - half(eB[i]));
  return loB > hiA;
}

// A5.4: is friction lost at a flag-5 node of a row with mu > 0? Only where a component is free to
// slide and both bodies carry mass there: more than 1e-3 of the heaviest of their own particles at
// the node (not of m_ref, which would silence a light body). mA, mB: the fields' nodal masses.
inline bool contactLosesFriction(const Particles &P, const std::vector<int> &pOf, int nd, unsigned held,
                                 double mA, const int *eA, int nA, double mB, const int *eB, int nB)
{
  bool anyFree = false;
  for (int a = 0; a < nd; a++) anyFree = anyFree || (held & (1u << a)) == 0u;
  if (!anyFree) return false;
  double pA = 0.0, pB = 0.0;
  for (int i = 0; i < nA; i++) pA = std::max(pA, P.m[pOf[eA[i]]]);
  for (int i = 0; i < nB; i++) pB = std::max(pB, P.m[pOf[eB[i]]]);
  return mA > 1e-3 * pA && mB > 1e-3 * pB;
}

// A3.3 to A3.5 with A4.3, at a node that is not held-flat: the unit normal n out of A into B, and
// the unit direction u the gap is measured along: the closest-point line BEFORE the components in
// `held` are dropped, n itself in a fallback. GA, GB are the raw gradients; centroids(c) gives
// A3.4 (ii)'s raw difference.
template <int ND, class Centroids>
inline ContactNormalFrom contactNormal(double h, const double *zA, int nA, const double *zB, int nB,
                                       unsigned held, const double *GA, const double *GB, double mA,
                                       double mB, const Centroids &centroids, double *n, double *u)
{
  typedef ContactHulls<ND> K;
  if (nA == 0 || nB == 0) return CNORMAL_NONE;   // cannot happen at a pair node (A3.2)
  bool anyHeld = false;
  double g[3];                                   // the gradients over the masses, held components 0
  for (int a = 0; a < ND; a++) {
    const bool hd = (held & (1u << a)) != 0u;
    anyHeld = anyHeld || hd;
    g[a] = hd ? 0.0 : GA[a] / mA - GB[a] / mB;
  }
  double y[3];
  if (K::closest(zA, nA, zB, nB, h, y)) {
    double yp[3];
    for (int a = 0; a < ND; a++) yp[a] = (held & (1u << a)) ? 0.0 : y[a];
    const double ny = std::sqrt(K::dot(y, y)), np = std::sqrt(K::dot(yp, yp));
    const bool anyFree = np > 1e-6 * ny;
    if (!anyFree && anyHeld && LADRUNO_MUTATE_MPM != MUT_C_HELDNOISE) return CNORMAL_HELDFLAT;   // A4.3
    if (anyFree && !(anyHeld && K::dot(yp, g) < 0.0)) {
      for (int a = 0; a < ND; a++) {
        n[a] = yp[a] / np;
        u[a] = y[a] / ny;
      }
      return CNORMAL_CLOSEST;
    }
  }
  if (LADRUNO_MUTATE_MPM == MUT_C_NOFALLBACK) return CNORMAL_NONE;
  const double ng = std::sqrt(K::dot(g, g));
  if (h * ng > 1e-2) {
    for (int a = 0; a < ND; a++) n[a] = u[a] = g[a] / ng;
    return CNORMAL_GRADIENT;
  }
  double c[3];
  centroids(c);
  for (int a = 0; a < ND; a++)
    if (held & (1u << a)) c[a] = 0.0;
  const double nc = std::sqrt(K::dot(c, c));
  if (nc > 1e-2 * h) {
    for (int a = 0; a < ND; a++) n[a] = u[a] = c[a] / nc;
    return CNORMAL_CENTROID;
  }
  return CNORMAL_NONE;
}

// A3.6: the gap d along u between A's farthest extent and B's nearest one, over the entries
// eA, eB (their points zA, zB; pOf maps an entry to its particle)
template <int ND>
inline double contactGap(const Particles &P, const std::vector<int> &pOf, const double *zA,
                         const int *eA, int nA, const double *zB, const int *eB, int nB,
                         const double *u)
{
  typedef ContactHulls<ND> K;
  double farA = -std::numeric_limits<double>::infinity();
  double nearB = std::numeric_limits<double>::infinity();
  for (int e = 0; e < nA; e++) {
    const int p = pOf[eA[e]];
    farA = std::max(farA, K::dot(zA + ND * e, u) + K::halfExtent(&P.lp[ND * p], P.V0[p], u));
  }
  for (int e = 0; e < nB; e++) {
    const int p = pOf[eB[e]];
    nearB = std::min(nearB, K::dot(zB + ND * e, u) - K::halfExtent(&P.lp[ND * p], P.V0[p], u));
  }
  return nearB - farA;
}

// The serial node -> entry transpose: touched in first-touch order (the serial P2G's), pOf,
// tSlot, and tEntry[tPtr[t] ..) the entries of node touched[t] in ascending entry order --
// what transposeThreaded builds, with one block.
inline void Engine::transposeSerial()
{
  const int N = P.size();
  const long total = supStart[N];
  const long nN = grid.numNodes();
  if ((long)tSlot.size() != nN) tSlot.assign((size_t)nN, 0);
  pOf.resize((size_t)total);
  touched.clear();
  for (int p = 0; p < N; p++)
    for (long k = supStart[p]; k < supStart[p + 1]; k++) {
      pOf[k] = p;
      const long i = supNode[k];
      if (!gmark[i]) {
        gmark[i] = 1;
        tSlot[i] = (int)touched.size();
        touched.push_back(i);
      }
    }
  const long nT = (long)touched.size();
  nTouchedP2G = (int)nT;
  tPtr.assign((size_t)nT + 1, 0);
  for (long k = 0; k < total; k++) tPtr[tSlot[supNode[k]] + 1]++;
  for (long t = 0; t < nT; t++) tPtr[t + 1] += tPtr[t];
  tHist.assign(tPtr.begin(), tPtr.begin() + nT);      // the write cursors
  tEntry.resize((size_t)total);
  for (long k = 0; k < total; k++) tEntry[tHist[tSlot[supNode[k]]]++] = (int)k;
}

inline int Engine::advanceContact(double dt, double lambda, MaterialPoints &mats, std::string &err)
{
  const int N = P.size(), nd = grid.ndm, nvv = nv();
  const bool thr = nThreads > 1 && parFor != nullptr;
  lastXferThreads = thr ? nThreads : 1;
  lastMatThreads = (thr && matThreaded) ? nThreads : 1;
  lastMatFail = -1;
  // §7: the tallies and the dumps are of this attempt
  ctLast = ContactTally();
  ctLast.accepted = 0;
  ctRefused = false;
  contactNodesDump.clear();
  contactGridDump.clear();
  if (N == 0) {
    ctLast.accepted = 1;
    ctSteps++;
    return 0;
  }
  if (!bodyForce.empty() && (long)bodyForce.size() != (long)nd * N) {
    err = "the particle body force holds " + std::to_string((long long)bodyForce.size()) +
          " values for " + std::to_string(N) + " particles (ndm per particle): set it again;"
          " step refused, nothing changed";
    return -1;
  }

  // ---- §3.1: the fields ------------------------------------------------------------
  std::vector<int> cBody(1, 0);                        // field f >= 1 -> its body; [0] unused
  for (const auto &r : contact) {
    cBody.push_back(r.first.first);
    cBody.push_back(r.first.second);
  }
  std::sort(cBody.begin() + 1, cBody.end());
  cBody.erase(std::unique(cBody.begin() + 1, cBody.end()), cBody.end());
  const int NF = (int)cBody.size();
  std::map<int, int> fob;
  for (int f = 1; f < NF; f++) fob[cBody[f]] = f;
  std::vector<double> muF((size_t)NF * NF, -1.0);      // < 0: not joined
  for (const auto &r : contact) {
    const int fa = fob[r.first.first], fb = fob[r.first.second];
    muF[(size_t)fa * NF + fb] = muF[(size_t)fb * NF + fa] = r.second;
  }

  // 1 thread: the loop body on [0, n); several: forBlocks (block count blocksFor(n) = nbOf(n))
  auto nbOf = [&](long n) -> int { return thr ? blocksFor(n) : 1; };
  auto pfor = [&](long n, const auto &body) {
    if (n <= 0) return;
    if (thr) forBlocks(n, blocksFor(n), body);
    else body(0L, n, 0);
  };
  const int nbP = nbOf(N);

  PhaseRun ph(phaseHook);             // profiler phases (timing only)
  QuietSpan quiet(*this);             // the split path's sleeping workers (timing only)
  ph.go(PH_SUPPORT);
  cField.resize((size_t)N);
  pfor(N, [&](long lo, long hi, int) {
    for (long p = lo; p < hi; p++) {
      const auto it = fob.find(P.body[p]);
      cField[p] = (it == fob.end()) ? 0 : it->second;
    }
  });
  if (thr) buildSupportsThreaded();
  else buildSupports();
  if (supStart[N] >= (long)INT_MAX) {  // the transpose indexes entries with int
    err = "contact: the particle supports hold " + std::to_string((long long)supStart[N]) +
          " entries, beyond the contact step's int-indexed transpose; step refused, nothing changed";
    ph.stop();
    return -1;
  }

  // ---- §4.2: per-field P2G, a gather filtered by field ---------------------------------
  ph.go(PH_TRANSPOSE);
  if (thr) transposeThreaded();
  else transposeSerial();
  ph.go(PH_P2G);
  const long nT = nTouchedP2G;
  const long nN = grid.numNodes();
  const size_t nS = (size_t)NF * (size_t)nN, nV = nS * (size_t)nd;
  if (cm.size() != nS) { cm.assign(nS, 0.0); cact.assign(nS, 0); }
  if (cp.size() != nV) {
    cp.assign(nV, 0.0); cfi.assign(nV, 0.0); cfe.assign(nV, 0.0); cG.assign(nV, 0.0);
    cv1.assign(nV, 0.0); ca.assign(nV, 0.0); cvs.assign(nV, 0.0);
  }
  auto SI = [&](int f, long i) -> size_t { return (size_t)f * (size_t)nN + (size_t)i; };
  auto VI = [&](int f, long i) -> size_t { return ((size_t)f * (size_t)nN + (size_t)i) * (size_t)nd; };
  // zero every field at every node of this step and release the shared marks: the arrays are
  // zero outside a step again (§3.2), and the grid is as clearGrid leaves it
  auto cleanup = [&]() {
    const long nA = (long)touched.size();
    pfor(nA, [&](long lo, long hi, int) {
      for (long t = lo; t < hi; t++) {
        const long i = touched[t];
        for (int f = 0; f < NF; f++) {
          const size_t s = SI(f, i), v = s * (size_t)nd;
          cm[s] = 0.0;
          cact[s] = 0;
          for (int a = 0; a < nd; a++)
            cp[v + a] = cfi[v + a] = cfe[v + a] = cG[v + a] = cv1[v + a] = ca[v + a] =
            cvs[v + a] = 0.0;
        }
        gmark[i] = 0;
        gslave[i] = 0;
        if (thr) tMark.a[i].store(0, std::memory_order_relaxed);
      }
    });
    touched.clear();
    slave.clear(); slaveImg.clear(); slaveSg.clear();
    nTouchedP2G = 0;
  };

  const double mref = thr ? massRefThreaded() : massRef();    // m_ref: global, every field (§3.3)
  double b[3];
  for (int d = 0; d < 3; d++) b[d] = lambda * par.gravity[d];
  const bool al = par.antiLocking != 0;
  // pass A: the mass and the mass gradient G (Q6), per field
  pfor(nT, [&](long lo, long hi, int) {
    for (long t = lo; t < hi; t++) {
      const long i = touched[t];
      for (int e = tPtr[t]; e < tPtr[t + 1]; e++) {
        const long k = tEntry[e];
        const int p = pOf[k], f = cField[p];
        const double mp = P.m[p];
        cm[SI(f, i)] += supS[k] * mp;
        const double *g = &supdS[nd * k];
        double *G = &cG[VI(f, i)];
        for (int a = 0; a < nd; a++) G[a] += mp * g[a];
      }
    }
  });
  // the anti-locking path from the particle's OWN field mass at its corners (§4.2), its pbar,
  // and where its corners sit among its support entries
  if (al) {
    const double mcut0 = par.masscut * mref;
    talFlag.resize((size_t)N);
    pbarP.resize((size_t)N);
    cornerOfEntry.resize((size_t)supStart[N]);
    blkFirst.assign((size_t)nbP, -1);
    pfor(N, [&](long lo, long hi, int bl) {
      for (long p = lo; p < hi; p++) {
        const int f = cField[p];
        long ce[8];
        double gN[8][3];
        const int nc = cellCorners(grid, &P.x[nd * p], ce, gN);
        unsigned char fl = 1;
        for (int k = 0; k < nc; k++) {
          const double m = cm[SI(f, ce[k])];
          if (!(m > 0.0 && imageCutoffMass(grid, par.basis, fc, ce[k], m) > mcut0)) {
            fl = 2;
            break;
          }
        }
        talFlag[p] = fl;
        for (long k = supStart[p]; k < supStart[p + 1]; k++) cornerOfEntry[k] = -1;
        if (fl != 1) continue;
        double sg[3][3];
        voigtToTensor(&P.sig[nvv * p], sg);
        double pbar = 0.0;
        for (int a = 0; a < nd; a++) pbar += sg[a][a];
        pbar /= nd;
        pbarP[p] = pbar;
        for (int c = 0; c < nc; c++) {
          long k = supStart[p];
          while (k < supStart[p + 1] && supNode[k] != ce[c]) k++;
          if (k == supStart[p + 1]) {                  // J3 broken: the gather cannot place it
            if (blkFirst[bl] < 0) blkFirst[bl] = (int)p;
            break;
          }
          cornerOfEntry[k] = (signed char)c;
        }
      }
    });
    for (int bl = 0; bl < nbP; bl++)
      if (blkFirst[bl] >= 0) {
        err = "contact: a cell corner of particle " + std::to_string((long long)P.id[blkFirst[bl]]) +
              " lies outside its support (J3), which the contact gather cannot place; step"
              " refused, nothing changed";
        ph.stop();
        cleanup();
        return -1;
      }
  }
  // pass B: momentum, external and internal force (with the corner term), per field, in the
  // serial per-entry expressions (Core.h's P2G, Threads.h's forceNode)
  pfor(nT, [&](long lo, long hi, int) {
    for (long t = lo; t < hi; t++) {
      const long i = touched[t];
      for (int e = tPtr[t]; e < tPtr[t + 1]; e++) {
        const long k = tEntry[e];
        const int p = pOf[k];
        const size_t v = VI(cField[p], i);
        const double mp = P.m[p], Vp = P.V[p];
        const double *bfp = bodyForce.empty() ? nullptr : &bodyForce[nd * p];
        double sg[3][3];
        voigtToTensor(&P.sig[nvv * p], sg);
        const bool avg = al && talFlag[p] == 1;
        const double pbar = avg ? pbarP[p] : 0.0;
        const double S = supS[k];
        const double *g = &supdS[nd * k];
        for (int a = 0; a < nd; a++) {
          cp[v + a]  += S * mp * P.v[nd * p + a];
          cfe[v + a] += S * mp * (bfp ? b[a] + bfp[a] : b[a]);
          if (LADRUNO_MUTATE_MPM != MUT_ZERO) {
            double s = 0.0;
            for (int c = 0; c < nd; c++) s += sg[a][c] * g[c];
            if (avg) s -= pbar * g[a];
            cfi[v + a] -= Vp * s;
          }
        }
        if (avg && LADRUNO_MUTATE_MPM != MUT_ZERO && cornerOfEntry[k] >= 0) {
          const int c = cornerOfEntry[k];
          const double ac = (nd == 3) ? 0.25 / grid.h : 0.5 / grid.h;   // cellCorners' gN
          for (int a = 0; a < nd; a++) {
            const double gNa = ((c >> a) & 1) ? ac : -ac;
            cfi[v + a] -= Vp * pbar * gNa;
          }
        }
      }
    }
  });

  // ---- §4.3: image folds, per field (B-spline grids with a `fix` face) -------------------
  std::vector<long>   slaveT;          // union slave s -> its touched slot
  std::vector<double> slaveQ;          // union slave s -> the geometric mirror signs (G)
  std::vector<int>    fsPtr((size_t)NF + 1, 0);
  std::vector<int>    fsIdx;           // field f's slaves, fsIdx[fsPtr[f] ..), in its first-touch order
  if (isBSpline(par.basis)) {
    tImg.resize((size_t)nT);
    tSg.resize((size_t)3 * nT);
    pfor(nT, [&](long lo, long hi, int) {
      for (long t = lo; t < hi; t++) {
        long img = -1;
        tImg[t] = imageOfNode(grid, par.basis, fc, touched[t], img, &tSg[3 * t]) ? img : -1;
      }
    });
    // the union slave list in the serial first-touch order; an untouched image joins `touched`
    std::vector<std::pair<int, long>> order;
    for (long t = 0; t < nT; t++)
      if (tImg[t] >= 0) order.push_back(std::make_pair(tEntry[tPtr[t]], t));
    std::sort(order.begin(), order.end());
    for (size_t q = 0; q < order.size(); q++) {
      const long t = order[q].second, i = touched[t], img = tImg[t];
      gslave[i] = 1;
      slave.push_back(i);
      slaveImg.push_back(img);
      slaveT.push_back(t);
      for (int d = 0; d < 3; d++) slaveSg.push_back(tSg[3 * t + d]);
      double q3[3];
      contactImageAxes(grid, fc, i, q3);
      for (int d = 0; d < 3; d++) slaveQ.push_back(q3[d]);
      if (!gmark[img]) { gmark[img] = 1; touched.push_back(img); }
    }
    // field f's slaves: the union slaves field f touches, by their first field-f entry
    const size_t nSl = slave.size();
    std::vector<int> firstE(nSl * (size_t)NF, -1);
    for (size_t s = 0; s < nSl; s++) {
      const long t = slaveT[s];
      for (int e = tPtr[t]; e < tPtr[t + 1]; e++) {
        const int k = tEntry[e], f = cField[pOf[k]];
        if (firstE[s * NF + f] < 0) firstE[s * NF + f] = k;
      }
    }
    std::vector<std::pair<int, int>> fo;
    for (int f = 0; f < NF; f++) {
      fo.clear();
      for (size_t s = 0; s < nSl; s++)
        if (firstE[s * NF + f] >= 0) fo.push_back(std::make_pair(firstE[s * NF + f], (int)s));
      std::sort(fo.begin(), fo.end());
      for (const auto &x : fo) fsIdx.push_back(x.second);
      fsPtr[f + 1] = (int)fsIdx.size();
    }
    // the folds: mass +, momentum and forces with R, G with the geometric signs
    for (int f = 0; f < NF; f++)
      for (int q = fsPtr[f]; q < fsPtr[f + 1]; q++) {
        const size_t s = (size_t)fsIdx[q];
        const size_t vg = VI(f, slave[s]), vi = VI(f, slaveImg[s]);
        cm[SI(f, slaveImg[s])] += cm[SI(f, slave[s])];
        for (int a = 0; a < nd; a++) {
          cp[vi + a]  += slaveSg[3 * s + a] * cp[vg + a];
          cfi[vi + a] += slaveSg[3 * s + a] * cfi[vg + a];
          cfe[vi + a] += slaveSg[3 * s + a] * cfe[vg + a];
          cG[vi + a]  += slaveQ[3 * s + a] * cG[vg + a];
        }
      }
    // zeroFaceOdd per field; G's face-axis component zeroed on a `fix` face's layer
    const long nA0 = (long)touched.size();
    pfor(nA0, [&](long lo, long hi, int) {
      for (long t = lo; t < hi; t++) {
        const long i = touched[t];
        int ijk[3];
        grid.extIJK(i, ijk);
        for (int d = 0; d < nd; d++) {
          unsigned m = 0u;
          if (ijk[d] == 0) m |= fc.fixMask[2 * d];
          if (ijk[d] == grid.n[d]) m |= fc.fixMask[2 * d + 1];
          if (m == 0u) continue;
          for (int f = 0; f < NF; f++) {
            const size_t v = VI(f, i);
            cG[v + d] = 0.0;
            for (int a = 0; a < nd; a++)
              if (m & (1u << a)) cp[v + a] = cfi[v + a] = cfe[v + a] = 0.0;
          }
        }
      }
    });
  }
  const long nAll = (long)touched.size();

  // ---- §4.4: per-field trial update (undamped) and the full conditions -----------------
  ph.go(PH_GRID);
  const double mcut = par.masscut * mref;
  std::vector<int> nodeNA((size_t)nAll, 0), nodeFA((size_t)nAll, -1), nodeFB((size_t)nAll, -1);
  pfor(nAll, [&](long lo, long hi, int) {
    for (long t = lo; t < hi; t++) {
      const long i = touched[t];
      if (gslave[i]) continue;          // set from the image below
      int na = 0, f0 = -1, f1 = -1;
      for (int f = 0; f < NF; f++) {
        const size_t s = SI(f, i), v = s * (size_t)nd;
        const double m = cm[s];
        const bool act = m > 0.0 && imageCutoffMass(grid, par.basis, fc, i, m) > mcut;
        cact[s] = act ? 1 : 0;
        if (!act) {
          for (int a = 0; a < nd; a++) cv1[v + a] = ca[v + a] = 0.0;
          continue;
        }
        double v1[3];
        for (int a = 0; a < nd; a++) {
          const double vn = cp[v + a] / m;
          ca[v + a] = vn;               // vn, until §4.9 turns it into the FLIP increment
          const double fsum = cfi[v + a] + cfe[v + a];
          v1[a] = vn + dt * fsum / m;
        }
        applyConditions(i, v1, true);
        for (int a = 0; a < nd; a++) cv1[v + a] = v1[a];
        na++;
        if (f0 < 0) f0 = f;
        else if (f1 < 0) f1 = f;
      }
      nodeNA[t] = na;
      nodeFA[t] = f0;
      nodeFB[t] = f1;
    }
  });

  // ---- §4.5: classification, every node before any correction (K6, K6a) ------------------
  std::vector<std::pair<long, long>> cand;      // (node id, slot) of the nodes with >= 2 fields
  for (long t = 0; t < nAll; t++)
    if (nodeNA[t] >= 2) cand.push_back(std::make_pair(touched[t], t));
  std::sort(cand.begin(), cand.end());
  std::vector<long> pairT;
  long nRef = 0, refT = -1;
  for (const auto &c : cand) {
    const long t = c.second;
    const bool ok = nodeNA[t] == 2 && muF[(size_t)nodeFA[t] * NF + nodeFB[t]] >= 0.0;
    if (ok) pairT.push_back(t);
    else {
      if (refT < 0) refT = t;
      nRef++;
    }
  }
  if (nRef > 0) {
    const long i = touched[refT];
    std::string labels;
    for (int f = 0; f < NF; f++) {
      if (!cact[SI(f, i)]) continue;
      if (!labels.empty()) labels += ", ";
      if (f > 0) {
        labels += "body " + std::to_string(cBody[f]);
        continue;
      }
      // the common field: the distinct bodies of its particles with an entry at the node or
      // at a ghost slaved to it
      std::vector<int> bs;
      auto collect = [&](long t) {
        if (t < 0 || t >= nT) return;
        for (int e = tPtr[t]; e < tPtr[t + 1]; e++) {
          const int p = pOf[tEntry[e]];
          if (cField[p] == 0) bs.push_back(P.body[p]);
        }
      };
      collect(refT);
      for (size_t s = 0; s < slave.size(); s++)
        if (slaveImg[s] == i) collect(slaveT[s]);
      std::sort(bs.begin(), bs.end());
      bs.erase(std::unique(bs.begin(), bs.end()), bs.end());
      labels += "common (bodies";
      for (int bb : bs) labels += " " + std::to_string(bb);
      labels += ")";
    }
    const std::string id = std::to_string((long long)grid.publicId(i));
    if (nodeNA[refT] >= 3)
      err = "contact: grid node " + id + " carries the mass of " + std::to_string(nodeNA[refT]) +
            " fields (" + labels + "); v1 admits at most two contacting fields per node (232m K6);"
            " step refused, nothing changed";
    else
      err = "contact: grid node " + id + " carries the mass of two fields with no `mpm contact`"
            " row between them (" + labels + "): they would pass through each other (232m K6a);"
            " add a row; step refused, nothing changed";
    ctLast.nRefused = nRef;
    ctRefused = true;
    ph.stop();
    cleanup();
    return -1;
  }

  // ---- §4.6-§4.8: the normal, the impulse, the conditions again (per pair node) ----------
  const long nPair = (long)pairT.size();
  const int RL = 13 + 9 * nd;                    // a pair record (§7; d appended, Amendment 1 A1.7)
  // WP-319: the mutant OLDNORMAL is the rule before Amendment 3 (§4.6 with A2.1, A1.1, d <= 0)
  const bool oldRule = LADRUNO_MUTATE_MPM == MUT_C_OLDNORMAL;
  const double dClosed = oldRule ? 0.0 : 1e-12 * grid.h;      // A3.6: closed <=> d <= dClosed
  // OLDNORMAL only (A1.1): the slaves of each image, so the extents see the ghosts' entries
  std::vector<std::pair<long, int>> imgSl;
  if (oldRule) {
    for (size_t s = 0; s < slave.size(); s++) imgSl.push_back(std::make_pair(slaveImg[s], (int)s));
    std::sort(imgSl.begin(), imgSl.end());
  }
  // OLDNORMAL only (A1.1): over the entries (S > 0) at touched slot ts of fields fA / fB, A's
  // farthest extent x.n + l_p (max) and B's nearest x.n - l_p (min); x reflected about c2/2 on
  // the axes `mir`
  auto extentAt = [&](long ts, int fA, int fB, const double *n, const int *mir, const double *c2,
                      double &eA, double &eB) {
    if (ts < 0 || ts >= nT) return;              // an image no entry touched directly
    for (int e = tPtr[ts]; e < tPtr[ts + 1]; e++) {
      const int k = tEntry[e];
      if (!(supS[k] > 0.0)) continue;
      const int p = pOf[k], f = cField[p];
      if (f != fA && f != fB) continue;
      double xn = 0.0, l = 0.0;
      for (int a = 0; a < nd; a++) {
        const double xa = mir[a] ? c2[a] - P.x[nd * p + a] : P.x[nd * p + a];
        xn += xa * n[a];
      }
      for (int a = 0; a < nd; a++) l += std::fabs(n[a]) * P.lp[nd * p + a];
      if (f == fA) eA = std::max(eA, xn + l);
      else eB = std::min(eB, xn - l);
    }
  };
  // A3.2: each block's buffers for one pair node's points: A's and B's centres relative to the
  // node, and their entry indices, up to maxE entries per field; in 3D also A4.2's copy of the
  // points without their free component. Sized here, before the loop.
  long maxE = 0;
  if (!oldRule)
    for (long q = 0; q < nPair; q++)
      if (pairT[q] < nT) maxE = std::max(maxE, (long)(tPtr[pairT[q] + 1] - tPtr[pairT[q]]));
  const size_t zStride = (size_t)((nd == 3 ? 4 : 2) * nd * maxE + 8), kStride = (size_t)(2 * maxE + 16);
  if (nPair > 0) {
    const size_t nbQ = (size_t)nbOf(nPair);
    if (pairZ.size() < nbQ * zStride) pairZ.resize(nbQ * zStride);
    if (pairE.size() < nbQ * kStride) pairE.resize(nbQ * kStride);
  }
  std::vector<double> rec((size_t)nPair * RL, 0.0), pairN((size_t)nPair * nd, 0.0),
      pairMr((size_t)nPair, 0.0), pairEd((size_t)nPair, 0.0);
  std::vector<unsigned char> pairFrom((size_t)nPair, CNORMAL_NONE),
      pairLost((size_t)nPair, 0);                // A5.4: a flag-5 node that loses friction
  pfor(nPair, [&](long lo, long hi, int bl) {
    double *zA = pairZ.data() + (size_t)bl * zStride, *zB = zA + (size_t)nd * maxE;
    int *eA = pairE.data() + (size_t)bl * kStride, *eB = eA + maxE;
    for (long q = lo; q < hi; q++) {
      const long t = pairT[q], i = touched[t];
      const int fA = nodeFA[t], fB = nodeFB[t];
      const double mu = muF[(size_t)fA * NF + fB];
      const double mA = cm[SI(fA, i)], mB = cm[SI(fB, i)];
      const double *GA = &cG[VI(fA, i)], *GB = &cG[VI(fB, i)];
      double *vA = &cv1[VI(fA, i)], *vB = &cv1[VI(fB, i)];
      double *r = &rec[(size_t)q * RL];
      double *n = &pairN[(size_t)q * nd];
      double u[3] = {0.0, 0.0, 0.0}, dgap = 0.0;
      // A2.1: the components a `fix` holds at the node (the fix part of applyConditions, the
      // same in every field)
      unsigned held = 0u;
      int ijkN[3];
      grid.extIJK(i, ijkN);
      for (int d = 0; d < nd; d++) {
        if (ijkN[d] <= 0) held |= fc.fixMask[2 * d];
        if (ijkN[d] >= grid.n[d]) held |= fc.fixMask[2 * d + 1];
      }
      int nEA = 0, nEB = 0;
      ContactNormalFrom from = CNORMAL_NONE;
      if (!oldRule) {
        // A3.2: the node's own entries with S > 0; no ghost entries, no other threshold
        double X[3];
        for (int a = 0; a < nd; a++) X[a] = grid.x0[a] + ijkN[a] * grid.h;
        if (t < nT)
          for (int e = tPtr[t]; e < tPtr[t + 1]; e++) {
            const int k = tEntry[e];
            if (!(supS[k] > 0.0)) continue;
            const int p = pOf[k], f = cField[p];
            if (f != fA && f != fB) continue;
            double *z = (f == fA) ? zA + (size_t)nd * nEA : zB + (size_t)nd * nEB;
            for (int a = 0; a < nd; a++) z[a] = P.x[nd * p + a] - X[a];
            if (f == fA) eA[nEA++] = k;
            else eB[nEB++] = k;
          }
        // A3.4 (ii): the difference of the centroids, weights S V, entries in ascending order
        auto centroids = [&](double *c) {
          double xc[2][3];
          for (int b2 = 0; b2 < 2; b2++) {
            const double *z = b2 ? zB : zA;
            const int *ke = b2 ? eB : eA, m = b2 ? nEB : nEA;
            double sw = 0.0, sz[3] = {0.0, 0.0, 0.0};
            for (int e = 0; e < m; e++) {
              const double w = supS[ke[e]] * P.V[pOf[ke[e]]];
              sw += w;
              for (int a = 0; a < nd; a++) sz[a] += w * z[(size_t)nd * e + a];
            }
            for (int a = 0; a < nd; a++) xc[b2][a] = sz[a] / sw;
          }
          for (int a = 0; a < nd; a++) c[a] = xc[1][a] - xc[0][a];
        };
        // A5.2, before A3.3, at the nodes of a `fix` face only
        double *w = zB + (size_t)nd * maxE;
        const bool heldFlat = held != 0u && LADRUNO_MUTATE_MPM != MUT_C_HELDNOISE &&
            (nd == 3 ? contactHeldFlat<3>(grid.h, P, pOf, zA, eA, nEA, zB, eB, nEB, held, w)
                     : contactHeldFlat<2>(grid.h, P, pOf, zA, eA, nEA, zB, eB, nEB, held, w));
        if (heldFlat) from = CNORMAL_HELDFLAT;
        else
          from = (nd == 3) ? contactNormal<3>(grid.h, zA, nEA, zB, nEB, held, GA, GB, mA, mB, centroids, n, u)
                           : contactNormal<2>(grid.h, zA, nEA, zB, nEB, held, GA, GB, mA, mB, centroids, n, u);
        if (from == CNORMAL_HELDFLAT && mu > 0.0)
          pairLost[q] = contactLosesFriction(P, pOf, nd, held, mA, eA, nEA, mB, eB, nEB) ? 1 : 0;
      } else {
        // OLDNORMAL, K4'' (§4.6 with A2.1): the larger gradient, held components zeroed first
        double gA[3], gB[3], sA = 0.0, sB = 0.0;
        for (int a = 0; a < nd; a++) {
          gA[a] = (held & (1u << a)) ? 0.0 : GA[a];
          gB[a] = (held & (1u << a)) ? 0.0 : GB[a];
        }
        for (int a = 0; a < nd; a++) sA += gA[a] * gA[a];
        for (int a = 0; a < nd; a++) sB += gB[a] * gB[a];
        const double NA = std::sqrt(sA), NB = std::sqrt(sB);
        from = CNORMAL_CLOSEST;                    // the mutant counts no fallback
        if (NA > NB) {
          for (int a = 0; a < nd; a++) n[a] = gA[a] / NA;
        } else if (NB > NA) {
          for (int a = 0; a < nd; a++) n[a] = -gB[a] / NB;
        } else {
          double dd[3], sD = 0.0;
          for (int a = 0; a < nd; a++) dd[a] = gA[a] - gB[a];
          for (int a = 0; a < nd; a++) sD += dd[a] * dd[a];
          const double ND = std::sqrt(sD);
          if (ND > 0.0) for (int a = 0; a < nd; a++) n[a] = dd[a] / ND;
          else from = CNORMAL_NONE;
        }
      }
      pairFrom[q] = (unsigned char)from;
      const bool zeroN = from == CNORMAL_NONE || from == CNORMAL_HELDFLAT;
      if (LADRUNO_MUTATE_MPM == MUT_C_NORMALFLIP && !zeroN)
        for (int a = 0; a < nd; a++) {
          n[a] = -n[a];
          u[a] = -u[a];
        }
      // the record's head and the state before the correction
      r[0] = (double)grid.publicId(i);
      r[1] = fA;
      r[2] = fB;
      r[3] = cBody[fA];
      r[4] = cBody[fB];
      r[6] = mA;
      r[7] = mB;
      double *rGA = r + 8, *rGB = rGA + nd, *rn = rGB + nd, *rvA0 = rn + nd, *rvB0 = rvA0 + nd,
             *rvcm = rvB0 + nd, *rsc = rvcm + nd, *rdp = rsc + 3, *rvA1 = rdp + nd,
             *rvB1 = rvA1 + nd, *rdW = rvB1 + nd, *rd = rdW + 1;
      for (int a = 0; a < nd; a++) {
        rGA[a] = GA[a];
        rGB[a] = GB[a];
        rn[a] = zeroN ? 0.0 : n[a];
        rvA0[a] = vA[a];
        rvB0[a] = vB[a];
        rvcm[a] = (mA * vA[a] + mB * vB[a]) / (mA + mB);
      }
      int flag = (from == CNORMAL_HELDFLAT) ? 5 : 0;   // A4.3: 5 is written like 0
      if (!zeroN) {
        double vr[3], vrn = 0.0;
        for (int a = 0; a < nd; a++) vr[a] = vA[a] - vB[a];
        for (int a = 0; a < nd; a++) vrn += vr[a] * n[a];
        rsc[0] = vrn;
        flag = 1;
        // the gap d at t_n (A3.6)
        if (!oldRule)
          dgap = (nd == 3) ? contactGap<3>(P, pOf, zA, eA, nEA, zB, eB, nEB, u)
                           : contactGap<2>(P, pOf, zA, eA, nEA, zB, eB, nEB, u);
        else {
          // OLDNORMAL, A1.1: box extents along n over the node's own entries and those of the
          // ghosts slaved to it (reflected about the crossed face)
          double farA = -std::numeric_limits<double>::infinity();
          double nearB = std::numeric_limits<double>::infinity();
          const int noMir[3] = {0, 0, 0};
          const double noC[3] = {0.0, 0.0, 0.0};
          extentAt(t, fA, fB, n, noMir, noC, farA, nearB);
          auto it = std::lower_bound(imgSl.begin(), imgSl.end(), std::make_pair(i, -1));
          for (; it != imgSl.end() && it->first == i; ++it) {
            const size_t s = (size_t)it->second;
            int ijk[3], mir[3] = {0, 0, 0};
            double c2[3] = {0.0, 0.0, 0.0};
            grid.extIJK(slave[s], ijk);
            for (int a = 0; a < nd; a++) {
              if (!(slaveQ[3 * s + a] < 0.0)) continue;
              mir[a] = 1;
              c2[a] = 2.0 * (ijk[a] < 0 ? grid.x0[a] : grid.x0[a] + grid.n[a] * grid.h);
            }
            extentAt(slaveT[s], fA, fB, n, mir, c2, farA, nearB);
          }
          dgap = nearB - farA;
        }
        rd[0] = dgap;
        const bool approach = vrn > 0.0 || LADRUNO_MUTATE_MPM == MUT_C_NOAPPROACH;
        if (approach && !(dgap <= dClosed)) flag = 4;  // A1.2 with A3.6: gap open, no correction
        else if (approach) {
          double w[3], s2 = 0.0;
          for (int a = 0; a < nd; a++) w[a] = vr[a] - vrn * n[a];
          for (int a = 0; a < nd; a++) s2 += w[a] * w[a];
          const double tt = std::sqrt(s2);
          double red = (tt > 0.0) ? std::min(mu * vrn, tt) : 0.0;
          if (LADRUNO_MUTATE_MPM == MUT_C_NOFRICTION) red = 0.0;
          const double c = (tt > 0.0) ? red / tt : 0.0;
          const double mr = (mA * mB) / (mA + mB);
          for (int a = 0; a < nd; a++) {
            const double dp = -mr * (vrn * n[a] + c * w[a]);
            rdp[a] = dp;
            vA[a] += dp / mA;
            vB[a] -= dp / mB;
          }
          // A3.7: dE = -sum dp . vbar, vbar the mean of the relative velocity at the start of the
          // step (ca still holds v^n here) and after the correction, before K3a's conditions
          const double *wA = &ca[VI(fA, i)], *wB = &ca[VI(fB, i)];
          double pv = 0.0;
          for (int a = 0; a < nd; a++) pv += rdp[a] * (0.5 * ((wA[a] - wB[a]) + (vA[a] - vB[a])));
          pairEd[q] = -pv;
          applyConditions(i, vA, true);                // K3a
          applyConditions(i, vB, true);
          flag = (red < tt) ? 2 : 3;
          rsc[1] = tt;
          rsc[2] = red;
          rdW[0] = 0.5 * mr * (vrn * vrn + red * (2.0 * tt - red));
          pairMr[q] = mr;
        }
      }
      r[5] = flag;
      for (int a = 0; a < nd; a++) {
        rvA1[a] = vA[a];
        rvB1[a] = vB[a];
      }
    }
  });
  // the tallies (§7), serially in ascending node id
  ctLast.nPair = nPair;
  for (long q = 0; q < nPair; q++) {
    const double *r = &rec[(size_t)q * RL];
    const int flag = (int)r[5];
    if (pairFrom[q] == CNORMAL_GRADIENT) ctLast.nFbGradient++;      // A3.9
    else if (pairFrom[q] == CNORMAL_CENTROID) ctLast.nFbCentroid++;
    if (flag == 0) { ctLast.nZeroNormal++; continue; }
    if (flag == 5) {                         // A4.5, A5.4
      ctLast.nHeldFlat++;
      if (pairLost[q]) ctLast.nHeldFriction++;
      continue;
    }
    if (flag == 1) continue;
    if (flag == 4) { ctLast.nGapOpen++; continue; }   // Amendment 1 (A1.6)
    const double *rsc = r + 8 + 6 * nd;
    ctLast.nApproach++;
    if (flag == 3) ctLast.nStick++;
    ctLast.Jn += pairMr[q] * rsc[0];
    ctLast.Jt += pairMr[q] * rsc[2];
    ctLast.W += r[RL - 2];                   // dW (d is the last column)
    ctLast.Ed += pairEd[q];
  }
  if (contactRecord) contactNodesDump = rec;

  // ---- §4.9: damping on the net force (K3'), conditions, FLIP increments, slaves ---------
  pfor(nAll, [&](long lo, long hi, int) {
    for (long t = lo; t < hi; t++) {
      const long i = touched[t];
      if (gslave[i]) continue;
      for (int f = 0; f < NF; f++) {
        const size_t s = SI(f, i), v = s * (size_t)nd;
        if (!cact[s]) continue;
        const double m = cm[s];
        double *v1 = &cv1[v], *aa = &ca[v];     // aa holds vn here
        if (par.damping > 0.0) {
          for (int a = 0; a < nd; a++) {
            const double vn = aa[a];
            double fnet = m * (v1[a] - vn) / dt;
            const double sg = (vn > 0.0) ? 1.0 : ((vn < 0.0) ? -1.0 : 0.0);
            fnet -= par.damping * std::fabs(fnet) * sg;
            v1[a] = vn + dt * fnet / m;
          }
          applyConditions(i, v1, true);
        }
        for (int a = 0; a < nd; a++) aa[a] = (v1[a] - aa[a]) / dt;
      }
    }
  });
  for (int f = 0; f < NF; f++)
    for (int q = fsPtr[f]; q < fsPtr[f + 1]; q++) {
      const size_t s = (size_t)fsIdx[q];
      const size_t vg = VI(f, slave[s]), vi = VI(f, slaveImg[s]);
      cact[SI(f, slave[s])] = cact[SI(f, slaveImg[s])];
      for (int a = 0; a < nd; a++) {
        cv1[vg + a] = slaveSg[3 * s + a] * cv1[vi + a];
        ca[vg + a] = slaveSg[3 * s + a] * ca[vi + a];
      }
    }

  // ---- §4.10: G2P from the particle's own field, and A7 -----------------------------------
  ph.go(PH_G2P);
  tx.resize(P.x.size());
  tv.resize(P.v.size());
  blkFirst.assign((size_t)nbP, -1);
  pfor(N, [&](long lo, long hi, int bl) {
    int worst = -1;
    for (int p = (int)lo; p < (int)hi; p++) {
      const size_t base = VI(cField[p], 0);
      double sa[3] = {0, 0, 0}, sv[3] = {0, 0, 0};
      for (long k = supStart[p]; k < supStart[p + 1]; k++) {
        const size_t v = base + (size_t)nd * (size_t)supNode[k];
        for (int a = 0; a < nd; a++) {
          sa[a] += supS[k] * ca[v + a];
          sv[a] += supS[k] * cv1[v + a];
        }
      }
      for (int a = 0; a < nd; a++) {
        const double vp = P.v[nd * p + a];
        tv[nd * p + a] = par.flip * (vp + dt * sa[a]) + (1.0 - par.flip) * sv[a];
        double dx = dt * sv[a];
        if (LADRUNO_MUTATE_MPM == MUT_SCALE) dx *= MUT_SCALE_FACTOR;
        tx[nd * p + a] = P.x[nd * p + a] + dx;
      }
      for (int a = 0; a < nd; a++)
        if (!admissibleAxis(grid, par.basis, a, tx[nd * p + a], P.lp[nd * p + a])) {
          if (worst < 0 || P.id[p] < P.id[worst]) worst = p;
          break;
        }
    }
    blkFirst[bl] = worst;
  });
  {
    int worst = -1;
    for (int bl = 0; bl < nbP; bl++)
      if (blkFirst[bl] >= 0 && (worst < 0 || P.id[blkFirst[bl]] < P.id[worst])) worst = blkFirst[bl];
    if (worst >= 0) {
      err = "the step would carry particle " + std::to_string((long long)P.id[worst]) +
            " out of the grid (interface A7); step refused, nothing changed";
      ph.stop();
      cleanup();
      return -1;
    }
  }

  // ---- §4.11: the second projection, per field, with no-penetration contact --------------
  ph.go(PH_PROJECT2);
  pfor(nT, [&](long lo, long hi, int) {
    for (long t = lo; t < hi; t++) {
      const long i = touched[t];
      for (int e = tPtr[t]; e < tPtr[t + 1]; e++) {
        const long k = tEntry[e];
        const int p = pOf[k];
        const size_t v = VI(cField[p], i);
        for (int a = 0; a < nd; a++) cvs[v + a] += supS[k] * P.m[p] * tv[nd * p + a];
      }
    }
  });
  for (int f = 0; f < NF; f++)
    for (int q = fsPtr[f]; q < fsPtr[f + 1]; q++) {
      const size_t s = (size_t)fsIdx[q];
      const size_t vg = VI(f, slave[s]), vi = VI(f, slaveImg[s]);
      for (int a = 0; a < nd; a++) cvs[vi + a] += slaveSg[3 * s + a] * cvs[vg + a];
    }
  pfor(nAll, [&](long lo, long hi, int) {
    for (long t = lo; t < hi; t++) {
      const long i = touched[t];
      if (gslave[i]) continue;
      for (int f = 0; f < NF; f++) {
        const size_t s = SI(f, i), v = s * (size_t)nd;
        double vs[3] = {0, 0, 0};
        if (cact[s]) {
          for (int a = 0; a < nd; a++) vs[a] = cvs[v + a] / cm[s];
          applyConditions(i, vs, false);
        }
        for (int a = 0; a < nd; a++) cvs[v + a] = vs[a];
      }
    }
  });
  std::vector<unsigned char> hit2((size_t)nPair, 0);
  pfor(nPair, [&](long lo, long hi, int) {
    for (long q = lo; q < hi; q++) {
      const double flag = rec[(size_t)q * RL + 5];
      if (flag == 0.0 || flag == 5.0) continue;        // no normal: no correction (A4.3)
      if (!(rec[(size_t)q * RL + RL - 1] <= dClosed)) continue;   // A1.3: the first pass's gap verdict
      const long t = pairT[q], i = touched[t];
      const int fA = nodeFA[t], fB = nodeFB[t];
      const double mA = cm[SI(fA, i)], mB = cm[SI(fB, i)];
      const double *n = &pairN[(size_t)q * nd];
      double *vA = &cvs[VI(fA, i)], *vB = &cvs[VI(fB, i)];
      double vrn = 0.0;
      for (int a = 0; a < nd; a++) vrn += (vA[a] - vB[a]) * n[a];
      if (!(vrn > 0.0) && LADRUNO_MUTATE_MPM != MUT_C_NOAPPROACH) continue;
      const double mr = (mA * mB) / (mA + mB);
      for (int a = 0; a < nd; a++) {
        const double dp = -mr * vrn * n[a];
        vA[a] += dp / mA;
        vB[a] -= dp / mB;
      }
      applyConditions(i, vA, false);                   // K3a
      applyConditions(i, vB, false);
      hit2[q] = 1;
    }
  });
  for (long q = 0; q < nPair; q++) ctLast.nApproach2 += hit2[q];
  for (int f = 0; f < NF; f++)
    for (int q = fsPtr[f]; q < fsPtr[f + 1]; q++) {
      const size_t s = (size_t)fsIdx[q];
      const size_t vg = VI(f, slave[s]), vi = VI(f, slaveImg[s]);
      for (int a = 0; a < nd; a++) cvs[vg + a] = slaveSg[3 * s + a] * cvs[vi + a];
    }
  if (contactRecord) {                // §7's field-node dump: fields ascending, then node id
    std::vector<long> ord;
    for (long t = 0; t < nAll; t++)
      if (!gslave[touched[t]]) ord.push_back(touched[t]);
    std::sort(ord.begin(), ord.end());
    for (int f = 0; f < NF; f++)
      for (long i : ord) {
        const size_t s = SI(f, i), v = s * (size_t)nd;
        if (!cact[s]) continue;
        contactGridDump.push_back(f);
        contactGridDump.push_back((double)grid.publicId(i));
        contactGridDump.push_back(cm[s]);
        for (int a = 0; a < nd; a++) contactGridDump.push_back(cG[v + a]);
        for (int a = 0; a < nd; a++) contactGridDump.push_back(cp[v + a]);
        for (int a = 0; a < nd; a++) contactGridDump.push_back(cv1[v + a]);
        for (int a = 0; a < nd; a++) contactGridDump.push_back(ca[v + a]);
        for (int a = 0; a < nd; a++) contactGridDump.push_back(cvs[v + a]);
      }
  }

  // ---- §4.12: kinematics and the material, from the particle's own field ------------------
  ph.go(PH_UPDATE);
  const int nn = nd * nd;
  tF.resize(P.F.size()); tR.resize(P.R.size()); tV.resize(N);
  teps.resize(P.eps.size()); tsh.resize(P.sigHat.size()); tsig.resize(P.sig.size());
  upStatus.resize((size_t)N);
  auto kinematics = [&](int p) -> unsigned char {
    const double *Fn = &P.F[nn * p];
    double dF[9], dFu[9], F1[9];
    if (stepIncrementAt(p, &cvs[VI(cField[p], 0)], dt, al ? talFlag[p] : 0, dF, dFu) != 0)
      return 1;
    for (int a = 0; a < nd; a++)
      for (int c = 0; c < nd; c++) {
        double s = 0.0;
        for (int e = 0; e < nd; e++) s += dF[nd * a + e] * Fn[nd * e + c];
        F1[nd * a + c] = s;
      }
    double deps[6], R1[9], J1 = 0.0;
    int st;
    if (par.smallKin) {
      st = smallIncrement(nd, dF, deps, R1) ? 0 : -1;
      J1 = 1.0;
    } else {
      st = (nd == 3) ? ladruno_hypo::hypoIncrementFromF(Fn, F1, deps, R1, &J1)
                     : ladruno_hypo::hypoIncrementFromFPlaneStrain(Fn, F1, deps, R1, &J1);
    }
    if (st != 0) return 2;
    for (int k = 0; k < nvv; k++) teps[nvv * p + k] = P.eps[nvv * p + k] + deps[k];
    for (int k = 0; k < nn; k++) { tF[nn * p + k] = F1[k]; tR[nn * p + k] = R1[k]; }
    tV[p] = J1 * P.V0[p];
    return 0;
  };
  auto push = [&](int p) {
    if (par.smallKin) for (int k = 0; k < nvv; k++) tsig[nvv * p + k] = tsh[nvv * p + k];
    else if (nd == 3) ladruno_hypo::pushStress6(&tR[nn * p], &tsh[nvv * p], &tsig[nvv * p]);
    else ladruno_hypo::pushStressPlaneStrain(&tR[nn * p], &tsh[nvv * p], &tsig[nvv * p]);
  };
  auto failText = [&](int p, int kind) {
    const std::string id = std::to_string((long long)P.id[p]);
    if (kind == 1)
      return "the anti-locking increment of particle " + id +
             " refused: det(dF) <= 0 or det(dF_cell) <= 0 (inverted or collapsed)";
    if (kind == 2)
      return "the kinematic update of particle " + id +
             " refused: det(F_mid) <= 0 or det(F) <= 0 (inverted or collapsed)";
    return "the material of particle " + id + " failed to integrate the trial strain";
  };
  const bool matPar = thr && matThreaded;
  if (matPar) {
    blkFirst.assign((size_t)nbP, -1);
    pfor(N, [&](long lo, long hi, int bl) {
      int first = -1;
      for (int p = (int)lo; p < (int)hi; p++) {
        unsigned char st = kinematics(p);
        if (st == 0) {
          double sm[6];
          if (mats.setTrialStrain(p, &teps[nvv * p], sm) < 0) st = 3;
          else {
            for (int k = 0; k < nvv; k++) tsh[nvv * p + k] = P.sig0[nvv * p + k] + sm[k];
            push(p);
          }
        }
        upStatus[p] = st;
        if (st != 0 && first < 0) first = p;
      }
      blkFirst[bl] = first;
    });
    mats.afterParallel();
    int pf = -1;
    for (int bl = 0; bl < nbP && pf < 0; bl++) pf = blkFirst[bl];
    if (pf >= 0) {
      const int kind = upStatus[pf];
      err = failText(pf, kind);
      if (kind == 3) lastMatFail = pf;
      for (int q = 0; q < N; q++)
        if (q < pf || (q == pf && kind == 3) ||
            (q > pf && (upStatus[q] == 0 || upStatus[q] == 3)))
          mats.revertToLastCommit(q);
      ph.stop();
      cleanup();
      return -1;
    }
  } else {
    // kinematics (parallel when threaded), the material calls serially in particle order (the
    // serial call sequence, stopping at the first failing particle), then the push
    if (thr) quiet.begin();
    pfor(N, [&](long lo, long hi, int) {
      for (int p = (int)lo; p < (int)hi; p++) upStatus[p] = kinematics(p);
    });
    for (int p = 0; p < N; p++) {
      if (upStatus[p] != 0) {
        err = failText(p, upStatus[p]);
        revertAll(mats, p);
        ph.stop();
        cleanup();
        return -1;
      }
      double sm[6];
      if (mats.setTrialStrain(p, &teps[nvv * p], sm) < 0) {
        err = failText(p, 3);
        revertAll(mats, p + 1);
        ph.stop();
        cleanup();
        return -1;
      }
      for (int k = 0; k < nvv; k++) tsh[nvv * p + k] = P.sig0[nvv * p + k] + sm[k];
    }
    quiet.end();
    pfor(N, [&](long lo, long hi, int) {
      for (int p = (int)lo; p < (int)hi; p++) push(p);
    });
  }
  ph.stop();                          // the grid reset is the advance's own time
  if (thr && !matThreaded) quiet.begin();
  cleanup();

  // ---- step 6: commit the particle materials; a refusal aborts (W17) -----
  ph.go(PH_COMMIT);
  mats.clearRefusals();
  if (matPar) {
    pfor(N, [&](long lo, long hi, int) {
      for (int p = (int)lo; p < (int)hi; p++) mats.commitState(p);
    });
    mats.afterParallel();
  } else {
    for (int p = 0; p < N; p++) mats.commitState(p);
  }
  quiet.end();
  const int nRefC = mats.pendingRefusals();
  ph.stop();
  if (nRefC > 0) {
    err = std::to_string(nRefC) + " particle material point(s) REFUSED this commit; sibling "
          "points have already committed, so the run is aborted (ADR 232 W17)";
    return -2;
  }

  // ---- step 7: G2P kinematics take their trial values ---------------------
  P.x.swap(tx); P.v.swap(tv); P.F.swap(tF); P.R.swap(tR); P.V.swap(tV);
  P.eps.swap(teps); P.sigHat.swap(tsh); P.sig.swap(tsig);
  if (par.antiLocking) countAntiLocking(talFlag);
  ctLast.accepted = 1;
  ctSteps++;
  ctJnCum += ctLast.Jn;
  ctJtCum += ctLast.Jt;
  ctWCum += ctLast.W;
  ctEdCum += ctLast.Ed;
  ctFallbackCum += (long long)ctLast.nZeroNormal + ctLast.nFbGradient + ctLast.nFbCentroid;
  return 0;
}

} // namespace ladruno_mpm

#endif
