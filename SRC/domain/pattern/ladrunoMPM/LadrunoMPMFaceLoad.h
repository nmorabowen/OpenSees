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

// Authors: Nicolas Mora Bowen, Guppi (Ladruno)
// Created: 12/2026
//
// LadrunoMPMFaceLoad.h -- where the material is, seen from a grid face or a box (WP-1435).
// A traction, a plate and pfix act on the nodes of a grid FACE, and a gridvel box on the nodes it
// holds, wherever the particles are. These pure functions measure the mismatch (R4, R6-R8 of
// Ladruno_implementation/1435_mpm_refuse_or_honour.md); the host words the warning or the refusal
// (LadrunoMPMAdmission.cpp). OpenSees-free: LadrunoMPMCore.h only. Nothing here touches the step.

#ifndef LadrunoMPMFaceLoad_h
#define LadrunoMPMFaceLoad_h

#include "LadrunoMPMCore.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <unordered_map>
#include <vector>

namespace ladruno_mpm {

// #1669: the nodes of a box lo..hi on a TIED axis d, as the run i0..i1 of Grid::ring, for the box rule of every solver
// (a node within `tol`, a length, of a bound is inside). A box may lie beyond the grid or be longer than it. false,
// and a run that holds nothing, when there is no node in it.
inline bool tiedBoxNodes(const Grid &g, int d, double lo, double hi, double tol, int &i0, int &i1)
{
  const double a = std::ceil((lo - g.x0[d] - tol) / g.h), b = std::floor((hi - g.x0[d] + tol) / g.h);
  i0 = 0;
  i1 = -1;
  if (!(a <= b)) return false;
  g.ring(d, a, b, i0, i1);
  return true;
}

// The extended-lattice nodes in a box, i0..i1 per axis; false when it holds none. The one rule of
// mode F's `gridvel` (buildPrescribed): a node within 1e-9 h of a bound is inside. On a tied axis i1 may
// pass n - 1: extId takes the remainder, and Grid::inRing tells whether a node is in the run (#1669).
inline bool gridBoxNodes(const Grid &g, const double *lo, const double *hi, int i0[3], int i1[3])
{
  const double eps = 1e-9;
  i0[0] = i0[1] = i0[2] = i1[0] = i1[1] = i1[2] = 0;
  for (int d = 0; d < g.ndm; d++) {
    if (g.isTied(d)) {
      if (!tiedBoxNodes(g, d, lo[d], hi[d], eps * g.h, i0[d], i1[d])) return false;
      continue;
    }
    const double a = std::max((double)-g.ghost, std::ceil((lo[d] - g.x0[d]) / g.h - eps));
    const double b = std::min((double)(g.n[d] + g.ghost), std::floor((hi[d] - g.x0[d]) / g.h + eps));
    if (a > b) return false;
    i0[d] = (int)a;
    i1[d] = (int)b;
  }
  return true;
}

// Does any node of the box i0..i1 carry more mass than the step's cutoff, cut x the largest
// particle mass? The active-node rule of the explicit drivers; with `weights`, the one of mode A, where
// every particle counts as the largest one (cutoffParticleMass, WP-318).
inline bool boxHasActiveNode(const Grid &g, Basis b, const FaceConditions &fc, const Particles &P,
                             const int i0[3], const int i1[3], double cut, bool weights)
{
  const int nd = g.ndm, N = P.size();
  double mmax = 0.0;
  for (int p = 0; p < N; p++) mmax = std::max(mmax, P.m[p]);
  std::unordered_map<long, double> mass;
  std::vector<long> node;
  std::vector<double> W, dW, Sc, dSc;
  for (int p = 0; p < N; p++) {
    bool reach = true;                       // 2 h covers every basis' support
    for (int d = 0; d < nd && reach; d++) {
      if (g.isTied(d)) continue;             // #1669: no distance along a ring
      const double x = (P.x[nd * p + d] - g.x0[d]) / g.h;
      reach = x > i0[d] - 2.0 && x < i1[d] + 2.0;
    }
    if (!reach) continue;
    node.clear(); W.clear(); dW.clear(); Sc.clear(); dSc.clear();
    upSupport(g, b, fc, &P.x[nd * p], &P.lp[nd * p], node, W, dW, Sc, dSc, 0);
    const double mp = weights ? cutoffParticleMass(P.m[p], mmax) : P.m[p];
    for (size_t k = 0; k < node.size(); k++) {
      if (node[k] < 0) continue;             // a plate unknown, not a node
      int ijk[3];
      g.extIJK(node[k], ijk);
      bool in = true;
      for (int d = 0; d < nd; d++)
        in = in && (g.isTied(d) ? g.inRing(d, ijk[d], i0[d], i1[d]) : ijk[d] >= i0[d] && ijk[d] <= i1[d]);
      if (!in) continue;
      double &m = mass[node[k]];
      m += W[k] * mp;
      if (m > 0.0 && imageCutoffMass(g, b, fc, node[k], m) > cut * mmax) return true;
    }
  }
  return false;
}

// The material surface seen from a face, per column of cells normal to it (columns c0..c1 on the
// tangential axes).
struct FaceColumns {
  int nt = 0, axis[2] = {0, 0};            // the tangential axes
  int c0[2] = {0, 0}, cnt[2] = {1, 1};
  std::vector<double> gap;                 // face to the nearest particle surface; inf: empty column
  std::vector<char>   nextToFace;          // a particle centre in the cell next to the face
  size_t index(int a, int b) const { return (size_t)a + (size_t)cnt[0] * (size_t)b; }
};

inline double faceDistance(const Grid &g, int face, const double *x)
{
  const int d = face / 2;
  return (face % 2) ? (g.x0[d] + g.n[d] * g.h) - x[d] : x[d] - g.x0[d];
}

// `take(p)`: does particle p count? lo / hi: the box on the tangential axes, null for the face.
template <class Take>
inline FaceColumns faceColumns(const Grid &g, const Particles &P, int face, const double *lo,
                               const double *hi, Take take)
{
  FaceColumns C;
  const int nd = g.ndm, d = face / 2;
  for (int e = 0; e < nd; e++) {
    if (e == d) continue;
    const int k = C.nt++;
    C.axis[k] = e;
    int a = 0, b = g.n[e] - 1;
    if (lo != 0) {
      const double tol = 1e-9;
      a = (int)std::max(0.0, std::floor((lo[e] - g.x0[e]) / g.h + tol));
      b = (int)std::min((double)(g.n[e] - 1), std::ceil((hi[e] - g.x0[e]) / g.h - tol) - 1.0);
    }
    C.c0[k] = a;
    C.cnt[k] = std::max(0, b - a + 1);
  }
  const size_t n = (size_t)C.cnt[0] * (size_t)C.cnt[1];
  C.gap.assign(n, std::numeric_limits<double>::infinity());
  C.nextToFace.assign(n, 0);
  if (n == 0) return C;
  const int faceCell = (face % 2) ? g.n[d] - 1 : 0;
  for (int p = 0; p < P.size(); p++) {
    if (!take(p)) continue;
    const double *x = &P.x[nd * p];
    int c[2] = {0, 0};
    bool in = true;
    for (int k = 0; k < C.nt && in; k++) {
      c[k] = g.cellOf(C.axis[k], x[C.axis[k]]) - C.c0[k];
      in = c[k] >= 0 && c[k] < C.cnt[k];
    }
    if (!in) continue;
    const size_t i = C.index(c[0], c[1]);
    C.gap[i] = std::min(C.gap[i], std::max(0.0, faceDistance(g, face, x) - P.lp[nd * p + d]));
    if (g.cellOf(d, x[d]) == faceCell) C.nextToFace[i] = 1;
  }
  return C;
}

// int over [lo, hi] of the hat of half-width h centred at xa (interface P10b): the weight a traction
// gives a face node, per tangential axis
inline double hatIntegral(double xa, double h, double lo, double hi)
{
  auto g = [h](double u) { return u - u * u / (2.0 * h); };   // int_0^u (1 - s/h) ds
  double s = 0.0;
  const double a = std::max(lo, xa), b = std::min(hi, xa + h);           // right half
  if (b > a) s += g(b - xa) - g(a - xa);
  const double c = std::max(lo, xa - h), d = std::min(hi, xa);           // left half
  if (d > c) s += g(xa - c) - g(xa - d);
  return s;
}

// A uniform traction on the box lo..hi of a face, against the material behind it. GIMP / linear
// only, as the traction itself.
struct FaceLoad {
  bool   material = false;   // some column under the box holds a particle, at any depth
  double empty = 1.0;        // the part of the box with no particle in the cells next to the face
  double lost = 1.0;         // the part of the load on no node the step keeps (mass above the cutoff)
  double gap = 0.0;          // the largest distance from the face to the surface, columns with material
  double gapShare = 0.0;     // the part of the box, over material, where it is more than farGap
};

// `cut` and `weights`: the active-node rule, as in boxHasActiveNode.
inline FaceLoad faceLoad(const Grid &g, Basis b, const Particles &P, int face, const double *lo,
                         const double *hi, double cut, bool weights, double farGap)
{
  FaceLoad R;
  const int nd = g.ndm, d = face / 2, row = (face % 2) ? g.n[d] : 0;
  const FaceColumns C = faceColumns(g, P, face, lo, hi, [](int) { return true; });
  double total = 1.0;
  for (int k = 0; k < C.nt; k++) total *= hi[C.axis[k]] - lo[C.axis[k]];
  if (!(total > 0.0) || C.gap.empty()) return R;
  // ---- the columns under the box
  double covered = 0.0, over = 0.0, deep = 0.0;
  for (int c1 = 0; c1 < C.cnt[1]; c1++)
    for (int c0 = 0; c0 < C.cnt[0]; c0++) {
      const int c[2] = {c0, c1};
      double meas = 1.0;
      for (int k = 0; k < C.nt; k++) {
        const int e = C.axis[k];
        const double xc = g.x0[e] + (C.c0[k] + c[k]) * g.h;
        meas *= std::max(0.0, std::min(hi[e], xc + g.h) - std::max(lo[e], xc));
      }
      if (!(meas > 1e-9 * total)) continue;
      const size_t i = C.index(c0, c1);
      if (C.nextToFace[i]) covered += meas;
      if (!std::isfinite(C.gap[i])) continue;                    // the box overhangs the material
      R.material = true;
      over += meas;
      R.gap = std::max(R.gap, C.gap[i]);
      if (C.gap[i] > farGap) deep += meas;
    }
  R.empty = std::max(0.0, 1.0 - covered / total);
  if (over > 0.0) R.gapShare = deep / over;
  // ---- the nodes of the face row: their mass, and the weight the step gives them
  const int m0 = C.cnt[0] + 1, m1 = (C.nt > 1) ? C.cnt[1] + 1 : 1;
  std::vector<double> mass((size_t)m0 * (size_t)m1, 0.0);
  double mmax = 0.0;
  for (int p = 0; p < P.size(); p++) mmax = std::max(mmax, P.m[p]);
  for (int p = 0; p < P.size(); p++) {
    const double mp = weights ? cutoffParticleMass(P.m[p], mmax) : P.m[p];
    const double *x = &P.x[nd * p], *lp = &P.lp[nd * p];
    if (faceDistance(g, face, x) > 2.0 * g.h) continue;
    AxisSupport an, a0, a1;
    axisSupport(g, b, d, x[d], lp[d], an);
    double Sn = 0.0;
    for (int k = 0; k < an.count; k++) if (an.idx[k] == row) Sn = an.S[k];
    if (Sn == 0.0) continue;
    axisSupport(g, b, C.axis[0], x[C.axis[0]], lp[C.axis[0]], a0);
    if (C.nt > 1) axisSupport(g, b, C.axis[1], x[C.axis[1]], lp[C.axis[1]], a1);
    else { a1.count = 1; a1.idx[0] = 0; a1.S[0] = 1.0; }
    for (int k1 = 0; k1 < a1.count; k1++)
      for (int k0 = 0; k0 < a0.count; k0++) {
        const int i = a0.idx[k0] - C.c0[0], j = (C.nt > 1) ? a1.idx[k1] - C.c0[1] : 0;
        if (i < 0 || i >= m0 || j < 0 || j >= m1) continue;
        mass[(size_t)i + (size_t)m0 * (size_t)j] += Sn * a0.S[k0] * a1.S[k1] * mp;
      }
  }
  double reached = 0.0;
  for (int j = 0; j < m1; j++)
    for (int i = 0; i < m0; i++) {
      const double m = mass[(size_t)i + (size_t)m0 * (size_t)j];
      if (!(m > 0.0 && m > cut * mmax)) continue;
      const int c[2] = {i, j};
      double w = 1.0;
      for (int k = 0; k < C.nt; k++) {
        const int e = C.axis[k];
        w *= hatIntegral(g.x0[e] + (C.c0[k] + c[k]) * g.h, g.h, lo[e], hi[e]);
      }
      reached += w;
    }
  R.lost = std::max(0.0, 1.0 - reached / total);
  return R;
}

// Does any particle have a weight on the nodes of a face? A plate pushes on nothing otherwise.
inline bool faceReached(const Grid &g, Basis b, const Particles &P, int face)
{
  const int nd = g.ndm, d = face / 2, row = (face % 2) ? g.n[d] : 0;
  AxisSupport a;
  for (int p = 0; p < P.size(); p++) {
    axisSupport(g, b, d, P.x[nd * p + d], P.lp[nd * p + d], a);
    for (int k = 0; k < a.count; k++)
      if (a.idx[k] == row && a.S[k] > 0.0) return true;
  }
  return false;
}

// What a seeded body asked for and what is already there (R6). shape and geom as seedLattice.
struct SeedCheck {
  double requested = 0.0;    // area (2D) or volume of the shape
  bool   clipped = false;    // the shape reaches a lattice point outside the grid
  int    onOlder = 0;        // new particles closer than half a lattice step to an older one
};

inline SeedCheck seedCheck(const Grid &g, const Particles &P, int before, int shape,
                           const double *geom, int ppc)
{
  SeedCheck R;
  const int nd = g.ndm;
  const double hs = g.h / ppc, pi = 3.14159265358979323846;
  R.requested = 1.0;
  for (int d = 0; d < nd; d++) {
    const double lo = (shape == 0) ? geom[d] : geom[d] - geom[nd];
    const double hi = (shape == 0) ? geom[nd + d] : geom[d] + geom[nd];
    R.requested *= std::max(0.0, hi - lo);
    // the first lattice point outside the grid is half a step beyond its edge
    if (lo <= g.x0[d] - 0.5 * hs * (1.0 - 1e-9) || hi >= g.x0[d] + g.n[d] * g.h + 0.5 * hs * (1.0 - 1e-9))
      R.clipped = true;
  }
  if (shape == 1) R.requested = pi * geom[nd] * geom[nd];
  if (shape == 2) R.requested = 4.0 / 3.0 * pi * geom[nd] * geom[nd] * geom[nd];
  if (before == 0 || before == P.size()) return R;
  // older particles by lattice cell; a neighbour within half a step is in one of the 3^nd cells
  auto cell = [&](const double *x, int off0, int off1, int off2) {
    const long long M = 2097152LL;           // 2^21 cells per axis
    long long k = 0;
    const int off[3] = {off0, off1, off2};
    for (int d = nd - 1; d >= 0; d--)
      k = k * M + ((long long)std::floor((x[d] - g.x0[d]) / hs) + off[d] + M / 2);
    return k;
  };
  std::unordered_map<long long, std::vector<int>> older;
  for (int p = 0; p < before; p++) older[cell(&P.x[nd * p], 0, 0, 0)].push_back(p);
  const double r2 = 0.25 * hs * hs * (1.0 - 1e-9);
  for (int p = before; p < P.size(); p++) {
    bool hit = false;
    for (int o2 = (nd == 3 ? -1 : 0); o2 <= (nd == 3 ? 1 : 0) && !hit; o2++)
      for (int o1 = -1; o1 <= 1 && !hit; o1++)
        for (int o0 = -1; o0 <= 1 && !hit; o0++) {
          const auto it = older.find(cell(&P.x[nd * p], o0, o1, o2));
          if (it == older.end()) continue;
          for (int q : it->second) {
            double s = 0.0;
            for (int d = 0; d < nd; d++) {
              const double dx = P.x[nd * p + d] - P.x[nd * q + d];
              s += dx * dx;
            }
            if (s < r2) { hit = true; break; }
          }
        }
    if (hit) R.onOlder++;
  }
  return R;
}

}  // namespace ladruno_mpm

#endif
