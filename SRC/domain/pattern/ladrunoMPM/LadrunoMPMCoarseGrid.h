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


// Ladruno WP-1483: the coarse half of the matrix-free solver's two-level preconditioner
// (`mpm solver matrixFree -precond twoLevel`). Included by LadrunoMPMMatrixFree.h only; pure C++17,
// no OpenSees and no linear-algebra library: the host hands in the direct solver (MFCoarseSolver).
//
// Coarse space: the multilinear functions of the nodes with even indices (cell size 2h), one per free
// component, plus the displacement increments of the last accepted steps. A parent node that is not in
// the step's node set (air) is left out and the other weights rescaled; a fixed parent counts as zero.
// Any set of columns gives a valid projection P^T K P, so odd cell counts, B-spline folds and the ghost
// layer need no special case. The folded matrix is not one, and can be singular where P^T K P is not:
// factor() then refuses it and the caller sets up without folding.
//
// Coarse matrix: P^T K P is summed particle by particle with the same linearized stress update the
// matrix-free product uses (the caller's kernel), F-bar's corner coupling included, so it may be
// unsymmetric. Unfolded it is the projection of the product to round-off; folded (foldBox, the
// setting in use) it keeps the 3^nd-point stencil. Particles are binned by the coarse cell they
// start in and the bins are coloured: bins of one colour touch disjoint rows and disjoint fine nodes
// (the node blocks), and the sum in every entry has one fixed order, so both are bit-identical at
// every thread count.

#ifndef LadrunoMPMCoarseGrid_h
#define LadrunoMPMCoarseGrid_h

#include <algorithm>
#include <cmath>
#include <vector>

namespace ladruno_mpm {

// The host's sparse direct solver (LadrunoMPMCoarseSolver.cpp). Compressed columns with sorted rows.
class MFCoarseSolver {
 public:
  virtual ~MFCoarseSolver() {}
  // newPattern: ptr / row differ from the last call's. False = singular or not finite.
  virtual bool factor(int n, const std::vector<int> &ptr, const std::vector<int> &row,
                      const std::vector<double> &val, bool newPattern) = 0;
  virtual bool solve(const std::vector<double> &b, std::vector<double> &x) = 0;
};

// What the assembly reads of the step: advanceMatrixFree's compact support table and linearization.
struct MFElementView {
  int nd = 0, nAct = 0;
  const int *pOff = nullptr, *pLoc = nullptr, *pOddOff = nullptr;
  const double *pdW = nullptr, *pdSc = nullptr;
  const int *cornerOff = nullptr, *corner = nullptr;   // F-bar corners; the first 2^nd per averaged particle
  const unsigned char *avg = nullptr;                  // 1 = averaged; null without anti-locking
  const double *cornerG = nullptr;                     // spatial cell-centre gradients
  const double *Fi = nullptr, *vol = nullptr;
  const char *isFixed = nullptr;
  bool isAvg(int p) const { return avg != nullptr && avg[p] == 1; }
};

class MFCoarse {
 public:
  int nCoarse() const { return nC; }                   // grid unknowns of the coarse space
  int nIncrements() const { return kX; }
  long nonzeros() const { return (long)row.size(); }   // of the grid part
  const std::vector<double> &increment(int q) const { return X[q]; }

  // Once per step: the coarse functions, the bins and their colours, the matrix pattern.
  // loop(n, fn(lo, hi, block)) is the caller's threaded loop. fold = false keeps the exact P^T K P.
  template <class Loop>
  void setup(const Grid &g, const std::vector<long> &ext, const MFElementView &v, int N, bool fold, const Loop &loop)
  {
    nd = v.nd; nAct = v.nAct; kX = 0; X.clear(); patternNew = true; folded = fold;
    cn[0] = cn[1] = cn[2] = 1;
    const int c0 = half(-g.ghost);
    for (int d = 0; d < nd; d++) cn[d] = half(g.n[d] + g.ghost + 1) - c0 + 1;
    const long nLat = (long)cn[0] * cn[1] * cn[2];
    // coarse nodes in ascending order, and every fine node's coarse box
    latNode.assign((size_t)nLat, -1);
    std::vector<int> lo((size_t)nAct * 3, 0), hi((size_t)nAct * 3, 0);
    cIjk.clear(); cDof.clear(); cFree.clear(); nC = 0;
    for (int i = 0; i < nAct; i++) {
      int ijk[3];
      g.extIJK(ext[i], ijk);
      bool even = true;
      for (int d = 0; d < nd; d++) {
        lo[3 * (size_t)i + d] = half(ijk[d]) - c0;
        hi[3 * (size_t)i + d] = half(ijk[d] + 1) - c0;
        even = even && hi[3 * (size_t)i + d] == lo[3 * (size_t)i + d];
      }
      if (!even) continue;
      const int *q = &lo[3 * (size_t)i];
      latNode[(size_t)(q[0] + (long)cn[0] * (q[1] + (long)cn[1] * q[2]))] = (int)cFree.size();
      int nf = 0;
      for (int a = 0; a < nd; a++) {
        cIjk.push_back(q[a]);
        cDof.push_back(v.isFixed[nd * i + a] ? -1 : 0);
        if (!v.isFixed[nd * i + a]) nf++;
      }
      cFree.push_back(nf);
    }
    // parents and weights of every fine node
    pPtr.assign((size_t)nAct + 1, 0); pIdx.clear(); pWgt.clear();
    for (int i = 0; i < nAct; i++) {
      const int *l = &lo[3 * (size_t)i], *u = &hi[3 * (size_t)i];
      const size_t first = pIdx.size();
      for (int z = l[2]; z <= u[2]; z++)
        for (int y = l[1]; y <= u[1]; y++)
          for (int x = l[0]; x <= u[0]; x++) {
            const int I = latNode[(size_t)(x + (long)cn[0] * (y + (long)cn[1] * z))];
            if (I >= 0) pIdx.push_back(I);
          }
      const size_t np = pIdx.size() - first;           // equal weights: rescaling is the mean
      for (size_t q = 0; q < np; q++) pWgt.push_back(1.0 / (double)np);
      pPtr[i + 1] = (int)pIdx.size();
    }
    // every particle's box of coarse nodes. One that reaches over three planes in a direction is folded: the
    // outer plane it leans on least is left out (addParticle), and one without a node before any other
    std::vector<int> pLo((size_t)N * 3, 0), pExt((size_t)N * 3, 1);
    pBox.assign((size_t)N * 3, 0); pDrop.assign((size_t)N * 3, 0);
    std::vector<int> pNear((size_t)N, 0), pFar((size_t)N, 0);   // its fine nodes, counted from the box's first plane
    const int nc = 1 << nd;
    loop(N, [&](long pa, long pb, int) {
      for (int p = (int)pa; p < (int)pb; p++) {
        int a[3] = {0, 0, 0}, b[3] = {0, 0, 0};
        bool first = true;
        auto grow = [&](int loc) {
          for (int d = 0; d < nd; d++) {
            const int l = lo[3 * (size_t)loc + d], h = hi[3 * (size_t)loc + d];
            a[d] = first ? l : std::min(a[d], l);
            b[d] = first ? h : std::max(b[d], h);
          }
          first = false;
        };
        for (int k = v.pOff[p]; k < v.pOff[p + 1]; k++) grow(v.pLoc[k]);
        if (v.isAvg(p)) for (int q = 0; q < nc; q++) grow(v.corner[v.cornerOff[p] + q]);
        for (int d = 0; d < nd; d++) {
          pBox[3 * (size_t)p + d] = pLo[3 * (size_t)p + d] = a[d];
          pExt[3 * (size_t)p + d] = b[d] - a[d] + 1;
          if (!fold || b[d] - a[d] != 2) continue;
          // how much of the gradients each outer plane takes; a held component of a fine node takes nothing
          double low = 0.0, high = 0.0;
          for (int k = v.pOff[p]; k < v.pOff[p + 1]; k++) {
            const int i = v.pLoc[k];
            double w = 0.0;
            int nf = 0;
            for (int c = 0; c < nd; c++) {
              w += std::fabs(v.pdW[(size_t)k * nd + c]);
              if (!v.isFixed[nd * i + c]) nf++;
            }
            w *= nf;
            for (int q = pPtr[i]; q < pPtr[i + 1]; q++) {
              const int at = cIjk[(size_t)nd * pIdx[q] + d];
              if (at == a[d]) low += pWgt[q] * w;
              if (at == b[d]) high += pWgt[q] * w;
            }
          }
          pDrop[3 * (size_t)p + d] = (low < high) ? -1 : 1;
          pExt[3 * (size_t)p + d] = 2;
          if (low < high) pLo[3 * (size_t)p + d]++;
        }
        for (int k = v.pOff[p]; k < v.pOff[p + 1]; k++)
          for (int d = 0; d < nd; d++) {
            const int at = lo[3 * (size_t)v.pLoc[k] + d] + hi[3 * (size_t)v.pLoc[k] + d] - 2 * pLo[3 * (size_t)p + d];
            pNear[p] = std::min(pNear[p], at);
            pFar[p] = std::max(pFar[p], at);
          }
      }
    });
    // bins: particles by the first coarse node of their box; span = the widest box
    span = 1; box = 1;
    for (size_t q = 0; q < pExt.size(); q++) {
      span = std::max(span, pExt[q]);
      box = std::max(box, pExt[q] + (pDrop[q] != 0 ? 1 : 0));
    }
    // bins of one colour are `apart` coarse nodes from each other. The rows of the matrix need the span; the node
    // blocks are summed on the fine nodes, and those still reach into a plane that was folded away
    int nearest = 0, farthest = 0;
    for (int p = 0; p < N; p++) { nearest = std::min(nearest, pNear[p]); farthest = std::max(farthest, pFar[p]); }
    const int apart = std::max(span, (farthest - nearest) / 2 + 1);
    mLoc = 1; wAdj = 1; int nCol = 1;
    for (int d = 0; d < nd; d++) { mLoc *= span; wAdj *= 2 * span - 1; nCol *= apart; }
    std::vector<int> latCnt((size_t)nLat + 1, 0), pKey((size_t)N);
    for (int p = 0; p < N; p++) {
      const int *a = &pLo[3 * (size_t)p];
      pKey[p] = (int)(a[0] + (long)cn[0] * (a[1] + (long)cn[1] * a[2]));
      latCnt[(size_t)pKey[p] + 1]++;
    }
    colorPtr.assign((size_t)nCol + 1, 0);
    std::vector<std::vector<int>> byColor((size_t)nCol);
    for (long key = 0; key < nLat; key++) {
      if (latCnt[(size_t)key + 1] == 0) continue;
      const int x = (int)(key % cn[0]), y = (int)((key / cn[0]) % cn[1]), z = (int)(key / ((long)cn[0] * cn[1]));
      byColor[(size_t)((x % apart) + apart * ((y % apart) + apart * (nd == 3 ? z % apart : 0)))].push_back((int)key);
    }
    std::vector<int> binOf((size_t)nLat, -1);
    binBase.clear(); binPtr.assign(1, 0);
    for (int c = 0; c < nCol; c++) {
      for (int key : byColor[c]) {
        binOf[(size_t)key] = (int)binPtr.size() - 1;
        binBase.push_back(key % cn[0]);
        binBase.push_back((key / cn[0]) % cn[1]);
        binBase.push_back((int)(key / ((long)cn[0] * cn[1])));
        binPtr.push_back(binPtr.back() + latCnt[(size_t)key + 1]);
      }
      colorPtr[c + 1] = (int)binPtr.size() - 1;
    }
    const int nBin = (int)binPtr.size() - 1;
    binP.assign((size_t)N, 0);
    std::vector<int> cur(binPtr.begin(), binPtr.end() - 1);
    std::vector<char> shape((size_t)nBin * mLoc, 0);   // the box shapes a bin holds
    for (int p = 0; p < N; p++) {
      const int b = binOf[(size_t)pKey[p]];
      binP[(size_t)cur[b]++] = p;
      const int *e = &pExt[3 * (size_t)p];
      shape[(size_t)b * mLoc + (e[0] - 1) + span * ((e[1] - 1) + span * (e[2] - 1))] = 1;
    }
    // each bin's coarse nodes by local position, and the node pairs its boxes couple
    binNode.assign((size_t)nBin * mLoc, -1);
    const int kz = (nd == 3) ? span : 1;
    std::vector<char> adj((size_t)cFree.size() * wAdj, 0);
    for (int b = 0; b < nBin; b++) {
      const int *o = &binBase[3 * (size_t)b];
      for (int z = 0; z < kz; z++)
        for (int y = 0; y < span; y++)
          for (int x = 0; x < span; x++) {
            if (o[0] + x >= cn[0] || o[1] + y >= cn[1] || o[2] + z >= cn[2]) continue;
            binNode[(size_t)b * mLoc + x + span * (y + span * z)] =
                latNode[(size_t)(o[0] + x + (long)cn[0] * (o[1] + y + (long)cn[1] * (o[2] + z)))];
          }
      for (int s = 0; s < mLoc; s++) {
        if (!shape[(size_t)b * mLoc + s]) continue;
        const int ex = s % span, ey = (s / span) % span, ez = s / (span * span);
        for (int i = 0; i < mLoc; i++) {
          const int I = binNode[(size_t)b * mLoc + i];
          if (I < 0 || i % span > ex || (i / span) % span > ey || i / (span * span) > ez) continue;
          for (int j = 0; j < mLoc; j++) {
            if (j % span > ex || (j / span) % span > ey || j / (span * span) > ez) continue;
            if (binNode[(size_t)b * mLoc + j] >= 0) adj[(size_t)I * wAdj + offset(i, j)] = 1;
          }
        }
      }
    }
    // a function that folding left without any particle would be a zero column: taken out, it counts as zero in P
    std::vector<char> held((size_t)nAct, 0), had(cFree.size(), 0);
    for (int k = 0; k < v.pOff[N]; k++) held[(size_t)v.pLoc[k]] = 1;
    for (int i = 0; i < nAct; i++)
      if (held[i]) for (int q = pPtr[i]; q < pPtr[i + 1]; q++) had[(size_t)pIdx[q]] = 1;
    for (size_t I = 0; I < cFree.size(); I++) {
      if (!had[I] || adj[I * wAdj + wAdj / 2]) continue;
      for (int a = 0; a < nd; a++) cDof[nd * I + a] = -1;
      cFree[I] = 0;
    }
    // equations by nested dissection of the lattice, for a factor with little fill
    std::vector<int> order(cFree.size());
    for (size_t I = 0; I < order.size(); I++) order[I] = (int)I;
    dissect(order, 0, (int)order.size());
    for (int I : order)
      for (int a = 0; a < nd; a++) if (cDof[nd * I + a] >= 0) cDof[nd * I + a] = nC++;
    // a fine node's own diagonal term (ghost spring, inertia) couples its parents
    for (int i = 0; i < nAct; i++)
      for (int q = pPtr[i]; q < pPtr[i + 1]; q++)
        for (int r = pPtr[i]; r < pPtr[i + 1]; r++) adj[(size_t)pIdx[q] * wAdj + offsetOf(pIdx[q], pIdx[r])] = 1;
    // compressed columns with sorted rows; adjRow: where a neighbour's rows start in the column
    adjRow.assign(adj.size(), -1);
    ptr.assign(1, 0); row.clear();
    for (int J : order) {
      std::vector<std::pair<int, int>> nb;               // (first equation, adjacency offset)
      for (int o = 0; o < wAdj; o++) {
        if (!adj[(size_t)J * wAdj + o]) continue;
        const int I = neighbour(J, o);
        for (int a = nd - 1, f = -1; a >= 0; a--)
          if ((f = std::max(f, cDof[nd * I + a])) >= 0 && a == 0) nb.emplace_back(f - cFree[I] + 1, o);
      }
      std::sort(nb.begin(), nb.end());
      std::vector<int> r;
      for (const std::pair<int, int> &q : nb) {
        adjRow[(size_t)J * wAdj + q.second] = (int)r.size();
        for (int a = 0; a < cFree[neighbour(J, q.second)]; a++) r.push_back(q.first + a);
      }
      for (int a = 0; a < nd; a++) {
        if (cDof[nd * J + a] < 0) continue;
        row.insert(row.end(), r.begin(), r.end());
        ptr.push_back((int)row.size());
      }
    }
  }

  // The increments (most recent first) become extra columns: zero on fixed components, orthonormal in
  // the diagonal's scalar product. One that adds nothing to the ones before it is left out.
  void setIncrements(const std::vector<std::vector<double>> &in, const std::vector<double> &diag, const char *isFixed)
  {
    X.clear();
    const size_t n = diag.size();
    for (std::vector<double> x : in) {
      auto dot = [&](const std::vector<double> &a, const std::vector<double> &b) {
        double s = 0.0;
        for (size_t i = 0; i < n; i++) s += a[i] * diag[i] * b[i];
        return s;
      };
      for (size_t i = 0; i < n; i++) if (isFixed[i]) x[i] = 0.0;
      const double n0 = std::sqrt(dot(x, x));
      for (int pass = 0; pass < 2; pass++)
        for (const std::vector<double> &y : X) {
          const double c = dot(x, y);
          for (size_t i = 0; i < n; i++) x[i] -= c * y[i];
        }
      const double n1 = std::sqrt(dot(x, x));
      if (!(n1 > 1.0e-6 * n0) || !std::isfinite(n1)) continue;
      for (double &a : x) a /= n1;
      X.push_back(std::move(x));
    }
    kX = (int)X.size();
  }

  // Sum the coarse matrix. kernel(p, avg, L, Lhat, S, beta, pbar) is the product's linearized stress update
  // (row-major 3x3): node force V S g, corner force V (beta ghat - pbar Lhat^T ghat). nodal: the diagonal
  // terms per fine node. blk receives the tangent's node blocks (nd x nd, without `nodal`): the same stress
  // updates give them, and one bin's nodes are not another's of its colour. loop(n, fn(lo, hi, block)) threads.
  template <class Kernel, class Loop>
  void assemble(const MFElementView &v, const std::vector<double> &nodal, std::vector<double> &blk,
                const Kernel &kernel, const Loop &loop)
  {
    const int nBin = (int)binPtr.size() - 1, k = kX, M = nd * mLoc + k;
    val.assign(row.size(), 0.0);
    blk.assign((size_t)nAct * nd * nd, 0.0);
    KPX.assign((size_t)k * nC, 0.0); KXP.assign((size_t)k * nC, 0.0); KXX.assign((size_t)k * k, 0.0);
    std::vector<double> binXX((size_t)nBin * k * k, 0.0);
    for (size_t c = 0; c + 1 < colorPtr.size(); c++) {
      const int b0 = colorPtr[c], nb = colorPtr[c + 1] - b0;
      loop(nb, [&](long lo, long hi, int) {
        std::vector<double> A((size_t)M * M);
        Scratch w;
        for (int b = b0 + (int)lo; b < b0 + (int)hi; b++) {
          std::fill(A.begin(), A.end(), 0.0);
          for (int e = binPtr[b]; e < binPtr[b + 1]; e++) addParticle(v, binP[e], b, kernel, M, A.data(), blk.data(), w);
          scatter(b, M, A.data(), binXX.data() + (size_t)b * k * k);
        }
      });
    }
    for (int b = 0; b < nBin; b++)
      for (int q = 0; q < k * k; q++) KXX[q] += binXX[(size_t)b * k * k + q];
    for (int i = 0; i < nAct; i++) {
      const double s = nodal[i];
      if (s == 0.0) continue;
      for (int a = 0; a < nd; a++) {
        if (v.isFixed[nd * i + a]) continue;
        for (int q = pPtr[i]; q < pPtr[i + 1]; q++) {
          const int J = pIdx[q], cj = cDof[nd * J + a];
          if (cj < 0) continue;
          for (int r = pPtr[i]; r < pPtr[i + 1]; r++) {
            const int I = pIdx[r];
            if (cDof[nd * I + a] >= 0)
              val[(size_t)ptr[cj] + adjRow[(size_t)J * wAdj + offsetOf(J, I)] + rank(I, a)] += pWgt[q] * s * pWgt[r];
          }
          for (int x = 0; x < k; x++) {
            const double t = pWgt[q] * s * X[x][nd * i + a];
            KPX[(size_t)x * nC + cj] += t;
            KXP[(size_t)x * nC + cj] += t;
          }
        }
        for (int x = 0; x < k; x++)
          for (int y = 0; y < k; y++) KXX[x * k + y] += X[x][nd * i + a] * s * X[y][nd * i + a];
      }
    }
  }

  // Factor the grid part and eliminate it from the increments' few equations, where a pivot that is
  // round-off (an increment the grid functions already contain) is dropped. False = do not use it.
  // Folding can cancel all gradients of a loose piece next to a gap. Its row is then round-off, which the known
  // solution below cannot show, as its right side comes from the same row. Unfolded, a small row is a node with
  // little material, and sound.
  bool factor(MFCoarseSolver &s)
  {
    double least = 1e300, most = 0.0;
    for (int j = 0; folded && j < nC; j++) {
      const double a = std::fabs(entry(j, j));
      least = std::min(least, a);
      most = std::max(most, a);
    }
    if (folded && !(least > 1.0e-14 * most)) return false;
    if (nC == 0 || !s.factor(nC, ptr, row, val, patternNew)) return false;
    patternNew = false;
    std::vector<double> w((size_t)nC), b((size_t)nC, 0.0);   // a known solution shows a singular matrix
    for (int i = 0; i < nC; i++) w[i] = 1.0 + 0.5 * (double)((i * 7919L) % 101) / 101.0;
    for (int j = 0; j < nC; j++)
      for (int e = ptr[j]; e < ptr[j + 1]; e++) b[row[e]] += val[e] * w[j];
    if (!s.solve(b, sol)) return false;
    for (int i = 0; i < nC; i++) if (!(std::fabs(sol[i] - w[i]) < 1.0e-3)) return false;
    AiKPX.assign((size_t)kX * nC, 0.0);
    Sx = KXX;
    for (int q = 0; q < kX; q++) {
      b.assign(KPX.begin() + (long)q * nC, KPX.begin() + (long)(q + 1) * nC);
      if (!s.solve(b, sol)) return false;
      std::copy(sol.begin(), sol.end(), AiKPX.begin() + (long)q * nC);
      for (int x = 0; x < kX; x++) {
        double t = 0.0;
        for (int i = 0; i < nC; i++) t += KXP[(size_t)x * nC + i] * sol[i];
        Sx[x * kX + q] -= t;
      }
    }
    return factorIncrements();
  }

  // x += P (P^T K P)^{-1} P^T r
  bool correct(MFCoarseSolver &s, const std::vector<double> &r, std::vector<double> &x)
  {
    std::vector<double> z;
    restrictTo(r, rhs, z);
    if (!s.solve(rhs, sol)) return false;
    for (int q = 0; q < kX; q++) {
      double t = z[q];
      for (int i = 0; i < nC; i++) t -= KXP[(size_t)q * nC + i] * sol[i];
      z[q] = t;
    }
    solveIncrements(z);
    for (int q = 0; q < kX; q++) {
      if (!std::isfinite(z[q])) return false;
      if (z[q] == 0.0) continue;
      for (int i = 0; i < nC; i++) sol[i] -= AiKPX[(size_t)q * nC + i] * z[q];
      for (size_t i = 0; i < x.size(); i++) x[i] += X[q][i] * z[q];
    }
    prolong(sol, x, fixedMask);
    return true;
  }
  void setFixedMask(const char *f) { fixedMask = f; }

  // y, z = P^T r on the grid functions and on the increments; r is zero on fixed components
  void restrictTo(const std::vector<double> &r, std::vector<double> &y, std::vector<double> &z) const
  {
    y.assign((size_t)nC, 0.0);
    z.assign((size_t)kX, 0.0);
    for (int i = 0; i < nAct; i++)
      for (int q = pPtr[i]; q < pPtr[i + 1]; q++)
        for (int a = 0; a < nd; a++) {
          const int c = cDof[nd * pIdx[q] + a];
          if (c >= 0) y[c] += pWgt[q] * r[nd * i + a];
        }
    for (int q = 0; q < kX; q++)
      for (size_t i = 0; i < r.size(); i++) z[q] += X[q][i] * r[i];
  }

  // ---- the check against a dense product (MFConfig::checkCoarse) ----
  int nTotal() const { return nC + kX; }
  void column(int j, std::vector<double> &x) const         // P e_j
  {
    if (j >= nC) { x = X[j - nC]; return; }
    std::vector<double> e((size_t)nC, 0.0);
    e[j] = 1.0;
    x.assign((size_t)nd * nAct, 0.0);
    prolong(e, x, fixedMask);
  }
  double entry(int i, int j) const
  {
    if (i >= nC && j >= nC) return KXX[(size_t)(i - nC) * kX + (j - nC)];
    if (i >= nC) return KXP[(size_t)(i - nC) * nC + j];
    if (j >= nC) return KPX[(size_t)(j - nC) * nC + i];
    const auto a = row.begin() + ptr[j], b = row.begin() + ptr[j + 1], f = std::lower_bound(a, b, i);
    return (f != b && *f == i) ? val[(size_t)(f - row.begin())] : 0.0;
  }

 private:
  int nd = 0, nAct = 0, nC = 0, kX = 0, span = 1, box = 1, mLoc = 1, wAdj = 1, cn[3] = {1, 1, 1};
  bool patternNew = true, folded = false;
  const char *fixedMask = nullptr;
  std::vector<int> latNode, cIjk, cDof, cFree;             // coarse nodes by lattice position; theirs, their unknowns
  std::vector<int> pBox;                                   // a particle's first coarse node before folding,
  std::vector<signed char> pDrop;                          // and the plane left out: -1 first, 1 last, 0 none
  std::vector<int> pPtr, pIdx;                             // fine node -> parents
  std::vector<double> pWgt;
  std::vector<int> binBase, binPtr, binP, binNode, colorPtr;
  std::vector<int> ptr, row, adjRow;
  std::vector<double> val, KPX, KXP, KXX, AiKPX, Sx;       // K_PX and K_XP by increment, K_XX by row
  std::vector<int> pivR, pivC;
  std::vector<std::vector<double>> X;
  std::vector<double> rhs, sol;

  struct Scratch { std::vector<double> D, G, g; std::vector<char> on; std::vector<int> list; };

  static int half(int i) { return (i >= 0) ? i / 2 : -((1 - i) / 2); }   // floor(i / 2)
  // order[a, b): halves first, then the separator, as wide as the couplings reach
  void dissect(std::vector<int> &order, int a, int b) const
  {
    if (b - a <= 20) return;
    const int w = std::max(1, span - 1);
    int d = 0, lo = 0, hi = -1;
    for (int c = 0; c < nd; c++) {
      int l = cIjk[nd * order[a] + c], h = l;
      for (int q = a + 1; q < b; q++) {
        l = std::min(l, cIjk[nd * order[q] + c]);
        h = std::max(h, cIjk[nd * order[q] + c]);
      }
      if (h - l > hi - lo) { d = c; lo = l; hi = h; }
    }
    if (hi - lo + 1 <= 2 * w) return;
    std::vector<int> at;
    for (int q = a; q < b; q++) at.push_back(cIjk[nd * order[q] + d]);
    std::nth_element(at.begin(), at.begin() + (b - a) / 2, at.end());
    const int cut = std::min(std::max(at[(size_t)(b - a) / 2] - w / 2, lo + 1), hi - w);
    const auto left = std::stable_partition(order.begin() + a, order.begin() + b,
                                            [&](int I) { return cIjk[nd * I + d] < cut; });
    const auto right = std::stable_partition(left, order.begin() + b,
                                             [&](int I) { return cIjk[nd * I + d] >= cut + w; });
    const int m1 = (int)(left - order.begin()), m2 = (int)(right - order.begin());
    dissect(order, a, m1);
    dissect(order, m1, m2);
  }
  int offset(int i, int j) const                           // local positions of one bin
  {
    const int w = 2 * span - 1, dz = (nd == 3) ? j / (span * span) - i / (span * span) + span - 1 : 0;
    return (j % span - i % span + span - 1) + w * (((j / span) % span - (i / span) % span + span - 1) + w * dz);
  }
  int offsetOf(int I, int J) const
  {
    const int w = 2 * span - 1;
    int o = 0;
    for (int d = nd - 1; d >= 0; d--) o = o * w + (cIjk[nd * J + d] - cIjk[nd * I + d] + span - 1);
    return o;
  }
  int neighbour(int J, int o) const
  {
    const int w = 2 * span - 1;
    int q[3] = {0, 0, 0};
    for (int d = 0; d < nd; d++) { q[d] = cIjk[nd * J + d] + o % w - (span - 1); o /= w; }
    return latNode[(size_t)(q[0] + (long)cn[0] * (q[1] + (long)cn[1] * q[2]))];
  }
  int rank(int I, int a) const                             // position of component a among I's free ones
  {
    int r = 0;
    for (int c = 0; c < a; c++) if (cDof[nd * I + c] >= 0) r++;
    return r;
  }
  void prolong(const std::vector<double> &e, std::vector<double> &x, const char *isFixed) const
  {
    for (int i = 0; i < nAct; i++)
      for (int a = 0; a < nd; a++) {
        if (isFixed[nd * i + a]) continue;
        double s = 0.0;
        for (int q = pPtr[i]; q < pPtr[i + 1]; q++) {
          const int c = cDof[nd * pIdx[q] + a];
          if (c >= 0) s += pWgt[q] * e[c];
        }
        x[nd * i + a] += s;
      }
  }

  // Folding. A coarse function reaches the particle through nodes one fine cell beyond its own, so a particle near
  // a coarse plane sees three planes a direction, the outermost with little weight. Kept, they turn the 3^nd-point
  // stencil into a 5^nd-point one, and a factor costs six times as much (#1500). The value on that plane is
  // extrapolated from the two others instead, u2 = 2 u1 - u0, which is exact for linear fields, for the rows as for
  // the columns: a symmetric tangent stays symmetric. What it gives up: the matrix is no longer P^T K P. Next to a
  // fixed face the linear fields that are zero on it stay exact; next to the air, where a plane has no node, only
  // constants do; near nodes fixed inside the body (a footing) the extrapolation does not know that they are held.
  void foldBox(int p, int nBox, bool avg, Scratch &w) const
  {
    const signed char *drop = &pDrop[3 * (size_t)p];
    const int *pb = &pBox[3 * (size_t)p], stride[3] = {1, box, box * box};
    auto isNode = [&](int l) {
      const int q[3] = {l % box, (l / box) % box, l / (box * box)};
      return latNode[(size_t)(pb[0] + q[0] + (long)cn[0] * (pb[1] + q[1] + (long)cn[1] * (pb[2] + q[2])))] >= 0;
    };
    auto add = [&](int from, int to, double f) {
      w.on[to] = 1;
      for (int h = 0; h < (avg ? 18 : 9); h++) w.D[(size_t)h * nBox + to] += f * w.D[(size_t)h * nBox + from];
    };
    for (int d = 0; d < nd; d++) {
      if (drop[d] == 0) continue;
      const int out = drop[d] > 0 ? 2 : 0, in = (1 - out) * stride[d];
      for (int l = 0; l < nBox; l++) {
        if (!w.on[l] || (l / stride[d]) % box != out) continue;
        w.on[l] = 0;
        const bool mid = isNode(l + in), far = isNode(l + 2 * in);
        if (mid && far) { add(l, l + in, 2.0); add(l, l + 2 * in, -1.0); }
        else if (mid) add(l, l + in, 1.0);
        else if (far) add(l, l + 2 * in, 1.0);
        else {                                             // equal shares to the nodes of the box that is left
          std::vector<int> left;
          for (int q = 0; q < nBox; q++) {
            bool keep = true;
            for (int c = 0; c < nd; c++) {
              const int at = (q / stride[c]) % box;
              keep = keep && (drop[c] == 0 ? at < 2 : at != (drop[c] > 0 ? 2 : 0));
            }
            if (keep && inLattice(pb, q) && isNode(q)) left.push_back(q);
          }
          for (int q : left) add(l, q, 1.0 / (double)left.size());
        }
      }
    }
  }
  bool inLattice(const int *pb, int l) const
  {
    return pb[0] + l % box < cn[0] && pb[1] + (l / box) % box < cn[1] && pb[2] + l / (box * box) < cn[2];
  }

  template <class Kernel>
  void addParticle(const MFElementView &v, int p, int b, const Kernel &kernel, int M, double *A,
                   double *blk, Scratch &w) const
  {
    const int nn = nd * nd, k = kX, nc = 1 << nd;
    const bool avg = v.isAvg(p);
    const int *base = &binBase[3 * (size_t)b];
    const double *Fi = &v.Fi[(size_t)nn * p];
    std::vector<int> &list = w.list;
    std::vector<char> &on = w.on;
    list.clear();
    // gradients of the coarse functions, by component c and axis j: at the particle, at the cell centre
    // (F-bar). First by position in the particle's box; the increments' L and Lhat
    const int *pb = &pBox[3 * (size_t)p], nBox = box * box * (nd == 3 ? box : 1);
    on.assign((size_t)nBox, 0);
    w.D.assign((size_t)18 * nBox, 0.0);
    double *DG = w.D.data(), *DH = DG + 9 * (size_t)nBox;
    double Lx[8][9] = {{0}}, Lhx[8][9] = {{0}};
    auto spread = [&](int loc, const double g[3][3], double *D, double (*Lq)[9]) {
      const char *fx = &v.isFixed[nd * loc];
      for (int q = pPtr[loc]; q < pPtr[loc + 1]; q++) {
        const int *ci = &cIjk[nd * pIdx[q]];
        const int l = (ci[0] - pb[0]) + box * ((ci[1] - pb[1]) + (nd == 3 ? box * (ci[2] - pb[2]) : 0));
        on[l] = 1;
        for (int c = 0; c < nd; c++) {
          if (fx[c]) continue;
          for (int j = 0; j < nd; j++) D[(size_t)(3 * c + j) * nBox + l] += pWgt[q] * g[c][j];
        }
      }
      for (int x = 0; x < k; x++)
        for (int c = 0; c < nd; c++) {
          const double u = X[x][nd * loc + c];
          for (int j = 0; j < nd; j++) Lq[x][3 * c + j] += u * g[c][j];
        }
    };
    const int k0 = v.pOff[p], k1 = v.pOff[p + 1], oo = v.pOddOff[p];
    w.g.resize((size_t)9 * (k1 - k0));
    for (int e = k0; e < k1; e++) {
      double (*g)[3] = reinterpret_cast<double (*)[3]>(&w.g[(size_t)9 * (e - k0)]);
      for (int c = 0; c < nd; c++) {
        if (c > 0 && oo < 0) { for (int j = 0; j < nd; j++) g[c][j] = g[0][j]; continue; }
        const double *dw = (oo >= 0) ? &v.pdSc[((size_t)(oo + (e - k0)) * nd + c) * nd] : &v.pdW[(size_t)e * nd];
        for (int j = 0; j < nd; j++) {
          double s = 0.0;
          for (int K = 0; K < nd; K++) s += dw[K] * Fi[nd * K + j];
          g[c][j] = s;
        }
      }
      spread(v.pLoc[e], g, DG, Lx);
    }
    if (avg)
      for (int q = 0; q < nc; q++) {
        const int ci = v.cornerOff[p] + q;
        double g[3][3];
        for (int c = 0; c < nd; c++)
          for (int j = 0; j < nd; j++) g[c][j] = v.cornerG[(size_t)ci * nd + j];
        spread(v.corner[ci], g, DH, Lhx);
      }
    foldBox(p, nBox, avg, w);
    for (int l = 0; l < nBox; l++) {                       // and then by position in `list`, a list of the bin's
      const int q[3] = {l % box, (l / box) % box, l / (box * box)};
      if (on[l]) list.push_back(pb[0] + q[0] - base[0] + span * (pb[1] + q[1] - base[1] + span * (pb[2] + q[2] - base[2])));
    }
    w.G.resize((size_t)19 * mLoc);
    double *G = w.G.data(), *H = G + 9 * (size_t)mLoc, *acc = H + 9 * (size_t)mLoc;
    for (int l = 0, e = 0; l < nBox; l++) {
      if (!on[l]) continue;
      for (int c = 0; c < nd; c++)
        for (int j = 3 * c; j < 3 * c + nd; j++) {
          G[(size_t)j * mLoc + e] = DG[(size_t)j * nBox + l];
          H[(size_t)j * mLoc + e] = DH[(size_t)j * nBox + l];
        }
      e++;
    }
    // the linearized stress update on the unit gradients: node stress S and corner stress T
    const int nIn = avg ? 2 * nn : nn, nL = (int)list.size();
    const double vol = v.vol[p];
    double S[18][9], T[18][9];
    for (int m = 0; m < nIn; m++) {
      double L[9] = {0}, Lh[9] = {0}, St[9] = {0}, beta = 0.0, pbar = 0.0;
      double *unit = (m < nn) ? L : Lh;
      unit[3 * ((m % nn) / nd) + (m % nn) % nd] = 1.0;
      kernel(p, avg, L, Lh, St, beta, pbar);
      for (int i = 0; i < nd; i++)
        for (int j = 0; j < nd; j++) {
          S[m][nd * i + j] = vol * St[3 * i + j];
          T[m][nd * i + j] = vol * (((i == j) ? beta : 0.0) - pbar * Lh[3 * j + i]);
        }
    }
    for (int e = k0; e < k1; e++) {                        // the node blocks
      const double *g = &w.g[(size_t)9 * (e - k0)], *h = nullptr;
      if (avg)
        for (int q = v.cornerOff[p]; q < v.cornerOff[p] + nc; q++)
          if (v.corner[q] == v.pLoc[e]) h = &v.cornerG[(size_t)q * nd];
      double *B = &blk[(size_t)nn * v.pLoc[e]];
      for (int c = 0; c < nd; c++)
        for (int i = 0; i < nd; i++) {
          double f = 0.0;
          for (int j = 0; j < nd; j++) {
            double s = 0.0, t = 0.0;
            for (int l = 0; l < nd; l++) {
              s += g[3 * c + l] * S[nd * c + l][nd * i + j];
              if (h == nullptr) continue;
              s += h[l] * S[nn + nd * c + l][nd * i + j];
              t += g[3 * c + l] * T[nd * c + l][nd * i + j] + h[l] * T[nn + nd * c + l][nd * i + j];
            }
            f += s * g[3 * i + j];
            if (h != nullptr) f += t * h[j];
          }
          B[nd * i + c] += f;
        }
    }
    // one column: its stress on every row function, and on the increments
    auto addColumn = [&](const double *s, const double *t, double *col) {
      for (int i = 0; i < nd; i++) {
        const double *g = &G[(size_t)(3 * i) * mLoc], *h = &H[(size_t)(3 * i) * mLoc];
        const double *si = &s[nd * i], *ti = &t[nd * i];
        if (nd == 3 && avg)                                // the hot loops: one pass over the rows
          for (int e = 0; e < nL; e++)
            acc[e] = si[0] * g[e] + si[1] * g[mLoc + e] + si[2] * g[2 * mLoc + e] +
                     ti[0] * h[e] + ti[1] * h[mLoc + e] + ti[2] * h[2 * mLoc + e];
        else if (nd == 3)
          for (int e = 0; e < nL; e++) acc[e] = si[0] * g[e] + si[1] * g[mLoc + e] + si[2] * g[2 * mLoc + e];
        else if (avg)
          for (int e = 0; e < nL; e++)
            acc[e] = si[0] * g[e] + si[1] * g[mLoc + e] + ti[0] * h[e] + ti[1] * h[mLoc + e];
        else
          for (int e = 0; e < nL; e++) acc[e] = si[0] * g[e] + si[1] * g[mLoc + e];
        for (int e = 0; e < nL; e++) col[nd * list[e] + i] += acc[e];
      }
      for (int x = 0; x < k; x++) {
        double f = 0.0;
        for (int i = 0; i < nd; i++)
          for (int j = 0; j < nd; j++) {
            f += s[nd * i + j] * Lx[x][3 * i + j];
            if (avg) f += t[nd * i + j] * Lhx[x][3 * i + j];
          }
        col[nd * mLoc + x] += f;
      }
    };
    for (int e = 0; e < nL; e++) {
      const int J = binNode[(size_t)b * mLoc + list[e]];
      for (int c = 0; c < nd; c++) {
        if (cDof[nd * J + c] < 0) continue;
        double s[9] = {0}, t[9] = {0};
        for (int l = 0; l < nd; l++) {
          const double g = G[(size_t)(3 * c + l) * mLoc + e], h = avg ? H[(size_t)(3 * c + l) * mLoc + e] : 0.0;
          const double *Sg = S[nd * c + l], *Tg = T[nd * c + l];
          for (int q = 0; q < nn; q++) { s[q] += g * Sg[q]; t[q] += g * Tg[q]; }
          if (!avg) continue;
          const double *Sh = S[nn + nd * c + l], *Th = T[nn + nd * c + l];
          for (int q = 0; q < nn; q++) { s[q] += h * Sh[q]; t[q] += h * Th[q]; }
        }
        addColumn(s, t, &A[(size_t)(nd * list[e] + c) * M]);
      }
    }
    for (int x = 0; x < k; x++) {
      double s[9] = {0}, t[9] = {0};
      for (int m = 0; m < nIn; m++) {
        const double *grad = (m < nn) ? Lx[x] : Lhx[x];
        const double u = grad[3 * ((m % nn) / nd) + (m % nn) % nd];
        for (int q = 0; q < nn; q++) { s[q] += u * S[m][q]; t[q] += u * T[m][q]; }
      }
      addColumn(s, t, &A[(size_t)(nd * mLoc + x) * M]);
    }
  }

  void scatter(int b, int M, const double *A, double *xx)
  {
    const int k = kX;
    const int *node = &binNode[(size_t)b * mLoc];
    for (int j = 0; j < mLoc; j++) {
      const int J = node[j];
      if (J < 0) continue;
      for (int c = 0; c < nd; c++) {
        const int cj = cDof[nd * J + c];
        if (cj < 0) continue;
        const double *col = &A[(size_t)(nd * j + c) * M];
        double *out = &val[(size_t)ptr[cj]];
        for (int i = 0; i < mLoc; i++) {
          const int I = node[i];
          if (I < 0) continue;
          int at = adjRow[(size_t)J * wAdj + offset(j, i)];
          if (at < 0) continue;                            // no particle holds both nodes
          for (int a = 0; a < nd; a++) if (cDof[nd * I + a] >= 0) out[at++] += col[nd * i + a];
        }
        for (int x = 0; x < k; x++) {
          KXP[(size_t)x * nC + cj] += col[nd * mLoc + x];
          KPX[(size_t)x * nC + cj] += A[(size_t)(nd * mLoc + x) * M + nd * j + c];
        }
      }
    }
    for (int x = 0; x < k; x++)
      for (int y = 0; y < k; y++) xx[x * k + y] = A[(size_t)(nd * mLoc + y) * M + nd * mLoc + x];
  }

  // LU with full pivoting of the few equations left; pivC = -1 marks a dropped one
  bool factorIncrements()
  {
    const int k = kX;
    pivR.assign((size_t)k, -1); pivC.assign((size_t)k, -1);
    std::vector<double> d((size_t)k, 0.0);
    for (int i = 0; i < k; i++) d[i] = std::sqrt(std::fabs(KXX[i * k + i]));
    std::vector<char> usedR((size_t)k, 0), usedC((size_t)k, 0);
    for (int s = 0; s < k; s++) {
      double best = 1.0e-10;
      for (int i = 0; i < k; i++)
        for (int j = 0; j < k; j++) {
          if (usedR[i] || usedC[j] || !(d[i] > 0.0) || !(d[j] > 0.0)) continue;
          const double a = std::fabs(Sx[i * k + j]) / (d[i] * d[j]);
          if (!std::isfinite(a)) return false;
          if (a > best) { best = a; pivR[s] = i; pivC[s] = j; }
        }
      if (pivR[s] < 0) break;
      usedR[pivR[s]] = usedC[pivC[s]] = 1;
      for (int i = 0; i < k; i++) {
        if (usedR[i]) continue;
        const double f = Sx[i * k + pivC[s]] / Sx[pivR[s] * k + pivC[s]];
        Sx[i * k + pivC[s]] = f;
        for (int j = 0; j < k; j++) if (!usedC[j]) Sx[i * k + j] -= f * Sx[pivR[s] * k + j];
      }
    }
    return true;
  }
  void solveIncrements(std::vector<double> &z) const
  {
    const int k = kX;
    std::vector<double> y((size_t)k, 0.0);
    int m = 0;
    while (m < k && pivR[m] >= 0) m++;
    for (int s = 0; s < m; s++) {
      double t = z[pivR[s]];
      for (int q = 0; q < s; q++) t -= Sx[pivR[s] * k + pivC[q]] * z[pivR[q]];
      z[pivR[s]] = t;
    }
    for (int s = m - 1; s >= 0; s--) {
      double t = z[pivR[s]];
      for (int q = s + 1; q < m; q++) t -= Sx[pivR[s] * k + pivC[q]] * y[pivC[q]];
      y[pivC[s]] = t / Sx[pivR[s] * k + pivC[s]];
    }
    z = y;
  }
};

}  // namespace ladruno_mpm

#endif  // LadrunoMPMCoarseGrid_h
