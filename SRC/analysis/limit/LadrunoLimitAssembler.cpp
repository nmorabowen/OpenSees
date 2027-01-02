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
// Created: 01/2027
//
// LadrunoLimitAssembler -- see the header. Section numbers are those of tests/limit_interface.md; the row blocks carry
// the numbers of the lists in 15.4.

#include "LadrunoLimitAssembler.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iterator>

namespace ladruno_limit {

namespace {

// Receives the rows of A in increasing order. Each row names a column at most once.
class RowSink
{
public:
  RowSink(ConicProgram &program) : P(program), row(-1), counting(true) { P.indptr.assign((std::size_t)P.nVariables + 2, 0); }

  void nextRow(double rhs = 0.0)
  {
    row++;
    if (!counting) P.b[row] = rhs;
  }

  void add(i64 column, double value)
  {
    if (value == 0.0) return;
    if (counting) {
      P.indptr[column + 2]++;
    } else {
      const i64 at = P.indptr[column + 1]++;
      P.indices[at] = row;
      P.data[at] = value;
    }
  }

  i64 rows() const { return row + 1; }

  // After the first pass: indptr[j + 1] becomes the start of column j, and the second pass moves it to its end.
  void startWriting()
  {
    for (std::size_t j = 2; j < P.indptr.size(); j++) P.indptr[j] += P.indptr[j - 1];
    P.indices.resize((std::size_t)P.indptr.back());
    P.data.resize((std::size_t)P.indptr.back());
    P.b.resize((std::size_t)rows());
    counting = false;
    row = -1;
  }

  void finish() { P.indptr.pop_back(); }

private:
  ConicProgram &P;
  i64 row;
  bool counting;
};

// A long sum with its rounding carried along (Neumaier). The checker compares a value to 1e-6.
class Sum
{
public:
  Sum() : total(0.0), lost(0.0) {}
  void add(double v)
  {
    const double next = total + v;
    lost += std::fabs(total) >= std::fabs(v) ? (total - next) + v : (v - next) + total;
    total = next;
  }
  double value() const { return total + lost; }

private:
  double total, lost;
};

double product(const std::vector<double> &row, const std::vector<double> &x)
{
  Sum sum;
  for (std::size_t j = 0; j < row.size(); j++) sum.add(row[j] * x[j]);
  return sum.value();
}

// The two load parts of one query on the footings (contract 7): R = F0 + lambda F1 on the unrestrained components.
struct FootingLoads {
  std::vector<Six> F0, F1;
  std::vector<std::array<bool, 6> > restrained;
};

FootingLoads footingLoads(const Problem &problem, const Query &query)
{
  const std::size_t nF = problem.footings.size();
  FootingLoads L;
  L.restrained.assign(nF, std::array<bool, 6>());
  for (const auto &pair : query.restrained) L.restrained[pair[0]][pair[1]] = true;
  if (query.form == "ray") {
    L.F0 = query.F0;
    L.F1 = query.F1;
  } else {
    L.F0.assign(nF, Six());
    L.F1 = query.direction;   // support: d, the direction of the objective
    for (const FixedComponent &item : query.fixed) L.F0[item.footing][item.component] = item.value;
  }
  return L;
}

// The fixed body force of a region. Mutant NOGRAVITY drops it.
double fixedBodyForce(const Region &region, int c) { return LADRUNO_MUTATE_LIMIT == MUT_NOGRAVITY ? 0.0 : region.b0[c]; }

// n_S of contract 5: the normal of the set's first facet in `facets` order.
std::vector<std::array<double, 3> > setNormals(const Problem &problem)
{
  std::vector<std::array<double, 3> > normal(problem.sets.size(), std::array<double, 3>());
  std::vector<char> seen(problem.sets.size(), 0);
  for (i64 row = 0; row < problem.numFacets(); row++) {
    const i64 s = problem.facetSet[row];
    if (seen[s]) continue;
    seen[s] = 1;
    const i64 *t = problem.tet(problem.facets[2 * row]);
    const int *v = FACET_VERTICES[problem.facets[2 * row + 1]];
    double area;
    facetNormal(problem.node(t[v[0]]), problem.node(t[v[1]]), problem.node(t[v[2]]), normal[s].data(), area);
  }
  return normal;
}

ConeForm coneOf(const Problem &problem, i64 e)
{
  const Region &region = problem.regions[problem.elementRegion[e]];
  return coneForm(region.k, region.alpha);
}

// --- the Lower program, lower.p1d-vertex.v0 (contract 9) -------------------------------------------------------------

class LowerRows
{
public:
  LowerRows(const Problem &p, const Query &q)
      : problem(p), loads(footingLoads(p, q)), ray(!q.isSupport()), normals(setNormals(p)), footingFacets(p.footings.size())
  {
    for (i64 row = 0; row < p.numFacets(); row++) {
      const BoundarySet &item = p.sets[p.facetSet[row]];
      if (item.kind == SetKind::Footing) footingFacets[item.footing].push_back(row);
    }
  }

  i64 numVariables() const { return (ray ? 1 : 0) + 24 * problem.numTets(); }
  i64 sigma(i64 e, int i, int c) const { return (ray ? 1 : 0) + 24 * e + 6 * i + c; }

  void objective(std::vector<double> &c) const
  {
    if (ray) {
      c[0] = -1.0;
      return;
    }
    for (std::size_t f = 0; f < footingFacets.size(); f++)
      for (int k = 0; k < 6; k++)
        if (loads.F1[f][k] != 0.0)
          resultant((i64)f, k, [&](i64 column, double value) { c[column] -= loads.F1[f][k] * value; });
  }

  void zeroRows(RowSink &A) const
  {
    // 1. equilibrium: sum_i N(grad L_i) sigma_i + lambda b1 = -b0
    for (i64 e = 0; e < problem.numTets(); e++) {
      const Tetrahedron T = problem.element(e);
      const Region &region = problem.regions[problem.elementRegion[e]];
      for (int r = 0; r < 3; r++) {
        A.nextRow(-fixedBodyForce(region, r));
        if (ray) A.add(0, region.b1[r]);
        for (int i = 0; i < 4; i++) tractionEntries(A, e, i, r, T.grad[i], 1.0);
      }
    }
    // 2. traction continuity: N(n) sigma_- - N(n) sigma_+ = 0, with the normal and the vertex order of e-
    for (const InteriorFacet &F : problem.interior) {
      const Tetrahedron T = problem.element(F.e1);
      const double scale = LADRUNO_MUTATE_LIMIT == MUT_NOTRACTION ? 0.0 : 1.0;
      for (int a = 0; a < 3; a++) {
        const int i1 = FACET_VERTICES[F.f1][a];
        const i64 vertex = problem.tet(F.e1)[i1];
        int i2 = 0;
        while (problem.tet(F.e2)[i2] != vertex) i2++;
        for (int r = 0; r < 3; r++) {
          A.nextRow();
          tractionEntries(A, F.e1, i1, r, T.normal[F.f1], scale);
          tractionEntries(A, F.e2, i2, r, T.normal[F.f1], -scale);
        }
      }
    }
    // 3. exterior facets
    for (i64 row = 0; row < problem.numFacets(); row++) {
      const i64 e = problem.facets[2 * row];
      const int f = (int)problem.facets[2 * row + 1];
      const i64 s = problem.facetSet[row];
      const SetKind kind = problem.sets[s].kind;
      if (kind == SetKind::Free || kind == SetKind::Traction) {
        const Tetrahedron T = problem.element(e);
        for (int a = 0; a < 3; a++)
          for (int r = 0; r < 3; r++) {
            A.nextRow(problem.t0[9 * row + 3 * a + r]);
            if (ray) A.add(0, -problem.t1[9 * row + 3 * a + r]);
            tractionEntries(A, e, FACET_VERTICES[f][a], r, T.normal[f], 1.0);
          }
      } else if (kind == SetKind::Symmetry) {
        double tangent[2][3], entries[6];
        tangentBasis(normals[s].data(), tangent[0], tangent[1]);
        for (int a = 0; a < 3; a++)
          for (int k = 0; k < 2; k++) {
            A.nextRow();
            tractionRow(tangent[k], normals[s].data(), entries);
            for (int c = 0; c < 6; c++) A.add(sigma(e, FACET_VERTICES[f][a], c), entries[c]);
          }
      }
    }
    // 4. resultants: R - lambda F1 = F0
    if (ray)
      for (std::size_t f = 0; f < footingFacets.size(); f++)
        for (int k = 0; k < 6; k++) {
          if (loads.restrained[f][k]) continue;
          A.nextRow(loads.F0[f][k]);
          A.add(0, -loads.F1[f][k]);
          resultant((i64)f, k, [&](i64 column, double value) { A.add(column, value); });
        }
  }

  void coneRows(RowSink &A) const
  {
    // 5. s = (sqrt2 (k - alpha one^T sigma), Q sigma)
    for (i64 e = 0; e < problem.numTets(); e++) {
      const ConeForm form = coneOf(problem, e);
      for (int i = 0; i < 4; i++) {
        A.nextRow(form.radius);
        for (int c = 0; c < 3; c++) A.add(sigma(e, i, c), form.dilation);
        for (int q = 0; q < 5; q++) {
          A.nextRow();
          for (int c = 0; c < 6; c++) A.add(sigma(e, i, c), -CONE_Q[q][c]);
        }
      }
    }
  }

  std::vector<ConeBlock> cones() const { return {{6, 4 * problem.numTets()}}; }

  void candidate(const std::vector<double> &x, Candidate &out) const
  {
    out.resultant.assign(6 * footingFacets.size(), 0.0);
    for (std::size_t f = 0; f < footingFacets.size(); f++)
      for (int k = 0; k < 6; k++) {
        Sum sum;
        resultant((i64)f, k, [&](i64 column, double value) { sum.add(value * x[column]); });
        out.resultant[6 * f + k] = sum.value();
      }
    out.sigma.assign(x.begin() + sigma(0, 0, 0), x.end());
    if (ray) {
      out.value = x[0];
    } else {
      Sum sum;
      for (std::size_t f = 0; f < footingFacets.size(); f++)
        for (int k = 0; k < 6; k++) sum.add(loads.F1[f][k] * out.resultant[6 * f + k]);
      out.value = sum.value();
    }
    out.objective = -out.value;   // exactly (contract 15.3)
    out.claims = std::isfinite(out.value);
  }

private:
  // scale * (N(n) sigma_ei)_r
  void tractionEntries(RowSink &A, i64 e, int i, int r, const double n[3], double scale) const
  {
    for (int k = 0; k < 3; k++) A.add(sigma(e, i, NV_COL[r][k]), scale * n[NV_COMP[r][k]]);
  }

  // Component k of the resultant of footing f as a row over sigma (contract 6), one call per column. The facets of an
  // element are neighbours in `facets` order, so an element with two facets under the footing is summed first.
  template <class Add> void resultant(i64 f, int k, Add add) const
  {
    const std::vector<i64> &rows = footingFacets[f];
    for (std::size_t at = 0; at < rows.size();) {
      const i64 e = problem.facets[2 * rows[at]];
      const Tetrahedron T = problem.element(e);
      double sum[4][6] = {{0.0}};
      for (; at < rows.size() && problem.facets[2 * rows[at]] == e; at++) {
        const int facet = (int)problem.facets[2 * rows[at] + 1];
        const int *v = FACET_VERTICES[facet];
        double x[3][3], arm[3][3], onTraction[3], entries[6];
        for (int a = 0; a < 3; a++)
          for (int c = 0; c < 3; c++) x[a][c] = T.x[v[a]][c];
        facetArms(x, problem.footings[f].xRef, T.area[facet], arm);
        for (int a = 0; a < 3; a++) {
          resultantRow(k, T.area[facet], arm[a], onTraction);
          tractionRow(onTraction, T.normal[facet], entries);
          for (int c = 0; c < 6; c++) sum[v[a]][c] += entries[c];
        }
      }
      for (int i = 0; i < 4; i++)
        for (int c = 0; c < 6; c++) add(sigma(e, i, c), sum[i][c]);
    }
  }

  const Problem &problem;
  const FootingLoads loads;
  const bool ray;
  const std::vector<std::array<double, 3> > normals;
  std::vector<std::vector<i64> > footingFacets;   // rows of `facets` under each footing, over all its sets
};

// --- the two Upper programs (contract 10 and 12) ---------------------------------------------------------------------

// A velocity node: a mesh node in the control, a node of one element in the jump formulation. (e, a) is an element node
// that carries it and gives its position. Two entries with one id are the same node.
struct VelocityNode {
  i64 id, e;
  int a;
  bool operator<(const VelocityNode &o) const { return id < o.id; }
  bool operator==(const VelocityNode &o) const { return id == o.id; }
};

class UpperRows
{
public:
  UpperRows(const Problem &p, const Query &q, bool isBroken)
      : problem(p), query(q), loads(footingLoads(p, q)), ray(!q.isSupport()), broken(isBroken), normals(setNormals(p)),
        nVelocity(3 * (isBroken ? 10 * p.numTets() : p.numNodes())), nFooting(6 * (i64)p.footings.size()),
        setNodes(p.sets.size()), footingNodes(p.footings.size())
  {
    for (i64 row = 0; row < p.numFacets(); row++) {
      const i64 e = p.facets[2 * row], s = p.facetSet[row];
      const SetKind kind = p.sets[s].kind;
      if (kind != SetKind::Fixed && kind != SetKind::Symmetry && kind != SetKind::Footing) continue;
      std::vector<VelocityNode> &nodes = kind == SetKind::Fixed      ? fixedNodes
                                         : kind == SetKind::Symmetry ? setNodes[s]
                                                                     : footingNodes[p.sets[s].footing];
      for (int j = 0; j < 6; j++) {
        const int a = FACET_NODES[p.facets[2 * row + 1]][j];
        nodes.push_back({nodeId(e, a), e, a});
      }
    }
    sortUnique(fixedNodes);
    for (auto &nodes : setNodes) {
      sortUnique(nodes);
      std::vector<VelocityNode> kept;
      std::set_difference(nodes.begin(), nodes.end(), fixedNodes.begin(), fixedNodes.end(), std::back_inserter(kept));
      nodes.swap(kept);
    }
    for (auto &nodes : footingNodes) sortUnique(nodes);
    workRates();
  }

  i64 numVariables() const { return nVelocity + nFooting + 24 * problem.numTets() + (broken ? 18 * (i64)problem.interior.size() : 0); }

  void objective(std::vector<double> &c) const
  {
    for (i64 e = 0; e < problem.numTets(); e++) {
      const double weight = problem.element(e).volume / 4.0 * coneOf(problem, e).radius;
      for (int i = 0; i < 4; i++) c[flow(e, i, 0)] = weight;
    }
    if (broken)
      for (std::size_t F = 0; F < problem.interior.size(); F++) {
        const InteriorFacet &facet = problem.interior[F];
        const double weight = problem.element(facet.e1).area[facet.f1] / 6.0 * jumpOf(facet.e1).kJ;
        for (int B = 0; B < 6; B++) c[jump((i64)F, B, 0)] = weight;
      }
    for (std::size_t j = 0; j < W0.size(); j++) c[j] -= W0[j];
  }

  void zeroRows(RowSink &A) const
  {
    // 1. flow: B_ei v - sqrt2 alpha r one - Q^T z = 0
    for (i64 e = 0; e < problem.numTets(); e++) {
      const Tetrahedron T = problem.element(e);
      const ConeForm form = coneOf(problem, e);
      for (int i = 0; i < 4; i++) {
        double grad[10][3];
        T.p2Gradients(i, grad);
        for (int c = 0; c < 6; c++) {
          A.nextRow();
          for (int a = 0; a < 10; a++)
            for (int k = 0; k < NT_COUNT[c]; k++) A.add(velocity(nodeId(e, a), NT_ROW[c][k]), grad[a][NT_COMP[c][k]]);
          if (c < 3) A.add(flow(e, i, 0), -form.dilation);
          for (int q = 0; q < 5; q++) A.add(flow(e, i, 1 + q), -CONE_Q[q][c]);
        }
      }
    }
    // 2. jumps: n . c_B = tau rho, T1 . c_B = y1, T2 . c_B = y2, with c_B of v+ - v- in the facet order of e-
    if (broken)
      for (std::size_t F = 0; F < problem.interior.size(); F++) jumpRows(A, (i64)F);
    // 3. fixed nodes
    for (const VelocityNode &node : fixedNodes)
      for (int c = 0; c < 3; c++) {
        A.nextRow();
        A.add(velocity(node.id, c), 1.0);
      }
    // 4. symmetry sets, in order; fixed nodes were taken out
    for (std::size_t s = 0; s < setNodes.size(); s++)
      for (const VelocityNode &node : setNodes[s]) {
        A.nextRow();
        for (int c = 0; c < 3; c++) A.add(velocity(node.id, c), normals[s][c]);
      }
    // 5. footings: v - u - w x r = 0
    for (std::size_t f = 0; f < footingNodes.size(); f++)
      for (const VelocityNode &node : footingNodes[f]) {
        double r[3];
        leverArm(node, problem.footings[f].xRef, r);
        for (int c = 0; c < 3; c++) {
          const int j = (c + 1) % 3, k = (c + 2) % 3;   // (w x r)_c = w_j r_k - w_k r_j
          A.nextRow();
          A.add(velocity(node.id, c), 1.0);
          A.add(footing((i64)f, c), -1.0);
          A.add(footing((i64)f, 3 + j), -r[k]);
          A.add(footing((i64)f, 3 + k), r[j]);
        }
      }
    // 6. restrained components in list order, then W1 = 1 or V = d
    for (const auto &pair : query.restrained) {
      A.nextRow();
      A.add(footing(pair[0], (int)pair[1]), 1.0);
    }
    if (ray) {
      A.nextRow(1.0);
      for (std::size_t j = 0; j < W1.size(); j++) A.add((i64)j, W1[j]);
    } else {
      for (std::size_t f = 0; f < loads.restrained.size(); f++)
        for (int c = 0; c < 6; c++) {
          if (loads.restrained[f][c]) continue;
          A.nextRow(loads.F1[f][c]);
          A.add(footing((i64)f, c), 1.0);
        }
    }
  }

  void coneRows(RowSink &A) const
  {
    // 7. -(r, z) + s = 0, then -(rho, y) + s = 0
    for (i64 j = nVelocity + nFooting; j < numVariables(); j++) {
      A.nextRow();
      A.add(j, -1.0);
    }
  }

  std::vector<ConeBlock> cones() const
  {
    std::vector<ConeBlock> list = {{6, 4 * problem.numTets()}};
    if (broken) list.push_back({3, 6 * (i64)problem.interior.size()});
    return list;
  }

  void candidate(const std::vector<double> &x, Candidate &out) const
  {
    std::vector<double> q(x.begin(), x.begin() + nVelocity + nFooting);   // the cone variables are not a part of the field
    if (!ray) prescribe(q);
    const double margin = dissipation(q) - product(W0, q);
    out.objective = margin;
    out.referenceWork = ray ? product(W1, q) : 0.0;
    out.value = ray ? margin / out.referenceWork : margin;
    out.claims = (!ray || out.referenceWork > 0.0) && std::isfinite(out.value);
    out.footingVelocity.assign(q.begin() + nVelocity, q.end());
    q.resize((std::size_t)nVelocity);
    out.velocity.swap(q);
  }

private:
  i64 nodeId(i64 e, int a) const { return broken ? 10 * e + a : problem.tet(e)[a]; }
  i64 velocity(i64 id, int c) const { return 3 * id + c; }
  i64 footing(i64 f, int c) const { return nVelocity + 6 * f + c; }
  i64 flow(i64 e, int i, int k) const { return nVelocity + nFooting + 24 * e + 6 * i + k; }   // k: r, z1..z5
  i64 jump(i64 F, int B, int k) const { return nVelocity + nFooting + 24 * problem.numTets() + 18 * F + 3 * B + k; }   // rho, y1, y2

  // r = x - x_ref at a vertex, and the mean of the two vertex arms at a mid-edge node (19.6.2). The midpoint minus x_ref is
  // the same number only near the origin: 1e5 body sizes away it is wrong in the eleventh digit.
  void leverArm(const VelocityNode &node, const double xRef[3], double r[3]) const
  {
    const i64 *t = problem.tet(node.e);
    if (node.a < 4) {
      sub3(problem.node(t[node.a]), xRef, r);
      return;
    }
    double r1[3], r2[3];
    sub3(problem.node(t[EDGES[node.a - 4][0]]), xRef, r1);
    sub3(problem.node(t[EDGES[node.a - 4][1]]), xRef, r2);
    for (int c = 0; c < 3; c++) r[c] = 0.5 * (r1[c] + r2[c]);
  }

  JumpForm jumpOf(i64 e) const
  {
    const Region &region = problem.regions[problem.elementRegion[e]];
    return jumpForm(region.k, region.alpha);
  }

  // Keeps the entry of the smallest element, so that the library's sort has no say in it.
  static void sortUnique(std::vector<VelocityNode> &nodes)
  {
    std::sort(nodes.begin(), nodes.end(), [](const VelocityNode &p, const VelocityNode &q) {
      return p.id != q.id ? p.id < q.id : p.e != q.e ? p.e < q.e : p.a < q.a;
    });
    nodes.erase(std::unique(nodes.begin(), nodes.end()), nodes.end());
  }

  // The two sides of an interior facet: its area, its directions n, T1, T2, and the velocity nodes of e- and e+.
  struct Sides {
    double area, direction[3][3];
    i64 minus[6], plus[6];   // matched by global node id
  };

  Sides sidesOf(i64 F) const
  {
    const InteriorFacet &facet = problem.interior[F];
    const Tetrahedron T = problem.element(facet.e1);
    Sides S;
    S.area = T.area[facet.f1];
    for (int c = 0; c < 3; c++) S.direction[0][c] = T.normal[facet.f1][c];
    tangentBasis(S.direction[0], S.direction[1], S.direction[2]);
    for (int j = 0; j < 6; j++) {
      const int a = FACET_NODES[facet.f1][j];
      int b = 0;
      while (problem.tet(facet.e2)[b] != problem.tet(facet.e1)[a]) b++;
      S.minus[j] = nodeId(facet.e1, a);
      S.plus[j] = nodeId(facet.e2, b);
    }
    return S;
  }

  // D of contract 17.4 step 6 over the velocities and the footing velocities, by the plain formulas.
  double dissipation(const std::vector<double> &q) const
  {
    Sum D;
    for (i64 e = 0; e < problem.numTets(); e++) {
      const Tetrahedron T = problem.element(e);
      const ConeForm form = coneOf(problem, e);
      double v[10][3];   // relative to the first node: a large common velocity would cost digits
      for (int a = 0; a < 10; a++)
        for (int c = 0; c < 3; c++) v[a][c] = q[velocity(nodeId(e, a), c)] - q[velocity(nodeId(e, 0), c)];
      for (int i = 0; i < 4; i++) {
        double grad[10][3], d[6];
        T.p2Gradients(i, grad);
        for (int c = 0; c < 6; c++) {
          d[c] = 0.0;
          for (int a = 0; a < 10; a++)
            for (int k = 0; k < NT_COUNT[c]; k++) d[c] += v[a][NT_ROW[c][k]] * grad[a][NT_COMP[c][k]];
        }
        D.add(T.volume / 4.0 * dissipationDensity(form, d));
      }
    }
    if (broken)
      for (std::size_t F = 0; F < problem.interior.size(); F++) {
        const Sides S = sidesOf((i64)F);
        const JumpForm form = jumpOf(problem.interior[F].e1);
        double jump[6][3];
        for (int j = 0; j < 6; j++)
          for (int c = 0; c < 3; c++) jump[j][c] = q[velocity(S.plus[j], c)] - q[velocity(S.minus[j], c)];
        for (int B = 0; B < 6; B++) {
          int node[3];
          double weight[3], part[3] = {0.0, 0.0, 0.0};   // along n, T1, T2
          const int n = bernstein(B, node, weight);
          for (int k = 0; k < 3; k++)
            for (int j = 0; j < n; j++) part[k] += weight[j] * dot3(S.direction[k], jump[node[j]]);
          D.add(S.area / 6.0 * jumpDissipation(form, part[0], std::sqrt(part[1] * part[1] + part[2] * part[2])));
        }
      }
    return D.value();
  }

  // V = d of a support query, and the velocity of its rigid footings, from the query's own numbers: the solver meets
  // these rows only to its tolerance, and the value is a bound on this direction and on no other.
  void prescribe(std::vector<double> &q) const
  {
    for (std::size_t f = 0; f < footingNodes.size(); f++) {
      const Six &V = loads.F1[f];
      for (int c = 0; c < 6; c++) q[footing((i64)f, c)] = V[c];
      for (const VelocityNode &node : footingNodes[f]) {
        if (std::binary_search(fixedNodes.begin(), fixedNodes.end(), node)) continue;   // the wall has the last word
        double r[3], turn[3];
        leverArm(node, problem.footings[f].xRef, r);
        cross3(&V[3], r, turn);
        for (int c = 0; c < 3; c++) q[velocity(node.id, c)] = V[c] + turn[c];
      }
    }
  }

  void jumpRows(RowSink &A, i64 F) const
  {
    const Sides S = sidesOf(F);
    const double tau = jumpOf(problem.interior[F].e1).tau;
    for (int B = 0; B < 6; B++) {
      int node[3];
      double weight[3];
      const int n = bernstein(B, node, weight);
      for (int k = 0; k < 3; k++) {
        A.nextRow();
        for (int j = 0; j < n; j++)
          for (int c = 0; c < 3; c++) {
            A.add(velocity(S.plus[node[j]], c), weight[j] * S.direction[k][c]);
            A.add(velocity(S.minus[node[j]], c), -weight[j] * S.direction[k][c]);
          }
        A.add(jump(F, B, k), k == 0 ? -tau : -1.0);
      }
    }
  }

  // The coefficients of W0 and W1 over the velocities and the footing velocities (contract 10).
  void workRates()
  {
    W0.assign((std::size_t)(nVelocity + nFooting), 0.0);
    W1.assign((std::size_t)(nVelocity + nFooting), 0.0);
    for (i64 e = 0; e < problem.numTets(); e++) {
      const Region &region = problem.regions[problem.elementRegion[e]];
      const double volume = problem.element(e).volume;
      for (int a = 0; a < 10; a++)
        for (int c = 0; c < 3; c++) {
          W0[velocity(nodeId(e, a), c)] += fixedBodyForce(region, c) * volume * volumeWork(a);
          W1[velocity(nodeId(e, a), c)] += region.b1[c] * volume * volumeWork(a);
        }
    }
    for (i64 row = 0; row < problem.numFacets(); row++) {
      if (problem.sets[problem.facetSet[row]].kind != SetKind::Traction) continue;
      const i64 e = problem.facets[2 * row];
      const int f = (int)problem.facets[2 * row + 1];
      const double area = problem.element(e).area[f];
      for (int j = 0; j < 6; j++)
        for (int i = 0; i < 3; i++)
          for (int c = 0; c < 3; c++) {
            const i64 column = velocity(nodeId(e, FACET_NODES[f][j]), c);
            W0[column] += problem.t0[9 * row + 3 * i + c] * area * facetWork(i, j);
            W1[column] += problem.t1[9 * row + 3 * i + c] * area * facetWork(i, j);
          }
    }
    if (ray)   // a support query has no F0, and its direction is the normalisation of row block 6
      for (std::size_t f = 0; f < loads.F0.size(); f++)
        for (int c = 0; c < 6; c++) {
          W0[footing((i64)f, c)] += loads.F0[f][c];
          W1[footing((i64)f, c)] += loads.F1[f][c];
        }
  }

  const Problem &problem;
  const Query &query;
  const FootingLoads loads;
  const bool ray, broken;
  const std::vector<std::array<double, 3> > normals;
  const i64 nVelocity, nFooting;
  std::vector<VelocityNode> fixedNodes;
  std::vector<std::vector<VelocityNode> > setNodes;       // symmetry sets only, without the fixed nodes
  std::vector<std::vector<VelocityNode> > footingNodes;   // per footing, over all its sets
  std::vector<double> W0, W1;
};

template <class Rows> void build(const Rows &rows, ConicProgram &P)
{
  P.nVariables = rows.numVariables();
  P.cones = rows.cones();
  P.c.assign((std::size_t)P.nVariables, 0.0);
  rows.objective(P.c);
  RowSink sink(P);
  rows.zeroRows(sink);
  P.nZero = sink.rows();
  rows.coneRows(sink);
  P.nRows = sink.rows();
  sink.startWriting();
  rows.zeroRows(sink);
  rows.coneRows(sink);
  sink.finish();
}

}  // namespace

const Formulation &findFormulation(const std::string &id, const Problem &problem)
{
  for (const Formulation &formulation : FORMULATIONS) {
    if (id != formulation.id) continue;
    if (formulation.kind == FormulationKind::UpperJump)
      for (const Region &region : problem.regions)
        require(jumpApplies(region.alpha), "formulation_not_applicable",
                "region '" + region.name + "' has alpha >= 1/sqrt(12), where the jump cone does not exist");
    return formulation;
  }
  throw Refusal("formulation_not_admitted", "'" + id + "'");
}

void assemble(const Problem &problem, const Query &query, const Formulation &formulation, ConicProgram &program)
{
  program = ConicProgram();
  program.formulation = &formulation;
  program.queryId = query.id;
  program.problemSha256 = problem.sha256;
  if (formulation.kind == FormulationKind::Lower) build(LowerRows(problem, query), program);
  else build(UpperRows(problem, query, formulation.kind == FormulationKind::UpperJump), program);
  for (const std::vector<double> *values : {&program.data, &program.b, &program.c})
    for (double v : *values) require(std::isfinite(v), "array_non_finite", "the program overflows; check the units");
}

void candidateOf(const Problem &problem, const Query &query, const Formulation &formulation, const std::vector<double> &x,
                 Candidate &candidate)
{
  candidate = Candidate();
  if (formulation.kind == FormulationKind::Lower) LowerRows(problem, query).candidate(x, candidate);
  else UpperRows(problem, query, formulation.kind == FormulationKind::UpperJump).candidate(x, candidate);
}

}  // namespace ladruno_limit
