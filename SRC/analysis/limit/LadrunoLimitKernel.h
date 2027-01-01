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
// LadrunoLimitKernel.h -- the operators of limit analysis on one straight tetrahedron and one facet (WP-237f, ADR 237).
//
// Plain arrays, no OpenSees type and no allocation. Every formula is the one of the contract, tests/limit_interface.md,
// and the section is named at each function. Conventions (contract section 2): tension positive; Voigt order
// xx, yy, zz, xy, yz, zx; stress holds tensor shear, strain rate engineering shear; facet normals are outward from the
// element that owns the facet.
//
// Geometry uses the four vertices only. The mid-edge coordinates of the file are checked by the reader and never enter an
// operator (contract 3.1), so the geometry is exactly affine. It is computed from edge vectors (19.6, common notation).

#ifndef LadrunoLimitKernel_h
#define LadrunoLimitKernel_h

#include <cmath>
#include <cstdint>

// ADR-87 D2, family LIMIT. This header stays free of OpenSees, so it repeats the default of SRC/Ladruno_mutation.h, as
// LadrunoMPMCore.h does. The build sets LADRUNO_MUTATE_LIMIT for a mutant and never for a normal binary.
#ifndef LADRUNO_MUTATE_LIMIT
#  define LADRUNO_MUTATE_LIMIT 0
#endif

namespace ladruno_limit {

typedef std::int64_t i64;

// The mutant modes of family LIMIT; the numbers are those of SRC/Ladruno_mutation.h.
const int MUT_NOTRACTION = 33;   // the rows of traction continuity across interior facets are empty
const int MUT_NOGRAVITY = 34;    // b0 is dropped, in the Lower's equilibrium and in the Upper's W0
const int MUT_RESULTANTFLIP = 35;   // the footing resultant has the wrong sign
const int MUT_WEAKCONE = 36;     // the yield cone is 1.5 times too large
const double MUT_CONE_FACTOR = 1.5;
// The rules of contract amendment 7 and of page 2.8 in Ladruno_implementation/237f_limit_files.md, each one switched off.
const int MUT_LAXSTORAGE = 37;    // a filter and a dataset written in part pass (without any rule, a test file ends the process)
const int MUT_ZEROTEXT = 38;      // a text may hold a zero byte
const int MUT_SHAREDNODE = 39;    // a mid-edge node may be a vertex too, or serve two edges
const int MUT_ONEVERTEX = 40;     // one vertex of a roller facet is tested against the plane
const int MUT_IDLELOAD = 41;      // b1 of a region without elements counts as a load

// --- tables (contract 3.1, 3.2) -------------------------------------------------------------------------------------

const int EDGES[6][2] = {{0, 1}, {1, 2}, {2, 0}, {0, 3}, {1, 3}, {2, 3}};
const int FACET_VERTICES[4][3] = {{1, 2, 3}, {0, 3, 2}, {0, 1, 3}, {0, 2, 1}};
// The six P2 nodes of a facet: vertices a, b, c, then edges (a,b), (b,c), (c,a).
const int FACET_NODES[4][6] = {{1, 2, 3, 5, 9, 8}, {0, 3, 2, 7, 9, 6}, {0, 1, 3, 4, 8, 7}, {0, 2, 1, 6, 5, 4}};
// The same edges as pairs of positions among the facet's vertices.
const int FACET_EDGES[3][2] = {{0, 1}, {1, 2}, {2, 0}};

// N(n) of contract 2.1, by its non-zero entries: in row r, column NV_COL[r][k] holds n[NV_COMP[r][k]].
const int NV_COL[3][3] = {{0, 3, 5}, {1, 3, 4}, {2, 4, 5}};
const int NV_COMP[3][3] = {{0, 1, 2}, {1, 0, 2}, {2, 1, 0}};
// N(n)^T by rows: strain-rate component c takes n[NT_COMP[c][k]] times velocity component NT_ROW[c][k].
const int NT_COUNT[6] = {1, 1, 1, 2, 2, 2};
const int NT_ROW[6][2] = {{0, 0}, {1, 1}, {2, 2}, {0, 1}, {1, 2}, {0, 2}};
const int NT_COMP[6][2] = {{0, 0}, {1, 1}, {2, 2}, {1, 0}, {2, 1}, {2, 0}};

// --- small vector algebra -------------------------------------------------------------------------------------------

inline double dot3(const double a[3], const double b[3]) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

inline void cross3(const double a[3], const double b[3], double out[3])
{
  out[0] = a[1] * b[2] - a[2] * b[1];
  out[1] = a[2] * b[0] - a[0] * b[2];
  out[2] = a[0] * b[1] - a[1] * b[0];
}

inline void sub3(const double a[3], const double b[3], double out[3])
{
  for (int c = 0; c < 3; c++) out[c] = a[c] - b[c];
}

// The row t^T N(n) over a Voigt stress: the component of the traction N(n) sigma along t.
inline void tractionRow(const double t[3], const double n[3], double row[6])
{
  for (int c = 0; c < 6; c++) row[c] = 0.0;
  for (int r = 0; r < 3; r++)
    for (int k = 0; k < 3; k++) row[NV_COL[r][k]] += t[r] * n[NV_COMP[r][k]];
}

// --- facets (contract 3.2, 5) ---------------------------------------------------------------------------------------

// Normal and area of a facet from its vertices a, b, c in the order of 3.2: u = xb - xa, w = xc - xa, q = u x w,
// n = q / |q| with the square sum taken left to right. This is the formula the contract fixes bit for bit for the normal
// n_S of a symmetry set (section 5, amendment 2 m6), and every facet uses it.
inline void facetNormal(const double xa[3], const double xb[3], const double xc[3], double n[3], double &area)
{
  double u[3], w[3], q[3];
  sub3(xb, xa, u);
  sub3(xc, xa, w);
  cross3(u, w, q);
  const double norm = std::sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2]);
  for (int c = 0; c < 3; c++) n[c] = q[c] / norm;
  area = 0.5 * norm;
}

// Tangent basis of contract 5: m is the index of the smallest |n_m|, the first if tied;
// T1 = (e_m x n) / |e_m x n|, T2 = n x T1.
inline void tangentBasis(const double n[3], double t1[3], double t2[3])
{
  int m = 0;
  for (int c = 1; c < 3; c++)
    if (std::fabs(n[c]) < std::fabs(n[m])) m = c;
  double e[3] = {0.0, 0.0, 0.0};
  e[m] = 1.0;
  cross3(e, n, t1);
  const double norm = std::sqrt(t1[0] * t1[0] + t1[1] * t1[1] + t1[2] * t1[2]);
  for (int c = 0; c < 3; c++) t1[c] /= norm;
  cross3(n, t1, t2);
}

// int L_i N_j dA over a facet of area 1 (contract 10), i the facet vertex of the traction, j the facet node.
inline double facetWork(int i, int j)
{
  if (j < 3) return j == i ? 1.0 / 30.0 : -1.0 / 60.0;
  const int *edge = FACET_EDGES[j - 3];
  return (edge[0] == i || edge[1] == i) ? 2.0 / 15.0 : 1.0 / 15.0;
}

// int N_j dV over an element of volume 1 (contract 10).
inline double volumeWork(int node) { return node < 4 ? -1.0 / 20.0 : 1.0 / 5.0; }

// The lever arms of contract 6: M = sum_b arm_b x t_b with arm_b = sum_a A w_ab (x_a - x_ref), w_ab = 1/6 if a = b,
// else 1/12.
inline void facetArms(const double x[3][3], const double xRef[3], double area, double arm[3][3])
{
  for (int b = 0; b < 3; b++)
    for (int c = 0; c < 3; c++) {
      arm[b][c] = 0.0;
      for (int a = 0; a < 3; a++) arm[b][c] += area * (a == b ? 1.0 / 6.0 : 1.0 / 12.0) * (x[a][c] - xRef[c]);
    }
}

// Component c of the resultant (F, then M; contract 6) that the traction t at one facet vertex adds, as the row t -> R_c.
inline void resultantRow(int c, double area, const double arm[3], double row[3])
{
  row[0] = row[1] = row[2] = 0.0;
  switch (c) {
  case 0: case 1: case 2: row[c] = area / 3.0; break;
  case 3: row[1] = -arm[2]; row[2] = arm[1]; break;     // (arm x t)_x = arm_y t_z - arm_z t_y
  case 4: row[0] = arm[2]; row[2] = -arm[0]; break;     // (arm x t)_y = arm_z t_x - arm_x t_z
  default: row[0] = -arm[1]; row[1] = arm[0]; break;    // (arm x t)_z = arm_x t_y - arm_y t_x
  }
  if (LADRUNO_MUTATE_LIMIT == MUT_RESULTANTFLIP)
    for (int k = 0; k < 3; k++) row[k] = -row[k];
}

// --- the tetrahedron (contract 3.3) ---------------------------------------------------------------------------------

struct Tetrahedron {
  double x[4][3];        // the vertices
  double volume;
  double grad[4][3];     // grad L_i
  double normal[4][3];   // outward, by local facet
  double area[4];

  // grad L_f = -q_f / (6 V), with q_f = 2 A_f n_f: the second route of 3.3, from edge vectors.
  void set(const double vertices[4][3])
  {
    for (int i = 0; i < 4; i++)
      for (int c = 0; c < 3; c++) x[i][c] = vertices[i][c];
    double a[3], b[3], d[3], q[3];
    sub3(x[1], x[0], a);
    sub3(x[2], x[0], b);
    sub3(x[3], x[0], d);
    cross3(b, d, q);
    const double sixV = dot3(a, q);
    volume = sixV / 6.0;
    for (int f = 0; f < 4; f++) {
      const int *v = FACET_VERTICES[f];
      facetNormal(x[v[0]], x[v[1]], x[v[2]], normal[f], area[f]);
      sub3(x[v[1]], x[v[0]], a);
      sub3(x[v[2]], x[v[0]], b);
      cross3(a, b, q);
      for (int c = 0; c < 3; c++) grad[f][c] = -q[c] / sixV;
    }
  }

  // Position of P2 node `a`: a vertex, or the midpoint of its edge.
  void node(int a, double out[3]) const
  {
    for (int c = 0; c < 3; c++) out[c] = a < 4 ? x[a][c] : 0.5 * (x[EDGES[a - 4][0]][c] + x[EDGES[a - 4][1]][c]);
  }

  // Gradients of the ten P2 shape functions at vertex m.
  void p2Gradients(int m, double out[10][3]) const
  {
    for (int c = 0; c < 3; c++) {
      for (int i = 0; i < 4; i++) out[i][c] = (i == m ? 3.0 : -1.0) * grad[i][c];
      for (int k = 0; k < 6; k++) {
        const int a = EDGES[k][0], b = EDGES[k][1];
        out[4 + k][c] = a == m ? 4.0 * grad[b][c] : b == m ? 4.0 * grad[a][c] : 0.0;
      }
    }
  }
};

// --- the cone map Q (contract 4.2) ----------------------------------------------------------------------------------

// |Q sigma|^2 = 2 J2 and Q (1,1,1,0,0,0)^T = 0. RowSink::add drops the zeros.
const double SQRT2 = 1.4142135623730950488;
const double SQRT3 = 1.7320508075688772935;
const double SQRT6 = 2.4494897427831780982;
const double CONE_Q[5][6] = {{1.0 / SQRT2, -1.0 / SQRT2, 0.0, 0.0, 0.0, 0.0},
                             {-1.0 / SQRT6, -1.0 / SQRT6, 2.0 / SQRT6, 0.0, 0.0, 0.0},
                             {0.0, 0.0, 0.0, SQRT2, 0.0, 0.0},
                             {0.0, 0.0, 0.0, 0.0, SQRT2, 0.0},
                             {0.0, 0.0, 0.0, 0.0, 0.0, SQRT2}};

// --- the jump (contract 12.1) ---------------------------------------------------------------------------------------

// Bernstein coefficient B of a quadratic on a facet, from its six nodal values: c_a = j_a and
// c_ab = 2 j_ab - (j_a + j_b) / 2. `node` and `weight` take the entries; the return value is their number.
inline int bernstein(int B, int node[3], double weight[3])
{
  if (B < 3) {
    node[0] = B;
    weight[0] = 1.0;
    return 1;
  }
  node[0] = FACET_EDGES[B - 3][0];
  node[1] = FACET_EDGES[B - 3][1];
  node[2] = B;
  weight[0] = weight[1] = -0.5;
  weight[2] = 2.0;
  return 3;
}

}  // namespace ladruno_limit

#endif
