# Limit analysis: the P0 interface (WP-237a)

**Status:** **frozen at `03f59c1a4`** (2026-11-19, after the pre-freeze round), with **amendment 1** (section 19.1),
**amendment 2** (section 19.2), **amendment 3** (section 19.3), **amendment 4** (section 19.4), **amendment 5** (section 19.5), **amendment 6** (section 19.6)
and **amendment 7** (section 19.7) recorded after it. A change after the freeze is an amendment logged in section 19,
never a silent edit; an amendment supersedes the passages it names by section. Section 18 separates accepted owner
decisions from orchestrator P0 rulings.

**Who reads it.** The Python reference author, the independent checker author, the external reference
author and later the C++ author. Each implements from this file and `tests/limit_cases.txt`, without
reading the other side's code. `tests/test_limit_contract.py` holds the schema validators and the
convention checks, and `evaluate_case`, the executable meaning of the case lines (section 17.9). It contains
no assembler and no checker. `Ladruno_files/testbed/limit_analysis/certificate_demo.py` contains both, for a
demonstration only (section 18.3): **the 237b, 237c, 237e and 237f authors do not read it.**

**Scope of version 0.** Associated perfect plasticity on straight tetrahedra; von Mises and
Drucker-Prager; second-order cones only; bonded rigid footings; one-shot solves on one mesh. Footing cases
use `z` upward. The file format does not presuppose the C++ engine or the final `.la.h5` layout.

---

## 1. Notation

| Symbol | Meaning |
|---|---|
| `E`, `N`, `n_f` | numbers of tetrahedra, mesh nodes, footings |
| `e`, `i` | element index; local vertex `i` in 0..3 |
| `sigma_ei` | stress at vertex `i` of element `e`, Voigt, 6 components |
| `d_ei` | strain rate at vertex `i` of element `e`, Voigt, 6 components |
| `v_a` | velocity of mesh node `a` |
| `V_f = (u_f, w_f)` | rigid velocity of footing `f`: translation, then angular velocity |
| `R_f = (F_f, M_f)` | resultant applied by footing `f` on the soil: force, then moment about `x_ref` |
| `k`, `alpha` | strength data of a region (section 4) |
| `b0`, `b1` | fixed and reference body force per unit volume |
| `t0`, `t1` | fixed and reference traction |
| `F0`, `F1` | fixed and reference footing resultants |
| `lambda` | load multiplier |
| `J2`, `I1` | `0.5 s:s`, `tr(sigma)` with `s` the deviator |
| `theta`, `e` | `tr(D)` and the deviator of the strain-rate tensor `D` |

All indices are 0-based. Arrays are row-major.

## 2. Conventions

| Item | Decision |
|---|---|
| Units | Any consistent set; nothing converts. `units` strings are labels. |
| Sign | **Tension positive.** Compression is negative stress. Dilation is positive `theta`. |
| Voigt order | `[xx, yy, zz, xy, yz, zx]` for stress and strain rate. |
| Shear | Stress carries tensor shear. Strain rate carries **engineering** shear, `d_xy = 2 D_xy`. So `sigma^T d = sigma : D`. |
| Normal | Facet normals are unit and **outward from the element** that owns the facet. |
| Traction | `t = sigma n`, the force per area on the body across its boundary with outward normal `n`. |
| Body force | `b` is a force per unit volume acting on the soil, signed. A unit weight `gamma` acting along `-y` is `(0, -gamma, 0)`. No axis is privileged. |
| Footing resultant | `R_f` is the action **of the footing on the soil**: `F = int t dA`, `M = int (x - x_ref) x t dA`, with `t = sigma n` and `n` outward from the soil. A downward bearing load on a top surface has a negative vertical force. |
| Resultant order | `[Fx, Fy, Fz, Mx, My, Mz]`, conjugate to `[ux, uy, uz, rx, ry, rz]`, with power `R^T V`. |
| Plane strain | Not a separate mode. It is a 3D slab with `symmetry` faces (section 16.4). |

### 2.1 The operator `N(n)`

For a vector `n`,

```text
N(n) = [ n1  0   0   n2  0   n3 ]
       [ 0   n2  0   n1  n3  0  ]
       [ 0   0   n3  0   n2  n1 ]
```

It gives all three maps used here:

- traction: `t = N(n) sigma`;
- divergence of `sigma(x) = sum_i L_i(x) sigma_i`: `div sigma = sum_i N(grad L_i) sigma_i`;
- strain rate of `v(x) = sum_a N_a(x) v_a`: `d = sum_a N(grad N_a)^T v_a`.

## 3. Mesh

### 3.1 Node order

A `tet10` row lists four vertices, then six mid-edge nodes:

| Local node | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---|---|---|---|---|---|---|---|---|---|
| Position | v0 | v1 | v2 | v3 | (0,1) | (1,2) | (2,0) | (0,3) | (1,3) | (2,3) |

A `tet4` is the first four entries. This is the VTK quadratic-tetrahedron order, and it is **not** the
gmsh order. A bridge must permute, and should do so by matching physical coordinates.

**Orientation.** `det[x1-x0, x2-x0, x3-x0] > 0` for every element. A negative element is refused, not
reordered.

**Straightness.** Every mid-edge node lies at its chord midpoint within `TOL_GEOM_STRAIGHT * h_e`, where
`h_e` is the longest edge of the element. The file's mid-edge coordinates are **only checked**. Every
operator uses the four vertex coordinates, so geometry is exactly affine.

### 3.2 Facet order

Local facet `f` is opposite vertex `f`. The order makes the right-hand normal point outward.

| Facet | Vertices | All six P2 nodes: vertices, then edges (a,b), (b,c), (c,a) |
|---|---|---|
| 0 | 1, 2, 3 | 1, 2, 3, 5, 9, 8 |
| 1 | 0, 3, 2 | 0, 3, 2, 7, 9, 6 |
| 2 | 0, 1, 3 | 0, 1, 3, 4, 8, 7 |
| 3 | 0, 2, 1 | 0, 2, 1, 6, 5, 4 |

`n = (xb - xa) x (xc - xa) / (2 A)`, with `A` the facet area.

### 3.3 Geometry formulas

With `J = [x1-x0, x2-x0, x3-x0]` (columns): `V = det J / 6`; rows 0..2 of `inv(J)` are `grad L_1..3`;
`grad L_0 = -sum`. Equivalently `grad L_i = -(A_i / (3 V)) n_i`, with `A_i`, `n_i` of the facet opposite
vertex `i`. A checker may use this second route.
*Amendment 6.* The rounding constants of 19.6 are derived for the second route, computed from edge vectors; a checker
uses it. An element whose volume, facet areas, facet normals or `h_e^3` are not finite, or whose computed normal is not
of unit length within `TOL_GEOM_NORMAL`, is degenerate (`element_degenerate`, 19.6.4).

P2 shape functions: `N_i = L_i (2 L_i - 1)`; `N_ab = 4 L_a L_b`.

At vertex `m` (`L_m = 1`, others 0):

```text
grad N_m = 3 grad L_m
grad N_i = - grad L_i                (i != m)
grad N_ab = 4 grad L_b  if a = m;   4 grad L_a  if b = m;   0 otherwise
```

### 3.4 Canonical facet lists

- An **exterior** facet belongs to one element. `facets` lists every exterior facet once as
  `(element, local_facet)`, sorted lexicographically.
- An **interior** facet belongs to two elements. Its key is `(e-, f-)`, the entry with the smaller
  element index, and the list is sorted by that key. Its normal is the outward normal of `e-`. Its
  vertex order is that of `e-`'s facet.
- The mesh must be conforming: shared edges share their mid-edge node and no facet has three owners.
- *Amendment 6.* The two owners of an interior facet lie on opposite sides of it: read in the order of 3.2, its vertices
  in `e+` are an odd permutation of those in `e-`. A fold is `mesh_nonconforming` (19.6.4).
- *Amendment 7.* Every node is either a vertex or the mid-edge node of exactly one edge (19.7). The first rule that finds a
  breach names it: `orphan_node` for a node of no element, `tet_index` for a node twice in one element, `element_curved` for a
  mid-edge node away from the middle, and `mesh_nonconforming` for the rest. A row of `facets` is compared as a pair, not as the
  number `4 element + local_facet`.
- *Amendment 7.* These rules compare node numbers, never positions. Elements that touch without sharing nodes are separate
  there: a doubled node, or a vertex that lies on an edge or a facet of its neighbour, also at the midpoint, because 3.5 gives
  the long edge a mid-edge node of its own. Their facets have one owner, count as exterior and must be listed. No rule can tell
  this from a real gap, so who writes the mesh answers for it, and a certificate is true for the stated problem only.

### 3.5 Structured Kuhn mesh

Cases use this generator so all implementations build identical meshes.

- Box `[x0, x1]`, cell counts `(nx, ny, nz)`. Vertex `(i, j, k)` has id `i + (nx+1)(j + (ny+1) k)`.
- Cell `(i, j, k)` has six tetrahedra, one per axis permutation in lexicographic order
  `(0,1,2), (0,2,1), (1,0,2), (1,2,0), (2,0,1), (2,1,0)`. A tetrahedron walks from the cell's minimum
  corner, adding one unit along each axis of the permutation. If its determinant is negative, swap
  local vertices 2 and 3.
- Element id: `6 * cell_id + permutation_index`, `cell_id = i + nx (j + ny k)`.
- Mid-edge node ids start after the vertices, in lexicographic order of the sorted vertex pair. The
  same rule turns a `mesh_file` tet4 mesh into tet10.
- Doubling every count refines every tetrahedron, because the planes `x_i = c` and `x_i - x_j = c` of
  the coarse mesh remain planes of the fine mesh. Doubling only some counts is **not** nested.

### 3.6 Uniform refinement of a tet4 mesh

`refine r` applies this rule `r` times. Edge midpoints are new vertices, numbered after the old ones in
lexicographic order of the sorted vertex pair. With `mab` the midpoint of local edge `(a, b)`, tetrahedron `e`
yields children `8 e + 0..7`:

```text
(v0, m01, m02, m03)   (m01, v1, m12, m13)   (m02, m12, v2, m23)   (m03, m13, m23, v3)
(m01, m02, m03, m13)  (m01, m02, m12, m13)  (m02, m03, m13, m23)  (m02, m12, m13, m23)
```

If a child's determinant is negative, swap its local vertices 2 and 3. Each child has volume `V/8`. Every facet
splits into four, so conformity is kept, and the fine mesh is nested in the coarse one.

## 4. Strength

### 4.1 Data

A region carries `criterion`, `k`, and, for Drucker-Prager, `alpha`.

| Criterion | Yield function, tension positive | Admissible data |
|---|---|---|
| `von_mises` | `sqrt(J2) - k <= 0` | `k > 0`; `alpha` absent and taken as 0 |
| `drucker_prager` | `sqrt(J2) + alpha I1 - k <= 0` | `0 < alpha < 1/sqrt(3)`, `k >= 0` |

`k` is the strength in pure shear. For von Mises, `k = sigma_y / sqrt(3)`. `tresca` and `mohr_coulomb`
are reserved for P5 and are refused in version 0. **In 3D, Drucker-Prager is not Mohr-Coulomb.**

### 4.2 Cone form

Define

```text
Q = [ 1/sqrt2  -1/sqrt2   0        0       0       0     ]
    [-1/sqrt6  -1/sqrt6   2/sqrt6  0       0       0     ]
    [ 0         0         0        sqrt2   0       0     ]
    [ 0         0         0        0       sqrt2   0     ]
    [ 0         0         0        0       0       sqrt2 ]

one = [1, 1, 1, 0, 0, 0]^T
```

`|Q sigma|^2 = 2 J2` and `Q one = 0`. The stress is admissible exactly when

```text
( sqrt2 (k - alpha one^T sigma),  Q sigma ) in SOC6,     SOC6 = { (t, w in R^5) : t >= |w| }.
```

### 4.3 Support function

`pi(d) = sup { sigma^T d : sigma admissible }`, with `theta = one^T d` and `|e|` the Frobenius norm of
the deviator of `D`, `|e|^2 = |e_diag|^2 + (d_xy^2 + d_yz^2 + d_zx^2)/2`.

| Case | Domain | Value |
|---|---|---|
| `alpha = 0` | `theta = 0` | `sqrt2 k |e|` |
| `alpha > 0` | `theta >= 3 sqrt2 alpha |e|` | `k theta / (3 alpha)` |
| outside the domain | | `+infinity` |

Conic form, used by every Upper formulation:

```text
d = sqrt2 alpha r one + Q^T z,   (r, z) in SOC6,   pi(d) = min sqrt2 k r.
```

With `alpha = 0`, the minimum is at `r = |z|`. With `alpha > 0`, `r = theta / (3 sqrt2 alpha)` is forced.

### 4.4 Plane-strain sections (derived)

Take `R = sqrt(((sxx - syy)/2)^2 + sxy^2)`, `m = (sxx + syy)/2`, `delta = szz - m`, no out-of-plane
shear. Then `J2 = R^2 + delta^2/3` and `I1 = 3 m + delta`. Minimising over `delta` gives the section

```text
R sqrt(1 - 3 alpha^2) + 3 alpha m <= k.
```

So von Mises gives Tresca with `cu = k`. Drucker-Prager gives Mohr-Coulomb `R + m sin(phi) <= c cos(phi)`
exactly when

```text
alpha = tan(phi) / sqrt(9 + 12 tan^2 phi),     k = 3 c / sqrt(9 + 12 tan^2 phi).
```

This match holds only for plane strain with associated flow.

## 5. Loads and boundary

**Load form.** Every load is `fixed + lambda * reference`: `b0 + lambda b1` per region; `t0 + lambda t1`
per traction facet; `F0 + lambda F1` per footing. Traction varies linearly on a facet and is stored at
its three vertices. Body force is constant in a region. A region's strength is constant.

**Gravity** is `b0 = gamma g_hat`, per unit volume. A gravity multiplier uses `b1` instead.

| Kind | Lower, at each facet vertex | Upper, at all six facet nodes of the element |
|---|---|---|
| `free` | `N(n) sigma = 0` | none |
| `traction` | `N(n) sigma = t0 + lambda t1` | none; adds work |
| `fixed` | none | `v = 0` |
| `symmetry` | `T1^T N(n_S) sigma = T2^T N(n_S) sigma = 0` | `n_S^T v = 0` |
| `footing` | enters the resultant (section 6) | rigid map (section 6) |
| `interface` | reserved, refused in version 0 | reserved |

**Tangent basis.** `m` is the index of the smallest `|n_m|`, the first if tied. `T1 = (e_m x n)/|e_m x n|`
and `T2 = n x T1`. *Amendment 7:* `n` is the double that the formula of `n_S` below gives for the facet's own `a, b, c`; an
interior facet takes them from `e-`. Where two components tie, rounding picks `m`, so another formula can turn the basis.

**Symmetry sets** must be planar. All their facets share one normal, and every vertex of them one plane, within
`TOL_GEOM_PLANE`. The set's normal is the normal of its first facet in `facets` order.

**Symmetry rows use the declared set normal (amendment 1, item 3).** In both bounds every symmetry row of set `S` uses
`n_S`, the set normal above, never the facet's own computed normal: Lower rows `T1^T N(n_S) sigma` and `T2^T N(n_S) sigma`,
with `T1`, `T2` the tangent basis of `n_S`; Upper rows `n_S^T v`. The program (15.4) and the certificate projections
(17.3, 17.4) use the same rows. Facet normals of a planar set differ from `n_S` only by rounding, so this fixes one row
per node or vertex and makes independent assemblies produce identical rows.

*Amendment 2, m6: the formula of `n_S`, exactly.* Take the first row `(e, f)` of `facets` whose `facet_set` is `S`, and
its vertices `a, b, c` in the order of section 3.2. In IEEE double, `u = x_b - x_a`, `w = x_c - x_a`,
`q = (u_y w_z - u_z w_y, u_z w_x - u_x w_z, u_x w_y - u_y w_x)` and `n_S = q / sqrt(q_x q_x + q_y q_y + q_z q_z)`, the sum
taken left to right and each component divided by the same root. On an axis-aligned set this is a unit axis vector
exactly. `T1`, `T2` follow from `n_S` by the tangent-basis rule above. `symmetry_set_normal` in the contract test is the
executable form; its rows and the demonstration's rows call it, and a test checks it bit for bit on a tilted plane.

**Corners.** Conditions apply per facet in the Lower problem and accumulate per node in the Upper problem.

## 6. Rigid footings

A footing has a reference point `x_ref`, one or more `footing` boundary sets, and an `interface_law`.
Version 0 admits `bonded`. `no_tension` and `coulomb` are reserved and refused.

- **Lower.** No extra traction variable. With facet vertices `a` and area `A`,

  ```text
  F = sum_facets sum_a (A/3) t_a
  M = sum_facets sum_a sum_b A w_ab (x_a - x_ref) x t_b,   w_ab = 1/6 if a = b, else 1/12
  ```

  with `t_a = N(n) sigma_(e,a)`. Both are exact for linear traction on a flat facet.
- **Upper.** Every node of a footing facet follows `v_a = u + w x (x_a - x_ref)` exactly. P2 contains the
  linear rigid field, so the whole facet moves rigidly. *Amendment 7:* at a mid-edge node the arm `x_a - x_ref` is the mean
  of the two vertex arms, computed in that order, as in 19.6.2.
- **Power.** `int t . v dA = F . u + M . w = R^T V`.
- **Restrained components.** A query may list components as restrained. Then `V_c = 0`, and `R_c` is an
  unconstrained reaction. A symmetric half model needs this: the half footing of a strip with `z` upward and
  thickness along `y` restrains `ux` and `ry`.
- **Lever arm (amendment 6, 19.6.1).** For every footing, the largest distance from `x_ref` to a node of the mesh is at
  most `TOL_LENGTH_RATIO * L_ref`; otherwise `footing_x_ref`.

## 7. Queries

Let `K` be the convex set of resultants, on the unrestrained components, that the soil can carry with the
fixed loads `b0`, `t0` applied. All forms take `restrained`, a list of `[footing, component]`.

| Form | Data | Solves | `value` |
|---|---|---|---|
| `ray` | `F0`, `F1`, shape `(n_f, 6)` | maximise `lambda` with `R = F0 + lambda F1` | `lambda` |
| `fixed_components` | `fixed: [[f, c, value], ...]`, `direction` `(n_f, 6)` | a ray with `F0` = the fixed values, `F1` = `direction` | `lambda` |
| `support` | `direction` `d`, `(n_f, 6)` | maximise `d^T R`, with `b1` and `t1` all zero | `d^T R` |

Rules:

- `F0`, `F1` and `direction` are exactly zero on restrained components. *Amendment 7:* so a restrained component may appear
  in `fixed` only with the value 0, and it adds no row.
- For `fixed_components`, `direction` is zero on fixed components. It is the `F1` of a ray, so the next rule holds for it
  (*amendment 7*: this line asked for a non-zero `direction` even when `t1` or `b1` carries the reference load).
- A `ray` must have a non-zero reference load somewhere in `F1`, `t1` or `b1`. *Amendment 7:* `b1` counts only in a region
  that has elements; the same holds where a `support` query asks for a zero `b1`.
- A `support` query needs `n_f >= 1` and a non-zero `d`.
- `d` has velocity units: translation, then angular velocity.
- Problem `length_scale` `ell > 0` defines the reported coordinates `R_hat = (F, M/ell)` and
  `d_hat = (d_u, ell d_w)`, so `d^T R = d_hat^T R_hat`.
  *Amendment 6:* `ell` lies within a factor `TOL_LENGTH_RATIO` of `L_ref`; otherwise `length_scale` (19.6.1).

**Meaning.** Let `lambda_max = sup { lambda : F0 + lambda F1 is carried }`. A Lower solution gives
`lambda_L <= lambda_max`; an Upper solution gives `lambda_max <= lambda_U`. For `support`, a Lower
solution gives a point `R_L` in `K`, and an Upper solution gives a half-space `{ d^T R <= U }` containing
`K`. So `conv(lower points) subset K subset intersection(upper half-spaces)`. A negative `lambda_L` means
the fixed loads are not shown safe.
*Amendment 6:* a **certified** Upper number says this up to its floor and for stresses whose mean part is at most
`TOL_STRESS_CAP` times the `reference_stress` of its certificate; beyond that its floor grows in proportion (19.6.2).
A **certified** Lower number says it up to its floor and against mechanisms whose speed ratio is at most
`TOL_SPEED_CAP`; beyond that its floor grows in proportion too (19.6.3).

## 8. Formulations are named and versioned

A **problem** states physics only. A **formulation id** states the discretisation. It is carried by every
result, program, certificate and feasibility record, and is not part of the problem hash. Case semantics
never change when a formulation is added. A new formulation gets a new id and new `formulation` lines in
a case, and old ids keep their meaning.

| Id | Bound | Version 0 status |
|---|---|---|
| `lower.p1d-vertex.v0` | Lower | admitted; section 9 |
| `upper.p2d-jump-bernstein.v0` | Upper | admitted; **the P0 Upper formulation**; section 12 |
| `upper.p2c-vertex.v0` | Upper | admitted as the **control**; section 10. It is not proven for 3D isochoric flow |

A case's `formulation` lines say which formulations its assertions and gates bind. A `control` line records
a formulation for comparison and binds nothing. Any other id is refused with `formulation_not_admitted`
(*amendment 7*: a format validator writes `formulation_unknown` when the id does not start with the bound's name).

## 9. Lower problem, `lower.p1d-vertex.v0`

Unknowns: `sigma_ei`, linear and discontinuous per element; `lambda` for ray forms.

```text
maximise   lambda                      (ray, fixed_components)
           d^T R(sigma)                (support)
subject to
  sum_i N(grad L_i) sigma_ei + b0_e + lambda b1_e = 0                each element
  N(n) (sigma_(e-,a) - sigma_(e+,a)) = 0                             each interior facet, 3 vertices
  boundary rows of section 5                                         each exterior facet, 3 vertices
  R_fc(sigma) = F0_fc + lambda F1_fc                                 each unrestrained component
  ( sqrt2 (k_e - alpha_e one^T sigma_ei), Q sigma_ei ) in SOC6       each element, 4 vertices
```

## 10. Upper control, `upper.p2c-vertex.v0`

This continuous P2 problem is kept as a control. On the committed unstructured meshes with fixed walls its
isochoric space does not let the footing move (section 11). Unknowns: continuous P2 `v_a`; `V_f`;
`(r_ei, z_ei)`.

```text
minimise   D - W0
D  = sum_e sum_i (V_e / 4) sqrt2 k_e r_ei
subject to
  B_ei v = sqrt2 alpha_e r_ei one + Q^T z_ei,  (r_ei, z_ei) in SOC6   each element, 4 vertices
  boundary and footing rows of sections 5, 6
  V_fc = 0                                                            restrained components
  W1 = 1                                                              ray forms
  V_fc = d_fc                                                         support, unrestrained components
```

`B_ei v = sum_a N(grad N_a(x_i))^T v_a`, with the gradients of section 3.3.

Work rates, for a form with reference loads:

```text
W0 = sum_e b0_e . int v dV + sum_facets int t0 . v dA + F0^T V      (F0 term absent for support)
W1 = sum_e b1_e . int v dV + sum_facets int t1 . v dA + F1^T V
```

Exact integrals on straight elements:

- `int N dV` is `-V/20` at each vertex node and `V/5` at each edge node.
- `int L_i N_j dA`, with `L_i` the traction basis at facet vertex `i`:

| P2 node `j` on the facet | Value |
|---|---|
| vertex `i` | `A/30` |
| another vertex | `-A/60` |
| edge touching vertex `i` | `2A/15` |
| the opposite edge | `A/15` |

## 11. True-3D Upper gate

Thin-slab success does not show that an Upper formulation works in 3D, and **feasibility alone never passes
this gate.** Each `upper_gate_3d` case runs one of `phi = 0, 10, 20, 30` degrees with one wall type. That is
eight cases.

**Boxes.** A bonded unit-square footing conforms on `z = 0` at `[-0.5, 0.5]^2`. Walls and base are all `fixed` or
all `symmetry` (rollers). Each angle has its own box, sized so that the plane-strain Prandtl extent of a footing of
half-width `b = 0.5` (section 16.4), **taken as a length scale**, fits inside it:

| `phi` | Extent from the centreline, depth | Box | Meshes `a`, `b`, `c`, `d` (tets) | Mesh 5 |
|---|---|---|---|---|
| 0 | 1.50, 0.71 | `[-2, 2]^2 x [-2, 0]` | `upper3d_{a,b,c,d}`: 243, 463, 949, 2,840 | 22,720 |
| 10 | 2.07, 1.03 | `[-2.5, 2.5]^2 x [-2, 0]` | `upper3d_phi10_{a,b,c,d}`: 276, 390, 976, 2,608 | 20,864 |
| 20 | 3.03, 1.54 | `[-3.5, 3.5]^2 x [-2, 0]` | `upper3d_phi20_{a,b,c,d}`: 291, 429, 951, 2,567 | 20,536 |
| 30 | 4.79, 2.48 | `[-5, 5]^2 x [-3, 0]` | `upper3d_phi30_{a,b,c,d}`: 323, 494, 1,053, 2,850 | 22,800 |

The mechanism of a square footing in 3D is expected to be smaller than the plane-strain one, so the rule is a
conservative sizing, not a claim about the 3D mechanism. The gate does **not** intend wall-confined flow. Mesh
indices are, per case: `a, b, c, d`, then `a` refined once (mesh 4) and `d` refined once (mesh 5). The first four are
independent non-structured sizes; the refined meshes form the nested pairs `(0, 4)` and `(3, 5)`. Section 15.2 lists
the files and their digests. Mesh 4 refines mesh 0, so it is coarser than mesh 3 (for `phi = 0`, 1,944 tets against
2,840). Since amendment 3 (section 19.3) the P0 gate uses meshes 0 to 4 and the pair `(0, 4)` only; mesh 5 and the pair
`(3, 5)` stay listed as evidence for P4 and for ADR kill criterion K1.

### 11.1 Kinematic test: rank and residual

Let `E` be the equality rows of the formulation: supports, rollers, rigid footing, isochory at `alpha = 0`
vertices, and zero normal jump on every Bernstein coefficient where `tau = 0`. Let `A` be the set of `(v, V)`
satisfying the boundary and footing rows and the query normalisation.

- **Rank, reported only.** `rank` counts singular values of `E` above `TOL_RANK * sigma_max`.
  `nullity = n_unknowns - rank`. `footing_modes` is the rank of the kernel restricted to `V`. A dense factorisation
  may be skipped when too large; then the three are `null`. Nullity does not enter the verdict: the broken space has a
  large nullity on every mesh, and every `alpha > 0` space has no isochory rows.
- **No footing (amendment 1, item 10).** When the problem has no footing (`n_f = 0`) there is no `V`, so `footing_modes`
  is `null` whether or not `rank` is computed, and the `footing_modes` condition of `formulation_feasible` does not
  apply. A number in its place is refused (`feasibility_rank`). With `n_f >= 1`, `rank`, `nullity` and `footing_modes`
  are computed together or are all `null`.
- **Residual.** With `c_ei` the flow violation at element vertices, `c_FB` the jump violation on Bernstein
  coefficients, `w_ei = V_e / 4` and `w_FB = A_F / (6 h_F)`, `h_F` the longest edge of the facet:

```text
c_ei = |theta|                                  alpha = 0
c_ei = max(0, 3 sqrt2 alpha |e| - theta)        alpha > 0
c_FB = max(0, tau |c_t| - n . c_B)              tau > 0;   |n . c_B| when tau = 0

rho(v, V) = sqrt( sum w_ei c_ei^2 + sum w_FB c_FB^2 ) / sqrt( sum w_ei |D_ei|_F^2 + sum w_FB |c_B|^2 )
rho_feas  = min_A sqrt( sum w_ei c_ei^2 + sum w_FB c_FB^2 ) / min_A sqrt( sum w_ei |D_ei|_F^2 + sum w_FB |c_B|^2 )
```

For the control the facet sums are absent. With every `alpha = 0` both minima are sparse linear least-squares
problems, so `rho_feas` does not depend on a conic solver. With `alpha > 0` the minimisation is conic and no method is
fixed, so `rho_feas` is the witness's own `rho`.

- **Witness.** A result document (section 15.3) of the formulation holding a field `(v, V)` in `A`. A certified Upper
  of the same problem is a witness. The **checker**, not the producer, recomputes `rho` at the witness from the problem
  file with its own operators, and writes the record of section 15.5 with the witness's `result_sha256`.
- **Witness field (amendment 1, item 10).** `rho` is evaluated at the **certified projected field** of the witness: the
  field that the checker's section 17.4 procedure produces from the witness result, after the affine projection of step
  2 and, when a repair is made, the blend of step 4. When that procedure certifies the witness it is the field `x_c` of
  section 17.5. The raw arrays of the result document are **not** the witness field: they satisfy the equality rows only
  to solver accuracy. The projection uses the scales and literal zeros of section 17.1, so the field and its residual
  are reproducible from the problem and result documents alone.
- **Witness limits (amendment 2, m2).** The witness counts only as the field it was offered as: its step-2 projection
  move (17.1) is at most `TOL_PROJECTION_MOVE`, and for a ray or fixed-components query its reference work satisfies
  the threshold of 17.4 step 5, `W1 >= TOL_WORK_MIN * W_scale`, evaluated on the witness field. The record carries
  both, the work as `W1 / W_scale` (15.5); `formulation_feasible` needs both. A witness that declares an apex face `Z`
  (19.2.1) is projected with the augmented rows of 19.2.1 item 4, as its certificate would be (amendment 2 review).
- **The witness lies in `A` (amendment 6, 19.6.5).** The equality rows of `A` hold on the witness field with
  `omega_eq <= tau_eq`, reported as `witness_omega_eq` (15.5), its literal zeros are exact, and it meets rules 2 and 3
  of 19.6.1. Otherwise there is no witness.
- **The witness bounds the load (amendment 6, 19.6.5).** The defect of 19.6.2, evaluated on the witness field and
  reported as `witness_rho_defect`, is at most `TOL_FLOOR_MAX`. Otherwise there is no witness.

| `status` | Condition |
|---|---|
| `formulation_feasible` | `rho_feas <= TOL_FEAS_OK`; the witness has `rho <= TOL_FEAS_OK` and `witness_rho_defect <= TOL_FLOOR_MAX`; `footing_modes`, where computed and `n_f >= 1`, is at least 1 |
| `formulation_infeasible` | every `alpha = 0`, and `rho_feas >= TOL_FEAS_LOCKED`. Never claimed for `alpha > 0` |
| `inconclusive` | anything else |

A failure is a **formulation result**, recorded with its numbers per mesh, wall and angle. It may not be hidden
by relaxing a tolerance, by reading `AlmostSolved` as success, or by quoting a conic value whose flow rule is
violated. `formulation_infeasible` says this space yields no Upper bound on that mesh. It says nothing against
the mechanics. Only a record from a real checker can satisfy a gate (`gate_admissible`).

### 11.2 Quality test

For each case and the binding Upper formulation, all of these must hold, using **certified** values only:

1. `kinematic_status` is `formulation_feasible` on meshes 0 to 4;
2. a certified Upper exists on meshes 0 to 4;
3. a certified bracket (certified Lower and certified Upper) exists on meshes 0 to 4;
4. `U_fine <= U_coarse + TOL_MONOTONE |U_coarse|` along the nested pair `(0, 4)`;
5. `L_fine >= L_coarse - TOL_MONOTONE |L_coarse|` along the nested pair `(0, 4)`.

*Amendment 3 (section 19.3, owner decision OD5).* This list replaces the frozen one. The frozen list asked for a certified
Upper on every listed mesh (ADR 10.1, "a certified Upper at every size"), a certified bracket on mesh 5, a mesh-5 gap of
at most `MAX_GAP_3D_VM` for `phi = 0` or `MAX_GAP_3D_DP` otherwise, and monotonicity along both nested pairs. Mesh 5 now
gates nothing in P0, and the pair `(3, 5)` is not checked. That includes the kinematic test: the frozen item 1 covered
every listed mesh, and the case lines now name meshes 0 to 4 (`gate kinematic_status formulation_feasible mesh i`).

The gap on every mesh, mesh 5 included, is recorded (`record gap mesh i`) and gates nothing: it is the gap trend the
ADR asks for. `MAX_GAP_3D_VM` and `MAX_GAP_3D_DP` keep their values as **P4 exit targets** for adaptive true-3D
(section 17.8), not as P0 gates. Section 13 proves the monotonicity for these formulations. A violation therefore signals
a defect or an unconverged candidate, and is never averaged away.

The limits were set late (section 18.3) and the owner accepted them on 2026-11-19 (OD1). They are closed from this
revision: a limit does not move and no gate mesh changes. A miss is a real P0 failure, recorded.
**That closure did not hold for the true-3D gate.** Later on 2026-11-19, after mesh-4 and mesh-5 results had been seen,
the owner moved it (OD5, section 19.3): mesh 5 left the P0 gate, and the two 3D limits became P4 exit targets with
unchanged values. The reason was checker capacity and solve cost on mesh 5 (section 18.3). `MAX_GAP_STRIP`,
`MAX_GAP_PRANDTL` and their gate meshes are unchanged and still closed.
**One gate mesh has moved since.** Two nodes of `upper3d_phi10_d`, mesh 3 of the `phi = 10` cases, were shifted by 9.3e-7 (OD6, section 19.4.1).

**Refusals on gate meshes (amendment 1, item 8; amendment 2, m3).** Where the checker writes a capacity or conditioning
refusal (section 15.8) instead of a certificate, and no gate-admissible certificate exists for that mesh and
formulation, every item resting on them fails with cause `refused` (as 15.8 and 17.9 state). The gates are **not** weakened: no mesh, limit, tolerance or gate line moves, a refusal never counts as a pass,
and under OD2 it is not a missing certificate (section 11.3). That sentence describes the refusal rule of amendment 1
and still holds for it. The 3D gate lines were later moved by an owner decision, not by a refusal (amendment 3, OD5). The statement of the checker's capacity on mesh 5 is evidence,
not a rule; amendment 2 moved it to section 18.3, where it is tied to ADR kill criterion K1.

### 11.3 Verdicts

The verdict is per case, so **per angle and wall type**, as `evaluate_case` returns it, and `evaluate_program` reads the
verdicts for P0. By owner decision OD2, after the box correction above:

- at `phi = 30` degrees, **only two kinds of failure withhold the 3D Drucker-Prager claim at 30 degrees** instead of
  blocking P0: the gate `gap_le MAX_GAP_3D_DP`, and a missing certificate, meaning a `certified_upper`,
  `certified_bracket`, assertion or monotonicity item that fails because no gate-admissible certificate exists on its
  mesh. The case is then recorded with `claim_withheld`, by angle and wall type;
- at **any** angle, a failed `upper_nonincrease` or `lower_nondecrease` between two certified values, a failed or
  missing `kinematic_status`, or an invalid record keeps P0 open, and any contradiction (certified Lower above certified
  Upper beyond the floors) stops the program;
- at **any** angle, an item whose certificate was replaced by a **capacity or conditioning refusal** (section 15.8)
  keeps P0 open. A refusal is **not** a missing certificate under OD2: it says that the checker could not prove the
  bound, not that no candidate was offered (amendment 1, item 7; R12, confirmed by the owner on 2026-11-19 as OD4);
- **"missing" means that no result document was offered** for that mesh and formulation (amendment 1, fix round B1).
  Three other absences keep P0 open at any angle and are never withheld: `unchecked`, a result document with neither a
  certificate nor a refusal; `unproved`, a gate certificate without a valid method report (15.9); and `ill_conditioned`,
  an estimate whose reasons include `equality_ill_conditioned`. An ordinary estimate keeps the cause `estimate`;
  *Amendment 6 (item L):* a result is answered only by a valid certificate or a valid refusal **of a gate checker**, and
  one unanswered result among those offered for a mesh and formulation gives `unchecked` ahead of `estimate`: P0 stays
  open until every offered result has its answer, whatever an earlier rung ended as;
- at **any** angle, a pair that is `not_comparable` (17.9) fails its item, keeps P0 open and is never withheld. The
  verdict lists it with both values and floors: nobody can tell from such a pair whether the two bounds contradict each
  other *(correction of amendment 6, 19.6.6)*;
- a miss at `phi = 0, 10, 20` degrees is a P0 failure that keeps P0 open (ADR 18.3), and no candidate passing
  triggers K2;
- a failure of an exact formulation case (`exact_on_mesh`, `exact_lower_on_mesh`) or of the thin-slab strip still
  stops P0.

`_withholdable` and `evaluate_program` in the contract test are the executable form.

*Amendment 3 (section 19.3).* No P0 gate line is `gap_le MAX_GAP_3D_DP` any more, so the first kind of withholdable
failure above has nothing to act on in P0. The rule and its code stay; a missing certificate at 30 degrees is still
withheld. A contradiction found on mesh 5 still stops the program: the `record gap` lines recompute the bracket there.

## 12. P0 Upper formulation, `upper.p2d-jump-bernstein.v0`

Unknowns: an independent P2 velocity `v_(e,a)` on each element (10 nodes, 30 values); `V_f`; `(r_ei, z_ei)` as in
section 10; `(rho_FB, y_FB)` on every interior facet `F` and Bernstein coefficient `B`.

### 12.1 The jump

On an interior facet use the order of `e-` (section 3.4). `n` is the outward normal of `e-`, so it points into
`e+`. The jump is `j = v+ - v-`; `j . n > 0` is opening. Its six nodal values, in facet-node order, are `j_a` at
vertices and `j_ab` at edge midpoints. **A P2 jump is quadratic**, so conditions at facet vertices or nodes do not
cover the facet. Its Bernstein coefficients are

```text
c_a = j_a,      c_ab = 2 j_ab - (j_a + j_b) / 2.
```

Then `j(x) = sum_B B_B(x) c_B` with `B_B >= 0`, `sum_B B_B = 1`, `int_F B_B dA = A/6` for each of the six.

### 12.2 Jump cone and dissipation, derived

`t . j = sigma : sym(j (x) n)`, so the jump uses the same support function with `d = N(n)^T j`. For opening
`o = j . n` and slip `s = |j_t|`: `theta = o` and `|e|^2 = s^2/2 + 2 o^2/3`. Section 4.3 then gives:

```text
root = sqrt(1 - 12 alpha^2),   tau = 3 alpha / root,   k_J = k / root,   requires alpha < 1/sqrt(12)

domain:        o >= tau s
pi_J(j, n) =   k s                  when alpha = 0 and o = 0
               k o / (3 alpha)      when alpha > 0
```

For `alpha > 1/sqrt(12)`, the only admissible jump is zero; at equality a pure opening is admissible too, but `tau` and `k_J` do
not exist (*amendment 7*). For both, this formulation refuses such a problem with
`formulation_not_applicable`. With the plane-strain match of section 4.4, `tau = tan(phi)` and slip with `o = s tan(phi)`
dissipates `c s`, the associated Coulomb surface. **In 3D this remains the Drucker-Prager jump condition**; it
needs no separate formulation.

### 12.3 Discrete problem

```text
minimise   D_vol + D_jump - W0
D_vol  = sum_e sum_i (V_e / 4) sqrt2 k_e r_ei
D_jump = sum_F sum_B (A_F / 6) k_J rho_FB
subject to
  B_ei v_e = sqrt2 alpha_e r_ei one + Q^T z_ei,   (r_ei, z_ei) in SOC6      each element, 4 vertices
  n . c_FB = tau rho_FB                                                     each facet, 6 coefficients
  T1 . c_FB = y1_FB,  T2 . c_FB = y2_FB,   (rho_FB, y1_FB, y2_FB) in SOC3   each facet, 6 coefficients
  boundary and footing rows, per element node                               section 15.4
  V_fc = 0 (restrained);  W1 = 1 (ray);  V_fc = d_fc (support)
```

`k_J`, `tau` come from the region of `e-`. Every admissible stress meets yield on both sides, so either side is
valid.

- **von Mises** has `tau = 0`. The normal jump is **exactly zero** on all six coefficients, which is zero across
  the facet. The tangential jump dissipates at most `sum_B (A/6) k |c_B|`, which bounds `int k |j| dA` by Jensen.
- **Boundary conditions are strong.** On `fixed`, `symmetry` and `footing` facets the element's own six facet
  nodes satisfy the section 5 and 6 rows. There are no jumps against walls or footings in version 0, which only
  shrinks the admissible set.
- Work rates are those of section 10, integrated per element and per boundary facet.

### 12.4 Why the bound holds

Summing integration by parts over elements, with `n` from `e-` to `e+` and continuous traction `t = sigma n`:

```text
sum_e int_e sigma : D dV + sum_F int_F t . j dA = W0 + lambda W1 .
```

`sigma : D <= pi(D)` and `t . j <= pi_J(j, n)`. On each element Jensen gives section 13's vertex sum. On each facet
`j(x)` is a convex combination of the `c_B`, the cone is convex, so `j(x)` lies in it everywhere, and
`int_F pi_J(j) dA <= sum_B (A/6) pi_J(c_B)` because `pi_J` is convex and positively homogeneous. The check is
conservative: it can refuse a jump that is admissible, and never accepts one that is not.
*Amendment 6.* 19.6.2 repeats this identity for a stored field that satisfies the conditions only to rounding, and
charges what is left.

## 13. Conditions for each bound claim

**Definitions.** `sigma` is statically admissible if it satisfies equilibrium, traction continuity, the traction and
footing conditions, and yield everywhere. `(v, V)` is kinematically admissible if it satisfies the velocity
conditions, its strain rate lies in `dom pi` almost everywhere, and any jump lies in `dom pi_J` on the whole facet.

**Lower claim, `lambda_L <= lambda_max`, holds when:** elements are straight; `k`, `alpha`, `b` are constant per
element; tractions are linear per facet; resultants are integrated exactly; equalities hold; yield holds at four
vertices. Equilibrium and continuity then hold everywhere because every residual is a polynomial fixed by the rows
imposed, and yield holds everywhere by convexity.
*Amendment 6.* A stored field meets the equalities only to rounding. What is left is a small unbalanced load, and it
works against a mechanism in proportion to how fast the body moves. The certified claim is therefore the one of 19.6.3:
every mechanism whose speed ratio is at most `TOL_SPEED_CAP` needs a load of at least `lambda_L - floor`, and beyond
that at least `lambda_L` less a floor that grows in proportion. **The body is that of the stored doubles, and its exact
load can lie below a certified Lower by a finite amount**, because a detail at rounding level can open a mechanism that
the body one meant does not have. A block in tension between two rollers that lean apart by 4e-14 and 8e-14 carries
`sqrt3 k`, 13% less than the `2 k` of the block between parallel ones, by a mechanism whose speed ratio is 8e12. Below
what the rules of 19.6.3 can see, the certified value belongs to the body meant, and the cap in the claim is what
separates the two.

**Upper claim, `lambda_max <= lambda_U`, holds when:** elements are straight; `k`, `alpha`, `b` are constant per
element; velocity conditions hold exactly; `W1 > 0`; every vertex strain rate lies in `dom pi`; every Bernstein
coefficient of every jump lies in `dom pi_J`. Virtual work gives `W0 + lambda W1 = int sigma : D dV` plus the jump
term of section 12.4. `D(x)` is linear, so the cone holds throughout, and Jensen with `int L_i dV = V/4` gives
`int pi(D) dV <= sum_i (V/4) pi(d_i)`.
*Amendment 6.* A stored field meets the velocity and flow conditions only to rounding. What is left takes power from a
mean stress without limit, so the certified claim is the one of 19.6.2: every admissible stress whose mean part stays
below `TOL_STRESS_CAP * reference_stress` carries at most `lambda_U + floor`, and at most a floor that grows in
proportion beyond it. For a field with every condition exact both statements agree.

**Monotonicity under nested refinement** (section 3.6). Take a parent field on the fine mesh.

- **Lower.** A parent field is admissible on the children, so the fine maximum is not smaller.
- **Upper.** A parent field is admissible on the children. At child vertices `pi(d(x)) <= sum_i L_i(x) pi(d_i)`.
  Summing `V_c / 4` over child vertices reproduces `int L_i dV = V/4`, so the fine volume sum does not exceed the
  parent's. On a child facet the new Bernstein coefficients are convex combinations of the parent's, with total
  weight `A/6` per parent coefficient, so the jump sum does not grow. New interior facets carry no jump.

**Both are claims about the stated idealisation:** associated flow, perfect plasticity, the stated strength and
interface law. For non-associated real soil they are not bounds on the physical problem.

## 14. Domain claims

`domain_claim` belongs to **each certified bound**. A problem declares `domain.target`, `box` or `halfspace`.
With `halfspace` it also declares `ground` `{axis, coordinate}`, the ground plane; `truncation_sets`, the walls that
cut the half-space; `symmetry_sets`, symmetry planes of the problem itself, which must be `symmetry` sets; and
`exterior_load_free`, true when no load acts outside the mesh. A `box` has no truncation sets, no symmetry sets and
`ground` `null`.

| Value | Meaning |
|---|---|
| `box_stated` | Bound for the stated box with its exact wall conditions. The only value for target `box` |
| `unverified` | Target `halfspace`, extension not established. The bound holds for the box and is an estimate for the half-space |
| `halfspace_by_zero_extension` | The admissible field extends by zero |
| `halfspace_by_extension_elements` | Reserved. Version 0 refuses it because no extension data exists |

**Coverage, required for any half-space claim.** Every exterior facet lies on the ground plane (within
`TOL_GEOM_PLANE`), or belongs to a truncation set, or to a declared symmetry set; and no `traction` or `footing` facet
lies off the ground plane. Otherwise the claim is `unverified`. Without this rule a problem with loaded or free side
faces could claim a half-space bound because its base alone was listed.

`halfspace_by_zero_extension` is then supported only as follows.

- **Upper:** every truncation set is `fixed`. Zero velocity costs no dissipation and no work outside.
- **Lower:** every truncation set is `free`, every `b0` and `b1` is zero, and `exterior_load_free` is true.
  Then zero stress is admissible outside. With self-weight this route is closed.

Roller walls allow tangential motion and never support the Upper claim. A fixed wall supports no Lower
extension. **A bracket's claim is the domain both bounds support:** if both certificates carry
`halfspace_by_zero_extension`, the bracket does. Otherwise it is `box_stated`, and it passes no half-space gate.
In version 0 that first branch **cannot fire**: one problem hash cannot have every truncation set `fixed` (Upper) and
`free` (Lower). Every version 0 bracket is therefore `box_stated`. The rule is kept for extension elements.

## 15. Files, version 0

Every document is UTF-8 JSON, with `NaN` and `Infinity` forbidden, and a number that parses to a non-finite value
(`1e999`) refused after parsing. Unknown keys are refused. Arrays live in one NPZ named by the document's `arrays` key,
relative to the JSON file. Arrays are `<f8` or `<i8` only.
*Amendment 6 (item I).* These rules bind the checker as well as the producer: a checker refuses every document that the
validators of `tests/test_limit_contract.py` refuse, and a required key that is absent is refused like an unknown one. A
number is a JSON number; a string such as `"nan"` is not. An index is a JSON integer; `true` and `false` are not
integers.

**Names.** A case on mesh `m` has the stem `<case>.m<m>`. Its files are:

```text
<case>.m<m>.problem.json                                    and .npz
<case>.m<m>.<query>.<formulation-id>.result.json            and .npz
<case>.m<m>.<query>.<formulation-id>.program.json           and .npz
<case>.m<m>.<query>.<formulation-id>.certificate.json
<case>.m<m>.<query>.<formulation-id>.certificate.method.json         amendment 1, section 15.9
<case>.m<m>.<query>.<formulation-id>.refusal.json                    amendment 1, section 15.8
<case>.m<m>.<query>.<formulation-id>.feasibility.json
<case>.m<m>.<query>.<lower-formulation-id>__<upper-formulation-id>.bracket.json
```

So two Upper formulations, or six meshes, never collide. A fixture that is not a case uses its own name as `<case>`.

### 15.1 Hash

`sha256` runs over `enc(document without its own hash key)`, then, for each array in name order, the
concatenation `b"a" + enc(name) + enc(dtype) + u64(ndim) + u64(dims...) + raw little-endian C-order bytes`.

```text
enc(null)=b"n"   enc(true)=b"t"   enc(false)=b"f"
enc(number) = b"d" + float64-LE          (integers too)
enc(string) = b"s" + u64(byte length) + UTF-8
enc(list)   = b"l" + u64(count) + items
enc(object) = b"m" + u64(count) + for each key in UTF-8 byte order: enc(key) + enc(value)
```

`u64` is unsigned little-endian. The `arrays` file name is part of the document. Hash keys are
`problem_sha256` in a problem and `result_sha256` in a result. A certificate has no hash key of its own: its
`certificate_sha256` (amendment 1, section 15.9) is this hash of the whole certificate document with no arrays. **Negative zero hashes as zero**: numbers are
encoded as `float64(x) + 0.0`, and float arrays are hashed as `array + 0.0`.

The Kuhn generator (section 3.5) computes vertex `(i, j, k)` as `lo + (hi - lo) * [i/nx, j/ny, k/nz]` in IEEE double,
in that order, and refinement midpoints as `0.5 * (x_a + x_b)`. `tests/data/limit/problem_hashes.json` holds the
expected `problem_sha256` of every active case on every listed mesh, so two builders can compare hashes without
running each other.

Worked digest: the document `{"b": [1, null, true], "a": "x"}` without hash key, with the single array
`v = [0.5, -0.0]` of `<f8`, hashes to `bba0e8c06001808c4f198c1956e7d81423a19daf45369b633cfc14b0c9f12a46`.

### 15.2 Problem: `<stem>.problem.json`, `.npz`

| Key | Content |
|---|---|
| `format`, `format_version` | `ladruno-limit-problem`, `0` |
| `arrays`, `name`, `units` | NPZ file name; free name; `{length, force}` labels |
| `conventions` | the literal object of section 15.7 |
| `domain` | `{target, truncation_sets, symmetry_sets, ground, exterior_load_free}` (section 14) |
| `length_scale` | positive number |
| `regions` | list of `{name, criterion, k, [alpha], b0, b1}` |
| `boundary_sets` | list of `{name, kind, [footing]}`; `footing` is an index, present only for kind `footing` |
| `footings` | list of `{name, x_ref, interface_law}` |
| `queries` | list of `{id, form, restrained, ...}` as in section 7 |
| `problem_sha256` | section 15.1 |

| Array | Shape | Content |
|---|---|---|
| `nodes` | `(N, 3)` | coordinates |
| `tets` | `(E, 10)` | section 3.1 |
| `element_region` | `(E,)` | index into `regions` |
| `facets` | `(Fb, 2)` | section 3.4 |
| `facet_set` | `(Fb,)` | index into `boundary_sets` |
| `t0`, `t1` | `(Fb, 3, 3)` | traction at the facet's 3 vertices; exactly zero except on `traction` facets |

Every boundary set is non-empty and every footing has at least one set.
*Amendment 6.* `L_ref`, every `k` (0 stays allowed for Drucker-Prager) and every `alpha > 0` lie in
`[TOL_RANGE_MIN, TOL_RANGE_MAX]` (code `value_range`, 19.6.1). A `[footing, component]` pair appears at most once in
`fixed` (`query_fixed`), as in `restrained`.

**From a case to a problem.** `tests/limit_cases.txt` defines the file format of a case. A case on mesh `m`
becomes a problem as follows: all elements take region 0; `target` is `box`; `length_scale` is the longest
box side; exterior facets take the first matching `boundary` line; tractions are evaluated at facet vertices;
`F0` and `F1` default to zero. `build_case_problem` in `tests/test_limit_contract.py` is the executable form.

**The problem `name` (amendment 1, item 4).** `name` is part of the hashed document, so a case problem's name is fixed:
`<case>:<label>`, with `<case>` the case name and `<label>` built from the case's `mesh` or `mesh_file` line for that
mesh index:

- `mesh nx ny nz` gives `<nx>x<ny>x<nz>`, the three counts as decimal integers joined by a lower-case `x`
  (`tresca_strip_vm_thin_slab:8x1x4` for its mesh 0);
- `mesh_file <file> [refine r]` gives `<stem>+<r>`, with `<stem>` the file name up to its **first** `.` and `r` the
  refinement count, `0` when `refine` is absent (`upper3d_fixed_phi00:upper3d_a+0`, `upper3d_fixed_phi00:upper3d_d+1`).

The other derived values follow the same executable form: `units` is `{length, force}` from the first two
`;`-separated parts of the `units` line, each split at its first space; `length_scale` is the longest box side as a
double; `regions` copy the case's region lines with `b0`, `b1` defaulting to `[0, 0, 0]` and `alpha` present only for
Drucker-Prager; `restrained` lists `[footing index, component index]` in case order. `problem_hashes.json` is the check.
A `mesh_file` is an NPZ with `nodes (n, 3)` of `<f8` and `tets (E, 4)` of `<i8`, positively oriented, and
sections 3.5 and 3.6 add refinement and mid-edge nodes. The four committed files are unstructured tetrahedral meshes
of the box `[-2, 2] x [-2, 2] x [-2, 0]`, with the square `[-0.5, 0.5]^2` conforming on `z = 0`, made with gmsh 4.15
(Delaunay 3D, one thread, seed 1). `a`, `b` and `c` use uniform target sizes 1.0, 0.8 and 0.58. `d` grades from 0.08
within 0.1 of the footing edge to 1.0 beyond 1.6. The twelve `upper3d_phi*` files hold the per-angle boxes of section 11,
made by `Ladruno_files/testbed/limit_analysis/make_gate_meshes.py` with gmsh 4.15. One of them was edited afterwards: in
`upper3d_phi10_d`, nodes 94 and 92 were moved by 9.3e-7 in `y` (OD6, section 19.4.1). The script does not make that change, so
its output for this file is not the committed one. All sixteen are data. No test or
implementation depends on gmsh. Each NPZ holds only `nodes` and `tets`.

| File | SHA-256 | Tets |
|---|---|---|
| `upper3d_a.mesh.npz` | `51e1c06981d00932b7ca585eda00c84215f66c24479a23ba64d8cba20ae4cbf3` | 243 |
| `upper3d_b.mesh.npz` | `13985a26835df2df74da6e6d202e7790807282ed7b91652281a00b1dffc7bd75` | 463 |
| `upper3d_c.mesh.npz` | `1e5955642fa0ab339137beef53b66d3ea1bb59dc4099b04085e59c3ec8c8e0af` | 949 |
| `upper3d_d.mesh.npz` | `fb4cf3d23b4aa74f7abe4a0d6602eeefac21815a8a73b69a345a77d99bb7d76a` | 2840 |
| `upper3d_phi10_a.mesh.npz` | `567cf6a3cb7200555b2232dbb9228d69d26c65ea2de4a112c87885779358dad6` | 276 |
| `upper3d_phi10_b.mesh.npz` | `123bc0d36dbd9c8a01f4641359eeaab6feff40c22df1133a090bf18542fe6eb8` | 390 |
| `upper3d_phi10_c.mesh.npz` | `868be0dec382f44b9c60edb94893a171e472521b24801c77f396ff7b71086cbf` | 976 |
| `upper3d_phi10_d.mesh.npz` | `9717e2bce5910d45743f76a1efb9ea00d06ada6a354f2f7d2d4d91a28f2fbee4` | 2608 |
| `upper3d_phi20_a.mesh.npz` | `f1519598133e4b959a14172b11dd679e1ca4bb61b1aef4913357743e5a59bb4b` | 291 |
| `upper3d_phi20_b.mesh.npz` | `abd4a662b434123a061a630fbec8132f373facb0f4e6e1456fc13215d9c7db94` | 429 |
| `upper3d_phi20_c.mesh.npz` | `ee941c6cb422999ef6be683479f5217b1bcea356f4fc4ed02b6887e3acd81297` | 951 |
| `upper3d_phi20_d.mesh.npz` | `a8e1c3c1b28e8b1705dcd349555eb4384c283d88f42f9a85f439bc182fcf7f80` | 2567 |
| `upper3d_phi30_a.mesh.npz` | `c0647dcbae45efb3f275d081f069a27d2036855fc9d9ac141f1bdba1e1bf90b8` | 323 |
| `upper3d_phi30_b.mesh.npz` | `a841fdc95485e79b83cc150791ce5e1d263f938c969df7d2feee1748aed8c697` | 494 |
| `upper3d_phi30_c.mesh.npz` | `908bdd8bdb6ef761f1d13bbd001b10459ef2ec44a2a8d1b16462c3abadbbb380` | 1053 |
| `upper3d_phi30_d.mesh.npz` | `72005dc6f9c73c6d5a94ab30ef20a6bf5c41a6a5986d8af972fe0c05a3643812` | 2850 |

### 15.3 Result: `<stem>.<query>.<formulation-id>.result.json`, `.npz`

Keys: `format` = `ladruno-limit-result`, `format_version`, `arrays`, `problem_sha256`, `query_id`, `bound`,
`formulation`, `producer` `{name, version}`, `solver` `{name, version, settings}`, `solver_status`,
`objective`, `value`, `wall_time_s`, `result_sha256`.

| `bound` | Required arrays | Optional, never trusted |
|---|---|---|
| `lower` | `sigma (E,4,6)`, `resultant (n_f,6)` | `interior_sigma (E,4,6)` with number `interior_value`; `equilibrium_multiplier (E,3)` |
| `upper`, `upper.p2c-vertex.v0` | `velocity (N,3)`, `footing_velocity (n_f,6)` | `interior_velocity (N,3)` and `interior_footing_velocity (n_f,6)`; `strain_rate (E,4,6)`; `dissipation (E,4)` |
| `upper`, `upper.p2d-jump-bernstein.v0` | `element_velocity (E,10,3)`, `footing_velocity (n_f,6)` | `interior_element_velocity (E,10,3)` and `interior_footing_velocity (n_f,6)`; `strain_rate (E,4,6)`; `dissipation (E,4)` |

**`value` and `objective` (amendment 1, item 2).** `objective` is `c^T x`, the objective of the section 15.4 program at
the producer's solution `x`, with that program's sign. `value` is the bound the field claims:

- Lower: `value = objective_sign * objective`, which is `lambda` for ray forms and `d^T R` for `support`;
- Upper: `value` is the **field value of section 17.4 step 6** evaluated on the stored velocity field, without testing
  the domain: `(D - W0) / W1` for ray forms and `D - W0` for `support`, with `D` the vertex and Bernstein sums of that step.
  It is **not** `c^T x`. The two differ when `W1 = 1` holds only to solver accuracy, or when a cone variable `r` or `rho`
  sits above its minimum. The checker compares `value` with its own step 6 value (17.4 step 1, `value_mismatch`).

`interior_value` is a top-level key, present exactly when `interior_sigma` is. With `solver_status` of
`solved` or `almost_solved`, `value` and the arrays are required. Otherwise `value` and `objective` are
`null` and no field arrays are stored: a time limit gives **no number**. A `lower` result carrying velocity
arrays, or the reverse, is refused. `strain_rate` and `dissipation` are never trusted: a finite `dissipation` charge at a
vertex outside the flow cone is not a repair (section 17.4).

*Amendment 2.* An Upper result may also carry the declared apex face `apex_zero` and the optional dual `apex_zero_dual`
(section 19.2.1); a Lower result carrying either is refused with `apex_zero_lower`. **Whether `objective` is checked
(m5):** the checker never uses `objective` to form a value or to accept anything, and never compares it with an Upper
`value`; only the schema reads it. The schema requires it finite
whenever `value` is, and for a Lower requires `value == -objective` exactly (`result_objective`), the one place where
the program's sign convention reaches the result.

### 15.4 Program: `<stem>.<query>.<formulation-id>.program.json`, `.npz`

Canonical form: minimise `c^T x` subject to `A x + s = b`, `s` in `K`. `K` is the zero cone, then the listed
second-order cones in order. A result's `objective` is `c^T x`; for Lower, `value = objective_sign * c^T x`; for Upper,
`value` is the field value of section 15.3, not `c^T x` (amendment 1, item 2).

Keys: `format` = `ladruno-limit-program`, `format_version`, `arrays`, `problem_sha256`, `query_id`, `bound`,
`formulation`, `objective_sign`, `n_variables`, `n_rows`, `n_zero`, and `cones`, a list of `{dim, count}`. Arrays: CSC
`A_indptr`, `A_indices`, `A_data`; `b`; `c`. There is **no scaling and no presolve** in the program. A solver
adapter may scale or presolve its own copy. Rows may be linearly dependent.

**Lower.** `x = [lambda (ray forms only), sigma_(0,0)...]`, stress in `(e, i, component)` order.
`objective_sign = -1`. `c` is `-1` on `lambda`, or `-d^T R` as a row over `sigma` for `support`.
Rows, in order:

1. equilibrium, 3 per element: `[b1_e | sum N(grad L_i)]`, right side `-b0_e`;
2. interior facets in section 3.4 order, 3 vertices, 3 components: `N(n) sigma_- - N(n) sigma_+ = 0`;
3. exterior facets in `facets` order, 3 vertices: `free` and `traction`, 3 rows, `N(n) sigma - lambda t1 = t0`;
   `symmetry`, rows `T1`, `T2` of the set normal `n_S` (section 5); none for others. *Amendment 7:* the vertices follow
   section 3.2, which is also the order of `t0` and `t1`, and the rows go vertex by vertex, at a symmetry facet `T1` then `T2`;
4. ray forms: for each footing and unrestrained component, `R - lambda F1 = F0`;
5. cones, per `(e, i)`: rows `[sqrt2 alpha one^T ; -Q]` on `sigma_ei`, right side `(sqrt2 k, 0)`.

**Upper control.** `x = [v (3N), V (6 n_f), (r, z)_(0,0)...]`. `objective_sign = +1`.
`c = (V_e/4) sqrt2 k_e` on each `r`, minus the `W0` coefficients. Rows, in order:

1. flow, per `(e, i)`, 6 rows: `B_ei v - sqrt2 alpha r one - Q^T z = 0`;
2. `fixed`: for each fixed node ascending, 3 rows `v = 0`;
3. `symmetry`: per set in order, nodes ascending, fixed nodes omitted, `n_S^T v = 0` with the set normal;
4. `footing`: per footing, nodes ascending, 3 rows `v - u - w x (x_a - x_ref) = 0`;
5. restrained components, in list order: `V = 0`;
6. ray forms: `W1 = 1`; `support`: `V_fc = d_fc` over unrestrained `(f, c)`, `f` ascending, then `c` (*amendment 7*);
7. cones, per `(e, i)`: `-(r, z) + s = 0`. `cones = [{dim: 6, count: 4 E}]`.

**Upper jump.** `x = [v_(e,a,c) (30 E), V (6 n_f), (r, z)_(e,i) (24 E), (rho, y1, y2)_(F,B) (18 F)]`, with `F` the
interior facets of section 3.4 and `B` in facet-node order. `objective_sign = +1`. `c` has `(V_e/4) sqrt2 k_e` on `r`,
`(A_F/6) k_J` on `rho`, minus the `W0` coefficients. Rows, in order:

1. flow, per `(e, i)`, 6 rows, as above with `v_e`;
2. jumps, per `(F, B)`, 3 rows: `n . c_B - tau rho = 0`, `T1 . c_B - y1 = 0`, `T2 . c_B - y2 = 0`. `c_B` uses `e+` values
   minus `e-` values, matched by global node id, and the tangent basis of section 5 for `n`;
3. `fixed`: per `(e, a)` ascending, 3 rows;
4. `symmetry`: per set, per `(e, a)` ascending, those in `fixed` omitted, one row `n_S^T v = 0`;
5. `footing`: per footing, per `(e, a)` ascending, 3 rows;
6. restrained components, then `W1 = 1` or `V_fc = d_fc`;
7. cones: `SOC6` per `(e, i)`, then `SOC3` per `(F, B)`. `cones = [{dim: 6, count: 4 E}, {dim: 3, count: 6 F}]`.

### 15.5 Feasibility record: `<stem>.<query>.<formulation-id>.feasibility.json`

Written by the checker. Keys: `format` = `ladruno-limit-feasibility`, `format_version`, `problem_sha256`, `query_id`,
`formulation`, `status`, `rho_feas`, `numerator`, `denominator`, `n_unknowns`, `n_rows`, `rank`, `nullity`,
`footing_modes`, `method`, `witness_result_sha256`, `witness_residual`, `checker` `{name, version}`, `tolerances`.
`rho_feas = numerator / denominator`; `witness_residual` is `rho` at the witness, and both witness keys are `null`
together. For `alpha > 0`, `rho_feas` equals `witness_residual`. `status` follows section 11.1. `witness_residual` is
evaluated at the certified projected field of the witness (11.1). `footing_modes` is `null` when the problem has no
footing, and `rank`, `nullity`, `footing_modes` are `null` together when the factorisation is skipped (amendment 1).

*Amendment 2, m2.* Two more keys: `witness_projection_move`, the `projection_move` of section 17.1 for the witness, and
`witness_work_reference`, its `W1 / W_scale` with `W_scale` of 17.4 step 5. Both are `null` together with the witness,
and `witness_work_reference` is also `null` for a `support` query. `formulation_feasible` requires
`witness_projection_move <= TOL_PROJECTION_MOVE` and, for a ray or fixed-components query,
`witness_work_reference >= TOL_WORK_MIN`, the threshold of 17.4 step 5.

*Amendment 6.* Two more keys, `null` together with the witness: `witness_omega_eq`, the `omega_eq` of the witness field
over the rows of `A`, and `witness_rho_defect`, its defect of 19.6.2. `formulation_feasible` requires
`witness_omega_eq <= tau_eq` and `witness_rho_defect <= TOL_FLOOR_MAX` (19.6.5). For `alpha > 0`
without an accepted witness, `rho_feas` may still be reported: it is then the ratio at the field that was offered, a
**diagnostic**, the witness keys are `null` and the `status` is `inconclusive`. The sentence "`rho_feas` equals
`witness_residual`" above applies when there is a witness.

### 15.6 Certificate and bracket

`<stem>.<query>.<formulation-id>.certificate.json`, written by the checker only:

| Key | Content |
|---|---|
| `format`, `format_version` | `ladruno-limit-certificate`, `0` |
| `problem_sha256`, `result_sha256`, `query_id`, `bound`, `formulation` | identity |
| `classification` | `certified_bound` or `estimate` |
| `reasons` | codes of section 17.6; empty exactly when certified |
| `value_candidate`, `value_certified`, `floor` | numbers; the last two are `null` for an estimate |
| `domain_claim`, `criteria`, `flow_rule`, `interface_laws` | section 14; sorted lists; the literal `associated` |
| `checks` | metrics of section 17.7; a `certified_bound` must show the numbers listed there, within their limits |
| `checker` | `{name, version}` |
| `tolerances` | the table of section 17.8 |

`<stem>.<query>.<lower-id>__<upper-id>.bracket.json`: `format` = `ladruno-limit-bracket`, `format_version`,
`problem_sha256`, `query_id`, `lower_formulation`, `upper_formulation`, `lower_result_sha256`, `upper_result_sha256`,
`lower`, `upper`, `floor_lower`, `floor_upper`, `status`, `gap`, `domain_claim`, `lower_domain_claim`,
`upper_domain_claim`. The two formulation keys must be those of the two certificates.
*Amendment 6:* `floor_lower` is the Lower's `floor` times `max(1, speed_ratio(Upper) / TOL_SPEED_CAP)`, because the
Lower has to bound the mechanism of this Upper (19.6.3), and `floor_upper` is the Upper's `floor` times
`max(1, reference_stress(Lower) / (TOL_STRESS_CAP * reference_stress(Upper)))`, because the Upper has to bound the
stress of this Lower (19.6.2). Both numbers are in `checks` (17.7). `status` uses these two floors.
*Correction of amendment 6 (19.6.6):* a certificate's own floor is at most `TOL_FLOOR_MAX` of its value, but a stretched
one has no limit, and a very fast Upper would then agree with any Lower. When `U < L <= U + floors` and
`floor_lower > TOL_FLOOR_MAX |L|` or `floor_upper > TOL_FLOOR_MAX |U|`, the `status` is therefore `not_comparable`, not
`order_within_floor`, and `gap` is `null`. `bracket_status` is the executable form.

Two checker names are reserved and no gate accepts them: `schema-fixture`, for hand-made fixtures, and
`procedure-demo`, for the demonstration of section 18.3.

**Gate certificates need a method report (amendment 1, item 5).** A certificate written under any other checker name is a
*gate certificate*. It is gate-admissible only with a valid method report (section 15.9) bound to it by
`certificate_sha256`. `gate_admissible`, the bracket validator and `evaluate_case` all refuse a gate certificate without
one; the bracket validator refuses the bracket with `method_report_missing`, or with the report's own code when the report
is invalid.

*Amendment 6 (items H, K).* The gate first runs every rule that the record can be tested on by itself: format, version,
exact keys, `tolerances`, reason codes, formulation of the bound, claim, checker identity and the numbers of 17.7.
Versions 0.1.0, 0.2.0 and 0.3.0 of `ladruno-limit-checker` are **withdrawn**: any record that names one is invalid with
`checker_withdrawn` (19.6.5).

### 15.7 Literal conventions object

```json
{"sign": "tension_positive", "voigt": ["xx", "yy", "zz", "xy", "yz", "zx"],
 "stress_shear": "tensor", "strain_rate_shear": "engineering", "tet10": "vtk",
 "facets": "opposite_vertex_outward", "footing_resultant": "footing_on_soil"}
```

### 15.8 Capacity refusal: `<stem>.<query>.<formulation-id>.refusal.json` (amendment 1, item 7)

Written by the checker **instead of** a certificate when it cannot finish the procedure of section 17 for lack of
capacity, or cannot prove the conditioning bound of section 17.1. Keys: `format` = `ladruno-limit-refusal`,
`format_version`, `problem_sha256`, `result_sha256`, `query_id`, `bound`, `formulation`, `kind`, `stage`, `detail`,
`resources`, `checker` `{name, version}`, `tolerances`.

| Key | Content |
|---|---|
| `kind` | `capacity`: the computation did not fit in the checker's memory or time. `conditioning`: it ran, and no bound of section 17.1 was proved |
| `stage` | `projection`, `dependent_rows` or `kappa_bound`: the step that could not be completed. *Amendment 6:* `dependent_rows` also when a skipped combination of Lower rows is not shown to be an identity (19.6.3); its `kind` is `conditioning` |
| `detail` | free text naming the route tried and why it failed |
| `resources` | `{n_rows, n_unknowns, nnz}` of the reduced system, non-negative integers |

Identity keys must match the result document, exactly as for a certificate. A refusal carries no value and no
classification. A result with both a certificate and a refusal is an invalid record set (`refusal_conflict`).

*Amendment 2, m4.* A refusal also carries `budget` `{memory_bytes, wall_s, exceeded}`: the memory and wall-time budget the
checker declared **before** the run, both positive numbers, and `exceeded`, which is `memory` or `time` for `kind:
capacity` and `null` for `kind: conditioning` (that run finished within its budget and proved nothing). A malformed
budget is `refusal_budget`. A capacity refusal therefore says which declared limit the computation did not fit. The
budget is the checker's **attestation**: no reader can verify that it was declared before the run or that it was
exceeded; the validator checks only its form.

*Amendment 6 (item J).* Once the identity of problem and result is established, a run ends in exactly one certificate or
one refusal, never in neither. `stage` gains the value `procedure`: any step of section 17 other than the three above.
Exhausted memory or time is `capacity`; a breakdown of the arithmetic (a zero pivot, a decomposition that does not
converge) is `conditioning` with `exceeded: null`. `resources` are 0 when the rows were not built yet.

**Meaning.** A refusal is **not** an estimate of the bound and **not** a missing certificate. A case item whose mesh and
formulation have a refusal from a gate checker, and no gate-admissible certificate, fails with cause `refused`. Under OD2
that cause is never withholdable, so it keeps P0 open at every angle (section 11.3). `evaluate_program` lists the cases
with refused items.

**Absence without a refusal (fix round B1).** Without a gate-admissible certificate or a refusal, the cause is, in order:
`unproved` when a gate certificate is present but its method report is absent or invalid; `ill_conditioned` when an
estimate gives `equality_ill_conditioned`; `estimate` for any other certificate; `unchecked` when a result document was
offered and nobody answered it; and `missing` only when no result document was offered. `refused`, `unproved`,
`ill_conditioned` and `unchecked` are never withholdable under OD2.
*Amendment 6 (item L)* changes this order: `unchecked` comes **before** `estimate`, and it applies when any result
offered for the mesh and formulation has no answer from a gate checker (19.6.5).

### 15.9 Method report: `<stem>.<query>.<formulation-id>.certificate.method.json` (amendment 1, item 5)

Written by the checker beside every certificate whose `kappa_eq` was proved, and **required** for a gate certificate
(15.6). An estimate that stops before the conditioning proof has `kappa_eq` `null` and no report (amendment 6, item J).
Keys: `format` =
`ladruno-limit-certificate-method`, `format_version`, `problem_sha256`, `result_sha256`, `certificate_sha256`, `query_id`,
`bound`, `formulation`, `checker`, `kappa`, `dependent_rows`, `rows_skipped`, `interior_field`, `tolerances`.

| Key | Content and rule |
|---|---|
| identity | `problem_sha256`, `result_sha256`, `query_id`, `bound`, `formulation` and `checker` equal the certificate's. `certificate_sha256` is the section 15.1 hash of the certificate document |
| `kappa` | `{method, sigma_max_upper, sigma_min_lower, kappa_upper, perturbation_bound, residual, completeness}`. `method` is `dense_svd`, `dense_svd_blocks`, `eigen_normal_rows` (`A_hat A_hat^T`) or `eigen_normal_columns` (`A_hat^T A_hat`). `sigma_max_upper` is a proved upper bound on `sigma_max(A_hat)`; `sigma_min_lower > 0` a proved lower bound on the smallest kept singular value; `perturbation_bound >= 0` the stated bound used for them. `residual` is the Ritz or eigenvalue residual bound, required for the two eigenvalue methods and `null` for the two singular-value methods. `kappa_upper` equals the certificate's `checks.kappa_eq` and is at least `sigma_max_upper / sigma_min_lower`. `completeness` is `null` for the singular-value methods and, for the eigenvalue methods, `{route, shift, count_below}` with `route` `full_spectrum` or `inertia`: exactly `count_below` eigenvalues of the normal matrix lie below `shift`, `count_below` equals the zero eigenvalues skipped (`rows_skipped` for `eigen_normal_rows`, `n_unknowns - rank` for `eigen_normal_columns`), `shift > residual`, and `sigma_min_lower^2 <= shift - residual` (fix round M1) |
| `dependent_rows` | `{n_rows, n_unknowns, rank, proofs}` of the reduced system. `proofs` is a list of `{route, count, residual_bound}`: `route` is `shape_forced_zeros`, `dense_svd_blocks` or `null_space_basis`; `count >= 1`. `residual_bound` is `null` for `shape_forced_zeros`, the stated factorisation perturbation bound for `dense_svd_blocks`, and the bound on the null-space basis residual for `null_space_basis`, which must not exceed `TOL_RANK * sigma_max_upper`. For `dense_svd_blocks`, also `residual_bound <= TOL_RANK * sigma_max_upper` and `sigma_min_lower > TOL_RANK * sigma_max_upper + residual_bound` (fix round M1). `rank = n_rows - rows_skipped` |
| `rows_skipped` | the number of rows whose zero singular values were skipped. It equals the sum of the proof counts: **no row is skipped without a proof** |
| `interior_field` | `{source, sha256}`. `source` is `none` (no repair; requires `checks.repair_mu = 0`), `zero` (Lower only, under 17.3 step 5), or `result` (the result's interior arrays). `sha256` is `null` unless `source` is `result`; then it is the section 15.1 hash of the empty document `{}` with the interior arrays of the bound (`interior_sigma`; or `interior_velocity` or `interior_element_velocity`, with `interior_footing_velocity`) |
| `tolerances` | the table of section 17.8 |

`validate_method_report` in `tests/test_limit_contract.py` is the executable form. A report that does not match its
certificate is invalid, and the certificate is then not gate-admissible.

*Amendment 6.* `dependent_rows` has a further key, `consistency`, of 19.6.3: `{stress, coefficient_error,
identity_ratio, reference_load, dead_load}`, five non-negative numbers, for a Lower that skips a combination by a
numerical proof (`dense_svd_blocks` or `null_space_basis`), and `null` otherwise, an Upper included. `stress` is at most
`coefficient_error` and at most `TOL_RANK * sigma_max_upper`; `identity_ratio` is at most 1; `reference_load` and
`dead_load` are at most `TOL_LOAD_BALANCE`.

*Correction of amendment 6 (19.6.6).* Two limits that the checker applied, or that follow from its proofs, were missing
from the record, so the gate could not test them. First, `perturbation_bound < sigma_min_lower` for the singular-value
methods, and `perturbation_bound < sigma_min_lower^2` for the eigenvalue methods, which state it for the squares; else
`method_kappa_not_proved`. `sigma_min_lower` is a computed value less this bound, so a bound at least as large as what is
left has resolved nothing. Second, for a `certified_bound` whose report has `consistency`,
`4 * kappa_upper * coefficient_error <= 1`; else `method_consistency`. That is the coefficient condition of 19.6.3 as far
as a report shows it. The checker applies the full condition, with the load of the skipped combinations added to
`coefficient_error`. A Lower that misses it is an estimate with `equality_ill_conditioned` (17.3 step 6), and its report
may show the number.

Another further key, `move_bound`, says which evaluation of 19.6.3 decided: `{route, eta, eta_double,
load_defect_double, refinement_steps}`, and `null` exactly when `checks.move_bound` is `null`, as for every Upper. `route`
is `double` or `double_double`. `eta` is the `|eta|_2` behind `checks.move_bound`, which equals
`2 kappa_upper max(eta, omega_eq)`. `eta_double` and `load_defect_double` are the two numbers of the **first** evaluation
on the field on which the route was decided: the final field if the first evaluation decided, and otherwise the field
whose number was above the limit, the projected one or, if only that one was, the final one. `route` is `double_double`
exactly when `2 kappa_upper eta_double > TOL_FLOOR_MAX` or `load_defect_double > TOL_FLOOR_MAX`. For `double` there is one
evaluation of one field, so `eta` equals `eta_double`, `load_defect_double` equals `checks.load_defect` and
`refinement_steps`, the number of corrections by the double-double residual, is 0. A report that breaks one of these
rules is `method_move_bound`.

*Amendment 2.* A further required key, `apex_zero`, names the declared apex face (section 19.2.1). **The interior-field
and face hashes are checked on the gate path (m1):** a report whose `interior_field.source` is `result`, or whose
`apex_zero` is not `null`, makes its certificate gate-admissible only when the result's arrays were supplied and match.

## 16. Derivations behind the cases

### 16.1 Uniform cube

Uniform stress lies in the Lower space and linear velocity in every Upper space, so both are exact on every mesh.
With `sigma = s e_x e_x`: `sqrt(J2) = |s|/sqrt3`, `I1 = s`, so tension fails at `k / (1/sqrt3 + alpha)` and
compression at `k / (1/sqrt3 - alpha)`. At the apex, `sigma = p I` and `p = k / (3 alpha)`, with Upper field
`v = x`. For von Mises, `v = (x, -y/2, -z/2)` gives `pi = sqrt3 k`, and `W1 = 1`. A dead traction `f sqrt3 k` leaves
`lambda = (1 - f) sqrt3 k`.

### 16.2 Rigid plate in shear

`sigma_xy = lambda` only, with `t1 = (0, +-1, 0)` on the `x` faces. Upper field `v = (y, 0, 0)` with plate velocity
`(1, 0, 0)`: the side traction does no work, `pi = k`, `lambda = k`. With `x_ref` raised by `h` above the plate
centre, `M = (0, 0, h) lambda A`, which is the offset case.

### 16.3 Reference body force on a shear block

`sigma_xy = lambda gamma (H - y)` is linear, so the Lower field is exact on every mesh. Yield at the base gives
`lambda = k / (gamma H)`. The Upper field `v_x = min(y/h, 1)`, with `h` the first layer, gives
`lambda <= k / (gamma (H - h/2))`, the `shear_band` formula.

### 16.4 Strip on a thin slab

The slab uses `x` across the footing, `y` through the thickness and `z` upward. `symmetry` on both `y` faces gives
plane strain: a plane-strain velocity is admissible in the slab, and a plane-strain stress field extended with the
optimal `syy` of section 4.4 is admissible too, so the two collapse loads coincide.

**Lemma (box and half-plane).** Let a bonded strip of width `B` act on a weightless half-plane with collapse load
`lambda_inf`. Let the box have **fixed** walls at `x = +-W` and `z = -D`, with the same ground conditions inside
it. Suppose (a) a statically admissible field exists for the half-plane at `lambda_inf`, and (b) a collapse mechanism
at `lambda_inf` has support in the closed box. Then `lambda_box = lambda_inf`.

*Proof.* The mechanism vanishes on and beyond the walls, so it is admissible for the box and `lambda_box <= lambda_inf`.
A fixed wall imposes no stress condition, so the half-plane field restricted to the box is admissible and
`lambda_box >= lambda_inf`. A symmetric half model follows by averaging a field with its mirror image, which is
admissible by convexity. *End.*

The gate compares box bounds with the half-plane value only under this lemma. Rollers lose the second inequality.
The Lower assertion uses (b) only, and the Upper assertion uses (a) only.

**Premise (a) holds for `phi = 20` degrees.** Shield (1953), "The bearing capacity of a footing on a soil
(plane-strain)", Brown University Technical Report 93, DTIC AD0016275 (read 2026-12-23), extends the Prandtl field to the
whole half-plane for a weightless soil with cohesion and `phi < 75` degrees. The published note is Shield (1954),
J. Appl. Mech. 21(2), 193-194, doi:10.1115/1.4010864 (not read). Shield (1955), J. Mech. Phys. Solids 4, 10-16, cited here
before from memory, is a different paper (three-dimensional Coulomb yield surface, rectangular footing; not read, described in Lehigh
report 355.12). The report has no surcharge and asserts the monotonicity used below, so both are derived here.

*Field.* Compression positive, `x >= 0`, depth `d = -z`; for `x < 0` take the mirror image, since there is no shear on the axis.
Let `H = c cot(phi)`, `p0 = q0 + H`, `Kp = tan^2(beta)`; the table
gives the stress shifted by `H I`. `A` is the footing edge, `B` the wedge apex at depth `b tan(beta)`. A ray from `A` lies at
`pi/4 - phi/2 + a` below the outward horizontal, `0 <= a <= pi/2`. Let `sin(e) = sin(phi) cos(a)` and
`h(a) = exp(2 (a tan(phi) - arcsinh(tan(phi) sin(a))))`. The line `L` starts at `B` (`a = pi/2`, `r = b / cos(beta)`) and
follows `dr/da = -r cot((a + e - phi)/2)`; its slope angle is `pi/4 + (a - e)/2` below the horizontal.

| Zone | Shifted stress |
|---|---|
| I, outside the ray `a = 0` | `Sxx = Kp p0`, `Szz = p0`, no shear |
| II, the fan, down to `L` | mean `s = p0 exp(2 a tan(phi)) / (1 - sin(phi))`, radius `s sin(phi)`, major axis `a` below the horizontal |
| wedge under the footing | `Szz = q + H`, `Sxx = (q + H) / Kp`, no shear, `q + H = p0 Nq` |
| III, below `L` | no shear; `Sxx = Kp p0 h(a)` with `a` taken on `L` at the same depth; `Szz = p0 h(a)` with `a` taken on `L` at the same `x` |

*Proof.* Zone II is the Prandtl fan. In zone III `Sxx` depends on depth only and `Szz` on `x` only, so equilibrium holds.
The stress is continuous across both edge rays of the fan. On `L`, with `m = sin(phi)`, the identities
`1 -+ m sin(a +- e) = cos(e) (cos(e) -+ m sin(a))` and `cos(a +- e) = cos(a) (cos(e) -+ m sin(a))` turn normal and shear continuity
into one condition on the mean stresses, `s_III / s_II = (cos(e) - m sin(a)) / (cos(e) + m sin(a)) = exp(-2 arcsinh(tan(phi) sin(a)))`,
which is the `h` above. The slope angle of `L` stays between `pi/4 - phi/2` and `pi/2`, and `r` grows like `a^-2` as `a -> 0`, so `L`
reaches every `x >= 0` and every depth below `B`, and the four zones cover the half-plane. `h` increases with `a`, because
`d(ln h)/da = 2 tan(phi) (1 - cos(a) / sqrt(1 + tan^2(phi) sin^2(a))) >= 0`. So in zone III `Sxx <= Kp Szz`, with equality
on `L`. The other side, `Szz <= Kp Sxx`, is worst on the axis at infinite depth and holds exactly when
`exp(pi tan(phi)) <= Kp^3`, which is Shield's condition. At 20 degrees it reads `3.138 <= 8.485`; it fails above 75.97
degrees (root 75.968). The footing pressure is `c Nc + q0 Nq` with no shear, so the field serves a smooth and a bonded footing. The `syy`
of section 4.4 turns Mohr-Coulomb into the matched Drucker-Prager condition exactly and enters no equilibrium or traction
condition of the slab. The rounded `alpha` and `k` of the case files belong to an angle within 3e-15 degrees of 20, and the
same field for that angle moves the target by less than 1e-15. *End.*

The box needs only the restriction of this field. `upper_ge_target` on both Drucker-Prager strips therefore rests on this
proof, not on an unread source. For Tresca the limit `phi -> 0` of the same field gives `(2 + pi) cu` (Shield 1953, p. 2);
Bishop (1953), also cited for Tresca, has not been read. The Tresca strip cites Prandtl (1920) for the mechanism and Prandtl
(1921), the ADR's [Pra21], for the value; neither text has been read.

**Extents,** footing half-width `b = B/2`, `beta = pi/4 + phi/2`, measured from the **centreline**:
`r0 = b / cos(beta)`, `r1 = r0 exp((pi/2) tan(phi))`. The Prandtl mechanism reaches `x = b + 2 r1 cos(pi/4 - phi/2)` and
depth at most `r1`. For `phi = 0` this is `x = 1.5 B` and depth `B / sqrt2`, the frozen minimum. For `phi = 20 deg`,
`b = 1`: `x = 6.06`, depth at most `3.09`. The gate boxes have `W = 4`, `D = 2` for `phi = 0` and `W = 8`, `D = 4` for
`phi = 20 deg`, with `B = 2`.

**Values.** The slip-line invariant along the fan gives `Nq = exp(pi tan(phi)) tan^2(beta)` and
`Nc = (Nq - 1) cot(phi)`, tending to `2 + pi`. A bonded footing gives the same value as a smooth one: the wedge
moves with the footing, and a smooth-footing stress field is admissible for a bonded footing.

**Gate.** On the listed finest mesh, the certified bracket has gap at most `MAX_GAP_STRIP` for the Tresca strip and
`MAX_GAP_PRANDTL` for the Prandtl cases, and refines monotonically along the nested pair. Continuous P2 is a control on the Tresca
strips (OD3) and on the cohesion case (OD7, section 19.4.2); on the surcharge case it still binds.

### 16.5 Gravity

**Rigid-motion work (L0).** For `v = u + w x (x - x_p)`, `int b . v dV = b . (u V + w x S)`, with `S` the first moment
about `x_p`. Case `gravity_work_rigid_motion` checks the volume weights. Every symmetric rule integrates a rigid motion,
so wrong quadrature is caught by the quadratic field of the negative fixture instead.

**Dead-load shear layer, exact.** Layer `0 <= z <= H`, fixed base, dead body force `(gamma, 0, 0)`, top traction
`(lambda, 0, 0)`, roller `y` faces, side tractions `+-(0, 0, lambda + gamma (H - z))`. The field
`sigma_zx = lambda + gamma (H - z)` is in equilibrium and is linear. It first yields at the base, so
`lambda* >= k - gamma H`. The Upper field `v_x = min(z/h, 1)` has no lateral strain, so it joins the rigid layer above
it without a jump. It gives `lambda <= k - gamma (H - h/2)`. Letting `h -> 0`, **`lambda* = k - gamma H`**.

**Weighted Drucker-Prager column, exact.** Fixed top, roller sides, body force `(0, 0, -gamma)`, base traction
`(0, 0, -lambda)`. The hydrostatic field `sigma = (lambda + gamma z) I` is admissible up to the apex at the top. The Upper
band `v_z = -min((H - z)/h, 1)` is one-dimensional, and for `2 sqrt3 alpha <= 1` its strain lies in the flow cone. It gives
`lambda <= k/(3 alpha) - gamma (H - h/2)`. Hence **`lambda* = k/(3 alpha) - gamma H`**.

**Von Mises column: a sandwich, not an exact value.** Free sides, smooth base, top pressure `lambda`, unit weight `gamma`.

```text
sqrt3 k - gamma H   <=   lambda*   <=   sqrt3 k - gamma H / 2
```

- Lower field: `sigma_zz = -lambda - gamma (H - z)` alone. It reaches yield only at the base.
- Upper field: uniform compression, `v = (x/(2H), y/(2H), -z/H)`.

The case asserts all four sides: `L >= sqrt3 k - gamma H` and `U <= sqrt3 k - gamma H/2` from the explicit fields, and
`L <= sqrt3 k - gamma H/2` and `U >= sqrt3 k - gamma H` from the sandwich. The third kills a Lower zero-gravity mutant,
whose value `sqrt3 k = 1.732` passes the first.

**`sqrt3 k - gamma H` is not the collapse load of a finite column.** The material above the base has spare strength, so
self-equilibrated lateral stress can confine the base: horizontal equilibrium needs only `int sigma_xx dz = 0` on each
vertical section. A rigid block above a thin plastic layer is not available either, because the layer's lateral flow
would need a velocity jump that grows as the layer thins. Uncommitted check, 2026-11-18, Clarabel 0.11.1, 768 tets,
`k = 1, gamma = 0.25, H = 2`: `estimate: L=1.360, U=1.3835`, against the static value `1.232`.

**Which case kills the zero-gravity mutant.** `vm_dead_gravity_shear_layer` is the designated killer. With gravity zeroed
its Upper value rises to `k`, above `upper_le_formula`, and its Lower value falls below the target. Uncommitted check on
24 tets: `estimate: L=0.247, U=0.992` against `L=0.700, U=0.725` with gravity. `dp_weighted_apex_column` and
`vm_weighted_column_sandwich` also fail their Upper limits.

**Level-ground von Mises footings are insensitive to gravity.** On a level ground `z = 0` with fixed or roller walls,
add `gamma z I` to any admissible stress: it balances the weight, leaves `J2` unchanged, adds no shear on rollers, and
vanishes on the ground and footing. For an isochoric field, `int v_z dV = sum of boundary terms of z v . n`, which vanish on
the ground (`z = 0`), fixed walls (`v = 0`) and rollers (`v . n = 0`), and across facets with zero normal jump. So weight
changes **neither bound**. `tresca_strip_weighted_insensitive` records this. **No level-ground von Mises footing case can
detect a gravity defect.**

## 17. Certificate

The checker works from the problem and result only, rebuilds every operator, and never reads solver cones or solver
tolerances. It always runs **affine projection, then inequality repair, then a full recheck of the final field.**

### 17.1 Terms

`A x = g` is the affine system of the bound, with the rows of sections 17.3 and 17.4.

- **Scales.** Each unknown `j` has a scale `d_j >= |x_j|`. Lower: `S_ref` (section 17.7) for every stress component,
  and `|value|` for `lambda` (1 if the value is zero). Upper: `v_ref`, the largest absolute nodal or element-node
  velocity and footing translation, for every velocity and translation, and `max(v_ref / ell, max |w|)` for footing
  rotations. Scaled unknowns `x_j / d_j` make every step below independent of units.
  *Amendment 6:* every scale lies in the range of 19.6.1. A value of 0 or outside it ends `no_candidate`, so "1 if the
  value is zero" no longer applies.
- **Literal zeros.** A homogeneous row (`g_i = 0`) with one non-zero entry fixes its unknown to zero. Mark that unknown,
  drop it from the other rows, and repeat until no homogeneous row with one remaining entry is left. The marked unknowns
  are set to the literal `0.0` before projection and stay zero, so those rows hold exactly. Fixed nodes are the common
  case.
- **Enforced rows (amendment 6, 19.6.4).** Before the literal zeros are sought, every stress or velocity coefficient of
  at most `TOL_COEFF_ROUNDING * u` times the largest such coefficient of its row is set to zero. The rows left are the
  enforced rows: they define the literal zeros, the reduced system, the projection and `kappa_eq`. `omega` is evaluated
  on the original rows. *Correction (19.6.6):* the coefficient of a footing rotation is a lever arm, a length, so it is
  multiplied by `1 / L_ref` before the two are compared. The rule then does not depend on the unit of length.
- **Reduced system.** The remaining rows and unknowns. `A_hat` is its matrix times `diag(d)`, with each row divided by
  its largest absolute entry.
- **Backward error.** `r = A x - g` and

  ```text
  omega = max_i |r_i| / ( sum_j |a_ij| d_j + |g_i| )
  ```

  over all rows, evaluated in double precision. A row with zero denominator must have `r_i = 0`. So each row holds up to
  `omega` times its own natural size: `x` solves exactly a system whose right side `g_i` moves by at most
  `omega (sum_j |a_ij| d_j + |g_i|)`. A componentwise form, with `|x_j|` in place of `d_j`, is **not** used: a homogeneous
  row whose entries are all rounding-small has residual equal to its denominator, and no solver field could pass.
- **Conditioning: a proved bound (amendment 1, item 6; replaces the frozen rule).** With `n_dep` the number of dependent
  rows **proved** below and `r = n_rows - n_dep`, let `sigma_r` be the `r`-th largest singular value of `A_hat`. The
  reported `kappa_eq` must be a **proved upper bound** on `sigma_max(A_hat) / sigma_r`: `kappa_eq >= sigma_max_upper /
  sigma_min_lower`, with `sigma_max_upper >= sigma_max(A_hat)` and `0 < sigma_min_lower <= sigma_r` each proved, and the
  perturbation and residual bounds used stated in the method report (15.9). An estimate, including an unbounded Lanczos or
  Ritz value, is not a bound and certifies nothing.
  - *Dependent rows* count, and their zero singular values are skipped, **only** when proved by one of:
    1. **shape-forced zeros**: after literal zeros a row has no remaining entry. Its right side must be zero; otherwise
       the system is inconsistent and fails at the recheck;
    2. **dense singular values on disjoint row blocks**: the rows are split into blocks whose column supports are
       pairwise disjoint, so the singular values of `A_hat` are the union of the blocks' values. Each block gets a dense
       singular value decomposition with a stated perturbation bound `delta`. A value counts as zero only when it is at
       most `TOL_RANK * sigma_max_upper`, and the smallest kept value minus `delta` exceeds `TOL_RANK * sigma_max_upper +
       delta`, so the factorisation error cannot move a value across the split. One block, the whole matrix, is allowed;
    3. **an explicit null-space basis**: `n_dep` left null vectors `Z` with stated bounds on `|Z^T A_hat|_2` and on the
       departure of `Z` from orthonormality, which together bound the skipped singular values by at most
       `TOL_RANK * sigma_max_upper`.

    *Amendment 6:* for a Lower, the combinations skipped by route 2 or 3 must also look like **identities**, `0 = 0`, up
    to what the rounding of the rows and of the stored coordinates explains (19.6.3). A small singular value does not show
    that: the load column can be small only because `S_ref` is large, and `TOL_RANK` is far above a rounding.
  - *Eigenvalue routes.* `A_hat A_hat^T` and `A_hat^T A_hat` are both allowed. Their non-zero eigenvalues are the
    `sigma_i^2`. `A_hat A_hat^T` has `n_dep` zero eigenvalues and `A_hat^T A_hat` has `n_unknowns - r`; a skipped count
    must match. A Ritz or eigenvalue residual gives `sigma_min_lower` only together with a proof that no unskipped
    eigenvalue lies below it: the full spectrum of a dense block, or a counted inertia of the shifted normal matrix. The
    report states the route, the shift `s > 0` and the count below it, which must equal the zeros skipped, and the bound
    must satisfy `sigma_min_lower^2 <= s - residual` with `s > residual` (fix round M1). A shift used on these singular
    matrices is **positive**.
  - *No proof, no number.* When no route proves `n_dep`, or no lower bound on `sigma_r` is proved within the checker's
    capacity, the checker writes a **capacity or conditioning refusal** (section 15.8) and no certificate. It never
    reports an estimated `kappa_eq`, and it never skips a row it has not proved dependent.
  237c reports `kappa_eq`, or the refusal, on every gate mesh before any gate is read.
- **Move.** `projection_move = max_j |x_P,j - x_j| / d_j`. *Correction of amendment 6 (19.6.6):* in a `support` query the
  footing velocities are also measured against the prescribed motion, `|V_P,c - V_c| / d*` for a translation and
  `L_ref |V_P,c - V_c| / d*` for a rotation, with `d* = max_f max(|d_u|, L_ref |d_w|)`, and the larger number counts. One
  fast body raises `v_ref`, and against `v_ref` alone a plate that does not move as prescribed is a rounding.

### 17.2 Equality acceptance

```text
tau_eq = TOL_EQ_ROUNDING_FACTOR * u,     u = 2^-53            (7.1e-15)

accept only if   omega <= tau_eq,   kappa_eq <= TOL_KAPPA_CAP   and   kappa_eq * omega <= TOL_FLOOR_MAX
```

The threshold is a rounding level. Evaluating a row of at most about 60 entries in double precision is accurate to a
few dozen `u` of its natural size whatever the conditioning, so `tau_eq` carries **no** `kappa` factor. Conditioning
enters the floor only (section 17.5): `kappa_eq` measures how far a rounding-level residual can move the value. The cap
is a number: `TOL_KAPPA_CAP = 1e8`, and with `omega <= tau_eq` it implies `kappa_eq * omega <= 7.1e-7`. `kappa_eq` is the
proved bound of section 17.1. A proved bound above the cap gives an estimate with `equality_ill_conditioned`; a bound that
cannot be proved gives a refusal (15.8), not an estimate; a system with `omega > tau_eq` gives
`equality_residual_above_floor`. No solver setting enters either test. The demonstration of section 18.3 reached
`omega` between 3e-17 and 7e-17 on solver fields.

*Amendment 6.* These tests stay, but they do not bound how far the value or the yield function can be from those of an
exact field, or what the unbalanced rest is worth. That is done by `load_defect` and `move_bound` for a Lower (19.6.3)
and by `rho_defect` for an Upper (19.6.2), each at most `TOL_FLOOR_MAX`; above it the result ends
`equality_ill_conditioned`. For a Lower `move_bound` decides before `TOL_KAPPA_CAP`, on large meshes also with the second
evaluation of 19.6.3.

### 17.3 Lower procedure

1. Check hashes, query, formulation, straightness and volumes. For ray forms the candidate `lambda` **is** `value`;
   recompute `resultant` from `sigma` with section 6 and compare it with the stored array within
   `TOL_VALUE_MATCH * S_ref * A_f` (moments with an extra `ell`). For `support`, recompute `value = d^T R` and compare
   within `TOL_VALUE_MATCH * |value|`. A mismatch is `value_mismatch`. *Amendment 6:* the ranges of 19.6.1 are tested
   first (`no_candidate`).
2. **Project.** `x = (lambda, sigma)`, or `sigma` for `support`. Rows: equilibrium, facet continuity, free and traction
   boundaries, symmetry rows with the set normal (section 5), and unrestrained footing resultants. Apply the literal zeros, then the minimum-norm
   correction of the scaled unknowns in `A_hat`, with iterative refinement until `omega` stops decreasing (at most five
   sweeps). Require `projection_move <= TOL_PROJECTION_MOVE`. An inconsistent system keeps its residual and fails at
   step 6. *Amendment 6:* it may also hide below `TOL_RANK`; the consistency rule of 19.6.3 refuses what it can see of it.
   The evaluation of `move_bound` and `load_defect` is chosen here, on the projected field, in the order of 19.6.3;
   `projection_move` counts its corrections.
3. Evaluate `g_ei = sqrt(J2) + alpha I1 - k` from **principal stresses**. If `max g / S_ref > TOL_CONE_ACCEPT`, stop with
   `cone_violation_too_large`.
4. **Repair inequalities** (clearance raised by amendment 6, 19.6.3), if any `g_ei > -(TOL_CONE_MARGIN + 2 eps) S_ref`,
   with `eps` the `move_bound` of the projected field, with a strictly admissible field `(sigma_int, value_int)`
   satisfying the same equalities and `g_int <= -max(TOL_INTERIOR_MIN S_ref, 2 m)`: `mu = max (g + m) / (g - g_int)`
   over the vertices with `g > -m`, `m = 2 (TOL_CONE_MARGIN + 2 eps) S_ref`,
   `sigma_new = (1 - mu) sigma + mu sigma_int`,
   `value_new = (1 - mu) value + mu value_int`. Require `mu <= TOL_REPAIR_MAX`.
5. `sigma_int = 0`, `value_int = 0` is available only when `b0`, `t0` and `F0` are all zero and every `k > 0`. Otherwise it
   must be supplied as `interior_sigma` and is itself projected by step 2 and checked. If none exists, the result stays
   an estimate with `no_interior_field`; an invalid one gives `interior_field_invalid`.
6. **Recheck the final field from scratch:** every literal-zero unknown is exactly `0.0` (else `literal_zero_violated`),
   `omega`, `kappa_eq`, every traction and resultant row, then `load_defect`, `move_bound` and the coefficient condition
   of 19.6.3 (else `equality_ill_conditioned`), and `g_ei <= -(TOL_CONE_MARGIN + 2 eps) S_ref` from principal stresses,
   with the `eps` of the final field (amendment 6; before, `g_ei <= 0`).

### 17.4 Upper procedure

1. As Lower step 1. The value is recomputed from the candidate with the formulas of sections 4.3 and 12.2 **without
   testing the domain**: `sqrt2 k |e|` or `k theta / (3 alpha)` per vertex, `k s` or `k o / (3 alpha)` per Bernstein
   coefficient. The domain is step 3's business. Stored `strain_rate` and `dissipation` arrays are ignored.
   *Amendment 6:* the ranges and the power of 19.6.1 are tested first (`no_candidate`); this comparison keeps the plain
   formulas, the certified value does not (step 6).
2. **Project.** `x = (v, V)`. Rows: fixed nodes, roller nodes with the set normal (section 5), rigid footprint, restrained components, `V = d` for
   `support`, `theta = 0` at every `alpha = 0` element vertex, and `n . c_B = 0` on every coefficient where `tau = 0`.
   Work normalisation is **not** a row (section 18.2, R9). Literal zeros and the scaled minimum-norm correction as in
   Lower step 2. Require `projection_move <= TOL_PROJECTION_MOVE`.
3. Compute `d_ei` and `c_B` with the checker's own operators, and the **signed** conditions

   ```text
   c~_ei = 3 sqrt2 alpha |e_ei| - theta_ei          each vertex with alpha > 0
   c~_FB = tau |c_t| - n . c_B                      each coefficient with tau > 0
   ```

   which are convex and positively homogeneous; admissible means `c~ <= 0`.

   **`D_scale` has one value per kind of condition, never a mixture (amendment 1, item 10).** A volume condition has the
   units of a strain rate (1/time) and a jump condition those of a velocity (length/time), so they are scaled separately:

   ```text
   D_scale_vol  = max( max over (e, i) of |D_ei|_F , v_ref / L_ref )     strain-rate units; |D|_F^2 = |d_diag|^2 + (d_xy^2 + d_yz^2 + d_zx^2)/2
   D_scale_jump = max( max over (F, B) of |c_B| ,    v_ref )             velocity units; Euclidean norm of the coefficient vector
   rho_flow      = max(0, max c~_ei) / D_scale_vol
   rho_jump_cone = max(0, max c~_FB) / D_scale_jump
   ```

   The floors `v_ref / L_ref` and `v_ref`, with the `v_ref` of the same field, are amendment 6 (19.6.2): the largest
   strain rate or jump may be rounding or solver noise. A ratio whose scale is zero is `0` when no condition of that
   kind is violated and `+infinity` when one is (amendment 6; the frozen text said `0`). Wherever a `D_scale` appears
   below, it
   is the scale of the condition's own kind. If either ratio exceeds `TOL_FLOW_ACCEPT`, stop with
   `flow_violation_too_large`.
4. **Repair inequalities** only by an admissible construction. `pi` and `pi_J` are `+infinity` outside their domains, so a
   finite dissipation charge is not a repair. Let `m = TOL_CONE_MARGIN * D_scale` (per kind) and `P` the conditions with
   `c~ > m`.
   - If `P` is empty, nothing is repaired. This is always the case for von Mises: after projection no inequality remains.
   - Otherwise blend with a supplied field `(v_int, V_int)` (`interior_element_velocity` or `interior_velocity`, with
     `interior_footing_velocity`), projected by step 2 with its own scales. It must have `D_scale_int > 0` for each kind
     that has a condition in `P`, satisfy `c~_int <= m_int` at every condition and
     `c~_int <= -TOL_INTERIOR_MIN * D_scale_int` (same kind) at every condition of `P`,
     else `interior_field_invalid`. Then `mu = max over P of c~ / (c~ - c~_int)`, `x_new = (1 - mu) x + mu x_int`,
     `mu <= TOL_REPAIR_MAX`. By convexity each condition of `P` ends at or below 0 and every other one at or below its
     margin.
   - Conditions that the rows force to zero, such as a vertex of an element with two fixed facets or a coefficient
     between two rigidly moving facets, have `c~ = 0` to rounding, are never in `P`, and need no clearance.
   - A producer can obtain an interior field by maximising one bounded slack per condition, then re-raising the slacks
     still at zero while holding the others, until none moves: the result lies in the relative interior.
   - If no interior field is supplied, the result stays an estimate with `no_admissible_correction`.
5. Require `W1 >= TOL_WORK_MIN * W_scale` and `W1 > 0` for ray forms, with `W_scale` the sum of absolute work terms;
   otherwise `work_nonpositive`. *Amendment 6:* the final field also meets rules 2 and 3 of 19.6.1, otherwise
   `no_candidate`.
6. `D = sum (V_e/4) pi(d_ei) + sum (A_F/6) pi_J(c_B)`. Ray forms: `U = (D - W0) / W1`, so no exact normalisation is needed.
   `support`: `U = D - W0`. *Amendment 6:* for the certified value, `pi` and `pi_J` are replaced by `psi` of 19.6.2,
   `max(k theta / (3 alpha), sqrt2 k |e|)` for `alpha > 0`, which never credits a missing dilation.
7. **Recheck the final field from scratch:** every literal-zero unknown exactly `0.0` (else `literal_zero_violated`),
   `omega`, `kappa_eq`, all conditions of step 2,
   `c~ <= TOL_CONE_MARGIN * D_scale` (per kind) at every `alpha > 0` condition, and `U`. *Amendment 6:* and
   `rho_defect <= TOL_FLOOR_MAX` (19.6.2), else `equality_ill_conditioned`.

*Amendment 2.* A result that declares an apex face `Z` changes steps 2, 3, 4, 6 and 7 as section 19.2.1 states: exact
rows for `Z` join the projection, and `Z` leaves the repair set, the interior clearance test and the inequality recheck.
A result without `Z` follows the steps above unchanged.

### 17.5 What "certified" means

A **certified bound** means all of the following held for the final field `x_c`, as evaluated in double precision by the
independent checker:

1. every affine row holds with residual at most `omega (sum_j |a_ij| d_j + |g_i|)`, `omega <= tau_eq`, and the rows of
   literal zeros hold exactly;
2. every inequality passes on the final field: Lower `g <= -(TOL_CONE_MARGIN + 2 move_bound) S_ref` (amendment 6); Upper
   `c~ <= TOL_CONE_MARGIN * D_scale`, with the
   `D_scale` of the condition's kind (17.4 step 3). The margin is a
   rounding allowance for evaluating the cone, a few thousand `u` of the field's size, and is unrelated to the floor.
   No flow or jump condition is merely charged for: what the margin lets through must pass **and** is charged in full by
   `rho_defect` (19.6.2);
3. the value is the theorem's value for `x_c`, recomputed by the checker;
4. the reported `floor = max(FLOOR_MIN_REL, kappa_eq * omega_eq, rho_defect) * |value_certified|` **bounds** how far the
   exact claim can lie from the value (amendment 6, which replaces a first-order estimate that omitted a norm factor).
   Both statements are about the body of the stored doubles, and each measures the final field itself, whether or not it
   lies on any affine set. For a Lower, no mechanism within the speed cap of 19.6.3, a speed ratio of at most
   `TOL_SPEED_CAP`, needs less than `value_certified - floor`. For an Upper, no admissible stress within the stress cap of
   19.6.2, a mean part of at most `TOL_STRESS_CAP * reference_stress`, carries more than `value_certified + floor`. The
   certificate states `reference_stress`, and an Upper its own `speed_ratio`, so that a bracket can replace each cap by
   what the partner really needs (15.6).

It is **not** an interval-arithmetic proof: the allowances for rounding are derived bounds, not computed enclosures.
"Rigorous" means rigorous up to this floor for the stated idealisation, the two caps included. The caps are not
technicalities. Without the first an Upper can miss an infinite exact value, and without the second a Lower can lie above
the exact load of the stored doubles by a finite amount, 13% in the example of section 13: there the value belongs to
the body one meant, whose rollers are parallel, and the certificate does not say more. When no combination of rows was
skipped by a numerical proof, no non-zero coefficient was dropped and every roller facet lies on its set normal, the
Lower claim holds without its cap (19.6.3, second theorem).

### 17.6 Outcome codes and negative fixtures

Reason codes: `no_candidate`, `hash_mismatch`, `query_mismatch`, `formulation_not_admitted`, `formulation_not_applicable`,
`curved_element`, `degenerate_element`, `boundary_violation`, `projection_move_too_large`, `equality_residual_above_floor`,
`equality_ill_conditioned`, `cone_violation_too_large`, `no_interior_field`, `interior_field_invalid`, `repair_too_large`,
`flow_violation_too_large`, `no_admissible_correction`, `work_nonpositive`, `value_mismatch`, `unsupported_domain_claim`,
`literal_zero_violated`.

*Amendment 6* adds no reason code. `equality_ill_conditioned` now also means that `move_bound`, `load_defect`,
`rho_defect` or the coefficient condition of 19.6.3 is above its limit: the final field leaves open more than a
certificate may carry. `no_candidate` also means a value, scale or power outside 19.6.1. `cone_violation_too_large` also
covers a final Lower field without its clearance. In the recheck the order is: literal zeros, `omega_eq`, conditioning
with `move_bound`, `load_defect` or `rho_defect`, inequalities. *Correction (19.6.6):* `projection_move_too_large`, or
`repair_too_large` when a repair was made, also means that the final value differs from the candidate's by more than 17.7
allows. That is tested last, on a field that passes everything else.

`tests/data/limit/negative_fixtures.json` lists the fixtures for every false-green item of the harness and every row of
ADR 11.5 (the test maps each ADR row to its fixtures). `stage` is `schema` (the format validators refuse it), `checker`
(the full procedure must end as an estimate with the **one** `expect` code), `certify` (a positive companion, amendment
2), `refusal` (the procedure must end in a conditioning refusal whose `stage` is `expect`, amendment 6) or
`final_check`. Each checker fixture is built so that every earlier step passes: the stored value or resultant is that of
the mutated field unless the defect is the value itself, and the contract test asserts that the named defect is present.
A `final_check` fixture goes straight to the recheck, **without projection**, and must be refused with
`equality_residual_above_floor`: one equilibrium row sits at three times `tau_eq` in the `omega` of section 17.1, with
`S_ref = 1`.

The jump fixture uses the ADR 10.2 pattern on a strictly dilating field with no equality rows: one side of an interior
plane opens by `delta n` at element vertices only, so every nodal jump is admissible and the edge Bernstein coefficients are
`-delta n`. A checker that tests jumps only at facet nodes passes it.

Fixtures added by amendment 1 (item 9):

- `normal_jump_isochoric` replaces `normal_jump_one_node`, which also broke isochory. It moves one mid-edge node of one
  element along `grad L_a x grad L_b`, the direction orthogonal to both vertex gradients of its edge `(a, b)`. Then
  `theta` stays zero at all four vertices (section 3.3), no boundary row is touched, and the only violated equality is the
  normal jump `n . c_B = 0` on the two interior facets through that edge;
- `vm_jump_opening` translates one side of an interior plane of the von Mises cube rigidly, so every Bernstein coefficient on
  that plane **opens** (`n . c_B > 0`) with no strain and no boundary row touched. A checker that reads the von Mises jump
  condition as the cone `n . c_B >= tau |c_t|` with `tau = 0`, instead of the equality of section 12.3, passes it;
- `restrained_footing_component` adds `delta y e_z` to the plate-shear field of a problem whose query restrains the
  plate's `uz`. The field stays isochoric, zero on the fixed base and rigid on the footprint with `V_uz = delta`, so the
  only violated row is the restrained component `V_uz = 0`.

Each expects `projection_move_too_large`.

Fixtures added by amendment 6: `tilted_roller` (19.6.2), and four on the problem `vm_roller_tension`, a block under
tension between two rollers, whose walls the mutation `lean_walls` makes lean by `slope` and twice `slope`. The field
satisfies every row to rounding and the value is `2 k`; the exact load of the stored doubles is `sqrt3 k`.
`leaning_rollers`, `leaning_rollers_more` and `leaning_rollers_flat_layer`, where the second evaluation would decide,
end in a refusal at `dependent_rows`. `leaning_rollers_unseen` leans less than the screen of 19.6.3 can see. It
**certifies**, and shows what the speed cap in the claim is for.

### 17.7 Scaled metrics

`L_ref` is the bounding-box diagonal.
`S_ref = max(max k, max |sigma|, max |t0|, |value| max |t1|, L_ref max(|b0| + |value| |b1|), max_f |F_f| / A_f)`, using the
components of `sigma` for Lower and omitting that term for Upper. For `support`, the `|value|` terms are absent.
*Amendment 6:* `|b0|`, `|b1|` and `|F_f|` are Euclidean norms, with `F_f` as in 19.6. The maximum also runs over
`max_f |M_f| / (A_f L_ref)`, with `M_f` the moment part of the same resultant, and for `support` over
`|value| / sum_f A_f (|d_u| + L_ref |d_w|)`, because a support value is a power and measures a stress only through the
prescribed motion. `reference_stress` is the executable form.

`checks` holds these keys, `null` where not applicable. Diagnostics of the candidate before projection: `rho_div`
(`|div sigma + b|_inf h_e / S_ref`), `rho_jump`, `rho_bc`, `rho_resultant` (force over `S_ref A_f`, moment over
`S_ref A_f ell`). Final-field values: `projection_move`, `omega_eq`, `kappa_eq`, `tau_eq`, `rho_cone`, `repair_mu`,
`straightness_max`, `rho_flow`, `rho_jump_cone`, `work_reference`.

A `certified_bound` must show, as finite numbers within their limits: `omega_eq <= tau_eq`; `tau_eq` equal to section
17.2's value; `1 <= kappa_eq <= TOL_KAPPA_CAP` with `kappa_eq * omega_eq <= TOL_FLOOR_MAX`;
`projection_move <= TOL_PROJECTION_MOVE`; `repair_mu <= TOL_REPAIR_MAX`; `straightness_max <= TOL_GEOM_STRAIGHT`. Lower:
`rho_cone = max g / S_ref <= 0`. Upper: `rho_flow <= TOL_CONE_MARGIN`; for the jump formulation
`rho_jump_cone <= TOL_CONE_MARGIN`; for ray forms `work_reference = W1 > 0`. And
`floor == max(FLOOR_MIN_REL, kappa_eq * omega_eq) * |value_certified|`. `certified_check_failures` is the executable form.
*Amendment 2:* `checks` also holds `rho_apex` (19.2.1 items 6 and 9), `null` unless the result declares `Z`.

*Amendment 6:* `checks` also holds `move_bound` and `load_defect` (19.6.3; `null` for an Upper), `rho_defect` (19.6.2 for
an Upper, 19.6.3 for a Lower), `reference_stress`, the `S_ref` of the final field and value, and `speed_ratio` (`null` for
a Lower), how fast the Upper's final field moves against its load:

```text
speed       = max( 2 max_a |v_a|_2 ,  max_f |u_f|_2 ,  L_ref max_f |w_f|_2 )            over every nodal value, every element's own for the jump formulation
speed_ratio = F_ref speed / W1   (ray forms, F_ref of 19.6.3)        speed / max_f max( |d_u|, L_ref |d_w| )   (support)
```

The factor 2 is the largest sum of the absolute P2 shape functions on a tetrahedron (19.6.3). A `certified_bound` must
show, besides the limits above: `|value_certified|` and `reference_stress` in the range of 19.6.1;
`0 <= rho_defect <= TOL_FLOOR_MAX`; for an Upper, a finite `speed_ratio >= 1`; for a Lower,
`2 kappa_eq omega_eq <= move_bound <= TOL_FLOOR_MAX`, `rho_cone <= -(TOL_CONE_MARGIN + 2 move_bound)` in place of
`rho_cone <= 0`, `0 <= load_defect <= rho_defect`, and for the ray forms `rho_defect` equal to
`max( move_bound * max(1, |value_candidate| / |value_certified|), load_defect )` (19.6.3). The floor rule becomes
`floor == max(FLOOR_MIN_REL, kappa_eq * omega_eq, rho_defect) * |value_certified|`.

*Correction of amendment 6 (19.6.6).* A certificate speaks about the submitted field (`TOL_PROJECTION_MOVE`, 17.8), so its
value has to be that field's, up to what the projection and the repair explain:

```text
|value_certified - value_candidate| / |value_candidate|  <=  TOL_VALUE_MATCH + 100 (projection_move + repair_mu)
```

Otherwise the result is an estimate (17.6). The checker reports the difference on the left for every result whose final
value it computed; a reader finds both values in the certificate. The factor 100 is a constant of this rule. A repair blends
the candidate with the interior field, so it moves a Lower with a zero interior field by exactly `repair_mu`, and an Upper by at
most `repair_mu` times the excess of the interior field's own value. The largest quotient on the stored records of version
0.1.0 is 28 for a repaired Upper, on 161 of them, and 1 for a Lower; without a repair the value moved by at most 4.3e-10.

### 17.8 Named tolerances

Values are provisional until 237c and 237d calibrate them on the exact cases. A value changes only by amendment, with
evidence, and **never to rescue a run**.

| Name | Value | Rationale |
|---|---|---|
| `TOL_GEOM_STRAIGHT` | 1e-9 | Relative to `h_e`. Admits meshes written with 12 significant digits at `L/h` up to 1e3 |
| `TOL_GEOM_VOLUME` | 1e-10 | `V_e >= tol h_e^3`. A regular tetrahedron has 0.118; below this, gradients amplify rounding by 1e10 |
| `TOL_GEOM_PLANE` | 1e-9 | Normal deviation and offset, relative to `L_ref` |
| `TOL_GEOM_NORMAL` | 1e-12 | Amendment 6. A computed facet normal has unit length to a few `u`; a larger departure means that its area under- or overflowed (19.6.4) |
| `TOL_RANGE_MIN` | 1e-30 | Amendment 6. Smallest reference magnitude, and smallest power of an Upper value against its references: every square and product of section 17 then stays a normal number (19.6.1). Also the smallest longest edge of an element, relative to `L_ref` |
| `TOL_RANGE_MAX` | 1e30 | Amendment 6. Largest reference magnitude (19.6.1) |
| `TOL_LENGTH_RATIO` | 1e3 | Amendment 6. Largest ratio between `length_scale` or a footing lever arm and `L_ref`, and between `L_ref` and `length_scale` (19.6.1) |
| `TOL_RANK` | 1e-10 | Separates numerical zero singular values of row-scaled operators from the smallest real ones |
| `TOL_LOAD_BALANCE` | 1e-12 | Amendment 6. Largest part of the reference load or of the right side that a skipped combination of Lower rows may hold, relative to that load (19.6.3). Rounding leaves 1e-15 on the stored cases |
| `TOL_EQ_ROUNDING_FACTOR` | 64 | Multiple of `u` in `tau_eq`. A row has at most about 60 entries, so its evaluation error is about that many `u` of its natural size |
| `TOL_DD_ROUNDING_FACTOR` | 256 | Amendment 6. Multiple of `u^2` in the second evaluation of `move_bound` (19.6.3), where the derived errors add up to at most 116 |
| `TOL_COEFF_ROUNDING` | 64 | Amendment 6. Multiple of `u`, relative to its row's largest, below which a stress or velocity coefficient is rounding only (19.6.4). A normal of a well-shaped facet is accurate to about `10u` |
| `TOL_STRESS_CAP` | 1e3 | Amendment 6. Largest mean stress, in units of `S_ref`, for which the Upper's floor is stated (19.6.2). `S_ref` is `reference_stress` in the certificate. The `S_ref` of the stored results is at most 2.6 times their value |
| `TOL_SPEED_CAP` | 1e3 | Amendment 6. Largest speed ratio of the mechanisms for which the Lower's floor is stated (19.6.3): the fastest point against the mean speed at which the reference load works. It lies between 2.0 and 19.8 on 342 stored Uppers. The mechanisms that live on rounding need 1e12 and more |
| `TOL_FLOOR_MAX` | 1e-6 | Largest floor a certificate may carry, relative to its value: `kappa_eq * omega`, and since amendment 6 the proved `move_bound`, `load_defect` and `rho_defect` |
| `TOL_KAPPA_CAP` | 1e8 | Largest `kappa_eq` certified. With `omega <= tau_eq`, `kappa_eq * omega` stays below 7.1e-7. Measured 45 to 190 on the demonstration meshes. Since amendment 6 `move_bound` decides earlier for a Lower on large meshes (19.6.3) |
| `TOL_PROJECTION_MOVE` | 1e-6 | A certificate speaks about this candidate. A larger move means a different field |
| `TOL_VALUE_MATCH` | 1e-6 | The result's value must be the value of its own field. Catches normalisation and quadrature faults |
| `TOL_CONE_ACCEPT` | 1e-6 | Largest scaled yield violation worth repairing |
| `TOL_CONE_MARGIN` | 1e-12 | Clearance over eigenvalue rounding, a few thousand `u` of `S_ref`, or of `D_scale` for Upper conditions. Unrelated to the floor |
| `TOL_INTERIOR_MIN` | 1e-6 | A strictly admissible field must clear yield by this, so `mu` stays small |
| `TOL_REPAIR_MAX` | 1e-3 | A repair may not move the value by more than about 0.1% |
| `TOL_FLOW_ACCEPT` | 1e-6 | Flow-rule and jump-cone analogue of `TOL_CONE_ACCEPT`, for inequality conditions only |
| `TOL_WORK_MIN` | 1e-12 | `W1` must be meaningfully positive against its own terms |
| `TOL_FEAS_OK` | 1e-9 | Least-squares residual indistinguishable from zero at this scale |
| `TOL_FEAS_LOCKED` | 1e-6 | Three decades above `TOL_FEAS_OK`, so solver accuracy cannot move a verdict across the band |
| `TOL_MONOTONE` | 1e-6 | Allowance for certified floors in the refinement checks of section 13 |
| `FLOOR_MIN_REL` | 1e-12 | Smallest floating-point floor ever reported |
| `TOL_CASE_ONE_SIDED` | 1e-6 | Allowance in one-sided case assertions, for floors only |
| `TOL_CASE_EXACT_GAP` | 1e-6 | Certified gap allowed where both exact fields lie in the discrete spaces |
| `MAX_GAP_STRIP` | 0.05 | Requirement: resolves `(2 + pi) cu` to about 2.5% either side on the listed finest mesh. Owner accepted (OD1) |
| `MAX_GAP_PRANDTL` | 0.10 | Requirement for the frictional strips, whose fans are wider and less resolved. Owner accepted (OD1) |
| `MAX_GAP_3D_VM` | 0.30 | **P4 exit target, not a P0 gate (amendment 3, OD5):** the certified gap that adaptive true-3D von Mises must reach at a fixed budget. A bracket this wide places the collapse load within 15% of its midpoint, the resolution at which a 3D bracket can still check a finite-element capacity. Owner accepted the value (OD1); until amendment 3 it was the P0 limit on mesh 5 |
| `MAX_GAP_3D_DP` | 0.50 | **P4 exit target, not a P0 gate (amendment 3, OD5):** the certified gap that adaptive true-3D Drucker-Prager must reach at a fixed budget, for each angle: within 25% of the midpoint, the coarsest resolution at which a frictional 3D bracket still says whether a capacity is plausible. Owner accepted the value (OD1); until amendment 3 it was the P0 limit on mesh 5, where a 30-degree miss followed OD2 |

### 17.9 Status terms

| Term | Values and meaning |
|---|---|
| `solver_status` | `solved`, `almost_solved`, `primal_infeasible`, `dual_infeasible`, `time_limit`, `iteration_limit`, `numerical_error`, `not_run` |
| `classification` | `certified_bound`: passed this checker. `estimate`: everything else, with reasons |
| Inadmissible | Any estimate. It cannot satisfy a gate |
| Bracket `status` | `bracket`: `L <= U`. `order_within_floor`: `U < L <= U + floors`. `contradiction`: `L > U + floors`, which **stops the program**. *Amendment 6:* the floors are `floor_lower` and `floor_upper` of 15.6. `not_comparable` *(correction, 19.6.6)*: `U < L <= U + floors`, and `floor_lower > TOL_FLOOR_MAX \|L\|` or `floor_upper > TOL_FLOOR_MAX \|U\|`. The two claims speak of different mechanisms or stresses, and the pair confirms and refutes nothing |
| Gap | `(U - L) / ((U + L) / 2)`, `null` unless `L > 0` and the status is `bracket` |
| Feasibility `status` | section 11.1 |

`primal_infeasible` for Lower or Upper, and `dual_infeasible`, are recorded as results. Write `[L, U]` only for a certified
bracket. Otherwise write `estimate: L=..., U=...`. Report `domain_claim`, criterion, `flow_rule` and interface law with
every result.

**Case lines.** `evaluate_case(case, certificates, results, feasibility, methods, *, brackets, refusals, operator_work)` in
`tests/test_limit_contract.py` is the executable meaning of `assert`, `gate` and `record`. `methods` are the method
reports of section 15.9 and `refusals` the records of section 15.8 (amendment 1); `brackets` and `refusals` are keyword
arguments.

- Records are matched to meshes through `problem_hashes.json`, so a record of another case or mesh counts as missing.
- Every record used is validated against the problem built from the case: each certificate with its result document
  (`validate_certificate`), each feasibility record (`validate_feasibility`), and each bracket record supplied
  (`validate_bracket`). An invalid record is listed, excluded, and keeps the case from passing.
- Only gate-admissible records count; `schema-fixture` and `procedure-demo` never do. A gate certificate counts only with a
  valid method report bound to it (15.9); an invalid report is listed as an invalid record.
  *Amendment 6:* a record that names a withdrawn checker version is an invalid record (15.6).
- A refusal (15.8) is validated against its result document. When a mesh and formulation have no gate-admissible
  certificate and a refusal from a gate checker, the item fails with cause `refused`, which is never withholdable.
- Bracket status and gap are **recomputed** from the two gate-admissible certificates with section 17.9's rules. A bracket
  record is checked, never trusted, and is not needed.
- `gate kinematic_status <status>` without a mesh checks every listed mesh; with `mesh i` it checks mesh `i` only
  (amendment 3). The eight `upper_gate_3d` cases use the second form for meshes 0 to 4; no other case changed.
- Every `formulation` line binds: a Lower item holds for each Lower formulation, an Upper item for each Upper formulation,
  a pair item for each pair, and `control` lines bind nothing. Assertions hold on every listed mesh.
- For `gap_le`, status `order_within_floor` counts as gap 0 **only in an `exact_on_mesh` case**, where both exact fields lie
  in the discrete spaces; elsewhere it fails the item. `contradiction` fails the case and sets `stop_program`.
  *Correction of amendment 6 (19.6.6):* gap 0 also needs `floor_lower + floor_upper <= limit (L + U) / 2`, with the limit
  of the line; otherwise the item fails with cause `not_comparable`. The status `not_comparable` fails the item in every
  case class, never counts as gap 0 and does not stop the program. The verdict lists each such pair under
  `not_comparable` with its mesh, formulations, values and floors, also when only a `record` line reads it, and
  `evaluate_program` names the cases.
- Floors are not added to one-sided assertions: `TOL_CASE_ONE_SIDED` is the allowance for them.
- *Amendment 6:* a case of class `operator_work` has no problem hash and no records, and its line `gravity_work_eq <tol>`
  reads the keyword `operator_work`, `{operator name: {mesh: work}}`: on every mesh of the case and for every operator
  given, or one placeholder when none is given, it passes when `|work - target| <= tol |target|`, and it fails with cause
  `missing` when there is no work and `violated` otherwise.
- Each failed item carries a cause (`missing`, `unchecked`, `unproved`, `ill_conditioned`, `estimate`, `refused`,
  `violated`, `order_within_floor`, `not_comparable`, `no_gap`, `contradiction`), with the meanings and the order of 11.3
  and 15.8 as amended by 19.6.5. The verdict sets `claim_withheld` when every failure is withholdable under OD2 (section 11.3), and
  `p0_blocking` otherwise. `evaluate_program(verdicts, required)` reports `stop_program`, `p0_open`, the blocking and
  missing cases, the cases with refused items, and the withheld claims.

## 18. Decision record

### 18.1 Accepted owner amendments

The owner accepted A1 to A4 for ADR 237 on 2026-11-18, and decided OD1, OD2, OD3, OD4 and OD5 on 2026-11-19 (OD3 and OD4
recorded by amendment 2, OD5 by amendment 3), OD6 on 2026-12-15 and OD7 on 2026-12-23 (both recorded by amendment 4), and OD8 on 2026-12-24 (recorded in amendment 6). The `OD` ids are this contract's; they are not the ADR's working defaults O1 and O2.

| Id | Amendment | In this contract |
|---|---|---|
| A1 | True-3D locking gate. Continuous P2 is a tested control, not an assumed element | Sections 8, 10, 11 |
| A2 | Whole-facet jump checks. P2 jumps are quadratic | Section 12 |
| A3 | `domain_claim` per bound. A bracket claims only what both bounds support | Section 14 |
| A4 | Certificate repair only by an admissible construction | Sections 17.3, 17.4 |
| OD1 | Keep the disclosed gap limits and gate meshes: `MAX_GAP_STRIP` 0.05, `MAX_GAP_PRANDTL` 0.10, `MAX_GAP_3D_VM` 0.30, `MAX_GAP_3D_DP` 0.50. They close from this review-fix revision, with the chronology of section 18.3. A miss is a real P0 failure. OD5 later moved the two 3D limits out of P0 | Sections 11.2, 16.4, 17.8 |
| OD2 | After the box correction, a 3D Drucker-Prager miss at 30 degrees withholds that 3D claim and is recorded by angle and wall type. Exact-formulation failures still stop P0 | Section 11.3 |
| OD3 | 2026-11-19, after strip results were seen (disclosed in 19.2.2): continuous P2 (`upper.p2c-vertex.v0`) is a non-binding `control` on the two Tresca strip cases too, so the jump pair alone decides those gates. The Prandtl thin slabs are not covered; OD7 later covered the cohesion one | Section 19.2.2; `tests/limit_cases.txt` |
| OD4 | 2026-11-19: confirms R12. A checker capacity or conditioning failure is not an OD2 miss; it keeps P0 open | Sections 11.3, 15.8, 19.2.1 item 5 |
| OD5 | 2026-11-19, after mesh-4 and mesh-5 results were seen (disclosed in 19.3): the true-3D P0 gate is the kinematic test, a certified Upper and a certified bracket on meshes 0 to 4 with monotonicity along `(0, 4)`. Mesh 5 gates nothing in P0 and stays as evidence. `MAX_GAP_3D_VM` 0.30 and `MAX_GAP_3D_DP` 0.50 keep their values as P4 exit targets for adaptive true-3D. ADR kill criterion K1 is judged at P4, not at P0 exit. Supersedes OD1 for the two 3D limits and the 3D gate meshes only | Sections 11, 11.2, 11.3, 17.8, 18.3, 19.3; `tests/limit_cases.txt` |
| OD6 | 2026-12-15 (UTC), after the checker refused the fixed-wall `phi = 10` mesh-5 Lower and after mesh-3 and mesh-5 results were seen (disclosed in 19.4.1): two nodes of `upper3d_phi10_d` move by 9.3e-7 onto their neighbours' line. Approved then as a commit on a WP branch, and taken into this contract by amendment 4, which the owner accepted on 2026-12-23. Supersedes OD1's closed gate meshes for that one file | Sections 11, 11.2, 15.2, 19.4.1; `problem_hashes.json` |
| OD7 | 2026-12-23, after the gate mesh was certified (disclosed in 19.4.2): `upper.p2c-vertex.v0` is a non-binding `control` on `dp_prandtl_cohesion_thin_slab`. `dp_prandtl_surcharge_thin_slab` is not covered. `MAX_GAP_PRANDTL` is unchanged | Section 19.4.2; `tests/limit_cases.txt` |
| OD8 | 2026-12-24, after results (disclosed in 19.6.6): accepts rulings R15 and R16 as written. A certified Lower claims its value under the speed cap `TOL_SPEED_CAP`, and the correction made after the review of checker version 0.3.0 stands. No rule, tolerance, gate line, gap limit or gate mesh changes with the acceptance | Sections 18.2, 19.6 |

### 18.2 Orchestrator P0 rulings

These are orchestrator rulings for P0. R1 to R8 were recorded on 2026-11-18, R9 to R11 on 2026-11-19, R13 and R14 on
2026-12-23. **They are not owner decisions**, except where the owner confirmed one: R12 (OD4), and R15 and R16 (OD8). R15 and R16
were proposed on 2026-12-24 by the authors of the repairs they record.

| Id | Ruling | In this contract |
|---|---|---|
| R1 | Versioned formulation ids, with cases that do not change meaning | Section 8 |
| R2 | `upper.p2d-jump-bernstein.v0` is the P0 Upper formulation; `upper.p2c-vertex.v0` stays a control | Sections 8, 12 |
| R3 | The true-3D set: `phi = 0, 10, 20, 30`, fixed and roller walls, non-structured meshes at three or more sizes, rank, residual and certified quality | Section 11; `upper_gate_3d` cases |
| R4 | Restrained footing components | Sections 6, 7 |
| R5 | Strip gate: maximum gap, fixed `x` and `z` walls, extents of at least `1.5 B` and depth `B / sqrt2`, and the box lemma. Here `z` is the depth axis and `1.5 B` is measured from the centreline | Section 16.4 |
| R6 | Zero extension may also serve a Lower bound when weightless with free walls; zero is an interior Lower field only without fixed loads | Sections 14, 17.3 |
| R7 | Certificate order: affine projection, inequality repair, full recheck; equality acceptance at rounding level | Section 17 |
| R8 | Gravity set: exact shear layer as the zero-gravity killer, exact weighted Drucker-Prager column, von Mises column as a two-sided sandwich only | Section 16.5 |
| R9 | The Upper work normalisation is not a projection row, unlike ADR 11.2 step 3: the value is `(D - W0) / W1`, so no exact normalisation is needed, and a row would only move the field | Section 17.4 |
| R10 | Equality acceptance is row-normwise with literal zeros, `tau_eq` carries no `kappa` factor, and `TOL_KAPPA_CAP` replaces the ADR's `TOL_EQ_CAP` | Sections 17.1, 17.2 |
| R11 | Per-angle Drucker-Prager boxes; a certified Upper at every size with the gap trend recorded; kinematic verdicts written by the checker from a witness | Section 11 |
| R12 | A checker capacity or conditioning failure is not an OD2 miss; it keeps P0 open. Orchestrator ruling of 2026-11-19, **confirmed by the owner the same day as OD4** (18.1; recorded by amendment 2) | Sections 11.3, 15.8 |
| R13 | 2026-12-23, after results and after a review that refused to admit checker version 0.2.0 (disclosed in 19.6): ranges, the Upper's `rho_defect` and `psi`, the Lower's `move_bound` and clearance, geometry, witness, gate and evaluator rules, and the withdrawal of checker versions 0.1.0 and 0.2.0; and, after an independent check of the proofs, the repairs A6-1 to A6-6. Two of its rules relax a refusal. No gate line, limit, gate mesh or case value changes | Section 19.6 |
| R14 | 2026-12-23, after two stored mesh-5 Lowers had been seen to miss the first form of R13's move bound (disclosed in 19.6.6): the Lower's `eta` gets a second evaluation in double-double arithmetic, used only when the first exceeds `TOL_FLOOR_MAX`. No limit changes | Sections 15.9, 19.6.3 |
| R15 | 2026-12-24, **accepted by the owner the same day as OD8** (18.1), after a second independent check of the proofs and with every stored result in view (disclosed in 19.6.6): the certified Lower claim gets a speed cap, `TOL_SPEED_CAP` 1e3, as the Upper claim has a stress cap, and in return needs no premise; `load_defect` and `speed_ratio` in `checks`, `identity_ratio` and `load_defect_double` in method reports, a stretched `floor_lower` in brackets, and the smallest element. No gate line, gap limit, gate mesh, case value or existing tolerance changes | Sections 7, 13, 15.6, 15.9, 17.5, 17.7, 17.8, 19.6.1, 19.6.3 |
| R16 | 2026-12-24, **accepted by the owner the same day as OD8** (18.1), after a second review found a false certificate of checker version 0.3.0 (disclosed in 19.6.6): the gap to the prescribed motion of a `support` query spelled out, `not_comparable`, the limit on the change of value, two limits of the method report, the weight of a rotation, and the withdrawal of version 0.3.0. All of them tighten, except the weight of a rotation, which makes a rule independent of the unit of length and which version 0.3.0 already applied. No gate line, gap limit, gate mesh, case value or tolerance changes | Sections 11.3, 15.6, 15.9, 17.1, 17.6, 17.7, 17.9, 19.6.2, 19.6.4, 19.6.5 |

### 18.3 Evidence notes and chronology

All values here are **estimates**, from runs of 2026-11-18 and 2026-11-19 with Clarabel 0.11.1, unless marked as a probe.
None is a certified bound: the demonstration below is not the independent checker. The exception is the amendment-3
table, whose `certified_bound` entries come from the WP-237d checker; no gate has accepted them.

**Chronology of the limits and gate meshes (ADR 18.2 item 4).** The ADR asks for each limit before the first solve of its
case. That did not happen, and the record says so:

| When | Event |
|---|---|
| `7909baa4e`, 2026-11-18 | First contract. No gap limit and no `gate` line. The strip meshes had depth along `y` |
| 2026-11-18, uncommitted | Estimates on the strips and the 3D gate, listed below with mesh indices of the present cases |
| `32c5a1842`, 2026-11-18 | The four `MAX_GAP_*` limits and every `gate` line first appear, **in the same commit** that records those estimates. The Drucker-Prager strips gained `mesh 64 1 32` as gate mesh 3, while their estimates are on mesh 2 |
| This revision, 2026-11-19 | Review-fix round. The Drucker-Prager 3D gate meshes are replaced by per-angle boxes (section 11) because the old box did not hold the mechanism scale. No solve has been run on any of the new meshes. The owner accepted the limits and gate meshes as disclosed (OD1); they are **closed** from this revision |
| Amendment 3, 2026-11-19 | After the mesh-4 and mesh-5 results on `upper3d_{fixed,roller}_phi00` below had been seen, the owner moved the true-3D gate off mesh 5 and made `MAX_GAP_3D_VM` and `MAX_GAP_3D_DP` P4 exit targets with unchanged values (OD5, section 19.3). The closure stated in the row above therefore did not hold for the 3D gate. The strip and Prandtl limits and gate meshes did not move |
| Amendment 4, 2026-12-23 | After results on both had been seen, the owner approved a 9.3e-7 shift of two nodes in the `phi = 10` mesh-3 fixture (OD6, given on 2026-12-15) and made continuous P2 a control on the cohesion strip (OD7). Disclosed in section 19.4. No limit moved |
| Amendment 6, 2026-12-23 | After five reviews had found false certificates of checker version 0.2.0, and with every stored result in view, the orchestrator changed the acceptance rules of section 17 and withdrew checker versions 0.1.0 and 0.2.0 (R13, section 19.6). Every certified value quoted below, and in 19.3 and 19.4, was written by a withdrawn version and has no gate standing. No limit, gate line or gate mesh moved. On 2026-12-24 a second check of its proofs led to the repairs A6b-1 to A6b-7 (R15), again with every stored result in view, and the review of checker version 0.3.0 to a correction (R16). The owner accepted both the same day (OD8) |

**Estimates and where they sit.**

- `Ladruno_files/testbed/limit_analysis/p2_isochory_probe.py` is a tracked **linear-algebra probe, not a bound**. Its output
  file is the record for the control's locking and for the jump space's mobility: the control locked with **fixed** walls
  (`rho_feas` 1.0e-1, 4.1e-2, 2.1e-2 on 243, 463, 949 tets) but mobile with **roller** walls (`rho_feas` near 1e-11). Roller
  cases therefore do not discriminate locking. The jump space is mobile for both wall types (`rho_feas` near 1e-11).
- Half-model strip without restrained components, mesh 0 (192 tets): `estimate: L=1.18, U=2.15`, against 5.14.
- Tresca strip, jump formulation, **mesh 3** (3,072 tets, the gate mesh): `estimate: L=5.005, U=5.186`, gap 0.036 against
  `MAX_GAP_STRIP` 0.05.
- Prandtl strips, `phi = 20 deg`, jump formulation, **mesh 2** (3,072 tets; the gate is mesh 3, 12,288 tets, unrun when this was written; cohesion is in section 19.4.2): cohesion
  `estimate: L=13.39, U=15.40` (gap 0.14) against 14.83; surcharge `estimate: L=5.873, U=6.604` (gap 0.12) against 6.399.
- True 3D, `phi = 0`, fixed walls, jump formulation: **mesh 4** (1,944 tets) `estimate: L=3.348, U=9.244`; **mesh 3** (2,840
  tets) `estimate: L=4.548, U=6.419` (gap 0.34). Mesh 5 (22,720 tets) was unrun when this was written; see the amendment-3 evidence below.
- True 3D, `phi = 30 deg`, fixed walls, 1,944 tets of the **superseded** `[-2, 2]^2 x [-2, 0]` box: `estimate: L=9.65,
  U=168.9`. It says nothing about the new box.

**Certificate demonstration, 2026-11-19.** `Ladruno_files/testbed/limit_analysis/certificate_demo.py` assembles the programs of
section 15.4, solves them with Clarabel 0.11.1 at default settings, and runs sections 17.3 and 17.4 on the solver fields;
`certificate_demo_record.json` holds the documents. Producer and checker share one author, so the checker name is
`procedure-demo`, which no gate accepts, and the values are estimates for the program. It shows that the acceptance rule is
reachable on solver fields:

| Case, mesh | Bound | Solver status | Procedure | Value | `kappa_eq` | `omega_eq` | `repair_mu` |
|---|---|---|---|---|---|---|---|
| `tresca_strip_vm_thin_slab`, mesh 0 (192) | Lower | solved | passes | 4.684449 | 52.5 | 6.6e-17 | 0 |
| same | Upper, jump | solved | passes | 5.328414 | 142 | 6.7e-17 | 0 |
| `upper3d_fixed_phi00`, mesh 0 (243) | Lower | almost_solved | passes | 2.620562 | 190 | 4.6e-17 | 0 |
| same | Upper, jump | solved | passes | 12.310834 | 54.9 | 3.1e-17 | 0 |
| `dp_prandtl_cohesion_thin_slab`, unlisted Kuhn `8 1 4` (192) | Lower | almost_solved | passes | 10.078265 | 45.1 | 5.6e-17 | 0 |
| same | Upper, jump | solved | passes after repair | 16.751907 | 3.61 | 2.8e-17 | 1.0e-7 |

As estimates: strip `estimate: L=4.684, U=5.328` against 5.142; 3D `phi = 0` `estimate: L=2.621, U=12.311`; Drucker-Prager strip
`estimate: L=10.08, U=16.75` against 14.83. The Drucker-Prager repair used a relative-interior field (section 17.4 step 4);
its worst clearance on the repaired conditions was -3.9e-4 of its size. The review's componentwise `omega` had stayed at 1
on the same kind of fields.

**Rerun under amendment 1, 2026-11-19** (same driver, Clarabel 0.11.1, numpy 2.3.5, scipy 1.16.3). The demonstration now
writes Upper `objective = c^T x`, builds Lower symmetry rows from the set normal, and scales flow and jump conditions by
`D_scale_vol` and `D_scale_jump` separately. Every value, `kappa_eq`, `omega_eq` and `repair_mu` in the table is unchanged to
the digits shown, and the Drucker-Prager clearance is still -3.9e-4. On the strip the jump Upper has `objective` 5.3284148
against the field `value` 5.3284138, the gap that item 2 of amendment 1 makes explicit. Its `kappa_eq` is the ratio of
computed dense singular values, **not** a proved bound of section 17.1, and it writes no method report: the values remain
estimates and the reserved checker name keeps them from every gate.

**Diagnostics that did change in that rerun (amendment 2, m8).** The sentence above is right about the table, but the
record's diagnostics of the Drucker-Prager strip run (unlisted Kuhn `8 1 4`, jump Upper) changed:
`repaired_conditions` went from 478 to 480 and `rho_before_repair` from 1.18e-9 to 1.89e-9. Source:
`Ladruno_files/testbed/limit_analysis/certificate_demo_record.json`, written by `certificate_demo.py` with Clarabel 0.11.1,
compared between `03f59c1a4` and `22401d877`, 2026-11-19. The change is consistent with amendment 1, item 10: the margin
`m` that defines `P` is now scaled per kind, by `D_scale_vol` or `D_scale_jump`, so a few conditions changed sides of it.
`repair_mu` (1.0e-7) and the value are unchanged to the digits shown.

**Rerun under amendment 6, 2026-12-23** (same driver brought to 19.6, Clarabel 0.11.1, numpy 2.5.5, scipy 1.18.1). Every
problem hash is unchanged, all six results pass, and the values agree with the table to the digits shown. Four things
differ from it:

- `repair_mu` of the strip Lower is 1.1e-8 and of the Drucker-Prager Lower 9.1e-9 instead of 0, because the clearance of
  19.6.3 moves both toward their interior fields; their values fall by the same fractions. The true-3D Lower already had
  the clearance.
- `move_bound` is 4.9e-10, 4.4e-10 and 1.5e-10 for the three Lowers, and `rho_defect` 1.1e-8, 8.4e-9 and 9.2e-10 for the
  three Uppers, in the order of the table. The floor of the strip Upper is now 6.1e-8.
- In the true-3D runs six more unknowns are literal zeros, because their rows held a rounding-only coefficient (19.6.4).
  The Upper's `kappa_eq` is 54.8 instead of 54.9, and `omega_eq` lies between 2.8e-17 and 9.9e-17 over the six results.
- The worst clearance of the Drucker-Prager repair is -1.4e-4 instead of -3.9e-4. The interior field was a new solve,
  with other library versions and the new jump scale; the record does not separate the two.

The values are still estimates of a driver that shares its author with the producer.

**Rerun after the second check of amendment 6, 2026-12-24** (same driver with the repairs A6b-1 to A6b-7, same libraries).
Every problem, result, certified value and `kappa_eq` is the same as in the rerun above. The three Lowers now carry a
`load_defect` of 2.5e-8, 1.6e-8 and 3.2e-8, in the order of the table. It is larger than their `move_bound`, so it sets
their floors, which rise from between 1.1e-9 and 2.3e-9 to between 4.1e-8 and 3.2e-7. The floors of the Uppers do not
change, and their `speed_ratio` is 2.0, 8.5 and 3.8. The `identity_ratio` of the two strips is 0.26 and 0.17; the true-3D
Lower skips no combination by a numerical proof.

**Mesh-5 conditioning route (amendment 1, item 8; moved here from section 11.2 by amendment 2, m3; amended by amendment
3).** At amendment 1 the
checker's capacity was stated to be **insufficient** to prove the conditioning bound of section 17.1 on mesh 5 for two
groups: the **Lower** formulation in all eight `upper_gate_3d` cases, and the **jump Upper** formulation in the von Mises
cases (`phi = 0`, fixed and roller walls). On those meshes the checker would write a capacity or conditioning refusal
(section 15.8), not a certificate, so `certified_bracket mesh 5`, `gap_le ... mesh 5` and `lower_nondecrease 3 5` in every
3D case, and `certified_upper mesh 5` and `upper_nonincrease 3 5` in the two von Mises cases, could not pass until WP-237d
identified an open-source route that proves the bound at that size (section 17.1: shape-forced zeros, dense singular
values on disjoint row blocks, or an explicit null-space basis with a stated residual bound, and a proved lower bound on
the smallest kept singular value). This is a statement about the routes available at amendment 1, not a measured mesh-5
run; WP-237d's measurement replaces it. It bears directly on ADR 237's kill criterion **K1** ("no open path certifies 3D
Lower and Upper at about 20,000 tetrahedra, within one hour and one workstation's memory, for each of `phi = 0, 10, 20,
30` degrees"; mesh 5 has 20,536 to 22,800 tetrahedra). A refusal on mesh 5 is evidence toward K1, never an OD2
withholding. **Since amendment 3 those mesh-5 gate lines no longer exist** (OD5, section 19.3), so nothing on mesh 5 can
fail a P0 gate. Mesh 5 is now evidence for P4 and for K1, and K1 is judged at P4, not at P0 exit. P0 exit item 9 now asks
the solver study to state which open path certifies at what size and to record the K1 evidence.

**Mesh-4 and mesh-5 evidence behind amendment 3.** Cases `upper3d_fixed_phi00` and `upper3d_roller_phi00`, solver
`clarabel-faer` (Clarabel 0.11.1), WP-237d driver `solver_study.py` at `17ee1b4fc`, 2026-11-19, checked by the WP-237d
checker. No gate has accepted these records; they are evidence, not gate results.

| Mesh (tets) | Bound | Fixed walls | Roller walls | Note |
|---|---|---|---|---|
| 4 (1,944) | jump Upper | `certified_bound` 9.24394 | `certified_bound` 9.23579 | |
| 4 (1,944) | Lower | `certified_bound` 3.34843 | `certified_bound` 3.34841 | Reduced-gap presets of `00697e62e`: `nodyn_relgap1e-3` (fixed), `relgap1e-3` (roller) |
| 4 (1,944) | gap | about 0.94 | about 0.94 | From the two certified values |
| 5 (22,720) | jump Upper | solved, 59 iterations, 10,808 s, 31.7 GB; uncertified 5.92866 | solved, 59 iterations, 9,475 s, 30.9 GB; uncertified 5.92915 | The checker wrote capacity refusals: about 370,000 rows, above its 250,000-row limit |
| 5 (22,720) | Lower | `numerical_error` | `numerical_error` | Default and `nodyn` settings |

Mesh 4 is the uniform refinement of mesh 0 and is coarser than mesh 3 (2,840 tets); mesh 5 refines mesh 3. The drop in
Upper from mesh 4 to mesh 5 therefore compares two meshes that are not a nested pair, and is no sign of an anomaly on
mesh 4. One mesh-5 jump Upper took about three hours and 31 GB, and the checker could not certify it; no mesh-5 Lower was
solved. On that evidence the mesh-5 gap gates could not be certified in P0 because of checker capacity and solve cost.
The owner judged that the 3D gap targets belong with adaptive meshing (P4), where they mean something at a fixed budget.

**Implicit apex conditions on the jump Upper (amendment 2, item A; the evidence behind section 19.2.1).** Orchestrator
diagnostic of 2026-11-19 with the WP-237d producer and checker at `0a1ed41a0` (branch `wp/237d`), solver Clarabel with its
faer back end (`clarabel-faer`). **Reproducing driver:** the `wp/237d` driver `solver_study.py`, job on case
`upper3d_fixed_phi30` mesh 0, `clarabel-faer`, 2026-11-19, reproduces the result and its outcome (`estimate`,
`interior_field_invalid`). **The 305-condition analysis below is a scratch diagnosis** (orchestrator scripts and outputs
in a scratch directory outside this repository), **not committed** and not reproducible from either repository; it is
cited as the reason for 19.2.1, not as a record a gate or the ADR can rest on. All numbers are estimates or
diagnostics, not certified bounds.

- `upper3d_fixed_phi30`, mesh 0 (323 tets), jump Upper: the checker ends with `estimate`, reason `interior_field_invalid`.
  Of the 4,278 inequality conditions that the rows do not force (1,244 flow, 3,034 jump), **305** (26 flow, 279 jump, in
  131 elements) are forced onto the cone apex by the cones **together with** the equality rows: the largest uniform
  clearance over the admissible set is `t* = -1.3e-11`, so no interior field can clear them. The flow ones sit at two-
  and three-wall corners (22 and 4), the jump ones on wall facets, at corners and at the footing rim. The rows alone do not
  force them (the shape-forced conditions are 48 flow and 182 jump, a disjoint set), so the "conditions that the rows force
  to zero" of section 17.4 step 4 cannot see them. All 240 repair conditions that the producer's interior field failed to
  clear are among the 305.
- With exact "argument = 0" rows for the 305: largest uniform clearance `2.1e-3`, projection move of the solver field onto
  the face `4.8e-8`, repair `mu = 7.2e-4` (limit `TOL_REPAIR_MAX` 1e-3), worst remaining condition -2.9e-8 of its scale,
  field value 103.5097 against the solver's 103.3924.
- The same pattern, smaller: `upper3d_fixed_phi10` mesh 0, 8 jump conditions at two-wall facets (`mu = 2.4e-7`, value
  18.54010 against 18.54007); `upper3d_roller_phi30` mesh 0, 28 jump conditions at the footing rim (`mu = 5.9e-6`, value
  82.1985 against 82.1974). In that run, the cases with no such condition already end `certified_bound` under the
  WP-237d checker, which no gate has yet accepted.

## 19. Amendment log

Before the freeze at `03f59c1a4` the file was not yet frozen, so the 2026-11-19 review-fix round was recorded here
rather than as amendments (wording corrected by amendment 2, m7).

| Finding | Resolution |
|---|---|
| B1 | Row-normwise `omega` with scales; `tau_eq` without `kappa`; literal zeros; certification demonstrated on strip mesh 0 and `upper3d_a` (sections 17.1, 17.2, 18.3) |
| B2 | Signed conditions, the set `P`, the interior-field requirement and `mu` stated; rounding margin `TOL_CONE_MARGIN` on the recheck; forced-zero conditions explained; repair demonstrated on a Drucker-Prager strip (17.4) |
| B3 | `domain.ground`, `domain.symmetry_sets` and the coverage rule (14); the half-space fixture rebuilt with every side fixed and an admissible compact field; negative fixture `unlisted_side_face` |
| M1 | File names carry case, mesh and formulation; brackets name both formulations and the validator checks them (15) |
| M2 | Witness result hash in the feasibility record, written by the checker; nullity out of the verdict; `alpha > 0` from the witness alone and never `formulation_infeasible`; `gate_admissible` covers feasibility records (11.1, 15.5) |
| M3 | A `certified_bound` must show its numbers within limits, with malformed-certificate tests (17.7) |
| M4 | The six missing ADR fixtures added; the jump fixture rebuilt on a strictly dilating field; one expected code per fixture; coverage tested against the ADR rows (17.6) |
| M5 | `TOL_KAPPA_CAP` = 1e8 stated as a number; method named; 237c reports `kappa_eq` before any gate (17.1, 17.2) |
| M6 | `certified_upper` on meshes 0 to 5 and `record gap` per mesh in all eight 3D cases (11.2) |
| M7 | `evaluate_case` with synthetic-record tests (17.9) |
| M8 | Chronology in 18.3; owner decision OD1 closes the limits and gate meshes |
| M9 | Per-angle boxes and meshes, verdicts per angle and wall type, owner decision OD2 (11) |
| m1 | `lower_le_formula` and `upper_ge_formula` added and asserted on the column (16.5) |
| m2 | Candidate `lambda` is `value`; `resultant` recomputed; scaled unknowns; fixture `wrong_lower_value` (17.3) |
| m3 | Premise (a) at 20 degrees marked unverified in 16.4 and in both case files; Prandtl 1921 cited beside 1920 |
| m4 | The bracket rule's first branch cannot fire in version 0; said in 14 |
| m5 | Worked digest, `-0.0` canonicalised, non-finite refused after parsing, Kuhn arithmetic stated, `problem_hashes.json` (15.1) |
| m6 | Tautology replaced by `k / root == c`; docstring corrected; the probe test renamed to say it reads a record |
| m7 | R9 records the query normalisation; 17.5 states the norm-equivalence factor and the margin's role |
| m8 | Mesh digests in 15.2; the public-file test opens every NPZ |

**Pre-freeze round, 2026-11-19.**

| Item | Resolution |
|---|---|
| N1 | OD2's scope stated in 11.3: only `gap_le MAX_GAP_3D_DP` and missing certificates at 30 degrees withhold; executable in `_withholdable`, `evaluate_case` and `evaluate_program`, with tests |
| M7 residuals | The evaluator recomputes status and gap from certificates, validates every certificate, result-linked certificate, feasibility and bracket record, and limits the zero-gap rule to `exact_on_mesh`; tests include a malformed feasibility record and a forged bracket gap |
| `D_scale_int` | Must be positive (17.4 step 4) |
| Shift-invert | The shift must be positive on the singular normal matrix; skipped eigenvalues must number `n_rows - rank` (17.1) |
| Literal zeros | `literal_zero_violated` when a literal-zero unknown is not exactly zero in the final field (17.3, 17.4, 17.6) |
| Decision ids | O1 and O2 renamed OD1 and OD2 so they cannot be read as the ADR's working defaults |
| Demonstration | Its invalid-interior code is `interior_field_invalid`, it returns `no_interior_field` when zero stress is not interior, it requires `D_scale_int > 0`, and it checks literal zeros on the final field |

**ADR 237 changes this contract required in the review-fix round** (the ADR is not edited here). Items 1 to 10 were applied
on `origin/wp/237-limit-analysis` at `1375c2c46`. Still owed after the pre-freeze round:

- 19.2: the contract's decision labels are now OD1 and OD2, not O1 and O2.
- 10.1 verdicts: only `gap_le MAX_GAP_3D_DP` and a missing certificate withhold the 30-degree claim; monotonicity failures,
  kinematic failures and invalid records at any angle keep P0 open, and a contradiction stops it.
- 11.3 or 11.4: `literal_zero_violated`, the positive shift for shift-invert, and `D_scale_int > 0` for the interior field.

Review-fix list, applied:

1. 11.3: replace the componentwise scaled residual with the row-normwise `omega` and scales of section 17.1, drop the `kappa`
   factor from `tau_eq`, and replace `TOL_EQ_CAP` by `TOL_KAPPA_CAP` on `kappa_eq` (R10). Add literal zeros.
2. 11.2 step 3: the Upper projection does not contain the query normalisation (R9).
3. 11.2 step 4 and 10.4: state the signed Upper conditions, the repaired set `P`, the relative-interior requirement and
   the rounding margin of section 17.4.
4. 10.1 gate table: per-angle boxes sized by the plane-strain extent; a certified Upper at every size with the gap trend
   recorded; verdicts per angle and wall type; the kinematic verdict from a checker-recomputed witness, with nullity
   reported only and no infeasibility verdict for `alpha > 0`.
5. 10.1 and 18.3: record OD2. A 30-degree Drucker-Prager miss withholds that 3D claim instead of triggering K2; exact
   formulation failures still stop P0.
6. 18.2 item 4: record OD1 and the chronology of section 18.3, since the limits were not set before the first solve.
7. 12: the half-space coverage rule with `ground` and `symmetry_sets`; the bracket's half-space branch cannot fire in
   version 0.
8. 11.5: no table change; add that each row is discharged by a named fixture with one expected code.
9. 16.1: the column assertions `L <= S - gamma H/2` and `U >= S - gamma H` are now in the case.
10. 5 and 6 (file formats): the record names of section 15, the bracket's formulation keys, and the reserved checker name
    `procedure-demo`.

### 19.1 Amendment 1, 2026-11-19

**Freeze record.** The orchestrator froze this file, `tests/limit_cases.txt` and `tests/test_limit_contract.py` at
`03f59c1a4` (WP-237a pre-freeze round). Everything above this subsection, except the passages marked "amendment 1", is
that frozen text. Amendment 1 is the first change after the freeze. The orchestrator requested it, and it was written
without reading the reference or checker code.

| Item | Change | Sections | Executable form |
|---|---|---|---|
| 1 | Status: frozen at `03f59c1a4`, amendment 1 recorded after it | header, 19.1 | `test_interface_records_the_freeze_and_amendment_1` |
| 2 | Upper `value` is the field value of 17.4 step 6; `objective` is `c^T x` for both bounds; Lower `value = objective_sign * objective` | 15.3, 15.4 | fixture Upper results carry `objective = D - W0` |
| 3 | Symmetry rows use the declared set normal `n_S` in both bounds, in the program and in both projections | 5, 15.4, 17.3, 17.4 | text; the demonstration's Lower rows now use `n_S` |
| 4 | Problem `name` of a case problem: `<case>:<nx>x<ny>x<nz>` or `<case>:<stem>+<r>`, with the other derived values | 15.2 | `build_case_problem`, `test_case_problem_name_rule` |
| 5 | Method report `<stem>.<query>.<formulation-id>.certificate.method.json`, bound by `certificate_sha256`, recording the kappa method, dependent-row proofs, rows skipped, Ritz or eigenvalue residual and interior-field identity; required for every gate certificate | 15.1, 15.6, 15.9, 17.9 | `validate_method_report`; `gate_admissible(..., method=)`, `validate_bracket(..., lower_method=, upper_method=)`, `evaluate_case(..., methods)` |
| 6 | Conditioning: dependent rows only by shape-forced zeros, dense singular values on disjoint row blocks, or an explicit null-space basis with a residual bound; `kappa_eq` a proved upper bound; `A_hat^T A_hat` allowed; no proof gives a refusal. Replaces the frozen rule, which accepted an estimate within a factor 2 and skipped eigenvalues below a threshold without proof | 17.1, 17.2 | method-report rules |
| 7 | Capacity-refusal record; cause `refused`; not a missing certificate under OD2; keeps P0 open; ruling R12, pending owner confirmation | 11.3, 15.8, 17.9, 18.2 | `validate_refusal`, `evaluate_case(..., refusals=)`, `evaluate_program` |
| 8 | Mesh-5 conditioning route: present capacity insufficient for mesh-5 Lower (all 3D cases) and von Mises jump Upper; WP-237d must identify an open, proved route; gates unchanged | 11.2 | none; gates unchanged |
| 9 | Fixtures: `normal_jump_one_node` replaced by `normal_jump_isochoric`; `vm_jump_opening` and `restrained_footing_component` added, with the fixture problem `vm_plate_shear_restrained` | 17.6 | `negative_fixtures.json`, `apply_negative` |
| 10 | Feasibility witness field is the certified projected field; `footing_modes` is `null` without a footing; `D_scale` split into `D_scale_vol` (1/time) and `D_scale_jump` (velocity) | 11.1, 15.5, 17.4, 17.5 | `validate_feasibility`; text |

**What changes downstream.** A producer writes Upper `value` from the field and `objective = c^T x`. The checker writes a
method report beside every certificate, a refusal instead of a certificate when no bound is proved, rows with `n_S`, the
witness residual at the projected field, and two flow scales. A caller of `evaluate_case` passes method reports as the
fifth positional argument and brackets and refusals by keyword. Every fixture certificate and result was regenerated; no
case value, limit, mesh, tolerance or gate line changed, and every `problem_sha256` is unchanged.

**Fix round, 2026-11-19** (review of the first amendment-1 commit, `22401d877`; hashes, cases, limits and gates
unchanged).

| Finding | Change | Sections | Executable form |
|---|---|---|---|
| B1 | `missing` only when no result document was offered; new non-withholdable causes `unchecked`, `unproved`, `ill_conditioned` | 11.3, 15.8, 17.9 | `certified`, `NON_WITHHOLDABLE_CAUSES`; three 30-degree mesh-5 tests |
| M1 | Eigenvalue routes carry `kappa.completeness` (`full_spectrum` or `inertia`, shift, count below) with `sigma_min_lower^2 <= shift - residual`; `dense_svd_blocks` proofs need `residual_bound <= TOL_RANK sigma_max_upper` and `sigma_min_lower > TOL_RANK sigma_max_upper + residual_bound` | 15.9, 17.1 | `validate_method_report`; the unproved eigenvalue report is now refused |
| R12 | Recorded as an orchestrator ruling pending owner confirmation | 18.2 | text |
| m1-m3, m5-m8 | The review's text for these items did not reach this author; logged for amendment 2 | none | none |

### 19.2 Amendment 2, 2026-11-19

**Record.** Amendment 2 is the second change after the freeze at `03f59c1a4`, on top of amendment 1 and its fix round
(`4f250a57c`). The orchestrator requested it on 2026-11-19, with the evidence of section 18.3 ("Implicit apex conditions
on the jump Upper"). It was written without reading the reference or checker code. Where it changes a passage it says so
by section; the frozen text and amendment 1 otherwise stand. The review of amendment 1 reached this author only as the
one-line items m1 to m8 below; each is resolved as that line reads.

| Item | Change | Sections | Executable form |
|---|---|---|---|
| A | Declared apex face `Z` for any Upper formulation: exact "argument = 0" rows, `Z` out of `P`, out of the interior clearance test and out of the inequality recheck; part of the result identity; refused on a Lower; optional dual, diagnostic `z_forced`; no new reason code; calibration watch on `TOL_REPAIR_MAX` | 15.3, 15.9, 17.4, 18.3, 19.2.1 | `validate_apex_zero`, `validate_method_report`, `gate_admissible`, `evaluate_case`; fixtures `apex_zero_omits_a_condition`, `apex_zero_on_lower`, `apex_zero_outside_hash`; amendment-2 tests |
| B | Owner decision OD3: `upper.p2c-vertex.v0` becomes a `control` line in the two Tresca strip cases; the jump pair alone decides their gates. The Prandtl thin slabs still bind P2c. Decided after results; disclosed | 18.1, 19.2.2; `limit_cases.txt` | `test_strip_control_miss_does_not_fail_the_gate_and_a_jump_miss_does` |
| m1 | The interior-field hash (and the hash of `Z`) is checked on the gate path: `evaluate_case(..., result_arrays=)` and `gate_admissible(..., result_arrays=)`. A report that names result arrays counts only with them; supplied arrays that do not hash to their result are an invalid record (`hash_mismatch`, kind `result_arrays`) | 15.9, 17.9 | `test_gate_path_checks_the_interior_field_hash`, `test_thirty_degree_face_needs_the_result_arrays_on_the_gate_path` |
| m2 | The witness field must stay within `TOL_PROJECTION_MOVE` of the offered field and meet `W1 >= TOL_WORK_MIN * W_scale` for ray forms (review fix); the record carries `witness_projection_move` and `witness_work_reference` (`W1 / W_scale`); a `Z`-declaring witness is projected with the augmented rows | 11.1, 15.5 | `validate_feasibility`; feasibility tests |
| m3 | The mesh-5 capacity statement moved from 11.2 to 18.3 and tied to ADR kill criterion K1; 11.2 keeps only the rule | 11.2, 18.3 | `test_interface_records_amendment_2` |
| m4 | A refusal declares its `budget` `{memory_bytes, wall_s, exceeded}`; `exceeded` names the limit for `capacity` and is `null` for `conditioning` | 15.8 | `validate_refusal`; `test_capacity_refusal_declares_its_budget` |
| m5 | `objective` is never used by the checker to form a value or accept anything, and only the schema reads it; a Lower must have `value == -objective` exactly (`result_objective`); an Upper `objective` is not compared with anything | 15.3 | `validate_result`; `test_lower_objective_is_checked_and_upper_objective_is_not` |
| m6 | The formula of `n_S` stated exactly, with the evaluation order | 5 | `symmetry_set_normal`; `test_symmetry_set_normal_formula_is_exact`, `test_symmetry_set_normal_is_the_stated_formula_bitwise_on_a_tilted_plane` |
| m7 | The stale sentence saying the file is not frozen now says it was not frozen before `03f59c1a4` | 19 | `test_interface_records_the_freeze_and_amendment_1` |
| m8 | The demonstration's repair count change under amendment 1 (478 to 480 conditions) is recorded with its source | 18.3 | text |

#### 19.2.1 Declared apex face `Z` (item A)

This subsection supersedes, **for a result that declares `Z`**, the named parts of 15.3 (arrays), 15.9 (keys), 17.1 (the
system), 17.4 steps 2, 3, 4, 6 and 7, and 17.5 item 2. A result without `Z` is checked exactly as before.

1. **Declaration.** An Upper result of any formulation may carry the array `apex_zero`, `<i8`, shape `(n_Z, 2)`, `n_Z >= 1`,
   whose rows `(kind, index)` are sorted lexicographically and unique:
   - kind `0`: the flow condition at element vertex `(e, i)`, `index = 4 e + i`, allowed only where `alpha_e > 0`;
   - kind `1`: the jump condition at Bernstein coefficient `(F, B)`, `index = 6 F + B`, with `F` the interior facet in the
     order of section 3.4 and `B` in facet-node order (section 12.1); allowed only in `upper.p2d-jump-bernstein.v0` and
     only where `tau > 0`, from the region of `e-`.

   The declaration says that the **full cone argument** of each listed condition is zero: `d_ei = 0` (all six Voigt
   components, engineering shear) or `c_B = 0` (all three Cartesian components). No array means `Z` is empty; an empty
   array is refused, so one field has one identity. A result with no field (a `solver_status` without a value, 15.3)
   declares no face: `apex_zero` on it is refused. A malformed `Z` is `apex_zero_invalid`.
2. **Identity.** `apex_zero` is a result array, so `result_sha256` covers it (15.1): a different `Z` is a different
   result, and a `Z` changed after hashing is `hash_mismatch`. The certificate binds the result by that hash. The method
   report names `Z` in its key `apex_zero` (item 12).
3. **Not for a Lower.** A Lower result carrying `apex_zero` or `apex_zero_dual` is refused with `apex_zero_lower`. The
   Lower keeps its own rules (17.3); this amendment does not extend them.
4. **Projection (17.4 step 2).** The checker appends exact rows to the rows of step 2, in `Z` order: six rows
   `d_ei = B_ei v_e = 0` per flow entry and three rows `c_B = 0` per jump entry, with `c_B` from section 12.1. The rows are
   homogeneous. Scales, literal zeros (17.1, run on the augmented system), the minimum-norm correction,
   `TOL_PROJECTION_MOVE`, `omega` and `tau_eq` are those of section 17 applied to the **augmented** system.
5. **Conditioning.** `kappa_eq` is proved on the augmented system by the routes of section 17.1 (shape-forced zeros,
   dense singular values on disjoint row blocks, an explicit null-space basis; a proved `sigma_min_lower`). Rows that `Z`
   makes dependent are skipped only when proved. When no route proves the bound, the checker writes a capacity or
   conditioning refusal (15.8, stage `dependent_rows` or `kappa_bound`), never a certificate carrying the `kappa_eq` of
   the system without `Z`. Under OD2 and OD4 (R12, confirmed by the owner) that refusal is cause `refused` and keeps P0
   open at every angle.
6. **Conditions (17.4 step 3).** `c~` is computed at every condition. `D_scale_vol` and `D_scale_jump` keep their
   definition over every condition of their kind, `Z` included (after projection the `Z` arguments are at `omega` level).
   `rho_flow` and `rho_jump_cone` are taken over the conditions **not** in `Z`. The `Z` conditions are reported by a new
   `checks` key (review fix M3), kind-wise over the scale of the condition's kind:

   ```text
   rho_apex = max( max over flow entries of Z of |d_ei|_F / D_scale_vol,  max over jump entries of |c_B| / D_scale_jump )
   ```

   `null` when the result declares no `Z`; a certified `Z`-declaring result must show it, and the method report checks
   that it is present exactly when `apex_zero` is not `null` (`method_apex_zero`). *Amendment 6:* both scales have the
   floors of 17.4 step 3.
7. **Repair (17.4 step 4).** `P` contains no condition of `Z`. The interior field is projected by step 2 with the **same
   augmented rows**, so it lies on the face that `Z` declares; its tests (`c~_int <= m_int` everywhere and
   `c~_int <= -TOL_INTERIOR_MIN * D_scale_int` on `P`) run over the conditions not in `Z`. Its identity rule (15.9,
   amendment 1) is unchanged: the hash of the interior arrays the result supplies.
8. **Value (17.4 step 6).** `D` includes the terms of the `Z` conditions as `max(0, pi)`, with `pi` the formula of step 1
   evaluated without testing the domain (review fix M3): for `alpha > 0`, `k theta / (3 alpha)` or `k o / (3 alpha)` can be
   negative at `omega` level, and a negative charge is never credited. The terms are at `omega` level, because the
   argument is. *Superseded by amendment 6 (19.6.2):* every condition, in `Z` or not, is charged `psi >= 0`, and what a
   `Z` argument is short of zero enters `rho_defect` like any other condition.
9. **Recheck (17.4 step 7 and 17.5 item 2).** The `Z` rows are rows of the final equality test, held under
   `omega <= tau_eq` with the `kappa_eq` of the augmented system, exactly like the isochory rows at `alpha = 0`.
   `c~ <= TOL_CONE_MARGIN * D_scale` is required at every condition not in `Z`; a `Z` condition is an equality and is not
   tested again as an inequality. Its size is bounded instead: `rho_apex <= TOL_CONE_MARGIN`, the same rounding allowance
   as the cones, which an argument held at `omega <= tau_eq` is expected to meet (the 18.3 diagnosis found the signed
   condition on the 305 conditions after repair at 3.8e-15 of its scale; `rho_apex` itself was not measured there, so this
   limit joins the calibration watch of item 14). `certified_check_failures` is the executable form. *Amendment 6:* the
   bound no longer rests on this limit; `rho_defect` runs over every condition, `Z` included.
10. **Why this is sound.** The Upper theorem needs one admissible field and charges its dissipation. A field that satisfies
    the augmented rows has the zero argument, the cone's apex, at every `Z` condition, which lies in every cone and
    dissipates nothing, and it satisfies every other condition as before. So `Z` only restricts the admissible set: a
    wrong `Z` (one that forces conditions that could have been open) makes the bound worse, or the result an estimate,
    **never unsound**. No proof that `Z` is forced is needed to certify.
11. **Optional dual and `z_forced` (diagnostic).** A producer **may** attach `apex_zero_dual`, `<f8`, shape `(n_Z, 6)`: per
    entry a vector `y_z` in the coordinates of the argument (six Voigt components for a flow entry, paired with `d` as
    `sigma^T d`; for a jump entry the first three entries, paired with `c_B` as `t . j`, and zeros after). It claims a
    one-step facial reduction: each `y_z` lies in the interior of the dual cone of its condition's cone, and
    `sum_z y_z . arg_z(x)` is the same constant `0` for every `x` satisfying the step-2 rows **without** `Z`, that is
    `M^T y = A^T lambda` and `lambda^T g = 0` for some `lambda`, with `A x = g` those rows and `M` the linear map from `x`
    to the stacked arguments of `Z`. Then every admissible field has the zero argument at
    every `Z` condition. The checker **may** verify it with its own operators (`lambda` by least squares, relative
    residual at most `TOL_FEAS_OK`, and each `y_z` strictly inside its dual cone) and reports `z_forced`: `proved` when it
    verified the dual, `unproved` when a dual is attached and was not verified or failed, and `absent` when no dual is
    attached. **`z_forced` is never a gate**: by item 10 a certificate never depends on it, and nothing validates a
    `proved` claim beyond its form.

    **Stated limitation.** The dual covers only `Z` entries. It can express a one-step facial reduction whose exposing
    vector lives on the `Z` cones alone; it cannot express a reduction in which other cones take part, which is the
    mechanism of 18.3 (cones **together with** rows forcing the apex). The check is therefore sufficient only: `proved`
    shows `Z` is forced, while `unproved` says nothing either way.
12. **Method report (15.9).** New required key `apex_zero`: `null` when the result declares no `Z`, otherwise
    `{count, sha256, z_forced}` with `count = n_Z`, `sha256` the section 15.1 hash of the empty document `{}` with the single
    array `apex_zero`, and `z_forced` as in item 11, `absent` exactly when the result has no `apex_zero_dual`. It is
    `null` for a Lower. A mismatch is `method_apex_zero`. On the gate path the report is checked against the result's
    arrays (m1).
13. **No new reason code.** A result **without** `Z` whose interior field cannot clear conditions on an implicit face ends,
    as before, with `interior_field_invalid` (or `no_admissible_correction` without an interior field). A cheap detection
    was not found: deciding that a condition is forced onto the apex by cones and rows together is itself a conic
    feasibility problem (the uniform-clearance program of 18.3), no cheaper than building the interior field, and a test
    on the supplied interior field alone cannot tell a forced condition from a poor interior field. The checker may name
    the conditions that failed clearance in its own log; that is not part of any record.
14. **Calibration watch.** On `upper3d_fixed_phi30` mesh 0 the repair with `Z` gave `mu = 7.2e-4` against
    `TOL_REPAIR_MAX = 1e-3` (18.3): it passes, with a factor of 1.4 to spare. `TOL_REPAIR_MAX` is **not** changed. 237c and
    237d record `repair_mu` on every gate mesh that declares `Z`; a mesh above the limit is an estimate with
    `repair_too_large`, and the tolerance moves only by amendment with evidence (17.8), never to rescue a run.
15. **Negative fixtures** (17.6):

    | Id | Stage | Defect | Expect |
    |---|---|---|---|
    | `apex_zero_omits_a_condition` | `checker` | The free Drucker-Prager cube with one side of the plane `x = y` opened and one vertex copy moved by `1e-8`. `Z` lists every jump condition off that plane except one condition of `P`; the interior field, the unperturbed field, has the zero argument there. After projection onto the `Z` rows that condition is still in `P` and the interior cannot clear it; with it added to `Z`, `P` is empty | `interior_field_invalid` |
    | `apex_zero_hides_violation` | `checker` | Review fix M1, the soundness fixture. The same cube moved by `1e-4` at the same vertex copy; `Z` lists every jump condition off the plane, so `Z` covers conditions violated at about `1e-3 D_scale_jump` (about 8e-5 since amendment 6 raised that scale to `v_ref`, still far above `TOL_FLOW_ACCEPT`). The `Z` rows must move the field past `TOL_PROJECTION_MOVE`. A checker that drops `Z` from the tests but forgets the `Z` rows would certify it | `projection_move_too_large` |
    | `apex_zero_full_face` | `certify` | Review fix M1, the positive companion: the omission fixture's field with the full face. The projection is small, `P` is empty, `rho_apex` is within the margin, `W1 > 0`; a correct checker certifies it, so a checker that ignores `Z` (and ends `interior_field_invalid` or `flow_violation_too_large`) fails a test | `certified_bound` |
    | `apex_zero_on_lower` | `schema` | `apex_zero` on a Lower result | `apex_zero_lower` |
    | `apex_zero_outside_hash` | `schema` | `apex_zero` added to a valid jump result without rehashing | `hash_mismatch` |

    The fourth case of the request, a `Z` whose rows make the equality system unprovable, has no field-level fixture: on a
    fixture-sized problem a dense route always proves the bound. It is tested at the evaluator level
    (`test_face_that_makes_the_equalities_unprovable_is_refused_and_keeps_p0_open`): the checker's conditioning refusal for
    a `Z`-declaring result is cause `refused`, keeps P0 open at 30 degrees, and is listed in `refused_cases`.

    Stage `certify` (review fix M1) is new: the full procedure of 17.4, with 19.2.1, must end `certified_bound`.

**What changes downstream.** A producer that finds conditions forced onto the apex declares them in `apex_zero`, builds its
interior field on that face, and may attach `apex_zero_dual`. The checker adds the `Z` rows, proves `kappa_eq` on the
augmented system or refuses, leaves `Z` out of `P`, the clearance test and the inequality recheck, writes the `apex_zero`
key in every method report, the witness keys in every feasibility record and the `budget` in every refusal. A caller of
`evaluate_case` passes `result_arrays` to let interior fields and faces count. The fixture method reports and feasibility
records, and the fixture certificates (for the new `checks` key `rho_apex`), were regenerated; no result, problem, case value, limit, mesh, tolerance or gate line changed, and every
`problem_sha256` is unchanged.

#### 19.2.2 Continuous P2 is a control on the strips (item B, owner decision OD3)

**Decision.** The owner decided on 2026-11-19 that `upper.p2c-vertex.v0` is a non-binding `control` on the two Tresca
strip cases, as it already was on the true-3D gate (R2, A1). In `tests/limit_cases.txt` its `formulation` line becomes a
`control` line in those two cases only, and the jump pair (`lower.p1d-vertex.v0`, `upper.p2d-jump-bernstein.v0`) alone
decides their assertions and gates (17.9):

| Case | Status |
|---|---|
| `tresca_strip_vm_thin_slab` | Changed: named by the decision, with the strip evidence below (`MAX_GAP_STRIP`) |
| `tresca_strip_weighted_insensitive` | Changed: named by the decision; the same strip with gravity |
| `dp_prandtl_cohesion_thin_slab` | **Unchanged by amendment 2: P2c still binds** (`MAX_GAP_PRANDTL`). Loosening a gate needs an explicit owner decision per case; none had been made for this case. *Superseded by OD7 (19.4.2): P2c is a control here* |
| `dp_prandtl_surcharge_thin_slab` | **Unchanged: P2c still binds**, for the same reason |

The two Prandtl cases still bind P2c pending an owner decision for each; the orchestrator asks separately. *(Cohesion was decided on
2026-12-23, section 19.4.2. Surcharge still binds.)*

The exact, exact-Lower and sandwich cases also keep their `formulation upper.p2c-vertex.v0` lines: there the exact or explicit
fields lie in the continuous space, and the control is still tested there. No target, assertion, gate, limit or mesh
changes. Formulation lines are not problem data (section 8; `build_case_problem` does not read them), so every
`problem_sha256` is unchanged; `problem_hashes.json` was rebuilt and compared, and it is identical. This is the only
case-file change of amendment 2: two `formulation upper.p2c-vertex.v0` lines, in the Tresca strip cases, became
`control` lines.

**Disclosure: decided after results.** This decision was taken **after** strip results were seen, not before the first
solve (ADR 18.2 item 4). The results that preceded it, all estimates: `tresca_strip_vm_thin_slab` mesh 3 (the gate mesh),
jump pair `estimate: L=5.00525, U=5.18571`, gap 0.0354 against `MAX_GAP_STRIP` 0.05; the P2c pair on the same mesh, gap
0.079, which would have failed the gate. Source: WP-237d at `c9f8b1d15` (branch `wp/237d`), driver `solver_study.py`
(recheck), 2026-11-19. The decision therefore turns a strip gate that the binding control would have failed into one that
the jump pair passes. It is recorded so that a reader can weigh it; it is not presented as pre-registered.

**Review fix round, 2026-11-19** (independent review of `4f250a57c..d2e1eb39c`; no blocking finding; hashes, cases,
limits, meshes, tolerances and gates unchanged).

| Finding | Change | Sections | Executable form |
|---|---|---|---|
| M1 | Soundness fixture `apex_zero_hides_violation` and positive companion `apex_zero_full_face` (new stage `certify`) | 19.2.1 item 15 | `assert_full_face_certifies`; the live-fixture test |
| M2 | `evaluate_case` runs `validate_result`, `validate_apex_zero` included, on every supplied `result_arrays` entry; a failure is an invalid record | 15.9, 17.9 | `test_gate_path_validates_the_declared_face` (von Mises element, index out of range, unsorted rows) |
| M3 | `Z` dissipation charged as `max(0, pi)`; new `checks` key `rho_apex <= TOL_CONE_MARGIN`, required exactly for a certified `Z`-declaring result | 17.7, 19.2.1 items 6, 8, 9 | `certified_check_failures`, `validate_method_report`; `test_rho_apex_is_reported_and_bounded` |
| M4 | 11.2 restores the qualifier "and no gate-admissible certificate" | 11.2 | text |
| M5 | Cross product renamed `q`; `symmetry_set_normal` moved to the module helpers and used by the row checks and the demonstration's rows; bitwise test on a tilted plane | 5 | `test_symmetry_set_normal_is_the_stated_formula_bitwise_on_a_tilted_plane`; the demonstration rerun gave an identical record apart from `rho_apex: null` |
| minor | `omega` level in items 6 and 8; item 2 cites item 12; the dual's limitation and `unproved` for an unverified dual; m2 threshold `TOL_WORK_MIN * W_scale` and the augmented-row witness; m5 wording; m4 budget is an attestation; no-field rule in item 1; OD3 and OD4 in the 18.1 intro; period in row B; "What changes downstream" moved under item A; R12 confirmed by the owner as OD4; 18.3 cites the reproducing driver and marks the 305-condition analysis as an uncommitted scratch diagnosis | 5, 11.1, 11.3, 15.3, 15.5, 15.8, 18.1, 18.2, 18.3, 19.2 | text; feasibility tests |

The demonstration was rerun with `Ladruno_files/testbed/limit_analysis/certificate_demo.py --write`, Clarabel 0.11.1,
2026-11-19, after its symmetry rows were switched to `symmetry_set_normal`: `certificate_demo_record.json` differs only
by the new `rho_apex: null` key in its six certificates.

**ADR 237 changes this amendment requires** (the ADR is not edited here): the Upper certificate procedure (11.2) gains the
declared apex face of 19.2.1 with its soundness note; the capacity-refusal record gains the declared budget; 11.5 gains
the fixtures of 19.2.1 item 15; the risk "No strictly admissible repair field" names the implicit apex face and `Z` as its
stated construction; the strip gate binds the jump pair only, with OD3 and its after-results disclosure.

### 19.3 Amendment 3, 2026-11-19

**Record.** Amendment 3 is the third change after the freeze at `03f59c1a4`, on top of amendment 2 and its review fix
round (`2d99592a1`). It implements owner decision OD5 of 2026-11-19 (section 18.1). It changes the P0 gate of the eight
`upper_gate_3d` cases and the meaning of the two 3D gap limits. Where it changes a passage it says so by section; the
frozen text and amendments 1 and 2 otherwise stand.

| Item | Change | Sections | Executable form |
|---|---|---|---|
| A | In each of `upper3d_{fixed,roller}_phi{00,10,20,30}` the gate lines are now `kinematic_status formulation_feasible mesh i`, `certified_upper mesh i` and `certified_bracket mesh i` for `i = 0..4`, `upper_nonincrease 0 4` and `lower_nondecrease 0 4`. Removed: the bare `kinematic_status formulation_feasible` (every listed mesh), `certified_upper mesh 5`, `certified_bracket mesh 5`, `gap_le MAX_GAP_3D_* mesh 5`, `upper_nonincrease 3 5`, `lower_nondecrease 3 5`. The gate grammar gains `kinematic_status <status> mesh <i>`; the bare form keeps its meaning in every other case. Added: `certified_bracket` on meshes 0 to 4, where the frozen gate asked for a bracket on mesh 5 only | 11, 11.2; `limit_cases.txt` | `test_true_3d_gate_cases_are_complete`, `test_true_3d_gate_is_meshes_0_to_4_after_amendment_3`, `test_kinematic_gate_is_scoped_to_meshes_0_to_4_in_3d_cases`, `test_bare_kinematic_gate_still_requires_every_listed_mesh` |
| B | Mesh 5's `mesh_file` line, `nested 3 5` and every `record gap mesh 0..5` line stay. A record gates nothing; mesh 5 is evidence for P4 and K1. A contradiction found through a mesh-5 record still stops the program | 11, 11.2, 11.3 | `test_mesh_five_gates_nothing_in_p0`, `test_thirty_degree_contradiction_stops_the_program` |
| C | `MAX_GAP_3D_VM` 0.30 and `MAX_GAP_3D_DP` 0.50 keep their values and are now **P4 exit targets** for adaptive true-3D (certified gap at a fixed budget), not P0 gates. `TOLERANCES` is unchanged, so no tolerance block in a certificate changes | 11.2, 17.8 | `test_three_d_gap_limits_are_p4_targets_with_unchanged_values` |
| D | ADR kill criterion K1 is judged at P4, not at P0 exit. P0 exit item 9 becomes: the solver study states which open path certifies at what size and records the K1 evidence | 18.3; ADR 237 | text |
| E | OD2 still applies to missing certificates. Its other branch, `gap_le MAX_GAP_3D_DP`, has no P0 gate line left to act on. `_withholdable` keeps that branch; its test now runs on a copy of a 30-degree case that carries a `gap_le` line | 11.3 | `_withholdable`; `test_thirty_degree_gap_branch_of_od2_still_withholds` |
| F | Capacity and conditioning refusals (15.8, OD4) are unchanged. The refusal tests that used mesh 5 as the gate mesh now use mesh 4; a mesh-5 refusal fails no P0 item and shows only in the gap record | 15.8 | refusal tests |

**Not changed.** The strip and Prandtl gates, `MAX_GAP_STRIP` 0.05 and `MAX_GAP_PRANDTL` 0.10, every mesh and box, every
tolerance and every refusal rule. Gate lines are not problem data, so every `problem_sha256` is unchanged;
`problem_hashes.json` is checked against the cases by `test_committed_problem_hashes_match_the_cases` and did not change.
No fixture was regenerated.

**Kinematic test.** By the same decision the kinematic test is scoped to meshes 0 to 4: a mesh-5 feasibility
record is evidence and gates nothing in P0.

**Disclosure: decided after results.** This decision was taken **after** mesh-4 and mesh-5 results had been seen, not
before the first solve (ADR 18.2 item 4). It reverses the closure that OD1 stated for the 3D limits and gate meshes
(section 11.2). The results that preceded it are in section 18.3 ("Mesh-4 and mesh-5 evidence behind amendment 3"): on
mesh 4, certified gaps of about 0.94 for `phi = 0`, fixed and roller walls, far above `MAX_GAP_3D_VM` 0.30, though no gate
asked for a gap there; on mesh 5, a jump Upper took about three hours and 31 GB per wall type, the checker refused it for
capacity, and no Lower was solved. Source: WP-237d driver `solver_study.py` at `17ee1b4fc`, `clarabel-faer` (Clarabel
0.11.1), Lower presets of `00697e62e`, 2026-11-19. The reason the owner gave: the 3D gaps at mesh 5 cannot be certified at
P0 because of checker capacity and solve cost, and gap targets belong with adaptive meshing (P4), where they are
meaningful at a fixed budget. The decision turns a 3D gate that no route could pass in P0 into one that depends on meshes
0 to 4 only. It is recorded so that a reader can weigh it; it is not presented as pre-registered.

**ADR 237 changes this amendment requires**, applied on `wp/237-limit-analysis` in the same round: the true-3D gate table
and its verdicts (mesh 5 out of P0; the 3D gap limits as P4 exit targets); P0 exit item 9 and kill criterion K1 judged
at P4; the owner-decision record with its after-results disclosure.

### 19.4 Amendment 4, 2026-12-23

**Record.** Amendment 4 is the fourth change after the freeze at `03f59c1a4`, on top of amendment 3 (`0993adbce`). It records two
owner decisions: OD6, given on 2026-12-15 (UTC) and applied so far on the checker's branch only, and OD7 of 2026-12-23. Where it changes a passage it says so by section;
the frozen text and amendments 1 to 3 otherwise stand.

| Item | Change | Sections | Executable form |
|---|---|---|---|
| A | OD6. Nodes 94 and 92 of `upper3d_phi10_d.mesh.npz` move by 9.3e-7 in `y`, onto the `y` of nodes 126 and 123 (`y = +-0.42127`, `z = 0`, under the footing). Connectivity, node count and tet count (2,608) are unchanged. The file's SHA-256 and the `problem_sha256` of meshes 3 and 5 of `upper3d_fixed_phi10` and `upper3d_roller_phi10` change; no other hash does | 11, 11.2, 15.2, 18.1; `problem_hashes.json` | `test_snapped_fixture_and_its_four_problem_hashes`, `test_gate_mesh_files_match_their_published_digests` |
| B | OD7. In `dp_prandtl_cohesion_thin_slab` the line `formulation upper.p2c-vertex.v0` becomes `control upper.p2c-vertex.v0`. The jump pair (`lower.p1d-vertex.v0`, `upper.p2d-jump-bernstein.v0`) alone decides that case's assertions and gates | 11.2, 16.4, 18.1, 19.2.2; `limit_cases.txt` | `test_cohesion_control_miss_does_not_fail_the_gate_and_a_jump_miss_does`, `test_surcharge_still_binds_continuous_p2` |

#### 19.4.1 The snapped fixture (item A, OD6)

**Why.** The two nodes lie 9.3e-7 off the line of their neighbours, an offset produced by the mesh generator. Refined once, as mesh 5
of both `phi = 10` cases, the four children of each tilted parent face give a row group that is nearly, not exactly, dependent, at 1.7e-7 and 1.9e-7
`sigma_max`. That is above `TOL_RANK` and below the level at which the checker counts a row as independent, so its rank proof (17.1) could only refuse the fixed-wall
mesh-5 Lower. On the common line all 5,332 dependent rows are proved. The mechanism is in the quirk fragment
`WP-237c-near-aligned-fixture-nodes-break-rank-proof.md` on `wp/237c-limit-checker`.

**What it invalidates.** A certificate counts only for the `problem_sha256` it names. Every `phi = 10` record on mesh 3 or mesh 5 made before
the snap therefore stops counting, although it stays true of the old mesh. Mesh 3 is a P0 gate mesh (19.3), so its jump Upper has to be solved again on both walls.

**Disclosure: decided after results.** Section 11.2 states that no gate mesh changes; this one does, by an owner decision taken after results. The
owner approved it after the checker had refused the fixed-wall mesh-5 Lower, and these certified values on the old mesh 3 had been seen:

| Case, mesh 3 | Lower | Jump Upper | P2c Upper |
|---|---|---|---|
| `upper3d_fixed_phi10` | 6.777647 | 11.412534 | 14.895715 |
| `upper3d_roller_phi10` | 6.777450 | 11.412194 | 14.864352 |

The Lower has since been certified on the snapped mesh 3 too: 6.777647 (fixed) and 6.777426 (roller). Before the decision, the
jump Upper had also been certified on the old mesh 5, at 10.094744 (fixed) and 10.092860 (roller). The snap was made so that the mesh-5 Lower could be
certified, and the note that proposed it expected a mesh-5 gap of about 0.23, inside the P4 target `MAX_GAP_3D_DP` 0.50. It changes no
gate line, limit or tolerance.

#### 19.4.2 Continuous P2 is a control on the cohesion strip (item B, OD7)

**Decision.** The owner decided on 2026-12-23 that `upper.p2c-vertex.v0` is a non-binding `control` on
`dp_prandtl_cohesion_thin_slab`, as OD3 decided for the two Tresca strips. `MAX_GAP_PRANDTL` stays 0.10 and the gate mesh stays mesh 3.
Section 19.2.2 left each Prandtl case to its own owner decision; this one covers cohesion only.

| Case | Status |
|---|---|
| `dp_prandtl_cohesion_thin_slab` | Changed: P2c is a control |
| `dp_prandtl_surcharge_thin_slab` | **Unchanged: P2c still binds** (`MAX_GAP_PRANDTL`) |

Formulation lines are not problem data (section 8), so this item changes no `problem_sha256`.

**Disclosure: decided after results.** The decision came **after** the gate mesh had been solved and certified, and it turns a gate that failed into one
that the jump pair passes. The certified values on mesh 3 (12,288 tets), against the reference 14.834712:

| Pair | Lower | Upper | Gap | `MAX_GAP_PRANDTL` 0.10 |
|---|---|---|---|---|
| jump | 13.959858 | 15.125582 | 0.080 | met |
| P2c | 13.959858 | 15.687313 | 0.117 | **missed** |

Both brackets contain the reference. The reason: continuous P2 is the control formulation (R2), not the P0 Upper, and more computing on the closed gate mesh
does not change 0.117. It is recorded so that a reader can weigh it; it is not presented as pre-registered.

**Source of the values in 19.4.** WP-237d driver `solver_study.py`, Clarabel 0.11.1, each certified by the WP-237c checker of its day, on
esmeralda, 2026-12-05 to 2026-12-15 (posted on program issue #1118 for the cohesion strip). The linear solver was `faer`, except for the
two Lowers on the snapped mesh 3, which used MKL PARDISO. They are evidence for these decisions. P0 still needs every gate row certified by one reviewed checker version.

**Not changed.** Every limit, tolerance, refusal rule and gate line; every other mesh and hash; the surcharge case; the schema and the negative fixtures.

**ADR 237 changes this amendment requires**, applied on `wp/237-limit-analysis` in the same round: OD6 and OD7 with their after-results
disclosure in its decision record, and the note in P0 exit item 4 that one gate mesh moved.

### 19.5 Amendment 5, 2026-12-23

**Record.** Amendment 5 is the fifth change after the freeze at `03f59c1a4`, on top of amendment 4. It changes text only. No value, mesh, hash, tolerance, limit,
gate line or problem definition moves, and it needs no owner decision.

| Item | Change | Sections | Executable form |
|---|---|---|---|
| A | Premise (a) of the box lemma is proved for `phi = 20` degrees, where the contract had called it unverified. Shield (1953) is the source read; the surcharge case, which that report does not treat, and the monotonicity it only asserts are derived in 16.4. The candidate cited before, Shield (1955), is a different paper | 16.4; `source` and `checked` lines of both `dp_prandtl_*_thin_slab` cases | none; `upper_ge_target` is asserted as before |

**What it settles.** `upper_ge_target` on both Drucker-Prager strips no longer rests on an unread source. **What it leaves open.** Premise (b), the collapse mechanism
behind `lower_le_target`, is recalled as before, and Shield (1954), Prandtl (1920, 1921) and Bishop (1953) have not been read. The proof covers weightless soil with associated flow only.

### 19.6 Amendment 6, 2026-12-23

**Record.** Amendment 6 is the sixth change after the freeze at `03f59c1a4`, on top of amendment 5. Five independent
reviews of checker version 0.2.0 and an adjudicator found certificates that were false, and several of the causes are
rules of this contract, not faults of the checker. This amendment repairs those rules first. Its rulings are the
orchestrator's (R13 and R14, section 18.2). They are **not owner decisions**; the two rulings added on 2026-12-24, R15 and
R16, were accepted by the owner (OD8, section 18.1). "Finding n" is the number in the adjudicated list;
every number used here is defined in this file, so no reader needs that list. Where this section changes a passage it
says so by section; the frozen text and amendments 1 to 5 otherwise stand.

An independent check of the proofs then found six gaps, named A6-1 to A6-6 here, and all six were reproduced. This text
includes their repair, before any checker implements it; the end of 19.6.6 lists them. The second evaluation of the
Lower's `eta` (item D) was added at the same time (R14).

A second independent check, of that revision, returned seven more findings, A6b-1 to A6b-7. All seven were reproduced and
are repaired here (R15); 19.6.6 lists them, with the parts of the proposals that are not adopted. The main one
changes what a certified Lower claims: its proof rested on a premise about skipped rows that the stored doubles of the
refined gate meshes do not meet. The claim now needs no premise and states a speed cap instead, the counterpart of the
Upper's stress cap.

Version 0.3.0 of the checker implemented this text and was reviewed again. The review found one false certificate, which
comes from the checker and not from a rule, and five places where a rule was silent or loose. The passages marked
*correction* repair them (R16); 19.6.6 lists them.

| Item | Change | Findings | Sections | Executable form |
|---|---|---|---|---|
| A | Reference magnitudes have a range, and an Upper field a least power, so no square under- or overflows. **Tightens** | 1, 2, 3 | 15.2, 17.3, 17.4, 19.6.1 | `within_range`; `value_range`; `test_reference_magnitudes_have_a_range`, `test_strain_too_small_for_its_translation_is_refused`, `test_defect_and_value_do_not_depend_on_units_or_field_size` |
| B | The Upper charges `psi`, never less than the dissipation of the slip, and its floor carries `rho_defect`, a proved bound on everything the final field leaves open in the virtual power, the tilt of roller facets included. The certificate states the reference stress of its stress cap, and a bracket stretches the Upper's floor to the stress of the Lower. It also states the speed ratio of its field, to which a bracket stretches the Lower's floor. **Tightens** | 4, 6, A6-1, A6-3, A6b-1 | 7, 13, 15.6, 17.4, 17.5, 17.7, 19.2.1 items 8 and 9, 19.6.2 | `flow_majorant`, `facet_tilt`, `upper_defect`, `reference_stress`, `speed_ratio`, `bracket_floors`; fixture `tilted_roller`; `test_a_fast_upper_stretches_the_floor_of_the_lower`, `test_speed_ratio_of_the_exact_mechanisms`, `test_a_quadratic_velocity_is_at_most_twice_its_nodal_values`; `test_a_tilted_roller_is_charged_and_an_aligned_one_costs_nothing`, `test_an_upper_is_a_bound_below_its_stress_cap_and_the_bracket_knows_it`, `test_reference_stress_counts_the_value_and_moments_of_a_support_query`, `test_large_translation_cannot_hide_a_dilation`, `test_missing_dilation_is_never_credited`, `test_every_open_term_of_the_virtual_power_is_charged`, `test_an_opening_jump_of_an_isochoric_body_is_charged` |
| C | `D_scale_vol` and `D_scale_jump` have floors from the field's own velocity; a violated condition without a scale has an infinite ratio. The floors **relax** a refusal (14, 15), the infinite ratio **tightens** (7) | 7, 14, 15 | 17.4, 19.2.1 item 6 | `condition_scale`, `violation_ratio`; `test_noise_does_not_set_the_scale_of_its_own_kind` |
| D | The Lower carries `load_defect`, a proved bound on what its unbalanced loads are worth against any mechanism under a speed cap, and `move_bound`, a proved bound on its distance from an exact field, by twice which it clears yield. The larger one is in the floor. A combination of rows may be skipped only if it looks like an identity, stress and loads alike. **Tightens.** Both numbers have a second, sharper evaluation in double-double arithmetic for the fields that the first cannot decide | 5, A6-2, A6-5, A6b-1, A6b-2, A6b-3, A6b-4, A6b-7 | 7, 13, 15.6, 15.8, 15.9, 17.1, 17.2, 17.3, 17.5, 17.7, 19.6.3 | `load_defect`, `reference_force`, `identity_ratio`; fixtures `leaning_rollers`, `leaning_rollers_more`, `leaning_rollers_flat_layer`, `leaning_rollers_unseen`; `test_load_defect_bounds_the_power_that_an_unbalanced_field_gains`, `test_a_roller_off_its_set_normal_costs_the_lower_too`, `test_projected_field_exists_although_combinations_are_skipped`, `test_a_dropped_coefficient_is_charged_by_both_evaluations`, `test_a_pressure_in_the_reference_load_hides_nothing_from_the_certificate`, `test_identity_ratio_accepts_a_body_with_rounded_coordinates`, `test_coordinate_constants_cover_the_change_of_every_row`; `lower_move_bound`, `skipped_combinations`; code `method_consistency`; `test_a_skipped_combination_may_not_hide_an_unbalanced_load`, `test_honest_combinations_are_identities`, `test_ray_defect_uses_the_scale_that_moved_lambda`, `exact_lower_rows`, `lower_eta_double_double`, `choose_move_bound`; code `method_move_bound`; `test_double_double_operations_stay_within_their_bounds`, `test_second_evaluation_covers_every_exact_row`, `test_second_evaluation_certifies_what_the_first_refuses`, `test_a_field_off_the_exact_rows_is_refined_or_refused`, `test_neither_evaluation_passes_a_force_error_hidden_by_pressure`, `test_method_report_says_which_evaluation_decided`, `test_lower_move_bound_covers_the_exact_correction`, `test_certified_lower_shows_its_move_bound_and_clearance` |
| E | `length_scale` and every footing lever arm lie within a factor 1e3 of `L_ref`. **Tightens** | 9 | 6, 7, 15.2, 19.6.1 | codes `length_scale`, `footing_x_ref`; `test_amendment_6_problem_rules` |
| F | An element or facet whose size or normal is not a finite, usable number is degenerate; an element far below the size of the body is degenerate too; the two owners of a facet lie on opposite sides of it. **Tightens** | 10, 12, A6b-6 | 3.3, 3.4, 19.6.1, 19.6.4 | codes `element_degenerate`, `mesh_nonconforming`; `test_an_element_far_below_the_size_of_the_body_is_refused`, `test_two_owners_of_a_facet_lie_on_opposite_sides`, `test_folded_mesh_is_refused` |
| G | A kinematic witness must lie in the admissible set, `witness_omega_eq`, exact literal zeros, item A's ranges, and must bound the load by itself, `witness_rho_defect`. **Tightens** | 3, 11, A6-4 | 11.1, 15.5 | `witness_accepted`; `test_witness_must_lie_in_the_admissible_set`, `test_a_witness_bounds_the_load_by_itself`, `test_a_fast_element_dilutes_the_residual_of_a_witness_but_not_its_defect` |
| H | The gate runs every rule that a record can be tested on alone. **Tightens** | 20 | 15.6 | `validate_certificate_form`, `validate_feasibility_form`; `test_gate_runs_every_form_rule` |
| I | The checker refuses whatever the format validators refuse: unknown or missing keys, numbers that are not JSON numbers, booleans as integers, a component fixed twice. **Tightens** | 8, 21 | 15, 15.2 | `test_amendment_6_problem_rules` |
| J | Every identified result ends in one certificate or one refusal; stage `procedure`; numerical breakdown is `conditioning`. The wording of 15.5 and 15.9 follows what the records can hold | 24, 25 | 15.5, 15.8, 15.9 | `test_breakdown_of_the_procedure_is_a_refusal` |
| K | Every record of checker versions 0.1.0 and 0.2.0, and by correction 0.3.0, loses gate standing | all | 15.6 | `WITHDRAWN_CHECKERS`; code `checker_withdrawn`; `test_records_of_withdrawn_checkers_are_invalid` |
| L | A result that no gate checker answered keeps P0 open as `unchecked`, also when another result of that mesh and formulation ended as an ordinary estimate. **Tightens** | (evaluator) | 11.3, 15.8, 17.9 | `evaluate_case`; `test_unanswered_result_is_unchecked_even_beside_an_estimate` |
| M | Coefficients that are rounding only are zero in the enforced rows. **Relaxes** a refusal | 13, 26 | 17.1, 17.5, 19.6.4 | `rounding_only`; `test_rounding_only_coefficients_are_zero_in_the_enforced_row` |

Findings 16 to 19, 22 and 23 concern the checker's code and tests and need no rule here.

**Common notation.** `u = 2^-53`, `tau_eq = 64 u`. The suffix `_ex` marks a quantity evaluated in exact arithmetic on
the stored doubles. `h_e` and `h_F` are the longest edges of an element and a facet, and

```text
s_e = h_e^3 / (6 V_e),      s_F = h_F^2 / (2 A_F)          shape numbers, both >= 1
```

because `6 V_e` and `2 A_F` are products of edges of length at most `h`. `L_ref` and `S_ref` are those of 17.7; there
`|b0|`, `|b1|` and `|F_f|` are Euclidean norms, with `F_f` and `M_f` the force and moment parts of `F0 + value F1` for
ray forms and, for a Lower, of the resultant of the field for `support`. An Upper of a `support` query has no resultant.

**Rounding facts used below.** Geometry is computed from edge vectors, never from absolute coordinates:
`6 V = (x1 - x0) . ((x2 - x0) x (x3 - x0))`, each facet's `q = (x_b - x_a) x (x_c - x_a)` in the order of 3.2,
`n = q / |q|`, `2 A = |q|`, and `grad L_f = -q_f / (6 V)`, the second route of 3.3.

- An edge component is one subtraction, so its relative error is `u`. A component of `q` is a difference of two
  products, with error at most `4u (|a_y b_z| + |a_z b_y|)`; the vector of these bounds has norm at most
  `4 sqrt2 u |a| |b|`, so `|q - q_ex| <= 5.7u h^2`. Hence `|n - n_ex| <= 5.7u s_F + 4u <= 10u s_F`, and `A` has relative
  error at most `9u s_F`.
- `6 V` inherits `5.7u h^2 . h` from its cross product and adds `4u |x1 - x0| |q|`: error at most `11u h_e^3`, relative
  error at most `11u s_e`.
- `2 A_f = 6 V / H_f >= 6 V / h_e`, with `H_f <= h_e` the height over facet `f`. So `|q_f|` has relative error at most
  `5.7u h_e^2 / (2 A_f) <= 5.7u s_e`, and every `grad L_f`, and with it every P2 gradient at a vertex, has error at most
  `18u s_e` **of its own length**.
- *Sums.* A sum of up to 32 products may be accumulated as it stands. A longer one is accumulated pairwise over blocks
  of at most 16 terms, or with compensation. Up to `2^24` terms the error is then at most `36u` times the sum of the
  absolute products. A checker that sums a long resultant row term by term does not meet this rule.

`test_rounding_allowances_cover_exact_arithmetic` compares these bounds with 60-digit arithmetic on tetrahedra flattened
down to 1e-4.

#### 19.6.1 Ranges and powers (items A, E)

**Rule.** With `TOL_RANGE_MIN = 1e-30` and `TOL_RANGE_MAX = 1e30`, each of these is finite and has a magnitude in
`[TOL_RANGE_MIN, TOL_RANGE_MAX]`:

1. in the problem document: `L_ref`, every `k` (0 stays allowed for Drucker-Prager) and every `alpha > 0`. Otherwise
   `value_range`;
2. in the checker, for the candidate and for the final field: `S_ref`, `|value|` and, for an Upper, `v_ref`; also
   `L_ref max|w| <= TOL_RANGE_MAX`. Otherwise `no_candidate`. An interior field outside the same ranges is
   `interior_field_invalid`; the zero Lower field of 17.3 step 5 needs none;
3. for an Upper, the power of the value against its own references:

   ```text
   W1 |U| >= TOL_RANGE_MIN * S_ref * v_ref * L_ref^2          support: W1 = 1.   Otherwise no_candidate
   ```

And with `TOL_LENGTH_RATIO = 1e3`: `L_ref / 1e3 <= length_scale <= 1e3 L_ref` (code `length_scale`), and for every
footing the largest distance from `x_ref` to a node of the mesh is at most `1e3 L_ref` (code `footing_x_ref`). The
longest edge of every element is at least `TOL_RANGE_MIN * L_ref`, so `h_e >= 1e-60` (code `element_degenerate`).

A value of exactly 0 ends `no_candidate`: a floor relative to it means nothing. No case has target 0.

**Why this is enough.** *Overflow.* With `h_e >= 1e-60` and `V_e >= 1e-10 h_e^3`, a strain rate is below
`100 . 1e30 / (1e-10 . 1e-60) = 1e102` and its square below 1e204; every other product in section 17 is smaller.
*Geometry.* `6 V_e >= 6e-10 h_e^3 >= 6e-190`, and `|q_f| = 2 A_f >= 6 V_e / h_e >= 6e-130`, so `|q_f|^2 >= 3e-259` and
no volume, area or squared length underflows. Coordinates resolve elements that small only next to the origin, and the
first form of this rule left them to item F, which sees them only below about 1e-77. Between the two, `|q|^2` lost digits
without a trace (finding A6b-6). *Underflow in the Upper.* A sum of squares below about
1e-323 reads as zero, so `|D_ei|`, `|e_ei|`, `|c_B|` and the slip carry an absolute error of at most 1e-161 from
underflow. In the virtual power that is at most `P L_ref^3 . 1e-160` for the volume terms, with `P = 1e3 S_ref` the
stress cap of 19.6.2. Rule 3 makes the power itself at least `1e-30 S_ref v_ref L_ref^2`, so the ratio is at most
`1e3 . 1e30 . 1e-160 / (1e-30 . 1e-30) = 1e-67`, far below `u`. The jump terms and the allowances, whose weights
`V_e |grad N_a|` are areas, give at most `1e3 . 1e10 . 1e-160 / 1e-60 = 1e-87` with a total facet area below
`1e10 L_ref^2`. *Underflow in the Lower.* It changes `sqrt(J2)` by at most 1e-161, against a clearance of at least
`1e-12 S_ref >= 1e-42`.

**Rule 3 cannot be dropped.** A range on `v_ref` alone is not enough. A bar whose strain rate is about `2^-537`, carried
by a unit translation that does no work, has `v_ref = 1` and underflowing squares: the formulas give `U = 1.667` with a
defect of 1e-9 against the exact load `sqrt3 = 1.732`. The first draft of this amendment had that gap; the test
`test_strain_too_small_for_its_translation_is_refused` holds it.

**Why the lengths are tied.** A rotation has the scale `v_ref / ell` (17.1), and a footing row holds
`omega |r| (v_ref / ell)` of the arm term. With a tiny `ell`, or an `x_ref` far from the body, that is larger than the
plate's own velocity, and the plate may move over soil at rest. The defect of 19.6.2 now charges any such gap, so these
limits are not what makes the bound true. They keep `kappa_eq` and `omega_eq` meaningful and give a plain refusal for a
document that asks for the impossible.

#### 19.6.2 Upper: the defect power (items B, C)

**What was wrong.** Three things let a false Upper pass. The equality test compares a residual with `v_ref`, so a large
rigid translation hides an open row of any size. A condition may sit below its cone by the margin, and
`k theta / (3 alpha)` then credits the missing dilation, multiplied by `1 / alpha`. And the floor said nothing about
either. The remedy measures what the final field leaves open, directly, in units of power.

**Setting.** Read the stored doubles of the final field as exact real numbers: a P2 velocity `v` on every element and
the footing motions `(u, w)`, the prescribed `d` for `support`. Take **any** stress that is in equilibrium with the
loads at some `lambda`, has continuous tractions and lies inside yield, and let `|p| <= P` with `p = tr(sigma) / 3`.
Integration by parts as in 12.4, now **without assuming that `v` satisfies any velocity, isochory or jump condition**,
gives exactly

```text
lambda W1_ex + W0_ex = sum_e int sigma : D  +  sum_F int t . j  +  sum_footing facets int t . g  -  sum_roller facets int t . v
g = u + w x (x - x_ref) - v                     support: the left side is d^T R + W0_ex
```

On `fixed` facets `v` is the literal zero at all six nodes, and restrained components are literal zeros, so neither
contributes.

**Pointwise bound.** With `sigma = s + p I`, `D = e + (theta/3) I` and yield `|s| <= sqrt2 (k - 3 alpha p)`,

```text
sigma : D = s : e + p theta  <=  sqrt2 k |e| + p (theta - 3 sqrt2 alpha |e|),        -P <= p <= min(P, k / (3 alpha))
```

The right side is linear in `p`, so its largest value is at an end of the interval. If the bracket is non-negative,
`p <= k / (3 alpha)` gives `k theta / (3 alpha)`; otherwise `p = -P` gives
`sqrt2 k |e| + P (3 sqrt2 alpha |e| - theta)`. For `alpha = 0` the two ends give `sqrt2 k |e| + P |theta|`. So in every
case `sigma : D <= psi(D) + P zeta(D)`, with

```text
alpha > 0:   psi = max( k theta / (3 alpha),  sqrt2 k |e| ),     zeta = max( 0, 3 sqrt2 alpha |e| - theta )
alpha = 0:   psi = sqrt2 k |e|,                                  zeta = |theta|
```

On an interior facet `t . j = sigma : sym(j (x) n)` (12.2): the same `psi` and `zeta` hold with `theta = o = n . j`,
`|e| = sqrt(s^2/2 + 2 o^2/3)` and the strength of the region of `e-`. On an admissible field `zeta = 0` and `psi` is the
dissipation `pi` of 4.3 or `pi_J` of 12.2, so nothing changes there. Off it, `psi` never credits a missing dilation.
`test_flow_majorant_bounds_the_stress_power_and_is_attained` checks the bound and that a stress reaches it.

**Integrals.** `D(x)` is linear on an element and `j(x)` is a convex combination of the `c_B`. `psi` and `zeta` are
convex and positively homogeneous, so Jensen gives, as in 12.4 and 13, `int psi(D) dV <= sum_i (V/4) psi(d_i)` and
`int psi(j) dA <= sum_B (A/6) psi(c_B)`, and the same for `zeta`.

**Boundary terms.** On a trace-free tensor `|s n| <= sqrt(2/3) |s|`, so with `3 alpha <= sqrt3` and `k <= S_ref <= P / 1000`

```text
|t| <= |s n| + |p| <= (2/sqrt3)(k + 3 alpha P) + P <= 1.155 k + 2P + P <= 4P
```

A P2 function on a facet satisfies `|g(x)| <= max_a |g_a| . sum_a |N_a(x)|`. The sum is at most 5/3: if every
`L_i <= 1/2` it equals `3 - 4 (L_1^2 + L_2^2 + L_3^2)`, largest at the centroid; if one `L_i > 1/2` it is at most 3/2.
So `int |g| dA <= 2 A max_a |g_a|` over the six nodes.

*Roller facets.* The rows use the set normal `n_S`, but the traction in the identity belongs to the facet's own exact
normal `n`, and `TOL_GEOM_PLANE` lets the two differ. The stress of the claim satisfies the tangential rows
`t1 . sigma n_S = t2 . sigma n_S = 0`, and `n_S`, `t1`, `t2` are orthogonal, so `sigma n_S = c n_S`: the normal of the
**set** is a principal direction, the normal of the facet need not be. Write `n = cos(delta) n_S / |n_S| + sin(delta) w`
with a unit vector `w`. The 2-norm of `sigma` is at most `sqrt(2/3) |s| + |p| <= 4P`, as for `|t|` above, so

```text
|t . v| = |v . sigma n| <= 4P ( |n_S . v| / |n_S| + |sin(delta)| |v| )
```

The angle comes from the edges `a = x_b - x_a`, `b = x_c - x_a` of the facet, with `q = a x b`: the algebra gives
`n_S x q = a (n_S . b) - b (n_S . a)`, and `|n_S x q| = |n_S| |q| |sin(delta)|`. Both products vanish on an exact plane,
so

```text
delta_F = 2 [ |a| ( |n_S . b| + tau_eq (|n_S| . |b|) ) + |b| ( |n_S . a| + tau_eq (|n_S| . |a|) ) ] / |q|   >=  |sin(delta)|
```

with `|n_S| . |a|` by components. A computed product `n_S . a` of stored doubles has an error below `5u (|n_S| . |a|)`,
which `tau_eq` covers, and the factor 2 covers the relative error of `|q|`, below 1e-5 for every admitted element.
`delta_F` is exactly 0 on a wall normal to a coordinate axis whose nodes share that coordinate. Without this term a
block 20 high that slides between two rollers, one tilted by 9e-10, had `U = 1` with a defect of 3.8e-8 while a uniform
stress of mean part `-1000 S_ref` carried 1.0000175.

**The rule.** `P = TOL_STRESS_CAP * S_ref`, with `TOL_STRESS_CAP = 1e3` and the `S_ref` of the final value (17.7, no
`sigma` term). Evaluate on the final field:

```text
volume    Z_V = sum_e sum_i (V_e/4) zeta_ei         jump    Z_J = sum_F sum_B (A_F/6) zeta_FB        (interior facets of a broken space)
boundary  B   = sum over footing facets of 2 A max_a ( |g_a| + 4 tau_eq (|v_a| + |u| + |w| |r_a|) )
              + sum over roller facets of  2 A max_a ( |n_S . v_a| + delta_F |v_a| + 4 tau_eq (|n_S| . |v_a|) )      |n_S| . |v_a| by components
charge    C   = sum_e sum_i (V_e/4) L_psi rho_ei + sum_F sum_B (A_F/6) L_psi rho_FB
work      R   = 2 tau_eq s_max ( D + W0_abs + |U| W1_abs )

E = P (Z_V + Z_J) + 4 P B + C + R,          rho_defect = 2 E / (W1 |U|)          support: W1 = 1 and no W1_abs term
```

- `D = sum (V/4) psi + sum (A/6) psi`, and the certified value is `U = (D - W0) / W1`, or `D - W0` for `support`.
- `d_ei` is evaluated from velocity **differences**, `d_ei = sum_a sym(grad N_a(x_i) (x) (v_a - v_i))`, which is exact
  algebra because the gradients sum to zero, and `c_B` from nodal jumps `j_a = v+_a - v-_a`. The allowances are

  ```text
  rho_ei = 4 tau_eq s_e sum_a |grad N_a(x_i)| |v_a - v_i|,        rho_FB = 4 tau_eq s_F sum_a |beta_Ba| |j_a|,       c_B = sum_a beta_Ba j_a   (12.1)
  ```

  and they enter `zeta` before the maximum: `zeta = max(0, 3 sqrt2 alpha |e| - theta + rho)`, or `|theta| + rho`.
- `L_psi = max(sqrt2 k, k / (sqrt3 alpha))`, or `sqrt2 k` for `alpha = 0`, is the Lipschitz constant of `psi`. `s_max`
  is the largest shape number of the mesh. `W0_abs` and `W1_abs` sum `|weight| |load component| |velocity component|`
  over every elementary product of 10 and 12.3, footing powers included.
- `r_a` is `x_a - x_ref` at a vertex and the mean of the two vertex arms at a mid-edge node.
- *Correction (19.6.6), what the setting above implies:* on a footing facet `g_a = u + w x r_a - v_a` with `(u, w) = d`, the
  prescribed motion, for a `support` query, and with the field's own `(u_f, w_f)` for the ray forms. The allowance takes
  the same `(u, w)`. The left side of the identity is `d^T R + W0`, so a gap to the field's own `V` proves a bound on
  `V^T R`, another quantity. The rows `V = d` do not close that difference: they hold up to `tau_eq v_ref`, and one
  detached body at speed 1e16 makes that larger than `d`.

The result is refused with `equality_ill_conditioned` when `rho_defect > TOL_FLOOR_MAX`.

**The allowances cover rounding, without a second-order remainder.** One term of `d_ei` has relative error at most
`18u s_e + 5u` (gradient, factor, difference, product, halving) and the ten-term sum adds `10u`, so the tensor error is
at most `33u s_e N`, `N = sum_a |grad N_a| |v_a - v_i|`. `zeta` has Lipschitz constant `sqrt(18 alpha^2 + 3) <= 3` in
the Frobenius norm, and evaluating it from `d` adds at most `10u N`: together at most `109u s_e N`, inside
`rho_ei = 256u s_e N`. For a jump, `n` contributes `10u s_F` and the rest `15u`, so the tensor error is at most
`25u s_F sum_a |beta_Ba| |j_a|`, and three times that, `75u`, is inside the `256u` of `rho_FB`. The error of `psi` is at
most `L_psi` times the tensor error, which `C` covers. Volumes, areas, weights and sums contribute relative errors of at
most `(11 s_max + 10 + 36) u <= 57u s_max < tau_eq s_max` to `D`, `W0_abs` and `W1_abs`, which `R` covers twice. Every
inequality is exact: `psi` and `zeta` are Lipschitz functions and the powers are linear, so no term was dropped.

**Theorem (Upper).** Every such stress carries `lambda <= U + rho_defect |U|`. For a stress with `|p|` up to `P' > P`
the bound holds with `rho_defect P' / P`.

*Proof.* The identity and the bounds above give `lambda W1_ex <= D_ex - W0_ex + P (Z_V_ex + Z_J_ex) + 4 P B_ex`.
Replacing every exact term by its computed one and its allowance, `lambda W1_ex <= U W1_ex + E`, where the replacement
of `U W1` by `U W1_ex` uses the `|U| W1_abs` part of `R`. The same part shows
`|U| |W1_ex - W1| <= E / 2 = rho_defect W1 |U| / 4`, and `rho_defect <= 1e-6`, so `W1_ex >= (1 - 1e-6) W1`. Hence
`lambda - U <= E / W1_ex <= 2 E / W1`. The rest of the factor 2 covers the rounding of `E` itself, a sum of non-negative
products with relative error below `128u s_max <= 2.5e-5` for the flattest admitted element. Terms with `P` grow in
proportion to it and the others do not.

**How to read the stress cap.** The Upper bounds the load of every stress whose mean part stays below 1000 reference
stresses, and by no more than a proportional floor beyond that. The cap is part of the claim, so the certificate states
`reference_stress`, and sections 7 and 13 say the same. It cannot be dropped: a direction of a `support` query that
misses the flow cone by 9e-13 passes every margin and gives `U = 1.166` with `rho_defect` 1.1e-9, and the exact value is
infinite. It is reached only by stresses with a mean part of 1e12 `k`.

For a **bracket** the statement is complete. The stress of the Lower has components of at most
`reference_stress(Lower)`, and so has its mean part. The Lower's own cap is a speed ratio (19.6.3), and the Upper states
that of its field. The bracket therefore uses

```text
floor_upper = floor(Upper) * max( 1, reference_stress(Lower) / (TOL_STRESS_CAP * reference_stress(Upper)) )
floor_lower = floor(Lower) * max( 1, speed_ratio(Upper) / TOL_SPEED_CAP )
```

and `L - floor_lower <= U + floor_upper` holds for any two true certificates of one query. *Proof.* Write the identity of
19.6.3, step 1, for the final stress of the Lower and the final velocity of the Upper. Both fields are what they are:
the stress leaves the loads `r` open and lies inside yield, and the velocity leaves open the conditions that `E` measures.
The terms with `r` are at most `R speed`, by step 2 there with `speed` of 17.7. The rest is the identity of this section,
whose open terms are at most `E`, with the terms in `P` stretched to the mean stress of the Lower. On a roller facet the
part of `v` along the facet belongs to the first group and the part along its normal to the second. So
`L W1_ex <= U W1_ex + E_stretched + R speed`, and dividing by `W1_ex` gives the two floors. With a plain floor a Lower
whose stress is above the cap, or an Upper whose field is faster than the cap, could meet the other in a false
`contradiction`, which stops the program. On the stored results `S_ref / |value|` is between 1 and 2.6 and the factor is
1. That some collapse load needs a larger mean stress is not excluded here; it raises the floor in proportion.

*Not adopted: `zeta = 0` for `alpha > 0`.* A repair could push every condition strictly inside its cone and leave
`Z_V = Z_J = 0`. The claim would keep its cap all the same, because the allowances `rho`, the boundary terms and the
conditions that the rows force to zero remain, all multiplied by `P`. The rule would refuse stored jump Uppers for a
charge of 1e-15 and remove nothing from the statement.

**What it replaces.**

- `psi` replaces the plain formulas in the **certified** value only. Step 1 of 17.4 still compares the stored value with
  the plain formulas, so no result document changes.
- *19.2.1 item 8* charged a `Z` condition `max(0, pi)`. `psi >= 0` holds at every condition, so `Z` needs no rule of its
  own. The sums `Z_V`, `Z_J` and `C` run over **every** condition, `Z` included.
- `kappa_eq` no longer carries the Upper's soundness: `E` measures the final field itself. The proof of `kappa_eq` stays
  required as before; dropping it would be a further relaxation and is not made here.
- **Scales are a screen, not a proof.** The acceptance `c~ <= TOL_CONE_MARGIN * D_scale` stays, but a violation that it
  tolerates is now charged in full through `zeta`. That is why one scale per kind suffices where finding 7 asked for one
  per region: a strong region whose violation hides behind a fast weak one pays `P (V/4) zeta`.

**Scales (item C).**

```text
D_scale_vol  = max( max |D_ei|_F,  v_ref / L_ref )        D_scale_jump = max( max |c_B|,  v_ref )
```

with the `v_ref` of the same field, for the candidate, the final and the interior field alike. A field whose optimum is
continuous has jumps made of solver noise, and a rigid block has a strain rate made of rounding; a ratio to that noise
refused exact mechanisms. The floors remove this, and the charge above makes them safe. If a condition is violated and
its scale is still zero, its ratio is `+infinity`, not 0.

#### 19.6.3 Lower: the load defect and the move bound (item D)

**What was wrong.** The equality test holds each row to `omega` of its natural size, `sum_j |a_ij| d_j`. In a closed von
Mises body a uniform pressure costs nothing, so a producer can raise `S_ref` and hide force errors far above the
collapse load. Nothing said what such an error is worth. Two numbers answer that, and a certificate needs both:

- `load_defect` bounds what the unbalanced rest of the final field can gain against a mechanism. It carries the **claim**
  (first theorem). It needs no rank, no `kappa_eq` and no premise about the rows.
- `move_bound` bounds the distance from the final field to a field that satisfies the rows exactly, and yield is cleared
  by twice that distance. It shows that such a field **exists** (second theorem). When no combination of rows had to be
  skipped, the claim then holds without its speed cap.

**Coefficient sizes.** `a_ij` comes from sums that can cancel, so its error is not relative to `a_ij`. Give every
structural stress entry of a row, computed zeros included, a size `a_bar_ij` and a shape `s_ij`:

| Row | Structural entries | `a_bar_ij` | `s_ij` | Error of `a_ij` |
|---|---|---|---|---|
| Equilibrium of `e`, component `c` | the three components in row `c` of `N`, at each vertex `i` | `\|grad L_i\|` | `s_e` | `18u s_ij a_bar_ij` |
| Continuity; free and traction facets | the three components in row `c` of `N` | 1 | `s_F` | `10u s_ij a_bar_ij` |
| Symmetry | all six | 1 | 1 | `10u`; `n_S` is defined as the double of section 5 |
| Footing force | as a traction row, at each facet vertex | `A_F / 3` | `s_F` | `22u s_ij a_bar_ij` |
| Footing moment, component `c` | the components in the two other rows of `N` | `A_F r_F / 3`, `r_F = max_a \|x_a - x_ref\|` | `s_F` | `26u s_ij a_bar_ij` |

The moment size follows from section 6: vertex `b` has the arm `sum_a A w_ab (x_a - x_ref)`, and `sum_a w_ab = 1/3`. The
coefficients of `lambda` and the right sides are data of the problem and carry no error.

**The rule.** Let `x` be the final field, `d` its scales (`S_ref` with the final `sigma`; `|lambda|`), `r_i` the residual
of the original row `i`, and `m_i = max_j |a_ij| d_j` over the unknowns of the reduced enforced row, the divisor that
`A_hat` uses (17.1). By the first evaluation,

```text
open_i      = |r_i| + tau_eq ( sum_j s_ij a_bar_ij |x_j| + |a_i,lambda| |lambda| + |g_i| )                                    every row, skipped or not

R           = sum_i q_i open_i + 6 S_ref sum_F A_F delta_F                                                                    F over the roller facets, delta_F of 19.6.2
              q_i = V_e for equilibrium;  A_F / 3 for continuity, free, traction and symmetry rows;  1 for a footing force;  1 / L_ref for a footing moment
F_ref       = sum_e V_e |b1_e| + sum_F (A_F / 3) sum_a |t1_Fa| + sum_f ( |F1_f| + |M1_f| / L_ref )                              F1_f, M1_f the force and moment parts of F1

load_defect = 2 TOL_SPEED_CAP R / ( F_ref |value| )                                                                           ray forms
load_defect = [ 2 TOL_SPEED_CAP R max_f max( |d_u| , L_ref |d_w| ) + tau_eq sum_j s_j c_bar_j |x_j| ] / |value|                support

eta_i       = open_i / m_i      with the larger of the original and of the enforced residual (item M) as |r_i|                 rows of the reduced system
move_bound  = eps = 2 kappa_eq max( |eta|_2 , omega_eq )

accept only if   load_defect <= TOL_FLOOR_MAX,   eps <= TOL_FLOOR_MAX   and   4 kappa_eq ( C_A + |Z^T a_lambda|_2 ) <= 1       else equality_ill_conditioned
                 max g / S_ref <= -( TOL_CONE_MARGIN + 2 eps )                                                                 else cone_violation_too_large
```

`Z`, `a_lambda` and `C_A` are defined with the skipped combinations below, `s_j` and `c_bar_j` with `rho_defect`. `F_ref`
is the total size of the reference load. The factor 2 in `load_defect` covers the rounding of `R`, `F_ref` and `value`.

The rows of the reduced system define `eta`. A literal zero does not count in `m_i`, and because its value is 0 it adds
nothing to the allowance. A row whose large coefficients all belong to literal zeros therefore has a small `m_i` and a
relatively large `eta_i`; that is the size of its real uncertainty, since `kappa_eq` is proved with the same divisor. `d`,
`m_i`, `kappa_eq` and `eps` belong to **one** set of scales, and the second theorem below holds for any positive one: a
checker may keep the scales of the candidate, and the `kappa_eq` proved with them, for the final field, if it uses the
same `S_ref` in the clearance. **Repair** (17.3 step 4) is triggered when `g_ei > -(TOL_CONE_MARGIN + 2 eps) S_ref` at
some vertex, with the `eps` of the projected field. It aims at twice the clearance:
`m = 2 (TOL_CONE_MARGIN + 2 eps) S_ref`, `mu = max (g + m) / (g - g_int)` over the vertices with `g > -m`, and it needs an
interior field with `g_int <= -max(TOL_INTERIOR_MIN S_ref, 2 m)` everywhere. After it every vertex has `g <= -m`, by
convexity. `eps` and `load_defect` are then computed again on the final field.

For the ray forms `rho_defect = max( eps * max(1, |value_candidate| / |value_certified|), load_defect )`: `lambda` moves
by at most `eps` times its scale `d_lambda`, which is the candidate's or the certified value, whichever set of scales
was kept, and the floor is relative to the certified one. After a repair of a positive value the candidate's is the
larger. For `support`, with `c_bar_j = sum_c |d_c| a_bar_cj` over the footing rows and `s_j` the largest `s_cj`,
`rho_defect = max( [ eps S_ref |c_bar|_2 + tau_eq sum_j s_j c_bar_j |x_j| ] / |value|, load_defect )`. Both are at most
`TOL_FLOOR_MAX`.

**What the certificate claims.** A *mechanism* of the stored body is a velocity `v`, smooth in each element and with
jumps across its facets, and a motion `(u_f, w_f)` of each footing, such that `v = 0` on fixed facets, `n . v = 0` on
every roller facet with **that facet's own exact normal**, `v` is rigid on the footings, restrained components are 0,
and the strain rates and jumps obey the flow rule. `D(v)`, `W0(v)` and `W1(v)` are its exact dissipation and powers.
Then

```text
U(v)     = ( D(v) - W0(v) ) / W1(v)                                    ray forms, W1(v) > 0;     D(v) - W0(v) for support, with the prescribed motion
speed(v) = max( sup |v| ,  max_f |u_f| ,  L_ref max_f |w_f| )
a(v)     = F_ref speed(v) / W1(v)     ray forms;       speed(v) / max_f max( |d_u| , L_ref |d_w| )     support
```

`a(v)` is the *speed ratio*: the fastest point against the mean speed at which the reference load works. It is at least 1,
because `|W1(v)| <= F_ref speed(v)`.

**Theorem (Lower, first).** Let the final field satisfy the yield test. Every mechanism of the stored body has

```text
U(v) >= value_certified - floor * max( 1 , a(v) / TOL_SPEED_CAP ).
```

*Proof, step 1: the identity.* Let `r_ex` be the exact residuals of the original rows on the stored doubles, `sigma-` and
`sigma+` the stresses on the two sides of an interior facet, `n` the exact normal outward from the first. In an element
`int sigma : D(v) = oint v . sigma n - int v . div sigma`, and `div sigma = sum_i N(grad L_i) sigma_i` is constant and
equals `-(b0 + lambda b1) + r_ex,e`. On an interior facet `v- . sigma- n - v+ . sigma+ n = -[v] . sigma- n +
v+ . (sigma- n - sigma+ n)`, `[v] = v+ - v-`. Summing over the elements,

```text
lambda W1(v) + W0(v) = int sigma : D(v) dV + sum_F int_F [v] . sigma- n dA  + T

T = sum_e int_e v . r_ex,e  -  sum_interior int v+ . r_ex,F  -  sum_free,traction int v . r_ex,F  -  sum_roller int v . sigma n  -  sum_f ( u_f . r_ex,F_f + w_f . r_ex,M_f ).
```

Fixed facets give nothing because `v = 0`, and restrained components give nothing because they are 0.

*Step 2: `|T| <= R speed(v)`.* An equilibrium residual is constant in its element and gives at most
`V_e |r_ex,e| speed(v)`. A facet residual is linear on its facet and its length is a convex function, so
`int_F |r_ex,F| dA <= (A_F / 3) sum_a |r_ex,Fa|`; and the length of a vector is at most the sum of its components. A
footing residual gives `|u_f| |r_F| + (L_ref |w_f|) (|r_M| / L_ref)`. *Rollers.* Write `sigma n_S = c n_S + tau` with
`tau` normal to `n_S`. The two rows of a vertex are the components of `tau`, so `|tau| <= |r_1| + |r_2|`. The exact
normal of the facet is `n = cos d n_S + sin d m` with a unit `m` normal to `n_S`, and `v . n = 0` gives
`cos d (v . n_S) = -sin d (v . m)`. Hence `v . sigma n = cos d (v . tau) + sin d v . (sigma - c I) m`. The number
`c = n_S . sigma n_S` lies between the principal stresses, so `|sigma - c I|_2 <= 2 |sigma|_2 <= 6 S_ref`, the last
because no component of `sigma` exceeds `S_ref`. With `sin d <= delta_F` the facet gives at most
`[ (A_F / 3) sum_a (|r_1a| + |r_2a|) + 6 S_ref A_F delta_F ] speed(v)`.

*Step 3: yield.* `sigma` in an element is a convex combination of its four vertex values, which satisfy yield, so
`sigma : D(v) <= pi(D(v))` and `[v] . sigma- n <= pi_J([v])` everywhere. The two sums of step 1 are at most `D(v)`.

*Step 4: rounding.* `|r_ex,i| <= open_i` for every row. The error of a computed residual is at most `36u` of the absolute
products (summation) plus at most `26u s_ij` of them (coefficients): `36 + 26 = 62 < 64`. For the second evaluation it is
the table below. The relative errors of volumes, areas and sums are at most `57u s_max <= 2.5e-5` as in 19.6.2, and the
factor 2 covers them.

So `lambda W1(v) <= D(v) - W0(v) + R speed(v)`, and dividing by `W1(v)` gives
`lambda - U(v) <= (R / F_ref) a(v) <= load_defect |lambda| a(v) / TOL_SPEED_CAP`, with the factor 2 to spare. For
`support` the same line reads `d^T R <= U(v) + R speed(v)`, and the second term of its `load_defect` is the rounding of
`d^T R`. QED.

Read as statics, the same steps say that the final field **is** an exact, admissible stress of the stored body, for loads
that differ from the stated ones by body forces, tractions and resultants of total size at most `R`.

**What the speed cap is for.** Steps 1 to 4 hold for every mechanism; the cap, `TOL_SPEED_CAP`, only fixes the number
that the floor quotes. It cannot be dropped, because a stored body can have mechanisms that the body one meant does not
have. Take a block in tension along `z` between two rollers, free along `y`, with load `2 k`. Let the walls lean,
`x = -d z` and `x = 1 + 2 d z`. When the block rises at speed `c` the walls let it widen at the rate `s = 3 d c`. The
mechanism with strain rates `(s, -1 - s, 1)` has `W1 = 1 + s` and `D = 2 k sqrt(s^2 + s + 1)`, and
`U = 2 k sqrt(s^2 + s + 1) / (1 + s)` is smallest at `s = 1`: `sqrt3 k`, **for every `d > 0`**. So the exact load of the
stored doubles jumps by 13% when a wall leans by any amount, and for `d = 4e-14` that is a few hundred roundings of a
coordinate. The mechanism needs the speed ratio `2 s / (3 d (1 + s)) = 1 / (3 d) = 8e12`. At the cap the same formula
gives `U = 2 k (1 - 750 d)`, a loss of 3e-11, and `load_defect` is above it. Nothing that a certificate says about such
a body is false, but its value belongs to the body with parallel walls. On 342 stored Uppers, continuous and with jumps,
up to 36,772 tetrahedra, `speed_ratio` is between 2.0 and 19.8. That some collapse load is governed by a mechanism above
the cap is not excluded here; the floor then grows in proportion.

*The factor 2 of `speed_ratio`.* On a tetrahedron the absolute P2 shape functions sum to
`sum_i |L_i (2 L_i - 1)| + 4 sum_(i<j) L_i L_j`. With `4 sum_(i<j) L_i L_j = 2 (1 - sum L_i^2)`: when no `L_i` exceeds
1/2 the sum is `3 - 4 sum L_i^2 <= 2`, with equality at the centroid. When `L_1 > 1/2` it is
`3 - 2 L_1 - 4 (L_2^2 + L_3^2 + L_4^2) <= 3 - 2 L_1 - (4/3) (1 - L_1)^2`, which falls with `L_1` and is at most 5/3. So
`sup |v| <= 2 max_a |v_a|`.

**Theorem (Lower, second): an exact field nearby.** Let `Z` be the orthonormal basis of the skipped combinations, and
`A_ex` the exact **original** rows, coefficients that item M drops included, with the same divisors `m_i` and scales
`d_j`, on the unknowns that are not literal zeros. If `4 kappa_eq (C_A + |Z^T a_lambda|_2) <= 1`, there is a field `y`
that satisfies yield everywhere, has `|(y - x) / d|_2 <= 2 kappa_eq |eta|_2 <= eps`, satisfies every combination of the
rows of the reduced system orthogonal to `Z` exactly, and leaves at most `2 |eta|_2` in the combinations of `Z`:

```text
( I - Z Z^T ) ( A_ex y_hat - g_hat ) = 0,         | Z^T ( A_ex y_hat - g_hat ) |_2 <= 2 |eta|_2,         y_hat = y / d.
```

*Proof.* Every row of `A_hat` has an entry of magnitude 1, so `sigma_max(A_hat) >= 1` and the smallest kept singular
value is at least `1 / kappa_eq`. By the consistency rule below, `|Z^T A_hat|_2 <= zeta = C_A + |Z^T a_lambda|_2`, with
`kappa_eq zeta <= 1/4`. Let `N` be the span of the trailing left singular vectors of `A_hat`, as many as `Z` has
columns. A unit vector of `Z` has a component of at most `kappa_eq zeta <= 1/4` outside `N`. The two spaces have the
same dimension, so a unit `w` orthogonal to `Z` has a component of at most 1/4 inside `N`, and
`|w^T A_hat| >= sqrt(15/16) / kappa_eq >= 0.968 / kappa_eq`. The entries of `A_ex` differ from those of `A_hat` by the
errors of the table and by the dropped coefficients, so `|A_hat - A_ex|_F <= C_A <= 1 / (4 kappa_eq)` and
`|w^T A_ex| >= 0.718 / kappa_eq > 1 / (2 kappa_eq)`. On the combinations orthogonal to `Z` the matrix `A_ex` therefore
has full rank, with every singular value above `1 / (2 kappa_eq)`. With `r_ex / m` the scaled exact residual at `x`, the
equation `(I - Z Z^T)(A_ex z + r_ex / m) = 0` has a solution with
`|z|_2 <= 2 kappa_eq |r_ex / m|_2 <= 2 kappa_eq |eta|_2`, by step 4 above, and `y = x + diag(d) z`. What it leaves in
`Z` is `|Z^T (A_ex z + r_ex / m)|_2 <= |eta|_2 + (zeta + C_A) 2 kappa_eq |eta|_2 <= 2 |eta|_2`, because
`kappa_eq (zeta + C_A) <= 1/2`. This holds for the exact matrix itself, so there is **no second-order remainder**.
*Yield.* The stress components of one vertex move by at most `eps S_ref` in the 2-norm. `sqrt(J2) + alpha I1` changes by
at most `(1 + sqrt3 alpha) <= 2` times that: `sqrt(J2) = |s| / sqrt2 <= |sigma|_F / sqrt2 <= |sigma|_2` over the six
Voigt components, and `|I1| <= sqrt3 |sigma|_2`. So `g(y) <= g(x) + 2 eps S_ref <= -TOL_CONE_MARGIN S_ref`, and the
margin covers the rounding of `g`. QED.

*Without a cap.* Suppose that no combination is skipped by route 2 or 3 of 17.1, that every coefficient that item M
drops is exactly 0 in the exact row, and that `delta_F = 0` on every roller facet. Then `y` satisfies every row of the
stored body exactly, `lambda_max >= lambda_y >= value - eps d_lambda >= value_certified - floor`, and no speed cap is
needed. The method report shows the first condition (`consistency` is `null`); the other two hold on axis-aligned walls.
In every other case the first theorem is the claim, and the second says how close an exact field is and what it leaves
open. For `support`, `d^T R` is linear in the stress with coefficients of size `c_bar_j`, which gives the first part of
its `rho_defect`.

*What was here before.* The first form of this section had one theorem and a **premise**: the claim was about a body
whose skipped combinations are exact identities. On the refined gate meshes the stored doubles are not such a body
(finding A6b-1). A tetrahedron cut into eight children has two dependent combinations of its rows in exact arithmetic on
ideal coordinates. On 60 such clusters of each mesh-5 problem, whose midpoints were rounded, all 60 skip combinations,
and 50 have a larger rank in exact arithmetic on the stored doubles than the procedure keeps. So the premise failed
there, by roundings, and the second evaluation below measured the rows of the stored doubles while the proof spoke of
another body (finding A6b-2). Both theorems now speak of the stored doubles only.

**Two evaluations of `open_i`.** The rounding term of the formula above charges 64 `u` of every product, whether the field
satisfies the exact rows or not. On a large mesh this term, times `kappa_eq`, is all there is: with 20,864 tetrahedra it
gives `|eta|_2` about 3e-11 for a field whose exact residual is about 2e-14. The second evaluation computes the residual
of the **exact** rows, built from the stored doubles, in double-double arithmetic: a number is an unevaluated sum of two
doubles, and sums and products use error-free transformations. The rounding term is then of the order of `u^2`. The
order is:

1. evaluate the first form on the projected field. If `2 kappa_eq |eta|_2 <= TOL_FLOOR_MAX` and
   `load_defect <= TOL_FLOOR_MAX`, it decides (`double`);
2. otherwise evaluate the second form below on the same field; it decides (`double_double`), for `eta` and `load_defect`
   alike;
3. if one of the two numbers is still above the limit, the residual is real. Correct the field as the projection of 17.3
   does, by `x -= diag(d) A_hat^+ (r_dd / m)` with the double-double residual, and evaluate again; at most three times,
   and only while the larger of the two numbers falls;
4. repair with that `eps`, and evaluate the same form on the final field. If the first form had decided and now exceeds
   the limit, the second one replaces it.

Every limit is the same for both forms. The method report says which one decided, and states the two numbers of the first
evaluation on the field on which that was decided (15.9).

*Exact rows.* The rows are linear, so a row may be multiplied by any `c_i > 0`. The factor below removes every division,
and a square root enters only the load terms of a traction facet. `N(q)` is the operator of 2.1 for the vector `q` in
place of `n`; `A n = q / 2`.

| Row | `c_i` | Row times `c_i` | Error over `c_i`: stress terms, in `u^2 a_bar_ij \|x_j\|`; load terms, in `u^2` of themselves |
|---|---|---|---|
| Equilibrium | `6V` | `-sum_i N(q_i) sigma_i + 6V (b0 + lambda b1)` | `63 s_e`; 20 |
| Continuity, free | `\|q\|` | `N(q) (sigma+ - sigma-)`, or `N(q) sigma` | `31 s_F`; none |
| Traction | `\|q\|` | `N(q) sigma - \|q\| (t0 + lambda t1)` | `60 s_F`; 17 |
| Symmetry | `\|t1\|` | `t . N(n_S) sigma`, `t = t1 = e_m x n_S` and `t = t2 = n_S x t1` | 45; none |
| Footing force | 6 | `sum_F sum_b N(q) sigma_b - 6 (F0 + lambda F1)` | `97 s_F`; 80 |
| Footing moment | 24 | `sum_F sum_b (x_b + sum_a x_a - 4 x_ref) x N(q) sigma_b - 24 (M0 + lambda M1)` | `116 s_F`; 80 |

`n_S` is a double by definition (section 5), and `e_m x n_S` only permutes its components, so `t1` is exact.
**Coefficients that item M drops are kept here**: the residual is that of the original row, which is what both theorems
use. The first form of this table left them out, and no term charged them (finding A6b-3); on a constructed row the
reported `|eta|_2` was 3e-15 where the exact residual was 1.8e-14. With `r_dd,i` the computed value of a row divided by
the computed `c_i`,

```text
open_i = 1.001 |r_dd,i| + TOL_DD_ROUNDING_FACTOR u^2 ( sum_j s_ij a_bar_ij |x_j| + |a_i,lambda| |lambda| + |g_i| )             second evaluation, every row
eta_i  = open_i / m_i                                                                                                          rows of the reduced system
```

`TOL_DD_ROUNDING_FACTOR` is 256, and `s_ij`, `a_bar_ij` and `m_i` are those of the first evaluation. `eps`, the
clearance, `load_defect` and `rho_defect` use these in the same formulas.

*Derivation of the table.* The operations are `TwoSum` and `TwoProd`, which are exact, and three double-double
operations with proved relative errors (Joldes, Muller and Popescu, 2017, without fused multiply-add): sum
`3u^2 + 13u^3`, also under cancellation, and product `7u^2`; a square root by one Newton step on the rounded root has
`8u^2`. Terms of order `u^3` are inside the roundings up.

- An edge is an exact pair by `TwoSum`. A component of `q` is a difference of two products, error at most
  `10u^2 (|a_y b_z| + |a_z b_y|)`, so `|dq| <= 14.3 u^2 h^2`: relative to `|q|` that is `14.3 s_F u^2` on its own facet
  and `14.3 s_e u^2` in an element, as in the common rounding facts.
- `6V` adds a product and two sums, `13u^2 h^3`, to `14.3u^2 h^3`: relative error at most `27.5 s_e u^2`. `|q|` has
  relative error at most `(28.6 s_F + 13) / 2 + 8 <= 29 s_F u^2`.
- *Equilibrium.* `q` 14.3, product 7, a pairwise sum of 14 terms 12, all times `s_e`: 34. Dividing by the computed `6V`
  adds 27.5 to the stress terms, and nothing to the loads, which were multiplied by the same number: they keep 7 + 12.
- *Continuity, free.* 14.3 + 7 + 9 for six terms. The row is homogeneous, so the error of `|q|` only scales `r_dd`.
  *Traction.* 14.3 + 7 + 9 for five terms, and 29 for dividing the stress terms by `|q|`.
- *Symmetry.* The two components of `t2` in a coefficient 9, their products with components of `n_S` and the sum 10, the
  product with `sigma` 7 and six terms 9; every coefficient is at most 1.
- *Footings.* The sums of this evaluation are pairwise throughout, so up to `2^24` terms have 24 levels, 72. With `q`
  14.3, product 7 and the sum of the two facets that may share a vertex 3: 97. The moment arm is three sums of exact
  differences, 9, its length is at most `4 r_F`, and the product with `q` and the difference of two such products add
  10.
- *The last steps.* Dropping the low parts of the row and of `c_i`, one division, and the rounding of `open_i` change
  `|r_dd,i|` by a few `u` of itself, which the factor 1.001 covers.

So the exact residual obeys `|r_ex,i| <= open_i` with a factor of 2 to spare, 116 against 256. *Ranges.* Error-free
transformations lose what falls below the smallest double, 5e-324. By 19.6.1 `|q|^2 >= 3e-259`, `6V >= 6e-190` and
`|q| S_ref >= 6e-160`, so an underflow is below 1e-64 of the number it is added to, against `u^2 = 1.2e-32`. Nothing
overflows.

*What still uses the double matrix.* `kappa_eq` is proved for `A_hat`, whose entries differ from the exact ones by the
errors of the first table and by the dropped coefficients. The coefficient condition therefore stays, with `tau_eq`. The
correction of step 3 may use the double `A_hat^+`, because only its result is judged.

*A condition on the code.* The error-free transformations need every operation to be one correctly rounded double
operation. A compiler may not reorder them or fuse a product with a sum, and an extended type whose precision depends on
the platform is no substitute.

**A skipped combination must look like `0 = 0`.** Section 17.1 skips a combination of rows when its singular value is
below `TOL_RANK * sigma_max`. That does not make it an identity. In the scaled matrix the column of `lambda` holds
`a_i,lambda |lambda| / m_i`, and `m_i` grows with `S_ref`. A free block under a uniform pressure of 1e9 `k` with a
traction on its top face only has `lambda_max = 0`, because nothing balances that traction. The rows that say so combine
to `|lambda| . 1 = 0`, an entry of about 1e-13 after scaling. They were skipped as dependent, and every other rule of
the first draft accepted `lambda = 7.4e-5`. The leaning rollers above are the same fault in the stress part. The two
theorems charge or state what a skipped combination leaves open, so the rules here are a **screen**: they refuse a body
whose rows are visibly not dependent, and its value would belong to another body.

Let `Z` be the orthonormal basis of the skipped combinations of routes 2 and 3 of 17.1, as the checker's proof of the
rank delivered it, `z` one of its columns, `A_sigma` the stress columns of `A_hat`, `a_lambda` its load column, `g_hat`
the scaled right side, and `a_drop` the coefficients that item M dropped:

```text
C_A = sqrt( sum_i sum_j [ ( tau_eq s_ij a_bar_ij + |a_drop,ij| ) S_ref / m_i ]^2 )        over the reduced system: the norm of all coefficient errors
E_ij = ( e_ij u s_ij a_bar_ij + |a_drop,ij| ) S_ref / m_i                                 e_ij from the table below

stress          |Z^T A_sigma|_2                                            <=  coefficient_error = C_A,  and  <= TOL_RANK sigma_max
identity_ratio  max over the columns z of  |z^T A_sigma|_2 / | |z|^T E |_2  <=  1                                0 when the numerator is 0
reference_load  |Z^T a_lambda|_2 / |a_lambda|_2                            <=  TOL_LOAD_BALANCE = 1e-12        0 when a_lambda = 0
dead_load       |Z^T g_hat|_2 / |g_hat|_2                                  <=  TOL_LOAD_BALANCE                0 when g_hat = 0
```

Each numerator is a proved upper bound: the product is evaluated directly from `Z` and the matrix, and its own rounding
error and the departure of `Z` from orthonormality are added. The backward error of the decomposition that delivered `Z`
is not such a bound for `stress`; on two stored strips it is five times `C_A` while the product itself is below a
hundredth of it. The numbers are the `consistency` of the method report (15.9). If one is above its limit, no number is
proved: the checker writes a refusal with `kind` `conditioning` and `stage` `dependent_rows`. Rows skipped as
shape-forced zeros hold no coefficient at all, and 17.1 already asks for a right side of 0; their coefficient of
`lambda` is an entry of the reduced system, so such a row is not skipped.

*Why `stress <= C_A` was not enough.* `C_A` adds the errors of all rows of the mesh with the generous factor 64. On the
leaning walls it is 20 to 2,000 times what rounding explains in one combination, and they passed under it on both
evaluations.

*The table of `identity_ratio`.* A combination that vanishes for the body one meant is not zero on the stored doubles,
because its rows are rounded, and because the coordinates themselves are. With `X` the largest absolute coordinate of an
element's or facet's corners, `h` its longest edge and `xi = X / h`:

| Row | `e_ij` | Row | `e_ij` |
|---|---|---|---|
| Equilibrium | `18 + 13 xi` | Footing force | `22 + 7 xi` |
| Continuity, free, traction | `10 + 7 xi` | Footing moment | `26 + 10 X' / min(h_F, r_F)`, `X'` with `x_ref` included |
| Symmetry | `s_F (33 + 16 xi)`, all of the first facet of the set, which defines `n_S` | | |

The first number is the error of the first table, except for symmetry. The second is the effect of moving every
coordinate by `u X`, to first order; the margins of the rounded-up constants cover the second order.

- *Facet vector.* A corner moves by at most `sqrt3 u X`, an edge by `3.47 u X`, and `q = a x b` by
  `3.47 u X (|a| + |b|) <= 6.93 u X h`. With `|q| = h^2 / s_F` this is `6.93 u xi s_F` of `|q|`, and so is the change of
  `n = q / |q|` and of the force coefficient `q_c / 6`.
- *Equilibrium.* `d(6V) = -sum_i dx_i . q_i`, and `|q_i| <= (sqrt3 / 2) h^2`, so
  `|d(6V)| <= 6 u X h^2 = 6 u xi s_e (6V)`. In `grad L_i = -q_i / (6V)` the change of `q_i` is at most `6.93 u X h`, and
  `|q_i| >= 6V / h = h^2 / s_e`, so it is `6.93 u xi s_e` of `|q_i|`. Together `12.93 u xi s_e`.
- *Symmetry.* `n_S` changes by `eps_n <= (10 + 7 xi) s_F u`. The frame `(n_S, T1, T2)` follows it. `T1` stays normal to
  the axis `e_m` of the smallest component of `n_S`, `|n_m| <= 1/sqrt3`, so `|dT1| <= sqrt(1 + 1/2) eps_n` and
  `|dT2| <= eps_n`. A coefficient `T_i n_j + T_j n_i` changes by at most `|dn| + |dT| <= 2.23 eps_n`, which with the
  `10u` of its evaluation is at most `(33 + 16 xi) s_F u`.
- *Footing moment.* The arm `w_b = r_b + sum_a r_a` has `|w_b| <= 4 r_F` and moves by at most `13.9 u X'`, and `q` by
  `6.93 u X' h_F`. A coefficient is a component of `w_b x q / 24`, so it moves by at most
  `13.9 u X' (sqrt3/2) h_F^2 / 24 + 4 r_F 6.93 u X' h_F / 24`. Relative to its size `s_F A_F r_F / 3 = h_F^2 r_F / 6`
  that is `u X' (3.02 / r_F + 6.93 / h_F)`.

So `|z^T A_sigma|_2 <= | |z|^T E |_2` for every combination `z` that vanishes on some body whose coordinates, rounded,
are the stored ones: a row differs from that body's by at most `E`, entry by entry. A computed basis is close to such
vectors, not equal to them, and the ratio depends on the basis by a factor of up to about 4 on small constructed bodies.
It is therefore a test and not a theorem, and the claim of this section does not rest on it. The constants without the
coordinate part, 18, 10, 22 and 26, would have refused honest gate meshes: they give ratios above 1, up to 1.7, on four
of seven mesh-4 problems and on both mesh-5 problems, because the midpoints of a refined mesh are rounded. With the
coordinate part the ratio is at most 0.60 on all of them (19.6.6).

*What the screen sees.* On 48 tetrahedra between the leaning rollers the ratio is 1.33 for `d = 4e-14` and 1.99 for
6e-14, against 0.15 for parallel walls. With a layer of flat elements, gap 1e-3, it is 0.96 for `d = 4e-14`, which
passes, and 1.86 for 8e-14. A smaller lean, or flatter elements, pass unseen. Then only the claim protects the reader:
it is true there too, and it names its cap.

*The loads.* The two load ratios are relative to the load, so a pressure in the **dead** load or in the stress cannot
dilute them. A pressure in the **reference** load can: it is part of `a_lambda` (finding A6b-4). A free block whose
reference load is a pressure of 3e13 and one unbalanced unit of force passes with `lambda = 1e-4`, and its exact
multiplier is 0. The first theorem covers it. The mechanism is a rigid translation, and its speed ratio is 1.8e14,
because `F_ref` counts the pressure and `W1` does not; with that ratio the floor of a bracket reaches 0. A test of the
resultant of the loads, as the finding suggests, would catch rigid motions of a whole free body only, and the bracket
rule already does.

A load table that is balanced to 1e-12 of itself counts as balanced. A mesh written with few digits on inclined planes
may not reach that and is then refused, which says nothing against its field.

The factor `max(|eta|_2, omega_eq)` makes `eps >= 2 kappa_eq omega_eq` true by definition, so a reader can test it from
the certificate alone. Sizes are taken per coefficient, not per row: with the largest facet's size for a whole resultant
row, a graded mesh pays several times more for nothing.

**What it costs.** The certified value drops by about `4 eps` times the inverse of the interior clearance; the largest
drop measured is in 19.6.6. `load_defect` refuses nothing that `move_bound` accepts on the stored results. The rounding
term of `eta` grows with the size of the mesh. With the first evaluation alone the largest `kappa_eq` that can certify
falls from `TOL_KAPPA_CAP` to between about 1e4 and 1e5, depending on the mesh. With the second it is about 1e7 on the
largest meshes measured. `TOL_KAPPA_CAP` stays; on small meshes it decides again.

#### 19.6.4 Geometry and rounding-only coefficients (items F, M)

- **Degenerate geometry.** `element_degenerate` also covers an element whose longest edge is below
  `TOL_RANGE_MIN * L_ref` (19.6.1), and one with a non-finite `V_e`, `h_e^3`, facet area or
  normal, a facet area of 0, or a computed normal with `||n| - 1| > TOL_GEOM_NORMAL = 1e-12`. Such rows used to turn
  into zeros or `NaN` and count as proved empty rows. A row counts as shape-forced zero (17.1) only when its data are
  finite.
- **Folds.** Both owners of an interior facet read its three vertices in the order of 3.2, which points outward for a
  positive element. If they lie on opposite sides, the outward normals are opposite and the two orders differ by an
  **odd** permutation; if they lie on the same side, by an even one. An even permutation is `mesh_nonconforming`. The
  test uses integers only, so it has no tolerance and cannot refuse a sliver. It does not find a mesh that overlaps
  itself without folding at a shared facet. The virtual power identity holds on such an immersed body too, so its values
  are bounds for that body, not for the drawn one.
- **Rounding-only coefficients.** In every row, a stress or velocity coefficient with
  `|a_ij| <= TOL_COEFF_ROUNDING u max_j |a_ij|`, `TOL_COEFF_ROUNDING = 64` and the maximum over the same row's stress or
  velocity coefficients, is set to zero. *Correction (19.6.6):* the coefficient of a footing rotation is a length and
  enters both sides times `1 / L_ref`; `rounding_only` takes that weight. The first text compared a length with a pure
  number: on a cube of side 100 whose `x_ref` lies one rounding off a node of the plate, it kept four coefficients that it
  dropped at side 1. Coefficients of `lambda`, loads and right sides are never dropped. The
  remaining **enforced rows** define the literal zeros, the reduced system, the projection and `kappa_eq`. `omega_eq`
  and the residuals of 19.6.3 are evaluated on the original rows, and `C_A` counts what was dropped. Before this rule a
  normal component of 1e-17, left by a coordinate that is off by one rounding, was scaled up to a full-strength row, and
  valid Lowers on roller walls were refused or not according to the last bit of a coordinate.
- **Which affine set.** None. The first form of this amendment named the affine set of the enforced rows in 17.5. Now
  both bounds measure the final field itself, the Upper by 19.6.2 and the Lower by the first theorem of 19.6.3, each on
  the original rows of the stored doubles. The enforced rows only say in which direction a field is corrected.

#### 19.6.5 Records, gate and evaluator (items G to L)

- **Witness (G).** A feasibility record has the further key `witness_omega_eq`, the `omega_eq` of the witness field over
  the rows of `A` (11.1), `null` together with the other witness keys. `formulation_feasible` requires
  `witness_omega_eq <= tau_eq`. A field with a literal zero that is not exactly `0.0`, or outside rules 2 and 3 of
  19.6.1, is no witness, and the record is `inconclusive` with `null` witness keys. Without this a field that violated
  the prescribed motion of a `support` query, or one whose squares underflowed, proved mobility.
  The further key `witness_rho_defect` is the defect of 19.6.2 on the witness field, required to be at most
  `TOL_FLOOR_MAX`. For `alpha > 0` nothing but `rho` spoke against a witness, and `rho` is a ratio to the size of the
  whole field: one element that leaves through a free face at speed `V` adds nothing to the numerator and `V` to the
  denominator. On mesh 0 of `upper3d_fixed_phi10`, with the soil under the plate moving and its neighbours at rest,
  `rho` falls from 0.49 to 8.5e-13 for `V = 1e12`. The defect stays at 3.4e3, because the value, and with it `S_ref`,
  grows with `V` too. The rule holds for every `alpha`: a record does not state `alpha`, so the gate can test it alone,
  and a certified Upper meets it by 17.7.
- **Gate (H).** `gate_admissible` first runs every rule that a record can be tested on without its problem and result:
  format, version, exact keys, tolerances, reason codes, formulation of the bound, claim, checker identity and the
  numbers of 17.7. The domain claim against the problem and the hashes against the documents still need
  `validate_certificate` or `validate_feasibility`, which `evaluate_case` runs before the gate. A reader that holds only
  the certificate has not validated it.
- **Withdrawn checkers (K).** `ladruno-limit-checker` 0.1.0, `ladruno-limit-checker` 0.2.0 and, by correction,
  `ladruno-limit-checker` 0.3.0 are withdrawn. A
  certificate, method report, refusal or feasibility record that names one of them is invalid with `checker_withdrawn`.
  The first wrote the stored study records; the second is the version that was reviewed first; the third certified a
  false Upper of a `support` query (CK2B-1, 19.6.6). **Every certified value quoted
  in 18.3, 19.3 and 19.4 therefore loses gate standing.** The values stay as evidence of what was seen when a decision
  was taken. The results themselves are not withdrawn: they are inputs, and a new checker version answers them again.
- **Unanswered results (L).** A result document is *answered* when a gate checker wrote a valid certificate (of either
  classification) or a valid refusal for it. A record of a reserved checker name answers nothing. If any result offered
  for a mesh and formulation is unanswered, and the mesh has neither a gate-admissible certificate nor a cause of higher
  rank, the cause is `unchecked`. It ranks after `ill_conditioned` and **before** `estimate`. Before this, an ordinary
  estimate of one result could withhold a 30-degree claim while a second result still waited for its checker.
- **Refusals (J).** After the identity of problem and result is established, every run ends in exactly one certificate
  or one refusal. Exhausted memory or time is `capacity`. A breakdown of the arithmetic, such as a zero pivot or a
  decomposition that does not converge, is `conditioning` with `exceeded: null`. The new stage `procedure` names any
  step of section 17 other than the three listed in 15.8. `resources` are 0 when the rows were not built yet.

#### 19.6.6 Effect on stored results

A prototype of 19.6.1 to 19.6.4, built on checker version 0.2.0 by the author of this amendment, was run on the stored
WP-237d results (Clarabel 0.11.1, `faer`). Its numbers are **estimates**: it is not a checker version, and its
conditioning proofs are those of 0.2.0. The Lower table was computed anew after the check of the proofs, by a second
prototype that evaluates 19.6.3 from the problem and result documents with the stored `kappa_eq`. The numbers for
`load_defect`, `identity_ratio`, `speed_ratio` and the coefficient condition come from a third one, written for the
repairs A6b-1 to A6b-7, which repeated the `move_bound` of the second.

**Lowers.** Every stored Lower of meshes 0 to 4 that was run meets the amended rules after projection and repair. The
relative loss of value is the price of the repair. `move_bound` and `load_defect` are those of the first evaluation.

| Mesh | Lowers run | Largest `move_bound` | On | Largest `load_defect` | On | Largest relative loss of value | Largest `kappa_eq` |
|---|---|---|---|---|---|---|---|
| 0 | 12 of 12 | 1.4e-9 | `upper3d_fixed_phi30` | 1.3e-7 | `upper3d_fixed_phi30` | 4.5e-8 | 3.8e2 |
| 1 | 12 of 12 | 1.2e-8 | `dp_prandtl_surcharge_thin_slab` | 1.1e-7 | `dp_prandtl_surcharge_thin_slab` | 1.4e-7 | 8.0e2 |
| 2 | 12 of 12 | 7.0e-8 | `upper3d_roller_phi00` | 1.2e-7 | `dp_prandtl_surcharge_thin_slab` | 2.9e-6 | 4.8e3 |
| 3 | 11 of 12 | 1.9e-7 | `upper3d_roller_phi00` | 2.9e-7 | `dp_prandtl_cohesion_thin_slab` | 1.3e-5 | 9.5e3 |
| 4 (true 3D) | 7 of 8 | 3.5e-7 | `upper3d_fixed_phi00` | 1.9e-7 | `upper3d_roller_phi30` | 6.1e-6 | 5.1e4 |

The ten Lowers of a second solver backend on meshes 0 to 4 stay below these figures, for both numbers.
`dp_prandtl_surcharge_thin_slab` on mesh 3 has a stored field and no stored `kappa_eq`. The eighth mesh-4 Lower,
`upper3d_roller_phi00`, has no stored field in this set, because its solver ended in a numerical error. The tightest
case is `upper3d_fixed_phi00` on mesh 4, at 3.5e-7 against the limit 1e-6: **the margin on a gate mesh is a factor 3,
not orders of magnitude**, and it is the same for `load_defect`. The coefficient condition of 19.6.3 is at most 2.9e-6
against 1. The first evaluation decides on all of them. The second would give at most 3.1e-10 for `move_bound` and
1.8e-10 for `load_defect`: what the floor now holds is the generous rounding term of the first, not an unbalanced load.
No roller facet of these cases is tilted. `load_defect` does not grow with the size of the mesh as `move_bound` does,
because no `kappa_eq` multiplies it. It is the larger part of the floor on small meshes, so floors there rise from about
1e-9 to about 1e-7. The first form of this table gave 2.9e-8 for mesh 2, which the rule does not give (A6-6): on that
mesh a few rows have their large coefficients on literal zeros, and their `m_i` is small.

**Skipped combinations.** On the coarse structured meshes of the cases, up to 192 tetrahedra, `stress` is at most
1.2e-14 against a `coefficient_error` of at least 4e-13, and `reference_load` and `dead_load` are at most 3e-15 against
1e-12. The true-3D meshes are unstructured: on mesh 0 of `upper3d_fixed_phi00`, `upper3d_fixed_phi10`,
`upper3d_roller_phi00` and `upper3d_roller_phi30` no combination is skipped, and the rule has nothing to test. On the
refined ones most skipped combinations are the two of each tetrahedron that was cut into eight. There the consistency
rule was evaluated in two ways:

| Mesh | Basis | `identity_ratio` | The same without the coordinate part |
|---|---|---|---|
| the two Tresca strips, mesh 0, 192 tetrahedra | all 104 skipped combinations of a dense decomposition | 0.15 and 0.35 | 0.60 and 1.27 |
| true 3D, mesh 4, 7 problems | two per cut tetrahedron, 486 to 646 of the 502 to 680 skipped | 0.32 to 0.59 | 0.83 to 1.48 |
| true 3D, mesh 4, 4 of these problems | all 502 to 680, by inverse iteration on the whole matrix | 0.047 to 0.055 | 0.12 to 0.13 |
| true 3D, mesh 5, the two problems of the table below | two per cut tetrahedron, 5,216 of the 5,332 skipped | 0.41 and 0.42 | 1.67 and 1.37 |

The basis matters: the demonstration of 18.3, with its own decomposition, gives 0.26 where the first row has 0.15. The
local basis is stricter than a global one, because a combination that spreads over the mesh averages its errors. On the
four whole mesh-4 bases `stress` is at most 1.8e-15 and `reference_load` at most 1e-18. On mesh 5 the other 116
combinations, and a basis of the whole null space, were not evaluated.

**Large Lowers and the second evaluation.** The second prototype was run on 32 stored Lowers of 9,816 to 20,864
tetrahedra, from adaptive runs and from mesh 5, with their stored `kappa_eq` of 9.4e2 to 1.7e5. The projection was
repeated in doubles, and `eta` was evaluated on the projected field. The first evaluation refuses eight of them; the
second refuses none, and no correction was needed.

| Lower | Tetrahedra | `kappa_eq` | First: `move_bound` | Second: `\|eta\|_2` | Second: `move_bound` |
|---|---|---|---|---|---|
| `upper3d_fixed_phi10`, mesh 5 | 20,864 | 1.36e5 | 9.8e-6 | 2.2e-14 | 6.0e-9 |
| `upper3d_roller_phi10`, mesh 5 | 20,864 | 1.36e5 | 9.8e-6 | 8.6e-14 | 2.3e-8 |
| `upper3d_roller_phi30`, adaptive | 13,705 | 6.6e3 | 6.9e-6 | 1.1e-14 | 1.4e-10 |
| the same, another solver setting | 13,705 | 6.6e3 | 6.8e-6 | 1.1e-14 | 1.4e-10 |
| `upper3d_fixed_phi10`, adaptive | 20,311 | 1.70e5 | 5.9e-6 | 2.8e-14 | 9.6e-9 |
| `upper3d_roller_phi20`, adaptive | 13,276 | 7.4e4 | 1.6e-6 | 1.3e-14 | 1.9e-9 |
| `upper3d_roller_phi10`, adaptive | 19,219 | 4.8e4 | 1.5e-6 | 2.0e-14 | 1.9e-9 |
| `upper3d_fixed_phi00`, adaptive | 20,864 | 2.9e4 | 1.2e-6 | 3.3e-14 | 1.9e-9 |

`|eta|_2` is between 8.6e-12 and 5.2e-10 for the first evaluation and between 5.5e-15 and 8.6e-14 for the second. The
two `upper3d_roller_phi30` rows show that `kappa_eq` alone does not decide: two rows of that mesh have their large
coefficients on literal zeros, with `m_i / S_ref = 6e-6`, and they alone make the first `eta` large. One correction by
the double-double residual brings the second `|eta|_2` to at most 1.4e-14. `4 kappa_eq C_A` is at most 1.7e-4 against 1,
and all eight fields clear yield by `TOL_CONE_MARGIN + 2 eps` without a repair.

`load_defect` was evaluated on five of the 32. After the projection the first evaluation gives 5.2e-8 and 5.8e-8 on
`upper3d_roller_phi20` with 9,816 and 13,276 tetrahedra and 7.9e-8 on `upper3d_roller_phi30`, and the second at most
1.1e-10. On the two mesh-5 fields as stored, without the projection, the first gives 8.2e-8 and 7.6e-8 and the second
8.7e-10 and 1.3e-9, so `load_defect` does not decide there. The other 27 were not evaluated. The second `|eta|_2` of the
table was computed on the enforced rows, as the first form of 19.6.3 said. On the original rows (finding A6b-3) it is the
same to three digits on the three adaptive Lowers and on both mesh-5 fields as stored. The dropped coefficients of mesh 5
have the norm 1.1e-14 in the units of `C_A`. That is not negligible against 2.2e-14 and 8.6e-14, and the projection of the
two mesh-5 fields was not finished again on the original rows, so 6.0e-9 and 2.3e-8 can still change by such amounts:
they are far below 1e-6 either way.

At 20,864 tetrahedra (440,310 rows) the first evaluation takes 0.2 s and 0.1 GB beyond the matrix, the second 1.8 s and
0.25 GB; on the busy machine of the study the second took up to 7.5 s. The projection before it takes minutes and 2.5 GB.

The two mesh-5 Lowers (`estimate: L=8.0224` and `estimate: L=8.0228`) were stored as certified by a withdrawn version.
The first form of this amendment refused them, and that was seen before the second evaluation was asked for; mesh 5 gates
nothing in P0 (OD5). The table gives estimates of `move_bound` with stored `kappa_eq`, not certificates. Both meshes skip
5,332 combinations, so for them the first theorem of 19.6.3 is the claim, with its speed cap: 6.0e-9 and 2.3e-8 say how
near an exact field is, and do not stand for a claim without the cap (finding A6b-2).

**Uppers.** All 77 stored Uppers of meshes 0, 1, 2 and 4, the eight strip Uppers of mesh 3 and the eight true-3D jump
Uppers of mesh 3 are certified. `rho_defect` is at most 3.7e-8 (`upper3d_roller_phi00`, mesh 0, continuous P2), 27 times
below the limit, and at most 2.8e-8 from mesh 1 on. The values rise by at most 6.3e-4 of themselves
(`upper3d_fixed_phi30`, mesh 3), from the interior blend of 17.4 step 4, which was there before: no Upper value differs
from its stored certificate by more than 5e-6 of itself. Of the eight true-3D continuous-P2 controls of mesh 3, which
gate nothing, one was run: `upper3d_fixed_phi00` ends in a `dependent_rows` refusal, as it did under 0.1.0. That is the
rank proof and no rule of this amendment. The other seven were not run. The power of rule 3 of 19.6.1,
`W1 |U| / (S_ref v_ref L_ref^2)`, lies between 5.2e-4 and 2.6e-2 on 107 stored Uppers, against 1e-30. The prototype does
not test that rule; the ratio was computed from the stored fields.

*Large Uppers.* `rho_defect` was measured on 42 continuous-P2 Uppers of 6,144 to 20,311 tetrahedra and on 33 jump Uppers
of 6,144 to 20,864. It is at most 1.3e-9 on the first and 7.3e-9 on the second, more than 130 times below the limit, and
it does not grow with the mesh, because no `kappa_eq` multiplies it. So the Upper keeps one evaluation.

*After the check of the proofs.* `delta_F` is exactly 0 on every roller facet of the 283 stored Uppers up to 20,864
tetrahedra on which the defect was evaluated again, so A6-1 changes no figure. Their largest `rho_defect` is the 3.7e-8
above. `S_ref` changes for none of the stored gate values, and no stored Lower has a `reference_stress` near the cap of
its Upper, so the bracket factor of 15.6 for `floor_upper` is 1. So is the one for `floor_lower`: the `speed_ratio` of the
342 stored Uppers whose field was read, 161 of them continuous, lies between 2.0 and 19.8, with a median of 5.7. The
largest belongs to `upper3d_fixed_phi30` on mesh 0.

**Fixtures.** The exact fixtures of `tests/data/limit` certify as before, the Lower losing at most 2.3e-10 and the
Upper's floor staying below 2e-8 of the value, against `TOL_CASE_EXACT_GAP` 1e-6. The dead-gravity Lower still ends
`no_interior_field`, as under 0.2.0. Every negative fixture of the stages `certify`, `checker` and `final_check` still
ends with its one code. The fixture `tilted_roller`, added after the check of the proofs, was not run through that
prototype: `upper_defect` of the contract test gives it a defect of 7.8e-5 with the tilt term and 4.8e-9 without. The
same holds for `vm_roller_tension` and its four mutations: the helpers of the contract test, which are the reference for
the rules and not a checker, give the `identity_ratio` of 19.6.3, and `load_defect`, `move_bound` and the coefficient
condition accept all four.

**Constructed honest Lowers that now end as estimates.** Each of these has an exact field, and version 0.2.0 certified it.

- A soil column 1 wide, sheared over its depth in ten layers. At depth 10 it is certified; at depth 1000, with cells 100
  times taller than wide, `move_bound` is 1.5e-5 and it ends `equality_ill_conditioned`. In twenty layers it is
  certified at depth 100 (6.3e-9), and at depth 1e5 `move_bound` is 5.3, no interior field clears `2 m`, and it ends
  `interior_field_invalid`.
- A box whose weakest region is 1e9 times weaker than its strongest, on its finer mesh. The wider clearance asks for a
  repair, and in the weak region no interior field can clear `TOL_INTERIOR_MIN S_ref`. A Lower with a contrast above 1e6
  can be certified only when it needs no repair.

No case of `limit_cases.txt` is near either.

**False certificates.** The constructed fields of the reviews that made version 0.2.0 certify a false value were run
again, except one script that was not run; three scripts stop when the prototype refuses, and two were cut off by a time
limit. None of the fields that were reached is certified with a floor that misses the exact value.

**Disclosure: decided after results.** The second evaluation of item D was ruled (R14) because the first refused stored
results; its justification is the derivation in 19.6.3, and the limit it has to meet is the old one. Every rule above
was chosen **after** certificates of versions 0.1.0 and 0.2.0, false certificates on constructed fields, and the stored
gate results had been seen. The limits were then checked against those results, and one form of the Lower rule was
replaced because it was needlessly coarse on graded meshes: it charged a resultant row at the size of its largest facet
and gave `move_bound` 5.0e-7 where the present form gives 2.4e-7 on mesh 3 of `upper3d_fixed_phi00`, both with the
`kappa_eq` of the first prototype. Items C and M relax a refusal (findings 13, 14 and 15) and could look like a rescue.
Their justification is not the results but the proofs: 19.6.2 charges in full what the wider scales let through, and
19.6.3 bounds the effect of a dropped coefficient.
It is recorded so that a reader can weigh it; it is not presented as pre-registered.

**Repairs after the first check of the proofs.** An independent check of 19.6.1 to 19.6.5 returned six findings. All six
were reproduced on constructed fields or stored data before the text was changed, and none was rejected. The repairs
were decided after results too. They tighten what a certificate has to show, with two exceptions, both from A6-3: the
larger `S_ref` of a `support` query also widens the tests that are relative to it, whose effect `eps S_ref` and `P` then
carry, and the larger floor of a bracket turns a false `contradiction` into `order_within_floor`.

| Finding | What was wrong | Repair |
|---|---|---|
| A6-1 | The Upper charged a roller facet with the set normal only; a facet tilted within `TOL_GEOM_PLANE` took power that nothing charged | `delta_F`, 19.6.2; fixture `tilted_roller` |
| A6-2 | A skipped combination of Lower rows could hide an unbalanced load; every rule accepted 7.4e-5 for a body with `lambda_max = 0` | the consistency rule of 19.6.3, `consistency` in 15.9, `TOL_LOAD_BALANCE` |
| A6-3 | The stress cap stood in 19.6.2 only, and a Lower above it could make a false contradiction; `S_ref` of a `support` query ignored its value, and every `S_ref` the footing moment | `reference_stress` in the certificate, sections 7, 13, 15.6, 17.5 and 17.7. Its further proposal, `zeta = 0` after the repair for `alpha > 0`, is not adopted (19.6.2) |
| A6-4 | One fast element made the `rho` of a witness as small as wanted | `witness_rho_defect`, 11.1, 15.5, 19.6.5 |
| A6-5 | The floor of a repaired Lower used the certified value where the proof moves `lambda` by the candidate's scale | `rho_defect` of the ray forms, 17.7 and 19.6.3 |
| A6-6 | The mesh-2 entry of the Lower table did not follow from the rule | the table above |

**Repairs after the second check of the proofs.** A second check, of the text repaired above, returned seven findings,
one of them a blocker. All were reproduced before anything was changed. They were repaired on 2026-12-24 **after
results**, with the same disclosure: the author had seen the stored gate results, the refusals of the first evaluation
and the values of 19.6.6. In particular the constants of `identity_ratio` were derived after it was seen that the ones
the finding proposed refuse stored meshes, and the speed cap was set to the value of the stress cap after the speed
ratios of the stored Uppers were known. The derivations are in 19.6.3 and do not use a stored number. All repairs
tighten what a certificate has to show, or say less in its claim.

| Finding | What was wrong | Repair | Not adopted, and why |
|---|---|---|---|
| A6b-1, blocker | `stress <= C_A` is much looser than the errors of one combination. A block between rollers that lean by 4e-14 certifies near `2 k`, and its stored doubles carry `sqrt3 k` | The claim itself: speed cap, `load_defect`, the first theorem without a premise. `identity_ratio` as a screen; four fixtures on `vm_roller_tension`; sections 7, 13 and 17.5 | The proposed constants, the first table without a coordinate part: they refuse four of seven mesh-4 problems and both mesh-5 ones. And the reading that such a screen makes the premise true: with a flat layer the lean of the finding stays below it |
| A6b-2, major | The second evaluation took the exact rows of the stored doubles, the proof a body with exact identities. On refined meshes these differ | The second theorem speaks of the stored doubles and says what the skipped combinations leave open. `identity_ratio` was evaluated on both mesh-5 problems, for 5,216 of their 5,332 skipped combinations | |
| A6b-3, major | The second evaluation left out dropped coefficients, and nothing charged them | It uses the original rows; `C_A` holds the dropped coefficients, and the coefficient condition has the factor 4 | The larger of the original and the enforced residual: the theorem needs the original one, and `C_A` covers the difference |
| A6b-4, minor | "No pressure can dilute" the load ratios is false for a pressure in the reference load | The sentence; the speed cap covers the constructed body | A test of the resultant of the loads: it sees rigid motions of a whole free body only, which the bracket rule already charges |
| A6b-5, minor | The mesh of the test `squeezed_tension` had two inverted elements at its smallest gap | The vertex moved to (0.4375, 0.40625, gap), and the test validates its problem | |
| A6b-6, minor | The underflow sentence of the second evaluation is wrong for elements below about 1e-72 | `h_e >= TOL_RANGE_MIN L_ref`, 19.6.1, and the corrected sentence | |
| A6b-7, minor | A report with route `double` could state an `eta` below its `eta_double` | Equality is required; `eta_double` is the first evaluation on the field that chose the route | That the honest certificate broke the old wording: 15.9 defined `eta_double` as the largest over both fields, so it did not. The new definition is simpler |

**Correction after the review of checker version 0.3.0.** Six reviewers and an adjudicator examined version 0.3.0. They
confirmed twelve findings, one of them a blocker; six concern this text and are listed here, and the others the
checker's code and tests. All were reproduced before anything was changed. The correction was made on 2026-12-24 and, like
the rest of this section, **decided after results**: the stored records had been read, and the factor 100 of 17.7 was
set after the largest quotient on them, 28, was known. Every rule below except CK2B-3 tightens: none of them changes the
value or the floor of a ray query, they only refuse more. CK2B-3 brings the text to what version 0.3.0 already did. Against
the first text it drops more coefficients on a body with `L_ref` above 1 and fewer below 1; the final field is measured on
the original rows either way (19.6.4). On the 489 stored certified records of version 0.1.0 neither the limit on
`perturbation_bound` nor that of 17.7 stops one; they are older than `consistency`, so the third limit has nothing to
read there.

| Finding | What was wrong | Repair |
|---|---|---|
| CK2B-1, blocker | For a `support` query the checker measured the gap under a footing against the field's own `V`. A cube with the exact value 1 was certified at 0.5 and at 0.001 when an idle tetrahedron moved at 1e16 and more. The setting of 19.6.2 already said "the prescribed `d`", but not beside the rule, and `upper_defect` had no `support` form to compare with | The sentence in 19.6.2; `upper_defect` with `W1 = 1`, no `W1_abs` term and `g` with `d`; version 0.3.0 withdrawn |
| CK2B-3 | The checker weighed the coefficient of a footing rotation by `1 / L_ref` before it dropped it; the text and `rounding_only` did not. The checker's rule is the better one | 17.1, 19.6.4, the argument `weight` of `rounding_only` |
| C2-2 | A stretched floor has no limit, so a fast Upper turned any `contradiction` into `order_within_floor`, which an `exact_on_mesh` case counted as gap 0 | `not_comparable` in 15.6 and 17.9, the size of the floors in the `gap_le` line, `bracket_status`, 11.3 |
| C2-3 | The record did not have to show the coefficient condition of 19.6.3, nor that `perturbation_bound` is small | Two limits in 15.9 |
| C2-4 | With one fast body the projection could replace the motion that gives the value while `projection_move` stayed tiny: a candidate of 0.001 gave a certificate at 1.998, a true bound about another field | The limit on the change of value in 17.7, and the measure against `d` in 17.1 |

The sixth, the withdrawal, is item K. The limit of 17.7 is not a proof of anything: every value it stops was a bound. It
keeps the certificate about the field that was submitted.

**Acceptance by the owner (OD8).** The owner accepted R15 and R16 as written on 2026-12-24, **after results**: checker version
0.3.1, which implements both, had certified again every result that an earlier version had certified, before the question
was put. The acceptance changes no rule and no number of this section. When it was recorded, a review found that this
section and R16 said of every part of R16 that it tightens; that is not so for CK2B-3, and both sentences were corrected.
The rule itself is as accepted.

**What stays open.**

1. Mechanisms faster than the speed cap. The certified Lower holds against them only with a floor that grows in
   proportion, and no stored result shows whether a gate case has one that governs. A bracket is not affected, because it
   uses the ratio of its own Upper.
2. A body whose rows are nearly, not exactly, dependent below what `identity_ratio` sees. Its value belongs to the body
   one meant. The certificate does not detect this and does not claim otherwise.
3. `identity_ratio` depends on the basis that the checker's proof of the rank delivers. It has been measured for a dense
   and an inverse-iteration basis only.
4. A `kappa_eq` above about 1e7 on meshes of this size. There the coefficient condition, which still uses the double
   matrix, and the residual itself become the limits. No stored Lower is near.
5. The stress cap of 19.6.2 for collapse loads whose stress needs a mean part above 1000 `S_ref`.
6. The gate names withdrawn versions; it does not name the one admitted version.
7. A mesh that overlaps itself without a fold.
8. The `support` forms of `load_defect` and `speed_ratio` are derived in 19.6.3 and 17.7. The contract test has the second
   and not the first, because it has no Lower rows for `support`.
9. A pair with `L <= U` is a `bracket` however wide its stretched floors are: the two values are then in order without
   them. Only an inverted pair needs its floors, and only then does their size decide.

**What changes downstream.** The checker needs a new version. It tests the ranges and the power, builds the enforced
rows, screens the skipped combinations, writes `move_bound`, `load_defect`, `rho_defect`, `reference_stress` and
`speed_ratio` in `checks`, `consistency` with `identity_ratio` and `move_bound` with `load_defect_double` in method
reports and `witness_omega_eq` and `witness_rho_defect` in feasibility records, uses the clearance and repair target of
19.6.3 and the value and defect of 19.6.2, refuses by 15.8, meets the summation rule and implements both evaluations of
19.6.3. Producers change nothing: result documents and their hashes stay valid. A Lower that sits on yield now always
needs a repair, so its interior field, zero where 17.3 step 5 allows it, is used more often. Whoever writes a bracket
takes both floors from 15.6. The fixture certificates, method reports and feasibility records were regenerated for the
new keys and tolerances; no existing fixture problem or result changed, and `vm_slip_block` and `vm_roller_tension` were
added. The demonstration of 18.3 was brought to these rules and run again.

The correction asks for a new checker version again, 0.3.1, and changes no document format: no key, tolerance or fixture
is new. A bracket record may carry the fourth status, and a verdict the list `not_comparable`.

**Not changed.** Every gate line, gap limit, gate mesh, case value, problem and result document and `problem_sha256`;
the value of every tolerance that existed before; the reason codes.

**ADR 237 changes this amendment requires** (the ADR is not edited here): the certificate section's floor rule, the
Lower's yield clearance and load defect and the Upper's defect; the stress cap in the Upper claim, the speed cap in the
Lower claim, and both in the bracket rule; the note that
no certificate of versions 0.1.0, 0.2.0 and 0.3.0 counts for P0; `not_comparable`; `checker_withdrawn` and the order `unchecked` before
`estimate` in the verdicts.

### 19.7 Amendment 7, 2027-01-01

**Record.** Amendment 7 is the seventh change after the freeze at `03f59c1a4`, on top of amendment 6. The author of the C++
engine (WP-237f) implemented section 15.4 from this text alone and reported every place where the text was open, loose or
different from its executable form. This amendment settles them. No value, mesh, hash, tolerance, limit, gate line, problem
definition or document format moves, and it needs no owner decision. Items E to I came after the first version of this text,
from a review of #1696 by another model family and a comparison of the validator, the checker, the engine and the reference on
12,398 altered problems. Three of them (E, F, G) refuse more than before, and F also accepts a `support` query whose only
`b1` lies in a region without elements. No stored problem is affected.

| Item | Change | Sections | Executable form |
|---|---|---|---|
| A | The arm of a mid-edge footing node is the mean of its two vertex arms. Section 19.6.2 said so for the defect only. `midpoint - x_ref` differs by rounding: on turned bodies 1e5 from the origin its rows were off by 0.7e-11 to 2.9e-11 of their size, 8 to 30 times what two writers may differ | 6, 15.4 | `Geometry.arms`; `test_the_footing_arms_keep_their_digits_far_from_the_origin` |
| B | The normal behind every tangent basis comes from one formula, that of `n_S`. Any admissible choice gives a valid program, but two writers need the same one to produce the same rows | 5, 15.4 | the comparison of `tests/test_limit_engine_identity.py` |
| C | The order of vertices in the facet rows, of the two symmetry rows and of the `support` rows is written out | 15.4 | the same |
| D | The text follows the validators: `direction` may be zero when `t1` or `b1` is not; `formulation_unknown`; the jump cone at `alpha = 1/sqrt(12)` | 7, 8, 12.2 | `_validate_query`, `validate_formulation`, `jump_constants` |
| E | A node that is both a vertex and a mid-edge node, or the mid-edge node of two edges, is refused. The stated problem has a slit where its author sees continuous soil | 3.4 | `_validate_problem_arrays`; `odd_t_junction`, `odd_shared_mid_node` in `ladruno_limit_bad_files.py` |
| F | `b1` of a region without elements is no load. Such a problem passed, and its program read `0 = 1` | 7 | `_validate_query`; `odd_load_in_unused_region`, `odd_fixed_load_in_unused_region`, `odd_support_load_in_unused_region` |
| G | Every vertex of a roller is tested against its plane. The validator tested one per facet, the checker all three | 5 | `odd_roller_last_vertex` |
| H | A fixed 0 on a restrained component is allowed. The reference alone refused it | 7 | `test_a_zero_fixed_on_a_restrained_component_adds_no_row` |
| I | A row of `facets` is compared as a pair | 3.4 | `facets_mismatch_alias`, `facets_mismatch_alias_below`; `Geometry._boundary` in `test_geometry_refuses_curved_inverted_and_reserved_input` |

**Notes.**

- The refusal codes of a problem are those of `validate_problem`. Sections 3 to 15 name only some of them. The checker may
  answer with a coarser code or, for a curved or degenerate element, with a reason in an estimate (17.6).
- Section 19.6.3 writes the continuity row with the opposite sign of 15.4. The set of fields is the same, and 15.4 rules for
  the program.
- ADR 237 §13 gives a `support` direction in the scaled coordinates `d_hat`. The `direction` of section 7 is `d` itself.

**What stays open: the checker.** Nothing of this amendment, since checker version 0.3.3 (#1719). Version 0.3.2 measured the
final field with the arms of item A already (19.6.2), and it had the rule of item G and the second half of item E. It lacked
the first half of E, F and I. Without F it refused a valid `support` problem with `query_support_reference_load`, which cost a
certificate and no truth. **Because of I it could certify a false bound**: it accepted the facet row `(e + 1, f - 4)` for
`(e, f)` and then read another facet. Version 0.3.3 closes the three: it compares a row of `facets` as a pair, refuses a vertex
that is also a mid-edge node, and counts `b1` only in a region that has elements. Version 0.3.2 also certified problems one
rounding beyond a limit of the geometry, seen for the length scale, a mid-edge node and the volume of an element; the values were true.

*Limits of the geometry.* Within a few roundings of such a limit the answer of `validate_problem` depends on the processor,
because numpy's norms, powers and determinants do. So version 0.3.3 computes the tested numbers in single operations, which
round alike everywhere, and keeps a room of 32 u inside each limit, u = 2^-53. The room is relative for a length, absolute for a
unit normal, a share of L_ref for a distance from a symmetry plane, and 32 u h^3, or 3.6e-5 of the limit, for a volume. It holds
every rounding that `validate_problem` can make, as long as both form a cross product in single operations, as numpy does. So 0.3.3 gives one answer on every processor, and takes no problem that
`validate_problem` refuses on any. The price is a certificate for a problem in that room, which `validate_problem` may take. The
domain claim at the ground plane (14) has no such room, because a record must carry the claim that the contract finds, so within
a few roundings of its limit that claim can still depend on the processor. The
limits themselves do not move, and the plain numbers enter no certified value. Of 72,000 altered problems 0.3.3 takes none that
`validate_problem` refuses (`tests/limit_altered_problems.py`).

A hash names a problem up to the conversion of its numbers to doubles (15.1): `0` and `0.0` share a hash, and so do an integer
beyond 2^53 and the double it rounds to. So a refused `length_scale` one above its limit can share the hash of the limit itself.
Version 0.3.3 takes neither, and older versions computed with the same double for both.

*Records of versions 0.3.1 and 0.3.2.* For a problem that 0.3.3 takes it computes what 0.3.2 computed. Version 0.3.1 has the
same rules, tolerances and acceptance tests; its numbers can differ by rounding, and a proof of conditioning can end
differently. So neither is withdrawn. But a record does not show whether its problem has such a fault. The checker's gate and
its `bracket` therefore count one only together with its problem, which must have the hash that the record names and pass the rules of 0.3.3; without it
the code is `problem_missing`. `evaluate_case` needs no such step, because it holds every record against the problem that it
builds from the case. Who calls `gate_admissible` or `validate_bracket` of the contract test alone with such a record runs
`validate_problem` first. All 4,140 stored problem files were searched on 2027-01-01: none has such a row, such a node or a
shared mid-edge node.
