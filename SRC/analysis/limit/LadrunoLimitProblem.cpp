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
// LadrunoLimitProblem -- see the header. The order of the refusals follows validate_problem of
// tests/test_limit_contract.py, so a file with two faults is refused with the same code by both readers. Every check is
// linear in the mesh, apart from sorts.

#include "LadrunoLimitProblem.h"
#include "LadrunoLimitSha256.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <map>
#include <set>
#include <unordered_map>

namespace ladruno_limit {

namespace {

// Contract 17.8.
const double TOL_GEOM_STRAIGHT = 1e-9;
const double TOL_GEOM_VOLUME = 1e-10;
const double TOL_GEOM_PLANE = 1e-9;
const double TOL_GEOM_NORMAL = 1e-12;
const double TOL_RANGE_MIN = 1e-30;
const double TOL_RANGE_MAX = 1e30;
const double TOL_LENGTH_RATIO = 1e3;

bool withinRange(double v) { return std::isfinite(v) && std::fabs(v) >= TOL_RANGE_MIN && std::fabs(v) <= TOL_RANGE_MAX; }

double norm3(const double a[3]) { return std::sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]); }

double distance(const double a[3], const double b[3])
{
  double d[3];
  sub3(a, b, d);
  return norm3(d);
}

bool finite3(const double a[3]) { return std::isfinite(a[0]) && std::isfinite(a[1]) && std::isfinite(a[2]); }

bool allFinite(const std::vector<double> &v)
{
  for (double x : v)
    if (!std::isfinite(x)) return false;
  return true;
}

std::string quoted(const std::string &s) { return "'" + s + "'"; }

std::string atElement(i64 e) { return "element " + std::to_string(e); }

// --- canonical encoding (contract 15.1) -----------------------------------------------------------------------------

void putU64(std::string &out, std::uint64_t v)
{
  for (int i = 0; i < 8; i++) out.push_back((char)((v >> (8 * i)) & 0xff));
}

std::string encNumber(double v)
{
  v += 0.0;   // negative zero hashes as zero
  std::uint64_t bits;
  std::memcpy(&bits, &v, 8);
  std::string out = "d";
  putU64(out, bits);
  return out;
}

std::string encBool(bool v) { return v ? "t" : "f"; }

std::string encString(const std::string &s)
{
  std::string out = "s";
  putU64(out, s.size());
  return out + s;
}

std::string encList(const std::vector<std::string> &items)
{
  std::string out = "l";
  putU64(out, items.size());
  for (const std::string &item : items) out += item;
  return out;
}

// The keys of an object go in UTF-8 byte order, which is the order of std::map over std::string.
typedef std::map<std::string, std::string> Object;

std::string encObject(const Object &object)
{
  std::string out = "m";
  putU64(out, object.size());
  for (const auto &item : object) out += encString(item.first) + item.second;
  return out;
}

template <class T> std::string encNumbers(const T &values)
{
  std::vector<std::string> items;
  for (const auto &v : values) items.push_back(encNumber((double)v));
  return encList(items);
}

std::string encTable(const std::vector<Six> &table)
{
  std::vector<std::string> rows;
  for (const Six &row : table) rows.push_back(encNumbers(row));
  return encList(rows);
}

void hashHeader(Sha256 &sha, const char *name, const char *dtype, const std::vector<i64> &shape)
{
  std::string head = "a" + encString(name) + encString(dtype);
  putU64(head, shape.size());
  for (i64 n : shape) putU64(head, (std::uint64_t)n);
  sha.update(head.data(), head.size());
}

// Little-endian 8-byte values in blocks, so that no second copy of an array is made.
template <class T> void hashValues(Sha256 &sha, const std::vector<T> &values)
{
  unsigned char block[8 * 512];
  std::size_t used = 0;
  for (T value : values) {
    std::uint64_t bits;
    value += (T)0;   // negative zero hashes as zero
    std::memcpy(&bits, &value, 8);
    for (int i = 0; i < 8; i++) block[used++] = (unsigned char)((bits >> (8 * i)) & 0xff);
    if (used == sizeof(block)) {
      sha.update(block, used);
      used = 0;
    }
  }
  sha.update(block, used);
}

// --- facets ---------------------------------------------------------------------------------------------------------

struct FacetKey {
  i64 v[3];   // sorted
  i64 owner;  // 4 e + f
  bool sameVertices(const FacetKey &o) const { return v[0] == o.v[0] && v[1] == o.v[1] && v[2] == o.v[2]; }
};

}  // namespace

Tetrahedron Problem::element(i64 e) const
{
  double x[4][3];
  const i64 *t = tet(e);
  for (int i = 0; i < 4; i++)
    for (int c = 0; c < 3; c++) x[i][c] = nodes[3 * t[i] + c];
  Tetrahedron T;
  T.set(x);
  return T;
}

std::string Problem::computeHash() const
{
  std::vector<std::string> regionItems, setItems, footingItems, queryItems, truncation, symmetry;
  for (const Region &region : regions) {
    Object o = {{"name", encString(region.name)}, {"criterion", encString(region.criterion)}, {"k", encNumber(region.k)},
                {"b0", encNumbers(region.b0)}, {"b1", encNumbers(region.b1)}};
    if (region.hasAlpha) o["alpha"] = encNumber(region.alpha);
    regionItems.push_back(encObject(o));
  }
  for (const BoundarySet &item : sets) {
    Object o = {{"name", encString(item.name)}, {"kind", encString(item.kindName)}};
    if (item.hasFooting) o["footing"] = encNumber((double)item.footing);
    setItems.push_back(encObject(o));
  }
  for (const Footing &footing : footings)
    footingItems.push_back(encObject({{"name", encString(footing.name)}, {"x_ref", encNumbers(footing.xRef)},
                                      {"interface_law", encString(footing.interfaceLaw)}}));
  for (const Query &q : queries) {
    std::vector<std::string> restrained;
    for (const auto &pair : q.restrained) restrained.push_back(encNumbers(pair));
    Object o = {{"id", encString(q.id)}, {"form", encString(q.form)}, {"restrained", encList(restrained)}};
    if (q.form == "ray") {
      o["F0"] = encTable(q.F0);
      o["F1"] = encTable(q.F1);
    } else {
      o["direction"] = encTable(q.direction);
    }
    if (q.form == "fixed_components") {
      std::vector<std::string> fixed;
      for (const FixedComponent &item : q.fixed)
        fixed.push_back(encList({encNumber((double)item.footing), encNumber((double)item.component), encNumber(item.value)}));
      o["fixed"] = encList(fixed);
    }
    queryItems.push_back(encObject(o));
  }
  for (i64 i : domain.truncationSets) truncation.push_back(encString(sets[i].name));
  for (i64 i : domain.symmetrySets) symmetry.push_back(encString(sets[i].name));

  std::vector<std::string> voigt;
  for (const char *c : {"xx", "yy", "zz", "xy", "yz", "zx"}) voigt.push_back(encString(c));
  const Object conventions = {{"sign", encString("tension_positive")}, {"voigt", encList(voigt)},
                              {"stress_shear", encString("tensor")}, {"strain_rate_shear", encString("engineering")},
                              {"tet10", encString("vtk")}, {"facets", encString("opposite_vertex_outward")},
                              {"footing_resultant", encString("footing_on_soil")}};
  const std::string ground =
      domain.hasGround ? encObject({{"axis", encString(domain.groundAxis)}, {"coordinate", encNumber(domain.groundCoordinate)}})
                       : std::string("n");
  const Object document = {
      {"format", encString("ladruno-limit-problem")},
      {"format_version", encNumber((double)recordVersion)},
      {"arrays", encString(recordArrays)},
      {"name", encString(name)},
      {"units", encObject({{"length", encString(unitsLength)}, {"force", encString(unitsForce)}})},
      {"conventions", encObject(conventions)},
      {"domain", encObject({{"target", encString(domain.target)}, {"truncation_sets", encList(truncation)},
                            {"symmetry_sets", encList(symmetry)}, {"ground", ground},
                            {"exterior_load_free", encBool(domain.exteriorLoadFree)}})},
      {"length_scale", encNumber(lengthScale)},
      {"regions", encList(regionItems)},
      {"boundary_sets", encList(setItems)},
      {"footings", encList(footingItems)},
      {"queries", encList(queryItems)}};

  Sha256 sha;
  const std::string head = encObject(document);
  sha.update(head.data(), head.size());
  // the arrays in name order
  hashHeader(sha, "element_region", "<i8", {numTets()});
  hashValues(sha, elementRegion);
  hashHeader(sha, "facet_set", "<i8", {numFacets()});
  hashValues(sha, facetSet);
  hashHeader(sha, "facets", "<i8", {numFacets(), 2});
  hashValues(sha, facets);
  hashHeader(sha, "nodes", "<f8", {numNodes(), 3});
  hashValues(sha, nodes);
  hashHeader(sha, "t0", "<f8", {numFacets(), 3, 3});
  hashValues(sha, t0);
  hashHeader(sha, "t1", "<f8", {numFacets(), 3, 3});
  hashValues(sha, t1);
  hashHeader(sha, "tets", "<i8", {numTets(), 10});
  hashValues(sha, tets);
  return sha.hex();
}

const Query &Problem::query(const std::string &id) const
{
  for (const Query &q : queries)
    if (q.id == id) return q;
  throw Refusal("query_mismatch", "the problem has no query " + quoted(id));
}

void Problem::validate()
{
  validateDocument();
  validateArrays();
  require(!queries.empty(), "queries", "no query");
  std::set<std::string> ids;
  for (const Query &q : queries) require(ids.insert(q.id).second, "query_id", "duplicate " + quoted(q.id));
  for (const Query &q : queries) validateQuery(q);
  const std::string found = computeHash();
  require(found == sha256, "hash_mismatch", "the file says " + sha256 + ", its contents give " + found);
}

void Problem::validateDocument()
{
  require(std::isfinite(lengthScale) && lengthScale > 0.0, "length_scale", "not a positive number");

  require(!regions.empty(), "regions", "no region");
  for (Region &region : regions) {
    const Criterion *criterion = findCriterion(region.criterion);
    require(criterion == NULL || criterion->kind != CriterionKind::Reserved, "criterion_reserved", quoted(region.criterion));
    require(criterion != NULL, "criterion", quoted(region.criterion));
    require(std::isfinite(region.k), "strength", "k is not finite");
    require(finite3(region.b0) && finite3(region.b1), "body_force", "not finite");
    require(criterion->hasAlpha || !region.hasAlpha, "unknown_key", "alpha with " + region.criterion);
    require(!criterion->hasAlpha || region.hasAlpha, "missing_key", region.criterion + " needs alpha");
    if (!criterion->hasAlpha) {
      require(region.k > 0.0, "strength", region.criterion + " needs k > 0");
      require(withinRange(region.k), "value_range", "k");
    } else {
      require(std::isfinite(region.alpha), "strength", "alpha is not finite");
      require(region.alpha > 0.0 && region.alpha < 1.0 / SQRT3, "strength", "alpha out of range");
      require(region.k >= 0.0, "strength", "k < 0");
      require(withinRange(region.alpha) && (region.k == 0.0 || withinRange(region.k)), "value_range", "k or alpha");
    }
  }

  for (const Footing &footing : footings) {
    require(finite3(footing.xRef), "footing_x_ref", "not finite");
    require(footing.interfaceLaw != "no_tension" && footing.interfaceLaw != "coulomb", "interface_law_reserved",
            quoted(footing.interfaceLaw));
    require(footing.interfaceLaw == "bonded", "interface_law", quoted(footing.interfaceLaw));
  }

  require(!sets.empty(), "boundary_sets", "no boundary set");
  std::set<std::string> names;
  for (const BoundarySet &item : sets) require(names.insert(item.name).second, "boundary_set_name", "duplicate " + quoted(item.name));
  std::set<i64> footingSeen;
  for (BoundarySet &item : sets) {
    require(item.kindName != "interface", "boundary_kind_reserved", quoted(item.kindName));
    if (item.kindName == "free") item.kind = SetKind::Free;
    else if (item.kindName == "fixed") item.kind = SetKind::Fixed;
    else if (item.kindName == "symmetry") item.kind = SetKind::Symmetry;
    else if (item.kindName == "traction") item.kind = SetKind::Traction;
    else if (item.kindName == "footing") item.kind = SetKind::Footing;
    else throw Refusal("boundary_kind", quoted(item.kindName));
    if (item.kind == SetKind::Footing) {
      require(item.hasFooting, "missing_key", "a footing set names its footing");
      require(item.footing >= 0 && item.footing < (i64)footings.size(), "boundary_footing", std::to_string(item.footing));
      footingSeen.insert(item.footing);
    } else {
      require(!item.hasFooting, "unknown_key", "footing on a set of kind " + item.kindName);
    }
  }
  require(footingSeen.size() == footings.size(), "footing_without_set");

  require(domain.target == "box" || domain.target == "halfspace", "domain_target", quoted(domain.target));
  for (i64 i : domain.symmetrySets)
    require(sets[i].kind == SetKind::Symmetry, "domain_symmetry", quoted(sets[i].name) + " is not a symmetry set");
  if (domain.target == "box") {
    require(domain.truncationSets.empty() && domain.symmetrySets.empty() && !domain.hasGround, "domain_truncation",
            "a box has no truncation sets, symmetry sets or ground plane");
  } else {
    require(!domain.truncationSets.empty(), "domain_truncation", "halfspace needs truncation sets");
    require(domain.hasGround, "domain_ground", "halfspace needs a ground plane");
    require(domain.groundAxis == "x" || domain.groundAxis == "y" || domain.groundAxis == "z", "domain_ground",
            quoted(domain.groundAxis));
    require(std::isfinite(domain.groundCoordinate), "domain_ground", "the coordinate is not finite");
  }
}

void Problem::validateArrays()
{
  const i64 nNodes = numNodes(), nTets = numTets(), nFacets = numFacets();
  require(allFinite(nodes), "array_non_finite", "nodes");
  require(nTets > 0, "array_shape", "no elements");
  for (i64 v : tets) require(v >= 0 && v < nNodes, "tet_index", std::to_string(v));
  {
    std::vector<char> used((std::size_t)nNodes, 0);
    for (i64 v : tets) used[v] = 1;
    const auto orphan = std::find(used.begin(), used.end(), 0);
    require(orphan == used.end(), "orphan_node", std::to_string(orphan - used.begin()));
  }
  for (i64 r : elementRegion) require(r >= 0 && r < (i64)regions.size(), "element_region", std::to_string(r));

  double lo[3], hi[3];
  for (int c = 0; c < 3; c++) {
    lo[c] = hi[c] = nodes[c];
    for (i64 a = 1; a < nNodes; a++) {
      lo[c] = std::min(lo[c], nodes[3 * a + c]);
      hi[c] = std::max(hi[c], nodes[3 * a + c]);
    }
  }
  const double lRef = distance(hi, lo);   // the bounding-box diagonal, contract 17.7
  require(withinRange(lRef), "value_range", "L_ref");
  require(lRef / TOL_LENGTH_RATIO <= lengthScale && lengthScale <= TOL_LENGTH_RATIO * lRef, "length_scale",
          "not comparable with L_ref");
  for (const Footing &footing : footings) {
    double arm = 0.0;
    for (i64 a = 0; a < nNodes; a++) {
      const double d = distance(node(a), footing.xRef);
      if (!(d <= arm)) arm = d;   // keeps a non-finite distance
    }
    require(arm <= TOL_LENGTH_RATIO * lRef, "footing_x_ref", "too far from the body");
  }

  // the elements (3.1, 3.3, 19.6.1, 19.6.4)
  std::unordered_map<std::uint64_t, i64> edgeMid;
  edgeMid.reserve((std::size_t)(2 * nTets));
  for (i64 e = 0; e < nTets; e++) {
    const i64 *t = tet(e);
    i64 sorted[10];
    std::copy(t, t + 10, sorted);
    std::sort(sorted, sorted + 10);
    require(std::adjacent_find(sorted, sorted + 10) == sorted + 10, "tet_index", "repeated node in " + atElement(e));
    const Tetrahedron T = element(e);
    double h = 0.0;
    for (int k = 0; k < 6; k++) {
      const double length = distance(T.x[EDGES[k][0]], T.x[EDGES[k][1]]);
      if (!(length <= h)) h = length;
    }
    const double h3 = h * h * h;
    require(std::isfinite(T.volume) && std::isfinite(h3), "element_degenerate", atElement(e));
    require(h >= TOL_RANGE_MIN * lRef, "element_degenerate", atElement(e) + " is far below L_ref");
    require(T.volume > 0.0, "element_orientation", atElement(e));
    require(T.volume >= TOL_GEOM_VOLUME * h3, "element_degenerate", atElement(e));
    for (int f = 0; f < 4; f++)
      require(std::isfinite(T.area[f]) && T.area[f] > 0.0 && std::fabs(norm3(T.normal[f]) - 1.0) <= TOL_GEOM_NORMAL,
              "element_degenerate", "facet " + std::to_string(f) + " of " + atElement(e));
    for (int k = 0; k < 6; k++) {
      double mid[3];
      T.node(4 + k, mid);
      require(distance(node(t[4 + k]), mid) <= TOL_GEOM_STRAIGHT * h, "element_curved", atElement(e));
      const i64 a = std::min(t[EDGES[k][0]], t[EDGES[k][1]]), b = std::max(t[EDGES[k][0]], t[EDGES[k][1]]);
      const std::uint64_t key = (std::uint64_t)a * (std::uint64_t)nNodes + (std::uint64_t)b;
      const auto entry = edgeMid.emplace(key, t[4 + k]);
      require(entry.first->second == t[4 + k], "mesh_nonconforming",
              "edge (" + std::to_string(a) + ", " + std::to_string(b) + ")");
    }
  }

  // a node is a vertex or the mid-edge node of exactly one edge (3.4, amendment 7). The smallest offender is named.
  if (LADRUNO_MUTATE_LIMIT != MUT_SHAREDNODE) {
    std::vector<char> isVertex((std::size_t)nNodes, 0), isMiddle((std::size_t)nNodes, 0);
    i64 both = nNodes, shared = nNodes;
    for (i64 e = 0; e < nTets; e++)
      for (int i = 0; i < 4; i++) isVertex[tet(e)[i]] = 1;
    for (const auto &edge : edgeMid) {
      const i64 a = edge.second;
      if (isVertex[a]) both = std::min(both, a);
      if (isMiddle[a]) shared = std::min(shared, a);
      isMiddle[a] = 1;
    }
    require(both == nNodes, "mesh_nonconforming", "node " + std::to_string(both) + " is a vertex and a mid-edge node");
    require(shared == nNodes, "mesh_nonconforming", "node " + std::to_string(shared) + " is the middle of two edges");
  }

  // the facet lists (3.4): equal facets are neighbours once sorted
  std::vector<FacetKey> keys((std::size_t)(4 * nTets));
  for (i64 e = 0; e < nTets; e++)
    for (int f = 0; f < 4; f++) {
      FacetKey &key = keys[4 * e + f];
      for (int i = 0; i < 3; i++) key.v[i] = tet(e)[FACET_VERTICES[f][i]];
      std::sort(key.v, key.v + 3);
      key.owner = 4 * e + f;
    }
  std::sort(keys.begin(), keys.end(), [](const FacetKey &a, const FacetKey &b) {
    for (int i = 0; i < 3; i++)
      if (a.v[i] != b.v[i]) return a.v[i] < b.v[i];
    return a.owner < b.owner;
  });
  std::vector<i64> mate((std::size_t)(4 * nTets), -1);
  for (std::size_t i = 0; i < keys.size();) {
    std::size_t j = i + 1;
    while (j < keys.size() && keys[j].sameVertices(keys[i])) j++;
    require(j - i <= 2, "mesh_nonconforming", "facet with more than two owners");
    if (j - i == 2) {
      mate[keys[i].owner] = keys[i + 1].owner;
      mate[keys[i + 1].owner] = keys[i].owner;
    }
    i = j;
  }
  std::vector<FacetKey>().swap(keys);
  interior.clear();
  std::vector<i64> exterior;   // 4 e + f, ascending
  for (i64 own = 0; own < 4 * nTets; own++) {
    if (mate[own] < 0) exterior.push_back(own);
    else if (own < mate[own]) interior.push_back({own / 4, mate[own] / 4, (int)(own % 4), (int)(mate[own] % 4)});
  }
  for (const InteriorFacet &F : interior) {
    // opposite sides exactly when the second owner reads the vertices as an odd permutation of the first (19.6.4)
    int p[3];
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < 3; j++)
        if (tet(F.e2)[FACET_VERTICES[F.f2][i]] == tet(F.e1)[FACET_VERTICES[F.f1][j]]) p[i] = j;
    const int inversions = (p[0] > p[1]) + (p[0] > p[2]) + (p[1] > p[2]);
    require(inversions % 2 == 1, "mesh_nonconforming",
            "elements " + std::to_string(F.e1) + " and " + std::to_string(F.e2) + " lie on the same side of their facet");
  }

  require(allFinite(t0), "array_non_finite", "t0");
  require(allFinite(t1), "array_non_finite", "t1");
  for (i64 i = 1; i < nFacets; i++)
    require(facets[2 * i - 2] < facets[2 * i] || (facets[2 * i - 2] == facets[2 * i] && facets[2 * i - 1] <= facets[2 * i + 1]),
            "facets_order", "row " + std::to_string(i));
  require(nFacets == (i64)exterior.size(), "facets_mismatch",
          std::to_string(nFacets) + " listed, the mesh has " + std::to_string(exterior.size()));
  for (i64 i = 0; i < nFacets; i++)
    require(facets[2 * i] == exterior[i] / 4 && facets[2 * i + 1] == exterior[i] % 4, "facets_mismatch",
            "row " + std::to_string(i));
  std::vector<i64> firstRow(sets.size(), -1);
  for (i64 i = 0; i < nFacets; i++)
    require(facetSet[i] >= 0 && facetSet[i] < (i64)sets.size(), "facet_set", "row " + std::to_string(i));
  for (i64 i = nFacets - 1; i >= 0; i--) firstRow[facetSet[i]] = i;
  for (std::size_t s = 0; s < sets.size(); s++) require(firstRow[s] >= 0, "boundary_set_empty", quoted(sets[s].name));
  for (i64 i = 0; i < nFacets; i++) {
    if (sets[facetSet[i]].kind == SetKind::Traction) continue;
    for (int c = 0; c < 9; c++)
      require(t0[9 * i + c] == 0.0 && t1[9 * i + c] == 0.0, "traction_on_other_kind", "row " + std::to_string(i));
  }

  // symmetry sets are planar (5, every vertex of every facet), set by set as the contract's validator takes them
  struct Plane { double n[3], x[3]; };
  std::vector<Plane> plane(sets.size());
  std::vector<char> tilted(sets.size(), 0);
  for (i64 i = 0; i < nFacets; i++) {
    const i64 s = facetSet[i];
    if (sets[s].kind != SetKind::Symmetry) continue;
    const int *v = FACET_VERTICES[facets[2 * i + 1]];
    const i64 *t = tet(facets[2 * i]);
    double n[3], area;
    facetNormal(node(t[v[0]]), node(t[v[1]]), node(t[v[2]]), n, area);
    if (firstRow[s] == i)
      for (int c = 0; c < 3; c++) {
        plane[s].n[c] = n[c];
        plane[s].x[c] = node(t[v[0]])[c];
      }
    if (!(distance(n, plane[s].n) <= TOL_GEOM_PLANE)) tilted[s] = 1;
    for (int j = 0; j < (LADRUNO_MUTATE_LIMIT == MUT_ONEVERTEX ? 1 : 3); j++) {
      double offset[3];
      sub3(node(t[v[j]]), plane[s].x, offset);
      if (!(std::fabs(dot3(plane[s].n, offset)) <= TOL_GEOM_PLANE * lRef)) tilted[s] = 1;
    }
  }
  for (std::size_t s = 0; s < sets.size(); s++) require(!tilted[s], "symmetry_not_planar", quoted(sets[s].name));
}

void Problem::validateQuery(const Query &q) const
{
  const std::size_t nF = footings.size();
  const std::string where = "query " + quoted(q.id);
  const auto anyNonZero = [](const std::vector<Six> &table) {
    for (const Six &row : table)
      for (double v : row)
        if (v != 0.0) return true;
    return false;
  };
  const auto finiteTable = [&](const std::vector<Six> &table, const char *key) {
    require(table.size() == nF, "query_shape", where + ", " + key);
    for (const Six &row : table)
      for (double v : row) require(std::isfinite(v), "query_shape", where + ", " + key);
  };
  require(q.form == "ray" || q.form == "fixed_components" || q.form == "support", "query_form", quoted(q.form));
  require(!q.id.empty(), "query_id", "empty");
  std::vector<std::array<bool, 6> > mask(nF, std::array<bool, 6>());
  for (const auto &pair : q.restrained) {
    require(pair[0] >= 0 && pair[0] < (i64)nF && pair[1] >= 0 && pair[1] < 6, "query_restrained", where);
    require(!mask[pair[0]][pair[1]], "query_restrained", where + ", duplicate");
    mask[pair[0]][pair[1]] = true;
  }
  const auto onRestrained = [&](const std::vector<Six> &table) {
    for (std::size_t f = 0; f < nF; f++)
      for (int c = 0; c < 6; c++)
        if (mask[f][c] && table[f][c] != 0.0) return true;
    return false;
  };
  bool reference = false;   // a reference load in t1, or in b1 of a region that has elements (7, amendment 7)
  for (double v : t1) reference = reference || v != 0.0;
  std::vector<char> used(regions.size(), LADRUNO_MUTATE_LIMIT == MUT_IDLELOAD ? 1 : 0);
  for (i64 r : elementRegion) used[r] = 1;
  for (std::size_t r = 0; r < regions.size(); r++)
    for (double v : regions[r].b1) reference = reference || (used[r] && v != 0.0);

  if (q.form == "ray") {
    finiteTable(q.F0, "F0");
    finiteTable(q.F1, "F1");
    require(!onRestrained(q.F0) && !onRestrained(q.F1), "query_restrained_load", where);
    require(anyNonZero(q.F1) || reference, "query_no_reference_load", where);
  } else if (q.form == "fixed_components") {
    finiteTable(q.direction, "direction");
    require(!onRestrained(q.direction), "query_restrained_load", where);
    std::set<std::array<i64, 2> > seen;
    for (const FixedComponent &item : q.fixed) {
      require(item.footing >= 0 && item.footing < (i64)nF && item.component >= 0 && item.component < 6, "query_fixed", where);
      require(seen.insert({item.footing, item.component}).second, "query_fixed", where + ", duplicate");
      require(std::isfinite(item.value), "query_fixed", where);
      require(q.direction[item.footing][item.component] == 0.0, "query_fixed_direction", where);
      require(!mask[item.footing][item.component] || item.value == 0.0, "query_restrained_load", where);
    }
    require(anyNonZero(q.direction) || reference, "query_no_reference_load", where);
  } else {
    require(nF >= 1, "query_support_needs_footing", where);
    finiteTable(q.direction, "direction");
    require(!onRestrained(q.direction), "query_restrained_load", where);
    require(anyNonZero(q.direction), "query_zero_direction", where);
    require(!reference, "query_support_reference_load", where);
  }
}

}  // namespace ladruno_limit
