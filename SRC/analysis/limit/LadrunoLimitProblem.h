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
// LadrunoLimitProblem.h -- one limit-analysis problem in memory: the record of contract 15.2 (tests/limit_interface.md),
// its validation with the contract's refusal codes, and its hash (15.1). No OpenSees type and no HDF5; the file is read
// by LadrunoLimitIO.cpp.

#ifndef LadrunoLimitProblem_h
#define LadrunoLimitProblem_h

#include "LadrunoLimitKernel.h"
#include "LadrunoLimitStrength.h"

#include <array>
#include <stdexcept>
#include <string>
#include <vector>

namespace ladruno_limit {

// A document, a query or a formulation that the contract refuses. `code` names the rule.
class Refusal : public std::runtime_error
{
public:
  Refusal(const std::string &theCode, const std::string &detail = std::string())
      : std::runtime_error(detail.empty() ? theCode : theCode + ": " + detail), code(theCode) {}
  std::string code;
};

inline void require(bool condition, const char *code, const std::string &detail = std::string())
{
  if (!condition) throw Refusal(code, detail);
}

struct Region {
  std::string name, criterion;
  double k = 0.0;
  bool hasAlpha = false;
  double alpha = 0.0;      // 0 without the attribute
  double b0[3] = {0.0, 0.0, 0.0}, b1[3] = {0.0, 0.0, 0.0};
};

enum class SetKind { Free, Fixed, Symmetry, Traction, Footing };

struct BoundarySet {
  std::string name, kindName;
  SetKind kind = SetKind::Free;   // filled by validate()
  bool hasFooting = false;
  i64 footing = -1;
};

struct Footing {
  std::string name, interfaceLaw;
  double xRef[3] = {0.0, 0.0, 0.0};
};

typedef std::array<double, 6> Six;

struct FixedComponent {
  i64 footing, component;
  double value;
};

struct Query {
  std::string id, form;                            // ray, fixed_components, support
  std::vector<std::array<i64, 2> > restrained;     // footing, component
  std::vector<Six> F0, F1;                         // ray
  std::vector<Six> direction;                      // fixed_components, support
  std::vector<FixedComponent> fixed;               // fixed_components

  bool isSupport() const { return form == "support"; }
};

struct Domain {
  std::string target;
  bool exteriorLoadFree = false;
  bool hasGround = false;
  std::string groundAxis;
  double groundCoordinate = 0.0;
  std::vector<i64> truncationSets, symmetrySets;   // indices into the boundary sets, in the listed order
};

// An interior facet (contract 3.4): (e1, f1) is the key, with the smaller element; the facet's normal and vertex order
// are those of e1.
struct InteriorFacet {
  i64 e1, e2;
  int f1, f2;
};

struct Problem {
  // the document
  i64 recordVersion = 0;
  std::string name, recordArrays, unitsLength, unitsForce, sha256;
  double lengthScale = 0.0;
  Domain domain;
  std::vector<Region> regions;
  std::vector<BoundarySet> sets;
  std::vector<Footing> footings;
  std::vector<Query> queries;

  // the arrays, row-major
  std::vector<double> nodes;        // (N, 3)
  std::vector<i64> tets;            // (E, 10)
  std::vector<i64> elementRegion;   // (E)
  std::vector<i64> facets;          // (Fb, 2)
  std::vector<i64> facetSet;        // (Fb)
  std::vector<double> t0, t1;       // (Fb, 3, 3)

  // derived by validate()
  std::vector<InteriorFacet> interior;

  i64 numNodes() const { return (i64)nodes.size() / 3; }
  i64 numTets() const { return (i64)tets.size() / 10; }
  i64 numFacets() const { return (i64)facets.size() / 2; }

  const i64 *tet(i64 e) const { return &tets[10 * e]; }
  const double *node(i64 a) const { return &nodes[3 * a]; }
  Tetrahedron element(i64 e) const;

  // Refuses what the contract's validate_problem refuses, in its order and with its codes, then derives the interior
  // facets and compares the hash.
  void validate();

  // The hash of contract 15.1 over the record of 15.2, 64 hex digits.
  std::string computeHash() const;

  const Query &query(const std::string &id) const;   // query_mismatch when absent

private:
  void validateDocument();
  void validateArrays();
  void validateQuery(const Query &query) const;
};

}  // namespace ladruno_limit

#endif
