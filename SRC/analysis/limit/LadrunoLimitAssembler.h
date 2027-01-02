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
// LadrunoLimitAssembler.h -- builds the conic program of contract 15.4 for one query and one formulation (WP-237f):
//
//   minimise c^T x   subject to   A x + s = b,   s in the zero cone, then the listed second-order cones
//
// and goes back from its solution to the fields of contract 15.3 and the value that they claim. Both ways share one
// layout of the columns.
//
// Rows, columns and signs are exactly those of 15.4: no scaling, no presolve, and dependent rows stay. No OpenSees type
// and no solver.

#ifndef LadrunoLimitAssembler_h
#define LadrunoLimitAssembler_h

#include "LadrunoLimitProblem.h"

#include <string>
#include <vector>

namespace ladruno_limit {

enum class FormulationKind { Lower, UpperControl, UpperJump };

struct Formulation {
  const char *id;
  const char *bound;      // lower, upper
  int objectiveSign;      // -1, +1
  FormulationKind kind;
};

const Formulation FORMULATIONS[] = {
    {"lower.p1d-vertex.v0", "lower", -1, FormulationKind::Lower},
    {"upper.p2c-vertex.v0", "upper", 1, FormulationKind::UpperControl},
    {"upper.p2d-jump-bernstein.v0", "upper", 1, FormulationKind::UpperJump},
};

// formulation_not_admitted for another id, formulation_not_applicable when the problem's strength excludes it.
const Formulation &findFormulation(const std::string &id, const Problem &problem);

struct ConeBlock {
  i64 dim, count;
};

struct ConicProgram {
  const Formulation *formulation = NULL;
  std::string queryId, problemSha256;
  i64 nVariables = 0, nRows = 0, nZero = 0;
  std::vector<ConeBlock> cones;
  i64 nonnegative = 0;   // rows after the cones that want s >= 0. None in a program of 15.4; only the engine's helpers add them
  // A by columns; row indices increase within a column, and an entry that is exactly zero is not stored
  std::vector<i64> indptr, indices;
  std::vector<double> data;
  std::vector<double> b, c;
};

// The fields that a result stores (contract 15.3), and the number that they claim.
struct Candidate {
  std::vector<double> sigma;             // Lower: (E, 4, 6)
  std::vector<double> resultant;         // Lower: (n_f, 6), the integral of the stored stress
  std::vector<double> velocity;          // Upper: (N, 3) in the control, (E, 10, 3) with jumps
  std::vector<double> footingVelocity;   // Upper: (n_f, 6)
  double value = 0.0, objective = 0.0;
  double referenceWork = 0.0;            // Upper, ray forms: W1 of the stored field. The field bounds nothing unless it is > 0
  bool claims = false;                   // false: no value (W1 <= 0, or a number that is not finite)
};

// The loads of a query on the footings, one row per footing. `support`: F0 is zero and F1 is the direction d.
struct FootingLoads {
  std::vector<Six> F0, F1;
  std::vector<std::array<bool, 6> > restrained;
};
FootingLoads footingLoads(const Problem &problem, const Query &query);

// From a solution x of the program of 15.4 to the fields and their value. The value is computed from the stored fields by
// 15.3 and 17.4 step 6, never from the solver's objective. It is an estimate until the checker has certified it.
// A `support` query of an Upper gets its prescribed footing velocity exactly.
void candidateOf(const Problem &problem, const Query &query, const Formulation &formulation, const std::vector<double> &x,
                 Candidate &candidate);

// Time and memory are linear in the mesh, and the matrix exists once: a first pass over the rows counts the entries of
// each column and a second one writes them in place.
void assemble(const Problem &problem, const Query &query, const Formulation &formulation, ConicProgram &program);

}  // namespace ladruno_limit

#endif
