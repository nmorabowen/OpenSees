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
  // A by columns; row indices increase within a column, and an entry that is exactly zero is not stored
  std::vector<i64> indptr, indices;
  std::vector<double> data;
  std::vector<double> b, c;
};

// Time and memory are linear in the mesh, and the matrix exists once: a first pass over the rows counts the entries of
// each column and a second one writes them in place.
void assemble(const Problem &problem, const Query &query, const Formulation &formulation, ConicProgram &program);

}  // namespace ladruno_limit

#endif
