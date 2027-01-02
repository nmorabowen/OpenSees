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
// LadrunoLimitSolver.h -- solves one conic program through an adapter that is loaded at run time (WP-237f part 2, ADR 237
// D6). Settings, attempts and statuses follow Ladruno_implementation/237f_solve_steps.md, sections 3, 4 and 6.5.

#ifndef LadrunoLimitSolver_h
#define LadrunoLimitSolver_h

#include "LadrunoLimitAdapter.h"
#include "LadrunoLimitAssembler.h"
#include "LadrunoLimitProblem.h"
#include "LadrunoLimitRecord.h"

#include <string>
#include <vector>

namespace ladruno_limit {

// Loads the adapter at `path`, or for an empty path the one that LADRUNO_LIMIT_ADAPTER names, or else the file
// ladruno_limit_adapter.dll / .so beside this program. The library stays loaded until the process ends. Refusals: no_adapter,
// adapter_load, adapter_version.
const ladruno_limit_adapter &loadAdapter(const std::string &path, std::string &loadedFrom);

struct SolveOptions {
  std::string linearSolver;   // empty: MKL PARDISO when the adapter has it, else faer
  double timeLimit = 0.0;     // seconds for all solves together; 0 for none
  int threads = 0;            // of a built-in linear solver; 0 lets the engine choose
};

struct Solution {
  std::string status;        // contract 17.9
  std::string statusText;    // the solver's own word, empty when nothing was solved
  std::string reason;        // why there is no field, empty when there is one
  Candidate field;           // its value and arrays, when `reason` is empty
  bool needsInterior = false, hasInterior = false;   // a Lower's interior field, when `reason` is empty
  std::vector<double> interiorSigma;
  double interiorValue = 0.0;
  std::string interiorReason;                        // why a needed one is missing
  i64 iterations = 0;
  bool solved = false;       // false when no attempt was made
  double wallTime = 0.0;     // of the solve that `status` speaks of
  Json settings;             // what the record stores
};

// `program` is changed: it is scaled in place. Nothing is stored and nothing is certified here.
void solve(const Problem &problem, const Query &query, ConicProgram &program, const ladruno_limit_adapter &adapter,
           const SolveOptions &options, Solution &solution);

}  // namespace ladruno_limit

#endif
