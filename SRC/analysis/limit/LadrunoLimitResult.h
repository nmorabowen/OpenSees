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
// LadrunoLimitResult.h -- one result of the limit-analysis engine: the record of contract 15.3 (tests/limit_interface.md)
// with its hash (15.1). LadrunoLimitIO.cpp stores it in <stem>.ladruno (WP-237f part 2).
//
// Nothing here is certified. The value is the number that the field claims, and only the independent checker can turn it
// into a bound.

#ifndef LadrunoLimitResult_h
#define LadrunoLimitResult_h

#include "LadrunoLimitAssembler.h"
#include "LadrunoLimitProblem.h"
#include "LadrunoLimitRecord.h"

#include <string>
#include <vector>

namespace ladruno_limit {

// The engine's name in a record, and no other writer's (237f_limit_results.md 5.1).
const char *const PRODUCER_NAME = "ladruno-limit-engine";
// The version of the engine, then the build: results of two builds can differ.
std::string producerVersion();

// The statuses of contract 17.9 that carry a value.
inline bool statusHasValue(const std::string &status) { return status == "solved" || status == "almost_solved"; }

struct ResultArray {
  std::string name;
  std::vector<i64> shape;
  std::vector<double> values;
};

struct Result {
  const Formulation *formulation = NULL;
  std::string queryId, problemSha256, recordArrays;
  std::string solverName, solverVersion;
  Json settings;
  std::string status;
  bool hasValue = false;
  double value = 0.0, objective = 0.0;
  bool hasWallTime = false;
  double wallTime = 0.0;
  bool hasInterior = false;
  double interiorValue = 0.0;        // of the Lower's interior field (4.6 of the solve steps)
  std::vector<ResultArray> arrays;   // in name order; empty without a value
  std::string sha256;

  // Takes the fields of a candidate out of it.
  void take(const Problem &problem, Candidate &candidate);
  // The interior field of a Lower, after take().
  void takeInterior(const Problem &problem, std::vector<double> &sigma, double value);
  void seal() { sha256 = computeHash(); }

private:
  std::string computeHash() const;
};

// <stem>.<query>.<formulation-id>.result.npz, with <stem> the name of the .la.h5 that was read. Refuses with array_names
// what cannot name a file (237f_limit_results.md 5.1).
std::string recordArraysName(const std::string &problemFile, const std::string &queryId, const Formulation &formulation);

}  // namespace ladruno_limit

#endif
