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
// LadrunoLimitResult -- see the header.

#include "LadrunoLimitResult.h"

#include <utility>

namespace ladruno_limit {

namespace {

const int RECORD_VERSION = 0;
const char *const ENGINE_VERSION = "0.2";   // part 2a of WP-237f

std::string encOptional(bool present, double v) { return present ? encNumber(v) : encNull(); }

}  // namespace

std::string producerVersion()
{
#ifdef OPENSEES_VERSION
  return std::string(ENGINE_VERSION) + "+" + std::string(OPENSEES_VERSION).substr(0, 12);
#else
  return ENGINE_VERSION;
#endif
}

void Result::take(const Problem &problem, Candidate &candidate)
{
  const i64 E = problem.numTets(), nF = (i64)problem.footings.size();
  hasValue = true;
  value = candidate.value;
  objective = candidate.objective;
  arrays.clear();
  const auto add = [&](const char *name, const std::vector<i64> &shape, std::vector<double> &values) {
    arrays.push_back(ResultArray());
    arrays.back().name = name;
    arrays.back().shape = shape;
    arrays.back().values.swap(values);
  };
  switch (formulation->kind) {   // in name order, as the hash wants them
  case FormulationKind::Lower:
    add("resultant", {nF, 6}, candidate.resultant);
    add("sigma", {E, 4, 6}, candidate.sigma);
    break;
  case FormulationKind::UpperControl:
    add("footing_velocity", {nF, 6}, candidate.footingVelocity);
    add("velocity", {problem.numNodes(), 3}, candidate.velocity);
    break;
  case FormulationKind::UpperJump:
    add("element_velocity", {E, 10, 3}, candidate.velocity);
    add("footing_velocity", {nF, 6}, candidate.footingVelocity);
    break;
  }
}

void Result::takeInterior(const Problem &problem, std::vector<double> &sigma, double theValue)
{
  hasInterior = true;
  interiorValue = theValue;
  ResultArray array;
  array.name = "interior_sigma";   // before "resultant"
  array.shape = {problem.numTets(), 4, 6};
  array.values.swap(sigma);
  arrays.insert(arrays.begin(), array);
}

std::string Result::computeHash() const
{
  const Object producer = {{"name", encString(PRODUCER_NAME)}, {"version", encString(producerVersion())}};
  const Object solver = {{"name", encString(solverName)}, {"version", encString(solverVersion)}, {"settings", settings.encoded()}};
  Object document = {{"format", encString("ladruno-limit-result")},
                           {"format_version", encNumber(RECORD_VERSION)},
                           {"arrays", encString(recordArrays)},
                           {"problem_sha256", encString(problemSha256)},
                           {"query_id", encString(queryId)},
                           {"bound", encString(formulation->bound)},
                           {"formulation", encString(formulation->id)},
                           {"producer", encObject(producer)},
                           {"solver", encObject(solver)},
                           {"solver_status", encString(status)},
                           {"objective", encOptional(hasValue, objective)},
                           {"value", encOptional(hasValue, value)},
                           {"wall_time_s", encOptional(hasWallTime, wallTime)}};
  if (hasInterior) document["interior_value"] = encNumber(interiorValue);   // without one the record has no such key
  Sha256 sha;
  const std::string head = encObject(document);
  sha.update(head.data(), head.size());
  for (const ResultArray &array : arrays) {
    hashHeader(sha, array.name.c_str(), "<f8", array.shape);
    hashValues(sha, array.values);
  }
  return sha.hex();
}

std::string recordArraysName(const std::string &problemFile, const std::string &queryId, const Formulation &formulation)
{
#ifdef _WIN32
  const std::size_t slash = problemFile.find_last_of("/\\:");
#else
  const std::size_t slash = problemFile.find_last_of('/');
#endif
  std::string stem = slash == std::string::npos ? problemFile : problemFile.substr(slash + 1);
  const std::string end = ".la.h5";
  require(stem.size() > end.size() && stem.compare(stem.size() - end.size(), end.size(), end) == 0, "array_names",
          "the results are named after the problem file, and '" + stem + "' is not <stem>.la.h5");
  stem.resize(stem.size() - end.size());
  const std::string name = stem + "." + queryId + "." + formulation.id + ".result.npz";
  for (char c : name)
    require((unsigned char)c >= 0x20 && std::string("/\\:*?\"<>|").find(c) == std::string::npos, "array_names",
            "'" + name + "' cannot name a file; rename the query or the problem file");
  return name;
}

}  // namespace ladruno_limit
