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
// OPS_LadrunoLimit -- the `limitAnalysis` command (WP-237f, ADR 237). One row of
// SRC/interpreter/LadrunoCommandTable.h; the same code serves opensees.pyd and OpenSees.exe through the elementAPI
// cursor. It needs no model, no Domain and no analysis.
//
//   limitAnalysis problem -file <stem>.la.h5      reads and validates; returns the problem's hash
//   limitAnalysis export -query <id> -formulation <id> -file <path>
//                                                 writes the conic program; <path> is the whole name
//   limitAnalysis solve -query <id> -formulation <id> -file <stem>.ladruno
//                 [-adapter <library>] [-linearSolver <name>] [-timeLimit <seconds>]
//                                                 solves it and stores the result; returns a dictionary
//   limitAnalysis info                            a dictionary on the loaded problem
//   limitAnalysis reset                           forgets the problem
//
// A refusal prints `WARNING limitAnalysis <sub-command> -- <code>: <detail>` and is an error in both interpreters. The
// codes are those of tests/limit_interface.md and Ladruno_implementation/237f_limit_files.md.
//
// The engine keeps one problem. A `problem` command that fails after its arguments were read leaves none, so that an
// export can never use the problem of an earlier command. `wipe` clears it too, through ladrunoLimitReset().
// An export that fails after its arguments were read leaves no program under its name, an older one included; if that
// one cannot be read or deleted, the message says that it is left. A file that is not an exported program is never replaced or deleted.

#include "LadrunoLimitAssembler.h"
#include "LadrunoLimitIO.h"
#include "LadrunoLimitProblem.h"
#include "LadrunoLimitResult.h"
#include "LadrunoLimitSolver.h"

#include <LadrunoThreads.h>
#include <Ladruno_mutation.h>
#include <OPS_Globals.h>
#include <OPS_Stream.h>
#include <elementAPI.h>

#include <climits>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <memory>
#include <string>
#include <utility>
#include <vector>

// The kernel is free of OpenSees and repeats the mutation codes; here both are in sight.
static_assert(ladruno_limit::MUT_NOTRACTION == LADRUNO_MUT_NOTRACTION, "LIMIT mutation code NOTRACTION drifted");
static_assert(ladruno_limit::MUT_NOGRAVITY == LADRUNO_MUT_NOGRAVITY, "LIMIT mutation code NOGRAVITY drifted");
static_assert(ladruno_limit::MUT_RESULTANTFLIP == LADRUNO_MUT_RESULTANTFLIP, "LIMIT mutation code RESULTANTFLIP drifted");
static_assert(ladruno_limit::MUT_WEAKCONE == LADRUNO_MUT_WEAKCONE, "LIMIT mutation code WEAKCONE drifted");
static_assert(ladruno_limit::MUT_LAXSTORAGE == LADRUNO_MUT_LAXSTORAGE, "LIMIT mutation code LAXSTORAGE drifted");
static_assert(ladruno_limit::MUT_ZEROTEXT == LADRUNO_MUT_ZEROTEXT, "LIMIT mutation code ZEROTEXT drifted");
static_assert(ladruno_limit::MUT_SHAREDNODE == LADRUNO_MUT_SHAREDNODE, "LIMIT mutation code SHAREDNODE drifted");
static_assert(ladruno_limit::MUT_ONEVERTEX == LADRUNO_MUT_ONEVERTEX, "LIMIT mutation code ONEVERTEX drifted");
static_assert(ladruno_limit::MUT_IDLELOAD == LADRUNO_MUT_IDLELOAD, "LIMIT mutation code IDLELOAD drifted");

namespace {

struct LoadedProblem {
  std::string path;
  ladruno_limit::Problem problem;
};

std::unique_ptr<LoadedProblem> g_loaded;

int fail(const std::string &message)
{
  opserr << "WARNING limitAnalysis " << message.c_str() << endln;
  return -1;
}

// The next argument, which must be a text. Python answers a placeholder for anything that is not a str.
bool nextText(std::string &out)
{
  if (OPS_GetNumRemainingInputArgs() < 1) return false;
  const char *s = OPS_GetString();
  if (s == 0 || std::strcmp(s, "Invalid String Input!") == 0) return false;
  out = s;
  return !out.empty();
}

struct Option {
  const char *name;
  std::string value;
  bool optional = false;
  bool number = false;   // a number of the script's language is taken too
};

// The next argument as a text, whatever type Python gave it.
bool nextAsText(std::string &out)
{
  char buffer[128] = "";
  if (OPS_GetNumRemainingInputArgs() < 1 || OPS_GetStringFromAll(buffer, (int)sizeof(buffer) - 1) == 0) return false;   // Python's writes no final zero
  out = buffer;
  return !out.empty() && out.size() < sizeof(buffer) - 2 && out != "Invalid String Input!";   // a longer one may be cut
}

// Reads `-name value` pairs in any order: every option once, and nothing else.
bool readOptions(const std::string &sub, std::vector<Option> &options)
{
  std::string usage = sub;
  for (const Option &option : options) {
    const std::string part = std::string(option.name) + " <" + (option.name + 1) + ">";
    usage += option.optional ? " [" + part + "]" : " " + part;
  }
  while (OPS_GetNumRemainingInputArgs() > 0) {
    std::string name, value;
    Option *found = 0;
    if (nextText(name))
      for (Option &option : options)
        if (name == option.name) found = &option;
    if (found == 0) {
      fail(sub + " -- argument not understood: '" + name + "'. Use: " + usage);
      return false;
    }
    if (!found->value.empty() || !(found->number ? nextAsText(value) : nextText(value))) {
      fail(sub + " -- " + name + (found->value.empty() ? (found->number ? " needs a number" : " needs a text") : " is given twice") + ". Use: " + usage);
      return false;
    }
    found->value = value;
  }
  for (const Option &option : options)
    if (option.value.empty() && !option.optional) {
      fail(sub + " -- " + option.name + " is missing. Use: " + usage);
      return false;
    }
  return true;
}

bool noMoreArguments(const std::string &sub)
{
  if (OPS_GetNumRemainingInputArgs() == 0) return true;
  fail(sub + " takes no argument");
  return false;
}

int cmdProblem()
{
  std::vector<Option> options = {{"-file", ""}};
  if (!readOptions("problem", options)) return -1;
  g_loaded.reset();
  std::unique_ptr<LoadedProblem> loaded(new LoadedProblem);
  loaded->path = options[0].value;
  try {
    ladruno_limit::readProblem(loaded->path, loaded->problem);
  } catch (const std::bad_alloc &) {
    return fail("problem -- not enough memory for this problem");
  } catch (const std::exception &error) {
    return fail(std::string("problem -- ") + error.what());
  }
  g_loaded = std::move(loaded);
  return OPS_SetString(g_loaded->problem.sha256.c_str());
}

int cmdExport()
{
  std::vector<Option> options = {{"-query", ""}, {"-formulation", ""}, {"-file", ""}};
  if (!readOptions("export", options)) return -1;
  const std::string &path = options[2].value;
  if (!ladruno_limit::hdf5Available()) return fail("export -- no_hdf5: this build has no HDF5 library (1.12 or later)");
  try {
    const ladruno_limit::Occupant occupant = ladruno_limit::occupantOf(path);
    if (occupant == ladruno_limit::Occupant::Other)
      return fail("export -- '" + path + "' exists and is not an exported program, or cannot be read because another program "
                  "has it open; it is left as it is");
    if (occupant == ladruno_limit::Occupant::Program && !ladruno_limit::removeFile(path))
      return fail("export -- the older program '" + path +
                  "' cannot be deleted, and it is still there: another program may have it open");
    if (!g_loaded) return fail("export -- no problem is loaded: run `limitAnalysis problem -file <path>` first");
    const ladruno_limit::Problem &problem = g_loaded->problem;
    const ladruno_limit::Query &query = problem.query(options[0].value);
    const ladruno_limit::Formulation &formulation = ladruno_limit::findFormulation(options[1].value, problem);
    ladruno_limit::ConicProgram program;
    ladruno_limit::assemble(problem, query, formulation, program);
    ladruno_limit::writeProgram(path, program);
  } catch (const std::bad_alloc &) {
    return fail("export -- not enough memory for this program");
  } catch (const std::exception &error) {
    return fail(std::string("export -- ") + error.what());
  }
  return 0;
}

std::string digits(double v, const char *format)
{
  char buffer[64];
  std::snprintf(buffer, sizeof(buffer), format, v);
  return buffer;
}

// A solve without a value is an answer and no error: the command returns its status, and the dictionary has no `value`.
int cmdSolve()
{
  using namespace ladruno_limit;
  std::vector<Option> options = {{"-query", ""}, {"-formulation", ""}, {"-file", ""},
                                 {"-adapter", "", true}, {"-linearSolver", "", true}, {"-timeLimit", "", true, true},
                                 {"-threads", "", true, true}};
  if (!readOptions("solve", options)) return -1;
  SolveOptions how;
  how.linearSolver = options[4].value;
  if (!options[5].value.empty()) {
    char *end = 0;
    how.timeLimit = std::strtod(options[5].value.c_str(), &end);
    if (*end != '\0' || !(how.timeLimit > 0.0) || !std::isfinite(how.timeLimit))
      return fail("solve -- -timeLimit needs a positive number of seconds, not '" + options[5].value + "'");
  }
  if (!options[6].value.empty()) {
    char *end = 0;
    const double threads = std::strtod(options[6].value.c_str(), &end);   // Python may hand over 4 as 4.0
    if (*end != '\0' || !(threads >= 1.0 && threads <= 1024.0) || threads != std::floor(threads))
      return fail("solve -- -threads needs a whole number from 1 to 1024, not '" + options[6].value + "'");
    how.threads = (int)threads;
  }
  const std::string &path = options[2].value;
  if (!hdf5Available()) return fail("solve -- no_hdf5: this build has no HDF5 library (1.12 or later)");
  if (!g_loaded) return fail("solve -- no problem is loaded: run `limitAnalysis problem -file <path>` first");
  try {
    const Problem &problem = g_loaded->problem;
    const Query &query = problem.query(options[0].value);
    const Formulation &formulation = findFormulation(options[1].value, problem);

    // Everything that can refuse the result comes before the solve.
    Result result;
    result.formulation = &formulation;
    result.queryId = query.id;
    result.problemSha256 = problem.sha256;
    result.recordArrays = recordArraysName(g_loaded->path, query.id, formulation);
    const std::string earlier = lookAtResults(path, problem, query, formulation, result.recordArrays).earlier;
    mustBeWritable(path);
    std::string library;
    const ladruno_limit_adapter &adapter = loadAdapter(options[3].value, library);

    ConicProgram program;
    assemble(problem, query, formulation, program);
    Solution solution;
    solve(problem, query, program, adapter, how, solution);
    program = ConicProgram();   // its memory is not needed any more

    if (statusHasValue(solution.status)) {
      result.take(problem, solution.field);
      if (solution.hasInterior) result.takeInterior(problem, solution.interiorSigma, solution.interiorValue);
    }
    result.status = solution.status;
    result.solverName = adapter.solver_name;
    result.solverVersion = adapter.solver_version ? adapter.solver_version : "";
    result.settings = solution.settings;
    if (!solution.reason.empty()) result.settings["reason"] = solution.reason;
    result.hasWallTime = solution.solved;
    result.wallTime = solution.wallTime;
    result.seal();
    std::string stage;
    try {
      stage = writeResult(path, problem, query, result);
    } catch (const std::exception &error) {   // the answer of the solve appears at least here
      throw std::runtime_error(std::string(error.what()) + ". The solve ended with " + result.status +
                               (result.hasValue ? ", value " + digits(result.value, "%.17g") : " (" + solution.reason + ")") +
                               ", after " + digits(solution.wallTime, "%.3g") + " s");
    }

    GenericDict out;
    out["file"] = path;
    out["adapter"] = library;
    out["status"] = result.status;
    out["statusRaw"] = solution.statusText;
    out["iterations"] = (int)solution.iterations;
    out["wallTime"] = solution.wallTime;
    out["stored"] = stage.empty() ? 0 : 1;
    if (!stage.empty()) {
      out["stage"] = stage;
      out["resultSha256"] = result.sha256;
    }
    if (result.hasValue) {
      out["value"] = result.value;
      if (formulation.kind == FormulationKind::Lower)
        out["interior"] = solution.hasInterior ? "stored" : solution.needsInterior ? "missing" : "not needed";
      if (solution.needsInterior && !solution.hasInterior)
        opserr << ("WARNING limitAnalysis solve -- the value of query '" + query.id + "' with " + formulation.id +
                   " is stored, but without the interior stress field that the checker needs to certify it: " + solution.interiorReason)
                      .c_str()
               << endln;
    } else {
      out["reason"] = solution.reason;
      std::string message = "WARNING limitAnalysis solve -- no value for query '" + query.id + "' with " + formulation.id + ": " +
                            result.status + " (" + solution.reason + ")";
      if (solution.solved)
        message += ". The solver said '" + solution.statusText + "' after " + digits(solution.wallTime, "%.3g") + " s and " +
                   std::to_string(solution.iterations) + " iterations";
      message += stage.empty() ? ". '" + path + "' is unchanged and still holds the value of an EARLIER solve of this query"
                 : earlier.empty() ? std::string(". The status is stored")
                                   : std::string(". The status replaces an earlier one, which had no value either");
      opserr << message.c_str() << endln;
    }
    return OPS_SetGenericDict(out);
  } catch (const std::bad_alloc &) {
    return fail("solve -- not enough memory");
  } catch (const std::exception &error) {
    return fail(std::string("solve -- ") + error.what());
  }
}

int cmdInfo()
{
  if (!noMoreArguments("info")) return -1;
  GenericDict out;
  std::vector<std::string> formulations;
  for (const ladruno_limit::Formulation &formulation : ladruno_limit::FORMULATIONS) formulations.push_back(formulation.id);
  out["formulations"] = formulations;
  out["hdf5"] = ladruno_limit::hdf5Available() ? 1 : 0;
  out["loaded"] = g_loaded ? 1 : 0;
  if (g_loaded) {
    const ladruno_limit::Problem &problem = g_loaded->problem;
    std::vector<std::string> queries;
    for (const ladruno_limit::Query &query : problem.queries) queries.push_back(query.id);
    out["file"] = g_loaded->path;
    out["name"] = problem.name;
    out["problem_sha256"] = problem.sha256;
    out["queries"] = queries;
    out["nodes"] = (int)problem.numNodes();
    out["elements"] = (int)problem.numTets();
    out["interiorFacets"] = (int)problem.interior.size();
    out["exteriorFacets"] = (int)problem.numFacets();
    out["regions"] = (int)problem.regions.size();
    out["boundarySets"] = (int)problem.sets.size();
    out["footings"] = (int)problem.footings.size();
  }
  return OPS_SetGenericDict(out);
}

}  // namespace

// Called by both `wipe` commands (OpenSeesCommands.cpp, tcl/commands.cpp), not by OPS_clearAllNDMaterial(): some tests
// compile NDMaterial.cpp alone.
void ladrunoLimitReset(void) { g_loaded.reset(); }

int OPS_LadrunoLimitAnalysis(void)
{
  if (ladruno_parallelBuild())
    return fail("-- not available in OpenSeesSP or OpenSeesMP: one problem is one sequential assembly. Use OpenSees or "
                "the opensees Python module");
  std::string sub;
  if (!nextText(sub)) return fail("needs a sub-command: problem, export, solve, info or reset");
  if (sub == "problem") return cmdProblem();
  if (sub == "export") return cmdExport();
  if (sub == "solve") return cmdSolve();
  if (sub == "info") return cmdInfo();
  if (sub == "reset") {
    if (!noMoreArguments("reset")) return -1;
    ladrunoLimitReset();
    return 0;
  }
  return fail("-- unknown sub-command '" + sub + "': use problem, export, solve, info or reset");
}
