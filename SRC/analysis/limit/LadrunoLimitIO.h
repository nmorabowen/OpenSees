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
// LadrunoLimitIO.h -- the limit-analysis engine's files (WP-237f): reads <stem>.la.h5, and writes
// <stem>.<query>.<formulation>.program.h5 and <stem>.ladruno. The layouts are Ladruno_implementation/237f_limit_files.md
// and 237f_limit_results.md; their executable forms are tests/limit_problem_file.py and tests/limit_result_file.py.

#ifndef LadrunoLimitIO_h
#define LadrunoLimitIO_h

#include "LadrunoLimitAssembler.h"
#include "LadrunoLimitProblem.h"
#include "LadrunoLimitResult.h"

#include <string>
#include <vector>

namespace ladruno_limit {

// False in a build without HDF5, where the functions below refuse with the code `no_hdf5`.
bool hdf5Available();

// Reads and validates. Throws Refusal with a code of the layout or of the contract.
void readProblem(const std::string &path, Problem &problem);

// Writes the program under exactly this name, which must be free. The file appears only when it is complete.
void writeProgram(const std::string &path, const ConicProgram &program);

// What is at `path`: nothing, a program file (which an export may replace), or something else or a file
// that cannot be read (which it may not).
enum class Occupant { Nothing, Program, Other };
Occupant occupantOf(const std::string &path);

// The results file before a result goes into it (237f_limit_results.md 6, step 1).
struct Target {
  std::vector<std::string> keep;   // the stages of the other results
  std::string stage;               // the name of the new one
  std::string earlier;             // the stage of the earlier result of the same query and formulation, if there is one
  bool earlierHasValue = false;
  bool isNew = true;               // no file is there
};

// Refuses with limit_target, array_names or h5_shape whatever could keep a result out of the file at `path`, so that
// nobody solves for an hour to find out. A refused file is left as it is.
Target lookAtResults(const std::string &path, const Problem &problem, const Query &query, const Formulation &formulation,
                     const std::string &recordArrays);

// Refuses with limit_target when no file can be made beside `path`, for instance because its folder does not exist. For the
// look before a solve; it makes an empty file and deletes it.
void mustBeWritable(const std::string &path);

// Puts one result into <stem>.ladruno, beside the results of the other queries and formulations. Returns the name of its
// stage, or an empty text when the result has no value and the file holds an earlier one that has: then the file is not
// touched, and the caller must say so. A finished result that cannot take its place stays under a .partial name, which the
// error gives.
std::string writeResult(const std::string &path, const Problem &problem, const Query &query, const Result &result);

// Deletes a file; paths are UTF-8 on every system.
bool removeFile(const std::string &path);

}  // namespace ladruno_limit

#endif
