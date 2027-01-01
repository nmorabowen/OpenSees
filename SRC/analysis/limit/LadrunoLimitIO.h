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
// LadrunoLimitIO.h -- the limit-analysis engine's two files (WP-237f): reads <stem>.la.h5 and writes
// <stem>.<query>.<formulation>.program.h5. The layout is Ladruno_implementation/237f_limit_files.md; its executable form
// is tests/limit_problem_file.py.

#ifndef LadrunoLimitIO_h
#define LadrunoLimitIO_h

#include "LadrunoLimitAssembler.h"
#include "LadrunoLimitProblem.h"

#include <string>

namespace ladruno_limit {

// False in a build without HDF5, where the two functions below refuse with the code `no_hdf5`.
bool hdf5Available();

// Reads and validates. Throws Refusal with a code of the layout or of the contract.
void readProblem(const std::string &path, Problem &problem);

// Writes the program under exactly this name, which must be free. The file appears only when it is complete.
void writeProgram(const std::string &path, const ConicProgram &program);

// What is at `path`: nothing, a program file (which an export may replace), or something else or a file
// that cannot be read (which it may not).
enum class Occupant { Nothing, Program, Other };
Occupant occupantOf(const std::string &path);

// Deletes a file; paths are UTF-8 on every system.
bool removeFile(const std::string &path);

}  // namespace ladruno_limit

#endif
