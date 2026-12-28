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

#ifndef LadrunoRestored_h
#define LadrunoRestored_h

// Ladruno #1540: what `restore` has to do in both interpreters (OpenSeesCommands.cpp, tcl/commands.cpp).

#include <OPS_Globals.h>
#include <Domain.h>
#include <AnalysisModel.h>
#include <LinearSOE.h>
#include <StaticAnalysis.h>
#include <DirectIntegrationAnalysis.h>

// After FE_Datastore::restoreState, whether it failed or not: a restore that fails half way has deleted objects too.
inline void
ladrunoAfterRestore(bool failed, Domain &theDomain, StaticAnalysis *theStatic, DirectIntegrationAnalysis *theTransient,
		    AnalysisModel *theModel, int &numEigen)
{
  const int what = theDomain.ladrunoTakeRestored();

  if (theStatic != 0)
    theStatic->ladrunoDomainRestored(what);
  if (theTransient != 0)
    theTransient->ladrunoDomainRestored(what);

  if (what == 2) {
    if (theStatic == 0 && theTransient == 0 && theModel != 0)
      theModel->clearAll();
    numEigen = 0;             // the nodes that had the eigenvectors are gone: `modalDamping` asks for a new `eigen`
  }

  if (failed && what != 0)
    opserr << "ERROR restore - the model in memory is now a part of the save: `wipe`, or restore a save that is complete, before `analyze`\n";
}

// For the commands that read the matrix or the unbalance without a step. True: the restore took the set-up away.
inline bool
ladrunoNotSetUp(const char *command, LinearSOE *theSOE, AnalysisModel *theModel)
{
  if (theSOE == 0 || theModel == 0 || theSOE->getNumEqn() == 0 || theModel->getNumDOF_Groups() != 0)
    return false;
  opserr << "WARNING " << command << " - the analysis has not been set up since `restore`: run `analyze` first\n";
  return true;
}

#endif
