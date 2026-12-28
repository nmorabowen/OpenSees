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
#include <classTags.h>

// After FE_Datastore::restoreState, whether it failed or not: a restore that fails half way has deleted objects too.
inline void
ladrunoAfterRestore(bool failed, Domain &theDomain, StaticAnalysis *theStatic, DirectIntegrationAnalysis *theTransient,
		    LinearSOE *theSOE, AnalysisModel *theModel, int &numEigen)
{
  const int what = theDomain.ladrunoTakeRestored();
  const bool begun = theDomain.ladrunoTakeBegun();

  if (theStatic != 0)
    theStatic->ladrunoDomainRestored(what);
  if (theTransient != 0)
    theTransient->ladrunoDomainRestored(what);

#ifdef _PARALLEL_INTERPRETERS
  // OpenSeesMP: the processes number the equations and size the system together, but each one has its own `what`. One that kept its set-up
  // would go to the step while another one waits in the set-up. So all of them set up again. The integrator is not told more than above.
  // MPIDiagonal is wrong after a second set-up (#950): it stays as it is where nothing changed.
  if (theStatic != 0 || theTransient != 0) {
    const bool onlyOnce = theSOE != 0 && theSOE->getClassTag() == LinSOE_TAGS_MPIDiagonalSOE && theSOE->getNumEqn() != 0;
    if (what != 0 || !onlyOnce) {
      if (theStatic != 0)
	theStatic->ladrunoSetUpAgain();
      if (theTransient != 0)
	theTransient->ladrunoSetUpAgain(what);
      if (onlyOnce)
	opserr << "WARNING restore - `system MPIDiagonal` can be set up only once (#950): build the analysis again (`wipeAnalysis`)"
	          " before the next step\n";
    }
  }
#else
  (void)theSOE;
#endif

  if (what == 2) {
    if (theStatic == 0 && theTransient == 0 && theModel != 0)
      theModel->clearAll();
    numEigen = 0;             // the nodes that had the eigenvectors are gone: `modalDamping` asks for a new `eigen`
  }

  if (failed && (what != 0 || begun))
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
