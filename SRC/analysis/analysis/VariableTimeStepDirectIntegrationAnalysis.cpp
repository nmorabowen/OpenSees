/* ****************************************************************** **
**    OpenSees - Open System for Earthquake Engineering Simulation    **
**          Pacific Earthquake Engineering Research Center            **
**                                                                    **
**                                                                    **
** (C) Copyright 1999, The Regents of the University of California    **
** All Rights Reserved.                                               **
**                                                                    **
** Commercial use of this program without express permission of the   **
** University of California, Berkeley, is strictly prohibited.  See   **
** file 'COPYRIGHT'  in main directory for information on usage and   **
** redistribution,  and for a DISCLAIMER OF ALL WARRANTIES.           **
**                                                                    **
** Developed by:                                                      **
**   Frank McKenna (fmckenna@ce.berkeley.edu)                         **
**   Gregory L. Fenves (fenves@ce.berkeley.edu)                       **
**   Filip C. Filippou (filippou@ce.berkeley.edu)                     **
**                                                                    **
** ****************************************************************** */
                                                                        
// $Revision: 1.7 $
// $Date: 2009-05-11 21:32:27 $
// $Source: /usr/local/cvs/OpenSees/SRC/analysis/analysis/VariableTimeStepDirectIntegrationAnalysis.cpp,v $
                                                                        
                                                                        
// File: ~/analysis/analysis/VariableTimeStepDirectIntegrationAnalysis.C
// 
// Written: fmk 
// Created: 10/00
// Revision: A
//
// Description: This file contains the implementation of the
// VariableTimeStepDirectIntegrationAnalysis class.
//
// What: "@(#) VariableTimeStepDirectIntegrationAnalysis.C, revA"

#include <VariableTimeStepDirectIntegrationAnalysis.h>
#include <LadrunoMaterialStatus.h>   // Ladruno WP-278: the failed-step revert flag
#include <EquiSolnAlgo.h>
#include <TransientIntegrator.h>
#include <Domain.h>
#include <ConvergenceTest.h>
#include <float.h>
#include <math.h>   // Ladruno #1673: fabs
#include <AnalysisModel.h>

// Constructor
VariableTimeStepDirectIntegrationAnalysis::VariableTimeStepDirectIntegrationAnalysis(
			      Domain &the_Domain,
			      ConstraintHandler &theHandler,
			      DOF_Numberer &theNumberer,
			      AnalysisModel &theModel,
			      EquiSolnAlgo &theSolnAlgo,		   
			      LinearSOE &theLinSOE,
			      TransientIntegrator &theTransientIntegrator,
			      ConvergenceTest *theTest)

:DirectIntegrationAnalysis(the_Domain, theHandler, theNumberer, theModel, 
			   theSolnAlgo, theLinSOE, theTransientIntegrator, theTest)
{

}    

VariableTimeStepDirectIntegrationAnalysis::~VariableTimeStepDirectIntegrationAnalysis()
{

}    

int 
VariableTimeStepDirectIntegrationAnalysis::analyze(int numSteps, double dT, double dtMin, double dtMax, int Jd, bool flush)
{
  // get some pointers
  Domain *theDom = this->getDomainPtr();
  EquiSolnAlgo *theAlgo = this->getAlgorithm();
  TransientIntegrator *theIntegratr = this->getIntegrator();
  ConvergenceTest *theTest = theAlgo->getConvergenceTest();
  AnalysisModel *theModel = this->getModel();


  // set some variables
  int result = 0;  
  double totalTimeIncr = numSteps * dT;
  double currentTimeIncr = 0.0;
  double currentDt = dT;
  int numFailed = 0;             // Ladruno #1673: failed steps, and the time reached 1000 failures ago
  double lastTimeIncr = 0.0;

  // loop until analysis has performed the total time incr requested
  while (currentTimeIncr < totalTimeIncr) {

    if (theModel->analysisStep(currentDt) < 0) {
      opserr << "DirectIntegrationAnalysis::analyze() - the AnalysisModel failed in newStepDomain";
      opserr << " at time " << theDom->getCurrentTime() << endln;
      { LadrunoFailedStepRevertScope ladrunoFailedStep;   // Ladruno WP-278: a FAILED step
        theDom->revertToLastCommit(); }
      return -2;
    }

    if (this->checkDomainChange() != 0) {
      opserr << "VariableTimeStepDirectIntegrationAnalysis::analyze() - failed checkDomainChange\n";
      return -1;
    }

    //
    // do newStep(), solveCurrentStep() and commit() as in regular
    // DirectINtegrationAnalysis - difference is we do not return
    // if a failure - we stop the analysis & resize time step if failure
    //

    // Ladruno #1673: a step that is zero, negative or NaN never reaches the end; some integrators accept it
    if (!(currentDt > 0.0) || theIntegratr->newStep(currentDt) < 0) {
      result = -2;
    }


    if (result >= 0) {
      result = theAlgo->solveCurrentStep();
      if (result < 0) 
	result = -3;
    }    

    // AddingSensitivity:BEGIN ////////////////////////////////////
#ifdef _RELIABILITY

    TransientIntegrator* theIntegrator = this->getIntegrator();

    // Ladruno #1673: not after a failed step; the result was overwritten and the failed step was committed
    if (result >= 0 && theIntegrator->shouldComputeAtEachStep()) {
	
      result = theIntegrator->computeSensitivities();
      if (result < 0) {
	opserr << "VariableTimeStepDirectIntegrationAnalysis::analyze() - the SensitivityAlgorithm failed";
	opserr << " at time ";
	opserr << theDom->getCurrentTime() << endln;
	{ LadrunoFailedStepRevertScope ladrunoFailedStep;   // Ladruno WP-278: a FAILED step
	  theDom->revertToLastCommit(); }
	theIntegrator->revertToLastStep();
	return -5;
      }    
    }

#endif
    // AddingSensitivity:END //////////////////////////////////////

    if (result >= 0) {
      result = theIntegratr->commit();
      if (result < 0) 
	result = -4;
    }

    // if the time step was successful increment delta T for the analysis
    // otherwise revert the Domain to last committed state & see if can go on

    const bool stepFailed = result < 0;   // Ladruno #1673
    if (result >= 0) 
      currentTimeIncr += currentDt;
    else {
      const bool loadMissing = theDom->ladrunoIsLoadMissing();   // Ladruno #1650: the revert applies the loads again

      // invoke the revertToLastCommit
      { LadrunoFailedStepRevertScope ladrunoFailedStep;   // Ladruno WP-278: a FAILED step
        theDom->revertToLastCommit(); }
      theIntegratr->revertToLastStep();

      // if last dT was <= min specified the analysis FAILS - return FAILURE
      // Ladruno #1650: a load that cannot be applied stops it too, a shorter step does not repair the load
      if (!(currentDt > dtMin) || loadMissing) {
	opserr << "VariableTimeStepDirectIntegrationAnalysis::analyze() - ";
	opserr << " failed at time " << theDom->getCurrentTime() << endln;
	return result;
      }
    }

    // now we determine a new delta T for next loop
    double newDt = this->determineDt(currentDt, dtMin, dtMax, Jd, theTest);

    if (stepFailed) {
      // Ladruno #1673: the number of iterations says nothing when the element or the integrator failed, and
      // Jd/iterations may be 1 or more. The step after a failed one must be shorter, or dtMin is never reached.
      if (!(newDt < currentDt)) {
	newDt = 0.5*currentDt;
	if (newDt < dtMin)
	  newDt = dtMin;
      }

      // Ladruno #1673: dtMin at or near 0 is no limit. A step too short to change the state "converges", the next
      // ones grow and fail again. So it also ends when the next step is below the round-off of the domain time or
      // of the time asked for, and when 1000 failures have gained less than a millionth of a step.
      const double domainTime = fabs(theDom->getCurrentTime());
      const double largeTime = domainTime > totalTimeIncr ? domainTime : totalTimeIncr;
      bool noProgress = !(largeTime + newDt > largeTime);
      if (++numFailed % 1000 == 0) {
	if (!(currentTimeIncr - lastTimeIncr > 1.0e-6*(dtMax < dT ? dtMax : dT)))
	  noProgress = true;
	lastTimeIncr = currentTimeIncr;
      }
      if (noProgress) {
	opserr << "VariableTimeStepDirectIntegrationAnalysis::analyze() - ";
	opserr << " failed at time " << theDom->getCurrentTime() << ", shorter steps make no progress" << endln;
	return result;
      }

      // reset result for next loop
      result = 0;
    }
    currentDt = newDt;
  }

  if (theDom != 0 && flush) {
    theDom->flushRecorders();
  }

  return 0;
}





double 
VariableTimeStepDirectIntegrationAnalysis::determineDt(double dT, 
						       double dtMin, 
						       double dtMax, 
						       int Jd,
						       ConvergenceTest *theTest)
{
  double newDt = dT;
    
  // get the number of trial steps in the last solveCurrentStep()
  double numLastIter = 1.0;
  if (theTest != 0)
    numLastIter = theTest->getNumTests();
  
  
  // determine new dT based on last dT and Jd and #iter of last step
  double factor = Jd/numLastIter;
  newDt *= factor;
  
  // ensure: dtMin <~~ dT <= dtMax
  if (newDt < dtMin)
    newDt = dtMin - DBL_EPSILON;  // to ensure we get out of the analysis 
                               // loop if can't converge on next step
  else if (newDt > dtMax)
    newDt = dtMax;
    
  return newDt;
}


