// $Revision: 1.5 $
// $Date: 2009-05-14 22:45:57 $
// $Source: /usr/local/cvs/OpenSees/SRC/system_of_eqn/eigenSOE/EigenSOE.cpp,v $

// Written: Jun Peng
// Created: Sat Feb. 6, 1999
// Revision: A
//
// Description: This file contains the class definition of EigenSOE.
// EigenSOE is a subclass of SystemOfEqn.
// It has pure virtual functions which must be implemented in it's derived
// subclasses. To solve the genreal eigen value equations means that
// by the given K and M, find the corresponding eigen value and eigen
// vectors.


#include <EigenSOE.h>
#include <Domain.h>     // Ladruno #1555: clearDomainModes
#include <Node.h>
#include <NodeIter.h>
#include <Vector.h>
#include <EigenSolver.h>
#include <AnalysisModel.h>
#include <OPS_Globals.h>
#include <LadrunoUnsymmetricTangent.h>   // Ladruno #1652

EigenSOE::EigenSOE(EigenSolver &theEigenSolver, int classTag)
  :MovableObject(classTag), theSolver(&theEigenSolver)
{

}


EigenSOE::EigenSOE(int classTag)
  :MovableObject(classTag), theSolver(0)
{

}


EigenSOE::~EigenSOE()
{
  if (theSolver != 0)
    delete theSolver;
}

// Ladruno #1652: the option of `eigen` that takes the stiffness for symmetric and does not
// look at it, else 0. ArpackSOE, the default, has a guard; -fullGenLapack takes any matrix.
static const char *
ladrunoSymmetricEigen(int classTag)
{
  switch (classTag) {
  case EigenSOE_TAGS_BandArpackSOE:           return "-genBandArpack";
  case EigenSOE_TAGS_SymArpackSOE:            return "-symmArpack";
  case EigenSOE_TAGS_SymBandEigenSOE:         return "-symmBandLapack";
  case EigenSOE_TAGS_SymmGeneralizedEigenSOE: return "-symmGenLapack";
  case EigenSOE_TAGS_FeastEigenSOE:           return "-feast";
  case EigenSOE_TAGS_LadrunoCMS:              return "-ladrunoCMS";
  default:                                    return 0;
  }
}

int 
EigenSOE::solve(int numModes, bool generalized, bool findSmallest)
{
  if (!ladrunoToldSymmetric && Ladruno::unsymmetricTangentSeen()) {
    const char *name = ladrunoSymmetricEigen(this->getClassTag());
    if (name != 0) {
      ladrunoToldSymmetric = true;
      opserr << "WARNING `eigen " << name << "` takes the stiffness for symmetric, but `geomTransf PDelta "
	"-fullTangent` makes it UNSYMMETRIC: the modes are NOT reliable. Use `eigen -fullGenLapack`, or leave "
	"the option out. Reported once.\n";
    }
  }

  if (theSolver == 0)
    return -1;
  else
    return (theSolver->solve(numModes, generalized, findSmallest));
}

int
EigenSOE::setSolver(EigenSolver &newSolver)
{
    theSolver = &newSolver;
    return 0;
}

EigenSolver *
EigenSOE::getSolver(void)
{	
    return theSolver;
}

const Vector &
EigenSOE::getEigenvector(int mode) {
    return theSolver->getEigenvector(mode);
}

// Ladruno #1555: an empty spectrum, not an unset one: Domain::getEigenvalues and
// Node::getEigenvectors end the process when unset, while with zero modes
// nodeEigenvector, modalProperties and the recorders refuse with a message.
void
EigenSOE::clearDomainModes(Domain &theDomain)
{
  theDomain.setEigenvalues(Vector(0));
  theDomain.unsetModalProperties();

  Node *theNode;
  NodeIter &theNodes = theDomain.getNodes();
  while ((theNode = theNodes()) != 0)
    theNode->setNumEigenvectors(0);
}

double 
EigenSOE::getEigenvalue(int mode) {
    return theSolver->getEigenvalue(mode);
}


int 
EigenSOE::setLinks(AnalysisModel &theModel)
{
  return 0;
}

