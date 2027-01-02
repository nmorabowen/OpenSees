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
                                                                        
// $Revision: 1.26 $
// $Date: 2010-05-08 00:16:43 $
// $Source: /usr/local/cvs/OpenSees/SRC/element/Element.cpp,v $
                                                                        
                                                                        
// Written: fmk 11/95
//
// Purpose: This file contains the class definition for Element.
// Element is an abstract base class and thus no objects of it's type
// can be instantiated. It has pure virtual functions which must be
// implemented in it's derived classes. 
//
// The interface:
//

#include <stdlib.h>
#include <math.h>

#include "Element.h"
#include <LadrunoThreads.h>   // Ladruno WP-192: ladruno_inThreadedRegion
#include <vector>
#include "ElementResponse.h"
//#include <Renderer.h>
#include <Vector.h>
#include <Matrix.h>
#include <Node.h>
#include <Domain.h>

// Ladruno WP-107 (ADR-75b sections 5.3 / 5.4-H7): thread_local. This global is
// written per element INSIDE the threaded Domain::update loop and read by at
// least 7 materials (LadrunoJ2, LadrunoConcrete3D, ASDConcrete3D/1D,
// LadrunoRCConcrete, LadrunoRCFiniteStrain, ASDSteel1D) to pick up a
// regularization characteristic length. Left as a plain global, a threaded loop
// A makes one element's material latch ANOTHER element's lch -- a converged,
// plausible, WRONG softening response, which is the worst failure mode in
// ADR-75b's risk register. thread_local removes the race outright.
//
// Behaviour change, serial: NONE (one thread => one instance). Threaded: the
// value left behind after the loop is "the last element this thread handled"
// instead of "the last element in iteration order". Nothing reads the residual.
thread_local Element *ops_TheActiveElement = 0;

// Ladruno WP-192: the per-thread twin of Element's class-wide Rayleigh pool.
// theMatrices / theVectors1 / theVectors2 hand ONE Matrix and two Vectors to
// every element with the same number of dof, and getDamp / getMass /
// getResistingForceIncInertia / getRayleighDampingForces build their results
// in them -- a 100% collision for two same-size elements on two threads.
// Inside a WP-192 threaded loop (ladruno_inThreadedRegion) each thread gets its
// own Matrix / Vector of the same size for the same slot; everywhere else the
// shared objects are returned, so every serial path is untouched.
namespace {
  struct LadrunoElePool {
    std::vector<Matrix *> m;
    std::vector<Vector *> v1, v2;
    ~LadrunoElePool() {
      for (size_t i = 0; i < m.size(); i++) delete m[i];
      for (size_t i = 0; i < v1.size(); i++) delete v1[i];
      for (size_t i = 0; i < v2.size(); i++) delete v2[i];
    }
  };
  thread_local LadrunoElePool ladrunoElePool;
}

static Matrix *
ladrunoElePoolM(Matrix *shared, int slot)
{
  if (!ladruno_inThreadedRegion() || shared == 0 || slot < 0)
    return shared;
  std::vector<Matrix *> &m = ladrunoElePool.m;
  if ((int)m.size() <= slot)
    m.resize(slot + 1, (Matrix *)0);
  if (m[slot] == 0 || m[slot]->noRows() != shared->noRows() || m[slot]->noCols() != shared->noCols()) {
    delete m[slot];
    m[slot] = new Matrix(shared->noRows(), shared->noCols());
  }
  return m[slot];
}

static Vector *
ladrunoElePoolV(Vector *shared, int slot, int which)
{
  if (!ladruno_inThreadedRegion() || shared == 0 || slot < 0)
    return shared;
  std::vector<Vector *> &v = (which == 1) ? ladrunoElePool.v1 : ladrunoElePool.v2;
  if ((int)v.size() <= slot)
    v.resize(slot + 1, (Vector *)0);
  if (v[slot] == 0 || v[slot]->Size() != shared->Size()) {
    delete v[slot];
    v[slot] = new Vector(shared->Size());
  }
  return v[slot];
}


Matrix **Element::theMatrices; 
Vector **Element::theVectors1; 
Vector **Element::theVectors2; 
int  Element::numMatrices(0);

// Element(int tag, int noExtNodes);
// 	constructor that takes the element's unique tag and the number
//	of external nodes for the element.

Element::Element(int tag, int cTag) 
  :DomainComponent(tag, cTag), alphaM(0.0), 
  betaK(0.0), betaK0(0.0), betaKc(0.0), 
      Kc(0), previousK(0), numPreviousK(0), index(-1), nodeIndex(-1),
      is_this_element_active(true)
{
  // does nothing
  ops_TheActiveElement = this;
}

Element::~Element() 
{
  // Ladruno WP-1494: the materials ask this pointer for the size of their element on the first trial. After wipe or remove
  // element it must not lead to a deleted one. The threads of a loop over the elements set their own before they read it
  if (ops_TheActiveElement == this)
    ops_TheActiveElement = 0;

  if (Kc != 0)
    delete Kc;

  if (previousK != 0) {
    for (int i=0; i<numPreviousK; i++)
      delete previousK[i];
    delete [] previousK;
  }
}

int
Element::commitState(void)
{
  if (Kc != 0)
    *Kc = this->getTangentStiff();
  
  return 0;
}

int
Element::update(void)
{
    return 0;
}

int
Element::revertToStart(void)
{
  return 0;
}


void 
Element::zeroLoad(void)
{

}

int 
Element::addInertiaLoadToUnbalance(const Vector &accel)
{
  return -1;
}


int
Element::setRayleighDampingFactors(double alpham, double betak, double betak0, double betakc)
{
  alphaM = alpham;
  betaK  = betak;
  betaK0 = betak0;
  betaKc = betakc;

  // check that memory has been allocated to store compute/return
  // damping matrix & residual force calculations
  if (index == -1) {
    int numDOF = this->getNumDOF();

    for (int i=0; i<numMatrices; i++) {
      Matrix *aMatrix = theMatrices[i];
      if (aMatrix->noRows() == numDOF) {
	index = i;
	i = numMatrices;
      }
    }
    if (index == -1) {
      Matrix **nextMatrices = new Matrix *[numMatrices+1];
      if (nextMatrices == 0) {
	opserr << "Element::getTheMatrix - out of memory\n";
      }
	  int j;
      for (j=0; j<numMatrices; j++)
	nextMatrices[j] = theMatrices[j];
      Matrix *theMatrix = new Matrix(numDOF, numDOF);
      if (theMatrix == 0) {
	opserr << "Element::getTheMatrix - out of memory\n";
	exit(-1);
      }
      nextMatrices[numMatrices] = theMatrix;

      Vector **nextVectors1 = new Vector *[numMatrices+1];
      Vector **nextVectors2 = new Vector *[numMatrices+1];
      if (nextVectors1 == 0 || nextVectors2 == 0) {
	opserr << "Element::getTheVector - out of memory\n";
	exit(-1);
      }

      for (j=0; j<numMatrices; j++) {
	nextVectors1[j] = theVectors1[j];
	nextVectors2[j] = theVectors2[j];
      }
	
      Vector *theVector1 = new Vector(numDOF);
      Vector *theVector2 = new Vector(numDOF);
      if (theVector1 == 0 || theVector2 == 0) {
	opserr << "Element::getTheVector - out of memory\n";
	exit(-1);
      }

      nextVectors1[numMatrices] = theVector1;
      nextVectors2[numMatrices] = theVector2;

      if (numMatrices != 0) {
	delete [] theMatrices;
	delete [] theVectors1;
	delete [] theVectors2;
      }
      index = numMatrices;
      numMatrices++;
      theMatrices = nextMatrices;
      theVectors1 = nextVectors1;
      theVectors2 = nextVectors2;
    }
  }

  // if need storage for Kc go get it
  if (betaKc != 0.0) {  
    if (Kc == 0) 
      Kc = new Matrix(this->getTangentStiff());
    if (Kc == 0) {
      opserr << "WARNING - ELEMENT::setRayleighDampingFactors - out of memory\n";
      betaKc = 0.0;
    }

    // if don't need storage for Kc & have allocated some for it, free the memory
  } else if (Kc != 0) { 
      delete Kc;
      Kc = 0;
  }

  return 0;
}

int
Element::setDamping(Domain *theDomain, Damping *theDamping)
{
  opserr << "Element::setDamping - Damping is yet to be implemented for " << this->getClassType() << " Element #" << this->getTag() << endln;
  return 0;
}

const Matrix &
Element::getDamp(void) 
{
  if (index == -1 || (Kc == 0 && betaKc != 0.0)) {   // Ladruno WP-1571
    this->Element::setRayleighDampingFactors(alphaM, betaK, betaK0, betaKc);   // Ladruno
  }

  // now compute the damping matrix
  Matrix *theMatrix = ladrunoElePoolM(theMatrices[index], index);   // Ladruno WP-192 
  theMatrix->Zero();
  if (alphaM != 0.0)
    theMatrix->addMatrix(0.0, this->getMass(), alphaM);
  if (betaK != 0.0)
    theMatrix->addMatrix(1.0, this->getTangentStiff(), betaK);      
  if (betaK0 != 0.0)
    theMatrix->addMatrix(1.0, this->getInitialStiff(), betaK0);      
  if (betaKc != 0.0)
    theMatrix->addMatrix(1.0, *Kc, betaKc);      

  // return the computed matrix
  return *theMatrix;
}



const Matrix &
Element::getMass(void)
{
  if (index  == -1) {
    this->Element::setRayleighDampingFactors(alphaM, betaK, betaK0, betaKc);   // Ladruno
  }

  // zero the matrix & return it
  Matrix *theMatrix = ladrunoElePoolM(theMatrices[index], index);   // Ladruno WP-192 
  theMatrix->Zero();
  return *theMatrix;
}

const Vector &
Element::getResistingForceIncInertia(void) 
{
  if (index == -1 || (Kc == 0 && betaKc != 0.0)) {   // Ladruno WP-1571
    this->Element::setRayleighDampingFactors(alphaM, betaK, betaK0, betaKc);   // Ladruno
  }

  Matrix *theMatrix = ladrunoElePoolM(theMatrices[index], index);   // Ladruno WP-192 
  Vector *theVector = ladrunoElePoolV(theVectors2[index], index, 2);   // Ladruno WP-192
  Vector *theVector2 = ladrunoElePoolV(theVectors1[index], index, 1);   // Ladruno WP-192

  //
  // perform: R = P(U) - Pext(t);
  //

  (*theVector) = this->getResistingForce();

  //
  // perform: R = R - M * a
  //

  int loc = 0;
  Node **theNodes = this->getNodePtrs();
  int numNodes = this->getNumExternalNodes();

  int i;
  for (i=0; i<numNodes; i++) {
    const Vector &acc = theNodes[i]->getAccel();
    for (int i=0; i<acc.Size(); i++) {
      (*theVector2)(loc++) = acc(i);
    }
  }
  theVector->addMatrixVector(1.0, this->getMass(), *theVector2, +1.0);

  //
  // perform: R = R + (alphaM * M + betaK0 * K0 + betaK * K) * v
  //            = R + D * v
  //

  // determine the vel vector from ele nodes
  loc = 0;
  for (i=0; i<numNodes; i++) {
    const Vector &vel = theNodes[i]->getTrialVel();
    for (int i=0; i<vel.Size(); i++) {
      (*theVector2)(loc++) = vel[i];
    }
  }

  // now compute the damping matrix
  theMatrix->Zero();
  if (alphaM != 0.0)
    theMatrix->addMatrix(0.0, this->getMass(), alphaM);
  if (betaK != 0.0)
    theMatrix->addMatrix(1.0, this->getTangentStiff(), betaK);      
  if (betaK0 != 0.0)
    theMatrix->addMatrix(1.0, this->getInitialStiff(), betaK0);      
  if (betaKc != 0.0)
    theMatrix->addMatrix(1.0, *Kc, betaKc);      

  // finally the D * v
  theVector->addMatrixVector(1.0, *theMatrix, *theVector2, 1.0);

  return *theVector;
}


const Vector &
Element::getRayleighDampingForces(void)
{

  // Ladruno — the `index == -1` self-heal (here and at the 10 sibling sites in
  // this file) used to call the VIRTUAL setRayleighDampingFactors. An element
  // that overrides it to ignore Rayleigh damping — six do in this fork
  // (LadrunoUP, LadrunoRigidBody and the four penalty ties) — never reaches the
  // base allocator, so `index` stays -1 and the very next line dereferences
  // theMatrices[-1]: an access violation, not a wrong number. Qualifying the
  // call lets the base allocate its own scratch slot unconditionally; the
  // stored factors are untouched, so an element that ignores Rayleigh simply
  // reports a zero damping force, which is what it means.
  if (index == -1 || (Kc == 0 && betaKc != 0.0)) {   // Ladruno WP-1571
    this->Element::setRayleighDampingFactors(alphaM, betaK, betaK0, betaKc);   // Ladruno
  }

  Matrix *theMatrix = ladrunoElePoolM(theMatrices[index], index);   // Ladruno WP-192 
  Vector *theVector = ladrunoElePoolV(theVectors2[index], index, 2);   // Ladruno WP-192
  Vector *theVector2 = ladrunoElePoolV(theVectors1[index], index, 1);   // Ladruno WP-192

  //
  // perform: R = (alphaM * M + betaK0 * K0 + betaK * K) * v
  //            = D * v
  //

  // determine the vel vector from ele nodes
  Node **theNodes = this->getNodePtrs();
  int numNodes = this->getNumExternalNodes();
  int loc = 0;
  for (int i=0; i<numNodes; i++) {
    const Vector &vel = theNodes[i]->getTrialVel();
    for (int i=0; i<vel.Size(); i++) {
      (*theVector2)(loc++) = vel[i];
    }
  }

  // now compute the damping matrix
  theMatrix->Zero();
  if (alphaM != 0.0)
    theMatrix->addMatrix(0.0, this->getMass(), alphaM);
  if (betaK != 0.0)
    theMatrix->addMatrix(1.0, this->getTangentStiff(), betaK);      
  if (betaK0 != 0.0)
    theMatrix->addMatrix(1.0, this->getInitialStiff(), betaK0);      
  if (betaKc != 0.0)
    theMatrix->addMatrix(1.0, *Kc, betaKc);      

  // finally the D * v
  theVector->addMatrixVector(0.0, *theMatrix, *theVector2, 1.0);

  return *theVector;
}

int 
Element::addLoad(ElementalLoad *theLoad, double loadFactor) {
  return 0;
}

int 
Element::addLoad(ElementalLoad *theLoad, const Vector &loadFactors) {
  return 0;
}

/*
int 
Element::addInertiaLoadToUnbalance(const Vector &accel)
{
  // some vectors to hold the load increment and RV
  int ndof = this->getNumDOF();
  Vector load(ndof);
  Vector RV(ndof);

  // 
  // for each node we will add it's R*accel contribution to RV
  //

  const ID &theNodes = this->getExternalNodes();
  int numNodes = theNodes.Size();
  int loc = 0;
  Domain *theDomain = this->getDomain();
  for (int i=0; i<numNodes; i++) {
    Node *theNode = theDomain->getNode(theNodes(i));
    if (theNode == 0)
      return -1;
    else {
      int numNodeDOF = theNode->getNumberDOF();
      const Vector &nodeRV = theNode->getRV(accel);
      for (int j=0; j<numNodeDOF; j++)
#ifdef _G3DEBUG
 	if (loc<ndof)
#endif
	  RV(loc++) = nodeRV(j);
    }
  }

  //
  // now we determine - M * R * accel
  //
  const Matrix &mass = this->getMass();
  load = mass * RV;
  load *= -1.0;

  return this->addLoad(load);
}
*/

bool
Element::isSubdomain(void)
{
    return false;
}

Response*
Element::setResponse(const char **argv, int argc, OPS_Stream &output)
{
  Response *theResponse = 0;

  output.tag("ElementOutput");
  output.attr("eleType",this->getClassType());
  output.attr("eleTag",this->getTag());
  int numNodes = this->getNumExternalNodes();
  const ID &nodes = this->getExternalNodes();
  static char nodeData[32];

  for (int i=0; i<numNodes; i++) {
    sprintf(nodeData,"node%d",i+1);
    output.attr(nodeData,nodes(i));
  }

  if (strcmp(argv[0],"force") == 0 || strcmp(argv[0],"forces") == 0 ||
      strcmp(argv[0],"globalForce") == 0 || strcmp(argv[0],"globalForces") == 0) {
    const Vector &force = this->getResistingForce();
    int size = force.Size();
    for (int i=0; i<size; i++) {
      sprintf(nodeData,"P%d",i+1);
      output.tag("ResponseType",nodeData);
    }
    // Using "strange" numbers to avoid conflicts with Element subclasses
    theResponse = new ElementResponse(this, 111111, this->getResistingForce());
  }

  else if (strcmp(argv[0],"dampingForce") == 0 || strcmp(argv[0],"dampingForces") == 0) {
    const Vector &force = this->getResistingForce();
    int size = force.Size();
    for (int i=0; i<size; i++) {
      sprintf(nodeData,"P%d",i+1);
      output.tag("ResponseType",nodeData);
    }
    theResponse = new ElementResponse(this, 222222, this->getResistingForce());
  }

  else if (strcmp(argv[0],"dynamicForce") == 0 || strcmp(argv[0],"dynamicForces") == 0) {
    const Vector &force = this->getResistingForce();
    int size = force.Size();
    for (int i=0; i<size; i++) {
      sprintf(nodeData,"P%d",i+1);
      output.tag("ResponseType",nodeData);
    }
    theResponse = new ElementResponse(this, 333333, this->getResistingForce());
  }

  else if (strcmp(argv[0],"inertialForce") == 0 || strcmp(argv[0],"inertialForces") == 0) {
    const Vector &force = this->getResistingForce();
    int size = force.Size();
    for (int i=0; i<size; i++) {
      sprintf(nodeData,"P%d",i+1);
      output.tag("ResponseType",nodeData);
    }
    theResponse = new ElementResponse(this, 444444, this->getResistingForce());
  }


  output.endTag();
  return theResponse;
}

int
Element::getResponse(int responseID, Information &eleInfo)
{
  switch (responseID) {
  case 111111: // global forces
    return eleInfo.setVector(this->getResistingForce());
  case 222222:
    return eleInfo.setVector(this->getRayleighDampingForces());
  case 333333:
    return eleInfo.setVector(this->getResistingForceIncInertia());
  case 444444: {
    // Ladruno (WP-124): evaluate in a FIXED order into an owned copy. The original
    // one-expression form `GRFII() - damping() - getResistingForce()` leaves the
    // call order unspecified, and the accessors return references into element
    // storage that the other calls overwrite (FourNodeQuad-style elements return
    // the same P from both residual accessors; LadrunoBrick's GRFII refills the
    // resid getResistingForce returns). GCC's order made inertialForce EXACTLY 0
    // for such elements; MSVC's happened to be right.
    Vector inertial(this->getResistingForceIncInertia());
    inertial -= this->getRayleighDampingForces();
    inertial -= this->getResistingForce();
    return eleInfo.setVector(inertial);
  }

  default:
    return -1;
  }
}

int
Element::getResponseSensitivity(int responseID, int gradIndex,
				Information &eleInfo)
{
  return -1;
}

// AddingSensitivity:BEGIN //////////////////////////////////////////
const Vector &
Element::getResistingForceSensitivity(int gradIndex)
{
  if (index == -1) {
    this->Element::setRayleighDampingFactors(alphaM, betaK, betaK0, betaKc);   // Ladruno
  }

  Vector *theVector = ladrunoElePoolV(theVectors1[index], index, 1);   // Ladruno WP-192
  theVector->Zero();

  return *theVector;
}

const Matrix &
Element::getTangentStiffSensitivity(int gradIndex)
{
  if (index == -1) {
    this->Element::setRayleighDampingFactors(alphaM, betaK, betaK0, betaKc);   // Ladruno
  }

  static bool warningShown = false;
  if (!warningShown) {
    opserr << "Rayleigh damping with non-zero betaCurrentTangent is not implemented for DDM sensitivity analysis with this element" << endln;
    warningShown = true;
  }

  Matrix *theMatrix = ladrunoElePoolM(theMatrices[index], index);   // Ladruno WP-192
  theMatrix->Zero();

  return *theMatrix;
}

const Matrix &

Element::getInitialStiffSensitivity(int gradIndex)
{
  if (index == -1) {
    this->Element::setRayleighDampingFactors(alphaM, betaK, betaK0, betaKc);   // Ladruno
  }

  static bool warningShown = false;
  if (!warningShown) {
    opserr << "Rayleigh damping with non-zero betaInitialTangent is not implemented for DDM sensitivity analysis with this element" << endln;
    warningShown = true;
  }

  Matrix *theMatrix = ladrunoElePoolM(theMatrices[index], index);   // Ladruno WP-192
  theMatrix->Zero();

  return *theMatrix;
}

const Matrix &
Element::getCommittedStiffSensitivity(int gradIndex)
{
  if (index == -1) {
    this->Element::setRayleighDampingFactors(alphaM, betaK, betaK0, betaKc);   // Ladruno
  }

  static bool warningShown = false;
  if (!warningShown) {
    opserr << "Rayleigh damping with non-zero betaCommittedTangent is not implemented for DDM sensitivity analysis with this element" << endln;
    warningShown = true;
  }

  Matrix *theMatrix = ladrunoElePoolM(theMatrices[index], index);   // Ladruno WP-192
  theMatrix->Zero();

  return *theMatrix;
}

const Matrix &
Element::getMassSensitivity(int gradIndex)
{
  if (index == -1) {
    this->Element::setRayleighDampingFactors(alphaM, betaK, betaK0, betaKc);   // Ladruno
  }

  Matrix *theMatrix = ladrunoElePoolM(theMatrices[index], index);   // Ladruno WP-192
  theMatrix->Zero();

  return *theMatrix;
}

int
Element::commitSensitivity(int gradIndex, int numGrads)
{
	return -1;
}

int
Element::addInertiaLoadSensitivityToUnbalance(const Vector &accel, bool tag)
{
	return -1;
}



// AddingSensitivity:END ///////////////////////////////////////////


const Matrix &
Element::getDampSensitivity(int gradIndex) 
{
  if (index  == -1) {
    this->Element::setRayleighDampingFactors(alphaM, betaK, betaK0, betaKc);   // Ladruno
  }

  // now compute the damping matrix
  Matrix *theMatrix = ladrunoElePoolM(theMatrices[index], index);   // Ladruno WP-192 
  // Ladruno #1788: the sum is made in a matrix of its own. The sensitivities of this base class zero and return
  // *theMatrix, which lost the terms added before them: alphaM dM/dh, as soon as there was a stiffness term.
  Matrix sum(theMatrix->noRows(), theMatrix->noCols());
  if (alphaM != 0.0) {
    sum.addMatrix(0.0, this->getMassSensitivity(gradIndex), alphaM);
  }
  if (betaK != 0.0) {
    sum.addMatrix(1.0, this->getTangentStiffSensitivity(gradIndex), betaK);
  }
  if (betaK0 != 0.0) {
    sum.addMatrix(1.0, this->getInitialStiffSensitivity(gradIndex), betaK0);      
  }
  if (betaKc != 0.0) {
    sum.addMatrix(1.0, this->getCommittedStiffSensitivity(gradIndex), betaKc);
  }
  *theMatrix = sum;

  // return the computed matrix
  return *theMatrix;
}


int 
Element::addResistingForceToNodalReaction(int flag) 
{
  int result = 0;
  int numNodes = this->getNumExternalNodes();
  Node **theNodes = this->getNodePtrs();

  static Vector theVector(48);

  //
  // now determine the resisting force
  //

  const Vector *theResistingForce =0;
  if (flag == 0)
    theResistingForce = &(this->getResistingForce());
  else if (flag == 1) {
    theResistingForce = &(this->getResistingForceIncInertia());
  }
  else if (flag == 2)
    theResistingForce = &(this->getRayleighDampingForces());


  //
  // iterate over the elements nodes; determine nodes contribution & add it
  //

  int nodalDOFCount = 0;

  for (int i=0; i<numNodes; i++) {
    Node *theNode = theNodes[i];

    int numNodalDOF = theNode->getNumberDOF();
    theVector.resize(numNodalDOF);

    for (int j=0; j<numNodalDOF; j++) {
      (theVector)(j) = (*theResistingForce)(nodalDOFCount);
      nodalDOFCount++;
    }
    result +=theNode->addReactionForce(theVector, 1.0);
  }

  return result;
}

double Element::getCharacteristicLength(void)
{
  int numNodes = this->getNumExternalNodes();
  Node **theNodes = this->getNodePtrs();
  double cLength = 0.0;
  double minSize = 10e14; //Tesser

  for (int i=0; i<numNodes; i++) {
    Node *nodeI = theNodes[i];
    Vector iCoords = nodeI->getCrds();
    int iDOF = iCoords.Size(); // nodeI->getNumberDOF(); // bugfix: Massimo Petracca 03/25/2020
    for (int j=i+1; j<numNodes; j++) {
      Node *nodeJ = theNodes[j];
      Vector jCoords = nodeJ->getCrds();      
      int jDOF = jCoords.Size(); // nodeI->getNumberDOF(); // bugfix: Massimo Petracca 03/25/2020
      double ijLength = 0;
      for (int k=0; k<iDOF && k<jDOF; k++) {
	ijLength += (jCoords(k)-iCoords(k))*(jCoords(k)-iCoords(k)); //Tesser
      }	
      ijLength = sqrt(ijLength);
      if (ijLength > cLength)
	cLength = ijLength;
      if (ijLength < minSize) 
	minSize = ijLength;
    }
  }
  return minSize;
}

// Ladruno (ADR 20 §9): default = not implemented. Host elements that can be
// embedment targets (LadrunoBrick, BezierTet10) override this and fill N with
// their nodal shape-function weights at the natural coordinate xi. Returning -1
// here lets LadrunoEmbeddedRebar fall back to user-supplied -shape weights for
// hosts that do not implement it.
int
Element::getInterpolationWeights(const Vector &xi, Vector &N)
{
  return -1;
}

// Ladruno (ADR 23 §3, Phase 2 UR): default = not implemented. Host elements that
// can carry a ROTATION tie (LadrunoBrick, BezierTet10) override this and fill dNdx
// with their cartesian shape-function gradients dN_i/dx_j at the natural coordinate
// xi. Returning -1 lets LadrunoEmbeddedNode fall back to user-supplied -dNdx for
// hosts that do not implement it (the gradient analog of -shape).
int
Element::getInterpolationGradients(const Vector &xi, Matrix &dNdx)
{
  return -1;
}

// Ladruno (ADR 20 §10.6.1): default = "no opinion" (-1) so the per-element
// eigensolve in CriticalTimeStep governs this element. Elements whose explicit
// stability bound the per-element K v = λ M v pencil cannot express (e.g. the
// bipenalty coupling in LadrunoEmbeddedRebar) override this and return their
// self-computed critical step in seconds.
double
Element::getExplicitCriticalTimeStep(void)
{
  return -1.0;
}


int
Element::storePreviousK(int numK) {

  //
  // set up pointer to matrices and create matrices
  // copy old
  //

  if (numPreviousK < numK) {
    Matrix **theKMatrices = new Matrix *[numK];

    if (theKMatrices == 0) 
      return -1;
    
    int numEleDOF = this->getNumDOF();
    for (int i=0; i<numPreviousK; i++)
      theKMatrices[i] = previousK[i];

    for (int i=numPreviousK; i<numK; i++) {
      theKMatrices[i] = new Matrix(numEleDOF, numEleDOF);

      if (theKMatrices[i] == 0)
	return -1;
    }
    
    if (previousK != 0)
      delete [] previousK;
    previousK = theKMatrices;

    numPreviousK = numK;
  }

  // now copy the matrices
  for (int i=numPreviousK-1; i>0; i--)
    *(previousK[i]) = *(previousK[i-1]);

  *(previousK[0]) = this->getTangentStiff();
  
  return 0;
}

const Matrix *
Element::getPreviousK(int num) {
  if (num < numPreviousK)
    return previousK[num];
  else
    return 0;
}

int 
Element::displaySelf(Renderer &, int mode, float fact, const char **displayModes, int numModes)
{
  return 0;
}


const Matrix &
Element::getGeometricTangentStiff()
{
    if (index == -1) {
	this->Element::setRayleighDampingFactors(alphaM, betaK, betaK0, betaKc);   // Ladruno
    }
    
    Matrix *theMatrix = ladrunoElePoolM(theMatrices[index], index);   // Ladruno WP-192
    theMatrix->Zero();
    
    return *theMatrix;
}

void Element::activate()
{
    // opserr << "Activating element # " << this->getTag() << endln;
    is_this_element_active = true;
    this->onActivate();
}

void Element::deactivate()
{
    // opserr << "Deactivating element # " << this->getTag() << endln;
    is_this_element_active = false;
    this->onDeactivate();
}


void Element::onActivate()
{
    static bool report_once = true;
    if (report_once)
    {
        opserr << "onActivate not implemented for this element. classTag = " << this->getClassTag() << endln;
        report_once = false;
    }
}

void Element::onDeactivate()
{   static bool report_once = true;
    if (report_once)
    {
        opserr << "onDeactivate not implemented for this element. classTag = " << this->getClassTag() << endln;
        report_once = false;
    }
}    


bool  Element::isActive()
{
    // opserr << "Element::isActive() [tag = " << this->getTag() << "] = ";
    // if (is_this_element_active)
    // {
    //     opserr << "TRUE" << endln;
    // }
    // else
    // {
    //     opserr << "FALSE" << endln;
    // }
    return is_this_element_active;
}



Vector Element::getRayleighDampingFactors() const
{
   Vector out(4);
   out(0) = alphaM;
   out(1) = betaK;
   out(2) = betaK0;
   out(3) = betaKc;
   return out;
}


// Ladruno WP-192 -- see Element.h. Runs SERIALLY before a threaded tangent /
// residual loop, so the lazy `index == -1` allocation of the shared Rayleigh
// pool never happens inside the parallel region.
bool
Element::ladrunoPrepareThreadedForm(void)
{
  // Allocating the slot is pure bookkeeping, EXCEPT that the base
  // setRayleighDampingFactors also captures Kc = getTangentStiff() when
  // betaKc != 0 -- an evaluation whose timing the serial loop decides. Leave
  // that element to the serial path rather than move the capture.
  // Ladruno WP-1571: asked first, for a restore in place can leave a slot without Kc
  if (betaKc != 0.0 && Kc == 0)
    return false;
  if (index != -1)
    return true;
  this->Element::setRayleighDampingFactors(alphaM, betaK, betaK0, betaKc);
  return index != -1;
}
