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
                                                                        
                                                                        
// Written: J. Abell
// Created: March 2018
// Modified: 

// Description: This file contains the implementation for the LysmerTriangle class.

#include "LysmerTriangle.h"
#include <Information.h>
#include <Parameter.h>
#include <ElementResponse.h>
#include <ID.h> 
#include <Domain.h>
#include <Node.h>
#include <Channel.h>
#include <FEM_ObjectBroker.h>
#include <Renderer.h>
#include <G3Globals.h>
#include <ErrorHandler.h>
#include <NDMaterial.h>
#include <ElementalLoad.h>
#include <OPS_Globals.h>          // Ladruno #1646: ops_InitialStateAnalysis

#include <math.h>
#include <stdlib.h>
#include <stdio.h>

#include <LadrunoEnergyChannels.h>   // Ladruno (ADR-69): incident-injection leak publisher

double LysmerTriangle :: oneOverRoot3 = 1.0/sqrt(3.0);
double LysmerTriangle :: GsPts[1][1];
Matrix LysmerTriangle :: tangentStiffness(SL_NUM_DOF, SL_NUM_DOF);
Matrix LysmerTriangle :: tangentDamping(SL_NUM_DOF, SL_NUM_DOF);

#include <elementAPI.h>
static int num_LysmerTriangle = 0;

void *
OPS_LysmerTriangle(void)
{
  if (num_LysmerTriangle == 0) {
    num_LysmerTriangle++;
    opserr<<"LysmerTriangle element - Written: J. A. Abell (UANDES). www.joseabell.com\n";
  }

  // Pointer to a uniaxial material that will be returned
  Element *theElement = 0;

  if (OPS_GetNumRemainingInputArgs() < 7) {
    opserr << "Want: element LysmerTriangle eleTag?  iNode? jNode? kNode? rho Vp Vs? <length> <stage> \n";
    return 0;
  }
    
  int    iData[4];
  double dData[3];
  double eleLength = 0;
  int stage = 0;

  int numData = 4;
  if (OPS_GetIntInput(&numData, iData) != 0) {
    opserr << "WARNING invalid integer data: element LysmerTriangleElement" << endln;
    return 0;
  }

  numData = 3;
  if (OPS_GetDoubleInput(&numData, dData) != 0) {
    opserr << "WARNING invalid data: element LysmerTriangle " << iData[0] << endln;
    return 0; 
  }

  int num_args_remaining = OPS_GetNumRemainingInputArgs();

  // Its optional (but desirable) to input the element-length....
  if (num_args_remaining > 0)
  {
    numData = 1;
    OPS_GetDoubleInput(&numData, &eleLength);
  }

// Its optional to set the element stage... will be set to 0 (damping mode) by default
  if (num_args_remaining > 1)   // Ladruno #1646: was > 0, which read a stage after the length alone
  {
    numData = 1;
    if (OPS_GetIntInput(&numData, &stage) != 0 || stage < 0 || stage > 3) {   // Ladruno #1646
      opserr << "WARNING element LysmerTriangle " << iData[0] << ": the stage must be 0, 1, 2 or 3" << endln;
      return 0;
    }
  }

  // Ladruno #1646: values no soil has, most often Vp and Vs in the wrong order. They were taken without a word.
  // At Vp = Vs sqrt(4/3) the E modulus is zero, below it the spring of stages 1 and 2 pushes the wrong way.
  if (dData[0] <= 0.0 || dData[2] <= 0.0 || 3.0*dData[1]*dData[1] <= 4.0*dData[2]*dData[2] || eleLength < 0.0)
    opserr << "WARNING element LysmerTriangle " << iData[0] << ": the order is rho Vp Vs <length> <stage>, and rho = "
           << dData[0] << ", Vp = " << dData[1] << ", Vs = " << dData[2] << ", length = " << eleLength
           << " are not those of a soil (needed: rho > 0, Vs > 0, Vp > 1.155 Vs, length >= 0)" << endln;

  // Parsing was successful, allocate the material
  theElement = new LysmerTriangle(iData[0], iData[1], iData[2], iData[3], dData[0], dData[1], dData[2], eleLength, stage );

  if (theElement == 0) {
    opserr << "WARNING could not create element of type LysmerTriangleElement\n";
    return 0;
  }

  return theElement;
}

// constructors:
LysmerTriangle::LysmerTriangle(int tag, int Nd1, int Nd2, int Nd3, double rho_, double Vp_, double Vs_, double eleLength, int stage)
 :Element(tag,ELE_TAG_LysmerTriangle),     
   myExternalNodes(SL_NUM_NODE),
   internalForces(SL_NUM_DOF),
   springForces(SL_NUM_DOF),
   rho(rho_), Vp(Vp_), Vs(Vs_), element_length(eleLength),
   g1(SL_NUM_NDF), 
   g2(SL_NUM_NDF),
   myNhat(SL_NUM_NDF), 
   myThat(SL_NUM_NDF), 
   myShat(SL_NUM_NDF), 
   myNI(SL_NUM_NODE),
   dcrd1(SL_NUM_NDF),
   dcrd2(SL_NUM_NDF),
   dcrd3(SL_NUM_NDF),
   gnd_velocity(3),
   stage(stage)
{
    myExternalNodes(0) = Nd1;
    myExternalNodes(1) = Nd2;
    myExternalNodes(2) = Nd3;

	MyTag = tag;

	GsPts[0][0] = 0.5;

	mLoadFactor = 1.0;

  // Ladruno (ADR-69): leak-publisher state
  lkPrevRate = 0.0;
  lkLastTime = 0.0;
  lkSeeded = false;
  A = 0.0;                                       // Ladruno #1646
  wrongNodes = false;                            // Ladruno #1646
  theNodes[0] = theNodes[1] = theNodes[2] = 0;   // Ladruno #1646

  // if(stage != 0)
  // {
  //   opserr << "LysmerTriangle::LysmerTriangle - element at tag # " << this->getTag() << " starting at stage = " << stage << " also L = " << element_length <<  endln;
  // }
}

LysmerTriangle::LysmerTriangle()
  :Element(0,ELE_TAG_LysmerTriangle),     
   	myExternalNodes(SL_NUM_NODE),
   	internalForces(SL_NUM_DOF),
    springForces(SL_NUM_DOF),
    rho(0), Vp(0), Vs(0), element_length(0),
    g1(SL_NUM_NDF), 
    g2(SL_NUM_NDF),
    myNhat(SL_NUM_NDF), 
    myThat(SL_NUM_NDF), 
    myShat(SL_NUM_NDF), 
    myNI(SL_NUM_NODE),
   	dcrd1(SL_NUM_NDF),
   	dcrd2(SL_NUM_NDF),
   	dcrd3(SL_NUM_NDF),
    gnd_velocity(3),
    stage(0)
{
  // Ladruno (ADR-69): leak-publisher state
  lkPrevRate = 0.0;
  lkLastTime = 0.0;
  lkSeeded = false;
  A = 0.0;                                       // Ladruno #1646
  wrongNodes = false;                            // Ladruno #1646
  theNodes[0] = theNodes[1] = theNodes[2] = 0;   // Ladruno #1646
}

//  destructor:
LysmerTriangle::~LysmerTriangle()
{
}

int
LysmerTriangle::getNumExternalNodes(void) const
{
    return SL_NUM_NODE;
}

const ID &
LysmerTriangle::getExternalNodes(void) 
{
    return myExternalNodes;
}

Node **
LysmerTriangle::getNodePtrs(void)
{
    return theNodes;                        
}

int
LysmerTriangle::getNumDOF(void) 
{
    return SL_NUM_DOF;
}

void
LysmerTriangle::setDomain(Domain *theDomain)
{
    theNodes[0] = theDomain->getNode(myExternalNodes(0));
    theNodes[1] = theDomain->getNode(myExternalNodes(1));
    theNodes[2] = theDomain->getNode(myExternalNodes(2));

    for (int i = 0; i < 3; i++) {
    	if (theNodes[i] == 0)
        	return;  // don't go any further - otherwise segmentation fault
    }

    // Ladruno #1646: the nine forces go to x, y and z of three nodes. On nodes with a pressure or with
    // rotations they went to other DOF, and under the Transformation handler nothing said so. update()
    // fails then, so no analysis runs with such an element.
    wrongNodes = false;
    for (int i = 0; i < SL_NUM_NODE; i++)
      if (theNodes[i]->getNumberDOF() != SL_NUM_NDF) {
        opserr << "WARNING LysmerTriangle " << this->getTag() << ": node " << myExternalNodes(i) << " has "
               << theNodes[i]->getNumberDOF() << " DOF, the element needs 3, so no analysis will run. Give the "
               << "element nodes of its own with 3 DOF at the same places and tie them: equalDOF "
               << myExternalNodes(i) << " $newNode 1 2 3" << endln;
        wrongNodes = true;
      }
    if (wrongNodes) {
      this->DomainComponent::setDomain(theDomain);   // FE_Element ends the process for an element without a domain
      return;
    }

    dcrd1 = theNodes[0]->getCrds();
    dcrd2 = theNodes[1]->getCrds();
    dcrd3 = theNodes[2]->getCrds();

    // call the base class method
    this->DomainComponent::setDomain(theDomain);

    // Ladruno (ADR-69): declare the injection channel so the -v2 recorder
    // emits an E_inject column whenever Lysmer boundaries are present (even
    // if no velocity load ever arrives), and (re)sync the leak clock.
    Ladruno::EnergyChannelRegistry::instance().declare(
        Ladruno::EnergyChannelRegistry::ABSORB_LEAK);
    lkLastTime = theDomain->getCurrentTime();
    lkSeeded = false;

    UpdateBase(GsPts[0][0], GsPts[0][0]);

    // Ladruno #1646
    if (A <= 1.0e-12 * (g1.Norm() + g2.Norm()) * (g1.Norm() + g2.Norm()))
      opserr << "WARNING LysmerTriangle " << this->getTag() << ": the nodes " << myExternalNodes(0) << ", "
             << myExternalNodes(1) << " and " << myExternalNodes(2)
             << " lie on one line, so the element has no area and absorbs nothing" << endln;
}

int
LysmerTriangle::commitState()
{
	 int retVal = 0;

    // call element commitState to do any base class stuff
    if ((retVal = this->Element::commitState()) != 0) {
    	opserr << "LysmerTriangle::commitState () - failed in base class";
    }

    // Ladruno (ADR-69): publish the incident-injection "leak". The velocity
    // loader's force on the soil, C*v_gnd, is an element load: getResistingForce()
    // returns it as R_inj = -C*v_gnd (Ladruno #1646; the sign was + before), so the
    // EnergyBalanceRecorder's raw IE integral holds int R_inj^T v dt. Publish exactly
    // that quantity so the -v2 recorder can rebucket: IE_display = IE_raw - L,
    // E_inject = -L. The dashpot's own C*v is in getResistingForceIncInertia()
    // alone, so the recorder books it once, as v'C v in DW. Once per commit
    // (implicit iterations never reach here), trapezoidal in domain time,
    // rectangle on the first commit; dt<=0 commits (held-load augmentation
    // sweeps, time resets) publish nothing but resync the clock.
    {
        Domain *dom = this->getDomain();
        if (dom != 0) {
            double rate = 0.0;
            if (gnd_velocity.pNorm(0) > 0.0) {
                const Matrix &C = this->getDamp();   // zero at stage 1
                static Vector vg(SL_NUM_DOF);
                static Vector Rinj(SL_NUM_DOF);
                for (int nd = 0; nd < SL_NUM_NODE; ++nd)
                    for (int j = 0; j < SL_NUM_NDF; ++j)
                        vg(nd * SL_NUM_NDF + j) = gnd_velocity(j);
                Rinj.addMatrixVector(0.0, C, vg, -1.0);   // Ladruno #1646
                int cnt = 0;
                for (int nd = 0; nd < SL_NUM_NODE; ++nd) {
                    const Vector &v = theNodes[nd]->getVel();
                    for (int j = 0; j < SL_NUM_NDF && j < v.Size(); ++j)
                        rate += Rinj(cnt + j) * v(j);
                    cnt += SL_NUM_NDF;
                }
            }
            const double tNow = dom->getCurrentTime();
            const double dt = tNow - lkLastTime;
            if (dt > 0.0) {
                const double dE = lkSeeded
                    ? 0.5 * (lkPrevRate + rate) * dt
                    : rate * dt;                     // first commit: rectangle
                Ladruno::EnergyChannelRegistry::instance().addEnergy(
                    Ladruno::EnergyChannelRegistry::ABSORB_LEAK, dE);
                lkSeeded = true;
            }
            lkPrevRate = rate;
            lkLastTime = tNow;
        }
    }

    return 0;
}

int
LysmerTriangle::revertToLastCommit()
{
	return 0;
}

int
LysmerTriangle::revertToStart()
{
	// Ladruno #1646: the force held at stage 3 came from the run that is undone. 'InitialStateAnalysis off'
	// comes here too, with the flag still set: there the soil keeps its stress, so the force stays as well.
	if (!ops_InitialStateAnalysis)
	  springForces.Zero();
	return 0;
}

int
LysmerTriangle::update(void)
{
	return wrongNodes ? -1 : 0;   // Ladruno #1646: see setDomain
}

int
LysmerTriangle::UpdateBase(double Xi, double Eta)
// this function calculates g1, g2, NI, and nHat for given Xi and Eta
{
    g1 = (dcrd2 - dcrd1);
    g2 = (dcrd3 - dcrd1);

  	// shape functions at the centroid (Ladruno #1646: were 0.5, which sums to 1.5)
  	myNI(0) = 1.0/3.0;
  	myNI(1) = 1.0/3.0;
  	myNI(2) = 1.0/3.0;


	  // normal vector to primary surface as cross product of g1 and g2
    myNhat(0) = g1(1)*g2(2) - g1(2)*g2(1);
    myNhat(1) = g1(2)*g2(0) - g1(0)*g2(2);
    myNhat(2) = g1(0)*g2(1) - g1(1)*g2(0);

    A = myNhat.Norm()/2;

    myNhat.Normalize();


    // tangent vector 1 is g1
    myThat(0) = g1(0);
    myThat(1) = g1(1);
    myThat(2) = g1(2);

    myThat.Normalize();


  // tangent vector 2 is N x T
    myShat(0) = myNhat(1)*g1(2) - myNhat(2)*g1(1);
    myShat(1) = myNhat(2)*g1(0) - myNhat(0)*g1(2);
    myShat(2) = myNhat(0)*g1(1) - myNhat(1)*g1(0);

    myShat.Normalize();

    return 0;
}

// Ladruno #1646: adds one coefficient per unit area, ct in the plane of the facet and cn along
// its normal, as three equal 3x3 blocks on the diagonal:
//     (A/3) [ ct (I - n n') + cn n n' ]
// A uniform motion v then meets A ct v in the plane and A cn v along the normal, for any
// orientation. Before, T' B T was formed with the 9x3 Bmat where a 3x9 one is needed: node 1 got the x
// row, node 2 the y row and node 3 the z row, and the shares summed to 2.25.
void
LysmerTriangle::addFacet(Matrix &K, double ct, double cn) const
{
    for (int i = 0; i < SL_NUM_NDF; ++i)
      for (int j = 0; j < SL_NUM_NDF; ++j)
      {
        const double nn = myNhat(i)*myNhat(j);
        const double k = A/3.0*(ct*((i == j ? 1.0 : 0.0) - nn) + cn*nn);
        for (int node = 0; node < SL_NUM_NODE; ++node)
          K(node*SL_NUM_NDF + i, node*SL_NUM_NDF + j) += k;
      }
}

const Matrix &
LysmerTriangle::getTangentStiff(void)
{
    tangentStiffness.Zero();
    // = 0 (pure damping) 
    // = 1 (pure stiffness) 
    // = 2 (damping and stiffness) 
    // = 3 (damping but preserve elastic forces from springs after gravity analysis)
    if (stage == 1 || stage == 2)  
    {
      double L = 0; // Actual length used
      if (element_length != 0)
        L = element_length;
      else
      {
        // Compute an equivalent length based as average side length
        double a = (dcrd1 - dcrd2).Norm();
        double b = (dcrd2 - dcrd3).Norm();
        double c = (dcrd1 - dcrd3).Norm();
        L = (a+b+c)/3;
      }
      double G = rho*Vs*Vs;
      double M = rho*Vp*Vp;
      double E = G*(3*M-4*G)/(M-G);

      // The spring acts along the normal only
      addFacet(tangentStiffness, 0.0, E/L);   // Ladruno #1646
    }

    return tangentStiffness;
}

const Matrix &
LysmerTriangle::getInitialStiff(void)
{
    return getTangentStiff();
}
   
const Matrix &
LysmerTriangle::getDamp(void)
{

    // = 0 (pure damping) 
    // = 1 (pure stiffness) 
    // = 2 (damping and stiffness) 
    // = 3 (damping but preserve elastic forces from springs after gravity analysis)
    tangentDamping.Zero();
    if (stage != 1)
      addFacet(tangentDamping, rho*Vs, rho*Vp);   // Ladruno #1646

    return tangentDamping;
} 


void 
LysmerTriangle::zeroLoad(void)
{
  gnd_velocity.Zero();
  return;
}

int 
LysmerTriangle::addLoad(ElementalLoad *theLoad, double loadFactor)
{
	int type;
  const Vector &data = theLoad->getData(type, loadFactor);

  if (type == LOAD_TAG_LysmerVelocityLoader) {
    gnd_velocity += data;
    return 0;
  } else {
    opserr << "LysmerTriangle::addLoad() - ele with tag: " << this->getTag() << " does not accept load type: " << type << endln;
    return -1;
  }

  return -1;
}

int 
LysmerTriangle::addInertiaLoadToUnbalance(const Vector &accel)
{
	return 0;
}

// Ladruno #1646: the force of the spring at the displacement u of the nodes (stages 1 and 2)
void
LysmerTriangle::springForce(Vector &R, bool committed)
{
  static Vector displacements(SL_NUM_DOF);

  int count = 0;
  for (int node = 0; node < SL_NUM_NODE; ++node)
  {
    const Vector &d = committed ? theNodes[node]->getDisp() : theNodes[node]->getTrialDisp();
    for (int i = 0; i < SL_NUM_NDF; ++i)
      displacements(count++) = d(i);
  }

  R.addMatrixVector(0.0, this->getTangentStiff(), displacements, 1.0);
}

// Ladruno #1646: rewritten. The element is a dashpot C between the soil and a far end that moves with the
// velocity v_gnd of the LysmerVelocityLoader, beside the spring of stages 1 and 2. As resisting forces:
//
//   getResistingForce()           K u (stages 1, 2) or the held force (stage 3)  - C v_gnd
//   getResistingForceIncInertia() the same + C v
//
// so the soil receives C (v_gnd - v). The input is an element load and sits in getResistingForce() as the
// loads of every other element do; C v is a damping force and uses the TRIAL velocity, as Element does:
// CentralDifference passes its history through it. Both functions compute from the state and change
// nothing, so a recorder may call them at any time.
const Vector &
LysmerTriangle::getResistingForce()
{
  // = 0 (pure damping) 
  // = 1 (pure stiffness) 
  // = 2 (damping and stiffness) 
  // = 3 (damping but preserve elastic forces from springs after gravity analysis)
  internalForces.Zero();

  if (stage == 1 || stage == 2)
    this->springForce(internalForces, false);
  else if (stage == 3)
    internalForces = springForces;

  if (stage != 1 && gnd_velocity.pNorm(0) > 0.0)
  {
    static Vector vg(SL_NUM_DOF);
    for (int i = 0; i < SL_NUM_DOF; ++i)
      vg(i) = gnd_velocity(i % SL_NUM_NDF);
    internalForces.addMatrixVector(1.0, this->getDamp(), vg, -1.0);
  }

  return internalForces;
}

const Vector &
LysmerTriangle::getResistingForceIncInertia()
{
  this->getResistingForce();

  if (stage != 1)
  {
    static Vector velocities(SL_NUM_DOF);

    int count = 0;
    for (int node = 0; node < SL_NUM_NODE; ++node)
    {
      const Vector &v = theNodes[node]->getTrialVel();
      for (int i = 0; i < SL_NUM_NDF; ++i)
        velocities(count++) = v(i);
    }

    internalForces.addMatrixVector(1.0, this->getDamp(), velocities, 1.0);
  }

  return internalForces;
}

// Ladruno #1646: all data in one Vector. A file database keeps one Vector per size under one tag, so the
// three Vectors of size 9 sent before overwrote each other and a restore read the spring forces as rho, Vs
// and Vp. The geometry comes from the nodes in setDomain().
int
LysmerTriangle::sendSelf(int commitTag, Channel &theChannel)
{
  int dataTag = this->getDbTag();

  static Vector data(7 + SL_NUM_DOF + SL_NUM_NDF);
  data(0) = this->getTag();
  data(1) = rho;
  data(2) = Vs;
  data(3) = Vp;
  data(4) = mLoadFactor;
  data(5) = element_length;
  data(6) = stage;
  for (int i = 0; i < SL_NUM_DOF; ++i)
    data(7 + i) = springForces(i);
  for (int i = 0; i < SL_NUM_NDF; ++i)
    data(7 + SL_NUM_DOF + i) = gnd_velocity(i);

  if (theChannel.sendVector(dataTag, commitTag, data) < 0) {
    opserr <<"WARNING LysmerTriangle::sendSelf() - " << this->getTag() << " failed to send data\n";
    return -1;
  }

  // LysmerTriangle then sends the tags of its three nodes
  if (theChannel.sendID(dataTag, commitTag, myExternalNodes) < 0) {
    opserr <<"WARNING LysmerTriangle::sendSelf() - " << this->getTag() << " failed to send myExternalNodes\n";
    return -2;
  }

  return 0;
}

int
LysmerTriangle::recvSelf(int commitTag, Channel &theChannel, FEM_ObjectBroker &theBroker)
{
  int dataTag = this->getDbTag();

  static Vector data(7 + SL_NUM_DOF + SL_NUM_NDF);   // Ladruno #1646: see sendSelf
  if (theChannel.recvVector(dataTag, commitTag, data) < 0) {
    opserr <<"WARNING LysmerTriangle::recvSelf() - failed to receive Vector\n";
    return -1;
  }

  MyTag = (int)data(0);
  this->setTag(MyTag);
  rho = data(1);
  Vs = data(2);
  Vp = data(3);
  mLoadFactor = data(4);
  element_length = data(5);
  stage = (int)data(6);
  for (int i = 0; i < SL_NUM_DOF; ++i)
    springForces(i) = data(7 + i);
  for (int i = 0; i < SL_NUM_NDF; ++i)
    gnd_velocity(i) = data(7 + SL_NUM_DOF + i);

  // LysmerTriangle now receives the tags of its three external nodes
  if (theChannel.recvID(dataTag, commitTag, myExternalNodes) < 0) {
    opserr <<"WARNING LysmerTriangle::recvSelf() - " << this->getTag() << " failed to receive ID\n";
    return -2;
  }

  return 0;
}

int
LysmerTriangle::displaySelf(Renderer &theViewer, int displayMode, float fact, const char **modes, int numMode)
{
  return 0;
}

void
LysmerTriangle::Print(OPS_Stream &s, int flag)
{
    opserr << "LysmerTriangle, element id:  " << this->getTag() << endln;
    opserr << "   Connected external nodes:  " ; 
    for (int i = 0; i<SL_NUM_NODE; i++) {
      opserr << myExternalNodes(i)<< " ";
    }
    opserr << endln ; 
    opserr << "   A:  " << A << endln ; 

    opserr << "   g1  : " <<  g1 << endln;
    opserr << "   g2  : " <<  g2 << endln;
    opserr << "   myNhat  : " <<  myNhat << endln;
    opserr << "   myThat  : " <<  myThat << endln;
    opserr << "   myShat  : " <<  myShat << endln;
    opserr << "   myNI  : " <<  myNI << endln;
    opserr << "   dcrd1  : " <<  dcrd1 << endln;
    opserr << "   dcrd2  : " <<  dcrd2 << endln;
    opserr << "   dcrd3  : " <<  dcrd3 << endln;
    opserr << "   gnd_velocity  : " <<  gnd_velocity << endln;

    return;
}

Response*
LysmerTriangle::setResponse(const char **argv, int argc, OPS_Stream &output)
{
  return Element::setResponse(argv, argc, output);
}

int 
LysmerTriangle::getResponse(int responseID, Information &eleInfo)
{
  return Element::getResponse(responseID, eleInfo);
}



int
LysmerTriangle::setParameter(const char **argv, int argc, Parameter &param)
{
  if (argc < 1)
    return -1;

  int res = -1;

  if (strcmp(argv[0],"stage") == 0) {
    param.setValue(stage);
    return param.addObject(1, this);
  } else if (strcmp(argv[0],"rho") == 0) {
    param.setValue(rho);
    return param.addObject(2, this);
  } else if (strcmp(argv[0],"Vp") == 0) {
    param.setValue(Vp);
    return param.addObject(3, this);
  } else if (strcmp(argv[0],"Vs") == 0) {
    param.setValue(Vs);
    return param.addObject(4, this);
  }

  return res;
}
    
int
LysmerTriangle::updateParameter(int parameterID, Information &info)
{
  switch(parameterID) {
  case 1:
  {
    // Ladruno #1646: stage 3 holds the force the spring has at the switch; the other stages hold none
    const int newStage = (int) info.theDouble;
    if (newStage < 0 || newStage > 3) {
      opserr << "WARNING LysmerTriangle " << this->getTag() << ": the stage must be 0, 1, 2 or 3, not "
             << newStage << "; it stays " << stage << endln;
      return -1;
    }
    if (newStage != 3)
      springForces.Zero();
    else if ((stage == 1 || stage == 2) && theNodes[0] != 0)
      this->springForce(springForces, true);
    stage = newStage;
    return 0;
  }
  case 2:
    rho = info.theDouble;
    return 0;
  case 3:
    Vp = info.theDouble;
    return 0;
  case 4:
    Vs = info.theDouble;
    return 0;
  default:
    return -1;
  }
}
