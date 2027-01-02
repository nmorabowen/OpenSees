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
                                                                        
// $Revision: 1.14 $
// $Date: 2010-02-04 01:17:46 $
// $Source: /usr/local/cvs/OpenSees/SRC/element/zeroLength/ZeroLength.h,v $
                                                                        
                                                                        
#ifndef ZeroLength_h
#define ZeroLength_h

// File: ~/element/zeroLength/ZeroLength.h
// 
// Written: GLF
// Created: 12/99
// Revision: A
//
// Description: This file contains the class definition for ZeroLength.
// A ZeroLength element is defined by two nodes with the same coordinate.
// One or more material objects may be associated with the nodes to
// provide a force displacement relationship.
// ZeroLength element will work with 1d, 2d, or 3d material models.
//
// What: "@(#) ZeroLength.h, revA"

#include <Element.h>
#include <Matrix.h>
#include <Damping.h>

// Tolerance for zero length of element
#define	LENTOL 1.0e-6

class Node;
class Channel;
class UniaxialMaterial;
class Response;

class ZeroLength : public Element
{
  public:
    
  // Constructor for a single 1d material model
  ZeroLength(int tag, 			      
	     int dimension,
	     int Nd1, int Nd2, 
	     const Vector& x,
	     const Vector& yprime,
	     UniaxialMaterial& theMaterial,
	     int direction,
	     int doRayleighDamping = 0);

  // Constructor for a single 1d material model
  ZeroLength(int tag, 			      
	     int dimension,
	     int Nd1, int Nd2, 
	     const Vector& x,
	     const Vector& yprime,
	     UniaxialMaterial& theMaterial,
	     UniaxialMaterial& theDampingMaterial,
	     int direction);
  
  // Constructor for a multiple 1d material models
  ZeroLength(int tag, 			      
	     int dimension,
	     int Nd1, int Nd2, 
	     const Vector& x,
	     const Vector& yprime,
	     int n1dMat,
	     UniaxialMaterial** theMaterial,  
	     const ID& direction,
	     int doRaylieghDamping = 0,
	     Damping *theDamping = 0);

  // Constructor for a multiple 1d material models
  ZeroLength(int tag, 			      
	     int dimension,
	     int Nd1, int Nd2, 
	     const Vector& x,
	     const Vector& yprime,
	     int n1dMat,
	     UniaxialMaterial** theMaterial,  
	     UniaxialMaterial** theDampMaterial,  
	     const ID& direction,
	     int doRaylieghDamping = 0);

    ZeroLength();    
    ~ZeroLength();

    const char *getClassType(void) const {return "ZeroLength";};

    // public methods to obtain information about dof & connectivity    
    int getNumExternalNodes(void) const;
    const ID &getExternalNodes(void);
    Node **getNodePtrs(void);

    int getNumDOF(void);	
    void setDomain(Domain *theDomain);
    int setDamping(Domain *theDomain, Damping *theDamping);

    // public methods to set the state of the element    
    int commitState(void);
    int revertToLastCommit(void);        
    int revertToStart(void);        
    int update(void);

    // public methods to obtain stiffness, mass, damping and residual information    
    const Matrix &getTangentStiff(void);
    const Matrix &getInitialStiff(void);
    const Matrix &getDamp(void);
    const Matrix &getMass(void);

    void zeroLoad(void);	
    int addLoad(ElementalLoad *theLoad, double loadFactor);
    int addInertiaLoadToUnbalance(const Vector &accel);    

    const Vector &getResistingForce(void);
    const Vector &getDampingForce(void);
    const Vector &getResistingForceIncInertia(void);            

    // public methods for element output
    int sendSelf(int commitTag, Channel &theChannel);
    int recvSelf(int commitTag, Channel &theChannel, FEM_ObjectBroker &theBroker);
    int displaySelf(Renderer &, int mode, float fact, const char **displayModes=0, int numModes=0);

    // Ladruno WP-195: WP-192 threaded element loops opt-in (see the .cpp).
    bool ladrunoThreadSafeUpdate(void) const;
    bool ladrunoThreadSafeForm(void) const;
    void Print(OPS_Stream &s, int flag =0);    

    Response *setResponse(const char **argv, int argc, OPS_Stream &s);
    int getResponse(int responseID, Information &eleInformation);

    int setParameter(const char **argv, int argc, Parameter &param);
    
// AddingSensitivity:BEGIN //////////////////////////////////////////
    const Vector &getResistingForceSensitivity(int gradIndex);
    int commitSensitivity(int gradIndex, int numGrads);
    const Matrix & getTangentStiffSensitivity(int gradIndex);
    const Matrix & getInitialStiffSensitivity(int gradIndex);
  //const Matrix & getCommittedStiffSensitivity(int gradIndex);  
    const Matrix & getDampSensitivity(int gradIndex);   // Ladruno #1788
// AddingSensitivity:END ///////////////////////////////////////////

    void updateDir (const Vector& x, const Vector& y);

    void onActivate();
    void onDeactivate();


  protected:
    
  private:
  // Type of dimension of element NxDy has dimension x=1,2,3 and
  // y=2,4,6,12 degrees-of-freedom for the element
  enum Etype { D1N2, D2N4, D2N6, D3N6, D3N12 };
  Etype elemType;

    // private methods
    void   setUp ( int Nd1, int Nd2, const Vector& x, const Vector& y);
    void   checkDirection (  ID& dir ) const;
    
    void   setTran1d ( Etype e, int n );
    // Ladruno (ADR-96): passenger-DOF scatter, see numDOFPassenger below
    const Matrix &scatterPassenger(const Matrix &core);
    const Vector &scatterPassenger(const Vector &core);
    void ladrunoDisable(void);   // Ladruno (ADR-96)
    double computeCurrentStrain1d ( int mat, const Vector& diff ) const;    

    // private attributes - a copy for each object of the class
    ID  connectedExternalNodes;         // contains the tags of the end nodes
    int dimension;                      // = 1, 2, or 3 dimensions
    int numDOF;	                        // number of dof for ZeroLength
    // Ladruno (ADR-96): passenger DOFs. In 3-D, when the two nodes' ndf differ
    // or are not one of the vanilla (3,3)/(6,6) pairs and both are >= 3, the
    // element keeps its 6-slot translational core (numDOF = 6, D3N6) and
    // scatters it into an element of dofNd1 + dofNd2 slots. Each node's first
    // three DOFs are the translations; the rest (a u-p pressure, rotations)
    // are never read or written. 0 == not in passenger mode (vanilla path).
    int     numDOFPassenger;
    int     passengerOffset2;        // = dofNd1: where node 2's translations land
    Matrix *passengerMatrix;         // scatter targets, sized in setDomain
    Vector *passengerVector;
    // Ladruno (ADR-96): a REFUSED element (vanilla's "differing dof at ends",
    // or a rotational -dir in passenger mode) used to return from setDomain()
    // half-initialised -- t1d NULL -- and the post-add update() then
    // dereferenced it (access violation on every such deck). Now it is left
    // INERT: zero t1d, update() a no-op, every accessor a zero of the default
    // 2-slot size. The warning is unchanged.
    bool ladrunoDisabled;
    Matrix transformation;		// transformation matrix for orientation
    int useRayleighDamping;
	
    Node *theNodes[2];

    Matrix *theMatrix; 	    	// pointer to objects matrix (a class Matrix)
    Vector *theVector;      	// pointer to objects vector (a class Vector)

    // Storage for uniaxial material models
    int numMaterials1d;			   // number of 1d materials
    UniaxialMaterial **theMaterial1d;      // array of pointers to 1d materials
    ID               *dir1d;     	   // array of directions 0-5 for 1d materials
    Matrix           *t1d; 	   // hold the transformation matrix

    // vector pointers to initial disp and vel if present
    Vector *d0;
    Vector *v0;

    Matrix &ladrunoM(void) const;   // Ladruno WP-195: this thread's numDOF-sized pool
    Vector &ladrunoV(void) const;   // Ladruno WP-195
    // static data - single copy for all objects of the class	
    static thread_local Matrix ZeroLengthM2;   // class wide matrix for 2*2
    static thread_local Matrix ZeroLengthM4;   // class wide matrix for 4*4
    static thread_local Matrix ZeroLengthM6;   // class wide matrix for 6*6
    static thread_local Matrix ZeroLengthM12;  // class wide matrix for 12*12
    static thread_local Vector ZeroLengthV2;   // class wide Vector for size 2
    static thread_local Vector ZeroLengthV4;   // class wide Vector for size 4
    static thread_local Vector ZeroLengthV6;   // class wide Vector for size 6
    static thread_local Vector ZeroLengthV12;  // class wide Vector for size 12

    int mInitialize;  // tag to fix bug in recvSelf/setDomain when using database command

    Damping *theDamping;
    Vector *fd;
};

#endif




