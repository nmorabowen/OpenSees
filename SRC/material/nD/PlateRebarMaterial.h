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
                                                                        
// $Revision: 1.0 $
// $Date: 2012-05-23 21:11:45 $
// $Source: /usr/local/cvs/OpenSees/SRC/material/nD/PlateRebarMaterial.h,v $

// Yuli Huang (yulihuang@gmail.com) & Xinzheng Lu (luxz@tsinghua.edu.cn)
//
// Generic Plate Rebar Material
//
/* Ref: Lu X, Lu XZ, Guan H, Ye LP, Collapse simulation of reinforced 
concrete high-rise building induced by extreme earthquakes, 
Earthquake Engineering & Structural Dynamics, 2013, 42(5): 705-723*/

#include <stdio.h> 
#include <stdlib.h> 
#include <math.h> 

#include <Vector.h>
#include <Matrix.h>
#include <ID.h> 
#include <UniaxialMaterial.h>
#include <NDMaterial.h>
#include <LadrunoPlateLayer.h>   // Ladruno #1765



class PlateRebarMaterial: public NDMaterial, public LadrunoPlateLayer{   // Ladruno #1765
  public : 
    PlateRebarMaterial( ) ;
    PlateRebarMaterial( int tag,
                        UniaxialMaterial &uniMat,
                        double ang ) ;

    virtual ~PlateRebarMaterial( ) ;

    //make a clone of this material
    NDMaterial *getCopy( ) ;
    // Ladruno WP-192: threaded element loops opt-in (delegates to the wrapped uniaxial material).
    bool ladrunoThreadSafeUpdate(void) const { return theMat != 0 && theMat->ladrunoThreadSafeUpdate(); }
    bool ladrunoThreadSafeForm(void) const { return theMat != 0 && theMat->ladrunoThreadSafeForm(); }
    bool ladrunoResponseStored(void) const { return theMat != 0 && theMat->ladrunoResponseStored(); }   // Ladruno WP-308
    NDMaterial *getCopy( const char *type ) ;
    Inside ladrunoInside(void) ;   // Ladruno #1765

    //send back order of strain in vector form
    int getOrder( ) const ;

    //send back order of strain in vector form
    const char *getType( ) const ;

    //swap history variables
    int commitState( ) ; 

    //revert to last saved state
    int revertToLastCommit( ) ;

    //revert to start
    int revertToStart( ) ;

    //get the strain 
    int setTrialStrain( const Vector &strainFromElement ) ;

    //send back the strain
    const Vector& getStrain( ) ;

    //send back the stress 
    const Vector& getStress( ) ;

    //send back the tangent 
    const Matrix& getTangent( ) ;

    const Matrix& getInitialTangent( ) ;  // AV Not Sure if it works

    //density
    double getRho( ) ;

    //print out data
    void Print( OPS_Stream &s, int flag ) ;

    int sendSelf(int commitTag, Channel &theChannel);
    int recvSelf(int commitTag, Channel &theChannel, FEM_ObjectBroker &theBroker);

    int setParameter(const char** argv, int argc, Parameter& param);

    // Ladruno (WP-142): forward recorder queries to the wrapped uniaxial.
    // "material <args...>" always reaches the bar; any key the NDMaterial
    // base does not answer is forwarded unchanged. Base keys are untouched.
    Response *setResponse(const char **argv, int argc, OPS_Stream &output);

private :
    UniaxialMaterial *theMat ;
    double angle, c, s;

    Vector strain ;
    static thread_local Vector stress ;   // Ladruno WP-192
    static thread_local Matrix tangent ;   // Ladruno WP-192

} ;





