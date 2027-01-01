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
// $Date: 2012-05-26 22:03:16 $
// $Source: /usr/local/cvs/OpenSees/SRC/material/nD/PlateRebarMaterial.cpp,v $

//
// Yuli Huang (yulihuang@gmail.com) & Xinzheng Lu (luxz@tsinghua.edu.cn)
//
// Generic Plate Rebar Material
//
/* Ref: Lu X, Lu XZ, Guan H, Ye LP, Collapse simulation of reinforced 
concrete high-rise building induced by extreme earthquakes, 
Earthquake Engineering & Structural Dynamics, 2013, 42(5): 705-723*/

#include <PlateRebarMaterial.h>
#include <Channel.h>
#include <FEM_ObjectBroker.h>
#include <MaterialResponse.h>   //Antonios Vytiniotis used for the recorder
#include <DummyStream.h>        // Ladruno (WP-142): silent probe in setResponse
#include <math.h>
#include <elementAPI.h>

//static vector and matrices
thread_local Vector  PlateRebarMaterial::stress(5) ;   // Ladruno WP-192
thread_local Matrix  PlateRebarMaterial::tangent(5,5) ;   // Ladruno WP-192

//null constructor
PlateRebarMaterial::PlateRebarMaterial( ) : 
NDMaterial(0, ND_TAG_PlateRebarMaterial ), 
theMat(nullptr), angle(0.0), c(0.0), s(0.0), strain(5) 
{ }

void* OPS_PlateRebarMaterial()
{
    int numdata = OPS_GetNumRemainingInputArgs();
    if (numdata < 3) {
	opserr << "WARNING insufficient arguments\n";
	opserr << "Want: nDMaterial PlateRebar tag? matTag? angle?" << endln;
	return 0;
    }

    int tag[2];
    numdata = 2;
    if (OPS_GetIntInput(&numdata,tag)<0) {
	opserr << "WARNING invalid nDMaterial PlateRebar tag or matTag" << endln;
	return 0;
    }

    UniaxialMaterial *theMaterial = OPS_getUniaxialMaterial(tag[1]);
    if (theMaterial == 0) {
	opserr << "WARNING uniaxialmaterial does not exist\n";
	opserr << "UniaxialMaterial: " << tag[1];
	opserr << "\nPlateRebar nDMaterial: " << tag[0] << endln;
	return 0;
    }

    double angle;
    numdata = 1;
    if (OPS_GetDoubleInput(&numdata,&angle)<0) {
	opserr << "WARNING invalid angle" << endln;
	return 0;
    }
      
    NDMaterial* mat = new PlateRebarMaterial( tag[0], *theMaterial, angle);

    if (mat == 0) {
	opserr << "WARNING: failed to create PlateRebar material\n";
	return 0;
    }

    return mat;
}


// Ladruno (WP-142): the ONE expression for the bar direction cosines, shared
// by the constructor and recvSelf so the two can never diverge again.
static void
plateRebarCosines(double ang, double &c, double &s)
{
  double rang = ang * 4.0 * asin(1.0)/360.0;
  c = cos(rang);
  s = sin(rang);
}

//full constructor
PlateRebarMaterial::PlateRebarMaterial(int tag,
                                       UniaxialMaterial &uniMat,
                                       double ang) :
NDMaterial( tag, ND_TAG_PlateRebarMaterial ),
strain(5),angle(ang)
{
  theMat = uniMat.getCopy() ;
  plateRebarCosines(ang, c, s);   // Ladruno (WP-142): same expression as before
}


//destructor
PlateRebarMaterial::~PlateRebarMaterial( ) 
{ 
  if (theMat != 0) delete theMat ;
} 


//make a clone of this material
NDMaterial*
PlateRebarMaterial::getCopy( ) 
{
  PlateRebarMaterial *clone ;   //new instance of this class

  clone = new PlateRebarMaterial( this->getTag(), 
                                  *theMat,
                                  angle ) ; //make the copy

  return clone ;
}


//make a clone of this material
NDMaterial* 
PlateRebarMaterial::getCopy( const char *type ) 
{
  if (strcmp(type,this->getType()) == 0)
    return this->getCopy( ) ;
  else
    return 0;
}


// Ladruno #1765: the direction factors of setTrialStrain, getStress and getTangent, with their two special angles
LadrunoPlateLayer::Inside
PlateRebarMaterial::ladrunoInside( )
{
  Inside in ;
  in.bar = theMat ;
  in.strain = &strain ;
  if (angle == 0)
    in.m[0] = 1.0 ;
  else if (angle == 90)
    in.m[1] = 1.0 ;
  else {
    in.m[0] = c * c ;
    in.m[1] = s * s ;
    in.m[2] = c * s ;
  }
  return in ;
}


//send back order of strain in vector form
int 
PlateRebarMaterial::getOrder( ) const
{
  return 5 ;
}


const char*
PlateRebarMaterial::getType( ) const 
{
  return "PlateFiber" ; 
}



//swap history variables
int 
PlateRebarMaterial::commitState( ) 
{
  return theMat->commitState( ) ;
}



//revert to last saved state
int 
PlateRebarMaterial::revertToLastCommit( )
{
  return theMat->revertToLastCommit( ) ;
}


//revert to start
int
PlateRebarMaterial::revertToStart( )
{
  strain.Zero();
  return theMat->revertToStart( ) ;
}


//mass per unit volume
double
PlateRebarMaterial::getRho( )
{
  return theMat->getRho( ) ;
}


//receive the strain
int 
PlateRebarMaterial::setTrialStrain( const Vector &strainFromElement )
{
  strain(0) = strainFromElement(0) ;
  strain(1) = strainFromElement(1) ;
  strain(2) = strainFromElement(2) ;
  strain(3) = strainFromElement(3) ;
  strain(4) = strainFromElement(4) ;

  if (angle == 0)
    return theMat->setTrialStrain(strain(0));
  else if (angle == 90)
    return theMat->setTrialStrain(strain(1));
  
  return theMat->setTrialStrain(   strain(0) * c * c
				   + strain(1) * s * s
				   + strain(2) * c * s,
				   0) ;
}


//send back the strain
const Vector& 
PlateRebarMaterial::getStrain( )
{
  return strain ;
}


//send back the stress 
const Vector&  
PlateRebarMaterial::getStress( )
{
  double sig = theMat->getStress();

  stress.Zero();
  if (angle == 0) 
    stress(0) = sig; 
  else if (angle == 90)
    stress(1)= sig;
  else {
    stress(0) = sig * c * c;
    stress(1) = sig * s * s;
    stress(2) = sig * c * s;
  }

  return stress ;
}


//send back the tangent 
const Matrix&  
PlateRebarMaterial::getTangent( )
{
  double tan = theMat->getTangent( ) ;

  tangent.Zero();
  if (angle == 0) 
    tangent(0,0) = tan;
  else if (angle == 90)
    tangent(1,1) = tan;
  else {
    tangent(0,0) = tan * c * c * c * c ;
    tangent(0,1) = tan * c * c * s * s ;
    tangent(0,2) = tan * c * c * c * s ;
    tangent(1,0) = tangent(0,1) ;
    tangent(1,1) = tan * s * s * s * s ;
    tangent(1,2) = tan * c * s * s * s ;
    tangent(2,0) = tangent(0,2) ;
    tangent(2,1) = tangent(1,2) ;
    tangent(2,2) = tangent(0,1) ;
  }

  return tangent ;
}

const Matrix&  
PlateRebarMaterial::getInitialTangent
( )
{
  double tan = theMat->getInitialTangent( ) ;
  tangent.Zero();
  if (angle == 0) 
    tangent(0,0) = tan;
  else if (angle == 90)
    tangent(1,1) = tan;
  else {
    tangent(0,0) = tan * c * c * c * c ;
    tangent(0,1) = tan * c * c * s * s ;
    tangent(0,2) = tan * c * c * c * s ;
    tangent(1,0) = tangent(0,1) ;
    tangent(1,1) = tan * s * s * s * s ;
    tangent(1,2) = tan * c * s * s * s ;
    tangent(2,0) = tangent(0,2) ;
    tangent(2,1) = tangent(1,2) ;
    tangent(2,2) = tangent(0,1) ;
  }

  return tangent ;
}


//print out data
void  
PlateRebarMaterial::Print( OPS_Stream &s, int flag )
{
    if (flag == OPS_PRINT_PRINTMODEL_MATERIAL) {
        s << "PlateRebar Material tag: " << this->getTag() << endln;
        s << "angle: " << angle << endln;
        s << "using uniaxial material: " << endln;
        theMat->Print(s, flag);
    }
    
    if (flag == OPS_PRINT_PRINTMODEL_JSON) {
        s << "\t\t\t{";
        s << "\"name\": \"" << this->getTag() << "\", ";
        s << "\"type\": \"PlateRebarMaterial\", ";
        s << "\"angle\": " << angle << ", ";
        s << "\"material\": \"" << theMat->getTag() << "\"}";
    }
}


int 
PlateRebarMaterial::sendSelf(int commitTag, Channel &theChannel) 
{
  int res = 0;

  int dataTag = this->getDbTag();

  int matDbTag;
  
  static thread_local ID idData(3);   // Ladruno WP-192
  idData(0) = dataTag;
  idData(1) = theMat->getClassTag();
  matDbTag = theMat->getDbTag();
  if (matDbTag == 0) {
    matDbTag = theChannel.getDbTag();
    theMat->setDbTag(matDbTag);
  }
  idData(2) = matDbTag;

  res = theChannel.sendID(dataTag, commitTag, idData);
  if (res < 0) {
    opserr << "PlateRebarMaterial::sendSelf() - failed to send ID" << endln;
    return res;
  }

  static thread_local Vector vecData(1);   // Ladruno WP-192
  vecData(0) = angle;

  res = theChannel.sendVector(dataTag, commitTag, vecData);
  if (res < 0) {
    opserr << "PlateRebarMaterial::sendSelf() - failed to send Vector" << endln;
    return res;
  }

  // now send the materials data
  res += theMat->sendSelf(commitTag, theChannel);
  if (res < 0) 
    opserr << "PlateRebarMaterial::sendSelf() - failed to send material" << endln;

  return res;
}

int 
PlateRebarMaterial::recvSelf(int commitTag, Channel &theChannel, FEM_ObjectBroker &theBroker)
{
  int res = 0;

  int dataTag = this->getDbTag();

  // recv an id containing the tag and associated materials class and db tags
  static thread_local ID idData(3);   // Ladruno WP-192
  res = theChannel.recvID(dataTag, commitTag, idData);
  if (res < 0) {
    opserr << "PlateRebarMaterial::sendSelf() - failed to receive ID" << endln;
    return res;
  }

  this->setTag(idData(0));
  int matClassTag = idData(1);
  if (theMat == nullptr || theMat->getClassTag() != matClassTag) {
    if (theMat != 0) delete theMat;
    theMat = theBroker.getNewUniaxialMaterial(matClassTag);
    if (theMat == 0) {
      opserr << "PlateRebarMaterial::recvSelf() - failed to get a material of type: " << matClassTag << endln;
      return -1;
    }
  }
  theMat->setDbTag(idData(2));

  static thread_local Vector vecData(1);   // Ladruno WP-192
  res = theChannel.recvVector(dataTag, commitTag, vecData);
  if (res < 0) {
    opserr << "PlateRebarMaterial::sendSelf() - failed to receive Vector" << endln;
    return res;
  }
  angle = vecData(0);
  // Ladruno (WP-142): upstream bug -- recvSelf used angle * 0.0174532925, the
  // ctor uses angle * 4.0 * asin(1.0)/360.0; a received copy (MP/SP, database
  // restore) differed ~1e-9 relative off-axis. Now both use plateRebarCosines.
  plateRebarCosines(angle, c, s);

  // now receive the materials data
  res = theMat->recvSelf(commitTag, theChannel, theBroker);
  if (res < 0) 
    opserr << "PlateRebarMaterial::sendSelf() - failed to receive material1" << endln;
  
  return res;
}

int PlateRebarMaterial::setParameter(const char** argv, int argc, Parameter& param)
{
    return theMat->setParameter(argv, argc, param);
}

// Ladruno (WP-142): response forwarding to the wrapped uniaxial (theMat).
// Without it the bar's own state (plastic strain, back stress, damage,
// buckling state, ...) is unreachable inside a LayeredShell section.
//  * "material <args...>" -> theMat->setResponse(<args...>), so keys that
//    collide with the NDMaterial base ("stress", "strain", "tangent") can
//    reach the bar: "... fiber k material stress" is the scalar bar stress.
//  * a key the NDMaterial base answers keeps its 5-component plate response.
//  * any other key is forwarded unchanged.
// The Response is built by THIS copy's theMat, so it binds to this layer's
// own uniaxial (LayeredShell and every Gauss point hold separate copies).
// Recorder metadata: the base is probed on a silent stream (it writes an
// NdMaterialOutput tag even when it returns null), and a forwarded request
// is wrapped in ONE NdMaterialOutput block enclosing the bar's own block.
// The wrapper is load-bearing: MPCO needs a material node per fiber even
// when the bar emits no tags for a key (LadrunoUniaxialJ2 plasticStrain).
Response*
PlateRebarMaterial::setResponse(const char **argv, int argc, OPS_Stream &output)
{
  if (argc < 1 || argv == 0)
    return 0;

  const char **fwdArgv = argv;
  int fwdArgc = argc;
  if (strcmp(argv[0], "material") == 0) {
    if (argc < 2 || theMat == 0)
      return 0;
    fwdArgv = argv + 1;
    fwdArgc = argc - 1;
  }
  else {
    DummyStream probe;
    Response *theResponse = NDMaterial::setResponse(argv, argc, probe);
    if (theResponse != 0) {
      delete theResponse;
      return NDMaterial::setResponse(argv, argc, output);
    }
    if (theMat == 0)
      return 0;
  }

  output.tag("NdMaterialOutput");
  output.attr("matType", this->getClassType());
  output.attr("matTag", this->getTag());
  Response *theResponse = theMat->setResponse(fwdArgv, fwdArgc, output);
  output.endTag(); // NdMaterialOutput
  return theResponse;
}
 
