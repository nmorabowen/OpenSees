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
                                                                        
// $Revision: 1.3 $
// $Date: 2003-02-14 23:01:25 $
// $Source: /usr/local/cvs/OpenSees/SRC/material/nD/PlaneStressMaterial.cpp,v $

//
// Ed "C++" Love
//
// Generic Plane Stress Material
//


#include <PlaneStressMaterial.h>
#include <Channel.h>
#include <FEM_ObjectBroker.h>
#include <elementAPI.h>
#include <LadrunoStressFreeStrain.h>   // Ladruno WP-1741

//static vector and matrices
thread_local Vector  PlaneStressMaterial::stress(3) ;   // Ladruno WP-192
thread_local Matrix  PlaneStressMaterial::tangent(3,3) ;   // Ladruno WP-192

//      0  1  2  3  4  5
// ND: 11 22 33 12 23 31
// PS: 11 22 12 33 23 31

//null constructor
PlaneStressMaterial::PlaneStressMaterial( ) : 
NDMaterial(0, ND_TAG_PlaneStressMaterial ), 
Tstrain22(0.0), Tgamma02(0.0), Tgamma12(0.0),
Cstrain22(0.0), Cgamma02(0.0), Cgamma12(0.0),
theMaterial(nullptr),
strain(3) 
{ }

void* OPS_PlaneStress()
{
    int numdata = OPS_GetNumRemainingInputArgs();
    if (numdata < 2) {
	opserr << "WARNING insufficient arguments\n";
	opserr << "Want: nDMaterial PlaneStress tag? matTag?" << endln;
	return 0;
    }

    int tag[2];
    numdata = 2;
    if (OPS_GetIntInput(&numdata,tag)<0) {
	opserr << "WARNING invalid nDMaterial PlaneStress tags" << endln;
	return 0;
    }

    NDMaterial *threeDMaterial = OPS_getNDMaterial(tag[1]);
    if (threeDMaterial == 0) {
	opserr << "WARNING nD material does not exist\n";
	opserr << "nD material: " << tag[1];
	opserr << "\nPlaneStress nDMaterial: " << tag[0] << endln;
	return 0;
    }
      
    NDMaterial* mat = new PlaneStressMaterial( tag[0], *threeDMaterial );

    if (mat == 0) {
	opserr << "WARNING: failed to create PlaneStress material\n";
	return 0;
    }

    return mat;
}

//full constructor
PlaneStressMaterial::PlaneStressMaterial(    
				   int tag, 
                                   NDMaterial &the3DMaterial ) :
NDMaterial( tag, ND_TAG_PlaneStressMaterial ),
strain(3)
{
  theMaterial = the3DMaterial.getCopy("ThreeDimensional") ;

  Tstrain22 = 0.0 ;
  Tgamma02 = 0.0 ;
  Tgamma12 = 0.0 ;
  Cstrain22 = 0.0 ;
  Cgamma02 = 0.0 ;
  Cgamma12 = 0.0 ;
}



//destructor
PlaneStressMaterial::~PlaneStressMaterial( ) 
{ 
  delete theMaterial ;
} 



//make a clone of this material
NDMaterial*
PlaneStressMaterial::getCopy( ) 
{
  PlaneStressMaterial *clone ;   //new instance of this class

  clone = new PlaneStressMaterial( this->getTag(), 
                                   *theMaterial ) ; //make the copy

  clone->Tstrain22 = this->Tstrain22 ;
  clone->Tgamma02  = this->Tgamma02 ;
  clone->Tgamma12  = this->Tgamma12 ;
  clone->Cstrain22 = this->Cstrain22 ;
  clone->Cgamma02  = this->Cgamma02 ;
  clone->Cgamma12  = this->Cgamma12 ;

  return clone ;
}


//make a clone of this material
NDMaterial* 
PlaneStressMaterial::getCopy( const char *type ) 
{
  return this->getCopy( ) ;
}


//send back order of strain in vector form
int 
PlaneStressMaterial::getOrder( ) const
{
  return 3 ;
}


const char*
PlaneStressMaterial::getType( ) const 
{
  return "PlaneStress" ; 
}



//swap history variables
int 
PlaneStressMaterial::commitState( ) 
{
  Cstrain22 = Tstrain22;
  Cgamma02 = Tgamma02;
  Cgamma12 = Tgamma12;
  if (leftOpen != 0.0) {   // Ladruno WP-1741
    LadrunoStressFreeStrain::warnLeftOpen(LadrunoStressFreeStrain::PLANE_STRESS, this->getTag(), leftOpen, Tstrain22);
  }

  return theMaterial->commitState( ) ;
}



//revert to last saved state
int 
PlaneStressMaterial::revertToLastCommit( )
{
  Tstrain22 = Cstrain22;
  Tgamma02 = Cgamma02;
  Tgamma12 = Cgamma12;
  leftOpen = 0.0;   // Ladruno WP-1741

  return theMaterial->revertToLastCommit( )  ;
}


//revert to start
int
PlaneStressMaterial::revertToStart( )
{
  this->Tstrain22 = 0.0 ;
  this->Tgamma12  = 0.0 ;
  this->Tgamma02  = 0.0 ;
  this->Cstrain22 = 0.0 ;
  this->Cgamma12  = 0.0 ;
  this->Cgamma02  = 0.0 ;
  leftOpen = 0.0;   // Ladruno WP-1741
  
  strain.Zero();

  return theMaterial->revertToStart( ) ;
}


//mass per unit volume
double
PlaneStressMaterial::getRho( )
{
  return theMaterial->getRho( ) ;
}


//receive the strain
int 
PlaneStressMaterial::setTrialStrain( const Vector &strainFromElement )
{
  static const double tolerance = 1.0e-08 ;

  this->strain(0) = strainFromElement(0) ;
  this->strain(1) = strainFromElement(1) ;
  this->strain(2) = strainFromElement(2) ;

  double norm ;
  static thread_local Vector condensedStress(3);   // Ladruno WP-192
  static thread_local Vector strainIncrement(3);   // Ladruno WP-192
  static thread_local Vector threeDstrain(6);   // Ladruno WP-192
  static thread_local Matrix dd22(3,3);   // Ladruno WP-192

  int count = 0;
  const int maxCount = 20;
  double norm0;
  bool searched = false, missed = false;   // Ladruno WP-1741
  leftOpen = 0.0;

  // Ladruno WP-1741: a strain across that the law refused is not where the next trial starts
  const double start22 = this->Tstrain22, start12 = this->Tgamma12, start02 = this->Tgamma02;
  auto refuse = [&]() -> int {
    if (!missed) {                       // else there is an answer, and the 3D law stands at it
      this->Tstrain22 = start22;
      this->Tgamma12 = start12;
      this->Tgamma02 = start02;
    }
    LadrunoOutputGuard guard;
    opserr << "PlaneStressMaterial::setTrialStrain() - setTrialStrain in material failed with strain " << threeDstrain;
    return -1;
  };

  // Ladruno WP-1741 (#1644): where the loop below does not close, once more from the last commit, with the search of
  // LadrunoStressFreeStrain.h for the normal strain alone. True: that is the whole answer, since the shear strains across of
  // the last commit leave no shear stress across
  auto elastic = [this]() -> double { return LadrunoStressFreeStrain::elasticTangent(*theMaterial, 2)(2,2); };
  auto search = [&]() -> bool {
    threeDstrain(0) = this->strain(0);
    threeDstrain(1) = this->strain(1);
    threeDstrain(3) = this->strain(2);
    threeDstrain(4) = this->Cgamma12;
    threeDstrain(5) = this->Cgamma02;
    auto law = [this, &missed](double strain22, double &stress22) -> int {
      threeDstrain(2) = strain22;
      if (LadrunoStressFreeStrain::refuses(theMaterial->setTrialStrain(threeDstrain), missed))
        return -1;
      stress22 = theMaterial->getStress()(2);
      return 0;
    };
    auto tangent22 = [this]() -> double { return theMaterial->getTangent()(2,2); };
    double strain22 = this->Cstrain22, left = 0.0;
    const int result = LadrunoStressFreeStrain::solve(law, tangent22, elastic, strain22, left);
    if (result < 0)
      return false;
    const Vector &found = theMaterial->getStress();
    const double little = LadrunoStressFreeStrain::tolOpen*fabs(elastic());
    if (!(fabs(left) <= little && fabs(found(4)) + fabs(found(5)) <= little))      // open, or not a number
      return false;
    this->Tstrain22 = strain22;
    this->Tgamma12 = this->Cgamma12;
    this->Tgamma02 = this->Cgamma02;
    return true;
  };

  //newton loop to solve for out-of-plane strains
  do {

    //set three dimensional strain
    threeDstrain(0) = this->strain(0) ;
    threeDstrain(1) = this->strain(1) ;
    threeDstrain(2) = this->Tstrain22 ;
    threeDstrain(3) = this->strain(2) ; 
    threeDstrain(4) = this->Tgamma12 ;
    threeDstrain(5) = this->Tgamma02 ;

    if (LadrunoStressFreeStrain::refuses(theMaterial->setTrialStrain( threeDstrain ), missed)) {
      norm = 1.0;   // Ladruno WP-1741: no stress at these strains across, so the search below decides
      break;
    }

    //three dimensional stress
    const Vector &threeDstress = theMaterial->getStress();

    //three dimensional tangent 
    const Matrix &threeDtangent = theMaterial->getTangent();

    //NDmaterial strain order          = 11, 22, 33, 12, 23, 31 
    //PlaneStressMaterial strain order = 11, 22, 12, 33, 23, 31 

    condensedStress(0) = threeDstress(2);
    condensedStress(1) = threeDstress(4);
    condensedStress(2) = threeDstress(5);

    dd22(0,0) = threeDtangent(2,2);
    dd22(1,0) = threeDtangent(4,2);
    dd22(2,0) = threeDtangent(5,2);

    dd22(0,1) = threeDtangent(2,4);
    dd22(1,1) = threeDtangent(4,4);
    dd22(2,1) = threeDtangent(5,4);

    dd22(0,2) = threeDtangent(2,5);
    dd22(1,2) = threeDtangent(4,5);
    dd22(2,2) = threeDtangent(5,5);

    //set norm
    norm = condensedStress.Norm();
    if (count == 0)
      norm0 = norm;

    //condensation 
    // Ladruno WP-1741: a singular dd22 would leave the stress itself in strainIncrement
    if (dd22.Solve(condensedStress, strainIncrement) != 0)
      strainIncrement.addVector(0.0, condensedStress, 1.0/elastic());

    // Ladruno WP-1741 (#1741): the last correction decides too, not the stress alone. A layer that carries nothing has a
    // stress below 1e-8 at any strain, and sooner in kN-mm than in N-mm. That correction is not added: the stress belongs
    // to these strains, and a restored model asks for it again. A NaN ends the loop, as before.
    if (norm == norm) {
      if (LadrunoStressFreeStrain::closed(norm, strainIncrement.Norm(), 1.0e-09, elastic)) {
        norm = 0.0;
        break;
      }
      norm = 1.0;
    }

    //update out of plane strains
    this->Tstrain22 -= strainIncrement(0);
    this->Tgamma12  -= strainIncrement(1);
    this->Tgamma02  -= strainIncrement(2);
    if (count == 6 && norm > tolerance) {
      if (search())
        return missed ? refuse() : 0;
      searched = true;
    }

  } while (count++ < maxCount && norm > tolerance);

  // Ladruno WP-1741: still open, or it ran away, to a NaN or to strains at which round-off makes the stress across zero.
  // Then from the last commit again, with the search for all three strains across
  const double reach = LadrunoStressFreeStrain::reach;
  if (!(norm <= tolerance && fabs(this->Tstrain22 - this->Cstrain22) <= reach && fabs(this->Tgamma12 - this->Cgamma12) <= reach
        && fabs(this->Tgamma02 - this->Cgamma02) <= reach)) {
    if (!searched && search())
      return missed ? refuse() : 0;
    static const int across[3] = {2, 4, 5};
    auto law = [this, &missed](const double z[3], double s[3]) -> int {
      for (int i = 0; i < 3; i++)
        threeDstrain(across[i]) = z[i];
      if (LadrunoStressFreeStrain::refuses(theMaterial->setTrialStrain(threeDstrain), missed))
        return -1;
      const Vector &threeDstress = theMaterial->getStress();
      for (int i = 0; i < 3; i++)
        s[i] = threeDstress(across[i]);
      return 0;
    };
    auto part = [](const Matrix &threeDtangent, double D[3][3]) {
      for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
          D[i][j] = threeDtangent(across[i], across[j]);
    };
    auto tangent = [&](double D[3][3]) { part(theMaterial->getTangent(), D); };
    auto initial = [&](double D[3][3]) { part(LadrunoStressFreeStrain::elasticTangent(*theMaterial, 2), D); };
    double z[3] = {this->Cstrain22, this->Cgamma12, this->Cgamma02}, left = 0.0;
    const int result = LadrunoStressFreeStrain::solve3(law, tangent, initial, fmax(1.0e-02, strain.Norm()), z, left);
    if (result < 0)
      return refuse();
    this->Tstrain22 = z[0];
    this->Tgamma12 = z[1];
    this->Tgamma02 = z[2];
    if (result == LadrunoStressFreeStrain::LEFT_OPEN && left > LadrunoStressFreeStrain::tolOpen*fabs(elastic()))
      leftOpen = left;
  }

  return missed ? refuse() : 0;   // Ladruno WP-1741
}


//send back the strain
const Vector& 
PlaneStressMaterial::getStrain( )
{
  return strain;
}


//send back the stress 
const Vector&  
PlaneStressMaterial::getStress( )
{
  //three dimensional stress
  const Vector &threeDstress = theMaterial->getStress();
  
  stress(0) = threeDstress(0);
  stress(1) = threeDstress(1);
  stress(2) = threeDstress(3);

  return stress;
}

const Vector& 
PlaneStressMaterial::getStressSensitivity(int gradIndex,
					  bool conditional)
{
  const Vector &threeDstress = theMaterial->getStressSensitivity(gradIndex, conditional);

  stress(0) = threeDstress(0);
  stress(1) = threeDstress(1);
  stress(2) = threeDstress(3);

  const Matrix &threeDtangent = theMaterial->getTangent();

  static thread_local Matrix dd12(3,3);   // Ladruno WP-192
  dd12(0,0) = threeDtangent(0,2);
  dd12(1,0) = threeDtangent(1,2);
  dd12(2,0) = threeDtangent(3,2);

  dd12(0,1) = threeDtangent(0,4);
  dd12(1,1) = threeDtangent(1,4);
  dd12(2,1) = threeDtangent(3,4);

  dd12(0,2) = threeDtangent(0,5);
  dd12(1,2) = threeDtangent(1,5);
  dd12(2,2) = threeDtangent(3,5);


  static thread_local Matrix dd22(3,3);   // Ladruno WP-192
  dd22(0,0) = threeDtangent(2,2);
  dd22(1,0) = threeDtangent(4,2);
  dd22(2,0) = threeDtangent(5,2);
  
  dd22(0,1) = threeDtangent(2,4);
  dd22(1,1) = threeDtangent(4,4);
  dd22(2,1) = threeDtangent(5,4);
  
  dd22(0,2) = threeDtangent(2,5);
  dd22(1,2) = threeDtangent(4,5);
  dd22(2,2) = threeDtangent(5,5);

  
  static thread_local Vector sigma2(3);   // Ladruno WP-192
  sigma2(0) = threeDstress(2);
  sigma2(1) = threeDstress(4);
  sigma2(2) = threeDstress(5);

  static thread_local Vector dd22sigma2(3);   // Ladruno WP-192
  dd22.Solve(sigma2,dd22sigma2);

  stress.addMatrixVector(1.0, dd12, dd22sigma2, -1.0);

  return stress;
}

//send back the tangent 
const Matrix&  
PlaneStressMaterial::getTangent( )
{
  const Matrix &threeDtangent = theMaterial->getTangent();

  static thread_local Matrix dd11(3,3);   // Ladruno WP-192
  dd11(0,0) = threeDtangent(0,0);
  dd11(1,0) = threeDtangent(1,0);
  dd11(2,0) = threeDtangent(3,0);

  dd11(0,1) = threeDtangent(0,1);
  dd11(1,1) = threeDtangent(1,1);
  dd11(2,1) = threeDtangent(3,1);

  dd11(0,2) = threeDtangent(0,3);
  dd11(1,2) = threeDtangent(1,3);
  dd11(2,2) = threeDtangent(3,3);


  static thread_local Matrix dd12(3,3);   // Ladruno WP-192
  dd12(0,0) = threeDtangent(0,2);
  dd12(1,0) = threeDtangent(1,2);
  dd12(2,0) = threeDtangent(3,2);

  dd12(0,1) = threeDtangent(0,4);
  dd12(1,1) = threeDtangent(1,4);
  dd12(2,1) = threeDtangent(3,4);

  dd12(0,2) = threeDtangent(0,5);
  dd12(1,2) = threeDtangent(1,5);
  dd12(2,2) = threeDtangent(3,5);

  static thread_local Matrix dd21(3,3);   // Ladruno WP-192
  dd21(0,0) = threeDtangent(2,0);
  dd21(1,0) = threeDtangent(4,0);
  dd21(2,0) = threeDtangent(5,0);

  dd21(0,1) = threeDtangent(2,1);
  dd21(1,1) = threeDtangent(4,1);
  dd21(2,1) = threeDtangent(5,1);

  dd21(0,2) = threeDtangent(2,3);
  dd21(1,2) = threeDtangent(4,3);
  dd21(2,2) = threeDtangent(5,3);


  static thread_local Matrix dd22(3,3);   // Ladruno WP-192
  dd22(0,0) = threeDtangent(2,2);
  dd22(1,0) = threeDtangent(4,2);
  dd22(2,0) = threeDtangent(5,2);

  dd22(0,1) = threeDtangent(2,4);
  dd22(1,1) = threeDtangent(4,4);
  dd22(2,1) = threeDtangent(5,4);

  dd22(0,2) = threeDtangent(2,5);
  dd22(1,2) = threeDtangent(4,5);
  dd22(2,2) = threeDtangent(5,5);


  //int Solve(const Vector &V, Vector &res) const;
  //int Solve(const Matrix &M, Matrix &res) const;
  //condensation 
  static thread_local Matrix dd22invdd21(3,3);   // Ladruno WP-192
  dd22.Solve(dd21, dd22invdd21);

  //this->tangent   = dd11 ; 
  //this->tangent  -= ( dd12*dd22invdd21 ) ;
  dd11.addMatrixProduct(1.0, dd12, dd22invdd21, -1.0);
  tangent = dd11;

  return tangent;
}



const Matrix&  
PlaneStressMaterial::getInitialTangent( )
{
  const Matrix &threeDtangent = theMaterial->getInitialTangent();

  static thread_local Matrix dd11(3,3);   // Ladruno WP-192
  dd11(0,0) = threeDtangent(0,0);
  dd11(1,0) = threeDtangent(1,0);
  dd11(2,0) = threeDtangent(3,0);

  dd11(0,1) = threeDtangent(0,1);
  dd11(1,1) = threeDtangent(1,1);
  dd11(2,1) = threeDtangent(3,1);

  dd11(0,2) = threeDtangent(0,3);
  dd11(1,2) = threeDtangent(1,3);
  dd11(2,2) = threeDtangent(3,3);


  static thread_local Matrix dd12(3,3);   // Ladruno WP-192
  dd12(0,0) = threeDtangent(0,2);
  dd12(1,0) = threeDtangent(1,2);
  dd12(2,0) = threeDtangent(3,2);

  dd12(0,1) = threeDtangent(0,4);
  dd12(1,1) = threeDtangent(1,4);
  dd12(2,1) = threeDtangent(3,4);

  dd12(0,2) = threeDtangent(0,5);
  dd12(1,2) = threeDtangent(1,5);
  dd12(2,2) = threeDtangent(3,5);

  static thread_local Matrix dd21(3,3);   // Ladruno WP-192
  dd21(0,0) = threeDtangent(2,0);
  dd21(1,0) = threeDtangent(4,0);
  dd21(2,0) = threeDtangent(5,0);

  dd21(0,1) = threeDtangent(2,1);
  dd21(1,1) = threeDtangent(4,1);
  dd21(2,1) = threeDtangent(5,1);

  dd21(0,2) = threeDtangent(2,3);
  dd21(1,2) = threeDtangent(4,3);
  dd21(2,2) = threeDtangent(5,3);


  static thread_local Matrix dd22(3,3);   // Ladruno WP-192
  dd22(0,0) = threeDtangent(2,2);
  dd22(1,0) = threeDtangent(4,2);
  dd22(2,0) = threeDtangent(5,2);

  dd22(0,1) = threeDtangent(2,4);
  dd22(1,1) = threeDtangent(4,4);
  dd22(2,1) = threeDtangent(5,4);

  dd22(0,2) = threeDtangent(2,5);
  dd22(1,2) = threeDtangent(4,5);
  dd22(2,2) = threeDtangent(5,5);


  //int Solve(const Vector &V, Vector &res) const;
  //int Solve(const Matrix &M, Matrix &res) const;
  //condensation 
  static thread_local Matrix dd22invdd21(3,3);   // Ladruno WP-192
  dd22.Solve(dd21, dd22invdd21);

  //this->tangent   = dd11 ; 
  //this->tangent  -= ( dd12*dd22invdd21 ) ;
  dd11.addMatrixProduct(1.0, dd12, dd22invdd21, -1.0);
  tangent = dd11;

  return tangent;
}


//print out data
void  
PlaneStressMaterial::Print( OPS_Stream &s, int flag )
{
  s << "General Plane Stress Material \n" ;
  s << " Tag: " << this->getTag() << "\n" ; 
  s << "using the 3D material : \n" ;

  theMaterial->Print( s, flag ) ;

  return ;
}


int 
PlaneStressMaterial::sendSelf(int commitTag, Channel &theChannel) 
{
  int res = 0;

  // put tag and associated materials class and database tags into an id and send it
  static thread_local ID idData(3);   // Ladruno WP-192
  idData(0) = this->getTag();
  idData(1) = theMaterial->getClassTag();
  int matDbTag = theMaterial->getDbTag();
  if (matDbTag == 0) {
    matDbTag = theChannel.getDbTag();
    theMaterial->setDbTag(matDbTag);
  }
  idData(2) = matDbTag;

  res = theChannel.sendID(this->getDbTag(), commitTag, idData);
  if (res < 0) {
    opserr << "PlaneStressMaterial::sendSelf() - failed to send id data\n";
    return res;
  }

  // put the strains in a vector and send it
  static thread_local Vector vecData(9);   // Ladruno WP-192
  vecData(0) = Tstrain22;
  vecData(1) = Tgamma02;
  vecData(2) = Tgamma12;
  vecData(3) = Cstrain22;
  vecData(4) = Cgamma02;
  vecData(5) = Cgamma12;
  vecData(6) = strain(0);
  vecData(7) = strain(1);
  vecData(8) = strain(2);

  res = theChannel.sendVector(this->getDbTag(), commitTag, vecData);
  if (res < 0) {
    opserr << "PlaneStressMaterial::sendSelf() - failed to send vector data\n";
    return res;
  }

  // now send the materials data
  res = theMaterial->sendSelf(commitTag, theChannel);
  if (res < 0) 
    opserr << "PlaneStressMaterial::sendSelf() - failed to send vector material\n";

  return res;
}

int 
PlaneStressMaterial::recvSelf(int commitTag, Channel &theChannel, FEM_ObjectBroker &theBroker)
{
  int res = 0;

  // recv an id containing the tag and associated materials class and db tags
  static thread_local ID idData(3);   // Ladruno WP-192
  res = theChannel.recvID(this->getDbTag(), commitTag, idData);
  if (res < 0) {
    opserr << "PlaneStressMaterial::recvSelf() - failed to recv id data\n";
    return res;
  }

  this->setTag(idData(0));
  int matClassTag = idData(1);
  
  // if the associated material has not yet been created or is of the wrong type
  // create a new material for recvSelf later
  if (theMaterial == 0 || theMaterial->getClassTag() != matClassTag) {
    if (theMaterial != 0)
      delete theMaterial;
    theMaterial = theBroker.getNewNDMaterial(matClassTag);
    if (theMaterial == 0) {
      opserr << "PlaneStressMaterial::recvSelf() - failed to get a material of type: " << matClassTag << endln;
      return -1;
    }
  }
  theMaterial->setDbTag(idData(2));

  // recv a vector containing strains and set the strains
  static thread_local Vector vecData(9);   // Ladruno WP-192
  res = theChannel.recvVector(this->getDbTag(), commitTag, vecData);
  if (res < 0) {
    opserr << "PlaneStressMaterial::recvSelf() - failed to recv vector data\n";
    return res;
  }
  leftOpen = 0.0;   // Ladruno WP-1741
  Tstrain22 = vecData(0);
  Tgamma02 = vecData(1);
  Tgamma12 = vecData(2);
  Cstrain22 = vecData(3);
  Cgamma02 = vecData(4);
  Cgamma12 = vecData(5);
  strain(0) = vecData(6);
  strain(1) = vecData(7);
  strain(2) = vecData(8);

  // now receive the materials data
  res = theMaterial->recvSelf(commitTag, theChannel, theBroker);
  if (res < 0) 
    opserr << "PlaneStressMaterial::recvSelf() - failed to recv vector material\n";
  
  return res;
}
 
int
PlaneStressMaterial::setParameter(const char **argv, int argc,
				  Parameter &param)
{
  return theMaterial->setParameter(argv, argc, param);
}

Response* PlaneStressMaterial::setResponse(const char** argv, int argc, OPS_Stream& s)
{
    // for strain, stress and tangent use the base class implementation
        // so that the output will be that of the adapter
    if (strcmp(argv[0], "Tangent") == 0 ||
        strcmp(argv[0], "tangent") == 0 ||
        strcmp(argv[0], "stress") == 0 ||
        strcmp(argv[0], "stresses") == 0 ||
        strcmp(argv[0], "strain") == 0 ||
        strcmp(argv[0], "strains") == 0
        ) {
        return NDMaterial::setResponse(argv, argc, s);
    }
    // otherwise, for other custom results, forward the call to the adaptee
    return theMaterial->setResponse(argv, argc, s);
}
