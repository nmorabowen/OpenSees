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
// $Date: 2012-05-21 23:03:01 $
// $Source: /usr/local/cvs/OpenSees/SRC/material/section/LayeredShellFiberSection.cpp,v $

// Yuli Huang (yulihuang@gmail.com) & Xinzheng Lu (luxz@tsinghua.edu.cn)
//
// Layered Shell Section
//
/* Ref: Lu X, Lu XZ, Guan H, Ye LP, Collapse simulation of reinforced 
concrete high-rise building induced by extreme earthquakes, 
Earthquake Engineering & Structural Dynamics, 2013, 42(5): 705-723*/


#include <LayeredShellFiberSection.h>
#include <Channel.h>
#include <FEM_ObjectBroker.h>
#include <MaterialResponse.h>
#include <Information.h>
#include <elementAPI.h>
#include <Parameter.h>
#include <OPS_Globals.h>
#include <LadrunoMaterialStatus.h>
#include <PlateFromPlaneStressMaterial.h>
#include <PlateRebarMaterial.h>
#include <UniaxialMaterial.h>
#include <classTags.h>
#include <cmath>
#include <limits>
#include <mutex>

// Ladruno WP-1797: the codes of the layers are added up, but a refusal stays one refusal: the callers look for its value
static void addLayerCode( int &sum, int code )
{
  if (code == LADRUNO_MATERIAL_REFUSED || sum == LADRUNO_MATERIAL_REFUSED)
    sum = LADRUNO_MATERIAL_REFUSED ;
  else
    sum += code ;
}

void* OPS_LayeredShellFiberSection()
{
    if (OPS_GetNumRemainingInputArgs() < 4) {
	opserr << "WARNING insufficient arguments" << endln;
	opserr << "Want: section LayeredShell tag? nLayers? <matTag1? h1? ... matTagn? hn?> -or- <matTag? thickness?> " << endln;
	return 0;
    }
      
    int tag, nLayers, matTag;
    double h, *thickness;
    NDMaterial **theMats;

    int numdata = 1;
    if (OPS_GetIntInput(&numdata, &tag) < 0) {
	opserr << "WARNING invalid section LayeredShell tag" << endln;
	return 0;
    }

    if (OPS_GetIntInput(&numdata, &nLayers) < 0) {
	opserr << "WARNING invalid nLayers" << endln;
	opserr << "LayeredShell section: " << tag << endln;	    	    
	return 0;
    }
	
    if (nLayers < 3) {
	opserr << "ERROR number of layers must be larger than 2" << endln;
	opserr << "LayeredShell section: " << tag << endln;	    	    
	return 0;
    }
      
    theMats   = new NDMaterial*[nLayers];
    thickness = new double[nLayers];

    // Read one material tag and shell thickness, then distribute
    // over the layers
    if (OPS_GetNumRemainingInputArgs() == 2) {
      
      if (OPS_GetIntInput(&numdata, &matTag) < 0) {
	opserr << "WARNING invalid matTag" << endln;
	opserr << "LayeredShell section: " << tag << endln;
	return 0;
      }
      if (OPS_GetDoubleInput(&numdata, &h) < 0) {
	opserr << "WARNING invalid thickness" << endln;
	opserr << "LayeredShell section: " << tag << endln;
	return 0;
      }

      //Change thickness to h for each layer
      h = h/nLayers;

      NDMaterial *theNDMat = OPS_getNDMaterial(matTag);
      for (int iLayer = 0; iLayer < nLayers; iLayer++) {
	theMats[iLayer] = theNDMat;
	thickness[iLayer] = h;
      }
    }

    else {
      for (int iLayer = 0; iLayer < nLayers; iLayer++) {
	if (OPS_GetNumRemainingInputArgs() < 2) {
	  opserr << "WARNING must provide "<<2*nLayers<<"inputs\n";
	  return 0;
	}
	if (OPS_GetIntInput(&numdata, &matTag) < 0) {
	  opserr << "WARNING invalid matTag" << endln;
	  opserr << "LayeredShell section: " << tag << endln;
	  return 0;
	}
	
	theMats[iLayer] = OPS_getNDMaterial(matTag);
	if (theMats[iLayer] == 0) {
	  opserr << "WARNING nD material does not exist" << endln;;
	  opserr << "nD material: " << matTag; 
	  opserr << "LayeredShell section: " << tag << endln;
	  return 0;
	}
	
	if (OPS_GetDoubleInput(&numdata, &h) < 0) {
	  opserr << "WARNING invalid h" << endln;
	  opserr << "LayeredShell section: " << tag << endln;	    	    
	  return 0;
	}
	
	if (h < 0) {
	  opserr << "WARNING invalid h" << endln;
	  opserr << "LayeredFiber section: " << tag << endln;	    	    
	  return 0;
	}
	
	thickness[iLayer] = h;
      }
    }
      
    SectionForceDeformation* theSection = new LayeredShellFiberSection(tag, nLayers, thickness, theMats);
    if (thickness != 0) delete [] thickness;
    if (theMats != 0) delete [] theMats;

    return theSection;
}

//static vector and matrices
// Ladruno WP-308: stressResultant and tangent are per-instance (cached) now
thread_local ID      LayeredShellFiberSection::array(8) ;   // Ladruno WP-192

//null constructor
LayeredShellFiberSection::LayeredShellFiberSection( ) : 
SectionForceDeformation( 0, SEC_TAG_LayeredShellFiberSection ), 
nLayers(0), sg(nullptr), wg(nullptr), h(0.0), theFibers(nullptr), strainResultant(8), strainCommit(8),
stressResultant(stressResultantData, 8), tangent(tangentData, 8, 8),   // Ladruno WP-308
initialTangent(initialTangentData, 8, 8)   // Ladruno WP-1499
{
  initialTangent.Zero( ) ;   // Ladruno WP-1797
}

//full constructor
LayeredShellFiberSection::LayeredShellFiberSection(    
                                   int tag, 
                                   int iLayers, 
                                   double *thickness, 
                                   NDMaterial **fibers ) :
SectionForceDeformation( tag, SEC_TAG_LayeredShellFiberSection ),
strainResultant(8), strainCommit(8),
stressResultant(stressResultantData, 8), tangent(tangentData, 8, 8),   // Ladruno WP-308
initialTangent(initialTangentData, 8, 8)   // Ladruno WP-1499
{
  this->nLayers = iLayers;
  sg = new double[iLayers];
  wg = new double[iLayers];
  theFibers = new NDMaterial*[iLayers];

  h = 0.0;
  int i;
  for ( i = 0; i < iLayers; i++ )
  {
    h = h + thickness[i];
    theFibers[i] = fibers[i]->getCopy( "PlateFiber" ) ;
    if (theFibers[i]==0) {
      opserr << "LayeredShellFiberSection::ERROR: Could Not return a PlateFiber Material: ";
      opserr << fibers[i]->getTag() << endln;
      exit(-1);
    }
  }

  for ( i = 0; i < iLayers; i++ ) wg[i] = 2.0 * thickness[i] / h;
  double currLoc = 0.0;
  double h1 = 1.0 / h;
  for ( i = 0; i < iLayers; i++ )
  {
    currLoc = currLoc + thickness[i];
    sg[i] = currLoc * h1 - 1.0;
    currLoc = currLoc + thickness[i];
  }

  this->askLayers( ) ;   // Ladruno WP-308
  this->formTangent( initialTangent, true ) ;   // Ladruno WP-1797
  initialTangentValid = true ;
}

// Ladruno WP-308: keep the resultants of a trial state only if every layer
// answers from stored values (see Material::ladrunoResponseStored).
// WP-1797: and what they say about threads. Asked when the layers are new and after a parameter
void LayeredShellFiberSection::askLayers( )
{
  this->invalidateCache( ) ;
  cacheEnabled = threadUpdate = threadForm = theFibers != 0 && nLayers > 0 ;
  for (int i = 0; i < nLayers; i++ ) {
    const NDMaterial *layer = theFibers[i] ;
    cacheEnabled = cacheEnabled && layer != 0 && layer->ladrunoResponseStored( ) ;
    threadUpdate = threadUpdate && layer != 0 && layer->ladrunoThreadSafeUpdate( ) ;
    threadForm = threadForm && threadUpdate && layer->ladrunoThreadSafeForm( ) ;
  }
}

//destructor
LayeredShellFiberSection::~LayeredShellFiberSection( ) 
{ 
  int i ;
  if (sg != 0) delete [] sg;
  if (wg != 0) delete [] wg;
  if (theFibers != 0)
  {
    for ( i = 0; i < nLayers; i++ )
    {
      if (theFibers[i] != 0) delete theFibers[i] ;
    }
    delete [] theFibers;
  }
} 

//make a clone of this material
SectionForceDeformation  *LayeredShellFiberSection::getCopy( ) 
{
  LayeredShellFiberSection *clone = 0;   //new instance of this class
  
  double *thickness = new double[nLayers];
  if (thickness != 0)
  {
    for (int i = 0; i < nLayers; i++ ) 
      thickness[i] = 0.5 * wg[i] * h;

    
    clone = new LayeredShellFiberSection(this->getTag(),
					 nLayers,
					 thickness,
					 theFibers ) ; //make the copy
    delete [] thickness;

    // Ladruno WP-1797: the layers of a used section are not virgin, and their copies do not all bring their strain along. The
    // copy of a virgin one keeps the initial tangent that it has just made: its thicknesses are rounded anew (0.5*wg*h), and
    // the shells would read a matrix that is not, in the last bit, the sum over its own layers
    if (!virgin) {
      clone->virgin = false ;
      clone->initialTangent = initialTangent ;
      clone->initialTangentValid = initialTangentValid ;
      clone->initialTangentLate = initialTangentLate ;
      clone->strainCommit = strainCommit ;
      clone->strainCommitKnown = strainCommitKnown ;
      clone->strainResultant = strainResultant ;
      clone->layerStrain = layerStrain == GIVEN ? OWED : layerStrain ;
    }
  }
  
  return clone ;
}



//send back order of strainResultant in vector form
int LayeredShellFiberSection::getOrder( ) const
{
  return 8 ;
}


//send back order of strainResultant in vector form
const ID& LayeredShellFiberSection::getType( ) 
{
    // Ladruno WP-239: `array` is static thread_local (WP-192), so a process-wide
    // `static bool initialized` latch filled only the FIRST calling thread's copy;
    // every other thread got an all-zero ID. Eight stores: fill it every call.
    array(0) = SECTION_RESPONSE_FXX;
    array(1) = SECTION_RESPONSE_FYY;
    array(2) = SECTION_RESPONSE_FXY;
    array(3) = SECTION_RESPONSE_MXX;
    array(4) = SECTION_RESPONSE_MYY;
    array(5) = SECTION_RESPONSE_MXY;
    array(6) = SECTION_RESPONSE_VXZ;
    array(7) = SECTION_RESPONSE_VYZ;
    return array;
}



//swap history variables
int LayeredShellFiberSection::commitState( ) 
{
  int success = 0 ;

  if (layerStrain == REFUSED)   // Ladruno WP-1797: the layers still hold the trial before it
    return LADRUNO_MATERIAL_REFUSED ;

  this->invalidateCache( ) ;   // Ladruno WP-308

  for (int i = 0; i < nLayers; i++ )
    addLayerCode( success, theFibers[i]->commitState( ) ) ;   // Ladruno WP-1797

  if (success != LADRUNO_MATERIAL_REFUSED) {   // Ladruno WP-1797
    strainCommit = strainResultant ;
    strainCommitKnown = layerStrain != UNKNOWN ;
  }

  return success ;
}

//revert to last saved state
int LayeredShellFiberSection::revertToLastCommit( )
{
  int success = 0 ;

  this->invalidateCache( ) ;   // Ladruno WP-308

  for (int i = 0; i < nLayers; i++ )
    addLayerCode( success, theFibers[i]->revertToLastCommit( ) ) ;   // Ladruno WP-1797

  strainResultant = strainCommit ;   // Ladruno WP-1797
  layerStrain = strainCommitKnown ? OWED : UNKNOWN ;

  return success ;
}

//revert to start
int LayeredShellFiberSection::revertToStart( )
{
  int success = 0 ;

  this->invalidateCache( ) ;   // Ladruno WP-308

  for (int i = 0; i < nLayers; i++ )
    addLayerCode( success, theFibers[i]->revertToStart( ) ) ;   // Ladruno WP-1797

  strainCommit.Zero( ) ;   // Ladruno WP-1797
  strainResultant.Zero( ) ;
  strainCommitKnown = true ;
  layerStrain = OWED ;

  return success ;
}

//mass per unit area
double
LayeredShellFiberSection::getRho( )
{

  double weight ;

  double rhoH = 0.0 ;

  for ( int i = 0; i < nLayers; i++ ) {
    
    weight = ( 0.5*h ) * wg[i] ;

    rhoH += ( theFibers[i]->getRho() ) * weight ;

  }

  return rhoH ;

}

Response*
LayeredShellFiberSection::setResponse(const char **argv, int argc,
                                      OPS_Stream &output)
{
  Response *theResponse =0;

  if (strcmp(argv[0],"fiber") == 0 || strcmp(argv[0],"Fiber") == 0) {
    if (argc < 3) {
      opserr << "LayeredShellFiberSection::setResponse() - need to specify more data\n";
      return 0;
    }
    int pointNum = atoi(argv[1]);
    if (pointNum > 0 && pointNum <= nLayers) {
      
      output.tag("FiberOutput");
      output.attr("number",pointNum);
      output.attr("zLoc",0.5*h*sg[pointNum-1]);
      output.attr("thickness",0.5*h*wg[pointNum-1]);
      
      theResponse = theFibers[pointNum-1]->setResponse(&argv[2], argc-2, output);
      
      output.endTag();
    }
  }
  else if ((strcmp(argv[0],"sectionFailed") == 0) || 
	   (strcmp(argv[0],"hasSectionFailed") == 0) ||
	   (strcmp(argv[0],"hasFailed") == 0)) {
    theResponse = new MaterialResponse(this, 777, 0);
  }
  else if (strcmp(argv[0],"answersStored") == 0) {   // Ladruno WP-308
    theResponse = new MaterialResponse(this, 308, 0);
  }
  
  if (theResponse == 0)
    return SectionForceDeformation::setResponse(argv, argc, output);

  return theResponse;
}

int 
LayeredShellFiberSection::getResponse(int responseID, Information &secInfo)
{
  if (responseID == 777) {
    int count = 0;
    for (int j = 0; j < nLayers; j++) {    
      if (theFibers[j]->hasFailed() == true) {
	count += 1;
      }
    }
    if (count == nLayers)
      count = 1;
    else
      count = 0;
    
    return secInfo.setInt(count);
  }
  
  if (responseID == 308)   // Ladruno WP-308: may this section reuse its last answers?
    return secInfo.setInt(cacheEnabled ? 1 : 0);
  
  return SectionForceDeformation::getResponse(responseID, secInfo);
}

// Ladruno WP-1797: a parameter that a layer took is updated on the layer itself, so the section stands behind it in the
// same Parameter and hears of the update too. If no layer took it, it stays out, or a wrong name would pass as good.
int LayeredShellFiberSection::setParameter(const char** argv, int argc, Parameter& param)
{
    this->invalidateCache();
    const int before = param.getNumObjects();
    const int result = this->setLayerParameter(argv, argc, param);
    if (param.getNumObjects() > before)
        param.addObject(1, this);
    return result;
}

int LayeredShellFiberSection::setLayerParameter(const char** argv, int argc, Parameter& param)
{
    // if the user explicitly wants to update a material in this section...
    if (argc > 1) {
        // case 1: fiber value (all fibers)
        // case 2: fiber id value (one specific fiber)
        if (strcmp(argv[0], "fiber") == 0 || strcmp(argv[0], "Fiber") == 0) {
            // test case 2 (one specific fiber) ...
            if (argc > 2) {
                int pointNum = atoi(argv[1]);
                if (pointNum > 0 && pointNum <= nLayers) {
                    return theFibers[pointNum - 1]->setParameter(&argv[2], argc - 2, param);
                }
            }
            // ... otherwise case 1 (all fibers), if the argv[1] is not a valid id
            int mixed_result = -1;
            for (int i = 0; i < nLayers; ++i) {
                if (theFibers[i]->setParameter(&argv[1], argc - 1, param) == 0)
                    mixed_result = 0; // if at least one fiber handles the param, make it successful
            }
            return mixed_result;
        }
    }
    // if we are here, the first keyword is not "fiber", so we can check for parameters
    // specific to this section (if any) or forward the request to all fibers.
    if (argc > 0) {
        // we don't have parameters for this section, so we directly forward it to all fibers.
        // placeholder for future implementations: if we will have parameters for this class, check them here
        // before forwarding to all fibers
        int mixed_result = -1;
        for (int i = 0; i < nLayers; ++i) {
            if (theFibers[i]->setParameter(argv, argc, param) == 0)
                mixed_result = 0; // if at least one fiber handles the param, make it successful
        }
        return mixed_result;
    }
    // fallback to base class implementation
    return SectionForceDeformation::setParameter(argv, argc, param);
}

int LayeredShellFiberSection::updateParameter(int parameterID, Information& info)
{
    this->askLayers();   // Ladruno WP-1797: one of them has just been changed
    virgin = false;
    if (cacheEnabled)
        initialTangentValid = false;
    else if (!initialTangentLate) {
        // some of these layers can only give the current tangent, and a soil can have a new stage in all sections although only
        // one of them hears of it: all keep the initial tangent that they were built with
        static bool told = false;
        for (int i = 0; i < nLayers && !told; i++)
            if (!theFibers[i]->ladrunoResponseStored()) {
                told = true;
                opserr << "WARNING LayeredShell section " << this->getTag() << ": a parameter of a layer was changed, and the initial stiffness"
                       << " stays that of the old value (betaK0, -initial, -drillingNL), because material " << theFibers[i]->getTag() << " ("
                       << theFibers[i]->getClassType() << ") of layer " << i + 1 << " does not promise a constant one. Said once." << endln;
            }
    }
    // placeholder for future implementations: if we will have parameters for this class, update them here
    return SectionForceDeformation::updateParameter(parameterID, info);
}


//receive the strainResultant 
int LayeredShellFiberSection ::
setTrialSectionDeformation( const Vector &strainResultant_from_element)
{
  this->strainResultant = strainResultant_from_element ;

  this->invalidateCache( ) ;   // Ladruno WP-308

  // Ladruno WP-1797: most laws take a strain that is not finite and say nothing. While the initial tangent is missing it can
  // come from there: ASDShellT3 reads nan for it and makes its first strain from that. Then the section makes the tangent and
  // stays at the strain that it was at, or the shell would never get out of it
  for (int i = 0; i < strainResultant.Size( ); i++ )
    if (!std::isfinite( strainResultant(i) )) {
      if ( !initialTangentLate )
        layerStrain = REFUSED ;
      else {
        strainResultant = strainCommit ;
        if ( strainCommitKnown )
          this->strainLayers( ) ;
        else {
          this->formLateInitialTangent( ) ;
          layerStrain = UNKNOWN ;
        }
      }
      return LADRUNO_MATERIAL_REFUSED ;
    }

  return this->strainLayers( ) ;
}

// Ladruno WP-1797: after a revert or a restore the layers get the strain that is shown when somebody asks before a new strain
// came. No time passes in it, as in the update that ends a revert. ops_Dt and the step scope belong to the process: one
// thread at a time.
void LayeredShellFiberSection::giveOwedStrain( )
{
  static std::mutex one ;
  std::lock_guard<std::mutex> lock( one ) ;
  LadrunoStepScope held( LADRUNO_STEP_HELD ) ;
  const double dt = ops_Dt ;
  ops_Dt = 0.0 ;
  this->strainLayers( ) ;
  ops_Dt = dt ;
}

int LayeredShellFiberSection::strainLayers( )
{
  layerStrain = GIVEN ;   // Ladruno WP-1797
  virgin = false ;
  if ( initialTangentLate )
    this->formLateInitialTangent( ) ;

  static thread_local Vector strain(5) ;   // Ladruno WP-192

  int success = 0 ;

  int i ;

  double z ;

  for ( i = 0; i < nLayers; i++ ) {

      z = ( 0.5*h ) * sg[i] ;
  
      strain(0) =  strainResultant(0)  - z*strainResultant(3) ;

      strain(1) =  strainResultant(1)  - z*strainResultant(4) ;

      strain(2) =  strainResultant(2)  - z*strainResultant(5) ;

      strain(4) =  strainResultant(6) ;

      strain(3) =  strainResultant(7) ;
  
      addLayerCode( success, theFibers[i]->setTrialStrain( strain ) ) ;   // Ladruno WP-1797

  } //end for i

  return success ;
}


//send back the strainResultant
const Vector& LayeredShellFiberSection::getSectionDeformation( )
{
  return this->strainResultant ;
}


//send back the stressResultant 
const Vector&  LayeredShellFiberSection::getStressResultant( )
{

  // Ladruno WP-1797
  if ( layerStrain == OWED )
    this->giveOwedStrain( ) ;
  else if ( layerStrain == REFUSED ) {   // some shells do not look at the code of the strain
    for (int j = 0; j < 8; j++ )
      stressResultant(j) = std::numeric_limits<double>::quiet_NaN( ) ;
    return this->stressResultant ;
  }

  // Ladruno WP-308: same trial state -> same layer stresses; reuse them
  if ( cacheEnabled && stressResultantValid )
    return this->stressResultant ;

  static thread_local Vector stress(5) ;   // Ladruno WP-192

  int i ;

  double z, weight ;

  stressResultant.Zero( ) ;

  for ( i = 0; i < nLayers; i++ ) {

      z = ( 0.5*h ) * sg[i] ;

      weight = ( 0.5*h ) * wg[i] ;

      if ( this->addDirectStress( theFibers[i], z, weight ) )   // Ladruno WP-1797
        continue ;

      stress = theFibers[i]->getStress( ) ;
  
      //membrane
      stressResultant(0)  +=  stress(0)*weight ;

      stressResultant(1)  +=  stress(1)*weight ;

      stressResultant(2)  +=  stress(2)*weight ;

      //bending moments
      stressResultant(3)  +=  ( z*stress(0) ) * weight ;

      stressResultant(4)  +=  ( z*stress(1) ) * weight ;

      stressResultant(5)  +=  ( z*stress(2) ) * weight ;

      //shear
      stressResultant(6)  += stress(4)*weight ;

      stressResultant(7)  += stress(3)*weight ;
  
  } //end for i

   stressResultantValid = true ;   // Ladruno WP-308

   return this->stressResultant ;
}


// Ladruno WP-1797: a concrete layer or a bar is asked without its adapter, which copies the answer twice, and the zeros that
// the adapter adds are left out. The products and their order are those of the adapter and of the loops here: the same bits.
bool LayeredShellFiberSection::addDirectStress( NDMaterial *layer, double z, double weight )
{
  if (layer->getClassTag( ) == ND_TAG_PlateFromPlaneStressMaterial) {
    PlateFromPlaneStressMaterial *plate = static_cast<PlateFromPlaneStressMaterial *>(layer) ;
    const Vector &s = plate->theMat->getStress( ) ;
    for (int j = 0; j < 3; j++ ) {
      stressResultant(j) += s(j)*weight ;
      stressResultant(j+3) += ( z*s(j) )*weight ;
    }
    stressResultant(6) += ( plate->gmod*plate->strain(4) )*weight ;
    stressResultant(7) += ( plate->gmod*plate->strain(3) )*weight ;
    return true ;
  }
  if (layer->getClassTag( ) == ND_TAG_PlateRebarMaterial) {
    PlateRebarMaterial *bar = static_cast<PlateRebarMaterial *>(layer) ;
    if (bar->angle != 0 && bar->angle != 90)
      return false ;
    const double s = bar->theMat->getStress( ) ;
    const int j = bar->angle == 0 ? 0 : 1 ;
    stressResultant(j) += s*weight ;
    stressResultant(j+3) += ( z*s )*weight ;
    return true ;
  }
  return false ;
}

bool LayeredShellFiberSection::addDirectTangent( NDMaterial *layer, double z, double weight, Matrix &tangent )
{
  if (layer->getClassTag( ) == ND_TAG_PlateFromPlaneStressMaterial) {
    PlateFromPlaneStressMaterial *plate = static_cast<PlateFromPlaneStressMaterial *>(layer) ;
    const Matrix &t = plate->theMat->getTangent( ) ;
    for (int k = 0; k < 3; k++ )
      for (int j = 0; j < 3; j++ ) {
        const double d = t(j,k)*weight ;
        tangent(j,k) += d ;
        tangent(j,k+3) += -z*d ;
        tangent(j+3,k) += z*d ;
        tangent(j+3,k+3) += -z*z*d ;
      }
    const double g = plate->gmod*weight ;
    tangent(6,6) += g ;
    tangent(7,7) += g ;
    return true ;
  }
  if (layer->getClassTag( ) == ND_TAG_PlateRebarMaterial) {
    PlateRebarMaterial *bar = static_cast<PlateRebarMaterial *>(layer) ;
    if (bar->angle != 0 && bar->angle != 90)
      return false ;
    const double d = bar->theMat->getTangent( )*weight ;
    const int j = bar->angle == 0 ? 0 : 1 ;
    tangent(j,j) += d ;
    tangent(j,j+3) += -z*d ;
    tangent(j+3,j) += z*d ;
    tangent(j+3,j+3) += -z*z*d ;
    return true ;
  }
  return false ;
}

//send back the tangent 
const Matrix&  LayeredShellFiberSection::getSectionTangent( )
{
  if ( layerStrain == OWED )   // Ladruno WP-1797
    this->giveOwedStrain( ) ;

  // Ladruno WP-308: same trial state -> same layer tangents; reuse them
  if ( cacheEnabled && tangentValid )
    return this->tangent ;

  this->formTangent( tangent, false ) ;   // Ladruno WP-1499

  tangentValid = true ;

  return this->tangent ;
}


//send back the initial tangent 
const Matrix&  LayeredShellFiberSection::getInitialTangent( )
{
  if ( !initialTangentValid ) {   // Ladruno WP-1797: after a parameter
    this->formTangent( initialTangent, true ) ;
    initialTangentValid = true ;
  }

  return this->initialTangent ;
}


// Ladruno WP-1797: PlaneStressSimplifiedJ2, CapPlasticity, TruncatedDP and the RC plane stress laws have no tangent before
// their first strain. Copies of the virgin layers get a strain of 0 and are asked; the layers themselves feel nothing. Not
// when the section is built: a shell reads its drilling stiffness then, and would change.
void LayeredShellFiberSection::formLateInitialTangent( )
{
  NDMaterial **own = theFibers ;
  NDMaterial **asked = new NDMaterial*[nLayers] ;
  const Vector zero(5) ;
  for (int i = 0; i < nLayers; i++ ) {
    asked[i] = own[i]->getCopy( ) ;
    if (asked[i] != 0)
      asked[i]->setTrialStrain( zero ) ;
  }

  bool all = true ;
  for (int i = 0; i < nLayers; i++ )
    all = all && asked[i] != 0 ;
  if (all) {
    theFibers = asked ;
    this->formTangent( initialTangent, true ) ;
    theFibers = own ;
  }
  initialTangentLate = false ;

  for (int i = 0; i < nLayers; i++ )
    delete asked[i] ;
  delete [] asked ;
}


// Ladruno WP-1499: the sum over the layers of their tangents, current or initial
void  LayeredShellFiberSection::formTangent( Matrix &tangent, bool initial )
{
  if ( initial )   // Ladruno WP-1797
    initialTangentLate = false ;

  static thread_local Matrix dd(5,5) ;   // Ladruno WP-192

//  static Matrix Aeps(5,8) ;

//  static Matrix Asig(8,5) ;

  int i ;

  double z, weight ;

  tangent.Zero( ) ;

  for ( i = 0; i < nLayers; i++ ) {

      z = ( 0.5*h ) * sg[i] ;

      weight = (0.5*h) * wg[i] ;

/*      //compute Aeps

      Aeps.Zero( ) ;

      Aeps(0,0) = 1.0 ;
      Aeps(0,3) = -z ;

      Aeps(1,1) = 1.0 ;
      Aeps(1,4) = -z ;

      Aeps(2,2) = 1.0 ;
      Aeps(2,5) = -z ;

      Aeps(3,6) = root56 ;
      Aeps(4,7) = root56 ;

      //compute Asig

      Asig.Zero( ) ;

      Asig(0,0) = 1.0 ;
      Asig(3,0) = z ;

      Asig(1,1) = 1.0 ;
      Asig(4,1) = z ;

      Asig(2,2) = 1.0 ;
      Asig(5,2) = z ;

      Asig(6,3) = root56 ;
      Asig(7,4) = root56 ;
*/

      //compute the tangent

      if ( !initial && this->addDirectTangent( theFibers[i], z, weight, tangent ) )   // Ladruno WP-1797
        continue ;

      dd = initial ? theFibers[i]->getInitialTangent( ) : theFibers[i]->getTangent( ) ;

      if ( initial && !(fabs( dd(0,0) ) + fabs( dd(1,1) ) + fabs( dd(2,2) ) > 0.0) )   // Ladruno WP-1797: also nan
        initialTangentLate = true ;

      dd *= weight ;

      //tangent +=  ( Asig * dd * Aeps ) ;   

//from MATLAB : tangent = 
//[      d11,           d12,           d13,        -z*d11,        -z*d12,        -z*d13,    d14,    d15]
//[      d21,           d22,           d23,        -z*d21,        -z*d22,        -z*d23,    d24,    d25]
//[      d31,           d32,           d33,        -z*d31,        -z*d32,        -z*d33,    d34,    d35]
//[     z*d11,         z*d12,         z*d13,      -z^2*d11,      -z^2*d12,      -z^2*d13,  z*d14,  z*d15]
//[     z*d21,         z*d22,         z*d23,      -z^2*d21,      -z^2*d22,      -z^2*d23,  z*d24,  z*d25]
//[     z*d31,         z*d32,         z*d33,      -z^2*d31,      -z^2*d32,      -z^2*d33,  z*d34,  z*d35]
//[       d41,           d42,           d43,        -d41*z,        -d42*z,        -d43*z,    d44,    d45]
//[       d51,           d52,           d53,        -d51*z,        -d52*z,        -d53*z,    d54,    d55]
 
      //row 1
//[      d11,           d12,           d13,        -z*d11,        -z*d12,        -z*d13,    d14,    d15]
      tangent(0,0) +=     dd(0,0) ;
      tangent(0,1) +=     dd(0,1) ;
      tangent(0,2) +=     dd(0,2) ;      
      tangent(0,3) +=  -z*dd(0,0) ;      
      tangent(0,4) +=  -z*dd(0,1) ;
      tangent(0,5) +=  -z*dd(0,2) ;
      tangent(0,6) +=     dd(0,4) ;
      tangent(0,7) +=     dd(0,3) ;

      //row 2
//[      d21,           d22,           d23,        -z*d21,        -z*d22,        -z*d23,    d24,    d25]
      tangent(1,0) +=     dd(1,0) ;
      tangent(1,1) +=     dd(1,1) ;
      tangent(1,2) +=     dd(1,2) ;      
      tangent(1,3) +=  -z*dd(1,0) ;      
      tangent(1,4) +=  -z*dd(1,1) ;
      tangent(1,5) +=  -z*dd(1,2) ;
      tangent(1,6) +=     dd(1,4) ;
      tangent(1,7) +=     dd(1,3) ;

      //row 3
//[      d31,           d32,           d33,        -z*d31,        -z*d32,        -z*d33,    d34,    d35]
      tangent(2,0) +=     dd(2,0) ;
      tangent(2,1) +=     dd(2,1) ;
      tangent(2,2) +=     dd(2,2) ;      
      tangent(2,3) +=  -z*dd(2,0) ;      
      tangent(2,4) +=  -z*dd(2,1) ;
      tangent(2,5) +=  -z*dd(2,2) ;
      tangent(2,6) +=     dd(2,4) ;
      tangent(2,7) +=     dd(2,3) ;

      //row 4
//[     z*d11,         z*d12,         z*d13,      -z^2*d11,      -z^2*d12,      -z^2*d13,  z*d14,  z*d15]
      tangent(3,0) +=     z*dd(0,0) ;
      tangent(3,1) +=     z*dd(0,1) ;
      tangent(3,2) +=     z*dd(0,2) ;      
      tangent(3,3) +=  -z*z*dd(0,0) ;      
      tangent(3,4) +=  -z*z*dd(0,1) ;
      tangent(3,5) +=  -z*z*dd(0,2) ;
      tangent(3,6) +=     z*dd(0,4) ;
      tangent(3,7) +=     z*dd(0,3) ;

      //row 5
//[     z*d21,         z*d22,         z*d23,      -z^2*d21,      -z^2*d22,      -z^2*d23,  z*d24,  z*d25]
      tangent(4,0) +=     z*dd(1,0) ;
      tangent(4,1) +=     z*dd(1,1) ;
      tangent(4,2) +=     z*dd(1,2) ;      
      tangent(4,3) +=  -z*z*dd(1,0) ;      
      tangent(4,4) +=  -z*z*dd(1,1) ;
      tangent(4,5) +=  -z*z*dd(1,2) ;
      tangent(4,6) +=     z*dd(1,4) ;
      tangent(4,7) +=     z*dd(1,3) ;

      //row 6
//[     z*d31,         z*d32,         z*d33,      -z^2*d31,      -z^2*d32,      -z^2*d33,  z*d34,  z*d35]
      tangent(5,0) +=     z*dd(2,0) ;
      tangent(5,1) +=     z*dd(2,1) ;
      tangent(5,2) +=     z*dd(2,2) ;      
      tangent(5,3) +=  -z*z*dd(2,0) ;      
      tangent(5,4) +=  -z*z*dd(2,1) ;
      tangent(5,5) +=  -z*z*dd(2,2) ;
      tangent(5,6) +=     z*dd(2,4) ;
      tangent(5,7) +=     z*dd(2,3) ;

      //row 7
//[  d41,    d42,    d43, -d41*z, -d42*z, -d43*z,  d44,  d45]
      tangent(6,0) +=     dd(4,0) ;
      tangent(6,1) +=     dd(4,1) ;
      tangent(6,2) +=     dd(4,2) ;      
      tangent(6,3) +=  -z*dd(4,0) ;      
      tangent(6,4) +=  -z*dd(4,1) ;
      tangent(6,5) +=  -z*dd(4,2) ;
      tangent(6,6) +=     dd(4,4) ;
      tangent(6,7) +=     dd(4,3) ;

      //row 8 
//[  d51,    d52,    d53, -d51*z, -d52*z, -d53*z,  d54,  d55]
      tangent(7,0) +=     dd(3,0) ;
      tangent(7,1) +=     dd(3,1) ;
      tangent(7,2) +=     dd(3,2) ;      
      tangent(7,3) +=  -z*dd(3,0) ;      
      tangent(7,4) +=  -z*dd(3,1) ;
      tangent(7,5) +=  -z*dd(3,2) ;
      tangent(7,6) +=     dd(3,4) ;
      tangent(7,7) +=     dd(3,3) ;

  } //end for i
}


//print out data
void  LayeredShellFiberSection::Print( OPS_Stream &s, int flag )
{
    if (flag == OPS_PRINT_PRINTMODEL_SECTION || flag == OPS_PRINT_PRINTMODEL_MATERIAL) {
        s << "LayeredShellFiber Section tag: " << this->getTag() << endln;
        s << "Total thickness h = " << h << endln;
        for (int i = 0; i < nLayers; i++) {
            s << "Layer " << i + 1 << ", thickness h = " << 0.5 * wg[i] * h << endln;
            theFibers[i]->Print(s, flag);
            s << endln;
        }
    }
    
    if (flag == OPS_PRINT_PRINTMODEL_JSON) {
        s << "\t\t\t{";
        s << "\"name\": \"" << this->getTag() << "\", ";
        s << "\"type\": \"LayeredShellFiberSection\", ";
        s << "\"totalThickness\": " << h << ", ";
        s << "\"fibers\": [\n";
        for (int i = 0; i < nLayers; i++) {
            s << "\t\t\t\t{\"layer\": " << i+1 << ", ";
            s << "\"thickness\": " << 0.5*wg[i]*h << ", ";
            s << "\"material\": \"" << theFibers[i]->getTag() << "\"";
            if (i < nLayers - 1)
                s << "},\n";
            else
                s << "}\n";
        }
        s << "\t\t\t]}";
    }
}

int 
LayeredShellFiberSection::sendSelf(int commitTag, Channel &theChannel) 
{
  int res = 0;

  int dataTag = this->getDbTag();

  static thread_local ID iData(3);   // Ladruno WP-192
  iData(0) = this->getTag();
  iData(1) = nLayers;
  iData(2) = strainCommitKnown ? RECORD_WITH_STATE : RECORD_WITHOUT_STRAIN;   // Ladruno WP-1797: it was never set, so it is 0 in older records

  res += theChannel.sendID(dataTag, commitTag, iData);
  if (res < 0) {
    opserr << "WARNING LayeredShellFiberSection::sendSelf() - " << this->getTag() << " failed to send ID data" << endln;
    return res;
  }
  
  if (nLayers > 0)
  {
    Vector vecData(2*nLayers+1 + 2*nLayers);
    int counter = 0;
    int i;
    for (i = 0; i < nLayers; i++) {
      vecData(counter++) = sg[i];
      vecData(counter++) = wg[i];
    }
    vecData(counter++) = h;
    
    // Send the ids of its materials
    
    int matDbTag;
    for (i = 0; i < nLayers; i++) {
      vecData(counter++) = (double)theFibers[i]->getClassTag();
      matDbTag = theFibers[i]->getDbTag();
      // ensure that the material has a database tag
      if (matDbTag == 0) {
        matDbTag = theChannel.getDbTag();
        if (matDbTag != 0) theFibers[i]->setDbTag(matDbTag);
      }
      vecData(counter++) = (double)matDbTag;
    }
    
    res += theChannel.sendVector(dataTag, commitTag, vecData);
    if (res < 0) {
      opserr << "WARNING LayeredShellFiberSection::sendSelf() - " << this->getTag() << " failed to send Vector data" << endln;
      return res;
    }

    // Ladruno WP-1797: the initial tangent and the committed strain. 72 numbers: the vector above has an odd length, and a
    // database finds a vector by its length
    static thread_local Vector state(72);
    if (initialTangentLate)
      this->formLateInitialTangent();
    const Matrix &K0 = this->getInitialTangent();
    for (i = 0; i < 64; i++)
      state(i) = K0(i/8, i%8);
    for (i = 0; i < 8; i++)
      state(64+i) = strainCommit(i);
    res += theChannel.sendVector(dataTag, commitTag, state);
    if (res < 0) {
      opserr << "WARNING LayeredShellFiberSection::sendSelf() - " << this->getTag() << " failed to send its state" << endln;
      return res;
    }
    
    // Finally, quad asks its material objects to send themselves
    for (i = 0; i < nLayers; i++) {
      res += theFibers[i]->sendSelf(commitTag, theChannel);
      if (res < 0) {
        opserr << "WARNING LayeredShellFiberSection::sendSelf() - " << this->getTag() << " failed to send its Material" << endln;
        return res;
      }
    }
  }

  return res;
}


int 
LayeredShellFiberSection::recvSelf(int commitTag, Channel &theChannel, FEM_ObjectBroker &theBroker)
{
  int res = 0;
  
  int dataTag = this->getDbTag();

  static thread_local ID iData(3);   // Ladruno WP-192
  res += theChannel.recvID(dataTag, commitTag, iData);

  this->invalidateCache();   // Ladruno WP-308

  if (res < 0) {
    opserr << "WARNING LayeredShellFiberSection::recvSelf() - " << this->getTag() << " failed to receive ID data" << endln;
   return res;
  } 

  // Ladruno WP-1797
  const int record = iData(2);
  if (record != 0 && record != RECORD_WITH_STATE && record != RECORD_WITHOUT_STRAIN) {
    opserr << "ERROR LayeredShellFiberSection::recvSelf() - the record of section " << iData(0) << " is of a kind (" << record
           << ") that this build does not know: it was written by a newer one, or it is damaged" << endln;
    return -1;
  }

  this->setTag(iData(0));
  
  int i;
  if (nLayers != iData(1))
  {
    const int oldLayers = nLayers;   // Ladruno WP-1571: a restore in place, and this one had another number of layers
    nLayers = iData(1);
    if (sg != 0) delete [] sg;
    sg = new double[nLayers];
    if (wg != 0) delete [] wg;
    wg = new double[nLayers];
    if (theFibers !=0)
    {
      for ( i = 0; i < oldLayers; i++ )   // Ladruno WP-1571
      {
        if (theFibers[i] != 0) delete theFibers[i] ;
      }
      delete [] theFibers;
    }
    theFibers = new NDMaterial*[nLayers];
    for (i = 0; i < nLayers; ++i)
        theFibers[i] = nullptr;
  }

  if (nLayers > 0)
  {
    Vector vecData(2*nLayers+1 + 2 * nLayers);
    res += theChannel.recvVector(dataTag, commitTag, vecData);
    if (res < 0) {
    opserr << "WARNING LayeredShellFiberSection::recvSelf() - " << this->getTag() << " failed to receive Vector data" << endln;
    return res;
    }  
    int counter = 0;
    for (i = 0; i < nLayers; i++) {
      sg[i] = vecData[counter++];
      wg[i] = vecData[counter++];
    }
    h = vecData[counter++];

    // Ladruno WP-1797
    static thread_local Vector state(72);
    state.Zero();
    if (record != 0) {
      res += theChannel.recvVector(dataTag, commitTag, state);
      if (res < 0) {
        opserr << "WARNING LayeredShellFiberSection::recvSelf() - " << this->getTag() << " failed to receive its state" << endln;
        return res;
      }
    }
    for (i = 0; i < 64; i++)
      initialTangent(i/8, i%8) = state(i);
    for (i = 0; i < 8; i++)
      strainResultant(i) = strainCommit(i) = state(64+i);

    for (i = 0; i < nLayers; i++) {
      int matClassTag = (int)vecData(counter++);
      // Check that material is of the right type; if not,
      // delete it and create a new one of the right type
      if (theFibers[i] == nullptr || theFibers[i]->getClassTag() != matClassTag) {
        if (theFibers[i]) delete theFibers[i];
        theFibers[i] = theBroker.getNewNDMaterial(matClassTag);
        if (theFibers[i] == nullptr) {
          opserr << "LayeredShellFiberSection::recvSelf() - " << 
            "Broker could not create NDMaterial of class type" << matClassTag << endln;
         return -1;
        }
      }
      theFibers[i]->setDbTag((int)vecData(counter++));
      // Receive the material
      res += theFibers[i]->recvSelf(commitTag, theChannel, theBroker);
      if (res < 0) {
        opserr << "LayeredShellFiberSection::recvSelf() - material " << 
          i << ", failed to recv itself" << endln;
        return res;
      }
    }
  }

  this->askLayers();   // Ladruno WP-308: the layers may be others now

  // Ladruno WP-1797: an older record does not know the strain, so the layers answer for it as they come back, and the
  // initial tangent is the one that they give now, as it was then
  strainCommitKnown = record == RECORD_WITH_STATE;
  layerStrain = strainCommitKnown ? OWED : UNKNOWN;
  virgin = false;
  initialTangentValid = record != 0;
  initialTangentLate = false;
  this->getInitialTangent();
    
  return res;
}

// Ladruno WP-192 -- the section's own scratch (array and the function-scope work
// vectors) is thread_local, its resultants are its own (WP-308), so the answer is
// the layers'.
bool
LayeredShellFiberSection::ladrunoThreadSafeUpdate(void) const
{
  return threadUpdate;   // Ladruno WP-1797: see askLayers
}

bool
LayeredShellFiberSection::ladrunoThreadSafeForm(void) const
{
  return threadForm;
}
