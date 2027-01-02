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
// $Date: 2012-05-21 23:49:46 $
// $Source: /usr/local/cvs/OpenSees/SRC/material/section/LayeredShellFiberSection.h,v $

// Yuli Huang (yulihuang@gmail.com) & Xinzheng Lu (luxz@tsinghua.edu.cn)
//
// Layered Shell Section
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
#include <NDMaterial.h>

#include <SectionForceDeformation.h>


class LayeredShellFiberSection : public SectionForceDeformation{

//-------------------Declarations-------------------------------

  public : 

    //null constructor
    LayeredShellFiberSection( ) ;

    //full constructor
    LayeredShellFiberSection(   int tag, 
                                int iLayers, 
                                double *thickness, 
                                NDMaterial **fibers );

    const char *getClassType(void) const {return "LayeredShellFiberSection";};

    //destructor
    virtual ~LayeredShellFiberSection( ) ;

    //make a clone of this material
    SectionForceDeformation *getCopy( ) ;
    // Ladruno WP-192: threaded element loops opt-in (all layers must agree).
    bool ladrunoThreadSafeUpdate(void) const;
    bool ladrunoThreadSafeForm(void) const;
    // Ladruno WP-1797: getInitialTangent is one matrix by itself (below), the rest is what the layers promise
    bool ladrunoResponseStored(void) const { return cacheEnabled; }

    //mass per unit area
    double getRho() ;

    //send back order of strain in vector form
    int getOrder( ) const ;

    Response *setResponse(const char **argv, int argc, OPS_Stream &s);
    int getResponse(int responseID, Information &info);

    // parameters
    int setParameter(const char** argv, int argc, Parameter& param);
    int updateParameter(int parameterID, Information& info);
    int setLayerParameter(const char** argv, int argc, Parameter& param);   // Ladruno WP-1797: setParameter as it was

    //send back order of strain in vector form
    const ID& getType( ) ;

    //swap history variables
    int commitState( ) ; 

    //revert to last saved state
    int revertToLastCommit( ) ;

    //revert to start
    int revertToStart( ) ;

    //get the strain and integrate plasticity equations
    int setTrialSectionDeformation( const Vector &strain_from_element ) ;

    //send back the strain
    const Vector& getSectionDeformation( ) ;

    //send back the stress 
    const Vector& getStressResultant( ) ;

    //send back the tangent 
    const Matrix& getSectionTangent( ) ;

    //send back the initial tangent 
    const Matrix& getInitialTangent( ) ;   // Ladruno WP-1499: it was the current one (#1331)

    //print out data
    void Print( OPS_Stream &s, int flag ) ;

    int sendSelf(int commitTag, Channel &theChannel);
    int recvSelf(int commitTag, Channel &theChannel, FEM_ObjectBroker &theBroker);


  private :

    int nLayers;
    //quadrature data
    double *sg;
    double *wg;

    double h ; //plate thickness

    NDMaterial **theFibers;  //pointers to the materials (fibers)

    Vector strainResultant ;

    // Ladruno WP-1797: the state is the committed strain, the strain that is shown and the layers; the rest is made from them
    enum LayerStrain { GIVEN, OWED, REFUSED, UNKNOWN };   // the strain that is shown: given to the layers, to be given when
    LayerStrain layerStrain = GIVEN;             // somebody asks (after a revert or a restore), not finite and never given, or
    Vector strainCommit ;                        // 0 because an old record does not say it: the layers answer as they came back
    bool strainCommitKnown = true;
    bool virgin = true;                          // no layer has had a strain or a parameter yet
    int strainLayers(void);
    void giveOwedStrain(void);

    // Ladruno WP-308: per-instance stress resultant and tangent, cached for
    // the current trial state. The element reads them several times per state
    // (residual, tangent, the -drillingNL initial tangent, the betaKc commit)
    // and every read used to re-run the layer loop (getTangent of each layer:
    // a plane-stress condensation per concrete layer). The cache is dropped
    // by every call that can change a layer's state (setTrial, commit, revert,
    // recvSelf, parameters). It is on only if every layer says that its answers
    // are stored (Material::ladrunoResponseStored): updateMaterialStage calls setParameter
    // on ONE element of the domain, the other soils read the new stage when asked.
    // WP-1797: a parameter updates a layer directly, so the section adds itself to the
    // Parameter behind its layers and hears of every update. It was off for good before.
    double stressResultantData[8];
    double tangentData[64];
    Vector stressResultant ;
    Matrix tangent ;
    bool stressResultantValid = false;
    bool tangentValid = false;
    bool cacheEnabled = false;
    bool threadUpdate = false, threadForm = false;   // Ladruno WP-1797: what the layers say about threads, under the same rule
    // Ladruno WP-1499: the initial tangent. WP-1797: made from the virgin layers when the section is built, copied and
    // sent with it: some laws can only give the current one later. Made again only after a parameter.
    double initialTangentData[64];
    Matrix initialTangent ;
    bool initialTangentValid = false;
    bool initialTangentLate = false;   // those laws have none (0 or nan) before a strain: it is made when the first one comes
    void formLateInitialTangent(void);
    void formTangent(Matrix &tangent, bool initial);
    bool addDirectStress(NDMaterial *layer, double z, double weight);   // Ladruno WP-1797: what the loops do, for two kinds of layer
    bool addDirectTangent(NDMaterial *layer, double z, double weight, Matrix &tangent);
    void invalidateCache(void) { stressResultantValid = false; tangentValid = false; }
    void askLayers(void);
    enum { RECORD_WITH_STATE = 1, RECORD_WITHOUT_STRAIN = 2 };   // Ladruno WP-1797: third number of the record. 0: a build before it

    static thread_local ID array ;     // Ladruno WP-192

} ; //end of LayeredShellFiberSection declarations





