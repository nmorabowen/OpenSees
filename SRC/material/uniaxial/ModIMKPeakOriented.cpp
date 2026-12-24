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
// $Date: 2009/03/05 00:52:38 $
// $Source: /usr/local/cvs/OpenSees/SRC/material/uniaxial/ModIMKPeakOriented.cpp,v $
                                                                       
// Written: Dimitrios G. Lignos, PhD, Assistant Professor, McGill University
// Created: February, 2011
// Revision: A
//
//**********************************************************************
// Adapted by: Filipe Ribeiro and Andre Barbosa, Sep 20th 2013
// Oregon State University, OR, USA
//**********************************************************************
//
// Description: This file contains the class implementation for ModIMKPeakOriented Model

#include <math.h>
#include <string.h>

#include <elementAPI.h>
#include <ModIMKPeakOriented.h>
#include <Vector.h>
#include <Channel.h>
#include <MaterialResponse.h>

#include <OPS_Globals.h>

static int numModIMKPeakOrientedMaterials = 0;

void *
OPS_ModIMKPeakOriented()
{
  if (numModIMKPeakOrientedMaterials == 0) {
    numModIMKPeakOrientedMaterials++;
    opserr << "WARNING: DO NOT USE THE \"ModIMKPeakOriented\" MATERIAL, IT HAS BEEN REPLACED. Use \"IMKPeakOriented\" or \"HystereticSM\" INSTEAD.\n";    
  }
 
  // Pointer to a uniaxial material that will be returned
  UniaxialMaterial *theMaterial = 0;
 
  int    iData[1];
  double dData[24];			// Updated: Filipe Ribeiro and Andre Barbosa      
  int numData = 1;
  // Check tag
  if (OPS_GetIntInput(&numData, iData) != 0) {
    opserr << "WARNING invalid uniaxialMaterial  ModIMKPeakOriented tag" << endln;
    return 0;
  }
 
  // Ladruno: parse 23 required doubles + optional [nFactor] + optional [-implex]
  int remArgs = OPS_GetNumRemainingInputArgs();
  if (remArgs < 23) {
    opserr << "Invalid Args want: uniaxialMaterial ModIMKPeakOriented tag? Ke?, alfaPos?, alfaNeg?, My_pos?, My_neg? ";
    opserr << "Ls?, Ld?, La?, Lk?, Cs?, Cd?, Ca?, Ck?, thetaPpos?, thetaPneg?, thetaPCpos?, thetaPCneg? ";
    opserr << "ResfacPos?, ResfacNeg?, fracDispPos?, fracDispNeg?, DPos?, DNeg?, <nFactor?> <-implex> <-implexDt step|pseudo>\n";
    return 0;
  }

  numData = 23;
  if (OPS_GetDoubleInput(&numData, dData) != 0) {
    opserr << "Invalid Args want: uniaxialMaterial ModIMKPeakOriented tag? Ke?, alfaPos?, alfaNeg?, My_pos?, My_neg? ";
    opserr << "Ls?, Ld?, La?, Lk?, Cs?, Cd?, Ca?, Ck?, thetaPpos?, thetaPneg?, thetaPCpos?, thetaPCneg? ";
    opserr << "ResfacPos?, ResfacNeg?, fracDispPos?, fracDispNeg?, DPos?, DNeg?, <nFactor?> <-implex> <-implexDt step|pseudo>\n";
    return 0;
  }

  bool hasNFactor = false;
  double nFactorVal = 0.0;
  bool useImplex = false;
  int implexClock = LadrunoImplexClock::STEP; // Ladruno WP-217

  while (OPS_GetNumRemainingInputArgs() > 0) {
    char optBuf[64];
    const char *opt = OPS_GetStringFromAll(optBuf, sizeof(optBuf));
    if (opt != 0 && (strcmp(opt, "-implex") == 0 || strcmp(opt, "-IMPLEX") == 0)) {
      useImplex = true;
    } else if (opt != 0 && strcmp(opt, "-implexDt") == 0) { // Ladruno WP-217
      char srcBuf[16];
      const char *src = (OPS_GetNumRemainingInputArgs() > 0) ? OPS_GetStringFromAll(srcBuf, sizeof(srcBuf)) : 0;
      if (!LadrunoImplexClock::parse(src, implexClock)) {
        opserr << "WARNING ModIMKPeakOriented: -implexDt needs step or pseudo\n";
        return 0;
      }
    } else if (!hasNFactor) {
      OPS_ResetCurrentInputArg(-1);
      int one = 1;
      if (OPS_GetDoubleInput(&one, &nFactorVal) != 0) {
        opserr << "WARNING ModIMKPeakOriented: unknown option or invalid nFactor\n";
        return 0;
      }
      hasNFactor = true;
    } else {
      opserr << "WARNING ModIMKPeakOriented: unknown option '" << (opt ? opt : "") << "'\n";
      return 0;
    }
  }

  if (!hasNFactor) {
    theMaterial = new ModIMKPeakOriented(iData[0], 
					     dData[0], dData[1], dData[2], dData[3],
					     dData[4], dData[5], dData[6], dData[7],
					     dData[8], dData[9], dData[10], dData[11],
					     dData[12], dData[13], dData[14], dData[15],
					     dData[16], dData[17], dData[18], dData[19],
					     dData[20], dData[21], dData[22], useImplex);
  } else {
    theMaterial = new ModIMKPeakOriented(iData[0],
                            dData[0], dData[1], dData[2], dData[3], dData[4],
                            dData[5], dData[6], dData[7], dData[8], dData[9],
                            dData[10], dData[11], dData[12], dData[13], dData[14],
                            dData[15], dData[16], dData[17], dData[18], dData[19],
                            dData[20], dData[21], dData[22], nFactorVal, useImplex);
  }
		
		
  if (theMaterial == 0) {
    opserr << "WARNING could not create uniaxialMaterial of type ModIMKPeakOriented Material\n";
    return 0;
  }
 
  ((ModIMKPeakOriented *)theMaterial)->setImplexClock(implexClock); // Ladruno WP-217
  return theMaterial;
}


// if nFactor is assigned							// Updated: Filipe Ribeiro and Andre Barbosa
ModIMKPeakOriented::ModIMKPeakOriented(int tag, double Ke0, double alfanPos, double alfanNeg, double my_pos, double my_neg,		// Updated: Filipe Ribeiro and Andre Barbosa
				       double ls, double ld, double la, double lk, double cs, double cd, double ca, double ck,
				       double thetaPpos, double thetaPneg, double thetaPCpos, double thetaPCneg,
				       double resfacPos, double resfacNeg, double fracDispPos, double fracDispNeg,
				       double dPos, double dNeg, double NFactor, bool useImplex)
 :UniaxialMaterial(tag,MAT_TAG_ModIMKPeakOriented), Ke0(Ke0), AlfanPos(alfanPos), AlfanNeg(alfanNeg), My_pos(my_pos), My_neg(my_neg), 
  Ls(ls), Ld(ld), La(la), Lk(lk), Cs(cs), Cd(cd), Ca(ca), Ck(ck),ThetaPpos(thetaPpos), ThetaPneg(thetaPneg), 
  ThetaPCpos(thetaPCpos), ThetaPCneg(thetaPCneg), ResfacPos(resfacPos), ResfacNeg(resfacNeg), 
  FracDispPos(fracDispPos), FracDispNeg(fracDispNeg),DPos(dPos), DNeg(dNeg), nFactor(NFactor),
  useImplex_(useImplex), dU_prev_(0.0), fP_imp_(0.0), Tangent_imp_(0.0), dtime_n_commit_(0.0)		// Updated: Filipe Ribeiro and Andre Barbosa // Ladruno
{
  // Initialize Variables by Calling revertToStart function
  this->revertToStart();	
  Tangent = Ke;
  Tangent_imp_ = Ke;
}

// if nFactor is NOT assigned											// Updated: Filipe Ribeiro and Andre Barbosa
ModIMKPeakOriented::ModIMKPeakOriented(int tag, double Ke0, double alfanPos, double alfanNeg, double my_pos, double my_neg,		// Updated: Filipe Ribeiro and Andre Barbosa
				       double ls, double ld, double la, double lk, double cs, double cd, double ca, double ck,
				       double thetaPpos, double thetaPneg, double thetaPCpos, double thetaPCneg,
				       double resfacPos, double resfacNeg, double fracDispPos, double fracDispNeg,
				       double dPos, double dNeg, bool useImplex)
 :UniaxialMaterial(tag,MAT_TAG_ModIMKPeakOriented), Ke0(Ke0), AlfanPos(alfanPos), AlfanNeg(alfanNeg), My_pos(my_pos), My_neg(my_neg), 
  Ls(ls), Ld(ld), La(la), Lk(lk), Cs(cs), Cd(cd), Ca(ca), Ck(ck),ThetaPpos(thetaPpos), ThetaPneg(thetaPneg), 
  ThetaPCpos(thetaPCpos), ThetaPCneg(thetaPCneg), ResfacPos(resfacPos), ResfacNeg(resfacNeg), 
  FracDispPos(fracDispPos), FracDispNeg(fracDispNeg),DPos(dPos), DNeg(dNeg), nFactor(0.0),
  useImplex_(useImplex), dU_prev_(0.0), fP_imp_(0.0), Tangent_imp_(0.0), dtime_n_commit_(0.0)		// Updated: Filipe Ribeiro and Andre Barbosa // Ladruno
{
  // Initialize Variables by Calling revertToStart function
  this->revertToStart();
  Tangent = Ke;
  Tangent_imp_ = Ke;
}

ModIMKPeakOriented::ModIMKPeakOriented()
:UniaxialMaterial(0,MAT_TAG_ModIMKPeakOriented),
Ke0(0.0), AlfanPos(0.0), AlfanNeg(0.0), My_pos(0.0), My_neg(0.0), Ls(0.0), Ld(0.0), La(0.0), Lk(0.0),		// Updated: Filipe Ribeiro and Andre Barbosa
Cs(0.0), Cd(0.0), Ca(0.0), Ck(0.0), ThetaPpos(0.0), ThetaPneg(0.0), 
ThetaPCpos(0.0), ThetaPCneg(0.0), ResfacPos(0.0), ResfacNeg(0.0), 
FracDispPos(0.0), FracDispNeg(0.0), DPos(0.0), DNeg(0.0), nFactor(0.0),
useImplex_(false), dU_prev_(0.0), fP_imp_(0.0), Tangent_imp_(0.0), dtime_n_commit_(0.0)     // Updated: Filipe Ribeiro and Andre Barbosa // Ladruno
{
  // Initialize Variables by Calling revertToStart function
  this->revertToStart();
  Tangent = Ke;
  Tangent_imp_ = Ke;
}

ModIMKPeakOriented::~ModIMKPeakOriented()
{
  // does nothing
}

int
ModIMKPeakOriented::setTrialStrain(double strain, double strainRate)
{
  //all variables to the last commit state
 
  LadrunoImplexClock keepClock = implexClock_; // Ladruno WP-217: this revert is not a retry
  this->revertToLastCommit();
  implexClock_ = keepClock;
 
  double f,d,deltaD;
 
  d  = strain;
 
  // Determine change in deformation from last converged state
  deltaD = d - dP;
 
  // added by DL 04/22/2013
 
  flagdeg = 0;
  if (fabs(deltaD) < 1.0e-18 && strain != 0.0 && commitCalledOnce == 1) {		// Updated: Filipe Ribeiro and Andre Barbosa
    double k0 = (CKe > 0.0) ? CKe : Ke0 * (1.0 + nFactor);
    if (k0 <= 0.0) k0 = 1.0;
    double k_imp_c = (Ckon == 0) ? k0 : Ctangent;
    if (useImplex_) { // Ladruno: IMPL-EX zero-increment consistency
      double time_factor = implexClock_.factor(dtime_n_commit_); // Ladruno WP-217: frozen per step
      double dU_expl = time_factor * dU_prev_;
      fP_imp_ = CfP;
      Tangent_imp_ = k_imp_c;
      fP = CfP + (k_imp_c - k0) * dU_expl;
      Tangent = k0;
    } else {
      fP = CfP + k_imp_c * deltaD;
      fP_imp_ = fP;
      Tangent = k_imp_c;
      Tangent_imp_ = k_imp_c;
    }
    return 0;
  }
 
  // Initialize parameters in the first cycle
  if (kon==0) {
  
    // Amplify the elastic stiffness in case n>0
    Ke = Ke0*(1 + nFactor);  // Updated: Filipe Ribeiro and Andre Barbosa
   
	//Compute strain hardening ratios (Ibarra & Krawinkler, 2005)
	AlfaNeg=AlfanNeg/(1+nFactor*(1-AlfanNeg));  // Updated: Filipe Ribeiro and Andre Barbosa
    AlfaPos=AlfanPos/(1+nFactor*(1-AlfanPos));  // Updated: Filipe Ribeiro and Andre Barbosa
   
    // strain hardening range
    ekhardPos = Ke * AlfaPos;
    ekhardNeg = Ke * AlfaNeg;
   
    // Reference Energy Capacity based on Lignos (2008)
    Enrgts = Ls * My_pos;
    Enrgtk = 2.0 * Lk * My_pos;
    Enrgta = La * My_pos;
    Enrgtd = Ld * My_pos;
   
    Enrgtot = 0.0;
    Enrgc = 0.0;
   
    dmax = My_pos/Ke;
    dmin = My_neg/Ke;
   
    ekP = Ke;
    ekunload = Ke;
    ekexcurs = Ke;
   
    fyPos = My_pos;
    fyNeg = My_neg;
   
    cpPos = My_pos/Ke + ThetaPpos;
    cpNeg = My_neg/Ke + (-ThetaPneg);
   
    // Capping Point
    fPeakPos = My_pos + ekhardPos * (ThetaPpos);
    fPeakNeg = My_neg + ekhardNeg * (-ThetaPneg);
   
    // Capping Slope (according to Ibarra & Krawinkler 2005)		// Updated: Filipe Ribeiro and Andre Barbosa
    capSlopePos = -fPeakPos/(ThetaPCpos * Ke0);						// Updated: Filipe Ribeiro and Andre Barbosa
	capSlopePos = capSlopePos/(1+nFactor*(1- capSlopePos));			// Updated: Filipe Ribeiro and Andre Barbosa
    capSlopeNeg =  fPeakNeg/(ThetaPCneg * Ke0);						// Updated: Filipe Ribeiro and Andre Barbosa
	capSlopeNeg = capSlopeNeg/(1+nFactor*(1- capSlopeNeg));	
   
    //Reference Point for Cyclic Deterioration
   
    fCapRefPos = -capSlopePos * Ke * (ThetaPpos + My_pos/Ke) + fPeakPos;
    fCapRefNeg = -capSlopeNeg * Ke * (-ThetaPneg + My_neg/Ke) + fPeakNeg;
   
    fmin = My_neg;
    fmax = My_pos;
   
    flagdeg = 0;
    flagStop = 0;     // if deformation exceeds theta_u for +/- loading direction f = 0;
   
    dlstNeg = My_neg/Ke;
    dlstPos = My_pos/Ke;
   
    flstNeg = My_neg;
    flstPos = My_pos;
    Tangent = Ke;
   
    ek = 0.0;
    sp = 0.0;
    fP = 0.0;
    sn = 0.0;
    f = 0.0;
   
    Unl = 1;
   
    RSE = 0.0;
	
	prodBeta=1.0;				// Updated: Filipe Ribeiro and Andre Barbosa 
   
    if(deltaD >= 0.0){
      kon = 1;
    } else{
      kon = 2;
    }
  }
 
 
  // After the first step              
  if(flagStop == 0){
   
    if (deltaD >= 0.0){
     
      if (kon==2){     
        kon = 1;       
        Unl = 0;
       
        RSE = 0.5 * fP * fP / ekunload;
        double a2 = Enrgtk-(Enrgtot-RSE);
        double betak;
       
        if(a2 < 0.0 && Enrgtk != 0.0){
          flagStop = 1;
        }
       
        if(Lk != 0.0){
          betak = pow((Enrgc-RSE)/(Enrgtk-(Enrgtot-RSE)),Ck);
          
		  if(((Enrgtot-RSE)>=Enrgtk)) {				// Updated: Filipe Ribeiro and Andre Barbosa	
			betak = 1.0;
		  }										// Updated: Filipe Ribeiro and Andre Barbosa

		  	ekunload = Ke*((prodBeta*(1.0-betak))/(1+nFactor*(1-(prodBeta*(1.0-betak)))));			// Updated: Filipe Ribeiro and Andre Barbosa

          // Ladruno WP-317: betak passes 1 when a half cycle spends more than the capacity left. No
          // stiffness is left then, and never one below 0, along which the force would grow.
          if(ekunload < 0.0){
            ekunload = 0.0;
          }

			//compute prodBeta for next iteration
			prodBeta=prodBeta*(1-betak);			// Updated: Filipe Ribeiro and Andre Barbosa
    
          if(ekunload <= ekhardNeg || ekunload <= 0.0){ // Ladruno WP-317: 0 too
            flagStop = 1;
          }            
        }
       
        //  determination of sn according to the hysteresis status        
       
        // Ladruno WP-317: at fP = 0 too (this side has lost its strength): the zero crossing is dP itself.
        // Upstream kept the old sn there, far ahead, and d<=sn below followed ekunload up to it.
        if(fP <= 0.0){
         
          double tst = (fP == 0.0) ? dP : dP-fP/ekunload;
         
          if(fabs(dmax-My_pos/Ke)>=1.e-10 && fabs(tst) <= 1.e-10){
           
            sn = 1.e-9;
           
          } else {
            sn = tst;
          }
        }
        if(fabs(dmin - dP) <= 1.e-10){
          sp = sn + 1.e-10;
        }
      } // if kon = 2

      // Ladruno WP-317: a force that is already positive has its zero crossing behind it. An sn still ahead
      // is an old one (the envelope was reached before it), and the force would pass fmax on the way there.
      if(fP > 0.0 && sn-dP > 1.e-10 && ekunload > 0.0){
        sn = dP-fP/ekunload;
        if(fabs(sn) <= 1.e-10) sn = 1.e-9; // 0 means no crossing yet, as above
      }
     
      //        LOADING
     
      //     Push envelope
     
      if (d>=dmax){
        envelPosCap2(fyPos,AlfaPos,capSlopePos,cpPos,d, f, ek, Ke, My_pos, ResfacPos,FracDispPos, flagStop);
        dmax = d;
        fmax = f;
        dlstPos = dmax+1.e-10;
        flstPos = f;
       
      } else if (fabs(sn)>1.e-10){
       
        envelPosCap2 (fyPos,AlfaPos,capSlopePos,cpPos,dmax,fmax, ek, Ke, My_pos, ResfacPos,FracDispPos, flagStop);
       
        if ( d <= sn){
          ek = ekunload;
          f  = fP+ek*deltaD;
         
          if(Unl == 0 && fabs(ek-ekP) > 1.e-10 && dP != dmin){
            dlstNeg = dP;
            flstNeg = fP;
          }
          //    If d>sn,        
        } else {
          ek = fmax/(dmax-sn);
          double f2 = ek*(d-sn);
         
          if(dlstPos > sn && dlstPos < dmax){
           
            double ekc = flstPos/(dlstPos-sn);
           
            if(ekc>ek && flstPos < fmax){
             
              if(d < dlstPos){
                ek = flstPos/(dlstPos-sn);
                f2 = ek*(d-sn);
               
              } else {
               
                ek = (fmax-flstPos)/(dmax-dlstPos);
                f2 = flstPos+ek*(d-dlstPos);
              }
            }
          }
         
          double f1 = fP+ekunload*deltaD;
         
          //f = min(f1,f2);
          if (f1 < f2) {
            f = f1;
           
          } else {
           
            f = f2;
          }
         
          if (fabs(f-f1)<1.e-10) {
            ek=ekunload;
          }
                                       
        }
       
      } else {                                                 
        if (d > 0.0) {
          envelPosCap2(fyPos,AlfaPos,capSlopePos,cpPos,d, f, ek, Ke, My_pos, ResfacPos,FracDispPos, flagStop); 
        } else {       
          envelNegCap2(fyNeg,AlfaNeg,capSlopeNeg,cpNeg, d, f, ek, Ke, My_neg, ResfacNeg,-FracDispNeg, flagStop);       
        }
                               
      }
     
      // if deltaD < 0
    } else {
      if (kon == 1) {
        kon = 2;
        Unl = 0;
       
        RSE = 0.5 * fP * fP/ekunload;                                          
        double a2 = Enrgtk-(Enrgtot-RSE);
       
       
        if(Lk!= 0.0 ){
          double betak = pow((Enrgc-RSE)/(Enrgtk-(Enrgtot-RSE)),Ck);
          
		  if(((Enrgtot-RSE)>=Enrgtk)) {					// Updated: Filipe Ribeiro and Andre Barbosa
			betak = 1.0;
		  }												// Updated: Filipe Ribeiro and Andre Barbosa

			ekunload = Ke*((prodBeta*(1.0-betak))/(1+nFactor*(1-(prodBeta*(1-betak)))));		// Updated: Filipe Ribeiro and Andre Barbosa

          // Ladruno WP-317: as on the loading side, never a stiffness below 0.
          if(ekunload < 0.0){
            ekunload = 0.0;
          }
       
			//compute prodBeta for next iteration
			prodBeta=prodBeta*(1-betak);			// Updated: Filipe Ribeiro and Andre Barbosa

          if(ekunload<= ekhardPos || ekunload <= 0.0){ // Ladruno WP-317: 0 too
            flagStop=1;
          }          
        }
       
        //              Determination of sn according to the hysteresis status
       
        // Ladruno WP-317: at fP = 0 too (this side has lost its strength): the zero crossing is dP itself.
        // Upstream kept the old sp there, far below, and d>=sp below followed ekunload down to it.
        if(fP >= 0.0) {
         
          double tst = (fP == 0.0) ? dP : dP-fP/ekunload;
          if(fabs(dmin-My_neg/Ke)>=1.e-10 && fabs(tst) <= 1.e-10){
            sp = 1.e-9;
          } else {
            sp = tst;
          }
        }
        if(fabs(dmax-dP) <=1.e-10){
          sn = sp-1.e-10;
        }
       
      } // kon = 1

      // Ladruno WP-317: a force that is already negative has its zero crossing behind it. An sp still ahead
      // is an old one (the envelope was reached before it), and the force would pass fmin on the way there.
      if(fP < 0.0 && dP-sp > 1.e-10 && ekunload > 0.0){
        sp = dP-fP/ekunload;
        if(fabs(sp) <= 1.e-10) sp = 1.e-9; // 0 means no crossing yet, as above
      }
     
      //        UNLOADING
     
      //  Push envelope                                        
      if (d <= dmin){
        envelNegCap2 (fyNeg,AlfaNeg,capSlopeNeg,cpNeg,d, f, ek, Ke, My_neg, ResfacNeg,-FracDispNeg, flagStop);
        dmin = d;
        fmin = f;
        dlstNeg = dmin - 1.e-10;
        flstNeg = f;
       
      } else if (fabs(sp) > 1.e-10){
        envelNegCap2 (fyNeg,AlfaNeg,capSlopeNeg,cpNeg, dmin, fmin, ek, Ke, My_neg, ResfacNeg,-FracDispNeg, flagStop);
       
        if ( d >= sp ){
         
          ek = ekunload;
          f = fP+ek*deltaD;
         
          if(Unl==0 && fabs(ek-ekP) > 1.e-10 && dP != dmax){
            dlstPos = dP;      
            flstPos = fP;
          }
        } else {
         
          ek = fmin/(dmin-sp);
          double f2 = ek * (d-sp);
         
          if(dlstNeg < sp && dlstNeg > dmin){
           
            double ekc = flstNeg/(dlstNeg-sp);
           
            if(ekc > ek && flstNeg > fmin){
             
              if(d > dlstNeg) {  
               
                ek = flstNeg/(dlstNeg-sp);
                f2 = ek*(d-sp);
               
              } else {
               
                ek = (fmin-flstNeg)/(dmin-dlstNeg);                                                            
                f2 = flstNeg+ek*(d-dlstNeg);                                                   
              }
            }                                  
          }
         
          double f1 = fP+ekunload*deltaD;
          // f=max(f1,f2);
          if (f1>f2) {
            f=f1;
          } else {
            f=f2;
          }
         
          if (fabs(f-f1) < 1.e-10){
            ek=ekunload;
          }
        }
       
       
      } else {
       
        if (d > 0.0){
          envelPosCap2 (fyPos,AlfaPos,capSlopePos,cpPos,d, f, ek, Ke, My_pos, ResfacPos ,FracDispPos, flagStop);
        } else {
          envelNegCap2 (fyNeg,AlfaNeg,capSlopeNeg,cpNeg,d, f, ek, Ke, My_neg, ResfacNeg ,-FracDispNeg, flagStop);
        }
      }
     
    }
   
    //Energy Computations
   
    double Enrgi = 0.0;
   
    Enrgi = 0.5 * (f+fP) * deltaD;
    Enrgc = Enrgc + Enrgi;
    Enrgtot = Enrgtot + Enrgi;
    RSE = 0.5*f*f/ekunload;
   
    // Added by DL, 04/22/2013
   
    if((f*fP<0.0)) {
      if(((fP>0.0)&&(dmax>(fyPos/Ke)))||((fP<0.0)&&(dmin<(fyNeg/Ke)))) {
        flagdeg = 1;           
        //interup = 1;
      }
    }  
   
    //  UPDATING OF DETERIORATION PARAMETERS ----------------------------
   
    // Check the remaining capacity of the system
    double betas = 0.0;
    double betaa = 0.0;
    double betac = 0.0;
   
    if(flagdeg == 1){		//this cycle was reformulated // Filipe Ribeiro and Andre Barbosa
      if (Ls != 0.0 && Enrgts != 0.0) {
        if (Enrgtot >= Enrgts) {
          betas = 1.0;
        } else {
          betas = pow(Enrgc / (Enrgts - Enrgtot), Cs);
          if (fabs(betas) >= 1.0) {
            betas = 1.0;
          }
        }
      } else {
        betas = 0.0;
      }

      if (La != 0.0 && Enrgta != 0.0) {
        if (Enrgtot >= Enrgta) {
          betaa = 1.0;
        } else {
          betaa = pow(Enrgc / (Enrgta - Enrgtot), Ca);
          if (fabs(betaa) >= 1.0) {
            betaa = 1.0;
          }
        }
      } else {
        betaa = 0.0;
      }

      if (Ld != 0.0 && Enrgtd != 0.0) {
        if (Enrgtot >= Enrgtd) {
          betac = 1.0;
        } else {
          betac = pow(Enrgc / (Enrgtd - Enrgtot), Cd);
          if (fabs(betac) >= 1.0) {
            betac = 1.0;
          }
        }
      } else {
        betac = 0.0;
      }
   
    //  Update values for the next half cycle
    ekexcurs = ekunload;
    Enrgc = 0.0;
    //  Deteriorate parameters for the next half cycle
   
    // if(deltaD > 0.0 && f > 0.0 || deltaD < 0.0 && f >=0.0 && d <=sp) {
    if(deltaD < 0.0 ) {                
      fyNeg = fyNeg*(1.0-betas*DNeg);                  
      
	  //change the strain hardening ratio				// Updated: Filipe Ribeiro and Andre Barbosa
        //1st - recover the strain hardening ratio of the member       
	    AlfaNeg=AlfaNeg*(1+nFactor)/(1+nFactor*AlfaNeg);            
	    //2nd - apply the redution to the ratio of the member          
	    AlfaNeg=AlfaNeg*(1.0-betas*DNeg);	
		//3rd - recompute the strain hardening ratio (updated) 
		AlfaNeg=(AlfaNeg)/(1+nFactor*(1-AlfaNeg));	 // Updated: Filipe Ribeiro and Andre Barbosa
      			   
      fCapRefNeg=fCapRefNeg*(1.0-betac*DNeg);
	  // dmin = dmin*(1.0+betaa);
	  
	  // Auxiliary envelope curve for the real member			// Updated: Filipe Ribeiro and Andre Barbosa
	  double dCap1NegOrig=fCapRefNeg/(Ke0-capSlopeNeg*(1+nFactor)/(1+nFactor*capSlopeNeg)*Ke0);
      double dCap2NegOrig=(fCapRefNeg+AlfaNeg*(1+nFactor)/(1+nFactor*AlfaNeg)*Ke0*fyNeg/Ke0-fyNeg)/(AlfaNeg*(1+nFactor)/(1+nFactor*AlfaNeg)*Ke0-capSlopeNeg*(1+nFactor)/(1+nFactor*capSlopeNeg)*Ke0);
      // cpNeg=min(dCap1Neg,dCap2Neg);
      //double fCapNeg = fCapRefNeg + capSlopeNeg*Ke*cpNeg;
      double cpNegOrig=0.0;
      if (dCap1NegOrig < dCap2NegOrig){
        cpNegOrig = dCap1NegOrig;
      } else {
        cpNegOrig = dCap2NegOrig;
      }
	  //end												// Updated: Filipe Ribeiro and Andre Barbosa

	  //change the minimum displacement				// Updated: Filipe Ribeiro and Andre Barbosa
      if (Ke>Ke0) { //if nFactor>0
		  //1st - recover dmin of the member
		  dmin = dmin+fmin/Ke0;
		  //2nd - update dmin
          dmin = dmin*(1.0+betaa);
		  //3rd - compute moment on the dmax point in the next cycle (through the member envelope curve)
		  double ek0;
		  double fNegOrig;
		  envelNegCap2 (fyNeg,AlfaNeg*(1+nFactor)/(1+nFactor*AlfaNeg),capSlopeNeg*(1+nFactor)/(1+nFactor*capSlopeNeg), cpNegOrig, dmin, fNegOrig, ek0, Ke0, My_neg, ResfacNeg,-FracDispNeg, flagStop);
		  //4th - recompute zero-length's dmin
		  dmin = dmin-fNegOrig/Ke0;
		  } else {
	      dmin = dmin*(1.0+betaa);
	  }										// Updated: Filipe Ribeiro and Andre Barbosa
     
      double dyNeg = fyNeg/Ke;
      ekhardNeg=AlfaNeg*Ke;
     
      double dCap1Neg=fCapRefNeg/(Ke-capSlopeNeg*Ke);
      double dCap2Neg=(fCapRefNeg+ekhardNeg*dyNeg-fyNeg)/(ekhardNeg-capSlopeNeg*Ke);
      // cpNeg=min(dCap1Neg,dCap2Neg);
      //double fCapNeg = fCapRefNeg + capSlopeNeg*Ke*cpNeg;
     
      if (dCap1Neg < dCap2Neg){
        cpNeg = dCap1Neg;
      } else {
        cpNeg = dCap2Neg;
      }
     
    } else { //else if (deltaD < 0.0 && f < 0.0 || deltaD > 0.0 && f <=0.0 && d >= sn) {
     
      fyPos = fyPos*(1.0-betas*DPos);
      
	  //change the strain hardening ratio					// Updated: Filipe Ribeiro and Andre Barbosa
        //1st - recover the strain hardening ratio of the member        
	    AlfaPos=AlfaPos*(1+nFactor)/(1+nFactor*AlfaPos);            
		//2nd - apply the redution to the ratio of the member           
	     AlfaPos=AlfaPos*(1.0-betas*DPos);	
		//3rd - recompute the strain hardening ratio (updated) 
		AlfaPos=(AlfaPos)/(1+nFactor*(1-AlfaPos));		// Updated: Filipe Ribeiro and Andre Barbosa
      
      fCapRefPos=fCapRefPos*(1.0-betac*DPos);
      //dmax = dmax*(1.0+betaa); 
     
	 // Auxiliary envelope curve for the real member			// Updated: Filipe Ribeiro and Andre Barbosa
	  double dCap1PosOrig=fCapRefPos/(Ke0-capSlopePos*(1+nFactor)/(1+nFactor*capSlopePos)*Ke0);
      double dCap2PosOrig=(fCapRefPos+AlfaPos*(1+nFactor)/(1+nFactor*AlfaPos)*Ke0*fyPos/Ke0-fyPos)/(AlfaPos*(1+nFactor)/(1+nFactor*AlfaPos)*Ke0-capSlopePos*(1+nFactor)/(1+nFactor*capSlopePos)*Ke0);
      double cpPosOrig=0.0;
	  //cpPos=max(dCap1Pos,dCap2Pos);
      //double fCapNeg = fCapRefNeg + capSlopeNeg*Ke*cpNeg;
      if (dCap1PosOrig > dCap2PosOrig){
        cpPosOrig = dCap1PosOrig;
      } else {
        cpPosOrig = dCap2PosOrig;
      }
	  //end													// Updated: Filipe Ribeiro and Andre Barbosa

	  //change the maximum displacement				// Updated: Filipe Ribeiro and Andre Barbosa
      if (Ke>Ke0) { //if nFactor>0
		  //1st - recover dmax of the member
		  dmax = dmax+fmax/Ke0;
		  //2nd - update dmin
          dmax = dmax*(1.0+betaa);
		  //3rd - compute moment on the dmax point in the next cycle (through the member envelope curve)
		  double ek0;
		  double fPosOrig;
		  envelPosCap2(fyPos,AlfaPos*(1+nFactor)/(1+nFactor*AlfaPos),capSlopePos*(1+nFactor)/(1+nFactor*capSlopePos),cpPosOrig,dmax,fPosOrig, ek0, Ke0, My_pos, ResfacPos,FracDispPos, flagStop);
		  //4th - recompute dmin
		  dmax = dmax-fPosOrig/Ke0;
	  } else {
	      dmax = dmax*(1.0+betaa);
	  }										// Updated: Filipe Ribeiro and Andre Barbosa
 
      double dyPos = fyPos/Ke;
      ekhardPos=AlfaPos*Ke;
     
      double dCap1Pos=fCapRefPos/(Ke-capSlopePos*Ke);
      double dCap2Pos=(fCapRefPos+ekhardPos*dyPos-fyPos)/(ekhardPos-capSlopePos*Ke);
     
      //cpPos=max(dCap1Pos,dCap2Pos);
     
      if (dCap1Pos>dCap2Pos) {
        cpPos = dCap1Pos;
      } else {
        cpPos = dCap2Pos;
      }
      //double fCapPos = fCapRefPos + capSlopePos * Ke * cpPos;
    }
	
	}				// this cycle was reformulated // Filipe Ribeiro and Andre Barbosa
   
   
  } else {
    f = 0.0;
    ek = 0.0;
  }
 
   dP = d;
  fP = f;
  ekP = ek;
  Tangent = ek;
  fP_imp_ = fP;
  Tangent_imp_ = Tangent;
  if (useImplex_) { // Ladruno: IMPL-EX explicit linear extrapolation + positive tangent K0
    double k0 = (CKe > 0.0) ? CKe : Ke0 * (1.0 + nFactor);
    if (k0 <= 0.0) k0 = 1.0;
    double k_imp_c = (Ckon == 0) ? k0 : Ctangent;
    double time_factor = implexClock_.factor(dtime_n_commit_); // Ladruno WP-217: frozen per step
    double dU_expl = time_factor * dU_prev_;
    fP = CfP + k0 * deltaD + (k_imp_c - k0) * dU_expl;
    Tangent = k0;
  }
 
  return 0;
}

double ModIMKPeakOriented::getStress(void)
{

  return  (fP);
}

double ModIMKPeakOriented::getTangent(void)
{
  return (Tangent);
}

double ModIMKPeakOriented::getInitialTangent(void)
{
  return (Ke);
}

double ModIMKPeakOriented::getDampTangent(void)
{
  double DTangent = ekP;
  return DTangent;     
}


double ModIMKPeakOriented::getStrain(void)
{
  return dP;
}

double ModIMKPeakOriented::getStrainRate(void)
{
  return 0;
}

int ModIMKPeakOriented::commitState(void)
{
  commitCalledOnce = 1;		// Updated: Filipe Ribeiro and Andre Barbosa
  if (useImplex_) { // Ladruno: commit implicit stress/tangent and record increment
    dU_prev_ = dP - CdP;
    double k0 = (CKe > 0.0) ? CKe : Ke0 * (1.0 + nFactor);
    if (k0 <= 0.0) k0 = 1.0;
    Tangent = k0;
  }
  dtime_n_commit_ = implexClock_.commitDt(); // Ladruno WP-217
  
  Cstrain = dP;
  Cstress = useImplex_ ? fP_imp_ : fP;
  Ctangent = useImplex_ ? Tangent_imp_ : Tangent;
 
  CdP = dP;
  CfP = Cstress;
  Cek = ek;
 
  CUnl = Unl;
  Ckon = kon;
  CflagStop = flagStop;
 
  Cdmax = dmax;
  Cdmin = dmin;
  Cfmax = fmax;
  Cfmin = fmin;
 
  CfyPos = fyPos;
  CfyNeg = fyNeg;
 
  CdlstPos = dlstPos;
  CdlstNeg = dlstNeg;
 
  CflstPos = flstPos;
  CflstNeg = flstNeg;
 
  Csn = sn;
  Csp = sp;
 
  CEnrgc = Enrgc;
  CEnrgtot = Enrgtot;
 
  CEnrgts = Enrgts;
  CEnrgtd = Enrgtd;
  CEnrgtk = Enrgtk;
  CEnrgta = Enrgta;
 
  CfPeakPos = fPeakPos;
  CfPeakNeg = fPeakNeg;
 
  CcapSlopePos = capSlopePos;
  CcapSlopeNeg = capSlopeNeg;
 
  CfCapRefPos = fCapRefPos;
  CfCapRefNeg = fCapRefNeg;
 
  Cekunload = ekunload;
 
  CcpNeg = cpNeg;
  CcpPos = cpPos;
 
  CekhardPos = ekhardPos;
  CekhardNeg = ekhardNeg;
  Cekexcurs = ekexcurs;
  CekP = ekP;
  Cflagdeg = flagdeg;
  CRSE=RSE;

  CKe=Ke;				// Updated: Filipe Ribeiro and Andre Barbosa
  CAlfaNeg=AlfaNeg;		// Updated: Filipe Ribeiro and Andre Barbosa
  CAlfaPos=AlfaPos;		// Updated: Filipe Ribeiro and Andre Barbosa
  CprodBeta=prodBeta;	// Updated: Filipe Ribeiro and Andre Barbosa
  
  return 0;
}

int ModIMKPeakOriented::revertToLastCommit(void)
{
  implexClock_.reopen(); // Ladruno WP-217: a retried step latches its own dt
  dP = Cstrain;
  fP = Cstress;
  Tangent = Ctangent;
 
  dP = CdP;
  fP = CfP;
  ek = Cek;
  fP_imp_ = CfP;
  Tangent_imp_ = Ctangent;
  if (useImplex_) {
    double k0 = (CKe > 0.0) ? CKe : Ke0 * (1.0 + nFactor);
    if (k0 <= 0.0) k0 = 1.0;
    Tangent = k0;
  }
 
  Unl = CUnl;
  kon = Ckon;
  flagStop = CflagStop;
 
  dmax = Cdmax;
  dmin = Cdmin;
  fmax = Cfmax;
  fmin = Cfmin;
 
  fyPos = CfyPos;
  fyNeg = CfyNeg;
 
  dlstPos = CdlstPos;
  dlstNeg = CdlstNeg;
 
  flstPos = CflstPos;
  flstNeg = CflstNeg;
 
  sn = Csn;
  sp = Csp;
 
  // Energy Variables
  Enrgc = CEnrgc;
  Enrgtot = CEnrgtot;
 
  Enrgts = CEnrgts;
  Enrgtd = CEnrgtd;
  Enrgtk = CEnrgtk;
  Enrgta = CEnrgta;
 
  fPeakPos = CfPeakPos;
  fPeakNeg = CfPeakNeg;
 
  capSlopePos = CcapSlopePos;
  capSlopeNeg = CcapSlopeNeg;
 
  fCapRefPos = CfCapRefPos;
  fCapRefNeg = CfCapRefNeg;
 
  ekunload = Cekunload;
 
  cpNeg = CcpNeg;
  cpPos = CcpPos;
 
  ekhardPos = CekhardPos;
  ekhardNeg = CekhardNeg;
  ekexcurs = Cekexcurs;
  ekP = CekP;
  flagdeg = Cflagdeg;
  RSE=CRSE;

  Ke=CKe;      			// Updated: Filipe Ribeiro and Andre Barbosa
  AlfaNeg=CAlfaNeg;		// Updated: Filipe Ribeiro and Andre Barbosa
  AlfaPos=CAlfaPos;		// Updated: Filipe Ribeiro and Andre Barbosa
  prodBeta=CprodBeta;	// Updated: Filipe Ribeiro and Andre Barbosa
  
  return 0;
}

int ModIMKPeakOriented::revertToStart(void)
{
  commitCalledOnce = 0;		// Updated: Filipe Ribeiro and Andre Barbosa
  
  // Initialize state variables
  dP=CdP=0.0;
  fP=CfP=0.0;
  ek=Cek=0.0;
  RSE=CRSE=0.0;
 
  Ke=CKe=Ke0*(1+nFactor);			// Updated: Filipe Ribeiro and Andre Barbosa
 
  Unl=CUnl=1;
  kon=Ckon=0;
  flagStop=CflagStop=0;
 
  dmax = My_pos/Ke;
  dmin = My_neg/Ke;
  fmax = My_pos;
  fmin = My_neg;
 
  fyPos = My_pos;
  fyNeg = My_neg;
 
  dlstPos = My_pos/Ke;
  dlstNeg = My_neg/Ke;
 
  flstPos = My_pos;
  flstNeg = My_neg;
 
  sn=Csn=0.0;
  sp=Csp=0.0;
 
  // Energy Variables
  Enrgc=CEnrgc=0.0;
  Enrgtot=CEnrgtot=0.0;
 
  Enrgts = Ls * My_pos;
  Enrgtd = Ld * My_pos;
  Enrgtk = 2.0 * Lk * My_pos;
  Enrgta = La * My_pos;
 
  fPeakPos = My_pos + ekhardPos * ThetaPpos;
  fPeakNeg = My_neg + ekhardNeg * (-ThetaPneg);
 
  capSlopePos = -fPeakPos/(ThetaPCpos * Ke0);						// Updated: Filipe Ribeiro and Andre Barbosa
  capSlopePos = capSlopePos/(1+nFactor*(1- capSlopePos));			// Updated: Filipe Ribeiro and Andre Barbosa
  capSlopeNeg =  fPeakNeg/(ThetaPCneg * Ke0);						// Updated: Filipe Ribeiro and Andre Barbosa
  capSlopeNeg = capSlopeNeg/(1+nFactor*(1- capSlopeNeg));			// Updated: Filipe Ribeiro and Andre Barbosa
    
  fCapRefPos = -capSlopePos * Ke * (ThetaPpos + My_pos/Ke) + fPeakPos;
  fCapRefNeg = -capSlopeNeg * Ke * (-ThetaPneg + My_neg/Ke) + fPeakNeg;
 
  ekunload = Ke;
 
  cpPos = My_pos/Ke + ThetaPpos;
  cpNeg = My_neg/Ke + (-ThetaPneg);
 
  ekhardPos = Ke * (AlfanPos)/(1+nFactor*(1-AlfanPos));		// Updated: Filipe Ribeiro and Andre Barbosa
  ekhardNeg = Ke * (AlfanNeg)/(1+nFactor*(1-AlfanNeg));		// Updated: Filipe Ribeiro and Andre Barbosa
  ekexcurs = Ke;
  ekP = 0.0;
 
  flagdeg = 0;
 
  Cstrain=0.0;
  Cstress = 0.0;
  Tangent=Ctangent=Ke;
 
  Cdmax = My_pos/Ke;
  Cdmin = My_neg/Ke;
  Cfmax = My_pos;
  Cfmin = My_neg;
 
  CfyPos = My_pos;
  CfyNeg = My_neg;
 
  CdlstPos = My_pos/Ke;
  CdlstNeg = My_neg/Ke;
 
  CflstPos = My_pos;
  CflstNeg = My_neg;
 
  CEnrgts = Ls * My_pos;
  CEnrgtd = Ld * My_pos;
  CEnrgtk = 2.0 * Lk * My_pos;
  CEnrgta = La * My_pos;
 
  CfPeakPos = My_pos + ekhardPos * ThetaPpos;
  CfPeakNeg = My_neg + ekhardNeg * (-ThetaPneg);
 
  CcapSlopePos = -fPeakPos/(ThetaPCpos * Ke0);						// Updated: Filipe Ribeiro and Andre Barbosa
  CcapSlopePos = CcapSlopePos/(1+nFactor*(1- CcapSlopePos));			// Updated: Filipe Ribeiro and Andre Barbosa
  CcapSlopeNeg =  fPeakNeg/(ThetaPCneg * Ke0);						// Updated: Filipe Ribeiro and Andre Barbosa
  CcapSlopeNeg = CcapSlopeNeg/(1+nFactor*(1- CcapSlopeNeg));
 
  CfCapRefPos = -capSlopePos * Ke * (ThetaPpos + My_pos/Ke) + fPeakPos;
  CfCapRefNeg = -capSlopeNeg * Ke * (-ThetaPneg + My_neg/Ke) + fPeakNeg;
 
  Cekunload = Ke;
 
  CcpPos = My_pos/Ke + ThetaPpos;
  CcpNeg = My_neg/Ke + (-ThetaPneg);
 
  CekhardPos = Ke * (AlfanPos)/(1+nFactor*(1-AlfanPos));				// Updated: Filipe Ribeiro and Andre Barbosa
  CekhardNeg = Ke * (AlfanNeg)/(1+nFactor*(1-AlfanNeg));				// Updated: Filipe Ribeiro and Andre Barbosa

  Cekexcurs = Ke;
  CekP = 0.0;
 
  Cflagdeg = 0;
  
  //Aux variables
  AlfaNeg=CAlfaNeg=(AlfanNeg)/(1+nFactor*(1-AlfanNeg));	// Updated: Filipe Ribeiro and Andre Barbosa
  AlfaPos=CAlfaPos=(AlfanPos)/(1+nFactor*(1-AlfanPos));	// Updated: Filipe Ribeiro and Andre Barbosa
  prodBeta=CprodBeta=1.0;								// Updated: Filipe Ribeiro and Andre Barbosa
  dU_prev_ = 0.0;
  fP_imp_ = 0.0;
  Tangent_imp_ = Ke;
  dtime_n_commit_ = 0.0;
  implexClock_.reopen(); // Ladruno WP-217
 
  return 0;
}

UniaxialMaterial *
ModIMKPeakOriented::getCopy(void)
{
  ModIMKPeakOriented *theCopy = new ModIMKPeakOriented(this->getTag(), Ke0, AlfanPos, AlfanNeg, My_pos, My_neg, Ls, Ld, La, Lk,
                                                                                                                  Cs, Cd, Ca, Ck, ThetaPpos, ThetaPneg,ThetaPCpos, ThetaPCneg, ResfacPos, ResfacNeg,FracDispPos, FracDispNeg,DPos, DNeg,nFactor, useImplex_);   // Updated: Filipe Ribeiro and Andre Barbosa // Ladruno
  // Converged state variables
  theCopy->Cstrain = Cstrain;
  theCopy->Cstress = Cstress;
  theCopy->Ctangent = Ctangent;
 
  theCopy->CdP = CdP;
  theCopy->CfP = CfP;
  theCopy->Cek = ek;
 
  theCopy->CUnl = CUnl;
  theCopy->Ckon = Ckon;
  theCopy->CflagStop = CflagStop;
  theCopy->Cflagdeg = Cflagdeg;
 
  theCopy->Cdmax = Cdmax;
  theCopy->Cdmin = Cdmin;
  theCopy->Cfmax = Cfmax;
  theCopy->Cfmin = Cfmin;
 
  theCopy->CfyPos = CfyPos;
  theCopy->CfyNeg = CfyNeg;
 
  theCopy->CdlstPos = CdlstPos;
  theCopy->CdlstNeg = CdlstNeg;
  theCopy->CflstPos = CflstPos;
  theCopy->CflstNeg = CflstNeg;
 
  theCopy->Csn= Csn;
  theCopy->Csp= Csp;
 
  // Energy Variables
  theCopy->CEnrgc = CEnrgc;
  theCopy->CEnrgtot = CEnrgtot;
 
  theCopy->CEnrgts = CEnrgts;
  theCopy->CEnrgtd = CEnrgtd;
  theCopy->CEnrgtk = CEnrgtk;
  theCopy->CEnrgta = CEnrgta;
 
  theCopy->CfPeakPos = CfPeakPos;
  theCopy->CfPeakNeg = CfPeakNeg;
 
  theCopy->CcapSlopePos = CcapSlopePos;
  theCopy->CcapSlopeNeg = CcapSlopeNeg;
 
  theCopy->CfCapRefPos = CfCapRefPos;
  theCopy->CfCapRefNeg = CfCapRefNeg;
 
  theCopy->Cekunload = Cekunload;
 
  theCopy->CcpNeg = CcpNeg;
  theCopy->CcpPos = CcpPos;
 
  theCopy->CekhardPos = CekhardPos;
  theCopy->CekhardNeg = CekhardNeg;
  theCopy->Cekexcurs = Cekexcurs;
  theCopy->CekP = CekP;
 
  // Trial state variables
  theCopy->dP = dP;
  theCopy->fP = fP;
  theCopy->ek = ek;
 
  theCopy->Unl = Unl;
  theCopy->kon = kon;
  theCopy->flagStop = flagStop;
  theCopy->flagdeg = flagdeg;
 
  theCopy->dmax = dmax;
  theCopy->dmin = dmin;
  theCopy->fmax = fmax;
  theCopy->fmin = fmin;
 
  theCopy->fyPos = fyPos;
  theCopy->fyNeg = fyNeg;
 
  theCopy->dlstPos = dlstPos;
  theCopy->dlstNeg = dlstNeg;
  theCopy->flstPos = flstPos;
  theCopy->flstNeg = flstNeg;
 
  theCopy->sn= sn;
  theCopy->sp= sp;
 
  // Energy Variables
  theCopy->Enrgc = Enrgc;
  theCopy->Enrgtot = Enrgtot;
 
  theCopy->Enrgts = Enrgts;
  theCopy->Enrgtd = Enrgtd;
  theCopy->Enrgtk = Enrgtk;
  theCopy->Enrgta = Enrgta;
 
  theCopy->fPeakPos = fPeakPos;
  theCopy->fPeakNeg = fPeakNeg;
 
  theCopy->capSlopePos = capSlopePos;
  theCopy->capSlopeNeg = capSlopeNeg;
 
  theCopy->fCapRefPos = fCapRefPos;
  theCopy->fCapRefNeg = fCapRefNeg;
 
  theCopy->ekunload = ekunload;
 
  theCopy->cpNeg = cpNeg;
  theCopy->cpPos = cpPos;
 
  theCopy->ekhardPos = ekhardPos;
  theCopy->ekhardNeg = ekhardNeg;
  theCopy->ekexcurs = ekexcurs;
  theCopy->ekP = ekP;
 
  theCopy->RSE=RSE;
  theCopy->CRSE=CRSE;
 
  //Aux variables
  theCopy->Ke=Ke;  				// Updated: Filipe Ribeiro and Andre Barbosa
  theCopy->CKe=CKe;  			// Updated: Filipe Ribeiro and Andre Barbosa
  theCopy->AlfaNeg=AlfaNeg;		// Updated: Filipe Ribeiro and Andre Barbosa
  theCopy->CAlfaNeg=CAlfaNeg;	// Updated: Filipe Ribeiro and Andre Barbosa
  theCopy->AlfaPos=AlfaPos;		// Updated: Filipe Ribeiro and Andre Barbosa
  theCopy->CAlfaPos=CAlfaPos;	// Updated: Filipe Ribeiro and Andre Barbosa
  theCopy->CprodBeta=CprodBeta;	// Updated: Filipe Ribeiro and Andre Barbosa
  theCopy->prodBeta=prodBeta;	// Updated: Filipe Ribeiro and Andre Barbosa
  theCopy->commitCalledOnce = commitCalledOnce;
  theCopy->useImplex_ = useImplex_;
  theCopy->dU_prev_ = dU_prev_;
  theCopy->fP_imp_ = fP_imp_;
  theCopy->Tangent_imp_ = Tangent_imp_;
  theCopy->dtime_n_commit_ = dtime_n_commit_;
  theCopy->implexClock_ = implexClock_; // Ladruno WP-217

  return theCopy;
}

int
ModIMKPeakOriented::sendSelf(int cTag, Channel &theChannel)
{
  int res = 0;
  static thread_local Vector data(83);			// Updated: Filipe Ribeiro and Andre Barbosa // Ladruno: IMPL-EX + thread_local
  data(0) = this->getTag();
 
  // Material properties
  data(1) = Ke0;			// Updated: Filipe Ribeiro and Andre Barbosa
  data(2) = AlfanPos;		// Updated: Filipe Ribeiro and Andre Barbosa
  data(3) = AlfanNeg;		// Updated: Filipe Ribeiro and Andre Barbosa
  data(4) = My_pos;
  data(5) = My_neg;
  data(6) = Ls;
  data(7) = Ld;
  data(8) = La;
  data(9) = Lk;
  data(10) = Cs;
  data(11) = Cd;
  data(12) = Ca;
  data(13) = Ck;
  data(14) = ThetaPpos;
  data(15) = ThetaPneg;
  data(16) = ThetaPCpos;
  data(17) = ThetaPCneg;
  data(18) = ResfacPos;
  data(19) = ResfacNeg;
  data(20) = FracDispPos;
  data(21) = FracDispNeg;
  data(22) = DPos;
  data(23) = DNeg;
 
  // State variables from last converged state
  data(24) = Cstrain;
  data(25) = Cstress;
  data(26) = Ctangent;
 
  data(27) = CdP;
  data(28) = CfP;
  data(29) = Cek;
 
  //  Variables
  data(30) = CUnl;
  data(31) = Ckon;
  data(32) = CflagStop;
  data(33) = Cdmax;
  data(34) = Cdmin;
  data(35) = Cfmax;
  data(36) = Cfmin;
 
  data(37) = CfyPos;
  data(38) = CfyNeg;
 
  data(39) = CdlstPos;
  data(40) = CdlstNeg;
 
  data(41) = Csn;
  data(42) = Csp;
 
  // Energy Variables
  data(43) = CEnrgc;
  data(44) = CEnrgtot;
 
  data(45) = CEnrgts;
  data(46) = CEnrgtd;
  data(47) = CEnrgtk;
  data(48) = CEnrgta;
 
  data(49) = CfPeakPos;
  data(50) = CfPeakNeg;
 
  data(51) = CcapSlopePos;
  data(52) = CcapSlopeNeg;
 
  data(53) = CfCapRefPos;
  data(54) = CfCapRefNeg;
 
  data(55) = Cekunload;
 
  data(56) = CcpNeg;
  data(57) = CcpPos;
 
  data(58) = CekhardPos;
  data(59) = CekhardNeg;
  data(60) = Cekexcurs;
  data(61) = CekP;
 
  data(62) = CflstPos;
  data(63) = CflstNeg;
  data(64) = Cflagdeg;
 
  data(65) = RSE;
  data(66) = CRSE;
 
  data(67)=nFactor;   // Updated: Filipe Ribeiro and Andre Barbosa
  data(68)=Ke;        // Updated: Filipe Ribeiro and Andre Barbosa
  data(69)=CKe;       // Updated: Filipe Ribeiro and Andre Barbosa
  data(70)=AlfaNeg;		// Updated: Filipe Ribeiro and Andre Barbosa
  data(71)=CAlfaNeg;		// Updated: Filipe Ribeiro and Andre Barbosa
  data(72)=AlfaPos;		// Updated: Filipe Ribeiro and Andre Barbosa
  data(73)=CAlfaPos;		// Updated: Filipe Ribeiro and Andre Barbosa
  data(74)=prodBeta;				// Updated: Filipe Ribeiro and Andre Barbosa
  data(75)=CprodBeta;				// Updated: Filipe Ribeiro and Andre Barbosa
  data(76) = LadrunoImplexClock::pack(useImplex_, implexClock_.mode); // Ladruno WP-217: bit 1 = clock
  data(77) = dU_prev_; // Ladruno
  data(78) = dtime_n_commit_; // Ladruno
  data(79) = (double)commitCalledOnce; // Ladruno
  data(80) = fP; // Ladruno
  data(81) = fP_imp_; // Ladruno
  data(82) = Tangent_imp_; // Ladruno
	     
  res = theChannel.sendVector(this->getDbTag(), cTag, data);
  if (res < 0)
    opserr << "ModIMKPeakOriented::sendSelf() - failed to send data\n";

  return res;
}

int
ModIMKPeakOriented::recvSelf(int cTag, Channel &theChannel,
                               FEM_ObjectBroker &theBroker)
{
  int res = 0;
  static thread_local Vector data(83); // Ladruno: IMPL-EX + thread_local
  res = theChannel.recvVector(this->getDbTag(), cTag, data);
 
  if (res < 0) {
      opserr << "ModIMKPeakOriented::recvSelf() - failed to receive data\n";
      this->setTag(0);      
  }
  else {
    this->setTag((int)data(0));
    // Material properties
    Ke0 = data(1);						// Updated: Filipe Ribeiro and Andre Barbosa
    AlfanPos = data(2);					// Updated: Filipe Ribeiro and Andre Barbosa
    AlfanNeg = data(3);					// Updated: Filipe Ribeiro and Andre Barbosa
    My_pos = data(4);
    My_neg = data(5);
    Ls = data(6);
    Ld = data(7);
    La = data(8);
    Lk = data(9);
    Cs = data(10);
    Cd = data(11);
    Ca = data(12);
    Ck = data(13);
    ThetaPpos = data(14);
    ThetaPneg = data(15);
    ThetaPCpos = data(16);
    ThetaPCneg = data(17);
    ResfacPos = data(18);
    ResfacNeg = data(19);
    FracDispPos = data(20);
    FracDispNeg = data(21);
    DPos = data(22);
    DNeg = data(23);
    // State variables from last converged state        
    Cstrain = data(24);
    Cstress = data(25);
    Ctangent = data(26);
   
    CdP = data(27);
    CfP = data(28);
    Cek = data(29);
   
    CUnl = data(30);
    Ckon = data(31);
    CflagStop = data(32);
   
    Cdmax = data(33);
    Cdmin = data(34);
    Cfmax = data(35);
    Cfmin = data(36);
   
    CfyPos = data(37);
    CfyNeg = data(38);
   
    CdlstPos = data(39);
    CdlstNeg = data(40);
   
    Csn = data(41);
    Csp = data(42);
   
    // Energy Variables
    CEnrgc = data(43);
    CEnrgtot = data(44);
   
    CEnrgts = data(45);
    CEnrgtd = data(46);
    CEnrgtk = data(47);
    CEnrgta = data(48);
   
    CfPeakPos = data(49);
    CfPeakNeg = data(50);
   
    CcapSlopePos = data(51);
    CcapSlopeNeg = data(52);
   
    CfCapRefPos = data(53);
    CfCapRefNeg = data(54);
   
    Cekunload = data(55);
   
    CcpNeg = data(56);
    CcpPos = data(57);
   
    CekhardPos = data(58);
    CekhardNeg = data(59);
    Cekexcurs = data(60);
    CekP = data(61);
   
    CflstPos = data(62);
    CflstNeg = data(63);
    Cflagdeg = data(64);
    RSE = data(65);
    CRSE = data(66);
	
	nFactor=data(67);   // Updated: Filipe Ribeiro and Andre Barbosa
	Ke=data(68);       // Updated: Filipe Ribeiro and Andre Barbosa
	CKe=data(69);       // Updated: Filipe Ribeiro and Andre Barbosa
	AlfaNeg=data(70);		// Updated: Filipe Ribeiro and Andre Barbosa
	CAlfaNeg=data(71);		// Updated: Filipe Ribeiro and Andre Barbosa
	AlfaPos=data(72);		// Updated: Filipe Ribeiro and Andre Barbosa
	CAlfaPos=data(73);		// Updated: Filipe Ribeiro and Andre Barbosa
	prodBeta=data(74);				// Updated: Filipe Ribeiro and Andre Barbosa
	CprodBeta=data(75);				// Updated: Filipe Ribeiro and Andre Barbosa
    useImplex_ = LadrunoImplexClock::unpackImplex(data(76)); // Ladruno
    implexClock_.mode = LadrunoImplexClock::unpackMode(data(76)); // Ladruno WP-217
    dU_prev_ = data(77); // Ladruno
    dtime_n_commit_ = data(78); // Ladruno
    commitCalledOnce = (int)data(79); // Ladruno
    this->revertToLastCommit();
    fP = data(80); // Ladruno
    fP_imp_ = data(81); // Ladruno
    Tangent_imp_ = data(82); // Ladruno

  }
 
  return res;
}

void
ModIMKPeakOriented::Print(OPS_Stream &s, int flag)
{
    if (flag == OPS_PRINT_PRINTMODEL_MATERIAL) {
        s << "ModIMKPeakOriented tag: " << this->getTag() << endln;
        s << "  Ke: " << Ke0 << endln;						// Updated: Filipe Ribeiro and Andre Barbosa
        s << "  AlfaPos: " << AlfanPos << endln;			// Updated: Filipe Ribeiro and Andre Barbosa
        s << "  AlfaNeg: " << AlfanNeg << endln;			// Updated: Filipe Ribeiro and Andre Barbosa
        s << "  My_pos: " << My_pos << endln;
        s << "  My_neg: " << My_neg << endln;
        s << "  Ls: " << Ls << endln;
        s << "  Ld: " << Ld << endln;
        s << "  La: " << La << endln;
        s << "  Lk: " << Lk << endln;
        s << "  Cs: " << Cs << endln;
        s << "  Cd: " << Cd << endln;
        s << "  Ca: " << Ca << endln;
        s << "  Ck: " << Ck << endln;
        s << "  ThetaPpos: " << ThetaPpos << endln;
        s << "  ThetaPneg: " << ThetaPneg << endln;
        s << "  ThetaPCpos: " << ThetaPCpos << endln;
        s << "  ThetaPCneg: " << ThetaPCneg << endln;
        s << "  ResfacPos: " << ResfacPos << endln;
        s << "  ResfacNeg: " << ResfacNeg << endln;
        s << "  FracDispPos: " << FracDispPos << endln;
        s << "  FracDispNeg: " << FracDispNeg << endln;
        s << "  DPos: " << DPos << endln;
        s << "  DNeg: " << DNeg << endln;
        s << "  nFactor: " << nFactor << endln;			// Updated: Filipe Ribeiro and Andre Barbosa
    }

    if (flag == OPS_PRINT_PRINTMODEL_JSON) {
        s << "\t\t\t{";
        s << "\"name\": \"" << this->getTag() << "\", ";
        s << "\"type\": \"ModIMKPeakOriented\", ";
        s << "\"Ke0\": " << Ke0 << ", ";
        s << "\"AlfaPos\": " << AlfanPos << ", ";
        s << "\"AlfaNeg\": " << AlfanNeg << ", ";
        s << "\"My_pos\": " << My_pos << ", ";
        s << "\"My_neg\": " << My_neg << ", ";
        s << "\"Ls\": " << Ls << ", ";
        s << "\"Ld\": " << Ld << ", ";
        s << "\"La\": " << La << ", ";
        s << "\"Lk\": " << Lk << ", ";
        s << "\"Cs\": " << Cs << ", ";
        s << "\"Cd\": " << Cd << ", ";
        s << "\"Ca\": " << Ca << ", ";
        s << "\"Ck\": " << Ck << ", ";
        s << "\"ThetaPpos\": " << ThetaPpos << ", ";
        s << "\"ThetaPneg\": " << ThetaPneg << ", ";
        s << "\"ThetaPCpos\": " << ThetaPCpos << ", ";
        s << "\"ThetaPCneg\": " << ThetaPCneg << ", ";
        s << "\"ResfacPos\": " << ResfacPos << ", ";
        s << "\"ResfacNeg\": " << ResfacNeg << ", ";
        s << "\"FracDispPos\": " << FracDispPos << ", ";
        s << "\"FracDispNeg\": " << FracDispNeg << ", ";
        s << "\"DPos\": " << DPos << ", ";
        s << "\"DNeg\": " << DNeg << ", ";
        s << "\"nFactor\": " << nFactor << "}";
    }
}

// Positive and Negative Envelope SubRoutines

void
ModIMKPeakOriented::envelPosCap2(double fy,double alphaPos,double alphaCap,double cpDsp,double& d,
                                        double& f, double& ek, double elstk,double fyieldPos,double Resfac, double fracDisp, int& flagStop)
{
               
  double dy = fy/elstk;
 
  double Res,rcap; // dres;
  if(dy<=cpDsp) {
    Res = Resfac*fyieldPos;
    rcap = fy+alphaPos*elstk*(cpDsp-dy);
    dres = cpDsp+(Res-rcap)/(alphaCap*elstk);
   
    if (d<0.0){
      f = 0.0;
      ek = 1.0e-7;
    } else if (d<=dy) {
      ek = elstk;
      f = ek*d;
    } else if(d<=cpDsp) {
      ek = elstk*alphaPos;
      f = fy+ek*(d-dy);
    } else if(d<=dres) {
      ek = alphaCap*elstk;
      f = rcap+ek*(d-cpDsp);
    } else {
      ek = 1.0e-7;
      f = Res+d*ek;
    }
    if(d>=fracDisp) {
      ek = 1.0e-7;
      f = 1.0e-10;
      d=fracDisp;
      flagStop=1;
    }
  } else if(dy>cpDsp) {
   
    rcap = elstk*cpDsp;
    Res = Resfac*rcap;
    dres = cpDsp+(Res-rcap)/(alphaCap*elstk);
   
    if (d<0.0) {
      f = 0.0;
      ek = 1.0e-7;
    } else if(d<=cpDsp) {
      ek = elstk;
      f = ek*d;
    } else if(d<=dres) {
      ek = alphaCap*elstk;
      f = rcap+ek*(d-cpDsp);
    } else {
      ek = 1.0e-7;
      f = Res+d*ek;
    }
    if(d>=fracDisp) {
      ek = 1.0e-7;
      f = 1.0e-10;
      d=fracDisp;
      flagStop=1;  
    }
  }
}

void
ModIMKPeakOriented::envelNegCap2(double fy,double alphaNeg,double alphaCap,double cpDsp,double& d,
                                double& f, double& ek, double elstk, double fyieldNeg,double Resfac, double fracDisp, int& flagStop)
{

  double dy = fy/elstk;
  double Res,rcap; // dres;
 
  if(dy>=cpDsp){
   
    Res = Resfac*fyieldNeg;
    rcap = fy+alphaNeg*elstk*(cpDsp-dy);
    dres = cpDsp+(Res-rcap)/(alphaCap*elstk);
   
    if (d>0.0){
      f = 0.0;
      ek = 1.0e-7;
    } else if (d>=dy) {
      ek = elstk;
      f = ek*d;
    } else if (d>=cpDsp) {
      ek = elstk*alphaNeg;
      f = fy+ek*(d-dy);
    } else if (d>=dres) {
      ek = elstk*alphaCap;
      f = rcap+ek*(d-cpDsp);
    } else {
      ek = 1.0e-7;
      f = Res+ek*d;
    }
    if(d<=fracDisp) {
      ek = 1.0e-7;
      f = 1.0e-10;
      d=fracDisp;
      flagStop=1;
    }
   
  } else if(dy<cpDsp) {
   
    rcap = elstk*cpDsp;
    Res = Resfac*rcap;
    dres = cpDsp+(Res-rcap)/(alphaCap*elstk);
   
    if (d>0.0) {
      f = 0.0;
      ek = 1.0e-7;
    } else if (d>=cpDsp) {
      ek = elstk;
      f = ek*d;
    } else if (d>=dres) {
      ek = elstk*alphaCap;
      f = rcap+ek*(d-cpDsp);
    } else {
      ek = 1.0e-7;
      f = Res+ek*d;
    }
    if(d<=fracDisp) {
      ek = 1.0e-7;
      f = 1.0e-10;
      d=fracDisp;
      flagStop=1;
    }
  }
}


Response *
ModIMKPeakOriented::setResponse (const char **argv, int argc,
                                 OPS_Stream &theOutputStream)
{
  //by default, See if the response is one of the defaults
  Response *theResponse = UniaxialMaterial::setResponse(argv, argc, theOutputStream);
 
  if (theResponse != 0)      
    return theResponse;
 
  if ((strcmp(argv[0],"dres") == 0)) {
    theOutputStream.tag("ResponseType", "dres");
    theResponse =  new MaterialResponse(this, 101, dres);
  } else if (strcmp(argv[0],"implexError") == 0 || strcmp(argv[0],"ImplexError") == 0) { // Ladruno WP-200
    theOutputStream.tag("ResponseType", "implexError");
    theResponse =  new MaterialResponse(this, 102, 0.0);
  }
 
  return theResponse;

}

int
ModIMKPeakOriented::getResponse (int responseID, Information &matInformation)
{
  if (responseID == 101) {
    matInformation.setDouble(dres);
  } else if (responseID == 102) { // Ladruno WP-200
    double err = useImplex_ ? (fabs(fP - fP_imp_) / (fabs(fP_imp_) + 1.0e-12)) : 0.0;
    matInformation.setDouble(err);
  } else
    return UniaxialMaterial::getResponse(responseID, matInformation);
  return 0;
}
 

