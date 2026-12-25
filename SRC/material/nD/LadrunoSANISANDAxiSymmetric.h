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

// LADRUNO-HEADER-START
// ==========================================================================
//
//   ▄█          ▄████████ ████████▄     ▄████████ ███    █▄  ███▄▄▄▄    ▄██████▄
//  ███         ███    ███ ███   ▀███   ███    ███ ███    ███ ███▀▀▀██▄ ███    ███
//  ███         ███    ███ ███    ███   ███    ███ ███    ███ ███   ███ ███    ███
//  ███         ███    ███ ███    ███  ▄███▄▄▄▄██▀ ███    ███ ███   ███ ███    ███
//  ███       ▀███████████ ███    ███ ▀▀███▀▀▀▀▀   ███    ███ ███   ███ ███    ███
//  ███         ███    ███ ███    ███ ▀███████████ ███    ███ ███   ███ ███    ███
//  ███▌    ▄   ███    ███ ███   ▄███   ███    ███ ███    ███ ███   ███ ███    ███
//  █████▄▄██   ███    █▀  ████████▀    ███    ███ ████████▀   ▀█   █▀   ▀██████▀
//  ▀                                   ███    ███
//
//  Ladruno — a research fork of OpenSees
//  Created by:  Nicolas Mora Bowen  ·  Patricio Palacios  ·  José Abell  ·  Guppi
//
// Header auto-stamped by Ladruno_scripts/stamp_headers.py (art: banner_ASCII.txt).
// Do not hand-edit between the markers; edit the script/art and re-run instead.
// ==========================================================================
// LADRUNO-HEADER-END

// Description: This file contains the class definition for
// LadrunoSANISANDAxiSymmetric, the axisymmetric (solid of revolution, no
// torsion) wrapper for LadrunoSANISAND (#1506). Same pattern as
// LadrunoSANISANDPlaneStrain; vanilla ManzariDafalias has no such view.
//
// Component order, strain and stress: [rr, zz, tt, rz] with ENGINEERING shear,
// labels sigma11, sigma22, sigma33, sigma12 -- the order of LadrunoQuad
// -type AxiSymmetric and of the LadrunoHS / LadrunoJ2 axisymmetric views.
// Internally these are slots {0,1,2,3} of the model's 6-vector
// [11,22,33,12,23,13]; slots 4 and 5 (z-theta and r-theta shear) stay zero.

#ifndef LadrunoSANISANDAxiSymmetric_h
#define LadrunoSANISANDAxiSymmetric_h

#include <NDMaterial.h>
#include <Vector.h>
#include <Matrix.h>

#include <classTags.h> // Ladruno
#include "LadrunoSANISAND.h" // Ladruno

class LadrunoSANISANDAxiSymmetric : public LadrunoSANISAND // Ladruno (#1506)
{
  public :

  const char *getClassType(void) const { return "LadrunoSANISANDAxiSymmetric"; }

  //full constructor
  LadrunoSANISANDAxiSymmetric(int tag, double G0, double nu, double e_init, double Mc, double c, double lambda_c, double e0, double ksi,
	double P_atm, double m, double h0, double ch, double nb, double A0, double nd, double z_max, double cz, double mDen, int integrationScheme = 2,
	int tangentType = 2, int JacoType = 1, double TolF = 1.0e-7, double TolR = 1.0e-7,
	double Presidual = 0.0, double Pmin = -1.0, int honorTolR = 0,
	int maxSubsteps = 0);
  //null constructor
  LadrunoSANISANDAxiSymmetric();

  //destructor
  ~LadrunoSANISANDAxiSymmetric();

  NDMaterial *getCopy(void);
  const char *getType(void) const;
  int getOrder(void) const;

  int setTrialStrain(const Vector &strain_from_element);

  // Unused trialStrain functions
  int setTrialStrain(const Vector &v, const Vector &r);

  //send back the strain
  const Vector& getStrain();

  //send back the stress
  const Vector& getStress();
  const Vector& getStressToRecord();

  //send back the tangent
  const Matrix& getTangent();
  const Matrix& getInitialTangent();

  //send back the state parameters
  const Vector  getState();

  private :

  // thread_local (WP-258): the getters fill and return these, so two instances
  // on two threads would otherwise share one buffer.
  static thread_local Vector mSigma_M;   // mSigma with continuum mechanics sign convention
  static thread_local Vector mEpsilon_M; // mEpsilon with continuum mechanics sign convention
  static thread_local Matrix mTangent;
  static thread_local Matrix mTangent_init;

};

#endif
