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

// Description: This file contains the implementation of the
// LadrunoSANISANDAxiSymmetric class (#1506): the 4-component axisymmetric view
// [rr, zz, tt, rz] of LadrunoSANISAND. The material is compression-positive
// internally and tension-positive at the element face, so strain and stress
// change sign here and the tangent does not (two sign changes cancel).
//
// The four components are slots 0..3 of the internal 6-vector, IN PLACE: the
// hoop component is slot 2, a normal component like the other two, and gamma_rz
// is slot 3. No torsion, so slots 4 and 5 are zero in strain and, by symmetry of
// the model about the r-z plane, in stress and in every evolved tensor.

#include "LadrunoSANISANDAxiSymmetric.h"

thread_local Vector LadrunoSANISANDAxiSymmetric::mEpsilon_M(4);
thread_local Vector LadrunoSANISANDAxiSymmetric::mSigma_M(4);
thread_local Matrix LadrunoSANISANDAxiSymmetric::mTangent(4,4);
thread_local Matrix LadrunoSANISANDAxiSymmetric::mTangent_init(4,4);

// full constructor
LadrunoSANISANDAxiSymmetric::LadrunoSANISANDAxiSymmetric(int tag, double G0, double nu, double e_init, double Mc, double c, double lambda_c, double e0, double ksi,
	double P_atm, double m, double h0, double ch, double nb, double A0, double nd, double z_max, double cz, double mDen, int integrationScheme,
	int tangentType, int JacoType, double TolF, double TolR,
	double Presidual, double Pmin, int honorTolR, int maxSubsteps)
:LadrunoSANISAND(tag, ND_TAG_LadrunoSANISANDAxiSymmetric, G0, nu, e_init, Mc, c, lambda_c, e0, ksi, P_atm, m, h0, ch, nb, A0, nd, z_max, cz, mDen,
				integrationScheme, tangentType, JacoType, TolF, TolR, Presidual, Pmin, honorTolR,
				maxSubsteps)
{
}

// null constructor: this class's OWN tag, never the prototype's. Nothing repairs a
// wrong tag later, and echoLadrunoConstants() / Print() branch on it (see the note in
// LadrunoSANISANDPlaneStrain.cpp).
LadrunoSANISANDAxiSymmetric::LadrunoSANISANDAxiSymmetric()
  : LadrunoSANISAND(ND_TAG_LadrunoSANISANDAxiSymmetric)
{
}

// destructor
LadrunoSANISANDAxiSymmetric::~LadrunoSANISANDAxiSymmetric()
{
}

// make a clone of this material
NDMaterial*
LadrunoSANISANDAxiSymmetric::getCopy()
{
    LadrunoSANISANDAxiSymmetric  *clone;
    clone = new LadrunoSANISANDAxiSymmetric();
    *clone = *this;
    return clone;
}

// send back type of material
const char*
LadrunoSANISANDAxiSymmetric::getType() const
{
    return "AxiSymmetric";
}

// send back order of strain
int
LadrunoSANISANDAxiSymmetric::getOrder() const
{
    return 4;
}

// get the strain [rr, zz, tt, gamma_rz] and integrate plasticity equations
int
LadrunoSANISANDAxiSymmetric::setTrialStrain(const Vector &strain_from_element)
{
	mEpsilon.Zero();
	for (int i = 0; i < 4; i++)
		mEpsilon(i) = -1.0 * strain_from_element(i); // -1.0 is for geotechnical sign convention

	// 0 when the update integrated; negative when it was refused, which the
	// element must pass on (see LadrunoSANISAND3D::setTrialStrain).
	return this->ladrunoTrialUpdate();
}

// unused trial strain functions
int
LadrunoSANISANDAxiSymmetric::setTrialStrain(const Vector &v, const Vector &r)
{
    return this->setTrialStrain(v);
}

// send back the strain
const Vector&
LadrunoSANISANDAxiSymmetric::getStrain()
{
	for (int i = 0; i < 4; i++)
		mEpsilon_M(i) = -1.0 * mEpsilon(i); // -1.0 is for geotechnical sign convention

    return mEpsilon_M;
}

// send back the stress
const Vector&
LadrunoSANISANDAxiSymmetric::getStress()
{
	for (int i = 0; i < 4; i++)
		mSigma_M(i) = -1.0 * mSigma(i); // -1.0 is for geotechnical sign convention

	return mSigma_M;
}

// the four components already hold every nonzero stress (no out-of-plane one is missing)
const Vector&
LadrunoSANISANDAxiSymmetric::getStressToRecord()
{
	return this->getStress();
}

// send back the tangent (UNSYMMETRIC in general: non-associated flow)
const Matrix&
LadrunoSANISANDAxiSymmetric::getTangent()
{
	// the operator is chosen exactly as in the 3D and plane-strain views
	const Matrix *C;
	if (mTangType == 0)
		C = &mCe;
	else if (mTangType == 1)
		C = &mCep;
	else {
		if (mLadrunoDualTangent != 0)                         // WP-279: compute an owed dual tangent
			this->ladrunoDualEnsure();
		if (mLadrunoDualTangent != 0 && mLadrunoDualValid)    // WP-272: -dualTangent on
			C = &mCepDual;
		else if (mLadrunoDualTangent != 0 && mLadrunoDualCapped)  // WP-272: above the cap
			C = &mCep;
		else
			C = &mCep_Consistent;
	}

	for (int i = 0; i < 4; i++)
		for (int j = 0; j < 4; j++)
			mTangent(i,j) = (*C)(i,j);

    return mTangent;
}

// send back the initial tangent
const Matrix&
LadrunoSANISANDAxiSymmetric::getInitialTangent()
{
	for (int i = 0; i < 4; i++)
		for (int j = 0; j < 4; j++)
			mTangent_init(i,j) = mCe(i,j);

    return mTangent_init;
}

//send back the state parameters
const Vector
LadrunoSANISANDAxiSymmetric::getState()
 {
	 Vector result(26);
	 result.Assemble(mEpsilonE,0,1.0);
	 result.Assemble(mAlpha,6,1.0);
	 result.Assemble(mFabric,12,1.0);
	 result.Assemble(mAlpha_in,18,1.0);
	 result(24) = mVoidRatio;
	 result(25) = mDGamma;

	 return result;
 }
