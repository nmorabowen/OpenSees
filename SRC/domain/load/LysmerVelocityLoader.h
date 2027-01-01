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

// Written: Chris McGann, U.Washington
//          02.2011
//
// Description: This file contains the class definition for LysmerVelocityLoader.
//
// Ladruno #1646: the load gives the velocity v_g of the far end of the dashpots of one LysmerTriangle, in
// the global direction dir = 1, 2 or 3:
//     eleLoad -ele $tag -type -lysmerVelocityLoader $dir      (v_g = load factor of the pattern)
// The soil receives C (v_g - v). In a half space an incident wave of velocity v_in gives the base the
// traction 2 rho V v_in against the dashpot, so the series must hold v_g = 2 v_in: twice the incident
// (upgoing) motion, which is the motion of a free surface outcrop. Before #1646 the force had the
// opposite sign.

#ifndef LysmerVelocityLoader_h
#define LysmerVelocityLoader_h

#include <ElementalLoad.h>

class LysmerVelocityLoader : public ElementalLoad
{
	public:
		LysmerVelocityLoader(int tag, int eleTag, int dir);
		LysmerVelocityLoader();
		~LysmerVelocityLoader();

		const Vector &getData(int &type, double loadFactor);

		int sendSelf(int commitTag, Channel &theChannel);
		int recvSelf(int commitTag, Channel &theChannel, FEM_ObjectBroker &theBroker);
		void Print(OPS_Stream &s, int flag = 0);

	protected:

	private:
		int dir;
		static thread_local Vector data;   // Ladruno #1672
};

#endif
