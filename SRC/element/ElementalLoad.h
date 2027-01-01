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
// $Date: 2010-02-04 19:16:19 $
// $Source: /usr/local/cvs/OpenSees/SRC/element/ElementalLoad.h,v $
                                                                        
                                                                        
#ifndef ElementalLoad_h
#define ElementalLoad_h

// Written: fmk 
//
// Purpose: This file contains the class definition for ElementalLoad.
// ElementalLoad is an abstract class.

#include <Load.h>
#include <Vector.h>

class Element;

class ElementalLoad : public Load
{
  public:
    ElementalLoad(int tag, int classTag, int eleTag);
    ElementalLoad(int tag, int classTag);
    ElementalLoad(int classTag);    
    ~ElementalLoad();

    virtual void setDomain(Domain *theDomain);
    virtual void applyLoad(double loadfactor);
    virtual void applyLoad(const Vector &loadfactors);
    // Ladruno #1672: elements call this on worker threads (ladrunoThreads): the Vector it returns must be thread_local or owned by the load.
    virtual const Vector &getData(int &type, double loadFactor) = 0;
    virtual const Vector &getSensitivityData(int gradIndex);

    virtual int getElementTag(void);

  protected:
    int eleTag;
    Element *theElement;  // pointer to associated element

    // Ladruno #1674: activateParameter() of a load with parameters calls this after it has stored paramID. Tells the
    // element, and warns when the element leaves the load out of its sensitivity. The ids stay active together until it
    // is called with 0: a parameter may hold several quantities of the load, such as wya and wyb.
    int ladrunoActivate(int paramID);
    bool ladrunoIsActive(int paramID) const { return (ladrunoActive & (1u << paramID)) != 0; }

  private:
    double ladrunoLoadFactor = 0.0;   // Ladruno #1674: of the last applyLoad()
    unsigned ladrunoActive = 0;       // Ladruno #1674: a bit for each active paramID

};

#endif

