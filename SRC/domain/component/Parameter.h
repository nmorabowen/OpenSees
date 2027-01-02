/* ****************************************************************** **
**    OpenSees - Open System for Earthquake Engineering Simulation    **
**          Pacific Earthquake Engineering Research Center            **
**                                                                    **
**                                                                    **
** (C) Copyright 2001, The Regents of the University of California    **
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
// $Date: 2008-08-26 15:38:37 $
// $Source: /usr/local/cvs/OpenSees/SRC/domain/component/Parameter.h,v $

#ifndef Parameter_h
#define Parameter_h

#include <Information.h>
#include <TaggedObject.h>
#include <string.h>
#include <limits.h>   // Ladruno #1650

class DomainComponent;
class MovableObject;
class Channel;
class FEM_ObjectBroker;
class Domain;

// Ladruno #1650: updateParameter() of an object that refuses the value and keeps the old one. Parameter::update()
// passes it on as it is; the other codes are added up, and commands ignore them (most objects return -1 for an id
// they do not know, and scripts live with that).
#define LADRUNO_PARAMETER_REFUSED INT_MIN

class Parameter : public TaggedObject, public MovableObject
{
 public:
  Parameter(int tag, 
	    DomainComponent *theObject,
	    const char **argv, 
	    int argc);
  Parameter(const Parameter &param);
  Parameter(int tag, int classTag = PARAMETER_TAG_Parameter);
  Parameter();
  virtual ~Parameter();
  
  virtual void Print(OPS_Stream &s, int flag =0);
  
  virtual int update(int newValue); 
  virtual int update(double newValue); 
  virtual int activate(bool active);
  virtual double getValue(void) {return theInfo.theDouble;}
  virtual void setValue(double newValue) {theInfo.theDouble = newValue;}

  virtual int addComponent(DomainComponent *theObject, const char **argv, int argc);  
  virtual int addComponent(int, const char **argv, int argc);  
  virtual int addObject(int parameterID, MovableObject *object);
  int getNumObjects(void) const {return numObjects;}   // Ladruno WP-1797: a section asks whether a layer took the parameter

  virtual int clean(void);

  void setGradIndex(int gradInd) {gradIndex = gradInd;}
  int getGradIndex(void) {return gradIndex;}

  virtual bool isImplicit(void) {return true;}
  virtual double getSensitivity(int index);
  virtual double getPerturbation(void) {return 0.001;}
  virtual const char *getType(void) {return "FEModel";}
  virtual int getPointerTag(void) {return -1;}

  virtual void setDomain(Domain *theDomain);

  virtual int sendSelf(int commitTag, Channel &theChannel);  
  virtual int recvSelf(int commitTag, Channel &theChannel, FEM_ObjectBroker &theBroker);

 protected:
  int *parameterID;

  MovableObject **theObjects;
  int numObjects;
  int maxNumObjects;
  
 private:
  Information theInfo;
  double currentValue;

  enum {initialSize = 64};
  enum {expandSize = 128};

  DomainComponent **theComponents;
  int numComponents;
  int maxNumComponents;

  int gradIndex; // 0,...,nparam-1
};

#endif
