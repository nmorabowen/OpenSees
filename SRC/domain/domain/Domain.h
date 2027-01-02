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
                                                                        
// $Revision: 1.31 $
// $Date: 2010-09-16 00:07:11 $
// $Source: /usr/local/cvs/OpenSees/SRC/domain/domain/Domain.h,v $
                                                                        
// Written: fmk 
// Created: Fri Sep 20 15:27:47: 1996
// Revision: A
//
// Description: This file contains the class definition for Domain.
// Domain is a container class. The class is responsible for holding
// and providing access to the Elements, Nodes, SP_Constraints 
// MP_Constraints, and LoadPatterns.
//
// What: "@(#) Domain.h, revA"

#ifndef Domain_h
#define Domain_h

#include <OPS_Stream.h>
#include <Vector.h>
#include <set>   // Ladruno #1540

class Element;
class Node;
class SP_Constraint;
class MP_Constraint;
class Pressure_Constraint;
class EQ_Constraint;
class NodalLoad;
class ElementalLoad;
class LoadPattern;
class Parameter;
class LadrunoContactDomain;   // Ladruno: ADR-39

class ElementIter;
class NodeIter;
class SP_ConstraintIter;
class MP_ConstraintIter;
class Pressure_ConstraintIter;
class EQ_ConstraintIter;
class LoadPatternIter;
class ParameterIter;

class SingleDomEleIter;
class SingleDomNodIter;
class SingleDomSP_Iter;
class SingleDomMP_Iter;
class SingleDomPC_Iter;
class SingleDomEQ_Iter;
class SingleDomAllSP_Iter;
class SingleDomParamIter;

class MeshRegion;
class Recorder;
class Graph;
class NodeGraph;
class ElementGraph;
class Channel;
class FEM_ObjectBroker;

class TaggedObjectStorage;

class DomainModalProperties;
class LadrunoAEMBlockStress;   // Ladruno: ADR-310 P4b

class Domain
{
  public:
    Domain();
    Domain(int numNodes, int numElements, int numSPs, int numMPs, int numEQs,
	   int numLoadPatterns);

    Domain(TaggedObjectStorage &theNodesStorage,
	   TaggedObjectStorage &theElementsStorage,
	   TaggedObjectStorage &theMPsStorage,
	   TaggedObjectStorage &theSPsStorage,
	   TaggedObjectStorage &theEQsStorage,
	   TaggedObjectStorage &theLoadPatternsStorage);

    Domain(TaggedObjectStorage &theStorageType);
    
    virtual ~Domain();    

    // methods to populate a domain
    virtual  bool addElement(Element *);
    virtual  bool addNode(Node *);
    virtual  bool addSP_Constraint(SP_Constraint *);
    virtual  bool addPressure_Constraint(Pressure_Constraint *);
    virtual  int  addSP_Constraint(int axisDirn, 
				   double axisValue, 
				   const ID &fixityCodes, 
				   double tol=1e-10);
    virtual  bool addMP_Constraint(MP_Constraint *); 
    virtual  bool addEQ_Constraint(EQ_Constraint *); 
    virtual  bool addLoadPattern(LoadPattern *);            
    virtual  bool addParameter(Parameter *);            
    
    // methods to add components to a LoadPattern object
    virtual  bool addSP_Constraint(SP_Constraint *, int loadPatternTag); 
    virtual  bool addNodalLoad(NodalLoad *, int loadPatternTag);
    virtual  bool addElementalLoad(ElementalLoad *, int loadPatternTag);
    
    // methods to remove the components 
    virtual void clearAll(void);	
    virtual Element       *removeElement(int tag);
    virtual Node          *removeNode(int tag);    
    virtual SP_Constraint *removeSP_Constraint(int tag);
    virtual Pressure_Constraint *removePressure_Constraint(int tag);
    virtual MP_Constraint *removeMP_Constraint(int tag);
    virtual EQ_Constraint *removeEQ_Constraint(int tag);

    virtual int removeMP_Constraints(int constrainedNodeTag);
    virtual int removeSP_Constraint(int nodeTag, int dof, int loadPatternTag);
    virtual int removeEQ_Constraints(int constrainedNodeTag);

    virtual LoadPattern   *removeLoadPattern(int tag);
    virtual Parameter     *removeParameter(int tag);

    virtual NodalLoad     *removeNodalLoad(int tag, int loadPattern);
    virtual ElementalLoad *removeElementalLoad(int tag, int loadPattern);
    virtual SP_Constraint *removeSP_Constraint(int tag, int loadPattern);

    
    // methods to access the components of a domain
    virtual  ElementIter       &getElements();
    virtual  NodeIter          &getNodes();
    virtual  SP_ConstraintIter &getSPs();
    virtual  Pressure_ConstraintIter &getPCs();
    virtual  MP_ConstraintIter &getMPs();
    virtual  EQ_ConstraintIter &getEQs();
    virtual  LoadPatternIter   &getLoadPatterns();
    virtual  SP_ConstraintIter &getDomainAndLoadPatternSPs();
    virtual  ParameterIter     &getParameters();
    
    virtual  Element       *getElement(int tag);
    virtual  Node          *getNode(int tag);
    virtual  SP_Constraint *getSP_Constraint(int tag);    
    virtual  Pressure_Constraint *getPressure_Constraint(int tag);    
    virtual  MP_Constraint *getMP_Constraint(int tag);    
    virtual  EQ_Constraint *getEQ_Constraint(int tag);    
    virtual  LoadPattern   *getLoadPattern(int tag);        
    virtual  Parameter     *getParameter(int tag);        
    // Following two methods to map index to tag and vice versa
    virtual Parameter *getParameterFromIndex(int index);
    virtual int getParameterIndex(int tag);

    // methods to query the state of the domain
    virtual double  getCurrentTime(void) const;
    virtual double  getDT(void) const;
    virtual int getCreep(void) const;
    virtual int     getCommitTag(void) const;    	
    virtual int getNumElements(void) const;
    virtual int getNumNodes(void) const;
    virtual int getNumSPs(void) const;
    virtual int getNumPCs(void) const;
    virtual int getNumMPs(void) const;
    virtual int getNumEQs(void) const;
    virtual int getNumLoadPatterns(void) const;            
    virtual int getNumParameters(void) const;            
    virtual const Vector &getPhysicalBounds(void); 
    virtual const Vector *getNodeResponse(int nodeTag, NodeResponseType responseType); 
    virtual const Vector *getElementResponse(int eleTag, const char **argv, int argc); 

    // methods to get element and node graphs
    virtual  Graph  &getElementGraph(void);
    virtual  Graph  &getNodeGraph(void);
    virtual  void   clearElementGraph(void);
    virtual  void   clearNodeGraph(void);
    
    // methods to update the domain
    virtual  void setCommitTag(int newTag);    	
    virtual  void setCurrentTime(double newTime);    
    virtual  void setCommittedTime(double newTime);
    virtual void setCreep(int newCreep);
    virtual  void applyLoad(double pseudoTime);
    virtual  void setLoadConstant(void);
    virtual void  unsetLoadConstant(void);
    bool isLoadConstant(void) const { return m_loadConstActive; }   // Ladruno WP-209
    // Ladruno #1650: for a load that cannot be applied, because Load::applyLoad() is void. The step then fails: update()
    // returns an error, and commit() refuses before it changes anything, for the integrators that ignore update()'s code.
    // false when the revert after the failed step applies the same loads again: the load has already said why.
    bool ladrunoLoadNotApplied(void) { ladrunoLoadMissing = true; return !ladrunoLoadReported; }
    bool ladrunoIsLoadMissing(void) const { return ladrunoLoadMissing; }   // before the revert: true if the step failed for this
    virtual  int  initialize(void);    
    virtual  int  setRayleighDampingFactors(double alphaM, double betaK, double betaK0, double betaKc);
    // Ladruno ADR46: the factors are cascaded to elements/nodes and were never
    // kept at domain level; complex-modal (and later frequency-domain) drivers
    // need to read them back to project Rayleigh damping in closed form.
    virtual  void getRayleighDampingFactors(double &alphaM, double &betaK,
					    double &betaK0, double &betaKc) const;
    // Ladruno ADR46: 0 when no eigen has run (getEigenvalues would exit(-1))
    virtual  int  getNumEigenvalues(void) const;

    virtual  int  commit(void);
    virtual  int  revertToLastCommit(void);
    virtual  int  revertToStart(void);    
    virtual  int  update(void);
    virtual  int  update(double newTime, double dT);

    // Ladruno WP-107 (ADR-75b L3-1). May update()'s element loop be threaded on
    // THIS domain? Plain Domain: yes (subject to the per-element allowlist and
    // the thread count). PartitionedDomain and Subdomain override to false --
    // the WP is desktop/shared-memory-scoped, cluster runs stay exactly as they
    // were, and the ADR's hybrid MPI+threads question (section 11 q6) is
    // untouched and still deferred.
    virtual  bool ladrunoThreadedUpdateAllowed(void) const { return true; }

    // Ladruno WP-107. Runs the threaded loop-A if every precondition holds and
    // returns true (ok then carries the result); returns false when the caller
    // must fall back to the serial loop. Always false when compiled without
    // LADRUNO_OPENMP, or at 1 thread.
    bool ladrunoThreadedUpdate(int &ok);

    // Ladruno WP-192. The element commitState() loop of commit(), threaded with
    // the same per-type opt-in (Element::ladrunoThreadSafeForm). Returns false
    // when the caller must run the serial loop.
    bool ladrunoThreadedCommit(void);

    // Ladruno (threaded reactions). The element loop of calculateNodalReactions
    // for flag 0/1: forces of Element::ladrunoThreadSafeReaction() elements are
    // computed in parallel, then every element is scattered in serial order, so
    // the nodal sums are bit-identical to the serial loop. Returns false when the
    // caller must run the serial loop (1 thread, MPI, deep profiler, Rayleigh).
    bool ladrunoThreadedReactions(int flag);

    // Ladruno WP-107 red-team S3. The audit outcome that was last ANNOUNCED for
    // this domain. Every Domain::update() re-runs the audit itself (that part
    // was always correct), but the message used to be latched behind three
    // process-wide `static bool`s, so only the FIRST model in a process ever
    // said anything: `wipe` + rebuild, a second refusing element, a runtime
    // `element` added after a threaded step, all went silent. A silently-serial
    // run and a threaded one then look identical in a bench table -- which is
    // the exact failure the announcement exists to prevent.
    enum LadrunoThreadAudit {
      LADRUNO_TA_NONE = 0,      // nothing announced yet
      LADRUNO_TA_THREADED,      // the loop ran threaded
      LADRUNO_TA_PARALLEL_BUILD,// refused: SP/MP/PyMP binary (red-team B2)
      LADRUNO_TA_PARTITIONED,   // refused: PartitionedDomain / Subdomain
      LADRUNO_TA_PROFILER,      // refused: deep profiler armed
      LADRUNO_TA_ELEMENT,       // refused: an element is not on the allowlist
      LADRUNO_TA_MIXED          // WP-192: threaded, some elements serial in place
    };
    virtual  int  updateParameter(int tag, int value);
    virtual  int  updateParameter(int tag, double value);    
    
    virtual  int  analysisStep(double dT);
    virtual  int  eigenAnalysis(int numMode, bool generalized, bool findSmallest);
    
    // methods for eigenvalue analysis
    virtual int setEigenvalues(const Vector &theEigenvalues);
    virtual const Vector &getEigenvalues(void);
    virtual double getTimeEigenvaluesSet(void);
    void setModalProperties(const DomainModalProperties& dmp);
    void unsetModalProperties(void);
    int getModalProperties(DomainModalProperties & dmp) const;
    int setModalDampingFactors(Vector *, bool inclModalMatrix = false);
    const Vector *getModalDampingFactors(void);
    bool inclModalDampingMatrix(void);
    
    // methods for other objects to determine if model has changed
    virtual int hasDomainChanged(void);
    virtual bool getDomainChangeFlag(void);    
    virtual void domainChange(void);    
    virtual void setDomainChangeStamp(int newStamp);
    // Ladruno (WP-1528 R4): monotonic object-addition serial counter (survives wipe/restore)
    unsigned long long getLadrunoNextSerial(void) const { return ladrunoNextSerial; }

    // Ladruno #1540: what the last restore did to the things an analysis holds. 0: nothing. 1: the components are the same objects and have
    // another state. 2: components were deleted and made anew. Asked once by the `restore` command, which tells the analyses; 0 after that.
    int ladrunoTakeRestored(void) {const int what = ladrunoRestored; ladrunoRestored = 0; return what;}
    void ladrunoPatternRebuilt(void) {ladrunoRestored = 2;}   // LoadPattern::recvSelf: it deleted SP_Constraints
    void ladrunoStateChanged(void) {ladrunoStateTags.clear();}    // a command changed a committed state without commit(): setNodeVel -commit
    // Ladruno #1541: the datastore met an error that no component reported. The model is a part of a save
    void ladrunoRestoreFailed(void) {ladrunoPartOfSave = true; ladrunoStateTags.clear(); if (ladrunoRestored == 0) ladrunoRestored = 1;}
    // Ladruno #1541: true when the restore that failed had begun to receive the model. Asked once. ladrunoTakeRestored does not tell it (0 when
    // the number is one of the present state), and ladrunoPartOfSave can come from an earlier restore
    bool ladrunoTakeBegun(void) {const bool begun = ladrunoRestoreBegun; ladrunoRestoreBegun = false; return begun;}


    // methods for output
    virtual int  addRecorder(Recorder &theRecorder);    	
    virtual int  removeRecorders(void);
    virtual int  removeRecorder(int tag);
    virtual int  record(bool fromAnalysis=true);
    virtual int flushRecorders();

    virtual int  addRegion(MeshRegion &theRegion);
    virtual MeshRegion *getRegion(int region);
    virtual void getRegionTags(ID& rtags) const;

    // Ladruno (ADR-39): the optional contact engine attached to this Domain.
    // Nullable -> zero cost / byte-identical to stock when absent. Survives
    // domainChanged (AnalysisModel::clearAll); deleted on Domain::clearAll + dtor.
    void setLadrunoContactDomain(LadrunoContactDomain *cd);
    LadrunoContactDomain *getLadrunoContactDomain(void) const { return theContactDomain; }

    // Ladruno (ADR-41 D1): within-step contact-augmentation suppression. When ON, Domain::commit()
    // performs the contact Uzawa lambda update (theContactDomain->commit()) but SKIPS the recorder
    // loop + commitTag bump, so a held-load augmentation sweep (analyze_augmented at zero load
    // increment) produces NO spurious recorder samples and advances NO commitTag — the capstone
    // contract #3 "no recorder/load corruption" clause. Default OFF => commit() byte-identical to
    // stock. Driven by the ladrunoBeginAugment / ladrunoEndAugment commands.
    void setContactAugmenting(bool on) { contactAugmenting = on; }
    bool isContactAugmenting(void) const { return contactAugmenting; }

    virtual void Print(OPS_Stream &s, int flag =0);
    virtual void Print(OPS_Stream &s, ID *nodeTags, ID *eleTags, int flag =0);

    friend OPS_Stream &operator<<(OPS_Stream &s, Domain &M);    

    virtual int sendSelf(int commitTag, Channel &theChannel);  
    virtual int recvSelf(int commitTag, Channel &theChannel, 
			 FEM_ObjectBroker &theBroker);    

    // nodal methods required in domain interface for parallel interprter
    virtual double getNodeDisp(int nodeTag, int dof, int &errorFlag);
    virtual int setMass(const Matrix &mass, int nodeTag);

    virtual int calculateNodalReactions(int flag);
	Recorder* getRecorder(int tag);	//by SAJalali

    virtual int activateElements(const ID& elementList);
    virtual int deactivateElements(const ID& elementList);

    // Ladruno (issue 1389): a number that changes at the moment an element is added or
    // removed. hasDomainChanged() tells only the analysis, and only at its next step; an
    // object that keeps pointers into elements (a recorder) asks here before it uses them.
    int ladrunoElementGeneration(void) const { return ladrunoEleGeneration; }

  protected:    

    virtual int buildEleGraph(Graph *theEleGraph);
    virtual int buildNodeGraph(Graph *theNodeGraph);

    // Ladruno (WP-1528 R4): stamp added objects from Domain, PartitionedDomain, Subdomain
    void ladrunoStamp(Element *e);
    void ladrunoStamp(Node *n);
    void ladrunoStamp(Pressure_Constraint *p);

    Recorder **theRecorders;
    int numRecorders;    

  private:
    // Ladruno WP-107 red-team S3: per-DOMAIN announcement state, replacing the
    // process-wide `static bool` latches. In-class initialisers so every one of
    // Domain's constructors picks them up.
    //
    // ladrunoEleGeneration is bumped by addElement / removeElement / clearAll.
    // An announcement is emitted whenever the (generation, outcome, tag,
    // threads) tuple differs from the one last announced, so: a new model after
    // `wipe` speaks again, a DIFFERENT refusing element is named, a change of
    // thread count is reported, and a repeated identical outcome inside one
    // unchanged model stays quiet (a Newton iteration must not print).
    int ladrunoEleGeneration       = 0;
    int ladrunoAnnouncedGeneration = -1;
    int ladrunoAnnouncedOutcome    = LADRUNO_TA_NONE;
    int ladrunoAnnouncedTag        = 0;
    int ladrunoAnnouncedThreads    = 0;

    // Returns true when this outcome has NOT already been announced for the
    // current element generation, and records it. See the enum above.
    bool ladrunoAnnounceAudit(int outcome, int tag, int nThreads);

    double currentTime;               // current pseudo time
    double committedTime;             // the committed pseudo time
    double dT;                        // difference between committed and current time
    int	   currentGeoTag;             // an integer used to mark if domain has changed
    unsigned long long ladrunoNextSerial = 1ULL; // Ladruno (WP-1528 R4): monotonic serial across wipe/restore (0 = never added)
    bool   hasDomainChangedFlag;      // a bool flag used to indicate if GeoTag needs to be ++
    int    theDbTag;                   // the Domains unique database tag == 0
    int    lastGeoSendTag;            // the value of currentGeoTag when sendSelf was last invoked
    int dbEle, dbNod, dbSPs, dbPCs, dbMPs, dbEQs, dbLPs, dbParam; // database tags for storing info
    int dbContact;  // Ladruno (ADR-78 P2): dbTag for the contact-engine definitions Vector

    bool eleGraphBuiltFlag;
    bool nodeGraphBuiltFlag;
    
    Graph *theNodeGraph;
    Graph *theElementGraph;

    TaggedObjectStorage  *theElements;
    TaggedObjectStorage  *theNodes;
    TaggedObjectStorage  *theSPs;    
    TaggedObjectStorage  *thePCs;    
    TaggedObjectStorage  *theMPs;    
    TaggedObjectStorage  *theEQs;    
    TaggedObjectStorage  *theLoadPatterns;        
    TaggedObjectStorage  *theParameters;        

    SingleDomEleIter      *theEleIter;
    SingleDomNodIter  	  *theNodIter;
    SingleDomSP_Iter      *theSP_Iter;
    SingleDomPC_Iter      *thePC_Iter;
    SingleDomMP_Iter      *theMP_Iter;
    SingleDomEQ_Iter      *theEQ_Iter;
    LoadPatternIter       *theLoadPatternIter;        
    SingleDomAllSP_Iter   *allSP_Iter;
    SingleDomParamIter    *theParamIter;
    
    MeshRegion **theRegions;
    int numRegions;

    int commitTag;
    
    Vector theBounds;
    bool initBounds; // added to fix bug when all nodes are positive or negative - ambaker1
    bool resetBounds; // added to optimize bound resetting for when nodes are removed.
    
    Vector *theEigenvalues;
    double theEigenvalueSetTime;
    DomainModalProperties* theModalProperties;
    Vector *theModalDampingFactors;
    bool inclModalMatrix;

    // Ladruno ADR46: last factors passed to setRayleighDampingFactors (the
    // cascade discards them; complex-modal projection reads them back)
    double dmpAlphaM = 0.0, dmpBetaK = 0.0, dmpBetaK0 = 0.0, dmpBetaKc = 0.0;

    int lastChannel;

    int ladrunoRestored = 0;          // Ladruno #1540: see ladrunoTakeRestored
    std::set<int> ladrunoStateTags;   // Ladruno #1540: the numbers of all saves that hold the committed state of now, in the database `lastChannel`
    bool ladrunoPartOfSave = false;   // Ladruno #1541: a restore began and did not end well; such a model cannot be saved
    bool ladrunoRestoreBegun = false; // Ladruno #1541: see ladrunoTakeBegun

    // Integer array: index[i] = tag of component i
    // Should put these in another class eventually -- MHS
    int *paramIndex;
    enum {paramSize_init = 100};
    enum {paramSize_grow = 20};
    int paramSize;
    int numParameters;

    LadrunoContactDomain *theContactDomain;   // Ladruno: ADR-39 (owned, nullable; declared last)
    LadrunoAEMBlockStress *theAEMBlockStress = 0; // Ladruno: ADR-310 P4b (owned, nullable)
    bool contactAugmenting = false;           // Ladruno: ADR-41 D1 (held-load augmentation suppression; the
                                              // in-class init is a safety net — every ctor also sets it false)
    bool m_loadConstActive = false;           // Ladruno WP-209: true after setLoadConstant() until unset/reset/wipe
    bool ladrunoLoadMissing = false;          // Ladruno #1650: a load of the last applyLoad() could not be applied
    bool ladrunoLoadReported = false;         // Ladruno #1650: see ladrunoLoadNotApplied
};

#endif


