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
                                                                        
// $Revision: 1.6 $
// $Date: 2009-05-20 17:30:26 $
// $Source: /usr/local/cvs/OpenSees/SRC/system_of_eqn/linearSOE/profileSPD/ProfileSPDLinSOE.cpp,v $
                                                                        
                                                                        
// Written: fmk 
// Revision: A
//
// Description: This file contains the implementation for ProfileSPDLinSOE

#include <stdlib.h>
#include <ProfileSPDLinSOE.h>
#include <ProfileSPDLinSolver.h>
#include <Matrix.h>
#include <Graph.h>
#include <Vertex.h>
#include <VertexIter.h>
#include <math.h>

#include <Channel.h>
#include <FEM_ObjectBroker.h>

#include <iostream>
using std::nothrow;

// Ladruno: same structure/constants as PARDISOGenLinSOE's asymmetry guard
// (ADR-75 P1d + TIMs item 2). BURSTED sampling: ASYM_CHECK_BUDGET tangent
// assemblies are checked, then the guard sleeps until the next multiple of
// ASYM_RESAMPLE_PERIOD assemblies (see setSize/zeroA/addA). ProfileSPD is
// the DEFAULT solver in both interpreters, so this cost must be negligible
// in steady state: duty cycle is ASYM_CHECK_BUDGET/ASYM_RESAMPLE_PERIOD =
// 3/64 ~= 4.7%, and the check itself is O(idSize^2/2) in-cache compares
// against an assembly loop that is already O(idSize^2) -- noise on top of
// noise for a symmetric model, and `symGuard.latched` latches for good the first
// time it fires so a confirmed-unsymmetric model pays it exactly once.
// Ladruno WP-221: `-strictSymmetry` (see PARDISOGenLinSOE.cpp) checks every
// assembly instead, and makes solve() refuse once the guard has latched.
static const int ASYM_CHECK_BUDGET    = 3;
static const int ASYM_RESAMPLE_PERIOD = 64;

ProfileSPDLinSOE::ProfileSPDLinSOE(ProfileSPDLinSolver &the_Solver)
:LinearSOE(the_Solver, LinSOE_TAGS_ProfileSPDLinSOE),
 size(0), profileSize(0), A(0), B(0), X(0), vectX(0), vectB(0),
 iDiagLoc(0), Asize(0), Bsize(0), isAfactored(false), isAcondensed(false),
 numInt(0), asymBudget(0), asymPass(0)
{
    the_Solver.setLinearSOE(*this);
}


ProfileSPDLinSOE::ProfileSPDLinSOE(int classTag)
:LinearSOE(classTag),
 size(0), profileSize(0), A(0), B(0), X(0), vectX(0), vectB(0),
 iDiagLoc(0), Asize(0), Bsize(0), isAfactored(false), isAcondensed(false),
 numInt(0), asymBudget(0), asymPass(0)
{

}


ProfileSPDLinSOE::ProfileSPDLinSOE(ProfileSPDLinSolver &the_Solver, int classTag)
:LinearSOE(the_Solver, classTag),
 size(0), profileSize(0), A(0), B(0), X(0), vectX(0), vectB(0),
 iDiagLoc(0), Asize(0), Bsize(0), isAfactored(false), isAcondensed(false),
 numInt(0), asymBudget(0), asymPass(0)
{
    the_Solver.setLinearSOE(*this);
}


ProfileSPDLinSOE::ProfileSPDLinSOE(int N, int *iLoc,
				   ProfileSPDLinSolver &the_Solver)
:LinearSOE(the_Solver, LinSOE_TAGS_ProfileSPDLinSOE),
 size(0), profileSize(0), A(0), B(0), X(0), vectX(0), vectB(0),
 iDiagLoc(0), Asize(0), Bsize(0), isAfactored(false), isAcondensed(false),
 numInt(0), asymBudget(0), asymPass(0)
{
    size = N;
    profileSize = iLoc[N-1];
    
    A = new (nothrow) double[iLoc[N-1]];
	
    if (A == 0) {
	opserr << "FATAL:BandSPDLinSOE::BandSPDLinSOE :";
	opserr << " ran out of memory for A (profileSize) (";
	opserr << size <<", " << profileSize << ") \n";
	size = 0; profileSize = 0;
    }
    else {
	// zero the matrix
	Asize = iLoc[N-1];
	for (int k=0; k<Asize; k++)
	    A[k] = 0;
    
	B = new (nothrow) double[size];
	X = new (nothrow) double[size];
	iDiagLoc = new (nothrow) int[size];
    
	if (B == 0 || X == 0 || iDiagLoc == 0 ) {
	    opserr << "WARNING ProfileSPDLinSOE::ProfileSPDLinSOE :";
	    opserr << " ran out of memory for vectors (size) (";
	    opserr << size << ") \n";
	    size = 0; Bsize = 0;
	} else
	    Bsize = size;

	// zero the vectors
	for (int i=0; i<size; i++) {
	    B[i] = 0;
	    X[i] = 0;
	    iDiagLoc[i] = iLoc[i];
	}
    }

    vectX = new Vector(X,size);
    vectB = new Vector(B,size);
    
    the_Solver.setLinearSOE(*this);        
    
    int solverOK = the_Solver.setSize();
    if (solverOK < 0) {
	opserr << "WARNING ProfileSPDLinSOE::ProfileSPDLinSOE :";
	opserr << " solver failed setSize() in constructor\n";
    }
}

    
ProfileSPDLinSOE::~ProfileSPDLinSOE()
{
    if (A != 0) delete [] A;
    if (B != 0) delete [] B;
    if (X != 0) delete [] X;
    if (iDiagLoc != 0) delete [] iDiagLoc;
    if (vectX != 0) delete vectX;    
    if (vectB != 0) delete vectB;    
}


int 
ProfileSPDLinSOE::getNumEqn(void) const
{
    return size;
}

int 
ProfileSPDLinSOE::setSize(Graph &theGraph)
{
    int oldSize = size;
    int result = 0;
    size = theGraph.getNumVertex();

    // check we have enough space in iDiagLoc and iLastCol
    // if not delete old and create new
    if (size > Bsize) { 
	if (iDiagLoc != 0) delete [] iDiagLoc;
	iDiagLoc = new (nothrow) int[size];

	if (iDiagLoc == 0) {
	    opserr << "WARNING ProfileSPDLinSOE::setSize() : ";
	    opserr << " - ran out of memory for iDiagLoc\n";
	    size = 0; Asize = 0;
	    result = -1;
	}
    }

    // zero out iDiagLoc 
    for (int i=0; i<size; i++) {
	iDiagLoc[i] = 0;
    }

    // now we go through the vertices to find the height of each col and
    // width of each row from the connectivity information.
    
    Vertex *vertexPtr;
    VertexIter &theVertices = theGraph.getVertices();

    while ((vertexPtr = theVertices()) != 0) {
	int vertexNum = vertexPtr->getTag();
	const ID &theAdjacency = vertexPtr->getAdjacency();
	int iiDiagLoc = iDiagLoc[vertexNum];
	int *iiDiagLocPtr = &(iDiagLoc[vertexNum]);

	for (int i=0; i<theAdjacency.Size(); i++) {
	    int otherNum = theAdjacency(i);
	    int diff = vertexNum-otherNum;
	    if (diff > 0) {
		if (iiDiagLoc < diff) {
		    iiDiagLoc = diff;
		    *iiDiagLocPtr = diff;
		}
	    } 
	}
    }


    // now go through iDiagLoc, adding 1 for the diagonal element
    // and then adding previous entry to give current location.
    if (iDiagLoc != 0)
	iDiagLoc[0] = 1; // NOTE FORTRAN ARRAY LOCATION

    for (int j=1; j<size; j++) {
	iDiagLoc[j] = iDiagLoc[j] + 1 + iDiagLoc[j-1];
	if (iDiagLoc[j] < 0) {
		// int value overflow here!!
		opserr << "ERROR: too many entries for profileSPD causing integer value overflow. Suggest to use other solvers\n";
		return -1;
	}
	}

    // Ladruno: size > 0 guard -- resizing down to a zero-free-equation model
    // with a stale iDiagLoc read iDiagLoc[-1] here.
    if (iDiagLoc != 0 && size > 0)
    	profileSize = iDiagLoc[size-1];
    else
	profileSize = 0;

    // check if we need more space to hold A
    // if so then go get it
    if (profileSize > Asize) { 

	// delete old space
	if (A != 0)
	    delete [] A;
	
	// get new space
	A = new (nothrow) double[profileSize];
	
        if (A == 0) {
            opserr << "ProfileSPDLinSOE::ProfileSPDLinSOE :";
	    opserr << " ran out of memory for A (size,Profile) (";
	    opserr << size <<", " << profileSize << ") \n";
	    size = 0;  Asize = 0;  profileSize = 0;
	    result = -1;
        }
	else 
	    Asize = profileSize;
    }

    // zero the matrix
    for (int k=0; k<profileSize; k++)
	A[k] = 0;

    isAfactored = false;
    isAcondensed = false;    

    if (size > Bsize) { // we have to get another space for A
	
	// delete the old
	if (B != 0) delete [] B;
	if (X != 0) delete [] X;

	// create the new	
	B = new double[size];
	X = new double[size];
	
        if (B == 0 || X == 0 ) {
            opserr << "ProfileSPDLinSOE::ProfileSPDLinSOE :";
	    opserr << " ran out of memory for vectors (size) (";
	    opserr << size << ") \n";
	    size = 0; Bsize = 0;
	    result = -1;
        }
    }

    // zero the vectors
    for (int l=0; l<size; l++) {
	B[l] = 0;
	X[l] = 0;
    }
    
    // Ladruno: also create when still null -- a zero-free-equation model has
    // size == oldSize == 0 and getB()/getX() would exit(-1) on the null
    // wrappers (whole-process death). See FullGenLinSOE.cpp for the analysis.
    if (size != oldSize || vectX == 0) {

	if (vectX != 0)
	    delete vectX;
	if (vectB != 0)
	    delete vectB;

	vectX = new Vector(X,size);
	vectB = new Vector(B,size);

	if (size > Bsize)
	    Bsize = size;
    }
    
    // invoke setSize() on the Solver
    LinearSOESolver *the_Solver = this->getSolver();
    int solverOK = the_Solver->setSize();
    if (solverOK < 0) {
	opserr << "WARNING ProfileSPDLinSOE::setSize :";
	opserr << " solver failed setSize()\n";
	return solverOK;
    }

    // Ladruno: arm the addA symmetry check for the first few TANGENT
    // ASSEMBLIES of this (possibly new) sparsity pattern -- see the class
    // comment on symGuard/asymBudget/asymPass and PARDISOGenLinSOE's
    // identical setSize/zeroA/addA arrangement.
    asymPass = 0;
    symGuard.newPattern();   // Ladruno WP-221
    if (symGuard.latched == 0)
	asymBudget = ASYM_CHECK_BUDGET;

    return result;
}

int 
ProfileSPDLinSOE::addA(const Matrix &m, const ID &id, double fact)
{
    // check for a quick return 
    if (fact == 0.0)  return 0;
    
    // check that m and id are of similar size
    int idSize = id.Size();
    if (idSize != m.noRows() && idSize != m.noCols()) {
	opserr << "ProfileSPDLinSOE::addA()	- Matrix and ID not of similar sizes\n";
	return -1;
    }

    // Ladruno: DETECT the asymmetry the "we only add upper and inside
    // profile" loops below are about to discard. ProfileSPD is the DEFAULT
    // system in both interpreters, and non-associated plasticity, contact,
    // or a follower-load tangent can be genuinely unsymmetric -- silently
    // keeping only row <= col reflects it into a converged, plausible,
    // WRONG answer with no diagnostic. Reported ONCE per SOE, BUDGETED (see
    // setSize/zeroA), so it never taxes a symmetric model's steady state:
    // the compare below is idSize^2/2 in-cache subtractions against an
    // addA scatter that is already O(idSize^2), done for only
    // ASYM_CHECK_BUDGET assemblies out of every ASYM_RESAMPLE_PERIOD.
    if (symGuard.latched == 0 && (asymBudget > 0 || symGuard.strict || Ladruno::unsymmetricTangentSeen()) &&   // Ladruno #1652
        idSize == m.noRows() && idSize == m.noCols()) {
	if (symGuard.check(m, idSize, asymPass)) {
	    opserr << "WARNING ProfileSPDLinSOE: an assembled element matrix is "
	              "UNSYMMETRIC (max deviation " << symGuard.worstDev
	           << " vs scale " << symGuard.scale
	           << ") at TANGENT ASSEMBLY " << asymPass
	           << " of this pattern, but `system ProfileSPD` (the DEFAULT "
	              "solver) stores only the upper triangle within the "
	              "profile.\n"
	              "     Assembly " << asymPass << " is where to look: if it "
	              "is not the first few, the tangent turned unsymmetric "
	              "DURING the run (yield, contact closing) -- correlate it "
	              "with your load step.\n";
	    if (symGuard.strict)
		opserr << "     -strictSymmetry is set: every further solve with "
		          "this system is REFUSED (analyze/eigen return non-zero).\n";
	    else
		opserr << "     The lower half is being DISCARDED, so this run "
		          "solves the REFLECTED system and may converge to a WRONG "
		          "answer.\n";
	    opserr << "     Use `system FullGeneral`, `UmfPack`, `SparseGEN`, or "
	              "`system Pardiso` (default, unsymmetric CSR) for contact, "
	              "non-associated flow, follower loads, corotational "
	              "transforms, or LadrunoUP. Reported once; query it with "
	              "`ladrunoSymmetryGuard`.\n";
	}
    }

    if (fact == 1.0) { // do not need to multiply
	for (int i=0; i<idSize; i++) {
	    int col = id(i);
	    if (col < size && col >= 0) {
		double *coliiPtr = &A[iDiagLoc[col] -1]; // -1 as fortran indexing 
		int minColRow;
		if (col == 0)
		    minColRow = 0;
		else
		    minColRow = col - (iDiagLoc[col] - iDiagLoc[col-1]) +1;
		for (int j=0; j<idSize; j++) {
		    int row = id(j);
		    if (row <size && row >= 0 && 
			row <= col && row >= minColRow) { 

			// we only add upper and inside profile
			double *APtr = coliiPtr + (row-col);
			 *APtr += m(j,i);
		     }
		}  // for j
	    } 
	}  // for i
    } else {
	for (int i=0; i<idSize; i++) {
	    int col = id(i);
	    if (col < size && col >= 0) {
		double *coliiPtr = &A[iDiagLoc[col] -1]; // -1 as fortran indexing 		
		int minColRow;
		if (col == 0)
		    minColRow = 0;
		else
		    minColRow = col - (iDiagLoc[col] - iDiagLoc[col-1]) +1;
		for (int j=0; j<idSize; j++) {
		    int row = id(j);
		    if (row <size && row >= 0 && 
			row <= col && row >= minColRow) { 

			// we only add upper and inside profile
			double *APtr = coliiPtr + (row-col);
			 *APtr += m(j,i) * fact;
		     }
		}  // for j
	    } 
	}  // for i
    
    }
    return 0;
}


int 
ProfileSPDLinSOE::addColA(const Vector &colData, int col, double fact)
{
  // check for a quick return 
  if (fact == 0.0)  return 0;
  
  if (colData.Size() != size) {
    opserr << "ProfileSPDLinSOE::addColA() - colData size not equal to n\n";
    return -1;
  }

  if (col > size && col < 0) {
    opserr << "ProfileSPDLinSOE::addColA() - col " << col << "outside range 0 to " << size << endln;
    return -1;
  }

  
  if (fact == 1.0) { // do not need to multiply 

    double *coliiPtr = &A[iDiagLoc[col] -1]; // -1 as fortran indexing 
    int minColRow;
    if (col == 0)
      minColRow = 0;
    else
      minColRow = col - (iDiagLoc[col] - iDiagLoc[col-1]) +1;
    for (int row=0; row<size; row++) {
      double data = colData(row);
      if (data != 0) {
	if (row <size && row >= 0 && 
	    row <= col && row >= minColRow) { 
	  
	  // we only add upper and inside profile
	  double *APtr = coliiPtr + (row-col);
	  *APtr += data;
	}
      }
    }

  } else {

    double *coliiPtr = &A[iDiagLoc[col] -1]; // -1 as fortran indexing 
    int minColRow;
    if (col == 0)
      minColRow = 0;
    else
      minColRow = col - (iDiagLoc[col] - iDiagLoc[col-1]) +1;
    for (int row=0; row<size; row++) {
      double data = colData(row);
      if (data != 0) {
	if (row <size && row >= 0 && 
	    row <= col && row >= minColRow) { 
	  
	  // we only add upper and inside profile
	  double *APtr = coliiPtr + (row-col);
	  *APtr += data * fact;
	}
      }
    }
  }
  return 0;
}

    
int 
ProfileSPDLinSOE::addB(const Vector &v, const ID &id, double fact)
{
    
    // check for a quick return 
    if (fact == 0.0)  return 0;

    // check that m and id are of similar size
    int idSize = id.Size();        
    if (idSize != v.Size() ) {
	opserr << "ProfileSPDLinSOE::addB() -";
	opserr << " Vector and ID not of similar sizes\n";
	return -1;
    }    
    
    if (fact == 1.0) { // do not need to multiply if fact == 1.0
	for (int i=0; i<id.Size(); i++) {
	    int pos = id(i);
	    if (pos <size && pos >= 0)
		B[pos] += v(i);
	}
    } else if (fact == -1.0) { // do not need to multiply if fact == -1.0
	for (int i=0; i<id.Size(); i++) {
	    int pos = id(i);
	    if (pos <size && pos >= 0)
		B[pos] -= v(i);
	}
    } else {
	for (int i=0; i<id.Size(); i++) {
	    int pos = id(i);
	    if (pos <size && pos >= 0)
		B[pos] += v(i) * fact;
	}
    }	
    return 0;
}


int
ProfileSPDLinSOE::setB(const Vector &v, double fact)
{
    // check for a quick return 
    if (fact == 0.0)  return 0;


    if (v.Size() != size) {
	opserr << "WARNING BandGenLinSOE::setB() -";
	opserr << " incompatible sizes " << size << " and " << v.Size() << endln;
	return -1;
    }
    
    if (fact == 1.0) { // do not need to multiply if fact == 1.0
	for (int i=0; i<size; i++) {
	    B[i] = v(i);
	}
    } else if (fact == -1.0) {
	for (int i=0; i<size; i++) {
	    B[i] = -v(i);
	}
    } else {
	for (int i=0; i<size; i++) {
	    B[i] = v(i) * fact;
	}
    }	
    return 0;
}

void
ProfileSPDLinSOE::zeroA(void)
{
    double *Aptr = A;
    for (int i=0; i<Asize; i++)
	*Aptr++ = 0;

    isAfactored = false;

    // Ladruno: zeroA runs once per tangent assembly, so it is the only place
    // this SOE can see a pass boundary. Spend one unit of the addA
    // symmetry-check budget here (fixed cost per assembly, independent of
    // model size or Newton-iteration count), and RE-ARM it every
    // ASYM_RESAMPLE_PERIOD passes so late-onset asymmetry (a non-associated
    // flow rule that only yields at step 50, contact closing) is still
    // caught. Re-arming stops for good once symGuard.latched is set.
    asymPass++;

    if (symGuard.latched == 0 && (asymPass % ASYM_RESAMPLE_PERIOD) == 0)
	asymBudget = ASYM_CHECK_BUDGET;
    else if (asymBudget > 0)
	asymBudget--;
}
	
// Ladruno WP-221: -strictSymmetry refuses the solve of a latched system; see
// PARDISOGenLinSOE::solve for why the refusal lives here and not in addA.
int
ProfileSPDLinSOE::solve(void)
{
    if (symGuard.strict && symGuard.latched) {
	if (symGuard.refused++ == 0)
	    opserr << "WARNING ProfileSPDLinSOE::solve - -strictSymmetry: the "
	              "assembled tangent is UNSYMMETRIC (assembly "
	           << symGuard.pass << ", deviation " << symGuard.worstDev
	           << " vs scale " << symGuard.scale << "); refusing to solve "
	              "the half-stored system.\n";
	return -1;
    }
    return LinearSOE::solve();
}

void
ProfileSPDLinSOE::zeroB(void)
{
    double *Bptr = B;
    for (int i=0; i<size; i++)
	*Bptr++ = 0;
}


void 
ProfileSPDLinSOE::setX(int loc, double value)
{
    if (loc < size && loc >=0)
	X[loc] = value;
}

void 
ProfileSPDLinSOE::setX(const Vector &x)
{
  if (x.Size() == size && vectX != 0)
    *vectX = x;
}

// Ladruno: getX()/getB() used to `exit(-1)` on a null wrapper -- whole-process
// death with no Python traceback (a clean exit(), so faulthandler stays silent,
// and the FATAL text goes to opserr, which the pyd redirects). The wrappers are
// allocated in setSize(), which the analysis reaches only after
// ConstraintHandler::handle() succeeds -- and under `constraints LadrunoContact`
// a refused contact makes handle() return -1 BY DESIGN -- so `printB` after a
// failed analyze() killed the interpreter. Measured before the fix: 6 of 10
// `system` choices died this way. Now it reports itself and returns an EMPTY
// result: size 0 is the honest description of an SOE that was never sized,
// OPS_printB already has a `size == 0` branch, and callers inside the analysis
// flow only run post-domainChanged(), where the wrappers exist.
// See tests/test_printa_unsized_soe.py.
static const Vector &
ladrunoEmptyVector(void)
{
    static Vector theEmptyVector;   // default ctor => Size() == 0
    return theEmptyVector;
}

const Vector &
ProfileSPDLinSOE::getX(void)
{
    if (vectX == 0) {
	opserr << "WARNING ProfileSPDLinSOE::getX - the SOE has not been sized "
	          "yet (setSize() has not run, so there is no solution vector); "
	          "returning an empty Vector. Run a successful analyze() first.\n";
	return ladrunoEmptyVector();
    }    
    return *vectX;
}

const Vector &
ProfileSPDLinSOE::getB(void)
{
    if (vectB == 0) {
	opserr << "WARNING ProfileSPDLinSOE::getB - the SOE has not been sized "
	          "yet (setSize() has not run, so there is no right-hand side); "
	          "returning an empty Vector. Run a successful analyze() first.\n";
	return ladrunoEmptyVector();
    }        
    return *vectB;
}

double 
ProfileSPDLinSOE::normRHS(void)
{
    double norm =0.0;
    for (int i=0; i<size; i++) {
	double Yi = B[i];
	norm += Yi*Yi;
    }
    return sqrt(norm);
    
}    


int
ProfileSPDLinSOE::setProfileSPDSolver(ProfileSPDLinSolver &newSolver)
{
    newSolver.setLinearSOE(*this);

    if (size != 0) {
	int solverOK = newSolver.setSize();
	if (solverOK < 0) {
	    opserr << "WARNING:ProfileSPDLinSOE::setSolver :";
	    opserr << "the new solver could not setSeize() - staying with old\n";
	    return -1;
	}
    }
    
    return this->setSolver(newSolver);
}


int 
ProfileSPDLinSOE::sendSelf(int cTag, Channel &theChannel)
{
    return 0;
}


int 
ProfileSPDLinSOE::recvSelf(int cTag, Channel &theChannel, FEM_ObjectBroker &theBroker)
{
    return 0;
}
