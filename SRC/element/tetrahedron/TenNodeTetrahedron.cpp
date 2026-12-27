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

// ============================================================================
// 2022 By Jose Abell and José Larenas @ Universidad de los Andes, Chile
// www.joseabell.com | https://github.com/jaabell | jaabell@miuandes.cl
// ============================================================================
// Please read detailed description in TenNodeTetrahedron.h.
// ============================================================================

#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#include <ID.h>
#include <Vector.h>
#include <Matrix.h>
#include <Element.h>
#include <Node.h>
#include <Domain.h>
#include <ErrorHandler.h>
#include <TenNodeTetrahedron.h>
// #include <shp3d.h>
#include <Renderer.h>
#include <ElementResponse.h>
#include <Parameter.h>
#include <ElementalLoad.h>

#include <Channel.h>
#include <FEM_ObjectBroker.h>
#include <elementAPI.h>
#include <LadrunoResponseTokens.h>   // Ladruno: canonical recorder-token aliases
#include <map>

// Ladruno (ADR-88): H5DRM free-field interpolation -- local nodes 0-3 are the
// 4 corners (PRIMARY, no interpolation); local nodes 4-9 are the 6 mid-edge
// nodes (SECONDARY). Table read directly off this class's OWN shp[3][4..9]
// definition further down in this file (the historical N8<->N9 swap, marked
// there with "// *", is already baked into this table -- do not "fix" it to
// look like a naive sequential 0-1/1-2/2-0/... pattern, that would silently
// break this class's actual node order).
bool TenNodeTetrahedron::getDRMInterpolation(int localNode,
                                              std::vector<int>& primaryLocalNodes,
                                              std::vector<double>& weights) const
{
    static const int edgeV[6][2] = {
        {0, 1},   // local 4 : shp[3][4] = 4*zeta0*zeta1
        {1, 2},   // local 5 : shp[3][5] = 4*zeta1*zeta2
        {0, 2},   // local 6 : shp[3][6] = 4*zeta2*zeta0
        {0, 3},   // local 7 : shp[3][7] = 4*zeta0*zeta4
        {2, 3},   // local 8 : shp[3][8] = 4*zeta2*zeta4  (post-swap, see "// *")
        {1, 3}    // local 9 : shp[3][9] = 4*zeta1*zeta4  (post-swap, see "// *")
    };

    if (localNode < 4 || localNode > 9)
        return false; // corner node -- must match a real H5DRM station directly

    const int edgeIdx = localNode - 4;
    primaryLocalNodes.assign({edgeV[edgeIdx][0], edgeV[edgeIdx][1]});
    weights.assign({0.5, 0.5});
    return true;
}

void* OPS_TenNodeTetrahedron()
{
    if (OPS_GetNumRemainingInputArgs() < 12)
    {
        opserr << "WARNING insufficient arguments\n";
        opserr << "Want: element TenNodeTetrahedron eleTag? Node1? Node2? Node3? Node4? Node5? Node6? Node7? Node8? Node9? Node10? matTag? <doInitDisp?>\n";
        return 0;
    }

    int idata[12];
    int num = 12;
    if (OPS_GetIntInput(&num, idata) < 0)
    {
        opserr << "WARNING: invalid integer data\n";
        return 0;
    }

    NDMaterial* mat = OPS_getNDMaterial(idata[11]);
    if (mat == 0)
    {
        opserr << "WARNING material not found\n";
        opserr << "material tag: " << idata[11];
        opserr << "\nTenNodeTetrahedron element: " << idata[0] << endln;
    }

    double data[3] = {0, 0, 0};
    num = OPS_GetNumRemainingInputArgs();

    if (num > 3)
    {
        num = 3;
    }
    if (num > 0)
    {
        if (OPS_GetDoubleInput(&num, data) < 0)
        {
            opserr << "WARNING: invalid double data\n";
            return 0;
        }
    }

    num = OPS_GetNumRemainingInputArgs();
    
    int do_init_disp_int = 0;
    bool do_init_disp = false;


    while (OPS_GetNumRemainingInputArgs() > 0) 
    {
        const char* type = OPS_GetString(); // Fetch the next string from input
        if (strcmp(type, "-doInitDisp") == 0) 
        {
            num = 1;
            OPS_GetIntInput(&num, &do_init_disp_int); 
        }
    }

    do_init_disp = (bool) do_init_disp_int; 

    Element* the_new_element_ptr = new TenNodeTetrahedron(idata[0], idata[1], idata[2], idata[3], idata[4], idata[5], idata[6], idata[7], idata[8], idata[9], idata[10], *mat, data[0], data[1], data[2], do_init_disp);

    if (the_new_element_ptr == NULL)
    {
        opserr << "OPS_TenNodeTetrahedron() - Could not create pointer to new TenNodeTetrahedron object" << endln;
        return 0;
    }

    return the_new_element_ptr;
}

void* OPS_TenNodeTetrahedron(const ID& info)
{
    if (info.Size() == 0) {
        opserr << "WARNING: info is empty -- TenNodeTetrahedron\n";
        return 0;
    }

    // save data
    static std::map<int, Vector> meshdata;
    int idata[6];
    double data[3] = {0, 0, 0};
    if (info(0) == 1) {

        // check input
        if (info.Size() < 2) {
            opserr << "WARNING: need info -- inmesh, meshtag\n";
            return 0;
        }
        if (OPS_GetNumRemainingInputArgs() < 1) {
            opserr << "WARNING insufficient arguments:\n";
            opserr << "matTag <b1, b2, b3>\n";
            return 0;
        }

        // get tag
        int numdata = 1;
        if (OPS_GetIntInput(&numdata, &idata[5]) < 0) {
            opserr << "WARNING: failed to get material tag -- TenNodeTetrahedron\n";
            return 0;
        }

        // get body forces
        numdata = OPS_GetNumRemainingInputArgs();
        if (numdata > 3) {
            numdata = 3;
        }
        if (numdata > 0) {
            if (OPS_GetDoubleInput(&numdata, data) < 0) {
                opserr << "WARNING: failed to get body force -- TenNodeTetrahedron\n";
                return 0;
            }
        }

        // save data for a mesh
        Vector& mdata = meshdata[info(1)];
        mdata.resize(4);
        mdata(0) = (double)idata[5];
        for (int i = 0; i < 3; ++i) {
            mdata(i + 1) = data[i];
        }
        return &meshdata;
    }

    // load data
    if (info(0) == 2) {
        if (info.Size() < 7) {
            opserr << "WARNING: need info -- inmesh, meshtag, eleTag, nd1, nd2, nd3, nd4\n";
            return 0;
        }

        // get data for a mesh
        Vector& mdata = meshdata[info(1)];
        if (mdata.Size() < 4) {
            return 0;
        }

        idata[5] = (int)mdata(0);
        for (int i = 0; i < 3; ++i) {
            data[i] = mdata(i + 1);
        }

        for (int i = 2; i < 7; ++i) {
            idata[i - 2] = info(i);
        }

        // check material
        NDMaterial* mat = OPS_getNDMaterial(idata[5]);
        if (mat == 0) {
            opserr << "WARNING material not found\n";
            opserr << "material tag: " << idata[5];
            opserr << "\nTenNodeTetrahedron element: " << idata[0] << endln;
        }

        return new TenNodeTetrahedron(idata[0], idata[1], idata[2], idata[3], idata[4], idata[5], idata[6], idata[7], idata[8], idata[9], idata[10], *mat, data[0], data[1], data[2]);
    }

    return 0;

}

//static data
double  TenNodeTetrahedron::xl[3][NumNodes] ;
Matrix  TenNodeTetrahedron::stiff(NumDOFsTotal, NumDOFsTotal) ;
Vector  TenNodeTetrahedron::resid(NumDOFsTotal) ;
Matrix  TenNodeTetrahedron::mass(NumDOFsTotal, NumDOFsTotal) ;
Matrix  TenNodeTetrahedron::damping(NumDOFsTotal, NumDOFsTotal) ;


//quadrature data
const double  TenNodeTetrahedron::root3 = sqrt(3.0) ;
const double  TenNodeTetrahedron::one_over_root3 = 1.0 / root3 ;

const double  TenNodeTetrahedron::alpha = (5.0 + 3.0*sqrt(5.0))/20. ;
const double  TenNodeTetrahedron::beta = (5.0 - sqrt(5.0))/20. ;

const double  TenNodeTetrahedron::sg[] = { alpha, beta, beta, beta} ;

const double  TenNodeTetrahedron::wg[] = { 1.0 / 24.0 } ;


Matrix TenNodeTetrahedron::B(NumStressComponents, NumDOFsPerNode) ;

//null constructor
TenNodeTetrahedron::TenNodeTetrahedron( )
    : Element( 0, ELE_TAG_TenNodeTetrahedron ),
      connectedExternalNodes(NumNodes), applyLoad(0), load(0), Ki(0), do_init_disp(false)
{
    B.Zero();

    for (int i = 0; i < NumNodes; i++ ) {
        nodePointers[i] = 0;
    }

    b[0] = 0.0;
    b[1] = 0.0;
    b[2] = 0.0;

    materialPointers[0] = 0;

    for (int i = 0; i < NumNodes; ++i)
    {
        initDisp[i] = Vector(3);
        initDisp[i].Zero();
    }
    do_update = true;
}


//*********************************************************************
//full constructor
TenNodeTetrahedron::TenNodeTetrahedron(int tag,
                                       int node1,
                                       int node2,
                                       int node3,
                                       int node4,
                                       int node5,
                                       int node6,
                                       int node7,
                                       int node8,
                                       int node9,
                                       int node10,
                                       NDMaterial &theMaterial,
                                       double b1, double b2, double b3, bool do_init_disp_)
    : Element(tag, ELE_TAG_TenNodeTetrahedron),
      connectedExternalNodes(NumNodes), applyLoad(0), load(0), Ki(0), do_init_disp(do_init_disp_)
{
    // opserr << "TenNodeTetrahedron::constructor - START\n";
    B.Zero();
    do_update = true;
    connectedExternalNodes(0) = node1 ;
    connectedExternalNodes(1) = node2 ;
    connectedExternalNodes(2) = node3 ;
    connectedExternalNodes(3) = node4 ;
    connectedExternalNodes(4) = node5 ;
    connectedExternalNodes(5) = node6 ;
    connectedExternalNodes(6) = node7 ;
    connectedExternalNodes(7) = node8 ;
    connectedExternalNodes(8) = node9 ;
    connectedExternalNodes(9) = node10 ;


    // opserr << "TenNodeTetrahedron::constructor - material copy\n";
    for (int i = 0; i < NumGaussPoints; i++ )
    {
        materialPointers[i] = theMaterial.getCopy("ThreeDimensional") ;
        if (materialPointers[i] == 0)
        {
            opserr << "TenNodeTetrahedron::constructor - failed to get a material of type: ThreeDimensional\n";
            exit(-1);
        } //end if
        nodePointers[i] = 0;
    } //end for i

    // Body forces
    b[0] = b1;
    b[1] = b2;
    b[2] = b3;

    // opserr << "TenNodeTetrahedron::constructor - init disp\n";

    for (int i = 0; i < NumNodes; ++i)
    {
        initDisp[i] = Vector(3);
        initDisp[i].Zero();
    }
    // opserr << "TenNodeTetrahedron::constructor - END\n";
}
//******************************************************************


//destructor
TenNodeTetrahedron::~TenNodeTetrahedron( )
{

    // opserr << "TenNodeTetrahedron::~TenNodeTetrahedron - START\n";
    for (int i = 0 ; i < NumGaussPoints; i++ ) {
        delete materialPointers[i] ;
    } //end for i

    if (load != 0)
        delete load;

    if (Ki != 0)
        delete Ki;

    // opserr << "TenNodeTetrahedron::~TenNodeTetrahedron - END\n";
}


//set domain
void  TenNodeTetrahedron::setDomain( Domain *theDomain )
{
    // opserr << "TenNodeTetrahedron::setDomain( Domain *theDomain ) tag = " << this->getTag() << endln;
    int i ;

    //node pointers
    for ( i = 0; i < NumNodes; i++ )
    {
        nodePointers[i] = theDomain->getNode( connectedExternalNodes(i) ) ;

        if(do_init_disp)
        {
            initDisp[i] = nodePointers[i]->getDisp();
        }
    }

    this->DomainComponent::setDomain(theDomain);

    // opserr << "TenNodeTetrahedron::setDomain - END\n";
}


//get the number of external nodes
int  TenNodeTetrahedron::getNumExternalNodes( ) const
{
    return NumNodes ;
}


//return connected external nodes
const ID&  TenNodeTetrahedron::getExternalNodes( )
{
    return connectedExternalNodes ;
}

Node **
TenNodeTetrahedron::getNodePtrs(void)
{
    return nodePointers ;
}

//return number of dofs
int  TenNodeTetrahedron::getNumDOF( )
{
    return NumDOFsTotal ;
}


//commit state
int  TenNodeTetrahedron::commitState( )
{
    int success = 0 ;

    // call element commitState to do any base class stuff
    if ((success = this->Element::commitState()) != 0) {
        opserr << "TenNodeTetrahedron::commitState () - failed in base class";
    }


    for (int i = 0; i < NumGaussPoints; i++ )
        success += materialPointers[i]->commitState( ) ;

    return success ;
}


//revert to last commit
int  TenNodeTetrahedron::revertToLastCommit( )
{
    int i ;
    int success = 0 ;

    for ( i = 0; i < NumGaussPoints; i++ )
        success += materialPointers[i]->revertToLastCommit( ) ;

    return success ;
}


//revert to start
int  TenNodeTetrahedron::revertToStart( )
{
    int i ;
    int success = 0 ;

    for ( i = 0; i < NumGaussPoints; i++ )
        success += materialPointers[i]->revertToStart( ) ;

    return success ;
}

//print out element data
void  TenNodeTetrahedron::Print(OPS_Stream &s, int flag)
{
    if (flag == 2) {

        s << "#TenNodeTetrahedron\n";

        int i;
        const int numNodes = NumNodes;
        const int nstress = NumStressComponents;

        for (i = 0; i < numNodes; i++) {
            const Vector &nodeCrd = nodePointers[i]->getCrds();
            const Vector &nodeDisp = nodePointers[i]->getDisp();
            s << "#NODE " << nodeCrd(0) << " " << nodeCrd(1) << " " << nodeCrd(2)
              << " " << nodeDisp(0) << " " << nodeDisp(1) << " " << nodeDisp(2) << endln;
        }

        // spit out the section location & invoke print on the scetion
        const int numMaterials = 1;

        static Vector avgStress(nstress);
        static Vector avgStrain(nstress);
        avgStress.Zero();
        avgStrain.Zero();
        for (i = 0; i < numMaterials; i++) {
            avgStress += materialPointers[i]->getStress();
            avgStrain += materialPointers[i]->getStrain();
        }
        avgStress /= numMaterials;
        avgStrain /= numMaterials;

        s << "#AVERAGE_STRESS ";
        for (i = 0; i < nstress; i++)
            s << avgStress(i) << " ";
        s << endln;

        s << "#AVERAGE_STRAIN ";
        for (i = 0; i < nstress; i++)
            s << avgStrain(i) << " ";
        s << endln;

        /*
        for (i=0; i<numMaterials; i++) {
          s << "#MATERIAL\n";
          //      materialPointers[i]->Print(s, flag);
          s << materialPointers[i]->getStress();
        }
        */
    }

    if (flag == OPS_PRINT_CURRENTSTATE) {

        s << "Standard TenNodeTetrahedron \n";
        s << "Element Number: " << this->getTag() << endln;
        s << "Nodes: " << connectedExternalNodes;

        s << "Material Information : \n ";
        materialPointers[0]->Print(s, flag);

        s << endln;

        // s << "DEBUGME!" << endln;

        s << "Body Forces: " << b[0] << " " << b[1] << " " << b[2] << endln;

        // s << "DEBUGME!" << endln;

        s << "Resisting Force (no inertia): " << this->getResistingForce();
    }

    if (flag == OPS_PRINT_PRINTMODEL_JSON) {
        s << "\t\t\t{";
        s << "\"name\": " << this->getTag() << ", ";
        s << "\"type\": \"TenNodeTetrahedron\", ";
        s << "\"nodes\": [" << connectedExternalNodes(0) << ", ";
        for (int i = 1; i < 2; i++)
            s << connectedExternalNodes(i) << ", ";
        s << connectedExternalNodes(3) << "], ";
        s << "\"bodyForces\": [" << b[0] << ", " << b[1] << ", " << b[2] << "], ";
        s << "\"material\": \"" << materialPointers[0]->getTag() << "\"}";
    }
}


//return stiffness matrix
const Matrix&  TenNodeTetrahedron::getTangentStiff( )
{
    int tang_flag = 1 ; //get the tangent

    //do tangent and residual here
    formResidAndTangent( tang_flag ) ;

    return stiff ;
}

//return secant matrix
//const Matrix&  TenNodeTetrahedron::getSecantStiff( )

const Matrix&  TenNodeTetrahedron::getInitialStiff( )

{
    if (Ki != 0)
        return *Ki;

    //strains ordered : eps11, eps22, eps33, 2*eps12, 2*eps23, 2*eps31
    static const int ndm = 3 ;
    static const int ndf = NumDOFsPerNode ;
    static const int nstress = NumStressComponents ;
    static const int numberNodes = NumNodes ;
    static const int numberGauss = NumGaussPoints ;
    static const int nShape = 4 ;

    int i, j, k, p, q ;
    int jj, kk ;


    static double volume ;
    static double xsj ;  // determinant jacaobian matrix
    static double dvol[numberGauss] ; //volume element
    static double gaussPoint[ndm] ;
    static Vector strain(nstress) ;  //strain
    static double shp[nShape][numberNodes] ;  //shape functions at a gauss point
    static double Shape[nShape][numberNodes][numberGauss] ; //all the shape functions
    static Matrix stiffJK(ndf, ndf) ; //nodeJK stiffness
    static Matrix dd(nstress, nstress) ; //material tangent


    //---------B-matrices------------------------------------

    static Matrix BJ(nstress, ndf) ;     // B matrix node J

    static Matrix BJtran(ndf, nstress) ;

    static Matrix BK(nstress, ndf) ;     // B matrix node k

    static Matrix BJtranD(ndf, nstress) ;

    //-------------------------------------------------------


    //zero stiffness and residual
    stiff.Zero( ) ;

    //compute basis vectors and local nodal coordinates
    computeBasis( ) ;

    //gauss loop to compute and save shape functions

    int count = 0 ;
    volume = 0.0 ;

    // for ( i = 0; i < NumGaussPointsm; i++ )
    {
        // for ( j = 0; j < NumGaussPointsm; j++ )
        {
            for ( k = 0; k < numberGauss; k++ )
            {

                // i = j = k = 0; // Just one Gauss point in a tet

                gaussPoint[0] = sg[k] ;
                gaussPoint[1] = sg[abs(1-k)] ;
                gaussPoint[2] = sg[abs(2-k)] ;

                // sg = [alpha, beta, beta, beta]
                // k = 0: alpha beta beta
                // k = 1: beta alpha beta
                // k = 2: beta beta alpha
                // k = 3: beta beta beta

                //get shape functions
                shp3d( gaussPoint, xsj, shp, xl ) ;

                //save shape functions
                for ( p = 0; p < nShape; p++ )
                {
                    for ( q = 0; q < numberNodes; q++ )
                    {
                        Shape[p][q][count] = shp[p][q] ;
                        // Ladruno: removed a stray unconditional debug print (upstream commit
                        // 887ea413ef) -- with ~565K elements x 4 Gauss points x 4x10 shape-table
                        // entries this floods stdout with ~90M lines per MPI rank, which killed
                        // real ADR-88 SLURM jobs (SIGKILL, huge .out files) well before any
                        // memory limit was the actual cause. See LEDGER_quirks.md.
                    }
                } // end for p

                //volume element to also be saved
                dvol[count] = wg[0] * xsj ;

                volume += dvol[count] ;

                count++ ;
            } //end for k
        } //end for j
    } // end for i


    //gauss loop
    for ( i = 0; i < numberGauss; i++ )
    {

        //extract shape functions from saved array
        for ( p = 0; p < nShape; p++ )
        {
            for ( q = 0; q < numberNodes; q++ )
            {
                shp[p][q]  = Shape[p][q][i] ;
            }
        } // end for p


        dd = materialPointers[i]->getInitialTangent( ) ;
        dd *= dvol[i] ;

        jj = 0;
        for ( j = 0; j < numberNodes; j++ )
        {

            BJ = computeB( j, shp ) ;

            //transpose
            //BJtran = transpose( nstress, ndf, BJ ) ;
            for (p = 0; p < ndf; p++)
            {
                for (q = 0; q < nstress; q++)
                {
                    BJtran(p, q) = BJ(q, p) ;
                }
            }//end for p

            //BJtranD = BJtran * dd ;
            BJtranD.addMatrixProduct(0.0,  BJtran, dd, 1.0) ;

            kk = 0 ;
            for ( k = 0; k < numberNodes; k++ )
            {

                BK = computeB( k, shp ) ;


                //stiffJK =  BJtranD * BK  ;
                stiffJK.addMatrixProduct(0.0,  BJtranD, BK, 1.0) ;

                for ( p = 0; p < ndf; p++ )
                {
                    for ( q = 0; q < ndf; q++ )
                    {
                        stiff( jj + p, kk + q ) += stiffJK( p, q ) ;
                    }
                } //end for p
                kk += ndf ;
            } // end for k loop

            jj += ndf ;
        } // end for j loop
    } //end for i gauss loop


    // opserr << "STIFF = " << stiff << endln;

    Ki = new Matrix(stiff);

    return stiff ;
}


//return mass matrix
const Matrix&  TenNodeTetrahedron::getMass( )
{
    int tangFlag = 1 ;

    formInertiaTerms( tangFlag ) ;

    return mass ;
}



void  TenNodeTetrahedron::zeroLoad( )
{
    if (load != 0)
        load->Zero();

    applyLoad = 0;

    appliedB[0] = 0.0;
    appliedB[1] = 0.0;
    appliedB[2] = 0.0;


    return ;
}


int
TenNodeTetrahedron::addLoad(ElementalLoad *theLoad, double loadFactor)
{
    int type;
    const Vector &data = theLoad->getData(type, loadFactor);

    if (type == LOAD_TAG_BrickSelfWeight) {
        applyLoad = 1;
        appliedB[0] += loadFactor * b[0];
        appliedB[1] += loadFactor * b[1];
        appliedB[2] += loadFactor * b[2];
        return 0;
    } else if (type == LOAD_TAG_SelfWeight) {
        // added compatibility with selfWeight class implemented for all continuum elements, C.McGann, U.W.
        applyLoad = 1;
        appliedB[0] += loadFactor * data(0) * b[0];
        appliedB[1] += loadFactor * data(1) * b[1];
        appliedB[2] += loadFactor * data(2) * b[2];
        // if( loadFactor > 0)
        // {
        //     opserr << "loadfactor = " << loadFactor << endln;
        //       opserr << "      data = " << data;
        //       opserr << "      b    = " << b[0] << " " << b[1] << " " << b[2] << "\n"   ;
        //       opserr << "      appliedB    = " << appliedB[0] << " " << appliedB[1] << " " << appliedB[2] << "\n"   ;
        //     }
        return 0;
    } else {
        opserr << "TenNodeTetrahedron::addLoad() - ele with tag: " << this->getTag() << " does not deal with load type: " << type << "\n";
        return -1;
    }

    return -1;
}

int
TenNodeTetrahedron::addInertiaLoadToUnbalance(const Vector &accel)
{
    static const int numberNodes = NumNodes ;   // Ladruno (#1563): was 4, from the 4-node element
    static const int numberGauss = NumGaussPoints ; // Ladruno (#1566): check all 4 material points, not point 0 only
    static const int ndf = 3 ;

    int i;

    // check to see if have mass
    int haveRho = 0;
    for (i = 0; i < numberGauss; i++) {
        if (materialPointers[i]->getRho() != 0.0)
            haveRho = 1;
    }

    if (haveRho == 0)
        return 0;

    // Compute mass matrix
    int tangFlag = 1 ;
    formInertiaTerms( tangFlag ) ;

    // store computed RV for nodes in resid vector
    int count = 0;
    for (i = 0; i < numberNodes; i++)
    {
        const Vector &Raccel = nodePointers[i]->getRV(accel);
        for (int j = 0; j < ndf; j++)
            resid(count++) = Raccel(j);
    }

    // create the load vector if one does not exist
    if (load == 0)
        load = new Vector(numberNodes * ndf);

    // add -M * RV(accel) to the load vector
    load->addMatrixVector(1.0, mass, resid, -1.0);

    return 0;
}


//get residual
const Vector&  TenNodeTetrahedron::getResistingForce( )
{
    int tang_flag = 0 ; //don't get the tangent

    formResidAndTangent( tang_flag ) ;

    if (load != 0)
        resid -= *load;

    return resid ;
}


//get residual with inertia terms
const Vector&  TenNodeTetrahedron::getResistingForceIncInertia( )
{
    static Vector res(12); res.Zero();

    int tang_flag = 0 ; //don't get the tangent

    //do tangent and residual here
    formResidAndTangent( tang_flag ) ;

    formInertiaTerms( tang_flag ) ;

    res = resid;

    // add the damping forces if rayleigh damping
    if (alphaM != 0.0 || betaK != 0.0 || betaK0 != 0.0 || betaKc != 0.0)
        res += this->getRayleighDampingForces();

    if (load != 0)
        res -= *load;

    return res;
}


namespace {
// Ladruno (#1566): 14-point, degree-5 symmetric quadrature rule on the
// tetrahedron with strictly positive weights and strictly interior points.
// Source: N. J. Walkington, "Quadrature on Simplices of Arbitrary Dimension",
// Technical Report, Center for Nonlinear Analysis, Carnegie Mellon University
// (2000), Table 3.1 (also tabulated in L. Zhang, T. Cui & H. Liu, "A set of
// symmetric quadrature rules on triangles and tetrahedra", J. Comput. Math.
// 27(1):89-96, 2009, Table 4.1). Orbits: 4*(a,b,b,b) + 4*(c,d,d,d) +
// 6*(e,e,f,f). Weights follow TenNodeTetrahedron::shp3d's xsj convention
// (sum(w) = 1/6, the reference tetrahedron volume; verified on all 126
// barycentric monomials of degree <= 5 to 2.8e-17 in IEEE-754 double).
struct Tet10MassRule {
    static constexpr int NGP = 14;
    static constexpr int NEN = 10;

    double zeta[NGP][4];       // barycentric coordinates (z0, z1, z2, z3)
    double w[NGP];             // weights summing to 1/6
    double N[NGP][NEN];        // precomputed shape values N_a(zeta_q)
    double rhoMap[NGP][4];     // linear map from 4 stiffness GPs: (z_k - beta)/(alpha - beta)
    double refMass[NEN][NEN];  // sum_q w_q * N_j(q) * N_k(q) for straight-sided uniform rho

    Tet10MassRule() {
        const double b  = 0.31088591926330060980;
        const double a  = 1.0 - 3.0 * b;            // 0.06734224221009817061
        const double w1 = 0.01878132095300264180;   // 6*w1 = 0.11268792571801585080

        const double d  = 0.09273525031089122640;
        const double c  = 1.0 - 3.0 * d;            // 0.72179424906732632079
        const double w2 = 0.01224884051939365826;   // 6*w2 = 0.07349304311636194954

        const double e  = 0.04550370412564964949;
        const double f  = 0.5 - e;                  // 0.45449629587435035051
        const double w3 = 0.00709100346284691107;   // 6*w3 = 0.04254602077708146644

        const double pts[NGP][4] = {
            {a, b, b, b}, {b, a, b, b}, {b, b, a, b}, {b, b, b, a},
            {c, d, d, d}, {d, c, d, d}, {d, d, c, d}, {d, d, d, c},
            {e, e, f, f}, {e, f, e, f}, {e, f, f, e},
            {f, e, e, f}, {f, e, f, e}, {f, f, e, e}
        };
        const double wts[NGP] = {
            w1, w1, w1, w1,
            w2, w2, w2, w2,
            w3, w3, w3, w3, w3, w3
        };

        // The 4 stiffness points are permutations of (alpha, beta, beta, beta),
        // defining a unique linear density field rho(zeta) = sum_k rhoMap[q][k] * rho_k
        // with rhoMap[q][k] = (zeta_k - beta) / (alpha - beta) and 1/(alpha - beta) = sqrt(5).
        const double sqrt5 = sqrt(5.0);
        const double beta  = (5.0 - sqrt5) / 20.0;
        const double invAB = sqrt5;

        for (int j = 0; j < NEN; ++j)
            for (int k = 0; k < NEN; ++k)
                refMass[j][k] = 0.0;

        for (int q = 0; q < NGP; ++q) {
            const double z0 = pts[q][0];
            const double z1 = pts[q][1];
            const double z2 = pts[q][2];
            const double z3 = pts[q][3];
            zeta[q][0] = z0;
            zeta[q][1] = z1;
            zeta[q][2] = z2;
            zeta[q][3] = z3;
            w[q] = wts[q];

            // Quadratic Lagrange shape values matching shp3d (note N8<->N9 swap).
            N[q][0] = z0 * (2.0 * z0 - 1.0);
            N[q][1] = z1 * (2.0 * z1 - 1.0);
            N[q][2] = z2 * (2.0 * z2 - 1.0);
            N[q][3] = z3 * (2.0 * z3 - 1.0);
            N[q][4] = 4.0 * z0 * z1;
            N[q][5] = 4.0 * z1 * z2;
            N[q][6] = 4.0 * z2 * z0;
            N[q][7] = 4.0 * z0 * z3;
            N[q][8] = 4.0 * z2 * z3;   // * matches shp[3][8] = 4*zeta[2]*zeta4
            N[q][9] = 4.0 * z1 * z3;   // * matches shp[3][9] = 4*zeta[1]*zeta4

            for (int k = 0; k < 4; ++k)
                rhoMap[q][k] = (zeta[q][k] - beta) * invAB;

            for (int j = 0; j < NEN; ++j) {
                const double wNj = w[q] * N[q][j];
                for (int k = 0; k < NEN; ++k)
                    refMass[j][k] += wNj * N[q][k];
            }
        }
    }
};

const Tet10MassRule &getTet10MassRule() {
    static const Tet10MassRule rule;
    return rule;
}
} // namespace


// Ladruno (#1566): Jacobian determinant only (same raw determinant xsj = 6*Jdet
// convention as shp3d, including the historical N8<->N9 swap) without computing
// the 30 physical shape derivatives unused by formInertiaTerms.
double TenNodeTetrahedron::jacobianDet(const double zeta[4],
                                       const double crd[3][NumNodes])
{
    const double z0 = zeta[0];
    const double z1 = zeta[1];
    const double z2 = zeta[2];
    const double z3 = zeta[3];
    const double c0 = 4.0 * z0 - 1.0;
    const double c1 = 4.0 * z1 - 1.0;
    const double c2 = 4.0 * z2 - 1.0;
    const double c3 = 4.0 * z3 - 1.0;
    const double f0 = 4.0 * z0;
    const double f1 = 4.0 * z1;
    const double f2 = 4.0 * z2;
    const double f3 = 4.0 * z3;

    double t[3][3];
    for (int d = 0; d < 3; ++d) {
        const double *x = crd[d];
        const double J1 = x[0]*c0 + x[4]*f1 + x[6]*f2 + x[7]*f3;
        const double J2 = x[1]*c1 + x[4]*f0 + x[5]*f2 + x[9]*f3;
        const double J3 = x[2]*c2 + x[5]*f1 + x[6]*f0 + x[8]*f3;
        const double J4 = x[3]*c3 + x[7]*f0 + x[8]*f2 + x[9]*f1;
        t[d][0] = J2 - J1;
        t[d][1] = J3 - J1;
        t[d][2] = J4 - J1;
    }

    return t[0][0] * (t[1][1] * t[2][2] - t[1][2] * t[2][1])
         - t[0][1] * (t[1][0] * t[2][2] - t[1][2] * t[2][0])
         + t[0][2] * (t[1][0] * t[2][1] - t[1][1] * t[2][0]);
}


//*********************************************************************
//form inertia terms

void   TenNodeTetrahedron::formInertiaTerms( int tangFlag )
{
    // Ladruno (#1566): integrate N^T N with the 14-point degree-5 positive-weight
    // rule (Walkington 2000) instead of the 4 stiffness points, which capped the
    // consistent mass matrix at rank 4 per direction (leaving 6 massless modes per
    // direction, including the mesh-independent corners=6 / midsides=1 mode).
    // Stiffness, stress points, and static results are untouched.
    // All working buffers are stack-local so thread safety is no worse than the
    // class-static mass/resid return contract.
    if (!do_update) {
        if (tangFlag == 1)
            mass.Zero();
        return;
    }

    // Density comes from the 4 material points. If all 4 are zero, skip work.
    const double rho0 = materialPointers[0]->getRho();
    const double rho1 = materialPointers[1]->getRho();
    const double rho2 = materialPointers[2]->getRho();
    const double rho3 = materialPointers[3]->getRho();
    if (rho0 == 0.0 && rho1 == 0.0 && rho2 == 0.0 && rho3 == 0.0) {
        if (tangFlag == 1)
            mass.Zero();
        return;
    }

    const bool uniformRho = (rho0 == rho1 && rho0 == rho2 && rho0 == rho3);

    // Read nodal coordinates into a stack-local array and check whether the
    // element is straight-sided (all 6 mid-edge nodes at edge midpoints).
    // Edge table matches shp[3][4..9] (with the N8<->N9 swap).
    double crd[3][NumNodes];
    for (int i = 0; i < NumNodes; ++i) {
        const Vector &coorI = nodePointers[i]->getCrds();
        crd[0][i] = coorI(0);
        crd[1][i] = coorI(1);
        crd[2][i] = coorI(2);
    }

    static const int edgeV[6][2] = {
        {0, 1}, {1, 2}, {0, 2}, {0, 3}, {2, 3}, {1, 3}
    };
    bool isStraight = true;
    for (int e = 0; e < 6; ++e) {
        const int a = edgeV[e][0];
        const int b = edgeV[e][1];
        double d2 = 0.0;
        double L2 = 0.0;
        for (int d = 0; d < 3; ++d) {
            const double diff = crd[d][4 + e] - 0.5 * (crd[d][a] + crd[d][b]);
            const double edge = crd[d][b] - crd[d][a];
            d2 += diff * diff;
            L2 += edge * edge;
        }
        if (d2 > 1.0e-28 * L2) {
            isStraight = false;
            break;
        }
    }

    const Tet10MassRule &rule = getTet10MassRule();

    // Fast path: straight-sided element with uniform density.
    // The Jacobian determinant xsj is constant across the element, so M =
    // (rho * xsj) * refMass with zero per-point Jacobian evaluations.
    if (isStraight && uniformRho) {
        const double t1 = crd[0][1] - crd[0][0];
        const double t2 = crd[0][2] - crd[0][0];
        const double t3 = crd[0][3] - crd[0][0];
        const double t4 = crd[1][1] - crd[1][0];
        const double t5 = crd[1][2] - crd[1][0];
        const double t6 = crd[1][3] - crd[1][0];
        const double t7 = crd[2][1] - crd[2][0];
        const double t8 = crd[2][2] - crd[2][0];
        const double t9 = crd[2][3] - crd[2][0];
        const double xsj = t1 * (t5 * t9 - t6 * t8)
                         - t2 * (t4 * t9 - t6 * t7)
                         + t3 * (t4 * t8 - t5 * t7);
        const double scale = rho0 * xsj;

        if (tangFlag == 1) {
            mass.Zero();
            for (int j = 0; j < NumNodes; ++j) {
                const int jj = 3 * j;
                const double dval = scale * rule.refMass[j][j];
                mass(jj,     jj)     = dval;
                mass(jj + 1, jj + 1) = dval;
                mass(jj + 2, jj + 2) = dval;
                for (int k = j + 1; k < NumNodes; ++k) {
                    const int kk = 3 * k;
                    const double val = scale * rule.refMass[j][k];
                    mass(jj,     kk)     = val;
                    mass(jj + 1, kk + 1) = val;
                    mass(jj + 2, kk + 2) = val;
                    mass(kk,     jj)     = val;
                    mass(kk + 1, jj + 1) = val;
                    mass(kk + 2, jj + 2) = val;
                }
            }
        } else {
            double acc[NumNodes][3];
            for (int j = 0; j < NumNodes; ++j) {
                const Vector &aj = nodePointers[j]->getTrialAccel();
                acc[j][0] = aj(0);
                acc[j][1] = aj(1);
                acc[j][2] = aj(2);
            }
            for (int j = 0; j < NumNodes; ++j) {
                const double *row = rule.refMass[j];
                double r0 = 0.0, r1 = 0.0, r2 = 0.0;
                for (int k = 0; k < NumNodes; ++k) {
                    const double mk = row[k];
                    r0 += mk * acc[k][0];
                    r1 += mk * acc[k][1];
                    r2 += mk * acc[k][2];
                }
                const int jj = 3 * j;
                resid(jj)     += scale * r0;
                resid(jj + 1) += scale * r1;
                resid(jj + 2) += scale * r2;
            }
        }
        return;
    }

    // General path: curved element and/or non-uniform density across the 4 GPs.
    // When the 4 stiffness-point densities differ, they define a unique linear
    // density field rho(zeta) = sum_{k=0..3} ((zeta_k - beta)/(alpha - beta))*rho_k,
    // which preserves total mass = avg(rho)*V exactly for straight-sided elements
    // (and integrates linear rho*N_i*N_j of degree 5 exactly). Because the outer
    // 14-point nodes lie beyond the 4 stiffness points, a steep/discontinuous
    // non-negative contrast (e.g. >3.4x or a single GP mutated via setParameter)
    // can extrapolate negative at outer points; in that case a Barth-Jespersen
    // slope limiter scales the linear deviation toward rhoAvg so every mapped
    // density stays >= 0 while preserving total mass = avg(rho)*V exactly.
    double rho14[NumMassGaussPoints];
    if (uniformRho) {
        for (int q = 0; q < NumMassGaussPoints; ++q)
            rho14[q] = rho0;
    } else {
        const double rhoAvg = 0.25 * (rho0 + rho1 + rho2 + rho3);
        double rhoMin = 0.0;
        for (int q = 0; q < NumMassGaussPoints; ++q) {
            const double rq = rule.rhoMap[q][0] * rho0
                            + rule.rhoMap[q][1] * rho1
                            + rule.rhoMap[q][2] * rho2
                            + rule.rhoMap[q][3] * rho3;
            rho14[q] = rq;
            if (q == 0 || rq < rhoMin)
                rhoMin = rq;
        }
        if (rho0 >= 0.0 && rho1 >= 0.0 && rho2 >= 0.0 && rho3 >= 0.0 &&
            rhoAvg > 0.0 && rhoMin < 0.0) {
            const double theta = rhoAvg / (rhoAvg - rhoMin);
            for (int q = 0; q < NumMassGaussPoints; ++q) {
                double rq = rhoAvg + theta * (rho14[q] - rhoAvg);
                if (rq < 0.0)
                    rq = 0.0;
                rho14[q] = rq;
            }
        }
    }

    double factor[NumMassGaussPoints];
    if (isStraight) {
        const double t1 = crd[0][1] - crd[0][0];
        const double t2 = crd[0][2] - crd[0][0];
        const double t3 = crd[0][3] - crd[0][0];
        const double t4 = crd[1][1] - crd[1][0];
        const double t5 = crd[1][2] - crd[1][0];
        const double t6 = crd[1][3] - crd[1][0];
        const double t7 = crd[2][1] - crd[2][0];
        const double t8 = crd[2][2] - crd[2][0];
        const double t9 = crd[2][3] - crd[2][0];
        const double xsj = t1 * (t5 * t9 - t6 * t8)
                         - t2 * (t4 * t9 - t6 * t7)
                         + t3 * (t4 * t8 - t5 * t7);
        for (int q = 0; q < NumMassGaussPoints; ++q)
            factor[q] = rho14[q] * rule.w[q] * xsj;
    } else {
        for (int q = 0; q < NumMassGaussPoints; ++q) {
            const double xsj = jacobianDet(rule.zeta[q], crd);
            factor[q] = rho14[q] * rule.w[q] * xsj;
        }
    }

    if (tangFlag == 1) {
        mass.Zero();
        double m10[NumNodes][NumNodes];
        for (int j = 0; j < NumNodes; ++j)
            for (int k = j; k < NumNodes; ++k)
                m10[j][k] = 0.0;

        for (int q = 0; q < NumMassGaussPoints; ++q) {
            const double fq = factor[q];
            const double *Nq = rule.N[q];
            for (int j = 0; j < NumNodes; ++j) {
                const double fNj = fq * Nq[j];
                for (int k = j; k < NumNodes; ++k)
                    m10[j][k] += fNj * Nq[k];
            }
        }

        for (int j = 0; j < NumNodes; ++j) {
            const int jj = 3 * j;
            const double dval = m10[j][j];
            mass(jj,     jj)     = dval;
            mass(jj + 1, jj + 1) = dval;
            mass(jj + 2, jj + 2) = dval;
            for (int k = j + 1; k < NumNodes; ++k) {
                const int kk = 3 * k;
                const double val = m10[j][k];
                mass(jj,     kk)     = val;
                mass(jj + 1, kk + 1) = val;
                mass(jj + 2, kk + 2) = val;
                mass(kk,     jj)     = val;
                mass(kk + 1, jj + 1) = val;
                mass(kk + 2, jj + 2) = val;
            }
        }
    } else {
        double acc[NumNodes][3];
        double r[NumNodes][3];
        for (int j = 0; j < NumNodes; ++j) {
            const Vector &aj = nodePointers[j]->getTrialAccel();
            acc[j][0] = aj(0);
            acc[j][1] = aj(1);
            acc[j][2] = aj(2);
            r[j][0] = 0.0;
            r[j][1] = 0.0;
            r[j][2] = 0.0;
        }

        for (int q = 0; q < NumMassGaussPoints; ++q) {
            const double *Nq = rule.N[q];
            double a0 = 0.0, a1 = 0.0, a2 = 0.0;
            for (int j = 0; j < NumNodes; ++j) {
                const double nj = Nq[j];
                a0 += nj * acc[j][0];
                a1 += nj * acc[j][1];
                a2 += nj * acc[j][2];
            }
            const double fq = factor[q];
            a0 *= fq;
            a1 *= fq;
            a2 *= fq;
            for (int j = 0; j < NumNodes; ++j) {
                const double nj = Nq[j];
                r[j][0] += nj * a0;
                r[j][1] += nj * a1;
                r[j][2] += nj * a2;
            }
        }

        for (int j = 0; j < NumNodes; ++j) {
            const int jj = 3 * j;
            resid(jj)     += r[j][0];
            resid(jj + 1) += r[j][1];
            resid(jj + 2) += r[j][2];
        }
    }
}

//*********************************************************************
//form residual and tangent
int
TenNodeTetrahedron::update(void)
{

    // opserr << "TenNodeTetrahedron::update -- START" << endln;
    if (!do_update)
    {
        stiff.Zero();
        resid.Zero();
        mass.Zero();
        // damping.Zero();
        return 0;
    }

    // opserr << "TenNodeTetrahedron::update -- 1" << endln;

    //strains ordered : eps11, eps22, eps33, 2*eps12, 2*eps23, 2*eps31

    static const int ndm = 3 ;

    static const int ndf = NumDOFsPerNode ;

    static const int nstress = NumStressComponents ;

    static const int numberNodes = NumNodes ;

    static const int numberGauss = NumGaussPoints ;

    static const int nShape = 4 ;

    int i, j, k, p, q ;
    int success = 0 ;  // Ladruno: accumulate constitutive failures across the
                        // Gauss loop instead of discarding them (see below).

    static double volume ;

    static double xsj ;  // determinant jacaobian matrix

    static double dvol[numberGauss] ; //volume element

    static double gaussPoint[ndm] ;

    static Vector strain(nstress) ;  //strain

    static double shp[nShape][numberNodes] ;  //shape functions at a gauss point

    static double Shape[nShape][numberNodes][numberGauss] ; //all the shape functions

    //---------B-matrices------------------------------------

    static Matrix BJ(nstress, ndf) ;     // B matrix node J

    static Matrix BJtran(ndf, nstress) ;

    static Matrix BK(nstress, ndf) ;     // B matrix node k

    static Matrix BJtranD(ndf, nstress) ;

    //-------------------------------------------------------


    // opserr << "TenNodeTetrahedron::update -- 2" << endln;
    //compute basis vectors and local nodal coordinates
    computeBasis( ) ;

    // opserr << "TenNodeTetrahedron::update -- 3" << endln;
    //gauss loop to compute and save shape functions

    int count = 0 ;
    volume = 0.0 ;

    // for ( i = 0; i < 2; i++ )
    {
        // for ( j = 0; j < 2; j++ )
        {
            for ( k = 0; k < numberGauss; k++ )
            {
                
                gaussPoint[0] = sg[k] ;
                gaussPoint[1] = sg[abs(1-k)] ;
                gaussPoint[2] = sg[abs(2-k)] ;

                //get shape functions
                shp3d( gaussPoint, xsj, shp, xl ) ;

                //save shape functions
                for ( p = 0; p < nShape; p++ )
                {
                    for ( q = 0; q < numberNodes; q++ )
                    {
                        Shape[p][q][count] = shp[p][q] ;
                    }
                } // end for p

                //volume element to also be saved
                dvol[count] = wg[0] * xsj ;
                count++ ;
            } //end for k
        } //end for j
    } // end for i

    // opserr << "TenNodeTetrahedron::update -- 4" << endln;

    //gauss loop
    for ( i = 0; i < numberGauss; i++ )
    {

        // opserr << "TenNodeTetrahedron::update -- 4.1 i = " << i << endln;
        //extract shape functions from saved array
        for ( p = 0; p < nShape; p++ )
        {
            for ( q = 0; q < numberNodes; q++ )
            {
                shp[p][q]  = Shape[p][q][i] ;
            }
        } // end for p

        //zero the strains
        strain.Zero( ) ;
        // opserr << "TenNodeTetrahedron::update -- 4.2 i = " << i << endln;

        // j-node loop to compute strain
        for ( j = 0; j < numberNodes; j++ )  {

            // opserr << "TenNodeTetrahedron::update -- 4.2.1 j = " << j << endln;
            /**************** fmk - unwinding for performance
            //compute B matrix
            BJ = computeB( j, shp ) ;

            //nodal displacements
            const Vector &ul = nodePointers[j]->getTrialDisp( ) ;

            //compute the strain
            //strain += (BJ*ul) ;
            strain.addMatrixVector(1.0,  BJ,ul,1.0 ) ;
            ***************************************************/


            //               | N,1      0     0    |
            //   B       =   |   0     N,2    0    |
            //               |   0      0     N,3  |   (6x3)
            //               | N,2     N,1     0   |
            //               |   0     N,3    N,2  |
            //               | N,3      0     N,1  |

            //      B(0,0) = shp[0][node] ;
            //      B(1,1) = shp[1][node] ;
            //      B(2,2) = shp[2][node] ;
            //      B(3,0) = shp[1][node] ;
            //      B(3,1) = shp[0][node] ;
            //      B(4,1) = shp[2][node] ;
            //      B(4,2) = shp[1][node] ;
            //      B(5,0) = shp[2][node] ;
            //      B(5,2) = shp[0][node] ;

            double b00 = shp[0][j];
            double b11 = shp[1][j];
            double b22 = shp[2][j];
            double b30 = shp[1][j];
            double b31 = shp[0][j];
            double b41 = shp[2][j];
            double b42 = shp[1][j];
            double b50 = shp[2][j];
            double b52 = shp[0][j];

            const Vector &ul = nodePointers[j]->getTrialDisp() - initDisp[j];

            double ul0 = ul(0);
            double ul1 = ul(1);
            double ul2 = ul(2);

            strain(0) += b00 * ul0;
            strain(1) += b11 * ul1;
            strain(2) += b22 * ul2;
            strain(3) += b30 * ul0 + b31 * ul1;
            strain(4) += b41 * ul1 + b42 * ul2;
            strain(5) += b50 * ul0 + b52 * ul2;

        } // end for j
        // opserr << "TenNodeTetrahedron::update -- 4.3 i = " << i << endln;

        //send the strain to the material
        // Ladruno: accumulate (not overwrite) so a constitutive failure at
        // any Gauss point is actually reported -- the fork sibling
        // BezierTet10 already propagates the sum this way. TIMs report item 8.
        success += materialPointers[i]->setTrialStrain( strain ) ;

        // opserr << "TenNodeTetrahedron::update -- 4.4 i = " << i << "strain = " << strain << endln;

    } //end for i gauss loop
    // opserr << "TenNodeTetrahedron::update -- 5" << endln;
    // opserr << "TenNodeTetrahedron::update -- END" << endln;
    return success;
}


//*********************************************************************
//form residual and tangent
void  TenNodeTetrahedron::formResidAndTangent( int tang_flag )
{

    //strains ordered : eps11, eps22, eps33, 2*eps12, 2*eps23, 2*eps31

    static const int ndm = 3 ;

    static const int ndf = NumDOFsPerNode ;

    static const int nstress = NumStressComponents ;

    static const int numberNodes = NumNodes ;

    static const int numberGauss = NumGaussPoints ;

    static const int nShape = 4 ;

    int i, j, k, p, q ;


    static double volume ;

    static double xsj ;  // determinant jacaobian matrix

    static double dvol[numberGauss] ; //volume element

    static double gaussPoint[ndm] ;

    static double shp[nShape][numberNodes] ;  //shape functions at a gauss point

    static double Shape[nShape][numberNodes][numberGauss] ; //all the shape functions

    static Vector residJ(ndf) ; //nodeJ residual

    static Matrix stiffJK(ndf, ndf) ; //nodeJK stiffness

    static Vector stress(nstress) ;  //stress

    static Matrix dd(nstress, nstress) ; //material tangent


    //---------B-matrices------------------------------------

    static Matrix BJ(nstress, ndf) ;     // B matrix node J

    static Matrix BJtran(ndf, nstress) ;

    static Matrix BK(nstress, ndf) ;     // B matrix node k

    static Matrix BJtranD(ndf, nstress) ;

    //-------------------------------------------------------

    // opserr << "DEBUGME!" << endln;

    //zero stiffness and residual
    stiff.Zero( ) ;
    resid.Zero( ) ;

    if (!do_update)
    {
        return ;
    }

    //compute basis vectors and local nodal coordinates
    computeBasis( ) ;

    //gauss loop to compute and save shape functions

    // opserr << "DEBUGME!" << endln;

    volume = 0.0 ;

    // for ( i = 0; i < 2; i++ )
    {
        // for ( j = 0; j < 2; j++ )
        {
            for ( k = 0; k < numberGauss; k++ )
            {
                
                gaussPoint[0] = sg[k] ;
                gaussPoint[1] = sg[abs(1-k)] ;
                gaussPoint[2] = sg[abs(2-k)] ;

                //get shape functions
                shp3d( gaussPoint, xsj, shp, xl ) ;

                //save shape functions
                for ( p = 0; p < nShape; p++ ) {
                    for ( q = 0; q < numberNodes; q++ ){
                        Shape[p][q][k] = shp[p][q] ;
                        // std::cout << shp[p][q] << " ";
                    }
                    // std::cout << std::endl;
                } // end for p

                //volume element to also be saved
                dvol[k] = wg[0] * xsj ;
                // opserr << "k = " << k << " gp = (" 
                // << gaussPoint[0] << " " 
                // << gaussPoint[1] << " " 
                // << gaussPoint[2] << ") dvol = " << dvol[k] << endln;
            } //end for k
        } //end for j
    } // end for i


    //gauss loop
    for ( i = 0; i < numberGauss; i++ )
    {

        //extract shape functions from saved array
        for ( p = 0; p < nShape; p++ )
        {
            for ( q = 0; q < numberNodes; q++ )
            {
                shp[p][q]  = Shape[p][q][i] ;
            }
        } // end for p


        //compute the stress
        stress = materialPointers[i]->getStress( ) ;


        //multiply by volume element
        stress  *= dvol[i] ;

        if ( tang_flag == 1 ) {
            dd = materialPointers[i]->getTangent( ) ;
            dd *= dvol[i] ;
        } //end if tang_flag

        double stress0 = stress(0);
        double stress1 = stress(1);
        double stress2 = stress(2);
        double stress3 = stress(3);
        double stress4 = stress(4);
        double stress5 = stress(5);

        //residual and tangent calculations node loops

        int jj = 0 ;
        for ( j = 0; j < numberNodes; j++ )
        {

            /* ************** fmk - unwinding for performance
            ************************************************* */

            //               | N,1      0     0    |
            //   B       =   |   0     N,2    0    |
            //               |   0      0     N,3  |   (6x3)
            //               | N,2     N,1     0   |
            //               |   0     N,3    N,2  |
            //               | N,3      0     N,1  |

            //      B(0,0) = shp[0][node] ;
            //      B(1,1) = shp[1][node] ;
            //      B(2,2) = shp[2][node] ;
            //      B(3,0) = shp[1][node] ;
            //      B(3,1) = shp[0][node] ;
            //      B(4,1) = shp[2][node] ;
            //      B(4,2) = shp[1][node] ;
            //      B(5,0) = shp[2][node] ;
            //      B(5,2) = shp[0][node] ;

            double b00 = shp[0][j];
            double b11 = shp[1][j];
            double b22 = shp[2][j];
            double b30 = shp[1][j];
            double b31 = shp[0][j];
            double b41 = shp[2][j];
            double b42 = shp[1][j];
            double b50 = shp[2][j];
            double b52 = shp[0][j];

            residJ(0) = b00 * stress0 + b30 * stress3 + b50 * stress5;
            residJ(1) = b11 * stress1 + b31 * stress3 + b41 * stress4;
            residJ(2) = b22 * stress2 + b42 * stress4 + b52 * stress5;

            BJ = computeB( j, shp ) ;

            //transpose
            //BJtran = transpose( nstress, ndf, BJ ) ;
            for (p = 0; p < ndf; p++)
            {
                for (q = 0; q < nstress; q++)
                {
                    BJtran(p, q) = BJ(q, p) ;
                }
            }//end for p


            //residual
            for ( p = 0; p < ndf; p++ )
            {
                resid( jj + p ) += residJ(p)  ;
                if (applyLoad == 0)
                {
                    resid( jj + p ) -= dvol[i]*b[p]*shp[3][j];
                }
                else
                {
                    resid( jj + p ) -= dvol[i] * appliedB[p] * shp[3][j];
                }
            }

            if ( tang_flag == 1 )
            {

                //BJtranD = BJtran * dd ;
                BJtranD.addMatrixProduct(0.0,  BJtran, dd, 1.0) ;
                // opserr << "DEBUUG!! BJtranD = " << BJtranD << endln;
                // opserr << "DEBUUG!! dd = " << dd << endln;

                int kk = 0 ;
                for ( k = 0; k < numberNodes; k++ )
                {
                    // opserr << "DEBUUG!! k = " << k << endln;

                    BK = computeB( k, shp ) ;
                    stiffJK.addMatrixProduct(0.0,  BJtranD, BK, 1.0) ;

                    // opserr << "DEBUUG!! BK = " << BK << endln;
                    // opserr << "DEBUUG!! stiffJK = " << stiffJK << endln;

                    for ( p = 0; p < ndf; p++ )
                    {
                        for ( q = 0; q < ndf; q++ )
                        {
                            stiff( jj + p, kk + q ) += stiffJK( p, q ) ;
                        }
                    } //end for p
                    kk += ndf ;
                } // end for k loop
                // opserr << "STIFF = " << stiff << endln;
            } // end if tang_flag
            jj += ndf ;
        } // end for j loop
    } //end for i gauss loop

    return ;
}


//************************************************************************
//compute local coordinates and basis

void   TenNodeTetrahedron::computeBasis( )
{
    //nodal coordinates
    int i ;
    for ( i = 0; i < NumNodes; i++ ) {
        const Vector &coorI = nodePointers[i]->getCrds( ) ;
        xl[0][i] = coorI(0) ;
        xl[1][i] = coorI(1) ;
        xl[2][i] = coorI(2) ;
    }  //end for i

}

//*************************************************************************
//compute B

const Matrix&
TenNodeTetrahedron::computeB( int node, const double shp[4][NumNodes] )
{

//---B Matrix in standard {1,2,3} mechanics notation---------
//
//                -                   -
//               | N,1      0     0    |
//   B       =   |   0     N,2    0    |
//               |   0      0     N,3  |   (6x3)
//               | N,2     N,1     0   |
//               |   0     N,3    N,2  |
//               | N,3      0     N,1  |
//                -                   -
//
//-------------------------------------------------------------------

    B(0, 0) = shp[0][node] ;
    B(1, 1) = shp[1][node] ;
    B(2, 2) = shp[2][node] ;

    B(3, 0) = shp[1][node] ;
    B(3, 1) = shp[0][node] ;

    B(4, 1) = shp[2][node] ;
    B(4, 2) = shp[1][node] ;

    B(5, 0) = shp[2][node] ;
    B(5, 2) = shp[0][node] ;

    return B ;

}

//***********************************************************************

Matrix  TenNodeTetrahedron::transpose( int dim1, int dim2,  const Matrix &M )
{
    int i, j ;

    Matrix Mtran( dim2, dim1 ) ;

    for ( i = 0; i < dim1; i++ ) {
        for ( j = 0; j < dim2; j++ )
            Mtran(j, i) = M(i, j) ;
    } // end for i

    return Mtran ;
}

//**********************************************************************

int  TenNodeTetrahedron::sendSelf (int commitTag, Channel &theChannel)
{
    int res = 0;

    // note: we don't check for dataTag == 0 for Element
    // objects as that is taken care of in a commit by the Domain
    // object - don't want to have to do the check if sending data
    int dataTag = this->getDbTag();

    // Quad packs its data into a Vector and sends this to theChannel
    // along with its dbTag and the commitTag passed in the arguments

    // Now quad sends the ids of its materials
    int matDbTag;

    static ID idData(27);

    idData(24) = this->getTag();
    if (alphaM != 0 || betaK != 0 || betaK0 != 0 || betaKc != 0)
        idData(25) = 1;
    else
        idData(25) = 0;

    int i;
    for (i = 0; i < NumGaussPoints; i++)
    {
        idData(i) = materialPointers[i]->getClassTag();
        matDbTag = materialPointers[i]->getDbTag();
        // NOTE: we do have to ensure that the material has a database
        // tag if we are sending to a database channel.
        if (matDbTag == 0)
        {
            matDbTag = theChannel.getDbTag();
            if (matDbTag != 0)
            {
                materialPointers[i]->setDbTag(matDbTag);
            }
        }
        idData(i + 8) = matDbTag;
    }

    idData(16) = connectedExternalNodes(0);
    idData(17) = connectedExternalNodes(1);
    idData(18) = connectedExternalNodes(2);
    idData(19) = connectedExternalNodes(3);
    idData(26) = (int) do_update;
    // idData(20) = connectedExternalNodes(4);
    // idData(21) = connectedExternalNodes(5);
    // idData(22) = connectedExternalNodes(6);
    // idData(23) = connectedExternalNodes(7);

    res += theChannel.sendID(dataTag, commitTag, idData);
    if (res < 0) {
        opserr << "WARNING TenNodeTetrahedron::sendSelf() - " << this->getTag() << " failed to send ID\n";
        return res;
    }

    static Vector dData(7);
    dData(0) = alphaM;
    dData(1) = betaK;
    dData(2) = betaK0;
    dData(3) = betaKc;
    dData(4) = b[0];
    dData(5) = b[1];
    dData(6) = b[2];

    if (theChannel.sendVector(dataTag, commitTag, dData) < 0) {
        opserr << "TenNodeTetrahedron::sendSelf() - failed to send double data\n";
        return -1;
    }

    // Finally, quad asks its material objects to send themselves
    for (i = 0; i < NumGaussPoints; i++) {
        res += materialPointers[i]->sendSelf(commitTag, theChannel);
        if (res < 0)
        {
            opserr << "WARNING TenNodeTetrahedron::sendSelf() - " << this->getTag() << " failed to send its Material\n";
            return res;
        }
    }

    return res;

}

int  TenNodeTetrahedron::recvSelf (int commitTag,
                                   Channel &theChannel,
                                   FEM_ObjectBroker &theBroker)
{
    int res = 0;

    int dataTag = this->getDbTag();

    static ID idData(27);
    res += theChannel.recvID(dataTag, commitTag, idData);
    if (res < 0) {
        opserr << "WARNING TenNodeTetrahedron::recvSelf() - " << this->getTag() << " failed to receive ID\n";
        return res;
    }

    this->setTag(idData(24));

    static Vector dData(7);
    if (theChannel.recvVector(dataTag, commitTag, dData) < 0) {
        opserr << "DispBeamColumn2d::sendSelf() - failed to recv double data\n";
        return -1;
    }
    alphaM = dData(0);
    betaK = dData(1);
    betaK0 = dData(2);
    betaKc = dData(3);
    b[0] = dData(4);
    b[1] = dData(5);
    b[2] = dData(6);


    connectedExternalNodes(0) = idData(16);
    connectedExternalNodes(1) = idData(17);
    connectedExternalNodes(2) = idData(18);
    connectedExternalNodes(3) = idData(19);
    do_update = (bool) idData(26);
    // connectedExternalNodes(4) = idData(20);
    // connectedExternalNodes(5) = idData(21);
    // connectedExternalNodes(6) = idData(22);
    // connectedExternalNodes(7) = idData(23);


    if (materialPointers[0] == 0)
    {
        for (int i = 0; i < NumGaussPoints; i++)
        {
            int matClassTag = idData(i);
            int matDbTag = idData(i + 8);

            // Allocate new material with the sent class tag
            materialPointers[i] = theBroker.getNewNDMaterial(matClassTag);

            if (materialPointers[i] == 0)
            {
                opserr << "TenNodeTetrahedron::recvSelf() - Broker could not create NDMaterial of class type " << matClassTag << endln;
                return -1;
            }

            // Now receive materials into the newly allocated space
            materialPointers[i]->setDbTag(matDbTag);
            res += materialPointers[i]->recvSelf(commitTag, theChannel, theBroker);
            if (res < 0) {
                opserr << "NLBeamColumn3d::recvSelf() - material " << i << "failed to recv itself\n";
                return res;
            }
        }
    }
    // materials exist , ensure materials of correct type and recvSelf on them
    else
    {
        for (int i = 0; i < NumGaussPoints; i++) {
            int matClassTag = idData(i);
            int matDbTag = idData(i + 8);
            // Check that material is of the right type; if not,
            // delete it and create a new one of the right type
            if (materialPointers[i]->getClassTag() != matClassTag)
            {
                delete materialPointers[i];
                materialPointers[i] = theBroker.getNewNDMaterial(matClassTag);
                if (materialPointers[i] == 0)
                {
                    opserr << "TenNodeTetrahedron::recvSelf() - Broker could not create NDMaterial of class type " <<
                           matClassTag << endln;
                    exit(-1);
                }
                materialPointers[i]->setDbTag(matDbTag);
            }
            // Receive the material

            res += materialPointers[i]->recvSelf(commitTag, theChannel, theBroker);
            if (res < 0)
            {
                opserr << "TenNodeTetrahedron::recvSelf() - material " << i << "failed to recv itself\n";
                return res;
            }
        }
    }

    return res;
}
//**************************************************************************

int
TenNodeTetrahedron::displaySelf(Renderer &theViewer, int displayMode, float fact, const char **modes, int numMode)
{
    // get the end point display coords
    static Vector v1(3);
    static Vector v2(3);
    static Vector v3(3);
    static Vector v4(3);
    nodePointers[0]->getDisplayCrds(v1, fact, displayMode);
    nodePointers[1]->getDisplayCrds(v2, fact, displayMode);
    nodePointers[2]->getDisplayCrds(v3, fact, displayMode);
    nodePointers[3]->getDisplayCrds(v4, fact, displayMode);

    // color vector
    static Vector values(3);
    values(0) = 0;
    values(1) = 0;
    values(2) = 0;

    // draw polygons for each tetrahedron face -ambaker1
    int res = 0;
    static Matrix coords(3, 3); // rows are face nodes

    // face 1 (1 3 2)
    for (int i = 0; i < 3; i++) {
        coords(0, i) = v1(i);
        coords(1, i) = v3(i);
        coords(2, i) = v2(i);
    }
    res += theViewer.drawPolygon(coords, values, this->getTag());

    // face 2 (1 2 4)
    for (int i = 0; i < 3; i++) {
        coords(0, i) = v1(i);
        coords(1, i) = v2(i);
        coords(2, i) = v4(i);
    }
    res += theViewer.drawPolygon(coords, values, this->getTag());

    // face 3 (1 4 3)
    for (int i = 0; i < 3; i++) {
        coords(0, i) = v1(i);
        coords(1, i) = v4(i);
        coords(2, i) = v3(i);
    }
    res += theViewer.drawPolygon(coords, values, this->getTag());

    // face 4 (2 3 4)
    for (int i = 0; i < 3; i++) {
        coords(0, i) = v2(i);
        coords(1, i) = v3(i);
        coords(2, i) = v4(i);
    }
    res += theViewer.drawPolygon(coords, values, this->getTag());

    return res;
}

Response*
TenNodeTetrahedron::setResponse(const char **argv, int argc, OPS_Stream &output)
{
    Response *theResponse = 0;

    char outputData[32];

    output.tag("ElementOutput");
    output.attr("eleType", "TenNodeTetrahedron");
    output.attr("eleTag", this->getTag());
    for (int i = 1; i <= 10; i++)
    {
        sprintf(outputData, "node%d", i);
        output.attr(outputData, nodePointers[i - 1]->getTag());
    }


    if (strcmp(argv[0], "force") == 0 || strcmp(argv[0], "forces") == 0)
    {
        for (int i = 1; i <= 10; i++)
        {
            sprintf(outputData, "P1_%d", i);
            output.tag("ResponseType", outputData);
            sprintf(outputData, "P2_%d", i);
            output.tag("ResponseType", outputData);
            sprintf(outputData, "P3_%d", i);
            output.tag("ResponseType", outputData);
        }

        theResponse = new ElementResponse(this, 1, resid);
    }
    else if (strcmp(argv[0], "material") == 0 || strcmp(argv[0], "integrPoint") == 0)
    {
        int pointNum = atoi(argv[1]);
        if (pointNum > 0 && pointNum <= 4)
        {
            output.tag("GaussPoint");
            output.attr("number", pointNum);
            theResponse =  materialPointers[pointNum - 1]->setResponse(&argv[2], argc - 2, output);
            output.endTag(); // GaussPoint
        }


    }
    // Ladruno: accept the canonical spelling too — bare strcmp took only the
    // plural, so `-E stress` silently recorded nothing on this element while it
    // worked on its neighbours. LadrunoResp::is() matches both spellings and does
    // NOT change what is emitted (same responseID, same labels, same width).
    else if (LadrunoResp::is(argv[0], "stress"))
    {
        for (int i = 0; i < 4; i++)
        {
            output.tag("GaussPoint");
            output.attr("number", i + 1);
            output.tag("NdMaterialOutput");
            output.attr("classType", materialPointers[i]->getClassTag());
            output.attr("tag", materialPointers[i]->getTag());

            output.tag("ResponseType", "sigma11");
            output.tag("ResponseType", "sigma22");
            output.tag("ResponseType", "sigma33");
            output.tag("ResponseType", "sigma12");
            output.tag("ResponseType", "sigma23");
            output.tag("ResponseType", "sigma13");

            output.endTag(); // NdMaterialOutput
            output.endTag(); // GaussPoint
        }
        theResponse =  new ElementResponse(this, 3, Vector(6*4));

    }
    else if (LadrunoResp::is(argv[0], "strain"))   // Ladruno: singular alias, see above
    {
        for (int i = 0; i < 4; i++)
        {
            output.tag("GaussPoint");
            output.attr("number", i + 1);
            output.tag("NdMaterialOutput");
            output.attr("classType", materialPointers[i]->getClassTag());
            output.attr("tag", materialPointers[i]->getTag());

            output.tag("ResponseType", "eps11");
            output.tag("ResponseType", "eps22");
            output.tag("ResponseType", "eps33");
            output.tag("ResponseType", "eps12");
            output.tag("ResponseType", "eps23");
            output.tag("ResponseType", "eps13");

            output.endTag(); // NdMaterialOutput
            output.endTag(); // GaussPoint
        }
        theResponse =  new ElementResponse(this, 4, Vector(6*4));
    }
    output.endTag(); // ElementOutput
    return theResponse;
}

int
TenNodeTetrahedron::getResponse(int responseID, Information &eleInfo)
{
    // Ladruno BUGFIX: this buffer was sized 6 (copy-pasted from
    // FourNodeTetrahedron, which has a single Gauss point) but BOTH the
    // "stresses" (responseID 3) and "strains" (responseID 4) branches below
    // loop over all NumGaussPoints=4 points and write 6 components each = 24
    // doubles. Vector::operator() is bounds-checked only under _G3DEBUG, so a
    // release build silently wrote 18 doubles (144 bytes) past the end of this
    // static heap block on every recorder step -> heap corruption / segfault.
    // 24 is also what setResponse() already advertises: ElementResponse(...,
    // Vector(6*4)). Sizing it correctly additionally stops Information::
    // setVector() from reallocating the response Vector down to 6 (Vector::
    // operator= resizes on mismatch), which was desynchronising the
    // ElementRecorder column layout even when it did not crash.
    static Vector stresses(6 * NumGaussPoints);

    if (responseID == 1)
        return eleInfo.setVector(this->getResistingForce());

    else if (responseID == 2)
        return eleInfo.setMatrix(this->getTangentStiff());

    else if (responseID == 3) {

        // Loop over the integration points
        int cnt = 0;
        for (int i = 0; i < 4; i++) {

            // Get material stress response
            const Vector &sigma = materialPointers[i]->getStress();
            stresses(cnt++) = sigma(0);
            stresses(cnt++) = sigma(1);
            stresses(cnt++) = sigma(2);
            stresses(cnt++) = sigma(3);
            stresses(cnt++) = sigma(4);
            stresses(cnt++) = sigma(5);
        }
        return eleInfo.setVector(stresses);

    } else if (responseID == 4) {

        // Loop over the integration points
        int cnt = 0;
        for (int i = 0; i < 4; i++) {

            // Get material stress response
            const Vector &sigma = materialPointers[i]->getStrain();
            stresses(cnt++) = sigma(0);
            stresses(cnt++) = sigma(1);
            stresses(cnt++) = sigma(2);
            stresses(cnt++) = sigma(3);
            stresses(cnt++) = sigma(4);
            stresses(cnt++) = sigma(5);
        }
        return eleInfo.setVector(stresses);
    }

    else
        return -1;
}

int
TenNodeTetrahedron::setParameter(const char **argv, int argc, Parameter &param)
{
    if (argc < 1)
        return -1;

    int res = -1;

    if ((strstr(argv[0], "material") != 0) && (strcmp(argv[0], "materialState") != 0))
    {
        if (argc < 3)
        {
            return -1;
        }

        int pointNum = atoi(argv[1]);
        if (pointNum > 0 && pointNum <= 1)
        {
            return materialPointers[pointNum - 1]->setParameter(&argv[2], argc - 2, param);
        }
        else
        {
            return -1;
        }
    }
    else if ((strstr(argv[0], "setDispInit") != 0) && (strcmp(argv[0], "setdispinit") == 0))
    {
        return param.addObject(1313, this);
    }
    else if ( strcmp(argv[0], "update") == 0 )
    {
        return param.addObject(1414, this);
    }
    else // otherwise it could be just a forall material parameter
    {
        int matRes = res;
        for (int i = 0; i < 1; i++)
        {
            matRes =  materialPointers[i]->setParameter(argv, argc, param);
            if (matRes != -1)
            {
                res = matRes;
            }
        }
    }
    return res;
}

int
TenNodeTetrahedron::updateParameter(int parameterID, Information &info)
{
    int res = -1;
    int matRes = res;

    if (parameterID == res)
    {
        return -1;
    }
    else if (parameterID == 1313)
    {
        int doit = info.theDouble;
        if (doit == 1)
        {
            Domain * mydomain = this->getDomain();
            // opserr << "TenNodeTetrahedron::updateParameter - ele tag = " << this->getTag()  << " - sets init disp ";
            for ( int i = 0; i < NumNodes; i++ )
            {
                nodePointers[i] = mydomain->getNode( connectedExternalNodes(i) ) ;
                initDisp[i] = nodePointers[i]->getDisp();
                // opserr << " (" << initDisp[i](0) << " " << initDisp[i](1) << " " << initDisp[i](1) << ") ";
            }
            // opserr << endln;
        }
        return 0;
    }
    else if (parameterID == 1414)
    {
        bool new_do_update = info.theDouble;
        if (!do_update && new_do_update )
        {
            do_update = true;
            Domain * mydomain = this->getDomain();
            // opserr << "4Ntet::updateParameter - ele tag = " << this->getTag()  << " - sets to update and init disp ";
            for ( int i = 0; i < NumNodes; i++ )
            {
                nodePointers[i] = mydomain->getNode( connectedExternalNodes(i) ) ;
                initDisp[i] = nodePointers[i]->getDisp();
                // opserr << " (" << initDisp[i](0) << " " << initDisp[i](1) << " " << initDisp[i](1) << ") ";
            }
            // opserr << endln;
        }
        if (!new_do_update)
        {
            opserr << "4Ntet::updateParameter - ele tag = " << this->getTag()  << " - will not update\n";
        }
        do_update = new_do_update;
        return 0;
    }
    else
    {
        for (int i = 0; i < 1; i++)
        {
            matRes = materialPointers[i]->updateParameter(parameterID, info);
        }
        if (matRes != -1) {
            res = matRes;
        }
        return res;
    }
}


void
TenNodeTetrahedron::shp3d( const double zeta[4], double &xsj, double shp[4][NumNodes], const double xl[3][NumNodes]   )
{
    // Mathematica formulation by Carlos Felippa.
    // Modified by José Larenas so that it works when
    // switching N9 with N10 (all modifications can be
    // seen with a "*").

    double zeta4 = 1 - zeta[0] - zeta[1] - zeta[2];

    // double x12 = xl[0][0] - xl[0][1];
    // double x13 = xl[0][0] - xl[0][2];
    // double x14 = xl[0][0] - xl[0][3];
    // double x23 = xl[0][1] - xl[0][2];
    // double x24 = xl[0][1] - xl[0][3];
    // double x34 = xl[0][2] - xl[0][3];

    // double x21 = -x12;
    // double x31 = -x13;
    // double x41 = -x14;
    // double x32 = -x23;
    // double x42 = -x24;
    // double x43 = -x34;

    // double y12 = xl[1][0] - xl[1][1];
    // double y13 = xl[1][0] - xl[1][2];
    // double y14 = xl[1][0] - xl[1][3];
    // double y23 = xl[1][1] - xl[1][2];
    // double y24 = xl[1][1] - xl[1][3];
    // double y34 = xl[1][2] - xl[1][3];

    // double y21 = -y12;
    // double y31 = -y13;
    // double y41 = -y14;
    // double y32 = -y23;
    // double y42 = -y24;
    // double y43 = -y34;

    // double z12 = xl[2][0] - xl[2][1];
    // double z13 = xl[2][0] - xl[2][2];
    // double z14 = xl[2][0] - xl[2][3];
    // double z23 = xl[2][1] - xl[2][2];
    // double z24 = xl[2][1] - xl[2][3];
    // double z34 = xl[2][2] - xl[2][3];

    // double z21 = -z12;
    // double z31 = -z13;
    // double z41 = -z14;
    // double z32 = -z23;
    // double z42 = -z24;
    // double z43 = -z34;

    // *
    double x1  = xl[0][0]; double y1  = xl[1][0] ; double z1  = xl[2][0]; // *
    double x2  = xl[0][1]; double y2  = xl[1][1] ; double z2  = xl[2][1]; // *
    double x3  = xl[0][2]; double y3  = xl[1][2] ; double z3  = xl[2][2]; // *
    double x4  = xl[0][3]; double y4  = xl[1][3] ; double z4  = xl[2][3]; // *
    double x5  = xl[0][4]; double y5  = xl[1][4] ; double z5  = xl[2][4]; // *
    double x6  = xl[0][5]; double y6  = xl[1][5] ; double z6  = xl[2][5]; // *
    double x7  = xl[0][6]; double y7  = xl[1][6] ; double z7  = xl[2][6]; // *
    double x8  = xl[0][7]; double y8  = xl[1][7] ; double z8  = xl[2][7]; // *
    double x9  = xl[0][8]; double y9  = xl[1][8] ; double z9  = xl[2][8]; // *
    double x10 = xl[0][9]; double y10 = xl[1][9] ; double z10 = xl[2][9]; // *

    // * 
    double a1 = y2*(z4-z3)-y3*(z4-z2)+y4*(z3-z2) ; double b1 = -x2*(z4-z3)+x3*(z4-z2)-x4*(z3-z2); double c1 = x2*(y4-y3)-x3*(y4-y2)+x4*(y3-y2);
    // double a1 = y42 * z32 - y32 * z42; double b1 = x32 * z42 - x42 * z32; double c1 = x42 * y32 - x32 * y42;
    double a2 = -y1*(z4-z3)+y3*(z4-z1)-y4*(z3-z1); double b2 = x1*(z4-z3)-x3*(z4-z1)+x4*(z3-z1) ; double c2 = -x1*(y4-y3)+x3*(y4-y1)-x4*(y3-y1);
    // double a2 = y31 * z43 - y34 * z13; double b2 = x43 * z31 - x13 * z34; double c2 = x31 * y43 - x34 * y13;
    double a3 = y1*(z4-z2)-y2*(z4-z1)+y4*(z2-z1) ; double b3 = -x1*(z4-z2)+x2*(z4-z1)-x4*(z2-z1); double c3 = x1*(y4-y2)-x2*(y4-y1)+x4*(y2-y1);
    // double a3 = y24 * z14 - y14 * z24; double b3 = x14 * z24 - x24 * z14; double c3 = x24 * y14 - x14 * y24;
    double a4 = -y1*(z3-z2)+y2*(z3-z1)-y3*(z2-z1); double b4 = x1*(z3-z2)-x2*(z3-z1)+x3*(z2-z1) ; double c4 = -x1*(y3-y2)+x2*(y3-y1)-x3*(y2-y1);
    // double a4 = y13 * z21 - y12 * z31; double b4 = x21 * z13 - x31 * z12; double c4 = x13 * y21 - x12 * y31;

    // dNi/dzeta1
    double dN1_dzeta1  = 4*zeta[0]-1; double dN2_dzeta1 = 0;
    double dN3_dzeta1  = 0          ; double dN4_dzeta1 = 0;
    double dN5_dzeta1  = 4*zeta[1]  ; double dN6_dzeta1 = 0;
    double dN7_dzeta1  = 4*zeta[2]  ; double dN8_dzeta1 = 4*zeta4;
    double dN10_dzeta1 = 0          ; double dN9_dzeta1 = 0; // *
    // double dN9_dzeta1 = 0; double dN10_dzeta1 = 0;

    // dNi/dzeta2
    double dN1_dzeta2  = 0        ; double dN2_dzeta2 = 4*zeta[1]-1;
    double dN3_dzeta2  = 0        ; double dN4_dzeta2 = 0;
    double dN5_dzeta2  = 4*zeta[0]; double dN6_dzeta2 = 4*zeta[2];
    double dN7_dzeta2  = 0        ; double dN8_dzeta2 = 0;
    double dN10_dzeta2 = 4*zeta4  ; double dN9_dzeta2 = 0; // *
    // double dN9_dzeta2 = 4*zeta4; double dN10_dzeta2 = 0;

    // dNi/dzeta3
    double dN1_dzeta3  = 0          ; double dN2_dzeta3 = 0;
    double dN3_dzeta3  = 4*zeta[2]-1; double dN4_dzeta3 = 0;
    double dN5_dzeta3  = 0          ; double dN6_dzeta3 = 4*zeta[1];
    double dN7_dzeta3  = 4*zeta[0]  ; double dN8_dzeta3 = 0;
    double dN10_dzeta3 = 0          ; double dN9_dzeta3 = 4*zeta4; // *
    // double dN9_dzeta3 = 0; double dN10_dzeta3 = 4*zeta4;

    // dNi/dzeta3
    double dN1_dzeta4  = 0        ; double dN2_dzeta4 = 0;
    double dN3_dzeta4  = 0        ; double dN4_dzeta4 = 4*zeta4-1;
    double dN5_dzeta4  = 0        ; double dN6_dzeta4 = 0;
    double dN7_dzeta4  = 0        ; double dN8_dzeta4 = 4*zeta[0];
    double dN10_dzeta4 = 4*zeta[1]; double dN9_dzeta4 = 4*zeta[2]; // *
    // double dN9_dzeta4 = 4*zeta[1]; double dN10_dzeta4 = 4*zeta[2];

    // *
    double Jx1 = x1*dN1_dzeta1 + x2*dN2_dzeta1 + x3*dN3_dzeta1 + x4*dN4_dzeta1 + x5*dN5_dzeta1 + x6*dN6_dzeta1 + x7*dN7_dzeta1 + x8*dN8_dzeta1 + x9*dN9_dzeta1 + x10*dN10_dzeta1; // *
    double Jy1 = y1*dN1_dzeta1 + y2*dN2_dzeta1 + y3*dN3_dzeta1 + y4*dN4_dzeta1 + y5*dN5_dzeta1 + y6*dN6_dzeta1 + y7*dN7_dzeta1 + y8*dN8_dzeta1 + y9*dN9_dzeta1 + y10*dN10_dzeta1; // *
    double Jz1 = z1*dN1_dzeta1 + z2*dN2_dzeta1 + z3*dN3_dzeta1 + z4*dN4_dzeta1 + z5*dN5_dzeta1 + z6*dN6_dzeta1 + z7*dN7_dzeta1 + z8*dN8_dzeta1 + z9*dN9_dzeta1 + z10*dN10_dzeta1; // *
    // Terms in Jacobian Matrix (17.12)
    // double Jx1 = xl[0][0]*(4*zeta[0]-1) + 4*xl[0][4]*zeta[1] + 4*xl[0][6]*zeta[2] + 4*xl[0][7]*zeta4;
    // double Jy1 = xl[1][0]*(4*zeta[0]-1) + 4*xl[1][4]*zeta[1] + 4*xl[1][6]*zeta[2] + 4*xl[1][7]*zeta4;
    // double Jz1 = xl[2][0]*(4*zeta[0]-1) + 4*xl[2][4]*zeta[1] + 4*xl[2][6]*zeta[2] + 4*xl[2][7]*zeta4;

    double Jx2 = x1*dN1_dzeta2 + x2*dN2_dzeta2 + x3*dN3_dzeta2 + x4*dN4_dzeta2 + x5*dN5_dzeta2 + x6*dN6_dzeta2 + x7*dN7_dzeta2 + x8*dN8_dzeta2 + x9*dN9_dzeta2 + x10*dN10_dzeta2; // *
    double Jy2 = y1*dN1_dzeta2 + y2*dN2_dzeta2 + y3*dN3_dzeta2 + y4*dN4_dzeta2 + y5*dN5_dzeta2 + y6*dN6_dzeta2 + y7*dN7_dzeta2 + y8*dN8_dzeta2 + y9*dN9_dzeta2 + y10*dN10_dzeta2; // *
    double Jz2 = z1*dN1_dzeta2 + z2*dN2_dzeta2 + z3*dN3_dzeta2 + z4*dN4_dzeta2 + z5*dN5_dzeta2 + z6*dN6_dzeta2 + z7*dN7_dzeta2 + z8*dN8_dzeta2 + z9*dN9_dzeta2 + z10*dN10_dzeta2; // *
    // double Jx2 = xl[0][1]*(4*zeta[1]-1) + 4*xl[0][5]*zeta[2] + 4*xl[0][4]*zeta[0] + 4*xl[0][8]*zeta4;
    // double Jy2 = xl[1][1]*(4*zeta[1]-1) + 4*xl[1][5]*zeta[2] + 4*xl[1][4]*zeta[0] + 4*xl[1][8]*zeta4;
    // double Jz2 = xl[2][1]*(4*zeta[1]-1) + 4*xl[2][5]*zeta[2] + 4*xl[2][4]*zeta[0] + 4*xl[2][8]*zeta4;

    double Jx3 = x1*dN1_dzeta3 + x2*dN2_dzeta3 + x3*dN3_dzeta3 + x4*dN4_dzeta3 + x5*dN5_dzeta3 + x6*dN6_dzeta3 + x7*dN7_dzeta3 + x8*dN8_dzeta3 + x9*dN9_dzeta3 + x10*dN10_dzeta3; // *
    double Jy3 = y1*dN1_dzeta3 + y2*dN2_dzeta3 + y3*dN3_dzeta3 + y4*dN4_dzeta3 + y5*dN5_dzeta3 + y6*dN6_dzeta3 + y7*dN7_dzeta3 + y8*dN8_dzeta3 + y9*dN9_dzeta3 + y10*dN10_dzeta3; // *
    double Jz3 = z1*dN1_dzeta3 + z2*dN2_dzeta3 + z3*dN3_dzeta3 + z4*dN4_dzeta3 + z5*dN5_dzeta3 + z6*dN6_dzeta3 + z7*dN7_dzeta3 + z8*dN8_dzeta3 + z9*dN9_dzeta3 + z10*dN10_dzeta3; // *
    // double Jx3 = xl[0][2]*(4*zeta[2]-1) + 4*xl[0][6]*zeta[0] + 4*xl[0][5]*zeta[1] + 4*xl[0][9]*zeta4;
    // double Jy3 = xl[1][2]*(4*zeta[2]-1) + 4*xl[1][6]*zeta[0] + 4*xl[1][5]*zeta[1] + 4*xl[1][9]*zeta4;
    // double Jz3 = xl[2][2]*(4*zeta[2]-1) + 4*xl[2][6]*zeta[0] + 4*xl[2][5]*zeta[1] + 4*xl[2][9]*zeta4;

    double Jx4 = x1*dN1_dzeta4 + x2*dN2_dzeta4 + x3*dN3_dzeta4 + x4*dN4_dzeta4 + x5*dN5_dzeta4 + x6*dN6_dzeta4 + x7*dN7_dzeta4 + x8*dN8_dzeta4 + x9*dN9_dzeta4 + x10*dN10_dzeta4; // *
    double Jy4 = y1*dN1_dzeta4 + y2*dN2_dzeta4 + y3*dN3_dzeta4 + y4*dN4_dzeta4 + y5*dN5_dzeta4 + y6*dN6_dzeta4 + y7*dN7_dzeta4 + y8*dN8_dzeta4 + y9*dN9_dzeta4 + y10*dN10_dzeta4; // *
    double Jz4 = z1*dN1_dzeta4 + z2*dN2_dzeta4 + z3*dN3_dzeta4 + z4*dN4_dzeta4 + z5*dN5_dzeta4 + z6*dN6_dzeta4 + z7*dN7_dzeta4 + z8*dN8_dzeta4 + z9*dN9_dzeta4 + z10*dN10_dzeta4; // *
    // double Jx4 = xl[0][3]*(4*zeta4-1) + 4*xl[0][7]*zeta[0] + 4*xl[0][8]*zeta[1] + 4*xl[0][9]*zeta[2];
    // double Jy4 = xl[1][3]*(4*zeta4-1) + 4*xl[1][7]*zeta[0] + 4*xl[1][8]*zeta[1] + 4*xl[1][9]*zeta[2];
    // double Jz4 = xl[2][3]*(4*zeta4-1) + 4*xl[2][7]*zeta[0] + 4*xl[2][8]*zeta[1] + 4*xl[2][9]*zeta[2];

    // Terms in simplified Jacobian Matrix (3x3)
    double t1 = Jx2-Jx1; double t2 = Jx3-Jx1; double t3 = Jx4-Jx1;
    double t4 = Jy2-Jy1; double t5 = Jy3-Jy1; double t6 = Jy4-Jy1;
    double t7 = Jz2-Jz1; double t8 = Jz3-Jz1; double t9 = Jz4-Jz1;

    // Assembling the Jacobians Determinant
    double Jdet = (t1*(t5*t9-t6*t8) - t2*(t4*t9-t6*t7) + t3*(t4*t8-t5*t7))/6.0;

    // Saving the Jacobians Determinant
    // Ladruno BUGFIX: Jdet above already carries the tetrahedral 1/6 factor (it is the
    // element VOLUME, not the raw 3x3 determinant). The Gauss weights wg[]
    // sum to 1/6 (the natural-tet volume), so using xsj = Jdet applied the
    // 1/6 factor TWICE -> every reaction/stiffness came out 6x too soft
    // (verified by a uniaxial patch test: reaction = E*eps*A / 6). The volume
    // integrand must be the raw determinant D = 6*Jdet so that
    // sum(wg)*xsj = (1/6)*D = V. The derivative shape functions below already
    // use 1/(6*Jdet) = 1/D and are unaffected.
    xsj = 6.0 * Jdet;

    // qx1 - qx10 (17.24)
    shp[0][0] = 1/(6.0*Jdet)*(dN1_dzeta1*a1  + dN1_dzeta2*a2  + dN1_dzeta3*a3  + dN1_dzeta4*a4);
    shp[0][1] = 1/(6.0*Jdet)*(dN2_dzeta1*a1  + dN2_dzeta2*a2  + dN2_dzeta3*a3  + dN2_dzeta4*a4);
    shp[0][2] = 1/(6.0*Jdet)*(dN3_dzeta1*a1  + dN3_dzeta2*a2  + dN3_dzeta3*a3  + dN3_dzeta4*a4);
    shp[0][3] = 1/(6.0*Jdet)*(dN4_dzeta1*a1  + dN4_dzeta2*a2  + dN4_dzeta3*a3  + dN4_dzeta4*a4);
    shp[0][4] = 1/(6.0*Jdet)*(dN5_dzeta1*a1  + dN5_dzeta2*a2  + dN5_dzeta3*a3  + dN5_dzeta4*a4);
    shp[0][5] = 1/(6.0*Jdet)*(dN6_dzeta1*a1  + dN6_dzeta2*a2  + dN6_dzeta3*a3  + dN6_dzeta4*a4);
    shp[0][6] = 1/(6.0*Jdet)*(dN7_dzeta1*a1  + dN7_dzeta2*a2  + dN7_dzeta3*a3  + dN7_dzeta4*a4);
    shp[0][7] = 1/(6.0*Jdet)*(dN8_dzeta1*a1  + dN8_dzeta2*a2  + dN8_dzeta3*a3  + dN8_dzeta4*a4);
    shp[0][8] = 1/(6.0*Jdet)*(dN9_dzeta1*a1  + dN9_dzeta2*a2  + dN9_dzeta3*a3  + dN9_dzeta4*a4);
    shp[0][9] = 1/(6.0*Jdet)*(dN10_dzeta1*a1 + dN10_dzeta2*a2 + dN10_dzeta3*a3 + dN10_dzeta4*a4);

    // qy1 - qy10 (17.24)
    shp[1][0] = 1/(6.0*Jdet)*(dN1_dzeta1*b1  + dN1_dzeta2*b2  + dN1_dzeta3*b3  + dN1_dzeta4*b4);
    shp[1][1] = 1/(6.0*Jdet)*(dN2_dzeta1*b1  + dN2_dzeta2*b2  + dN2_dzeta3*b3  + dN2_dzeta4*b4);
    shp[1][2] = 1/(6.0*Jdet)*(dN3_dzeta1*b1  + dN3_dzeta2*b2  + dN3_dzeta3*b3  + dN3_dzeta4*b4);
    shp[1][3] = 1/(6.0*Jdet)*(dN4_dzeta1*b1  + dN4_dzeta2*b2  + dN4_dzeta3*b3  + dN4_dzeta4*b4);
    shp[1][4] = 1/(6.0*Jdet)*(dN5_dzeta1*b1  + dN5_dzeta2*b2  + dN5_dzeta3*b3  + dN5_dzeta4*b4);
    shp[1][5] = 1/(6.0*Jdet)*(dN6_dzeta1*b1  + dN6_dzeta2*b2  + dN6_dzeta3*b3  + dN6_dzeta4*b4);
    shp[1][6] = 1/(6.0*Jdet)*(dN7_dzeta1*b1  + dN7_dzeta2*b2  + dN7_dzeta3*b3  + dN7_dzeta4*b4);
    shp[1][7] = 1/(6.0*Jdet)*(dN8_dzeta1*b1  + dN8_dzeta2*b2  + dN8_dzeta3*b3  + dN8_dzeta4*b4);
    shp[1][8] = 1/(6.0*Jdet)*(dN9_dzeta1*b1  + dN9_dzeta2*b2  + dN9_dzeta3*b3  + dN9_dzeta4*b4);
    shp[1][9] = 1/(6.0*Jdet)*(dN10_dzeta1*b1 + dN10_dzeta2*b2 + dN10_dzeta3*b3 + dN10_dzeta4*b4);

    // qz1 - qz10 (17.24)
    shp[2][0] = 1/(6.0*Jdet)*(dN1_dzeta1*c1  + dN1_dzeta2*c2  + dN1_dzeta3*c3  + dN1_dzeta4*c4);
    shp[2][1] = 1/(6.0*Jdet)*(dN2_dzeta1*c1  + dN2_dzeta2*c2  + dN2_dzeta3*c3  + dN2_dzeta4*c4);
    shp[2][2] = 1/(6.0*Jdet)*(dN3_dzeta1*c1  + dN3_dzeta2*c2  + dN3_dzeta3*c3  + dN3_dzeta4*c4);
    shp[2][3] = 1/(6.0*Jdet)*(dN4_dzeta1*c1  + dN4_dzeta2*c2  + dN4_dzeta3*c3  + dN4_dzeta4*c4);
    shp[2][4] = 1/(6.0*Jdet)*(dN5_dzeta1*c1  + dN5_dzeta2*c2  + dN5_dzeta3*c3  + dN5_dzeta4*c4);
    shp[2][5] = 1/(6.0*Jdet)*(dN6_dzeta1*c1  + dN6_dzeta2*c2  + dN6_dzeta3*c3  + dN6_dzeta4*c4);
    shp[2][6] = 1/(6.0*Jdet)*(dN7_dzeta1*c1  + dN7_dzeta2*c2  + dN7_dzeta3*c3  + dN7_dzeta4*c4);
    shp[2][7] = 1/(6.0*Jdet)*(dN8_dzeta1*c1  + dN8_dzeta2*c2  + dN8_dzeta3*c3  + dN8_dzeta4*c4);
    shp[2][8] = 1/(6.0*Jdet)*(dN9_dzeta1*c1  + dN9_dzeta2*c2  + dN9_dzeta3*c3  + dN9_dzeta4*c4);
    shp[2][9] = 1/(6.0*Jdet)*(dN10_dzeta1*c1 + dN10_dzeta2*c2 + dN10_dzeta3*c3 + dN10_dzeta4*c4);

    // N1 - N10 (notice N9 and N10 are switched up)
    shp[3][0] = zeta[0]*(2*zeta[0]-1);
    shp[3][1] = zeta[1]*(2*zeta[1]-1);
    shp[3][2] = zeta[2]*(2*zeta[2]-1);
    shp[3][3] = zeta4*(2*zeta4-1);
    shp[3][4] = 4*zeta[0]*zeta[1];
    shp[3][5] = 4*zeta[1]*zeta[2];
    shp[3][6] = 4*zeta[2]*zeta[0];
    shp[3][7] = 4*zeta[0]*zeta4;
    shp[3][9] = 4*zeta[1]*zeta4; // *
    // shp[3][8] = 4*zeta[1]*zeta4;
    shp[3][8] = 4*zeta[2]*zeta4; // *
    // shp[3][9] = 4*zeta[2]*zeta4;

    return ;
}


void
TenNodeTetrahedron::onActivate()
{

    Domain* theDomain = this->getDomain();
    this->setDomain(theDomain);
    this->update();
}

void
TenNodeTetrahedron::onDeactivate()
{

}
