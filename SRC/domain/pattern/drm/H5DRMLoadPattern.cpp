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
// 2019 By Jose Abell @ Universidad de los Andes, Chile
// www.joseabell.com | https://github.com/jaabell | jaabell@miuandes.cl
// ============================================================================
// Please read detailed description in H5DRM.h.
// ============================================================================

#ifdef _H5DRM

#include <iostream>
#include <string>
#include <sstream>
#include <math.h>
#include <time.h>
#include <hdf5.h>
#include <H5DRMLoadPattern.h>

#include <Channel.h>
#include <elementAPI.h>

#include <OPS_Globals.h>
#include <map>
#include <set>
#include <cstring>  // Ladruno WP-187: strcmp (flag parse)
#include <cctype>   // Ladruno WP-187: isalpha (flag parse)
#include <unordered_map>   // Ladruno #1647
#include <unordered_set>   // Ladruno #1647
#include <algorithm>
#include <vector>
#include <Message.h>

#if defined(_PARALLEL_PROCESSING) || defined(_PARALLEL_INTERPRETERS)
#include <mpi.h>
#endif

#include <limits>   //For std::numeric_limits<double>::epsilon()
#include <chrono>   // Ladruno WP-187: read timer

#include <Node.h>
#include <NodeIter.h>

#include <Element.h>
#include <ElementIter.h>
#include <MP_Constraint.h>        // Ladruno #1647
#include <MP_ConstraintIter.h>    // Ladruno #1647
#include <LadrunoThreads.h>       // Ladruno #1647: ladruno_parallelRanks
#include <DRMHigherOrderNode.h>   // Ladruno (ADR-88)
#include <classTags.h>            // Ladruno #1639


#define numNodeDOF 3  // Only nodes with 3-dofs per node can be used in DRM... :/

using namespace std;

#define DEBUG_NODE_MATCHING false
#define DEBUG_DRM_INTEGRATION false
#define DEBUG_DRM_FORCES false
#define DEBUG_WITH_GMSH false


Vector H5DRM_calculate_cross_product(const Vector& a, const Vector& b);
bool read_int_dataset_into_id(const hid_t& h5drm_dataset, std::string dataset_name, ID& result);
bool read_scalar_double_dataset_into_double(const hid_t& h5drm_dataset, std::string dataset_name, double& result);
bool read_double_dataset_into_vector(const hid_t& h5drm_dataset, std::string dataset_name, Vector& result);
bool read_double_dataset_into_matrix(const hid_t& h5drm_dataset, std::string dataset_name, Matrix& result);
bool read_int_dataset_into_array(const hid_t& h5drm_dataset, std::string dataset_name, int *& result);


#define HDF5_CLOSE_AND_REPORT(id, close_func, msg)  \
    if ((id) > 0 && (close_func(id)) < 0)           \
    {                                               \
        H5DRMerror << "Error closing " << msg << "." << endl; \
    }


static int numH5DRMpatterns = 0;

void* OPS_H5DRMLoadPattern()
{

    if (numH5DRMpatterns == 0)
    {
        opserr << "H5DRM - An HDF5 based DRM implementation. \n"
               << "          By:  Jose Abell (Prof. Universidad de los Andes, Chile) \n";
    }
    numH5DRMpatterns++;

    if (OPS_GetNumRemainingInputArgs() < 2) {
        opserr << "insufficient number of args\n";
        return 0;
    }

    LoadPattern *thePattern = 0;

    int num = 1;
    int tag = 0;
    OPS_GetIntInput(&num, &tag);

    std::string filename = OPS_GetString();

    // Ladruno WP-187: optional flags AFTER all positional arguments:
    //   -verbose             per-step "H5DRM(r) : t = ..." lines (off by default)
    //   -prefetch <nsteps>   time steps per in-memory block (default: the chunk length; 0 = off)
    //   -chunkCacheMB <mb>   HDF5 chunk cache per dataset (default: sized per rank; 0 = HDF5 default)
    // The positional parse below sees only the tokens before the first flag, so the
    // existing counts (including the "exactly 12 left" test for T and x0) still hold.
    // A flag is a token starting with '-' and a letter, so "-1" stays a number.
    bool opt_verbose = false;
    int opt_prefetch = -1;
    double opt_cache_mb = -1.0;
    int npos = OPS_GetNumRemainingInputArgs();
    {
        const int nrest = npos;
        int consumed = 0;
        bool inflags = false;
        while (consumed < nrest)
        {
            const char *s = OPS_GetString();
            consumed++;
            const bool isflag = (s != 0 && s[0] == '-' && isalpha((unsigned char) s[1]));
            if (!isflag)
            {
                if (inflags)
                {
                    opserr << "WARNING pattern H5DRM: positional argument after a flag; flags go last\n";
                    return 0;
                }
                continue;
            }
            if (!inflags)
            {
                npos = consumed - 1;
                inflags = true;
            }
            if (strcmp(s, "-verbose") == 0)
            {
                opt_verbose = true;
            }
            else if (strcmp(s, "-prefetch") == 0 || strcmp(s, "-chunkCacheMB") == 0)
            {
                const bool is_prefetch = (strcmp(s, "-prefetch") == 0);
                if (consumed >= nrest)
                {
                    opserr << "WARNING pattern H5DRM: " << (is_prefetch ? "-prefetch" : "-chunkCacheMB") << " needs a value\n";
                    return 0;
                }
                consumed++;
                int ok = is_prefetch ? OPS_GetIntInput(&num, &opt_prefetch)
                                     : OPS_GetDoubleInput(&num, &opt_cache_mb);
                if (ok < 0)
                {
                    opserr << "WARNING pattern H5DRM: invalid value after " << (is_prefetch ? "-prefetch" : "-chunkCacheMB") << "\n";
                    return 0;
                }
            }
            else
            {
                opserr << "WARNING pattern H5DRM: unknown flag " << s << " (known: -verbose, -prefetch n, -chunkCacheMB mb)\n";
                return 0;
            }
        }
        if (consumed > 0)
            OPS_ResetCurrentInputArg(-consumed);
    }
    // Positional reads below count against npos (the tokens before the first flag).
    int npos_read = 0;
    auto numPositionalLeft = [&]() { return npos - npos_read; };
    auto getPosDouble = [&](double *v) { npos_read++; return OPS_GetDoubleInput(&num, v); };
    auto getPosInt = [&](int *v) { npos_read++; return OPS_GetIntInput(&num, v); };

    double factor = 1.0;
    if (numPositionalLeft() > 0)
        getPosDouble(&factor);

    double crd_scale = 1.0;
    double distance_tolerance = 1e-3;
    bool do_coordinate_transformation = false;
    double T00 = 1.0; double T01 = 0.0; double T02 = 0.0;
    double T10 = 0.0; double T11 = 1.0; double T12 = 0.0;
    double T20 = 0.0; double T21 = 0.0; double T22 = 1.0;
    double x00 = 0.0; double x01 = 0.0; double x02 = 0.0;

    if (numPositionalLeft() > 1)
    {
        getPosDouble(&crd_scale);
        opserr << "crd_scale = " << crd_scale << endln;
    }

    if (numPositionalLeft() > 1)
    {
        getPosDouble(&distance_tolerance);
        opserr << "distance_tolerance = " << distance_tolerance << endln;
    }

    int int_do_coordinate_transformation;
    if (numPositionalLeft() > 1)
    {
        getPosInt(&int_do_coordinate_transformation);
        do_coordinate_transformation = int_do_coordinate_transformation;
        opserr << "do_coordinate_transformation = " << do_coordinate_transformation << endln;
    }

    if (numPositionalLeft() == 12)
    {
        getPosDouble(&T00);
        getPosDouble(&T01);
        getPosDouble(&T02);
        getPosDouble(&T10);
        getPosDouble(&T11);
        getPosDouble(&T12);
        getPosDouble(&T20);
        getPosDouble(&T21);
        getPosDouble(&T22);
        getPosDouble(&x00);
        getPosDouble(&x01);
        getPosDouble(&x02);
        opserr << "T = " <<  endln;
        opserr << "    " << T00 << " " << T01 << " " << T02 << endln;
        opserr << "    " << T10 << " " << T11 << " " << T12 << endln;
        opserr << "    " << T20 << " " << T21 << " " << T22 << endln;
        opserr << "x0 = " <<  endln;
        opserr << "     " << x00 << " " << x01 << " " << x02 << endln;
    }



    thePattern = new H5DRMLoadPattern(tag, filename,
                           factor,
                           crd_scale,
                           distance_tolerance,
                           do_coordinate_transformation,
                           T00, T01, T02,
                           T10, T11, T12,
                           T20, T21, T22,
                           x00, x01, x02);

    ((H5DRMLoadPattern *) thePattern)->setReadOptions(opt_verbose, opt_prefetch, opt_cache_mb);

    return thePattern;
}


















H5DRMLoadPattern::H5DRMLoadPattern()
    : LoadPattern(0, PATTERN_TAG_H5DRM),
      DRM_F(100),
      DRM_D(100),
      DRM_A(100),
      last_integration_time(0),
      t1(0), t2(0), tend(0),
      cFactor(1),
      crd_scale(0),
      distance_tolerance(0),
      flag_initialized(false),
      station_id2data_pos(100),
      ih5_fname(0), ih5_vel(0), ih5_vel_ds(0), ih5_dis(0), ih5_dis_ds(0), ih5_acc(0), ih5_acc_ds(0), ih5_one_node_ms(0), ih5_xfer_plist(0),       
      do_coordinate_transformation(true),
      T(3, 3),
      x0(3)
{

    T(0, 0) = 1;
    T(0, 1) = 0;
    T(0, 2) = 0;
    T(1, 0) = 0;
    T(1, 1) = 1;
    T(1, 2) = 0;
    T(2, 0) = 0;
    T(2, 1) = 0;
    T(2, 2) = 1;
    x0(0) = 0;
    x0(1) = 0;
    x0(2) = 0;


    MPI_local_rank = 0;
#if defined(_PARALLEL_PROCESSING) || defined(_PARALLEL_INTERPRETERS)
    MPI_Comm_rank(MPI_COMM_WORLD, &MPI_local_rank);
#endif
    H5DRMout << "H5DRMLoadPattern - empty constructor\n";
}



H5DRMLoadPattern::H5DRMLoadPattern(
    int tag,
    std::string dataset_fname_,
    double cFactor_,
    double crd_scale_,
    double distance_tolerance_,
    bool do_coordinate_transformation_,
    double T00, double T01, double T02,
    double T10, double T11, double T12,
    double T20, double T21, double T22,
    double x00, double x01, double x02
)
    : LoadPattern(tag, PATTERN_TAG_H5DRM),
      dataset_fname(dataset_fname_),
      DRM_F(100),
      DRM_D(100),
      DRM_A(100),
      last_integration_time(0),
      t1(0), t2(0), tend(0),
      cFactor(cFactor_),
      crd_scale(crd_scale_),
      distance_tolerance(distance_tolerance_),
      flag_initialized(false),
      station_id2data_pos(100),
      ih5_fname(0), ih5_vel(0), ih5_vel_ds(0), ih5_dis(0), ih5_dis_ds(0), ih5_acc(0), ih5_acc_ds(0), ih5_one_node_ms(0), ih5_xfer_plist(0),
      do_coordinate_transformation(do_coordinate_transformation_),
      T(3, 3),
      x0(3)
{

    MPI_local_rank = 0;
#if defined(_PARALLEL_PROCESSING) || defined(_PARALLEL_INTERPRETERS)
    MPI_Comm_rank(MPI_COMM_WORLD, &MPI_local_rank);
#endif


    T(0, 0) = T00;
    T(0, 1) = T01;
    T(0, 2) = T02;
    T(1, 0) = T10;
    T(1, 1) = T11;
    T(1, 2) = T12;
    T(2, 0) = T20;
    T(2, 1) = T21;
    T(2, 2) = T22;
    x0(0) = x00;
    x0(1) = x01;
    x0(2) = x02;


    if (numH5DRMpatterns == 0 && MPI_local_rank == 0)
    {
        opserr << " \n"
               << "---------------------------------------------------------------------------\n"
               << "H5DRM - Domain reduction method load pattern. \n"
               << "       \n"
               << "      By:  Jose Abell (Prof. Universidad de los Andes, Chile) \n"
               << "       \n"
               << "      Bug reports to OpenSees github repo and use @jaabell to get my\n"
               << "      attention. Send input files and DRM datasets through dropbox or\n"
               << "      similar service.  \n"
               << "       \n"
               << "      www.joseabell.com | https://github.com/jaabell | jaabell@miuandes.cl \n"
               << "---------------------------------------------------------------------------\n";
    }
    numH5DRMpatterns++;
}

std::string vector_to_string(Vector v)
{
    std::stringstream ss;
    ss << "( ";
    for (int i = 0; i < v.Size(); ++i)
    {
        ss << v[i] << " ";
    }
    ss << ")";
    string s = ss.str();

    return s;
}


void H5DRMLoadPattern::do_intitialization()
{
    Domain *theDomain = this->getDomain();

    if (theDomain == 0)
    {
        return;
    }

    if (MPI_local_rank == 0)
    {
        H5DRMout << "initializing - filename : " << dataset_fname << "\n";
    }

    //===========================================================================
    // Open the specified file for read only
    //===========================================================================
    hid_t file_access_plist   = H5Pcreate(H5P_FILE_ACCESS);


    ih5_fname = H5Fopen(dataset_fname.c_str(), H5F_ACC_RDONLY, file_access_plist);

    if (ih5_fname < 0)
    {
        H5DRMerror << "Error opening HDF5 file: " << dataset_fname << endl;
        return;
    }


    //===========================================================================
    // MAP DRM data to local domain
    //===========================================================================

    H5DRMout << "Initialize" << endln;

    ID internal;
    Matrix xyz;
    Vector drmbox_x0;
    read_double_dataset_into_vector(ih5_fname, "DRM_Metadata/drmbox_x0", drmbox_x0);
    read_double_dataset_into_matrix(ih5_fname, "DRM_Data/xyz", xyz);
    read_int_dataset_into_id(ih5_fname, "DRM_Data/internal", internal);
    read_int_dataset_into_id(ih5_fname, "DRM_Data/data_location", station_id2data_pos);
    read_scalar_double_dataset_into_double(ih5_fname, "DRM_Metadata/drmbox_xmax", drmbox_xmax);
    read_scalar_double_dataset_into_double(ih5_fname, "DRM_Metadata/drmbox_xmin", drmbox_xmin);
    read_scalar_double_dataset_into_double(ih5_fname, "DRM_Metadata/drmbox_ymax", drmbox_ymax);
    read_scalar_double_dataset_into_double(ih5_fname, "DRM_Metadata/drmbox_ymin", drmbox_ymin);
    read_scalar_double_dataset_into_double(ih5_fname, "DRM_Metadata/drmbox_zmax", drmbox_zmax);
    read_scalar_double_dataset_into_double(ih5_fname, "DRM_Metadata/drmbox_zmin", drmbox_zmin);
    read_scalar_double_dataset_into_double(ih5_fname, "DRM_Metadata/dt", dt);
    read_scalar_double_dataset_into_double(ih5_fname, "DRM_Metadata/tstart", tstart);
    read_scalar_double_dataset_into_double(ih5_fname, "DRM_Metadata/tend", tend);

    N_timesteps = int((tend - tstart) / dt);

    last_integration_time = theDomain->getCurrentTime();

    int NDRM_points = xyz.noRows();

    std::string transformation_status("(not transformed)");

    if (do_coordinate_transformation)
    {
        transformation_status = "(transformed)";

        if (MPI_local_rank == 0)
        {
            H5DRMout << "Applying coordinate transformation  xyz (new) = T xyz (old) + x0  with" << endl;
            H5DRMout << "T = " << "(" << T(0, 0) << " " << T(0, 1) << " " << T(0, 2) << ") (" << T(1, 0) << " " << T(1, 1) << " " << T(1, 2) << ") (" << T(2, 0) << " " << T(2, 1) << " " << T(2, 2) << ")" << endln;
            H5DRMout << "x0 = " << vector_to_string(x0) << endln;
            H5DRMout << "crd_scale = " << crd_scale << endln;
            H5DRMout << "NDRM_points = " << NDRM_points << endln;

            H5DRMout << "drmbox_x0 = " << vector_to_string(drmbox_x0) << " (before transformation)" << endln;
        }
        // utility for point transformation
        auto lam_transform = [this, &drmbox_x0](Vector & point) {
            static Vector copy(3);
            copy = point;
            copy -= drmbox_x0;
            copy *= crd_scale;
            point.addMatrixVector(0.0, T, copy, 1.0);
            point += x0;
        };

        // transform all points
        for (int i = 0; i < NDRM_points; ++i)
        {
            static Vector row(3);
            row(0) = xyz(i, 0);
            row(1) = xyz(i, 1);
            row(2) = xyz(i, 2);
            lam_transform(row);
            xyz(i, 0) = row(0);
            xyz(i, 1) = row(1);
            xyz(i, 2) = row(2);
        }

        // transform bounding box
        static Vector pmax(3);
        static Vector pmin(3);
        pmax(0) = drmbox_xmax;
        pmax(1) = drmbox_ymax;
        pmax(2) = drmbox_zmax;
        pmin(0) = drmbox_xmin;
        pmin(1) = drmbox_ymin;
        pmin(2) = drmbox_zmin;
        lam_transform(pmax);
        lam_transform(pmin);
        drmbox_xmax = pmax(0);
        drmbox_ymax = pmax(1);
        drmbox_zmax = pmax(2);
        drmbox_xmin = pmin(0);
        drmbox_ymin = pmin(1);
        drmbox_zmin = pmin(2);

        // transform drm x0, which is not the user-defined x0
        drmbox_x0 = x0;

        if (MPI_local_rank == 0)
        {
            H5DRMout << "drmbox_x0 = " << vector_to_string(drmbox_x0) << " (after transformation)" << endln;
        }
    }

    double d_tol = distance_tolerance;
    double d_err = 0;
    int n_nodes_found = 0;

    node_matching_BruteForce(d_tol, internal, xyz, drmbox_x0, d_err, n_nodes_found );


    if (MPI_local_rank == 0)
    {
        H5DRMout << "Dataset has " << NDRM_points << " data-points\n";
        H5DRMout << "drmbox_x0   =  " << vector_to_string(drmbox_x0) << " " << transformation_status.c_str() << "\n";
        H5DRMout << "drmbox_xmax =  " << drmbox_xmax << " " << transformation_status.c_str() << "\n";
        H5DRMout << "drmbox_xmin =  " << drmbox_xmin << " " << transformation_status.c_str() << "\n";
        H5DRMout << "drmbox_ymax =  " << drmbox_ymax << " " << transformation_status.c_str() << "\n";
        H5DRMout << "drmbox_ymin =  " << drmbox_ymin << " " << transformation_status.c_str() << "\n";
        H5DRMout << "drmbox_zmax =  " << drmbox_zmax << " " << transformation_status.c_str() << "\n";
        H5DRMout << "drmbox_zmin =  " << drmbox_zmin << " " << transformation_status.c_str() << "\n";
        H5DRMout << "DRM BBox X  =  " << drmbox_xmax - drmbox_xmin << " " << transformation_status.c_str() << "\n";
        H5DRMout << "DRM BBox Y  =  " << drmbox_ymax - drmbox_ymin << " " << transformation_status.c_str() << "\n";
        H5DRMout << "DRM BBox Z  =  " << drmbox_zmax - drmbox_zmin << " " << transformation_status.c_str() << "\n";
    }

    if (DEBUG_WITH_GMSH)
    {
        if (MPI_local_rank == 0 )
        {
            char viewstations[100];
            sprintf(viewstations, "stations.msh");
            FILE * fptr = fopen(viewstations, "w");
            fprintf(fptr, "$MeshFormat\n");
            fprintf(fptr, "2.2 0 8\n");
            fprintf(fptr, "$EndMeshFormat\n");
            fprintf(fptr, "$Nodes\n");
            fprintf(fptr, "%d\n", NDRM_points);
            for (int i = 0; i < NDRM_points; ++i)
            {
                fprintf(fptr, "%d %f %f %f\n", i + 1, xyz(i, 0), xyz(i, 1), xyz(i, 2));
            }
            fprintf(fptr, "$EndNodes\n");
            fprintf(fptr, "$Elements\n");
            fprintf(fptr, "%d\n", NDRM_points);
            for (int i = 0; i < NDRM_points; ++i)
            {
                fprintf(fptr, "%d 15 2 1 1 %d\n", i + 1, i + 1);
            }
            fprintf(fptr, "$EndElements\n");
            fclose(fptr);
        }

        char viewdrm[100];
        sprintf(viewdrm, "drm.%d.msh", MPI_local_rank);
        FILE * fptrdrm = fopen(viewdrm, "w");

        fprintf(fptrdrm, "$MeshFormat\n");
        fprintf(fptrdrm, "2.2 0 8\n");
        fprintf(fptrdrm, "$EndMeshFormat\n");
        fprintf(fptrdrm, "$Nodes\n");
        fprintf(fptrdrm, "%d\n", theDomain->getNumNodes());

        NodeIter& node_iter = theDomain->getNodes();
        Node* node_ptr = 0;
        int drmtag = NDRM_points;
        while ((node_ptr = node_iter()) != 0)
        {
            const Vector& xyz_node = node_ptr->getCrds();
            fprintf(fptrdrm, "%d %f %f %f\n", ++drmtag, xyz_node(0), xyz_node(1), xyz_node(2));
        }
        fprintf(fptrdrm, "$EndNodes\n");


        fprintf(fptrdrm, "$Elements\n");
        fprintf(fptrdrm, "%d\n", theDomain->getNumNodes());
        int ndrmpoint = drmtag - 1;
        drmtag = n_nodes_found + 1;
        for (int i = 0; i < ndrmpoint; ++i)
        {
            fprintf(fptrdrm, "%d 15 2 1 %d %d\n", drmtag, 5 + MPI_local_rank, drmtag);
            ++drmtag;
        }
        fprintf(fptrdrm, "$EndElements\n");


        fclose(fptrdrm);
    }

    H5DRMout << "Found and connected " << n_nodes_found << " of " << NDRM_points << " nodes (d_err = " << d_err << ")\n";
    DRM_F.resize(3 * n_nodes_found);
    DRM_D.resize(3 * n_nodes_found);
    DRM_A.resize(3 * n_nodes_found);

    DRM_F.Zero();
    DRM_D.Zero();
    DRM_A.Zero();

    char mshfilename[100];
    FILE * fptr = 0;
    if (DEBUG_WITH_GMSH)
    {
        sprintf(mshfilename, "drmnodes.%d.msh", MPI_local_rank);
        fptr = fopen(mshfilename, "w");
        fprintf(fptr, "$MeshFormat\n");
        fprintf(fptr, "2.2 0 8\n");
        fprintf(fptr, "$EndMeshFormat\n");
        fprintf(fptr, "$NodeData\n");
        fprintf(fptr, "    1\n");
        fprintf(fptr, "\"DRM Nodes\"\n");
        fprintf(fptr, "1\n");
        fprintf(fptr, "0.0000000000e+00\n");
        fprintf(fptr, "3\n");
        fprintf(fptr, "0\n");
        fprintf(fptr, "1\n");
        fprintf(fptr, "%d\n", DRM_Nodes.Size());
        for (int i = 0; i < DRM_Nodes.Size(); ++i)
        {
            fprintf(fptr, "%d %d\n", DRM_Nodes(i), 1 * DRM_Boundary_Flag(i) + 2 * (1 - DRM_Boundary_Flag(i)));
        }
        fprintf(fptr, "$EndNodeData\n");
        fclose(fptr);
    }


    // Identify Elements on DRM boundary. Ladruno (ADR-88): an element may
    // additionally report SECONDARY (non-corner) local nodes via the
    // DRMHigherOrderNode interface -- e.g. the 6 mid-edge nodes of a
    // BezierTet10 -- whose free-field motion is reconstructed from a linear
    // combination of the element's own PRIMARY (corner) nodes instead of
    // matched directly to an H5DRM station (the ShakerMaker grid never
    // provides one at a mid-edge point). This is exact, not an approximation,
    // whenever the free field varies linearly across the element -- see
    // ADR-88 (10ter) for why this does not conflict with BezierTet10's
    // non-interpolatory Bernstein basis. Elements that do not implement the
    // interface behave exactly as before this ADR.
    //
    // Ladruno (ADR-88, primary-node fallback; rule of #1647): a mesh may not fit the stations. The two
    // shells of the box are one station spacing apart, whatever the size of the elements, so a corner
    // node of a layer element may have no station within `distance_tolerance`. Such a node takes the
    // motion and the side (boundary or exterior) of its nearest station.
    //
    // Which elements need a load? A boundary node carries the total motion, an exterior node only the
    // scattered motion. An element with nodes of both sides acts on a jump of the whole free field unless it
    // gets -K_be u_e0 and K_eb u_b0. That holds for EVERY element with nodes of both sides that is joined to
    // the soil: a footing, a row of fill or a wall that stands across the layer as well, however high.
    // With all of them loaded, a uniform translation of the free field comes out exactly for any mesh and
    // for any choice of stations; with one left out it does not. So there is no limit on the distance.
    //
    // Only a body that is not joined to the soil stays without load: nothing makes it follow the ground.
    // A body is a set of elements that hang together by shared nodes or by MP constraints. It takes part if
    // one of its nodes is matched to a station, or if a station lies inside one of its elements (a mesh of
    // 1.5 m on stations 1 m apart may have no matched node in the whole layer, but soil always holds the
    // stations). The bodies are found before any element is taken, so the order does not matter.
    // SECONDARY (mid-edge) nodes never take a station: they follow their parents (above).
    const double inf = std::numeric_limits<double>::infinity();
    auto is_matched = [&](int node_tag) -> bool {
        std::map<int, int>::iterator it = nodetag2local_pos.find(node_tag);
        return it != nodetag2local_pos.end() && it->second < n_nodes_found;
    };
    // The nearest station of a node, searched once: O(number of stations)
    struct NearestStation { int id; double dist; };
    std::unordered_map<int, NearestStation> nearestStation;
    auto nearest_station = [&](int node_tag) -> NearestStation {
        std::unordered_map<int, NearestStation>::iterator it = nearestStation.find(node_tag);
        if (it != nearestStation.end())
            return it->second;
        NearestStation best = {-1, inf};
        Node* nodePtr = theDomain->getNode(node_tag);
        if (nodePtr != 0 && nodePtr->getCrds().Size() == 3)
        {
            const Vector& p = nodePtr->getCrds();
            for (int ii = 0; ii < xyz.noRows(); ++ii)
            {
                const double dx = p(0) - xyz(ii, 0), dy = p(1) - xyz(ii, 1), dz = p(2) - xyz(ii, 2);
                const double d = dx * dx + dy * dy + dz * dz;
                if (d < best.dist) { best.dist = d; best.id = ii; }
            }
            best.dist = sqrt(best.dist);
        }
        nearestStation[node_tag] = best;
        return best;
    };
    auto has_both_sides = [&](const ID& nodes) -> bool {
        bool boundary = false, exterior = false;
        for (int i = 0; i < nodes.Size() && !(boundary && exterior); ++i)
        {
            if (!is_matched(nodes(i)) && nearest_station(nodes(i)).id < 0)
                return false;   // no node with 3 coordinates
            const int flag = is_matched(nodes(i)) ? DRM_Boundary_Flag(nodetag2local_pos[nodes(i)])
                                                  : internal(nearest_station(nodes(i)).id);
            (flag ? boundary : exterior) = true;
        }
        return boundary && exterior;
    };

    // The box of the stations in its own axes: toBox = T^-1. By cofactors, not with Matrix::Invert: that would
    // be the first LAPACK call of an explicit run, and on Linux each later step then takes twice as long (#1684).
    double toBox[3][3] = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
    bool boxFrameOk = true;
    if (do_coordinate_transformation)
    {
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
            {
                const int r1 = (j + 1) % 3, r2 = (j + 2) % 3, c1 = (i + 1) % 3, c2 = (i + 2) % 3;
                toBox[i][j] = T(r1, c1) * T(r2, c2) - T(r1, c2) * T(r2, c1);
            }
        const double det = T(0, 0) * toBox[0][0] + T(0, 1) * toBox[1][0] + T(0, 2) * toBox[2][0];
        boxFrameOk = (det != 0.0);
        for (int i = 0; i < 3 && boxFrameOk; ++i)
            for (int j = 0; j < 3; ++j)
                toBox[i][j] /= det;
    }
    auto extend = [&toBox](double x, double y, double z, double lo[3], double hi[3]) {
        for (int c = 0; c < 3; ++c)
        {
            const double q = toBox[c][0] * x + toBox[c][1] * y + toBox[c][2] * z;
            lo[c] = std::min(lo[c], q);
            hi[c] = std::max(hi[c], q);
        }
    };
    double box_lo[3] = {inf, inf, inf}, box_hi[3] = {-inf, -inf, -inf};   // all stations
    double in_lo[3] = {inf, inf, inf}, in_hi[3] = {-inf, -inf, -inf};     // stations of the inner shell
    for (int ii = 0; ii < xyz.noRows(); ++ii)
    {
        extend(xyz(ii, 0), xyz(ii, 1), xyz(ii, 2), box_lo, box_hi);
        if (internal(ii))
            extend(xyz(ii, 0), xyz(ii, 1), xyz(ii, 2), in_lo, in_hi);
    }
    double layerCell = 0.0;   // diagonal of one cell of the layer; infinite without an inner shell
    for (int c = 0; c < 3; ++c)
    {
        const double t = std::max(in_lo[c] - box_lo[c], box_hi[c] - in_hi[c]);
        layerCell += t * t;
    }
    layerCell = sqrt(layerCell);
    auto holds_a_station = [&](const ID& nodes) -> bool {
        double lo[3] = {inf, inf, inf}, hi[3] = {-inf, -inf, -inf};       // in the axes of the box
        double xlo[3] = {inf, inf, inf}, xhi[3] = {-inf, -inf, -inf};     // in the axes of the model
        for (int i = 0; i < nodes.Size(); ++i)
        {
            Node* nodePtr = theDomain->getNode(nodes(i));
            if (nodePtr == 0 || nodePtr->getCrds().Size() != 3)
                return false;
            const Vector& p = nodePtr->getCrds();
            extend(p(0), p(1), p(2), lo, hi);
            for (int c = 0; c < 3; ++c)
            {
                xlo[c] = std::min(xlo[c], p(c));
                xhi[c] = std::max(xhi[c], p(c));
            }
        }
        const double size = std::min(layerCell, sqrt((hi[0]-lo[0])*(hi[0]-lo[0]) + (hi[1]-lo[1])*(hi[1]-lo[1])
                                                     + (hi[2]-lo[2])*(hi[2]-lo[2])));
        for (int c = 0; c < 3; ++c)
        {
            // 1 % allows for a surface that is not quite level: what lies on the box only touches it. Where the
            // element or the box has no extent (a shell; stations in one plane or on one line), touching is enough.
            const double common = std::min(hi[c], box_hi[c]) - std::max(lo[c], box_lo[c]);
            const double extent = std::min(hi[c] - lo[c], box_hi[c] - box_lo[c]);
            if (extent > 0.01 * size ? common <= 0.01 * std::min(extent, size) : common < -0.01 * size)
                return false;
        }
        // A brick in the air above the low side of a slope reaches into the box, but holds no station
        const double tol = 0.01 * sqrt((xhi[0]-xlo[0])*(xhi[0]-xlo[0]) + (xhi[1]-xlo[1])*(xhi[1]-xlo[1])
                                       + (xhi[2]-xlo[2])*(xhi[2]-xlo[2]));
        for (int ii = 0; ii < xyz.noRows(); ++ii)
        {
            bool inside = true;
            for (int c = 0; c < 3 && inside; ++c)
                inside = xyz(ii, c) > xlo[c] - tol && xyz(ii, c) < xhi[c] + tol;
            if (inside)
                return true;
        }
        return false;
    };

    // The bodies: each node points to another node of its body, the root to itself
    std::unordered_map<int, int> bodyOf;
    auto body = [&bodyOf](int n) -> int {
        bodyOf.insert(std::make_pair(n, n));
        while (bodyOf[n] != n)
        {
            bodyOf[n] = bodyOf[bodyOf[n]];
            n = bodyOf[n];
        }
        return n;
    };
    Element* joinPtr = 0;
    ElementIter& joinIter = theDomain->getElements();
    while ((joinPtr = joinIter()) != 0)
    {
        const ID& nodes = joinPtr->getExternalNodes();
        for (int i = 1; i < nodes.Size(); ++i)
            bodyOf[body(nodes(i))] = body(nodes(0));
    }
    MP_Constraint* mpPtr = 0;
    MP_ConstraintIter& mpIter = theDomain->getMPs();
    while ((mpPtr = mpIter()) != 0)
        bodyOf[body(mpPtr->getNodeConstrained())] = body(mpPtr->getNodeRetained());

    std::unordered_set<int> bodiesOfTheLayer;
    for (int i = 0; i < n_nodes_found; ++i)
        bodiesOfTheLayer.insert(body(DRM_Nodes(i)));
    ElementIter& holdIter = theDomain->getElements();
    while (boxFrameOk && (joinPtr = holdIter()) != 0)
    {
        const ID& nodes = joinPtr->getExternalNodes();
        if (nodes.Size() > 0 && bodiesOfTheLayer.count(body(nodes(0))) == 0 && holds_a_station(nodes))
            bodiesOfTheLayer.insert(body(nodes(0)));
    }

    // In a partitioned model the element that joins a body to the layer may be in another process, and this
    // process cannot know. A load too few spoils the motion of the whole model, a load too many only that of
    // a loose body, so there the body gets its load; the message is the same. The number of processes comes from
    // ladruno_parallelRanks(): this file is compiled once for all programs, without the MPI defines.
    const int n_processes = std::max(1, ladruno_parallelRanks());
    int n_both_sides = 0, n_not_joined = 0, tag_not_joined = 0, n_wrong_dof = 0, tag_wrong_dof = 0;
    int n_fallback_elements = 0;
    double fallback_dmax = 0.0;
    int next_local_pos = n_nodes_found;
    int n_interpolated_secondary = 0;
    int n_fallback_primary = 0;
    Element * element_ptr = 0;
    ElementIter& element_iter = theDomain->getElements();
    while ((element_ptr = element_iter()) != 0)
    {
        int element_tag = element_ptr->getTag();
        // Ladruno #1639: the elements of an MPM host are no part of the box. Their nodes are the grid of one step: the
        // rule of #1647 takes a cell with a station inside as joined to the layer, and loads particles that touch nothing
        const int class_tag = element_ptr->getClassTag();
        if (class_tag == ELE_TAG_LadrunoMPMPoint || class_tag == ELE_TAG_LadrunoMPMSeamTie)
            continue;
        const ID& element_nodelist = element_ptr->getExternalNodes();
        int nnodes = element_nodelist.Size();
        DRMHigherOrderNode* higherOrder = dynamic_cast<DRMHigherOrderNode*>(element_ptr);
        // Ladruno #1647: an element takes part as a whole or not at all
        bool usesFallback = false, only3dof = true;
        for (int nodenum = 0; nodenum < nnodes; ++nodenum)
        {
            std::vector<int> primaryLocal;
            std::vector<double> weights;
            if (!is_matched(element_nodelist(nodenum)) &&
                !(higherOrder != 0 && higherOrder->getDRMInterpolation(nodenum, primaryLocal, weights)))
                usesFallback = true;
            Node* nodePtr = theDomain->getNode(element_nodelist(nodenum));
            only3dof = only3dof && nodePtr != 0 && nodePtr->getNumberDOF() == 3;
        }
        const bool bothSides = has_both_sides(element_nodelist);
        if ((usesFallback || !only3dof) && !bothSides)
            continue;   // no force
        if (bothSides && bodiesOfTheLayer.count(body(element_nodelist(0))) == 0)
        {
            if (n_not_joined++ == 0)
                tag_not_joined = element_tag;
            if (n_processes == 1)
                continue;
        }
        if (!only3dof)
        {
            // CalculateBoundaryForces() reads 3 DOF per node from the matrices, and a node with 4 or 6 DOF
            // refuses a load of size 3
            if (n_wrong_dof++ == 0)
                tag_wrong_dof = element_tag;
            continue;
        }
        if (bothSides)
            ++n_both_sides;
        if (usesFallback)
        {
            ++n_fallback_elements;
            for (int nodenum = 0; nodenum < nnodes; ++nodenum)
                if (!is_matched(element_nodelist(nodenum)))
                    fallback_dmax = std::max(fallback_dmax, nearest_station(element_nodelist(nodenum)).dist);
        }
        int count = 0;
        for (int nodenum = 0; nodenum < nnodes; ++nodenum)
        {
            int node_tag = element_nodelist(nodenum);
            if (DRM_Nodes.getLocation(node_tag) >= 0)
            {
                count++;
                continue;
            }

            std::vector<int> primaryLocal;
            std::vector<double> weights;
            bool isSecondary = (higherOrder != 0) &&
                                higherOrder->getDRMInterpolation(nodenum, primaryLocal, weights);

            if (!isSecondary)
            {
                // PRIMARY node (or an element with no DRMHigherOrderNode support at all, e.g.
                // stdBrick/FourNodeTetrahedron, where every node is primary by definition).
                if (nodetag2station_id.find(node_tag) != nodetag2station_id.end())
                {
                    // Already resolved via the fallback while visiting a different element
                    // sharing this node.
                    count++;
                    continue;
                }
                const int nearestStationId = nearest_station(node_tag).id;   // Ladruno #1647
                int local_pos = next_local_pos++;
                DRM_Nodes[local_pos] = node_tag;
                DRM_Boundary_Flag[local_pos] = internal(nearestStationId);
                nodetag2station_id[node_tag] = nearestStationId;
                nodetag2local_pos[node_tag] = local_pos;
                count++;
                ++n_fallback_primary;
                continue;
            }

            if (interpNodeParents.find(node_tag) != interpNodeParents.end())
            {
                // Already resolved while visiting a different element that shares
                // this node (a conforming mesh always gives the same parents/
                // weights regardless of which element reports them first).
                count++;
                continue;
            }

            // v1: every parent must already be a DIRECTLY-matched real station --
            // no chaining an interpolated node off another interpolated node.
            bool allParentsMatched = true;
            std::vector<std::pair<int, double> > parents;
            for (size_t p = 0; p < primaryLocal.size(); ++p)
            {
                int parentTag = element_nodelist(primaryLocal[p]);
                int parentPos = DRM_Nodes.getLocation(parentTag);
                if (parentPos < 0) { allParentsMatched = false; break; }
                parents.push_back(std::make_pair(parentTag, weights[p]));
            }
            if (!allParentsMatched)
                continue;

            // Ladruno (ADR-88): the boundary/interior classification of an
            // interpolated node is NOT derived by voting between its parents.
            // Empirically (job 145715, BezierTet10 on the real 00_-scale
            // domain), parent disagreement is COMMON, not an edge case: a
            // straight mid-edge node sitting exactly halfway through the
            // 1-element-thick drm_transition layer is, by construction,
            // equidistant between an "internal" ShakerMaker station (the
            // drm_inner/drm_transition face) and an "external" one (the
            // drm_transition/drm_outer face) -- DRMBox's own two nested shell
            // surfaces are exactly one element apart (shakermaker/
            // sl_extensions/DRMBox.py: inner shell at half-extent
            // nelems*h/2, outer shell at (nelems+2)*h/2). Voting can never
            // resolve that tie by construction, so instead: look up the
            // REAL station nearest to this node's own true coordinates (no
            // distance_tolerance requirement -- we are not matching it for
            // u0/u0dotdot, that already comes from the parent interpolation
            // above; we are only borrowing the nearest real station's
            // discrete internal/external tag, the exact same physical basis
            // every directly-matched node already uses).
            Node* interpNodePtr = theDomain->getNode(node_tag);
            const Vector& interpXyz = interpNodePtr->getCrds();
            double nearestDist = std::numeric_limits<double>::infinity();
            int nearestBoundaryFlag = 0;
            for (int ii = 0; ii < xyz.noRows(); ++ii)
            {
                double dx = interpXyz(0) - xyz(ii, 0);
                double dy = interpXyz(1) - xyz(ii, 1);
                double dz = interpXyz(2) - xyz(ii, 2);
                double d = dx * dx + dy * dy + dz * dz;
                if (d < nearestDist) { nearestDist = d; nearestBoundaryFlag = internal(ii); }
            }

            int local_pos = next_local_pos++;
            DRM_Nodes[local_pos] = node_tag;
            DRM_Boundary_Flag[local_pos] = nearestBoundaryFlag;
            nodetag2local_pos[node_tag] = local_pos;
            interpNodeParents[node_tag] = parents;
            count++;
            ++n_interpolated_secondary;
        }
        if (count == nnodes)
            DRM_Elements.insert(element_tag);
    }

    // DRM_F/DRM_D/DRM_A were sized to n_nodes_found (direct station matches
    // only) right above -- grow them to also cover the interpolated nodes
    // just added, if any.
    if (next_local_pos > n_nodes_found)
    {
        DRM_F.resize(3 * next_local_pos);
        DRM_D.resize(3 * next_local_pos);
        DRM_A.resize(3 * next_local_pos);
        if (MPI_local_rank == 0)
        {
            H5DRMout << "ADR-88: resolved " << (next_local_pos - n_nodes_found)
                     << " additional node(s) -- " << n_interpolated_secondary
                     << " SECONDARY via element-provided interpolation (DRMHigherOrderNode), "
                     << n_fallback_primary << " PRIMARY via nearest-station fallback in "
                     << n_fallback_elements << " element(s) across the layer (farthest station at "
                     << fallback_dmax << ") -- " << n_nodes_found
                     << " matched a real H5DRM station directly, "
                     << next_local_pos << " DRM nodes total.\n";
        }
    }

    N_local_elements = DRM_Elements.Size();
    H5DRMout << "Found  " << DRM_Elements.Size() << " elements on DRM boundary. \n";

    // Ladruno #1647: input that gets lost says so
    if (n_both_sides == 0 && n_processes == 1)
        opserr << "WARNING H5DRM pattern " << this->getTag() << ": no element joins the two sides of the DRM layer, so the "
               << "pattern gives NO load (" << n_nodes_found << " of " << NDRM_points << " stations have a node). Check crd_scale, "
               << "T and x0 against the mesh" << endln;
    if (n_wrong_dof > 0)
        opserr << "WARNING H5DRM pattern " << this->getTag() << ": " << n_wrong_dof << " element(s) across the DRM layer have nodes "
               << "with a number of DOF other than 3 and get NO load, e.g. element " << tag_wrong_dof << ". The motion near them "
               << "is wrong on both sides of the layer. Keep such elements inside the box" << endln;
    if (n_not_joined > 0)
    {
        opserr << "WARNING H5DRM pattern " << this->getTag() << ": " << n_not_joined << " element(s) with nodes on both sides of the "
               << "DRM layer, e.g. element " << tag_not_joined << ", share no node and no constraint with the layer";
        if (n_processes == 1)
            opserr << " and get NO load. That is right for a loose body. A body that stands on the soil by contact "
                   << "needs its load: keep it inside the box, or tie it to the soil" << endln;
        else
            opserr << " in this process. They are loaded, because the joint may be in another one; a loose body "
                   << "then moves with the soil" << endln;
    }


    if (DEBUG_WITH_GMSH)
    {
        sprintf(mshfilename, "drmelements.%d.msh", MPI_local_rank);
        fptr = fopen(mshfilename, "w");
        fprintf(fptr, "$MeshFormat\n");
        fprintf(fptr, "2.2 0 8\n");
        fprintf(fptr, "$EndMeshFormat\n");
        fprintf(fptr, "$ElementData\n");
        fprintf(fptr, "    1\n");
        fprintf(fptr, "\"DRM Elements\"\n");
        fprintf(fptr, "1\n");
        fprintf(fptr, "0.0000000000e+00\n");
        fprintf(fptr, "3\n");
        fprintf(fptr, "0\n");
        fprintf(fptr, "1\n");
        fprintf(fptr, "%d\n", DRM_Elements.Size());
        for (int i = 0; i < DRM_Elements.Size(); ++i)
        {
            fprintf(fptr, "%d %d\n", DRM_Elements(i), 1);
        }
        fprintf(fptr, "$EndElementData\n");
        fclose(fptr);

        sprintf(mshfilename, "drmforces.%d.msh", MPI_local_rank);
        fptr = fopen(mshfilename, "w");
        fprintf(fptr, "$MeshFormat\n");
        fprintf(fptr, "2.2 0 8\n");
        fprintf(fptr, "$EndMeshFormat\n");
        fclose(fptr);

        sprintf(mshfilename, "drmdisplacements.%d.msh", MPI_local_rank);
        fptr = fopen(mshfilename, "w");
        fprintf(fptr, "$MeshFormat\n");
        fprintf(fptr, "2.2 0 8\n");
        fprintf(fptr, "$EndMeshFormat\n");
        fclose(fptr);

        sprintf(mshfilename, "drmaccelerations.%d.msh", MPI_local_rank);
        fptr = fopen(mshfilename, "w");
        fprintf(fptr, "$MeshFormat\n");
        fprintf(fptr, "2.2 0 8\n");
        fprintf(fptr, "$EndMeshFormat\n");
        fclose(fptr);
    }


    //===========================================================================
    // Open Displacements and Accelerations arrays for reading
    //===========================================================================
    htri_t found_it = 0;


    found_it = H5Lexists(ih5_fname, "DRM_Data/velocity", H5P_DEFAULT );
    if (found_it)
    {
        H5DRMout << "Opening velocity dataset.\n";


        ih5_vel = open_drm_dataset("DRM_Data/velocity");   // Ladruno WP-187: chunk cache

        if (ih5_vel < 0)
        {
            H5DRMerror << "Could not open \"DRM_Data/velocity\" array!\n ";
            return;
        }

        ih5_vel_ds = H5Dget_space(ih5_vel);

        hsize_t rank_two_array = 2;
        hsize_t one_node_data_dims[2] = {3, H5DRM_PREALLOC_TSTEPS};
        hsize_t one_node_data_maxdims[2] = {3, H5DRM_PREALLOC_TSTEPS};
        ih5_one_node_ms  = H5Screate_simple(rank_two_array, one_node_data_dims, one_node_data_maxdims);       // create dataspace of memory
    }

    found_it = H5Lexists(ih5_fname, "DRM_Data/acceleration", H5P_DEFAULT );
    if (found_it)
    {
        H5DRMout << "Opening acceleration dataset.\n";


        ih5_acc = open_drm_dataset("DRM_Data/acceleration");   // Ladruno WP-187: chunk cache

        if (ih5_acc < 0)
        {
            H5DRMerror << "Could not open \"DRM_Data/acceleration\" array!\n ";
            return;
        }

        ih5_acc_ds = H5Dget_space(ih5_acc);

        hsize_t rank_two_array = 2;
        hsize_t one_node_data_dims[2] = {3, H5DRM_PREALLOC_TSTEPS};
        hsize_t one_node_data_maxdims[2] = {3, H5DRM_PREALLOC_TSTEPS};
        ih5_one_node_ms  = H5Screate_simple(rank_two_array, one_node_data_dims, one_node_data_maxdims);       // create dataspace of memory
    }

    found_it = H5Lexists(ih5_fname, "DRM_Data/displacement", H5P_DEFAULT );
    if (found_it)
    {
        H5DRMout << "Opening displacement dataset.\n";


        ih5_dis = open_drm_dataset("DRM_Data/displacement");   // Ladruno WP-187: chunk cache

        if (ih5_dis < 0)
        {
            H5DRMerror << "Could not open \"DRM_Data/displacement\" array!\n ";
            return;
        }

        ih5_dis_ds = H5Dget_space(ih5_dis);

        hsize_t rank_two_array = 2;
        hsize_t one_node_data_dims[2] = {3, H5DRM_PREALLOC_TSTEPS};
        hsize_t one_node_data_maxdims[2] = {3, H5DRM_PREALLOC_TSTEPS};
        ih5_one_node_ms  = H5Screate_simple(rank_two_array, one_node_data_dims, one_node_data_maxdims);       // create dataspace of memory
    }

    ih5_xfer_plist = H5Pcreate( H5P_DATASET_XFER);


    //===========================================================================
    // Set status to initialized and ready to compute loads
    //===========================================================================
    if (MPI_local_rank == 0)
    {
        H5DRMout << "dt =   " << dt << " \n";
        H5DRMout << "N_timesteps =   " << N_timesteps << " \n";
        H5DRMout << "tstart =   " << tstart << " \n";
        H5DRMout << "tend =   " << tend << " \n";
        H5DRMout << "DRM initialization done!\n";
    }

    flag_initialized = true;
}



H5DRMLoadPattern::~H5DRMLoadPattern()
{
    cleanup();
}

void H5DRMLoadPattern::cleanup()
{
    // Clear mappings
    nodetag2station_id.clear();
    nodetag2local_pos.clear();

    // Close individual HDF5 resources
    // Ladruno WP-187: with -verbose, the time spent reading and interpolating the in-record samples.
    if (opt_verbose_steps && read_calls > 0)
        H5DRMout << "WP-187 read time " << read_seconds << " s over " << read_calls << " steps ("
                 << 1000.0 * read_seconds / read_calls << " ms/step), " << n_block_refills << " block refills, prefetch "
                 << opt_prefetch_steps << ", chunk cache " << opt_chunk_cache_mb << " MB (-1 = auto)" << endln;
    read_seconds = 0.0;
    read_calls = 0;
    HDF5_CLOSE_AND_REPORT(ih5_vel, H5Dclose, "motion dataset");
    HDF5_CLOSE_AND_REPORT(ih5_vel_ds, H5Sclose, "motion dataspace");
    HDF5_CLOSE_AND_REPORT(ih5_dis, H5Dclose, "displacement dataset");
    HDF5_CLOSE_AND_REPORT(ih5_dis_ds, H5Sclose, "displacement dataspace");
    HDF5_CLOSE_AND_REPORT(ih5_acc, H5Dclose, "acceleration dataset");
    HDF5_CLOSE_AND_REPORT(ih5_acc_ds, H5Sclose, "acceleration dataspace");
    HDF5_CLOSE_AND_REPORT(ih5_one_node_ms, H5Sclose, "one node memspace");

    // Get the number of open objects associated with the file
    ssize_t num_open_objs = H5Fget_obj_count(ih5_fname, H5F_OBJ_ALL);
    if (num_open_objs < 0) {
        printf("H5DRMLoadPattern::cleanup - Error retrieving open HDF5 objects.\n");
        return;
    }

    // If there are open objects, retrieve their IDs and close them
    if (num_open_objs > 0) {
        // Allocate memory to store object IDs
        hid_t *obj_ids = (hid_t *)malloc(num_open_objs * sizeof(hid_t));
        if (!obj_ids) {
            printf("H5DRMLoadPattern::cleanup - Memory allocation error.\n");
            return;
        }

        // Get the object IDs
        ssize_t num_retrieved = H5Fget_obj_ids(ih5_fname, H5F_OBJ_ALL, num_open_objs, obj_ids);
        if (num_retrieved < 0) {
            printf("H5DRMLoadPattern::cleanup - Error retrieving object IDs.\n");
            free(obj_ids);
            return;
        }

        // Close each retrieved object ID
        for (ssize_t i = 0; i < num_retrieved; i++) {
            H5Oclose(obj_ids[i]);
        }

        // Free allocated memory
        free(obj_ids);
    }

    // Close the HDF5 file itself
    HDF5_CLOSE_AND_REPORT(ih5_fname, H5Fclose, "H5 file: \"" + dataset_fname + "\"");

    // Ladruno WP-187: drop the block cache with the file handles.
    rows_collected = false;
    rank_rows.clear();
    datapos2blkrow.clear();
    row_runs.clear();
    std::vector<double>().swap(blk_dis);
    std::vector<double>().swap(blk_acc);
    blk_t0 = -1;
    blk_len = 0;

    flag_initialized = false;
}

void
H5DRMLoadPattern::setDomain(Domain * theDomain)
{
    this->LoadPattern::setDomain(theDomain);
}


void
H5DRMLoadPattern::applyLoad(double time)
{
    if (!flag_initialized)
    {
        do_intitialization();
    }

    //If we don't have elements, no point in doing anything :/
    if (N_local_elements <= 0)
    {
        return;
    }
    else
    {
        Domain *theDomain = this->getDomain();

        bool computedLoads = CalculateBoundaryForces(time);

        if (theDomain == 0 || DRM_Elements.Size() == 0 || !computedLoads)
        {
            opserr << "H5DRMLoadPattern::applyLoad -- Error! Failed to compute DRM loads at time = " << time << endln;
            return;
        }

        Node *theNode = 0;
        static Vector load(3);
        load.Zero();

        FILE* fptr_forces = 0;
        FILE* fptr_displ = 0;
        FILE* fptr_accel = 0;


        if (DEBUG_WITH_GMSH)
        {
            static int step = 0;
            char mshfilename[100];

            // drmforces
            sprintf(mshfilename, "drmforces.%d.msh", MPI_local_rank);
            fptr_forces = fopen(mshfilename, "a");
            // drmdisplacements
            sprintf(mshfilename, "drmdisplacements.%d.msh", MPI_local_rank);
            fptr_displ = fopen(mshfilename, "a");
            // drmaccelerations
            sprintf(mshfilename, "drmaccelerations.%d.msh", MPI_local_rank);
            fptr_accel = fopen(mshfilename, "a");

            fprintf(fptr_forces, "$NodeData\n");
            fprintf(fptr_forces, "    1\n");
            fprintf(fptr_forces, "\"DRM Forces\"\n");
            fprintf(fptr_forces, "1\n");
            fprintf(fptr_forces, "%f\n", time);
            fprintf(fptr_forces, "3\n");
            fprintf(fptr_forces, "%d\n", step);
            fprintf(fptr_forces, "3\n");
            fprintf(fptr_forces, "%d\n", DRM_Nodes.Size());

            fprintf(fptr_displ, "$NodeData\n");
            fprintf(fptr_displ, "    1\n");
            fprintf(fptr_displ, "\"DRM Displacements\"\n");
            fprintf(fptr_displ, "1\n");
            fprintf(fptr_displ, "%f\n", time);
            fprintf(fptr_displ, "3\n");
            fprintf(fptr_displ, "%d\n", step);
            fprintf(fptr_displ, "3\n");
            fprintf(fptr_displ, "%d\n", DRM_Nodes.Size());

            fprintf(fptr_accel, "$NodeData\n");
            fprintf(fptr_accel, "    1\n");
            fprintf(fptr_accel, "\"DRM Acceleration\"\n");
            fprintf(fptr_accel, "1\n");
            fprintf(fptr_accel, "%f\n", time);
            fprintf(fptr_accel, "3\n");
            fprintf(fptr_accel, "%d\n", step);
            fprintf(fptr_accel, "3\n");
            fprintf(fptr_accel, "%d\n", DRM_Nodes.Size());


            ++step;
        }

        //Apply DRM forces to nodes
        for (int i = 0; i < DRM_Nodes.Size(); i++)
        {
            int nodeTag = DRM_Nodes[i] ;
            int local_pos = nodetag2local_pos[nodeTag];
            theNode = theDomain->getNode( nodeTag );
            if ( theNode == 0 )
                continue;

            // cFactor was plumbed through the constructor but never applied here.
            load(0) = cFactor * DRM_F(3 * local_pos + 0);
            load(1) = cFactor * DRM_F(3 * local_pos + 1);
            load(2) = cFactor * DRM_F(3 * local_pos + 2);


            if (DEBUG_WITH_GMSH)
            {
                fprintf(fptr_forces, "%d %f %f %f\n", nodeTag, load(0), load(1), load(2));
                fprintf(fptr_displ, "%d %f %f %f\n", nodeTag, DRM_D(3 * local_pos + 0), DRM_D(3 * local_pos + 1), DRM_D(3 * local_pos + 2));
                fprintf(fptr_accel, "%d %f %f %f\n", nodeTag, DRM_A(3 * local_pos + 0), DRM_A(3 * local_pos + 1), DRM_A(3 * local_pos + 2));
            }
            //Add to current nodal unbalanced load
            theNode->addUnbalancedLoad(load);
        }


        if (DEBUG_WITH_GMSH)
        {
            fprintf(fptr_forces, "$EndNodeData\n");
            fclose(fptr_forces);
            fprintf(fptr_displ, "$EndNodeData\n");
            fclose(fptr_displ);
            fprintf(fptr_accel, "$EndNodeData\n");
            fclose(fptr_accel);
        }
    }
}


bool H5DRMLoadPattern::ComputeDRMMotions(double next_integration_time)
{
    bool have_displacement = ih5_dis > 0;
    bool have_acceleration = ih5_acc > 0;

    if (!have_displacement)
    {
        opserr << "Error - H5DRM file " << dataset_fname.c_str() << " does not have a displacements dataset. FAILING" << endln;
        return false;
    }

    if (!have_acceleration)
    {
        opserr << "Error - H5DRM file " << dataset_fname.c_str() << " does not have an acceleration dataset. FAILING" << endln;
        return false;
    }

    if (have_displacement && have_acceleration)
    {
        if (!drm_direct_read(next_integration_time))
            return false;
        // Ladruno (ADR-88): fill in the nodes resolved via element-provided
        // interpolation (BezierTet10 mid-edge nodes, etc.) from the direct-
        // match nodes drm_direct_read just computed above.
        resolveInterpolatedNodeMotions();
        return true;
    }

    return false;
}

void H5DRMLoadPattern::resolveInterpolatedNodeMotions()
{
    // Ladruno (ADR-88): for nodes resolved via element-provided interpolation
    // (see do_intitialization) instead of a direct H5DRM station match,
    // reconstruct DRM_D/DRM_A as the SAME linear combination of the parents'
    // already-computed values. This commutes exactly with the time
    // interpolation drm_direct_read already performed (both operations are
    // linear in the raw station data), so this is the same number that would
    // result from interpolating the raw station data first and then in time --
    // not a second approximation stacked on top of the first -- just computed
    // in the cheaper order (no extra HDF5 reads).
    for (std::map<int, std::vector<std::pair<int, double> > >::const_iterator it = interpNodeParents.begin();
         it != interpNodeParents.end(); ++it)
    {
        int nodeTag = it->first;
        int local_pos = nodetag2local_pos[nodeTag];
        double d[3] = {0., 0., 0.};
        double a[3] = {0., 0., 0.};
        for (size_t p = 0; p < it->second.size(); ++p)
        {
            int parentTag = it->second[p].first;
            double w = it->second[p].second;
            int parentPos = nodetag2local_pos[parentTag];
            for (int k = 0; k < 3; ++k)
            {
                d[k] += w * DRM_D(3 * parentPos + k);
                a[k] += w * DRM_A(3 * parentPos + k);
            }
        }
        for (int k = 0; k < 3; ++k)
        {
            DRM_D(3 * local_pos + k) = d[k];
            DRM_A(3 * local_pos + k) = a[k];
        }
    }
}

bool H5DRMLoadPattern::drm_direct_read(double t)
{

    if (DRM_Nodes.Size() == 0)
    {
        H5DRMstep << " This process has no DRM nodes. Nothing to be done by H5DRM" << endln;
        return false;
    }

    DRM_D.Zero();
    DRM_A.Zero();

    if (t < tstart)
    {
        H5DRMstep << "t = " << t << " tstart = " << tstart << " DRM Not computing forces (t < tstart)"  << endln;
        return true;
    }

    // Ladruno (DRM study): hold-final-displacement past end-of-record (jaabell
    // 99b7c2c11). Past tend the index arithmetic ran off the array (errorflag3/4
    // < 0 -> "Failed to read" -> exit(-1)). Instead, read the FINAL displacement
    // timestep for every DRM node and hold it constant with zero acceleration, so
    // the analysis can continue indefinitely after the DRM record ends without
    // losing the static DRM boundary traction. Reuses the persistent member
    // ih5_dis_ds (acquired once in do_intitialization, closed in cleanup) so the
    // memory-leak fix is preserved (no per-call H5Dget_space / double-close).
    if (t >= tend)
    {
        if (MPI_local_rank == 0)
        {
            H5DRMstep << "t = " << t << " >= tend = " << tend
                     << " -- holding final displacement, zero acceleration." << endln;
        }

        const int i_final = N_timesteps - 1;
        hsize_t stride[2] = {1, 1};
        hsize_t count[2]  = {3, 1};
        hsize_t block[2]  = {1, 1};
        hsize_t rank_one_array = 1;
        hsize_t one_node_data_dims[1]    = {3};
        hsize_t one_node_data_maxdims[1] = {3};

        for (int n = 0; n < DRM_Nodes.Size(); ++n)
        {
            int nodeTag    = DRM_Nodes(n);
            // Ladruno (ADR-88): nodes resolved via element-provided interpolation
            // have no real station of their own -- nodetag2station_id has no entry
            // for them. resolveInterpolatedNodeMotions() (called right after this
            // function returns, from ComputeDRMMotions) fills them in from their
            // parents' values instead, so skip them here rather than reading an
            // arbitrary station_id2data_pos[0] default.
            if (interpNodeParents.find(nodeTag) != interpNodeParents.end())
                continue;
            int station_id = nodetag2station_id[nodeTag];
            int data_pos   = station_id2data_pos[station_id];
            int local_pos  = nodetag2local_pos[nodeTag];

            double d_final[3] = {0., 0., 0.};
            hsize_t start[2] = {(hsize_t) data_pos, (hsize_t) i_final};

            hid_t memspace = H5Screate_simple(rank_one_array,
                                              one_node_data_dims,
                                              one_node_data_maxdims);
            hsize_t mem_start[1]  = {0};
            hsize_t mem_stride[1] = {1};
            hsize_t mem_count[1]  = {3};
            hsize_t mem_block[1]  = {1};
            H5Sselect_hyperslab(memspace, H5S_SELECT_SET,
                                mem_start, mem_stride, mem_count, mem_block);
            H5Sselect_hyperslab(ih5_dis_ds, H5S_SELECT_SET,
                                start, stride, count, block);
            H5Dread(ih5_dis, H5T_NATIVE_DOUBLE,
                    memspace, ih5_dis_ds, ih5_xfer_plist, d_final);
            H5Sclose(memspace);

            DRM_D(3 * local_pos + 0) = d_final[0];
            DRM_D(3 * local_pos + 1) = d_final[1];
            // Ladruno WP-186: same z-down -> model sign flip as the in-record
            // read below; without it the held vertical jumps sign at tend.
            DRM_D(3 * local_pos + 2) = -d_final[2];
            // DRM_A components remain zero (already zeroed above)
        }
        return true;
    }

    int i1 = (int) floor( (t - tstart) / dt);
    int i2 = (int) floor( (t - tstart) / dt) + 1;
    double t1 = i1 * dt + tstart;
    double t2 = i2 * dt + tstart;
    // Ladruno (DRM study): clamp the near-end interpolation stencil so i2 never
    // overruns the last sample (jaabell 9be15c3d0, shadow-var fix from 99b7c2c11).
    if (i2 >= N_timesteps - 2) {
        i2 = N_timesteps - 2;
        i1 = i2 - 1;
        t1 = i1 * dt + tstart;
        t2 = i2 * dt + tstart;
    }
    double dtau = (t - t1) / (t2 - t1);

    if (MPI_local_rank == 0)
    {
        H5DRMstep << "t = " << t << " dt = " << dt << " i1 = " << i1 << " i2 = " << i2 << " t1 = " << t1 << " t2 = " << t2 << " dtau = " << dtau << endln;
    }

    double umax = -std::numeric_limits<double>::infinity();
    double amax = -std::numeric_limits<double>::infinity();
    double umin =  std::numeric_limits<double>::infinity();
    double amin =  std::numeric_limits<double>::infinity();

    const std::chrono::steady_clock::time_point t_read0 = std::chrono::steady_clock::now();   // Ladruno WP-187: read timer
    // Ladruno WP-187: make sure the block holds steps i1 and i2 (refills on a block
    // boundary; false = prefetch off or the block could not be read).
    const bool use_block = ensure_block(i1, i2);

    for (int n = 0; n < DRM_Nodes.Size(); ++n)
    {
        int nodeTag = DRM_Nodes(n);
        // Ladruno (ADR-88): skip nodes resolved via interpolation -- they have no
        // real station, resolveInterpolatedNodeMotions() (called after this
        // function returns) fills them in from their parents' values instead.
        if (interpNodeParents.find(nodeTag) != interpNodeParents.end())
            continue;
        int station_id = nodetag2station_id[nodeTag];
        int data_pos = station_id2data_pos[station_id];
        int local_pos = nodetag2local_pos[nodeTag];

        double d1[3], d2[3];
        double a1[3], a2[3];

        d1[0] = d1[1] = d1[2] = 0.;
        d2[0] = d2[1] = d2[2] = 0.;
        a1[0] = a1[1] = a1[2] = 0.;
        a2[0] = a2[1] = a2[2] = 0.;

        hsize_t start[2]  = {(hsize_t) data_pos , (hsize_t) i1};
        hsize_t stride[2] = {1                  , 1};
        hsize_t count[2]  = {3                  , 1};
        hsize_t block[2]  = {1                  , 1};

        // Ladruno WP-187: serve the two time samples from the rank's in-memory block
        // (same file bytes, read once per block instead of 4 hyperslab reads per node
        // and step); the per-node read below stays as the fallback (-prefetch 0).
        herr_t errorflag1 = 0, errorflag2 = 0, errorflag3 = 0, errorflag4 = 0;
        hsize_t mem_start[1] = {0};
        const bool served = use_block &&
                            block_value(ih5_dis, data_pos, i1, d1) &&
                            block_value(ih5_acc, data_pos, i1, a1) &&
                            block_value(ih5_dis, data_pos, i2, d2) &&
                            block_value(ih5_acc, data_pos, i2, a2);
        if (served)
        {
            start[1] = (hsize_t) i2;
        }
        else
        {
            //Selection in dataspace
            H5Sselect_hyperslab(
                ih5_dis_ds,
                H5S_SELECT_SET, start, stride, count, block );
            H5Sselect_hyperslab(
                ih5_acc_ds,
                H5S_SELECT_SET, start, stride, count, block );


            //Selection in memspace
            hsize_t rank_one_array = 1;
            hsize_t one_node_data_dims[1] = {3};
            hsize_t one_node_data_maxdims[1] = {3};
            hid_t memspace  = H5Screate_simple(rank_one_array, one_node_data_dims, one_node_data_maxdims);       // create dataspace of memory


            hsize_t mem_stride[1] = {1};
            hsize_t mem_count[1] = {3};
            hsize_t mem_block[1] = {1};
            H5Sselect_hyperslab(
                memspace,
                H5S_SELECT_SET, mem_start, mem_stride, mem_count, mem_block );

            //Read data
            errorflag1 = H5Dread( ih5_dis, H5T_NATIVE_DOUBLE, memspace,
                                         ih5_dis_ds, ih5_xfer_plist,  d1 );
            errorflag2 = H5Dread(ih5_acc, H5T_NATIVE_DOUBLE, memspace,
                                        ih5_acc_ds, ih5_xfer_plist,  a1 );
            start[1] = (hsize_t) i2;
            H5Sselect_hyperslab(
                ih5_dis_ds,
                H5S_SELECT_SET, start, stride, count, block );
            H5Sselect_hyperslab(
                ih5_acc_ds,
                H5S_SELECT_SET, start, stride, count, block );


            errorflag3 = H5Dread( ih5_dis, H5T_NATIVE_DOUBLE, memspace,
                                         ih5_dis_ds, ih5_xfer_plist,  d2 );
            errorflag4 = H5Dread(ih5_acc, H5T_NATIVE_DOUBLE, memspace,
                                        ih5_acc_ds, ih5_xfer_plist,  a2 );
            H5Sclose(memspace);
        }

        bool nanfound = false;
        for (int i = 0; i < 3; ++i)
        {
            if ( isnan(d1[i])  ||
                    isnan(a1[i])  ||
                    isnan(d2[i])  ||
                    isnan(a2[i]) )
            {
                nanfound = true;
            }
            umax = d1[i] > umax ? d1[i] : umax;
            umax = d2[i] > umax ? d2[i] : umax;
            amax = a1[i] > amax ? a1[i] : amax;
            amax = a2[i] > amax ? a2[i] : amax;
            umin = d1[i] < umin ? d1[i] : umin;
            umin = d2[i] < umin ? d2[i] : umin;
            amin = a1[i] < amin ? a1[i] : amin;
            amin = a2[i] < amin ? a2[i] : amin;
        }


        if (errorflag1 < 0 || errorflag2 < 0 || errorflag3 < 0 || errorflag4 < 0 || nanfound)
        {
            H5DRMerror << "H5DRMLoadPattern::drm_direct_read - Failed to read displacement or acceleration array!!\n" <<
                       " n = " << n << endln <<
                       " nodeTag = " << nodeTag << endln <<
                       " station_id = " << station_id << endln <<
                       " i1 = " << i1 << endln <<
                       " data_pos = " << data_pos << endln <<
                       " local_pos = " << local_pos << endln <<
                       " Nt = " << 1 << endln <<
                       " last_integration_time = " << last_integration_time << endln <<
                       " start   = [" << start[0] << ", " << start[1] << "]" << endln <<
                       " mem_start  = [" << mem_start[0] << "]" << endln <<
                       " stride  = [" << stride[0] << ", " << stride[1] << "]" << endln <<
                       " count   = [" << count[0] << ", " << count[1] << "]" << endln <<
                       " block   = [" << block[0] << ", " << block[1] << "]" << endln <<
                       " errorflag1 = [" << errorflag1 << ", " << block[1] << "]" << endln <<
                       " errorflag2 = [" << errorflag2 << ", " << block[1] << "]" << endln <<
                       " errorflag3 = [" << errorflag3 << ", " << block[1] << "]" << endln <<
                       " errorflag4 = [" << errorflag4 << ", " << block[1] << "]" << endln <<
                       " nanfound   = [" << nanfound << ", " << block[1] << "]" << endln ;

            exit(-1);
        }

        // Ladruno WP-186: vertical sign flip restored (as upstream OpenSees master;
        // PR #296 had commented it out). Convention: the file is in ShakerMaker's
        // frame, rows (E, N, vertical) with the vertical positive DOWN (z = depth).
        // T and x0 act on the station COORDINATES only; the motion rows enter the
        // model DOFs as u_X = +d0, u_Y = +d1, u_Z = -d2. So with the usual
        // T = (0 1 0)(1 0 0)(0 0 -1) (depth -> -Z) the model is z-up and a
        // z-down file enters with the right vertical sign. A model built in the
        // z-down frame itself (identity T), or a file whose row 2 is positive UP
        // (ShakerMaker 1.1 / the Paper 1 Legacy set), needs row 2 negated in the
        // file. Sign test: tests/test_h5drm_vertical_sign.py.
        d1[2] = -d1[2];
        d2[2] = -d2[2];
        a1[2] = -a1[2];
        a2[2] = -a2[2];


        DRM_D(3 * local_pos + 0) = d1[0] * (1 - dtau) + d2[0] * (dtau);
        DRM_D(3 * local_pos + 1) = d1[1] * (1 - dtau) + d2[1] * (dtau);
        DRM_D(3 * local_pos + 2) = d1[2] * (1 - dtau) + d2[2] * (dtau);

        DRM_A(3 * local_pos + 0) = a1[0] * (1 - dtau) + a2[0] * (dtau);
        DRM_A(3 * local_pos + 1) = a1[1] * (1 - dtau) + a2[1] * (dtau);
        DRM_A(3 * local_pos + 2) = a1[2] * (1 - dtau) + a2[2] * (dtau);
    }


    read_seconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - t_read0).count();   // Ladruno WP-187
    ++read_calls;
    H5DRMstep << "t = " << t << " u = (" << umin << ", " << umax << ") a = (" << amin << ", " << amax << ")" << endln;

    return true;
}


bool H5DRMLoadPattern::drm_differentiate_displacements(double t)
{

    if (DRM_Nodes.Size() == 0)
        return false;

    DRM_D.Zero();
    DRM_A.Zero();

    if (t < tstart || t > tend)
    {
        return true;
    }

    int i1 = (int) floor( (t - tstart) / dt);
    int i2 = (int) floor( (t - tstart) / dt) + 1;
    double t1 = i1 * dt + tstart;
    double t2 = i2 * dt + tstart;

    double dtau = (t - t1) / (t2 - t1);

    hsize_t i_first = i1 - 1;
    hsize_t i_last  = i1 + 2;

    i_first = i_first < 0 ? 0 : i_first;
    i_first = i_first > (hsize_t) N_timesteps - 1 ? N_timesteps - 1 : i_first;

    i_last = i_last < 0 ? 0 : i_last;
    i_last = i_last > (hsize_t) N_timesteps - 1 ? N_timesteps - 1 : i_last;

    hsize_t i_len = (i_last - i_first) + 1;
    H5DRMstep << "t = " << t
             << " dt = " << dt
             << " i1 = " << i1
             << " i2 = " << i2
             << " i_first = " << i_first
             << " i_last = " << i_last
             << " i_len = " << i_len
             << " t1 = " << t1
             << " t2 = " << t2
             << " dtau = " << dtau << endln;

    double umax = -std::numeric_limits<double>::infinity();
    double amax = -std::numeric_limits<double>::infinity();
    double umin =  std::numeric_limits<double>::infinity();
    double amin =  std::numeric_limits<double>::infinity();
    double dt2 = dt * dt;



    for (int n = 0; n < DRM_Nodes.Size(); ++n)
    {
        int nodeTag = DRM_Nodes(n);
        // Ladruno (ADR-88): see the identical guard in drm_direct_read -- this
        // path is currently unreachable from ComputeDRMMotions (which requires
        // both displacement AND acceleration datasets and always takes
        // drm_direct_read instead), but kept consistent in case that changes.
        if (interpNodeParents.find(nodeTag) != interpNodeParents.end())
            continue;
        int station_id = nodetag2station_id[nodeTag];
        int data_pos = station_id2data_pos[station_id];
        int local_pos = nodetag2local_pos[nodeTag];

        double d0[3][4];
        double d1[3], d2[3];
        double a1[3], a2[3];

        d0[0][0] = d0[1][0] = d0[2][0] = 0.;
        d0[0][1] = d0[1][1] = d0[2][1] = 0.;
        d0[0][2] = d0[1][2] = d0[2][2] = 0.;
        d0[0][3] = d0[1][3] = d0[2][3] = 0.;
        d1[0] = d1[1] = d1[2] = 0.;
        d2[0] = d2[1] = d2[2] = 0.;
        a1[0] = a1[1] = a1[2] = 0.;
        a2[0] = a2[1] = a2[2] = 0.;

        hsize_t start[2]  = {(hsize_t) data_pos , (hsize_t) i_first};
        hsize_t stride[2] = {1                  , 1};
        hsize_t count[2]  = {3                  , i_len};
        hsize_t block[2]  = {1                  , 1};

        //Selection in dataspace
        H5Sselect_hyperslab(
            ih5_dis_ds,
            H5S_SELECT_SET, start, stride, count, block );

        //Selection in memspace
        hsize_t rank_two_array = 2;
        hsize_t one_node_data_dims[2] = {3, i_len};
        hsize_t one_node_data_maxdims[2] = {3, i_len};
        hid_t memspace  = H5Screate_simple(rank_two_array, one_node_data_dims, one_node_data_maxdims);       // create dataspace of memory


        hsize_t mem_start[2] = {0, 0};
        hsize_t mem_stride[2] = {1, 1};
        hsize_t mem_count[2] = {3, i_len};
        hsize_t mem_block[2] = {1, 1};
        H5Sselect_hyperslab(
            memspace,
            H5S_SELECT_SET, mem_start, mem_stride, mem_count, mem_block );

        //Read data
        herr_t errorflag1 = 0;
        if (i1 > 2)
        {
            errorflag1 = H5Dread( ih5_dis, H5T_NATIVE_DOUBLE, memspace,
                                  ih5_dis_ds, ih5_xfer_plist,  d0 );
        }


        for (int dof = 0; dof < 3; ++dof)
        {
            d1[dof] = d0[dof][1];
            d2[dof] = d0[dof][2];
            a1[dof] = (d0[dof][0] - 2 * d0[dof][1] + d0[dof][2]) / dt2;
            a2[dof] = (d0[dof][1] - 2 * d0[dof][2] + d0[dof][3]) / dt2;
        }


        H5Sclose(memspace);

        bool nanfound = false;
        for (int i = 0; i < 3; ++i)
        {

            if ( isnan(d1[i])  ||
                    isnan(a1[i])  ||
                    isnan(d2[i])  ||
                    isnan(a2[i]) )
            {
                nanfound = true;
            }
            umax = d1[i] > umax ? d1[i] : umax;
            umax = d2[i] > umax ? d2[i] : umax;
            amax = a1[i] > amax ? a1[i] : amax;
            amax = a2[i] > amax ? a2[i] : amax;
            umin = d1[i] < umin ? d1[i] : umin;
            umin = d2[i] < umin ? d2[i] : umin;
            amin = a1[i] < amin ? a1[i] : amin;
            amin = a2[i] < amin ? a2[i] : amin;
        }


        if (errorflag1 < 0 ||
                // errorflag2 < 0 || errorflag3 < 0 || errorflag4 < 0 ||
                nanfound)
        {
            H5DRMerror << "Failed to read displacement or acceleration array!!\n" <<
                       " n = " << n << endln <<
                       " nodeTag = " << nodeTag << endln <<
                       " station_id = " << station_id << endln <<
                       " i1 = " << i1 << endln <<
                       " data_pos = " << data_pos << endln <<
                       " local_pos = " << local_pos << endln <<
                       " Nt = " << 1 << endln <<
                       " last_integration_time = " << last_integration_time << endln <<
                       " start   = [" << start[0] << ", " << start[1] << "]" << endln <<
                       " mem_start  = [" << mem_start[0] << ", " << mem_start[1] << "]" << endln <<
                       " stride  = [" << stride[0] << ", " << stride[1] << "]" << endln <<
                       " count   = [" << count[0] << ", " << count[1] << "]" << endln <<
                       " block   = [" << block[0] << ", " << block[1] << "]" << endln;
            exit(-1);
        }

        // Ladruno WP-186: vertical sign flip restored (as upstream OpenSees master;
        // PR #296 had commented it out). Convention: the file is in ShakerMaker's
        // frame, rows (E, N, vertical) with the vertical positive DOWN (z = depth).
        // T and x0 act on the station COORDINATES only; the motion rows enter the
        // model DOFs as u_X = +d0, u_Y = +d1, u_Z = -d2. So with the usual
        // T = (0 1 0)(1 0 0)(0 0 -1) (depth -> -Z) the model is z-up and a
        // z-down file enters with the right vertical sign. A model built in the
        // z-down frame itself (identity T), or a file whose row 2 is positive UP
        // (ShakerMaker 1.1 / the Paper 1 Legacy set), needs row 2 negated in the
        // file. Sign test: tests/test_h5drm_vertical_sign.py.
        d1[2] = -d1[2];
        d2[2] = -d2[2];
        a1[2] = -a1[2];
        a2[2] = -a2[2];


        DRM_D(3 * local_pos + 0) = d1[0] * (1 - dtau) + d2[0] * (dtau);
        DRM_D(3 * local_pos + 1) = d1[1] * (1 - dtau) + d2[1] * (dtau);
        DRM_D(3 * local_pos + 2) = d1[2] * (1 - dtau) + d2[2] * (dtau);

        DRM_A(3 * local_pos + 0) = a1[0] * (1 - dtau) + a2[0] * (dtau);
        DRM_A(3 * local_pos + 1) = a1[1] * (1 - dtau) + a2[1] * (dtau);
        DRM_A(3 * local_pos + 2) = a1[2] * (1 - dtau) + a2[2] * (dtau);
    }

    H5DRMstep << "t = " << t << " u = (" << umin << ", " << umax << ") a = (" << amin << ", " << amax << ")" << endln;

    return true;
}

bool H5DRMLoadPattern::drm_integrate_velocity(double next_integration_time)
{
    // TODO: the idea here is that it should be enough to just store
    // DRM velocities then integrate to get displacement and differentiate
    // to get accelerations.
    exit(-1);
    return false;
}

bool H5DRMLoadPattern::CalculateBoundaryForces(double currentTime)
{
    if (MPI_local_rank == 0)
    {
        H5DRMstep << "CalculateBoundaryForces @ t = " << currentTime << "\n";
    }

    constexpr int NDF = 3;
    constexpr int MaxNodes = 8;
    
    static Vector Peff_b(MaxNodes * NDF); 
    static Vector Peff_e(MaxNodes * NDF); 
    
    static Vector u_b(MaxNodes * NDF); 
    static Vector a_b(MaxNodes * NDF); 
    static Vector u_e(MaxNodes * NDF); 
    static Vector a_e(MaxNodes * NDF); 

    static Matrix M_be(MaxNodes * NDF, MaxNodes * NDF); 
    static Matrix K_be(MaxNodes * NDF, MaxNodes * NDF); 

    static ID BoundaryNodes(MaxNodes); 
    BoundaryNodes.Zero();
    
    static ID ExteriorNodes(MaxNodes); 
    ExteriorNodes.Zero();

    DRM_F.Zero();

    if (currentTime < tstart || currentTime > tend)
    {
        // Assume that DRM forces are null outside of the defined range...
        // If there are residual displacements, this will produce a 
        // sudden return to zero response at the end of analysis
        // better not to exceed the end of the analysis
        return true;
    }

    if (N_local_elements > 0)
    {
        if (!ComputeDRMMotions(currentTime))
        {
            return false;
        }

        Domain* theDomain = this->getDomain();
        Element* theElement = theDomain->getElement(DRM_Elements[0]);
        int numElementNodes = 8;

        for (int elemIndex = 0; elemIndex < DRM_Elements.Size(); ++elemIndex)
        {
            int elementTag = DRM_Elements[elemIndex];
            theElement = theDomain->getElement(elementTag);
            const ID& elementNodeIDs = theElement->getExternalNodes();
            numElementNodes = elementNodeIDs.Size();

            // Ladruno (ADR-88): BoundaryNodes/ExteriorNodes used to be resized ONCE
            // to the fixed MaxNodes=8 outside this loop, then written via
            // BoundaryNodes(boundaryCount++)/ExteriorNodes(exteriorCount++) with no
            // bounds check -- silent out-of-bounds write for any element with more
            // than 8 nodes on one side (BezierTet10=10, LadrunoBrick20/Twenty_Node_
            // Brick=20). ID::resize() reallocates safely when growing (ID.cpp:394-
            // 422), so resizing per-element to the element's own node count, every
            // iteration, is correct and matches how M_be/K_be/Peff_b/etc. below are
            // already resized per-element in this same loop.
            BoundaryNodes.resize(numElementNodes);
            BoundaryNodes.Zero();
            ExteriorNodes.resize(numElementNodes);
            ExteriorNodes.Zero();

            // Identify boundary and exterior nodes
            int boundaryCount = 0, exteriorCount = 0;
            for (int nodeIndex = 0; nodeIndex < numElementNodes; ++nodeIndex)
            {
                int nodeTag = elementNodeIDs(nodeIndex);
                int localPosition = nodetag2local_pos[nodeTag];

                if (DRM_Boundary_Flag[localPosition])
                {
                    BoundaryNodes(boundaryCount++) = nodeIndex;
                }
                else
                {
                    ExteriorNodes(exteriorCount++) = nodeIndex;
                }
            }

            // Compute DRM forces if there are identified nonzero b and e nodes
            if (boundaryCount != 0 && exteriorCount != 0)
            {
                // Get K_be and M_be matrices
                M_be.resize(NDF*boundaryCount, NDF*exteriorCount);
                M_be.Zero();
                K_be.resize(NDF*boundaryCount, NDF*exteriorCount);
                K_be.Zero();

                const Matrix& M_ele = theElement->getMass();
                const Matrix& K_ele = theElement->getTangentStiff();

                for (int i = 0; i < boundaryCount; ++i)
                {
                    int b = BoundaryNodes(i);
                    for (int j = 0; j < exteriorCount; ++j)
                    {
                        int e = ExteriorNodes(j);
                        for (int ci = 0; ci < NDF; ++ci)
                        {
                            for (int cj = 0; cj < NDF; ++cj)
                            {
                                M_be(NDF*i+ci,NDF*j+cj) = M_ele(NDF*b+ci,NDF*e+cj);
                                K_be(NDF*i+ci,NDF*j+cj) = K_ele(NDF*b+ci,NDF*e+cj);
                            }
                        }
                    }
                }

                // Get the nodal displacements and accelerations at b and e nodes
                u_b.resize(NDF*boundaryCount);
                u_b.Zero();
                a_b.resize(NDF*boundaryCount);
                a_b.Zero();
                u_e.resize(NDF*exteriorCount);
                u_e.Zero();
                a_e.resize(NDF*exteriorCount);
                a_e.Zero();

                for (int i = 0; i < boundaryCount; ++i)
                {
                    int b = BoundaryNodes(i);
                    int nodeTag = elementNodeIDs(b);
                    int localPosition = nodetag2local_pos[nodeTag];
                    for (int ci = 0; ci < 3; ++ci)
                    {
                        u_b(3 * i + ci) = DRM_D[3 * localPosition + ci];
                        a_b(3 * i + ci) = DRM_A[3 * localPosition + ci];
                    }
                }

                for (int j = 0; j < exteriorCount; ++j)
                {
                    int e = ExteriorNodes(j);
                    int nodeTag = elementNodeIDs(e);
                    int localPosition = nodetag2local_pos[nodeTag];
                    for (int cj = 0; cj < 3; ++cj)
                    {
                        u_e(3 * j + cj) = DRM_D[3 * localPosition + cj];
                        a_e(3 * j + cj) = DRM_A[3 * localPosition + cj];
                    }
                }

                // Peff_b = -Mbe ae - Kbe ue
                Peff_b.resize(NDF*boundaryCount);
                Peff_b.addMatrixVector(0, M_be, a_e, -1.0);
                Peff_b.addMatrixVector(1, K_be, u_e, -1.0);

                // Peff_e = Meb ab + Keb ub
                Peff_e.resize(NDF*exteriorCount);
                Peff_e.addMatrixTransposeVector(0, M_be, a_b, 1.0);
                Peff_e.addMatrixTransposeVector(1, K_be, u_b, 1.0);

                // Now add the DRM forces for this element to the global DRM forces
                for (int i = 0; i < boundaryCount; ++i)
                {
                    int b = BoundaryNodes(i);
                    int nodeTag = elementNodeIDs(b);
                    int localPosition = nodetag2local_pos[nodeTag];
                    for (int ci = 0; ci < 3; ++ci)
                    {
                        DRM_F[3 * localPosition + ci] += Peff_b[3*i+ci];
                    }
                }

                for (int j = 0; j < exteriorCount; ++j)
                {
                    int e = ExteriorNodes(j);
                    int nodeTag = elementNodeIDs(e);
                    int localPosition = nodetag2local_pos[nodeTag];
                    for (int cj = 0; cj < 3; ++cj)
                    {
                        DRM_F[3 * localPosition + cj] += Peff_e[3*j+cj];
                    }
                }

                // Check for NaN
                for (int k = 0; k < numElementNodes; ++k)
                {
                    int nodeTag = elementNodeIDs(k);
                    int localPosition = nodetag2local_pos[nodeTag];

                    if (isnan(DRM_F(3 * localPosition)) || isnan(DRM_F(3 * localPosition + 1)) || isnan(DRM_F(3 * localPosition + 2)))
                    {
                        H5DRMerror << "NAN Detected!!! \n";
                        H5DRMerror << "    nodeTag = " << nodeTag << endln;
                        H5DRMerror << "    localPosition = " << localPosition << endln;
                        
                        exit(-1);
                    }
                }
            }
        }
    }

    if (MPI_local_rank == 0)
    {
        H5DRMstep << "CalculateBoundaryForces. END\n";
    }

    if (DEBUG_DRM_FORCES)
    {
        char debugFilename[100];
        sprintf(debugFilename, "drmforces.%d.txt", MPI_local_rank);
        FILE* filePointer = fopen(debugFilename, "w");

        fprintf(filePointer, "%f ", currentTime);

        for (int i = 0; i < DRM_F.Size(); ++i)
        {
            fprintf(filePointer, "%f ", DRM_F(i));
        }
        fprintf(filePointer, "\n");
    }

    return true;
}



int
H5DRMLoadPattern::sendSelf(int commitTag, Channel & theChannel)
{

    H5DRMout << "sending filename: " << dataset_fname << endl;

    static Vector data(3);
    data(0) = cFactor;
    data(1) = crd_scale;
    data(2) = distance_tolerance;

    char drmfilename[H5DRM_MAX_FILENAME];
    strcpy(drmfilename, dataset_fname.c_str());
    Message filename_msg(drmfilename, H5DRM_MAX_FILENAME);

    if (theChannel.sendMsg(0, 0, filename_msg) < 0)
    {
        cerr << "H5DRMLoadPattern::sendSelf - error sending filename_msg\n";
        return -1;
    }

    if (theChannel.sendVector(0, 0, data) < 0)
    {
        cerr << "H5DRMLoadPattern::sendSelf -- error sending data\n";
        return -1;
    }


    return 0;
}

int
H5DRMLoadPattern::recvSelf(int commitTag, Channel & theChannel,
                FEM_ObjectBroker & theBroker)
{
    static Vector data(3);
    char drmfilename[H5DRM_MAX_FILENAME];
    Message filename_msg(drmfilename, H5DRM_MAX_FILENAME);

    if (theChannel.recvMsg(0, 0, filename_msg) < 0)
    {
        cerr << "H5DRMLoadPattern::receiveSelf - error receiving filename_msg\n";
        return -1;
    }

    if (theChannel.recvVector(0, 0, data) < 0)
    {
        cerr << "H5DRMLoadPattern::receiveSelf - error receiving data\n";
        return -1;
    }
    cFactor = data(0);
    crd_scale = data(1);
    distance_tolerance = data(2);

    dataset_fname = drmfilename;

    return 0;
}

void
H5DRMLoadPattern::Print(ostream & s, int flag)
{

}


LoadPattern *
H5DRMLoadPattern::getCopy(void)
{
    return new H5DRMLoadPattern(this->getTag(), dataset_fname);
}



Vector *
H5DRMLoadPattern::getNodalLoad(int nodeTag, double time)
{


    return 0;
}








void H5DRMLoadPattern::node_matching_BruteForce(double d_tol, const ID & internal, const Matrix & xyz, const Vector & drmbox_x0, double & d_err, int & n_nodes_found)
{

    if (MPI_local_rank == 0)
    {
        H5DRMout << "node_matching_BruteForce - Begin! d_tol = " << d_tol << "\n";
        H5DRMout << "                                  drmbox_x0(0) = " << drmbox_x0(0) << "\n";
        H5DRMout << "                                  drmbox_x0(1) = " << drmbox_x0(1) << "\n";
        H5DRMout << "                                  drmbox_x0(2) = " << drmbox_x0(2) << "\n";
    }

    char debugfilename[100];
    sprintf(debugfilename, "debugdrmbruteforce.%d.txt", MPI_local_rank);
    FILE * fptrdrm;
    if (DEBUG_NODE_MATCHING)
    {
        fptrdrm = fopen(debugfilename, "w");
    }

    int Nstations = xyz.noRows();
    bool *accounted_for = new bool[Nstations+1];

    for (int i = 0; i <= Nstations; ++i)
    {
        accounted_for[i] = false;
    }

    Domain *theDomain = this->getDomain();
    NodeIter& node_iter = theDomain->getNodes();
    int NDRM_points = theDomain->getNumNodes();
    Node* node_ptr = 0;
    int drmtag = NDRM_points;
    int local_pos = 0;
    while ((node_ptr = node_iter()) != 0)
    {
        int tag = node_ptr->getTag();
        
        // Skip nodes with more than 6 DOF
        int numDOF = node_ptr->getNumberDOF();
        if (numDOF > 6) {
            if (DEBUG_NODE_MATCHING)
            {
                fprintf(fptrdrm, "Node # %05d skipped - has %d DOF (>6)\n", tag, numDOF);
            }
            continue;
        }
        
        const Vector& node_xyz  =  node_ptr->getCrds();
        double dmin = std::numeric_limits<double>::infinity();
        int ii_station_min = 0;

        if (DEBUG_NODE_MATCHING)
        {
            fprintf(fptrdrm, "%d %f %f %f\n", ++drmtag, node_xyz[0] , node_xyz[1] , node_xyz[2] );
        }

        Vector station_xyz(3);
        for (int ii = 0; ii < xyz.noRows(); ++ii)
        {
            station_xyz(0) = xyz(ii, 0);
            station_xyz(1) = xyz(ii, 1);
            station_xyz(2) = xyz(ii, 2);
            double d = (node_xyz - station_xyz).Norm();
            if (d < dmin)
            {
                dmin = d;
                ii_station_min = ii;
            }
        }

        if (fabs(dmin) < d_tol)
        {
            int station_id = ii_station_min;
            static Vector station_xyz(3);
            for (int dir = 0; dir < 3; ++dir)
            {
                station_xyz(dir) = xyz(station_id, dir);
            }
            double this_d_err = (station_xyz - node_xyz ).Norm();
            if (this_d_err > d_err)
            {
                d_err = this_d_err;
            }
            nodetag2station_id.insert ( std::pair<int, int>(tag, station_id) );
            nodetag2local_pos.insert (  std::pair<int, int>(tag, local_pos) );
            DRM_Nodes[local_pos] = tag;
            DRM_Boundary_Flag[local_pos] = internal(station_id);

            accounted_for[station_id] = true;

            ++n_nodes_found;
            ++local_pos;
        }
        else
        {
            if (DEBUG_NODE_MATCHING)
            {
                fprintf(fptrdrm, "Node # %05d @ (%4.2f, %4.2f, %4.2f) rejected \n", tag, node_xyz(0) , node_xyz(1) , node_xyz(2) );
                fprintf(fptrdrm, "closest pal @ (%4.2f, %4.2f, %4.2f) ii =  %05d  with dmin = %f \n", xyz(ii_station_min, 0) , xyz(ii_station_min, 1) , xyz(ii_station_min, 1), ii_station_min , dmin);
            }
        }
    }

    if (DEBUG_NODE_MATCHING)
    {
        fclose(fptrdrm);
    }

    int n_accounted_for = 0;

#if defined(_PARALLEL_PROCESSING) || defined(_PARALLEL_INTERPRETERS)
    bool * accounted_for0 = new bool[Nstations];
    MPI_Reduce(
    accounted_for,
    accounted_for0,
    Nstations,
    MPI_C_BOOL,
    MPI_LOR,
    0,
    MPI_COMM_WORLD);


    for (int i = 0; i < Nstations; ++i)
    {
        if (accounted_for0[i])
        {
            n_accounted_for++;
        }
    }

    delete [] accounted_for;
    delete [] accounted_for0;

#else

    for (int i = 0; i < Nstations; ++i)
    {
        if (accounted_for[i])
        {
            n_accounted_for++;
        }
    }

    delete [] accounted_for;

#endif


    if (MPI_local_rank == 0)
    {
        H5DRMout << "node_matching_BruteForce - End!\n";
        H5DRMout << "Accounted for " << n_accounted_for << " out of " << Nstations << " stations\n";
    }

    return;
}














//================================================================================
//Utility functions and classes
//================================================================================



Vector H5DRM_calculate_cross_product(const Vector & a, const Vector & b)
{
    Vector a_cross_b(3); // Store the result here

    if ( (a.Size() != 3) || (b.Size() != 3) )
    {
        opserr << "Error: H5DRM_calculate_cross_product only defined for 3x1 vectors.\n";
        exit(-1);
    }

    a_cross_b(0) =   a(1) * b(2) - b(1) * a(2);
    a_cross_b(1) = - a(0) * b(2) + b(0) * a(2);
    a_cross_b(2) =   a(0) * b(1) - b(0) * a(1);

    return a_cross_b;
}

bool read_int_dataset_into_id(const hid_t & h5drm_dataset, std::string dataset_name, ID & result)
{
    hid_t ih5_dataset = H5Dopen(h5drm_dataset, dataset_name.c_str(), H5P_DEFAULT);
    hid_t ih5_ds = H5Dget_space(ih5_dataset);
    int ndims = H5Sget_simple_extent_ndims( ih5_ds);
    if (ndims != 1)
    {
        opserr << "H5DRM !! failure trying to open dataset: " << dataset_name.c_str() << endln;
        opserr << "H5DRM !! read_int_dataset_into_id - array dimension should be 1\n";
        Vector error(-1);
        return false;
    }
    hsize_t dim;
    hsize_t maxdim;
    H5Sget_simple_extent_dims(ih5_ds, &dim, &maxdim);
    H5Sselect_all( ih5_ds );
    hid_t ih5_ms  = H5Screate_simple(1, &dim, 0);       // create dataspace of memory
    hid_t ih5_xfer_plist = H5Pcreate(H5P_DATASET_XFER);

    int *d = new int[dim];

    H5Dread( ih5_dataset, H5T_NATIVE_INT, ih5_ms, ih5_ds, ih5_xfer_plist,  d);
    result.resize(dim);
    for (hsize_t i = 0; i < dim; ++i)
    {
        result(i) = d[i];
    }

    H5Sclose(ih5_ds);
    H5Sclose(ih5_ms);
    H5Pclose(ih5_xfer_plist);
    H5Dclose(ih5_dataset);

    delete [] d;

    return true;
}

bool read_double_dataset_into_vector(const hid_t & h5drm_dataset, std::string dataset_name, Vector & result)
{
    hid_t ih5_dataset = H5Dopen(h5drm_dataset, dataset_name.c_str(), H5P_DEFAULT);
    hid_t ih5_ds = H5Dget_space(ih5_dataset);
    int ndims = H5Sget_simple_extent_ndims( ih5_ds);
    if (ndims != 1)
    {
        opserr << "H5DRM !! failure trying to open dataset: " << dataset_name.c_str() << endln;
        opserr << "H5DRM !! read_double_dataset_into_vector - array dimension should be 1.\n";
        Vector error(-1);
        return false;
    }
    hsize_t dim;
    hsize_t maxdim;
    H5Sget_simple_extent_dims(ih5_ds, &dim, &maxdim);
    H5Sselect_all( ih5_ds );
    hid_t ih5_ms  = H5Screate_simple(1, &dim, 0);       // create dataspace of memory
    hid_t ih5_xfer_plist = H5Pcreate(H5P_DATASET_XFER);

    double *d = new double[dim];

    H5Dread( ih5_dataset, H5T_NATIVE_DOUBLE, ih5_ms, ih5_ds, ih5_xfer_plist,  d);
    result.resize(dim);
    for (hsize_t i = 0; i < dim; ++i)
    {
        result(i) = d[i];
    }

    H5Sclose(ih5_ds);
    H5Sclose(ih5_ms);
    H5Pclose(ih5_xfer_plist);
    H5Dclose(ih5_dataset);
    delete [] d;
    return true;
}


bool read_scalar_double_dataset_into_double(const hid_t & h5drm_dataset, std::string dataset_name, double & result)
{
    hid_t ih5_dataset = H5Dopen(h5drm_dataset, dataset_name.c_str(), H5P_DEFAULT);
    hid_t ih5_ds = H5Dget_space(ih5_dataset);
    int ndims = H5Sget_simple_extent_ndims( ih5_ds);
    if (ndims != 0)
    {
        opserr << "H5DRM !! failure trying to open dataset: " << dataset_name.c_str() << endln;
        opserr << "H5DRM !! read_scalar_double_dataset_into_double - array dimension should be 0\n";
        Vector error(-1);
        return false;
    }
    H5Sselect_all( ih5_ds );
    hsize_t dim = 1;
    hid_t ih5_ms  = H5Screate_simple(1, &dim, 0);       // create dataspace of memory
    hid_t ih5_xfer_plist = H5Pcreate(H5P_DATASET_XFER);

    H5Dread( ih5_dataset, H5T_NATIVE_DOUBLE, ih5_ms, ih5_ds, ih5_xfer_plist,  &result);

    H5Sclose(ih5_ds);
    H5Sclose(ih5_ms);
    H5Pclose(ih5_xfer_plist);
    H5Dclose(ih5_dataset);

    return true;
}



bool read_double_dataset_into_matrix(const hid_t & h5drm_dataset, std::string dataset_name, Matrix & result)
{
    hid_t ih5_dataset = H5Dopen(h5drm_dataset, dataset_name.c_str(), H5P_DEFAULT);
    hid_t ih5_ds = H5Dget_space(ih5_dataset);
    int ndims = H5Sget_simple_extent_ndims( ih5_ds);
    if (ndims != 2)
    {
        opserr << "H5DRM !! failure trying to open dataset: " << dataset_name.c_str() << endln;
        opserr << "H5DRM !! read_double_dataset_into_matrix - array dimension should be 2\n";
        Vector error(-1);
        return false;
    }
    hsize_t dim[2];
    hsize_t maxdim[2];
    H5Sget_simple_extent_dims(ih5_ds, dim, maxdim);
    H5Sselect_all( ih5_ds );
    hid_t ih5_ms  = H5Screate_simple(2, dim, 0);       // create dataspace of memory
    hid_t ih5_xfer_plist = H5Pcreate(H5P_DATASET_XFER);

    double *d = new double [dim[0]*dim[1]];

    if (d == 0)
    {
        opserr << "Fatal! no memory! 2163" << endln;
        exit(-1);
    }

    H5Dread( ih5_dataset, H5T_NATIVE_DOUBLE, ih5_ms, ih5_ds, ih5_xfer_plist,  d);
    result.resize(dim[0], dim[1]);

    for (int i = 0; i < (int) dim[0]; ++i)
    {
        for (int j = 0; j < (int) dim[1]; ++j)
        {
            result(i, j) = d[i * dim[1] + j];
        }
    }

    H5Sclose(ih5_ds);
    H5Sclose(ih5_ms);
    H5Pclose(ih5_xfer_plist);
    H5Dclose(ih5_dataset);

    delete [] d;
    return true;
}


bool read_int_dataset_into_array(const hid_t & h5drm_dataset, std::string dataset_name, int *& result)
{
    hid_t ih5_dataset = H5Dopen(h5drm_dataset, dataset_name.c_str(), H5P_DEFAULT);
    hid_t ih5_ds = H5Dget_space(ih5_dataset);
    int ndims = H5Sget_simple_extent_ndims( ih5_ds);
    if (ndims != 2)
    {
        opserr << "H5DRM !! failure trying to open dataset: " << dataset_name.c_str() << endln;
        opserr << "H5DRM !! read_int_dataset_into_array - array dimension should be 2\n";
        Vector error(-1);
        return false;
    }
    hsize_t dim[2];
    hsize_t maxdim[2];
    H5Sget_simple_extent_dims(ih5_ds, dim, maxdim);
    H5Sselect_all( ih5_ds );
    hid_t ih5_ms  = H5Screate_simple(2, dim, 0);       // create dataspace of memory
    hid_t ih5_xfer_plist = H5Pcreate(H5P_DATASET_XFER);

    result = new int [dim[0]*dim[1]];

    H5Dread( ih5_dataset, H5T_NATIVE_INT, ih5_ms, ih5_ds, ih5_xfer_plist,  result);

    H5Sclose(ih5_ds);
    H5Sclose(ih5_ms);
    H5Pclose(ih5_xfer_plist);
    H5Dclose(ih5_dataset);

    return true;
}



// ============================================================================
// Ladruno WP-187: efficient H5DRM reads
// ----------------------------------------------------------------------------
// The motion datasets are (3 * Nstations) x Ntimesteps, gzip-chunked (the Paper 1
// files: 192 x 125). The per-step path reads, for every DRM node, four 3 x 1
// hyperslabs (d and a at i1 and i2) through HDF5's default 1 MiB chunk cache: a
// rank's stations span more chunks than fit, so nearly every read re-inflates a
// chunk (measured 270-290 ms per step for one rank of the 4D deck, about 50x the
// bytes it needs). Two changes, both serving the same file bytes:
//   1. open_drm_dataset: a dataset-access chunk cache sized from the chunk dims and
//      the rows this rank reads (two chunk columns of them), so a chunk is inflated
//      once per column;
//   2. ensure_block / block_value: a block of time steps (default: one chunk length,
//      plus one step so i2 = i1 + 1 is always inside) is read once for the rank's
//      rows, one H5Dread per contiguous run of rows, and the per-step values are
//      copied out of it. The interpolation in drm_direct_read is unchanged, so the
//      loads are bit-identical to the per-node path (kept as the -prefetch 0 /
//      error fallback).
// ============================================================================

void H5DRMLoadPattern::setReadOptions(bool verbose, int prefetchSteps, double chunkCacheMB)
{
    opt_verbose_steps = verbose;
    opt_prefetch_steps = prefetchSteps < 0 ? -1 : prefetchSteps;
    opt_chunk_cache_mb = chunkCacheMB < 0 ? -1.0 : chunkCacheMB;
}

void H5DRMLoadPattern::collect_rank_rows()
{
    if (rows_collected)
        return;

    std::set<hsize_t> rows;
    std::set<int> positions;
    for (int n = 0; n < DRM_Nodes.Size(); ++n)
    {
        const int nodeTag = DRM_Nodes(n);
        if (interpNodeParents.find(nodeTag) != interpNodeParents.end())
            continue;
        std::map<int, int>::const_iterator its = nodetag2station_id.find(nodeTag);
        if (its == nodetag2station_id.end())
            continue;
        const int station_id = its->second;
        if (station_id < 0 || station_id >= station_id2data_pos.Size())
            continue;
        const int data_pos = station_id2data_pos(station_id);
        if (data_pos < 0)
            continue;
        positions.insert(data_pos);
        for (int k = 0; k < 3; ++k)
            rows.insert((hsize_t) data_pos + k);
    }

    rank_rows.assign(rows.begin(), rows.end());

    row_runs.clear();
    for (size_t r = 0; r < rank_rows.size(); ++r)
    {
        if (!row_runs.empty() && row_runs.back().first + row_runs.back().second == rank_rows[r])
            row_runs.back().second++;
        else
            row_runs.push_back(std::make_pair(rank_rows[r], (hsize_t) 1));
    }

    datapos2blkrow.clear();
    for (std::set<int>::const_iterator it = positions.begin(); it != positions.end(); ++it)
    {
        std::vector<hsize_t>::const_iterator f =
            std::lower_bound(rank_rows.begin(), rank_rows.end(), (hsize_t) *it);
        datapos2blkrow[*it] = (int) (f - rank_rows.begin());
    }

    rows_collected = true;
}

static hsize_t h5drm_next_prime(hsize_t n)
{
    if (n < 3)
        return 3;
    if (n % 2 == 0)
        ++n;
    for (;; n += 2)
    {
        bool prime = true;
        for (hsize_t d = 3; d * d <= n; d += 2)
            if (n % d == 0) { prime = false; break; }
        if (prime)
            return n;
    }
}

hid_t H5DRMLoadPattern::open_drm_dataset(const char *path)
{
    hid_t d0 = H5Dopen(ih5_fname, path, H5P_DEFAULT);
    if (d0 < 0)
        return d0;

    // Chunk and extent of this dataset.
    hsize_t cdims[2] = {0, 0};
    hsize_t dims[2] = {0, 0};
    bool chunked = false;
    size_t type_bytes = sizeof(double);
    {
        hid_t dcpl = H5Dget_create_plist(d0);
        if (dcpl >= 0)
        {
            if (H5Pget_layout(dcpl) == H5D_CHUNKED && H5Pget_chunk(dcpl, 2, cdims) == 2)
                chunked = true;
            H5Pclose(dcpl);
        }
        hid_t sp = H5Dget_space(d0);
        if (sp >= 0)
        {
            if (H5Sget_simple_extent_ndims(sp) == 2)
                H5Sget_simple_extent_dims(sp, dims, NULL);
            H5Sclose(sp);
        }
        hid_t ty = H5Dget_type(d0);
        if (ty >= 0)
        {
            type_bytes = H5Tget_size(ty);
            H5Tclose(ty);
        }
    }

    const bool is_displacement = (strcmp(path, "DRM_Data/displacement") == 0);
    if (is_displacement)
    {
        ds_ntime = dims[1];
        ds_chunk[0] = chunked ? cdims[0] : 0;
        ds_chunk[1] = chunked ? cdims[1] : 0;
    }

    if (!chunked || opt_chunk_cache_mb == 0.0)
        return d0;   // contiguous data, or HDF5's default cache asked for

    // Rows this rank reads -> distinct row-chunks; keep two chunk columns of them
    // (a time block of chunk length + 1 straddles a column boundary).
    collect_rank_rows();
    std::set<hsize_t> row_chunks;
    for (size_t r = 0; r < rank_rows.size(); ++r)
        row_chunks.insert(rank_rows[r] / cdims[0]);
    const double chunk_bytes = (double) cdims[0] * (double) cdims[1] * (double) type_bytes;
    double cache_bytes = 1.25 * 2.0 * (double) row_chunks.size() * chunk_bytes;
    if (opt_chunk_cache_mb > 0)
        cache_bytes = opt_chunk_cache_mb * 1048576.0;
    cache_bytes = std::max(cache_bytes, 1048576.0);          // never below HDF5's default
    cache_bytes = std::min(cache_bytes, 1024.0 * 1048576.0); // 1 GiB ceiling per dataset
    const hsize_t chunks_fit = (hsize_t) (cache_bytes / std::max(chunk_bytes, 1.0)) + 1;
    const hsize_t nslots = h5drm_next_prime(std::max((hsize_t) 521, 100 * chunks_fit));

    hid_t dapl = H5Pcreate(H5P_DATASET_ACCESS);
    if (dapl < 0)
        return d0;
    if (H5Pset_chunk_cache(dapl, (size_t) nslots, (size_t) cache_bytes, H5D_CHUNK_CACHE_W0_DEFAULT) < 0)
    {
        H5Pclose(dapl);
        return d0;
    }
    H5Dclose(d0);
    hid_t d = H5Dopen(ih5_fname, path, dapl);
    H5Pclose(dapl);

    if (is_displacement && MPI_local_rank == 0)
    {
        std::string pf = "off";
        if (opt_prefetch_steps > 0)
            pf = std::to_string(opt_prefetch_steps) + " steps";
        else if (opt_prefetch_steps < 0)
            pf = std::to_string((long long) cdims[1]) + " steps";
        H5DRMout << "WP-187 reads: dataset " << (long long) dims[0] << " x " << (long long) dims[1]
                 << ", chunk " << (long long) cdims[0] << " x " << (long long) cdims[1]
                 << ", chunk cache " << cache_bytes / 1048576.0 << " MiB per dataset (rank 0)"
                 << ", prefetch " << pf.c_str()
                 << (opt_verbose_steps ? ", per-step log on" : ", per-step log off (-verbose)") << endln;
    }
    return d;
}

bool H5DRMLoadPattern::ensure_block(int i_lo, int i_hi)
{
    if (opt_prefetch_steps == 0 || ih5_dis <= 0 || ih5_acc <= 0)
        return false;
    if (i_lo < 0 || i_hi < i_lo)
        return false;

    if (blk_t0 >= 0 && i_lo >= blk_t0 && i_hi < blk_t0 + blk_len)
        return true;

    collect_rank_rows();
    const hsize_t nrows = (hsize_t) rank_rows.size();
    if (nrows == 0)
        return false;

    {
        // Both datasets must cover the steps served.
        hsize_t ddims[2] = {0, 0};
        hsize_t adims[2] = {0, 0};
        if (H5Sget_simple_extent_ndims(ih5_dis_ds) != 2 || H5Sget_simple_extent_ndims(ih5_acc_ds) != 2)
            return false;
        H5Sget_simple_extent_dims(ih5_dis_ds, ddims, NULL);
        H5Sget_simple_extent_dims(ih5_acc_ds, adims, NULL);
        ds_ntime = std::min(ddims[1], adims[1]);
        const hsize_t need_rows = rank_rows.back() + 1;
        if (ddims[0] < need_rows || adims[0] < need_rows)
            return false;   // the per-node path reports it as before
    }
    if ((hsize_t) i_hi >= ds_ntime)
        return false;   // out of the record: the per-node path reports it as before

    // Steps per block: the requested prefetch, else the chunk length (else 128),
    // reduced so the two buffers stay under 512 MiB.
    hsize_t step = opt_prefetch_steps > 0 ? (hsize_t) opt_prefetch_steps
                                          : (ds_chunk[1] > 0 ? ds_chunk[1] : 128);
    const double max_bytes = 512.0 * 1048576.0;
    while (step > 1 && 2.0 * 8.0 * (double) nrows * (double) (step + 1) > max_bytes)
        step /= 2;
    blk_step = (int) step;

    const hsize_t t0 = ((hsize_t) i_lo / step) * step;
    hsize_t len = std::max(step + 1, (hsize_t) i_hi - t0 + 1);
    len = std::min(len, ds_ntime - t0);
    if ((hsize_t) i_hi >= t0 + len)
        return false;

    blk_dis.resize((size_t) (nrows * len));
    blk_acc.resize((size_t) (nrows * len));

    bool ok = true;
    hsize_t row0 = 0;   // block row of the current run's first row
    for (size_t k = 0; k < row_runs.size() && ok; ++k)
    {
        const hsize_t first = row_runs[k].first;
        const hsize_t nr = row_runs[k].second;
        hsize_t start[2] = {first, t0};
        hsize_t count[2] = {nr, len};
        hsize_t mdims[2] = {nr, len};
        hid_t memspace = H5Screate_simple(2, mdims, NULL);
        if (memspace < 0) { ok = false; break; }

        if (H5Sselect_hyperslab(ih5_dis_ds, H5S_SELECT_SET, start, NULL, count, NULL) < 0 ||
            H5Dread(ih5_dis, H5T_NATIVE_DOUBLE, memspace, ih5_dis_ds, ih5_xfer_plist,
                    &blk_dis[(size_t) (row0 * len)]) < 0)
            ok = false;
        if (ok && (H5Sselect_hyperslab(ih5_acc_ds, H5S_SELECT_SET, start, NULL, count, NULL) < 0 ||
                   H5Dread(ih5_acc, H5T_NATIVE_DOUBLE, memspace, ih5_acc_ds, ih5_xfer_plist,
                           &blk_acc[(size_t) (row0 * len)]) < 0))
            ok = false;
        H5Sclose(memspace);
        row0 += nr;
    }

    if (!ok)
    {
        blk_t0 = -1;
        blk_len = 0;
        H5DRMwarning << "WP-187 block read failed at steps [" << (long long) t0 << ", "
                     << (long long) (t0 + len) << "); falling back to per-node reads\n";
        return false;
    }

    blk_t0 = (int) t0;
    blk_len = (int) len;
    ++n_block_refills;
    H5DRMstep << "WP-187 block " << n_block_refills << ": steps [" << blk_t0 << ", "
              << blk_t0 + blk_len << ") for " << (long long) nrows << " rows in "
              << (long long) row_runs.size() << " runs\n";
    return true;
}

bool H5DRMLoadPattern::block_value(hid_t dset, int data_pos, int i, double out[3])
{
    const std::vector<double> *buf = 0;
    if (dset == ih5_dis)
        buf = &blk_dis;
    else if (dset == ih5_acc)
        buf = &blk_acc;
    if (buf == 0 || blk_t0 < 0 || i < blk_t0 || i >= blk_t0 + blk_len)
        return false;
    std::map<int, int>::const_iterator it = datapos2blkrow.find(data_pos);
    if (it == datapos2blkrow.end())
        return false;
    const size_t col = (size_t) (i - blk_t0);
    const size_t r = (size_t) it->second;
    for (int k = 0; k < 3; ++k)
        out[k] = (*buf)[(r + k) * (size_t) blk_len + col];
    return true;
}


#endif // _H5DRM
