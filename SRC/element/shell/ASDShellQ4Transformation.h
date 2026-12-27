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

// $Revision: 1.10 $
// $Date: 2020/05/18 22:51:21 $

// Original implementation: Massimo Petracca (ASDEA)
//
// Implementation of a linear coordinate transformation 4-node shells
//

#ifndef ASDShellQ4Transformation_h
#define ASDShellQ4Transformation_h

#include <ASDShellQ4LocalCoordinateSystem.h>
#include <Node.h>
#include <Domain.h>

/** \brief ASDShellQ4Transformation
*
* This class represents a basic (linear) coordinate transformation that can be used
* by any element whose geometry is a QUAD 4 in 3D space, with 6 D.O.F.s per node.
* Its main aim is to:
* 1) Create the local coordinate system
* 2) Transform the incoming global displacements in local coordinate system
* 3) Transform the outgoing matrices and vectors in global coordinate system
*/
class ASDShellQ4Transformation
{

public:

    typedef ASDVector3<double> Vector3Type;

    typedef ASDQuaternion<double> QuaternionType;

    typedef Vector VectorType;

    typedef Matrix MatrixType;

    typedef std::array<Node*, 4> NodeContainerType;

public:

    ASDShellQ4Transformation()
    {
    }

    virtual ~ASDShellQ4Transformation()
    {
    }

private:

    ASDShellQ4Transformation(const ASDShellQ4Transformation& other) = delete;

    ASDShellQ4Transformation& operator = (const ASDShellQ4Transformation& other) = delete;

public:

    virtual ASDShellQ4Transformation* create()const
    {
        return new ASDShellQ4Transformation();
    }

    virtual bool isLinear() const
    {
        return true;
    }

    virtual void revertToStart()
    {
    }

    virtual void setDomain(Domain* domain, const ID& node_ids, bool initialized)
    {
        // if domain is null
        if (domain == nullptr) {
            for (size_t i = 0; i < 4; i++) {
                m_nodes[i] = nullptr;
            }
            return;
        }

        // get nodes and save initial displacements and rotations
        for (size_t i = 0; i < 4; i++) {
            m_nodes[i] = domain->getNode(node_ids(i));
            if (m_nodes[i] == nullptr) {
                opserr << "ASDShellQ4Transformation::setDomain - no node " << node_ids(i)
                    << " exists in the model\n";
                exit(-1);
            }
            if (!initialized) {
                const Vector& iU = m_nodes[i]->getTrialDisp();
                if (iU.Size() != 6) {
                    opserr << "ASDShellQ4Transformation::setDomain - node " << node_ids(i)
                        << " has " << iU.Size() << " DOFs, while 6 are expected\n";
                    exit(-1);
                }
                size_t index = i * 6;
                for (size_t j = 0; j < 6; j++)
                    m_U0(index + j) = iU(j);
            }
        }
    }

    virtual void revertToLastCommit()
    {
    }

    virtual void commit()
    {
    }

    virtual void update(const VectorType& globalDisplacements)
    {
    }

    virtual ASDShellQ4LocalCoordinateSystem createReferenceCoordinateSystem()const
    {
        // the reference coordinate system in the underformed configuration
        // using the default alignment to the first column of the jacobian at center
        return ASDShellQ4LocalCoordinateSystem(
            Vector3Type(m_nodes[0]->getCrds()),
            Vector3Type(m_nodes[1]->getCrds()),
            Vector3Type(m_nodes[2]->getCrds()),
            Vector3Type(m_nodes[3]->getCrds())
        );
    }

    virtual ASDShellQ4LocalCoordinateSystem createLocalCoordinateSystem(const VectorType& globalDisplacements)const
    {
        // same as reference
        return createReferenceCoordinateSystem();
    }

    virtual void computeGlobalDisplacements(VectorType& globalDisplacements) const
    {
        for (int i = 0; i < 4; i++) {
            int index = i * 6;
            const VectorType& iU = m_nodes[i]->getTrialDisp();
            for (int j = 0; j < 6; j++) {
                globalDisplacements(index + j) = iU(j) - m_U0(index + j);
            }
        }
    }

    // Ladruno WP-308: T = W*R is formed entry by entry instead of as a dense
    // 24^3 product of two 24x24 matrices. R is block diagonal (the 3x3
    // orientation O repeated 8 times) and W is the identity plus the 8 warpage
    // terms of LCS.ComputeTotalWarpageMatrix, so every entry of W*R has at
    // most ONE nonzero product W(i,k)*R(k,j); the dense routine adds it, and
    // +-0 terms, to a sum that starts at +0, i.e. the entry is 0.0 + that
    // product. That is what is stored here: bit-identical. The unwarped T is
    // R itself, filled as ComputeTotalRotationMatrix does.
    // T is node-block diagonal (nonzeros only in the 6x6 block of each node),
    // which the transformations below use to skip the exact zeros.
    virtual const MatrixType& computeTransformationMatrix(const ASDShellQ4LocalCoordinateSystem& LCS) const
    {
        static thread_local MatrixType T(24, 24);   // Ladruno WP-192
        const MatrixType& O = LCS.Orientation();
        T.Zero();
        if (LCS.IsWarped()) {
            const double wf = LCS.WarpageFactor();
            // W(6n, 6n+4) and W(6n+1, 6n+3), as in ComputeTotalWarpageMatrix
            const double a[4] = { -wf, wf, -wf, wf };
            const double b[4] = { wf, -wf, wf, -wf };
            for (int n = 0; n < 4; n++) {
                const int o = 6 * n;
                for (int r = 0; r < 3; r++) {
                    for (int c = 0; c < 3; c++) {
                        T(o + r, o + c) = 0.0 + 1.0 * O(r, c);
                        T(o + 3 + r, o + 3 + c) = 0.0 + 1.0 * O(r, c);
                    }
                }
                for (int c = 0; c < 3; c++) {
                    T(o, o + 3 + c) = 0.0 + a[n] * O(1, c);
                    T(o + 1, o + 3 + c) = 0.0 + b[n] * O(0, c);
                }
            }
        }
        else {
            for (int k = 0; k < 8; k++) {
                const int i = 3 * k;
                for (int r = 0; r < 3; r++)
                    for (int c = 0; c < 3; c++)
                        T(i + r, i + c) = O(r, c);
            }
        }
        return T;
    }

    virtual void calculateLocalDisplacements(
        const ASDShellQ4LocalCoordinateSystem& LCS,
        const VectorType& globalDisplacements,
        VectorType& localDisplacements)
    {
        const MatrixType& R = computeTransformationMatrix(LCS);
        // Ladruno WP-308: = addMatrixVector(0.0, R, U, 1.0) on the node blocks
        // only (same order, the skipped terms are exact zeros)
        for (int n = 0; n < 4; n++) {
            const int o = 6 * n;
            for (int j = o; j < o + 6; j++) {
                double s = 0.0;
                for (int i = o; i < o + 6; i++)
                    s += R(j, i) * globalDisplacements(i);
                localDisplacements(j) = s;
            }
        }
    }

    virtual void transformToGlobal(
        const ASDShellQ4LocalCoordinateSystem& LCS,
        const VectorType& globalDisplacements,
        const VectorType& localDisplacements,
        MatrixType& LHS,
        VectorType& RHS,
        bool LHSrequired)
    {
        static thread_local MatrixType RT_LHS(24, 24);   // Ladruno WP-192
        static thread_local VectorType RHScopy(24);   // Ladruno WP-192
        const MatrixType& R = computeTransformationMatrix(LCS);
        RHScopy = RHS;
        // Ladruno WP-308: R is node-block diagonal (see computeTransformationMatrix):
        // the dense R'*F, R'*K and (R'*K)*R summed ~3/4 exact zeros. Each sum
        // below keeps the ascending order of the dense Matrix/Vector routine
        // and starts from +0, so dropping the +-0 terms gives the same bits.
        for (int n = 0; n < 4; n++) {
            const int o = 6 * n;
            for (int i = o; i < o + 6; i++) {
                double sum = 0.0;
                for (int j = o; j < o + 6; j++)
                    sum += R(j, i) * RHScopy(j);
                RHS(i) = sum;
            }
        }
        if (LHSrequired) {
            // RT_LHS = R' * LHS   (addMatrixTransposeProduct(0.0, R, LHS, 1.0))
            for (int j = 0; j < 24; j++) {
                for (int i = 0; i < 24; i++) {
                    const int o = (i / 6) * 6;
                    double sum = 0.0;
                    for (int k = o; k < o + 6; k++)
                        sum += R(k, i) * LHS(k, j);
                    RT_LHS(i, j) = sum;
                }
            }
            // LHS = RT_LHS * R    (addMatrixProduct(0.0, RT_LHS, R, 1.0))
            for (int j = 0; j < 24; j++) {
                const int o = (j / 6) * 6;
                for (int i = 0; i < 24; i++) {
                    double a = 0.0;
                    for (int k = o; k < o + 6; k++)
                        a += RT_LHS(i, k) * R(k, j);
                    LHS(i, j) = a;
                }
            }
        }
    }

    virtual void transformToGlobal(
        const ASDShellQ4LocalCoordinateSystem& LCS,
        MatrixType& LHS,
        VectorType& RHS,
        bool LHSrequired)
    {
        static thread_local VectorType dummy;   // Ladruno WP-192
        transformToGlobal(LCS, dummy, dummy, LHS, RHS, LHSrequired);
    }

    virtual int internalDataSize() const
    {
        // just the size of the initial displacements
        return 24;
    }

    virtual void saveInternalData(VectorType& v, int pos) const
    {
        if ((v.Size() - pos) < internalDataSize()) {
            opserr << "ASDShellQ4Transformation - failed to save internal data: vector too small\n";
            exit(-1);
        }
        for (int i = 0; i < 24; i++)
            v(pos++) = m_U0(i);
    }

    virtual void restoreInternalData(const VectorType& v, int pos)
    {
        if ((v.Size() - pos) < internalDataSize()) {
            opserr << "ASDShellQ4Transformation - failed to restore internal data: vector too small\n";
            exit(-1);
        }
        for (int i = 0; i < 24; i++)
            m_U0(i) = v(pos++);
    }

public:

    inline const NodeContainerType& getNodes()const { return m_nodes; }
    inline NodeContainerType& getNodes() { return m_nodes; }

protected:

    NodeContainerType m_nodes = { {nullptr, nullptr, nullptr, nullptr} };
    Vector m_U0 = Vector(24);
};

#endif // !ASDShellQ4Transformation_h

