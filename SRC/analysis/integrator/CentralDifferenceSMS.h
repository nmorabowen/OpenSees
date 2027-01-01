/* ****************************************************************** **
**    OpenSees - Open System for Earthquake Engineering Simulation    **
**          Pacific Earthquake Engineering Research Center            **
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

#ifndef CentralDifferenceSMS_h
#define CentralDifferenceSMS_h

// Written: nmb (UANDES), 06/2026  (Ladruno sibling-fork explicit integrator)
//
// CentralDifferenceSMS — selective (conventional / LS-DYNA DT2MS-style) MASS
// SCALING on top of the robust explicit leap-frog CentralDifferenceLadruno
// (classTag 33007; ladruno private band >=33000). See
// Ladruno_implementation/36_ladruno_selective_mass_scaling_adr.md.
//
// At domainChanged() it inflates the mass of the elements that throttle the
// timestep (per-element stable step dt_e < dtTarget) so the WHOLE model can run
// at a global step set by the bulk: for each such element, scale its mass by
// s_e=(dtTarget/dt_e)^2 (so dt_e -> dtTarget) by ADDING the increment (s_e-1)*m to
// its nodes (additive nodal mass; energy still closes because the
// EnergyBalanceRecorder KE reads nodal mass too). Every domainChanged takes the
// added mass off before it sizes a new one, and the destructor does too. The
// integrator is not the only one that writes a node mass: see
// LadrunoAddedNodeMass.h (#1648).
//
// dt_e comes from the shared CriticalTimeStep kernel (self-report aware), so SMS
// lumps/eigensolves EXACTLY as the dt_cr query. -cflAbort and -recompute are
// DOWNGRADED to report-only with SMS (ADR-36 MF-1, ADR-52 W1-E3a): their inherited
// path re-runs the element-mass eigensolve (which cannot see the nodal augmentation),
// so rather than abort we keep the run and report the pre-scaling dt_cr instead.
//
// Parallel: the injected lumped mass on a shared/boundary node IS reduced across
// ranks by a distributed/MPI diagonal solver (OpenSeesMP `system MPIDiagonal`,
// OpenSeesSP `system Diagonal` -> DistributedDiagonalSOE), since the explicit
// M^-1 solve reads that summed diagonal -- validated bit-identical to serial
// (ADR-36 T-MPI). The CONSISTENT (Olovsson) sibling is ALSO parallel-safe (ADR-38 V5):
// its matrix-free PCG uses GLOBAL inner products (globalReduceSum) + shared-DOF
// assembly under `system MPIDiagonal` (see LadrunoConsistentRefine.h).

#include <CentralDifferenceLadruno.h>
#include <LadrunoAddedNodeMass.h>

class CentralDifferenceSMS : public CentralDifferenceLadruno
{
public:
    CentralDifferenceSMS();   // broker
    CentralDifferenceSMS(double dtTarget, double maxAddedMassFrac, bool verboseSMS,
                         int compute_critical_timestep, bool cflUseTangent,
                         CTSLumping lumping);
    ~CentralDifferenceSMS();

    // base allocates state + (optional) pre-scaling dt_cr; then the scaling pass
    int domainChanged(void);

    int sendSelf(int commitTag, Channel &theChannel);
    int recvSelf(int commitTag, Channel &theChannel, FEM_ObjectBroker &theBroker);
    void Print(OPS_Stream &s, int flag = 0);

private:
    double dtTarget;          // target global stable step (DT2MS-style)
    double maxAddedMassFrac;  // warn when added/model mass exceeds this (0 = no cap)
    bool   verboseSMS;        // report scaling summary each domainChanged
    CTSLumping lumpingSMS;    // own copy of the lump (base member is private)
    bool   useTangentSMS;     // own copy of useTangent

    Ladruno::AddedNodeMass addedMass;  // the mass that this integrator has on the nodes
    bool warnedLimitations;          // one-time guard for the v1-limitation warnings

    void removeScaling(void);        // take the added mass off the nodes and forget it
};

#endif
