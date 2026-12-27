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

// Authors: Nicolas Mora Bowen, Guppi (Ladruno)
// Created: 12/2026
//
// LadrunoMPMSeamTie — the FE–MPM seam tie of mode A (WP-232n, ADR 232 §9 phase 8;
// frozen interface tests/mpm_seam_interface.md §2). ELE_TAG 33029.
//
// One element per tied FE node, created by the MPM host (LadrunoMPMPattern) at the
// row's birth step and re-pointed in place every step, as LadrunoMPMPoint is. Not
// user-creatable (no parser row): `mpm seam <name> -nodes ...` is the surface.
//
// NODES AND ID (§2.2). External nodes [c, a_1 .. a_M]: the FE node, then the kept
// support grid nodes of this step. Element DOFs: every DOF of c (ndf_c >= ndm, beam
// rotations included), then ndm per grid node, so nr = ndf_c + ndm M. Rows and
// columns of c's DOFs >= ndm and of an untied translational component are exactly 0.
//
// GAP, FORCE, TANGENT (§2.4-§2.6). Per tied component d, with the weights N_{a,d}
// the host evaluated at the FE node's step-start position (renormalised over the
// kept nodes, the 232f rule) and g0_d = u_c,d committed at the step start:
//   g_d = u_c,d - Σ_k N_{a_k,d} u_{a_k,d} - g0_d,   t_d = K (s_d + g_d) + λ_d,
//   P = Bᵀ t,  K_elem = K Bᵀ B  (LadrunoEmbedded::assembleResistingForce /
//   assembleTangent per component with ndm = 1; 33006 itself is not changed).
// s (the accumulated slip) and λ (AL only) live in the HOST (LadrunoMPMSeamTieState),
// so `mpm debug seam` and the restart pack read one place; the element holds a
// pointer to its tie's state, refreshed at every re-point.
//
// COMMIT (§2.7, an accepted step only): P is formed and kept, then t_conv, g_conv; s += g;
// AL: λ += K s. From then to the next re-point getResistingForce answers that kept P.
// revertToLastCommit changes nothing (s and λ change only at commit).
//
// STATES (§2.10): ARMED (re-pointed this step), COMMITTED, RESTORED (built by the
// broker), ORPHAN (the host is gone: every call answers -1 or zeros).
//
// THREADS (§7, N-K8): update and the form calls are re-entrant (per-instance buffers
// sized in repoint, node reads only, no material, no opserr, nothing throws); commit
// writes the host's tie state and stays serial.

#ifndef LadrunoMPMSeamTie_h
#define LadrunoMPMSeamTie_h

#include "../ladrunoEmbeddedRebar/LadrunoUndampedElement.h"
#include "../ladrunoMPMPoint/LadrunoMPMPoint.h"

#include <ID.h>
#include <Matrix.h>
#include <Vector.h>

#include <memory>
#include <vector>

class Node;
class Channel;
class FEM_ObjectBroker;

// The state one tie carries across steps (§2.4, §2.7), owned by the MPM host.
struct LadrunoMPMSeamTieState {
  double K = 0.0;              // the penalty stiffness, frozen at birth (§2.9)
  bool   kResolved = false;    // -k auto: read at the birth step
  int    enforce = 0;          // 0 penalty, 1 augmented Lagrangian
  double s[3] = {0.0, 0.0, 0.0};       // accumulated slip, global axes
  double lam[3] = {0.0, 0.0, 0.0};     // AL multiplier (0 under penalty)
  double tConv[3] = {0.0, 0.0, 0.0};   // the last converged traction
  double gConv[3] = {0.0, 0.0, 0.0};   // the last converged slip increment
  void   clear() { for (int d = 0; d < 3; d++) s[d] = lam[d] = tConv[d] = gConv[d] = 0.0; }
};

class LadrunoMPMSeamTie : public LadrunoUndampedElement
{
 public:
  enum State { ARMED = 0, COMMITTED = 1, RESTORED = 2 };

  // q: the tie's index among the host's born ties (row then node order); tiedMask:
  // bit d set = translational component d tied
  LadrunoMPMSeamTie(int tag, int hostTag, int q, int ndm, unsigned tiedMask);
  LadrunoMPMSeamTie();
  ~LadrunoMPMSeamTie();

  const char *getClassType(void) const { return "LadrunoMPMSeamTie"; }

  // ---- the host's interface (serial host phase only) ----------------------------
  void setLink(const std::shared_ptr<LadrunoMPMHostLink> &l) { link = l; }
  int  hostTag(void) const { return hostPatternTag; }
  int  tieIndex(void) const { return q; }
  void setTieIndex(int qq) { q = qq; }   // a row before it was removed (`-remove`)
  unsigned tiedMask(void) const { return tied; }
  int  numSupport(void) const { return M; }
  int  feNodeDOF(void) const { return ndfc; }
  // Re-point in place (§2.10): the FE node and its DOF count, the kept support grid
  // nodes in support order, the weights N (M x ndm, node-major, renormalised), the
  // step-start g0 (ndm) and the host's state of this tie. Refetches Node* when in a
  // Domain, sizes every buffer, builds the (state-independent) tangent. Leaves ARMED.
  int  repoint(int q, int feNode, int ndfFE, const ID &grid, const std::vector<double> &N,
               const double *g0, LadrunoMPMSeamTieState *state);
  bool connectivityEquals(int feNode, const ID &grid) const;
  void detachState(void) { ts = 0; }
  State state(void) const { return st; }

  // ---- Element ------------------------------------------------------------------
  int getNumExternalNodes(void) const { return connect.Size(); }
  const ID &getExternalNodes(void) { return connect; }
  Node **getNodePtrs(void) { return nodes.empty() ? 0 : nodes.data(); }
  int getNumDOF(void) { return nr; }
  void setDomain(Domain *theDomain);

  int commitState(void);
  int revertToLastCommit(void);
  int revertToStart(void);
  int update(void);
  bool ladrunoThreadSafeUpdate(void) const { return true; }
  bool ladrunoThreadSafeForm(void) const { return true; }
  bool ladrunoThreadSafeCommit(void) const { return false; }   // N-K8: writes the host's state

  const Matrix &getTangentStiff(void);
  const Matrix &getInitialStiff(void);
  const Matrix &getMass(void);

  void zeroLoad(void);
  int  addLoad(ElementalLoad *theLoad, double loadFactor);

  const Vector &getResistingForce(void);
  const Vector &getResistingForceIncInertia(void);

  int  sendSelf(int commitTag, Channel &theChannel);
  int  recvSelf(int commitTag, Channel &theChannel, FEM_ObjectBroker &theBroker);
  void Print(OPS_Stream &s, int flag = 0);

 private:
  int      hostPatternTag, q, ndm, ndfc, M, nr;
  unsigned tied;
  std::shared_ptr<LadrunoMPMHostLink> link;
  LadrunoMPMSeamTieState *ts;           // the host's state of this tie (0: none)
  State    st;
  int      payloadDbTag;

  ID connect;                           // [c, a_1 .. a_M]
  std::vector<Node *> nodes;
  std::vector<double> N;                // M x ndm, node-major
  double g0[3];

  // per-instance buffers, sized in repoint (no shared scratch on any form path)
  Vector *P;                            // nr
  Matrix *Kt;                           // nr x nr, the tangent of this step
  Matrix *Mz;                           // nr x nr zeros (mass; the orphan's answer)
  std::vector<Vector> Nd;               // per component: the M weights
  Vector  Pd, td;                       // 1 + M, 1

  bool live(void) const;
  void refetchNodes(void);
  void resize(void);
  void buildTangent(void);
  void gap(double g[3]) const;
  bool isTied(int d) const { return (tied & (1u << d)) != 0u; }
};

#endif
