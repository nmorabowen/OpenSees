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
// LadrunoMPMSeamTie — see the header (WP-232n, mode A; interface
// tests/mpm_seam_interface.md §2).

#include "LadrunoMPMSeamTie.h"
#include "../ladrunoEmbeddedRebar/LadrunoEmbeddedKernel.h"

#include <Domain.h>
#include <Node.h>
#include <Channel.h>
#include <FEM_ObjectBroker.h>
#include <ElementalLoad.h>
#include <classTags.h>
#include <OPS_Globals.h>
#include <OPS_Stream.h>
#include <Ladruno_mutation.h>

LadrunoMPMSeamTie::LadrunoMPMSeamTie(int tag, int hostTag, int qq, int nd, unsigned mask)
  : LadrunoUndampedElement(tag, ELE_TAG_LadrunoMPMSeamTie), hostPatternTag(hostTag), q(qq),
    ndm(nd), ndfc(nd), M(0), nr(0), tied(mask), ts(0), st(ARMED), payloadDbTag(0),
    connect(0), P(0), Kt(0), Mz(0), Pd(1), td(1)
{
  g0[0] = g0[1] = g0[2] = 0.0;
}

LadrunoMPMSeamTie::LadrunoMPMSeamTie()
  : LadrunoUndampedElement(0, ELE_TAG_LadrunoMPMSeamTie), hostPatternTag(0), q(-1), ndm(2),
    ndfc(2), M(0), nr(0), tied(0u), ts(0), st(RESTORED), payloadDbTag(0), connect(0), P(0),
    Kt(0), Mz(0), Pd(1), td(1)
{
  g0[0] = g0[1] = g0[2] = 0.0;
}

LadrunoMPMSeamTie::~LadrunoMPMSeamTie()
{
  // under `wipe` the Domain deletes its elements before its load patterns: the host
  // drops its pointer to this element (the particles' mpmElementGone, the seam's twin)
  LadrunoMPMPointHost *h = (link && link->host) ? link->host : 0;
  if (h != 0) h->mpmSeamElementGone(this->getTag());
  delete P;
  delete Kt;
  delete Mz;
}

bool
LadrunoMPMSeamTie::live(void) const
{
  if (ts == 0 || st == RESTORED || !link || link->host == 0) return false;
  if ((int)nodes.size() != 1 + M) return false;
  for (Node *n : nodes)
    if (n == 0) return false;
  return true;
}

void
LadrunoMPMSeamTie::refetchNodes(void)
{
  Domain *dom = this->getDomain();
  nodes.assign(connect.Size(), (Node *)0);
  if (dom == 0) return;
  for (int k = 0; k < connect.Size(); k++) {
    nodes[k] = dom->getNode(connect(k));
    if (nodes[k] == 0)
      opserr << "LadrunoMPMSeamTie " << this->getTag() << " -- node " << connect(k)
             << " is not in the Domain (MPM host bug)\n";
  }
}

void
LadrunoMPMSeamTie::setDomain(Domain *theDomain)
{
  this->DomainComponent::setDomain(theDomain);
  refetchNodes();
}

void
LadrunoMPMSeamTie::resize(void)
{
  nr = ndfc + ndm * M;
  const int n = nr > 0 ? nr : 1;
  if (P == 0 || P->Size() != n) { delete P; P = new Vector(n); }
  if (Kt == 0 || Kt->noRows() != n) { delete Kt; Kt = new Matrix(n, n); }
  if (Mz == 0 || Mz->noRows() != n) { delete Mz; Mz = new Matrix(n, n); }
  P->Zero();
  Kt->Zero();
  Mz->Zero();
  Nd.assign(ndm, Vector(M > 0 ? M : 1));
  if (Pd.Size() != 1 + M) Pd.resize(1 + M);
  Pd.Zero();
  td.Zero();
  if ((int)N.size() != M * ndm) N.assign(M * ndm, 0.0);
}

// §2.6: per tied component d, K_elem(p_d, q_d) = K c_p c_q with c = [1, -N_{a_1,d} ..]
// (the kernel's assembleTangent with ndm = 1, D = [K]); every cross-component entry and
// every row and column of an untied or non-translational DOF stays exactly 0.0.
void
LadrunoMPMSeamTie::buildTangent(void)
{
  Kt->Zero();
  if (ts == 0 || M == 0) return;
  Matrix Kd(1 + M, 1 + M), D(1, 1);
  D(0, 0) = ts->K;
  std::vector<int> idx(1 + M);
  for (int d = 0; d < ndm; d++) {
    if (!isTied(d)) continue;
    Kd.Zero();
    LadrunoEmbedded::assembleTangent(Kd, Nd[d], D, 1);
    idx[0] = d;
    for (int k = 0; k < M; k++) idx[1 + k] = ndfc + ndm * k + d;
    for (int a = 0; a <= M; a++)
      for (int b = 0; b <= M; b++) (*Kt)(idx[a], idx[b]) = Kd(a, b);
  }
}

int
LadrunoMPMSeamTie::repoint(int qq, int feNode, int ndfFE, const ID &grid,
                           const std::vector<double> &Nw, const double *gapStart,
                           LadrunoMPMSeamTieState *state)
{
  M = grid.Size();
  if (M < 1 || ndfFE < ndm || (int)Nw.size() != M * ndm || state == 0) {
    opserr << "LadrunoMPMSeamTie " << this->getTag() << " -- re-point with " << M
           << " support nodes, ndf " << ndfFE << " (MPM host bug)\n";
    return -1;
  }
  q = qq;
  ndfc = ndfFE;
  connect = ID(1 + M);
  connect(0) = feNode;
  for (int k = 0; k < M; k++) connect(1 + k) = grid(k);
  resize();
  N = Nw;
  for (int d = 0; d < 3; d++) g0[d] = (d < ndm) ? gapStart[d] : 0.0;
  for (int d = 0; d < ndm; d++)
    for (int k = 0; k < M; k++) Nd[d](k) = N[ndm * k + d];
  ts = state;
  buildTangent();
  if (this->getDomain() != 0) refetchNodes();
  index = -1;               // Element's Rayleigh scratch is keyed to numDOF
  st = ARMED;
  return 0;
}

bool
LadrunoMPMSeamTie::connectivityEquals(int feNode, const ID &grid) const
{
  if (connect.Size() != 1 + grid.Size() || connect(0) != feNode) return false;
  for (int k = 0; k < grid.Size(); k++)
    if (connect(1 + k) != grid(k)) return false;
  return true;
}

// §2.4 / §2.11: start from u_c,d, subtract N_{a_k,d} u_{a_k,d} for k = 1..M in order
// (the kernel's computeGap order), then g0_d. Untied components: 0.
void
LadrunoMPMSeamTie::gap(double g[3]) const
{
  g[0] = g[1] = g[2] = 0.0;
  const Vector &uc = nodes[0]->getTrialDisp();
  for (int d = 0; d < ndm; d++) {
    if (!isTied(d)) continue;
    double v = uc(d);
    for (int k = 0; k < M; k++) v -= N[ndm * k + d] * nodes[1 + k]->getTrialDisp()(d);
    v -= g0[d];
    g[d] = v;
  }
}

// §2.10: ARMED -> 0; RESTORED -> 0 (Domain::addElement's update after a restore), then
// COMMITTED; COMMITTED or ORPHAN -> -1, silently (no output from update, §7).
int
LadrunoMPMSeamTie::update(void)
{
  if (st == RESTORED) {
    st = COMMITTED;
    return 0;
  }
  if (!link || link->host == 0) return -1;
  return (st == ARMED) ? 0 : -1;
}

int
LadrunoMPMSeamTie::commitState(void)
{
  const int rc = this->Element::commitState();
  if (st != ARMED || !live()) return rc;
  // P at the converged state, kept: once s has moved the gap no longer gives this force
  this->getResistingForce();
  double g[3];
  gap(g);
  for (int d = 0; d < ndm; d++) {
    if (!isTied(d)) { ts->tConv[d] = ts->gConv[d] = 0.0; continue; }
    ts->tConv[d] = ts->K * (ts->s[d] + g[d]) + ts->lam[d];           // 1. t_conv, g_conv
    ts->gConv[d] = g[d];
    ts->s[d] = ts->s[d] + g[d];                                       // 2. s <- s + g
    if (ts->enforce == 1) ts->lam[d] = ts->lam[d] + ts->K * ts->s[d];   // 3. AL: lambda <- lambda + K s
  }
  st = COMMITTED;
  return rc;
}

int
LadrunoMPMSeamTie::revertToLastCommit(void)
{
  return 0;                 // s and lambda change only at commit (§2.7)
}

int
LadrunoMPMSeamTie::revertToStart(void)
{
  if (ts != 0) ts->clear();
  if (P != 0) P->Zero();
  return 0;
}

// §2.5: P(c, d) = t_d, P(a_k, d) = -N_{a_k,d} t_d for tied d (the kernel's P = Bᵀt per
// component, ndm = 1), every other entry 0. ARMED: at the current trial state. COMMITTED: the
// rows of the converged state, which `reactions` and the host's tally read after the step
// (s has moved by then, so K (s + g) would count this step's slip twice).
const Vector &
LadrunoMPMSeamTie::getResistingForce(void)
{
  if (live() && st == COMMITTED) return *P;
  P->Zero();
  if (!live()) return *P;
  double g[3];
  gap(g);
  for (int d = 0; d < ndm; d++) {
    if (!isTied(d)) continue;
    td(0) = ts->K * (ts->s[d] + g[d]) + ts->lam[d];
    LadrunoEmbedded::assembleResistingForce(Pd, Nd[d], td, 1);
    (*P)(d) = Pd(0);
    if (LADRUNO_MUTATE_MPM == LADRUNO_MUT_SEAMONESIDE) continue;   // WP-232n N11: no grid rows
    for (int k = 0; k < M; k++) (*P)(ndfc + ndm * k + d) = Pd(1 + k);
  }
  return *P;
}

const Vector &
LadrunoMPMSeamTie::getResistingForceIncInertia(void)
{
  return this->getResistingForce();      // no inertia, no damping (§2.5)
}

const Matrix &
LadrunoMPMSeamTie::getTangentStiff(void)
{
  if (!live()) return *Mz;
  return *Kt;
}

const Matrix &
LadrunoMPMSeamTie::getInitialStiff(void)
{
  return this->getTangentStiff();        // state-independent within a step (§2.6)
}

const Matrix &
LadrunoMPMSeamTie::getMass(void)
{
  return *Mz;
}

void
LadrunoMPMSeamTie::zeroLoad(void)
{
}

int
LadrunoMPMSeamTie::addLoad(ElementalLoad *, double)
{
  opserr << "WARNING LadrunoMPMSeamTie " << this->getTag()
         << " -- element loads are refused on a seam tie; load the FE node or the MPM body\n";
  return -1;
}

// ---------------------------------------------------------------------------
//  Restart (§5.2): tag, host tag, q, ndm, ndf_c and the connectivity; the state of the
//  tie travels in the host's pack (v8), the weights are rebuilt by the next re-point.
// ---------------------------------------------------------------------------
int
LadrunoMPMSeamTie::sendSelf(int commitTag, Channel &theChannel)
{
  const int dataTag = this->getDbTag();
  // FileDatastore files by (type, size, dbTag, commitTag): the connectivity goes under a
  // second dbTag so its size can never coincide with the header's
  if (payloadDbTag == 0) payloadDbTag = theChannel.getDbTag();
  static ID hdr(9);
  hdr(0) = this->getTag();
  hdr(1) = hostPatternTag;
  hdr(2) = q;
  hdr(3) = ndm;
  hdr(4) = ndfc;
  hdr(5) = M;
  hdr(6) = (int)tied;
  hdr(7) = payloadDbTag;
  hdr(8) = 0;
  if (theChannel.sendID(dataTag, commitTag, hdr) < 0) {
    opserr << "LadrunoMPMSeamTie::sendSelf -- failed to send the header\n";
    return -1;
  }
  if (connect.Size() > 0 && theChannel.sendID(payloadDbTag, commitTag, connect) < 0) {
    opserr << "LadrunoMPMSeamTie::sendSelf -- failed to send the connectivity\n";
    return -1;
  }
  return 0;
}

int
LadrunoMPMSeamTie::recvSelf(int commitTag, Channel &theChannel, FEM_ObjectBroker &)
{
  const int dataTag = this->getDbTag();
  static ID hdr(9);
  if (theChannel.recvID(dataTag, commitTag, hdr) < 0) {
    opserr << "LadrunoMPMSeamTie::recvSelf -- failed to receive the header\n";
    return -1;
  }
  this->setTag(hdr(0));
  hostPatternTag = hdr(1);
  q = hdr(2);
  ndm = hdr(3);
  ndfc = hdr(4);
  M = hdr(5);
  tied = (unsigned)hdr(6);
  payloadDbTag = hdr(7);
  if (ndm < 2 || ndm > 3 || ndfc < ndm || M < 0) {
    opserr << "LadrunoMPMSeamTie::recvSelf -- a corrupt header\n";
    return -1;
  }
  connect = ID(1 + M);
  if (theChannel.recvID(payloadDbTag, commitTag, connect) < 0) {
    opserr << "LadrunoMPMSeamTie::recvSelf -- failed to receive the connectivity\n";
    return -1;
  }
  // every cache dropped: the host relinks this tie and re-points it at the next step
  ts = 0;
  N.assign(M * ndm, 0.0);
  g0[0] = g0[1] = g0[2] = 0.0;
  resize();
  index = -1;
  if (this->getDomain() != 0) {            // into a live element
    refetchNodes();
    st = COMMITTED;
  } else {
    st = RESTORED;                         // through the broker, before addElement
  }
  return 0;
}

void
LadrunoMPMSeamTie::Print(OPS_Stream &s, int)
{
  s << "LadrunoMPMSeamTie " << this->getTag() << " (host pattern " << hostPatternTag << ", tie "
    << q << ", FE node " << (connect.Size() > 0 ? connect(0) : 0) << ", " << M
    << " support nodes, state "
    << (st == ARMED ? "armed" : (st == COMMITTED ? "committed" : "restored")) << ")\n";
}
