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
// LadrunoMPMSeam — the FE–MPM seam of mode A (WP-232n, ADR 232 §9 phase 8; frozen interface
// tests/mpm_seam_interface.md). The host side of `mpm seam`: the rows, the seam supports and
// the N-K4 refusals of a step (§3 steps 2-3, §4.3), the tie elements' birth, re-pointing and
// teardown (§3 step 7, §2.9, §2.10), the restore relink (§5.2) and the debug hooks (§6).
// The element is SRC/element/ladrunoMPMSeamTie/LadrunoMPMSeamTie.{h,cpp} (33029).
//
// A row is either a TIE row (one LadrunoMPMSeamTie per FE node, the carried slip s and the AL
// multiplier lambda held here, never in the element) or a FREE row (the FE nodes opted out of
// N-K4 (d)). The seam's support of an FE node is computed before any grid node is retired, so
// a refused step changes nothing (S7).

#include "LadrunoMPMPattern.h"

#include <Domain.h>
#include <Node.h>
#include <NodeIter.h>
#include <Element.h>
#include <ElementIter.h>
#include <SP_Constraint.h>
#include <SP_ConstraintIter.h>
#include <MP_Constraint.h>
#include <MP_ConstraintIter.h>
#include <NodalLoad.h>
#include <NodalLoadIter.h>
#include <LoadPatternIter.h>
#include <Vector.h>
#include <Matrix.h>
#include <ID.h>
#include <classTags.h>
#include <OPS_Globals.h>
#include <OPS_Stream.h>

#include <algorithm>
#include <climits>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <map>
#include <set>
#include <sstream>
#include <unordered_map>
#include <utility>

namespace {

// positions print with 17 significant digits (§4.3)
std::string fmtX(const double *x, int nd)
{
  std::ostringstream o;
  o << std::setprecision(17) << "(";
  for (int d = 0; d < nd; d++) o << (d ? ", " : "") << x[d];
  o << ")";
  return o.str();
}

std::string itos(long v) { return std::to_string(v); }

std::string fmtShort(double v)
{
  std::ostringstream o;
  o << std::setprecision(3) << v;
  return o.str();
}

// Round 3: the raw weight sum below which a tie is refused / warned about, and how far (in h) the
// node must also lie outside the particles. The sum alone cannot tell a node above the ground from
// a node on a surface that falls between two grid rows, where it drops to 0.73 (`linear`, ppc 2)
// or 0.46 (ppc 1) on a flat face and to 0.42 at a 3D corner (tests/mpm_seam_interface.md, Round 3).
const double RAW_REFUSE = 0.5, RAW_WARN = 0.95;
const double OFF_REFUSE = 0.25, OFF_WARN = 0.05;

}  // namespace

// ---------------------------------------------------------------------------
//  The command (§1)
// ---------------------------------------------------------------------------
int
LadrunoMPMPattern::addSeamRow(const std::string &name, int kind, const std::vector<int> &nodes,
                              unsigned tiedMask, bool kAuto, double alpha, double kUser,
                              int enforce, std::string &err)
{
  if (armedWindow) { err = "seam -- refused inside `mpm analyze`"; return -1; }
  for (const auto &r : seamRows)
    if (r->name == name) {
      err = "seam -- a row named '" + name + "' exists; `mpm seam " + name + " -remove` it first";
      return -1;
    }
  Domain *dom = this->getDomain();
  const int nd = eng.ndm();
  std::map<int, std::string> used;            // FE node tag -> the row that holds it
  for (const auto &r : seamRows)
    for (const SeamTie &t : r->ties) used[t.fe] = r->name;
  std::set<int> mine;
  const std::string pre = "seam " + name + " -- node ";
  for (int tag : nodes) {
    Node *n = (dom != 0) ? dom->getNode(tag) : 0;
    if (n == 0) { err = pre + itos(tag) + " is not in the Domain"; return -1; }
    if (this->isGridNode(tag)) {
      err = pre + itos(tag) + " is an MPM grid node; a seam ties FE nodes to the grid";
      return -1;
    }
    const int nc = n->getCrds().Size();
    if (nc != nd) {
      err = pre + itos(tag) + " has " + itos(nc) + " coordinates; the MPM grid has ndm = " + itos(nd);
      return -1;
    }
    if (n->getNumberDOF() < nd) {
      err = pre + itos(tag) + " has " + itos(n->getNumberDOF()) + " DOFs, fewer than ndm = " + itos(nd);
      return -1;
    }
    if (mine.count(tag) != 0) { err = pre + itos(tag) + " is already in row '" + name + "'"; return -1; }
    auto it = used.find(tag);
    if (it != used.end()) { err = pre + itos(tag) + " is already in row '" + it->second + "'"; return -1; }
    mine.insert(tag);
  }
  std::unique_ptr<SeamRow> row(new SeamRow());
  row->name = name;
  row->kind = kind;
  row->tiedMask = tiedMask;
  row->kAuto = kAuto;
  row->alpha = alpha;
  row->kUser = kUser;
  row->enforce = enforce;
  row->born = false;
  row->ties.resize(nodes.size());           // never resized again: the elements hold &st
  for (size_t i = 0; i < nodes.size(); i++) {
    row->ties[i].fe = nodes[i];
    row->ties[i].st.enforce = enforce;
  }
  seamRows.push_back(std::move(row));
  return (int)nodes.size();
}

int
LadrunoMPMPattern::removeSeamRow(const std::string &name, std::string &err)
{
  if (armedWindow) { err = "seam -- refused inside `mpm analyze`"; return -1; }
  size_t i = 0;
  while (i < seamRows.size() && seamRows[i]->name != name) i++;
  if (i == seamRows.size()) { err = "seam -- no row named '" + name + "'"; return -1; }
  Domain *dom = this->getDomain();
  bool removed = false;
  for (SeamTie &t : seamRows[i]->ties) {
    LadrunoMPMSeamTie *e = t.ele;
    // a restored host relinks at its next step: the element is found by its tag
    if (e == 0 && t.eleTag > 0 && dom != 0) {
      e = dynamic_cast<LadrunoMPMSeamTie *>(dom->getElement(t.eleTag));
      if (e != 0 && e->hostTag() != this->getTag()) e = 0;
    }
    t.ele = 0;
    if (e == 0) continue;
    if (dom != 0 && dom->getElement(e->getTag()) == e) dom->removeElement(e->getTag());
    e->setLink(std::shared_ptr<LadrunoMPMHostLink>());
    e->detachState();
    delete e;
    removed = true;
  }
  seamRows.erase(seamRows.begin() + i);     // s and lambda are discarded; tags never reused
  // the born ties after it move up: their elements' index q follows, so a save before the next
  // step relinks (§5.2 checks q)
  int q = 0;
  for (auto &r : seamRows) {
    if (r->kind != 0 || !r->born) continue;
    for (SeamTie &t : r->ties) {
      LadrunoMPMSeamTie *e = t.ele;
      if (e == 0 && t.eleTag > 0 && dom != 0) {
        e = dynamic_cast<LadrunoMPMSeamTie *>(dom->getElement(t.eleTag));
        if (e != 0 && e->hostTag() != this->getTag()) e = 0;
      }
      if (e != 0) e->setTieIndex(q);
      q++;
    }
  }
  if (removed && dom != 0) dom->domainChange();
  return 0;
}

void
LadrunoMPMPattern::mpmSeamElementGone(int eleTag)
{
  for (auto &r : seamRows)
    for (SeamTie &t : r->ties)
      if (t.eleTag == eleTag) t.ele = 0;
}

// ---------------------------------------------------------------------------
//  §3 steps 2-3: the seam supports and the N-K4 checks, before any grid node is retired
// ---------------------------------------------------------------------------
// WP-318: `mass` is prepareStep's sum of S_Ip cutoffParticleMass, a weight times m_max, so a tie
// keeps exactly the nodes the particles keep, and check (d) below uses the same scale
int
LadrunoMPMPattern::seamSupports(const std::map<long, double> &mass, double mmax, std::string &err)
{
  seamRefusedFlag = false;
  seamFreeInside = 0;
  Domain *dom = this->getDomain();
  const ladruno_mpm::Grid &G = eng.grid;
  const int nd = eng.ndm();
  const double mcut = modeAMassCutoff() * mmax;
  const std::string k1 = itos(epochSteps + 1);
  auto refuse = [&](const std::string &m) { err = m; seamRefusedFlag = true; return -1; };
  auto position = [&](Node *n, double *x) {
    const Vector &X = n->getCrds();
    const Vector &u = n->getDisp();       // committed (§2.3)
    for (int d = 0; d < nd; d++)
      x[d] = (d < X.Size() ? X(d) : 0.0) + (d < u.Size() ? u(d) : 0.0);
  };
  auto inBox = [&](const double *x) {
    for (int d = 0; d < nd; d++)
      if (!(G.x0[d] <= x[d] && x[d] <= G.x0[d] + G.n[d] * G.h)) return false;
    return true;
  };

  auto cellKey = [&](const int *c) {
    long key = 0, stride = 1;
    for (int d = 0; d < nd; d++) {
      key += stride * (long)c[d];
      stride *= (long)G.n[d];
    }
    return key;
  };
  auto cellKeyAt = [&](const double *x) {
    int c[3] = {0, 0, 0};
    for (int d = 0; d < nd; d++) c[d] = G.cellOf(d, x[d]);
    return cellKey(c);
  };

  // (a) a seam node gone, or with ndf < ndm
  for (auto &r : seamRows) {
    if (r->kind != 0) continue;
    for (SeamTie &t : r->ties) {
      Node *n = dom->getNode(t.fe);
      if (n == 0 || n->getNumberDOF() < nd)
        return refuse("seam '" + r->name + "' node " + itos(t.fe) + " is no longer a node with at"
                      " least ndm DOFs at step " + k1);
    }
  }
  // (b) a seam node outside the real grid box (the centre rule)
  for (auto &r : seamRows) {
    if (r->kind != 0) continue;
    for (SeamTie &t : r->ties) {
      double x[3] = {0, 0, 0};
      position(dom->getNode(t.fe), x);
      if (!inBox(x))
        return refuse("seam '" + r->name + "' node " + itos(t.fe) + " lies outside the grid at step " +
                      k1 + " (x = " + fmtX(x, nd) + ")");
    }
  }
  // (c) the supports (§2.3); an empty kept support refuses
  struct Thin { SeamRow *row; SeamTie *t; double x[3], off; };
  std::vector<Thin> thin;                       // Round 3: ties that keep little of their weight
  {
    const bool bspl = ladruno_mpm::isBSpline(eng.par.basis);
    // linear and gimp: the FE node is a point, so the hat (gimpFactor with lp = 0 is the hat)
    const ladruno_mpm::Basis bw = bspl ? eng.par.basis : ladruno_mpm::BASIS_LINEAR;
    const double lp0[3] = {0.0, 0.0, 0.0};
    std::vector<long> sn;
    std::vector<double> W, dW, Sc, dSc;
    for (auto &r : seamRows) {
      if (r->kind != 0) continue;
      for (SeamTie &t : r->ties) {
        Node *n = dom->getNode(t.fe);
        double x[3] = {0, 0, 0};
        position(n, x);
        sn.clear(); W.clear(); dW.clear(); Sc.clear(); dSc.clear();
        ladruno_mpm::foldedSupport(G, bw, eng.fc, x, lp0, sn, W, dW, Sc, dSc, true);
        t.pExt.clear();
        t.pN.clear();
        double sum = 0.0;
        std::vector<double> raw;
        for (size_t k = 0; k < sn.size(); k++) {
          if (W[k] == 0.0) continue;                     // a zero weight carries nothing
          auto it = mass.find(sn[k]);
          const double m = (it != mass.end()) ? it->second : 0.0;
          if (!(ladruno_mpm::imageCutoffMass(G, eng.par.basis, eng.fc, sn[k], m) > mcut)) continue;
          sum += W[k];                                   // in support order (§2.11)
          t.pExt.push_back(sn[k]);
          for (int d = 0; d < nd; d++) raw.push_back(Sc[nd * k + d]);
        }
        if (t.pExt.empty())
          return refuse("seam '" + r->name + "' node " + itos(t.fe) + " has no grid node with mass above"
                        " the cutoff in its support at step " + k1 + " (x = " + fmtX(x, nd) +
                        "): the tie cannot be formed (232n N-K4)");
        t.pRawSum = sum;
        if (sum < RAW_REFUSE || (sum < RAW_WARN && !r->thinWarned))
          thin.push_back(Thin{r.get(), &t, {x[0], x[1], x[2]}, 0.0});
        // N = S' / Σ (§2.3 item 5); mutant SEAMRAWS (N11) keeps S'
        const double scale = (LADRUNO_MUTATE_MPM == ladruno_mpm::MUT_S_RAWS) ? 1.0 : sum;
        t.pN.resize(raw.size());
        for (size_t j = 0; j < raw.size(); j++) t.pN[j] = raw[j] / scale;
        const Vector &u = n->getDisp();
        for (int d = 0; d < 3; d++) t.pG0[d] = (d < nd) ? u(d) : 0.0;
        t.pNdf = n->getNumberDOF();
      }
    }
  }
  // (c2) Round 3: a tie whose node stands off the particles. The renormalisation holds it at full
  // strength however little of its weight reaches a massive node, which glues a node above the
  // ground to the ground. `off`: the distance to the nearest particle box x_p +- l_p, max norm.
  if (!thin.empty()) {
    const ladruno_mpm::Particles &P = eng.P;
    std::unordered_map<long, int> head;         // cell -> its first particle, then `next`
    std::vector<int> next(P.size(), -1);
    for (int p = 0; p < P.size(); p++) {
      int &first = head.emplace(cellKeyAt(&P.x[nd * p]), -1).first->second;
      next[p] = first;
      first = p;
    }
    for (Thin &q : thin) {
      // a kept node is within 2h of x and some particle within 2h of it: 4 cells away at most
      double best = 4.0 * G.h;
      int c0[3] = {0, 0, 0}, o[3];
      for (int d = 0; d < nd; d++) c0[d] = G.cellOf(d, q.x[d]);
      for (int ring = 0; ring <= 4 && best > 0.0; ring++)
        for (o[2] = (nd == 3) ? -ring : 0; o[2] <= ((nd == 3) ? ring : 0); o[2]++)
          for (o[1] = -ring; o[1] <= ring; o[1]++)
            for (o[0] = -ring; o[0] <= ring; o[0]++) {
              if (std::max(std::abs(o[0]), std::max(std::abs(o[1]), std::abs(o[2]))) != ring) continue;
              int c[3] = {0, 0, 0};
              bool in = true;
              for (int d = 0; d < nd; d++) {
                c[d] = c0[d] + o[d];
                in = in && c[d] >= 0 && c[d] < G.n[d];
              }
              if (!in) continue;
              auto it = head.find(cellKey(c));
              for (int p = (it != head.end()) ? it->second : -1; p >= 0; p = next[p]) {
                double g = -1.0e300;
                for (int d = 0; d < nd; d++)
                  g = std::max(g, std::fabs(q.x[d] - P.x[nd * p + d]) - P.lp[nd * p + d]);
                best = std::min(best, g);
              }
            }
      q.off = std::max(best, 0.0) / G.h;
      if (q.t->pRawSum < RAW_REFUSE && q.off > OFF_REFUSE)
        return refuse("seam '" + q.row->name + "' node " + itos(q.t->fe) + " lies " + fmtShort(q.off) +
                      " h outside the particles at step " + k1 + " (x = " + fmtX(q.x, nd) + "): its raw"
                      " weight sum is " + fmtShort(q.t->pRawSum) + " (below " + fmtShort(RAW_REFUSE) +
                      "), and the tie would hold it at full strength. Tie only nodes on or inside the"
                      " body; a node above the ground goes in no tie row (232n Round 3)");
    }
    for (auto &r : seamRows) {
      if (r->thinWarned) continue;
      const Thin *worst = 0;
      int count = 0;
      for (const Thin &q : thin) {
        if (q.row != r.get() || !(q.t->pRawSum < RAW_REFUSE || q.off > OFF_WARN)) continue;
        count++;
        if (worst == 0 || q.t->pRawSum < worst->t->pRawSum) worst = &q;
      }
      if (worst == 0) continue;
      r->thinWarned = true;
      opserr << "WARNING mpm seam '" << r->name.c_str() << "' -- node " << worst->t->fe
             << " keeps a raw weight sum of " << fmtShort(worst->t->pRawSum).c_str() << " at step "
             << k1.c_str() << " (x = " << fmtX(worst->x, nd).c_str() << ", "
             << fmtShort(worst->off).c_str() << " h outside the particles), yet the tie holds it at full"
                " strength on the grid nodes that carry mass: the body is stiffened there. " << count
             << " such node(s) in this row; said once per seam and epoch (`mpm debug seam`, entry 19 on)\n";
    }
  }
  // (d) a free FE node inside the particles, in no row; the free-row nodes inside are counted
  {
    std::set<int> inRow, inFree;
    for (const auto &r : seamRows)
      for (const SeamTie &t : r->ties) {
        inRow.insert(t.fe);
        if (r->kind == 1) inFree.insert(t.fe);
      }
    // the free FE nodes: domainHasFreeDOF's definition, the host's own SPs skipped (grid nodes)
    std::vector<std::pair<int, int>> freeNodes;     // tag, first free DOF (1-based)
    {
      std::set<std::pair<int, int>> fixed;
      SP_ConstraintIter &sps = dom->getSPs();
      SP_Constraint *sp;
      while ((sp = sps()) != 0) fixed.insert(std::make_pair(sp->getNodeTag(), sp->getDOF_Number()));
      LoadPatternIter &pats = dom->getLoadPatterns();
      LoadPattern *pat;
      while ((pat = pats()) != 0) {
        if (pat == this) continue;
        SP_ConstraintIter &psp = pat->getSPs();
        while ((sp = psp()) != 0) fixed.insert(std::make_pair(sp->getNodeTag(), sp->getDOF_Number()));
      }
      NodeIter &ni = dom->getNodes();
      Node *n;
      while ((n = ni()) != 0) {
        const int tag = n->getTag();
        if (this->isGridNode(tag) || inRow.count(tag) != 0) continue;
        if (n->getCrds().Size() != nd) continue;   // not a node of the grid's space
        for (int k = 0; k < n->getNumberDOF(); k++)
          if (fixed.count(std::make_pair(tag, k)) == 0) {
            freeNodes.push_back(std::make_pair(tag, k + 1));
            break;
          }
      }
    }
    if (!freeNodes.empty() || !inFree.empty()) {
      // the cells holding particle centres, with their summed mass (§4.1); each particle counts as
      // the heaviest one, as in the cut-off (WP-318): a denser body elsewhere never hides a light one
      const ladruno_mpm::Particles &P = eng.P;
      std::unordered_map<long, double> cellMass;
      for (int p = 0; p < P.size(); p++) 
        cellMass[cellKeyAt(&P.x[nd * p])] += ladruno_mpm::cutoffParticleMass(P.m[p], mmax);
      auto inside = [&](Node *n, double *x) {
        position(n, x);
        if (!inBox(x)) return false;
        auto it = cellMass.find(cellKeyAt(x));
        return it != cellMass.end() && it->second > mcut;
      };
      for (const auto &fn : freeNodes) {
        double x[3] = {0, 0, 0};
        if (inside(dom->getNode(fn.first), x))
          return refuse("FE node " + itos(fn.first) + " (dof " + itos(fn.second) + " free) lies inside"
                        " the particles at step " + k1 + " (x = " + fmtX(x, nd) + ") and is in no"
                        " seam row: an untied FE node would pass through the soil. Tie it with `mpm"
                        " seam <name> -nodes ...`, or opt it out with `mpm seam <name> -nodes ..."
                        " -free` (232n N-K4)");
      }
      for (int tag : inFree) {
        Node *n = dom->getNode(tag);
        double x[3] = {0, 0, 0};
        if (n != 0 && inside(n, x)) seamFreeInside++;
      }
    }
  }
  // (e) anything the host did not create that names a live grid node (ruling 4: elements,
  // and user SPs, MPs and nodal loads); a read-only walk
  if (!liveTags.empty()) {
    const std::string tail = " at step " + k1 + ": grid nodes belong to the MPM host and are"
                             " re-created every step (232n N-K4)";
    ElementIter &ei = dom->getElements();
    Element *e;
    while ((e = ei()) != 0) {
      const int ct = e->getClassTag();
      if (ct == ELE_TAG_LadrunoMPMPoint &&
          static_cast<LadrunoMPMPoint *>(e)->hostTag() == this->getTag()) continue;
      if (ct == ELE_TAG_LadrunoMPMSeamTie &&
          static_cast<LadrunoMPMSeamTie *>(e)->hostTag() == this->getTag()) continue;
      const ID &ex = e->getExternalNodes();
      for (int i = 0; i < ex.Size(); i++)
        if (liveTags.count(ex(i)) != 0)
          return refuse("element " + itos(e->getTag()) + " (" + e->getClassType() + ") is connected"
                        " to MPM grid node " + itos(ex(i)) + tail);
    }
    {
      SP_ConstraintIter &sps = dom->getSPs();
      SP_Constraint *sp;
      while ((sp = sps()) != 0)
        if (liveTags.count(sp->getNodeTag()) != 0)
          return refuse("SP_Constraint " + itos(sp->getTag()) + " is on MPM grid node " +
                        itos(sp->getNodeTag()) + tail);
    }
    {
      MP_ConstraintIter &mps = dom->getMPs();
      MP_Constraint *mp;
      while ((mp = mps()) != 0) {
        const int nr = mp->getNodeRetained(), nc = mp->getNodeConstrained();
        if (liveTags.count(nr) != 0 || liveTags.count(nc) != 0)
          return refuse("MP_Constraint " + itos(mp->getTag()) + " names MPM grid node " +
                        itos(liveTags.count(nr) != 0 ? nr : nc) + tail);
      }
    }
    LoadPatternIter &pats = dom->getLoadPatterns();
    LoadPattern *pat;
    while ((pat = pats()) != 0) {
      if (pat == this) continue;
      SP_ConstraintIter &psp = pat->getSPs();
      SP_Constraint *sp;
      while ((sp = psp()) != 0)
        if (liveTags.count(sp->getNodeTag()) != 0)
          return refuse("SP_Constraint " + itos(sp->getTag()) + " of load pattern " +
                        itos(pat->getTag()) + " is on MPM grid node " + itos(sp->getNodeTag()) + tail);
      NodalLoadIter &nli = pat->getNodalLoads();
      NodalLoad *nl;
      while ((nl = nli()) != 0)
        if (liveTags.count(nl->getNodeTag()) != 0)
          return refuse("a nodal load of load pattern " + itos(pat->getTag()) + " is on MPM grid node " +
                        itos(nl->getNodeTag()) + tail);
    }
  }
  return 0;
}

// ---------------------------------------------------------------------------
//  §3 step 7: births (auto K, elements), re-pointing, adding to the Domain
// ---------------------------------------------------------------------------
// The first tag of a birth step: the counter only increases (W5), and starts above every
// particle element and every element in the Domain. -1 on int overflow.
int
LadrunoMPMPattern::seamNextTag(void)
{
  long base = std::max<long>((long)seamEleNext, (long)eleBase + (long)eng.P.size());
  Domain *dom = this->getDomain();
  if (dom != 0) {
    ElementIter &ei = dom->getElements();
    Element *e;
    while ((e = ei()) != 0) base = std::max<long>(base, (long)e->getTag() + 1);
  }
  return (base >= INT_MAX) ? -1 : (int)base;
}

int
LadrunoMPMPattern::seamRepoint(bool &connChanged, std::string &err)
{
  Domain *dom = this->getDomain();
  const int nd = eng.ndm();
  const std::string k1 = itos(epochSteps + 1);
  seamSupportChanged = 0;
  // (1) -k auto for the rows born this step (§2.9): the particle elements' initial-stiffness
  // diagonal summed per grid node, read with no side effect (initialStiffNoCache)
  std::unordered_map<int, std::vector<double>> diag;     // grid tag -> D_d (nd)
  for (auto &r : seamRows)
    if (r->kind == 0 && !r->born && r->kAuto)
      for (SeamTie &t : r->ties)
        for (long x : t.pExt) {
          auto it = liveTag.find(x);
          if (it != liveTag.end()) diag.emplace(it->second, std::vector<double>(nd, 0.0));
        }
  if (!diag.empty()) {
    Matrix Kp(1, 1);
    for (LadrunoMPMPoint *e : eles) {
      if (e == 0) continue;
      const ID &ex = e->getExternalNodes();
      bool any = false;
      for (int k = 0; k < ex.Size() && !any; k++) any = diag.count(ex(k)) != 0;
      if (!any) continue;
      e->initialStiffNoCache(Kp);
      for (int k = 0; k < ex.Size(); k++) {
        auto it = diag.find(ex(k));
        if (it == diag.end()) continue;
        for (int d = 0; d < nd; d++) it->second[d] += std::fabs(Kp(nd * k + d, nd * k + d));
      }
    }
  }
  // (2) births: K resolved, elements created (s = lambda = 0)
  long nextTag = -1;
  for (auto &r : seamRows) {
    if (r->kind != 0 || r->born) continue;
    for (SeamTie &t : r->ties) {
      double K = r->kUser;
      if (r->kAuto) {
        double Dmax = 0.0;
        for (long x : t.pExt) {
          auto it = liveTag.find(x);
          if (it == liveTag.end()) continue;
          const std::vector<double> &D = diag[it->second];
          for (int d = 0; d < nd; d++)
            if (r->tiedMask & (1u << d)) Dmax = std::max(Dmax, D[d]);
        }
        if (!(Dmax > 0.0)) {
          err = "seam '" + r->name + "' node " + itos(t.fe) + ": -k auto read a zero stiffness scale at"
                " step " + k1;
          return -2;
        }
        K = r->alpha * Dmax;
      }
      t.st.clear();
      t.st.K = K;
      t.st.kResolved = r->kAuto;
      t.st.enforce = r->enforce;
      if (LADRUNO_MUTATE_MPM == ladruno_mpm::MUT_S_BORNREF)     // N11: born at the reference state
        for (int d = 0; d < nd; d++)
          if (r->tiedMask & (1u << d)) t.st.s[d] = t.pG0[d];
      t.ext.clear();
      t.extSaved.clear();
      t.N.clear();
      if (nextTag < 0) nextTag = seamNextTag();
      if (nextTag < 0 || nextTag >= INT_MAX) {
        err = "seam element tags would overflow int (W5: never reused)";
        return -2;
      }
      const int tag = (int)nextTag++;
      seamEleNext = (int)nextTag;
      LadrunoMPMSeamTie *e = new LadrunoMPMSeamTie(tag, this->getTag(), 0, nd, r->tiedMask);
      e->setLink(link);
      t.ele = e;
      t.eleTag = tag;
    }
    r->born = true;
  }
  // (3) every born tie re-pointed to this step's kept support, g0 = u_c,n (§2.4)
  int q = 0;
  for (auto &r : seamRows) {
    if (r->kind != 0 || !r->born) continue;
    for (SeamTie &t : r->ties) {
      LadrunoMPMSeamTie *e = t.ele;
      if (e == 0) {
        err = "seam element " + itos(t.eleTag) + " is gone (removed by hand?)";
        return -2;
      }
      const int M = (int)t.pExt.size();
      ID grid(M);
      for (int k = 0; k < M; k++) {
        auto it = liveTag.find(t.pExt[k]);
        if (it == liveTag.end()) {
          err = "internal: seam '" + r->name + "' node " + itos(t.fe) + " kept a grid node that is not live";
          return -2;
        }
        grid(k) = it->second;
      }
      if (!e->connectivityEquals(t.fe, grid)) connChanged = true;
      const std::vector<long> &was = t.ext.empty() ? t.extSaved : t.ext;
      if (!was.empty() && was != t.pExt) seamSupportChanged++;
      t.extSaved.clear();
      t.ext = t.pExt;
      t.N = t.pN;
      for (int d = 0; d < 3; d++)                               // N11: SEAMNOG0 never captures it
        t.g0[d] = (LADRUNO_MUTATE_MPM == ladruno_mpm::MUT_S_NOG0) ? 0.0 : t.pG0[d];
      t.ndf = t.pNdf;
      t.rawSum = t.pRawSum;
      if (e->repoint(q, t.fe, t.ndf, grid, t.N, t.g0, &t.st) < 0) {
        err = "seam re-pointing failed";
        return -2;
      }
      q++;
    }
  }
  // (4) the elements born this step join the Domain, in row then node order
  for (auto &r : seamRows) {
    if (r->kind != 0 || !r->born) continue;
    for (SeamTie &t : r->ties) {
      if (t.ele->getDomain() != 0) continue;
      if (!dom->addElement(t.ele)) {
        err = "could not add seam element " + itos(t.eleTag) + " (a tag in use? see `mpm tagBase`)";
        return -2;
      }
      connChanged = true;
    }
  }
  return 0;
}

// Out of the Domain and deleted (`mpm reset`, the destructor). unbirth: s, lambda and an auto
// K forgotten, the row born again at the next step (§1.2).
void
LadrunoMPMPattern::seamTeardown(bool unbirth)
{
  Domain *dom = this->getDomain();
  for (auto &r : seamRows) {
    for (SeamTie &t : r->ties) {
      LadrunoMPMSeamTie *e = t.ele;
      if (e == 0 && t.eleTag > 0 && dom != 0 && elementsRestored) {
        e = dynamic_cast<LadrunoMPMSeamTie *>(dom->getElement(t.eleTag));
        if (e != 0 && e->hostTag() != this->getTag()) e = 0;
      }
      t.ele = 0;
      if (e != 0) {
        if (dom != 0 && dom->getElement(e->getTag()) == e) dom->removeElement(e->getTag());
        e->setLink(std::shared_ptr<LadrunoMPMHostLink>());
        e->detachState();
        delete e;
      }
      if (unbirth) {
        t.eleTag = 0;
        t.st.clear();
        t.st.K = 0.0;
        t.st.kResolved = false;
        t.ext.clear();
        t.extSaved.clear();
        t.N.clear();
        t.ndf = 0;
        t.rawSum = 0.0;
        for (int d = 0; d < 3; d++) t.g0[d] = 0.0;
      }
    }
    if (unbirth) r->born = r->thinWarned = false;
  }
  if (unbirth) {
    nSeamRefusals = 0;
    seamTallyRec.assign(19, 0.0);
  }
}

// After a database restore (§5.2): each born tie's element found by its tag, class, host tag
// and index q. The support it was saved with is read back from its grid node tags, so tally
// entry 18 of the first step after a restart is the uninterrupted run's (gate N10).
int
LadrunoMPMPattern::seamRelink(std::string &err)
{
  Domain *dom = this->getDomain();
  std::unordered_map<int, long> latticeOf;      // grid node tag -> lattice id, as saved
  if (!seamRows.empty())
    for (const auto &kv : liveTag) latticeOf[kv.second] = kv.first;
  int q = 0;
  for (auto &r : seamRows) {
    if (r->kind != 0 || !r->born) continue;
    for (SeamTie &t : r->ties) {
      Element *el = (dom != 0) ? dom->getElement(t.eleTag) : 0;
      LadrunoMPMSeamTie *e = (el != 0 && el->getClassTag() == ELE_TAG_LadrunoMPMSeamTie)
                             ? static_cast<LadrunoMPMSeamTie *>(el) : 0;
      if (e == 0 || e->hostTag() != this->getTag() || e->tieIndex() != q) {
        err = "restore: seam element " + itos(t.eleTag) + " is missing or not this host's";
        return -1;
      }
      e->setLink(link);
      t.ele = e;
      t.extSaved.clear();
      const ID &ex = e->getExternalNodes();       // [c, a_1 .. a_M], in the support's order
      for (int k = 1; k < ex.Size(); k++) {
        auto it = latticeOf.find(ex(k));
        t.extSaved.push_back(it != latticeOf.end() ? it->second : -1L);
      }
      q++;
    }
  }
  return 0;
}

// Every restore, before its version branch: a pack <= 7 restores with no rows, and a restore
// without `wipe` never keeps the live host's rows (§5.3). The elements belong to the Domain.
void
LadrunoMPMPattern::seamClearRows(void)
{
  for (auto &r : seamRows)
    for (SeamTie &t : r->ties)
      if (t.ele != 0) t.ele->detachState();
  seamRows.clear();
  seamEleNext = 0;
  nSeamRefusals = 0;
  seamTallyRec.assign(19, 0.0);
}

// At `mpm analyze` (§4.2), mode A
std::string
LadrunoMPMPattern::seamAdmission(const LadrunoMPMAnalysisRefs &) const
{
  for (const auto &r : seamRows) {
    if (r->kind != 0) continue;
    // Round 3: λ += K s once per step is an integral spring. Under average acceleration a mass m
    // with damping c is stable only if c Δt > 2 m, so an undamped one grows at every step size
    if (r->enforce == 1 && theMode == MODE_IMPLICIT)
      return "seam row '" + r->name + "' with `-enforce al` is refused in `mpm mode implicit`: its"
             " once-per-step multiplier update makes an undamped mass grow without bound;"
             " declare the row with `-enforce penalty` (the default). `al` stays for quasiStatic";
    if (anyTwoPhase())
      return "a seam row ('" + r->name + "') with a two-phase body is refused: the seam has no"
             " pore-pressure tie (232n wall 4; ADR 23's UP is experimental)";
    if (ghostGamma != EMPTY_RENORMALIZE)
      return "a seam row ('" + r->name + "') needs `mpm emptyNodes renormalize` (the mode-A default):"
             " the tie's weights follow the 232f rule";
    if (anyPlate() || !tractions.empty())
      return "a seam row ('" + r->name + "') with `mpm plate` or `mpm traction` is refused: the seam"
             " runs on the single-phase step path only, and no test holds it with a traction (232n)";
  }
  return std::string();
}

// ---------------------------------------------------------------------------
//  §6: the record and the debug hooks
// ---------------------------------------------------------------------------
void
LadrunoMPMPattern::seamRecord(void)
{
  std::vector<double> &o = seamTallyRec;
  o.assign(19, 0.0);
  std::vector<double> rawMin;              // Round 3: entries 19 on, one per tie row
  const int nd = eng.ndm();
  o[0] = (double)epochSteps;
  int nTie = 0, nFree = 0;
  double g2max = 0.0, g2sum = 0.0, s2max = 0.0, s2sum = 0.0, lam2max = 0.0, energy = 0.0;
  for (const auto &r : seamRows) {
    if (r->kind == 1) { nFree += (int)r->ties.size(); continue; }
    o[1] += 1.0;
    rawMin.push_back(r->ties.empty() ? 0.0 : r->ties.front().rawSum);
    if (!r->born) continue;
    for (const SeamTie &t : r->ties) {
      nTie++;
      rawMin.back() = std::min(rawMin.back(), t.rawSum);
      // Round 3: both sums are read from the rows the element assembled at the converged state,
      // the FE node's and the grid nodes', so a force that reaches one side only shows (N6)
      if (t.ele != 0) {
        const Vector &P = t.ele->getResistingForce();
        for (int j = 0; j < P.Size(); j++) {
          if (j < nd) o[6 + j] += P(j);
          else if (j >= t.ndf) o[9 + (j - t.ndf) % nd] += P(j);
        }
      }
      const LadrunoMPMSeamTieState &s = t.st;
      double g2 = 0.0, ss = 0.0, l2 = 0.0;
      for (int d = 0; d < 3; d++) {
        g2 += s.gConv[d] * s.gConv[d];
        ss += s.s[d] * s.s[d];
        l2 += s.lam[d] * s.lam[d];
      }
      g2max = std::max(g2max, std::sqrt(g2));
      g2sum += g2;
      s2max = std::max(s2max, std::sqrt(ss));
      s2sum += ss;
      lam2max = std::max(lam2max, std::sqrt(l2));
      energy += 0.5 * s.K * ss;
    }
  }
  o[2] = nTie;
  o[3] = nFree;
  o[4] = seamFreeInside;
  o[5] = (double)nSeamRefusals;
  o[12] = g2max;
  o[13] = nTie > 0 ? std::sqrt(g2sum / nTie) : 0.0;
  o[14] = s2max;
  o[15] = nTie > 0 ? std::sqrt(s2sum / nTie) : 0.0;
  o[16] = energy;
  o[17] = lam2max;
  o[18] = seamSupportChanged;
  o.insert(o.end(), rawMin.begin(), rawMin.end());
}

void
LadrunoMPMPattern::seamTally(std::vector<double> &out) const
{
  out = seamTallyRec;
  if (out.size() < 19) out.assign(19, 0.0);
  out[5] = (double)nSeamRefusals;           // cumulative in the epoch, live (§6.1)
}

void
LadrunoMPMPattern::seamTies(std::vector<double> &out) const
{
  out.clear();
  const int nd = eng.ndm();
  for (const auto &r : seamRows) {
    if (r->kind != 0 || !r->born) continue;
    for (const SeamTie &t : r->ties) {
      const int M = (int)t.ext.size();
      const LadrunoMPMSeamTieState &s = t.st;
      out.push_back(t.fe);
      out.push_back(t.eleTag);
      out.push_back(t.ndf);
      out.push_back(M);
      out.push_back(s.K);
      for (int d = 0; d < 3; d++) out.push_back(s.s[d]);
      for (int d = 0; d < 3; d++) out.push_back(s.lam[d]);
      for (int d = 0; d < 3; d++) out.push_back(s.gConv[d]);
      for (int d = 0; d < 3; d++) out.push_back(s.tConv[d]);
      for (int k = 0; k < M; k++) {
        auto it = liveTag.find(t.ext[k]);
        out.push_back(it != liveTag.end() ? (double)it->second : 0.0);
        out.push_back((double)eng.grid.publicId(t.ext[k]));
        for (int d = 0; d < nd; d++) out.push_back(t.N[nd * k + d]);
      }
    }
  }
}

// `mpm debug seamCheck <scale>` (§6.3, the N0 hook)
int
LadrunoMPMPattern::debugSeamCheck(double scale, std::vector<double> &out, std::string &err)
{
  out.clear();
  if (theMode == MODE_EXPLICIT) { err = "seamCheck needs mode implicit or quasiStatic"; return -1; }
  if (useMatrixFree) { err = "seamCheck needs the assembled (direct) mode-A solver"; return -1; }
  bool anyTie = false;
  for (const auto &r : seamRows) anyTie = anyTie || r->kind == 0;
  if (!anyTie) { err = "seamCheck needs a tie row (`mpm seam <name> -nodes ...`)"; return -1; }
  if (anyTwoPhase() || anyPlate() || !tractions.empty()) {
    err = "seamCheck runs on the single-phase step path only, and without a traction";
    return -1;
  }
  if (elementsRestored && relinkElements(err) < 0) return -1;
  armedWindow = true;
  const int prc = prepareStep(0.0, err);
  if (prc < 0) {
    armedWindow = false;
    if (prc == -2) aborted = true;
    return -1;
  }
  inStep = true;
  Domain *dom = this->getDomain();
  const int nd = eng.ndm();
  for (auto &r : seamRows) {
    if (r->kind != 0 || !r->born) continue;
    for (SeamTie &t : r->ties) {
      LadrunoMPMSeamTie *e = t.ele;
      Node *c = dom->getNode(t.fe);
      const int M = (int)t.ext.size();
      if (e == 0 || c == 0) continue;
      const int ndfc = t.ndf, nr = ndfc + nd * M;
      std::vector<Node *> gn(M, (Node *)0);
      for (int k = 0; k < M; k++) gn[k] = dom->getNode(liveTag[t.ext[k]]);
      // the trial state put back afterwards
      const Vector cTrial = c->getTrialDisp();
      std::vector<Vector> gTrial;
      for (int k = 0; k < M; k++) gTrial.push_back(gn[k]->getTrialDisp());
      Vector uc(c->getDisp());
      for (int j = 0; j < ndfc; j++) uc(j) += scale * std::sin(1.7 * j + 0.3);
      c->setTrialDisp(uc);
      for (int k = 0; k < M; k++) {
        Vector ug(nd);
        for (int d = 0; d < nd; d++) {
          const int j = ndfc + nd * k + d;
          ug(d) = scale * std::sin(1.7 * j + 0.3);
        }
        gn[k]->setTrialDisp(ug);
      }
      const Vector &P = e->getResistingForce();
      const Matrix &K = e->getTangentStiff();
      out.push_back(t.fe);
      out.push_back(ndfc);
      out.push_back(M);
      for (int k = 0; k < M; k++) out.push_back((double)eng.grid.publicId(t.ext[k]));
      for (int k = 0; k < M; k++)
        for (int d = 0; d < nd; d++) out.push_back(t.N[nd * k + d]);
      for (int d = 0; d < nd; d++) out.push_back(t.g0[d]);
      out.push_back(t.st.K);
      for (int d = 0; d < nd; d++) out.push_back(t.st.s[d]);
      for (int d = 0; d < nd; d++) out.push_back(t.st.lam[d]);
      for (int i = 0; i < nr; i++) out.push_back(P(i));
      for (int i = 0; i < nr; i++)
        for (int j = 0; j < nr; j++) out.push_back(K(i, j));
      c->setTrialDisp(cTrial);
      for (int k = 0; k < M; k++) gn[k]->setTrialDisp(gTrial[k]);
    }
  }
  inStep = false;
  armedWindow = false;
  return 0;
}
