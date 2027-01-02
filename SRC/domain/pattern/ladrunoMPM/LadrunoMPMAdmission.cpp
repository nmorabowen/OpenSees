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
// LadrunoMPMAdmission -- no `mpm` setting is ignored without a word (WP-1435;
// Ladruno_implementation/1435_mpm_refuse_or_honour.md). This file holds:
//
//  - settingsAdmission: THE table of settings against the seven step drivers. `mpm analyze` reads
//    it in all of them before anything moves (R2, R3, R5). A driver that cannot honour a setting
//    REFUSES when ignoring it changes the problem the user asked for: loads, motions, boundary
//    conditions, damping in a dynamic run, initial state. It WARNS, once per epoch, and goes on when
//    the setting is a numerical control that only other drivers read: decks set those once and then
//    change stage or driver (ruling P, 2026-12-23). The guide's "Settings by mode" renders the same
//    table: change both.
//  - stepAdmission: what depends on where the material is, before each step: a gridvel box, a
//    traction, a plate or a pfix away from the particles (R4, R7, R8). Warnings once per epoch;
//    one refusal, a load that does not reach the material.
//  - setTie, tiedFace, tieMessages, tieStepCheck: `mpm tie` (#1669), what it refuses, and whether the two
//    sides that it makes one carry one and the same soil.
//  - warnSettings: the table's warnings, after every refusal has passed. (R9, a warning about every
//    contact row, went with WP-319's contact normal.)
//  - the seeding report of `mpm body` (R6).
//
// No numerics here: nothing in this file writes the particle or the grid state.

#include "LadrunoMPMPattern.h"
#include "LadrunoMPMFaceLoad.h"

#include <Domain.h>
#include <LoadPattern.h>
#include <LoadPatternIter.h>
#include <OPS_Globals.h>
#include <OPS_Stream.h>
#include <classTags.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace {

const char *faceName(int f)
{
  static const char *names[6] = {"xmin", "xmax", "ymin", "ymax", "zmin", "zmax"};
  return (f >= 0 && f < 6) ? names[f] : "?";
}

std::string num(double x)
{
  char b[40];
  snprintf(b, sizeof(b), "%.4g", x);
  return b;
}

// A coordinate that the user must be able to type again
std::string coord(double x)
{
  char b[40];
  snprintf(b, sizeof(b), "%.9g", x);
  return b;
}

// #1669, `mpm tie`: how unequal the two sides may be (measured for #1669: the error of the settlement follows the
// step in parts of the depth of the soil, not in cells)
const double TIE_TOL = 1e-6;              // in h: round-off of a height or of a gap
const double TIE_GAP = 0.25;              // in h: particles that are irregular by 20 % of their spacing leave 0.15
const double TIE_STEP_SILENT = 0.001;     // in depths of the soil
const double TIE_STEP_MAX = 0.05;         // in depths of the soil, and never more than one cell
const double TIE_LAYER = 0.10;            // of the mass of a row of cells

// The surface may sit a little off the face (settlement, a coarse lattice) before it matters
const double FAR_GAP = 0.25;              // in h (R7, R8)
const double GAP_TOL = 1.0 + 1e-6;
const double LOST_MAX = 0.01;             // R7: at least 99 % of the load must land

}  // namespace

// ---------------------------------------------------------------------------
//  The settings table
// ---------------------------------------------------------------------------
unsigned
LadrunoMPMPattern::driverNow(void) const
{
  if (theMode == MODE_EXPLICIT) {
    if (routeSOn()) return DRV_S;
    return eng.contact.empty() ? DRV_F : DRV_FC;
  }
  const bool qs = theMode == MODE_QUASISTATIC;
  if (useMatrixFree) return qs ? DRV_MFQ : DRV_MF;
  return qs ? DRV_AQ : DRV_A;
}

std::string
LadrunoMPMPattern::driverNames(unsigned mask)
{
  static const char *names[7] = {"explicit", "explicit with contact", "route S", "assembled implicit",
                                 "assembled quasiStatic", "matrix-free implicit", "matrix-free quasiStatic"};
  std::string s;
  for (int k = 0; k < 7; k++)
    if (mask & (1u << k)) s += (s.empty() ? "" : ", ") + std::string(names[k]);
  return s;
}

std::string
LadrunoMPMPattern::noSuchBody(int body) const
{
  if (std::find(eng.P.body.begin(), eng.P.body.end(), body) != eng.P.body.end()) return "";
  const std::set<int> have(eng.P.body.begin(), eng.P.body.end());
  std::string s = "body " + std::to_string(body) + " has no particle (seed, add or load the body first)";
  if (have.empty()) return s + "; no body has any yet";
  s += "; bodies with particles:";
  int k = 0;
  for (int b : have) {
    if (++k > 12) { s += " ..."; break; }
    s += " " + std::to_string(b);
  }
  return s;
}

std::string
LadrunoMPMPattern::boxText(const double *lo, const double *hi, int nd)
{
  std::string s = "box (";
  for (int d = 0; d < nd; d++) s += (d ? ", " : "") + num(lo[d]);
  s += ") to (";
  for (int d = 0; d < nd; d++) s += (d ? ", " : "") + num(hi[d]);
  return s + ")";
}

std::string
LadrunoMPMPattern::emptyGridVel(const GridVel &g) const
{
  int i0[3], i1[3];
  if (g.timed() || ladruno_mpm::gridBoxNodes(eng.grid, g.lo, g.hi, i0, i1)) return "";
  return "`mpm gridvel` '" + g.name + "' prescribes nothing: its " + boxText(g.lo, g.hi, eng.ndm()) +
         " holds no grid node (h = " + num(eng.grid.h) + "); widen the box so that it crosses a"
         " grid line on every axis";
}

// "" or the first setting that driver `drv` (one bit) refuses. `ignored`, when given, takes the
// controls that drv does not read and goes on without: (setting, text). Values equal to the default
// are not a setting. Mutant ADMSKIP answers "" and lists nothing.
std::string
LadrunoMPMPattern::settingsAdmission(unsigned drv,
                                     std::vector<std::pair<std::string, std::string>> *ignored)
{
  if (LADRUNO_MUTATE_MPM == ladruno_mpm::MUT_A_SKIP) return "";
  const unsigned EXPLICIT = DRV_F | DRV_FC | DRV_S, ASSEMBLED = DRV_A | DRV_AQ, FREE = DRV_MF | DRV_MFQ;
  const unsigned QS = DRV_AQ | DRV_MFQ, ALL = EXPLICIT | ASSEMBLED | FREE;
  const bool tp = anyTwoPhase(), plate = anyPlate(), S = drv == DRV_S;
  const ladruno_mpm::Params def;
  std::string out;
  // A plate, pfix or a traction selects route S on a dry model too: name what the user has, not the driver
  const std::string run = (S && !tp) ? "explicit and no body is two-phase (a plate, pfix or a traction puts it"
                                       " in route S)" : driverNames(drv);
  // One row: the setting, is it given, the drivers that honour it, the drivers that ignore it with a
  // warning (every other one refuses), why not here, and what it needs when nobody honours it as given.
  auto row = [&](const char *setting, bool given, unsigned honoured, unsigned warned,
                 const std::string &why, const std::string &needs = "no MPM driver honours it") {
    if (!out.empty() || !given || (honoured & drv) != 0u) return;
    const std::string who = honoured != 0u ? "honoured by: " + driverNames(honoured) : needs;
    if ((warned & drv) == 0u)
      out = setting + why + ". This run is " + run + "; " + who;
    else if (ignored != 0)
      ignored->emplace_back(setting, setting + why + ". This driver (" + driverNames(drv) +
                                         ") does not read it and goes on without it; " + who);
  };
  const std::string none = " has no effect in this run";

  for (const auto &kv : twoPhase) {                        // R5: a typo here used to run dry
    const std::string why = noSuchBody(kv.first);
    if (!why.empty()) return "`mpm twoPhase`: " + why;
  }
  for (const GridVel &g : gridVels) {                      // R4: a pack written before WP-1435
    const std::string why = emptyGridVel(g);
    if (!why.empty()) return why;
  }
  const std::string noContact = " is mode F only: there is no implicit contact (ADR 232 §9). In mode A `mpm seam`"
                                " ties FE nodes to the particles; it does not slide or open";
  row("`mpm contact`", !eng.contact.empty(), DRV_FC, 0u,
      S ? " is refused with a two-phase body, a plate, pfix or a traction in route S"
          " (the u-p step carries one velocity field)"
        : noContact);
  bool wall = false;
  for (int f = 0; f < 6; f++) wall = wall || eng.fc.wallMu[f] >= 0.0;
  // #1669. Single-phase soil with any solver is built; the rest is refused, and not solved wrongly
  const bool tie = eng.grid.tied != 0u;
  bool anyPfix = false;
  for (int f = 0; f < 6; f++) anyPfix = anyPfix || eng.fc.pfixOn[f];
  const std::string tieNeeds = "every driver honours `mpm tie` on single-phase bodies without contact, plates and"
                               " tractions";
  row("`mpm tie`", tie && !eng.contact.empty(), 0u, 0u, " is not built for `mpm contact` yet", tieNeeds);
  row("`mpm tie`", tie && (tp || plate || !tractions.empty() || anyPfix), 0u, 0u,
      " is not built for two-phase bodies, plates and tractions yet", tieNeeds);
  row("`mpm tie`", tie && !seamRows.empty(), 0u, 0u,
      " is refused with `mpm seam`: the seam does not look for particles across a tied side", tieNeeds);
  row("`mpm tie`", tie && (drv & FREE) != 0u && mfCfg.twoLevel, 0u, 0u,
      " is not built for `-precond twoLevel`; use `-precond block`, with `-krylov 150` for the weight", tieNeeds);
  // The spring is added once per node that a particle reaches, and on one cell these nodes are one
  row("`mpm tie`", tie && (drv & (ASSEMBLED | FREE)) != 0u && ghostGamma >= 0.0 && eng.grid.oneCell() != 0u, 0u, 0u,
      " on one cell is refused with `mpm emptyNodes ghost`: the springs would be weaker than in a longer model",
      "use `mpm emptyNodes renormalize` (the default) or `exclude`");
  if (tie && out.empty())
    for (const GridVel &g : gridVels)
      for (int d = 0; d < eng.ndm(); d++) {
        bool grad = false;
        for (int a = 0; a < eng.ndm(); a++) grad = grad || g.L[eng.ndm() * a + d] != 0.0;
        row(("`mpm tie " + tieAxes(1u << d) + "`").c_str(), eng.grid.isTied(d) && g.affine && grad, 0u, 0u,
            ": gridvel '" + g.name + "' has another velocity at " + faceName(2 * d) + " than at " +
                faceName(2 * d + 1) + ", and they are one side",
            "give it a velocity that does not change along " + tieAxes(1u << d));
      }
  row("`mpm wall`", wall, DRV_F | DRV_FC, 0u,
      S ? " is refused with a two-phase body, a plate or a traction in route S (interface §7a Q4: a"
          " conditional wall has no fixed M^-1)"
        : noContact);
  // WP-232n (tests/mpm_seam_interface.md §4.2, walls 1 and 2, whose words these are). What a tie row
  // needs of the assembled step is seamAdmission.
  const bool mf = (drv & FREE) != 0u;
  const std::string seam = seamRows.empty() ? std::string() : seamRows.front()->name;
  row(mf ? "matrixFree implicit mode" : "`mpm seam`", !seamRows.empty(), ASSEMBLED, 0u,
      mf ? " has no FE-MPM seam (seam row '" + seam + "'); use default direct mode A for coupled FE-MPM"
         : " is mode A only: mode F has no FE-MPM seam (ADR 232 §9 phase 8, 232n wall 1); row '" + seam + "'");
  row("`mpm damping local`", eng.par.damping != 0.0, EXPLICIT, 0u, " is mode F only");
  row("`mpm antiLocking fbar`", eng.par.antiLocking != 0 && (S || tp || plate), 0u, 0u,
      S ? " is refused with a two-phase body, a plate, pfix or a traction in route S (no tested composition"
          " with the u-p step; interface P7 (5))"
        : " is refused with a two-phase body or a plate (no tested composition with the u-p coupling; interface"
          " P7 (5))",
      "every driver but route S honours it on single-phase bodies with no plate");
  std::string quake, h5drm, oldDrm;
  if (Domain *dom = this->getDomain()) {
    LoadPatternIter &pats = dom->getLoadPatterns();
    while (LoadPattern *pat = pats()) {
      const int ct = pat->getClassTag();
      const std::string tag = " " + std::to_string(pat->getTag()) + "`";
      if (quake.empty() && ct == PATTERN_TAG_UniformExcitation) quake = "`pattern UniformExcitation" + tag;
      if (quake.empty() && ct == PATTERN_TAG_MultiSupportPattern) quake = "`pattern MultipleSupport" + tag;
      if (ct == PATTERN_TAG_H5DRM) h5drm = "`pattern H5DRM" + tag;
      if (ct == PATTERN_TAG_DRMLoadPattern) oldDrm = "`pattern DRMLoadPattern" + tag;
    }
  }
  const std::string useBase = "use `mpm baseAcceleration <x|y|z> <tsTag>`";
  // #1639: a `-free` row of `mpm seam` ties nothing
  bool tied = false;
  for (const auto &r : seamRows) tied = tied || r->kind == 0;
  const std::string drmNeeds = "a tie row of `mpm seam` in mode implicit with the assembled solver";
  row(quake.c_str(), !quake.empty(), 0u, 0u, " does not act on the particles",
      "no MPM driver honours a ground-motion pattern; " +
          (seamRows.empty() ? useBase : "beside finite elements use `pattern H5DRM`, which needs " + drmNeeds));
  // The domain reduction patterns load the nodes of finite elements. With a tie row (assembled drivers only: the row of
  // the seam above) these nodes are solved with the particles, so H5DRM shakes both. The older pattern was never tried
  const std::string feOnly = " loads the nodes of finite elements only, and nothing ties the particles to them";
  row(h5drm.c_str(), !h5drm.empty(), tied ? DRV_A : 0u, 0u,
      tied ? std::string(" is a motion in time, and a quasi-static step has no inertia") : feOnly,
      "it needs " + drmNeeds + ". Without finite elements " + useBase);
  row(oldDrm.c_str(), !oldDrm.empty(), 0u, 0u, tied ? std::string(" was never tested with `mpm seam`") : feOnly,
      "no MPM driver honours it; use `pattern H5DRM` with `mpm seam`, or `mpm baseAcceleration <x|y|z> <tsTag>`");
  // #1639: the base acceleration. The next two depend on the model, not on the driver
  row("`mpm baseAcceleration`", !baseRows.empty(), ALL & ~QS, 0u,
      " has no meaning in mode quasiStatic: its pseudo time would run through the record. For a pseudo-static force"
      " use `mpm gravity`");
  if (out.empty() && !baseRows.empty()) {
    std::string fe;
    if (!seamRows.empty()) fe = "seam row '" + seam + "'";
    else if (this->domainHasFreeDOF(fe)) fe = "free FE DOF: " + fe;
    if (!fe.empty())
      out = "`mpm baseAcceleration` acts on the particles only; the FE nodes would not be shaken (" + fe + ")";
    else if (tp && ladruno_mpm::isBSpline(eng.par.basis))   // pi is stored per unit load factor (buildPSup)
      out = "`mpm baseAcceleration`: the image pressure of a B-spline face does not follow the base motion; use"
            " gimp or linear";
  }
  bool anyForce = false;
  for (double f : pforce) anyForce = anyForce || f != 0.0;
  row("`mpm pforce`", anyForce, ASSEMBLED | FREE, 0u,
      " is mode A only: the explicit engine has no particle point force (#1109)");
  // Rayleigh damping is physics in a dynamic run; in a static step it has nothing to act on
  const std::string noRates = (drv & QS) ? none + " (a quasi-static step has no rates)" : none;
  row("`mpm rayleigh` alphaM", rayAlphaM != 0.0, DRV_A | DRV_MF, QS, noRates);
  row("`mpm rayleigh` betaK", rayBetaK != 0.0, DRV_A, QS, noRates);
  row("`mpm emptyNodes`", ghostGamma != EMPTY_RENORMALIZE, ASSEMBLED | FREE, EXPLICIT,
      none + " (it treats the light nodes of an implicit system)");
  row("`mpm cut`", cutFactor != 2.0 || maxCutCount != 4, ASSEMBLED | FREE, EXPLICIT,
      none + " (the explicit step is refused, never cut)");
  row("`mpm solver matrixFree`", useMatrixFree, FREE, EXPLICIT,
      none + " (it belongs to `mpm mode implicit | quasiStatic`; `mpm solver direct` clears it)");
  const ladruno_mpm::MFConfig mfDef;
  row("`mpm solver matrixFree -newmark`",
      useMatrixFree && mfCfg.newmarkExplicit &&
          (mfCfg.newmarkGamma != mfDef.newmarkGamma || mfCfg.newmarkBeta != mfDef.newmarkBeta),
      DRV_MF, EXPLICIT | QS, noRates);
  // WP-1483. Its own options (-coarseAfter, -coarseIncrements) are refused at the command without it
  row("`mpm solver matrixFree -precond twoLevel`", useMatrixFree && mfCfg.twoLevel, FREE, EXPLICIT,
      none + " (the explicit step solves no linear system)");
  // WP-318: which matrix Newton uses. `mpm kinematics small` has one matrix, `-jvp fd` none
  const bool oneMatrix = eng.par.smallKin != 0, noMatrix = mf && !mfCfg.useExactTangent;
  row("`mpm tangent reduced`", !tangentFull, oneMatrix ? 0u : noMatrix ? ASSEMBLED : ASSEMBLED | FREE, ALL,
      none + (oneMatrix ? " (`mpm kinematics small` has one matrix)"
              : noMatrix ? " (`mpm solver matrixFree -jvp fd` builds no matrix)"
                         : " (the explicit step has no matrix)"),
      "it needs `mpm kinematics hypo` and mode implicit or quasiStatic");
  row("`mpm flip`", eng.par.flip != def.flip, ALL & ~QS, QS, none + " (a quasi-static step has no velocity)");
  row("`mpm safety`", eng.par.safety != def.safety, EXPLICIT, ASSEMBLED | FREE,
      none + " (it scales the explicit step limit)");
  row("`mpm tagBase`", tagBaseUser, ASSEMBLED, EXPLICIT | FREE,
      none + " (only the assembled drivers make nodes and elements)");
  if (!stepped) {                                          // the initial conditions of this epoch
    bool vel = false, acc = false, pore = false;
    for (double v : eng.P.v) vel = vel || v != 0.0;
    for (double a : eng.P.a) acc = acc || a != 0.0;
    for (int p = 0; p < eng.P.size() && !pore; p++)
      pore = !isTwoPhaseParticle(p) && (eng.P.pw[p] != 0.0 || eng.P.pwd[p] != 0.0 || eng.P.pwdd[p] != 0.0);
    row("an initial velocity (`mpm velocity`, `particleVelocity`, `particle -v`, a loaded set)", vel, ALL & ~QS, 0u,
        none + " (a quasi-static step has no velocity; `mpm velocity <body> uniform 0 ..` clears it)");
    row("`mpm particleAcceleration`", acc, DRV_A | DRV_MF, 0u, none);
    row("an initial pore pressure (`mpm porePressure`, `particlePressure`)", pore, 0u, 0u,
        none + ": a particle of a single-phase body carries it", "it needs `mpm twoPhase` on that body");
  }
  // `mpm opening closed` (WP-320) has no row: every driver honours it, and openingGuard refuses the
  // materials that cannot
  row("`mpm twoPhase`", tp, DRV_S | DRV_A, 0u,
      (drv & QS) ? ": mode quasiStatic is refused with a two-phase body: a static step has no S or Q^T"
                   " rate terms, so it cannot consolidate (interface P7 (2)); use mode implicit with Newmark"
                 : ": the matrix-free step is single-phase");
  row("`mpm plate`", plate, DRV_S | ASSEMBLED, 0u, ": the matrix-free step has no plate unknown");
  row("`mpm traction`", !tractions.empty(), DRV_S | ASSEMBLED, 0u, ": the matrix-free step has no traction");
  bool pf = false;
  for (int f = 0; f < 6; f++) pf = pf || eng.fc.pfixOn[f];
  const std::string dry = none + " (no body has a pore pressure)";
  row("`mpm pfix`", pf && !tp, 0u, 0u, dry, "it needs a two-phase body (`mpm twoPhase`)");
  const std::string withTp = "honoured by: " + driverNames(DRV_S | DRV_A) + ", on a two-phase body (`mpm twoPhase`)";
  row("`mpm pressureCutoff`", eng.par.pCut != def.pCut && !tp, 0u, ALL, dry, withTp);
  row("`mpm pressureBlend`", eng.par.pBlend != def.pBlend && !tp, 0u, ALL, dry, withTp);
  return out;
}

// ---------------------------------------------------------------------------
//  Warnings, once per epoch (`mpm reset` clears the set)
// ---------------------------------------------------------------------------
void
LadrunoMPMPattern::warnOnce(const std::string &key, const std::string &text)
{
  if (!warnedOnce.insert(key).second) return;
  opserr << "WARNING mpm analyze -- " << text.c_str() << "\n";
}

// At every `mpm analyze` that no admission refused: the controls this driver goes on without.
void
LadrunoMPMPattern::warnSettings(unsigned drv)
{
  std::vector<std::pair<std::string, std::string>> ignored;
  settingsAdmission(drv, &ignored);
  for (const auto &w : ignored) warnOnce(w.first, w.second);
}

// ---------------------------------------------------------------------------
//  Where the material is: before every step
// ---------------------------------------------------------------------------
// The node cutoff of this driver, relative to the largest particle mass. With ghost springs mode A
// keeps every node a particle reaches. Mode A compares weights with it, the explicit drivers masses
// (WP-318): stepAdmission tells the checks which.
double
LadrunoMPMPattern::stepMassCutoff(unsigned drv) const
{
  if (drv & (DRV_F | DRV_FC)) return eng.par.masscut;
  if (drv & DRV_S) return anyTwoPhase() ? std::max(eng.par.masscut, eng.par.pCut) : eng.par.masscut;
  return ghostGamma >= 0.0 ? 0.0 : modeAMassCutoff();
}

// #1639: what a base acceleration means in this model, said at the step [t, t + h] that is about to run: how the
// record is read (one line per axis), then the models that are valid and probably not meant. Once per epoch each.
void
LadrunoMPMPattern::baseMessages(double t, double h)
{
  const int nd = eng.ndm();
  // The base of the model is the face that gravity points to; none without gravity. The sides are the faces that are
  // not across the vertical, which is the last axis then
  int up = nd - 1, base = -1;
  for (int d = nd - 1; d >= 0; d--)
    if (std::fabs(eng.par.gravity[d]) > std::fabs(eng.par.gravity[up])) up = d;
  if (eng.par.gravity[up] != 0.0) base = 2 * up + (eng.par.gravity[up] > 0.0 ? 1 : 0);

  for (const BaseRow &r : baseRows) {
    const int a = r.axis;
    const unsigned bit = 1u << a;
    const std::string x(1, "xyz"[a]);
    // A face holds the axis when it fixes it, when it is a wall with friction, and as a wall across it
    auto wallHolds = [&](int f) { return eng.fc.wallMu[f] > 0.0 || (eng.fc.wallMu[f] >= 0.0 && f / 2 == a); };
    // Only the base decides, never a side: a fixed base with sides that are free to move is a WITHIN record. An
    // absorbing base (#1326) will make it an OUTCROP record
    if (warnedOnce.insert(baseKey("record", a)).second) {
      std::string line = "mpm baseAcceleration " + x + ": ";
      const bool fixes = base >= 0 && (eng.fc.fixMask[base] & bit);
      if (fixes || (base >= 0 && wallHolds(base)))
        line += std::string("read as the motion of the base (WITHIN record), because ") + faceName(base) +
                (fixes ? " fixes " + x : std::string(" is a wall"));
      else
        line += "cannot tell whether the record is an outcrop or a within motion";
      opserr << line.c_str() << "\n";
    }
    // A step earlier than the row's start is not in the record yet, and the round-off of a sum of steps is not a time
    if (!r.entered && t - r.t0 > 1e-6 * h)
      warnOnce(baseKey("time", a), "at t = " + num(t) + " the series on " + x + " is read from its time " +
                                       num(t - r.t0) + " on. If the record begins at 0 of its series, give -start"
                                       " <t>; if the series has a start time of its own, this is right");
    bool held = false;
    for (int f = 0; f < 2 * nd; f++) {
      const bool holds = (eng.fc.fixMask[f] & bit) || wallHolds(f);
      held = held || holds;
      if (holds && f / 2 == a && a != up)
        warnOnce(baseKey(faceName(f), a),
                 std::string(faceName(f)) + " holds the shaking direction " + x + ", so it moves with the base: right for"
                 " a rigid box. If the soil goes on beyond it, the motion near it is wrong, and for motion near the"
                 " frequency of the site also at the centre of a model 10 heights long. For a level site use mpm tie " +
                 x);
    }
    for (const GridVel &g : gridVels) {
      if (!g.affine && (g.freeMask & bit)) continue;
      held = true;
      bool moves = !g.affine && g.v[a] != 0.0;
      for (int j = 0; j < nd; j++) moves = moves || (g.affine && g.L[nd * a + j] != 0.0);
      if (moves)
        warnOnce(baseKey("gridvel", a) + " " + g.name,
                 "gridvel '" + g.name + "' moves " + x + " and so does mpm baseAcceleration: its velocity is relative"
                 " to the moving base");
    }
    if (!held)
      warnOnce(baseKey("held", a), "nothing holds component " + x + ": the model falls as a rigid body relative to the"
                                   " base");
  }
}

// ---------------------------------------------------------------------------
//  #1669: `mpm tie`, two sides that are one
// ---------------------------------------------------------------------------
std::string
LadrunoMPMPattern::tieAxes(unsigned mask)
{
  std::string s;
  for (int d = 0; d < 3; d++)
    if (mask & (1u << d)) s += "xyz"[d];
  return s;
}

std::string
LadrunoMPMPattern::tiedFace(int f) const
{
  const int d = f / 2;
  if (f < 0 || f >= 2 * eng.ndm() || !eng.grid.isTied(d)) return "";
  return std::string(faceName(f)) + " is tied to " + faceName(f ^ 1) + " (mpm tie " + tieAxes(1u << d) +
         "): it is no longer a face. Refused, nothing changed";
}

int
LadrunoMPMPattern::setTie(unsigned mask, std::string &err)
{
  const ladruno_mpm::Grid &G = eng.grid;
  // The epoch: `mpm reset` leaves the output stage of the epoch before open until the next output. The stage: the
  // implicit and static drivers write output 0 before they look at their first step, and the file names the tied sides
  if (stepped || (writer != 0 && writer->stageOpen() && writer->stageEpoch() == epoch)) {
    err = "-- the tie belongs to the model and cannot change after the first step (mpm reset first)";
    return -1;
  }
  if (mask != 0u && ladruno_mpm::isBSpline(eng.par.basis)) {
    err = "-- needs -basis gimp or linear";
    return -1;
  }
  for (int d = 0; d < G.ndm; d++) {
    if (!(mask & (1u << d))) continue;
    const std::string x = tieAxes(1u << d);
    if (G.n[d] == 2 || G.n[d] == 3) {
      err = x + " -- the grid has " + std::to_string(G.n[d]) + " cells along " + x +
            "; a tied axis takes 1 cell, for a level site, or at least 4";
      return -1;
    }
    for (int f = 2 * d; f <= 2 * d + 1; f++) {
      const char *what = eng.fc.fixMask[f] != 0u ? "fix" : eng.fc.wallMu[f] >= 0.0 ? "wall"
                         : eng.fc.pfixOn[f] ? "pfix" : eng.fc.plateOn[f] ? "plate" : 0;
      for (const Traction &t : tractions)
        if (what == 0 && t.face == f) what = "traction";
      if (what == 0) continue;
      err = x + " -- mpm " + what + " acts on " + faceName(f) + ", and a tied side has no face";
      return -1;
    }
  }
  eng.grid.tied = (mask == 0u) ? 0u : (eng.grid.tied | mask);
  eng.mfPrev.clear();                                      // they name grid nodes
  return 0;
}

// Before the first step of an epoch: is the soil at one side the neighbour of the soil at the other? Lines and
// warnings once per epoch; 0, or -1 with the refusal in err. A refusal is not marked as said: it comes again.
//
// The vertical is the untied axis with the largest component of gravity, and the base the face that gravity points to.
// Heights are measured from the base. In 3D every test is made for each column of cells along the other horizontal
// axis, and the worst is reported.
int
LadrunoMPMPattern::tieMessages(std::string &err)
{
  const ladruno_mpm::Grid &G = eng.grid;
  const ladruno_mpm::Particles &P = eng.P;
  const int nd = G.ndm, N = P.size();
  const double h = G.h, inf = std::numeric_limits<double>::infinity();
  auto axis = [](int d) { return tieAxes(1u << d); };
  auto say = [&](const char *key, int d, const std::string &text) {
    warnOnce(std::string("tie ") + key + " " + axis(d), "mpm tie " + axis(d) + ": " + text);
  };

  for (int a = 0; a < nd; a++)
    if (G.isTied(a) && warnedOnce.insert("tie line " + axis(a)).second)
      opserr << "mpm tie " << axis(a).c_str() << ": " << faceName(2 * a) << " and " << faceName(2 * a + 1)
             << " are one side; period " << coord(G.n[a] * h).c_str() << " (" << G.n[a]
             << (G.n[a] == 1 ? " cell" : " cells") << ")\n";
  for (int a = 0; a < nd; a++) {
    if (!G.isTied(a)) continue;
    const double L = G.n[a] * h, lo = G.x0[a], hi = lo + L;
    int worst = -1;
    for (int p = 0; p < N; p++) {
      const double x = P.x[nd * p + a];
      if (!(lo <= x && x <= hi) && (worst < 0 || P.id[p] < P.id[worst])) worst = p;
    }
    if (worst < 0) continue;
    const double x = P.x[nd * worst + a];
    err = "mpm tie " + axis(a) + ": particle " + std::to_string((long long)P.id[worst]) + " starts at " + axis(a) +
          " = " + coord(x) + ", outside the grid (" + coord(lo) + " to " + coord(hi) + "). Place it at " +
          coord(x - L * std::floor((x - lo) / L));
    return -1;
  }

  int up = -1;
  double gTied = 0.0;
  for (int d = nd - 1; d >= 0; d--) {
    const double g = std::fabs(eng.par.gravity[d]);
    if (G.isTied(d)) gTied = std::max(gTied, g);
    else if (up < 0 || g > std::fabs(eng.par.gravity[up])) up = d;
  }
  const double gUp = up < 0 ? 0.0 : eng.par.gravity[up];
  if (gTied > std::fabs(gUp))
    for (int a = 0; a < nd; a++)
      if (G.isTied(a) && std::fabs(eng.par.gravity[a]) == gTied)
        say("gravity", a, "gravity points along a tied axis, so nothing stops the soil");
  if (gUp == 0.0 || N == 0) return 0;

  const bool down = gUp < 0.0;                             // the base is the lower face of the axis
  const int base = 2 * up + (down ? 0 : 1);
  const double face = down ? G.x0[up] : G.x0[up] + G.n[up] * h;
  auto height = [&](double x) { return down ? x - face : face - x; };
  auto half = [&](int p, int d) {                          // `linear` does not read the user's lp
    if (eng.par.basis != ladruno_mpm::BASIS_LINEAR) return P.lp[nd * p + d];
    return 0.5 * std::pow(P.V0[p] / (nd == 2 ? thickness : 1.0), 1.0 / nd);
  };
  const double tol = TIE_TOL * h;

  for (int a = 0; a < nd; a++) {
    if (!G.isTied(a)) continue;
    const int b = (nd == 3) ? 3 - a - up : -1;             // the other horizontal axis
    const int nb = (b >= 0) ? G.n[b] : 1, nu = G.n[up];
    const double L = G.n[a] * h;

    // ---- the soil, per column of cells along b ----
    std::vector<double> ground[2], bottom[2];              // at the sides: highest and lowest surface, as heights
    for (int s = 0; s < 2; s++) { ground[s].assign(nb, -inf); bottom[s].assign(nb, inf); }
    std::vector<double> first((size_t)nb * nu, inf), last((size_t)nb * nu, -inf);      // extent along a, per row
    std::vector<std::map<int, double>> mass[2];            // at the sides: mass per material, per row
    for (int s = 0; s < 2; s++) mass[s].resize((size_t)nb * nu);
    for (int p = 0; p < N; p++) {
      const double *x = &P.x[nd * p];
      // a particle on a grid line belongs to the cell above it, whatever its last digits, and one on xmax to the first
      const int ca = G.cellOf(a, x[a] + tol);
      const int cb = (b >= 0) ? G.cellOf(b, x[b] + tol) : 0, cu = G.cellOf(up, x[up] + tol);
      const size_t k = (size_t)cb * nu + (down ? cu : nu - 1 - cu);
      const double la = half(p, a), lu = half(p, up), z = height(x[up]);
      first[k] = std::min(first[k], x[a] - la);
      last[k] = std::max(last[k], x[a] + la);
      for (int s = 0; s < 2; s++) {
        if (ca != (s == 0 ? 0 : G.n[a] - 1)) continue;
        ground[s][cb] = std::max(ground[s][cb], z + lu);
        bottom[s][cb] = std::min(bottom[s][cb], z - lu);
        mass[s][k][P.mat[p]] += P.m[p];
      }
    }

    // ---- the ground: one step between the two sides ----
    struct Step { double part = 0.0, d = 0.0, H = 1.0; int high = 1; } most, warn;
    for (int c = 0; c < nb; c++) {                         // part: in parts of the limit, which depends on H
      if (!std::isfinite(ground[0][c]) || !std::isfinite(ground[1][c])) continue;
      Step q;
      q.d = std::fabs(ground[1][c] - ground[0][c]);
      q.H = std::max(ground[0][c] - bottom[0][c], ground[1][c] - bottom[1][c]);
      q.high = ground[1][c] > ground[0][c] ? 1 : 0;
      q.part = q.d / (std::min(h, TIE_STEP_MAX * q.H) + tol);
      if (q.part > most.part) most = q;
      q.part = q.d / (TIE_STEP_SILENT * q.H + tol);
      if (q.part > warn.part) warn = q;
    }
    auto stepText = [&](const Step &q) {
      return std::string("the ground at ") + faceName(2 * a + q.high) + " is " + num(q.d) + " higher than at " +
             faceName(2 * a + 1 - q.high) + " (" + num(100.0 * q.d / q.H) + " % of its thickness";
    };
    if (most.part > 1.0) {
      err = "mpm tie " + axis(a) + ": " + stepText(most) + ", " + num(most.d / h) + " cells), and they are one side:"
            " a step that high in the ground would collapse. Move a structure or a trench along " + axis(a) + " until"
            " level ground is at both sides. For an endless slope keep the surface level and incline mpm gravity";
      return -1;
    }
    if (warn.part > 1.0)
      say("ground", a, stepText(warn) + "). They are one side, so this is a step in the ground, and it spoils the"
                       " settlement (a step of 5 % more than doubles it beside the step). Let the ground come back to"
                       " the same height");

    // ---- the gap between the soil at one side and its copy at the other, in the lowest row of cells that holds soil
    //      and in every row below both grounds; and the layers in these rows ----
    double gap = 0.0, other = TIE_LAYER * (1.0 + 1e-9), less = other;      // other material; less mass
    int otherRow = -1, lessRow = -1, lessSide = 1;
    for (int c = 0; c < nb; c++) {
      const double low = std::min(ground[0][c], ground[1][c]);       // -inf where a side is empty
      bool lowest = true;
      for (int r = 0; r < nu; r++) {
        const size_t k = (size_t)c * nu + r;
        if (first[k] > last[k]) continue;
        const bool below = (r + 1) * h <= low + tol;
        if (lowest || below) gap = std::max(gap, first[k] + L - last[k]);
        lowest = false;
        if (!below) continue;
        double m[2] = {0.0, 0.0}, part = 0.0, share = 0.0;
        for (int s = 0; s < 2; s++)
          for (const auto &q : mass[s][k]) m[s] += q.second;
        const double heavy = std::max(m[0], m[1]), lack = heavy > 0.0 ? std::fabs(m[1] - m[0]) / heavy : 0.0;
        for (int s = 0; s < 2; s++)                          // the part of a material that one side has over the other
          for (const auto &q : mass[s][k]) {
            const auto it = mass[1 - s][k].find(q.first);
            const double there = it == mass[1 - s][k].end() ? 0.0 : it->second;
            part = std::max(part, (q.second - there) / heavy);
            if (m[1 - s] > 0.0) share = std::max(share, q.second / m[s] - there / m[1 - s]);
          }
        // with the same materials in the same shares it is no layer, only less mass
        if (lack > TIE_LAYER * (1.0 + 1e-9) && share <= TIE_LAYER) {
          if (lack > less + 1e-9) { less = lack; lessRow = r; lessSide = m[1] < m[0] ? 1 : 0; }
        } else if (part > other + 1e-9) { other = part; otherRow = r; }
      }
    }
    if (gap > TIE_GAP * h + tol)
      say("gap", a, "a gap of " + num(gap) + " (" + num(gap / h) + " h) stays between the soil at " +
                        faceName(2 * a + 1) + " and its copy at " + faceName(2 * a) + ", so the sides are free there and"
                        " a level site settles wrongly. Give the grid the length of the soil");
    auto between = [&](int r) {
      const double z0 = face + (down ? r * h : -(r + 1) * h);
      return "between heights " + num(z0) + " and " + num(z0 + h) + " the soil at ";
    };
    if (otherRow >= 0)
      say("layers", a, between(otherRow) + faceName(2 * a) + " and " + faceName(2 * a + 1) + " is not the same. A layer"
                       " that jumps by one cell makes the settlement wrong by half or more, and nothing else will show it");
    if (lessRow >= 0)
      say("mass", a, between(lessRow) + faceName(2 * a + lessSide) + " has " + num(100.0 * less) + " % less mass than at " +
                     faceName(2 * a + 1 - lessSide) + ": a hole, another density, or particles that are unequal or do not"
                     " fit the cells");

    // ---- 3D: the sides that are not tied ----
    if (b < 0 || G.isTied(b)) continue;
    bool held[2];
    for (int s = 0; s < 2; s++) {
      const int f = 2 * b + s;
      held[s] = (eng.fc.fixMask[f] & (1u << b)) != 0u || eng.fc.wallMu[f] >= 0.0;
      for (const GridVel &g : gridVels) {                  // a box over the nodes of the face, not only over its foot
        int i0[3], i1[3];
        if (held[s] || (!g.affine && (g.freeMask & (1u << b))) || !ladruno_mpm::gridBoxNodes(G, g.lo, g.hi, i0, i1))
          continue;
        held[s] = (s == 0 ? i0[b] <= 0 : i1[b] >= G.n[b]) && i1[up] - i0[up] > 1;
      }
      if ((eng.fc.fixMask[f] & (1u << a)) != 0u || eng.fc.wallMu[f] > 0.0)
        say((std::string("holds ") + faceName(f)).c_str(), a,
            std::string(faceName(f)) + " also holds " + axis(a) + ", so the soil cannot move with the wave. Fix only " +
                axis(b) + " there, or tie " + axis(b));
    }
    if (!held[0] || !held[1]) {
      const std::string y0 = faceName(2 * b), y1 = faceName(2 * b + 1), y = axis(b);
      say("open", a, "nothing holds " + (held[1] ? y0 : held[0] ? y1 : y0 + " and " + y1) + ", so level"
                     " ground flows out there. Tie " + y + " too, or fix " + y0 + " " + y + " and " + y1 + " " + y +
                     ". A dam that ends in its own slopes needs neither");
    }
  }
  return 0;
}

// The implicit step that was just accepted: how far did it carry a particle along a tied axis? The box stops a step
// that throws the soil across the grid, and a tied axis has no end. Not a refusal: a body may slide fast.
void
LadrunoMPMPattern::tieStepCheck(void)
{
  const int nd = eng.ndm(), N = eng.P.size();
  if (eng.grid.tied == 0u || (int)tieX.size() != nd * N) return;
  for (int d = 0; d < nd; d++) {
    if (!eng.grid.isTied(d)) continue;
    double most = 0.0;
    for (int p = 0; p < N; p++) most = std::max(most, std::fabs(eng.P.x[nd * p + d] - tieX[nd * p + d]));
    if (most > eng.grid.h)
      warnOnce("tie step " + tieAxes(1u << d),
               "mpm tie " + tieAxes(1u << d) + ": a particle moved " + num(most / eng.grid.h) + " cells along " +
                   tieAxes(1u << d) + " in the step that ended at t = " + num(this->getDomain()->getCurrentTime()) +
                   ". Nothing stops the soil there, or the step is too large");
  }
}

// The step [t, t + h] that starts now. 0, or -1 with the refusal in err; nothing is changed.
int
LadrunoMPMPattern::stepAdmission(double t, double h, unsigned drv, std::string &err)
{
  const ladruno_mpm::Grid &G = eng.grid;
  const int nd = eng.ndm();
  const double hg = G.h, farGap = FAR_GAP * hg * GAP_TOL;
  const double cut = stepMassCutoff(drv);
  const bool weights = (drv & (DRV_F | DRV_FC | DRV_S)) == 0u;

  if (G.tied != 0u) {                                      // #1669
    if (!stepped && tieMessages(err) < 0) {
      if (writer != 0 && writer->stageOpen() && writer->stageEpoch() == epoch)       // the implicit and static drivers
        err += ". Output 0 is already in the file: call mpm reset before you change the soil";
      return -1;
    }
    if (theMode != MODE_EXPLICIT) tieX = eng.P.x;          // tieStepCheck compares with it
  }
  if (!baseRows.empty()) baseMessages(t, h);               // #1639

  // R4: a gridvel box, at its first step
  for (GridVel &g : gridVels) {
    if (g.boxChecked || !g.presentAt(t)) continue;
    g.boxChecked = true;
    double lo[3], hi[3];
    g.boxAt(t, lo, hi);
    int i0[3], i1[3];
    const bool holds = ladruno_mpm::gridBoxNodes(G, lo, hi, i0, i1);
    if (holds && ladruno_mpm::boxHasActiveNode(G, eng.par.basis, eng.fc, eng.P, i0, i1, cut, weights))
      continue;
    const bool moving = g.track >= 0 || g.translate >= 0;
    long count = holds ? 1 : 0;
    for (int d = 0; d < nd; d++) count *= i1[d] - i0[d] + 1;
    warnOnce("gridvel " + g.name,
             "`mpm gridvel` '" + g.name + "', " + boxText(lo, hi, nd) + ": " +
                 (holds ? "none of its " + std::to_string(count) + " grid nodes carries mass"
                        : std::string("it holds no grid node")) +
                 " at its first step (t = " + num(t) + ", h = " + num(hg) + "), so it prescribes nothing" +
                 (moving ? " until the box or the material gets there"
                         : holds ? " until the material gets there"
                                 : "; widen the box so that it crosses a grid line on every axis"));
  }

  // R7: the loads on the grid's faces
  const double lam = driveFactorAt(t + h);
  for (const Traction &tr : tractions) {
    if (ladruno_mpm::isBSpline(eng.par.basis)) break;        // refused by the step itself (P10b)
    if (lam * tr.t[0] == 0.0 && lam * tr.t[1] == 0.0 && lam * tr.t[2] == 0.0) continue;
    const ladruno_mpm::FaceLoad R =
        ladruno_mpm::faceLoad(G, eng.par.basis, eng.P, tr.face, tr.lo, tr.hi, cut, weights, farGap);
    const std::string who = "`mpm traction` '" + tr.name + "' on " + faceName(tr.face) + ", " +
                            boxText(tr.lo, tr.hi, nd);
    if (R.lost > LOST_MAX) {
      err = who + ": only " + num(100.0 * (1.0 - R.lost)) + " % of the load reaches grid"
            " nodes with mass (99 % is required). The load acts on the grid's face: " +
            num(100.0 * R.empty) + " % of the box has no particle in the cells next to it, and " +
            (R.material ? "the material surface is up to " + num(R.gap / hg) + " h (" + num(R.gap) + ") from it"
                        : std::string("there is no material under the box")) +
            ". End the grid at the loaded surface and give the box the extent of the material";
      return -1;
    }
    if (R.empty > 1e-6 || R.lost > 1e-6)
      warnOnce("traction share " + tr.name,
               who + ": " + num(100.0 * R.empty) + " % of its load has no particle in the grid cells next"
               " to the face, and " + num(100.0 * R.lost) + " % reaches no node with mass and is lost"
               " (the nodes at the edge of the material take the rest and are overloaded). Give the box the"
               " extent of the material");
    if (R.gap > farGap)
      warnOnce("traction gap " + tr.name,
               who + ": the material surface is up to " + num(R.gap / hg) + " h (" + num(R.gap) +
               ") from the grid's face, more than 0.25 h over " + num(100.0 * R.gapShare) + " % of the box."
               " The load still acts on the face and strains the particles nearest to it (#1110)");
  }
  for (int f = 0; f < 2 * nd; f++) {
    if (!eng.fc.plateOn[f] || lam * eng.fc.plateF[f] == 0.0) continue;
    double gap = std::numeric_limits<double>::infinity();   // a rigid plate rests on the highest point
    for (int p = 0; p < eng.P.size(); p++)
      gap = std::min(gap, std::max(0.0, ladruno_mpm::faceDistance(G, f, &eng.P.x[nd * p]) -
                                            eng.P.lp[nd * p + f / 2]));
    const std::string who = std::string("`mpm plate` on ") + faceName(f);
    if (!ladruno_mpm::faceReached(G, eng.par.basis, eng.P, f)) {
      err = who + ": 0 % of its load reaches the material (99 % is required). The plate sits on the grid's"
            " face; the material surface is " + num(gap / hg) + " h (" + num(gap) + ") from it. End the"
            " grid at the loaded surface";
      return -1;
    }
    if (gap > farGap)
      warnOnce(who, who + ": the material surface is " + num(gap / hg) + " h (" + num(gap) + ") from the"
                    " grid's face, more than 0.25 h. The plate still acts on the face and strains the"
                    " particles nearest to it (#1110)");
  }

  // R8: pfix drains at the grid's face
  if (anyTwoPhase())
    for (int f = 0; f < 2 * nd; f++) {
      const std::string who = std::string("`mpm pfix` on ") + faceName(f);
      if (!eng.fc.pfixOn[f] || warnedOnce.count(who)) continue;
      const ladruno_mpm::FaceColumns C =
          ladruno_mpm::faceColumns(G, eng.P, f, 0, 0, [this](int p) { return isTwoPhaseParticle(p); });
      double gap = 0.0;
      long columns = 0, deep = 0;
      for (double g : C.gap) {
        if (!std::isfinite(g)) continue;
        columns++;
        gap = std::max(gap, g);
        if (g > farGap) deep++;
      }
      if (deep > 0)
        warnOnce(who, who + ": the pressure is held on the grid's face, but the surface of the two-phase"
                      " body is up to " + num(gap / hg) + " h (" + num(gap) + ") from it, more than 0.25 h"
                      " in " + std::to_string(deep) + " of " + std::to_string(columns) + " grid columns:"
                      " the body does not drain there as the face condition says");
    }
  return 0;
}

// ---------------------------------------------------------------------------
//  R6: what `mpm body` seeded against what it was asked for
// ---------------------------------------------------------------------------
void
LadrunoMPMPattern::reportSeeding(int before, int shape, const double *geom, int ppc, int body) const
{
  const int nd = eng.ndm(), n = eng.P.size() - before;
  const ladruno_mpm::SeedCheck R = ladruno_mpm::seedCheck(eng.grid, eng.P, before, shape, geom, ppc);
  double seeded = 0.0;
  for (int p = before; p < eng.P.size(); p++) seeded += eng.P.V0[p];
  const char *what = (nd == 2) ? "area " : "volume ";
  const std::string who = "WARNING mpm body " + std::to_string(body) + " -- ";
  if (R.clipped || n == 0)
    opserr << who.c_str() << (R.clipped ? "the shape is clipped at the grid's edge: " : "no particle seeded: ")
           << what << num(seeded).c_str() << " seeded (" << n << " particles) of "
           << num(R.requested).c_str() << " requested\n";
  if (R.onOlder > 0)
    opserr << who.c_str() << R.onOlder << " of its " << n << " particles lie closer than half a lattice"
           << " step (" << num(0.5 * eng.grid.h / ppc).c_str() << ") to an older particle: the mass there"
              " is counted twice\n";
}
