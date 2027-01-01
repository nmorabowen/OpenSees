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
// Created: 11/2026
//
// OPS_LadrunoMPM — the `mpm` command (WP-232 slice 1, mode F). One row of
// SRC/interpreter/LadrunoCommandTable.h; the shared entry reads its arguments
// through the elementAPI cursor, so the same code serves Python (opensees.pyd)
// and both Tcl engines (classic Tcl bridges here through
// OPS_ResetInputNoBuilder, the pattern of the WP-127 replay command). It needs
// no engine state: mode F has no Analysis object.
//
// WP-1435: every argument is read or refused. A text comes through `readText`, which refuses an empty
// one; after its last read, and before it applies anything, each sub-command calls `leftover` (one
// check for all). Whether the running mode honours a setting
// is LadrunoMPMAdmission.cpp's table, read by `mpm analyze`.
//
//   mpm grid <tag> -origin <x0..> -h <h> -cells <n..> [-basis gimp|linear|bspline2|bspline3]
//   mpm body <bodyId> box <lo..> <hi..> -ppc <n> -mat <matTag> -rho <rho>
//   mpm body <bodyId> disc <cx> <cy> <R> -ppc ... (2D) | ball <cx> <cy> <cz> <R> ... (3D)
//   mpm particles -file <path>           load a Contract-1 particle set (232a), path as given
//   mpm units <L> <F> <T> [-system <id>]  units Contract 2 carries when no set declared them
//   mpm output <path> [-every N | -dt dt] [-fields F..] [-compress k] [-flush s] | -close
//                                         the .ladruno particle group (232a contract 2)
//   mpm shift <body> <dx..>              translate a seeded body (before the first step)
//   mpm particle <id> <body> <matTag> <rho> <V0> -x <..> -lp <..> [-v <..>] [-s <nv>]
//   mpm velocity <body> uniform <v..> | sine <comp> <axis> <v0> <beta> <xref>
//   mpm stress <body> uniform <nv values> | geostatic <yTop> <rho> <g> <K0>   (2D)
//   mpm fix <face> <components>          face xmin..zmax, components a string over xyz
//   mpm wall <face> <mu>                  stationary Coulomb wall
//   mpm tie <axes> | off                  #1669: the two sides across each axis are one (tied sides), for a
//                                         level site. 1 cell along a tied axis, or 4 and more; before the
//                                         first step; calls add up
//   mpm info tie                          -> ndm numbers, 1 = tied
//   mpm contact <bodyA> <bodyB> -mu <mu> | -clear   WP-232m: a frictional contact row between
//                                         two bodies (mode F; tests/mpm_contact_interface.md)
//   mpm gravity <g..>
//   mpm timeSeries <tsTag>                load factor of the body force (default 1)
//   mpm baseAcceleration <x|y|z> <tsTag> [-factor <f>] [-start <t0>] | off   #1639: the record of an
//                                         earthquake, a = f s(t - t0) along one axis; the model is solved
//                                         in the frame of the base. Not scaled by `mpm timeSeries`, and
//                                         not frozen by `loadConst`
//   mpm info baseAcceleration             -> a per axis, then the base velocity per axis, now
//   mpm damping local <alpha>
//   mpm flip <alphaF> | mpm massCutoff <c> | mpm safety <s>
//   mpm criticalTimeStep                  -> dt_c
//   mpm analyze <nSteps> <dt>             -> 0
//   mpm reset
//   mpm info <numParticles|epoch|time|summary>  summary: [mass, momentum.., max |v|, KE]
//   mpm particleData <field>              -> flat list over particles in storage order;
//        field: id body mat m V0 V x v a lp F R sig sigHat epsHat sig0
//   mpm debug shape <x..> -lp <lp..>      -> [node S dS..]* (interface Q4)
//   mpm debug shape <x..> [-lp <..>] -folded  -> [node (S'_a dS'_a..)_a]* (WP-232i B5, B8)
//   mpm debug shape1d <h> <lp> <r> [-basis b]  -> S dS (default gimp)
//   mpm debug activeNodes                 -> sorted active node ids at the committed state
//   mpm debug injectRefusal | staleRefusal | aborted   W17 test hooks (a refusal at the next
//                                         particle commit; a stale WP-99 count; the abort latch)
//   mpm debug threads                     -> [transfer-loop threads, material-loop threads] of the
//                                         last mode-F step (WP-253; 1 1 when serial)
//   mpm debug failTrial|failCommit <id ..> | off   WP-253: those particles' trial fails / commit
//                                         refuses at every step, until off
//   mpm debug quietSpan                   -> 1 when the OpenMP quiet span can act (libiomp)
//   mpm debug contact [rows | nodes | grid | record on|off]   WP-232m: the 22 contact tallies,
//                                         the rows, the last attempt's C0 dumps (§7)
//
// Mode A (WP-232f, tests/mpm_implicit_interface.md §5):
//   mpm mode explicit|implicit|quasiStatic [-matrixFree]
//   mpm solver direct | matrixFree [-tol t] [-maxIter n] [-krylov m] [-restarts r] [-newmark g b]
//                                         [-jvp tangent|fd] [-precond block|diag]   (WP-298)
//                                         [-precond twoLevel [-coarseIncrements 0|1] [-coarseAfter n]]   (WP-1483)
//   mpm gridvel <name> box <lo..> <hi..> v <value|free ..> [start <t0>] [track <axis>]
//   mpm condForce <name>                  -> ndm doubles at the last accepted step
//   mpm pforce <body> box <lo..> <hi..> <f..>   -> count
//   mpm emptyNodes exclude | renormalize | ghost <gamma>
//   mpm cut <factor> <maxCuts>  |  mpm tagBase <nodeBase> <eleBase>  |  mpm rayleigh <alphaM> <betaK>
//   mpm tangent full|reduced             the particle matrix under `kinematics hypo` (WP-318): the
//                                         derivative of the force (default), or the first-order one
//                                         before WP-318; for the same accepted steps the converged
//                                         answer is the same (compare `mpm info dtHistory`)
//   mpm info g2p|acceptedSteps|retries|domainChanges|connectivityChanges|gridNodes|mode
//   mpm info tangent                      -> 1 full, 0 reduced
//   mpm info dtHistory | gridNodeTags     -> lists
//   mpm info matrixFree                   -> 1 when `mpm solver matrixFree` is set
//   mpm info mfNewtonIters|mfKrylovIters|mfResEvals|mfMatVecs|mfFdFallbacks|mfNonMonotone
//                                         work of the matrix-free solver in this epoch (WP-298), the
//                                         attempts that failed included (#1590)
//   mpm info mfCoarseBuilds|mfCoarseFallbacks|mfCoarseDofs   those of `-precond twoLevel` (WP-1483)
//   mpm info mfWallP2GUs|mfWallResUs|mfWallMatVecUs|mfWallCoarseUs   wall times, microseconds
//   mpm info failDump                     -> 1 while `mpm debug failDump` is on, for every host (WP-249)
//   mpm debug failAttempt <k> [<attempts>] [afterTrial] | reseed default|always|skip
//   mpm debug tangentCheck <scale> <eps> [-antiLocking off|fbar] | failDump <path> [<k>] | off
//   mpm debug packVersion <v>             the restart layout of the next save only
//   mpm debug matrixFreeConfig | restoreProbe | coarseCheck [0|1] | trialStateless <p> <strainScale>
// WP-232j (tests/mpm_antilocking_interface.md):
//   mpm antiLocking off|fbar              the cell-centre F-bar, both modes; fixed for an epoch
//   mpm info antiLocking                  -> 0 off, 1 fbar
//   mpm info antiLockingCounts            -> [averaged, fallback] particle-steps of this epoch
//   mpm particleData antiLocking          0 off, 1 averaged, 2 fallback, at the last accepted step
//   mpm debug affineCheck <A: ndm*ndm> <b: ndm>
// WP-232k (tests/mpm_soil_interface.md):
//   mpm stage <matTag> <s>                the one stage walk over every particle material of
//                                         the tag (SANISAND 0/1, HS 0/1, DruckerPrager 0/1/2);
//                                         s goes through unchanged (D7-D9)
//   mpm gridvel ... [translate <axis>] [profile <t0> <Tr> <t1>]   (D17; mode F too, D18)
//   mpm gridvel <name> box <lo..> <hi..> affine <L: ndm*ndm> ref <x..> | mpm gridvel <name> setAffine <L>
//   mpm particleData sigZZ                sigma_zz per particle (D16)
//   mpm particleResponse [-size] <response>   a material response per particle, flat (D16)
//   mpm info materials                    [tag classTag scheme implex stage count] per tag
// WP-232l (tests/mpm_twophase_interface.md):
//   mpm twoPhase <body> -Kf <Kf> -poro <n> -rhoF <rhoF> (-perm <k..> | -permH <k..> -gammaW <gw>)
//                       [-alpha <a>] [-Ks <Ks>] [-stab auto [<a0>] | off | <alpha>]
//                       [-fluidBody <b..>] [-dynSeepage off]
//   mpm kinematics hypo|small
//   mpm pfix <face> <p0> | plate <face> <F> | traction <name> <face> <lo..> <hi..> <t..>
//   mpm porePressure <body> uniform <p>   the initial pore pressure of a body
//   mpm particlePressure <N or 3N values> | particleAcceleration <ndm*N values>   storage order
//   mpm pressureCutoff <c> | mpm pressureBlend <alpha_p>
//   mpm criticalTimeStep drainedPencil|undrainedPencil
//   mpm info twoPhase <body>              -> [route, constants, alpha_st, pressureCutoff, max |pi_perp|]
//   mpm info gridPressure                 -> [id, p, p^] per node of route S's last step
//   mpm particleData p | pd | pdd         the pore pressure and its rates
//   mpm debug assemble <path> <dt> | particleBlocks <p> <path> <s_u> <s_p> <s_v> <s_pd> <s_a> <s_pdd>
//   mpm debug routeSLimit on|off
// WP-232n (tests/mpm_seam_interface.md):
//   mpm seam <name> -nodes <tag..> [-dofs <d..>] [-k auto [-alpha <a>] | -k <K>] [-enforce penalty|al]
//                                         ties FE nodes to the particles (assembled mode A only)
//   mpm seam <name> -nodes <tag..> -free  FE nodes inside the particles that stay untied
//   mpm seam <name> -remove
//   mpm debug seam [ties]                 -> the 19 tallies of the last accepted step, then one value per
//                                         tie row | `ties`: the state and the grid nodes of each tie
//   mpm debug seamCheck <scale>           the N0 hook
// WP-232i (tests/mpm_bspline_interface.md):
//   mpm info basis                        -> 0 gimp, 1 linear, 2 bspline2, 3 bspline3
//   mpm particleBodyForce <ndm*N doubles> | -clear   body force per unit mass, storage order,
//                                         not scaled by the load factor (B11)
//   mpm particleVelocity <ndm*N doubles>  initial velocity, storage order (B12)
// WP-320 (Ladruno_implementation/320_mpm_opening_memory.md):
//   mpm opening off|closed                closed: a DruckerPrager particle that opens at its tension
//                                         cut-off keeps the opening as a gap and closes it before it
//                                         builds pressure. Fixed at the first step of an epoch. While such
//                                         a particle is open, `mpm stage` refuses its elastic stages (0, 1)
//   mpm info opening                      -> 0 off, 1 closed
//   mpm info volume                       -> [sum V, sum V e^-g (the solid volume), particles with a
//                                         gap, largest gap]
//   mpm particleData opening              the committed gap g per particle, 0 where there is none
//   mpm particleResponse opening          [g, kind, fraction] per DruckerPrager particle: 0 elastic,
//                                         1 cone, 2 entry, 3 open, 4 closing elastic, 5 closing on
//                                         the cone; [0, -1, 0] with the switch off
// `mpm analyze` in mode A needs the user's analysis: the engine bridges hand it
// in through OPS_LadrunoMPMWithAnalysis (classic Tcl: commands.cpp; Python /
// DL Tcl: OPS_LadrunoMPMDL in OpenSeesCommands.cpp).
//
// Refused in OpenSeesSP / OpenSeesMP (ADR 232 §5.1, v1).

#include "LadrunoMPMPattern.h"

#include <Domain.h>
#include <LoadPattern.h>
#include <TimeSeries.h>
#include <elementAPI.h>
#include <LadrunoThreads.h>
#include <OPS_Globals.h>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string.h>
#include <string>
#include <vector>

extern TimeSeries *OPS_getTimeSeries(int tag);

namespace {

// The analysis of the engine whose bridge is running this command (WP-232f).
const LadrunoMPMAnalysisRefs *g_refs = 0;

int fail(const std::string &msg)
{
  opserr << "WARNING mpm " << msg.c_str() << "\n";
  return -1;
}

bool readDoubles(int n, double *out)
{
  if (OPS_GetNumRemainingInputArgs() < n) return false;
  int num = n;
  return OPS_GetDoubleInput(&num, out) == 0;
}

// WP-1435 (R1): the arguments of the running command, its sub-command name included.
int g_nArgs = 0;

// The next argument when it is a text, 0 when it is not: OPS_GetString answers a placeholder for a
// Python argument that is no str. The only call of it in the `mpm` sources; commands use readText.
const char *textOrNull()
{
  const char *s = OPS_GetString();
  return (s != 0 && strcmp(s, "Invalid String Input!") != 0) ? s : 0;
}

// The next argument as text, "" when none is left: a Python number comes back as it was typed, never
// as the placeholder (firstUnreadable has refused every other object). For readText, and for the two
// functions that quote the command; a sub-command reads its texts with readText.
std::string nextText()
{
  if (OPS_GetNumRemainingInputArgs() < 1) return std::string();
  if (const char *s = textOrNull()) return s;
  char buf[64] = {0};
  OPS_ResetCurrentInputArg(-1);
  OPS_GetStringFromAll(buf, (int)sizeof(buf) - 1);     // an int as "%d", a float as "%.20f"
  const bool decimals = strlen(buf) > 11;
  OPS_ResetCurrentInputArg(-1);
  double v = 0.0;                        // read as a number: that text cuts 1e-30 and a long int
  if (!readDoubles(1, &v)) return std::string();
  snprintf(buf, sizeof(buf), "%.15g", v);
  if (std::strtod(buf, 0) != v) snprintf(buf, sizeof(buf), "%.17g", v);
  std::string t = buf;
  if (decimals && t.find_first_of(".en") == std::string::npos) t += ".0";
  return t;
}

// The position of the first argument that is neither a text nor a number, 0 when there is none:
// Python also hands over None, a list or a path object. The cursor stays where it is.
int firstUnreadable()
{
  const int n = OPS_GetNumRemainingInputArgs();
  int bad = 0;
  for (int i = 1; i <= n && bad == 0; i++) {
    if (textOrNull() != 0) continue;
    OPS_ResetCurrentInputArg(-1);
    double v;
    if (!readDoubles(1, &v)) bad = i;
  }
  const int moved = n - OPS_GetNumRemainingInputArgs();
  if (moved > 0) OPS_ResetCurrentInputArg(-moved);
  return bad;
}

// The arguments not read yet; the cursor stays where it is.
std::vector<std::string> peekRest()
{
  std::vector<std::string> v;
  const int n = OPS_GetNumRemainingInputArgs();
  for (int i = 0; i < n; i++) v.push_back(nextText());
  const int moved = n - OPS_GetNumRemainingInputArgs();
  if (moved > 0) OPS_ResetCurrentInputArg(-moved);
  return v;
}

bool blank(const std::string &t) { return t.find_first_not_of(" \t\r\n") == std::string::npos; }

std::string joinArgs(const std::vector<std::string> &a, size_t from, size_t to)
{
  std::string s;
  for (size_t i = from; i < to && i < a.size(); i++) {
    if (i - from == 24) { s += " ..."; break; }       // a particle list can be long
    s += (i > from ? " " : "") + (blank(a[i]) ? "\"" + a[i] + "\"" : a[i]);     // an empty text is seen
  }
  return s;
}

// WP-1435 (R1): THE leftover-argument check. Every sub-command runs it after its last read and
// before it applies anything: an argument nobody read is a setting the user believes in.
// `a` is the whole command from the sub-command name, `used` how many of it were read.
// Returns 0, or -1 with the message printed. Mutant ARGDROP always answers 0.
int refuseLeftover(const std::vector<std::string> &a, size_t used, const std::string &hint = std::string())
{
  if (used >= a.size() || LADRUNO_MUTATE_MPM == ladruno_mpm::MUT_A_ARGDROP) return 0;
  return fail(a[0] + " -- argument(s) not understood: `" + joinArgs(a, used, a.size()) +
              "`. Read: `mpm " + joinArgs(a, 0, used) + "`. Refused, nothing changed" +
              (hint.empty() ? std::string() : ". " + hint));
}

// The same check on the interpreter's cursor.
int leftover(const std::string &hint = std::string())
{
  const int left = OPS_GetNumRemainingInputArgs();
  if (left <= 0) return 0;
  const int used = g_nArgs - left;
  if (used > 0) OPS_ResetCurrentInputArg(-used);
  std::vector<std::string> a;
  for (int i = 0; i < g_nArgs; i++) a.push_back(nextText());
  return refuseLeftover(a, (size_t)std::max(used, 1), hint);
}

// WP-1435 (R1): what a text slot takes. A file name and a unit are kept as given.
enum TextKind { TEXT_WORD, TEXT_FILE, TEXT_UNIT };

// WP-1435 (R1): may `t` fill the slot? An empty text (an unset variable) never does: `fix ymin ""` fixed
// nothing and answered success. A number is a slipped argument where a file name or a unit belongs. Tcl
// has nothing but texts, so both rules are on the text, the same in every interpreter: the whole of it
// reads as a number (`7a.ladruno` does not). `slot` is the command up to the slot, with the slot's name.
// Returns 0, or -1 with the message printed.
int refuseText(const std::string &slot, const std::string &t, TextKind kind = TEXT_WORD)
{
  if (blank(t)) return fail(slot + " -- the text is empty. Refused, nothing changed");
  if (kind == TEXT_WORD) return 0;
  char *end = 0;
  std::strtod(t.c_str(), &end);
  if (*end != '\0') return 0;
  const bool file = kind == TEXT_FILE;
  return fail(slot + " -- " + (file ? "a file name" : "a unit") + " is expected, and " + t +
              " is a number" + (file ? " (a file of that name: ./" + t + ")" : std::string()) +
              ". Refused, nothing changed");
}

// THE reader of a text, for every sub-command: false when refuseText has refused it. With no argument
// left it gives "", for the caller's usage message.
bool readText(const std::string &slot, std::string &out, TextKind kind = TEXT_WORD)
{
  out.clear();
  if (OPS_GetNumRemainingInputArgs() < 1) return true;
  out = nextText();
  return refuseText(slot, out, kind) == 0;
}

// WP-1435 (R1): one axis of the model, by its letter: the whole word, not its first letter (`velocity 1
// sine xy xfoo` read x and x). Returns 0, 1 or 2, or -1 with the message printed.
int readAxis(const std::string &slot, int nd)
{
  std::string t;
  if (!readText(slot, t)) return -1;
  const int a = t.size() == 1 ? t[0] - 'x' : -1;
  if (a >= 0 && a < nd) return a;
  return fail(slot + " -- " + (t.empty() ? "an axis is missing" : "`" + t + "` is no axis of the model") +
              (nd == 3 ? ": x, y or z" : ": x or y") + ". Refused, nothing changed");
}

bool readInt(int &out)
{
  if (OPS_GetNumRemainingInputArgs() < 1) return false;
  int num = 1;
  return OPS_GetIntInput(&num, &out) == 0;
}

int outDoubles(std::vector<double> &v)
{
  int n = (int)v.size();
  if (n == 0) {
    double z = 0.0;
    int zero = 0;
    return OPS_SetDoubleOutput(&zero, &z, false);
  }
  return OPS_SetDoubleOutput(&n, v.data(), false);
}

int outDouble(double x)
{
  int one = 1;
  return OPS_SetDoubleOutput(&one, &x, true);
}

int outInt(int x)
{
  int one = 1;
  return OPS_SetIntOutput(&one, &x, true);
}

LadrunoMPMPattern *host(Domain *dom, const char *sub)
{
  LadrunoMPMPattern *h = ladrunoMPMFindHost(dom);
  if (h == 0)
    opserr << "WARNING mpm " << sub << " -- no MPM grid: run `mpm grid <tag> ...` first\n";
  return h;
}

// mpm grid <tag> -origin .. -h .. -cells .. [-basis gimp|linear|bspline2|bspline3]
int cmdGrid(Domain *dom)
{
  int tag;
  if (!readInt(tag))
    return fail("grid <tag> -origin <x0..> -h <h> -cells <n..> [-basis gimp|linear|bspline2|bspline3]");
  if (ladrunoMPMFindHost(dom) != 0) return fail("grid -- this Domain already has an MPM grid (v1: one per Domain)");
  if (dom->getLoadPattern(tag) != 0) return fail("grid -- a load pattern with tag " + std::to_string(tag) + " exists");
  const int ndm = OPS_GetNDM();
  if (ndm != 2 && ndm != 3) return fail("grid -- the model must be ndm 2 (plane strain) or 3");
  double x0[3] = {0, 0, 0}, h = 0.0;
  int n[3] = {0, 0, 0};
  bool haveO = false, haveH = false, haveN = false;
  ladruno_mpm::Basis basis = ladruno_mpm::BASIS_GIMP;
  while (OPS_GetNumRemainingInputArgs() > 0) {
    std::string opt, name;
    if (!readText("grid <option>", opt)) return -1;
    if (opt == "-origin") {
      if (!readDoubles(ndm, x0)) return fail("grid -origin needs " + std::to_string(ndm) + " values");
      haveO = true;
    } else if (opt == "-h") {
      if (!readDoubles(1, &h)) return fail("grid -h needs a value");
      haveH = true;
    } else if (opt == "-cells") {
      int num = ndm;
      if (OPS_GetNumRemainingInputArgs() < ndm || OPS_GetIntInput(&num, n) != 0)
        return fail("grid -cells needs " + std::to_string(ndm) + " integers");
      haveN = true;
    } else if (opt == "-basis") {
      if (!readText("grid -basis <basis>", name)) return -1;
      if (!ladruno_mpm::basisFromName(name, basis))
        return fail("grid -basis must be gimp, linear, bspline2 or bspline3");
    } else {
      OPS_ResetCurrentInputArg(-1);      // WP-1435 (R1): the leftover check names it
      break;
    }
  }
  if (leftover("grid <tag> -origin <x0..> -h <h> -cells <n..> [-basis gimp|linear|bspline2|bspline3]") < 0)
    return -1;
  if (!haveO || !haveH || !haveN) return fail("grid needs -origin, -h and -cells");
  // WP-232i B3: a ghost's image must be a node off its own face
  if (ladruno_mpm::isBSpline(basis))
    for (int d = 0; d < ndm; d++)
      if (n[d] < 2) return fail("grid -- a B-spline grid needs at least 2 cells on every axis");
  LadrunoMPMPattern *p = new LadrunoMPMPattern(tag);
  std::string err;
  if (!p->engine().setGrid(ndm, x0, h, n, err)) {
    delete p;
    return fail("grid -- " + err);
  }
  p->engine().par.basis = basis;
  if (!dom->addLoadPattern(p)) {
    delete p;
    return fail("grid -- could not add the MPM host to the Domain");
  }
  return 0;
}

int cmdBody(LadrunoMPMPattern *h)
{
  const int nd = h->engine().ndm();
  int body;
  if (!readInt(body) || OPS_GetNumRemainingInputArgs() < 1)
    return fail("body <bodyId> box|disc|ball <geometry> -ppc <n> -mat <matTag> -rho <rho>");
  std::string shp;
  if (!readText("body <shape>", shp)) return -1;
  int shape, ng;
  if (shp == "box") { shape = 0; ng = 2 * nd; }
  else if (shp == "disc") { shape = 1; ng = 3; }
  else if (shp == "ball") { shape = 2; ng = 4; }
  else return fail("body -- unknown shape '" + shp + "' (box, disc, ball)");
  double geom[6];
  if (!readDoubles(ng, geom)) return fail("body -- " + std::to_string(ng) + " geometry values expected");
  int ppc = 0, mat = 0;
  double rho = 0.0;
  bool havePpc = false, haveMat = false, haveRho = false;
  while (OPS_GetNumRemainingInputArgs() > 0) {
    std::string opt;
    if (!readText("body <option>", opt)) return -1;
    if (opt == "-ppc") havePpc = readInt(ppc);
    else if (opt == "-mat") haveMat = readInt(mat);
    else if (opt == "-rho") haveRho = readDoubles(1, &rho);
    else { OPS_ResetCurrentInputArg(-1); break; }
  }
  const char *opts = "body needs -ppc <n> -mat <matTag> -rho <rho>";
  if (leftover(opts) < 0) return -1;
  if (!havePpc || !haveMat || !haveRho) return fail(opts);
  std::string err;
  const int n = h->seedBody(shape, geom, ppc, body, mat, rho, err);
  if (n < 0) return fail("body -- " + err);
  return outInt(n);
}

// particle <id> <body> <mat> <rho> <V0> -x .. -lp .. [-v ..] [-s ..]
int cmdParticle(LadrunoMPMPattern *h)
{
  const int nd = h->engine().ndm(), nv = h->engine().nv();
  double idd;
  int body, mat;
  double rv[2];
  if (!readDoubles(1, &idd) || !readInt(body) || !readInt(mat) || !readDoubles(2, rv))
    return fail("particle <id> <body> <matTag> <rho> <V0> -x <..> -lp <..> [-v <..>] [-s <..>]");
  if (idd != std::floor(idd)) return fail("particle -- the id must be an integer");
  double x[3], lp[3], v[3] = {0, 0, 0}, s[6] = {0, 0, 0, 0, 0, 0};
  bool hx = false, hl = false;
  while (OPS_GetNumRemainingInputArgs() > 0) {
    std::string opt;
    if (!readText("particle <option>", opt)) return -1;
    if (opt == "-x") hx = readDoubles(nd, x);
    else if (opt == "-lp") hl = readDoubles(nd, lp);
    else if (opt == "-v") { if (!readDoubles(nd, v)) return fail("particle -v needs ndm values"); }
    else if (opt == "-s") { if (!readDoubles(nv, s)) return fail("particle -s needs " + std::to_string(nv) + " values"); }
    else { OPS_ResetCurrentInputArg(-1); break; }
  }
  if (leftover("particle <id> <body> <matTag> <rho> <V0> -x <ndm> -lp <ndm> [-v <ndm>] [-s <" +
               std::to_string(nv) + " values>]") < 0)
    return -1;
  if (!hx || !hl) return fail("particle needs -x and -lp");
  std::string err;
  if (h->addParticle((int64_t)idd, body, mat, rv[0], rv[1], x, lp, v, s, err) < 0)
    return fail("particle -- " + err);
  return 0;
}

int cmdVelocity(LadrunoMPMPattern *h)
{
  const int nd = h->engine().ndm();
  int body;
  if (!readInt(body) || OPS_GetNumRemainingInputArgs() < 1)
    return fail("velocity <body> uniform <v..> | sine <comp> <axis> <v0> <beta> <xref>");
  std::string kind, err;
  if (!readText("velocity <kind>", kind)) return -1;
  int n;
  if (kind == "uniform") {
    double v[3];
    if (!readDoubles(nd, v)) return fail("velocity uniform needs ndm values");
    if (leftover("ndm is " + std::to_string(nd) + ": velocity uniform takes " + std::to_string(nd) + " values") < 0)
      return -1;
    n = h->setBodyVelocity(body, v, err);
  } else if (kind == "sine") {
    if (OPS_GetNumRemainingInputArgs() < 5) return fail("velocity sine <comp> <axis> <v0> <beta> <xref>");
    const int c = readAxis("velocity sine <comp>", nd);
    if (c < 0) return -1;
    const int ax = readAxis("velocity sine <axis>", nd);
    if (ax < 0) return -1;
    double a[3];
    if (!readDoubles(3, a)) return fail("velocity sine <comp> <axis> <v0> <beta> <xref>");
    if (leftover("velocity <body> sine <comp> <axis> <v0> <beta> <xref>") < 0) return -1;
    n = h->setBodyVelocitySine(body, c, ax, a[0], a[1], a[2], err);
  } else {
    return fail("velocity -- unknown kind '" + kind + "'");
  }
  if (n < 0) return fail("velocity -- " + err);
  return outInt(n);
}

int cmdStress(LadrunoMPMPattern *h)
{
  const int nv = h->engine().nv();
  int body;
  if (!readInt(body) || OPS_GetNumRemainingInputArgs() < 1)
    return fail("stress <body> uniform <nv values> | geostatic <yTop> <rho> <g> <K0>");
  std::string kind, err;
  if (!readText("stress <kind>", kind)) return -1;
  int n;
  if (kind == "uniform") {
    std::vector<double> s(nv);
    if (!readDoubles(nv, s.data())) return fail("stress uniform needs " + std::to_string(nv) + " values");
    if (leftover(nv == 3 ? "ndm is 2: stress uniform takes 3 values, xx yy xy (no zz)"
                         : "stress uniform takes 6 values, xx yy zz xy yz zx") < 0)
      return -1;
    n = h->setBodyStress(body, s, err);
  } else if (kind == "geostatic") {
    double a[4];
    if (!readDoubles(4, a)) return fail("stress geostatic <yTop> <rho> <g> <K0>");
    if (leftover("stress <body> geostatic <yTop> <rho> <g> <K0>") < 0) return -1;
    n = h->setBodyStressGeostatic(body, a[0], a[1], a[2], a[3], err);
  } else {
    return fail("stress -- unknown kind '" + kind + "'");
  }
  if (n < 0) return fail("stress -- " + err);
  return outInt(n);
}

int cmdFix(LadrunoMPMPattern *h, bool wall)
{
  const int nd = h->engine().ndm();
  if (OPS_GetNumRemainingInputArgs() < 2)
    return fail(wall ? "wall <face> <mu>" : "fix <face> <components>");
  std::string face, comps;
  if (!readText(wall ? "wall <face>" : "fix <face>", face)) return -1;
  const int f = ladruno_mpm::faceIndex(face);
  if (f < 0 || f >= 2 * nd) return fail("-- the face must be xmin, xmax, ymin, ymax[, zmin, zmax]");
  const std::string oneSide = h->tiedFace(f);                              // #1669
  if (!oneSide.empty()) return fail(std::string(wall ? "wall" : "fix") + " -- " + oneSide);
  if (wall) {
    double mu;
    if (!readDoubles(1, &mu) || !(mu >= 0.0)) return fail("wall -- mu must be >= 0");   // a NaN was no wall
    if (leftover("One face per command: mpm wall <face> <mu>") < 0) return -1;
    h->engine().fc.wallMu[f] = mu;
    return 0;
  }
  if (!readText("fix <components>", comps)) return -1;
  unsigned mask = 0;
  for (char c : comps) {
    const int a = c - 'x';
    if (a < 0 || a >= nd) return fail("fix -- components are a string over x, y[, z]");
    mask |= 1u << a;
  }
  {   // WP-1435 (R1): `fix ymin x y` used to fix x only; show the form that fixes both
    std::string joined = comps;
    bool letters = true;
    for (const std::string &t : peekRest())
      for (char c : t) {
        if (c < 'x' || c >= 'x' + nd) letters = false;
        else if (joined.find(c) == std::string::npos) joined += c;
      }
    if (leftover(letters ? "The components are one string: `mpm fix " + face + " " + joined + "`"
                         : "One face per command, its components as one string: `mpm fix " + face + " " +
                               comps + "`") < 0)
      return -1;
  }
  h->engine().fc.fixMask[f] |= mask;
  return 0;
}

// #1669: mpm tie <axes> | off. Needs the grid, so OPS_LadrunoMPM sends it here before the common test for one.
int cmdTie(Domain *dom)
{
  const std::string nothing = ". Refused, nothing changed";
  LadrunoMPMPattern *h = ladrunoMPMFindHost(dom);
  if (h == 0) return fail("tie -- define the grid first" + nothing);
  const int nd = h->engine().ndm();
  const std::string usage = "tie <axes> | off: axes is a string over x, y[, z], for example xy" + nothing;
  if (OPS_GetNumRemainingInputArgs() < 1) return fail(usage);
  std::string axes;
  if (!readText("tie <axes | off>", axes)) return -1;
  unsigned mask = 0u;
  if (axes != "off")
    for (char c : axes) {
      const int a = c - 'x';
      if (a < 0 || a >= nd) return fail(usage);
      mask |= 1u << a;
    }
  if (leftover(axes == "off" ? "tie off takes nothing else"
                             : "The axes are one string, for example `mpm tie xy`") < 0)
    return -1;
  std::string err;
  if (h->setTie(mask, err) < 0) return fail("tie " + err + nothing);
  return 0;
}

// WP-232m (tests/mpm_contact_interface.md §2): mpm contact <bodyA> <bodyB> -mu <mu> | -clear.
// One row per unordered pair, stored (min, max); a repeated pair replaces mu. Nothing is stored
// on a refusal.
int cmdContact(LadrunoMPMPattern *h)
{
  const char *usage = "contact <bodyA> <bodyB> -mu <mu> | -clear";
  ladruno_mpm::Engine &E = h->engine();
  if (OPS_GetNumRemainingInputArgs() < 1) return fail(usage);
  std::string first;
  if (!readText("contact <bodyA | -clear>", first)) return -1;
  if (first == "-clear") {
    if (leftover("contact -clear takes nothing else") < 0) return -1;
    E.contact.clear();
    E.ctRefused = false;                 // the K6 / K6a step suffix belongs to a row
    return 0;
  }
  if (!first.empty() && first[0] == '-' &&
      !(first.size() > 1 && std::isdigit((unsigned char)first[1])))
    return fail("contact -- unknown option '" + first + "'");
  OPS_ResetCurrentInputArg(-1);
  int A, B;
  if (!readInt(A) || !readInt(B)) return fail(usage);
  bool haveMu = false;
  double mu = 0.0;
  while (OPS_GetNumRemainingInputArgs() > 0) {
    std::string opt;
    if (!readText("contact <option>", opt)) return -1;
    if (opt == "-mu") {
      if (!readDoubles(1, &mu)) return fail(usage);
      haveMu = true;
    } else if (!opt.empty() && opt[0] == '-' && opt.size() > 1 && std::isalpha((unsigned char)opt[1])) {
      return fail("contact -- unknown option '" + opt + "'");
    } else {                               // a stray value
      OPS_ResetCurrentInputArg(-1);
      if (!haveMu) return fail(usage);     // `contact 1 2 0.3`: a forgotten -mu
      if (leftover(usage) < 0) return -1;
      break;
    }
  }
  if (!haveMu) return fail(usage);
  // the refusal order of §2.2: an unknown body, then A = B, then mu
  for (int bb : {A, B}) {
    bool known = false;
    for (int pb : E.P.body)
      if (pb == bb) { known = true; break; }
    if (!known)
      return fail("contact -- body " + std::to_string(bb) +
                  " is unknown: no particle carries it (seed, add or load the body first)");
  }
  if (A == B)
    return fail("contact -- body " + std::to_string(A) +
                " is paired with itself: a contact row joins two different bodies");
  if (!std::isfinite(mu) || mu < 0.0) return fail("contact -- -mu must be a finite number >= 0");
  E.contact[std::make_pair(std::min(A, B), std::max(A, B))] = mu;
  return 0;
}

// WP-232m (§7): the double-valued `mpm debug contact [rows | nodes | grid]`. which = "" for the
// 22 tallies (15 nGapOpen, Amendment 1; 16 to 20, Amendment 3; 21 nHeldFlat, Amendment 4). Returns
// false for an unknown sub-query.
bool contactDebugQuery(const ladruno_mpm::Engine &E, const std::string &which, std::vector<double> &out)
{
  out.clear();
  if (which.empty()) { E.contactQuery(out); return true; }
  if (which == "rows") {
    for (const auto &r : E.contact) {
      out.push_back(r.first.first);
      out.push_back(r.first.second);
      out.push_back(r.second);
    }
    return true;
  }
  if (which == "nodes") { out = E.contactNodesDump; return true; }
  if (which == "grid") { out = E.contactGridDump; return true; }
  return false;
}

// WP-232l (tests/mpm_twophase_interface.md P1): LadrunoUP's flags and defaults, unknown flags
// fatal. mpm twoPhase <body> -Kf <Kf> -poro <n> -rhoF <rf> (-perm <k..> | -permH <k..> -gammaW <gw>)
//   [-alpha <a>] [-Ks <Ks>] [-stab auto [<a0>] | off | <alpha>] [-fluidBody <b..>] [-dynSeepage off]
int cmdBaseAcceleration(LadrunoMPMPattern *h)              // #1639
{
  const std::string usage = "baseAcceleration <x|y|z> <tsTag> [-factor <f>] [-start <t0>] | off";
  if (OPS_GetNumRemainingInputArgs() < 1) return fail(usage);
  std::string first;
  if (!readText("baseAcceleration <axis | off>", first)) return -1;
  if (first == "off") {
    if (leftover("baseAcceleration off takes nothing else") < 0) return -1;
    h->clearBaseAcceleration();
    return 0;
  }
  OPS_ResetCurrentInputArg(-1);
  const int axis = readAxis("baseAcceleration <axis>", h->engine().ndm());
  if (axis < 0) return -1;
  int ts;
  if (!readInt(ts)) return fail(usage);
  double factor = 1.0, t0 = 0.0;
  while (OPS_GetNumRemainingInputArgs() > 0) {
    std::string opt;
    if (!readText("baseAcceleration <option>", opt)) return -1;
    double *to = opt == "-factor" ? &factor : opt == "-start" ? &t0 : 0;
    if (to == 0) { OPS_ResetCurrentInputArg(-1); break; }
    if (!readDoubles(1, to) || !std::isfinite(*to))
      return fail("baseAcceleration " + opt + " needs a finite number. Refused, nothing changed");
  }
  if (leftover(usage) < 0) return -1;
  TimeSeries *s = OPS_getTimeSeries(ts);       // a copy
  if (s == 0) return fail("baseAcceleration -- no time series " + std::to_string(ts) + ". Refused, nothing changed");
  h->setBaseAcceleration(axis, s, factor, t0);
  return 0;
}

int cmdTwoPhase(LadrunoMPMPattern *h)
{
  const int nd = h->engine().ndm();
  const char *usage = "twoPhase <body> -Kf <Kf> -poro <n> -rhoF <rhoF> (-perm <k..> | -permH <k..>"
                      " -gammaW <gw>) [-alpha <a>] [-Ks <Ks>] [-stab auto [<a0>] | off | <alpha>]"
                      " [-fluidBody <b..>] [-dynSeepage off]";
  int body;
  if (!readInt(body)) return fail(usage);
  ladruno_mpm::TwoPhaseProps tp;
  bool kf = false, po = false, rf = false, pe = false, ph = false, gw = false;
  double permH[3] = {0, 0, 0}, gammaW = 0.0;
  while (OPS_GetNumRemainingInputArgs() > 0) {
    std::string opt, v;
    if (!readText("twoPhase <option>", opt)) return -1;
    if (opt == "-Kf") { if (!readDoubles(1, &tp.Kf)) return fail(usage); kf = true; }
    else if (opt == "-poro") { if (!readDoubles(1, &tp.n)) return fail(usage); po = true; }
    else if (opt == "-rhoF") { if (!readDoubles(1, &tp.rhoF)) return fail(usage); rf = true; }
    else if (opt == "-perm") { if (ph || !readDoubles(nd, tp.kbar)) return fail("twoPhase -- -perm wants ndm values, not with -permH"); pe = true; }
    else if (opt == "-permH") { if (pe || !readDoubles(nd, permH)) return fail("twoPhase -- -permH wants ndm values, not with -perm"); ph = true; }
    else if (opt == "-gammaW") { if (!readDoubles(1, &gammaW) || !(gammaW > 0.0)) return fail("twoPhase -- -gammaW > 0"); gw = true; }
    else if (opt == "-alpha") { if (!readDoubles(1, &tp.alpha)) return fail(usage); }
    else if (opt == "-Ks") { if (!readDoubles(1, &tp.Ks)) return fail(usage); }
    else if (opt == "-fluidBody") {
      if (!readDoubles(nd, tp.fluidBody)) return fail("twoPhase -- -fluidBody wants ndm values");
      tp.fluidBodyGiven = true;
    } else if (opt == "-dynSeepage") {
      if (!readText("twoPhase -dynSeepage <off>", v)) return -1;
      if (v == "on")
        return fail("twoPhase -- -dynSeepage on is refused at particles (U3; LadrunoUP's own default is"
                    " off: trial-acceleration noise feeds f_seep, ADR-71 §12)");
      if (v != "off") return fail("twoPhase -- -dynSeepage off");
    } else if (opt == "-stab") {
      if (!readText("twoPhase -stab <auto | off | alpha>", v)) return -1;
      if (v == "off") { tp.stabMode = 0; tp.stabValue = 0.0; }
      else if (v == "auto") {
        tp.stabMode = 1;
        tp.stabValue = 0.25;
        // an optional alpha0: peek as a text; a flag starts with '-' and a letter
        if (OPS_GetNumRemainingInputArgs() > 0) {
          std::string a;
          if (!readText("twoPhase -stab auto <alpha0>", a)) return -1;
          OPS_ResetCurrentInputArg(-1);
          const bool flag = a.size() > 1 && a[0] == '-' && std::isalpha((unsigned char)a[1]);
          if (!flag) {
            double a0;
            if (!readDoubles(1, &a0) || !(a0 > 0.0))
              return fail("twoPhase -- -stab auto alpha0 must be a number > 0");
            tp.stabValue = a0;
          }
        }
      } else {
        OPS_ResetCurrentInputArg(-1);
        double a;
        if (!readDoubles(1, &a) || a < 0.0)
          return fail("twoPhase -- -stab auto [<alpha0>] | off | <alpha >= 0>");
        tp.stabMode = 2;
        tp.stabValue = a;
      }
    } else if (opt.size() > 1 && opt[0] == '-' && std::isalpha((unsigned char)opt[1])) {
      return fail("twoPhase -- unknown option '" + opt + "' (unknown flags are fatal, as LadrunoUP's)");
    } else {                                 // a stray value: the leftover check names it, a number too
      OPS_ResetCurrentInputArg(-1);
      break;
    }
  }
  if (leftover(usage) < 0) return -1;
  if (!kf || !po || !rf || !(pe || ph))
    return fail("twoPhase -- missing required argument(s): -Kf, -poro, -rhoF and -perm (or -permH/-gammaW)");
  if (ph != gw) return fail("twoPhase -- -permH and -gammaW come together");
  if (ph) for (int d = 0; d < nd; d++) tp.kbar[d] = permH[d] / gammaW;
  std::string err;
  if (h->setTwoPhaseBody(body, tp, err) < 0) return fail("twoPhase -- " + err);
  return 0;
}

int particleField(const ladruno_mpm::Particles &P, const std::string &f, std::vector<double> &out)
{
  out.clear();
  if (f == "id") for (int64_t i : P.id) out.push_back((double)i);
  else if (f == "body") for (int b : P.body) out.push_back(b);
  else if (f == "mat") for (int m : P.mat) out.push_back(m);
  else if (f == "m") out = P.m;
  else if (f == "V0") out = P.V0;
  else if (f == "V") out = P.V;
  else if (f == "x") out = P.x;
  else if (f == "v") out = P.v;
  else if (f == "a") out = P.a;
  else if (f == "lp") out = P.lp;
  else if (f == "F") out = P.F;
  else if (f == "R") out = P.R;
  else if (f == "sig") out = P.sig;
  else if (f == "sigHat") out = P.sigHat;
  else if (f == "epsHat") out = P.eps;
  else if (f == "sig0") out = P.sig0;
  else if (f == "p") out = P.pw;          // WP-232l (P12): pore pressure, compression positive
  else if (f == "pd") out = P.pwd;
  else if (f == "pdd") out = P.pwdd;
  else return fail("particleData -- unknown field '" + f + "'");
  return 0;
}

// gridvel <name> box <lo..> <hi..> v <value|free ..> [start <t0>] [track <axis>]
int cmdGridVel(LadrunoMPMPattern *h)
{
  const int nd = h->engine().ndm();
  const char *usage = "gridvel <name> box <lo..> <hi..> v <value|free ..> [start <t0>] [track x|y|z]"
                      " [translate x|y|z] [profile <t0> <Tr> <t1>]";
  if (OPS_GetNumRemainingInputArgs() < 2) return fail(usage);
  std::string name, kw;                                    // a number is a name too, as in condForce
  if (!readText("gridvel <name>", name) || !readText("gridvel <name> <box | setAffine>", kw)) return -1;
  if (kw == "setAffine") {                                             // WP-232k (S1)
    double L[9];
    if (!readDoubles(nd * nd, L)) return fail("gridvel <name> setAffine <L: ndm*ndm, row-major>");
    if (leftover("gridvel <name> setAffine <L: ndm*ndm, row-major>") < 0) return -1;
    std::string err;
    if (h->setGridVelAffine(name, L, err) < 0) return fail("gridvel -- " + err);
    return 0;
  }
  if (kw != "box") return fail(usage);
  double lo[3] = {0, 0, 0}, hi[3] = {0, 0, 0}, v[3] = {0, 0, 0};
  if (!readDoubles(nd, lo) || !readDoubles(nd, hi)) return fail(usage);
  if (OPS_GetNumRemainingInputArgs() > 0) {                            // WP-232k (S1): affine
    std::string k2;
    if (!readText("gridvel <name> box <v | affine>", k2)) return -1;
    if (k2 == "affine") {
      double L[9], ref[3] = {0, 0, 0};
      if (!readDoubles(nd * nd, L))
        return fail("gridvel <name> box <lo> <hi> affine <L: ndm*ndm, row-major> [ref <x: ndm>]");
      if (OPS_GetNumRemainingInputArgs() > 0) {
        if (!readText("gridvel affine <ref>", k2)) return -1;
        if (k2 != "ref" || !readDoubles(nd, ref))
          return fail("gridvel ... affine <L> [ref <x: ndm>]");
      }
      if (leftover("gridvel <name> box <lo..> <hi..> affine <L: ndm*ndm> [ref <x: ndm>]: an affine box"
                   " takes no start, track, translate or profile") < 0)
        return -1;
      std::string err;
      if (h->addGridVelAffine(name, lo, hi, L, ref, err) < 0) return fail("gridvel -- " + err);
      return 0;
    }
    OPS_ResetCurrentInputArg(-1);
  }
  if (!readText("gridvel <name> box <v | affine>", kw)) return -1;
  if (kw != "v" || OPS_GetNumRemainingInputArgs() < nd) return fail(usage);
  unsigned freeMask = 0;
  for (int d = 0; d < nd; d++) {
    // A value is 'free' or a number: peek as a text, then step back and read a double
    std::string tok;
    if (!readText("gridvel v <value | free>", tok)) return -1;
    if (tok == "free") { freeMask |= 1u << d; continue; }
    OPS_ResetCurrentInputArg(-1);
    if (!readDoubles(1, &v[d]))
      return fail("gridvel -- component " + std::to_string(d) + " is not a number or 'free'");
  }
  double start = -1e300;
  int track = -1, translate = -1;
  double prof[3];
  bool hasProfile = false;
  while (OPS_GetNumRemainingInputArgs() > 0) {
    std::string opt;
    if (!readText("gridvel <option>", opt)) return -1;
    if (opt == "start") {
      if (!readDoubles(1, &start)) return fail(usage);
      // WP-306 (#1128): an explicit start must be a time, not the absent-start sentinel
      // (mutant GVSTARTLESS silences it, as it does GridVel::startless())
      if (LADRUNO_MUTATE_MPM != ladruno_mpm::MUT_GV_STARTLESS &&
          (!std::isfinite(start) || start <= -1e299))
        return fail("gridvel start must be a finite time (> -1e299; -1e300 is the absent-start"
                    " sentinel)");
    } else if (opt == "track") {
      track = readAxis("gridvel track <axis>", nd);
      if (track < 0) return -1;
    } else if (opt == "translate") {                                   // WP-232k (D17)
      translate = readAxis("gridvel translate <axis>", nd);
      if (translate < 0) return -1;
    } else if (opt == "profile") {                                     // WP-232k (D17)
      if (!readDoubles(3, prof)) return fail("gridvel profile <t0> <Tr> <t1>");
      hasProfile = true;
    } else {
      OPS_ResetCurrentInputArg(-1);
      break;
    }
  }
  if (leftover(usage) < 0) return -1;
  std::string err;
  if (h->addGridVel(name, lo, hi, v, freeMask, start, track, err, translate,
                    hasProfile ? prof : 0) < 0)
    return fail("gridvel -- " + err);
  return 0;
}

// WP-232n (tests/mpm_seam_interface.md §1): `mpm seam <name> -nodes <tag..> [-dofs <d..>]
// [-k auto [-alpha <a>] | -k <K>] [-enforce penalty|al]`, `... -nodes <tag..> -free`,
// `mpm seam <name> -remove`. Returns the row's node count (0 for -remove); nothing is stored on
// a refusal. A number is read as the text the user typed (readText), then again with
// OPS_GetDoubleInput for full precision.
bool seamNumeric(const std::string &t)
{
  if (t.empty()) return false;
  char *end = 0;
  std::strtod(t.c_str(), &end);
  return end != 0 && *end == '\0';
}

bool seamInteger(const std::string &t, long &v)
{
  if (t.empty()) return false;
  char *end = 0;
  const double x = std::strtod(t.c_str(), &end);
  if (end == 0 || *end != '\0' || !std::isfinite(x) || x != std::floor(x) || std::fabs(x) > 2.0e9)
    return false;
  v = (long)x;
  return true;
}

int cmdSeam(LadrunoMPMPattern *h)
{
  const char *usage = "seam <name> -nodes <tag..> [-dofs <d..>] [-k auto [-alpha <a>] | -k <K>]"
                      " [-enforce penalty|al] | seam <name> -nodes <tag..> -free | seam <name> -remove";
  const int nd = h->engine().ndm();
  if (OPS_GetNumRemainingInputArgs() < 2) return fail(usage);
  std::string name;                                        // a label: a number is a name too
  if (!readText("seam <name>", name)) return -1;
  if (name[0] == '-' && !seamNumeric(name)) return fail(usage);
  const std::string pre = "seam " + name + " -- ";
  std::vector<int> nodes;
  std::vector<std::string> dofTok;
  bool free = false, remove = false, kGiven = false, kAuto = true, alphaGiven = false;
  bool dofsGiven = false, enforceGiven = false;
  double kUser = 0.0, alpha = 1.0e3;
  int enforce = 0;
  while (OPS_GetNumRemainingInputArgs() > 0) {
    std::string opt;
    if (!readText("seam <option>", opt)) return -1;
    if (opt[0] != '-' || seamNumeric(opt)) {               // a value that belongs to no option (WP-1435)
      OPS_ResetCurrentInputArg(-1);
      break;
    }
    if (opt == "-nodes" || opt == "-dofs") {
      const bool isNodes = opt == "-nodes";
      if (!isNodes) dofsGiven = true;
      while (OPS_GetNumRemainingInputArgs() > 0) {
        std::string v;
        if (!readText(isNodes ? "seam -nodes <tag>" : "seam -dofs <d>", v)) return -1;
        if (v[0] == '-' && !seamNumeric(v)) { OPS_ResetCurrentInputArg(-1); break; }
        if (isNodes) {
          long tag;
          if (!seamInteger(v, tag)) {
            if (nodes.empty()) return fail(usage);
            OPS_ResetCurrentInputArg(-1);                  // no tag, no option: left over
            break;
          }
          nodes.push_back((int)tag);
        } else {
          dofTok.push_back(v);
        }
      }
    } else if (opt == "-k") {
      kGiven = true;
      if (OPS_GetNumRemainingInputArgs() < 1)
        return fail(pre + "-k needs `auto` or a positive finite stiffness");
      std::string v;
      if (!readText("seam -k <auto | K>", v)) return -1;
      if (v == "auto") {
        kAuto = true;
      } else {
        OPS_ResetCurrentInputArg(-1);
        double k = 0.0;
        if (!seamNumeric(v) || !readDoubles(1, &k) || !(k > 0.0) || !std::isfinite(k))
          return fail(pre + "-k needs `auto` or a positive finite stiffness");
        kAuto = false;
        kUser = k;
      }
    } else if (opt == "-alpha") {
      alphaGiven = true;
      double a = 0.0;
      if (OPS_GetNumRemainingInputArgs() < 1) return fail(pre + "-alpha needs -k auto and a positive finite value");
      std::string v;
      if (!readText("seam -alpha <a>", v)) return -1;
      OPS_ResetCurrentInputArg(-1);
      if (!seamNumeric(v) || !readDoubles(1, &a) || !(a > 0.0) || !std::isfinite(a))
        return fail(pre + "-alpha needs -k auto and a positive finite value");
      alpha = a;
    } else if (opt == "-enforce") {
      enforceGiven = true;
      std::string v;
      if (!readText("seam -enforce <penalty | al>", v)) return -1;
      if (v == "penalty") enforce = 0;
      else if (v == "al") enforce = 1;
      else return fail(pre + "-enforce penalty|al");
    } else if (opt == "-free") {
      free = true;
    } else if (opt == "-remove") {
      remove = true;
    } else if (opt == "-rot" || opt == "-kr" || opt == "-krAuto") {
      return fail(pre + "rotation ties are not offered: the seam ties translations only and leaves"
                  " beam rotations free (232n Q5); '" + opt + "' refused");
    } else {
      return fail(pre + "unknown option '" + opt + "'");
    }
  }
  if (leftover(usage) < 0) return -1;
  if (remove) {
    if (!nodes.empty() || free || kGiven || alphaGiven || dofsGiven || enforceGiven) return fail(usage);
    std::string err;
    if (h->removeSeamRow(name, err) < 0) return fail(err);
    return outInt(0);
  }
  if (nodes.empty()) return fail(usage);
  if (free && (dofsGiven || kGiven || alphaGiven || enforceGiven))
    return fail(pre + "-free takes no -dofs, -k, -alpha or -enforce");
  if (alphaGiven && !kAuto) return fail(pre + "-alpha needs -k auto and a positive finite value");
  unsigned mask = 0u;
  if (!free) {
    if (!dofsGiven) {
      for (int d = 0; d < nd; d++) mask |= 1u << d;
    } else {
      if (dofTok.empty()) return fail(pre + "-dofs takes distinct translational components 1.." + std::to_string(nd));
      for (const std::string &t : dofTok) {
        long d;
        if (!seamInteger(t, d)) return fail(pre + "-dofs takes distinct translational components 1.." + std::to_string(nd));
        if (d > nd)
          return fail(pre + "rotation ties are not offered: the seam ties translations only and leaves"
                      " beam rotations free (232n Q5); '" + t + "' refused");
        if (d < 1 || (mask & (1u << (d - 1))))
          return fail(pre + "-dofs takes distinct translational components 1.." + std::to_string(nd));
        mask |= 1u << (d - 1);
      }
    }
  }
  std::string err;
  const int n = h->addSeamRow(name, free ? 1 : 0, nodes, mask, kAuto, alpha, kUser, enforce, err);
  if (n < 0) return fail(err);
  return outInt(n);
}

int cmdDebug(LadrunoMPMPattern *h)
{
  if (OPS_GetNumRemainingInputArgs() < 1) return fail("debug shape|shape1d|activeNodes");
  std::string what;
  if (!readText("debug <query>", what)) return -1;
  ladruno_mpm::Engine &E = h->engine();
  const int nd = E.ndm();
  if (what == "shape1d") {
    double a[3];
    if (!readDoubles(3, a)) return fail("debug shape1d <h> <lp> <r> [-basis gimp|bspline2|bspline3]");
    ladruno_mpm::Basis b = ladruno_mpm::BASIS_GIMP;
    if (OPS_GetNumRemainingInputArgs() > 0) {
      std::string opt, bn;
      if (!readText("debug shape1d <-basis>", opt) || !readText("debug shape1d -basis <basis>", bn)) return -1;
      if (opt != "-basis" || !ladruno_mpm::basisFromName(bn, b) || b == ladruno_mpm::BASIS_LINEAR)
        return fail("debug shape1d <h> <lp> <r> [-basis gimp|bspline2|bspline3]");
    }
    if (leftover() < 0) return -1;
    double S, dS;
    if (ladruno_mpm::isBSpline(b))
      ladruno_mpm::bsplineFactor(b == ladruno_mpm::BASIS_BSPLINE2 ? 2 : 3, a[2], a[0], S, dS);
    else
      ladruno_mpm::gimpFactor(a[2], a[0], a[1], S, dS);
    std::vector<double> out = {S, dS};
    return outDoubles(out);
  }
  if (what == "shape") {
    double x[3], lp[3] = {0, 0, 0};
    if (!readDoubles(nd, x)) return fail("debug shape <x..> -lp <lp..> [-folded]");
    bool folded = false;
    while (OPS_GetNumRemainingInputArgs() > 0) {
      std::string opt;
      if (!readText("debug shape <option>", opt)) return -1;
      if (opt == "-folded") {
        folded = true;
      } else if (opt == "-lp") {
        if (!readDoubles(nd, lp)) return fail("debug shape <x..> -lp <lp..> [-folded]");
      } else {
        OPS_ResetCurrentInputArg(-1);
        break;
      }
    }
    if (leftover("debug shape <x..> -lp <lp..> [-folded]") < 0) return -1;
    std::vector<long> node;
    std::vector<double> S, dS, out;
    if (folded) {          // WP-232i B5/B8: per own node, id then per component S'_a, grad S'_a
      std::vector<double> W, dW, Sc, dSc;
      ladruno_mpm::foldedSupport(E.grid, E.par.basis, E.fc, x, lp, node, W, dW, Sc, dSc);
      for (size_t k = 0; k < node.size(); k++) {
        out.push_back((double)E.grid.publicId(node[k]));
        for (int a = 0; a < nd; a++) {
          out.push_back(Sc[nd * k + a]);
          for (int d = 0; d < nd; d++) out.push_back(dSc[(nd * k + a) * nd + d]);
        }
      }
      return outDoubles(out);
    }
    ladruno_mpm::particleSupport(E.grid, E.par.basis, x, lp, node, S, dS);
    for (size_t k = 0; k < node.size(); k++) {
      out.push_back((double)E.grid.publicId(node[k]));
      out.push_back(S[k]);
      for (int d = 0; d < nd; d++) out.push_back(dS[nd * k + d]);
    }
    return outDoubles(out);
  }
  if (what == "threads") {                                            // WP-253 loop-structure guard
    // the last mode-F advance: the transfer loops' and the material loop's thread counts
    if (leftover() < 0) return -1;
    int v[2] = {h->engine().lastXferThreads, h->engine().lastMatThreads};
    int two = 2;
    return OPS_SetIntOutput(&two, v, false);
  }
  if (what == "failTrial" || what == "failCommit") {                   // WP-253 test hooks
    const char *usage = "debug failTrial|failCommit <particle id ..> | off";
    std::vector<long long> ids;
    if (OPS_GetNumRemainingInputArgs() < 1) return fail(usage);
    std::string first;
    if (!readText("debug " + what + " <id | off>", first)) return -1;
    if (first != "off") {
      OPS_ResetCurrentInputArg(-1);
      while (OPS_GetNumRemainingInputArgs() > 0) {
        double v;
        if (!readDoubles(1, &v) || !(v >= 0.0) || v != std::floor(v)) return fail(usage);
        ids.push_back((long long)v);
      }
      if (ids.empty()) return fail(usage);
    }
    if (leftover(usage) < 0) return -1;
    std::string err;
    if (h->setDebugFailIds(what == "failCommit", ids, err) < 0) return fail("debug " + what + " -- " + err);
    return 0;
  }
  // the hooks and queries that take no argument
  if ((what == "quietSpan" || what == "injectRefusal" || what == "staleRefusal" || what == "aborted" ||
       what == "matrixFreeConfig" || what == "restoreProbe" || what == "activeNodes") && leftover() < 0)
    return -1;
  if (what == "quietSpan") return outInt(h->quietSpanAvailable());     // WP-253: libiomp resolved?
  if (what == "injectRefusal") { h->injectCommitRefusal(); return 0; }   // W17 test hook
  if (what == "staleRefusal") { h->injectStaleRefusal(); return 0; }     // W17 test hook
  if (what == "aborted") return outInt(h->isAborted() ? 1 : 0);
  if (what == "matrixFreeConfig") {                                    // WP-303 (#1299): G-MF reads it
    // [useMatrixFree, quasiStatic, newmarkGamma, newmarkBeta, newmarkExplicit, rayAlphaM,
    //  ghostGamma, massCutoff, tol, absTol, maxNewton, gmresRestart, maxRestarts, linTol,
    //  useExactTangent, useBlockJacobi, useOpenMP, runTaylorTest] -- the packed order (v7);
    //  useExactTangent reads 0 = fd, 1 = tangent by default, 2 = `-jvp tangent` (WP-1478);
    //  useBlockJacobi reads 0 = diag, 1 = block, 2 = twoLevel (WP-1483)
    const ladruno_mpm::MFConfig &c = h->matrixFreeConfig();
    std::vector<double> out = {
        h->matrixFreeSolver() ? 1.0 : 0.0, c.quasiStatic ? 1.0 : 0.0, c.newmarkGamma, c.newmarkBeta,
        c.newmarkExplicit ? 1.0 : 0.0, c.rayAlphaM, c.ghostGamma, c.massCutoff, c.tol, c.absTol,
        (double)c.maxNewton, (double)c.gmresRestart, (double)c.maxRestarts, c.linTol,
        c.useExactTangent ? (c.tangentPinned ? 2.0 : 1.0) : 0.0, c.twoLevel ? 2.0 : (c.useBlockJacobi ? 1.0 : 0.0), c.useOpenMP ? 1.0 : 0.0,
        c.runTaylorTest ? 1.0 : 0.0};
    return outDoubles(out);
  }
  if (what == "coarseCheck") {                                         // WP-1483 test hook
    // `1` / `0` turns the comparison on / off; alone it returns the largest error of an entry of the coarse
    // matrix against P^T (K (P x)) over the largest entry, of all the matrices formed since (-1 = none)
    if (OPS_GetNumRemainingInputArgs() > 0) {
      int flag = 0;
      if (!readInt(flag) || (flag != 0 && flag != 1)) return fail("debug coarseCheck [0|1]");
      if (leftover("debug coarseCheck [0|1]") < 0) return -1;
      h->setCoarseCheck(flag == 1);
      return 0;
    }
    std::vector<double> out(1, h->coarseCheck());
    return outDoubles(out);
  }
  if (what == "restoreProbe") {                                        // WP-301 (round 4) test hook
    int v[2] = {h->restoreCalls(), h->restoreReleasedLast()};
    int two = 2;
    return OPS_SetIntOutput(&two, v, false);
  }
  if (what == "failAttempt") {                                         // WP-232f retry test hook
    int k, m = 1;
    bool after = false;
    if (!readInt(k)) return fail("debug failAttempt <step> [<attempts>] [afterTrial]");
    std::string t;
    if (OPS_GetNumRemainingInputArgs() > 0) {
      if (!readText("debug failAttempt <attempts | afterTrial>", t)) return -1;
      if (t == "afterTrial") after = true;
      else { OPS_ResetCurrentInputArg(-1); if (!readInt(m)) return fail("debug failAttempt <step> [<attempts>] [afterTrial]"); }
    }
    if (OPS_GetNumRemainingInputArgs() > 0) {
      if (!readText("debug failAttempt <afterTrial>", t)) return -1;
      if (t != "afterTrial") return fail("debug failAttempt <step> [<attempts>] [afterTrial]");
      after = true;
    }
    if (leftover("debug failAttempt <step> [<attempts>] [afterTrial]") < 0) return -1;
    h->setDebugFail(k, m, after);
    return 0;
  }
  if (what == "tangentCheck") {                                        // WP-232f footing diagnosis
    const char *usage = "debug tangentCheck <scale> <eps> [-antiLocking off|fbar]";
    double a[2];
    if (!readDoubles(2, a)) return fail(usage);
    int al = -1;                                                       // WP-232j (L2)
    if (OPS_GetNumRemainingInputArgs() > 0) {
      std::string opt, v;
      if (!readText("debug tangentCheck <-antiLocking>", opt) ||
          !readText("debug tangentCheck -antiLocking <off | fbar>", v))
        return -1;
      if (opt != "-antiLocking" || (v != "off" && v != "fbar")) return fail(usage);
      al = (v == "fbar") ? 1 : 0;
    }
    if (leftover(usage) < 0) return -1;
    std::vector<double> out;
    std::string err;
    if (h->debugTangentCheck(a[0], a[1], out, err, al) < 0) return fail("debug tangentCheck -- " + err);
    return outDoubles(out);
  }
  if (what == "failDump") {                                            // WP-232j (L4 diagnosis)
    std::string path;
    if (!readText("debug failDump <path>", path, TEXT_FILE)) return -1;
    int k = 20;
    if (path != "off" && OPS_GetNumRemainingInputArgs() > 0 && !readInt(k))
      return fail("debug failDump <path> [<k>] | off");
    if (leftover("debug failDump <path> [<k>] | off") < 0) return -1;
    if (h->setFailDump(path, k) < 0) return fail("debug failDump <path> [<k>] | off");
    return 0;
  }
  if (what == "packVersion") {                                         // WP-232j (L8)
    int v;
    const bool haveV = readInt(v);
    if (haveV && leftover() < 0) return -1;
    if (!haveV || h->setPackVersion(v) < 0) return fail("debug packVersion 1|2|3|4|5|6|7|8|9|10|11|12|13");   // WP-301: + 6; WP-303: + 7; WP-232n: + 8; WP-320: + 9; WP-318: + 10; WP-319: + 11; #1639: + 12; #1669: + 13
    return 0;
  }
  if (what == "affineCheck") {                                         // WP-232j (L1)
    double A[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0}, b[3] = {0, 0, 0};
    if (!readDoubles(nd * nd, A) || !readDoubles(nd, b))
      return fail("debug affineCheck <A: ndm*ndm, row-major> <b: ndm>");
    if (leftover("debug affineCheck <A: ndm*ndm, row-major> <b: ndm>") < 0) return -1;
    std::vector<double> out;
    std::string err;
    if (h->debugAffineCheck(A, b, out, err) < 0) return fail("debug affineCheck -- " + err);
    return outDoubles(out);
  }
  if (what == "reseed") {                                              // WP-232f re-seed test hook
    std::string m;
    if (!readText("debug reseed <when>", m)) return -1;
    if (leftover("debug reseed default|always|skip") < 0) return -1;
    if (m == "default") h->setDebugReseed(0);
    else if (m == "always") h->setDebugReseed(1);
    else if (m == "skip") h->setDebugReseed(2);
    else return fail("debug reseed default|always|skip");
    return 0;
  }
  if (what == "routeSLimit") {                                         // WP-232l (T7's scan; debug only)
    std::string m;
    if (!readText("debug routeSLimit <on | off>", m)) return -1;
    if (leftover("debug routeSLimit on|off") < 0) return -1;
    if (m == "on") h->setRouteSLimit(true);
    else if (m == "off") h->setRouteSLimit(false);
    else return fail("debug routeSLimit on|off");
    return 0;
  }
  if (what == "particleBlocks") {                                      // WP-232l (§7a Q1, Q2)
    const char *usage = "debug particleBlocks <p> <path> <s_u> <s_p> <s_v> <s_pd> <s_a> <s_pdd>";
    int p;
    if (!readInt(p) || OPS_GetNumRemainingInputArgs() < 7) return fail(usage);
    std::string path;
    if (!readText("debug particleBlocks <p> <path>", path, TEXT_FILE)) return -1;
    double s[6];
    if (!readDoubles(6, s)) return fail(usage);
    if (leftover(usage) < 0) return -1;
    std::string err;
    if (h->debugParticleBlocks(p, path, s, err) < 0) return fail("debug particleBlocks -- " + err);
    return 0;
  }
  if (what == "assemble") {                                            // WP-232l (§7a, T1)
    if (OPS_GetNumRemainingInputArgs() < 2) return fail("debug assemble <path> <dt>");
    std::string path;
    if (!readText("debug assemble <path>", path, TEXT_FILE)) return -1;
    double dt;
    if (!readDoubles(1, &dt)) return fail("debug assemble <path> <dt>");
    if (leftover("debug assemble <path> <dt>") < 0) return -1;
    LadrunoMPMAnalysisRefs none;
    std::string err;
    if (h->debugAssemble(path, dt, g_refs != 0 ? *g_refs : none, err) < 0)
      return fail("debug assemble -- " + err);
    return 0;
  }
  if (what == "activeNodes") {
    std::vector<long> act;
    E.activeNodes(act);
    std::vector<double> out(act.begin(), act.end());
    return outDoubles(out);
  }
  if (what == "contact") {                                             // WP-232m (§7)
    std::string which, onoff;
    if (!readText("debug contact <query>", which)) return -1;
    if (which == "record") {
      if (!readText("debug contact record <on | off>", onoff)) return -1;
      if (onoff != "on" && onoff != "off") return fail("debug contact record on|off");
      if (leftover("debug contact record on|off") < 0) return -1;
      E.contactRecord = onoff == "on";
      return 0;
    }
    if (leftover("debug contact [rows | nodes | grid | record on|off]") < 0) return -1;
    std::vector<double> out;
    if (!contactDebugQuery(E, which, out))
      return fail("debug contact [rows | nodes | grid | record on|off]");
    return outDoubles(out);
  }
  if (what == "seam") {                                                // WP-232n (§6.1, §6.2)
    std::string which;
    if (!readText("debug seam <ties>", which)) return -1;
    if (!which.empty() && which != "ties") return fail("debug seam [ties]");
    if (leftover("debug seam [ties]") < 0) return -1;
    std::vector<double> out;
    if (which.empty()) h->seamTally(out);
    else h->seamTies(out);
    return outDoubles(out);
  }
  if (what == "seamCheck") {                                           // WP-232n (§6.3, N0)
    double scale = 0.0;
    if (!readDoubles(1, &scale)) return fail("debug seamCheck <scale>");
    if (leftover("debug seamCheck <scale>") < 0) return -1;
    std::vector<double> out;
    std::string err;
    if (h->debugSeamCheck(scale, out, err) < 0) return fail("debug seamCheck -- " + err);
    return outDoubles(out);
  }
  if (what == "trialStateless") {
    int p = 0;
    double scale = 1e-3;
    if (!readInt(p) || !readDoubles(1, &scale))
      return fail("debug trialStateless <particleIdx> <strainScale>");
    if (leftover("debug trialStateless <particleIdx> <strainScale>") < 0) return -1;
    std::vector<double> out;
    std::string err;
    if (h->debugTrialStateless(p, scale, out, err) < 0)
      return fail("debug trialStateless -- " + err);
    return outDoubles(out);
  }
  return fail("debug -- unknown query '" + what + "'");
}

}  // namespace

// The double-valued queries (`mpm criticalTimeStep`, `mpm particleData <f>`,
// `mpm info time|summary`), shared by the shared entry and the classic-Tcl
// bridge. The bridge publishes them as Tcl double objects (full precision),
// because classic Tcl's OPS_SetDoubleOutput prints %35.20f, which does not
// round-trip below about 1e-3 (review Q8). Returns 1 (handled, `out` filled),
// 0 (not one of these queries), or -1 (an error, printed).
int ladrunoMPMDoubleQuery(Domain *dom, const std::vector<std::string> &a, std::vector<double> &out)
{
  out.clear();
  if (a.empty()) return 0;
  const std::string &sub = a[0];
  const bool q = sub == "criticalTimeStep" || sub == "particleData" || sub == "condForce" ||
                 sub == "particleResponse" ||                          // WP-232k (D16)
                 (sub == "info" && a.size() > 1 && (a[1] == "time" || a[1] == "summary" ||
                                                     a[1] == "dtHistory" || a[1] == "gridNodeTags" ||
                                                     a[1] == "materials" ||
                                                     a[1] == "volume" ||       // WP-320
                                                     a[1] == "baseAcceleration" ||   // #1639
                                                     a[1] == "tie" ||                // #1669
                                                     a[1] == "gridPressure")) ||  // WP-232l route S
                 (sub == "debug" && a.size() > 1 && a[1] == "contact" &&       // WP-232m (§7)
                  (a.size() == 2 || (a.size() == 3 && (a[2] == "rows" || a[2] == "nodes" ||
                                                       a[2] == "grid")))) ||
                 (sub == "debug" && a.size() > 1 &&                            // WP-232n (§6)
                  ((a[1] == "seam" && (a.size() == 2 || (a.size() == 3 && a[2] == "ties"))) ||
                   (a[1] == "seamCheck" && a.size() == 3)));
  if (!q) return 0;
  if (ladruno_parallelBuild())
    return fail("-- refused in OpenSeesSP / OpenSeesMP: v1 MPM is serial (ADR 232 §5.1)");
  LadrunoMPMPattern *h = host(dom, sub.c_str());
  if (h == 0) return -1;
  ladruno_mpm::Engine &E = h->engine();
  if (sub == "debug" && a[1] == "seam") {          // WP-232n: `mpm debug seam [ties]`
    if (a.size() > 2) h->seamTies(out);
    else h->seamTally(out);
    return 1;
  }
  if (sub == "debug" && a[1] == "seamCheck") {     // WP-232n: `mpm debug seamCheck <scale>`
    char *end = 0;
    const double scale = std::strtod(a[2].c_str(), &end);
    if (refuseText("debug seamCheck <scale>", a[2]) < 0) return -1;     // strtod reads "" as 0
    if (end == 0 || *end != '\0') return fail("debug seamCheck <scale>");
    std::string err;
    if (h->debugSeamCheck(scale, out, err) < 0) return fail("debug seamCheck -- " + err);
    return 1;
  }
  // WP-1435 (R1): the names are texts. Classic Tcl hands over its own arguments, without readText
  const char *slot = sub == "particleData" ? "particleData <field>" : sub == "condForce" ? "condForce <name>"
                   : sub == "particleResponse" ? "particleResponse <response>"
                   : sub == "criticalTimeStep" ? "criticalTimeStep <drainedPencil | undrainedPencil>" : 0;
  const size_t at = sub == "particleResponse" && a.size() > 1 && a[1] == "-size" ? 2 : 1;
  if (slot != 0 && a.size() > at && refuseText(slot, a[at]) < 0) return -1;
  // they take one name; the material responses are one word each too (no admitted material reads a
  // second one)
  if (sub == "particleData" || sub == "condForce" || sub == "info") {
    if (refuseLeftover(a, 2) < 0) return -1;
  } else if (sub == "particleResponse") {
    if (refuseLeftover(a, (a.size() > 1 && a[1] == "-size") ? 3 : 2,
                       "particleResponse [-size] <response>: one response name") < 0)
      return -1;
  }
  if (sub == "debug") {                  // WP-232m: `mpm debug contact [rows | nodes | grid]`
    contactDebugQuery(E, a.size() > 2 ? a[2] : std::string(), out);
    return 1;
  }
  if (sub == "criticalTimeStep") {
    if (h->restoreRefused())                   // WP-301 round 5
      return fail("criticalTimeStep -- a restore of this host failed after it began to overwrite"
                  " it; refused until a restore succeeds");
    // WP-301 (round 4): a failed mode-F restore leaves no particle materials to read
    if (!h->materialsComplete())
      return fail("criticalTimeStep -- the particle materials are incomplete (a failed restore?);"
                  " refused");
    // WP-232l (interface §5, A6): the discrete drained / undrained pencil, 2 / omega_max
    if (a.size() > 1 && (a[1] == "drainedPencil" || a[1] == "undrainedPencil")) {
      std::string err;
      if (refuseLeftover(a, 2) < 0) return -1;
      const double v = h->pencilTimeStep(a[1] == "undrainedPencil", err, true);
      if (!err.empty()) return fail("criticalTimeStep " + a[1] + " -- " + err);
      out.assign(1, v);
      return 1;
    }
    if (refuseLeftover(a, 1, "criticalTimeStep [drainedPencil | undrainedPencil]") < 0) return -1;
    out.assign(1, h->criticalTimeStep());
    return 1;
  }
  if (sub == "info" && a.size() > 1 && a[1] == "gridPressure") {   // WP-232l: [id, p, p^] per node
    out = h->gridPressure();
    return 1;
  }
  if (sub == "particleData") {
    if (a.size() < 2) return fail("particleData <field>");
    if (a[1] == "sigZZ") {                // WP-232k (D16)
      std::string err;
      if (h->particleSigZZ(out, err) < 0) return fail("particleData sigZZ -- " + err);
      return 1;
    }
    if (a[1] == "antiLocking") {         // WP-232j (F1): last accepted step, 0 / 1 averaged / 2 fallback
      out.assign(E.P.size(), 0.0);
      if ((int)E.alFlag.size() == E.P.size())
        for (int p = 0; p < E.P.size(); p++) out[p] = E.alFlag[p];
      return 1;
    }
    if (a[1] == "opening") {             // WP-320: the committed gaps
      for (int p = 0; p < E.P.size(); p++) out.push_back(h->particleOpening(p));
      return 1;
    }
    return particleField(E.P, a[1], out) < 0 ? -1 : 1;
  }
  if (sub == "particleResponse") {       // WP-232k (D16)
    std::vector<std::string> args(a.begin() + 1, a.end());
    bool sizeOnly = false;
    if (!args.empty() && args[0] == "-size") { sizeOnly = true; args.erase(args.begin()); }
    std::string err;
    if (h->particleResponse(args, sizeOnly, out, err) < 0) return fail("particleResponse -- " + err);
    return 1;
  }
  if (sub == "condForce") {
    if (a.size() < 2) return fail("condForce <name>");
    std::string err;
    if (h->condForce(a[1], out, err) < 0) return fail("condForce -- " + err);
    return 1;
  }
  if (a[1] == "time") { out.assign(1, dom->getCurrentTime()); return 1; }
  if (a[1] == "dtHistory") { out = h->dtHistory(); return 1; }
  if (a[1] == "gridNodeTags") { h->gridNodeTags(out); return 1; }
  if (a[1] == "materials") { h->materialsInfo(out); return 1; }       // WP-232k (D16)
  if (a[1] == "baseAcceleration") { h->baseInfo(out); return 1; }     // #1639
  if (a[1] == "tie") {                                                 // #1669
    for (int d = 0; d < E.ndm(); d++) out.push_back(E.grid.isTied(d) ? 1.0 : 0.0);
    return 1;
  }
  if (a[1] == "volume") {                                              // WP-320
    double v[4];
    h->volumeInfo(v);
    out.assign(v, v + 4);
    return 1;
  }
  ladruno_mpm::summary(E.P, E.ndm(), out);   // WP-309: shared with the ON_DOMAIN series
  return 1;
}

int OPS_LadrunoMPM(void);

// The engine bridges (WP-232f, interface §4): classic Tcl (commands.cpp) and
// Python / DL Tcl (OPS_LadrunoMPMDL, OpenSeesCommands.cpp) hand in the user's
// analysis; `mpm analyze` in mode A uses it.
int OPS_LadrunoMPMWithAnalysis(StaticAnalysis *sa, DirectIntegrationAnalysis *ta,
                               StaticIntegrator *si, TransientIntegrator *ti,
                               ConstraintHandler *handler, LinearSOE *soe, int pardisoMatType)
{
  LadrunoMPMAnalysisRefs r;
  r.sa = sa;
  r.ta = ta;
  r.si = si;
  r.ti = ti;
  r.handler = handler;
  r.soe = soe;                       // WP-232j (K3): the symmetric-storage refusal
  r.pardisoMatType = pardisoMatType;
  r.bridged = true;
  const LadrunoMPMAnalysisRefs *saved = g_refs;
  g_refs = &r;
  const int rc = OPS_LadrunoMPM();
  g_refs = saved;
  return rc;
}

int OPS_LadrunoMPM(void)
{
  if (ladruno_parallelBuild())
    return fail("-- refused in OpenSeesSP / OpenSeesMP: v1 MPM is serial (ADR 232 §5.1)");
  Domain *dom = OPS_GetDomain();
  if (dom == 0) return fail("-- no Domain");
  g_nArgs = OPS_GetNumRemainingInputArgs();      // WP-1435 (R1): for the leftover check
  if (g_nArgs < 1)
    return fail("<grid|body|particles|units|output|shift|particle|velocity|particleVelocity|particleBodyForce|"
                "stress|fix|wall|tie|contact|gravity|timeSeries|baseAcceleration|damping|flip|"
                "massCutoff|safety|criticalTimeStep|analyze|reset|info|particleData|debug|mode|solver|gridvel|"
                "condForce|pforce|emptyNodes|cut|tagBase|rayleigh|antiLocking|opening|stage|particleResponse|"
                "particleAcceleration|kinematics|tangent|plate|traction|twoPhase|particlePressure|porePressure|"
                "pfix|pressureBlend|pressureCutoff|seam> ...");
  const int odd = firstUnreadable();
  std::string sub;
  if (odd != 1 && !readText("<sub-command>", sub)) return -1;
  if (odd > 0)
    return fail((odd > 1 ? sub + " " : std::string()) + "-- argument " + std::to_string(odd) +
                " of `mpm` is neither a text nor a number (in Python, give str(..) of a path object and"
                " int(..) of a numpy integer). Refused, nothing changed");
  if (sub == "grid") return cmdGrid(dom);
  if (sub == "seam") {                   // WP-232n (§1.3): its own no-grid message
    LadrunoMPMPattern *hs = ladrunoMPMFindHost(dom);
    if (hs == 0) return fail("seam -- needs `mpm grid` first (the row is checked against the grid's ndm)");
    return cmdSeam(hs);
  }
  if (sub == "tie") return cmdTie(dom);  // #1669: its own no-grid message too

  LadrunoMPMPattern *h = host(dom, sub.c_str());
  if (h == 0) return -1;
  ladruno_mpm::Engine &E = h->engine();
  const int nd = E.ndm();

  if (sub == "body") return cmdBody(h);
  if (sub == "particle") return cmdParticle(h);
  if (sub == "particles") {
    // mpm particles -file <path>: a Contract-1 set (232a §1), opened as given
    std::string opt, path;
    if (!readText("particles <-file>", opt)) return -1;
    if (opt != "-file" || OPS_GetNumRemainingInputArgs() < 1) return fail("particles -file <path>");
    if (!readText("particles -file <path>", path, TEXT_FILE)) return -1;
    if (leftover("particles -file <path>: one file per command") < 0) return -1;
    const int n = h->loadParticleSet(path);
    if (n < 0) return -1;
    return outInt(n);
  }
  if (sub == "units") {
    // mpm units <L> <F> <T> [-system <id>]
    if (OPS_GetNumRemainingInputArgs() < 3) return fail("units <L> <F> <T> [-system <id>]");
    std::string L, F, T, opt, system;
    if (!readText("units <L>", L, TEXT_UNIT) || !readText("units <F>", F, TEXT_UNIT) ||
        !readText("units <T>", T, TEXT_UNIT))
      return -1;
    if (OPS_GetNumRemainingInputArgs() >= 2) {
      if (!readText("units <-system>", opt)) return -1;
      if (opt != "-system") OPS_ResetCurrentInputArg(-1);
      else if (!readText("units -system <id>", system, TEXT_UNIT)) return -1;
    }
    if (leftover("units <L> <F> <T> [-system <id>]") < 0) return -1;
    std::string err;
    if (h->setUnits(L, F, T, system, err) < 0) return fail("units -- " + err);
    return 0;
  }
  if (sub == "output") {
    // mpm output <path> [-every <N> | -dt <dt>] [-fields <F>...] [-compress <k>]
    // mpm output -close
    if (OPS_GetNumRemainingInputArgs() < 1) return fail("output <path> [-every N | -dt dt] [-fields ...] [-compress k] | -close");
    std::string first;
    if (!readText("output <path>", first, TEXT_FILE)) return -1;
    if (first == "-close") {
      if (leftover("output -close takes nothing else") < 0) return -1;
      h->closeOutput();
      return 0;
    }
    ladruno_mpm_io::WriterConfig cfg;
    cfg.path = first;
    std::vector<std::string> fields;
    bool explicitFields = false, haveEvery = false, haveDt = false;
    while (OPS_GetNumRemainingInputArgs() > 0) {
      std::string opt;
      if (!readText("output <option>", opt)) return -1;
      if (opt == "-every") {
        if (!readInt(cfg.every) || cfg.every < 1) return fail("output -every needs N >= 1");
        haveEvery = true;
      } else if (opt == "-dt") {
        if (!readDoubles(1, &cfg.dtOut) || !(cfg.dtOut > 0.0)) return fail("output -dt needs dt > 0");
        haveDt = true;
      } else if (opt == "-flush") {
        if (!readDoubles(1, &cfg.flushSeconds)) return fail("output -flush needs seconds (<= 0, the default: after every output)");
      } else if (opt == "-compress") {
        if (!readInt(cfg.compress) || cfg.compress < 0 || cfg.compress > 9) return fail("output -compress needs 0..9");
      } else if (opt == "-fields") {
        explicitFields = true;
        while (OPS_GetNumRemainingInputArgs() > 0) {
          std::string f;
          if (!readText("output -fields <field>", f)) return -1;
          if (!f.empty() && f[0] == '-') { OPS_ResetCurrentInputArg(-1); break; }
          if (f.compare(0, 6, "STATE_") == 0)
            return fail("output -fields " + f + " -- v1 admits no STATE_ token (the guide lists the admitted ones)");
          if (f == ladruno_mpm_io::SIDE_CROSSINGS)                         // #1669
            return fail("output -- SIDE_CROSSINGS is written by itself when sides are tied. Refused, nothing changed");
          if (ladruno_mpm_io::ParticleWriter::components(f, nd).empty())
            return fail("output -fields " + f + " -- not a v1 particle field (POSITION VELOCITY STRESS "
                        "STRAIN VOLUME GIMP_HALF_LENGTH DEFORMATION_GRADIENT PORE_PRESSURE)");
          fields.push_back(f);
        }
      } else {
        OPS_ResetCurrentInputArg(-1);
        break;
      }
    }
    if (leftover("output <path> [-every <N> | -dt <dt>] [-fields <F>..] [-compress <k>] [-flush <s>]") < 0)
      return -1;
    if (haveEvery && haveDt)
      return fail("output -- -every and -dt exclude each other, and both are given. Refused, nothing changed");
    if (!explicitFields) fields = {"VELOCITY", "STRESS", "VOLUME"};
    cfg.fields.push_back("POSITION");          // always written, always first
    for (const std::string &f : fields)
      if (std::find(cfg.fields.begin(), cfg.fields.end(), f) == cfg.fields.end())
        cfg.fields.push_back(f);
    std::string err;
    if (h->setOutput(cfg, err) < 0) return fail("output -- " + err);
    return 0;
  }
  if (sub == "shift") {
    // mpm shift <body> <dx..>: translate a seeded body before the first step (A5)
    int body;
    double dx[3] = {0, 0, 0};
    if (!readInt(body) || !readDoubles(nd, dx)) return fail("shift <body> <dx..>");
    if (leftover("ndm is " + std::to_string(nd) + ": shift takes " + std::to_string(nd) + " values") < 0)
      return -1;
    if (h->hasStepped()) return fail("shift -- particles cannot move by hand after the first step");
    const std::string why = h->noSuchBody(body);      // WP-1435 (R5)
    if (!why.empty()) return fail("shift -- " + why);
    return outInt(E.shiftBody(body, dx));
  }
  if (sub == "velocity") return cmdVelocity(h);
  if (sub == "particleBodyForce" || sub == "particleVelocity") {
    // WP-232i B11 / B12: one flat list, ndm per particle, in storage order
    std::vector<double> v;
    std::string err;
    if (sub == "particleBodyForce" && OPS_GetNumRemainingInputArgs() == 1) {
      std::string only;
      if (!readText("particleBodyForce <values | -clear>", only)) return -1;
      if (only == "-clear") { E.bodyForce.clear(); return 0; }
      OPS_ResetCurrentInputArg(-1);
    }
    const int n = OPS_GetNumRemainingInputArgs();
    v.resize(n > 0 ? n : 0);
    if (n > 0 && !readDoubles(n, v.data())) return fail(sub + " -- every value must be a number");
    const int rc = (sub == "particleBodyForce") ? h->setParticleBodyForce(v, err)
                                                : h->setParticleVelocity(v, err);
    if (rc < 0) return fail(sub + " -- " + err);
    return 0;
  }
  if (sub == "stress") return cmdStress(h);
  if (sub == "fix") return cmdFix(h, false);
  if (sub == "wall") return cmdFix(h, true);
  if (sub == "contact") return cmdContact(h);         // WP-232m
  if (sub == "gravity") {
    double g[3] = {0, 0, 0};
    if (!readDoubles(nd, g)) return fail("gravity needs ndm values");
    if (leftover("ndm is " + std::to_string(nd) + ": gravity takes " + std::to_string(nd) + " values") < 0)
      return -1;
    for (int d = 0; d < 3; d++) E.par.gravity[d] = g[d];
    return 0;
  }
  if (sub == "timeSeries") {
    int ts;
    if (!readInt(ts)) return fail("timeSeries <tsTag>");
    if (leftover() < 0) return -1;
    TimeSeries *s = OPS_getTimeSeries(ts);       // a copy
    if (s == 0) return fail("timeSeries -- no time series " + std::to_string(ts));
    h->setTimeSeries(s);
    return 0;
  }
  if (sub == "baseAcceleration") return cmdBaseAcceleration(h);     // #1639
  if (sub == "damping") {
    std::string kind;
    if (!readText("damping <local>", kind)) return -1;
    if (kind != "local") return fail("damping local <alpha>");
    double a;
    if (!readDoubles(1, &a) || !(a >= 0.0 && a < 1.0)) return fail("damping local -- alpha in [0, 1)");
    if (leftover() < 0) return -1;
    E.par.damping = a;
    return 0;
  }
  if (sub == "flip") {
    double a;
    if (!readDoubles(1, &a) || !(a >= 0.0 && a <= 1.0)) return fail("flip -- the FLIP fraction is in [0, 1]");
    if (leftover() < 0) return -1;
    E.par.flip = a;
    return 0;
  }
  if (sub == "massCutoff") {
    double a;
    if (!readDoubles(1, &a) || !(a >= 0.0)) return fail("massCutoff -- c_m >= 0");
    if (leftover() < 0) return -1;
    h->setMassCutoffUser(a);      // wins in both modes (mode-A default 5e-2 with renormalize, mode F 1e-10)
    return 0;
  }
  if (sub == "mode") {
    std::string m, opt;
    if (!readText("mode <mode>", m)) return -1;
    LadrunoMPMPattern::Mode md;
    if (m == "explicit") md = LadrunoMPMPattern::MODE_EXPLICIT;
    else if (m == "implicit") md = LadrunoMPMPattern::MODE_IMPLICIT;
    else if (m == "quasiStatic") md = LadrunoMPMPattern::MODE_QUASISTATIC;
    else return fail("mode explicit|implicit|quasiStatic [-matrixFree]");
    bool reqMF = false;
    if (OPS_GetNumRemainingInputArgs() > 0) {
      if (!readText("mode <option>", opt)) return -1;
      if (opt == "-matrixFree") {
        if (md == LadrunoMPMPattern::MODE_EXPLICIT)
          return fail("mode explicit cannot take -matrixFree");
        reqMF = true;
      } else {
        OPS_ResetCurrentInputArg(-1);
      }
    }
    if (leftover("mode explicit|implicit|quasiStatic [-matrixFree]") < 0) return -1;
    std::string err;
    if (h->setMode(md, err) < 0) return fail("mode -- " + err);
    if (reqMF) {
      ladruno_mpm::MFConfig cfg = h->matrixFreeConfig();
      if (h->setMatrixFreeSolver(true, cfg, err) < 0) return fail("mode -matrixFree -- " + err);
    }
    return 0;
  }
  if (sub == "solver") {
    std::string s;
    if (!readText("solver <solver>", s)) return -1;
    if (s != "direct" && s != "matrixFree")
      return fail("solver direct|matrixFree [-tol t] [-maxIter n] [-krylov m] [-restarts r] [-newmark g b] [-jvp tangent|fd] [-precond block|diag|twoLevel] [-coarseIncrements 0|1] [-coarseAfter n]");
    ladruno_mpm::MFConfig cfg = h->matrixFreeConfig();
    bool coarseOpt = false;                              // WP-1483: an option of -precond twoLevel was given
    while (s == "matrixFree" && OPS_GetNumRemainingInputArgs() > 0) {
      std::string opt, m;
      if (!readText("solver <option>", opt)) return -1;
      if (opt == "-tol") {
        if (!readDoubles(1, &cfg.tol) || !(cfg.tol > 0.0)) return fail("solver -tol needs > 0");
      } else if (opt == "-maxIter") {
        if (!readInt(cfg.maxNewton) || cfg.maxNewton < 1) return fail("solver -maxIter needs >= 1");
      } else if (opt == "-krylov") {
        if (!readInt(cfg.gmresRestart) || cfg.gmresRestart < 1) return fail("solver -krylov needs >= 1");
      } else if (opt == "-restarts") {
        if (!readInt(cfg.maxRestarts) || cfg.maxRestarts < 1) return fail("solver -restarts needs >= 1");
      } else if (opt == "-newmark") {
        double gb[2];
        if (!readDoubles(2, gb) || !(gb[1] > 0.0)) return fail("solver -newmark <gamma> <beta > 0>");
        cfg.newmarkGamma = gb[0];
        cfg.newmarkBeta  = gb[1];
        cfg.newmarkExplicit = true;
      } else if (opt == "-jvp") {
        if (OPS_GetNumRemainingInputArgs() < 1) return fail("solver -jvp tangent|fd");
        if (!readText("solver -jvp <kind>", m)) return -1;
        if (m == "tangent") cfg.useExactTangent = true;
        else if (m == "fd") cfg.useExactTangent = false;
        else return fail("solver -jvp expects tangent or fd");
        cfg.tangentPinned = cfg.useExactTangent;         // WP-1478: asked for, not the default
      } else if (opt == "-precond") {
        if (OPS_GetNumRemainingInputArgs() < 1) return fail("solver -precond block|diag|twoLevel");
        if (!readText("solver -precond <kind>", m)) return -1;
        if (m != "block" && m != "diag" && m != "twoLevel")
          return fail("solver -precond expects block, diag or twoLevel");
        cfg.useBlockJacobi = (m != "diag");
        cfg.twoLevel = (m == "twoLevel");                // WP-1483
      } else if (opt == "-coarseIncrements") {
        int flag = 0;
        if (!readInt(flag) || (flag != 0 && flag != 1)) return fail("solver -coarseIncrements 0|1");
        cfg.coarseIncrements = (flag == 1);
        coarseOpt = true;
      } else if (opt == "-coarseAfter") {
        if (!readInt(cfg.coarseAfter) || cfg.coarseAfter < 0) return fail("solver -coarseAfter needs >= 0");
        coarseOpt = true;
      } else if (opt == "-openmp") {
        int flag = 0;
        if (!readInt(flag)) return fail("solver -openmp 0|1");
        if (flag != 0 && LADRUNO_MUTATE_MPM != ladruno_mpm::MUT_A_SKIP)       // WP-1435: it was ignored
          return fail("solver -openmp 1 has no effect in any mode: the threads come from"
                      " `ladrunoThreads <n>`. Refused, nothing changed");
        cfg.useOpenMP = (flag != 0);
      } else {
        OPS_ResetCurrentInputArg(-1);
        break;
      }
    }
    if (leftover(s == "direct" ? "solver direct takes no option: they belong to `mpm solver matrixFree`"
                               : "solver matrixFree [-tol t] [-maxIter n] [-krylov m] [-restarts r]"
                                 " [-newmark g b] [-jvp tangent|fd] [-precond block|diag|twoLevel]"
                                 " [-coarseIncrements 0|1] [-coarseAfter n]") < 0)
      return -1;
    if (coarseOpt && !cfg.twoLevel)
      return fail("solver -coarseIncrements / -coarseAfter need -precond twoLevel. Refused, nothing changed");
    std::string err;
    if (h->setMatrixFreeSolver(s == "matrixFree", cfg, err) < 0) return fail("solver -- " + err);
    return 0;
  }
  if (sub == "gridvel") return cmdGridVel(h);
  if (sub == "stage") {                                                // WP-232k (D7-D9)
    int tag, st;
    if (!readInt(tag) || !readInt(st))
      return fail("stage <matTag> <s> (s as the material reads it: LadrunoSANISAND 0/1, LadrunoHS"
                  " 0/1, DruckerPrager 0/1/2)");
    if (leftover("stage <matTag> <s>") < 0) return -1;
    std::string err;
    const int n = h->stageWalk(tag, st, err);
    if (n < 0) return fail("stage -- " + err);
    return outInt(n);
  }
  if (sub == "pforce") {
    int body;
    double lo[3], hi[3], f[3];
    std::string shape;
    const char *usage = "pforce <body> box <lo..> <hi..> <f..>";
    if (!readInt(body)) return fail(usage);
    if (!readText("pforce <body> <box>", shape)) return -1;
    if (shape != "box" || !readDoubles(nd, lo) || !readDoubles(nd, hi) || !readDoubles(nd, f)) return fail(usage);
    if (leftover("pforce <body> box <lo..> <hi..> <f..>, each of ndm values") < 0) return -1;
    std::string err;
    const int n = h->addPointForce(body, lo, hi, f, err);
    if (n < 0) return fail("pforce -- " + err);
    return outInt(n);
  }
  if (sub == "antiLocking") {                                          // WP-232j (K3)
    std::string m;
    if (!readText("antiLocking <method>", m)) return -1;
    if (m != "off" && m != "fbar") return fail("antiLocking off|fbar");
    if (leftover("antiLocking off|fbar") < 0) return -1;
    std::string err;
    if (h->setAntiLocking(m == "fbar" ? 1 : 0, err) < 0) return fail("antiLocking -- " + err);
    return 0;
  }
  if (sub == "opening") {                                              // WP-320
    std::string m;
    if (!readText("opening <switch>", m)) return -1;
    if (m != "off" && m != "closed") return fail("opening off | closed");
    if (leftover("opening off | closed") < 0) return -1;
    std::string err;
    if (h->setOpening(m == "closed" ? 1 : 0, err) < 0) return fail("opening -- " + err);
    return 0;
  }
  if (sub == "emptyNodes") {
    std::string m;
    if (!readText("emptyNodes <treatment>", m)) return -1;
    const char *usage = "emptyNodes exclude | renormalize | ghost <gamma >= 0>";
    double g;
    if (m == "exclude") g = LadrunoMPMPattern::EMPTY_EXCLUDE;
    else if (m == "renormalize") g = LadrunoMPMPattern::EMPTY_RENORMALIZE;
    else if (m != "ghost" || !readDoubles(1, &g) || !(g >= 0.0)) return fail(usage);
    if (leftover(usage) < 0) return -1;
    h->setEmptyNodes(g);
    return 0;
  }
  if (sub == "cut") {
    double fct;
    int k;
    if (!readDoubles(1, &fct) || !readInt(k) || !(fct > 1.0) || k < 0)
      return fail("cut <factor > 1> <maxCuts >= 0>");
    if (leftover("cut <factor> <maxCuts>") < 0) return -1;
    h->setCut(fct, k);
    return 0;
  }
  if (sub == "tagBase") {
    int nb, eb;
    if (!readInt(nb) || !readInt(eb)) return fail("tagBase <nodeBase> <eleBase>");
    if (leftover("tagBase <nodeBase> <eleBase>") < 0) return -1;
    std::string err;
    if (h->setTagBases(nb, eb, err) < 0) return fail("tagBase -- " + err);
    return 0;
  }
  if (sub == "rayleigh") {
    double r[2];
    if (!readDoubles(2, r)) return fail("rayleigh <alphaM> <betaK> (betaK0 / betaKc are refused at particles)");
    if (leftover("rayleigh <alphaM> <betaK>: betaK0 and betaKc are refused at particles") < 0) return -1;
    h->setRayleighMPM(r[0], r[1]);
    return 0;
  }
  if (sub == "safety") {
    double a;
    if (!readDoubles(1, &a) || !(a > 0.0) || a > 1.0) return fail("safety -- s in (0, 1]");
    if (leftover() < 0) return -1;
    E.par.safety = a;
    return 0;
  }
  // ---- WP-232l: two-phase particles (tests/mpm_twophase_interface.md) -----------------
  if (sub == "twoPhase") return cmdTwoPhase(h);
  if (sub == "pfix") {
    double p0;
    std::string face;
    if (!readText("pfix <face>", face)) return -1;
    const int f = ladruno_mpm::faceIndex(face);
    if (f < 0 || !readDoubles(1, &p0)) return fail("pfix <face> <p0> (p0 = 0: drained)");
    if (leftover("One face per command: mpm pfix <face> <p0>") < 0) return -1;
    std::string err;
    if (h->setPfix(f, p0, err) < 0) return fail("pfix -- " + err);
    return 0;
  }
  if (sub == "plate") {
    double F;
    std::string face;
    if (!readText("plate <face>", face)) return -1;
    const int f = ladruno_mpm::faceIndex(face);
    if (f < 0 || !readDoubles(1, &F)) return fail("plate <face> <F> (total normal force into the body, x lambda)");
    if (leftover("plate <face> <F>: one total normal force, no box") < 0) return -1;
    std::string err;
    if (h->setPlate(f, F, err) < 0) return fail("plate -- " + err);
    return 0;
  }
  if (sub == "traction") {
    const char *usage = "traction <name> <face> <lo..> <hi..> <t..>";
    if (OPS_GetNumRemainingInputArgs() < 2) return fail(usage);
    std::string name, face;                                // a number is a name too
    if (!readText("traction <name>", name) || !readText("traction <name> <face>", face)) return -1;
    const int f = ladruno_mpm::faceIndex(face);
    double lo[3], hi[3], t[3];
    if (f < 0 || !readDoubles(nd, lo) || !readDoubles(nd, hi) || !readDoubles(nd, t)) return fail(usage);
    if (leftover("traction <name> <face> <lo..> <hi..> <t..>, each of ndm values") < 0) return -1;
    std::string err;
    if (h->addTraction(name, f, lo, hi, t, err) < 0) return fail("traction -- " + err);
    return 0;
  }
  if (sub == "kinematics") {
    std::string m;
    if (!readText("kinematics <kind>", m)) return -1;
    if (m != "small" && m != "hypo") return fail("kinematics small|hypo");
    if (leftover("kinematics small|hypo") < 0) return -1;
    std::string err;
    if (h->setKinematics(m == "small" ? 1 : 0, err) < 0) return fail("kinematics -- " + err);
    return 0;
  }
  if (sub == "tangent") {                                              // WP-318
    std::string m;
    if (!readText("tangent <matrix>", m)) return -1;
    if (m != "full" && m != "reduced") return fail("tangent full|reduced");
    if (leftover("tangent full|reduced") < 0) return -1;
    h->setTangentFull(m == "full");
    return 0;
  }
  if (sub == "pressureCutoff") {                                       // ruling c84f71fb3
    double c;
    if (!readDoubles(1, &c) || !(c >= 0.0)) return fail("pressureCutoff <c >= 0> (route S's p cutoff)");
    if (leftover() < 0) return -1;
    E.par.pCut = c;
    return 0;
  }
  if (sub == "pressureBlend") {
    double a;
    std::string err;
    if (!readDoubles(1, &a)) return fail("pressureBlend <alpha_p in [0, 1]>");
    if (leftover() < 0) return -1;
    if (h->setPressureBlend(a, err) < 0) return fail("pressureBlend -- " + err);
    return 0;
  }
  if (sub == "particlePressure" || sub == "particleAcceleration") {
    const int n = OPS_GetNumRemainingInputArgs();
    std::vector<double> v(n > 0 ? n : 0);
    if (n > 0 && !readDoubles(n, v.data())) return fail(sub + " -- every value must be a number");
    std::string err;
    const int rc = (sub == "particlePressure") ? h->setParticlePressure(v, err)
                                               : h->setParticleAcceleration(v, err);
    if (rc < 0) return fail(sub + " -- " + err);
    return 0;
  }
  if (sub == "porePressure") {
    int body;
    double pv;
    std::string kind;
    if (!readInt(body)) return fail("porePressure <body> uniform <p>");
    if (!readText("porePressure <body> <uniform>", kind)) return -1;
    if (kind != "uniform" || !readDoubles(1, &pv)) return fail("porePressure <body> uniform <p>");
    if (leftover("porePressure <body> uniform <p>") < 0) return -1;
    std::string err;
    const int n = h->setBodyPorePressure(body, pv, err);
    if (n < 0) return fail("porePressure -- " + err);
    return outInt(n);
  }
  if (sub == "criticalTimeStep" || sub == "particleData" || sub == "condForce" ||
      sub == "particleResponse" || (sub == "info" && OPS_GetNumRemainingInputArgs() > 0)) {
    std::vector<std::string> a(1, sub);
    for (const std::string &t : peekRest()) a.push_back(t);     // every token (WP-1435: the query refuses the surplus)
    std::vector<double> out;
    const int q = ladrunoMPMDoubleQuery(dom, a, out);
    if (q < 0) return -1;
    // a scalar query answers a scalar (criticalTimeStep, info time); the rest are lists
    const bool scalar = sub == "criticalTimeStep" || (sub == "info" && a.size() > 1 && a[1] == "time");
    if (q > 0) return scalar ? outDouble(out[0]) : outDoubles(out);
    if (sub == "particleData") return fail("particleData <field>");
    if (sub == "condForce") return fail("condForce <name>");
    if (sub == "particleResponse") return fail("particleResponse [-size] <args..>");
  }
  if (sub == "analyze") {
    int n;
    double dt;
    if (!readInt(n) || !readDoubles(1, &dt)) return fail("analyze <nSteps> <dt>");
    if (leftover("analyze <nSteps> <dt>") < 0) return -1;
    if (h->restoreRefused())                   // WP-301 round 5
      return fail("analyze -- a restore of this host failed after it began to overwrite it; the"
                  " state is not consistent: refused until a restore succeeds");
    {                                          // WP-306 (#1128): one refusal for all three paths
      const std::string gv = h->startlessGridVel();
      if (!gv.empty()) {
        opserr << "ERROR mpm analyze -- " << gv.c_str() << "\n";
        return -1;
      }
    }
    if (h->mode() != LadrunoMPMPattern::MODE_EXPLICIT) {
      LadrunoMPMAnalysisRefs none;
      if (h->matrixFreeSolver()) {
        if (h->analyzeMatrixFree(n, dt, g_refs != 0 ? *g_refs : none) < 0) return -1;
        return outInt(0);
      }
      if (h->analyzeImplicit(n, dt, g_refs != 0 ? *g_refs : none) < 0) return -1;
      return outInt(0);
    }
    if (h->analyze(n, dt) < 0) return -1;
    return outInt(0);
  }
  if (sub == "reset") {
    if (leftover() < 0) return -1;
    if (h->restoreRefused())                   // WP-301 round 5
      return fail("reset -- a restore of this host failed after it began to overwrite it;"
                  " refused until a restore succeeds");
    return h->reset();
  }
  if (sub == "info") {
    std::string what;
    if (!readText("info <name>", what)) return -1;
    if (what.empty()) what = "numParticles";
    if (what != "twoPhase" && leftover() < 0) return -1;
    if (what == "numParticles") return outInt(E.P.size());
    if (what == "epoch") return outInt(h->particleEpoch());
    if (what == "basis") return outInt((int)E.par.basis);            // WP-232i (G7)
    if (what == "antiLocking") return outInt(E.par.antiLocking);     // WP-232j (L8)
    if (what == "antiLockingCounts") {                               // WP-232j (F1)
      std::vector<double> c = {(double)E.alAveraged, (double)E.alFallback};
      return outDoubles(c);
    }
    if (what == "twoPhase") {                                        // WP-232l (P12)
      int body;
      if (!readInt(body)) return fail("info twoPhase <body>");
      if (leftover("info twoPhase <body>") < 0) return -1;
      std::vector<double> out;
      std::string err;
      if (h->twoPhaseInfo(body, out, err) < 0) return fail("info twoPhase -- " + err);
      return outDoubles(out);
    }
    bool ok = false;
    const long long c = h->infoCounter(what, ok);
    if (ok && what.compare(0, 6, "mfWall") == 0) return outDouble((double)c);   // #1590: an int ends after 36 minutes
    if (ok) return outInt((int)c);
    return fail("info -- numParticles, epoch, basis, antiLocking, antiLockingCounts, opening, volume, time, summary, materials,"
                " baseAcceleration, tie,"
                " g2p, acceptedSteps, retries, dtHistory, domainChanges, connectivityChanges,"
                " gridNodes, gridNodeTags, gridPressure, twoPhase <body>, mode, tangent, matrixFree,"
                " mfNewtonIters, mfKrylovIters, mfResEvals, mfMatVecs, mfFdFallbacks, mfNonMonotone,"
                " mfWallP2GUs, mfWallResUs, mfWallMatVecUs, mfCoarseBuilds, mfCoarseFallbacks,"
                " mfCoarseDofs, mfWallCoarseUs or failDump");
  }
  if (sub == "debug") return cmdDebug(h);
  return fail("-- unknown sub-command '" + sub + "'");
}
