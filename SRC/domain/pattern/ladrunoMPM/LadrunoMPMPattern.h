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
// LadrunoMPMPattern — the host of the explicit MPM engine (WP-232 mode F,
// ADR 232 §5.2). PATTERN_TAG_LadrunoMPM = 33027.
//
// WHY A LoadPattern (ADR 232 §5.2, after ADR-73's LadrunoPorousOverlay): with no
// Domain edit it gets deletion by `wipe` (Domain::clearAll) and by
// `remove loadPattern`; the `parameter <t> loadPattern <tag> ...` target, which
// it forwards to its particles' materials (W12: the stock stage walks reach
// Domain elements only); and its own TimeSeries (gravity ramps). It is NOT an
// element: an element with no DOFs makes FE_Element exit(-1) at the first
// analysis set-up (W15).
//
// WHAT IT OWNS: the pure engine core (LadrunoMPMCore.h — grid, particles, the
// MUSL step) and one NDMaterial copy per particle. Outside `mpm analyze` its
// applyLoad does nothing, so a later FE analysis in the same Domain is unaffected.
//
// ONE STEP (ADR 232 §5.2), driven by analyze():
//   1. refuse an inadmissible particle or Δt > s·Δt_c
//   2. Domain::applyLoad(t + Δt): sets the domain time and ops_Dt; this
//      pattern's applyLoad reads its series factor
//   3–7. the core: P2G, grid update and conditions, MUSL with the kernel entry
//      and ops_TheActiveElement = 0 (W9), commit the particle materials (a
//      declared refusal aborts the run, W17), G2P
//   8. Domain::commit(): committed time, commit tag, recorders — after G2P (W11)
//   9. the profiler's "step" scope and OPS_PROFILE_STEP row
// and Domain::flushRecorders() at the end.
//
// v1 REFUSES: free FE DOFs in the Domain; any material outside the admitted
// table; LadrunoJ2 -autoRegularization (a length consumer); initial stress on a
// non-elastic material (Q2: no yield-consistent seeding in v1); database
// save / restore (sendSelf / recvSelf); OpenSeesSP / OpenSeesMP (the command).
//
// MODE A (WP-232f, ADR 232 §5.3, tests/mpm_implicit_interface.md): `mpm mode
// implicit | quasiStatic` makes every particle a LadrunoMPMPoint element and the
// active support nodes Domain nodes, re-pointed every step; the user's
// Transient / Static analysis solves the step (LadrunoMPMImplicit.cpp). The
// host implements LadrunoMPMPointHost: it owns the particle state, runs the
// batched G2P at the last particle commit, and owns the grid conditions as its
// own SP_Constraints. Database save / restore is admitted in mode A only.

#ifndef LadrunoMPMPattern_h
#define LadrunoMPMPattern_h

#include <LoadPattern.h>
#include <TimeSeries.h>
#include "LadrunoMPMCore.h"
#include "LadrunoMPMIO.h"
#include "../../../element/ladrunoMPMPoint/LadrunoMPMPoint.h"
#include "../../../element/ladrunoMPMSeamTie/LadrunoMPMSeamTie.h"   // WP-232n: the FE-MPM seam

#include <map>
#include <memory>
#include <set>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

class NDMaterial;
class Channel;
class FEM_ObjectBroker;
class OPS_Stream;
class Parameter;
class Information;
class StaticAnalysis;
class DirectIntegrationAnalysis;
class StaticIntegrator;
class TransientIntegrator;
class ConstraintHandler;
class LinearSOE;
class SP_Constraint;
class Node;

// Ladruno WP-1483: a new direct solver for the matrix-free coarse matrix (LadrunoMPMCoarseSolver.cpp)
std::unique_ptr<ladruno_mpm::MFCoarseSolver> ladruno_newMPMCoarseSolver();

// The user's analysis, as each engine's bridge sees it (interface §4): classic
// Tcl from its globals (commands.cpp), Python from the `cmds` singleton
// (OpenSeesCommands.cpp). Mode F needs none.
struct LadrunoMPMAnalysisRefs {
  StaticAnalysis            *sa = 0;
  DirectIntegrationAnalysis *ta = 0;
  StaticIntegrator          *si = 0;
  TransientIntegrator       *ti = 0;
  ConstraintHandler         *handler = 0;
  bool                       bridged = false;   // an engine bridge filled it
  // WP-232j (K3 refusal): the user's system, and PARDISO's matType when it is the
  // PARDISO SOE (-1 otherwise; only the bridges compile with _PARDISO)
  LinearSOE                 *soe = 0;
  int                        pardisoMatType = -1;
};

class LadrunoMPMPattern : public LoadPattern, public LadrunoMPMPointHost
{
 public:
  explicit LadrunoMPMPattern(int tag);
  LadrunoMPMPattern();
  ~LadrunoMPMPattern();

  // ---- LoadPattern overrides -----------------------------------------------
  void         setDomain(Domain *theDomain);      // #1578: a restored host links its particle elements here
  void         applyLoad(double pseudoTime = 0.0);
  void         setTimeSeries(TimeSeries *theSeries);
  double       getLoadFactor(void);
  int          sendSelf(int commitTag, Channel &theChannel);
  int          recvSelf(int commitTag, Channel &theChannel, FEM_ObjectBroker &theBroker);
  void         Print(OPS_Stream &s, int flag = 0);
  LoadPattern *getCopy(void);
  int          setParameter(const char **argv, int argc, Parameter &param);
  int          updateParameter(int parameterID, Information &info);
  int          activateParameter(int parameterID);

  // ---- the engine, driven by the `mpm` command ------------------------------
  ladruno_mpm::Engine &engine() { return eng; }
  bool hasStepped() const { return stepped; }
  // Incremented by every `mpm reset`: the .ladruno particle group's
  // PARTICLE_EPOCH stage attribute (232a contract 2, phase c2).
  int  particleEpoch() const { return epoch; }

  // One particle with its own material copy (admission checked). Returns 0, or
  // -1 with the message in err.
  int addParticle(int64_t id, int body, int matTag, double rho, double V0,
                  const double *x, const double *lp, const double *v,
                  const double *sig0, std::string &err);
  // Lattice seeding of a body (interface §5). shape 0 box, 1 disc, 2 ball.
  // Returns the count, or -1.
  int seedBody(int shape, const double *geom, int ppc, int body, int matTag,
               double rho, std::string &err);
  // Initial stress on every particle of a body (Voigt, tensor shear). Refused on
  // a non-elastic material (Q2). Returns the count, or -1.
  int setBodyStress(int body, const std::vector<double> &sig, std::string &err);
  // Initial velocity of every particle of a body: uniform v, or (sine) v_comp =
  // v0 sin(beta (X_axis - xref)), other components 0. Returns the count, or -1.
  int setBodyVelocity(int body, const double *v, std::string &err);
  // WP-232i (tests/mpm_bspline_interface.md B11, B12): one flat list, ndm per
  // particle in storage order. The body force (per unit mass, unscaled) may be set
  // between any two `mpm analyze` calls; the velocity only before the first step.
  int setParticleBodyForce(const std::vector<double> &b, std::string &err);
  int setParticleVelocity(const std::vector<double> &v, std::string &err);
  // #1639 `mpm baseAcceleration <x|y|z> <tsTag> [-factor f] [-start t0] | off`: the acceleration of the base along an
  // axis, a = f s(t - t0). Takes over ts; between any two `mpm analyze` calls
  void setBaseAcceleration(int axis, TimeSeries *ts, double factor, double t0);
  void clearBaseAcceleration(void);
  // `mpm info baseAcceleration`: a per axis, then the base velocity per axis, both at the committed time
  void baseInfo(std::vector<double> &out) const;
  // #1669 `mpm tie <axes> | off`: the two sides across each axis of `mask` become one (Grid::tied); calls add up, and
  // mask 0 removes all. Before the first step of an epoch. 0, or -1 with the text after `tie ` in err
  int setTie(unsigned mask, std::string &err);
  // "" or why the face takes no condition: its axis is tied
  std::string tiedFace(int face) const;
  // WP-232i: a B-spline grid face with both `fix` and `wall` is refused (B5); a
  // gridvel box reaching the ghost layer behind a `fix` face too (B10). "" = fine.
  std::string bsplineFaceConflict() const;
  int setBodyVelocitySine(int body, int comp, int axis, double v0, double beta,
                          double xref, std::string &err);
  int setBodyStressGeostatic(int body, double yTop, double rho, double g, double K0,
                             std::string &err);

  // ---- phase c2: the two contracts (LadrunoMPMIO.h) ----------------------------
  // `mpm particles -file <path>`: load a Contract-1 set, all or nothing. The path
  // is opened as given. Returns the count, or -1 (every problem printed).
  int loadParticleSet(const std::string &path);
  // `mpm output ...`: the .ladruno particle-group writer. 0, or -1 with err.
  int setOutput(const ladruno_mpm_io::WriterConfig &cfg, std::string &err);
  void closeOutput(void);
  // `mpm units <L> <F> <T> [-system <id>]`: the units Contract 2 carries when no
  // Contract-1 file declared them.
  int setUnits(const std::string &L, const std::string &F, const std::string &T,
               const std::string &system, std::string &err);
  const std::vector<std::string> &loadedFiles(void) const { return sourcePaths; }
  // Test hooks for the W17 path (`mpm debug injectRefusal | staleRefusal`):
  // a refusal declared at the next particle commit, or a stale count left in
  // the WP-99 counter before it (which must NOT abort).
  void injectCommitRefusal(void);
  void injectStaleRefusal(void);
  // WP-253 test hooks (`mpm debug failTrial | failCommit <id ..> | off`): the listed particles'
  // material trial fails (after the real call) or their commit declares a WP-99 refusal, at
  // every step until `off`; both material paths, serial and threaded. Returns -1 on an unknown id.
  int setDebugFailIds(bool commit, const std::vector<long long> &ids, std::string &err);
  // WP-253: 1 when the OpenMP quiet span can act (libiomp's kmp_set_blocktime resolved)
  int quietSpanAvailable(void) const;
  bool isAborted(void) const { return aborted; }
  // WP-301 (round 4): `mpm debug restoreProbe` -> [recvSelf calls on THIS object, the own
  // materials the last one released]. A restore without `wipe` reaches the live host and
  // releases its N materials; a rebuilt host reports 0.
  int restoreCalls(void) const { return restoreCount; }
  int restoreReleasedLast(void) const { return restoreReleased; }
  // WP-301 (round 4): false when mode F's per-particle materials are incomplete (a failed
  // restore releases them): the material-reading queries refuse instead of dereferencing.
  bool materialsComplete(void) const;
  // WP-301 round 5: a restore that failed after it began to overwrite this host leaves a state
  // no step may read: `mpm analyze`, `mpm reset` and `criticalTimeStep` refuse until a restore
  // succeeds (or the host is removed / the model wiped).
  bool restoreRefused(void) const { return restoreRefusedFlag; }
  // WP-306 (#1128): empty, or a message naming the first gridvel that is startless() -- only a
  // restored record can hold one (a pack written before WP-306); `mpm analyze` refuses it.
  std::string startlessGridVel(void) const;

  double criticalTimeStep(void);
  // Run nSteps explicit steps of dt. 0 on success; -1 on a refusal or failure
  // (message printed).
  int    analyze(int nSteps, double dt);

  // ---- mode A (WP-232f) -----------------------------------------------------------
  enum Mode { MODE_EXPLICIT = 0, MODE_IMPLICIT = 1, MODE_QUASISTATIC = 2 };
  int    setMode(Mode m, std::string &err);
  Mode   mode(void) const { return theMode; }
  // Ladruno WP-298: matrix-free Newton-Krylov implicit MPM solver
  int    setMatrixFreeSolver(bool on, const ladruno_mpm::MFConfig &cfg, std::string &err);
  bool   matrixFreeSolver(void) const { return useMatrixFree; }
  const ladruno_mpm::MFConfig &matrixFreeConfig(void) const { return mfCfg; }
  double coarseCheck(void) const { return mfCoarseCheck; }              // Ladruno WP-1483
  void   setCoarseCheck(bool on) { mfCfg.checkCoarse = on; mfCoarseCheck = -1.0; }
  // Ladruno WP-303 (#1299): who holds the particle materials across a save. Mode F and a
  // matrix-free mode-A host (which never creates particle elements) keep them in `mats`, so the
  // host's sendSelf sends them after its payload (WP-301 D1); an assembled mode-A host's
  // materials travel in its particle elements.
  bool   hostSendsMaterials(void) const { return theMode == MODE_EXPLICIT || useMatrixFree; }
  int    analyzeMatrixFree(int nSteps, double dt, const LadrunoMPMAnalysisRefs &A);
  // `mpm analyze` in mode A (interface §3): nSteps of dt through the user's analysis
  int    analyzeImplicit(int nSteps, double dt, const LadrunoMPMAnalysisRefs &A);
  // `mpm gridvel <name> box <lo> <hi> v <value|free ..> [start t0] [track axis]
  //  [translate axis] [profile t0 Tr t1]` (WP-232k D17: `translate` moves both bounds,
  //  `profile` is a trapezoidal velocity factor, present from t = 0)
  int    addGridVel(const std::string &name, const double *lo, const double *hi,
                    const double *v, unsigned freeMask, double start, int track, std::string &err,
                    int translate = -1, const double *profile = 0);
  // `mpm condForce <name>`: ndm doubles at the last accepted step
  int    condForce(const std::string &name, std::vector<double> &out, std::string &err);
  // `mpm pforce <body> box <lo> <hi> <f>`: returns the count of particles
  int    addPointForce(int body, const double *lo, const double *hi, const double *f, std::string &err);
  // WP-232k (S1): `mpm gridvel <name> box <lo> <hi> affine <L: ndm x ndm> [ref <x: ndm>]` -- every
  // node of the set prescribed v = L (x_node - ref), all components; `mpm gridvel <name>
  // setAffine <L>` changes L between `mpm analyze` calls (the harness's per-step dF path)
  int    addGridVelAffine(const std::string &name, const double *lo, const double *hi,
                          const double *L, const double *ref, std::string &err);
  int    setGridVelAffine(const std::string &name, const double *L, std::string &err);
  void   setMassCutoffUser(double c) { eng.par.masscut = c; masscutUser = true; }
  // WP-318: `mpm tangent full|reduced`. Mode A, assembled and matrix-free, under `kinematics
  // hypo`; taken at the next step, kept by `mpm reset`, stored and unused in mode F
  void   setTangentFull(bool full) { tangentFull = full; }
  bool   tangentIsFull(void) const { return tangentFull; }
  static constexpr bool TANGENT_FULL_DEFAULT = true;     // the default of `mpm tangent`: this line
  // emptyNodes: -1 exclude (held at zero increment), EMPTY_RENORMALIZE exclude with
  // the kept shape functions renormalised, >= 0 ghost spring factor gamma
  static constexpr double EMPTY_EXCLUDE = -1.0;
  static constexpr double EMPTY_RENORMALIZE = -2.0;
  void   setEmptyNodes(double gamma) { ghostGamma = gamma; }
  void   setCut(double factor, int maxCuts) { cutFactor = factor; maxCutCount = maxCuts; }
  int    setTagBases(int nodeBase, int eleBase, std::string &err);
  void   setRayleighMPM(double am, double bk);
  void   setDebugFail(int step, int attempts, bool afterTrial = false)
    { failStep = step; failAttempts = attempts; failAfterTrial = afterTrial; }
  void   setDebugReseed(int m) { reseedMode = m; }               // 0 default, 1 always, 2 skip
  // alOverride: -1 the deck's setting, 0 anti-locking suppressed for the check (WP-232j L2)
  int    debugTangentCheck(double scale, double eps, std::vector<double> &out, std::string &err,
                           int alOverride = -1);
  // Ladruno WP-298: statelessness audit — setTrialStrain(e1)->(e2)->(e1) without revert
  int    debugTrialStateless(int p, double scale, std::vector<double> &out, std::string &err);
  // WP-232j (L1): `mpm debug affineCheck <A> <b>`, both modes
  int    debugAffineCheck(const double *A, const double *b, std::vector<double> &out, std::string &err);
  // WP-232j (K3): `mpm antiLocking off|fbar`, fixed for an epoch like the mode
  int    setAntiLocking(int on, std::string &err);
  // WP-320 (320_mpm_opening_memory.md section 2): `mpm opening off|closed`, fixed for an epoch like
  // antiLocking. closed: every DruckerPrager particle keeps its opening as a gap and closes it before it
  // builds pressure. -1 with err, and nothing changed, when a particle material is refused.
  int    setOpening(int on, std::string &err);
  // "" or why `mpm analyze` is refused under `closed`: setParameter can move a material out of section 4, or put a
  // DruckerPrager particle with a gap in an elastic stage
  std::string openingGuard(void) const;
  // "" or why `mpm stage matTag stage` is refused under `closed`: a stage below 2 has no cut-off, so a particle with
  // a gap would build pressure there and lose it in one step when the stage goes back to 2
  std::string openingStageRefusal(int matTag, int stage) const;
  // the committed gap of particle p, 0 with the switch off or without a cut-off
  double particleOpening(int p) const;
  // `mpm info volume`: [sum V, sum V e^-g, particles with a gap, largest gap]
  void   volumeInfo(double out[4]) const;
  // WP-232j (J13, L8): `mpm debug packVersion 2|3` -- the restart pack's layout for the next
  // database save (2 = the 232i layout, no anti-locking field: the v2-restores-as-off test)
  int    setPackVersion(int v);
  // WP-232j (L4 r2 diagnosis): `mpm debug failDump <path> [<k>] | off` -- on every mode-A
  // attempt that fails before commit, append the k particles with the largest residual at
  // their support nodes (free DOFs), their trial stress, tangent ratio and apex flag.
  int    setFailDump(const std::string &path, int k);
  // `mpm info` counters (interface §5)
  long long infoCounter(const std::string &what, bool &ok) const;
  const std::vector<double> &dtHistory(void) const { return dtLog; }
  void   gridNodeTags(std::vector<double> &out) const;

  // ---- WP-232k: soil particles (tests/mpm_soil_interface.md) ----------------------
  // D7: the one stage walk, both modes. Every particle material with the tag (and every
  // LadrunoSANISAND particle, whose stage flag is class-wide) registers through its own
  // setParameter(`materialState`, tag) on a host-local Parameter, then update(stage).
  // Returns the number of particle materials that answered, or -1 with err.
  int    stageWalk(int matTag, int stage, std::string &err);
  // D10: "" or why `mpm analyze` is refused (SANISAND's class-wide stage moved by a
  // route that did not reach the particles)
  std::string stageGuard(void) const;
  // D15: "" or the first particle material whose tangent may be unsymmetric
  // (LadrunoSANISAND or LadrunoHS without -implex)
  std::string unsymmetricSoil(void) const;
  // AMEND A5: "" or why a B-spline gridvel box, at time t (it may move: track / translate),
  // reaches the ghost layer behind a `fix` face. staticAllTimes (the up-front check, review
  // item 4): a box that does not move is checked whether or not it is present yet (a future
  // `start`); moving boxes are checked where they are at t.
  std::string gridvelGhostConflict(double t, bool staticAllTimes = false) const;
  // AMEND A4: a SANISAND or HS particle material exists
  bool   anySoil(void) const;
  // D16 queries: sigma_zz per particle (plane strain: the material's; 3D: sig[2]);
  // a material response per particle, flat (sizeOnly: its length per particle);
  // `mpm info materials`: [tag, classTag, scheme, implex, stage, count] per tag
  int    particleSigZZ(std::vector<double> &out, std::string &err);
  int    particleResponse(const std::vector<std::string> &args, bool sizeOnly,
                          std::vector<double> &out, std::string &err);
  void   materialsInfo(std::vector<double> &out);
  // D13: "particle id <id>, nDMaterial <class> tag <t>" of the first refusing particle
  std::string refuserText(int p) const;

  // ---- WP-232l: two-phase particles (tests/mpm_twophase_interface.md) ---------------
  // P1: `mpm twoPhase <body> ...` -- the body's fluid constants; before the first step
  int    setTwoPhaseBody(int body, const ladruno_mpm::TwoPhaseProps &tp, std::string &err);
  // P8 `mpm pfix <face> <p0>`; P10 `mpm plate <face> <F>`; P10b `mpm traction ...`
  int    setPfix(int face, double p0, std::string &err);
  int    setPlate(int face, double F, std::string &err);
  int    addTraction(const std::string &name, int face, const double *lo, const double *hi,
                     const double *t, std::string &err);
  // P6 `mpm kinematics small|hypo`; P5 `mpm pressureBlend <alpha_p>`
  int    setKinematics(int small, std::string &err);
  int    setPressureBlend(double a, std::string &err);
  // §7a Q5: initial particle state (flat, storage order); `mpm porePressure <body> uniform <p>`
  int    setParticlePressure(const std::vector<double> &v, std::string &err);
  int    setParticleAcceleration(const std::vector<double> &a, std::string &err);
  int    setBodyPorePressure(int body, double p, std::string &err);
  // P12: `mpm info twoPhase <body>`
  int    twoPhaseInfo(int body, std::vector<double> &out, std::string &err);
  // §7a: `mpm debug particleBlocks <p> <path> <6 scales>`; `mpm debug assemble <path> <dt>`
  int    debugParticleBlocks(int p, const std::string &path, const double *scales, std::string &err);
  int    debugAssemble(const std::string &path, double dt, const LadrunoMPMAnalysisRefs &A,
                       std::string &err);
  bool   anyTwoPhase(void) const;
  bool   anyPlate(void) const;
  bool   isTwoPhaseParticle(int p) const;

  // ---- WP-232n: the FE-MPM seam, mode A (tests/mpm_seam_interface.md) -------------------
  // `mpm seam <name> -nodes <tag..> [-dofs <d..>] [-k auto [-alpha <a>] | -k <K>]
  //  [-enforce penalty|al]` (kind 0, a tie row) or `... -free` (kind 1). The command's
  // checks (§1.3) are the caller's except the Domain ones done here. Returns the node count,
  // or -1 with err (the text after `WARNING mpm `).
  int    addSeamRow(const std::string &name, int kind, const std::vector<int> &nodes,
                    unsigned tiedMask, bool kAuto, double alpha, double kUser, int enforce,
                    std::string &err);
  // `mpm seam <name> -remove` (§1.1, §10 item 5): 0, or -1 with err
  int    removeSeamRow(const std::string &name, std::string &err);
  bool   hasSeamRows(void) const { return !seamRows.empty(); }
  // `mpm debug seam` (19 doubles, then one raw weight sum per tie row, §6.1 and Round 3),
  // `mpm debug seam ties` (§6.2)
  void   seamTally(std::vector<double> &out) const;
  void   seamTies(std::vector<double> &out) const;
  // `mpm debug seamCheck <scale>` (§6.3, the N0 hook): 0, or -1 with err
  int    debugSeamCheck(double scale, std::vector<double> &out, std::string &err);

  // ---- LadrunoMPMPointHost --------------------------------------------------------
  bool   mpmSmallKinematics(void) { return eng.par.smallKin != 0; }
  double mpmPressureBlend(void) { return eng.par.pBlend; }
  const double *mpmFluidDrive(int p);
  int    mpmStageParameter(const char **argv, int argc, Parameter &param);   // D9 (c)
  void   mpmTrialRefused(int p);                                             // D14
  ladruno_mpm::Particles &mpmParticles(void) { return eng.P; }
  const double *mpmBodyForce(int p);
  bool   mpmTrialAdmissible(int p, const double *x);
  int    mpmFailThisAttempt(void) { return failNow; }
  bool   mpmInStep(void) { return armedWindow; }
  void   mpmParticleCommitted(int p);
  void   mpmElementGone(int p);
  void   mpmSeamElementGone(int eleTag);                   // WP-232n (§2.10)
  double mpmGhostSpring(int p);
  // Particles back to the state at the first `mpm analyze` (materials
  // revertToStart). The Domain time is the user's (`reset` / `setTime`).
  int    reset(void);

 private:
  class Mats;                         // the MaterialPoints adapter
  ladruno_mpm::Engine     eng;
  std::vector<NDMaterial *> mats;     // one owned copy per particle
  std::vector<char>       elastic;    // per particle: the initial-stress offset is exact
  Mats                   *adapter;
  TimeSeries             *series;     // owned by LoadPattern; non-owning view
  double                  lambda;
  // #1639: the rows of `mpm baseAcceleration`, one per axis at most, each with its own copy of the series
  struct BaseRow {
    int    axis = 0;
    double factor = 1.0, t0 = 0.0;
    std::unique_ptr<TimeSeries> ts;
    bool   entered = false;                 // a step was accepted with it in this epoch
  };
  std::vector<BaseRow>    baseRows;
  // A restore reads the rows from the pack (unpackState) and then their series from the database, through the broker
  // (recvSelfBody). A row enters baseRows with its series, so no command meets one without
  struct BaseRowIn { BaseRow row; int seriesClass = 0, seriesDb = 0; };
  std::vector<BaseRowIn>  baseRowsIn;
  double                  baseVel[3] = {0.0, 0.0, 0.0};   // of the base, by the trapezoidal rule over the accepted parts
  const BaseRow          *baseRow(int axis) const;        // or 0
  bool                    baseMoves(void) const;          // a row, or the velocity that one left behind
  std::string             baseAxes(void) const;
  static std::string      baseKey(const char *what, int axis) { return std::string("base ") + what + " " + "xyz"[axis]; }
  void                    baseAccelerationAt(double t, double a[3]) const;
  void                    advanceBase(double t0, double t1);
  void                    baseMessages(double t, double h);   // LadrunoMPMAdmission.cpp: lines and warnings
  // #1669 (LadrunoMPMAdmission.cpp): "x", "xy" ..; are the two sides of each tied axis one and the same soil? and the
  // step that carried a particle more than a cell along a tied axis, which has no end that could stop it
  static std::string      tieAxes(unsigned mask);
  int                     tieMessages(std::string &err);
  void                    tieStepCheck(void);
  std::vector<double>     tieX;                     // implicit modes: the tied coordinates at the start of the step
  unsigned                outTied = 0;              // the tied axes of the open output stage
  bool                    inStep;
  bool                    stepped;
  int64_t                 nextLatticeId;
  // the initial state, captured at the first step, restored by reset()
  bool                    haveSnapshot;
  int                     epoch;
  ladruno_mpm::Particles  snapshot;

  // phase c2 state
  ladruno_mpm_io::ParticleWriter *writer;
  double                  thickness;       // 2D; 1 for lattice-seeded particles
  bool                    thicknessFixed;
  std::string             unitL, unitF, unitT, unitSystem;
  bool                    unitsFromFile;
  std::vector<std::string> sourceSetIds, sourcePaths;
  std::map<int, std::string> bodyNames;
  int                     stepsSinceOutput;
  double                  nextOutputTime;
  std::vector<int>        idOrder;         // storage index of each particle, by id
  // WP-309: the ON_DOMAIN series the open output stage carries, fixed when it opened
  std::vector<std::string> outGridVels;    // gridvelForce: these gridvels, in this order
  bool                    outContact = false;   // contactCounts / Impulse / Work
  bool                    outLateWarned = false;   // a row / gridvel added after the stage opened
  bool                    outBase = false;      // #1639: baseAcceleration / baseVelocity
  bool                    outBaseWarned = false;
  bool                    heldFrictionSaid = false;   // WP-319 (A4.5): the friction warning of this epoch

  bool                    aborted;         // a commit refusal aborted the run (W17); `mpm reset` clears it

  // ---- mode A state (WP-232f) -----------------------------------------------------
  struct GridVel {
    std::string name;
    double lo[3], hi[3], v[3];
    unsigned freeMask;          // bit d: component d free
    double start;               // absent before start
    int    track;               // -1, or the axis whose lower bound moves with v
    int    translate = -1;      // WP-232k D17: -1, or the axis along which BOTH bounds move
    bool   profiled = false;    // WP-232k D17: present from t = 0, velocity v * phi(t)
    double pT0 = 0.0, pTr = 0.0, pT1 = 0.0;   // the trapezoid: ramp up from pT0 over pTr,
                                               // ramp down ending at pT1
    bool   affine = false;      // WP-232k (S1): v = L (x - ref) per node, every component
    double L[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0}, ref[3] = {0, 0, 0};
    // the prescribed component a at a node with coordinates c, at step factor fac
    double valueAt(int a, const double *c, int nd, double fac) const;
    bool   presentAt(double t) const;
    // WP-306 (#1128): a moving box (`track` / `translate`) with neither `start` nor `profile`.
    // Its start is the absent sentinel -1e300, so displacementFactor is ~1e300 and the box
    // prescribes nothing: addGridVel refuses it, and `mpm analyze` refuses a restored one.
    bool   startless() const;
    // WP-1435 (R4): was it given `start`, `track`, `translate` or `profile`? It may act later.
    bool   timed() const;
    bool   boxChecked = false;   // stepAdmission looked at it in this epoch (not packed)
    double displacementFactor(double t) const;      // Phi(t) (profile) or max(t - start, 0)
    double stepFactor(double t, double h) const;    // (Phi(t+h) - Phi(t)) / h, or 1
    void   boxAt(double t, double lo_[3], double hi_[3]) const;
    std::vector<int> nodes;     // the node set of the current / last accepted step
    std::vector<double> force;  // cond_force at the last accepted step
  };
  Mode                    theMode;
  bool                    useMatrixFree = false;   // Ladruno WP-298
  ladruno_mpm::MFConfig   mfCfg;
  std::unique_ptr<ladruno_mpm::MFCoarseSolver> mfCoarseSolver;   // Ladruno WP-1483: made when a step first needs it
  long                    mfCoarseBuildsTotal = 0, mfCoarseFallbackTotal = 0;
  int                     mfCoarseDofs = 0;
  // The mfWall* times are microseconds in 64 bits: `long` has 32 on Windows, which end after 36 minutes (#1590)
  long long               mfWallCoarseUs = 0;      // forming, factoring and solving; the products inside the cycle are in mfWallMatVecUs
  double                  mfCoarseCheck = -1.0;    // `mpm debug coarseCheck`: largest relative error of an entry
  void                    clearCoarseRecord(void)
  {
    eng.mfPrev.clear();
    mfCoarseBuildsTotal = mfCoarseFallbackTotal = 0;
    mfWallCoarseUs = 0;
    mfCoarseDofs = 0;
    mfCoarseCheck = -1.0;
  }
  long                    mfNewtonTotal = 0, mfKrylovTotal = 0, mfResEvalsTotal = 0;
  long                    mfMatVecsTotal = 0, mfFdFallbackTotal = 0, mfNonMonotoneTotal = 0;
  long long               mfWallP2GUs = 0, mfWallResUs = 0, mfWallMatVecUs = 0;
  int                     mfLastActiveNodes = 0;
  void                    addMatrixFreeWork(const ladruno_mpm::MFStats &m);   // #1590: of one attempt, accepted or not
  bool                    tangentFull = TANGENT_FULL_DEFAULT;   // WP-318: `mpm tangent`
  bool                    masscutUser;     // `mpm massCutoff` given: wins in both modes
  double                  ghostGamma;      // < 0 exclude (phase 1), else ghost spring factor γ
  double                  cutFactor;
  int                     maxCutCount;
  double                  rayAlphaM, rayBetaK;
  std::vector<GridVel>    gridVels;
  std::vector<double>     pforce;          // ndm per particle, scaled by λ
  std::shared_ptr<LadrunoMPMHostLink> link;
  std::vector<LadrunoMPMPoint *> eles;     // per particle; null before the first mode-A step
  std::vector<char>       matOwnedByEle;   // per particle: the element owns mats[p]
  std::unordered_map<long, int> liveTag;   // engine lattice index -> live grid node tag
  bool                    basesSet;
  bool                    tagBaseUser = false;      // WP-1435: `mpm tagBase` given (basesSet is also automatic)
  int                     nodeBase, nextNodeTag, eleBase;
  std::vector<int>        hostSPTags;      // this step's grid-condition SPs, by tag (owned by the
                                           // pattern; `wipe` may delete them first, so never by pointer)
  struct SpecRow { long ext; int dof; double value; bool constant;
                   bool operator==(const SpecRow &o) const
                   { return ext == o.ext && dof == o.dof && value == o.value && constant == o.constant; } };
  std::vector<SpecRow>    lastSpec;        // the SP set those tags realise, in lattice terms
  // #1539: SPs in the pattern that lastSpec does not describe, one row per tag (a restore into the live host)
  bool                    hostSPsStale(void) const { return hostSPTags.size() != lastSpec.size(); }
  int                     hostPayloadDbTag;
  bool                    elementsRestored; // restored with elements in the Domain: relink first
  double                  stepT0;          // Domain time at the start of the attempt
  int                     failNow;         // 0, 1 fail before the trial, 2 after it (review item 13)
  bool                    loadLost = false;   // #1614: applyLoad could not place a nodal force in this attempt
  bool                    failAfterTrial;
  bool                    armedWindow;     // inside `mpm analyze` / tangentCheck (review item 1)
  std::unordered_set<int> liveTags;        // the live grid node tags (review item 10)
  int                     failStep, failAttempts, reseedMode;
  int                     armedCount, committedCount;
  bool                    g2pRan, g2pSkipped;
  long                    nG2P, nAccepted, nRetries, nDomainChanges, nConnChanges, epochSteps;
  std::vector<double>     dtLog;
  std::vector<double>     bfBuf;
  std::vector<unsigned char> alPend;       // WP-232j: this attempt's anti-locking path per particle
  int                     packVersionOut = 0;   // WP-232j: 0 = the current layout (one save only)
  std::string             failDumpPath;          // WP-232j: empty = off
  int                     failDumpK = 0;
  void                    writeFailDump(double t, int attempt);
  // mode F's affine check with the particles' materials (defined where Mats is complete)
  void                    engineAffineCheck(const double *A, const double *b, std::vector<double> &o);

  // ---- WP-232l state ------------------------------------------------------------
  std::map<int, ladruno_mpm::TwoPhaseProps> twoPhase;   // body id -> fluid constants
  int                     plateTag[6] = {0, 0, 0, 0, 0, 0};   // the plate unknowns' nodes (0 none)
  struct Traction { std::string name; int face; double lo[3], hi[3], t[3]; };
  std::vector<Traction>   tractions;
  std::vector<std::pair<int, std::vector<double>>> tractionLoads;   // this step: node tag, force
  std::vector<double>     fdBuf;                   // mpmFluidDrive scratch
  bool                    piInitApplied = false;   // A' (interface 7b): pi_perp added (once per epoch)
  double                  piPerpMax = 0.0;         // A': max |pi_perp| applied
  // the q + pi invariant (ruling on 89718fdad): pi_c = the pi each two-phase particle's p holds,
  // so q = p - pi_c is the FLIP-carried coefficient-space part
  std::vector<double>     piC;
  // Fable audit finding 2: what this step's projection computed, committed only when the step is
  // accepted (twoPhaseAfterStep); a refused step and the debug hooks leave the state unchanged
  bool                    pendValid = false, pendFirst = false;
  std::vector<double>     pendPiPerp, pendPiC;    // A''s pi_perp (first projection); the pi_c used
  // WP-232l route S (mode F, interface §1 "Route S", §5 P11, §7a Q4)
  std::vector<double>     lastGridP;               // the last route-S step: [id, p, p^] per p-active node
  bool                    routeSWarned = false;    // 7c (3): the run-time limit's warning, once per epoch
  bool                    threadsSerialWarned = false;   // WP-253: a threaded request ran serial (once)
  bool                    routeSCapWarned = false; // 7c amendment: s in (0.5, 0.7], warned once per epoch
  double                  pencilDt = -1.0;         // 7c amendment: the epoch's drained pencil (< 0: none)
  int                     pencilAge = 0;           // steps since the pencil was computed (refresh at 100)
  bool                    routeSLimitOff = false;  // `mpm debug routeSLimit off` (T7's scan; debug only)
  bool                    routeSLimitOffWarned = false;
 public:
  void   setRouteSLimit(bool on) { routeSLimitOff = !on; routeSLimitOffWarned = false; }
 private:
  std::vector<long>       pencilCell;              // ... and the particle-to-cell map it was computed on
  // #1615: ... and K and G of every particle in it, and how many complete steps it has had; the same of the pencil that the
  // last complete step had (stepPencil < 0: none), which can be up to 100 steps old; stepLimit: with the s of that step
  std::vector<double>     pencilKG, stepKG;
  double                  stepPencil = -1.0, stepLimit = 0.0;
  int                     limitSteps = 0, stepAge = 0;
  // #1615: the elastic stiffness of the next update: of a particle (K, G, and the matrix when D is given), and K and G of
  // all of them; and the largest ratio between two such lists
  void          elasticNow(NDMaterial *m, double &K, double &G, double *D) const;
  void          elasticNow(std::vector<double> &KG) const;
  static double stiffnessRise(const std::vector<double> &now, const std::vector<double> &then);
  bool        routeSOn(void) const;                // a two-phase body, a plate, pfix or a traction
  std::string routeSAdmission(void) const;
  int         routeSConstants(ladruno_mpm::UPStep &u, std::string &err);
  void        routeSLoads(ladruno_mpm::UPStep &u);
 public:
  double      pencilTimeStep(bool undrained, std::string &err);      // `criticalTimeStep drainedPencil`, and route S
  const std::vector<double> &gridPressure(void) const { return lastGridP; }
 private:
  struct PSup;
  int    buildPSup(PSup &s, std::string &err);
  double driveFactorAt(double t) const;            // finding 3: the series value a step at t uses
  void   clearPiState(void);                       // A' re-arms (reset, p set by command)
  void   twoPhaseAfterStep(void);                  // commit: p <- q + pi(current x, drive)
  int    prepareStepUP(double h, std::string &err);   // a two-phase epoch or a plate (§2, §3)
  void   assembleTractions(const std::set<long> &want, int ndfN);   // P10b: fills tractionLoads
  int    tagOfExt(long ext) const;                     // a lattice id or plateId(f) -> live tag
  void   retirePlates(void);
  std::string twoPhaseAdmission(const LadrunoMPMAnalysisRefs &A) const;

  double modeAMassCutoff(void) const;

  // ---- WP-232n state (tests/mpm_seam_interface.md) ----------------------------------------
  struct SeamTie {
    int    fe = 0;                          // the FE node tag
    int    eleTag = 0;                      // its element's tag (0: not born)
    LadrunoMPMSeamTie *ele = 0;             // the element (0 under `wipe`, or not born)
    LadrunoMPMSeamTieState st;              // the carried state (§2.4), K, s, lambda
    // this step's support (prepareStep §3 step 2): kept lattice ids, N (M x ndm), g0, ndf
    std::vector<long>   ext;
    std::vector<double> N;
    double g0[3] = {0.0, 0.0, 0.0};
    int    ndf = 0;
    double rawSum = 0.0;                    // Σ of §2.3 item 5: 1 = no weight on a dropped node
    // a restored tie only, until its first re-point: the support its element came back with. Not
    // `ext`, which the ties record reads together with N, and N is not restored
    std::vector<long>   extSaved;
    // the support seamSupports computed for the step being prepared; moved into the
    // fields above by seamRepoint, so a refused step leaves them as they were
    std::vector<long>   pExt;
    std::vector<double> pN;
    double pG0[3] = {0.0, 0.0, 0.0};
    int    pNdf = 0;
    double pRawSum = 0.0;
  };
  struct SeamRow {
    std::string name;
    int      kind = 0;                      // 0 tie, 1 free
    unsigned tiedMask = 0u;                 // bit d: component d tied
    bool     kAuto = true;
    double   alpha = 1.0e3, kUser = 0.0;
    int      enforce = 0;                   // 0 penalty, 1 al
    bool     born = false;
    bool     thinWarned = false;            // Round 3: a thin support, said once per epoch
    std::vector<SeamTie> ties;              // fixed at creation: the elements hold &st
  };
  // unique_ptr: a row never moves, so the state pointers the elements hold stay valid
  std::vector<std::unique_ptr<SeamRow>> seamRows;
  int    seamEleNext = 0;                   // the monotone seam element tag counter (W5)
  long   nSeamRefusals = 0;                 // N-K4 refusals in this epoch (§6.1 idx 5)
  std::vector<double> seamTallyRec = std::vector<double>(19, 0.0);   // §6.1, the last accepted step
  int    seamFreeInside = 0;                // this step: free-row FE nodes inside the particles
  int    seamSupportChanged = 0;            // this step: ties whose kept node set changed
  bool   seamRefusedFlag = false;           // the last prepareStep refused at an N-K4 check
  // §3 steps 2-3 (before any grid node is retired): 0, or -1 with err (nothing changed)
  int    seamSupports(const std::map<long, double> &mass, double mmax, std::string &err);
  // §3 step 7 (after the particle elements are re-pointed): 0, -2 with err
  int    seamRepoint(bool &connChanged, std::string &err);
  void   seamTeardown(bool unbirth);        // elements out of the Domain and deleted
  int    seamRelink(std::string &err);      // after a restore
  void   seamRecord(void);                  // §3 step 12
  void   seamClearRows(void);               // every restore, before its version branch
  std::string seamAdmission(const LadrunoMPMAnalysisRefs &A) const;
  int    seamNextTag(void);
  int    prepareStep(double h, std::string &err);
  int    createElements(std::string &err);
  int    relinkElements(std::string &err);
  void   removeHostSPs(void);
  void   retireNode(long ext);
  void   teardownModeA(void);
  // #1512: the analysis rebuilds its links when the Domain's stamp differs from the one it stored. Called between
  // prepareStep and the analysis: a stamp that reads the same although the Domain changed is raised once more
  void   freshDomainStamp(int analysisStamp);
  bool   restoredSinceStep = false;         // #1512: recvSelf ran since the last call of freshDomainStamp
  bool   noStepSinceRestore = false;        // #1578: ... and no step is complete since then (a failed one is none)
  // #1510: the mode-A debug hooks make particle elements and grid nodes. An assembled host keeps them for its next
  // step. A matrix-free host has none, and `save` refuses it with some: for the time of one hook this object
  // lends it copies of its materials, and then puts back everything the hook touched
  struct HookVisit {
    explicit HookVisit(LadrunoMPMPattern &host);
    ~HookVisit();
    bool ready(std::string &err) const;     // false, with err: a material could not be copied
    bool lent(void) const { return active; }
    void analysisLooked(void) { putStampBack = false; }   // the user's analysis was linked to the hook's grid nodes
   private:
    HookVisit(const HookVisit &) = delete;
    HookVisit &operator=(const HookVisit &) = delete;
    LadrunoMPMPattern &h;
    bool   active, copied = true, putStampBack = true;
    int    stamp = 0;
    std::vector<NDMaterial *> own;          // the host's materials, out of the hook's reach
    // what prepareStep, prepareStepUP and teardownModeA write on the host besides its elements and nodes
    std::vector<char>    matOwnedByEle;
    std::vector<GridVel> gridVels;
    std::vector<unsigned char> alPend;
    std::vector<double>  piC, pendPiPerp, pendPiC, seamTallyRec;
    std::vector<std::pair<int, std::vector<double>>> tractionLoads;
    bool   basesSet = false, pendValid = false, pendFirst = false, seamRefusedFlag = false, diagnose = false;
    int    nodeBase = 0, nextNodeTag = 0, eleBase = 0, seamEleNext = 0, seamFreeInside = 0, seamSupportChanged = 0;
    long   nDomainChanges = 0, nConnChanges = 0, nSeamRefusals = 0;
    double stepT0 = 0.0;
  };
  void   updateCondForces(void);
  // WP-1435 (LadrunoMPMAdmission.cpp): no setting is ignored in silence. One bit per step driver:
  // explicit, explicit with contact rows, route S, assembled implicit / quasiStatic, matrix-free
  // implicit / quasiStatic (the columns of the guide's "Settings by mode").
  enum Driver : unsigned { DRV_F = 1u, DRV_FC = 2u, DRV_S = 4u, DRV_A = 8u, DRV_AQ = 16u,
                           DRV_MF = 32u, DRV_MFQ = 64u };
  unsigned driverNow(void) const;                  // the driver `mpm analyze` runs as the host stands
  static std::string driverNames(unsigned mask);
  // "" or the first setting drv refuses; `ignored` takes the controls it only warns about
  std::string settingsAdmission(unsigned drv, std::vector<std::pair<std::string, std::string>> *ignored = 0);
  static std::string boxText(const double *lo, const double *hi, int nd);   // "box (..) to (..)"
  std::string emptyGridVel(const GridVel &g) const;   // R4: "" or why the box is void
  int    stepAdmission(double t, double h, unsigned drv, std::string &err);   // R4, R7, R8, per step
  double stepMassCutoff(unsigned drv) const;       // the node cutoff the driver's step uses
  void   reportSeeding(int before, int shape, const double *geom, int ppc, int body) const;   // R6
  void   warnSettings(unsigned drv);               // the controls drv ignores
  void   warnOnce(const std::string &key, const std::string &text);
  std::set<std::string> warnedOnce;                // the warnings given in this epoch
 public:
  std::string noSuchBody(int body) const;          // R5: "" or the message, the known bodies listed
 private:
  // Both mode-A drivers (WP-1435 R2): the analysis objects each one uses, then settingsAdmission,
  // the soil stage, the two-phase values, the storage of the system and the FE seam.
  int    admitAnalysis(unsigned drv, const LadrunoMPMAnalysisRefs &A, std::string &err);
  int    writeAfterStep(std::string &err);
  int    packState(Vector &v);
  int    unpackState(const Vector &v);
  int    peekPack(const Vector &v) const;   // WP-301 round 5: version and mode, before any write
  // WP-301 round 5: `host` marks a soil-stage registration (the Parameter points at this host,
  // which a restore without `wipe` keeps); the others point into the particle materials and
  // keep their argv, so a restore can register the restored materials again.
  struct ParamRef { Domain *domain; int tag; Parameter *param; bool host; std::vector<std::string> args; };
  std::vector<ParamRef>   paramRefs;       // Parameters that hold our materials (F2)
  std::vector<ParamRef>   paramsToRebind;  // WP-301 round 5: material-bound, cleaned by a restore

  void detachParameters(void);
  void detachMaterialParameters(void);  // WP-301 round 5: material-bound only -> paramsToRebind
  void rebindParameters(void);          // WP-301 round 5: after a restore read cleanly
  int  releaseOwnMaterials(void);       // WP-301 (Q1): before a restore re-assigns `mats`; returns the count deleted
  int  restoreCount = 0;                // WP-301 (round 4): restoreProbe
  int  restoreReleased = -1;            // WP-301 (round 4): restoreProbe
  bool restoreRefusedFlag = false;      // WP-301 round 5: a restore failed after it began to write
  void linkRestored(void);                  // #1578
  bool stressNotBack(const NDMaterial *m) const;                    // #1578
  bool stressCorrected(const NDMaterial *m) const;                  // #1578: LadrunoHS -implex
  bool tangentNotBack(const NDMaterial *m) const;                   // #1578: every material but the elastic ones
  int  recvSelfBody(int commitTag, Channel &theChannel, FEM_ObjectBroker &theBroker, bool &began);
  // WP-232k (D9, D10, D13)
  struct StageReg { int matTag; bool intPath; };
  std::vector<StageReg>   stageRegs;       // Parameter ids STAGE_PARAM_BASE + index
  static constexpr int    STAGE_PARAM_BASE = 1000000;
  // the Parameter id of the (matTag, intPath) registration, reusing an existing one (review
  // item 5: the list does not grow with every `updateMaterialStage`)
  int                     stageRegId(int matTag, bool intPath);
  int                     sanisandStage = 0;   // the stage the last walk gave SANISAND particles
  std::map<int, int>      hsWalked;            // AMEND A1: HS tag -> the stage its last walk gave
  int                     restoredPackVersion = 0;   // review item 3: the last unpack's layout
  // WP-232k (review item 7): the soil class tags, in one place
  static bool             isSanisandTag(int classTag);
  static bool             isHSTag(int classTag);
  static bool             isSoilTag(int classTag);
  int                     refusalBase = 0;     // mode A: the WP-99 count at the attempt start
  int                     firstRefuserA = -1;  // mode A: the first particle whose commit refused
  bool soilStageRequest(const char **argv, int argc, int &matTag) const;
  // WP-232k (D18, #1109): mode F's prescribed grid velocities for the step [t, t + h]
  int  buildPrescribed(double t, double h, std::string &err);
  // WP-232k (D14): the first particle whose material refused the trial strain in this attempt
  int  firstTrialRefuserA = -1;
  int  admitMaterial(int matTag, NDMaterial *&copy, bool &isElastic, std::string &err);
  // WP-320: "" or why `mpm opening closed` does not take this material; a DruckerPrager particle material
  // exists; the restored materials get the switch, their gaps and their committed strains
  static bool  isDruckerPragerTag(int classTag);
  static std::string openingRefusal(NDMaterial *m);
  bool         anyDruckerPrager(void) const;
  int          restoreOpenings(std::string &err);
  void         warnOldBackStress(void) const;   // #1457: a pack below 11 with kinematic hardening
  void         warnFbarWasOff(void) const;      // #1614: a pack whose steps had no F-bar
  std::vector<double> restoredGap;     // the pack's gaps until restoreOpenings() hands them over (else empty)
  bool domainHasFreeDOF(std::string &which);
  bool isGridNode(int tag) const;
  void nameBody(int body);
  int  openOutputStage(std::string &err);
  int  writeOutputNow(std::string &err);
};

// The host in the Domain, or 0 (v1 allows one per Domain).
LadrunoMPMPattern *ladrunoMPMFindHost(Domain *theDomain);

// `mpm criticalTimeStep | particleData <f> | info time|summary` as doubles
// (OPS_LadrunoMPM.cpp): 1 handled, 0 not such a query, -1 error (printed).
// The classic-Tcl bridge uses it to publish full-precision Tcl doubles.
int ladrunoMPMDoubleQuery(Domain *dom, const std::vector<std::string> &args,
                          std::vector<double> &out);

#endif
