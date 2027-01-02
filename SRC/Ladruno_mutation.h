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

// Ladruno (ADR-87 D2) — mutation gates: making "the tests are green" falsifiable.
//
// WHAT
//   A mutation build deliberately sabotages ONE family's physics. CI then runs
//   that family's test suite and requires it to turn RED. A suite that stays
//   green while the physics is deleted is not testing the physics — that is a
//   defect of the same severity as a wrong stress, and this header is the
//   machinery that proves it either way.
//
// WHY THIS SHAPE (three deliberate choices)
//
//   1. ALWAYS COMPILED, never #ifdef'd out. The mutation call sites are real
//      C++ in every build; only the *mode constant* changes. So a refactor
//      that renames the vector a gate reads breaks the build immediately,
//      instead of silently disabling the gate and leaving a green CI lane that
//      proves nothing. Scaffolding that can rot into a no-op is worse than no
//      scaffolding: it reports safety it is not delivering.
//
//   2. ZERO COST WHEN OFF. With mode == LADRUNO_MUT_NONE every branch below is
//      `if (0 == k)`, which every optimizer folds away. The default build
//      carries no mutation code in its object files, so this cannot change a
//      shipped answer. (Verify, don't assume: `tests/test_mutation_framework.py`
//      pins that a default build reports no active mutation at runtime.)
//
//   3. MUTATE THE ELEMENT<->SOLVER CONTRACT, NOT THE INTERNALS. Gates are
//      placed in the Element API accessors (getTangentStiff, getInitialStiff,
//      getResistingForce, getResistingForceIncInertia), which is everything an
//      analysis can observe about an element. That makes a gate
//      formulation-agnostic — LadrunoBrick's six assembly paths (std/bbar,
//      URI, physical-hourglass, SSP, EAS, finite, hypo) are covered by four
//      call sites, and a NEW formulation is covered the day it is added,
//      because it cannot reach the solver except through these functions.
//
// MODES
//   ZERO   internal force -> 0. The canonical "replace the physics with
//          return 0". Any test that checks equilibrium, a reaction, or a
//          displacement must fail.
//   SCALE  internal force *= 1.5. The DIAGNOSTIC mode: it yields a
//          plausible-but-wrong answer rather than an obviously broken one, so
//          it separates suites that check values from suites that only check
//          "it ran without throwing" — precisely the failure mode ADR-87 was
//          written about. A suite green under SCALE is a smoke test.
//   IDENT  tangent -> identity, residual untouched. It asks whether anything
//          pins the tangent. WP-265 corrected the old reading here ("Newton
//          usually still converges, so most tests stay green"): with K = I a
//          static Newton step is dU = R, which DIVERGES on any model whose
//          stiffness eigenvalues leave (0, 2) -- every structural model -- and
//          a `Linear` step lands at u = F. Implicit dynamics survives only where
//          a0*M dominates the effective tangent; explicit integrators never
//          read K. Measured (WP-265 review, 2026-11-29), the IDENT kills are
//          mostly the wrong response of a K = I solve (CONTINUUM 36 %, CPML
//          79 %, SHELLMOD 43 %, mostly `Linear`), K read at an ELASTIC state
//          (25 / 19 / 50 %) and non-convergence (35 / 2 / 0 %). All of that is
//          coverage of "a tangent exists", not of "the tangent is right": a
//          subtly wrong tangent at a nonlinear state (symmetrized, a dropped
//          history or damage term) is caught only by the K-vs-FD gates at a
//          nonlinear state (tests/test_*tangent_gate*.py, 5 / 0 / 7 % of the
//          kills), which mutation_gate.py adds to each IDENT suite and
//          requires to die (must_kill).
//          IDENT is NOT a pure tangent mutation wherever something else is
//          built from a tangent: Rayleigh damping (betaK, betaK0 and betaKc
//          terms of the damping matrix and forces), CPML's damping matrix Cmat_
//          (replaced too), shell drilling stiffness taken from the section's
//          initial tangent (ShellMITC4, ASDShellQ4) and ASDShellQ4's EAS
//          residual. CriticalTimeStep reads getTangentStiff or getInitialStiff
//          (by useTangent) and so changes the TIME STEP, not a residual. Read a
//          kill on such a path as a residual or step change, not as tangent
//          coverage.
//
// USAGE (one line per accessor; FAMILY is a bare token, e.g. CONTINUUM)
//   const Vector &Foo::getResistingForce(void) {
//     formResidAndTangent(0);
//     LADRUNO_MUTATE_FORCE(CONTINUUM, resid);   // ADR-87 D2 gate
//     ...
//   }
//
// ADDING A FAMILY: add its LADRUNO_MUTATE_<FAMILY> default below, add it to
// anyActive(), add it to BOTH `ladrunoMutation` reporting tables (the twins in
// SRC/interpreter/OpenSeesOutputCommands.cpp and SRC/tcl/commands.cpp), add it
// to _ladruno_valid_families AND the cache STRINGS property in the root
// CMakeLists.txt, put the two macros in its accessors, register it in
// Ladruno_scripts/mutation_gate.py, and record the score in the family's
// verification manifest (ADR-87 D1). All of it, or the family is not `shipped`.
//
// The reporting tables and the CMake allow-list are the two that bite. Omit the
// CMake entry and the mutant configure dies loudly (fine). Omit the reporting
// tables and the mutant builds PERFECTLY, sabotages the physics exactly as
// asked, and then tells you it is `none` -- so mutation_gate refuses to run and,
// had it not asked, would have scored a mutant as a baseline and reported that
// the suite cannot detect deleted physics. Measured during ADR 91; the loop
// bounds in both tables were also hardcoded `i < 5` and are now derived from
// sizeof, so a table entry can never again be silently ignored.
//
// Grep the live gate list with:  grep -rn "LADRUNO_MUTATE_" SRC/

#ifndef Ladruno_mutation_h
#define Ladruno_mutation_h

#include <Vector.h>
#include <Matrix.h>

// ---- modes ---------------------------------------------------------------
#define LADRUNO_MUT_NONE  0
#define LADRUNO_MUT_ZERO  1
#define LADRUNO_MUT_SCALE 2
#define LADRUNO_MUT_IDENT 3
// WP-232m (C10): family MPM only (the root CMakeLists refuses them elsewhere) -- the
// contact mutants of the multi-velocity step (LadrunoMPMContact.h): NOAPPROACH drops the
// approach test, NORMALFLIP flips the contact normal, NOFRICTION drops the friction.
#define LADRUNO_MUT_NOAPPROACH 4
#define LADRUNO_MUT_NORMALFLIP 5
#define LADRUNO_MUT_NOFRICTION 6
// WP-301 (G1m): family MPM only -- the mode-F restart mutants. RSTFRESH gives every restored
// particle material a fresh history (recvSelf, then revertToStart), RSTNOTALLY drops the restored
// contact tallies, RSTNOROWS the restored contact rows (LadrunoMPMPattern.cpp, LadrunoMPMImplicit.cpp).
#define LADRUNO_MUT_RSTFRESH   7
#define LADRUNO_MUT_RSTNOTALLY 8
#define LADRUNO_MUT_RSTNOROWS  9
// WP-303 (G-MUT): family MPM only -- RSTNOMF drops the restored matrix-free solver record (the
// flag and MFConfig) after a clean restore, so the run resumes on the assembled solver (#1299).
#define LADRUNO_MUT_RSTNOMF    10
// WP-306 (H5): family MPM only -- GVSTARTLESS makes GridVel::startless() false, so `mpm gridvel`
// accepts a `track` / `translate` box with no `start` or `profile` and `mpm analyze` runs a
// restored one, and drops cmdGridVel's refusal of a non-finite or sentinel (<= -1e299)
// explicit `start` (#1128); RSTSILENT skips Domain::recvSelf's warning that a rebuilding restore
// deletes the Domain's Parameters and recorders (#1301, SRC/domain/domain/Domain.cpp).
#define LADRUNO_MUT_GVSTARTLESS 11
#define LADRUNO_MUT_RSTSILENT   12
// WP-232n (N11): family MPM only -- the FE-MPM seam mutants (tests/mpm_seam_interface.md §9).
// SEAMNOG0 leaves the step-start gap g0 at 0, SEAMONESIDE drops the grid-side rows of the tie
// force, SEAMRAWS skips the renormalisation of the weights over the kept nodes, SEAMBORNREF
// births a tie with s = u of its FE node, as if measured from the undeformed position.
#define LADRUNO_MUT_SEAMNOG0    13
#define LADRUNO_MUT_SEAMONESIDE 14
#define LADRUNO_MUT_SEAMRAWS    15
#define LADRUNO_MUT_SEAMBORNREF 16
// WP-1435 (A6): family MPM only -- ADMSKIP makes the settings table shared by every `mpm analyze`
// driver (LadrunoMPMPattern::settingsAdmission) answer "ok", so a setting the driver cannot honour
// is ignored again; ARGDROP makes the leftover-argument check (OPS_LadrunoMPM.cpp) answer "none".
#define LADRUNO_MUT_ADMSKIP     17
#define LADRUNO_MUT_ARGDROP     18
// WP-320 (section 10): family MPM only, both in DruckerPrager.cpp and active only under `mpm opening closed`.
// GAPFORGET turns the gap into plastic strain at every commit (the defect of #1339); OPENDILATE lets the cone dilate
// while a point is open.
#define LADRUNO_MUT_GAPFORGET   19
#define LADRUNO_MUT_OPENDILATE  20
// WP-318 (T9): family MPM only -- the mode-A tangent and the mass cut-off
// (Ladruno_implementation/318_mpm_modea_tangent.md, section 4). MATGEO: `mpm tangent full` returns
// the `reduced` matrix. MCUTGLOBAL: the cut-off compares nodal masses with the heaviest particle of
// the model, the rule before WP-318. MATMID: the exact modulus without its midpoint terms (F_n = F_1).
// MATFBAR: WP-232j's F-bar terms on the exact modulus. MCUTLOCAL: the cut-off compares nodal masses
// with the heaviest particle in reach of the node.
#define LADRUNO_MUT_MATGEO      21
#define LADRUNO_MUT_MCUTGLOBAL  22
#define LADRUNO_MUT_MATMID      23
#define LADRUNO_MUT_MATFBAR     24
#define LADRUNO_MUT_MCUTLOCAL   25
// WP-319: family MPM only -- OLDNORMAL restores the contact normal and gap before Amendment 3 of
// tests/mpm_contact_interface.md (the larger mass gradient with box extents, #1330), NOFALLBACK
// gives no normal to a pair node whose bodies' hulls touch or overlap, HELDNOISE restores Amendment
// 3's rule at the nodes of a `fix` face: no held-flat test (A5.2), so what is left of the normal
// after the held components are dropped is used however small it is (LadrunoMPMContact.h).
#define LADRUNO_MUT_OLDNORMAL   26
#define LADRUNO_MUT_NOFALLBACK  27
#define LADRUNO_MUT_HELDNOISE   28
// #1639: family MPM only -- the base acceleration of `mpm baseAcceleration`. BASESIGN flips its sign, BASELAMBDA
// multiplies it by the load factor of `mpm timeSeries`, BASESTART takes the record at the start of the step (or of the
// part of a cut step), BASENOFLUID leaves it out of the drive of the pore fluid.
#define LADRUNO_MUT_BASESIGN    29
#define LADRUNO_MUT_BASELAMBDA  30
#define LADRUNO_MUT_BASESTART   31
#define LADRUNO_MUT_BASENOFLUID 32

// WP-237f: the limit-analysis engine, family LIMIT only. NOTRACTION empties the traction continuity rows of the
// Lower program, NOGRAVITY drops the fixed body force, RESULTANTFLIP turns the sign of the footing resultant, and
// WEAKCONE takes a strength 1.5 times too high. The other five switch off one rule of the problem file each: LAXSTORAGE
// lets a dataset with a filter pass, ZEROTEXT a zero byte inside a text, SHAREDNODE a mid-edge node that is
// also a vertex or serves two edges, ONEVERTEX tests one vertex of a roller facet instead of three, and IDLELOAD counts
// the b1 of a region without elements. SRC/analysis/limit/LadrunoLimitKernel.h repeats the nine codes.
#define LADRUNO_MUT_NOTRACTION  33
#define LADRUNO_MUT_NOGRAVITY   34
#define LADRUNO_MUT_RESULTANTFLIP 35
#define LADRUNO_MUT_WEAKCONE    36
#define LADRUNO_MUT_LAXSTORAGE  37
#define LADRUNO_MUT_ZEROTEXT    38
#define LADRUNO_MUT_SHAREDNODE  39
#define LADRUNO_MUT_ONEVERTEX   40
#define LADRUNO_MUT_IDLELOAD    41

// #1669: family MPM only -- the tied sides of `mpm tie`. TIEDROP drops the nodes that a particle reaches beyond a tied
// side, TIEPERIOD takes the remainder of a node number modulo n + 1, TIECORNER leaves the F-bar corner at node n, which
// carries no mass, TIEONE counts one of the two corners that are one node on a tied axis of one cell.
#define LADRUNO_MUT_TIEDROP     42
#define LADRUNO_MUT_TIEPERIOD   43
#define LADRUNO_MUT_TIECORNER   44
#define LADRUNO_MUT_TIEONE      45

// ---- per-family selector --------------------------------------------------
// Set by the build system, e.g. -DLADRUNO_MUTATE_CONTINUUM=1. Anything not
// set by the build defaults to NONE, so a default build is unmutated.
#ifndef LADRUNO_MUTATE_CONTINUUM
#  define LADRUNO_MUTATE_CONTINUUM LADRUNO_MUT_NONE
#endif
#ifndef LADRUNO_MUTATE_UP
#  define LADRUNO_MUTATE_UP LADRUNO_MUT_NONE
#endif
#ifndef LADRUNO_MUTATE_CONTACT
#  define LADRUNO_MUTATE_CONTACT LADRUNO_MUT_NONE
#endif
#ifndef LADRUNO_MUTATE_EXPLICIT
#  define LADRUNO_MUTATE_EXPLICIT LADRUNO_MUT_NONE
#endif
#ifndef LADRUNO_MUTATE_SANISAND
#  define LADRUNO_MUTATE_SANISAND LADRUNO_MUT_NONE
#endif
// ADR 91: the shell section stiffness-modifier decorator. Gated at the SECTION
// resultant/tangent, not at an element -- the whole feature IS a constitutive
// transform, so the section accessors are its only physics surface.
#ifndef LADRUNO_MUTATE_SHELLMOD
#  define LADRUNO_MUTATE_SHELLMOD LADRUNO_MUT_NONE
#endif
#ifndef LADRUNO_MUTATE_CPML
#  define LADRUNO_MUTATE_CPML LADRUNO_MUT_NONE
#endif
// WP-232: the explicit MPM engine (SRC/domain/pattern/ladrunoMPM). It has no
// Element accessor, so its gates sit in the engine step itself
// (LadrunoMPMCore.h, which repeats this default to stay OpenSees-free): ZERO
// drops the P2G internal force, SCALE multiplies the G2P position increment by
// SCALE_FACTOR (ADR 232 §8). WP-232l (T11): IDENT cuts the two-phase u-p coupling (Q
// never assembled, the P5a pressure projection skipped), so the two-phase oracles go red.
// WP-232m (C10): NOAPPROACH / NORMALFLIP / NOFRICTION (4-6) sabotage the contact step; WP-319:
// OLDNORMAL (26), NOFALLBACK (27) and HELDNOISE (28) its normal.
// WP-301 (G1m): RSTFRESH / RSTNOTALLY / RSTNOROWS (7-9) sabotage the mode-F database restore.
// WP-303 (G-MUT): RSTNOMF (10) drops the restored matrix-free solver record.
// WP-306 (H5): GVSTARTLESS (11) lets a startless `track` / `translate` gridvel and a sentinel
// explicit `start` through (#1128);
// RSTSILENT (12) silences Domain::recvSelf's rebuild warning (#1301) -- the one MPM-family gate
// outside the MPM sources (Domain.cpp includes this header for it).
// WP-232n (N11): SEAMNOG0 / SEAMONESIDE / SEAMRAWS / SEAMBORNREF (13-16) sabotage the seam tie
// (LadrunoMPMSeam.cpp, LadrunoMPMSeamTie.cpp).
// WP-1435 (A6): ADMSKIP (17) skips the settings admission, ARGDROP (18) the leftover-argument check.
// WP-320: GAPFORGET (19) and OPENDILATE (20) sabotage the opening law of DruckerPrager (UWmaterials/DruckerPrager.cpp).
#ifndef LADRUNO_MUTATE_MPM
#  define LADRUNO_MUTATE_MPM LADRUNO_MUT_NONE
#endif
#ifndef LADRUNO_MUTATE_LIMIT
#  define LADRUNO_MUTATE_LIMIT LADRUNO_MUT_NONE
#endif

namespace LadrunoMutation {

// The SCALE factor is deliberately NOT near 1.0: a 50% error must be caught by
// any test that checks a value to engineering tolerance, so a green result
// under SCALE means the value is unchecked, never "the tolerance was tight".
const double SCALE_FACTOR = 1.5;

// True iff any family is mutated. Reported by the `ladrunoMutation` verb so a
// harness can refuse to interpret results from a mutant binary as physics.
inline bool anyActive(void)
{
  return (LADRUNO_MUTATE_CONTINUUM != LADRUNO_MUT_NONE) ||
         (LADRUNO_MUTATE_UP        != LADRUNO_MUT_NONE) ||
         (LADRUNO_MUTATE_CONTACT   != LADRUNO_MUT_NONE) ||
         (LADRUNO_MUTATE_EXPLICIT  != LADRUNO_MUT_NONE) ||
         (LADRUNO_MUTATE_SANISAND  != LADRUNO_MUT_NONE) ||
         (LADRUNO_MUTATE_SHELLMOD  != LADRUNO_MUT_NONE) ||
         (LADRUNO_MUTATE_CPML      != LADRUNO_MUT_NONE) ||
         (LADRUNO_MUTATE_MPM       != LADRUNO_MUT_NONE) ||
         (LADRUNO_MUTATE_LIMIT     != LADRUNO_MUT_NONE);
}

// Sabotage an internal-force vector. Placed AFTER the force is formed and
// BEFORE element loads/inertia are folded in, so the mutation hits the
// constitutive path only — an inertia- or load-driven test that survives is
// telling the truth about what it covers.
inline void force(int mode, Vector &v)
{
  if (mode == LADRUNO_MUT_ZERO)
    v.Zero();
  else if (mode == LADRUNO_MUT_SCALE)
    v *= SCALE_FACTOR;
  // IDENT is a tangent-only mode: the residual is deliberately left exact so
  // the run still converges and the gate measures tangent coverage alone.
}

// Sabotage a stiffness matrix. IDENT replaces K with the identity, which keeps
// the matrix non-singular (the solve proceeds; whether Newton then reaches the
// root depends on the model -- see IDENT above) so the gate measures whether
// anything CHECKS the tangent rather than merely whether the solve survives.
inline void tangent(int mode, Matrix &m)
{
  if (mode == LADRUNO_MUT_ZERO)
    m.Zero();
  else if (mode == LADRUNO_MUT_SCALE)
    m *= SCALE_FACTOR;
  else if (mode == LADRUNO_MUT_IDENT) {
    m.Zero();
    const int n = (m.noRows() < m.noCols()) ? m.noRows() : m.noCols();
    for (int i = 0; i < n; i++)
      m(i, i) = 1.0;
  }
}

} // namespace LadrunoMutation

// ---- call-site macros -----------------------------------------------------
// FAMILY is a bare token (CONTINUUM, UP, ...). Token-pasting resolves it to
// that family's mode constant, so an unknown family is a COMPILE error rather
// than a silently inactive gate.
#define LADRUNO_MUTATE_FORCE(FAMILY, VEC) \
  LadrunoMutation::force(LADRUNO_MUTATE_##FAMILY, (VEC))

#define LADRUNO_MUTATE_TANGENT(FAMILY, MAT) \
  LadrunoMutation::tangent(LADRUNO_MUTATE_##FAMILY, (MAT))

#endif // Ladruno_mutation_h
