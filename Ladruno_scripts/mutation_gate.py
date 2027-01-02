#!/usr/bin/env python3
"""ADR-87 D2 — mutation gates: make "the tests are green" falsifiable.

A mutation build sabotages one physics family (see SRC/Ladruno_mutation.h).
This driver runs a family's suite against a normal binary and against a mutant
one, and reports what fraction of the tests NOTICED. A test that passes while
the physics is deleted is not testing the physics; the list of such survivors
is the actionable output of this tool, more than the score itself.

    # 1. normal build, record the baseline
    python Ladruno_scripts/mutation_gate.py run --family CONTINUUM \\
        --out artifacts/base.json

    # 2. rebuild with -DLADRUNO_MUTATE_FAMILY=CONTINUUM -DLADRUNO_MUTATE_MODE=ZERO
    python Ladruno_scripts/mutation_gate.py run --family CONTINUUM \\
        --expect CONTINUUM=ZERO --out artifacts/zero.json

    # 3. score
    python Ladruno_scripts/mutation_gate.py score --baseline artifacts/base.json \\
        --mutant artifacts/zero.json

WHY THE --expect CHECK IS NOT OPTIONAL
    The gate's claim is "the tests went red BECAUSE the physics was deleted".
    If a mutant build silently failed and the harness re-ran the previous
    binary, every test would pass and the tool would report the exact opposite
    of the truth -- "this suite cannot detect deleted physics" -- with no error
    anywhere. Every run therefore asks the binary what it is (`ladrunoMutation`)
    and refuses to proceed on a mismatch. Same fail-loud idiom as
    `ladrunoBuild` for stale-.pyd detection.
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
TESTS = REPO / "tests"

# --- family registry -------------------------------------------------------
# Each family names the suite that is supposed to be its evidence, and the
# floor its ZERO-mode score must clear. Thresholds are deliberately per-family
# and are RATCHETS: raise one when the suite improves, never lower it to make a
# red gate green -- that would be the same false comfort D2 exists to remove.
# INVARIANT: a family's `paths` must select exactly the suite whose elements
# actually carry that family's LADRUNO_MUTATE_* call sites. Selecting a wider
# net silently deflates the score -- tests of an UNMUTATED element cannot fail,
# so they look like "tests that ignore the physics" when they are nothing of
# the kind. (Caught during WP-2: the first CONTINUUM glob pulled in
# LadrunoBrick20 tests before that element had its gates.)
# --- IDENT (WP-265) -----------------------------------------------------------
# Until WP-265 every family's IDENT floor was 0.0 because IDENT was never MEASURED:
# ladruno_mutation.yml builds only ZERO and SCALE, and the floor was declared from the
# header's guess that "Newton usually still converges". Measured, the suites DO see an
# identity tangent, but mostly for reasons unrelated to whether a tangent is RIGHT. The
# review classification of the IDENT kills (2026-11-29):
#                 non-convergence   wrong response of a   K read at an    K-vs-FD at a
#                                   K = I solve (mostly   ELASTIC state   NONLINEAR state
#                                   algorithm Linear)                     (the WP-265 gates)
#   CONTINUUM          35 %               36 %                25 %              5 %
#   CPML                2 %               79 %                19 %              0 %
#   SHELLMOD            0 %               43 %                50 %              7 %
# Divergence is not the main mechanism. A SUBTLY wrong tangent at a nonlinear state (a
# symmetrized one, a dropped history or damage term) is caught only by the K-vs-FD
# gates: the rest of each suite would stay green. Each gated family's IDENT suite is
# therefore its ordinary suite PLUS such a gate (`paths_by_mode`), and `score` requires
# every baseline-passing `*tangent_gate*` test to be KILLED (MUST_KILL below), so the
# floor cannot be met by the indirect kills alone (CONTINUUM scored 0.436 >= 0.40
# without its gate legs). The gate files stay OUT of ZERO/SCALE on purpose: under
# SCALE K and the FD of the force scale together (1.5K = d(1.5f)) and the gate passes;
# under ZERO both are 0 and the relative error is 0/0 = NaN. Either way they add
# nothing there.
# IDENT RUNS ARE MANUAL, dispatch-only: no workflow builds an IDENT mutant, so these
# floors are enforced only when someone runs mutation_build.bat <F> IDENT and
# `run`/`score` (the commands are in the WP-265 handoff on PR #1179). A run takes hours
# (CONTINUUM: about 4 h 47 min of build + suite on the dev box, 2026-11-29). Re-run
# after a change to a family's tangent path or to its gate file.
# The IDENT floors below are MEASURED (orchestrator, 2026-11-29), each ~0.05-0.1 under
# its score like the ZERO/SCALE floors: MSVC build of 9487ef843 (dist\bin) vs
# dist\mut_<F>_IDENT built by Ladruno_scripts\mutation_build.bat <F> IDENT from the
# same tree; `mutation_gate.py run/score`, artifacts\wp265\<F>_score.json.
#   CONTINUUM 118/263 = 0.449 -> floor 0.40   (the 6 test_continuum_tangent_gate legs: 6/6 killed;
#             the review round grew the file to 17 legs + 4 strict xfails, all 17 red
#             on dist\mut_CONTINUUM_IDENT, so the next measurement should read ~129/274)
#   SHELLMOD   14/22  = 0.636 -> floor 0.55   (test_shellmod_tangent_gate: 1/1 killed)
#   CPML      108/144 = 0.750 -> floor 0.65
#   MPM        14/14  = 1.000 -> floor 0.90   (re-measured on the current tree)
# The provisional floors (0.30 / 0.40 / 0.55) were set under the predictions so this
# first measurement could only raise them, as the ratchet rule demands.
# Families with no LADRUNO_MUTATE_* call sites (UP, CONTACT, EXPLICIT, SANISAND) keep
# IDENT 0.0: no mutant can change their results (cmd_run refuses them). EXPLICIT has
# no tangent at all, so IDENT is inapplicable to it even once gated.
FAMILIES = {
    # 3D hex continuum lane: LadrunoBrick (std/bbar/URI/physical/SSP/EAS,
    # -geom finite + hypo) and LadrunoBrick20. Both are gated.
    "CONTINUUM": {
        "paths": ["test_ladrunoBrick*.py", "test_brick_inertia_skip.py"],
        # WP-265: + the small-strain formulations' K-vs-FD gate at a plastic state.
        "paths_by_mode": {"IDENT": ["test_ladrunoBrick*.py", "test_brick_inertia_skip.py",
                                    "test_continuum_tangent_gate.py"]},
        "must_kill": {"IDENT": ["test_continuum_tangent_gate::"]},
        # ZERO deletes the internal force outright: a suite that checks
        # equilibrium, reactions or displacements must overwhelmingly notice.
        "min_score": {"ZERO": 0.60, "SCALE": 0.40, "IDENT": 0.40},   # IDENT measured 0.449 (WP-265)
    },
    # ADR 91 shell stiffness-modifier decorator. Gated at the SECTION accessors
    # (getStressResultant / getSectionTangent / getInitialTangent), not at an
    # element: the whole feature is a constitutive transform, so that is its
    # only physics surface. MEASURED ZERO score 0.733 (11/15 killed), floor 0.60.
    # The four survivors are all legitimately physics-free and were checked one
    # by one: three PARSE-TIME refusal tests (R1/R3/R4), which never run an
    # analysis and so cannot notice deleted physics, plus
    # g4_companion_naive_diagonal_scaling_would_be_indefinite, a pure-numpy
    # assertion that never calls OpenSees at all (it documents WHY the congruence
    # form was chosen over diagonal-only scaling). The actual G4 SPD test, which
    # does assemble a patch, IS killed. Gated.
    "SHELLMOD": {
        "paths": ["test_ladrunoShellModifier*.py"],
        # WP-265: + ShellMITC4-on-LadrunoShellModifier K-vs-FD gate at a plastic state.
        "paths_by_mode": {"IDENT": ["test_ladrunoShellModifier*.py",
                                    "test_shellmod_tangent_gate.py"]},
        "must_kill": {"IDENT": ["test_shellmod_tangent_gate::"]},
        "min_score": {"ZERO": 0.60, "SCALE": 0.30, "IDENT": 0.55},   # IDENT measured 0.636 (WP-265)
    },
    "CPML": {
        "paths": [
            "test_ladruno_cpml_waveguide_mms.py",
            "test_ladruno_cpml_greens_lamb.py",
            "test_ladruno_cpml_ecosystem.py",
            "test_ladruno_cpml_up.py",
        ],
        # WP-265: no new file. The suite already carries K-vs-FD gates
        # (waveguide test_group1_opensees_finite_difference_tangent x18, cpml_up
        # test_up_gate0_oracle_14_cases_and_fd_tangent) and printA / 'stiff' /
        # 'damping' oracle reads, so its own paths are the IDENT suite.
        "must_kill": {"IDENT": [
            "test_ladruno_cpml_waveguide_mms::test_group1_opensees_finite_difference_tangent",
            "test_ladruno_cpml_up::test_up_gate0_oracle_14_cases_and_fd_tangent"]},
        "min_score": {"ZERO": 0.60, "SCALE": 0.40, "IDENT": 0.65},   # IDENT measured 0.750 (WP-265)
    },
    # WP-232 explicit MPM engine. It has no Element accessor, so the gates sit
    # in the engine step (LadrunoMPMCore.h): ZERO drops the P2G internal force,
    # SCALE multiplies the G2P position increment by 1.5 (ADR 232 section 8).
    # The suite is the binary-driven one; the standalone g++ core check
    # (test_mpm_engine_core_cpp.py) compiles its own unmutated copy and is
    # deliberately NOT selected, so it cannot deflate the score.
    "MPM": {
        # Measured 2026-11-13 on 8143d88af (Python half; the mutant build has
        # no OpenSees.exe, so run with LADRUNO_TCL_EXE pointing nowhere in BOTH
        # runs, or the Tcl half scores as immune survivors): ZERO 18/38 = 0.474.
        # The 20 survivors are physics-free for the internal force by design:
        # the unit hooks (shape, critdt, masscut), the stress-free closed forms
        # (translation, overhang, freefall) and the PIC<FLIP / linear>GIMP
        # orderings. Every stress-bearing case dies. SCALE (778145f3a): 22/38 =
        # 0.579; survivors are the unit hooks, the orderings, and three cases
        # that never test a position increment: incline_stick (8.6e-5 m of
        # motion, x1.5 still inside its 0.005 m band), k0_quiet_start (exactly
        # at rest) and roller_slide (a velocity check).
        # WP-232f adds mode A's suite (test_ladruno_mpm_implicit_engine.py): ZERO
        # drops the particle element's internal force, SCALE the batched G2P
        # position increment. Re-measured 2026-11-15 on the COMBINED suite, mutants
        # built from c24eeae45 (C++ of the review round), same Python-half run
        # conditions as above:
        #   ZERO : 37/80 = 0.463 (mode F 18/39, mode A 19/41). Mode-A kills: the
        #     column and the Newmark bar rows, the 3D bar, the HHT / GeneralizedAlpha
        #     bar, the betaK Rayleigh decay, the r1 bands (cantilever QS tip,
        #     transient first peak and period), the cantilever QS / transient /
        #     footing r1 report rows, the cantilever data row, the reaction check,
        #     recorder synchrony, the FD tangent check, the footing fresh-process
        #     restart, the plain-analyze refusal (its set-up steps no longer
        #     converge) and the DisplacementControl refusal (its admitted first step
        #     fails). Survivors: the other refusals (physics-free), the retry /
        #     re-seed / bar-restart protocols and counters (the binary against
        #     ITSELF), the translations (stress-free) and the reset / removed-element
        #     lifecycle tests.
        #   SCALE: 31/80 = 0.388 (mode F 23/39, mode A 8/41). Mode-A kills: the 2D
        #     and 3D rigid translations (quasi-static), the transient gridvel
        #     translations (Transformation / Penalty x flip 1 / 0), and the r1
        #     cantilever bands that read positions (QS tip, transient first peak).
        #     Survivors: rows that read stresses (from F, not x), velocities or
        #     periods, refusals, lifecycle, and protocols comparing the binary with
        #     itself.
        # WP-232i adds test_ladruno_mpm_bspline_mms.py, 7 tests: the MMS rows G2, G3, G4 and
        # their cubic rows (G5) on 1/h = 8, 16, 32, and the quarter-period oracle
        # (e(T/4) <= 0.05, bspline2 G2 at 1/h = 32; critic A2). Its basis / G7 / G8 file is
        # NOT selected (unit and self-equality checks, physics-free by design). Re-measured
        # 2026-11-16 on 4673949fe (mutants dist/mut_MPM_ZERO, dist/mut_MPM_SCALE), same
        # Python-half run conditions, baseline 87 passing:
        #   ZERO : 43 passing -> 0.506. Kills all 7 new tests.
        #   SCALE: 53 passing -> 0.391. Kills G4, G5-G4 and the e(T/4) oracle; the
        #     one-period rows G2, G3, G5-G2, G5-G3 survive (at one period e is a drift norm;
        #     SCALE dies on the warrant run's G3 ladder, G6). The margin RESTS ON THE ORACLE:
        #     without it SCALE scores 33/87 = 0.379, under its floor. Floors unchanged.
        # WP-232j adds test_ladruno_mpm_antilocking_switch.py (gate row L7, the switch oracle
        # footing_j2_r1 on / off): ZERO drops the footing reaction (both legs die); SCALE moves
        # the particles 1.5x the grid under the footing. Its kinematics / tangent files are NOT
        # selected: the affine hooks never touch the internal force or G2P, and the tangent
        # check is blind to SCALE -- they would only add survivors. Scores re-measured on the
        # 232j mutants by the orchestrator (wp-briefs.md "232j" L7).
        "paths": ["test_ladruno_mpm_engine.py",       # the cases suite; lifecycle/refusal tests are physics-free
                  "test_ladruno_mpm_implicit_engine.py",
                  "test_ladruno_mpm_bspline_mms.py",
                  "test_ladruno_mpm_antilocking_switch.py",
                  # WP-232l: route S's gates file (T0 iii, T13 translation, T5 route S and the
                  # short forms run its P2G internal force and its G2P positions).
                  "test_ladruno_mpm_twophase_gates.py"],
        # WP-232l, orchestrator's ruling after CI run 44551994541 on 439fee82b (decided before any
        # re-score, not tuned to it). The review of record had added the two-phase oracle and FE
        # identity files to "paths". ZERO and SCALE cannot reach them by construction: T1's common
        # state has sigma' = 0 and checks no position, and T0 (i) is a block dump. They added only
        # survivors (ZERO 0.453 against its 0.46 floor, SCALE 0.316), the same reason 232i / 232j
        # left their kinematics and tangent files out. Those two files are IDENT's suite instead:
        # IDENT cuts the u-p coupling (Q and the P5a projection), which is exactly what they check.
        # CI builds no IDENT mutant; IDENT stays the recorded manual 14/14 red on d77caf8fd.
        # "paths_by_mode" replaces "paths" for the named mode. The ZERO/SCALE floors were
        # left as they were by that ruling; WP-265 set the IDENT floor below.
        # WP-232m (C10): three contact mutants, each scored on C0 alone (232m-V's oracle match,
        # tests/mpm_contact_interface.md): NOAPPROACH corrects every pair node, approaching or
        # not; NORMALFLIP negates n_A; NOFRICTION drops the tangential reduction (mu -> 0).
        # The gate row is "each mutant turns C0 red". The floors were provisional at one kill
        # (0.01) until measured, then ratcheted to just under the scores; never lower them.
        # Measured 2026-12-05, esmeralda job 12516, engine 2b845a566 with the mutants built from
        # that tree, C0 56 tests (baseline 56/56): NOAPPROACH 16/56 = 0.286, NORMALFLIP 28/56 =
        # 0.500, NOFRICTION 24/56 = 0.429; the survivors are C0's oracle-only self-checks.
        # Re-measured 2026-12-23 for WP-319 (Amendment 3's cases: C0 has 92 tests, 48 of them on the
        # engine), mutants of 28606e7d3 (MSVC), baseline 92/92: NORMALFLIP 48/92 = 0.522, every engine
        # test, so must_kill names them; NOFRICTION 44/92 = 0.478, the mu 0 deck's 4 survive;
        # NOAPPROACH 32/92 = 0.348, 16 engine tests survive (the edge, face and fixdamp decks, and the
        # pair-node dump of the three block decks and of the anisotropic one: none of these seven has a
        # flag-1 node). The other survivors of each are the 44 oracle-only tests.
        # Re-measured 2026-12-23 for Amendment 4 (the case c0_heldflat_2d_gimp and the 22nd tally: C0
        # has 99 tests, 52 of them on the engine), mutants of 77aa3cc3b (MSVC), baseline 99/99:
        # NORMALFLIP 52/99 = 0.525, NOFRICTION 48/99 = 0.485, NOAPPROACH 36/99 = 0.364. Each gains the
        # new case's 4 engine tests and loses none. The floors of the last two go up with the scores.
        # Re-measured 2026-12-24 for Amendment 5 (two cases with particles of different size: C0 has 115
        # tests, 60 of them on the engine), mutants of bec17ecc0 (MSVC), baseline 115/115: NORMALFLIP
        # 60/115 = 0.522, NOFRICTION 56/115 = 0.487, NOAPPROACH 44/115 = 0.383. Each gains the two cases'
        # 8 engine tests and loses none; NOAPPROACH's floor goes up with its score.
        # ZERO and SCALE do not select the contact files, so their recorded scores are untouched.
        # WP-301 (G1m): three restart mutants, scored on the mode-F restart file's Python shapes
        # (a mutant build has no OpenSees.exe): RSTFRESH restores every particle material with
        # no history, RSTNOTALLY drops the restored contact tallies, RSTNOROWS the restored rows.
        # The gate row is "each mutant turns G1 red" (must_kill below). The floors were provisional
        # at one kill (0.01) until measured, then ratcheted; never lower them. Measured
        # 2026-12-14 on mutants built from 851e8a386: each of RSTFRESH, RSTNOTALLY and RSTNOROWS
        # turns 12/12 of test_g1_python red (pytest run by hand: `mutation_gate.py run
        # --module-dir` finds no tests on Windows, issue #1300, so no whole-file score exists
        # yet). The floor is the lower bound those 12 kills guarantee over the file's 70
        # collected tests (12/70 = 0.171, every other test counted a survivor): 0.17.
        # Whole-file scores, measured 2026-12-24 for WP-319 (pack 11 has six tallies more), mutants of
        # bec17ecc0 (MSVC), the module directory on PYTHONPATH instead of --module-dir (#1300),
        # LADRUNO_TCL_EXE pointing nowhere in both runs, 24 threads; the file has 75 tests, 58 of
        # them pass in the baseline and the 17 Tcl ones skip: RSTFRESH 35/58 = 0.603, RSTNOTALLY
        # 18/58 = 0.310, RSTNOROWS 22/58 = 0.379; all 12 of test_g1_python die in each. The floors sit
        # under the lower of two other countings of the same runs: with an OpenSees.exe the 17 Tcl tests
        # run the unmutated exe and survive (0.467, 0.240, 0.293), and below 8 threads the t8 arms skip
        # (0.596, 0.231, 0.308).
        "paths_by_mode": {"IDENT": ["test_ladruno_mpm_twophase_oracle.py",
                                    "test_ladruno_mpm_twophase_fe_identity.py"],
                          "NOAPPROACH": ["test_ladruno_mpm_contact_c0.py"],
                          "NORMALFLIP": ["test_ladruno_mpm_contact_c0.py"],
                          "NOFRICTION": ["test_ladruno_mpm_contact_c0.py"],
                          "RSTFRESH": ["test_ladruno_mpm_modef_restart.py"],
                          "RSTNOTALLY": ["test_ladruno_mpm_modef_restart.py"],
                          "RSTNOROWS": ["test_ladruno_mpm_modef_restart.py"],
                          # WP-303 (G-MUT): drops the restored matrix-free solver record (#1299).
                          # Measured 2026-12-15 by hand (#1300) on the mutant built from 8a47bf65f:
                          # 14/18 of the file red (G-SCATTER deselected), every G-MF restore test
                          # among them, on assertions; the 4 survivors are G-MF's reference check
                          # at 1 and 4 threads, G-X (b) and G-OLD (a), which restore no
                          # matrix-free pack. Below 4 cores the t4 arms skip (8/11 = 0.727), so
                          # the floor sits just under that: 0.72.
                          "RSTNOMF": ["test_ladruno_mpm_modea_mf_restart.py"],
                          # WP-306 (H5): GVSTARTLESS makes GridVel::startless() false (#1128: a
                          # `track` / `translate` gridvel with no `start` or `profile` is accepted,
                          # a restored one runs, and an explicit sentinel / non-finite `start` is
                          # accepted), RSTSILENT skips Domain::recvSelf's rebuild
                          # warning (#1301). Gate rows: GVSTARTLESS turns H2 and H3 red, RSTSILENT
                          # turns H4 red. Measured 2026-12-16 by hand (#1300) on the mutants built
                          # from 6b8bcfef4: GVSTARTLESS 6/10 of the file red (H2 x4, the explicit-
                          # start row, H3; survivors H2c x2, H4, H4c), RSTSILENT 1/10 (H4). With
                          # an OpenSees.exe the Tcl H2 arm runs the UNMUTATED exe and survives
                          # (6/11 = 0.545, 1/11 = 0.091), so the floors sit just under that.
                          "GVSTARTLESS": ["test_ladruno_mpm_hardening.py"],
                          "RSTSILENT": ["test_ladruno_mpm_hardening.py"],
                          # WP-232n (N11): the FE-MPM seam mutants (Ladruno_mutation.h 13-16). The
                          # gate rows are N7 (SEAMNOG0), N6 (SEAMONESIDE), N0 (SEAMRAWS) and N13
                          # (SEAMBORNREF) of tests/mpm_seam_verification_plan.md section 3; the
                          # must_kill below names each row's test and those that see the same defect
                          # another way. Measured 2026-12-23, Windows, mutants built from 006668ea9
                          # (SEAMBORNREF from 3d7c9e5de; same SRC), 101 baseline passes, the same
                          # kills with Pardiso and with UmfPack:
                          #   SEAMNOG0    20/101 = 0.198   SEAMRAWS     15/101 = 0.149
                          #   SEAMONESIDE 51/101 = 0.505   SEAMBORNREF   3/101 = 0.030
                          # 45 tests survive all four: they make no tie force (36 refusals and
                          # warnings, the two N1 rows, the solver choice, a mesh without MPM, `-k auto`
                          # and the ties record of a tie at rest, `mpm reset`, a node that hangs free)
                          # or compare the binary with itself (N10). The others see at least one defect:
                          # a check from rest has g0 = 0 anyway (SEAMNOG0), a full support sums to one
                          # (SEAMRAWS), a row present from the start is born at u = 0 (SEAMBORNREF).
                          # Table in the plan, 0d. The floors sit just under the scores; a new test
                          # that no mutant can reach lowers the scores, never the floors.
                          "SEAMNOG0": ["test_ladruno_mpm_seam.py"],
                          "SEAMONESIDE": ["test_ladruno_mpm_seam.py"],
                          "SEAMRAWS": ["test_ladruno_mpm_seam.py"],
                          "SEAMBORNREF": ["test_ladruno_mpm_seam.py"],
                          # WP-1435 (A6): ADMSKIP makes the settings admission shared by the
                          # seven `mpm analyze` drivers answer "ok" (gate A1 red), ARGDROP the
                          # leftover-argument check answer "none" (gate A3 red). Each is scored
                          # on the file of its own gate: a test of the argument reader cannot see
                          # ADMSKIP, so on one common file each new one lowered its score. Measured
                          # 2026-12-23 with `run` / `score` (the mutant's folder on PYTHONPATH, no
                          # --module-dir: #1300), sound build and mutants from 8bc349c49, baselines
                          # 434/434 and 243/243. The floors sit a few tests under the scores (161
                          # and 132 kills); never lower them. Measured again 2026-12-24 with the
                          # seam, WP-318, WP-320, WP-319 and WP-1483 in: ADMSKIP 178/469 = 0.380 (92 of
                          # the 110 `refuses` cells, 45 of the 52 `warns` cells; the 7 of solver:coarse
                          # are refused at the command), ARGDROP 155/267 = 0.581 without OpenSees.exe.
                          # The counts below are the ones of 2026-12-23.
                          #   ADMSKIP 167/434 = 0.385: 87 of the 98 `refuses` cells of A1, 39 of
                          #     the 48 `warns` cells, the 34 other A1 tests of a refusal or an
                          #     ignored control, and R5's twoPhase at analyze (7/7). Other code
                          #     refuses the 11 cells that survive: `solver direct` with options (7,
                          #     the leftover check; no mutant kills these in its own file),
                          #     condForce in mode F (3, at the command), stress in route S (its own
                          #     rule). The 9 `warns` cells are not rows of the table: contact (2,
                          #     its own warning, #1330; WP-319 ended it and the cells are `honours`
                          #     now) and gridvel:massless (7, stepAdmission).
                          #     The rest survives by design: `honours` cells, default values, A2 (it
                          #     reads files), A4 (stepAdmission), R4's accepted boxes, R5 at the
                          #     command (noSuchBody), R6 (`mpm body`).
                          #   ARGDROP 135/243 = 0.556: 126 of the 140 extra-token cases of A3, the
                          #     joined form of `fix`, the 4 slips, the stray number after twoPhase
                          #     (2), and the two sweeps of every form (a number, an empty text). The
                          #     14 cases that survive are the 7 forms whose own count or keyword
                          #     check refuses the token: particleVelocity, particleAcceleration,
                          #     particleBodyForce (and -clear), particlePressure, gridvel affine,
                          #     debug shape1d. The rest survives by design: what a text may be
                          #     (readText, readAxis), values out of range, particleResponse.
                          # The three classic-Tcl tests of the arguments file run the UNMUTATED
                          # OpenSees.exe and survive; with none they are skipped, and ARGDROP is
                          # 135/240 = 0.562.
                          "ADMSKIP": ["test_ladruno_mpm_admission.py"],
                          "ARGDROP": ["test_ladruno_mpm_arguments.py"],
                          # WP-320 (section 10): both sabotage DruckerPrager's opening law, only
                          # under `mpm opening closed`. GAPFORGET turns the gap into plastic strain
                          # at each commit (the defect of #1339), OPENDILATE lets the cone dilate
                          # while a point is open. Measured 2026-12-23 with `run` / `score`, module
                          # by PYTHONPATH, LADRUNO_TCL_EXE pointing nowhere in both runs (a mutant
                          # build has no OpenSees.exe); mutants built from 54ab50de7 and 639bac5f4
                          # (same SRC), baseline 47 passing, 1 skip (the Tcl deck):
                          #   GAPFORGET  22/47 = 0.468. Survivors: the refusals and the switch
                          #     (12), rows that never open (O3 x2, O4 x2), O6b x2 (it opens a
                          #     little and stays inside its bands), rows that compare the
                          #     binary with itself or run `off` (7).
                          #   OPENDILATE  6/47 = 0.128: the one-point cases x2, O1, O7 and the two
                          #     dilative bounces. It acts only where rhoBar > 0 and a point is open
                          #     with shear; the other bounces and O6a have rhoBar = 0, the restart
                          #     and thread rows compare the binary with itself.
                          # On a machine with one hardware thread the two thread rows skip too
                          # (20/45 = 0.444 for GAPFORGET), so the floors sit just under that.
                          "GAPFORGET": ["test_ladruno_mpm_opening_gates.py"],
                          "OPENDILATE": ["test_ladruno_mpm_opening_gates.py"],
                          # WP-318 (T9): the mode-A tangent and the mass cut-off. MATGEO: `mpm tangent
                          # full` returns the reduced matrix (T1, T2 and T5 red); MATMID: no midpoint
                          # terms (T1 and T2 red); MATFBAR: WP-232j's F-bar terms on the exact modulus
                          # (the F-bar rows of T1 and T2 red); MCUTGLOBAL: nodal masses against the
                          # heaviest particle of the model (T7 red); MCUTLOCAL: against the heaviest one
                          # in reach (T7 (b) and (c) red on bspline2); its pressure cut-off compares with
                          # the heaviest one of the model, as MCUTGLOBAL's does. T5 runs with
                          # LADRUNO_MPM_GATES=1 only, so it is not in must_kill; run by hand, MATGEO turns
                          # it red (242 failed tries, no collapse load) and the other four do not.
                          # Measured 2026-12-23 by hand (#1300) on MSVC mutants of the engine of b3de02cfa,
                          # baseline 100 passing, 6 skipped (the long rows and T4, which needs a base build):
                          #   MATGEO     55/100: T1/T2 50, T14 4, T6. T3 survives: both settings are then
                          #              the same matrix.
                          #   MATMID     50/100: T1/T2 50, and T1 at the finite step only. The collapse
                          #              decks (T5, T6) do not see it.
                          #   MATFBAR    24/100: the 24 F-bar rows of T1/T2.
                          #   MCUTGLOBAL 24/100: T7 20, T16 4.
                          #   MCUTLOCAL  11/100: T7 8 (touch on bspline2, size on both bases), T16 3 (all but
                          #              gimp-600, where the rules give the same nodes).
                          # The other survivors do not run the mutated line: the criterion, the oracle, the
                          # kernel alone (T11), the refusals (T13), the restart (T15), and for each mutant the
                          # rows of the other subject. A run with the long rows and T4 has 106 detectors, so
                          # each floor sits just under its kills over 106 (MATGEO 56, with T5).
                          "MATGEO": ["test_ladruno_mpm_modea_tangent.py"],
                          "MCUTGLOBAL": ["test_ladruno_mpm_modea_tangent.py"],
                          "MATMID": ["test_ladruno_mpm_modea_tangent.py"],
                          "MATFBAR": ["test_ladruno_mpm_modea_tangent.py"],
                          "MCUTLOCAL": ["test_ladruno_mpm_modea_tangent.py"],
                          # WP-319 (N10): OLDNORMAL restores the contact normal and gap before
                          # Amendment 3 of tests/mpm_contact_interface.md (the larger gradient, box
                          # extents, d <= 0; #1330), NOFALLBACK gives no normal to a pair node whose
                          # bodies' hulls touch or overlap. Gate rows: OLDNORMAL turns N1, N2 and N5
                          # red, NOFALLBACK N12. Measured 2026-12-23 on mutants of 28606e7d3 (MSVC),
                          # default half of the file (LADRUNO_MPM_GATES unset), baseline 32 passing:
                          #   OLDNORMAL  19/32 = 0.594. Survivors: the 6 oracle tests; the 2 thread
                          #     checks (the binary against itself); N9 at rest x2 (the older normal is
                          #     right under a block at rest); N6 x3 (momentum and finite answers hold
                          #     for any normal).
                          #   NOFALLBACK  5/32 = 0.156 (N12 x2, and the 3 restart tests, whose
                          #     overlapping blocks get no correction). Survivors: the 6 oracle tests, the
                          #     tallies test, the thread checks, and the 18 decks whose hulls never meet
                          #     (their fallback count is 0 on the normal build).
                          # With LADRUNO_MPM_GATES=1 the older rule passes 10 of N1's 48 cases and N5
                          # "aligned" on gimp (8 of the 10 have a block of half the slab's density), so
                          # must_kill below names the cases of the default half.
                          # Re-measured 2026-12-23 for Amendment 4 on mutants of 77aa3cc3b, and
                          # 2026-12-24 for Amendment 5 on mutants of bec17ecc0: the same 19 and 5 tests
                          # die of 32.
                          "OLDNORMAL": ["test_ladruno_mpm_contact_normal.py"],
                          "NOFALLBACK": ["test_ladruno_mpm_contact_normal.py"],
                          # WP-319 (N17): HELDNOISE restores Amendment 3's rule at the nodes of a
                          # `fix` face (no A4.2, never flag 5). Gate rows: it turns N17 a, b, c and
                          # the quarter pile of f red. Measured 2026-12-23 on the mutant of 805fb9ea9
                          # (MSVC), default half of the file, baseline 34 passing: 16/34 = 0.471. Five
                          # kills are motions (a x2, b, c, the pile) and are named in must_kill; eleven
                          # are the 22nd tally and the friction warning. Survivors: the 8 oracle tests,
                          # the restart warning x6 (the mutant keeps it), and 4 decks that do not depend
                          # on the rule (d at 15 degrees, the ledge, the thick slab, the particle that
                          # leaves the grid). With LADRUNO_MPM_GATES=1 the older rule passes 58 of the
                          # 88 decks of rows a to g and the file scores 41/131 = 0.313, so the floor
                          # is for the default half, and must_kill names cases that die in both.
                          # Re-measured 2026-12-24 for Amendment 5 (graded particles, the count of the
                          # friction warning; the file grew from 34 to 61 default tests, from 131 to 213
                          # in all), mutant of bec17ecc0: 38/61 = 0.623. Eight kills are motions, the
                          # three new ones (i1, i2, j2) in must_kill too; the other thirty are the 22nd
                          # tally and the friction warning. Of the 23 survivors 13 are oracle tests and 6
                          # the restart warning. With LADRUNO_MPM_GATES=1 87/210 = 0.414.
                          "HELDNOISE": ["test_ladruno_mpm_contact_held.py"],
                          # #1639: `mpm baseAcceleration`. BASESIGN: +m a instead of -m a; BASELAMBDA: the
                          # record times the factor of `mpm timeSeries`; BASESTART: the record at the start of
                          # the step, or of the part of a cut step; BASENOFLUID: the pore fluid does not feel
                          # it. Measured 2026-12-28 on MSVC mutants of fee3c1813, module by PYTHONPATH,
                          # LADRUNO_TCL_EXE pointing nowhere, baseline 93 passing, 2 skips (the Tcl deck; route S
                          # on a B-spline basis, which is refused):
                          #   BASESIGN    34/93 = 0.366. Survivors: the messages, refusals and saves (38), and the
                          #     rows that compare the command with itself (A3, A7, A10: 21).
                          #   BASELAMBDA   5/93 = 0.054: A3's ramping factor, one row a driver. Every other deck
                          #     has a factor of 1, or shakes after the ramp.
                          #   BASESTART   28/93 = 0.301: A2, A4, A5, A6 and the series that starts late.
                          #   BASENOFLUID  5/93 = 0.054: every row with a two-phase body whose pressure is
                          #     compared (A2 x3, A8 x2).
                          "BASESIGN": ["test_ladruno_mpm_base_acceleration.py"],
                          "BASELAMBDA": ["test_ladruno_mpm_base_acceleration.py"],
                          "BASESTART": ["test_ladruno_mpm_base_acceleration.py"],
                          "BASENOFLUID": ["test_ladruno_mpm_base_acceleration.py"],
                          # #1669: `mpm tie`. TIEDROP: no node beyond a tied side; TIEPERIOD: node numbers modulo
                          # n + 1; TIECORNER: the F-bar corner at node n is not node 0; TIEONE: one of the two
                          # corners that are one node on a single cell. Measured 2027-01-01 on gcc mutants of
                          # a2d0eaff4, module by PYTHONPATH, baseline 186 passing:
                          #   TIEDROP   103/186 = 0.554. Survivors: one cell (no node is dropped there), messages and packs.
                          #   TIEPERIOD 72/186 = 0.387. A lone block cannot see it: it is shorter than the ring, so
                          #     one node more changes nothing. The block that is seeded across the side and the
                          #     level sites on 4 cells do.
                          #   TIECORNER 32/186 = 0.172: every F-bar row that compares numbers.
                          #   TIEONE    14/186 = 0.075: only the tangent of the particle element and the threaded explicit
                          #     step add over the corners; the matrix-free step (most rows) does not.
                          "TIEDROP": ["test_ladruno_mpm_tie.py", "test_ladruno_mpm_tie_io.py"],
                          "TIEPERIOD": ["test_ladruno_mpm_tie.py", "test_ladruno_mpm_tie_io.py"],
                          "TIECORNER": ["test_ladruno_mpm_tie.py", "test_ladruno_mpm_tie_io.py"],
                          "TIEONE": ["test_ladruno_mpm_tie.py", "test_ladruno_mpm_tie_io.py"]},
        # WP-265: IDENT 14/14 = 1.0 on dist/mut_MPM_IDENT built from d77caf8fd
        # (232l_mpm_two_phase.md, T11), re-measured 14/14 on the WP-265 tree (9487ef843,
        # 2026-11-29); the floor stays under it like the others. Every one of them must die.
        "must_kill": {"IDENT": ["test_ladruno_mpm_twophase_oracle::",
                                "test_ladruno_mpm_twophase_fe_identity::"],
                      "RSTFRESH": ["test_ladruno_mpm_modef_restart::test_g1_python"],
                      "RSTNOTALLY": ["test_ladruno_mpm_modef_restart::test_g1_python"],
                      "RSTNOROWS": ["test_ladruno_mpm_modef_restart::test_g1_python"],
                      "RSTNOMF": ["test_ladruno_mpm_modea_mf_restart::test_gmf_restore_"],
                      "GVSTARTLESS": ["test_ladruno_mpm_hardening::test_h2_startless_gridvel_refused",
                                      "test_ladruno_mpm_hardening::test_h2_explicit_sentinel_start_refused",
                                      "test_ladruno_mpm_hardening::test_h3_"],
                      "RSTSILENT": ["test_ladruno_mpm_hardening::test_h4_restore_without_wipe_warns"],
                      "SEAMNOG0": ["test_ladruno_mpm_seam::test_n7_rigid_translation",
                                   "test_ladruno_mpm_seam::test_n0_coupled_steps_against_the_oracle",
                                   "test_ladruno_mpm_seam::test_n0_seamcheck_with_carried_state",
                                   "test_ladruno_mpm_seam::test_n0_3d_beam_with_carried_state"],
                      "SEAMONESIDE": ["test_ladruno_mpm_seam::test_n0_closed_form_example_a",
                                      "test_ladruno_mpm_seam::test_n0_oracle_cases",
                                      "test_ladruno_mpm_seam::test_n6_support_reactions_carry_the_weight",
                                      "test_ladruno_mpm_seam::test_tied_node_runs_and_balances[True]"],
                      "SEAMBORNREF": ["test_ladruno_mpm_seam::test_n13_born_after_a_stage",
                                      "test_ladruno_mpm_seam::test_n0_row_born_on_a_displaced_node"],
                      "SEAMRAWS": ["test_ladruno_mpm_seam::test_n0_example_b_dropped_node",
                                   "test_ladruno_mpm_seam::test_n0_against_the_oracle[B_linear_dropped]",
                                   "_drop]", "_drop_kauto]"],      # of test_n0_oracle_cases
                      # WP-1435: only patterns whose every test dies; a row with a `honours` cell,
                      # or with a cell that other code refuses, is named by driver or not at all.
                      "ADMSKIP": ["test_ladruno_mpm_admission::test_a1_matrix[UniformExcitation-",
                                  "test_ladruno_mpm_admission::test_a1_matrix[MultipleSupport-",
                                  "test_ladruno_mpm_admission::test_a1_matrix[gridvel:empty-",
                                  "test_ladruno_mpm_admission::test_a1_matrix[solver:openmp-",
                                  "test_ladruno_mpm_admission::test_a1_matrix[wall-mf",
                                  "test_ladruno_mpm_admission::test_a1_matrix[damping-mf",
                                  "test_ladruno_mpm_admission::test_a1_matrix[traction-contact-",
                                  "test_ladruno_mpm_admission::test_a1_a_setting_given_between_steps_is_refused",
                                  "test_ladruno_mpm_admission::test_a1_a_control_given_between_steps_warns_then",
                                  "test_ladruno_mpm_admission::test_a1_every_ignored_control_is_named",
                                  "test_ladruno_mpm_admission::test_a1_a_control_set_once_outlives_a_change_of_driver",
                                  "test_ladruno_mpm_admission::test_a1_a_pressure_setting_with_no_two_phase_body",
                                  "test_ladruno_mpm_admission::test_a1_a_dry_pfix_names_the_run_the_user_has",
                                  "test_ladruno_mpm_admission::test_r5_two_phase_on_a_body_with_no_particle_"],
                      "ARGDROP": ["test_ladruno_mpm_arguments::test_a3_fix_shows_the_joined_form",
                                  "test_ladruno_mpm_arguments::test_a3_the_slips_of_the_review",
                                  "test_ladruno_mpm_arguments::test_a3_an_extra_token_is_refused[fix-",
                                  "test_ladruno_mpm_arguments::test_a3_an_extra_token_is_refused[gravity-",
                                  "test_ladruno_mpm_arguments::test_a3_an_extra_token_is_refused[stress-",
                                  "test_ladruno_mpm_arguments::test_a3_an_extra_token_is_refused[traction-",
                                  "test_ladruno_mpm_arguments::test_a3_an_extra_token_is_refused[analyze-",
                                  "test_ladruno_mpm_arguments::test_a3_an_extra_token_is_refused[twoPhase-",
                                  "test_ladruno_mpm_arguments::test_a3_two_phase_names_a_stray_number",
                                  "test_ladruno_mpm_arguments::test_a3_no_argument_is_read_as_the_bridges_placeholder",
                                  "test_ladruno_mpm_arguments::test_a3_an_empty_text_is_refused_in_every_form"],
                      # WP-320
                      "GAPFORGET": ["test_ladruno_mpm_opening_gates::test_one_point_cases",
                                    "test_ladruno_mpm_opening_gates::test_o1_pressure_comes_back",
                                    "test_ladruno_mpm_opening_gates::test_o6a_effective_pressure_is_the_squeezed_volume",
                                    "test_ladruno_mpm_opening_gates::test_o7_element_tangent",
                                    "test_ladruno_mpm_opening_gates::test_o11_bounce",
                                    "test_ladruno_mpm_opening_gates::test_o13_critical_step_of_an_open_block[closed]"],
                      "OPENDILATE": ["test_ladruno_mpm_opening_gates::test_one_point_cases",
                                     "test_ladruno_mpm_opening_gates::test_o1_pressure_comes_back",
                                     "test_ladruno_mpm_opening_gates::test_o7_element_tangent",
                                     "test_ladruno_mpm_opening_gates::test_o11_bounce[F_rho_bar]",
                                     "test_ladruno_mpm_opening_gates::test_o11_bounce[MF_rho_bar]"],
                      # WP-318 (T9)
                      "MATGEO": ["test_ladruno_mpm_modea_tangent::test_t1_t2_",
                                 "test_ladruno_mpm_modea_tangent::test_t6_vertical_cut"],
                      "MATMID": ["test_ladruno_mpm_modea_tangent::test_t1_t2_"],
                      "MATFBAR": ["test_ladruno_mpm_modea_tangent::test_t1_t2_particle_matrix[2D-gimp-fbar-",
                                  "test_ladruno_mpm_modea_tangent::test_t1_t2_particle_matrix[2D-bspline2-fbar-",
                                  "test_ladruno_mpm_modea_tangent::test_t1_t2_particle_matrix[3D-gimp-fbar-",
                                  "test_ladruno_mpm_modea_tangent::test_t1_t2_particle_matrix[3D-bspline2-fbar-"],
                      "MCUTGLOBAL": ["test_ladruno_mpm_modea_tangent::test_t7_cutoff[",
                                     "test_ladruno_mpm_modea_tangent::test_t16_two_phase_nodes["],
                      "MCUTLOCAL": ["test_ladruno_mpm_modea_tangent::test_t7_cutoff[touch-4400-bspline2-",
                                    "test_ladruno_mpm_modea_tangent::test_t7_cutoff[touch-300-bspline2-",
                                    "test_ladruno_mpm_modea_tangent::test_t7_cutoff[size-1000-",
                                    "test_ladruno_mpm_modea_tangent::test_t16_two_phase_nodes[bspline2-",
                                    "test_ladruno_mpm_modea_tangent::test_t16_two_phase_nodes[gimp-8000.0]"],
                      # WP-319
                      "NORMALFLIP": ["test_ladruno_mpm_contact_c0::test_c0_"],
                      "OLDNORMAL": ["test_ladruno_mpm_contact_normal::test_n1_flat_matrix[0.5-1.0-0.3-gimp]",
                                    "test_ladruno_mpm_contact_normal::test_n1_flat_matrix[0.0-2.0-0.3-gimp]",
                                    "test_ladruno_mpm_contact_normal::test_n1_flat_matrix[0.75-2.0-0.3-bspline2]",
                                    "test_ladruno_mpm_contact_normal::test_n2_",
                                    "test_ladruno_mpm_contact_normal::test_n5_3d_tilted_short"],
                      "NOFALLBACK": ["test_ladruno_mpm_contact_normal::test_n12_"],
                      "HELDNOISE": ["test_ladruno_mpm_contact_held::test_n17a_half_sheet_on_its_symmetry_plane[gimp-1]",
                                    "test_ladruno_mpm_contact_held::test_n17a_half_sheet_on_its_symmetry_plane[bspline2-2]",
                                    "test_ladruno_mpm_contact_held::test_n17b_",
                                    "test_ladruno_mpm_contact_held::test_n17c_thin_slab_on_a_roller_base[gimp-1-0.0]",
                                    "test_ladruno_mpm_contact_held::test_n17f_quarter_pile[",
                                    "test_ladruno_mpm_contact_held::test_n17i_graded_half_sheet[i1-gimp]",
                                    "test_ladruno_mpm_contact_held::test_n17i_graded_half_sheet[i2-bspline2]",
                                    "test_ladruno_mpm_contact_held::test_n17j_graded_quarter_pile[j2-gimp]"],
                      # #1639
                      "BASESIGN": ["test_ladruno_mpm_base_acceleration::test_a1_",
                                   "test_ladruno_mpm_base_acceleration::test_a2_",
                                   "test_ladruno_mpm_base_acceleration::test_a5_",
                                   "test_ladruno_mpm_base_acceleration::test_a9_"],
                      "BASELAMBDA": ["test_ladruno_mpm_base_acceleration::test_a3_the_load_factor_"],
                      "BASESTART": ["test_ladruno_mpm_base_acceleration::test_a2_",
                                    "test_ladruno_mpm_base_acceleration::test_a4_",
                                    "test_ladruno_mpm_base_acceleration::test_a5_"],
                      "BASENOFLUID": ["test_ladruno_mpm_base_acceleration::test_a2_two_phase_",
                                      "test_ladruno_mpm_base_acceleration::test_a8_"],
                      # #1669
                      "TIEDROP": ["test_ladruno_mpm_tie::test_t1_", "test_ladruno_mpm_tie::test_t3_",
                                  "test_ladruno_mpm_tie::test_t8_", "test_ladruno_mpm_tie::test_t9_",
                                  "test_ladruno_mpm_tie_io::test_t4_", "test_ladruno_mpm_tie_io::test_t10_a_sled_"],
                      "TIEPERIOD": ["test_ladruno_mpm_tie::test_t1_", "test_ladruno_mpm_tie::test_t3_",
                                    "test_ladruno_mpm_tie::test_t8_", "test_ladruno_mpm_tie::test_t9_",
                                    "test_ladruno_mpm_tie_io::test_t4_a_block_that_lies_across_the_side",
                                    "test_ladruno_mpm_tie_io::test_t10_a_sled_"],
                      "TIECORNER": ["test_ladruno_mpm_tie::test_t2_the_numbers_of_the_reference_program[A-gimp-fbar]",
                                    "test_ladruno_mpm_tie::test_t3_the_particles_of_one_row_are_alike[A-gimp-fbar]",
                                    "test_ladruno_mpm_tie_io::test_t4_three_dimensions",
                                    "test_ladruno_mpm_tie_io::test_t10_a_sled_"],
                      "TIEONE": ["test_ladruno_mpm_tie::test_the_tangent_of_the_element_on_one_cell",
                                 "test_ladruno_mpm_tie::test_the_explicit_step[gimp-fbar]",
                                 "test_ladruno_mpm_tie_io::test_t11_threads_give_the_same_bits[explicit]",
                                 "test_ladruno_mpm_tie_io::test_t11_threads_on_a_column_in_three_dimensions[explicit]"]},
        "min_score": {"ZERO": 0.46, "SCALE": 0.38, "IDENT": 0.90,
                      "NOAPPROACH": 0.38, "NORMALFLIP": 0.52, "NOFRICTION": 0.48,
                      "RSTFRESH": 0.46, "RSTNOTALLY": 0.23, "RSTNOROWS": 0.29,   # whole file, see paths_by_mode
                      "RSTNOMF": 0.72,   # WP-303: measured, see paths_by_mode
                      "GVSTARTLESS": 0.54, "RSTSILENT": 0.09,   # WP-306: measured, see paths_by_mode
                      "SEAMNOG0": 0.19, "SEAMONESIDE": 0.50,    # WP-232n: measured, see paths_by_mode
                      "SEAMRAWS": 0.14, "SEAMBORNREF": 0.02,
                      "ADMSKIP": 0.37, "ARGDROP": 0.54,        # WP-1435: measured, see paths_by_mode
                      "GAPFORGET": 0.44, "OPENDILATE": 0.12,    # WP-320: measured, see paths_by_mode
                      # WP-318: measured, see paths_by_mode
                      "MATGEO": 0.52, "MCUTGLOBAL": 0.22, "MATMID": 0.47, "MATFBAR": 0.22, "MCUTLOCAL": 0.10,
                      "OLDNORMAL": 0.59, "NOFALLBACK": 0.15,   # WP-319: measured, see paths_by_mode
                      "HELDNOISE": 0.62,   # WP-319 (N17): measured, see paths_by_mode
                      # #1639: measured, see paths_by_mode
                      "BASESIGN": 0.36, "BASELAMBDA": 0.05, "BASESTART": 0.29, "BASENOFLUID": 0.05,
                      # #1669: measured, see paths_by_mode
                      "TIEDROP": 0.54, "TIEPERIOD": 0.37, "TIECORNER": 0.16, "TIEONE": 0.07},
    },
    # WP-237f: the limit-analysis engine (SRC/analysis/limit). It writes a program and solves nothing, so a mutant is a
    # wrong matrix and every kill is a test that puts a known field through the exported rows (test_limit_engine.py). Five
    # more modes switch off one rule of the problem file each, and the malformed file for that rule kills them
    # (test_limit_engine_command.py, which the other four cannot change). A mode touches one operator or one rule, so the
    # scores are small and the gate is must_kill.
    # Floors just under the measured scores: NOTRACTION 3, NOGRAVITY 11, RESULTANTFLIP 4 and WEAKCONE 24 of 54 (run
    # 53115641043); LAXSTORAGE 1, ZEROTEXT 6, SHAREDNODE 3, ONEVERTEX 1 and IDLELOAD 3 of 332. New refusal tests lower
    # the last five, so these floors leave room.
    "LIMIT": {
        "paths": ["test_limit_engine.py"],
        "paths_by_mode": {mode: ["test_limit_engine_command.py"]
                          for mode in ("LAXSTORAGE", "ZEROTEXT", "SHAREDNODE", "ONEVERTEX", "IDLELOAD")},
        "must_kill": {
            "NOTRACTION": ["test_limit_engine::test_lower_rows_are_the_balance_of_a_stress_field"],
            "NOGRAVITY": ["test_limit_engine::test_lower_rows_are_the_balance_of_a_stress_field",
                          "test_limit_engine::test_upper_rows_are_the_rates_of_a_velocity_field",
                          "test_limit_engine::test_a_stored_result_solves_the_exported_program[vm_dead_gravity_shear_layer"],
            "RESULTANTFLIP": ["test_limit_engine::test_lower_rows_are_the_balance_of_a_stress_field",
                              "test_limit_engine::test_a_stored_result_solves_the_exported_program[vm_plate_shear.m0.q.lower"],
            "WEAKCONE": ["test_limit_engine::test_the_lower_cone_is_the_yield_surface",
                         "test_limit_engine::test_upper_rows_are_the_rates_of_a_velocity_field"],
            "LAXSTORAGE": ["test_a_malformed_file_is_refused_by_its_code[odd_gzip]"],
            "ZEROTEXT": ["test_a_malformed_file_is_refused_by_its_code[odd_zero_in_name]",
                         "test_a_malformed_file_is_refused_by_its_code[odd_zero_in_query_id]",
                         "test_a_malformed_file_is_refused_by_its_code[odd_zero_in_kind]"],
            "SHAREDNODE": ["test_a_malformed_file_is_refused_by_its_code[odd_t_junction]",
                           "test_a_malformed_file_is_refused_by_its_code[odd_shared_mid_node]"],
            "ONEVERTEX": ["test_a_malformed_file_is_refused_by_its_code[odd_roller_last_vertex]"],
            "IDLELOAD": ["test_a_malformed_file_is_refused_by_its_code[odd_load_in_unused_region]"],
        },
        "min_score": {"NOTRACTION": 0.05, "NOGRAVITY": 0.18, "RESULTANTFLIP": 0.06, "WEAKCONE": 0.40,
                      "LAXSTORAGE": 0.002, "ZEROTEXT": 0.015, "SHAREDNODE": 0.006, "ONEVERTEX": 0.002, "IDLELOAD": 0.006},
    },
    # --- WP-3 lanes: gates NOT yet inserted in these families' elements. -----
    # Registering the paths here is deliberate (it documents the intended
    # evidence suite), but running a gate before the call sites exist would
    # score 0.0 and mean nothing. mutation_gate refuses to run a family whose
    # elements report no mutation, so the mistake is loud rather than silent.
    "UP": {"paths": ["test_ladruno_up*.py"], "min_score": {"ZERO": 0.50, "SCALE": 0.30, "IDENT": 0.0}},
    "CONTACT": {"paths": ["test_adr39_contact*.py", "test_ladruno_tie*.py"], "min_score": {"ZERO": 0.50, "SCALE": 0.30, "IDENT": 0.0}},
    "EXPLICIT": {"paths": ["test_*explicit*.py"], "min_score": {"ZERO": 0.50, "SCALE": 0.30, "IDENT": 0.0}},
    "SANISAND": {"paths": ["test_*manzari*.py", "test_*sanisand*.py"], "min_score": {"ZERO": 0.50, "SCALE": 0.30, "IDENT": 0.0}},
}

# Families whose C++ call sites are live. WP-3 moves the rest across as it
# inserts their gates; `run` refuses an ungated family so a 0.0 score can never
# be mistaken for "this suite is worthless".
GATED_FAMILIES = {"CONTINUUM", "SHELLMOD", "CPML", "MPM", "LIMIT"}

PROBE = (
    "import json,os,sys\n"
    "try:\n"
    "    import opensees as ops\n"
    "except ImportError:\n"
    "    import openseespy.opensees as ops\n"
    "out={}\n"
    "try:\n"
    "    out['mutation']=ops.ladrunoMutation()\n"
    "except AttributeError:\n"
    "    out['mutation']='<verb-missing>'\n"
    "try:\n"
    "    out['build']=ops.ladrunoBuild()\n"
    "except Exception:\n"
    "    out['build']='<unknown>'\n"
    "out['file']=os.path.abspath(ops.__file__) if getattr(ops,'__file__',None) else ''\n"
    "print('LADRUNO_PROBE '+json.dumps(out))\n"
)


def probe_binary(python: str, cwd: Path) -> dict:
    """Ask the binary what it is. Never trust a result set without this.

    Runs in `cwd` -- the directory the extension module lives in. CI copies
    opensees.so into tests/ and the suite is run from there (`cd tests` is the
    Zone-A idiom), so probing from the repo root would raise ModuleNotFoundError
    even on a perfectly good build. Measured the hard way: run 33365505674.
    """
    res = subprocess.run([python, "-c", PROBE], capture_output=True, text=True, cwd=str(cwd))
    for line in res.stdout.splitlines():
        if line.startswith("LADRUNO_PROBE "):
            return json.loads(line[len("LADRUNO_PROBE "):])
    raise SystemExit(
        "FATAL: could not probe the OpenSees module.\n"
        f"stdout:\n{res.stdout}\nstderr:\n{res.stderr}"
    )


def resolve_paths(family: str, mode: str | None = None) -> list[str]:
    """Test files as names RELATIVE to tests/ (pytest is run from there). A family may carry
    "paths_by_mode": {MODE: [...]}, which replaces "paths" for that mode (WP-232l ruling)."""
    spec = FAMILIES[family]
    pats = spec.get("paths_by_mode", {}).get(mode or "", spec["paths"])
    found: list[str] = []
    for pat in pats:
        found.extend(sorted(p.name for p in TESTS.glob(pat)))
    if not found:
        raise SystemExit(f"FATAL: family {family} selected no test files ({pats}).")
    return found


def cmd_run(args: argparse.Namespace) -> int:
    family = args.family.upper()
    if family not in FAMILIES:
        raise SystemExit(f"FATAL: unknown family {family}; known: {', '.join(FAMILIES)}")

    if family not in GATED_FAMILIES and args.expect:
        raise SystemExit(
            f"FATAL: family {family} has no LADRUNO_MUTATE_* call sites yet, so a\n"
            "mutation build cannot change its results and the score would be a\n"
            "meaningless 0.0. Insert the gates in that family's Element API\n"
            "accessors first (see SRC/Ladruno_mutation.h), then add it to\n"
            "GATED_FAMILIES."
        )

    python = args.python or sys.executable
    module_dir = Path(args.module_dir) if args.module_dir else TESTS
    info = probe_binary(python, module_dir)
    actual = info["mutation"]

    if actual == "<verb-missing>":
        raise SystemExit(
            "FATAL: this binary has no `ladrunoMutation` verb, so it predates the\n"
            "ADR-87 D2 gates and CANNOT be scored -- a green result here would be\n"
            "meaningless. Rebuild from a tree that contains SRC/Ladruno_mutation.h."
        )

    expected = args.expect or "none"
    if actual != expected:
        raise SystemExit(
            f"FATAL: binary identity mismatch. Expected mutation '{expected}', binary reports '{actual}'.\n"
            "Refusing to run: this is exactly the silent-stale-binary case that would\n"
            "make the gate report the OPPOSITE of the truth. Check that the build\n"
            "actually succeeded and that the interpreter is loading it (see the\n"
            "installed-.pth hijack note in Ladruno_internal/BUILD_GOTCHAS.md)."
        )

    # the mode: from --expect FAMILY=MODE (the mutant run) or --mode (its baseline run)
    mode = args.mode.upper() if args.mode else None
    if args.expect and "=" in args.expect:
        mode = args.expect.split("=", 1)[1].upper()
    paths = resolve_paths(family, mode)
    with tempfile.TemporaryDirectory() as td:
        xml_path = Path(td) / "results.xml"
        cmd = [python, "-m", "pytest", "-p", "no:randomly", "--tb=no", "-q",
               f"--junit-xml={xml_path}", *paths]
        if args.marker:
            cmd.extend(["-m", args.marker])
        print("running:", " ".join(cmd[:6]), f"... ({len(paths)} files)", flush=True)
        # WP-237f: tests/_engine.py prefers dist/bin to PYTHONPATH and tests/, so it is told which binary was probed
        env, probed = dict(os.environ), Path(info.get("file", ""))
        if probed.name in ("opensees.pyd", "opensees.so"):
            env["LADRUNO_DIST_BIN"] = str(probed.parent)
        subprocess.run(cmd, cwd=str(module_dir), env=env)   # exit code ignored: red is expected under mutation

        if not xml_path.exists():
            raise SystemExit("FATAL: pytest produced no JUnit XML -- the run did not start.")
        results = parse_junit(xml_path)
    if not results:
        raise SystemExit(f"FATAL: pytest found no test in {module_dir}; a score of nothing means nothing.")

    payload = {
        "family": family,
        "mutation": actual,
        "build": info.get("build", "<unknown>"),
        "n_tests": len(results),
        "results": results,
    }
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out).write_text(json.dumps(payload, indent=2), encoding="utf-8")
    n_pass = sum(1 for v in results.values() if v == "passed")
    print(f"{family}: {n_pass}/{len(results)} passed  (mutation={actual})  -> {args.out}")
    return 0


def parse_junit(path: Path) -> dict:
    """testcase -> passed | failed | skipped."""
    root = ET.parse(path).getroot()
    out: dict[str, str] = {}
    for tc in root.iter("testcase"):
        name = f"{tc.get('classname', '')}::{tc.get('name', '')}"
        status = "passed"
        for child in tc:
            tag = child.tag.lower()
            if tag in ("failure", "error"):
                status = "failed"
                break
            if tag == "skipped":
                status = "skipped"
                break
        out[name] = status
    return out


def cmd_score(args: argparse.Namespace) -> int:
    base = json.loads(Path(args.baseline).read_text(encoding="utf-8"))
    mut = json.loads(Path(args.mutant).read_text(encoding="utf-8"))

    if base["mutation"] != "none":
        raise SystemExit(f"FATAL: baseline was itself a mutant build ({base['mutation']}).")
    if mut["mutation"] == "none":
        raise SystemExit(
            "FATAL: the 'mutant' run reports mutation='none' -- nothing was sabotaged,\n"
            "so a green suite proves nothing. The mutation build did not take effect."
        )
    if base["family"] != mut["family"]:
        raise SystemExit(f"FATAL: family mismatch ({base['family']} vs {mut['family']}).")

    mode = mut["mutation"].split("=")[-1]

    # Only tests that PASSED in the baseline can detect anything. A test already
    # failing (or skipped for a missing optional dep) carries no information, so
    # including it would silently deflate or inflate the score.
    detectors = [t for t, st in base["results"].items() if st == "passed"]
    if not detectors:
        raise SystemExit("FATAL: no baseline-passing tests -- nothing could detect a mutation.")

    killed, survived, vanished = [], [], []
    for t in detectors:
        st = mut["results"].get(t)
        if st is None:
            vanished.append(t)          # collection differed between runs
        elif st == "failed":
            killed.append(t)
        else:
            survived.append(t)

    # Tests the mutant run collected that the baseline did not: they can never count
    # (only baseline-passing tests are detectors), so a suite that differs between the
    # two runs silently loses them. Say so instead of scoring quietly.
    mutant_only = sorted(set(mut["results"]) - set(base["results"]))

    # WP-265 MUST_KILL: a family may name tests (substrings of the test id) that the
    # mutation must kill, every one. For IDENT they are the K-vs-FD gates -- the only
    # tests that see a subtly wrong tangent -- so the floor cannot be met by indirect
    # kills alone. A must-kill pattern that matches no baseline-passing test is itself
    # a failure: the gate file was renamed, skipped or broken.
    must = FAMILIES.get(mut["family"], {}).get("must_kill", {}).get(mode, [])
    must_survivors, must_unmatched = [], []
    for pat in must:
        hits = [t for t in detectors if pat in t]
        if not hits:
            must_unmatched.append(pat)
        must_survivors.extend(t for t in hits if t not in killed)

    score = len(killed) / len(detectors)
    floor = args.min_score
    if floor is None:
        floor = FAMILIES.get(mut["family"], {}).get("min_score", {}).get(mode, 0.0)

    print(f"\nADR-87 D2 mutation gate - {mut['family']} / {mode}")
    print(f"  baseline passing tests : {len(detectors)}")
    print(f"  killed by the mutation : {len(killed)}")
    print(f"  SURVIVED (do not test the physics): {len(survived)}")
    if vanished:
        print(f"  not collected in mutant run: {len(vanished)}")
    if mutant_only:
        print(f"  WARNING: {len(mutant_only)} test(s) ran in the mutant but not in the baseline "
              f"and cannot count (re-run the baseline with the same suite / --mode):")
        for t in mutant_only[: args.list_limit]:
            print(f"    {t}")
    print(f"  mutation score : {score:.3f}   (floor {floor:.3f})")
    if must:
        print(f"  must-kill      : {len(must)} pattern(s), {len(must_survivors)} survivor(s), "
              f"{len(must_unmatched)} unmatched")

    if survived:
        print("\n  survivors - each is a test that passes with the physics deleted:")
        for t in sorted(survived)[: args.list_limit]:
            print(f"    {t}")
        if len(survived) > args.list_limit:
            print(f"    ... and {len(survived) - args.list_limit} more "
                  f"(raise --list-limit to see them)")

    if args.out:
        Path(args.out).parent.mkdir(parents=True, exist_ok=True)
        Path(args.out).write_text(json.dumps({
            "family": mut["family"], "mode": mode, "score": score, "floor": floor,
            "n_detectors": len(detectors), "killed": sorted(killed),
            "survived": sorted(survived), "not_collected": sorted(vanished),
            "mutant_only": mutant_only, "must_kill": must,
            "must_kill_survivors": sorted(must_survivors), "must_kill_unmatched": must_unmatched,
        }, indent=2), encoding="utf-8")

    if must_survivors or must_unmatched:
        print("\nGATE FAILED: must-kill tests did not die under the mutation.")
        for t in sorted(must_survivors):
            print(f"    survived: {t}")
        for p in must_unmatched:
            print(f"    no baseline-passing test matches: {p}")
        return 1
    if score < floor:
        print(f"\nGATE FAILED: score {score:.3f} < floor {floor:.3f}.")
        print("The suite does not adequately detect deleted physics. Fix the TESTS,")
        print("not the floor -- lowering the floor to pass is the failure mode this")
        print("gate exists to prevent.")
        return 1
    print("\nGATE PASSED.")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description="ADR-87 D2 mutation gate driver")
    sub = ap.add_subparsers(dest="cmd", required=True)

    r = sub.add_parser("run", help="run a family's suite and record per-test results")
    r.add_argument("--family", required=True)
    r.add_argument("--expect", help="mutation string the binary must report (default 'none')")
    r.add_argument("--out", required=True)
    r.add_argument("--python", help="interpreter to use (default: this one)")
    r.add_argument("--marker", help="extra pytest -m expression, e.g. zone_a")
    r.add_argument("--mode", help="the mutation mode whose suite to run (a baseline run for a family "
                                  "with paths_by_mode; a mutant run takes it from --expect)")
    r.add_argument("--module-dir",
                   help="directory holding the built opensees module and the test files "
                        "(default: tests/). Both the probe and pytest run here.")
    r.set_defaults(func=cmd_run)

    s = sub.add_parser("score", help="compare a baseline and a mutant run")
    s.add_argument("--baseline", required=True)
    s.add_argument("--mutant", required=True)
    s.add_argument("--min-score", type=float, default=None)
    s.add_argument("--out")
    s.add_argument("--list-limit", type=int, default=25)
    s.set_defaults(func=cmd_score)

    args = ap.parse_args()
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
