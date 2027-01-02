#!/usr/bin/env bash
# run_zone_a_part.sh <part> <parts> <report.json>: one part of `pytest -m zone_a` on build/Release (WP-1806).
# From the root of the repository, after the action zone-a-build. ci/zone_a_parts.py shares the files out.
set -euo pipefail
ROOT=$PWD
# WP concrete3d-damage-drive CI fix: LadrunoConcrete3D's flow-potential fuzz (test_flow_potential_gate,
# tests/test_ladrunoConcrete3D_material.py) and the g++ self-check's own fuzzes
# (tests/_testbed/concrete3d_kernel_check.cpp, run by test_cpp_kernel_matches_oracle_dump) share this knob. Unset it is
# the FULL trial count (1500 / 180000 / 90000 / 120000), ~3 min combined on a fast box. 200 keeps a real smoke of the
# SAME fuzz (fixed RNG seeds, so a reproducible subsample, not a weaker gate) on every push; the nightly job runs it
# with --runslow and this unset.
export LADRUNO_FUZZ_TRIALS=200
# #1653: the classic Tcl tests look in dist/bin, which this job does not make; without this they all skip.
export LADRUNO_TCL_EXE="$ROOT/build/Release/OpenSees"
test -x "$LADRUNO_TCL_EXE"
# TCL_LIBRARY (WORKFLOW_GOTCHAS section 7): any Zone-A test that shells out to `build/Release/OpenSees` dies before a
# single OpenSees command is registered without the conan Tcl runtime. Added for ADR-86 PR-1's classic-Tcl subprocess
# smoke. That test finds TCL_LIBRARY itself as a fallback; exporting it here keeps the search off the hot path.
TCL_LIBRARY="$(dirname "$(find ~/.conan2 -name init.tcl -path '*/tcl8.6/*' | head -1)")"
export TCL_LIBRARY
cp build/Release/opensees.so tests/
cd tests
# WP-1342: a test that runs 900 s has stalled: print every thread's stack and exit (pytest's own faulthandler plugin; a
# watchdog thread, so it also ends a native wait that no Python signal interrupts). The slowest passing test in 40 runs
# took 244 s, and the kill tests' own bounds go up to 600 s, so those fail first, by name.
PYTHONPATH="$ROOT/ci${PYTHONPATH:+:$PYTHONPATH}" pytest -v -m "zone_a" -p zone_a_parts --part "$1/$2" --part-report "$3" \
  -o faulthandler_timeout=900 -o faulthandler_exit_on_timeout=true
