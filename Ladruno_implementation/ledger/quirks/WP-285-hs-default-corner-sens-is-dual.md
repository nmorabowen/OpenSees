---
wp: WP-285
title: "LadrunoHS without -cornerSens runs the DUAL corner sensitivity since WP-285 (G15); the HSParams struct default stays fd, so a byte-id harness or an old-path pin must name fd"
date: 2026-12-10
status: "open (rule)"
---
### A `LadrunoHS` deck without `-cornerSens` changed its corner-regime tangent in WP-285: the parser default is dual
- **Bites:** every `LadrunoHS` / `LadrunoHSSmall` deck built by the parser (Tcl or OpenSeesPy
  `nDMaterial`) without `-cornerSens`. From WP-285 (G15) on it uses the `Dual<6>` IFT corner
  sensitivity of WP-268 at the shear+cap / failure+cap points (regimes 4/5); before, the central
  difference. The stress update is the same bits either way (`test_corner_sens_dual_leaves_stress_bit_identical`),
  so a deck whose displacements are all prescribed commits the same state; the `tangent` response,
  the Newton path, iteration counts and every free-DOF answer at corner points move (converged
  answers at solver tolerance). `tangentMode` reads 1 for a default deck (was 0). DDM sensitivity
  runs on a default deck now use the consistent dual corner tangent; the WP-274 refusal of the
  robust switch under DDM is unchanged. A pin taken before WP-285 on such a deck is a pin of the
  fd tangent.
- **Where the default lives (the WP-278 SANISAND precedent):** in `parseLadrunoHSCommon` only
  (`p.corner_sens = CORNER_SENS_DUAL` right after `HSParams p;`). The `HSParams` struct default
  stays `CORNER_SENS_FD` (0). So:
  - the object broker's `new LadrunoHS()` + `recvSelf` and `getCopy` take the STORED value; a
    database or an OpenSeesSP partition written before WP-285 (value 0) restores as fd, the
    behaviour it was saved with (`test_corner_sens_survives_database_roundtrip` names both values);
  - the C++ harnesses (`ladruno_hs_kernel_check.cpp`, `ladruno_hs_dual_check.cpp`,
    `ladruno_hs_bitid_dump.cpp`) build `HSParams` directly and stay fd: the WP-268 bit-identity
    lane does not move;
  - the wire is unchanged (`corner_sens` has been on it since WP-268, 77 doubles).
- **Rule for tests:** a deck that MEANS fd names `-cornerSens fd`: a byte-id harness of the old
  path, the "robust" leg of a runtime-switch test, a "default vs dual" comparison (it would
  compare dual with itself and pass vacuously). WP-285 named fd in `tests/test_wp274_runtime_tangent_switch.py`
  (`_HS`, the robust build), `tests/test_wp281_hs_stage_forwarding.py::test_tangent_switch_reaches_hs`,
  `tests/test_wp282_hs_initial_state_analysis.py` (the wrapper switch leg),
  `tests/test_ladrunoHS_tangent_gate.py` (`hs_corner`, the stress bit-identity leg, the condensed
  comparison run) and `tests/ladruno_hs_condensed_paths.py` (`paths(ops, extra=...)`, comparison
  only: its `--write` recipe runs on the pre-WP-268 engine, which has no `-cornerSens`). The last
  `-cornerSens` on a command line wins, so `_HS + ("-cornerSens", "dual")` still builds dual.
- **Evidence for the flip** (criterion fixed before the runs: on T5 B and C, no dual stop where fd
  completes, iterations and cut-backs <= 1.05 x fd, loads within 0.5 %): equal on both, no gain
  measured. One declared default-path regression: the condensed PlateFiber implicit leg at
  amplitude 4e-3 refuses at step 13 under dual against 18 in the fd pin (and 20 under fd on the
  same build); at 1.5e-3 dual no longer refuses (fd: 19, pin 11). Numbers and the T5 runs: quirk
  `WP-268-hs-corner-fd-sens-straddles-cap-kink`, `#### Follow-up (WP-285)`.
- **Generalises to:** every default flip of a tangent option: put the default in the parser, keep
  the struct / wire default, and grep the tests for decks that rely on the old default as the
  "robust" or "pinned" leg, including the ones that would pass vacuously.
