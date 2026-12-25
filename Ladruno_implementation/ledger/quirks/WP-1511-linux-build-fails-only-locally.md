---
wp: WP-1511
title: "A Linux build or test that fails on a workstation and not in CI is often the environment, not the engine"
date: 2026-12-25
---
### Linux: tests fail or hang locally while Zone-A is green

- **Bites:** a local Linux build. Each of these looked like an engine failure and was not:
  - **LAPACK.** With MKL installed, `find_package(LAPACK)` picks it even for the build meant to be MKL-free, so the
    binary no longer matches Zone-A, which links the bundled `OTHER/LAPACK`.
  - **numpy.** 2.5 on an AVX-512 CPU moves six oracle tests that hold numpy to 1e-15 and never touch OpenSees.
  - **Waiting threads.** An 8-thread test beside a busy suite spins instead of sleeping: 19 s alone, over 900 s in the suite.
  - **libpython.** A module linked to it does not load properly in interpreters that carry it inside (uv, conda): the
    library is missing, or it is a second Python.
  - **Once-per-process warnings.** A test that expects one fails if an earlier file in the same process already used it up.
- **Fix:** build and test with `Ladruno_scripts/build.sh`. It disables the LAPACK search, pins numpy and sets
  `OMP_WAIT_POLICY=passive`; the CMake files link `Python3::Module` on Linux. Run a test of a once-per-process warning in
  its own process, as `tests/test_manzari_safety_pack.py` does.
