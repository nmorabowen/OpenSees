---
wp: WP-1511
title: "Linux build script: build, test and install all five targets in a container"
date: 2026-12-25
status: "shipped"
pr: "#1511"
section: "table"
---
| **WP-1511 — Linux build script** — `build.sh` is the Linux counterpart of `build.bat`: the five targets go to `dist/`, `test` runs Zone-A, `test-mpi` the tests that launch ranks, `install` puts the build in a venv. The toolchain is a container image that matches the Linux CI (Ubuntu 24.04, GCC 13), with MKL 2024.2.2, Intel MPI 2021.13 and MUMPS 5.5.1. `LADRUNO_FLAVOR` = `mkl` (default), `threaded` or `free`. For workstations, not the cluster. | build tooling | none | `Ladruno_scripts/build.sh`, `Ladruno_scripts/linux/Containerfile`, `BUILDING.md` | shipped | [#1511](https://github.com/nmorabowen/OpenSees/pull/1511) |
