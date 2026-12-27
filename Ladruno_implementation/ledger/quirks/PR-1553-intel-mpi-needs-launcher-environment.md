---
wp: PR-1553
title: "The bundled Intel MPI finds libfabric only through its launcher's environment"
date: 2026-12-25
---
### The bundled Intel MPI finds libfabric only through its launcher's environment

- **Bites:** a program that calls `MPI_Init` without `ladruno-mpiexec` dies there. The default fabric is `shm:ofi`, and
  only the launcher sets `FI_PROVIDER_PATH` and `LD_LIBRARY_PATH`.
- **Fix:** one rank needs only shared memory, so `I_MPI_FABRICS=shm` is enough. `MPI_MachineBroker` sets it when no
  launcher started the process (#1550).
