---
wp: WP-232m
title: "An OpenSeesPy module built on esmeralda's login node fails to import in an sbatch job: the compute nodes lack libpython3.10, libgfortran and the apt MKL"
pr: "#1220"
date: 2026-12-04
---
### An OpenSeesPy module built on esmeralda's login node fails to import in an sbatch job: the compute nodes lack libpython3.10, libgfortran and the apt MKL
- **Bites:** WP-232m's C5 runs (2026-12-04). The `OpenSeesPy.so` built and imported on the login node failed to import on `node9` under `sbatch`: that node has no shared `libpython3.10`, no `libgfortran` and no apt MKL (`/lib/x86_64-linux-gnu/libmkl_*`). The login node has all three, so nothing shows until a job lands on a compute node. The binary runs (`opensees.sh`, MPI jobs) never met it: they link against libraries the nodes have.
- **Rule:** never assume a compute node has the login node's userland. A Python job on esmeralda ships its module's dependencies.
- **Workaround/status:** copy the module's `ldd` dependencies, except libc, libm, libpthread, libdl, librt and ld-linux, plus every `/lib/x86_64-linux-gnu/libmkl_*.so`, into a directory the nodes mount. In the job, set `LD_LIBRARY_PATH` to it and `LD_PRELOAD` its `libmkl_core`, `libmkl_sequential` and `libmkl_gf_lp64`. The recipe is `Ladruno_internal/02_esmeralda_linux_build_guide.md` §10. The C5 tests also need `--runslow` and `LADRUNO_C5_A16=1`. No quirk-lint rule: no tracked `*.sbatch` runs Python (the ones under `Ladruno_files/testbed/perf/` run the binaries), so a pattern would have nothing to check. *2026-12-04.*
