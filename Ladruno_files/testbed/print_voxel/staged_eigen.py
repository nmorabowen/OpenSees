"""WP-296 / ADR-296 C3: staged eigen recipe -- first modes of a partial print.

One model holds the whole part; each stage switches on the elements printed so
far with `ladrunoActivate` and asks for the first modes. The equation numbering
never changes, so PARDISO does its symbolic factorisation once for all stages.

Input: an .npz with
    nodes  (N, 3) float   node coordinates, mm, z up, bed at z = 0
    conn   (M, 8) int     hex connectivity, 0-based rows into `nodes`
(the shape apeGmsh's voxel producer emits; `--demo` builds a voxel tower with a
ledge instead). Nodes on z = 0 are fixed (the bed).

Units: N, mm, t, s (E in MPa, rho in t/mm^3) -> eigenvalues in (rad/s)^2.

Usage:
    python staged_eigen.py model.npz --dz 5 --modes 3 [--form eas] [--json out.json]
    python staged_eigen.py --demo
Prints, per stage: height, active elements, f1..fn (Hz), solve time; the
profiler's PARDISO symbolic-phase count over the whole run (expect 1).

Excitation check: --excite f1,f2,...  flags any mode within +-10 % of a given
frequency (e.g. the nozzle's layer-change / wipe / infill-line repetition).
"""
import argparse
import json
import os
import sys
import tempfile
import time

import numpy as np

os.environ.setdefault("LADRUNO_OPENSEES_QUIET", "1")
import opensees as ops  # noqa: E402

E, NU, RHO = 3500.0, 0.35, 1.24e-9   # PLA


def demo_model(h=1.0, nx=6, ny=4, nz=40):
    """Voxel tower nx*ny with a ledge over x from 60 % height."""
    vox = [(i, j, k) for k in range(nz) for j in range(ny) for i in range(nx)
           if i < nx // 2 or k >= int(0.6 * nz)]
    nid = {}
    nodes = []
    def n(i, j, k):
        key = (i, j, k)
        if key not in nid:
            nid[key] = len(nodes)
            nodes.append((i * h, j * h, k * h))
        return nid[key]
    conn = [(n(i, j, k), n(i + 1, j, k), n(i + 1, j + 1, k), n(i, j + 1, k),
             n(i, j, k + 1), n(i + 1, j, k + 1), n(i + 1, j + 1, k + 1), n(i, j + 1, k + 1))
            for (i, j, k) in vox]
    return np.array(nodes, float), np.array(conn, int)


def symbolic_calls(h5file):
    import h5py
    calls = []
    def visit(name, obj):
        if name.split("/")[-1] == "soe.symbolic" and "calls" in obj.attrs:
            calls.append(int(obj.attrs["calls"]))
    with h5py.File(h5file, "r") as f:
        f.visititems(visit)
    return sum(calls)


def staged_eigen(nodes, conn, dz, nmodes=3, form="eas", excite=(), verbose=True):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for t, x in enumerate(nodes, 1):
        ops.node(t, *map(float, x))
    zmin = nodes[:, 2].min()
    for t in np.where(np.isclose(nodes[:, 2], zmin))[0] + 1:
        ops.fix(int(t), 1, 1, 1)
    ops.nDMaterial("ElasticIsotropic", 1, E, NU, RHO)
    for e, c in enumerate(conn, 1):
        if form == "stdBrick":
            ops.element("stdBrick", e, *map(int, c + 1), 1)
        else:
            ops.element("LadrunoBrick", e, *map(int, c + 1), 1, "-formulation", form)
    zc = nodes[conn, 2].mean(1)
    ztop = nodes[:, 2].max()
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("Pardiso", "-matrixType", 2)
    ops.test("NormDispIncr", 1e-10, 3)
    ops.algorithm("Linear")
    ops.integrator("LoadControl", 0.0)
    ops.analysis("Static")      # eigen reuses THIS analysis (and its PARDISO pattern)

    ops.ladrunoActivate("off", "-range", 1, len(conn))
    prof = os.path.join(tempfile.mkdtemp(), "staged_eigen_prof.h5")
    ops.profiler("reset")
    ops.profiler("start")
    rows = []
    active = np.zeros(len(conn), bool)
    for zs in np.arange(dz, ztop + dz, dz):
        new = np.where((zc <= zs) & ~active)[0]
        if len(new) == 0:
            continue
        ops.ladrunoActivate("on", *map(int, new + 1))
        active[new] = True
        t0 = time.time()
        lam = np.array(ops.eigen(nmodes))
        dt = time.time() - t0
        f = np.sqrt(np.clip(lam, 0, None)) / (2 * np.pi)
        hits = [(float(fi), float(fe)) for fi in f for fe in excite if abs(fi - fe) <= 0.1 * fe]
        row = {"z_mm": float(min(zs, ztop)), "active": int(active.sum()), "f_Hz": f.tolist(),
               "secs": round(dt, 3), "near_excitation": hits}
        rows.append(row)
        if verbose:
            print(f"z {row['z_mm']:7.1f} mm  active {row['active']:7d}  f = "
                  + ", ".join(f"{x:9.2f}" for x in f) + f" Hz   {dt:6.2f} s"
                  + ("   <-- near " + ", ".join(f"{b:g}" for _, b in hits) + " Hz" if hits else ""),
                  flush=True)
    ops.profiler("stop")
    ops.profiler("report", prof, "-run", "staged_eigen")
    ops.profiler("reset")
    try:
        nsym = symbolic_calls(prof)
    except ImportError:
        nsym = None
    return rows, nsym


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("model", nargs="?")
    ap.add_argument("--demo", action="store_true")
    ap.add_argument("--dz", type=float, default=5.0)
    ap.add_argument("--modes", type=int, default=3)
    ap.add_argument("--form", default="eas", help="LadrunoBrick formulation, or stdBrick")
    ap.add_argument("--excite", default="", help="comma-separated excitation frequencies, Hz")
    ap.add_argument("--json", default=None)
    a = ap.parse_args()
    if a.demo or not a.model:
        nodes, conn = demo_model()
    else:
        d = np.load(a.model)
        nodes, conn = d["nodes"], d["conn"]
    excite = [float(x) for x in a.excite.split(",") if x]
    print(f"build {ops.ladrunoBuild()[:9]}  nodes {len(nodes)}  elements {len(conn)}  "
          f"dof {3*len(nodes)}  formulation {a.form}")
    t0 = time.time()
    rows, nsym = staged_eigen(nodes, conn, a.dz, a.modes, a.form, excite)
    print(f"{len(rows)} stages in {time.time()-t0:.1f} s; PARDISO symbolic phases: {nsym}")
    if a.json:
        with open(a.json, "w") as f:
            json.dump({"stages": rows, "symbolic_phases": nsym, "form": a.form}, f, indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
