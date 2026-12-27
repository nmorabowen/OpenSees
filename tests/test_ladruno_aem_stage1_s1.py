"""Stage 1 Slice S1-1 (ADR 310): Domain-native explicit Mode-A AEM qualification,
per-interface explicit CFL (total stiffness-element degree), 2D Mode A vs frozen
Mode F cracking/rebar parity, and first hybrid FE + RBE2 + Mode-A AEM mixed
minor-4 explicit deck.

Acceptance gates (ADR 310 §3, S1-1):
  1. 2D multi-block Mode-A grid: ops.criticalTimeStep() <= 2/omega_max from
     assembled-pencil eigensolve; report dt_ModeA / dt_ModeF; verify eleResponse
     "dtcr"/"dtCritical", live ladrunoActivate("off") degree update, and
     Rayleigh betaK reduction.
  2. 3D multi-block Mode-A assembly: ops.criticalTimeStep() <= 2/omega_max from
     assembled-pencil eigensolve; verify eleResponse "dtcr" and Rayleigh betaK.
  3. 2D explicit Mode A (CentralDifferenceLadruno, system Diagonal, algorithm
     Linear) vs frozen Mode F (ops.aem) on an identical 4-block RC cantilever
     with concrete cracking and rebar straining: < 1e-3 relative displacement
     agreement, |RES|/E_ref < 1e-4 in ON_DOMAIN/energyBalance, and valid
     Contract 2 minor-4 output.
  4. 2D hybrid FE (FourNodeQuad, ndf=2) + RBE2 (LadrunoKinematicCoupling,
     mixed ndf-2 -> ndf-3, -bipenalty) + Mode-A AEM (ndf=3) explicit transient:
     assembled-pencil CFL bound (total stiffness degree includes RBE2), rigid
     weld kinematics, |RES|/E_ref < 1e-4, and single mixed minor-4 stage passing
     aem_contracts.validate_aem_results.
"""
from __future__ import annotations

import math
import os
import sys
import time
from pathlib import Path

import h5py
import numpy as np
import pytest

pytestmark = pytest.mark.zone_a

REPO_ROOT = Path(__file__).resolve().parent.parent
DIST_BIN = REPO_ROOT / "dist" / "bin"
if DIST_BIN.exists():
    os.environ["LADRUNO_OPENSEES_QUIET"] = "1"
    if hasattr(os, "add_dll_directory"):
        os.add_dll_directory(str(DIST_BIN))
    if str(DIST_BIN) not in sys.path:
        sys.path.insert(0, str(DIST_BIN))

sys.path.insert(0, str(Path(__file__).resolve().parent))
import aem_contracts as ac  # noqa: E402
import opensees as ops  # noqa: E402

lf = ac.lf


def _stages(f: h5py.File) -> list[str]:
    return sorted([k for k in f if k.startswith("MODEL_STAGE[")], key=lf._stage_id)


def _rect_mass_inertia_2d(w: float, h: float, t: float, rho: float) -> tuple[float, float]:
    m = rho * w * h * t
    Iz = m * (w * w + h * h) / 12.0
    return m, Iz


def _box_mass_inertia_3d(
    lx: float, ly: float, lz: float, rho: float
) -> tuple[float, float, float, float]:
    m = rho * lx * ly * lz
    Ix = m * (ly * ly + lz * lz) / 12.0
    Iy = m * (lx * lx + lz * lz) / 12.0
    Iz = m * (lx * lx + ly * ly) / 12.0
    return m, Ix, Iy, Iz


def _write_2d_column_c1(
    path: Path,
    block_ids: list[int],
    x0: float,
    x1: float,
    y_bottoms: list[float],
    h: float,
    t: float,
    rho: float,
    fixed_flags: list[int],
) -> None:
    """Write a valid 2D Contract 1 .aem.h5 sidecar for a stacked block column."""
    nb = len(block_ids)
    w = x1 - x0
    m, Iz = _rect_mass_inertia_2d(w, h, t, rho)
    centroids = np.array(
        [[0.5 * (x0 + x1), yb + 0.5 * h] for yb in y_bottoms], dtype="<f8"
    )
    verts_list = []
    for yb in y_bottoms:
        verts_list.append(
            np.array(
                [[x0, yb], [x1, yb], [x1, yb + h], [x0, yb + h]], dtype="<f8"
            )
        )
    verts = np.vstack(verts_list)
    voff = np.arange(0, 4 * nb + 1, 4, dtype="<i8")
    fixed = np.array([[f, f, f] for f in fixed_flags], dtype="<u1")

    with h5py.File(path, "w", track_order=True) as f:
        f.attrs["FORMAT"] = ac.FORMAT
        f.attrs["FORMAT_VERSION"] = np.int32(1)
        f.attrs["GENERATOR"] = "test_ladruno_aem_stage1_s1"
        f.attrs["SET_ID"] = ac.DEFAULT_SET_ID
        f.attrs["UNIT_LENGTH"] = "m"
        f.attrs["UNIT_FORCE"] = "N"
        f.attrs["UNIT_TIME"] = "s"
        f.attrs["UNIT_SYSTEM"] = "N_m_s"
        f.attrs["NDM"] = np.int32(2)
        f.attrs["NUM_BLOCKS"] = np.int64(nb)
        f.attrs["NUM_INTERFACES"] = np.int64(0)
        f.attrs["PLANE_STRAIN_THICKNESS"] = np.float64(t)

        b = f.create_group("BLOCKS")
        b.create_dataset("ID", data=np.array(block_ids, dtype="<i4"))
        b.create_dataset("CENTROID", data=centroids)
        b.create_dataset("MASS", data=np.full(nb, m, dtype="<f8"))
        b.create_dataset("INERTIA", data=np.full((nb,), Iz, dtype="<f8"))
        b.create_dataset("THICKNESS", data=np.full((nb,), t, dtype="<f8"))
        b.create_dataset("FIXED_DOFS", data=fixed)
        b.create_dataset(
            "CONTACT_PROPS",
            data=np.tile(np.array([[25.0e9, 10.4e9, 0.7, 4.0]], dtype="<f8"), (nb, 1)),
        )
        b.create_dataset("VERTEX_OFFSETS", data=voff)
        b.create_dataset("VERTICES", data=verts)

        i = f.create_group("INTERFACES")
        i.create_dataset("BLOCK_PAIRS", data=np.zeros((0, 2), dtype="<i4"))
        i.create_dataset("FACE_SEGMENTS", data=np.zeros((0, 4), dtype="<f8"))
        i.create_dataset("NUM_SPRINGS", data=np.zeros((0,), dtype="<i4"))
        i.create_dataset("MAT_KIND", data=np.zeros((0,), dtype="<i4"))
        i.create_dataset("MAT_PARAMS", data=np.zeros((0, 14), dtype="<f8"))
        i.create_dataset("FLAGS", data=np.zeros((0,), dtype="<u4"))

    assert ac.validate_aem_model(str(path)) == []


def _energy_residual_ratio(f: h5py.File, st: str) -> tuple[float, float]:
    """Return (max_|RES| / E_ref, E_ref) from ON_DOMAIN/energyBalance."""
    eb = np.asarray(f[f"{st}/RESULTS/ON_DOMAIN/energyBalance/DATA"][...], dtype=float)
    if eb.ndim == 3:
        assert eb.shape[1] == 1 and eb.shape[2] >= 5
        eb = eb[:, 0, :]
    # Columns: [IE, KE, EW, DW, RES, ...]
    ie, ke, ew, dw, res = eb[:, 0], eb[:, 1], eb[:, 2], eb[:, 3], eb[:, 4]
    e_ref = float(
        max(
            np.max(np.abs(ie)),
            np.max(np.abs(ke)),
            np.max(np.abs(ew)),
            np.max(np.abs(dw)),
            1.0e-12,
        )
    )
    max_res = float(np.max(np.abs(res)))
    return max_res / e_ref, e_ref


# ---------------------------------------------------------------------------
# 1. 2D multi-block assembled-pencil CFL gate + Mode F ratio + activation/Rayleigh
# ---------------------------------------------------------------------------
def test_mode_a_2d_cfl_assembled_eigensolve_and_mode_f_ratio():
    nx, ny = 3, 3
    w, h, t = 0.5, 0.4, 0.3
    rho = 2400.0
    E, G = 25.0e9, 10.4e9
    n_sp = 6
    m, Iz = _rect_mass_inertia_2d(w, h, t, rho)

    def build_mode_a(rayleigh_beta_k0: float = 0.0) -> list[int]:
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        for iy in range(ny):
            for ix in range(nx):
                tag = 100 + iy * nx + ix
                ops.node(tag, (ix + 0.5) * w, (iy + 0.5) * h)
                ops.mass(tag, m, m, Iz)
                if iy == 0:
                    ops.fix(tag, 1, 1, 1)
        ele_tags: list[int] = []
        etag = 500
        # Horizontal interfaces
        for iy in range(ny):
            for ix in range(nx - 1):
                ni = 100 + iy * nx + ix
                nj = 100 + iy * nx + (ix + 1)
                xf = (ix + 1) * w
                ops.element(
                    "LadrunoAEMInterface2D",
                    etag,
                    ni,
                    nj,
                    xf,
                    iy * h,
                    xf,
                    (iy + 1) * h,
                    t,
                    n_sp,
                    "-E",
                    E,
                    "-G",
                    G,
                )
                ele_tags.append(etag)
                etag += 1
        # Vertical interfaces
        for iy in range(ny - 1):
            for ix in range(nx):
                ni = 100 + iy * nx + ix
                nj = 100 + (iy + 1) * nx + ix
                yf = (iy + 1) * h
                ops.element(
                    "LadrunoAEMInterface2D",
                    etag,
                    ni,
                    nj,
                    ix * w,
                    yf,
                    (ix + 1) * w,
                    yf,
                    t,
                    n_sp,
                    "-E",
                    E,
                    "-G",
                    G,
                )
                ele_tags.append(etag)
                etag += 1
        if rayleigh_beta_k0 > 0.0:
            ops.rayleigh(0.0, 0.0, rayleigh_beta_k0, 0.0)
        return ele_tags

    ele_tags = build_mode_a()
    # Exact assembled-pencil maximum eigenvalue (6 free blocks * 3 DOFs = 18)
    n_free = (ny - 1) * nx * 3
    eigs = ops.eigen("-fullGenLapack", n_free)
    lam_max = max(float(v) for v in eigs)
    assert lam_max > 0.0
    dt_exact = 2.0 / math.sqrt(lam_max)

    ops.system("Diagonal")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.integrator("CentralDifferenceLadruno")
    ops.algorithm("Linear")
    ops.analysis("Transient")
    ops.initialize()
    dt_mode_a = float(ops.criticalTimeStep())

    # Element-level dtcr / dtCritical self-reports match global minimum
    ele_dts = [float(ops.eleResponse(et, "dtcr")[0]) for et in ele_tags]
    ele_dts_alias = [float(ops.eleResponse(et, "dtCritical")[0]) for et in ele_tags]
    assert all(d > 0.0 for d in ele_dts)
    assert ele_dts == pytest.approx(ele_dts_alias, rel=1.0e-12)
    assert min(ele_dts) == pytest.approx(dt_mode_a, rel=1.0e-12)

    # Rigorous conservative bound against assembled eigensolve (ADR 310 D1 / Q1)
    assert 0.0 < dt_mode_a <= dt_exact * (1.0 + 1.0e-12)
    # Tightness: center block has deg_stiff=4 -> expect ratio >= 0.35
    assert dt_mode_a / dt_exact >= 0.35

    # Live deactivation: turning off an interface incident on the center block
    # zeroes its own dtcr and reduces the center block's stiffness degree immediately.
    center_node = 100 + 1 * nx + 1
    center_ifaces = [et for et in ele_tags if center_node in ops.eleNodes(et)]
    assert len(center_ifaces) == 4
    dt_before = float(ops.eleResponse(center_ifaces[1], "dtcr")[0])
    assert ops.ladrunoActivate("off", center_ifaces[0]) == 1
    assert float(ops.eleResponse(center_ifaces[0], "dtcr")[0]) == 0.0
    dt_after = float(ops.eleResponse(center_ifaces[1], "dtcr")[0])
    assert dt_after > dt_before * 1.05  # degree on center node dropped 4 -> 3

    # Rayleigh stiffness-proportional damping reduces dt_mode_a strictly
    build_mode_a(rayleigh_beta_k0=2.0e-4)
    ops.system("Diagonal")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.integrator("CentralDifferenceLadruno")
    ops.algorithm("Linear")
    ops.analysis("Transient")
    ops.initialize()
    dt_damped = float(ops.criticalTimeStep())
    assert 0.0 < dt_damped < 0.85 * dt_mode_a

    # Compare against frozen Mode F criticalTimeStep on identical 3x3 grid
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.aem("init", 1, "-nf", 0.0, "-sf", 0.0, "-gravity", 0.0, 0.0)
    for iy in range(ny):
        for ix in range(nx):
            bid = iy * nx + ix
            xa, xb = ix * w, (ix + 1) * w
            ya, yb = iy * h, (iy + 1) * h
            ops.aem(
                "block", bid, t, rho, "-verts", 4, xa, ya, xb, ya, xb, yb, xa, yb,
                "-E", E, "-G", G,
            )
            if iy == 0:
                ops.aem("fix", bid, 1, 1, 1)
    for iy in range(ny):
        for ix in range(nx - 1):
            xf = (ix + 1) * w
            ops.aem(
                "interface", iy * nx + ix, iy * nx + ix + 1,
                xf, iy * h, xf, (iy + 1) * h, n_sp, "-E", E, "-G", G,
            )
    for iy in range(ny - 1):
        for ix in range(nx):
            yf = (iy + 1) * h
            ops.aem(
                "interface", iy * nx + ix, (iy + 1) * nx + ix,
                ix * w, yf, (ix + 1) * w, yf, n_sp, "-E", E, "-G", G,
            )
    dt_mode_f = float(ops.aem("criticalTimeStep"))
    assert dt_mode_f > 0.0
    ratio = dt_mode_a / dt_mode_f
    print(
        f"[S1-1 2D 3x3 CFL] dt_ModeA={dt_mode_a:.6e}, dt_exact={dt_exact:.6e} "
        f"(A/exact={dt_mode_a/dt_exact:.3f}), dt_ModeF={dt_mode_f:.6e} "
        f"(A/F={ratio:.3f})"
    )
    # Mode A's similarity-scaled Jacobi bound is strictly <= dt_exact (asserted
    # above) and tighter than Mode F's Gershgorin bound on 2D grids.
    assert ratio >= 0.35


# ---------------------------------------------------------------------------
# 2. 3D multi-block assembled-pencil CFL gate + Rayleigh betaK
# ---------------------------------------------------------------------------
def test_mode_a_3d_cfl_assembled_eigensolve():
    lx, ly, lz = 0.6, 0.4, 0.4
    rho = 2400.0
    E, G = 25.0e9, 10.4e9
    m, Ix, Iy, Iz = _box_mass_inertia_3d(lx, ly, lz, rho)

    def build_3d_t_junction(rayleigh_beta_k0: float = 0.0) -> list[int]:
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        # 4-block T-junction: block 101 fixed, block 102 has deg_stiff=3
        coords = {
            101: (0.0, 0.0, 0.0),
            102: (lx, 0.0, 0.0),
            103: (2.0 * lx, 0.0, 0.0),
            104: (lx, ly, 0.0),
        }
        for nid, (x, y, z) in coords.items():
            ops.node(nid, x, y, z)
            ops.mass(nid, m, m, m, Ix, Iy, Iz)
        ops.fix(101, 1, 1, 1, 1, 1, 1)

        # Face 501: 101 -> 102 (normal +x, t1 +y, w1=ly, w2=lz)
        ops.element(
            "LadrunoAEMInterface3D", 501, 101, 102,
            0.5 * lx, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0,
            ly, lz, 3, 3, "-E", E, "-G", G,
        )
        # Face 502: 102 -> 103 (normal +x, t1 +y, w1=ly, w2=lz)
        ops.element(
            "LadrunoAEMInterface3D", 502, 102, 103,
            1.5 * lx, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0,
            ly, lz, 3, 3, "-E", E, "-G", G,
        )
        # Face 503: 102 -> 104 (normal +y, t1 +x, w1=lx, w2=lz)
        ops.element(
            "LadrunoAEMInterface3D", 503, 102, 104,
            lx, 0.5 * ly, 0.0, 0.0, 1.0, 0.0, 1.0, 0.0, 0.0,
            lx, lz, 3, 3, "-E", E, "-G", G,
        )
        if rayleigh_beta_k0 > 0.0:
            ops.rayleigh(0.0, 0.0, rayleigh_beta_k0, 0.0)
        return [501, 502, 503]

    ele_tags = build_3d_t_junction()
    n_free = 3 * 6  # 3 free blocks * 6 DOFs = 18
    eigs = ops.eigen("-fullGenLapack", n_free)
    lam_max = max(float(v) for v in eigs)
    assert lam_max > 0.0
    dt_exact = 2.0 / math.sqrt(lam_max)

    ops.system("Diagonal")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.integrator("CentralDifferenceLadruno")
    ops.algorithm("Linear")
    ops.analysis("Transient")
    ops.initialize()
    dt_mode_a = float(ops.criticalTimeStep())

    ele_dts = [float(ops.eleResponse(et, "dtcr")[0]) for et in ele_tags]
    assert all(d > 0.0 for d in ele_dts)
    assert min(ele_dts) == pytest.approx(dt_mode_a, rel=1.0e-12)
    assert 0.0 < dt_mode_a <= dt_exact * (1.0 + 1.0e-12)
    assert dt_mode_a / dt_exact >= 0.35
    print(
        f"[S1-1 3D T-junction CFL] dt_ModeA={dt_mode_a:.6e}, "
        f"dt_exact={dt_exact:.6e} (A/exact={dt_mode_a/dt_exact:.3f})"
    )

    build_3d_t_junction(rayleigh_beta_k0=2.0e-4)
    ops.system("Diagonal")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.integrator("CentralDifferenceLadruno")
    ops.algorithm("Linear")
    ops.analysis("Transient")
    ops.initialize()
    dt_damped = float(ops.criticalTimeStep())
    assert 0.0 < dt_damped < 0.85 * dt_mode_a


# ---------------------------------------------------------------------------
# 3. 2D explicit Mode A vs frozen Mode F cracking + rebar cantilever parity
# ---------------------------------------------------------------------------
def test_mode_a_2d_explicit_vs_mode_f_cracking_rebar_parity(tmp_path):
    """4-block vertical RC cantilever (cracking concrete + 2 rebar bars) driven
    by a lateral tip step load under CentralDifferenceLadruno (Mode A) vs
    frozen Mode F (ops.aem) at the same explicit time step."""
    n_blocks = 4
    w, h, t = 0.5, 0.5, 0.3
    rho = 2400.0
    E, G = 25.0e9, 10.4e9
    ft, fc = 2.0e6, 30.0e6
    eps_c0, eps_cu = 0.002, 0.006
    tau0, mu, res_shear, eps_sep, min_stiff = 3.0e6, 0.7, 0.25, 0.10, 0.002
    gf = 120.0
    n_sp = 8

    # Two longitudinal rebars crossing each horizontal interface
    A_bar = 3.14159265e-4  # ~20 mm dia
    Es, Gs = 200.0e9, 77.0e9
    fy, fu = 420.0e6, 550.0e6
    hard, eps_u, sw, sf = 0.01, 0.12, 0.2, 0.1
    rebar_xs = [0.06, 0.44]

    # Uniform lateral body acceleration strong enough to crack the base
    # interface and engage the longitudinal rebars, without separating the face.
    gx = 1000.0
    m, Iz = _rect_mass_inertia_2d(w, h, t, rho)

    c1_path = tmp_path / "cantilever_4blk.aem.h5"
    _write_2d_column_c1(
        c1_path,
        block_ids=[101, 102, 103, 104],
        x0=0.0,
        x1=w,
        y_bottoms=[i * h for i in range(n_blocks)],
        h=h,
        t=t,
        rho=rho,
        fixed_flags=[1, 0, 0, 0],
    )

    # --- Mode A (Domain-native explicit CentralDifferenceLadruno) ---
    p_a = tmp_path / "mode_a_cantilever.ladruno"
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    for i in range(n_blocks):
        nid = 101 + i
        ops.node(nid, 0.5 * w, (i + 0.5) * h)
        ops.mass(nid, m, m, Iz)
    ops.fix(101, 1, 1, 1)

    for i in range(n_blocks - 1):
        yf = (i + 1) * h
        args = [
            "LadrunoAEMInterface2D", 501 + i, 101 + i, 102 + i,
            0.0, yf, w, yf, t, n_sp,
            "-E", E, "-G", G,
            "-concrete", ft, fc, eps_c0, eps_cu, tau0, mu, res_shear, eps_sep, min_stiff,
            # P4a: h=0.5 m requires GfII > 144.2 J/m^2 under longest(); keep exact 4-block geometry
            "-gf", gf, "-gfII", 160.0,
        ]
        for rx in rebar_xs:
            args.extend([
                "-rebar", rx, yf, A_bar, 0.0, 1.0,
                Es, Gs, fy, fu, hard, eps_u, sw, sf,
            ])
        ops.element(*args)

    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    for i in range(1, n_blocks):
        ops.load(101 + i, m * gx, 0.0, 0.0)

    ops.recorder(
        "ladruno", str(p_a),
        "-aemModel", str(c1_path),
        "-N", "displacement",
    )
    ops.system("Diagonal")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.integrator("CentralDifferenceLadruno")
    ops.algorithm("Linear")
    ops.analysis("Transient")
    ops.initialize()

    dt_cr = float(ops.criticalTimeStep())
    assert dt_cr > 0.0
    dt = 0.25 * dt_cr
    t_end = 4.0e-3  # 4 ms (~half flexural period; cracks base interface)
    n_steps = int(math.ceil(t_end / dt))
    dt = t_end / n_steps

    assert ops.analyze(n_steps, dt) == 0
    disp_a = np.array([ops.nodeDisp(101 + i) for i in range(n_blocks)], dtype=float)
    dmg_a = [float(ops.eleResponse(501 + i, "damage")[0]) for i in range(n_blocks - 1)]
    cw_a = [float(ops.eleResponse(501 + i, "crackWidth")[0]) for i in range(n_blocks - 1)]
    ops.wipe()

    # Verify cracking actually occurred on base interface
    assert dmg_a[0] > 0.1, f"Expected base interface cracking, got damage={dmg_a}"
    assert cw_a[0] > 1.0e-5, f"Expected positive crack width, got {cw_a}"

    # Validate Contract 2 minor-4 output & energy balance closure
    assert ac.validate_aem_results(str(p_a)) == []
    with h5py.File(p_a, "r") as fa:
        st = _stages(fa)[0]
        assert int(fa["INFO"].attrs["FORMAT_MINOR_VERSION"][0]) == 4
        res_ratio, e_ref = _energy_residual_ratio(fa, st)
        assert e_ref > 1.0, f"Expected substantial work/energy, got E_ref={e_ref}"
        assert res_ratio < 1.0e-4, f"Energy balance drift {res_ratio:.3e} >= 1e-4"
        rebar_sig = fa[f"{st}/RESULTS/ON_AEM_REBARS/STRESS"][...]
        assert float(np.max(np.abs(rebar_sig))) > 10.0e6

    # --- Frozen Mode F reference (identical geometry, materials, body load, and dt) ---
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.aem("init", 1, "-nf", 0.0, "-sf", 0.0, "-gravity", gx, 0.0)
    for i in range(n_blocks):
        ya, yb = i * h, (i + 1) * h
        ops.aem(
            "block", i, t, rho, "-verts", 4, 0.0, ya, w, ya, w, yb, 0.0, yb,
            "-E", E, "-G", G,
        )
    ops.aem("fix", 0, 1, 1, 1)
    for i in range(n_blocks - 1):
        yf = (i + 1) * h
        args = [
            "interface", i, i + 1, 0.0, yf, w, yf, n_sp,
            "-E", E, "-G", G,
            "-concrete", ft, fc, eps_c0, eps_cu, tau0, mu, res_shear, eps_sep, min_stiff,
            # P4a: h=0.5 m requires GfII > 144.2 J/m^2 under longest(); keep exact 4-block geometry
            "-gf", gf, "-gfII", 160.0,
        ]
        for rx in rebar_xs:
            args.extend([
                "-rebar", rx, yf, A_bar, 0.0, 1.0,
                Es, Gs, fy, fu, hard, eps_u, sw, sf,
            ])
        ops.aem(*args)
    assert ops.aem("analyze", n_steps, dt) == 0
    disp_f = np.array([ops.aem("blockData", "disp", i) for i in range(n_blocks)], dtype=float)
    ops.wipe()

    # Parity check: tip & all free blocks agree within 1e-3 relative error
    tip_err_ux = abs(disp_a[-1, 0] - disp_f[-1, 0]) / max(abs(disp_f[-1, 0]), 1.0e-12)
    tip_err_rz = abs(disp_a[-1, 2] - disp_f[-1, 2]) / max(abs(disp_f[-1, 2]), 1.0e-12)
    all_rel = float(np.linalg.norm(disp_a - disp_f) / max(np.linalg.norm(disp_f), 1.0e-12))
    print(
        f"[S1-1 Mode A vs F cracking parity] tip_ux_A={disp_a[-1,0]:.6e}, "
        f"tip_ux_F={disp_f[-1,0]:.6e}, rel_ux={tip_err_ux:.3e}, "
        f"rel_rz={tip_err_rz:.3e}, rel_all={all_rel:.3e}, "
        f"dmg0={dmg_a[0]:.3f}, RES/E_ref={res_ratio:.3e}"
    )
    assert disp_a[-1, 0] > 1.0e-4
    assert tip_err_ux < 1.0e-3
    assert tip_err_rz < 1.0e-3
    assert all_rel < 1.0e-3


# ---------------------------------------------------------------------------
# 4. Hybrid FE (FourNodeQuad) + RBE2 (LadrunoKinematicCoupling) + Mode-A AEM
# ---------------------------------------------------------------------------
def test_hybrid_fe_rbe2_mode_a_explicit_mixed_minor4(tmp_path):
    """First Stage 1 hybrid FE + RBE2 + Mode-A AEM explicit coupled deck:
      - 2x2 elastic FourNodeQuad FE base [0, 1] x [0, 1] (ndf=2)
      - LadrunoKinematicCoupling RBE2 rigid weld tying top 3 FE nodes (ndf=2)
        to AEM base block 101 centroid (ndf=3), with -enforce penalty -bipenalty
      - 3-block RC Mode-A AEM column [0, 1] x [1, 4] (nodes 101..103, ndf=3)
      - One LadrunoRecorder writing one mixed minor-4 stage passing
        validate_aem_results, with verified assembled-pencil CFL, rigid-weld
        kinematics, cracking, and energy closure |RES|/E_ref < 1e-4.
    """
    w, h_blk, t = 1.0, 1.0, 0.3
    rho = 2400.0
    E, nu = 25.0e9, 0.2
    G = E / (2.0 * (1.0 + nu))
    m_blk, Iz_blk = _rect_mass_inertia_2d(w, h_blk, t, rho)

    c1_path = tmp_path / "hybrid_aem_col.aem.h5"
    _write_2d_column_c1(
        c1_path,
        block_ids=[101, 102, 103],
        x0=0.0,
        x1=w,
        y_bottoms=[1.0, 2.0, 3.0],
        h=h_blk,
        t=t,
        rho=rho,
        fixed_flags=[0, 0, 0],
    )

    def build_hybrid(include_rbe2: bool = True) -> tuple[list[int], int]:
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 2)

        # 3x3 grid of 2D ndf=2 FE nodes for a 2x2 quad pedestal [0, 1] x [0, 1]
        for iy in range(3):
            for ix in range(3):
                nid = 1 + iy * 3 + ix
                ops.node(nid, 0.5 * ix * w, 0.5 * iy * 1.0)
                if iy == 0:
                    ops.fix(nid, 1, 1)

        ops.nDMaterial("ElasticIsotropic", 1, E, nu, rho)
        qtag = 10
        for iy in range(2):
            for ix in range(2):
                n1 = 1 + iy * 3 + ix
                n2 = n1 + 1
                n3 = n2 + 3
                n4 = n1 + 3
                ops.element(
                    "quad", qtag, n1, n2, n3, n4, t, "PlaneStress", 1,
                    0.0, rho, 0.0, 0.0,
                )
                qtag += 1

        # 3-block Mode-A AEM column (ndf=3) above y = 1.0
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        for i in range(3):
            nid = 101 + i
            ops.node(nid, 0.5 * w, 1.5 + i * h_blk)
            ops.mass(nid, m_blk, m_blk, Iz_blk)

        A_bar = 4.0e-4
        for i in range(2):
            yf = 2.0 + i * h_blk
            ops.element(
                "LadrunoAEMInterface2D", 501 + i, 101 + i, 102 + i,
                0.0, yf, w, yf, t, 8,
                "-E", E, "-G", G,
                "-concrete", 2.0e6, 30.0e6, 0.002, 0.006, 3.0e6, 0.7, 0.25, 0.10, 0.002,
                # P4a: h_blk=1.0 m matches 1x1 m FE pedestal; GfII=300 > 288.5 J/m^2 satisfies longest()
                "-gf", 150.0, "-gfII", 300.0,
                "-rebar", 0.10, yf, A_bar, 0.0, 1.0,
                200.0e9, 77.0e9, 420.0e6, 550.0e6, 0.01, 0.12, 0.2, 0.1,
                "-rebar", 0.90, yf, A_bar, 0.0, 1.0,
                200.0e9, 77.0e9, 420.0e6, 550.0e6, 0.01, 0.12, 0.2, 0.1,
            )

        top_fe_slaves = [7, 8, 9]
        if include_rbe2:
            # Penalty stiffness ~10x local quad stiffness, stabilized with bipenalty
            ops.element(
                "LadrunoKinematicCoupling", 900, 101, len(top_fe_slaves), *top_fe_slaves,
                "-dof", 1, 2,
                "-k", 5.0e10,
                "-enforce", "penalty",
                "-bipenalty", "-dtcr", 5.0e-5,
            )
        return top_fe_slaves, 6 * 2 + 3 * 3  # 6 free FE nodes (ndf=2) + 3 AEM nodes (ndf=3)

    # First verify total stiffness degree (Q1): adding RBE2 on node 101 increases
    # node 101's stiffness degree from 1 -> 2 and tightens interface 501's dtcr!
    build_hybrid(include_rbe2=False)
    dt501_no_rbe2 = float(ops.eleResponse(501, "dtcr")[0])

    top_slaves, n_free = build_hybrid(include_rbe2=True)
    dt501_with_rbe2 = float(ops.eleResponse(501, "dtcr")[0])
    assert dt501_with_rbe2 < dt501_no_rbe2 * 0.95

    # Exact assembled-pencil eigensolve on the full coupled FE + RBE2 + AEM system
    eigs = ops.eigen("-fullGenLapack", n_free)
    lam_max = max(float(v) for v in eigs)
    assert lam_max > 0.0
    dt_exact = 2.0 / math.sqrt(lam_max)

    # Apply lateral load on top AEM block 103 to flex the coupled FE+AEM cantilever
    # and crack the lower AEM interface 501 while keeping the FE base elastic.
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(103, 4.5e5, 0.0, 0.0)

    out_path = tmp_path / "hybrid_fe_rbe2_aem.ladruno"
    ops.recorder(
        "ladruno", str(out_path),
        "-aemModel", str(c1_path),
        "-N", "displacement",
    )
    ops.system("Diagonal")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.integrator("CentralDifferenceLadruno")
    ops.algorithm("Linear")
    ops.analysis("Transient")
    ops.initialize()

    dt_cr = float(ops.criticalTimeStep())
    assert 0.0 < dt_cr <= dt_exact * (1.0 + 1.0e-12), (
        f"Hybrid CFL unconservative: dt_cr={dt_cr:.6e} > dt_exact={dt_exact:.6e}"
    )

    dt = 0.35 * dt_cr
    t_end = 6.0e-3
    n_steps = int(math.ceil(t_end / dt))
    dt = t_end / n_steps
    assert ops.analyze(n_steps, dt) == 0

    # Rigid-weld kinematics at final step: u_slave ~= u_master + theta_master x r
    um = ops.nodeDisp(101)
    xm, ym = ops.nodeCoord(101)
    max_weld_err = 0.0
    for sn in top_slaves:
        us = ops.nodeDisp(sn)
        xs, ys = ops.nodeCoord(sn)
        rx, ry = xs - xm, ys - ym
        u_pred_x = um[0] - ry * um[2]
        u_pred_y = um[1] + rx * um[2]
        err = math.hypot(us[0] - u_pred_x, us[1] - u_pred_y)
        max_weld_err = max(max_weld_err, err)
    u_scale = max(math.hypot(um[0], um[1]), 1.0e-12)
    rel_weld_err = max_weld_err / u_scale
    dmg_501 = float(ops.eleResponse(501, "damage")[0])
    u_top = ops.nodeDisp(103)
    ops.wipe()

    print(
        f"[S1-1 Hybrid FE+RBE2+AEM] dt_cr={dt_cr:.6e}, dt_exact={dt_exact:.6e} "
        f"(cr/exact={dt_cr/dt_exact:.3f}), u_top_x={u_top[0]:.6e}, "
        f"weld_rel_err={rel_weld_err:.3e}, dmg_501={dmg_501:.3f}"
    )
    assert u_top[0] > 1.0e-4
    # Penalty weld (k=5e10 ~ 10x local quad stiffness) measured ~1.15% slip;
    # tight 2.5% band (~2.2x measured, matching Round 16 N1 / Round 19 m2).
    assert rel_weld_err < 2.5e-2, f"RBE2 penalty-weld mismatch: {rel_weld_err:.3e}"
    assert dmg_501 > 0.0, "Expected cracking in AEM column interface 501"

    # Contract 2 minor-4 validator on the single mixed FE + AEM stage
    assert ac.validate_aem_results(str(out_path)) == []
    with h5py.File(out_path, "r") as f:
        assert int(f["INFO"].attrs["FORMAT_MINOR_VERSION"][0]) == 4
        st_list = _stages(f)
        assert len(st_list) == 1
        st = st_list[0]

        # FE active mask + nodal displacement + AEM blocks/interfaces/rebars + energy
        ea = f[f"{st}/RESULTS/ON_ELEMENTS/ACTIVE"]
        assert ea["DATA"].dtype == np.dtype("<u1")
        assert np.all(ea["DATA"][...] == 1)

        fe_disp = f[f"{st}/RESULTS/ON_NODES/DISPLACEMENT/DATA"][...]
        assert float(np.max(np.abs(fe_disp))) > 1.0e-5

        mb = f[f"{st}/MODEL/AEM_BLOCKS"]
        assert list(mb["ID"][...]) == [101, 102, 103]
        assert lf._attr(mb, "GEOMETRY_SOURCE") == "contract1"

        cw_hist = f[f"{st}/RESULTS/ON_AEM_INTERFACES/CRACK_WIDTH"][...]
        assert float(np.max(cw_hist)) > 0.0

        res_ratio, e_ref = _energy_residual_ratio(f, st)
        assert e_ref > 1.0
        assert res_ratio < 1.0e-4, f"Hybrid energy balance drift {res_ratio:.3e} >= 1e-4"


# ---------------------------------------------------------------------------
# 5. O(N_elem) CFL scaling gate on a 100x100 Mode-A grid (Round 19 P1)
# ---------------------------------------------------------------------------
def test_mode_a_2d_cfl_linear_scaling_100x100():
    """Verify pass-level O(N_elem) stiffness-degree map in CriticalTimeStep
    (Round 19 P1): a 100x100 Mode-A block grid (10,000 blocks, 19,800
    interfaces) must complete ops.initialize() in well under 1.0 s (vs 9.9 s
    under the quadratic per-interface Domain walk), and match the single-
    interface eleResponse('dtcr') bound on an interior deg=4 interface."""
    nx, ny = 100, 100
    sz = 0.1
    t = 0.3
    rho = 2400.0
    E, G = 25.0e9, 10.4e9
    n_sp = 4
    m, Iz = _rect_mass_inertia_2d(sz, sz, t, rho)

    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    for iy in range(ny):
        yc = (iy + 0.5) * sz
        base_id = 1 + iy * nx
        for ix in range(nx):
            nid = base_id + ix
            ops.node(nid, (ix + 0.5) * sz, yc)
            ops.mass(nid, m, m, Iz)
            if iy == 0:
                ops.fix(nid, 1, 1, 1)

    etag = 1
    center_etag = -1
    # Horizontal interfaces
    for iy in range(ny):
        ya = iy * sz
        yb = (iy + 1) * sz
        base_id = 1 + iy * nx
        for ix in range(nx - 1):
            xf = (ix + 1) * sz
            ops.element(
                "LadrunoAEMInterface2D", etag, base_id + ix, base_id + ix + 1,
                xf, ya, xf, yb, t, n_sp, "-E", E, "-G", G,
            )
            if iy == ny // 2 and ix == nx // 2:
                center_etag = etag
            etag += 1
    # Vertical interfaces
    for iy in range(ny - 1):
        yf = (iy + 1) * sz
        base_i = 1 + iy * nx
        base_j = 1 + (iy + 1) * nx
        for ix in range(nx):
            xa = ix * sz
            xb = (ix + 1) * sz
            ops.element(
                "LadrunoAEMInterface2D", etag, base_i + ix, base_j + ix,
                xa, yf, xb, yf, t, n_sp, "-E", E, "-G", G,
            )
            etag += 1

    ops.system("Diagonal")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.integrator("CentralDifferenceLadruno")
    ops.algorithm("Linear")
    ops.analysis("Transient")

    t0 = time.perf_counter()
    ops.initialize()
    elapsed_init = time.perf_counter() - t0

    dt_cr = float(ops.criticalTimeStep())
    dt_center = float(ops.eleResponse(center_etag, "dtcr")[0])
    ops.wipe()

    print(
        f"[S1-1 100x100 CFL scaling] 10,000 blocks, 19,800 ifaces: "
        f"initialize={elapsed_init:.4f} s, dt_cr={dt_cr:.6e}, "
        f"dt_center={dt_center:.6e}"
    )
    assert dt_cr > 0.0
    assert dt_cr == pytest.approx(dt_center, rel=1.0e-12)
    # O(N_elem) pass measures ~0.057 s locally; 0.5 s leaves ~9x CI headroom
    # while catching any O(N^2) regression (was 9.9 s).
    assert elapsed_init < 0.5, f"CFL initialize too slow: {elapsed_init:.3f} s"


# ---------------------------------------------------------------------------
# 6. Round 20 P1: element-carried mass on shared AEM nodes (2D & 3D)
# ---------------------------------------------------------------------------
def _p1_bar_block_2d(node_share: float, E_bar: float = 200.0e9, c_mass: bool = False):
    """Ground - 20 kg Truss bar - AEM interface - 600 kg block (Round 20 P1)."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, -1.0, 0.0)
    ops.node(2, 0.0, 0.0)
    ops.node(3, 0.5, 0.0)
    ops.fix(1, 1, 1, 1)
    ops.fix(2, 0, 1, 1)
    ops.fix(3, 0, 1, 1)
    ops.uniaxialMaterial("Elastic", 1, E_bar)
    if node_share > 0.0:
        ops.mass(2, 10.0 * node_share, 0.0, 0.0)
    rho = 20.0 * (1.0 - node_share)
    truss_args = ["Truss", 10, 1, 2, 1.0e-3, 1]
    if rho > 0.0:
        truss_args.extend(["-rho", rho])
        if c_mass:
            truss_args.extend(["-cMass", 1])
    ops.element(*truss_args)
    ops.mass(3, 600.0, 600.0, 600.0)
    ops.element(
        "LadrunoAEMInterface2D", 1, 2, 3,
        0.25, -0.25, 0.25, 0.25, 0.3, 4,
        "-E", 25.0e9, "-G", 10.0e9,
    )

    # Exact assembled 2-DOF eigenvalue (with lumped/consistent truss mass)
    eigs = ops.eigen("-fullGenLapack", 2)
    lam_max = max(float(v) for v in eigs)
    exact = 2.0 / math.sqrt(lam_max)

    ops.system("Diagonal")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.integrator("CentralDifferenceLadruno")
    ops.algorithm("Linear")
    ops.analysis("Transient")
    ops.initialize()
    dt_cr = float(ops.criticalTimeStep())
    dt_ele = float(ops.eleResponse(1, "dtcr")[0])
    return dt_cr, dt_ele, exact


@pytest.mark.parametrize("node_share", [0.0, 0.01, 0.5, 1.0])
def test_p1_cfl_safe_when_element_carries_mass(node_share):
    """Round 20 P1 acceptance gate (2D): dt_cr <= exact across all nodal/element
    mass splits, eleResponse('dtcr') agrees, and running 200 steps at 0.9*dt_cr
    remains stable."""
    dt_cr, dt_ele, exact = _p1_bar_block_2d(node_share)
    print(
        f"[Round 20 P1 2D] node_share={node_share:.2f}: "
        f"dt_cr={dt_cr:.6e}, dt_ele={dt_ele:.6e}, exact={exact:.6e}, "
        f"ratio={dt_cr / exact:.3f}"
    )
    assert 0.3 * exact < dt_cr <= exact * (1.0 + 1.0e-9)
    assert 0.3 * exact < dt_ele <= exact * (1.0 + 1.0e-9)

    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(3, 1.0e3, 0.0, 0.0)
    assert ops.analyze(200, 0.9 * dt_cr) == 0
    assert abs(ops.nodeDisp(3, 1)) < 1.0e-2
    ops.wipe()


@pytest.mark.parametrize("E_bar", [7.5e12, 5.0e13])
def test_p1_cfl_no_mass_double_spending_when_bar_stiff(E_bar):
    """Verify conservation of mass budget (zero double-spending): even when
    the mass-carrying bar is as stiff as or stiffer than the AEM interface
    (kb >= ki) with 100% element-carried mass, dt_cr <= exact."""
    dt_cr, _dt_ele, exact = _p1_bar_block_2d(0.0, E_bar=E_bar)
    print(
        f"[Round 20 P1 stiff bar] E_bar={E_bar:.2e}: "
        f"dt_cr={dt_cr:.6e}, exact={exact:.6e}, ratio={dt_cr / exact:.3f}"
    )
    assert 0.0 < dt_cr <= exact * (1.0 + 1.0e-9)
    ops.wipe()


def test_p1_cfl_3d_element_carried_mass():
    """Round 20 P1 in 3D: ground - 20 kg 3D Truss (-rho) - LadrunoAEMInterface3D - block."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, -1.0, 0.0, 0.0)
    ops.node(2, 0.0, 0.0, 0.0)
    ops.node(3, 0.5, 0.0, 0.0)
    ops.fix(1, 1, 1, 1, 1, 1, 1)
    ops.fix(2, 0, 1, 1, 1, 1, 1)
    ops.fix(3, 0, 1, 1, 1, 1, 1)
    ops.uniaxialMaterial("Elastic", 1, 200.0e9)
    ops.element("Truss", 10, 1, 2, 1.0e-3, 1, "-rho", 20.0)
    ops.mass(3, 600.0, 600.0, 600.0, 100.0, 100.0, 100.0)
    ops.element(
        "LadrunoAEMInterface3D", 1, 2, 3,
        0.25, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0,
        0.5, 0.3, 4, 4, "-E", 25.0e9, "-G", 10.0e9,
    )
    eigs = ops.eigen("-fullGenLapack", 2)
    exact = 2.0 / math.sqrt(max(float(v) for v in eigs))

    ops.system("Diagonal")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.integrator("CentralDifferenceLadruno")
    ops.algorithm("Linear")
    ops.analysis("Transient")
    ops.initialize()
    dt_cr = float(ops.criticalTimeStep())
    dt_ele = float(ops.eleResponse(1, "dtcr")[0])
    ops.wipe()

    print(
        f"[Round 20 P1 3D] dt_cr={dt_cr:.6e}, dt_ele={dt_ele:.6e}, "
        f"exact={exact:.6e}, ratio={dt_cr / exact:.3f}"
    )
    assert 0.3 * exact < dt_cr <= exact * (1.0 + 1.0e-9)
    assert 0.3 * exact < dt_ele <= exact * (1.0 + 1.0e-9)


# ---------------------------------------------------------------------------
# 7. Round 21 (R21-1, R21-2, R21-3, R21-5): massless stiff neighbours,
#    lumped & consistent SMS on shared AEM nodes, and RigidBody refusal
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("E_bar", [2.0e11, 7.5e12, 5.0e13])
@pytest.mark.parametrize("node_share", [0.0, 0.5, 0.9, 1.0])
def test_r21_1_mass_split_stiffness_grid_2d(E_bar, node_share):
    """Round 21 R21-1 & R21-3: 12-cell grid (3 bar stiffnesses x 4 mass splits
    including all-on-node massless bar). Every cell satisfies 0.3*exact < dt_cr
    <= exact and marches stably for 300 steps at 0.9*dt_cr."""
    dt_cr, _dt_ele, exact = _p1_bar_block_2d(node_share, E_bar=E_bar)
    ratio = dt_cr / exact
    assert 0.3 < ratio <= 1.0 + 1.0e-9, (
        f"E_bar={E_bar:.2e}, node_share={node_share:.2f}: dt_cr/exact={ratio:.4f}"
    )

    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(3, 1.0e3, 0.0, 0.0)
    for _ in range(300):
        assert ops.analyze(1, 0.9 * dt_cr) == 0
        assert abs(ops.nodeDisp(3, 1)) < 1.0
    ops.wipe()


def test_r21_1_massless_stiff_bar_3d():
    """Round 21 R21-1 & R21-3 in 3D: all-on-node stiff massless 3D Truss
    sharing a block node with LadrunoAEMInterface3D."""
    k_if = 25.0e9 * 0.5 * 0.3 / 0.5
    E_bar = 6.67 * k_if / 1.0e-3
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, -1.0, 0.0, 0.0)
    ops.node(2, 0.0, 0.0, 0.0)
    ops.node(3, 0.5, 0.0, 0.0)
    ops.fix(1, 1, 1, 1, 1, 1, 1)
    ops.fix(2, 0, 1, 1, 1, 1, 1)
    ops.fix(3, 0, 1, 1, 1, 1, 1)
    ops.mass(2, 10.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    ops.mass(3, 600.0, 600.0, 600.0, 100.0, 100.0, 100.0)
    ops.uniaxialMaterial("Elastic", 1, E_bar)
    ops.element("Truss", 10, 1, 2, 1.0e-3, 1)
    ops.element(
        "LadrunoAEMInterface3D", 1, 2, 3,
        0.25, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0,
        0.5, 0.3, 4, 4, "-E", 25.0e9, "-G", 10.0e9,
    )
    eigs = ops.eigen("-fullGenLapack", 2)
    exact = 2.0 / math.sqrt(max(float(v) for v in eigs))

    ops.system("Diagonal")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.integrator("CentralDifferenceLadruno")
    ops.algorithm("Linear")
    ops.analysis("Transient")
    ops.initialize()
    dt_cr = float(ops.criticalTimeStep())
    assert 0.3 * exact < dt_cr <= exact * (1.0 + 1.0e-9), f"3D ratio={dt_cr / exact:.4f}"

    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(3, 1.0e3, 0.0, 0.0, 0.0, 0.0, 0.0)
    assert ops.analyze(200, 0.9 * dt_cr) == 0
    assert abs(ops.nodeDisp(3, 1)) < 1.0
    ops.wipe()


@pytest.mark.parametrize(
    "integrator_name",
    ["CentralDifferenceSMS", "CentralDifferenceSMSConsistent"],
)
def test_r21_2_sms_and_consistent_on_shared_aem_node(integrator_name):
    """Round 21 R21-2 & R21-3: free-end bar (-rho) sharing a node with
    LadrunoAEMInterface2D at dtTarget between exact assembled limit and
    full-mass bar limit (0.95 * full = 1.058 * exact). Both lumped SMS and
    consistent (Olovsson) SMS must scale the bar and march stably for 2000 steps."""
    E_bar = 9.375e12
    kb = E_bar * 1.0e-3
    ki = 25.0e9 * 0.5 * 0.3 / 0.5
    K = np.array([[kb, -kb, 0.0], [-kb, kb + ki, -ki], [0.0, -ki, ki]])
    m = np.array([10.0, 10.0, 600.0])
    A = K / np.sqrt(np.outer(m, m))
    exact = 2.0 / math.sqrt(float(np.linalg.eigvalsh(A)[-1]))
    dt_full = 2.0 / math.sqrt(2.0 * kb / 10.0)
    dt_target = 0.95 * dt_full
    assert dt_target > exact * 1.04

    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    for tag, x in ((1, -1.0), (2, 0.0), (3, 0.5)):
        ops.node(tag, x, 0.0)
        ops.fix(tag, 0, 1, 1)
    ops.uniaxialMaterial("Elastic", 1, E_bar)
    ops.element("Truss", 10, 1, 2, 1.0e-3, 1, "-rho", 20.0)
    ops.mass(3, 600.0, 600.0, 600.0)
    ops.element(
        "LadrunoAEMInterface2D", 1, 2, 3,
        0.25, -0.25, 0.25, 0.25, 0.3, 4,
        "-E", 25.0e9, "-G", 10.0e9,
    )
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(1, 1.0e3, 0.0, 0.0)
    ops.load(3, -1.0e3, 0.0, 0.0)

    ops.system("Diagonal")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.integrator(integrator_name, dt_target)
    ops.algorithm("Linear")
    ops.analysis("Transient")
    ops.initialize()

    dt_pre = float(ops.criticalTimeStep())
    assert 0.0 < dt_pre <= exact * (1.0 + 1.0e-9)

    for step in range(2000):
        rc = ops.analyze(1, dt_target)
        assert rc == 0, f"{integrator_name} failed at step {step + 1}"
        u = abs(ops.nodeDisp(1, 1) - ops.nodeDisp(3, 1))
        assert math.isfinite(u) and u < 1.0, (
            f"{integrator_name} diverged at step {step + 1}: |u|={u:.3e}"
        )
    ops.wipe()


@pytest.mark.parametrize("carrier", ["node/node", "node/rigid", "rigid/rigid"])
def test_r21_5_slave_rigid_body_refused_loudly(carrier, capfd):
    """Round 21 R21-5: two free 600 kg blocks with one 3D AEM interface.
    node/node reports a conservative dt_cr <= axial limit; slave-mode
    LadrunoRigidBody cases refuse loudly (stderr diagnostic naming
    LadrunoRigidBody, dt_cr <= 0, analyze() < 0, and eleResponse('dtcr') <= 0)."""
    k_if = 25.0e9 * 0.5 * 0.3 / 0.5
    axial = 2.0 / math.sqrt(2.0 * k_if / 600.0)

    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    for n, how in enumerate(carrier.split("/"), start=1):
        ops.node(n, 0.5 * (n - 1), 0.0, 0.0)
        if how == "node":
            ops.mass(n, 600.0, 600.0, 600.0, 25.0, 25.0, 25.0)
        else:
            ops.element("LadrunoRigidBody", 100 + n, 1, n, "-mass", 600.0)
    ops.element(
        "LadrunoAEMInterface3D", 1, 1, 2,
        0.25, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0,
        0.5, 0.3, 4, 4, "-E", 25.0e9, "-G", 10.0e9,
    )

    ops.system("Diagonal")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.integrator("CentralDifferenceLadruno")
    ops.algorithm("Linear")
    ops.analysis("Transient")
    if "rigid" in carrier:
        capfd.readouterr()
        ops.initialize()
        dt = float(ops.criticalTimeStep())
        dt_ele = float(ops.eleResponse(1, "dtcr")[0])
        rc = ops.analyze(1, 0.5 * axial)
        captured = capfd.readouterr()
        ops.wipe()
        assert dt <= 0.0, f"expected refusal (dt <= 0), got {dt:.3e}"
        assert dt_ele <= 0.0, f"expected eleResponse refusal (<= 0), got {dt_ele:.3e}"
        assert rc < 0, f"expected analyze() refusal (< 0), got {rc}"
        assert "LadrunoRigidBody" in (captured.err + captured.out)
    else:
        ops.initialize()
        dt = float(ops.criticalTimeStep())
        ops.wipe()
        assert 0.0 < dt <= axial * (1.0 + 1.0e-9)


# ---------------------------------------------------------------------------
# 8. Round 22 (R22-1) & Round 23 (R23-1): massless far node fixed, pattern-sp
#    driven, or MP-constrained slave (equalDOF / rigidLink) across CFL and SMS
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("integrator_name", ["CentralDifferenceLadruno", "CentralDifferenceSMS"])
@pytest.mark.parametrize("far_bc", ["fixed", "pattern_sp", "equalDOF"])
def test_r22_1_massless_far_node_cfl_and_sms(integrator_name, far_bc, capfd):
    """Round 22 R22-1 + Round 23 R23-1: massless stiff bar (E = 5e13, A = 1e-3,
    kb = 5e10) joining a massless far node (fixed with fix, driven by a
    load-pattern sp, or tied as an equalDOF slave of a 600 kg node) to a 10 kg
    AEM block node with interface stiffness ki = 7.5e9.

    - 'fixed' and 'pattern_sp': dropping zero-mass fixed/prescribed DOFs is
      safe; dt_cr / exact <= 1 (~0.758), CentralDifferenceLadruno marches 400
      steps at 0.9 * dt_cr, and CentralDifferenceSMS scales the bar and marches
      400 steps at dtTarget = 1.2 * exact.
    - 'equalDOF': zero-mass MP slave is refused loudly (R23-1: error diagnostic,
      dt_cr <= 0, analyze() < 0) in both CriticalTimeStep and SMS.
    """
    kb = 5.0e10
    ki = 25.0e9 * 0.5 * 0.3 / 0.5
    exact = 2.0 / math.sqrt((kb + ki) / 10.0)
    dt_target = 1.2 * exact

    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.uniaxialMaterial("Elastic", 1, 5.0e13)
    ops.node(1, -1.0, 0.0)
    ops.node(2, 0.0, 0.0)
    ops.node(3, 0.5, 0.0)
    ops.fix(2, 0, 1, 1)
    ops.fix(3, 0, 1, 1)
    ops.mass(2, 10.0, 0.0, 0.0)
    ops.mass(3, 600.0, 600.0, 600.0)
    ops.fix(1, 1 if far_bc == "fixed" else 0, 1, 1)
    if far_bc == "equalDOF":
        ops.node(4, -1.0, 0.0)
        ops.fix(4, 0, 1, 1)
        ops.mass(4, 600.0, 600.0, 600.0)
        ops.equalDOF(4, 1, 1)
    ops.element("Truss", 10, 1, 2, 1.0e-3, 1)
    ops.element(
        "LadrunoAEMInterface2D", 1, 2, 3,
        0.25, -0.25, 0.25, 0.25, 0.3, 4,
        "-E", 25.0e9, "-G", 10.0e9,
    )
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(3, 1.0e3, 0.0, 0.0)
    if far_bc == "pattern_sp":
        ops.sp(1, 1, 0.0)

    ops.system("Diagonal")
    ops.numberer("Plain")
    ops.constraints("Plain" if far_bc == "fixed" else "Transformation")
    if integrator_name == "CentralDifferenceSMS":
        ops.integrator("CentralDifferenceSMS", dt_target)
    else:
        ops.integrator("CentralDifferenceLadruno")
    ops.algorithm("Linear")
    ops.analysis("Transient")
    capfd.readouterr()
    ops.initialize()
    dt_cr = float(ops.criticalTimeStep())

    if far_bc == "equalDOF":
        rc = ops.analyze(1, 0.5 * exact)
        captured = capfd.readouterr()
        ops.wipe()
        assert dt_cr <= 0.0, f"{integrator_name}/equalDOF expected refusal, got {dt_cr:.3e}"
        assert rc < 0, f"{integrator_name}/equalDOF expected analyze() < 0, got {rc}"
        msg = captured.err + captured.out
        assert "zero-mass MP-constrained slave" in msg, f"Expected R23-1 diagnostic, got: {msg!r}"
        return

    ratio = dt_cr / exact
    assert 0.3 < ratio <= 1.0 + 1.0e-9, (
        f"{integrator_name} / {far_bc}: dt_cr/exact={ratio:.4f}"
    )

    dt_run = dt_target if integrator_name == "CentralDifferenceSMS" else 0.9 * dt_cr
    for step in range(400):
        rc = ops.analyze(1, dt_run)
        assert rc == 0, f"{integrator_name}/{far_bc} failed at step {step + 1}"
        u2 = abs(ops.nodeDisp(2, 1))
        assert math.isfinite(u2) and u2 < 1.0, (
            f"{integrator_name}/{far_bc} diverged at step {step + 1}: |u2|={u2:.3e}"
        )
    ops.wipe()


def _build_r23_tied_bar_between_blocks(ratio: float) -> float:
    """Three 600 kg blocks in a row; massless bar joins blocks 2 and 3 via
    massless equalDOF slave nodes 6 and 7. Returns exact assembled dt_cr."""
    k_if = 25.0e9 * 0.5 * 0.3 / 0.5
    kb = ratio * k_if
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    for tag, x, mass in ((2, 0.0, 600.0), (3, 0.5, 600.0), (8, 1.0, 600.0), (6, 0.0, 0.0), (7, 0.5, 0.0)):
        ops.node(tag, x, 0.0)
        ops.fix(tag, 0, 1, 1)
        if mass:
            ops.mass(tag, mass, mass, mass)
    ops.equalDOF(2, 6, 1)
    ops.equalDOF(3, 7, 1)
    for itag, ni, nj in ((1, 2, 3), (2, 3, 8)):
        ops.element(
            "LadrunoAEMInterface2D", itag, ni, nj,
            0.25, -0.25, 0.25, 0.25, 0.3, 4,
            "-E", 25.0e9, "-G", 10.0e9,
        )
    ops.uniaxialMaterial("Elastic", 1, kb * 0.5 / 1.0e-3)
    ops.element("Truss", 10, 6, 7, 1.0e-3, 1)
    k = kb + k_if
    K = np.array([[k, -k, 0.0], [-k, k + k_if, -k_if], [0.0, -k_if, k_if]])
    return 2.0 / math.sqrt(float(np.linalg.eigvals(K / 600.0).real.max()))


@pytest.mark.parametrize("ratio", [0.4, 1.0, 6.67])
def test_r23_1_bar_between_equaldof_tied_blocks_refused(ratio, capfd):
    """Round 23 R23-1 acceptance: bar between massless equalDOF slave nodes
    tied to two 600 kg AEM blocks must refuse loudly (dt_cr <= 0, analyze < 0)."""
    exact = _build_r23_tied_bar_between_blocks(ratio)
    ops.system("Diagonal")
    ops.numberer("Plain")
    ops.constraints("Transformation")
    ops.integrator("CentralDifferenceLadruno")
    ops.algorithm("Linear")
    ops.analysis("Transient")
    capfd.readouterr()
    ops.initialize()
    dt = float(ops.criticalTimeStep())
    rc = ops.analyze(1, 0.5 * exact)
    captured = capfd.readouterr()
    ops.wipe()
    assert dt <= 0.0, f"ratio={ratio}: expected refusal (dt <= 0), got {dt:.3e}"
    assert rc < 0, f"ratio={ratio}: expected analyze() < 0, got {rc}"
    assert "zero-mass MP-constrained slave" in (captured.err + captured.out)


@pytest.mark.parametrize("master_mass", [600.0, 1.0])
def test_r23_1_far_node_equaldof_heavy_or_light_refused(master_mass, capfd):
    """Round 23 R23-1 acceptance: massless far node tied via equalDOF to a
    heavy (600 kg) or light (1 kg) master must refuse loudly."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    for tag, x, mass in ((1, -1.0, 0.0), (2, 0.0, 10.0), (3, 0.5, 600.0), (4, -1.0, master_mass)):
        ops.node(tag, x, 0.0)
        ops.fix(tag, 0, 1, 1)
        if mass:
            ops.mass(tag, mass, mass, mass)
    ops.equalDOF(4, 1, 1)
    ops.uniaxialMaterial("Elastic", 1, 5.0e13)
    ops.element("Truss", 10, 1, 2, 1.0e-3, 1)
    ops.element(
        "LadrunoAEMInterface2D", 1, 2, 3,
        0.25, -0.25, 0.25, 0.25, 0.3, 4,
        "-E", 25.0e9, "-G", 10.0e9,
    )
    ops.system("Diagonal")
    ops.numberer("Plain")
    ops.constraints("Transformation")
    ops.integrator("CentralDifferenceLadruno")
    ops.algorithm("Linear")
    ops.analysis("Transient")
    capfd.readouterr()
    ops.initialize()
    dt = float(ops.criticalTimeStep())
    rc = ops.analyze(1, 1.0e-6)
    captured = capfd.readouterr()
    ops.wipe()
    assert dt <= 0.0, f"master={master_mass}: expected refusal (dt <= 0), got {dt:.3e}"
    assert rc < 0, f"master={master_mass}: expected analyze() < 0, got {rc}"
    assert "zero-mass MP-constrained slave" in (captured.err + captured.out)


def test_r23_1_rigidlink_massless_slave_refused(capfd):
    """Round 23 R23-1: massless node tied via rigidLink('bar', ...) to a 3D AEM
    block node must refuse loudly."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0)
    ops.node(2, 0.5, 0.0, 0.0)
    ops.node(3, 0.0, 0.1, 0.0)
    ops.node(4, 0.5, 0.1, 0.0)
    ops.mass(1, 600.0, 600.0, 600.0, 25.0, 25.0, 25.0)
    ops.mass(2, 600.0, 600.0, 600.0, 25.0, 25.0, 25.0)
    ops.rigidLink("bar", 1, 3)
    ops.rigidLink("bar", 2, 4)
    ops.element(
        "LadrunoAEMInterface3D", 1, 1, 2,
        0.25, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0,
        0.5, 0.3, 4, 4, "-E", 25.0e9, "-G", 10.0e9,
    )
    ops.uniaxialMaterial("Elastic", 1, 5.0e13)
    ops.element("Truss", 10, 3, 4, 1.0e-3, 1)

    ops.system("Diagonal")
    ops.numberer("Plain")
    ops.constraints("Transformation")
    ops.integrator("CentralDifferenceLadruno")
    ops.algorithm("Linear")
    ops.analysis("Transient")
    capfd.readouterr()
    ops.initialize()
    dt = float(ops.criticalTimeStep())
    rc = ops.analyze(1, 1.0e-6)
    captured = capfd.readouterr()
    ops.wipe()
    assert dt <= 0.0, f"rigidLink: expected refusal (dt <= 0), got {dt:.3e}"
    assert rc < 0, f"rigidLink: expected analyze() < 0, got {rc}"
    assert "zero-mass MP-constrained slave" in (captured.err + captured.out)


@pytest.mark.parametrize(
    "integrator_args",
    [
        ("CentralDifferenceSMS", 1.0e-4),
        ("CentralDifferenceSMSConsistent", 1.0e-4),
        ("ExplicitBathe", 0.54, "-sms", 1.0e-4),
        ("ExplicitBathe", 0.54, "-sms", 1.0e-4, "-consistent"),
    ],
)
def test_r23_1_sms_builders_refuse_zero_mass_mp_slave(integrator_args, capfd):
    """Round 23 R23-1: both lumped and consistent mass-scaling builders
    (CentralDifferenceSMS / CentralDifferenceSMSConsistent and
    ExplicitBathe -sms / -sms -consistent) must refuse a zero-mass MP slave
    in an AEM model loudly."""
    exact = _build_r23_tied_bar_between_blocks(6.67)
    ops.system("Diagonal")
    ops.numberer("Plain")
    ops.constraints("Transformation")
    ops.integrator(*integrator_args)
    ops.algorithm("Linear")
    ops.analysis("Transient")
    capfd.readouterr()
    ops.initialize()
    rc = ops.analyze(1, 0.5 * exact)
    captured = capfd.readouterr()
    ops.wipe()
    assert rc < 0, f"{integrator_args}: expected analyze() refusal (< 0), got {rc}"
    assert "zero-mass MP-constrained slave" in (captured.err + captured.out)


# ---------------------------------------------------------------------------
# Issue #1468: criticalTimeStep & SMS builders keep a separated Mode-A face
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("ndm", [2, 3])
def test_issue_1468_separated_face_keeps_cfl_and_sms_stability(ndm, capfd):
    """Issue #1468: a separated Mode-A face (2D and 3D) keeps its
    criticalTimeStep and eleResponse('dtcr') bound both while open and while
    closed again; explicit CentralDifferenceLadruno at 0.9*dt stays put under
    constant compression; and both SMS mass-scaling builders
    (CentralDifferenceSMS and CentralDifferenceSMSConsistent) see the separated
    face as throttling and cap the post-scaling stable step identically."""
    E, G, L, B, T, M = 30.0e9, 12.0e9, 0.8, 0.4, 0.25, 192.0
    concrete = ["-concrete", 2.5e6, 30.0e6, 0.002, 0.006, 2.0e6, 0.7, 0.25, 0.10, 0.002]

    def _build_three_block():
        ops.wipe()
        if ndm == 2:
            ops.model("basic", "-ndm", 2, "-ndf", 3)
            for i in (1, 2, 3):
                ops.node(i, L * (i - 1), 0.0)
                ops.mass(i, M, M, 10.0)
                ops.fix(i, int(i == 1), 1, 1)
            for tag, e, g, law in ((1, E, G, concrete), (2, E / 1000.0, G / 1000.0, [])):
                x = L * (tag - 0.5)
                ops.element(
                    "LadrunoAEMInterface2D", tag, tag, tag + 1,
                    x, -B / 2.0, x, B / 2.0, T, 4,
                    "-E", e, "-G", g, *law,
                )
        else:
            ops.model("basic", "-ndm", 3, "-ndf", 6)
            for i in (1, 2, 3):
                ops.node(i, L * (i - 1), 0.0, 0.0)
                ops.mass(i, M, M, M, 10.0, 10.0, 10.0)
                ops.fix(i, int(i == 1), 1, 1, 1, 1, 1)
            for tag, e, g, law in ((1, E, G, concrete), (2, E / 1000.0, G / 1000.0, [])):
                x = L * (tag - 0.5)
                ops.element(
                    "LadrunoAEMInterface3D", tag, tag, tag + 1,
                    x, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0,
                    B, T, 2, 2,
                    "-E", e, "-G", g, *law,
                )

    def _set_analysis(explicit: bool, integrator_args=("CentralDifferenceLadruno",)):
        ops.wipeAnalysis()
        ops.system("Diagonal" if explicit else "FullGeneral")
        ops.numberer("Plain")
        ops.constraints("Transformation")
        ops.test("NormDispIncr", 1.0e-10, 50)
        ops.algorithm("Linear" if explicit else "Newton")
        ops.integrator(*(integrator_args if explicit else ("LoadControl", 1.0)))
        ops.analysis("Transient" if explicit else "Static")

    def _step() -> tuple[float, float]:
        _set_analysis(True)
        assert ops.analyze(1, 1.0e-9) == 0
        return float(ops.criticalTimeStep()), float(ops.eleResponse(1, "dtcr")[0])

    def _move(pat_tag: int, u: float):
        ops.timeSeries("Constant", pat_tag)
        ops.pattern("Plain", pat_tag, pat_tag)
        ops.sp(2, 1, u)
        assert ops.analyze(1) == 0
        ops.remove("loadPattern", pat_tag)

    def _push(pat_tag: int, dt: float, integrator_args=("CentralDifferenceLadruno",), seconds: float = 0.25) -> float:
        _set_analysis(True, integrator_args)
        for n in (2, 3):
            ops.setNodeDisp(n, 1, 0.0, "-commit")
            ops.setNodeVel(n, 1, 0.0, "-commit")
        ops.timeSeries("Constant", pat_tag)
        ops.pattern("Plain", pat_tag, pat_tag)
        if ndm == 2:
            ops.load(2, -5000.0, 0.0, 0.0)
        else:
            ops.load(2, -5000.0, 0.0, 0.0, 0.0, 0.0, 0.0)
        largest = 0.0
        for _ in range(int(seconds / dt)):
            assert ops.analyze(1, dt) == 0
            largest = max(largest, abs(float(ops.nodeDisp(2, 1))))
        ops.remove("loadPattern", pat_tag)
        return largest

    try:
        # 1. Exact #1468 script (2D and 3D): dt_bonded == dt_open == dt_closed; stable at 0.9*dt
        _build_three_block()
        dt_bonded, ele_dt_bonded = _step()
        assert dt_bonded > 0.0
        assert ele_dt_bonded == pytest.approx(dt_bonded, rel=1e-12)

        _set_analysis(False)
        _move(5, 0.1)
        assert float(ops.eleResponse(1, "separated")[0]) == 1.0
        dt_open, ele_dt_open = _step()
        assert dt_open == pytest.approx(dt_bonded, rel=1e-12), (
            f"ndm={ndm}: step changed while separated & open: {dt_bonded:.6e} -> {dt_open:.6e}"
        )
        assert ele_dt_open == pytest.approx(dt_bonded, rel=1e-12)

        _set_analysis(False)
        _move(6, -1.0e-6)
        assert float(ops.eleResponse(1, "separated")[0]) == 1.0
        fx_i = float(ops.eleForce(1)[3 if ndm == 2 else 6])
        assert fx_i < -3000.0, f"ndm={ndm}: expected closed compression contact, got {fx_i}"
        dt_closed, ele_dt_closed = _step()
        # Under compression K_G can slightly tighten dt_closed below dt_bonded (e.g. ~4e-7 in 3D)
        assert dt_closed <= dt_bonded * (1.0 + 1e-12) and dt_closed == pytest.approx(dt_bonded, rel=1e-5), (
            f"ndm={ndm}: step changed while separated & closed: {dt_bonded:.6e} -> {dt_closed:.6e}"
        )
        assert ele_dt_closed == pytest.approx(dt_closed, rel=1e-12)

        max_u = _push(11, 0.9 * dt_closed, ("CentralDifferenceLadruno",), seconds=0.5)
        assert math.isfinite(max_u) and max_u < 1.0e-4, (
            f"ndm={ndm}: block unstable at 0.9*dt_closed: max |u|={max_u:.3e} m"
        )

        # 2. Both SMS mass-scaling builders see the separated face identically to a bonded face
        #    (self-reported Mode-A face throttles dtTarget = 5 * dt_bonded and caps the post-scaling step).
        dt_target = 5.0 * dt_bonded
        for sms_name in ("CentralDifferenceSMS", "CentralDifferenceSMSConsistent"):
            _build_three_block()
            _set_analysis(False)
            _move(5, 0.1)
            assert float(ops.eleResponse(1, "separated")[0]) == 1.0
            capfd.readouterr()
            _set_analysis(True, (sms_name, dt_target))
            assert ops.analyze(1, 0.8 * dt_target) == 0
            err = capfd.readouterr().err
            assert "1 throttling element(s)" in err, (
                f"ndm={ndm} {sms_name}: separated face was not seen by mass-scaling builder:\n{err}"
            )
            assert "exceeds the POST-SCALING effective stable step" in err, (
                f"ndm={ndm} {sms_name}: separated face did not cap post-scaling dt:\n{err}"
            )
    finally:
        ops.wipe()





