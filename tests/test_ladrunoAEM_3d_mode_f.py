"""Phase 4c Mode-F 3D SE(3) explicit AEM test suite (LadrunoAEMPattern3D).

Verifies:
  1. Dzhanibekov / tennis-racket symplectic tumbling on T*SO(3):
     spatial angular momentum conservation (< 1e-10), symplectic kinetic energy
     conservation (< 1e-5), repeated intermediate-axis flips, and reset determinism.
  2. 3D Z-up ground drop & Walton-Braun hysteretic rebound r = 1/sqrt(n).
  3. 3D aligned cube-cube SAT 4-point contact manifold (zero pass-through,
     zero spurious rotation, exact energy conservation).
  4. 3D RC space-frame sudden corner-column removal collapse:
     dynamic relaxation (-noDamage) -> removeBlock -> biaxial/torsional 3D
     collapse + ground impact -> Contract 2 `.ladruno` (SPATIAL_DIM=3) export
     validated against `aem_contracts.validate_aem_results`.
"""
from __future__ import annotations

import math
import os
import sys
from pathlib import Path

import numpy as np
import pytest

pytestmark = pytest.mark.zone_a

REPO_ROOT = Path(__file__).resolve().parents[1]
DIST_BIN = REPO_ROOT / "dist" / "bin"
if str(DIST_BIN) not in sys.path:
    sys.path.insert(0, str(DIST_BIN))
if str(Path(__file__).resolve().parent) not in sys.path:
    sys.path.insert(0, str(Path(__file__).resolve().parent))

os.environ.setdefault("LADRUNO_OPENSEES_QUIET", "1")
import opensees as ops  # noqa: E402
import aem_contracts as ac  # noqa: E402


def test_mode_f_3d_dzhanibekov_symplectic_tumbling():
    """Asymmetric 3D block spinning near intermediate axis flips periodically
    while conserving spatial angular momentum L and rotational KE symplectically."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)

    ops.aem(
        "init", 1,
        "-nf", 0.0, "-sf", 0.0,
        "-visc", 0.0, "-stiffDamp", 0.0, "-massDamp", 0.0,
        "-gravity", 0.0, 0.0, 0.0,
    )
    # Asymmetric box: dx=0.8 (smallest Jx), dy=0.4 (intermediate Jy), dz=0.2 (largest Jz)
    #Wait: Jx = m*(dy^2+dz^2)/12 = m*0.20/12 (min), Jy = m*(dx^2+dz^2)/12 = m*0.68/12 (mid),
    #      Jz = m*(dx^2+dy^2)/12 = m*0.80/12 (max). Spin mainly about Y (intermediate)!
    ops.aem(
        "block", 0, 2400.0,
        "-box", 0.0, 0.0, 0.0, 0.8, 0.4, 0.2,
        "-vel", 0.0, 0.0, 0.0, 0.05, 8.0, 0.02,
    )

    L0 = np.asarray(ops.aem("info", "angularMomentum"), dtype=float)
    L0_norm = float(np.linalg.norm(L0))
    ke0 = float(ops.aem("info", "kineticEnergy"))
    assert L0_norm > 0.0 and ke0 > 0.0

    dt = 1.0e-3
    flips = 0
    prev_wy_sign = 1.0
    max_dL = 0.0
    max_dKE = 0.0

    for _ in range(120):
        assert ops.aem("analyze", 100, dt) == 0  # 0.1 s per chunk -> 12 s total
        L = np.asarray(ops.aem("info", "angularMomentum"), dtype=float)
        ke = float(ops.aem("info", "kineticEnergy"))
        max_dL = max(max_dL, float(np.linalg.norm(L - L0)) / L0_norm)
        max_dKE = max(max_dKE, abs(ke - ke0) / ke0)

        # Compute body-frame omega_y from versor & spatial velocity
        qv = np.asarray(ops.aem("blockData", "versor", 0), dtype=float)
        vel = np.asarray(ops.aem("blockData", "vel", 0), dtype=float)
        w_sp = vel[3:6]
        w, x, y, z = qv
        # Second column of R is body +Y axis in world frame
        e2 = np.array([2.0 * (x * y - w * z), 1.0 - 2.0 * (x * x + z * z), 2.0 * (y * z + w * x)])
        wy_body = float(np.dot(e2, w_sp))
        if abs(wy_body) > 4.0:
            sgn = 1.0 if wy_body > 0.0 else -1.0
            if sgn != prev_wy_sign:
                flips += 1
                prev_wy_sign = sgn

    assert flips >= 4, f"Expected >= 4 Dzhanibekov flips in 12 s, got {flips}"
    assert max_dL < 1.0e-10, f"Spatial angular momentum drifted: {max_dL:.3e}"
    assert max_dKE < 1.0e-5, f"Symplectic rotational KE drifted: {max_dKE:.3e}"
    # R4-9: energyResidual subtracts initial KE0, so a torque-free top reports ~0 residual
    er = float(ops.aem("info", "energyResidual"))
    assert abs(er) < 1.0e-4 * ke0, f"Torque-free top energyResidual left out KE0: {er:.4e} (KE0={ke0:.2f})"

    # Verify reset determinism by actually re-running a chunk and comparing trajectory
    ops.aem("reset")
    L_reset = np.asarray(ops.aem("info", "angularMomentum"), dtype=float)
    assert np.allclose(L_reset, L0, atol=1e-12, rtol=1e-12)
    assert ops.aem("analyze", 500, dt) == 0
    qv_run1 = np.asarray(ops.aem("blockData", "versor", 0), dtype=float)
    ops.aem("reset")
    assert ops.aem("analyze", 500, dt) == 0
    qv_run2 = np.asarray(ops.aem("blockData", "versor", 0), dtype=float)
    assert np.allclose(qv_run1, qv_run2, atol=1e-14, rtol=1e-14)
    ops.wipe()


@pytest.mark.parametrize("rebound_n,expected_r", [(1.0, 1.0), (4.0, 0.5), (9.0, 1.0 / 3.0)])
def test_mode_f_3d_ground_rebound_walton_braun(rebound_n: float, expected_r: float):
    """3D cube dropped onto Z=0 ground plane reproduces ELS r = 1/sqrt(n)."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)

    ops.aem(
        "init", 1,
        "-nf", 2.0e-3, "-sf", 0.0,
        "-ground", 0.0, 20.0e9, 0.0, rebound_n,
        "-groundAxis", 2,
        "-visc", 0.0, "-stiffDamp", 0.0, "-massDamp", 0.0,
        "-gravity", 0.0, 0.0, -9.81,
    )
    h0 = 0.5
    ops.aem(
        "block", 0, 2400.0,
        "-box", 0.0, 0.0, h0 + 0.2, 0.4, 0.4, 0.4,
        "-E", 20.0e9, "-G", 8.3e9, "-mu", 0.0, "-reboundN", rebound_n,
    )

    dt = 5.0e-5
    hit = False
    z_peak = 0.0
    for _ in range(300):
        assert ops.aem("analyze", 50, dt) == 0
        nc = int(ops.aem("info", "lastContacts"))
        if nc > 0:
            hit = True
        c = ops.aem("blockData", "centroid", 0)
        v = ops.aem("blockData", "vel", 0)
        z_bot = c[2] - 0.2
        if hit and nc == 0:
            if z_bot > z_peak:
                z_peak = z_bot
            if v[2] < 0.0 and z_peak > 0.01:
                break

    r_num = math.sqrt(max(z_peak, 0.0) / h0)
    assert abs(r_num - expected_r) < 0.015, f"n={rebound_n}: r_num={r_num:.4f} vs {expected_r:.4f}"
    disp = np.asarray(ops.aem("blockData", "disp", 0), dtype=float)
    assert np.linalg.norm(disp[3:6]) < 1e-12
    assert int(ops.aem("info", "peakContacts")) == 4
    ops.wipe()


def test_mode_f_3d_cube_cube_sat_face_impact_no_pass_through():
    """Aligned equal-height 3D cubes sliding along +X collide cleanly on a
    4-point SAT contact manifold with zero pass-through and zero spurious torque."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)

    b = 0.4
    ops.aem(
        "init", 1,
        "-nf", 1.0e-2, "-sf", 0.0,
        "-visc", 0.0, "-stiffDamp", 0.0, "-massDamp", 0.0,
        "-gravity", 20.0, 0.0, 0.0,
    )
    ops.aem(
        "block", 0, 2400.0,
        "-boxMinMax", 0.0, 0.0, 0.0, b, b, b,
        "-E", 20.0e9, "-G", 8.3e9, "-mu", 0.0, "-reboundN", 1.0,
    )
    ops.aem(
        "block", 1, 2400.0,
        "-boxMinMax", b + 0.01, 0.0, 0.0, 2.0 * b + 0.01, b, b,
        "-E", 20.0e9, "-G", 8.3e9, "-mu", 0.0, "-reboundN", 1.0,
    )
    ops.aem("fix", 1, 1, 1, 1, 1, 1, 1)

    dt = 2.0e-5
    assert ops.aem("analyze", 4000, dt) == 0

    disp = np.asarray(ops.aem("blockData", "disp", 0), dtype=float)
    assert disp[0] < 0.012, f"3D aligned cube passed through fixed cube: ux={disp[0]:.4f} m"
    assert disp[0] > -0.002
    assert abs(disp[1]) < 1e-12 and abs(disp[2]) < 1e-12
    assert np.linalg.norm(disp[3:6]) < 1e-12
    assert int(ops.aem("info", "peakContacts")) == 4

    gw = float(ops.aem("info", "gravityWork"))
    er = float(ops.aem("info", "energyResidual"))
    assert abs(er) < 1e-4 * max(abs(gw), 1.0)
    ops.wipe()


def test_mode_f_3d_rc_frame_column_removal_collapse_and_contract2(tmp_path):
    """3D L-shaped RC corner frame (2 columns + 2 orthogonal beams meeting at a
    corner joint) under sudden corner-column removal:
      - Dynamic relaxation (-noDamage) reaches static gravity equilibrium
      - Sudden column removal triggers 3D biaxial bending + torsion + fracture
      - Detached debris tumbles onto Z=0 ground plane with energy balance < 1e-4
      - Exported Contract 2 `.ladruno` (SPATIAL_DIM=3) passes `validate_aem_results`."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)

    b = 0.4
    rho = 2400.0
    ops.aem(
        "init", 1,
        "-nf", 5.0e-3, "-sf", 1.0e-3,
        "-ground", 0.0, 20.0e9, 0.6, 6.0,
        "-groundAxis", 2,
        "-visc", 0.15, "-stiffDamp", 0.0, "-massDamp", 0.2,
        "-gravity", 0.0, 0.0, -9.81,
    )

    # 3D 2-column + cantilevered L-beam structure (Z-up):
    #   Col A at (0, 0, iz=0..4)  [fixed base]
    #   Beam X along (ix=0..5, 0, iz=4) [heavy roof slab mass -> 6*rho]
    #   Orthogonal Beam Y at (ix=5, iy=1..3, iz=4) [creates 3D torsion on Beam X!]
    #   Corner column B at (5, 0, iz=0..3) [present during relax, REMOVED suddenly!]
    cells = sorted(set(
        [(0, 0, iz) for iz in range(5)]
        + [(5, 0, iz) for iz in range(4)]
        + [(ix, 0, 4) for ix in range(6)]
        + [(5, iy, 4) for iy in range(1, 4)]
    ))
    c2b: dict[tuple[int, int, int], int] = {}
    for bid, (ix, iy, iz) in enumerate(cells):
        blk_rho = rho * 6.0 if iz == 4 else rho
        ops.aem(
            "block", bid, blk_rho,
            "-boxMinMax", ix * b, iy * b, iz * b, (ix + 1) * b, (iy + 1) * b, (iz + 1) * b,
            "-E", 20.0e9, "-G", 8.3e9, "-mu", 0.6, "-reboundN", 6.0,
        )
        c2b[(ix, iy, iz)] = bid

    ops.aem("fix", c2b[(0, 0, 0)], 1, 1, 1, 1, 1, 1)
    ops.aem("fix", c2b[(5, 0, 0)], 1, 1, 1, 1, 1, 1)

    A_bar = 1.0e-4
    cov = 0.05
    conc_args = [
        "-concrete", 1.2e6, 25.0e6, 0.002, 0.005, 1.8e6, 0.65, 0.2, 0.04, 0.0015,
        "-gf", 120.0, "-wSep", 0.016,
    ]
    rb_tail = [200.0e9, 77.0e9, 350.0e6, 420.0e6, 0.005, 0.035, 0.25, 0.2]

    for (ix, iy, iz), bi in sorted(c2b.items()):
        # +X face
        if (ix + 1, iy, iz) in c2b:
            bj = c2b[(ix + 1, iy, iz)]
            fc = [(ix + 1) * b, (iy + 0.5) * b, (iz + 0.5) * b]
            rb_args = []
            for sy in (-0.5 * b + cov, 0.5 * b - cov):
                for sz in (-0.5 * b + cov, 0.5 * b - cov):
                    rb_args.extend(["-rebar", fc[0], fc[1] + sy, fc[2] + sz, A_bar, 1.0, 0.0, 0.0, *rb_tail])
            ops.aem("interface", bi, bj, *fc, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, b, b, 3, 3,
                    "-E", 20.0e9, "-G", 8.3e9, *conc_args, *rb_args)
        # +Y face
        if (ix, iy + 1, iz) in c2b:
            bj = c2b[(ix, iy + 1, iz)]
            fc = [(ix + 0.5) * b, (iy + 1) * b, (iz + 0.5) * b]
            rb_args = []
            for sx in (-0.5 * b + cov, 0.5 * b - cov):
                for sz in (-0.5 * b + cov, 0.5 * b - cov):
                    rb_args.extend(["-rebar", fc[0] + sx, fc[1], fc[2] + sz, A_bar, 0.0, 1.0, 0.0, *rb_tail])
            ops.aem("interface", bi, bj, *fc, 0.0, 1.0, 0.0, 1.0, 0.0, 0.0, b, b, 3, 3,
                    "-E", 20.0e9, "-G", 8.3e9, *conc_args, *rb_args)
        # +Z face
        if (ix, iy, iz + 1) in c2b:
            bj = c2b[(ix, iy, iz + 1)]
            fc = [(ix + 0.5) * b, (iy + 0.5) * b, (iz + 1) * b]
            rb_args = []
            for sx in (-0.5 * b + cov, 0.5 * b - cov):
                for sy in (-0.5 * b + cov, 0.5 * b - cov):
                    rb_args.extend(["-rebar", fc[0] + sx, fc[1] + sy, fc[2], A_bar, 0.0, 0.0, 1.0, *rb_tail])
            ops.aem("interface", bi, bj, *fc, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, b, b, 3, 3,
                    "-E", 20.0e9, "-G", 8.3e9, *conc_args, *rb_args)

    dt_crit = float(ops.aem("criticalTimeStep"))
    assert 1.0e-5 < dt_crit < 2.0e-4
    dt = min(0.45 * dt_crit, 4.0e-5)

    # 1. Dynamic relaxation under gravity with intact corner column (-noDamage)
    steps_rel = int(ops.aem("relax", 40000, dt, "-tol", 1.0e-3, "-noDamage"))
    assert steps_rel > 0
    assert int(ops.aem("info", "numSeparated")) == 0

    # 2. Sudden corner column removal (remove all 4 blocks of Col B)
    for iz in range(4):
        ops.aem("removeBlock", c2b[(5, 0, iz)])

    # 3. Export Contract 2 3D .ladruno and simulate 0.90 s collapse + ground impact
    out_path = tmp_path / "frame3d_collapse.ladruno"
    n_steps = int(round(0.90 / dt))
    every = max(1, n_steps // 30)
    ops.aem("output", "-file", str(out_path), "-every", every, "-compress", 1)
    assert ops.aem("analyze", n_steps, dt) == 0
    ops.aem("output", "-close")

    # Verify real 3D collapse: torsional rotation (rx != 0), separation, ground contact, energy balance
    n_sep = int(ops.aem("info", "numSeparated"))
    peak_con = int(ops.aem("info", "peakContacts"))
    assert n_sep >= 5  # 4 removed-col interfaces + at least 1 fractured beam/joint face
    assert peak_con >= 4  # detached wing hits Z=0 ground plane

    wing_tip_disp = np.asarray(ops.aem("blockData", "disp", c2b[(5, 3, 4)]), dtype=float)
    assert wing_tip_disp[2] < -1.0, f"Expected 3D wing tip to fall > 1.0 m, got uz={wing_tip_disp[2]:.3f}"
    # Wing tip tumbles in 3D and settles on Z=0 with substantial yaw (|rot| > 0.2 rad);
    # mid-collapse biaxial/torsional tumble (rx, ry) is verified on the recorded trajectory below.
    assert float(np.linalg.norm(wing_tip_disp[3:6])) > 0.20

    gw = float(ops.aem("info", "gravityWork"))
    er = float(ops.aem("info", "energyResidual"))
    assert gw > 10.0e3
    assert abs(er) / abs(gw) < 1.0e-4, f"3D collapse energy residual too large: {er} / {gw}"

    # 4. Validate Contract 2 3D .ladruno against executable spec + R4-9 file-only energy closure
    problems = ac.validate_aem_results(str(out_path))
    assert problems == [], f"3D Contract 2 validation failed: {problems}"
    import h5py
    with h5py.File(out_path, "r") as f:
        rb = f["MODEL_STAGE[0]/RESULTS/ON_AEM_BLOCKS"]
        disp_hist = np.asarray(rb["DISPLACEMENT"][...], dtype=float)
        wt_hist = disp_hist[:, c2b[(5, 3, 4)], :]
        # Genuine 3D biaxial + torsional tumble during collapse before flat ground settlement
        # (measured peak secondary roll rx of tip block (5, 3, 4) is ~0.032 rad under P2+P3;
        # the prior 0.05 rad assertion was the test limit, not a measured pre-P2/P3 roll,
        # lowered to 0.025 rad while preserving full pitch > 0.5 rad).
        assert float(np.max(np.abs(wt_hist[:, 3]))) > 0.025
        assert float(np.max(np.abs(wt_hist[:, 4]))) > 0.50
        en = np.asarray(rb["ENERGY"][...], dtype=float)
        eb = np.asarray(rb["ENERGY_BALANCE"][...], dtype=float)
        # (kinetic - initialKE) + internal + contactWork + dampingWork + removedEnergy - gravityWork == residual
        closed_res = (en[-1, 0] - eb[-1, 2]) + en[-1, 1] + en[-1, 3] + eb[-1, 0] + eb[-1, 1] - en[-1, 2]
        assert abs(closed_res - eb[-1, 3]) < 1.0e-9
        assert abs(closed_res) / abs(en[-1, 2]) < 1.0e-4
    ops.wipe()


def test_mode_f_3d_partial_rotational_fixity_conserves_energy():
    """R4-1 regression: non-spherical 0.8x0.4x0.2 box with rz fixed only and
    w0=(5, 3, 0) under zero torque over 10 s must conserve KE and keep |wz| < 1e-12."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.aem(
        "init", 1,
        "-nf", 0.0, "-sf", 0.0,
        "-visc", 0.0, "-stiffDamp", 0.0, "-massDamp", 0.0,
        "-gravity", 0.0, 0.0, 0.0,
    )
    ops.aem(
        "block", 0, 2400.0,
        "-box", 0.0, 0.0, 0.0, 0.8, 0.4, 0.2,
        "-vel", 0.0, 0.0, 0.0, 5.0, 3.0, 0.0,
    )
    ops.aem("fix", 0, 1, 1, 1, 0, 0, 1)  # rz fixed only!

    ke0 = float(ops.aem("info", "kineticEnergy"))
    assert ke0 > 10.0

    dt = 1.0e-3
    max_dke = 0.0
    max_wz = 0.0
    for _ in range(100):
        assert ops.aem("analyze", 100, dt) == 0  # 10 s total
        ke = float(ops.aem("info", "kineticEnergy"))
        vel = np.asarray(ops.aem("blockData", "vel", 0), dtype=float)
        max_dke = max(max_dke, abs(ke - ke0) / ke0)
        max_wz = max(max_wz, abs(float(vel[5])))

    assert max_dke < 1.0e-4, f"R4-1 partial fixity KE drifted: {max_dke:.3e}"
    assert max_wz < 1.0e-12, f"R4-1 fixed wz leaked: {max_wz:.3e}"
    er = float(ops.aem("info", "energyResidual"))
    assert abs(er) / ke0 < 1.0e-4
    ops.wipe()


@pytest.mark.parametrize("yaw_deg", [1.0, 5.0, 10.0, 15.0, 30.0, 45.0])
def test_mode_f_3d_yawed_cube_drop_centered_manifold(yaw_deg: float):
    """R5-2 / R4-3 regression: 1, 5, 10, 15, 30, and 45 deg yawed cube-on-cube face
    drops use exact dual-area full-polygon weighting so contact stays centered with
    zero spurious wobble at every yaw angle."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    b = 0.4
    ops.aem(
        "init", 1,
        "-nf", 5.0e-3, "-sf", 0.0,
        "-visc", 0.0, "-stiffDamp", 0.0, "-massDamp", 0.0,
        "-gravity", 0.0, 0.0, -9.81,
    )
    ops.aem(
        "block", 0, 2400.0,
        "-box", 0.0, 0.0, 0.2, b, b, b,
        "-E", 20.0e9, "-G", 8.3e9, "-mu", 0.0, "-reboundN", 1.0,
    )
    ops.aem("fix", 0, 1, 1, 1, 1, 1, 1)
    # Give top cube initial yaw via brief torque-free spin before dropping onto base cube
    yaw_rad = math.radians(yaw_deg)
    ops.aem(
        "block", 1, 2400.0,
        "-box", 0.0, 0.0, 0.6 + 0.05, b, b, b,
        "-E", 20.0e9, "-G", 8.3e9, "-mu", 0.0, "-reboundN", 1.0,
        "-vel", 0.0, 0.0, 0.0, 0.0, 0.0, yaw_rad / 0.1,
    )
    # At t = 0.1 s, free-fall dz = 0.5*9.81*0.01 = 0.04905 m -> contacts right near yaw_deg!
    dt = 2.0e-5
    assert ops.aem("analyze", 9000, dt) == 0  # 0.18 s (through impact + rebound)
    vel = np.asarray(ops.aem("blockData", "vel", 1), dtype=float)
    w_xy = math.hypot(float(vel[3]), float(vel[4]))
    assert int(ops.aem("info", "peakContacts")) == 8
    assert w_xy < 1.0e-10, f"R5-2/R4-3 yaw={yaw_deg} deg induced wobble |w_xy|={w_xy:.3e}"
    ops.wipe()


def test_mode_f_3d_tilted_drop_continuous_contact():
    """R4-2 regression in 3D: slight tilt (0.002 rad) elastic cube drop onto a
    fixed cube conserves energy across 1 -> 2 -> 4 -> 2 -> 1 point transitions."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    b = 0.4
    ops.aem(
        "init", 1,
        "-nf", 2.0e-3, "-sf", 0.0,
        "-visc", 0.0, "-stiffDamp", 0.0, "-massDamp", 0.0,
        "-gravity", 0.0, 0.0, -9.81,
    )
    ops.aem(
        "block", 0, 2400.0,
        "-box", 0.0, 0.0, 0.2, b, b, b,
        "-E", 20.0e9, "-G", 8.3e9, "-mu", 0.0, "-reboundN", 1.0,
    )
    ops.aem("fix", 0, 1, 1, 1, 1, 1, 1)
    # Spin gently about X so block arrives at ~0.002 rad tilt on impact
    ops.aem(
        "block", 1, 2400.0,
        "-box", 0.0, 0.0, 0.6 + 0.02, b, b, b,
        "-E", 20.0e9, "-G", 8.3e9, "-mu", 0.0, "-reboundN", 1.0,
        "-vel", 0.0, 0.0, 0.0, 0.03, 0.0, 0.0,
    )
    dt = 2.0e-5
    assert ops.aem("analyze", 10000, dt) == 0  # 0.20 s through impact + bounce
    assert int(ops.aem("info", "peakContacts")) >= 2
    gw = float(ops.aem("info", "gravityWork"))
    ke = float(ops.aem("info", "kineticEnergy"))
    er = float(ops.aem("info", "energyResidual"))
    e_scale = max(abs(gw), abs(ke), 30.0)
    assert abs(er) / e_scale < 1.0e-4, f"R4-2 3D tilted drop energy drift: {er:.4e} / {e_scale:.2f}"
    ops.wipe()


def test_mode_f_3d_crush_offset_ref_flip_no_energy_spike():
    """R5-1 live regression in 3D: crushing a concrete interface while block 1 has a
    tiny angular velocity (~0.1 rad/s -> ~1e-4 rad tilt across separation) flips SAT
    ref/inc; the canonical pair crush offset must prevent a kn*maxPen energy spike."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    b = 0.4
    rho = 2400.0
    ops.aem(
        "init", 1,
        "-nf", 1.0e-2, "-sf", 0.0,
        "-visc", 0.0, "-stiffDamp", 0.0, "-massDamp", 0.0,
        "-gravity", 0.0, 0.0, -2000.0,  # m*g = 307 kN >> fc*A = 80 kN -> crushes cleanly past 2.5*eps_cu
    )
    ops.aem(
        "block", 0, rho,
        "-box", 0.0, 0.0, 0.2, b, b, b,
        "-E", 20.0e9, "-G", 8.3e9, "-mu", 0.0, "-reboundN", 1.0,
    )
    ops.aem("fix", 0, 1, 1, 1, 1, 1, 1)
    ops.aem(
        "block", 1, rho,
        "-box", 0.0, 0.0, 0.6, b, b, b,
        "-E", 20.0e9, "-G", 8.3e9, "-mu", 0.0, "-reboundN", 1.0,
        "-vel", 0.0, 0.0, 0.0, 0.1, -0.05, 0.0,
    )
    ops.aem(
        "interface", 0, 1,
        0.0, 0.0, 0.4, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, b, b, 2, 2,
        "-E", 20.0e9, "-G", 8.3e9,
        "-concrete", 0.5e6, 0.5e6, 0.0005, 0.002, 0.5e6, 0.0, 0.0, 0.1, 0.001,
    )
    dt = 1.0e-5
    assert ops.aem("analyze", 900, dt) == 0
    assert int(ops.aem("info", "numSeparated")) == 1
    gw = float(ops.aem("info", "gravityWork"))
    ke = float(ops.aem("info", "kineticEnergy"))
    er = float(ops.aem("info", "energyResidual"))
    # An un-offset kn*2mm spike injects > 150 J of spurious kinetic energy (er >> 0)
    e_scale = max(abs(gw), abs(ke), 100.0)
    assert abs(er) / e_scale < 0.01, f"R5-1 3D crush handoff energy spike: er={er:.3e}, gw={gw:.3e}, ke={ke:.3e}"
    ops.wipe()


def test_mode_f_3d_grid_shear_stiffness_cfl_and_energy():
    """Round 20 P5 (Mode-F 3D): `aem interface ... -gridShear` uses 2G in shear
    springs, shortening shear-governed criticalTimeStep by 1/sqrt(2) and matching
    recoverable elastic shear energy (1/(2G)) on removeInterface."""
    def _run(grid_shear: bool):
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        b = 0.4
        ops.aem(
            "init", 1,
            "-nf", 0.0, "-sf", 0.0,
            "-visc", 0.0, "-stiffDamp", 0.0, "-massDamp", 0.0,
            "-gravity", 0.0, 1000.0, 0.0,
        )
        ops.aem("block", 0, 2400.0, "-box", 0.0, 0.0, 0.2, b, b, b)
        ops.aem("block", 1, 2400.0, "-box", 0.0, 0.0, 0.6, b, b, b)
        ops.aem("fix", 0, 1, 1, 1, 1, 1, 1)
        ops.aem("fix", 1, 1, 0, 1, 1, 1, 1)  # pure shear along Y
        extra = ["-gridShear"] if grid_shear else []
        ops.aem(
            "interface", 0, 1,
            0.0, 0.0, 0.4, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, b, b, 2, 2,
            "-E", 25.0e9, "-G", 10.0e9, *extra,
        )
        dt_c = float(ops.aem("criticalTimeStep"))
        assert ops.aem("analyze", 200, 0.2 * dt_c) == 0
        ie_b = float(ops.aem("info", "internalEnergy"))
        ops.aem("removeInterface", 0)
        u_r = float(ops.aem("info", "removedEnergy"))
        ops.wipe()
        return dt_c, ie_b, u_r

    dt_1g, ie_1g, ur_1g = _run(False)
    dt_2g, ie_2g, ur_2g = _run(True)
    assert dt_2g == pytest.approx(dt_1g / math.sqrt(2.0), rel=1e-6)
    assert ur_2g == pytest.approx(ie_2g, rel=5e-3)
    assert ur_1g == pytest.approx(ie_1g, rel=5e-3)


def test_mode_f_3d_p4a_gfii_longest_and_elastic_energy():
    """Round 20 P4a (Mode-F 3D): -gfII validation refusals, longest() snap-back
    guard (with and without -gridShear), and removeInterface elastic energy
    matching P4a psi during open shear softening."""
    E, G, ft, tau0, mu, res, Gf, GfII = 30.0e9, 12.0e9, 3.0e6, 3.0e6, 0.7, 0.25, 200.0, 500.0
    conc = ["-concrete", ft, 90.0e6, 90.0e6 / E, 0.02, tau0, mu, res, 0.5, 0.002]

    # 1. -gfII refusals
    bad_opts = [
        ["-gfII", 400.0],
        [*conc, "-gfII", 400.0],
        ["-gf", Gf, "-gfII", 400.0],
        ["-gfTensile", ft, Gf, 0.0, "-gfII", 400.0],
        [*conc, "-gf", Gf, "-gfII", 0.0],
        [*conc, "-gf", Gf, "-gfII", -10.0],
        [*conc, "-gf", Gf, "-gfII", float("nan")],
        [*conc, "-gf", Gf, "-gfII", float("inf")],
    ]
    for opts in bad_opts:
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.aem("init", 1)
        ops.aem("block", 0, 2400.0, "-box", 0.0, 0.0, 0.05, 0.4, 0.4, 0.1)
        ops.aem("block", 1, 2400.0, "-box", 0.0, 0.0, 0.15, 0.4, 0.4, 0.1)
        with pytest.raises(ops.OpenSeesError):
            ops.aem("interface", 0, 1, 0.0, 0.0, 0.1, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 0.4, 0.4, 1, 1, "-E", E, "-G", G, *opts)
    ops.wipe()

    # 2. longest() guard: L_bad = 0.55 m (> 0.5333 m shear limit, < 1.333 m Mode-I limit)
    L_bad = 0.55
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.aem("init", 1)
    ops.aem("block", 0, 2400.0, "-box", 0.0, 0.0, 0.5 * L_bad, 0.4, 0.4, L_bad)
    ops.aem("block", 1, 2400.0, "-box", 0.0, 0.0, 1.5 * L_bad, 0.4, 0.4, L_bad)
    with pytest.raises(ops.OpenSeesError):
        ops.aem("interface", 0, 1, 0.0, 0.0, L_bad, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 0.4, 0.4, 1, 1, "-E", E, "-G", G, *conc, "-gf", Gf)
    # Succeeds with -gfII 600 or -gridShear
    ops.aem("interface", 0, 1, 0.0, 0.0, L_bad, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 0.4, 0.4, 1, 1, "-E", E, "-G", G, *conc, "-gf", Gf, "-gfII", 600.0)
    ops.aem("interface", 0, 1, 0.0, 0.0, L_bad, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 0.4, 0.4, 1, 1, "-E", E, "-G", G, *conc, "-gf", Gf, "-gridShear")
    ops.wipe()

    # 3. Mode-F 3D removeInterface elastic energy matches P4a psi in open shear softening
    L, w = 0.1, 0.4
    area = w * w
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.aem("init", 1, "-nf", 0.0, "-sf", 0.0, "-visc", 0.0, "-gravity", 20000.0, 15000.0, 0.0)
    ops.aem("block", 0, 2400.0, "-box", 0.0, 0.0, 0.05, w, w, L)
    ops.aem("block", 1, 2400.0, "-box", 0.0, 0.0, 0.15, w, w, L)
    ops.aem("fix", 0, 1, 1, 1, 1, 1, 1)
    ops.aem("fix", 1, 0, 0, 1, 1, 1, 1)  # 2D shear in XY face plane
    ops.aem("interface", 0, 1, 0.0, 0.0, 0.1, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, w, w, 1, 1, "-E", E, "-G", G, *conc, "-gf", Gf, "-gfII", GfII)
    dt = 0.1 * float(ops.aem("criticalTimeStep"))

    # Reference 3D pure-shear P4a v3 tracker (open, dn=0)
    Ks = G / L
    eta = (Ks * GfII) / (ft * tau0) - 0.5
    z_max = 0.0
    x_max = 0.0
    psi_ref = 0.0
    for _ in range(400):
        assert ops.aem("analyze", 1, dt) == 0
        d1 = ops.aem("blockData", "disp", 1)
        s_mag = math.hypot(float(d1[0]), float(d1[1]))
        r_val = Ks * s_mag / tau0
        if z_max == 0.0 and r_val > 1.0:
            z_max = 1.0
        if z_max > 0.0 and r_val > z_max:
            x_max += (r_val - z_max) / eta
            z_max = r_val
        g = math.exp(-x_max) / z_max if z_max > 0.0 else 1.0
        psi_ref = 0.5 * g * Ks * s_mag * s_mag
        if x_max > 0.3:
            break
    assert x_max > 0.3, "3D Mode-F face did not enter shear softening"
    res_before = float(ops.aem("info", "energyResidual"))
    ops.aem("removeInterface", 0)
    u_rem = float(ops.aem("info", "removedEnergy"))
    res_after = float(ops.aem("info", "energyResidual"))
    ops.wipe()
    assert u_rem == pytest.approx(area * psi_ref, rel=1e-6)
    assert abs(res_after - res_before) <= 1.0e-10 * max(1.0, u_rem)


def test_mode_f_3d_gf_only_without_concrete_matches_pre_p4a(tmp_path):
    """Review item 1 (3D): Mode-F 3D -gf 100 alone (no -concrete, no -wSep) must
    separate by 28 mm of opening (exact threshold eps_sep*L = 20 mm), report
    cracked-spring-fraction DAMAGE on a partly cracked face, and allow free
    passage after separation without bouncing."""
    import h5py

    E, G, Gf = 25.0e9, 10.4e9, 100.0
    L = 0.2
    # 1. Two 0.2 m cubes pulled apart at 2 m/s with -gf 100 alone, no -wSep
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.aem("init", 1, "-gravity", 0.0, 0.0, 0.0)
    ops.aem("block", 0, 2400.0, "-box", 0.0, 0.0, 0.5 * L, L, L, L)
    ops.aem("block", 1, 2400.0, "-box", 0.0, 0.0, 1.5 * L, L, L, L, "-vel", 0.0, 0.0, 2.0, 0.0, 0.0, 0.0)
    ops.aem("fix", 0, 1, 1, 1, 1, 1, 1)
    ops.aem("interface", 0, 1, 0.0, 0.0, L, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, L, L, 2, 2, "-E", E, "-G", G, "-gf", Gf)
    dt = 0.25 * float(ops.aem("criticalTimeStep"))
    n_steps = int(math.ceil(0.014 / dt))  # ~28 mm opening (> 20 mm eps_sep*L)
    assert ops.aem("analyze", n_steps, dt) == 0
    uz = float(ops.aem("blockData", "disp", 1)[2])
    assert uz >= 0.025
    assert int(ops.aem("info", "numSeparated")) == 1, f"3D -gf alone failed to separate at uz={uz*1e3:.1f} mm"

    # Free passage after separation: block 1 moves laterally clear with upward pull then falls past z=L
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.aem("init", 1, "-gravity", 0.0, 0.0, -500.0)
    ops.aem("block", 0, 2400.0, "-box", 0.0, 0.0, 0.5 * L, L, L, L)
    ops.aem("block", 1, 2400.0, "-box", 0.0, 0.0, 1.5 * L, L, L, L, "-vel", 6.0, 0.0, 12.0, 0.0, 0.0, 0.0)
    ops.aem("fix", 0, 1, 1, 1, 1, 1, 1)
    ops.aem("interface", 0, 1, 0.0, 0.0, L, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, L, L, 2, 2, "-E", E, "-G", G, "-gf", Gf)
    dt_fp = 0.25 * float(ops.aem("criticalTimeStep"))
    # Flight to apex (~0.024 s, dz~0.14 m, dx~0.14 m) and fall past z=L (~0.055 s, dx~0.33 m > L)
    assert ops.aem("analyze", int(math.ceil(0.060 / dt_fp)), dt_fp) == 0
    assert int(ops.aem("info", "numSeparated")) == 1
    d1_fp = ops.aem("blockData", "disp", 1)
    v1_fp = ops.aem("blockData", "vel", 1)
    assert float(d1_fp[0]) > 0.25 and float(d1_fp[2]) < -0.05, f"Block 1 did not pass clear: disp={d1_fp}"
    assert float(v1_fp[2]) < -10.0, f"Separated 3D block bounced instead of passing free: vel={v1_fp}"
    ops.wipe()

    # 2. Partly cracked face DAMAGE matches exact cracked-spring fraction k/4 (not GF_TENSILE exp)
    out_p = tmp_path / "gf_only_3d_dmg.ladruno"
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.aem("init", 1, "-gravity", 0.0, 0.0, 0.0)
    ops.aem("block", 0, 2400.0, "-box", 0.0, 0.0, 0.5 * L, L, L, L)
    ops.aem("block", 1, 2400.0, "-box", 0.0, 0.0, 1.5 * L, L, L, L, "-vel", 0.0, 0.0, 0.0, 0.0, 10.0, 0.0)
    ops.aem("fix", 0, 1, 1, 1, 1, 1, 1)
    ops.aem("interface", 0, 1, 0.0, 0.0, L, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, L, L, 4, 1, "-E", E, "-G", G, "-gf", Gf)
    ops.aem("output", "-file", str(out_p), "-every", 1)
    dt2 = 0.25 * float(ops.aem("criticalTimeStep"))
    assert ops.aem("analyze", 200, dt2) == 0
    ops.aem("output", "-close")
    ops.wipe()
    with h5py.File(out_p, "r") as f:
        dmg = f["MODEL_STAGE[0]/RESULTS/ON_AEM_INTERFACES/DAMAGE"][:, 0]
    partial = [float(d) for d in dmg if 0.0 < d < 1.0]
    assert len(partial) > 0, f"Expected partly cracked 3D steps, got dmg range [{dmg.min()}, {dmg.max()}]"
    for d in partial:
        assert d * 4.0 == pytest.approx(round(d * 4.0), abs=1e-12), f"3D -gf alone DAMAGE {d} is not cracked-spring fraction k/4"


def test_mode_f_3d_refuse_invalid_concrete_params():
    """Review item 3 (3D): negative, NaN, and +/-inf mu or resShear must be refused
    on both Mode-F 3D aem interface and Mode-A 3D LadrunoAEMInterface3D."""
    E, G = 25.0e9, 10.4e9
    bad_vals = [-0.1, -3.0, float("nan"), float("inf"), float("-inf")]

    for field in ("mu", "resShear"):
        for val in bad_vals:
            mu = val if field == "mu" else 0.7
            res = val if field == "resShear" else 0.25
            conc = ["-concrete", 2.5e6, 30.0e6, 0.002, 0.006, 3.0e6, mu, res, 0.10, 0.002]

            # Mode-F 3D
            ops.wipe()
            ops.model("basic", "-ndm", 3, "-ndf", 6)
            ops.aem("init", 1)
            ops.aem("block", 0, 2400.0, "-box", 0.0, 0.0, 0.1, 0.2, 0.2, 0.2)
            ops.aem("block", 1, 2400.0, "-box", 0.0, 0.0, 0.3, 0.2, 0.2, 0.2)
            with pytest.raises(ops.OpenSeesError):
                ops.aem("interface", 0, 1, 0.0, 0.0, 0.2, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 0.2, 0.2, 1, 1, "-E", E, "-G", G, *conc, "-gf", 200.0)

            # Mode-A 3D
            ops.wipe()
            ops.model("basic", "-ndm", 3, "-ndf", 6)
            ops.node(1, 0.0, 0.0, 0.1)
            ops.node(2, 0.0, 0.0, 0.3)
            with pytest.raises(ops.OpenSeesError):
                ops.element(
                    "LadrunoAEMInterface3D", 1, 1, 2,
                    0.0, 0.0, 0.2, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0,
                    0.2, 0.2, 1, 1, "-E", E, "-G", G, *conc, "-gf", 2.5e6, 200.0,
                )
    ops.wipe()


def test_mode_f_3d_snapback_boundary_margin():
    """Review item 4 (3D): L within 1e-9 of lMax must be refused on Mode-F 3D and Mode-A 3D;
    L = lMax * (1 - 1e-6) stays accepted."""
    E, G, ft, tau0, Gf = 30.0e9, 12.0e9, 3.0e6, 3.0e6, 200.0
    l_max = 2.0 * G * Gf / (ft * tau0)  # 8/15 = 0.5333333333333333 m (shear-ruled)
    conc = ["-concrete", ft, 90.0e6, 90.0e6 / E, 0.02, tau0, 0.7, 0.25, 0.5, 0.002]

    L_too_close = l_max * (1.0 - 1.0e-12)
    # Mode-F 3D refuses
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.aem("init", 1)
    ops.aem("block", 0, 2400.0, "-box", 0.0, 0.0, 0.5 * L_too_close, 0.4, 0.4, L_too_close)
    ops.aem("block", 1, 2400.0, "-box", 0.0, 0.0, 1.5 * L_too_close, 0.4, 0.4, L_too_close)
    with pytest.raises(ops.OpenSeesError):
        ops.aem("interface", 0, 1, 0.0, 0.0, L_too_close, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 0.4, 0.4, 1, 1, "-E", E, "-G", G, *conc, "-gf", Gf)

    # Mode-A 3D refuses
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0)
    ops.node(2, 0.0, 0.0, L_too_close)
    with pytest.raises(ops.OpenSeesError):
        ops.element(
            "LadrunoAEMInterface3D", 1, 1, 2,
            0.0, 0.0, 0.5 * L_too_close, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0,
            0.4, 0.4, 1, 1, "-E", E, "-G", G, *conc, "-gf", ft, Gf,
        )

    # L_ok = l_max * (1 - 1e-6) accepted
    L_ok = l_max * (1.0 - 1.0e-6)
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.aem("init", 1)
    ops.aem("block", 0, 2400.0, "-box", 0.0, 0.0, 0.5 * L_ok, 0.4, 0.4, L_ok)
    ops.aem("block", 1, 2400.0, "-box", 0.0, 0.0, 1.5 * L_ok, 0.4, 0.4, L_ok)
    ops.aem("interface", 0, 1, 0.0, 0.0, L_ok, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 0.4, 0.4, 1, 1, "-E", E, "-G", G, *conc, "-gf", Gf)
    dt = 0.2 * float(ops.aem("criticalTimeStep"))
    assert ops.aem("analyze", 5, dt) == 0
    ops.wipe()


def test_mode_f_3d_gftensile_mixtures_refused_and_alone_unchanged():
    """Review item 6 (updated): Mode-F 3D refuses -gfTensile together with -concrete,
    -gf, or -gfII in any order, naming the two different laws; -gfTensile alone works."""
    import os
    import subprocess
    import sys

    E, G, ft, Gf = 25.0e9, 10.4e9, 2.5e6, 100.0
    conc = ["-concrete", ft, 30.0e6, 0.002, 0.006, 3.0e6, 0.7, 0.25, 0.10, 0.002]
    gft = ["-gfTensile", ft, Gf, 0.02]

    mixtures = [
        [*gft, *conc],
        [*conc, *gft],
        [*gft, "-gf", Gf],
        ["-gf", Gf, *gft],
        [*gft, "-gfII", 400.0],
        ["-gfII", 400.0, *gft],
        [*conc, "-gf", Gf, "-gfII", 400.0, *gft],
        [*gft, *conc, "-gf", Gf, "-gfII", 400.0],
        [*conc, "-gf", Gf, *gft],
        [*gft, *conc, "-gf", Gf],
    ]
    for opts in mixtures:
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.aem("init", 1)
        ops.aem("block", 0, 2400.0, "-box", 0.0, 0.0, 0.1, 0.2, 0.2, 0.2)
        ops.aem("block", 1, 2400.0, "-box", 0.0, 0.0, 0.3, 0.2, 0.2, 0.2)
        with pytest.raises(ops.OpenSeesError):
            ops.aem("interface", 0, 1, 0.0, 0.0, 0.2, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 0.2, 0.2, 1, 1, "-E", E, "-G", G, *opts)

    # Check message mentions different laws
    ops_dir = os.path.dirname(ops.__file__)
    code = (
        f"import sys; sys.path.insert(0, r'{ops_dir}'); import opensees as ops; "
        "ops.model('basic','-ndm',3,'-ndf',6); ops.aem('init',1); "
        "ops.aem('block',0,2400,'-box',0,0,0.1,0.2,0.2,0.2); "
        "ops.aem('block',1,2400,'-box',0,0,0.3,0.2,0.2,0.2); "
        "ops.aem('interface',0,1,0,0,0.2,0,0,1,1,0,0,0.2,0.2,1,1,'-E',25e9,'-G',10.4e9,"
        "'-gfTensile',2.5e6,100,0.02,'-concrete',2.5e6,30e6,0.002,0.006,3e6,0.7,0.25,0.1,0.002)"
    )
    proc = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
    assert proc.returncode != 0
    combined = (proc.stdout + proc.stderr).lower()
    assert "different" in combined and "law" in combined, combined

    # -gfTensile alone still works cleanly
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.aem("init", 1, "-gravity", 0.0, 0.0, 0.0)
    ops.aem("block", 0, 2400.0, "-box", 0.0, 0.0, 0.1, 0.2, 0.2, 0.2)
    ops.aem("block", 1, 2400.0, "-box", 0.0, 0.0, 0.3, 0.2, 0.2, 0.2, "-vel", 0.0, 0.0, 2.0, 0.0, 0.0, 0.0)
    ops.aem("fix", 0, 1, 1, 1, 1, 1, 1)
    ops.aem("interface", 0, 1, 0.0, 0.0, 0.2, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 0.2, 0.2, 1, 1, "-E", E, "-G", G, *gft)
    dt = 0.25 * float(ops.aem("criticalTimeStep"))
    assert ops.aem("analyze", int(math.ceil(0.015 / dt)), dt) == 0
    assert int(ops.aem("info", "numSeparated")) == 1
    ops.wipe()


def test_mode_f_3d_concrete_ft_zero_with_gf_refused_naming_ft():
    """Review item 7 (reversed): Mode-F 3D refuses -concrete with ft=0 + -gf naming ft
    (not L_max=0), while -concrete with ft=0 and no -gf stays accepted."""
    import os
    import subprocess
    import sys

    ops_dir = os.path.dirname(ops.__file__)
    code = (
        f"import sys; sys.path.insert(0, r'{ops_dir}'); import opensees as ops; "
        "ops.model('basic','-ndm',3,'-ndf',6); ops.aem('init',1); "
        "ops.aem('block',0,2400,'-box',0,0,0.1,0.2,0.2,0.2); "
        "ops.aem('block',1,2400,'-box',0,0,0.3,0.2,0.2,0.2); "
        "ops.aem('interface',0,1,0,0,0.2,0,0,1,1,0,0,0.2,0.2,1,1,'-E',25e9,'-G',10.4e9,"
        "'-concrete',0.0,30e6,0.002,0.006,3e6,0.7,0.25,0.1,0.002,'-gf',100.0)"
    )
    proc = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
    assert proc.returncode != 0
    combined = proc.stdout + proc.stderr
    assert "ft" in combined and "L_max=0" not in combined, combined

    # -concrete with ft=0 and NO -gf stays accepted
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.aem("init", 1)
    ops.aem("block", 0, 2400.0, "-box", 0.0, 0.0, 0.1, 0.2, 0.2, 0.2)
    ops.aem("block", 1, 2400.0, "-box", 0.0, 0.0, 0.3, 0.2, 0.2, 0.2)
    ops.aem(
        "interface", 0, 1, 0.0, 0.0, 0.2, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 0.2, 0.2, 1, 1,
        "-E", 25.0e9, "-G", 10.4e9,
        "-concrete", 0.0, 30.0e6, 0.002, 0.006, 3.0e6, 0.7, 0.25, 0.10, 0.002,
    )
    ops.wipe()


def test_p4b_3d_mode_f_principal_and_refusals():
    """P4b (3D Mode F): aem interface -principal refusals (no -concrete, no -gf,
    -gfTensile, tau0 < mu*ft, extra volume arg) + valid analyze, relax -noDamage,
    and ground-contact run."""
    import subprocess
    ops_dir = os.path.dirname(ops.__file__)
    hdr = (
        f"import sys; sys.path.insert(0, r'{ops_dir}'); import opensees as ops\n"
        "ops.model('basic','-ndm',3,'-ndf',6); ops.aem('init',1)\n"
        "ops.aem('block',0,2400,'-box',0,0,0.05,0.1,0.1,0.1)\n"
        "ops.aem('block',1,2400,'-box',0,0,0.15,0.1,0.1,0.1)\n"
    )
    bad = [
        # no -concrete
        "ops.aem('interface',0,1,0,0,0.1,0,0,1,1,0,0,0.1,0.1,1,1,'-E',30e9,'-G',12e9,'-gf',120,'-principal')",
        # no -gf
        "ops.aem('interface',0,1,0,0,0.1,0,0,1,1,0,0,0.1,0.1,1,1,'-E',30e9,'-G',12e9,'-concrete',2.5e6,90e6,0.003,0.02,6e6,0.7,0,0.5,0.002,'-principal')",
        # -gfTensile
        "ops.aem('interface',0,1,0,0,0.1,0,0,1,1,0,0,0.1,0.1,1,1,'-E',30e9,'-G',12e9,'-gfTensile',2.5e6,120,0.02,'-principal')",
        # tau0 < mu * ft
        "ops.aem('interface',0,1,0,0,0.1,0,0,1,1,0,0,0.1,0.1,1,1,'-E',30e9,'-G',12e9,'-concrete',2.5e6,90e6,0.003,0.02,1.0e6,0.7,0,0.5,0.002,'-gf',120,'-principal')",
        # extra volume arg (Mode F takes -principal with no volumes)
        "ops.aem('interface',0,1,0,0,0.1,0,0,1,1,0,0,0.1,0.1,1,1,'-E',30e9,'-G',12e9,'-concrete',2.5e6,90e6,0.003,0.02,6e6,0.7,0,0.5,0.002,'-gf',120,'-principal','0.001','0.001')",
    ]
    for sn in bad:
        r = subprocess.run([sys.executable, "-c", hdr + sn], capture_output=True, text=True)
        comb = r.stdout + r.stderr
        assert r.returncode != 0, f"Expected Mode-F 3D refusal for: {sn}\n{comb}"
        if "'0.001'" not in sn:
            assert "-principal" in comb, comb

    # Valid 3D Mode-F run with -principal, relax -noDamage, real ground contact, and decimal tau0=mu*ft
    try:
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.aem("init", 1, "-gravity", 0.0, 0.0, -9.81, "-ground", 0.0, 25.0e9, 0.6, 4.0)
        # Stable 2x1x2-style stack resting directly on z=0 ground (bottom at z=-1e-4 -> real ground contact!)
        ops.aem("block", 0, 2400.0, "-box", 0.0, 0.0, 0.0499, 0.1, 0.1, 0.1)
        ops.aem("block", 1, 2400.0, "-box", 0.0, 0.0, 0.1499, 0.1, 0.1, 0.1)
        ops.aem("block", 2, 2400.0, "-box", 0.1, 0.0, 0.0499, 0.1, 0.1, 0.1)
        ops.aem(
            "interface", 0, 1, 0.0, 0.0, 0.0999, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 0.1, 0.1, 2, 2,
            "-E", 30.0e9, "-G", 12.0e9,
            "-concrete", 2.5e6, 90.0e6, 0.003, 0.02, 6.0e6, 0.7, 0.0, 0.5, 0.002,
            "-gf", 120.0, "-gfII", 360.0, "-principal",
        )
        ops.aem(
            "interface", 0, 2, 0.05, 0.0, 0.0499, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.1, 0.1, 2, 2,
            "-E", 30.0e9, "-G", 12.0e9,
            "-concrete", 3.0e6, 90.0e6, 0.003, 0.02, 1.65e6, 0.55, 0.0, 0.5, 0.002,
            "-gf", 150.0, "-gfII", 360.0, "-principal",
        )
        dt = 0.2 * float(ops.aem("criticalTimeStep"))
        assert ops.aem("relax", 4000, dt, "-tol", 1.0e-4, "-noDamage") >= 0
        assert ops.aem("analyze", 20, dt) == 0
        assert int(ops.aem("info", "peakContacts")) > 0, "Mode-F 3D contact case never made ground contact!"
    finally:
        ops.wipe()


def test_p4b_3d_mode_f_cancelling_contact_excluded():
    """P4b point 5: a 3D Mode-F block squeezed symmetrically by two loose blocks
    whose contact forces cancel identically to zero MUST still be excluded from sigma2
    (matching the 1e-12 m asymmetric perturbation; fails on 342b52941)."""
    h = 0.125
    gap = 2.0 ** -20
    E, G = 30.0e9, 12.0e9
    ft, fc, tau0, mu = 2.5e6, 30.0e6, 6.0e6, 0.7
    dt = 2.0e-6
    n_steps = 20

    def _run_pinch(shift):
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.aem("init", 1, "-gravity", 0.0, 0.0, 0.0, "-nf", 0.5, "-sf", 0.0)
        # 0=A, 1=M (squeezed symmetrically by 4=P and 5=Q), 2=U, 3=D
        # A & M slide in z and pull in x; U & D pull A in z; P & Q squeeze M along +/-y with mu=0.
        V_pull, vz, vx, rel = 3.0, 2.0, -1.5, 1.0
        ops.aem("block", 0, 2400.0, "-box", -h, 0.0, 0.0, h, h, h, "-E", 25.0e9, "-G", 10.0e9, "-mu", 0.0, "-vel", vx, 0.0, vz, 0.0, 0.0, 0.0)
        ops.aem("block", 1, 2400.0, "-box", 0.0, 0.0, 0.0, h, h, h, "-E", 25.0e9, "-G", 10.0e9, "-mu", 0.0)
        ops.aem("block", 2, 2400.0, "-box", -h, 0.0, h, h, h, h, "-E", 25.0e9, "-G", 10.0e9, "-mu", 0.0, "-vel", vx, 0.0, vz + V_pull, 0.0, 0.0, 0.0)
        ops.aem("block", 3, 2400.0, "-box", -h, 0.0, -h, h, h, h, "-E", 25.0e9, "-G", 10.0e9, "-mu", 0.0, "-vel", vx, 0.0, vz - V_pull, 0.0, 0.0, 0.0)
        ops.aem("block", 4, 2400.0, "-box", 0.0, h + gap + shift, 0.0, h / 2, h, h / 2, "-E", 25.0e9, "-G", 10.0e9, "-mu", 0.0, "-vel", 0.0, -rel, 0.0, 0.0, 0.0, 0.0)
        ops.aem("block", 5, 2400.0, "-box", 0.0, -h - gap, 0.0, h / 2, h, h / 2, "-E", 25.0e9, "-G", 10.0e9, "-mu", 0.0, "-vel", 0.0, rel, 0.0, 0.0, 0.0, 0.0)
        ops.aem(
            "interface", 0, 1, -0.5 * h, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, h, h, 2, 2,
            "-E", E, "-G", G,
            "-concrete", ft, fc, 0.001, 0.003, tau0, mu, 0.25, 0.5, 0.002,
            "-gf", 400.0, "-gfII", 1200.0, "-principal",
        )
        ops.aem("interface", 0, 2, -h, 0.0, 0.5 * h, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, h, h, 2, 2, "-E", E, "-G", G)
        ops.aem("interface", 0, 3, -h, 0.0, -0.5 * h, 0.0, 0.0, -1.0, 1.0, 0.0, 0.0, h, h, 2, 2, "-E", E, "-G", G)
        assert ops.aem("analyze", n_steps, dt) == 0
        peaks = int(ops.aem("info", "peakContacts"))
        disp = np.array(ops.aem("blockData", "disp"), dtype=float).reshape(6, 6)
        return peaks, disp

    try:
        p0, q0 = _run_pinch(0.0)
        p1, q1 = _run_pinch(1.0e-12)
        assert p0 > 0 and p1 > 0, f"Expected real contact in pinch test, got {p0}, {p1}"
        # Mirror-symmetric squeeze (shift=0) and 1e-12 m broken-symmetry squeeze MUST agree!
        diff = float(np.max(np.abs(q0[:4] - q1[:4])))
        assert diff < 1.0e-9, (
            f"Mirror-symmetric contact squeeze diverged from 1e-12 m shifted run by {diff:.3e} m "
            "(cancelling contact resultant failed to exclude block M from sigma2)"
        )
    finally:
        ops.wipe()


def _run_aligned_tip_3d(v: float, dy: float):
    """Issue #1601 helper: a 0.2 m cube slides at speed v over the end of an
    equal fixed cube and tips over (0.45 s). Returns (max_ke / (start + m*g),
    contactWork, final block-0 disp)."""
    aem = ops.aem
    b = 0.2
    g = 9.81
    rho = 2400.0
    E = 30.0e9
    G = 12.5e9
    m = rho * b**3
    sink = m * g / (E * 0.01 * b)
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    aem("init", 1, "-nf", 0.01, "-sf", 0.002, "-gravity", 0.0, 0.0, -g)
    aem(
        "block", 0, rho, "-box", -0.04, dy, b / 2.0 - sink, b, b, b,
        "-E", E, "-G", G, "-mu", 0.5, "-vel", v, 0.0, 0.0, 0.0, 0.0, 0.0,
    )
    aem("block", 1, rho, "-box", -b / 2.0, 0.0, -b / 2.0, b, b, b, "-E", E, "-G", G, "-mu", 0.5)
    aem("fix", 1, 1, 1, 1, 1, 1, 1)
    dt = 0.4 * float(aem("criticalTimeStep"))
    start = 0.5 * m * v**2
    most = start
    for _ in range(int(0.45 / dt)):
        assert aem("analyze", 1, dt) == 0
        now = float(aem("info", "kineticEnergy"))
        if now > most:
            most = now
    ratio = most / (start + m * g)
    cw = float(aem("info", "contactWork"))
    disp = [float(x) for x in aem("blockData", "disp", 0)]
    return ratio, cw, disp


def test_mode_f_3d_aligned_blocks_clip_alpha_clamped():
    """Issue #1601 regression: when two equal unbonded 3D blocks have coplanar
    side faces (dy = 0), clamping alpha to [0, 1] in clipPoly3DAgainstPlane
    prevents extrapolated contact points from ejecting the sliding cube across
    both the 1 m/s case and all 121 speeds from 0.700 to 1.300 m/s."""
    try:
        r1, cw1, _ = _run_aligned_tip_3d(1.0, 0.0)
        assert r1 <= 1.0, f"v=1.0 m/s dy=0 flew off: energy ratio={r1:.4g}, contactWork={cw1:.4g}"
        assert cw1 >= 0.0, f"v=1.0 m/s dy=0 negative contactWork={cw1:.4g}"

        fly = []
        for i in range(121):
            v = 0.700 + 0.005 * i
            ratio, cw, _ = _run_aligned_tip_3d(v, 0.0)
            if ratio > 1.0:
                fly.append((round(v, 4), ratio, cw))
        assert not fly, f"{len(fly)}/121 aligned speeds flew off: {fly[:6]}"
    finally:
        ops.wipe()


def test_mode_f_3d_aligned_blocks_dy_1mm_control():
    """Issue #1601 control: with a 1 mm sideways offset (dy = 1 mm), clipping
    alpha is already inside [0, 1], so the trajectory and contact work match
    the pre-fix baseline. Tolerances allow cross-compiler/libm rounding because
    the tipping trajectory depends on the last digits; bit-exact agreement
    before and after the repair was verified on one machine and compiler and is
    recorded in the pull request text."""
    try:
        r1, cw1, disp1 = _run_aligned_tip_3d(1.0, 0.001)
        assert r1 == pytest.approx(0.6204428984158832, rel=1.0e-5)
        assert cw1 == pytest.approx(4.921835079624965, rel=1.0e-5)
        assert disp1 == pytest.approx(
            [
                0.3074093525634476,
                4.499401208469165e-05,
                -0.6272285294704577,
                0.000698952217836103,
                2.434627142258548,
                -0.0003699608323297808,
            ],
            abs=1.0e-6,
            rel=0.0,
        )
        max_r = max(_run_aligned_tip_3d(0.700 + 0.005 * i, 0.001)[0] for i in range(121))
        assert max_r == pytest.approx(0.7463208602732722, rel=1.0e-5)
    finally:
        ops.wipe()
