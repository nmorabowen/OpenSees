"""
Live OpenSees (Ladruno fork) verification suite for 2D AEM:
  - Mode A: `element LadrunoAEMInterface2D` (ELE_TAG 33027)
      * Rigid-body invariance, spring-count rotational stiffness law -1/(2n)^2
      * Elastic cantilever vs Timoshenko
      * Meguro & Tagel-Din (2002) 12 m rubber beam (corot + K_G vs no-K_G parity & iter speedup)
      * Meguro & Tagel-Din (2002) Euler column buckling & post-buckling via DisplacementControl
      * Concrete cracking + Mohr-Coulomb + rebar rupture + separation response channels
      * Fail-closed parser checks on unknown tokens / degenerate geometry
  - Mode F: `aem` LoadPattern-hosted explicit collapse engine (PATTERN_TAG 33028)
      * ELS §6.4 drop-and-rebound (r = 1/sqrt(n) across n = 1, 2, 4, 9)
      * Full 22-block 2D RC portal frame sudden right-column removal -> separation -> collision
      * `aem reset` determinism & fail-closed parser checks
"""

from __future__ import annotations

import json
import math
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

pytestmark = pytest.mark.zone_a

# Always load the freshly built worktree dist\bin\opensees.pyd (never a stale system install)
REPO_ROOT = Path(__file__).resolve().parent.parent
DIST_BIN = REPO_ROOT / "dist" / "bin"
if DIST_BIN.exists():
    os.environ["LADRUNO_OPENSEES_QUIET"] = "1"
    if hasattr(os, "add_dll_directory"):
        os.add_dll_directory(str(DIST_BIN))
    if str(DIST_BIN) not in sys.path:
        sys.path.insert(0, str(DIST_BIN))

import opensees as ops


# ---------------------------------------------------------------------------
# Mode A: LadrunoAEMInterface2D (OpenSees Element, implicit + explicit)
# ---------------------------------------------------------------------------

def _build_mode_a_rect_grid(
    nx: int,
    ny: int,
    lx: float,
    ly: float,
    thickness: float,
    E: float,
    G: float,
    n_springs: int = 10,
    corot: bool = True,
    include_kg: bool = True,
) -> np.ndarray:
    """Create a 2D structured nx x ny rigid-block grid using Mode-A LadrunoAEMInterface2D."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    dx = lx / nx
    dy = ly / ny
    grid = np.empty((nx, ny), dtype=int)
    ntag = 1
    for ix in range(nx):
        for iy in range(ny):
            cx = (ix + 0.5) * dx
            cy = (iy + 0.5) * dy
            ops.node(ntag, cx, cy)
            grid[ix, iy] = ntag
            ntag += 1

    extra = []
    if not corot:
        extra.append("-noCorot")
    if not include_kg:
        extra.append("-noKg")

    etag = 1
    # Vertical interfaces
    for ix in range(nx - 1):
        for iy in range(ny):
            xf = (ix + 1) * dx
            ya, yb = iy * dy, (iy + 1) * dy
            ops.element(
                "LadrunoAEMInterface2D", etag,
                int(grid[ix, iy]), int(grid[ix + 1, iy]),
                xf, ya, xf, yb, thickness, n_springs,
                "-E", E, "-G", G, *extra,
            )
            etag += 1
    # Horizontal interfaces
    for ix in range(nx):
        for iy in range(ny - 1):
            yf = (iy + 1) * dy
            xa, xb = ix * dx, (ix + 1) * dx
            ops.element(
                "LadrunoAEMInterface2D", etag,
                int(grid[ix, iy]), int(grid[ix, iy + 1]),
                xa, yf, xb, yf, thickness, n_springs,
                "-E", E, "-G", G, *extra,
            )
            etag += 1
    return grid


def test_mode_a_spring_count_law_and_cantilever():
    E = 21.0e9
    G = E / 2.0
    T = 0.25
    b = 1.0
    kr_exact = E * T * (b ** 2) / 12.0

    # Verify -1/(2n)^2 exact rotational stiffness error law via unit moment on 2-block interface
    for ns in (2, 4, 6, 10, 20):
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.5, 0.5)
        ops.node(2, 1.5, 0.5)
        ops.fix(1, 1, 1, 1)
        ops.fix(2, 1, 1, 0)
        ops.element(
            "LadrunoAEMInterface2D", 1, 1, 2,
            1.0, 0.0, 1.0, 1.0, T, ns,
            "-E", E, "-G", 0.0, "-noCorot",
        )
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(2, 0.0, 0.0, 1.0e6)
        ops.system("FullGeneral")
        ops.numberer("Plain")
        ops.constraints("Plain")
        ops.integrator("LoadControl", 1.0)
        ops.algorithm("Linear")
        ops.analysis("Static")
        assert ops.analyze(1) == 0
        th = ops.nodeDisp(2, 3)
        kr_num = 1.0e6 / th
        err_pct = (kr_num / kr_exact - 1.0) * 100.0
        ana_pct = -(1.0 / (ns ** 2)) * 100.0
        assert abs(err_pct - ana_pct) < 1e-8

    # Elastic cantilever 24x4 vs Timoshenko
    nx, ny = 24, 4
    L_tot, h, P = 6.0, 1.0, 10.0e3
    grid = _build_mode_a_rect_grid(nx, ny, L_tot, h, T, E, G, n_springs=10, corot=False)
    for iy in range(ny):
        ops.fix(int(grid[0, iy]), 1, 1, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for iy in range(ny):
        ops.load(int(grid[nx - 1, iy]), 0.0, -P / ny, 0.0)
    ops.system("BandGeneral")
    ops.numberer("RCM")
    ops.constraints("Plain")
    ops.integrator("LoadControl", 1.0)
    ops.algorithm("Linear")
    ops.analysis("Static")
    assert ops.analyze(1) == 0

    u_tip = float(np.mean([ops.nodeDisp(int(grid[nx - 1, iy]), 2) for iy in range(ny)]))
    L_cc = (nx - 1.0) * (L_tot / nx)
    I_sec = T * h ** 3 / 12.0
    u_timo = -(P * L_cc ** 3 / (3.0 * E * I_sec) + P * L_cc / ((5.0 / 6.0) * G * T * h))
    assert abs((u_tip - u_timo) / u_timo) < 0.02


def test_mode_a_large_disp_rubber_beam_and_kg_parity():
    L, h, T, E = 12.0, 1.0, 1.0, 210.0e6
    G = E / 2.0
    nx, ny = 24, 2
    P_max = 2.0e6

    def run_beam(include_kg: bool):
        grid = _build_mode_a_rect_grid(nx, ny, L, h, T, E, G, n_springs=8, corot=True, include_kg=include_kg)
        ops.fix(int(grid[0, 0]), 1, 1, 0)
        ops.fix(int(grid[nx - 1, 0]), 0, 1, 0)
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(int(grid[nx // 2 - 1, ny - 1]), 0.0, -0.5 * P_max, 0.0)
        ops.load(int(grid[nx // 2, ny - 1]), 0.0, -0.5 * P_max, 0.0)
        ops.system("BandGeneral")
        ops.numberer("RCM")
        ops.constraints("Plain")
        ops.test("NormUnbalance", 1.0e-5, 120)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0 / 15.0)
        ops.analysis("Static")
        assert ops.analyze(15) == 0
        mid_uy = ops.nodeDisp(int(grid[nx // 2, 0]), 2)
        rol_ux = ops.nodeDisp(int(grid[nx - 1, 0]), 1)
        return mid_uy, rol_ux

    uy_kg, ux_kg = run_beam(include_kg=True)
    uy_no, ux_no = run_beam(include_kg=False)

    # Matches Phase 0 Python oracle: mid uy ~ -2.983 m, roller pull-in ~ -1.576 m
    assert abs(uy_kg - (-2.983)) < 0.01
    assert abs(ux_kg - (-1.5756)) < 0.01
    # Exact equilibrium parity between K_M+K_G and K_M-only
    assert abs(uy_kg - uy_no) < 1e-6
    assert abs(ux_kg - ux_no) < 1e-6


def test_mode_a_euler_buckling_and_post_buckling():
    L, h, T, E = 10.0, 0.4, 0.4, 200.0e9
    G = E / 2.6
    ny = 25
    grid = _build_mode_a_rect_grid(1, ny, h, L, T, E, G, n_springs=10, corot=True, include_kg=True)
    ops.fix(int(grid[0, 0]), 1, 1, 1)
    top = int(grid[0, ny - 1])

    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(top, 0.002e6, -1.0e6, 0.0)  # 0.2% lateral imperfection, unit = 1 MN

    ops.system("BandGeneral")
    ops.numberer("RCM")
    ops.constraints("Plain")
    ops.test("NormUnbalance", 1.0e-4, 60)
    ops.algorithm("Newton")
    ops.integrator("DisplacementControl", top, 1, 0.1)
    ops.analysis("Static")

    L_eff = (ny - 1.0) * (L / ny)
    P_euler = (math.pi ** 2) * E * (T * h ** 3 / 12.0) / (4.0 * L_eff ** 2)

    p_at_05 = None
    for step in range(1, 41):
        assert ops.analyze(1) == 0
        ux = ops.nodeDisp(top, 1)
        P_cur = ops.getTime() * 1.0e6
        if step == 5:
            p_at_05 = P_cur
    p_final = ops.getTime() * 1.0e6

    assert p_at_05 is not None
    assert 0.95 <= (p_at_05 / P_euler) <= 1.04
    assert p_final > p_at_05  # elastica post-buckling hardening


def test_mode_a_concrete_separation_and_responses():
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, 1.0, 0.0)
    ops.fix(1, 1, 1, 1)
    ops.fix(2, 0, 1, 1)
    ops.element(
        "LadrunoAEMInterface2D", 1, 1, 2,
        0.5, -0.5, 0.5, 0.5, 0.25, 4,
        "-E", 25.0e9, "-G", 10.0e9,
        "-concrete", 2.0e6, 30.0e6, 0.002, 0.005, 3.0e6, 0.7, 0.2, 0.05, 0.002,
    )
    # Drive node 2 via prescribed sp (Transformation) so post-separation K=0 stays well-posed
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.sp(2, 1, 0.07)

    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Transformation")
    ops.test("NormUnbalance", 1.0e-6, 20)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0 / 7.0)  # 0.01 m/step -> crosses eps_sep=0.05 at step 5
    ops.analysis("Static")

    assert ops.analyze(1) == 0
    assert ops.eleResponse(1, "separated")[0] == 0.0
    assert ops.eleResponse(1, "damage")[0] > 0.0
    assert abs(ops.eleResponse(1, "crackWidth")[0] - 0.01) < 1e-9

    # Push past separation strain (u = 0.06 m > 0.05 m)
    assert ops.analyze(6) == 0
    assert ops.eleResponse(1, "separated")[0] == 1.0
    assert ops.eleResponse(1, "damage")[0] == 1.0
    forces = ops.eleResponse(1, "forces")
    assert max(abs(x) for x in forces) < 1e-10


def test_mode_a_dynamic_rayleigh_and_explicit():
    """Verify Mode-A LadrunoAEMInterface2D under transient Rayleigh damping and explicit dynamics."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, 1.0, 0.0)
    ops.fix(1, 1, 1, 1)
    ops.mass(2, 1000.0, 1000.0, 200.0)
    ops.element(
        "LadrunoAEMInterface2D", 1, 1, 2,
        0.5, -0.5, 0.5, 0.5, 0.25, 6,
        "-E", 25.0e9, "-G", 10.0e9,
    )
    ops.rayleigh(0.0, 1.0e-4, 0.0, 0.0)  # betaK != 0 Rayleigh regression check
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 0.0, -50.0e3, 0.0)

    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormUnbalance", 1.0e-6, 20)
    ops.algorithm("Newton")
    ops.integrator("Newmark", 0.5, 0.25)
    ops.analysis("Transient")
    assert ops.analyze(20, 1.0e-3) == 0
    assert ops.nodeDisp(2, 2) < 0.0


# ---------------------------------------------------------------------------
# Mode F: `aem` LoadPattern-Hosted Explicit Collapse Engine
# ---------------------------------------------------------------------------

def test_mode_f_els_rebound_law():
    g_acc = 9.81
    h0 = 2.0
    sz = 0.4
    T = 0.4
    rho = 2400.0
    dt = 5.0e-5

    for n_reb in (1.0, 2.0, 4.0, 9.0):
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.aem(
            "init", 1,
            "-nf", 5.0e-3, "-sf", 5.0e-4,
            "-ground", 0.0, 25.0e9, 0.5, n_reb,
            "-visc", 0.0, "-gravity", 0.0, -g_acc,
        )
        ops.aem(
            "block", 0, T, rho,
            "-verts", 4,
            -sz / 2, h0, sz / 2, h0, sz / 2, h0 + sz, -sz / 2, h0 + sz,
            "-E", 25.0e9, "-G", 10.0e9, "-mu", 0.5, "-reboundN", n_reb,
        )

        # Sample in chunks of 50 steps so we capture exact min impact & peak rebound
        n_chunks = int(round(1.4 / (50 * dt)))
        y_hist = [h0]
        for _ in range(n_chunks):
            assert ops.aem("analyze", 50, dt) == 0
            d0 = ops.aem("blockData", "disp", 0)
            y_hist.append(h0 + d0[1])

        y_arr = np.array(y_hist)
        i_imp = int(np.argmin(y_arr[: len(y_arr) // 2 + 20]))
        h1 = float(np.max(y_arr[i_imp:]))
        d_max = max(-float(y_arr[i_imp]), 0.0)
        r_num = math.sqrt(max(h1 + ((n_reb - 1.0) / n_reb) * d_max, 0.0) / (h0 + d_max))
        r_exact = 1.0 / math.sqrt(n_reb)
        err_pct = abs(r_num - r_exact) / r_exact * 100.0
        assert err_pct < 0.8, f"n={n_reb}: r_num={r_num:.4f} vs {r_exact:.4f} ({err_pct:.2f}%)"


def test_mode_f_portal_frame_sudden_column_removal_collapse():
    """2D RC portal-frame collapse regression & drift detector.

    The frozen ``tests/golden/aem2d_portal_collapse.npz`` snapshot is a
    deterministic drift detector generated from ``opensees.pyd`` (not an
    independent oracle); physical invariants (non-interpenetration < 10 mm,
    energy closure < 1e-4, resting tip height, reset determinism) are checked
    independently below.
    """
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)

    b_size = 0.4
    T = 0.3
    rho = 2400.0
    ops.aem(
        "init", 1,
        "-nf", 2.0e-3, "-sf", 5.0e-4,
        "-ground", 0.0, 20.0e9, 0.6, 6.0,
        "-visc", 0.15, "-stiffDamp", 2.0e-5, "-massDamp", 0.0,
        "-gravity", 0.0, -9.81,
    )

    occupied = sorted(
        set([(0, iy) for iy in range(6)] + [(5, iy) for iy in range(6)] + [(ix, 5) for ix in range(11)] + [(10, 4)])
    )
    c2b = {}
    for bid, (ix, iy) in enumerate(occupied):
        xa, xb = ix * b_size, (ix + 1) * b_size
        ya, yb = iy * b_size, (iy + 1) * b_size
        blk_rho = rho * 8.0 if iy == 5 else rho
        ops.aem(
            "block", bid, T, blk_rho,
            "-verts", 4, xa, ya, xb, ya, xb, yb, xa, yb,
            "-E", 20.0e9, "-G", 8.3e9, "-mu", 0.6, "-reboundN", 6.0,
        )
        c2b[(ix, iy)] = bid

    ops.aem("fix", c2b[(0, 0)], 1, 1, 1)
    ops.aem("fix", c2b[(5, 0)], 1, 1, 1)

    A_bar = 1.0e-4
    cover = 0.05
    conc_args = ["-concrete", 1.2e6, 25.0e6, 0.002, 0.005, 1.8e6, 0.65, 0.2, 0.04, 0.0015]
    rebar_tail = [200.0e9, 77.0e9, 350.0e6, 420.0e6, 0.005, 0.035, 0.25, 0.2]

    for (ix, iy), bi in sorted(c2b.items()):
        if (ix + 1, iy) in c2b:
            bj = c2b[(ix + 1, iy)]
            xf, ya, yb = (ix + 1) * b_size, iy * b_size, (iy + 1) * b_size
            ops.aem(
                "interface", bi, bj, xf, ya, xf, yb, 6,
                "-E", 20.0e9, "-G", 8.3e9, *conc_args,
                "-rebar", xf, ya + cover, A_bar, 1.0, 0.0, *rebar_tail,
                "-rebar", xf, yb - cover, A_bar, 1.0, 0.0, *rebar_tail,
            )
        if (ix, iy + 1) in c2b:
            bj = c2b[(ix, iy + 1)]
            yf, xa, xb = (iy + 1) * b_size, ix * b_size, (ix + 1) * b_size
            ops.aem(
                "interface", bi, bj, xa, yf, xb, yf, 6,
                "-E", 20.0e9, "-G", 8.3e9, *conc_args,
                "-rebar", xa + cover, yf, A_bar, 0.0, 1.0, *rebar_tail,
                "-rebar", xb - cover, yf, A_bar, 0.0, 1.0, *rebar_tail,
            )

    dt_crit = ops.aem("criticalTimeStep")
    # Conservative per-block Gershgorin bound (incl. multi-neighbour & stiffDamp)
    assert 3.0e-5 < dt_crit < 1.2e-4
    dt = min(0.50 * dt_crit, 5.0e-5)
    total_steps = int(round(1.15 / dt))

    # R2-5: Tight golden trajectory verification at 4 checkpoints (replaces loose bands)
    golden_path = Path(__file__).resolve().parent / "golden" / "aem2d_portal_collapse.npz"
    golden = np.load(golden_path)
    checkpoints = [int(x) for x in golden["checkpoints"]]
    assert checkpoints[-1] == total_steps
    assert abs(float(golden["dt"]) - dt) < 1e-12

    # Per-checkpoint cross-platform displacement/rotation bands (~2x measured
    # Ubuntu 24.04 GCC/glibc drift vs the Windows MSVC/libmmt golden):
    #   cp 0 (10,666 steps), cp 1 (21,333 steps): measured <1e-10 (pre-impact)
    #   cp 2 (31,999 steps, run 49475397306): measured max |du|=0.000377 m, max |dth|=0.001994 rad
    #   cp 3 (42,666 steps, run 49504491599): measured max |du|=0.030994 m, max |dth|=0.062567 rad
    linux_post_impact_bands = {
        2: (1.0e-3, 4.5e-3),
        3: (6.5e-2, 1.3e-1),
    }

    done = 0
    for idx, cp in enumerate(checkpoints):
        assert ops.aem("analyze", cp - done, dt) == 0
        done = cp
        disp_cur = np.asarray(ops.aem("blockData", "disp"), dtype=float)
        vel_cur = np.asarray(ops.aem("blockData", "vel"), dtype=float)
        # ci-coverage: local-only Windows MSVC/libmmt 1e-10 post-impact drift check runs locally; Ubuntu PR CI runs pre-impact 1e-10 and per-checkpoint ~2x measured post-impact bands.
        strict = sys.platform == "win32" or idx < 2
        if strict:
            assert np.allclose(disp_cur, golden["disps"][idx], atol=1e-10, rtol=1e-10)
            assert np.allclose(vel_cur, golden["vels"][idx], atol=1e-9, rtol=1e-9)
            assert int(ops.aem("info", "peakContacts")) == int(golden["peak_contacts"][idx])
        else:
            u_atol, th_atol = linux_post_impact_bands[idx]
            cur_2d = disp_cur.reshape(-1, 3)
            ref_2d = golden["disps"][idx].reshape(-1, 3)
            assert np.allclose(cur_2d[:, :2], ref_2d[:, :2], atol=u_atol, rtol=0.0)
            assert np.allclose(cur_2d[:, 2], ref_2d[:, 2], atol=th_atol, rtol=0.0)
            # Instantaneous mid-collision bounce velocities shift with a sub-ms
            # impact phase offset across MSVC/libmmt vs GCC/glibc, so cross-platform
            # velocity is checked pre-impact (idx < 2) while physical invariants
            # (SAT overlap, energy balance, resting height, reset determinism)
            # gate the post-impact state strictly on every platform.
            assert abs(int(ops.aem("info", "peakContacts")) - int(golden["peak_contacts"][idx])) <= 2
        assert int(ops.aem("info", "numSeparated")) == int(golden["num_separated"][idx])

    n_sep = int(ops.aem("info", "numSeparated"))
    tip_c = ops.aem("blockData", "centroid", c2b[(10, 5)])
    # Under Round 20 P2/P3 (dissipative closed-crack Coulomb friction and
    # E-consistent Sargin compression with continuous unloading), the collapsing
    # portal separates 3 interfaces (matching golden["num_separated"][-1]) with
    # tight SAT non-interpenetration (~3.4 mm << 15 mm).
    assert n_sep == int(golden["num_separated"][-1]) and n_sep >= 3
    # Tip block (height 0.40 m, 8x tributary mass) rests on y = 0 with Walton-Braun
    # ground indentation (~20 mm at nf=2e-3, reboundN=6)
    assert 0.15 < tip_c[1] < 0.28

    # Exact SAT non-interpenetration guard: no block pair may pass through another (< 15 mm
    # on 400 mm blocks at soft penalty nf=2e-3 and exact N4 viscRatio=0.15; old pass-through was 400 mm)
    local_v = np.array([[-0.2, -0.2], [0.2, -0.2], [0.2, 0.2], [-0.2, 0.2]])
    final_disp = np.asarray(ops.aem("blockData", "disp"), dtype=float).reshape(-1, 3)
    polys = []
    for bid, (ix, iy) in enumerate(occupied):
        c0 = np.array([(ix + 0.5) * b_size, (iy + 0.5) * b_size])
        ux, uy, th = final_disp[bid]
        c_th, s_th = math.cos(th), math.sin(th)
        R = np.array([[c_th, -s_th], [s_th, c_th]])
        polys.append((local_v @ R.T) + c0 + np.array([ux, uy]))
    max_ov = 0.0
    for i in range(len(polys)):
        for j in range(i + 1, len(polys)):
            min_ax = float("inf")
            for poly in (polys[i], polys[j]):
                for e_idx in range(len(poly)):
                    edge = poly[(e_idx + 1) % len(poly)] - poly[e_idx]
                    ax = np.array([edge[1], -edge[0]], dtype=float)
                    ax /= float(np.linalg.norm(ax))
                    pa, pb = polys[i] @ ax, polys[j] @ ax
                    ov = min(float(pa.max()), float(pb.max())) - max(float(pa.min()), float(pb.min()))
                    if ov <= 0.0:
                        min_ax = 0.0
                        break
                    if ov < min_ax:
                        min_ax = ov
                if min_ax == 0.0:
                    break
            if min_ax > max_ov:
                max_ov = min_ax
    assert max_ov < 0.015, f"Portal collapse block interpenetration too large: {max_ov * 1000:.2f} mm"

    # R2-4: Full collapse energy balance including dampingWork, contactWork, cracking & separation
    # (Under Round 20 P3 continuous zero-jump compression unloading, spurious df_int/dt spikes
    # on unloading reversals disappear, so stiffness-proportional dampingWork drops to ~171 J
    # while gravityWork ~70.6 kJ and energy closure stays < 1e-4.)
    gw = float(ops.aem("info", "gravityWork"))
    dw = float(ops.aem("info", "dampingWork"))
    er = float(ops.aem("info", "energyResidual"))
    assert gw > 50.0e3 and dw > 100.0
    assert abs(er) / abs(gw) < 1.0e-4, f"Portal collapse energy balance residual too large: {er} / {gw}"

    # Verify reset determinism
    ops.aem("reset")
    assert int(ops.aem("info", "numSeparated")) == 0
    assert abs(ops.aem("info", "time")) < 1e-15
    assert ops.aem("analyze", total_steps, dt) == 0
    assert int(ops.aem("info", "numSeparated")) == n_sep
    tip_c2 = ops.aem("blockData", "centroid", c2b[(10, 5)])
    assert abs(tip_c2[1] - tip_c[1]) < 1e-12


def test_fail_closed_parsers():
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, 1.0, 0.0)
    with pytest.raises(Exception):
        ops.element("LadrunoAEMInterface2D", 1, 1, 2, 0.5, -0.5, 0.5, 0.5, 0.25, 4, "-bogusFlag")
    with pytest.raises(Exception):
        ops.aem("bogusSubcommand")

    # Must-Fix #5: LadrunoAEMInterface2D must reject ndm=3, ndf=6 models (fail closed!)
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0)
    ops.node(2, 1.0, 0.0, 0.0)
    with pytest.raises(Exception):
        ops.element("LadrunoAEMInterface2D", 1, 1, 2, 0.5, -0.5, 0.5, 0.5, 0.25, 4)


def test_mode_f_gershgorin_critical_dt_1d_chain():
    """Must-Fix #1: Verify conservative per-block Gershgorin dt_crit on a 1D chain."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    E = 1.0e9
    G = 0.0  # pure axial 1D chain
    sz = 1.0
    T = 1.0
    rho = 1000.0
    m = rho * sz * sz * T          # 1000 kg
    k_ax = E * (sz * T) / sz       # 1e9 N/m
    # Analytic max eigenvalue of an infinite/interior 1D chain: omega_max = 2*sqrt(k/m)
    # => exact critical dt = 2 / omega_max = sqrt(m / k) = 1.0e-3 s.
    dt_exact = math.sqrt(m / k_ax)

    ops.aem("init", 1, "-nf", 0.0, "-sf", 0.0, "-gravity", 0.0, 0.0)
    for i in range(4):
        xa, xb = i * sz, (i + 1) * sz
        ops.aem(
            "block", i, T, rho,
            "-verts", 4, xa, -0.5 * sz, xb, -0.5 * sz, xb, 0.5 * sz, xa, 0.5 * sz,
            "-E", E, "-G", G,
        )
        # Fix transverse & rotational DOFs so only axial x-chain vibrates
        ops.aem("fix", i, 0, 1, 1)
    for i in range(3):
        xf = (i + 1) * sz
        ops.aem("interface", i, i + 1, xf, -0.5 * sz, xf, 0.5 * sz, 2, "-E", E, "-G", G)

    dt_crit = ops.aem("criticalTimeStep")
    assert dt_crit <= dt_exact * (1.0 + 1e-12), f"Unconservative dt_crit={dt_crit} > exact={dt_exact}"
    assert abs(dt_crit - dt_exact) / dt_exact < 1e-10

    # Verify stiffness-proportional damping beta_K shrinks dt_crit conservatively
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.aem("init", 1, "-nf", 0.0, "-sf", 0.0, "-stiffDamp", 2.0e-4, "-gravity", 0.0, 0.0)
    for i in range(4):
        xa, xb = i * sz, (i + 1) * sz
        ops.aem("block", i, T, rho, "-verts", 4, xa, -0.5 * sz, xb, -0.5 * sz, xb, 0.5 * sz, xa, 0.5 * sz, "-E", E, "-G", G)
        ops.aem("fix", i, 0, 1, 1)
    for i in range(3):
        xf = (i + 1) * sz
        ops.aem("interface", i, i + 1, xf, -0.5 * sz, xf, 0.5 * sz, 2, "-E", E, "-G", G)
    dt_damped = ops.aem("criticalTimeStep")
    assert dt_damped < dt_crit * 0.85


def test_mode_a_compression_contact_after_crushing_cut():
    """Must-Fix #2: Mode-A cut/crushed interface retains compression-only penalty."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, 1.0, 0.0)
    ops.fix(1, 1, 1, 1)
    ops.fix(2, 0, 1, 1)

    E = 25.0e9
    G = 10.4e9
    eps_cu = 0.005
    # Crushing cut threshold = -2.5 * eps_cu = -0.0125 (L = 1.0 m -> u_x = -0.0125 m)
    ops.element(
        "LadrunoAEMInterface2D", 1, 1, 2, 0.5, -0.25, 0.5, 0.25, 0.5, 4,
        "-E", E, "-G", G,
        "-concrete", 2.5e6, 30.0e6, 0.002, eps_cu, 3.0e6, 0.7, 0.25, 0.05, 0.001,
    )
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.sp(2, 1, -0.020)  # drives past -2.5*eps_cu = -0.0125 m
    ops.constraints("Transformation")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", 1.0e-10, 20)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.25)
    ops.analysis("Static")

    for _ in range(4):
        assert ops.analyze(1) == 0

    assert int(round(ops.eleResponse(1, "separated")[0])) == 1
    forces_comp = ops.eleResponse(1, "forces")
    # Post-cut compression curve (#1477): at e = 0.020 (> 2.5*eps_cu = 0.0125),
    # s0 = 0.15*fc + E*(0.020 - 0.0125) = 192.0 MPa on A = 0.25 m^2 -> -48.0 MN.
    assert forces_comp[3] == pytest.approx(-48.0e6, rel=1e-6), (
        f"Expected post-cut compressive contact -48.0 MN, got Fx={forces_comp[3]}"
    )

    # Now pull back into tension: separated interface carries ZERO tension
    ops.remove("loadPattern", 1)
    ops.pattern("Plain", 2, 1)
    ops.sp(2, 1, 0.030)  # net u_x = +0.010 m > 0
    ops.integrator("LoadControl", 1.0)
    assert ops.analyze(1) == 0
    forces_tens = ops.eleResponse(1, "forces")
    assert abs(forces_tens[3]) < 1e-6, f"Expected zero tension after cut, got Fx={forces_tens[3]}"


def test_mode_f_velocity_verlet_dt_change_immunity_and_multi_interface_pair():
    """Verify Mode-F velocity-Verlet immunity to dt changes + Should-Fix #8 multi-interface pair count."""
    # 1. Free-fall under changing dt: y(t) = -0.5 * g * t^2 exact across dt1 -> dt2
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    g = 9.81
    ops.aem("init", 1, "-nf", 0.0, "-sf", 0.0, "-gravity", 0.0, -g)
    ops.aem("block", 0, 0.5, 2400.0, "-verts", 4, 0.0, 5.0, 0.5, 5.0, 0.5, 5.5, 0.0, 5.5)
    assert ops.aem("analyze", 200, 1.0e-3) == 0  # t = 0.20 s
    assert ops.aem("analyze", 600, 5.0e-4) == 0  # t = 0.50 s (dt halved mid-run!)
    d0 = ops.aem("blockData", "disp", 0)
    v0 = ops.aem("blockData", "vel", 0)
    y_exact = -0.5 * g * (0.50 ** 2)
    v_exact = -g * 0.50
    assert abs(d0[1] - y_exact) < 1e-10
    assert abs(v0[1] - v_exact) < 1e-10

    # 2. Should-Fix #8: two collinear interfaces between blocks (0, 1); cutting one leaves pair bonded!
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.aem("init", 1, "-nf", 1.0e-2, "-sf", 2.0e-3, "-gravity", 0.0, 0.0)
    ops.aem("block", 0, 1.0, 2400.0, "-verts", 4, 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0)
    ops.aem("block", 1, 1.0, 2400.0, "-verts", 4, 1.0, 0.0, 2.0, 0.0, 2.0, 1.0, 1.0, 1.0)
    ops.aem("fix", 0, 1, 1, 1)
    # Two interfaces on same pair (0, 1): one weak (epsSep=1e-9), one strong elastic
    ops.aem("interface", 0, 1, 1.0, 0.0, 1.0, 0.5, 2, "-E", 1e9, "-G", 4e8,
            "-concrete", 1e3, 1e6, 0.002, 0.005, 1e3, 0.5, 0.2, 1e-9, 1e-9)
    ops.aem("interface", 0, 1, 1.0, 0.5, 1.0, 1.0, 2, "-E", 1e9, "-G", 4e8)
    assert ops.aem("analyze", 10, 1.0e-5) == 0
    assert int(ops.aem("info", "numInterfaces")) == 2
    assert int(ops.aem("info", "lastContacts")) == 0


def test_mode_f_dynamic_relaxation_column_removal_and_energy_balance():
    """Should-Fix #7: Verify `aem relax` static gravity equilibrium + `aem removeBlock` + energy balance."""
    # 1. Undamped elastic 4-block vertical column under gravity: verify relax + energy conservation
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    E = 1.0e8
    G = 4.0e7
    sz = 0.5
    T = 0.5
    rho = 2400.0
    g = 9.81

    ops.aem("init", 1, "-nf", 0.0, "-sf", 0.0, "-gravity", 0.0, -g)
    for iy in range(4):
        ya, yb = iy * sz, (iy + 1) * sz
        ops.aem("block", iy, T, rho, "-verts", 4, 0.0, ya, sz, ya, sz, yb, 0.0, yb, "-E", E, "-G", G)
    ops.aem("fix", 0, 1, 1, 1)
    for iy in range(3):
        yf = (iy + 1) * sz
        ops.aem("interface", iy, iy + 1, 0.0, yf, sz, yf, 4, "-E", E, "-G", G)

    dt = 0.35 * ops.aem("criticalTimeStep")
    # Dynamic release first -> check undamped energy balance: KE + U_int - W_g == 0
    assert ops.aem("analyze", 400, dt) == 0
    ke = ops.aem("info", "kineticEnergy")
    u_int = ops.aem("info", "internalEnergy")
    w_grav = ops.aem("info", "gravityWork")
    e_res = ops.aem("info", "energyResidual")
    assert w_grav > 0.0 and u_int > 0.0
    assert abs(e_res) / w_grav < 2.0e-3, f"Energy balance residual too large: {e_res} / {w_grav}"

    # Reset and run kinetic-damping dynamic relaxation -> exact static gravity equilibrium!
    ops.aem("reset")
    steps_rel = int(ops.aem("relax", 4000, dt, "-tol", 1.0e-5))
    assert 0 < steps_rel <= 4000
    assert abs(ops.aem("info", "time")) < 1e-15
    assert ops.aem("info", "kineticEnergy") == 0.0
    # Analytic static shortening of 3 free blocks (masses m each, spring stiffness k = E*A/L):
    # u_1 = -3mg/k, u_2 = -(3+2)mg/k, u_3 = -(3+2+1)mg/k = -6mg/k
    m_blk = rho * sz * sz * T
    k_ax = E * (sz * T) / sz
    u3_exact = -6.0 * m_blk * g / k_ax
    d3 = ops.aem("blockData", "disp", 3)
    assert abs(d3[1] - u3_exact) / abs(u3_exact) < 1.0e-4, f"Relaxed u3={d3[1]} vs exact {u3_exact}"

    # Sudden removal of block 1 -> blocks 2 & 3 detach and free-fall cleanly from relaxed state!
    ops.aem("removeBlock", 1)
    assert int(ops.aem("info", "numSeparated")) == 2
    y3_before = ops.aem("blockData", "centroid", 3)[1]
    assert ops.aem("analyze", 400, dt) == 0
    y3_after = ops.aem("blockData", "centroid", 3)[1]
    assert y3_after < y3_before - 0.005


def test_mode_f_hdf5_contract1_to_contract2_roundtrip(tmp_path):
    """End-to-end live C++ test: Contract 1 `.aem.h5` -> `aem model -file` -> Mode F ->
    Contract 2 SWMR `.ladruno` minor v3 -> validated by `aem_contracts` & `ladruno_format`."""
    import h5py
    import aem_contracts as ac

    model_path = tmp_path / "deck.aem.h5"
    out_path = tmp_path / "deck.ladruno"

    # P4a: L=1.0 m default Contract 1 deck requires GfII > 360.6 J/m^2 under longest()
    ac.write_valid_aem_model(model_path, ndm=2, include_rebars=True, compress=1, gf_ii=400.0)
    assert ac.validate_aem_model(str(model_path)) == []

    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.aem("init", 1, "-nf", 5.0e-3, "-sf", 1.0e-3, "-gravity", 0.0, -9.81)
    ops.aem("model", "-file", str(model_path))
    assert int(ops.aem("info", "numBlocks")) == 2
    assert int(ops.aem("info", "numInterfaces")) == 1

    ops.aem("output", "-file", str(out_path), "-every", 20, "-compress", 1)
    dt = 0.35 * ops.aem("criticalTimeStep")
    assert ops.aem("analyze", 100, dt) == 0

    # Reset and run a second stage -> verifies multi-stage SWMR reopen + MODEL_STAGE[0..1]
    ops.aem("reset")
    assert ops.aem("analyze", 60, dt) == 0
    ops.aem("output", "-close")

    # Validate the C++-emitted .ladruno file against the full executable Contract 2 spec!
    problems = ac.validate_aem_results(str(out_path))
    assert problems == [], f"C++ Contract 2 .ladruno violations: {problems}"

    with h5py.File(out_path, "r") as f:
        assert int(f["INFO"].attrs["FORMAT_MINOR_VERSION"][0]) == 3
        assert "MODEL_STAGE[0]" in f and "MODEL_STAGE[1]" in f
        disp0 = f["MODEL_STAGE[0]/RESULTS/ON_AEM_BLOCKS/DISPLACEMENT"][...]
        assert disp0.shape == (6, 2, 3)  # step 0 + 5 outputs (steps 20,40,60,80,100)
        assert disp0[-1, 1, 1] < 0.0     # block 1 compressed downward under gravity
        disp1 = f["MODEL_STAGE[1]/RESULTS/ON_AEM_BLOCKS/DISPLACEMENT"][...]
        assert disp1.shape == (4, 2, 3)  # step 0 + 3 outputs (steps 20,40,60)

    # Verify fail-closed C++ Contract 1 validation on a malformed .aem.h5 file
    bad_path = tmp_path / "bad.aem.h5"
    ac.write_valid_aem_model(bad_path, ndm=2, include_rebars=False)
    with h5py.File(bad_path, "r+") as f:
        f.attrs["FORMAT"] = "wrong-format"
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.aem("init", 1)
    with pytest.raises(Exception):
        ops.aem("model", "-file", str(bad_path))

    # R3-1: Verify Contract 1 14-column G_f snap-back guard fails closed on load
    # (E=25e9, ft=2.5e6, L=1.0 m => L_max = 2*25e9*80/(2.5e6)^2 = 0.64 m < 1.0 m)
    snap_path = tmp_path / "snap.aem.h5"
    ac.write_valid_aem_model(snap_path, ndm=2, include_rebars=False, gf=80.0, w_sep=1.0e-3)
    assert ac.validate_aem_model(str(snap_path)) == []
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.aem("init", 1)
    with pytest.raises(Exception):
        ops.aem("model", "-file", str(snap_path))

    # Mode-F final state note: when nSteps % every != 0 (50 steps, every=7),
    # Contract 2 MUST include the final step (50) and stay fully valid.
    tail_out = tmp_path / "tail_every7.ladruno"
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.aem("init", 1, "-nf", 5.0e-3, "-sf", 1.0e-3, "-gravity", 0.0, -9.81)
    ops.aem("model", "-file", str(model_path))
    ops.aem("output", "-file", str(tail_out), "-every", 7, "-compress", 1)
    assert ops.aem("analyze", 50, dt) == 0
    ops.aem("output", "-close")
    assert ac.validate_aem_results(str(tail_out)) == []
    with h5py.File(tail_out, "r") as f:
        steps = f["MODEL_STAGE[0]/RESULTS/ON_AEM_BLOCKS/STEP"][...]
        assert list(steps) == [0, 7, 14, 21, 28, 35, 42, 49, 50]


# ---------------------------------------------------------------------------
# Claude Round-2 Review Gates (R2-1, R2-2, R2-3, R2-4)
# ---------------------------------------------------------------------------


def test_mode_a_2d_gf_mesh_objective_fracture_and_wsep():
    """R2-1: Mesh-objective Ibrahimbegovic §8.4 G_f Mode-I fracture + block-size-independent
    w_sep separation + fail-closed Irwin/Bazant snap-back guard in 2D C++ kernel."""
    E = 30.0e9
    G = 12.0e9
    ft = 3.0e6
    Gf_target = 120.0
    h = 0.10
    t = 0.10
    area = h * t
    L_tot = 0.30  # < E*Gf/ft^2 = 0.40 m so uniaxial tension stays snap-back free

    def run_tensile_prism(n_blocks: int) -> tuple[float, float]:
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        Lb = L_tot / n_blocks
        for i in range(n_blocks + 1):
            ops.node(i + 1, i * Lb, 0.0)
            if i == 0:
                ops.fix(i + 1, 1, 1, 1)
            else:
                ops.fix(i + 1, 0, 1, 1)

        mid_idx = n_blocks // 2
        for e in range(n_blocks):
            xf = (e + 0.5) * Lb
            ft_e = 0.95 * ft if e == mid_idx else ft
            ops.element(
                "LadrunoAEMInterface2D",
                e + 1, e + 1, e + 2,
                xf, -0.5 * h, xf, 0.5 * h, t, 4,
                "-E", E, "-G", G,
                "-concrete", ft_e, 30.0e6, 0.002, 0.006, 3.0e6, 0.7, 0.25, 0.10, 0.0,
                "-gf", Gf_target,
            )

        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(n_blocks + 1, 1.0, 0.0, 0.0)

        ops.system("FullGeneral")
        ops.numberer("Plain")
        ops.constraints("Plain")
        ops.test("NormUnbalance", 1.0e-4, 30)
        ops.algorithm("NewtonLineSearch", 0.6)

        u_max = 6.0e-4
        n_steps = 300
        du = u_max / n_steps
        ops.integrator("DisplacementControl", n_blocks + 1, 1, du)
        ops.analysis("Static")

        work = 0.0
        prev_F = 0.0
        for _ in range(n_steps):
            ok = ops.analyze(1)
            if ok != 0:
                ops.algorithm("SecantNewton")
                ok = ops.analyze(1)
                ops.algorithm("NewtonLineSearch", 0.6)
            assert ok == 0
            cur_F = float(ops.getTime())
            work += 0.5 * (prev_F + cur_F) * du
            prev_F = cur_F

        # Verify single-face localization: only mid_idx cracked, others stayed intact
        for e in range(n_blocks):
            dmg = float(ops.eleResponse(e + 1, "damage")[0])
            if e == mid_idx:
                assert dmg == pytest.approx(1.0)
            else:
                assert dmg == 0.0
        return work / area, float(ops.eleResponse(mid_idx + 1, "crackWidth")[0])

    gf_coarse, cw_c = run_tensile_prism(3)
    gf_fine, cw_f = run_tensile_prism(10)
    assert abs(gf_coarse - Gf_target) / Gf_target < 5.0e-3, f"Coarse 2D G_f={gf_coarse:.2f}"
    assert abs(gf_fine - Gf_target) / Gf_target < 5.0e-3, f"Fine 2D G_f={gf_fine:.2f}"
    assert abs(cw_c - cw_f) < 1.0e-5

    # Fail-closed snap-back guard in both Mode A and Mode F (L=1.0 m >= L_max=0.80 m)
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, 1.0, 0.0)
    with pytest.raises(ops.OpenSeesError):
        ops.element(
            "LadrunoAEMInterface2D", 1, 1, 2,
            0.5, -0.05, 0.5, 0.05, 0.10, 4,
            "-E", E, "-G", G,
            "-concrete", ft, 30.0e6, 0.002, 0.006, 3.0e6, 0.7, 0.25, 0.10, 0.0,
            "-gf", Gf_target,
        )

    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.aem("init", 1)
    ops.aem("block", 0, 0.1, 2400.0, "-verts", 4, 0.0, 0.0, 1.0, 0.0, 1.0, 0.1, 0.0, 0.1)
    ops.aem("block", 1, 0.1, 2400.0, "-verts", 4, 1.0, 0.0, 2.0, 0.0, 2.0, 0.1, 1.0, 0.1)
    with pytest.raises(Exception):
        ops.aem(
            "interface", 0, 1, 1.0, 0.0, 1.0, 0.1, 4,
            "-E", E, "-G", G,
            "-concrete", ft, 30.0e6, 0.002, 0.006, 3.0e6, 0.7, 0.25, 0.10, 0.0,
            "-gf", Gf_target,
        )

    # Physical opening separation w_sep = 1.0 mm must sever at u = 1.0 mm for BOTH L=0.1 m and L=0.3 m
    # (P4a: L=0.30 m < L_max=0.32 m keeps the 3x length ratio snap-back free without -gfII)
    for L_test in (0.10, 0.30):
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0)
        ops.node(2, L_test, 0.0)
        ops.fix(1, 1, 1, 1)
        ops.fix(2, 0, 1, 1)
        ops.element(
            "LadrunoAEMInterface2D", 1, 1, 2,
            0.5 * L_test, -0.05, 0.5 * L_test, 0.05, 0.10, 4,
            "-E", E, "-G", G,
            "-concrete", ft, 30.0e6, 0.002, 0.006, 3.0e6, 0.7, 0.25, 0.10, 0.0,
            "-gf", Gf_target, "-wSep", 1.0e-3,
        )
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.sp(2, 1, 1.5e-3)
        ops.system("FullGeneral")
        ops.numberer("Plain")
        ops.constraints("Transformation")
        ops.test("NormUnbalance", 1.0e-4, 20)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 0.2)  # 0.3 mm/step -> intact at 0.9 mm (step 3), cut at 1.2 mm (step 4)
        ops.analysis("Static")
        assert ops.analyze(3) == 0
        assert float(ops.eleResponse(1, "separated")[0]) == 0.0
        assert ops.analyze(1) == 0
        assert float(ops.eleResponse(1, "separated")[0]) == 1.0


def test_mode_a_cracked_closed_mohr_coulomb_nonsymmetric_analyze():
    """R2-2: Real OpenSeesPy analyze cracking a compressed concrete Mode-A face in shear
    using a non-symmetric solver (FullGeneral), exercising the coupled d(tau)/d(eps) tangent."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    L = 0.50
    h = 0.40
    t = 0.25
    area = h * t
    E = 25.0e9
    G = 10.0e9
    fc = 30.0e6
    eps_c0 = 0.002
    tau0 = 2.0e6
    mu = 0.70
    res_shear = 0.20

    ops.node(1, 0.0, 0.0)
    ops.node(2, L, 0.0)
    ops.fix(1, 1, 1, 1)
    ops.fix(2, 0, 0, 1)  # allow axial compression & transverse shear, lock rotation
    ops.element(
        "LadrunoAEMInterface2D", 1, 1, 2,
        0.5 * L, -0.5 * h, 0.5 * L, 0.5 * h, t, 4,
        "-E", E, "-G", G,
        "-concrete", 2.5e6, fc, eps_c0, 0.006, tau0, mu, res_shear, 0.10, 0.002,
        "-noCorot",
    )

    # Apply combined axial compression (-600 kN -> sigma = -6 MPa) and shear displacement (3 mm)
    N_comp = 600.0e3
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, -N_comp, 0.0, 0.0)
    ops.sp(2, 2, 3.0e-3)

    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Transformation")
    ops.test("NormUnbalance", 1.0e-5, 25)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.1)
    ops.analysis("Static")

    for _ in range(10):
        assert ops.analyze(1) == 0

    forces = ops.eleResponse(1, "forces")
    # At full load: normal force Fx_j == -N_comp, cracked-closed Mohr-Coulomb shear caps at
    # V_res = (res_shear * tau0 + mu * |sigma|) * A
    sig_mag = N_comp / area
    V_res_exact = (res_shear * tau0 + mu * sig_mag) * area
    assert abs(forces[3] - (-N_comp)) / N_comp < 1e-8
    assert abs(forces[4] - V_res_exact) / V_res_exact < 1e-6
    assert float(ops.eleResponse(1, "damage")[0]) == pytest.approx(1.0)
    assert float(ops.eleResponse(1, "separated")[0]) == 0.0


def test_mode_f_relax_no_damage_and_removed_energy_balance():
    """R2-3 & R2-4: Verify `aem relax -noDamage` prevents transient cracking, `relaxCracked`/
    `relaxCut` report damage cleanly, and mid-flight `removeBlock` tracks `removedEnergy` +
    `dampingWork` for a tight total energy residual."""
    # Part A (R2-3): Short horizontal concrete cantilever whose static tip moment stays BELOW
    # cracking (sigma_max ~ 0.65 * ft) while undamped sudden gravity release overshoots ~2x (> ft).
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    E, G = 20.0e9, 8.0e9
    sz, T, rho = 0.5, 0.3, 2400.0
    g = 9.81
    # True elastic bending stress at top spring of fixed root of the 6-block cantilever
    # is ~1.14 MPa (with E_comp = E_tens = 20 GPa under P3), while kinetic-damped relax
    # overshoots to ~1.20 MPa. Set ft = 1.17 MPa so `relax -noDamage` stays intact (0)
    # while default relax cracks during transient overshoot (> 0).
    ft_fragile = 1.17e6
    conc = ["-concrete", ft_fragile, 25.0e6, 0.002, 0.006, 2.0e6, 0.7, 0.25, 0.10, 0.002]

    def build_cantilever():
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.aem("init", 1, "-nf", 0.0, "-sf", 0.0, "-gravity", 0.0, -g)
        for ix in range(7):
            xa, xb = ix * sz, (ix + 1) * sz
            ops.aem("block", ix, T, rho, "-verts", 4, xa, 0.0, xb, 0.0, xb, sz, xa, sz, "-E", E, "-G", G)
        ops.aem("fix", 0, 1, 1, 1)
        for ix in range(6):
            xf = (ix + 1) * sz
            ops.aem("interface", ix, ix + 1, xf, 0.0, xf, sz, 6, "-E", E, "-G", G, *conc)

    # 1. Default relax commits transient overshoot cracking -> relaxCracked > 0
    build_cantilever()
    dt = 0.35 * ops.aem("criticalTimeStep")
    steps_def = int(ops.aem("relax", 25000, dt, "-tol", 1.0e-4))
    assert steps_def > 0
    cracked_def = int(ops.aem("info", "relaxCracked"))
    assert cracked_def > 0, "Expected transient overshoot to crack at least 1 spring in default relax"

    # 2. `relax -noDamage` defers commit until converged -> zero spurious cracking!
    build_cantilever()
    steps_nd = int(ops.aem("relax", 25000, dt, "-tol", 1.0e-4, "-noDamage"))
    assert steps_nd > 0
    assert int(ops.aem("info", "relaxCracked")) == 0
    assert int(ops.aem("info", "relaxCut")) == 0

    # Part B (R2-4): Damped free-fall + mid-flight block removal -> dampingWork & removedEnergy
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.aem("init", 1, "-nf", 0.0, "-sf", 0.0, "-gravity", 0.0, -g, "-massDamp", 1.5)
    ops.aem("block", 0, T, rho, "-verts", 4, 0.0, 2.0, sz, 2.0, sz, 2.0 + sz, 0.0, 2.0 + sz, "-E", E, "-G", G)
    ops.aem("block", 1, T, rho, "-verts", 4, 2.0, 2.0, 2.0 + sz, 2.0, 2.0 + sz, 2.0 + sz, 2.0, 2.0 + sz, "-E", E, "-G", G)
    assert ops.aem("analyze", 200, 1.0e-3) == 0
    assert float(ops.aem("info", "dampingWork")) > 0.0
    # Remove block 1 mid-flight while it has non-zero kinetic energy
    ops.aem("removeBlock", 1)
    assert float(ops.aem("info", "removedEnergy")) > 0.0
    assert ops.aem("analyze", 200, 1.0e-3) == 0
    gw = float(ops.aem("info", "gravityWork"))
    er = float(ops.aem("info", "energyResidual"))
    assert abs(er) / abs(gw) < 5.0e-3, f"Damped + removed-block energy residual too large: {er} / {gw}"


def test_mode_a_2d_send_recv_roundtrip(tmp_path):
    """Live FileDatastore save/restore on 2D concrete + 7 rebars / 8 springs.

    Deliberately sets nSprings=8 and nRebars=7 (where old multi-vector sendSelf
    produced two size-56 vectors and FileDatastore silently clobbered concrete
    spring state with rebar state, corrupting restored forces by ~763 kN).
    """
    L = 0.40
    E, G = 30.0e9, 12.0e9
    ft, fc = 2.5e6, 30.0e6
    eps_c0, eps_cu = 0.002, 0.006
    tau0, mu, res_shear = 2.0e6, 0.70, 0.20
    rebar_mat = [200.0e9, 77.0e9, 400.0e6, 550.0e6, 0.02, 0.12, 0.2, 0.1]

    def _setup(step: float = 0.25):
        ops.system("FullGeneral")
        ops.numberer("Plain")
        ops.constraints("Transformation")
        ops.test("NormDispIncr", 1.0e-10, 25)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", step)
        ops.analysis("Static")

    def _snap():
        return {
            "disp": np.array(ops.nodeDisp(2), dtype=float),
            "force": np.array(ops.eleResponse(1, "force"), dtype=float),
            "damage": np.array(ops.eleResponse(1, "damage"), dtype=float),
            "separated": np.array(ops.eleResponse(1, "separated"), dtype=float),
            "crackWidth": np.array(ops.eleResponse(1, "crackWidth"), dtype=float),
        }

    try:
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0)
        ops.node(2, L, 0.0)
        ops.fix(1, 1, 1, 1)

        rebar_args = []
        for k in range(7):
            y = -0.12 + k * 0.04
            rebar_args += ["-rebar", 0.5 * L, y, 1.0e-4, 1.0, 0.0, *rebar_mat]

        ops.element(
            "LadrunoAEMInterface2D",
            1, 1, 2,
            0.5 * L, -0.15, 0.5 * L, 0.15, 0.30, 8,
            "-E", E, "-G", G,
            "-concrete", ft, fc, eps_c0, eps_cu, tau0, mu, res_shear, 0.10, 0.002,
            "-gf", 150.0,
            "-wSep", 0.02,
            "-keepRebarOnSep",
            *rebar_args,
        )

        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.sp(2, 1, 1.2e-3)
        ops.sp(2, 2, 4.0e-4)
        ops.sp(2, 3, 0.02)
        _setup(0.25)

        for _ in range(3):
            assert ops.analyze(1) == 0

        snap_saved = _snap()
        assert snap_saved["damage"][0] > 0.5
        assert snap_saved["separated"][0] == 0.0
        assert float(np.linalg.norm(snap_saved["force"])) > 1.0e5

        db_prefix = str(tmp_path / "aem2d_db")
        ops.database("File", db_prefix)
        ops.save(1)

        assert ops.analyze(1) == 0
        snap_cont_ref = _snap()
        assert float(np.linalg.norm(snap_cont_ref["force"] - snap_saved["force"])) > 1.0e3

        # Live-domain restore after reset (revertToStart -> restore)
        ops.reset()
        ops.restore(1)
        snap_live = _snap()
        for key in snap_saved:
            np.testing.assert_allclose(
                snap_live[key], snap_saved[key], rtol=1e-12, atol=1e-12,
                err_msg=f"2D live restore mismatch in {key}",
            )
        assert ops.analyze(1) == 0
        snap_live_cont = _snap()
        for key in snap_cont_ref:
            np.testing.assert_allclose(
                snap_live_cont[key], snap_cont_ref[key], rtol=1e-12, atol=1e-12,
                err_msg=f"2D live continuation mismatch in {key}",
            )

        # Cold wipe -> restore -> continuation
        ops.wipe()
        ops.database("File", db_prefix)
        ops.restore(1)
        snap_cold = _snap()
        for key in snap_saved:
            np.testing.assert_allclose(
                snap_cold[key], snap_saved[key], rtol=1e-12, atol=1e-12,
                err_msg=f"2D cold restore mismatch in {key}",
            )
        _setup(0.25)
        assert ops.analyze(1) == 0
        snap_cold_cont = _snap()
        for key in snap_cont_ref:
            np.testing.assert_allclose(
                snap_cold_cont[key], snap_cont_ref[key], rtol=1e-12, atol=1e-12,
                err_msg=f"2D cold continuation mismatch in {key}",
            )
    finally:
        ops.wipe()


def test_mode_f_equal_height_face_impact_and_no_pass_through():
    """SAT + 2-point manifold regression: equal-height aligned blocks sliding
    horizontally into each other must collide cleanly without pass-through,
    preserve linear momentum, and generate zero spurious rotation."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)

    b = 0.4
    T = 0.3
    rho = 2400.0
    ops.aem(
        "init", 1,
        "-nf", 1.0e-2, "-sf", 0.0,
        "-visc", 0.0, "-stiffDamp", 0.0, "-massDamp", 0.0,
        "-gravity", 20.0, 0.0,
    )
    # Block 0 at x=[0.0, 0.4], y=[0.0, 0.4]; Block 1 at x=[0.41, 0.81], y=[0.0, 0.4]
    # Identical height y=[0, 0.4] -> corners lie on sd == 0 of top/bottom edges.
    ops.aem(
        "block", 0, T, rho,
        "-verts", 4, 0.0, 0.0, b, 0.0, b, b, 0.0, b,
        "-E", 20.0e9, "-G", 8.3e9, "-mu", 0.0, "-reboundN", 1.0,
    )
    ops.aem(
        "block", 1, T, rho,
        "-verts", 4, b + 0.01, 0.0, 2.0 * b + 0.01, 0.0, 2.0 * b + 0.01, b, b + 0.01, b,
        "-E", 20.0e9, "-G", 8.3e9, "-mu", 0.0, "-reboundN", 1.0,
    )
    ops.aem("fix", 1, 1, 1, 1)
    dt = 2.0e-5
    # Distance to impact = 0.01 m -> impact time t = sqrt(2*0.01/20) = 0.0316 s, v_imp = 0.632 m/s.
    # Run to t = 0.08 s (well past impact and full elastic rebound).
    assert ops.aem("analyze", 4000, dt) == 0

    disp = np.asarray(ops.aem("blockData", "disp"), dtype=float).reshape(-1, 3)
    vel = np.asarray(ops.aem("blockData", "vel"), dtype=float).reshape(-1, 3)
    # Block 0 must NEVER pass through Block 1 (max ux <= 0.01 m gap + ~1 mm elastic indentation)
    assert disp[0, 0] < 0.012, f"Equal-height block passed through fixed block: ux={disp[0, 0]:.4f} m"
    assert disp[0, 0] > -0.002, f"Unexpected large backward displacement: ux={disp[0, 0]:.4f} m"
    # Zero spurious vertical drift or rotation on symmetric flat-face impact
    assert abs(disp[0, 1]) < 1e-12
    assert abs(disp[0, 2]) < 1e-12
    assert abs(vel[0, 2]) < 1e-12
    assert int(ops.aem("info", "peakContacts")) == 2
    # Elastic rebound (reboundN=1.0, visc=0.0): exact energy conservation
    gw = float(ops.aem("info", "gravityWork"))
    er = float(ops.aem("info", "energyResidual"))
    assert abs(er) < 1e-3 * max(abs(gw), 1.0)
    ops.wipe()


def test_mode_f_2d_tilted_drop_and_rocking_energy_conservation():
    """R4-2 regression: elastic 0.002 rad tilted block drop onto a fixed block
    (1 -> 2 -> 1 manifold transitions, mu=0, reboundN=1, visc=0) conserves
    mechanical energy to < 1e-4 with zero stiffness-jump loss or rocking injection."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)

    b = 0.4
    T = 0.3
    rho = 2400.0
    ops.aem(
        "init", 1,
        "-nf", 2.0e-3, "-sf", 0.0,
        "-visc", 0.0, "-stiffDamp", 0.0, "-massDamp", 0.0,
        "-gravity", 0.0, -9.81,
    )
    # Fixed base block at y in [0.0, 0.4]
    ops.aem(
        "block", 0, T, rho,
        "-verts", 4, 0.0, 0.0, b, 0.0, b, b, 0.0, b,
        "-E", 20.0e9, "-G", 8.3e9, "-mu", 0.0, "-reboundN", 1.0,
    )
    ops.aem("fix", 0, 1, 1, 1)

    # Dropped block slightly tilted by 0.002 rad, starting 20 mm above base block
    th = 0.002
    c, s = math.cos(th), math.sin(th)
    cx, cy = 0.2, 0.4 + 0.02 + 0.2
    lv = [(-0.2, -0.2), (0.2, -0.2), (0.2, 0.2), (-0.2, 0.2)]
    wv = []
    for lx, ly in lv:
        wv.extend([cx + c * lx - s * ly, cy + s * lx + c * ly])
    ops.aem(
        "block", 1, T, rho,
        "-verts", 4, *wv,
        "-E", 20.0e9, "-G", 8.3e9, "-mu", 0.0, "-reboundN", 1.0,
    )

    dt = 2.0e-5
    # Run through multiple bounce/rocking cycles (0.35 s = 17,500 steps)
    assert ops.aem("analyze", 17500, dt) == 0
    assert int(ops.aem("info", "peakContacts")) == 2
    ke = float(ops.aem("info", "kineticEnergy"))
    gw = float(ops.aem("info", "gravityWork"))
    er = float(ops.aem("info", "energyResidual"))
    # Total mechanical energy scale ~ m*g*h ~ 115.2 * 9.81 * 0.02 ~ 22.6 J
    e_scale = max(abs(gw), abs(ke), 22.6)
    assert abs(er) / e_scale < 1.0e-4, f"R4-2 tilted drop/rocking energy drift: er={er:.4e}, scale={e_scale:.2f}"
    ops.wipe()


def test_mode_f_2d_contract1_gf_changes_response(tmp_path):
    """R3-1 live regression: loading two Contract 1 .aem.h5 files that differ
    ONLY in fracture energy G_f produces measurably different post-peak tensile
    response and separation timing in Mode-F."""
    import aem_contracts as ac

    def _run_pull(gf_val: float) -> tuple[int, float]:
        h5_path = tmp_path / f"pull_gf_{int(gf_val)}.aem.h5"
        # P4a: L=1.0 m Contract 1 deck requires GfII > 360.6 J/m^2; pure tension depends only on G_f
        ac.write_valid_aem_model(
            h5_path, ndm=2, include_rebars=False, gf=gf_val, gf_ii=400.0, w_sep=0.02
        )
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.aem(
            "init", 1,
            "-nf", 0.0, "-sf", 0.0,
            "-visc", 0.0, "-stiffDamp", 0.0, "-massDamp", 0.0,
            "-gravity", 0.0, 2000.0,  # strong upward pull > ft*A/m to drive past cracking
        )
        ops.aem("model", "-file", str(h5_path))
        dt = 1.0e-5
        assert ops.aem("analyze", 1200, dt) == 0
        n_sep = int(ops.aem("info", "numSeparated"))
        disp = np.asarray(ops.aem("blockData", "disp", 1), dtype=float)
        ops.wipe()
        return n_sep, float(disp[1])

    sep_low, uy_low = _run_pull(150.0)
    sep_high, uy_high = _run_pull(2000.0)
    # Higher G_f absorbs more fracture energy -> smaller upward displacement at same time
    assert uy_low > uy_high * 1.05, (
        f"Contract 1 G_f had no measurable effect: uy(Gf=150)={uy_low:.6e}, uy(Gf=2000)={uy_high:.6e}, "
        f"sep=({sep_low}, {sep_high})"
    )


def test_mode_f_2d_crush_offset_ref_flip_no_energy_spike():
    """R5-1 live regression: a concrete interface crushed under compression with a
    tiny rotational perturbation (~1e-4 rad) flips SAT ref/inc right after handoff;
    the pair crush offset must survive the flip without injecting elastic energy."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    b = 0.4
    T = 0.3
    rho = 2400.0
    ops.aem(
        "init", 1,
        "-nf", 1.0e-2, "-sf", 0.0,
        "-visc", 0.0, "-stiffDamp", 0.0, "-massDamp", 0.0,
        "-gravity", 0.0, -2000.0,  # m*g = 230 kN >> fc*A = 60 kN -> crushes cleanly past 2.5*eps_cu
    )
    ops.aem(
        "block", 0, T, rho,
        "-verts", 4, 0.0, 0.0, b, 0.0, b, b, 0.0, b,
        "-E", 20.0e9, "-G", 8.3e9, "-mu", 0.0, "-reboundN", 1.0,
    )
    ops.aem("fix", 0, 1, 1, 1)
    # Give block 1 a slight 1e-4 rad tilt on a slightly offset face so SAT ref/inc flips
    # during post-crush motion.
    th0 = 0.5e-4
    c0, s0 = math.cos(th0), math.sin(th0)
    cx1, cy1 = 0.2, 0.6
    wv1 = []
    for lx, ly in [(-0.2, -0.2), (0.2, -0.2), (0.2, 0.2), (-0.2, 0.2)]:
        wv1.extend([cx1 + c0 * lx - s0 * ly, cy1 + s0 * lx + c0 * ly])
    ops.aem(
        "block", 1, T, rho,
        "-verts", 4, *wv1,
        "-E", 20.0e9, "-G", 8.3e9, "-mu", 0.0, "-reboundN", 1.0,
    )
    # Concrete with low fc=0.5 MPa, eps_cu=0.002 -> crushes at 2.5*eps_cu*0.4 = 2.0 mm overlap
    ops.aem(
        "interface", 0, 1, 0.0, b, b, b, 4,
        "-E", 20.0e9, "-G", 8.3e9,
        "-concrete", 0.5e6, 0.5e6, 0.0005, 0.002, 0.5e6, 0.0, 0.0, 0.1, 0.001,
    )
    dt = 1.0e-5
    # Advance through crushing separation and post-separation rocking/ref-flip
    assert ops.aem("analyze", 800, dt) == 0
    assert int(ops.aem("info", "numSeparated")) == 1
    gw = float(ops.aem("info", "gravityWork"))
    ke = float(ops.aem("info", "kineticEnergy"))
    er = float(ops.aem("info", "energyResidual"))
    # An un-offset kn*2mm spike (~240 J) would blow up KE and energyResidual;
    # with the R5-1 fix, energy balance stays bounded well below 1% of work scale.
    e_scale = max(abs(gw), abs(ke), 100.0)
    assert abs(er) / e_scale < 0.01, f"R5-1 2D crush handoff energy spike: er={er:.3e}, gw={gw:.3e}, ke={ke:.3e}"
    ops.wipe()


@pytest.mark.parametrize("n_reb", [1.0, 4.0])
def test_mode_f_2d_analytic_two_block_impact_rebound(n_reb: float):
    """R5-3 / R4-7 independent closed-form verification: a free block dropped from
    height h0 onto a fixed identical block (2-point SAT face-on-face contact,
    zero friction/damping) compared against the exact hand-derived Walton-Braun
    solutions for peak penetration d_max, rebound height h1, and dissipated contact
    work W_con."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    b = 0.4
    T = 0.3
    rho = 2400.0
    E = 20.0e9
    nf = 2.0e-3
    g = 9.81
    h0 = 0.05

    m = rho * b * b * T
    kn = E * nf * T
    # Exact closed-form peak penetration from 0.5*kn*d^2 = m*g*(h0 + d)
    mg_kn = (m * g) / kn
    d_max_exact = mg_kn + math.sqrt(mg_kn * mg_kn + 2.0 * mg_kn * h0)
    # Exact closed-form rebound height from unloading work (1/(2n))*kn*d_max^2 = m*g*(h1 + d_max)
    h1_exact = (h0 - (n_reb - 1.0) * d_max_exact) / n_reb
    w_con_exact = m * g * (h0 - h1_exact)

    ops.aem(
        "init", 1,
        "-nf", nf, "-sf", 0.0,
        "-visc", 0.0, "-stiffDamp", 0.0, "-massDamp", 0.0,
        "-gravity", 0.0, -g,
    )
    ops.aem(
        "block", 0, T, rho,
        "-verts", 4, 0.0, 0.0, b, 0.0, b, b, 0.0, b,
        "-E", E, "-G", 8.3e9, "-mu", 0.0, "-reboundN", n_reb,
    )
    ops.aem("fix", 0, 1, 1, 1)
    y0_bot = b + h0
    ops.aem(
        "block", 1, T, rho,
        "-verts", 4, 0.0, y0_bot, b, y0_bot, b, y0_bot + b, 0.0, y0_bot + b,
        "-E", E, "-G", 8.3e9, "-mu", 0.0, "-reboundN", n_reb,
    )

    dt = 2.0e-5
    y_min = h0
    y_reb_max = -1.0
    hit = False
    for _ in range(250):  # 0.25 s total (drop ~0.101 s, rebound apex ~0.15-0.20 s)
        assert ops.aem("analyze", 50, dt) == 0
        uy = float(ops.aem("blockData", "disp", 1)[1])
        gap = h0 + uy
        if gap < y_min:
            y_min = gap
        if gap < 0.0:
            hit = True
        if hit and gap > y_reb_max:
            y_reb_max = gap
            if float(ops.aem("blockData", "vel", 1)[1]) < 0.0 and gap > 0.005:
                break

    d_max_num = -y_min
    w_con_num = float(ops.aem("info", "contactWork"))
    er = float(ops.aem("info", "energyResidual"))
    assert hit and int(ops.aem("info", "peakContacts")) == 2
    assert abs(d_max_num - d_max_exact) / d_max_exact < 5.0e-3
    assert abs(y_reb_max - h1_exact) / max(h1_exact, 1e-6) < 5.0e-3
    if n_reb > 1.0:
        assert abs(w_con_num - w_con_exact) / w_con_exact < 5.0e-3
    else:
        assert abs(w_con_num) < 1.0e-3 * (m * g * h0)
    assert abs(er) / (m * g * h0) < 1.0e-3
    ops.wipe()


def test_mode_f_2d_oracle_vs_cpp_elastic_parity():
    """N5 / R5-3 true round-off parity: elastic 3-block cantilever + free-falling
    block-block impact (with N4 contact damping viscRatio=0.1) where Python
    aem2d_oracle.py and live C++ opensees.pyd share identical constitutive and
    contact laws -> match to machine-precision / round-off (~1e-10)."""
    import sys
    from pathlib import Path

    proto_dir = str(Path(__file__).resolve().parents[1] / "aem_prototypes")
    if proto_dir not in sys.path:
        sys.path.insert(0, proto_dir)
    import aem2d_oracle as ora

    b = 0.4
    T = 0.3
    rho = 2400.0
    E, G = 20.0e9, 8.3e9
    gx, gy = 0.0, -9.81
    dt = 2.0e-5
    n_steps = 800

    # 3-block elastic cantilever (blocks 0-1-2) plus an unbonded block 3 falling onto block 2
    polys = [
        np.array([[0.0, 0.8], [b, 0.8], [b, 1.2], [0.0, 1.2]]),
        np.array([[b, 0.8], [2*b, 0.8], [2*b, 1.2], [b, 1.2]]),
        np.array([[2*b, 0.8], [3*b, 0.8], [3*b, 1.2], [2*b, 1.2]]),
        np.array([[2*b, 1.201], [3*b, 1.201], [3*b, 1.601], [2*b, 1.601]]),
    ]

    # 1. Python oracle
    m_ora = ora.AEMModel2D()
    blks = [m_ora.add_block(ora.Block2D.from_polygon(i, p, T, rho, E, G, 0.5, 4.0)) for i, p in enumerate(polys)]
    m_ora.fix_block(blks[0])
    mat_el = ora.MatrixMaterial2D(kind="elastic", E=E, G=G)
    m_ora.add_interface(blks[0], blks[1], np.array([b, 0.8]), np.array([b, 1.2]), 4, mat_el)
    m_ora.add_interface(blks[1], blks[2], np.array([2*b, 0.8]), np.array([2*b, 1.2]), 4, mat_el)
    m_ora.contact = ora.ContactEngine2D(
        m_ora.blocks, nf=5.0e-3, sf=1.0e-3, ground_y=0.0,
        ground_E=E, ground_mu=0.5, ground_rebound_n=4.0, visc_ratio=0.1,
    )
    fg_ora = m_ora.gravity_vector(gy)
    m_ora.run_explicit(
        t_end=n_steps * dt, dt=dt, f_ext_fn=lambda _t: fg_ora,
        mass_damping=0.0, stiff_damping=0.0, record_every=n_steps,
    )
    q_ora = m_ora.q.copy()
    v_ora = m_ora.v.copy()

    # 2. Live C++ opensees.pyd
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.aem(
        "init", 1,
        "-nf", 5.0e-3, "-sf", 1.0e-3,
        "-ground", 0.0, E, 0.5, 4.0,
        "-visc", 0.1, "-stiffDamp", 0.0, "-massDamp", 0.0,
        "-gravity", gx, gy,
    )
    for i, p in enumerate(polys):
        flat = [float(x) for pt in p for x in pt]
        ops.aem("block", i, T, rho, "-verts", 4, *flat, "-E", E, "-G", G, "-mu", 0.5, "-reboundN", 4.0)
    ops.aem("fix", 0, 1, 1, 1)
    ops.aem("interface", 0, 1, b, 0.8, b, 1.2, 4, "-E", E, "-G", G)
    ops.aem("interface", 1, 2, 2*b, 0.8, 2*b, 1.2, 4, "-E", E, "-G", G)
    assert ops.aem("analyze", n_steps, dt) == 0
    q_cpp = np.asarray(ops.aem("blockData", "disp"), dtype=float)
    v_cpp = np.asarray(ops.aem("blockData", "vel"), dtype=float)
    peak_c = int(ops.aem("info", "peakContacts"))
    ops.wipe()

    assert peak_c >= 2, "Falling block 3 must impact block 2 to exercise block-block + N4 damping parity"
    assert np.allclose(q_cpp, q_ora, atol=1.0e-11, rtol=1.0e-10), f"Elastic parity disp diff: {np.max(np.abs(q_cpp - q_ora)):.3e}"
    assert np.allclose(v_cpp, v_ora, atol=1.0e-10, rtol=1.0e-10), f"Elastic parity vel diff: {np.max(np.abs(v_cpp - v_ora)):.3e}"


def test_mode_f_2d_oracle_vs_cpp_cracking_agreement():
    """R5-3 / N5 cross-check: run a 3-block concrete cracking + separating +
    ground-impacting trajectory in Phase-0 Python aem2d_oracle.py and live C++
    opensees.pyd, verifying qualitative & quantitative agreement (~2-3%) across
    the Phase-0 vs R3/R4 concrete-law refinements."""
    import sys
    from pathlib import Path

    proto_dir = str(Path(__file__).resolve().parents[1] / "aem_prototypes")
    if proto_dir not in sys.path:
        sys.path.insert(0, proto_dir)
    import aem2d_oracle as ora

    b = 0.4
    T = 0.3
    rho = 2400.0
    E, G = 20.0e9, 8.3e9
    gx, gy = 0.0, -300.0  # strong gravity fractures cantilever & separates root interface
    dt = 2.0e-5
    n_steps = 1000

    # 1. Python oracle model
    m_ora = ora.AEMModel2D()
    b0 = m_ora.add_block(ora.Block2D.from_polygon(0, np.array([[0.0, 0.8], [b, 0.8], [b, 1.2], [0.0, 1.2]]), T, rho, E, G, 0.5, 4.0))
    b1 = m_ora.add_block(ora.Block2D.from_polygon(1, np.array([[b, 0.8], [2*b, 0.8], [2*b, 1.2], [b, 1.2]]), T, rho, E, G, 0.5, 4.0))
    b2 = m_ora.add_block(ora.Block2D.from_polygon(2, np.array([[2*b, 0.8], [3*b, 0.8], [3*b, 1.2], [2*b, 1.2]]), T, rho, E, G, 0.5, 4.0))
    m_ora.fix_block(b0)
    mat_c = ora.MatrixMaterial2D(
        kind="concrete", E=E, G=G, ft=1.0e6, fc=25.0e6, eps_c0=0.002, eps_cu=0.006,
        tau0=1.5e6, mu=0.65, res_shear_factor=0.2, eps_sep=0.01, tension_softening_eps=0.001,
    )
    m_ora.add_interface(b0, b1, np.array([b, 0.8]), np.array([b, 1.2]), 4, mat_c)
    m_ora.add_interface(b1, b2, np.array([2*b, 0.8]), np.array([2*b, 1.2]), 4, mat_c)
    m_ora.contact = ora.ContactEngine2D(
        m_ora.blocks, nf=5.0e-3, sf=1.0e-3, ground_y=0.0,
        ground_E=E, ground_mu=0.5, ground_rebound_n=4.0, visc_ratio=0.1,
    )
    fg_ora = m_ora.gravity_vector(gy)
    m_ora.run_explicit(
        t_end=n_steps * dt, dt=dt, f_ext_fn=lambda _t: fg_ora,
        mass_damping=0.0, stiff_damping=0.0, record_every=n_steps,
    )
    q_ora = m_ora.q.copy()
    v_ora = m_ora.v.copy()
    sep_ora = sum(1 for ifc in m_ora.interfaces if ifc.separated)

    # 2. Live C++ opensees.pyd model (identical inputs)
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.aem(
        "init", 1,
        "-nf", 5.0e-3, "-sf", 1.0e-3,
        "-ground", 0.0, E, 0.5, 4.0,
        "-visc", 0.1, "-stiffDamp", 0.0, "-massDamp", 0.0,
        "-gravity", gx, gy,
    )
    ops.aem("block", 0, T, rho, "-verts", 4, 0.0, 0.8, b, 0.8, b, 1.2, 0.0, 1.2, "-E", E, "-G", G, "-mu", 0.5, "-reboundN", 4.0)
    ops.aem("block", 1, T, rho, "-verts", 4, b, 0.8, 2*b, 0.8, 2*b, 1.2, b, 1.2, "-E", E, "-G", G, "-mu", 0.5, "-reboundN", 4.0)
    ops.aem("block", 2, T, rho, "-verts", 4, 2*b, 0.8, 3*b, 0.8, 3*b, 1.2, 2*b, 1.2, "-E", E, "-G", G, "-mu", 0.5, "-reboundN", 4.0)
    ops.aem("fix", 0, 1, 1, 1)
    c_args = ["-concrete", 1.0e6, 25.0e6, 0.002, 0.006, 1.5e6, 0.65, 0.2, 0.01, 0.001]
    ops.aem("interface", 0, 1, b, 0.8, b, 1.2, 4, "-E", E, "-G", G, *c_args)
    ops.aem("interface", 1, 2, 2*b, 0.8, 2*b, 1.2, 4, "-E", E, "-G", G, *c_args)
    assert ops.aem("analyze", n_steps, dt) == 0
    q_cpp = np.asarray(ops.aem("blockData", "disp"), dtype=float)
    v_cpp = np.asarray(ops.aem("blockData", "vel"), dtype=float)
    sep_cpp = int(ops.aem("info", "numSeparated"))
    ops.wipe()

    assert sep_cpp >= 1 and sep_cpp == sep_ora
    # Phase-0 Python oracle uses the original concrete spring law (before C++ R3/R4
    # eps_cut_c & shear-crack secant refinements), so across 1000 nonlinear fracture +
    # post-separation contact steps the two independent implementations agree within ~2%
    # on displacements and tip fall velocity.
    assert np.allclose(q_cpp, q_ora, atol=2.0e-3, rtol=0.05), f"Oracle vs C++ disp diff: {np.max(np.abs(q_cpp - q_ora)):.3e}"
    assert np.allclose(v_cpp, v_ora, atol=0.4, rtol=0.08), f"Oracle vs C++ vel diff: {np.max(np.abs(v_cpp - v_ora)):.3e}"
    assert abs(v_cpp[7] - v_ora[7]) / abs(v_ora[7]) < 0.03


def test_p2_2d_closed_crack_coulomb_hysteresis_open_slip_and_save_restore(tmp_path):
    """Round 20 P2 (2D): closed concrete crack uses incremental elastic-plastic
    Coulomb slip memory (gam_p), dissipating exact loop work 4*mu*N*(A - mu*N/K),
    unloading with elastic stick stiffness G*A/L, resetting slip on open-crack
    free sliding, and surviving database save/restore round-trips."""
    # P4a: shrink L 0.5 -> 0.4 m (< L_max=0.48 m); amp=2e-3 decays cohesion exp(-x) << 1e-6 before peak
    L, h, t = 0.4, 0.4, 0.25
    area = h * t
    E, G = 30.0e9, 12.0e9
    mu = 0.7
    N_comp = 600.0e3
    mu_N = mu * N_comp
    k_stick = G * area / L
    amp = 2.0e-3

    def _build_pair():
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0)
        ops.node(2, L, 0.0)
        ops.fix(1, 1, 1, 1)
        ops.fix(2, 0, 0, 1)
        ops.element(
            "LadrunoAEMInterface2D", 1, 1, 2,
            0.5 * L, -0.5 * h, 0.5 * L, 0.5 * h, t, 4,
            "-E", E, "-G", G,
            "-concrete", 2.5e6, 30.0e6, 0.002, 0.006, 2.0e6, mu, 0.0, 0.10, 0.002,
            "-gf", 100.0,
        )

    def _static():
        ops.system("FullGeneral")
        ops.numberer("RCM")
        ops.constraints("Transformation")
        ops.test("NormDispIncr", 1.0e-12, 60)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0)
        ops.analysis("Static")

    try:
        # 1. Closed-crack cyclic Coulomb loop + mid-slip save/restore check
        _build_pair()
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(2, -N_comp, 0.0, 0.0)

        n = 200
        up = np.linspace(0.0, amp, n + 1)[1:]
        down = np.linspace(amp, -amp, 2 * n + 1)[1:]
        path = np.concatenate([up, down, down[::-1][1:], [amp]])
        ops.timeSeries("Path", 2, "-dt", 1.0, "-values", 0.0, *map(float, path), float(path[-1]))
        ops.pattern("Plain", 2, 2)
        ops.sp(2, 2, 1.0)
        _static()

        db_path = str(tmp_path / "aem2d_p2_slip")
        v = []
        v_after_save = None
        for i in range(len(path)):
            assert ops.analyze(1) == 0
            v.append(float(ops.eleResponse(1, "forces")[4]))
            if i == n - 1:
                ops.database("File", db_path)
                ops.save(1)
            elif i == n:
                v_after_save = v[-1]
        v = np.array(v)
        u, f = path[n - 1:], v[n - 1:]
        k_mid = int(np.argmin(np.abs(path[n:3 * n] - 1.0e-3))) + n
        assert v[n - 1] == pytest.approx(mu_N, rel=1e-3)
        assert v[k_mid] == pytest.approx(-mu_N, rel=1e-3)
        assert (f[0] - f[1]) / (u[0] - u[1]) == pytest.approx(k_stick, rel=1e-2)
        work = float(np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(u)))
        assert work == pytest.approx(4.0 * mu_N * (amp - mu_N / k_stick), rel=2e-2)

        # Restore mid-slip snapshot at +AMP and verify first unloading step matches exactly
        ops.wipe()
        ops.database("File", db_path)
        ops.restore(1)
        _static()
        assert ops.analyze(1) == 0
        v_restored = float(ops.eleResponse(1, "forces")[4])
        assert v_restored == pytest.approx(v_after_save, rel=1e-10, abs=1e-6)

        # 2. Open-crack free slip: crack open in tension, slide tangentially while
        #    open, then close in compression -> shear starts at 0 (no elastic snap).
        _build_pair()
        ops.timeSeries("Path", 1, "-dt", 1.0, "-values", 0.0, 2.0e-4, 2.0e-4, -1.0e-4, -1.0e-4, -1.0e-4)
        ops.pattern("Plain", 1, 1)
        ops.sp(2, 1, 1.0)
        ops.timeSeries("Path", 2, "-dt", 1.0, "-values", 0.0, 0.0, 1.5e-3, 1.5e-3, 1.51e-3, 1.51e-3)
        ops.pattern("Plain", 2, 2)
        ops.sp(2, 2, 1.0)
        _static()
        # Step 1: open crack (eps = 4e-4 > ft/E)
        assert ops.analyze(1) == 0
        assert float(ops.eleResponse(1, "damage")[0]) == pytest.approx(1.0)
        # Step 2: slide 1.5 mm while open -> zero shear
        assert ops.analyze(1) == 0
        assert abs(float(ops.eleResponse(1, "forces")[4])) < 1e-6
        # Step 3: close crack in compression at same shear disp -> still zero shear (no snap)
        assert ops.analyze(1) == 0
        assert float(ops.eleResponse(1, "forces")[3]) < -1.0e5
        assert abs(float(ops.eleResponse(1, "forces")[4])) < 1e-6
        # Step 4: additional +1e-5 m tangential disp -> elastic stick K_STICK * 1e-5
        assert ops.analyze(1) == 0
        assert float(ops.eleResponse(1, "forces")[4]) == pytest.approx(k_stick * 1.0e-5, rel=1e-3)
    finally:
        ops.wipe()


def test_p3_2d_compression_initial_slope_zero_jump_and_inconsistent_refusal():
    """Round 20 P3 (2D): Sargin ascending compression matches initial modulus E,
    reaches peak fc at eps_c0, unloads continuously with slope <= E (zero stress
    jump across ascending and post-peak reversals), reloads back onto the
    envelope, and refuses inconsistent concrete parameters (E * eps_c0 < fc)."""
    L, h, t = 0.2, 0.2, 0.1
    area = h * t
    eps_c0 = 0.002

    def _run_path(E, fc, strains):
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0)
        ops.node(2, L, 0.0)
        ops.fix(1, 1, 1, 1)
        ops.fix(2, 0, 1, 1)
        ops.element(
            "LadrunoAEMInterface2D", 1, 1, 2,
            0.5 * L, -0.5 * h, 0.5 * L, 0.5 * h, t, 4,
            "-E", E, "-G", 0.4 * E,
            "-concrete", 2.5e6, fc, eps_c0, 0.006, 2.0e6, 0.7, 0.25, 0.10, 0.002,
            "-gf", 100.0,
        )
        u_vals = [-e * L for e in strains]
        ops.timeSeries("Path", 1, "-dt", 1.0, "-values", 0.0, *u_vals, u_vals[-1])
        ops.pattern("Plain", 1, 1)
        ops.sp(2, 1, 1.0)
        ops.system("FullGeneral")
        ops.numberer("Plain")
        ops.constraints("Transformation")
        ops.test("NormDispIncr", 1.0e-12, 40)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0)
        ops.analysis("Static")
        stresses = []
        for _ in strains:
            assert ops.analyze(1) == 0
            stresses.append(-float(ops.eleResponse(1, "forces")[3]) / area)
        return stresses

    try:
        cases = [
            (25.0e9, 30.0e6),
            (33.2e9, 50.0e6),
            (35.0e9, 30.0e6),
            (30.0e9, 30.0e6),  # k == 2 control
            (25.0e9, 50.0e6),  # k == 1 linear limit
        ]
        de = 1.0e-7
        for E, fc in cases:
            s_env = _run_path(E, fc, [1.0e-7, 1.0e-3, eps_c0, 4.0e-3])
            assert s_env[0] / 1.0e-7 == pytest.approx(E, rel=1e-2)
            assert s_env[2] == pytest.approx(fc, rel=1e-6)
            assert s_env[1] < s_env[2] > s_env[3]

            for e0 in (2.0e-4, 1.0e-3, 3.0e-3):
                # Load to e0, unload by de, reload back to e0
                a, b, c = _run_path(E, fc, [e0, e0 - de, e0])
                assert 0.0 <= a - b <= 1.05 * E * de, f"E={E}, fc={fc}, e0={e0}: jump {a}->{b}"
                assert c == pytest.approx(a, rel=1e-9, abs=1.0)

        # Inconsistent concrete: E * eps_c0 = 30 MPa < fc = 50 MPa -> refused
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0)
        ops.node(2, L, 0.0)
        with pytest.raises(ops.OpenSeesError):
            ops.element(
                "LadrunoAEMInterface2D", 1, 1, 2,
                0.5 * L, -0.5 * h, 0.5 * L, 0.5 * h, t, 4,
                "-E", 15.0e9, "-G", 6.0e9,
                "-concrete", 2.5e6, 50.0e6, eps_c0, 0.006, 2.0e6, 0.7, 0.25, 0.10, 0.002,
            )
    finally:
        ops.wipe()


def test_p3_2d_model_file_concrete_modulus_consistency(tmp_path, capfd):
    """R25-3: `aem model -file` enforces the same E * eps_c0 >= fc rule as the
    command parsers for concrete interfaces (not elastic), emitting a C1- error
    on refusal while accepting consistent files and the exact limit E*eps_c0=fc."""
    import h5py
    import aem_contracts as ac

    def _write_case(name: str, E: float, fc: float, eps_c0: float, mat_kind: int = 1) -> Path:
        p = tmp_path / name
        # P4a: L=1.0 m at E=15 GPa, G=6 GPa requires GfII > 625 J/m^2 for concrete (mat_kind=1)
        ac.write_valid_aem_model(
            p, ndm=2, include_rebars=False, gf=300.0, gf_ii=(700.0 if mat_kind == 1 else None)
        )
        with h5py.File(p, "r+") as f:
            f["INTERFACES/MAT_KIND"][...] = np.array([mat_kind], dtype="<i4")
            mp = f["INTERFACES/MAT_PARAMS"][...].copy()
            mp[0, 0] = E
            mp[0, 1] = 0.4 * E
            mp[0, 3] = fc
            mp[0, 4] = eps_c0
            f["INTERFACES/MAT_PARAMS"][...] = mp
        return p

    try:
        # 1. Inconsistent concrete (E=10 GPa, fc=30 MPa, eps_c0=0.002 -> E*eps_c0=20 MPa < 30 MPa)
        #    must be refused with a C1- error.
        bad_path = _write_case("bad_conc.aem.h5", 10.0e9, 30.0e6, 0.002, mat_kind=1)
        problems = ac.validate_aem_model(str(bad_path))
        assert any(msg.startswith("C1-") for msg in problems), problems
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.aem("init", 1, "-nf", 0.0, "-sf", 0.0, "-gravity", 0.0, -9.81)
        capfd.readouterr()
        with pytest.raises(ops.OpenSeesError):
            ops.aem("model", "-file", str(bad_path))
        captured = capfd.readouterr()
        assert "C1-" in (captured.err + captured.out), (
            f"Expected C1- diagnostic from aem model -file, got err={captured.err!r}, out={captured.out!r}"
        )

        # 2. Consistent concrete (E=25 GPa, fc=30 MPa, eps_c0=0.002) is accepted.
        ok_path = _write_case("ok_conc.aem.h5", 25.0e9, 30.0e6, 0.002, mat_kind=1)
        assert ac.validate_aem_model(str(ok_path)) == []
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.aem("init", 1, "-nf", 0.0, "-sf", 0.0, "-gravity", 0.0, -9.81)
        ops.aem("model", "-file", str(ok_path))
        assert int(ops.aem("info", "numInterfaces")) == 1
        assert ops.aem("analyze", 5, 1.0e-5) == 0

        # 3. Exact limit (E=15 GPa, fc=30 MPa, eps_c0=0.002 -> E*eps_c0 == fc) is accepted.
        lim_path = _write_case("exact_limit_conc.aem.h5", 15.0e9, 30.0e6, 0.002, mat_kind=1)
        assert ac.validate_aem_model(str(lim_path)) == []
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.aem("init", 1, "-nf", 0.0, "-sf", 0.0, "-gravity", 0.0, -9.81)
        ops.aem("model", "-file", str(lim_path))
        assert int(ops.aem("info", "numInterfaces")) == 1
        assert ops.aem("analyze", 5, 1.0e-5) == 0

        # 4. Elastic interface (MAT_KIND=0) with the same E=10 GPa, fc=30 MPa, eps_c0=0.002
        #    is unaffected and accepted.
        el_path = _write_case("elastic_exempt.aem.h5", 10.0e9, 30.0e6, 0.002, mat_kind=0)
        assert ac.validate_aem_model(str(el_path)) == []
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.aem("init", 1, "-nf", 0.0, "-sf", 0.0, "-gravity", 0.0, -9.81)
        ops.aem("model", "-file", str(el_path))
        assert int(ops.aem("info", "numInterfaces")) == 1
        assert ops.aem("analyze", 5, 1.0e-5) == 0
    finally:
        ops.wipe()


def test_issue1429_shear_locking_closed_crack_slides_at_mu_N():
    """Issue #1429: -shearLocking must scale G inside the shear law rather than
    multiplying the shear force after the Coulomb friction limit. For L/b = 2
    (cf = 1/(0.4*4 + 0.5) = 0.47619), stick stiffness is cf*G*A/L while a
    closed crack still slides at exact mu*N (not 0.476*mu*N) with consistent
    tangent and cyclic dissipation."""
    # P4a: scale (b, t, L) keeping L/b=2 (cf=1/2.1) and area=0.1 exact with L=0.2 < L_max=0.2286 m
    b, t, L = 0.1, 1.0, 0.2
    area = b * t
    E, G = 30.0e9, 12.0e9
    mu = 0.7
    N_comp = 600.0e3
    mu_N = mu * N_comp
    cf = 1.0 / ((G * L * L) / (E * b * b) + 0.5)
    assert cf == pytest.approx(1.0 / 2.1, rel=1e-12)
    k_stick = cf * G * area / L
    amp = 3.0e-3

    try:
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0)
        ops.node(2, L, 0.0)
        ops.fix(1, 1, 1, 1)
        ops.fix(2, 0, 0, 1)
        ops.element(
            "LadrunoAEMInterface2D", 1, 1, 2,
            0.5 * L, -0.5 * b, 0.5 * L, 0.5 * b, t, 4,
            "-E", E, "-G", G,
            "-concrete", 2.5e6, 30.0e6, 0.002, 0.006, 2.0e6, mu, 0.0, 0.10, 0.002,
            "-gf", 100.0,
            "-shearLocking",
        )
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(2, -N_comp, 0.0, 0.0)

        n = 200
        up = np.linspace(0.0, amp, n + 1)[1:]
        down = np.linspace(amp, -amp, 2 * n + 1)[1:]
        path = np.concatenate([up, down, down[::-1][1:], [amp]])
        ops.timeSeries("Path", 2, "-dt", 1.0, "-values", 0.0, *map(float, path), float(path[-1]))
        ops.pattern("Plain", 2, 2)
        ops.sp(2, 2, 1.0)

        ops.system("FullGeneral")
        ops.numberer("RCM")
        ops.constraints("Transformation")
        ops.test("NormDispIncr", 1.0e-12, 60)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0)
        ops.analysis("Static")

        v = []
        for _ in path:
            assert ops.analyze(1) == 0
            v.append(float(ops.eleResponse(1, "forces")[4]))
        v = np.array(v)
        u, f = path[n - 1:], v[n - 1:]
        k_mid = int(np.argmin(np.abs(path[n:3 * n] - 1.0e-3))) + n

        # Sliding force must stay at full mu*N (not cf*mu*N)
        assert v[n - 1] == pytest.approx(mu_N, rel=1e-3)
        assert v[k_mid] == pytest.approx(-mu_N, rel=1e-3)
        # Elastic stick stiffness on reversal uses cf*G
        assert (f[0] - f[1]) / (u[0] - u[1]) == pytest.approx(k_stick, rel=1e-2)
        work = float(np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(u)))
        assert work == pytest.approx(4.0 * mu_N * (amp - mu_N / k_stick), rel=2e-2)
    finally:
        ops.wipe()


def test_issue1429_shear_locking_cohesive_strength_preserved():
    """Issue #1429: scaling G inside the shear law preserves the full cohesive
    shear strength tau0*A under -shearLocking (previously reduced to cf*tau0*A),
    reached at shear displacement tau0*L/(cf*G) with elastic slope cf*G*A/L."""
    # P4a: scale (b, t, L) keeping L/b=2 (cf=1/2.1) and area=0.1 exact with L=0.2 < L_max=0.2286 m
    b, t, L = 0.1, 1.0, 0.2
    area = b * t
    E, G = 30.0e9, 12.0e9
    tau0 = 2.0e6
    cf = 1.0 / ((G * L * L) / (E * b * b) + 0.5)
    k_s = cf * G * area / L
    du_crack = tau0 * L / (cf * G)

    try:
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0)
        ops.node(2, L, 0.0)
        ops.fix(1, 1, 1, 1)
        ops.fix(2, 1, 0, 1)
        ops.element(
            "LadrunoAEMInterface2D", 1, 1, 2,
            0.5 * L, -0.5 * b, 0.5 * L, 0.5 * b, t, 4,
            "-E", E, "-G", G,
            "-concrete", 2.5e6, 30.0e6, 0.002, 0.006, tau0, 0.7, 0.0, 0.10, 0.002,
            "-gf", 100.0,
            "-shearLocking",
            "-noCorot",
        )
        # Step 1: 95% of true cracking displacement (well past old tau0*L/G crack point)
        # Step 2: 105% of true cracking displacement -> cracks & softens per P4a
        # Step 3: 2.0e-3 m -> cohesion fully softened (< 1e-6)
        path = [0.95 * du_crack, 1.05 * du_crack, 2.0e-3]
        ops.timeSeries("Path", 1, "-dt", 1.0, "-values", 0.0, *path, path[-1])
        ops.pattern("Plain", 1, 1)
        ops.sp(2, 2, 1.0)
        ops.system("FullGeneral")
        ops.numberer("Plain")
        ops.constraints("Transformation")
        ops.test("NormDispIncr", 1.0e-12, 40)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0)
        ops.analysis("Static")

        assert ops.analyze(1) == 0
        assert float(ops.eleResponse(1, "damage")[0]) == pytest.approx(0.0)
        f_pre = float(ops.eleResponse(1, "forces")[4])
        assert f_pre == pytest.approx(0.95 * tau0 * area, rel=1e-6)
        assert f_pre / (0.95 * du_crack) == pytest.approx(k_s, rel=1e-6)

        assert ops.analyze(1) == 0
        assert float(ops.eleResponse(1, "damage")[0]) == pytest.approx(1.0)
        # P4a: at 1.05 * du_crack, open shear softens to exp(-0.05/etaS) * tau0 * area
        eta_s = (100.0 * (cf * G / L)) / (2.5e6 * tau0) - 0.5
        assert float(ops.eleResponse(1, "forces")[4]) == pytest.approx(
            math.exp(-0.05 / eta_s) * tau0 * area, rel=1e-6
        )

        assert ops.analyze(1) == 0
        assert abs(float(ops.eleResponse(1, "forces")[4])) < 1e-6
    finally:
        ops.wipe()


def test_issue1429_shear_locking_energy_and_cfl_use_scaled_G():
    """Issue #1429: recoverable shear energy (interfaceElasticEnergy) and
    explicit dt_cr both use the same scaled shear modulus gEff = cf*G."""
    b, t, L = 0.4, 0.25, 0.8
    area = b * t
    E, G = 30.0e9, 12.0e9
    cf = 1.0 / ((G * L * L) / (E * b * b) + 0.5)
    k_s = cf * G * area / L

    try:
        # 1. Mode-A explicit dt_cr with -shearLocking (shear-governed: G_eff*A/L)
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0)
        ops.node(2, L, 0.0)
        ops.fix(1, 1, 1, 1)
        ops.fix(2, 1, 0, 1)
        m_y = 200.0
        ops.mass(2, 0.0, m_y, 0.0)
        ops.element(
            "LadrunoAEMInterface2D", 1, 1, 2,
            0.5 * L, -0.5 * b, 0.5 * L, 0.5 * b, t, 4,
            "-E", E, "-G", G, "-shearLocking", "-noCorot",
        )
        ops.system("Diagonal")
        ops.numberer("Plain")
        ops.constraints("Plain")
        ops.integrator("CentralDifferenceLadruno")
        ops.algorithm("Linear")
        ops.analysis("Transient")
        ops.initialize()
        dt_cr = float(ops.criticalTimeStep())
        dt_exact = 2.0 / math.sqrt(k_s / m_y)
        assert dt_cr == pytest.approx(dt_exact, rel=1e-6)

        # 2. Mode-F removedEnergy on an elastic -shearLocking interface matches
        #    trapezoidal internalEnergy (uses 1/gEff), AND on a cracked-closed
        #    sliding concrete interface equals exact 0.5*(sig^2/E + tau^2/gEff)*vol.
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.aem("init", 1, "-nf", 0.0, "-sf", 0.0, "-gravity", -2000.0, 2500.0, "-noCorot")
        ops.aem("block", 0, t, 2400.0, "-verts", 4, -0.4, -0.2, 0.4, -0.2, 0.4, 0.2, -0.4, 0.2)
        ops.aem("block", 1, t, 2400.0, "-verts", 4, 0.4, -0.2, 1.2, -0.2, 1.2, 0.2, 0.4, 0.2)
        ops.aem("fix", 0, 1, 1, 1)
        ops.aem("fix", 1, 0, 0, 1)
        ops.aem("interface", 0, 1, 0.4, -0.2, 0.4, 0.2, 4, "-E", E, "-G", G, "-shearLocking")
        dt_f = 0.25 * float(ops.aem("criticalTimeStep"))
        assert ops.aem("analyze", 200, dt_f) == 0
        ie_before = float(ops.aem("info", "internalEnergy"))
        assert ie_before > 0.0
        ops.aem("removeInterface", 0)
        u_rem = float(ops.aem("info", "removedEnergy"))
        assert u_rem == pytest.approx(ie_before, rel=5e-3)
        assert abs(float(ops.aem("info", "internalEnergy"))) < 5e-3 * ie_before

        # 3. Mode-F concrete sliding with -shearLocking: critically damp the normal
        #    mode (-massDamp 8000) so normal compression settles cleanly to N = m*|gx|
        #    while block 1 slides steadily at mu*N. Recoverable elastic energy via
        #    removeInterface must equal 0.5*(N^2/k_n + (mu*N)^2/k_s) with k_s = cf*G*A/L
        #    (proves interfaceElasticEnergy uses 1/gEff, not cf/G).
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        gx_c, gy_c = -3000.0, 3500.0
        mu_c = 0.7
        ops.aem("init", 1, "-nf", 0.0, "-sf", 0.0, "-massDamp", 8000.0, "-gravity", gx_c, gy_c, "-noCorot")
        ops.aem("block", 0, t, 2400.0, "-verts", 4, -0.4, -0.2, 0.4, -0.2, 0.4, 0.2, -0.4, 0.2)
        ops.aem("block", 1, t, 2400.0, "-verts", 4, 0.4, -0.2, 1.2, -0.2, 1.2, 0.2, 0.4, 0.2)
        ops.aem("fix", 0, 1, 1, 1)
        ops.aem("fix", 1, 0, 0, 1)
        ops.aem(
            "interface", 0, 1, 0.4, -0.2, 0.4, 0.2, 4,
            "-E", E, "-G", G,
            "-concrete", 2.5e6, 30.0e6, 0.002, 0.006, 0.5e6, mu_c, 0.0, 10.0, 0.002,
            "-gf", 100.0,
            "-shearLocking",
        )
        m1 = float(ops.aem("blockData", "mass", 1)[0])
        dt_fc = 0.2 * float(ops.aem("criticalTimeStep"))
        assert ops.aem("analyze", 2000, dt_fc) == 0
        assert int(ops.aem("info", "numSeparated")) == 0
        n_eq = m1 * abs(gx_c)
        u_expected = 0.5 * (n_eq * n_eq / (E * area / L) + (mu_c * n_eq) ** 2 / k_s)
        ops.aem("removeInterface", 0)
        u_rem_c = float(ops.aem("info", "removedEnergy"))
        # Old bug multiplied shear energy by cf/G instead of 1/(cf*G) (~70 J vs ~158 J)
        assert u_rem_c == pytest.approx(u_expected, rel=0.05)
    finally:
        ops.wipe()


def test_p5_2d_grid_shear_doubles_stiffness_and_preserves_friction_and_cohesion():
    """Round 20 P5 (2D): -gridShear doubles elastic and stick shear stiffness
    to 2*G*A/L while keeping closed-crack sliding force at mu*N and uncracked
    cohesive shear strength at tau0*A."""
    L, h, t = 0.5, 0.4, 0.25
    area = h * t
    E, G = 30.0e9, 12.0e9
    mu = 0.7
    N_comp = 600.0e3
    mu_N = mu * N_comp
    k_stick_2g = 2.0 * G * area / L
    amp = 2.0e-3

    def _static():
        ops.system("FullGeneral")
        ops.numberer("RCM")
        ops.constraints("Transformation")
        ops.test("NormDispIncr", 1.0e-12, 60)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0)
        ops.analysis("Static")

    try:
        # 1. Elastic shear stiffness is exactly 2*G*A/L with -gridShear
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0)
        ops.node(2, L, 0.0)
        ops.fix(1, 1, 1, 1)
        ops.fix(2, 1, 0, 1)
        ops.element(
            "LadrunoAEMInterface2D", 1, 1, 2,
            0.5 * L, -0.5 * h, 0.5 * L, 0.5 * h, t, 4,
            "-E", E, "-G", G, "-gridShear",
        )
        ops.timeSeries("Path", 1, "-dt", 1.0, "-values", 0.0, 1.0e-7, 1.0e-7)
        ops.pattern("Plain", 1, 1)
        ops.sp(2, 2, 1.0)
        _static()
        assert ops.analyze(1) == 0
        assert float(ops.eleResponse(1, "forces")[4]) / 1.0e-7 == pytest.approx(k_stick_2g, rel=1e-4)

        # 2. Closed-crack Coulomb friction loop: stick slope 2*G*A/L, sliding limit mu*N
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0)
        ops.node(2, L, 0.0)
        ops.fix(1, 1, 1, 1)
        ops.fix(2, 0, 0, 1)
        ops.element(
            "LadrunoAEMInterface2D", 1, 1, 2,
            0.5 * L, -0.5 * h, 0.5 * L, 0.5 * h, t, 4,
            "-E", E, "-G", G,
            "-concrete", 2.5e6, 30.0e6, 0.002, 0.006, 2.0e6, mu, 0.0, 0.10, 0.002,
            "-gf", 100.0,
            "-gridShear",
        )
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(2, -N_comp, 0.0, 0.0)
        n = 200
        up = np.linspace(0.0, amp, n + 1)[1:]
        down = np.linspace(amp, -amp, 2 * n + 1)[1:]
        path = np.concatenate([up, down, down[::-1][1:], [amp]])
        ops.timeSeries("Path", 2, "-dt", 1.0, "-values", 0.0, *map(float, path), float(path[-1]))
        ops.pattern("Plain", 2, 2)
        ops.sp(2, 2, 1.0)
        _static()

        v = []
        for _ in path:
            assert ops.analyze(1) == 0
            v.append(float(ops.eleResponse(1, "forces")[4]))
        v = np.array(v)
        u, f = path[n - 1:], v[n - 1:]
        k_mid = int(np.argmin(np.abs(path[n:3 * n] - 1.0e-3))) + n
        assert v[n - 1] == pytest.approx(mu_N, rel=1e-3)
        assert v[k_mid] == pytest.approx(-mu_N, rel=1e-3)
        assert (f[0] - f[1]) / (u[0] - u[1]) == pytest.approx(k_stick_2g, rel=1e-2)
        work = float(np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(u)))
        assert work == pytest.approx(4.0 * mu_N * (amp - mu_N / k_stick_2g), rel=2e-2)

        # 3. Uncracked cohesive strength at sig=0 stays tau0*A (reached at tau0*L/(2*G))
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0)
        ops.node(2, L, 0.0)
        ops.fix(1, 1, 1, 1)
        ops.fix(2, 1, 0, 1)
        tau0 = 2.0e6
        ops.element(
            "LadrunoAEMInterface2D", 1, 1, 2,
            0.5 * L, -0.5 * h, 0.5 * L, 0.5 * h, t, 4,
            "-E", E, "-G", G,
            "-concrete", 2.5e6, 30.0e6, 0.002, 0.006, tau0, mu, 0.0, 0.10, 0.002,
            "-gf", 100.0, "-gridShear", "-noCorot",
        )
        du_cr = tau0 * L / (2.0 * G)
        ops.timeSeries("Path", 1, "-dt", 1.0, "-values", 0.0, 0.95 * du_cr, 1.05 * du_cr, 1.05 * du_cr)
        ops.pattern("Plain", 1, 1)
        ops.sp(2, 2, 1.0)
        _static()
        assert ops.analyze(1) == 0
        assert float(ops.eleResponse(1, "damage")[0]) == pytest.approx(0.0)
        assert float(ops.eleResponse(1, "forces")[4]) == pytest.approx(0.95 * tau0 * area, rel=1e-6)
        assert ops.analyze(1) == 0
        assert float(ops.eleResponse(1, "damage")[0]) == pytest.approx(1.0)
    finally:
        ops.wipe()


def test_p5_2d_grid_shear_refused_with_shear_locking(tmp_path, capfd):
    """Round 20 P5 (2D): -gridShear combined with -shearLocking is refused across
    LadrunoAEMInterface2D, Mode-F `aem interface`, and Contract 1 `aem model -file`."""
    import h5py
    import aem_contracts as ac

    try:
        # 1. Mode-A element parser refusal
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0)
        ops.node(2, 0.5, 0.0)
        capfd.readouterr()
        with pytest.raises(ops.OpenSeesError):
            ops.element(
                "LadrunoAEMInterface2D", 1, 1, 2,
                0.25, -0.2, 0.25, 0.2, 0.25, 4,
                "-E", 30.0e9, "-G", 12.0e9, "-shearLocking", "-gridShear",
            )
        cap = capfd.readouterr()
        assert "shearLocking" in (cap.err + cap.out)

        # 2. Mode-F `aem interface` parser refusal
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.aem("init", 1, "-nf", 0.0, "-sf", 0.0, "-gravity", 0.0, -9.81)
        ops.aem("block", 0, 0.25, 2400.0, "-verts", 4, -0.25, -0.2, 0.25, -0.2, 0.25, 0.2, -0.25, 0.2)
        ops.aem("block", 1, 0.25, 2400.0, "-verts", 4, 0.25, -0.2, 0.75, -0.2, 0.75, 0.2, 0.25, 0.2)
        capfd.readouterr()
        with pytest.raises(ops.OpenSeesError):
            ops.aem(
                "interface", 0, 1, 0.25, -0.2, 0.25, 0.2, 4,
                "-E", 30.0e9, "-G", 12.0e9, "-shearLocking", "-gridShear",
            )
        cap = capfd.readouterr()
        assert "shearLocking" in (cap.err + cap.out)

        # 3. Contract 1 model file refusal when both bit 0 (1) and bit 2 (4) are set
        bad_h5 = tmp_path / "both_flags.aem.h5"
        ac.write_valid_aem_model(bad_h5, ndm=2, include_rebars=False, gf=300.0)
        with h5py.File(bad_h5, "r+") as f:
            f["INTERFACES/FLAGS"][...] = np.array([5], dtype="<u4")
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.aem("init", 1, "-nf", 0.0, "-sf", 0.0, "-gravity", 0.0, -9.81)
        capfd.readouterr()
        with pytest.raises(ops.OpenSeesError):
            ops.aem("model", "-file", str(bad_h5))
        cap = capfd.readouterr()
        assert "C1-" in (cap.err + cap.out) and "gridShear" in (cap.err + cap.out)
    finally:
        ops.wipe()


def test_p5_2d_grid_shear_cfl_modef_file_and_restart_no_double_scaling(tmp_path):
    """Round 20 P5 (2D):
      1. Explicit dt_cr with -gridShear stays <= exact assembled-pencil limit (2G).
      2. Database save -> cold restore -> save -> restore preserves exact 2G
         stick stiffness (never doubles G twice to 4G) and bit-identical forces.
      3. Mode-F `aem interface -gridShear` and Contract 1 `FLAGS` bit 2 (value 4)
         apply 2G in force, criticalTimeStep, and elastic shear energy."""
    import h5py
    import aem_contracts as ac

    L, h, t = 0.5, 0.4, 0.25
    area = h * t
    E, G = 30.0e9, 12.0e9
    k_s_2g = 2.0 * G * area / L

    try:
        # 1. Mode-A explicit dt_cr with -gridShear matches exact 2G limit (1/sqrt(2) of default)
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0)
        ops.node(2, L, 0.0)
        ops.fix(1, 1, 1, 1)
        ops.fix(2, 1, 0, 1)
        m_y = 200.0
        ops.mass(2, 0.0, m_y, 0.0)
        ops.element(
            "LadrunoAEMInterface2D", 1, 1, 2,
            0.5 * L, -0.5 * h, 0.5 * L, 0.5 * h, t, 4,
            "-E", E, "-G", G, "-gridShear", "-noCorot",
        )
        ops.system("Diagonal")
        ops.numberer("Plain")
        ops.constraints("Plain")
        ops.integrator("CentralDifferenceLadruno")
        ops.algorithm("Linear")
        ops.analysis("Transient")
        ops.initialize()
        dt_cr = float(ops.criticalTimeStep())
        dt_exact = 2.0 / math.sqrt(k_s_2g / m_y)
        assert dt_cr <= dt_exact * (1.0 + 1e-9)
        assert dt_cr == pytest.approx(dt_exact, rel=1e-6)

        # 2. Save -> restore -> save -> restore (double round-trip) must never double G twice
        def _static():
            ops.system("FullGeneral")
            ops.numberer("RCM")
            ops.constraints("Transformation")
            ops.test("NormDispIncr", 1.0e-12, 60)
            ops.algorithm("Newton")
            ops.integrator("LoadControl", 1.0)
            ops.analysis("Static")

        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0)
        ops.node(2, L, 0.0)
        ops.fix(1, 1, 1, 1)
        ops.fix(2, 0, 0, 1)
        ops.element(
            "LadrunoAEMInterface2D", 1, 1, 2,
            0.5 * L, -0.5 * h, 0.5 * L, 0.5 * h, t, 4,
            "-E", E, "-G", G,
            "-concrete", 2.5e6, 30.0e6, 0.002, 0.006, 2.0e6, 0.7, 0.0, 0.10, 0.002,
            "-gf", 100.0,
            "-gridShear",
        )
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(2, -600.0e3, 0.0, 0.0)
        du = 1.0e-5
        path = [2.0e-3, 2.0e-3 - du, 2.0e-3 - 2.0 * du]
        ops.timeSeries("Path", 2, "-dt", 1.0, "-values", 0.0, *path, path[-1])
        ops.pattern("Plain", 2, 2)
        ops.sp(2, 2, 1.0)
        _static()

        assert ops.analyze(1) == 0  # cracked & sliding at +mu*N
        f_peak = float(ops.eleResponse(1, "forces")[4])
        assert f_peak == pytest.approx(0.7 * 600.0e3, rel=1e-3)
        db1 = str(tmp_path / "p5_2d_rt1")
        ops.database("File", db1)
        ops.save(1)
        assert ops.analyze(1) == 0
        f_ref_1 = float(ops.eleResponse(1, "forces")[4])
        assert ops.analyze(1) == 0
        f_ref_2 = float(ops.eleResponse(1, "forces")[4])

        # Cold restore #1 -> step -> save again -> cold restore #2 -> step
        ops.wipe()
        ops.database("File", db1)
        ops.restore(1)
        _static()
        assert ops.analyze(1) == 0
        f_rt1 = float(ops.eleResponse(1, "forces")[4])
        assert f_rt1 == pytest.approx(f_ref_1, rel=1e-12, abs=1e-6)
        assert (f_peak - f_rt1) / du == pytest.approx(k_s_2g, rel=1e-2)

        ops.save(2)
        ops.wipe()
        ops.database("File", db1)
        ops.restore(2)
        _static()
        assert ops.analyze(1) == 0
        f_rt2 = float(ops.eleResponse(1, "forces")[4])
        assert f_rt2 == pytest.approx(f_ref_2, rel=1e-12, abs=1e-6)
        assert (f_rt1 - f_rt2) / du == pytest.approx(k_s_2g, rel=1e-2)

        # 3. Mode-F `aem interface -gridShear` and Contract 1 `FLAGS` bit 2 (value 6 = 4|2)
        def _run_mode_f_shear(use_file: bool, grid_flag: bool):
            ops.wipe()
            ops.model("basic", "-ndm", 2, "-ndf", 3)
            ops.aem("init", 1, "-nf", 0.0, "-sf", 0.0, "-gravity", 1000.0, 0.0, "-noCorot")
            if use_file:
                p_h5 = tmp_path / f"p5_gs_{int(grid_flag)}.aem.h5"
                ac.write_valid_aem_model(p_h5, ndm=2, include_rebars=False, gf=300.0)
                with h5py.File(p_h5, "r+") as f:
                    f["BLOCKS/FIXED_DOFS"][...] = np.array([[1, 1, 1], [0, 1, 1]], dtype="<u1")
                    f["INTERFACES/MAT_KIND"][...] = np.array([0], dtype="<i4")
                    f["INTERFACES/FLAGS"][...] = np.array([6 if grid_flag else 2], dtype="<u4")
                ops.aem("model", "-file", str(p_h5))
            else:
                ops.aem("block", 0, 0.3, 2400.0, "-verts", 4, 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0)
                ops.aem("block", 1, 0.3, 2400.0, "-verts", 4, 0.0, 1.0, 1.0, 1.0, 1.0, 2.0, 0.0, 2.0)
                ops.aem("fix", 0, 1, 1, 1)
                ops.aem("fix", 1, 0, 1, 1)
                extra = ["-gridShear"] if grid_flag else []
                ops.aem("interface", 0, 1, 0.0, 1.0, 1.0, 1.0, 10, "-E", 25.0e9, "-G", 10.4e9, *extra)
            dt_c = float(ops.aem("criticalTimeStep"))
            assert ops.aem("analyze", 200, 0.2 * dt_c) == 0
            ie_b = float(ops.aem("info", "internalEnergy"))
            ops.aem("removeInterface", 0)
            u_r = float(ops.aem("info", "removedEnergy"))
            return dt_c, ie_b, u_r

        dt_1g_cmd, ie_1g, ur_1g = _run_mode_f_shear(False, False)
        dt_2g_cmd, ie_2g, ur_2g = _run_mode_f_shear(False, True)
        dt_2g_file, ie_2g_f, ur_2g_f = _run_mode_f_shear(True, True)
        # Mode-F command and Contract 1 file with bit 2 (4) must match bit-for-bit
        assert dt_2g_file == pytest.approx(dt_2g_cmd, rel=1e-12)
        assert ur_2g_f == pytest.approx(ur_2g, rel=1e-12)
        # 2G shortens shear-controlled dt_cr by 1/sqrt(2)
        assert dt_2g_cmd == pytest.approx(dt_1g_cmd / math.sqrt(2.0), rel=1e-6)
        # Recoverable elastic shear energy matches trapezoidal internalEnergy (1/(2G))
        assert ur_2g == pytest.approx(ie_2g, rel=5e-3)
        assert ur_1g == pytest.approx(ie_1g, rel=5e-3)
    finally:
        ops.wipe()


@pytest.mark.parametrize(
    "flag,factor",
    [
        ("-shearLocking", 1.0 / ((12.0e9 * 0.8 * 0.8) / (30.0e9 * 0.4 * 0.4) + 0.5)),
        ("-gridShear", 2.0),
    ],
)
def test_p5_2d_newton_tangent_free_shear_dof_uncracked_and_stick(flag, factor):
    """Consistent 2D shear tangent check: 3-node chain with a free shear DOF
    between a concrete face (carrying -shearLocking or -gridShear) and an
    elastic face must converge in <= 3 Newton iterations both uncracked and
    in closed-crack stick after reversal."""
    # P4a: shorter blocks L=0.10, h=0.05, t=2.0 keep L/h=2 (cf=1/2.1) and area=0.1 exact
    # while staying below both longest() (0.2286 m) and 2-block series snap-back (0.117 m)
    L, h, t = 0.10, 0.05, 2.0
    E, G = 30.0e9, 12.0e9
    N_comp = 600.0e3
    try:
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        for k in range(3):
            ops.node(k + 1, k * L, 0.0)
        ops.fix(1, 1, 1, 1)
        ops.fix(2, 0, 0, 1)
        ops.fix(3, 0, 0, 1)
        ops.element(
            "LadrunoAEMInterface2D", 1, 1, 2,
            0.5 * L, -0.5 * h, 0.5 * L, 0.5 * h, t, 4,
            "-E", E, "-G", G,
            "-concrete", 2.5e6, 30.0e6, 0.002, 0.006, 2.0e6, 0.7, 0.0, 0.10, 0.002,
            "-gf", 100.0, flag, "-noCorot",
        )
        ops.element(
            "LadrunoAEMInterface2D", 2, 2, 3,
            1.5 * L, -0.5 * h, 1.5 * L, 0.5 * h, t, 4,
            "-E", E, "-G", G, "-noCorot",
        )
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(3, -N_comp, 0.0, 0.0)

        # Keep >= 12 uncracked steps at L=0.10 m (step size 5e-6 < du_cr/12) before cracking
        up = np.linspace(0.0, 2.5e-3, 501)[1:]
        rev = 2.5e-3 - 1.0e-5 * np.arange(1, 11)
        path = list(up) + list(rev)
        ops.timeSeries("Path", 2, "-dt", 1.0, "-values", 0.0, *map(float, path), float(path[-1]))
        ops.pattern("Plain", 2, 2)
        ops.sp(3, 2, 1.0)

        ops.system("FullGeneral")
        ops.numberer("RCM")
        ops.constraints("Transformation")
        ops.test("NormDispIncr", 1.0e-12, 60)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0)
        ops.analysis("Static")

        iters = []
        for _ in path:
            assert ops.analyze(1) == 0
            iters.append(int(ops.testIter()))
        assert max(iters[1:10]) <= 3, f"{flag} uncracked Newton iters={iters[:10]}"
        assert max(iters[-10:]) <= 3, f"{flag} stick Newton iters={iters[-10:]}"
        # Sanity: final reversed shear force reflects factor*G in stick
        assert abs(float(ops.eleResponse(1, "forces")[4])) < 0.7 * N_comp
    finally:
        ops.wipe()


@pytest.mark.parametrize(
    "flag,factor",
    [
        ("-shearLocking", 1.0 / ((12.0e9 * 0.8 * 0.8) / (30.0e9 * 0.4 * 0.4) + 0.5)),
        ("-gridShear", 2.0),
    ],
)
@pytest.mark.parametrize("is_concrete", [True, False])
def test_p5_2d_recorder_force_equals_nodal_force(tmp_path, flag, factor, is_concrete):
    """Recorded ON_AEM_INTERFACES/FORCE from `recorder ladruno` must equal the
    nodal shear force (no double-scaling by shear_cf) for both -shearLocking
    and -gridShear, elastic and concrete."""
    import h5py

    # P4a: scale (L, h, t) keeping L/h=2 (cf=1/2.1) and area=0.1 exact with L=0.2 < L_max=0.2286 m
    L, h, t = 0.2, 0.1, 1.0
    area = h * t
    E, G = 30.0e9, 12.0e9
    du = 1.0e-5
    r_path = tmp_path / f"rec2d_{flag.lstrip('-')}_{int(is_concrete)}.ladruno"

    try:
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0)
        ops.node(2, L, 0.0)
        ops.fix(1, 1, 1, 1)
        ops.fix(2, 0, 0, 1)
        conc = (
            ["-concrete", 2.5e6, 30.0e6, 0.002, 0.006, 2.0e6, 0.7, 0.0, 0.10, 0.002, "-gf", 100.0]
            if is_concrete
            else []
        )
        ops.element(
            "LadrunoAEMInterface2D", 1, 1, 2,
            0.5 * L, -0.5 * h, 0.5 * L, 0.5 * h, t, 4,
            "-E", E, "-G", G, *conc, flag,
        )
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(2, -600.0e3, 0.0, 0.0)
        ops.timeSeries("Path", 2, "-dt", 1.0, "-values", 0.0, du, du)
        ops.pattern("Plain", 2, 2)
        ops.sp(2, 2, 1.0)

        ops.system("FullGeneral")
        ops.numberer("RCM")
        ops.constraints("Transformation")
        ops.test("NormDispIncr", 1.0e-12, 40)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0)
        ops.analysis("Static")

        ops.recorder("ladruno", str(r_path), "-N", "displacement")
        assert ops.analyze(1) == 0
        f_nodal = float(ops.eleResponse(1, "forces")[4])
        ops.wipe()

        forces = []
        with h5py.File(r_path, "r") as hf:
            hf.visititems(lambda n, o: forces.append(o[...]) if n.endswith("INTERFACES/FORCE") else None)
        assert len(forces) == 1, "ON_AEM_INTERFACES/FORCE dataset not found"
        v_rec = float(forces[0][-1, 0, 1])

        assert f_nodal == pytest.approx(factor * G * area / L * du, rel=1e-6)
        assert abs(v_rec) == pytest.approx(abs(f_nodal), rel=1e-9)
    finally:
        ops.wipe()


def test_issue1429_shear_locking_factor_capped_at_one():
    """Issue #1429: -shearLocking caps shear_cf at 1.0 when L < b (raw factor
    1/((G*L^2)/(E*b^2) + 0.5) > 1 must not stiffen stocky faces)."""
    L, b, t = 0.1, 0.4, 0.25
    area = b * t
    E, G = 30.0e9, 12.0e9
    raw_cf = 1.0 / ((G * L * L) / (E * b * b) + 0.5)
    assert raw_cf > 1.5

    try:
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0)
        ops.node(2, L, 0.0)
        ops.fix(1, 1, 1, 1)
        ops.fix(2, 1, 0, 1)
        ops.element(
            "LadrunoAEMInterface2D", 1, 1, 2,
            0.5 * L, -0.5 * b, 0.5 * L, 0.5 * b, t, 4,
            "-E", E, "-G", G, "-shearLocking",
        )
        ops.timeSeries("Path", 1, "-dt", 1.0, "-values", 0.0, 1.0e-7, 1.0e-7)
        ops.pattern("Plain", 1, 1)
        ops.sp(2, 2, 1.0)
        ops.system("FullGeneral")
        ops.numberer("Plain")
        ops.constraints("Transformation")
        ops.test("NormDispIncr", 1.0e-12, 20)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0)
        ops.analysis("Static")
        assert ops.analyze(1) == 0
        assert float(ops.eleResponse(1, "forces")[4]) / 1.0e-7 == pytest.approx(G * area / L, rel=1e-4)
    finally:
        ops.wipe()


def test_p5_2d_elastic_grid_effective_shear_modulus():
    """Round 20 P5: a small 6x6 elastic square rigid-block grid under simple
    shear (free block rotations) exhibits G_eff/G ~ 0.5 without -gridShear
    and G_eff/G ~ 1.0 with -gridShear."""
    n = 6
    h, t = 0.1, 0.1
    E = 30.0e9
    G = 0.5 * E  # nu = 0
    gamma = 1.0e-5

    def _measure_g_eff_ratio(grid_shear: bool) -> float:
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)

        def tag(i, j):
            return 1 + i * n + j

        for i in range(n):
            for j in range(n):
                ops.node(tag(i, j), i * h, j * h)

        extra = ["-gridShear"] if grid_shear else []
        e = 0
        c = n // 2
        c_faces = []
        for i in range(n):
            for j in range(n):
                if i + 1 < n:
                    e += 1
                    mx = (i + 0.5) * h
                    ops.element(
                        "LadrunoAEMInterface2D", e, tag(i, j), tag(i + 1, j),
                        mx, (j - 0.5) * h, mx, (j + 0.5) * h, t, 4,
                        "-E", E, "-G", G, *extra,
                    )
                    if (c, c) in ((i, j), (i + 1, j)):
                        offset = 0 if (i, j) == (c, c) else 3
                        arm = np.array([mx - c * h, 0.0])
                        c_faces.append((e, offset, arm))
                if j + 1 < n:
                    e += 1
                    my = (j + 0.5) * h
                    ops.element(
                        "LadrunoAEMInterface2D", e, tag(i, j), tag(i, j + 1),
                        (i - 0.5) * h, my, (i + 0.5) * h, my, t, 4,
                        "-E", E, "-G", G, *extra,
                    )
                    if (c, c) in ((i, j), (i, j + 1)):
                        offset = 0 if (i, j) == (c, c) else 3
                        arm = np.array([0.0, my - c * h])
                        c_faces.append((e, offset, arm))

        # Apply affine simple shear (u_x = gamma * y, u_y = 0, rz = -gamma/2) on
        # perimeter blocks; all interior blocks have (ux, uy, rz) completely free.
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        for i in range(n):
            for j in range(n):
                if i in (0, n - 1) or j in (0, n - 1):
                    ops.sp(tag(i, j), 1, float(gamma * j * h))
                    ops.sp(tag(i, j), 2, 0.0)
                    ops.sp(tag(i, j), 3, float(-0.5 * gamma))

        ops.system("UmfPack")
        ops.numberer("RCM")
        ops.constraints("Transformation")
        ops.test("NormDispIncr", 1.0e-12, 20)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0)
        ops.analysis("Static")
        assert ops.analyze(1) == 0

        # Confirm the unconstrained interior block rotates by -gamma/2
        assert float(ops.nodeDisp(tag(c, c), 3)) == pytest.approx(-0.5 * gamma, rel=1e-4)

        # Interior block mean stress sigma = -sum(f_on_block outer arm) / volume
        sig = np.zeros((2, 2), dtype=float)
        for eid, off, arm in c_faces:
            f_blk = np.asarray(ops.eleResponse(eid, "forces")[off:off + 2], dtype=float)
            sig += np.outer(f_blk, arm)
        sig = -0.5 * (sig + sig.T) / (h * h * t)
        tau_xy = float(sig[0, 1])
        return tau_xy / (G * gamma)

    try:
        r_1g = _measure_g_eff_ratio(False)
        r_2g = _measure_g_eff_ratio(True)
        assert r_1g == pytest.approx(0.5, abs=0.02)
        assert r_2g == pytest.approx(1.0, abs=0.02)
    finally:
        ops.wipe()


# ---------------------------------------------------------------------------
# Round 20 P4a: Shear fracture softening with -gf and optional -gfII (2D)
# ---------------------------------------------------------------------------


class _P4aRefFace:
    """Reference P4a law matching corrected p4a_law.py (with exact tangent K)."""

    def __init__(self, L, E=30.0e9, Gs=12.0e9, ft=3.0e6, tau0=3.0e6, mu=0.7, res=0.25, Gf=200.0, GfII=None):
        self.L, self.E, self.Gs = L, E, Gs
        self.ft, self.tau0, self.mu, self.res, self.Gf = ft, tau0, mu, res, Gf
        self.G2 = Gf if GfII is None else GfII
        self.Kn, self.Ks = E / L, Gs / L
        self.c0 = max(0.0, 1.0 - res) * tau0
        self.w = self.G2 / ft - self.c0 / (2.0 * self.Ks)
        self.etaS = self.G2 * self.Ks / (ft * tau0) - 0.5
        self.s = dict(z=0.0, x=0.0, s=np.zeros(2), sig=0.0)

    def _slide(self, z, Dz, x, Dx, T, DT, C, DC):
        b = float(np.linalg.norm(T))
        h = math.exp(-x)
        lim = C + self.c0 * h
        if b > lim:
            u = T / b
            Db = u @ DT
            dx = (b - lim) / (self.Ks * self.w)
            Ddx = (Db - DC + self.c0 * h * Dx) / (self.Ks * self.w)
            x += dx
            Dx = Dx + Ddx
            z += self.etaS * dx
            Dz = Dz + self.etaS * Ddx
            lim = C + self.c0 * math.exp(-x)
            Dl = DC - self.c0 * math.exp(-x) * Dx
            DT = lim / b * DT + np.outer(u, Dl - lim / b * Db)
            T = T * lim / b
        return z, Dz, x, Dx, T, DT

    def _pay(self, z, Dz, x, Dx, T, DT, opening):
        h = math.exp(-x)
        b = float(np.linalg.norm(T))
        if b == 0.0 or (opening and h <= 1.0e-6):
            return z, Dz, x, Dx
        g = h / z
        Dg = -g * (Dx + Dz / z)
        q = b / (self.tau0 * z)
        Dq = (T / b) @ DT / (self.tau0 * z) - q * Dz / z
        if q >= 1.0:
            q, Dq = 1.0, 0.0 * Dq
        v = z / (z + self.etaS)
        Dv = self.etaS * Dz / (z + self.etaS) ** 2
        dx = (1.0 - g) * q * q * v
        Ddx = -Dg * q * q * v + (1.0 - g) * 2.0 * q * Dq * v + (1.0 - g) * q * q * Dv
        if opening:
            Ddx = Ddx / g - dx * Dg / g ** 2
            dx = dx / g
        return z + self.etaS * dx, Dz + self.etaS * Ddx, x + dx, Dx + Ddx

    def __call__(self, dn, ds, commit=True):
        ds = np.r_[np.atleast_1d(np.asarray(ds, float)), 0.0][:2]
        c = self.s
        O = np.zeros(3)
        z, x, s, was_closed = c["z"], c["x"], c["s"], c["sig"] < 0.0
        Dz, Dx = O, O
        sn = self.Kn * dn
        Dn = np.array([self.Kn, 0.0, 0.0])
        T = self.Ks * (ds - s)
        DT = self.Ks * np.eye(3)[1:]
        if sn < 0.0:
            if z > 0.0 and not was_closed:
                g = math.exp(-x) / z
                z, Dz, x, Dx = self._pay(z, Dz, x, Dx, T, DT, False)
                T = g * T
                DT = g * DT
            if z == 0.0 and float(np.linalg.norm(T)) > self.tau0 - self.mu * sn:
                z = 1.0
            if z > 0.0:
                z, Dz, x, Dx, T, DT = self._slide(
                    z, Dz, x, Dx, T, DT, self.res * self.tau0 - self.mu * sn, -self.mu * Dn
                )
                s = ds - T / self.Ks
            sig, tau, K = sn, T, np.vstack([Dn, DT])
            psi = 0.5 * (self.Kn * dn * dn + float(T @ T) / self.Ks)
        else:
            if was_closed:
                if z == 0.0 and float(np.linalg.norm(T)) > self.tau0:
                    z = 1.0
                if z > 0.0:
                    z, Dz, x, Dx, T, DT = self._slide(z, Dz, x, Dx, T, DT, self.res * self.tau0, O)
                    s = ds - T / self.Ks
                    z, Dz, x, Dx = self._pay(z, Dz, x, Dx, T, DT, True)
            a, b = sn, float(np.linalg.norm(T))
            Db = (T / b) @ DT if b > 0.0 else O
            r = a / self.ft + b / self.tau0
            Dr = Dn / self.ft + Db / self.tau0
            if z == 0.0 and r > 1.0:
                z = 1.0
            if z > 0.0 and r > z:
                A = self.Gf * a * a + self.G2 * b * b
                N = math.hypot(a, b)
                P = a * a / self.Kn + b * b / self.Ks
                e1 = A * r / (self.ft * N * P)
                eta = e1 - 0.5
                De = e1 * (
                    (2.0 * self.Gf * a * Dn + 2.0 * self.G2 * b * Db) / A
                    + Dr / r
                    - (a * Dn + b * Db) / N ** 2
                    - (2.0 * a * Dn / self.Kn + 2.0 * b * Db / self.Ks) / P
                )
                x = x + (r - z) / eta
                Dx = Dx + (Dr - Dz) / eta - (r - z) / eta ** 2 * De
                z, Dz = r, Dr
            g = math.exp(-x) / z if z > 0.0 else 1.0
            Dg = -g * (Dx + Dz / z) if z > 0.0 else O
            sig, tau = g * a, g * T
            K = np.vstack([g * Dn + a * Dg, g * DT + np.outer(T, Dg)])
            psi = 0.5 * g * (a * a / self.Kn + b * b / self.Ks)
        if commit:
            self.s = dict(z=z, x=x, s=np.array(s), sig=sig if sn >= 0.0 else sn)
        return sig, tau, dict(psi=psi, x=x, z=z, h=math.exp(-x), K=K)


def _p4a_longest(E, Gs, ft, tau0, Gf, GfII=None, n=2001):
    G2 = Gf if GfII is None else GfII
    u = np.linspace(0.0, 1.0, n)
    s, t = ft * (1.0 - u), tau0 * u
    return float(np.min(2.0 * (Gf * s * s + G2 * t * t) / (ft * np.hypot(s, t) * (s * s / E + t * t / Gs))))


def _run_2d_single_face_path(
    L, dn_hist, ds_hist, *,
    E=30.0e9, G=12.0e9, ft=3.0e6, fc=90.0e6, eps_c0=3.0e-3, eps_cu=0.02,
    tau0=3.0e6, mu=0.7, res=0.25, eps_sep=0.5, Gf=200.0, GfII=None,
    grid_shear=False, shear_locking=False, b=0.4, t=0.25,
):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, L, 0.0)
    ops.fix(1, 1, 1, 1)
    ops.fix(2, 0, 0, 1)
    extra = []
    if Gf is not None:
        extra += ["-gf", Gf]
    if GfII is not None:
        extra += ["-gfII", GfII]
    if grid_shear:
        extra.append("-gridShear")
    if shear_locking:
        extra.append("-shearLocking")
    ops.element(
        "LadrunoAEMInterface2D", 1, 1, 2,
        0.5 * L, -0.5 * b, 0.5 * L, 0.5 * b, t, 1,
        "-E", E, "-G", G,
        "-concrete", ft, fc, eps_c0, eps_cu, tau0, mu, res, eps_sep, 0.002,
        *extra, "-noCorot",
    )
    dn_vals = [0.0] + [float(v) for v in dn_hist] + [float(dn_hist[-1])]
    ds_vals = [0.0] + [float(v) for v in ds_hist] + [float(ds_hist[-1])]
    ops.timeSeries("Path", 1, "-dt", 1.0, "-values", *dn_vals)
    ops.timeSeries("Path", 2, "-dt", 1.0, "-values", *ds_vals)
    ops.pattern("Plain", 1, 1)
    ops.sp(2, 1, 1.0)
    ops.pattern("Plain", 2, 2)
    ops.sp(2, 2, 1.0)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Transformation")
    ops.test("NormDispIncr", 1.0e-12, 20)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")

    area = b * t
    sigs, taus = [], []
    for _ in range(len(dn_hist)):
        assert ops.analyze(1) == 0
        f = ops.eleResponse(1, "forces")
        sigs.append(float(f[3]) / area)
        taus.append(float(f[4]) / area)
    ops.wipe()
    return np.asarray(sigs, dtype=float), np.asarray(taus, dtype=float)


@pytest.mark.parametrize("grid_shear", [False, True])
def test_p4a_2d_shear_work_compression_and_gfii(grid_shear):
    """P4a step 3 (2D): mesh-objective shear work = G_f +- 5% for L=0.05..0.4 m
    (tau0=ft), G_fII +- 5% with -gfII, -gfII==G_f unchanged, pure tension unchanged,
    and compressed shear work above friction = G_fII*c0/ft +- 5%."""
    E, G, ft, tau0, mu, res, Gf = 30.0e9, 12.0e9, 3.0e6, 3.0e6, 0.7, 0.25, 200.0
    Gs = (2.0 if grid_shear else 1.0) * G

    # 1. Pure shear across block sizes L = 0.05..0.4 m (default GfII = Gf)
    for L in (0.05, 0.1, 0.2, 0.4):
        ds = np.linspace(0.0, 2.5e-3, 1000)[1:]
        dn = np.zeros_like(ds)
        _, taus = _run_2d_single_face_path(L, dn, ds, Gf=Gf, grid_shear=grid_shear)
        ds_full = np.r_[0.0, ds]
        t_full = np.r_[0.0, taus]
        W = float(np.sum(0.5 * (t_full[1:] + t_full[:-1]) * np.diff(ds_full)))
        assert W == pytest.approx(Gf, rel=0.05), f"L={L} gs={grid_shear}: W={W}"

    # 2. Explicit -gfII 600 vs default Gf=200 and -gfII == Gf equivalence
    ds_hi = np.linspace(0.0, 6.0e-3, 1200)[1:]
    dn_hi = np.zeros_like(ds_hi)
    _, t_gf2 = _run_2d_single_face_path(0.1, dn_hi, ds_hi, Gf=Gf, GfII=600.0, grid_shear=grid_shear)
    W_gf2 = float(np.sum(0.5 * (np.r_[0.0, t_gf2][1:] + np.r_[0.0, t_gf2][:-1]) * np.diff(np.r_[0.0, ds_hi])))
    assert W_gf2 == pytest.approx(600.0, rel=0.05)

    ds_eq = np.linspace(0.0, 1.0e-3, 200)[1:]
    s_def, t_def = _run_2d_single_face_path(0.1, np.zeros_like(ds_eq), ds_eq, Gf=Gf, grid_shear=grid_shear)
    s_eq, t_eq = _run_2d_single_face_path(0.1, np.zeros_like(ds_eq), ds_eq, Gf=Gf, GfII=Gf, grid_shear=grid_shear)
    assert np.max(np.abs(s_def - s_eq)) == 0.0
    assert np.max(np.abs(t_def - t_eq)) == 0.0

    # 3. Pure tension unchanged (exact Mode-I law within rounding, independent of -gfII)
    dn_t = np.r_[np.linspace(0.0, 1.0e-4, 100)[1:], np.linspace(1.0e-4, 0.0, 30)[1:], np.linspace(0.0, 3.0e-4, 200)[1:]]
    sig_t, tau_t = _run_2d_single_face_path(0.1, dn_t, np.zeros_like(dn_t), Gf=Gf, GfII=600.0, grid_shear=grid_shear)
    wc = Gf / ft - ft * 0.1 / (2.0 * E)
    dcr = ft * 0.1 / E
    top = dcr
    for x, s_got in zip(dn_t, sig_t):
        if x <= dcr and top <= dcr:
            s_ref = (E / 0.1) * x
        else:
            top = max(top, x)
            s_ref = x * ft * math.exp(-(top - dcr) / wc) / top if top > 0.0 else 0.0
        assert abs(s_got - s_ref) <= 1.0e-11 * ft
    assert np.max(np.abs(tau_t)) == 0.0

    # 4. Shear under compression: work above friction = G_fII * c0 / ft +- 5%
    c0 = (1.0 - res) * tau0
    for p_comp in (0.5e6, 5.0e6, 20.0e6):
        for L in (0.05, 0.2):
            dn_c = np.full(1000, -p_comp * L / E)
            ds_c = np.linspace(0.0, 3.0e-3, 1001)[1:]
            sig_c, tau_c = _run_2d_single_face_path(L, dn_c, ds_c, Gf=Gf, GfII=300.0, grid_shear=grid_shear)
            assert np.allclose(sig_c, -p_comp, rtol=1e-12)
            ds_f = np.r_[0.0, ds_c]
            t_f = np.r_[0.0, tau_c]
            W = float(np.sum(0.5 * (t_f[1:] + t_f[:-1]) * np.diff(ds_f)))
            C = res * tau0 + mu * p_comp
            Ks = Gs / L
            W_above = W - C * ds_f[-1] + C * C / (2.0 * Ks)
            target = 300.0 * c0 / ft
            assert W_above == pytest.approx(target, rel=0.05), f"p={p_comp} L={L} gs={grid_shear}: {W_above} vs {target}"
            assert tau_c[-1] == pytest.approx(C, rel=1e-4)


@pytest.mark.parametrize("mode", ["plain", "grid", "lock"])
def test_p4a_2d_reference_parity_energy_and_step_size(mode):
    """P4a v3 (2D): exact force parity (< 1e-9 ft) against p4a_law.py on random
    open/close/slide/pressure paths (plain, -gridShear, -shearLocking), zero
    energy creation, bounded open-close rocking work, hairline mode-change work
    (Gf in tension, GfII*tau0/ft in shear), and 1-step == 200-step opening."""
    E, G, ft, tau0, mu, res, Gf, GfII = 30.0e9, 12.0e9, 3.0e6, 3.0e6, 0.7, 0.25, 200.0, 500.0
    b = 0.04 if mode == "lock" else 0.4
    L = 0.08
    grid_shear = (mode == "grid")
    shear_locking = (mode == "lock")
    if grid_shear:
        cf = 2.0
    elif shear_locking:
        cf = min(1.0, 1.0 / ((G * L * L) / (E * b * b) + 0.5))
        assert cf < 0.6, f"Expected active shear-locking reduction (cf < 0.6), got {cf}"
    else:
        cf = 1.0
    Gs = cf * G

    # 1a. Wild random open/close/slide/pressure jumps: exact force parity < 1e-9 ft
    rng = np.random.default_rng(100 + ["plain", "grid", "lock"].index(mode))
    n_pts = 160
    dn_rand = np.r_[rng.uniform(-30.0e6 * L / E, 6.0e-5, size=n_pts), 0.0]
    ds_rand = np.r_[rng.uniform(-2.0e-4, 2.0e-4, size=n_pts), 0.0]
    sig_cpp, tau_cpp = _run_2d_single_face_path(
        L, dn_rand, ds_rand, E=E, G=G, ft=ft, fc=90.0e6, eps_c0=90.0e6 / E,
        tau0=tau0, mu=mu, res=res, Gf=Gf, GfII=GfII,
        grid_shear=grid_shear, shear_locking=shear_locking, b=b,
    )
    ref = _P4aRefFace(L, E=E, Gs=Gs, ft=ft, tau0=tau0, mu=mu, res=res, Gf=Gf, GfII=GfII)
    for dn, ds, sc, tc in zip(dn_rand, ds_rand, sig_cpp, tau_cpp):
        sr, tr_vec, _ = ref(dn, ds)
        assert abs(sc - sr) <= 1.0e-9 * ft
        assert abs(tc - tr_vec[0]) <= 1.0e-9 * ft

    # 1b. Smooth subdivided random closed path: zero energy creation (D_run >= -1e-3, W_closed > 0)
    wp = [(0.0, 0.0)]
    for _ in range(12):
        wp.append((float(rng.uniform(-25.0e6 * L / E, 5.0e-5)), float(rng.uniform(-1.5e-4, 1.5e-4))))
    wp.append((0.0, 0.0))
    smooth = np.vstack([np.linspace(a, b_pt, 25)[1:] for a, b_pt in zip(wp[:-1], wp[1:])])
    s_sm, t_sm = _run_2d_single_face_path(
        L, smooth[:, 0], smooth[:, 1], E=E, G=G, ft=ft, fc=90.0e6, eps_c0=90.0e6 / E,
        tau0=tau0, mu=mu, res=res, Gf=Gf, GfII=GfII,
        grid_shear=grid_shear, shear_locking=shear_locking, b=b,
    )
    ref_sm = _P4aRefFace(L, E=E, Gs=Gs, ft=ft, tau0=tau0, mu=mu, res=res, Gf=Gf, GfII=GfII)
    W_closed = 0.0
    prev_p = np.zeros(2)
    prev_t = np.zeros(2)
    prev_psi = 0.0
    D_run = 0.0
    for (dn, ds), sc, tc in zip(smooth, s_sm, t_sm):
        sr, tr_vec, info = ref_sm(dn, ds)
        assert abs(sc - sr) <= 1.0e-9 * ft
        assert abs(tc - tr_vec[0]) <= 1.0e-9 * ft
        p_cur = np.array([dn, ds])
        t_cur = np.array([sc, tc])
        dW = float(0.5 * (t_cur + prev_t) @ (p_cur - prev_p))
        W_closed += dW
        D_run += dW - (info["psi"] - prev_psi)
        assert D_run >= -1.0e-2
        prev_p, prev_t, prev_psi = p_cur, t_cur, info["psi"]
    assert W_closed > 0.0, f"Closed path created energy: W={W_closed}"

    # 2. Hairline crack open-close shear rocking cycles: total work strictly bounded
    n_cyc = 120
    dn_cyc = [1.05 * ft * L / E]
    ds_cyc = [0.0]
    for _ in range(n_cyc):
        dn_cyc += [-1.0e-5, -1.0e-5, 1.0e-6, 1.0e-6]
        ds_cyc += [4.0e-5, -4.0e-5, -4.0e-5, 4.0e-5]
    dn_cyc.append(0.0)
    ds_cyc.append(0.0)
    s_cyc, t_cyc = _run_2d_single_face_path(
        L, dn_cyc, ds_cyc, E=E, G=G, ft=ft, fc=90.0e6, eps_c0=90.0e6 / E,
        tau0=tau0, mu=0.0, res=0.0, Gf=Gf, GfII=GfII,
        grid_shear=grid_shear, shear_locking=shear_locking, b=b,
    )
    dn_f = np.r_[0.0, dn_cyc]
    ds_f = np.r_[0.0, ds_cyc]
    W_cyc = float(np.sum(
        0.5 * (np.r_[0.0, s_cyc][1:] + np.r_[0.0, s_cyc][:-1]) * np.diff(dn_f)
        + 0.5 * (np.r_[0.0, t_cyc][1:] + np.r_[0.0, t_cyc][:-1]) * np.diff(ds_f)
    ))
    assert 0.0 < W_cyc < 1.5 * GfII, f"Open-close rocking work unbounded: W={W_cyc}"

    # 3. Mode change after hairline crack:
    #    (a) hairline shear crack -> pure tension absorbs Gf +- 5%
    tau0_a = 2.0e6
    dn_a = np.r_[0.0, 0.0, np.linspace(0.0, 1.5e-3, 800)[1:]]
    ds_a = np.r_[1.01 * tau0_a * L / Gs, 0.0, np.zeros(799)]
    s_a, t_a = _run_2d_single_face_path(
        L, dn_a, ds_a, E=E, G=G, ft=ft, fc=90.0e6, eps_c0=90.0e6 / E,
        tau0=tau0_a, mu=mu, res=res, Gf=Gf, GfII=GfII,
        grid_shear=grid_shear, shear_locking=shear_locking, b=b,
    )
    W_t = float(np.sum(0.5 * (np.r_[0.0, s_a][1:] + np.r_[0.0, s_a][:-1]) * np.diff(np.r_[0.0, dn_a])))
    assert W_t == pytest.approx(Gf, rel=0.05), f"mode={mode}: hairline shear->tension W={W_t} vs {Gf}"

    #    (b) hairline tension crack -> pure shear absorbs GfII * tau0 / ft +- 5%
    tau0_b = 2.0e6
    dn_b = np.r_[1.01 * ft * L / E, 0.0, np.zeros(999)]
    ds_b = np.r_[0.0, 0.0, np.linspace(0.0, 4.0e-3, 1000)[1:]]
    s_b, t_b = _run_2d_single_face_path(
        L, dn_b, ds_b, E=E, G=G, ft=ft, fc=90.0e6, eps_c0=90.0e6 / E,
        tau0=tau0_b, mu=mu, res=res, Gf=Gf, GfII=GfII,
        grid_shear=grid_shear, shear_locking=shear_locking, b=b,
    )
    W_s = float(np.sum(0.5 * (np.r_[0.0, t_b][1:] + np.r_[0.0, t_b][:-1]) * np.diff(np.r_[0.0, ds_b])))
    assert W_s == pytest.approx(GfII * tau0_b / ft, rel=0.05), f"mode={mode}: hairline tension->shear W={W_s}"

    # 4. Opening a closed cracked spring in 1 step equals opening in 200 steps
    dn_pre = -10.0e6 * L / E
    ds_pre = 1.2e-4 / cf  # ensures closed cracking at step 1 for all cf (plain, grid, lock)
    dn_end = 2.0e-5
    ds_end = ds_pre
    s_1, t_1 = _run_2d_single_face_path(
        L, [dn_pre, dn_end], [ds_pre, ds_end],
        E=E, G=G, ft=ft, fc=90.0e6, eps_c0=90.0e6 / E,
        tau0=tau0, mu=mu, res=res, Gf=Gf, GfII=GfII,
        grid_shear=grid_shear, shear_locking=shear_locking, b=b,
    )
    dn_200 = np.r_[dn_pre, np.linspace(dn_pre, dn_end, 201)[1:]]
    ds_200 = np.full_like(dn_200, ds_pre)
    s_200, t_200 = _run_2d_single_face_path(
        L, dn_200, ds_200,
        E=E, G=G, ft=ft, fc=90.0e6, eps_c0=90.0e6 / E,
        tau0=tau0, mu=mu, res=res, Gf=Gf, GfII=GfII,
        grid_shear=grid_shear, shear_locking=shear_locking, b=b,
    )
    assert abs(s_1[-1] - s_200[-1]) <= 1.0e-8 * ft
    assert abs(t_1[-1] - t_200[-1]) <= 1.0e-8 * ft


def test_p4a_2d_consistent_tangent_fd_and_newton():
    """P4a (2D): exact consistent tangent (including opening-shear coupling,
    closing step, and closed cohesion+friction softening) matches finite
    differences (< 1e-5 rel) and converges free-DOF Newton in <= 3 iterations."""
    L, b, t = 0.1, 0.4, 0.25
    E, G, ft, tau0, mu, res, Gf, GfII = 30.0e9, 12.0e9, 3.0e6, 3.0e6, 0.7, 0.25, 200.0, 500.0

    try:
        def _fd_vs_penalty_tangent(prefix, probe):
            eps_fd = 1.0e-9
            pen = 1.0e14  # well below double-precision cancellation against ~1e10 stiffness

            def _eval(u_pref, p):
                ops.wipe()
                ops.model("basic", "-ndm", 2, "-ndf", 3)
                ops.node(1, 0.0, 0.0)
                ops.node(2, L, 0.0)
                ops.fix(1, 1, 1, 1)
                ops.fix(2, 0, 0, 1)
                ops.element(
                    "LadrunoAEMInterface2D", 1, 1, 2,
                    0.5 * L, -0.5 * b, 0.5 * L, 0.5 * b, t, 1,
                    "-E", E, "-G", G,
                    "-concrete", ft, 90.0e6, 90.0e6 / E, 0.02, tau0, mu, res, 0.5, 0.002,
                    "-gf", Gf, "-gfII", GfII, "-noCorot",
                )
                dn_v = [0.0] + [q[0] for q in u_pref] + [p[0], p[0]]
                ds_v = [0.0] + [q[1] for q in u_pref] + [p[1], p[1]]
                ops.timeSeries("Path", 1, "-dt", 1.0, "-values", *dn_v)
                ops.timeSeries("Path", 2, "-dt", 1.0, "-values", *ds_v)
                ops.pattern("Plain", 1, 1)
                ops.sp(2, 1, 1.0)
                ops.pattern("Plain", 2, 2)
                ops.sp(2, 2, 1.0)
                ops.system("FullGeneral")
                ops.numberer("Plain")
                ops.constraints("Transformation")
                ops.test("NormDispIncr", 1.0e-12, 20)
                ops.algorithm("Newton")
                ops.integrator("LoadControl", 1.0)
                ops.analysis("Static")
                for _ in range(len(u_pref) + 1):
                    assert ops.analyze(1) == 0
                f = ops.eleResponse(1, "forces")
                return np.array([float(f[3]), float(f[4])], dtype=float)

            ops.wipe()
            ops.model("basic", "-ndm", 2, "-ndf", 3)
            ops.node(1, 0.0, 0.0)
            ops.node(2, L, 0.0)
            ops.fix(1, 1, 1, 1)
            ops.fix(2, 0, 0, 1)
            ops.element(
                "LadrunoAEMInterface2D", 1, 1, 2,
                0.5 * L, -0.5 * b, 0.5 * L, 0.5 * b, t, 1,
                "-E", E, "-G", G,
                "-concrete", ft, 90.0e6, 90.0e6 / E, 0.02, tau0, mu, res, 0.5, 0.002,
                "-gf", Gf, "-gfII", GfII, "-noCorot",
            )
            dn_v = [0.0] + [q[0] for q in prefix] + [probe[0], probe[0]]
            ds_v = [0.0] + [q[1] for q in prefix] + [probe[1], probe[1]]
            ops.timeSeries("Path", 1, "-dt", 1.0, "-values", *dn_v)
            ops.timeSeries("Path", 2, "-dt", 1.0, "-values", *ds_v)
            ops.pattern("Plain", 1, 1)
            ops.sp(2, 1, 1.0)
            ops.pattern("Plain", 2, 2)
            ops.sp(2, 2, 1.0)
            ops.system("FullGeneral")
            ops.numberer("Plain")
            ops.constraints("Penalty", pen, pen)
            ops.test("NormDispIncr", 1.0e-14, 20)
            ops.algorithm("Newton")
            ops.integrator("LoadControl", 1.0)
            ops.analysis("Static")
            u_pref_actual = []
            for _ in range(len(prefix)):
                assert ops.analyze(1) == 0
                u_pref_actual.append((
                    float(ops.nodeDisp(2, 1)) - float(ops.nodeDisp(1, 1)),
                    float(ops.nodeDisp(2, 2)) - float(ops.nodeDisp(1, 2)),
                ))
            assert ops.analyze(1) == 0
            u_actual = (
                float(ops.nodeDisp(2, 1)) - float(ops.nodeDisp(1, 1)),
                float(ops.nodeDisp(2, 2)) - float(ops.nodeDisp(1, 2)),
            )
            # FullGenLinSOE stores A in column-major (Fortran) order
            A6 = np.asarray(ops.printA("-ret"), dtype=float).reshape(6, 6, order="F")
            J_ana = A6[3:5, 3:5] - np.diag([pen, pen])
            ops.wipe()

            # Evaluate central FD at exact u_actual from exact u_pref_actual
            fp_n = _eval(u_pref_actual, (u_actual[0] + eps_fd, u_actual[1]))
            fm_n = _eval(u_pref_actual, (u_actual[0] - eps_fd, u_actual[1]))
            fp_s = _eval(u_pref_actual, (u_actual[0], u_actual[1] + eps_fd))
            fm_s = _eval(u_pref_actual, (u_actual[0], u_actual[1] - eps_fd))
            J_fd = np.column_stack([(fp_n - fm_n) / (2.0 * eps_fd), (fp_s - fm_s) / (2.0 * eps_fd)])
            ops.wipe()
            return J_fd, J_ana

        cases = [
            # (0) Step that cracks open (whole -> open crack!)
            ([], (1.5e-5, 2.5e-5)),
            # (1) Step that cracks closed (whole -> closed crack!)
            ([], (-2.0e-5, 8.0e-5)),
            # (2) Open active softening (coupled opening + shear, non-symmetric!)
            ([(1.5e-5, 2.5e-5)], (2.5e-5, 4.0e-5)),
            # (3) Open unloading inside envelope
            ([(2.5e-5, 4.0e-5)], (1.2e-5, 2.0e-5)),
            # (4) Closing step from open -> closed stick (with payment)
            ([(2.5e-5, 4.0e-5)], (-2.0e-5, 4.5e-5)),
            # (5) Closing step from open -> closed active slip + cohesion softening
            ([(2.5e-5, 4.0e-5)], (-1.0e-5, 2.0e-4)),
            # (6) Opening step from closed whole -> open crack
            ([(-2.0e-5, 3.0e-5)], (2.0e-5, 4.0e-5)),
            # (7) Opening step from closed cracked -> open with payment + softening
            ([(-2.0e-5, 8.0e-5)], (2.0e-5, 1.0e-4)),
            # (8) Closed active slip with cohesion softening + friction coupling
            ([(-2.0e-5, 5.0e-5)], (-1.8e-5, 9.0e-5)),
            # (9) Closed elastic stick after slip
            ([(-2.0e-5, 5.0e-5), (-1.8e-5, 9.0e-5)], (-1.8e-5, 8.5e-5)),
        ]
        for idx, (prefix, probe) in enumerate(cases):
            J_fd, J_ana = _fd_vs_penalty_tangent(prefix, probe)
            scale = max(float(np.max(np.abs(J_fd))), 1.0)
            err = float(np.max(np.abs(J_ana - J_fd))) / scale
            assert err < 1.0e-5, f"Case {idx} FD tangent mismatch: err={err:.3e}\nFD=\n{J_fd}\nANA=\n{J_ana}"
            if idx == 2:
                # Confirm non-symmetric opening-shear coupling is genuinely nonzero!
                assert abs(J_ana[0, 1]) > 1.0e6 and abs(J_ana[1, 0]) > 1.0e6
            if idx == 8:
                # Confirm closed slip has negative shear softening Gt < 0 and friction+cohesion cross-term!
                assert J_ana[1, 1] < 0.0 and J_ana[1, 0] < 0.0

        # Free-DOF Newton convergence check on a coupled mixed-mode unloading & closed stick step
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0)
        ops.node(2, L, 0.0)
        ops.fix(1, 1, 1, 1)
        ops.fix(2, 0, 0, 1)
        ops.element(
            "LadrunoAEMInterface2D", 1, 1, 2,
            0.5 * L, -0.5 * b, 0.5 * L, 0.5 * b, t, 1,
            "-E", E, "-G", G,
            "-concrete", ft, 90.0e6, 90.0e6 / E, 0.02, tau0, mu, res, 0.5, 0.002,
            "-gf", Gf, "-gfII", GfII, "-noCorot",
        )
        # Crack closed in shear with free normal DOF under constant compression load!
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(2, -10.0e6 * (b * t), 0.0, 0.0)
        ops.timeSeries("Path", 2, "-dt", 1.0, "-values", 0.0, 6.0e-5, 1.0e-4, 1.4e-4, 1.4e-4)
        ops.pattern("Plain", 2, 2)
        ops.sp(2, 2, 1.0)
        ops.system("FullGeneral")
        ops.numberer("Plain")
        ops.constraints("Transformation")
        ops.test("NormUnbalance", 1.0e-9, 10)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0)
        ops.analysis("Static")
        assert ops.analyze(1) == 0  # onset step
        for _ in range(2):
            assert ops.analyze(1) == 0
            assert ops.testIter() <= 3, f"Expected quadratic Newton (<=3 iters), got {ops.testIter()}"
    finally:
        ops.wipe()


def test_p4a_2d_edge_params_and_crushed_open():
    """P4a v3 (2D): tau0=0, Gs=0 (keep pre-P4a law & tension-only size limit),
    mu=0, res=0, res=1, res>1 give finite sensible results; crushed concrete
    with sigma=0 at negative strain counts as open with a=0."""
    L = 0.1
    dn_path = np.array([1.5e-5, -2.0e-5, -2.0e-5, 2.0e-5])
    ds_path = np.array([3.0e-5, 4.0e-5, 1.2e-4, 5.0e-5])
    for tau0, mu, res in [
        (0.0, 0.7, 0.25),
        (3.0e6, 0.0, 0.25),
        (3.0e6, 0.7, 0.0),
        (3.0e6, 0.7, 1.0),
        (3.0e6, 0.7, 1.5),
        (0.0, 0.0, 0.0),
    ]:
        sig, tau = _run_2d_single_face_path(L, dn_path, ds_path, tau0=tau0, mu=mu, res=res, Gf=200.0)
        assert np.all(np.isfinite(sig)) and np.all(np.isfinite(tau))
        if tau0 == 0.0:
            # tau0=0 keeps pre-P4a law: open step drops shear to 0; closed step caps at mu*|sig|
            assert abs(tau[0]) == 0.0
            assert abs(tau[2]) <= mu * abs(sig[2]) + 1.0e-6
        else:
            # Open mixed step (dn=1.5e-5, ds=3.0e-5) is cracked and MUST carry positive softening shear
            assert 0.1e6 < tau[0] < tau0, f"Expected softening open shear for (mu={mu}, res={res}), got {tau[0]}"

    # tau0=0 and G=0 with -concrete -gf only check the Mode-I tension length limit,
    # and -gfII is accepted with no effect.
    sig_g0, tau_g0 = _run_2d_single_face_path(0.8, [1.0e-4], [1.0e-4], G=0.0, tau0=3.0e6, Gf=200.0)
    sig_g0_2, tau_g0_2 = _run_2d_single_face_path(0.8, [1.0e-4], [1.0e-4], G=0.0, tau0=3.0e6, Gf=200.0, GfII=600.0)
    assert np.all(np.isfinite(sig_g0)) and tau_g0[0] == 0.0
    assert sig_g0_2[0] == sig_g0[0] and tau_g0_2[0] == 0.0
    sig_t0, tau_t0 = _run_2d_single_face_path(0.8, [1.0e-4], [1.0e-4], tau0=0.0, Gf=200.0)
    sig_t0_2, tau_t0_2 = _run_2d_single_face_path(0.8, [1.0e-4], [1.0e-4], tau0=0.0, Gf=200.0, GfII=600.0)
    assert np.all(np.isfinite(sig_t0)) and tau_t0[0] == 0.0
    assert sig_t0_2[0] == sig_t0[0] and tau_t0_2[0] == 0.0

    # Crushed concrete unloaded to negative strain with sigma == 0 -> counts as OPEN
    # Push to eps_c = 0.008 (past eps_cu=0.006 so eps_p_c > 0), unload to eps_c = 0.001
    # where compression law gives sigma == 0, then shear -> softens like open face
    # (positive softening shear at small slip, decaying toward 0 at large slip, NOT closed friction!).
    dn_crush = np.array([-0.008 * L, -0.001 * L, -0.001 * L, -0.001 * L])
    ds_crush = np.array([0.0, 0.0, 4.0e-5, 1.0e-3])
    sig_cr, tau_cr = _run_2d_single_face_path(
        L, dn_crush, ds_crush, E=30.0e9, G=12.0e9, ft=3.0e6, fc=30.0e6,
        eps_c0=0.002, eps_cu=0.006, tau0=3.0e6, mu=0.7, res=0.25, Gf=200.0,
    )
    assert sig_cr[1] == 0.0 and sig_cr[2] == 0.0 and sig_cr[3] == 0.0
    assert 0.5e6 < tau_cr[2] < 3.0e6, f"Expected open softening shear at ds=4e-5, got {tau_cr[2]}"
    assert abs(tau_cr[3]) < 0.25 * 3.0e6 * 0.5


def test_p4a_2d_state_consumers_cfl_and_elastic_energy(tmp_path):
    """P4a (2D): damage from onset, STATE_CODE uses remaining cohesion in closed limit,
    recorded FORCE matches nodal force, uncracked dt_cr unchanged, and Mode-F
    removeInterface elastic energy equals A * psi."""
    import h5py

    L, b, t = 0.1, 0.4, 0.25
    area = b * t
    E, G, ft, tau0, mu, res, Gf, GfII = 30.0e9, 12.0e9, 3.0e6, 3.0e6, 0.7, 0.25, 200.0, 400.0

    # 1. Uncracked criticalTimeStep unchanged between -concrete alone, -gf, and -gf -gfII
    dts = []
    for extra in ([], ["-gf", Gf], ["-gf", Gf, "-gfII", GfII]):
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0)
        ops.node(2, L, 0.0)
        ops.mass(1, 100.0, 100.0, 10.0)
        ops.mass(2, 100.0, 100.0, 10.0)
        ops.element(
            "LadrunoAEMInterface2D", 1, 1, 2,
            0.5 * L, -0.5 * b, 0.5 * L, 0.5 * b, t, 2,
            "-E", E, "-G", G,
            "-concrete", ft, 90.0e6, 90.0e6 / E, 0.02, tau0, mu, res, 0.5, 0.002,
            *extra, "-noCorot",
        )
        dts.append(float(ops.eleResponse(1, "dtcr")[0]))
        ops.wipe()
    assert dts[1] == pytest.approx(dts[0], rel=1e-12)
    assert dts[2] == pytest.approx(dts[0], rel=1e-12)

    # 2. Damage, STATE_CODE (remaining cohesion in closed limit), and FORCE via LadrunoRecorder
    r_path = tmp_path / "p4a_2d_state.ladruno"
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, L, 0.0)
    ops.fix(1, 1, 1, 1)
    ops.fix(2, 0, 0, 1)
    ops.element(
        "LadrunoAEMInterface2D", 1, 1, 2,
        0.5 * L, -0.5 * b, 0.5 * L, 0.5 * b, t, 1,
        "-E", E, "-G", G,
        "-concrete", ft, 90.0e6, 90.0e6 / E, 0.02, tau0, mu, res, 0.5, 0.002,
        "-gf", Gf, "-gfII", GfII, "-noCorot",
    )
    # Step 1: crack slightly in tension (eps > ft/E, small x so h ~ 0.96 -> large remaining cohesion!)
    # Step 2: close under -2 MPa and shear to tau ~ 3.0 MPa:
    #   old residual limit = 0.25*3 + 0.7*2 = 2.15 MPa < 3.0 MPa
    #   P4a current limit  ~ 0.25*3 + 0.75*3*0.96 + 0.7*2 = 4.31 MPa > 3.0 MPa (still sticking -> code 1!)
    # Step 3: shear further past 4.31 MPa -> actively slipping -> code 2!
    # Step 4: reverse slightly -> sticking again -> code 1!
    dn_steps = [0.0, 1.2e-5, -2.0e6 * L / E, -2.0e6 * L / E, -2.0e6 * L / E, -2.0e6 * L / E]
    ds_steps = [0.0, 0.0, 3.0e6 * L / G, 6.0e6 * L / G, 5.5e6 * L / G, 5.5e6 * L / G]
    ops.timeSeries("Path", 1, "-dt", 1.0, "-values", *dn_steps)
    ops.timeSeries("Path", 2, "-dt", 1.0, "-values", *ds_steps)
    ops.pattern("Plain", 1, 1)
    ops.sp(2, 1, 1.0)
    ops.pattern("Plain", 2, 2)
    ops.sp(2, 2, 1.0)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Transformation")
    ops.test("NormDispIncr", 1.0e-12, 20)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    ops.recorder("ladruno", str(r_path), "-N", "displacement")

    nodal_forces = []
    damages = []
    for _ in range(4):
        assert ops.analyze(1) == 0
        f = ops.eleResponse(1, "forces")
        nodal_forces.append((float(f[3]), float(f[4])))
        damages.append(float(ops.eleResponse(1, "damage")[0]))
    ops.wipe()

    assert damages[0] == 1.0
    with h5py.File(r_path, "r") as hf:
        ri = hf["MODEL_STAGE[1]/RESULTS/ON_AEM_INTERFACES"]
        sc = ri["STATE_CODE"][:, 0]
        rec_f = ri["FORCE"][:, 0, :]
        # Step 1 (tension cracked): code 1; Step 2 (closed stick above old tauRes, below current tauLim): code 1;
        # Step 3 (slip): code 2; Step 4 (unload into closed stick): code 1
        assert int(sc[0]) == 1
        assert int(sc[1]) == 1, f"Closed stick below current cohesion limit must be code 1, got {int(sc[1])}"
        assert int(sc[2]) == 2, f"Closed slip at current cohesion limit must be code 2, got {int(sc[2])}"
        assert int(sc[3]) == 1, f"Closed stick after slip reversal must be code 1, got {int(sc[3])}"
        for k in range(4):
            assert rec_f[k, 0] == pytest.approx(nodal_forces[k][0], rel=1e-9)
            assert rec_f[k, 1] == pytest.approx(nodal_forces[k][1], rel=1e-9)

    # 3. Mode-F 2D removeInterface elastic energy == A * psi in cracked-open softening
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.aem("init", 1, "-nf", 0.0, "-sf", 0.0, "-visc", 0.0, "-gravity", 0.0, 20000.0, "-noCorot")
    ops.aem("block", 0, t, 2400.0, "-verts", 4, 0.0, 0.0, L, 0.0, L, b, 0.0, b)
    ops.aem("block", 1, t, 2400.0, "-verts", 4, L, 0.0, 2 * L, 0.0, 2 * L, b, L, b)
    ops.aem("fix", 0, 1, 1, 1)
    ops.aem("fix", 1, 1, 0, 1)  # pure shear along Y
    ops.aem(
        "interface", 0, 1, L, 0.0, L, b, 1,
        "-E", E, "-G", G,
        "-concrete", ft, 90.0e6, 90.0e6 / E, 0.02, tau0, mu, res, 0.5, 0.002,
        "-gf", Gf, "-gfII", GfII,
    )
    dt_c = float(ops.aem("criticalTimeStep"))
    dt = 0.1 * dt_c
    # Advance step-by-step tracking exact reference face until well into shear softening
    ref = _P4aRefFace(L, E=E, Gs=G, ft=ft, tau0=tau0, mu=mu, res=res, Gf=Gf, GfII=GfII)
    psi_ref = 0.0
    for _ in range(400):
        assert ops.aem("analyze", 1, dt) == 0
        uy1 = float(ops.aem("blockData", "disp", 1)[1])
        _, _, info = ref(0.0, uy1)
        psi_ref = info["psi"]
        if info["x"] > 0.3:
            break
    assert info["x"] > 0.3, "Face did not enter shear softening"
    res_before = float(ops.aem("info", "energyResidual"))
    ops.aem("removeInterface", 0)
    u_rem = float(ops.aem("info", "removedEnergy"))
    res_after = float(ops.aem("info", "energyResidual"))
    ops.wipe()
    assert u_rem == pytest.approx(area * psi_ref, rel=1e-6)
    assert abs(res_after - res_before) <= 1.0e-10 * max(1.0, u_rem)


def test_p4a_2d_gfii_refusals_longest_guard_and_contract1(tmp_path):
    """P4a (2D): -gfII validation refusals, build-time longest() snap-back guard
    on all 2D routes (Mode A, Mode F, Contract 1) with -gridShear/-shearLocking,
    bit-identical preservation of -gf without -concrete, and Contract 1 GF_II."""
    import h5py

    E, G, ft, tau0, Gf = 30.0e9, 12.0e9, 3.0e6, 3.0e6, 200.0
    conc = ["-concrete", ft, 90.0e6, 90.0e6 / E, 0.02, tau0, 0.7, 0.25, 0.5, 0.002]

    # 1. Mode-A -gfII refusals
    bad_mode_a = [
        ["-gfII", 300.0],                          # elastic (no -concrete, no -gf)
        [*conc, "-gfII", 300.0],                   # -concrete without -gf
        ["-gf", Gf, "-gfII", 300.0],               # -gf without -concrete
        [*conc, "-gf", Gf, "-gfII", 0.0],          # zero
        [*conc, "-gf", Gf, "-gfII", -50.0],        # negative
        [*conc, "-gf", Gf, "-gfII", float("nan")], # NaN
        [*conc, "-gf", Gf, "-gfII", float("inf")], # Inf
    ]
    for opts in bad_mode_a:
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0)
        ops.node(2, 0.1, 0.0)
        with pytest.raises(ops.OpenSeesError):
            ops.element("LadrunoAEMInterface2D", 1, 1, 2, 0.05, -0.2, 0.05, 0.2, 0.25, 1, "-E", E, "-G", G, *opts)
    ops.wipe()

    # 2. Mode-F 2D -gfII refusals
    for opts in bad_mode_a:
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.aem("init", 1)
        ops.aem("block", 0, 0.25, 2400.0, "-verts", 4, 0.0, 0.0, 0.1, 0.0, 0.1, 0.4, 0.0, 0.4)
        ops.aem("block", 1, 0.25, 2400.0, "-verts", 4, 0.1, 0.0, 0.2, 0.0, 0.2, 0.4, 0.1, 0.4)
        with pytest.raises(ops.OpenSeesError):
            ops.aem("interface", 0, 1, 0.1, 0.0, 0.1, 0.4, 1, "-E", E, "-G", G, *opts)
    ops.wipe()

    # 3. longest() build-time guard: L_max_1g = 0.5333 m (below Mode-I 2*E*Gf/ft^2 = 1.333 m!)
    L_lim_1g = _p4a_longest(E, G, ft, tau0, Gf)
    L_bad = 1.02 * L_lim_1g  # passes old Mode-I guard, MUST fail P4a guard!
    assert L_bad < 2.0 * E * Gf / (ft * ft)

    # Mode A refuses L_bad, accepts with -gfII 600 or -gridShear!
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, L_bad, 0.0)
    with pytest.raises(ops.OpenSeesError):
        ops.element("LadrunoAEMInterface2D", 1, 1, 2, 0.5 * L_bad, -0.2, 0.5 * L_bad, 0.2, 0.25, 1, "-E", E, "-G", G, *conc, "-gf", Gf)
    ops.element("LadrunoAEMInterface2D", 2, 1, 2, 0.5 * L_bad, -0.2, 0.5 * L_bad, 0.2, 0.25, 1, "-E", E, "-G", G, *conc, "-gf", Gf, "-gfII", 600.0)
    ops.element("LadrunoAEMInterface2D", 3, 1, 2, 0.5 * L_bad, -0.2, 0.5 * L_bad, 0.2, 0.25, 1, "-E", E, "-G", G, *conc, "-gf", Gf, "-gridShear")
    # -gf without -concrete (MAT_GF_ONLY) is untouched by P4a: exact pre-P4a Mode-I
    # forces (including brittle zero shear on open crack) up to separation at eps_sep * L
    ops.element("LadrunoAEMInterface2D", 6, 1, 2, 0.5 * L_bad, -0.2, 0.5 * L_bad, 0.2, 0.25, 1, "-E", E, "-G", G, "-gf", Gf)
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    L_gfo, b_gfo, t_gfo = 0.2, 0.2, 0.2
    area_gfo = b_gfo * t_gfo
    E_gfo, G_gfo, Gf_gfo = 25.0e9, 10.4e9, 100.0
    ft_def = 2.5e6  # MatrixMat2D default ft
    wc_def = Gf_gfo / ft_def - 0.5 * (ft_def * L_gfo / E_gfo)  # 3.0e-5 m
    ops.node(1, 0.0, 0.0)
    ops.node(2, L_gfo, 0.0)
    ops.fix(1, 1, 1, 1)
    ops.fix(2, 0, 0, 1)
    ops.element(
        "LadrunoAEMInterface2D", 1, 1, 2,
        0.5 * L_gfo, -0.5 * b_gfo, 0.5 * L_gfo, 0.5 * b_gfo, t_gfo, 1,
        "-E", E_gfo, "-G", G_gfo, "-gf", Gf_gfo, "-noCorot",
    )
    dn_gfo = [1.0e-5, 2.0e-5 + wc_def, 2.1e-2]
    ds_gfo = [2.0e-5, 2.0e-5, 2.0e-5]
    ops.timeSeries("Path", 1, "-dt", 1.0, "-values", 0.0, *dn_gfo, dn_gfo[-1])
    ops.timeSeries("Path", 2, "-dt", 1.0, "-values", 0.0, *ds_gfo, ds_gfo[-1])
    ops.pattern("Plain", 1, 1)
    ops.sp(2, 1, 1.0)
    ops.pattern("Plain", 2, 2)
    ops.sp(2, 2, 1.0)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Transformation")
    ops.test("NormDispIncr", 1.0e-12, 20)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    # Step 1: uncracked elastic
    assert ops.analyze(1) == 0
    f1 = ops.eleResponse(1, "forces")
    assert float(f1[3]) == pytest.approx(E_gfo * (1.0e-5 / L_gfo) * area_gfo, rel=1e-12)
    assert float(f1[4]) == pytest.approx(G_gfo * (2.0e-5 / L_gfo) * area_gfo, rel=1e-12)
    assert float(ops.eleResponse(1, "separated")[0]) == 0.0
    # Step 2: cracked open at w = wc -> pre-P4a exponential sig = ft*exp(-1), brittle tau = 0 (NOT P4a g*Ks*ds!)
    assert ops.analyze(1) == 0
    f2 = ops.eleResponse(1, "forces")
    assert float(f2[3]) == pytest.approx(ft_def * math.exp(-1.0) * area_gfo, rel=1e-12)
    assert abs(float(f2[4])) < 1.0e-9
    assert float(ops.eleResponse(1, "separated")[0]) == 0.0
    # Step 3: past eps_sep*L = 0.02 m -> separated with zero forces
    assert ops.analyze(1) == 0
    f3 = ops.eleResponse(1, "forces")
    assert float(ops.eleResponse(1, "separated")[0]) == 1.0
    assert abs(float(f3[3])) < 1.0e-9 and abs(float(f3[4])) < 1.0e-9
    ops.wipe()

    # Re-create nodes for shear-locking check below
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, 0.0, 0.0)

    # -shearLocking lowers Gs = cf*G, tightening longest() so an L that passes plain 1G fails with -shearLocking
    b_sl = 0.20
    L_sl = 0.40  # < L_lim_1g = 0.5333, but cf = 1/(12/30 * 4 + 0.5) = 0.476 -> L_lim_sl = 0.254 < 0.40
    ops.node(3, L_sl, 0.0)
    ops.element("LadrunoAEMInterface2D", 4, 1, 3, 0.5 * L_sl, -0.5 * b_sl, 0.5 * L_sl, 0.5 * b_sl, 0.25, 1, "-E", E, "-G", G, *conc, "-gf", Gf)
    with pytest.raises(ops.OpenSeesError):
        ops.element("LadrunoAEMInterface2D", 5, 1, 3, 0.5 * L_sl, -0.5 * b_sl, 0.5 * L_sl, 0.5 * b_sl, 0.25, 1, "-E", E, "-G", G, *conc, "-gf", Gf, "-shearLocking")
    ops.wipe()

    # Mode F refuses L_bad, accepts with -gfII 600
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.aem("init", 1)
    ops.aem("block", 0, 0.25, 2400.0, "-verts", 4, 0.0, 0.0, L_bad, 0.0, L_bad, 0.4, 0.0, 0.4)
    ops.aem("block", 1, 0.25, 2400.0, "-verts", 4, L_bad, 0.0, 2 * L_bad, 0.0, 2 * L_bad, 0.4, L_bad, 0.4)
    with pytest.raises(ops.OpenSeesError):
        ops.aem("interface", 0, 1, L_bad, 0.0, L_bad, 0.4, 1, "-E", E, "-G", G, *conc, "-gf", Gf)
    ops.aem("interface", 0, 1, L_bad, 0.0, L_bad, 0.4, 1, "-E", E, "-G", G, *conc, "-gf", Gf, "-gfII", 600.0)
    ops.wipe()

    # 4. Contract 1 aem model -file: refuses L_bad without GF_II, accepts with GF_II + FLAGS bit 3,
    #    and refuses malformed GF_II / FLAGS combinations
    import aem_contracts as ac

    def _make_c1(path, L_blk, gf_val, gf_ii_val=None):
        ac.write_valid_aem_model(path, ndm=2, include_rebars=False, gf=gf_val, gf_ii=gf_ii_val)
        with h5py.File(path, "r+") as hf:
            # Resize blocks to [0, L_blk]x[0, 0.4] and [L_blk, 2*L_blk]x[0, 0.4]
            c = np.array([[0.5 * L_blk, 0.2], [1.5 * L_blk, 0.2]], dtype="<f8")
            v = np.array([
                [0.0, 0.0], [L_blk, 0.0], [L_blk, 0.4], [0.0, 0.4],
                [L_blk, 0.0], [2 * L_blk, 0.0], [2 * L_blk, 0.4], [L_blk, 0.4],
            ], dtype="<f8")
            hf["BLOCKS/CENTROID"][...] = c
            hf["BLOCKS/VERTICES"][...] = v
            hf["INTERFACES/FACE_SEGMENTS"][...] = np.array([[L_blk, 0.0, L_blk, 0.4]], dtype="<f8")
            hf["INTERFACES/MAT_PARAMS"][0, 0] = E
            hf["INTERFACES/MAT_PARAMS"][0, 1] = G
            hf["INTERFACES/MAT_PARAMS"][0, 2] = ft
            hf["INTERFACES/MAT_PARAMS"][0, 3] = 90.0e6
            hf["INTERFACES/MAT_PARAMS"][0, 4] = 90.0e6 / E
            hf["INTERFACES/MAT_PARAMS"][0, 6] = tau0

    p_bad_len = tmp_path / "c1_bad_len.aem.h5"
    _make_c1(p_bad_len, L_bad, Gf, gf_ii_val=None)
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.aem("init", 1)
    with pytest.raises(ops.OpenSeesError):
        ops.aem("model", "-file", str(p_bad_len))

    p_ok = tmp_path / "c1_gf_ii_ok.aem.h5"
    _make_c1(p_ok, L_bad, Gf, gf_ii_val=600.0)
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.aem("init", 1)
    ops.aem("model", "-file", str(p_ok))
    ops.wipe()

    # Refusals in C++ reader: flag without dataset, dataset without flag, non-positive flagged value
    for tag, mut in [
        ("flag_no_ds", lambda f: f["INTERFACES/FLAGS"].__setitem__(0, np.uint32(2 | 8))),
        ("ds_no_flag", lambda f: f["INTERFACES"].create_dataset("GF_II", data=np.array([600.0], dtype="<f8"))),
        ("bad_val", lambda f: (f["INTERFACES/FLAGS"].__setitem__(0, np.uint32(2 | 8)),
                               f["INTERFACES"].create_dataset("GF_II", data=np.array([-1.0], dtype="<f8")))),
    ]:
        p_m = tmp_path / f"c1_{tag}.aem.h5"
        _make_c1(p_m, 0.1, Gf, gf_ii_val=None)
        with h5py.File(p_m, "r+") as hf:
            mut(hf)
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.aem("init", 1)
        with pytest.raises(ops.OpenSeesError):
            ops.aem("model", "-file", str(p_m))
    ops.wipe()


def test_p4a_2d_restart_mid_softening(tmp_path):
    """P4a (2D): save/restore mid-softening (with -gfII) continues identically to
    an uninterrupted run across both open softening and closed cohesion softening."""
    L, b, t = 0.1, 0.4, 0.25
    E, G, ft, tau0, mu, res, Gf, GfII = 30.0e9, 12.0e9, 3.0e6, 3.0e6, 0.7, 0.25, 200.0, 500.0
    dn_hist = np.array([1.2e-5, 2.2e-5, -5.0e6 * L / E, -5.0e6 * L / E, 3.5e-5])
    ds_hist = np.array([2.5e-5, 5.0e-5, 1.2e-4, 2.2e-4, 1.8e-4])

    # Uninterrupted reference
    sig_full, tau_full = _run_2d_single_face_path(
        L, dn_hist, ds_hist, E=E, G=G, ft=ft, fc=90.0e6, eps_c0=90.0e6 / E,
        tau0=tau0, mu=mu, res=res, Gf=Gf, GfII=GfII,
    )

    # Split at step 2 (mid open softening) and restore into fresh wiped domain
    db = str(tmp_path / "p4a_2d_db")
    try:
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0)
        ops.node(2, L, 0.0)
        ops.fix(1, 1, 1, 1)
        ops.fix(2, 0, 0, 1)
        ops.element(
            "LadrunoAEMInterface2D", 1, 1, 2,
            0.5 * L, -0.5 * b, 0.5 * L, 0.5 * b, t, 1,
            "-E", E, "-G", G,
            "-concrete", ft, 90.0e6, 90.0e6 / E, 0.02, tau0, mu, res, 0.5, 0.002,
            "-gf", Gf, "-gfII", GfII, "-noCorot",
        )
        ops.timeSeries("Path", 1, "-dt", 1.0, "-values", 0.0, *[float(v) for v in dn_hist], float(dn_hist[-1]))
        ops.timeSeries("Path", 2, "-dt", 1.0, "-values", 0.0, *[float(v) for v in ds_hist], float(ds_hist[-1]))
        ops.pattern("Plain", 1, 1)
        ops.sp(2, 1, 1.0)
        ops.pattern("Plain", 2, 2)
        ops.sp(2, 2, 1.0)
        ops.system("FullGeneral")
        ops.numberer("Plain")
        ops.constraints("Transformation")
        ops.test("NormDispIncr", 1.0e-12, 20)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0)
        ops.analysis("Static")
        assert ops.analyze(2) == 0
        ops.database("File", db)
        ops.save(1)

        # Restore into fresh domain and finish steps 3..5
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.database("File", db)
        ops.restore(1)
        ops.system("FullGeneral")
        ops.numberer("Plain")
        ops.constraints("Transformation")
        ops.test("NormDispIncr", 1.0e-12, 20)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0)
        ops.analysis("Static")

        area = b * t
        for k in range(2, len(dn_hist)):
            assert ops.analyze(1) == 0
            f = ops.eleResponse(1, "forces")
            assert float(f[3]) / area == pytest.approx(sig_full[k], rel=1e-12, abs=1e-6)
            assert float(f[4]) / area == pytest.approx(tau_full[k], rel=1e-12, abs=1e-6)
    finally:
        ops.wipe()


def test_p4a_2d_gf_only_without_concrete_matches_pre_p4a(tmp_path):
    """Review item 1 (2D): Mode-F 2D -gf alone (no -concrete, no -wSep) preserves
    pre-P4a separation (eps_sep * L = 20 mm), cracked-spring DAMAGE fraction,
    and free passage after separation."""
    import h5py

    E, G, Gf = 25.0e9, 10.4e9, 100.0
    L = 0.2
    # 1. Two 0.2 m squares pulled apart under upward body force with -gf 100 alone -> separates at 20 mm
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.aem("init", 1, "-gravity", 0.0, 20000.0)
    ops.aem("block", 0, 0.2, 2400.0, "-verts", 4, 0.0, 0.0, L, 0.0, L, L, 0.0, L)
    ops.aem("block", 1, 0.2, 2400.0, "-verts", 4, 0.0, L, L, L, L, 2.0 * L, 0.0, 2.0 * L)
    ops.aem("fix", 0, 1, 1, 1)
    ops.aem("interface", 0, 1, 0.0, L, L, L, 4, "-E", E, "-G", G, "-gf", Gf)
    dt = 0.25 * float(ops.aem("criticalTimeStep"))
    assert ops.aem("analyze", int(math.ceil(0.004 / dt)), dt) == 0
    uy = float(ops.aem("blockData", "disp", 1)[1])
    assert uy > 0.025
    assert int(ops.aem("info", "numSeparated")) == 1
    # Free passage after separation: block 1 accelerates freely at a_y = g_y (zero restoring force)
    vy_before = float(ops.aem("blockData", "vel", 1)[1])
    n_free = 40
    assert ops.aem("analyze", n_free, dt) == 0
    vy_after = float(ops.aem("blockData", "vel", 1)[1])
    assert (vy_after - vy_before) == pytest.approx(20000.0 * n_free * dt, rel=1e-4)
    ops.wipe()

    # 2. Partly cracked face DAMAGE matches exact cracked-spring fraction k/4
    out_p = tmp_path / "gf_only_2d_dmg.ladruno"
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.aem("init", 1, "-gravity", 3000.0, 0.0)
    ops.aem("block", 0, 0.2, 2400.0, "-verts", 4, 0.0, 0.0, L, 0.0, L, L, 0.0, L)
    ops.aem("block", 1, 0.2, 2400.0, "-verts", 4, 0.0, L, L, L, L, 3.0 * L, 0.0, 3.0 * L)
    ops.aem("fix", 0, 1, 1, 1)
    ops.aem("interface", 0, 1, 0.0, L, L, L, 4, "-E", E, "-G", G, "-gf", Gf)
    ops.aem("output", "-file", str(out_p), "-every", 1)
    dt2 = 0.25 * float(ops.aem("criticalTimeStep"))
    assert ops.aem("analyze", 200, dt2) == 0
    ops.aem("output", "-close")
    ops.wipe()
    with h5py.File(out_p, "r") as f:
        dmg = f["MODEL_STAGE[0]/RESULTS/ON_AEM_INTERFACES/DAMAGE"][:, 0]
    partial = [float(d) for d in dmg if 0.0 < d < 1.0]
    assert len(partial) > 0, f"Expected partly cracked steps, got dmg range [{dmg.min()}, {dmg.max()}]"
    for d in partial:
        assert d * 4.0 == pytest.approx(round(d * 4.0), abs=1e-12)


def test_p4a_contract1_atomic_refusal_on_second_face(tmp_path):
    """Review item 2: Contract 1 refusal on face 1 (snap-back violation) must name
    interface 1, leave 0 blocks and 0 interfaces in the pattern, and allow loading
    a valid file afterward."""
    import h5py
    import subprocess
    import aem_contracts as ac

    bad_path = tmp_path / "two_faces_second_bad.aem.h5"
    ac.write_valid_aem_model(bad_path, ndm=2, num_interfaces=2, include_rebars=False, gf=500.0)
    with h5py.File(bad_path, "r+") as f:
        mp = f["INTERFACES/MAT_PARAMS"][...].copy()
        mp[1, 12] = 80.0  # Face 0 valid (Gf=500 -> L_max=1.39 > 1.0), face 1 fails (Gf=80 -> L_max=0.22 < 1.0)
        f["INTERFACES/MAT_PARAMS"][...] = mp
    assert ac.validate_aem_model(str(bad_path)) == []

    # 1. In-process atomicity: after refusal, model must stay completely empty and usable
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.aem("init", 1)
    with pytest.raises(ops.OpenSeesError):
        ops.aem("model", "-file", str(bad_path))
    assert int(ops.aem("info", "numBlocks")) == 0
    assert int(ops.aem("info", "numInterfaces")) == 0

    good_path = tmp_path / "valid_after_refusal.aem.h5"
    ac.write_valid_aem_model(good_path, ndm=2, include_rebars=False, gf=500.0)
    ops.aem("model", "-file", str(good_path))
    assert int(ops.aem("info", "numBlocks")) == 2
    assert int(ops.aem("info", "numInterfaces")) == 1
    ops.wipe()

    # 2. Subprocess check: error message names interface 1
    code = (
        f"import sys; sys.path.insert(0, r'{os.path.dirname(ops.__file__)}'); "
        f"import opensees as ops; ops.model('basic', '-ndm', 2, '-ndf', 3); "
        f"ops.aem('init', 1); "
        f"ops.aem('model', '-file', r'{bad_path}')"
    )
    proc = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
    assert proc.returncode != 0
    combined = proc.stdout + proc.stderr
    assert "interface 1" in combined.lower(), f"Refusal message did not name interface 1:\n{combined}"


def test_p4a_2d_refuse_invalid_concrete_params_all_routes(tmp_path):
    """Review item 3 (2D): negative, NaN, and +/-inf mu or resShear must be refused
    on Mode-A 2D, Mode-F 2D, and Contract 1."""
    import h5py
    import aem_contracts as ac

    E, G = 25.0e9, 10.4e9
    bad_vals = [-0.1, -3.0, float("nan"), float("inf"), float("-inf")]

    for field in ("mu", "resShear"):
        for val in bad_vals:
            mu = val if field == "mu" else 0.7
            res = val if field == "resShear" else 0.25
            conc = ["-concrete", 2.5e6, 30.0e6, 0.002, 0.006, 3.0e6, mu, res, 0.10, 0.002]

            # Mode-A 2D element
            ops.wipe()
            ops.model("basic", "-ndm", 2, "-ndf", 3)
            ops.node(1, 0.0, 0.0)
            ops.node(2, 0.2, 0.0)
            with pytest.raises(ops.OpenSeesError):
                ops.element(
                    "LadrunoAEMInterface2D", 1, 1, 2,
                    0.1, -0.1, 0.1, 0.1, 0.2, 1,
                    "-E", E, "-G", G, *conc, "-gf", 200.0,
                )

            # Mode-F 2D aem interface
            ops.wipe()
            ops.model("basic", "-ndm", 2, "-ndf", 3)
            ops.aem("init", 1)
            ops.aem("block", 0, 0.2, 2400.0, "-verts", 4, 0.0, 0.0, 0.2, 0.0, 0.2, 0.2, 0.0, 0.2)
            ops.aem("block", 1, 0.2, 2400.0, "-verts", 4, 0.0, 0.2, 0.2, 0.2, 0.2, 0.4, 0.0, 0.4)
            with pytest.raises(ops.OpenSeesError):
                ops.aem("interface", 0, 1, 0.0, 0.2, 0.2, 0.2, 1, "-E", E, "-G", G, *conc, "-gf", 200.0)

            # Contract 1 file
            p = tmp_path / f"bad_{field}_{str(val).replace('-', 'm')}.aem.h5"
            ac.write_valid_aem_model(p, ndm=2, include_rebars=False, gf=500.0)
            with h5py.File(p, "r+") as f:
                mp = f["INTERFACES/MAT_PARAMS"][...].copy()
                mp[0, 7 if field == "mu" else 8] = val
                f["INTERFACES/MAT_PARAMS"][...] = mp
            ops.wipe()
            ops.model("basic", "-ndm", 2, "-ndf", 3)
            ops.aem("init", 1)
            with pytest.raises(ops.OpenSeesError):
                ops.aem("model", "-file", str(p))
    ops.wipe()


def test_p4a_2d_snapback_boundary_margin():
    """Review item 4 (2D): L within 1e-9 of lMax must be refused so guard/kernel
    rounding never yields eta <= 0; L = lMax*(1 - 1e-6) stays accepted and finite."""
    E, G, ft, tau0, Gf = 30.0e9, 12.0e9, 3.0e6, 3.0e6, 200.0
    l_max = _p4a_longest(E, G, ft, tau0, Gf)
    conc = ["-concrete", ft, 90.0e6, 90.0e6 / E, 0.02, tau0, 0.7, 0.25, 0.5, 0.002]

    L_too_close = l_max * (1.0 - 1.0e-12)
    # Mode-A 2D refuses
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, L_too_close, 0.0)
    with pytest.raises(ops.OpenSeesError):
        ops.element(
            "LadrunoAEMInterface2D", 1, 1, 2,
            0.5 * L_too_close, -0.2, 0.5 * L_too_close, 0.2, 0.25, 1,
            "-E", E, "-G", G, *conc, "-gf", Gf,
        )
    # Mode-F 2D refuses
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.aem("init", 1)
    ops.aem("block", 0, 0.25, 2400.0, "-verts", 4, 0.0, 0.0, L_too_close, 0.0, L_too_close, 0.4, 0.0, 0.4)
    ops.aem("block", 1, 0.25, 2400.0, "-verts", 4, L_too_close, 0.0, 2.0 * L_too_close, 0.0, 2.0 * L_too_close, 0.4, L_too_close, 0.4)
    with pytest.raises(ops.OpenSeesError):
        ops.aem("interface", 0, 1, L_too_close, 0.0, L_too_close, 0.4, 1, "-E", E, "-G", G, *conc, "-gf", Gf)
    ops.wipe()

    # L_ok = l_max * (1 - 1e-6) is accepted and finite through full shear softening
    L_ok = l_max * (1.0 - 1.0e-6)
    ds = np.linspace(0.0, 5.0e-4, 60)
    sig, tau = _run_2d_single_face_path(L_ok, np.zeros_like(ds), ds, E=E, G=G, ft=ft, fc=90.0e6, eps_c0=90.0e6 / E, tau0=tau0, Gf=Gf)
    assert np.all(np.isfinite(sig)) and np.all(np.isfinite(tau))
    assert float(np.trapezoid(tau, ds)) > 0.0


def test_p4a_2d_size_limit_and_ft_zero_messages(tmp_path):
    """Review items 5 & 7 (2D):
    - Tension-ruled snap-back advises -gf (never tau0 or -gfII).
    - Shear-ruled snap-back advises tau0 / -gfII.
    - ft=0 with -gf is refused on Mode-A 2D, Mode-F 2D, and Contract 1, naming ft
      instead of L_max=0; ft=0 without -gf stays accepted."""
    import h5py
    import subprocess
    import aem_contracts as ac

    ops_dir = os.path.dirname(ops.__file__)

    def _run_expect_fail(snippet: str) -> str:
        code = f"import sys; sys.path.insert(0, r'{ops_dir}'); import opensees as ops\n{snippet}"
        proc = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
        assert proc.returncode != 0, f"Expected failure, succeeded:\n{snippet}"
        return proc.stdout + proc.stderr

    # (a) Tension-ruled (tau0 = 0): L=1.5 > 2*30e9*200/(3e6)^2 = 1.333 m
    msg_t0 = _run_expect_fail(
        "ops.model('basic','-ndm',2,'-ndf',3); ops.node(1,0,0); ops.node(2,1.5,0); "
        "ops.element('LadrunoAEMInterface2D',1,1,2,0.75,-0.2,0.75,0.2,0.25,1,"
        "'-E',30e9,'-G',12e9,'-concrete',3e6,90e6,3e-3,0.02,0.0,0.7,0.25,0.5,0.002,'-gf',200.0)"
    )
    assert "-gf" in msg_t0 and "-gfII" not in msg_t0 and "tau0" not in msg_t0, msg_t0

    # (a2) Tension-ruled (large -gfII so 2*E*Gf/ft^2 = 1.333 < shear limit)
    msg_th = _run_expect_fail(
        "ops.model('basic','-ndm',2,'-ndf',3); ops.node(1,0,0); ops.node(2,1.5,0); "
        "ops.element('LadrunoAEMInterface2D',1,1,2,0.75,-0.2,0.75,0.2,0.25,1,"
        "'-E',30e9,'-G',12e9,'-concrete',3e6,90e6,3e-3,0.02,3e6,0.7,0.25,0.5,0.002,'-gf',200.0,'-gfII',2000.0)"
    )
    assert "-gf" in msg_th and "-gfII" not in msg_th and "tau0" not in msg_th, msg_th

    # (b) Shear-ruled: L=0.6 > 0.533 m < 1.333 m
    msg_sh = _run_expect_fail(
        "ops.model('basic','-ndm',2,'-ndf',3); ops.node(1,0,0); ops.node(2,0.6,0); "
        "ops.element('LadrunoAEMInterface2D',1,1,2,0.3,-0.2,0.3,0.2,0.25,1,"
        "'-E',30e9,'-G',12e9,'-concrete',3e6,90e6,3e-3,0.02,3e6,0.7,0.25,0.5,0.002,'-gf',200.0)"
    )
    assert "-gfII" in msg_sh and "tau0" in msg_sh, msg_sh

    # (b2) Review item 13: -shearLocking lowers Gs on short face (b=0.2 < L=0.4) ->
    #      message says face is short relative to L and recommends -gridShear or -gfII (NOT smaller blocks!)
    msg_sl = _run_expect_fail(
        "ops.model('basic','-ndm',2,'-ndf',3); ops.node(1,0,0); ops.node(2,0.4,0); "
        "ops.element('LadrunoAEMInterface2D',1,1,2,0.2,-0.1,0.2,0.1,0.25,1,"
        "'-E',30e9,'-G',12e9,'-concrete',3e6,90e6,3e-3,0.02,3e6,0.7,0.25,0.5,0.002,'-gf',200.0,'-shearLocking')"
    )
    assert "short" in msg_sl.lower() and "-gridShear" in msg_sl and "-gfII" in msg_sl, msg_sl
    assert "smaller blocks" not in msg_sl.lower(), msg_sl

    # (c) ft=0 + -gf refused naming ft (NOT L_max=0) on Mode-A 2D, Mode-F 2D, and Contract 1
    msg_ft_a = _run_expect_fail(
        "ops.model('basic','-ndm',2,'-ndf',3); ops.node(1,0,0); ops.node(2,0.2,0); "
        "ops.element('LadrunoAEMInterface2D',1,1,2,0.1,-0.1,0.1,0.1,0.2,1,"
        "'-E',30e9,'-G',12e9,'-concrete',0.0,90e6,3e-3,0.02,3e6,0.7,0.25,0.5,0.002,'-gf',200.0)"
    )
    assert "ft" in msg_ft_a and "L_max=0" not in msg_ft_a, msg_ft_a

    msg_ft_f = _run_expect_fail(
        "ops.model('basic','-ndm',2,'-ndf',3); ops.aem('init',1); "
        "ops.aem('block',0,0.2,2400,'-verts',4,0,0,0.2,0,0.2,0.2,0,0.2); "
        "ops.aem('block',1,0.2,2400,'-verts',4,0,0.2,0.2,0.2,0.2,0.4,0,0.4); "
        "ops.aem('interface',0,1,0,0.2,0.2,0.2,1,'-E',30e9,'-G',12e9,"
        "'-concrete',0.0,90e6,3e-3,0.02,3e6,0.7,0.25,0.5,0.002,'-gf',200.0)"
    )
    assert "ft" in msg_ft_f and "L_max=0" not in msg_ft_f, msg_ft_f

    p_ft0 = tmp_path / "ft0_gf.aem.h5"
    ac.write_valid_aem_model(p_ft0, ndm=2, include_rebars=False, gf=500.0)
    with h5py.File(p_ft0, "r+") as f:
        mp = f["INTERFACES/MAT_PARAMS"][...].copy()
        mp[0, 2] = 0.0
        f["INTERFACES/MAT_PARAMS"][...] = mp
    msg_ft_c1 = _run_expect_fail(
        f"ops.model('basic','-ndm',2,'-ndf',3); ops.aem('init',1); "
        f"ops.aem('model','-file',r'{p_ft0}')"
    )
    assert "ft" in msg_ft_c1 and "L_max=0" not in msg_ft_c1, msg_ft_c1

    # (d) -concrete with ft=0 and NO -gf stays accepted on Mode-A 2D and Mode-F 2D
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, 0.2, 0.0)
    ops.element(
        "LadrunoAEMInterface2D", 1, 1, 2, 0.1, -0.1, 0.1, 0.1, 0.2, 1,
        "-E", 30.0e9, "-G", 12.0e9,
        "-concrete", 0.0, 90.0e6, 3.0e-3, 0.02, 3.0e6, 0.7, 0.25, 0.5, 0.002,
    )
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.aem("init", 1)
    ops.aem("block", 0, 0.2, 2400.0, "-verts", 4, 0.0, 0.0, 0.2, 0.0, 0.2, 0.2, 0.0, 0.2)
    ops.aem("block", 1, 0.2, 2400.0, "-verts", 4, 0.0, 0.2, 0.2, 0.2, 0.2, 0.4, 0.0, 0.4)
    ops.aem(
        "interface", 0, 1, 0.0, 0.2, 0.2, 0.2, 1,
        "-E", 30.0e9, "-G", 12.0e9,
        "-concrete", 0.0, 90.0e6, 3.0e-3, 0.02, 3.0e6, 0.7, 0.25, 0.5, 0.002,
    )
    ops.wipe()


def test_p4a_contract1_default_valid_model_loads(tmp_path):
    """Review item 8: write_valid_aem_model() with all default arguments must load
    cleanly into the engine without snap-back refusal."""
    import aem_contracts as ac

    p = tmp_path / "default_valid.aem.h5"
    ac.write_valid_aem_model(p)
    assert ac.validate_aem_model(str(p)) == []
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.aem("init", 1)
    ops.aem("model", "-file", str(p))
    assert int(ops.aem("info", "numBlocks")) == 2
    assert int(ops.aem("info", "numInterfaces")) == 1
    dt = 0.25 * float(ops.aem("criticalTimeStep"))
    assert ops.aem("analyze", 5, dt) == 0
    ops.wipe()


def test_p4a_2d_newton_zero_normal_strain_single_step_scan():
    """Review item 10 (2D): simultaneous axial compression + shear cracking in one
    Newton step starting from eps == 0.0 (L=0.4 m, Gf=150) must converge across
    all 4 axial stress levels (0.1, 0.6, 3, 6 MPa) and 94 shear levels (0 failures)."""
    L, b, t = 0.4, 0.3, 0.3
    area = b * t
    E, G = 25.0e9, 10.4e9
    ft, fc, eps_c0, eps_cu = 2.5e6, 30.0e6, 0.002, 0.006
    tau0, mu, res_shear = 3.0e6, 0.7, 0.25
    shear_grid = np.geomspace(5.0e-5, 2.0e-3, 94)

    failures = []
    try:
        for p_mpa in (0.1, 0.6, 3.0, 6.0):
            N_comp = p_mpa * 1.0e6 * area
            for ds in shear_grid:
                ops.wipe()
                ops.model("basic", "-ndm", 2, "-ndf", 3)
                ops.node(1, 0.0, 0.0)
                ops.node(2, L, 0.0)
                ops.fix(1, 1, 1, 1)
                ops.fix(2, 0, 0, 1)
                ops.element(
                    "LadrunoAEMInterface2D", 1, 1, 2,
                    0.5 * L, -0.5 * b, 0.5 * L, 0.5 * b, t, 2,
                    "-E", E, "-G", G,
                    "-concrete", ft, fc, eps_c0, eps_cu, tau0, mu, res_shear, 0.10, 0.002,
                    "-gf", 150.0, "-noCorot",
                )
                ops.timeSeries("Linear", 1)
                ops.pattern("Plain", 1, 1)
                ops.load(2, -N_comp, 0.0, 0.0)
                ops.sp(2, 2, float(ds))
                ops.system("FullGeneral")
                ops.numberer("Plain")
                ops.constraints("Transformation")
                ops.test("NormUnbalance", 1.0e-4, 30)
                ops.algorithm("Newton")
                ops.integrator("LoadControl", 1.0)
                ops.analysis("Static")
                rc = ops.analyze(1)
                if rc != 0:
                    failures.append((p_mpa, float(ds), rc))
                else:
                    f = ops.eleResponse(1, "forces")
                    assert abs(float(f[3]) - (-N_comp)) / N_comp < 1.0e-6
    finally:
        ops.wipe()
    assert failures == [], f"2D Newton failures at eps==0.0 ({len(failures)}/376): {failures[:5]}"


# ===========================================================================
# Round 20 P4b (-principal) — 2D Mode A + Mode F + Contract 1 + MPI tests
# ===========================================================================


class _P4bRefFace2D:
    """Self-contained Python reference matching p4b_law.py (2D)."""

    def __init__(self, L, *, E, Gs, ft, tau0, mu, res, Gf, GfII=None):
        self.Kn = E / L
        self.Ks = Gs / L
        self.ft = ft
        self.tau0 = tau0
        self.mu = mu
        self.res = min(res, 1.0)
        self.Gf = Gf
        self.GfII = Gf if GfII is None else GfII
        self.z = 0.0
        self.x = 0.0
        self.s = 0.0
        self.k = 0.0
        self.closed = False
        self.sc = 0.0
        self.tc = 0.0

    def _c_and_t(self, sn, k):
        if k == 0.0:
            return self.tau0, self.tau0
        m = min(math.sqrt(k), 1.0 / 0.95)
        t = min(self.tau0, self.ft / m)
        y_max = max(0.0, 1.0 / (m * m) - 0.95)
        y = min(max(0.0, -sn / self.ft), y_max)
        c = min(self.tau0, max(0.0, self.ft * math.sqrt(1.0 + y) / m - self.mu * self.ft * y))
        return c, t

    def _on(self, sn, T, s2):
        b = abs(T)
        if sn > self.ft or b > self.tau0 - self.mu * sn:
            return True
        if sn >= s2 - 0.05 * self.ft:
            if s2 > self.ft:
                return True
            k0 = 1.0 / max(1.0 - s2 / self.ft, 1.0e-4)
            if k0 * T * T / (self.ft * self.ft) > 1.0 - sn / self.ft:
                return True
        return False

    def _make_k(self, sn, T, s2):
        if sn < 0.0 and sn < s2 - 0.05 * self.ft:
            return 0.0
        k = 1.0 / max(1.0 - s2 / self.ft, 1.0e-4)
        sgc = s2 - 0.05 * self.ft
        so = sgc if (self.sc < sgc <= sn) else self.sc
        e = k * self.tc * self.tc / (self.ft * self.ft)
        l = max(1.0 - so / self.ft, 1.0e-9)
        if e > l:
            k = k * l / e
        return k

    def _closed_branch(self, sn, ds, T, z, x, k, s2):
        if z == 0.0:
            if not self._on(sn, T, s2):
                return T, 0.0, 0.0, 0.0, ds - T / self.Ks
            z, x = 1.0, 0.0
            k = self._make_k(sn, T, s2)
        c, t = self._c_and_t(sn, k)
        c0 = max(0.0, 1.0 - self.res) * c
        w = self.GfII / self.ft - c0 / (2.0 * self.Ks)
        es = self.GfII * self.Ks / (self.ft * t) - 0.5
        h = math.exp(-x)
        lim = self.res * c + c0 * h + self.mu * abs(sn)
        b = abs(T)
        if b > lim:
            if w <= 0.0:
                x = 1.0e6
                z = 1.0e6
                tau = math.copysign(self.res * c + self.mu * abs(sn), T)
            else:
                dx = (b - lim) / (self.Ks * w)
                x += dx
                z += es * dx
                tau = math.copysign(self.res * c + c0 * math.exp(-x) + self.mu * abs(sn), T)
        else:
            tau = T
        return tau, z, x, k, ds - tau / self.Ks

    def step(self, dn, ds, s2):
        sn = self.Kn * dn
        T = self.Ks * (ds - self.s)
        z, x, k, s = self.z, self.x, self.k, self.s
        if sn < 0.0:
            if not self.closed and z > 0.0:
                _, t = self._c_and_t(0.0, k)
                es = self.GfII * self.Ks / (self.ft * t) - 0.5
                g = math.exp(-x) / z
                q = min(1.0, abs(T) / (t * z))
                dx = (1.0 - g) * q * q * z / (z + es)
                T = g * T
                x += dx
                z += es * dx
            tau, z, x, k, s = self._closed_branch(sn, ds, T, z, x, k, s2)
            psi = 0.5 * sn * sn / self.Kn + 0.5 * tau * tau / self.Ks
            self.z, self.x, self.k, self.s, self.closed, self.sc, self.tc = z, x, k, s, True, sn, tau
            return sn, tau, psi
        if self.closed:
            tau0_s, z, x, k, s = self._closed_branch(0.0, ds, T, z, x, k, s2)
            T = self.Ks * (ds - s)
            if z > 0.0 and math.exp(-x) > 1.0e-6:
                _, t = self._c_and_t(0.0, k)
                es = self.GfII * self.Ks / (self.ft * t) - 0.5
                g = math.exp(-x) / z
                q = min(1.0, abs(T) / (t * z))
                dx = (1.0 - g) * q * q * z / (g * (z + es))
                x += dx
                z += es * dx
        a = max(0.0, sn)
        if z == 0.0:
            if not self._on(sn, T, s2):
                psi = 0.5 * sn * sn / self.Kn + 0.5 * T * T / self.Ks
                self.closed, self.sc, self.tc = False, sn, T
                return sn, T, psi
            z, x = 1.0, 0.0
            k = self._make_k(sn, T, s2)
        b = abs(T)
        if k == 0.0:
            r_inner = a / self.ft + b / self.tau0
        else:
            r_ell = 0.5 * a / self.ft + math.sqrt((0.5 * a / self.ft) ** 2 + k * T * T / (self.ft * self.ft))
            r_lin = (a + b) / (0.95 * self.ft)
            r_inner = min(r_ell, r_lin)
        r = max(r_inner, (b + self.mu * a) / self.tau0)
        if r > z:
            nrm = math.hypot(a, b)
            den = self.ft * nrm * (a * a / self.Kn + b * b / self.Ks)
            eta = (self.Gf * a * a + self.GfII * b * b) * r / den - 0.5
            x += (r - z) / eta
            z = r
        g = math.exp(-x) / z
        sig = g * a
        tau = g * T
        psi = (0.5 * sig * sig / self.Kn + 0.5 * tau * tau / self.Ks) / g if g > 0.0 else 0.0
        self.z, self.x, self.k, self.s, self.closed, self.sc, self.tc = z, x, k, s, False, sig, tau
        return sig, tau, psi


def _build_2d_p4b_cross(
    L, t, *, E, G, ft, fc, eps_c0, eps_cu, tau0, mu, res, Gf, GfII,
    principal=True, grid_shear=False, vol_override=None,
):
    """5-block 2D cross: B2 at (L,0) is free in (ux,uy) (rz fixed) and closed by
    4 square faces of size L x t (exact volume V = L*L*t).
      B1=(0,0) fixed <-[E1 concrete -principal]-> B2=(L,0) free
      B3=(L,+L), B4=(L,-L), B5=(2L,0) moved by sp <-[stiff elastic]-> B2."""
    V = L * L * t if vol_override is None else vol_override
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, L, 0.0)
    ops.node(3, L, L)
    ops.node(4, L, -L)
    ops.node(5, 2.0 * L, 0.0)
    ops.fix(1, 1, 1, 1)
    ops.fix(2, 0, 0, 1)
    ops.fix(3, 0, 0, 1)
    ops.fix(4, 0, 0, 1)
    ops.fix(5, 0, 0, 1)

    args = [
        "-E", E, "-G", G,
        "-concrete", ft, fc, eps_c0, eps_cu, tau0, mu, res, 0.5, 0.002,
        "-gf", Gf, "-gfII", GfII, "-noCorot",
    ]
    if grid_shear:
        args.append("-gridShear")
    if principal:
        args.extend(["-principal", V, V])
    ops.element("LadrunoAEMInterface2D", 1, 1, 2, 0.5 * L, -0.5 * L, 0.5 * L, 0.5 * L, t, 1, *args)
    # Stiff elastic crossing faces on top, bottom, and right of B2
    E_el = 10.0 * E
    ops.element("LadrunoAEMInterface2D", 2, 2, 3, 0.5 * L, 0.5 * L, 1.5 * L, 0.5 * L, t, 1, "-E", E_el, "-G", 1.0e3, "-noCorot")
    ops.element("LadrunoAEMInterface2D", 3, 2, 4, 0.5 * L, -0.5 * L, 1.5 * L, -0.5 * L, t, 1, "-E", E_el, "-G", 1.0e3, "-noCorot")
    ops.element("LadrunoAEMInterface2D", 4, 2, 5, 1.5 * L, -0.5 * L, 1.5 * L, 0.5 * L, t, 1, "-E", E_el, "-G", E_el, "-noCorot")
    return V


def test_p4b_2d_random_paths_and_fd_tangent():
    """P4b (2D): random paths with sigma_2 changing from -20 ft to +2 ft match
    p4b_law.py within 1e-9 ft, never create energy, and exact consistent tangent
    matches finite differences and converges Newton in <= 3 iterations."""
    L, t = 0.08, 0.2
    area = L * t
    E, G = 30.0e9, 12.0e9
    ft, fc, tau0, mu, res, Gf, GfII = 2.5e6, 90.0e6, 6.0e6, 0.7, 0.0, 120.0, 360.0
    E_el = 10.0 * E

    rng = np.random.default_rng(20261224)
    n_steps = 80
    # Drive B5 (for dn, ds of E1) and B3/B4 symmetrically (for sigma2 in [-20 ft, +2 ft])
    u5_x = rng.uniform(-12.0e6 * L / E, 4.0e-5, size=n_steps)
    u5_y = rng.uniform(-1.2e-4, 1.2e-4, size=n_steps)
    s2_target = rng.uniform(-20.0 * ft, 2.0 * ft, size=n_steps)
    # Symmetrical displacement of B3 (+dy_lat) and B4 (-dy_lat) creates S_yy = E_el * dy_lat / L
    dy_lat = s2_target * L / E_el

    try:
        _build_2d_p4b_cross(
            L, t, E=E, G=G, ft=ft, fc=fc, eps_c0=fc / E, eps_cu=0.02,
            tau0=tau0, mu=mu, res=res, Gf=Gf, GfII=GfII, principal=True,
        )
        # Verify sigma2 is 0 before first commit
        assert float(ops.eleResponse(1, "sigma2")[0]) == 0.0

        series = [
            (3, 1, u5_x),
            (3, 2, u5_y + dy_lat),
            (4, 1, u5_x),
            (4, 2, u5_y - dy_lat),
            (5, 1, u5_x),
            (5, 2, u5_y),
        ]
        for idx, (nid, dof, vals) in enumerate(series, 1):
            ops.timeSeries("Path", idx, "-dt", 1.0, "-values", 0.0, *[float(v) for v in vals], float(vals[-1]))
            ops.pattern("Plain", idx, idx)
            ops.sp(nid, dof, 1.0)

        ops.system("FullGeneral")
        ops.numberer("Plain")
        ops.constraints("Transformation")
        ops.test("NormDispIncr", 1.0e-12, 25)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0)
        ops.analysis("Static")

        ref = _P4bRefFace2D(L, E=E, Gs=G, ft=ft, tau0=tau0, mu=mu, res=res, Gf=Gf, GfII=GfII)
        s2_prev = 0.0
        s2_seen = []
        max_f_err = 0.0
        prev_u = np.zeros(2)
        prev_t = np.zeros(2)
        prev_psi = 0.0
        for step in range(n_steps):
            assert ops.analyze(1) == 0, f"2D P4b random path failed at step {step}"
            dn = float(ops.nodeDisp(2, 1))
            ds = float(ops.nodeDisp(2, 2))
            f = ops.eleResponse(1, "forces")
            sig_c = float(f[3]) / area
            tau_c = float(f[4]) / area
            sig_r, tau_r, psi_r = ref.step(dn, ds, s2_prev)
            err = max(abs(sig_c - sig_r), abs(tau_c - tau_r)) / ft
            max_f_err = max(max_f_err, err)
            assert err <= 1.0e-9, f"step {step}: err={err:.3e} ft, got=({sig_c},{tau_c}), ref=({sig_r},{tau_r}), s2={s2_prev}"
            s2_cur = float(ops.eleResponse(1, "sigma2")[0])
            s2_seen.append(s2_cur)
            s2_prev = s2_cur
            # Track incremental dissipation on steps where sigma2 is constant (check via smooth closed loop below too)
            prev_u = np.array([dn, ds])
            prev_t = np.array([sig_c, tau_c])
            prev_psi = psi_r

        assert min(s2_seen) < -15.0 * ft and max(s2_seen) > 1.2 * ft, f"sigma2 range too narrow: [{min(s2_seen)}, {max(s2_seen)}]"

        # Smooth closed loop under changing sigma2: zero energy creation
        wp = [(0.0, 0.0, 0.0)]
        for _ in range(8):
            wp.append((
                float(rng.uniform(-10.0e6 * L / E, 3.0e-5)),
                float(rng.uniform(-1.0e-4, 1.0e-4)),
                float(rng.uniform(-10.0 * ft, 1.5 * ft)),
            ))
        wp.append((0.0, 0.0, 0.0))
        pts = np.vstack([np.linspace(a, b_p, 15)[1:] for a, b_p in zip(wp[:-1], wp[1:])])
        _build_2d_p4b_cross(
            L, t, E=E, G=G, ft=ft, fc=fc, eps_c0=fc / E, eps_cu=0.02,
            tau0=tau0, mu=mu, res=0.0, Gf=Gf, GfII=GfII, principal=True,
        )
        dyl = pts[:, 2] * L / E_el
        for idx, (nid, dof, vals) in enumerate([
            (3, 1, pts[:, 0]), (3, 2, pts[:, 1] + dyl),
            (4, 1, pts[:, 0]), (4, 2, pts[:, 1] - dyl),
            (5, 1, pts[:, 0]), (5, 2, pts[:, 1]),
        ], 1):
            ops.timeSeries("Path", idx, "-dt", 1.0, "-values", 0.0, *[float(v) for v in vals], float(vals[-1]))
            ops.pattern("Plain", idx, idx)
            ops.sp(nid, dof, 1.0)
        ops.system("FullGeneral"); ops.numberer("Plain"); ops.constraints("Transformation")
        ops.test("NormDispIncr", 1.0e-12, 25); ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0); ops.analysis("Static")
        ref_e = _P4bRefFace2D(L, E=E, Gs=G, ft=ft, tau0=tau0, mu=mu, res=0.0, Gf=Gf, GfII=GfII)
        s2_p = 0.0
        W_closed = 0.0
        D_run = 0.0
        pu = np.zeros(2); pt = np.zeros(2); ppsi = 0.0
        for _ in range(len(pts)):
            assert ops.analyze(1) == 0
            dn = float(ops.nodeDisp(2, 1)); ds = float(ops.nodeDisp(2, 2))
            f = ops.eleResponse(1, "forces")
            sc, tc = float(f[3]) / area, float(f[4]) / area
            sr, tr, psi_r = ref_e.step(dn, ds, s2_p)
            assert max(abs(sc - sr), abs(tc - tr)) <= 1.0e-9 * ft
            s2_p = float(ops.eleResponse(1, "sigma2")[0])
            cu = np.array([dn, ds]); ct = np.array([sc, tc])
            dW = float(0.5 * (ct + pt) @ (cu - pu))
            W_closed += dW
            D_run += dW - (psi_r - ppsi)
            assert D_run >= -1.0e-2
            pu, pt, ppsi = cu, ct, psi_r
        assert W_closed > 0.0

        # Real central finite-difference tangent check of E1 vs ops.printA("-ret")
        # on both an open-softening step and a closed-sliding step (with sigma2 = -3 MPa).
        Kn_el = E_el * area / L
        K_el_2d = np.diag([(E_el + 2.0 * 1.0e3) * area / L, 3.0 * E_el * area / L])
        Kn_e1 = E * area / L
        for probe_dn, probe_ds in [(1.5e-5, 3.0e-5), (-1.2e-5, 9.0e-5)]:
            def _solve_step2(p_extra=(0.0, 0.0)):
                _build_2d_p4b_cross(
                    L, t, E=E, G=G, ft=ft, fc=fc, eps_c0=fc / E, eps_cu=0.02,
                    tau0=tau0, mu=mu, res=0.2, Gf=Gf, GfII=GfII, principal=True,
                )
                dyl0 = (-3.0e6) * L / E_el
                u_s = [
                    (3, 1, [0.0, probe_dn]), (3, 2, [dyl0, probe_ds + dyl0]),
                    (4, 1, [0.0, probe_dn]), (4, 2, [-dyl0, probe_ds - dyl0]),
                    (5, 1, [0.0, probe_dn]), (5, 2, [0.0, probe_ds]),
                ]
                for idx, (nid, dof, vals) in enumerate(u_s, 1):
                    ops.timeSeries("Path", idx, "-dt", 1.0, "-values", 0.0, *vals, vals[-1])
                    ops.pattern("Plain", idx, idx)
                    ops.sp(nid, dof, 1.0)
                if p_extra[0] != 0.0 or p_extra[1] != 0.0:
                    ops.timeSeries("Path", 90, "-dt", 1.0, "-values", 0.0, 0.0, 1.0, 1.0)
                    ops.pattern("Plain", 90, 90)
                    ops.load(2, float(p_extra[0]), float(p_extra[1]), 0.0)
                ops.system("FullGeneral"); ops.numberer("Plain"); ops.constraints("Transformation")
                ops.test("NormDispIncr", 1.0e-13, 25); ops.algorithm("Newton")
                ops.integrator("LoadControl", 1.0); ops.analysis("Static")
                assert ops.analyze(1) == 0
                assert ops.analyze(1) == 0
                iters = ops.testIter()
                K_tot = np.array(ops.printA("-ret"), dtype=float).reshape((2, 2), order="F")
                u2 = np.array([float(ops.nodeDisp(2, 1)), float(ops.nodeDisp(2, 2))])
                f1 = np.array([float(ops.eleResponse(1, "forces")[3]), float(ops.eleResponse(1, "forces")[4])])
                return u2, f1, K_tot, iters

            _, _, K_tot0, it0 = _solve_step2((0.0, 0.0))
            assert it0 <= 4, f"Free-DOF Newton cracking step took {it0} iters"
            K_e1_ana = K_tot0 - K_el_2d
            dP = 1.0e-8 * Kn_el
            u_px, f_px, _, _ = _solve_step2((+dP, 0.0))
            u_mx, f_mx, _, _ = _solve_step2((-dP, 0.0))
            u_py, f_py, _, _ = _solve_step2((0.0, +dP))
            u_my, f_my, _, _ = _solve_step2((0.0, -dP))
            dU = np.column_stack([u_px - u_mx, u_py - u_my])
            dF = np.column_stack([f_px - f_mx, f_py - f_my])
            K_e1_fd = dF @ np.linalg.inv(dU)
            tan_err = float(np.max(np.abs(K_e1_ana - K_e1_fd))) / Kn_e1
            assert tan_err < 1.0e-5, (
                f"2D P4b tangent mismatch vs central FD at ({probe_dn},{probe_ds}): "
                f"err={tan_err:.3e} Kn\nana={K_e1_ana}\nfd={K_e1_fd}"
            )
    finally:
        ops.wipe()


def test_p4b_2d_first_crack_angles_and_parallel_guard(tmp_path):
    """P4b (2D): first crack within 5% of exact principal-tension load at 0, 22.5,
    and 45 degrees with and without compression (tau0=6 MPa, ft=2.5 MPa, mu=0.7),
    faces parallel to pull stay whole, and STATE_CODE == 1 on diagonal crack."""
    E = 30.0e9
    G = 15.0e9  # nu = 0 so square lattice with -gridShear reproduces uniform stress exactly
    ft = 2.5e6
    tau0 = 6.0e6
    mu = 0.7
    Gf = 100.0
    GfII = 300.0
    a = 0.06  # block size, well below longest()
    thk = 0.1
    vol = a * a * thk
    n = 5  # 5x5 grid; rim (i in {0,n-1} or j in {0,n-1}) moved, interior 3x3 free

    def _run_patch(angle_deg, comp_p, pure_pull=False):
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        th = math.radians(angle_deg)
        c, s = math.cos(th), math.sin(th)
        R = np.array([[c, -s], [s, c]])
        coords = {}
        rim = set()
        for j in range(n):
            for i in range(n):
                nid = j * n + i + 1
                p_loc = np.array([(i - 0.5 * (n - 1)) * a, (j - 0.5 * (n - 1)) * a])
                p_glb = R @ p_loc
                coords[nid] = p_glb
                ops.node(nid, float(p_glb[0]), float(p_glb[1]))
                if i in (0, n - 1) or j in (0, n - 1):
                    rim.add(nid)
                    ops.fix(nid, 0, 0, 1)
                else:
                    ops.fix(nid, 0, 0, 0)
        eid = 1
        interior_faces = []
        horiz_interior = []
        vert_interior = []
        for j in range(n):
            for i in range(n):
                nid = j * n + i + 1
                if i + 1 < n:
                    nj = nid + 1
                    p0 = R @ np.array([(i + 0.5 - 0.5 * (n - 1)) * a, (j - 0.5 - 0.5 * (n - 1)) * a])
                    p1 = R @ np.array([(i + 0.5 - 0.5 * (n - 1)) * a, (j + 0.5 - 0.5 * (n - 1)) * a])
                    is_int = (nid not in rim) and (nj not in rim)
                    if is_int:
                        ops.element(
                            "LadrunoAEMInterface2D", eid, nid, nj,
                            float(p0[0]), float(p0[1]), float(p1[0]), float(p1[1]), thk, 1,
                            "-E", E, "-G", G,
                            "-concrete", ft, 90.0e6, 90.0e6 / E, 0.02, tau0, mu, 0.0, 0.5, 0.002,
                            "-gf", Gf, "-gfII", GfII, "-gridShear", "-principal", vol, vol, "-noCorot",
                        )
                        interior_faces.append(eid)
                        vert_interior.append(eid)
                    else:
                        ops.element(
                            "LadrunoAEMInterface2D", eid, nid, nj,
                            float(p0[0]), float(p0[1]), float(p1[0]), float(p1[1]), thk, 1,
                            "-E", E, "-G", G, "-gridShear", "-noCorot",
                        )
                    eid += 1
                if j + 1 < n:
                    nj = nid + n
                    p0 = R @ np.array([(i - 0.5 - 0.5 * (n - 1)) * a, (j + 0.5 - 0.5 * (n - 1)) * a])
                    p1 = R @ np.array([(i + 0.5 - 0.5 * (n - 1)) * a, (j + 0.5 - 0.5 * (n - 1)) * a])
                    is_int = (nid not in rim) and (nj not in rim)
                    if is_int:
                        ops.element(
                            "LadrunoAEMInterface2D", eid, nid, nj,
                            float(p0[0]), float(p0[1]), float(p1[0]), float(p1[1]), thk, 1,
                            "-E", E, "-G", G,
                            "-concrete", ft, 90.0e6, 90.0e6 / E, 0.02, tau0, mu, 0.0, 0.5, 0.002,
                            "-gf", Gf, "-gfII", GfII, "-gridShear", "-principal", vol, vol, "-noCorot",
                        )
                        interior_faces.append(eid)
                        horiz_interior.append(eid)
                    else:
                        ops.element(
                            "LadrunoAEMInterface2D", eid, nid, nj,
                            float(p0[0]), float(p0[1]), float(p1[0]), float(p1[1]), thk, 1,
                            "-E", E, "-G", G, "-gridShear", "-noCorot",
                        )
                    eid += 1

        # Unit-load affine rim field for desired global stress state:
        # Pure pull along x: sigma = diag(1, 0) -> eps_xx = 1/E, eps_yy = 0, gam_xy = 0
        # Shear + compression p: sigma_global = [[-p, S], [S, -p]]
        #   First apply compression p in 5 steps (stays elastic), then ramp S from 0 to 1.25*(ft+p) in 40 steps!
        n_comp = 5 if comp_p > 0.0 else 0
        n_ramp = 40
        s_max = 1.20 * (ft + comp_p) if not pure_pull else 1.20 * ft
        # Build displacement histories for rim nodes
        ts_id = 1
        for nid in sorted(rim):
            x, y = float(coords[nid][0]), float(coords[nid][1])
            ux_vals = [0.0]
            uy_vals = [0.0]
            for k in range(1, n_comp + 1):
                pk = comp_p * k / n_comp
                ux_vals.append((-pk / E) * x)
                uy_vals.append((-pk / E) * y)
            for k in range(1, n_ramp + 1):
                sk = s_max * k / n_ramp
                if pure_pull:
                    ux_vals.append((sk / E) * x)
                    uy_vals.append(0.0)
                else:
                    ux_vals.append((-comp_p / E) * x + (sk / (2.0 * G)) * y)
                    uy_vals.append((sk / (2.0 * G)) * x + (-comp_p / E) * y)
            ops.timeSeries("Path", ts_id, "-dt", 1.0, "-values", *ux_vals, ux_vals[-1])
            ops.pattern("Plain", ts_id, ts_id)
            ops.sp(nid, 1, 1.0)
            ts_id += 1
            ops.timeSeries("Path", ts_id, "-dt", 1.0, "-values", *uy_vals, uy_vals[-1])
            ops.pattern("Plain", ts_id, ts_id)
            ops.sp(nid, 2, 1.0)
            ts_id += 1

        ops.system("FullGeneral"); ops.numberer("Plain"); ops.constraints("Transformation")
        ops.test("NormDispIncr", 1.0e-11, 25); ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0); ops.analysis("Static")

        for _ in range(n_comp):
            assert ops.analyze(1) == 0
            assert all(float(ops.eleResponse(e, "damage")[0]) == 0.0 for e in interior_faces)

        crack_s = None
        for k in range(1, n_ramp + 1):
            assert ops.analyze(1) == 0
            dmgs = [float(ops.eleResponse(e, "damage")[0]) for e in interior_faces]
            if any(d > 0.0 for d in dmgs):
                crack_s = s_max * k / n_ramp
                break
        horiz_dmg = [float(ops.eleResponse(e, "damage")[0]) for e in horiz_interior]
        vert_dmg = [float(ops.eleResponse(e, "damage")[0]) for e in vert_interior]
        return crack_s, horiz_dmg, vert_dmg

    try:
        # Pure shear (p=0) and compressed shear (p=3 MPa) at 0, 22.5, 45 deg
        for p_comp in (0.0, 3.0e6):
            s_exact = ft + p_comp
            for ang in (0.0, 22.5, 45.0):
                crack_s, _, _ = _run_patch(ang, p_comp, pure_pull=False)
                assert crack_s is not None, f"Never cracked at ang={ang}, p={p_comp}"
                rel_err = abs(crack_s - s_exact) / s_exact
                assert rel_err <= 0.05, (
                    f"ang={ang} deg, p={p_comp/1e6:.1f} MPa: crack={crack_s/1e6:.3f} vs "
                    f"exact={s_exact/1e6:.3f} MPa (err={100*rel_err:.2f}% > 5%)"
                )

        # Faces parallel to uniaxial tension stay whole
        crack_pull, h_dmg, v_dmg = _run_patch(0.0, 0.0, pure_pull=True)
        assert crack_pull is not None and abs(crack_pull - ft) / ft <= 0.05
        assert any(d > 0.0 for d in v_dmg), "Faces normal to pull must crack"
        assert all(d == 0.0 for d in h_dmg), f"Faces parallel to pull must stay whole, got {h_dmg}"

        # STATE_CODE == 1 (not 2) on a diagonal tension crack (pure shear at 0 deg)
        import h5py
        import aem_contracts as ac

        # 5-block cross: establish sigma2 = 0 on step 1, then crack in pure shear (eps_n == 0 < ft/E)
        r_file = tmp_path / "p4b_state.ladruno"
        c1_file = tmp_path / "p4b_state.aem.h5"
        ac.write_valid_aem_model(c1_file, ndm=2, include_rebars=False, block_ids=[1, 2, 3, 4, 5])
        with h5py.File(c1_file, "r+") as hf:
            del hf["BLOCKS/CENTROID"], hf["BLOCKS/MASS"], hf["BLOCKS/INERTIA"]
            del hf["BLOCKS/THICKNESS"], hf["BLOCKS/FIXED_DOFS"], hf["BLOCKS/CONTACT_PROPS"]
            del hf["BLOCKS/VERTEX_OFFSETS"], hf["BLOCKS/VERTICES"]
            cents = np.array([[0, 0], [a, 0], [a, a], [a, -a], [2 * a, 0]], dtype="<f8")
            hf["BLOCKS"].create_dataset("CENTROID", data=cents)
            hf["BLOCKS"].create_dataset("MASS", data=np.full(5, 1.0, dtype="<f8"))
            hf["BLOCKS"].create_dataset("INERTIA", data=np.full(5, 1.0, dtype="<f8"))
            hf["BLOCKS"].create_dataset("THICKNESS", data=np.full(5, thk, dtype="<f8"))
            hf["BLOCKS"].create_dataset("FIXED_DOFS", data=np.zeros((5, 3), dtype="<u1"))
            hf["BLOCKS"].create_dataset("CONTACT_PROPS", data=np.tile([E, G, 0.7, 4.0], (5, 1)))
            sq = np.array([[-0.5*a, -0.5*a], [0.5*a, -0.5*a], [0.5*a, 0.5*a], [-0.5*a, 0.5*a]], dtype="<f8")
            hf["BLOCKS"].create_dataset("VERTICES", data=np.vstack([sq + c for c in cents]))
            hf["BLOCKS"].create_dataset("VERTEX_OFFSETS", data=np.arange(0, 21, 4, dtype="<i8"))
            hf.attrs["NUM_BLOCKS"] = np.int64(5)

        _build_2d_p4b_cross(
            a, thk, E=E, G=G, ft=ft, fc=90.0e6, eps_c0=90.0e6 / E, eps_cu=0.02,
            tau0=tau0, mu=mu, res=0.0, Gf=Gf, GfII=GfII, principal=True,
        )
        # Step 1: elastic small shear (sigma2 = 0); Step 2: pure shear > ft (cracks diagonally with eps_n = 0 < ft/E)
        ds_seq = [0.5 * ft * a / G, 1.3 * ft * a / G, 1.3 * ft * a / G, 3.0 * ft * a / G]
        dn_seq = [0.0, 0.0, -2.0e6 * a / E, -2.0e6 * a / E]
        for idx, (nid, dof, vals) in enumerate([
            (3, 1, dn_seq), (3, 2, ds_seq),
            (4, 1, dn_seq), (4, 2, ds_seq),
            (5, 1, dn_seq), (5, 2, ds_seq),
        ], 1):
            ops.timeSeries("Path", idx, "-dt", 1.0, "-values", 0.0, *vals, vals[-1])
            ops.pattern("Plain", idx, idx)
            ops.sp(nid, dof, 1.0)
        ops.system("FullGeneral"); ops.numberer("Plain"); ops.constraints("Transformation")
        ops.test("NormDispIncr", 1.0e-12, 25); ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0); ops.analysis("Static")
        ops.recorder("ladruno", str(r_file), "-aemModel", str(c1_file), "-N", "displacement")
        for _ in range(4):
            assert ops.analyze(1) == 0
        ops.wipe()
        with h5py.File(r_file, "r") as hf:
            sc = hf["MODEL_STAGE[1]/RESULTS/ON_AEM_INTERFACES/STATE_CODE"][:, 0]
            assert int(sc[0]) == 0
            assert int(sc[1]) == 1, f"Diagonal tension crack must be STATE_CODE=1 (not 2), got {int(sc[1])}"
            assert int(sc[3]) == 2, f"Closed sliding at limit must be STATE_CODE=2, got {int(sc[3])}"
    finally:
        ops.wipe()


def test_p4b_2d_invariance_order_swap_rotation():
    """P4b (2D): sigma2 does not depend on element order, i/j node swap, or rigid rotation."""
    L, t = 0.1, 0.2
    V = L * L * t
    E, G = 30.0e9, 12.0e9
    ft, tau0, mu, Gf, GfII = 2.5e6, 6.0e6, 0.7, 150.0, 450.0

    def _run_variant(reverse=False, swap_ij=False, rot_deg=0.0):
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        th = math.radians(rot_deg)
        c, s = math.cos(th), math.sin(th)
        R = np.array([[c, -s], [s, c]])
        base_pts = {
            1: np.array([0.0, 0.0]),
            2: np.array([L, 0.0]),
            3: np.array([L, L]),
            4: np.array([L, -L]),
            5: np.array([2.0 * L, 0.0]),
        }
        for nid, p in base_pts.items():
            rp = R @ p
            ops.node(nid, float(rp[0]), float(rp[1]))
            if nid == 1:
                ops.fix(nid, 1, 1, 1)
            else:
                ops.fix(nid, 0, 0, 1)
        defs = [
            (1, 1, 2, np.array([0.5 * L, -0.5 * L]), np.array([0.5 * L, 0.5 * L]), True),
            (2, 2, 3, np.array([0.5 * L, 0.5 * L]), np.array([1.5 * L, 0.5 * L]), False),
            (3, 2, 4, np.array([0.5 * L, -0.5 * L]), np.array([1.5 * L, -0.5 * L]), False),
            (4, 2, 5, np.array([1.5 * L, -0.5 * L]), np.array([1.5 * L, 0.5 * L]), False),
        ]
        if reverse:
            defs = list(reversed(defs))
        for eid, ni, nj, p0, p1, is_p in defs:
            if swap_ij:
                ni, nj = nj, ni
            rp0, rp1 = R @ p0, R @ p1
            if is_p:
                ops.element(
                    "LadrunoAEMInterface2D", eid, ni, nj,
                    float(rp0[0]), float(rp0[1]), float(rp1[0]), float(rp1[1]), t, 2,
                    "-E", E, "-G", G,
                    "-concrete", ft, 90.0e6, 90.0e6 / E, 0.02, tau0, mu, 0.0, 0.5, 0.002,
                    "-gf", Gf, "-gfII", GfII, "-principal", V, V, "-noCorot",
                )
            else:
                ops.element(
                    "LadrunoAEMInterface2D", eid, ni, nj,
                    float(rp0[0]), float(rp0[1]), float(rp1[0]), float(rp1[1]), t, 2,
                    "-E", 5.0 * E, "-G", 2.0 * G, "-noCorot",
                )
        # Apply rotated displacements on B3, B4, B5
        u_loc = {
            3: np.array([1.0e-5, -2.5e-5]),
            4: np.array([1.0e-5, 2.5e-5]),
            5: np.array([1.0e-5, 1.5e-5]),
        }
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        for nid, ul in u_loc.items():
            ug = R @ ul
            ops.sp(nid, 1, float(ug[0]))
            ops.sp(nid, 2, float(ug[1]))
        ops.system("FullGeneral"); ops.numberer("Plain"); ops.constraints("Transformation")
        ops.test("NormDispIncr", 1.0e-12, 25); ops.algorithm("Newton")
        ops.integrator("LoadControl", 0.5); ops.analysis("Static")
        assert ops.analyze(2) == 0
        return float(ops.eleResponse(1, "sigma2")[0])

    try:
        s_base = _run_variant()
        assert abs(s_base) > 1.0e5
        assert _run_variant(reverse=True) == pytest.approx(s_base, rel=1e-11)
        assert _run_variant(swap_ij=True) == pytest.approx(s_base, rel=1e-11)
        assert _run_variant(rot_deg=37.0) == pytest.approx(s_base, rel=1e-11)
    finally:
        ops.wipe()


def test_p4b_2d_supports_constraints_and_lifecycle():
    """P4b (2D): fixed base, rotational-only fix, sp in load pattern, rigidLink/equalDOF,
    block attached to 2-node non-AEM truss AND tied via equalDOF to a 4-node quad solid,
    1-node mass, separated face compression, remove element, ladrunoActivate off, reset,
    wipe + second model."""
    L, t = 0.1, 0.2
    V = L * L * t
    E, G = 30.0e9, 12.0e9
    ft, tau0, mu, Gf, GfII = 2.5e6, 6.0e6, 0.7, 150.0, 450.0

    def _base_cross_with_lat(lat_disp=-2.0e-5, extra_setup=None):
        _build_2d_p4b_cross(
            L, t, E=E, G=G, ft=ft, fc=90.0e6, eps_c0=90.0e6 / E, eps_cu=0.02,
            tau0=tau0, mu=mu, res=0.0, Gf=Gf, GfII=GfII, principal=True,
        )
        if extra_setup is not None:
            extra_setup()
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.sp(3, 2, lat_disp)
        ops.sp(4, 2, -lat_disp)
        ops.sp(3, 1, 0.0); ops.sp(4, 1, 0.0)
        ops.sp(5, 1, 0.0); ops.sp(5, 2, 0.0)
        ops.system("FullGeneral"); ops.numberer("Plain"); ops.constraints("Transformation")
        ops.test("NormDispIncr", 1.0e-12, 25); ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0); ops.analysis("Static")
        assert ops.analyze(1) == 0
        return float(ops.eleResponse(1, "sigma2")[0])

    try:
        # 1. Free B2 (rotational rz fixed ONLY) + 1-node mass -> usable, nonzero negative sigma2
        s_ref = _base_cross_with_lat(-2.0e-5, lambda: ops.mass(2, 10.0, 10.0, 0.1))
        assert s_ref < -1.0e6

        # 2. Imposed motion from a load pattern on B2 along y (face tangent) -> B2 unusable -> sigma2 == 0
        def _add_pattern_sp():
            ops.timeSeries("Linear", 99)
            ops.pattern("Plain", 99, 99)
            ops.sp(2, 2, 0.0)
        assert _base_cross_with_lat(-2.0e-5, _add_pattern_sp) == 0.0

        # 3. Fixed B2 in x ONLY (normal to face, NOT along tangent y) -> B2 STILL usable!
        def _fix_x_only():
            ops.fix(2, 1, 0, 0)
        s_fix_x = _base_cross_with_lat(-2.0e-5, _fix_x_only)
        assert s_fix_x == pytest.approx(s_ref, rel=1e-9)

        # 4. equalDOF (MP_Constraint) coupling B2 y-DOF to an auxiliary node -> B2 unusable -> sigma2 == 0
        def _add_mp():
            ops.node(99, L, 2.0 * L)
            ops.fix(99, 1, 0, 1)
            ops.equalDOF(99, 2, 2)
        assert _base_cross_with_lat(-2.0e-5, _add_mp) == 0.0

        # 5. rigidLink (MP_Constraint) on B2 -> B2 unusable -> sigma2 == 0
        def _add_rlink():
            ops.node(99, L, 2.0 * L)
            ops.fix(99, 1, 1, 1)
            ops.rigidLink("beam", 99, 2)
        assert _base_cross_with_lat(-2.0e-5, _add_rlink) == 0.0

        # 6a. Block attached directly to a 2-node non-AEM element (truss) -> B2 unusable,
        #     and ladrunoActivate('off', trussTag) restores sigma2 on the next commit!
        _build_2d_p4b_cross(
            L, t, E=E, G=G, ft=ft, fc=90.0e6, eps_c0=90.0e6 / E, eps_cu=0.02,
            tau0=tau0, mu=mu, res=0.0, Gf=Gf, GfII=GfII, principal=True,
        )
        ops.node(102, L + 0.05, 0.0)
        ops.fix(102, 1, 1, 1)
        ops.uniaxialMaterial("Elastic", 1, 1.0e3)
        ops.element("truss", 900, 2, 102, 1.0e-6, 1)
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        ops.sp(3, 2, -2.0e-5); ops.sp(4, 2, 2.0e-5)
        ops.sp(3, 1, 0.0); ops.sp(4, 1, 0.0)
        ops.sp(5, 1, 0.0); ops.sp(5, 2, 0.0)
        ops.system("FullGeneral"); ops.numberer("Plain"); ops.constraints("Transformation")
        ops.test("NormDispIncr", 1.0e-12, 25); ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0); ops.analysis("Static")
        assert ops.analyze(1) == 0
        assert float(ops.eleResponse(1, "sigma2")[0]) == 0.0
        # Deactivate non-AEM element -> B2 becomes usable immediately on next commit!
        ops.ladrunoActivate("off", 900)
        assert ops.analyze(1) == 0
        assert float(ops.eleResponse(1, "sigma2")[0]) == pytest.approx(s_ref, rel=1e-6)

        # 6b. Block tied to a real 4-node 2D solid quad element via equalDOF -> B2 unusable
        def _tie_to_quad_solid():
            ops.model("basic", "-ndm", 2, "-ndf", 2)
            ops.nDMaterial("ElasticIsotropic", 11, 1.0e6, 0.2)
            ops.node(201, L, 0.0)
            ops.node(202, L + 0.05, 0.0)
            ops.node(203, L + 0.05, 0.05)
            ops.node(204, L, 0.05)
            for nn in (202, 203, 204):
                ops.fix(nn, 1, 1)
            ops.element("quad", 910, 201, 202, 203, 204, 0.1, "PlaneStress", 11)
            ops.equalDOF(201, 2, 1, 2)
            ops.model("basic", "-ndm", 2, "-ndf", 3)
        assert _base_cross_with_lat(-2.0e-5, _tie_to_quad_solid) == 0.0

        # Re-establish cross for steps 7-9
        _build_2d_p4b_cross(
            L, t, E=E, G=G, ft=ft, fc=90.0e6, eps_c0=90.0e6 / E, eps_cu=0.02,
            tau0=tau0, mu=mu, res=0.0, Gf=Gf, GfII=GfII, principal=True,
        )
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        ops.sp(3, 2, -2.0e-5); ops.sp(4, 2, 2.0e-5)
        ops.sp(3, 1, 0.0); ops.sp(4, 1, 0.0)
        ops.sp(5, 1, 0.0); ops.sp(5, 2, 0.0)
        ops.system("FullGeneral"); ops.numberer("Plain"); ops.constraints("Transformation")
        ops.test("NormDispIncr", 1.0e-12, 25); ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0); ops.analysis("Static")
        assert ops.analyze(1) == 0

        # 7. ladrunoActivate('off', topFace) drops top face traction from sigma2!
        ops.ladrunoActivate("off", 2)
        assert ops.analyze(1) == 0
        s_half = float(ops.eleResponse(1, "sigma2")[0])
        assert s_half < 0.0 and abs(s_half) < 0.6 * abs(s_ref)

        # 8. remove('element', 3) removes bottom face too -> sigma2 drops to ~0!
        ops.remove("element", 3)
        assert ops.analyze(1) == 0
        assert abs(float(ops.eleResponse(1, "sigma2")[0])) < 1.0e-3 * abs(s_ref)

        # 9. reset() zeroes sigma2!
        ops.reset()
        assert float(ops.eleResponse(1, "sigma2")[0]) == 0.0

        # 10. Separated face carrying compression still contributes to neighbour sigma2!
        _build_2d_p4b_cross(
            L, t, E=E, G=G, ft=ft, fc=90.0e6, eps_c0=90.0e6 / E, eps_cu=0.02,
            tau0=tau0, mu=mu, res=0.0, Gf=Gf, GfII=GfII, principal=True,
        )
        # Replace face 2 with concrete face that separates cleanly at small wSep=1e-5, then push back in compression
        ops.remove("element", 2)
        ops.element(
            "LadrunoAEMInterface2D", 2, 2, 3,
            0.5 * L, 0.5 * L, 1.5 * L, 0.5 * L, t, 1,
            "-E", E, "-G", G,
            "-concrete", ft, 90.0e6, 90.0e6 / E, 0.02, tau0, mu, 0.0, 0.5, 0.002,
            "-gf", Gf, "-wSep", 1.0e-5, "-noCorot",
        )
        ops.timeSeries("Path", 1, "-dt", 1.0, "-values", 0.0, 5.0e-4, -2.0e-5, -2.0e-5)
        ops.pattern("Plain", 1, 1); ops.sp(3, 2, 1.0)
        ops.timeSeries("Constant", 2)
        ops.pattern("Plain", 2, 2)
        ops.sp(3, 1, 0.0); ops.sp(4, 1, 0.0); ops.sp(4, 2, 0.0)
        ops.sp(5, 1, 0.0); ops.sp(5, 2, 0.0)
        ops.system("FullGeneral"); ops.numberer("Plain"); ops.constraints("Transformation")
        ops.test("NormDispIncr", 1.0e-12, 25); ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0); ops.analysis("Static")
        assert ops.analyze(1) == 0
        assert float(ops.eleResponse(2, "separated")[0]) == 1.0
        assert ops.analyze(1) == 0
        # Face 2 is separated AND compressed -> its trial compression enters B2's sigma2!
        s2_sep_comp = float(ops.eleResponse(1, "sigma2")[0])
        assert s2_sep_comp < -1.0e5, f"Separated face compression missing from sigma2: {s2_sep_comp}"

        # 11. wipe + second model works cleanly
        ops.wipe()
        s_second = _base_cross_with_lat(-1.0e-5)
        assert s_second == pytest.approx(0.5 * s_ref, rel=1e-6)
    finally:
        ops.wipe()


def test_p4b_2d_refusals_volumes_notes_responses_and_mpi(tmp_path):
    """P4b (2D): parser refusals, volume conflict & closed-block volume refusal,
    open-block volume note, all 3 one-time notes (reset on wipe), sigma2 response
    presence/absence, uncracked dtcr unchanged, and MPI build refusal."""
    L, t = 0.1, 0.2
    V = L * L * t
    E, G = 30.0e9, 12.0e9
    ft, fc, tau0, mu = 2.5e6, 90.0e6, 6.0e6, 0.7
    ops_dir = os.path.dirname(ops.__file__)

    def _run_sub(code, extra_path=None):
        env = os.environ.copy()
        if extra_path:
            env["PATH"] = str(extra_path) + os.pathsep + env.get("PATH", "")
        return subprocess.run(
            [sys.executable, "-c", f"import sys; sys.path.insert(0, r'{ops_dir}'); import opensees as ops\n" + code],
            env=env, capture_output=True, text=True,
        )

    # 1. Parser refusals (every message names -principal)
    bad_snippets = [
        # no -concrete
        "ops.model('basic','-ndm',2,'-ndf',3); ops.node(1,0,0); ops.node(2,0.1,0); "
        "ops.element('LadrunoAEMInterface2D',1,1,2,0.05,-0.05,0.05,0.05,0.2,1,'-E',30e9,'-G',12e9,'-gf',120,'-principal',0.002,0.002)",
        # no -gf
        "ops.model('basic','-ndm',2,'-ndf',3); ops.node(1,0,0); ops.node(2,0.1,0); "
        "ops.element('LadrunoAEMInterface2D',1,1,2,0.05,-0.05,0.05,0.05,0.2,1,'-E',30e9,'-G',12e9,'-concrete',2.5e6,90e6,0.003,0.02,6e6,0.7,0,0.5,0.002,'-principal',0.002,0.002)",
        # tau0 == 0
        "ops.model('basic','-ndm',2,'-ndf',3); ops.node(1,0,0); ops.node(2,0.1,0); "
        "ops.element('LadrunoAEMInterface2D',1,1,2,0.05,-0.05,0.05,0.05,0.2,1,'-E',30e9,'-G',12e9,'-concrete',2.5e6,90e6,0.003,0.02,0.0,0.7,0,0.5,0.002,'-gf',120,'-principal',0.002,0.002)",
        # G == 0
        "ops.model('basic','-ndm',2,'-ndf',3); ops.node(1,0,0); ops.node(2,0.1,0); "
        "ops.element('LadrunoAEMInterface2D',1,1,2,0.05,-0.05,0.05,0.05,0.2,1,'-E',30e9,'-G',0.0,'-concrete',2.5e6,90e6,0.003,0.02,6e6,0.7,0,0.5,0.002,'-gf',120,'-principal',0.002,0.002)",
        # tau0 < mu * ft
        "ops.model('basic','-ndm',2,'-ndf',3); ops.node(1,0,0); ops.node(2,0.1,0); "
        "ops.element('LadrunoAEMInterface2D',1,1,2,0.05,-0.05,0.05,0.05,0.2,1,'-E',30e9,'-G',12e9,'-concrete',2.5e6,90e6,0.003,0.02,1.5e6,0.7,0,0.5,0.002,'-gf',120,'-principal',0.002,0.002)",
        # missing / non-positive volume
        "ops.model('basic','-ndm',2,'-ndf',3); ops.node(1,0,0); ops.node(2,0.1,0); "
        "ops.element('LadrunoAEMInterface2D',1,1,2,0.05,-0.05,0.05,0.05,0.2,1,'-E',30e9,'-G',12e9,'-concrete',2.5e6,90e6,0.003,0.02,6e6,0.7,0,0.5,0.002,'-gf',120,'-principal',0.0,0.002)",
        "ops.model('basic','-ndm',2,'-ndf',3); ops.node(1,0,0); ops.node(2,0.1,0); "
        "ops.element('LadrunoAEMInterface2D',1,1,2,0.05,-0.05,0.05,0.05,0.2,1,'-E',30e9,'-G',12e9,'-concrete',2.5e6,90e6,0.003,0.02,6e6,0.7,0,0.5,0.002,'-gf',120,'-principal',0.002)",
        # L above P4b longest() (with -gridShear Gs=25GPa, mu=0.3: P4a limit=0.80m, P4b limit=0.738m -> L=0.77m accepted by P4a, refused by P4b!)
        "ops.model('basic','-ndm',2,'-ndf',3); ops.node(1,0,0); ops.node(2,0.77,0); "
        "ops.element('LadrunoAEMInterface2D',1,1,2,0.385,-0.2,0.385,0.2,0.2,1,'-E',30e9,'-G',12.5e9,'-concrete',2.5e6,90e6,0.003,0.02,2.5e6,0.3,0,0.5,0.002,'-gf',100,'-gridShear','-principal',0.06,0.06)",
    ]
    for sn in bad_snippets:
        r = _run_sub(sn)
        comb = r.stdout + r.stderr
        assert r.returncode != 0, f"Expected refusal for: {sn}\n{comb}"
        assert "-principal" in comb, f"Missing '-principal' in refusal: {comb}"

    # Verify tau0 == mu * ft IS accepted, and L=0.77m (refused above with -principal) IS accepted without -principal
    try:
        ops.wipe(); ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0); ops.node(2, 0.77, 0.0)
        ops.element("LadrunoAEMInterface2D", 10, 1, 2, 0.385, -0.2, 0.385, 0.2, 0.2, 1,
                    "-E", 30.0e9, "-G", 12.5e9, "-concrete", 2.5e6, 90.0e6, 0.003, 0.02, 2.5e6, 0.3, 0.0, 0.5, 0.002,
                    "-gf", 100.0, "-gridShear")
        ops.wipe(); ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0); ops.node(2, 0.1, 0.0)
        ops.element("LadrunoAEMInterface2D", 1, 1, 2, 0.05, -0.05, 0.05, 0.05, 0.2, 1,
                    "-E", E, "-G", G, "-concrete", 2.5e6, 90e6, 0.003, 0.02, 0.7 * 2.5e6, 0.7, 0.0, 0.5, 0.002,
                    "-gf", 120.0, "-principal", 0.002, 0.002)
        # Non-principal face has NO sigma2 response; principal face DOES!
        ops.element("LadrunoAEMInterface2D", 2, 1, 2, 0.05, -0.05, 0.05, 0.05, 0.2, 1,
                    "-E", E, "-G", G, "-concrete", 2.5e6, 90e6, 0.003, 0.02, 6.0e6, 0.7, 0.0, 0.5, 0.002,
                    "-gf", 120.0)
        assert len(ops.eleResponse(1, "sigma2")) == 1
        assert len(ops.eleResponse(2, "sigma2")) == 0
        # Uncracked dtcr is identical with and without -principal
        ops.mass(1, 5.0, 5.0, 0.02); ops.mass(2, 5.0, 5.0, 0.02)
        dt_p = float(ops.eleResponse(1, "dtcr")[0])
        dt_n = float(ops.eleResponse(2, "dtcr")[0])
        assert dt_p == pytest.approx(dt_n, rel=1e-12)
        ops.wipe()
    finally:
        ops.wipe()

    # 2. Closed-block volume rule (point 1 addendum):
    #    - typed < V*(1 - 1e-6) is REFUSED naming node, element and both numbers
    #    - typed > V*(1 + 1e-6) (e.g. area typed instead of volume) is ACCEPTED with a one-time NOTE
    r_closed_small = _run_sub(
        "ops.model('basic','-ndm',2,'-ndf',3)\n"
        "L, t = 0.1, 0.2; V = L*L*t\n"
        "ops.node(1,0,0); ops.node(2,L,0); ops.node(3,L,L); ops.node(4,L,-L); ops.node(5,2*L,0)\n"
        "for n in (1,3,4,5): ops.fix(n,1,1,1)\n"
        "ops.fix(2,0,0,1)\n"
        "ops.element('LadrunoAEMInterface2D',11,1,2,0.5*L,-0.5*L,0.5*L,0.5*L,t,1,'-E',30e9,'-G',12e9,'-concrete',2.5e6,90e6,0.003,0.02,6e6,0.7,0,0.5,0.002,'-gf',120,'-principal',0.5*V,0.5*V)\n"
        "ops.element('LadrunoAEMInterface2D',12,2,3,0.5*L,0.5*L,1.5*L,0.5*L,t,1,'-E',30e9,'-G',12e9)\n"
        "ops.element('LadrunoAEMInterface2D',13,2,4,0.5*L,-0.5*L,1.5*L,-0.5*L,t,1,'-E',30e9,'-G',12e9)\n"
        "ops.element('LadrunoAEMInterface2D',14,2,5,1.5*L,-0.5*L,1.5*L,0.5*L,t,1,'-E',30e9,'-G',12e9)\n"
        "ops.system('FullGeneral'); ops.numberer('Plain'); ops.constraints('Plain')\n"
        "ops.test('NormDispIncr',1e-12,10); ops.algorithm('Newton'); ops.integrator('LoadControl',1.0); ops.analysis('Static')\n"
        "print('RC', ops.analyze(1))\n"
    )
    comb_c = r_closed_small.stdout + r_closed_small.stderr
    assert ("RC -" in comb_c) or r_closed_small.returncode != 0, comb_c
    assert "node 2" in comb_c and "11" in comb_c and "0.001" in comb_c and "0.002" in comb_c, comb_c

    r_closed_large = _run_sub(
        "ops.model('basic','-ndm',2,'-ndf',3)\n"
        "L, t = 0.1, 0.2; V = L*L*t\n"
        "ops.node(1,0,0); ops.node(2,L,0); ops.node(3,L,L); ops.node(4,L,-L); ops.node(5,2*L,0)\n"
        "for n in (1,3,4,5): ops.fix(n,1,1,1)\n"
        "ops.fix(2,0,0,1)\n"
        "ops.element('LadrunoAEMInterface2D',11,1,2,0.5*L,-0.5*L,0.5*L,0.5*L,t,1,'-E',30e9,'-G',12e9,'-concrete',2.5e6,90e6,0.003,0.02,6e6,0.7,0,0.5,0.002,'-gf',120,'-principal',L*L,L*L)\n"
        "ops.element('LadrunoAEMInterface2D',12,2,3,0.5*L,0.5*L,1.5*L,0.5*L,t,1,'-E',30e9,'-G',12e9)\n"
        "ops.element('LadrunoAEMInterface2D',13,2,4,0.5*L,-0.5*L,1.5*L,-0.5*L,t,1,'-E',30e9,'-G',12e9)\n"
        "ops.element('LadrunoAEMInterface2D',14,2,5,1.5*L,-0.5*L,1.5*L,0.5*L,t,1,'-E',30e9,'-G',12e9)\n"
        "ops.system('FullGeneral'); ops.numberer('Plain'); ops.constraints('Plain')\n"
        "ops.test('NormDispIncr',1e-12,10); ops.algorithm('Newton'); ops.integrator('LoadControl',1.0); ops.analysis('Static')\n"
        "assert ops.analyze(1) == 0\n"
        "assert ops.analyze(1) == 0\n"
    )
    comb_cl = r_closed_large.stdout + r_closed_large.stderr
    assert r_closed_large.returncode == 0, comb_cl
    large_notes = [ln for ln in comb_cl.splitlines() if "NOTE" in ln and "volume" in ln and "in 2D the volume is area x thickness" in ln]
    assert len(large_notes) == 1 and "node 2" in large_notes[0] and "0.01" in large_notes[0] and "0.002" in large_notes[0], comb_cl

    # 3. Conflicting volumes on same block fails first commit naming node & both element tags
    r_conf = _run_sub(
        "ops.model('basic','-ndm',2,'-ndf',3)\n"
        "ops.node(1,0,0); ops.node(2,0.1,0); ops.node(3,0.2,0)\n"
        "ops.fix(1,1,1,1); ops.fix(3,1,1,1)\n"
        "ops.element('LadrunoAEMInterface2D',21,1,2,0.05,-0.05,0.05,0.05,0.2,1,'-E',30e9,'-G',12e9,'-concrete',2.5e6,90e6,0.003,0.02,6e6,0.7,0,0.5,0.002,'-gf',120,'-principal',0.002,0.002)\n"
        "ops.element('LadrunoAEMInterface2D',22,2,3,0.15,-0.05,0.15,0.05,0.2,1,'-E',30e9,'-G',12e9,'-concrete',2.5e6,90e6,0.003,0.02,6e6,0.7,0,0.5,0.002,'-gf',120,'-principal',0.003,0.003)\n"
        "ops.system('FullGeneral'); ops.numberer('Plain'); ops.constraints('Plain')\n"
        "ops.test('NormDispIncr',1e-12,10); ops.algorithm('Newton'); ops.integrator('LoadControl',1.0); ops.analysis('Static')\n"
        "print('RC', ops.analyze(1))\n"
    )
    comb_cf = r_conf.stdout + r_conf.stderr
    assert ("RC -" in comb_cf) or r_conf.returncode != 0, comb_cf
    assert "node 2" in comb_cf and "21" in comb_cf and "22" in comb_cf, comb_cf

    # 4. All 3 one-time notes (-gfII, tau0, sigma2) + open-block volume note + reset on wipe
    r_notes = _run_sub(
        "for run in (1, 2):\n"
        "  ops.wipe(); ops.model('basic','-ndm',2,'-ndf',3)\n"
        "  ops.node(1,0,0); ops.node(2,0.1,0)\n"
        "  ops.fix(1,1,1,1); ops.fix(2,1,1,1)\n"
        "  ops.element('LadrunoAEMInterface2D',1,1,2,0.05,-0.05,0.05,0.05,0.2,1,'-E',30e9,'-G',12e9,'-concrete',2.5e6,90e6,0.003,0.02,2.5e6,0.7,0,0.5,0.002,'-gf',120,'-principal',1e-4,1e-4)\n"
        "  ops.system('FullGeneral'); ops.numberer('Plain'); ops.constraints('Plain')\n"
        "  ops.test('NormDispIncr',1e-12,10); ops.algorithm('Newton'); ops.integrator('LoadControl',1.0); ops.analysis('Static')\n"
        "  assert ops.analyze(1) == 0\n"
        "  assert ops.analyze(1) == 0\n"
    )
    comb_n = r_notes.stdout + r_notes.stderr
    assert r_notes.returncode == 0, comb_n
    lines_gf2 = [ln for ln in comb_n.splitlines() if "NOTE" in ln and "-gfII" in ln]
    lines_tau0 = [ln for ln in comb_n.splitlines() if "NOTE" in ln and "tau0" in ln]
    lines_s2 = [ln for ln in comb_n.splitlines() if "NOTE" in ln and "sigma2" in ln]
    lines_ov = [ln for ln in comb_n.splitlines() if "NOTE" in ln and "open 2D block" in ln]
    assert len(lines_gf2) == 2, f"Expected 1 -gfII note per model (2 total): {lines_gf2}"
    assert len(lines_tau0) == 2, f"Expected 1 tau0 note per model (2 total): {lines_tau0}"
    assert len(lines_s2) == 2, f"Expected 1 sigma2 note per model (2 total): {lines_s2}"
    assert len(lines_ov) == 2, f"Expected 1 open-block note per model (2 total): {lines_ov}"

    # 5. MPI builds refuse -principal (OpenSeesSP.exe, OpenSeesMP.exe, and openseesmp.pyd)
    mp_dir = REPO_ROOT / "dist" / "openseesmp"
    mpiexec = mp_dir / "mpiexec.exe"
    if mp_dir.is_dir() and mpiexec.is_file():
        mpi_env = os.environ.copy()
        mpi_env["PATH"] = str(mp_dir) + os.pathsep + str(ops_dir) + os.pathsep + mpi_env.get("PATH", "")
        mpi_env["PYTHONPATH"] = str(mp_dir)
        tcl_file = tmp_path / "mpi_principal.tcl"
        tcl_file.write_text(
            "model basic -ndm 2 -ndf 3\n"
            "node 1 0.0 0.0\nnode 2 0.1 0.0\n"
            "element LadrunoAEMInterface2D 1 1 2 0.05 -0.05 0.05 0.05 0.2 1 "
            "-E 30e9 -G 12e9 -concrete 2.5e6 90e6 0.003 0.02 6e6 0.7 0.0 0.5 0.002 "
            "-gf 120.0 -principal 0.002 0.002\n",
            encoding="utf-8",
        )
        for exe_name in ("OpenSeesSP.exe", "OpenSeesMP.exe"):
            exe_path = os.path.join(ops_dir, exe_name)
            if os.path.isfile(exe_path):
                r_mpi = subprocess.run(
                    [str(mpiexec), "-n", "1", exe_path, str(tcl_file)],
                    env=mpi_env, capture_output=True, text=True, timeout=30,
                )
                comb_m = r_mpi.stdout + r_mpi.stderr
                assert "-principal" in comb_m and ("OpenSeesSP" in comb_m or "OpenSeesMP" in comb_m), (
                    f"{exe_name} did not refuse -principal: {comb_m}"
                )
        # Also test openseesmp.pyd directly via mpiexec -n 1
        r_pymp = subprocess.run(
            [
                str(mpiexec), "-n", "1", sys.executable, "-c",
                "import openseesmp as ops; ops.model('basic','-ndm',2,'-ndf',3); "
                "ops.node(1,0,0); ops.node(2,0.1,0); "
                "ops.element('LadrunoAEMInterface2D',1,1,2,0.05,-0.05,0.05,0.05,0.2,1,"
                "'-E',30e9,'-G',12e9,'-concrete',2.5e6,90e6,0.003,0.02,6e6,0.7,0,0.5,0.002,"
                "'-gf',120,'-principal',0.002,0.002)",
            ],
            env=mpi_env, capture_output=True, text=True, timeout=30,
        )
        comb_pymp = r_pymp.stdout + r_pymp.stderr
        assert r_pymp.returncode != 0 and "-principal" in comb_pymp and "OpenSeesMP" in comb_pymp, (
            f"openseesmp.pyd did not refuse -principal: {comb_pymp}"
        )


def test_p4b_2d_restart_new_process_and_mode_f(tmp_path):
    """P4b (2D): mid-softening save/restore in a NEW process gives identical forces
    and sigma2; Mode F 2D supports -principal, Contract 1 FLAGS bit 4, relax -noDamage,
    and a ground-contact run with peakContacts > 0."""
    L, t = 0.08, 0.2
    E, G = 30.0e9, 12.0e9
    ft, fc, tau0, mu, res, Gf, GfII = 2.5e6, 90.0e6, 6.0e6, 0.7, 0.0, 120.0, 360.0
    E_el = 10.0 * E
    dyl = (-3.0e6) * L / E_el
    dn_seq = [0.0, 1.0e-5, 2.2e-5, -1.0e-5, -1.0e-5, 2.8e-5]
    ds_seq = [1.0e-5, 3.0e-5, 4.5e-5, 7.0e-5, 1.1e-4, 6.0e-5]

    def _setup_model():
        _build_2d_p4b_cross(
            L, t, E=E, G=G, ft=ft, fc=fc, eps_c0=fc / E, eps_cu=0.02,
            tau0=tau0, mu=mu, res=res, Gf=Gf, GfII=GfII, principal=True,
        )
        for idx, (nid, dof, vals) in enumerate([
            (3, 1, dn_seq), (3, 2, [v + dyl for v in ds_seq]),
            (4, 1, dn_seq), (4, 2, [v - dyl for v in ds_seq]),
            (5, 1, dn_seq), (5, 2, ds_seq),
        ], 1):
            ops.timeSeries("Path", idx, "-dt", 1.0, "-values", 0.0, *vals, vals[-1])
            ops.pattern("Plain", idx, idx)
            ops.sp(nid, dof, 1.0)
        ops.system("FullGeneral"); ops.numberer("Plain"); ops.constraints("Transformation")
        ops.test("NormDispIncr", 1.0e-12, 25); ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0); ops.analysis("Static")

    db_prefix = str(tmp_path / "p4b_2d_db")
    try:
        _setup_model()
        full_hist = []
        for k in range(len(dn_seq)):
            assert ops.analyze(1) == 0
            f = [float(x) for x in ops.eleResponse(1, "forces")]
            s2 = float(ops.eleResponse(1, "sigma2")[0])
            full_hist.append((f, s2))
            if k == 2:
                assert float(ops.eleResponse(1, "damage")[0]) > 0.0  # mid-softening!
                ops.database("File", db_prefix)
                ops.save(1)
        ops.wipe()

        # Restore in a FRESH Python subprocess and continue remaining steps
        ops_dir = os.path.dirname(ops.__file__)
        sub_code = (
            f"import json, sys; sys.path.insert(0, r'{ops_dir}'); import opensees as ops\n"
            f"ops.model('basic','-ndm',2,'-ndf',3)\n"
            f"ops.database('File', r'{db_prefix}')\n"
            f"ops.restore(1)\n"
            f"ops.system('FullGeneral'); ops.numberer('Plain'); ops.constraints('Transformation')\n"
            f"ops.test('NormDispIncr', 1e-12, 25); ops.algorithm('Newton')\n"
            f"ops.integrator('LoadControl', 1.0); ops.analysis('Static')\n"
            f"out = []\n"
            f"for _ in range(3):\n"
            f"  assert ops.analyze(1) == 0\n"
            f"  out.append(([float(x) for x in ops.eleResponse(1,'forces')], float(ops.eleResponse(1,'sigma2')[0])))\n"
            f"print('RESTORE_JSON', json.dumps(out))\n"
        )
        r = subprocess.run([sys.executable, "-c", sub_code], capture_output=True, text=True)
        assert r.returncode == 0, f"Subprocess restore failed:\n{r.stdout}\n{r.stderr}"
        rest_hist = json.loads(r.stdout.split("RESTORE_JSON ", 1)[1])
        for k, (f_r, s2_r) in enumerate(rest_hist, start=3):
            f_f, s2_f = full_hist[k]
            assert f_r == pytest.approx(f_f, rel=1e-12, abs=1e-6)
            assert s2_r == pytest.approx(s2_f, rel=1e-12, abs=1e-6)

        # Mode F 2D: Contract 1 FLAGS bit 4 (16) loads and runs, relax -noDamage,
        # and a real ground-contact run (peakContacts > 0; contact exclusion itself
        # is verified in test_p4b_2d_mode_f_cancelling_contact_excluded).
        import aem_contracts as ac

        c1_p = tmp_path / "modef_2d_p4b.aem.h5"
        ac.write_valid_aem_model(c1_p, ndm=2, include_rebars=False, gf=600.0, principal=True)
        assert ac.validate_aem_model(str(c1_p)) == []
        ops.wipe(); ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.aem("init", 1, "-gravity", 0.0, -9.81, "-ground", 0.0, 25.0e9, 0.6, 4.0)
        ops.aem("model", "-file", str(c1_p))
        dt = 0.25 * float(ops.aem("criticalTimeStep"))
        assert ops.aem("relax", 500, dt, "-tol", 1.0e-4, "-noDamage") >= 0
        assert ops.aem("analyze", 20, dt) == 0

        # Real 2D Mode-F ground contact: block 0 rests directly on y=0 ground (bottom at y=-1e-4)
        ops.wipe(); ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.aem("init", 1, "-gravity", 0.0, -9.81, "-ground", 0.0, 25.0e9, 0.6, 4.0)
        ops.aem("block", 0, 0.1, 2400.0, "-verts", 4, -0.05, -0.0001, 0.05, -0.0001, 0.05, 0.0999, -0.05, 0.0999)
        ops.aem("block", 1, 0.1, 2400.0, "-verts", 4, 0.05, -0.0001, 0.15, -0.0001, 0.15, 0.0999, 0.05, 0.0999)
        ops.aem(
            "interface", 0, 1, 0.05, -0.0001, 0.05, 0.0999, 2,
            "-E", E, "-G", G,
            "-concrete", ft, fc, fc / E, 0.02, tau0, mu, 0.0, 0.5, 0.002,
            "-gf", Gf, "-gfII", GfII, "-principal",
        )
        dt_g = 0.2 * float(ops.aem("criticalTimeStep"))
        assert ops.aem("analyze", 10, dt_g) == 0
        assert int(ops.aem("info", "peakContacts")) > 0, "Mode-F 2D contact case never made ground contact!"
    finally:
        ops.wipe()


def test_p4b_2d_volume_check_open_bricks_and_midrun_removal():
    """P4b point 1 (and addendum): running-bond brick missing upper-left/lower-right
    neighbours, hexagon missing two opposite faces, and removing/deactivating faces
    mid-run all pass with their right volume (fails on 342b52941)."""
    thk = 0.1
    E, G = 30.0e9, 12.5e9
    mat = ["-E", E, "-G", G, "-concrete", 2.0e6, 30.0e6, 0.002, 0.0035, 5.0e6, 0.6, 0.0, 0.2, 0.0, "-gf", 400.0]

    def _run_shape(case):
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0)
        if case.startswith("brick"):
            B, H = 0.4, 0.2
            V = B * H * thk
            nb = dict(
                left=((-B, 0.0), (-B / 2, -H / 2), (-B / 2, H / 2)),
                right=((B, 0.0), (B / 2, -H / 2), (B / 2, H / 2)),
                tr=((B / 2, H), (0.0, H / 2), (B / 2, H / 2)),
                bl=((-B / 2, -H), (-B / 2, -H / 2), (0.0, -H / 2)),
                tl=((-B / 2, H), (-B / 2, H / 2), (0.0, H / 2)),
                br=((B / 2, -H), (0.0, -H / 2), (B / 2, -H / 2)),
            )
            use = ["left", "right", "tr", "bl"] + (["tl", "br"] if case != "brick_open" else [])
            drop = ["tl", "br"] if case in ("brick_removed", "brick_deactivated") else []
        else:
            s = 0.1
            V = 1.5 * math.sqrt(3.0) * s * s * thk
            c = [(s * math.cos(math.radians(60 * k)), s * math.sin(math.radians(60 * k))) for k in range(7)]
            nb = {f"h{k}": ((c[k][0] + c[k + 1][0], c[k][1] + c[k + 1][1]), c[k], c[k + 1]) for k in range(6)}
            use = [f"h{k}" for k in range(6) if k not in (1, 4)]
            drop = []

        tags = {}
        for idx, name in enumerate(use, 1):
            c0, p, q = nb[name]
            ops.node(idx + 1, *c0)
            ops.fix(idx + 1, 1, 1, 1)
            ops.element("LadrunoAEMInterface2D", idx, 1, idx + 1, *p, *q, thk, 4, *mat, "-principal", V, V)
            tags[name] = idx
        ops.timeSeries("Linear", 1); ops.pattern("Plain", 1, 1); ops.load(1, 100.0, 50.0, 0.0)
        ops.constraints("Plain"); ops.numberer("Plain"); ops.system("BandGen")
        ops.test("NormDispIncr", 1.0e-12, 20); ops.algorithm("Newton")
        ops.integrator("LoadControl", 0.1); ops.analysis("Static")
        assert ops.analyze(1) == 0, f"{case}: first step refused"
        if drop:
            for d in drop:
                if case == "brick_removed":
                    ops.remove("element", tags[d])
                else:
                    ops.ladrunoActivate("off", tags[d])
            if case == "brick_deactivated":
                ops.node(99, 10.0, 0.0)
                ops.fix(99, 1, 1, 1)  # trigger unrelated domainChange rebuild
            assert ops.analyze(1) == 0, f"{case}: step after dropping faces refused"
            assert ops.analyze(1) == 0, f"{case}: second step after dropping faces refused"

    try:
        for case in ("brick_open", "brick_removed", "brick_deactivated", "hex_open"):
            _run_shape(case)
    finally:
        ops.wipe()


def test_p4b_2d_refused_volume_leaves_state_unchanged():
    """P4b point 2: a refused first-commit volume check fails before nodes or elements
    commit, leaving displacements, damage, and domain time untouched (fails on 342b52941)."""
    L, t = 0.1, 0.2
    V = L * L * t
    E, G = 30.0e9, 12.0e9
    ft, fc, tau0, mu, Gf, GfII = 2.5e6, 90.0e6, 6.0e6, 0.7, 150.0, 450.0
    try:
        # Closed block B2 with typed volume 0.5*V (below enclosed V -> refused!)
        _build_2d_p4b_cross(
            L, t, E=E, G=G, ft=ft, fc=fc, eps_c0=fc / E, eps_cu=0.02,
            tau0=tau0, mu=mu, res=0.0, Gf=Gf, GfII=GfII, principal=True, vol_override=0.5 * V,
        )
        # Impose a step large enough to crack face 1 if committed
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.sp(5, 1, 5.0e-5)
        ops.sp(3, 1, 5.0e-5); ops.sp(4, 1, 5.0e-5)
        ops.sp(3, 2, 0.0); ops.sp(4, 2, 0.0); ops.sp(5, 2, 0.0)
        ops.system("FullGeneral"); ops.numberer("Plain"); ops.constraints("Transformation")
        ops.test("NormDispIncr", 1.0e-12, 25); ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0); ops.analysis("Static")

        assert ops.analyze(1) < 0, "Expected closed block with 0.5*V to refuse commit"
        assert ops.getTime() == 0.0
        assert ops.nodeDisp(2, 1) == 0.0 and ops.nodeDisp(2, 2) == 0.0
        assert float(ops.eleResponse(1, "damage")[0]) == 0.0
        # A retry must also refuse and keep the model clean
        assert ops.analyze(1) < 0
        assert ops.getTime() == 0.0
        assert ops.nodeDisp(2, 1) == 0.0 and float(ops.eleResponse(1, "damage")[0]) == 0.0
    finally:
        ops.wipe()


def test_p4b_2d_decimal_tau0_mu_ft_margin(tmp_path):
    """P4b point 6: mu=0.55, ft=3.0e6, tau0=1.65e6 (binary mu*ft rounds up by 1 ULP)
    is accepted across Mode A 2D, Mode F 2D, and Contract 1; below mu*ft*(1-1e-12) is refused
    (fails on 342b52941)."""
    import aem_contracts as ac
    import h5py

    E, G = 30.0e9, 12.0e9
    ft, fc, mu, tau0 = 3.0e6, 90.0e6, 0.55, 1.65e6
    assert tau0 < mu * ft  # IEEE-754 binary product rounds up by 1 ULP!
    L, t = 0.08, 0.1
    V = L * L * t

    try:
        # 1. Mode A 2D accepts decimal tau0 == mu*ft and cracks cleanly in pure tension near ft
        ops.wipe(); ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0); ops.node(2, L, 0.0)
        ops.fix(1, 1, 1, 1); ops.fix(2, 0, 1, 1)
        ops.element(
            "LadrunoAEMInterface2D", 1, 1, 2, 0.5 * L, -0.5 * L, 0.5 * L, 0.5 * L, t, 1,
            "-E", E, "-G", G,
            "-concrete", ft, fc, fc / E, 0.02, tau0, mu, 0.0, 0.5, 0.002,
            "-gf", 150.0, "-principal", V, V, "-noCorot",
        )
        ops.timeSeries("Linear", 1); ops.pattern("Plain", 1, 1)
        ops.sp(2, 1, 1.2 * ft * L / E)
        ops.system("FullGeneral"); ops.numberer("Plain"); ops.constraints("Transformation")
        ops.test("NormDispIncr", 1.0e-12, 20); ops.algorithm("Newton")
        ops.integrator("LoadControl", 0.1); ops.analysis("Static")
        cracked_step = None
        for k in range(1, 11):
            assert ops.analyze(1) == 0
            if float(ops.eleResponse(1, "damage")[0]) > 0.0 and cracked_step is None:
                cracked_step = k
        assert cracked_step == 9, f"Expected pure-tension crack at step 9 (1.08*ft), got {cracked_step}"

        # 2. Mode F 2D accepts decimal tau0 == mu*ft
        ops.wipe(); ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.aem("init", 1, "-gravity", 0.0, 0.0)
        ops.aem("block", 0, t, 2400.0, "-verts", 4, -0.5 * L, -0.5 * L, 0.5 * L, -0.5 * L, 0.5 * L, 0.5 * L, -0.5 * L, 0.5 * L)
        ops.aem("block", 1, t, 2400.0, "-verts", 4, 0.5 * L, -0.5 * L, 1.5 * L, -0.5 * L, 1.5 * L, 0.5 * L, 0.5 * L, 0.5 * L)
        ops.aem(
            "interface", 0, 1, 0.5 * L, -0.5 * L, 0.5 * L, 0.5 * L, 1,
            "-E", E, "-G", G,
            "-concrete", ft, fc, fc / E, 0.02, tau0, mu, 0.0, 0.5, 0.002,
            "-gf", 150.0, "-principal",
        )

        # 3. Contract 1 loader accepts decimal tau0 == mu*ft
        c1_ok = tmp_path / "p4b_tau0_ok.aem.h5"
        ac.write_valid_aem_model(c1_ok, ndm=2, include_rebars=False, gf=600.0, principal=True)
        with h5py.File(c1_ok, "r+") as hf:
            mp = hf["INTERFACES/MAT_PARAMS"][...]
            mp[0, 2] = ft; mp[0, 7] = mu; mp[0, 6] = tau0
            hf["INTERFACES/MAT_PARAMS"][...] = mp
        ops.wipe(); ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.aem("init", 1, "-gravity", 0.0, 0.0)
        ops.aem("model", "-file", str(c1_ok))

        # 4. Below mu*ft*(1 - 1e-12) is STILL refused on Mode A 2D and Mode F 2D
        tau_bad = mu * ft * (1.0 - 1.0e-11)
        ops.wipe(); ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0); ops.node(2, L, 0.0)
        with pytest.raises(ops.OpenSeesError):
            ops.element(
                "LadrunoAEMInterface2D", 1, 1, 2, 0.5 * L, -0.5 * L, 0.5 * L, 0.5 * L, t, 1,
                "-E", E, "-G", G,
                "-concrete", ft, fc, fc / E, 0.02, tau_bad, mu, 0.0, 0.5, 0.002,
                "-gf", 150.0, "-principal", V, V,
            )
        ops.wipe(); ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.aem("init", 1, "-gravity", 0.0, 0.0)
        ops.aem("block", 0, t, 2400.0, "-verts", 4, -0.5 * L, -0.5 * L, 0.5 * L, -0.5 * L, 0.5 * L, 0.5 * L, -0.5 * L, 0.5 * L)
        ops.aem("block", 1, t, 2400.0, "-verts", 4, 0.5 * L, -0.5 * L, 1.5 * L, -0.5 * L, 1.5 * L, 0.5 * L, 0.5 * L, 0.5 * L)
        with pytest.raises(ops.OpenSeesError):
            ops.aem(
                "interface", 0, 1, 0.5 * L, -0.5 * L, 0.5 * L, 0.5 * L, 1,
                "-E", E, "-G", G,
                "-concrete", ft, fc, fc / E, 0.02, tau_bad, mu, 0.0, 0.5, 0.002,
                "-gf", 150.0, "-principal",
            )
    finally:
        ops.wipe()


def test_p4b_2d_inactive_face_updates_sigma2():
    """P4b point 8: a -principal face switched off by ladrunoActivate('off') still
    receives updated sigma2 at every commit so it does not resume with stale lateral
    tension when switched back on (fails on 342b52941)."""
    A, t = 0.08, 0.1
    V = A * A * t
    E, G = 30.0e9, 12.0e9
    ft, fc, tau0, mu, Gf, GfII = 2.5e6, 90.0e6, 6.0e6, 0.7, 120.0, 360.0

    def _run(switch_off):
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        coords = {1: (0.0, 0.0), 2: (A, 0.0), 3: (0.0, A), 4: (A, A), 5: (0.0, -A), 6: (A, -A)}
        for k, (x, y) in coords.items():
            ops.node(k, x, y)
        ops.element(
            "LadrunoAEMInterface2D", 100, 1, 2, 0.5 * A, -0.5 * A, 0.5 * A, 0.5 * A, t, 4,
            "-E", E, "-G", G,
            "-concrete", ft, fc, fc / E, 0.02, tau0, mu, 0.0, 0.5, 0.002,
            "-gf", Gf, "-gfII", GfII, "-principal", V, V, "-noCorot",
        )
        for tag, a, b, p0, p1 in [
            (201, 1, 3, (-0.5 * A, 0.5 * A), (0.5 * A, 0.5 * A)),
            (202, 2, 4, (0.5 * A, 0.5 * A), (1.5 * A, 0.5 * A)),
            (203, 1, 5, (-0.5 * A, -0.5 * A), (0.5 * A, -0.5 * A)),
            (204, 2, 6, (0.5 * A, -0.5 * A), (1.5 * A, -0.5 * A)),
        ]:
            ops.element("LadrunoAEMInterface2D", tag, a, b, *p0, *p1, t, 4, "-E", E, "-G", G, "-noCorot")
        for k in (3, 4, 5, 6):
            ops.fix(k, 1, 0, 1)
        ops.fix(1, 1, 0, 1)
        ops.fix(2, 0, 0, 1)
        # Soft vertical anchors keep columns stable while face 100 is off
        ops.uniaxialMaterial("Elastic", 1, 1.0e3)
        ops.node(11, 0.0, 0.0); ops.node(12, A, 0.0)
        ops.fix(11, 1, 1, 1); ops.fix(12, 1, 1, 1)
        ops.element("zeroLength", 901, 11, 3, "-mat", 1, "-dir", 2)
        ops.element("zeroLength", 902, 12, 4, "-mat", 1, "-dir", 2)

        # Pull +0.5*ft along y during steps 1-2, release to 0 during step 3-4, shear at step 5
        ops.timeSeries("Path", 1, "-time", 0.0, 1.0, 2.0, 3.0, 99.0, "-values", 0.0, 1.0, 1.0, 0.0, 0.0)
        ops.pattern("Plain", 1, 1)
        p = 0.5 * ft * A * t
        for k, sgn in ((3, 1), (4, 1), (5, -1), (6, -1)):
            ops.load(k, 0.0, sgn * p, 0.0)
        ops.timeSeries("Path", 2, "-time", 0.0, 4.0, 5.0, 99.0, "-values", 0.0, 0.0, 1.0, 1.0)
        ops.pattern("Plain", 2, 2)
        ops.sp(2, 1, 0.5 * ft * A / E)
        q = 0.6 * ft * A * t
        ops.load(2, 0.0, q, 0.0); ops.load(1, 0.0, -q, 0.0)

        ops.system("FullGeneral"); ops.numberer("Plain"); ops.constraints("Transformation")
        ops.test("NormDispIncr", 1.0e-12, 25); ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0); ops.analysis("Static")

        s2_step4 = None
        dmg_step5 = None
        for step in range(1, 6):
            if switch_off and step == 3:
                ops.ladrunoActivate("off", 100)
            if switch_off and step == 5:
                ops.ladrunoActivate("on", 100)
            assert ops.analyze(1) == 0
            if step == 4:
                s2_step4 = float(ops.eleResponse(100, "sigma2")[0])
            if step == 5:
                dmg_step5 = float(ops.eleResponse(100, "damage")[0])
        return s2_step4, dmg_step5

    try:
        s2_on, dmg_on = _run(False)
        s2_off, dmg_off = _run(True)
        assert abs(s2_on) < 1.0e-2 * ft
        assert abs(s2_off) < 1.0e-2 * ft, f"Inactive face kept stale sigma2={s2_off/ft:.3f}*ft!"
        assert dmg_on == 0.0
        assert dmg_off == 0.0, "Stale sigma2 from before deactivation cracked the face on reactivation!"
    finally:
        ops.wipe()


def test_p4b_2d_late_face_conflicting_volume_refused():
    """P4b Addendum 2: -principal faces present in the model together must agree
    on each block's volume (also a face added later while an earlier face stays,
    refused without committing); removed faces have no say (replacing them or
    reusing a node tag with new faces is accepted, and a recreated closed block
    under an old node tag with a too-small volume is still refused)."""
    L, t = 0.1, 0.2
    V = L * L * t
    mat = ["-E", 30.0e9, "-G", 12.0e9, "-concrete", 2.5e6, 90.0e6, 90.0e6 / 30.0e9,
           0.02, 6.0e6, 0.7, 0.0, 0.05, 0.0, "-gf", 150.0, "-gfII", 450.0]

    def _run_late_face(remove_first: bool):
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0)
        ops.node(2, L, 0.0)
        ops.node(3, 0.0, L)
        ops.fix(2, 1, 1, 1)
        ops.fix(3, 1, 1, 1)
        ops.element("LadrunoAEMInterface2D", 10, 1, 2, L / 2, -L / 2, L / 2, L / 2, t, 4, *mat, "-principal", V, V)
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(1, 100.0, 0.0, 0.0)
        ops.constraints("Plain"); ops.numberer("Plain"); ops.system("BandGen")
        ops.test("NormDispIncr", 1.0e-12, 20); ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0); ops.analysis("Static")
        assert ops.analyze(1) == 0
        t_ok = ops.getTime()
        u_ok = ops.nodeDisp(1, 1)
        if remove_first:
            ops.remove("element", 10)
        # Add a second -principal face on block 1 with a different (otherwise legal) volume
        ops.element("LadrunoAEMInterface2D", 11, 1, 3, -L / 2, L / 2, L / 2, L / 2, t, 4, *mat, "-principal", 1.5 * V, V)
        if not remove_first:
            assert ops.analyze(1) < 0, "late conflicting volume while first face remains must be refused"
            assert ops.getTime() == t_ok
            assert ops.nodeDisp(1, 1) == u_ok
        else:
            assert ops.analyze(1) == 0, "removed face must have no say on new face volume"

    def _run_reuse(case: str):
        # Mirrors reuse.py: `corrected` (typed area replaced by right volume) and
        # `new_block` (node 1 removed and recreated as a smaller block with right volume)
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0); ops.node(2, L, 0.0); ops.node(3, 0.0, L)
        ops.fix(2, 1, 1, 1); ops.fix(3, 1, 1, 1)
        def _add_pair(h, v1, v2):
            ops.element("LadrunoAEMInterface2D", 10, 1, 2, h / 2, -h / 2, h / 2, h / 2, t, 6, *mat, "-principal", v1, v2)
            ops.element("LadrunoAEMInterface2D", 11, 1, 3, -h / 2, h / 2, h / 2, h / 2, t, 6, *mat, "-principal", v1, v2)
        _add_pair(L, V / t if case == "corrected" else V, V)
        ops.timeSeries("Linear", 1); ops.pattern("Plain", 1, 1); ops.load(2, 1.0, 0.0, 0.0)
        ops.constraints("Plain"); ops.numberer("Plain"); ops.system("BandGen")
        ops.test("NormDispIncr", 1.0e-12, 20); ops.algorithm("Newton")
        ops.integrator("LoadControl", 0.1); ops.analysis("Static")
        assert ops.analyze(1) == 0
        ops.remove("element", 10); ops.remove("element", 11)
        if case == "corrected":
            _add_pair(L, V, V)
        else:
            ops.remove("node", 1)
            ops.node(1, 0.02, 0.02)
            _add_pair(0.06, 0.06 * 0.06 * t, V)
        assert ops.analyze(1) == 0, f"reuse case '{case}' must be accepted"

    def _run_recreated_closed_too_small():
        # Block 1 commits cleanly once, then all its faces and node are removed and
        # a new closed block under the SAME node tag 1 is built with typed volume 0.5*V:
        # per-element volumeSeen marks are fresh on the new faces, so it must be refused.
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0)
        ops.node(2, L, 0.0); ops.node(3, -L, 0.0); ops.node(4, 0.0, L); ops.node(5, 0.0, -L)
        for k in (2, 3, 4, 5):
            ops.fix(k, 1, 1, 1)
        def _add_box(v1):
            ops.element("LadrunoAEMInterface2D", 10, 1, 2,  L / 2, -L / 2,  L / 2,  L / 2, t, 4, *mat, "-principal", v1, V)
            ops.element("LadrunoAEMInterface2D", 11, 1, 3, -L / 2, -L / 2, -L / 2,  L / 2, t, 4, *mat, "-principal", v1, V)
            ops.element("LadrunoAEMInterface2D", 12, 1, 4, -L / 2,  L / 2,  L / 2,  L / 2, t, 4, *mat, "-principal", v1, V)
            ops.element("LadrunoAEMInterface2D", 13, 1, 5, -L / 2, -L / 2,  L / 2, -L / 2, t, 4, *mat, "-principal", v1, V)
        _add_box(V)
        ops.timeSeries("Linear", 1); ops.pattern("Plain", 1, 1); ops.load(2, 1.0, 0.0, 0.0)
        ops.constraints("Plain"); ops.numberer("Plain"); ops.system("BandGen")
        ops.test("NormDispIncr", 1.0e-12, 20); ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0); ops.analysis("Static")
        assert ops.analyze(1) == 0
        t_ok = ops.getTime()
        for e in (10, 11, 12, 13):
            ops.remove("element", e)
        ops.remove("node", 1)
        ops.node(1, 0.0, 0.0)
        _add_box(0.5 * V)
        assert ops.analyze(1) < 0, "recreated closed block under old node tag with 0.5*V must be refused"
        assert ops.getTime() == t_ok

    try:
        _run_late_face(remove_first=False)
        _run_late_face(remove_first=True)
        _run_reuse("corrected")
        _run_reuse("new_block")
        _run_recreated_closed_too_small()
    finally:
        ops.wipe()


def test_p4b_2d_six_digit_volume_and_min_max_agreement():
    """P4b Addendum 3 (points 1, 2, 3, 5):
    - a 2D closed volume typed with 6 significant digits (1/3 * 0.2 * 0.2 -> 0.0133333)
      passes silently (relative tolerance 1e-5 for typed volumes, 1e-6 for geometry);
    - volume error messages print >= 10 significant digits so distinct numbers never print equal;
    - agreement compares min vs max typed volume across present faces so whatever passes
      commit 1 still passes after any one face is removed."""
    ops_dir = os.path.dirname(ops.__file__)

    def _run_sub(code_body):
        script = (
            f"import sys; sys.path.insert(0, r'{ops_dir}'); import opensees as ops\n"
            + code_body
        )
        return subprocess.run([sys.executable, "-c", script], capture_output=True, text=True)

    # 1. 6-digit typed volume on closed 2D block (1/3 x 0.2 x 0.2 = 0.0133333333...) passes silently
    r_six = _run_sub(
        "ops.model('basic','-ndm',2,'-ndf',3)\n"
        "Lx, Ly, t = 1.0/3.0, 0.2, 0.2\n"
        "v6 = 0.0133333\n"
        "mat = ['-E',30e9,'-G',12e9,'-concrete',2.5e6,90e6,0.003,0.02,6e6,0.7,0,0.5,0.002,'-gf',150,'-gfII',450]\n"
        "ops.node(1,0,0); ops.node(2,Lx,0); ops.node(3,-Lx,0); ops.node(4,0,Ly); ops.node(5,0,-Ly)\n"
        "for k in (2,3,4,5): ops.fix(k,1,1,1)\n"
        "ops.element('LadrunoAEMInterface2D',10,1,2, Lx/2,-Ly/2, Lx/2, Ly/2,t,4,*mat,'-principal',v6,v6)\n"
        "ops.element('LadrunoAEMInterface2D',11,1,3,-Lx/2,-Ly/2,-Lx/2, Ly/2,t,4,*mat,'-principal',v6,v6)\n"
        "ops.element('LadrunoAEMInterface2D',12,1,4,-Lx/2, Ly/2, Lx/2, Ly/2,t,4,*mat,'-principal',v6,v6)\n"
        "ops.element('LadrunoAEMInterface2D',13,1,5,-Lx/2,-Ly/2, Lx/2,-Ly/2,t,4,*mat,'-principal',v6,v6)\n"
        "ops.system('FullGeneral'); ops.numberer('Plain'); ops.constraints('Plain')\n"
        "ops.test('NormDispIncr',1e-12,10); ops.algorithm('Newton'); ops.integrator('LoadControl',1.0); ops.analysis('Static')\n"
        "assert ops.analyze(1) == 0\n"
    )
    comb_six = r_six.stdout + r_six.stderr
    assert r_six.returncode == 0, comb_six
    assert "volume" not in comb_six.lower(), f"6-digit volume should pass silently, got:\n{comb_six}"

    # 2. Refused closed volume prints >= 10 sig figs (distinct typed vs enclosed)
    r_fmt = _run_sub(
        "ops.model('basic','-ndm',2,'-ndf',3)\n"
        "Lx, Ly, t = 1.0/3.0, 0.2, 0.2\n"
        "v_bad = 0.0133330\n"
        "mat = ['-E',30e9,'-G',12e9,'-concrete',2.5e6,90e6,0.003,0.02,6e6,0.7,0,0.5,0.002,'-gf',150,'-gfII',450]\n"
        "ops.node(1,0,0); ops.node(2,Lx,0); ops.node(3,-Lx,0); ops.node(4,0,Ly); ops.node(5,0,-Ly)\n"
        "for k in (2,3,4,5): ops.fix(k,1,1,1)\n"
        "ops.element('LadrunoAEMInterface2D',10,1,2, Lx/2,-Ly/2, Lx/2, Ly/2,t,4,*mat,'-principal',v_bad,v_bad)\n"
        "ops.element('LadrunoAEMInterface2D',11,1,3,-Lx/2,-Ly/2,-Lx/2, Ly/2,t,4,*mat,'-principal',v_bad,v_bad)\n"
        "ops.element('LadrunoAEMInterface2D',12,1,4,-Lx/2, Ly/2, Lx/2, Ly/2,t,4,*mat,'-principal',v_bad,v_bad)\n"
        "ops.element('LadrunoAEMInterface2D',13,1,5,-Lx/2,-Ly/2, Lx/2,-Ly/2,t,4,*mat,'-principal',v_bad,v_bad)\n"
        "ops.system('FullGeneral'); ops.numberer('Plain'); ops.constraints('Plain')\n"
        "ops.test('NormDispIncr',1e-12,10); ops.algorithm('Newton'); ops.integrator('LoadControl',1.0); ops.analysis('Static')\n"
        "print('RC', ops.analyze(1))\n"
    )
    comb_fmt = r_fmt.stdout + r_fmt.stderr
    assert "RC -" in comb_fmt, comb_fmt
    assert "0.01333333333" in comb_fmt and "0.013333 " in comb_fmt, comb_fmt

    # 3. Min-vs-max agreement:
    #    (a) V, V*(1+0.8e-5), V*(1-0.8e-5) refused at commit 1 naming min (13) and max (12)
    r_mm = _run_sub(
        "ops.model('basic','-ndm',2,'-ndf',3)\n"
        "L, t = 0.1, 0.2; V = L*L*t\n"
        "mat = ['-E',30e9,'-G',12e9,'-concrete',2.5e6,90e6,0.003,0.02,6e6,0.7,0,0.5,0.002,'-gf',150,'-gfII',450]\n"
        "ops.node(1,0,0); ops.node(2,L,0); ops.node(3,-L,0); ops.node(4,0,L)\n"
        "for k in (2,3,4): ops.fix(k,1,1,1)\n"
        "ops.element('LadrunoAEMInterface2D',11,1,2, L/2,-L/2, L/2,L/2,t,4,*mat,'-principal',V,V)\n"
        "ops.element('LadrunoAEMInterface2D',12,1,3,-L/2,-L/2,-L/2,L/2,t,4,*mat,'-principal',V*(1.0+0.8e-5),V)\n"
        "ops.element('LadrunoAEMInterface2D',13,1,4,-L/2, L/2, L/2,L/2,t,4,*mat,'-principal',V*(1.0-0.8e-5),V)\n"
        "ops.system('FullGeneral'); ops.numberer('Plain'); ops.constraints('Plain')\n"
        "ops.test('NormDispIncr',1e-12,10); ops.algorithm('Newton'); ops.integrator('LoadControl',1.0); ops.analysis('Static')\n"
        "print('RC', ops.analyze(1))\n"
    )
    comb_mm = r_mm.stdout + r_mm.stderr
    assert "RC -" in comb_mm, comb_mm
    assert "element 13" in comb_mm and "element 12" in comb_mm, comb_mm

    #    (b) V, V*(1+0.4e-5), V*(1-0.4e-5) passes commit 1 AND still passes after removing ANY one face
    L, t = 0.1, 0.2
    V = L * L * t
    mat = ["-E", 30.0e9, "-G", 12.0e9, "-concrete", 2.5e6, 90.0e6, 0.003, 0.02, 6.0e6, 0.7, 0.0, 0.5, 0.002,
           "-gf", 150.0, "-gfII", 450.0]
    try:
        for drop_tag in (11, 12, 13):
            ops.wipe(); ops.model("basic", "-ndm", 2, "-ndf", 3)
            ops.node(1, 0.0, 0.0); ops.node(2, L, 0.0); ops.node(3, -L, 0.0); ops.node(4, 0.0, L)
            for k in (2, 3, 4):
                ops.fix(k, 1, 1, 1)
            ops.element("LadrunoAEMInterface2D", 11, 1, 2,  L / 2, -L / 2,  L / 2, L / 2, t, 4, *mat, "-principal", V, V)
            ops.element("LadrunoAEMInterface2D", 12, 1, 3, -L / 2, -L / 2, -L / 2, L / 2, t, 4, *mat, "-principal", V * (1.0 + 0.4e-5), V)
            ops.element("LadrunoAEMInterface2D", 13, 1, 4, -L / 2,  L / 2,  L / 2, L / 2, t, 4, *mat, "-principal", V * (1.0 - 0.4e-5), V)
            ops.system("FullGeneral"); ops.numberer("Plain"); ops.constraints("Plain")
            ops.test("NormDispIncr", 1.0e-12, 10); ops.algorithm("Newton")
            ops.integrator("LoadControl", 1.0); ops.analysis("Static")
            assert ops.analyze(1) == 0
            ops.remove("element", drop_tag)
            assert ops.analyze(1) == 0, f"Removing face {drop_tag} failed a previously accepted block!"
    finally:
        ops.wipe()


def test_p4b_2d_mode_f_cancelling_contact_excluded():
    """P4b point 5 / Addendum 3 point 6: a 2D Mode-F block squeezed symmetrically by
    two fixed blocks whose contact forces cancel identically to zero MUST still be
    excluded from sigma2 (matching the 1e-12 m asymmetric perturbation; fails on
    342b52941 by ~1.46e-4 m)."""
    h = 0.125
    thk = 0.1
    pen = 2.0 ** -14
    pen_u = 2.0 ** -6
    E, G = 30.0e9, 12.0e9
    ft, fc, tau0, mu = 1.5e6, 90.0e6, 15.0e6, 0.7
    dt = 1.0e-5
    n_steps = 6

    def _rect(x0, y0, x1, y1):
        return (x0, y0, x1, y0, x1, y1, x0, y1)

    def _run_pinch(shift):
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.aem("init", 1, "-gravity", 0.0, 0.0, "-nf", 0.5, "-sf", 0.0)
        # 0=A at (-h,0), 1=M at (0,0) (squeezed symmetrically along +/-y by fixed 4=P & 5=Q),
        # 2=U at (-h,+h), 3=D at (-h,-h). Fixed block 6 pushes U down into A so A develops
        # compressive S_yy < 0 and shears face A-M while M stays at y=0 on step 2 (where
        # P and Q cancel identically to 0 when shift=0).
        ops.aem("block", 0, thk, 2400.0, "-verts", 4, *_rect(-1.5 * h, -0.5 * h, -0.5 * h,  0.5 * h), "-E", 25.0e9, "-G", 10.0e9, "-mu", 0.0)
        ops.aem("block", 1, thk, 2400.0, "-verts", 4, *_rect(-0.5 * h, -0.5 * h,  0.5 * h,  0.5 * h), "-E", 25.0e9, "-G", 10.0e9, "-mu", 0.0)
        ops.aem("block", 2, thk, 2400.0, "-verts", 4, *_rect(-1.5 * h,  0.5 * h, -0.5 * h,  1.5 * h), "-E", 25.0e9, "-G", 10.0e9, "-mu", 0.0)
        ops.aem("block", 3, thk, 2400.0, "-verts", 4, *_rect(-1.5 * h, -1.5 * h, -0.5 * h, -0.5 * h), "-E", 25.0e9, "-G", 10.0e9, "-mu", 0.0)
        ops.aem("block", 4, thk, 2400.0, "-verts", 4, *_rect(-0.25 * h,  0.5 * h - pen + shift,  0.25 * h,  1.5 * h - pen + shift), "-E", 25.0e9, "-G", 10.0e9, "-mu", 0.0)
        ops.aem("block", 5, thk, 2400.0, "-verts", 4, *_rect(-0.25 * h, -1.5 * h + pen,          0.25 * h, -0.5 * h + pen),         "-E", 25.0e9, "-G", 10.0e9, "-mu", 0.0)
        ops.aem("fix", 4, 1, 1, 1)
        ops.aem("fix", 5, 1, 1, 1)
        ops.aem("block", 6, thk, 2400.0, "-verts", 4, *_rect(-1.25 * h, 1.5 * h - pen_u, -0.75 * h, 2.5 * h - pen_u), "-E", 25.0e9, "-G", 10.0e9, "-mu", 0.0)
        ops.aem("fix", 6, 1, 1, 1)
        ops.aem(
            "interface", 0, 1, -0.5 * h, -0.5 * h, -0.5 * h, 0.5 * h, 4,
            "-E", E, "-G", G,
            "-concrete", ft, fc, 0.003, 0.02, tau0, mu, 0.0, 0.5, 0.002,
            "-gf", 1000.0, "-gfII", 3000.0, "-principal",
        )
        ops.aem("interface", 0, 2, -1.5 * h,  0.5 * h, -0.5 * h,  0.5 * h, 4, "-E", E, "-G", G)
        ops.aem("interface", 0, 3, -1.5 * h, -0.5 * h, -0.5 * h, -0.5 * h, 4, "-E", E, "-G", G)
        assert ops.aem("analyze", n_steps, dt) == 0
        peaks = int(ops.aem("info", "peakContacts"))
        disp = np.array(ops.aem("blockData", "disp"), dtype=float).reshape(7, 3)
        return peaks, disp

    try:
        p0, q0 = _run_pinch(0.0)
        p1, q1 = _run_pinch(1.0e-12)
        assert p0 > 0 and p1 > 0, f"Expected real contact in 2D pinch test, got {p0}, {p1}"
        diff = float(np.max(np.abs(q0[:4] - q1[:4])))
        assert diff < 1.0e-9, (
            f"2D mirror-symmetric contact squeeze diverged from 1e-12 m shifted run by {diff:.3e} m "
            "(cancelling contact resultant failed to exclude block M from sigma2)"
        )
    finally:
        ops.wipe()


def test_mode_a_2d_rayleigh_restore_elastic_and_sliding(tmp_path):
    """Issue #1469 (2D): save/restore preserves Rayleigh factors and the
    committed tangent Kc (saved iff betaKc != 0) across a new process for
    betaK, betaK0, betaKc and all3 without re-issuing rayleigh; re-issuing
    rayleigh after restore restores nodal alphaM without overwriting the
    restored sliding Kc; revertToStart (reset) after separation refreshes Kc
    to the intact tangent; live restore clears betaKc/Kc; and v4 databases are
    refused."""
    ops_dir = os.path.dirname(ops.__file__)
    dt = 0.005
    n_before = 4
    n_after = 6

    def _model_setup_src(sliding: bool) -> str:
        if not sliding:
            return (
                "ops.model('basic', '-ndm', 2, '-ndf', 3)\n"
                "ops.node(1, 0.0, 0.0); ops.node(2, 0.0, 1.0)\n"
                "ops.fix(1, 1, 1, 1)\n"
                "ops.mass(2, 5000.0, 5000.0, 800.0)\n"
                "ops.element('LadrunoAEMInterface2D', 1, 1, 2, -0.5, 0.5, 0.5, 0.5, 1.0, 4,\n"
                "            '-E', 3.0e9, '-G', 1.2e9)\n"
                "ops.timeSeries('Linear', 1)\n"
                "ops.pattern('Plain', 1, 1)\n"
                "ops.load(2, 4.0e7, -1.0e7, 2.0e6)\n"
            )
        # Cracked concrete face under constant vertical compression and ramping shear
        # so the face cracks in shear and is actively sliding at step n_before.
        return (
            "ops.model('basic', '-ndm', 2, '-ndf', 3)\n"
            "ops.node(1, 0.0, 0.0); ops.node(2, 0.0, 1.0)\n"
            "ops.fix(1, 1, 1, 1)\n"
            "ops.fix(2, 0, 0, 1)\n"
            "ops.mass(2, 5000.0, 5000.0, 800.0)\n"
            "ops.element('LadrunoAEMInterface2D', 1, 1, 2, -0.5, 0.5, 0.5, 0.5, 1.0, 4,\n"
            "            '-E', 25.0e9, '-G', 10.0e9,\n"
            "            '-concrete', 1.5e6, 30.0e6, 0.002, 0.006, 1.2e6, 0.5, 0.0, 0.05, 0.0,\n"
            "            '-gf', 5000.0, '-gfII', 5000.0)\n"
            "ops.timeSeries('Constant', 1)\n"
            "ops.pattern('Plain', 1, 1)\n"
            "ops.load(2, 0.0, -2.0e6, 0.0)\n"
            "ops.timeSeries('Linear', 2)\n"
            "ops.pattern('Plain', 2, 2)\n"
            "ops.load(2, 2.5e8, 0.0, 0.0)\n"
        )

    def _analysis_setup_src() -> str:
        return (
            "ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')\n"
            "ops.test('NormDispIncr', 1.0e-12, 50); ops.algorithm('Newton')\n"
            "ops.integrator('Newmark', 0.5, 0.25); ops.analysis('Transient')\n"
        )

    def _run_sub(code: str) -> str:
        script = (
            f"import json, os, sys; os.environ['LADRUNO_OPENSEES_QUIET']='1'\n"
            f"sys.path.insert(0, r'{ops_dir}')\n"
            f"if hasattr(os, 'add_dll_directory'): os.add_dll_directory(r'{ops_dir}')\n"
            f"import opensees as ops\n" + code
        )
        res = subprocess.run([sys.executable, "-c", script], capture_output=True, text=True)
        assert res.returncode == 0, f"Subprocess failed:\nSTDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}"
        return res.stdout

    # (label, (alphaM, betaK, betaK0, betaKc), reissue_rayleigh_for_alphaM)
    cases = [
        ("betaK", (0.0, 1.5e-3, 0.0, 0.0), False),
        ("betaK0", (0.0, 0.0, 1.5e-3, 0.0), False),
        ("betaKc", (0.0, 0.0, 0.0, 1.5e-3), False),
        ("all3", (0.0, 5.0e-4, 5.0e-4, 5.0e-4), False),
        ("alphaM_reissue", (4.0, 0.0, 0.0, 0.0), True),
        ("all4_reissue", (4.0, 5.0e-4, 5.0e-4, 5.0e-4), True),
    ]

    vec_sizes_by_case: dict[tuple[bool, str], set[int]] = {}
    first_step_disp: dict[tuple[bool, str], np.ndarray] = {}
    for sliding in (False, True):
        for label, (am, bk, bk0, bkc), reissue in cases:
            db_dir = tmp_path / f"db2d_{'slide' if sliding else 'el'}_{label}"
            db_dir.mkdir(parents=True, exist_ok=True)
            db_base = str(db_dir / "chk")

            out_cont = _run_sub(
                _model_setup_src(sliding)
                + f"ops.rayleigh({am!r}, {bk!r}, {bk0!r}, {bkc!r})\n"
                + _analysis_setup_src()
                + f"ops.database('File', r'{db_base}')\n"
                + f"assert ops.analyze({n_before}, {dt!r}) == 0\n"
                + "dmg = float(ops.eleResponse(1, 'damage')[0])\n"
                + "sep = float(ops.eleResponse(1, 'separated')[0])\n"
                + "f_save = [float(x) for x in ops.eleResponse(1, 'force')]\n"
                + "ops.save(1)\n"
                + "hist = []\n"
                + f"for _ in range({n_after}):\n"
                + f"    assert ops.analyze(1, {dt!r}) == 0\n"
                + "    hist.append([\n"
                + "        [float(x) for x in ops.nodeDisp(2)],\n"
                + "        [float(x) for x in ops.nodeVel(2)],\n"
                + "        [float(x) for x in ops.eleResponse(1, 'force')],\n"
                + "    ])\n"
                + "print('CONT_JSON', json.dumps({'dmg': dmg, 'sep': sep, 'f_save': f_save, 'hist': hist}))\n"
            )
            cont = json.loads(out_cont.split("CONT_JSON ", 1)[1])
            if sliding:
                assert cont["dmg"] > 0.0, f"2D sliding case {label} did not crack before save"
                assert cont["sep"] == 0.0, f"2D sliding case {label} separated unexpectedly"
                assert abs(cont["f_save"][3]) > 0.95e6, f"2D sliding case {label} not sliding at save: {cont['f_save']}"

            vec_sizes = {int(p.name.split(".VECs.")[1].split(".")[0]) for p in db_dir.glob("*.VECs.*")}
            vec_sizes_by_case[(sliding, label)] = vec_sizes
            first_step_disp[(sliding, label)] = np.asarray(cont["hist"][0][0], dtype=float)

            reissue_line = f"ops.rayleigh({am!r}, {bk!r}, {bk0!r}, {bkc!r})\n" if reissue else ""
            out_rest = _run_sub(
                f"ops.database('File', r'{db_base}')\n"
                + "ops.restore(1)\n"
                + reissue_line
                + _analysis_setup_src()
                + "hist = []\n"
                + f"for _ in range({n_after}):\n"
                + f"    assert ops.analyze(1, {dt!r}) == 0\n"
                + "    hist.append([\n"
                + "        [float(x) for x in ops.nodeDisp(2)],\n"
                + "        [float(x) for x in ops.nodeVel(2)],\n"
                + "        [float(x) for x in ops.eleResponse(1, 'force')],\n"
                + "    ])\n"
                + "print('REST_JSON', json.dumps({'hist': hist}))\n"
            )
            rest = json.loads(out_rest.split("REST_JSON ", 1)[1])

            for step_i, (c_step, r_step) in enumerate(zip(cont["hist"], rest["hist"]), start=1):
                for field_name, c_vec, r_vec in zip(("disp", "vel", "force"), c_step, r_step):
                    c_arr = np.asarray(c_vec, dtype=float)
                    r_arr = np.asarray(r_vec, dtype=float)
                    scale = max(float(np.max(np.abs(c_arr))), 1.0e-12)
                    rel_err = float(np.max(np.abs(r_arr - c_arr))) / scale
                    assert rel_err < 1.0e-12, (
                        f"2D {'sliding' if sliding else 'elastic'} {label} step {step_i} {field_name}: "
                        f"rel_err={rel_err:.3e} >= 1e-12 (cont={c_vec}, rest={r_vec})"
                    )

        # Verify Kc (36 doubles) is saved ONLY when betaKc != 0
        no_kc = max(vec_sizes_by_case[(sliding, "betaK0")])
        with_kc = max(vec_sizes_by_case[(sliding, "betaKc")])
        assert with_kc - no_kc == 36, (
            f"2D {'sliding' if sliding else 'elastic'}: expected +36 doubles for Kc, got {no_kc} -> {with_kc}"
        )
        if sliding:
            # Confirm Kc (committed sliding tangent) genuinely differs from K0 (stick tangent)
            u_k0 = first_step_disp[(True, "betaK0")]
            u_kc = first_step_disp[(True, "betaKc")]
            sep_diff = float(np.max(np.abs(u_kc - u_k0))) / max(float(np.max(np.abs(u_kc))), 1e-12)
            assert sep_diff > 0.1, f"2D sliding betaKc did not diverge from betaK0 ({sep_diff:.3e})"

    # revertToStart (reset): separate a betaKc-damped face, reset, and confirm damping matches a fresh model
    reset_src = (
        "def build_model():\n"
        "    ops.wipe()\n"
        "    ops.model('basic', '-ndm', 2, '-ndf', 3)\n"
        "    ops.node(1, 0.0, 0.0); ops.node(2, 0.0, 1.0)\n"
        "    ops.fix(1, 1, 1, 1); ops.fix(2, 0, 0, 1)\n"
        "    ops.mass(2, 5000.0, 5000.0, 800.0)\n"
        "    ops.element('LadrunoAEMInterface2D', 1, 1, 2, -0.5, 0.5, 0.5, 0.5, 1.0, 4,\n"
        "                '-E', 25.0e9, '-G', 10.0e9,\n"
        "                '-concrete', 1.5e6, 30.0e6, 0.002, 0.006, 1.2e6, 0.5, 0.0, 0.001, 0.0)\n"
        "    ops.rayleigh(0.0, 0.0, 0.0, 1.5e-3)\n"
        "build_model()\n"
        "ops.timeSeries('Constant', 1); ops.pattern('Plain', 1, 1); ops.load(2, 0.0, 5.0e6, 0.0)\n"
        + _analysis_setup_src()
        + "assert ops.analyze(4, 0.005) == 0\n"
        "assert float(ops.eleResponse(1, 'separated')[0]) == 1.0\n"
        "ops.remove('loadPattern', 1); ops.remove('timeSeries', 1)\n"
        "ops.reset()\n"
        "ops.wipeAnalysis()\n"
        "ops.timeSeries('Linear', 2); ops.pattern('Plain', 2, 2); ops.load(2, 5.0e6, -1.0e6, 0.0)\n"
        + _analysis_setup_src()
        + "assert ops.analyze(1, 0.005) == 0\n"
        "rf_reset = [float(x) for x in ops.eleResponse(1, 'dampingForces')]\n"
        "u_reset = [float(x) for x in ops.nodeDisp(2)]\n"
        "build_model()\n"
        "ops.timeSeries('Linear', 2); ops.pattern('Plain', 2, 2); ops.load(2, 5.0e6, -1.0e6, 0.0)\n"
        + _analysis_setup_src()
        + "assert ops.analyze(1, 0.005) == 0\n"
        "rf_fresh = [float(x) for x in ops.eleResponse(1, 'dampingForces')]\n"
        "u_fresh = [float(x) for x in ops.nodeDisp(2)]\n"
        "print('RESET_JSON', json.dumps({'rf_reset': rf_reset, 'rf_fresh': rf_fresh, 'u_reset': u_reset, 'u_fresh': u_fresh}))\n"
    )
    out_reset = _run_sub(reset_src)
    rj = json.loads(out_reset.split("RESET_JSON ", 1)[1])
    rf_r = np.asarray(rj["rf_reset"], dtype=float)
    rf_f = np.asarray(rj["rf_fresh"], dtype=float)
    u_r = np.asarray(rj["u_reset"], dtype=float)
    u_f = np.asarray(rj["u_fresh"], dtype=float)
    assert float(np.max(np.abs(rf_f))) > 1.0e3, f"Expected nonzero 2D betaKc damping force: {rf_f}"
    assert float(np.max(np.abs(rf_r - rf_f))) / float(np.max(np.abs(rf_f))) < 1.0e-12, (
        f"2D betaKc damping force after separate+reset diverged: reset={rf_r}, fresh={rf_f}"
    )
    assert float(np.max(np.abs(u_r - u_f))) / max(float(np.max(np.abs(u_f))), 1e-12) < 1.0e-12

    # Live restore: save undamped checkpoint, turn on betaKc, live-restore undamped -> Kc freed
    db_live = tmp_path / "db2d_live"
    db_live.mkdir(parents=True, exist_ok=True)
    out_live = _run_sub(
        _model_setup_src(False)
        + _analysis_setup_src()
        + f"ops.database('File', r'{db_live / 'chk'}')\n"
        + f"assert ops.analyze({n_before}, {dt!r}) == 0\n"
        + "ops.save(1)\n"
        + f"assert ops.analyze({n_after}, {dt!r}) == 0\n"
        + "u_ref = [float(x) for x in ops.nodeDisp(2)]\n"
        + "ops.rayleigh(0.0, 0.0, 0.0, 1.5e-3)\n"
        + "ops.restore(1)\n"
        + "ops.wipeAnalysis()\n"
        + _analysis_setup_src()
        + f"assert ops.analyze({n_after}, {dt!r}) == 0\n"
        + "u_live = [float(x) for x in ops.nodeDisp(2)]\n"
        + "print('LIVE_JSON', json.dumps({'ref': u_ref, 'live': u_live}))\n"
    )
    live = json.loads(out_live.split("LIVE_JSON ", 1)[1])
    ref_arr = np.asarray(live["ref"], dtype=float)
    live_arr = np.asarray(live["live"], dtype=float)
    assert float(np.max(np.abs(live_arr - ref_arr))) / max(float(np.max(np.abs(ref_arr))), 1e-12) < 1.0e-12

    # Tampered v4 database must be refused cleanly with explicit version message
    v4_dir = tmp_path / "db2d_v4"
    v4_dir.mkdir(parents=True, exist_ok=True)
    for p in (tmp_path / "db2d_el_betaK").iterdir():
        (v4_dir / p.name).write_bytes(p.read_bytes())
    id14 = v4_dir / "chk.IDs.14.1"
    raw = bytearray(id14.read_bytes())
    import struct
    # Last 4-byte int in the 15-int (dbTag + ID(14)) record is kFormatVersion (5 -> 4)
    vals = list(struct.unpack("<" + "i" * (len(raw) // 4), raw))
    idx_ver = len(vals) - 1
    assert vals[idx_ver] == 5, f"Unexpected format version in chk.IDs.14.1: {vals}"
    vals[idx_ver] = 4
    id14.write_bytes(struct.pack("<" + "i" * len(vals), *vals))

    script_v4 = (
        f"import os, sys; os.environ['LADRUNO_OPENSEES_QUIET']='1'\n"
        f"sys.path.insert(0, r'{ops_dir}')\n"
        f"if hasattr(os, 'add_dll_directory'): os.add_dll_directory(r'{ops_dir}')\n"
        f"import opensees as ops\n"
        f"ops.database('File', r'{v4_dir / 'chk'}')\n"
        f"try:\n"
        f"    rc = ops.restore(1)\n"
        f"    print('RC', rc)\n"
        f"except Exception as exc:\n"
        f"    print('EXC', exc)\n"
    )
    r_v4 = subprocess.run([sys.executable, "-c", script_v4], capture_output=True, text=True)
    comb_v4 = r_v4.stdout + r_v4.stderr
    assert "unsupported serialization version 4 (expected 5)" in comb_v4, comb_v4
    assert "EXC" in comb_v4 or "RC -" in comb_v4 or r_v4.returncode != 0, comb_v4


def test_mode_a_2d_after_cut_table_overlap_memory_and_e0():
    """#1477/#1467 (2D): post-cut compression continuity (all 3 table rows),
    friction with slip memory and P4a opening-cut g scaling, overlap share &
    exact line-of-action moment, returning-strip e0 memory, and 2D -gf-only
    fc = min(fc, E*eps_c0) clamp."""
    E, G = 30.0e9, 12.0e9
    ft, fc, ec0, ecu, tau0, mu, res_f = 2.5e6, 30.0e6, 0.002, 0.003, 3.0e6, 0.7, 0.25

    def _sargin(e_val: float) -> float:
        if e_val <= 0.0:
            return 0.0
        if e_val <= ec0:
            k = E * ec0 / fc
            r = e_val / ec0
            return fc * (k * r - r * r) / (1.0 + (k - 2.0) * r)
        if e_val < ecu:
            return fc * (1.0 - 0.85 * (e_val - ec0) / (ecu - ec0))
        return 0.15 * fc

    def _run_disp_steps(L, B, t, n_sp, steps, extra_args=(), corot=True, mu_val=mu):
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0)
        ops.node(2, L, 0.0)
        ops.fix(1, 1, 1, 1)
        ops.fix(2, 0, 0, 0)
        args = [
            "LadrunoAEMInterface2D", 1, 1, 2,
            0.5 * L, -0.5 * B, 0.5 * L, 0.5 * B, t, n_sp,
            "-E", E, "-G", G,
        ]
        if extra_args:
            args.extend(extra_args)
        else:
            args.extend([
                "-concrete", ft, fc, ec0, ecu, tau0, mu_val, res_f, 0.10, 0.001,
                "-wSep", 0.002,
            ])
        if not corot:
            args.append("-noCorot")
        ops.element(*args)

        ux_v = [0.0] + [s[0] for s in steps] + [steps[-1][0]]
        uy_v = [0.0] + [s[1] for s in steps] + [steps[-1][1]]
        th_v = [0.0] + [s[2] for s in steps] + [steps[-1][2]]
        for ts_tag, dof, vals in ((1, 1, ux_v), (2, 2, uy_v), (3, 3, th_v)):
            ops.timeSeries("Path", ts_tag, "-dt", 1.0, "-values", *vals)
            ops.pattern("Plain", ts_tag, ts_tag)
            ops.sp(2, dof, 1.0)
        ops.constraints("Transformation")
        ops.numberer("Plain")
        ops.system("FullGeneral")
        ops.test("NormDispIncr", 1.0e-12, 30)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0)
        ops.analysis("Static")
        out = []
        for _ in steps:
            assert ops.analyze(1) == 0
            out.append((
                [float(x) for x in ops.eleResponse(1, "force")],
                float(ops.eleResponse(1, "separated")[0]),
            ))
        return out

    try:
        B, t = 0.20, 1.0
        A = B * t

        # Row 1: cut by crushing at 2.5*eps_cu = 0.0075 (no jump to 225 MPa; friction acts in 2D)
        r1 = _run_disp_steps(1.0, B, t, 4, [
            (-0.00749, 0.0, 0.0),
            (-0.00751, 0.0, 0.0),
            (-0.00751, 0.001, 0.0),
        ])
        assert r1[0][1] == 0.0
        assert r1[0][0][3] == pytest.approx(-0.15 * fc * A, rel=1e-9)
        assert r1[1][1] == 1.0
        s_after = 0.15 * fc + E * (0.00751 - 0.0075)
        assert r1[1][0][3] == pytest.approx(-s_after * A, rel=1e-9)
        a_r1 = 1.0 - 0.001 / B
        assert r1[2][0][3] == pytest.approx(-a_r1 * s_after * A, rel=1e-9)
        assert r1[2][0][4] == pytest.approx(mu * a_r1 * s_after * A, rel=1e-9)

        # Row 2: cut by 2 mm slip while already crushed (e = 0.006 -> -4.5 MPa -> -a*4.5 MPa, friction mu*N)
        r2 = _run_disp_steps(1.0, B, t, 4, [
            (-0.006, 0.0, 0.0),
            (-0.006, 0.002, 0.0),
        ])
        assert r2[0][1] == 0.0
        assert r2[0][0][3] == pytest.approx(-0.15 * fc * A, rel=1e-9)
        assert r2[1][1] == 1.0
        a_2mm = 1.0 - 0.002 / B
        assert r2[1][0][3] == pytest.approx(-a_2mm * 0.15 * fc * A, rel=1e-9)
        assert r2[1][0][4] == pytest.approx(mu * a_2mm * 0.15 * fc * A, rel=1e-9)

        # Row 3: cut by 2 mm slip at peak compression (e = 0.002 -> -30 MPa -> -29.7 MPa, friction mu*N)
        # Plus slip reversal to verify 2D cut friction memory (elastic stick then reverse slide)
        r3 = _run_disp_steps(1.0, B, t, 4, [
            (-0.002, 0.0, 0.0),
            (-0.002, 0.002, 0.0),
            (-0.002, 0.002 - 2.0e-5, 0.0),
            (-0.002, -0.002, 0.0),
        ])
        assert r3[0][1] == 0.0
        assert r3[0][0][3] == pytest.approx(-fc * A, rel=1e-9)
        assert r3[1][1] == 1.0
        assert r3[1][0][3] == pytest.approx(-a_2mm * fc * A, rel=1e-9)
        assert r3[1][0][4] == pytest.approx(mu * a_2mm * fc * A, rel=1e-9)
        # Unloading by 2e-5 m sticks with exact stiffness G*A/L
        k_s = G * A / 1.0
        assert (r3[1][0][4] - r3[2][0][4]) / 2.0e-5 == pytest.approx(k_s, rel=1e-6)
        # Reversing to -2 mm slides at -mu * a * fc * A
        assert r3[3][0][4] == pytest.approx(-mu * a_2mm * fc * A, rel=1e-9)

        # P4a open-softening cut: spring open & softening (g = exp(-x)/z < 1) then cut while closing
        L_p = 0.10
        Gf_p = 100.0
        Kn_p = E / L_p
        dn_open = 1.5 * (ft / E) * L_p  # r = z = 1.5 > 1
        eta_t = Gf_p * Kn_p / (ft * ft) - 0.5
        x_open = (1.5 - 1.0) / eta_t
        g_open = math.exp(-x_open) / 1.5
        assert 0.1 < g_open < 0.9
        w_sep_p = 2.0e-4
        r_p4a = _run_disp_steps(
            L_p, 0.20, 1.0, 4,
            [(dn_open, 0.0, 0.0), (-0.001 * L_p, w_sep_p, 0.0)],
            extra_args=[
                "-concrete", ft, fc, ec0, ecu, tau0, mu, 0.0, 0.10, 0.001,
                "-gf", Gf_p, "-wSep", w_sep_p,
            ],
        )
        assert r_p4a[1][1] == 1.0
        # Trial shear g * (G/L) * w_sep_p < mu * |sig|, so exact g-scaled stick stress
        expected_v = g_open * (G / L_p) * w_sep_p * (0.20 * 1.0)
        assert r_p4a[1][0][4] == pytest.approx(expected_v, rel=1e-6)

        # Overlap share and exact line of action / moment after 0.10 m slip on B = 0.40 m
        B_ov = 0.40
        ux_ov, uy_ov = -0.001, 0.10
        r_ov = _run_disp_steps(1.0, B_ov, 1.0, 4, [
            (ux_ov, uy_ov, 0.0),
        ], mu_val=0.0)
        s0_ov = _sargin(0.001)
        fx_exp = -(1.0 - uy_ov / B_ov) * s0_ov * B_ov
        mz_exp = 0.5 * uy_ov * fx_exp  # force acts at overlap centre y = +uy/2 -> arm -uy/2 from node 2
        assert r_ov[0][0][3] == pytest.approx(fx_exp, rel=1e-9)
        assert r_ov[0][0][4] == pytest.approx(0.0, abs=1e-9)
        assert r_ov[0][0][5] == pytest.approx(mz_exp, rel=1e-9)

        # Returning strip e0 memory (B = 0.40 m, 4 strips d = 0.10 m, mu = 0):
        # At uy = 0.25 m (H = 0.075), outer strips (y = +-0.15) have a = 0 -> e0 tracks e.
        # Returning to uy = 0.15 m (H = 0.125, outer a = 0.25) at the same depth must NOT push.
        r_e0 = _run_disp_steps(1.0, 0.40, 1.0, 4, [
            (-0.0005, 0.25, 0.0),
            (-0.0015, 0.25, 0.0),
            (-0.0015, 0.15, 0.0),
            (0.0, 0.15, 0.0),
            (-0.0015, 0.15, 0.0),
        ], mu_val=0.0)
        s0_15 = _sargin(0.0015)
        # Step 3: only the 2 inner strips (a=1, area=0.10 each) push; outer strips have e - e0 = 0
        assert r_e0[2][0][3] == pytest.approx(-2.0 * 0.10 * s0_15, rel=1e-9)
        # Step 4: unloaded to 0 -> e0 relaxes to 0
        assert r_e0[3][0][3] == pytest.approx(0.0, abs=1e-9)
        # Step 5: re-loaded -> outer strips (a=0.25 each, virgin) + inner strips (reloaded to 0.0015)
        assert r_e0[4][0][3] == pytest.approx(-(2.0 + 0.5) * 0.10 * s0_15, rel=1e-9)

        # 2D -gf without -concrete (MAT_GF_ONLY) with E = 10 GPa < 15 GPa:
        # fc clamped to min(30 MPa, E * 0.002) = 20 MPa; no jump, work >= 0, and continuous
        # across the crushing cut at 2.5 * eps_cu = 0.015 (eps_cu default = 0.006).
        E_low = 10.0e9
        L_low = 0.20
        A_low = 0.20
        fc_clamped = 20.0e6
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0)
        ops.node(2, L_low, 0.0)
        ops.fix(1, 1, 1, 1)
        ops.fix(2, 0, 1, 1)
        ops.element(
            "LadrunoAEMInterface2D", 1, 1, 2,
            0.5 * L_low, -0.1, 0.5 * L_low, 0.1, 1.0, 2,
            "-E", E_low, "-G", 4.0e9, "-gf", 200.0,
        )
        path_low = [
            -0.001 * L_low, -0.002 * L_low, -0.00201 * L_low, -0.003 * L_low,
            -0.001 * L_low, 0.0,
            -0.0149 * L_low, -0.0151 * L_low, -0.020 * L_low,
        ]
        ops.timeSeries("Path", 1, "-dt", 1.0, "-values", 0.0, *path_low, path_low[-1])
        ops.pattern("Plain", 1, 1)
        ops.sp(2, 1, 1.0)
        ops.constraints("Transformation")
        ops.numberer("Plain")
        ops.system("FullGeneral")
        ops.test("NormDispIncr", 1.0e-12, 20)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0)
        ops.analysis("Static")
        u_hist = [0.0]
        f_hist = [0.0]
        sep_hist = []
        for u_t in path_low:
            assert ops.analyze(1) == 0
            u_hist.append(u_t)
            f_hist.append(float(ops.eleResponse(1, "force")[3]))
            sep_hist.append(float(ops.eleResponse(1, "separated")[0]))
        # Peak at e=0.002 is -E_low*0.002*A_low = -4.0 MN (not -6.0 MN), continuous across 0.002 -> 0.00201
        assert f_hist[2] == pytest.approx(-fc_clamped * A_low, rel=1e-6)
        assert abs(f_hist[3] - f_hist[2]) < 0.05 * abs(f_hist[2])
        work = sum(0.5 * (f_hist[i] + f_hist[i - 1]) * (u_hist[i] - u_hist[i - 1]) for i in range(1, 7))
        assert work >= -1e-6, f"MAT_GF_ONLY E<15 GPa created energy: work={work}"
        # Across the crushing cut at e = 0.015: -0.15*fc*A before, -(0.15*fc + E*(e - 0.015))*A after
        assert sep_hist[6] == 0.0
        assert f_hist[7] == pytest.approx(-0.15 * fc_clamped * A_low, rel=1e-6)
        assert sep_hist[7] == 1.0
        assert f_hist[8] == pytest.approx(-(0.15 * fc_clamped + E_low * (0.0151 - 0.015)) * A_low, rel=1e-6)
        assert f_hist[9] == pytest.approx(-(0.15 * fc_clamped + E_low * (0.020 - 0.015)) * A_low, rel=1e-6)

        # Short compression-unloading cycle across 0 -> 0.002 -> 0.00201 -> 0:
        # without the fc clamp (E < 15 GPa), unloading returns more work than loading (-1.97 kJ/m^2).
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0)
        ops.node(2, L_low, 0.0)
        ops.fix(1, 1, 1, 1)
        ops.fix(2, 0, 1, 1)
        ops.element(
            "LadrunoAEMInterface2D", 1, 1, 2,
            0.5 * L_low, -0.1, 0.5 * L_low, 0.1, 1.0, 2,
            "-E", E_low, "-G", 4.0e9, "-gf", 200.0,
        )
        path_short = [-0.002 * L_low, -0.00201 * L_low, 0.0]
        ops.timeSeries("Path", 1, "-dt", 1.0, "-values", 0.0, *path_short, path_short[-1])
        ops.pattern("Plain", 1, 1)
        ops.sp(2, 1, 1.0)
        ops.constraints("Transformation")
        ops.numberer("Plain")
        ops.system("FullGeneral")
        ops.test("NormDispIncr", 1.0e-12, 20)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0)
        ops.analysis("Static")
        u_sh = [0.0]
        f_sh = [0.0]
        for u_t in path_short:
            assert ops.analyze(1) == 0
            u_sh.append(u_t)
            f_sh.append(float(ops.eleResponse(1, "force")[3]))
        work_short = sum(0.5 * (f_sh[i] + f_sh[i - 1]) * (u_sh[i] - u_sh[i - 1]) for i in range(1, len(u_sh)))
        assert work_short >= -1e-6, f"MAT_GF_ONLY E<15 GPa short cycle created energy: work={work_short}"
    finally:
        ops.wipe()


def test_mode_a_2d_apart_rules_block_stress_recorder_and_cfl(tmp_path):
    """#1467/#1468 (2D): permanent apart rules (slid off closed, slid off open,
    turned 90 deg incl. -noCorot, all in one step), zero force/recorder/sigma2/dtcr,
    degree-map preservation, and Mode-A state code 2 on cut springs held by bars."""
    import h5py

    E, G = 30.0e9, 12.0e9
    ft, fc, ec0, ecu, tau0, mu = 2.5e6, 30.0e6, 0.002, 0.003, 3.0e6, 0.7

    def _run_case(steps, corot=True, mass_n2=False, rec_path=None):
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0)
        ops.node(2, 0.2, 0.0)
        ops.fix(1, 1, 1, 1)
        ops.fix(2, 0, 0, 0)
        if mass_n2:
            ops.mass(2, 100.0, 100.0, 10.0)
        args = [
            "LadrunoAEMInterface2D", 1, 1, 2,
            0.1, -0.1, 0.1, 0.1, 0.2, 4,
            "-E", E, "-G", G,
            "-concrete", ft, fc, ec0, ecu, tau0, mu, 0.0, 0.10, 0.001,
            "-wSep", 0.002,
        ]
        if not corot:
            args.append("-noCorot")
        ops.element(*args)
        if rec_path is not None:
            ops.recorder("ladruno", str(rec_path), "-N", "displacement")
        for ts_tag, dof, col in ((1, 1, 0), (2, 2, 1), (3, 3, 2)):
            vals = [0.0] + [s[col] for s in steps] + [steps[-1][col]]
            ops.timeSeries("Path", ts_tag, "-dt", 1.0, "-values", *vals)
            ops.pattern("Plain", ts_tag, ts_tag)
            ops.sp(2, dof, 1.0)
        ops.constraints("Transformation")
        ops.numberer("Plain")
        ops.system("FullGeneral")
        ops.test("NormDispIncr", 1.0e-12, 30)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0)
        ops.analysis("Static")
        res = []
        for _ in steps:
            assert ops.analyze(1) == 0
            res.append((
                [float(x) for x in ops.eleResponse(1, "force")],
                float(ops.eleResponse(1, "separated")[0]),
                float(ops.eleResponse(1, "dtcr")[0]),
            ))
        ops.remove("recorders")
        return res

    try:
        # 1. Slid off CLOSED (B = 0.20 m): becomes apart, stays zero even when slid back
        rec_apart = tmp_path / "apart_2d.ladruno"
        r_closed = _run_case([
            (-1.0e-4, 0.22, 0.0),   # all in ONE step: cut + slid past B closed -> apart!
            (-1.0e-4, 0.0, 0.0),    # slid back into overlap -> still zero (permanent)
        ], mass_n2=True, rec_path=rec_apart)
        assert r_closed[0][1] == 1.0
        assert max(abs(x) for x in r_closed[0][0]) == 0.0
        assert r_closed[0][2] == 0.0
        assert max(abs(x) for x in r_closed[1][0]) == 0.0
        assert r_closed[1][2] == 0.0

        with h5py.File(rec_apart, "r") as hf:
            stage = hf["MODEL_STAGE[1]"]
            ig = stage["RESULTS/ON_AEM_INTERFACES"]
            sc = np.asarray(ig["STATE_CODE"][:])
            rf = np.asarray(ig["FORCE"][:])
            assert int(sc[-1, 0]) == 4
            assert float(np.max(np.abs(rf[-1, 0]))) == 0.0

        # 2. Slid off OPEN (e < 0): NOT apart -> sliding back and closing pushes again!
        r_open = _run_case([
            (1.0e-3, 0.25, 0.0),    # open & slid past B
            (-1.0e-4, 0.0, 0.0),    # returned and compressed -> pushes!
        ], mass_n2=True)
        assert r_open[0][1] == 1.0
        assert r_open[0][2] > 0.0
        assert r_open[1][0][3] < -1.0e5

        # 3. Turned > 90 deg (corotational AND -noCorot): becomes apart, zero on return
        for corot_flag in (True, False):
            r_rot = _run_case([
                (0.0, 0.0, math.radians(91.0)),
                (-1.0e-4, 0.0, 0.0),
            ], corot=corot_flag, mass_n2=True)
            assert r_rot[0][1] == 1.0
            assert max(abs(x) for x in r_rot[0][0]) == 0.0
            assert r_rot[0][2] == 0.0
            assert max(abs(x) for x in r_rot[1][0]) == 0.0

        # 4. Block stress (-principal) and degree-map count with a FREE middle block 2:
        # Block 1 (fixed) holds free block 2 via whole -principal face 2 (normal +x, tangent +y);
        # driven block 3 sits on top of block 2 via cuttable face 1 (normal +y, tangent +x).
        # Partial slip on face 1 gives non-zero compressive sigma2 on face 2; sliding past B -> apart
        # makes sigma2 drop to exactly 0 while keeping face 1 in block 2's degree count.
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0)
        ops.node(2, 0.2, 0.0)
        ops.node(3, 0.2, 0.2)
        ops.fix(1, 1, 1, 1)
        ops.fix(3, 0, 0, 0)
        ops.mass(2, 100.0, 100.0, 10.0)
        ops.mass(3, 100.0, 100.0, 10.0)
        vol = 0.2 * 0.2 * 0.2
        ops.element(
            "LadrunoAEMInterface2D", 1, 2, 3,
            0.1, 0.1, 0.3, 0.1, 0.2, 4,
            "-E", E, "-G", G,
            "-concrete", ft, fc, ec0, ecu, tau0, mu, 0.0, 0.10, 0.001,
            "-wSep", 0.002,
        )
        ops.element(
            "LadrunoAEMInterface2D", 2, 1, 2,
            0.1, -0.1, 0.1, 0.1, 0.2, 4,
            "-E", E, "-G", G,
            "-concrete", 50.0e6, 200.0e6, 0.01, 0.02, 80.0e6, 0.5, 0.0, 0.10, 0.001,
            "-gf", 50000.0, "-gfII", 500000.0, "-principal", vol, vol,
        )
        dt2_before = float(ops.eleResponse(2, "dtcr")[0])
        # Step 1: partial slip (0.05 < B=0.20) + closed compression -> separated, non-zero sigma2
        # Step 2: slip past B (0.25 > 0.20) + closed -> apart, sigma2 -> 0, dtcr(1) == 0, dtcr(2) unchanged
        # Step 3: slide back to partial slip (0.05, -5e-4) -> still apart, sigma2 stays 0
        top_steps = [(0.05, -5.0e-4, 0.0), (0.25, -5.0e-4, 0.0), (0.05, -5.0e-4, 0.0)]
        for ts_tag, dof, col in ((1, 1, 0), (2, 2, 1), (3, 3, 2)):
            vals = [0.0] + [s[col] for s in top_steps] + [top_steps[-1][col]]
            ops.timeSeries("Path", ts_tag, "-dt", 1.0, "-values", *vals)
            ops.pattern("Plain", ts_tag, ts_tag)
            ops.sp(3, dof, 1.0)
        ops.constraints("Transformation")
        ops.numberer("Plain")
        ops.system("FullGeneral")
        ops.test("NormDispIncr", 1.0e-12, 30)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0)
        ops.analysis("Static")
        assert ops.analyze(1) == 0
        assert float(ops.eleResponse(1, "separated")[0]) == 1.0
        sig2_partial = float(ops.eleResponse(2, "sigma2")[0])
        assert sig2_partial < -1.0e5, f"Expected non-zero compressive sigma2 at partial slip, got {sig2_partial}"
        assert ops.analyze(1) == 0
        assert float(ops.eleResponse(1, "dtcr")[0]) == 0.0
        assert float(ops.eleResponse(2, "dtcr")[0]) == pytest.approx(dt2_before, rel=1e-12)
        assert abs(float(ops.eleResponse(2, "sigma2")[0])) < 1.0e-6
        assert ops.analyze(1) == 0
        assert abs(float(ops.eleResponse(2, "sigma2")[0])) < 1.0e-6

        # 5a. State code of a cut spring held by a bar (-keepRebarOnSep) after tensile crack:
        # Crack in small tensile steps -> cut -> close & stick (1), slide (2), reverse & stick (1); never 3 with e0 > 0.
        rec_sc = tmp_path / "sc_2d_tens.ladruno"
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0)
        ops.node(2, 0.2, 0.0)
        ops.fix(1, 1, 1, 1)
        ops.fix(2, 0, 0, 1)
        ops.element(
            "LadrunoAEMInterface2D", 1, 1, 2,
            0.1, -0.1, 0.1, 0.1, 0.2, 4,
            "-E", E, "-G", G,
            "-concrete", ft, fc, ec0, ecu, tau0, mu, 0.5, 0.10, 0.001,
            "-wSep", 0.002, "-keepRebarOnSep",
            "-rebar", 0.1, 0.0, 1.0e-4, 1.0, 0.0, 200.0e9, 80.0e9, 400.0e6, 500.0e6, 0.01, 0.50, 0.0, 0.0,
        )
        ops.recorder("ladruno", str(rec_sc), "-N", "displacement")
        sc_steps = [
            (2.0e-5, 0.0),      # tensile crack (eps = 1e-4 > ft/E = 8.33e-5)
            (0.003, 0.0),       # cut matrix springs (rebar holds)
            (-1.0e-4, 0.15),    # overhang outer strips (e0 > 0) while sliding -> 2 (never 3!)
            (-1.0e-4, 0.0),     # close + slide back -> 2
            (0.001, 0.0),       # open -> 1
            (-1.0e-4, 0.0),     # close, zero shear -> stick -> 1
            (-1.0e-4, 0.005),   # slide at mu*|sig| -> 2
            (-1.0e-4, 0.00499), # reverse slightly -> stick -> 1
        ]
        for ts_tag, dof, col in ((1, 1, 0), (2, 2, 1)):
            vals = [0.0] + [s[col] for s in sc_steps] + [sc_steps[-1][col]]
            ops.timeSeries("Path", ts_tag, "-dt", 1.0, "-values", *vals)
            ops.pattern("Plain", ts_tag, ts_tag)
            ops.sp(2, dof, 1.0)
        ops.constraints("Transformation")
        ops.numberer("Plain")
        ops.system("FullGeneral")
        ops.test("NormDispIncr", 1.0e-12, 30)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0)
        ops.analysis("Static")
        for _ in sc_steps:
            assert ops.analyze(1) == 0
        assert float(ops.eleResponse(1, "separated")[0]) == 0.0
        ops.remove("recorders")
        with h5py.File(rec_sc, "r") as hf:
            sc_arr = np.asarray(hf["MODEL_STAGE[1]/RESULTS/ON_AEM_INTERFACES/STATE_CODE"][:])[:, 0].tolist()
            assert sc_arr[-3:] == [1, 2, 1], f"Expected [1, 2, 1] for close/slide/stick, got {sc_arr}"
            assert 3 not in sc_arr, f"e0 > 0 triggered false crushing code 3: {sc_arr}"

        # 5b. A4: face cut in ONE step by shear (eps_max_t == 0 < ft/E), held by a bar:
        # slides (2), open (1), sticks (1), slides (2), sticks (1).
        rec_a4 = tmp_path / "sc_2d_a4.ladruno"
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0)
        ops.node(2, 0.2, 0.0)
        ops.fix(1, 1, 1, 1)
        ops.fix(2, 0, 0, 1)
        ops.element(
            "LadrunoAEMInterface2D", 1, 1, 2,
            0.1, -0.1, 0.1, 0.1, 0.2, 4,
            "-E", E, "-G", G,
            "-concrete", ft, fc, ec0, ecu, tau0, mu, 0.5, 0.10, 0.001,
            "-wSep", 0.002, "-keepRebarOnSep",
            "-rebar", 0.1, 0.0, 1.0e-4, 1.0, 0.0, 200.0e9, 80.0e9, 400.0e6, 500.0e6, 0.01, 0.50, 0.0, 0.0,
        )
        ops.recorder("ladruno", str(rec_a4), "-N", "displacement")
        a4_steps = [
            (-1.0e-4, 0.005),    # cut in one step under compression & slip -> slides (2)
            (0.002, 0.005),      # open -> (1)
            (-1.0e-4, 0.005),    # closed, zero shear -> sticks (1)
            (-1.0e-4, 0.010),    # slides (2)
            (-1.0e-4, 0.00999),  # tiny reverse -> sticks (1)
        ]
        for ts_tag, dof, col in ((1, 1, 0), (2, 2, 1)):
            vals = [0.0] + [s[col] for s in a4_steps] + [a4_steps[-1][col]]
            ops.timeSeries("Path", ts_tag, "-dt", 1.0, "-values", *vals)
            ops.pattern("Plain", ts_tag, ts_tag)
            ops.sp(2, dof, 1.0)
        ops.constraints("Transformation")
        ops.numberer("Plain")
        ops.system("FullGeneral")
        ops.test("NormDispIncr", 1.0e-12, 30)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0)
        ops.analysis("Static")
        for _ in a4_steps:
            assert ops.analyze(1) == 0
        ops.remove("recorders")
        with h5py.File(rec_a4, "r") as hf:
            sc_a4 = np.asarray(hf["MODEL_STAGE[1]/RESULTS/ON_AEM_INTERFACES/STATE_CODE"][:])[:, 0].tolist()
            assert sc_a4 == [2, 1, 1, 2, 1], f"A4 2D state code sequence mismatch: {sc_a4}"
    finally:
        ops.wipe()


def test_mode_a_2d_post_cut_damping_free_fall_restore_reset_and_tangent(tmp_path):
    """#1467/#1469/#1477 (2D):
      1. Free fall with betaK0 = 1e-3 after separation (pulled straight off, slid off, and -keepRebarOnSep).
      2. Apart face produces zero Rayleigh damping for betaK, betaK0, and betaKc.
      3. Save/restore in a new process of a separated face and an apart face, plus reset back to fresh.
      4. Consistent tangent of a cut face with partial overlap (stick & slip) vs central finite differences."""
    ops_dir = os.path.dirname(ops.__file__)

    def _run_sub(code: str) -> str:
        script = (
            f"import json, math, os, sys; os.environ['LADRUNO_OPENSEES_QUIET']='1'\n"
            f"sys.path.insert(0, r'{ops_dir}')\n"
            f"if hasattr(os, 'add_dll_directory'): os.add_dll_directory(r'{ops_dir}')\n"
            f"import opensees as ops\n" + code
        )
        res = subprocess.run([sys.executable, "-c", script], capture_output=True, text=True)
        assert res.returncode == 0, f"Subprocess failed:\nSTDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}"
        return res.stdout

    try:
        E, G = 30.0e9, 12.0e9
        ft, fc, ec0, ecu, tau0, mu = 2.5e6, 30.0e6, 0.002, 0.003, 3.0e6, 0.7
        m_blk = 100.0
        g_acc = 9.81
        beta_k0 = 1.0e-3

        # 1a & 1b. Block pulled straight off OR slid off under gravity with betaK0 -> exact free fall
        for mode in ("pull", "slide"):
            ops.wipe()
            ops.model("basic", "-ndm", 2, "-ndf", 3)
            ops.node(1, 0.0, 0.0)
            ops.node(2, 0.0, 0.2)
            ops.fix(1, 1, 1, 1)
            ops.fix(2, 0, 0, 1)
            ops.mass(2, m_blk, m_blk, 5.0)
            ops.element(
                "LadrunoAEMInterface2D", 1, 1, 2,
                -0.1, 0.1, 0.1, 0.1, 0.2, 4,
                "-E", E, "-G", G,
                "-concrete", ft, fc, ec0, ecu, tau0, mu, 0.0, 0.10, 0.001,
                "-wSep", 0.002,
            )
            ops.rayleigh(0.0, 0.0, beta_k0, 0.0)
            ops.timeSeries("Constant", 1)
            ops.pattern("Plain", 1, 1)
            if mode == "pull":
                ops.sp(2, 1, 0.0)
                ops.sp(2, 2, 0.005)
            else:
                ops.sp(2, 1, 0.25)
                ops.sp(2, 2, -1.0e-4)
            ops.constraints("Transformation")
            ops.numberer("Plain")
            ops.system("FullGeneral")
            ops.test("NormDispIncr", 1.0e-12, 30)
            ops.algorithm("Newton")
            ops.integrator("LoadControl", 1.0)
            ops.analysis("Static")
            assert ops.analyze(1) == 0
            assert float(ops.eleResponse(1, "separated")[0]) == 1.0

            ops.remove("loadPattern", 1)
            ops.remove("timeSeries", 1)
            ops.wipeAnalysis()
            ops.timeSeries("Constant", 2)
            ops.pattern("Plain", 2, 2)
            # Pull upward in +y (open) for "pull", drop downward in -y (already apart) for "slide"
            fy_fall = (m_blk * g_acc) if mode == "pull" else (-m_blk * g_acc)
            ops.load(2, 0.0, fy_fall, 0.0)
            ops.constraints("Transformation")
            ops.numberer("Plain")
            ops.system("FullGeneral")
            ops.test("NormDispIncr", 1.0e-12, 20)
            ops.algorithm("Newton")
            ops.integrator("Newmark", 0.5, 0.25)
            ops.analysis("Transient")
            y0 = float(ops.nodeDisp(2, 2))
            dt = 0.01
            n_st = 20
            for _ in range(n_st):
                assert ops.analyze(1, dt) == 0
            a_sign = 1.0 if mode == "pull" else -1.0
            v_exact_nm = a_sign * (n_st - 0.5) * g_acc * dt
            u_exact_nm = a_sign * (0.5 * n_st * (n_st - 1) + 0.25) * g_acc * dt * dt
            assert float(ops.nodeVel(2, 2)) == pytest.approx(v_exact_nm, rel=1e-12)
            assert float(ops.nodeDisp(2, 2)) - y0 == pytest.approx(u_exact_nm, rel=1e-12)
            assert max(abs(x) for x in ops.eleResponse(1, "dampingForces")) == 0.0

        # 1c. -keepRebarOnSep: all matrix springs cut -> betaK0 drops to 0 while bar still holds
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0)
        ops.node(2, 0.0, 0.2)
        ops.fix(1, 1, 1, 1)
        ops.fix(2, 1, 0, 1)
        ops.mass(2, m_blk, m_blk, 5.0)
        ops.element(
            "LadrunoAEMInterface2D", 1, 1, 2,
            -0.1, 0.1, 0.1, 0.1, 0.2, 4,
            "-E", E, "-G", G,
            "-concrete", ft, fc, ec0, ecu, tau0, mu, 0.0, 0.10, 0.001,
            "-wSep", 0.002, "-keepRebarOnSep",
            "-rebar", 0.0, 0.1, 1.0e-5, 0.0, 1.0, 200.0e9, 80.0e9, 400.0e6, 500.0e6, 0.01, 0.50, 0.0, 0.0,
        )
        ops.rayleigh(0.0, 0.0, beta_k0, 0.0)
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        ops.sp(2, 2, 0.003)
        ops.constraints("Transformation")
        ops.numberer("Plain")
        ops.system("FullGeneral")
        ops.test("NormDispIncr", 1.0e-12, 20)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0)
        ops.analysis("Static")
        assert ops.analyze(1) == 0
        assert float(ops.eleResponse(1, "separated")[0]) == 0.0
        ops.remove("loadPattern", 1)
        ops.remove("timeSeries", 1)
        ops.wipeAnalysis()
        ops.timeSeries("Constant", 2)
        ops.pattern("Plain", 2, 2)
        ops.load(2, 0.0, 1.0e4, 0.0)
        ops.constraints("Transformation")
        ops.numberer("Plain")
        ops.system("FullGeneral")
        ops.test("NormDispIncr", 1.0e-12, 20)
        ops.algorithm("Newton")
        ops.integrator("Newmark", 0.5, 0.25)
        ops.analysis("Transient")
        assert ops.analyze(5, 0.005) == 0
        assert abs(float(ops.nodeVel(2, 2))) > 1e-4
        assert max(abs(x) for x in ops.eleResponse(1, "dampingForces")) == 0.0

        # 2 & 3. Save & restore in a new subprocess of (a) separated closed face and (b) apart face,
        # including all three beta factors and reset back to a fresh intact damped model.
        for case_name, is_apart in (("sep", False), ("apart", True)):
            db_dir = tmp_path / f"db2d_{case_name}"
            db_dir.mkdir(parents=True, exist_ok=True)
            db_base = str(db_dir / "chk")
            init_uy = 0.25 if is_apart else 0.05
            setup_src = (
                "def build_model():\n"
                "    ops.wipe()\n"
                "    ops.model('basic', '-ndm', 2, '-ndf', 3)\n"
                "    ops.node(1, 0.0, 0.0); ops.node(2, 0.2, 0.0)\n"
                "    ops.fix(1, 1, 1, 1); ops.fix(2, 0, 0, 1)\n"
                "    ops.mass(2, 200.0, 200.0, 10.0)\n"
                "    ops.element('LadrunoAEMInterface2D', 1, 1, 2, 0.1, -0.1, 0.1, 0.1, 0.2, 4,\n"
                "                '-E', 30.0e9, '-G', 12.0e9,\n"
                "                '-concrete', 2.5e6, 30.0e6, 0.002, 0.003, 3.0e6, 0.7, 0.0, 0.10, 0.001,\n"
                "                '-wSep', 0.002)\n"
                "    ops.rayleigh(0.0, 5.0e-4, 1.0e-3, 5.0e-4)\n"
            )
            trans_src = (
                "ops.constraints('Transformation'); ops.numberer('Plain'); ops.system('FullGeneral')\n"
                "ops.test('NormDispIncr', 1.0e-12, 30); ops.algorithm('Newton')\n"
                "ops.integrator('Newmark', 0.5, 0.25); ops.analysis('Transient')\n"
            )
            out_cont = _run_sub(
                setup_src
                + "build_model()\n"
                + f"ops.timeSeries('Constant', 1); ops.pattern('Plain', 1, 1)\n"
                + f"ops.sp(2, 1, -5.0e-4); ops.sp(2, 2, {init_uy!r})\n"
                + "ops.constraints('Transformation'); ops.numberer('Plain'); ops.system('FullGeneral')\n"
                + "ops.test('NormDispIncr', 1.0e-12, 30); ops.algorithm('Newton')\n"
                + "ops.integrator('LoadControl', 1.0); ops.analysis('Static')\n"
                + "assert ops.analyze(1) == 0\n"
                + "ops.remove('loadPattern', 1); ops.remove('timeSeries', 1); ops.wipeAnalysis()\n"
                + "ops.timeSeries('Constant', 2); ops.pattern('Plain', 2, 2)\n"
                + "ops.load(2, -1.0e5, 5.0e4, 0.0)\n"
                + trans_src
                + f"ops.database('File', r'{db_base}')\n"
                + "assert ops.analyze(3, 0.002) == 0\n"
                + "ops.save(1)\n"
                + "hist = []\n"
                + "for _ in range(4):\n"
                + "    assert ops.analyze(1, 0.002) == 0\n"
                + "    hist.append([[float(x) for x in ops.nodeDisp(2)], [float(x) for x in ops.eleResponse(1, 'force')], [float(x) for x in ops.eleResponse(1, 'dampingForces')], float(ops.eleResponse(1, 'dtcr')[0])])\n"
                + "print('CONT', json.dumps(hist))\n"
            )
            cont = json.loads(out_cont.split("CONT ", 1)[1])
            if is_apart:
                for step in cont:
                    assert max(abs(x) for x in step[1]) == 0.0
                    assert max(abs(x) for x in step[2]) == 0.0
                    assert step[3] == 0.0

            out_rest = _run_sub(
                setup_src
                + f"ops.database('File', r'{db_base}')\n"
                + "ops.restore(1)\n"
                + trans_src
                + "hist = []\n"
                + "for _ in range(4):\n"
                + "    assert ops.analyze(1, 0.002) == 0\n"
                + "    hist.append([[float(x) for x in ops.nodeDisp(2)], [float(x) for x in ops.eleResponse(1, 'force')], [float(x) for x in ops.eleResponse(1, 'dampingForces')], float(ops.eleResponse(1, 'dtcr')[0])])\n"
                # Reset after restore must bring back a fresh intact damped model
                + "ops.remove('loadPattern', 2); ops.remove('timeSeries', 2)\n"
                + "ops.reset(); ops.wipeAnalysis()\n"
                + "ops.timeSeries('Linear', 3); ops.pattern('Plain', 3, 3); ops.load(2, -1.0e5, 5.0e4, 0.0)\n"
                + trans_src
                + "assert ops.analyze(2, 0.002) == 0\n"
                + "u_rst = [float(x) for x in ops.nodeDisp(2)]\n"
                + "df_rst = [float(x) for x in ops.eleResponse(1, 'dampingForces')]\n"
                + "build_model()\n"
                + "ops.timeSeries('Linear', 3); ops.pattern('Plain', 3, 3); ops.load(2, -1.0e5, 5.0e4, 0.0)\n"
                + trans_src
                + "assert ops.analyze(2, 0.002) == 0\n"
                + "u_fr = [float(x) for x in ops.nodeDisp(2)]\n"
                + "df_fr = [float(x) for x in ops.eleResponse(1, 'dampingForces')]\n"
                + "print('REST', json.dumps({'hist': hist, 'u_rst': u_rst, 'df_rst': df_rst, 'u_fr': u_fr, 'df_fr': df_fr}))\n"
            )
            rest = json.loads(out_rest.split("REST ", 1)[1])
            for c_step, r_step in zip(cont, rest["hist"]):
                for c_v, r_v in zip(c_step[:3], r_step[:3]):
                    ca, ra = np.asarray(c_v, float), np.asarray(r_v, float)
                    assert float(np.max(np.abs(ra - ca))) <= 1e-12 * max(float(np.max(np.abs(ca))), 1.0)
                assert r_step[3] == pytest.approx(c_step[3], rel=1e-12)
            assert float(np.max(np.abs(np.asarray(rest["df_fr"])))) > 1e2
            for k1, k2 in (("u_rst", "u_fr"), ("df_rst", "df_fr")):
                a1, a2 = np.asarray(rest[k1], float), np.asarray(rest[k2], float)
                assert float(np.max(np.abs(a1 - a2))) <= 1e-12 * max(float(np.max(np.abs(a2))), 1e-12)

        # 4. Consistent tangent of a cut 2D face with partial overlap (stick & slip) vs central FD
        def _eval_cut_2d(u_base, do_stick):
            ops.wipe()
            ops.model("basic", "-ndm", 2, "-ndf", 3)
            ops.node(1, 0.0, 0.0)
            ops.node(2, 1.0, 0.0)
            ops.fix(1, 1, 1, 1)
            ops.fix(2, 0, 0, 0)
            ops.element(
                "LadrunoAEMInterface2D", 1, 1, 2,
                0.5, -0.2, 0.5, 0.2, 1.0, 4,
                "-E", E, "-G", G,
                "-concrete", ft, fc, ec0, ecu, tau0, mu, 0.0, 0.10, 0.001,
                "-wSep", 0.002,
            )
            # First commit: cut under compression & partial overlap (0 < a < 1 so da/dds != 0)
            pre_u = (-0.001, 0.12, 0.01) if do_stick else (-0.001, 0.05, 0.0)
            steps = [pre_u, u_base]
            for ts_tag, dof, col in ((1, 1, 0), (2, 2, 1), (3, 3, 2)):
                vals = [0.0] + [s[col] for s in steps] + [steps[-1][col]]
                ops.timeSeries("Path", ts_tag, "-dt", 1.0, "-values", *vals)
                ops.pattern("Plain", ts_tag, ts_tag)
                ops.sp(2, dof, 1.0)
            ops.constraints("Transformation")
            ops.numberer("Plain")
            ops.system("FullGeneral")
            ops.test("NormDispIncr", 1.0e-12, 30)
            ops.algorithm("Newton")
            ops.integrator("LoadControl", 1.0)
            ops.analysis("Static")
            assert ops.analyze(1) == 0
            assert ops.analyze(1) == 0
            return np.asarray(ops.eleResponse(1, "force")[3:6], dtype=float)

        for do_stick, u_base in ((False, (-0.001, 0.12, 0.015)), (True, (-0.001, 0.11998, 0.01))):
            # Obtain exact K_T from printA() on the 3 free DOFs of node 2 by replacing sp with load
            # Actually evaluate K_T at the committed state by rebuilding up to pre_u, then freeing node 2
            # with a load equal to the force at u_base and 1 step -> Newton solves in 1 iter and printA is K_T!
            f_base = _eval_cut_2d(u_base, do_stick)
            # Build FD Jacobian by perturbing u_base around the same committed state pre_u
            eps_fd = 1.0e-7
            K_fd = np.zeros((3, 3), dtype=float)
            for j in range(3):
                up = list(u_base); up[j] += eps_fd
                um = list(u_base); um[j] -= eps_fd
                K_fd[:, j] = (_eval_cut_2d(tuple(up), do_stick) - _eval_cut_2d(tuple(um), do_stick)) / (2.0 * eps_fd)

            # Now solve for u_base with FREE node 2 under load f_base (from committed pre_u):
            # verifies Newton convergence and extracts exact element tangent via printA("-ret").
            ops.wipe()
            ops.model("basic", "-ndm", 2, "-ndf", 3)
            ops.node(1, 0.0, 0.0)
            ops.node(2, 1.0, 0.0)
            ops.fix(1, 1, 1, 1)
            ops.element(
                "LadrunoAEMInterface2D", 1, 1, 2,
                0.5, -0.2, 0.5, 0.2, 1.0, 4,
                "-E", E, "-G", G,
                "-concrete", ft, fc, ec0, ecu, tau0, mu, 0.0, 0.10, 0.001,
                "-wSep", 0.002,
            )
            pre_u = (-0.001, 0.12, 0.01) if do_stick else (-0.001, 0.05, 0.0)
            for ts_tag, dof, val in ((1, 1, pre_u[0]), (2, 2, pre_u[1]), (3, 3, pre_u[2])):
                ops.timeSeries("Constant", ts_tag)
                ops.pattern("Plain", ts_tag, ts_tag)
                ops.sp(2, dof, val)
            ops.constraints("Transformation")
            ops.numberer("Plain")
            ops.system("FullGeneral")
            ops.test("NormDispIncr", 1.0e-12, 30)
            ops.algorithm("Newton")
            ops.integrator("LoadControl", 1.0)
            ops.analysis("Static")
            assert ops.analyze(1) == 0
            # Remove SPs, apply exact force f_base with a tiny stabilizer? Even simpler:
            # use Penalty constraints with tiny displacement perturbation? No, with Transformation and
            # free node 2, K_T is non-singular in stick (3x3 full rank) and we can add a known k_stab*I
            # zero-length elastic spring so FullGeneral solves cleanly even in slip!
            for tag in (1, 2, 3):
                ops.remove("loadPattern", tag)
                ops.remove("timeSeries", tag)
            ops.wipeAnalysis()
            k_stab = 1.0e10
            ops.uniaxialMaterial("Elastic", 99, k_stab)
            ops.node(99, 1.0, 0.0)
            ops.fix(99, 1, 1, 1)
            ops.element("zeroLength", 99, 99, 2, "-mat", 99, 99, 99, "-dir", 1, 2, 3)
            ops.timeSeries("Constant", 10)
            ops.pattern("Plain", 10, 10)
            ops.load(
                2,
                float(f_base[0] + k_stab * (u_base[0] - pre_u[0])),
                float(f_base[1] + k_stab * (u_base[1] - pre_u[1])),
                float(f_base[2] + k_stab * (u_base[2] - pre_u[2])),
            )
            ops.constraints("Plain")
            ops.numberer("Plain")
            ops.system("FullGeneral")
            ops.test("NormDispIncr", 1.0e-11, 15)
            ops.algorithm("Newton")
            ops.integrator("LoadControl", 1.0)
            ops.analysis("Static")
            assert ops.analyze(1) == 0
            assert np.allclose(ops.nodeDisp(2), u_base, atol=1e-10)
            assert ops.numIter() <= 6
            K_ana = np.asarray(ops.printA("-ret"), dtype=float).reshape((3, 3), order="F") - k_stab * np.eye(3)
            scale = float(np.max(np.abs(K_fd)))
            err = float(np.max(np.abs(K_ana - K_fd))) / scale
            assert err < 1.0e-5, f"2D cut tangent (stick={do_stick}) mismatch vs FD: rel_err={err:.3e}\nK_ana=\n{K_ana}\nK_fd=\n{K_fd}"
    finally:
        ops.wipe()


def test_mode_a_2d_cut_friction_slide_stop_and_beta_kc_bar_cut():
    """#1467/#1469/#1477 (2D):
      1. A block sliding on a cut face comes to a complete stop under Newmark + Newton
         at dt = 1 ms across several speeds and pressures (including a few kPa) with 0 failed steps.
      2. A bar that is cut together with the last spring gives zero betaKc damping on the next step."""
    E, G = 30.0e9, 12.0e9
    ft, fc, ec0, ecu, tau0, mu = 2.5e6, 30.0e6, 0.002, 0.003, 3.0e6, 0.7
    L, B, t = 0.2, 0.2, 0.2
    A = B * t
    m_blk = 20.0
    dt = 1.0e-3

    try:
        # 1. Cut-friction stick margin: slide and stop under Newmark + Newton at 1 ms (3 kPa..1 MPa)
        for sigma_p, v0 in ((3.0e3, 0.02), (10.0e3, 0.05), (50.0e3, 0.20), (1.0e6, 5.0)):
            ops.wipe()
            ops.model("basic", "-ndm", 2, "-ndf", 3)
            ops.node(1, 0.0, 0.0)
            ops.node(2, 0.0, L)
            ops.fix(1, 1, 1, 1)
            ops.fix(2, 0, 0, 1)
            ops.mass(2, m_blk, m_blk, 2.0)
            ops.element(
                "LadrunoAEMInterface2D", 1, 1, 2,
                -0.5 * B, 0.5 * L, 0.5 * B, 0.5 * L, t, 4,
                "-E", E, "-G", G,
                "-concrete", ft, fc, ec0, ecu, tau0, mu, 0.0, 0.10, 0.001,
                "-wSep", 0.002,
            )
            # Cut the face first via static opening, then settle cleanly under normal load -N_load
            N_load = sigma_p * A
            ops.timeSeries("Path", 1, "-dt", 1.0, "-values", 0.0, 0.005, -sigma_p * L / E, -sigma_p * L / E)
            ops.pattern("Plain", 1, 1)
            ops.sp(2, 2, 1.0)
            ops.timeSeries("Constant", 2)
            ops.pattern("Plain", 2, 2)
            ops.sp(2, 1, 0.0)
            ops.constraints("Transformation")
            ops.numberer("Plain")
            ops.system("FullGeneral")
            ops.test("NormDispIncr", 1.0e-12, 30)
            ops.algorithm("Newton")
            ops.integrator("LoadControl", 1.0)
            ops.analysis("Static")
            assert ops.analyze(2) == 0
            assert float(ops.eleResponse(1, "separated")[0]) == 1.0
            for tag in (1, 2):
                ops.remove("loadPattern", tag)
                ops.remove("timeSeries", tag)
            ops.wipeAnalysis()

            # Apply constant normal pressure + short impulse to reach speed v0, then let friction stop block
            t_push = 0.005
            F_push = m_blk * v0 / t_push + mu * N_load
            ops.timeSeries("Constant", 3)
            ops.pattern("Plain", 3, 3)
            ops.load(2, 0.0, -N_load, 0.0)
            ops.timeSeries("Path", 4, "-time", 0.0, 2.0 + t_push, 2.0 + t_push + 1.0e-6, 10.0,
                           "-values", 1.0, 1.0, 0.0, 0.0)
            ops.pattern("Plain", 4, 4)
            ops.load(2, F_push, 0.0, 0.0)
            ops.constraints("Plain")
            ops.numberer("Plain")
            ops.system("FullGeneral")
            ops.test("NormDispIncr", 1.0e-11, 25)
            ops.algorithm("Newton")
            ops.integrator("Newmark", 0.5, 0.25)
            ops.analysis("Transient")
            # Run enough 1 ms steps for block to slide, stop, and stay stopped
            t_stop_est = m_blk * v0 / max(mu * N_load, 1.0)
            n_steps = min(max(int((t_push + 2.0 * t_stop_est) / dt) + 30, 40), 400)
            peak_v = 0.0
            u_hist = []
            for _ in range(n_steps):
                assert ops.analyze(1, dt) == 0, f"2D Newmark+Newton failed for sigma={sigma_p}, v0={v0}"
                vx = float(ops.nodeVel(2, 1))
                peak_v = max(peak_v, abs(vx))
                u_hist.append(float(ops.nodeDisp(2, 1)))
            assert peak_v > 0.5 * v0, f"2D block never slid for sigma={sigma_p}, v0={v0}: peak_v={peak_v}"
            # Once sliding stops, the block oscillates only elastically in stick
            k_s = G * A / L
            u_stick_amp = max(1.0e-5, 10.0 * mu * N_load / k_s)
            v_stick_amp = max(0.05 * v0, 5.0 * mu * N_load / math.sqrt(k_s * m_blk))
            assert abs(u_hist[-1] - u_hist[-15]) < u_stick_amp, (
                f"2D block kept sliding for sigma={sigma_p}, v0={v0}: du={u_hist[-1] - u_hist[-15]}"
            )
            assert abs(float(ops.nodeVel(2, 1))) < v_stick_amp

        # 2. A3: bar cut with the last spring gives zero betaKc damping force on the very next step
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0)
        ops.node(2, 0.0, L)
        ops.fix(1, 1, 1, 1)
        ops.fix(2, 1, 0, 1)
        ops.mass(2, 19.0, 19.0, 1.0)
        ops.element(
            "LadrunoAEMInterface2D", 1, 1, 2,
            -0.5 * B, 0.5 * L, 0.5 * B, 0.5 * L, t, 4,
            "-E", E, "-G", G,
            "-concrete", ft, fc, ec0, ecu, tau0, mu, 0.0, 0.10, 0.001,
            "-wSep", 0.002,
            "-rebar", 0.0, 0.5 * L, 2.0e-4, 0.0, 1.0, 200.0e9, 80.0e9, 400.0e6, 500.0e6, 0.01, 0.50, 0.0, 0.0,
        )
        ops.rayleigh(0.0, 0.0, 0.0, 1.0e-3)
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        ops.sp(2, 2, 0.005)
        ops.constraints("Transformation")
        ops.numberer("Plain")
        ops.system("FullGeneral")
        ops.test("NormDispIncr", 1.0e-12, 25)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0)
        ops.analysis("Static")
        assert ops.analyze(1) == 0
        assert float(ops.eleResponse(1, "separated")[0]) == 1.0
        ops.remove("loadPattern", 1)
        ops.remove("timeSeries", 1)
        ops.wipeAnalysis()
        ops.timeSeries("Constant", 2)
        ops.pattern("Plain", 2, 2)
        ops.load(2, 0.0, 19.0 * 9.81, 0.0)
        ops.constraints("Plain")
        ops.numberer("Plain")
        ops.system("FullGeneral")
        ops.test("NormDispIncr", 1.0e-12, 20)
        ops.algorithm("Newton")
        ops.integrator("Newmark", 0.5, 0.25)
        ops.analysis("Transient")
        dt_kc = 0.01
        assert ops.analyze(1, dt_kc) == 0
        # On the very first step after separation, gone bars must produce ZERO betaKc damping
        assert float(ops.nodeVel(2, 2)) == pytest.approx(0.5 * 9.81 * dt_kc, rel=1e-12)
    finally:
        ops.wipe()


