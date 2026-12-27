"""
tests/test_ladrunoAEM_3d.py — Live OpenSeesPy Verification Suite for Mode-A 3D
SE(3) Applied Element Method (`LadrunoAEMInterface3D`).

Every claim in this docstring is explicitly asserted below:
  1. Fail-closed parser & domain guards: rejects 2D ndm/ndf, missing `-E`/`-G`,
     unknown flags, degenerate face basis, Irwin/Bazant snap-back length
     violation, and mid-analysis attachment to already-rotated nodes (R3-8).
  2. 3D large-rotation spatial bend-twist cantilever (>50 deg tip rotation):
     - Verified directly against the Phase 4a Python oracle (`aem3d_oracle.py`)
       to < 1e-9 m tip displacement parity.
     - Exact K_M+K_G achieves quadratic Newton convergence (strictly fewer
       iterations than `-symK`) with exact global force AND base moment
       equilibrium (< 1e-10 relative error).
     - Under conservative pure tip force (no follower moment), the converged
       equilibrium tangent K_T symmetrizes (Simo & Vu-Quoc 1988), verified
       directly on the assembled global stiffness matrix.
  3. 3D weak-axis Euler buckling & post-buckling elastica via DisplacementControl:
     - Tightly captures discrete critical load P_cr/P_Euler (~0.9722 for 6 blocks)
       verified against the Python oracle and shows post-buckling hardening.
  4. Mesh-objective Mode-I G_f fracture (Ibrahimbegovic 2009 §8.4):
     - Coarse (N=3, L_b=0.10 m) vs Fine (N=10, L_b=0.03 m) concrete prisms
       dissipate the exact prescribed G_f = 120 J/m^2 within < 0.5%.
  5. Element responses (`force`, `damage`, `separated`, true `crackWidth = dn - dn_cr`,
     `rotation`) and `revertToStart()` / `reset()` clean state reset.
  6. Full 3D Concrete & 3D Rebar constitutive suite (R3-5):
     - 3D compression crushing softening + cut + closed-contact Coulomb friction.
     - 3D isotropic Mohr-Coulomb shear-normal coupling under biaxial 3D shear
       solved with `FullGeneral` non-symmetric solver.
     - Mixed-mode `-wSep` separation triggered by pure 3D transverse shear.
     - 3D rebar (`-rebar`, `-keepRebarOnSep`) axial yielding & dowel resistance.
  7. Live `sendSelf`/`recvSelf` persistence (`ops.database("File", ...)` + `save`/`restore`):
     - Cold `wipe()` -> `restore(1)` AND live-domain `restore(1)` on a deformed,
       3D-rotated, cracked `MAT3D_CONCRETE` + yielding 4-bar `RebarSpring3D`
       interface (`nSprings == nRebars == 4` FileDatastore clobber guard),
       verifying exact restored responses and continuation `analyze(1)` parity.
"""

from __future__ import annotations

import json
import math
import os
import struct
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

pytestmark = pytest.mark.zone_a

REPO_ROOT = Path(__file__).resolve().parents[1]
DIST_BIN = REPO_ROOT / "dist" / "bin"
AEM_PROTO = REPO_ROOT / "aem_prototypes"
for _p in (DIST_BIN, AEM_PROTO):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

os.environ.setdefault("LADRUNO_OPENSEES_QUIET", "1")
import aem3d_oracle as oracle3d  # noqa: E402
import opensees as ops  # noqa: E402


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def _build_3d_cantilever(
    n_blocks: int = 10,
    L_tot: float = 10.0,
    b_y: float = 0.25,
    h_z: float = 0.40,
    E: float = 200.0e9,
    nu: float = 0.30,
    n1: int = 4,
    n2: int = 4,
    extra_opts: tuple = (),
):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)

    G = E / (2.0 * (1.0 + nu))
    Lb = L_tot / n_blocks

    for k in range(n_blocks):
        x_c = (k + 0.5) * Lb
        ops.node(k + 1, x_c, 0.0, 0.0)
    # Fixed base block at x = -0.5 * Lb (node 1000) so the first interface sits at x = 0.
    ops.node(1000, -0.5 * Lb, 0.0, 0.0)
    ops.fix(1000, 1, 1, 1, 1, 1, 1)

    ops.element(
        "LadrunoAEMInterface3D",
        1,
        1000,
        1,
        0.0, 0.0, 0.0,
        1.0, 0.0, 0.0,
        0.0, 1.0, 0.0,
        b_y, h_z,
        n1, n2,
        "-E", E,
        "-G", G,
        *extra_opts,
    )
    for k in range(1, n_blocks):
        x_face = k * Lb
        ops.element(
            "LadrunoAEMInterface3D",
            k + 1,
            k,
            k + 1,
            x_face, 0.0, 0.0,
            1.0, 0.0, 0.0,
            0.0, 1.0, 0.0,
            b_y, h_z,
            n1, n2,
            "-E", E,
            "-G", G,
            *extra_opts,
        )
    return n_blocks, Lb


def _build_oracle_3d_cantilever(
    n_blocks: int = 10,
    L_tot: float = 10.0,
    b_y: float = 0.40,
    h_z: float = 0.60,
    E: float = 2.0e8,
    nu: float = 0.25,
    n1: int = 4,
    n2: int = 4,
) -> oracle3d.AEMModel3D:
    G = E / (2.0 * (1.0 + nu))
    Lb = L_tot / n_blocks
    m = oracle3d.AEMModel3D()
    # Block 0 = fixed base at x = -0.5 * Lb; blocks 1..n_blocks at (k + 0.5)*Lb
    m.add_block(
        np.array([-0.5 * Lb, 0.0, 0.0]),
        1.0,
        np.ones(3),
        fixed_dofs=(True, True, True, True, True, True),
    )
    for k in range(n_blocks):
        m.add_block(np.array([(k + 0.5) * Lb, 0.0, 0.0]), 1.0, np.ones(3))
    for k in range(n_blocks):
        m.add_rect_face_interface(
            k,
            k + 1,
            np.array([k * Lb, 0.0, 0.0]),
            np.array([1.0, 0.0, 0.0]),
            np.array([0.0, 1.0, 0.0]),
            b_y,
            h_z,
            Lb,
            E,
            G,
            n1=n1,
            n2=n2,
        )
    return m


# ---------------------------------------------------------------------------
# Test 1: Fail-Closed Parser, Required -E/-G, Snap-Back Guard & R3-8 Rotated Node
# ---------------------------------------------------------------------------


def test_3d_parser_fail_closed_and_snapback_guard():
    # Reject 2D model (ndm=2, ndf=3)
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, 1.0, 0.0)
    with pytest.raises(ops.OpenSeesError):
        ops.element(
            "LadrunoAEMInterface3D",
            1, 1, 2,
            0.5, 0.0, 0.0,
            1.0, 0.0, 0.0,
            0.0, 1.0, 0.0,
            0.2, 0.2, 2, 2,
            "-E", 25.0e9, "-G", 10.0e9,
        )

    # Reject missing -E and missing -G (no silent 25 GPa concrete default)
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0)
    ops.node(2, 0.1, 0.0, 0.0)
    with pytest.raises(ops.OpenSeesError):
        ops.element(
            "LadrunoAEMInterface3D",
            1, 1, 2,
            0.05, 0.0, 0.0,
            1.0, 0.0, 0.0,
            0.0, 1.0, 0.0,
            0.1, 0.1, 2, 2,
            "-G", 10.0e9,
        )
    with pytest.raises(ops.OpenSeesError):
        ops.element(
            "LadrunoAEMInterface3D",
            1, 1, 2,
            0.05, 0.0, 0.0,
            1.0, 0.0, 0.0,
            0.0, 1.0, 0.0,
            0.1, 0.1, 2, 2,
            "-E", 25.0e9,
        )

    # Reject unknown flag in 3D model
    with pytest.raises(ops.OpenSeesError):
        ops.element(
            "LadrunoAEMInterface3D",
            1, 1, 2,
            0.05, 0.0, 0.0,
            1.0, 0.0, 0.0,
            0.0, 1.0, 0.0,
            0.1, 0.1, 2, 2,
            "-E", 25.0e9, "-G", 10.0e9,
            "-bogusFlag",
        )

    # Reject Irwin / Bazant snap-back violation:
    # E=30 GPa, ft=3 MPa, Gf=120 J/m^2 => L_max = 2*E*Gf/ft^2 = 0.80 m.
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0)
    ops.node(2, 1.0, 0.0, 0.0)
    with pytest.raises(ops.OpenSeesError):
        ops.element(
            "LadrunoAEMInterface3D",
            1, 1, 2,
            0.5, 0.0, 0.0,
            1.0, 0.0, 0.0,
            0.0, 1.0, 0.0,
            0.1, 0.1, 2, 2,
            "-E", 30.0e9, "-G", 12.0e9,
            "-gf", 3.0e6, 120.0,
        )

    # R3-8: Reject attaching a fresh LadrunoAEMInterface3D mid-analysis to an already-rotated node
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0)
    ops.node(2, 0.5, 0.0, 0.0)
    ops.node(3, 1.0, 0.0, 0.0)
    ops.fix(1, 1, 1, 1, 1, 1, 1)
    ops.fix(3, 1, 1, 1, 1, 1, 1)
    ops.element(
        "LadrunoAEMInterface3D",
        1, 1, 2,
        0.25, 0.0, 0.0,
        1.0, 0.0, 0.0,
        0.0, 1.0, 0.0,
        0.2, 0.2, 2, 2,
        "-E", 25.0e9, "-G", 10.0e9,
    )
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 0.0, 0.0, 0.0, 1.0e5, 1.0e5, 0.0)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-10, 20)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    assert ops.analyze(1) == 0
    assert np.linalg.norm(ops.nodeDisp(2)[3:6]) > 1.0e-5
    with pytest.raises(ops.OpenSeesError):
        ops.element(
            "LadrunoAEMInterface3D",
            2, 2, 3,
            0.75, 0.0, 0.0,
            1.0, 0.0, 0.0,
            0.0, 1.0, 0.0,
            0.2, 0.2, 2, 2,
            "-E", 25.0e9, "-G", 10.0e9,
        )


# ---------------------------------------------------------------------------
# Test 2: 3D Large-Rotation Spatial Bend-Twist Cantilever vs Python Oracle
# ---------------------------------------------------------------------------


def test_3d_spatial_bend_twist_cantilever_exact_vs_sym_and_oracle():
    F_tip = np.array([0.0, -14.0e3, 10.5e3], dtype=float)
    M_tip = np.array([12.0e3, 0.0, 0.0], dtype=float)
    n_steps = 12
    n_blocks = 10
    L_tot = 10.0
    Lb = L_tot / n_blocks

    # Run Phase 4a Python oracle directly for independent reference verification
    m_or = _build_oracle_3d_cantilever(n_blocks=n_blocks, L_tot=L_tot)
    f_ext_tot = np.zeros(6 * len(m_or.blocks), dtype=float)
    f_ext_tot[6 * n_blocks : 6 * n_blocks + 3] = F_tip
    f_ext_tot[6 * n_blocks + 3 : 6 * n_blocks + 6] = M_tip
    for s in range(1, n_steps + 1):
        ok_or, _, _ = m_or.solve_static_step((s / n_steps) * f_ext_tot, tol=1e-10)
        assert ok_or
    u_oracle = m_or.blocks[n_blocks].u.copy()
    rot_oracle = oracle3d.vec_from_versor(m_or.blocks[n_blocks].q)

    def run_case(extra_opts, apply_moment=True):
        _build_3d_cantilever(
            n_blocks=n_blocks,
            L_tot=L_tot,
            b_y=0.40,
            h_z=0.60,
            E=2.0e8,
            nu=0.25,
            n1=4,
            n2=4,
            extra_opts=extra_opts,
        )
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        m_load = M_tip if apply_moment else np.zeros(3)
        ops.load(n_blocks, *F_tip, *m_load)

        ops.system("FullGeneral")
        ops.numberer("Plain")
        ops.constraints("Plain")
        ops.test("NormDispIncr", 1.0e-11, 30)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0 / n_steps)
        ops.analysis("Static")

        total_iters = 0
        max_step_iters = 0
        for step in range(n_steps):
            ok = ops.analyze(1)
            assert ok == 0, f"Step {step + 1} failed with opts={extra_opts}"
            it = int(ops.testIter())
            total_iters += it
            max_step_iters = max(max_step_iters, it)

        u_tip = np.array(ops.nodeDisp(n_blocks)[:3], dtype=float)
        rot_end = np.array(ops.eleResponse(n_blocks, "rotation"), dtype=float)[3:6]
        tip_deg = math.degrees(float(np.linalg.norm(rot_end)))
        f_base = np.array(ops.eleResponse(1, "force"), dtype=float)
        return u_tip, rot_end, tip_deg, f_base, total_iters, max_step_iters

    u_exact, rot_exact, deg_exact, f_base_exact, it_exact, max_it_exact = run_case(())
    u_sym, _, _, _, it_sym, _ = run_case(("-symK",))

    # Must exceed 50 deg genuine 3D coupled bend-twist rotation
    assert deg_exact > 50.0, f"Expected >50 deg rotation, got {deg_exact:.2f} deg"

    # Direct parity with Phase 4a Python oracle (< 1e-9 m & < 1e-9 rad)
    assert float(np.linalg.norm(u_exact - u_oracle)) < 1.0e-9
    assert float(np.linalg.norm(rot_exact - rot_oracle)) < 1.0e-9

    # Exact K_M+K_G vs symmetrized K_T parity + faster quadratic convergence proof
    parity = float(np.linalg.norm(u_exact - u_sym))
    assert parity < 1.0e-9, f"Exact vs Sym tip parity failed: {parity:.3e} m"
    assert max_it_exact <= 6, f"Expected quadratic Newton (<=6 iters/step), got {max_it_exact}"
    assert it_exact < it_sym, (
        f"Exact K_M+K_G ({it_exact} iters) should converge strictly faster than -symK ({it_sym})"
    )

    # Exact global force balance at base node 1000
    f_err = float(np.linalg.norm(f_base_exact[0:3] + F_tip)) / float(np.linalg.norm(F_tip))
    assert f_err < 1.0e-10, f"Base force equilibrium error: {f_err:.3e}"

    # Exact global moment equilibrium about base node 1000 at x = (-0.5*Lb, 0, 0):
    #   M_base_on_1000 + (x_tip_def - x_base) x F_tip + M_tip == 0
    # Wait: f_base_exact[3:6] is the internal moment on node 1000 (so external reaction is +f_base[3:6]),
    # and the external tip force F_tip at x_tip_def creates moment +(x_tip_def - x_base) x F_tip,
    # so f_base[3:6] + (x_tip_def - x_base) x F_tip + M_tip == 0!
    x_base = np.array([-0.5 * Lb, 0.0, 0.0], dtype=float)
    x_tip_def = np.array([(n_blocks - 0.5) * Lb, 0.0, 0.0], dtype=float) + u_exact
    m_applied_about_base = np.cross(x_tip_def - x_base, F_tip) + M_tip
    m_err = float(np.linalg.norm(f_base_exact[3:6] + m_applied_about_base)) / float(
        np.linalg.norm(m_applied_about_base)
    )
    assert m_err < 1.0e-10, f"Base moment equilibrium error: {m_err:.3e}"

    # Verify Simo & Vu-Quoc (1988) symmetry of converged equilibrium K_T under pure
    # conservative tip force (zero follower moment): run live OpenSees & inspect K_T!
    run_case((), apply_moment=False)
    K_flat = np.asarray(ops.printA("-ret"), dtype=float)
    n_eq = int(round(math.sqrt(K_flat.size)))
    assert n_eq * n_eq == K_flat.size and n_eq == 6 * n_blocks
    K_mat = K_flat.reshape(n_eq, n_eq)
    skew_eq = float(np.linalg.norm(0.5 * (K_mat - K_mat.T)) / np.linalg.norm(K_mat))
    assert skew_eq < 1.0e-9, f"Expected symmetric K_T at conservative equilibrium, skew={skew_eq:.3e}"


# ---------------------------------------------------------------------------
# Test 3: 3D Weak-Axis Euler Buckling & Post-Buckling Elastica
# ---------------------------------------------------------------------------


def test_3d_weak_axis_euler_buckling_elastica():
    n_blocks = 6
    L_tot = 6.0
    b_y = 0.15
    h_z = 0.30
    E = 200.0e9
    nu = 0.30
    I_weak = h_z * (b_y ** 3) / 12.0
    P_euler = (math.pi ** 2) * E * I_weak / (4.0 * L_tot * L_tot)

    _build_3d_cantilever(
        n_blocks=n_blocks,
        L_tot=L_tot,
        b_y=b_y,
        h_z=h_z,
        E=E,
        nu=nu,
        n1=4,
        n2=4,
    )

    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(n_blocks, -P_euler, 5.0e-4 * P_euler, 0.0, 0.0, 0.0, 0.0)

    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-10, 30)
    ops.algorithm("Newton")
    n_steps = 40
    du_y = 2.4 / n_steps
    ops.integrator("DisplacementControl", n_blocks, 2, du_y)
    ops.analysis("Static")

    lambdas = []
    for _ in range(n_steps):
        ok = ops.analyze(1)
        assert ok == 0
        lambdas.append(float(ops.getTime()))

    # Exact discrete linearized buckling ratio from the Phase 4a Python oracle
    # (captures 6-block discretization, 4x4 midpoint quadrature factor 15/16, and shear flexibility).
    m_eig = _build_oracle_3d_cantilever(
        n_blocks=n_blocks, L_tot=L_tot, b_y=b_y, h_z=h_z, E=E, nu=nu, n1=4, n2=4
    )
    fr = m_eig.free_dofs()
    _, Ke = m_eig.assemble()
    Ke = Ke[np.ix_(fr, fr)]
    f_probe = np.zeros(6 * len(m_eig.blocks), dtype=float)
    f_probe[6 * n_blocks] = -0.1 * P_euler
    ok_eig, _, _ = m_eig.solve_static_step(f_probe, tol=1e-10)
    assert ok_eig
    _, K1 = m_eig.assemble()
    K1 = K1[np.ix_(fr, fr)]
    Kg = (K1 - Ke) / 0.1
    lam_discrete_exact = float(1.0 / np.max(np.linalg.eigvals(np.linalg.solve(Ke, -Kg)).real))

    lam_early = lambdas[4]   # u_y = 0.30 m
    lam_late = lambdas[-1]   # u_y = 2.40 m
    assert abs(lam_early - lam_discrete_exact) / lam_discrete_exact < 0.015, (
        f"Buckling ratio P/P_Euler = {lam_early:.4f} vs exact discrete {lam_discrete_exact:.4f}"
    )
    assert lam_late > lam_early + 0.05, (
        f"Expected elastica post-buckling hardening, got {lam_early:.4f} -> {lam_late:.4f}"
    )


# ---------------------------------------------------------------------------
# Test 4: Mesh-Objective Mode-I G_f Fracture (Ibrahimbegovic 2009 §8.4)
# ---------------------------------------------------------------------------


def test_3d_gf_mesh_objective_fracture():
    E = 30.0e9
    G = 12.0e9
    ft = 3.0e6
    Gf_target = 120.0
    b = 0.10
    h = 0.10
    area = b * h
    L_tot = 0.30

    def run_tensile_bar(n_blocks: int) -> tuple[float, float]:
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        Lb = L_tot / n_blocks

        for i in range(n_blocks + 1):
            ops.node(i + 1, i * Lb, 0.0, 0.0)
            if i == 0:
                ops.fix(i + 1, 1, 1, 1, 1, 1, 1)
            else:
                ops.fix(i + 1, 0, 1, 1, 1, 1, 1)

        mid_idx = n_blocks // 2
        for e in range(n_blocks):
            x_face = (e + 0.5) * Lb
            ft_e = 0.95 * ft if e == mid_idx else ft
            ops.element(
                "LadrunoAEMInterface3D",
                e + 1,
                e + 1,
                e + 2,
                x_face, 0.0, 0.0,
                1.0, 0.0, 0.0,
                0.0, 1.0, 0.0,
                b, h, 2, 2,
                "-E", E, "-G", G,
                "-gf", ft_e, Gf_target,
            )

        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(n_blocks + 1, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0)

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

        dmg_notch = float(ops.eleResponse(mid_idx + 1, "damage")[0])
        return work / area, dmg_notch

    gf_coarse, dmg_c = run_tensile_bar(3)
    gf_fine, dmg_f = run_tensile_bar(10)

    assert abs(gf_coarse - Gf_target) / Gf_target < 5.0e-3, f"Coarse G_f={gf_coarse:.2f}"
    assert abs(gf_fine - Gf_target) / Gf_target < 5.0e-3, f"Fine G_f={gf_fine:.2f}"
    assert dmg_c > 0.99 and dmg_f > 0.99


# ---------------------------------------------------------------------------
# Test 5: Recorders, Separation Cut, True crackWidth (w = dn - dn_cr), and Reset
# ---------------------------------------------------------------------------


def test_3d_responses_and_revert_to_start():
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0)
    ops.node(2, 0.1, 0.0, 0.0)
    ops.fix(1, 1, 1, 1, 1, 1, 1)
    ops.fix(2, 0, 1, 1, 1, 1, 1)

    ops.element(
        "LadrunoAEMInterface3D",
        1, 1, 2,
        0.05, 0.0, 0.0,
        1.0, 0.0, 0.0,
        0.0, 1.0, 0.0,
        0.1, 0.1, 2, 2,
        "-E", 30.0e9, "-G", 12.0e9,
        "-gf", 3.0e6, 120.0,
        "-sepJump", 1.0e-4,
    )

    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0)

    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormUnbalance", 1.0e-4, 20)
    ops.algorithm("Newton")
    ops.integrator("DisplacementControl", 2, 1, 3.0e-5)
    ops.analysis("Static")

    # Step 4 reaches u = 1.2e-4 m (dn_cr = 1.0e-5 m => w = dn - dn_cr = 1.1e-4 m), severing the face.
    for _ in range(4):
        assert ops.analyze(1) == 0

    assert float(ops.eleResponse(1, "separated")[0]) == 1.0
    assert float(ops.eleResponse(1, "damage")[0]) == pytest.approx(1.0)
    assert float(ops.eleResponse(1, "crackWidth")[0]) == pytest.approx(1.1e-4, rel=1e-6)
    assert len(ops.eleResponse(1, "force")) == 12
    assert len(ops.eleResponse(1, "rotation")) == 6

    ops.reset()
    assert float(ops.eleResponse(1, "separated")[0]) == 0.0
    assert float(ops.eleResponse(1, "damage")[0]) == 0.0
    assert float(ops.eleResponse(1, "crackWidth")[0]) == 0.0


# ---------------------------------------------------------------------------
# Test 6: Full 3D Concrete (Crushing + 3D Mohr-Coulomb + Mixed w_sep) & 3D Rebar (R3-5)
# ---------------------------------------------------------------------------


def test_3d_concrete_crushing_mohr_coulomb_mixed_wsep_and_rebar():
    L = 0.40
    w1, w2 = 0.30, 0.30
    area = w1 * w2
    E, G = 30.0e9, 12.0e9
    ft = 2.5e6
    fc = 30.0e6
    eps_c0 = 0.002
    eps_cu = 0.006
    tau0 = 2.0e6
    mu = 0.70
    res_shear = 0.20

    # --- 6a: 3D isotropic Mohr-Coulomb biaxial shear slip under compression ---
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0)
    ops.node(2, L, 0.0, 0.0)
    ops.fix(1, 1, 1, 1, 1, 1, 1)
    ops.fix(2, 0, 0, 0, 1, 1, 1)
    ops.element(
        "LadrunoAEMInterface3D",
        1, 1, 2,
        0.5 * L, 0.0, 0.0,
        1.0, 0.0, 0.0,
        0.0, 1.0, 0.0,
        w1, w2, 2, 2,
        "-E", E, "-G", G,
        "-concrete", ft, fc, eps_c0, eps_cu, tau0, mu, res_shear, 0.10, 0.002,
        "-gf", ft, 150.0,
    )
    N_comp = 540.0e3  # sigma = -6.0 MPa
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, -N_comp, 0.0, 0.0, 0.0, 0.0, 0.0)
    ops.sp(2, 2, 1.2e-3)
    ops.sp(2, 3, -0.9e-3)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Transformation")
    ops.test("NormUnbalance", 1.0e-4, 30)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.1)
    ops.analysis("Static")
    for _ in range(10):
        assert ops.analyze(1) == 0

    f_mc = np.array(ops.eleResponse(1, "force"), dtype=float)
    sig_mag = N_comp / area
    V_res_exact = (res_shear * tau0 + mu * sig_mag) * area
    V_res_got = math.hypot(f_mc[7], f_mc[8])
    assert abs(f_mc[6] - (-N_comp)) / N_comp < 1e-8
    assert abs(V_res_got - V_res_exact) / V_res_exact < 1e-6
    # Verify radial slip direction matches (1.2, -0.9) = (0.8, -0.6)
    assert abs(f_mc[7] / V_res_got - 0.8) < 1e-6
    assert abs(f_mc[8] / V_res_got - (-0.6)) < 1e-6
    assert float(ops.eleResponse(1, "damage")[0]) == pytest.approx(1.0)
    assert float(ops.eleResponse(1, "separated")[0]) == 0.0

    # --- 6b: 3D compression crushing peak, residual plateau, and cut + closed Coulomb friction ---
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0)
    ops.node(2, L, 0.0, 0.0)
    ops.fix(1, 1, 1, 1, 1, 1, 1)
    ops.fix(2, 0, 0, 0, 1, 1, 1)
    ops.element(
        "LadrunoAEMInterface3D",
        1, 1, 2,
        0.5 * L, 0.0, 0.0,
        1.0, 0.0, 0.0,
        0.0, 1.0, 0.0,
        w1, w2, 2, 2,
        "-E", E, "-G", G,
        "-concrete", ft, fc, eps_c0, eps_cu, tau0, mu, res_shear, 0.10, 0.002,
        "-gf", ft, 150.0,
    )
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    # Drive to u_x = -0.008 m -> eps = -0.020 <= -2.5 * eps_cu (-0.015), plus large shear
    # u_y = 0.020 m -> G*A*(0.02/0.4) = 54 MN > mu*|Fn| = 37.8 MN (reaches Coulomb slip!).
    ops.sp(2, 1, -0.008)
    ops.sp(2, 2, 0.020)
    ops.sp(2, 3, 0.0)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Transformation")
    ops.test("NormDispIncr", 1.0e-10, 20)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.1)
    ops.analysis("Static")
    # Step 1: u_x = -0.0008 m => eps = -0.002 == -eps_c0 => peak compression -fc * A
    assert ops.analyze(1) == 0
    f_peak = np.array(ops.eleResponse(1, "force"), dtype=float)
    assert abs(f_peak[6] - (-fc * area)) / (fc * area) < 1e-6
    # Drive all the way to step 10 (cut by crushing at -2.5*eps_cu)
    for _ in range(9):
        assert ops.analyze(1) == 0
    assert float(ops.eleResponse(1, "separated")[0]) == 1.0
    f_cut_comp = np.array(ops.eleResponse(1, "force"), dtype=float)
    # Closed cut face carries compression penalty + Coulomb friction (mu * |Fn|, non-singular shear)
    assert f_cut_comp[6] < -1.0e7
    assert abs(f_cut_comp[7] - mu * abs(f_cut_comp[6])) / (mu * abs(f_cut_comp[6])) < 1e-6

    # --- 6c: Mixed-mode -wSep separation via pure 3D transverse shear (dn = 0) ---
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0)
    ops.node(2, L, 0.0, 0.0)
    ops.fix(1, 1, 1, 1, 1, 1, 1)
    ops.fix(2, 1, 0, 0, 1, 1, 1)  # dn == 0 locked
    ops.element(
        "LadrunoAEMInterface3D",
        1, 1, 2,
        0.5 * L, 0.0, 0.0,
        1.0, 0.0, 0.0,
        0.0, 1.0, 0.0,
        w1, w2, 2, 2,
        "-E", E, "-G", G,
        "-concrete", ft, fc, eps_c0, eps_cu, tau0, mu, res_shear, 0.10, 0.002,
        "-gf", ft, 150.0,
        "-wSep", 2.0e-3,
    )
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.sp(2, 2, 1.6e-3)
    ops.sp(2, 3, 1.6e-3)  # hypot = 2.26e-3 > 2.0e-3
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Transformation")
    ops.test("NormDispIncr", 1.0e-10, 20)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.5)
    ops.analysis("Static")
    assert ops.analyze(1) == 0
    assert float(ops.eleResponse(1, "separated")[0]) == 0.0  # hypot = 1.13e-3 < 2.0e-3
    assert ops.analyze(1) == 0
    assert float(ops.eleResponse(1, "separated")[0]) == 1.0  # hypot = 2.26e-3 >= 2.0e-3

    # --- 6d: 3D Rebar (-rebar, -keepRebarOnSep) axial yielding past concrete separation ---
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0)
    ops.node(2, L, 0.0, 0.0)
    ops.fix(1, 1, 1, 1, 1, 1, 1)
    ops.fix(2, 0, 1, 1, 1, 1, 1)
    As = 2.0e-4
    Es, Gs = 200.0e9, 77.0e9
    fy, fu = 400.0e6, 550.0e6
    hard = 0.0  # elastic-perfectly-plastic for exact yield plateau verification
    rebar_mat = [Es, Gs, fy, fu, hard, 0.12, 0.2, 0.1]
    ops.element(
        "LadrunoAEMInterface3D",
        1, 1, 2,
        0.5 * L, 0.0, 0.0,
        1.0, 0.0, 0.0,
        0.0, 1.0, 0.0,
        w1, w2, 2, 2,
        "-E", E, "-G", G,
        "-concrete", ft, fc, eps_c0, eps_cu, tau0, mu, res_shear, 0.10, 0.002,
        "-gf", ft, 150.0,
        "-wSep", 1.0e-3,
        "-keepRebarOnSep",
        "-rebar", 0.5 * L, 0.10, 0.10, As, 1.0, 0.0, 0.0, *rebar_mat,
        "-rebar", 0.5 * L, -0.10, -0.10, As, 1.0, 0.0, 0.0, *rebar_mat,
    )
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    # Pull to u_x = 2.0e-3 m -> eps = 0.005 > eps_y = 0.002 AND > w_sep = 1.0e-3 m
    # Concrete matrix springs are completely cut, so ONLY the 2 yielded rebars carry tension!
    ops.sp(2, 1, 2.0e-3)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Transformation")
    ops.test("NormDispIncr", 1.0e-10, 20)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.5)
    ops.analysis("Static")
    assert ops.analyze(2) == 0
    f_rb = np.array(ops.eleResponse(1, "force"), dtype=float)
    N_yield_exact = 2.0 * As * fy
    assert abs(f_rb[6] - N_yield_exact) / N_yield_exact < 1e-8
    assert float(ops.eleResponse(1, "separated")[0]) == 0.0  # rebars still intact!

    # --- 6e: Live cyclic path: shear-crack under compression -> pull into small tension -> crush ---
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0)
    ops.node(2, L, 0.0, 0.0)
    ops.fix(1, 1, 1, 1, 1, 1, 1)
    ops.fix(2, 0, 0, 0, 1, 1, 1)
    ops.element(
        "LadrunoAEMInterface3D",
        1, 1, 2,
        0.5 * L, 0.0, 0.0,
        1.0, 0.0, 0.0,
        0.0, 1.0, 0.0,
        w1, w2, 2, 2,
        "-E", E, "-G", G,
        "-concrete", ft, fc, eps_c0, eps_cu, tau0, mu, res_shear, 0.10, 0.002,
        "-gf", ft, 150.0,
    )
    # Stage 1: compress (eps=-0.0005) and shear past Mohr-Coulomb to crack in shear
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.sp(2, 1, -0.0005 * L)
    ops.sp(2, 2, 0.0012 * L)
    ops.sp(2, 3, -0.0009 * L)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Transformation")
    ops.test("NormDispIncr", 1.0e-10, 20)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.5)
    ops.analysis("Static")
    assert ops.analyze(2) == 0
    assert float(ops.eleResponse(1, "damage")[0]) == pytest.approx(1.0)

    # Stage 2: remove pattern 1, reset domain time to 0, and ramp into tiny tension
    # (0.5 * eps_cr -> 1.0 * eps_cr) — must match P4a coupled residual tension cleanly!
    ops.remove("loadPattern", 1)
    ops.setTime(0.0)
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    eps_cr = ft / E
    ops.sp(2, 1, eps_cr * L)
    ops.sp(2, 2, 0.0)
    ops.sp(2, 3, 0.0)
    ops.integrator("LoadControl", 0.5)
    # P4a: compute exact residual tension left after Stage 1 closed-shear cracking
    # (Sargin compression k=2 gives sig = -fc*(2r - r^2) at eps = -0.00025 and -0.0005)
    ref_6d = _P4aRefFace3D(L, E=E, Gs=G, ft=ft, tau0=tau0, mu=mu, res=res_shear, Gf=150.0)
    for frac in (0.5, 1.0):
        r_c = (frac * 0.0005) / eps_c0
        sig_sargin = -fc * (2.0 * r_c - r_c * r_c)
        ref_6d(sig_sargin * L / E, np.array([frac * 0.0012 * L, -frac * 0.0009 * L]))
    sig_ref_half, _, _ = ref_6d(0.5 * eps_cr * L, np.zeros(2))
    sig_ref_peak, _, _ = ref_6d(1.0 * eps_cr * L, np.zeros(2))

    assert ops.analyze(1) == 0
    f_half = np.array(ops.eleResponse(1, "force"), dtype=float)
    assert abs(f_half[6] - sig_ref_half * area) / (ft * area) < 1e-6
    assert ops.analyze(1) == 0
    f_peak_t = np.array(ops.eleResponse(1, "force"), dtype=float)
    assert abs(f_peak_t[6] - sig_ref_peak * area) / (ft * area) < 1e-6
    assert 0.0 < f_half[6] < f_peak_t[6] < ft * area


# ---------------------------------------------------------------------------
# Test 7: Live sendSelf/recvSelf Round-Trip (ops.database File save/restore)
# ---------------------------------------------------------------------------


def test_3d_send_recv_roundtrip(tmp_path):
    L = 0.40
    w1, w2 = 0.30, 0.30
    E, G = 30.0e9, 12.0e9
    ft = 2.5e6
    fc = 30.0e6
    eps_c0 = 0.002
    eps_cu = 0.006
    tau0 = 2.0e6
    mu = 0.70
    res_shear = 0.20

    As = 2.0e-4
    Es, Gs = 200.0e9, 77.0e9
    fy, fu = 400.0e6, 550.0e6
    rebar_mat = [Es, Gs, fy, fu, 0.02, 0.12, 0.2, 0.1]

    def _setup_analysis(load_step: float = 0.25):
        ops.system("FullGeneral")
        ops.numberer("Plain")
        ops.constraints("Transformation")
        ops.test("NormDispIncr", 1.0e-10, 25)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", load_step)
        ops.analysis("Static")

    def _snapshot():
        return {
            "disp": np.array(ops.nodeDisp(2), dtype=float),
            "force": np.array(ops.eleResponse(1, "force"), dtype=float),
            "damage": np.array(ops.eleResponse(1, "damage"), dtype=float),
            "separated": np.array(ops.eleResponse(1, "separated"), dtype=float),
            "crackWidth": np.array(ops.eleResponse(1, "crackWidth"), dtype=float),
            "rotation": np.array(ops.eleResponse(1, "rotation"), dtype=float),
        }

    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0)
    ops.node(2, L, 0.0, 0.0)
    ops.fix(1, 1, 1, 1, 1, 1, 1)

    # 2x2 concrete springs (nSprings=4) + 4 corner 3D rebars (nRebars=4):
    # Deliberately matches nSprings == nRebars so any multi-vector FileDatastore
    # same-size clobber would corrupt spring or rebar state on restore.
    ops.element(
        "LadrunoAEMInterface3D",
        1, 1, 2,
        0.5 * L, 0.0, 0.0,
        1.0, 0.0, 0.0,
        0.0, 1.0, 0.0,
        w1, w2, 2, 2,
        "-E", E, "-G", G,
        "-concrete", ft, fc, eps_c0, eps_cu, tau0, mu, res_shear, 0.10, 0.002,
        "-gf", ft, 150.0,
        "-wSep", 0.02,
        "-keepRebarOnSep",
        "-rebar", 0.5 * L,  0.10,  0.10, As, 1.0, 0.0, 0.0, *rebar_mat,
        "-rebar", 0.5 * L,  0.10, -0.10, As, 1.0, 0.0, 0.0, *rebar_mat,
        "-rebar", 0.5 * L, -0.10,  0.10, As, 1.0, 0.0, 0.0, *rebar_mat,
        "-rebar", 0.5 * L, -0.10, -0.10, As, 1.0, 0.0, 0.0, *rebar_mat,
    )

    # Combined 3D tension + biaxial shear + non-commuting 3D coupled rotation:
    # By step 3 (lambda = 0.75): concrete is cracked in tension/shear, 3D rebars
    # have yielded (eps > fy/Es = 0.002), and node 2 carries finite 3D rotation.
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.sp(2, 1, 1.6e-3)   # mean eps = 0.004 > eps_y = 0.002
    ops.sp(2, 2, 8.0e-4)
    ops.sp(2, 3, -6.0e-4)
    ops.sp(2, 4, 0.04)     # torsion
    ops.sp(2, 5, -0.025)   # bend-y
    ops.sp(2, 6, 0.020)    # bend-z
    _setup_analysis(0.25)

    for _ in range(3):
        assert ops.analyze(1) == 0

    snap_saved = _snapshot()
    # Verify non-trivial cracked + rotated + compressed + yielded-rebar state before saving
    assert snap_saved["damage"][0] > 0.5, f"Expected cracked concrete, got damage={snap_saved['damage']}"
    assert snap_saved["separated"][0] == 0.0
    assert snap_saved["crackWidth"][0] > 1.0e-4
    assert float(np.linalg.norm(snap_saved["rotation"][3:6])) > 0.03
    assert float(np.linalg.norm(snap_saved["force"][6:9])) > 1.0e5
    assert float(np.linalg.norm(snap_saved["force"][9:12])) > 1.0e4

    db_prefix = str(tmp_path / "aem3d_db")
    ops.database("File", db_prefix)
    ops.save(1)

    # Continuation step 4 on unbroken run (reference for both live & cold restore)
    assert ops.analyze(1) == 0
    snap_cont_ref = _snapshot()
    assert float(np.linalg.norm(snap_cont_ref["force"] - snap_saved["force"])) > 1.0e3

    # --- Check A: Restore into LIVE domain (recvSelf with getDomain() != nullptr) ---
    ops.restore(1)
    snap_live = _snapshot()
    for key in ("disp", "force", "damage", "separated", "crackWidth", "rotation"):
        np.testing.assert_allclose(
            snap_live[key], snap_saved[key], rtol=1e-12, atol=1e-12,
            err_msg=f"Live-domain restore mismatch in {key}",
        )
    assert ops.analyze(1) == 0
    snap_live_cont = _snapshot()
    for key in ("disp", "force", "damage", "separated", "crackWidth", "rotation"):
        np.testing.assert_allclose(
            snap_live_cont[key], snap_cont_ref[key], rtol=1e-12, atol=1e-12,
            err_msg=f"Live-domain continuation mismatch in {key}",
        )

    # --- Check B: Cold ops.wipe() -> ops.database("File", ...) -> ops.restore(1) ---
    ops.wipe()
    ops.database("File", db_prefix)
    ops.restore(1)
    snap_cold = _snapshot()
    for key in ("disp", "force", "damage", "separated", "crackWidth", "rotation"):
        np.testing.assert_allclose(
            snap_cold[key], snap_saved[key], rtol=1e-12, atol=1e-12,
            err_msg=f"Cold wipe+restore mismatch in {key}",
        )

    # Rebuild analysis objects after wipe+restore and verify step 4 continuation parity
    _setup_analysis(0.25)
    assert ops.analyze(1) == 0
    snap_cold_cont = _snapshot()
    for key in ("disp", "force", "damage", "separated", "crackWidth", "rotation"):
        np.testing.assert_allclose(
            snap_cold_cont[key], snap_cont_ref[key], rtol=1e-12, atol=1e-12,
            err_msg=f"Cold wipe+restore continuation mismatch in {key}",
        )
    ops.wipe()


def test_3d_send_recv_edge_cases_and_base_responses(tmp_path):
    """Cover separated stateFlag==2, reset->restore, non-commuting 3D rotation
    live restore, active rebar rupture ramp, and Element::getResponse fallback.
    """
    L = 0.40
    w1, w2 = 0.30, 0.30
    E, G = 30.0e9, 12.0e9
    ft, fc = 2.5e6, 30.0e6
    eps_c0, eps_cu = 0.002, 0.006
    tau0, mu, res_shear = 2.0e6, 0.70, 0.20
    As = 2.0e-4
    rebar_mat = [200.0e9, 77.0e9, 400.0e6, 550.0e6, 0.02, 0.12, 0.2, 0.25]

    def _setup(step: float = 0.5):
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
            "rotation": np.array(ops.eleResponse(1, "rotation"), dtype=float),
        }

    try:
        # 1. Base Element::getResponse fallback (globalForce, dampingForces, inertialForce)
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.node(1, 0.0, 0.0, 0.0)
        ops.node(2, L, 0.0, 0.0)
        ops.fix(1, 1, 1, 1, 1, 1, 1)
        ops.mass(2, 100.0, 100.0, 100.0, 1.0, 1.0, 1.0)
        ops.element(
            "LadrunoAEMInterface3D",
            1, 1, 2,
            0.5 * L, 0.0, 0.0,
            1.0, 0.0, 0.0,
            0.0, 1.0, 0.0,
            w1, w2, 2, 2,
            "-E", E, "-G", G,
        )
        ops.rayleigh(0.0, 1.0e-3, 0.0, 0.0)
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(2, 1.0e5, 5.0e4, 0.0, 0.0, 0.0, 0.0)
        ops.system("FullGeneral")
        ops.numberer("Plain")
        ops.constraints("Plain")
        ops.test("NormDispIncr", 1.0e-10, 20)
        ops.algorithm("Newton")
        ops.integrator("Newmark", 0.5, 0.25)
        ops.analysis("Transient")
        assert ops.analyze(3, 1.0e-3) == 0

        f_local = np.array(ops.eleResponse(1, "force"), dtype=float)
        f_global = np.array(ops.eleResponse(1, "globalForce"), dtype=float)
        f_damp = np.array(ops.eleResponse(1, "dampingForces"), dtype=float)
        f_inert = np.array(ops.eleResponse(1, "inertialForce"), dtype=float)
        assert f_global.shape == (12,)
        assert f_damp.shape == (12,)
        assert f_inert.shape == (12,)
        np.testing.assert_allclose(f_global, f_local, rtol=1e-12, atol=1e-12)
        assert float(np.linalg.norm(f_damp)) > 1.0  # non-zero betaK Rayleigh damping force
        np.testing.assert_allclose(f_inert, np.zeros(12), atol=1e-10)  # zero-mass interface

        # 2. Separated face (stateFlag == 2, nRebars == 0) + ops.reset() -> live & cold restore
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.node(1, 0.0, 0.0, 0.0)
        ops.node(2, L, 0.0, 0.0)
        ops.fix(1, 1, 1, 1, 1, 1, 1)
        ops.fix(2, 0, 1, 1, 0, 0, 1)
        ops.element(
            "LadrunoAEMInterface3D",
            1, 1, 2,
            0.5 * L, 0.0, 0.0,
            1.0, 0.0, 0.0,
            0.0, 1.0, 0.0,
            w1, w2, 2, 2,
            "-E", E, "-G", G,
            "-concrete", ft, fc, eps_c0, eps_cu, tau0, mu, res_shear, 0.10, 0.002,
            "-gf", ft, 150.0,
            "-wSep", 1.0e-3,
        )
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.sp(2, 1, 2.0e-3)
        ops.sp(2, 4, 0.05)
        ops.sp(2, 5, 0.03)
        _setup(0.5)
        assert ops.analyze(2) == 0
        s_sep = _snap()
        assert s_sep["separated"][0] == 1.0

        db_sep = str(tmp_path / "aem3d_sep")
        ops.database("File", db_sep)
        ops.save(1)
        ops.reset()
        assert float(ops.eleResponse(1, "separated")[0]) == 0.0
        ops.restore(1)
        s_sep_live = _snap()
        for key in s_sep:
            np.testing.assert_allclose(s_sep_live[key], s_sep[key], rtol=1e-12, atol=1e-12)
        ops.wipe()
        ops.database("File", db_sep)
        ops.restore(1)
        s_sep_cold = _snap()
        for key in s_sep:
            np.testing.assert_allclose(s_sep_cold[key], s_sep[key], rtol=1e-12, atol=1e-12)

        # 3. Non-commuting 3D rotation path: save(1) after rot-XY -> rot-Z -> live restore(1)
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.node(1, 0.0, 0.0, 0.0)
        ops.node(2, L, 0.0, 0.0)
        ops.fix(1, 1, 1, 1, 1, 1, 1)
        ops.element(
            "LadrunoAEMInterface3D",
            1, 1, 2,
            0.5 * L, 0.0, 0.0,
            1.0, 0.0, 0.0,
            0.0, 1.0, 0.0,
            w1, w2, 2, 2,
            "-E", E, "-G", G,
        )
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.sp(2, 4, 0.30)
        ops.sp(2, 5, 0.20)
        _setup(0.5)
        assert ops.analyze(2) == 0
        s_rot = _snap()
        db_rot = str(tmp_path / "aem3d_rot")
        ops.database("File", db_rot)
        ops.save(1)
        ops.loadConst("-time", 0.0)
        ops.timeSeries("Linear", 2)
        ops.pattern("Plain", 2, 2)
        ops.sp(2, 6, 0.50)
        ops.integrator("LoadControl", 0.5)
        assert ops.analyze(2) == 0
        ops.restore(1)
        s_rot_live = _snap()
        for key in s_rot:
            np.testing.assert_allclose(s_rot_live[key], s_rot[key], rtol=1e-12, atol=1e-12)

        # 4. Active 3D rebar rupture ramp (cut=True, 0 < soften_rem < 1) + continuation parity
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.node(1, 0.0, 0.0, 0.0)
        ops.node(2, L, 0.0, 0.0)
        ops.fix(1, 1, 1, 1, 1, 1, 1)
        ops.fix(2, 0, 1, 1, 1, 1, 1)
        ops.element(
            "LadrunoAEMInterface3D",
            1, 1, 2,
            0.5 * L, 0.0, 0.0,
            1.0, 0.0, 0.0,
            0.0, 1.0, 0.0,
            w1, w2, 2, 2,
            "-E", E, "-G", G,
            "-concrete", ft, fc, eps_c0, eps_cu, tau0, mu, res_shear, 0.10, 0.002,
            "-gf", ft, 150.0,
            "-wSep", 1.0e-3,
            "-keepRebarOnSep",
            "-rebar", 0.5 * L, 0.0, 0.0, As, 1.0, 0.0, 0.0, *rebar_mat,
        )
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.sp(2, 1, 0.024)
        _setup(0.1)
        for _ in range(8):
            assert ops.analyze(1) == 0
        s_ramp = _snap()
        assert 0.0 < s_ramp["force"][6] < As * 550.0e6
        db_ramp = str(tmp_path / "aem3d_ramp")
        ops.database("File", db_ramp)
        ops.save(1)
        assert ops.analyze(1) == 0
        s_ramp_next = _snap()
        assert s_ramp_next["force"][6] < s_ramp["force"][6]
        ops.wipe()
        ops.database("File", db_ramp)
        ops.restore(1)
        s_ramp_cold = _snap()
        for key in s_ramp:
            np.testing.assert_allclose(s_ramp_cold[key], s_ramp[key], rtol=1e-12, atol=1e-12)
        _setup(0.1)
        assert ops.analyze(1) == 0
        s_ramp_cold_next = _snap()
        for key in s_ramp_next:
            np.testing.assert_allclose(s_ramp_cold_next[key], s_ramp_next[key], rtol=1e-12, atol=1e-12)
    finally:
        ops.wipe()


def test_p2_3d_closed_crack_coulomb_hysteresis_direction_and_save_restore(tmp_path):
    """Round 20 P2 (3D): closed concrete crack uses 2D isotropic radial-return
    Coulomb slip memory (gam_p1, gam_p2) with exact cyclic hysteresis work,
    direction tracking on orthogonal sliding, open-crack free slip, and
    database save/restore preservation."""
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
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.node(1, 0.0, 0.0, 0.0)
        ops.node(2, L, 0.0, 0.0)
        ops.fix(1, 1, 1, 1, 1, 1, 1)
        ops.fix(2, 0, 0, 0, 1, 1, 1)
        ops.element(
            "LadrunoAEMInterface3D", 1, 1, 2,
            0.5 * L, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0,
            h, t, 4, 4,
            "-E", E, "-G", G,
            "-concrete", 2.5e6, 30.0e6, 0.002, 0.006, 2.0e6, mu, 0.0, 0.10, 0.002,
            "-gf", 2.5e6, 100.0,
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
        # 1. Closed-crack cyclic loop along y + save/restore at peak slip
        _build_pair()
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(2, -N_comp, 0.0, 0.0, 0.0, 0.0, 0.0)

        n = 200
        up = np.linspace(0.0, amp, n + 1)[1:]
        down = np.linspace(amp, -amp, 2 * n + 1)[1:]
        path = np.concatenate([up, down, down[::-1][1:], [amp]])
        ops.timeSeries("Path", 2, "-dt", 1.0, "-values", 0.0, *map(float, path), float(path[-1]))
        ops.pattern("Plain", 2, 2)
        ops.sp(2, 2, 1.0)
        _static()

        db_path = str(tmp_path / "aem3d_p2_slip")
        v = []
        v_after_save = None
        for i in range(len(path)):
            assert ops.analyze(1) == 0
            v.append(float(ops.eleResponse(1, "forces")[7]))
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

        ops.wipe()
        ops.database("File", db_path)
        ops.restore(1)
        _static()
        assert ops.analyze(1) == 0
        v_restored = float(ops.eleResponse(1, "forces")[7])
        assert v_restored == pytest.approx(v_after_save, rel=1e-10, abs=1e-6)

        # 2. Orthogonal sliding path: y to AMP, then z to 5*AMP -> force aligns with z
        _build_pair()
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(2, -N_comp, 0.0, 0.0, 0.0, 0.0, 0.0)
        a = np.linspace(0.0, amp, 101)[1:]
        b = np.linspace(0.0, 5.0 * amp, 501)[1:]
        yp = np.concatenate([a, np.full(500, amp)])
        zp = np.concatenate([np.zeros(100), b])
        ops.timeSeries("Path", 2, "-dt", 1.0, "-values", 0.0, *map(float, yp), float(yp[-1]))
        ops.pattern("Plain", 2, 2)
        ops.sp(2, 2, 1.0)
        ops.timeSeries("Path", 3, "-dt", 1.0, "-values", 0.0, *map(float, zp), float(zp[-1]))
        ops.pattern("Plain", 3, 3)
        ops.sp(2, 3, 1.0)
        _static()
        assert ops.analyze(600) == 0
        f_end = ops.eleResponse(1, "forces")
        fy, fz = float(f_end[7]), float(f_end[8])
        assert math.hypot(fy, fz) == pytest.approx(mu_N, rel=1e-3)
        assert abs(fy) < 0.01 * mu_N

        # 3. Open-crack free slip in 3D: open -> slide in (y, z) -> close -> zero snap
        _build_pair()
        ops.timeSeries("Path", 1, "-dt", 1.0, "-values", 0.0, 2.0e-4, 2.0e-4, -1.0e-4, -1.0e-4, -1.0e-4)
        ops.pattern("Plain", 1, 1)
        ops.sp(2, 1, 1.0)
        ops.timeSeries("Path", 2, "-dt", 1.0, "-values", 0.0, 0.0, 1.2e-3, 1.2e-3, 1.21e-3, 1.21e-3)
        ops.pattern("Plain", 2, 2)
        ops.sp(2, 2, 1.0)
        ops.timeSeries("Path", 3, "-dt", 1.0, "-values", 0.0, 0.0, -0.9e-3, -0.9e-3, -0.9e-3, -0.9e-3)
        ops.pattern("Plain", 3, 3)
        ops.sp(2, 3, 1.0)
        _static()
        assert ops.analyze(1) == 0
        assert float(ops.eleResponse(1, "damage")[0]) == pytest.approx(1.0)
        assert ops.analyze(1) == 0
        f_open = ops.eleResponse(1, "forces")
        assert math.hypot(float(f_open[7]), float(f_open[8])) < 1e-6
        assert ops.analyze(1) == 0
        f_closed = ops.eleResponse(1, "forces")
        assert float(f_closed[6]) < -1.0e5
        assert math.hypot(float(f_closed[7]), float(f_closed[8])) < 1e-6
        assert ops.analyze(1) == 0
        f_stick = ops.eleResponse(1, "forces")
        assert float(f_stick[7]) == pytest.approx(k_stick * 1.0e-5, rel=1e-3)
        assert abs(float(f_stick[8])) < 1e-6
    finally:
        ops.wipe()


def test_p3_3d_compression_initial_slope_zero_jump_and_inconsistent_refusal():
    """Round 20 P3 (3D): Sargin ascending compression matches initial modulus E,
    reaches peak fc at eps_c0, unloads continuously with slope <= E (zero stress
    jump), reloads onto the envelope, and refuses inconsistent concrete (E*eps_c0 < fc)."""
    L, h, t = 0.2, 0.2, 0.1
    area = h * t
    eps_c0 = 0.002

    def _run_path(E, fc, strains):
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.node(1, 0.0, 0.0, 0.0)
        ops.node(2, L, 0.0, 0.0)
        ops.fix(1, 1, 1, 1, 1, 1, 1)
        ops.fix(2, 0, 1, 1, 1, 1, 1)
        ops.element(
            "LadrunoAEMInterface3D", 1, 1, 2,
            0.5 * L, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0,
            h, t, 4, 4,
            "-E", E, "-G", 0.4 * E,
            "-concrete", 2.5e6, fc, eps_c0, 0.006, 2.0e6, 0.7, 0.25, 0.10, 0.002,
            "-gf", 2.5e6, 100.0,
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
            stresses.append(-float(ops.eleResponse(1, "forces")[6]) / area)
        return stresses

    try:
        cases = [
            (25.0e9, 30.0e6),
            (33.2e9, 50.0e6),
            (35.0e9, 30.0e6),
            (30.0e9, 30.0e6),
            (25.0e9, 50.0e6),
        ]
        de = 1.0e-7
        for E, fc in cases:
            s_env = _run_path(E, fc, [1.0e-7, 1.0e-3, eps_c0, 4.0e-3])
            assert s_env[0] / 1.0e-7 == pytest.approx(E, rel=1e-2)
            assert s_env[2] == pytest.approx(fc, rel=1e-6)
            assert s_env[1] < s_env[2] > s_env[3]

            for e0 in (2.0e-4, 1.0e-3, 3.0e-3):
                a, b, c = _run_path(E, fc, [e0, e0 - de, e0])
                assert 0.0 <= a - b <= 1.05 * E * de, f"E={E}, fc={fc}, e0={e0}: jump {a}->{b}"
                assert c == pytest.approx(a, rel=1e-9, abs=1.0)

        # Inconsistent concrete: E * eps_c0 = 30 MPa < fc = 50 MPa -> refused
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.node(1, 0.0, 0.0, 0.0)
        ops.node(2, L, 0.0, 0.0)
        with pytest.raises(ops.OpenSeesError):
            ops.element(
                "LadrunoAEMInterface3D", 1, 1, 2,
                0.5 * L, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0,
                h, t, 4, 4,
                "-E", 15.0e9, "-G", 6.0e9,
                "-concrete", 2.5e6, 50.0e6, eps_c0, 0.006, 2.0e6, 0.7, 0.25, 0.10, 0.002,
            )
    finally:
        ops.wipe()


def test_p5_3d_grid_shear_doubles_stiffness_and_keeps_friction_limit():
    """Round 20 P5 (3D): -gridShear doubles shear stiffness in both tangent
    directions (t1, t2) to 2*G*A/L while keeping closed-crack sliding force
    at mu*N and exact cyclic hysteresis work."""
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
        # 1. Elastic shear stiffness in both y (t1) and z (t2) is 2*G*A/L
        for dof, f_idx in ((2, 7), (3, 8)):
            ops.wipe()
            ops.model("basic", "-ndm", 3, "-ndf", 6)
            ops.node(1, 0.0, 0.0, 0.0)
            ops.node(2, L, 0.0, 0.0)
            ops.fix(1, 1, 1, 1, 1, 1, 1)
            ops.fix(2, 1, 0 if dof == 2 else 1, 0 if dof == 3 else 1, 1, 1, 1)
            ops.element(
                "LadrunoAEMInterface3D", 1, 1, 2,
                0.5 * L, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0,
                h, t, 4, 4, "-E", E, "-G", G, "-gridShear",
            )
            ops.timeSeries("Path", 1, "-dt", 1.0, "-values", 0.0, 1.0e-7, 1.0e-7)
            ops.pattern("Plain", 1, 1)
            ops.sp(2, dof, 1.0)
            _static()
            assert ops.analyze(1) == 0
            assert float(ops.eleResponse(1, "forces")[f_idx]) / 1.0e-7 == pytest.approx(
                k_stick_2g, rel=1e-4
            )

        # 2. Closed-crack 3D cyclic Coulomb loop: stick slope 2*G*A/L, sliding limit mu*N
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.node(1, 0.0, 0.0, 0.0)
        ops.node(2, L, 0.0, 0.0)
        ops.fix(1, 1, 1, 1, 1, 1, 1)
        ops.fix(2, 0, 0, 0, 1, 1, 1)
        ops.element(
            "LadrunoAEMInterface3D", 1, 1, 2,
            0.5 * L, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0,
            h, t, 4, 4,
            "-E", E, "-G", G,
            "-concrete", 2.5e6, 30.0e6, 0.002, 0.006, 2.0e6, mu, 0.0, 0.10, 0.002,
            "-gf", 2.5e6, 100.0,
            "-gridShear",
        )
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(2, -N_comp, 0.0, 0.0, 0.0, 0.0, 0.0)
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
            v.append(float(ops.eleResponse(1, "forces")[7]))
        v = np.array(v)
        u, f = path[n - 1:], v[n - 1:]
        k_mid = int(np.argmin(np.abs(path[n:3 * n] - 1.0e-3))) + n
        assert v[n - 1] == pytest.approx(mu_N, rel=1e-3)
        assert v[k_mid] == pytest.approx(-mu_N, rel=1e-3)
        assert (f[0] - f[1]) / (u[0] - u[1]) == pytest.approx(k_stick_2g, rel=1e-2)
        work = float(np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(u)))
        assert work == pytest.approx(4.0 * mu_N * (amp - mu_N / k_stick_2g), rel=2e-2)
    finally:
        ops.wipe()


def test_p5_3d_grid_shear_cfl_and_restart_no_double_scaling(tmp_path):
    """Round 20 P5 (3D): explicit dt_cr stays <= exact 2G limit, and double
    save/restore round-trip preserves exact 2G stick stiffness without doubling
    G twice."""
    L, h, t = 0.5, 0.4, 0.25
    area = h * t
    E, G = 30.0e9, 12.0e9
    k_s_2g = 2.0 * G * area / L

    try:
        # 1. Explicit dt_cr on shear-governed 3D face matches exact 2G limit
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.node(1, 0.0, 0.0, 0.0)
        ops.node(2, L, 0.0, 0.0)
        ops.fix(1, 1, 1, 1, 1, 1, 1)
        ops.fix(2, 1, 0, 1, 1, 1, 1)
        m_y = 200.0
        ops.mass(2, 0.0, m_y, 0.0, 0.0, 0.0, 0.0)
        ops.element(
            "LadrunoAEMInterface3D", 1, 1, 2,
            0.5 * L, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0,
            h, t, 4, 4, "-E", E, "-G", G, "-gridShear",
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

        # 2. Save -> cold restore -> save -> cold restore: never doubles G twice
        def _static():
            ops.system("FullGeneral")
            ops.numberer("RCM")
            ops.constraints("Transformation")
            ops.test("NormDispIncr", 1.0e-12, 60)
            ops.algorithm("Newton")
            ops.integrator("LoadControl", 1.0)
            ops.analysis("Static")

        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.node(1, 0.0, 0.0, 0.0)
        ops.node(2, L, 0.0, 0.0)
        ops.fix(1, 1, 1, 1, 1, 1, 1)
        ops.fix(2, 0, 0, 1, 1, 1, 1)
        ops.element(
            "LadrunoAEMInterface3D", 1, 1, 2,
            0.5 * L, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0,
            h, t, 4, 4,
            "-E", E, "-G", G,
            "-concrete", 2.5e6, 30.0e6, 0.002, 0.006, 2.0e6, 0.7, 0.0, 0.10, 0.002,
            "-gf", 2.5e6, 100.0,
            "-gridShear",
        )
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(2, -600.0e3, 0.0, 0.0, 0.0, 0.0, 0.0)
        du = 1.0e-5
        path = [2.0e-3, 2.0e-3 - du, 2.0e-3 - 2.0 * du]
        ops.timeSeries("Path", 2, "-dt", 1.0, "-values", 0.0, *path, path[-1])
        ops.pattern("Plain", 2, 2)
        ops.sp(2, 2, 1.0)
        _static()

        assert ops.analyze(1) == 0
        f_peak = float(ops.eleResponse(1, "forces")[7])
        assert f_peak == pytest.approx(0.7 * 600.0e3, rel=1e-3)
        db1 = str(tmp_path / "p5_3d_rt1")
        ops.database("File", db1)
        ops.save(1)
        assert ops.analyze(1) == 0
        f_ref_1 = float(ops.eleResponse(1, "forces")[7])
        assert ops.analyze(1) == 0
        f_ref_2 = float(ops.eleResponse(1, "forces")[7])

        ops.wipe()
        ops.database("File", db1)
        ops.restore(1)
        _static()
        assert ops.analyze(1) == 0
        f_rt1 = float(ops.eleResponse(1, "forces")[7])
        assert f_rt1 == pytest.approx(f_ref_1, rel=1e-12, abs=1e-6)
        assert (f_peak - f_rt1) / du == pytest.approx(k_s_2g, rel=1e-2)

        ops.save(2)
        ops.wipe()
        ops.database("File", db1)
        ops.restore(2)
        _static()
        assert ops.analyze(1) == 0
        f_rt2 = float(ops.eleResponse(1, "forces")[7])
        assert f_rt2 == pytest.approx(f_ref_2, rel=1e-12, abs=1e-6)
        assert (f_rt1 - f_rt2) / du == pytest.approx(k_s_2g, rel=1e-2)
    finally:
        ops.wipe()


def test_p5_3d_concrete_grid_shear_uncracked_cohesion_second_dir_and_post_sep():
    """Round 20 P5 (3D concrete mutation coverage):
      1. Uncracked concrete shear stiffness is 2*G*A/L along both y (t1) and z (t2).
      2. Uncracked concrete cohesive shear strength stays tau0*A along both y and z.
      3. Cracked-closed stick slope after sliding along z (second return-map
         direction) is 2*G*A/L with sliding limit mu*N.
      4. Closed-contact friction slope after full separation (emitCutConcrete)
         is 2*G*A/L."""
    L, h, t = 0.8, 0.4, 0.25
    area = h * t
    E, G = 30.0e9, 12.0e9
    tau0, mu, N_comp = 2.0e6, 0.7, 600.0e3
    k_s_2g = 2.0 * G * area / L

    def _static():
        ops.system("FullGeneral")
        ops.numberer("RCM")
        ops.constraints("Transformation")
        ops.test("NormDispIncr", 1.0e-12, 60)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0)
        ops.analysis("Static")

    def _pair_conc():
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.node(1, 0.0, 0.0, 0.0)
        ops.node(2, L, 0.0, 0.0)
        ops.fix(1, 1, 1, 1, 1, 1, 1)
        ops.fix(2, 0, 0, 0, 1, 1, 1)
        ops.element(
            "LadrunoAEMInterface3D", 1, 1, 2,
            0.5 * L, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0,
            h, t, 4, 4,
            "-E", E, "-G", G,
            "-concrete", 2.5e6, 30.0e6, 0.002, 0.006, tau0, mu, 0.0, 0.10, 0.002,
            "-gf", 2.5e6, 100.0,
            "-gridShear",
        )

    try:
        # 1. Uncracked concrete shear slope = 2*G*A/L along both y (dof 2) and z (dof 3)
        for dof, f_idx in ((2, 7), (3, 8)):
            _pair_conc()
            ops.timeSeries("Constant", 1)
            ops.pattern("Plain", 1, 1)
            ops.load(2, -N_comp, 0.0, 0.0, 0.0, 0.0, 0.0)
            ops.timeSeries("Path", 2, "-dt", 1.0, "-values", 0.0, 1.0e-6, 1.0e-6)
            ops.pattern("Plain", 2, 2)
            ops.sp(2, dof, 1.0)
            _static()
            assert ops.analyze(1) == 0
            assert float(ops.eleResponse(1, "forces")[f_idx]) / 1.0e-6 == pytest.approx(
                k_s_2g, rel=1e-6
            )

        # 2. Uncracked concrete cohesive strength stays tau0*A at sig = 0 along y and z
        du_cr = tau0 * L / (2.0 * G)
        for dof, f_idx in ((2, 7), (3, 8)):
            ops.wipe()
            ops.model("basic", "-ndm", 3, "-ndf", 6)
            ops.node(1, 0.0, 0.0, 0.0)
            ops.node(2, L, 0.0, 0.0)
            ops.fix(1, 1, 1, 1, 1, 1, 1)
            ops.fix(2, 1, 0 if dof == 2 else 1, 0 if dof == 3 else 1, 1, 1, 1)
            ops.element(
                "LadrunoAEMInterface3D", 1, 1, 2,
                0.5 * L, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0,
                h, t, 4, 4,
                "-E", E, "-G", G,
                "-concrete", 2.5e6, 30.0e6, 0.002, 0.006, tau0, mu, 0.0, 0.10, 0.002,
                "-gf", 2.5e6, 100.0,
                "-gridShear",
            )
            ops.timeSeries("Path", 1, "-dt", 1.0, "-values", 0.0, 0.95 * du_cr, 1.05 * du_cr, 1.05 * du_cr)
            ops.pattern("Plain", 1, 1)
            ops.sp(2, dof, 1.0)
            _static()
            assert ops.analyze(1) == 0
            assert float(ops.eleResponse(1, "damage")[0]) == pytest.approx(0.0)
            assert float(ops.eleResponse(1, "forces")[f_idx]) == pytest.approx(
                0.95 * tau0 * area, rel=1e-6
            )
            assert ops.analyze(1) == 0
            assert float(ops.eleResponse(1, "damage")[0]) == pytest.approx(1.0)

        # 3. Cracked-closed stick slope = 2*G*A/L after sliding along z (second direction)
        _pair_conc()
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(2, -N_comp, 0.0, 0.0, 0.0, 0.0, 0.0)
        p_z = [2.5e-3, 2.5e-3 - 1.0e-5]
        ops.timeSeries("Path", 2, "-dt", 1.0, "-values", 0.0, 0.0, 0.0, 0.0)
        ops.pattern("Plain", 2, 2)
        ops.sp(2, 2, 1.0)
        ops.timeSeries("Path", 3, "-dt", 1.0, "-values", 0.0, *p_z, p_z[-1])
        ops.pattern("Plain", 3, 3)
        ops.sp(2, 3, 1.0)
        _static()
        v_z = []
        for _ in p_z:
            assert ops.analyze(1) == 0
            v_z.append(float(ops.eleResponse(1, "forces")[8]))
        assert v_z[0] == pytest.approx(mu * N_comp, rel=1e-3)
        assert (v_z[0] - v_z[1]) / 1.0e-5 == pytest.approx(k_s_2g, rel=1e-2)

        # 4. Closed-contact friction with memory after full separation (#1477/#1467):
        # Slip goes 2.5 mm -> 90 mm (cut) -> 0.01 mm (reversing slides at -mu*N = -420 kN)
        # -> 0.02 mm (re-reversing sticks with slope 2*G*A/L = 3.0e9 N/m).
        _pair_conc()
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(2, -N_comp, 0.0, 0.0, 0.0, 0.0, 0.0)
        p_sep = [2.5e-3, 0.09, 1.0e-5, 2.0e-5]
        ops.timeSeries("Path", 2, "-dt", 1.0, "-values", 0.0, *p_sep, p_sep[-1])
        ops.pattern("Plain", 2, 2)
        ops.sp(2, 2, 1.0)
        ops.timeSeries("Path", 3, "-dt", 1.0, "-values", 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
        ops.pattern("Plain", 3, 3)
        ops.sp(2, 3, 1.0)
        _static()
        v_sep = []
        for _ in p_sep:
            assert ops.analyze(1) == 0
            v_sep.append(float(ops.eleResponse(1, "forces")[7]))
        assert float(ops.eleResponse(1, "separated")[0]) == pytest.approx(1.0)
        assert v_sep[2] == pytest.approx(-mu * N_comp, rel=1e-3)
        assert (v_sep[3] - v_sep[2]) / 1.0e-5 == pytest.approx(k_s_2g, rel=1e-3)
    finally:
        ops.wipe()


def test_p5_3d_newton_tangent_free_shear_dof_uncracked_and_stick():
    """Consistent 3D shear tangent check: 3-node 3D chain with a free shear DOF
    between a concrete -gridShear face and an elastic face must converge in
    <= 3 Newton iterations both uncracked and in closed-crack stick."""
    # P4a: shorter blocks L=0.15 m (< 0.192 m series snap-back threshold) keep 2-block chain monotonic
    L, h, t = 0.15, 0.4, 0.25
    E, G = 30.0e9, 12.0e9
    N_comp = 600.0e3
    try:
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        for k in range(3):
            ops.node(k + 1, k * L, 0.0, 0.0)
        ops.fix(1, 1, 1, 1, 1, 1, 1)
        ops.fix(2, 0, 0, 1, 1, 1, 1)
        ops.fix(3, 0, 0, 1, 1, 1, 1)
        ops.element(
            "LadrunoAEMInterface3D", 1, 1, 2,
            0.5 * L, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0,
            h, t, 4, 4,
            "-E", E, "-G", G,
            "-concrete", 2.5e6, 30.0e6, 0.002, 0.006, 2.0e6, 0.7, 0.0, 0.10, 0.002,
            "-gf", 2.5e6, 100.0,
            "-gridShear",
        )
        ops.element(
            "LadrunoAEMInterface3D", 2, 2, 3,
            1.5 * L, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0,
            h, t, 4, 4,
            "-E", E, "-G", G,
        )
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(3, -N_comp, 0.0, 0.0, 0.0, 0.0, 0.0)

        up = np.linspace(0.0, 2.5e-3, 251)[1:]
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
        assert max(iters[1:10]) <= 3, f"3D -gridShear uncracked Newton iters={iters[:10]}"
        assert max(iters[-10:]) <= 3, f"3D -gridShear stick Newton iters={iters[-10:]}"
    finally:
        ops.wipe()


@pytest.mark.parametrize("is_concrete", [True, False])
def test_p5_3d_recorder_force_equals_nodal_force(tmp_path, is_concrete):
    """Recorded 3D ON_AEM_INTERFACES/FORCE from `recorder ladruno` with
    -gridShear must equal the nodal shear force (no double-scaling) for both
    concrete and elastic faces."""
    import h5py
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import aem_contracts as ac

    L, h, t = 0.8, 0.4, 0.25
    area = h * t
    E, G = 30.0e9, 12.0e9
    du = 1.0e-5

    m_path = tmp_path / f"model3d_{int(is_concrete)}.aem.h5"
    r_path = tmp_path / f"rec3d_{int(is_concrete)}.ladruno"
    ac.write_valid_aem_model(m_path, ndm=3, block_ids=[1, 2], include_rebars=False)
    with h5py.File(m_path, "r+") as hf:
        target_c = np.array([[0.0, 0.0, 0.0], [L, 0.0, 0.0]], dtype="<f8")
        hf["BLOCKS/VERTICES"][...] += np.repeat(target_c - hf["BLOCKS/CENTROID"][...], 8, axis=0)
        hf["BLOCKS/CENTROID"][...] = target_c

    try:
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.node(1, 0.0, 0.0, 0.0)
        ops.node(2, L, 0.0, 0.0)
        ops.fix(1, 1, 1, 1, 1, 1, 1)
        ops.fix(2, 0, 0, 0, 1, 1, 1)
        conc = (
            [
                "-concrete", 2.5e6, 30.0e6, 0.002, 0.006, 2.0e6, 0.7, 0.0, 0.10, 0.002,
                "-gf", 2.5e6, 100.0,
            ]
            if is_concrete
            else []
        )
        ops.element(
            "LadrunoAEMInterface3D", 1, 1, 2,
            0.5 * L, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0,
            h, t, 4, 4, "-E", E, "-G", G, *conc, "-gridShear",
        )
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(2, -600.0e3, 0.0, 0.0, 0.0, 0.0, 0.0)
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

        ops.recorder("ladruno", str(r_path), "-N", "displacement", "-aemModel", str(m_path))
        assert ops.analyze(1) == 0
        f_nodal = float(ops.eleResponse(1, "forces")[7])
        ops.wipe()

        forces = []
        with h5py.File(r_path, "r") as hf:
            hf.visititems(lambda n, o: forces.append(o[...]) if n.endswith("INTERFACES/FORCE") else None)
        assert len(forces) == 1, "ON_AEM_INTERFACES/FORCE dataset not found"
        v_rec = float(forces[0][-1, 0, 1])

        assert f_nodal == pytest.approx(2.0 * G * area / L * du, rel=1e-6)
        assert abs(v_rec) == pytest.approx(abs(f_nodal), rel=1e-9)
    finally:
        ops.wipe()


# ---------------------------------------------------------------------------
# Round 20 P4a: 3D shear fracture softening with -gf and optional -gfII
# ---------------------------------------------------------------------------


class _P4aRefFace3D:
    """Reference 3D P4a law matching corrected p4a_law.py (2-vector shear ds in face plane)."""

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
        ds = np.asarray(ds, dtype=float)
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


def _run_3d_single_face_path(
    L, dn_hist, ds1_hist, ds2_hist, *,
    E=30.0e9, G=12.0e9, ft=3.0e6, fc=90.0e6, eps_c0=3.0e-3, eps_cu=0.02,
    tau0=3.0e6, mu=0.7, res=0.25, eps_sep=0.5, Gf=200.0, GfII=None,
    grid_shear=False, w1=0.4, w2=0.25,
):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0)
    ops.node(2, L, 0.0, 0.0)
    ops.fix(1, 1, 1, 1, 1, 1, 1)
    ops.fix(2, 0, 0, 0, 1, 1, 1)
    extra = []
    if Gf is not None:
        extra += ["-gf", ft, Gf]
    if GfII is not None:
        extra += ["-gfII", GfII]
    if grid_shear:
        extra.append("-gridShear")
    ops.element(
        "LadrunoAEMInterface3D", 1, 1, 2,
        0.5 * L, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0,
        w1, w2, 1, 1, "-E", E, "-G", G,
        "-concrete", ft, fc, eps_c0, eps_cu, tau0, mu, res, eps_sep, 0.002,
        *extra,
    )
    ops.timeSeries("Path", 1, "-dt", 1.0, "-values", 0.0, *[float(v) for v in dn_hist], float(dn_hist[-1]))
    ops.timeSeries("Path", 2, "-dt", 1.0, "-values", 0.0, *[float(v) for v in ds1_hist], float(ds1_hist[-1]))
    ops.timeSeries("Path", 3, "-dt", 1.0, "-values", 0.0, *[float(v) for v in ds2_hist], float(ds2_hist[-1]))
    ops.pattern("Plain", 1, 1)
    ops.sp(2, 1, 1.0)
    ops.pattern("Plain", 2, 2)
    ops.sp(2, 2, 1.0)
    ops.pattern("Plain", 3, 3)
    ops.sp(2, 3, 1.0)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Transformation")
    ops.test("NormDispIncr", 1.0e-12, 20)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")

    area = w1 * w2
    sigs, t1s, t2s = [], [], []
    for _ in range(len(dn_hist)):
        assert ops.analyze(1) == 0
        f = ops.eleResponse(1, "forces")
        sigs.append(float(f[6]) / area)
        t1s.append(float(f[7]) / area)
        t2s.append(float(f[8]) / area)
    ops.wipe()
    return np.asarray(sigs, float), np.asarray(t1s, float), np.asarray(t2s, float)


@pytest.mark.parametrize("grid_shear", [False, True])
def test_p4a_3d_shear_work_and_gfii(grid_shear):
    """P4a step 3 (3D): mesh-objective shear work = G_f +- 5% for L=0.05..0.4 m
    (along t1, t2, and 45 deg in the face plane), G_fII +- 5% with -gfII,
    -gfII==G_f unchanged, pure tension unchanged, and compressed shear work."""
    E, G, ft, tau0, mu, res, Gf = 30.0e9, 12.0e9, 3.0e6, 3.0e6, 0.7, 0.25, 200.0
    Gs = (2.0 if grid_shear else 1.0) * G

    # 1. Pure shear across L=0.05..0.4 m along t1, t2, and 45 deg
    for L, ang in [(0.05, 0.0), (0.1, 0.5 * math.pi), (0.2, 0.25 * math.pi), (0.4, 0.25 * math.pi)]:
        s = np.linspace(0.0, 2.5e-3, 1000)[1:]
        c, sn = math.cos(ang), math.sin(ang)
        _, t1, t2 = _run_3d_single_face_path(L, np.zeros_like(s), s * c, s * sn, Gf=Gf, grid_shear=grid_shear)
        t_proj = t1 * c + t2 * sn
        s_f = np.r_[0.0, s]
        t_f = np.r_[0.0, t_proj]
        W = float(np.sum(0.5 * (t_f[1:] + t_f[:-1]) * np.diff(s_f)))
        assert W == pytest.approx(Gf, rel=0.05), f"3D L={L} ang={ang} gs={grid_shear}: W={W}"

    # 2. -gfII 600 vs default Gf=200 and -gfII == Gf equivalence
    s_hi = np.linspace(0.0, 6.0e-3, 1200)[1:]
    _, t1_g2, t2_g2 = _run_3d_single_face_path(0.1, np.zeros_like(s_hi), s_hi, np.zeros_like(s_hi), Gf=Gf, GfII=600.0, grid_shear=grid_shear)
    W_g2 = float(np.sum(0.5 * (np.r_[0.0, t1_g2][1:] + np.r_[0.0, t1_g2][:-1]) * np.diff(np.r_[0.0, s_hi])))
    assert W_g2 == pytest.approx(600.0, rel=0.05)

    s_eq = np.linspace(0.0, 1.0e-3, 150)[1:]
    a0 = _run_3d_single_face_path(0.1, np.zeros_like(s_eq), 0.6 * s_eq, 0.8 * s_eq, Gf=Gf, grid_shear=grid_shear)
    a1 = _run_3d_single_face_path(0.1, np.zeros_like(s_eq), 0.6 * s_eq, 0.8 * s_eq, Gf=Gf, GfII=Gf, grid_shear=grid_shear)
    for x0, x1 in zip(a0, a1):
        assert np.max(np.abs(x0 - x1)) == 0.0

    # 3. Compressed 3D diagonal shear work above friction = G_fII * c0 / ft +- 5%
    c0 = (1.0 - res) * tau0
    p_comp = 5.0e6
    L = 0.1
    s_c = np.linspace(0.0, 3.0e-3, 1001)[1:]
    dn_c = np.full_like(s_c, -p_comp * L / E)
    c45 = math.sqrt(0.5)
    sig_c, t1_c, t2_c = _run_3d_single_face_path(L, dn_c, s_c * c45, s_c * c45, Gf=Gf, GfII=300.0, grid_shear=grid_shear)
    assert np.allclose(sig_c, -p_comp, rtol=1e-12)
    tp = t1_c * c45 + t2_c * c45
    W = float(np.sum(0.5 * (np.r_[0.0, tp][1:] + np.r_[0.0, tp][:-1]) * np.diff(np.r_[0.0, s_c])))
    C = res * tau0 + mu * p_comp
    Ks = Gs / L
    W_above = W - C * s_c[-1] + C * C / (2.0 * Ks)
    assert W_above == pytest.approx(300.0 * c0 / ft, rel=0.05)


@pytest.mark.parametrize("grid_shear", [False, True])
def test_p4a_3d_reference_parity_and_energy(grid_shear):
    """P4a (3D): exact force parity (< 1e-9 ft) against 3D p4a_law.py on
    non-proportional 3D open/close/2D-slide/pressure paths and zero energy creation."""
    E, G, ft, tau0, mu, res, Gf, GfII = 30.0e9, 12.0e9, 3.0e6, 3.0e6, 0.7, 0.25, 200.0, 500.0
    L = 0.08
    Gs = (2.0 if grid_shear else 1.0) * G

    # 1a. Wild random 3D jumps: exact force parity < 1e-9 ft
    rng = np.random.default_rng(200 + int(grid_shear))
    n_pts = 140
    path = np.column_stack([
        rng.uniform(-30.0e6 * L / E, 6.0e-5, size=n_pts),
        rng.uniform(-1.8e-4, 1.8e-4, size=n_pts),
        rng.uniform(-1.8e-4, 1.8e-4, size=n_pts),
    ])
    path = np.vstack([path, [0.0, 0.0, 0.0]])
    sig_c, t1_c, t2_c = _run_3d_single_face_path(
        L, path[:, 0], path[:, 1], path[:, 2],
        E=E, G=G, ft=ft, fc=90.0e6, eps_c0=90.0e6 / E,
        tau0=tau0, mu=mu, res=res, Gf=Gf, GfII=GfII, grid_shear=grid_shear,
    )
    ref = _P4aRefFace3D(L, E=E, Gs=Gs, ft=ft, tau0=tau0, mu=mu, res=res, Gf=Gf, GfII=GfII)
    for row, sc, tc1, tc2 in zip(path, sig_c, t1_c, t2_c):
        sr, tr_vec, _ = ref(row[0], row[1:])
        assert abs(sc - sr) <= 1.0e-9 * ft
        assert abs(tc1 - tr_vec[0]) <= 1.0e-9 * ft
        assert abs(tc2 - tr_vec[1]) <= 1.0e-9 * ft

    # 1b. Smooth subdivided random closed 3D path: zero energy creation
    wp = [(0.0, 0.0, 0.0)]
    for _ in range(10):
        wp.append((
            float(rng.uniform(-25.0e6 * L / E, 5.0e-5)),
            float(rng.uniform(-1.2e-4, 1.2e-4)),
            float(rng.uniform(-1.2e-4, 1.2e-4)),
        ))
    wp.append((0.0, 0.0, 0.0))
    smooth = np.vstack([np.linspace(a, b_pt, 25)[1:] for a, b_pt in zip(wp[:-1], wp[1:])])
    s_sm, t1_sm, t2_sm = _run_3d_single_face_path(
        L, smooth[:, 0], smooth[:, 1], smooth[:, 2],
        E=E, G=G, ft=ft, fc=90.0e6, eps_c0=90.0e6 / E,
        tau0=tau0, mu=mu, res=res, Gf=Gf, GfII=GfII, grid_shear=grid_shear,
    )
    ref_sm = _P4aRefFace3D(L, E=E, Gs=Gs, ft=ft, tau0=tau0, mu=mu, res=res, Gf=Gf, GfII=GfII)
    W_closed = 0.0
    prev_p = np.zeros(3)
    prev_t = np.zeros(3)
    prev_psi = 0.0
    D_run = 0.0
    for row, sc, tc1, tc2 in zip(smooth, s_sm, t1_sm, t2_sm):
        sr, tr_vec, info = ref_sm(row[0], row[1:])
        assert abs(sc - sr) <= 1.0e-9 * ft
        assert abs(tc1 - tr_vec[0]) <= 1.0e-9 * ft
        assert abs(tc2 - tr_vec[1]) <= 1.0e-9 * ft
        t_cur = np.array([sc, tc1, tc2])
        dW = float(0.5 * (t_cur + prev_t) @ (row - prev_p))
        W_closed += dW
        D_run += dW - (info["psi"] - prev_psi)
        assert D_run >= -1.0e-2
        prev_p, prev_t, prev_psi = row, t_cur, info["psi"]
    assert W_closed > 0.0

    # Opening in 1 step equals opening in 200 steps in 3D (2-vector shear)
    dn_pre, d1_pre, d2_pre = -10.0e6 * L / E, 9.0e-5, 7.0e-5
    dn_end = 2.0e-5
    s1, t1_1, t2_1 = _run_3d_single_face_path(
        L, [dn_pre, dn_end], [d1_pre, d1_pre], [d2_pre, d2_pre],
        E=E, G=G, ft=ft, fc=90.0e6, eps_c0=90.0e6 / E,
        tau0=tau0, mu=mu, res=res, Gf=Gf, GfII=GfII, grid_shear=grid_shear,
    )
    dn_200 = np.r_[dn_pre, np.linspace(dn_pre, dn_end, 201)[1:]]
    s200, t1_200, t2_200 = _run_3d_single_face_path(
        L, dn_200, np.full_like(dn_200, d1_pre), np.full_like(dn_200, d2_pre),
        E=E, G=G, ft=ft, fc=90.0e6, eps_c0=90.0e6 / E,
        tau0=tau0, mu=mu, res=res, Gf=Gf, GfII=GfII, grid_shear=grid_shear,
    )
    assert abs(s1[-1] - s200[-1]) <= 1.0e-8 * ft
    assert abs(t1_1[-1] - t1_200[-1]) <= 1.0e-8 * ft
    assert abs(t2_1[-1] - t2_200[-1]) <= 1.0e-8 * ft


def test_p4a_3d_consistent_tangent_fd_and_newton():
    """P4a (3D): full 3x3 local consistent tangent (opening + 2D shear coupling,
    closing step, and closed 2D radial slip with cohesion+friction softening)
    matches finite differences (< 1e-5 rel) and converges Newton in <= 3 iters."""
    L, w1, w2 = 0.1, 0.4, 0.25
    E, G, ft, tau0, mu, res, Gf, GfII = 30.0e9, 12.0e9, 3.0e6, 3.0e6, 0.7, 0.25, 200.0, 500.0

    def _fd_vs_penalty_3d(prefix, probe):
        eps_fd = 1.0e-9
        pen = 1.0e14

        def _eval(u_pref, p):
            ops.wipe()
            ops.model("basic", "-ndm", 3, "-ndf", 6)
            ops.node(1, 0.0, 0.0, 0.0)
            ops.node(2, L, 0.0, 0.0)
            ops.fix(1, 1, 1, 1, 1, 1, 1)
            ops.fix(2, 0, 0, 0, 1, 1, 1)
            ops.element(
                "LadrunoAEMInterface3D", 1, 1, 2,
                0.5 * L, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0,
                w1, w2, 1, 1, "-E", E, "-G", G,
                "-concrete", ft, 90.0e6, 90.0e6 / E, 0.02, tau0, mu, res, 0.5, 0.002,
                "-gf", ft, Gf, "-gfII", GfII,
            )
            pts = u_pref + [p]
            for k in range(3):
                vals = [0.0] + [float(q[k]) for q in pts] + [float(pts[-1][k])]
                ops.timeSeries("Path", k + 1, "-dt", 1.0, "-values", *vals)
                ops.pattern("Plain", k + 1, k + 1)
                ops.sp(2, k + 1, 1.0)
            ops.system("FullGeneral")
            ops.numberer("Plain")
            ops.constraints("Transformation")
            ops.test("NormDispIncr", 1.0e-12, 20)
            ops.algorithm("Newton")
            ops.integrator("LoadControl", 1.0)
            ops.analysis("Static")
            for _ in pts:
                assert ops.analyze(1) == 0
            f = ops.eleResponse(1, "forces")
            return np.array([float(f[6]), float(f[7]), float(f[8])], dtype=float)

        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.node(1, 0.0, 0.0, 0.0)
        ops.node(2, L, 0.0, 0.0)
        ops.fix(1, 1, 1, 1, 1, 1, 1)
        ops.fix(2, 0, 0, 0, 1, 1, 1)
        ops.element(
            "LadrunoAEMInterface3D", 1, 1, 2,
            0.5 * L, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0,
            w1, w2, 1, 1, "-E", E, "-G", G,
            "-concrete", ft, 90.0e6, 90.0e6 / E, 0.02, tau0, mu, res, 0.5, 0.002,
            "-gf", ft, Gf, "-gfII", GfII,
        )
        pts = prefix + [probe]
        for k in range(3):
            vals = [0.0] + [float(q[k]) for q in pts] + [float(pts[-1][k])]
            ops.timeSeries("Path", k + 1, "-dt", 1.0, "-values", *vals)
            ops.pattern("Plain", k + 1, k + 1)
            ops.sp(2, k + 1, 1.0)
        ops.system("FullGeneral")
        ops.numberer("Plain")
        ops.constraints("Penalty", pen, pen)
        ops.test("NormDispIncr", 1.0e-14, 20)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0)
        ops.analysis("Static")
        u_pref_act = []
        for _ in range(len(prefix)):
            assert ops.analyze(1) == 0
            u_pref_act.append((
                float(ops.nodeDisp(2, 1)) - float(ops.nodeDisp(1, 1)),
                float(ops.nodeDisp(2, 2)) - float(ops.nodeDisp(1, 2)),
                float(ops.nodeDisp(2, 3)) - float(ops.nodeDisp(1, 3)),
            ))
        assert ops.analyze(1) == 0
        u_act = (
            float(ops.nodeDisp(2, 1)) - float(ops.nodeDisp(1, 1)),
            float(ops.nodeDisp(2, 2)) - float(ops.nodeDisp(1, 2)),
            float(ops.nodeDisp(2, 3)) - float(ops.nodeDisp(1, 3)),
        )
        # FullGenLinSOE stores A in column-major (Fortran) order
        A12 = np.asarray(ops.printA("-ret"), dtype=float).reshape(12, 12, order="F")
        J_ana = A12[6:9, 6:9] - np.diag([pen, pen, pen])
        ops.wipe()

        cols = []
        for d in range(3):
            p_p = list(u_act)
            p_m = list(u_act)
            p_p[d] += eps_fd
            p_m[d] -= eps_fd
            cols.append((_eval(u_pref_act, tuple(p_p)) - _eval(u_pref_act, tuple(p_m))) / (2.0 * eps_fd))
        J_fd = np.column_stack(cols)
        ops.wipe()
        return J_fd, J_ana

    try:
        cases = [
            # Step that cracks open (whole -> open crack!)
            ([], (1.5e-5, 2.0e-5, 1.5e-5)),
            # Step that cracks closed (whole -> closed crack!)
            ([], (-2.0e-5, 6.0e-5, 5.0e-5)),
            # Open active 3D softening (coupled normal + 2D shear)
            ([(1.5e-5, 2.0e-5, 1.5e-5)], (2.5e-5, 3.5e-5, 2.5e-5)),
            # Open unloading
            ([(2.5e-5, 3.5e-5, 2.5e-5)], (1.2e-5, 1.5e-5, 1.0e-5)),
            # Closing step -> closed stick with payment
            ([(2.5e-5, 3.5e-5, 2.5e-5)], (-2.0e-5, 4.0e-5, 3.0e-5)),
            # Closing step -> closed active 2D slip with cohesion softening
            ([(2.5e-5, 3.5e-5, 2.5e-5)], (-1.0e-5, 1.8e-4, 1.2e-4)),
            # Opening step from closed whole -> open crack
            ([(-2.0e-5, 2.0e-5, 1.5e-5)], (2.0e-5, 3.0e-5, 2.5e-5)),
            # Opening step from closed cracked -> open with payment + softening
            ([(-2.0e-5, 6.0e-5, 5.0e-5)], (2.0e-5, 8.0e-5, 6.0e-5)),
            # Closed active 2D slip (different direction -> tests off-diag radial + softening)
            ([(-2.0e-5, 4.0e-5, 3.0e-5)], (-1.8e-5, 9.0e-5, 4.5e-5)),
        ]
        for idx, (prefix, probe) in enumerate(cases):
            J_fd, J_ana = _fd_vs_penalty_3d(prefix, probe)
            scale = max(float(np.max(np.abs(J_fd))), 1.0)
            err = float(np.max(np.abs(J_ana - J_fd))) / scale
            assert err < 1.0e-5, f"3D Case {idx} FD mismatch: err={err:.3e}\nFD=\n{J_fd}\nANA=\n{J_ana}"
    finally:
        ops.wipe()


def test_p4a_3d_edge_params_refusals_state_and_restart(tmp_path):
    """P4a (3D): edge params (tau0=0, mu=0, res=0/1), -gfII refusals, longest()
    build-time guard, STATE_CODE with remaining cohesion, and mid-softening restart."""
    L, w1, w2 = 0.1, 0.4, 0.25
    area = w1 * w2
    E, G, ft, tau0, mu, res, Gf, GfII = 30.0e9, 12.0e9, 3.0e6, 3.0e6, 0.7, 0.25, 200.0, 500.0
    conc = ["-concrete", ft, 90.0e6, 90.0e6 / E, 0.02, tau0, mu, res, 0.5, 0.002]

    # 1. Edge parameters finite and sensible (incl. tau0=0, G=0, res>1)
    dn_p = np.array([1.5e-5, -2.0e-5, -2.0e-5])
    d1_p = np.array([2.5e-5, 4.0e-5, 1.0e-4])
    d2_p = np.array([1.5e-5, 2.0e-5, 6.0e-5])
    for t0, m0, r0 in [
        (0.0, 0.7, 0.25),
        (3.0e6, 0.0, 0.25),
        (3.0e6, 0.7, 0.0),
        (3.0e6, 0.7, 1.0),
        (3.0e6, 0.7, 1.5),
    ]:
        s, t1, t2 = _run_3d_single_face_path(L, dn_p, d1_p, d2_p, tau0=t0, mu=m0, res=r0, Gf=Gf)
        assert np.all(np.isfinite(s)) and np.all(np.isfinite(t1)) and np.all(np.isfinite(t2))
    # tau0=0 and G=0 with -concrete -gf only check the Mode-I tension length limit,
    # and -gfII is accepted with no effect.
    s0, t10, t20 = _run_3d_single_face_path(0.8, [1.0e-4], [1.0e-4], [1.0e-4], G=0.0, tau0=3.0e6, Gf=Gf)
    s0_2, t10_2, t20_2 = _run_3d_single_face_path(0.8, [1.0e-4], [1.0e-4], [1.0e-4], G=0.0, tau0=3.0e6, Gf=Gf, GfII=600.0)
    assert np.all(np.isfinite(s0)) and t10[0] == 0.0 and t20[0] == 0.0
    assert s0_2[0] == s0[0] and t10_2[0] == 0.0 and t20_2[0] == 0.0
    s0, t10, t20 = _run_3d_single_face_path(0.8, [1.0e-4], [1.0e-4], [1.0e-4], tau0=0.0, Gf=Gf)
    s0_2, t10_2, t20_2 = _run_3d_single_face_path(0.8, [1.0e-4], [1.0e-4], [1.0e-4], tau0=0.0, Gf=Gf, GfII=600.0)
    assert np.all(np.isfinite(s0)) and t10[0] == 0.0 and t20[0] == 0.0
    assert s0_2[0] == s0[0] and t10_2[0] == 0.0 and t20_2[0] == 0.0

    # 2. -gfII refusals (incl. MAT3D_GF_TENSILE: -gf without -concrete!)
    bad_opts = [
        ["-gfII", 300.0],
        [*conc, "-gfII", 300.0],
        ["-gf", ft, Gf, "-gfII", 300.0],  # MAT3D_GF_TENSILE without -concrete!
        [*conc, "-gf", ft, Gf, "-gfII", 0.0],
        [*conc, "-gf", ft, Gf, "-gfII", -10.0],
        [*conc, "-gf", ft, Gf, "-gfII", float("nan")],
        [*conc, "-gf", ft, Gf, "-gfII", float("inf")],
    ]
    for opts in bad_opts:
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.node(1, 0.0, 0.0, 0.0)
        ops.node(2, L, 0.0, 0.0)
        with pytest.raises(ops.OpenSeesError):
            ops.element(
                "LadrunoAEMInterface3D", 1, 1, 2,
                0.5 * L, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0,
                w1, w2, 1, 1, "-E", E, "-G", G, *opts,
            )
    ops.wipe()

    # 3. longest() guard in 3D: L_bad = 0.55 m (> 0.5333 m shear limit, < 1.333 m Mode-I limit)
    L_bad = 0.55
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0)
    ops.node(2, L_bad, 0.0, 0.0)
    with pytest.raises(ops.OpenSeesError):
        ops.element(
            "LadrunoAEMInterface3D", 1, 1, 2,
            0.5 * L_bad, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0,
            w1, w2, 1, 1, "-E", E, "-G", G, *conc, "-gf", ft, Gf,
        )
    # Succeeds with -gfII 600 or -gridShear, AND MAT3D_GF_TENSILE (without -concrete) still uses Mode-I limit!
    ops.element(
        "LadrunoAEMInterface3D", 2, 1, 2,
        0.5 * L_bad, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0,
        w1, w2, 1, 1, "-E", E, "-G", G, *conc, "-gf", ft, Gf, "-gfII", 600.0,
    )
    ops.element(
        "LadrunoAEMInterface3D", 3, 1, 2,
        0.5 * L_bad, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0,
        w1, w2, 1, 1, "-E", E, "-G", G, *conc, "-gf", ft, Gf, "-gridShear",
    )
    ops.element(
        "LadrunoAEMInterface3D", 4, 1, 2,
        0.5 * L_bad, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0,
        w1, w2, 1, 1, "-E", E, "-G", G, "-gf", ft, Gf,
    )
    ops.wipe()

    # 3b. Review item 11(b): Mode-A 3D -gf without -concrete (MAT3D_GF_TENSILE) exact
    #     pre-P4a forces up to separation at sepJump
    L_t, w_t = 0.2, 0.2
    area_t = w_t * w_t
    E_t, G_t, ft_t, Gf_t = 25.0e9, 10.4e9, 2.5e6, 100.0
    wc_t = Gf_t / ft_t - 0.5 * (ft_t * L_t / E_t)  # 3.0e-5 m
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0)
    ops.node(2, L_t, 0.0, 0.0)
    ops.fix(1, 1, 1, 1, 1, 1, 1)
    ops.fix(2, 0, 0, 0, 1, 1, 1)
    ops.element(
        "LadrunoAEMInterface3D", 1, 1, 2,
        0.5 * L_t, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0,
        w_t, w_t, 1, 1, "-E", E_t, "-G", G_t, "-gf", ft_t, Gf_t, "-sepJump", 0.02,
    )
    dn_t = [1.0e-5, 2.0e-5 + wc_t, 2.1e-2]
    d1_t = [2.0e-5, 2.0e-5, 2.0e-5]
    d2_t = [1.0e-5, 1.0e-5, 1.0e-5]
    for k, arr in enumerate((dn_t, d1_t, d2_t)):
        ops.timeSeries("Path", k + 1, "-dt", 1.0, "-values", 0.0, *arr, arr[-1])
        ops.pattern("Plain", k + 1, k + 1)
        ops.sp(2, k + 1, 1.0)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Transformation")
    ops.test("NormDispIncr", 1.0e-12, 20)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    assert ops.analyze(1) == 0
    f1 = ops.eleResponse(1, "forces")
    assert float(f1[6]) == pytest.approx(E_t * (1.0e-5 / L_t) * area_t, rel=1e-12)
    assert float(f1[7]) == pytest.approx(G_t * (2.0e-5 / L_t) * area_t, rel=1e-12)
    assert float(f1[8]) == pytest.approx(G_t * (1.0e-5 / L_t) * area_t, rel=1e-12)
    assert float(ops.eleResponse(1, "separated")[0]) == 0.0
    assert ops.analyze(1) == 0
    f2 = ops.eleResponse(1, "forces")
    d_fac = math.exp(-1.0)
    assert float(f2[6]) == pytest.approx(ft_t * d_fac * area_t, rel=1e-12)
    assert float(f2[7]) == pytest.approx(d_fac * G_t * (2.0e-5 / L_t) * area_t, rel=1e-12)
    assert float(f2[8]) == pytest.approx(d_fac * G_t * (1.0e-5 / L_t) * area_t, rel=1e-12)
    assert float(ops.eleResponse(1, "separated")[0]) == 0.0
    assert ops.analyze(1) == 0
    f3 = ops.eleResponse(1, "forces")
    assert float(ops.eleResponse(1, "separated")[0]) == 1.0
    assert abs(float(f3[6])) < 1.0e-9 and abs(float(f3[7])) < 1.0e-9 and abs(float(f3[8])) < 1.0e-9
    ops.wipe()

    # 3c. Review item 11(c): STATE_CODE with remaining P4a cohesion via recorder ladruno
    import h5py
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import aem_contracts as ac

    c1_3d = tmp_path / "p4a_3d_state_model.aem.h5"
    r_3d = tmp_path / "p4a_3d_state.ladruno"
    ac.write_valid_aem_model(c1_3d, ndm=3, include_rebars=False, block_ids=[1, 2])
    with h5py.File(c1_3d, "r+") as hf:
        hf["BLOCKS/CENTROID"][...] = np.array([[0.0, 0.0, 0.0], [L, 0.0, 0.0]], dtype="<f8")
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0)
    ops.node(2, L, 0.0, 0.0)
    ops.fix(1, 1, 1, 1, 1, 1, 1)
    ops.fix(2, 0, 0, 0, 1, 1, 1)
    ops.element(
        "LadrunoAEMInterface3D", 1, 1, 2,
        0.5 * L, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0,
        w1, w2, 1, 1, "-E", E, "-G", G, *conc, "-gf", ft, Gf, "-gfII", GfII,
    )
    dn_sc = [1.15 * ft * L / E, -2.0e6 * L / E, -2.0e6 * L / E, -2.0e6 * L / E]
    d1_sc = [0.0, 2.2e-5, 9.0e-5, 5.0e-5]
    d2_sc = [0.0, 1.0e-5, 4.0e-5, 2.0e-5]
    for k, arr in enumerate((dn_sc, d1_sc, d2_sc)):
        ops.timeSeries("Path", k + 1, "-dt", 1.0, "-values", 0.0, *arr, arr[-1])
        ops.pattern("Plain", k + 1, k + 1)
        ops.sp(2, k + 1, 1.0)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Transformation")
    ops.test("NormDispIncr", 1.0e-12, 20)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    ops.recorder("ladruno", str(r_3d), "-aemModel", str(c1_3d), "-N", "displacement")
    nodal_f = []
    for _ in range(4):
        assert ops.analyze(1) == 0
        f = ops.eleResponse(1, "forces")
        nodal_f.append((float(f[6]), float(f[7]), float(f[8])))
    ops.wipe()
    with h5py.File(r_3d, "r") as hf:
        ri = hf["MODEL_STAGE[1]/RESULTS/ON_AEM_INTERFACES"]
        sc = ri["STATE_CODE"][:, 0]
        rec_f = ri["FORCE"][:, 0, :]
        assert int(sc[0]) == 1
        assert int(sc[1]) == 1, f"3D closed stick below remaining cohesion limit must be code 1, got {int(sc[1])}"
        assert int(sc[2]) == 2, f"3D closed slip at current cohesion limit must be code 2, got {int(sc[2])}"
        assert int(sc[3]) == 1, f"3D closed stick after slip reversal must be code 1, got {int(sc[3])}"
        for k in range(4):
            assert rec_f[k, 0] == pytest.approx(nodal_f[k][0], rel=1e-9)
            assert rec_f[k, 1] == pytest.approx(nodal_f[k][1], rel=1e-9)
            assert rec_f[k, 2] == pytest.approx(nodal_f[k][2], rel=1e-9)

    # 4. Mid-softening restart in 3D (2-vector shear + -gfII)
    dn_h = np.array([1.2e-5, 2.2e-5, -5.0e6 * L / E, -5.0e6 * L / E, 3.0e-5])
    d1_h = np.array([2.0e-5, 4.0e-5, 1.0e-4, 1.8e-4, 1.2e-4])
    d2_h = np.array([1.5e-5, 3.0e-5, 7.0e-5, 1.3e-4, 9.0e-5])
    s_full, t1_full, t2_full = _run_3d_single_face_path(
        L, dn_h, d1_h, d2_h, E=E, G=G, ft=ft, fc=90.0e6, eps_c0=90.0e6 / E,
        tau0=tau0, mu=mu, res=res, Gf=Gf, GfII=GfII,
    )

    db = str(tmp_path / "p4a_3d_db")
    try:
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.node(1, 0.0, 0.0, 0.0)
        ops.node(2, L, 0.0, 0.0)
        ops.fix(1, 1, 1, 1, 1, 1, 1)
        ops.fix(2, 0, 0, 0, 1, 1, 1)
        ops.element(
            "LadrunoAEMInterface3D", 1, 1, 2,
            0.5 * L, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0,
            w1, w2, 1, 1, "-E", E, "-G", G, *conc, "-gf", ft, Gf, "-gfII", GfII,
        )
        for k, arr in enumerate((dn_h, d1_h, d2_h)):
            ops.timeSeries("Path", k + 1, "-dt", 1.0, "-values", 0.0, *[float(v) for v in arr], float(arr[-1]))
            ops.pattern("Plain", k + 1, k + 1)
            ops.sp(2, k + 1, 1.0)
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

        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.database("File", db)
        ops.restore(1)
        ops.system("FullGeneral")
        ops.numberer("Plain")
        ops.constraints("Transformation")
        ops.test("NormDispIncr", 1.0e-12, 20)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0)
        ops.analysis("Static")
        for k in range(2, len(dn_h)):
            assert ops.analyze(1) == 0
            f = ops.eleResponse(1, "forces")
            assert float(f[6]) / area == pytest.approx(s_full[k], rel=1e-12, abs=1e-6)
            assert float(f[7]) / area == pytest.approx(t1_full[k], rel=1e-12, abs=1e-6)
            assert float(f[8]) / area == pytest.approx(t2_full[k], rel=1e-12, abs=1e-6)
    finally:
        ops.wipe()


def test_p4a_3d_newton_zero_normal_strain_single_step_scan():
    """Review item 10 (3D): simultaneous axial compression + biaxial shear cracking
    in one Newton step starting from eps == 0.0 (L=0.4 m, Gf=150) must converge
    across all 4 axial stress levels (0.1, 0.6, 3, 6 MPa) and 94 shear levels."""
    L, w1, w2 = 0.4, 0.3, 0.3
    area = w1 * w2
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
                ops.model("basic", "-ndm", 3, "-ndf", 6)
                ops.node(1, 0.0, 0.0, 0.0)
                ops.node(2, L, 0.0, 0.0)
                ops.fix(1, 1, 1, 1, 1, 1, 1)
                ops.fix(2, 0, 0, 0, 1, 1, 1)
                ops.element(
                    "LadrunoAEMInterface3D", 1, 1, 2,
                    0.5 * L, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0,
                    w1, w2, 2, 2,
                    "-E", E, "-G", G,
                    "-concrete", ft, fc, eps_c0, eps_cu, tau0, mu, res_shear, 0.10, 0.002,
                    "-gf", ft, 150.0,
                )
                ops.timeSeries("Linear", 1)
                ops.pattern("Plain", 1, 1)
                ops.load(2, -N_comp, 0.0, 0.0, 0.0, 0.0, 0.0)
                ops.sp(2, 2, float(0.8 * ds))
                ops.sp(2, 3, float(-0.6 * ds))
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
                    assert abs(float(f[6]) - (-N_comp)) / N_comp < 1.0e-6
    finally:
        ops.wipe()
    assert failures == [], f"3D Newton failures at eps==0.0 ({len(failures)}/376): {failures[:5]}"


# ===========================================================================
# Round 20 P4b (-principal) — 3D Mode A tests
# ===========================================================================


class _P4bRefFace3D:
    """Self-contained Python reference matching p4b_law.py (3D)."""

    G3 = 1.0 / 3.0 - 0.01
    KAP = math.sqrt(G3 / (1.0 - G3))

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
        self.s = np.zeros(2)
        self.k = np.zeros((2, 2))
        self.closed = False
        self.sc = 0.0
        self.tc = np.zeros(2)

    @staticmethod
    def _mat_from_s2(s2):
        return np.array([[s2[0], s2[2]], [s2[2], s2[1]]], dtype=float)

    def _guard_3d(self, T, S):
        w, U = np.linalg.eigh(S)
        t = U.T @ T
        t = np.where(np.abs(t) < 1.0e-9 * self.ft, 0.0, t)
        lam = float(np.max(w + self.KAP * np.abs(t)))
        nz = np.abs(t) > 0.0
        if np.any(nz):
            wn = w[nz]
            tn = t[nz]
            target = 1.0 / self.KAP
            v = tn / (lam - wn)
            vn = float(np.linalg.norm(v))
            if vn > target:
                for _ in range(30):
                    inv_vn = 1.0 / vn
                    f = inv_vn - self.KAP
                    if abs(f) < 1.0e-13:
                        break
                    # d(1/|v|)/dlam = (sum tn^2 / (lam-wn)^3) / |v|^3
                    dsum = float(np.sum((tn * tn) / ((lam - wn) ** 3)))
                    df = dsum / (vn ** 3)
                    lam -= f / df
                    v = tn / (lam - wn)
                    vn = float(np.linalg.norm(v))
            return float(lam - np.dot(tn, v))
        return float(lam)

    def _k_init(self, S):
        w, U = np.linalg.eigh(S)
        d = 1.0 / np.maximum(1.0 - w / self.ft, 1.0e-4)
        return (U * d) @ U.T

    def _on(self, sn, T, S):
        b = float(np.linalg.norm(T))
        if sn > self.ft or b > self.tau0 - self.mu * sn:
            return True
        sg = self._guard_3d(T, S)
        if sn >= sg:
            w, _ = np.linalg.eigh(S)
            if float(np.max(w)) > self.ft:
                return True
            k0 = self._k_init(S)
            if float(T @ k0 @ T) / (self.ft * self.ft) > 1.0 - sn / self.ft:
                return True
        return False

    def _make_k(self, sn, T, S):
        if sn < 0.0 and sn < self._guard_3d(T, S):
            return np.zeros((2, 2))
        k = self._k_init(S)
        sgc = self._guard_3d(self.tc, S)
        so = sgc if (self.sc < sgc <= sn) else self.sc
        y = (k @ self.tc) / self.ft
        e = float(y @ self.tc) / self.ft
        l = max(1.0 - so / self.ft, 1.0e-9)
        if e > l:
            k = k - np.outer(y, y) * (e - l) / (e * e)
        return k

    def _c_and_t(self, sn, T, k):
        if not np.any(k):
            return self.tau0, self.tau0
        b = float(np.linalg.norm(T))
        if b <= 1.0e-30:
            m = 1.0 / self.KAP
        else:
            val = max(0.0, float(T @ k @ T))
            m = min(math.sqrt(val) / b, 1.0 / self.KAP)
        t = min(self.tau0, self.ft / m)
        y_max = max(0.0, 1.0 / ((m * self.KAP) ** 2) - 1.0)
        y = min(max(0.0, -sn / self.ft), y_max)
        c = min(self.tau0, max(0.0, self.ft * math.sqrt(1.0 + y) / m - self.mu * self.ft * y))
        return c, t

    def _closed_branch(self, sn, ds, T, z, x, k, S):
        if z == 0.0:
            if not self._on(sn, T, S):
                return T.copy(), 0.0, 0.0, np.zeros((2, 2)), ds - T / self.Ks
            z, x = 1.0, 0.0
            k = self._make_k(sn, T, S)
        c, t = self._c_and_t(sn, T, k)
        c0 = max(0.0, 1.0 - self.res) * c
        w = self.GfII / self.ft - c0 / (2.0 * self.Ks)
        es = self.GfII * self.Ks / (self.ft * t) - 0.5
        h = math.exp(-x)
        lim = self.res * c + c0 * h + self.mu * abs(sn)
        b = float(np.linalg.norm(T))
        if b > lim:
            dir_v = T / b
            if w <= 0.0:
                x = 1.0e6
                z = 1.0e6
                tau = (self.res * c + self.mu * abs(sn)) * dir_v
            else:
                dx = (b - lim) / (self.Ks * w)
                x += dx
                z += es * dx
                tau = (self.res * c + c0 * math.exp(-x) + self.mu * abs(sn)) * dir_v
        else:
            tau = T.copy()
        return tau, z, x, k, ds - tau / self.Ks

    def step(self, dn, ds_vec, s2_3):
        ds = np.asarray(ds_vec, dtype=float)
        S = self._mat_from_s2(s2_3)
        sn = self.Kn * dn
        T = self.Ks * (ds - self.s)
        z, x, k, s = self.z, self.x, self.k.copy(), self.s.copy()
        if sn < 0.0:
            if not self.closed and z > 0.0:
                _, t = self._c_and_t(0.0, T, k)
                es = self.GfII * self.Ks / (self.ft * t) - 0.5
                g = math.exp(-x) / z
                q = min(1.0, float(np.linalg.norm(T)) / (t * z))
                dx = (1.0 - g) * q * q * z / (z + es)
                T = g * T
                x += dx
                z += es * dx
            tau, z, x, k, s = self._closed_branch(sn, ds, T, z, x, k, S)
            psi = 0.5 * sn * sn / self.Kn + 0.5 * float(tau @ tau) / self.Ks
            self.z, self.x, self.k, self.s, self.closed, self.sc, self.tc = z, x, k, s, True, sn, tau.copy()
            return sn, tau, psi
        if self.closed:
            _, z, x, k, s = self._closed_branch(0.0, ds, T, z, x, k, S)
            T = self.Ks * (ds - s)
            if z > 0.0 and math.exp(-x) > 1.0e-6:
                _, t = self._c_and_t(0.0, T, k)
                es = self.GfII * self.Ks / (self.ft * t) - 0.5
                g = math.exp(-x) / z
                q = min(1.0, float(np.linalg.norm(T)) / (t * z))
                dx = (1.0 - g) * q * q * z / (g * (z + es))
                x += dx
                z += es * dx
        a = max(0.0, sn)
        if z == 0.0:
            if not self._on(sn, T, S):
                psi = 0.5 * sn * sn / self.Kn + 0.5 * float(T @ T) / self.Ks
                self.closed, self.sc, self.tc = False, sn, T.copy()
                return sn, T, psi
            z, x = 1.0, 0.0
            k = self._make_k(sn, T, S)
        b = float(np.linalg.norm(T))
        if not np.any(k):
            r_inner = a / self.ft + b / self.tau0
        else:
            TkT = max(0.0, float(T @ k @ T))
            r_ell = 0.5 * a / self.ft + math.sqrt((0.5 * a / self.ft) ** 2 + TkT / (self.ft * self.ft))
            r_lin = (a + b / self.KAP) / self.ft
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
        psi = (0.5 * sig * sig / self.Kn + 0.5 * float(tau @ tau) / self.Ks) / g if g > 0.0 else 0.0
        self.z, self.x, self.k, self.s, self.closed, self.sc, self.tc = z, x, k, s, False, sig, tau.copy()
        return sig, tau, psi


def _build_3d_p4b_cross(
    L, *, E, G, ft, fc, tau0, mu, res, Gf, GfII, principal=True, grid_shear=False, vol_override=None,
):
    """7-block 3D cross: B2 at (L,0,0) is free in (ux,uy,uz) (rotations fixed)
    and closed by 6 square faces of size L x L (exact volume V = L^3).
      B1=(0,0,0) fixed <-[E1 concrete -principal, n0=+x, t1=+y, t2=+z]-> B2=(L,0,0) free
      B3=(L,+L,0), B4=(L,-L,0), B5=(L,0,+L), B6=(L,0,-L), B7=(2L,0,0) moved by sp
      via stiff elastic faces to drive arbitrary (S11, S22, S12) and (dn, d1, d2)."""
    V = (L ** 3) if vol_override is None else vol_override
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    pts = {
        1: (0.0, 0.0, 0.0),
        2: (L, 0.0, 0.0),
        3: (L, L, 0.0),
        4: (L, -L, 0.0),
        5: (L, 0.0, L),
        6: (L, 0.0, -L),
        7: (2.0 * L, 0.0, 0.0),
    }
    for nid, (x, y, z) in pts.items():
        ops.node(nid, x, y, z)
        if nid == 1:
            ops.fix(nid, 1, 1, 1, 1, 1, 1)
        else:
            ops.fix(nid, 0, 0, 0, 1, 1, 1)

    args = [
        "-E", E, "-G", G,
        "-concrete", ft, fc, fc / E, 0.02, tau0, mu, res, 0.5, 0.002,
        "-gf", ft, Gf, "-gfII", GfII,
    ]
    if grid_shear:
        args.append("-gridShear")
    if principal:
        args.extend(["-principal", V, V])
    ops.element("LadrunoAEMInterface3D", 1, 1, 2, 0.5 * L, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, L, L, 1, 1, *args)
    E_el = 10.0 * E
    G_el = 10.0 * G
    # +y, -y, +z, -z, +x elastic faces around B2
    ops.element("LadrunoAEMInterface3D", 2, 2, 3, L, 0.5 * L, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, L, L, 1, 1, "-E", E_el, "-G", G_el)
    ops.element("LadrunoAEMInterface3D", 3, 2, 4, L, -0.5 * L, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0, 1.0, L, L, 1, 1, "-E", E_el, "-G", G_el)
    ops.element("LadrunoAEMInterface3D", 4, 2, 5, L, 0.0, 0.5 * L, 0.0, 0.0, 1.0, 0.0, 1.0, 0.0, L, L, 1, 1, "-E", E_el, "-G", G_el)
    ops.element("LadrunoAEMInterface3D", 5, 2, 6, L, 0.0, -0.5 * L, 0.0, 0.0, -1.0, 0.0, 1.0, 0.0, L, L, 1, 1, "-E", E_el, "-G", G_el)
    ops.element("LadrunoAEMInterface3D", 6, 2, 7, 1.5 * L, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, L, L, 1, 1, "-E", E_el, "-G", G_el)
    return V


def test_p4b_3d_random_paths_and_fd_tangent():
    """P4b (3D): random paths with full face-plane tensor [S11, S22, S12] changing
    across [-20 ft, +2 ft], opening, closing, sliding, and turning shear match
    p4b_law.py within 1e-9 ft, never create energy, converge free-DOF Newton,
    and catch the 3D small-shear guard trap (|t_i| < 1e-9 ft)."""
    L = 0.08
    area = L * L
    E, G = 30.0e9, 12.0e9
    ft, fc, tau0, mu, res, Gf, GfII = 2.5e6, 90.0e6, 6.0e6, 0.7, 0.0, 120.0, 360.0
    E_el = 10.0 * E
    G_el = 10.0 * G

    rng = np.random.default_rng(20261225)
    n_steps = 60
    u_x = rng.uniform(-12.0e6 * L / E, 4.0e-5, size=n_steps)
    u_y = rng.uniform(-1.0e-4, 1.0e-4, size=n_steps)
    u_z = rng.uniform(-1.0e-4, 1.0e-4, size=n_steps)
    s11_t = rng.uniform(-20.0 * ft, 1.8 * ft, size=n_steps)
    s22_t = rng.uniform(-20.0 * ft, 1.8 * ft, size=n_steps)
    s12_t = rng.uniform(-8.0 * ft, 8.0 * ft, size=n_steps)

    dy_n = s11_t * L / E_el
    dz_n = s22_t * L / E_el
    dz_s = s12_t * L / (2.0 * G_el)
    dy_s = s12_t * L / (2.0 * G_el)

    try:
        _build_3d_p4b_cross(
            L, E=E, G=G, ft=ft, fc=fc, tau0=tau0, mu=mu, res=res, Gf=Gf, GfII=GfII, principal=True,
        )
        assert [float(x) for x in ops.eleResponse(1, "sigma2")] == [0.0, 0.0, 0.0]

        sp_defs = [
            (3, 1, u_x), (3, 2, u_y + dy_n), (3, 3, u_z + dz_s),
            (4, 1, u_x), (4, 2, u_y - dy_n), (4, 3, u_z - dz_s),
            (5, 1, u_x), (5, 2, u_y + dy_s), (5, 3, u_z + dz_n),
            (6, 1, u_x), (6, 2, u_y - dy_s), (6, 3, u_z - dz_n),
            (7, 1, u_x), (7, 2, u_y),        (7, 3, u_z),
        ]
        for idx, (nid, dof, vals) in enumerate(sp_defs, 1):
            ops.timeSeries("Path", idx, "-dt", 1.0, "-values", 0.0, *[float(v) for v in vals], float(vals[-1]))
            ops.pattern("Plain", idx, idx)
            ops.sp(nid, dof, 1.0)

        ops.system("FullGeneral"); ops.numberer("Plain"); ops.constraints("Transformation")
        ops.test("NormDispIncr", 1.0e-12, 25); ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0); ops.analysis("Static")

        ref = _P4bRefFace3D(L, E=E, Gs=G, ft=ft, tau0=tau0, mu=mu, res=res, Gf=Gf, GfII=GfII)
        s2_prev = np.zeros(3)
        s11_seen, s12_seen = [], []
        for step in range(n_steps):
            assert ops.analyze(1) == 0, f"3D P4b random path failed at step {step}"
            dn = float(ops.nodeDisp(2, 1))
            d1 = float(ops.nodeDisp(2, 2))
            d2 = float(ops.nodeDisp(2, 3))
            f = ops.eleResponse(1, "forces")
            sig_c = float(f[6]) / area
            tau_c = np.array([float(f[7]) / area, float(f[8]) / area])
            sig_r, tau_r, _ = ref.step(dn, [d1, d2], s2_prev)
            err = max(abs(sig_c - sig_r), abs(tau_c[0] - tau_r[0]), abs(tau_c[1] - tau_r[1])) / ft
            assert err <= 1.0e-9, f"3D step {step}: err={err:.3e} ft, got=({sig_c},{tau_c}), ref=({sig_r},{tau_r})"
            s2_cur = np.array([float(x) for x in ops.eleResponse(1, "sigma2")])
            s11_seen.append(s2_cur[0]); s12_seen.append(s2_cur[2])
            s2_prev = s2_cur

        assert min(s11_seen) < -15.0 * ft and max(s11_seen) > 1.0 * ft
        assert max(abs(v) for v in s12_seen) > 3.0 * ft

        # Smooth closed 3D loop under changing [S11, S22, S12]: zero energy creation
        wp3 = [(0.0, 0.0, 0.0, 0.0, 0.0, 0.0)]
        for _ in range(6):
            wp3.append((
                float(rng.uniform(-10.0e6 * L / E, 3.0e-5)),
                float(rng.uniform(-8.0e-5, 8.0e-5)),
                float(rng.uniform(-8.0e-5, 8.0e-5)),
                float(rng.uniform(-10.0 * ft, 1.2 * ft)),
                float(rng.uniform(-10.0 * ft, 1.2 * ft)),
                float(rng.uniform(-4.0 * ft, 4.0 * ft)),
            ))
        wp3.append((0.0, 0.0, 0.0, 0.0, 0.0, 0.0))
        pts3 = np.vstack([np.linspace(a, b_p, 15)[1:] for a, b_p in zip(wp3[:-1], wp3[1:])])
        _build_3d_p4b_cross(
            L, E=E, G=G, ft=ft, fc=fc, tau0=tau0, mu=mu, res=0.0, Gf=Gf, GfII=GfII, principal=True,
        )
        dy_n3 = pts3[:, 3] * L / E_el
        dz_n3 = pts3[:, 4] * L / E_el
        ds_s3 = pts3[:, 5] * L / (2.0 * G_el)
        for idx, (nid, dof, vals) in enumerate([
            (3, 1, pts3[:, 0]), (3, 2, pts3[:, 1] + dy_n3), (3, 3, pts3[:, 2] + ds_s3),
            (4, 1, pts3[:, 0]), (4, 2, pts3[:, 1] - dy_n3), (4, 3, pts3[:, 2] - ds_s3),
            (5, 1, pts3[:, 0]), (5, 2, pts3[:, 1] + ds_s3), (5, 3, pts3[:, 2] + dz_n3),
            (6, 1, pts3[:, 0]), (6, 2, pts3[:, 1] - ds_s3), (6, 3, pts3[:, 2] - dz_n3),
            (7, 1, pts3[:, 0]), (7, 2, pts3[:, 1]),         (7, 3, pts3[:, 2]),
        ], 1):
            ops.timeSeries("Path", idx, "-dt", 1.0, "-values", 0.0, *[float(v) for v in vals], float(vals[-1]))
            ops.pattern("Plain", idx, idx)
            ops.sp(nid, dof, 1.0)
        ops.system("FullGeneral"); ops.numberer("Plain"); ops.constraints("Transformation")
        ops.test("NormDispIncr", 1.0e-12, 25); ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0); ops.analysis("Static")
        ref_e3 = _P4bRefFace3D(L, E=E, Gs=G, ft=ft, tau0=tau0, mu=mu, res=0.0, Gf=Gf, GfII=GfII)
        s2_p3 = np.zeros(3)
        prev_u = np.zeros(3); prev_t = np.zeros(3); prev_psi = 0.0
        W_closed = 0.0; D_run = 0.0
        for step in range(len(pts3)):
            assert ops.analyze(1) == 0
            dn = float(ops.nodeDisp(2, 1)); d1 = float(ops.nodeDisp(2, 2)); d2 = float(ops.nodeDisp(2, 3))
            f = ops.eleResponse(1, "forces")
            sig_c = float(f[6]) / area; tau_c = np.array([float(f[7]) / area, float(f[8]) / area])
            sig_r, tau_r, psi_r = ref_e3.step(dn, [d1, d2], s2_p3)
            assert max(abs(sig_c - sig_r), abs(tau_c[0] - tau_r[0]), abs(tau_c[1] - tau_r[1])) <= 1.0e-9 * ft
            s2_p3 = np.array([float(x) for x in ops.eleResponse(1, "sigma2")])
            cur_u = np.array([dn, d1, d2]); cur_t = np.array([sig_c, tau_c[0], tau_c[1]])
            dW = float(0.5 * (cur_t + prev_t) @ (cur_u - prev_u))
            W_closed += dW
            D_run += dW - (psi_r - prev_psi)
            assert D_run >= -1.0e-2, f"3D energy creation at smooth loop step {step}: D={D_run}"
            prev_u, prev_t, prev_psi = cur_u, cur_t, psi_r
        assert W_closed > 0.0

        # Real 3D central finite-difference tangent check of E1 vs ops.printA("-ret")
        # on an open-softening step and a closed-sliding step (with S11=-3, S22=-5, S12=2 MPa).
        Kn_el = E_el * area / L
        Ks_el = G_el * area / L
        K_el_3d = np.diag([Kn_el + 4.0 * Ks_el, 2.0 * Kn_el + 3.0 * Ks_el, 2.0 * Kn_el + 3.0 * Ks_el])
        Kn_e1 = E * area / L
        dy_t = (-3.0e6) * L / E_el
        dz_t = (-5.0e6) * L / E_el
        ds_t = (2.0e6) * L / (2.0 * G_el)
        for p_dn, p_d1, p_d2 in [(1.5e-5, 3.0e-5, 2.0e-5), (-1.2e-5, 9.0e-5, 6.0e-5)]:
            def _solve_3d_step2(p_extra=(0.0, 0.0, 0.0)):
                _build_3d_p4b_cross(
                    L, E=E, G=G, ft=ft, fc=fc, tau0=tau0, mu=mu, res=0.2, Gf=Gf, GfII=GfII, principal=True,
                )
                sp_p = [
                    (3, 1, [0.0, p_dn]), (3, 2, [dy_t, p_d1 + dy_t]), (3, 3, [ds_t, p_d2 + ds_t]),
                    (4, 1, [0.0, p_dn]), (4, 2, [-dy_t, p_d1 - dy_t]), (4, 3, [-ds_t, p_d2 - ds_t]),
                    (5, 1, [0.0, p_dn]), (5, 2, [ds_t, p_d1 + ds_t]), (5, 3, [dz_t, p_d2 + dz_t]),
                    (6, 1, [0.0, p_dn]), (6, 2, [-ds_t, p_d1 - ds_t]), (6, 3, [-dz_t, p_d2 - dz_t]),
                    (7, 1, [0.0, p_dn]), (7, 2, [0.0, p_d1]),          (7, 3, [0.0, p_d2]),
                ]
                for idx, (nid, dof, vals) in enumerate(sp_p, 1):
                    ops.timeSeries("Path", idx, "-dt", 1.0, "-values", 0.0, *vals, vals[-1])
                    ops.pattern("Plain", idx, idx)
                    ops.sp(nid, dof, 1.0)
                if any(v != 0.0 for v in p_extra):
                    ops.timeSeries("Path", 90, "-dt", 1.0, "-values", 0.0, 0.0, 1.0, 1.0)
                    ops.pattern("Plain", 90, 90)
                    ops.load(2, float(p_extra[0]), float(p_extra[1]), float(p_extra[2]), 0.0, 0.0, 0.0)
                ops.system("FullGeneral"); ops.numberer("Plain"); ops.constraints("Transformation")
                ops.test("NormDispIncr", 1.0e-13, 25); ops.algorithm("Newton")
                ops.integrator("LoadControl", 1.0); ops.analysis("Static")
                assert ops.analyze(1) == 0
                assert ops.analyze(1) == 0
                K_tot = np.array(ops.printA("-ret"), dtype=float).reshape((3, 3), order="F")
                u2 = np.array([float(ops.nodeDisp(2, 1)), float(ops.nodeDisp(2, 2)), float(ops.nodeDisp(2, 3))])
                f_raw = ops.eleResponse(1, "forces")
                f1 = np.array([float(f_raw[6]), float(f_raw[7]), float(f_raw[8])])
                return u2, f1, K_tot

            _, _, K_tot0 = _solve_3d_step2((0.0, 0.0, 0.0))
            K_e1_ana = K_tot0 - K_el_3d
            dP = 1.0e-8 * Kn_el
            dU_cols, dF_cols = [], []
            for axis in range(3):
                ep = [0.0, 0.0, 0.0]; ep[axis] = +dP
                em = [0.0, 0.0, 0.0]; em[axis] = -dP
                up, fp, _ = _solve_3d_step2(tuple(ep))
                um, fm, _ = _solve_3d_step2(tuple(em))
                dU_cols.append(up - um)
                dF_cols.append(fp - fm)
            K_e1_fd = np.column_stack(dF_cols) @ np.linalg.inv(np.column_stack(dU_cols))
            tan_err = float(np.max(np.abs(K_e1_ana - K_e1_fd))) / Kn_e1
            assert tan_err < 1.0e-5, (
                f"3D P4b tangent mismatch vs central FD at ({p_dn},{p_d1},{p_d2}): "
                f"err={tan_err:.3e} Kn\nana={K_e1_ana}\nfd={K_e1_fd}"
            )

        # 3D small-shear guard trap (point 11): S11 = 0.8 ft, S22 = 0, S12 = 0,
        # dy = 1e-22 m -> tau1 ~ 1.5e-11 Pa (< 1.5e-10 Pa threshold), tau2 = 1.15 ft.
        # Without zeroing |t_i| < 1e-9 ft, 0/0 hides the crack!
        _build_3d_p4b_cross(
            L, E=E, G=G, ft=ft, fc=fc, tau0=tau0, mu=mu, res=0.0, Gf=Gf, GfII=GfII, principal=True,
        )
        dy_tr = (0.8 * ft) * L / E_el
        dz_crack = 1.15 * ft * L / G
        sp_trap = [
            (3, 1, [0.0, 0.0]), (3, 2, [dy_tr, dy_tr + 1.0e-22]), (3, 3, [0.0, dz_crack]),
            (4, 1, [0.0, 0.0]), (4, 2, [-dy_tr, -dy_tr + 1.0e-22]), (4, 3, [0.0, dz_crack]),
            (5, 1, [0.0, 0.0]), (5, 2, [0.0, 1.0e-22]), (5, 3, [0.0, dz_crack]),
            (6, 1, [0.0, 0.0]), (6, 2, [0.0, 1.0e-22]), (6, 3, [0.0, dz_crack]),
            (7, 1, [0.0, 0.0]), (7, 2, [0.0, 1.0e-22]), (7, 3, [0.0, dz_crack]),
        ]
        for idx, (nid, dof, vals) in enumerate(sp_trap, 1):
            ops.timeSeries("Path", idx, "-dt", 1.0, "-values", 0.0, *vals, vals[-1])
            ops.pattern("Plain", idx, idx)
            ops.sp(nid, dof, 1.0)
        ops.system("FullGeneral"); ops.numberer("Plain"); ops.constraints("Transformation")
        ops.test("NormDispIncr", 1.0e-12, 25); ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0); ops.analysis("Static")
        assert ops.analyze(1) == 0
        assert float(ops.eleResponse(1, "damage")[0]) == 0.0
        assert ops.analyze(1) == 0
        assert float(ops.eleResponse(1, "damage")[0]) > 0.0, "3D small-shear guard bug hid the crack!"
    finally:
        ops.wipe()


def test_p4b_3d_flat_wall_supports_invariance_and_refusals(tmp_path):
    """P4b (3D): flat wall with uz fixed loses ONLY S22 (S11 intact), supports
    (fix, sp, rigidLink, stdBrick solid, remove, ladrunoActivate, reset, wipe),
    order/swap/rotation invariance, closed-block volume refusal, sigma2 response,
    and parser refusals."""
    L = 0.08
    V = L ** 3
    E, G = 30.0e9, 12.0e9
    ft, fc, tau0, mu, Gf, GfII = 2.5e6, 90.0e6, 6.0e6, 0.7, 120.0, 360.0
    E_el = 10.0 * E

    try:
        # 1. Flat 3D wall with uz fixed on EVERY block (AND free front/back +/-z faces,
        #    so B2 has 4 coplanar side faces with sum(A*n)=0 but rank 2 -> MUST NOT fail closed-block check!):
        #    S11 (along y) IS nonzero, S22 (along z) == 0!
        _build_3d_p4b_cross(
            L, E=E, G=G, ft=ft, fc=fc, tau0=tau0, mu=mu, res=0.0, Gf=Gf, GfII=GfII, principal=True,
        )
        ops.remove("element", 4)
        ops.remove("element", 5)
        ops.fix(2, 0, 0, 1, 0, 0, 0)  # uz fixed on free block B2!
        ops.fix(5, 1, 1, 1, 0, 0, 0); ops.fix(6, 1, 1, 1, 0, 0, 0)
        dy_n = (-3.0e6) * L / E_el
        dz_n = (-4.0e6) * L / E_el
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        ops.sp(3, 2, dy_n); ops.sp(4, 2, -dy_n)
        for nid in (3, 4, 7):
            ops.sp(nid, 1, 0.0)
        ops.sp(7, 2, 0.0); ops.sp(7, 3, 0.0)
        ops.sp(3, 3, 0.0); ops.sp(4, 3, 0.0)
        ops.system("FullGeneral"); ops.numberer("Plain"); ops.constraints("Transformation")
        ops.test("NormDispIncr", 1.0e-12, 25); ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0); ops.analysis("Static")
        assert ops.analyze(1) == 0
        s2_wall = [float(x) for x in ops.eleResponse(1, "sigma2")]
        assert s2_wall[0] < -1.0e6, f"S11 (in-plane y) should survive uz fix, got {s2_wall}"
        assert s2_wall[1] == 0.0, f"S22 (out-of-plane z) must be 0 when uz is fixed, got {s2_wall}"

        # 2a. Block attached to 2-node non-AEM truss -> ALL 3 components == 0,
        #     and ladrunoActivate('off', trussTag) restores sigma2!
        _build_3d_p4b_cross(
            L, E=E, G=G, ft=ft, fc=fc, tau0=tau0, mu=mu, res=0.0, Gf=Gf, GfII=GfII, principal=True,
        )
        ops.node(99, 3.0 * L, 0.0, 0.0)
        ops.fix(99, 1, 1, 1, 1, 1, 1)
        ops.uniaxialMaterial("Elastic", 1, 1.0e3)
        ops.element("truss", 900, 2, 99, 1.0e-6, 1)
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        ops.sp(3, 2, dy_n); ops.sp(4, 2, -dy_n)
        ops.sp(5, 3, dz_n); ops.sp(6, 3, -dz_n)
        for nid in (3, 4, 5, 6, 7):
            ops.sp(nid, 1, 0.0)
        ops.sp(7, 2, 0.0); ops.sp(7, 3, 0.0)
        ops.sp(3, 3, 0.0); ops.sp(4, 3, 0.0); ops.sp(5, 2, 0.0); ops.sp(6, 2, 0.0)
        ops.system("FullGeneral"); ops.numberer("Plain"); ops.constraints("Transformation")
        ops.test("NormDispIncr", 1.0e-12, 25); ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0); ops.analysis("Static")
        assert ops.analyze(1) == 0
        assert [float(x) for x in ops.eleResponse(1, "sigma2")] == [0.0, 0.0, 0.0]
        ops.ladrunoActivate("off", 900)
        assert ops.analyze(1) == 0
        s2_free = [float(x) for x in ops.eleResponse(1, "sigma2")]
        assert s2_free[0] < -1.0e6 and s2_free[1] < -1.0e6
        # remove element 2 (+y face) -> S11 drops significantly!
        ops.remove("element", 2)
        assert ops.analyze(1) == 0
        s2_rem = [float(x) for x in ops.eleResponse(1, "sigma2")]
        assert s2_rem[0] < 0.0 and abs(s2_rem[0]) < 0.7 * abs(s2_free[0])
        # reset zeroes sigma2
        ops.reset()
        assert [float(x) for x in ops.eleResponse(1, "sigma2")] == [0.0, 0.0, 0.0]

        # 2b. 3D rigidLink('beam', ...) on B2 -> ALL 3 components == 0
        _build_3d_p4b_cross(
            L, E=E, G=G, ft=ft, fc=fc, tau0=tau0, mu=mu, res=0.0, Gf=Gf, GfII=GfII, principal=True,
        )
        ops.node(98, 2.0 * L, L, 0.0)
        ops.fix(98, 1, 1, 1, 1, 1, 1)
        ops.rigidLink("beam", 98, 2)
        ops.timeSeries("Constant", 1); ops.pattern("Plain", 1, 1)
        ops.sp(3, 2, dy_n); ops.sp(4, 2, -dy_n); ops.sp(5, 3, dz_n); ops.sp(6, 3, -dz_n)
        for nid in (3, 4, 5, 6, 7):
            ops.sp(nid, 1, 0.0)
        ops.sp(7, 2, 0.0); ops.sp(7, 3, 0.0)
        ops.sp(3, 3, 0.0); ops.sp(4, 3, 0.0); ops.sp(5, 2, 0.0); ops.sp(6, 2, 0.0)
        ops.system("FullGeneral"); ops.numberer("Plain"); ops.constraints("Transformation")
        ops.test("NormDispIncr", 1.0e-12, 25); ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0); ops.analysis("Static")
        assert ops.analyze(1) == 0
        assert [float(x) for x in ops.eleResponse(1, "sigma2")] == [0.0, 0.0, 0.0]

        # 2c. Block tied to a real 3D stdBrick solid element via equalDOF -> ALL 3 components == 0
        _build_3d_p4b_cross(
            L, E=E, G=G, ft=ft, fc=fc, tau0=tau0, mu=mu, res=0.0, Gf=Gf, GfII=GfII, principal=True,
        )
        ops.model("basic", "-ndm", 3, "-ndf", 3)
        ops.nDMaterial("ElasticIsotropic", 21, 1.0e6, 0.2)
        b_pts = [
            (301, L, 0, 0), (302, L + 0.05, 0, 0), (303, L + 0.05, 0.05, 0), (304, L, 0.05, 0),
            (305, L, 0, 0.05), (306, L + 0.05, 0, 0.05), (307, L + 0.05, 0.05, 0.05), (308, L, 0.05, 0.05),
        ]
        for nid, x, y, z in b_pts:
            ops.node(nid, float(x), float(y), float(z))
            if nid != 301:
                ops.fix(nid, 1, 1, 1)
        ops.element("stdBrick", 920, 301, 302, 303, 304, 305, 306, 307, 308, 21)
        ops.equalDOF(301, 2, 1, 2, 3)
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.timeSeries("Constant", 1); ops.pattern("Plain", 1, 1)
        ops.sp(3, 2, dy_n); ops.sp(4, 2, -dy_n); ops.sp(5, 3, dz_n); ops.sp(6, 3, -dz_n)
        for nid in (3, 4, 5, 6, 7):
            ops.sp(nid, 1, 0.0)
        ops.sp(7, 2, 0.0); ops.sp(7, 3, 0.0)
        ops.sp(3, 3, 0.0); ops.sp(4, 3, 0.0); ops.sp(5, 2, 0.0); ops.sp(6, 2, 0.0)
        ops.system("FullGeneral"); ops.numberer("Plain"); ops.constraints("Transformation")
        ops.test("NormDispIncr", 1.0e-12, 25); ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0); ops.analysis("Static")
        assert ops.analyze(1) == 0
        assert [float(x) for x in ops.eleResponse(1, "sigma2")] == [0.0, 0.0, 0.0]

        # 3. 3D rigid rotation, element-order, and i/j swap invariance
        def _run_3d_inv(reverse=False, swap_ij=False, rot_axis_angle=None):
            ops.wipe(); ops.model("basic", "-ndm", 3, "-ndf", 6)
            if rot_axis_angle is None:
                R = np.eye(3)
            else:
                ax = np.asarray(rot_axis_angle[0], dtype=float)
                ax /= np.linalg.norm(ax)
                ang = math.radians(rot_axis_angle[1])
                K = np.array([[0, -ax[2], ax[1]], [ax[2], 0, -ax[0]], [-ax[1], ax[0], 0]])
                R = np.eye(3) + math.sin(ang) * K + (1.0 - math.cos(ang)) * (K @ K)
            pts_b = {
                1: np.array([0.0, 0.0, 0.0]), 2: np.array([L, 0.0, 0.0]),
                3: np.array([L, L, 0.0]),     4: np.array([L, -L, 0.0]),
                5: np.array([L, 0.0, L]),     6: np.array([L, 0.0, -L]),
                7: np.array([2.0 * L, 0.0, 0.0]),
            }
            for nid, p in pts_b.items():
                rp = R @ p
                ops.node(nid, float(rp[0]), float(rp[1]), float(rp[2]))
                if nid == 1:
                    ops.fix(nid, 1, 1, 1, 1, 1, 1)
                else:
                    ops.fix(nid, 0, 0, 0, 1, 1, 1)
            fdefs = [
                (1, 1, 2, np.array([0.5*L, 0, 0]), np.array([1, 0, 0]), np.array([0, 1, 0]), True),
                (2, 2, 3, np.array([L, 0.5*L, 0]), np.array([0, 1, 0]), np.array([0, 0, 1]), False),
                (3, 2, 4, np.array([L, -0.5*L, 0]), np.array([0, -1, 0]), np.array([0, 0, 1]), False),
                (4, 2, 5, np.array([L, 0, 0.5*L]), np.array([0, 0, 1]), np.array([0, 1, 0]), False),
                (5, 2, 6, np.array([L, 0, -0.5*L]), np.array([0, 0, -1]), np.array([0, 1, 0]), False),
                (6, 2, 7, np.array([1.5*L, 0, 0]), np.array([1, 0, 0]), np.array([0, 1, 0]), False),
            ]
            if reverse:
                fdefs = list(reversed(fdefs))
            for eid, ni, nj, fc_p, n0_v, t1_v, is_p in fdefs:
                if swap_ij:
                    ni, nj = nj, ni
                    n0_v = -n0_v
                rfc = R @ fc_p; rn0 = R @ n0_v; rt1 = R @ t1_v
                if is_p:
                    ops.element(
                        "LadrunoAEMInterface3D", eid, ni, nj,
                        float(rfc[0]), float(rfc[1]), float(rfc[2]),
                        float(rn0[0]), float(rn0[1]), float(rn0[2]),
                        float(rt1[0]), float(rt1[1]), float(rt1[2]),
                        L, L, 1, 1, "-E", E, "-G", G,
                        "-concrete", ft, fc, fc / E, 0.02, tau0, mu, 0.0, 0.5, 0.002,
                        "-gf", ft, Gf, "-gfII", GfII, "-principal", V, V,
                    )
                else:
                    ops.element(
                        "LadrunoAEMInterface3D", eid, ni, nj,
                        float(rfc[0]), float(rfc[1]), float(rfc[2]),
                        float(rn0[0]), float(rn0[1]), float(rn0[2]),
                        float(rt1[0]), float(rt1[1]), float(rt1[2]),
                        L, L, 1, 1, "-E", E_el, "-G", 10.0 * G,
                    )
            u_loc = {
                3: np.array([0.0, dy_n, 1.0e-5]),
                4: np.array([0.0, -dy_n, -1.0e-5]),
                5: np.array([0.0, 1.0e-5, dz_n]),
                6: np.array([0.0, -1.0e-5, -dz_n]),
                7: np.array([0.0, 0.0, 0.0]),
            }
            ops.timeSeries("Constant", 1); ops.pattern("Plain", 1, 1)
            for nid, ul in u_loc.items():
                ug = R @ ul
                ops.sp(nid, 1, float(ug[0])); ops.sp(nid, 2, float(ug[1])); ops.sp(nid, 3, float(ug[2]))
            ops.system("FullGeneral"); ops.numberer("Plain"); ops.constraints("Transformation")
            ops.test("NormDispIncr", 1.0e-12, 25); ops.algorithm("Newton")
            ops.integrator("LoadControl", 1.0); ops.analysis("Static")
            assert ops.analyze(1) == 0
            return np.array([float(x) for x in ops.eleResponse(1, "sigma2")])

        s3_base = _run_3d_inv()
        assert np.allclose(_run_3d_inv(reverse=True), s3_base, rtol=1e-10)
        # Note: swapping i,j and flipping n0 flips t2 = n0 x t1, so S12 flips sign while S11, S22 are identical
        s3_swap = _run_3d_inv(swap_ij=True)
        assert s3_swap[0] == pytest.approx(s3_base[0], rel=1e-10)
        assert s3_swap[1] == pytest.approx(s3_base[1], rel=1e-10)
        assert s3_swap[2] == pytest.approx(-s3_base[2], rel=1e-10)
        assert np.allclose(_run_3d_inv(rot_axis_angle=([1.0, 2.0, -1.5], 43.0)), s3_base, rtol=1e-10)

        # 4. Non-principal 3D face has NO sigma2 response; uncracked dtcr unchanged
        ops.wipe(); ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.node(1, 0.0, 0.0, 0.0); ops.node(2, L, 0.0, 0.0)
        ops.mass(1, 1.0, 1.0, 1.0, 0.01, 0.01, 0.01); ops.mass(2, 1.0, 1.0, 1.0, 0.01, 0.01, 0.01)
        ops.element("LadrunoAEMInterface3D", 1, 1, 2, 0.5*L, 0, 0, 1, 0, 0, 0, 1, 0, L, L, 1, 1,
                    "-E", E, "-G", G, "-concrete", ft, fc, fc/E, 0.02, tau0, mu, 0.0, 0.5, 0.002,
                    "-gf", ft, Gf, "-principal", V, V)
        ops.element("LadrunoAEMInterface3D", 2, 1, 2, 0.5*L, 0, 0, 1, 0, 0, 0, 1, 0, L, L, 1, 1,
                    "-E", E, "-G", G, "-concrete", ft, fc, fc/E, 0.02, tau0, mu, 0.0, 0.5, 0.002,
                    "-gf", ft, Gf)
        assert len(ops.eleResponse(1, "sigma2")) == 3
        assert len(ops.eleResponse(2, "sigma2")) == 0
        assert float(ops.eleResponse(1, "dtcr")[0]) == pytest.approx(float(ops.eleResponse(2, "dtcr")[0]), rel=1e-12)
        ops.wipe()

        # 5. 3D Mode-A parser refusals (point 12) + decimal tau0=mu*ft margin (point 6)
        ops_dir = os.path.dirname(ops.__file__)
        hdr3 = (
            f"import sys; sys.path.insert(0, r'{ops_dir}'); import opensees as ops\n"
            "ops.model('basic','-ndm',3,'-ndf',6); ops.node(1,0,0,0); ops.node(2,0.08,0,0)\n"
        )
        bad3 = [
            # no -concrete
            "ops.element('LadrunoAEMInterface3D',1,1,2,0.04,0,0,1,0,0,0,1,0,0.08,0.08,1,1,'-E',30e9,'-G',12e9,'-gf',2.5e6,120,'-principal',5.12e-4,5.12e-4)",
            # no -gf
            "ops.element('LadrunoAEMInterface3D',1,1,2,0.04,0,0,1,0,0,0,1,0,0.08,0.08,1,1,'-E',30e9,'-G',12e9,'-concrete',2.5e6,90e6,0.003,0.02,6e6,0.7,0,0.5,0.002,'-principal',5.12e-4,5.12e-4)",
            # tau0 == 0
            "ops.element('LadrunoAEMInterface3D',1,1,2,0.04,0,0,1,0,0,0,1,0,0.08,0.08,1,1,'-E',30e9,'-G',12e9,'-concrete',2.5e6,90e6,0.003,0.02,0.0,0.7,0,0.5,0.002,'-gf',2.5e6,120,'-principal',5.12e-4,5.12e-4)",
            # G == 0
            "ops.element('LadrunoAEMInterface3D',1,1,2,0.04,0,0,1,0,0,0,1,0,0.08,0.08,1,1,'-E',30e9,'-G',0.0,'-concrete',2.5e6,90e6,0.003,0.02,6e6,0.7,0,0.5,0.002,'-gf',2.5e6,120,'-principal',5.12e-4,5.12e-4)",
            # tau0 < mu * ft * (1 - 1e-12)
            "ops.element('LadrunoAEMInterface3D',1,1,2,0.04,0,0,1,0,0,0,1,0,0.08,0.08,1,1,'-E',30e9,'-G',12e9,'-concrete',3.0e6,90e6,0.003,0.02,1.6499999999e6,0.55,0,0.5,0.002,'-gf',3.0e6,120,'-principal',5.12e-4,5.12e-4)",
            # non-positive / missing volume
            "ops.element('LadrunoAEMInterface3D',1,1,2,0.04,0,0,1,0,0,0,1,0,0.08,0.08,1,1,'-E',30e9,'-G',12e9,'-concrete',2.5e6,90e6,0.003,0.02,6e6,0.7,0,0.5,0.002,'-gf',2.5e6,120,'-principal',0.0,5.12e-4)",
            "ops.element('LadrunoAEMInterface3D',1,1,2,0.04,0,0,1,0,0,0,1,0,0.08,0.08,1,1,'-E',30e9,'-G',12e9,'-concrete',2.5e6,90e6,0.003,0.02,6e6,0.7,0,0.5,0.002,'-gf',2.5e6,120,'-principal',5.12e-4)",
            # L above P4b longest()
            "ops.wipe(); ops.model('basic','-ndm',3,'-ndf',6); ops.node(1,0,0,0); ops.node(2,0.77,0,0); "
            "ops.element('LadrunoAEMInterface3D',1,1,2,0.385,0,0,1,0,0,0,1,0,0.2,0.2,1,1,'-E',30e9,'-G',12.5e9,'-concrete',2.5e6,90e6,0.003,0.02,2.5e6,0.3,0,0.5,0.002,'-gf',2.5e6,100,'-gridShear','-principal',0.03,0.03)",
        ]
        for sn in bad3:
            r3 = subprocess.run([sys.executable, "-c", hdr3 + sn], capture_output=True, text=True)
            comb3 = r3.stdout + r3.stderr
            assert r3.returncode != 0 and "-principal" in comb3, f"3D refusal failed: {sn}\n{comb3}"

        # Point 6: decimal mu=0.55, ft=3.0e6, tau0=1.65e6 IS accepted in 3D Mode A
        ops.wipe(); ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.node(1, 0.0, 0.0, 0.0); ops.node(2, L, 0.0, 0.0)
        ops.element(
            "LadrunoAEMInterface3D", 1, 1, 2, 0.5 * L, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0,
            L, L, 1, 1, "-E", E, "-G", G,
            "-concrete", 3.0e6, fc, fc / E, 0.02, 1.65e6, 0.55, 0.0, 0.5, 0.002,
            "-gf", 3.0e6, 150.0, "-principal", V, V,
        )
        ops.wipe()

        # 6. Closed 3D cube volume rule (point 1 addendum):
        #    - typed 0.5*V (below enclosed) fails first commit
        #    - typed 2.0*V (above enclosed) succeeds with a one-time NOTE
        r_badv = subprocess.run(
            [sys.executable, "-c", (
                f"import sys; sys.path.insert(0, r'{ops_dir}'); import opensees as ops\n"
                "L = 0.08; V = L**3\n"
                "ops.model('basic','-ndm',3,'-ndf',6)\n"
                "for nid, p in {1:(0,0,0),2:(L,0,0),3:(L,L,0),4:(L,-L,0),5:(L,0,L),6:(L,0,-L),7:(2*L,0,0)}.items():\n"
                "  ops.node(nid,*p); ops.fix(nid, 0 if nid==2 else 1, 0 if nid==2 else 1, 0 if nid==2 else 1, 1, 1, 1)\n"
                "ops.element('LadrunoAEMInterface3D',31,1,2,0.5*L,0,0,1,0,0,0,1,0,L,L,1,1,'-E',30e9,'-G',12e9,'-concrete',2.5e6,90e6,0.003,0.02,6e6,0.7,0,0.5,0.002,'-gf',2.5e6,120,'-principal',V,0.5*V)\n"
                "ops.element('LadrunoAEMInterface3D',32,2,3,L,0.5*L,0,0,1,0,0,0,1,L,L,1,1,'-E',30e9,'-G',12e9)\n"
                "ops.element('LadrunoAEMInterface3D',33,2,4,L,-0.5*L,0,0,-1,0,0,0,1,L,L,1,1,'-E',30e9,'-G',12e9)\n"
                "ops.element('LadrunoAEMInterface3D',34,2,5,L,0,0.5*L,0,0,1,0,1,0,L,L,1,1,'-E',30e9,'-G',12e9)\n"
                "ops.element('LadrunoAEMInterface3D',35,2,6,L,0,-0.5*L,0,0,-1,0,1,0,L,L,1,1,'-E',30e9,'-G',12e9)\n"
                "ops.element('LadrunoAEMInterface3D',36,2,7,1.5*L,0,0,1,0,0,0,1,0,L,L,1,1,'-E',30e9,'-G',12e9)\n"
                "ops.system('FullGeneral'); ops.numberer('Plain'); ops.constraints('Plain')\n"
                "ops.test('NormDispIncr',1e-12,10); ops.algorithm('Newton'); ops.integrator('LoadControl',1.0); ops.analysis('Static')\n"
                "print('RC', ops.analyze(1))\n"
            )],
            capture_output=True, text=True,
        )
        comb = r_badv.stdout + r_badv.stderr
        assert ("RC -" in comb) or r_badv.returncode != 0, comb
        assert "node 2" in comb and "31" in comb, comb

        r_bigv = subprocess.run(
            [sys.executable, "-c", (
                f"import sys; sys.path.insert(0, r'{ops_dir}'); import opensees as ops\n"
                "L = 0.08; V = L**3\n"
                "ops.model('basic','-ndm',3,'-ndf',6)\n"
                "for nid, p in {1:(0,0,0),2:(L,0,0),3:(L,L,0),4:(L,-L,0),5:(L,0,L),6:(L,0,-L),7:(2*L,0,0)}.items():\n"
                "  ops.node(nid,*p); ops.fix(nid, 0 if nid==2 else 1, 0 if nid==2 else 1, 0 if nid==2 else 1, 1, 1, 1)\n"
                "ops.element('LadrunoAEMInterface3D',31,1,2,0.5*L,0,0,1,0,0,0,1,0,L,L,1,1,'-E',30e9,'-G',12e9,'-concrete',2.5e6,90e6,0.003,0.02,6e6,0.7,0,0.5,0.002,'-gf',2.5e6,120,'-principal',V,2.0*V)\n"
                "ops.element('LadrunoAEMInterface3D',32,2,3,L,0.5*L,0,0,1,0,0,0,1,L,L,1,1,'-E',30e9,'-G',12e9)\n"
                "ops.element('LadrunoAEMInterface3D',33,2,4,L,-0.5*L,0,0,-1,0,0,0,1,L,L,1,1,'-E',30e9,'-G',12e9)\n"
                "ops.element('LadrunoAEMInterface3D',34,2,5,L,0,0.5*L,0,0,1,0,1,0,L,L,1,1,'-E',30e9,'-G',12e9)\n"
                "ops.element('LadrunoAEMInterface3D',35,2,6,L,0,-0.5*L,0,0,-1,0,1,0,L,L,1,1,'-E',30e9,'-G',12e9)\n"
                "ops.element('LadrunoAEMInterface3D',36,2,7,1.5*L,0,0,1,0,0,0,1,0,L,L,1,1,'-E',30e9,'-G',12e9)\n"
                "ops.system('FullGeneral'); ops.numberer('Plain'); ops.constraints('Plain')\n"
                "ops.test('NormDispIncr',1e-12,10); ops.algorithm('Newton'); ops.integrator('LoadControl',1.0); ops.analysis('Static')\n"
                "assert ops.analyze(1) == 0; assert ops.analyze(1) == 0\n"
            )],
            capture_output=True, text=True,
        )
        comb_big = r_bigv.stdout + r_bigv.stderr
        assert r_bigv.returncode == 0, comb_big
        big_notes = [ln for ln in comb_big.splitlines() if "NOTE" in ln and "volume" in ln and "node 2" in ln]
        assert len(big_notes) == 1, comb_big
    finally:
        ops.wipe()


def test_p4b_3d_restart_new_process(tmp_path):
    """P4b (3D): mid-softening save/restore in a NEW process preserves k=(k11,k22,k12),
    sigma2=[S11,S22,S12], and volumes, giving identical continuation forces."""
    import json

    L = 0.08
    E, G = 30.0e9, 12.0e9
    ft, fc, tau0, mu, res, Gf, GfII = 2.5e6, 90.0e6, 6.0e6, 0.7, 0.0, 120.0, 360.0
    E_el, G_el = 10.0 * E, 10.0 * G
    dy_n = (-3.0e6) * L / E_el
    dz_n = (-5.0e6) * L / E_el
    ds_s = (2.0e6) * L / (2.0 * G_el)
    dn_seq = [0.0, 1.0e-5, 2.0e-5, -1.0e-5, -1.0e-5, 2.5e-5]
    d1_seq = [1.0e-5, 3.0e-5, 4.5e-5, 7.0e-5, 1.1e-4, 6.0e-5]
    d2_seq = [0.5e-5, 2.0e-5, 3.5e-5, 5.0e-5, 8.0e-5, 4.0e-5]

    db_prefix = str(tmp_path / "p4b_3d_db")
    try:
        _build_3d_p4b_cross(
            L, E=E, G=G, ft=ft, fc=fc, tau0=tau0, mu=mu, res=res, Gf=Gf, GfII=GfII, principal=True,
        )
        sp_defs = [
            (3, 1, dn_seq), (3, 2, [v + dy_n for v in d1_seq]), (3, 3, [v + ds_s for v in d2_seq]),
            (4, 1, dn_seq), (4, 2, [v - dy_n for v in d1_seq]), (4, 3, [v - ds_s for v in d2_seq]),
            (5, 1, dn_seq), (5, 2, [v + ds_s for v in d1_seq]), (5, 3, [v + dz_n for v in d2_seq]),
            (6, 1, dn_seq), (6, 2, [v - ds_s for v in d1_seq]), (6, 3, [v - dz_n for v in d2_seq]),
            (7, 1, dn_seq), (7, 2, d1_seq),                     (7, 3, d2_seq),
        ]
        for idx, (nid, dof, vals) in enumerate(sp_defs, 1):
            ops.timeSeries("Path", idx, "-dt", 1.0, "-values", 0.0, *vals, vals[-1])
            ops.pattern("Plain", idx, idx)
            ops.sp(nid, dof, 1.0)
        ops.system("FullGeneral"); ops.numberer("Plain"); ops.constraints("Transformation")
        ops.test("NormDispIncr", 1.0e-12, 25); ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0); ops.analysis("Static")

        full_hist = []
        for k in range(len(dn_seq)):
            assert ops.analyze(1) == 0
            f = [float(x) for x in ops.eleResponse(1, "forces")]
            s2 = [float(x) for x in ops.eleResponse(1, "sigma2")]
            full_hist.append((f, s2))
            if k == 2:
                assert float(ops.eleResponse(1, "damage")[0]) > 0.0
                ops.database("File", db_prefix)
                ops.save(1)
        ops.wipe()

        ops_dir = os.path.dirname(ops.__file__)
        sub_code = (
            f"import json, sys; sys.path.insert(0, r'{ops_dir}'); import opensees as ops\n"
            f"ops.model('basic','-ndm',3,'-ndf',6)\n"
            f"ops.database('File', r'{db_prefix}')\n"
            f"ops.restore(1)\n"
            f"ops.system('FullGeneral'); ops.numberer('Plain'); ops.constraints('Transformation')\n"
            f"ops.test('NormDispIncr', 1e-12, 25); ops.algorithm('Newton')\n"
            f"ops.integrator('LoadControl', 1.0); ops.analysis('Static')\n"
            f"out = []\n"
            f"for _ in range(3):\n"
            f"  assert ops.analyze(1) == 0\n"
            f"  out.append(([float(x) for x in ops.eleResponse(1,'forces')], [float(x) for x in ops.eleResponse(1,'sigma2')]))\n"
            f"print('RESTORE_JSON', json.dumps(out))\n"
        )
        r = subprocess.run([sys.executable, "-c", sub_code], capture_output=True, text=True)
        assert r.returncode == 0, f"3D subprocess restore failed:\n{r.stdout}\n{r.stderr}"
        rest_hist = json.loads(r.stdout.split("RESTORE_JSON ", 1)[1])
        for k, (f_r, s2_r) in enumerate(rest_hist, start=3):
            f_f, s2_f = full_hist[k]
            assert f_r == pytest.approx(f_f, rel=1e-12, abs=1e-6)
            assert s2_r == pytest.approx(s2_f, rel=1e-12, abs=1e-6)
    finally:
        ops.wipe()


def test_p4b_3d_six_digit_volume_and_min_max_agreement():
    """P4b Addendum 3 (points 1, 2, 3, 5): a 3D closed block volume typed with 6
    significant digits (1/3 * 0.2 * 0.2 -> 0.0133333) passes silently, and 3D
    volume agreement compares min vs max across present faces so whatever passes
    commit 1 still passes after any one face is removed."""
    ops_dir = os.path.dirname(ops.__file__)

    def _run_sub(code_body):
        script = (
            f"import sys; sys.path.insert(0, r'{ops_dir}'); import opensees as ops\n"
            + code_body
        )
        return subprocess.run([sys.executable, "-c", script], capture_output=True, text=True)

    # 1. 6-digit typed volume on closed 3D block (1/3 x 0.2 x 0.2 = 0.0133333333...) passes silently
    r_six = _run_sub(
        "ops.model('basic','-ndm',3,'-ndf',6)\n"
        "Lx, Ly, Lz = 1.0/3.0, 0.2, 0.2\n"
        "v6 = 0.0133333\n"
        "mat = ['-E',30e9,'-G',12e9,'-concrete',2.5e6,90e6,0.003,0.02,6e6,0.7,0,0.5,0.002,'-gf',2.5e6,150,'-gfII',450]\n"
        "ops.node(1,0,0,0)\n"
        "faces = [\n"
        "  (10, 2, ( Lx,0,0), ( Lx/2,0,0), ( 1,0,0), (0,1,0), Ly, Lz),\n"
        "  (11, 3, (-Lx,0,0), (-Lx/2,0,0), (-1,0,0), (0,1,0), Ly, Lz),\n"
        "  (12, 4, (0, Ly,0), (0, Ly/2,0), (0, 1,0), (1,0,0), Lx, Lz),\n"
        "  (13, 5, (0,-Ly,0), (0,-Ly/2,0), (0,-1,0), (1,0,0), Lx, Lz),\n"
        "  (14, 6, (0,0, Lz), (0,0, Lz/2), (0,0, 1), (1,0,0), Lx, Ly),\n"
        "  (15, 7, (0,0,-Lz), (0,0,-Lz/2), (0,0,-1), (1,0,0), Lx, Ly),\n"
        "]\n"
        "for et, nt, nc, fc, n0, t1, w1, w2 in faces:\n"
        "  ops.node(nt, *nc); ops.fix(nt,1,1,1,1,1,1)\n"
        "  ops.element('LadrunoAEMInterface3D', et, 1, nt, *fc, *n0, *t1, w1, w2, 2, 2, *mat, '-principal', v6, v6)\n"
        "ops.system('FullGeneral'); ops.numberer('Plain'); ops.constraints('Plain')\n"
        "ops.test('NormDispIncr',1e-12,10); ops.algorithm('Newton'); ops.integrator('LoadControl',1.0); ops.analysis('Static')\n"
        "assert ops.analyze(1) == 0\n"
    )
    comb_six = r_six.stdout + r_six.stderr
    assert r_six.returncode == 0, comb_six
    assert "volume" not in comb_six.lower(), f"3D 6-digit volume should pass silently, got:\n{comb_six}"

    # 2. Min-vs-max agreement in 3D:
    #    (a) V, V*(1+0.8e-5), V*(1-0.8e-5) refused on commit 1 naming min (13) and max (12)
    r_mm = _run_sub(
        "ops.model('basic','-ndm',3,'-ndf',6)\n"
        "L = 0.1; V = L**3\n"
        "mat = ['-E',30e9,'-G',12e9,'-concrete',2.5e6,90e6,0.003,0.02,6e6,0.7,0,0.5,0.002,'-gf',2.5e6,150,'-gfII',450]\n"
        "ops.node(1,0,0,0); ops.node(2,L,0,0); ops.node(3,-L,0,0); ops.node(4,0,L,0)\n"
        "for k in (2,3,4): ops.fix(k,1,1,1,1,1,1)\n"
        "ops.element('LadrunoAEMInterface3D',11,1,2, L/2,0,0, 1,0,0,0,1,0,L,L,2,2,*mat,'-principal',V,V)\n"
        "ops.element('LadrunoAEMInterface3D',12,1,3,-L/2,0,0,-1,0,0,0,1,0,L,L,2,2,*mat,'-principal',V*(1.0+0.8e-5),V)\n"
        "ops.element('LadrunoAEMInterface3D',13,1,4,0, L/2,0, 0,1,0,1,0,0,L,L,2,2,*mat,'-principal',V*(1.0-0.8e-5),V)\n"
        "ops.system('FullGeneral'); ops.numberer('Plain'); ops.constraints('Plain')\n"
        "ops.test('NormDispIncr',1e-12,10); ops.algorithm('Newton'); ops.integrator('LoadControl',1.0); ops.analysis('Static')\n"
        "print('RC', ops.analyze(1))\n"
    )
    comb_mm = r_mm.stdout + r_mm.stderr
    assert "RC -" in comb_mm, comb_mm
    assert "element 13" in comb_mm and "element 12" in comb_mm, comb_mm

    #    (b) V, V*(1+0.4e-5), V*(1-0.4e-5) passes commit 1 and passes after removing ANY one face
    L = 0.1
    V = L ** 3
    mat = ["-E", 30.0e9, "-G", 12.0e9, "-concrete", 2.5e6, 90.0e6, 0.003, 0.02, 6.0e6, 0.7, 0.0, 0.5, 0.002,
           "-gf", 2.5e6, 150.0, "-gfII", 450.0]
    try:
        for drop_tag in (11, 12, 13):
            ops.wipe(); ops.model("basic", "-ndm", 3, "-ndf", 6)
            ops.node(1, 0.0, 0.0, 0.0); ops.node(2, L, 0.0, 0.0); ops.node(3, -L, 0.0, 0.0); ops.node(4, 0.0, L, 0.0)
            for k in (2, 3, 4):
                ops.fix(k, 1, 1, 1, 1, 1, 1)
            ops.element("LadrunoAEMInterface3D", 11, 1, 2,  L / 2, 0.0, 0.0,  1, 0, 0, 0, 1, 0, L, L, 2, 2, *mat, "-principal", V, V)
            ops.element("LadrunoAEMInterface3D", 12, 1, 3, -L / 2, 0.0, 0.0, -1, 0, 0, 0, 1, 0, L, L, 2, 2, *mat, "-principal", V * (1.0 + 0.4e-5), V)
            ops.element("LadrunoAEMInterface3D", 13, 1, 4,  0.0, L / 2, 0.0,  0, 1, 0, 1, 0, 0, L, L, 2, 2, *mat, "-principal", V * (1.0 - 0.4e-5), V)
            ops.system("FullGeneral"); ops.numberer("Plain"); ops.constraints("Plain")
            ops.test("NormDispIncr", 1.0e-12, 10); ops.algorithm("Newton")
            ops.integrator("LoadControl", 1.0); ops.analysis("Static")
            assert ops.analyze(1) == 0
            ops.remove("element", drop_tag)
            assert ops.analyze(1) == 0, f"3D: removing face {drop_tag} failed a previously accepted block!"
    finally:
        ops.wipe()


def test_mode_a_3d_rayleigh_restore_elastic_and_sliding(tmp_path):
    """Issue #1469 (3D): save/restore preserves Rayleigh factors and the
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
                "ops.model('basic', '-ndm', 3, '-ndf', 6)\n"
                "ops.node(1, 0.0, 0.0, 0.0); ops.node(2, 0.0, 0.0, 1.0)\n"
                "ops.fix(1, 1, 1, 1, 1, 1, 1)\n"
                "ops.mass(2, 5000.0, 5000.0, 5000.0, 800.0, 800.0, 800.0)\n"
                "ops.element('LadrunoAEMInterface3D', 1, 1, 2,\n"
                "            0.0, 0.0, 0.5, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0,\n"
                "            1.0, 1.0, 2, 2, '-E', 3.0e9, '-G', 1.2e9)\n"
                "ops.timeSeries('Linear', 1)\n"
                "ops.pattern('Plain', 1, 1)\n"
                "ops.load(2, 3.0e7, 2.0e7, -1.0e7, 1.0e6, 1.5e6, 0.5e6)\n"
            )
        return (
            "ops.model('basic', '-ndm', 3, '-ndf', 6)\n"
            "ops.node(1, 0.0, 0.0, 0.0); ops.node(2, 0.0, 0.0, 1.0)\n"
            "ops.fix(1, 1, 1, 1, 1, 1, 1)\n"
            "ops.fix(2, 0, 0, 0, 1, 1, 1)\n"
            "ops.mass(2, 5000.0, 5000.0, 5000.0, 800.0, 800.0, 800.0)\n"
            "ops.element('LadrunoAEMInterface3D', 1, 1, 2,\n"
            "            0.0, 0.0, 0.5, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0,\n"
            "            1.0, 1.0, 2, 2, '-E', 25.0e9, '-G', 10.0e9,\n"
            "            '-concrete', 1.5e6, 30.0e6, 0.002, 0.006, 1.2e6, 0.5, 0.0, 0.05, 0.0,\n"
            "            '-gf', 1.5e6, 5000.0, '-gfII', 5000.0)\n"
            "ops.timeSeries('Constant', 1)\n"
            "ops.pattern('Plain', 1, 1)\n"
            "ops.load(2, 0.0, 0.0, -2.0e6, 0.0, 0.0, 0.0)\n"
            "ops.timeSeries('Linear', 2)\n"
            "ops.pattern('Plain', 2, 2)\n"
            "ops.load(2, 2.0e8, 1.5e8, 0.0, 0.0, 0.0, 0.0)\n"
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
            db_dir = tmp_path / f"db3d_{'slide' if sliding else 'el'}_{label}"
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
                assert cont["dmg"] > 0.0, f"3D sliding case {label} did not crack before save"
                assert cont["sep"] == 0.0, f"3D sliding case {label} separated unexpectedly"
                shear_norm = math.hypot(cont["f_save"][6], cont["f_save"][7])
                assert shear_norm > 0.95e6, f"3D sliding case {label} not sliding at save: {cont['f_save']}"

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
                        f"3D {'sliding' if sliding else 'elastic'} {label} step {step_i} {field_name}: "
                        f"rel_err={rel_err:.3e} >= 1e-12 (cont={c_vec}, rest={r_vec})"
                    )

        no_kc = max(vec_sizes_by_case[(sliding, "betaK0")])
        with_kc = max(vec_sizes_by_case[(sliding, "betaKc")])
        assert with_kc - no_kc == 144, (
            f"3D {'sliding' if sliding else 'elastic'}: expected +144 doubles for Kc, got {no_kc} -> {with_kc}"
        )
        if sliding:
            # Confirm Kc (committed sliding tangent) genuinely differs from K0 (stick tangent)
            u_k0 = first_step_disp[(True, "betaK0")]
            u_kc = first_step_disp[(True, "betaKc")]
            sep_diff = float(np.max(np.abs(u_kc - u_k0))) / max(float(np.max(np.abs(u_kc))), 1e-12)
            assert sep_diff > 0.1, f"3D sliding betaKc did not diverge from betaK0 ({sep_diff:.3e})"

    # revertToStart (reset): separate a betaKc-damped face, reset, and confirm damping matches a fresh model
    reset_src = (
        "def build_model():\n"
        "    ops.wipe()\n"
        "    ops.model('basic', '-ndm', 3, '-ndf', 6)\n"
        "    ops.node(1, 0.0, 0.0, 0.0); ops.node(2, 0.0, 0.0, 1.0)\n"
        "    ops.fix(1, 1, 1, 1, 1, 1, 1); ops.fix(2, 0, 0, 0, 1, 1, 1)\n"
        "    ops.mass(2, 5000.0, 5000.0, 5000.0, 800.0, 800.0, 800.0)\n"
        "    ops.element('LadrunoAEMInterface3D', 1, 1, 2,\n"
        "                0.0, 0.0, 0.5, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0,\n"
        "                1.0, 1.0, 2, 2, '-E', 25.0e9, '-G', 10.0e9,\n"
        "                '-concrete', 1.5e6, 30.0e6, 0.002, 0.006, 1.2e6, 0.5, 0.0, 0.001, 0.0)\n"
        "    ops.rayleigh(0.0, 0.0, 0.0, 1.5e-3)\n"
        "build_model()\n"
        "ops.timeSeries('Constant', 1); ops.pattern('Plain', 1, 1); ops.load(2, 0.0, 0.0, 5.0e6, 0.0, 0.0, 0.0)\n"
        + _analysis_setup_src()
        + "assert ops.analyze(4, 0.005) == 0\n"
        "assert float(ops.eleResponse(1, 'separated')[0]) == 1.0\n"
        "ops.remove('loadPattern', 1); ops.remove('timeSeries', 1)\n"
        "ops.reset()\n"
        "ops.wipeAnalysis()\n"
        "ops.timeSeries('Linear', 2); ops.pattern('Plain', 2, 2); ops.load(2, 4.0e6, 3.0e6, -1.0e6, 0.0, 0.0, 0.0)\n"
        + _analysis_setup_src()
        + "assert ops.analyze(1, 0.005) == 0\n"
        "rf_reset = [float(x) for x in ops.eleResponse(1, 'dampingForces')]\n"
        "u_reset = [float(x) for x in ops.nodeDisp(2)]\n"
        "build_model()\n"
        "ops.timeSeries('Linear', 2); ops.pattern('Plain', 2, 2); ops.load(2, 4.0e6, 3.0e6, -1.0e6, 0.0, 0.0, 0.0)\n"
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
    assert float(np.max(np.abs(rf_f))) > 1.0e3, f"Expected nonzero 3D betaKc damping force: {rf_f}"
    assert float(np.max(np.abs(rf_r - rf_f))) / float(np.max(np.abs(rf_f))) < 1.0e-12, (
        f"3D betaKc damping force after separate+reset diverged: reset={rf_r}, fresh={rf_f}"
    )
    assert float(np.max(np.abs(u_r - u_f))) / max(float(np.max(np.abs(u_f))), 1e-12) < 1.0e-12

    # Live restore of undamped checkpoint clears active betaKc/Kc
    db_live = tmp_path / "db3d_live"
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
    v4_dir = tmp_path / "db3d_v4"
    v4_dir.mkdir(parents=True, exist_ok=True)
    for p in (tmp_path / "db3d_el_betaK").iterdir():
        (v4_dir / p.name).write_bytes(p.read_bytes())
    id14 = v4_dir / "chk.IDs.14.1"
    raw = bytearray(id14.read_bytes())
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


def test_mode_a_3d_after_cut_table_overlap_memory_e0_and_gf_tensile():
    """#1477/#1467 (3D): post-cut compression continuity (all 3 table rows),
    3D friction with slip memory and P4a opening-cut g scaling, 2D overlap a1*a2
    & exact line-of-action moments, returning-strip e0 memory, and 3D -gf-only
    (MAT3D_GF_TENSILE) elastic post-cut compression with zero tension/shear."""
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

    def _run_steps(L, B1, B2, n1, n2, steps, extra_args=(), mu_val=mu):
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.node(1, 0.0, 0.0, 0.0)
        ops.node(2, L, 0.0, 0.0)
        ops.fix(1, 1, 1, 1, 1, 1, 1)
        ops.fix(2, 0, 0, 0, 0, 0, 0)
        args = [
            "LadrunoAEMInterface3D", 1, 1, 2,
            0.5 * L, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0,
            B1, B2, n1, n2,
            "-E", E, "-G", G,
        ]
        if extra_args:
            args.extend(extra_args)
        else:
            args.extend([
                "-concrete", ft, fc, ec0, ecu, tau0, mu_val, res_f, 0.10, 0.001,
                "-wSep", 0.002,
            ])
        ops.element(*args)
        for dof in range(1, 7):
            vals = [0.0] + [s[dof - 1] for s in steps] + [steps[-1][dof - 1]]
            ops.timeSeries("Path", dof, "-dt", 1.0, "-values", *vals)
            ops.pattern("Plain", dof, dof)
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
        B1, B2 = 0.20, 0.20
        A = B1 * B2

        # Row 1: crushing cut at 2.5*eps_cu = 0.0075 (no jump to 225 MPa; friction acts)
        r1 = _run_steps(1.0, B1, B2, 4, 4, [
            (-0.00749, 0.0, 0.0, 0.0, 0.0, 0.0),
            (-0.00751, 0.0, 0.0, 0.0, 0.0, 0.0),
            (-0.00751, 0.001, 0.0, 0.0, 0.0, 0.0),
        ])
        assert r1[0][1] == 0.0
        assert r1[0][0][6] == pytest.approx(-0.15 * fc * A, rel=1e-9)
        assert r1[1][1] == 1.0
        s_after = 0.15 * fc + E * (0.00751 - 0.0075)
        assert r1[1][0][6] == pytest.approx(-s_after * A, rel=1e-9)
        a_r1 = 1.0 - 0.001 / B1
        assert r1[2][0][6] == pytest.approx(-a_r1 * s_after * A, rel=1e-9)
        assert r1[2][0][7] == pytest.approx(mu * a_r1 * s_after * A, rel=1e-9)

        # Row 2: cut by 2 mm slip while crushed (e = 0.006 -> -a*4.5 MPa, friction mu*N, not 63 MPa!)
        r2 = _run_steps(1.0, B1, B2, 4, 4, [
            (-0.006, 0.0, 0.0, 0.0, 0.0, 0.0),
            (-0.006, 0.002, 0.0, 0.0, 0.0, 0.0),
        ])
        assert r2[1][1] == 1.0
        a_2mm = 1.0 - 0.002 / B1
        assert r2[1][0][6] == pytest.approx(-a_2mm * 0.15 * fc * A, rel=1e-9)
        assert r2[1][0][7] == pytest.approx(mu * a_2mm * 0.15 * fc * A, rel=1e-9)

        # Row 3: cut by 2 mm slip at peak (e = 0.002 -> -29.7 MPa) + 3D slip reversal memory
        r3 = _run_steps(1.0, B1, B2, 4, 4, [
            (-0.002, 0.0, 0.0, 0.0, 0.0, 0.0),
            (-0.002, 0.002, 0.0, 0.0, 0.0, 0.0),
            (-0.002, 0.002 - 2.0e-5, 0.0, 0.0, 0.0, 0.0),
            (-0.002, -0.002, 0.0, 0.0, 0.0, 0.0),
        ])
        assert r3[1][1] == 1.0
        assert r3[1][0][6] == pytest.approx(-a_2mm * fc * A, rel=1e-9)
        assert r3[1][0][7] == pytest.approx(mu * a_2mm * fc * A, rel=1e-9)
        assert (r3[1][0][7] - r3[2][0][7]) / 2.0e-5 == pytest.approx(G * A / 1.0, rel=1e-6)
        assert r3[3][0][7] == pytest.approx(-mu * a_2mm * fc * A, rel=1e-9)

        # P4a open-softening cut in 3D: g = exp(-x)/z applied on cut-while-closing step
        L_p = 0.10
        Gf_p = 100.0
        dn_open = 1.5 * (ft / E) * L_p
        eta_t = Gf_p * (E / L_p) / (ft * ft) - 0.5
        g_open = math.exp(-(1.5 - 1.0) / eta_t) / 1.5
        w_sep_p = 2.0e-4
        r_p4a = _run_steps(
            L_p, 0.20, 0.20, 4, 4,
            [(dn_open, 0.0, 0.0, 0.0, 0.0, 0.0), (-0.001 * L_p, w_sep_p, 0.0, 0.0, 0.0, 0.0)],
            extra_args=[
                "-concrete", ft, fc, ec0, ecu, tau0, mu, 0.0, 0.10, 0.001,
                "-gf", ft, Gf_p, "-wSep", w_sep_p,
            ],
        )
        assert r_p4a[1][1] == 1.0
        assert r_p4a[1][0][7] == pytest.approx(g_open * (G / L_p) * w_sep_p * 0.04, rel=1e-6)

        # 3D 2D-overlap a1*a2 and exact line-of-action moments (B1 = 0.4, B2 = 0.4, mu = 0)
        ux_ov, uy_ov, uz_ov = -0.001, 0.10, 0.08
        r_ov = _run_steps(1.0, 0.40, 0.40, 4, 4, [
            (ux_ov, uy_ov, uz_ov, 0.0, 0.0, 0.0),
        ], mu_val=0.0)
        a_ov = (1.0 - uy_ov / 0.40) * (1.0 - uz_ov / 0.40)
        fx_exp = -a_ov * _sargin(0.001) * 0.16
        assert r_ov[0][0][6] == pytest.approx(fx_exp, rel=1e-9)
        assert r_ov[0][0][7] == pytest.approx(0.0, abs=1e-9)
        assert r_ov[0][0][8] == pytest.approx(0.0, abs=1e-9)
        # Mid-frame line of action at (y = uy/2, z = uz/2) -> arm (0, -uy/2, -uz/2) from node 2:
        # M_j = arm x (fx, 0, 0) = (0, -0.5*uz*fx, +0.5*uy*fx)
        assert r_ov[0][0][10] == pytest.approx(-0.5 * uz_ov * fx_exp, rel=1e-9)
        assert r_ov[0][0][11] == pytest.approx(0.5 * uy_ov * fx_exp, rel=1e-9)

        # 3D returning-strip e0 memory (B1=0.4, B2=0.4, 4x4 strips, mu=0)
        r_e0 = _run_steps(1.0, 0.40, 0.40, 4, 4, [
            (-0.0005, 0.25, 0.0, 0.0, 0.0, 0.0),
            (-0.0015, 0.25, 0.0, 0.0, 0.0, 0.0),
            (-0.0015, 0.15, 0.0, 0.0, 0.0, 0.0),
            (0.0, 0.15, 0.0, 0.0, 0.0, 0.0),
            (-0.0015, 0.15, 0.0, 0.0, 0.0, 0.0),
        ], mu_val=0.0)
        s0_15 = _sargin(0.0015)
        assert r_e0[2][0][6] == pytest.approx(-0.5 * 0.16 * s0_15, rel=1e-9)
        assert r_e0[3][0][6] == pytest.approx(0.0, abs=1e-9)
        assert r_e0[4][0][6] == pytest.approx(-(2.5 / 4.0) * 0.16 * s0_15, rel=1e-9)

        # 3D -gf alone (MAT3D_GF_TENSILE): post-cut elastic -a*E*(e - e0), zero tension, zero shear
        r_gft = _run_steps(
            0.10, 0.20, 0.20, 4, 4,
            [
                (0.005, 0.0, 0.0, 0.0, 0.0, 0.0),         # cut step (softening tangent)
                (-0.0001, 0.05, 0.0, 0.0, 0.0, 0.0),      # post-cut: a = 0.75, e = 0.001 -> -0.75*E*0.001*A
                (0.001, 0.05, 0.0, 0.0, 0.0, 0.0),        # post-cut tension -> 0
            ],
            extra_args=["-gf", ft, 100.0, "-wSep", 0.002],
        )
        assert r_gft[0][1] == 1.0
        assert r_gft[1][0][6] == pytest.approx(-0.75 * E * 0.001 * 0.04, rel=1e-9)
        assert r_gft[1][0][7] == pytest.approx(0.0, abs=1e-9)
        assert r_gft[1][0][8] == pytest.approx(0.0, abs=1e-9)
        assert max(abs(x) for x in r_gft[2][0]) == pytest.approx(0.0, abs=1e-9)
    finally:
        ops.wipe()


def test_mode_a_3d_apart_rules_block_stress_recorder_and_cfl(tmp_path):
    """#1467/#1468 (3D): permanent apart rules (slid off closed, slid off open,
    twisted in place, turned 90 deg, all in one step), zero force/recorder/sigma2/dtcr,
    degree-map preservation, and Mode-A state code 2 on cut springs held by bars."""
    import h5py
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import aem_contracts as ac

    E, G = 30.0e9, 12.0e9
    ft, fc, ec0, ecu, tau0, mu = 2.5e6, 30.0e6, 0.002, 0.003, 3.0e6, 0.7

    def _run_case(steps, mass_n2=False, rec_path=None):
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.node(1, 0.0, 0.0, 0.0)
        ops.node(2, 0.2, 0.0, 0.0)
        ops.fix(1, 1, 1, 1, 1, 1, 1)
        ops.fix(2, 0, 0, 0, 0, 0, 0)
        if mass_n2:
            ops.mass(2, 100.0, 100.0, 100.0, 10.0, 10.0, 10.0)
        ops.element(
            "LadrunoAEMInterface3D", 1, 1, 2,
            0.1, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0,
            0.2, 0.2, 4, 4,
            "-E", E, "-G", G,
            "-concrete", ft, fc, ec0, ecu, tau0, mu, 0.0, 0.10, 0.001,
            "-wSep", 0.002,
        )
        if rec_path is not None:
            c1_path = tmp_path / f"{rec_path.stem}.aem.h5"
            ac.write_valid_aem_model(c1_path, ndm=3, block_ids=[1, 2], include_rebars=False)
            ops.recorder("ladruno", str(rec_path), "-N", "displacement", "-aemModel", str(c1_path))
        for dof in range(1, 7):
            vals = [0.0] + [s[dof - 1] for s in steps] + [steps[-1][dof - 1]]
            ops.timeSeries("Path", dof, "-dt", 1.0, "-values", *vals)
            ops.pattern("Plain", dof, dof)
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
        # 1. Slid off CLOSED in ONE step -> apart permanently; recorder & dtcr agree
        rec_apart = tmp_path / "apart_3d.ladruno"
        r_closed = _run_case([
            (-1.0e-4, 0.0, 0.22, 0.0, 0.0, 0.0),   # past B2 = 0.20 while closed
            (-1.0e-4, 0.0, 0.0, 0.0, 0.0, 0.0),    # return -> still zero
        ], mass_n2=True, rec_path=rec_apart)
        assert r_closed[0][1] == 1.0
        assert max(abs(x) for x in r_closed[0][0]) == 0.0
        assert r_closed[0][2] == 0.0
        assert max(abs(x) for x in r_closed[1][0]) == 0.0
        with h5py.File(rec_apart, "r") as hf:
            ig = hf["MODEL_STAGE[1]/RESULTS/ON_AEM_INTERFACES"]
            assert int(np.asarray(ig["STATE_CODE"][:])[-1, 0]) == 4
            assert float(np.max(np.abs(np.asarray(ig["FORCE"][:])[-1, 0]))) == 0.0

        # 2. Slid off OPEN -> NOT apart; moving back and compressing pushes again
        r_open = _run_case([
            (1.0e-3, 0.25, 0.0, 0.0, 0.0, 0.0),
            (-1.0e-4, 0.0, 0.0, 0.0, 0.0, 0.0),
        ], mass_n2=True)
        assert r_open[0][1] == 1.0
        assert r_open[0][2] > 0.0
        assert r_open[1][0][6] < -1.0e5

        # 3. Twisted in place about face normal (x-axis, 60 deg): mean(ds) == 0 -> NOT apart
        r_twist = _run_case([
            (-1.0e-4, 0.0, 0.0, math.pi / 3.0, 0.0, 0.0),
            (-1.0e-4, 0.0, 0.0, 0.0, 0.0, 0.0),
        ], mass_n2=True)
        assert r_twist[0][1] == 1.0
        assert r_twist[0][2] > 0.0
        assert r_twist[0][0][6] < -1.0e4
        assert r_twist[1][0][6] < -1.0e5

        # 4. Turned > 90 deg about y-axis (n_i . n_j <= 0) -> apart permanently
        r_turn = _run_case([
            (0.0, 0.0, 0.0, 0.0, math.radians(91.0), 0.0),
            (-1.0e-4, 0.0, 0.0, 0.0, 0.0, 0.0),
        ], mass_n2=True)
        assert r_turn[0][1] == 1.0
        assert max(abs(x) for x in r_turn[0][0]) == 0.0
        assert r_turn[0][2] == 0.0
        assert max(abs(x) for x in r_turn[1][0]) == 0.0

        # 5. Block stress (-principal) and degree-map count with a FREE middle block 2:
        # Block 1 (fixed) holds free block 2 via whole -principal face 2 (normal +x, tangents +y/+z);
        # driven block 3 sits on top of block 2 via cuttable face 1 (normal +y, tangents +x/-z).
        # Partial slip on face 1 gives non-zero compressive sigma2[0] (S_yy) on face 2; sliding past
        # B -> apart makes sigma2 drop to exactly 0 while keeping face 1 in block 2's degree count.
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.node(1, 0.0, 0.0, 0.0)
        ops.node(2, 0.2, 0.0, 0.0)
        ops.node(3, 0.2, 0.2, 0.0)
        ops.fix(1, 1, 1, 1, 1, 1, 1)
        ops.fix(3, 0, 0, 0, 0, 0, 0)
        ops.mass(2, 100.0, 100.0, 100.0, 10.0, 10.0, 10.0)
        ops.mass(3, 100.0, 100.0, 100.0, 10.0, 10.0, 10.0)
        vol = 0.2 ** 3
        ops.element(
            "LadrunoAEMInterface3D", 1, 2, 3,
            0.2, 0.1, 0.0, 0.0, 1.0, 0.0, 1.0, 0.0, 0.0,
            0.2, 0.2, 4, 4,
            "-E", E, "-G", G,
            "-concrete", ft, fc, ec0, ecu, tau0, mu, 0.0, 0.10, 0.001,
            "-wSep", 0.002,
        )
        ops.element(
            "LadrunoAEMInterface3D", 2, 1, 2,
            0.1, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0,
            0.2, 0.2, 4, 4,
            "-E", E, "-G", G,
            "-concrete", 50.0e6, 200.0e6, 0.01, 0.02, 80.0e6, 0.5, 0.0, 0.10, 0.001,
            "-gf", 50.0e6, 50000.0, "-gfII", 500000.0, "-principal", vol, vol,
        )
        dt2_before = float(ops.eleResponse(2, "dtcr")[0])
        top_steps = [
            (0.05, -5.0e-4, 0.0, 0.0, 0.0, 0.0),
            (0.25, -5.0e-4, 0.0, 0.0, 0.0, 0.0),
            (0.05, -5.0e-4, 0.0, 0.0, 0.0, 0.0),
        ]
        for dof in range(1, 7):
            vals = [0.0] + [s[dof - 1] for s in top_steps] + [top_steps[-1][dof - 1]]
            ops.timeSeries("Path", dof, "-dt", 1.0, "-values", *vals)
            ops.pattern("Plain", dof, dof)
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
        sig2_partial = [float(x) for x in ops.eleResponse(2, "sigma2")]
        assert sig2_partial[0] < -1.0e5, f"Expected non-zero 3D compressive sigma2 at partial slip, got {sig2_partial}"
        assert ops.analyze(1) == 0
        assert float(ops.eleResponse(1, "dtcr")[0]) == 0.0
        assert float(ops.eleResponse(2, "dtcr")[0]) == pytest.approx(dt2_before, rel=1e-12)
        assert max(abs(float(x)) for x in ops.eleResponse(2, "sigma2")) < 1.0e-6
        assert ops.analyze(1) == 0
        assert max(abs(float(x)) for x in ops.eleResponse(2, "sigma2")) < 1.0e-6

        # 6a. State code on cut spring held by bar (-keepRebarOnSep) after tensile crack:
        # Crack in small tensile steps -> cut -> overhang (no false 3) -> open/close/slide/stick (1, 2, 1).
        rec_sc = tmp_path / "sc_3d_tens.ladruno"
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.node(1, 0.0, 0.0, 0.0)
        ops.node(2, 0.2, 0.0, 0.0)
        ops.fix(1, 1, 1, 1, 1, 1, 1)
        ops.fix(2, 0, 0, 1, 1, 1, 1)
        ops.element(
            "LadrunoAEMInterface3D", 1, 1, 2,
            0.1, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0,
            0.2, 0.2, 4, 4,
            "-E", E, "-G", G,
            "-concrete", ft, fc, ec0, ecu, tau0, mu, 0.5, 0.10, 0.001,
            "-wSep", 0.002, "-keepRebarOnSep",
            "-rebar", 0.1, 0.0, 0.0, 1.0e-4, 1.0, 0.0, 0.0, 200.0e9, 80.0e9, 400.0e6, 500.0e6, 0.01, 0.50, 0.0, 0.0,
        )
        c1_sc = tmp_path / "sc_3d_tens.aem.h5"
        ac.write_valid_aem_model(c1_sc, ndm=3, block_ids=[1, 2], include_rebars=False)
        ops.recorder("ladruno", str(rec_sc), "-N", "displacement", "-aemModel", str(c1_sc))
        sc_steps = [
            (2.0e-5, 0.0),      # tensile crack
            (0.003, 0.0),       # cut matrix springs (bar holds)
            (-1.0e-4, 0.15),    # overhang outer strips (e0 > 0) -> 2 (never 3!)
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
            assert sc_arr[-3:] == [1, 2, 1], f"Expected [1, 2, 1] for 3D close/slide/stick, got {sc_arr}"
            assert 3 not in sc_arr, f"3D e0 > 0 triggered false crushing code 3: {sc_arr}"

        # 6b. A4 (3D): face cut in ONE step by shear (eps_max_t == 0 < ft/E), held by a bar:
        # slides (2), open (1), sticks (1), slides (2), sticks (1).
        rec_a4 = tmp_path / "sc_3d_a4.ladruno"
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.node(1, 0.0, 0.0, 0.0)
        ops.node(2, 0.2, 0.0, 0.0)
        ops.fix(1, 1, 1, 1, 1, 1, 1)
        ops.fix(2, 0, 0, 1, 1, 1, 1)
        ops.element(
            "LadrunoAEMInterface3D", 1, 1, 2,
            0.1, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0,
            0.2, 0.2, 4, 4,
            "-E", E, "-G", G,
            "-concrete", ft, fc, ec0, ecu, tau0, mu, 0.5, 0.10, 0.001,
            "-wSep", 0.002, "-keepRebarOnSep",
            "-rebar", 0.1, 0.0, 0.0, 1.0e-4, 1.0, 0.0, 0.0, 200.0e9, 80.0e9, 400.0e6, 500.0e6, 0.01, 0.50, 0.0, 0.0,
        )
        c1_a4 = tmp_path / "sc_3d_a4.aem.h5"
        ac.write_valid_aem_model(c1_a4, ndm=3, block_ids=[1, 2], include_rebars=False)
        ops.recorder("ladruno", str(rec_a4), "-N", "displacement", "-aemModel", str(c1_a4))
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
            assert sc_a4 == [2, 1, 1, 2, 1], f"A4 3D state code sequence mismatch: {sc_a4}"
    finally:
        ops.wipe()


def test_mode_a_3d_post_cut_damping_free_fall_restore_reset_and_tangent(tmp_path):
    """#1467/#1469/#1477 (3D):
      1. Free fall with betaK0 = 1e-3 after separation (pulled straight off, slid off, and -keepRebarOnSep).
      2. Apart face produces zero Rayleigh damping for betaK, betaK0, and betaKc.
      3. Save/restore in a new process of a separated face and an apart face, plus reset back to fresh.
      4. Consistent 6x6 tangent of a cut 3D face with partial 2D overlap (stick & radial slip) vs central FD."""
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

        # 1a & 1b. Free fall under gravity after separation (pulled straight off or slid off)
        for mode in ("pull", "slide"):
            ops.wipe()
            ops.model("basic", "-ndm", 3, "-ndf", 6)
            ops.node(1, 0.0, 0.0, 0.0)
            ops.node(2, 0.0, 0.0, 0.2)
            ops.fix(1, 1, 1, 1, 1, 1, 1)
            ops.fix(2, 0, 1, 0, 1, 1, 1)
            ops.mass(2, m_blk, m_blk, m_blk, 5.0, 5.0, 5.0)
            ops.element(
                "LadrunoAEMInterface3D", 1, 1, 2,
                0.0, 0.0, 0.1, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0,
                0.2, 0.2, 4, 4,
                "-E", E, "-G", G,
                "-concrete", ft, fc, ec0, ecu, tau0, mu, 0.0, 0.10, 0.001,
                "-wSep", 0.002,
            )
            ops.rayleigh(0.0, 0.0, beta_k0, 0.0)
            ops.timeSeries("Constant", 1)
            ops.pattern("Plain", 1, 1)
            if mode == "pull":
                ops.sp(2, 1, 0.0)
                ops.sp(2, 3, 0.005)
            else:
                ops.sp(2, 1, 0.25)
                ops.sp(2, 3, -1.0e-4)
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
            fz_fall = (m_blk * g_acc) if mode == "pull" else (-m_blk * g_acc)
            ops.load(2, 0.0, 0.0, fz_fall, 0.0, 0.0, 0.0)
            ops.constraints("Transformation")
            ops.numberer("Plain")
            ops.system("FullGeneral")
            ops.test("NormDispIncr", 1.0e-12, 20)
            ops.algorithm("Newton")
            ops.integrator("Newmark", 0.5, 0.25)
            ops.analysis("Transient")
            z0 = float(ops.nodeDisp(2, 3))
            dt, n_st = 0.01, 20
            for _ in range(n_st):
                assert ops.analyze(1, dt) == 0
            a_sign = 1.0 if mode == "pull" else -1.0
            v_exact_nm = a_sign * (n_st - 0.5) * g_acc * dt
            u_exact_nm = a_sign * (0.5 * n_st * (n_st - 1) + 0.25) * g_acc * dt * dt
            assert float(ops.nodeVel(2, 3)) == pytest.approx(v_exact_nm, rel=1e-12)
            assert float(ops.nodeDisp(2, 3)) - z0 == pytest.approx(u_exact_nm, rel=1e-12)
            assert max(abs(x) for x in ops.eleResponse(1, "dampingForces")) == 0.0

        # 1c. -keepRebarOnSep: matrix springs cut -> betaK0 drops to 0 while bar holds
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.node(1, 0.0, 0.0, 0.0)
        ops.node(2, 0.0, 0.0, 0.2)
        ops.fix(1, 1, 1, 1, 1, 1, 1)
        ops.fix(2, 1, 1, 0, 1, 1, 1)
        ops.mass(2, m_blk, m_blk, m_blk, 5.0, 5.0, 5.0)
        ops.element(
            "LadrunoAEMInterface3D", 1, 1, 2,
            0.0, 0.0, 0.1, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0,
            0.2, 0.2, 4, 4,
            "-E", E, "-G", G,
            "-concrete", ft, fc, ec0, ecu, tau0, mu, 0.0, 0.10, 0.001,
            "-wSep", 0.002, "-keepRebarOnSep",
            "-rebar", 0.0, 0.0, 0.1, 1.0e-5, 0.0, 0.0, 1.0, 200.0e9, 80.0e9, 400.0e6, 500.0e6, 0.01, 0.50, 0.0, 0.0,
        )
        ops.rayleigh(0.0, 0.0, beta_k0, 0.0)
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        ops.sp(2, 3, 0.003)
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
        ops.load(2, 0.0, 0.0, 1.0e4, 0.0, 0.0, 0.0)
        ops.constraints("Transformation")
        ops.numberer("Plain")
        ops.system("FullGeneral")
        ops.test("NormDispIncr", 1.0e-12, 20)
        ops.algorithm("Newton")
        ops.integrator("Newmark", 0.5, 0.25)
        ops.analysis("Transient")
        assert ops.analyze(5, 0.005) == 0
        assert abs(float(ops.nodeVel(2, 3))) > 1e-4
        assert max(abs(x) for x in ops.eleResponse(1, "dampingForces")) == 0.0

        # 2 & 3. Save/restore in new subprocess for separated and apart faces + reset back to fresh
        for case_name, is_apart in (("sep", False), ("apart", True)):
            db_dir = tmp_path / f"db3d_{case_name}"
            db_dir.mkdir(parents=True, exist_ok=True)
            db_base = str(db_dir / "chk")
            init_uy = 0.25 if is_apart else 0.05
            setup_src = (
                "def build_model():\n"
                "    ops.wipe()\n"
                "    ops.model('basic', '-ndm', 3, '-ndf', 6)\n"
                "    ops.node(1, 0.0, 0.0, 0.0); ops.node(2, 0.2, 0.0, 0.0)\n"
                "    ops.fix(1, 1, 1, 1, 1, 1, 1); ops.fix(2, 0, 0, 0, 1, 1, 1)\n"
                "    ops.mass(2, 200.0, 200.0, 200.0, 10.0, 10.0, 10.0)\n"
                "    ops.element('LadrunoAEMInterface3D', 1, 1, 2,\n"
                "                0.1, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0,\n"
                "                0.2, 0.2, 4, 4, '-E', 30.0e9, '-G', 12.0e9,\n"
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
                + "ops.timeSeries('Constant', 1); ops.pattern('Plain', 1, 1)\n"
                + f"ops.sp(2, 1, -1.0e-4); ops.sp(2, 2, {init_uy!r}); ops.sp(2, 3, 0.02)\n"
                + "ops.constraints('Transformation'); ops.numberer('Plain'); ops.system('FullGeneral')\n"
                + "ops.test('NormDispIncr', 1.0e-12, 30); ops.algorithm('Newton')\n"
                + "ops.integrator('LoadControl', 1.0); ops.analysis('Static')\n"
                + "assert ops.analyze(1) == 0\n"
                + "ops.remove('loadPattern', 1); ops.remove('timeSeries', 1); ops.wipeAnalysis()\n"
                + "ops.timeSeries('Constant', 2); ops.pattern('Plain', 2, 2)\n"
                + "ops.load(2, -4.0e5, 8.0e4, 6.0e4, 0.0, 0.0, 0.0)\n"
                + trans_src
                + f"ops.database('File', r'{db_base}')\n"
                + "assert ops.analyze(3, 0.0005) == 0\n"
                + "ops.save(1)\n"
                + "hist = []\n"
                + "for _ in range(4):\n"
                + "    assert ops.analyze(1, 0.0005) == 0\n"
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
                + "    assert ops.analyze(1, 0.0005) == 0\n"
                + "    hist.append([[float(x) for x in ops.nodeDisp(2)], [float(x) for x in ops.eleResponse(1, 'force')], [float(x) for x in ops.eleResponse(1, 'dampingForces')], float(ops.eleResponse(1, 'dtcr')[0])])\n"
                + "ops.remove('loadPattern', 2); ops.remove('timeSeries', 2)\n"
                + "ops.reset(); ops.wipeAnalysis()\n"
                + "ops.timeSeries('Linear', 3); ops.pattern('Plain', 3, 3); ops.load(2, -1.0e5, 4.0e4, 3.0e4, 0.0, 0.0, 0.0)\n"
                + trans_src
                + "assert ops.analyze(2, 0.002) == 0\n"
                + "u_rst = [float(x) for x in ops.nodeDisp(2)]\n"
                + "df_rst = [float(x) for x in ops.eleResponse(1, 'dampingForces')]\n"
                + "build_model()\n"
                + "ops.timeSeries('Linear', 3); ops.pattern('Plain', 3, 3); ops.load(2, -1.0e5, 4.0e4, 3.0e4, 0.0, 0.0, 0.0)\n"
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

        # 4. Consistent 6x6 tangent of a cut 3D face with partial 2D overlap (stick & radial slip) vs FD
        def _eval_cut_3d(u_base, do_stick):
            ops.wipe()
            ops.model("basic", "-ndm", 3, "-ndf", 6)
            ops.node(1, 0.0, 0.0, 0.0)
            ops.node(2, 1.0, 0.0, 0.0)
            ops.fix(1, 1, 1, 1, 1, 1, 1)
            ops.fix(2, 0, 0, 0, 0, 0, 0)
            ops.element(
                "LadrunoAEMInterface3D", 1, 1, 2,
                0.5, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0,
                0.4, 0.4, 4, 4,
                "-E", E, "-G", G,
                "-concrete", ft, fc, ec0, ecu, tau0, mu, 0.0, 0.10, 0.001,
                "-wSep", 0.002,
            )
            pre_u = (-0.001, 0.12, 0.08, 0.01, 0.008, -0.006) if do_stick else (-0.001, 0.05, 0.03, 0.01, 0.008, -0.006)
            steps = [pre_u, u_base]
            for dof in range(1, 7):
                vals = [0.0] + [s[dof - 1] for s in steps] + [steps[-1][dof - 1]]
                ops.timeSeries("Path", dof, "-dt", 1.0, "-values", *vals)
                ops.pattern("Plain", dof, dof)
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
            return np.asarray(ops.eleResponse(1, "force")[6:12], dtype=float)

        for do_stick, u_base in (
            (False, (-0.001, 0.12, 0.08, 0.01, 0.008, -0.006)),
            (True, (-0.00095, 0.11998, 0.07999, 0.01, 0.008, -0.006)),
        ):
            f_base = _eval_cut_3d(u_base, do_stick)
            eps_fd = 1.0e-7
            K_fd = np.zeros((6, 6), dtype=float)
            for j in range(6):
                up = list(u_base); up[j] += eps_fd
                um = list(u_base); um[j] -= eps_fd
                K_fd[:, j] = (_eval_cut_3d(tuple(up), do_stick) - _eval_cut_3d(tuple(um), do_stick)) / (2.0 * eps_fd)

            ops.wipe()
            ops.model("basic", "-ndm", 3, "-ndf", 6)
            ops.node(1, 0.0, 0.0, 0.0)
            ops.node(2, 1.0, 0.0, 0.0)
            ops.fix(1, 1, 1, 1, 1, 1, 1)
            ops.element(
                "LadrunoAEMInterface3D", 1, 1, 2,
                0.5, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0,
                0.4, 0.4, 4, 4,
                "-E", E, "-G", G,
                "-concrete", ft, fc, ec0, ecu, tau0, mu, 0.0, 0.10, 0.001,
                "-wSep", 0.002,
            )
            pre_u = (-0.001, 0.12, 0.08, 0.01, 0.008, -0.006) if do_stick else (-0.001, 0.05, 0.03, 0.01, 0.008, -0.006)
            for dof in range(1, 7):
                ops.timeSeries("Constant", dof)
                ops.pattern("Plain", dof, dof)
                ops.sp(2, dof, pre_u[dof - 1])
            ops.constraints("Transformation")
            ops.numberer("Plain")
            ops.system("FullGeneral")
            ops.test("NormDispIncr", 1.0e-12, 30)
            ops.algorithm("Newton")
            ops.integrator("LoadControl", 1.0)
            ops.analysis("Static")
            assert ops.analyze(1) == 0
            for tag in range(1, 7):
                ops.remove("loadPattern", tag)
                ops.remove("timeSeries", tag)
            ops.wipeAnalysis()
            k_stab = 1.0e10
            ops.uniaxialMaterial("Elastic", 99, k_stab)
            ops.node(99, 1.0, 0.0, 0.0)
            ops.fix(99, 1, 1, 1, 1, 1, 1)
            ops.element("zeroLength", 99, 99, 2, "-mat", 99, 99, 99, 99, 99, 99, "-dir", 1, 2, 3, 4, 5, 6)
            ops.timeSeries("Constant", 10)
            ops.pattern("Plain", 10, 10)
            ops.load(2, *[float(f_base[i] + k_stab * (u_base[i] - pre_u[i])) for i in range(6)])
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
            K_ana = np.asarray(ops.printA("-ret"), dtype=float).reshape((6, 6), order="F") - k_stab * np.eye(6)
            scale = float(np.max(np.abs(K_fd)))
            err = float(np.max(np.abs(K_ana - K_fd))) / scale
            assert err < 1.0e-5, f"3D cut tangent (stick={do_stick}) mismatch vs FD: rel_err={err:.3e}\nK_ana=\n{K_ana}\nK_fd=\n{K_fd}"
    finally:
        ops.wipe()


def test_mode_a_3d_cut_friction_slide_stop_gf_tensile_loop_and_beta_kc_bar_cut(tmp_path):
    """#1467/#1469/#1477 (3D):
      1. 3D block sliding on a cut face comes to a complete stop under Newmark + Newton
         at dt = 1 ms across several speeds and pressures (including a few kPa) with 0 failed steps.
      2. 3D -gf alone (MAT3D_GF_TENSILE): 20 mm out on B = 100 mm, pressed to 30 MPa nominal,
         slid back in 10 steps -> normal force stays constant; save/restore mid-return preserves e0 and a*;
         closed loop of slide and pressure gives back no more energy than it took.
      3. A bar cut together with the last spring gives zero betaKc damping on the next step."""
    E, G = 30.0e9, 12.0e9
    ft, fc, ec0, ecu, tau0, mu = 2.5e6, 30.0e6, 0.002, 0.003, 3.0e6, 0.7
    L, B = 0.2, 0.2
    A = B * B
    m_blk = 20.0
    dt = 1.0e-3

    try:
        # 1. Cut-friction stick margin (3D): slide and stop under Newmark + Newton at 1 ms (3 kPa..1 MPa)
        for sigma_p, v0 in ((3.0e3, 0.02), (10.0e3, 0.05), (50.0e3, 0.20), (1.0e6, 5.0)):
            ops.wipe()
            ops.model("basic", "-ndm", 3, "-ndf", 6)
            ops.node(1, 0.0, 0.0, 0.0)
            ops.node(2, 0.0, 0.0, L)
            ops.fix(1, 1, 1, 1, 1, 1, 1)
            ops.fix(2, 0, 0, 0, 1, 1, 1)
            ops.mass(2, m_blk, m_blk, m_blk, 2.0, 2.0, 2.0)
            ops.element(
                "LadrunoAEMInterface3D", 1, 1, 2,
                0.0, 0.0, 0.5 * L, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0,
                B, B, 4, 4,
                "-E", E, "-G", G,
                "-concrete", ft, fc, ec0, ecu, tau0, mu, 0.0, 0.10, 0.001,
                "-wSep", 0.002,
            )
            N_load = sigma_p * A
            ops.timeSeries("Path", 1, "-dt", 1.0, "-values", 0.0, 0.005, -sigma_p * L / E, -sigma_p * L / E)
            ops.pattern("Plain", 1, 1)
            ops.sp(2, 3, 1.0)
            ops.timeSeries("Constant", 2)
            ops.pattern("Plain", 2, 2)
            ops.sp(2, 1, 0.0)
            ops.sp(2, 2, 0.0)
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

            t_push = 0.005
            F_push = m_blk * v0 / t_push + mu * N_load
            # Oblique 3D push (0.8 x + 0.6 y) to exercise 2-component radial slip + stop
            ops.timeSeries("Constant", 3)
            ops.pattern("Plain", 3, 3)
            ops.load(2, 0.0, 0.0, -N_load, 0.0, 0.0, 0.0)
            ops.timeSeries("Path", 4, "-time", 0.0, 2.0 + t_push, 2.0 + t_push + 1.0e-6, 10.0,
                           "-values", 1.0, 1.0, 0.0, 0.0)
            ops.pattern("Plain", 4, 4)
            ops.load(2, 0.8 * F_push, 0.6 * F_push, 0.0, 0.0, 0.0, 0.0)
            ops.constraints("Plain")
            ops.numberer("Plain")
            ops.system("FullGeneral")
            ops.test("NormDispIncr", 1.0e-11, 25)
            ops.algorithm("Newton")
            ops.integrator("Newmark", 0.5, 0.25)
            ops.analysis("Transient")
            t_stop_est = m_blk * v0 / max(mu * N_load, 1.0)
            n_steps = min(max(int((t_push + 2.0 * t_stop_est) / dt) + 30, 40), 400)
            peak_v = 0.0
            u_hist = []
            for _ in range(n_steps):
                assert ops.analyze(1, dt) == 0, f"3D Newmark+Newton failed for sigma={sigma_p}, v0={v0}"
                vmag = math.hypot(float(ops.nodeVel(2, 1)), float(ops.nodeVel(2, 2)))
                peak_v = max(peak_v, vmag)
                u_hist.append((float(ops.nodeDisp(2, 1)), float(ops.nodeDisp(2, 2))))
            assert peak_v > 0.5 * v0, f"3D block never slid for sigma={sigma_p}, v0={v0}: peak_v={peak_v}"
            k_s = G * A / L
            u_stick_amp = max(1.0e-5, 10.0 * mu * N_load / k_s)
            v_stick_amp = max(0.05 * v0, 5.0 * mu * N_load / math.sqrt(k_s * m_blk))
            du_end = math.hypot(u_hist[-1][0] - u_hist[-15][0], u_hist[-1][1] - u_hist[-15][1])
            assert du_end < u_stick_amp, f"3D block kept sliding for sigma={sigma_p}, v0={v0}: du={du_end}"
            assert math.hypot(float(ops.nodeVel(2, 1)), float(ops.nodeVel(2, 2))) < v_stick_amp

        # 2a. A2 (3D -gf alone, MAT3D_GF_TENSILE): 20 mm out on B = 100 mm, pressed to 30 MPa nominal,
        # slid back in 10 steps -> normal force stays exactly -0.80 * 30 MPa * A on every step!
        L_g, B_g = 0.10, 0.10
        A_g = B_g * B_g
        e_nom = 30.0e6 / E  # 0.001
        for n_sp in (1, 4):
            ops.wipe()
            ops.model("basic", "-ndm", 3, "-ndf", 6)
            ops.node(1, 0.0, 0.0, 0.0)
            ops.node(2, L_g, 0.0, 0.0)
            ops.fix(1, 1, 1, 1, 1, 1, 1)
            ops.fix(2, 0, 0, 1, 1, 1, 1)
            ops.element(
                "LadrunoAEMInterface3D", 1, 1, 2,
                0.5 * L_g, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0,
                B_g, B_g, n_sp, n_sp,
                "-E", E, "-G", G,
                "-gf", ft, 100.0, "-wSep", 0.002,
            )
            # Step 1: open & cut; Step 2: 20 mm out & pressed to 30 MPa nominal; Steps 3..12: back in 10 steps
            g_steps = [(0.005, 0.020), (-e_nom * L_g, 0.020)]
            for k in range(1, 11):
                g_steps.append((-e_nom * L_g, 0.020 * (10 - k) / 10.0))
            for ts_tag, dof, col in ((1, 1, 0), (2, 2, 1)):
                vals = [0.0] + [s[col] for s in g_steps] + [g_steps[-1][col]]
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
            expected_N = -0.80 * 30.0e6 * A_g
            for step_i, _ in enumerate(g_steps):
                assert ops.analyze(1) == 0
                if step_i >= 1:
                    fx = float(ops.eleResponse(1, "force")[6])
                    assert fx == pytest.approx(expected_N, rel=1e-9), (
                        f"3D MAT3D_GF_TENSILE n={n_sp} step {step_i}: force jumped from {expected_N} to {fx}"
                    )

        # 2b. A2 closed loop of slide and pressure: gives back no more energy than it took (work >= 0)
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.node(1, 0.0, 0.0, 0.0)
        ops.node(2, L_g, 0.0, 0.0)
        ops.fix(1, 1, 1, 1, 1, 1, 1)
        ops.fix(2, 0, 0, 1, 1, 1, 1)
        ops.element(
            "LadrunoAEMInterface3D", 1, 1, 2,
            0.5 * L_g, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0,
            B_g, B_g, 4, 4,
            "-E", E, "-G", G,
            "-gf", ft, 100.0, "-wSep", 0.002,
        )
        # Cut open first, move to unloaded start (0, 0.03), then close loop:
        # press to -2e-4 -> slide in to 0 -> unload to 0 -> slide back out to 0.03
        loop_steps = [(0.005, 0.03), (0.0, 0.03)]
        n_seg = 20
        for k in range(1, n_seg + 1):
            loop_steps.append((-2.0e-4 * k / n_seg, 0.03))
        for k in range(1, n_seg + 1):
            loop_steps.append((-2.0e-4, 0.03 * (n_seg - k) / n_seg))
        for k in range(1, n_seg + 1):
            loop_steps.append((-2.0e-4 * (n_seg - k) / n_seg, 0.0))
        for k in range(1, n_seg + 1):
            loop_steps.append((0.0, 0.03 * k / n_seg))
        for ts_tag, dof, col in ((1, 1, 0), (2, 2, 1)):
            vals = [0.0] + [s[col] for s in loop_steps] + [loop_steps[-1][col]]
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
        u_loop = []
        f_loop = []
        for idx, (ux_v, uy_v) in enumerate(loop_steps):
            assert ops.analyze(1) == 0
            if idx >= 1:
                rf = ops.eleResponse(1, "force")
                u_loop.append((ux_v, uy_v))
                f_loop.append((float(rf[6]), float(rf[7])))
        work_loop = sum(
            0.5 * (f_loop[i][0] + f_loop[i - 1][0]) * (u_loop[i][0] - u_loop[i - 1][0])
            + 0.5 * (f_loop[i][1] + f_loop[i - 1][1]) * (u_loop[i][1] - u_loop[i - 1][1])
            for i in range(1, len(u_loop))
        )
        assert work_loop >= -1.0e-9, f"3D MAT3D_GF_TENSILE loop created energy: work={work_loop}"

        # 2c. Save/restore in a new subprocess mid-return preserves both non-zero e0 and gam_p1/gam_p2 (a*)
        ops_dir = os.path.dirname(ops.__file__)
        db_dir = tmp_path / "db3d_gft_astar"
        db_dir.mkdir(parents=True, exist_ok=True)
        db_base = str(db_dir / "chk")
        save_script = (
            f"import os, sys; os.environ['LADRUNO_OPENSEES_QUIET']='1'\n"
            f"sys.path.insert(0, r'{ops_dir}')\n"
            f"if hasattr(os, 'add_dll_directory'): os.add_dll_directory(r'{ops_dir}')\n"
            "import opensees as ops\n"
            "ops.wipe(); ops.model('basic', '-ndm', 3, '-ndf', 6)\n"
            "ops.node(1, 0.0, 0.0, 0.0); ops.node(2, 0.1, 0.0, 0.0)\n"
            "ops.fix(1, 1, 1, 1, 1, 1, 1); ops.fix(2, 0, 0, 1, 1, 1, 1)\n"
            "ops.element('LadrunoAEMInterface3D', 1, 1, 2, 0.05, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0,\n"
            "            0.1, 0.1, 2, 2, '-E', 30.0e9, '-G', 12.0e9, '-gf', 2.5e6, 100.0, '-wSep', 0.002)\n"
            "ops.timeSeries('Path', 1, '-dt', 1.0, '-values', 0.0, 0.005, -1.0e-4, -1.0e-4, -1.0e-4, -1.0e-4)\n"
            "ops.pattern('Plain', 1, 1); ops.sp(2, 1, 1.0)\n"
            "ops.timeSeries('Path', 2, '-dt', 1.0, '-values', 0.0, 0.02, 0.02, 0.015, 0.01, 0.01)\n"
            "ops.pattern('Plain', 2, 2); ops.sp(2, 2, 1.0)\n"
            "ops.constraints('Transformation'); ops.numberer('Plain'); ops.system('FullGeneral')\n"
            "ops.test('NormDispIncr', 1.0e-12, 30); ops.algorithm('Newton')\n"
            "ops.integrator('LoadControl', 1.0); ops.analysis('Static')\n"
            f"ops.database('File', r'{db_base}')\n"
            "assert ops.analyze(3) == 0\n"
            "ops.save(1)\n"
            "assert ops.analyze(1) == 0\n"
            "print('FX', float(ops.eleResponse(1, 'force')[6]))\n"
        )
        r_sv = subprocess.run([sys.executable, "-c", save_script], capture_output=True, text=True)
        assert r_sv.returncode == 0, r_sv.stderr
        fx_cont = float(r_sv.stdout.split("FX ", 1)[1])
        rest_script = (
            f"import os, sys; os.environ['LADRUNO_OPENSEES_QUIET']='1'\n"
            f"sys.path.insert(0, r'{ops_dir}')\n"
            f"if hasattr(os, 'add_dll_directory'): os.add_dll_directory(r'{ops_dir}')\n"
            "import opensees as ops\n"
            f"ops.database('File', r'{db_base}')\n"
            "ops.restore(1)\n"
            "ops.constraints('Transformation'); ops.numberer('Plain'); ops.system('FullGeneral')\n"
            "ops.test('NormDispIncr', 1.0e-12, 30); ops.algorithm('Newton')\n"
            "ops.integrator('LoadControl', 1.0); ops.analysis('Static')\n"
            "assert ops.analyze(1) == 0\n"
            "print('FX', float(ops.eleResponse(1, 'force')[6]))\n"
        )
        r_rs = subprocess.run([sys.executable, "-c", rest_script], capture_output=True, text=True)
        assert r_rs.returncode == 0, r_rs.stderr
        fx_rest = float(r_rs.stdout.split("FX ", 1)[1])
        assert fx_cont == pytest.approx(-0.80 * 30.0e6 * A_g, rel=1e-9)
        assert fx_rest == pytest.approx(fx_cont, rel=1e-12)

        # 3. A3 (3D): bar cut with the last spring gives zero betaKc damping force on the very next step
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.node(1, 0.0, 0.0, 0.0)
        ops.node(2, 0.0, 0.0, L)
        ops.fix(1, 1, 1, 1, 1, 1, 1)
        ops.fix(2, 1, 1, 0, 1, 1, 1)
        ops.mass(2, 19.0, 19.0, 19.0, 1.0, 1.0, 1.0)
        ops.element(
            "LadrunoAEMInterface3D", 1, 1, 2,
            0.0, 0.0, 0.5 * L, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0,
            B, B, 4, 4,
            "-E", E, "-G", G,
            "-concrete", ft, fc, ec0, ecu, tau0, mu, 0.0, 0.10, 0.001,
            "-wSep", 0.002,
            "-rebar", 0.0, 0.0, 0.5 * L, 2.0e-4, 0.0, 0.0, 1.0, 200.0e9, 80.0e9, 400.0e6, 500.0e6, 0.01, 0.50, 0.0, 0.0,
        )
        ops.rayleigh(0.0, 0.0, 0.0, 1.0e-3)
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        ops.sp(2, 3, 0.005)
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
        ops.load(2, 0.0, 0.0, 19.0 * 9.81, 0.0, 0.0, 0.0)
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
        assert float(ops.nodeVel(2, 3)) == pytest.approx(0.5 * 9.81 * dt_kc, rel=1e-12)
    finally:
        ops.wipe()


