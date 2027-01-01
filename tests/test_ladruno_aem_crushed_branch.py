"""Verification suite for Mode-A crushed-joint compaction branch options
(-compactEps, -compactRatio) in LadrunoAEMInterface2D and LadrunoAEMInterface3D.

Specified in ADR 310 D10 item 1
(Ladruno_implementation/310_aem_stage1_domain_native_hybrid_contact_adr.md):
  - Test 1 (single-build part): explicit default start (including 1-ULP
    rounding) and ratio=1 match no-options forces and saved DB bytes across
    paths 2, 6b, 6c, 7, and Newmark
  - Test 2: full 6-column stress path table in 2D and 3D, plain and with
    -gf -principal
  - Test 3: consistent tangent vs central finite differences (loading,
    unloading, reloading, zero stress, slip/friction/partial overlap, e0 > 0
    overhang memory, exact e' == eps_max_c -> k*E) and free-joint Newton
    overshoot equilibrium
  - Test 4: save/restore (before step 1 and at 0.0200, 0.0199, 0.0190) in a
    fresh process across 4 cases including Newmark + betaKc with nonzero
    damping reaction, plus in-place field reset on a no-options restore
  - Test 5: explicit criticalTimeStep invariance across k = 1, 0.1, 0.01
    with G = 5 GPa
  - Test 6: cut before crushing (tension, shear slip, slide out/back) and
    explicit Coulomb friction force at 13 mm slip
  - Test 7: unloading energy recovery from e = 0.02 to 0 in 2000 steps
  - Test 8: cut strain, rebar cutting, and 2D/3D recorder STATE_CODE stay at
    2.5 * eps_cu
  - Test 9: guided 15-block column impact (k = 1, 0.1, 0.01)
  - Test 10: parser, Mode-F, and tampered-database refusals + option ordering
"""

from __future__ import annotations

import json
import os
import struct
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

pytestmark = pytest.mark.zone_a

TESTS_DIR = Path(__file__).resolve().parent
if str(TESTS_DIR) not in sys.path:
    sys.path.insert(0, str(TESTS_DIR))
from _engine import NOT_BUILT, bind_worktree_engine, engine_dir  # noqa: E402

os.environ["LADRUNO_OPENSEES_QUIET"] = "1"
_DIST = engine_dir()
if _DIST is None:
    pytest.skip(NOT_BUILT, allow_module_level=True)
ops = bind_worktree_engine(_DIST)
ENGINE_DIR = Path(ops.__file__).resolve().parent

# ---------------------------------------------------------------------------
# Shared geometry and material constants (ADR 310 D10 item 1)
# ---------------------------------------------------------------------------
E_MOD = 30.0e9
G_MOD = 12.5e9
FT = 2.5e6
FC = 30.0e6
EPS_C0 = 0.002
EPS_CU = 0.003
TAU0 = 4.0e6
MU = 0.7
RES_SHEAR = 0.25
EPS_SEP = 0.1
T_SOFT_EPS = 0.002
W_SEP = 0.002

L_JOINT = 0.05
B_FACE = 0.05
T_FACE = 0.1
AREA_FACE = B_FACE * T_FACE  # 0.005 m^2 -> Force in kN = 5 * stress in MPa
VOL_BLOCK = L_JOINT * B_FACE * T_FACE  # 2.5e-4 m^3
N_SP_2D = 10
N_SP_3D = (10, 10)

CONCRETE_BASE = [
    FT, FC, EPS_C0, EPS_CU, TAU0, MU, RES_SHEAR, EPS_SEP, T_SOFT_EPS
]

# Test 2 path: strains and expected compressive stresses in MPa
TEST2_STRAINS = [
    0.0020,
    0.0030,
    0.0074,
    0.0080,
    0.0100,
    0.0200,
    0.0199,
    0.0195,
    0.0190,
    0.0100,
    0.0195,
    0.0200,
    0.0300,
]

TEST2_CASES = [
    ("k=1", [], [30.0, 4.5, 4.5, 19.5, 79.5, 379.5, 376.5, 364.5, 349.5, 79.5, 364.5, 379.5, 679.5]),
    ("k=0.1", ["-compactRatio", 0.1], [30.0, 4.5, 4.5, 6.0, 12.0, 42.0, 39.0, 27.0, 12.0, 0.0, 27.0, 42.0, 72.0]),
    ("k=0.01", ["-compactRatio", 0.01], [30.0, 4.5, 4.5, 4.65, 5.25, 8.25, 5.25, 0.0, 0.0, 0.0, 0.0, 8.25, 11.25]),
    (
        "start=0.01,k=0.1",
        ["-compactEps", 0.01, "-compactRatio", 0.1],
        [30.0, 4.5, 4.5, 4.5, 4.5, 34.5, 31.5, 19.5, 4.5, 0.0, 19.5, 34.5, 64.5],
    ),
    (
        "start=0.01,k=0.01",
        ["-compactEps", 0.01, "-compactRatio", 0.01],
        [30.0, 4.5, 4.5, 4.5, 4.5, 7.5, 4.5, 0.0, 0.0, 0.0, 0.0, 7.5, 10.5],
    ),
    (
        "start=0.10,k=0.01",
        ["-compactEps", 0.10, "-compactRatio", 0.01],
        [
            30.0, 4.5, 4.5, 4.5, 4.5, 4.5,
            4.235292491, 3.176462456, 1.852924912,
            0.0, 3.176462456, 4.5, 4.5,
        ],
    ),
]


def _build_joint(
    dim: int,
    extra_opts: list | None = None,
    *,
    G: float = G_MOD,
    eps_cu: float = EPS_CU,
    w_sep: float = W_SEP,
    with_gf_principal: bool = False,
    with_rebar: bool = False,
    with_mass: bool = False,
    fix_node1: bool = True,
    fix_node2_trans: bool = False,
    fix_uy: bool = False,
    pre_concrete_opts: list | None = None,
):
    """Build the standard 0.05 x 0.05 x 0.1 m two-block joint in 2D or 3D."""
    ops.wipe()
    conc = list(CONCRETE_BASE)
    conc[3] = eps_cu
    uy_fix = 1 if fix_uy else 0
    if dim == 2:
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0)
        ops.node(2, L_JOINT, 0.0)
        if fix_node1:
            ops.fix(1, 1, 1, 1)
        if fix_node2_trans:
            ops.fix(2, 1, 1, 1)
        else:
            ops.fix(2, 0, uy_fix, 1)
        if with_mass:
            m = 2400.0 * VOL_BLOCK
            iz = m * (L_JOINT**2 + B_FACE**2) / 12.0
            ops.mass(1, m, m, iz)
            ops.mass(2, m, m, iz)
        args = [
            "LadrunoAEMInterface2D", 1, 1, 2,
            0.5 * L_JOINT, -0.5 * B_FACE, 0.5 * L_JOINT, 0.5 * B_FACE,
            T_FACE, N_SP_2D,
            "-E", E_MOD, "-G", G,
        ]
        if pre_concrete_opts:
            args.extend(pre_concrete_opts)
        args.extend(["-concrete", *conc, "-wSep", w_sep])
        if with_gf_principal:
            args.extend(["-gf", 100.0, "-principal", VOL_BLOCK, VOL_BLOCK])
        if with_rebar:
            args.extend([
                "-rebar", 0.5 * L_JOINT, 0.0, 1.0e-4, 1.0, 0.0,
                200.0e9, 77.0e9, 420.0e6, 550.0e6, 0.01, 0.12, 0.2, 0.1,
            ])
        if extra_opts:
            args.extend(extra_opts)
        ops.element(*args)
    else:
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.node(1, 0.0, 0.0, 0.0)
        ops.node(2, L_JOINT, 0.0, 0.0)
        if fix_node1:
            ops.fix(1, 1, 1, 1, 1, 1, 1)
        if fix_node2_trans:
            ops.fix(2, 1, 1, 1, 1, 1, 1)
        else:
            ops.fix(2, 0, uy_fix, 1, 1, 1, 1)
        if with_mass:
            m = 2400.0 * VOL_BLOCK
            ix = m * (B_FACE**2 + T_FACE**2) / 12.0
            iy = m * (L_JOINT**2 + T_FACE**2) / 12.0
            iz = m * (L_JOINT**2 + B_FACE**2) / 12.0
            ops.mass(1, m, m, m, ix, iy, iz)
            ops.mass(2, m, m, m, ix, iy, iz)
        args = [
            "LadrunoAEMInterface3D", 1, 1, 2,
            0.5 * L_JOINT, 0.0, 0.0,
            1.0, 0.0, 0.0,
            0.0, 1.0, 0.0,
            B_FACE, T_FACE, N_SP_3D[0], N_SP_3D[1],
            "-E", E_MOD, "-G", G,
        ]
        if pre_concrete_opts:
            args.extend(pre_concrete_opts)
        args.extend(["-concrete", *conc, "-wSep", w_sep])
        if with_gf_principal:
            args.extend(["-gf", FT, 100.0, "-principal", VOL_BLOCK, VOL_BLOCK])
        if with_rebar:
            args.extend([
                "-rebar", 0.5 * L_JOINT, 0.0, 0.0, 1.0e-4, 1.0, 0.0, 0.0,
                200.0e9, 77.0e9, 420.0e6, 550.0e6, 0.01, 0.12, 0.2, 0.1,
            ])
        if extra_opts:
            args.extend(extra_opts)
        ops.element(*args)


def _run_disp_path(
    dim: int,
    steps: list[tuple[float, float]],
    extra_opts: list | None = None,
    *,
    eps_cu: float = EPS_CU,
    w_sep: float = W_SEP,
    with_gf_principal: bool = False,
    with_rebar: bool = False,
    pre_concrete_opts: list | None = None,
    save_at_step: tuple[int, Path] | None = None,
):
    """Prescribe (ux, uy) on node 2 with one commit per entry."""
    _build_joint(
        dim,
        extra_opts,
        eps_cu=eps_cu,
        w_sep=w_sep,
        with_gf_principal=with_gf_principal,
        with_rebar=with_rebar,
        pre_concrete_opts=pre_concrete_opts,
    )
    ux_v = [0.0] + [s[0] for s in steps] + [steps[-1][0]]
    uy_v = [0.0] + [s[1] for s in steps] + [steps[-1][1]]
    ops.timeSeries("Path", 1, "-dt", 1.0, "-values", *ux_v)
    ops.pattern("Plain", 1, 1)
    ops.sp(2, 1, 1.0)
    ops.timeSeries("Path", 2, "-dt", 1.0, "-values", *uy_v)
    ops.pattern("Plain", 2, 2)
    ops.sp(2, 2, 1.0)

    ops.constraints("Transformation")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", 1.0e-12, 20)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")

    if save_at_step is not None:
        save_idx, db_prefix = save_at_step
        ops.database("File", str(db_prefix))
    else:
        save_idx = -1

    j_offset = 3 if dim == 2 else 6
    results = []
    for idx, _ in enumerate(steps):
        assert ops.analyze(1) == 0, f"analyze failed at step {idx}"
        f = [float(x) for x in ops.eleResponse(1, "force")]
        results.append({
            "comp_N": -f[j_offset],
            "shear_N": f[j_offset + 1],
            "force": f,
            "separated": float(ops.eleResponse(1, "separated")[0]),
            "damage": float(ops.eleResponse(1, "damage")[0]),
        })
        if idx == save_idx:
            ops.save(1)
    return results


def _run_py_subprocess(code: str, timeout: int = 120) -> subprocess.CompletedProcess[str]:
    """Run a child Python process bound to the exact same engine folder as the parent."""
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["LADRUNO_OPENSEES_QUIET"] = "1"
    preamble = (
        "import os, sys\n"
        f"D = r'{ENGINE_DIR}'\n"
        "os.environ['PATH'] = D + os.pathsep + os.environ.get('PATH', '')\n"
        "if hasattr(os, 'add_dll_directory'): os.add_dll_directory(D)\n"
        "sys.path.insert(0, D)\n"
        "import opensees as ops\n"
    )
    return subprocess.run(
        [sys.executable, "-"],
        input=preamble + code,
        capture_output=True,
        text=True,
        env=env,
        timeout=timeout,
    )


def _double_bits(vals: list[float]) -> bytes:
    return struct.pack(f"<{len(vals)}d", *vals)


def _sub_joint_builder_code(
    dim: int,
    opts: list,
    with_mass: bool = False,
    eps_cu: float = EPS_CU,
    w_sep: float = W_SEP,
    fix_uy: bool = True,
    mass_val: float | None = None,
) -> str:
    conc = list(CONCRETE_BASE)
    conc[3] = eps_cu
    conc_str = ", ".join(repr(x) for x in conc)
    opts_str = ", ".join(repr(x) for x in opts)
    opt_tail = (", " + opts_str) if opts_str else ""
    uy_fix = 1 if fix_uy else 0
    m = (2400.0 * VOL_BLOCK) if mass_val is None else mass_val
    if dim == 2:
        iz = m * (L_JOINT**2 + B_FACE**2) / 12.0
        mass_code = (
            f"ops.mass(1, {m!r}, {m!r}, {iz!r}); ops.mass(2, {m!r}, {m!r}, {iz!r})\n"
            if with_mass
            else ""
        )
        return (
            "ops.wipe()\n"
            "ops.model('basic', '-ndm', 2, '-ndf', 3)\n"
            f"ops.node(1, 0.0, 0.0); ops.node(2, {L_JOINT!r}, 0.0)\n"
            f"ops.fix(1, 1, 1, 1); ops.fix(2, 0, {uy_fix}, 1)\n"
            + mass_code
            + f"ops.element('LadrunoAEMInterface2D', 1, 1, 2, {0.5*L_JOINT!r}, {-0.5*B_FACE!r}, "
            f"{0.5*L_JOINT!r}, {0.5*B_FACE!r}, {T_FACE!r}, {N_SP_2D}, "
            f"'-E', {E_MOD!r}, '-G', {G_MOD!r}, '-concrete', {conc_str}, '-wSep', {w_sep!r}{opt_tail})\n"
        )
    ix = m * (B_FACE**2 + T_FACE**2) / 12.0
    iy = m * (L_JOINT**2 + T_FACE**2) / 12.0
    iz = m * (L_JOINT**2 + B_FACE**2) / 12.0
    mass_code = (
        f"ops.mass(1, {m!r}, {m!r}, {m!r}, {ix!r}, {iy!r}, {iz!r}); "
        f"ops.mass(2, {m!r}, {m!r}, {m!r}, {ix!r}, {iy!r}, {iz!r})\n"
        if with_mass
        else ""
    )
    return (
        "ops.wipe()\n"
        "ops.model('basic', '-ndm', 3, '-ndf', 6)\n"
        f"ops.node(1, 0.0, 0.0, 0.0); ops.node(2, {L_JOINT!r}, 0.0, 0.0)\n"
        f"ops.fix(1, 1, 1, 1, 1, 1, 1); ops.fix(2, 0, {uy_fix}, 1, 1, 1, 1)\n"
        + mass_code
        + f"ops.element('LadrunoAEMInterface3D', 1, 1, 2, {0.5*L_JOINT!r}, 0.0, 0.0, "
        f"1.0, 0.0, 0.0, 0.0, 1.0, 0.0, {B_FACE!r}, {T_FACE!r}, {N_SP_3D[0]}, {N_SP_3D[1]}, "
        f"'-E', {E_MOD!r}, '-G', {G_MOD!r}, '-concrete', {conc_str}, '-wSep', {w_sep!r}{opt_tail})\n"
    )


# ---------------------------------------------------------------------------
# Test 1 (single-build part): explicit default start & ratio=1 keep exact bits
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("dim", [2, 3])
@pytest.mark.parametrize(
    "eps_cu,start_str",
    [
        (0.003, 0.0075),
        (0.0021, 0.00525),
        (0.0027, 0.00675),
    ],
)
def test_1_explicit_default_options_match_no_options_bit_for_bit(
    dim: int, eps_cu: float, start_str: float, tmp_path: Path
):
    """-compactRatio 1 with -compactEps at 2.5*eps_cu (including 1-ULP cases)
    gives identical force bits and identical saved database bytes as no option."""
    db_def = tmp_path / f"d{dim}_def_{eps_cu}"
    db_opt = tmp_path / f"d{dim}_opt_{eps_cu}"
    db_def.mkdir()
    db_opt.mkdir()

    vals = [0.0] + [-e * L_JOINT for e in TEST2_STRAINS] + [-TEST2_STRAINS[-1] * L_JOINT]

    def _run_save_sub(opts: list, db_dir: Path) -> list[dict]:
        src = (
            "import json\n"
            + _sub_joint_builder_code(dim, opts, eps_cu=eps_cu, fix_uy=True)
            + f"ops.timeSeries('Path', 1, '-dt', 1.0, '-values', {vals!r})\n"
            + "ops.pattern('Plain', 1, 1); ops.sp(2, 1, 1.0)\n"
            + "ops.constraints('Transformation'); ops.numberer('Plain'); ops.system('FullGeneral')\n"
            + "ops.test('NormDispIncr', 1e-12, 20); ops.algorithm('Newton')\n"
            + "ops.integrator('LoadControl', 1.0); ops.analysis('Static')\n"
            + f"ops.database('File', r'{db_dir / 'chk'}')\n"
            + "out = []\n"
            + f"for i in range({len(TEST2_STRAINS)}):\n"
            + "    assert ops.analyze(1) == 0\n"
            + "    out.append({'force': [float(x) for x in ops.eleResponse(1, 'force')], "
            + "'sep': float(ops.eleResponse(1, 'separated')[0]), "
            + "'dmg': float(ops.eleResponse(1, 'damage')[0])})\n"
            + "    if i == 5: ops.save(1)\n"
            + "print('OUT_JSON', json.dumps(out))\n"
        )
        p = _run_py_subprocess(src)
        assert p.returncode == 0, p.stdout + p.stderr
        return json.loads(p.stdout.split("OUT_JSON ", 1)[1])

    r_def = _run_save_sub([], db_def)
    r_opt = _run_save_sub(["-compactEps", start_str, "-compactRatio", 1.0], db_opt)

    for i, (a, b) in enumerate(zip(r_def, r_opt)):
        assert _double_bits(a["force"]) == _double_bits(b["force"]), (
            f"dim={dim} eps_cu={eps_cu} step={i}: force bits differ"
        )
        assert a["sep"] == b["sep"]
        assert a["dmg"] == b["dmg"]

    def_files = sorted(p.name for p in db_def.iterdir())
    opt_files = sorted(p.name for p in db_opt.iterdir())
    assert def_files == opt_files, f"DB file set differs: {def_files} vs {opt_files}"
    for name in def_files:
        assert (db_def / name).read_bytes() == (db_opt / name).read_bytes(), (
            f"dim={dim} eps_cu={eps_cu}: saved DB file {name} differs"
        )


@pytest.mark.parametrize("dim", [2, 3])
def test_1b_explicit_default_paths_6b_6c_7_and_newmark(dim: int, tmp_path: Path):
    """Explicit default (-compactEps 0.0075 -compactRatio 1.0) matches no options
    bit-for-bit on paths 6b, 6c, 7, and a free-mass Newmark + betaKc run."""
    opt_default = ["-compactEps", 0.0075, "-compactRatio", 1.0]

    steps_6b = [(-0.001 * L_JOINT, 0.0), (-0.001 * L_JOINT, 1.0e-4)] + [
        (-e * L_JOINT, 1.0e-4) for e in TEST2_STRAINS
    ]
    steps_6c = [
        (-0.002 * L_JOINT, 0.0), (-0.003 * L_JOINT, 0.0), (-0.0074 * L_JOINT, 0.0),
        (-0.02 * L_JOINT, 0.0), (-0.05 * L_JOINT, 0.0), (-0.05 * L_JOINT, 0.012),
        (-0.05 * L_JOINT, 0.0), (-0.06 * L_JOINT, 0.0), (-0.095 * L_JOINT, 0.0),
        (-0.10 * L_JOINT, 0.0),
    ]
    steps_7 = [(-e * L_JOINT, 0.0) for e in (0.002, 0.003, 0.0074, 0.02)] + [
        (-0.02 * (1.0 - i / 2000) * L_JOINT, 0.0) for i in range(1, 2001)
    ]

    for tag_name, steps, wsep, save_idx in (
        ("6b", steps_6b, 5.0e-5, 7),
        ("6c", steps_6c, W_SEP, 6),
        ("7", steps_7, W_SEP, -1),
    ):
        ux = [0.0] + [s[0] for s in steps] + [steps[-1][0]]
        uy = [0.0] + [s[1] for s in steps] + [steps[-1][1]]
        hex_out = {}
        dirs = {}
        for label, opts in (("def", []), ("opt", opt_default)):
            d = tmp_path / f"d{dim}_{tag_name}_{label}"
            d.mkdir()
            dirs[label] = d
            src = (
                "import struct\n"
                + _sub_joint_builder_code(dim, opts, w_sep=wsep, fix_uy=False)
                + f"ops.timeSeries('Path', 1, '-dt', 1.0, '-values', {ux!r}); ops.pattern('Plain', 1, 1); ops.sp(2, 1, 1.0)\n"
                + f"ops.timeSeries('Path', 2, '-dt', 1.0, '-values', {uy!r}); ops.pattern('Plain', 2, 2); ops.sp(2, 2, 1.0)\n"
                + "ops.constraints('Transformation'); ops.numberer('Plain'); ops.system('FullGeneral')\n"
                + "ops.test('NormDispIncr', 1e-12, 20); ops.algorithm('Newton')\n"
                + "ops.integrator('LoadControl', 1.0); ops.analysis('Static')\n"
                + (f"ops.database('File', r'{d / 'chk'}')\n" if save_idx >= 0 else "")
                + "raw = bytearray()\n"
                + f"for i in range({len(steps)}):\n"
                + "    assert ops.analyze(1) == 0\n"
                + "    f = ops.eleResponse(1, 'force')\n"
                + "    raw.extend(struct.pack(f'<{len(f)}d', *f))\n"
                + (f"    if i == {save_idx}: ops.save(1)\n" if save_idx >= 0 else "")
                + "print('HEX', raw.hex())\n"
            )
            p = _run_py_subprocess(src)
            assert p.returncode == 0, p.stdout + p.stderr
            hex_out[label] = p.stdout.split("HEX ", 1)[1].strip()
        assert hex_out["def"] == hex_out["opt"], f"dim={dim} path {tag_name} force bits differ"
        if save_idx >= 0:
            fa = sorted(p.name for p in dirs["def"].iterdir())
            fb = sorted(p.name for p in dirs["opt"].iterdir())
            assert fa == fb
            for name in fa:
                assert (dirs["def"] / name).read_bytes() == (dirs["opt"] / name).read_bytes(), (
                    f"dim={dim} path {tag_name} DB file {name} differs"
                )

    # Newmark transient run with free node 2, mass, initial velocity, and betaKc
    nk_hex = {}
    nk_dirs = {}
    dt = 2.0e-4
    load_tail = "(-2.2e6, 0.0, 0.0)" if dim == 2 else "(-2.2e6, 0.0, 0.0, 0.0, 0.0, 0.0)"
    pre_vals = [0.0] + [-e * L_JOINT for e in (0.002, 0.003, 0.0074, 0.02)] + [-0.02 * L_JOINT]
    for label, opts in (("def", []), ("opt", opt_default)):
        d = tmp_path / f"d{dim}_nk_{label}"
        d.mkdir()
        nk_dirs[label] = d
        src = (
            "import struct\n"
            + _sub_joint_builder_code(dim, opts, with_mass=True, mass_val=20.0, fix_uy=True)
            + "ops.rayleigh(0.0, 0.0, 0.0, 1.0e-3)\n"
            + f"ops.timeSeries('Path', 1, '-dt', 1.0, '-values', {pre_vals!r})\n"
            + "ops.pattern('Plain', 1, 1); ops.sp(2, 1, 1.0)\n"
            + "ops.constraints('Transformation'); ops.numberer('Plain'); ops.system('FullGeneral')\n"
            + "ops.test('NormDispIncr', 1e-12, 20); ops.algorithm('Newton')\n"
            + "ops.integrator('LoadControl', 1.0); ops.analysis('Static')\n"
            + "for _ in range(4): assert ops.analyze(1) == 0\n"
            + "ops.wipeAnalysis(); ops.remove('loadPattern', 1); ops.remove('timeSeries', 1)\n"
            + f"ops.timeSeries('Constant', 2); ops.pattern('Plain', 2, 2); ops.load(2, *{load_tail})\n"
            + "ops.setNodeVel(2, 1, -0.5, '-commit')\n"
            + "ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')\n"
            + "ops.test('NormUnbalance', 1e-6, 30); ops.algorithm('Newton')\n"
            + "ops.integrator('Newmark', 0.5, 0.25); ops.analysis('Transient')\n"
            + f"ops.database('File', r'{d / 'chk'}')\n"
            + "raw = bytearray()\n"
            + "for i in range(8):\n"
            + f"    assert ops.analyze(1, {dt!r}) == 0\n"
            + "    ops.reactions('-dynamic')\n"
            + "    vals = ops.eleResponse(1, 'force') + [ops.nodeDisp(2, 1), ops.nodeReaction(1, 1)]\n"
            + "    raw.extend(struct.pack(f'<{len(vals)}d', *vals))\n"
            + "    if i == 2: ops.save(1)\n"
            + "print('HEX', raw.hex())\n"
        )
        p = _run_py_subprocess(src)
        assert p.returncode == 0, p.stdout + p.stderr
        nk_hex[label] = p.stdout.split("HEX ", 1)[1].strip()
    assert nk_hex["def"] == nk_hex["opt"], f"dim={dim} Newmark bits differ"
    fa = sorted(p.name for p in nk_dirs["def"].iterdir())
    fb = sorted(p.name for p in nk_dirs["opt"].iterdir())
    assert fa == fb
    for name in fa:
        assert (nk_dirs["def"] / name).read_bytes() == (nk_dirs["opt"] / name).read_bytes(), (
            f"dim={dim} Newmark DB file {name} differs"
        )


# ---------------------------------------------------------------------------
# Test 2: Full stress path table (2D & 3D, plain and with -gf -principal)
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("dim", [2, 3])
@pytest.mark.parametrize("with_gf_principal", [False, True])
@pytest.mark.parametrize("label,opts,expected_mpa", TEST2_CASES)
def test_2_compaction_stress_path_table(
    dim: int,
    with_gf_principal: bool,
    label: str,
    opts: list,
    expected_mpa: list[float],
):
    steps = [(-e * L_JOINT, 0.0) for e in TEST2_STRAINS]
    rows = _run_disp_path(
        dim, steps, opts, with_gf_principal=with_gf_principal
    )
    tol_mpa = 1.0e-9 * FC / 1.0e6  # 3e-8 MPa
    for i, (eps, row, exp_mpa) in enumerate(zip(TEST2_STRAINS, rows, expected_mpa)):
        got_mpa = row["comp_N"] / (AREA_FACE * 1.0e6)
        assert abs(got_mpa - exp_mpa) <= tol_mpa, (
            f"dim={dim} gfP={with_gf_principal} {label} row={i} eps={eps}: "
            f"got {got_mpa:.12f} MPa, expected {exp_mpa:.12f} MPa"
        )


# ---------------------------------------------------------------------------
# Test 3: Consistent tangent vs central differences, reload, e0 > 0, and
#         free-joint Newton overshoot equilibrium
# ---------------------------------------------------------------------------
def _extract_penalty_tangent(
    dim: int,
    opts: list,
    prefix: list[tuple[float, float]],
    probe: tuple[float, float],
    pen: float = 1.0e14,
) -> tuple[np.ndarray, list[tuple[float, float]], tuple[float, float]]:
    n_dof = 6 if dim == 2 else 12
    j_off = 3 if dim == 2 else 6
    _build_joint(dim, opts)
    ux_v = [0.0] + [p[0] for p in prefix] + [probe[0], probe[0]]
    uy_v = [0.0] + [p[1] for p in prefix] + [probe[1], probe[1]]
    ops.timeSeries("Path", 1, "-dt", 1.0, "-values", *ux_v)
    ops.pattern("Plain", 1, 1)
    ops.sp(2, 1, 1.0)
    ops.timeSeries("Path", 2, "-dt", 1.0, "-values", *uy_v)
    ops.pattern("Plain", 2, 2)
    ops.sp(2, 2, 1.0)
    ops.constraints("Penalty", pen, pen)
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", 1.0e-14, 25)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    pref_act = []
    for _ in prefix:
        assert ops.analyze(1) == 0
        pref_act.append((
            float(ops.nodeDisp(2, 1)) - float(ops.nodeDisp(1, 1)),
            float(ops.nodeDisp(2, 2)) - float(ops.nodeDisp(1, 2)),
        ))
    assert ops.analyze(1) == 0
    probe_act = (
        float(ops.nodeDisp(2, 1)) - float(ops.nodeDisp(1, 1)),
        float(ops.nodeDisp(2, 2)) - float(ops.nodeDisp(1, 2)),
    )
    A = np.asarray(ops.printA("-ret"), dtype=float).reshape((n_dof, n_dof), order="F")
    J_ana = A[j_off : j_off + 2, j_off : j_off + 2] - np.diag([pen, pen])
    return J_ana, pref_act, probe_act


@pytest.mark.parametrize("dim", [2, 3])
@pytest.mark.parametrize(
    "opts,k_val,reload_low",
    [
        (["-compactEps", 0.01, "-compactRatio", 0.1], 0.1, 0.0192),
        (["-compactRatio", 0.01], 0.01, 0.0198),
    ],
)
def test_3_consistent_tangent_fd_and_committed_kink(
    dim: int, opts: list, k_val: float, reload_low: float
):
    h_disp = 1.0e-9 * L_JOINT
    k_scale = E_MOD * AREA_FACE / L_JOINT
    tol = 1.0e-6 * k_scale
    j_off = 3 if dim == 2 else 6

    def _eval_force(prefix: list[tuple[float, float]], probe: tuple[float, float]) -> np.ndarray:
        rows = _run_disp_path(dim, prefix + [probe], opts)
        f = rows[-1]["force"]
        return np.array([f[j_off], f[j_off + 1]], dtype=float)

    crush_prefix = [(-e * L_JOINT, 0.0) for e in (0.002, 0.003, 0.0074, 0.0200)]
    # Reload truly grows strain below eps_max_c:
    #   k=0.1, start=0.01: 0.0200 -> 0.0192 -> 0.0199 (slope must be E, not k*E)
    #   k=0.01:            0.0200 -> 0.0198 -> 0.0199 (slope must be E, not k*E)
    smooth_cases = [
        ("load", crush_prefix, (-0.0250 * L_JOINT, 0.0)),
        ("unload", crush_prefix, (-0.01995 * L_JOINT, 0.0)),
        ("reload", crush_prefix + [(-reload_low * L_JOINT, 0.0)], (-0.0199 * L_JOINT, 0.0)),
        ("zero", crush_prefix, (-0.0100 * L_JOINT, 0.0)),
        (
            "slip_partial_load",
            crush_prefix + [(-0.0200 * L_JOINT, 0.012)],
            (-0.0250 * L_JOINT, 0.013),
        ),
        (
            "slip_partial_unload",
            crush_prefix + [(-0.0200 * L_JOINT, 0.012)],
            (-0.01995 * L_JOINT, 0.013),
        ),
    ]

    for cname, prefix, probe in smooth_cases:
        J_ana, pref_act, probe_act = _extract_penalty_tangent(dim, opts, prefix, probe)
        fp_n = _eval_force(pref_act, (probe_act[0] + h_disp, probe_act[1]))
        fm_n = _eval_force(pref_act, (probe_act[0] - h_disp, probe_act[1]))
        fp_s = _eval_force(pref_act, (probe_act[0], probe_act[1] + h_disp))
        fm_s = _eval_force(pref_act, (probe_act[0], probe_act[1] - h_disp))
        J_fd = np.column_stack([
            (fp_n - fm_n) / (2.0 * h_disp),
            (fp_s - fm_s) / (2.0 * h_disp),
        ])
        err = float(np.max(np.abs(J_ana - J_fd)))
        assert err <= tol, (
            f"dim={dim} k={k_val} case={cname}: tangent error {err:.3e} > {tol:.3e}\n"
            f"J_ana=\n{J_ana}\nJ_fd=\n{J_fd}"
        )
        if cname == "reload":
            assert abs(J_ana[0, 0] - k_scale) <= tol, (
                f"dim={dim} k={k_val} reload slope={J_ana[0, 0]:.6e}, expected E*A/L={k_scale:.6e}"
            )

    # Exact kink check: at committed e' == eps_max_c (0.0200), slope MUST be k*E.
    rows = _run_disp_path(dim, crush_prefix, opts)
    f_bal = rows[-1]["force"][j_off : j_off + 2]
    ops.wipeAnalysis()
    ops.remove("loadPattern", 1)
    ops.remove("loadPattern", 2)
    ops.remove("timeSeries", 1)
    ops.remove("timeSeries", 2)
    ops.timeSeries("Constant", 10)
    ops.pattern("Plain", 10, 10)
    if dim == 2:
        ops.load(2, f_bal[0], f_bal[1], 0.0)
    else:
        ops.load(2, f_bal[0], f_bal[1], 0.0, 0.0, 0.0, 0.0)
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormUnbalance", 1.0e-9, 1)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    assert ops.analyze(1) == 0
    A_free = np.asarray(ops.printA("-ret"), dtype=float).reshape((2, 2), order="F")
    expected_knn = k_val * k_scale
    assert abs(A_free[0, 0] - expected_knn) <= 1.0e-11 * k_scale, (
        f"dim={dim} k={k_val}: at exact e'==eps_max_c, got K_nn={A_free[0, 0]:.6e}, "
        f"expected k*E*A/L={expected_knn:.6e}"
    )


@pytest.mark.parametrize("dim", [2, 3])
@pytest.mark.parametrize(
    "opts,k_val",
    [
        ([], 1.0),
        (["-compactRatio", 0.1], 0.1),
        (["-compactRatio", 0.01], 0.01),
    ],
)
def test_3b_newton_free_joint_with_parallel_spring(dim: int, opts: list, k_val: float):
    """Press to 0.0074, then apply dead load on the free node with a 6e7 N/m
    zeroLength spring beside the joint. Newton overshoots on iteration 1 and
    must converge to the hand-computed equilibrium at e = 0.0200 (catches
    remembering trial strains in eps_max_c)."""
    k_par = 6.0e7
    e_target = 0.0200
    u_target = e_target * L_JOINT
    s_hand_pa = 0.15 * FC + k_val * E_MOD * (e_target - 2.5 * EPS_CU)
    f_dead = k_par * u_target + s_hand_pa * AREA_FACE
    j_off = 3 if dim == 2 else 6

    _build_joint(dim, opts, fix_uy=True)
    if dim == 2:
        ops.node(3, L_JOINT, 0.0)
        ops.fix(3, 1, 1, 1)
    else:
        ops.node(3, L_JOINT, 0.0, 0.0)
        ops.fix(3, 1, 1, 1, 1, 1, 1)
    ops.uniaxialMaterial("Elastic", 99, k_par)
    ops.element("zeroLength", 2, 3, 2, "-mat", 99, "-dir", 1)

    # Step 1: press to 0.0074 (zero joint tangent on the 0.15*fc plateau)
    pre_vals = [0.0] + [-e * L_JOINT for e in (0.002, 0.003, 0.0074)] + [-0.0074 * L_JOINT]
    ops.timeSeries("Path", 1, "-dt", 1.0, "-values", *pre_vals)
    ops.pattern("Plain", 1, 1)
    ops.sp(2, 1, 1.0)
    ops.constraints("Transformation")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", 1.0e-12, 20)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    for _ in range(3):
        assert ops.analyze(1) == 0

    # Step 2: free node 2 along DOF 1 and apply exact dead load in one Newton step
    ops.wipeAnalysis()
    ops.remove("loadPattern", 1)
    ops.remove("timeSeries", 1)
    ops.timeSeries("Constant", 2)
    ops.pattern("Plain", 2, 2)
    if dim == 2:
        ops.load(2, -f_dead, 0.0, 0.0)
    else:
        ops.load(2, -f_dead, 0.0, 0.0, 0.0, 0.0, 0.0)
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormUnbalance", 1.0e-6, 40)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    assert ops.analyze(1) == 0, f"dim={dim} k={k_val}: Newton failed on free joint"

    got_eps = -float(ops.nodeDisp(2, 1)) / L_JOINT
    got_sig_pa = -float(ops.eleResponse(1, "force")[j_off]) / AREA_FACE
    assert abs(got_eps - e_target) <= 1.0e-11, (
        f"dim={dim} k={k_val}: got strain {got_eps:.12f}, expected {e_target:.12f}"
    )
    assert abs(got_sig_pa - s_hand_pa) <= 1.0e-9 * FC, (
        f"dim={dim} k={k_val}: got stress {got_sig_pa/1e6:.9f} MPa, "
        f"expected {s_hand_pa/1e6:.9f} MPa"
    )


@pytest.mark.parametrize("dim", [2, 3])
def test_3c_tangent_with_e0_overhang_memory(dim: int):
    """Crush to 0.05, slide 12 mm out and back, press to 0.06 and 0.095, probe
    at 0.0975 with k = 0.1: 8 inner strips load at 0.1*E and 2 outer strips
    (with e0 = 0.05, e' = 0.0475 < eps_max_c = 0.05) reload at E -> slope 0.28*EA/L."""
    opts = ["-compactRatio", 0.1]
    k_scale = E_MOD * AREA_FACE / L_JOINT
    tol = 1.0e-6 * k_scale
    h_disp = 1.0e-9 * L_JOINT
    j_off = 3 if dim == 2 else 6

    prefix = [
        (-0.002 * L_JOINT, 0.0),
        (-0.003 * L_JOINT, 0.0),
        (-0.0074 * L_JOINT, 0.0),
        (-0.02 * L_JOINT, 0.0),
        (-0.05 * L_JOINT, 0.0),
        (-0.05 * L_JOINT, 0.012),
        (-0.05 * L_JOINT, 0.0),
        (-0.06 * L_JOINT, 0.0),
        (-0.095 * L_JOINT, 0.0),
    ]
    probe = (-0.0975 * L_JOINT, 0.0)
    J_ana, pref_act, probe_act = _extract_penalty_tangent(dim, opts, prefix, probe)

    fp_n = np.array(_run_disp_path(dim, pref_act + [(probe_act[0] + h_disp, probe_act[1])], opts)[-1]["force"][j_off : j_off + 2])
    fm_n = np.array(_run_disp_path(dim, pref_act + [(probe_act[0] - h_disp, probe_act[1])], opts)[-1]["force"][j_off : j_off + 2])
    fp_s = np.array(_run_disp_path(dim, pref_act + [(probe_act[0], probe_act[1] + h_disp)], opts)[-1]["force"][j_off : j_off + 2])
    fm_s = np.array(_run_disp_path(dim, pref_act + [(probe_act[0], probe_act[1] - h_disp)], opts)[-1]["force"][j_off : j_off + 2])
    J_fd = np.column_stack([(fp_n - fm_n) / (2.0 * h_disp), (fp_s - fm_s) / (2.0 * h_disp)])

    assert float(np.max(np.abs(J_ana - J_fd))) <= tol, f"dim={dim} e0 tangent FD mismatch:\n{J_ana}\nvs\n{J_fd}"
    expected_knn = 0.28 * k_scale
    assert abs(J_ana[0, 0] - expected_knn) <= tol, (
        f"dim={dim}: got K_nn={J_ana[0, 0]:.6e}, expected 0.28*EA/L={expected_knn:.6e}"
    )


# ---------------------------------------------------------------------------
# Test 4: Save and restore (before step 1 + 3 checkpoints, 4 cases, in-place reset)
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("dim", [2, 3])
def test_4_save_and_restore_all_four_cases_and_default_reset(dim: int, tmp_path: Path):
    """Save before step 1 and at 0.0200, 0.0199, 0.0190 and continue to 0.0300
    in a fresh process whose model has no options, comparing IEEE-754 double bits.
    Covers four cases: both options, -compactRatio alone, -compactEps alone, and
    both options with betaKc=1e-3 continued under Newmark (free node 2 with mass
    and initial velocity, verifying nonzero damping via reactions('-dynamic')).
    Also tests restoring a no-options file in-place into a live element with options.
    Note: verifying that a base-build file loads on this build and that the base
    build refuses all four option files requires two builds and stays a manual check.
    """
    full_strains = [0.0020, 0.0030, 0.0074, 0.0080, 0.0100, 0.0200, 0.0199, 0.0195, 0.0190, 0.0100, 0.0195, 0.0200, 0.0300]
    # Checkpoint tag 100 = before first step; 5 = 0.0200; 6 = 0.0199; 8 = 0.0190
    checkpoints = [(-1, 100), (5, 5), (6, 6), (8, 8)]
    j_off = 3 if dim == 2 else 6

    static_cases = [
        ("both", ["-compactEps", 0.01, "-compactRatio", 0.1]),
        ("ratio_only", ["-compactRatio", 0.1]),
        ("eps_only", ["-compactEps", 0.02]),
    ]

    for cname, opts in static_cases:
        db_dir = tmp_path / f"d{dim}_{cname}"
        db_dir.mkdir()
        vals = [0.0] + [-e * L_JOINT for e in full_strains] + [-full_strains[-1] * L_JOINT]
        save_src = (
            "import json\n"
            + _sub_joint_builder_code(dim, opts)
            + f"ops.timeSeries('Path', 1, '-dt', 1.0, '-values', {vals!r})\n"
            + "ops.pattern('Plain', 1, 1); ops.sp(2, 1, 1.0)\n"
            + "ops.constraints('Transformation'); ops.numberer('Plain'); ops.system('FullGeneral')\n"
            + "ops.test('NormDispIncr', 1e-12, 20); ops.algorithm('Newton')\n"
            + "ops.integrator('LoadControl', 1.0); ops.analysis('Static')\n"
            + f"ops.database('File', r'{db_dir / 'chk'}')\n"
            + "ops.save(100)\n"
            + "out = []\n"
            + f"for i in range({len(full_strains)}):\n"
            + "    assert ops.analyze(1) == 0\n"
            + "    out.append([float(x) for x in ops.eleResponse(1, 'force')])\n"
            + "    if i in (5, 6, 8): ops.save(i)\n"
            + "print('REF_JSON', json.dumps(out))\n"
        )
        p_ref = _run_py_subprocess(save_src)
        assert p_ref.returncode == 0, p_ref.stdout + p_ref.stderr
        ref_forces = json.loads(p_ref.stdout.split("REF_JSON ", 1)[1])

        for cp_idx, save_tag in checkpoints:
            rem = len(full_strains) - (cp_idx + 1)
            rest_src = (
                "import json\n"
                + _sub_joint_builder_code(dim, [])
                + f"ops.timeSeries('Path', 1, '-dt', 1.0, '-values', {vals!r})\n"
                + "ops.pattern('Plain', 1, 1); ops.sp(2, 1, 1.0)\n"
                + f"ops.database('File', r'{db_dir / 'chk'}')\n"
                + f"ops.restore({save_tag})\n"
                + "ops.constraints('Transformation'); ops.numberer('Plain'); ops.system('FullGeneral')\n"
                + "ops.test('NormDispIncr', 1e-12, 20); ops.algorithm('Newton')\n"
                + "ops.integrator('LoadControl', 1.0); ops.analysis('Static')\n"
                + "out = []\n"
                + f"for _ in range({rem}):\n"
                + "    assert ops.analyze(1) == 0\n"
                + "    out.append([float(x) for x in ops.eleResponse(1, 'force')])\n"
                + "print('REST_JSON', json.dumps(out))\n"
            )
            p_rest = _run_py_subprocess(rest_src)
            assert p_rest.returncode == 0, p_rest.stdout + p_rest.stderr
            got_forces = json.loads(p_rest.stdout.split("REST_JSON ", 1)[1])
            for k_step, (rf, gf) in enumerate(zip(ref_forces[cp_idx + 1 :], got_forces)):
                assert _double_bits(gf) == _double_bits(rf), (
                    f"dim={dim} {cname} cp={save_tag} step={k_step}: bits differ ({gf} != {rf})"
                )

    # Case 4: both options (k=0.1, start=0.01) + betaKc = 1e-3, continued with Newmark
    # Free node 2 with mass + initial velocity so betaKc * Kc * v is genuinely nonzero
    # and verified via single-argument ops.reactions('-dynamic').
    dt = 2.0e-4
    nk_opts = ["-compactEps", 0.01, "-compactRatio", 0.1]
    load_tail = "(-3.5e5, 0.0, 0.0)" if dim == 2 else "(-3.5e5, 0.0, 0.0, 0.0, 0.0, 0.0)"
    nk_prefixes = [
        ("0p0200", [0.002, 0.003, 0.0074, 0.0200]),
        ("0p0199", [0.002, 0.003, 0.0074, 0.0200, 0.0199]),
        ("0p0190", [0.002, 0.003, 0.0074, 0.0200, 0.0199, 0.0195, 0.0190]),
    ]
    for cp_name, pre_strains in nk_prefixes:
        db_nk = tmp_path / f"d{dim}_betakc_{cp_name}"
        db_nk.mkdir()
        pre_vals = [0.0] + [-e * L_JOINT for e in pre_strains] + [-pre_strains[-1] * L_JOINT]
        nk_save_src = (
            "import json\n"
            + _sub_joint_builder_code(dim, nk_opts, with_mass=True, mass_val=20.0)
            + "ops.rayleigh(0.0, 0.0, 0.0, 1.0e-3)\n"
            + f"ops.timeSeries('Path', 1, '-dt', 1.0, '-values', {pre_vals!r})\n"
            + "ops.pattern('Plain', 1, 1); ops.sp(2, 1, 1.0)\n"
            + "ops.constraints('Transformation'); ops.numberer('Plain'); ops.system('FullGeneral')\n"
            + "ops.test('NormDispIncr', 1e-12, 20); ops.algorithm('Newton')\n"
            + "ops.integrator('LoadControl', 1.0); ops.analysis('Static')\n"
            + f"for _ in range({len(pre_strains)}): assert ops.analyze(1) == 0\n"
            + "ops.wipeAnalysis(); ops.remove('loadPattern', 1); ops.remove('timeSeries', 1)\n"
            + f"ops.timeSeries('Constant', 2); ops.pattern('Plain', 2, 2); ops.load(2, *{load_tail})\n"
            + "ops.setNodeVel(2, 1, -0.5, '-commit')\n"
            + "ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')\n"
            + "ops.test('NormUnbalance', 1e-6, 40); ops.algorithm('Newton')\n"
            + "ops.integrator('Newmark', 0.5, 0.25); ops.analysis('Transient')\n"
            + f"ops.database('File', r'{db_nk / 'chk'}')\n"
            + "ops.save(1)\n"
            + "out = []\n"
            + "for _ in range(10):\n"
            + f"    assert ops.analyze(1, {dt!r}) == 0\n"
            + "    ops.reactions('-dynamic')\n"
            + "    f = [float(x) for x in ops.eleResponse(1, 'force')]\n"
            + "    out.append({'f': f, 'u': float(ops.nodeDisp(2, 1)), 'r1x': float(ops.nodeReaction(1, 1))})\n"
            + "print('NK_REF', json.dumps(out))\n"
        )
        p_nk_ref = _run_py_subprocess(nk_save_src)
        assert p_nk_ref.returncode == 0, p_nk_ref.stdout + p_nk_ref.stderr
        nk_ref = json.loads(p_nk_ref.stdout.split("NK_REF ", 1)[1])

        # Verify damping force (r1x - f[0]) is genuinely nonzero on the first dynamic step
        damp0 = abs(nk_ref[0]["r1x"] - nk_ref[0]["f"][0])
        assert damp0 > 1.0e4, f"dim={dim} {cp_name}: damping reaction unexpectedly small ({damp0})"

        nk_rest_src = (
            "import json\n"
            + _sub_joint_builder_code(dim, [], with_mass=True, mass_val=20.0)
            + f"ops.database('File', r'{db_nk / 'chk'}')\n"
            + "ops.restore(1)\n"
            + "ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')\n"
            + "ops.test('NormUnbalance', 1e-6, 40); ops.algorithm('Newton')\n"
            + "ops.integrator('Newmark', 0.5, 0.25); ops.analysis('Transient')\n"
            + "out = []\n"
            + "for _ in range(10):\n"
            + f"    assert ops.analyze(1, {dt!r}) == 0\n"
            + "    ops.reactions('-dynamic')\n"
            + "    f = [float(x) for x in ops.eleResponse(1, 'force')]\n"
            + "    out.append({'f': f, 'u': float(ops.nodeDisp(2, 1)), 'r1x': float(ops.nodeReaction(1, 1))})\n"
            + "print('NK_REST', json.dumps(out))\n"
        )
        p_nk_rest = _run_py_subprocess(nk_rest_src)
        assert p_nk_rest.returncode == 0, p_nk_rest.stdout + p_nk_rest.stderr
        nk_got = json.loads(p_nk_rest.stdout.split("NK_REST ", 1)[1])
        for k_step, (ref_item, got_item) in enumerate(zip(nk_ref, nk_got)):
            assert _double_bits(got_item["f"] + [got_item["u"], got_item["r1x"]]) == _double_bits(
                ref_item["f"] + [ref_item["u"], ref_item["r1x"]]
            ), f"dim={dim} betaKc {cp_name} step={k_step}: restored bits differ"

    # Restore a NO-OPTIONS file in-place into a live element that currently HAS options
    db_live = tmp_path / f"d{dim}_live_reset"
    db_live.mkdir()
    db_noopt_tmp = tmp_path / f"d{dim}_noopt_tmp"
    db_noopt_tmp.mkdir()
    vals = [0.0] + [-e * L_JOINT for e in full_strains] + [-full_strains[-1] * L_JOINT]

    save_noopt_src = (
        "import json\n"
        + _sub_joint_builder_code(dim, [])
        + f"ops.timeSeries('Path', 1, '-dt', 1.0, '-values', {vals!r})\n"
        + "ops.pattern('Plain', 1, 1); ops.sp(2, 1, 1.0)\n"
        + "ops.constraints('Transformation'); ops.numberer('Plain'); ops.system('FullGeneral')\n"
        + "ops.test('NormDispIncr', 1e-12, 20); ops.algorithm('Newton')\n"
        + "ops.integrator('LoadControl', 1.0); ops.analysis('Static')\n"
        + f"ops.database('File', r'{db_noopt_tmp / 'chk'}')\n"
        + "for _ in range(6): assert ops.analyze(1) == 0\n"
        + "ops.save(2)\n"
        + "out = []\n"
        + f"for _ in range({len(full_strains) - 6}):\n"
        + "    assert ops.analyze(1) == 0\n"
        + "    out.append([float(x) for x in ops.eleResponse(1, 'force')])\n"
        + "print('NOOPT_REF', json.dumps(out))\n"
    )
    p_noopt_ref = _run_py_subprocess(save_noopt_src)
    assert p_noopt_ref.returncode == 0, p_noopt_ref.stdout + p_noopt_ref.stderr
    noopt_ref = json.loads(p_noopt_ref.stdout.split("NOOPT_REF ", 1)[1])

    inplace_src = (
        "import json\n"
        "from pathlib import Path\n"
        + _sub_joint_builder_code(dim, ["-compactEps", 0.02, "-compactRatio", 0.1])
        + f"ops.timeSeries('Path', 1, '-dt', 1.0, '-values', {vals!r})\n"
        + "ops.pattern('Plain', 1, 1); ops.sp(2, 1, 1.0)\n"
        + "ops.constraints('Transformation'); ops.numberer('Plain'); ops.system('FullGeneral')\n"
        + "ops.test('NormDispIncr', 1e-12, 20); ops.algorithm('Newton')\n"
        + "ops.integrator('LoadControl', 1.0); ops.analysis('Static')\n"
        + f"ops.database('File', r'{db_live / 'chk'}')\n"
        + "for _ in range(6): assert ops.analyze(1) == 0\n"
        + "ops.save(1)\n"
        + f"for p in Path(r'{db_noopt_tmp}').iterdir():\n"
        + f"    if p.name.endswith('.2'): (Path(r'{db_live}') / p.name).write_bytes(p.read_bytes())\n"
        + "ops.restore(2)\n"
        + "out = []\n"
        + f"for _ in range({len(full_strains) - 6}):\n"
        + "    assert ops.analyze(1) == 0\n"
        + "    out.append([float(x) for x in ops.eleResponse(1, 'force')])\n"
        + "print('NOOPT_GOT', json.dumps(out))\n"
    )
    p_noopt_got = _run_py_subprocess(inplace_src)
    assert p_noopt_got.returncode == 0, p_noopt_got.stdout + p_noopt_got.stderr
    noopt_got = json.loads(p_noopt_got.stdout.split("NOOPT_GOT ", 1)[1])
    for k_step, (rf, gf) in enumerate(zip(noopt_ref, noopt_got)):
        assert _double_bits(gf) == _double_bits(rf), (
            f"dim={dim} restore-noopt-into-opt step={k_step}: did not reset to default law "
            f"(got {-gf[j_off]/(AREA_FACE*1e6):.3f} MPa vs {-rf[j_off]/(AREA_FACE*1e6):.3f} MPa)"
        )


# ---------------------------------------------------------------------------
# Test 5: Step limit (G = 5 GPa, solid block masses -> 20 us intact and crushed)
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("dim", [2, 3])
@pytest.mark.parametrize("opts", [[], ["-compactRatio", 0.1], ["-compactRatio", 0.01]])
def test_5_critical_time_step_unchanged_at_20us(dim: int, opts: list):
    _build_joint(dim, opts, G=5.0e9, with_mass=True)
    dt_intact = float(ops.eleResponse(1, "dtcr")[0])
    assert abs(dt_intact - 20.0e-6) <= 1.0e-9 * 20.0e-6, f"dim={dim} intact dt={dt_intact}"

    crush_steps = [0.0020, 0.0030, 0.0074, 0.0200]
    vals = [0.0] + [-e * L_JOINT for e in crush_steps] + [-crush_steps[-1] * L_JOINT]
    ops.timeSeries("Path", 1, "-dt", 1.0, "-values", *vals)
    ops.pattern("Plain", 1, 1)
    ops.sp(2, 1, 1.0)
    ops.constraints("Transformation")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", 1.0e-12, 20)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    for _ in crush_steps:
        assert ops.analyze(1) == 0

    dt_crushed = float(ops.eleResponse(1, "dtcr")[0])
    assert abs(dt_crushed - 20.0e-6) <= 1.0e-9 * 20.0e-6, (
        f"dim={dim} opts={opts} crushed dt={dt_crushed}"
    )


# ---------------------------------------------------------------------------
# Test 6: Cut before crushing (6a tension, 6b shear slip, 6c slide out & back,
#         6d explicit Coulomb friction limit at 13 mm slip)
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("dim", [2, 3])
def test_6a_cut_by_tension_then_crush(dim: int):
    tol_mpa = 1.0e-9 * FC / 1.0e6
    for label, opts, expected_mpa in TEST2_CASES:
        steps = [(0.003, 0.0), (0.0, 0.0)] + [(-e * L_JOINT, 0.0) for e in TEST2_STRAINS]
        rows = _run_disp_path(dim, steps, opts)
        assert rows[0]["separated"] == 1.0
        for i, (row, exp_mpa) in enumerate(zip(rows[2:], expected_mpa)):
            got_mpa = row["comp_N"] / (AREA_FACE * 1.0e6)
            assert abs(got_mpa - exp_mpa) <= tol_mpa, (
                f"dim={dim} 6a {label} row={i}: got {got_mpa:.12f}, expected {exp_mpa:.12f}"
            )


@pytest.mark.parametrize("dim", [2, 3])
def test_6b_cut_by_slip_then_crush(dim: int):
    tol_mpa = 1.0e-9 * FC / 1.0e6
    nocut = _run_disp_path(dim, [(-0.001 * L_JOINT, 0.0), (-0.001 * L_JOINT, 1.0e-4)], w_sep=0.002)
    assert nocut[-1]["separated"] == 0.0

    for label, opts, expected_mpa in TEST2_CASES:
        steps = [
            (-0.001 * L_JOINT, 0.0),
            (-0.001 * L_JOINT, 1.0e-4),
        ] + [(-e * L_JOINT, 1.0e-4) for e in TEST2_STRAINS]
        rows = _run_disp_path(dim, steps, opts, w_sep=5.0e-5)
        assert rows[1]["separated"] == 1.0
        for i, (row, exp_mpa) in enumerate(zip(rows[2:], expected_mpa)):
            got_mpa = row["comp_N"] / (AREA_FACE * 1.0e6)
            assert abs(got_mpa - 0.998 * exp_mpa) <= tol_mpa, (
                f"dim={dim} 6b {label} row={i}: got {got_mpa:.12f}, "
                f"expected {0.998 * exp_mpa:.12f}"
            )


@pytest.mark.parametrize("dim", [2, 3])
@pytest.mark.parametrize(
    "opts,expected_kn",
    [
        ([], [6397.5, 4862.1, 5118.0, 6397.5, 11647.5, 12397.5]),
        (["-compactRatio", 0.1], [660.0, 501.6, 528.0, 648.0, 1068.0, 1260.0]),
        (["-compactRatio", 0.01], [86.25, 65.55, 69.0, 81.0, 123.0, 146.25]),
    ],
)
def test_6c_crush_slide_out_and_back_then_press(dim: int, opts: list, expected_kn: list[float]):
    steps = [
        (-0.002 * L_JOINT, 0.0),
        (-0.003 * L_JOINT, 0.0),
        (-0.0074 * L_JOINT, 0.0),
        (-0.02 * L_JOINT, 0.0),
        (-0.05 * L_JOINT, 0.0),
        (-0.05 * L_JOINT, 0.012),
        (-0.05 * L_JOINT, 0.0),
        (-0.06 * L_JOINT, 0.0),
        (-0.095 * L_JOINT, 0.0),
        (-0.10 * L_JOINT, 0.0),
    ]
    rows = _run_disp_path(dim, steps, opts)
    tol_kn = 1.0e-9 * FC * AREA_FACE / 1.0e3
    for col_idx, (row, exp_kn) in enumerate(zip(rows[4:], expected_kn)):
        got_kn = row["comp_N"] / 1.0e3
        assert abs(got_kn - exp_kn) <= tol_kn, (
            f"dim={dim} opts={opts} col={col_idx}: got {got_kn:.9f} kN, expected {exp_kn:.9f} kN"
        )


@pytest.mark.parametrize("dim", [2, 3])
@pytest.mark.parametrize(
    "opts,expected_shear_kn",
    [
        ([], 982.905),
        (["-compactRatio", 0.1], 108.78),
        (["-compactRatio", 0.01], 21.3675),
    ],
)
def test_6d_friction_force_at_13mm_slip(dim: int, opts: list, expected_shear_kn: float):
    """Pressed to 0.02 and slid 13 mm: shear force equals 0.7 * stress * covered area
    (982.905, 108.78, and 21.3675 kN for k = 1, 0.1, and 0.01)."""
    steps = [
        (-0.002 * L_JOINT, 0.0),
        (-0.003 * L_JOINT, 0.0),
        (-0.0074 * L_JOINT, 0.0),
        (-0.02 * L_JOINT, 0.0),
        (-0.02 * L_JOINT, 0.013),
    ]
    rows = _run_disp_path(dim, steps, opts)
    got_kn = rows[-1]["shear_N"] / 1.0e3
    tol_kn = 1.0e-9 * FC * AREA_FACE / 1.0e3
    assert abs(got_kn - expected_shear_kn) <= tol_kn, (
        f"dim={dim} opts={opts}: got shear {got_kn:.9f} kN, expected {expected_shear_kn:.9f} kN"
    )


# ---------------------------------------------------------------------------
# Test 7: Unloading energy recovery from e = 0.0200 to 0 in 2000 equal steps
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("dim", [2, 3])
@pytest.mark.parametrize(
    "opts,expected_j",
    [
        ([], 600.08),
        (["-compactRatio", 0.1], 7.350),
        (["-compactRatio", 0.01], 0.2836),
    ],
)
def test_7_unloading_energy_recovery(dim: int, opts: list, expected_j: float):
    n_unload = 2000
    pre = [(-e * L_JOINT, 0.0) for e in (0.0020, 0.0030, 0.0074, 0.0200)]
    unload = [(-0.0200 * (1.0 - i / n_unload) * L_JOINT, 0.0) for i in range(1, n_unload + 1)]
    rows = _run_disp_path(dim, pre + unload, opts)

    du = 0.0200 * L_JOINT / n_unload
    forces = [r["comp_N"] for r in rows[3:]]
    work_j = float(np.sum(0.5 * (np.asarray(forces[:-1]) + np.asarray(forces[1:])) * du))
    assert abs(work_j - expected_j) <= 1.0e-3 * expected_j, (
        f"dim={dim} opts={opts}: recovered {work_j:.6f} J, expected {expected_j:.6f} J"
    )


# ---------------------------------------------------------------------------
# Test 8: Cut strain, rebar cutting, and 2D/3D recorder STATE_CODE stay at 2.5*eps_cu
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("dim", [2, 3])
def test_8_cut_and_bar_stay_at_2p5_eps_cu(dim: int):
    """With start=0.10, k=0.01 and one bar, the cut still occurs at 0.0075
    (2.5*eps_cu) with identical damage, separated, and rebar cutting."""
    strains = [0.0020, 0.0030, 0.0074, 0.0076, 0.0200]
    steps = [(-e * L_JOINT, 0.0) for e in strains]
    r_def = _run_disp_path(dim, steps, [], with_rebar=True)
    r_opt = _run_disp_path(
        dim, steps, ["-compactEps", 0.10, "-compactRatio", 0.01], with_rebar=True
    )

    assert r_def[2]["separated"] == 0.0
    assert r_opt[2]["separated"] == 0.0
    assert r_opt[2]["damage"] == r_def[2]["damage"]
    assert _double_bits(r_opt[2]["force"]) == _double_bits(r_def[2]["force"])
    assert r_opt[2]["comp_N"] > 0.15 * FC * AREA_FACE + 1.0e4

    for idx in (3, 4):
        assert r_def[idx]["separated"] == 1.0
        assert r_opt[idx]["separated"] == 1.0
        assert r_opt[idx]["damage"] == r_def[idx]["damage"] == 1.0
        assert abs(r_opt[idx]["comp_N"] - 0.15 * FC * AREA_FACE) <= 1.0e-9 * FC * AREA_FACE


def _write_2block_3d_c1(path: Path) -> None:
    """Write a minimal 2-block 3D Contract 1 file for Domain node tags [1, 2]."""
    import h5py
    import aem_contracts as ac

    nb = 2
    centroids = np.array([[0.0, 0.0, 0.0], [L_JOINT, 0.0, 0.0]], dtype="<f8")
    hx, hy, hz = 0.5 * L_JOINT, 0.5 * B_FACE, 0.5 * T_FACE
    lv = np.array(
        [
            [-hx, -hy, -hz], [hx, -hy, -hz], [hx, hy, -hz], [-hx, hy, -hz],
            [-hx, -hy,  hz], [hx, -hy,  hz], [hx, hy,  hz], [-hx, hy,  hz],
        ],
        dtype="<f8",
    )
    verts = np.vstack([lv + centroids[i] for i in range(nb)]).astype("<f8")
    voff = np.array([0, 8, 16], dtype="<i8")
    m = 2400.0 * VOL_BLOCK
    ix = m * (B_FACE**2 + T_FACE**2) / 12.0
    iy = m * (L_JOINT**2 + T_FACE**2) / 12.0
    iz = m * (L_JOINT**2 + B_FACE**2) / 12.0
    with h5py.File(path, "w", track_order=True) as f:
        f.attrs["FORMAT"] = ac.FORMAT
        f.attrs["FORMAT_VERSION"] = np.int32(1)
        f.attrs["GENERATOR"] = "test"
        f.attrs["SET_ID"] = ac.DEFAULT_SET_ID
        f.attrs["UNIT_LENGTH"] = "m"
        f.attrs["UNIT_FORCE"] = "N"
        f.attrs["UNIT_TIME"] = "s"
        f.attrs["UNIT_SYSTEM"] = "N_m_s"
        f.attrs["NDM"] = np.int32(3)
        f.attrs["NUM_BLOCKS"] = np.int64(nb)
        f.attrs["NUM_INTERFACES"] = np.int64(0)
        b = f.create_group("BLOCKS")
        b.create_dataset("ID", data=np.array([1, 2], dtype="<i4"))
        b.create_dataset("CENTROID", data=centroids)
        b.create_dataset("MASS", data=np.full(nb, m, dtype="<f8"))
        b.create_dataset("INERTIA", data=np.tile(np.array([[ix, iy, iz]], dtype="<f8"), (nb, 1)))
        b.create_dataset("FIXED_DOFS", data=np.array([[1, 1, 1, 1, 1, 1], [0] * 6], dtype="<u1"))
        b.create_dataset("CONTACT_PROPS", data=np.tile(np.array([[E_MOD, G_MOD, MU, 4.0]], dtype="<f8"), (nb, 1)))
        b.create_dataset("VERTEX_OFFSETS", data=voff)
        b.create_dataset("VERTICES", data=verts)
        i = f.create_group("INTERFACES")
        i.create_dataset("BLOCK_PAIRS", data=np.zeros((0, 2), dtype="<i4"))
        i.create_dataset("NUM_SPRINGS", data=np.zeros((0,), dtype="<i4"))
        i.create_dataset("MAT_KIND", data=np.zeros((0,), dtype="<i4"))
        i.create_dataset("MAT_PARAMS", data=np.zeros((0, 14), dtype="<f8"))
        i.create_dataset("FLAGS", data=np.zeros((0,), dtype="<u4"))
    assert ac.validate_aem_model(str(path)) == []


@pytest.mark.parametrize("dim", [2, 3])
def test_8b_state_code_2d_and_3d(dim: int, tmp_path: Path):
    """Recorder STATE_CODE matches default ([0, 3, 3, 4, 4]) in both 2D and 3D."""
    h5py = pytest.importorskip("h5py")
    strains = [0.0020, 0.0030, 0.0074, 0.0076, 0.0200]
    ux_v = [0.0] + [-e * L_JOINT for e in strains] + [-strains[-1] * L_JOINT]

    c1_3d = tmp_path / "joint3d.aem.h5"
    if dim == 3:
        _write_2block_3d_c1(c1_3d)

    codes = {}
    for tag_name, opts in (("def", []), ("opt", ["-compactEps", 0.10, "-compactRatio", 0.01])):
        out_h5 = tmp_path / f"test8b_{dim}d_{tag_name}.ladruno"
        _build_joint(dim, opts, with_rebar=True, fix_uy=True)
        if dim == 2:
            ops.recorder("ladruno", str(out_h5), "-N", "displacement")
        else:
            ops.recorder("ladruno", str(out_h5), "-aemModel", str(c1_3d), "-N", "displacement")
        ops.timeSeries("Path", 1, "-dt", 1.0, "-values", *ux_v)
        ops.pattern("Plain", 1, 1)
        ops.sp(2, 1, 1.0)
        ops.constraints("Transformation")
        ops.numberer("Plain")
        ops.system("FullGeneral")
        ops.test("NormDispIncr", 1.0e-12, 20)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0)
        ops.analysis("Static")
        for _ in strains:
            assert ops.analyze(1) == 0
        ops.remove("recorders")
        ops.wipe()
        with h5py.File(out_h5, "r") as fh:
            sc = fh["MODEL_STAGE[1]/RESULTS/ON_AEM_INTERFACES/STATE_CODE"][:]
            codes[tag_name] = [int(x) for x in sc[:, 0]]

    assert codes["opt"] == codes["def"] == [0, 3, 3, 4, 4], f"dim={dim} STATE_CODE: {codes}"


# ---------------------------------------------------------------------------
# Test 9: Guided 15-block column impact (k = 1, 0.1, 0.01; 10 springs, share=0.4)
# ---------------------------------------------------------------------------
def _run_guided_column(compact_opts: list, t_end: float, share: float = 0.4) -> dict:
    """Guided 2 x 15 block column (3.0 x 0.4 x 0.1 m) struck by 0.2*fc mass at 3 m/s."""
    b, thick, width, height = 0.2, 0.1, 0.4, 3.0
    nx, ny = 2, 15
    E, G = 30.0e9, 12.5e9
    fc_levels = [30.0e6 * (1.0 + 0.01 * ((7 * j % 16) / 7.5 - 1.0)) for j in range(16)]
    fc_levels[8] = 28.5e6

    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)

    def btag(i: int, j: int) -> int:
        return 1 + i + nx * j

    base_tag, top_tag = 31, 32
    m_blk = 2400.0 * b * b * thick
    for j in range(ny):
        for i in range(nx):
            t = btag(i, j)
            ops.node(t, (i + 0.5) * b, (j + 0.5) * b)
            ops.mass(t, m_blk, m_blk, m_blk * b * b / 6.0)
            ops.fix(t, 1, 0, 1)

    q_load = 0.2 * 30.0e6 * width * thick
    m_top = q_load / 9.81
    ops.node(base_tag, width / 2.0, -b / 2.0)
    ops.fix(base_tag, 1, 1, 1)
    ops.mass(base_tag, 1.0e9, 1.0e9, 1.0e9)
    ops.node(top_tag, width / 2.0, height + b / 2.0)
    ops.fix(top_tag, 1, 0, 1)
    ops.mass(top_tag, m_top, m_top, m_top)

    ele_tag = 0

    def add_face(lo: int, up: int, x0: float, y0: float, x1: float, y1: float, fc_val: float):
        nonlocal ele_tag
        ele_tag += 1
        ops.element(
            "LadrunoAEMInterface2D", ele_tag, lo, up, x0, y0, x1, y1, thick, 10,
            "-E", E, "-G", G,
            "-concrete", 2.5e6, fc_val, 0.002, 0.003, 4.0e6, 0.7, 0.25, 0.1, 0.002,
            "-gf", 100.0, "-wSep", 2.0e-3, "-gridShear", *compact_opts,
        )

    for j in range(ny + 1):
        for i in range(nx):
            lo = base_tag if j == 0 else btag(i, j - 1)
            up = top_tag if j == ny else btag(i, j)
            add_face(lo, up, i * b, j * b, (i + 1) * b, j * b, fc_levels[j])
    for j in range(ny):
        add_face(btag(0, j), btag(1, j), b, (j + 1) * b, b, j * b, 30.0e6)

    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(top_tag, 0.0, -q_load, 0.0)
    ops.setNodeVel(top_tag, 2, -3.0, "-commit")

    ops.system("Diagonal")
    ops.numberer("Plain")
    ops.constraints("Transformation")
    ops.integrator("CentralDifferenceLadruno")
    ops.algorithm("Linear")
    ops.analysis("Transient")
    ops.initialize()

    dt_lim = float(ops.criticalTimeStep())
    dt = share * dt_lim
    max_down = 0.0
    max_up_vel = 0.0
    t_peak = 0.0
    crushed_at_peak = 0
    for _ in range(int(t_end / dt)):
        assert ops.analyze(1, dt) == 0
        u_down = -float(ops.nodeDisp(top_tag, 2))
        v_up = float(ops.nodeVel(top_tag, 2))
        if u_down > max_down:
            max_down = u_down
            t_peak = float(ops.getTime())
            max_up_vel = 0.0
            joint_strains = [
                (
                    (-float(ops.nodeDisp(btag(0, j), 2)) if j < ny else u_down)
                    + (float(ops.nodeDisp(btag(0, j - 1), 2)) if j > 0 else 0.0)
                ) / b
                for j in range(ny + 1)
            ]
            crushed_at_peak = sum(1 for e in joint_strains if e > 0.0075)
        else:
            max_up_vel = max(max_up_vel, v_up)

    energy_in = 0.5 * m_top * 9.0 + q_load * max_down
    rebound_pct = 100.0 * (0.5 * m_top * max_up_vel * max_up_vel) / energy_in
    return {
        "build": ops.ladrunoBuild(),
        "dt_lim_us": dt_lim * 1.0e6,
        "max_down_mm": max_down * 1.0e3,
        "t_peak_s": t_peak,
        "crushed_joints": crushed_at_peak,
        "rebound_pct": rebound_pct,
    }


def test_9_guided_column_impact():
    c1 = _run_guided_column([], 0.06)
    c01 = _run_guided_column(["-compactRatio", 0.1], 0.15)
    c001 = _run_guided_column(["-compactRatio", 0.01], 0.40)

    print(
        f"Test 9 build={c1['build']}: "
        f"k=1 down={c1['max_down_mm']:.3f} mm rebound={c1['rebound_pct']:.2f}% crushed={c1['crushed_joints']}/16 | "
        f"k=0.1 down={c01['max_down_mm']:.3f} mm rebound={c01['rebound_pct']:.3f}% crushed={c01['crushed_joints']}/16 | "
        f"k=0.01 down={c001['max_down_mm']:.2f} mm rebound={c001['rebound_pct']:.2f}% crushed={c001['crushed_joints']}/16"
    )

    assert abs(c1["max_down_mm"] - 47.6) <= 0.05 * 47.6
    assert abs(c1["rebound_pct"] - 86.0) <= 5.0
    assert c1["crushed_joints"] == 16

    assert abs(c01["max_down_mm"] - 100.8) <= 0.05 * 100.8
    assert abs(c01["rebound_pct"] - 7.8) <= 1.0
    assert c01["crushed_joints"] == 16

    assert 250.0 <= c001["max_down_mm"] <= 285.0
    assert c001["rebound_pct"] < 2.0
    assert 14 <= c001["crushed_joints"] <= 16


# ---------------------------------------------------------------------------
# Test 10: Refusals (parser, Mode F, tampered DB) + option ordering
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("dim", [2, 3])
def test_10_refusals_and_option_order(dim: int, tmp_path: Path):
    # Options written BEFORE -concrete must succeed and give the same stress as after
    steps = [(-e * L_JOINT, 0.0) for e in TEST2_STRAINS[:7]]
    r_after = _run_disp_path(dim, steps, ["-compactEps", 0.01, "-compactRatio", 0.1])
    r_before = _run_disp_path(
        dim, steps, None, pre_concrete_opts=["-compactEps", 0.01, "-compactRatio", 0.1]
    )
    for a, b in zip(r_after, r_before):
        assert _double_bits(a["force"]) == _double_bits(b["force"])

    conc_str = ", ".join(repr(x) for x in CONCRETE_BASE)
    if dim == 2:
        hdr = (
            "ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 3)\n"
            "ops.node(1, 0.0, 0.0); ops.node(2, 0.05, 0.0)\n"
        )
        base_el = "['LadrunoAEMInterface2D', 1, 1, 2, 0.025, -0.025, 0.025, 0.025, 0.1, 10, '-E', 30e9, '-G', 12.5e9]"
        gf_alone = "['-gf', 100.0]"
        mode_f_setup = (
            "ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 3)\n"
            "ops.aem('init', 1)\n"
            "ops.aem('block', 0, 0.1, 2400.0, '-verts', 4, 0,0, 0.05,0, 0.05,0.05, 0,0.05)\n"
            "ops.aem('block', 1, 0.1, 2400.0, '-verts', 4, 0.05,0, 0.1,0, 0.1,0.05, 0.05,0.05)\n"
        )
        mode_f_cmd = (
            "['interface', 0, 1, 0.05, 0.0, 0.05, 0.05, 4, "
            "'-E', 30e9, '-G', 12.5e9, '-concrete', " + conc_str + "]"
        )
    else:
        hdr = (
            "ops.wipe(); ops.model('basic', '-ndm', 3, '-ndf', 6)\n"
            "ops.node(1, 0.0, 0.0, 0.0); ops.node(2, 0.05, 0.0, 0.0)\n"
        )
        base_el = (
            "['LadrunoAEMInterface3D', 1, 1, 2, 0.025, 0.0, 0.0, "
            "1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.05, 0.1, 4, 4, '-E', 30e9, '-G', 12.5e9]"
        )
        gf_alone = "['-gf', 2.5e6, 100.0]"
        mode_f_setup = (
            "ops.wipe(); ops.model('basic', '-ndm', 3, '-ndf', 6)\n"
            "ops.aem('init', 1)\n"
            "ops.aem('block', 0, 2400.0, '-box', 0.0, 0.0, 0.0, 0.05, 0.05, 0.1)\n"
            "ops.aem('block', 1, 2400.0, '-box', 0.05, 0.0, 0.0, 0.05, 0.05, 0.1)\n"
        )
        mode_f_cmd = (
            "['interface', 0, 1, 0.025, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, "
            "0.05, 0.1, 4, 4, '-E', 30e9, '-G', 12.5e9, '-concrete', " + conc_str + "]"
        )

    # Every refusal must fail with its specific checkCompaction / parser message
    bad_cases = [
        ("k=0", f"['-concrete', {conc_str}, '-compactRatio', 0.0]", ["invalid -compactRatio=0"]),
        ("k=-0.1", f"['-concrete', {conc_str}, '-compactRatio', -0.1]", ["invalid -compactRatio=-0.1"]),
        ("k=1.5", f"['-concrete', {conc_str}, '-compactRatio', 1.5]", ["invalid -compactRatio=1.5"]),
        ("k=NaN", f"['-concrete', {conc_str}, '-compactRatio', float('nan')]", ["invalid -compactRatio=", "must be finite and in (0, 1]"]),
        ("start=0", f"['-concrete', {conc_str}, '-compactEps', 0.0]", ["finite positive strain"]),
        ("start=0.0074", f"['-concrete', {conc_str}, '-compactEps', 0.0074]", ["must be >= 2.5*epsCu"]),
        ("start=0.00749999999", f"['-concrete', {conc_str}, '-compactEps', 0.00749999999]", ["0.00749999999", "must be >= 2.5*epsCu=0.0075"]),
        ("start=1.0", f"['-concrete', {conc_str}, '-compactEps', 1.0]", ["must be < 1"]),
        ("start=NaN", f"['-concrete', {conc_str}, '-compactEps', float('nan')]", ["finite positive strain"]),
        ("elastic_ratio", "['-compactRatio', 0.1]", ["require -concrete"]),
        ("elastic_ratio1", "['-compactRatio', 1.0]", ["require -concrete"]),
        ("elastic_eps", "['-compactEps', 0.02]", ["require -concrete"]),
        ("gf_alone_ratio", f"{gf_alone} + ['-compactRatio', 0.1]", ["require -concrete"]),
        ("gf_alone_eps", f"{gf_alone} + ['-compactEps', 0.02]", ["require -concrete"]),
        ("before_k_high", f"['-compactRatio', 1.5, '-concrete', {conc_str}]", ["invalid -compactRatio=1.5"]),
        ("before_eps_low", f"['-compactEps', 0.0074, '-concrete', {conc_str}]", ["must be >= 2.5*epsCu"]),
    ]

    for bname, tail_expr, expected_substrings in bad_cases:
        code = (
            hdr
            + f"args = {base_el} + {tail_expr}\n"
            + "ops.element(*args)\n"
            + "print('UNEXPECTED_OK')\n"
        )
        p = _run_py_subprocess(code)
        comb = p.stdout + p.stderr
        assert p.returncode != 0 and "UNEXPECTED_OK" not in comb, (
            f"dim={dim} {bname} was not refused!\n{comb}"
        )
        for sub in expected_substrings:
            assert sub in comb, f"dim={dim} {bname}: missing {sub!r} in:\n{comb}"

    # Mode F aem interface works without the options, and refuses both options
    p_mf_ok = _run_py_subprocess(mode_f_setup + f"ops.aem(*({mode_f_cmd}))\nprint('MF_OK')\n")
    assert p_mf_ok.returncode == 0 and "MF_OK" in p_mf_ok.stdout, p_mf_ok.stdout + p_mf_ok.stderr
    for opt_tail in ("['-compactRatio', 0.1]", "['-compactEps', 0.02]"):
        code = (
            mode_f_setup
            + f"args = {mode_f_cmd} + {opt_tail}\n"
            + "ops.aem(*args)\n"
            + "print('UNEXPECTED_OK')\n"
        )
        p = _run_py_subprocess(code)
        comb = p.stdout + p.stderr
        assert p.returncode != 0 and "UNEXPECTED_OK" not in comb, (
            f"dim={dim} Mode F {opt_tail} was not refused!\n{comb}"
        )
        assert "unknown option" in comb.lower(), f"dim={dim} Mode F {opt_tail}: unexpected message:\n{comb}"

    # Tampered database file: first verify an UNTOUCHED copy loads cleanly, then verify
    # bad (compact_eps, compact_ratio) values raise an exception with the exact recvSelf error.
    db_src = tmp_path / f"d{dim}_tamper_src"
    db_src.mkdir()
    _run_disp_path(
        dim,
        [(-e * L_JOINT, 0.0) for e in (0.0020, 0.0030, 0.0074, 0.0200)],
        ["-compactEps", 0.02, "-compactRatio", 0.1],
        save_at_step=(3, db_src / "chk"),
    )
    vec_files = sorted(
        db_src.glob("chk.VECs.*.1"),
        key=lambda p: int(p.name.split(".")[2]),
    )
    assert vec_files, f"No chk.VECs.*.1 files in {list(db_src.iterdir())}"
    ele_vec_name = vec_files[-1].name

    # Untouched copy MUST load cleanly
    untouched = tmp_path / f"d{dim}_untouched"
    untouched.mkdir()
    for f in db_src.iterdir():
        (untouched / f.name).write_bytes(f.read_bytes())
    p_ok = _run_py_subprocess(
        f"ops.database('File', r'{untouched / 'chk'}')\n"
        "ops.restore(1)\n"
        "print('RESTORE_OK')\n"
    )
    assert p_ok.returncode == 0 and "RESTORE_OK" in p_ok.stdout, p_ok.stdout + p_ok.stderr

    tamper_values = [
        ("bad_k_high", 0.02, 1.5, "recvSelf - invalid -compactRatio"),
        ("bad_k_zero", 0.02, 0.0, "recvSelf - invalid -compactRatio"),
        ("bad_k_nan", 0.02, float("nan"), "recvSelf - invalid -compactRatio"),
        ("bad_eps_low", 0.0074, 0.1, "recvSelf - invalid -compactEps"),
        ("bad_eps_one", 1.0, 0.1, "recvSelf - invalid -compactEps"),
        ("bad_eps_neg", -0.01, 0.1, "recvSelf - invalid -compactEps"),
    ]
    for tname, bad_eps, bad_k, expected_msg in tamper_values:
        tdir = tmp_path / f"d{dim}_{tname}"
        tdir.mkdir()
        for f in db_src.iterdir():
            (tdir / f.name).write_bytes(f.read_bytes())
        vpath = tdir / ele_vec_name
        raw = bytearray(vpath.read_bytes())
        old_eps, old_k = struct.unpack("<2d", raw[-16:])
        assert abs(old_eps - 0.02) < 1e-15 and abs(old_k - 0.1) < 1e-15, (
            f"Unexpected tail doubles in {ele_vec_name}: {(old_eps, old_k)}"
        )
        raw[-16:] = struct.pack("<2d", bad_eps, bad_k)
        vpath.write_bytes(raw)

        code = (
            f"ops.database('File', r'{tdir / 'chk'}')\n"
            "ops.restore(1)\n"
            "print('UNEXPECTED_RESTORE_OK')\n"
        )
        p = _run_py_subprocess(code)
        comb = p.stdout + p.stderr
        assert p.returncode != 0 and "UNEXPECTED_RESTORE_OK" not in comb, (
            f"dim={dim} {tname}: bad DB was loaded instead of raising!\n{comb}"
        )
        assert expected_msg in comb, f"dim={dim} {tname}: missing {expected_msg!r} in:\n{comb}"
