"""Pytest gate for the standalone C++17 header-only kernel SRC/material/nD/LadrunoHSKernel.h.

Compiles tests/ladruno_hs_kernel_check.cpp with zero OpenSees dependencies and
verifies:
  1. All 6x6 central-FD tangent checks pass (< 1e-7) in C++17 across all regimes
     for both -lodeShape mc and -lodeShape mn (including HSsmall).
  2. Stress, internal state, cap auto-calibration, and tangent entries match
     the Python reference oracle (tests/ladruno_hs_reference.py) to <= 1e-12.
  3. WP-282 (G03): the INITHIST lines (stderr) of initialize_state_with_history match the
     oracle's mirror to <= 1e-12 (the harness itself exits 21 if the NC or radial path is not
     bit-identical to the memory-free primitive).
  4. WP-282 (G06): the ZEROSTEP line (stderr), the strength-reduction mode's zero-step return
     (HSParams::zero_step_return), matches the oracle's return_map_3d to <= 1e-12 (the harness
     exits 22 if the flag-off nil step is not the bit-identical shortcut, 23 if the flag-on
     return is elastic, outside the reduced failure surface or has a non-finite tangent).
  5. WP-285 (G15): the QTR0V lines (stderr), the q_tr = 0 isotropic cap tangent at a
     gamma_p-virgin state (the shear+cap limit scale, issue 1201), match the oracle's mirror to
     <= 1e-7 per entry (the bar for tangent entries).
"""

from __future__ import annotations

import math
import os
import shutil
import subprocess
from _cxx import cxx_runtime_flags  # WP-199: static GCC runtime on Windows
from pathlib import Path

import numpy as np
import pytest

import ladruno_hs_reference as hs

REPO_ROOT = Path(__file__).resolve().parents[1]
KERNEL_H = REPO_ROOT / "SRC" / "material" / "nD" / "LadrunoHSKernel.h"
CHECK_CPP = REPO_ROOT / "tests" / "ladruno_hs_kernel_check.cpp"


def _compile_and_run_cpp_check(tmp_path: Path) -> tuple[str, str]:
    """Return (stdout, stderr) of the harness. WP-282: feature checks print to stderr only (the
    WP-268 bit-identity lane compares this harness's stdout across two kernel headers)."""
    exe_path = tmp_path / ("ladruno_hs_kernel_check.exe" if os.name == "nt" else "ladruno_hs_kernel_check")
    inc_dir = str(KERNEL_H.parent)

    gxx = shutil.which("g++") or shutil.which("clang++")
    if gxx:
        cmd = [gxx, "-O2", "-std=c++17", str(CHECK_CPP), f"-I{inc_dir}", "-o", str(exe_path), *cxx_runtime_flags()]
        res = subprocess.run(cmd, capture_output=True, text=True, check=False)
        if res.returncode == 0 and exe_path.exists():
            run_res = subprocess.run([str(exe_path)], capture_output=True, text=True, check=True)
            return run_res.stdout, run_res.stderr

    if os.name == "nt":
        setup_bat = REPO_ROOT / "Ladruno_scripts" / "setup_env.bat"
        cl_cmd = (
            f'call "{setup_bat}" >nul 2>&1 && '
            f'cl /nologo /EHsc /O2 /std:c++17 "{CHECK_CPP}" /I"{inc_dir}" /Fe:"{exe_path}"'
        )
        res = subprocess.run(["cmd.exe", "/d", "/s", "/c", cl_cmd], cwd=str(tmp_path), capture_output=True, text=True, check=False)
        if res.returncode == 0 and exe_path.exists():
            run_res = subprocess.run([str(exe_path)], capture_output=True, text=True, check=True)
            return run_res.stdout, run_res.stderr
        pytest.fail(f"Failed to compile C++17 kernel check:\nSTDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}")

    pytest.skip("No C++17 compiler (g++, clang++, or MSVC cl) found")
    return "", ""


def test_cpp17_kernel_standalone_fd_and_python_parity(tmp_path: Path) -> None:
    assert KERNEL_H.exists(), f"Missing {KERNEL_H}"
    assert CHECK_CPP.exists(), f"Missing {CHECK_CPP}"

    stdout, stderr = _compile_and_run_cpp_check(tmp_path)
    assert "LADRUNO_HS_KERNEL_OK" in stdout
    _check_g03_inithist(stderr)

    parity_lines = [ln.strip() for ln in stdout.splitlines() if ln.strip().startswith("PARITY ")]
    assert len(parity_lines) == 2

    for ln in parity_lines:
        parts = ln.split()
        lode_int = int(parts[1])
        lode_str = "mc" if lode_int == 0 else "mn"
        vals = [float(x) for x in parts[3:]]

        p_py = hs.HSParams(
            37000.0, 29600.0, 90000.0, 0.50, 5.0, 38.0, 10.0, K0nc=0.38, lode_shape=lode_str
        )
        st_k0 = hs.initialize_state_from_stress(
            p_py, np.array([100.0, 38.0, 38.0, 0.0, 0.0, 0.0]), ocr=1.0
        )
        e_sc = np.array([1.5e-3, 0.0, 0.0, 1.0e-4, -5.0e-5, 3.0e-5])
        st_out, C_out, reg_out = hs.return_map_3d(p_py, st_k0, e_sc)
        assert reg_out == "shear_cap"

        ref_vals = [
            p_py.alpha_cap,
            p_py.beta_cap,
            st_out.sig[0],
            st_out.sig[1],
            st_out.sig[2],
            st_out.sig[3],
            st_out.sig[4],
            st_out.sig[5],
            st_out.gamma_p,
            st_out.p_p,
            C_out[0, 0],
            C_out[0, 1],
            C_out[3, 3],
        ]
        for k, (v_cpp, v_py) in enumerate(zip(vals, ref_vals)):
            rel = abs(v_cpp - v_py) / max(1.0, abs(v_py))
            tol = 1.0e-12 if k < 10 else 1.0e-7
            assert rel < tol, f"lode={lode_str} field={k}: cpp={v_cpp} vs py={v_py} (rel={rel:.2e})"


# WP-282 (G03): mirror of the INITHIST table in tests/ladruno_hs_kernel_check.cpp
# (check_g03_initialize_with_history): id -> (c, K0nc, OCR, pop, sig6, path). HOST otherwise
# (E50 = Eoed = 35000, Eur = 105000, m 0.5, phi 42, psi 12).
_G03_INITHIST = {
    1: (0.0, 0.5, 1.0, 50.0, [100.0, 50.0, 50.0, 0.0, 0.0, 0.0], "k0nc"),
    2: (0.0, 0.5, 1.5, 0.0, [100.0, 50.0, 50.0, 0.0, 0.0, 0.0], "k0nc"),
    3: (0.0, 0.5, 1.5, 0.0, [100.0, 70.0, 70.0, 0.0, 0.0, 0.0], "k0nc"),
    4: (0.0, 0.5, 1.5, 0.0, [100.0, 70.0, 70.0, 0.0, 0.0, 0.0], "radial"),
    5: (0.0, 0.5, 1.0, 50.0, [0.0, 0.0, 0.0, 0.0, 0.0, 0.0], "k0nc"),
    6: (10.0, 0.4264, 2.5, 0.0, [95.0, 40.5, 40.5, 0.0, 0.0, 0.0], "k0nc"),
    7: (0.0, -1.0, 2.5, 0.0, [100.0, 100.0, 100.0, 21.875, 0.0, 0.0], "k0nc"),
    8: (0.0, 0.5, 1.0, 50.0, [100.0, 70.0, 70.0, 0.0, 0.0, 0.0], "radial"),
    9: (0.0, -1.0, 2.5, 0.0, [100.0, 100.0, 100.0, 21.875, 0.0, 0.0], "radial"),
    10: (10.0, 0.4264, 1.0, 30.0, [95.0, 40.5, 40.5, 0.0, 0.0, 0.0], "radial"),
    11: (10.0, 0.4264, 1.0, 30.0, [0.0, 0.0, 0.0, 0.0, 0.0, 0.0], "radial"),
    12: (0.0, 0.5, 1.2, 50.0, [100.0, 50.0, 50.0, 0.0, 0.0, 0.0], "k0nc"),
}


def _check_g03_inithist(stderr: str) -> None:
    rows = [ln.split() for ln in stderr.splitlines() if ln.startswith("INITHIST ")]
    assert sorted(int(r[1]) for r in rows) == sorted(_G03_INITHIST), rows
    for r in rows:
        c, k0nc, ocr, pop, sig, path = _G03_INITHIST[int(r[1])]
        p_py = hs.HSParams(35000.0, 35000.0, 105000.0, 0.5, c, 42.0, 12.0, K0nc=k0nc, OCR=ocr, pop=pop)
        st = hs.initialize_state_with_history(p_py, np.array(sig), path=path)
        for k, (v_cpp, v_py) in enumerate(zip((float(r[2]), float(r[3])), (st.p_p, st.gamma_p))):
            rel = abs(v_cpp - v_py) / max(1.0, abs(v_py))
            assert rel < 1.0e-12, f"INITHIST {r[1]} field={k}: cpp={v_cpp} vs py={v_py} (rel={rel:.2e})"


# WP-282 (G06): mirror of check_g06_zero_step in tests/ladruno_hs_kernel_check.cpp: the Hostun
# stiffness with c 5, phi 35, psi 5; the state initialize_state_from_stress(sig, OCR); the Msf
# update by F with the cap and K0nc kept; a zero strain increment with zero_step_return on.
_G06_ZEROSTEP = dict(sig=[180.0, 80.0, 100.0, 40.0, 0.0, 0.0], ocr=2.0, F=1.5)


def test_cpp17_kernel_zero_step_return_matches_oracle(tmp_path: Path) -> None:
    """WP-282 (G06): the strength-reduction mode returns a committed stress the reduced strength
    made inadmissible at a ZERO strain increment, in the kernel as in the oracle (<= 1e-12, this
    file's parity bar for state fields). With the flag off, both keep the nil-step shortcut (the
    harness exits 22 otherwise; the oracle leg is asserted here)."""
    _, stderr = _compile_and_run_cpp_check(tmp_path)
    rows = [ln.split() for ln in stderr.splitlines() if ln.startswith("ZEROSTEP ")]
    assert len(rows) == 1, stderr
    reg_cpp = int(rows[0][1])
    vals = [float(v) for v in rows[0][2:]]
    assert len(vals) == 8

    case = _G06_ZEROSTEP
    p = hs.HSParams(35000.0, 35000.0, 105000.0, 0.5, 5.0, 35.0, 5.0)
    st = hs.initialize_state_from_stress(p, np.array(case["sig"]), ocr=case["ocr"])
    F = case["F"]
    phi_r = math.degrees(math.atan(math.tan(math.radians(35.0)) / F))
    pr = hs.HSParams(35000.0, 35000.0, 105000.0, 0.5, 5.0 / F, phi_r, min(5.0, phi_r), K0nc=p.K0nc,
                     alpha_cap=p.alpha_cap, beta_cap=p.beta_cap)
    out, _, reg = hs.return_map_3d(pr, st, st.eps.copy())
    assert reg == "elastic" and np.array_equal(out.sig, st.sig)          # flag off: the shortcut
    pr.zero_step_return = True
    out, _, reg = hs.return_map_3d(pr, st, st.eps.copy())
    codes = {"elastic": 0, "shear": 1, "failure": 2, "cap": 3, "shear_cap": 4, "failure_cap": 5,
             "tension": 6}
    assert reg != "elastic" and codes[reg] == reg_cpp, (reg, reg_cpp)
    ref = list(out.sig) + [out.gamma_p, out.p_p]
    for k, (v_cpp, v_py) in enumerate(zip(vals, ref)):
        rel = abs(v_cpp - v_py) / max(1.0, abs(v_py))
        assert rel < 1.0e-12, f"ZEROSTEP field={k}: cpp={v_cpp} vs py={v_py} (rel={rel:.2e})"


# WP-285 (G15): mirror of check_g15_qtr0v_tangent in tests/ladruno_hs_kernel_check.cpp: the base
# deck (E50 37000, Eoed 29600, Eur 90000, m 0.5, c 5, phi 38, psi 10, K0nc 0.38), a gamma_p-virgin
# isotropic state (sig 100 iso, OCR 1) and an isotropic cap step (q_tr = 0).
_G15_QTR0V = dict(sig=[100.0, 100.0, 100.0, 0.0, 0.0, 0.0], ocr=1.0,
                  eps=[2.0e-3, 2.0e-3, 2.0e-3, 0.0, 0.0, 0.0])


def test_cpp17_kernel_g15_qtr0v_tangent_matches_oracle(tmp_path: Path) -> None:
    """WP-285 (G15, issue 1201): the q_tr = 0 isotropic cap tangent at a gamma_p-virgin state takes
    the shear+cap limit scale in the kernel as in the oracle (36 entries, rel 1e-7: this file's
    bar for tangent entries, as the PARITY line's C entries). The oracle mirrors the formula
    (tests/ladruno_hs_reference.py, isotropic branch); before the kernel fix the kernel's cap-only
    deviatoric block is 0.753 / 0.631 = 1.19 x the oracle's."""
    _, stderr = _compile_and_run_cpp_check(tmp_path)
    rows = [ln.split() for ln in stderr.splitlines() if ln.startswith("QTR0V ")]
    assert sorted(int(r[1]) for r in rows) == [0, 1], stderr
    case = _G15_QTR0V
    for r in rows:
        lode_str = "mc" if int(r[1]) == 0 else "mn"
        assert int(r[2]) == 3, f"QTR0V {lode_str}: regime {r[2]}, want 3 (cap)"
        vals = [float(v) for v in r[3:]]
        assert len(vals) == 36
        p_py = hs.HSParams(37000.0, 29600.0, 90000.0, 0.50, 5.0, 38.0, 10.0, K0nc=0.38,
                           lode_shape=lode_str)
        st = hs.initialize_state_from_stress(p_py, np.array(case["sig"]), ocr=case["ocr"])
        assert st.gamma_p <= 1.0e-12
        out, C_py, reg = hs.return_map_3d(p_py, st, np.array(case["eps"]))
        assert reg == "cap"
        for k, (v_cpp, v_py) in enumerate(zip(vals, C_py.reshape(-1))):
            rel = abs(v_cpp - v_py) / max(1.0, abs(v_py))
            assert rel < 1.0e-7, (f"QTR0V {lode_str} C[{k // 6}][{k % 6}]: cpp={v_cpp} vs py={v_py} "
                                  f"(rel={rel:.2e})")
