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
  6. WP-285 (G08): the ORIGIN lines (stderr), a flipped HSsmall point's end state after a
     post-flip reversal and rejoin (the Masing rejoin measured from the last small-strain reset,
     HSState::e_dev_ref), match the oracle to <= 1e-12 (the harness exits 24 if the flipped point
     and its -sig03 twin differ, 25 if initialize_state_from_stress keeps a stale e_dev_ref).
  7. WP-285 (G14): the SUBSTEP lines (stderr) of the -substep driver: the K = 1 analytic and K > 1
     frozen-schedule FD tangents against central FD, the zero-increment and first-pass identities
     with the default map, the strength-reduction and stress-free projections, continuity and
     the wild-increment bound (the harness exits 26-29).
  8. WP-285 (G07 floor, owner decision): the TFLOOR lines (stderr) of the tension-tangent floor at a
     fully detached tension return (tension corner modes 2 and 5, mode 3 with a frozen cap (WP-1368), and
     every mode at q_lim == 0, the stress-free c' = 0 apex point): state and regime bit for bit with the no-floor
     computation, C_alg == C_nofloor + 1e-3 C_e there and untouched elsewhere, nothing done when
     doTangent is false (the harness exits 34).
  9. WP-285 (G07): the G07 lines (stderr) of the floored-apex tension check: continuity sweeps of
     p_tr across p_cut = p_min - c cot phi for six variants x three (p0, q_tr) cases, and the FD
     tangent at a floored-apex tension return against the no-floor tangent plus the floor form there
     (the harness exits 33; it replaces the pre-WP-285 apex block, exit 7, which pinned
     sigma = p_cut I).
 10. WP-310 (G10): `-smallStrainMeasure plaxis` (HSParams::ss_measure, gamma07_k()): the G10 lines
     (stderr). The constant kTwoOverSqrt3 is the double nearest 2/sqrt(3) (checked exactly here); the
     PLAXIS path's end state (G10PAR) matches the oracle with ss_measure="plaxis" to <= 1e-12 (the harness
     exits 32 if the accessor, the predictor's G0 / 1.385 at gamma_s = gamma_07, the rescale identity
     plaxis(g) == norm(g k) bit for bit, or the FD tangents under PLAXIS fail).
 11. WP-310 (G17): the G17 lines (stderr) of the plastic strain tensor HSState::eps_p and the state-measure
     helpers: the principal-measure identity, elastic bitwise, the m = 0 closed form over regimes 3 / 4 / 6 (also
     through -substep, and with -tension rankine since G05), doTangent = false bits, the mobilisation and cap-state
     closed forms (the harness exits 31).
 12. WP-310 (G05): `-tension rankine` (solve_rankine_corner): the G05 lines (stderr) of the admissibility sweep, the
     mode coverage (TC and TFC by constructed trials), the FD tangents, the continuity rays, the inactive identity
     and the skip invariant (the harness exits 30).
 13. WP-310 (G13): phi = 0 (solve_phi0_q): the G13 lines (stderr) of finalize, the closed forms and the FD tangents
     (the harness exits 38 / 37), and the G13 ISO / ISOC lines of the isotropic gamma_p-virgin tension tangent, the
     one-sided limit whatever mode the root takes (owner decision Q1(a) 2026-12-12), against the oracle; the G13
     ISONV / ISOCNV lines of the same trials from a committed gamma_p > 0 (deviatoric scale 1, review round 1).
 14. WP-1264: a failure return is accepted only inside the shear surface (the harness exits 64). The WP1264 lines
     (stderr) are compared with the oracle in test_wp1264_hs_dense_cap_return.py.
 15. WP-1368: the WP1368 lines (stderr) of the hardening cap at the mean tension cut: no stress jump when the trial
     crosses the cut, the shear strength of a stress-free cohesive point, no return below the cut in 200,000 random
     steps, the tangent and the surfaces in corner modes 3 to 5, the stop of a cohesionless point under p_min, also
     with -substep, and the refusal of a cone return below the cut without a solution at the cut (the harness exits 68).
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


# WP-285 (G08): mirror of check_g08_strain_origin in tests/ladruno_hs_kernel_check.cpp: the G08
# column set (E50 = Eoed = 40000, Eur 120000, m 0.5, c 1, phi 35, psi 5; HSsmall G0_ref 150000,
# gamma_07 2e-4), the stage-0 K0 stress and strain of a flipped point, id -> (OCR, stiff_stress,
# compaction C, gamma legs (n, end)).
_G08_SIG = [74.3447, 174.3447, 74.3447, 0.0, 0.0, 0.0]
_G08_EPS0 = [0.0, 1.0e-3, 0.0, 0.0, 0.0, 0.0]
_G08_ORIGIN = {
    1: (20.0, "p", 0.0, ((10, 1.0e-4), (20, -1.0e-4), (30, 2.0e-4))),
    2: (1.0, "sigma3", 0.2, ((10, 1.0e-4), (20, -1.0e-4), (25, 1.5e-4))),
}


def _g08_origin_oracle(ocr, stiff, cc, legs):
    """The harness's staged point A on the oracle: initialize_state_with_history on the flip's
    route, then applyStageTransition's restore (eps = eps0, e_dev = e_dev_ref = dev(eps0), the
    kernel's arithmetic), then return_map_3d along the same gamma grid (a + (b - a) k / n)."""
    p = hs.HSParams(40000.0, 40000.0, 120000.0, 0.5, 1.0, 35.0, 5.0, OCR=ocr, stiff_stress=stiff,
                    use_small_strain=True, G0_ref=150000.0, gamma_07=2.0e-4)
    st = hs.initialize_state_with_history(p, np.array(_G08_SIG), path=hs.ocr_path_for_route("k0nc", True))
    e = np.array(_G08_EPS0)
    ev = (e[0] + e[1] + e[2]) / 3.0
    st.eps = e.copy()
    st.e_dev = np.array([[e[0] - ev, 0.5 * e[3], 0.5 * e[5]], [0.5 * e[3], e[1] - ev, 0.5 * e[4]],
                         [0.5 * e[5], 0.5 * e[4], e[2] - ev]])
    st.e_dev_ref = st.e_dev.copy()
    a, cum, gp, reg = 0.0, 0.0, 0.0, "elastic"
    for n, b in legs:
        for k in range(1, n + 1):
            g = a + (b - a) * k / n
            cum += abs(g - gp)
            gp = g
            st, _, reg = hs.return_map_3d(p, st, np.array([0.0, e[1] + cc * cum, 0.0, g, 0.0, 0.0]))
        a = b
    return st, reg


def test_cpp17_kernel_g08_strain_origin_matches_oracle(tmp_path: Path) -> None:
    """WP-285 (G08): the HSsmall extended-Masing rejoin measures |e_dev - e_dev_ref| from the last
    small-strain reset, in the kernel as in the oracle. The harness itself exits 24 if a flipped
    point and its -sig03 twin differ (> 1e-10 relative) and 25 if initialize_state_from_stress keeps
    a stale e_dev_ref. Here the ORIGIN lines (stderr: A's end state after a flip with stage-0
    strain and a post-flip reversal and rejoin) match the oracle.

    Tolerances, fixed 2026-12-10 before the first run (state values only, no tangent entries):
    rel < 1e-12, this file's parity bar for state fields; the denominator is max(1, |v|) for
    stresses (kPa, the file's convention) and max(gamma_07, |v|) for the strain-like gamma_hist_max
    and H, so a strain of order 1e-4 is not compared against a floor of 1 (which would pass
    vacuously); regime and is_virgin exactly."""
    _, stderr = _compile_and_run_cpp_check(tmp_path)
    rows = [ln.split() for ln in stderr.splitlines() if ln.startswith("ORIGIN ")]
    assert sorted(int(r[1]) for r in rows) == sorted(_G08_ORIGIN), stderr
    codes = {"elastic": 0, "shear": 1, "failure": 2, "cap": 3, "shear_cap": 4, "failure_cap": 5,
             "tension": 6}
    for r in rows:
        ocr, stiff, cc, legs = _G08_ORIGIN[int(r[1])]
        st, reg = _g08_origin_oracle(ocr, stiff, cc, legs)
        assert codes[reg] == int(r[2]), (r[1], reg, r[2])
        vals = [float(v) for v in r[3:16]]
        assert len(vals) == 13 and len(r) == 17, r
        H = st.H_hist
        ref = list(st.sig) + [st.gamma_hist_max, H[0, 0], H[1, 1], H[2, 2], H[0, 1], H[1, 2], H[0, 2]]
        for k, (v_cpp, v_py) in enumerate(zip(vals, ref)):
            scale = 1.0 if k < 6 else 2.0e-4
            rel = abs(v_cpp - v_py) / max(scale, abs(v_py))
            assert rel < 1.0e-12, f"ORIGIN {r[1]} field={k}: cpp={v_cpp} vs py={v_py} (rel={rel:.2e})"
        assert int(r[16]) == (1 if st.is_virgin else 0), (r[1], r[16], st.is_virgin)


def test_cpp17_kernel_g14_substep_driver(tmp_path: Path) -> None:
    """WP-285 (G14): return_map_3d_comp_substep, the -substep driver (modified Euler on the stiffness
    scale with local error control). The harness exits 26-29 on a failed gate (see the comment
    block above check_g14_substep in ladruno_hs_kernel_check.cpp, where the bars are fixed with
    their reasons); here the SUBSTEP lines (stderr) are read back, so a block that stopped printing
    or a case that ran on the wrong branch fails too:
      26  ten K = 1 cases (5 x fd/dual), one substep each, |C - FD| / |FD| <= 1e-6;
      27  seven K > 1 cases, more than one substep each, <= 1e-4 against the frozen-schedule FD;
      28  16 zero-increment and 128 first-pass identities; the strength-reduction zero step is the
          default map (same regime, not elastic), its three nonzero increments are projected and
          never fail the error test at dT_min;
      29  continuity ratio <= 2; six wild increments, each within 16384 attempts, 30 s in all;
          (review round 1) four stress-free oedometer increments: clay 0.12 and sand 0.02 fail the
          error test at dT_min and must REFUSE (min_refused 1; the pre-review kernel force-accepted
          5 and 11 substeps there), clay 0.08 and sand 0.012 must be accepted (min_refused 0).
    The bars are the harness's (fixed 2026-12-10 before the first run against the fork header;
    the dtmin rows before the review run)."""
    _, stderr = _compile_and_run_cpp_check(tmp_path)
    rows = [ln.split() for ln in stderr.splitlines() if ln.startswith("SUBSTEP ")]
    by = {}
    for r in rows:
        by.setdefault(r[1], []).append(r[2:])
    k1 = by.get("26", [])
    assert len(k1) == 10, stderr
    for name, corner, reg, K, rel in k1:
        assert int(K) == 1 and int(reg) >= 0 and float(rel) <= 1.0e-6, (name, corner, reg, K, rel)
    kn = by.get("27", [])
    assert len(kn) == 7, stderr
    for name, reg, K, rej, rel in kn:
        assert int(K) > 1 and float(rel) <= 1.0e-4, (name, reg, K, rej, rel)
    r28 = by.get("28", [])
    assert ["identity", "16", "128"] in r28, r28
    zero = [r for r in r28 if r[0] == "srf_zero"]
    assert len(zero) == 1 and zero[0][1] == zero[0][2] != "0" and zero[0][3] == "1", zero
    srf = [r for r in r28 if r[0] == "srf"]
    assert len(srf) == 3, r28
    for _, reg, K, rej, min_ref, proj, f_rel in srf:
        assert int(min_ref) == 0 and int(proj) == 1 and float(f_rel) <= 1.0e-9, (reg, K, rej, min_ref, proj, f_rel)
    r29 = by.get("29", [])
    cont = [r for r in r29 if r[0] == "continuity"]
    assert len(cont) == 1 and float(cont[0][1]) <= 2.0, r29
    wild = [r for r in r29 if r[0] == "wild"]
    assert len(wild) == 6, r29
    for _, w, base, reg, K, rej, min_ref in wild:
        assert int(K) + int(rej) <= 16384, (w, base, reg, K, rej, min_ref)
    wall = [r for r in r29 if r[0] == "wall"]
    assert len(wall) == 1 and float(wall[0][1]) <= 30.0, r29
    dtmin = {r[1]: r[2:] for r in r29 if r[0] == "dtmin"}
    assert sorted(dtmin) == ["clay_0.08", "clay_0.12", "sand_0.012", "sand_0.02"], r29
    for name, (reg, K, rej, min_ref) in dtmin.items():
        refuse = name in ("clay_0.12", "sand_0.02")
        assert (int(reg) == -1) == refuse and int(min_ref) == int(refuse), (name, reg, K, rej, min_ref)


def test_cpp17_kernel_tension_floor(tmp_path: Path) -> None:
    """WP-285 (G07 floor, owner decision 2026-12-10: "keep a 1e-3*C_e tangent floor at a fully
    detached tension point, in both apex cases. Only the tangent changes"). The harness exits 34 on
    a failed gate (the block comment above check_tension_floor in ladruno_hs_kernel_check.cpp); here
    the TFLOOR lines (stderr) are read back, so a block that stopped printing fails too. Bars, fixed
    2026-12-10 before the first run against the floored header:
      row   every tension return of the scenarios (MC and MN, HS and HSsmall, case b) has ok = 1 (state
            and regime == the no-floor computation; C_alg == C_nofloor + 1e-3 C_e entry for entry
            where detached, memcmp-equal elsewhere), and detached exactly when the mode is 2 or 5, or 3 with
            a frozen cap (the row's last field; WP-1368: before it, 2 or 3);
      modes per lode shape every tension mode 0..5 is exercised (0..3 before WP-1368);
      oedo  the WP-282 bare InitialStateAnalysis-off oedometer state with c' = 1 is detached, its
            no-floor C_yy is singular (<= 1e-6 C_e_yy; round-off: this check prints 3.2e-11 kPa MC
            and 4.0e-14 MN, the G07 report's probe of the binary measured 1.2e-11) and its C_yy is
            the floor, 1e-3 C_e_yy to 1e-6 relative; since WP-285 G07 the same for c' = 0 (oedo_c0:
            at most 2.1e-12 kPa in magnitude here without a floor, 4.1e-13 in the G07 report's
            unfloored first attempt);
      casea (WP-285 G07, fixed before the G07 run) the floored-apex decks (sigma_t = 10 c cot phi,
            T5, c = 0) have tension returns, at least one detached per lode shape, every one ok;
      dotangent  doTangent = false at a detached return leaves C_alg untouched;
      sf    (WP-285 G07 floor at the stress-free c' = 0 apex point, owner decision 2026-12-10, part 3:
            "Floor it: floor mode 0 only where q_lim = 0, the stress-free c' = 0 point"; bars fixed
            before the first run) a mode-0 return whose q_lim (the solver's own min(q_fail, q_cap),
            copied in tf_mode) is exactly 0.0 is detached too: the cap has collapsed to the apex at
            p_cut, q_tr == 0 there and every q_tr > 0 is mode 3 (frozen). Five rows per lode shape from the
            stress-free start of the oedo decks: sf_c0_zero (zero increment: mode 0, qlim0 1),
            sf_c0_isoe / sf_c0_isoc (isotropic 1e-6) detached and ok, their bulk m^T C m / 9 the
            floor's, 1e-3 m^T C_e m / 9 to 1e-6 relative (the oedo bar): the pre-G07 apex tangent's bulk
            part restored; sf_c1_zero / sf_c1_isoe (c' = 1: mode 0 with q_lim > 0) NOT detached,
            memcmp-unchanged, bulk <= 1e-6 of the floor's (the unfloored 2 G I_dev kept). Every row:
            detached exactly by the rule of `row`, or with qlim0 1. The boundary of the rule
            (review round 1, bars fixed before the run; the last field of an sf line is q_lim):
            sf_c0_hard / sf_c0_ulp, the c' = 0 deck at sigma = (3/32) I with p_p = p_min (1 + 1e-12)
            / nextafter(p_min) (the cap not collapsed), zero increment: mode 0, 0 < q_lim < 1e-6 /
            1e-8, NOT detached, memcmp-unchanged, bulk <= 1e-6 of the floor's. A toleranced trigger
            (q_lim < 1e-6: both rows; < 1e-8: sf_c0_ulp) floors them, and the harness exits 34.
    Before the floor (the hook declared, no floor) the harness exits 34 at the first detached row
    (hs_m2, MC). Before part 3 (header of 14c6fa0cc) it exits 34 at sf_c0_zero (C_alg not the floor
    form: the mode-0 tangent 2 G I_dev with zero bulk)."""
    _, stderr = _compile_and_run_cpp_check(tmp_path)
    rows = [ln.split() for ln in stderr.splitlines() if ln.startswith("TFLOOR ")]
    body = [r[2:] for r in rows if r[1] == "row"]
    assert len(body) >= 40, stderr
    for lode, name, mode, qlim0, det, ok, frozen in body:
        assert ok == "1", (lode, name, mode, qlim0, det)
        floored = mode in ("2", "5") or (mode == "3" and frozen == "1") or qlim0 == "1"
        assert frozen == "0" or "_c0_" in name, (lode, name)   # only a cohesionless step from under p_min
        assert det == ("1" if floored else "0"), (lode, name, mode, qlim0, det)
    sf = [r[2:] for r in rows if r[1] == "sf"]
    assert sorted((r[0], r[1]) for r in sf) == sorted(
        (lode, n) for lode in ("0", "1")
        for n in ("sf_c0_zero", "sf_c0_isoe", "sf_c0_isoc", "sf_c1_zero", "sf_c1_isoe",
                  "sf_c0_hard", "sf_c0_ulp")), rows
    for lode, name, mode, qlim0, det, ok, b_off, b_on, b_e, q_lim in sf:
        b_off, b_on, b_e, q_lim = float(b_off), float(b_on), float(b_e), float(q_lim)
        assert ok == "1", (lode, name, mode, qlim0, det)
        if name in ("sf_c0_hard", "sf_c0_ulp"):   # mode 0 with a small positive q_lim: no floor
            assert (mode, qlim0, det) == ("0", "0", "0"), (lode, name, mode, qlim0, det)
            assert 0.0 < q_lim < (1.0e-8 if name == "sf_c0_ulp" else 1.0e-6), (lode, name, q_lim)
            assert abs(b_on) <= 1.0e-6 * 1.0e-3 * b_e, (lode, name, b_on, b_e)
        elif name.startswith("sf_c0_"):
            assert det == "1", (lode, name, mode, qlim0)
            if name == "sf_c0_zero":
                assert mode == "0" and qlim0 == "1", (lode, name, mode, qlim0)
            assert abs(b_on / (1.0e-3 * b_e) - 1.0) <= 1.0e-6, (lode, name, b_off, b_on, b_e)
        else:
            assert (mode, qlim0, det) == ("0", "0", "0"), (lode, name, mode, qlim0, det)
            assert abs(b_on) <= 1.0e-6 * 1.0e-3 * b_e, (lode, name, b_on, b_e)
    modes = {r[2]: [int(v) for v in r[3:]] for r in rows if r[1] == "modes"}
    assert sorted(modes) == ["0", "1"] and all(len(c) == 6 for c in modes.values()), modes   # LODE_MC, LODE_MN
    for lode, counts in modes.items():
        assert all(n > 0 for n in counts), (lode, counts)
    casea = {r[2]: (int(r[3]), int(r[4])) for r in rows if r[1] == "casea"}
    assert sorted(casea) == ["0", "1"], rows
    for lode, (n_ten, n_det) in casea.items():
        assert n_ten > 0 and n_det > 0, (lode, n_ten, n_det)
    oedo = [r[2:] for r in rows if r[1] in ("oedo", "oedo_c0")]
    assert len(oedo) == 4, rows
    for lode, mode, c_off, c_on, c_e in oedo:
        c_off, c_on, c_e = float(c_off), float(c_on), float(c_e)
        assert mode == "2", (lode, mode)
        assert abs(c_off) <= 1.0e-6 * c_e, (lode, c_off, c_e)
        assert abs(c_on / (1.0e-3 * c_e) - 1.0) <= 1.0e-6, (lode, c_on, c_e)
    assert [r[2] for r in rows if r[1] == "dotangent"] == ["1"], rows


def test_cpp17_kernel_g07_floored_apex(tmp_path: Path) -> None:
    """WP-285 (G07): the tension cutoff at the floored apex p_cut = p_min - c cot phi goes through
    solve_tension_corner. The harness exits 33 on a failed gate (see the comment block above
    check_g07_floored_apex in ladruno_hs_kernel_check.cpp); here the G07 lines (stderr) are read
    back, so a block that stopped printing fails too. Bars, fixed 2026-12-10 before the first run:
      sweep  per lode shape 6 variants x 3 (p0, q_tr) cases, 401 returns each from isotropic p0 with
             p_tr swept to -0.3 kPa: no neighbour stress change > 100x the median AND > 0.01 kPa
             (apex_jump_sweep.py's criterion, fixed before the T5 probe); psi = 0 reaches tension;
      fd     the 6x6 tangent at a floored-apex tension return against central FD, <= 1e-7 (the
             harness's FD bar for every regime). That return is on the failure line, fully detached,
             so (G07 floor, owner decision 2026-12-10, declared before the G07 run) the FD is compared
             with the no-floor tangent and the shipped one must be exactly that + 1e-3 C_e (floor).
    Before the fix the harness exits 33 at the first sweep (2.921 kPa against a median of 1.2e-4)
    and the FD error at the floored apex is 156.6 (the 1e-3 C_e floor against an exact map)."""
    _, stderr = _compile_and_run_cpp_check(tmp_path)
    rows = [ln.split() for ln in stderr.splitlines() if ln.startswith("G07 ")]
    sweeps = [r for r in rows if r[1] == "sweep"]
    fds = [r for r in rows if r[1] == "fd"]
    floors = [r for r in rows if r[1] == "floor"]
    assert len(sweeps) == 36 and len(fds) == 2 and len(floors) == 2, stderr
    for _, _, lode, name, p0, q, mx, med, n_ten in sweeps:
        mx, med = float(mx), float(med)
        assert not (mx > 100.0 * max(med, 1.0e-15) and mx > 0.01), (lode, name, p0, q, mx, med)
        if name == "psi0":
            assert int(n_ten) > 0, (lode, name, p0, q, n_ten)
    for _, _, lode, rel in fds:
        assert float(rel) <= 1.0e-7, (lode, rel)
    for _, _, lode, mode, det, ok in floors:
        assert det == "1" and mode == "2" and ok == "1", (lode, mode, det, ok)


def test_cpp17_kernel_wp1368_tension_cut(tmp_path: Path) -> None:
    """WP-1368 (issue 1368): the cap hardens at the mean tension cut, and a cone return below the cut goes to the same
    corner. The harness exits 68 on a failed mark (the comment block above check_wp1368_tension_cut in
    ladruno_hs_kernel_check.cpp, fixed before the first run); here its WP1368 lines (stderr) are read back, so a block
    that stopped printing fails too. With the kernel before WP-1368 the jump is 0.5506 kPa, the shear stresses are
    1.48 / 0.74 / 2.34 kPa, and 1,480 of 100,000 random returns lie below the cut."""
    _, stderr = _compile_and_run_cpp_check(tmp_path)
    rows = [ln.split()[1:] for ln in stderr.splitlines() if ln.startswith("WP1368 ")]
    assert ["OK"] in rows, stderr[-3000:]
    by = {k: [r[1:] for r in rows if r[0] == k] for k in ("jump", "shear", "cut", "fd", "surf", "c0", "refused")}
    assert [r[0] for r in by["jump"]] == ["0", "1"] and all(float(r[2]) < 1.0e-9 for r in by["jump"]), by["jump"]
    want = {"20": 17.547, "5": 4.5315, "50": 40.611}
    assert len(by["shear"]) == 18, by["shear"]
    for c, ev, n, tau, p in by["shear"]:
        assert abs(float(tau) / want[c] - 1.0) <= 1.0e-3, (c, ev, n, tau)
    assert [r[0] for r in by["cut"]] == ["1", "1000"], by["cut"]
    for _, n, refused, over, below, worst in by["cut"]:
        assert int(n) == 100000 and int(over) > 0 and int(below) == 0 and float(worst) <= 1.0e-12, by["cut"]
    assert sorted((r[0], r[1]) for r in by["fd"]) == [(m, h) for m in "345" for h in "01"], by["fd"]
    for m, h, n, err in by["fd"]:
        assert int(n) >= 50 and float(err) < 1.0e-6, (m, h, n, err)
    assert len(by["surf"]) == 1 and by["surf"][0][5] == "1", by["surf"]
    assert [r[0] for r in by["c0"]] == ["0", "3"] and all(int(r[1]) < 0 for r in by["c0"]), by["c0"]
    assert by["refused"] == [["0", "3"], ["1", "3"]], by["refused"]



def _g10_kernel_constant_is_nearest(k: float) -> bool:
    """k is the double nearest 2/sqrt(3): the root lies between the midpoints of k and its two neighbours,
    tested in exact rationals as 3 d^2 < 4 (d > 0), so no square root is evaluated."""
    from fractions import Fraction

    def below_root(d: Fraction) -> bool:   # d < 2/sqrt(3)  <=>  3 d^2 < 4 (d > 0)
        return 3 * d * d < 4

    lo, hi = Fraction(math.nextafter(k, 0.0)), Fraction(math.nextafter(k, 2.0))
    kf = Fraction(k)
    # 2/sqrt3 lies in [(lo + k)/2, (k + hi)/2]: the lower midpoint is below the root, the upper one not.
    return below_root((lo + kf) / 2) and not below_root((kf + hi) / 2)


def _g10_oracle_path(lode: str):
    p = hs.HSParams(30000.0, 30000.0, 90000.0, 0.55, 0.0, 38.0, 8.0, K0nc=0.38, lode_shape=lode,
                    use_small_strain=True, G0_ref=112500.0, gamma_07=2.0e-4, ss_measure="plaxis")
    st = hs.initialize_state_from_stress(p, np.array([150.0, 95.0, 65.0, 12.0, -8.0, 5.0]), ocr=5.0)
    path = [[2.0e-4, -1.0e-4, -1.0e-4, 1.5e-4, 0.0, 0.0],
            [4.0e-4, -2.0e-4, -2.0e-4, 3.0e-4, 0.0, 0.0],
            [-2.0e-4, 1.0e-4, 1.0e-4, -1.5e-4, 0.0, 0.0],
            [3.2e-4, -1.4e-4, -1.5e-4, 2.5e-4, -2.0e-5, 1.0e-5],
            [1.4e-3, -6.0e-4, -5.0e-4, 4.0e-4, -1.0e-4, 1.0e-4],
            [2.4e-3, -1.0e-3, -9.0e-4, 6.0e-4, -1.0e-4, 1.0e-4]]
    reg = "elastic"
    for e in path:
        st, _, reg = hs.return_map_3d(p, st, np.array(e))
    return st, reg


def test_cpp17_kernel_g10_plaxis_measure(tmp_path: Path) -> None:
    """WP-310 (G10): `-smallStrainMeasure plaxis` reads gamma_07 as gamma_07 * kTwoOverSqrt3 (PLAXIS's
    gamma_s = sqrt(3/2 e:e) against the kernel's gamma = sqrt(2 e:e)). The harness exits 32 on a failed
    gate (the comment block above check_g10_plaxis_measure); here the G10 lines (stderr) are read back, so
    a block that stopped printing fails too. Bars, fixed before the first run (wave-c/G10/declarations_after.md):
      K      kTwoOverSqrt3 == 1.1547005383792515 and it is the double nearest 2/sqrt(3) (exact rationals);
      PATH   per Lode shape the path reaches shear yielding (regime 1) and its virgin flags go 1 -> 0 (the
             reversal) -> 1 (the rejoin past the maximum): the rescale identity ran through every branch;
             the unscaled control differs by > 1e-3 kPa;
      PAR    the PLAXIS path's end state against tests/ladruno_hs_reference.py with ss_measure="plaxis":
             rel < 1e-12 (this file's bar for state fields; denominator max(1, |v|) for stresses and
             p_p, max(gamma_07, |v|) for gamma_p, gamma_hist_max and H), regime and virgin exactly."""
    _, stderr = _compile_and_run_cpp_check(tmp_path)
    assert "G10 OK" in stderr, stderr[-3000:]
    k_rows = [ln.split() for ln in stderr.splitlines() if ln.startswith("G10 K ")]
    assert len(k_rows) == 1, stderr[-3000:]
    k = float(k_rows[0][2])
    assert k == 1.1547005383792515 == hs._TWO_OVER_SQRT3
    assert _g10_kernel_constant_is_nearest(k)
    assert not _g10_kernel_constant_is_nearest(2.0 / math.sqrt(3.0))   # the expression is one ulp off

    paths = [ln for ln in stderr.splitlines() if ln.startswith("G10PATH ")]
    assert len(paths) == 2, stderr[-3000:]
    for ln in paths:
        head, tail = ln.split("|")
        regs = [int(v) for v in head.split()[2:]]
        virg, ctrl = tail.split("control")
        flags = [int(v) for v in virg.split()]
        assert len(regs) == 6 and len(flags) == 6, ln
        assert 1 in regs, ln
        assert flags[1] == 1 and flags[2] == 0 and flags[4] == 1, ln
        assert float(ctrl) > 1.0e-3, ln

    codes = {"elastic": 0, "shear": 1, "failure": 2, "cap": 3, "shear_cap": 4, "failure_cap": 5,
             "tension": 6}
    rows = [ln.split() for ln in stderr.splitlines() if ln.startswith("G10PAR ")]
    assert sorted(int(r[1]) for r in rows) == [0, 1], stderr[-3000:]
    for r in rows:
        assert len(r) == 19, r
        st, reg = _g10_oracle_path("mc" if int(r[1]) == 0 else "mn")
        assert codes[reg] == int(r[2]), (r[1], reg, r[2])
        H = st.H_hist
        ref = list(st.sig) + [st.gamma_p, st.p_p, st.gamma_hist_max,
                              H[0, 0], H[1, 1], H[2, 2], H[0, 1], H[1, 2], H[0, 2]]
        vals = [float(v) for v in r[3:18]]
        for i, (v_cpp, v_py) in enumerate(zip(vals, ref)):
            scale = 1.0 if (i < 6 or i == 7) else 2.0e-4
            rel = abs(v_cpp - v_py) / max(scale, abs(v_py))
            assert rel < 1.0e-12, f"G10PAR {r[1]} field={i}: cpp={v_cpp} vs py={v_py} (rel={rel:.2e})"
        assert int(r[18]) == (1 if st.is_virgin else 0), (r[1], r[18], st.is_virgin)


def test_cpp17_kernel_g11_contractancy(tmp_path: Path) -> None:
    """WP-310 (G11): `-contractancy psi | liDafalias`. The harness exits 35 (the rule, finalize gating, the corner
    admissibility grid and its boundary) or 36 (FD tangents at contractant returns) on a failed gate (the comment
    block above check_g11_contractancy); here its G11 lines (stderr) are read back, so a block that stopped printing
    fails too, and the admissibility minimum is checked against tests/ladruno_hs_reference.py. Bars fixed before the
    runs (wave-c/G11/declarations_after.md, with amendment 1: the two near-failure regime-1 legs are judged by a
    Richardson central difference at the same 1e-7, the plain one carrying an O(h^2) truncation of ~1e-6 there on the
    shipped default rule too). WP-324: the liDafalias values at phi 35, psi 5 for four K0nc (G11VAL) equal the Python
    mirror to 1e-14, and its calibrated cap to 1e-12 relative; they do not depend on K0nc."""
    _, stderr = _compile_and_run_cpp_check(tmp_path)
    assert "G11 OK" in stderr, stderr[-3000:]
    lines = stderr.splitlines()
    rule = [ln.split() for ln in lines if ln.startswith("G11RULE ")]
    assert sorted(r[1] for r in rule) == ["ld_35_5", "ld_42_16", "ld_b1", "ld_t7", "ld_till", "off_base", "psi_m3"], rule
    for r in rule:
        assert float(r[3]) <= 1.0e-14 and float(r[5]) <= 1.0e-12 and r[7] == "1", r
    adm = [ln.split() for ln in lines if ln.startswith("G11ADM ") and "boundary" not in ln]
    assert len(adm) == 6, adm
    for r in adm:
        psi = float(r[3])
        assert float(r[5]) == float(r[7]), r
        po = hs.HSParams(15460.0 * 1.1 / 2.0, 6150.0, 25750.0, 0.7, 6.0, 28.0, psi, 0.29, 100.0, 0.9, 0.8,
                         lode_shape=r[1], contractancy="psi")
        assert abs(po.D_min - float(r[5])) <= 1.0e-12, (r, po.D_min)
    bnd = [ln.split() for ln in lines if ln.startswith("G11ADM ") and "boundary" in ln]
    assert len(bnd) == 4, bnd
    for r in bnd:
        d = float(r[6])
        assert abs(d - 0.27) < 1e-9 or abs(d - 0.23) < 1e-9, r
        assert r[8] == ("1" if d > 0.25 else "0"), r
    # WP-310 review round 1 (declared before the run): the runtime guards behind the grid check fail closed
    guard = [ln.split() for ln in lines if ln.startswith("G11GUARD ")]
    assert sorted((r[1], r[2]) for r in guard) == [("r2", "mc"), ("r2", "mn"), ("r4", "mc"), ("r4", "mn")], guard
    for r in guard:
        assert 0.0 < float(r[6]) < 0.125 and r[10] == "0" and r[12] == "0", r   # D, admissible, solved
    fd = [ln.split() for ln in lines if ln.startswith("G11FD ")]
    assert len(fd) == 20, fd
    for r in fd:
        assert float(r[6]) < -1.0e-3 and float(r[8]) >= 1.0e-3, r
        if "_slope_" in r[1]:
            assert float(r[12]) > 0.05, r   # dv/ds
        if r[1].startswith(("psi_shear_ramp", "psi_shear_above")):
            assert 0.0 < float(r[10]) <= 1.0e-7, r
    val = [ln.split() for ln in lines if ln.startswith("G11VAL ")]
    assert len(val) == 4 and len({tuple(r[4:10]) for r in val}) == 1, val
    for r in val:
        po = hs.HSParams(20000.0, 20000.0, 90000.0, 0.5, 0.0, 35.0, 5.0, K0nc=float(r[1]), contractancy="ld")
        assert float(r[2]) == pytest.approx(po.alpha_cap, rel=1.0e-12), r
        assert float(r[3]) == pytest.approx(po.beta_cap, rel=1.0e-12), r
        for phi_m, v in zip((5.0, 10.0, 20.0, 25.0, 28.0, 30.0), r[4:10]):
            assert abs(float(v) - hs.mobilised_sin_psi(po, math.sin(math.radians(phi_m)))[0]) <= 1.0e-14, (r[1], phi_m)


def test_cpp17_kernel_g17_plastic_strain(tmp_path: Path) -> None:
    """WP-310 (G17): HSState::eps_p, the plastic strain tensor booked in return_map_3d_comp's reconstruction from the
    step's own moduli, and the read-only helpers. The harness exits 31 on a failed gate (the comment block above
    check_g17_plastic_strain); here its G17 lines (stderr) are read back, so a block that stopped printing fails too.
    Bars fixed before the first run (wave-c/G17/declarations_after.md): the principal-measure identity d gamma_p ==
    e1 - e2 - e3 at TXC / TXE (1e-10) and x = 0 (3e-4, the k1 smoothing), mc and mn; an elastic return and the nil
    step leave eps_p bitwise; the m = 0 closed form over a path through regimes 3, 4 and 6 (1e-12), also through the
    -substep driver (with the TXC identity, K > 1 reached); doTangent = false books the same bits; q/q_f = tau_rel = 1
    (1e-12) and psi_m = psi (1e-10 rad) at mc TXC / TXE failure; capState [100, 200, 2] at an isotropic OCR 2 state."""
    _, stderr = _compile_and_run_cpp_check(tmp_path)
    assert "G17 OK" in stderr, stderr[-3000:]
    rows = [ln.split() for ln in stderr.splitlines() if ln.startswith("G17 ")]
    ident = {(r[1], r[2]): (int(r[3]), float(r[4])) for r in rows if r[1].startswith(("identity_", "substep_identity"))}
    assert sorted(ident) == sorted((n, str(lode)) for n in ("identity_txc", "identity_txe", "identity_x0",
                                                             "substep_identity") for lode in (0, 1)), sorted(ident)
    for (name, _), (n, worst) in ident.items():
        assert n >= 10 and worst <= (3.0e-4 if name == "identity_x0" else 1.0e-10), (name, n, worst)
    closed = {r[1]: r for r in rows if r[1] in ("closed", "substep_closed")}
    assert sorted(closed) == ["closed", "substep_closed"], rows
    for r in closed.values():
        assert r[2] == "111" and float(r[3]) <= 1.0e-12, r
    # WP-310 (G05): the same closed form with -tension rankine (the Rankine returns go through the shared
    # reconstruction, so eps_p is booked there too)
    rk = {r[1]: r for r in rows if r[1] in ("rankine_closed", "rankine_substep_closed")}
    assert sorted(rk) == ["rankine_closed", "rankine_substep_closed"], rows
    for r in rk.values():
        assert r[2] == "111" and float(r[3]) <= 1.0e-12, r
    flags = {r[1]: r[2:] for r in rows if r[1] in ("elastic", "skip", "substep_k", "helpers_failure", "capstate")}
    assert flags["skip"] == ["1"] and int(flags["substep_k"][0]) >= 2, flags
    assert int(flags["helpers_failure"][0]) >= 4 and float(flags["helpers_failure"][1]) <= 1.0e-12, flags
    assert [float(v) for v in flags["capstate"]] == pytest.approx([100.0, 200.0, 2.0], abs=1.0e-12), flags
    # WP-310 (G13): the phi = 0 rows (deck SU): the closed form through regimes 1, 2 and 6 (also -substep), the
    # helpers at drained mc TXC / TXE failure (300 axial steps to 15 %, owner amendment A1 2026-12-12; q/q_f =
    # tau_rel = 1 to 1e-12, phi_m = psi_m = 0 exactly), capState [0, 0, 0] (no cap). Bars:
    # wave-c/G13/declarations_after.md.
    p0 = {r[1]: r for r in rows if r[1].startswith("phi0_")}
    assert sorted(p0) == ["phi0_capstate", "phi0_closed", "phi0_helpers", "phi0_substep_closed"], rows
    for k in ("phi0_closed", "phi0_substep_closed"):
        assert p0[k][2] == "111" and float(p0[k][3]) <= 1.0e-12, p0[k]
    h = p0["phi0_helpers"]
    assert int(h[5]) >= 4 and float(h[3]) <= 1.0e-12 and float(h[4]) == 0.0, h
    assert [float(v) for v in p0["phi0_capstate"][2:5]] == [0.0, 0.0, 0.0], p0["phi0_capstate"]


def test_cpp17_kernel_g13_phi0(tmp_path: Path) -> None:
    """WP-310 (G13): phi = 0 (Undrained B / su). The harness exits 38 (finalize acceptance and refusals, the isochoric
    closed form, p / q decoupling, failure off TXC, phi 1e-6 against phi 0) or 37 (FD tangents) on a failed gate (the
    comment block above check_g13_phi0); here its G13 lines (stderr) are read back, so a block that stopped printing
    fails too. Bars fixed before the first run (wave-c/G13/declarations_after.md, with the owner amendments of
    2026-12-12: A2(a) on the four FD rows at or near the meridians)."""
    _, stderr = _compile_and_run_cpp_check(tmp_path)
    assert "G13 OK" in stderr, stderr[-3000:]
    rows = [ln.split() for ln in stderr.splitlines() if ln.startswith("G13 ")]
    acc = [r for r in rows if r[1] == "accept"]
    assert len(acc) == 4 and all(r[3] == "1" and r[4] == "1" for r in acc), acc
    ref = {r[2]: r[3] for r in rows if r[1] == "refuse"}
    assert sorted(ref) == sorted(["c0", "psi2", "alphacap", "betacap", "ocr2", "pop50", "rankine", "contract_psi",
                                  "contract_ld", "phi_nan", "phi_neg"]), ref
    assert all(v == "1" for v in ref.values()), ref
    iso = next(r for r in rows if r[1] == "isochoric")
    assert int(iso[2]) >= 400 and int(iso[3]) >= 300 and int(iso[4]) == 0, iso
    assert float(iso[5]) <= 1.0e-10 and max(float(v) for v in iso[6:9]) <= 1.0e-12, iso
    dec = next(r for r in rows if r[1] == "decouple")
    assert float(dec[2]) <= 1.0e-12 and float(dec[3]) <= 1.0e-12, dec
    fl = next(r for r in rows if r[1] == "failure_lode")
    assert int(fl[2]) == 0 and float(fl[3]) <= 1.0e-12, fl
    sp = next(r for r in rows if r[1] == "small_phi")
    assert sp[2] == "1" and float(sp[3]) <= 1.0e-6 and float(sp[4]) <= 1.0e-6, sp
    fd = [r for r in rows if r[1] == "FD"]
    names = {"shear_txc", "shear_x0", "shear_txe", "shear_mix", "failure_x0", "failure_mix", "elastic_hs",
             "elastic_hss", "tension_q0", "tension_q1", "tension_q2_nofloor"}
    assert len(fd) == 22 and {r[2] for r in fd} == names, fd
    # owner amendment A2(a) 2026-12-12: the four rows at or near the meridians (lode 0 = mc, 1 = mn) are gated exactly
    # by the dual chain at 1e-12 (test_ladruno_hs_dual_cpp.py::test_g13_phi0_rows); here only the h^2 signature of the
    # FD's truncation: err(1e-7) / err(5e-8) >= 3.5 and err(1e-7) <= 1e-3. The other 18 rows keep 1e-7.
    h2_rows = {("shear_txc", "0"), ("shear_txe", "0"), ("shear_txe", "1"), ("tension_q1", "0")}
    assert {(r[2], r[3]) for r in fd if len(r) > 6} == h2_rows, fd
    for r in fd:
        if (r[2], r[3]) in h2_rows:
            assert r[6] == "h2" and float(r[5]) <= 1.0e-3 and float(r[8]) >= 3.5, r
        else:
            assert len(r) == 6 and float(r[5]) <= 1.0e-7, r
    floor = [r for r in rows if r[1] == "FLOOR"]
    assert len(floor) == 2 and all(float(r[3]) <= 1.0e-12 and r[4] == "1" for r in floor), floor


def test_cpp17_kernel_g13_iso_tension_tangent(tmp_path: Path) -> None:
    """WP-310 (G13, owner decision Q1(a) 2026-12-12, "Approve all five"): the phi = 0 tangent at an isotropic
    gamma_p-virgin tension trial is the same whether the trial strain is exactly isotropic (q_tr == 0.0, mode 0) or one
    component is 1 ulp off (q_tr ~ 1e-14: round-off picks the mode) or 1e-17 off (mode 1): the one-sided limit
    (C_e - Ke m m^T) / (1 + A), A = 3 Ge c_hyp0 Theta_sig / c_gam, to 1e-12 (before Q1 the exact trial gave scale 1 and
    the others 1/(1 + A) = 0.5517 on deck SU; the harness exits 37). The G13 ISO lines (stderr, mc and mn) re-assert
    the harness's gates; the exact tangent (G13 ISOC) matches tests/ladruno_hs_reference.py, whose isotropic branch
    mirrors the arm, to 1e-12 of max|C|. Bars: wave-c/G13/declarations_after.md, "Owner decisions 2 2026-12-12".

    Review round 1 of G13 (bars in wave-c/part5/r1fix/declarations.md, before the run): the arm's gamma_p gate. The
    same three trials from a committed gamma_p of 1e-3 (G13 ISONV) stay elastic in q (mode 0) and keep the deviatoric
    scale 1, C = C_e - Ke m m^T to 1e-12, more than 1e-2 off the virgin limit (a kernel without the arm's gamma_p
    test exits 37 there; the rows before review round 1 passed it); the exact row (G13 ISOCNV) matches the oracle at
    the same state to 1e-12."""
    _, stderr = _compile_and_run_cpp_check(tmp_path)
    assert "G13 OK" in stderr, stderr[-3000:]
    rows = [ln.split() for ln in stderr.splitlines() if ln.startswith("G13 ISO ")]
    assert sorted((r[2], r[3]) for r in rows) == sorted((n, lode) for n in ("iso_exact", "iso_ulp", "iso_dev")
                                                        for lode in ("0", "1")), rows
    for r in rows:
        name, reg, mode, q_tr, rel_ex, rel_lim, gap_sig = r[2], int(r[4]), int(r[5]), *(float(v) for v in r[6:10])
        assert reg == 6 and rel_ex <= 1.0e-12 and rel_lim <= 1.0e-12 and gap_sig <= 1.0e-12, r
        if name == "iso_exact":
            assert q_tr == 0.0 and mode == 0, r
        elif name == "iso_dev":
            assert 0.0 < q_tr <= 1.0e-12 and mode == 1, r
    isoc = [ln.split() for ln in stderr.splitlines() if ln.startswith("G13 ISOC ")]
    assert sorted(r[2] for r in isoc) == ["0", "1"], isoc
    a = 1.0 / 256.0
    for r in isoc:
        lode_str = "mc" if r[2] == "0" else "mn"
        sn = float(r[3])
        C_cpp = np.array([float(v) for v in r[4:]]).reshape(6, 6)
        p_py = hs.HSParams(6000.0, 6000.0, 18000.0, 1.0, 30.0, 0.0, 0.0, nu_ur=0.2, p_ref=100.0, Rf=0.9,
                           lode_shape=lode_str)
        st = hs.initialize_state_from_stress(p_py, np.array([sn, sn, sn, 0.0, 0.0, 0.0]), ocr=1.0)
        assert st.gamma_p <= 1.0e-12
        _, C_py, reg = hs.return_map_3d(p_py, st, np.array([-a, -a, -a, 0.0, 0.0, 0.0]))
        assert reg == "tension", reg
        rel = float(np.max(np.abs(C_cpp - C_py)) / np.max(np.abs(C_py)))
        assert rel <= 1.0e-12, (lode_str, rel)
    # review round 1 of G13: the gamma_p gate (G13 ISONV, G13 ISOCNV)
    nv = [ln.split() for ln in stderr.splitlines() if ln.startswith("G13 ISONV ")]
    assert sorted((r[2], r[3]) for r in nv) == sorted((n, lode) for n in ("iso_exact", "iso_ulp", "iso_dev")
                                                      for lode in ("0", "1")), nv
    for r in nv:
        name, reg, mode, q_tr, rel_1, rel_lim, gap_sig = r[2], int(r[4]), int(r[5]), *(float(v) for v in r[6:10])
        assert reg == 6 and mode == 0 and rel_1 <= 1.0e-12 and rel_lim > 1.0e-2 and gap_sig <= 1.0e-12, r
        if name == "iso_exact":
            assert q_tr == 0.0, r
        elif name == "iso_dev":
            assert 0.0 < q_tr <= 1.0e-12, r
    isocnv = [ln.split() for ln in stderr.splitlines() if ln.startswith("G13 ISOCNV ")]
    assert sorted(r[2] for r in isocnv) == ["0", "1"], isocnv
    for r in isocnv:
        lode_str = "mc" if r[2] == "0" else "mn"
        sn, g_p = float(r[3]), float(r[4])
        C_cpp = np.array([float(v) for v in r[5:]]).reshape(6, 6)
        p_py = hs.HSParams(6000.0, 6000.0, 18000.0, 1.0, 30.0, 0.0, 0.0, nu_ur=0.2, p_ref=100.0, Rf=0.9,
                           lode_shape=lode_str)
        st = hs.initialize_state_from_stress(p_py, np.array([sn, sn, sn, 0.0, 0.0, 0.0]), ocr=1.0)
        st.gamma_p = g_p
        assert g_p > 1.0e-12
        _, C_py, reg = hs.return_map_3d(p_py, st, np.array([-a, -a, -a, 0.0, 0.0, 0.0]))
        assert reg == "tension", reg
        rel = float(np.max(np.abs(C_cpp - C_py)) / np.max(np.abs(C_py)))
        assert rel <= 1.0e-12, (lode_str, rel)


def test_cpp17_kernel_g05_rankine_tension(tmp_path: Path) -> None:
    """WP-310 (G05): `-tension rankine`. The harness exits 30 on a failed gate (the comment block above
    check_rankine_tension); here its G05 lines (stderr) are read back, so a block that stopped printing fails too.
    Bars fixed before the runs (wave-c/G05/declarations_after.md and its addendum): a fixed-seed sweep of 7 sets
    (two contractant) x 150 states x 40 increments with zero refusals and every return on or above the plane at the
    kernel's sigma_3 (1e-12 max(1, |s3c|, q)); -substep: no accepted return below the plane and no Rankine-only
    refusal (the declared "zero refused" was missed by 23 / 4,200 min-substep refusals that the mean mode shares,
    reported); every mode reached (TC and TFC by constructed trials); FD tangents <= 1e-7 (detached: the consistent
    tangent, and the floor exactly 1e-3 C_e to 1e-12); the direct sens <= 1e-7; 40 continuity rays within
    5 ||C_e|| ||d eps||; the inactive cases bit for bit the mean mode; doTangent false books the same bits. The exact
    minor eigenvalue stays within ALLOW = 8.5e-5 q (reported, the Lode smoothing, owner question Q3 a)."""
    _, stderr = _compile_and_run_cpp_check(tmp_path)
    assert "G05 OK" in stderr, stderr[-3000:]
    rows = [ln.split() for ln in stderr.splitlines() if ln.startswith("G05 ")]
    sweep = [r for r in rows if r[1] == "sweep"]
    assert len(sweep) == 7 and all(int(r[3]) == 6000 and int(r[4]) == 0 for r in sweep), sweep   # returns, refused
    tot = next(r for r in rows if r[1] == "sweep_total")
    n_ret, n_ref, n_viol, n_skip, n_sub, _n_sub_ref, n_sub_viol, worst_exact, n_rk_only = (float(v) for v in tot[2:11])
    assert n_ret == 42000 and n_ref == 0 and n_viol == 0 and n_skip == 0, tot
    assert n_sub == 4200 and n_sub_viol == 0 and n_rk_only == 0, tot
    assert worst_exact <= 8.5e-5, tot
    modes = [int(v) for v in next(r for r in rows if r[1] == "modes")[2:9]]
    assert all(m >= 1 for m in modes), modes
    direct = next(r for r in rows if r[1] == "direct")
    assert int(direct[2]) >= 1 and int(direct[3]) >= 1 and int(direct[6]) >= 1 and float(direct[7]) <= 1.0e-7, direct
    rays = next(r for r in rows if r[1] == "rays")
    assert int(rays[2]) == 40 and int(rays[3]) == 0 and float(rays[4]) <= 1.0, rays
    ident = next(r for r in rows if r[1] == "identity")
    assert int(ident[2]) > 0 and int(ident[3]) == 0, ident
    fd = next(r for r in rows if r[1] == "fd_worst")
    assert float(fd[2]) <= 1.0e-7 and float(fd[3]) <= 1.0e-12, fd
    assert fd[4][:4] == "1111" and fd[4][5] == "1", fd   # apex, T0, TS, TF, TSC through the full map
    # R1-4 (owner 2026-12-20, declared before the run): Richardson FD at every interior candidate of every mode.
    fdr = {int(r[2]): r for r in rows if r[1] == "fdR"}
    assert sorted(fdr) == list(range(7)), fdr
    assert all(int(fdr[m][4]) >= 1 for m in (0, 1, 2, 3, 5)), fdr   # apex, T0, TS, TF, TSC interior
    assert all(float(fdr[m][6]) <= 1.0e-7 for m in fdr), fdr
    fdrw = next(r for r in rows if r[1] == "fdR_worst")
    assert float(fdrw[2]) <= 1.0e-7 and float(fdrw[3]) <= 1.0e-12 and int(fdrw[4]) >= 5, fdrw
    # WP-310 review round 1 (declared before the run): (7) the -substep projection of a committed stress below the
    # plane (every call projected; the zero increment == the default zero step, on the plane); (8) no T0 return from a
    # trial above the plane whose T0 point passes every other T0 test.
    sp = [r for r in rows if r[1] == "subproj"]
    assert len(sp) == 9 and all(r[3:] == ["zero", "1", "1", "0", "1", "1"] for r in sp), sp   # below projected
    # refused same plane
    tot = next(r for r in rows if r[1] == "subproj_total")
    assert int(tot[2]) == 45 and int(tot[3]) == 0, tot
    t0g = [r for r in rows if r[1] == "t0guard"]
    assert len(t0g) == 6 and all(float(r[4]) < 0.0 and r[5] == "1" and r[6] != "1" for r in t0g), t0g
