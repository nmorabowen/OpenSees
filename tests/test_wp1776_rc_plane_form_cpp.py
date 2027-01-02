"""WP-1776: the plane form of LadrunoRCConcrete (LadrunoRCPlaneStressKernel.h) against the 3D law (LadrunoRCKernel.h), g++ only.

tests/ladruno_rc_plane_stress_check.cpp draws random curves, options and strain paths and compares stress, history, damages
and tangents with the 3D law at the strain across that makes the stress across zero. It also checks curves that end at zero
stress, the same law in MPa, kPa and Pa, the tangent against differences, and refusal, revert, commit and copy of a state.

BREAK THE GATE: every mutant below is one exact text replacement in one of the two headers, and the program must fail on it.
"""
import concurrent.futures
import os
import re
import shutil
import subprocess

import pytest

from _cxx import cxx_runtime_flags  # WP-199: static GCC runtime on Windows

pytestmark = [pytest.mark.zone_a]

_HERE = os.path.dirname(os.path.abspath(__file__))
_ND = os.path.join(os.path.dirname(_HERE), "SRC", "material", "nD")
_CHECK = os.path.join(_HERE, "ladruno_rc_plane_stress_check.cpp")
PLANE, SOLID = "LadrunoRCPlaneStressKernel.h", "LadrunoRCKernel.h"
CHECKS = 46

# name -> (header, text in it, its replacement)
MUTANTS = {
    "plane_strain": (PLANE, "c11[k] = P.E / (1.0 - nu * nu)", "c11[k] = P.E * (1.0 - nu) / ((1.0 + nu) * (1.0 - 2.0 * nu))"),
    "overshoot_kept": (PLANE, "h.bst = fmin(h.plt, h.xt - measT(D, c, r))", "h.bst = h.plt"),
    "older_threshold_not_rolled": (PLANE, "h.xtOld = p.n.xt", "h.xtOld = p.n.xtOld"),
    "beta_live_under_implex": (PLANE, "if (expl && P.betaOn)", "if (false && P.betaOn)"),
    "closing_line_from_live_strain": (PLANE, "else tsEmax = et;", "tsEmax = et;"),
    "onset_at_the_end_of_the_step": (PLANE, "if (!expl) onset(", "if (false) onset("),
    "onset_without_the_strain": (PLANE, "if (eOpens && val(2, a) < 0.0)", "if (false)"),
    "floor_in_one_direction": (PLANE, "if (add2 > 0.0) { two", "if (false) { two"),
    "second_crack_ignored": (PLANE, "if (cracked2 && en2 > open)", "if (false)"),
    "second_crack_without_limit": (PLANE, "if (v2 > 0.0)", "if (false)"),
    "shear_modulus_of_whole_concrete": (PLANE, "const T s0 = n.seff[0] + c11 * d0 + c12 * d1, s1 = n.seff[1] + c12 * d0 + c11 * d1, s2 = n.seff[2] + g * d2;",
                                        "const T s0 = n.seff[0] + c11 * d0 + c12 * d1, s1 = n.seff[1] + c12 * d0 + c11 * d1, s2 = n.seff[2] + D.g[0] * d2;"),
    "dual_crack_point_fixed": (PLANE, "ladruno_dual::zero_value(r); aT -= r;", "(void)r;"),
    "dual_split_does_not_turn": (PLANE, "{ B.m[0] = h / B.r; B.m[1] = s2 / B.r; }", "{ B.m[0] = T(value(h) / value(B.r)); B.m[1] = T(value(s2) / value(B.r)); }"),
    "exact_rotation_is_the_mean": (PLANE, "w3 = (B.wt * B.S1 - bw * B.S2) / (B.S1 - B.S2);", "w3 = mean;"),
    "outside_strain_ignored": (PLANE, "const T& xt = drive ? drive[0] : B.loc[0];", "const T& xt = B.loc[0];"),
    # the far end of a curve that ends at zero taken for a virgin point
    "end_of_the_curve_is_whole": (PLANE, "if (!(p.q > rc::YTOL) && !(den > rc::YTOL) && pl == 0.0) {", "if (!(p.q > rc::YTOL)) {"),
    "infinite_curve_accepted": (PLANE, "!(fabs(P.ht.q[i]) < 1.0e300)", "false"),
    "no_range": (PLANE, "if (!(fabs(x[i]) <= EMAX)) return false;", "if (false) return false;"),
    "nan_is_in_range": (PLANE, "if (!(fabs(x[i]) <= EMAX)) return false;", "if (fabs(x[i]) > EMAX) return false;"),
    "commit_after_a_refusal": (PLANE, "if (!(p.ok > 0.5) || ", "if ("),
    "revert_keeps_the_refusal": (PLANE, "{ p.t = p.n; p.ok = 1.0; }", "{ p.t = p.n; }"),
    "commit_keeps_its_stress": (PLANE, "    p.n = p.t;\n    for (int i = 0; i < 3; ++i) s[i] = p.n.sig[i];\n", "    p.n = p.t;\n"),
    "trial_stress_not_kept": (PLANE, "o.sig[i] = value(s[i]);", ""),
    "crack_shear_not_shown": (PLANE, "o.betaSr = betaSr;", ""),
    "spatial_accepted": (PLANE, "if (P.addonPlane == 1)", "if (false)"),
    # #1775: a limit of 1e-9 in whatever unit
    "limit_in_any_unit": (SOLID, "return STRESS_TOL * fmax(1.0, 0.1 * P.ftPeak);", "return STRESS_TOL;"),
    # what the option changes in the 3D kernel
    "half_shear_in_the_3d_tangent": (SOLID, ": C0[3][3] * WB[a][c];", ": 0.5 * C0[3][3] * WB[a][c];"),
    "search_starts_off_the_root": (SOLID, "lam * (eps6[0] - in.strain[0] + eps6[1] - in.strain[1])", "-3.0 * lam * (eps6[0] - in.strain[0] + eps6[1] - in.strain[1])"),
    "search_starts_at_the_last_trial": (SOLID, "if (P.nativePS) {   // Ladruno WP-1776: start where", "if (false) {   // Ladruno WP-1776: start where"),
}


def _read(header):
    with open(os.path.join(_ND, header), encoding="utf-8", newline="") as fh:
        return fh.read().replace("\r\n", "\n")


# What the plane form (or the class around it) was written for. It computes the law itself, so an option or a history variable that is
# added to the 3D law alone would be accepted and ignored.
KNOWN = {
    "Params": """E nu Kc fcft_ratio betaFloor cdf eta betaOn lublinerTCReduced tangentMode interlockOn interlockCyclic xcrackOn degKappa
        degSlipRef degMin shearRetMode shearRetFactor aggSize crackStrain crackSpacing lch betaSrMin sqrtFc implex implexAlpha
        implexClockStep implexControl nativePS implexErrTol implexTimeRedLim tensStiffMode tensStiffC tensStiffAlpha ftPeak autoReg lchRef
        ht hc betaC crackedNu addonPlane crackGate tieRhoY tieRhoZ tieFy tieEs tieB crackCheck ccSmx ccSmt lateralNoRoot crackShearLaw""",
    "RCHist": """stress_eff strain xt xc dt_bar dc_bar beta eps1 cracked crackC crackS wmax betaSr tauCr gammaCr cracked2 slipCum xt_old xc_old
        eps1_old nuCracked tsScale tsEmax eOpen1 eOpen2 eCap1 eCap2""",
}


@pytest.mark.parametrize("struct", sorted(KNOWN))
def test_the_plane_form_knows_every_field_of_the_law(struct):
    body = re.search(r"^struct " + struct + r" \{\n(.*?)^\};", _read(SOLID), re.S | re.M).group(1)
    names = []
    for stmt in re.sub(r"//[^\n]*", "", body).split(";"):
        m = re.match(r"\s*(?:double|bool|int|Backbone)\s+(.*)", stmt, re.S)
        assert m or not stmt.strip(), f"cannot read this line of {struct}: {stmt.strip()}"
        names += [re.match(r"\s*(\w+)", part).group(1) for part in m.group(1).split(",")] if m else []
    new, gone = set(names) - set(KNOWN[struct].split()), set(KNOWN[struct].split()) - set(names)
    assert not new and not gone, (f"{struct} of {SOLID} has changed: new {sorted(new)}, gone {sorted(gone)}. Teach the plane form ({PLANE}) the new one, "
                                  "or refuse it in Data::set; draw it in ladruno_rc_plane_stress_check.cpp; then name it here")


def _mutate(name):
    header, old, new = MUTANTS[name]
    src = _read(header)
    assert src.count(old) == 1, f"mutant {name}: its anchor is in {header} {src.count(old)} times"
    return header, src.replace(old, new)


@pytest.mark.parametrize("name", sorted(MUTANTS))
def test_mutant_anchors_are_in_the_source(name):
    _mutate(name)


@pytest.fixture(scope="module")
def results(tmp_path_factory):
    """name -> (return code, output) of the real headers and of every mutant, built in parallel."""
    gpp = shutil.which("g++") or shutil.which("c++") or shutil.which("clang++")
    if gpp is None:
        pytest.skip("no C++ compiler available")
    td = str(tmp_path_factory.mktemp("wp1776_plane"))

    def run(name):
        d = os.path.join(td, name)
        os.mkdir(d)
        for header in (PLANE, SOLID, "LadrunoDual.h"):    # copies: an include in quotes looks beside the file first
            with open(os.path.join(d, header), "w", encoding="utf-8") as fh:
                fh.write(_read(header))
        if name != "real":
            header, text = _mutate(name)
            with open(os.path.join(d, header), "w", encoding="utf-8") as fh:
                fh.write(text)
        exe = os.path.join(d, "check.exe")
        cc = subprocess.run([gpp, "-O1", "-std=c++17", "-ffp-contract=off", "-w", "-I", d, _CHECK, "-o", exe, *cxx_runtime_flags()],
                            stdin=subprocess.DEVNULL, capture_output=True, text=True)
        assert cc.returncode == 0, f"g++ failed on {name}:\n{cc.stderr[-4000:]}"
        rr = subprocess.run([exe], stdin=subprocess.DEVNULL, capture_output=True, text=True, timeout=300)
        return rr.returncode, rr.stdout + rr.stderr

    names = ["real", *MUTANTS]
    with concurrent.futures.ThreadPoolExecutor(min(4, os.cpu_count() or 2)) as ex:
        return dict(zip(names, ex.map(run, names)))


def test_plane_form_matches_the_3d_law(results):
    rc, out = results["real"]
    bad = [ln for ln in out.splitlines() if ln.startswith("FAIL")]
    assert rc == 0 and not bad, "\n".join(bad) or out[-3000:]
    assert "plane form of LadrunoRCConcrete: PASS" in out, out[-3000:]
    assert sum(ln.startswith("ok ") for ln in out.splitlines()) == CHECKS, out


@pytest.mark.parametrize("name", sorted(MUTANTS))
def test_break_the_gate(results, name):
    rc, out = results[name]
    assert rc != 0 and "FAIL" in out, f"mutant {name} SURVIVED:\n{out[-2000:]}"
