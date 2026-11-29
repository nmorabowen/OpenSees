"""WP-272 (D-SAN, dual-number program #1174): the extracted LadrunoSANISAND kernel.

Compiles tests/ladruno_sanisand_kernel_check.cpp against

  * the kernel SRC/material/nD/LadrunoSANISANDKernel.h and the host glue
    LadrunoSANISANDKernelGlue.h (what LadrunoSANISAND::integrate() now calls on
    IntScheme 1), and
  * a VERBATIM copy of the vanilla code it replaces: the function bodies are
    EXTRACTED here, at test time, from SRC/material/nD/UWmaterials/
    ManzariDafalias.cpp (see EXTRACT) and linked with the REAL OpenSees
    Vector.cpp / Matrix.cpp, so the reference is the production source itself.

and asserts, over nine material/path cases (vanilla and fork constants;
drained triaxial with unload/reload; undrained cyclic simple shear driven to
liquefaction-like low p, with holds; random 3D increments; -honorTolR,
-pRe, the current-void-ratio G seam, the -maxSubsteps cap, stress correction
off), three Newton-like trial calls per step from the committed state:

  * BITS: the kernel (T = double) leaves EVERY field integrate() writes --
    stress, elastic strain, alpha, alpha_in, fabric, dGamma, void ratio, G, K,
    Ce, Cep, Cep_Consistent, mUseElasticTan, the 29-column substep census, the
    substep counter/cap flag, the path id and elastic ratio, and the per-substep
    trace -- bit for bit equal to vanilla's integrate();
  * DUALVAL: the Dual<6> instantiation's VALUE path is bit-identical too (the
    production -dualTangent path runs only the dual pass);
  * FD: the Dual<6> derivative equals a second-order one-sided, direction-safe
    finite difference of the executed map (per column, the sign whose run keeps
    alpha_in, the path and the whole substep accept/reject record unchanged --
    quirk LEGACY-a-central-difference-fd-tangent-of), to TOL_FD where the map
    is smooth; it reports, per state class, how far today's TanType-2 tangent
    (the substep-chained mCep_Consistent) is from it;
  * break-the-gate: the symmetrized dual tangent and the TanType-2 tangent must
    FAIL the same FD gate on plastic states.

Skipped if no C++ compiler is available.
"""
import os
import re
import shutil
import subprocess
import tempfile
from collections import defaultdict

import pytest

from _cxx import cxx_runtime_flags  # WP-199: static GCC runtime on Windows

pytestmark = [pytest.mark.zone_a, pytest.mark.t1]

_HERE = os.path.dirname(os.path.abspath(__file__))
_REPO = os.path.normpath(os.path.join(_HERE, ".."))
_SRC = os.path.join(_REPO, "SRC")
_VANILLA = os.path.join(_SRC, "material", "nD", "UWmaterials", "ManzariDafalias.cpp")

# every ManzariDafalias:: method the IntScheme-1 path executes (all overloads)
EXTRACT = (
    "ladrunoResetMEStats", "ladrunoTraceSubstep", "ladrunoMELowP", "commitState", "integrate",
    "elastic_integrator", "explicit_integrator", "ModifiedEuler", "Stress_Correction",
    "IntersectionFactor", "IntersectionFactor_Unloading", "Macauley", "MacauleyIndex", "g",
    "GetF", "GetPSI", "GetLodeAngle", "GetElasticModuli", "GetStiffness", "GetCompliance",
    "GetStateDependent", "GetElastoPlasticTangent", "GetNormalToYield", "GetTrace", "GetDevPart",
    "SingleDot", "DoubleDot2_2_Contr", "DoubleDot2_2_Cov", "DoubleDot2_2_Mixed", "GetNorm_Contr",
    "GetNorm_Cov", "Dyadic2_2", "DoubleDot4_2", "DoubleDot2_4", "ToContraviant", "ToCovariant",
)
CASES = {"van_triax", "van_cyclic", "fork_triax", "fork_cyclic", "fork_cyc_tolR", "fork_curvoid",
         "fork_lowp", "fork_cap", "fork_nocorr", "van_liq", "fork_liq", "fork_tension", "van_tension",
         "fork_forced"}
# The oracle: per column, second-order one-sided differences at h = 4e-9, 2e-9, 1e-9 (strain),
# Richardson-combined pairwise; R(2e-9, 1e-9) is the FD tangent, |R(4e-9, 2e-9) - R(2e-9, 1e-9)|
# its noise. "Smooth" = all six columns latched and noise <= FD_NOISE_MAX.
TOL_FD = 5e-6          # ||D_dual - D_fd|| / ||D_fd|| on smooth states (measured max 1.3e-6, low p)
FD_NOISE_MAX = 1e-6
MUTANT_FLOOR = 1e-3    # a mutant that the gate must flag is at least this far off


def extract(src):
    """(defines, bodies): the INT_* macros + the Windows fmax/fmin block, and the
    EXTRACT method definitions with ManzariDafalias:: renamed to MDRef::."""
    lines = src.splitlines()
    defines = [ln for ln in lines if re.match(r"#define INT_\w+\s", ln)]
    for i, ln in enumerate(lines):     # the Windows block: #if defined(_WIN32) ... #endif
        if ln.startswith("#if defined(_WIN32) || defined(_WIN64)"):
            j = i
            while not lines[j].startswith("#endif"):
                j += 1
            defines += lines[i:j + 1]
            break
    bodies, found = [], defaultdict(int)
    pat = re.compile(r"^(?:[\w\s\*&]*\s)?ManzariDafalias::(\w+)\s*\(")
    i = 0
    while i < len(lines):
        m = pat.match(lines[i])
        if m and m.group(1) in EXTRACT and not lines[i].rstrip().endswith(";"):
            start = i
            if lines[i].startswith("ManzariDafalias::"):     # return type on the line before
                start = i - 1
            j = i
            while lines[j].rstrip() != "}":
                j += 1
            text = "\n".join(lines[start:j + 1])
            bodies.append(text.replace("ManzariDafalias::", "MDRef::"))
            found[m.group(1)] += 1
            i = j + 1
            continue
        i += 1
    missing = [n for n in EXTRACT if found[n] == 0]
    assert not missing, f"could not extract {missing} from ManzariDafalias.cpp"
    assert found["GetElasticModuli"] == 3 and found["ToCovariant"] == 2 and found["ToContraviant"] == 2
    return "\n".join(defines) + "\n", "\n\n".join(bodies) + "\n"


@pytest.fixture(scope="module")
def run():
    gpp = shutil.which("g++") or shutil.which("c++") or shutil.which("clang++")
    if gpp is None:
        pytest.skip("no C++ compiler available")
    with open(_VANILLA, encoding="utf-8", errors="replace") as fh:
        defines, bodies = extract(fh.read())
    inc = [os.path.join(_SRC, d) for d in (".", "matrix", "handler", "tagged", "utility",
                                           "actor/actor", "actor/channel", "actor/objectBroker",
                                           "material/nD")]
    srcs = [os.path.join(_SRC, f) for f in ("matrix/Vector.cpp", "matrix/Matrix.cpp", "matrix/ID.cpp",
                                            "handler/StandardStream.cpp", "handler/OPS_Stream.cpp",
                                            "actor/actor/MovableObject.cpp")]
    with tempfile.TemporaryDirectory() as td:
        with open(os.path.join(td, "md_ref_defines.inc"), "w", encoding="utf-8") as fh:
            fh.write(defines)
        with open(os.path.join(td, "md_ref_extracted.inc"), "w", encoding="utf-8") as fh:
            fh.write(bodies)
        exe = os.path.join(td, "lsk.exe")
        cmd = [gpp, "-O2", "-std=c++17", "-ffp-contract=off", "-DOPS_PROFILE_DISABLE", "-w",
               "-I", td, *[a for d in inc for a in ("-I", d)],
               os.path.join(_HERE, "ladruno_sanisand_kernel_check.cpp"), *srcs,
               "-o", exe, *cxx_runtime_flags()]
        cc = subprocess.run(cmd, stdin=subprocess.DEVNULL, capture_output=True, text=True)
        assert cc.returncode == 0, f"g++ failed:\n{cc.stderr[-6000:]}"
        rr = subprocess.run([exe], stdin=subprocess.DEVNULL, capture_output=True, text=True)
        assert rr.returncode == 0, f"run failed:\n{rr.stderr[-3000:]}"
    bits, fd, mism = {}, [], []
    for line in rr.stdout.splitlines():
        p = line.split()
        if not p:
            continue
        if p[0] == "BITS":
            v = [int(x) for x in p[2:]]
            bits[p[1]] = dict(calls=v[0], bad=v[1], dualbad=v[2], paths=v[3:9], cap=v[9],
                              forced=v[10], lowp=v[11], substeps=v[12])
        elif p[0] == "FD":
            fd.append(dict(case=p[1], id=int(p[2]), cls=p[3], dual=float(p[4]), tan2=float(p[5]),
                           frozen=float(p[6]), sym=float(p[7]), ift=float(p[8]), noise=float(p[9]),
                           ncols=int(p[10])))
        elif p[0] == "MISMATCH":
            mism.append(line)
    return bits, fd, mism


def test_kernel_is_bit_identical_to_vanilla_integrate(run):
    bits, _, mism = run
    assert set(bits) == CASES
    assert sum(b["calls"] for b in bits.values()) > 4000
    bad = {c: b["bad"] for c, b in bits.items() if b["bad"]}
    assert not bad, f"kernel differs from vanilla integrate(): {bad}\n" + "\n".join(mism[:10])


def test_dual_value_path_is_bit_identical(run):
    bits, _, mism = run
    bad = {c: b["dualbad"] for c, b in bits.items() if b["dualbad"]}
    assert not bad, f"Dual<6> value path differs from vanilla: {bad}\n" + "\n".join(mism[:10])


def test_paths_are_exercised(run):
    """Every explicit_integrator branch the cases claim to reach, and the census
    events (cap, forced acceptance at dT_min, low p)."""
    bits, _, _ = run
    tot = [sum(b["paths"][k] for b in bits.values()) for k in range(6)]
    assert tot[0] > 100 and tot[2] > 20 and tot[3] > 500, tot   # elastic, transition, plastic
    assert tot[4] > 0, f"no unload-then-plastic (path 4) update: {tot}"
    assert bits["fork_cap"]["cap"] > 0, "the -maxSubsteps cap never fired"
    assert bits["fork_forced"]["forced"] > 0, "no forced acceptance at dT_min (WP-127 finding C)"
    assert sum(b["lowp"] for b in bits.values()) > 0, "no low-p branch was reached"
    assert bits["fork_tension"]["lowp"] > 0, "the tension path reached no low-p branch"


def _smooth(rows):
    return [r for r in rows if r["ncols"] == 6 and r["noise"] <= FD_NOISE_MAX]


def test_dual_tangent_matches_fd_of_the_executed_map(run):
    _, fd, _ = run
    smooth = _smooth(fd)
    assert len(smooth) > 150, f"only {len(smooth)} smooth FD states"
    classes = {r["cls"] for r in smooth}
    assert {"elastic", "plastic", "transition", "lowp"} <= classes, classes
    worst = sorted(smooth, key=lambda r: -r["dual"])[:5]
    assert worst[0]["dual"] <= TOL_FD, f"dual vs FD: {worst}"
    # where the FD itself is not converged, the dual must still sit inside its noise band
    full = [r for r in fd if r["ncols"] == 6]
    off = [r for r in full if r["dual"] > 3.0 * r["noise"] + 1e-7]
    assert not off, f"dual outside the FD noise band: {off[:5]}"


def test_break_the_gate_symmetrized_and_tantype2_fail(run):
    """Break-the-gate: on plastic states the same FD gate must FLAG a symmetrized
    dual tangent (non-associative flow) and today's TanType-2 chain."""
    _, fd, _ = run
    plastic = [r for r in _smooth(fd) if r["cls"] not in ("elastic",)]
    assert len(plastic) > 100
    assert max(r["sym"] for r in plastic) >= MUTANT_FLOOR
    assert sum(r["sym"] > TOL_FD for r in plastic) >= 0.9 * len(plastic)
    assert sum(r["tan2"] > TOL_FD for r in plastic) >= 0.9 * len(plastic)


def test_report_per_state_class(run, capsys):
    """Not a gate: prints the per-class medians the PR reports."""
    _, fd, _ = run
    by = defaultdict(list)
    for r in _smooth(fd):
        by[r["cls"]].append(r)
    with capsys.disabled():
        print("\nclass        n   dual-vs-FD(max)  TanType2-vs-FD(median, max)  frozen-dT(median)  IFT-root(max)")
        for cls, rows in sorted(by.items()):
            def med(k):
                v = sorted(x[k] for x in rows)
                return v[len(v) // 2]
            print(f"{cls:12s} {len(rows):4d}  {max(x['dual'] for x in rows):.2e}        "
                  f"{med('tan2'):.2e}  {max(x['tan2'] for x in rows):.2e}      "
                  f"{med('frozen'):.2e}      {max(x['ift'] for x in rows):.2e}")
