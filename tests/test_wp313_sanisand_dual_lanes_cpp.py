"""WP-313 (dual-number program #1174): the SSE2 lanes and the fused accumulate are bit-identical.

WP-313 makes the SANISAND dual replay cheaper without changing a bit of it:

  * LadrunoDual.h: the derivative-lane loops go through detail::Lanes, with SSE2
    intrinsics for Dual<6, double>; addMul(r, a, b) is r += a*b without the Dual
    temporary;
  * LadrunoSANISANDKernel.h: mv / mtv / ddContr / ddCov / ddMixed / singleDot
    accumulate with addMul, and the small V6 helpers are forced inline.

Each is the same IEEE operations in the same order as the code it replaces (no FMA,
no reassociation). This test compiles tests/ladruno_sanisand_kernel_check.cpp twice,

  * as shipped, and
  * as the REFERENCE: -DLADRUNO_DUAL_NO_SIMD -DLADRUNO_DUAL_NO_FUSED
    -DLADRUNO_SANISAND_NO_FORCEINLINE (generic loops, r += a*b, plain inline),

and asserts that every case's DSUM (an FNV-1a hash over the bits of every Dual<6>
tangent of the case) is equal. BREAK THE GATE: a copy of LadrunoDual.h whose SSE2
fused accumulate is reassociated ((r + a*bv) + av*b) must change at least one DSUM.

The shipped build's own BITS/DUALVAL/FD checks stay in test_ladruno_sanisand_kernel_cpp.py.
Skipped if no C++ compiler is available.
"""
import os
import shutil
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor

import pytest

from _cxx import cxx_runtime_flags  # WP-199: static GCC runtime on Windows
from test_ladruno_sanisand_kernel_cpp import extract, _VANILLA, _SRC, _HERE

pytestmark = [pytest.mark.zone_a, pytest.mark.t1]

_DUAL = os.path.join(_SRC, "material", "nD", "LadrunoDual.h")
REFERENCE = ["-DLADRUNO_DUAL_NO_SIMD", "-DLADRUNO_DUAL_NO_FUSED", "-DLADRUNO_SANISAND_NO_FORCEINLINE"]

# the SSE2 addprod, reassociated: (r + a*bv) + av*b instead of r + (a*bv + av*b)
MUTANT = (
    "St(r, i, _mm_add_pd(L(r, i), _mm_add_pd(_mm_mul_pd(L(a, i), B), _mm_mul_pd(A, L(b, i)))));",
    "St(r, i, _mm_add_pd(_mm_add_pd(L(r, i), _mm_mul_pd(L(a, i), B)), _mm_mul_pd(A, L(b, i))));",
)


def _build_and_run(gpp, td, tag, flags, hdr_dir=None):
    inc = [os.path.join(_SRC, d) for d in (".", "matrix", "handler", "tagged", "utility",
                                           "actor/actor", "actor/channel", "actor/objectBroker",
                                           "material/nD")]
    if hdr_dir:
        inc.insert(0, hdr_dir)            # angle-bracket includes: the copy wins
    srcs = [os.path.join(_SRC, f) for f in ("matrix/Vector.cpp", "matrix/Matrix.cpp", "matrix/ID.cpp",
                                            "handler/StandardStream.cpp", "handler/OPS_Stream.cpp",
                                            "actor/actor/MovableObject.cpp")]
    exe = os.path.join(td, f"lsk_{tag}.exe")
    cmd = [gpp, "-O2", "-std=c++17", "-ffp-contract=off", "-DOPS_PROFILE_DISABLE", "-w", *flags,
           "-I", td, *[a for d in inc for a in ("-I", d)],
           os.path.join(_HERE, "ladruno_sanisand_kernel_check.cpp"), *srcs,
           "-o", exe, *cxx_runtime_flags()]
    cc = subprocess.run(cmd, stdin=subprocess.DEVNULL, capture_output=True, text=True)
    assert cc.returncode == 0, f"g++ ({tag}) failed:\n{cc.stderr[-6000:]}"
    rr = subprocess.run([exe], stdin=subprocess.DEVNULL, capture_output=True, text=True)
    assert rr.returncode == 0, f"run ({tag}) failed:\n{rr.stderr[-3000:]}"
    dsum = {}
    for line in rr.stdout.splitlines():
        p = line.split()
        if len(p) == 3 and p[0] == "DSUM":
            dsum[p[1]] = p[2]
    return dsum


@pytest.fixture(scope="module")
def dsums():
    gpp = shutil.which("g++") or shutil.which("c++") or shutil.which("clang++")
    if gpp is None:
        pytest.skip("no C++ compiler available")
    with open(_VANILLA, encoding="utf-8", errors="replace") as fh:
        defines, bodies = extract(fh.read())
    with open(_DUAL, encoding="utf-8", newline="") as fh:
        dual = fh.read()
    assert dual.count(MUTANT[0]) == 1, "WP-313 mutant: its anchor in LadrunoDual.h is gone"
    with tempfile.TemporaryDirectory() as td:
        with open(os.path.join(td, "md_ref_defines.inc"), "w", encoding="utf-8") as fh:
            fh.write(defines)
        with open(os.path.join(td, "md_ref_extracted.inc"), "w", encoding="utf-8") as fh:
            fh.write(bodies)
        mdir = os.path.join(td, "mutant")
        os.makedirs(mdir)
        with open(os.path.join(mdir, "LadrunoDual.h"), "w", encoding="utf-8", newline="") as fh:
            fh.write(dual.replace(*MUTANT))
        with ThreadPoolExecutor(max_workers=3) as ex:
            f_ship = ex.submit(_build_and_run, gpp, td, "ship", [])
            f_ref = ex.submit(_build_and_run, gpp, td, "ref", REFERENCE)
            f_mut = ex.submit(_build_and_run, gpp, td, "mut", [], mdir)
            return f_ship.result(), f_ref.result(), f_mut.result()


def test_every_case_reports_a_tangent_hash(dsums):
    ship, ref, mut = dsums
    assert len(ship) >= 9, f"expected the nine kernel-check cases, got {sorted(ship)}"
    assert sorted(ship) == sorted(ref) == sorted(mut)


def test_shipped_tangent_bits_equal_the_reference(dsums):
    ship, ref, _ = dsums
    diff = {c: (ship[c], ref[c]) for c in ship if ship[c] != ref[c]}
    assert not diff, f"SSE2 lanes / addMul / forced inline changed tangent bits: {diff}"


def test_break_the_gate_reassociated_lanes_change_the_bits(dsums):
    ship, _, mut = dsums
    assert any(ship[c] != mut[c] for c in ship), \
        "the reassociated SSE2 accumulate left every DSUM unchanged: the check cannot see lane changes"
