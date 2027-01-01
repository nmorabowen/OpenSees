"""WP-260s: the plane-stress kernel of ASDConcrete3D -implex against the production law.

Compiles tests/ladruno_asd_ps_kernel_check.cpp with the REAL ASDConcrete3DMaterial.cpp, PlaneStressMaterial.cpp,
Vector.cpp and Matrix.cpp, so the reference is the code that `getCopy("PlaneStress")` runs today. The program compares
trial stress, tangent, committed stress, damages and crack-plane strains over random, cyclic and uniaxial histories,
with the options of the law drawn at random, and exits non-zero outside 1e-6 ft or 1e-6 E.

BREAK THE GATE: each mutant is one exact text replacement in the kernel header, and the program must fail on it.
"""
import concurrent.futures
import os
import shutil
import subprocess

import pytest

from _cxx import cxx_runtime_flags  # WP-199: static GCC runtime on Windows

pytestmark = [pytest.mark.zone_a]

_HERE = os.path.dirname(os.path.abspath(__file__))
_SRC = os.path.join(os.path.dirname(_HERE), "SRC")
_CHECK = os.path.join(_HERE, "ladruno_asd_ps_kernel_check.cpp")
_KERNEL = os.path.join(_SRC, "material", "nD", "LadrunoASDConcretePSKernel.h")
_FILES = ["material/nD/ASDConcrete3DMaterial.cpp", "material/nD/PlaneStressMaterial.cpp", "material/nD/NDMaterial.cpp",
          "material/nD/BeamFiberMaterial.cpp", "material/nD/BeamFiberMaterial2d.cpp",
          "material/nD/BeamFiberMaterial2dPS.cpp", "material/nD/PlateFiberMaterial.cpp", "material/Material.cpp",
          "matrix/Vector.cpp", "matrix/Matrix.cpp", "matrix/ID.cpp", "tagged/TaggedObject.cpp",
          "tagged/storage/MapOfTaggedObjects.cpp", "tagged/storage/MapOfTaggedObjectsIter.cpp",
          "actor/actor/MovableObject.cpp", "actor/channel/Channel.cpp", "element/Information.cpp",
          "recorder/response/Response.cpp", "recorder/response/MaterialResponse.cpp",
          "domain/component/Parameter.cpp", "handler/OPS_Stream.cpp", "handler/DummyStream.cpp",
          "handler/StandardStream.cpp", "actor/objectBroker/FEM_ObjectBroker.cpp"]
# The material is built once per kernel: its object holds the kernel's inline functions, so one object for all the mutants
# would let the linker put the real kernel into them.
_MATERIAL = os.path.join(_SRC, "material", "nD", "LadrunoASDConcretePS.cpp")
GATED = 9 + 21 + 8   # families of histories, checks of the material, starts of the out-of-plane strains (WP-1677)

# name -> (text in the kernel, its replacement)
MUTANTS = {
    # the mixed term of the split goes half to tension, half to compression
    "shear_all_compressive": ("const double d0 = 1.0 - D.c - 0.5 * dif;", "const double d0 = 1.0 - D.c;"),
    # the extrapolation reads the plane's own value one commit earlier
    "no_extrapolation": ("P.ht.at(st.xt + factor * (st.xt - st.xtOld))", "P.ht.at(st.xt)"),
    "old_value_after_update": ("  st.xt = planesT[o.nextT];\n", "  st.xt = planesT[o.nextT];\n  st.xtOld = st.xt;\n"),
    "no_smoothing": ("    if (v > planes[i + 1])", "    if (false && v > planes[i + 1])"),
    "no_viscosity": ("if (dtime > 0.0 && P.eta > 0.0)", "if (false)"),
    "no_cross_damage": ("if (R != 0.0) {", "if (false) {"),
    "retention_off": ("if (P.sr0 > 0.0 && D.t > 0.0 && st.keep != 0.0) {\n    // W", "if (false) {\n    // W"),
    # the sign of a stress that is only round-off
    "zero_has_a_sign": ("std::fabs(da) < P.tiny ? 0.0 : da", "da"),
    # and without one in the equivalent strains too
    "zero_in_the_strains": ("double si[3] = { da, db, 0.0 }", "double si[3] = { za, zb, 0.0 }"),
    # the equivalent strain on the plane that the next step follows
    "zero_moves_the_plane": ("  Law::Value pt = P.ht.at(planesT[o.locT]);", "  o.locT = o.nextT;\n  o.locC = o.nextC;\n  Law::Value pt = P.ht.at(planesT[o.locT]);"),
    # the damage of the step against that of another plane
    "error_of_another_plane": ("    o.dtNext = N.t;\n    o.dcNext = N.c;\n", ""),
    # a tension along a crushed direction, and no stress at all
    "crushing_across_ignored": ("      o.nextC = P.nc.closest(free[0], free[1]);", "      o.nextC = 0;"),
    "an_axis_without_stress": ("    o.nextT = o.nextC = 0;", "    o.nextT = P.nt.closest(1.0, 0.0);"),
    # retained shear on and off for ever at a constant load
    "zero_retains_shear": ("  st.keep = o.keep ? 1.0 : 0.0;", "  st.keep = 1.0;"),
    "nominal_for_effective": ("o.seff[i] = (1.0 - D.tp) * ST[i]", "o.seff[i] = (1.0 - D.t) * ST[i]"),
}


def _mutate(name):
    with open(_KERNEL, encoding="utf-8", newline="") as fh:
        src = fh.read().replace("\r\n", "\n")
    old, new = MUTANTS[name]
    assert src.count(old) == 1, f"mutant {name}: its anchor is in the kernel {src.count(old)} times"
    return src.replace(old, new)


@pytest.mark.parametrize("name", sorted(MUTANTS))
def test_mutant_anchors_are_in_the_source(name):
    _mutate(name)


class _Build:
    def __init__(self, td):
        self.gpp = shutil.which("g++") or shutil.which("c++") or shutil.which("clang++")
        if self.gpp is None:
            pytest.skip("no C++ compiler available")
        self.td = str(td)
        inc = [d for d, _, fs in os.walk(_SRC) if any(f.endswith(".h") for f in fs)]
        self.rsp = os.path.join(self.td, "inc.rsp")   # a response file: the list exceeds a Windows command line
        with open(self.rsp, "w", encoding="utf-8") as fh:
            fh.write("\n".join('-I\n"%s"' % d.replace("\\", "/") for d in inc))

    def obj(self, src, name, first=None):
        out = os.path.join(self.td, name + ".o")
        cc = subprocess.run([self.gpp, "-O1", "-std=c++17", "-DOPS_PROFILE_DISABLE", "-w",
                             *(["-I", first] if first else []), "@" + self.rsp, "-c", src, "-o", out],
                            stdin=subprocess.DEVNULL, capture_output=True, text=True)
        assert cc.returncode == 0, f"g++ failed on {src}:\n{cc.stderr[-4000:]}"
        return out

    def run(self, objs, name):
        exe = os.path.join(self.td, name + ".exe")
        ld = subprocess.run([self.gpp, *objs, *self.common, "-o", exe, *cxx_runtime_flags()],
                            stdin=subprocess.DEVNULL, capture_output=True, text=True)
        assert ld.returncode == 0, f"link failed:\n{ld.stderr[-4000:]}"
        rr = subprocess.run([exe], stdin=subprocess.DEVNULL, capture_output=True, text=True, timeout=300)
        ok = [ln[3:] for ln in rr.stdout.splitlines() if ln.startswith("ok ")]
        bad = [ln[5:] for ln in rr.stdout.splitlines() if ln.startswith("FAIL ")]
        return rr.returncode, ok, bad, rr.stdout + rr.stderr


@pytest.fixture(scope="module")
def results(tmp_path_factory):
    """name -> (return code, ok, bad, output) of the real kernel and of every mutant, built in parallel."""
    b = _Build(tmp_path_factory.mktemp("wp260s_kernel"))
    jobs = [(os.path.join(_SRC, f), os.path.basename(f)[:-4]) for f in _FILES] + [(_CHECK, "check_real"), (_MATERIAL, "material_real")]
    for name in MUTANTS:
        d = os.path.join(b.td, name)
        os.mkdir(d)
        with open(os.path.join(d, os.path.basename(_KERNEL)), "w", encoding="utf-8") as fh:
            fh.write(_mutate(name))
        jobs += [(_CHECK, "check_" + name, d), (_MATERIAL, "material_" + name, d)]   # d: the mutated header comes first
    with concurrent.futures.ThreadPoolExecutor(min(8, os.cpu_count() or 2)) as ex:
        objs = list(ex.map(lambda j: b.obj(*j), jobs))
        b.common = objs[:len(_FILES)]
        names = ["real", *MUTANTS]
        own = objs[len(_FILES):]
        pairs = [own[2 * i:2 * i + 2] for i in range(len(names))]
        return dict(zip(names, ex.map(lambda no: b.run(no[1], "run_" + no[0]), zip(names, pairs))))


def test_kernel_matches_the_production_law(results):
    rc, ok, bad, out = results["real"]
    assert rc == 0 and not bad, "\n".join(bad) or out[-3000:]
    assert "WP-260S KERNEL CHECK: PASS" in out, out[-3000:]
    assert len(ok) == GATED, ok


@pytest.mark.parametrize("name", sorted(MUTANTS))
def test_break_the_gate(results, name):
    rc, _, bad, out = results[name]
    assert rc != 0 and bad, f"mutant {name} SURVIVED:\n{out[-2000:]}"
