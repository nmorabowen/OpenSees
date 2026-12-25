"""Linux ELF symbol isolation for ``opensees.so`` (WP-1511).

Stock PyPI ``openseespylinux/opensees.so`` exports C++ inline static-local
guards as ``STB_GNU_UNIQUE`` non-TLS ``OBJECT`` symbols, whereas Ladruno
WP-192 moved many of those same variables (such as ``R``, ``T``, ``W`` in
``ASDShellQ4Transformation::computeTransformationMatrix``) to
``static thread_local``. Because glibc unifies ``STB_GNU_UNIQUE`` across
``RTLD_LOCAL`` extensions, an un-isolated Ladruno ``opensees.so`` resolves
its TLS relocations against stock's BSS offsets and segfaults whenever both
extensions are loaded in the same Python process.

On Linux, ``CMakeLists.txt`` links ``OpenSeesPy`` with a version script that
exports only ``PyInit_opensees`` (matching Windows DLL visibility).
"""
from __future__ import annotations

import os
import shutil
import subprocess
import sys

import pytest


@pytest.mark.zone_a
# ci-coverage: portable Linux ELF symbol isolation; Windows DLLs export only PyInit_opensees by default
@pytest.mark.skipif(sys.platform != "linux", reason="Linux ELF check only")
def test_opensees_so_exports_only_pyinit() -> None:
    import opensees as ops

    so_path = getattr(ops, "__file__", None)
    assert so_path and os.path.isfile(so_path), f"unexpected opensees.__file__: {so_path!r}"
    readelf = shutil.which("readelf")
    if readelf is None:
        pytest.skip("readelf not installed")

    out = subprocess.check_output([readelf, "-sW", "--dyn-syms", so_path], text=True)
    unique_syms = []
    exported = set()
    for line in out.splitlines():
        parts = line.split()
        # Format: Num: Value Size Type Bind Vis Ndx Name
        if len(parts) < 8 or not parts[0].endswith(":"):
            continue
        bind, ndx, name = parts[4], parts[6], parts[7]
        if ndx == "UND":
            continue
        if bind == "UNIQUE":
            unique_syms.append(name)
        if bind in ("GLOBAL", "WEAK", "UNIQUE"):
            exported.add(name)

    assert not unique_syms, (
        f"{so_path} leaks {len(unique_syms)} STB_GNU_UNIQUE dynamic symbols "
        f"(first 5: {unique_syms[:5]})"
    )
    assert exported == {"PyInit_opensees"}, (
        f"{so_path} exports symbols beyond PyInit_opensees: {sorted(exported)}"
    )


@pytest.mark.zone_a
# ci-coverage: local-only coexistence check runs when stock openseespy is also installed alongside Ladruno on Linux
@pytest.mark.skipif(sys.platform != "linux", reason="Linux ELF coexistence check only")
def test_coexists_with_stock_openseespy_asdshellq4() -> None:
    """Loading stock openseespy first and Ladruno second must not segfault."""
    import importlib.util

    if (
        importlib.util.find_spec("openseespy") is None
        or importlib.util.find_spec("openseespy.opensees") is None
    ):
        pytest.skip("stock openseespy not installed in this environment")

    import opensees as ops

    fork_dir = os.path.dirname(os.path.abspath(ops.__file__))
    code = f"""
import os, sys
sys.path.insert(0, {fork_dir!r})
os.environ.setdefault("LADRUNO_OPENSEES_QUIET", "1")
import openseespy.opensees as stock
import opensees as fork
if os.path.realpath(stock.__file__) == os.path.realpath(fork.__file__):
    raise SystemExit(0)
for ops in (stock, fork):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0)
    ops.node(2, 1.0, 0.0, 0.0)
    ops.node(3, 1.0, 1.0, 0.0)
    ops.node(4, 0.0, 1.0, 0.0)
    ops.section("ElasticMembranePlateSection", 1, 30e9, 0.0, 0.2, 0.0)
    ops.element("ASDShellQ4", 1, 1, 2, 3, 4, 1)
    ops.fix(1, 1, 1, 1, 1, 1, 1)
    ops.fix(4, 1, 0, 1, 1, 1, 1)
    ops.fix(2, 0, 0, 1, 1, 1, 1)
    ops.fix(3, 0, 0, 1, 1, 1, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 5e4, 0.0, 0.0, 0.0, 0.0, 0.0)
    ops.load(3, 5e4, 0.0, 0.0, 0.0, 0.0, 0.0)
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("BandGeneral")
    ops.test("NormDispIncr", 1e-12, 10)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    assert ops.analyze(1) == 0
    ux = ops.nodeDisp(2, 1)
    assert abs(ux - 1e5 / (30e9 * 0.2)) < 1e-9, ux
    ops.wipe()
"""
    env = dict(os.environ)
    env.pop("LADRUNO_OPENSEESPY_ALIAS", None)
    res = subprocess.run(
        [sys.executable, "-c", code],
        env=env,
        capture_output=True,
        text=True,
        timeout=60,
    )
    assert res.returncode == 0, f"rc={res.returncode}\nstdout:\n{res.stdout}\nstderr:\n{res.stderr}"
