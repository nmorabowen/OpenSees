"""WP-260q (#1162): constrained elements are updated once per domain update, not twice.

`TransformationConstraintHandler::enforceSPs()` used to call `updateElement()` on every
element touching a constrained node, and its callers then ran `Domain::update()`, which
updates every element again with the same trial displacements. On the WP-260 decks that
second, identical update was 14-33 % of the wall time (`upd_constrained` in
`Ladruno_scripts/wp260_profiles/RESULTS_325bac210.md`). The handler now skips its own
element update where a full `Domain::update()` follows straight away:

- `AnalysisModel::updateDomain(t, dT)` (Newmark, CentralDifferenceLadruno, ExplicitBathe, ...);
- `AnalysisModel::ladrunoApplyLoadUpdateDomain(lambda)`, which `DisplacementControl` uses in
  place of its `applyLoadDomain(lambda); updateDomain();` pair.

`applyLoadDomain()` on its own (LoadControl::newStep, DisplacementControl::domainChanged) still
updates the constrained elements: there, the next thing read is the residual.

The oracle is an A/B inside one binary: `LADRUNO_ENFORCESPS_TWICE=1` restores the double
update. Each deck runs in a child process both ways, and the node displacements and
velocities must match byte for byte (`float.hex`). That holds for any element whose
`update()` depends only on its committed state and the trial displacements, which is the
OpenSees element contract.
"""
from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import pytest

pytestmark = pytest.mark.zone_a

REPO = Path(__file__).resolve().parent.parent
BIN_DIR = Path(os.environ.get("LADRUNO_BIN", REPO / "dist" / "bin"))
DECKS_DIR = REPO / "Ladruno_scripts" / "wp260_profiles"

# deck -> the integrator path it exercises
CASES = {
    "d1b_brick_concrete3d": "DisplacementControl (ladrunoApplyLoadUpdateDomain)",
    "d2_cpml_wave": "Newmark (updateDomain(t, dT))",
    "d3a_explicit_cdl_cpml": "CentralDifferenceLadruno (updateDomain(t, dT))",
    "d3b_explicit_bathe_cpml": "ExplicitBathe (updateDomain(t, dT))",
}

CHILD = r"""
import hashlib, os, sys
sys.path.insert(0, {decks!r})
import opensees as ops
# The decks ask for Pardiso, which needs MKL; the Zone-A Ubuntu runner has none
# (BUILD_GOTCHAS 4c). There, run them on UmfPack: the A/B compares the two update paths
# under one solver, so any direct solver serves.
_ops_system = ops.system
def _has_pardiso():
    ops.wipe(); ops.model("basic", "-ndm", 1, "-ndf", 1)
    try:
        _ops_system("Pardiso"); return True
    except Exception:
        return False
    finally:
        ops.wipe()
if not _has_pardiso():
    ops.system = lambda name, *a: _ops_system("UmfPack") if name == "Pardiso" else _ops_system(name, *a)
import decks
cfg = decks.DECKS[{deck!r}](ops, size="smoke", h5drm_path={h5drm!r})
assert cfg["constraints"] == "Transformation", cfg
for _ in range(cfg["nsteps"] + 1):
    rc = ops.analyze(1, cfg["dt"]) if cfg["kind"] == "Transient" else ops.analyze(1)
    if rc != 0:
        raise SystemExit("analyze returned %d" % rc)
h = hashlib.sha256()
for nd in sorted(ops.getNodeTags()):
    for v in ops.nodeDisp(nd):
        h.update(float(v).hex().encode())
    if cfg["kind"] == "Transient":
        for v in ops.nodeVel(nd):
            h.update(float(v).hex().encode())
print("DIGEST", h.hexdigest())
# Leave without interpreter teardown: on the Zone-A Ubuntu runner (UmfPack, see above) the
# d1b deck segfaults at exit in BOTH modes, after the digest is printed (run 50660372602).
# The digest is the result; the exit-time crash is tracked separately.
sys.stdout.flush(); os._exit(0)
"""


def _digest(deck: str, twice: bool, h5drm) -> str:
    env = dict(os.environ)
    env["LADRUNO_OPENSEES_QUIET"] = "1"
    env["LADRUNO_BIN"] = str(BIN_DIR)
    env.pop("LADRUNO_ENFORCESPS_TWICE", None)
    if twice:
        env["LADRUNO_ENFORCESPS_TWICE"] = "1"
    pp = env.get("PYTHONPATH", "")
    env["PYTHONPATH"] = f"{BIN_DIR}{os.pathsep}{pp}" if pp else str(BIN_DIR)
    prefix = (f"import os, sys\ngetattr(os, 'add_dll_directory', lambda _d: None)({str(BIN_DIR)!r})\n"
              f"sys.path.insert(0, {str(BIN_DIR)!r})\n")
    proc = subprocess.run(
        [sys.executable, "-c", prefix + CHILD.format(decks=str(DECKS_DIR), deck=deck, h5drm=None if h5drm is None else str(h5drm))],
        stdin=subprocess.DEVNULL, capture_output=True, text=True, encoding="utf-8",
        errors="replace", env=env, timeout=900,
    )
    assert proc.returncode == 0, f"{deck} child failed:\n{proc.stdout[-2000:]}\n{proc.stderr[-4000:]}"
    lines = [ln for ln in proc.stdout.splitlines() if ln.startswith("DIGEST ")]
    assert len(lines) == 1, proc.stdout[-2000:]
    return lines[0].split()[1]


@pytest.fixture(scope="module")
def d2_h5drm(tmp_path_factory):
    """d2 reads a parent-generated DRM input; build the smoke one the way the harness does."""
    pytest.importorskip("h5py")
    sys.path.insert(0, str(DECKS_DIR))
    import run_profiles  # noqa: E402
    return run_profiles._ensure_h5drm(tmp_path_factory.mktemp("d2drm"), "smoke")


@pytest.mark.parametrize("deck", sorted(CASES))
def test_single_update_is_byte_identical_to_the_double_update(deck, request):
    h5drm = request.getfixturevalue("d2_h5drm") if deck == "d2_cpml_wave" else None
    once = _digest(deck, twice=False, h5drm=h5drm)
    twice = _digest(deck, twice=True, h5drm=h5drm)
    assert once == twice, f"{deck} ({CASES[deck]}): skipping the handler's element update changed the answer"


PROBE = r"""
import sys, tempfile, os
sys.path.insert(0, {decks!r})
import opensees as ops
# The decks ask for Pardiso, which needs MKL; the Zone-A Ubuntu runner has none
# (BUILD_GOTCHAS 4c). There, run them on UmfPack: the A/B compares the two update paths
# under one solver, so any direct solver serves.
_ops_system = ops.system
def _has_pardiso():
    ops.wipe(); ops.model("basic", "-ndm", 1, "-ndf", 1)
    try:
        _ops_system("Pardiso"); return True
    except Exception:
        return False
    finally:
        ops.wipe()
if not _has_pardiso():
    ops.system = lambda name, *a: _ops_system("UmfPack") if name == "Pardiso" else _ops_system(name, *a)
import decks, summarize
cfg = decks.DECKS["d1b_brick_concrete3d"](ops, size="smoke")
assert ops.analyze(1) == 0
h5 = os.path.join(tempfile.mkdtemp(), "p.h5")
ops.profiler("reset"); ops.profiler("start", "-deep")
assert ops.analyze(2) == 0
ops.profiler("stop"); ops.profiler("report", h5, "-run", "r")
tree = summarize._load_h5_tree(summarize.Path(h5), "r")
def walk(node, name, out):
    for k, ch in node["children"].items():
        if k == "brick.geo" and not name.startswith(("elem.", "brick.")):
            out.append(ch["calls"])
        walk(ch, k, out)
    return out
print("OUTSIDE", sum(walk(tree, "root", [])))
sys.stdout.flush(); os._exit(0)   # no teardown: see CHILD
"""


def _outside_domain_update_brick_updates(twice: bool) -> int:
    """LadrunoBrick geometry passes (`brick.geo`, deep scope) whose parent is not an element
    scope (`elem.update`/`elem.tangent`/`elem.residual`, `brick.*`): the handler's own element
    updates, which sit straight under `newStep` or `update`."""
    pytest.importorskip("h5py")
    env = dict(os.environ)
    env["LADRUNO_OPENSEES_QUIET"] = "1"
    env.pop("LADRUNO_ENFORCESPS_TWICE", None)
    if twice:
        env["LADRUNO_ENFORCESPS_TWICE"] = "1"
    pp = env.get("PYTHONPATH", "")
    env["PYTHONPATH"] = f"{BIN_DIR}{os.pathsep}{pp}" if pp else str(BIN_DIR)
    prefix = (f"import os, sys\ngetattr(os, 'add_dll_directory', lambda _d: None)({str(BIN_DIR)!r})\n"
              f"sys.path.insert(0, {str(BIN_DIR)!r})\n")
    proc = subprocess.run(
        [sys.executable, "-c", prefix + PROBE.format(decks=str(DECKS_DIR))],
        stdin=subprocess.DEVNULL, capture_output=True, text=True, encoding="utf-8",
        errors="replace", env=env, timeout=600,
    )
    assert proc.returncode == 0, f"probe failed:\n{proc.stdout[-2000:]}\n{proc.stderr[-4000:]}"
    return int([ln for ln in proc.stdout.splitlines() if ln.startswith("OUTSIDE ")][0].split()[1])


def test_switch_changes_the_update_count():
    """Guards the oracle: the switch really restores the handler's element updates (so the
    A/B above compares two different code paths), and without it the d1b deck runs no
    LadrunoBrick update outside Domain::update."""
    assert _outside_domain_update_brick_updates(twice=True) > 0
    assert _outside_domain_update_brick_updates(twice=False) == 0
