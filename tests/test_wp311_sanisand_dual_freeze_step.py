"""WP-311: the frozen-step-size dual tangent of LadrunoSANISAND (`-dualFreezeStep`).

The IntScheme-1 dual tangent differentiates the executed ModifiedEuler chain INCLUDING the
step-size controller q = 0.8 sqrt(TolE/err). WP-311 wires the kernel's existing
`Params::freezeStepSize` (WP-272, g++-only until now) to the deck: with it on, dT is a
constant of the dual replay, so the tangent is the exact derivative of the same substep
partition held fixed. Dual-only: the double update, so every stress and state, is unchanged.

Pinned here:
1. parse / readback: `-dualFreezeStep 0|1`, the `dualFreezeStep` response, the env default
   (LADRUNO_SANISAND_DUAL_FREEZE_STEP=1), a refused value;
2. stresses and states are bit-identical with the switch on and off on a zero-free-DOF cube
   (the strain path is prescribed), while the delivered tangent differs on some plastic step
   (non-vacuous: the switch reaches the replay);
3. the runtime switch (setParameter `dualFreezeStep`) lands and is refused outside 0|1;
4. persistence: the flag rides the wire (LWIRE_DUAL + 4) through a database save/restore, and
   a database without it restores 0.
"""
import os
import subprocess
import tempfile

import pytest

from _testbed import ops
from _testbed import subprocess_run
import test_ladruno_sanisand as sani
import test_wp278_sanisand_dual_default as d278
import wp127_sanisand_byteid as b127

pytestmark = [pytest.mark.zone_a]

FREEZE = ("-dualFreezeStep", 1)
_HERE = os.path.dirname(os.path.abspath(__file__))


@pytest.fixture(autouse=True)
def _no_env_override(monkeypatch):
    monkeypatch.delenv("LADRUNO_SANISAND_DUAL_FREEZE_STEP", raising=False)
    monkeypatch.delenv("LADRUNO_SANISAND_DUAL_STRATEGY", raising=False)


def _g(name, ele=1, gp=1):
    return list(ops.eleResponse(ele, "material", gp, name))


def _hex(v):
    return [float(x).hex() for x in v]


# =============================================================================
#  1. parse and readback
# =============================================================================
@pytest.mark.parametrize("opts,want", [((), 0.0), (("-dualFreezeStep", 0), 0.0), (FREEZE, 1.0)],
                         ids=["default", "zero", "one"])
def test_flag_reads_back(opts, want):
    sani._build("LadrunoSANISAND", 1, opts)
    assert _g("dualFreezeStep") == [want]


_ENV_CHILD = r'''
from _testbed import ops
import test_ladruno_sanisand as sani
sani._build("LadrunoSANISAND", 1, ())
a = list(ops.eleResponse(1, "material", 1, "dualFreezeStep"))
sani._build("LadrunoSANISAND", 1, ("-dualFreezeStep", 0))
b = list(ops.eleResponse(1, "material", 1, "dualFreezeStep"))
print("FREEZE", a[0], b[0])
'''


def test_env_sets_the_construction_default():
    """In a CHILD process: on Windows the engine's CRT getenv does not see an os.environ
    change made after it loaded, so the variable must be in the environment at start-up,
    which is also how a measurement sets it."""
    argv, env = subprocess_run.pinned_child(["-u", "-c", _ENV_CHILD])
    env["LADRUNO_SANISAND_DUAL_FREEZE_STEP"] = "1"
    r = subprocess.run(argv, env=env, cwd=_HERE, stdin=subprocess.DEVNULL, capture_output=True,
                       text=True, timeout=300, encoding="utf-8", errors="replace")
    line = [x for x in r.stdout.splitlines() if x.startswith("FREEZE")]
    assert r.returncode == 0 and line, r.stdout + r.stderr
    assert line[0].split()[1:] == ["1.0", "0.0"], \
        f"want the env default 1 and the deck's explicit 0 to win: {line[0]}"


def test_bad_value_is_refused():
    with pytest.raises(Exception):
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 3)
        ops.nDMaterial("LadrunoSANISAND", 1, *sani._PARAMS, "-dualFreezeStep", 2)


# =============================================================================
#  2. stresses unchanged, tangent changed
# =============================================================================
def _cube_rows(extra):
    """The WP-127 3D cube (zero free DOF: the strain path is prescribed), 10 elastic and 30
    plastic steps of a deviatoric push and reversal; per plastic step the stress, the state,
    the substep census and the delivered tangent, as hex."""
    incs = b127._iso_dev(40, 5.0e-3, 0.5)[:20] + [(2.5e-3 / 40, -5.0e-3 / 40)] * 10
    b127._build_3d("LadrunoSANISAND", b127._PARAMS, ("-dualTangent", "on") + tuple(extra), 10,
                   3.0e-6, incs)
    ops.updateMaterialStage("-material", 1, "-stage", 0)
    for _ in range(10):
        assert ops.analyze(1) == 0
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    states, tangents = [], []
    for _ in range(len(incs)):
        assert ops.analyze(1) == 0
        states.append(_hex(_g("stress")) + _hex(_g("state")) + _hex(_g("substepStats")))
        tangents.append(_hex(_g("dualTangent")))
    return states, tangents


def test_state_is_bit_identical_and_the_tangent_moves():
    s0, t0 = _cube_rows(())
    s1, t1 = _cube_rows(FREEZE)
    assert s1 == s0, "-dualFreezeStep moved a stress or a state: it must act on the dual only"
    assert any(a != b for a, b in zip(t0, t1)), \
        "VACUOUS: the frozen tangent equals the default on every plastic step"


# =============================================================================
#  3. the runtime switch
# =============================================================================
def test_runtime_switch():
    sani._build("LadrunoSANISAND", 1, ())
    ops.setParameter("-val", 1.0, "-ele", 1, "dualFreezeStep")
    assert _g("dualFreezeStep") == [1.0]
    ops.setParameter("-val", 0.0, "-ele", 1, "dualFreezeStep")
    assert _g("dualFreezeStep") == [0.0]
    ops.setParameter("-val", 3.0, "-ele", 1, "dualFreezeStep")
    assert _g("dualFreezeStep") == [0.0], "an out-of-range value must be refused"


# =============================================================================
#  4. persistence
# =============================================================================
def _round_trip(saved_opts, skeleton_opts):
    with tempfile.TemporaryDirectory(prefix="wp311_db_", ignore_cleanup_errors=True) as td:
        db = os.path.join(td, "rt")
        sani._build("LadrunoSANISAND", 1, saved_opts)
        sani._elastic_leg(1)
        ops.updateMaterialStage("-material", 1, "-stage", 1)
        for _ in range(3):
            assert ops.analyze(1) == 0
        d278._db_try(db)
        ops.save(1)
        sani._build("LadrunoSANISAND", 1, skeleton_opts)
        ops.database("File", db)
        ops.restore(1)
        out = (_g("dualFreezeStep"), _g("tangentMode"))
        ops.wipe()
    return out


def test_freeze_survives_a_database_round_trip():
    freeze, mode = _round_trip(FREEZE, ())
    assert freeze == [1.0], "the frozen flag did not ride the wire"
    assert mode == [1.0, 2.0], f"the +4 encoding disturbed the dual mode: {mode}"


def test_unfrozen_database_restores_unfrozen():
    freeze, mode = _round_trip((), FREEZE)
    assert freeze == [0.0], "the skeleton's frozen flag leaked through a restore"
    assert mode == [1.0, 2.0], mode
