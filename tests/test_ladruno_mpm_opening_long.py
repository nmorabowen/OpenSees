"""WP-320: the long rows of `mpm opening closed` (Ladruno_implementation/320_mpm_opening_memory.md,
section 9). Set LADRUNO_MPM_GATES=1 to run them; without it every test skips.

O4  the V3 footing (232j L3, LadrunoJ2, 4 and 8 cells across B): closed = off to 1e-12.
O5  V1 at a = 0.5, 1, 2, 3 (R0/8) and a = 1 (R0/16): total volume within +-5 % (registered), solid
    volume within +-0.2 %. a = 6 is reported. The total volume is chaotic in its last digits: a change
    of 1e-8 in the cohesion moved a = 3 from 1.039 to 1.053 in the study behind the brief. On the engine a = 3
    gives 1.0522: a recorded miss (owner, 2026-12-25). It has no expected-failure mark, so it is red here.
O6  the undrained column, registered as "p' falls by 80 %". The study behind the brief measured 9 %
    on route S, so the row is a strict xfail. It is a recorded miss (owner, 2026-12-25); the cause is #1462.
"""
from __future__ import annotations

import copy
import os
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ladruno_mpm_opening_harness as H  # noqa: E402

pytestmark = [pytest.mark.zone_a,
              pytest.mark.skipif(os.environ.get("LADRUNO_MPM_GATES") != "1",
                                 reason="WP-320's long rows run with LADRUNO_MPM_GATES=1")]


@pytest.fixture(scope="module")
def ops():
    from _testbed import ops as o
    if not hasattr(o, "mpm") or not H.has_opening(o):
        if H.source_has_opening():
            pytest.fail("this source tree implements `mpm opening` (WP-320) but the opensees module does not"
                        " know it: rebuild it")
        pytest.skip("`mpm opening` (WP-320) is not implemented yet")
    yield o
    o.wipe()


@pytest.mark.parametrize("leg", ["r1", "r2"])
def test_o4_v3_footing(ops, leg, monkeypatch):
    import ladruno_mpm_antilocking_harness as AH
    orig, res = AH.model_commands, {}

    def closed(c):
        cmds = orig(c)
        k = [i for i, (n, x) in enumerate(cmds) if n == "mpm" and x and x[0] == "mode"][0]
        return cmds[:k + 1] + [("mpm", ["opening", "closed"])] + cmds[k + 1:]
    for law in ("off", "closed"):
        monkeypatch.setattr(AH, "model_commands", closed if law == "closed" else orig)
        r = AH.run_ladder(copy.deepcopy(AH.case_by_name(f"footing_j2_{leg}")), ops)
        res[law] = (AH.footing_series(r), H.state(ops), int(ops.mpm("info", "opening")))
    assert res["off"][2] == 0 and res["closed"][2] == 1
    (to, qo), (tc, qc) = res["off"][0], res["closed"][0]
    assert to == tc and len(qo) > 20
    assert max(abs(a - b) for a, b in zip(qo, qc)) <= 1e-12 * max(map(abs, qo))
    assert H.max_rel_diff(res["closed"][1], res["off"][1]) <= 1e-12


@pytest.mark.parametrize("a,nh", [(0.5, 8), (1.0, 8), (2.0, 8), (3.0, 8), (1.0, 16)])
def test_o5_v1_volume(ops, a, nh):
    r = H.v1(ops, a, "closed", nh)
    print(f"O5 a = {a}, R0/{nh}: {r}")
    assert abs(r["solid"] - 1.0) <= 2e-3, r
    assert abs(r["V"] - 1.0) <= 0.05, r


def test_o5_v1_a6_reported(ops):
    r = H.v1(ops, 6.0, "closed", 8, reach=3.0)
    print(f"O5 a = 6 (reported): {r}")
    assert abs(r["solid"] - 1.0) <= 2e-3, r


@pytest.mark.parametrize("route", ["S", "E"])
@pytest.mark.xfail(strict=True, reason="WP-320 Amendment 1: the law alone lowers p' by 9 % on route S, not 80 %; "
                                      "a recorded miss (owner, 2026-12-25), cause #1462")
def test_o6_registered_fall_of_the_effective_pressure(ops, route):
    p = {law: H.undrained(ops, route, law, T=0.4)[-1][1] for law in ("off", "closed")}
    print(f"O6 route {route}: {p}")
    assert p["closed"] <= 0.2 * p["off"], p
