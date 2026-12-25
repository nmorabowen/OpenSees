"""WP-232n: the seam gates of tests/mpm_seam_verification_plan.md at full size.

About an hour on the box in all, too long for Zone-A: set LADRUNO_MPM_GATES=1 (and the seam build's
opensees module on PYTHONPATH). Without it every test here is skipped with that reason. Records go
to LADRUNO_SEAM_OUTDIR (default: a pytest temporary directory) and are reused for the same build,
so the runs made with `mpm_seam_decks.py gate ...` count here too.

N5b' and N5c' run their first rung here; r2 and r3 are cluster runs. N6 comes last: its first
clause reads every seam record of the directory.
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import mpm_seam_decks as D  # noqa: E402

pytestmark = [pytest.mark.zone_a,
              pytest.mark.skipif(os.environ.get("LADRUNO_MPM_GATES") != "1",
                                 reason="full-size seam gates: set LADRUNO_MPM_GATES=1 (about an hour)")]

PARTIAL = {"N5b": {"h": [1.0]}, "N5c": {"h": [1.0]}, "N10": {}}   # rungs or legs left to the cluster
ORDER = ["N2", "N3", "N4", "N5a", "N5b", "N5c", "N7", "N10", "N13", "N8", "N6"]


@pytest.fixture(scope="module")
def outdir(tmp_path_factory):
    return os.environ.get("LADRUNO_SEAM_OUTDIR") or str(tmp_path_factory.mktemp("seam_gates"))


@pytest.mark.parametrize("gate", ORDER)
def test_seam_gate(gate, outdir):
    from _testbed import ops
    assert D.seam_known(ops), "LADRUNO_MPM_GATES=1 needs a build with `mpm seam`"
    verdict, table = D.run_gate(gate, outdir, ops=ops, **PARTIAL.get(gate, {}))
    D._show(gate, verdict, table)
    missed = {k: v for k, v in table.items() if v["gate"] is False}
    assert not missed, missed
    if gate not in PARTIAL:
        assert verdict is True, f"{gate} is incomplete: {table}"
