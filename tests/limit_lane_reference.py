"""WP-237d, lane ``limit-open-solver``: the reference's own Clarabel tests, from ``tests/test_limit_reference.py``.

Those tests carry no zone marker and skip without Clarabel, so Zone-A never runs them. This job has Clarabel. It takes the
functions as they are, marked ``requires_clarabel`` in that file, and here a skip fails the run (``limit_lane_guard.py``).
They are the only tests of the reference's interior fields and apex-face finder, which both solver paths of the lane use.

:data:`LEFT_OUT` names the ones this job does not run, and ``test_the_left_out_tests_are_named`` keeps the list complete.
"""
import test_limit_reference as tests

pytest_plugins = ["limit_lane_guard"]


def marks(test):
    return getattr(test, "pytestmark", [])


NEED_CLARABEL = {name: test for name, test in vars(tests).items()
                 if name.startswith("test_") and tests.requires_clarabel.mark in marks(test)}
# The slow tier: one Prandtl strip and two 3D cases, minutes each. They still run in no CI job (ledger, WP-237d).
LEFT_OUT = {"test_slow_estimates_are_ordered", "test_apex_face_on_fixed_phi30_mesh_0",
            "test_frictional_strip_jump_estimate_is_repair_ready_on_the_producer_preview"}
globals().update({name: test for name, test in NEED_CLARABEL.items() if name not in LEFT_OUT})


def test_the_left_out_tests_are_named():
    assert len(NEED_CLARABEL) > len(LEFT_OUT)
    assert LEFT_OUT == {name for name, test in NEED_CLARABEL.items() if any(mark.name == "slow" for mark in marks(test))}
