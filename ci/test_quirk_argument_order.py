"""Self-test for quirk-lint rule `argument-order` (#1572) in ci/check_quirk_patterns.py.

Run: pytest -q ci/test_quirk_argument_order.py
"""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _quirk_testkit as kit  # noqa: E402
import check_quirk_patterns as cq  # noqa: E402


def _run(tmp_path, statement):
    body = "void Shell::restoreInternalData(const Vector& v, int pos)\n{\n    " + statement + "\n}\n"
    root = kit.tree(tmp_path, {"SRC/element/Shell.h": body})
    return cq.check_argument_order(root, kit.rel(root))


@pytest.mark.parametrize("statement", [
    "x = Vector3Type(v(pos++), v(pos++), v(pos++));",                        # the incident
    "auto lamv = [&v, &pos](Vector3Type& x) {\n x = Vector3Type(v(pos++),\n v(pos++), v(pos++));\n };",
    "x = Vector3<double>(v(++pos), v(++pos), v(++pos));",
    "node->setTrialDisp(v(pos--), v(pos--));",
])
def test_flags_a_counter_stepped_in_several_arguments(tmp_path, statement):
    out = _run(tmp_path, statement)
    assert len(out) == 1 and "`pos`" in out[0], out


@pytest.mark.parametrize("statement", [
    "x = Vector3Type(v(pos), v(pos + 1), v(pos + 2)); pos += 3;",            # the repair
    "int tag = (int)v(pos++), ms = (int)v(pos++), ss = (int)v(pos++);",      # declarators are in order
    "for (int i = 0, j = 0; i < 3; i++, j++) { a(i) = b(j); }",
    "set(v(pos++), w(other++));",                                            # two counters
    "data(pos++) = x.w(); data(pos++) = x.x();",
    "// x = Vector3Type(v(pos++), v(pos++), v(pos++));",
])
def test_passes_what_is_in_order(tmp_path, statement):
    assert _run(tmp_path, statement) == []
