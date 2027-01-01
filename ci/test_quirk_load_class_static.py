"""Self-test for quirk-lint rule `load-class-static` (#1672) in ci/check_quirk_patterns.py.

One file per rule (WP-162), so two PRs adding rules never edit the same test file.
Run: pytest -q ci/test_quirk_load_class_static.py
"""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _quirk_testkit as kit  # noqa: E402
import check_quirk_patterns as cq  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]


def _run(tmp_path, member, base="ElementalLoad"):
    root = kit.tree(tmp_path, {"SRC/domain/load/SomeLoad.h":
                               f"class SomeLoad : public {base}\n{{\n public:\n"
                               "  const Vector &getData(int &type, double loadFactor);\n"
                               f" private:\n{member}\n}};\n"})
    return cq.check_load_class_static(root, kit.rel(root))


def test_flags_the_buffer_of_1672(tmp_path):
    out = _run(tmp_path, "  static Vector data;")
    assert len(out) == 1 and out[0].startswith("load-class-static SRC/domain/load/SomeLoad.h:6:"), out


@pytest.mark.parametrize("member", ["  static thread_local Vector data;", "  Vector data;",
                                    "  // static Vector data;", "  static const int n = 3;",
                                    "  static int count(void);"])
def test_passes(tmp_path, member):
    assert _run(tmp_path, member) == []


def test_other_classes_are_not_read(tmp_path):
    assert _run(tmp_path, "  static Vector data;", base="NodalLoad") == []


def test_this_tree_is_clean():
    assert cq.check_load_class_static(ROOT, kit.rel(ROOT)) == []
