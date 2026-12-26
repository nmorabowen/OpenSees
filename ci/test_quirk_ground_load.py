"""Self-test for quirk-lint rule `ground-load` (#1563) in ci/check_quirk_patterns.py.

Run: pytest -q ci/test_quirk_ground_load.py
"""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import check_quirk_patterns as cq  # noqa: E402

HEADER = "class %s : public %s { int addInertiaLoadToUnbalance(const Vector &accel); };\n"
REAL = "int Elem::addInertiaLoadToUnbalance(const Vector &accel)\n{\n  addLoad(accel);\n  return 0;\n}\n"
STUB = "int Elem::addInertiaLoadToUnbalance(const Vector &accel)\n{\n  return 0;\n}\n"
COMMENTED = ("int Elem::addInertiaLoadToUnbalance(const Vector &accel)\n{\n"
             "  /* load(0) -= m*accel(0); */\n  return 0;\n}\n")


def run(tmp_path, header, source):
    folder = tmp_path / "SRC" / "element"
    folder.mkdir(parents=True)
    (folder / "Elem.h").write_text(header)
    (folder / "Elem.cpp").write_text(source)
    return cq.check_ground_load(tmp_path, str)


def test_method_that_uses_the_acceleration_passes(tmp_path):
    assert run(tmp_path, HEADER % ("Elem", "Element"), REAL) == []


@pytest.mark.parametrize("source", [STUB, COMMENTED, ""], ids=["stub", "commented", "missing"])
def test_element_that_drops_the_ground_motion_is_flagged(tmp_path, source):
    findings = run(tmp_path, HEADER % ("Elem", "Element"), source)
    assert len(findings) == 1 and "element Elem" in findings[0]


def test_inherited_method_passes(tmp_path):
    header = HEADER % ("Elem", "Element") + "class Child : public Elem { };\n"
    assert run(tmp_path, header, REAL) == []


def test_non_elements_are_ignored(tmp_path):
    assert run(tmp_path, "class Elem : public Material { };\n", "") == []
