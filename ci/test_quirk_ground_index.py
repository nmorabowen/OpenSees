"""Self-test for quirk-lint rule `ground-index` (#1562) in ci/check_quirk_patterns.py.

Run: pytest -q ci/test_quirk_ground_index.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _quirk_testkit as kit  # noqa: E402
import check_quirk_patterns as cq  # noqa: E402


GOOD = """
int Elem::addInertiaLoadToUnbalance(const Vector &accel)
{
  static Vector r(24);
  int count = 0;
  for (int i=0; i<4; i++) {
    const Vector &Raccel = nodePointers[i]->getRV(accel);
    for (int j=0; j<6; j++)
      r(count++) = Raccel(j);
  }
  load->addMatrixVector(1.0, mass, r, -1.0);
  return 0;
}
"""


def _run(tmp_path, body):
    root = kit.tree(tmp_path, {"SRC/element/Elem.cpp": body})
    return cq.check_ground_index(root, kit.rel(root))


def test_passes_the_shell_mitc4_shape(tmp_path):
    assert _run(tmp_path, GOOD) == []


def test_flags_the_node_index(tmp_path):
    out = _run(tmp_path, GOOD.replace("Raccel(j)", "Raccel(i)"))
    assert len(out) == 1 and "node index" in out[0], out


def test_flags_a_vector_never_filled(tmp_path):
    out = _run(tmp_path, GOOD.replace("r(count++) =", "resid(count++) ="))
    assert len(out) == 1 and "never fills" in out[0], out


def test_a_literal_node_number_is_a_direction_loop(tmp_path):
    beam = """
int Elem::addInertiaLoadToUnbalance(const Vector &accel)
{
  const Vector &Raccel1 = theNodes[0]->getRV(accel);
  for (int i=0; i<3; i++)
    Q(i) -= m*Raccel1(i);
  return 0;
}
"""
    assert _run(tmp_path, beam) == []
