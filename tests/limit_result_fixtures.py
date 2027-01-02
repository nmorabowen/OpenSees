"""The committed results files of the limit-analysis engine's format, one per state a reader has to tell apart.

    python tests/limit_result_fixtures.py        # rewrites tests/data/limit_results/*.ladruno

* ``vm_plate_shear.m0.ladruno``: a Lower, the jump Upper and the control Upper, all with a value.
* ``dp_uniaxial_tension.m0.ladruno``: both Uppers, and a Lower that ended with ``time_limit``, so without a number.

The results with a value are the stored records of ``tests/data/limit``, which were written down by hand from exact solutions. The
one without a value is made here. The writer is ``tests/limit_result_file.py``, not the engine. Write them again when the minor
version of ``ladruno_format.FORMAT_MINOR_VERSION_LIMIT`` or the layout changes.
"""

from pathlib import Path

import limit_result_file as results
import test_limit_contract as contract
from test_limit_contract import CONTROL_ID, JUMP_ID, LOWER_ID

FOLDER = Path(__file__).resolve().parent / "data" / "limit_results"


def without_a_value(stem, problem, formulation, status):
    doc = {"format": contract.FORMAT_RESULT, "format_version": contract.FORMAT_VERSION, "arrays": f"{stem}.q.{formulation}.result.npz",
           "problem_sha256": problem["problem_sha256"], "query_id": "q", "bound": formulation.split(".")[0], "formulation": formulation,
           "producer": {"name": "result-file-fixture", "version": "0"},
           "solver": {"name": "none", "version": "0", "settings": {"time_limit": 60.0}},
           "solver_status": status, "objective": None, "value": None, "wall_time_s": 60.0}
    doc["result_sha256"] = contract.document_hash(doc, {}, "result_sha256")
    return doc, {}


def records(stem):
    """The problem and the results of one file, in the order in which they are written."""
    problem = contract.load_document(contract.DATA / f"{stem}.problem.json")
    stored = {f: contract.DATA / f"{stem}.q.{f}.result.json" for f in (LOWER_ID, JUMP_ID, CONTROL_ID)}
    return problem, [contract.load_document(path) if path.exists() else without_a_value(stem, problem[0], formulation, "time_limit")
                     for formulation, path in stored.items()]


STEMS = ("vm_plate_shear.m0", "dp_uniaxial_tension.m0")


def write(folder=FOLDER):
    Path(folder).mkdir(parents=True, exist_ok=True)
    for stem in STEMS:
        problem, found = records(stem)
        target = Path(folder) / f"{stem}.ladruno"
        target.unlink(missing_ok=True)
        for doc, arrays in found:
            results.write_result(target, *problem, doc, arrays, run_id="fixture")
        print(target, target.stat().st_size)


if __name__ == "__main__":
    write()
