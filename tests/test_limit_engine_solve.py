"""`limitAnalysis solve` (WP-237f part 2a) without a solver: an adapter that gives back a stored vector takes its place.

From the solver's vector to the fields, their value and the `.ladruno` file, which tests/limit_result_file.py must accept;
every status; every refusal; and what happens to an earlier result. Nothing here says that a value is a bound.
"""

import json
import math
import os
import re
import shutil
import subprocess
from pathlib import Path

import h5py
import numpy as np
import pytest

import limit_result_file as results
import test_limit_contract as contract
from _cxx import cxx_runtime_flags
from _tcl_exe import REPO
from ladruno_limit_engine_harness import (CONTROL, FORMULATIONS, JUMP, LOWER, captured, export, load, ops, program, refusal,
                                          run_tcl, sealed)
from test_limit_engine import FORMS, Mesh, mixed

pytestmark = pytest.mark.zone_a

OK, BAD_SETTING, NO_LINEAR_SOLVER, FAILED = range(4)
(OTHER, SOLVED, ALMOST_SOLVED, PRIMAL, DUAL, ALMOST_PRIMAL, ALMOST_DUAL, ITERATIONS, TIME, NUMERICAL) = range(10)
SUFFIX = "dll" if os.name == "nt" else "so"
S2 = math.sqrt(2.0)
ENGINE = "ladruno-limit-engine"


# --- the fake adapter ------------------------------------------------------------------------------------------------

def compile_adapter(folder, name="fake", *defines):
    cc = shutil.which("gcc") or shutil.which("cc") or shutil.which("clang")
    if cc is None:
        assert not os.environ.get("CI"), "no C compiler: these tests must run in CI"
        pytest.skip("no C compiler for the fake adapter")
    out = Path(folder) / f"{name}.{SUFFIX}"
    flags = ["-static"] if os.name == "nt" else ["-fPIC"]
    run = subprocess.run([cc, "-std=c99", "-O1", "-shared", *flags, f"-I{REPO}/SRC/analysis/limit", *defines,
                          f"{REPO}/tests/ladruno_limit_fake_adapter.c", "-o", str(out), *cxx_runtime_flags()],
                         capture_output=True, text=True)
    assert run.returncode == 0, run.stderr
    return out


@pytest.fixture(scope="session")
def fake(tmp_path_factory):
    return compile_adapter(tmp_path_factory.mktemp("adapter"))


@pytest.fixture(autouse=True)
def clean(monkeypatch):
    for name in ("LADRUNO_LIMIT_ADAPTER", "LADRUNO_FAKE_ANSWER", "LADRUNO_FAKE_LOG", "LADRUNO_RUN_ID", "SLURM_JOB_ID"):
        monkeypatch.delenv(name, raising=False)
    ops.limitAnalysis("reset")
    yield
    ops.limitAnalysis("reset")


class Bench:
    """One loaded problem, the fake adapter, and the file the results go to."""

    def __init__(self, folder, monkeypatch, adapter, doc, arrays):
        self.folder, self.patch, self.adapter, self.doc, self.arrays = folder, monkeypatch, adapter, doc, arrays
        self.file, self.log, self.count = folder / "p.ladruno", folder / "log.txt", 0
        load(folder, doc, arrays)
        monkeypatch.setenv("LADRUNO_FAKE_LOG", str(self.log))

    def answer(self, *calls):
        """Each call: (x or None, status, word, iterations, solve_time, return value)."""
        lines = []
        self.count += 1
        for i, (x, status, word, iterations, seconds, value) in enumerate(calls):
            name = "-"
            if x is not None:
                name = self.folder / f"x{self.count}.{i}"
                np.asarray(x, "<f8").tofile(name)
            lines.append(f"{value} {status} {word} {iterations} {seconds} {name}\n")
        path = self.folder / f"answer{self.count}.txt"
        path.write_text("".join(lines))
        self.patch.setenv("LADRUNO_FAKE_ANSWER", str(path))
        self.log.unlink(missing_ok=True)

    def solve(self, formulation, *options, query="q", file=None):
        with captured() as text:
            out = ops.limitAnalysis("solve", "-query", query, "-formulation", formulation, "-file", str(file or self.file),
                                    "-adapter", str(self.adapter), *options)
        self.message = text.getvalue()
        return out

    def records(self, file=None):
        """What the executable form of the results page reads, with every check against the problem."""
        return results.read_results(file or self.file, self.doc, self.arrays)

    def calls(self):
        """The settings of each call, as they arrived."""
        out = []
        for line in self.log.read_text().splitlines():
            word, *rest = line.split(" ", 3)
            if word == "program":
                out.append({})
            elif word == "setting":
                name, kind, value = rest
                out[-1][name] = float(value) if kind == "real" else value if kind == "text" else int(value)
        return out


def solved(x, status=SOLVED, word="Solved", iterations=12, seconds=0.5, value=OK):
    return x, status, word, iterations, seconds, value


@pytest.fixture
def bench(tmp_path, monkeypatch, fake):
    return lambda doc, arrays: Bench(tmp_path, monkeypatch, fake, doc, arrays)


def plate():
    return contract.load_document(contract.DATA / "vm_plate_shear.m0.problem.json")


def plate_x(formulation, lam=1.0):
    """The stored solution of the plate as a vector, its cone variables left at 0."""
    doc, _ = plate()
    _, fields = contract.load_document(contract.DATA / f"vm_plate_shear.m0.q.{formulation}.result.json")
    return as_vector(formulation, fields, lam, doc, plate()[1])


def n_variables(formulation, doc, arrays, ray=True):
    E, F = len(arrays["tets"]), len(contract.mesh_facets(arrays["tets"])[0])
    if formulation == LOWER:
        return ray + 24 * E
    n = 6 * len(doc["footings"]) + 24 * E
    return n + (30 * E + 18 * F if formulation == JUMP else 3 * len(arrays["nodes"]))


def two_to(v):
    return 2.0 ** math.floor(math.log2(v))


def units(doc, arrays):
    """(s_unit, l_unit) or, for support, (s_unit, s_unit o_unit) of 237f_solve_steps.md 4.3, as powers of two."""
    L = float(np.linalg.norm(np.ptp(arrays["nodes"], axis=0)))
    used = [doc["regions"][r] for r in np.unique(arrays["element_region"])]
    q, nF, size = doc["queries"][0], len(doc["footings"]), np.linalg.norm
    area = np.zeros(nF)
    for (e, f), s in zip(arrays["facets"], arrays["facet_set"]):
        if doc["boundary_sets"][s]["kind"] == "footing":
            corners = arrays["nodes"][arrays["tets"][e][list(contract.FACET_VERTICES[f])]]
            area[doc["boundary_sets"][s]["footing"]] += 0.5 * size(np.cross(corners[1] - corners[0], corners[2] - corners[0]))
    F0, F1 = np.zeros((nF, 6)), np.array(q["F1"] if q["form"] == "ray" else q["direction"]).reshape(nF, 6)
    if q["form"] == "ray":
        F0 = np.array(q["F0"]).reshape(nF, 6)
    for f, c, v in q.get("fixed", []):
        F0[f, c] = v
    stress = [max(r["k"], L * size(r["b0"])) for r in used] + [np.abs(arrays["t0"]).max(initial=0.0)]
    rate = [L * size(r["b1"]) for r in used] + [np.abs(arrays["t1"]).max(initial=0.0)]
    for f in range(nF):
        for loads, out in ((F0, stress), (F1, rate)):
            out += [size(loads[f, :3]) / area[f], size(loads[f, 3:]) / area[f] / L]
    if q["form"] == "support":
        work = sum(area[f] * (size(F1[f, :3]) + L * size(F1[f, 3:])) for f in range(nF))
        return two_to(max(stress)), two_to(max(stress)) * two_to(work)
    return two_to(max(stress)), two_to(max(stress) / max(rate))


def lower_vector(sigma, lam, doc, arrays):
    """A stress field and its load factor (None for support) as the solver gives them: in its own units."""
    s, load = units(doc, arrays)
    return np.concatenate([[] if lam is None else [lam / load], np.ravel(sigma) / s])


def as_vector(formulation, fields, value, doc, arrays, junk=0.0):
    """Stored fields as the solver gives them. `junk` fills the cone variables, which are not a part of the field."""
    if formulation == LOWER:
        return lower_vector(fields["sigma"], value, doc, arrays)
    head = np.concatenate([fields["element_velocity" if formulation == JUMP else "velocity"].ravel(),
                           fields["footing_velocity"].ravel()])
    return np.concatenate([head, np.full(n_variables(formulation, doc, arrays) - len(head), junk)])


# --- from the vector to the fields and their value ---------------------------------------------------------------------

@pytest.mark.parametrize("path", sorted(contract.DATA.glob("*.result.json")), ids=lambda p: p.name.removesuffix(".result.json"))
def test_a_stored_result_comes_back(path, bench):
    """The stored solution in, the stored arrays and the stored value out. Mutant WEAKCONE dies here: it changes the program and
    the recomputed value alike, and only a value from elsewhere tells."""
    stored, fields = contract.load_document(path)
    doc, arrays = contract.load_document(path.with_name(".".join(path.name.split(".")[:2]) + ".problem.json"))
    formulation = stored["formulation"]
    b = bench(doc, arrays)
    b.answer(solved(as_vector(formulation, fields, stored["value"], doc, arrays, junk=7.0)))
    out = b.solve(formulation)
    assert out["status"] == "solved" and out["stored"] == 1 and out["value"] == pytest.approx(stored["value"], rel=1e-12)
    dead = any(np.any(region["b0"]) for region in doc["regions"]) or np.any(arrays["t0"]) or np.any(doc["queries"][0].get("F0", 0))
    assert out.get("interior") == (("missing" if dead else "not needed") if formulation == LOWER else None)
    assert (b.message == "") == (out.get("interior") != "missing")
    (name, (record, got)), = b.records().items()
    assert name == out["stage"] == "MODEL_STAGE[1]" and record["result_sha256"] == out["resultSha256"]
    assert record["value"] == out["value"] and record["producer"]["name"] == ENGINE and record["producer"]["version"]
    assert record["arrays"] == f"p.q.{formulation}.result.npz"
    assert set(got) == set(fields) - {"interior_sigma", "strain_rate", "dissipation"}
    for key in got:
        if key == "resultant":  # integrated anew from the stored stress
            np.testing.assert_allclose(got[key], fields[key], rtol=0, atol=1e-9 * np.abs(fields[key]).max(initial=1.0))
        else:
            np.testing.assert_array_equal(got[key], fields[key])


def two_regions(form, alpha):
    """`mixed` with friction in one region, or with none at all."""
    doc, arrays, _ = mixed(form)
    region = doc["regions"][0]
    region["alpha"] = alpha
    if alpha == 0.0:
        region["criterion"] = "von_mises"
        del region["alpha"]
    return sealed(doc, arrays)


def plain_dissipation(mesh, velocity, broken):
    """D of contract 17.4 step 6 by the plain formulas of 4.3 and 12.2, without a test of the domain."""
    def density(d, k, alpha):
        theta, size = contract.strain_split(d)
        return k * theta / (3.0 * alpha) if alpha > 0.0 else S2 * k * size

    of = (lambda e: velocity[e]) if broken else (lambda e: velocity[mesh.tets[e]])
    terms = []
    for e in range(len(mesh.tets)):
        region, x = mesh.region(e), mesh.points(e)
        volume = np.linalg.det(x[1:4] - x[0]) / 6.0
        terms += [volume / 4.0 * density(contract.strain_rate_at_vertex(x, of(e), i), region["k"], region.get("alpha", 0.0))
                  for i in range(4)]
    for (e1, f1), (e2, _) in (mesh.interior if broken else ()):
        region = mesh.region(e1)
        k, alpha = region["k"], region.get("alpha", 0.0)
        n, area = contract.facet_geometry(mesh.corners(e1), f1)
        here = contract.FACET_NODES[f1]
        there = [list(mesh.tets[e2]).index(node) for node in mesh.tets[e1][list(here)]]
        for c in contract.bernstein_from_nodal(velocity[e2][there] - velocity[e1][list(here)]):
            terms.append(area / 6.0 * density(contract.voigt_n(n).T @ c, k, alpha) if alpha > 0.0
                         else area / 6.0 * k * np.linalg.norm(c - (c @ n) * n))
    return math.fsum(terms)


@pytest.mark.parametrize("alpha", (0.2, 0.0))
@pytest.mark.parametrize("form", FORMS)
@pytest.mark.parametrize("formulation", (CONTROL, JUMP))
def test_the_value_of_any_velocity_field(formulation, form, alpha, bench, tmp_path):
    """Two regions, two footings, weight, tractions; a random field, far from admissible. The work of the loads comes from the
    exported program, whose rows test_limit_engine.py checks by quadrature."""
    doc, arrays = two_regions(form, alpha)
    P, mesh, broken = program(tmp_path, doc, arrays, formulation), Mesh(doc, arrays), formulation == JUMP
    n_head = (30 * len(arrays["tets"]) if broken else 3 * len(arrays["nodes"])) + 12
    rng = np.random.default_rng(5)
    head = rng.normal(size=n_head)
    if form != "support" and P.A[P.n_zero - 1, :n_head] @ head <= 0.0:
        head = -head
    b = bench(doc, arrays)
    b.answer(solved(np.concatenate([head, rng.normal(size=P.A.shape[1] - n_head)])))
    out = b.solve(formulation)
    (record, got), = b.records().values()
    velocity, V = got["element_velocity" if broken else "velocity"], got["footing_velocity"]
    if form == "support":
        d = np.array(doc["queries"][0]["direction"])
        np.testing.assert_array_equal(V, d)  # exactly, whatever the solver said
        fixed = mesh.set_nodes("fixed", broken)
        flat, seen = velocity.reshape(-1, 3), set()
        for f, footing in enumerate(doc["footings"]):
            for node, (e, a) in mesh.set_nodes("footing", broken, footing=f).items():
                if node not in fixed:
                    r = mesh.points(e)[a] - footing["x_ref"]
                    choices = [V[f, :3] + np.cross(V[f, 3:], r)]
                    seen.add(node)
                    if not broken:  # the two footings share nodes of the mesh: the last one has the word
                        choices += [V[1 - f, :3] + np.cross(V[1 - f, 3:], mesh.points(e)[a] - doc["footings"][1 - f]["x_ref"])]
                    assert any(np.allclose(flat[node], want, rtol=0, atol=1e-13) for want in choices)
        unit = np.abs(d * [1, 1, 1, *[doc["length_scale"]] * 3]).max()
        others = np.setdiff1d(np.arange(len(flat)), list(seen))
        np.testing.assert_allclose(flat[others], unit * head[:len(flat) * 3].reshape(-1, 3)[others], rtol=1e-15)
    else:
        np.testing.assert_array_equal(np.concatenate([velocity.ravel(), V.ravel()]), head)
    stored = np.concatenate([velocity.ravel(), V.ravel()])
    D, W0 = plain_dissipation(mesh, velocity, broken), -(P.c[:n_head] @ stored)
    W1 = 1.0 if form == "support" else (P.A[P.n_zero - 1, :n_head] @ stored).item()
    assert out["value"] == pytest.approx((D - W0) / W1, rel=1e-11)
    assert record["objective"] == pytest.approx(D - W0, rel=1e-11)


@pytest.mark.parametrize("form", FORMS)
def test_the_resultant_is_the_integral_of_the_stored_stress(form, bench):
    """All six components of both footings, the restrained ones too, by the formulas of contract 6."""
    doc, arrays, _ = mixed(form)
    mesh, rng = Mesh(doc, arrays), np.random.default_rng(6)
    sigma = rng.normal(size=(len(arrays["tets"]), 4, 6))
    b = bench(doc, arrays)
    b.answer(solved(lower_vector(sigma, None if form == "support" else 0.375, doc, arrays)))
    out = b.solve(LOWER)
    assert out["interior"] == "missing" and "without the interior stress field" in b.message  # no answer has its length
    (record, got), = b.records().values()
    np.testing.assert_array_equal(got["sigma"], sigma)
    want = np.zeros((2, 6))
    for _, e, f, s in mesh.exterior():
        item = doc["boundary_sets"][s]
        if item["kind"] == "footing":
            n, area = contract.facet_geometry(mesh.corners(e), f)
            corner = list(contract.FACET_VERTICES[f])
            t = sigma[e][corner] @ contract.voigt_n(n).T
            arm = mesh.corners(e)[corner] - doc["footings"][item["footing"]]["x_ref"]
            want[item["footing"], :3] += area / 3.0 * t.sum(axis=0)
            want[item["footing"], 3:] += sum(area * (1 / 6 if p == q else 1 / 12) * np.cross(arm[p], t[q])
                                             for p in range(3) for q in range(3))
    np.testing.assert_allclose(got["resultant"], want, rtol=0, atol=1e-12 * np.abs(want).max())
    value = 0.375 if form != "support" else float(np.sum(np.array(doc["queries"][0]["direction"]) * want))
    assert out["value"] == pytest.approx(value, rel=1e-12) and record["objective"] == -record["value"]


@pytest.mark.parametrize("formulation", (CONTROL, JUMP))
def test_a_large_common_velocity_costs_no_digits(formulation, bench):
    """The strain rate comes from velocity differences. A von Mises body without weight, moved as a whole by 1e6."""
    doc, arrays = plate()
    b = bench(doc, arrays)
    x = plate_x(formulation)
    b.answer(solved(x))
    value = b.solve(formulation)["value"]
    n = (30 * len(arrays["tets"]) if formulation == JUMP else 3 * len(arrays["nodes"]))
    moved = x.copy()
    moved[:n] += np.tile([0.0, 0.0, 2.0 ** 20], n // 3)  # W1 is of the footing alone, and it stays
    b.answer(solved(moved))
    assert b.solve(formulation)["value"] == pytest.approx(value, rel=1e-9)


def test_a_small_support_direction_reaches_the_solver_in_its_own_size(bench):
    """The problem is homogeneous in d: the solver sees d / d_unit, and its answer is multiplied back."""
    doc, arrays = two_regions("support", 0.0)
    values = []
    for size in (1.0, 1e-6):
        small = json.loads(json.dumps(doc))
        small["queries"][0]["direction"] = (size * np.array(doc["queries"][0]["direction"])).tolist()
        small, _ = sealed(small, arrays)
        b = bench(small, arrays)
        b.answer(solved(np.random.default_rng(5).normal(size=n_variables(JUMP, small, arrays))))
        values.append(b.solve(JUMP, file=b.folder / f"{size}.ladruno")["value"])
    assert values[1] == pytest.approx(1e-6 * values[0], rel=1e-12)


@pytest.mark.parametrize("formulation", (CONTROL, JUMP))
@pytest.mark.parametrize("factor", (-1.0, 0.0))
def test_a_field_without_positive_work_bounds_nothing(formulation, factor, bench):
    b = bench(*plate())
    b.answer(solved(factor * plate_x(formulation)))
    out = b.solve(formulation)
    assert out["status"] == "numerical_error" and "value" not in out and "no positive work" in out["reason"]
    (record, got), = b.records().values()
    assert record["value"] is None and not got


# --- statuses ----------------------------------------------------------------------------------------------------------

def nan_at_the_end(formulation):
    x = plate_x(formulation)
    x[-1] = np.nan
    return x


STATUSES = [  # the solver's number and word, x?, iterations, seconds, -timeLimit, the contract's status
    (SOLVED, "Solved", True, 12, 0.5, None, "solved"),
    (SOLVED, "Solved", True, 200, 9.0, 8.0, "solved"),
    (ALMOST_SOLVED, "AlmostSolved", True, 12, 0.5, 8.0, "almost_solved"),
    (ALMOST_SOLVED, "AlmostSolved", True, 199, 0.5, None, "almost_solved"),
    (ALMOST_SOLVED, "AlmostSolved", True, 200, 0.5, None, "iteration_limit"),
    (ALMOST_SOLVED, "AlmostSolved", True, 12, 8.5, 8.0, "time_limit"),
    (TIME, "MaxTime", True, 12, 8.5, 8.0, "time_limit"),
    (ITERATIONS, "MaxIterations", True, 200, 0.5, None, "iteration_limit"),
    (PRIMAL, "PrimalInfeasible", True, 12, 0.5, None, "primal_infeasible"),
    (DUAL, "DualInfeasible", True, 12, 0.5, None, "dual_infeasible"),
    (ALMOST_PRIMAL, "AlmostPrimalInfeasible", True, 12, 0.5, None, "numerical_error"),
    (ALMOST_DUAL, "AlmostDualInfeasible", True, 12, 0.5, None, "numerical_error"),
    (NUMERICAL, "InsufficientProgress", True, 12, 0.5, None, "numerical_error"),
    (OTHER, "CallbackTerminated", True, 12, 0.5, None, "numerical_error"),
    (77, "Unheard-of", True, 12, 0.5, None, "numerical_error"),
    (SOLVED, "Solved", False, 12, 0.5, None, "numerical_error"),  # x was never written: it is not finite
]


@pytest.mark.parametrize("formulation", (LOWER, JUMP))
@pytest.mark.parametrize("number, word, has_x, iterations, seconds, limit, status", STATUSES,
                         ids=[f"{s[1]}-{s[3]}-{s[4]}-{s[6]}" + ("" if s[2] else "-no-x") for s in STATUSES])
def test_every_status(number, word, has_x, iterations, seconds, limit, status, formulation, bench):
    b = bench(*plate())
    b.answer((plate_x(formulation) if has_x else None, number, word, iterations, seconds, OK))
    out = b.solve(formulation, *(() if limit is None else ("-timeLimit", limit)))
    (record, got), = b.records().values()
    valued = status in contract.SOLVER_STATUS_WITH_VALUE
    assert out["status"] == record["solver_status"] == status and out["statusRaw"] == word and out["iterations"] == iterations
    assert ("value" in out) == valued == (record["value"] is not None) == bool(got)
    assert record["wall_time_s"] == out["wallTime"] >= 0.0
    settings = record["solver"]["settings"]
    assert settings["status_raw"] == word and settings["iterations"] == iterations and settings["time_limit"] == limit
    if valued:
        assert b.message == "" and "reason" not in out
    else:  # a number appears nowhere, and the message has the status, the solver's word, the reason and the time
        assert out["reason"] and status in b.message and word in b.message and out["reason"] in b.message and " s and " in b.message
        assert "value" not in settings


def test_one_entry_that_is_not_finite_spoils_the_solution(bench):
    """Also where it is a cone variable, which the field does not use."""
    b = bench(*plate())
    b.answer(solved(nan_at_the_end(JUMP)))
    assert b.solve(JUMP)["status"] == "numerical_error"


DEFAULT = {}
EPS = {"static_regularization_constant": 5e-8, "tol_gap_abs": 1e-5, "tol_gap_rel": 1e-5, "tol_feas": 1e-6,
       "reduced_tol_gap_abs": 1e-3, "reduced_tol_gap_rel": 1e-3}
ROUGH = {**EPS, "reduced_tol_gap_abs": 2e-2, "reduced_tol_gap_rel": 2e-2}
PATIENT = {"static_regularization_constant": 5e-8, "iterative_refinement_max_iter": 60, "iterative_refinement_stop_ratio": 1.2}
ALWAYS = {"verbose": 0, "max_iter": 200, "direct_solve_method": "faer", "max_threads": 1}


@pytest.mark.parametrize("formulation, ladder", (
    (LOWER, [DEFAULT, EPS, {**EPS, "static_regularization_constant": 1e-7}, {**EPS, "direct_solve_method": "qdldl"}, ROUGH]),
    (JUMP, [PATIENT, {**PATIENT, "direct_solve_method": "qdldl"}, {**PATIENT, "static_regularization_constant": 1e-7}])))
def test_the_settings_and_the_attempts_are_those_of_the_page(formulation, ladder, bench):
    """237f_solve_steps.md 3.2, 4.4 and 6.5: another attempt after a numerical error, and the last one answers."""
    b = bench(*plate())
    broken = (None, NUMERICAL, "NumericalError", 3, 0.1, OK)
    b.answer(*[broken] * (len(ladder) - 1), solved(plate_x(formulation)))
    out = b.solve(formulation)
    assert b.calls() == [{**ALWAYS, **settings} for settings in ladder] and out["status"] == "solved"
    (record, _), = b.records().values()
    steps = record["solver"]["settings"]["steps"]
    assert [step["status_raw"] for step in steps] == ["NumericalError"] * (len(ladder) - 1) + ["Solved"]
    assert [step["overrides"] for step in steps] == [
        {"max_threads": 1, **{key: value for key, value in settings.items() if key != "direct_solve_method"}} for settings in ladder]


def test_a_lower_asks_twice_before_it_reports_an_infeasibility(bench):
    b = bench(*plate())
    no = (None, PRIMAL, "PrimalInfeasible", 9, 0.1, OK)
    b.answer(no)
    assert b.solve(LOWER)["status"] == "primal_infeasible" and len(b.calls()) == 2
    b.answer(no, solved(plate_x(LOWER)))
    assert b.solve(LOWER)["status"] == "solved" and len(b.calls()) == 2
    b.answer(no)
    assert b.solve(JUMP)["status"] == "primal_infeasible" and len(b.calls()) == 1


def test_the_time_limit_belongs_to_the_whole_run(bench):
    b = bench(*plate())
    b.answer((None, NUMERICAL, "NumericalError", 3, 0.1, OK), solved(plate_x(LOWER)))
    b.solve(LOWER, "-timeLimit", "50")
    first, second = (call["time_limit"] for call in b.calls())
    assert 0.0 < second < first <= 50.0
    b.answer((None, NUMERICAL, "NumericalError", 3, 0.1, OK))
    out = b.solve(LOWER, "-timeLimit", 1e-9, file=b.folder / "late.ladruno")
    assert out["status"] in ("not_run", "time_limit") and "value" not in out
    b.records(b.folder / "late.ladruno")


def test_a_linear_solver_that_is_not_there(bench):
    b = bench(*plate())
    b.answer((None, OTHER, "-", 0, 0.0, NO_LINEAR_SOLVER))
    out = b.solve(JUMP, "-linearSolver", "mkl")
    (record, _), = b.records().values()
    assert out["status"] == record["solver_status"] == "not_run" and record["wall_time_s"] is None
    assert "faer,qdldl" in out["reason"] and b.calls()[0]["direct_solve_method"] == "mkl" and len(b.calls()) == 1


# --- the tests of a Lower, and its interior field ------------------------------------------------------------------------

def strip():
    """The shear layer with a sideways weight: a fixed load, so the checker needs an interior field."""
    doc, arrays = contract.load_document(contract.DATA / "vm_dead_gravity_shear_layer.m0.problem.json")
    _, fields = contract.load_document(contract.DATA / f"vm_dead_gravity_shear_layer.m0.q.{LOWER}.result.json")
    return doc, arrays, fields["sigma"]


def rest(sigma):
    """The same fixed load at a load factor of zero: the solution without its 0.7 of the uniform reference shear."""
    return sigma - 0.7 * np.array([0.0, 0.0, 0.0, 0.0, 0.0, 1.0])


def test_numbers_that_the_engine_gives_about_a_lower(bench, tmp_path):
    """gap_rel, gap_est, r_eq and r_cone of 237f_solve_steps.md 4.5, from the exported program and a made-up dual."""
    doc, arrays = plate()
    P = program(tmp_path, doc, arrays, LOWER)
    _, fields = contract.load_document(contract.DATA / f"vm_plate_shear.m0.q.{LOWER}.result.json")
    sigma = fields["sigma"] + 1e-10 * np.random.default_rng(1).normal(size=fields["sigma"].shape)
    lam, (s, load) = 1.0, units(doc, arrays)
    z = np.random.default_rng(2).normal(size=P.A.shape[0])
    b = bench(doc, arrays)
    b.answer(solved(np.concatenate([lower_vector(sigma, lam, doc, arrays), z, [-1.0, -1.0 - 1e-5]])))
    assert b.solve(LOWER)["value"] == lam and len(b.calls()) == 2  # gap_est is large, so one more attempt and not five
    (record, _), = b.records().values()
    tests = record["solver"]["settings"]["tests"]
    assert tests["passed"] is True and tests["gap_rel"] == pytest.approx(1e-5 * load / lam, rel=1e-6)

    x, A = np.concatenate([[lam], sigma.ravel()]), P.A.toarray()
    column = np.concatenate([[load], np.full(sigma.size, s)])
    row = np.ones(A.shape[0])
    row[:P.n_zero] = 1.0 / np.abs(A[:P.n_zero, 1:]).max(axis=1)
    slope = P.c * [1.0, *[0.0] * sigma.size] + (A * column * row[:, None] / s).T @ z
    assert tests["gap_est"] == pytest.approx(tests["gap_rel"] + np.abs(slope * x / column).sum() * load / lam, rel=1e-9)

    k = doc["regions"][0]["k"]
    resultant = np.linalg.norm((P.A[:P.n_zero] @ x)[:0])  # the plate carries k on a unit area, which no term exceeds
    size = max(k, np.abs(sigma).max(), lam * np.abs(arrays["t1"]).max(), resultant)
    rows = A[:P.n_zero]
    omega = np.abs(rows @ x - P.b[:P.n_zero]) / (np.abs(rows) @ [lam, *[size] * sigma.size] + np.abs(P.b[:P.n_zero]))
    assert tests["r_eq"] == pytest.approx(omega.max(), rel=1e-3) and 1e-12 < tests["r_eq"] < 1e-8
    deviator = sigma - sigma[:, :, :3].mean(axis=2, keepdims=True) * [1, 1, 1, 0, 0, 0]
    J2 = 0.5 * (deviator[:, :, :3] ** 2).sum(axis=2) + (deviator[:, :, 3:] ** 2).sum(axis=2)
    assert tests["r_cone"] == pytest.approx((np.sqrt(J2) - k).max() / size, abs=1e-15)


@pytest.mark.parametrize("fault, word", ((1e-5, "r_eq"), (None, "r_cone"), ("gap", "gap_rel")))
def test_a_field_that_fails_a_test_is_kept_and_another_attempt_is_made(fault, word, bench):
    """Every attempt fails: the field is stored all the same, with what was wrong. Only the checker can refuse it."""
    doc, arrays = plate()
    _, fields = contract.load_document(contract.DATA / f"vm_plate_shear.m0.q.{LOWER}.result.json")
    sigma, lam, tail = fields["sigma"].copy(), 1.0, []
    if fault == 1e-5:
        sigma[0, 0, 0] += fault
    elif fault is None:
        sigma, lam = sigma * 1.001, 1.001
    else:
        tail = [np.zeros(program(bench(doc, arrays).folder, doc, arrays, LOWER).A.shape[0]), [-1.0, -1.1]]
    b = bench(doc, arrays)
    b.answer(solved(np.concatenate([lower_vector(sigma, lam, doc, arrays), *tail])))
    assert b.solve(LOWER)["value"] == lam and len(b.calls()) == 5
    (record, got), = b.records().values()
    tests = record["solver"]["settings"]["tests"]
    assert tests["passed"] is False and tests[word] > {"r_eq": 1e-8, "r_cone": 1e-7, "gap_rel": 1e-3}[word]
    np.testing.assert_array_equal(got["sigma"], sigma)


def test_a_field_that_passes_wins_over_one_that_fails(bench):
    doc, arrays = plate()
    good = plate_x(LOWER)
    b = bench(doc, arrays)
    b.answer(solved(1.001 * good), solved(good))
    assert b.solve(LOWER)["value"] == 1.0 and len(b.calls()) == 2
    b.answer(solved(1.001 * good), (None, TIME, "MaxTime", 31, 60.0, OK))  # the earlier field outlives a later failure
    out = b.solve(LOWER, file=b.folder / "late.ladruno")
    assert out["status"] == "solved" and out["value"] == 1.001


def test_the_interior_field(bench):
    """A strictly admissible stress that carries the fixed loads. Its load factor is zero, so the mean with the solution is stored."""
    doc, arrays, sigma = strip()
    inside, lam = rest(sigma), 0.7
    b = bench(doc, arrays)
    b.answer(solved(lower_vector(sigma, lam, doc, arrays)), solved(np.concatenate([lower_vector(inside, 0.0, doc, arrays), [0.5]])))
    out = b.solve(LOWER)
    assert out["interior"] == "stored" and out["value"] == lam and b.message == ""
    (record, got), = b.records().values()
    np.testing.assert_array_equal(got["interior_sigma"], 0.5 * (inside + sigma))
    assert record["interior_value"] == 0.5 * lam
    notes = record["solver"]["settings"]["interior"]
    assert notes["sure"] is True and notes["form"] == "mean with the solution" and notes["g_int"] < -1e-5
    lines = b.log.read_text().split("program ")[1:]
    (n, m), (n2, m2) = (map(int, text.split("\n")[0].split()) for text in lines)
    assert (n2, m2) == (n + 1, m + 1) and "cone 1 1 1\n" in lines[1] and "cone 1" not in lines[0]


def test_an_interior_field_with_a_load_of_its_own_is_stored_as_it_is(bench):
    doc, arrays, sigma = strip()
    half = 0.5 * (rest(sigma) + sigma)
    b = bench(doc, arrays)
    b.answer(solved(lower_vector(sigma, 0.7, doc, arrays)), solved(np.concatenate([lower_vector(half, 0.35, doc, arrays), [0.5]])))
    assert b.solve(LOWER)["interior"] == "stored"
    (record, got), = b.records().values()
    assert record["interior_value"] == 0.35
    np.testing.assert_array_equal(got["interior_sigma"], half)


@pytest.mark.parametrize("answer, word, calls", (
    (lambda x: (None, NUMERICAL, "NumericalError", 3, 0.1, OK), "without an answer", 6),
    (lambda x: (None, TIME, "MaxTime", 3, 60.0, OK), "time limit", 2),
    (lambda x: (None, SOLVED, "Solved", 3, 0.1, FAILED), "told to answer", 2),
    (lambda x: solved(np.concatenate([x, [-0.01]])), "No Lower of this problem", 2),
    (lambda x: solved(np.concatenate([x, [0.5]])), "too close", 6)))  # the solution itself, which touches the yield surface
def test_a_missing_interior_field_never_costs_the_result(answer, word, calls, bench):
    doc, arrays, sigma = strip()
    x = lower_vector(sigma, 0.7, doc, arrays)
    b = bench(doc, arrays)
    b.answer(solved(x), answer(x))
    out = b.solve(LOWER)
    assert out["interior"] == "missing" and out["value"] == 0.7 and out["stored"] == 1 and len(b.calls()) == calls
    assert word in b.message and "without the interior stress field" in b.message
    (record, got), = b.records().values()
    assert "interior_value" not in record and "interior_sigma" not in got
    assert word in record["solver"]["settings"]["interior"]["refused"]


# --- the file ----------------------------------------------------------------------------------------------------------

def test_results_stand_side_by_side_and_a_new_value_replaces_the_old_one(bench):
    b = bench(*plate())
    for formulation in FORMULATIONS:
        b.answer(solved(plate_x(formulation)))
        b.solve(formulation)
    before = b.records()
    assert list(before) == [f"MODEL_STAGE[{k}]" for k in (1, 2, 3)]
    b.answer(solved(1.5 * plate_x(CONTROL)))
    assert b.solve(CONTROL)["stage"] == "MODEL_STAGE[4]"
    after = b.records()
    assert list(after) == [f"MODEL_STAGE[{k}]" for k in (1, 3, 4)]
    for name in ("MODEL_STAGE[1]", "MODEL_STAGE[3]"):
        assert after[name][0] == before[name][0]
    assert sorted(p.name for p in b.folder.glob("*.ladruno*")) == ["p.ladruno"]


@pytest.mark.parametrize("first", ((SOLVED, "Solved"), (ALMOST_SOLVED, "AlmostSolved")))
def test_a_solve_without_a_value_never_removes_one(first, bench):
    b = bench(*plate())
    b.answer(solved(plate_x(JUMP), *first))
    b.solve(JUMP)
    bytes_before, kept = b.file.read_bytes(), b.records()
    b.answer((plate_x(JUMP), TIME, "MaxTime", 31, 60.0, OK))
    out = b.solve(JUMP, "-timeLimit", 60)
    assert b.file.read_bytes() == bytes_before and sorted(p.name for p in b.folder.glob("*.ladruno*")) == ["p.ladruno"]
    assert out["stored"] == 0 and out["status"] == "time_limit" and not {"value", "stage", "resultSha256"} & set(out)
    for word in ("time_limit", "MaxTime", "time limit ended the run", "is unchanged", "EARLIER", "31 iterations"):
        assert word in b.message, b.message
    assert b.records().keys() == kept.keys()


def test_an_earlier_value_of_zero_counts(bench):
    b = bench(*plate())
    b.answer(solved(0.0 * plate_x(LOWER)))
    assert b.solve(LOWER)["value"] == 0.0
    b.answer((None, TIME, "MaxTime", 31, 60.0, OK))
    assert b.solve(LOWER)["stored"] == 0 and next(iter(b.records().values()))[0]["value"] == 0.0


def test_a_status_replaces_a_status_and_a_value_replaces_it(bench):
    b = bench(*plate())
    b.answer((None, TIME, "MaxTime", 31, 60.0, OK))
    assert b.solve(JUMP)["stored"] == 1 and "is stored" in b.message
    assert b.solve(JUMP)["stage"] == "MODEL_STAGE[2]" and "replaces" in b.message
    b.answer(solved(plate_x(JUMP)))
    assert b.solve(JUMP)["stage"] == "MODEL_STAGE[3]"
    (record, _), = b.records().values()
    assert record["value"] is not None


def test_the_file_is_what_the_python_writer_writes(bench):
    """Every object, attribute, type, shape and value, for a Lower and both Uppers. Only the encoding of a text, a scalar for an
    array of one, and what names a run may differ."""
    b = bench(*plate())
    for formulation in FORMULATIONS:
        b.answer(solved(plate_x(formulation)))
        b.solve(formulation)
    twin = b.folder / "twin.ladruno"
    for doc, arrays in b.records().values():
        results.write_result(twin, b.doc, b.arrays, doc, arrays)

    def listing(path):
        out = {}

        def visit(name, node):
            for key, value in node.attrs.items():
                value = np.atleast_1d(value)
                if key not in ("RUN_ID", "RUN_ID_SCOPE"):
                    out[f"{name}@{key}"] = [v.decode() if isinstance(v, bytes) else v for v in value.tolist()], "text" if value.dtype.kind in "SOU" else value.dtype
            if isinstance(node, h5py.Dataset):
                if name.endswith("SOLVER_SETTINGS"):
                    out[name] = json.loads(node[0])
                else:
                    out[name] = node.dtype, node.shape, node.maxshape, node.compression, node.shuffle, node[()].tobytes()
            else:
                out[name] = "group"
        with h5py.File(path) as root:
            root.visititems(visit)
        return out
    mine, other = listing(b.file), listing(twin)
    assert mine.keys() == other.keys()
    for name in mine:
        assert mine[name] == other[name], name


def test_ladruno_format_accepts_the_file(bench):
    b = bench(*plate())
    b.answer(solved(plate_x(LOWER)))
    b.solve(LOWER)
    b.answer((None, TIME, "MaxTime", 31, 60.0, OK))
    b.solve(JUMP)
    assert results.ladruno_format.validate(str(b.file)) == []


def test_a_body_without_a_footing(bench):
    doc, arrays = contract.load_document(contract.DATA / "vm_uniaxial_tension.m0.problem.json")
    assert not doc["footings"]
    b = bench(doc, arrays)
    _, fields = contract.load_document(contract.DATA / f"vm_uniaxial_tension.m0.q.{LOWER}.result.json")
    b.answer(solved(as_vector(LOWER, fields, 1.0, doc, arrays)))
    b.solve(LOWER)
    (record, got), = b.records().values()
    assert got["resultant"].shape == (0, 6)


def test_the_run_id_is_the_users(bench):
    """In a process of its own: the run id is read as the recorder reads it, and a variable set later may not reach it."""
    b = bench(*plate())
    b.answer(solved(plate_x(LOWER)))
    b.patch.setenv("LADRUNO_RUN_ID", "my run")
    run_tcl(f"limitAnalysis problem -file p.la.h5\nlimitAnalysis solve -query q -formulation {LOWER} -file p.ladruno "
            f"-adapter {{{b.adapter.as_posix()}}}", b.folder)
    with h5py.File(b.file) as root:
        info = root["INFO"]
        assert (results.files._text(info, "RUN_ID"), results.files._text(info, "RUN_ID_SCOPE")) == ("my run", "user")


# ci-coverage: local-only -- only Windows refuses to replace a file that another program holds open
@pytest.mark.skipif(os.name != "nt", reason="only Windows keeps an open file from being replaced")
def test_a_finished_result_survives_a_file_that_a_viewer_holds(bench):
    b = bench(*plate())
    b.answer(solved(plate_x(LOWER)))
    b.solve(LOWER)
    b.answer(solved(plate_x(JUMP)))
    with open(b.file, "rb"):
        message, _ = solve_refusal(b, JUMP)
    partial = b.folder / "p.ladruno.partial"
    assert str(partial) in message and len(b.records()) == 1
    assert [doc["formulation"] for doc, _ in b.records(partial).values()] == [LOWER, JUMP]


def test_somebody_elses_partial_stays(bench):
    b = bench(*plate())
    for name in ("p.ladruno.partial", "p.ladruno.partial2"):
        (b.folder / name).write_text("mine")
    b.answer(solved(plate_x(LOWER)))
    b.solve(LOWER)
    assert sorted(p.name for p in b.folder.glob("p.ladruno*")) == ["p.ladruno", "p.ladruno.partial", "p.ladruno.partial2"]
    assert (b.folder / "p.ladruno.partial").read_text() == "mine"


# --- refusals ----------------------------------------------------------------------------------------------------------

def solve_refusal(b, formulation=LOWER, *options, query="q", file=None, adapter=None):
    b.log.unlink(missing_ok=True)
    return refusal("solve", "-query", query, "-formulation", formulation, "-file", str(file or b.file), "-adapter",
                   str(adapter or b.adapter), *options)


def _other_problem(b):
    doc = {**b.doc, "name": "another"}
    doc["problem_sha256"] = contract.document_hash(doc, b.arrays, "problem_sha256")
    with h5py.File(b.file, "r+") as root:
        root["MODEL_STAGE[1]/MODEL/LIMIT_ANALYSIS"].attrs["PROBLEM_SHA256"] = doc["problem_sha256"]


def _change(path, name, value):
    def change(b):
        with h5py.File(b.file, "r+") as root:
            root[path].attrs[name] = value
    return change


def _inside(action):
    def change(b):
        with h5py.File(b.file, "r+") as root:
            action(root)
    return change


GROUP = "MODEL_STAGE[1]/MODEL/LIMIT_ANALYSIS"
TARGETS = {
    "text": lambda b: b.file.write_text("no HDF5"),
    "other_problem": _other_problem,
    "generator": _change("INFO", "GENERATOR", "somebody"),
    "version": _change("INFO", "FORMAT_VERSION", np.array([2], "<i4")),
    "newer": _change("INFO", "FORMAT_MINOR_VERSION", np.array([results.MINOR + 1], "<i4")),
    "layout": _change(GROUP, "LAYOUT_VERSION", np.array([2], "<i4")),
    "no_info": _inside(lambda root: root.__delitem__("INFO")),
    "recorder_stage": _inside(lambda root: root.create_group("MODEL_STAGE[2]/MODEL/NODES")),
    "unknown_item": _inside(lambda root: root.create_group("NOTES")),
    "leading_zero": _inside(lambda root: root.move("MODEL_STAGE[1]", "MODEL_STAGE[01]")),
    "no_number_left": _inside(lambda root: root.move("MODEL_STAGE[1]", "MODEL_STAGE[999999999]")),
    "soft_link": _inside(lambda root: root.__setitem__("MODEL_STAGE[1]/RESULTS/ON_DOMAIN/x", h5py.SoftLink("/INFO"))),
}


@pytest.mark.parametrize("name", TARGETS)
def test_a_file_that_is_no_results_file_of_this_problem_is_left_alone(name, bench):
    """Before the solve: the adapter is not called."""
    b = bench(*plate())
    b.answer(solved(plate_x(LOWER)))
    b.solve(LOWER)
    TARGETS[name](b)
    before = b.file.read_bytes()
    with pytest.raises(contract.ContractError) as error:  # the page in Python has the same view
        results.before_solving(b.file, b.doc, "q", JUMP, f"p.q.{JUMP}.result.npz")
    assert error.value.code == "limit_target"
    message, code = solve_refusal(b, JUMP)
    assert code == "limit_target" and "left as it is" in message and not b.log.exists()
    assert b.file.read_bytes() == before and not list(b.folder.glob("*.partial*"))


def two_queries(*names):
    doc, arrays = plate()
    doc["queries"] = [{**doc["queries"][0], "id": name} for name in names]
    return sealed(doc, arrays)


def test_two_queries_whose_names_differ_in_case(bench):
    b = bench(*two_queries("q", "Q", "é", "É"))
    b.answer(solved(plate_x(LOWER)))
    b.solve(LOWER)
    message, code = solve_refusal(b, query="Q")
    assert code == "array_names" and not b.log.exists()
    b.answer(solved(plate_x(LOWER)))
    b.solve(LOWER, query="é")
    b.solve(LOWER, query="É")  # only A to Z count
    assert len(b.records()) == 3


@pytest.mark.parametrize("name", ("V/H=1", "a:b", "a\\b", "a*", "a?", 'a"', "a<b", "a|b", "a\nb"))
def test_a_query_that_cannot_name_a_file(name, bench):
    b = bench(*two_queries(name))
    assert solve_refusal(b, query=name)[1] == "array_names" and not b.log.exists() and not b.file.exists()


def test_the_problem_file_must_be_named_as_the_page_says(tmp_path, monkeypatch, fake):
    doc, arrays = plate()
    b = Bench(tmp_path, monkeypatch, fake, doc, arrays)
    for name in ("p.h5", ".la.h5"):
        load(tmp_path, doc, arrays, name)
        assert solve_refusal(b)[1] == "array_names"


def test_there_is_no_adapter(bench, tmp_path):
    """A build without one says what is missing, and everything else works as before."""
    b = bench(*plate())
    args = ("solve", "-query", "q", "-formulation", LOWER, "-file", str(b.file))
    message, code = refusal(*args)
    assert code == "no_adapter"
    for word in ("no conic solver of its own", f"ladruno_limit_adapter.{SUFFIX}", "LADRUNO_LIMIT_ADAPTER", "-adapter", "export"):
        assert word in message, message
    assert refusal(*args, "-adapter", str(tmp_path / "nothing.dll"))[1] == "no_adapter"
    assert refusal(*args, "-adapter", str(tmp_path))[1] == "no_adapter"  # a folder
    b.patch.setenv("LADRUNO_LIMIT_ADAPTER", str(tmp_path / "nothing.dll"))
    message, code = refusal(*args)
    assert code == "no_adapter" and "LADRUNO_LIMIT_ADAPTER" in message
    assert not b.file.exists()
    export(tmp_path, "q", LOWER)


def test_the_adapter_of_the_variable(bench):
    b = bench(*plate())
    b.answer(solved(plate_x(LOWER)))
    b.patch.setenv("LADRUNO_LIMIT_ADAPTER", str(b.adapter))
    out = ops.limitAnalysis("solve", "-query", "q", "-formulation", LOWER, "-file", str(b.file))
    assert out["status"] == "solved" and Path(out["adapter"]) == b.adapter


def test_an_adapter_that_cannot_be_used(bench, tmp_path):
    b = bench(*plate())
    text = tmp_path / f"text.{SUFFIX}"
    text.write_text("no library")
    assert solve_refusal(b, adapter=text)[1] == "adapter_load"
    message, code = solve_refusal(b, adapter=compile_adapter(tmp_path, "noget", "-DFAKE_NO_GET"))
    assert code == "adapter_load" and "not a solver adapter" in message
    message, code = solve_refusal(b, adapter=compile_adapter(tmp_path, "future", "-DFAKE_ABI=2"))
    assert code == "adapter_version" and "version 2" in message and "version 1" in message
    assert not b.file.exists()


@pytest.mark.parametrize("value, word", ((BAD_SETTING, "refuses a setting"), (FAILED, "the adapter failed"), (99, "the adapter failed")))
def test_an_adapter_that_fails_gives_no_result(value, word, bench):
    b = bench(*plate())
    b.answer((None, SOLVED, "Solved", 1, 0.1, value))
    message, code = solve_refusal(b)
    assert code == "adapter_failed" and word in message and f"told to answer {value}" in message and not b.file.exists()


def test_arguments(bench):
    b = bench(*plate())
    for options, word in ((("-timeLimit", "soon"), "positive number"), (("-timeLimit", -1.0), "positive number"),
                          (("-timeLimit", "nan"), "positive number"), (("-timeLimit", "inf"), "positive number"),
                          (("-timeLimit",), "needs a number"), (("-threads", "0"), "whole number"), (("-threads", 1.5), "whole number"),
                          (("-cores", "2"), "not understood")):
        message, code = solve_refusal(b, LOWER, *options)
        assert word in message, message
    assert solve_refusal(b, "lower.p1d-vertex.v1")[1] == "formulation_not_admitted"
    message, code = solve_refusal(b, query="p")
    assert code == refusal("export", "-query", "p", "-formulation", LOWER, "-file", str(b.folder / "x"))[1] is not None
    ops.limitAnalysis("reset")
    assert "no problem is loaded" in solve_refusal(b)[0]
    assert not b.file.exists()


# --- classic Tcl -------------------------------------------------------------------------------------------------------

def test_the_same_result_from_tcl(bench):
    b = bench(*plate())
    b.answer(solved(plate_x(JUMP)))
    b.solve(JUMP)
    text = run_tcl("\n".join([
        'limitAnalysis problem -file p.la.h5',
        f'set out [limitAnalysis solve -query q -formulation {JUMP} -file tcl.ladruno -timeLimit 60 -adapter {{{b.adapter.as_posix()}}}]',
        'puts "VALUE [dict get $out value] [dict get $out status] [dict get $out stored]"',
        f'puts "REFUSED [catch {{limitAnalysis solve -query q -formulation {JUMP} -file tcl.ladruno}}]"']), b.folder)
    (mine, fields), = b.records().values()
    (theirs, others), = b.records(b.folder / "tcl.ladruno").values()
    found = re.search(r"VALUE (\S+) solved 1", text)
    assert found and float(found[1]) == pytest.approx(mine["value"], rel=1e-9) and "REFUSED 1" in text and "no_adapter" in text
    assert theirs["value"] == mine["value"]
    for name in fields:
        np.testing.assert_array_equal(fields[name], others[name])
